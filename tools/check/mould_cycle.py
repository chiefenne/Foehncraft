"""One command that checks the mould with its coolant over whole moulding
cycles (step 41, stage P5) on this machine.

    python3 tools/check/mould_cycle.py

It builds foehn, runs the tests of the feature, lets a steady heat flow
cross melt, steel and coolant film (the exact wall temperature), cools a
closed part in its mould (the books of the heat), runs six moulding cycles
of the crystallising slit one after the other, each from the steel of the
one before (the mould warms up to its periodic state; the heat account of
every cycle), and draws the pictures of the gallery entry. One line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/mould-cycle-check/NN-step.log, the results below the same
folder. The last line says whether every step passed; the exit status is 0
only then. It writes only below target/.

Needs Python 3 and cargo; the pictures need `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas). About 15 minutes on
one thread after the build (the test step builds the large test program
first, 20 minutes more).

The numbers are judged against the exact solutions and the bands below,
never against stored ones.
"""

import itertools
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.mould_filling import table

CASES = "examples/cases/flow/"
# mould_cycle_slit.toml, one run per cycle, the mould open for PAUSE
# seconds between two
CYCLES, PAUSE = 6, 3.0
# the mould side of the account closes to round-off in every cycle
EXACT = 1e-9
# the cavity side (what came in against where it went) closes within this
# share of what came in: the heat of the air and the sums of the table over
# the steps (3 % until the energy equation moved with the fluxes of the
# melt, D573; the band came down after a run of 2 s showed 0.08 %)
CAVITY = 0.005
# the periodic state: the heat the steel holds at the end of the last cycle
# is within this share of that of the cycle before
PERIODIC = 0.02


def column(folder, name, file="mould.csv"):
    return [float(r[name]) for r in table(folder, file)]


def steady(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        melt, steel, film = 0.002 / 0.2, 0.010 / 30.0, 1.0 / 5000.0
        q = (503.15 - 323.15) / (melt + steel + film)
        surface = 323.15 + q * (film + steel - 0.0005 / 30.0)
        flow = q * 0.005 * 0.001
        t = column(folder, "ymin_surface_T")[-1]
        heat = column(folder, "ymin_heat")[-1]
        cool = column(folder, "ymin_coolant_heat")[-1]
        ok = (
            abs(t - surface) < 1e-6
            and abs(heat / flow - 1.0) < 1e-8
            and abs(cool / flow - 1.0) < 1e-8
        )
        return ok, (
            f"first layer of the steel {t:.6f} K, exact {surface:.6f} K; "
            f"heat flow {heat:.8f} W into the mould, {cool:.8f} W to the coolant, exact {flow:.8f} W"
        )

    return judge


def closed(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        part, mould, coolant, stored = (
            column(folder, n)
            for n in ("part_heat", "mould_heat", "coolant_heat", "mould_stored")
        )
        whole = 1000.0 * 2000.0 * 1.0e-8 * 180.0
        cavity = max(abs(p + m - whole) for p, m in zip(part, mould, strict=True))
        steel = max(
            abs(m - c - s) for m, c, s in zip(mould, coolant, stored, strict=True)
        )
        ok = (
            cavity < EXACT * whole and steel < EXACT * whole and part[-1] < 0.05 * whole
        )
        return ok, (
            f"{whole:.2f} J in the part at the start, {part[-1]:.3f} J at the end; "
            f"part + mould off by at most {cavity:.1e} J, mould − coolant − held by at most {steel:.1e} J; "
            f"the steel held {max(stored):.2f} J at most"
        )

    return judge


def account(folder):
    """What came in, where it went and what is missing (J)."""
    part, mould, shrink, gate = (
        column(folder, n)
        for n in ("part_heat", "mould_heat", "shrinkage_heat", "gate_heat")
    )
    came = gate[-1] + part[0] + mould[0] + shrink[0] - gate[0]
    return came, mould[-1], part[-1], shrink[-1]


def cycled(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        held, peaks, missing, steel = [], [], [], []
        before = 0.0
        for k in range(1, CYCLES + 1):
            folder = work / f"cycle_{k}"
            came, mould, part, shrink = account(folder)
            missing.append((came - mould - part - shrink) / came)
            coolant, stored = (
                column(folder, n)[-1] for n in ("coolant_heat", "mould_stored")
            )
            # the steel: what it held before, plus what it got, less what
            # the coolant took (the pause before the cycle with it)
            steel.append(abs(before + mould - coolant - stored) / mould)
            before = stored
            held.append(stored)
            peaks.append(max(column(folder, "ymin_surface_T")) - 273.15)
        came, mould, part, shrink = account(work / f"cycle_{CYCLES}")
        cold = column(work / f"cycle_{CYCLES}", "part_cold_share")
        time = column(work / f"cycle_{CYCLES}", "time")
        ready = next(
            (
                t
                for t, c in zip(reversed(time), reversed(cold), strict=True)
                if c < 0.95
            ),
            0.0,
        )
        coolant = column(work / f"cycle_{CYCLES}", "coolant_heat")[-1]
        ok = (
            max(steel) < EXACT
            and max(abs(x) for x in missing) < CAVITY
            and abs(held[-1] / held[-2] - 1.0) < PERIODIC
            and peaks[-1] > peaks[0] + 2.0
            and all(b >= a - 0.05 for a, b in itertools.pairwise(peaks))
            and abs(coolant / mould - 1.0) < PERIODIC
            and ready < time[-1]
        )
        return ok, (
            "hottest cavity wall per cycle "
            + ", ".join(f"{p:.1f}" for p in peaks)
            + " °C; the steel holds "
            + ", ".join(f"{h:.1f}" for h in held)
            + f" J at the end; cycle {CYCLES}: {came:.2f} J came in, {mould:.2f} J to the mould, "
            f"{part:.2f} J left in the part, {shrink:.2f} J with the volume given up, "
            f"missing {100.0 * missing[-1]:+.2f} % (largest of all cycles {100.0 * max(missing, key=abs):+.2f} %); "
            f"coolant took {coolant:.2f} J; steel books off by at most {max(steel):.1e}; "
            f"95 % of the part below the ejection temperature from {ready:.1f} s"
        )

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("*.png"))
        ok = (
            status == 0
            and len(files) == 2
            and all(f.stat().st_size > 10_000 for f in files)
        )
        return ok, ", ".join(
            str(frame.shown(f)) for f in files
        ) if ok else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = (
        sys.argv[sys.argv.index("--profile") + 1]
        if "--profile" in sys.argv
        else "release"
    )
    if "--only" in sys.argv:
        frame.only.extend(
            w.strip().lower()
            for w in sys.argv[sys.argv.index("--only") + 1].split(",")
            if w.strip()
        )
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = (
        ["--locked", "--release"]
        if profile == "release"
        else ["--locked", "--profile", profile]
    )
    work = frame.WORK = frame.TARGET / "mould-cycle-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(
        f"Mould cycle check (step 41, stage P5). Logs and results: {frame.shown(work)}/.\n"
    )
    python = sys.executable
    step = frame.step
    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "mould plate tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "mould::"],
            frame.tests(3),
        )  # fmt: skip
        step(
            "mould tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "mould::"],
            frame.tests(5),
        )  # fmt: skip
        step(
            "steady wall: melt, steel and coolant film in a row",
            [foehn, "flow", f"{CASES}mould_wall_steady.toml", "--out", str(work / "steady")],
            steady(work / "steady"),
            fresh=["steady"],
        )  # fmt: skip
        step(
            "closed mould: the books of the heat",
            [foehn, "flow", f"{CASES}mould_cooled_box.toml", "--out", str(work / "box")],
            closed(work / "box"),
            fresh=["box"],
        )  # fmt: skip
        step(
            f"{CYCLES} moulding cycles, each from the steel of the one before",
            [
                [
                    foehn, "flow", f"{CASES}mould_cycle_slit.toml", "--out", str(work / f"cycle_{k}"),
                    *(
                        [
                            "--set", f'mould.start_from="{(work / f"cycle_{k - 1}").as_posix()}"',
                            "--set", f"mould.open_time={PAUSE}",
                        ]
                        if k > 1
                        else []
                    ),
                ]
                for k in range(1, CYCLES + 1)
            ],
            cycled(work),
            fresh=[f"cycle_{k}" for k in range(1, CYCLES + 1)],
        )  # fmt: skip
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.mould_cycle", str(pictures), str(work / "steady"), str(work / "box"),
             *(str(work / f"cycle_{k}") for k in range(1, CYCLES + 1))],
            drawn(pictures),
            needs=["steady", "box", f"cycle_{CYCLES}"],
        )  # fmt: skip
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(
            f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed)
        )
        print("Send the log files named above.")
        sys.exit(1)
    print(
        f"ALL {len(frame.results)} STEPS PASSED"
        + (" (only the chosen steps)" if frame.only else "")
    )


if __name__ == "__main__":
    main()
