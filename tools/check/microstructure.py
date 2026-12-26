"""One command that checks the structure of a casting (step 41, stage M3) on
this machine: dendrite arms, grain size and the hot tear index.

    python3 tools/check/microstructure.py

It builds foehn, runs the tests of the feature, freezes a column of
aluminium with 4.5 % copper and compares the spacing of its arms with the
measured law of Quaresma, Santos & Garcia, runs the hot tear index of ten
copper contents against its closed form, stops the column and continues it
(the same bytes as without a stop), and draws the picture of the gallery
entry. One line per step: PASS or FAIL and the numbers that matter. The whole
output of a step is kept in target/microstructure-check/NN-step.log, the
results below the same folder. The last line says whether every step passed;
the exit status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy`; the picture needs
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.melting import closes
from tools.check.segregation import cells, restarted

CASES = "examples/cases/flow/"
COPPER = (0.1, 0.3, 0.5, 0.7, 0.9, 1.2, 1.8, 2.5, 3.5, 4.5)  # % by mass
# the bands, set before the first run: the arms between 10 and 70 mm within
# 25 % of the measured law, the index within 2 % of its closed form and its
# peak below 2 % of copper
ARMS, INDEX, PEAK = 0.25, 0.02, 2.0


def column(folder):
    """x (m), the speed of the liquidus (mm/s), the arms, the measured law of
    the arms and the grains (um) and the index along the column."""
    import numpy as np

    centre, end = cells(folder, "solidification_time")
    local, arms, grains, index = (
        cells(folder, k)[1]
        for k in ("local_solidification_time", "dendrite_arm_spacing", "grain_size", "hot_tear_index")
    )
    order = np.argsort(centre[:, 0])
    x = centre[order, 0]
    speed = 1e3 * np.gradient(x, (end - local)[order])
    return x, speed, 1e6 * arms[order], 29.9 * speed ** (-2 / 3), 1e6 * grains[order], index[order]


def liquidus(copper):
    return 933.5 - 3.4 * copper


def exact_index(copper):
    """The index of Clyne & Davies with Scheil's path at a constant heat loss."""

    def when(f):
        t = max(933.5 - (933.5 - liquidus(copper)) * f ** -0.83, 821.4)
        return 1050.0 * (973.15 - t) + 3.9e5 * (1.0 - f)

    return (when(0.01) - when(0.1)) / (when(0.1) - when(0.6))


def arms(folder):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        x, _, found, law, _, _ = column(folder)
        on = (x > 0.01) & (x < 0.07)
        off = found[on] / law[on] - 1
        worst = closes(folder)
        said = ", ".join(
            f"{np.interp(p, x, found):.0f} um at {1e3 * p:.0f} mm (measured {np.interp(p, x, law):.0f})"
            for p in (0.01, 0.03, 0.07)
        )
        return bool(np.abs(off).max() < ARMS and worst < 1e-6), (
            f"{said}; {100 * off.min():+.0f} to {100 * off.max():+.0f} %; heat balance within {worst:.0e}"
        )

    return judge


def curve(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        found = {c: float(cells(work / f"tear_{c}", "hot_tear_index")[1][0]) for c in COPPER}
        off = max(abs(v / exact_index(c) - 1) for c, v in found.items())
        top = max(found, key=found.get)
        return off < INDEX and top < PEAK, (
            f"within {100 * off:.1f} % of the closed form; highest {found[top]:.2f} at {top} % copper, "
            f"{found[COPPER[-1]]:.2f} at {COPPER[-1]} %"
        )

    return judge


def drawn(file):
    def judge(status, out, err):
        ok = status == 0 and file.is_file() and file.stat().st_size > 10_000
        return ok, str(frame.shown(file)) if ok else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "microstructure-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Microstructure check (step 41, stage M3). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "microstructure tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "casting::"],
            frame.tests(4),
        )
        step(
            "arms of a column",
            [foehn, "flow", f"{CASES}casting_directional_al_cu.toml", "--out", str(work / "column")],
            arms(work / "column"),
            fresh=["column"],
        )
        step(
            "hot tear index over the copper",
            [
                [foehn, "flow", f"{CASES}casting_hot_tear_index.toml", "--out", str(work / f"tear_{c}"), "--set",
                 f"materials.al-cu.melting.liquidus={liquidus(c)}"]
                for c in COPPER
            ],
            curve(work),
            fresh=[f"tear_{c}" for c in COPPER],
        )
        step(
            "restart",
            [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}casting_directional_al_cu.toml", "200",
             str(work / "restart"), "time.end_time=25.0", "time.time_step=0.0625"],
            restarted,
        )
        picture = work / "casting_microstructure.png"
        step(
            "picture",
            [python, "-m", "tools.plot.microstructure", str(picture), str(work)],
            drawn(picture),
            needs=["column", f"tear_{COPPER[0]}"],
        )
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(frame.results)} STEPS PASSED" + (" (only the chosen steps)" if frame.only else ""))


if __name__ == "__main__":
    main()
