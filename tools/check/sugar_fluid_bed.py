"""One command that checks the dense particle flow of the sugar drying
variant B (`[spray.dense]`, `[[spray.fill]]`) on this machine: the laws, the
packing and the books of the parcels, the pressure drop of a bed below and
above the minimum fluidisation velocity, a restart and the first steps of
the sugar fluid bed dryer-cooler.

    python3 tools/check/sugar_fluid_bed.py

It builds foehn and prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/sugar-fluid-bed-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy matplotlib` (matplotlib
for the pictures of `--long` only). `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). `--long` adds
the six velocities of the fluidisation curve, the dryer-cooler to 10 s and
the pictures of the gallery (about two hours in all).
"""

import csv
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import all_of, built, pictures, step, tests  # noqa: E402

base.WORK = base.TARGET / "sugar-fluid-bed-check"
WORK = base.WORK
BED = "examples/cases/flow/spray_fluidisation.toml"
DRYER = "examples/cases/flow/spray_sugar_fluid_bed.toml"
# the beads and the bed of spray_fluidisation.toml, air at 294 K
D, RHO_P, RHO, MU = 5e-4, 2500.0, 1.2004, 1.8e-5
AREA, SOLIDS = 5e-4, 4.125e-5
WEIGHT = SOLIDS * (RHO_P - RHO) * 9.81 / AREA
VELOCITIES = [0.05, 0.1, 0.15, 0.2, 0.3, 0.5]


def out(name):
    return str(WORK / name)


def lines(name):
    text = (WORK / name / "spray.csv").read_text(encoding="utf-8")
    return [line for line in text.splitlines() if line and not line.startswith("#")]


def rows(name):
    return [{k: float(v) for k, v in r.items() if v} for r in csv.DictReader(lines(name))]


def ergun(phi, u):
    """Pressure gradient of a fixed bed (Pa/m) at the superficial velocity u."""
    e = 1.0 - phi
    return 150.0 * phi**2 / e**3 * MU * u / D**2 + 1.75 * phi / e**3 * RHO * u**2 / D


def blow(u):
    v = f"[0.0, {u}, 0.0]"
    return ["--set", f"boundary.ymin.velocity={v}", "--set", f"initial.velocity={v}"]


def gradient(name):
    """Solids share and pressure gradient of the rows of cells well inside
    the bed (12.5 to 92.5 mm), from the fields at the end of the run."""
    import h5py
    import numpy as np

    with h5py.File(WORK / name / "fields.vtkhdf") as f:
        g = f["VTKHDF/internal"]
        y = g["Points"][:][g["Connectivity"][:].reshape(-1, 8)].mean(1)[:, 1]
        row = np.round(y / 0.005 - 0.5).astype(int)
        p, share = ([g["CellData"][n][:][row == i].mean() for i in range(20)] for n in ("pressure", "solid_volume_fraction"))
    return [(share[i], (p[i - 1] - p[i + 1]) / 0.01) for i in range(2, 19)]


def bed(name, u):
    """Below the minimum fluidisation velocity the pressure gradient inside
    the bed is Ergun's at the share of every row; above it the pressure drop
    of the whole bed is its weight (mean over the second half of the run)."""

    def judge(status, stdout, err):
        base.ran(status, err)
        table = rows(name)
        half = table[len(table) // 2:]
        drop = sum(-r["gas_force_y"] for r in half) / len(half) / AREA
        # the fullest of the 600 cells of each step: in a bubbling bed one of
        # them mostly lies a little above close packing (0.63)
        share, peak = sum(r["solids_max"] for r in half) / len(half), max(r["solids_max"] for r in half)
        checks = [("solids share", 0.5 < share < 0.69), ("lost parcels", table[-1]["lost_parcels"] == 0)]
        if ergun(0.626, u) * SOLIDS / AREA / 0.626 < WEIGHT:  # the share of the settled bed
            ratio = [dp / ergun(phi, u) for phi, dp in gradient(name)]
            checks.append(("Ergun", max(abs(r - 1.0) for r in ratio) < 0.05))
            note = f"pressure gradient {100 * min(ratio):.1f} to {100 * max(ratio):.1f} % of Ergun inside the bed, whole bed {drop:.0f} Pa"
        else:
            checks.append(("weight", abs(drop / WEIGHT - 1.0) < 0.08))
            note = f"pressure drop {drop:.0f} Pa, weight of the bed {WEIGHT:.0f} Pa ({100 * (drop / WEIGHT - 1):+.1f} %)"
        ok, missed = all_of(checks)
        return ok, f"{note}, fullest cell {share:.3f} (peak {peak:.3f}){missed}"

    return judge


def continued(whole, part, start):
    """The run continued from step `start` has the rows of the whole run."""

    def judge(status, stdout, err):
        base.ran(status, err)
        a, b = lines(whole), lines(part)
        first = int(b[1].split(",")[0])
        same = sum(x == y for x, y in zip(a[-(len(b) - 1):], b[1:]))
        ok, missed = all_of([("starts at the restart", first == start + 1), ("same rows", same == len(b) - 1 > 0)])
        return ok, f"{same} of {len(b) - 1} steps after the restart at step {start} the same to the last digit{missed}"

    return judge


def dryer(name, steps):
    """The run reached its end, the books of the sugar close, no over-packing."""

    def judge(status, stdout, err):
        base.ran(status, err)
        table = rows(name)
        last = table[-1]
        book = last["injected_kg"] - last["in_flow_kg"] - last["evaporated_kg"] - last["deposited_kg"] - last["escaped_kg"]
        # (as in the bed of beads)
        share, peak = sum(r["solids_max"] for r in table) / len(table), max(r["solids_max"] for r in table)
        ok, missed = all_of(
            [
                ("steps", len(table) == steps),
                ("mass book", abs(book) < 1e-9 * last["injected_kg"]),
                ("solids share", 0.5 < share < 0.69),
                ("water evaporates", last["evaporated_kg"] > 0.0),
                ("lost parcels", last["lost_parcels"] == 0),
            ]
        )
        return ok, (f"{last['time']:.2f} s: {1e3 * last['in_flow_kg']:.0f} g in the bed, {1e3 * last['escaped_kg']:.0f} g over the weir, "
                    f"{1e3 * last['evaporated_kg']:.3f} g of water dried, fullest cell {share:.3f} (peak {peak:.3f}){missed}")

    return judge


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        base.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    long = "--long" in sys.argv
    foehn = str(base.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"Dense particle flow check (sugar drying, variant B). Logs and results: {base.shown(WORK)}/. "
          "A few minutes after the build, about two hours with --long.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("laws of a dense bed",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "dense_bed"], tests(5))
        step("packing, collisions and exchange",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-particles", "--test", "dense"], tests(6))
        for u in VELOCITIES if long else [0.1, 0.3]:
            name = f"curve/u{u}"
            step(f"bed of beads at {u} m/s",
                 [foehn, "flow", BED, "--out", out(name)] + blow(u) + ([] if long else ["--set", "time.end_time=0.4"]),
                 bed(name, u), fresh=[name])
        # one run leaves a restart file at step 20, the other goes on from it
        short = [foehn, "flow", DRYER, "--set", "time.end_time=0.04"]
        step("restart of the dryer-cooler",
             [short + ["--set", "run.restart_at=[20]", "--out", out("whole")],
              short + ["--set", f"run.restart={out('whole/restart_000020.h5')}", "--out", out("part")]],
             continued("whole", "part", 20), fresh=["whole", "part"])
        step("dryer-cooler, first 0.1 s", [foehn, "flow", DRYER, "--set", "time.end_time=0.1", "--out", out("short")],
             dryer("short", 100), fresh=["short"])
        if long:
            step("dryer-cooler, 10 s", [foehn, "flow", DRYER, "--out", out("dryer")], dryer("dryer", 10000), fresh=["dryer"])
            step("pictures",
                 [sys.executable, "-m", "tools.plot.sugar_fluid_bed", out("pictures"), out("dryer"), out("curve")],
                 pictures(["sugar_fluid_bed.png", "sugar_fluid_bed_profile.png", "fluidisation_curve.png"]),
                 needs=["dryer", "curve"])
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only else ""))


if __name__ == "__main__":
    main()
