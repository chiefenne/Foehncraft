"""One command that checks melting and solidification (step 41) on this
machine: the exact fronts, the heat balance and the restart.

    python3 tools/check/melting.py

It builds foehn, runs the tests of the feature, runs the freezing front of
Neumann's problem, the wax between fins and water that flows past growing
ice (the first and the last also with the sharp front), the column whose ice
lifts the water and the ice in a cold pipe. It stops them, the octadecane
case, the ice in a mould and the ice store and continues them (the same files
as without a stop), and draws the pictures of the gallery entry. One line per
step: PASS or FAIL and the numbers that matter. The whole output of a step is
kept in target/melting-check/NN-step.log, the results below the same folder.
The last line says whether every step passed; the exit status is 0 only then.
It writes only below target/.

Needs Python 3 and cargo; the pictures need `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).

The numbers are judged against the exact solution and the bands of the
tests, never against stored ones.
"""

import csv
import math
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"


def rows(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def closes(folder):
    """The largest imbalance of the heat of a step over its largest flow."""
    return max(float(r["relative"]) for r in rows(Path(folder) / "heat.csv"))


def front(folder):
    """The ice of the freezing front against 2 λ √(α t), within 0.05 % as in the tests."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        last = rows(Path(folder) / "melting.csv")[-1]
        ice = float(last["fluid_solid_volume"]) / 1e-6 * 1e3
        exact = 2e3 * 0.16579145171258713 * math.sqrt(2.2 / 2.1e6 * float(last["time"]))
        worst = closes(folder)
        ok = abs(ice / exact - 1.0) < 5e-4 and worst < 1e-7
        return ok, f"ice {ice:.3f} mm, exact {exact:.3f} mm; heat balance within {worst:.1e}"

    return judge


def melted(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        f = [float(r["fluid_liquid_fraction"]) for r in rows(Path(folder) / "melting.csv")]
        worst = closes(folder)
        ok = all(b >= a - 1e-9 for a, b in zip(f, f[1:])) and 0.0 < f[-1] < 1.0 and worst < 1e-7
        return ok, f"liquid grows to {100 * f[-1]:.1f} %; heat balance within {worst:.1e}"

    return judge


def past_ice(folder, band):
    """The mean speed of the water past the ice against Poiseuille's flow
    through the gap that is left, within the `band` of the tests."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        gap = 0.01 * float(rows(Path(folder) / "melting.csv")[-1]["fluid_liquid_fraction"])
        line = rows(next(Path(folder).glob("line_profile*.csv")))
        v = [float(r["v"]) for r in line]
        mean = (sum(v) - 0.5 * (v[0] + v[-1])) / (len(v) - 1)
        exact = 20.0 * gap**3 / (12.0 * 1.8e-3 * 0.01)
        worst = closes(folder)
        ok = abs(mean / exact - 1.0) < band and worst < 1e-7
        return ok, f"gap {1e3 * gap:.3f} mm, flow {mean / exact:.3f} of the exact one; heat balance within {worst:.1e}"

    return judge


def risen(folder):
    """The ice against the exact front within 0.1 %, the mass of water and
    ice against that of the first step within 1e-3 as in the tests."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        table = rows(Path(folder) / "melting.csv")
        ice, water = (1e9 * float(table[-1][f"fluid_{k}_volume"]) for k in ("solid", "liquid"))
        exact = 2e3 * 0.16554027489101739 * math.sqrt(2.2 / (917.0 * 2100.0) * float(table[-1]["time"]))
        first = 1e9 * (0.917 * float(table[0]["fluid_solid_volume"]) + float(table[0]["fluid_liquid_volume"]))
        surface = 1e9 * float(rows(Path(folder) / "vof.csv")[-1]["volume"])
        mass = (0.917 * ice + water) / first - 1.0
        ok = abs(ice / exact - 1.0) < 1e-3 and abs(mass) < 1e-3 and abs(surface - ice - water) < 0.02
        return ok, f"ice {ice:.3f} mm, exact {exact:.3f} mm; surface at {surface:.3f} mm; mass within {abs(mass):.1e}"

    return judge


def graetz(folder):
    """The mean of (R/R0)^2 that the ice leaves against the exact 0.4837
    (Graetz's heat transfer) within 5 % (gallery 516: 3.5 % on 40 cells)."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        left = float(rows(Path(folder) / "melting.csv")[-1]["fluid_liquid_fraction"])
        return abs(left / 0.4837 - 1.0) < 0.05, f"open {left:.4f} of the pipe, exact 0.4837"

    return judge


def stored(folder):
    """Pipes that freeze a tank: many cells begin and end their change at
    once, and the heat of every step still closes (gallery 516: 2.4e-6)."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        ice = 1.0 - float(rows(Path(folder) / "melting.csv")[-1]["fluid_liquid_fraction"])
        worst = closes(folder)
        return ice > 0.0 and worst < 1e-5, f"ice {ice:.4f} of the tank; heat balance within {worst:.1e}"

    return judge


def same(status, out, err):
    return status == 0, frame.last_line(out + err)


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("melting_*.png"))
        ok = status == 0 and len(files) == 2 and all(f.stat().st_size > 10_000 for f in files)
        return ok, ", ".join(str(frame.shown(f)) for f in files) if ok else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "melting-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Melting and solidification check (step 41). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "melting tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "melting::"],
            frame.tests(17),
        )
        step(
            "water densest at 4 degrees, tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow", "--", "buoyancy::a_"],
            frame.tests(2),
        )
        ice, wax = work / "neumann", work / "wax_fins"
        step(
            "freezing front (Neumann)",
            [foehn, "flow", f"{CASES}freezing_front_neumann.toml", "--out", str(ice)],
            front(ice),
            fresh=["neumann"],
        )
        step(
            "wax between fins",
            [foehn, "flow", f"{CASES}wax_fins_melting.toml", "--out", str(wax)],
            melted(wax),
            fresh=["wax_fins"],
        )
        step(
            "water past growing ice",
            [foehn, "flow", f"{CASES}freezing_channel.toml", "--out", str(work / "channel")],
            past_ice(work / "channel", 0.08),
            fresh=["channel"],
        )
        sharp = ["--set", "energy.melting.front=sharp"]
        step(
            "freezing front, sharp",
            [foehn, "flow", f"{CASES}freezing_front_neumann.toml", "--out", str(work / "neumann_sharp"), *sharp],
            front(work / "neumann_sharp"),
            fresh=["neumann_sharp"],
        )
        step(
            "water past growing ice, sharp",
            [foehn, "flow", f"{CASES}freezing_channel.toml", "--out", str(work / "channel_sharp"), *sharp],
            past_ice(work / "channel_sharp", 0.01),
            fresh=["channel_sharp"],
        )
        step(
            "freezing column that lifts its surface",
            [foehn, "flow", f"{CASES}freezing_column.toml", "--out", str(work / "column")],
            risen(work / "column"),
            fresh=["column"],
        )
        step(
            "ice in a cold pipe",
            [foehn, "flow", f"{CASES}freezing_pipe.toml", "--out", str(work / "pipe")],
            graetz(work / "pipe"),
            fresh=["pipe"],
        )
        step(
            "heat balance of an ice store",
            [foehn, "flow", f"{CASES}ice_store.toml", "--set", "time.end_time=20.0", "--out",
             str(work / "store")],
            stored(work / "store"),
            fresh=["store"],
        )
        for name, case, at, changes in (
            ("restart, freezing front", "freezing_front_neumann", 30, ["time.end_time=300.0"]),
            ("restart, wax between fins", "wax_fins_melting", 5, ["time.end_time=50.0"]),
            ("restart, water past ice", "freezing_channel", 10, ["time.end_time=40.0"]),
            ("restart, octadecane", "octadecane_melting", 10,
             ["time.end_time=20.0", "mesh.generate.cells=[25, 40, 1]"]),
            ("restart, sharp front past ice", "freezing_channel", 10,
             ["time.end_time=40.0", "energy.melting.front=sharp"]),
            ("restart, freezing column", "freezing_column", 20, ["time.steps=40"]),
            ("restart, ice in a mould", "ice_cup", 50, ["time.end_time=0.4"]),
            ("restart, ice in a store", "ice_store", 20, ["time.end_time=20.0"]),
        ):
            step(
                name,
                [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}{case}.toml", str(at),
                 str(work / name.replace(", ", "_").replace(" ", "_")), *changes],
                same,
            )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.melting", str(pictures), str(wax), str(ice)],
            drawn(pictures),
            needs=["neumann", "wax_fins"],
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
