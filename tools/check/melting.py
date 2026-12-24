"""One command that checks melting and solidification (step 41) on this
machine: the exact fronts, the heat balance and the restart.

    python3 tools/check/melting.py

It builds foehn, runs the tests of the feature, runs the freezing front of
Neumann's problem and the wax between fins, stops both and continues them
(the same files as without a stop), and draws the pictures of the gallery
entry. One line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/melting-check/NN-step.log, the
results below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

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
            frame.tests(7),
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
        for name, case, at, changes in (
            ("restart, freezing front", "freezing_front_neumann", 30, ["time.end_time=300.0"]),
            ("restart, wax between fins", "wax_fins_melting", 5, ["time.end_time=50.0"]),
        ):
            step(
                name,
                [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}{case}.toml", str(at),
                 str(work / f"restart_{case}"), *changes],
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
