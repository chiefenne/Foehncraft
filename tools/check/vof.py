"""One command that checks the volume of fluid (`[vof]`, L3) on this machine.

    python3 tools/check/vof.py

It builds foehn, runs the tests of the feature, stops the Rayleigh-Taylor
case, the evaporating layer, the wave maker and the hydraulic jump and
continues them (byte for byte as the runs without a stop), and draws the
picture of the gallery entry. One line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/vof-check/NN-step.log, the results below the same folder.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.

Needs Python 3 and cargo; the picture needs `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas). `--quick` leaves out
the whole Rayleigh-Taylor run (about 6 minutes on four cores) and its
picture.

The numbers are judged against exact results (the volume that must stay,
the growth rate of a wave, the profile of two layers), never against stored
ones.
"""

import csv
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"


def conserved(folder):
    """The volume of phase 1 of a closed box: the same at the first and the last step."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        with open(Path(folder) / "vof.csv", encoding="utf-8") as f:
            rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
        first, last = float(rows[0]["volume"]), float(rows[-1]["volume"])
        low, high = min(float(r["alpha_min"]) for r in rows), max(float(r["alpha_max"]) for r in rows)
        change = abs(last / first - 1.0)
        ok = change < 1e-11 and low >= 0.0 and high <= 1.0
        return ok, f"{len(rows)} steps, volume changes by {change:.1e}, alpha in [{low:g}, {high:g}]"

    return judge


def same(status, out, err):
    return status == 0, frame.last_line(out + err)


def drawn(path):
    def judge(status, out, err):
        size = path.stat().st_size if path.is_file() else 0
        return status == 0 and size > 10_000, f"{frame.shown(path)}, {size} bytes" if size else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    quick = "--quick" in sys.argv
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "vof-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Volume of fluid check (L3). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "kernel tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-kernels", "--lib", "--", "vof::"],
            frame.tests(1),
        )
        step(
            "volume of fluid tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow", "--", "vof::"],
            frame.tests(28),
        )
        step(
            "ranks: the files of one rank",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "volume_of_fluid", "buoyant_flow"],
            frame.tests(9),
        )
        for name, case, at, changes in (
            ("restart, periodic plumes (bdf2)", "vof_rayleigh_taylor", 60, ["time.steps=120"]),
            ("restart, evaporating layer", "vof_stefan", 60, ["time.steps=120"]),
            ("restart, wave maker (moving mesh)", "vof_wave_maker", 30, ["time.steps=60"]),
            ("restart, hydraulic jump (k-omega SST)", "vof_hydraulic_jump", 30, ["time.steps=60"]),
            ("restart, drop on a wall (contact angle)", "vof_drop_spread", 30, ["time.steps=60"]),
        ):
            step(
                name,
                [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}{case}.toml", str(at),
                 str(work / f"restart_{case}"), *changes],
                same,
            )
        if not quick:
            run = work / "vof_rayleigh_taylor"
            step(
                "Rayleigh-Taylor plumes, whole run",
                [foehn, "flow", f"{CASES}vof_rayleigh_taylor.toml", "--out", str(run)],
                conserved(run),
                fresh=["vof_rayleigh_taylor"],
            )
            step(
                "picture of the plumes",
                [python, "-m", "tools.plot.vof_rayleigh_taylor", str(work / "pictures"), str(run)],
                drawn(work / "pictures" / "vof_rayleigh_taylor.png"),
                needs=["vof_rayleigh_taylor"],
            )
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(frame.results)} STEPS PASSED" + (" (only the chosen steps)" if frame.only or quick else ""))


if __name__ == "__main__":
    main()
