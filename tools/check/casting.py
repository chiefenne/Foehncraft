"""One command that checks castings (step 41, stage M1) on this machine: the
freezing paths of alloys, the gap to the mould, the solidification times and
the criterion of Niyama.

    python3 tools/check/casting.py

It builds foehn, runs the tests of the feature, runs the alloy that freezes
from a cold wall against its exact solution, and the casting whose boss hangs
on its feeder by a thin and by a thicker plate, stops the casting and
continues it (the same pools as without a stop), and draws the pictures of
the gallery entry. One line per step: PASS or FAIL and the numbers that
matter. The whole output of a step is kept in
target/casting-check/NN-step.log, the results below the same folder. The last
line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3 and cargo; the pictures need `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.melting import closes, rows

CASES = "examples/cases/flow/"
THICK = 'regions.mould.zones=["bottom", "left", "over_plate", "over_boss", "right"]'


def front(folder):
    """The temperature against the exact solution, within the band of the case."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        with open(Path(folder) / "result.json", encoding="utf-8") as f:
            r = json.load(f)
        s = next(s for s in r["solves"][-1]["scalars"] if s["name"] == "temperature")
        worst = closes(folder)
        return s["l2"] < 0.5 and worst < 1e-7, f"temperature off by {s['l2']:.3f} K; heat balance within {worst:.1e}"

    return judge


def casting(folder, cut):
    """The pools of melt: two at some time where the boss is cut off, never
    where the plate is thick enough to feed it."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        r = rows(Path(folder) / "casting.csv")
        pools = [int(float(x["fluid_pools"])) for x in r]
        worst = closes(folder)
        two = [float(x["time"]) for x, n in zip(r, pools) if n > 1]
        said = f"two pools from {two[0]:.1f} s to {two[-1]:.1f} s" if two else "one pool of melt to the end, in the feeder"
        ok = bool(two) == cut and pools[-1] == 1 and worst < 1e-7
        return ok, f"{said}; heat balance within {worst:.1e}"

    return judge


def continued(folder):
    """The pools of a run continued from its restart file against those of a
    run that went on. (The files are not the same byte for byte where melting
    metal touches a solid region: the last digits of some cells differ.)"""

    def judge(status, out, err):
        a, b = (rows(folder / name / "casting.csv")[-20:] for name in ("full", "continued"))
        if len(a) != 20 or len(b) != 20:
            return False, "the runs wrote too few rows"
        off = max(abs(float(x[k]) - float(y[k])) / max(abs(float(x[k])), 1e-300) for x, y in zip(a, b) for k in x)
        return off < 1e-9, f"the pools of 20 steps after the restart within {off:.1e}"

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("casting_*.png"))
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
    work = frame.WORK = frame.TARGET / "casting-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Casting check (step 41, stage M1). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "casting tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "casting::"],
            frame.tests(5),
        )
        step(
            "alloy that freezes with two fronts",
            [foehn, "flow", f"{CASES}casting_eutectic_front.toml", "--out", str(work / "front")],
            front(work / "front"),
            fresh=["front"],
        )
        step(
            "boss behind a plate of 10 mm",
            [foehn, "flow", f"{CASES}casting_boss_mould.toml", "--out", str(work / "boss")],
            casting(work / "boss", True),
            fresh=["boss"],
        )
        step(
            "boss behind a plate of 34 mm",
            [foehn, "flow", f"{CASES}casting_boss_mould.toml", "--set", THICK, "--out", str(work / "boss_thick")],
            casting(work / "boss_thick", False),
            fresh=["boss_thick"],
        )
        step(
            "restart",
            [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}casting_boss_mould.toml", "20",
             str(work / "restart"), "time.end_time=10.0", "time.time_step=0.25"],
            continued(work / "restart"),
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.casting", str(pictures), str(work / "boss"), str(work / "boss_thick"),
             str(work / "front")],
            drawn(pictures),
            needs=["boss", "boss_thick", "front"],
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
