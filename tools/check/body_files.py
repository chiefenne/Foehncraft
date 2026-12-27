"""One command that checks bodies from STL, STEP and MurmelCraft's surface
file (L13, D589) on this machine.

    python3 tools/check/body_files.py

It builds foehn, runs the tests of the readers and of the units, checks a
STEP part with mesh.surface, runs the bored sphere of gallery 595 and draws
its picture. One line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/body-files-check/. The last line
says whether every step passed; the exit status is 0 only then. It writes
only below target/. Needs Python 3 and cargo, the picture also matplotlib,
h5py and numpy. The release-only flow tests (about ten minutes to build) run
with --flow-tests.
"""

import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "body-files-check"
FOEHN = str(TARGET / "ci" / "foehn")

results = []


def step(name, command, judge, given=None):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    number = len(results) + 1
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False, input=given)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(
        "$ " + " ".join(command) + f"\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n"
    )
    try:
        passed, note = judge(done.returncode, done.stdout, done.stderr)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append(passed)
    tail = "" if passed else f"   -> {log}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<30} {note}  [{time.time() - start:.0f} s]{tail}", flush=True)
    return passed


def succeeded(note):
    return lambda status, out, err: (status == 0, note if status == 0 else f"exit status {status}")


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        return status == 0 and passed >= least, f"{passed} passed (at least {least} expected)"

    return judge


def call(tool, judge, **arguments):
    """The command, judge and input of a tool call that must succeed."""

    def judged(status, out, err):
        if status != 0:
            return False, f"exit status {status}"
        return judge(json.loads(out)["result"])

    return [FOEHN, "call", tool, "--input", "-", "--json"], judged, json.dumps(arguments)


# the bored sphere: radius 10 mm, bore radius 3 mm
HALF = math.sqrt(0.01**2 - 0.003**2)
VOLUME = 4.0 / 3.0 * math.pi * HALF**3
AREA = 4.0 * math.pi * HALF * (0.01 + 0.003)


def step_part(result):
    report = result["report"]
    off = report["volume"] / VOLUME - 1.0
    return result["clean"] and abs(off) < 1e-3, f"{report['triangles']} triangles, volume {100 * off:+.3f} % from exact"


def flow_run(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, f"exit status {status}"
        with open(out_dir / "boundaries.csv", encoding="utf-8") as f:
            rows = csv.DictReader(line for line in f if not line.startswith("#"))
            wall = next(r for r in rows if r["boundary"] == "sphere")
        area = float(wall["area"]) / AREA - 1.0
        drag, side = float(wall["force_x"]), math.hypot(float(wall["force_y"]), float(wall["force_z"]))
        ok = abs(area) < 5e-3 and drag > 0.0 and side < 1e-3 * drag
        return ok, f"converged, wall area {100 * area:+.2f} % from exact, drag {drag:.3e} N, side force {side / drag:.0e} of it"

    return judge


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    run, picture = WORK / "bored", WORK / "immersed_step_body.png"
    case = REPO / "examples" / "cases" / "flow" / "immersed_bored_sphere.toml"
    test = ["cargo", "test", "--profile", "ci", "--locked", "-p"]
    if step(
        "build foehn",
        ["cargo", "build", "--profile", "ci", "--locked", "-p", "foehncraft-cli"],
        succeeded("foehn built"),
    ):
        step("readers", [*test, "foehncraft-mesh", "--test", "mesh", "surface_file::"], tests(6))
        step("units by case format", [*test, "foehncraft-mesh", "--lib", "case_format::"], tests(6))
        if "--flow-tests" in sys.argv[1:]:
            step("one body, three files", [*test, "foehncraft-flow", "--test", "flow", "immersed::a_s"], tests(2))
        step("mesh.surface of the STEP part", *call("mesh.surface", step_part, input=str(case.with_suffix(".step"))))
        step("the bored sphere", [FOEHN, "flow", str(case), "--out", str(run)], flow_run(run))
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.step_body", str(run), str(picture)],
            succeeded(str(picture)),
        )
    failed = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not failed else f"{failed} OF {len(results)} STEPS FAILED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
