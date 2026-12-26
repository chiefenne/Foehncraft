"""One command that checks the surface check and repair of STL bodies
(L13 stage 0, D589) on this machine.

    python3 tools/check/surface_repair.py

It builds foehn, runs the tests of the exact predicates, the surface queries
and the repairs, writes the dirty body of gallery 310, checks it, repairs a
copy (gallery 589), checks the copy, slices both and draws the picture. One
line per step: PASS or FAIL and the numbers that matter. The whole output of
a step is kept in target/surface-repair-check/. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/. Needs Python 3 and cargo, the picture also matplotlib and numpy.
"""

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "surface-repair-check"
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


def dirty(result):
    found = [i["code"] for i in result["items"]]
    # triangles wound the wrong way, a hole, a crossing
    ok = not result["clean"] and {"HEAL05", "HEAL07", "HEAL12"} <= set(found)
    return ok, f"{result['report']['triangles']} triangles, not clean, found {', '.join(sorted(found))}"


def healed_file(result):
    return result["clean"], f"{len(result['repairs'])} repairs, {result['report']['triangles']} triangles"


def clean(result):
    report = result["report"]
    # needles (thin triangles) may stay: they do no harm to a cut
    left = [i["code"] for i in result["items"] if i["breaks_solid"]]
    ok = result["clean"] and not left and report["inward_shells"] == 0
    return ok, f"{report['triangles']} triangles, clean solid, volume {report['volume']:.4f} m3"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    before, after = WORK / "before", WORK / "after"
    body, healed = before / "body.stl", WORK / "healed.stl"
    cargo = ["cargo", "run", "--profile", "ci", "--locked", "-q", "-p", "foehncraft-mesh", "--example", "surface_slice", "--"]
    if step(
        "build foehn",
        ["cargo", "build", "--profile", "ci", "--locked", "-p", "foehncraft-cli"],
        succeeded("foehn built"),
    ):
        step(
            "exact predicates",
            ["cargo", "test", "--profile", "ci", "--locked", "-p", "foehncraft-mesh", "--test", "mesh", "predicates::"],
            tests(3),
        )
        step(
            "surface queries",
            ["cargo", "test", "--profile", "ci", "--locked", "-p", "foehncraft-mesh", "--test", "mesh", "surface::"],
            tests(8),
        )
        step(
            "repairs, shared test set",
            ["cargo", "test", "--profile", "ci", "--locked", "-p", "foehncraft-mesh", "--test", "mesh", "heal::"],
            tests(4),
        )
        step("the dirty body, sliced", [*cargo, str(before)], succeeded("slice and check of gallery 310 written"))
        step("mesh.surface before", *call("mesh.surface", dirty, input=str(body)))
        step("mesh.heal", *call("mesh.heal", healed_file, input=str(body), output=str(healed), all=True))
        step("mesh.surface after", *call("mesh.surface", clean, input=str(healed)))
        step("the healed body, sliced", [*cargo, str(after), str(healed)], succeeded("slice written"))
        picture = WORK / "immersed_surface_heal.png"
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.surface_heal", str(before), str(after), str(picture)],
            succeeded(str(picture)),
        )
    failed = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not failed else f"{failed} OF {len(results)} STEPS FAILED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
