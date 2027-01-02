"""One command that checks the design searches (`study.propose`, D208, D210)
on this machine.

    python3 tools/check/design_search.py
    python3 tools/check/design_search.py --only tests,search
    python3 tools/check/design_search.py --vanes

It builds foehn, checks the formatting, runs the tests of the Sobol points,
of NSGA-II, of the kriging model and of the tool, checks the layering of the
crates and the tool catalogue, proposes designs from the example table, and
minimises a function with a known minimum by asking and telling through the
command line, with each of the three strategies. It prints one line per
step: PASS or FAIL and the numbers that matter; the output of a step is kept
in target/design-search-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. It writes only below target/.

`--vanes` adds the vanes of gallery 698 as drawn, meshed by KoflCraft (`kofl`
on the PATH or in KOFL) and run: under a minute. `--only WORDS` runs the
build and then only the steps whose name contains one of the words.

Needs Python 3 and cargo, nothing else.
"""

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
WORK = TARGET / "design-search-check"
FOEHN = str(TARGET / "ci" / "foehn")
CARGO = ["cargo", "test", "--locked", "--profile", "ci"]

results = []
only = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<30} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def catalogue(status, out, err):
    """docs/tools.md is what `foehn commands --markdown` prints."""
    same = out == (REPO / "docs" / "tools.md").read_text(encoding="utf-8")
    listed = "## `study.propose`" in out
    return status == 0 and same and listed, (
        "docs/tools.md is current and lists study.propose"
        if same and listed
        else "docs/tools.md differs: regenerate it with foehn commands --markdown"
    )


def proposed(status, out, err):
    r = json.loads(out)
    given = json.loads((REPO / "examples/cases/tools/propose_designs.json").read_text(encoding="utf-8"))
    designs = r["result"]["designs"]
    inside = all(p["min"] <= d[p["name"]] <= p["max"] for d in designs for p in given["parameters"])
    ok = status == 0 and len(designs) == given["count"] and inside and r["result"]["made_by"] == given["strategy"]
    return ok, f"{len(designs)} designs inside their bounds, made by {r['result']['made_by']}"


def valley(d):
    """Branin's function of two parameters, least value 0.397887."""
    x, y = d["x"], d["y"]
    a = y - 5.1 / (4 * math.pi**2) * x * x + 5 / math.pi * x - 6
    return a * a + 10 * (1 - 1 / (8 * math.pi)) * math.cos(x) + 10


def minimise(strategy, budget=40):
    """Asks and tells through the command line; prints the best value."""
    table = []
    while len(table) < budget:
        request = {
            "strategy": strategy,
            "parameters": [{"name": "x", "min": -5.0, "max": 10.0}, {"name": "y", "min": 0.0, "max": 15.0}],
            "objectives": ["f"],
            "evaluated": table,
            "count": 4,
        }
        p = subprocess.run(
            [FOEHN, "--quiet", "call", "study.propose", "--input", "-"],
            input=json.dumps(request), capture_output=True, text=True, check=True,
        )
        for d in json.loads(p.stdout)["result"]["designs"]:
            table.append({"parameters": d, "objectives": {"f": valley(d)}})
    print(min(e["objectives"]["f"] for e in table))


def near(bound):
    def judge(status, out, err):
        best = float(out)
        return status == 0 and best < bound, f"{best:.4f} after 40 evaluations (least value 0.3979, bar {bound})"

    return judge


def vanes(status, out, err):
    m = json.loads((WORK / "vanes" / "drawn.json").read_text(encoding="utf-8"))
    ok = status == 0 and abs(m["unevenness"] - 1.41) < 0.05 and abs(m["loss"] - 58.7) < 3
    return ok, f"unevenness {m['unevenness']:.3f} (1.41), loss {m['loss']:.1f} Pa (58.7)"


def main():
    if "--minimise" in sys.argv:
        minimise(sys.argv[sys.argv.index("--minimise") + 1])
        return 0
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    print("Design searches (study.propose, D208, D210)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step("strategy tests", [*CARGO, "-p", "foehncraft-opt"], tests(24))
    step("tool tests", [*CARGO, "-p", "foehncraft-tools", "--lib", "--", "propose::"], tests(4))
    step("layering", ["cargo", "xtask", "layering"], exit_ok("front ends reach the engine through the tools"))
    step("tool catalogue", [FOEHN, "commands", "--markdown"], catalogue)
    step("propose from a table", [FOEHN, "--quiet", "call", "study.propose", "--input", "examples/cases/tools/propose_designs.json"], proposed)
    for strategy, bound in (("sampling", 4.0), ("genetic", 2.0), ("bayesian", 0.45)):
        step(f"search {strategy}", [sys.executable, __file__, "--minimise", strategy], near(bound))
    if "--vanes" in sys.argv:
        os.environ["FOEHN"] = FOEHN
        step("vanes as drawn", [sys.executable, "examples/studies/vane_row/study.py", "drawn", "drawn", "--out", str(WORK / "vanes")], vanes)
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
