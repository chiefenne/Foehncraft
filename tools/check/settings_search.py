"""One command that checks the settings search (`study.settings`, D566) on
this machine.

    python3 tools/check/settings_search.py
    python3 tools/check/settings_search.py --only search,chart
    python3 tools/check/settings_search.py --long

It builds foehn, checks the formatting, runs the tests of the Pareto front
and of the offspring, the tests of the tool and those of the command, checks
the layering of the crates and the tool catalogue, runs a small search on
the lid-driven cavity (cost counted in iterations, so the same on every
machine), runs its recommended settings by hand, and draws the chart. It
prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/settings-search-check/NN-step.log,
the runs and the chart below the same folder. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

`--long` adds the three searches of gallery 535 (the transient cavity, the
heated wall with a solid, the coupled backward-facing step; each on one
thread, about 80 minutes together). Their wall times are those of this
machine, so the step judges what does not depend on them: the search ran
to its end, every candidate on the front has the same answer or is the
price of a looser one, and the result says whether the finer mesh confirms
it. `--only WORDS` runs the build and then only the steps whose name
contains one of the words (separated by commas).

Needs Python 3 and cargo, nothing else.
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
WORK = TARGET / "settings-search-check"
FOEHN = str(TARGET / "ci" / "foehn")
CARGO = ["cargo", "test", "--locked", "--profile", "ci"]
VERDICTS = ("defaults-stay", "faster-settings", "confirmed", "weaker-on-finer-mesh", "not-confirmed")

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
    listed = "## `study.settings`" in out
    return status == 0 and same and listed, (
        "docs/tools.md is current and lists study.settings"
        if same and listed
        else "docs/tools.md differs: regenerate it with foehn commands --markdown"
    )


def sound(result):
    """What holds for every finished search, whatever the machine: a list of faults."""
    faults = []
    cands = result["candidates"]
    bar = result["threshold"]
    if result["verdict"] not in VERDICTS:
        faults.append(f"verdict {result['verdict']}")
    if cands[0]["status"] != "ok" or cands[0]["set"]:
        faults.append("candidate 0 is not the case as it is")
    if len({json.dumps(c["design"]) for c in cands}) != len(cands):
        faults.append("a design ran twice")
    if not result["front"] or any(cands[i]["status"] != "ok" for i in result["front"]):
        faults.append("the front holds a candidate that did not run to its end")
    recommended = result.get("recommended")
    if recommended:
        if recommended["deviation"] > bar:
            faults.append("the recommended settings do not have the same answer")
        if recommended["gain"] <= result["noise"]:
            faults.append("the recommended gain is within the noise")
    elif result["verdict"] != "defaults-stay":
        faults.append("no recommended settings, but the verdict is not defaults-stay")
    transfer = result.get("transfer")
    if transfer and transfer["holds"] and transfer["recommended"]["deviation"] > bar:
        faults.append("the finer mesh holds with another answer")
    return faults


def told(result):
    """One line on the outcome of a search."""
    cands = result["candidates"]
    cost = {"wall-time": "wall time", "iterations": "iterations", "linear-iterations": "linear iterations"}[
        result["objectives"][0]
    ]
    text = f"{len(cands)} candidates, {len(result['front'])} on the front, {result['verdict']}"
    recommended = result.get("recommended")
    if recommended:
        text += f": {100 * recommended['gain']:.0f} % less {cost}"
        same = result.get("same_stopping")
        if any(s.startswith("solver.tolerance=") for s in recommended["set"]):
            text += f" ({100 * same['gain']:.0f} % at the same stopping test)" if same else " (only by stopping earlier)"
    transfer = result.get("transfer")
    if transfer and transfer.get("gain") is not None:
        text += f", {100 * transfer['gain']:.0f} % on the finer mesh"
    return text


def search(name, out):
    def judge(status, stdout, stderr):
        if status != 0:
            return False, last_line(stderr or stdout)
        result = json.loads((out / "settings.json").read_text(encoding="utf-8"))
        faults = sound(result)
        missing = [f for f in ("settings.md", "front.csv", "front.svg") if not (out / f).exists()]
        if missing:
            faults.append("missing " + ", ".join(missing))
        return not faults, told(result) if not faults else "; ".join(faults)

    return judge


def by_hand(out):
    """The recommended overrides, given to `foehn flow`, are the run of the candidate."""

    def judge(status, stdout, stderr):
        result = json.loads((out / "settings.json").read_text(encoding="utf-8"))
        recommended = result["recommended"]
        candidate = result["candidates"][recommended["candidate"]]
        hand = json.loads(stdout)["solves"][0]["iterations"]
        return status == 0 and hand == candidate["iterations"], (
            f"{hand} iterations by hand, {candidate['iterations']} in the search, "
            f"{result['candidates'][0]['iterations']} for the case as it is"
        )

    return judge


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    print("Settings search (study.settings, D566)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step("front and offspring tests", [*CARGO, "-p", "foehncraft-opt"], tests(15))
    step("tool tests", [*CARGO, "-p", "foehncraft-tools", "--lib", "--", "settings::"], tests(6))
    step("command tests", [*CARGO, "-p", "foehncraft-cli", "--test", "settings_search"], tests(6))
    step("layering", ["cargo", "xtask", "layering"], exit_ok("front ends reach the engine through the tools"))
    step("tool catalogue", [FOEHN, "commands", "--markdown"], catalogue)

    out = WORK / "cavity"
    given = WORK / "cavity.json"
    quick = json.loads((REPO / "examples/cases/tools/settings_cavity.json").read_text(encoding="utf-8"))
    quick["out"] = str(out)
    given.write_text(json.dumps(quick), encoding="utf-8")
    if step("search cavity", [FOEHN, "--quiet", "call", "study.settings", "--input", str(given)], search("cavity", out)):
        result = json.loads((out / "settings.json").read_text(encoding="utf-8"))
        if result.get("recommended"):
            sets = [word for s in result["recommended"]["set"] for word in ("--set", s)]
            step(
                "recommended by hand",
                [FOEHN, "--json", "--quiet", "flow", quick["case"], "--out", str(WORK / "by-hand"), "--threads", "1", *sets],
                by_hand(out),
            )
    charts = [f"Cavity, steady={out}"]
    if "--long" in sys.argv:
        for name, title in (
            ("cavity_transient", "Transient cavity start"),
            ("heated_wall", "Heated wall with a solid"),
            ("backstep_coupled", "Coupled backward-facing step"),
        ):
            where = WORK / name
            if step(
                f"search {name}",
                [FOEHN, "--quiet", "study", "settings", f"examples/cases/tools/settings_{name}.toml", "--out", str(where)],
                search(name, where),
            ):
                charts.append(f"{title}={where}")
    step(
        "chart",
        [sys.executable, "-m", "tools.plot.settings_front", str(WORK / "settings_front.svg"), *charts],
        exit_ok("settings_front.svg"),
    )
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
