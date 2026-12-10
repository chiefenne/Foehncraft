"""One command that checks the residence time and exposure scalars of
step 35, Level 1 (BFB-1a, BFB-1b) on this machine: passive scalars with the
variable density, sources that read the temperature, the Danckwerts inlet
(`convective_only`) and the generic staged furnace freeboard.

    python3 tools/check/furnace_age.py

It builds foehn, runs the tests of the feature, runs the furnace (about two
minutes), judges its exit values against exact balances (the mean age is
the mass of gas over the mass flow, the share of staged air is the air mass
flow over the total, the energy balance closes), draws the gallery picture
and prints one line per step: PASS or FAIL and the numbers. Logs and results
go to target/furnace-age-check/. The last line says whether every step
passed; the exit status is 0 only then.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--only WORDS` runs the build and then
only the steps whose name contains one of the words.
"""

import json
import re
import shutil
import subprocess
import sys
import time
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "furnace-age-check"
CASES = "examples/cases/flow/"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""


def shown(path):
    """A path for a message: relative to the repository where it is inside."""
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(commands):
    """Exit status, stdout, stderr and seconds of commands run one after the other in the repository."""
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    return status, out, err, time.time() - start


def step(name, commands, judge, fresh=(), needs=()):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line.

    `fresh` names folders below the work folder that the step writes anew
    (removed only when the step runs, so a step left out by `--only`
    keeps its results); `needs` names results of earlier steps.
    """
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    missing = [n for n in needs if not (WORK / n).exists()]
    if missing:  # only with --only: the step that writes them was left out and never ran here
        note = "needs " + ", ".join(missing) + " of an earlier step: run the whole check once, without --only"
        log.write_text(f"{lines}\n[not run]\n{note}\n")
        results.append((name, False, log))
        print(f"FAIL  {name:<38} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    for folder in fresh:
        shutil.rmtree(WORK / folder, ignore_errors=True)
    if sys.stdout.isatty():  # the step that is running, overwritten by its result
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
        # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<38} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    """(passed, the names of the checks that failed) of a list of (name, condition)."""
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def counts(out):
    passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
    return passed, failed


def tests(least):
    def judge(status, out, err):
        passed, failed = counts(out)
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def one_test(read):
    """A step that runs one test with its output shown and takes the numbers `read` finds in it."""

    def judge(status, out, err):
        passed, failed = counts(out)
        if status != 0 or failed or passed != 1:
            return False, f"{passed} passed, {failed} failed"
        return True, read(out)

    return judge


def unchanged(out):
    gaps = re.findall(r"profiles differ by ([-+0-9.e]+)", out)
    return (
        f"same profiles as without the blending to {max(float(g) for g in gaps):.0e} "
        "(liquid continuous everywhere; with and without virtual mass)"
    )


def balanced(out):
    worst = re.search(r"drag balance of drops and air within ([-+0-9.e]+)", out).group(1)
    return f"water drops and air bubbles carried by steam: drag balances the weight to {worst}"


def table(path):
    """Header and rows (floats) of a result table."""
    rows = [line.split(",") for line in Path(path).read_text().splitlines() if line and line[:1] != "#"]
    return rows[0], [[float(x) for x in r] for r in rows[1:]]


def column(path, name, skip=0):
    head, rows = table(path)
    c = head.index(name)
    return [r[c] for r in rows[skip:]]


def ran(status, err):
    if status != 0:
        raise ValueError(last_line(err))



def furnace(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        r = json.loads((Path(out_dir) / "result.json").read_text())
        s = r["solves"][-1]
        mdot = next(b for b in s["boundaries"] if b["name"] == "ymax")["mass_flow"]
        inflow = {b["name"]: -b["mass_flow"] for b in s["boundaries"] if b["mass_flow"] < 0.0}
        air = sum(m for n, m in inflow.items() if n != "ymin") / mdot
        mass = s["density"]["mass"]
        exit_value = {
            x["name"]: next(b for b in x["boundaries"] if b["boundary"] == "ymax")["mixed_mean"]
            for x in s["scalars"]
        }
        energy = abs(s["balance"]["first_law"][0]["relative"])
        age, share = exit_value["age"], exit_value["air"]
        passed, missed = all_of(
            [
                ("age = mass / mass flow", abs(age - mass / mdot) < 1e-3 * mass / mdot),
                ("air share", abs(share - air) < 1e-3 * air),
                ("exposure in (0.8, 1.6) s", 0.8 < exit_value["exposure"] < 1.6),
                ("energy balance", energy < 1e-3),
            ]
        )
        return passed, (
            f"age {age:.4f} s vs {mass / mdot:.4f}, air {share:.5f} vs {air:.5f}, "
            f"above 850 C {exit_value['exposure']:.3f} s, energy {energy:.1e}" + missed
        )

    return judge


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        missing = [n for n in names if not (WORK / "pictures" / n).exists()]
        return not missing, "wrote " + ", ".join(names) if not missing else "missing " + ", ".join(missing)

    return judge


def main():
    global FOEHN
    profile = "release"
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"]
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Furnace residence time check (step 35, BFB-1). Logs and results: {shown(WORK)}/.\n")
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--"]
    lib = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("expression and key tests", lib + ["expr::", "schema::"], tests(9))
        step(
            "age, exposure and inlet tests",
            flow
            + [
                "variable_density::mean_age",
                "variable_density::uniform_scalar",
                "variable_density::passive_scalars",
                "variable_density::exposure",
                "variable_density::field_sources",
                "variable_density::convective_only",
            ],
            tests(6),
        )
        step("older scalar tests", flow + ["scalars::"], tests(1))
        step(
            "staged furnace freeboard",
            [FOEHN, "flow", CASES + "furnace_staged_freeboard_age.toml", "--out", str(WORK / "furnace")],
            furnace(str(WORK / "furnace")),
            fresh=["furnace"],
        )
        step(
            "picture of the furnace",
            [sys.executable, "-m", "tools.plot.furnace_age", str(WORK / "pictures"), str(WORK / "furnace")],
            pictures(["furnace_staged_freeboard_age.png"]),
            fresh=["pictures"],
            needs=["furnace"],
        )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
