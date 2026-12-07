"""One command that checks the restart file of a variable-density run on
ranks (diagnose-species-ranks-restart-mismatch).

    python3 tools/check/species_ranks_restart.py [--profile ci]

Prints one line per step: PASS or FAIL, the step, the test counts and the
seconds, and ends with "ALL N STEPS PASSED". Logs: target/species-ranks-check/.
Exit status 0 only when every step passed.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "species-ranks-check"
FAILING = "run_ranks::transient_species_on_a_variable_density_on_ranks_write_the_files_of_one_rank"

profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
results = []


def counts(out):
    p = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    f = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
    return p, f


def step(name, command, least=None):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    secs = time.time() - start
    out = done.stdout + done.stderr
    log = WORK / f"{len(results) + 1:02d}-{re.sub(r'[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(out)
    if least is None:
        ok, note = done.returncode == 0, "built" if done.returncode == 0 else "build failed"
    else:
        p, f = counts(done.stdout)
        ok = done.returncode == 0 and f == 0 and p >= least
        note = f"{p} passed, {f} failed" + ("" if p >= least else f" (expected at least {least})")
    results.append(ok)
    tail = "" if ok else f"   -> {log}"
    print(f"{'PASS' if ok else 'FAIL'}  {name:<40} {note:<24} [{secs:.0f} s]{tail}", flush=True)
    return ok


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Species ranks restart check ({profile} build). Logs: {WORK}/\n")
    test = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow"]
    if not step("build the flow tests", test + ["--test", "flow", "--test", "flow2", "--no-run"]):
        print(f"\nFAILED: 1 of 1 steps (the build); nothing else ran")
        return 1
    step("species ranks restart (the failing test)", test + ["--test", "flow2", "--", FAILING, "--exact"], least=1)
    step("all run_ranks tests", test + ["--test", "flow2", "--", "run_ranks::"], least=21)
    step("variable density tests", test + ["--test", "flow", "--", "variable_density::"], least=6)
    step("engine bundle tests (density restart)", test + ["--test", "flow", "--", "engine_bundle::"], least=13)
    n, ok = len(results), sum(results)
    print()
    print(f"ALL {n} STEPS PASSED" if ok == n else f"FAILED: {n - ok} of {n} steps")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
