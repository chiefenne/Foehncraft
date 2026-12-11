"""One command that checks the wall feedback of the Gauss pressure gradient
(D478) on this machine.

    python3 tools/check/gauss_wall_feedback.py

It builds foehn, checks the formatting and the lints of the flow crate, runs
the two tests of D478 (the feedback 1/2, 3/4 and 1 on hexahedra,
tetrahedra and cells with fewer than three faces inside the domain; the
lagged Gauss gradient forgets its start once the cells with a feedback of
0.8 or more take the cell value as their wall pressure), the other tests of
the cell-quality remediation (D50), the raw Gmsh pipe of gallery 26 (it
switches some cells and must still converge with a closed mass balance) and
the documentation checks, and prints one line per step: PASS or FAIL and
the numbers that matter. The whole output of a step is kept in
target/gauss-wall-feedback-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only pipe`.

The numbers are judged against the derived values and the bands of
crates/foehncraft-flow/tests/quality.rs, never against stored results.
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
WORK = TARGET / "gauss-wall-feedback-check"
FOEHN = str(TARGET / "ci" / "foehn")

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
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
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


# the files of D478
FILES = (
    "crates/foehncraft-flow/src/simplec.rs",
    "crates/foehncraft-flow/src/case.rs",
    "crates/foehncraft-flow/tests/quality.rs",
)


def flow_lints(status, out, err):
    """clippy as the CI runs it: no error, and no warning in the files of
    D478 (warnings elsewhere belong to other work)."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of D478"
    return not here, note if not here else f"{len(here)} warnings, the first {here[0].strip()}"


def pipe(status, out, err):
    """The raw Gmsh pipe: converged, mass balance closed (the band of
    quality.rs), the remediation on and some cells switched by D478."""
    if status != 0:
        return False, last_line(err)
    result = json.loads((WORK / "pipe_gmsh_raw" / "flow.json").read_text())
    s = result["solves"][0]
    r = s["remediation"]
    checks = [
        ("converged", s["converged"]),
        ("mass balance", s["mass_imbalance"] < 1e-6),
        ("Gauss gradient", any("gauss" in c for c in r["changes"])),
        ("switched cells", 0 < r["wall_cells"] < s.get("cells", 10**9)),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"{s['iterations']} iterations, mass imbalance {s['mass_imbalance']:.1e}, "
        f"{r['wall_cells']} cells take the cell value as wall pressure"
    )
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    print("Gauss pressure gradient, wall feedback (D478)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step(
        "lints of the flow crate",
        ["cargo", "clippy", "-p", "foehncraft-flow", "--all-targets", "--locked"],
        flow_lints,
    )
    step(
        "tests of D478",
        [
            "cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow2", "--",
            "quality::the_wall_feedback", "quality::the_lagged_gauss_gradient",
        ],
        tests(2),
    )
    step(
        "tests of the remediation (D50)",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow2", "--", "quality::"],
        tests(10),
    )
    step(
        "raw Gmsh pipe (gallery 26)",
        [FOEHN, "flow", "examples/cases/flow/pipe_gmsh_raw.toml", "--out", str(WORK / "pipe_gmsh_raw")],
        pipe,
    )
    step(
        "verification grades",
        [sys.executable, "-m", "tools.release.verification_status", "--check"],
        exit_ok("grades.json matches features.toml"),
    )
    step(
        "changelog fragments",
        [sys.executable, "-m", "tools.release.changelog", "--print"],
        exit_ok("fragments parse"),
    )
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
