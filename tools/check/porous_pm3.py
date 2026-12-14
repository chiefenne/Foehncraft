"""One command that checks stage PM3 of the porous plan (honeycomb heat
stores: developing flow per brick, Nusselt tables, storage outputs,
frozen-flow march and housing contact, D273 to D275) on this machine.

    python3 tools/check/porous_pm3.py

It builds foehn, checks the formatting and the lints of the flow crate,
runs the seven tests of PM3 (crates/foehncraft-flow/tests/porous_pm3.rs),
the tests of the porous stages before it (PM1, PM2, one temperature), the
3D store of gallery 407p on a coarse mesh (14 x 14 x 45 cells, 100 min of
charging), Schumann's bed, and the documentation checks, and prints one
line per step: PASS or FAIL and the numbers that matter. The whole output
of a step is kept in target/porous-pm3-check/NN-step.log. The last line
says whether every step passed; the exit status is 0 only then. It writes
only below target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only store`.
`--profile NAME` builds with another cargo profile (default `ci`).

The numbers are judged against exact solutions and the bands of the tests,
never against stored results.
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
WORK = TARGET / "porous-pm3-check"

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


# the files of PM3
FILES = (
    "crates/foehncraft-flow/src/porous.rs",
    "crates/foehncraft-flow/src/porous_energy.rs",
    "crates/foehncraft-flow/src/cht.rs",
    "crates/foehncraft-flow/src/restart.rs",
    "crates/foehncraft-flow/src/transient.rs",
    "crates/foehncraft-flow/tests/porous_pm3.rs",
)


def flow_lints(status, out, err):
    """clippy as the CI runs it: no error, and no warning in the files of
    PM3 (warnings elsewhere belong to other work)."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of PM3"
    return not here, note if not here else f"{len(here)} warnings, the first {here[0].strip()}"


def storage_rows(run):
    import csv
    with open(run / "storage.csv") as f:
        rows = list(csv.reader(line for line in f if not line.startswith("#")))
    head = rows[0]
    return [dict(zip(head, map(float, r))) for r in rows[1:]]


def store(status, out, err):
    """The coarse 3D store: the run's heat balance closed, the utilisation
    and the thermocline rising over time, the developing-flow Nu above the
    fully developed 2.98, the bricks giving heat to the housing."""
    if status != 0:
        return False, last_line(err)
    run = WORK / "store3d"
    rows = storage_rows(run)
    result = json.loads((run / "flow.json").read_text())
    s = result["solves"][0]
    heat = s["transient"]["heat_relative_max"]
    e = next(x["energy"] for x in s["scalars"] if x.get("energy"))
    p = e["porous"][0]
    util = [r["stack_utilisation"] for r in rows]
    front = [r["stack_front"] for r in rows]
    nu = rows[-1]["stack_nusselt"]
    checks = [
        ("heat balance", heat < 1e-6),
        ("utilisation rises", all(b >= a - 1e-12 for a, b in zip(util, util[1:]))),
        ("utilisation in band", 0.3 < util[-1] < 0.7),
        ("front moves down", front[-1] > 0.2),
        ("developing Nu", 3.0 < nu < 4.5),
        ("housing heated", p.get("contact", 0.0) > 0.0),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"utilisation {util[-1]:.3f}, thermocline {front[-1] * 100:.1f} cm deep, Nu {nu:.2f}, "
        f"to housing {p.get('contact', 0.0):.0f} W, heat balance {heat:.1e}"
    )
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def schumann(status, out, err):
    """Schumann's bed of PM2 still runs with its closed balance."""
    if status != 0:
        return False, last_line(err)
    s = json.loads((WORK / "schumann" / "flow.json").read_text())["solves"][0]
    heat = s["transient"]["heat_relative_max"]
    return heat < 1e-9, f"heat balance {heat:.1e} (below 1e-9)"


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    foehn = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    print("Porous plan PM3: honeycomb heat stores (D273 to D275)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step(
        "lints of the flow crate",
        ["cargo", "clippy", "-p", "foehncraft-flow", "--all-targets", "--locked"],
        flow_lints,
    )
    step(
        "tests of PM3",
        ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow2", "--", "porous_pm3::"],
        tests(7),
    )
    step(
        "tests of PM1, porous unit tests",
        ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--lib", "--test", "flow2", "--", "porous"],
        tests(10),
    )
    step(
        "tests of PM2 and one temperature",
        ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow", "--", "porous"],
        tests(5),
    )
    step(
        "3D store, coarse (gallery 407p)",
        [
            foehn, "flow", "examples/cases/flow/porous_storage_stack_3d.toml", "--out", str(WORK / "store3d"),
            "--set", "mesh.generate.cells=[14,14,45]", "--set", "time.end_time=3000",
            "--set", "output.vtkhdf=false",
        ],
        store,
    )
    step(
        "Schumann's bed (gallery 275)",
        [foehn, "flow", "examples/cases/flow/porous_schumann.toml", "--out", str(WORK / "schumann")],
        schumann,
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
    step(
        "image sizes",
        [sys.executable, "-m", "tools.docs.images", "--check"],
        exit_ok("images carry their size"),
    )
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
