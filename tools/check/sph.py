"""One command that checks the particle module (step 40, L56) on this machine.

    python3 tools/check/sph.py
    python3 tools/check/sph.py --only drum

It builds foehn, checks the formatting, runs the kernel tests and the tests
of the solver (still water, rotating cylinders, the collapsing column of
Martin & Moyce, the particle start, the same bits for one and three
threads), runs the cases of gallery 471 and draws their pictures, and
checks the kernel rules and the verification grades. It prints one line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/sph-check/NN-step.log, the runs and pictures below the
same folder. The last line says whether every step passed; the exit status
is 0 only then. It writes only below target/.

The pictures need `pip install matplotlib h5py numpy`. `--only WORDS` runs
the build and then only the steps whose name contains one of the words
(separated by commas).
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
WORK = TARGET / "sph-check"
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


def case(name, energy_falls=True):
    """Runs a case of examples/cases/sph; the run ends in time and loses no particle."""

    def judge(status, out, err):
        result = json.loads((WORK / name / "result.json").read_text(encoding="utf-8"))
        s = result["summary"]
        rows = (WORK / name / "sph.csv").read_text(encoding="utf-8").split()
        head = rows[0].split(",")
        k, p = head.index("kinetic_energy"), head.index("potential_energy")
        energy = [float(r.split(",")[k]) + float(r.split(",")[p]) for r in (rows[1], rows[-1])]
        good = status == 0 and s["lost"] == 0 and (not energy_falls or energy[1] <= energy[0])
        return good, (
            f"{s['particles']} particles, {s['steps']} steps, {s['lost']} lost, "
            f"{s['particle_steps_per_second'] * 1e-6:.2f} million particle steps per second"
        )

    given = WORK / f"{name}.json"
    given.write_text(json.dumps({"case": f"examples/cases/sph/{name}.toml", "out": str(WORK / name)}), encoding="utf-8")
    step(f"case {name}", [FOEHN, "call", "sph.run", "--input", str(given), "--json"], judge)


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print("Particles without a mesh (SPH, step 40)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step("kernel tests", [*CARGO, "-p", "foehncraft-kernels", "--lib", "--", "sph::"], tests(3))
    step("solver tests", [*CARGO, "-p", "foehncraft-sph", "--test", "sph"], tests(5))
    step("kernel rules", [sys.executable, "tools/check/kernels.py"], exit_ok("R10 holds"))
    case("water_column")
    case("rotating_cylinders", energy_falls=False)
    case("drum_with_bars", energy_falls=False)
    case("column_on_block")
    for kind, name in (
        ("column", "water_column"),
        ("cylinders", "rotating_cylinders"),
        ("drum", "drum_with_bars"),
        ("block", "column_on_block"),
    ):
        picture = f"sph_{name}.png"
        step(
            f"picture {name}",
            [sys.executable, "-m", "tools.plot.sph", kind, str(WORK / "pictures" / picture), str(WORK / name)],
            exit_ok(picture),
        )
    step("verification grades", [sys.executable, "-m", "tools.release.verification_status", "--check"], exit_ok("grades.json matches features.toml"))
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
