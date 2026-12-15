"""One command that checks the bodies on spring laws of relief valve stage
RV1 (gallery and recipe 417) on this machine.

    python3 tools/check/relief_valve_body.py

It builds foehn, runs the analytic tests of the body and its spring library
(crates/foehncraft-structure/tests/bodies.rs: spring-mass, damped
oscillator, pop-off at the preload, impact, Coulomb friction, conical
spring, series and parallel, tables, latch, restart, ledger) and the tool
test, then runs the catalogue cases through the CLI and judges them against
exact solutions:

    pop-off under a ramp     lift-off at P/(r A) = 30 ms                   1e-12 s
                             lift (r A/k)(tau - sin(w tau)/w)              1e-8 relative
    restart                  0 -> 25 ms -> 50 ms equals 0 -> 50 ms         bit for bit
    pressure pulse           ledger defect                                 1e-8 relative
                             reseated at the end, stop struck
    spring library           preload 300 N, series stiffness 17.6 kN/m + 5 kN/m  1e-6

then draws the gallery pictures. It prints one line per step: PASS or FAIL
and the numbers. Logs and results go to target/relief-valve-body-check/.
The last line says whether every step passed; the exit status is 0 only
then.

Needs Python 3 with numpy and cargo; the picture step also needs
matplotlib. `--only WORDS` runs the build and then only the steps whose name
contains one of the words; `--profile ci` builds with the `ci` profile
instead of `release`.
"""

import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "relief-valve-body-check"
CASES = REPO / "examples" / "cases" / "body"

results = []
only = []
FOEHN = ""


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(commands):
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    return status, out, err, time.time() - start


def step(name, commands, judge, needs=()):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    missing = [n for n in needs if not (WORK / n).exists()]
    if missing:
        note = "needs " + ", ".join(missing) + " of an earlier step: run the whole check once, without --only"
        log.write_text(f"{lines}\n[not run]\n{note}\n")
        results.append((name, False, log))
        print(f"FAIL  {name:<34} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    if sys.stdout.isatty():
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def body_run(case, out, *extra):
    return [FOEHN, "--quiet", "body", "run", str(case), "--out", str(WORK / out), *extra]


def result(out):
    return json.loads((WORK / out / "result.json").read_text())["bodies"][0]


def rows(out, body="relief_plate"):
    return list(csv.DictReader((WORK / out / f"{body}.csv").read_text().splitlines()))


def pop_off(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    r = result("pop_off")
    k, m, area, rate, pre = 2.0e5, 4.0, 0.05, 1.0e7, 1.5e4
    t0 = pre / (rate * area)
    w = math.sqrt(k / m)
    worst = 0.0
    for row in rows("pop_off"):
        t, x = float(row["time"]), float(row["lift"])
        tau = max(t - t0, 0.0)
        exact = rate * area / k * (tau - math.sin(w * tau) / w)
        if exact < 0.02:  # until the conical spring touches
            worst = max(worst, abs(x - exact) / max(exact, 1e-3))
    dt0 = abs(r["first_lift_off"] - t0)
    ok, miss = all_of([("lift-off time", dt0 < 1e-12), ("lift", worst < 1e-8)])
    return ok, f"lift-off {r['first_lift_off'] * 1e3:.6f} ms (|err| {dt0:.1e} s), lift rel. err {worst:.1e}{miss}"


def restart(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    a = rows("pop_off")[-1]
    b = rows("restart_second")[-1]
    same = all(a[c] == b[c] for c in ("time", "lift", "velocity", "impacts"))
    full = json.loads((WORK / "pop_off" / "restart.json").read_text())
    cont = json.loads((WORK / "restart_second" / "restart.json").read_text())
    bits = full["bodies"] == cont["bodies"] and full["steps"] == cont["steps"]
    return same and bits, f"end state {'equal' if bits else 'DIFFERS'} bit for bit, lift {b['lift']} m"


def pulse(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    r = result("pulse")
    d = r["ledger_defect_relative"]
    ok, miss = all_of([
        ("ledger", d < 1e-8),
        ("reseated", r["end"]["mode"] == "seated"),
        ("stop struck", r["first_stop_impact"] is not None),
    ])
    return ok, (f"lift-off {r['first_lift_off'] * 1e3:.2f} ms, max lift {r['max_lift'] * 1e3:.2f} mm, "
                f"{r['end']['impacts']} impacts, ledger {d:.1e}{miss}")


def library(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    r = json.loads(out)
    r = r.get("result", r)
    p = r["points"]
    k0 = p[0]["stiffness"]
    exact = 2.0e4 * 1.5e5 / (2.0e4 + 1.5e5) + 5.0e3
    ok, miss = all_of([("preload", abs(r["preload"] - 300.0) < 1e-6),
                       ("stiffness at the seat", abs(k0 / exact - 1) < 1e-6)])
    return ok, f"preload {r['preload']:.1f} N, stiffness at the seat {k0:.1f} N/m (exact {exact:.1f}){miss}"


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
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Relief valve body check (RV1). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("body and spring tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-structure", "--test", "structure",
                                                                   "bodies::"], tests(15))
        step("tool test body.run", ["cargo", "test"] + cargo + ["-p", "foehncraft-tools", "--lib", "body::"], tests(2))
        step("pop-off at the preload", body_run(CASES / "relief_plate_pop_off.toml", "pop_off"), pop_off)
        half = WORK / "half.toml"
        half.write_text((CASES / "relief_plate_pop_off.toml").read_text().replace("end_time = 0.05", "end_time = 0.025"))
        step("restart bit for bit",
             [body_run(half, "restart_first"),
              body_run(CASES / "relief_plate_pop_off.toml", "restart_second", "--restart",
                       str(WORK / "restart_first" / "restart.json"))],
             restart, needs=("pop_off",))
        step("pressure pulse, ledger", body_run(CASES / "relief_plate_pulse.toml", "pulse"), pulse)
        step("spring library curve",
             [FOEHN, "--json", "body", "spring-curve", str(CASES / "spring_library.toml"), "--points", "11"], library)
        step("pictures",
             [sys.executable, "-m", "tools.plot.relief_valve_body", str(WORK / "pictures"), FOEHN,
              str(WORK / "picture-runs")],
             pictures(["relief_valve_body.png", "relief_valve_ledger.png"]))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
