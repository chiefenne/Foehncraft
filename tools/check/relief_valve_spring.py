"""One command that checks the coil springs of relief valve stage RV9 (gallery
and recipe 532) on this machine.

    python3 tools/check/relief_valve_spring.py

It builds foehn, runs the tests of the coils (the exact curved wire, a cone
against the closed law, the closing cylinder, the surge, the table of a body)
and of the tool, then the relief plate's conical spring through the CLI:

    spring of the relief plate   within 4 % of the closed law of a conical
                                 spring, stiffer with every coil that lands
    the plate on this spring     a body with the written table lifts when the
                                 force passes the preload, keeps its energy
                                 account

and draws the gallery pictures. It prints one line per step: PASS or FAIL
and the numbers. Logs and results go to target/relief-valve-spring-check/.
The last line says whether every step passed; the exit status is 0 only then.

Needs Python 3 with numpy, matplotlib and pillow, and cargo. `--only WORDS`
runs the build and then only the steps whose name contains one of the words;
`--profile ci` builds with the `ci` profile instead of `release`.
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.plot import coil_spring as plot  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "relief-valve-spring-check"
CASE = REPO / "examples" / "cases" / "structure" / "relief_valve_coil.toml"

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


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        missing = [n for n in names if not (WORK / "pictures" / n).exists()]
        return not missing, "wrote " + ", ".join(names) if not missing else "missing " + ", ".join(missing)

    return judge


def coil(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    s, r = plot.load(str(WORK / "coil"))
    p = np.asarray([q[:2] for q in r["points"]])[1:]
    away = p[:, 1] / plot.closed_law(p[:, 0]) - 1.0
    rate = np.diff(p[:, 1]) / np.diff(p[:, 0])
    seat, stop = (float(np.interp(s["installed"] + lift, p[:, 0], p[:, 1])) for lift in (0.0, 0.1))
    book = r["stiffness"] / r["textbook"] - 1.0
    ok, miss = all_of([
        ("within 4 % of the closed law", abs(away).max() < 0.04),
        ("first stiffness within 2 % of the text book", abs(book) < 0.02),
        ("stiffer at the end", rate[-1] > 3.0 * rate[0]),
        ("coils on the base", r["points"][-1][2][0] > 48),
    ])
    return ok, (f"{r['stiffness'] / 1e3:.2f} kN/m ({book:+.1%} from the text book), {seat / 1e3:.2f} kN at the seat, "
                f"{stop / 1e3:.2f} kN at the stop, {away.min():+.1%} to {away.max():+.1%} from the closed law{miss}")


PLATE = """[run]
name = "plate_on_the_coil"
end_time = 0.08
step = 1.0e-4

[[bodies]]
name = "plate"
axis = [0.0, 1.0, 0.0]
mass = 7.5
lift = [0.0, 0.1]
restitution = 0.3

[bodies.load]
force = "1.0e5 * t"

"""


def plate(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    with open(WORK / "plate" / "result.json") as f:
        b = json.load(f)["bodies"][0]
    s, r = plot.load(str(WORK / "coil"))
    p = np.asarray([q[:2] for q in r["points"]])
    exact = float(np.interp(s["installed"], p[:, 0], p[:, 1])) / 1.0e5
    ok, miss = all_of([
        ("lifts when the force passes the preload", abs(b["first_lift_off"] / exact - 1.0) < 1e-5),
        ("reaches the stop", b["max_lift"] > 0.0999),
        ("energy account", b["ledger_defect_relative"] < 1e-8),
    ])
    return ok, (f"lift-off at {b['first_lift_off'] * 1e3:.3f} ms (preload over ramp {exact * 1e3:.3f} ms), stop at "
                f"{(b['first_stop_impact'] or 0.0) * 1e3:.1f} ms, energy account {b['ledger_defect_relative']:.0e}{miss}")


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

    print(f"The coil springs of the relief plate (RV9). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the coils", ["cargo", "test"] + cargo + ["-p", "foehncraft-structure", "--test", "structure", "coils::"], tests(6))
        step("test of the tool", ["cargo", "test"] + cargo + ["-p", "foehncraft-tools", "--lib", "coil"], tests(1))
        (WORK / "coil.json").write_text(json.dumps({"case": str(CASE), "out": str(WORK / "coil")}))
        step("spring of the relief plate", [FOEHN, "call", "structure.coilcurve", "--input", str(WORK / "coil.json")], coil)
        if (WORK / "coil" / "spring.toml").exists():
            (WORK / "plate.toml").write_text(PLATE + (WORK / "coil" / "spring.toml").read_text())
        step("the plate on this spring", [FOEHN, "body", "run", str(WORK / "plate.toml"), "--out", str(WORK / "plate")], plate,
             needs=("plate.toml",))
        step("pictures", [sys.executable, "-m", "tools.plot.coil_spring", str(WORK / "coil"), str(WORK / "pictures")],
             pictures(["relief_valve_coil_shapes.png", "relief_valve_coil_curve.png", "relief_valve_coil.gif"]),
             needs=("coil/result.json",))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
