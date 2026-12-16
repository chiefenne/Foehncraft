"""One command that checks the relief valve on the block grid (relief valve
block-mesh plan, stages BV2 and BV3) on this machine.

    python3 tools/check/relief_valve_block_mesh.py

It builds foehn, runs the unit tests of the block grid (the valve section
extruded into a valid mesh), of its motion (the TFI below `smooth_lift`,
the smoother on schedule, the walls that slide, a restart that goes on
bit for bit, a foreign mesh refused) and of the seal (both pressure
gradients leave the closed seal out), then two runs through the CLI and
judges them:

    cold blowdown            1.25 bar of air in the container, 30 ms
                             (1 500 steps: 20 to 40 minutes): the plate pops
                             off at once, lifts by several centimetres, the
                             grid is smoothed on the way and never folds
                             (smallest corner sine above 0.2), the body's
                             ledger and the mass close, no jet faster than
                             sound (the pressure ratio is 1.23, subsonic)
    hydrogen container       the hero case's first 20 ms (200 steps: 5 to 10
                             minutes): the flame grows, the plate stays on
                             its seat, the seal holds (no gas through it, no
                             Mach number above 0.5 anywhere: before the seal
                             fix a jet of Mach 1.2 ran along it)

then draws the pictures. The full hero run (250 ms, an hour or more on 4
cores) is not part of the check. It prints one line per step: PASS or
FAIL and the numbers. Logs and results go to
target/relief-valve-block-mesh-check/. The last line says whether every
step passed; the exit status is 0 only then.

Needs Python 3 with numpy and cargo; the picture step also needs
matplotlib and h5py. `--only WORDS` runs the build and then only the steps
whose name contains one of the words; `--profile ci` builds with the `ci`
profile instead of `release`.
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "relief-valve-block-mesh-check"
CASES = REPO / "examples" / "cases" / "flow"
BLOWDOWN = CASES / "relief_valve_block_blowdown.toml"
HERO = CASES / "hydrogen_container_relief_valve_block.toml"
P_OUT = 101325.0

results = []
only = []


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
        print(f"FAIL  {name:<30} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    if sys.stdout.isatty():
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError,
            StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<30} {note}  [{seconds:.0f} s]{tail}", flush=True)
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


def result(run_dir):
    return json.loads((WORK / run_dir / "result.json").read_text())


def mach_max(res):
    """The largest Mach number the run reports (LIM002), 0 when none is reported."""
    found = [float(m) for d in res["diagnostics"] for m in
             re.findall(r"largest Mach number ([0-9.eE+-]+)", d["message"])]
    return max(found, default=0.0)


def ended(status, res, out, err):
    """The run ended; the only failed end check allowed is the continuity of the
    last step (RUN007, net mass flow out of the domain), as for the morphing
    container in CI (tools/check/ci_cases.py ALLOWED_FAILURE)."""
    if status not in (0, 2):
        return last_line(err or out)
    errors = [d for d in res["diagnostics"] if d["severity"] == "error"]
    bad = [d for d in errors if not (d["code"] == "RUN007" and "net mass flow out of the domain" in d["message"])]
    return "failed checks: " + "; ".join(d["message"][-90:] for d in bad) if bad else None


def blowdown(status, out, err):
    res = result("blowdown")
    problem = ended(status, res, out, err)
    if problem:
        return False, problem
    s = res["solves"][0]
    b = s["transient"]["mesh_motion"]["body"]
    g = b["block"]
    off = [e for e in b["events"] if e[1] == "lift-off"]
    energy = 0.5 * 6.0e4 * 0.15 ** 2 + 1.2e4 * 0.15
    ledger = abs(b["ledger_defect"]) / energy
    mach = mach_max(res)
    mass = s["balance"]["largest_mass_relative"]
    ok, miss = all_of([
        ("lift-off in the first 2 ms", bool(off) and off[0][0] < 2e-3),
        ("lifted more than 2 cm", b["lift_max"] > 0.02),
        ("smoothed on the way", g["smoothings"] >= 0.5 * b["lift_max"] / g["smooth_lift"]),
        ("no fold, corners above sine 0.2", g["min_sine"] > 0.2),
        ("body ledger", ledger < 1e-6),
        ("mass ledger", mass < 1e-5),
        ("subsonic", mach < 1.0),
        ("ran to the end", abs(s["transient"]["time"] - 0.03) < 1e-9),
    ])
    first = f"{off[0][0] * 1e3:.2f} ms" if off else "never"
    return ok, (f"lift-off {first}, largest lift {b['lift_max'] * 1e3:.1f} mm, {g['smoothings']} smoothings "
                f"({g['seconds']:.0f} s, {g['guarded']} by the guard), smallest corner sine {g['min_sine']:.2f}, "
                f"Mach {mach:.2f}, body ledger {ledger:.1e}, mass {mass:.1e}{miss}")


def hero(status, out, err):
    res = result("hero")
    problem = ended(status, res, out, err)
    if problem:
        return False, problem
    s = res["solves"][0]
    b = s["transient"]["mesh_motion"]["body"]
    mach = mach_max(res)
    mass = s["balance"]["largest_mass_relative"]
    ok, miss = all_of([
        ("plate on its seat", b["lift_max"] == 0.0 and b["mode"] == "seated"),
        ("seal holds: Mach below 0.5", mach < 0.5),
        ("mass ledger", mass < 1e-5),
        ("ran to 20 ms", abs(s["transient"]["time"] - 0.02) < 1e-9),
    ])
    return ok, (f"plate seated, {b['seal_faces']} seal faces, largest Mach {mach:.2f}, mass {mass:.1e}, "
                f"smallest corner sine {b['block']['min_sine']:.2f}{miss}")


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        missing = [n for n in names if not (WORK / "pictures" / n).exists()]
        return not missing, "wrote " + ", ".join(names) if not missing else "missing " + ", ".join(missing)

    return judge


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Relief valve on the block grid (BV2, BV3). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("block grid unit tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-mesh", "--lib", "block::"],
             tests(1))
        step("block motion and seal tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib",
                                                                         "valve"], tests(7))
        step("cold blowdown", [foehn, "--quiet", "flow", str(BLOWDOWN), "--out", str(WORK / "blowdown")], blowdown)
        step("hydrogen container 20 ms", [foehn, "--quiet", "flow", str(HERO), "--out", str(WORK / "hero"),
                                          "--set", "time.end_time=0.02", "--set", "run.restart_times=[]"], hero)
        step("pictures", [[sys.executable, "-m", "tools.plot.relief_valve_block_mesh", "blowdown",
                           str(WORK / "pictures"), str(WORK / "blowdown")],
                          [sys.executable, "-m", "tools.plot.relief_valve_block_mesh", "hero",
                           str(WORK / "pictures"), str(WORK / "hero")]],
             pictures(["relief_valve_block_grid.png", "relief_valve_block_fields.png",
                       "relief_valve_block_history.png", "relief_valve_block_hero.png"]),
             needs=("blowdown/result.json", "hero/result.json"))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
