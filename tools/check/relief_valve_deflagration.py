"""One command that checks the hydrogen deflagration and the spring mass of
relief valve stages RV4 and RV5 (gallery and recipe 421) on this machine.

    python3 tools/check/relief_valve_deflagration.py

It builds foehn, runs the unit tests of the deflagration model (the
fresh and burnt state from the elements, the burning speed with pressure,
wrinkling and turbulence) and the body tests with the spring mass (a 2 kg
plate on a 6 kg spring oscillates as 4 kg, the share of a conical spring,
the refused settings), then the closed box (2 400 steps: 5 to 10 minutes)
and the vented container (2 500 steps: 20 to 40 minutes) through the CLI
and judges them:

    closed box               all the hydrogen burns, the mass closes, and the
                             end pressure lies within 1 % of the exact
                             adiabatic isochoric complete combustion pressure
                             (tools/plot/deflagration_vessel_exact.py, 6.65 bar)
    container                the plate pops off at its opening pressure
                             (preload and weights over the 1.2 m inside the
                             seal), lifts, the flame leaves through the vent,
                             the container overpressure stays far below the
                             closed-box rise, the plate's work ledger closes

then draws the gallery pictures and the animation. It prints one line per
step: PASS or FAIL and the numbers. Logs and results go to
target/relief-valve-deflagration-check/. The last line says whether every
step passed; the exit status is 0 only then.

Needs Python 3 with numpy and cargo; the picture step also needs
matplotlib, h5py and pillow. `--only WORDS` runs the build and then only
the steps whose name contains one of the words; `--profile ci` builds with
the `ci` profile instead of `release`.
"""

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.plot import deflagration_vessel_exact as exact  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "relief-valve-deflagration-check"
BOX = REPO / "examples" / "cases" / "flow" / "hydrogen_deflagration_closed_box.toml"
VALVE = REPO / "examples" / "cases" / "flow" / "hydrogen_container_relief_valve.toml"
P_OUT = 101325.0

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


def table(path):
    lines = [ln for ln in open(path, encoding="utf-8") if not ln.startswith("#")]
    return list(csv.DictReader(lines))


def solve(run):
    return json.loads((WORK / run / "result.json").read_text())["solves"][0]


def box(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    case = tomllib.loads((WORK / "box" / "case.resolved.toml").read_text())
    _, p_exact, _ = exact.end_state(exact.start_cells(case))
    pm, lo, hi = exact.end_pressure(str(WORK / "box"))
    s = solve("box")
    h2 = next(x for x in s["scalars"] if x["name"] == "Y_H2")
    mass = s["balance"]["largest_mass_relative"]
    off = pm / p_exact - 1.0
    ok, miss = all_of([
        ("end pressure within 1 %", abs(off) < 0.01),
        ("hydrogen burnt", h2["max"] < 1e-4 and h2["min"] > -1e-4),
        ("mass ledger", mass < 1e-5),
    ])
    return ok, (f"end {pm / 1e5:.4f} bar against exact {p_exact / 1e5:.4f} bar ({off:+.2%}), "
                f"Y_H2 in [{h2['min']:.1e}, {h2['max']:.1e}], mass ledger {mass:.1e}{miss}")


def container(status, out, err):
    # the outer iterations of the vented run do not converge every step
    # (10 per step): its only failed end check may be the continuity of the
    # last step (RUN007, net mass flow out of the domain), as in CI
    # (tools/check/ci_cases.py ALLOWED_FAILURE); any other error fails
    if status not in (0, 2):
        return False, last_line(err or out)
    result = json.loads((WORK / "valve" / "result.json").read_text())
    errors = [d for d in result["diagnostics"] if d["severity"] == "error"]
    if any(not (d["code"] == "RUN007" and "net mass flow out of the domain" in d["message"]) for d in errors):
        return False, "failed checks: " + "; ".join(d["message"][-90:] for d in errors)
    s = solve("valve")
    b = s["transient"]["mesh_motion"]["body"]
    events = b["events"]
    off = [e for e in events if e[1] == "lift-off"]
    probes = table(WORK / "valve" / "probes.csv")
    p = [float(r["container_p"]) - P_OUT for r in probes]
    t_off = off[0][0] if off else None
    # the overpressure at lift-off: preload and the weights over the area inside the seal
    p_open = (1.2e4 + (30.0 + 4.5) * 9.81) / 1.2
    at_off = [float(r["container_p"]) - P_OUT for r in probes if t_off and abs(float(r["time"]) - t_off) <= 1.5e-4]
    # the spring's work up to the 15 cm stop
    energy = 0.5 * 6.0e4 * 0.15 ** 2 + 1.2e4 * 0.15
    ledger = abs(b["ledger_defect"]) / energy
    ok, miss = all_of([
        ("lift-off", bool(off)),
        ("at its opening pressure", bool(at_off) and abs(min(at_off, key=lambda v: abs(v - p_open)) - p_open)
         < 0.25 * p_open),
        ("vented: peak far below the closed box", max(p) < 3.0e5),
        ("lifted", b["lift_max"] > 0.02),
        ("body ledger", ledger < 1e-6),
        ("ran to the end", abs(s["transient"]["time"] - 0.25) < 1e-9),
        ("continuity of the last step", abs(s["mass_imbalance"]) < 2e-3),
    ])
    first = f"{t_off * 1e3:.1f} ms" if t_off else "never"
    return ok, (f"lift-off {first} (opening at {p_open / 1e3:.1f} kPa), largest lift {b['lift_max'] * 1e3:.0f} mm, "
                f"peak overpressure {max(p) / 1e3:.0f} kPa, {b['impacts']} impacts, body ledger {ledger:.1e}, "
                f"last-step continuity {s['mass_imbalance']:.1e}{miss}")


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
    print(f"Hydrogen deflagration and the spring mass (RV4, RV5). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("deflagration unit tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib",
                                                                    "deflagration::"], tests(2))
        step("deflagration flow tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow",
                                                                    "deflagration::"], tests(2))
        step("body tests with spring mass", ["cargo", "test"] + cargo + ["-p", "foehncraft-structure", "--test",
                                                                        "structure", "bodies::"], tests(18))
        step("closed box against AICC", [FOEHN, "--quiet", "flow", str(BOX), "--out", str(WORK / "box")], box)
        step("vented container", [FOEHN, "--quiet", "flow", str(VALVE), "--out", str(WORK / "valve")], container)
        step("pictures", [[sys.executable, "-m", "tools.plot.relief_valve_deflagration", "box",
                           str(WORK / "pictures"), str(WORK / "box")],
                          [sys.executable, "-m", "tools.plot.relief_valve_deflagration", "valve",
                           str(WORK / "pictures"), str(WORK / "valve")]],
             pictures(["hydrogen_deflagration_box.png", "relief_valve_deflagration_fields.png",
                       "relief_valve_deflagration_frames.png", "relief_valve_deflagration_history.png",
                       "relief_valve_deflagration.gif"]), needs=("valve/result.json",))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
