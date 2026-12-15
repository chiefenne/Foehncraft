"""One command that checks the relief plate moved by the flow of relief
valve stage RV2 (gallery and recipe 419) on this machine.

    python3 tools/check/relief_valve_flow.py

It builds foehn, runs the unit tests of the coupling (morphing weights,
the least-squares gradients without the cells across a closed seal) and
the flow tests (pop-off with the net force, a closed seal holds the box,
the settings refused with MOV010, a restart continued bit for bit), the
morphing benchmark, then the cold blowdown case through the CLI (about
4 000 steps: 15 to 30 minutes) and judges it:

    lift-off                 in the first step (the force at the seat is
                             (p_box - p_out) 0.5 m = 39.3 kN/m against 25 kN/m)
    mass                     the ledger of every step closes to 1e-5 (the outer
                             tolerance of the case is 1e-6)
    body                     the work ledger of the plate closes to 1e-6 of
                             the spring energy at the stop
    box pressure             inside the band of the own 0D model driven by
                             the lift of the run, discharge coefficient 0.6 to
                             1.0, from 10 ms on (before that the waves in the
                             box move the probe more than the band is wide)
    reseating                the plate strikes its seat again, the seal
                             closes, and the box ends at the set pressure of
                             the valve, p_out + preload/0.5 m = 1.513 bar,
                             within -0.5 % and +1 %

then draws the gallery pictures. It prints one line per step: PASS or FAIL
and the numbers. Logs and results go to target/relief-valve-flow-check/.
The last line says whether every step passed; the exit status is 0 only
then.

Needs Python 3 with numpy and cargo; the picture step also needs
matplotlib and h5py. `--only WORDS` runs the build and then only the steps
whose name contains one of the words; `--profile ci` builds with the `ci`
profile instead of `release`.
"""

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.plot import relief_valve_0d  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "relief-valve-flow-check"
CASE = REPO / "examples" / "cases" / "flow" / "relief_valve_cold_blowdown.toml"
RUN = "blowdown"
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


def bench(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    rows = {}
    for line in out.splitlines():
        m = re.search(r"BENCH (\S+) ratio (\S+) nonorth (\S+) aspect (\S+) folds-at (\S+)", line)
        if m:
            rows[m.group(1)] = (float(m.group(2)), float(m.group(3)), m.group(5))
    h = rows["harmonic"]
    folds = 1e9 if h[2] == "none" else float(h[2].rstrip("m"))
    ok, miss = all_of([("harmonic keeps every face at the stop", folds > 40.0 and h[0] > 0.1),
                       ("three methods", all(k in rows for k in ("harmonic", "distance", "idw")))])
    text = "; ".join(f"{k} ratio {v[0]:.2f}, {v[1]:.0f} deg, folds at {v[2]}" for k, v in rows.items()
                     if k != "mesh-file")
    return ok, f"at the 40 mm stop: {text}{miss}"


def blowdown(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    r = json.loads((WORK / RUN / "result.json").read_text())
    s = r["solves"][0]
    b = s["transient"]["mesh_motion"]["body"]
    first = b["events"][0]
    mass = s["balance"]["largest_mass_relative"]
    spring_energy = 0.5 * 5.0e5 * 0.04 ** 2 + 2.5e4 * 0.04
    ledger = abs(b["ledger_defect"]) / spring_energy
    ok, miss = all_of([
        ("lift-off in the first step", first[1] == "lift-off" and first[0] <= 2e-5),
        ("mass ledger", mass < 1e-5),
        ("body ledger", ledger < 1e-6),
        ("ran to the end", abs(s["transient"]["time"] - 0.08) < 1e-9),
    ])
    return ok, (f"lift-off at {first[0] * 1e3:.2f} ms, largest lift {b['lift_max'] * 1e3:.1f} mm, "
                f"{b['impacts']} impacts, mass ledger {mass:.1e}, body ledger {ledger:.1e}{miss}")


def box_band(status, out, err):
    body = table(WORK / RUN / "body_relief_plate.csv")
    probes = table(WORK / RUN / "probes.csv")
    lift = [(float(x["time"]), float(x["lift"]), x["sealed"] == "1") for x in body]
    end = lift[-1][0]
    lo = relief_valve_0d.run(cd=0.6, end=end, dt=2e-6, table=lift)["rows"]
    hi = relief_valve_0d.run(cd=1.0, end=end, dt=2e-6, table=lift)["rows"]

    def at(rows, t):
        return min(rows, key=lambda x: abs(x[0] - t))[1]

    def probe(t, half=5e-4):
        v = [float(x["box_p"]) for x in probes if abs(float(x["time"]) - t) <= half]
        return sum(v) / len(v)

    worst, notes = 0.0, []
    inside = True
    for t in (0.01, 0.02, 0.04, 0.06, 0.079):
        p, a, c = probe(t), at(hi, t), at(lo, t)
        # how far inside the band: 0 at the Cd 1.0 edge, 1 at the Cd 0.6 edge
        f = (p - a) / (c - a) if c != a else 0.5
        inside = inside and -0.02 <= f <= 1.02
        notes.append(f"{t * 1e3:.0f} ms {p / 1e5:.4f} bar [{a / 1e5:.4f}, {c / 1e5:.4f}]")
    return inside, ", ".join(notes) + ("" if inside else "; OUT OF BAND")


def reseat(status, out, err):
    body = table(WORK / RUN / "body_relief_plate.csv")
    probes = table(WORK / RUN / "probes.csv")
    r = json.loads((WORK / RUN / "result.json").read_text())
    events = r["solves"][0]["transient"]["mesh_motion"]["body"]["events"]
    seat = [e[0] for e in events if e[1] == "seat-impact"]
    closed = [float(x["time"]) for x in body if x["sealed"] == "1"]
    p_set = P_OUT + 2.5e4 / 0.5
    tail = [float(x["box_p"]) for x in probes if float(x["time"]) >= 0.0795]
    p_end = sum(tail) / len(tail)
    off = (p_end - p_set) / p_set
    ok, miss = all_of([
        ("back on the seat", bool(seat)),
        ("seal closed", bool(closed)),
        ("set pressure", -0.005 <= off <= 0.01),
    ])
    first = f"{seat[0] * 1e3:.1f} ms" if seat else "never"
    shut = f"{closed[0] * 1e3:.1f} ms" if closed else "never"
    return ok, (f"first seat strike {first}, seal first closed {shut}, {len(seat)} seat strikes; "
                f"box {p_end / 1e5:.4f} bar at the end, {off * 100:+.2f} % from the set pressure{miss}")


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
    print(f"Relief plate moved by the flow (RV2). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("coupling unit tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "valve::"],
             tests(4))
        step("flow tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow",
                                                       "relief_valve::"], tests(4))
        step("morphing benchmark", ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib",
                                                               "valve::tests::morphing_benchmark", "--",
                                                               "--nocapture"], bench)
        step("cold blowdown run", [FOEHN, "--quiet", "flow", str(CASE), "--out", str(WORK / RUN)], blowdown)
        step("box pressure in the 0D band", [], box_band, needs=(f"{RUN}/body_relief_plate.csv",))
        step("reseated at the set pressure", [], reseat, needs=(f"{RUN}/body_relief_plate.csv",))
        step("pictures",
             [sys.executable, "-m", "tools.plot.relief_valve_flow", str(WORK / "pictures"), str(WORK / RUN)],
             pictures(["relief_valve_flow_speed.png", "relief_valve_flow_pressure.png",
                       "relief_valve_flow_history.png"]), needs=(f"{RUN}/fields_000600.vtkhdf",))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
