"""One command that checks elastic structures that the flow bends (stage
MS6, gallery and recipe 529).

    python3 tools/check/structure_coupling.py [--profile ci] [--only WORDS]

It builds foehn and the tests, runs the tests of the interface map and the
coupled structure, the mesh motion benchmark on the reed and the tests of
the coupled flow, then the three cases:

* the elastic bottom of a liquid layer over two periods against its exact
  motion (every point within 1 % of the amplitude), the mass of the domain
  with the volume that the walls sweep (10⁻⁹ of the largest flow), and
  the energy of the structure against the work done on it (10⁻³);
* the elastic flag of Turek and Hron 2006, FSI1: drag 14.295 N/m (within
  0.5 %), lift 0.7638 N/m (1 %) and the lift of the tip 0.8209 mm (2 %);
* the reed valve: every step coupled, the tip reaches the stop, the reed
  comes back to its seat, the mass closes;

and draws the pictures (needs `pip install matplotlib h5py numpy`). Prints
one line per step: PASS or FAIL, the step, the numbers and the seconds,
and ends with "ALL N STEPS PASSED". The runs take about 15 minutes on four
cores. Logs and results: target/structure-coupling-check/. Exit status 0
only when every step passed.
"""

import csv
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "structure-coupling-check"
CASES = REPO / "examples" / "cases" / "flow"
PICTURES = ["structure_coupling_reed.png", "structure_coupling_flag.png", "structure_coupling_histories.png"]
# Turek & Hron 2006, FSI1
DRAG, LIFT, TIP = 14.295, 0.7638, 0.8209e-3
DEPTH = 0.01

profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
only = sys.argv[sys.argv.index("--only") + 1].lower().split(",") if "--only" in sys.argv else None
cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
results = []


def step(name, command, judge):
    if only and results and not any(w in name.lower() for w in only):
        return True
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    secs = time.time() - start
    out = done.stdout + done.stderr
    log = WORK / f"{len(results) + 1:02d}-{re.sub(r'[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(out, encoding="utf-8")
    try:
        ok, note = judge(done, out)
    except (OSError, KeyError, IndexError, StopIteration, TypeError, ValueError) as e:
        ok, note = False, f"no result ({type(e).__name__}: {e})"
    results.append(ok)
    tail = "" if ok else f"   -> {log}"
    print(f"{'PASS' if ok else 'FAIL'}  {name:<30} {note}  [{secs:.0f} s]{tail}", flush=True)
    return ok


def built(done, _):
    return done.returncode == 0, "built" if done.returncode == 0 else "build failed"


def tests(least):
    def judge(done, out):
        p = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        f = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = done.returncode == 0 and f == 0 and p >= least
        return ok, f"{p} passed, {f} failed" + ("" if p >= least else f" (at least {least})")

    return judge


def bench(done, out):
    lines = re.findall(r"BENCH (\S+) ratio (\S+) nonorth (\S+) folded \d+ folds-at (\S+) closed (\S+)", out)
    note = "folds at a tip lift of: " + ", ".join(f"{n} {'above 2mm' if a == 'none' else a}" for n, _, _, a, _ in lines)
    return done.returncode == 0 and len(lines) == 4, note


def table(run, name):
    lines = [ln for ln in open(WORK / run / name, encoding="utf-8") if not ln.startswith("#")]
    return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(lines)]


def summary(run):
    solve = json.loads((WORK / run / "result.json").read_text(encoding="utf-8"))["solves"][0]
    return solve["transient"]["mesh_motion"]["structure"]


def mass(run):
    return max(abs(r["mass_relative"]) for r in table(run, "balance.csv"))


def beam(done, _):
    import numpy as np

    sys.path.insert(0, str(REPO))
    from tools.plot.structure_coupling import exact_beam

    rows = table("beam", "structure_strip.csv")
    t = np.array([r["time"] for r in rows])
    u = np.array([r["uy_end"] for r in rows])
    exact = exact_beam(t)
    worst = float(np.max(np.abs(u - exact)) / np.max(exact))
    s, m = summary("beam"), mass("beam")
    lost = abs(rows[-1]["numerical"]) / max(r["strain"] for r in rows)
    ok = done.returncode == 0 and worst < 0.01 and m < 1e-9 and lost < 1e-3 and s["unconverged_steps"] == 0
    return ok, (f"error {worst * 100:.2f} % of the amplitude, {s['passes_mean']:.1f} passes per step, "
                f"mass {m:.0e}, energy {lost:.0e}")


def flag(done, _):
    # the force on the cylinder and the flag, per metre depth
    last = table("flag", "forces.csv")[-1]
    drag = sum(v for k, v in last.items() if k in ("cylinder_fx", "flag_fx")) / DEPTH
    lift = sum(v for k, v in last.items() if k in ("cylinder_fy", "flag_fy")) / DEPTH
    tip = table("flag", "structure_flag.csv")[-1]["uy_A"]
    ok = (done.returncode == 0 and abs(drag / DRAG - 1) < 0.005 and abs(lift / LIFT - 1) < 0.01
          and abs(tip / TIP - 1) < 0.02)
    return ok, (f"drag {drag:.3f} ({DRAG}), lift {lift:.4f} ({LIFT}), tip {tip * 1e3:.4f} mm "
                f"({TIP * 1e3:.4f})")


def reed(done, _):
    rows = table("reed", "structure_reed.csv")
    s, m = summary("reed"), mass("reed")
    top = max(rows, key=lambda r: r["uy_tip"])
    stop = next((r["time"] for r in rows if r["contact_stop"] != 0), None)
    seat = next((r["time"] for r in rows if r["contact_seat"] != 0 and r["time"] > top["time"]), None)
    ok = (done.returncode == 0 and s["unconverged_steps"] == 0 and stop is not None and seat is not None
          and m < 1e-9)
    ms = lambda t: "never" if t is None else f"{t * 1e3:.1f} ms"
    return ok, (f"stop {ms(stop)}, seat {ms(seat)}, largest lift {top['uy_tip'] * 1e3:.3f} mm, "
                f"{s['passes_mean']:.1f} passes per step (max {s['passes_max']}), mass {m:.0e}")


def pictures(done, _):
    missing = [n for n in PICTURES if not (WORK / "pictures" / n).exists()]
    ok = done.returncode == 0 and not missing
    return ok, f"{len(PICTURES)} pictures in {WORK / 'pictures'}" if ok else f"missing {missing}"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Elastic structures in a flow ({profile} build). Logs: {WORK}/\n")
    if not step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        print("\nFAILED: 1 of 1 steps (the build); nothing else ran")
        return 1
    test = ["cargo", "test"] + cargo
    step("test: map and structure", test + ["-p", "foehncraft-structure", "--test", "structure", "coupling::"], tests(5))
    step("test: mesh motion of a reed", test + ["-p", "foehncraft-flow", "--lib", "fsi::", "--", "--nocapture"], bench)
    step("test: flow and structure", test + ["-p", "foehncraft-flow", "--test", "flow", "structure_coupling::"], tests(4))
    foehn = str(TARGET / profile / ("foehn.exe" if os.name == "nt" else "foehn"))

    def case(name):
        return [foehn, "flow", str(CASES / f"fsi_{name}.toml"), "--out", str(WORK / name.split("_")[-1])]

    step("case: elastic bottom", [*case("liquid_beam"), "--threads", "1"], beam)
    step("case: elastic flag (FSI1)", case("flag"), flag)
    run = case("reed_valve")
    run[-1] = str(WORK / "reed")
    step("case: reed valve", run, reed)
    step("pictures", [sys.executable, "-m", "tools.plot.structure_coupling", str(WORK / "pictures"),
                      str(WORK / "beam"), str(WORK / "flag"), str(WORK / "reed")], pictures)
    n, ok = len(results), sum(results)
    print()
    print(f"ALL {n} STEPS PASSED" if ok == n else f"{n - ok} OF {n} STEPS FAILED")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
