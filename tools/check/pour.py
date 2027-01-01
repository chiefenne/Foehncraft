"""One pour file for particles and for the volume of fluid (step 42, stage PO1).

    python3 tools/check/pour.py                                   # builds foehn, then some minutes on 4 cores
    python3 tools/check/pour.py --binary target/release/foehn     # with a foehn that is built already
    python3 tools/check/pour.py --only plan

- The pour file examples/cases/pour/syrup_two_nozzles.toml gives a case for
  each solver, and each solver accepts its case.
- Two round nozzles pour 54 g of a syrup of 5 Pa s onto a plate, with
  particles and as a volume of fluid. In each run the mass poured is the
  integral of the flow (particles: to one layer of every nozzle; volume of
  fluid: to 1 %), nothing leaves the region, and over the last 0.1 s the
  plate bears the weight of the liquid within 5 %.
- A slot pours the same syrup in two dimensions, 20 particles or cells
  across. While it pours, from 0.3 s on, both solvers give the radius of the
  covered area within 5 %, the mean thickness there and the greatest height
  within 10 %, and the load on the plate within 5 % of each other. The load
  is not held against the weight here: as long as a thick jet hangs on its
  opening, the opening bears a part of it. The mass is judged as above.
- The two nozzles have eight particles or cells across, and the lid of the
  mesh holds the last thread, which the particles let go. Their spread is
  printed for both solvers and not judged.

There is no measurement of this pour. Every step prints PASS or FAIL, its
numbers and its seconds; the last line is "ALL N STEPS PASSED". Logs and
runs: target/pour/.
"""

import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "pour"
CASES = ROOT / "examples/cases/pour"
# the mass of one layer of particles in all the nozzles (kg, in 2D kg/m)
LAYER = {"syrup_two_nozzles": 1400.0 * 2 * math.pi / 4 * 0.016**2 * 0.002, "syrup_slot": 1400.0 * 0.01 * 0.0005}
GRAVITY, DENSITY = 9.81, 1400.0
MASS, LOAD, RADIUS, THICKNESS = 0.01, 0.05, 0.05, 0.10
FROM = 0.3  # s, both solvers of the slot are compared from here on

results = []
only = []


def chosen(name):
    return not only or any(word in name.lower() for word in only)


def report(ok, name, text, seconds=0.0, log=None):
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:<42} {text}  [{seconds:.0f} s]" + ("" if ok or log is None else f"   -> {log}"), flush=True)
    return ok


def step(name, command, judge):
    """Runs a command; `judge` turns its output into (passed, text)."""
    sys.stdout.write(f"  ...  {name}\r")
    sys.stdout.flush()
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=ROOT, capture_output=True, text=True, check=False)
    log = WORK / f"{len(results) + 1:02}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = judge(r) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
    except (OSError, KeyError, ValueError, IndexError, ImportError, ZeroDivisionError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    return report(ok, name, text, time.time() - t0, log)


def call(foehn, tool, body):
    """The command of a tool, with its input in a file."""
    path = WORK / f"{tool}.json"
    path.write_text(json.dumps(body), encoding="utf-8")
    return [foehn, "call", tool, "--input", path]


def judge_mass(case, solver, rows):
    """The mass of a run against the integral of the flow, and what left."""
    end = rows[-1]
    band = LAYER[case] if solver == "particles" else MASS * end["asked"]
    ok = abs(end["poured"] - end["asked"]) <= band and end["left"] <= 1e-3 * end["asked"]
    return ok, f"{1e3 * end['poured']:.2f} of {1e3 * end['asked']:.2f} g, band {1e3 * band:.2f} g, left {1e3 * end['left']:.3f} g"


def last_rows(rows):
    return [r for r in rows if r["time"] > rows[-1]["time"] - 0.1 + 1e-9]


def judge_load(rows):
    last = last_rows(rows)
    load = sum(r["load"] for r in last) / len(last)
    weight = sum(r["volume"] for r in last) / len(last) * DENSITY * GRAVITY
    off = load / weight - 1
    return abs(off) <= LOAD, f"{load:.4f} N, weight {weight:.4f} N, {100 * off:+.1f} % (band {100 * LOAD:.0f} %)"


def judge_same(a, b):
    """Both solvers at every time of the report from `FROM` on."""
    worst = {"radius": 0.0, "mean_height": 0.0, "height": 0.0}
    pairs = 0
    for p in a:
        q = min(b, key=lambda r: abs(r["time"] - p["time"]))
        if p["time"] < FROM - 1e-6 or abs(q["time"] - p["time"]) > 0.005:
            continue
        pairs += 1
        for k in worst:
            off = q[k] / p[k] - 1
            worst[k] = off if abs(off) > abs(worst[k]) else worst[k]
    ok = pairs >= 4 and abs(worst["radius"]) <= RADIUS and abs(worst["mean_height"]) <= THICKNESS and abs(worst["height"]) <= THICKNESS
    end = f"at the end {1e3 * a[-1]['radius']:.1f} and {1e3 * b[-1]['radius']:.1f} mm radius, greatest height {1e3 * a[-1]['height']:.1f} and {1e3 * b[-1]['height']:.1f} mm"
    return ok, f"{pairs} times: radius {100 * worst['radius']:+.1f} % (band {100 * RADIUS:.0f} %), mean thickness {100 * worst['mean_height']:+.1f} % and greatest height {100 * worst['height']:+.1f} % (band {100 * THICKNESS:.0f} %); {end}"


def judge_loads(a, b):
    """The loads of both solvers while the jet still hangs on its opening."""
    a, b = (sum(r["load"] for r in last_rows(x)) / len(last_rows(x)) for x in (a, b))
    return abs(b / a - 1) <= LOAD, f"{a:.3f} N particles, {b:.3f} N volume of fluid, {100 * (b / a - 1):+.1f} % (band {100 * LOAD:.0f} %)"


def one(foehn, case, runs):
    """The steps of one pour file."""
    pour, short = CASES / f"{case}.toml", case.replace("_", " ")
    if chosen(f"plan {short}"):
        out = WORK / f"plan-{case}"
        made = step(f"plan {short}: a case for each solver", call(foehn, "pour.plan", {"pour": str(pour), "out": str(out)}), lambda _: (all((out / f"{s}.toml").is_file() for s in ("particles", "vof")), "particles.toml, vof.toml"))
        if made:
            step(f"plan {short}: accepted by foehn flow", [foehn, "flow", out / "vof.toml", "--check"], lambda _: (True, "foehn flow --check"))
    if chosen(f"pour {short}"):
        out = runs.resolve() / case if runs else WORK / case
        tool = "pour.report" if runs else "pour.run"
        if step(f"pour {short}: both solvers", call(foehn, tool, {"pour": str(pour), "out": str(out)}), lambda _: ((out / "pour.json").is_file(), str(out))):
            rows = {r["solver"]: r["rows"] for r in json.loads((out / "pour.json").read_text(encoding="utf-8"))["runs"]}
            for solver, of in rows.items():
                ok, text = judge_mass(case, solver, of)
                report(ok, f"pour {short}, {solver}: mass", text)
                if case != "syrup_slot":
                    ok, text = judge_load(of)
                    report(ok, f"pour {short}, {solver}: load", text)
            ok, text = judge_same(rows["particles"], rows["vof"])
            if case == "syrup_slot":
                report(ok, f"pour {short}: both solvers alike", text)
                ok, text = judge_loads(rows["particles"], rows["vof"])
                report(ok, f"pour {short}: the same load", text)
            else:
                print(f"      {short}, not judged: {text}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--only", default="", help="run only the steps whose name holds one of these words (commas): plan, pour")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    p.add_argument("--runs", type=Path, metavar="DIR", help="judge the runs in this folder, one folder for each pour file, instead of new ones")
    a = p.parse_args()
    only.extend(w.strip().lower() for w in a.only.split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = a.binary.resolve() if a.binary else TARGET / "release" / ("foehn.exe" if os.name == "nt" else "foehn")
    if not a.binary and not step("build foehn", ["cargo", "build", "--release", "-p", "foehncraft-cli"], lambda _: (True, str(foehn))):
        return finish()
    for case in LAYER:
        one(foehn, case, a.runs)
    return finish()


def finish():
    bad = [n for n, ok in results if not ok]
    print(f"{len(bad)} OF {len(results)} STEPS FAILED: " + ", ".join(bad) if bad else f"ALL {len(results)} STEPS PASSED", flush=True)
    return 1 if bad or not results else 0


if __name__ == "__main__":
    sys.exit(main())
