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
- Both against each other, once the nozzles are shut: the radius of the
  covered area within 5 %, the mean thickness there and the
  greatest height within 10 %.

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
POUR = ROOT / "examples/cases/pour/syrup_two_nozzles.toml"
GRAVITY, DENSITY, SPACING, NOZZLES, DIAMETER = 9.81, 1400.0, 0.002, 2, 0.016
MASS, LOAD, RADIUS, THICKNESS = 0.01, 0.05, 0.05, 0.10
SHUT = 0.5  # s, the end of the flow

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


def judge_mass(solver, rows):
    """The mass of a run against the integral of the flow, and what left."""
    end = rows[-1]
    layer = NOZZLES * DENSITY * math.pi / 4 * DIAMETER**2 * SPACING
    band = layer if solver == "particles" else MASS * end["asked"]
    ok = abs(end["poured"] - end["asked"]) <= band and end["left"] <= 1e-3 * end["asked"]
    return ok, f"{1e3 * end['poured']:.2f} of {1e3 * end['asked']:.2f} g, band {1e3 * band:.2f} g, left {1e3 * end['left']:.3f} g"


def judge_load(rows):
    last = [r for r in rows if r["time"] > rows[-1]["time"] - 0.1 + 1e-9]
    load = sum(r["load"] for r in last) / len(last)
    weight = sum(r["volume"] for r in last) / len(last) * DENSITY * GRAVITY
    off = load / weight - 1
    return abs(off) <= LOAD, f"{load:.4f} N, weight {weight:.4f} N, {100 * off:+.1f} % (band {100 * LOAD:.0f} %)"


def judge_same(a, b):
    """Both solvers at every time after the nozzles are shut."""
    worst = {"radius": 0.0, "mean_height": 0.0, "height": 0.0}
    pairs = 0
    for p in a:
        q = min(b, key=lambda r: abs(r["time"] - p["time"]))
        if p["time"] < SHUT + 0.049 or abs(q["time"] - p["time"]) > 0.005:
            continue
        pairs += 1
        for k in worst:
            off = q[k] / p[k] - 1
            worst[k] = off if abs(off) > abs(worst[k]) else worst[k]
    ok = pairs >= 5 and abs(worst["radius"]) <= RADIUS and abs(worst["mean_height"]) <= THICKNESS and abs(worst["height"]) <= THICKNESS
    end = f"at the end {1e3 * a[-1]['radius']:.1f} and {1e3 * b[-1]['radius']:.1f} mm radius, greatest height {1e3 * a[-1]['height']:.1f} and {1e3 * b[-1]['height']:.1f} mm"
    return ok, f"{pairs} times: radius {100 * worst['radius']:+.1f} % (band {100 * RADIUS:.0f} %), mean thickness {100 * worst['mean_height']:+.1f} % and greatest height {100 * worst['height']:+.1f} % (band {100 * THICKNESS:.0f} %); {end}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--only", default="", help="run only the steps whose name holds one of these words (commas): plan, pour")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    p.add_argument("--runs", type=Path, metavar="DIR", help="judge the runs of `pour.run` in this folder instead of new ones")
    a = p.parse_args()
    only.extend(w.strip().lower() for w in a.only.split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = a.binary.resolve() if a.binary else TARGET / "release" / ("foehn.exe" if os.name == "nt" else "foehn")
    if not a.binary and not step("build foehn", ["cargo", "build", "--release", "-p", "foehncraft-cli"], lambda _: (True, str(foehn))):
        return finish()
    if chosen("plan"):
        out = WORK / "plan"
        made = step("plan: a case for each solver", call(foehn, "pour.plan", {"pour": str(POUR), "out": str(out)}), lambda _: (all((out / f"{s}.toml").is_file() for s in ("particles", "vof")), "particles.toml, vof.toml"))
        if made:
            step("plan: the volume of fluid accepts it", [foehn, "flow", out / "vof.toml", "--check"], lambda _: (True, "foehn flow --check"))
    if chosen("pour"):
        out = a.runs.resolve() if a.runs else WORK / "runs"
        tool = "pour.report" if a.runs else "pour.run"
        name = "pour with both solvers"
        if step(name, call(foehn, tool, {"pour": str(POUR), "out": str(out)}), lambda _: ((out / "pour.json").is_file(), str(out))):
            runs = {r["solver"]: r["rows"] for r in json.loads((out / "pour.json").read_text(encoding="utf-8"))["runs"]}
            for solver, rows in runs.items():
                ok, text = judge_mass(solver, rows)
                report(ok, f"pour, {solver}: mass", text)
                ok, text = judge_load(rows)
                report(ok, f"pour, {solver}: load", text)
            ok, text = judge_same(runs["particles"], runs["vof"])
            report(ok, "pour: both solvers alike", text)
    return finish()


def finish():
    bad = [n for n, ok in results if not ok]
    print(f"{len(bad)} OF {len(results)} STEPS FAILED: " + ", ".join(bad) if bad else f"ALL {len(results)} STEPS PASSED", flush=True)
    return 1 if bad or not results else 0


if __name__ == "__main__":
    sys.exit(main())
