"""Honey and cement paste on a plate and on a curved surface, with both solvers (step 42, stage PO6).

    python3 tools/check/pour_spread.py                                # builds foehn, then about half an hour on 4 cores
    python3 tools/check/pour_spread.py --binary target/release/foehn  # with a foehn that is built already
    python3 tools/check/pour_spread.py --only paste

- Honey of 5 Pa s from a slot spreads over a plate as a thin pool that is fed
  at a constant rate. Its edge follows x = eta (g q^3 / 3 nu)^(1/5) t^(4/5)
  (Huppert 1982; eta from his equation, solved here). The slot is no line and
  the honey falls first, so the start of the clock is free: the slope of
  x^(5/4) over the time from 5 s on is compared, as the distance it stands
  for, within 5 %.
- Cement paste with a yield stress from a slot spreads and comes to rest. At
  rest the height is h = sqrt(2 B (L - x)) + pi/2 B with B = tau0 / (rho g)
  (Liu, Balmforth, Hormozi & Hewitt 2016, J. Non-Newtonian Fluid Mech. 238,
  65-79, eq. 9); the volume gives the half width L. Within 5 %, and the mean
  height from 10 mm beside the middle to 10 mm before the edge (one height of
  the pool) within 5 %. Without the second term, the pull along the layer,
  the pool would be 11 % wider: the layer is only 13 B high. The height in
  the middle is printed, not judged: there the formula has a ridge with a
  sharp edge, and it holds only where the slope does not turn.
- In both pools the mass poured is the integral of the flow (particles: to
  one layer of the nozzle, volume of fluid: to 1 %).
- A nozzle on a path pours honey over two hills (a surface from an STL
  file). Nothing exact is known here: the mass is the integral of the flow
  (particles to one layer, volume of fluid to 1 %), and from 1 s on both
  solvers agree in the radius of the covered area within 15 % (the nozzle is
  seven to eight particles or cells wide; on a plate they were 9 % apart
  with eight). At the end the surface bears the weight of the honey within 5 %.

There is no measurement of these pours. Every step prints PASS or FAIL, its
numbers and its seconds; the last line is "ALL N STEPS PASSED". Logs and
runs: target/pour-spread/.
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
WORK = TARGET / "pour-spread"
CASES = ROOT / "examples/cases/pour"
G = 9.81
NAMES = {"particles": "particles", "vof": "volume of fluid"}
# honey: density, viscosity, flow per side (m2/s), compared from here on (s)
HONEY = (1400.0, 5.0, 0.262 / 1400.0 / 2, 5.0)
# paste: density, yield stress
PASTE = (2100.0, 15.3)
# one layer of particles in the nozzle of the hills (kg)
LAYER = 1400.0 * math.pi / 4 * 0.025**2 / 300
# the same of the slots (kg/m)
SHEET = {"honey_pool": 1400.0 * 0.008 * 0.001, "paste_pool": 2100.0 * 0.01 * 0.001}
# the paste is compared this far from its middle and from its edge (m)
AWAY = 0.01
EDGE, WIDTH, HEIGHT, SAME, LOAD, MASS = 0.05, 0.05, 0.05, 0.15, 0.05, 0.01

results = []


def report(ok, name, text, seconds=0.0, log=None):
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:<44} {text}  [{seconds:.0f} s]" + ("" if ok or log is None else f"   -> {log}"), flush=True)
    return ok


def step(name, command, judge):
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=ROOT, capture_output=True, text=True, check=False)
    log = WORK / (re.sub("[^a-z0-9]+", "-", name.lower()).strip("-") + ".log")
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    ok, text = judge() if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
    return report(ok, name, text, time.time() - t0, log)


def fed_pool(n=20000, e=1e-4):
    """The shape f(y) of a pool in the plane that is fed at a constant rate,
    y = x / x_N from the edge inwards (Huppert 1982).

    (f^3 f')' + 4/5 y f' - 1/5 f = 0, with f = (12/5)^(1/3) (1 - y)^(1/3) at
    the edge."""
    c = (12 / 5) ** (1 / 3)
    y, f = [1 - e], [c * e ** (1 / 3)]
    q, h = 4 / 5 * f[0], (1 - e) / n  # q = -f^3 f'

    def rate(y, f, q):
        """Of f and q towards smaller y."""
        return q / f**3, 4 / 5 * y * q / f**3 + f / 5

    for _ in range(n):
        s, v = y[-1], f[-1]
        a = rate(s, v, q)
        b = rate(s - h / 2, v + h / 2 * a[0], q + h / 2 * a[1])
        d = rate(s - h / 2, v + h / 2 * b[0], q + h / 2 * b[1])
        g = rate(s - h, v + h * d[0], q + h * d[1])
        y.append(s - h)
        f.append(v + h / 6 * (a[0] + 2 * b[0] + 2 * d[0] + g[0]))
        q += h / 6 * (a[1] + 2 * b[1] + 2 * d[1] + g[1])
    return y, f


def huppert():
    """eta of that pool (1.01): (integral of f)^(-3/5)."""
    y, f = fed_pool()
    edge = 0.75 * f[0] * (1 - y[0])
    return (edge + sum((a - b) * (p + q) / 2 for a, b, p, q in zip(y, y[1:], f, f[1:]))) ** (-3 / 5)


def pool_at_rest(area):
    """Half width and height in the middle of a plastic layer with this area
    on each side."""
    density, stress = PASTE
    b = stress / (density * G)
    low, top = 0.0, 1.0
    for _ in range(60):
        wide = (low + top) / 2
        if 2 / 3 * math.sqrt(2 * b) * wide**1.5 + math.pi / 2 * b * wide < area:
            low = wide
        else:
            top = wide
    return wide, math.sqrt(2 * b * wide) + math.pi / 2 * b


def half(r):
    return 0.5 * (r["upper"][0] - r["lower"][0])


def honey(rows):
    import numpy as np

    density, viscosity, q, start = HONEY
    late = [r for r in rows if r["time"] >= start - 1e-6]
    t, x = np.array([r["time"] for r in late]), np.array([half(r) for r in late])
    slope, at = np.polyfit(t, x**1.25, 1)
    exact = huppert() ** 1.25 * (G * q**3 / (3 * viscosity / density)) ** 0.25
    off = (slope / exact) ** 0.8 - 1
    return abs(off) <= EDGE and len(t) > 5, f"edge {100 * off:+.1f} % against Huppert (band {100 * EDGE:.0f} %), {1e3 * x[0]:.0f} to {1e3 * x[-1]:.0f} mm, clock off by {-at / slope:+.2f} s, {len(t)} times"


def heights(run, solver, spacing=0.001):
    """Places (m) and heights of the liquid at the end of a plane run."""
    import numpy as np

    sys.path.insert(0, str(ROOT))
    from tools.plot.pour import files
    from tools.plot.pour_spread import field, speeds

    path = files(run, solver)[-1][1]
    if solver == "particles":
        x, _ = speeds(path)
        share = np.ones(len(x))
    else:
        x, share, _ = field(path)
    column = np.floor(x[:, 0] / spacing).astype(int)
    h = np.bincount(column - column.min(), share * spacing)
    return (np.arange(len(h)) + column.min() + 0.5) * spacing, h


def paste(rows, run, solver):
    import numpy as np

    end = rows[-1]
    wide, high = pool_at_rest(end["volume"] / 2)
    depth = PASTE[1] / (PASTE[0] * G)
    x, h = heights(run, solver)
    on = (abs(x) >= AWAY) & (abs(x) <= wide - AWAY)
    exact = np.sqrt(2 * depth * (wide - abs(x[on]))) + math.pi / 2 * depth
    a, b, middle = half(end) / wide - 1, h[on].sum() / exact.sum() - 1, end["height"] / high - 1
    before = min(rows, key=lambda r: abs(r["time"] - (end["time"] - 1)))
    return abs(a) <= WIDTH and abs(b) <= HEIGHT, f"half width {1e3 * half(end):.1f} of {1e3 * wide:.1f} mm, {100 * a:+.1f} % (band {100 * WIDTH:.0f} %), height {100 * b:+.1f} % (band {100 * HEIGHT:.0f} %), in the middle {1e3 * end['height']:.1f} of {1e3 * high:.1f} mm, {100 * middle:+.1f} % (not judged), {1e3 * (half(end) - half(before)):+.2f} mm in the last second"


def hills_mass(solver, rows):
    end = rows[-1]
    band = LAYER if solver == "particles" else MASS * end["asked"]
    weight = end["volume"] * 1400.0 * G
    last = [r["load"] for r in rows if r["time"] > end["time"] - 0.5 + 1e-9]
    off = sum(last) / len(last) / weight - 1
    ok = abs(end["poured"] - end["asked"]) <= band and abs(off) <= LOAD
    return ok, f"{1e3 * end['poured']:.2f} of {1e3 * end['asked']:.2f} g (band {1e3 * band:.2f} g), left {1e3 * end['left']:.2f} g, load {100 * off:+.1f} % off the weight (band {100 * LOAD:.0f} %)"


def hills_same(a, b):
    worst, pairs = 0.0, 0
    for p in a:
        q = min(b, key=lambda r: abs(r["time"] - p["time"]))
        if p["time"] < 1.0 - 1e-6 or abs(q["time"] - p["time"]) > 0.02:
            continue
        pairs += 1
        worst = max(worst, q["radius"] / p["radius"] - 1, key=abs)
    return pairs > 5 and abs(worst) <= SAME, f"{pairs} times: radius {100 * worst:+.1f} % (band {100 * SAME:.0f} %), at the end {1e3 * a[-1]['radius']:.1f} and {1e3 * b[-1]['radius']:.1f} mm"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--binary", type=Path, help="a foehn that is built already")
    p.add_argument("--profile", default="release", choices=["release", "ci"])
    p.add_argument("--only", default="", help="only the pours whose name holds one of these words, separated by commas")
    p.add_argument("--runs", type=Path, help="measure the runs of this folder (from --work) and run nothing")
    a = p.parse_args()
    only = [w for w in a.only.lower().split(",") if w]
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = a.binary.resolve() if a.binary else TARGET / a.profile / "foehn"
    if not a.binary and not step("build foehn", ["cargo", "build", "--locked", "--profile", a.profile, "-p", "foehncraft-cli"], lambda: (foehn.is_file(), str(foehn))):
        return 1
    for case, title in (("honey_pool", "honey pool"), ("paste_pool", "paste at rest"), ("honey_hills", "honey on hills")):
        if only and not any(w in title for w in only):
            continue
        out = (a.runs.resolve() if a.runs else WORK) / case
        body = WORK / f"{case}.json"
        body.write_text(json.dumps({"pour": str(CASES / f"{case}.toml"), "out": str(out)}), encoding="utf-8")
        tool = "pour.report" if a.runs else "pour.run"
        if not step(f"{title}: both solvers", [foehn, "call", tool, "--input", body], lambda out=out: ((out / "pour.json").is_file(), str(out))):
            continue
        rows = {r["solver"]: r["rows"] for r in json.loads((out / "pour.json").read_text(encoding="utf-8"))["runs"]}
        for solver, r in rows.items():
            judge = {"honey_pool": honey, "paste_pool": lambda r, s=solver, run=out: paste(r, run, s)}.get(case, lambda r, s=solver: hills_mass(s, r))
            ok, text = judge(r)
            report(ok, f"{title}, {NAMES[solver]}", text)
            if case != "honey_hills":
                end, band = r[-1], SHEET[case] if solver == "particles" else MASS * r[-1]["asked"]
                report(abs(end["poured"] - end["asked"]) <= band, f"{title}, {NAMES[solver]}: mass", f"{end['poured']:.3f} of {end['asked']:.3f} kg/m (band {band:.3f})")
        if case == "honey_hills":
            report(*(lambda r: (r[0], f"{title}: one solver against the other", r[1]))(hills_same(rows["particles"], rows["vof"])))
    failed = [n for n, ok in results if not ok]
    print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed or not results else 0


if __name__ == "__main__":
    sys.exit(main())
