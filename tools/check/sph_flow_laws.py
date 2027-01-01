"""Flow laws of the particle solver and its implicit viscous step (step 42, stage PO3).

    python3 tools/check/sph_flow_laws.py                  # some minutes
    python3 tools/check/sph_flow_laws.py --only heap
    python3 tools/check/sph_flow_laws.py --binary target/release/foehn       # with a foehn that is built already

- Liquid between a standing outer and a turning inner cylinder (2D): an oil
  (examples/cases/sph/rotating_cylinders.toml with `viscous = "implicit"`),
  a liquid of a power law of index 0.5 and a paste with a yield stress
  (rotating_cylinders_paste.toml), which stands in the outer part of the gap.
  The stress M/(2 pi r^2) gives the exact torque and velocity of every law.
  Torque on both cylinders within 5 % (the band of the explicit step in the
  tests of the solver), velocity within 1 % of that of the cylinder (root
  mean square).
- A block of paste slumps on a plate and comes to rest (paste_heap.toml):
  the half width within 5 % of that of a heap whose slope its yield stress
  bears, h = sqrt(2 B (L - x)) + pi B/2 with B = tau_y/(rho g) (Liu,
  Balmforth, Hormozi & Hewitt 2016, J. Non-Newton. Fluid Mech. 238), the
  surface within 6 % of its height (root mean square), and the plate bears
  the weight within 1 %. A heap comes near its rest slowly: the same theory
  for a thin layer that still flows has it 7 % too narrow after 4 s and 3 %
  after 10 s, the end of the case.

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs and runs: target/sph-flow-laws/. The check reads
the particle files: it needs `pip install h5py numpy`.
"""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-flow-laws"
CASES = ROOT / "examples/cases/sph"
TORQUE, SPEED, WIDTH, SURFACE, LOAD = 0.05, 0.01, 0.05, 0.06, 0.01
INNER, OUTER, OMEGA = 0.05, 0.1, 10.0
OIL, THIN, PASTE, HEAP = "cylinders, oil", "cylinders, power law", "cylinders, paste", "heap of paste"
# the shear rate (1/s) of a stress (Pa)
SHEAR = {OIL: lambda t: t, THIN: lambda t: (t / 3.0) ** 2, PASTE: lambda t: (t - 15.0) * (t > 15.0)}


def case_text(name):
    if name == HEAP:
        return (CASES / "paste_heap.toml").read_text(encoding="utf-8")
    if name == OIL:
        return (CASES / "rotating_cylinders.toml").read_text(encoding="utf-8").replace('walls = "no-slip"', 'walls = "no-slip"\nviscous = "implicit"')
    text = (CASES / "rotating_cylinders_paste.toml").read_text(encoding="utf-8")
    if name == THIN:
        old = 'model = "herschel_bulkley"\nyield_stress = 15.0\nconsistency = 1.0\nindex = 1.0'
        if old not in text:
            raise ValueError("rotating_cylinders_paste.toml has another law")
        text = text.replace(old, 'model = "power_law"\nconsistency = 3.0\nindex = 0.5')
    return text


def rows(out):
    with (out / "sph.csv").open(encoding="utf-8") as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def exact(law):
    """Torque per metre (N), radii and velocity: the speed of turning falls
    from OMEGA at the inner cylinder to 0 at the outer one."""
    import numpy as np

    r = np.linspace(INNER, OUTER, 4001)

    def turning(torque):
        f = law(torque / (2 * np.pi * r * r)) / r
        return np.concatenate([np.cumsum(((f[1:] + f[:-1]) / 2 * np.diff(r))[::-1])[::-1], [0.0]])

    low, high = 0.0, 100.0
    for _ in range(60):
        m = (low + high) / 2
        low, high = (low, m) if turning(m)[0] > OMEGA else (m, high)
    return low, r, turning(low) * r


def cylinders(name, out):
    import numpy as np

    from tools.plot.sph import frames, read

    torque, r, u = exact(SHEAR[name])
    table = rows(out)
    late = [q for q in table if q["time"] > 0.75 * table[-1]["time"]]
    inner = -sum(q["inner_tz"] for q in late) / len(late) / torque - 1
    outer = sum(q["outer_tz"] for q in late) / len(late) / torque - 1
    x, liquid, v = read(frames(str(out))[-1][1], "velocity")
    x, v = x[liquid], v[liquid]
    at = np.hypot(x[:, 0], x[:, 1])
    e = (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / at - np.interp(at, r, u)
    rms = float(np.sqrt((e * e).mean())) / (OMEGA * INNER)
    ok = abs(inner) <= TORQUE and abs(outer) <= TORQUE and rms <= SPEED
    return ok, (
        f"exact torque {torque:.4f} N m/m: turning cylinder {100 * inner:+.1f} %, standing one {100 * outer:+.1f} % (band {100 * TORQUE:.0f}); "
        f"velocity {100 * rms:.2f} % of the cylinder's (band {100 * SPEED:.0f})"
    )


def heap_of(volume, stress, density, gravity=9.81):
    """Half width and height (m) at rest of a heap of `volume` (m2)."""
    b = stress / (density * gravity)
    low, high = 0.0, (0.75 * volume / math.sqrt(2 * b)) ** (2 / 3)
    for _ in range(60):
        half = (low + high) / 2
        area = 2 * ((2 * b * half) ** 1.5 / (3 * b) + math.pi * b / 2 * half)
        low, high = (half, high) if area < volume else (low, half)
    return low, math.sqrt(2 * b * low) + math.pi * b / 2


def heap(_, out):
    import numpy as np

    from tools.plot.sph import frames, read

    dx, density, stress, volume = 0.0025, 2000.0, 20.0, 0.1 * 0.05
    half, high = heap_of(volume, stress, density)
    x, liquid, v = read(frames(str(out))[-1][1], "velocity")
    x, v = x[liquid], v[liquid]
    wide = 0.5 * float(np.ptp(x[:, 0])) + dx / 2
    # the surface: half a spacing over the highest particle of every column of
    # two spacings (counting the particles of a column instead has a noise of
    # one in sixteen)
    n = math.ceil(half / (2 * dx))
    edge = np.arange(-n, n + 1) * 2 * dx
    top = [x[(x[:, 0] >= a) & (x[:, 0] < b), 1].max(initial=-dx / 2) + dx / 2 for a, b in zip(edge[:-1], edge[1:])]
    mid = 0.5 * (edge[1:] + edge[:-1])
    rest = stress / (density * 9.81)
    exact_top = np.where(np.abs(mid) < half, np.sqrt(np.maximum(0.0, 2 * rest * (half - np.abs(mid)))) + math.pi * rest / 2, 0.0)
    rms = float(np.sqrt(np.mean((np.array(top) - exact_top) ** 2))) / high
    table = rows(out)
    late = [q for q in table if q["time"] > 0.9 * table[-1]["time"]]
    load = -sum(q["plate_fy"] for q in late) / len(late) / (volume * density * 9.81) - 1
    ok = abs(wide / half - 1) <= WIDTH and rms <= SURFACE and abs(load) <= LOAD
    return ok, (
        f"half width {1e3 * wide:.1f} mm against {1e3 * half:.1f} mm at rest: {100 * (wide / half - 1):+.1f} % (band {100 * WIDTH:.0f}); "
        f"surface {100 * rms:.1f} % of its height of {1e3 * high:.1f} mm (band {100 * SURFACE:.0f}); load {100 * load:+.2f} % off the weight (band {100 * LOAD:.0f}); "
        f"fastest particle {1e3 * float(np.sqrt((v * v).sum(axis=1)).max()):.2f} mm/s"
    )


RUNS = {OIL: cylinders, THIN: cylinders, PASTE: cylinders, HEAP: heap}


def go(name, foehn, threads):
    """Runs and judges one case: (name, passed, text, seconds)."""
    t0 = time.time()
    out = WORK / name.replace(", ", "-").replace(" ", "-")
    out.mkdir(parents=True, exist_ok=True)
    case = out / "case.toml"
    case.write_text(case_text(name), encoding="utf-8")
    ask = out / "input.json"
    ask.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")
    r = subprocess.run([foehn, "call", "sph.run", "--input", str(ask)], cwd=ROOT, capture_output=True, text=True, check=False, env={**os.environ, "RAYON_NUM_THREADS": str(threads)})
    (out / "log.txt").write_text(f"[exit {r.returncode}]\n{r.stdout}\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = RUNS[name](name, out) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
        if r.returncode == 0:
            s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
            text += f"; {s['steps']} steps, {s['friction_iterations']:.1f} iterations each"
    except (OSError, KeyError, ValueError, IndexError, ImportError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    return name, ok, text, time.time() - t0


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--binary", help="a foehn that is built already")
    a.add_argument("--only", nargs="+", default=[], help="words of the names of the steps to do")
    a = a.parse_args()
    results = []

    def report(name, ok, text, seconds):
        results.append(ok)
        print(f"{'PASS' if ok else 'FAIL'}  {name:<22} {text}  [{seconds:.0f} s]", flush=True)

    foehn = a.binary
    if foehn is None:
        t0 = time.time()
        r = subprocess.run(["cargo", "build", "--release", "-p", "foehncraft-cli"], cwd=ROOT, capture_output=True, text=True, check=False)
        report("build", r.returncode == 0, "foehn" if r.returncode == 0 else r.stderr[-300:], time.time() - t0)
        foehn = str(TARGET / "release" / ("foehn.exe" if os.name == "nt" else "foehn"))
        if r.returncode != 0:
            sys.exit("1 OF 1 STEPS FAILED")
    names = [n for n in RUNS if not a.only or any(w.lower() in n for w in a.only)]
    # the runs do not need each other: side by side, on the threads there are
    threads = max(1, (os.cpu_count() or 1) // max(1, len(names)))
    with ThreadPoolExecutor(len(names) or 1) as pool:
        for done in pool.map(lambda n: go(n, os.path.abspath(foehn), threads), names):
            report(*done)
    bad = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not bad else f"{bad} OF {len(results)} STEPS FAILED", flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
