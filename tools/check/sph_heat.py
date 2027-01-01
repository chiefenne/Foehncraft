"""Temperature of the particle solver (step 42, stage PO4).

    python3 tools/check/sph_heat.py                  # some minutes
    python3 tools/check/sph_heat.py --only rest
    python3 tools/check/sph_heat.py --binary target/release/foehn       # with a foehn that is built already

Liquid between a standing outer and a turning inner cylinder (2D),
examples/cases/sph/rotating_cylinders_hot.toml:

- at rest: heat goes from a room of 400 K through a heat transfer
  coefficient at the outer cylinder and through the liquid into the inner one
  of 300 K. Both heat flows within 2 % of the exact one, the temperatures
  within 2 % of the 100 K (root mean square).
- turning: the friction heats the thick oil by some kelvin and the warm oil is
  thinner. Torque, temperatures and velocity are those of the ordinary
  differential equations across the gap, solved here on 4000 intervals: torque
  on both cylinders within 5 %, the heat of the friction and the heat into
  both cylinders within 5 %, temperatures within 5 % of the largest rise,
  velocity within 2 % of that of the cylinder (root mean square).

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs and runs: target/sph-heat/. The check reads the
particle files: it needs `pip install h5py numpy`.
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
WORK = TARGET / "sph-heat"
CASES = ROOT / "examples/cases/sph"
REST_HEAT, REST_WARMTH = 0.02, 0.02
TORQUE, HEAT, WARMTH, SPEED = 0.05, 0.05, 0.05, 0.02
INNER, OUTER, OMEGA = 0.05, 0.1, 10.0
CONDUCTIVITY, COLD = 0.5, 300.0
VISCOSITY, ACTIVATION, GAS = 100.0, 5e4, 8.314462618
FILM, ROOM = 10.0, 400.0  # W/(m2 K), K
REST, TURNING = "cylinders at rest", "turning cylinder"


def case_text(name):
    text = (CASES / "rotating_cylinders_hot.toml").read_text(encoding="utf-8")
    if name == TURNING:
        return text
    for old, new in [
        ("omega = [0.0, 0.0, 10.0]\n", ""),
        ('start = "packed"', 'start = "packed"\nmax_speed = 0.5'),
        ("radius = 0.1\ntemperature = 300.0", f"radius = 0.1\nheat_transfer_coefficient = {FILM}\nambient_temperature = {ROOM}"),
        ("end = 2.0", "end = 4.0"),
    ]:
        if old not in text:
            raise ValueError(f"rotating_cylinders_hot.toml has no `{old}`")
        text = text.replace(old, new)
    return text


def late(out):
    """Means of `sph.csv` over the last quarter of a run."""
    with (out / "sph.csv").open(encoding="utf-8") as f:
        table = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    table = [q for q in table if q["time"] > 0.75 * table[-1]["time"]]
    return {k: sum(q[k] for q in table) / len(table) for k in table[0]}


def last(out):
    """Radii, temperatures and speeds around the axis at the end."""
    import numpy as np

    from tools.plot.sph import frames, read

    path = frames(str(out))[-1][1]
    x, liquid, v = read(path, "velocity")
    _, _, t = read(path, "temperature")
    x, v = x[liquid], v[liquid]
    r = np.hypot(x[:, 0], x[:, 1])
    return r, t[liquid], (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / r


def rms(e):
    return float((e * e).mean()) ** 0.5


def rest(out):
    import numpy as np

    line = 2 * math.pi * CONDUCTIVITY
    flow = (ROOM - COLD) / (math.log(OUTER / INNER) / line + 1 / (FILM * 2 * math.pi * OUTER))
    m = late(out)
    a, b = m["outer_heat"] / flow - 1, -m["inner_heat"] / flow - 1
    r, t, _ = last(out)
    e = rms(t - COLD - flow / line * np.log(r / INNER)) / (ROOM - COLD)
    ok = max(abs(a), abs(b)) <= REST_HEAT and e <= REST_WARMTH
    return ok, (
        f"exact heat flow {flow:.2f} W/m: outer cylinder {100 * a:+.1f} %, inner one {100 * b:+.1f} % (band {100 * REST_HEAT:.0f}); "
        f"temperatures {100 * e:.2f} % of {ROOM - COLD:.0f} K (band {100 * REST_WARMTH:.0f})"
    )


def exact():
    """Torque per metre, radii, temperatures and velocity of the gap: the
    stress M/(2 pi r^2) shears at a rate that the temperature sets, and the
    heat of it is conducted to both cylinders."""
    import numpy as np

    r = np.linspace(INNER, OUTER, 4001)
    dr = r[1] - r[0]

    def integral(f):
        return np.concatenate([[0.0], np.cumsum((f[1:] + f[:-1]) / 2 * dr)])

    t = np.full_like(r, COLD)
    for _ in range(200):
        eta = VISCOSITY * np.exp(ACTIVATION / GAS * (1 / t - 1 / COLD))
        w = integral(1 / (2 * np.pi * r**3 * eta))
        torque = OMEGA / w[-1]
        speed = (w[-1] - w) * torque * r
        heat = integral((torque / (2 * np.pi * r * r)) ** 2 / eta * r)
        # r T' = c - heat/k, and both cylinders have the same temperature
        a, b = integral(1 / r), integral(heat / (CONDUCTIVITY * r))
        t = 0.5 * t + 0.5 * (COLD + b[-1] / a[-1] * a - b)
    return torque, r, t, speed


def turning(out):
    import numpy as np

    torque, at, warm, speed = exact()
    m = late(out)
    top = float(warm.max()) - COLD
    a, b = -m["inner_tz"] / torque - 1, m["outer_tz"] / torque - 1
    power = torque * OMEGA
    c, d = m["friction_heat"] / power - 1, -(m["inner_heat"] + m["outer_heat"]) / power - 1
    r, t, u = last(out)
    e, f = rms(t - np.interp(r, at, warm)) / top, rms(u - np.interp(r, at, speed)) / (OMEGA * INNER)
    ok = max(abs(a), abs(b)) <= TORQUE and max(abs(c), abs(d)) <= HEAT and e <= WARMTH and f <= SPEED
    return ok, (
        f"exact torque {torque:.2f} N m/m: turning cylinder {100 * a:+.1f} %, standing one {100 * b:+.1f} % (band {100 * TORQUE:.0f}); "
        f"exact heat {power:.1f} W/m: friction {100 * c:+.1f} %, into the cylinders {100 * d:+.1f} % (band {100 * HEAT:.0f}); "
        f"temperatures {100 * e:.1f} % of the largest rise of {top:.2f} K (band {100 * WARMTH:.0f}); velocity {100 * f:.2f} % of the cylinder's (band {100 * SPEED:.0f})"
    )


RUNS = {REST: rest, TURNING: turning}


def go(name, foehn, threads):
    """Runs and judges one case: (name, passed, text, seconds)."""
    t0 = time.time()
    out = WORK / name.replace(" ", "-")
    out.mkdir(parents=True, exist_ok=True)
    case = out / "case.toml"
    case.write_text(case_text(name), encoding="utf-8")
    ask = out / "input.json"
    ask.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")
    r = subprocess.run([foehn, "call", "sph.run", "--input", str(ask)], cwd=ROOT, capture_output=True, text=True, check=False, env={**os.environ, "RAYON_NUM_THREADS": str(threads)})
    (out / "log.txt").write_text(f"[exit {r.returncode}]\n{r.stdout}\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = RUNS[name](out) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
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
