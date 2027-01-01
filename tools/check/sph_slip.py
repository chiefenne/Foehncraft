"""Thick liquids as particles that slide along walls (`[wall.slip]`, D687).

    python3 tools/check/sph_slip.py                      # some minutes on 4 cores
    python3 tools/check/sph_slip.py --only block
    python3 tools/check/sph_slip.py --binary target/release/foehn       # with a foehn that is built already

- Oil between a standing outer and a turning inner cylinder that slides along
  both (examples/cases/sph/rotating_cylinders_slip.toml, made thicker so that
  it settles soon), for slip lengths mu/beta of a tenth, one and ten widths of
  the gap, 16 particles across. The exact flow is u = A r + B/r with the
  stress 2 mu B/r^2 = beta s at the walls:
  B = omega/(1/a^2 - 1/b^2 + 2 (mu/beta) (1/a^3 + 1/b^3)), torque 4 pi mu B.
  The friction torque of both walls within 2 %, equal to 0.1 %; the power of
  the walls is the heat of the viscosity and of the slip to 0.1 %; the
  velocity within 1 % of that of the cylinder (root mean square).
- The error of the torque falls at least with the spacing (8, 16 and 24
  particles across).
- A gap of 3 particles (2 % of the radius): torque within 5 %.
- Ten times shorter steps change the torque by less than 0.5 %.
- So much friction that the oil sticks gives the torque without slip, and
  hardly any friction none.
- A block of stiff paste slides down a slope (paste_slides_down.toml): its
  weight against the friction gives the speed within 5 %, and the wetted
  length is that of the block within 3 %. Without `[wall.slip]` it stays.

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs and runs: target/sph-slip/. The check reads the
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
CASES = ROOT / "examples" / "cases" / "sph"
WORK = TARGET / "sph-slip"
# the bands, set before the first run of this check
TORQUE, EQUAL, HEAT, VELOCITY, NARROW, STEP, LIMIT, SPEED, WET = 0.02, 1e-3, 1e-3, 0.01, 0.05, 0.005, 0.03, 0.05, 0.03
OUTER, OMEGA, MU = 0.1, 10.0, 100.0


def oil(length, across, end, inner=0.05, more=""):
    """The case with the slip length `length` over the gap."""
    gap = OUTER - inner
    beta = MU / (length * gap)
    text = (CASES / "rotating_cylinders_slip.toml").read_text(encoding="utf-8")
    for old, new, times in (
        ("spacing = 0.004", f"spacing = {gap / across!r}", 1),
        ("viscosity = 10.0", f"viscosity = {MU}", 1),
        ("friction = 200.0", f"friction = {beta!r}", 2),
        ("radius = 0.05", f"radius = {inner}", 1),
        ("end = 3.0", f"end = {end}{more}", 1),
        ("monitor_every = 0.01", f"monitor_every = {end / 60!r}\nparticles_every = {end}", 1),
    ):
        if text.count(old) != times:
            raise ValueError(f"rotating_cylinders_slip.toml has no `{old}`")
        text = text.replace(old, new)
    return text


def block(slip=True):
    text = (CASES / "paste_slides_down.toml").read_text(encoding="utf-8")
    table = "[wall.slip]\nfriction = 490.5\n"
    if table not in text:
        raise ValueError("paste_slides_down.toml has another friction")
    return text if slip else text.replace(table, "")


# the runs: the longest first, one thread each
RUNS = {
    "24 across": lambda: oil(0.1, 24, 0.12),
    "a tenth": lambda: oil(0.1, 16, 0.15),
    "one gap": lambda: oil(1.0, 16, 0.3),
    "ten gaps": lambda: oil(10.0, 16, 0.9),
    "sticks": lambda: oil(1e-4, 16, 0.1),
    "free": lambda: oil(1e6, 8, 0.1),
    "8 across": lambda: oil(0.1, 8, 0.15),
    "short steps": lambda: oil(0.1, 8, 0.15, more="\ncourant = 0.06"),
    "narrow": lambda: oil(1.0, 3, 0.02, inner=0.098),
    "block": block,
    "block that stays": lambda: block(slip=False),
}


def run(name, foehn):
    """Runs a case: its error, or None."""
    out = WORK / name.replace(" ", "-")
    out.mkdir(parents=True, exist_ok=True)
    (out / "case.toml").write_text(RUNS[name](), encoding="utf-8")
    ask = out / "input.json"
    ask.write_text(json.dumps({"case": str(out / "case.toml"), "out": str(out)}), encoding="utf-8")
    r = subprocess.run([foehn, "call", "sph.run", "--input", str(ask)], cwd=ROOT, capture_output=True, text=True, check=False, env={**os.environ, "RAYON_NUM_THREADS": "1"})
    (out / "log.txt").write_text(f"[exit {r.returncode}]\n{r.stdout}\n{r.stderr}\n", encoding="utf-8")
    return None if r.returncode == 0 else f"{(r.stderr or r.stdout).strip()[-300:]} (log: {out / 'log.txt'})"


def late(name, share=0.7):
    """Means of the columns of sph.csv over the last rows of a run."""
    with (WORK / name.replace(" ", "-") / "sph.csv").open(encoding="utf-8") as f:
        table = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    table = [r for r in table if r["time"] > share * table[-1]["time"]]
    return {k: sum(r[k] for r in table) / len(table) for k in table[0]}


def exact(length, inner=0.05):
    """B and the torque per metre."""
    slip = length * (OUTER - inner)
    b = OMEGA / (1 / inner**2 - 1 / OUTER**2 + 2 * slip * (1 / inner**3 + 1 / OUTER**3))
    return b, 4 * math.pi * MU * b, slip


def torques(name, length, inner=0.05):
    """Errors of the friction torque at the turning and the standing wall."""
    m, (_, torque, _) = late(name), exact(length, inner)
    return -m["inner_friction_tz"] / torque - 1, m["outer_friction_tz"] / torque - 1


def both(name, length):
    import numpy as np

    from tools.plot.sph import frames, read

    m, (b, torque, slip) = late(name), exact(length)
    e = torques(name, length)
    power = m["inner_friction_power"] + m["outer_friction_power"]
    heat = m["inner_slip_heat"] + m["outer_slip_heat"] + m["viscous_heat"]
    x, liquid, v = read(frames(str(WORK / name.replace(" ", "-")))[-1][1], "velocity")
    x, v = x[liquid], v[liquid]
    r = np.hypot(x[:, 0], x[:, 1])
    a = b / OUTER**2 * (2 * slip / OUTER - 1)
    off = (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]) / r - a * r - b / r
    rms = float(np.sqrt((off * off).mean())) / (OMEGA * 0.05)
    ok = max(map(abs, e)) <= TORQUE and abs(e[0] - e[1]) <= EQUAL and abs(power / heat - 1) <= HEAT and rms <= VELOCITY
    return ok, (
        f"exact torque {torque:.3f} N m/m: turning wall {100 * e[0]:+.2f} %, standing wall {100 * e[1]:+.2f} % (band {100 * TORQUE:.0f}); "
        f"power over heat {100 * (power / heat - 1):+.3f} % (band {100 * HEAT:.1f}); velocity {100 * rms:.2f} % (band {100 * VELOCITY:.0f})"
    )


def finer():
    e = [abs(torques(n, 0.1)[0]) for n in ("8 across", "a tenth", "24 across")]
    order = math.log(e[0] / e[2]) / math.log(3)
    return order >= 1 and e[0] > e[1] > e[2], f"error of the torque with 8, 16 and 24 particles across: {100 * e[0]:.2f}, {100 * e[1]:.2f}, {100 * e[2]:.2f} %, order {order:.1f} (at least 1)"


def narrow():
    e = torques("narrow", 1.0, 0.098)
    return max(map(abs, e)) <= NARROW, f"torque {100 * e[0]:+.2f} and {100 * e[1]:+.2f} % off with 3 particles across (band {100 * NARROW:.0f})"


def shorter():
    a, b = (torques(n, 0.1)[0] for n in ("8 across", "short steps"))
    return abs(a - b) <= STEP, f"torque {100 * (b - a):+.3f} % with steps a tenth as long (band {100 * STEP:.1f})"


def limits():
    e = torques("sticks", 1e-4)
    none = exact(0.0)[1]
    free = abs(late("free")["inner_friction_tz"]) / none
    return max(map(abs, e)) <= LIMIT and free < 1e-4, f"much friction: torque {100 * e[0]:+.2f} and {100 * e[1]:+.2f} % off that without slip (band {100 * LIMIT:.0f}); hardly any: {free:.1e} of it"


def slides():
    m, still = late("block", 0.9), late("block that stays", 0.9)
    speed = m["slope_slip_speed"] / 0.2 - 1
    wet = m["slope_wetted"] / 0.08 - 1
    weight = 1000 * 0.08 * 0.02 * 8.496
    load = -m["slope_fy"] / weight - 1
    ok = abs(speed) <= SPEED and abs(wet) <= WET and still["max_speed"] <= 0.002
    return ok, (
        f"slides at {m['slope_slip_speed']:.4f} m/s, {100 * speed:+.1f} % off 0.2 m/s (band {100 * SPEED:.0f}); wetted {100 * wet:+.1f} % off 80 mm (band {100 * WET:.0f}); "
        f"load {100 * load:+.1f} %; without slip the fastest particle has {1e3 * still['max_speed']:.2f} mm/s (band 2)"
    )


STEPS = {
    "slip of a tenth": (("a tenth",), lambda: both("a tenth", 0.1)),
    "slip of one gap": (("one gap",), lambda: both("one gap", 1.0)),
    "slip of ten gaps": (("ten gaps",), lambda: both("ten gaps", 10.0)),
    "finer particles": (("8 across", "a tenth", "24 across"), finer),
    "narrow gap": (("narrow",), narrow),
    "shorter steps": (("8 across", "short steps"), shorter),
    "limits": (("sticks", "free"), limits),
    "block of paste": (("block", "block that stays"), slides),
}


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--binary", help="a foehn that is built already")
    a.add_argument("--only", nargs="+", default=[], help="words of the names of the steps to do")
    a = a.parse_args()
    results = []

    def report(name, ok, text, seconds):
        results.append(ok)
        print(f"{'PASS' if ok else 'FAIL'}  {name:<17} {text}  [{seconds:.0f} s]", flush=True)

    foehn = a.binary
    if foehn is None:
        t0 = time.time()
        r = subprocess.run(["cargo", "build", "--release", "-p", "foehncraft-cli"], cwd=ROOT, capture_output=True, text=True, check=False)
        report("build", r.returncode == 0, "foehn" if r.returncode == 0 else r.stderr[-300:], time.time() - t0)
        foehn = str(TARGET / "release" / ("foehn.exe" if os.name == "nt" else "foehn"))
        if r.returncode != 0:
            sys.exit("1 OF 1 STEPS FAILED")
    names = [n for n in STEPS if not a.only or any(w.lower() in n for w in a.only)]
    with ThreadPoolExecutor(os.cpu_count() or 1) as pool:
        needed = [r for r in RUNS if any(r in STEPS[n][0] for n in names)]
        t0 = time.time()
        runs = {r: pool.submit(run, r, os.path.abspath(foehn)) for r in needed}
        for n in names:
            wrong = [w for w in (runs[r].result() for r in STEPS[n][0]) if w]
            try:
                ok, text = (False, wrong[0]) if wrong else STEPS[n][1]()
            except (OSError, KeyError, ValueError, IndexError, ImportError) as e:
                ok, text = False, f"{type(e).__name__}: {e}"
            report(n, ok, text, time.time() - t0)
            t0 = time.time()
    bad = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not bad else f"{bad} OF {len(results)} STEPS FAILED", flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
