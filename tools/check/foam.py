"""One command that checks melts that foam (step 41, stage P8) on this machine.

    python3 tools/check/foam.py

It builds foehn, lets a melt with dissolved gas rise in an open cup and
compares its height with the cell model solved by itself and with the balance
of the gas, grows a bubble in polystyrene as slowly as it was filmed (Han &
Yoo 1981), lets a short shot fill its mould by its gas and compares the
pressure at the end with the same balance, and draws the picture of the
gallery entry. One line per step: PASS or FAIL and the numbers that matter.
The whole output of a step is kept in target/foam-check/NN-step.log, the
results below the same folder. The last line says whether every step passed;
the exit status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy`; the picture needs
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import csv
import math
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"
# the melt and its gas, as in the two cases: gas content (kg/kg), solubility
# (1/Pa), diffusivity (m2/s), bubbles per m3, their first radius (m), surface
# tension (N/m), rho R T/M (Pa), pressure outside (Pa)
CONTENT, HENRY, DIFFUSIVITY, NUMBER, FIRST, TENSION = 0.002, 4e-9, 1e-9, 1e12, 1e-6, 0.028
GAS = 1000.0 * 8.314462618 * 473.15 / 0.04401
OUTSIDE = 101325.0
# share of the mould that the short shot takes
SHOT = 0.8
# a bubble in polystyrene, time (s) and radius (um): Han & Yoo, Polymer
# Engineering and Science 21 (1981) 518, figure 5, injected at 2.1 MPa; the
# bubbles per m3 and the time step of the case; the limit from 1.7 s on (how
# old the bubble was at the first point is not known)
FILMED = [(0.5, 55), (1.7, 75), (2.3, 82), (4.6, 120), (5.3, 134), (5.9, 144), (7.1, 154), (9.5, 184)]
FEW, STEP, RADIUS = 1e9, 0.01, 0.15
# set before the first run: height against the cell model, height at the end,
# pressure of the full mould, melt kept
HEIGHT, LAST, PRESSURE, KEPT = 0.02, 0.01, 0.03, 0.01


def radius(x):
    """Radius of the bubbles (m) with `x` times the volume of the melt."""
    return (3 * x / (4 * math.pi * NUMBER)) ** (1 / 3)


def balance(p):
    """Bubbles over melt at the end, at the pressure p (Pa) around them."""
    x = 1.0
    for _ in range(50):
        inside = p + 2 * TENSION / radius(x)
        x = GAS * (CONTENT - HENRY * inside) / inside
    return x


def full_mould():
    """The pressure at the end (Pa) of a mould that the foam has filled."""
    x = 1 / SHOT - 1
    return CONTENT / (x / GAS + HENRY) - 2 * TENSION / radius(x)


def one_bubble(end, viscosity=1000.0, dt=2e-4, column=0.0):
    """The cell model by itself at the pressure outside: times and bubbles
    over melt (classic Runge-Kutta). It carries the square of the gas that
    the bubble has taken, which starts without a jump. `column` = 4/3 for a
    foam that can only rise: a viscous melt that is stretched in one
    direction at the rate e pushes back with 4/3 of viscosity times e."""
    x0 = 4 / 3 * math.pi * FIRST**3 * NUMBER
    g0 = CONTENT / HENRY * x0 / GAS

    def slope(x, z):
        taken = math.sqrt(max(z, 0.0))
        r, g = radius(x), g0 + taken
        rate = (GAS * g / x - OUTSIDE - 2 * TENSION / r) / (viscosity * (4 / (3 * x) + column))
        area, free = 3 * x / r, CONTENT - g - HENRY * GAS * g / x
        return (1 + x) * rate, 2 * area * DIFFUSIVITY * free * (2 * area * free / 3 + taken / r)

    x, z, out = x0, 0.0, [(0.0, x0)]
    for i in range(round(end / dt)):
        a = slope(x, z)
        b = slope(x + dt / 2 * a[0], z + dt / 2 * a[1])
        c = slope(x + dt / 2 * b[0], z + dt / 2 * b[1])
        d = slope(x + dt * c[0], z + dt * c[1])
        x += dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
        z += dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        out.append(((i + 1) * dt, x))
    return np.array(out).T


def rows(path):
    with open(path) as f:
        return [{k: float(v) for k, v in r.items() if v} for r in csv.DictReader(x for x in f if not x.startswith("#"))]


def heights(folder):
    """Time (s) and size of the foam over that of the melt at the start."""
    v = rows(Path(folder) / "vof.csv")
    return np.array([r["time"] for r in v]), np.array([r["volume"] for r in v]) / v[0]["volume"]


def field(path):
    """Cell centres (mm), share of melt, bubbles over melt and pressure (Pa)."""
    with h5py.File(path) as f:
        g = f["VTKHDF"]["internal"]
        a, x, q, p, n, o = (
            g[k][:]
            for k in ("CellData/volume_fraction", "CellData/foam", "CellData/pressure", "Points", "Connectivity", "Offsets")
        )
    return 1e3 * np.add.reduceat(p[n], o[:-1], axis=0) / np.diff(o)[:, None], a, x, q


def rise(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        t, size = heights(work)
        when, x = one_bubble(t[-1], column=4 / 3)
        exact = 1 + np.interp(t, when, x)
        worst = np.abs(size / exact - 1)
        at = int(worst.argmax())
        end = (1 + balance(OUTSIDE)) / (1 + x[0])
        last = abs(x[-1] / balance(OUTSIDE) - 1)
        off = abs(size[-1] / end - 1)
        return worst[at] <= HEIGHT and off <= LAST, (
            f"height at most {100 * worst[at]:.2f} % off the cell model (at {t[at]:.2f} s); at {t[-1]:.0f} s {size[-1]:.3f} times the melt, "
            f"balance of the gas {end:.3f} ({100 * off:.2f} % off; the model alone {100 * last:.2f} %)"
        )

    return judge


def mould(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        _, a, x, p = field(max(Path(work).glob("fields_0*.vtkhdf")))
        kept = (a / (1 + x)).mean() / SHOT
        mean = (a * p).sum() / a.sum()
        exact = full_mould()
        return abs(mean / exact - 1) <= PRESSURE and abs(kept - 1) <= KEPT, (
            f"mould {100 * a.mean():.2f} % full; pressure {mean / 1e3:.1f} kPa, balance of the gas {exact / 1e3:.1f} kPa; "
            f"melt kept {100 * kept:.2f} %"
        )

    return judge


def radii(folder):
    """Time (s) and radius (um) of the bubbles in the cup of Han & Yoo."""
    out = []
    for path in sorted(Path(folder).glob("fields_0*.vtkhdf")):
        _, a, x, _ = field(path)
        out.append((STEP * int(path.stem[-6:]), (3 * x[a > 0.99].mean() / (4 * math.pi * FEW)) ** (1 / 3) * 1e6))
    return np.array(out).T


def bubble(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        t, r = radii(work)
        at = np.array(FILMED).T
        off = np.interp(at[0], t, r) / at[1] - 1
        return np.abs(off[1:]).max() <= RADIUS, "radius (filmed): " + ", ".join(
            f"{r:.0f} ({m:.0f}) um at {t:.1f} s" for t, r, m in zip(at[0], np.interp(at[0], t, r), at[1])
        ) + f"; at most {100 * np.abs(off[1:]).max():.0f} % off from 1.7 s on"

    return judge


def drawn(picture):
    def judge(status, out, err):
        return status == 0 and picture.exists(), (
            f"{frame.shown(picture)}" if status == 0 else frame.last_line(out + err)
        )

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "foam-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Foam check (step 41, stage P8). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        for name, words, judge in (
            ("rise", "rise in an open cup", rise),
            ("bubble", "a bubble in polystyrene, filmed", bubble),
            ("mould", "short shot fills its mould", mould),
        ):
            step(
                words,
                [foehn, "flow", f"{CASES}foam_{name}.toml", "--out", str(work / name)],
                judge(work / name),
                fresh=[name],
            )
        picture = work / "foam.png"
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.foam", str(picture), str(work)],
            drawn(picture),
            needs=["rise", "bubble", "mould"],
        )
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(frame.results)} STEPS PASSED" + (" (only the chosen steps)" if frame.only else ""))


if __name__ == "__main__":
    main()
