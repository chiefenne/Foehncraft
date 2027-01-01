"""Nozzles inside the mesh and thick liquids as a volume of fluid (step 42, stage PO5).

    python3 tools/check/vof_nozzles.py                                # builds foehn, then some minutes on 4 cores
    python3 tools/check/vof_nozzles.py --binary target/release/foehn  # with a foehn that is built already
    python3 tools/check/vof_nozzles.py --only sheet

- The tests of the nozzles: the liquid in the mesh grows by what is poured,
  at rest, tilted and on a path; a run goes on from a restart bit by bit;
  what does not go together is refused. And a plate that vents carries the
  weight of the liquid on it.
- A sheet of syrup of 5 Pa s falls out of a slot that stands in the mesh. At
  every height its flow is that of the slot within 5 %, and from one slot
  width below the opening on its speed is that of a slender falling sheet
  (Trouton 1906: extensional viscosity 4 mu in the plane) within 3 %. The
  exact curve starts at the speed of the run there, so the lip of the slot is
  not part of the comparison.
- An ellipse of thick liquid pulls itself round by its surface tension. Two
  time steps, one four times the other, give the same rate within 5 %. The
  rate itself is printed against the exact one and not judged: it is known
  to be too small (docs/verification/features.toml).
- A slot moves over a plate. Behind it the layer is flow / speed thick within
  3 %, and the liquid in the mesh is the integral of the flow within 1 %.

Needs `pip install numpy h5py`. Every step prints PASS or FAIL, its numbers
and its seconds; the last line is "ALL N STEPS PASSED". Logs and runs:
target/vof-nozzles/.
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "vof-nozzles"
CASES = ROOT / "examples/cases/flow"
GRAVITY, DENSITY = 9.81, 1400.0
# the sheet: slot (m), flow over the slot (m2/s), viscosity (Pa s), fall to the outlet (m)
SLOT, FLOW, VISCOUS, FALL = 0.010, 4.2 / DENSITY, 5.0, 0.050
# the drop: surface tension, viscosity, radius
RATE = 0.07 / (1.0 * 0.005)
# the layer: flow (kg/s and m), speed of the slot (m/s), its middle part (m)
LAYER, MIDDLE = 0.84 / DENSITY / 0.1, (0.03, 0.09)
SHEET_FLOW, SHEET_SPEED, SAME, THICK, VOLUME = 0.05, 0.03, 0.05, 0.03, 0.01

results = []


def report(ok, name, text, seconds=0.0, log=None):
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:<42} {text}  [{seconds:.0f} s]" + ("" if ok or log is None else f"   -> {log}"), flush=True)
    return ok


def execute(name, command):
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=ROOT, capture_output=True, text=True, check=False)
    log = WORK / (re.sub("[^a-z0-9]+", "-", name.lower()).strip("-") + ".log")
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    return r, log, time.time() - t0


def judged(name, done, judge):
    r, log, seconds = done
    try:
        ok, text = judge(r) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
    except (OSError, KeyError, ValueError, IndexError, ImportError, ZeroDivisionError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    return report(ok, name, text, seconds, log)


def fields(run, which=-1, names=("velocity_y",)):
    """Time, x and y of the cells' middles, volume fraction and the fields `names` on a box mesh, as rows of y and columns of x."""
    import h5py
    import numpy as np

    entry = json.loads((run / "series.json").read_text(encoding="utf-8"))["entries"][which]
    with h5py.File(run / entry["files"]["fields"]) as f:
        g = f["VTKHDF/internal"]
        mid = g["Points"][:][g["Connectivity"][:].reshape(-1, 8)].mean(1).round(8)
        order = np.lexsort((mid[:, 0], mid[:, 1]))
        xs, ys = np.unique(mid[:, 0]), np.unique(mid[:, 1])

        def grid(name):
            if name not in g["CellData"]:
                raise KeyError(f"no field `{name}`; there are {', '.join(sorted(g['CellData']))}")
            return g["CellData"][name][:][order].reshape(len(ys), len(xs))

        return entry["time"], xs, ys, *(grid(n) for n in ("volume_fraction", *names))


def times(run):
    return len(json.loads((run / "series.json").read_text(encoding="utf-8"))["entries"])


def falling_sheet(speed, fall, at):
    """The speed of a slender sheet of a thick liquid: 4 mu (u'/u)' + rho g/u - rho u' = 0, u(0) = `speed`, u'(`fall`) = 0."""

    def march(slope, n=800):
        h, u, s, out = fall / n, speed, slope, [(0.0, speed)]

        def f(u, s):
            return s, s * s / u - DENSITY * GRAVITY / (4 * VISCOUS) + DENSITY * u * s / (4 * VISCOUS)

        for i in range(n):
            a = f(u, s)
            b = f(u + h / 2 * a[0], s + h / 2 * a[1])
            c = f(u + h / 2 * b[0], s + h / 2 * b[1])
            d = f(u + h * c[0], s + h * c[1])
            u += h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
            s += h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
            out.append(((i + 1) * h, u))
            if s < 0 or u > 100:
                break
        return s, out

    low, high = 0.0, DENSITY * GRAVITY * fall / (4 * VISCOUS) * 4
    for _ in range(60):
        mid = 0.5 * (low + high)
        low, high = (mid, high) if march(mid)[0] < 0 else (low, mid)
    import numpy as np

    x, u = zip(*march(high)[1], strict=True)
    return np.interp(at, x, u)


def judge_sheet(run):
    def judge(_):
        import numpy as np

        t, xs, ys, a, v = fields(run)
        h = xs[1] - xs[0]
        down = -ys
        flow, speed = -(a * v).sum(1) * h, -(a * v).sum(1) / np.maximum(a.sum(1), 1e-9)
        rows = [j for j in np.argsort(down) if SLOT < down[j] < 0.9 * FALL]
        first = rows[0]
        exact = falling_sheet(speed[first], FALL - down[first], down[rows] - down[first])
        off = max(speed[rows] / exact - 1, key=abs)
        lost = max(flow[rows] / FLOW - 1, key=abs)
        ok = abs(off) <= SHEET_SPEED and abs(lost) <= SHEET_FLOW
        return ok, f"speed {100 * off:+.1f} % (band {100 * SHEET_SPEED:.0f} %), flow {100 * lost:+.1f} % (band {100 * SHEET_FLOW:.0f} %), {speed[first]:.3f} to {speed[rows[-1]]:.3f} m/s, {len(rows)} heights at {t:.2f} s"

    return judge


def rate(run):
    """The rate at which the axes of the ellipse become equal (1/s)."""
    import numpy as np

    t, q = [], []
    for i in range(times(run)):
        at, xs, ys, a, _ = fields(run, i)
        w = a / a.sum()
        mx, my = (w.sum(0) * xs).sum(), (w.sum(1) * ys).sum()
        ix, iy = (w.sum(0) * (xs - mx) ** 2).sum(), (w.sum(1) * (ys - my) ** 2).sum()
        t.append(at)
        q.append((ix - iy) / (ix + iy))
    t, q = np.array(t), np.array(q)
    late = t > 0.009
    return -np.polyfit(t[late], np.log(q[late]), 1)[0]


def judge_drops(runs):
    def judge(_):
        a, b = (rate(r) for r in runs)
        return abs(b / a - 1) <= SAME, f"{a:.2f} and {b:.2f} 1/s with a quarter of the step ({100 * (b / a - 1):+.1f} %, band {100 * SAME:.0f} %); without inertia exactly {RATE:.1f} 1/s (not judged)"

    return judge


def table(run, *names):
    lines = [x.split(",") for x in (run / "vof.csv").read_text(encoding="utf-8").splitlines() if not x.startswith("#")]
    at = [lines[0].index(n) for n in names]
    return [[float(x[k]) for k in at] for x in lines[1:]]


def judge_layer(run):
    def judge(_):
        import numpy as np

        _, xs, ys, a, _ = fields(run)
        thick = a.sum(0) * (ys[1] - ys[0])
        mid = (xs > MIDDLE[0]) & (xs < MIDDLE[1])
        off = thick[mid].mean() / LAYER - 1
        rows = table(run, "time", "volume", "poured")
        grown = rows[-1][1] - rows[0][1]
        # the flow rises and falls over 0.02 s; 1 mm deep
        asked = 0.84 * (1.2 - 0.02) / DENSITY * 1e-3
        ok = abs(off) <= THICK and abs(grown / asked - 1) <= VOLUME
        spread = np.ptp(thick[mid]) / LAYER
        return ok, f"{1e3 * thick[mid].mean():.3f} of {1e3 * LAYER:.3f} mm, {100 * off:+.1f} % (band {100 * THICK:.0f} %), highest less lowest {100 * spread:.0f} %; volume {100 * (grown / asked - 1):+.2f} % (band {100 * VOLUME:.0f} %)"

    return judge


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--binary", type=Path, help="a foehn that is built already")
    p.add_argument("--profile", default="release", choices=["release", "ci"])
    p.add_argument("--only", default="", help="only the steps whose name holds one of these words, separated by commas")
    a = p.parse_args()
    only = [w for w in a.only.lower().split(",") if w]

    def chosen(name):
        return not only or any(w in name.lower() for w in only)

    WORK.mkdir(parents=True, exist_ok=True)
    foehn = a.binary.resolve() if a.binary else TARGET / a.profile / "foehn"
    if not a.binary and not judged("build foehn", execute("build foehn", ["cargo", "build", "--locked", "--profile", a.profile, "-p", "foehncraft-cli"]), lambda _: (foehn.is_file(), str(foehn))):
        return 1

    for name, test in (("tests of the nozzles", "pour_nozzles::"), ("test of a plate that vents", "a_plate_that_vents")):
        if chosen(name):
            command = ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow2", test]

            def counted(r):
                n = re.search(r"(\d+) passed; (\d+) failed", r.stdout)
                return int(n[1]) > 0 and n[2] == "0", f"{n[1]} passed, {n[2]} failed"

            judged(name, execute(name, command), counted)

    runs = {
        "sheet": ("vof_thick_sheet", []),
        "drop": ("vof_thick_drop", []),
        "drop, quarter of the step": ("vof_thick_drop", ["--set", "time.time_step=5e-5"]),
        "layer": ("vof_moving_slot", []),
    }
    names = {"sheet": "falling sheet", "drop": "drop that pulls itself round", "layer": "layer of a moving slot"}
    wanted = {k: v for k, v in runs.items() if chosen(names[k.split(",")[0]])}

    def go(item):
        key, (case, more) = item
        out = WORK / re.sub("[^a-z]+", "-", key)
        return key, out, execute(f"run {key}", [foehn, "flow", CASES / f"{case}.toml", "--out", out, *more])

    os.environ.setdefault("RAYON_NUM_THREADS", "1")
    with ThreadPoolExecutor(4) as pool:
        done = {k: (out, r) for k, out, r in pool.map(go, wanted.items())}
    if "sheet" in done:
        judged(names["sheet"], done["sheet"][1], judge_sheet(done["sheet"][0]))
    if "drop" in done:
        one, two = done["drop"], done["drop, quarter of the step"]
        judged(names["drop"], one[1] if one[1][0].returncode else two[1], judge_drops([one[0], two[0]]))
    if "layer" in done:
        judged(names["layer"], done["layer"][1], judge_layer(done["layer"][0]))

    failed = [n for n, ok in results if not ok]
    print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed or not results else 0


if __name__ == "__main__":
    sys.exit(main())
