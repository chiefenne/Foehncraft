"""One command that checks the thermal-mixing T-junction LES (step 37,
LES8) on this machine.

    python3 tools/check/les_tjunction.py [--output DIR] [--figure PREFIX]

It builds foehn, makes the mesh of examples/meshes/tjunction_les.geo with
Gmsh (`gmsh` on the path; about 30 s), runs the case of
examples/cases/flow/les_tjunction_thermal_mixing.toml for t = 0 to 0.02 s
(40 steps) and checks its heat balance, and prints one line per step:
PASS or FAIL and the numbers that matter. The output of each step is kept
in target/les-tjunction-check/. The last line says whether every step
passed; the exit status is 0 only then.

The whole run (t = 2.5 s, statistics from 1 s, about 45 minutes on four
cores) is not run here. `--output DIR` reads its output folder and checks
the bands below; `--figure PREFIX` writes the field pictures of the
gallery entry (PREFIX_fields.png).

The bands come from the first law, not from stored results: the heat
balance of every step closes to 10⁻⁶ of the largest heat flow; over the
statistics window the mean storage is below 10 % of the heat the branch
brings in (the mixing is statistically steady), and the mean temperature
lies between the two inlet temperatures everywhere.
"""

import csv
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-tjunction-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_tjunction_thermal_mixing.toml"
GEO = REPO / "examples" / "meshes" / "tjunction_les.geo"
MESH = WORK / "tjunction_les.msh"
T_COLD, T_HOT = 300.0, 330.0

results = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    number = len(results) + 1
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<34} {note}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def heat(folder):
    with open(Path(folder) / "heat.csv") as handle:
        rows = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    return [{k: float(v) for k, v in r.items() if v not in (None, "")} for r in rows]


def case_text(end, stats):
    text = CASE.read_text().replace('file = "../../meshes/tjunction_les.msh"', f'file = "{MESH}"')
    text = text.replace("end_time = 2.5", f"end_time = {end}").replace("start = 1.0", f"start = {stats}")
    return text.replace("vtkhdf = true", "vtkhdf = false")


def short():
    path = WORK / "tjunction_short.toml"
    path.write_text(case_text(0.02, 0.01))

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rows = heat(WORK / "output" / "tjunction_short")
        worst = max(abs(r["relative"]) for r in rows)
        return worst < 1e-6 and len(rows) >= 40, f"{len(rows)} steps, heat balance closes to {worst:.1e} of the largest flow"

    return step("T-junction t 0..0.02 s", [FOEHN, "flow", str(path), "--quiet", "--threads", "4"], judge)


def bands(folder):
    import numpy as np

    rows = heat(folder)
    worst = max(abs(r["relative"]) for r in rows)
    window = [r for r in rows if r["time"] >= 1.0]
    branch = 1000.0 * 1.0 * math.pi * 0.025**2 * (T_HOT - T_COLD)
    store = sum(r["storage"] for r in window) / max(len(window), 1)
    from les_fields import read_cells

    _, s = read_cells(str(Path(folder) / "statistics.vtkhdf"), ["mean_temperature", "rms_temperature"])
    tmean, trms = s["mean_temperature"], s["rms_temperature"]
    inside = tmean.min() >= T_COLD - 0.3 and tmean.max() <= T_HOT + 0.3
    ok = worst < 1e-6 and abs(store) < 0.1 * branch and inside
    return ok, (
        f"heat balance {worst:.1e}; mean storage {store:+.2f} W of {branch:.1f} W in; "
        f"mean T {tmean.min():.2f} to {tmean.max():.2f} K; rms T up to {trms.max():.2f} K"
    )


def figure(folder, prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker  # noqa: F401
    import matplotlib.tri as mtri
    import numpy as np
    from les_fields import read_cells

    c, f = read_cells(str(Path(folder) / "fields.vtkhdf"), ["temperature", "velocity_x", "velocity_y"])
    cs, s = read_cells(str(Path(folder) / "statistics.vtkhdf"), ["mean_temperature", "rms_temperature"])

    def inside(x, y):
        return ((x >= 0) & (x <= 0.8) & (np.abs(y) <= 0.05)) | ((np.abs(x - 0.2) <= 0.025) & (y >= 0) & (y <= 0.25))

    def slab(cent, values):
        keep = np.abs(cent[:, 2]) < 0.004
        x, y = cent[keep, 0], cent[keep, 1]
        tri = mtri.Triangulation(x, y)
        xm, ym = x[tri.triangles].mean(axis=1), y[tri.triangles].mean(axis=1)
        edge = np.max(np.hypot(np.diff(x[tri.triangles][:, [0, 1, 2, 0]], axis=1), np.diff(y[tri.triangles][:, [0, 1, 2, 0]], axis=1)), axis=1)
        tri.set_mask(~inside(xm, ym) | (edge > 0.02))
        return tri, {k: v[keep] for k, v in values.items()}

    t1, v1 = slab(c, f)
    t2, v2 = slab(cs, s)
    fig, ax = plt.subplots(3, 1, figsize=(12, 9.0), dpi=160, constrained_layout=True)
    panels = (
        (t1, v1["temperature"], "instantaneous temperature (K), t = 2.5 s", "inferno", (T_COLD, T_HOT)),
        (t2, v2["mean_temperature"], "mean temperature (K), t = 1 to 2.5 s", "inferno", (T_COLD, T_HOT)),
        (t2, v2["rms_temperature"], "rms of the temperature (K): where the wall sees the largest swings", "viridis", (0, None)),
    )
    for a, (tri, val, title, cmap, lim) in zip(ax, panels):
        hi = lim[1] if lim[1] is not None else 0.5 * math.ceil(2 * float(np.percentile(val, 99.5)))
        im = a.tricontourf(tri, val, levels=np.linspace(lim[0], hi, 41), cmap=cmap, extend="both")
        a.set_aspect("equal")
        a.set_xlim(-0.01, 0.81)
        a.set_ylim(-0.055, 0.15)
        a.set_title(title, fontsize=10)
        a.set_xlabel("x (m)")
        a.set_ylabel("y (m)")
        bar = fig.colorbar(im, ax=a, shrink=0.9, pad=0.01)
        bar.set_ticks(np.linspace(lim[0], hi, 7))
        bar.ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f" if hi < 10 else "%.0f"))
    fig.suptitle("Thermal mixing in a T-junction, LES (σ model, synthetic inflow, rk3), plane z = 0")
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(REPO / "tools" / "check"))
    print("LES8 thermal mixing in a T-junction: mesh, short run, heat balance")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    if shutil.which("gmsh") is None:
        results.append(("mesh by Gmsh", False))
        print("FAIL  mesh by Gmsh                       gmsh is not on the path (pip install gmsh)  [0 s]")
        ok = False
    elif not MESH.exists():
        ok = step(
            "mesh by Gmsh",
            ["gmsh", "-3", str(GEO), "-setnumber", "h", "0.005", "-format", "msh41", "-o", str(MESH)],
            lambda s, o, e: (s == 0 and MESH.exists(), f"{MESH.stat().st_size / 1e6:.1f} MB" if MESH.exists() else last_line(e or o)),
        ) and ok
    if ok:
        short()
    if "--output" in sys.argv:
        folder = sys.argv[sys.argv.index("--output") + 1]
        step("full run against the bands", [sys.executable, "-c", "pass"], lambda s, o, e: bands(folder))
        if "--figure" in sys.argv:
            figure(folder, sys.argv[sys.argv.index("--figure") + 1])
    else:
        print("SKIP  full run (t = 2.5 s, about 45 min on 4 cores): give its folder with --output")
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
