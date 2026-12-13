"""One command that checks the square-jet LES show case (step 37, LES8)
on this machine.

    python3 tools/check/les_jet.py [--output DIR] [--figure PREFIX]

It builds foehn, checks that the case examples/cases/flow/les_square_jet.toml
can be run (its mesh: the duct cut out of the generated box, the inlet
D × D), runs it for t = 0 to 0.005 s (50 steps) and checks the mass balance
of every step, the inflow of the duct and the Courant number, and prints
one line per step: PASS or FAIL and the numbers that matter. The output of
each step is kept in target/les-jet-check/. The last line says whether
every step passed; the exit status is 0 only then.

The whole run (t = 0.45 s, statistics from 0.15 s, about an hour on four
cores) is not run here. `--output DIR` reads its output folder and checks
the mean jet against the self-similar round jet, with the equivalent
diameter D_e = 2D/√π of the square exit: over x/D_e = 8 to 16 the
centreline velocity follows U_j/U_c = (x − x₀)/(B D_e) and the half-velocity
radius grows as dr½/dx = S. Hussein, Capp & George (J. Fluid Mech. 258,
1994) measured B = 5.8 and S = 0.094 (hot wire) to 0.102 (laser Doppler),
Panchapakesan & Lumley (J. Fluid Mech. 246, 1993) B = 6.06 and S = 0.096,
both in the far field of round jets (x/D > 30), and the axial mass flow
grows as dṁ/dx = 0.32 ṁ₀/D_e (Ricou & Spalding, J. Fluid Mech. 11, 1961).
The band is 25 % around B = 5.9, S = 0.097 and 0.32, the band of the
subgrid check: this box ends at 20 D, in the near field, and the exit is
square. `--figure PREFIX` writes
the pictures of the gallery entry (PREFIX_fields.png, PREFIX_decay.png).
"""

import csv
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-jet-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_square_jet.toml"
D = 0.02
UJ = 10.0
RHO = 1.2
DE = 2 * D / math.sqrt(math.pi)
B_REF, S_REF, E_REF = 5.9, 0.097, 0.32
FIT = (8.0, 16.0)

results = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    number = len(results) + 1
    start = time.time()
    status, out, err, _ = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    tail = "" if passed else f" (log {log.relative_to(TARGET)})"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<34} {note}{tail}  [{time.time() - start:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def table(path):
    with open(path) as handle:
        rows = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    if not rows:
        raise ValueError(f"{path}: no rows")
    return rows


def numbers(rows):
    return [{k: float(v) for k, v in r.items() if v not in (None, "") and re.match(r"^-?[\d.]+(e-?\d+)?$", v.strip(), re.I)} for r in rows]


def check_case():
    path = WORK / "jet_check.toml"
    path.write_text(CASE.read_text())

    def judge(status, out, err):
        text = out + err
        cells = re.search(r"estimate: (\d+) cells", text)
        ok = status == 0 and "can be run" in text and cells is not None
        return ok, f"{cells.group(1) if cells else '?'} cells; {last_line(text)}"

    return step("case and mesh", [FOEHN, "flow", str(path), "--check"], judge)


def short():
    path = WORK / "jet_short.toml"
    text = CASE.read_text().replace("end_time = 0.45", "end_time = 0.005").replace("every = 50", "every = 1")
    text = re.sub(r"fields_times = \[[^\]]*\]", "fields_times = []", text).replace("vtkhdf = true", "vtkhdf = false")
    path.write_text(text)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        out_dir = WORK / "output" / "jet_short"
        balance = numbers(table(out_dir / "balance.csv"))
        worst = max(abs(r["mass_relative"]) for r in balance)
        bounds = {r["boundary"]: r for r in table(out_dir / "boundaries.csv")}
        inflow = -float(bounds["xmin"]["mass_flow"])
        area = float(bounds["xmin"]["area"])
        history = numbers(table(out_dir / "history.csv"))
        cfl = max(r["cfl"] for r in history)
        expect = RHO * UJ * D * D
        ok = len(balance) >= 50 and worst < 1e-9 and abs(area / (D * D) - 1) < 1e-9 and abs(inflow / expect - 1) < 0.02 and cfl < 1.5
        return ok, (
            f"{len(balance)} steps, mass balance {worst:.1e}; inlet {area * 1e4:.2f} cm², inflow {inflow * 1e3:.3f} g/s "
            f"(ρU_jD² {expect * 1e3:.3f}); Courant number up to {cfl:.2f}"
        )

    return step("jet t 0..0.005 s", [FOEHN, "flow", str(path), "--quiet", "--threads", "4"], judge)


def mean_jet(folder):
    """Centreline velocity and half-velocity radius of the mean jet against
    x, from statistics.vtkhdf (the cells of the structured box)."""
    import numpy as np
    from les_fields import read_cells

    c, s = read_cells(str(Path(folder) / "statistics.vtkhdf"), ["mean_velocity_x"])
    u = s["mean_velocity_x"]
    xs = np.unique(np.round(c[:, 0], 9))
    ys = np.unique(np.round(c[:, 1], 9))
    zs = np.unique(np.round(c[:, 2], 9))

    def widths(levels, lo, hi):
        mids = 0.5 * (levels[1:] + levels[:-1])
        edges = np.concatenate([[lo], mids, [hi]])
        return np.diff(edges)

    wy, wz = widths(ys, -0.12, 0.12), widths(zs, -0.12, 0.12)
    iy = np.searchsorted(ys, np.round(c[:, 1], 9))
    iz = np.searchsorted(zs, np.round(c[:, 2], 9))
    area = wy[iy] * wz[iz]
    axis = (np.abs(c[:, 1]) < 0.0015) & (np.abs(c[:, 2]) < 0.0015)
    rows = []
    for x in xs[xs > 0]:
        sl = np.abs(c[:, 0] - x) < 1e-9
        uc = u[sl & axis].mean()
        half = (u[sl] > 0.5 * uc) & np.isfinite(u[sl])
        r_half = math.sqrt(area[sl][half].sum() / math.pi)
        flow = RHO * (u[sl] * area[sl]).sum()
        rows.append({"x": x, "uc": uc, "r": r_half, "m": flow})
    return rows


def fit(rows):
    import numpy as np

    pick = [r for r in rows if FIT[0] <= r["x"] / DE <= FIT[1]]
    xd = np.array([r["x"] / DE for r in pick])
    inv = np.array([UJ / r["uc"] for r in pick])
    rd = np.array([r["r"] / DE for r in pick])
    a, b = np.polyfit(xd, inv, 1)
    s, s0 = np.polyfit(xd, rd, 1)
    md = np.array([r["m"] / (RHO * UJ * D * D) for r in pick])
    e, e0 = np.polyfit(xd, md, 1)
    return {"B": 1.0 / a, "x0": -b / a, "S": s, "r0": s0, "E": e, "e0": e0}


def bands(folder):
    rows = mean_jet(folder)
    f = fit(rows)
    core = next((r["x"] for r in rows if r["uc"] < 0.95 * UJ), float("nan"))
    db, ds, de = f["B"] / B_REF - 1, f["S"] / S_REF - 1, f["E"] / E_REF - 1
    ok = abs(db) <= 0.25 and abs(ds) <= 0.25 and abs(de) <= 0.25
    return ok, (
        f"B {f['B']:.2f} ({db:+.0%} of 5.9), x0 {f['x0']:.1f} D_e; S {f['S']:.3f} ({ds:+.0%} of 0.097); "
        f"entrainment {f['E']:.3f} ({de:+.0%} of 0.32); core to {core / D:.1f} D"
    )


def figure(folder, prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from les_fields import plane, read_cells
    from matplotlib.colors import LogNorm

    c, f = read_cells(str(Path(folder) / "fields.vtkhdf"), ["velocity_x", "velocity_y", "velocity_z", "vorticity_magnitude"])
    cs, s = read_cells(str(Path(folder) / "statistics.vtkhdf"), ["mean_velocity_x", "rms_velocity_x"])
    speed = np.sqrt(f["velocity_x"] ** 2 + f["velocity_y"] ** 2 + f["velocity_z"] ** 2)
    panels = [
        (c, speed, "instantaneous speed |u| (m/s)", "inferno", None),
        (c, f["vorticity_magnitude"], "instantaneous vorticity magnitude |ω| (1/s)", "magma", "log"),
        (cs, s["rms_velocity_x"], "rms of the axial velocity (m/s), with the half-velocity radius of the mean jet", "viridis", None),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(12, 11.4), dpi=160, constrained_layout=True)
    rows = mean_jet(folder)
    for ax, (cent, values, title, cmap, scale) in zip(axes, panels):
        ua, ub, grid, _ = plane(cent, values, 2, 0.0)
        keep = np.abs(ub) <= 0.07
        ub, grid = ub[keep], grid[keep]
        if scale == "log":
            v = grid[np.isfinite(grid) & (grid > 0)]
            norm = LogNorm(vmin=v.max() * 3e-3, vmax=v.max())
            im = ax.pcolormesh(ua * 100, ub * 100, np.where(grid > 0, grid, np.nan), cmap=cmap, norm=norm, shading="nearest")
        else:
            im = ax.pcolormesh(ua * 100, ub * 100, grid, cmap=cmap, shading="nearest")
        if "half-velocity" in title:
            xr = [r["x"] * 100 for r in rows]
            ax.plot(xr, [r["r"] * 100 for r in rows], color="white", lw=1.2, ls="--")
            ax.plot(xr, [-r["r"] * 100 for r in rows], color="white", lw=1.2, ls="--")
        ax.fill_between([-2, 0], [-7, -7], [-1, -1], color="0.55")
        ax.fill_between([-2, 0], [1, 1], [7, 7], color="0.55")
        ax.set_aspect("equal")
        ax.set_xlim(-2, 40)
        ax.set_ylim(-6.2, 6.2)
        if ax is axes[-1]:
            ax.set_xlabel("x (cm)")
        ax.set_ylabel("y (cm)")
        ax.set_title(title, fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.85, pad=0.01)
    fig.suptitle("Square jet, D = 2 cm, U_j = 10 m/s, Re_D 13 300: LES with synthetic inflow in the duct (plane z = 0)")
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)

    fr = fit(rows)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), dpi=160, constrained_layout=True)
    xd = np.array([r["x"] / DE for r in rows])
    ax[0].plot(xd, [UJ / r["uc"] for r in rows], "o", color="#1f77b4", ms=3.5, label="LES, mean centreline velocity")
    line = np.linspace(FIT[0], max(xd), 10)
    ax[0].plot(line, (line - fr["x0"]) / fr["B"], color="#1f77b4", lw=1.6, label=f"fit over x/D_e 8 to 16: B = {fr['B']:.2f}")
    for b, style, who in ((5.8, ":", "Hussein et al. 1994"), (6.06, "--", "Panchapakesan & Lumley 1993")):
        ax[0].plot(line, (line - fr["x0"]) / b, color="black", ls=style, lw=1.1, label=f"B = {b} ({who}, far field of round jets)")
    ax[0].set_xlabel("x / D_e")
    ax[0].set_ylabel("U_j / U_c")
    ax[0].set_title("Centreline decay")
    ax[0].set_ylim(bottom=0)
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].plot(xd, [r["r"] / DE for r in rows], "o", color="#d62728", ms=3.5, label="LES, half-velocity radius (equivalent circle)")
    ax[1].plot(line, fr["S"] * line + fr["r0"], color="#d62728", lw=1.6, label=f"fit over x/D_e 8 to 16: S = {fr['S']:.3f}")
    for sv, style, who in ((0.094, ":", "Hussein et al. 1994, hot wire"), (0.102, "--", "Hussein et al. 1994, LDA")):
        mid = 0.5 * (FIT[0] + FIT[1])
        ax[1].plot(line, sv * (line - mid) + fr["S"] * mid + fr["r0"], color="black", ls=style, lw=1.1, label=f"S = {sv} ({who})")
    ax[1].set_xlabel("x / D_e")
    ax[1].set_ylabel("r½ / D_e")
    ax[1].set_title("Spreading")
    ax[1].set_ylim(bottom=0)
    ax[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Mean square jet against the self-similar round jet (equivalent diameter D_e = 2D/√π)")
    fig.savefig(f"{prefix}_decay.png")
    plt.close(fig)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(REPO / "tools" / "check"))
    print("LES8 square jet with synthetic inflow: case, short run, mean jet")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    if ok:
        check_case()
        short()
    if "--output" in sys.argv:
        folder = sys.argv[sys.argv.index("--output") + 1]
        step("full run against the round jet", [sys.executable, "-c", "pass"], lambda s, o, e: bands(folder))
        if "--figure" in sys.argv:
            figure(folder, sys.argv[sys.argv.index("--figure") + 1])
    else:
        print("SKIP  full run (t = 0.45 s, about an hour on 4 cores): give its folder with --output")
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
