"""Laminar boundary layer flashback of a lean hydrogen flame in a tube
(stage H7, gallery and recipe of flashback).

hydrogen_flashback_tube.png: the temperature in the tube of 4 mm, mirrored
about its axis, at 1, 2, 4 and 6 ms, at the critical bulk velocity of the
criterion of Lewis and von Elbe (the flame runs upstream along the cold
wall) and at four times it (the flame is carried downstream), with the
leading point (the most upstream cell above 971 K) of the three runs over
time.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.hydrogen_flashback OUT_DIR WORK

where WORK holds the run folders flashback_hydrogen_tube_konnov_u035/,
_u070/ and _u140/ (`foehn flow
examples/cases/flow/flashback_hydrogen_tube_konnov.toml --out WORK/<run>
--set constants.U=0.35`, 0.7 and 1.4), as tools/check/hydrogen_flashback.py
leaves them in target/hydrogen-flashback-check. A missing run is left out.
"""
import glob
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW

TUBE = "flashback_hydrogen_tube_konnov"
RUNS = [(0.35, "#1f77b4"), (0.70, "#2ca02c"), (1.40, "#d62728")]
SHOWN = (0.35, 1.40)
STEPS = (100, 200, 400, 600)
DT = 1.0e-5
T_MID = 971.0
LENGTH = 12.0  # mm
RADIUS = 2.0  # mm


def folder(work, u):
    return os.path.join(work, f"{TUBE}_u{round(u * 100):03d}")


def snapshot(path):
    """Cell centroids (x, r) in mm and the temperature of a fields file."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF"]
        g = g if "Points" in g else g["internal"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        t = g["CellData"]["temperature"][:]
    cen = np.array([pts[conn[a:b]].mean(axis=0) for a, b in zip(off[:-1], off[1:])])
    return cen[:, 0] * 1e3, np.hypot(cen[:, 1], cen[:, 2]) * 1e3, t


def step_of(run):
    """The time step of a run (s), from its resolved case file."""
    with open(os.path.join(run, "case.resolved.toml")) as f:
        for row in f:
            if row.split("=")[0].strip() == "time_step":
                return float(row.split("=")[1])
    return DT


def leading(run):
    """(t in ms, x of the leading point in mm) of every fields file."""
    dt = step_of(run)
    out = []
    for path in sorted(glob.glob(os.path.join(run, "fields_*.vtkhdf"))):
        n = int(os.path.basename(path).split("_")[1].split(".")[0])
        x, _, t = snapshot(path)
        hot = t > T_MID
        out.append((n * dt * 1e3, x[hot].min() if hot.any() else np.nan))
    return np.array(out)


def main(out, work):
    os.makedirs(out, exist_ok=True)
    shown = [u for u in SHOWN if os.path.isdir(folder(work, u))]
    fig = plt.figure(figsize=(8.0, 8.4))
    grid = fig.add_gridspec(len(STEPS) + 1, 2, height_ratios=[1] * len(STEPS) + [1.9], hspace=0.48, wspace=0.08)
    image = None
    for j, u in enumerate(shown):
        for i, n in enumerate(STEPS):
            ax = fig.add_subplot(grid[i, j])
            run = folder(work, u)
            dt = step_of(run) if os.path.isdir(run) else DT
            n_run = round(n * DT / dt)
            path = os.path.join(run, f"fields_{n_run:06d}.vtkhdf")
            if os.path.isfile(path):
                x, r, t = snapshot(path)
                X = np.concatenate([x, x])
                R = np.concatenate([r, -r])
                T = np.concatenate([t, t])
                tri = mtri.Triangulation(X, R)
                xy = np.c_[X, R][tri.triangles]
                tri.set_mask(np.ptp(xy, axis=1).max(axis=1) > 0.5)
                image = ax.tripcolor(tri, T, cmap=RAINBOW, vmin=298.0, vmax=1700.0, shading="gouraud", rasterized=True)
                ax.tricontour(tri, T, levels=[T_MID], colors="white", linewidths=0.8)
            for y in (-RADIUS, RADIUS):
                ax.axhline(y, color="0.25", lw=2.0)
            ax.set_xlim(0.0, LENGTH)
            ax.set_ylim(-RADIUS - 0.15, RADIUS + 0.15)
            ax.set_aspect("equal")
            ax.tick_params(labelsize=7)
            if i < len(STEPS) - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("x (mm)", fontsize=8)
            if j == 0:
                ax.set_ylabel("r (mm)", fontsize=8)
            else:
                ax.set_yticklabels([])
            ax.set_title(f"U = {u:.2f} m/s, t = {n * DT * 1e3:.0f} ms", fontsize=8)
    if image is not None:
        cax = fig.add_axes([0.92, 0.36, 0.015, 0.52])
        bar = fig.colorbar(image, cax=cax)
        bar.set_label("temperature (K)", fontsize=8)
        bar.ax.tick_params(labelsize=7)
    ax = fig.add_subplot(grid[len(STEPS), :])
    for u, colour in RUNS:
        run = folder(work, u)
        if not os.path.isdir(run):
            continue
        lp = leading(run)
        if lp.size == 0:
            continue
        ax.plot(lp[:, 0], lp[:, 1], "o-", color=colour, ms=3, lw=1.5, label=f"U = {u:.2f} m/s (8U/D = {8 * u / 0.004:.0f} 1/s)")
    ax.set_xlabel("time (ms)", fontsize=8)
    ax.set_ylabel("leading point x (mm)", fontsize=8)
    ax.set_ylim(0.0, LENGTH)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="best")
    fig.suptitle("lean hydrogen (phi 0.5) in a 4 mm tube at 298 K: the criterion's critical wall gradient g_c = S_L^2/(10 alpha) = 705 1/s",
                 fontsize=9, y=0.93)
    path = os.path.join(out, "hydrogen_flashback_tube.png")
    fig.savefig(path, dpi=100, bbox_inches="tight")
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    main(sys.argv[1], sys.argv[2])
