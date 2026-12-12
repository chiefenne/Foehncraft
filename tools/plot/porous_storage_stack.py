"""A 3D honeycomb heat store charged with hot air, stage PM3 of the porous
plan (D273 to D275; gallery and recipe of the porous regions).

porous_storage_stack_3d.png: the middle plane of the store: the matrix
temperature of the bricks at three times, and the temperature of gas and
housing with the streamlines.
porous_storage_stack_curves.png: gas and matrix temperature on the axis at
the three times, the thermocline depth and the utilisation over time from
storage.csv, and the pressure in the middle plane.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.porous_storage_stack OUT_DIR RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/porous_storage_stack_3d.toml --out RUN
"""
import csv
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle

from tools.plot.colormaps import RAINBOW

# porous_storage_stack_3d.toml
TIMES = [1500.0, 3000.0, 6000.0]
STACK = (0.06, 0.36, 0.30, 1.05)      # x0, x1, z0, z1 (m)
SHELL = 0.06
WIDTH, HEIGHT = 0.42, 1.35
COLD, HOT = 293.0, 873.0
YMID = 0.21


def need(d, name, path):
    if name not in d:
        sys.exit(f"{path}: no field `{name}`; the file has: {', '.join(sorted(d))}")
    return d[name]


def read3d(path):
    """Cell boxes (x0, x1, y0, y1, z0, z1) and cell data of a hex mesh."""
    import h5py
    with h5py.File(path, "r") as f:
        g = f["VTKHDF"]["internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        assert np.all(np.diff(off) == 8), "hexahedra only"
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    xyz = pts[conn.reshape(-1, 8)]
    lo, hi = xyz.min(axis=1), xyz.max(axis=1)
    return np.stack([lo[:, 0], hi[:, 0], lo[:, 1], hi[:, 1], lo[:, 2], hi[:, 2]], axis=1), data


def fields_in_order(run):
    paths = sorted(glob.glob(os.path.join(run, "fields_*.vtkhdf")))
    if len(paths) < len(TIMES):
        sys.exit(f"{run}: {len(paths)} field files fields_*.vtkhdf, {len(TIMES)} expected")
    return paths[:len(TIMES)]


def middle(boxes):
    """The cells of the plane y = YMID (the layer just below it)."""
    return (boxes[:, 2] < YMID - 1e-9) & (boxes[:, 3] >= YMID - 1e-9)


def quads(b):
    return np.array([[[x0, z0], [x1, z0], [x1, z1], [x0, z1]]
                     for x0, x1, _, _, z0, z1 in b]) * 100.0


def in_stack(b):
    cx, cz = 0.5 * (b[:, 0] + b[:, 1]), 0.5 * (b[:, 4] + b[:, 5])
    return (cx > STACK[0]) & (cx < STACK[1]) & (cz > STACK[2]) & (cz < STACK[3])


def outline(ax):
    x0, x1, z0, z1 = (v * 100.0 for v in STACK)
    ax.add_patch(Rectangle((x0, z0), x1 - x0, z1 - z0, fill=False, ec="k", lw=0.9, ls="--"))
    for z in np.arange(STACK[2] + 0.15, STACK[3] - 1e-6, 0.15):
        ax.plot([x0, x1], [z * 100.0] * 2, color="k", lw=0.4, ls=":")
    ax.set_xlim(0.0, WIDTH * 100.0)
    ax.set_ylim(0.0, HEIGHT * 100.0)
    ax.set_aspect("equal")
    ax.set_xticks([0, 21, 42])


def panel(ax, b, values, title, lo, hi, cmap=RAINBOW):
    cm = matplotlib.colormaps[cmap].copy()
    cm.set_bad("0.85")
    pc = PolyCollection(quads(b), array=values, cmap=cm, edgecolors="face", linewidths=0.2)
    pc.set_clim(lo, hi)
    ax.add_collection(pc)
    outline(ax)
    ax.set_title(title, fontsize=10)
    return pc


def fields_figure(out, run):
    paths = fields_in_order(run)
    fig = plt.figure(figsize=(12.0, 8.4), constrained_layout=True)
    gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 1, 0.07])
    pc = None
    for i, (path, t) in enumerate(zip(paths, TIMES)):
        boxes, d = read3d(path)
        sel = middle(boxes)
        b = boxes[sel]
        tm = np.where(in_stack(b), need(d, "matrix_temperature", path)[sel], np.nan)
        ax = fig.add_subplot(gs[0, i])
        pc = panel(ax, b, tm, f"bricks (matrix), {t:.0f} s", COLD, HOT)
        ax.set_xlabel("x (cm)")
        if i == 0:
            ax.set_ylabel("z (cm)")
        else:
            ax.set_yticklabels([])
    # gas and housing at the middle time, with the streamlines of the gas
    path = paths[1]
    boxes, d = read3d(path)
    sel = middle(boxes)
    b = boxes[sel]
    ax = fig.add_subplot(gs[0, 3])
    panel(ax, b, need(d, "temperature", path)[sel], f"gas and housing, {TIMES[1]:.0f} s",
          COLD, HOT)
    cx, cz = 0.5 * (b[:, 0] + b[:, 1]), 0.5 * (b[:, 4] + b[:, 5])
    ux, uz = need(d, "velocity_x", path)[sel], need(d, "velocity_z", path)[sel]
    gx = np.linspace(SHELL + 0.005, WIDTH - SHELL - 0.005, 40)
    gz = np.linspace(0.13, 1.22, 120)
    from matplotlib.tri import LinearTriInterpolator, Triangulation
    gas = (cx > SHELL) & (cx < WIDTH - SHELL) & (cz > 0.12) & (cz < 1.23)
    tri = Triangulation(cx[gas], cz[gas])
    X, Z = np.meshgrid(gx, gz)
    UX = LinearTriInterpolator(tri, ux[gas])(X, Z).filled(0.0)
    UZ = LinearTriInterpolator(tri, uz[gas])(X, Z).filled(0.0)
    ax.streamplot(gx * 100.0, gz * 100.0, UX, UZ, color="w", density=(0.7, 1.4),
                  linewidth=0.6, arrowsize=0.6)
    ax.set_yticklabels([])
    ax.set_xlabel("x (cm)")
    fig.colorbar(pc, cax=fig.add_subplot(gs[0, 4]), label="temperature (K)")
    fig.suptitle("Charging a honeycomb store in 3D: air at 873 K from the top into 2 × 2 × 5 "
                 "ceramic bricks at 293 K in a refractory housing (middle plane)", fontsize=12)
    fig.savefig(os.path.join(out, "porous_storage_stack_3d.png"), dpi=110)
    plt.close(fig)


def storage_csv(run):
    with open(os.path.join(run, "storage.csv")) as f:
        rows = [r for r in csv.reader(line for line in f if not line.startswith("#"))]
    head, body = rows[0], np.array(rows[1:], dtype=float)
    return {h: body[:, i] for i, h in enumerate(head)}


def curves_figure(out, run):
    paths = fields_in_order(run)
    fig = plt.figure(figsize=(13.0, 5.6), constrained_layout=True)
    gs = fig.add_gridspec(1, 4, width_ratios=[1.1, 1.3, 0.55, 0.05])
    # the axis of the store at the three times
    ax = fig.add_subplot(gs[0, 0])
    colors = ["#2b6cb0", "#d69e2e", "#c53030"]
    for path, t, col in zip(paths, TIMES, colors):
        boxes, d = read3d(path)
        sel = middle(boxes) & (boxes[:, 0] < YMID - 1e-9) & (boxes[:, 1] >= YMID - 1e-9)
        z = 0.5 * (boxes[sel, 4] + boxes[sel, 5])
        o = np.argsort(-z)
        z = z[o] * 100.0
        ax.plot(need(d, "temperature", path)[sel][o], z, "-", color=col, lw=1.3,
                label=f"gas, {t:.0f} s")
        tm = np.where((z > STACK[2] * 100.0) & (z < STACK[3] * 100.0),
                      need(d, "matrix_temperature", path)[sel][o], np.nan)
        ax.plot(tm, z, "--", color=col, lw=1.3, label=f"bricks, {t:.0f} s")
    ax.axhspan(STACK[2] * 100.0, STACK[3] * 100.0, color="0.92", zorder=0)
    ax.set_ylim(0.0, HEIGHT * 100.0)
    ax.set_xlim(COLD - 20.0, HOT + 20.0)
    ax.set_xlabel("temperature (K) on the axis")
    ax.set_ylabel("z (cm)")
    ax.legend(fontsize=8, loc="lower right")
    ax.set_title("on the axis; the stack is shaded", fontsize=10)
    # the storage outputs over time
    s = storage_csv(run)
    t = s["time"] / 60.0
    ax = fig.add_subplot(gs[0, 1])
    ax.plot(t, s["stack_front"] * 100.0, color="#c53030", lw=1.6, label="thermocline depth")
    th = np.where(s["stack_thickness"] > 0.0, s["stack_thickness"] * 100.0, np.nan)
    ax.plot(t, th, color="#d69e2e", lw=1.4, label="thermocline thickness (90 % to 10 %)")
    ax.set_xlabel("time (min)")
    ax.set_ylabel("cm along the channels from the hot end")
    ax.set_ylim(0.0, (STACK[3] - STACK[2]) * 100.0)
    ax2 = ax.twinx()
    ax2.plot(t, s["stack_utilisation"], color="#2b6cb0", lw=1.6, label="utilisation")
    ax2.set_ylabel("utilisation (stored heat over heat at 873 K)")
    ax2.set_ylim(0.0, 1.0)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper left")
    nu = np.nanmean(s["stack_nusselt"][len(t) // 2:])
    re = np.nanmean(s["stack_reynolds"][len(t) // 2:])
    ax.set_title(f"storage.csv: channel Re {re:.0f}, Nu of the developing flow per brick "
                 f"{nu:.2f}", fontsize=10)
    # the pressure in the middle plane
    path = paths[-1]
    boxes, d = read3d(path)
    sel = middle(boxes)
    b = boxes[sel]
    cx = 0.5 * (b[:, 0] + b[:, 1])
    gas = (cx > SHELL) & (cx < WIDTH - SHELL) | (cx > 0.12) & (cx < 0.30)
    p = np.where(gas, need(d, "pressure", path)[sel], np.nan)
    ax = fig.add_subplot(gs[0, 2])
    pc = panel(ax, b, p, "pressure (Pa)", np.nanmin(p), np.nanmax(p), cmap="viridis")
    ax.set_xlabel("x (cm)")
    ax.set_ylabel("z (cm)")
    fig.colorbar(pc, cax=fig.add_subplot(gs[0, 3]), label="pressure (Pa)")
    fig.suptitle("The charge of the 3D store: temperatures on the axis, thermocline and "
                 "utilisation over time, pressure", fontsize=12)
    fig.savefig(os.path.join(out, "porous_storage_stack_curves.png"), dpi=110)
    plt.close(fig)


def main():
    out, run = sys.argv[1:3]
    fields_figure(out, run)
    curves_figure(out, run)


if __name__ == "__main__":
    main()
