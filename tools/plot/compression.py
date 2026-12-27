"""Melting and solidification, stage P8: compression moulding.

compression.png: a round charge of melt in a closing mould, coloured by its
speed, and the force of the press against the exact one.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.compression OUT.png WORK

WORK is target/compression-check of `python3 tools/check/compression.py`.
"""
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.compression import END, MELTS, force, height, pressed

STEP, TALL = 1e-3, 4.0  # s; the height is drawn four times as large


def cells(path):
    """Radius and height (mm), speed (mm/s) and share of melt, by rows."""
    with h5py.File(path) as f:
        g = f["VTKHDF"]["internal"]
        a, u, p, n, o = (
            g[k][:]
            for k in ("CellData/volume_fraction", "CellData/velocity", "Points", "Connectivity", "Offsets")
        )
    c = np.add.reduceat(p[n], o[:-1], axis=0) / np.diff(o)[:, None]
    order = np.lexsort((np.round(c[:, 0], 7), np.round(c[:, 1], 6)))
    nx = int(np.argmax(np.diff(c[order, 0]) < 0)) + 1
    x, r = 1e3 * c[order, 0].reshape(-1, nx), 1e3 * c[order, 1].reshape(-1, nx)
    speed = 1e3 * np.linalg.norm(u, axis=1)[order].reshape(-1, nx)
    return r, x, speed, a[order].reshape(-1, nx)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    files = [p for p in sorted((work / "plain").glob("fields_0*.vtkhdf")) if int(p.stem[-6:]) > 0]
    fig = plt.figure(figsize=(14.0, 8.0), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.15, 1.0))
    axes = top.subplots(len(files), 1, sharex=True, sharey=True)
    shown = None
    for ax, path in zip(axes, files):
        r, x, speed, a = cells(path)
        t = STEP * int(path.stem[-6:])
        for side in (-1, 1):
            shown = ax.pcolormesh(side * r[::side], TALL * x[::side], np.where(a > 0.5, speed, np.nan)[::side], shading="nearest",
                                  cmap="plasma", vmin=0, vmax=40)
        h = 1e3 * height(t)
        ax.fill_between([-70, 70], TALL * h, TALL * 2.4, color="0.45")
        ax.fill_between([-70, 70], -1.5, 0, color="0.45")
        ax.set_ylim(-1.5, TALL * 2.4)
        ax.set_yticks([])
        ax.set_facecolor("#e8f1f6")
        ax.text(69, TALL * 2.15, f"{t:.2f} s, {h:.2f} mm", ha="right", va="center", color="white", weight="bold")
    axes[0].set_title("A round charge of melt is pressed flat (cut through the middle, height drawn 4 times)", loc="left")
    axes[-1].set_xlabel("radius (mm)")
    top.colorbar(shown, ax=axes, label="speed of the melt (mm/s)")
    panels = bottom.subplots(1, 2)
    t = np.linspace(0, END, 200)
    for ax, (name, (_, n)) in zip(panels, MELTS.items()):
        ax.plot(t, [force(name, v) / 1e3 for v in t], color="black", lw=1.4, label="exact, thin charge")
        some = pressed(work / name)[49::50]
        ax.plot([v[0] for v in some], [v[1] / 1e3 for v in some], "o", color="#e0701a", label="computed")
        ax.set_xlabel("time (s)")
        ax.set_ylabel("force of the press (kN)")
        ax.set_title("Constant viscosity" if n == 1 else f"Melt that thins (power law, n = {n})", loc="left")
        ax.grid(alpha=0.3)
        ax.legend(loc="upper left")
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
