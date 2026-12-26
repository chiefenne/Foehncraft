"""Bubbles in a stirred vessel (step 36, stage CV5, first part): the gas
fraction, the speed of the water and the way the bubbles slip through it.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.aerated OUT.png RUN [FILE.vtkhdf]

Reads a two-fluid run of a slab one cell thick between two planes z
(examples/studies/mixer/aerated.toml), by default its end.
"""

import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

from tools.plot.colormaps import RAINBOW  # noqa: E402
from tools.plot.nozzle import internal  # noqa: E402

NAMES = ["velocity_x", "velocity_y", "gas_velocity_x", "gas_velocity_y", "volume_fraction"]


def slab(path):
    """The cells as polygons in x, y (mm) and the fields."""
    with h5py.File(path, "r") as f:
        g = internal(f)
        pts, conn, offs = g["Points"][...], g["Connectivity"][...], g["Offsets"][...]
        missing = [n for n in NAMES if n not in g["CellData"]]
        if missing:
            raise SystemExit(f"{path}: no cell field {missing[0]}; available: {', '.join(sorted(g['CellData']))}")
        vals = [np.asarray(g["CellData"][n][...], dtype=float) for n in NAMES]
    low = pts[:, 2] < 0.5 * (pts[:, 2].min() + pts[:, 2].max())
    polygons = []
    for a, b in zip(offs[:-1], offs[1:]):
        p = pts[conn[a:b]]
        p = 1e3 * p[low[conn[a:b]]][:, :2]
        d = p - p.mean(axis=0)
        polygons.append(p[np.argsort(np.arctan2(d[:, 1], d[:, 0]))])
    return polygons, vals


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    out, run = sys.argv[1:3]
    name = sys.argv[3] if len(sys.argv) == 4 else "fields.vtkhdf"
    polygons, (u, v, ug, vg, a) = slab(os.path.join(run, name))
    mid = np.array([p.mean(axis=0) for p in polygons])
    speed = np.hypot(u, v)
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 6.2), constrained_layout=True)
    panels = [
        (axes[0], 100.0 * a, (0.0, float(np.percentile(100.0 * a, 99.0))), "gas fraction (%)", "Air in the vessel"),
        (axes[1], speed, (0.0, float(speed.max())), "speed of the water (m/s)", "Water, and where the bubbles slip to (arrows)"),
    ]
    for ax, f, limits, label, title in panels:
        m = PolyCollection(polygons, array=f, cmap=RAINBOW, edgecolors="face", linewidths=0.2)
        m.set_clim(*limits)
        ax.add_collection(m)
        ax.set_facecolor("#444444")
        size = 1.03 * np.abs(mid).max()
        ax.set_xlim(-size, size)
        ax.set_ylim(-size, size)
        ax.set_aspect("equal")
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
        ax.set_title(title, fontsize=12)
        fig.colorbar(m, ax=ax, shrink=0.9, label=label)
    # one arrow per square of 5 mm: the cell next to its middle
    s = np.arange(-60.0, 60.1, 5.0)
    pick = []
    for x in s:
        for y in s:
            d = np.hypot(mid[:, 0] - x, mid[:, 1] - y)
            i = int(d.argmin())
            if d[i] < 1.5:
                pick.append(i)
    slip = np.column_stack([ug - u, vg - v])[pick]
    long = np.hypot(*slip.T)
    print(f"slip of the bubbles: median {np.median(long):.3f} m/s, largest shown {long.max():.3f} m/s")
    slip *= np.minimum(1.0, np.percentile(long, 90) / np.maximum(long, 1e-12))[:, None]
    axes[1].quiver(mid[pick, 0], mid[pick, 1], slip[:, 0], slip[:, 1], color="white", width=0.003)
    fig.savefig(out, dpi=100)
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
