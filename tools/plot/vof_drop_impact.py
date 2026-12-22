"""A water drop on a wall that water wets and on one that repels it (volume
of fluid with a contact angle).

vof_drop_impact.png: the speed of the water in the section through the axis
of the drop at five times; above the wall with a contact angle of 40 degrees,
below the wall with 155 degrees.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/vof_drop_spread.toml --out output/vof_drop_spread
    target/release/foehn flow examples/cases/flow/vof_drop_rebound.toml --out output/vof_drop_rebound
    python3 -m tools.plot.vof_drop_impact OUT_DIR output/vof_drop_spread output/vof_drop_rebound
"""

import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import internal

TIMES = [1.0, 2.5, 5.0, 8.0, 14.0]  # ms
TOP = 0.5  # m/s


def rectangles(path):
    """The cells of the wedge as rectangles in height and radius, the cell
    fields and the time. The cells at the axis are prisms."""
    with h5py.File(path) as f:
        g = internal(f)
        points = g["Points"][:]
        nodes = g["Connectivity"][:]
        start = g["Offsets"][:-1]
        data = {k: g["CellData"][k][:] for k in ("volume_fraction", "velocity")}
        time = float(f.attrs["time"])
    x, r = points[nodes, 0], np.hypot(points[nodes, 1], points[nodes, 2])
    x0, x1 = np.minimum.reduceat(x, start), np.maximum.reduceat(x, start)
    r0, r1 = np.minimum.reduceat(r, start), np.maximum.reduceat(r, start)
    return np.stack([np.stack([x0, x1, x1, x0], 1), np.stack([r0, r0, r1, r1], 1)], axis=-1), data, time


def snapshots(run):
    """The fields files of the run and their times in ms."""
    names = sorted(f for f in os.listdir(run) if f.startswith("fields_") and f.endswith(".vtkhdf"))
    if not names:
        raise SystemExit(f"{run} has no fields_*.vtkhdf")
    out = []
    for name in names:
        poly, data, time = rectangles(os.path.join(run, name))
        out.append((1e3 * time, poly, data))
    return out


def main():
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    runs = [("contact angle 40°", sys.argv[2]), ("contact angle 155°", sys.argv[3])]
    norm = plt.Normalize(0.0, TOP)
    cmap = plt.get_cmap(RAINBOW)
    fig, axes = plt.subplots(2, len(TIMES), figsize=(15.0, 5.4), constrained_layout=True, sharex=True, sharey=True)
    for row, (label, run) in zip(axes, runs):
        steps = snapshots(run)
        for time, poly, data in steps:
            a = data["volume_fraction"]
            c = poly.mean(axis=1)
            wet = (a > 0.5) & (c[:, 0] < c[:, 0].min() * 1.01)
            foot = 2e3 * c[wet, 1].max() if wet.any() else 0.0
            print(f"{label}, {time:.1f} ms: foot {foot:.2f} mm wide, top {1e3 * c[a > 0.5, 0].max():.2f} mm")
        for axis, want in zip(row, TIMES):
            time, poly, data = min(steps, key=lambda s: abs(s[0] - want))
            a = data["volume_fraction"][:, None]
            speed = np.linalg.norm(data["velocity"], axis=1)
            colour = a * cmap(norm(speed))[:, :3] + (1.0 - a) * 0.96
            # x is the height and y the radius: both halves of the section
            for side in (1.0, -1.0):
                p = 1e3 * np.stack([side * poly[..., 1], poly[..., 0]], axis=-1)
                axis.add_collection(PolyCollection(p, facecolors=colour, edgecolors="face", linewidths=0.2))
            axis.fill([-4.0, 4.0, 4.0, -4.0], [-0.25, -0.25, 0.0, 0.0], color="0.35")
            axis.set_xlim(-4.0, 4.0)
            axis.set_ylim(-0.25, 4.5)
            axis.set_aspect("equal")
            axis.set_title(f"{time:.1f} ms")
        row[0].set_ylabel(f"{label}\nheight (mm)")
    for axis in axes[1]:
        axis.set_xlabel("radius (mm)")
    fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=axes, label="speed of the water (m/s)", extend="max", pad=0.01)
    fig.savefig(os.path.join(out, "vof_drop_impact.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
