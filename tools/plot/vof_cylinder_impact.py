"""Water runs against a cylinder that is cut out of the mesh (volume of
fluid with cut cells).

vof_cylinder_impact.png: the speed of the water at six times, and the force
of the water on the cylinder.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/vof_cylinder_impact.toml --out output/vof_cylinder_impact
    python3 -m tools.plot.vof_cylinder_impact OUT_DIR output/vof_cylinder_impact
"""

import csv
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Circle

from tools.plot.colormaps import RAINBOW
from tools.plot.immersed_cut import read

TIMES = [0.16, 0.26, 0.32, 0.38, 0.50, 0.62]  # s
CENTRE, RADIUS = (0.6, 0.06), 0.04
DEPTH = 0.01  # m, the thickness of the mesh


def forces(run):
    path = os.path.join(run, "forces.csv")
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    if not rows or "cylinder_fx" not in rows[0]:
        raise SystemExit(f"{path} has no column cylinder_fx; it has {', '.join(rows[0]) if rows else 'no rows'}")
    return [np.array([float(r[k]) for r in rows]) for k in ("time", "cylinder_fx", "cylinder_fy")]


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    files = {}
    for name in sorted(os.listdir(run)):
        if name.startswith("fields_") and name.endswith(".vtkhdf"):
            with h5py.File(os.path.join(run, name)) as f:
                files[float(f.attrs["time"])] = os.path.join(run, name)
    if not files:
        raise SystemExit(f"{run} has no fields_*.vtkhdf")
    fig = plt.figure(figsize=(13.0, 9.6), constrained_layout=True)
    grid = fig.add_gridspec(4, 2, height_ratios=[1.0, 1.0, 1.0, 0.9])
    norm = plt.Normalize(0.0, 2.5)
    cmap = plt.get_cmap(RAINBOW)
    axes = []
    for i, want in enumerate(TIMES):
        time = min(files, key=lambda t: abs(t - want))
        polys, owner, data, _ = read(files[time])
        data = {k: data[k][owner] for k in ("volume_fraction", "velocity")}
        axis = fig.add_subplot(grid[i // 2, i % 2])
        a = np.clip(data["volume_fraction"], 0.0, 1.0)[:, None]
        speed = np.linalg.norm(data["velocity"], axis=1)
        colour = a * cmap(norm(speed))[:, :3] + (1.0 - a) * 0.96
        axis.add_collection(PolyCollection(polys, facecolors=colour, edgecolors="face", linewidths=0.2))
        axis.add_patch(Circle(CENTRE, RADIUS, color="0.35"))
        axis.set_xlim(0.0, 1.0)
        axis.set_ylim(0.0, 0.32)
        axis.set_aspect("equal")
        axis.set_title(f"t = {time:.2f} s")
        axis.set_ylabel("y (m)")
        axes.append(axis)
    fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=axes, label="speed of the water (m/s)", extend="max", pad=0.01)
    axis = fig.add_subplot(grid[3, :])
    time, fx, fy = forces(run)
    axis.plot(time, fx / DEPTH, label="along the floor")
    axis.plot(time, fy / DEPTH, label="upwards")
    weight = 998.2 * 9.81 * np.pi * RADIUS**2
    axis.axhline(weight, color="k", ls="--", lw=1.0, label="buoyancy under water at rest")
    axis.set_xlabel("time (s)")
    axis.set_ylabel("force (N per m)")
    axis.grid(alpha=0.3)
    axis.legend()
    i = int(np.argmax(fx))
    print(f"largest force along the floor {fx[i] / DEPTH:.1f} N/m at {time[i]:.3f} s, upwards {fy.max() / DEPTH:.1f} N/m")
    fig.savefig(os.path.join(out, "vof_cylinder_impact.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
