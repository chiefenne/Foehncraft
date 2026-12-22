"""A water column that collapses in the corner of a tank, in 3D (volume of
fluid, L3; gallery and recipe of the pull request with gravity on ranks).

vof_dam_break_3d.png: the free surface at four times, coloured by the speed
of the water. The surface is drawn as its height over the floor, the length
of the water in each column of cells.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/vof_dam_break_3d.toml --out output/vof_dam_break_3d
    python3 -m tools.plot.vof_dam_break_3d OUT_DIR output/vof_dam_break_3d
"""

import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import internal

STEPS = (100, 250, 400, 650)


def boxes(path):
    """Cell centres, cell data and the time of a file of a generated box."""
    with h5py.File(path, "r") as f:
        g = internal(f)
        points = g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8)
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
        time = float(f.attrs["time"]) if "time" in f.attrs else float("nan")
    for name in ("volume_fraction", "velocity"):
        if name not in data:
            raise SystemExit(f"{path} has no cell field `{name}`; it has {', '.join(sorted(data))}")
    return points[cells].mean(axis=1), points, data, time


def surface(centre, points, data):
    """The height of the water and its mean speed on the (x, z) lattice."""
    axes, index = zip(*(np.unique(centre[:, i].round(9), return_inverse=True) for i in range(3)), strict=True)
    n = [len(a) for a in axes]
    alpha = np.zeros(n)
    speed = np.zeros(n)
    alpha[index] = data["volume_fraction"]
    speed[index] = np.linalg.norm(data["velocity"], axis=1)
    h = np.ptp(points[:, 1]) / n[1]
    water = alpha.sum(axis=1)
    mean = (alpha * speed).sum(axis=1) / np.maximum(water, 1e-12)
    return axes[0], axes[2], water * h, mean


def plot(out, run):
    fig = plt.figure(figsize=(13.0, 10.0))
    norm = plt.Normalize(0.0, 2.5)
    cmap = plt.get_cmap(RAINBOW)
    for i, step in enumerate(STEPS):
        path = os.path.join(run, f"fields_{step:06}.vtkhdf")
        if not os.path.exists(path):
            have = ", ".join(sorted(f for f in os.listdir(run) if f.startswith("fields_")))
            raise SystemExit(f"{run} has no {os.path.basename(path)}; it has {have}")
        centre, points, data, time = boxes(path)
        x, z, height, speed = surface(centre, points, data)
        ax = fig.add_subplot(2, 2, i + 1, projection="3d", computed_zorder=False)
        xx, zz = np.meshgrid(x, z, indexing="ij")
        colours = cmap(norm(speed))
        colours[height < 1e-3] = (0.88, 0.88, 0.88, 1.0)  # the dry floor
        ax.plot_surface(xx, zz, height, facecolors=colours, rstride=1, cstride=1, shade=False,
                        edgecolor=(0.0, 0.0, 0.0, 0.25), linewidth=0.25)
        lo, hi = points.min(axis=0), points.max(axis=0)
        ax.set_xlim(lo[0], hi[0])
        ax.set_ylim(hi[2], lo[2])
        ax.set_zlim(0.0, 0.4)
        ax.set_box_aspect((hi[0] - lo[0], hi[2] - lo[2], 0.4))
        ax.view_init(elev=32, azim=-62)
        ax.set_xlabel("x (m)")
        ax.set_ylabel("z (m)")
        ax.set_zlabel("height (m)")
        ax.set_title(f"t = {time:.2f} s", fontsize=12, y=0.98)
    fig.subplots_adjust(left=0.01, right=0.89, bottom=0.03, top=0.93, wspace=0.05, hspace=0.05)
    bar = fig.add_axes((0.92, 0.25, 0.015, 0.5))
    scale = plt.cm.ScalarMappable(norm, cmap)
    fig.colorbar(scale, cax=bar, label="mean speed of the water in the column (m/s)", extend="max")
    fig.suptitle("A water column collapses in the corner of a tank (3D, four ranks)", fontsize=14)
    fig.savefig(os.path.join(out, "vof_dam_break_3d.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    plot(sys.argv[1], sys.argv[2])


if __name__ == "__main__":
    main()
