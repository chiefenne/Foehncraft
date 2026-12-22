"""A piston wave maker drives a solitary wave onto a beach (volume of fluid on
a deforming mesh).

vof_wave_maker.png: the water at five times, coloured by its speed, over the
cells of the moving mesh.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/vof_wave_maker.toml --out output/vof_wave_maker
    python3 -m tools.plot.vof_wave_maker OUT_DIR output/vof_wave_maker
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

STEPS = (500, 1100, 1700, 2100, 2500)
DEPTH, WAVE = 0.2, 0.06


def quads(path):
    """The front faces of the cells, the cell data and the time."""
    with h5py.File(path, "r") as f:
        g = internal(f)
        points = g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8)
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
        time = float(f.attrs["time"]) if "time" in f.attrs else float("nan")
    for name in ("volume_fraction", "velocity"):
        if name not in data:
            raise SystemExit(f"{path} has no cell field `{name}`; it has {', '.join(sorted(data))}")
    # the four corners of each cell on its front, in turn around it
    xyz = points[cells]
    first = np.argsort(xyz[:, :, 2], axis=1, kind="stable")[:, :4]
    quad = np.take_along_axis(xyz, first[:, :, None], axis=1)[:, :, :2]
    r = quad - quad.mean(axis=1, keepdims=True)
    turn = np.argsort(np.arctan2(r[:, :, 1], r[:, :, 0]), axis=1)
    return np.take_along_axis(quad, turn[:, :, None], axis=1), data, time


def surface(poly, alpha):
    """The height of the water per column of cells: x and the height over the floor."""
    x = poly[:, :, 0].mean(axis=1)
    area = 0.5 * np.abs(
        (poly[:, 2, 0] - poly[:, 0, 0]) * (poly[:, 3, 1] - poly[:, 1, 1])
        - (poly[:, 3, 0] - poly[:, 1, 0]) * (poly[:, 2, 1] - poly[:, 0, 1])
    )
    order = np.argsort(x)
    index = np.zeros(len(x), dtype=int)
    index[order] = np.cumsum(np.diff(x[order], prepend=x[order[0]]) > 1e-5)
    cells = np.bincount(index)
    width = np.bincount(index, np.ptp(poly[:, :, 0], axis=1)) / cells
    return np.bincount(index, x) / cells, np.bincount(index, alpha * area) / width


def field_file(run, step):
    path = os.path.join(run, f"fields_{step:06}.vtkhdf")
    if not os.path.exists(path):
        have = ", ".join(sorted(f for f in os.listdir(run) if f.startswith("fields_")))
        raise SystemExit(f"{run} has no {os.path.basename(path)}; it has {have}")
    return path


def plot(out, run):
    fig, axes = plt.subplots(len(STEPS), 1, figsize=(13.0, 12.0), sharex=True)
    norm = plt.Normalize(0.0, 1.5)
    cmap = plt.get_cmap(RAINBOW)
    for ax, step in zip(axes, STEPS, strict=True):
        poly, data, time = quads(field_file(run, step))
        alpha = data["volume_fraction"][:, None]
        colour = cmap(norm(np.linalg.norm(data["velocity"], axis=1)))[:, :3]
        mixed = alpha * colour + (1.0 - alpha) * 0.96
        ax.add_collection(PolyCollection(poly, facecolors=mixed, edgecolors=(0, 0, 0, 0.08), linewidths=0.2))
        piston = poly[:, :, 0].min()
        ax.axvspan(-0.05, piston, color="0.35")
        floor = np.array([[4.0, 0.0], [7.0, 0.375], [7.0, 0.0]])
        ax.fill(*floor.T, color="0.55")
        ax.set_xlim(-0.05, 7.0)
        ax.set_ylim(0.0, 0.45)
        ax.set_ylabel("y (m)")
        ax.set_title(f"t = {time:.1f} s", fontsize=11)
    axes[-1].set_xlabel("x (m)")
    fig.suptitle("A piston drives a solitary wave onto a beach of slope 1:8 (deforming mesh)", fontsize=14)
    fig.subplots_adjust(left=0.05, right=0.9, bottom=0.05, top=0.92, hspace=0.28)
    bar = fig.add_axes((0.92, 0.25, 0.013, 0.5))
    scale = plt.cm.ScalarMappable(norm, cmap)
    fig.colorbar(scale, cax=bar, label="speed of the water (m/s)", extend="max")
    fig.savefig(os.path.join(out, "vof_wave_maker.png"), dpi=100)
    plt.close(fig)


def crest(run):
    """The crest of the wave over the flat floor against the solitary wave."""
    c = np.sqrt(9.81 * (DEPTH + WAVE))
    seen = []
    for name in sorted(os.listdir(run)):
        if name.startswith("fields_") and name.endswith(".vtkhdf"):
            poly, data, time = quads(os.path.join(run, name))
            x, h = surface(poly, data["volume_fraction"])
            i = int(h.argmax())
            if x[i] > 3.5:
                break  # over the beach
            if x[i] > 1.5:
                # the crest of the parabola through three columns
                d = (h[i - 1] - h[i + 1]) / (2.0 * (h[i - 1] - 2.0 * h[i] + h[i + 1]))
                seen.append((time, x[i] + d * (x[i + 1] - x[i]), h[i] - DEPTH))
    t, x, a = np.array(seen).T
    speed = np.polyfit(t, x, 1)[0]
    print(f"crest between x = {x[0]:.2f} and {x[-1]:.2f} m: height {a.mean():.4f} m ({a[0]:.4f} to {a[-1]:.4f}; {WAVE})")
    print(f"speed {speed:.4f} m/s, sqrt(g (h + H)) = {c:.4f} m/s ({100 * (speed / c - 1):+.1f} %)")


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    crest(sys.argv[2])
    plot(sys.argv[1], sys.argv[2])


if __name__ == "__main__":
    main()
