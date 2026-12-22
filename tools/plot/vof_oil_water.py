"""Oil and water stirred by three rotors (volume of fluid on sliding meshes).

vof_oil_water.png: the vessel at six times, the oil in warm colours and the
water in cold ones, both by their speed.

    pip install gmsh matplotlib h5py numpy
    python3 examples/meshes/three_mixer.py
    target/release/foehn flow examples/studies/three_mixer/oil_water.toml --out output/oil_water
    python3 -m tools.plot.vof_oil_water OUT_DIR output/oil_water
"""

import os
import sys
from itertools import pairwise

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

TOP = 1.0  # m/s


def read(path):
    """The cells as their polygons on the boundary `zmin`, α, the speed and
    the walls."""
    with h5py.File(path) as f:
        g = f["VTKHDF"]
        data = g["internal"]["CellData"]
        for name in ("volume_fraction", "velocity"):
            if name not in data:
                raise SystemExit(f"{path} has no cell field `{name}`; it has {', '.join(sorted(data))}")
        b = g["zmin"]
        points = b["Points"][:, :2]
        ends = b["Polygons"]["Offsets"][:]
        nodes = b["Polygons"]["Connectivity"][:]
        cell = b["CellData"]["OwnerCell"][:]
        alpha = data["volume_fraction"][:][cell]
        speed = np.linalg.norm(data["velocity"][:], axis=1)[cell]
    return [points[nodes[i:j]] for i, j in pairwise(ends)], alpha, speed


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    files = sorted(f for f in os.listdir(run) if f.startswith("fields_") and f.endswith(".vtkhdf"))
    if len(files) < 6:
        raise SystemExit(f"{run} has {len(files)} fields_*.vtkhdf, six are drawn")
    norm = plt.Normalize(0.0, TOP)
    oil, water = plt.get_cmap("YlOrRd"), plt.get_cmap("GnBu")
    fig, axes = plt.subplots(3, 2, figsize=(13.0, 12.0), constrained_layout=True, sharex=True, sharey=True)
    for k, (axis, name) in enumerate(zip(axes.flat, files[-6:])):
        poly, alpha, speed = read(os.path.join(run, name))
        a = alpha[:, None]
        # (the lightest tenth of the maps is white)
        v = 0.12 + 0.88 * norm(speed)
        colour = a * oil(v)[:, :3] + (1.0 - a) * water(v)[:, :3]
        axis.set_facecolor("0.35")
        axis.add_collection(PolyCollection(poly, facecolors=np.clip(colour, 0.0, 1.0), edgecolors="face", linewidths=0.2))
        axis.autoscale_view()
        axis.set_aspect("equal")
        axis.set_title(f"t = {0.1 * (k + 1):.1f} s")
        mixed = np.count_nonzero((alpha > 0.05) & (alpha < 0.95)) / alpha.size
        print(f"{name}: {100 * mixed:.1f} % of the cells hold both fluids, largest speed {speed.max():.2f} m/s")
    for axis in axes[-1]:
        axis.set_xlabel("x (m)")
    for axis in axes[:, 0]:
        axis.set_ylabel("y (m)")
    for cmap, label in ((oil, "speed of the oil (m/s)"), (water, "speed of the water (m/s)")):
        fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=axes, label=label, extend="max", shrink=0.6, pad=0.01)
    fig.savefig(os.path.join(out, "vof_oil_water.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
