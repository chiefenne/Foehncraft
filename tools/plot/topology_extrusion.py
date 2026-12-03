"""Topology search of an extruded part (step 30, T1c, D392).

topology_extrusion.png: the 3D bend (walls at z = 0 and z = 0.2 m) designed
as an extrusion along z (top row) and freeform (bottom row): the solid
fraction in the layer at the wall and in the middle layer, and the spread of
the solid fraction along z in every column of cells (0 for the extrusion).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.topology_extrusion OUT_PNG RUN_EXTRUDED RUN_FREEFORM

with the output directories of immersed_topology_bend_extruded.toml and
immersed_topology_bend_3d.toml.
"""
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import UNIFORM
from tools.plot.immersed_topology import history


def layers(run):
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8)
        solid = g["CellData/solid_fraction"][:]
    xyz = pts[cells]
    cen = xyz.mean(axis=1)
    zs = np.unique(np.round(cen[:, 2], 9))
    out = []
    for z in zs:
        idx = np.where(np.abs(cen[:, 2] - z) < 1e-9)[0]
        # the same order of columns in every layer
        idx = idx[np.lexsort((np.round(cen[idx, 1], 9), np.round(cen[idx, 0], 9)))]
        quads = []
        for i in idx:
            c = xyz[i]
            q = c[np.abs(c[:, 2] - c[:, 2].min()) < 1e-12][:, :2]
            m = q.mean(axis=0)
            quads.append(q[np.argsort(np.arctan2(q[:, 1] - m[1], q[:, 0] - m[0]))])
        out.append((np.array(quads), solid[idx], cen[idx, :2]))
    return zs, out


def main(argv):
    if len(argv) != 3:
        sys.exit(__doc__)
    out, run_e, run_f = argv
    fig, axs = plt.subplots(2, 3, figsize=(13, 8.4), dpi=150)
    for row, (run, name) in enumerate([(run_e, "extrusion along z"), (run_f, "freeform")]):
        zs, lay = layers(run)
        h = history(os.path.join(run, "topology.csv"))
        for col, k in enumerate([0, len(lay) // 2]):
            quads, solid, _ = lay[k]
            ax = axs[row, col]
            pc = PolyCollection(quads, array=solid, cmap=UNIFORM, edgecolors="face", linewidths=0)
            pc.set_clim(0, 1)
            ax.add_collection(pc)
            ax.set_title(f"{name}: layer z = {zs[k]:.3f} m", fontsize=9)
            fig.colorbar(pc, ax=ax, fraction=0.046, pad=0.03).set_label("solid fraction")
        stack = np.array([l[1] for l in lay])
        spread = stack.max(axis=0) - stack.min(axis=0)
        ax = axs[row, 2]
        pc = PolyCollection(lay[0][0], array=spread, cmap=UNIFORM, edgecolors="face", linewidths=0)
        pc.set_clim(0, 1)
        ax.add_collection(pc)
        ax.set_title(f"{name}: spread along z\nlargest {spread.max():.2f}, Φ = {h[-1, 2]:.3f} W", fontsize=9)
        fig.colorbar(pc, ax=ax, fraction=0.046, pad=0.03).set_label("max − min over the layers")
    for ax in axs.ravel():
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
    fig.suptitle("3D bend between two walls, designed as an extrusion and freeform (Stokes, 30 × 30 × 6 cells)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1:])
