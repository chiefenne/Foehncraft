"""Topology search with MMA (step 30, T1b, D386).

topology_mma.png: the bend designed with MMA at a fluid fraction of 0.25
(left), the smallest fluid volume for a power limit of 0.6 W, which the
optimality criteria cannot do (middle), and the objective Φ over the design
updates of the optimality criteria, of MMA and of the volume problem (right).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.topology_mma OUT_PNG RUN_OC RUN_MMA RUN_VOLUME

with the output directories of immersed_topology_bend_helmholtz.toml,
immersed_topology_bend_mma.toml and immersed_topology_bend_min_volume.toml.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection

from tools.plot.colormaps import UNIFORM
from tools.plot.immersed_topology import history, need, stl_section
from tools.plot.turbulence_fields import read

LIMIT = 0.6


def design(ax, run, title):
    quads, _, data = read(os.path.join(run, "fields.vtkhdf"))
    solid = need(data, "solid_fraction", run)
    segs, _ = stl_section(os.path.join(run, "topology.stl"))
    pc = PolyCollection(quads, array=solid, cmap=UNIFORM, edgecolors="face", linewidths=0)
    pc.set_clim(0, 1)
    ax.add_collection(pc)
    ax.add_collection(LineCollection(segs, colors="k", linewidths=1.1))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(title, fontsize=9)
    return pc


def main(argv):
    if len(argv) != 4:
        sys.exit(__doc__)
    out, run_oc, run_mma, run_vol = argv
    h = {k: history(os.path.join(r, "topology.csv"))
         for k, r in [("oc", run_oc), ("mma", run_mma), ("vol", run_vol)]}
    fig = plt.figure(figsize=(15, 4.8), dpi=150)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15], wspace=0.35)
    ax = fig.add_subplot(gs[0, 0])
    pc = design(ax, run_mma, f"MMA: least power at a fluid fraction of 0.25\n"
                f"Φ = {h['mma'][-1, 2]:.3f} W, {len(h['mma'])} updates")
    fig.colorbar(pc, ax=ax, fraction=0.046, pad=0.03).set_label(r"solid fraction $1-\bar\gamma$")
    ax = fig.add_subplot(gs[0, 1])
    pc = design(ax, run_vol, f"MMA: least fluid volume at Φ ≤ {LIMIT} W\n"
                f"fluid fraction {h['vol'][-1, 3]:.3f}, Φ = {h['vol'][-1, 2]:.3f} W")
    fig.colorbar(pc, ax=ax, fraction=0.046, pad=0.03).set_label(r"solid fraction $1-\bar\gamma$")
    ax = fig.add_subplot(gs[0, 2])
    for k, c, lab in [("oc", "#1f5fa8", "optimality criteria, power"),
                      ("mma", "#d9541e", "MMA, power"),
                      ("vol", "#2a9d3c", "MMA, fluid volume with Φ ≤ 0.6 W")]:
        ax.semilogy(h[k][:, 0], h[k][:, 2], "-", lw=1.5, color=c, label=lab)
    ax.axhline(LIMIT, color="#2a9d3c", ls=":", lw=1)
    ax.set_xlabel("design update")
    ax.set_ylabel("objective Φ (W)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title("Power over the design updates (continuation stages of 30, 30, 30, 60)", fontsize=9)
    fig.suptitle("Pipe bend with MMA (Stokes flow, 60 × 60 cells)", fontsize=11)
    fig.subplots_adjust(left=0.05, right=0.95, bottom=0.13, top=0.84)
    fig.savefig(out, facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1:])
