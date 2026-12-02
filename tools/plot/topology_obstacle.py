"""Topology search around a fixed obstacle (step 30, T1a): the solid fraction
and the speed with streamlines of the final design.

    python3 -m tools.plot.topology_obstacle OUT_PNG RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/immersed_topology_bend_obstacle.toml --out RUN
"""
import os
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import UNIFORM
from tools.plot.immersed_topology import need
from tools.plot.turbulence_fields import read


def main(argv):
    if len(argv) != 2:
        sys.exit(__doc__)
    out, run = argv
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    solid = need(d, "solid_fraction", run)
    c = quads.mean(axis=1)
    xs, ys = np.unique(np.round(c[:, 0], 9)), np.unique(np.round(c[:, 1], 9))
    ix = np.searchsorted(xs, np.round(c[:, 0], 9))
    iy = np.searchsorted(ys, np.round(c[:, 1], 9))

    def grid(a):
        g = np.zeros((len(ys), len(xs)))
        g[iy, ix] = a
        return g

    u, v, sp = grid(d["velocity_x"]), grid(d["velocity_y"]), grid(d["speed"])
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.2), dpi=150)
    pc = PolyCollection(quads, array=solid, cmap=UNIFORM, edgecolors="face", linewidths=0)
    pc.set_clim(0, 1)
    axs[0].add_collection(pc)
    axs[0].set_title("Design: solid fraction (obstacle fixed)", fontsize=10)
    fig.colorbar(pc, ax=axs[0], fraction=0.046, pad=0.03).set_label("solid fraction")
    pc2 = PolyCollection(quads, array=np.where(solid > 0.5, np.nan, d["speed"]),
                         cmap=UNIFORM, edgecolors="face", linewidths=0)
    axs[1].add_collection(pc2)
    axs[1].streamplot(xs, ys, np.where(grid(solid) > 0.5, 0, u), np.where(grid(solid) > 0.5, 0, v),
                      color="k", density=1.6, linewidth=0.6, arrowsize=0.7)
    axs[1].set_title("Speed (m/s) and streamlines", fontsize=10)
    fig.colorbar(pc2, ax=axs[1], fraction=0.046, pad=0.03).set_label("speed (m/s)")
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        bodies = tomllib.load(f)["immersed"].get("body", [])
    for ax in axs:
        for b in bodies:
            ax.add_patch(plt.Circle(b["centre"][:2], b["radius"], fill=False, ec="white", lw=1.6, ls="--"))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
    fig.suptitle("Pipe bend with a solid obstacle in the way (Stokes flow, 60 × 60 cells)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1:])
