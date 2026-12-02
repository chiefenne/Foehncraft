"""Topology search with the Helmholtz filter and projection (step 30, T1a).

topology_filters.png: the same pipe bend (Borrvall & Petersson 2003, Stokes
flow) designed with the plain density field and with the three-field scheme
(Helmholtz filter, Heaviside projection, four continuation stages): the solid
fraction of both with the extracted surface, and the objective and the grey
level of both over the design updates (the stages of the second one shaded).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.topology_filters OUT_PNG RUN_BEND RUN_HELMHOLTZ

with the output directories of

    target/release/foehn flow examples/cases/flow/immersed_topology_bend.toml --out RUN_BEND
    target/release/foehn flow examples/cases/flow/immersed_topology_bend_helmholtz.toml --out RUN_HELMHOLTZ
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

STAGE_SHADES = ["#eef3fa", "#dfe8f5", "#cfdcf0", "#bfd0eb"]


def main(argv):
    if len(argv) != 3:
        sys.exit(__doc__)
    out, run_a, run_b = argv
    fig = plt.figure(figsize=(15, 4.8), dpi=150)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15], wspace=0.35)
    hists = []
    for k, (run, title) in enumerate([
        (run_a, "Density field only"),
        (run_b, "Helmholtz filter + projection + continuation"),
    ]):
        quads, _, data = read(os.path.join(run, "fields.vtkhdf"))
        solid = need(data, "solid_fraction", run)
        segs, ntri = stl_section(os.path.join(run, "topology.stl"))
        h = history(os.path.join(run, "topology.csv"))
        hists.append(h)
        ax = fig.add_subplot(gs[0, k])
        pc = PolyCollection(quads, array=solid, cmap=UNIFORM, edgecolors="face", linewidths=0)
        pc.set_clim(0, 1)
        ax.add_collection(pc)
        ax.add_collection(LineCollection(segs, colors="k", linewidths=1.1))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
        ax.set_title(f"{title}\n{len(h)} updates, {ntri} triangles, grey {h[-1, 5]:.2f}", fontsize=9)
        cb = fig.colorbar(pc, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(r"solid fraction $1-\bar\gamma$")
    ax = fig.add_subplot(gs[0, 2])
    hb = hists[1]
    if hb.shape[1] > 6:
        stage = hb[:, 6].astype(int)
        for s in sorted(set(stage)):
            idx = np.where(stage == s)[0]
            ax.axvspan(hb[idx[0], 0] - 0.5, hb[idx[-1], 0] + 0.5,
                       color=STAGE_SHADES[(s - 1) % 4], zorder=0)
            ax.text(hb[idx[0], 0], 1.0, f" stage {s}", transform=ax.get_xaxis_transform(),
                    va="top", fontsize=7, color="#555")
    for h, c, lab in [(hists[0], "#1f5fa8", "density field"), (hists[1], "#d9541e", "Helmholtz + projection")]:
        ax.semilogy(h[:, 0], h[:, 2], "o-", ms=2.5, color=c, label=f"Φ, {lab}")
    ax.set_xlabel("design update")
    ax.set_ylabel("objective Φ (W)")
    ax.grid(alpha=0.3, which="both")
    ax2 = ax.twinx()
    for h, c in [(hists[0], "#1f5fa8"), (hists[1], "#d9541e")]:
        ax2.plot(h[:, 0], h[:, 5], "--", color=c, lw=1.2)
    ax2.set_ylabel(r"grey level (dashed)")
    ax2.set_ylim(0, 1)
    ax.legend(loc="center right", fontsize=8)
    ax.set_title("Objective and grey level", fontsize=10)
    fig.suptitle("Pipe bend: density field against the three-field scheme (Stokes flow, 60 × 60 cells)",
                 fontsize=11)
    fig.subplots_adjust(left=0.05, right=0.95, bottom=0.13, top=0.84)
    fig.savefig(out, facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1:])
