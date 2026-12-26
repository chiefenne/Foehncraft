"""Melting and solidification, stage M2: macrosegregation.

segregation_ingot.png: lead with 48 % tin that freezes from the left: the tin
at three times with the edge of the mush, and against the tin measured by
Hebditch & Hunt (1974) at four heights.
segregation_feeding.png: melt that feeds a freezing mush against the exact
solution.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.segregation OUT_DIR INGOT_RUN FEEDING_RUN

with the output directories of

    F="target/release/foehn flow examples/cases/flow"
    $F/segregation_lead_tin.toml --out output/ingot
    $F/segregation_feeding.toml --out output/feeding
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.check.segregation import MEASURED, PLACES, cells, exact, ingot_lines
from tools.plot.melting import case, frame

TIMES = (100, 300, 1300)  # s


def ingot(out, run):
    dt = case(run)["time"]["time_step"]
    fig = plt.figure(figsize=(15.0, 8.6), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.0, 0.95))
    axes = top.subplots(1, 3, sharey=True)
    for ax, t in zip(axes, TIMES):
        quads, _, d = frame(run, round(t / dt))
        mm = [np.asarray(q) * 1e3 for q in quads]
        pc = PolyCollection(mm, array=100 * np.array(d["solute"]), cmap="RdYlBu_r", edgecolors="face", linewidths=0.2)
        pc.set_clim(36, 60)
        ax.add_collection(pc)
        centre = np.array([q.mean(axis=0) for q in mm])
        f = np.array(d["liquid_fraction"])
        if f.max() > 0.98 and f.min() < 0.98:
            ax.tricontour(centre[:, 0], centre[:, 1], f, levels=[0.98], colors="black", linewidths=1.6)
        if f.min() < 0.01 < f.max():
            ax.tricontour(centre[:, 0], centre[:, 1], f, levels=[0.01], colors="black", linewidths=1.2, linestyles="--")
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 60)
        ax.set_aspect("equal")
        ax.set_xlabel("distance to the cold wall (mm)")
        ax.set_title(f"{t} s" + (": frozen" if t == TIMES[-1] else ""), loc="left")
    axes[0].set_ylabel("height (mm)")
    top.colorbar(pc, ax=axes, label="tin (% by mass)", shrink=0.8)
    axes = bottom.subplots(1, 4, sharey=True)
    at = np.linspace(0.001, 0.099, 99)
    lines = ingot_lines(run, at)
    for ax, (h, measured) in zip(axes, MEASURED.items()):
        ax.axhline(0, color="grey", lw=0.8)
        ax.plot(at * 1e3, lines[h], color="tab:blue", lw=2, label="computed")
        ax.plot(np.array(PLACES) * 1e3, measured, "o", color="tab:red", ms=7, label="measured")
        ax.set_title(f"{h} mm above the bottom", loc="left")
        ax.set_xlabel("distance to the cold wall (mm)")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("tin more or less than in the alloy (%)")
    axes[0].legend()
    fig.savefig(os.path.join(out, "segregation_ingot.png"), dpi=100)
    plt.close(fig)


def feeding(out, run):
    centre, c = cells(run, "solute")
    _, f = cells(run, "liquid_fraction")
    x = centre[:, 0]
    order = np.argsort(x)
    line = np.linspace(0, 0.08, 400)
    ef, ec = exact(line)
    fig, (left, right) = plt.subplots(1, 2, figsize=(14.0, 4.6), constrained_layout=True)
    keep = order[x[order] < 0.08][::4]
    left.plot(line * 1e3, ef, color="black", lw=1.4, label="exact")
    left.plot(x[keep] * 1e3, f[keep], "o", ms=4, color="tab:red", label="cells")
    left.plot(line * 1e3, np.maximum(1, 1 - 1000 * (line - 0.05) / 15.3) ** (-1 / 0.83), color="grey", ls="--",
              label="without flow (Scheil)")
    left.set_ylabel("liquid fraction")
    right.plot(line * 1e3, 4.5 * ec, color="black", lw=1.4, label="exact")
    right.plot(x[keep] * 1e3, 100 * c[keep], "o", ms=4, color="tab:red", label="cells")
    right.set_ylabel("copper in the metal (% by mass)")
    for ax in (left, right):
        ax.set_xlabel("x (mm)")
        ax.grid(alpha=0.3)
        ax.legend()
    fig.savefig(os.path.join(out, "segregation_feeding.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, first, second = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    ingot(out, first)
    feeding(out, second)


if __name__ == "__main__":
    main()
