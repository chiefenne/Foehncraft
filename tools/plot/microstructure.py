"""Melting and solidification, stage M3: the structure of a casting.

casting_microstructure.png: the dendrite arms and the grains along a column of
aluminium with 4.5 % copper that freezes from one end, against the measured
law of the arms, and the hot tear index over the copper content.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.microstructure OUT.png WORK

WORK is target/microstructure-check of `python3 tools/check/microstructure.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.microstructure import COPPER, cells, column, exact_index


def strip(ax, x, values, name, colours, label):
    """The column as a coloured strip."""
    edge = np.append(x - 0.5 * (x[1] - x[0]), x[-1] + 0.5 * (x[1] - x[0])) * 1e3
    pc = ax.pcolormesh(edge, [0, 1], values[None, :], cmap=colours)
    ax.set_yticks([])
    ax.set_title(name, loc="left")
    plt.colorbar(pc, ax=ax, label=label, pad=0.01)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    x, speed, arms, law, grains, index = column(work / "column")
    fig = plt.figure(figsize=(14.0, 8.6), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(0.8, 1.0))
    axes = top.subplots(3, 1, sharex=True)
    strip(axes[0], x, arms, "Spacing of the secondary dendrite arms", "viridis", "µm")
    strip(axes[1], x, grains, "Grain size", "plasma", "µm")
    strip(axes[2], x, index, "Hot tear index", "inferno", "")
    axes[2].set_xlabel("distance to the chill (mm)")
    left, right = bottom.subplots(1, 2)
    on = (x > 0.004) & (x < 0.09)
    left.plot(x[on] * 1e3, arms[on], color="tab:blue", lw=2, label="computed")
    left.plot(x[on] * 1e3, law[on], color="tab:red", lw=2, ls="--",
              label="measured law at the front speed of the run")
    left.set_xlabel("distance to the chill (mm)")
    left.set_ylabel("arm spacing (µm)")
    left.set_ylim(bottom=0)
    line = np.linspace(0.05, 4.8, 400)
    right.plot(line, [exact_index(c) for c in line], color="black", lw=1.4, label="closed form")
    found = [cells(work / f"tear_{c}", "hot_tear_index")[1][0] for c in COPPER]
    right.plot(COPPER, found, "o", color="tab:orange", ms=7, label="runs")
    right.set_xlabel("copper (% by mass)")
    right.set_ylabel("hot tear index")
    right.set_ylim(bottom=0)
    for ax in (left, right):
        ax.grid(alpha=0.3)
        ax.legend()
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
