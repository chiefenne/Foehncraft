"""Draws the temperature from the bottom to the top of the pipe on the two
meshes of the quick start (docs/quickstart.md) and prints how they differ.

    pip install numpy matplotlib
    python3 compare.py run_coarse run_fine [profiles.png]
"""
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    """The columns of a Foehncraft CSV file by name (lines with # are its header)."""
    with open(path) as f:
        rows = list(csv.reader(line for line in f if not line.startswith("#")))
    values = np.array(rows[1:], dtype=float)
    return {name: values[:, i] for i, name in enumerate(rows[0])}


def cells(data):
    """Height (m) and temperature (K) of the cells along the line: the file
    holds the value of the cell at every point, so one cell gives a run of
    equal values; the middle of the run stands for the cell."""
    z, t = data["z"], data["temperature"]
    starts = np.flatnonzero(np.r_[True, np.diff(t) != 0])
    ends = np.r_[starts[1:], len(t)] - 1
    return (z[starts] + z[ends]) / 2, t[starts]


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    runs = {"coarse": sys.argv[1], "finer": sys.argv[2]}
    picture = sys.argv[3] if len(sys.argv) == 4 else "profiles.png"
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2), sharex=True, sharey=True)
    for ax, (line, title) in zip(axes, (("2d", "2 D behind the branch"), ("6d", "6 D behind the branch"))):
        profiles = {}
        for (mesh, folder), color, style in zip(runs.items(), ("#d95f02", "#1f5fa8"), ("--", "-")):
            z, t = profiles[mesh] = cells(read(f"{folder}/line_{line}.csv"))
            ax.plot(t - 273.15, 1000 * z, style, marker="o", ms=4, color=color, lw=2, label=f"{mesh} mesh")
        z = np.linspace(-0.0225, 0.0225, 91)
        difference = np.interp(z, *profiles["coarse"]) - np.interp(z, *profiles["finer"])
        print(f"{title}: mean difference {np.abs(difference).mean():.1f} K, largest {np.abs(difference).max():.1f} K")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("temperature (°C)")
        ax.grid(color="#dddddd", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("height in the pipe, z (mm)")
    axes[1].legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(picture, dpi=160)
    print("wrote", picture)


if __name__ == "__main__":
    main()
