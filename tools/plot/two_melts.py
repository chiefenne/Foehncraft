"""Melting and solidification, stage P8: two melts in one mould.

two_melts.png: a core melt pushed into a slit full of skin melt, for three
ratios of the viscosities, and the exact profile of two melts in layers.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.two_melts OUT.png WORK

WORK is target/two-melts-check of `python3 tools/check/two_melts.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.two_melts import (
    CORE,
    END,
    HALF,
    MESHES,
    SPEED,
    boundary,
    exact,
    profile,
)

TITLES = {
    "thin": "Core ten times thinner than the skin",
    "same": "Both melts alike (dashed: exact boundary)",
    "thick": "Core ten times thicker than the skin",
}


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    fig = plt.figure(figsize=(14.0, 7.6), constrained_layout=True)
    left, right = fig.subfigures(1, 2, width_ratios=(1.7, 1.0))
    axes = left.subplots(3, 1, sharex=True)
    for ax, (name, title) in zip(axes, TITLES.items()):
        y, _, a, x = boundary(work / name)
        both = 1e3 * np.append(-y[::-1], y)
        whole = np.concatenate([a[:, ::-1], a], axis=1)
        ax.contourf(1e3 * x, both, whole.T, levels=[-0.1, 0.5, 1.1], colors=["#2f6f8f", "#f2b134"])
        if name == "same":
            line = np.linspace(-HALF, HALF, 101)
            ax.plot(1e3 * SPEED * END * (1 - (line / HALF) ** 2), 1e3 * line, "--", color="black", lw=1.5)
        ax.set_aspect("equal")
        ax.set_ylabel("mm")
        ax.set_title(title, loc="left")
    axes[-1].set_xlabel("distance to the gate (mm)")
    ax = right.subplots()
    line = np.linspace(0, HALF, 200)
    ax.axhspan(0, 1e3 * CORE, color="#f2b134", alpha=0.35)
    ax.axhspan(1e3 * CORE, 1e3 * HALF, color="#2f6f8f", alpha=0.25)
    ax.plot(1e3 * exact(line), 1e3 * line, color="black", label="exact")
    y, u = profile(work / f"layers_{MESHES[1]}")
    ax.plot(1e3 * u, 1e3 * y, "o", color="#c8371b", label=f"computed, {MESHES[1]} cells")
    ax.set_xlabel("speed (mm/s)")
    ax.set_ylabel("distance to the middle (mm)")
    ax.set_title("Core and skin, each with its own law", loc="left")
    ax.set_ylim(0, 1e3 * HALF)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
