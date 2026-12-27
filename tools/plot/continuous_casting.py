"""Melting and solidification, stage M5: continuous casting.

continuous_casting.png: the melt pool of an aluminium sheet ingot at three
casting speeds with the flow in it, and its depth against the measurement.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.continuous_casting OUT.png WORK

WORK is target/continuous-casting-check of
`python3 tools/check/continuous_casting.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.continuous_casting import SOLIDUS, SUMPS, cells, sump

LIQUIDUS = 929.15


def block(folder, field):
    """x and depth (mm) and the values of a field on the block of cells."""
    c, v = cells(folder, field)
    x, y = (np.unique(np.round(c[:, i], 9)) for i in range(2))
    out = np.empty((len(x), len(y)))
    out[np.searchsorted(x, np.round(c[:, 0], 9)), np.searchsorted(y, np.round(c[:, 1], 9))] = v
    return 1e3 * x, 1e3 * y, out


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    fig, axes = plt.subplots(1, 4, figsize=(14.0, 7.6), constrained_layout=True, width_ratios=(1, 1, 1, 0.95))
    levels = np.linspace(300.0, 940.0, 65)
    for ax, speed in zip(axes, SUMPS):
        folder = work / f"ingot_{speed}"
        x, y, t = block(folder, "temperature")
        u, v = (block(folder, f"velocity_{a}")[2] for a in "xy")
        both = np.append(-x[::-1], x)
        whole = np.concatenate([t[::-1], t])
        pc = ax.contourf(both, y, whole.T, levels=levels, cmap="inferno", extend="both")
        ax.contour(both, y, whole.T, levels=[SOLIDUS, LIQUIDUS], colors=["white", "cyan"], linewidths=1.5)
        # the flow of the melt seen from the ingot
        gx, gy = np.meshgrid(x, y, indexing="ij")
        pick = np.zeros_like(gx, dtype=bool)
        pick[2::5, ::6] = True
        pick &= t > LIQUIDUS
        w = v + speed / 60e3
        for sign in (-1, 1):
            ax.quiver(sign * gx[pick], gy[pick], sign * u[pick], w[pick], color="black", width=0.004)
        ax.set_aspect("equal")
        ax.set_ylim(-800, 0)
        ax.set_title(f"{speed} mm/min", loc="left")
        ax.set_xlabel("mm")
    axes[0].set_ylabel("below the metal level (mm)")
    fig.colorbar(pc, ax=axes[:3], label="K", location="bottom", shrink=0.6, pad=0.01, ticks=range(300, 941, 100))
    ax = axes[3]
    speeds = list(SUMPS)
    ax.plot(speeds, list(SUMPS.values()), "s", color="0.35", ms=9, label="measured")
    ax.plot(speeds, [sump(work / f"ingot_{s}") for s in speeds], "o-", color="tab:orange", label="computed")
    ax.set_xlabel("casting speed (mm/min)")
    ax.set_ylabel("depth of the pool (mm)")
    ax.set_ylim(0, None)
    ax.grid(alpha=0.3)
    ax.legend()
    ax.set_title("The last melt on the centre line", loc="left")
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
