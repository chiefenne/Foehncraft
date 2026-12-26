"""Melting and solidification, stage P8: foam moulding.

foam.png: a short shot that fills its mould by its gas, coloured by the size
of its bubbles, a foam that rises in a cup against the cell model, and a
bubble in polystyrene against a film of one.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.foam OUT.png WORK

WORK is target/foam-check of `python3 tools/check/foam.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.foam import (
    FILMED,
    OUTSIDE,
    balance,
    field,
    full_mould,
    heights,
    one_bubble,
    radii,
    radius,
)

STEP = 5e-3  # s, of the mould case
SHOWN = (100, 200, 300, 1600)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    files = {int(p.stem.split("_")[-1]): p for p in (work / "mould").glob("fields_0*.vtkhdf")}
    fig = plt.figure(figsize=(14.0, 8.4), constrained_layout=True)
    top, bottom = fig.subfigures(2, 1, height_ratios=(1.2, 1.0))
    axes = top.subplots(len(SHOWN), 1, sharex=True, sharey=True)
    for ax, n in zip(axes, SHOWN):
        c, a, x, _ = field(files[n])
        order = np.lexsort((np.round(c[:, 0], 5), np.round(c[:, 1], 5)))
        nx = int(np.argmax(np.diff(c[order, 0]) < 0)) + 1
        px, py = (c[order, i].reshape(-1, nx) for i in (0, 1))
        size = np.where(a > 0.5, 1e6 * radius(np.maximum(x, 1e-9)), np.nan)[order].reshape(-1, nx)
        for side in (-1, 1):
            shown = ax.pcolormesh(px[::side], side * py[::side], size[::side], shading="nearest", cmap="viridis", vmin=20, vmax=50)
        ax.set_facecolor("#e8f1f6")
        ax.set_ylim(-1.5, 1.5)
        ax.set_yticks([])
        ax.text(29.7, 0, f"{n * STEP:.1f} s", ha="right", va="center", weight="bold",
                bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
    axes[0].set_title("A short shot fills its mould by its own gas (slit 30 mm long, 3 mm thick)", loc="left")
    axes[-1].set_xlabel("mm")
    top.colorbar(shown, ax=axes, label="radius of the bubbles (µm)")
    left, middle, right = bottom.subplots(1, 3)
    t, r = radii(work / "bubble")
    middle.plot(t, r, color="#e0701a", lw=1.8, label="computed")
    middle.plot(*zip(*FILMED), "^", color="black", ms=6, label="filmed (Han & Yoo 1981)")
    middle.set_xlabel("time (s)")
    middle.set_ylabel("radius (µm)")
    middle.set_title("One bubble in polystyrene, 200 °C", loc="left")
    t, size = heights(work / "rise")
    when, x = one_bubble(t[-1], column=4 / 3)
    left.plot(when, 1 + x, color="black", lw=1.4, label="cell model by itself")
    left.plot(t[::25], size[::25], "o", ms=4, color="#e0701a", label="computed")
    left.axhline(1 + balance(OUTSIDE), color="black", lw=0.9, ls="--", label="balance of the gas")
    left.set_xlabel("time (s)")
    left.set_ylabel("height over height of the melt")
    left.set_title("The same melt rises in an open cup", loc="left")
    pressure = []
    for n, path in sorted(files.items()):
        _, a, _, p = field(path)
        pressure.append((n * STEP, (a * p).sum() / a.sum() / 1e3))
    right.plot(*zip(*pressure), "o-", color="#2a6f8f", label="computed, mean of the melt")
    right.axhline(full_mould() / 1e3, color="black", lw=0.9, ls="--", label="balance of the gas, full mould")
    right.set_xlabel("time (s)")
    right.set_ylabel("absolute pressure (kPa)")
    right.set_title("The gas presses on the mould", loc="left")
    for ax in (left, middle, right):
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right")
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
