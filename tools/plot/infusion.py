"""Melting and solidification, stage P8: resin infusion.

infusion.png: resin that spreads in a plate of dry fibres with a gap along
one edge and an insert, and two fronts against the exact ones.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.infusion OUT.png WORK

WORK is target/infusion-check of `python3 tools/check/infusion.py`.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import numpy as np

from tools.check.infusion import radial_front, radius_of, rows, strip_front, strip_of

STEP = 0.05  # s, of the plate


def cells(path):
    """Centres (mm) and the share of resin of the cells of one file."""
    with h5py.File(path) as f:
        g = f["VTKHDF"]["internal"]
        a, p, n, o = (g[k][:] for k in ("CellData/volume_fraction", "Points", "Connectivity", "Offsets"))
    c = np.add.reduceat(p[n], o[:-1], axis=0) / np.diff(o)[:, None]
    return 1e3 * c[:, 0], 1e3 * c[:, 1], a


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, work = sys.argv[1], Path(sys.argv[2])
    files = [p for p in sorted((work / "plate").glob("fields_0*.vtkhdf")) if int(p.stem[-6:]) > 0]
    fig = plt.figure(figsize=(14.0, 8.4), constrained_layout=True)
    left, right = fig.subfigures(1, 2, width_ratios=(1.35, 1.0))
    ax = left.subplots()
    # the time at which the resin reaches a cell
    first = None
    for path in files:
        x, y, a = cells(path)
        if first is None:
            first = np.full(len(a), np.nan)
        first[np.isnan(first) & (a > 0.5)] = STEP * int(path.stem[-6:])
    xs, ys = np.arange(1.0, 300.0, 2.0), np.arange(1.0, 200.0, 2.0)
    grid = np.full((len(ys), len(xs)), np.nan)
    i = np.clip(((x - 1.0) / 2.0).round().astype(int), 0, len(xs) - 1)
    j = np.clip(((y - 1.0) / 2.0).round().astype(int), 0, len(ys) - 1)
    grid[j, i] = first
    shown = ax.pcolormesh(np.arange(0, 301, 2), np.arange(0, 201, 2), grid, cmap="viridis_r")
    ax.set_facecolor("#e9e4da")
    ax.add_patch(plt.Circle((130, 90), 35, color="0.35"))
    ax.text(130, 90, "insert", color="white", ha="center", va="center")
    ax.axhline(196, color="black", lw=0.8, ls="--")
    ax.text(150, 203, "gap of 4 mm above the dashed line", ha="center", va="bottom", clip_on=False)
    ax.set_aspect("equal")
    ax.set_xlabel("mm")
    ax.set_ylabel("mm")
    ax.set_title("When the resin arrives in a plate of dry fibres", loc="left", pad=20)
    left.colorbar(shown, ax=ax, label="time (s)", shrink=0.7, orientation="horizontal")
    panels = right.subplots(2, 1)
    for ax, folder, front, exact, title, label in (
        (panels[0], "strip_150", strip_of, strip_front, "Strip", "front (mm)"),
        (panels[1], "radial", radius_of, radial_front, "Round gate", "radius of the front (mm)"),
    ):
        r = rows(work / folder)
        t = np.linspace(0, r[-1]["time"], 60)
        ax.plot(t, [1e3 * exact(v) for v in t], color="black", lw=1.4, label="exact")
        some = r[:: max(1, len(r) // 15)]
        ax.plot([v["time"] for v in some], [1e3 * front(v) for v in some], "o", color="#e0701a", label="computed")
        ax.set_xlabel("time (s)")
        ax.set_ylabel(label)
        ax.set_title(title, loc="left")
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right")
    fig.savefig(out, dpi=100)


if __name__ == "__main__":
    main()
