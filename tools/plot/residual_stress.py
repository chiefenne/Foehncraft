"""The residual stress of a cast stress lattice (melting stage R1).

residual_stress_lattice.png: the part while it cools, above the temperature,
below the stress along the bars.
residual_stress_history.png: the mean stress along the bars at half their
length and the solid share over time, and at the end after cooling to the
temperature of the room.

    pip install matplotlib numpy
    foehn flow examples/cases/flow/stress_lattice_cooling.toml --out output/stress_lattice_cooling
    foehn call structure.run --input examples/cases/tools/structure_stress_lattice.json
    python3 -m tools.plot.residual_stress OUT_DIR output/stress_lattice
"""
import csv
import glob
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.structure_solid import boundary, need, read_vtk

SOLIDUS = 823.15 - 273.15


def states(run):
    paths = sorted(glob.glob(os.path.join(run, "solidification_*.vtk")))
    if not paths:
        sys.exit(f"no solidification_<step>.vtk in {run}")
    return [(int(re.search(r"_(\d+)\.vtk", p)[1]), p) for p in paths]


def table(run):
    with open(os.path.join(run, "solidification.csv"), encoding="utf-8") as f:
        return {int(r["step"]): {k: float(v) for k, v in r.items()} for r in csv.DictReader(f)}


def pick(kept, rows, times):
    """The kept states nearest to the times, and the last one."""
    out = [min(kept, key=lambda s: abs(rows[s[0]]["time"] - t)) for t in times]
    return [*out, kept[-1]]


def lattice(out, run, times=(200.0, 1000.0, 3600.0)):
    rows = table(run)
    chosen = pick(states(run), rows, times)
    fig, axes = plt.subplots(2, len(chosen), figsize=(12.0, 9.6), constrained_layout=True, sharex=True, sharey=True)
    limit = 0.0
    drawn = []
    for step, path in chosen:
        pts, cells, types, vec, sca = read_vtk(path)
        need({**vec, **sca}, ["temperature", "stress_yy"], path)
        top = pts[:, 2].max()
        faces = [f for f in boundary(cells, types) if np.all(pts[f, 2] > top - 1e-9)]
        shape = [pts[f][:, :2] * 1e3 for f in faces]
        heat = np.array([sca["temperature"][f].mean() for f in faces]) - 273.15
        pull = np.array([sca["stress_yy"][f].mean() for f in faces]) / 1e6
        limit = max(limit, np.abs(pull).max())
        drawn.append((step, shape, heat, pull))
    for column, (step, shape, heat, pull) in zip(axes.T, drawn):
        warm = PolyCollection(shape, array=heat, cmap="inferno", edgecolors="face", linewidths=0.2)
        warm.set_clim(20.0, 700.0)
        cold = PolyCollection(shape, array=pull, cmap="RdBu_r", edgecolors="0.6", linewidths=0.2)
        cold.set_clim(-limit, limit)
        for ax, pc in zip(column, (warm, cold)):
            ax.add_collection(pc)
            ax.set_aspect("equal")
            ax.set_xlim(-2, 62)
            ax.set_ylim(-2, 102)
        last = step == drawn[-1][0]
        column[0].set_title("cold" if last else f"{rows[step]['time']:.0f} s", fontsize=12)
        column[1].set_xlabel("x (mm)")
    for ax in axes[:, 0]:
        ax.set_ylabel("y (mm)")
    fig.colorbar(warm, ax=axes[0, :], label="temperature (°C)", shrink=0.8, pad=0.02)
    fig.colorbar(cold, ax=axes[1, :], label="stress along the bars (MPa), red pulls", shrink=0.8, pad=0.02)
    fig.savefig(os.path.join(out, "residual_stress_lattice.png"), dpi=100)
    plt.close(fig)


def history(out, run):
    rows = table(run)
    t, middle, outer = [], [], []
    for step, path in states(run):
        pts, _, _, _, sca = read_vtk(path)
        cut = pts[:, 1] < 1e-9
        s = sca["stress_yy"] / 1e6
        t.append(rows[step]["time"] / 60)
        middle.append(s[cut & (pts[:, 0] < 0.0151)].mean())
        outer.append(s[cut & (pts[:, 0] > 0.0499)].mean())
    fig, ax = plt.subplots(figsize=(9.0, 4.8), constrained_layout=True)
    # the cooling to the temperature of the room has no time: drawn beside
    end = t[-1]
    x = np.array(t)
    late = np.flatnonzero(x >= end - 1e-9)
    x[late] = end + 6.0 * np.arange(len(late)) / max(len(late) - 1, 1)
    ax.axvspan(end, end + 6, color="tab:blue", alpha=0.08, lw=0)
    ax.text(end + 3, 0.02, "to 20 °C", transform=ax.get_xaxis_transform(), ha="center", fontsize=9)
    ax.plot(x, middle, "o-", ms=3, color="tab:red", label="thick bar")
    ax.plot(x, outer, "o-", ms=3, color="tab:blue", label="thin bar")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xlim(0, end + 6)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("mean stress along the bar (MPa)")
    ax.legend(loc="upper left")
    ax.grid(alpha=0.3)
    side = ax.twinx()
    step = [r["time"] / 60 for r in rows.values()]
    side.plot(step, [100 * r["solid_fraction"] for r in rows.values()], color="0.6", lw=1.2, ls="--")
    side.set_ylim(0, 105)
    side.set_ylabel("solid share of the part (%), dashed", color="0.4")
    fig.savefig(os.path.join(out, "residual_stress_history.png"), dpi=110)
    plt.close(fig)


def main():
    if len(sys.argv) != 3 or "-h" in sys.argv:
        sys.exit(__doc__)
    lattice(*sys.argv[1:])
    history(*sys.argv[1:])


if __name__ == "__main__":
    main()
