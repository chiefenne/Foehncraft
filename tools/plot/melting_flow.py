"""Melting with flow, stage C2 (the octadecane case).

melting_octadecane.png: octadecane that melts beside a warm wall, the
temperature and the speed of the melt at four times.
melting_octadecane_curve.png: the liquid fraction over time against the fit
of the measurement of Vogel & Bauer (2018).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.melting_flow OUT_DIR RUN [LABEL=OTHER_RUN ...]

with the output directory of

    target/release/foehn flow examples/cases/flow/octadecane_melting.toml --out output/octadecane

(the further runs, other meshes or drags, are lines of the second picture).
"""
import glob
import math
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.melting import case, table
from tools.plot.turbulence_fields import read

# all liquid after (s), wall 10 K above the melting point; the scaled fit of
# the paper and its largest error of one value
END, FIT, ERROR = 11880.0, (1.04, 1.57), 0.054


def measured(t):
    return FIT[0] * np.array([math.erf(FIT[1] * x / END) for x in t])


def fields(out, run):
    dt = case(run)["time"]["time_step"]
    steps = sorted(int(re.search(r"(\d+)\.vtkhdf", p)[1]) for p in glob.glob(os.path.join(run, "fields_*.vtkhdf")))
    want = [1000, 3000, 5000, 8000]
    pick = [min(steps, key=lambda s: abs(s * dt - w)) for w in want]
    fig, axes = plt.subplots(2, len(pick), figsize=(9.6, 14.4), constrained_layout=True, sharex=True, sharey=True)
    for column, step in zip(axes.T, pick):
        quads, _, d = read(os.path.join(run, f"fields_{step:06d}.vtkhdf"))
        mm = [np.asarray(q) * 1e3 for q in quads]
        solid = np.array(d["liquid_fraction"]) < 0.5
        speed = np.linalg.norm(np.array(d["velocity"]), axis=1) * 1e3
        for ax, values, colours, limits, name in (
            (column[0], np.array(d["temperature"]) - 273.15, "inferno", (27.0, 38.0), "temperature (°C)"),
            (column[1], np.ma.masked_array(speed, solid), "turbo", (0.0, 6.0), "speed of the melt (mm/s), solid grey"),
        ):
            ax.set_facecolor("#c9ced6")
            pc = PolyCollection(mm, array=values, cmap=colours, edgecolors="face", linewidths=0.2)
            pc.set_clim(*limits)
            pc.cmap.set_bad((0, 0, 0, 0))
            ax.add_collection(pc)
            ax.set_aspect("equal")
            ax.set_xlim(0, 25)
            ax.set_ylim(0, 100)
            if step == pick[-1]:
                fig.colorbar(pc, ax=axes[0 if ax is column[0] else 1, :], label=name, shrink=0.8, pad=0.02)
        column[0].set_title(f"{step * dt / 60:.0f} min", fontsize=12)
        column[1].set_xlabel("x (mm)")
    for ax in axes[:, 0]:
        ax.set_ylabel("y (mm)")
    fig.savefig(os.path.join(out, "melting_octadecane.png"), dpi=100)
    plt.close(fig)


def curve(out, runs):
    fig, ax = plt.subplots(figsize=(8.4, 5.0), constrained_layout=True)
    t = np.linspace(0, END, 200)
    m = np.minimum(measured(t), 1.0)
    ax.plot(t / 3600, m, color="black", lw=1.6, label="measured, fit of Vogel & Bauer (2018)")
    ax.fill_between(t / 3600, m - ERROR, np.minimum(m + ERROR, 1.0), color="black", alpha=0.12, label="its largest error")
    for name, run in runs:
        r = table(os.path.join(run, "melting.csv"))
        ax.plot(r["time"] / 3600, r["fluid_liquid_fraction"], lw=1.6, label=name)
    ax.set_xlabel("time (h)")
    ax.set_ylabel("liquid fraction")
    ax.set_xlim(0, 3.4)
    ax.set_ylim(0, 1.02)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right")
    fig.savefig(os.path.join(out, "melting_octadecane_curve.png"), dpi=110)
    plt.close(fig)


def main():
    if len(sys.argv) < 3 or "-h" in sys.argv:
        sys.exit(__doc__)
    out, run = sys.argv[1:3]
    fields(out, run)
    curve(out, [("run", run)] + [a.split("=", 1) for a in sys.argv[3:]])


if __name__ == "__main__":
    main()
