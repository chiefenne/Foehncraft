"""Freezing that lifts the surface (melting stage C3).

melting_ice_cup.png: water that freezes in an open mould, ice, water and air
at four times, and the temperature at the same times.
melting_column.png: the column that freezes from below, the height of the
ice and of the surface over time and the temperature at the end, against the
exact solution.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.melting_surface OUT_DIR ICE_CUP COLUMN

with the output directories of ice_cup.toml and freezing_column.toml.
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
from matplotlib.patches import Patch

from tools.plot.melting import case, table
from tools.plot.turbulence_fields import read

WATER, ICE, AIR = np.array([0.10, 0.38, 0.82]), np.array([0.62, 0.90, 0.97]), np.array([1.0, 0.97, 0.90])


def cup(out, run, times=(20.0, 80.0, 150.0, 1e9)):
    dt = case(run)["time"]["time_step"]
    steps = sorted(int(re.search(r"(\d+)\.vtkhdf", p)[1]) for p in glob.glob(os.path.join(run, "fields_*.vtkhdf")))
    fig, axes = plt.subplots(2, len(times), figsize=(12.0, 8.0), constrained_layout=True, sharex=True, sharey=True)
    for column, t in zip(axes.T, times):
        step = min(steps, key=lambda s: abs(s * dt - t))
        quads, _, d = read(os.path.join(run, f"fields_{step:06d}.vtkhdf"))
        mm = [np.asarray(q) * 1e3 for q in quads]
        filled = np.clip(np.array(d["volume_fraction"]), 0.0, 1.0)
        ice = np.minimum(1.0 - np.array(d["liquid_fraction"]), filled)
        colour = ice[:, None] * ICE + (filled - ice)[:, None] * WATER + (1.0 - filled)[:, None] * AIR
        column[0].add_collection(PolyCollection(mm, facecolors=np.clip(colour, 0, 1), edgecolors="face", linewidths=0.2))
        pc = PolyCollection(mm, array=np.array(d["temperature"]) - 273.15, cmap="turbo", edgecolors="face", linewidths=0.2)
        pc.set_clim(-20.0, 2.0)
        column[1].add_collection(pc)
        for ax in column:
            ax.axhline(10.0, color="black", lw=0.8, ls=":")
            ax.set_aspect("equal")
            ax.set_xlim(0, 12)
            ax.set_ylim(0, 16)
        column[0].set_title(f"{step * dt:.0f} s", fontsize=12)
        column[1].set_xlabel("from the middle (mm)")
    for ax in axes[:, 0]:
        ax.set_ylabel("height (mm)")
    axes[0, -1].legend(
        handles=[Patch(color=ICE, label="ice"), Patch(color=WATER, label="water"), Patch(facecolor=AIR, edgecolor="grey", label="air")],
        loc="upper left",
        fontsize=9,
    )
    fig.colorbar(pc, ax=axes[1, :], label="temperature (°C)", shrink=0.9, pad=0.02)
    fig.savefig(os.path.join(out, "melting_ice_cup.png"), dpi=100)
    plt.close(fig)


def column(out, run):
    c = case(run)
    k = c["constants"]
    lam, a_s, a_l, r = k["lam"], 2.2 / (917 * 2100), 0.6 / (1000 * 4200), k["r"]
    area = c["mesh"]["generate"]["upper"][0] * c["mesh"]["generate"]["upper"][2]
    m, v = table(os.path.join(run, "melting.csv")), table(os.path.join(run, "vof.csv"))
    t = np.array(m["time"])
    front = 2 * lam * np.sqrt(a_s * t)
    start = 2 * lam * math.sqrt(a_s * c["time"]["start_time"])
    fig, (ax, by) = plt.subplots(1, 2, figsize=(11.0, 4.6), constrained_layout=True)
    ax.plot(t / 60, np.array(m["fluid_solid_volume"]) / area * 1e3, color="tab:cyan", lw=5, alpha=0.6, label="height of the ice")
    ax.plot(t / 60, front * 1e3, "k--", lw=1.2, label="exact")
    rise = ax.twinx()
    rise.plot(np.array(v["time"]) / 60, np.array(v["volume"]) / area * 1e3 - 80, color="tab:blue", lw=5, alpha=0.6)
    rise.plot(t / 60, (1 - r) * (front - start) * 1e3, "k--", lw=1.2)
    rise.set_ylabel("rise of the water surface (mm)", color="tab:blue")
    rise.set_ylim(0, 1.2)
    ax.set_ylim(0, 12)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("height of the ice (mm)", color="tab:cyan")
    ax.legend(loc="upper left")
    ax.grid(alpha=0.3)
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    y = np.array([np.asarray(q)[:, 1].mean() for q in quads])
    o = np.argsort(y)
    y, temperature = y[o], np.array(d["temperature"])[o]
    s, end = front[-1], t[-1]
    q = math.sqrt(a_s / a_l)
    exact = [
        k["Tw"] + (k["Tm"] - k["Tw"]) * math.erf(x / (2 * math.sqrt(a_s * end))) / math.erf(lam)
        if x < s
        else k["T0"]
        - (k["T0"] - k["Tm"]) * math.erfc(x / (2 * math.sqrt(a_l * end)) - lam * (1 - r) * q) / math.erfc(lam * r * q)
        for x in y
    ]
    by.axvspan(0, s * 1e3, color="tab:cyan", alpha=0.18, lw=0)
    by.plot(y * 1e3, temperature - 273.15, "o", ms=3.5, color="tab:red", label="run")
    by.plot(y * 1e3, np.array(exact) - 273.15, "k-", lw=1, label="exact")
    by.text(s * 5e2, 3, "ice", ha="center")
    by.text(45, 1, "water", ha="center")
    by.axvline(80 + (1 - r) * (s - start) * 1e3, color="tab:blue", lw=1, ls=":")
    by.text(90, 1, "air", ha="center")
    by.set_xlim(0, 100)
    by.set_xlabel("height (mm)")
    by.set_ylabel("temperature (°C)")
    by.legend(loc="lower right")
    by.grid(alpha=0.3)
    fig.savefig(os.path.join(out, "melting_column.png"), dpi=110)
    plt.close(fig)


def main():
    if len(sys.argv) != 4 or "-h" in sys.argv:
        sys.exit(__doc__)
    out, mould, freezing = sys.argv[1:]
    cup(out, mould)
    column(out, freezing)


if __name__ == "__main__":
    main()
