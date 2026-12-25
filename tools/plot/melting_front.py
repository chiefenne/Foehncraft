"""The sharp front against the enthalpy method (melting stage C4).

melting_sharp_octadecane.png: octadecane that melts beside a warm wall, above
by the enthalpy method, below with the sharp front.
melting_sharp_error.png: the error of the temperature and of the flow past
the ice over the cell size, by both methods.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.melting_front OUT_DIR OCTADECANE OCTADECANE_SHARP \\
        neumann=RUN,... neumann_sharp=RUN,... channel=RUN,... channel_sharp=RUN,...

with the output directories of octadecane_melting.toml,
freezing_front_neumann.toml and freezing_channel.toml, `_sharp` those with
`--set energy.melting.front=sharp`.
"""
import glob
import json
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter, NullLocator

from tools.plot.melting import case, table
from tools.plot.turbulence_fields import read

SPEED = 3.5  # mm/s, the top of the colours


def fields(out, blunt, sharp, times=(3000.0, 6000.0, 9000.0)):
    dt = case(blunt)["time"]["time_step"]
    steps = set.intersection(*(
        {int(re.search(r"(\d+)\.vtkhdf", p)[1]) for p in glob.glob(os.path.join(run, "fields_*.vtkhdf"))}
        for run in (blunt, sharp)
    ))
    fig, axes = plt.subplots(2, len(times), figsize=(8.4, 13.6), constrained_layout=True, sharex=True, sharey=True)
    for row, run, name in zip(axes, (blunt, sharp), ("enthalpy method", "sharp front")):
        for ax, t in zip(row, times):
            step = min(steps, key=lambda s: abs(s * dt - t))
            quads, _, d = read(os.path.join(run, f"fields_{step:06d}.vtkhdf"))
            mm = [np.asarray(q) * 1e3 for q in quads]
            solid = np.array(d["liquid_fraction"]) < 0.5
            speed = np.linalg.norm(np.array(d["velocity"]), axis=1) * 1e3
            ax.set_facecolor("#c9ced6")
            pc = PolyCollection(mm, array=np.ma.masked_array(speed, solid), cmap="turbo", edgecolors="face", linewidths=0.2)
            pc.set_clim(0.0, SPEED)
            pc.cmap.set_bad((0, 0, 0, 0))
            ax.add_collection(pc)
            ax.set_aspect("equal")
            ax.set_xlim(0, 25)
            ax.set_ylim(0, 100)
            ax.set_title(f"{step * dt / 60:.0f} min", fontsize=11)
        row[0].set_ylabel(f"{name}\ny (mm)")
    for ax in axes[1]:
        ax.set_xlabel("x (mm)")
    fig.colorbar(pc, ax=axes, label="speed of the melt (mm/s), solid grey", shrink=0.6, pad=0.02)
    fig.savefig(os.path.join(out, "melting_sharp_octadecane.png"), dpi=100)
    plt.close(fig)


def temperature_error(run):
    with open(os.path.join(run, "result.json"), encoding="utf-8") as f:
        r = json.load(f)
    return next(s for s in r["solves"][-1]["scalars"] if s["name"] == "temperature")["l2"]


def flow_error(run):
    gap = 0.01 * table(os.path.join(run, "melting.csv"))["fluid_liquid_fraction"][-1]
    p = table(os.path.join(run, "line_profile.csv"))
    mean = np.trapezoid(p["v"], p["x"]) / 0.01
    return abs(mean / (20.0 * gap**3 / (12.0 * 1.8e-3 * 0.01)) - 1.0) * 100.0


def errors(out, runs):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6), constrained_layout=True)
    for ax, name, of, unit in (
        (axes[0], "neumann", temperature_error, "L2 error of the temperature (K)"),
        (axes[1], "channel", flow_error, "error of the flow past the ice (%)"),
    ):
        for key, label, colour in ((name, "enthalpy method", "tab:grey"), (name + "_sharp", "sharp front", "tab:red")):
            pairs = []
            for run in runs.get(key, []):
                g = case(run)["mesh"]["generate"]
                pairs.append((g["upper"][0] / g["cells"][0] * 1e3, of(run)))
            h, e = zip(*sorted(pairs))
            ax.loglog(h, e, "o-", color=colour, label=label)
        sizes = sorted({line.get_xdata()[i] for line in ax.lines for i in range(len(line.get_xdata()))})
        ax.xaxis.set_major_locator(FixedLocator(sizes))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.3g}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(LogLocator(subs=(1.0, 3.0)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel("cell size (mm)")
        ax.set_ylabel(unit)
        ax.grid(alpha=0.3, which="both")
        ax.legend()
    fig.savefig(os.path.join(out, "melting_sharp_error.png"), dpi=110)
    plt.close(fig)


def main():
    if len(sys.argv) < 4 or "-h" in sys.argv:
        sys.exit(__doc__)
    out, blunt, sharp = sys.argv[1:4]
    fields(out, blunt, sharp)
    runs = {k: v.split(",") for k, v in (a.split("=", 1) for a in sys.argv[4:])}
    if runs:
        errors(out, runs)


if __name__ == "__main__":
    main()
