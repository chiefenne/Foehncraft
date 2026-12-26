"""Weld lines and short shots, stage P2 part two (gallery entry of the
pull request).

mould_filling_two_gates.png: two gates fill a closed slit against each
other, the fill time and the meeting angle of the fronts.
mould_filling_short_shot.png: a melt that freezes before the cavity is
full, its temperature at the end and the front against the time for every
SHORT directory given (one per gate pressure).
mould_filling_weld.png: the meeting angle behind a core pin (only with a
PIN directory).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.mould_weld OUT_DIR TWO PIN SHORT [SHORT ...]

with the output directories of

    target/release/foehn flow examples/cases/flow/mould_filling_two_gates.toml --out TWO
    target/release/foehn flow examples/cases/flow/mould_filling_pin.toml \
        --set 'output.derived=["filling"]' --out PIN
    target/release/foehn flow examples/cases/flow/mould_filling_short_shot.toml --out SHORT

PIN may be `-` (no picture of the pin).
"""

import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

from tools.plot.melting import case
from tools.plot.mould_filling import AIR, STEEL, layer, need, table

MELT = "#d9dee4"


def field(ax, cells, values, colours, label, fig, lo=None, hi=None, under=None):
    """The cells coloured by their values on a light ground."""
    if under is not None:
        ax.add_collection(PolyCollection(under, facecolors=MELT, edgecolors="face"))
    pc = PolyCollection(
        cells, array=values, cmap=colours, edgecolors="face", linewidths=0.15
    )
    pc.set_clim(values.min() if lo is None else lo, values.max() if hi is None else hi)
    ax.add_collection(pc)
    ax.set_facecolor(AIR)
    fig.colorbar(pc, ax=ax, label=label, pad=0.01, fraction=0.03)


def two_gates(out, run):
    cells, data, centre = layer(run)
    upper = case(run)["mesh"]["generate"]["upper"]
    t = need(data, "fill_time", run)
    angle = need(data, "weld_angle", run)
    filled = t >= 0.0
    met = filled & (angle < 179.5)
    fig, (a, b) = plt.subplots(2, 1, figsize=(14.0, 4.6), constrained_layout=True)
    field(
        a,
        [c for c, m in zip(cells, filled) if m],
        t[filled],
        "turbo",
        "fill time (s)",
        fig,
    )
    a.tricontour(
        centre[filled, 0],
        centre[filled, 1],
        t[filled],
        levels=16,
        colors="k",
        linewidths=0.6,
        alpha=0.55,
    )
    a.set_title(
        "fill time: each line is the two fronts at one time", loc="left", fontsize=11
    )
    field(
        b,
        [c for c, m in zip(cells, met) if m],
        angle[met],
        "plasma",
        "meeting angle (°)",
        fig,
        lo=0.0,
        hi=180.0,
        under=[c for c, m in zip(cells, filled) if m],
    )
    b.set_title(
        "meeting angle of the two fronts (grey: filled by one front)",
        loc="left",
        fontsize=11,
    )
    for ax in (a, b):
        ax.set_xlim(0.0, upper[0] * 1e3)
        ax.set_ylim(0.0, upper[1] * 1e3)
        ax.set_aspect(2.0)
        ax.set_ylabel("y (mm)")
    b.set_xlabel("x (mm), a gate at each end")
    fig.savefig(os.path.join(out, "mould_filling_two_gates.png"), dpi=58)
    plt.close(fig)


def gate_pressure(run):
    """The pressure of the gate above that of the air (bar)."""
    setup = case(run)
    text = str(setup["boundary"]["xmin"]["pressure"])
    numbers = [float(v) for v in re.findall(r"\d+\.?\d*(?:[eE][+-]?\d+)?", text)]
    return (max(numbers) if len(numbers) > 1 else numbers[0]) / 1e5


def short_shot(out, runs):
    cells, data, _ = layer(runs[0])
    setup = case(runs[0])
    upper = setup["mesh"]["generate"]["upper"]
    melt = need(data, "volume_fraction", runs[0]) >= 0.5
    fig, (a, b) = plt.subplots(
        2, 1, figsize=(14.0, 6.0), constrained_layout=True, height_ratios=[1, 2.4]
    )
    field(
        a,
        [c for c, m in zip(cells, melt) if m],
        need(data, "temperature", runs[0])[melt] - 273.15,
        "inferno",
        "temperature (°C)",
        fig,
    )
    a.set_xlim(0.0, upper[0] * 1e3)
    a.set_ylim(0.0, upper[1] * 1e3)
    a.set_aspect(4.0)
    a.set_xlabel("x (mm), the gate at the left; the cavity ahead of the melt is empty")
    a.set_ylabel("y (mm)")
    a.set_title(
        f"the melt at the end, gate at {gate_pressure(runs[0]):.0f} bar",
        loc="left",
        fontsize=11,
    )
    area = upper[1] * upper[2]
    colours = ["#c0392b", "#1f77b4", "#2e8b57", "#8e44ad"]
    for run, colour in zip(sorted(runs, key=gate_pressure), colours):
        v = table(run, "vof.csv")
        b.plot(
            v["time"],
            v["volume"] / area * 1e3,
            color=colour,
            lw=2.2,
            label=f"{gate_pressure(run):.0f} bar",
        )
    b.axhline(upper[0] * 1e3, color="#888888", lw=0.8)
    b.text(0.0, upper[0] * 1e3 - 1.8, " end of the cavity", color="#555555")
    b.set_ylim(0.0, upper[0] * 1e3 * 1.05)
    b.set_xlabel("time (s)")
    b.set_ylabel("filled length (mm)")
    b.set_title("the front against the time", loc="left", fontsize=11)
    b.legend(frameon=False, title="gate pressure", loc="center right")
    fig.savefig(os.path.join(out, "mould_filling_short_shot.png"), dpi=58)
    plt.close(fig)


def weld(out, run):
    cells, data, centre = layer(run)
    setup = case(run)
    upper = setup["mesh"]["generate"]["upper"]
    t = need(data, "fill_time", run)
    angle = need(data, "weld_angle", run)
    filled = t >= 0.0
    met = filled & (angle < 179.5)
    fig, ax = plt.subplots(figsize=(14.0, 6.9), constrained_layout=True)
    field(
        ax,
        [c for c, m in zip(cells, met) if m],
        angle[met],
        "plasma",
        "meeting angle (°)",
        fig,
        lo=0.0,
        hi=180.0,
        under=[c for c, m in zip(cells, filled) if m],
    )
    ax.tricontour(
        centre[filled, 0],
        centre[filled, 1],
        t[filled],
        levels=14,
        colors="k",
        linewidths=0.5,
        alpha=0.35,
    )
    body = setup["immersed"]["body"][0]
    ax.add_patch(
        plt.Circle(
            (body["centre"][0] * 1e3, body["centre"][1] * 1e3),
            body["radius"] * 1e3 + 0.3,
            color=STEEL,
            zorder=5,
        )
    )
    ax.text(
        body["centre"][0] * 1e3,
        body["centre"][1] * 1e3,
        "pin",
        ha="center",
        va="center",
        color="white",
        zorder=6,
    )
    ax.set_xlim(0.0, upper[0] * 1e3)
    ax.set_ylim(0.0, upper[1] * 1e3)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm), the melt comes from the left")
    ax.set_ylabel("y (mm)")
    ax.set_title(
        "meeting angle of the fronts in the middle plane (lines: the front in time)",
        loc="left",
        fontsize=11,
    )
    fig.savefig(os.path.join(out, "mould_filling_weld.png"), dpi=58)
    plt.close(fig)


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    two_gates(out, sys.argv[2])
    if sys.argv[3] != "-":
        weld(out, sys.argv[3])
    short_shot(out, sys.argv[4:])


if __name__ == "__main__":
    main()
