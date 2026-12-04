"""A converging-diverging nozzle with a normal shock, the all-speed
compressible form against the exact quasi-one-dimensional flow (step 33,
stage AS3, check V3).

nozzle_shock_fields.png: the Mach number, the pressure and the temperature
of the plane nozzle (drawn mirrored at its axis and about four times
higher than it is).

nozzle_shock_profiles.png: the Mach number and the pressure along the
one-row nozzle for several back pressures against the exact flow, and
where the shock stands against the back pressure.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.nozzle_shock OUT_DIR PLANE_RUN ROW_RUN [ROW_RUN ...]

with the output directories of

    target/release/foehn flow examples/cases/flow/nozzle_plane.toml --out output/nozzle_plane
    target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_shock
    target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_50 \
        --set boundary.outlet.pressure=50662.5
    target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_85 \
        --set boundary.outlet.pressure=86126.25
    target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_10 \
        --set boundary.outlet.pressure=10132.5

The back pressure of a run is read from its `case.resolved.toml`; a run
whose outlet is supersonic (`flow.json`) is drawn against the flow without
a shock.
"""
import json
import os
import sys

import matplotlib
import tomllib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot import nozzle_exact as ex
from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

COLOURS = ["#d62728", "#1f77b4", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]


def field(run, names):
    """The cell quadrilaterals and the named cell fields of a run."""
    path = os.path.join(run, "fields.vtkhdf")
    quads, _, d = read(path)
    for n in names:
        if n not in d:
            sys.exit(f"{path} has no field `{n}`; it has: {', '.join(sorted(d))}")
    return quads, d


def back_pressure(run):
    """The back pressure of a run over the total pressure of the inlet, or
    None when its outlet is supersonic (the pressure is not imposed)."""
    with open(os.path.join(run, "flow.json"), encoding="utf-8") as f:
        solve = json.load(f)["solves"][0]
    if solve["density"]["compressible"].get("supersonic_outflow"):
        return None
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    p = case["boundary"]["outlet"]["pressure"]
    if case["fluid"].get("pressure_values", "absolute") == "gauge":
        p += case["fluid"]["operating_pressure"]
    return p / ex.P0


def fields_picture(out, run):
    quads, d = field(run, ["mach", "pressure", "temperature"])
    upper = quads[:, :, :2] * 1000.0
    lower = upper * np.array([1.0, -1.0])
    both = np.concatenate([upper, lower])
    # the pressure of the file is absolute when the case file has absolute
    # values (the default, D239); gauge values (negative ones) are shifted
    # by the operating pressure, which is the total pressure of the inlet
    pressure = d["pressure"] + (ex.P0 if d["pressure"].min() < 0.0 else 0.0)
    panels = [
        (d["mach"], "Mach number"),
        (pressure / ex.P0, "pressure / total pressure of the inlet"),
        (d["temperature"], "temperature (K)"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(13.0, 8.4), sharex=True, constrained_layout=True)
    half = upper[:, :, 1].max()
    for ax, (v, label) in zip(axes, panels):
        pc = PolyCollection(both, array=np.concatenate([v, v]), cmap=RAINBOW, edgecolors="face", linewidths=0.2)
        ax.add_collection(pc)
        fig.colorbar(pc, ax=ax, label=label, pad=0.01)
        ax.set_xlim(0.0, 1000.0 * ex.OUTLET * ex.LENGTH_UNIT)
        ax.set_ylim(-half, half)
        ax.set_aspect("auto")
        ax.set_ylabel("y (mm), stretched")
    axes[-1].set_xlabel("x (mm)")
    axes[0].set_title(
        "Air through a plane nozzle from rest at 1.013 bar and 300 K against 0.68 of that pressure: "
        "sonic at the throat, supersonic up to a normal shock, subsonic behind it",
        fontsize=11,
    )
    fig.savefig(os.path.join(out, "nozzle_shock_fields.png"), dpi=100)
    plt.close(fig)


def profiles_picture(out, runs):
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.2), constrained_layout=True)
    xe = np.linspace(0.0, ex.OUTLET, 1201)
    found = []
    for run, colour in zip(runs, COLOURS):
        pe = back_pressure(run)
        pts = ex.read_line(os.path.join(run, "line_axis.csv"))
        x = np.array([q["x"] / ex.LENGTH_UNIT for q in pts])
        p = np.array([(q["p"] + ex.P0) / ex.P0 for q in pts])
        mach = np.array([q["u"] / np.sqrt(ex.GAMMA * ex.R_GAS * q["temperature"]) for q in pts])
        exact = np.array([ex.state(a, pe) for a in xe])
        label = "supersonic outlet" if pe is None else f"back pressure {pe:.2f} p₀"
        for ax, values, column in [(axes[0], mach, 0), (axes[1], p, 1)]:
            ax.plot(xe, exact[:, column], color="k", linewidth=1.0)
            ax.plot(x[::2], values[::2], "o", color=colour, markersize=3.5, label=label)
        if pe is not None:
            found.append((pe, ex.found_shock(pts, pe), colour))
    for ax, name in [(axes[0], "Mach number"), (axes[1], "pressure / total pressure of the inlet")]:
        ax.set_xlim(0.0, ex.OUTLET)
        ax.set_ylim(0.0, None)
        ax.set_xlabel("x / l")
        ax.set_ylabel(name)
        ax.grid(True, linewidth=0.4, alpha=0.5)
    axes[0].set_title("Mach number along the nozzle (black: exact)", fontsize=11)
    axes[1].set_title("Pressure along the nozzle (black: exact)", fontsize=11)
    axes[0].legend(frameon=False, loc="upper left")

    ax = axes[2]
    lo, hi = ex.back_pressure_limits()
    pes = np.linspace(lo + 1e-4, hi - 1e-4, 300)
    ax.plot(pes, [ex.shock(a)[0] for a in pes], color="k", linewidth=1.0, label="exact")
    for pe, xs, colour in found:
        if xs is not None:
            ax.plot([pe], [xs], "o", color=colour, markersize=7)
    ax.plot([], [], "o", color="0.4", markersize=7, label="Foehncraft, 120 cells")
    ax.axhline(1.5, color="0.6", linewidth=0.6, linestyle=":")
    ax.text(lo + 0.01, 1.52, "throat", fontsize=9, color="0.4")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(1.4, ex.OUTLET + 0.05)
    ax.set_xlabel("back pressure / total pressure of the inlet")
    ax.set_ylabel("shock position x / l")
    ax.set_title("Where the shock stands", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="upper right")
    fig.savefig(os.path.join(out, "nozzle_shock_profiles.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    out, plane, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
    os.makedirs(out, exist_ok=True)
    fields_picture(out, plane)
    profiles_picture(out, runs)


if __name__ == "__main__":
    main()
