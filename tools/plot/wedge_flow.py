"""Supersonic flow past a wedge and past an expansion corner, the
all-speed compressible form with a supersonic inflow against the exact
oblique shock and the exact fan of Prandtl and Meyer (step 33, stage AS3c,
check V5).

wedge_fields.png: the Mach number, the pressure and the share of the shock
flux of the wedge, with the exact shock as a line, and the pressure across
the flow near the outlet with the hybrid and with the pressure-based flux
against the exact one.

expansion_fields.png: the Mach number and the pressure of the expansion
corner, with the first and the last ray of the exact fan.

wedge_profiles.png: the pressure across the expansion corner near the
outlet and along a line through the wave of both flows, against the exact
solutions.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.wedge_flow OUT_DIR WEDGE WEDGE_PRESSURE_BASED EXPANSION

with the output directories of

    target/release/foehn flow examples/cases/flow/wedge_mach2.toml --out output/wedge
    target/release/foehn flow examples/cases/flow/wedge_mach2.toml --out output/wedge_pb \
        --set compressible.flux=pressure-based
    target/release/foehn flow examples/cases/flow/expansion_corner_mach2.toml --out output/expansion

run from the folder the cases were run from (the runs name their mesh
relative to it).
"""

import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot import wedge_exact as ex
from tools.plot.colormaps import RAINBOW
from tools.plot.nozzle_shock import field

RED, BLUE = "#d62728", "#1f77b4"


def absolute(pressure, s):
    """The pressure of a field output as an absolute one over that of the
    inflow (the file holds absolute values when the case does, D239)."""
    return (pressure + (s["p_op"] if pressure.min() < 0.0 else 0.0)) / s["p1"]


def panels(fig, axes, quads, values, s):
    xc, theta, top = s["corner"]
    length = quads[:, :, 0].max()
    low = min(0.0, (length - xc) * math.tan(theta))
    for ax, (v, label) in zip(axes, values):
        pc = PolyCollection(quads, array=v, cmap=RAINBOW, edgecolors="face", linewidths=0.6)
        ax.add_collection(pc)
        fig.colorbar(pc, ax=ax, label=label, pad=0.01)
        ax.set_xlim(0.0, length)
        ax.set_ylim(low, top)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")


def ray(ax, s, angle, **style):
    """A line from the corner at `angle` (rad) to the outlet or the top."""
    xc, _, top = s["corner"]
    length = ax.get_xlim()[1]
    reach = min((length - xc), top / math.tan(angle))
    ax.plot([xc, xc + reach], [0.0, reach * math.tan(angle)], **style)


def across(ax, runs, title):
    """The pressure on the line `across` of runs (run, colour, label) of
    one case against the exact flow."""
    s = ex.setup(runs[0][0])
    xc, theta, _ = s["corner"]
    pts = ex.read_line(os.path.join(runs[0][0], "line_across.csv"))
    ys = np.linspace(pts[0]["y"], pts[-1]["y"], 1201)
    exact = [ex.state(pts[0]["x"] - xc, y, s["mach"], theta, s["g"])[0] for y in ys]
    ax.plot(exact, ys, color="k", linewidth=1.0, label="exact")
    for run, colour, label in runs:
        pts = ex.read_line(os.path.join(run, "line_across.csv"))
        ax.plot(
            [(q["p"] + s["p_op"]) / s["p1"] for q in pts], [q["y"] for q in pts], "o-", color=colour,
            markersize=2.5, linewidth=0.8, label=label,
        )
    ax.set_xlabel("pressure / pressure of the inflow")
    ax.set_ylabel("y (m)")
    ax.set_title(title, fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="upper right" if theta > 0.0 else "upper left")


def wedge_picture(out, run, run_pb):
    s = ex.setup(run)
    quads, d = field(run, ["mach", "pressure", "flux_blending"])
    quads = quads[:, :, :2]
    _, theta, _ = s["corner"]
    beta, p2, _, m2 = ex.oblique_shock(s["mach"], theta, s["g"])
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 8.6), constrained_layout=True)
    fields = [axes[0][0], axes[0][1], axes[1][0]]
    panels(
        fig,
        fields,
        quads,
        [
            (d["mach"], "Mach number"),
            (absolute(d["pressure"], s), "pressure / pressure of the inflow"),
            (d["flux_blending"], "share of the shock flux"),
        ],
        s,
    )
    for ax in fields[:2]:
        ray(ax, s, beta, color="k", linewidth=0.9, linestyle="--")
    across(
        axes[1][1],
        [(run_pb, RED, "pressure-based flux"), (run, BLUE, "hybrid flux")],
        "the pressure across the flow at x = 1.4 m",
    )
    fig.suptitle(
        f"Air at Mach {s['mach']:.0f} meets a wedge of {math.degrees(theta):.0f}°: an oblique shock at "
        f"{math.degrees(beta):.1f}° (dashed: the exact one), Mach {m2:.2f} and {p2:.2f} times the pressure behind it",
        fontsize=12,
    )
    fig.savefig(os.path.join(out, "wedge_fields.png"), dpi=100)
    plt.close(fig)


def expansion_picture(out, run):
    s = ex.setup(run)
    quads, d = field(run, ["mach", "pressure"])
    quads = quads[:, :, :2]
    _, theta, _ = s["corner"]
    m2, p2, _ = ex.expansion(s["mach"], -theta, s["g"])
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.9), constrained_layout=True)
    panels(
        fig,
        axes,
        quads,
        [(d["mach"], "Mach number"), (absolute(d["pressure"], s), "pressure / pressure of the inflow")],
        s,
    )
    for ax in axes:
        ray(ax, s, math.asin(1.0 / s["mach"]), color="k", linewidth=0.9, linestyle="--")
        ray(ax, s, math.asin(1.0 / m2) + theta, color="k", linewidth=0.9, linestyle="--")
    fig.suptitle(
        f"Air at Mach {s['mach']:.0f} passes a corner that turns away by {-math.degrees(theta):.0f}°: the fan of "
        f"Prandtl and Meyer (dashed: its first and last ray), Mach {m2:.2f} and {p2:.2f} times the pressure behind it",
        fontsize=12,
    )
    fig.savefig(os.path.join(out, "expansion_fields.png"), dpi=100)
    plt.close(fig)


def profiles_picture(out, wedge, expansion):
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8), constrained_layout=True)
    across(axes[0], [(expansion, BLUE, "run")], "expansion corner, across the flow at x = 1.4 m")
    # both along their line through the wave
    ax = axes[1]
    for run, colour, label in [(wedge, BLUE, "wedge, y = {y:g} m"), (expansion, RED, "expansion corner, y = {y:g} m")]:
        s = ex.setup(run)
        xc, theta, _ = s["corner"]
        pts = ex.read_line(os.path.join(run, "line_along.csv"))
        y = pts[0]["y"]
        xs = np.linspace(pts[0]["x"], pts[-1]["x"], 1201)
        ax.plot(xs, [ex.state(x - xc, y, s["mach"], theta, s["g"])[0] for x in xs], color="k", linewidth=1.0)
        ax.plot(
            [q["x"] for q in pts], [(q["p"] + s["p_op"]) / s["p1"] for q in pts], "o-", color=colour, markersize=2.5,
            linewidth=0.8, label=label.format(y=y),
        )
    ax.set_xlabel("x (m)")
    ax.set_ylabel("pressure / pressure of the inflow")
    ax.set_title("both along the flow (black: exact)", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="center left")
    fig.savefig(os.path.join(out, "wedge_profiles.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, wedge, wedge_pb, expansion = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    wedge_picture(out, wedge, wedge_pb)
    expansion_picture(out, expansion)
    profiles_picture(out, wedge, expansion)


if __name__ == "__main__":
    main()
