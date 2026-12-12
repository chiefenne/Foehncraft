"""Generic conservative volume sources, `[[sources]]` (step 35, BFB-4a): two figures.

duct     duct_volume_sources.png: the duct of examples/cases/flow/duct_volume_sources.toml
         (temperature, CO2, the tracer and the velocity, with the boxes of the four
         sources drawn in).
furnace  furnace_bed_sources.png: the generic staged furnace with the bed gas released
         over the splash zone (furnace_staged_bed_sources.toml) beside the same bed
         stream entering through the bed surface (furnace_staged_reacting.toml, BFB-2c):
         temperature, CH4 and heat release of each, and the share of the heat released
         below each height.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/duct_volume_sources.toml --out output/duct_sources
    python3 -m tools.plot.volume_sources duct OUT_DIR output/duct_sources
    target/release/foehn flow examples/cases/flow/furnace_staged_bed_sources.toml --out output/bed_sources
    target/release/foehn flow examples/cases/flow/furnace_staged_reacting.toml --out output/furnace_edm
    python3 -m tools.plot.volume_sources furnace OUT_DIR output/bed_sources output/furnace_edm
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from tools.plot.colormaps import RAINBOW
from tools.plot.fuel_gas import grid, need, plane

# the boxes of examples/cases/flow/duct_volume_sources.toml: (name, x0, x1)
DUCT_BOXES = (("draw-off", 0.1, 0.25), ("flue gas", 0.3, 0.5), ("fan", 0.8, 1.0), ("cooler", 1.3, 1.5))


def duct(out_dir, run):
    path = os.path.join(run, "fields.vtkhdf")
    x, y, d = plane(path)
    panels = (
        ("temperature (K)", need(d, ("temperature",), path), (300.0, 600.0)),
        ("CO2 mass fraction", need(d, ("Y_CO2",), path), (0.0, 0.09)),
        ("tracer of the flue gas", need(d, ("tracer",), path), (0.0, 0.45)),
        ("velocity x (m/s)", need(d, ("velocity_x",), path), (0.0, 0.8)),
    )
    fig, axes = plt.subplots(len(panels), 1, figsize=(11.0, 6.6), sharex=True)
    for ax, (title, v, lim) in zip(axes, panels):
        xs, ys, V = grid(x, y, v)
        m = ax.pcolormesh(xs, ys, V, cmap=RAINBOW, vmin=lim[0], vmax=lim[1], shading="nearest")
        for name, x0, x1 in DUCT_BOXES:
            ax.add_patch(Rectangle((x0, 0.0), x1 - x0, 0.2, fill=False, ec="white", lw=1.0, ls="--"))
            if title.startswith("temperature"):
                ax.text(0.5 * (x0 + x1), 0.21, name, ha="center", va="bottom", fontsize=8)
        ax.set_aspect("equal")
        ax.set_ylim(0.0, 0.2)
        ax.set_yticks([0.0, 0.2])
        ax.set_ylabel("y (m)", fontsize=8)
        fig.colorbar(m, ax=ax, pad=0.01, fraction=0.03, aspect=6).set_label(title, fontsize=8)
    axes[-1].set_xlabel("x (m)")
    fig.suptitle(
        "volume sources in a duct: air at 300 K enters left (5 g/s); a draw-off takes 1 g/s, flue gas at 900 K "
        "brings 2 g/s,\na fan pushes against a drag, a cooler exchanges heat with 350 K (dashed: the source boxes)",
        fontsize=10,
    )
    out = os.path.join(out_dir, "duct_volume_sources.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def furnace(out_dir, runs):
    """Temperature, CH4 and heat release of each run, and the heat released below each height."""
    n = len(runs)
    maps = (
        ("temperature", ("temperature",), "temperature (°C)", (300.0, 1700.0), lambda v: v - 273.15),
        ("CH4", ("Y_CH4",), "CH4 mass fraction", (0.0, 0.04), None),
        ("heat release", ("heat_release_rate",), "heat release (MW/m³)", (0.0, 0.5), lambda v: v / 1e6),
    )
    k_maps = len(maps)
    fig = plt.figure(figsize=(2.2 * k_maps * n + 4.2, 7.4))
    gs = fig.add_gridspec(1, k_maps * n + 1, width_ratios=[1.0] * (k_maps * n) + [2.4], wspace=0.35)
    line = fig.add_subplot(gs[0, k_maps * n])
    colours = ("#e53e3e", "#2b6cb0", "#38a169", "#d69e2e")
    for k, (label, run) in enumerate(runs):
        path = os.path.join(run, "fields.vtkhdf")
        x, y, d, a = plane(path, areas=True)
        for j, (title, names, cbar, lim, f) in enumerate(maps):
            v = need(d, names, path)
            v = f(v) if f else v
            ax = fig.add_subplot(gs[0, k_maps * k + j])
            xs, ys, V = grid(x, y, v)
            m = ax.pcolormesh(xs, ys, V, cmap=RAINBOW, vmin=lim[0], vmax=lim[1], shading="nearest")
            if title == "temperature":
                ax.contour(xs, ys, V, levels=[850.0], colors="white", linewidths=1.0)
            if "splash" in label:
                ax.add_patch(Rectangle((0.0, 0.0), 6.0, 1.5, fill=False, ec="white", lw=1.0, ls="--"))
            ax.set_aspect("equal")
            ax.set_xticks([0, 3, 6])
            ax.set_title(f"{label}\n{title}", fontsize=9)
            if k == 0 and j == 0:
                ax.set_ylabel("height above the bed (m)")
            fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.05, fraction=0.04, label=cbar, extend="both")
        q = need(d, ("heat_release_rate",), path)
        order = np.argsort(y)
        hs, w = y[order], (q * a)[order]
        rows = np.unique(np.round(hs, 9))
        cum = np.cumsum(np.bincount(np.searchsorted(rows, np.round(hs, 9)), weights=w))
        total = cum[-1]
        line.plot(cum / total, rows, color=colours[k % len(colours)], lw=2.0,
                  label=f"{label}: {total / 1e6:.2f} MW")
    for h, name in ((1.5, "top of the splash zone"), (3.0, "secondary air"), (8.0, "tertiary air")):
        line.axhline(h, color="0.6", lw=0.8, ls="--")
        line.text(0.02, h + 0.15, name, fontsize=8, color="0.4")
    line.set_xlim(0.0, 1.0)
    line.set_ylim(0.0, 20.0)
    line.set_box_aspect(20.0 / 6.0 / 2.4)
    line.yaxis.tick_right()
    line.yaxis.set_label_position("right")
    line.set_xlabel("share of the heat released below the height")
    line.set_ylabel("height above the bed (m)")
    line.grid(alpha=0.3)
    line.legend(fontsize=8, loc="upper left")
    # the title just above the titles of the maps (the maps keep their
    # aspect, so the grid leaves room above them)
    fig.canvas.draw()
    inverse = fig.transFigure.inverted()
    top = max(inverse.transform(ax.title.get_window_extent())[1][1] for ax in fig.axes if ax.get_title())
    fig.suptitle(
        "generic staged furnace, the same bed gas: its fuel gas released over the splash zone (volume source, dashed) "
        "or through the bed surface (white line: 850 °C)",
        fontsize=10,
        y=top + 0.02,
        va="bottom",
    )
    out = os.path.join(out_dir, "furnace_bed_sources.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    if len(sys.argv) < 4 or sys.argv[1] not in ("duct", "furnace"):
        raise SystemExit(__doc__)
    out_dir = sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    if sys.argv[1] == "duct":
        duct(out_dir, sys.argv[3])
    else:
        if len(sys.argv) != 5:
            raise SystemExit(__doc__)
        furnace(out_dir, [("splash-zone source", sys.argv[3]), ("bed-surface inlet", sys.argv[4])])


if __name__ == "__main__":
    main()
