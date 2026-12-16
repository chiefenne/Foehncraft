"""The relief valve on the block grid (relief valve block-mesh plan, stages
BV2 and BV3): one topology, the TFI every step and the variational
smoother every 0.5 mm of lift.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.relief_valve_block_mesh blowdown OUT_DIR BLOWDOWN_RUN
    python3 -m tools.plot.relief_valve_block_mesh hero OUT_DIR HERO_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/relief_valve_block_blowdown.toml --out BLOWDOWN_RUN
    target/release/foehn flow examples/cases/flow/hydrogen_container_relief_valve_block.toml --out HERO_RUN

`blowdown` draws relief_valve_block_grid.png (the grid around the vent
and at the right gap's two corners at rest, half way and at the largest
lift), relief_valve_block_fields.png (speed and gauge pressure at the
largest lift, the grid drawn on top) and relief_valve_block_history.png
(lift, container pressure). `hero` draws relief_valve_block_hero.png
(temperature, gauge pressure and Mach number at the last field time). If
a field is missing the script lists those the file has.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.relief_valve_deflagration import (P_OUT, column, field, nearest, snapshots,
                                                  solids, table)
from tools.plot.turbulence_fields import read

#: around the vent, and the right gap from its inlet corner (x = 3.5 m)
#: to its outlet corner (x = 3.7 m), drawn stretched in y
VENT = ((2.0, 4.0), (2.15, 2.85))
GAP = ((3.47, 3.73), (2.496, 2.510))


def gap_window(lift):
    return GAP[0], (GAP[1][0], GAP[1][1] + lift)


def window_cells(quads, window, pad=0.05):
    c = quads.mean(axis=1)
    (xa, xb), (ya, yb) = window
    return (c[:, 0] > xa - pad) & (c[:, 0] < xb + pad) & (c[:, 1] > ya - pad) & (c[:, 1] < yb + pad)


def grid(ax, quads, window, colour="#1f3b5c", lw=0.35, aspect="equal"):
    keep = window_cells(quads, window, pad=0.02)
    ax.add_collection(PolyCollection(quads[keep], facecolors="none", edgecolors=colour, linewidths=lw))
    ax.set_aspect(aspect)
    ax.set_xlim(*window[0])
    ax.set_ylim(*window[1])


def lift_of(run):
    body = table(os.path.join(run, "body_relief_plate.csv"))
    tb, lb = column(body, "time"), column(body, "lift")
    return tb, lb, (lambda t: float(np.interp(t, tb, lb)))


def blowdown(out, run):
    snaps = snapshots(run)
    tb, lb, lift = lift_of(run)
    t_peak = float(tb[int(np.argmax(lb))])
    picks = [snaps[0], nearest(snaps, 0.5 * t_peak), nearest(snaps, t_peak)]

    # 1: the grid at three lifts, around the vent and at the right gap
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 7.6), constrained_layout=True)
    for k, (t, path) in enumerate(picks):
        quads, _, _ = read(path)
        h = lift(t)
        for row, window in enumerate((VENT, gap_window(h))):
            ax = axes[row, k]
            grid(ax, quads, window, lw=0.3 if row == 0 else 0.4, aspect="equal" if row == 0 else "auto")
            solids(ax, h)
            ax.set_title(f"{t * 1e3:.1f} ms, lift {h * 1e3:.1f} mm" +
                         ("" if row == 0 else ": right gap, vent corner to plate edge (y stretched)"), fontsize=9)
    fig.suptitle("One block topology from the seat to the largest lift: the TFI every step, the "
                 "variational smoother every 0.5 mm; roof top, vent sides and plate underside slide",
                 fontsize=10)
    p = os.path.join(out, "relief_valve_block_grid.png")
    fig.savefig(p, dpi=140)
    plt.close(fig)
    print(p)

    # 2: speed and gauge pressure at the largest lift
    t, path = picks[-1]
    quads, _, d = read(path)
    speed = field(d, "speed", path)
    gauge = (field(d, "pressure", path) - P_OUT) / 1e3
    window = ((1.6, 4.4), (1.7, 3.3))
    keep = window_cells(quads, window, pad=0.1)
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.0), constrained_layout=True)
    for ax, v, cmap, label in ((axes[0], speed, RAINBOW, "speed (m/s)"),
                               (axes[1], gauge, "coolwarm", "gauge pressure (kPa)")):
        if label.startswith("gauge"):
            m = float(np.abs(v[keep]).max())
            norm = matplotlib.colors.Normalize(-m, m)
        else:
            norm = matplotlib.colors.Normalize(0.0, float(v[keep].max()))
        pc = PolyCollection(quads[keep], array=v[keep], cmap=cmap, norm=norm, edgecolors="face",
                            linewidths=0.2, antialiased=False)
        ax.add_collection(pc)
        ax.add_collection(PolyCollection(quads[keep], facecolors="none", edgecolors="k", linewidths=0.08,
                                         alpha=0.5))
        ax.set_aspect("equal")
        ax.set_xlim(*window[0])
        ax.set_ylim(*window[1])
        solids(ax, lift(t))
        fig.colorbar(pc, ax=ax, label=label, shrink=0.85, pad=0.01)
        ax.set_title(label.split(" (")[0], fontsize=9, loc="left")
    fig.suptitle(f"Cold blowdown on the block grid at {t * 1e3:.1f} ms, plate lift {lift(t) * 1e3:.1f} mm",
                 fontsize=10)
    p = os.path.join(out, "relief_valve_block_fields.png")
    fig.savefig(p, dpi=140)
    plt.close(fig)
    print(p)

    # 3: lift and container pressure
    pr = table(os.path.join(run, "probes.csv"))
    fig, ax = plt.subplots(figsize=(7.5, 4.0), constrained_layout=True)
    ax.plot(tb * 1e3, lb * 1e3, color="#1f5fa8", lw=1.6, label="plate lift")
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("lift (mm)", color="#1f5fa8")
    ax2 = ax.twinx()
    ax2.plot(column(pr, "time") * 1e3, (column(pr, "container_p") - P_OUT) / 1e3, color="#c0392b", lw=1.2,
             label="container gauge pressure")
    ax2.set_ylabel("container gauge pressure (kPa)", color="#c0392b")
    ax.set_title("Cold blowdown from 1.25 bar on the block grid", fontsize=10)
    p = os.path.join(out, "relief_valve_block_history.png")
    fig.savefig(p, dpi=140)
    plt.close(fig)
    print(p)


def hero(out, run):
    snaps = snapshots(run)
    _, _, lift = lift_of(run)
    t, path = snaps[-1]
    quads, _, d = read(path)
    window = ((0.0, 6.0), (0.0, 5.5))
    gauge = (field(d, "pressure", path) - P_OUT) / 1e3
    panels = [
        (field(d, "temperature", path), matplotlib.colors.Normalize(280.0, 2600.0), "inferno", "temperature (K)",
         window),
        (gauge, matplotlib.colors.Normalize(float(gauge.min()), float(gauge.max())), RAINBOW,
         "gauge pressure (kPa)", window),
        (field(d, "mach", path), matplotlib.colors.Normalize(0.0, max(0.05, float(field(d, "mach", path).max()))),
         RAINBOW, "Mach number (-), right gap (y stretched)", None),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.2), constrained_layout=True)
    for ax, (v, norm, cmap, label, win) in zip(axes, panels):
        gap = win is None
        win = gap_window(lift(t)) if gap else win
        keep = window_cells(quads, win, pad=0.02 if gap else 0.1)
        pc = PolyCollection(quads[keep], array=v[keep], cmap=cmap, norm=norm, edgecolors="face",
                            linewidths=0.2, antialiased=False)
        ax.add_collection(pc)
        if gap:
            ax.add_collection(PolyCollection(quads[keep], facecolors="none", edgecolors="k", linewidths=0.15,
                                             alpha=0.6))
        ax.set_aspect("auto" if gap else "equal")
        ax.set_xlim(*win[0])
        ax.set_ylim(*win[1])
        solids(ax, lift(t))
        fig.colorbar(pc, ax=ax, label=label, shrink=0.8, pad=0.01)
    fig.suptitle(f"Hydrogen container on the block grid at {t * 1e3:.0f} ms (plate seated, lift "
                 f"{lift(t) * 1e3:.1f} mm)", fontsize=10)
    p = os.path.join(out, "relief_valve_block_hero.png")
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(p)


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("blowdown", "hero"):
        sys.exit(__doc__)
    out, run = sys.argv[2], sys.argv[3]
    os.makedirs(out, exist_ok=True)
    {"blowdown": blowdown, "hero": hero}[sys.argv[1]](out, run)


if __name__ == "__main__":
    main()
