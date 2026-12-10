"""The flue-gas pass without a solid region: the wall a boundary condition (gallery entry 406r, BFB-3a, D460).

radiation_single_fluid_temperature.png: the temperature of the gas in the
full channel (the half channel mirrored at its centre plane), the height
stretched two times; top the case without a solid region (the steel wall a
convection condition with the radiation in its surface balance), bottom
the conjugate case of gallery 384a with 12 mm of steel as cells.

radiation_single_fluid_profiles.png: left, the heat flux into the water
side along the channel for both; right, the wall surface temperature and
the gas on the centre plane for both.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.radiation_single_fluid_channel SINGLE CHT OUT_DIR

with the output directories of

    target/release/foehn flow examples/cases/flow/radiation_flue_gas_channel_walls.toml --out output/fg_walls
    target/release/foehn flow examples/cases/flow/cht_flue_gas_channel_wsgg.toml --out output/fg_wsgg

CHT may be `-` to leave the conjugate run out.
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot import flue_gas_channel_wsgg as cht
from tools.plot.colormaps import RAINBOW

H_WALL, T_WATER = 40.0 / 0.012, 600.0  # the convection condition of the steel wall
H_GAS = 0.15  # the half channel of gas (m)


def read_csv(path):
    """Header and rows of an output CSV (lines starting with # skipped)."""
    with open(path) as f:
        rows = [l.strip().split(",") for l in f if l.strip() and not l.startswith("#")]
    return rows[0], np.array(rows[1:], dtype=float)


def single_wall(out):
    """x, the wall surface temperature and the heat flux into the water side
    (W/m²) of the case without solids, from wall_ymin.csv."""
    path = os.path.join(out, "wall_ymin.csv")
    head, data = read_csv(path)
    if "temperature_wall" not in head:
        sys.exit(f"{path}: no column `temperature_wall`; it has {head}")
    order = np.argsort(data[:, head.index("x")])
    x = data[order, head.index("x")]
    tw = data[order, head.index("temperature_wall")]
    return x, tw, H_WALL * (tw - T_WATER)


def single_total(out):
    """Heat into the water side through one wall, W per metre of depth."""
    x, _, q = single_wall(out)
    return float(np.sum(q) * (x[1] - x[0]))


def balance(out):
    """(heat into the water from the convection condition, conduction into
    the gas minus the net radiation the wall absorbs), both W per metre of
    depth over one wall: the surface balance of the wall closes when they
    are equal and opposite."""
    with open(os.path.join(out, "flow.json")) as f:
        s = json.load(f)["solves"][0]
    t = next(x for x in s["scalars"] if x["name"] == "temperature")
    b = next(x for x in t["boundaries"] if x["boundary"] == "ymin")
    w = next(x for x in s["radiation"]["walls"] if x["name"] == "ymin")
    depth = 0.01
    return single_total(out), (w["net"] - b["heat_flow"]) / depth


def field_picture(single, conj, png):
    shown = [("single", single)] + ([("cht", conj)] if conj else [])
    fig, axes = plt.subplots(len(shown), 1, figsize=(12, 0.9 + 2.2 * len(shown)), sharex=True)
    titles = {
        "single": "no solid region: the steel wall a convection condition, radiation in its surface balance",
        "cht": "conjugate case (gallery 384a): 12 mm of steel as cells",
    }
    for ax, (key, out) in zip(np.atleast_1d(axes), shown):
        cen, v = cht.cells(os.path.join(out, "fields.vtkhdf"))
        xs, ys, g = cht.grid(cen, v)
        top = 2 * (H_GAS if key == "single" else cht.H)
        ys = np.concatenate([ys, top - ys[::-1]])
        g = np.vstack([g, g[::-1]])
        # the conjugate case shown on the same gas height: drop the steel
        if key == "cht":
            ys = ys - cht.D
        dx, dy = xs[1] - xs[0], cht.DY
        im = ax.pcolormesh(np.append(xs - dx / 2, xs[-1] + dx / 2),
                           np.append(ys - dy / 2, ys[-1] + dy / 2) * 1e3,
                           g, cmap=RAINBOW, vmin=600.0, vmax=1500.0, shading="flat")
        ax.set_ylim(0.0, 2 * H_GAS * 1e3)
        ax.set_aspect(1.0 / 1e3 * 2.0)
        ax.set_ylabel("y (mm)")
        ax.set_yticks([0, 75, 150, 225, 300])
        ax.text(1.0, 1.03, titles[key], transform=ax.transAxes, ha="right", va="bottom", fontsize=9)
    np.atleast_1d(axes)[-1].set_xlabel("x (m), flue gas at 1500 K enters at x = 0; the walls at y = 0 and 300 mm")
    cb = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.015)
    cb.set_label("temperature (K)")
    fig.suptitle("Flue-gas pass, WSGG (x_H2O 0.18, x_CO2 0.09), walls ε 0.8 cooled to 600 K",
                 fontsize=11, x=0.45)
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)


def profile_picture(single, conj, png):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6))
    x, tw, q = single_wall(single)
    total = single_total(single)
    a.plot(x, q / 1e3, color="#c0392b", lw=2.0,
           label=f"no solid region: {2 * total / 1e3:.0f} kW/m")
    b.plot(x, tw, color="#c0392b", lw=2.0, label="wall surface, no solid region")
    xc, tc = cht.line(single, "gas_centre")
    b.plot(xc, tc, color="#c0392b", lw=1.4, ls="--", label="centre plane, no solid region")
    if conj:
        xo, qo, to = cht.wall_power(conj)
        a.plot(xo, qo / 1e3, color="#1f5fa8", lw=1.5, ls="-.",
               label=f"conjugate, steel as cells: {2 * to / 1e3:.0f} kW/m")
        xf, tf = cht.line(conj, "wall_face")
        b.plot(xf, tf, color="#1f5fa8", lw=1.5, ls="-.", label="steel next to the gas, conjugate")
        xc, tc = cht.line(conj, "gas_centre")
        b.plot(xc, tc, color="#1f5fa8", lw=1.2, ls=":", label="centre plane, conjugate")
    a.set_xlabel("x (m)")
    a.set_ylabel("heat flux into the water side (kW/m²)")
    a.set_title("Heat through the wall (both walls per metre of depth in the legend)", fontsize=10)
    a.set_ylim(bottom=0.0)
    a.legend(fontsize=8)
    a.grid(alpha=0.3)
    b.set_xlabel("x (m)")
    b.set_ylabel("temperature (K)")
    b.set_title("Wall and gas along the pass", fontsize=10)
    b.legend(fontsize=8)
    b.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(png, dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    single = sys.argv[1]
    conj = None if sys.argv[2] == "-" else sys.argv[2]
    out = sys.argv[3]
    os.makedirs(out, exist_ok=True)
    water, surface = balance(single)
    print(f"no solid region: into the water {2 * water / 1e3:.1f} kW/m (both walls), surface balance "
          f"{2 * surface / 1e3:.1f} kW/m")
    if conj:
        print(f"conjugate: into the water {2 * cht.wall_power(conj)[2] / 1e3:.1f} kW/m (both walls)")
    field_picture(single, conj, os.path.join(out, "radiation_single_fluid_temperature.png"))
    profile_picture(single, conj, os.path.join(out, "radiation_single_fluid_profiles.png"))


if __name__ == "__main__":
    main()
