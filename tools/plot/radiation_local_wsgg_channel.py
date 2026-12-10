"""A staged pass whose gas radiates by WSGG of the local H2O and CO2 (gallery entry 406s, BFB-3c).

radiation_local_wsgg_fields.png: the channel (height stretched two times):
the mole fraction of H2O + CO2 and the temperature with the local
composition, and the temperature with the mean composition of the inlets.

radiation_local_wsgg_walls.png: the heat flux into the water side along the
lower wall (behind the flue gas) and the upper wall (behind the air), local
against uniform composition.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.radiation_local_wsgg_channel LOCAL UNIFORM OUT_DIR

with the output directories of

    target/release/foehn flow examples/cases/flow/radiation_staged_channel_local_wsgg.toml --out output/staged_local
    target/release/foehn flow examples/cases/flow/radiation_staged_channel_local_wsgg.toml --out output/staged_uniform \\
        --set 'radiation.gas.composition="uniform"' --set radiation.gas.x_h2o=0.09 --set radiation.gas.x_co2=0.045
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot import flue_gas_channel_wsgg as fg
from tools.plot.colormaps import RAINBOW

H_WALL, T_WATER = 40.0 / 0.012, 600.0
W = {"Y_H2O": 18.01528e-3, "Y_CO2": 44.0095e-3, "Y_N2": 28.0134e-3}


def read_csv(path):
    with open(path) as f:
        rows = [l.strip().split(",") for l in f if l.strip() and not l.startswith("#")]
    return rows[0], np.array(rows[1:], dtype=float)


def wall(out, name):
    """x and the heat flux into the water side (W/m²) along wall `name`."""
    path = os.path.join(out, f"wall_{name}.csv")
    head, data = read_csv(path)
    if "temperature_wall" not in head:
        sys.exit(f"{path}: no column `temperature_wall`; it has {head}")
    o = np.argsort(data[:, head.index("x")])
    x = data[o, head.index("x")]
    return x, H_WALL * (data[o, head.index("temperature_wall")] - T_WATER)


def total(out, name):
    """Heat into the water through wall `name` (W per metre of depth)."""
    x, q = wall(out, name)
    return float(np.sum(q) * (x[1] - x[0]))


def absorbing_fraction(path):
    """x_H2O + x_CO2 per cell from the mass fractions."""
    cen, y_h2o = fg.cells(path, "Y_H2O")
    _, y_co2 = fg.cells(path, "Y_CO2")
    y_n2 = 1.0 - y_h2o - y_co2
    n = y_h2o / W["Y_H2O"] + y_co2 / W["Y_CO2"] + y_n2 / W["Y_N2"]
    return cen, (y_h2o / W["Y_H2O"] + y_co2 / W["Y_CO2"]) / n


def panel(ax, cen, v, cmap, lo, hi, title):
    xs, ys, g = fg.grid(cen, v)
    dx, dy = xs[1] - xs[0], ys[1] - ys[0]
    im = ax.pcolormesh(np.append(xs - dx / 2, xs[-1] + dx / 2), np.append(ys - dy / 2, ys[-1] + dy / 2) * 1e3,
                       g, cmap=cmap, vmin=lo, vmax=hi, shading="flat")
    ax.set_aspect(1.0 / 1e3 * 2.0)
    ax.set_ylabel("y (mm)")
    ax.set_yticks([0, 150, 300])
    ax.text(1.0, 1.03, title, transform=ax.transAxes, ha="right", va="bottom", fontsize=9)
    return im


def field_picture(local, uniform, png):
    fig, axes = plt.subplots(3, 1, figsize=(12, 7.4), sharex=True)
    f = os.path.join(local, "fields.vtkhdf")
    cen, xa = absorbing_fraction(f)
    im0 = panel(axes[0], cen, xa, "viridis", 0.0, 0.27, "x_H2O + x_CO2: flue gas below, air above")
    fig.colorbar(im0, ax=axes[0], shrink=0.9, pad=0.015).set_label("mole fraction")
    cen, t = fg.cells(f)
    im1 = panel(axes[1], cen, t, RAINBOW, 600.0, 1500.0, "temperature, WSGG of the local composition")
    cen, t = fg.cells(os.path.join(uniform, "fields.vtkhdf"))
    panel(axes[2], cen, t, RAINBOW, 600.0, 1500.0, "temperature, WSGG of the mean composition (x_H2O 0.09, x_CO2 0.045)")
    fig.colorbar(im1, ax=axes[1:], shrink=0.9, pad=0.015).set_label("temperature (K)")
    axes[-1].set_xlabel("x (m); flue gas and air enter at 1500 K at x = 0; walls cooled to 600 K water")
    fig.suptitle("Staged pass: flue gas and air side by side, radiation of the local H2O and CO2", fontsize=11, x=0.45)
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)


def wall_picture(local, uniform, png):
    fig, ax = plt.subplots(figsize=(9, 4.6))
    for out, ls, label in ((local, "-", "local composition"), (uniform, "--", "mean composition")):
        for name, color, side in (("ymin", "#c0392b", "lower wall (flue gas)"), ("ymax", "#1f5fa8", "upper wall (air)")):
            x, q = wall(out, name)
            ax.plot(x, q / 1e3, color=color, ls=ls, lw=1.8,
                    label=f"{side}, {label}: {total(out, name) / 1e3:.0f} kW/m")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("heat flux into the water side (kW/m²)")
    ax.set_ylim(bottom=0.0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_title("Heat through each wall per metre of depth", fontsize=10)
    fig.tight_layout()
    fig.savefig(png, dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    local, uniform, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    for name, d in (("local", local), ("uniform", uniform)):
        print(f"{name}: lower wall {total(d, 'ymin') / 1e3:.1f} kW/m, upper wall {total(d, 'ymax') / 1e3:.1f} kW/m")
    field_picture(local, uniform, os.path.join(out, "radiation_local_wsgg_fields.png"))
    wall_picture(local, uniform, os.path.join(out, "radiation_local_wsgg_walls.png"))


if __name__ == "__main__":
    main()
