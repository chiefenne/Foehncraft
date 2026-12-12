"""The staged reacting furnace with and without radiation (step 35, BFB-3):
one figure, furnace_reacting_radiation.png.

Four maps (the temperature without and with radiation, the heat release
and the H2O + CO2 mole fraction the WSGG gas radiates by, both with
radiation) and the heat flux into the membrane walls along the height:
the net radiation of every wall face (radiation_walls.csv) and the
convection (wall_<boundary>.csv), left and right, and the convection of
the run without radiation.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/furnace_staged_reacting.toml \\
        --set output.wall_csv=true --out output/furnace_edm
    target/release/foehn flow examples/cases/flow/furnace_staged_reacting_radiation.toml --out output/furnace_radiation
    python3 -m tools.plot.furnace_radiation OUT_DIR output/furnace_edm output/furnace_radiation

It also prints the numbers of the gallery table (heat release, heat into
the walls by radiation and convection, exit temperature, first law).
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.fuel_gas import grid, need, plane

MOLAR_MASS = {"CH4": 16.043, "O2": 31.998, "CO": 28.010, "CO2": 44.009, "H2O": 18.015, "H2": 2.016, "AR": 39.948,
              "N2": 28.014}
LEFT = ("xmin", "wall_left_middle", "wall_left_upper")
RIGHT = ("xmax", "wall_right_middle", "wall_right_upper")


def read_csv(path):
    if not os.path.exists(path):
        raise SystemExit(f"{path} is missing: run the case with the output named in this script's help")
    with open(path) as f:
        rows = [line.strip().split(",") for line in f if line.strip() and not line.startswith("#")]
    return rows[0], rows[1:]


def radiation_walls(run):
    """Per side: (y, net radiative flux into the wall, W/m²) of the wall faces."""
    head, rows = read_csv(os.path.join(run, "radiation_walls.csv"))
    for name in ("boundary", "y", "net"):
        if name not in head:
            raise SystemExit(f"{run}/radiation_walls.csv: no column `{name}`; it has {head}")
    b, y, q = head.index("boundary"), head.index("y"), head.index("net")
    out = {}
    for side, names in (("left", LEFT), ("right", RIGHT)):
        pts = sorted((float(r[y]), float(r[q])) for r in rows if r[b] in names)
        out[side] = np.array(pts)
    return out


def convection(run):
    """Per side: (y, heat flux by convection into the wall, W/m²), or None without wall CSVs."""
    out = {}
    for side, names in (("left", LEFT), ("right", RIGHT)):
        pts = []
        for n in names:
            path = os.path.join(run, f"wall_{n}.csv")
            if not os.path.exists(path):
                return None
            head, rows = read_csv(path)
            if "temperature_flux" not in head:
                raise SystemExit(f"{path}: no column `temperature_flux`; it has {head}")
            y, q = head.index("y"), head.index("temperature_flux")
            # the CSV gives the flux into the fluid
            pts += [(float(r[y]), -float(r[q])) for r in rows]
        out[side] = np.array(sorted(pts))
    return out


def numbers(run):
    r = json.load(open(os.path.join(run, "result.json")))
    s = r["solves"][-1]
    fl = s["balance"]["first_law"][0]
    rows = fl["rows"]

    def total(name, bnds, group="out"):
        return sum(x["value"] for x in rows if x["name"] == name and x.get("boundary") in bnds and x["group"] == group)

    walls = LEFT + RIGHT
    exit_ = {x["name"]: next(b for b in x["boundaries"] if b["boundary"] == "ymax")["mixed_mean"] for x in s["scalars"]}
    return {
        "heat release (MW)": s["chemistry"]["heat_release"] / 1e6,
        "walls, radiation (MW)": total("thermal radiation", walls) / 1e6,
        "walls, convection (MW)": total("conduction", walls) / 1e6,
        "exit, radiation (MW)": total("thermal radiation", ("ymax",)) / 1e6,
        "air slots, radiation (MW)": total("thermal radiation", ("secondary_left", "secondary_right",
                                                                 "tertiary_left", "tertiary_right")) / 1e6,
        "bed, radiation into the gas (MW)": total("thermal radiation", ("ymin",), "in") / 1e6,
        "exit temperature (C)": exit_["temperature"] - 273.15,
        "exit CO": exit_["Y_CO"],
        "exit O2": exit_["Y_O2"],
        "mean age (s)": exit_["age"],
        "time above 850 C (s)": exit_["exposure"],
        "first law": fl["relative"],
        "radiation, volume rest (kW)": fl["e_radiation"] / 1e3,
    }


def absorbing(d, path):
    """x_H2O + x_CO2 per cell; the closure species (N2) is not a field: 1 - the others."""
    fractions = {k: need(d, ("Y_" + k,), path) for k in MOLAR_MASS if "Y_" + k in d}
    closure = [k for k in MOLAR_MASS if k not in fractions]
    if len(closure) == 1:
        fractions[closure[0]] = 1.0 - sum(fractions.values())
    moles = {k: y / MOLAR_MASS[k] for k, y in fractions.items()}
    total = sum(moles.values())
    return (moles["H2O"] + moles["CO2"]) / total


def figure(out_dir, cold, hot):
    fig = plt.figure(figsize=(15.5, 7.6))
    grid_spec = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 1, 2.3], wspace=0.35)
    maps = []
    for run, label in ((cold, "no radiation"), (hot, "radiation")):
        path = os.path.join(run, "fields.vtkhdf")
        x, y, d = plane(path)
        maps.append((x, y, d, path, label))
    panels = (
        (0, "temperature (°C)", lambda d, p: need(d, ("temperature",), p) - 273.15, (300.0, 1700.0), True),
        (1, "temperature (°C)", lambda d, p: need(d, ("temperature",), p) - 273.15, (300.0, 1700.0), True),
        (1, "heat release (MW/m³)", lambda d, p: need(d, ("heat_release_rate",), p) / 1e6, (0.0, 0.5), False),
        (1, "x_H2O + x_CO2", absorbing, (0.0, 0.35), False),
    )
    for col, (which, cbar, value, lim, line) in enumerate(panels):
        x, y, d, path, label = maps[which]
        ax = fig.add_subplot(grid_spec[0, col])
        xs, ys, v = grid(x, y, value(d, path))
        m = ax.pcolormesh(xs, ys, v, cmap=RAINBOW, vmin=lim[0], vmax=lim[1], shading="nearest")
        if line:
            ax.contour(xs, ys, v, levels=[850.0], colors="white", linewidths=1.2)
        ax.set_aspect("equal")
        ax.set_xticks([0, 3, 6])
        ax.set_title(f"{cbar.split(' (')[0]}\n{label}", fontsize=10)
        if col == 0:
            ax.set_ylabel("height above the bed (m)")
        fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.06, fraction=0.04, label=cbar, extend="both")

    ax = fig.add_subplot(grid_spec[0, 4])
    rad = radiation_walls(hot)
    conv = convection(hot)
    conv_cold = convection(cold)
    colours = {"left": "#c53030", "right": "#2b6cb0"}
    for side in ("left", "right"):
        r = rad[side]
        ax.plot(r[:, 1] / 1e3, r[:, 0], color=colours[side], lw=2.0, label=f"{side} wall, radiation")
        if conv is not None:
            c = conv[side]
            ax.plot(c[:, 1] / 1e3, c[:, 0], color=colours[side], lw=1.2, ls="--", label=f"{side} wall, convection")
        if conv_cold is not None:
            c = conv_cold[side]
            ax.plot(c[:, 1] / 1e3, c[:, 0], color="#718096", lw=1.0, ls=":",
                    label="convection without radiation" if side == "left" else None)
    for h, name in ((3.0, "secondary air"), (8.0, "tertiary air")):
        ax.axhline(h, color="#a0aec0", lw=0.8)
        ax.text(0.98, h + 0.15, name, fontsize=8, color="#4a5568", ha="right", transform=ax.get_yaxis_transform())
    ax.set_xlabel("heat flux into the membrane wall (kW/m²)")
    ax.set_ylabel("height above the bed (m)")
    ax.set_ylim(0, 20)
    ax.set_xlim(left=0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title("membrane walls at 300 °C, emissivity 0.8", fontsize=10)
    fig.suptitle(
        "generic staged furnace freeboard, 6 x 20 m, reacting flows (EDM) with Monte Carlo radiation, "
        "WSGG of the local H2O and CO2 (white line: 850 °C)",
        fontsize=10,
    )
    out = os.path.join(out_dir, "furnace_reacting_radiation.png")
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    out_dir, cold, hot = sys.argv[1:]
    os.makedirs(out_dir, exist_ok=True)
    figure(out_dir, cold, hot)
    a, b = numbers(cold), numbers(hot)
    print(f"{'':36} {'no radiation':>14} {'radiation':>14}")
    for k in a:
        print(f"{k:36} {a[k]:14.4g} {b[k]:14.4g}")


if __name__ == "__main__":
    main()
