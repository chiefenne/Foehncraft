"""The reacting afterburner: pictures, heat balance and thrust (step 33).

afterburner_lit.png: the engine with its plume, temperature above the axis
and Mach number below it.
afterburner_pipe.png: the jet pipe and the nozzle alone: temperature,
fuel, and the oxygen that is left, lit above and unlit below the axis.
afterburner_axis.png: mean total temperature, mean Mach number and released
share of the heat of the fuel along the pipe.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.afterburner OUT_DIR LIT_RUN UNLIT_RUN

with the output directories of examples/cases/flow/afterburner.toml and
afterburner_unlit.toml.

`python3 -m tools.plot.afterburner --check LIT_RUN UNLIT_RUN` prints the
numbers: mass flows, carbon, released heat, total temperature at the exit
of the nozzle, and the thrust.
"""

import math
import os
import sys
from itertools import pairwise

import numpy as np
import tomllib

R_GAS = 8.314462618
P_AIR, U_AIR, WEDGE = 22600.0, 236.0, 2.0
R_PIPE, X_IN, X_END = 0.40, -2.40, -0.02
MOLAR = {"CH4": 16.043e-3, "O2": 31.998e-3, "CO": 28.010e-3, "CO2": 44.009e-3, "H2O": 18.015e-3, "AR": 39.948e-3, "N2": 28.014e-3}
SPECIES = os.path.join(
    os.path.dirname(__file__), "..", "..", "crates", "foehncraft-flow", "data", "species-gri30.toml"
)
CARBON = {"CH4": 1, "CO": 1, "CO2": 1}


def read(run):
    """(faces of the cells on one plane of the wedge (n, 4, 2) in (x, radius), fields)."""
    import h5py

    from tools.plot.vtkhdf import internal

    path = os.path.join(run, "fields.vtkhdf")
    with h5py.File(path, "r") as f:
        g = internal(f)
        points, nodes, offsets = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    for name in ("temperature", "mach", "density", "pressure", "Y_CH4", "Y_O2", "Y_CO", "Y_CO2", "Y_H2O", "Y_AR"):
        if name not in data:
            sys.exit(f"{path} has no field '{name}'; it has: {', '.join(sorted(data))}")
    quads = np.empty((len(offsets) - 1, 4, 2))
    for i, (a, b) in enumerate(pairwise(offsets)):
        p = points[nodes[a:b]]
        # four nodes of a hexahedron, two of a prism on the axis and two on the plane
        p = p[np.argsort(p[:, 2], kind="stable")[:4]]
        p = np.column_stack([p[:, 0], np.hypot(p[:, 1], p[:, 2])])
        c = p - p.mean(axis=0)
        quads[i] = p[np.argsort(np.arctan2(c[:, 1], c[:, 0]))]
    return quads, data


def thermo():
    """NASA-7 records (temperature of the middle, low and high coefficients) of the species."""
    with open(SPECIES, "rb") as f:
        species = tomllib.load(f)["species"]
    return {s: (species[s]["temperature"][1], *map(np.array, species[s]["coefficients"])) for s in MOLAR}


def total_temperature(y, t, u, data):
    """The temperature at which the gas of composition `y` (mass fractions) comes to rest."""

    def cp_h(at):
        cp = h = 0.0
        for name, (middle, low, high) in data.items():
            a = np.where(np.asarray(at)[:, None] < middle, low, high)
            powers = at[:, None] ** np.arange(5)
            r = y[name] * R_GAS / MOLAR[name]
            cp = cp + r * (a[:, :5] * powers).sum(axis=1)
            h = h + r * ((a[:, :5] * powers / np.arange(1, 6)).sum(axis=1) * at + a[:, 5])
        return cp, h

    cp, h = cp_h(t)
    rest, t0 = h + 0.5 * u**2, t + 0.5 * u**2 / cp
    for _ in range(20):
        cp, h = cp_h(t0)
        t0 = t0 - (h - rest) / cp
    return t0


def sections(quads, d):
    """The mass-weighted means over the cross-sections of the pipe and the nozzle (one full engine).

    x, mass flow (kg/s), flow of each species (kg/s), mean total temperature (K), mean Mach number,
    total enthalpy flow (W), momentum flow plus excess pressure (N)."""
    c = quads.mean(axis=1)
    inside = (c[:, 0] > X_IN) & (c[:, 0] < 0.0)
    order = np.flatnonzero(inside)[np.argsort(c[inside, 0], kind="stable")]
    data = thermo()
    out = []
    for k in np.split(order, np.flatnonzero(np.diff(c[order, 0]) > 1e-5) + 1):
        x = c[k, 0].mean()
        # the height of the middle of the cell: the lines of the mesh are inclined
        q = quads[k]
        x_mid = q[:, :, 0].mean(axis=1, keepdims=True)
        left = np.where(q[:, :, 0] < x_mid, q[:, :, 1], np.nan)
        right = np.where(q[:, :, 0] > x_mid, q[:, :, 1], np.nan)
        lo = 0.5 * (np.nanmin(left, axis=1) + np.nanmin(right, axis=1))
        hi = 0.5 * (np.nanmax(left, axis=1) + np.nanmax(right, axis=1))
        area = math.pi * (hi**2 - lo**2)
        rho, u, t, m = d["density"][k], d["velocity_x"][k], d["temperature"][k], d["mach"][k]
        flow = rho * u * area
        y = {s: d["Y_" + s][k] for s in MOLAR if s != "N2"}
        y["N2"] = 1.0 - sum(y.values())
        t0 = total_temperature(y, t, np.hypot(u, d["velocity_y"][k]), data)
        total = flow.sum()
        out.append(
            {
                "x": float(x),
                "flow": total,
                "species": {s: float((flow * d["Y_" + s][k]).sum()) for s in ("CH4", "O2", "CO", "CO2", "H2O", "AR")},
                "t0": float((flow * t0).sum() / total),
                "mach": float((flow * m).sum() / total),
                "enthalpy": float((flow * d["total_enthalpy"][k]).sum()),
                "thrust": float((flow * u + (d["pressure"][k] - P_AIR) * area).sum()),
            }
        )
    return out


#: the fuel of the whole engine (kg/s), and its lower heating value (J/kg)
FUEL, HEATING = 0.0133 * 360.0 / WEDGE, 802.3e3 / MOLAR["CH4"]

#: the heat of CH4 to CO2 and steam, and of CO to CO2 (J/mol)
HEAT_CH4, HEAT_CO = 802.3e3, 283.0e3


def released(row):
    """The heat (W) of the reactions up to a cross-section, from the fuel and the CO that are left."""
    s = row["species"]
    return (FUEL - s["CH4"]) / MOLAR["CH4"] * HEAT_CH4 - s["CO"] / MOLAR["CO"] * HEAT_CO


def numbers(run, lit):
    """Mass flow, total temperature, thrust and heat of one run; with fuel (`lit`) its balances as well."""
    rows = sections(*read(run))
    first, end = rows[2], rows[-1]
    out = {
        "mass flow (kg/s)": end["flow"],
        "total temperature at the exit (K)": end["t0"],
        "thrust (kN)": end["thrust"] / 1e3,
        "thrust per mass flow (N s/kg)": end["thrust"] / end["flow"],
        "heat of the gas (MW)": (end["enthalpy"] - first["enthalpy"]) / 1e6,
    }
    if lit:
        s = end["species"]
        carbon = sum(CARBON[k] * s[k] / MOLAR[k] for k in CARBON)
        given = FUEL / MOLAR["CH4"] + 0.0394 * (end["flow"] - FUEL) / MOLAR["CO2"]
        heat = released(end)
        out |= {
            "share of the fuel's heat released": heat / (FUEL * HEATING),
            "share of the fuel left": s["CH4"] / FUEL,
            "share of its carbon left as CO": s["CO"] / MOLAR["CO"] / (FUEL / MOLAR["CH4"]),
            "carbon at the exit over that given": carbon / given,
            "heat of the gas over that of the reactions": (end["enthalpy"] - first["enthalpy"]) / heat,
        }
    return out


def main():
    if len(sys.argv) == 4 and sys.argv[1] == "--check":
        for name, run in zip(("lit", "unlit"), sys.argv[2:]):
            print(name)
            for k, v in numbers(run, name == "lit").items():
                print(f"  {k:44} {v:.4f}")
        return
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize

    from tools.plot.colormaps import RAINBOW, SECOND

    out = sys.argv[1]
    runs = [read(run) for run in sys.argv[2:]]

    def half(ax, quads, values, side, norm, cmap, box):
        c = quads.mean(axis=1)
        k = (c[:, 0] > box[0] - 0.1) & (c[:, 0] < box[1] + 0.1) & (c[:, 1] < box[2] + 0.1)
        q = quads[k].copy()
        q[:, :, 1] *= side
        pc = PolyCollection(q, array=values[k], cmap=cmap, norm=norm, edgecolors="face", linewidths=0.2, antialiased=False)
        ax.add_collection(pc)
        ax.set_xlim(box[0], box[1])
        ax.set_ylim(-box[2], box[2])
        ax.set_aspect("equal")
        ax.set_facecolor("0.25")
        return pc

    paths = []
    quads, d = runs[0]
    fig, ax = plt.subplots(figsize=(11.0, 4.4), constrained_layout=True)
    box = (-2.4, 5.5, 1.15)
    hot = half(ax, quads, d["temperature"], 1, Normalize(200, 2200), RAINBOW, box)
    fast = half(ax, quads, d["mach"], -1, Normalize(0, 3.5), SECOND, box)
    ax.set_xlabel("distance from the nozzle exit (m)")
    ax.set_ylabel("radius (m)")
    fig.colorbar(hot, ax=ax, label="temperature (K), above the axis", shrink=0.9, pad=0.01)
    fig.colorbar(fast, ax=ax, label="Mach number, below the axis", shrink=0.9, pad=0.01)
    paths.append(os.path.join(out, "afterburner_lit.png"))
    fig.savefig(paths[-1], dpi=140)

    fig, axes = plt.subplots(3, 1, figsize=(9.0, 9.6), sharex=True, constrained_layout=True)
    box = (-2.4, 0.3, 0.42)
    for ax, field, top, label, cmap in zip(
        axes,
        ("temperature", "Y_CH4", "Y_O2"),
        (2200.0, 0.12, 0.232),
        ("temperature (K)", "mass fraction of the fuel (CH$_4$)", "mass fraction of oxygen"),
        (RAINBOW, SECOND, SECOND),
    ):
        norm = Normalize(200.0 if field == "temperature" else 0.0, top)
        pc = half(ax, quads, d[field], 1, norm, cmap, box)
        half(ax, runs[1][0], runs[1][1][field], -1, norm, cmap, box)
        fig.colorbar(pc, ax=ax, label=label, shrink=0.9, pad=0.01)
        ax.set_ylabel("unlit      radius (m)      lit")
    axes[-1].set_xlabel("distance from the nozzle exit (m)")
    paths.append(os.path.join(out, "afterburner_pipe.png"))
    fig.savefig(paths[-1], dpi=140)

    fig, axes = plt.subplots(1, 3, figsize=(10.6, 3.4), constrained_layout=True)
    for (q, v), name, color in zip(runs, ("lit", "unlit"), ("#b2182b", "#2166ac")):
        rows = sections(q, v)
        x = [r["x"] for r in rows]
        axes[0].plot(x, [r["t0"] for r in rows], color=color, label=name)
        axes[1].plot(x, [r["mach"] for r in rows], color=color, label=name)
        if name == "lit":
            behind = [r for r in rows if r["x"] > -1.9]
            axes[2].plot([r["x"] for r in behind], [100.0 * released(r) / (FUEL * HEATING) for r in behind], color=color)
    for ax, label in zip(axes, ("mean total temperature (K)", "mean Mach number", "released share of the fuel's heat (%)")):
        ax.set_xlabel("distance from the nozzle exit (m)")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    axes[0].legend(frameon=False)
    axes[2].set_ylim(0.0, 100.0)
    paths.append(os.path.join(out, "afterburner_axis.png"))
    fig.savefig(paths[-1], dpi=140)
    print("\n".join(paths))


if __name__ == "__main__":
    main()
