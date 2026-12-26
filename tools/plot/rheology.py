"""Viscosity laws, stage P1 (gallery entry 519).

rheology_slit_die.png: a melt pressed through a slit die, the viscosity, the
shear rate and the temperature rise by friction.
rheology_slit_profiles.png: slit flow of power-law fluids against the exact
profiles, the temperature by friction against the exact one and the errors
over the cell size.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.rheology OUT_DIR DIE THIN NEWTON THICK HEAT THIN_LEVELS HEAT_LEVELS

with the output directories of

    target/release/foehn flow examples/cases/flow/melt_slit_die.toml --out DIE
    target/release/foehn flow examples/cases/flow/power_law_slit.toml --out THIN \
        --set verification.levels=[1] --set output.vtkhdf=true
    ... --out NEWTON --set materials.thinning.rheology.index=1.0 --set analytic.index=1.0
    ... --out THICK --set materials.thinning.rheology.index=1.5 --set analytic.index=1.5
    target/release/foehn flow examples/cases/flow/power_law_slit_heating.toml --out HEAT \
        --set verification.levels=[1] --set output.vtkhdf=true
    target/release/foehn flow examples/cases/flow/power_law_slit.toml --out THIN_LEVELS
    target/release/foehn flow examples/cases/flow/power_law_slit_heating.toml --out HEAT_LEVELS
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm

from tools.plot.ice_water import outlines
from tools.plot.melting import case

STEEL = "#8d96a0"


def fields(run):
    path = os.path.join(run, "fields.vtkhdf")
    if not os.path.isfile(path):
        sys.exit(f"no fields.vtkhdf in {run}: run the case with --set output.vtkhdf=true")
    cells, data = outlines(path)
    return cells, data, np.array([c.mean(axis=0) for c in cells])


def need(data, name, run):
    if name not in data:
        sys.exit(f"no field `{name}` in {run}; it has: {', '.join(sorted(data))}")
    return np.asarray(data[name])


def die(out, run):
    cells, data, _ = fields(run)
    setup = case(run)
    wall = setup["boundary"]["lower_die"]["energy"]["temperature"]
    upper = setup["mesh"]["generate"]["upper"]
    rise = need(data, "temperature", run) - wall
    rows = [
        ("viscosity", need(data, "viscosity", run), "magma", "viscosity (Pa s)", True),
        ("shear rate", need(data, "shear_rate", run), "viridis", "shear rate (1/s)", True),
        ("friction heat", rise, "inferno", "temperature above the walls (K)", False),
    ]
    fig, axes = plt.subplots(len(rows), 1, figsize=(14.0, 9.4), constrained_layout=True)
    for ax, (title, values, colours, label, log) in zip(axes, rows):
        pc = PolyCollection(cells, array=values, cmap=colours, edgecolors="face", linewidths=0.15)
        if log:
            low = max(values.min(), values.max() * 1e-4)
            pc.set_norm(LogNorm(vmin=low, vmax=values.max()))
        else:
            pc.set_clim(0.0, values.max())
        ax.add_collection(pc)
        ax.set_facecolor(STEEL)
        ax.set_aspect("equal")
        ax.set_xlim(0.0, upper[0] * 1e3)
        ax.set_ylim(0.0, upper[1] * 1e3)
        ax.set_ylabel("y (mm)")
        ax.set_title(title, loc="left", fontsize=11)
        fig.colorbar(pc, ax=ax, label=label, pad=0.01, aspect=12)
    axes[-1].set_xlabel("x (mm)")
    path = os.path.join(out, "rheology_slit_die.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    return path


def law_of(run):
    setup = case(run)
    a = setup["analytic"] if "analytic" in setup else None
    r = next(iter(setup["materials"].values()))["rheology"]
    return r["consistency"], r["index"], a


def exact_speed(y, n, mean=1.0):
    return mean * (2 * n + 1) / (n + 1) * (1.0 - np.abs(2.0 * y - 1.0) ** ((n + 1) / n))


def errors(run):
    with open(os.path.join(run, "flow.json"), encoding="utf-8") as f:
        report = json.load(f)
    h, flow, heat = [], [], []
    for s in report["solves"]:
        h.append(1.0 / np.sqrt(s["cells"] / 2.0) if s["errors"] is None else s["errors"]["h"])
        if s["errors"] is not None:
            flow.append(s["errors"]["l2"])
        for q in s.get("scalars") or []:
            if q.get("l2") is not None:
                heat.append(q["l2"])
    return np.array(h), np.array(flow), np.array(heat)


def profiles(out, thin, newton, thick, heat, thin_levels, heat_levels):
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.6), constrained_layout=True)
    line = np.linspace(0.0, 1.0, 401)
    ax = axes[0]
    for run, colour in ((thin, "#c0392b"), (newton, "#2c3e50"), (thick, "#2471a3")):
        _, n, _ = law_of(run)
        _, data, centre = fields(run)
        keep = np.abs(centre[:, 0] - 1000.0) < 250.0
        ax.plot(exact_speed(line, n), line, color=colour, lw=1.4, label=f"n = {n:g}, exact")
        ax.plot(need(data, "velocity_x", run)[keep], centre[keep, 1] / 1e3, "o", ms=3.2, mfc="none",
                color=colour, label=f"n = {n:g}, cells")
    ax.set_xlabel("u / mean speed")
    ax.set_ylabel("y / H")
    ax.set_title("slit flow of power-law fluids", loc="left", fontsize=11)
    ax.legend(fontsize=8, loc="center left")
    ax = axes[1]
    k, n, _ = law_of(heat)
    setup = case(heat)
    cond = next(iter(setup["materials"].values()))["conductivity"]
    wall = setup["boundary"]["ymin"]["energy"]["temperature"]
    g = k * (4.0 * 1.0) ** n / 0.5 ** (n + 1)
    s = 1.0 / n
    exact = g ** (1 + s) / (k**s * cond * (s + 2) * (s + 3)) * (0.5 ** (s + 3) - np.abs(line - 0.5) ** (s + 3))
    _, data, centre = fields(heat)
    keep = np.abs(centre[:, 0] - 1000.0) < 40.0
    ax.plot(exact, line, color="#c0392b", lw=1.4, label="exact")
    ax.plot(need(data, "temperature", heat)[keep] - wall, centre[keep, 1] / 1e3, "o", ms=3.2, mfc="none",
            color="#c0392b", label="cells")
    ax.set_xlabel("temperature above the walls (K)")
    ax.set_ylabel("y / H")
    ax.set_title(f"heated by its own friction, n = {n:g}", loc="left", fontsize=11)
    ax.legend(fontsize=8)
    ax = axes[2]
    h, flow, _ = errors(thin_levels)
    ax.loglog(h[: len(flow)], flow, "o-", color="#2c3e50", label="velocity, n = 0.5 (relative)")
    hh, _, temp = errors(heat_levels)
    ax.loglog(hh[: len(temp)], temp, "s-", color="#c0392b", label="temperature (K)")
    ref = np.array([h.min(), h.max()])
    ax.loglog(ref, flow[0] * (ref / h[0]) ** 2 * 0.5, "k--", lw=0.8, label="second order")
    ax.set_xlabel("cell size / H")
    ax.set_ylabel("L2 error")
    ax.set_title("error over the cell size", loc="left", fontsize=11)
    ax.legend(fontsize=8)
    ax.grid(True, which="both", lw=0.3, alpha=0.5)
    path = os.path.join(out, "rheology_slit_profiles.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    return path


def main():
    if len(sys.argv) != 9:
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    print(die(out, sys.argv[2]))
    print(profiles(out, *sys.argv[3:9]))


if __name__ == "__main__":
    main()
