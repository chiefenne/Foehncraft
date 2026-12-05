"""Carbon dioxide as a real gas in the all-speed compressible form, against
the exact solutions of its equation of state (step 33, stage AS4b, check
V15 (c)).

real_gas_nozzle_fields.png: the Mach number, the compressibility factor
Z = p/(rho R T) and the temperature of the plane CO2 nozzle (drawn
mirrored at its axis and about four times higher than it is).

real_gas_profiles.png: the shock tube at 1 ms (density and temperature)
and the one-row nozzle (density and pressure) against the exact
solutions of the real gas (black) and of an ideal gas with the same heat
capacities (grey, dashed): what the equation of state changes.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.real_gas OUT_DIR PLANE_RUN TUBE_RUN NOZZLE_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/real_gas_nozzle_plane_co2.toml --out output/rg_plane
    target/release/foehn flow examples/cases/flow/real_gas_shock_tube_co2.toml --out output/rg_tube
    target/release/foehn flow examples/cases/flow/real_gas_nozzle_co2.toml --out output/rg_nozzle
"""

import os
import sys

import matplotlib
import tomllib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot import nozzle_exact as ideal_nozzle
from tools.plot import real_gas_exact as rg
from tools.plot import shock_tube_exact as ideal_tube
from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

POINTS = "#d62728"
LENGTH_UNIT = 0.1


def case_of(run):
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        return tomllib.load(f)


def field(run, names):
    """The cell quadrilaterals and the named cell fields of a run."""
    path = os.path.join(run, "fields.vtkhdf")
    quads, _, d = read(path)
    for n in names:
        if n not in d:
            sys.exit(f"{path} has no field `{n}`; it has: {', '.join(sorted(d))}")
    return quads, d


def fields_picture(out, run):
    quads, d = field(run, ["mach", "compressibility_factor", "temperature"])
    upper = quads[:, :, :2] * 1000.0
    lower = upper * np.array([1.0, -1.0])
    both = np.concatenate([upper, lower])
    panels = [
        (d["mach"], "Mach number"),
        (d["compressibility_factor"], "compressibility factor Z = p/(ρ R T)"),
        (d["temperature"], "temperature (K)"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(13.0, 8.4), sharex=True, constrained_layout=True)
    half = upper[:, :, 1].max()
    for ax, (v, label) in zip(axes, panels):
        pc = PolyCollection(both, array=np.concatenate([v, v]), cmap=RAINBOW, edgecolors="face", linewidths=0.2)
        ax.add_collection(pc)
        fig.colorbar(pc, ax=ax, label=label, pad=0.01)
        ax.set_xlim(0.0, 1000.0 * 3.0 * LENGTH_UNIT)
        ax.set_ylim(-half, half)
        ax.set_aspect("auto")
        ax.set_ylabel("y (mm), stretched")
    axes[-1].set_xlabel("x (mm)")
    axes[0].set_title(
        "CO₂ as a real gas (Peng-Robinson) through a plane nozzle from 100 bar and 500 K against 69 bar: "
        "7 % denser than an ideal gas at the throat, a normal shock behind it",
        fontsize=11,
    )
    fig.savefig(os.path.join(out, "real_gas_nozzle_fields.png"), dpi=100)
    plt.close(fig)


def tube_panels(axes, run):
    case = case_of(run)
    gas = rg.gas_of_case(case)
    a = case["analytic"]
    left, right = (a["left_pressure"], a["left_temperature"]), (a["right_pressure"], a["right_temperature"])
    tube = rg.ShockTube(gas, left, right, a.get("position", 0.5))
    t_end, rows = rg.read_line(run)
    x = np.array([r["x"] for r in rows])
    rho = np.array([gas.state(r["p"], r["T"])["rho"] for r in rows])
    temp = np.array([r["T"] for r in rows])
    xe = np.linspace(0.0, 1.0, 801)
    exact = np.array([tube.at(v, t_end) for v in xe])
    # an ideal gas with the same c_p: rho = p/(R T)
    r_gas, g = gas.r, gas.cp_ig / (gas.cp_ig - gas.r)
    il = (left[0] / (r_gas * left[1]), 0.0, left[0])
    ir = (right[0] / (r_gas * right[1]), 0.0, right[0])
    ideal = np.array([ideal_tube.sample(il, ir, g, (v - tube.x0) / t_end) for v in xe])
    ideal_t = ideal[:, 2] / (ideal[:, 0] * r_gas)
    for ax, values, ex, ie, name in [
        (axes[0], rho, exact[:, 0], ideal[:, 0], "density (kg/m³)"),
        (axes[1], temp, exact[:, 3], ideal_t, "temperature (K)"),
    ]:
        ax.plot(xe, ie, color="0.55", linewidth=1.0, linestyle="--", label="exact, ideal gas")
        ax.plot(xe, ex, color="k", linewidth=1.0, label="exact, Peng-Robinson")
        ax.plot(x[::3], values[::3], "o", color=POINTS, markersize=3.0, label="Foehncraft, 400 cells")
        ax.set_xlim(0.0, 1.0)
        ax.set_xlabel("x (m)")
        ax.set_ylabel(name)
        ax.grid(True, linewidth=0.4, alpha=0.5)
    axes[0].set_title(f"Shock tube, CO₂ 100 bar 420 K | 20 bar 320 K, t = {1000.0 * t_end:.1f} ms", fontsize=11)
    axes[1].set_title("Temperature in the tube", fontsize=11)
    axes[0].legend(frameon=False, loc="upper right")


def nozzle_panels(axes, run):
    case = case_of(run)
    gas = rg.gas_of_case(case)
    p_op = case["fluid"]["operating_pressure"]
    gauge = case["fluid"].get("pressure_values") == "gauge"
    inlet, outlet = case["boundary"]["inlet"], case["boundary"]["outlet"]
    p0 = inlet["total_pressure"] + (p_op if gauge else 0.0)
    back = outlet["pressure"] + (p_op if gauge else 0.0)
    noz = rg.Nozzle(gas, p0, inlet["total_temperature"], back)
    _, rows = rg.read_line(run)
    x = np.array([r["x"] / LENGTH_UNIT for r in rows])
    rho = np.array([gas.state(r["p"], r["T"])["rho"] for r in rows])
    p = np.array([r["p"] / p0 for r in rows])
    xe = np.linspace(0.0, 3.0, 601)
    exact = [noz.at(v) for v in xe]
    # an ideal gas with the same c_p from the same total state: the
    # temperature from the Mach number, rho = p/(R T)
    t0, g = inlet["total_temperature"], gas.cp_ig / (gas.cp_ig - gas.r)
    ideal = np.array([ideal_nozzle.state(v, back / p0, g) for v in xe])
    ideal_rho = ideal[:, 1] * p0 / (gas.r * t0 / (1.0 + 0.5 * (g - 1.0) * ideal[:, 0] ** 2))
    for ax, values, ex, ie, name in [
        (axes[0], rho, [s["rho"] for s in exact], ideal_rho, "density (kg/m³)"),
        (axes[1], p, [s["p"] / p0 for s in exact], ideal[:, 1], "pressure / total pressure of the inlet"),
    ]:
        ax.plot(xe, ie, color="0.55", linewidth=1.0, linestyle="--", label="exact, ideal gas")
        ax.plot(xe, ex, color="k", linewidth=1.0, label="exact, Peng-Robinson")
        ax.plot(x[::2], values[::2], "o", color=POINTS, markersize=3.0, label="Foehncraft, 120 cells")
        ax.set_xlim(0.0, 3.0)
        ax.set_ylim(0.0, None)
        ax.set_xlabel("x / l")
        ax.set_ylabel(name)
        ax.grid(True, linewidth=0.4, alpha=0.5)
    axes[0].set_title(
        f"Nozzle, CO₂ from 100 bar 500 K against {back / 1e5:.0f} bar: density", fontsize=11
    )
    axes[1].set_title("Pressure along the nozzle (nearly the same for both gases)", fontsize=11)
    axes[0].legend(frameon=False, loc="upper right")


def profiles_picture(out, tube_run, nozzle_run):
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.0), constrained_layout=True)
    tube_panels(axes[0], tube_run)
    nozzle_panels(axes[1], nozzle_run)
    fig.savefig(os.path.join(out, "real_gas_profiles.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, plane, tube, nozzle = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    fields_picture(out, plane)
    profiles_picture(out, tube, nozzle)


if __name__ == "__main__":
    main()
