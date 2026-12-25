"""Crystallisation by cooling rate, stage P4 (gallery entry of the pull
request).

crystallisation_checks.png: the Avrami curve of a melt at a constant
temperature, the temperature of an insulated melt that crystallises, and
the crystallinity of a polypropylene cooled at constant rates, each against
its exact curve; the measured peaks of the cooling rates as marks.
mould_crystallisation.png: the crystallinity and the temperature in the
slit while the skin is crystalline and the core is not, and the
temperature and the crystallinity at the wall and in the middle over the
cycle (with a second MOULD directory: the same without the heat).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.crystallisation OUT_DIR ISOTHERMAL INSULATED MOULD[,MOULD_NO_HEAT] [COOLING ...]

with the output directories of

    target/release/foehn flow examples/cases/flow/crystallisation_isothermal.toml --out ISOTHERMAL
    target/release/foehn flow examples/cases/flow/crystallisation_insulated.toml --out INSULATED
    target/release/foehn flow examples/cases/flow/mould_crystallisation_slit.toml --out MOULD

and COOLING the outputs of crystallisation_cooling.toml at one cooling
rate each. MOULD may be `-`.
"""

import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.melting import case
from tools.plot.mould_filling import AIR, layer, need, table

R = 8.314462618
COLOURS = ("#1f77b4", "#d62728", "#2ca02c", "#9467bd")


def law(setup):
    """The crystallisation table of the phase that has one."""
    for phase in setup["vof"]["phase"]:
        if "crystallisation" in phase:
            return phase, phase["crystallisation"]
    sys.exit("no [[vof.phase]] of the case has a `crystallisation` table")


def rate(c, t):
    """K (1/s) of the table `c` at the temperature `t` (K), as
    crates/foehncraft-flow/src/crystallisation.rs has it."""
    if c.get("model", "hoffman_lauritzen") == "gaussian":
        x = (t - c["peak_temperature"]) / c["half_width"]
        return c["rate"] * math.exp(-4.0 * math.log(2.0) * x * x)
    t_inf, t_m = c["glass_temperature"] - 30.0, c["melting_temperature"]
    if not t_inf < t < t_m:
        return 0.0
    f = 2.0 * t / (t + t_m) if c.get("correction", True) else 1.0
    return c["rate"] * math.exp(
        c.get("undercooling_factor", 0.0) * (t_m - t)
        - c.get("activation_energy", 6270.0) / (R * (t - t_inf))
        - c["nucleation"] / (f * t * (t_m - t))
    )


def relative(c, theta):
    return -math.expm1(-(max(theta, 0.0) ** c["exponent"]))


def cooling_rate(setup):
    """The cooling rate (K/s) of crystallisation_cooling.toml: its heat
    sink over ρ c_p of the phase."""
    phase, _ = law(setup)
    return -setup["energy"]["source"] / (phase["density"] * phase["specific_heat"])


def ramp(c, start, q, end, parts=20000):
    """Temperatures from `start` down to `end` (K) at the cooling rate `q`
    (K/s) and the relative crystallinity there, by quadrature."""
    temps = np.linspace(start, end, parts + 1)
    k = np.array([rate(c, t) for t in temps])
    theta = np.concatenate(([0.0], np.cumsum(0.5 * (k[1:] + k[:-1])))) * (
        (start - end) / parts / q
    )
    return temps, np.array([relative(c, x) for x in theta])


def peak(temps, chi):
    """The temperature at which the crystallinity changes fastest."""
    slope = np.abs(np.gradient(chi, temps))
    return float(temps[int(np.argmax(slope))])


def measured_peak(q):
    """The peak temperature (K) of a polypropylene cooled at `q` (K/s):
    the fit of calorimeter peaks from 2 to 6000 K/min at ambient pressure
    in Polymers 12 (2020) 1515, eq. 19 (PP 505P)."""
    return 273.15 + 122.73 - 5.76 * math.log(60.0 * q)


def insulated(c, phase, start, dt, steps):
    """Time, temperature and crystallinity of an insulated melt, the ODE in
    small steps."""
    rise = c.get("ultimate", 1.0) * c.get("heat", 0.0) / phase["specific_heat"]
    t, theta, sub = start, 0.0, 20
    out = [(0.0, t, 0.0)]
    for n in range(1, steps + 1):
        for _ in range(sub):
            more = theta + rate(c, t) * dt / sub
            t += rise * (relative(c, more) - relative(c, theta))
            theta = more
        out.append((n * dt, t, relative(c, theta)))
    return np.array(out)


def checks(out, iso, ins, cooled):
    fig, (left, middle, right) = plt.subplots(
        1, 3, figsize=(18.0, 5.6), constrained_layout=True
    )
    # the Avrami curve
    setup = case(iso)
    _, c = law(setup)
    trace = table(iso, "probes.csv")
    k = rate(c, setup["energy"]["initial"])
    exact = [relative(c, k * t) for t in trace["time"]]
    left.plot(trace["time"], exact, color="0.6", lw=5.0, label="1 − exp(−(K t)³)")
    left.plot(
        trace["time"],
        trace["centre_crystallinity"],
        color=COLOURS[0],
        lw=1.6,
        label="the run",
    )
    left.set_xlabel("time (s)")
    left.set_ylabel("relative crystallinity")
    left.set_title(f"at {setup['energy']['initial']:g} K: the Avrami curve")
    left.legend(frameon=False, loc="lower right")
    # the insulated melt
    setup = case(ins)
    phase, c = law(setup)
    trace = table(ins, "probes.csv")
    step = setup["time"]["time_step"]
    ode = insulated(c, phase, setup["energy"]["initial"], step, len(trace["time"]))
    middle.plot(ode[:, 0], ode[:, 1], color="0.6", lw=5.0, label="the exact balance")
    middle.plot(
        trace["time"], trace["centre_T"], color=COLOURS[1], lw=1.6, label="the run"
    )
    middle.set_xlabel("time (s)")
    middle.set_ylabel("temperature (K)")
    middle.set_title("insulated: the melt warms by X∞ ΔH / c_p")
    middle.legend(frameon=False, loc="lower right")
    # the cooling rates
    shades = plt.get_cmap("plasma")(np.linspace(0.1, 0.8, max(len(cooled), 1)))
    ordered = sorted(cooled, key=lambda r: cooling_rate(case(r)))
    for run, shade in zip(ordered, shades, strict=False):
        setup = case(run)
        _, c = law(setup)
        q = cooling_rate(setup)
        trace = table(run, "probes.csv")
        temps, chi = ramp(c, setup["energy"]["initial"], q, trace["centre_T"][-1])
        right.plot(temps - 273.15, chi, color="0.6", lw=5.0)
        right.plot(
            trace["centre_T"] - 273.15,
            trace["centre_crystallinity"],
            color=shade,
            lw=1.6,
            label=f"{60.0 * q:g} K/min",
        )
        right.plot(
            [measured_peak(q) - 273.15],
            [0.5],
            marker="v",
            color=shade,
            ms=11,
            mec="k",
            ls="none",
        )
    right.plot([], [], color="0.6", lw=5.0, label="the model by quadrature")
    right.plot(
        [], [], marker="v", color="w", mec="k", ms=11, ls="none", label="measured peak"
    )
    right.set_xlabel("temperature (°C)")
    right.set_ylabel("relative crystallinity")
    right.set_title("a polypropylene cooled at constant rates")
    right.legend(frameon=False, loc="center left")
    for ax in (left, middle, right):
        ax.grid(alpha=0.25)
    fig.savefig(os.path.join(out, "crystallisation_checks.png"), dpi=58)
    plt.close(fig)


def frames(run):
    """The frames of a run: (time, file name)."""
    with open(os.path.join(run, "series.json"), encoding="utf-8") as f:
        entries = json.load(f)["entries"]
    return [(e["time"], e["files"]["fields"]) for e in entries]


def mould(out, run, plain=None, at=4.6):
    setup = case(run)
    upper = setup["mesh"]["generate"]["upper"]
    time, name = min(frames(run), key=lambda e: abs(e[0] - at))
    cells, data, _ = layer(run, name)
    melt = need(data, "volume_fraction", run) >= 0.5
    fig, (top, second, bottom) = plt.subplots(
        3, 1, figsize=(14.0, 10.5), constrained_layout=True, height_ratios=[1, 1, 2.6]
    )
    for ax, field, cmap, label, title in (
        (
            top,
            need(data, "crystallinity", run),
            "viridis",
            "mass share of crystal",
            f"crystallinity at {time:.1f} s: the skin has set, the core is melt",
        ),
        (
            second,
            need(data, "temperature", run) - 273.15,
            "inferno",
            "°C",
            f"temperature at {time:.1f} s",
        ),
    ):
        pc = PolyCollection(
            [c for c, m in zip(cells, melt, strict=True) if m],
            array=field[melt],
            cmap=cmap,
            edgecolors="face",
            linewidths=0.15,
        )
        ax.add_collection(pc)
        ax.set_facecolor(AIR)
        ax.set_xlim(0.0, 1e3 * upper[0])
        ax.set_ylim(0.0, 1e3 * upper[1])
        ax.set_aspect(3.0)
        ax.set_ylabel("y (mm)")
        ax.set_title(title + ", height drawn three times")
        fig.colorbar(pc, ax=ax, label=label, pad=0.01, fraction=0.03)
    second.set_xlabel("x (mm)")
    trace = table(run, "probes.csv")
    twin = bottom.twinx()
    for place, colour in (("skin", COLOURS[0]), ("core", COLOURS[1])):
        bottom.plot(
            trace["time"],
            trace[f"{place}_T"] - 273.15,
            color=colour,
            lw=1.8,
            label=f"{place}: temperature",
        )
        twin.plot(
            trace["time"],
            trace[f"{place}_crystallinity"],
            color=colour,
            lw=1.4,
            ls="--",
            label=f"{place}: crystallinity",
        )
    if plain:
        other = table(plain, "probes.csv")
        bottom.plot(
            other["time"],
            other["core_T"] - 273.15,
            color="0.5",
            lw=1.2,
            label="core: temperature without the heat of crystallisation",
        )
        twin.plot(
            other["time"],
            other["core_crystallinity"],
            color="0.5",
            lw=1.0,
            ls="--",
        )
    bottom.set_xlabel("time (s)")
    bottom.set_ylabel("temperature (°C)")
    twin.set_ylabel("mass share of crystal (dashed)")
    bottom.set_xlim(0.0, trace["time"][-1])
    bottom.set_ylim(40.0, 300.0)
    twin.set_ylim(-0.02, 0.68)
    bottom.grid(alpha=0.25)
    bottom.legend(frameon=False, loc="upper center", ncol=3)
    bottom.set_title("at the wall and in the middle, half way down the slit")
    fig.savefig(os.path.join(out, "mould_crystallisation.png"), dpi=58)
    plt.close(fig)


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    out, iso, ins, moulds = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    checks(out, iso, ins, sys.argv[5:])
    if moulds != "-":
        mould(out, *moulds.split(",")[:2])


if __name__ == "__main__":
    main()
