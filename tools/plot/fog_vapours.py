"""Fog of other vapours and fog in a reacting gas (fog track C11; gallery
and recipe `fog-vapours`).

fog_heptane_nozzle.png: argon with 1.46 % n-heptane in a small Laval
nozzle (fog_heptane_nozzle.toml), mirrored about its axis: temperature,
saturation ratio of the vapour, nucleation (droplets per cm³) and fog
liquid; along the axis the temperature with and without condensation, and
the droplets per cm³ against the measurement of Ogunronbi, Sepehri, Chen
and Wyslouzil (2018), J. Chem. Phys. 148, 144312, table I.

fog_hydrogen_exhaust.png: the hot exhaust of a lean hydrogen burner that
burns on in cold air (fog_hydrogen_exhaust.toml), mirrored about its axis:
temperature, heat release, saturation ratio of the water, fog liquid.

fog_mixing_line.png: the vapour pressure of the water of every cell of
that plume, without fog, over its temperature, on the exact mixing line of
Schmidt (1941) and Appleman (1953), for air at -35 °C and at -20 °C, with
the saturation curve of supercooled water.

    pip install matplotlib h5py numpy
    C=examples/cases/flow
    target/ci/foehn flow $C/fog_heptane_nozzle.toml --out output/heptane
    target/ci/foehn flow $C/fog_heptane_nozzle.toml --out output/heptane_dry --set fog.nucleation=none
    target/ci/foehn flow $C/fog_hydrogen_exhaust.toml --out output/exhaust
    (the runs without nuclei and in warmer air: tools/check/fog_vapours.py)
    python3 -m tools.plot.fog_vapours OUT_DIR output/heptane output/heptane_dry output/exhaust \\
        output/exhaust_clear output/exhaust_warm
"""
import os
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.fog_fields import cells, field
from tools.plot.fog_nozzles import number, p_sat, panel

R = 8.314462618
P0 = 101325.0
DATA = Path(__file__).resolve().parents[2] / "crates/foehncraft-flow/data/species-gri30.toml"
#: The measured state of Ogunronbi et al. (2018), table I, the row with
#: 440.1 Pa of n-heptane at the inlet: temperature (K), vapour pressure (Pa)
#: at the peak of the nucleation, its duration (s), the droplets per cm³
#: in the beam 7 cm behind the throat, the density of the gas in the
#: nucleation zone over that in the beam
MEASURED = {"t": 165.08, "p_v": 83.58, "dt": 7.82e-6, "n": 7.92e11, "rho": 1.91, "x_beam": 0.07}


# --- the mixing line ------------------------------------------------------


class Line:
    """Adiabatic mixing of the burnt exhaust with the air, from the NASA
    records of the species database: all the heat stays in the gas and
    every species and the heat spread alike (Lewis number 1)."""

    NAMES = ("H2", "O2", "H2O", "N2")

    def __init__(self, t_air, humidity, phi=0.3):
        with open(DATA, "rb") as f:
            self.sp = tomllib.load(f)["species"]
        self.m = {n: self.sp[n]["molar_mass"] for n in self.NAMES}
        self.t_air = t_air
        x = humidity * float(p_sat(t_air)) / P0
        dry = 0.21 * self.m["O2"] + 0.79 * self.m["N2"]
        w, d = x * self.m["H2O"], (1.0 - x) * dry
        y = w / (w + d)
        o2 = 0.21 * self.m["O2"] / dry
        self.air = {"H2": 0.0, "O2": (1 - y) * o2, "H2O": y, "N2": (1 - y) * (1 - o2)}
        f = phi * self.air["O2"] * 2.0 * self.m["H2"] / self.m["O2"]
        self.fuel = f / (1.0 + f)
        self.fresh = {k: (1 - self.fuel) * v for k, v in self.air.items()}
        self.fresh["H2"] = self.fuel
        self.h_fresh = self.enthalpy(self.fresh, t_air)

    def enthalpy(self, y, t):
        total = 0.0
        for n, v in y.items():
            r = self.sp[n]
            lo, mid, _ = r["temperature"]
            a = r["coefficients"][0 if max(t, lo) <= mid else 1]
            te = max(t, lo)
            h = sum(a[k] * te ** (k + 1) / (k + 1) for k in range(5)) + a[5]
            cp = sum(a[k] * te**k for k in range(5))
            total += v * (h + cp * (t - te)) * R / r["molar_mass"]
        return total

    def temperature(self, y, h):
        lo, hi = 150.0, 3500.0
        for _ in range(60):
            t = 0.5 * (lo + hi)
            lo, hi = (t, hi) if self.enthalpy(y, t) < h else (lo, t)
        return 0.5 * (lo + hi)

    def burnt(self, share):
        """The exhaust with `share` of its hydrogen burnt: (mass
        fractions, temperature)."""
        y = dict(self.fresh)
        b = share * self.fuel
        y["H2"] -= b
        y["O2"] -= 0.5 * b * self.m["O2"] / self.m["H2"]
        y["H2O"] += b * self.m["H2O"] / self.m["H2"]
        return y, self.temperature(y, self.h_fresh)

    def curve(self, n=300):
        """(T, p_v) of the mixtures of the burnt exhaust with the air."""
        e, _ = self.burnt(1.0)
        h_air = self.enthalpy(self.air, self.t_air)
        t, p = [], []
        for x in np.geomspace(1e-4, 1.0, n):
            y = {k: (1 - x) * self.air[k] + x * e[k] for k in e}
            t.append(self.temperature(y, (1 - x) * h_air + x * self.h_fresh))
            moles = sum(v / self.m[k] for k, v in y.items())
            p.append(P0 * y["H2O"] / self.m["H2O"] / moles)
        return np.array(t), np.array(p)

    def highest(self):
        """The highest saturation ratio on the line."""
        t, p = self.curve()
        cold = t < 600.0
        return float((p[cold] / p_sat(t[cold])).max())


def vapour_pressure(d):
    """The vapour pressure of the water in the cells (Pa)."""
    v, o, h, l = (field(d, k) for k in ("Y_H2O", "Y_O2", "Y_H2", "Y_H2O_L"))
    m = {"H2": 2.01588e-3, "O2": 31.9988e-3, "H2O": 18.01528e-3, "N2": 28.0134e-3}
    n = v / m["H2O"] + o / m["O2"] + h / m["H2"] + (1.0 - v - o - h - l) / m["N2"]
    return P0 * v / m["H2O"] / n


def far_saturation(run, x0=0.1):
    """The highest saturation ratio of the plume behind x0 (m)."""
    cen, d = cells(run)
    s = field(d, "fog_saturation")
    return float(s[cen[:, 0] > x0].max())


# --- the nozzle -----------------------------------------------------------


def nozzle_axis(run):
    """Along the axis: x, T, S, p_v, droplets per cm³, density."""
    cen, d = cells(run)
    low = {}
    for i, (x, y) in enumerate(cen[:, :2]):
        k = round(x, 7)
        if k not in low or y < cen[low[k], 1]:
            low[k] = i
    i = np.array([low[k] for k in sorted(low)])
    rho = field(d, "density")
    y = field(d, "Y_NC7H16")
    liquid = field(d, "Y_NC7H16_L")
    m_v, m_ar = 0.100202, 0.039948
    x_v = (y / m_v) / (y / m_v + (1.0 - y - liquid) / m_ar)
    return {
        "x": cen[i, 0],
        "t": field(d, "temperature")[i],
        "s": field(d, "fog_saturation")[i],
        "p_v": (x_v * field(d, "pressure"))[i],
        "n": (number(d, rho) * 1e-6)[i],
        "rho": rho[i],
        "u": field(d, "velocity_x")[i],
        "liquid": liquid[i],
    }


def nucleation_zone(run):
    """Of the axis: the state where the droplets form fastest, the time the
    gas needs through the zone (the droplets over the highest rate, as the
    measurement), and the droplets per cm³ at the beam."""
    a = nozzle_axis(run)
    x, per_mass = a["x"], a["n"] / a["rho"]
    rate = np.gradient(per_mass, x) * a["u"] * a["rho"]
    k = int(np.argmax(rate))
    beam = float(np.interp(MEASURED["x_beam"], x, a["n"]))
    made = per_mass[-1] * a["rho"][k]
    return {
        "x": float(x[k]), "t": float(a["t"][k]), "p_v": float(a["p_v"][k]), "s": float(a["s"][k]),
        "rate": float(rate[k]), "dt": float(made / rate[k]), "n_beam": beam,
        "rho": float(a["rho"][k] / np.interp(MEASURED["x_beam"], x, a["rho"])),
    }


def nozzle(out, run, dry):
    cen, d = cells(run)
    rho = field(d, "density")
    n = number(d, rho) * 1e-6
    yl = field(d, "Y_NC7H16_L") * 1e3
    xs = np.unique(np.round(cen[:, 0], 7))
    top = np.array([cen[np.isclose(cen[:, 0], x, atol=2e-7), 1].max() for x in xs])
    ny = int(np.isclose(cen[:, 0], xs[0], atol=2e-7).sum())
    wall = (xs, top * 2 * ny / (2 * ny - 1))
    fig, axes = plt.subplots(6, 1, figsize=(12, 15), constrained_layout=True)
    stretch = 1.0
    panel(fig, axes[0], cen, field(d, "temperature"), RAINBOW, "temperature (K)", wall=wall, stretch=stretch)
    panel(fig, axes[1], cen, field(d, "fog_saturation"), "viridis", "saturation ratio (-)", lim=(1e-1, 1e5),
          log=True, wall=wall, stretch=stretch)
    panel(fig, axes[2], cen, np.maximum(n, 1.001e7), "cividis", "droplets per cm³", lim=(1e7, 1e13), log=True, wall=wall,
          stretch=stretch)
    panel(fig, axes[3], cen, yl, "magma", "fog liquid (g/kg)", lim=(0.0, float(np.nanmax(yl))), wall=wall,
          stretch=stretch)
    a, b = nozzle_axis(run), nozzle_axis(dry)
    ax = axes[4]
    ax.plot(a["x"] * 1e3, a["t"], color="tab:red", lw=2, label="with fog")
    ax.plot(b["x"] * 1e3, b["t"], color="0.4", ls="--", label="without condensation")
    ax.axhline(MEASURED["t"], color="k", ls=":", lw=1, label="measured at the peak of the nucleation (165 K)")
    ax.set_ylabel("temperature on the axis (K)")
    ax.legend(fontsize=9)
    ax = axes[5]
    ax.semilogy(a["x"] * 1e3, np.maximum(a["n"], 1e-3), color="tab:blue", lw=2, label="droplets on the axis")
    ax.plot([MEASURED["x_beam"] * 1e3], [MEASURED["n"]], "ko", ms=8,
            label="measured by X-ray scattering (Ogunronbi et al. 2018)")
    ax.set_ylim(1e6, 1e14)
    ax.set_xlabel("x behind the throat (mm)")
    ax.set_ylabel("droplets per cm³")
    ax.legend(fontsize=9, loc="lower right")
    for ax in axes[4:]:
        ax.set_xlim(xs[0] * 1e3, xs[-1] * 1e3)
        ax.grid(alpha=0.3)
    fig.savefig(os.path.join(out, "fog_heptane_nozzle.png"), dpi=100)
    plt.close(fig)


# --- the exhaust ----------------------------------------------------------


def plume_panel(fig, ax, cen, v, cmap, label, lim, log=False, top=0.1, length=1.15):
    """A field of the wedge mirrored about its axis."""
    cm = plt.get_cmap(cmap)
    lo, hi = lim
    norm = matplotlib.colors.LogNorm(lo, hi) if log else matplotlib.colors.Normalize(lo, hi)
    keep = (cen[:, 1] < 1.2 * top) & (cen[:, 0] < 1.2 * length)
    x = np.concatenate([cen[keep, 0], cen[keep, 0]])
    y = np.concatenate([cen[keep, 1], -cen[keep, 1]])
    val = np.clip(np.concatenate([v[keep], v[keep]]), lo, hi)
    tc = ax.tripcolor(mtri.Triangulation(x, y), val, shading="gouraud", cmap=cm, norm=norm)
    fig.colorbar(tc, ax=ax, label=label, shrink=0.95, pad=0.01)
    ax.set_xlim(0.0, length)
    ax.set_ylim(-top, top)
    ax.set_aspect("equal")
    ax.set_ylabel("y (m)")


def exhaust(out, run):
    cen, d = cells(run)
    t = field(d, "temperature") - 273.15
    q = np.maximum(field(d, "heat_release_rate"), 0.0) * 1e-6
    s = field(d, "fog_saturation")
    yl = field(d, "Y_H2O_L") * 1e3
    fig, axes = plt.subplots(4, 1, figsize=(12, 11), constrained_layout=True)
    plume_panel(fig, axes[0], cen, t, RAINBOW, "temperature (°C)", (-35.0, 400.0))
    plume_panel(fig, axes[1], cen, q, "inferno", "heat release (MW/m³)", (1e-2, 1e2), log=True,
                top=0.0261, length=0.3)
    plume_panel(fig, axes[2], cen, s, "viridis", "saturation ratio (-)", (0.0, 1.85))
    plume_panel(fig, axes[3], cen, yl, "magma", "fog liquid (g per kg)", (0.0, float(yl.max())))
    axes[3].set_xlabel("x (m)")
    fig.savefig(os.path.join(out, "fog_hydrogen_exhaust.png"), dpi=100)
    plt.close(fig)


def mixing(out, cold, warm):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.6), constrained_layout=True)
    for ax, run, c, title in (
        (axes[0], cold, -35.0, "air at -35 °C: the plume makes fog"),
        (axes[1], warm, -20.0, "air at -20 °C: the plume stays clear"),
    ):
        line = Line(273.15 + c, 0.8)
        t, p = line.curve()
        cen, d = cells(run)
        tc, pc = field(d, "temperature") - 273.15, vapour_pressure(d)
        far = cen[:, 0] > 0.1
        curve = np.linspace(c - 2.0, c + 45.0, 200)
        ax.plot(curve, p_sat(curve + 273.15), color="tab:blue", lw=2, label="saturation over supercooled water")
        over = np.interp(curve, t - 273.15, p) > p_sat(curve + 273.15)
        ax.fill_between(curve, p_sat(curve + 273.15), np.interp(curve, t - 273.15, p), where=over,
                        color="tab:blue", alpha=0.15, label="supersaturated")
        ax.plot(t - 273.15, p, color="k", lw=1.2, label="exact mixing line")
        sc = ax.scatter(tc[far], pc[far], s=9, c=cen[far, 0], cmap="plasma", zorder=3,
                        label="cells of the run (x > 0.1 m)")
        ax.set_xlim(c - 2.0, c + 45.0)
        ax.set_ylim(0.0, float(np.interp(c + 45.0, t - 273.15, p)) * 1.05)
        ax.set_xlabel("temperature (°C)")
        ax.set_title(f"{title} (highest S on the line {line.highest():.2f})", fontsize=11)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("vapour pressure of the water (Pa)")
    axes[0].legend(fontsize=9, loc="upper left")
    fig.colorbar(sc, ax=axes, label="x (m)", pad=0.01)
    fig.savefig(os.path.join(out, "fog_mixing_line.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 7:
        raise SystemExit(__doc__)
    out, wet, dry, plume, clear, warm = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    nozzle(out, wet, dry)
    exhaust(out, plume)
    mixing(out, clear, warm)


if __name__ == "__main__":
    main()
