"""The TU Delft partially premixed swirl burner on hydrogen (stage H5 of
the hydrogen-first reacting flows, D469: swirl in an axisymmetric wedge),
against its PIV and NO measurements.

swirl_burner_hydrogen_flame.png: the steady RANS run mirrored about the
axis, the mixing tube and the first 200 mm of the chamber: above the axis
the temperature with the flame (the progress variable at half its burnt
value) and the flame zone of the measurement (its OH-PLIF at half the
peak), below it the NO in ppm (wet).

swirl_burner_hydrogen_flow.png: above the axis the axial velocity with
the line where it changes sign (the recirculation zones), below it the
swirl velocity.

swirl_burner_hydrogen_piv.png: the axial velocity on the axis and across
the chamber at 5, 10, 20 and 40 mm after the dump against the mean PIV of
the measurement (case Sw11_AAI20_P12_H2_100, both sides of the axis).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.swirl_burner_hydrogen OUT_DIR RUN

where RUN is the output folder of `foehn flow
examples/cases/flow/swirl_burner_hydrogen_tud.toml --out RUN`, as
tools/check/hydrogen_swirl_burner.py leaves it in
target/hydrogen-swirl-burner-check/swirl_burner_hydrogen_tud.

PIV and NO: 4TU.ResearchData, doi 10.4121/7e680c48-7408-4e35-8880-
10220814afd5.v1 (Link, de Domenico, Gangoli Rao, Eitelberg, TU Delft;
CC BY 4.0), through tools/data/tud_swirl_burner.py.
"""
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.data import tud_swirl_burner as tud
from tools.plot.colormaps import RAINBOW
from tools.plot.hydrogen_nox import mixture_molar_mass, molar_mass, ppm
from tools.plot.species_fields import cells, line

R_TUBE = 12.0  # mm, the mixing tube
C_BURNT = 0.155  # the progress variable C = Y_H2O burnt at phi 0.62 (table)
X_MAX = 200.0  # mm of the chamber drawn
# the stations and the radius over which the axial velocity is compared
# with the PIV (the mean of both sides of the axis)
JUDGED_X = (5.0, 10.0, 20.0, 40.0)
R_JUDGED = 40.0
# the molar masses of the species the NO correction needs (g/mol)
W_O2, W_H2O = 31.9988, 18.01528
# the operating pressure of the case (Pa) and the gas constant (J/(mol K))
P_OPERATING = 101325.0
R_GAS = 8.314462618


def piv_errors(run):
    """The RMS (m/s) of the RANS axial velocity minus the mean PIV of both
    sides of the axis over r <= 40 mm at 5, 10, 20 and 40 mm after the
    dump, together and per station."""
    r = np.array(tud.R_MM)
    every, per = [], {}
    for x in JUDGED_X:
        p = tud.PROFILES[x]
        mean = np.nanmean(np.array([p["u_right"], p["u_left"]], dtype=float), axis=0)
        sim = line(run, f"x{int(x)}mm")
        u = np.interp(r, sim["y"] * 1e3, sim["u"])
        ok = (r <= R_JUDGED) & np.isfinite(mean)
        d = u[ok] - mean[ok]
        per[x] = float(np.sqrt(np.mean(d * d)))
        every.extend(d * d)
    return float(np.sqrt(np.mean(every))), per


def axis_minimum(run, x_max=0.08):
    """The lowest axial velocity on the axis from the dump to x_max (m)."""
    axis = line(run, "axis")
    keep = (axis["x"] >= 0.0) & (axis["x"] <= x_max)
    return float(axis["u"][keep].min())


def outlet_no(run):
    """NO of the outflow in ppm, dry and at 15 % O2 like the analyser of the
    measurement: the mixing-cup mass fractions of the exit line (weighted
    by rho u r; rho of the ideal gas from the line's gauge pressure,
    temperature and mass fractions), turned into mole fractions, dried,
    and scaled to 15 % O2."""
    ex = line(run, "exit")
    rho = (P_OPERATING + ex["p"]) * mixture_molar_mass(ex) * 1e-3 / (R_GAS * ex["temperature"])
    weight = rho * np.clip(ex["u"], 0.0, None) * ex["y"]
    fractions = {k: float(np.sum(weight * v) / np.sum(weight)) for k, v in ex.items() if k.startswith("Y_")}
    fractions.setdefault("Y_N2", 1.0 - sum(fractions.values()))
    inv = sum(v / molar_mass(k[2:]) for k, v in fractions.items())
    w_mix = 1.0 / inv
    x_h2o = fractions["Y_H2O"] * w_mix / W_H2O
    x_o2 = fractions["Y_O2"] * w_mix / W_O2
    no = float(np.sum(weight * ex["nitric_oxide"]) / np.sum(weight))
    wet = ppm(no, w_mix)
    dry = wet / (1.0 - x_h2o)
    o2_dry = 100.0 * x_o2 / (1.0 - x_h2o)
    return wet, dry * (20.9 - 15.0) / (20.9 - o2_dry), o2_dry


def hydrogen_atoms(species):
    """The number of hydrogen atoms in a species name such as HNOH or N2H4."""
    return sum(int(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", species) if e == "H")


def outlet_mixing_cup(run, wedge_deg=5.0):
    """The exit line of the wedge: the mixing-cup temperature (K, weighted
    by rho u r), the mass flow (kg/s) and the flow of hydrogen atoms (kg/s)
    through the wedge (rho of the ideal gas as in outlet_no)."""
    ex = line(run, "exit")
    rho = (P_OPERATING + ex["p"]) * mixture_molar_mass(ex) * 1e-3 / (R_GAS * ex["temperature"])
    flux = rho * ex["u"] * np.radians(wedge_deg) * ex["y"]
    h = sum(v * hydrogen_atoms(k[2:]) * molar_mass("H") / molar_mass(k[2:]) for k, v in ex.items() if k.startswith("Y_"))
    weight = np.clip(flux, 0.0, None)
    t = float(np.sum(weight * ex["temperature"]) / np.sum(weight))
    return t, float(np.trapezoid(flux, ex["y"])), float(np.trapezoid(flux * h, ex["y"]))


def mirrored(run):
    """The triangulation of the cell centroids mirrored about the axis (mm),
    with the triangles across the tube wall and the long ones masked, and
    the cell data twice (above, below)."""
    x, r, d = cells(run)
    keep = x * 1e3 < X_MAX + 5.0
    X = np.concatenate([x[keep], x[keep]]) * 1e3
    R = np.concatenate([r[keep], -r[keep]]) * 1e3
    tri = mtri.Triangulation(X, R)
    xy = np.c_[X, R][tri.triangles]
    span = np.ptp(xy, axis=1).max(axis=1)
    cx, cr = xy[:, :, 0].mean(axis=1), np.abs(xy[:, :, 1]).mean(axis=1)
    # no triangle in the solid around the tube (x < 0, r > 12 mm)
    solid = (cx < 0.0) & (cr > R_TUBE - 0.05)
    across = (xy[:, :, 0].min(axis=1) < -0.2) & (np.abs(xy[:, :, 1]).max(axis=1) > R_TUBE + 0.05)
    tri.set_mask((span > 8.0) | solid | across)
    both = {k: np.concatenate([v[keep], v[keep]]) for k, v in d.items() if v.ndim == 1}
    return tri, X, R, both


def walls(ax):
    """The burner outline: the tube walls and the dump plane."""
    for s in (1.0, -1.0):
        ax.plot([-60.0, 0.0, 0.0], [s * R_TUBE, s * R_TUBE, s * 75.0], color="k", lw=1.2)
        ax.plot([0.0, X_MAX], [s * 75.0, s * 75.0], color="k", lw=1.2)
    ax.axhline(0.0, color="k", lw=0.5)


def frame(ax, title):
    ax.set_xlim(-60.0, X_MAX)
    ax.set_ylim(-78.0, 78.0)
    ax.set_aspect("equal")
    ax.set_xlabel("x from the dump plane (mm)")
    ax.set_ylabel("r (mm)")
    ax.set_title(title, fontsize=11)


def flame(out, run):
    tri, X, R, d = mirrored(run)
    up, down = R >= 0.0, R < 0.0
    t = np.where(up, d["temperature"], np.nan)
    w = mixture_molar_mass(d)
    no = np.where(down, ppm(d["nitric_oxide"], w), np.nan)
    fig, ax = plt.subplots(figsize=(12.0, 7.6), constrained_layout=True)
    top = np.nanmax(t)
    ta = ax.tripcolor(tri, np.nan_to_num(t, nan=0.0), shading="gouraud", cmap="inferno", vmin=290.0, vmax=top)
    # the lower half drawn over the upper one: mask the upper triangles
    lower = mtri.Triangulation(X, R, tri.triangles)
    lower.set_mask(tri.mask | (R[tri.triangles].max(axis=1) > 0.0))
    nmax = float(np.nanpercentile(no, 99.9))
    nb = ax.tripcolor(lower, np.nan_to_num(no, nan=0.0), shading="gouraud", cmap=RAINBOW, vmin=0.0, vmax=nmax)
    upper = mtri.Triangulation(X, R, tri.triangles)
    upper.set_mask(tri.mask | (R[tri.triangles].min(axis=1) < 0.0))
    ax.tricontour(upper, d["progress"], levels=[0.5 * C_BURNT], colors="c", linewidths=1.2)
    # the flame zone of the measurement: the OH-PLIF at half its peak
    ax.plot(tud.OH_X_MM, tud.OH_R_MM, color="w", ls="--", lw=1.4, label="OH-PLIF of the measurement, half its peak")
    ax.plot([], [], color="c", lw=1.2, label="run: C at half its burnt value")
    ax.legend(loc="upper right", fontsize=9, framealpha=0.8)
    walls(ax)
    fig.colorbar(ta, ax=ax, label="temperature (K), above the axis", shrink=0.8, pad=0.01)
    fig.colorbar(nb, ax=ax, label="NO (ppm, wet), below the axis", shrink=0.8, pad=0.01)
    frame(
        ax,
        "TU Delft swirl burner on hydrogen (φ 0.62, swirl number 1.1, 20 % axial air), steady RANS in a 5° wedge\n"
        "temperature and the flame above the axis, NO below",
    )
    path = os.path.join(out, "swirl_burner_hydrogen_flame.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def flow(out, run):
    tri, X, R, d = mirrored(run)
    upper = mtri.Triangulation(X, R, tri.triangles)
    upper.set_mask(tri.mask | (R[tri.triangles].min(axis=1) < 0.0))
    lower = mtri.Triangulation(X, R, tri.triangles)
    lower.set_mask(tri.mask | (R[tri.triangles].max(axis=1) > 0.0))
    u = d["velocity_x"]
    # the swirl: velocity_z at the cell centroids, which lie in the plane z = 0
    w = d["velocity_z"]
    fig, ax = plt.subplots(figsize=(12.0, 7.6), constrained_layout=True)
    lim = float(np.percentile(np.abs(u), 99.5))
    ua = ax.tripcolor(upper, u, shading="gouraud", cmap="RdBu_r", vmin=-lim, vmax=lim)
    ax.tricontour(upper, u, levels=[0.0], colors="k", linewidths=1.0)
    wb = ax.tripcolor(lower, w, shading="gouraud", cmap="viridis", vmin=0.0, vmax=float(np.percentile(w, 99.5)))
    walls(ax)
    fig.colorbar(ua, ax=ax, label="axial velocity (m/s), above the axis; black: 0", shrink=0.8, pad=0.01)
    fig.colorbar(wb, ax=ax, label="swirl velocity (m/s), below the axis", shrink=0.8, pad=0.01)
    frame(ax, "TU Delft swirl burner on hydrogen: axial velocity and its recirculation zones, swirl velocity")
    path = os.path.join(out, "swirl_burner_hydrogen_flow.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def piv(out, run):
    axis = line(run, "axis")
    fig, axs = plt.subplots(1, 5, figsize=(15.0, 4.8), constrained_layout=True)
    ax = axs[0]
    ax.plot(np.array(tud.AXIS_X_MM), tud.AXIS_U, "o", ms=3, color="#444444", label="PIV")
    # the non-reacting PIV of the tube: its range over the 41 mm window
    # (where the window sits in the 60 mm tube is not stated)
    tube = np.array(tud.TUBE_AXIS_U[1:])
    ax.fill_between([-60.0, 0.0], tube.min(), tube.max(), color="#999999", alpha=0.5, lw=0, label="PIV in the tube, cold")
    ax.plot(axis["x"] * 1e3, axis["u"], color="#d62728", lw=2.0, label="RANS")
    ax.axvline(0.0, color="k", lw=0.5)
    ax.set_xlim(-60.0, 80.0)
    ax.set_xlabel("x on the axis (mm, 0: dump)")
    ax.set_ylabel("axial velocity (m/s)")
    ax.set_title("axis", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    r = np.array(tud.R_MM)
    for ax, x in zip(axs[1:], (5.0, 10.0, 20.0, 40.0)):
        p = tud.PROFILES[x]
        lo = np.fmin(p["u_right"], p["u_left"])
        hi = np.fmax(p["u_right"], p["u_left"])
        ax.fill_betweenx(r, lo, hi, color="#999999", alpha=0.5, lw=0, label="PIV, both sides")
        ax.plot(0.5 * (np.array(p["u_right"]) + np.array(p["u_left"])), r, "o", ms=2.5, color="#444444", label="PIV, mean")
        sim = line(run, f"x{int(x)}mm")
        ax.plot(sim["u"], sim["y"] * 1e3, color="#d62728", lw=2.0, label="RANS")
        ax.axvline(0.0, color="k", lw=0.5)
        ax.set_ylim(0.0, 46.0)
        ax.set_xlabel("axial velocity (m/s)")
        ax.set_title(f"{x:.0f} mm after the dump", fontsize=10)
        ax.grid(alpha=0.3)
    axs[1].set_ylabel("r (mm)")
    axs[1].legend(fontsize=8, loc="upper right")
    fig.suptitle(
        "TU Delft swirl burner on hydrogen: axial velocity against the mean PIV (4TU.ResearchData, CC BY 4.0)",
        fontsize=11,
    )
    path = os.path.join(out, "swirl_burner_hydrogen_piv.png")
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print(path)


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    out, run = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    flame(out, run)
    flow(out, run)
    piv(out, run)


if __name__ == "__main__":
    main()
