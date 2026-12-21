"""Compressible fog and wet steam in supersonic nozzles (fog track C10;
gallery and recipe `fog-compressible`).

fog_steam_nozzle.png: pure steam in the circular-arc nozzle of the ITSM
rig after Barschdorff (fog_steam_nozzle_barschdorff.toml), mirrored about
its axis: Mach number, subcooling T_s(p) - T, wetness (fog liquid mass
fraction) and Sauter diameter of the droplets; along the axis the pressure
over the total pressure with condensation and without (the run with
`--set fog.nucleation=none`), and the droplet number density and Sauter
diameter against the measurements of the ITSM rig at 107.4 °C (Int. J.
Turbomach. Propuls. Power 8 (2023) 40: first droplets at x = 45 mm, a
Sauter diameter of about 0.07 um, some 1e17 droplets per m³).

fog_humid_air_nozzle.png: humid air in the plane nozzle
(fog_humid_air_nozzle.toml), mirrored: temperature, saturation ratio,
fog liquid and Sauter diameter, and along the axis the pressure with and
without condensation.

    pip install matplotlib h5py numpy
    target/ci/foehn flow examples/cases/flow/fog_steam_nozzle_barschdorff.toml --out output/fog_steam_nozzle
    target/ci/foehn flow examples/cases/flow/fog_steam_nozzle_barschdorff.toml --out output/fog_steam_nozzle_dry \\
        --set fog.nucleation=none
    target/ci/foehn flow examples/cases/flow/fog_humid_air_nozzle.toml --out output/fog_humid_air_nozzle
    target/ci/foehn flow examples/cases/flow/fog_humid_air_nozzle.toml --out output/fog_humid_air_nozzle_dry \\
        --set fog.nucleation=none
    python3 -m tools.plot.fog_nozzles OUT_DIR output/fog_steam_nozzle output/fog_steam_nozzle_dry \\
        output/fog_humid_air_nozzle output/fog_humid_air_nozzle_dry

`--json FILE` also writes the numbers the check script judges (onset,
droplets, wetness).
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.fog_fields import cells, field

R = 8.314462618
M_V = 0.018015268
P0_STEAM, P0_AIR = 78390.0, 98900.0
# Wagner and Pruss (IAPWS-95 auxiliary equation), as the solver
TC, PC = 647.096, 22.064e6
A = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502]


def p_sat(t):
    th = 1.0 - t / TC
    s = (A[0] * th + A[1] * th**1.5 + A[2] * th**3 + A[3] * th**3.5 + A[4] * th**4 + A[5] * th**7.5)
    return PC * np.exp(TC / t * s)


def t_sat(p):
    t = 1.0 / (1.0 / 373.124 - (np.log(p) - np.log(101325.0)) / 4900.0)
    for _ in range(30):
        h = 1e-4
        d = (np.log(p_sat(t + h)) - np.log(p_sat(t - h))) / (2 * h)
        t = t - (np.log(p_sat(t)) - np.log(p)) / d
    return t


def absolute(d, p_op):
    """The absolute pressure (Pa; the field `pressure` of the all-speed
    form; `p_op` is not needed)."""
    return field(d, "pressure")


def sauter(d):
    """d32 = 2 mu3/mu2 (m) where the fog has a positive pair of moments."""
    m2, m3 = field(d, "fog_m2"), field(d, "fog_m3")
    ok = (m2 > 0.0) & (m3 > 0.0)
    # phi_k = mu_k/rho 1e-12 1e6^k: mu3/mu2 = phi3/phi2 / 1e6
    return np.where(ok, 2.0 * m3 / np.where(ok, m2, 1.0) / 1e6, np.nan)


def number(d, rho):
    return field(d, "fog_m0") * rho * 1e12


def speed(d):
    u = field(d, "velocity") if "velocity" in d else None
    if u is None:
        raise SystemExit(f"fields.vtkhdf has no cell field `velocity`; it has {', '.join(sorted(d))}")
    return np.sqrt((u[:, :2] ** 2).sum(axis=1))


def panel(fig, ax, cen, v, cmap, label, lim=None, log=False, wall=None, stretch=1.0):
    """A field of the upper half, drawn mirrored about the axis; `stretch`
    scales y for a slender nozzle."""
    cm = plt.get_cmap(cmap).copy()
    cm.set_bad("lightgrey")
    fin = v[np.isfinite(v) & ((v > 0) if log else True)]
    lo, hi = lim if lim is not None else (np.percentile(fin, [1, 99]) if fin.size else (1.0, 10.0))
    norm = matplotlib.colors.LogNorm(lo, hi) if log else matplotlib.colors.Normalize(lo, hi)
    bad = ~np.isfinite(v) | ((v <= 0) if log else False)
    val = np.where(bad, lo, np.clip(v, lo, hi))
    pts, val, bad = edged(cen, val, bad)
    for sign in (1.0, -1.0):
        t = mtri.Triangulation(pts[:, 0], sign * stretch * pts[:, 1])
        mask = bad[t.triangles].any(axis=1)
        if wall is not None:
            # drop the triangles outside the walls (the concave triangulation)
            xm = pts[t.triangles, 0].mean(axis=1)
            ym = pts[t.triangles, 1].mean(axis=1)
            mask |= ym > np.interp(xm, wall[0], wall[1]) * 1.001
        t.set_mask(mask)
        tc = ax.tripcolor(t, val, shading="gouraud", cmap=cm, norm=norm)
    fig.colorbar(tc, ax=ax, label=label, shrink=0.95, pad=0.01)
    ax.set_aspect("equal" if stretch == 1.0 else "auto")
    ax.set_facecolor("white")
    if wall is not None:
        ax.plot(wall[0], stretch * wall[1], color="k", lw=1.2)
        ax.plot(wall[0], -stretch * wall[1], color="k", lw=1.2)
    ax.set_ylabel("y (m)" if stretch == 1.0 else f"y (m, stretched ×{stretch:g})")


def columns(cen):
    """The cell columns of the structured nozzle mesh: for each x the
    indices of its cells from the axis to the wall."""
    xs = np.unique(np.round(cen[:, 0], 9))
    cols = []
    for x in xs:
        sel = np.flatnonzero(np.isclose(cen[:, 0], x, atol=1e-9))
        cols.append(sel[np.argsort(cen[sel, 1])])
    return xs, cols


def wall_of(cen):
    """The wall of each column: the outermost cell centre plus half a cell
    (the cells of a column are of equal height)."""
    xs, cols = columns(cen)
    top = np.array([cen[c[-1], 1] * len(c) / (len(c) - 0.5) for c in cols])
    return xs, top


def edged(cen, val, bad):
    """The cell centres with points on the axis and on the wall, which take
    the values of the first and the last cell of each column, so that the
    picture reaches the axis and the wall without a gap."""
    xs, cols = columns(cen)
    _, top = wall_of(cen)
    ax_pts = np.column_stack([xs, np.zeros_like(xs)])
    wall_pts = np.column_stack([xs, top])
    first = np.array([c[0] for c in cols])
    last = np.array([c[-1] for c in cols])
    pts = np.vstack([cen[:, :2], ax_pts, wall_pts])
    return (
        pts,
        np.concatenate([val, val[first], val[last]]),
        np.concatenate([bad, bad[first], bad[last]]),
    )


def axis_line(cen, v, xs):
    """The values of the cells next to the axis, by x."""
    out = []
    for x in xs:
        sel = np.isclose(cen[:, 0], x, atol=1e-9)
        out.append(v[sel][np.argmin(cen[sel, 1])])
    return np.array(out)


def gas(d, p_op, molar):
    p = absolute(d, p_op)
    t = field(d, "temperature")
    yl = np.clip(field(d, "Y_H2O_L"), 0.0, None)
    return p, t, yl, field(d, "density")


def steam(out, run, dry, numbers):
    cen, d = cells(run)
    p, t, yl, rho = gas(d, P0_STEAM, M_V)
    mach = field(d, "mach")
    sub = t_sat(p) - t
    d32 = sauter(d) * 1e6
    wet = yl * 100.0
    fogged = wet > 0.5
    wall = wall_of(cen)
    fig = plt.figure(figsize=(12.0, 17.0), constrained_layout=True)
    gs = fig.add_gridspec(6, 1, height_ratios=[1.3, 1.3, 1.3, 1.3, 1.0, 1.0])
    rows = [
        (mach, "turbo", "Mach number (frozen)", (0.0, 2.2), False),
        (sub, "RdYlBu_r", "subcooling T_s(p) − T (K)", (-40.0, 40.0), False),
        (wet, "magma", "wetness, fog liquid (% of mass)", (0.0, max(np.nanmax(wet), 1.0)), False),
        (np.where(fogged, d32, np.nan), "viridis", "Sauter diameter d32 (µm)", (0.03, 0.3), True),
    ]
    for i, (v, cmap, label, lim, log) in enumerate(rows):
        ax = fig.add_subplot(gs[i])
        panel(fig, ax, cen, v, cmap, label, lim, log, wall)
        if i == 0:
            ax.set_title(
                "Wet steam: spontaneous condensation in a supersonic arc nozzle "
                "(ITSM/Barschdorff geometry, p0 783.9 mbar, T0 107.4 °C)",
                fontsize=11,
            )
        if i == 3:
            ax.set_xlabel("x from the throat (m)")
    xs = wall[0]
    ax = fig.add_subplot(gs[4])
    cd, dd = cells(dry)
    pd = absolute(dd, P0_STEAM)
    ax.plot(xs * 1e3, axis_line(cen, p, xs) / P0_STEAM, color="tab:blue", lw=2.0, label="with condensation")
    ax.plot(xs * 1e3, axis_line(cd, pd, xs) / P0_STEAM, color="tab:gray", lw=1.5, ls="--",
            label="frozen (no nucleation)")
    ax.axvline(45.0, color="tab:red", lw=1.0, ls=":", label="first droplets measured (45 mm)")
    ax.set_xlim(-60, 160)
    ax.set_ylim(0.0, 1.0)
    ax.set_ylabel("p / p0 on the axis")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right")
    ax = fig.add_subplot(gs[5])
    n_ax = axis_line(cen, number(d, rho), xs)
    d_ax = axis_line(cen, np.where(fogged, d32, np.nan), xs)
    ax.semilogy(xs * 1e3, np.where(n_ax > 1e10, n_ax, np.nan), color="tab:purple", lw=2.0, label="droplets per m³")
    ax.axhspan(0.7e17, 1.3e17, color="tab:purple", alpha=0.15, label="measured ~10¹⁷ per m³")
    ax.set_ylim(1e13, 1e19)
    ax.set_ylabel("droplets per m³")
    ax.set_xlabel("x from the throat (mm)")
    ax.set_xlim(-60, 160)
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(xs * 1e3, d_ax, color="tab:green", lw=2.0, label="Sauter diameter")
    ax2.axhline(0.07, color="tab:green", lw=1.0, ls=":", label="measured d32 ≈ 0.07 µm")
    ax2.set_ylim(0.0, 0.3)
    ax2.set_ylabel("Sauter diameter (µm)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=9, ncol=2)
    fig.savefig(os.path.join(out, "fog_steam_nozzle.png"), dpi=100)
    plt.close(fig)
    # the numbers: onset where the wetness on the axis first passes 0.1 %,
    # the pressure rise against the frozen run, the droplets at x = 100 mm
    w_ax = axis_line(cen, wet, xs)
    onset = float(xs[np.argmax(w_ax > 0.1)]) if (w_ax > 0.1).any() else float("nan")
    i100 = int(np.argmin(np.abs(xs - 0.1)))
    numbers["steam"] = {
        "onset_m": onset,
        "wetness_100mm": float(w_ax[i100] / 100.0),
        "number_100mm": float(n_ax[i100]),
        "d32_100mm_um": float(d_ax[i100]),
        "max_subcooling_K": float(np.nanmax(axis_line(cen, sub, xs))),
        "max_pressure_rise": float(np.nanmax(axis_line(cen, p, xs) - axis_line(cd, pd, xs)) / P0_STEAM),
    }


def humid(out, run, dry, numbers):
    cen, d = cells(run)
    molar = 0.0289647
    p, t, yl, rho = gas(d, P0_AIR, molar)
    s = field(d, "saturation_ratio") if "saturation_ratio" in d else None
    if s is None:
        raise SystemExit(f"fields.vtkhdf has no cell field `saturation_ratio`; it has {', '.join(sorted(d))}")
    d32 = sauter(d) * 1e6
    liq = yl * 1000.0
    fogged = liq > 0.05
    wall = wall_of(cen)
    fig = plt.figure(figsize=(12.0, 14.0), constrained_layout=True)
    gs = fig.add_gridspec(5, 1, height_ratios=[1, 1, 1, 1, 1.3])
    rows = [
        (t - 273.15, "turbo", "temperature (°C)", None, False),
        (s, "viridis", "saturation ratio of the vapour (-)", (0.1, 100.0), True),
        (liq, "magma", "fog liquid (g per kg gas)", (0.0, max(np.nanmax(liq), 1.0)), False),
        (np.where(fogged, d32, np.nan), "plasma", "Sauter diameter d32 (µm)", (0.005, 0.1), True),
    ]
    for i, (v, cmap, label, lim, log) in enumerate(rows):
        ax = fig.add_subplot(gs[i])
        panel(fig, ax, cen, v, cmap, label, lim, log, wall, stretch=5.0)
        if i == 0:
            ax.set_title(
                "Humid air (68 % at 297 K) condensing in a supersonic nozzle: the fog in the all-speed form",
                fontsize=11,
            )
        if i == 3:
            ax.set_xlabel("x (m)")
    xs = wall[0]
    ax = fig.add_subplot(gs[4])
    cd, dd = cells(dry)
    pd = absolute(dd, P0_AIR)
    ax.plot(xs, axis_line(cen, p, xs) / P0_AIR, color="tab:blue", lw=2.0, label="p/p0 with condensation")
    ax.plot(xs, axis_line(cd, pd, xs) / P0_AIR, color="tab:gray", lw=1.5, ls="--", label="p/p0 frozen")
    ax.set_ylabel("p / p0 on the axis")
    ax.set_xlabel("x (m)")
    ax.set_xlim(xs[0], xs[-1])
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    l_ax = axis_line(cen, liq, xs)
    ax2.plot(xs, l_ax, color="tab:orange", lw=2.0, label="fog liquid (g/kg)")
    ax2.set_ylabel("fog liquid (g per kg)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=9)
    fig.savefig(os.path.join(out, "fog_humid_air_nozzle.png"), dpi=100)
    plt.close(fig)
    onset = float(xs[np.argmax(l_ax > 0.5)]) if (l_ax > 0.5).any() else float("nan")
    numbers["humid"] = {
        "onset_m": onset,
        "max_liquid_g_kg": float(np.nanmax(l_ax)),
        "max_saturation": float(np.nanmax(axis_line(cen, s, xs))),
        "max_pressure_rise": float(np.nanmax(axis_line(cen, p, xs) - axis_line(cd, pd, xs)) / P0_AIR),
    }


def main():
    args = [a for a in sys.argv[1:]]
    dump = None
    if "--json" in args:
        i = args.index("--json")
        dump = args[i + 1]
        del args[i : i + 2]
    out = args[0]
    os.makedirs(out, exist_ok=True)
    numbers = {}
    if len(args) >= 3:
        steam(out, args[1], args[2], numbers)
    if len(args) >= 5:
        humid(out, args[3], args[4], numbers)
    if dump:
        with open(dump, "w") as f:
            json.dump(numbers, f, indent=1)
    print(json.dumps(numbers))


if __name__ == "__main__":
    main()
