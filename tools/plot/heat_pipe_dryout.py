"""Dry-out of a heat pipe wick (stage HP7, step 31) in two pictures.

heat_pipe_dryout.png, from two runs of heat_pipe_flat_3d_dryout.toml (the
pipe tilted 60 degrees with 100 µm pores), one with `dry_out = false` (the
wick kept saturated, as before HP7) and one with dry-out: the wick surface
unrolled (the pipe axis across, the way round the vapour core down),
coloured by the share the wick wets and by the evaporating and condensing
mass flux; and the temperature of the lower wall along the pipe of both
runs.

heat_pipe_dryout_tilt.png, from runs of the same case at several tilts,
with and without dry-out: the dry share of the wick surface and the
hottest wall temperature over the tilt (two charts side by side).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.heat_pipe_dryout OUT_DIR WET_RUN DRY_RUN [TILT_RUN ...]

Each RUN is the output directory of a run; the tilt comes from the
gravity vector in its case.resolved.toml, and a TILT_RUN with
`dry_out = false` there belongs to the wet series.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects

from tools.plot.heat_pipe_report import fields, report
from tools.plot.heat_pipe_tilt import faces, tilt, unrolled

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11
    import tomli as tomllib

WET, DRY = "#257de0", "#f47230"


def marks(ax, smin):
    for x0, x1, name in ((10, 25, "CPU"), (35, 50, "GPU"), (110, 180, "fin stack")):
        ax.plot([x0, x1], [smin + 0.3] * 2, color="white", lw=3, solid_capstyle="butt",
                path_effects=[patheffects.withStroke(linewidth=5, foreground="0.15")])
        ax.text((x0 + x1) / 2, smin + 0.55, name, ha="center", va="bottom", fontsize=7, color="white",
                path_effects=[patheffects.withStroke(linewidth=2, foreground="0.15")])


def surface(ax, fig, run, column, cmap, lo, hi, label, title, scale=1.0):
    h, p = report(run)
    f = faces(run, p["interface"])
    if column not in f:
        sys.exit(f"phase_{p['interface']}.csv has no {column}; it has {sorted(f)}")
    xs, ss, keep, (s1, s2, s3) = unrolled(f)
    v = f[column][keep] * scale
    m = ax.tripcolor(xs, ss, v, cmap=cmap, vmin=lo, vmax=hi, shading="gouraud")
    for s in (s1, s2):
        ax.axhline(s, color="w", lw=0.6, alpha=0.7)
    ax.set_ylim(ss.min(), ss.max())
    ax.set_xlim(0, 180)
    ax.set_yticks([s1 / 2, (s1 + s2) / 2, (s2 + s3) / 2], ["lower", "side", "upper"], fontsize=8)
    marks(ax, ss.min())
    ax.set_title(title, fontsize=9, loc="left")
    fig.colorbar(m, ax=ax, label=label, pad=0.01)


def lower_wall(run):
    cen, v = fields(run)
    t = v["temperature"]
    y0 = cen[:, 1].min()
    low = np.abs(cen[:, 1] - y0) < 1e-9
    xs = np.unique(np.round(cen[low, 0], 9))
    tm = np.array([t[low & (np.abs(cen[:, 0] - x) < 1e-9)].mean() for x in xs])
    return xs * 1e3, tm - 273.15


def picture(wet, dry, out):
    hw, pw = report(wet)
    hd, pd = report(dry)
    fig, axs = plt.subplots(3, 1, figsize=(11, 8.4), dpi=150, constrained_layout=True,
                            gridspec_kw={"height_ratios": [1.0, 1.0, 1.3]})
    surface(axs[0], fig, dry, "wetness", "YlGnBu", 0.0, 1.0, "wetted share",
            f"Dry-out: {100 * pd['dry_fraction']:.1f} % of the wick surface dry, saturation down to "
            f"{pd['saturation_min']:.2f} (100 µm pores, {tilt(dry):.0f}° with the chips up, "
            f"{hd['heat_load']:.0f} W)")
    flux = faces(dry, pd["interface"])["mass_flux"] * 1e3
    top = np.nanpercentile(np.abs(flux), 99)
    surface(axs[1], fig, dry, "mass_flux", "RdBu_r", -top, top,
            "mass flux (g/(m² s))",
            "Where the water evaporates (red, +) and condenses (blue, −): nothing evaporates where the wick is dry",
            scale=1e3)
    ax = axs[2]
    for run, h, p, col, name in ((wet, hw, pw, WET, "wick kept wet (dry_out = false)"),
                                 (dry, hd, pd, DRY, "with dry-out")):
        x, t = lower_wall(run)
        ax.plot(x, t, color=col, lw=2, label=f"{name}: hottest {h['uniformity']['wall_range'][1] - 273.15:.1f} °C, "
                f"R_th {h['thermal_resistance']:.3f} K/W")
    ax.axhline(pd["saturation_temperature"] - 273.15, color="0.3", lw=1.1, ls="--",
               label=f"saturation {pd['saturation_temperature'] - 273.15:.2f} °C")
    for x0, x1 in ((10, 25), (35, 50)):
        ax.axvspan(x0, x1, color="0.85", lw=0, zorder=0)
    ax.text(17.5, 0.02, "CPU", transform=ax.get_xaxis_transform(), ha="center", fontsize=8, color="0.3")
    ax.text(42.5, 0.02, "GPU", transform=ax.get_xaxis_transform(), ha="center", fontsize=8, color="0.3")
    ax.set_xlim(0, 180)
    rise = 180 * np.sin(np.radians(tilt(dry)))
    ax.set_xlabel(f"along the pipe, x (mm); the evaporator end at x = 0, {rise:.0f} mm above the condenser end")
    ax.set_ylabel("lower wall (°C)")
    ax.grid(alpha=0.3, color="0.8")
    ax.legend(fontsize=8.5, loc="upper right", frameon=False)
    ax.set_title("The lower copper wall along the pipe (mean over the width)", fontsize=10)
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def wet_run(run):
    """Whether the run kept its wick wet (`dry_out = false`)."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    pcs = [i.get("phase_change", {}) for i in case.get("interfaces", {}).values()]
    return any(pc.get("dry_out") is False for pc in pcs)


def series(runs):
    rows = sorted(((tilt(r),) + report(r) for r in runs), key=lambda x: x[0])
    phi = np.array([r[0] for r in rows])
    dry = np.array([100 * (r[2].get("dry_fraction") or 0.0) for r in rows])
    hot = np.array([r[1]["uniformity"]["wall_range"][1] - 273.15 for r in rows])
    cap = np.array([r[1]["limits"]["capillary"] for r in rows])
    load = rows[0][1]["heat_load"]
    return phi, dry, hot, cap, load


def over_tilt(runs, out):
    phi, dry, hot, cap, load = series([r for r in runs if not wet_run(r)])
    wet = [r for r in runs if wet_run(r)]
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), dpi=150, constrained_layout=True)
    style = dict(lw=2, ms=8, markeredgecolor="white", markeredgewidth=1.2)
    axs[0].plot(phi, dry, "-o", color=DRY, **style)
    axs[0].set_ylabel("dry share of the wick surface (%)")
    axs[1].plot(phi, hot, "-o", color=DRY, label="with dry-out", **style)
    hw = None
    if wet:
        pw, _, hw, _, _ = series(wet)
        axs[1].plot(pw, hw, "-s", color=WET, label="wick kept wet (dry_out = false)", **style)
        axs[1].legend(fontsize=8.5, frameon=False, loc="center left")
        axs[1].set_ylim(min(hw.min(), hot.min()) - 10, None)
    axs[1].set_ylabel("hottest wall temperature (°C)")
    # the tilt at which the classic capillary limit falls to the load
    over = np.nonzero(cap < load)[0]
    at = None
    if len(over) and over[0] > 0:
        k = over[0]
        at = phi[k - 1] + (load - cap[k - 1]) * (phi[k] - phi[k - 1]) / (cap[k] - cap[k - 1])
    for ax in axs:
        ax.set_xlabel("tilt (degrees; the chips up)")
        ax.grid(alpha=0.3, color="0.8")
        line = ax.lines[0]
        for k, (a, y) in enumerate(zip(line.get_xdata(), line.get_ydata())):
            # on the temperatures only where dry-out departs from the wet wick
            if ax is axs[1] and hw is not None and abs(y - hw[min(k, len(hw) - 1)]) < 2.0:
                continue
            ax.annotate(f"{y:.1f}", (a, y), xytext=(-6, 6), textcoords="offset points", ha="right",
                        fontsize=8, color="0.25")
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 0.08 * (hi - lo))
        if at is not None:
            ax.axvline(at, color="0.35", lw=1.1, ls="--")
            ax.text(at, 0.97, f" classic capillary limit\n below {load:.0f} W", transform=ax.get_xaxis_transform(),
                    va="top", ha="left", fontsize=7.5, color="0.3")
    if hw is not None:
        axs[1].annotate(f"wet wick: {hw.max():.1f} °C at every tilt", (pw[-1], hw[-1]), xytext=(0, 9),
                        textcoords="offset points", ha="right", fontsize=8, color="0.25")
    fig.suptitle(f"The tilted pipe with 100 µm pores at {load:.0f} W: beyond its capillary limit the wick "
                 "drains, and the wall over the chips heats up", fontsize=10)
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def main(argv):
    if len(argv) < 4:
        sys.exit(__doc__)
    out = argv[1]
    os.makedirs(out, exist_ok=True)
    picture(argv[2], argv[3], os.path.join(out, "heat_pipe_dryout.png"))
    if len(argv) >= 7:
        over_tilt(argv[4:], os.path.join(out, "heat_pipe_dryout_tilt.png"))


if __name__ == "__main__":
    main(sys.argv)
