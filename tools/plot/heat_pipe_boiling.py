"""The boiling limit of a heat pipe (stage HP8, step 31) in one picture.

heat_pipe_boiling.png, from runs of heat_pipe_flat_3d.toml (or
heat_pipe_flat_3d_boiling.toml) with several `nucleation_radius` values:
left, the heat transport limits over the radius of the vapour nuclei in
the wall (the boiling limit from each run; the other limits do not depend
on it) with the load; right, the superheat of the lower copper wall along
the pipe (the middle of the width) against the superheat at which bubbles
grow in the wick for each radius, T_sat(p_l + 2σ/r_n) − T₀, with the
face where each run decides its boiling limit.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.heat_pipe_boiling OUT_DIR RUN [RUN ...]

Each RUN is the output directory of a run; the radius comes from its
case.resolved.toml (default 2.54e-7 m).
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.heat_pipe_report import fields, report

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11
    import tomli as tomllib

# the categorical slots of the heat pipe limits (tools/plot/heat_pipe_tilt.py)
LIMITS = (("capillary", "#257de0", "o", "capillary (wick)"),
          ("sonic", "#f47230", "s", "sonic (Levy)"),
          ("entrainment", "#00b894", "^", "entrainment (Cotter)"),
          ("viscous", "#f2a600", "D", "viscous (Busse)"),
          ("boiling", "#ee7fac", "v", "boiling (wall superheat)"))
DEFAULT_RADIUS = 2.54e-7


def radius(run):
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    for i in case.get("interfaces", {}).values():
        pc = i.get("phase_change")
        if pc:
            return pc.get("nucleation_radius", DEFAULT_RADIUS)
    return DEFAULT_RADIUS


def lower_wall(run, t0):
    """The superheat of the copper cells of the lower wall along x at the
    middle of the width (the smallest z)."""
    cen, v = fields(run)
    t = v["temperature"]
    y0, z0 = cen[:, 1].min(), cen[:, 2].min()
    row = (np.abs(cen[:, 1] - y0) < 1e-9) & (np.abs(cen[:, 2] - z0) < 1e-9)
    order = np.argsort(cen[row, 0])
    return cen[row, 0][order] * 1e3, t[row][order] - t0


def picture(runs, out):
    rows = sorted(((radius(r), r) + report(r) for r in runs), key=lambda x: x[0])
    if not all(h.get("boiling") for _, _, h, _ in rows):
        sys.exit("a run has no boiling block in result.json (stage HP8)")
    rn = np.array([r[0] for r in rows]) * 1e6
    h0 = rows[0][2]
    load = h0["heat_load"]
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.0), dpi=150, constrained_layout=True,
                            gridspec_kw={"width_ratios": [1.0, 1.25]})
    ax = axs[0]
    for name, col, mark, label in LIMITS:
        if name == "boiling":
            q = np.array([r[2]["limits"]["boiling"] for r in rows])
            ax.plot(rn, q, "-" + mark, color=col, lw=2, ms=8, markeredgecolor="white", markeredgewidth=1.2,
                    label=label, zorder=3)
            for x, y in zip(rn, q):
                ax.annotate(f"{y:.0f} W", (x, y), xytext=(6, 4), textcoords="offset points", fontsize=8,
                            color="0.25")
        else:
            v = h0["limits"].get(name)
            if v:
                ax.axhline(v, color=col, lw=1.6, label=f"{label}: {v:.0f} W")
    ax.axhline(load, color="0.25", lw=1.2, ls=":", label=f"load {load:.0f} W")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("radius of the vapour nuclei in the wall, r_n (µm)")
    ax.set_ylabel("heat transport limit (W)")
    ax.grid(alpha=0.3, color="0.8", which="both")
    ax.legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3)
    ax.set_title("The limits of the pipe over the nucleation radius", fontsize=10, loc="left")

    ax = axs[1]
    t0 = rows[0][3]["saturation_temperature"]
    x, dt = lower_wall(rows[0][1], t0)
    ax.plot(x, dt, color="#257de0", lw=2.2, label="lower copper wall, middle of the width")
    seq = plt.get_cmap("RdPu")(np.linspace(0.45, 0.95, len(rows)))
    for (r, _, h, _), col in zip(rows, seq):
        b = h["boiling"]
        if b["nucleation_superheat"] > 1.6 * dt.max():
            continue
        ax.axhline(b["nucleation_superheat"], color=col, lw=1.3, ls="--")
        ax.text(178, b["nucleation_superheat"], f"bubbles grow above {b['nucleation_superheat']:.1f} K "
                f"(r_n = {r * 1e6:g} µm)", ha="right", va="bottom", fontsize=7.5, color="0.25")
    b = h0["boiling"]
    ax.plot([b["at"][0] * 1e3], [b["wall_superheat"]], "o", ms=9, color="#ee7fac", markeredgecolor="white",
            markeredgewidth=1.4, zorder=4)
    ax.annotate(f"decides the limit: {b['wall_superheat']:.1f} K", (b["at"][0] * 1e3, b["wall_superheat"]),
                xytext=(14, -16), textcoords="offset points", fontsize=8, color="0.25")
    for x0, x1, name in ((10, 25, "CPU"), (35, 50, "GPU")):
        ax.axvspan(x0, x1, color="0.88", lw=0, zorder=0)
        ax.text((x0 + x1) / 2, 0.02, name, transform=ax.get_xaxis_transform(), ha="center", fontsize=8,
                color="0.3")
    ax.set_xlim(0, 180)
    ax.set_ylim(min(0.0, dt.min()) - 0.5, None)
    ax.set_xlabel("along the pipe, x (mm)")
    ax.set_ylabel(f"superheat over T_sat = {t0 - 273.15:.2f} °C (K)")
    ax.grid(alpha=0.3, color="0.8")
    ax.legend(fontsize=8, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.8))
    ax.set_title(f"Where bubbles would grow at {load:.0f} W: the wall superheat against the nucleation "
                 "superheat", fontsize=10, loc="left")
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    os.makedirs(argv[1], exist_ok=True)
    picture(argv[2:], os.path.join(argv[1], "heat_pipe_boiling.png"))


if __name__ == "__main__":
    main(sys.argv)
