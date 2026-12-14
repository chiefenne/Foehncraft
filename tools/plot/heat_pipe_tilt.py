"""A heat pipe against gravity (stage HP6, step 31) in two pictures.

heat_pipe_tilt_capillary.png: the wick surface of heat_pipe_flat_3d_tilted
unrolled (the pipe axis across, the way round the vapour core down: the
lower face, the side face, the upper face), coloured by the capillary
pressure p_v - p_l over the wick's limit 2σ/r, for several tilts. From the
`phase_<interface>.csv` file each run writes.

heat_pipe_tilt_limits.png: the heat transport limits of the `heat_pipe`
block over the tilt, with the one-dimensional estimate of the capillary
limit, Q (2σ/r - ρ_l g L sin φ) / Δp_friction, from the flat run.

    pip install matplotlib numpy
    python3 -m tools.plot.heat_pipe_tilt OUT_DIR RUN [RUN ...]

Each RUN is the output directory of one run of the case at one tilt; the
tilt comes from the gravity vector in its case.resolved.toml (positive:
the evaporator, at x = 0, up).
"""
import csv
import json
import math
import os
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
import numpy as np

from tools.plot.colormaps import RAINBOW

# the categorical order of the limits in all heat pipe pictures
LIMITS = (("capillary", "#257de0", "o", "capillary (wick)"),
          ("sonic", "#f47230", "s", "sonic (Levy)"),
          ("entrainment", "#00b894", "^", "entrainment (Cotter)"),
          ("viscous", "#f2a600", "D", "viscous (Busse)"))


def tilt(run):
    """The tilt (degrees, evaporator up) of a run from its gravity vector."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    g = case.get("gravity", {}).get("vector")
    if g is None:
        return None
    return math.degrees(math.atan2(g[0], -g[1]))


def report(run):
    with open(os.path.join(run, "result.json")) as f:
        s = json.load(f)["solves"][0]
    if not s.get("heat_pipe"):
        sys.exit(f"{run}/result.json has no heat_pipe block; it has {sorted(s.keys())}")
    return s["heat_pipe"][0], s["phase_change"][0]


def faces(run, name):
    path = os.path.join(run, f"phase_{name}.csv")
    if not os.path.exists(path):
        have = [f for f in os.listdir(run) if f.startswith("phase_")]
        sys.exit(f"{run} has no phase_{name}.csv; it has {have}")
    with open(path) as f:
        rows = [r for r in csv.reader(line for line in f if not line.startswith("#"))]
    head, body = rows[0], np.array(rows[1:], dtype=float)
    need = ["x", "y", "z", "capillary"]
    miss = [n for n in need if n not in head]
    if miss:
        sys.exit(f"phase_{name}.csv has no {miss}; it has {head}")
    return {n: body[:, head.index(n)] for n in head}


def unrolled(f):
    """Pipe axis (mm) and the way round the core (mm) of the faces on the
    lower, side and upper face of the core (the end faces left out)."""
    x, y, z = f["x"], f["y"], f["z"]
    ylo, yhi, zhi = y.min(), y.max(), z.max()
    tol = 1e-9
    s = np.full(x.shape, np.nan)
    low, up, side = np.abs(y - ylo) < tol, np.abs(y - yhi) < tol, np.abs(z - zhi) < tol
    s[low] = z[low]
    s[side & ~low & ~up] = zhi + (y - ylo)[side & ~low & ~up]
    s[up] = zhi + (yhi - ylo) + (zhi - z[up])
    keep = ~np.isnan(s)
    return x[keep] * 1e3, s[keep] * 1e3, keep, (zhi * 1e3, (zhi + yhi - ylo) * 1e3, (2 * zhi + yhi - ylo) * 1e3)


def capillary_maps(runs, out):
    chosen = [r for r in runs if r[0] is not None]
    fig, axes = plt.subplots(len(chosen), 1, figsize=(11, 1.55 * len(chosen) + 1.3), dpi=150,
                             sharex=True, constrained_layout=True)
    axes = np.atleast_1d(axes)
    m = None
    for ax, (phi, run, h, p) in zip(axes, chosen):
        f = faces(run, p["interface"])
        xs, ss, keep, (s1, s2, s3) = unrolled(f)
        v = f["capillary"][keep] / p["capillary_limit"]
        m = ax.tripcolor(xs, ss, v, cmap=RAINBOW, vmin=0.0, vmax=1.0, shading="gouraud")
        for s in (s1, s2):
            ax.axhline(s, color="w", lw=0.6, alpha=0.7)
        ax.set_ylim(ss.min(), ss.max())
        ax.set_xlim(xs.min(), xs.max())
        ax.set_yticks([s1 / 2, (s1 + s2) / 2, (s2 + s3) / 2], ["lower", "side", "upper"], fontsize=8)
        where = ("chips down" if phi < -0.5 else "flat" if abs(phi) < 0.5 else "chips up")
        ax.set_title(f"tilt {phi:+.0f}° ({where}): head {p['gravity_head']:.0f} Pa, capillary use "
                     f"{p['capillary_use']:.2f}, capillary limit {h['limits']['capillary']:.0f} W",
                     fontsize=9, loc="left")
        # the chips and the fin stack sit on the outer lower face, below
        # the lower face of the core
        for x0, x1, name in ((10, 25, "CPU"), (35, 50, "GPU"), (110, 180, "fin stack")):
            ax.plot([x0, x1], [ss.min() + 0.15] * 2, color="white", lw=3, solid_capstyle="butt")
            ax.text((x0 + x1) / 2, ss.min() + 0.4, name, ha="center", va="bottom", fontsize=7, color="white",
                    path_effects=[patheffects.withStroke(linewidth=2, foreground="0.15")])
    axes[-1].set_xlabel("along the pipe, x (mm); the evaporator end at x = 0")
    cb = fig.colorbar(m, ax=axes, shrink=0.9, pad=0.01)
    cb.set_label("capillary pressure p_v − p_l over 2σ/r")
    fig.suptitle("The wick surface of the flat 3D pipe, unrolled: what the wick has to hold at 20 W "
                 "(half model)", fontsize=10)
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def limits_over_tilt(runs, out):
    rows = sorted((r for r in runs if r[0] is not None), key=lambda r: r[0])
    phi = np.array([r[0] for r in rows])
    fig, ax = plt.subplots(figsize=(9, 5.4), dpi=150, constrained_layout=True)
    for key, col, mk, label in LIMITS:
        y = np.array([r[2]["limits"].get(key) or np.nan for r in rows])
        ax.plot(phi, y, "-", color=col, lw=2, marker=mk, ms=8, label=label,
                markeredgecolor="white", markeredgewidth=1.2)
        ax.annotate(label.split(" (")[0], (phi[-1], y[-1]), xytext=(6, 0), textcoords="offset points",
                    va="center", fontsize=8, color="0.2")
    # the 1D estimate from the flat run: the friction scales with the load,
    # the head ρ_l g L sin φ does not
    flat = min(rows, key=lambda r: abs(r[0]))
    h0, p0 = flat[2], flat[3]
    limit = p0["capillary_limit"]
    friction = p0["capillary_use"] * limit - p0["gravity_head"]
    rho_l = 984.7
    length = 0.1786
    a = np.linspace(phi.min(), phi.max(), 200)
    est = h0["heat_load"] * (limit - rho_l * 9.81 * length * np.sin(np.radians(a))) / friction
    ax.plot(a, est, color="0.35", lw=1.4, ls="--",
            label="capillary, 1D: Q (2σ/r − ρ_l g L sin φ) / Δp_friction")
    load = h0["heat_load"]
    ax.axhline(load, color="0.1", lw=1.2, ls=":", label=f"load {load:.0f} W (half model)")
    ax.set_yscale("log")
    ax.set_ylim(load / 2, 3e3)
    ax.set_xlim(phi.min() - 5, phi.max() + 22)
    ax.set_xlabel("tilt φ (degrees; positive: the evaporator up, the water climbs)")
    ax.set_ylabel("heat transport limit (W)")
    ax.set_title("Heat transport limits of the flat 3D pipe over its tilt (one run per tilt, "
                 "each point from the resolved fields)", fontsize=10)
    ax.grid(alpha=0.3, which="both", color="0.8")
    ax.legend(fontsize=8, loc="upper left", ncol=2, frameon=False)
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    out, runs = argv[1], argv[2:]
    os.makedirs(out, exist_ok=True)
    data = []
    for r in runs:
        h, p = report(r)
        data.append((tilt(r), r, h, p))
    maps = [d for d in data if d[0] is not None and round(d[0]) in (-30, 0, 30, 90)] or data[:4]
    capillary_maps(sorted(maps, key=lambda d: d[0]), os.path.join(out, "heat_pipe_tilt_capillary.png"))
    if len(data) >= 3:
        limits_over_tilt(data, os.path.join(out, "heat_pipe_tilt_limits.png"))


if __name__ == "__main__":
    main(sys.argv)
