"""The heat pipe report of stage HP4 (step 31, D403) in two pictures.

heat_pipe_report_3d.png, from one run of heat_pipe_flat_3d.toml: the
temperature of the lower copper wall seen from below (with the CPU, the
GPU and the fin stack marked), the speed and the Mach number of the vapour
in the mid-plane of the core, and the wall temperature along the pipe with
the saturation temperature and the two parts of the thermal resistance
from the `heat_pipe` block of result.json.

heat_pipe_limits_map.png, from several runs of the same case at different
temperatures of the cooling air: the heat transport limits of the
`heat_pipe` block (capillary, sonic, entrainment, viscous) over the
saturation temperature each run settled at, and the load.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.heat_pipe_report OUT_DIR RUN [SWEEP_RUN ...]

RUN is the output directory of the case; the SWEEP_RUNs are those of the
sweep (the limits map is drawn when there are at least three).
"""
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW, SECOND

NEED = ["temperature", "velocity_x", "velocity_y", "velocity_z", "zone"]


def fields(run):
    """Cell centres and the cell fields of the run's field file."""
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        off = g["Offsets"][:]
        con = g["Connectivity"][:]
        data = g["CellData"]
        miss = [n for n in NEED if n not in data]
        if miss:
            sys.exit(f"fields.vtkhdf has no {miss}; it has {sorted(data.keys())}")
        v = {n: data[n][:] for n in NEED}
    cen = np.array([pts[con[a:b]].mean(axis=0) for a, b in zip(off[:-1], off[1:])])
    return cen, v


def report(run):
    with open(os.path.join(run, "result.json")) as f:
        s = json.load(f)["solves"][0]
    if not s.get("heat_pipe"):
        sys.exit(f"{run}/result.json has no heat_pipe block; it has {sorted(s.keys())}")
    return s["heat_pipe"][0], s["phase_change"][0]


def grid(cen, val, mask, a, b):
    """The cells of `mask` as a 2D array over the axes a, b (structured mesh)."""
    xa = np.unique(np.round(cen[mask, a], 9))
    xb = np.unique(np.round(cen[mask, b], 9))
    out = np.full((len(xb), len(xa)), np.nan)
    ia = np.searchsorted(xa, np.round(cen[mask, a], 9))
    ib = np.searchsorted(xb, np.round(cen[mask, b], 9))
    out[ib, ia] = val[mask]
    return xa, xb, out


def edges(x, lo, hi):
    m = 0.5 * (x[1:] + x[:-1])
    return np.concatenate([[lo], m, [hi]])


def picture(run, out):
    cen, v = fields(run)
    h, p = report(run)
    t = v["temperature"]
    speed = np.sqrt(v["velocity_x"] ** 2 + v["velocity_y"] ** 2 + v["velocity_z"] ** 2)
    length = cen[:, 0].max() + cen[:, 0].min()
    fig, axs = plt.subplots(3, 1, figsize=(11, 8.6), dpi=150, constrained_layout=True,
                            gridspec_kw={"height_ratios": [1.0, 1.0, 1.25]})
    # (a) the lower wall from below: its first cell layer
    y0 = cen[:, 1].min()
    low = np.abs(cen[:, 1] - y0) < 1e-9
    xa, zb, tw = grid(cen, t, low, 0, 2)
    ax = axs[0]
    m = ax.pcolormesh(edges(xa, 0, length) * 1e3, edges(zb, 0, 2 * zb.max() - edges(zb, 0, 0)[-2]) * 1e3,
                      tw - 273.15, cmap=SECOND, shading="flat")
    for x0, x1, name in ((10, 25, "CPU 7.5 W"), (35, 50, "GPU 12.5 W"), (110, 180, "fin stack, air 35 °C")):
        ax.add_patch(plt.Rectangle((x0, 0.05), x1 - x0, zb.max() * 1e3 - 0.1, fill=False, ec="w", lw=1.2, ls="--"))
        ax.text(0.5 * (x0 + x1), zb.max() * 1e3 * 0.55, name, color="w", ha="center", va="center", fontsize=9)
    ax.set_title("Lower copper wall seen from below (half width, symmetry plane at z = 0)", fontsize=10)
    ax.set_ylabel("z (mm)")
    ax.set_xlim(0, length * 1e3)
    fig.colorbar(m, ax=ax, label="wall temperature (°C)", pad=0.01)
    # (b) the vapour in the plane next to the symmetry plane
    core = v["zone"] == np.max(v["zone"])
    zs = np.unique(np.round(cen[core, 2], 9))
    mid = core & (np.abs(cen[:, 2] - zs[0]) < 1e-9)
    xa, yb, sp = grid(cen, speed, mid, 0, 1)
    ax = axs[1]
    m = ax.pcolormesh(xa * 1e3, yb * 1e3, sp, cmap=RAINBOW, shading="gouraud")
    ax.set_title(
        f"Vapour speed next to the symmetry plane: up to {np.nanmax(sp):.1f} m/s, "
        f"Mach {h['vapour_mach']:.3f} (the sonic limit is Mach 1 at the end of the evaporator)",
        fontsize=10)
    ax.set_ylabel("y (mm)")
    ax.set_xlim(0, length * 1e3)
    fig.colorbar(m, ax=ax, label="speed (m/s)", pad=0.01)
    # (c) the wall temperature along the pipe, lower and upper wall
    ax = axs[2]
    y1 = cen[:, 1].max()
    for sel, name, col in ((low, "lower wall (chips, fin stack)", "#d1495b"),
                           (np.abs(cen[:, 1] - y1) < 1e-9, "upper wall", "#2e86ab")):
        xs = np.unique(np.round(cen[sel, 0], 9))
        tm = [t[sel & (np.abs(cen[:, 0] - x) < 1e-9)].mean() for x in xs]
        ax.plot(xs * 1e3, np.array(tm) - 273.15, color=col, lw=2, label=name)
    ts = p["saturation_temperature"] - 273.15
    ax.axhline(ts, color="#3a3a3a", lw=1.2, ls="--", label=f"saturation {ts:.2f} °C")
    te, tc = h["evaporator_temperature"] - 273.15, h["condenser_temperature"] - 273.15
    ax.axhline(te, color="#ef8a17", lw=1.0, ls=":", label=f"chips, mean {te:.2f} °C")
    ax.axhline(tc, color="#4f9d69", lw=1.0, ls=":", label=f"fin stack, mean {tc:.2f} °C")
    q = h["heat_load"]
    ax.text(0.985, 0.95,
            f"Q = {q:.2f} W\nR_th = {h['thermal_resistance']:.3f} K/W\n"
            f"  evaporator side {h['evaporator_resistance']:.3f}\n  condenser side {h['condenser_resistance']:.3f}\n"
            f"k_eq = {h['equivalent_conductivity']:.3g} W/(m K)  (copper 400)\n"
            f"wall spread {h['uniformity']['wall_spread']:.2f} K",
            transform=ax.transAxes, ha="right", va="top", fontsize=9, family="monospace",
            bbox=dict(fc="w", ec="0.7"))
    ax.set_xlabel("x along the pipe (mm)")
    ax.set_ylabel("temperature (°C)")
    ax.set_xlim(0, length * 1e3)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper center", fontsize=8.5, ncol=2, frameon=True)
    ax.set_title("Wall temperature along the pipe (mean over the width)", fontsize=10)
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def limits_map(runs, out):
    rows = []
    for r in runs:
        h, p = report(r)
        rows.append((p["saturation_temperature"], h))
    rows.sort(key=lambda x: x[0])
    ts = np.array([r[0] for r in rows]) - 273.15
    fig, ax = plt.subplots(figsize=(9, 5.6), dpi=150, constrained_layout=True)
    # the categorical order of the limits in all heat pipe pictures
    styles = (("capillary", "#257de0", "o", "capillary (wick, 2σ/r)"),
              ("sonic", "#f47230", "s", "sonic (Levy)"),
              ("entrainment", "#00b894", "^", "entrainment (Cotter)"),
              ("viscous", "#f2a600", "D", "viscous (Busse, resolved Δp_v)"))
    lowest = np.full(len(rows), np.inf)
    for key, col, mk, label in styles:
        y = np.array([r[1]["limits"].get(key) or np.nan for r in rows])
        lowest = np.fmin(lowest, y)
        ax.plot(ts, y, "-", color=col, lw=2, marker=mk, ms=8, label=label,
                markeredgecolor="white", markeredgewidth=1.2)
        # the name at the last point inside the plot
        top = max(np.nanmax([r[1]["limits"]["sonic"] for r in rows]), 2e3) * 1.5
        k = max(i for i in range(len(y)) if np.isfinite(y[i]) and y[i] < top)
        ax.annotate(key, (ts[k], y[k]), xytext=(6, 0) if k == len(y) - 1 else (8, -4),
                    textcoords="offset points", va="center", fontsize=8, color="0.2")
    load = rows[0][1]["heat_load"]
    ax.fill_between(ts, 1e-3, lowest, color="#4f9d69", alpha=0.12, label="the pipe works")
    ax.axhline(load, color="k", lw=1.4, ls="--", label=f"load {load:.0f} W (half model)")
    ax.set_yscale("log")
    ax.set_ylim(load / 4, max(np.nanmax([r[1]["limits"]["sonic"] for r in rows]), 2e3) * 1.5)
    ax.set_xlim(ts[0] - 3, ts[-1] + 12)
    ax.set_xlabel("saturation temperature the pipe settles at (°C)")
    ax.set_ylabel("heat transport limit (W)")
    ax.set_title("Heat transport limits of the flat 3D pipe over its operating temperature\n"
                 "(one run per air temperature of the fin stack; each point from the resolved fields)",
                 fontsize=10)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=9, loc="lower right")
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    out, run, *sweep = argv
    os.makedirs(out, exist_ok=True)
    picture(run, os.path.join(out, "heat_pipe_report_3d.png"))
    if len(sweep) >= 3:
        limits_map(sweep, os.path.join(out, "heat_pipe_limits_map.png"))


if __name__ == "__main__":
    main(sys.argv[1:])
