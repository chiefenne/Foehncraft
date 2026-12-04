"""A flat heat pipe: wall, wick and vapour core (step 31, D401).

heat_pipe_flat_slab.png, from the output directory of
heat_pipe_flat_slab.toml: the temperature in the wall, the wick and the
vapour, the velocity along the pipe (vapour towards the condenser, liquid
back in the wick, on a scale of its own) and, along the wick surface, the
mass flux that evaporates and condenses with the pressures of the vapour
and of the liquid, whose difference the menisci of the wick have to hold.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.heat_pipe_flat_slab OUT_DIR RUN

The fields are drawn as smooth filled contours with a few isolines. Any
mesh of the slab works (heat_pipe_flat_slab_medium.toml, _fine.toml).
"""
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW

WALL, WICK = 0.3e-3, 0.8e-3  # y of wall | wick and of wick | core (m)


def fields(run):
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8)
        data = g["CellData"]
        need = ["temperature", "velocity_x", "velocity_y", "pressure", "density"]
        miss = [n for n in need if n not in data]
        if miss:
            sys.exit(f"fields.vtkhdf has no {miss}; it has {sorted(data.keys())}")
        v = {n: data[n][:] for n in need}
    cen = pts[cells].mean(axis=1)
    xs = np.unique(np.round(cen[:, 0], 9))
    ys = np.unique(np.round(cen[:, 1], 9))
    order = np.lexsort((np.round(cen[:, 0], 9), np.round(cen[:, 1], 9)))
    grid = {n: a[order].reshape(len(ys), len(xs)) for n, a in v.items()}
    xe = np.unique(np.round(pts[:, 0], 9))
    ye = np.unique(np.round(pts[:, 1], 9))
    return xs, ys, xe, ye, grid


def filled(ax, xs, ys, v, x_edge, y_edge, levels=48):
    """Smooth filled contours of cell values, carried to the edges of the block."""
    x = np.concatenate([[x_edge[0]], xs, [x_edge[1]]])
    y = np.concatenate([[y_edge[0]], ys, [y_edge[1]]])
    w = np.pad(v, 1, mode="edge")
    lo, hi = float(np.nanmin(v)), float(np.nanmax(v))
    m = ax.contourf(x * 1e3, y * 1e3, w, levels=np.linspace(lo, hi, levels + 1), cmap=RAINBOW)
    ax.contour(x * 1e3, y * 1e3, w, levels=np.linspace(lo, hi, 13)[1:-1], colors="k", linewidths=0.3, alpha=0.5)
    return m


def lines(ax):
    for y in (WALL, WICK):
        ax.axhline(y * 1e3, color="k", lw=0.7)
    ax.set_ylabel("y (mm)")


def main(argv):
    if len(argv) != 2:
        sys.exit(__doc__)
    out, run = argv
    xs, ys, xe, ye, g = fields(run)
    with open(os.path.join(run, "flow.json")) as f:
        ph = json.load(f)["solves"][0]["phase_change"][0]
    X, Y = xe * 1e3, ye * 1e3
    fig, axs = plt.subplots(4, 1, figsize=(11, 10.5), dpi=150, constrained_layout=True)

    ax = axs[0]
    m = filled(ax, xs, ys, g["temperature"], (xe[0], xe[-1]), (ye[0], ye[-1]))
    fig.colorbar(m, ax=ax, label="temperature (K)", pad=0.01, format="%.2f")
    lines(ax)
    ax.set_title(
        "Flat heat pipe (lower half), 1 W: copper wall, wick with water, vapour at "
        f"{ph['saturation_temperature']:.2f} K, {ph['saturation_pressure'] / 1e3:.2f} kPa; height stretched",
        fontsize=11,
    )
    for x0, x1, name in ((0, 20, "heated, 50 kW/m²"), (20, 70, "adiabatic"), (70, 100, "cooled, h = 1500 W/(m² K) to 300 K")):
        ax.annotate(name, ((x0 + x1) / 2, -0.02), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=8)
        if x0:
            ax.axvline(x0, ymax=0.06, color="k", lw=0.7)
    ax.set_xticklabels([])

    core = ys > WICK
    wick = (ys > WALL) & (ys < WICK)
    ax = axs[1]
    m = filled(ax, xs, ys[core], g["velocity_x"][core], (xe[0], xe[-1]), (WICK, ye[-1]))
    fig.colorbar(m, ax=ax, label="vapour velocity u (m/s)", pad=0.01, format="%.1f")
    lines(ax)
    ax.set_ylim(Y[0], Y[-1])
    ax.text(50, 0.4, "wick and wall: see below", ha="center", va="center", fontsize=8)

    ax = axs[2]
    ul = -g["velocity_x"][wick] * 1e3
    m = filled(ax, xs, ys[wick], ul, (xe[0], xe[-1]), (WALL, WICK))
    fig.colorbar(m, ax=ax, label="liquid velocity −u (mm/s),\nback to the heated end", pad=0.01, format="%.2f")
    ax.set_ylabel("y (mm), wick")
    ax.set_xticklabels([])

    ax = axs[3]
    j = np.where(core)[0][0]  # first row of vapour cells
    # the mass flux through the wick surface from the continuity of the
    # liquid column below it (exact for the discrete solution)
    k = np.where(wick)[0]
    dy = np.diff(ye)[k]
    q = (g["density"][k] * g["velocity_x"][k] * dy[:, None]).sum(axis=0)  # kg/(m s) along x
    qf = np.concatenate([[0.0], 0.5 * (q[1:] + q[:-1]), [0.0]])
    flux = -np.diff(qf) / np.diff(xe)
    ax.fill_between(xs * 1e3, flux * 1e3, 0, where=flux > 0, interpolate=True, color="#d1495b", alpha=0.6, label="evaporation")
    ax.fill_between(xs * 1e3, flux * 1e3, 0, where=flux < 0, interpolate=True, color="#30638e", alpha=0.6, label="condensation")
    ax.set_ylabel("mass flux at the wick surface (g/(m² s))")
    ax.set_xlabel("x (mm)")
    ax.set_xlim(X[0], X[-1])
    ax2 = ax.twinx()
    pv = g["pressure"][j]
    pl = g["pressure"][k[-1]]
    ref = pv.max()
    ax2.plot(xs * 1e3, pv - ref, color="k", lw=1.5, label="vapour pressure")
    ax2.plot(xs * 1e3, pl - pl.max() + (pv[-1] - ref), color="k", lw=1.5, ls="--", label="liquid pressure (flat meniscus at the wet end)")
    if ph.get("capillary_limit"):
        ax2.axhline(-ph["capillary_limit"], color="#d1495b", lw=1, ls=":", label="capillary limit −2σ/r")
    ax2.set_ylabel("pressure (Pa)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, 0.93), ncol=3)

    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "heat_pipe_flat_slab.png")
    fig.savefig(path)
    print(path)


if __name__ == "__main__":
    main(sys.argv[1:])
