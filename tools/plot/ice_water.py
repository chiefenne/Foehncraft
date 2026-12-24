"""Ice in a store, in a pipe and on a cold wall (melting stage I1).

ice_store.png: ice that grows around five cold pipes in a tank, the
temperature and the speed of the water at four times.
ice_front_convection.png: the steady ice on a cold wall beside warm water,
the field and its thickness over the height against the measurement of Wang,
Jiang, Du, Sun & Calzavarini (arXiv 2012.12078, figure 2, 10 °C).
freezing_pipe.png: the steady ice in a cold pipe, the field and the radius
that is left against Graetz's heat transfer.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.ice_water OUT_DIR STORE FRONT PIPE

with the output directories of ice_store.toml, ice_front_convection.toml and
freezing_pipe.toml.
"""
import glob
import os
import re
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.melting import case

ICE = "#dbe9f2"
# read off the figure: thickness of the ice and height, both over the side
MEASURED = np.array([
    (0.144, 0.0), (0.208, 0.273), (0.211, 0.290), (0.220, 0.335), (0.239, 0.471), (0.241, 0.496), (0.243, 0.528),
    (0.244, 0.550), (0.242, 0.587), (0.2395, 0.626), (0.236, 0.647), (0.222, 0.689), (0.205, 0.710), (0.195, 0.716),
    (0.176, 0.725), (0.150, 0.749), (0.127, 0.786), (0.095, 0.850), (0.074, 0.934), (0.060, 0.997),
])


def outlines(path):
    """The cells of a mesh one layer thick in z as polygons, and the data."""
    with h5py.File(path) as f:
        g = f["VTKHDF/internal"]
        points = g["Points"][:]
        start, node = g["Offsets"][:], g["Connectivity"][:]
        data = {k: v[:] for k, v in g["CellData"].items()}
    cells = []
    for a, b in zip(start[:-1], start[1:]):
        p = points[node[a:b]]
        p = np.unique(p[p[:, 2] <= p[:, 2].min() + 1e-9][:, :2], axis=0)
        c = p.mean(axis=0)
        cells.append(p[np.argsort(np.arctan2(p[:, 1] - c[1], p[:, 0] - c[0]))] * 1e3)
    return cells, data


def steps(run):
    found = glob.glob(os.path.join(run, "fields_*.vtkhdf"))
    if not found:
        sys.exit(f"no fields_<step>.vtkhdf in {run}")
    return sorted(int(re.search(r"(\d+)\.vtkhdf", p)[1]) for p in found)


def paint(ax, cells, values, colours, limits):
    pc = PolyCollection(cells, array=values, cmap=colours, edgecolors="face", linewidths=0.2)
    pc.set_clim(*limits)
    ax.add_collection(pc)
    ax.set_aspect("equal")
    return pc


def ice_over(ax, cells, liquid):
    """The ice on top, as opaque as its share of the cell."""
    solid = np.clip(1.0 - liquid, 0.0, 1.0)
    keep = np.flatnonzero(solid > 0.01)
    colour = np.tile(matplotlib.colors.to_rgba(ICE), (len(keep), 1))
    colour[:, 3] = solid[keep]
    ax.add_collection(PolyCollection([cells[k] for k in keep], facecolors=colour, edgecolors="none", antialiaseds=False))


def store(out, run, times=(120.0, 480.0, 1800.0, 7200.0)):
    dt = case(run)["time"]["time_step"]
    kept = steps(run)
    fig, axes = plt.subplots(2, len(times), figsize=(14.0, 6.0), constrained_layout=True, sharex=True, sharey=True)
    for column, t in zip(axes.T, times):
        step = min(kept, key=lambda s: abs(s * dt - t))
        cells, d = outlines(os.path.join(run, f"fields_{step:06d}.vtkhdf"))
        warm = paint(column[0], cells, d["temperature"] - 273.15, "turbo", (-8.0, 6.0))
        speed = np.linalg.norm(d["velocity"], axis=1) * 1e3
        fast = paint(column[1], cells, speed, "viridis", (0.0, 0.8))
        ice_over(column[1], cells, d["liquid_fraction"])
        column[0].set_title(f"{step * dt / 60:.0f} min", fontsize=12)
        column[1].set_xlabel("x (mm)")
        for ax in column:
            ax.set_facecolor("0.35")
            ax.set_xlim(0, 120)
            ax.set_ylim(0, 84)
    for ax in axes[:, 0]:
        ax.set_ylabel("y (mm)")
    fig.colorbar(warm, ax=axes[0, :], label="temperature (°C)", shrink=0.9, pad=0.01)
    fig.colorbar(fast, ax=axes[1, :], label="speed (mm/s), ice pale", shrink=0.9, pad=0.01)
    fig.savefig(os.path.join(out, "ice_store.png"), dpi=100)
    plt.close(fig)


def ordered(run, name):
    """A cell field on the lines of the box mesh, y by x."""
    g = case(run)["mesh"]["generate"]
    with h5py.File(os.path.join(run, "fields.vtkhdf")) as f:
        d = f["VTKHDF/internal/CellData"]
        values = d[name][:][np.argsort(d["OriginalCellIds"][:])]
    return values.reshape(g["cells"][1], g["cells"][0])


def front(out, run):
    cells, d = outlines(os.path.join(run, "fields.vtkhdf"))
    fig, (ax, by) = plt.subplots(1, 2, figsize=(11.0, 5.2), constrained_layout=True)
    speed = np.linalg.norm(d["velocity"], axis=1) * 1e3
    pc = paint(ax, cells, speed, "turbo", (0.0, float(np.quantile(speed, 0.995))))
    ice_over(ax, cells, d["liquid_fraction"])
    fig.colorbar(pc, ax=ax, label="speed (mm/s), ice pale", shrink=0.9)
    ax.set_xlim(0, 240)
    ax.set_ylim(0, 240)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    # the ice of each row of cells, whatever their widths
    wide = np.array([np.ptp(c[:, 0]) for c in cells])
    middle = np.array([(c[:, 1].min() + c[:, 1].max()) / 2 for c in cells]).round(6)
    height, row = np.unique(middle, return_inverse=True)
    thick = np.bincount(row, wide * (1.0 - d["liquid_fraction"])) / np.bincount(row, wide)
    height /= max(c[:, 1].max() for c in cells)
    by.plot(thick, height, color="tab:blue", lw=2, label="run")
    by.plot(MEASURED[:, 0], MEASURED[:, 1], "ko", ms=5, label="measured, Wang et al. (2020)")
    by.set_xlim(0, 0.4)
    by.set_ylim(0, 1)
    by.set_xlabel("thickness of the ice over the side of the cell")
    by.set_ylabel("height over the side of the cell")
    by.legend()
    by.grid(alpha=0.3)
    fig.savefig(os.path.join(out, "ice_front_convection.png"), dpi=110)
    plt.close(fig)


def tridiagonal(low, middle, up, right):
    """The solution of a system of one lower and one upper diagonal."""
    a, b = up / middle, right / middle
    for k in range(1, len(b)):
        pivot = middle[k] - low[k] * a[k - 1]
        a[k] = up[k] / pivot
        b[k] = (right[k] - low[k] * b[k - 1]) / pivot
    for k in range(len(b) - 2, -1, -1):
        b[k] -= a[k] * b[k + 1]
    return b


def graetz(xi, n=300, m=400):
    """The slope of the temperature at the wall (over T_in − T_wall and the
    radius) of a laminar pipe flow at ξ = π α x/Q: finite volumes over the
    radius, implicit in ξ."""
    e = (np.arange(n) + 0.5) / n
    r = np.arange(n + 1) / n
    u = 2.0 * (1.0 - e**2)
    at = np.concatenate([[0.0], np.geomspace(1e-7, max(xi), m)])
    theta, slope = np.ones(n), []
    for d in np.diff(at):
        low, up = -d * r[:-1] * n * n / e, -d * r[1:] * n * n / e
        middle = u - low - up
        middle[-1] = u[-1] - low[-1] + 2.0 * d * n * n / e[-1]
        theta = tridiagonal(low, middle, up, u * theta)
        slope.append(2.0 * theta[-1] * n)
    return np.interp(xi, at[1:], slope)


def left_over(run):
    """x, the radius that the ice leaves over that of the pipe, and the
    exact one."""
    open_ = ordered(run, "liquid_fraction")
    ny, nx = open_.shape
    b = np.arange(ny + 1) / ny
    # the ice sits on the wall: the free share of the cross-section
    ratio = np.sqrt(((b[1:] ** 2 - b[:-1] ** 2)[:, None] * open_).sum(axis=0))
    x = (np.arange(nx) + 0.5) * 0.2 / nx
    diffusivity, flow = 0.57 / 4.2e6, np.pi * 0.01**2 * 0.02
    return x, ratio, np.exp(-(2.2 * 2.0) / (0.57 * 5.0) / graetz(np.pi * diffusivity * x / flow))


def pipe(out, run):
    fig, (ax, by) = plt.subplots(2, 1, figsize=(10.0, 6.4), constrained_layout=True, sharex=True)
    heat = ordered(run, "temperature") - 273.15
    pc = ax.imshow(heat, origin="lower", extent=[0, 200, 0, 10], aspect="auto", cmap="turbo", vmin=-2, vmax=5)
    ax.contour(
        np.linspace(1, 199, heat.shape[1]), np.linspace(0.125, 9.875, heat.shape[0]), heat, levels=[0.0], colors="white"
    )
    fig.colorbar(pc, ax=ax, label="temperature (°C), front white")
    ax.set_ylabel("radius (mm)")
    x, ratio, exact = left_over(run)
    by.plot(x * 1e3, ratio * 10, color="tab:blue", lw=5, alpha=0.6, label="run")
    by.plot(x * 1e3, exact * 10, "k--", lw=1.4, label="Graetz's heat transfer and the ice in balance")
    by.set_ylim(0, 10)
    by.set_xlabel("distance from the start of the cold wall (mm)")
    by.set_ylabel("radius that is left (mm)")
    by.legend()
    by.grid(alpha=0.3)
    fig.savefig(os.path.join(out, "freezing_pipe.png"), dpi=110)
    plt.close(fig)


def main():
    if len(sys.argv) != 5 or "-h" in sys.argv:
        sys.exit(__doc__)
    out, tank, wall, cold = sys.argv[1:]
    store(out, tank)
    front(out, wall)
    pipe(out, cold)


if __name__ == "__main__":
    main()
