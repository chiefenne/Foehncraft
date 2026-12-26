"""ECN Spray A as a dense spray (stage SA4 part 2, D316; gallery and recipe
527): the exchange over a sphere of fixed radius on two meshes.

spray_a_dense.png: left, the n-dodecane vapour mass fraction next to the
symmetry plane z = 0 at the end of the run with the droplets (at their
distance from the axis) as dots, and the gas temperature, the 0.5 mm mesh
above the axis and the 0.25 mm mesh below it; right, the liquid length (PLV
0.2·10⁻³ mm³/mm²) and the vapour penetration (0.1 %) over time, also of the
runs with the exchange in the parcel's own cell up to their
divergence.
spray_a_dense_gas.png: the gas speed and the liquid volume fraction the gas
equations took, next to the nozzle.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.spray_a_dense OUT_DIR SPHERE_COARSE SPHERE_FINE OWN_COARSE OWN_FINE
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

from tools.plot.colormaps import RAINBOW  # noqa: E402
from tools.plot.spray_a_distortion import FUEL, NOZZLE_X, history, parcels, plane  # noqa: E402

EXCHANGE = ["sphere", "own cell"]
MESHES = ["0.5 mm mesh", "0.25 mm mesh"]


def half(ax, quads, values, sign, limits):
    q = quads.copy()
    q[:, :, 1] *= sign
    pc = PolyCollection(q * 1000.0, array=values, cmap=RAINBOW, edgecolors="face", linewidths=0.2)
    pc.set_clim(*limits)
    ax.add_collection(pc)
    return pc


def field(data, name, path):
    if name not in data:
        raise SystemExit(f"{path} has no cell field `{name}`; it has {', '.join(sorted(data))}")
    return data[name]


def frame(ax, xmax, ymax, title):
    ax.axhline(0.0, color="0.9", lw=0.8)
    ax.set_xlim(0.0, xmax)
    ax.set_ylim(-ymax, ymax)
    ax.set_aspect("equal")
    ax.set_ylabel("distance from the axis (mm)")
    ax.set_title(title, fontsize=10)
    for sign, mesh in zip((1.0, -1.0), MESHES):
        ax.text(0.985 * xmax, sign * 0.86 * ymax, mesh, fontsize=9, va="center", ha="right", color="white",
                weight="bold")


def vapour(out, runs):
    fig = plt.figure(figsize=(16.0, 7.0), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.3, 1.0])
    planes = [plane(os.path.join(r, "fields.vtkhdf")) for r in runs[:2]]
    fuel = [field(d, FUEL, r) * 100.0 for (_, d), r in zip(planes, runs)]
    temperature = [field(d, "temperature", r) for (_, d), r in zip(planes, runs)]
    for i, (values, label, title, drops) in enumerate([
        (fuel, "vapour mass fraction (%)", "n-dodecane vapour and drops", True),
        (temperature, "temperature (K)", "gas temperature", False),
    ]):
        ax = fig.add_subplot(gs[i, 0])
        lim = (min(v.min() for v in values), max(np.percentile(v, 99.95) for v in values))
        for j, sign in enumerate((1.0, -1.0)):
            pc = half(ax, planes[j][0], values[j], sign, lim)
            x, _, attrs = parcels(runs[j])
            if drops:
                ax.scatter(x[:, 0] * 1000.0, sign * np.hypot(x[:, 1], x[:, 2]) * 1000.0, s=1.2, color="white",
                           alpha=0.5, lw=0, zorder=3)
        frame(ax, 10.0, 2.0, f"{title} at {attrs['time'] * 1000:.2f} ms, exchange over a sphere of 0.5 mm")
        fig.colorbar(pc, ax=ax, label=label, shrink=0.9, pad=0.01)
    ax.set_xlabel("distance from the nozzle wall (mm)")

    for k, (key, name, title) in enumerate([
        ("ll", "liquid length (mm)", "Liquid length (PLV 0.2·10⁻³ mm³/mm²)"),
        ("vp", "vapour penetration (mm)", "Vapour penetration (0.1 % fuel)"),
    ]):
        b = fig.add_subplot(gs[k, 1])
        for i, colour in enumerate(["crimson", "tab:blue"]):
            for j, ls in enumerate(["--", "-"]):
                h = history(runs[2 * i + j])
                b.plot(h["t"] * 1000.0, h[key] * 1000.0, color=colour, ls=ls, lw=1.7,
                       label=f"{EXCHANGE[i]}, {MESHES[j]}")
                if i == 1:
                    b.plot(h["t"][-1] * 1000.0, h[key][-1] * 1000.0, marker="x", color=colour, ms=9, mew=2.2)
        b.plot([], [], marker="x", color="tab:blue", ms=9, mew=2.2, ls="none", label="last recorded step before the run diverges")
        b.set_ylabel(name)
        b.set_title(title, fontsize=10)
        b.grid(alpha=0.3)
        b.legend(fontsize=8, loc="upper left")
    b.set_xlabel("time after the start of injection (ms)")
    fig.savefig(os.path.join(out, "spray_a_dense.png"), dpi=100)
    plt.close(fig)


def gas(out, runs):
    fig, axes = plt.subplots(1, 2, figsize=(16.0, 5.0), constrained_layout=True)
    planes = [plane(os.path.join(r, "fields.vtkhdf")) for r in runs[:2]]
    speed = [np.linalg.norm(np.atleast_2d(field(d, "velocity", r)), axis=1) for (_, d), r in zip(planes, runs)]
    share = [np.log10(np.maximum(field(d, "liquid_volume_fraction", r) * 100.0, 1e-4))
             for (_, d), r in zip(planes, runs)]
    for ax, values, label in ((axes[0], speed, "gas speed (m/s)"),
                              (axes[1], share, "liquid volume fraction (%, log₁₀)")):
        lim = (min(v.min() for v in values), max(v.max() for v in values))
        for j, sign in enumerate((1.0, -1.0)):
            pc = half(ax, planes[j][0], values[j], sign, lim)
        frame(ax, 8.0, 1.75, label.split(" (")[0])
        ax.set_xlabel("distance from the nozzle wall (mm)")
        ax.plot([NOZZLE_X * 1000.0], [0.0], marker=">", color="white", ms=6)
        fig.colorbar(pc, ax=ax, label=label, shrink=0.8, pad=0.01, location="bottom")
    fig.savefig(os.path.join(out, "spray_a_dense_gas.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 6:
        raise SystemExit(
            "usage: python3 -m tools.plot.spray_a_dense OUT_DIR SPHERE_COARSE SPHERE_FINE OWN_COARSE OWN_FINE"
        )
    os.makedirs(sys.argv[1], exist_ok=True)
    vapour(sys.argv[1], sys.argv[2:])
    gas(sys.argv[1], sys.argv[2:])


if __name__ == "__main__":
    main()
