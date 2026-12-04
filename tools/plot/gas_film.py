"""A gas film: a gas creeping through a thin gap from 2 bar to 1 bar with the
all-speed compressible form (step 33, stage AS1b, check V6b).

gas_film_gap.png: the speed of the gas in the gap (drawn about 30 times
higher than it is), the pressure along the gap against the square-root law of the
Reynolds equation and against the low-Mach form, and the velocity profiles
at three stations against the exact parabolas.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.gas_film OUT_DIR GAP_RUN LOW_MACH_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/gas_film_gap.toml --out output/gap
    target/release/foehn flow examples/cases/flow/gas_film_gap.toml --out output/gap_low_mach \
        --set 'energy.density="variable"' --set 'verification.levels=[0]'
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

# the case: pressures (Pa, absolute), length and height of the gap (m),
# viscosity (Pa s)
P1, P2, LENGTH, HEIGHT, MU = 2.0e5, 1.0e5, 0.1, 1.0e-3, 0.125


def field(run, names):
    """The cell quadrilaterals and the named cell fields of a run."""
    path = os.path.join(run, "fields.vtkhdf")
    quads, _, d = read(path)
    for n in names:
        if n not in d:
            sys.exit(f"{path} has no field `{n}`; it has: {', '.join(sorted(d))}")
    return quads, d


def exact_pressure(x):
    return np.sqrt(P1**2 - (P1**2 - P2**2) * x / LENGTH)


def exact_velocity(x, y):
    return (P1**2 - P2**2) / (4.0 * MU * LENGTH * exact_pressure(x)) * y * (HEIGHT - y)


def centre_line(quads, values):
    """x and the values of the row of cells next to the middle of the gap."""
    c = quads.mean(axis=1)
    rows = np.unique(np.round(c[:, 1], 12))
    row = rows[len(rows) // 2]
    m = np.abs(c[:, 1] - row) < 1e-12
    order = np.argsort(c[m, 0])
    return c[m, 0][order], values[m][order]


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, run, low = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    quads, d = field(run, ["pressure", "velocity_x", "speed"])
    quads_low, d_low = field(low, ["pressure"])
    c = quads.mean(axis=1)

    fig = plt.figure(figsize=(14.0, 7.0), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.35])
    top = fig.add_subplot(grid[0, :])
    q = quads[:, :, :2] * 1000.0
    pc = PolyCollection(q, array=d["speed"], cmap=RAINBOW, edgecolors="face", linewidths=0.2)
    top.add_collection(pc)
    fig.colorbar(pc, ax=top, label="speed (m/s)", pad=0.01)
    top.set_xlim(0.0, 1000.0 * LENGTH)
    top.set_ylim(0.0, 1000.0 * HEIGHT)
    top.set_aspect("auto")
    top.set_xlabel("x (mm)")
    top.set_ylabel("y (mm), stretched")
    top.set_title(
        "Speed of a gas creeping through a gap 1 mm high from 2 bar (left) to 1 bar (right): "
        "its density falls to half, so it leaves twice as fast",
        fontsize=11,
    )

    ax = fig.add_subplot(grid[1, 0])
    xe = np.linspace(0.0, LENGTH, 401)
    x, p = centre_line(quads, d["pressure"])
    x_low, p_low = centre_line(quads_low, d_low["pressure"])
    ax.plot(1000.0 * xe, exact_pressure(xe) / 1e5, color="k", linewidth=1.2, label="exact: p² linear in x")
    step = max(1, len(x) // 40)
    ax.plot(
        1000.0 * x[::step], p[::step] / 1e5, "o", color="#d62728", markersize=4,
        label="Foehncraft, all-speed form",
    )
    ax.plot(
        1000.0 * x_low, p_low / 1e5, color="0.5", linestyle="--",
        label="Foehncraft, low-Mach form (one density)",
    )
    ax.set_xlim(0.0, 1000.0 * LENGTH)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("pressure (bar)")
    ax.set_title("The pressure follows the square-root law of a gas film", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False)

    ax = fig.add_subplot(grid[1, 1])
    columns = np.unique(np.round(c[:, 0], 12))
    ye = np.linspace(0.0, HEIGHT, 201)
    for station, colour in [(0.1, "#1f77b4"), (0.5, "#2ca02c"), (0.9, "#d62728")]:
        xs = columns[np.abs(columns - station * LENGTH).argmin()]
        m = np.abs(c[:, 0] - xs) < 1e-12
        order = np.argsort(c[m, 1])
        y, u = c[m, 1][order], d["velocity_x"][m][order]
        ax.plot(exact_velocity(xs, ye), 1000.0 * ye, color="k", linewidth=1.0)
        every = max(1, len(y) // 16)
        ax.plot(
            u[every // 2 :: every], 1000.0 * y[every // 2 :: every], "o", color=colour, markersize=4,
            label=f"x = {1000.0 * xs:.0f} mm, p = {exact_pressure(xs) / 1e5:.2f} bar",
        )
    ax.set_xlim(0.0, 2.2)
    ax.set_ylim(0.0, 1000.0 * HEIGHT)
    ax.set_xlabel("velocity (m/s)")
    ax.set_ylabel("y (mm)")
    ax.set_title("Velocity across the gap at three stations (black: exact)", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="center right")
    fig.savefig(os.path.join(out, "gas_film_gap.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
