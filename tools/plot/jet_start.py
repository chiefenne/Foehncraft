"""The start of a strong under-expanded jet from rest in a steady run of
the all-speed form (step 33, stage AS9a): a plane converging-diverging
nozzle at 13.9 times the ambient pressure and 1709.7 K, k-ω SST, the
pseudo-time step per cell.

jet_start_mach.png: the Mach number after 100 and 300 outer iterations
(the starting jet and its head on the way through the still air) and at
the end of the run (the plume with its shock cells), with the sonic line.

jet_start_temperature.png: the temperature at the end of the run, with
the line where the total temperature of the gas is half way between that
of the air and that of the nozzle (the edge of the hot plume).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.jet_start OUT_DIR RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/underexpanded_jet_start.toml --out output/jet_start

(the case writes `fields_000100.vtkhdf` and `fields_000300.vtkhdf` by
`[output] fields_at`). If a field is missing the script lists those the
file has.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

#: the window of the pictures (m): the nozzle and the first 1.6 m of the box
X_RANGE = (-0.28, 1.6)
Y_RANGE = (-0.35, 0.35)

#: the total temperature of the nozzle inlet and the temperature of the air (K)
T0_INLET = 1709.7
T_AIR = 300.0


def field(d, name, path):
    if name not in d:
        sys.exit(f"{path} has no field {name!r}; it has: {', '.join(sorted(d))}")
    return d[name]


def panel(ax, path, name, norm, contour, title):
    quads, _, d = read(path)
    v = field(d, name, path)
    c = quads.mean(axis=1)
    keep = (c[:, 0] > X_RANGE[0] - 0.05) & (c[:, 0] < X_RANGE[1] + 0.05) & (np.abs(c[:, 1]) < Y_RANGE[1] + 0.05)
    # no antialiasing: the seams between thousands of thin cells would
    # otherwise show as a pattern of lines
    pc = PolyCollection(
        quads[keep], array=v[keep], cmap=RAINBOW, norm=norm, edgecolors="face", linewidths=0.3, antialiased=False
    )
    ax.add_collection(pc)
    tri = mtri.Triangulation(c[keep, 0], c[keep, 1])
    # drop the triangles that span the outside of the nozzle walls
    xy = c[keep][tri.triangles]
    span = np.max(np.hypot(xy[:, :, 0] - xy[:, :, 0].mean(axis=1, keepdims=True),
                           xy[:, :, 1] - xy[:, :, 1].mean(axis=1, keepdims=True)), axis=1)
    tri.set_mask(span > 0.05)
    cv, level, colour = contour(d)
    ax.tricontour(tri, cv[keep], levels=[level], colors=colour, linewidths=0.8)
    ax.set_xlim(*X_RANGE)
    ax.set_ylim(*Y_RANGE)
    ax.set_aspect("equal")
    ax.set_ylabel("y (m)")
    ax.set_title(title, loc="left", fontsize=9)
    return pc


def total_temperature(d):
    """T₀ = T + |u|²/(2 c_p) with the c_p of the case (1005 J/(kg K))."""
    return d["temperature"] + d["speed"] ** 2 / (2.0 * 1005.0)


def main():
    out, run = sys.argv[1:3]
    sonic = lambda d: (d["mach"], 1.0, "white")
    stages = [
        ("after 100 outer iterations", os.path.join(run, "fields_000100.vtkhdf")),
        ("after 300 outer iterations", os.path.join(run, "fields_000300.vtkhdf")),
        ("end of the run", os.path.join(run, "fields.vtkhdf")),
    ]
    for _, path in stages:
        if not os.path.isfile(path):
            sys.exit(f"{path} is missing: run the case with its [output] fields_at")
    fig, axes = plt.subplots(3, 1, figsize=(9.4, 10.2), sharex=True, constrained_layout=True)
    norm = matplotlib.colors.Normalize(0.0, 3.0)
    pcs = [panel(ax, path, "mach", norm, sonic, title) for ax, (title, path) in zip(axes, stages)]
    axes[-1].set_xlabel("x (m)")
    fig.colorbar(pcs[0], ax=axes, label="Mach number", pad=0.01, shrink=0.9)
    fig.suptitle(
        "Under-expanded jet started from rest, steady run (white: Mach 1)",
        fontsize=10,
    )
    path = os.path.join(out, "jet_start_mach.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)

    fig, ax = plt.subplots(1, 1, figsize=(9.4, 3.9), constrained_layout=True)
    edge = lambda d: (total_temperature(d), 0.5 * (T0_INLET + T_AIR), "black")
    pc = panel(ax, stages[-1][1], "temperature", matplotlib.colors.Normalize(150.0, 1750.0), edge, "end of the run")
    ax.set_xlabel("x (m)")
    fig.colorbar(pc, ax=ax, label="temperature (K)", pad=0.01)
    fig.suptitle("Temperature of the plume (black: total temperature half way to that of the nozzle)", fontsize=10)
    path = os.path.join(out, "jet_start_temperature.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
