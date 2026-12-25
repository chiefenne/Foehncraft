"""Heat recovery in a stack of corrugated plates (D194, stage MF-D):
thin walls between two fluids.

cht_plate_stack.png: the temperature of the six channels (top), the speed
(middle) and the bulk temperatures of the warm and the cold stream along
the stack, with corrugated and with flat plates (bottom).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.cht_plate_stack OUT_DIR RUN FLAT_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/cht_plate_stack.toml --out output/stack
    python3 examples/meshes/plate_stack.py target/plate_stack_flat.msh --flat
    target/release/foehn flow examples/cases/flow/cht_plate_stack.toml --out output/stack_flat \\
        --set 'mesh.file="../../../target/plate_stack_flat.msh"'
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

CHANNELS, B, L = 6, 3.0, 84.0
A, W, L_END = 1.2, 12.0, 6.0


def plate(x, a):
    """The shift of the plates (examples/meshes/plate_stack.py), mm."""
    s = np.clip(x - L_END, 0.0, L - 2 * L_END)
    r = np.minimum(1.0, 4.0 * np.minimum(s, L - 2 * L_END - s) / W)
    return a * r * r * (3.0 - 2.0 * r) * np.sin(2.0 * np.pi * s / W)


def bulk(quads, d, a, warm):
    """The mean temperature of a stream per column of cells, weighted with
    its flow through the column (u times the height of the cell)."""
    x = quads[:, :, 0].mean(axis=1)
    channel = np.floor((quads[:, :, 1].mean(axis=1) - plate(x, a)) / B).astype(int)
    of = (channel % 2 == 0) == warm
    height = np.ptp(quads[:, :, 1], axis=1)
    column = np.round(x, 3)
    out = []
    for c in np.unique(column[of]):
        m = of & (column == c)
        f = d["velocity_x"][m] * height[m]
        out.append((c, (f * d["temperature"][m]).sum() / f.sum()))
    return np.array(out).T


def exchanger(run):
    with open(os.path.join(run, "flow.json"), encoding="utf-8") as fh:
        return json.load(fh)["solves"][-1]["exchangers"][0]


def panel(fig, ax, quads, values, cmap, clim, label):
    pc = PolyCollection(quads, array=values, cmap=cmap, edgecolors="face", linewidths=0.15)
    pc.set_clim(*clim)
    ax.add_collection(pc)
    x = np.linspace(0.0, L, 800)
    for j in range(CHANNELS + 1):
        ax.plot(x, B * j + plate(x, A), color="k", lw=1.1)
    ax.set_xlim(0.0, L)
    ax.set_ylim(-1.8, B * CHANNELS + 1.8)
    ax.set_aspect("equal")
    ax.set_ylabel("y (mm)")
    fig.colorbar(pc, ax=ax, label=label, pad=0.01, shrink=0.9)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, run, flat = sys.argv[1:]
    fig, axs = plt.subplots(3, 1, figsize=(11.0, 9.2), constrained_layout=True, height_ratios=[1.0, 1.0, 1.05])
    quads, _, d = read(os.path.join(run, "fields.vtkhdf"))
    quads = 1000.0 * quads
    speed = np.hypot(d["velocity_x"], d["velocity_y"])
    panel(fig, axs[0], quads, d["temperature"], "inferno", (275.0, 295.0), "temperature (K)")
    panel(fig, axs[1], quads, speed, RAINBOW, (0.0, float(np.percentile(speed, 99.8))), "speed (m/s)")
    ax = axs[2]
    q0, _, d0 = read(os.path.join(flat, "fields.vtkhdf"))
    for name, q, f, a, ls in (("corrugated", quads, d, A, "-"), ("flat", 1000.0 * q0, d0, 0.0, "--")):
        e = exchanger(run if a else flat)
        for warm, colour in ((True, "#d95f02"), (False, "#1f78b4")):
            x, t = bulk(q, f, a, warm)
            stream = "warm" if warm else "cold"
            label = f"{stream}, {name} plates" + (f" (ε = {e['effectiveness']:.3f})" if warm else "")
            ax.plot(x, t, ls, color=colour, label=label)
    ax.set_xlim(0.0, L)
    ax.set_xlabel("x (mm): warm air flows to the right, cold air to the left")
    ax.set_ylabel("bulk temperature (K)")
    ax.grid(alpha=0.3)
    ax.legend(ncol=2, fontsize=9)
    path = os.path.join(out, "cht_plate_stack.png")
    fig.savefig(path, dpi=110)
    print(path)


if __name__ == "__main__":
    main()
