"""Dyed water collapses into clear water (volume of fluid with a passive
scalar).

vof_dye.png: the share of the dyed water in the water at six times.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/vof_dye.toml --out output/vof_dye
    python3 -m tools.plot.vof_dye OUT_DIR output/vof_dye
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.vof_wave_maker import quads

TIMES = [0.1, 0.2, 0.4, 0.6, 0.8, 1.2]  # s
RHO = (998.2, 1.2)


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    out, run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    steps = [
        quads(os.path.join(run, f))
        for f in sorted(os.listdir(run))
        if f.startswith("fields_") and f.endswith(".vtkhdf")
    ]
    if not steps:
        raise SystemExit(f"{run} has no fields_*.vtkhdf")
    if "dye" not in steps[0][1]:
        raise SystemExit(f"{run} has no cell field `dye`; it has {', '.join(sorted(steps[0][1]))}")
    fig, axes = plt.subplots(3, 2, figsize=(13.0, 8.2), constrained_layout=True, sharex=True, sharey=True)
    cmap = plt.get_cmap(RAINBOW)
    for axis, want in zip(axes.flat, TIMES):
        poly, data, time = min(steps, key=lambda s: abs(s[2] - want))
        a = data["volume_fraction"][:, None]
        dye = np.clip(data["dye"], 0.0, 1.0)
        colour = a * cmap(dye)[:, :3] + (1.0 - a) * 0.96
        axis.add_collection(PolyCollection(poly, facecolors=colour, edgecolors="face", linewidths=0.2))
        axis.set_xlim(0.0, 0.8)
        axis.set_ylim(0.0, 0.22)
        axis.set_aspect("equal")
        axis.set_title(f"t = {time:.2f} s")
    for poly, data, time in steps:
        a, dye = data["volume_fraction"], data["dye"]
        x, y = poly[..., 0], poly[..., 1]
        area = np.ptp(x, axis=1) * np.ptp(y, axis=1)
        rho = a * RHO[0] + (1.0 - a) * RHO[1]
        air = np.abs(dye[a < 1e-3]).max(initial=0.0)
        print(f"{time:.2f} s: dye {np.sum(rho * area * dye):.9f} kg/m, in [{dye.min():.4f}, {dye.max():.4f}], in the air {air:.1e}")
    for axis in axes[:, 0]:
        axis.set_ylabel("y (m)")
    for axis in axes[-1]:
        axis.set_xlabel("x (m)")
    fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(0.0, 1.0), cmap), ax=axes, label="share of the dyed water", pad=0.01)
    fig.savefig(os.path.join(out, "vof_dye.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
