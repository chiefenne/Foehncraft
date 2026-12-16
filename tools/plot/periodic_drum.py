"""A turning drum as a 45° sector that reaches its axis (gallery entry 426).

periodic_drum.png: left, the sector's cross-section on the finest mesh
coloured by the swirl speed, down to the wedge cells at the axis, with the
velocity of the cells next to the two sides of the turned pair; right, the
relative L2 errors of the velocity against the solid-body rotation on the
three meshes.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.periodic_drum OUT_DIR PNG

with the output directory of

    target/release/foehn flow examples/cases/flow/rotating_drum_sector.toml --out OUT_DIR --set output.vtkhdf=true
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
from tools.plot.periodic_sector import section


def errors(out):
    r = json.load(open(os.path.join(out, "result.json")))
    cells = np.array([s["cells"] for s in r["solves"]])
    vel = np.array([s["errors"]["l2"] for s in r["solves"]])
    return cells, vel


def main(out, png):
    polys, speed, cent, vel = section(out)
    cells, ev = errors(out)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.0, 4.4), gridspec_kw={"width_ratios": [1.15, 1.0]})
    pc = PolyCollection(polys, array=speed, cmap=RAINBOW, edgecolors="#ffffff", linewidths=0.15)
    a.add_collection(pc)
    fig.colorbar(pc, ax=a, label="swirl speed (m/s)", shrink=0.85)
    ang = np.degrees(np.arctan2(cent[:, 1], cent[:, 0]))
    side = (ang < ang.min() + 1.0) | (ang > ang.max() - 1.0)
    sel = side & (np.arange(len(ang)) % 4 == 0)
    a.quiver(cent[sel, 0], cent[sel, 1], vel[sel, 0], vel[sel, 1], color="#222222",
             scale=2.5, width=0.004)
    for th, name, dy in [(-22.5, "zmin", -7.0), (22.5, "zmax", 3.0)]:
        t = np.radians(th)
        a.plot([0.0, 100 * np.cos(t)], [0.0, 100 * np.sin(t)], color="#d62728", lw=2.2)
        a.text(60 * np.cos(t), 60 * np.sin(t) + dy, name, color="#d62728", fontsize=10,
               rotation=th, ha="center")
    a.annotate("", xy=(103, 40), xytext=(103, -40),
               arrowprops=dict(arrowstyle="->", color="#d62728", connectionstyle="arc3,rad=0.25"))
    a.text(110, 0, "turned\n45°", color="#d62728", fontsize=9, va="center")
    a.plot([0], [0], "o", color="#d62728", ms=4)
    a.text(2, -8, "axis", color="#d62728", fontsize=9)
    a.set_aspect("equal")
    a.set_xlim(-5, 128)
    a.set_ylim(-48, 48)
    a.set_xlabel("y (mm)")
    a.set_ylabel("z (mm)")
    a.set_title("45° sector to the axis, drum at 2.5 rad/s (finest mesh)", fontsize=10)

    b.loglog(cells, ev, "o-", color="#1f77b4", label="velocity, turned pair")
    ref = ev[0] * (cells / cells[0]) ** (-2.0 / 3.0)
    b.loglog(cells, ref, ":", color="#555555", label="second order")
    b.set_xlabel("cells")
    b.set_ylabel("relative L2 error")
    b.set_title("error against the solid-body rotation", fontsize=10)
    b.grid(True, which="both", alpha=0.3)
    b.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(png, dpi=110)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
