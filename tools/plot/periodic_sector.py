"""Taylor–Couette flow in a 45° sector with a turned periodic pair (gallery entry 425).

periodic_sector.png: left, the sector's cross-section on the finest mesh
coloured by the swirl speed, with the velocity of the cells next to the two
sides of the turned pair (the swirl leaves through `zmax` and comes back
through `zmin`, turned by 45°); right, the relative L2 errors of the
velocity and of the passive scalar against the exact solutions on the three
meshes, with the turn and with it switched off.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.periodic_sector OUT_DIR PNG

with the output directory of

    target/release/foehn flow examples/cases/flow/taylor_couette_sector.toml --out OUT_DIR --set output.vtkhdf=true
"""
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW

# measured once with the turn switched off in the face kernels (the
# neighbour's vectors taken as they are, as across a translated pair):
# the errors stall instead of falling
NO_TURN = {"velocity": [1.20e-1, 9.76e-2, 8.82e-2], "theta": [4.40e-2, 2.70e-2, 1.88e-2]}


def errors(out):
    r = json.load(open(os.path.join(out, "result.json")))
    vel, sca, cells = [], [], []
    for s in r["solves"]:
        vel.append(s["errors"]["l2"])
        cells.append(s["cells"])
        sca.append(next(x for x in s["scalars"] if x["name"] == "theta")["l2"])
    return np.array(cells), np.array(vel), np.array(sca)


def section(out):
    g = h5py.File(os.path.join(out, "fields.vtkhdf"))["VTKHDF/internal"]
    pts = g["Points"][:]
    off, con = g["Offsets"][:], g["Connectivity"][:]
    cd = g["CellData"]
    u = np.stack([cd["velocity_x"][:], cd["velocity_y"][:], cd["velocity_z"][:]], axis=1)
    polys, vals, cent, vel = [], [], [], []
    for c in range(len(off) - 1):
        p = pts[con[off[c] : off[c + 1]]]
        if p[:, 0].mean() > p[:, 0].min() + 0.5 * (p[:, 0].max() - p[:, 0].min()) and p[:, 0].min() > 1e-12:
            continue
        if p[:, 0].min() > 1e-12:
            continue
        yz = np.unique(np.round(p[:, 1:], 12), axis=0)
        mid = yz.mean(axis=0)
        ang = np.arctan2(yz[:, 1] - mid[1], yz[:, 0] - mid[0])
        polys.append(yz[np.argsort(ang)] * 1e3)
        vals.append(np.hypot(u[c, 1], u[c, 2]))
        cent.append(mid * 1e3)
        vel.append(u[c, 1:])
    return polys, np.array(vals), np.array(cent), np.array(vel)


def main(out, png):
    polys, speed, cent, vel = section(out)
    cells, ev, es = errors(out)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.0, 4.4), gridspec_kw={"width_ratios": [1.15, 1.0]})
    pc = PolyCollection(polys, array=speed, cmap=RAINBOW, edgecolors="#ffffff", linewidths=0.15)
    a.add_collection(pc)
    fig.colorbar(pc, ax=a, label="swirl speed (m/s)", shrink=0.85)
    # the cells next to the two sides of the pair, with their velocity
    ang = np.degrees(np.arctan2(cent[:, 1], cent[:, 0]))
    side = (ang < ang.min() + 1.0) | (ang > ang.max() - 1.0)
    sel = side & (np.arange(len(ang)) % 2 == 0)
    a.quiver(cent[sel, 0], cent[sel, 1], vel[sel, 0], vel[sel, 1], color="#222222",
             scale=6.0, width=0.004)
    for th, name, dy in [(-22.5, "zmin", -7.0), (22.5, "zmax", 3.0)]:
        t = np.radians(th)
        a.plot([50 * np.cos(t), 100 * np.cos(t)], [50 * np.sin(t), 100 * np.sin(t)],
               color="#d62728", lw=2.2)
        a.text(70 * np.cos(t), 70 * np.sin(t) + dy, name, color="#d62728", fontsize=10,
               rotation=th, ha="center")
    a.annotate("", xy=(103, 40), xytext=(103, -40),
               arrowprops=dict(arrowstyle="->", color="#d62728", connectionstyle="arc3,rad=0.25"))
    a.text(110, 0, "turned\n45°", color="#d62728", fontsize=9, va="center")
    a.set_aspect("equal")
    a.set_xlim(40, 128)
    a.set_ylim(-48, 48)
    a.set_xlabel("y (mm)")
    a.set_ylabel("z (mm)")
    a.set_title("45° sector, inner cylinder at 10 rad/s (finest mesh)", fontsize=10)

    b.loglog(cells, ev, "o-", color="#1f77b4", label="velocity, turned pair")
    b.loglog(cells, es, "s-", color="#2ca02c", label="scalar, turned pair")
    b.loglog(cells, NO_TURN["velocity"], "o--", color="#1f77b4", alpha=0.5, label="velocity, no turn")
    b.loglog(cells, NO_TURN["theta"], "s--", color="#2ca02c", alpha=0.5, label="scalar, no turn")
    ref = ev[0] * (cells / cells[0]) ** (-2.0 / 3.0)
    b.loglog(cells, ref, ":", color="#555555", label="second order")
    b.set_xlabel("cells")
    b.set_ylabel("relative L2 error")
    b.set_title("errors against the exact solutions", fontsize=10)
    b.grid(True, which="both", alpha=0.3)
    b.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(png, dpi=110)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
