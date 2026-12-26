"""A tube-and-fin exchanger cell (D194, check V7.35): air between the fins,
water in the tubes.

cht_tube_fin_cell.png: the temperature of the air in the middle of the gap
(top), its speed there (middle), and the temperature of the fin with the
tube walls (bottom); two rows of the three tubes, put together from the
computed quarter by its symmetries.

    pip install matplotlib h5py numpy pillow
    python3 -m tools.plot.cht_tube_fin_cell OUT_DIR RUN

with the output directory of

    python3 examples/meshes/tube_fin_cell.py target/tube_fin/cell.msh
    target/release/foehn flow examples/cases/flow/cht_tube_fin_cell.toml --out output/tube_fin
"""
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Circle
from PIL import Image

from tools.plot.colormaps import RAINBOW
from tools.plot.vtkhdf import internal

PL, PT, RO, RI = 22.0, 25.0, 5.0, 4.5    # mm, as in examples/meshes/tube_fin_cell.py
TF, K_FIN = 2e-4, 220.0                  # fin thickness (m) and conductivity (W/(m K))
AIR_IN = 300.0


def air_side(run):
    """(UA of the air side in W/K, its area, the area of the fin in m²) of a
    run: UA = -C ln((T_tube - T_out)/(T_tube - T_in)) with the mean
    temperature of the foot of the fin on the tube."""
    with open(os.path.join(run, "flow.json"), encoding="utf-8") as fh:
        s = json.load(fh)["solves"][-1]
    t = next(x for x in s["scalars"] if x["name"] == "temperature")
    b = {x["boundary"]: x for x in t["boundaries"]}
    area = {x["name"]: x["area"] for x in s["boundaries"]}
    foot, air = b["interface-fin-tube"]["mean"], s["exchangers"][0]["cold"]
    c, out = air["capacity_rate"], air["outlet_temperature"]
    fin = area["interface-fin"]
    return -c * math.log((foot - out) / (foot - AIR_IN)), fin + area["interface-tube"], fin


def fin_efficiency(run, isothermal):
    """(h in W/(m² K), fin efficiency, the same by Schmidt's formula) from a
    run and one whose fins and tubes conduct a hundred times better.

    Schmidt (1949) takes the fin as a round one of the same efficiency, for
    tubes in line with the half pitches M = PL/2 and L = PT/2:
    R/r = 1.28 (M/r) sqrt(L/M - 0.2), phi = (R/r - 1)(1 + 0.35 ln(R/r)),
    eta = tanh(m r phi)/(m r phi), m = sqrt(2 h/(k t))."""
    ua, area, fin = air_side(run)
    ua_iso, _, _ = air_side(isothermal)
    h = ua_iso / area
    eta = 1.0 - (1.0 - ua / ua_iso) * area / fin
    small, large = sorted((PL / 2, PT / 2))
    ratio = 1.28 * small / RO * math.sqrt(large / small - 0.2)
    phi = (ratio - 1.0) * (1.0 + 0.35 * math.log(ratio))
    x = math.sqrt(2.0 * h / (K_FIN * TF)) * 1e-3 * RO * phi
    return h, eta, math.tanh(x) / x


def layers(path):
    """The cells as quadrilaterals in the plane (mm), the height of their
    centres and the fields."""
    import h5py
    with h5py.File(path, "r") as f:
        g = internal(f)
        points = 1000.0 * g["Points"][:]
        cells = g["Connectivity"][:].reshape(-1, 8)
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    xyz = points[cells]
    order = np.argsort(xyz[:, :, 2], axis=1, kind="stable")[:, :4]
    quads = np.take_along_axis(xyz, order[:, :, None], axis=1)[:, :, :2]
    mid = quads.mean(axis=1, keepdims=True)
    turn = np.argsort(np.arctan2(quads[:, :, 1] - mid[:, :, 1], quads[:, :, 0] - mid[:, :, 0]), axis=1)
    return np.take_along_axis(quads, turn[:, :, None], axis=1), xyz[:, :, 2].mean(axis=1), data


def rows(quads):
    """The quarter cell mirrored to two rows of whole tubes."""
    out = []
    for sign, shift in ((1, 0.0), (-1, 0.0), (1, PT), (-1, PT)):
        q = quads.copy()
        q[:, :, 1] = sign * q[:, :, 1] + shift
        out.append(q)
    return np.concatenate(out)


def panel(fig, ax, quads, values, cmap, clim, label):
    pc = PolyCollection(rows(quads), array=np.tile(values, 4), cmap=cmap, edgecolors="face", linewidths=0.2)
    pc.set_clim(*clim)
    ax.add_collection(pc)
    ax.set_aspect("equal")
    ax.set_xlim(-22.0, 88.0)
    ax.set_ylim(-PT / 2, 1.5 * PT)
    ax.set_ylabel("y (mm)")
    fig.colorbar(pc, ax=ax, label=label, pad=0.01, shrink=0.92)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, run = sys.argv[1:]
    quads, z, d = layers(os.path.join(run, "fields.vtkhdf"))
    mid = quads.mean(axis=1)
    tube = np.round(np.clip(mid[:, 0], 0.0, 2 * PL) / PL) * PL
    r = np.hypot(mid[:, 0] - tube, mid[:, 1])
    gap = np.isclose(z, z.max(), atol=1e-6)
    fin = np.isclose(z, z.min(), atol=1e-6)
    air = gap & (r > RO)
    plate = fin & (r > RI) & (mid[:, 0] > -PL / 2) & (mid[:, 0] < 2.5 * PL)
    speed = np.sqrt(sum(d[f"velocity_{c}"] ** 2 for c in "xyz"))
    fig, axs = plt.subplots(3, 1, figsize=(9.6, 11.4), constrained_layout=True, sharex=True)
    t = d["temperature"]
    panel(fig, axs[0], quads[air], t[air], "inferno", (300.0, 330.0), "air, middle of the gap (K)")
    panel(fig, axs[1], quads[air], speed[air], RAINBOW, (0.0, float(speed[air].max())), "speed (m/s)")
    panel(fig, axs[2], quads[plate], t[plate], "inferno", (float(t[plate].min()), 330.0), "fin (K)")
    for ax in axs:
        for x in (0.0, PL, 2 * PL):
            for y in (0.0, PT):
                ax.add_patch(Circle((x, y), RO, fill=ax is not axs[2], fc="#d9d9d9", ec="k", lw=0.8))
                if ax is axs[2]:
                    ax.add_patch(Circle((x, y), RI, fc="#d6eaf8", ec="k", lw=0.8))
                ax.text(x, y, "water\n330 K", ha="center", va="center", fontsize=6.5)
    axs[2].set_xlabel("x (mm), the air flows to the right")
    path = os.path.join(out, "cht_tube_fin_cell.png")
    fig.savefig(path, dpi=100)
    Image.open(path).convert("RGB").quantize(256).save(path)      # a third of the size
    print(path)


if __name__ == "__main__":
    main()
