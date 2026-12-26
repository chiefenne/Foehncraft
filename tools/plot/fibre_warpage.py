"""A plate that buckles from the shrinkage of its fibre pattern, and the
shrinkage of a strip along and across the flow (step 41, stage R4).

fibre_warpage.png: the plate of fibre_plate_warpage.toml from above: where
its fibres point, its first buckling shape, how far it stands out of its
plane after cooling by 100 K, and that shape in three dimensions.
fibre_warpage_path.png: the largest displacement of the plate over the
share of the cooling with its buckling factors, and the stress along the
strip of fibre_strip_shrinkage.toml in its section.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.fibre_warpage OUT_DIR SPREADING PLATE STRIP

SPREADING is the result folder of the flow case fibres_diverging_flow.toml,
PLATE and STRIP those of structure.run on fibre_plate_warpage.toml and
fibre_strip_shrinkage.toml (python3 tools/check/fibre_warpage.py makes all
three).
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

from tools.check.fibre_orientation import cells
from tools.check.fibre_warpage import COOLING, THICKNESS, result, section
from tools.plot.fibre_orientation import lattice
from tools.plot.structure_solid import read_vtk


def top(folder):
    """The corner nodes of the upper side of the plate as a lattice: x, y
    and a function that maps point values onto it."""
    pts, _, _, vec, _ = read_vtk(os.path.join(folder, "structure.vtk"))
    on = np.abs(pts[:, 2] - THICKNESS) < 1e-9
    # corner nodes: the lattice of 2 mm
    i, j = pts[:, 0] / 2e-3, pts[:, 1] / 2e-3
    on &= (np.abs(i - np.round(i)) < 1e-6) & (np.abs(j - np.round(j)) < 1e-6)
    x, y = np.unique(np.round(pts[on, 0], 9)), np.unique(np.round(pts[on, 1], 9))

    def grid(values):
        g = np.full((len(y), len(x)), np.nan)
        g[np.round(j[on]).astype(int), np.round(i[on]).astype(int)] = values[on]
        return g

    return x, y, grid, vec


def plate(out, spreading, folder):
    fig = plt.figure(figsize=(11.5, 7.6))
    ax = [fig.add_subplot(2, 2, k) for k in (1, 2, 3)]
    centre, f = cells(spreading)
    cx, cy, across = lattice(centre, f["fibre_yy"])
    m = ax[0].pcolormesh(
        cx * 1e3,
        cy * 1e3,
        across,
        cmap="viridis",
        vmin=0.0,
        vmax=1.0,
        shading="nearest",
    )
    plt.colorbar(m, ax=ax[0], pad=0.01, label="share of the fibres across the flow")
    _, _, axx = lattice(centre, f["fibre_xx"])
    _, _, axy = lattice(centre, f["fibre_xy"])
    lines = []
    for j in range(4, len(cy), 8):
        for i in range(4, len(cx), 8):
            t = np.array([[axx[j, i], axy[j, i]], [axy[j, i], across[j, i]]])
            values, vectors = np.linalg.eigh(t)
            d = vectors[:, 1] * 0.0018 * values[1]
            lines.append(
                [
                    (1e3 * (cx[i] - d[0]), 1e3 * (cy[j] - d[1])),
                    (1e3 * (cx[i] + d[0]), 1e3 * (cy[j] + d[1])),
                ]
            )
    ax[0].add_collection(LineCollection(lines, colors="white", linewidths=1.2))
    ax[0].plot([0, 0], [16, 24], color="red", lw=4, solid_capstyle="butt")
    ax[0].set_title(
        "where the fibres point (lines), left by the flow from the gate (red)",
        fontsize=9,
        loc="left",
    )
    x, y, grid, vec = top(folder)
    r = result(folder)
    shape = grid(vec["buckling_1"][:, 2])
    m = ax[1].pcolormesh(
        x * 1e3, y * 1e3, shape, cmap="RdBu_r", vmin=-1.0, vmax=1.0, shading="gouraud"
    )
    plt.colorbar(m, ax=ax[1], pad=0.01, label="out of the plane, largest 1")
    ax[1].set_title(
        f"first buckling shape: at {r['buckling']['factors'][0]:.2f} of the {COOLING:.0f} K",
        fontsize=9,
        loc="left",
    )
    lift = grid(vec["large_displacement"][:, 2]) * 1e3
    lift = lift - np.nanmin(lift)
    m = ax[2].pcolormesh(x * 1e3, y * 1e3, lift, cmap="turbo", shading="gouraud")
    plt.colorbar(m, ax=ax[2], pad=0.01, label="height above the lowest point in mm")
    ax[2].set_title(
        f"cooled by {COOLING:.0f} K, large deflections: the plate has left its plane",
        fontsize=9,
        loc="left",
    )
    for a in ax:
        a.set_aspect("equal")
        a.set_xlabel("x in mm")
        a.set_ylabel("y in mm")
    a3 = fig.add_subplot(2, 2, 4, projection="3d")
    ux = grid(vec["large_displacement"][:, 0]) * 1e3
    uy = grid(vec["large_displacement"][:, 1]) * 1e3
    xx, yy = np.meshgrid(x * 1e3, y * 1e3)
    span = np.nanmax(lift) or 1.0
    a3.plot_surface(
        xx + ux, yy + uy, lift, facecolors=plt.cm.turbo(lift / span),
        rstride=1, cstride=1, linewidth=0.2, edgecolor="0.3", shade=False,
    )  # fmt: skip
    a3.set_box_aspect((60, 40, 14))
    a3.set_zlim(0.0, 14.0 * span / max(span, 7.0))
    a3.view_init(elev=28, azim=-62)
    a3.set_xlabel("x in mm")
    a3.set_ylabel("y in mm")
    a3.set_zticks([0.0, 5.0])
    a3.set_zlabel("mm")
    a3.set_title("the same shape, heights to scale", fontsize=9, loc="left")
    fig.tight_layout()
    path = os.path.join(out, "fibre_warpage.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def path_and_strip(out, folder, strip):
    fig, ax = plt.subplots(
        1, 2, figsize=(12.5, 3.9), gridspec_kw={"width_ratios": [1, 1.5]}
    )
    r = result(folder)
    steps = r["large_deflection"]["steps"]
    share = np.array([0.0] + [s["factor"] for s in steps])
    move = np.array([0.0] + [s["max_displacement"] for s in steps]) * 1e3
    ax[0].plot(share * COOLING, move, "C0o-", ms=4, label="large deflections")
    flat = r["static"]["max_displacement"]["value"] * 1e3
    ax[0].plot(
        share[1:] * COOLING,
        flat * share[1:],
        "k--",
        lw=1,
        label="small deflections (stays flat)",
    )
    for k, v in enumerate(r["buckling"]["factors"]):
        if v <= 1.0:
            ax[0].axvline(
                v * COOLING,
                color="C3",
                lw=1,
                label="buckling factors" if k == 0 else None,
            )
    ax[0].set_xlabel("cooling in K")
    ax[0].set_ylabel("largest displacement in mm")
    ax[0].set_yscale("log")
    ax[0].grid(alpha=0.3, which="both")
    ax[0].legend(fontsize=8)
    ax[0].set_title(
        "the plate leaves its plane where the buckling factor says",
        fontsize=9,
        loc="left",
    )
    x, y, f = section(strip)
    xx, yy = np.meshgrid(x * 1e3, y * 1e3, indexing="ij")
    big = np.nanmax(np.abs(f["stress_xx"][3:-3])) / 1e6
    m = ax[1].pcolormesh(
        xx,
        yy,
        f["stress_xx"] / 1e6,
        cmap="RdBu_r",
        vmin=-big,
        vmax=big,
        shading="gouraud",
    )
    plt.colorbar(m, ax=ax[1], pad=0.01, label="stress along the flow in MPa")
    along = -(np.nanmean(f["ux"][-1]) - np.nanmean(f["ux"][0])) / (x[-1] - x[0])
    half = len(x) // 2
    across = -(f["uy"][half, -1] - f["uy"][half, 0]) / (y[-1] - y[0])
    ax[1].set_xlabel("x in mm (the flow went from left to right)")
    ax[1].set_ylabel("y in mm")
    ax[1].set_title(
        f"section of the strip cooled by {COOLING:.0f} K: it shrinks {100 * along:.2f} % along the flow, "
        f"{100 * across:.2f} % across",
        fontsize=9,
        loc="left",
    )
    fig.tight_layout()
    path = os.path.join(out, "fibre_warpage_path.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    out, spreading, folder, strip = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    print(plate(out, spreading, folder))
    print(path_and_strip(out, folder, strip))


if __name__ == "__main__":
    main()
