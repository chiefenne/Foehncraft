"""Air through a bored sphere that comes straight from its STEP file (gallery
`docs/gallery/immersed.md`): the speed on the plane z = 0 and the pressure on
the wall.

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/immersed_bored_sphere.toml --out output/bored
    python3 -m tools.plot.step_body output/bored docs/figures/gallery/immersed_step_body.png
"""

import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import PathPatch
from matplotlib.path import Path

from tools.plot.colormaps import RAINBOW

RADIUS, BORE = 10.0, 3.0  # mm
POLYHEDRON = 42


def blocks(g):
    """The pieces of a blocked unstructured grid: points, a cell's nodes and
    the number of its first cell."""
    n = {k: np.concatenate([[0], np.cumsum(g[k][:])]) for k in g if k.startswith("NumberOf")}
    points, conn, types = g["Points"][:], g["Connectivity"][:], g["Types"][:]
    for b in range(len(n["NumberOfCells"]) - 1):
        c0, c1 = n["NumberOfCells"][b : b + 2]
        p0, p1 = n["NumberOfPoints"][b : b + 2]
        k0, k1 = n["NumberOfConnectivityIds"][b : b + 2]
        f0, f1 = n["NumberOfFaces"][b : b + 2]
        i0, i1 = n["NumberOfFaceConnectivityIds"][b : b + 2]
        q0, q1 = n["NumberOfPolyhedronToFaceIds"][b : b + 2]
        yield {
            "first": c0,
            "points": points[p0:p1] * 1e3,
            "types": types[c0:c1],
            "offsets": g["Offsets"][c0 + b : c1 + b + 1],
            "nodes": conn[k0:k1],
            "face_offsets": g["FaceOffsets"][f0 + b : f1 + b + 1],
            "face_nodes": g["FaceConnectivity"][i0:i1],
            "cell_faces": g["PolyhedronOffsets"][c0 + b : c1 + b + 1],
            "faces": g["PolyhedronToFaces"][q0:q1],
        }


def on_plane(g):
    """The faces on z = 0 of the cells above it, and the cell of each."""
    polygons, cells = [], []
    for b in blocks(g):
        x = b["points"]
        flat = np.abs(x[:, 2]) < 1e-6
        for c, kind in enumerate(b["types"]):
            nodes = b["nodes"][b["offsets"][c] : b["offsets"][c + 1]]
            if flat[nodes].sum() < 3 or x[nodes, 2].max() < 1e-6:
                continue
            if kind == POLYHEDRON:
                mine = b["faces"][b["cell_faces"][c] : b["cell_faces"][c + 1]]
                rings = [b["face_nodes"][b["face_offsets"][k] : b["face_offsets"][k + 1]] for k in mine]
                rings = [x[r, :2] for r in rings if flat[r].all()]
            else:
                q = x[nodes[flat[nodes]], :2]
                d = q - q.mean(axis=0)
                rings = [q[np.argsort(np.arctan2(d[:, 1], d[:, 0]))]]
            polygons += rings
            cells += [b["first"] + c] * len(rings)
    return polygons, np.array(cells)


def body_outline():
    """The sphere with its bore on the plane z = 0, from the exact numbers."""
    a = np.arcsin(BORE / RADIUS)
    t = np.linspace(a, np.pi - a, 100)
    cap = RADIUS * np.column_stack([np.cos(t), np.sin(t)])
    return Path.make_compound_path(Path(cap, closed=False), Path(cap * [1, -1], closed=False))


def main(run, png):
    with h5py.File(os.path.join(run, "fields.vtkhdf")) as f:
        g, wall = f["VTKHDF/internal"], f["VTKHDF/sphere"]
        polygons, cells = on_plane(g)
        speed, pressure = g["CellData/speed"][:], g["CellData/pressure"][:]
        x = wall["Points"][:] * 1e3
        tri = wall["Polygons/Connectivity"][:].reshape(-1, 3)
        # (the owner is a cell number of the mesh; the file orders cells by block)
        of_cell = np.empty_like(pressure)
        of_cell[g["CellData/GlobalCellIds"][:]] = pressure
        p = of_cell[wall["CellData/OwnerCell"][:]] - 101325.0

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.9), constrained_layout=True, width_ratios=[1.55, 1.0])
    ax = axes[0]
    pc = PolyCollection(polygons, array=speed[cells] * 1e3, cmap=RAINBOW, edgecolors="face", linewidths=0.2)
    ax.add_collection(pc)
    ax.add_patch(PathPatch(body_outline(), facecolor="0.8", edgecolor="k", linewidth=1.2))
    ax.set_xlim(-25, 45)
    ax.set_ylim(-20, 20)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("speed on the plane z = 0, Re 40")
    fig.colorbar(pc, ax=ax, shrink=0.8, label="speed (mm/s)")

    # the wall seen from upstream, slightly from the side and above
    a, b = np.radians(35.0), np.radians(20.0)
    look = np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), -np.sin(b)])
    right = np.cross(look, [0.0, 0.0, 1.0])
    right /= np.linalg.norm(right)
    up = np.cross(right, look)
    corners = x[tri]
    # (the normals of the wall point out of the fluid, into the body)
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    seen = np.flatnonzero(normal @ look > 0.0)
    seen = seen[np.argsort(-(corners[seen].mean(axis=1) @ look))]
    ax = axes[1]
    flat = np.stack([corners[seen] @ right, corners[seen] @ up], axis=2)
    pc = PolyCollection(flat, array=p[seen] * 1e3, cmap=RAINBOW, edgecolors="face", linewidths=0.3, antialiased=False)
    ax.add_collection(pc)
    ax.set_xlim(-11, 11)
    ax.set_ylim(-11, 11)
    ax.axis("off")
    ax.set_title("pressure on the wall, seen from upstream")
    fig.colorbar(pc, ax=ax, shrink=0.8, label="pressure above the outlet (mPa)")
    for ax in axes:
        ax.set_aspect("equal")
    fig.savefig(png, dpi=110)
    print("wrote", png)


if __name__ == "__main__":
    main(*sys.argv[1:3])
