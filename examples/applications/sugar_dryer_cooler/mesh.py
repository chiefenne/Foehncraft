"""A fluid bed dryer-cooler for sugar crystals as one structured hex mesh:
two air chambers under the bed (hot air for the dryer, cool air for the
cooler), the bed of crystals on the distributor plate, and two hoods over
the bed with their own exhausts.

    pip install gmsh numpy
    python3 examples/applications/sugar_dryer_cooler/mesh.py            # about 50 k cells
    python3 examples/applications/sugar_dryer_cooler/mesh.py --fine     # about 400 k cells

Geometry (m; generic, not from a real plant). The trough runs along x,
1.6 m long; the half z >= 0 of its 0.6 m width is meshed (z = 0 is a
symmetry plane). Heights: air chambers 0 to 0.15, bed 0.15 to 0.35,
hoods 0.35 to 0.8. A partition 40 mm thick at x = 0.88 to 0.92 splits the
chambers and the hoods; the hoods' partition ends 50 mm above the bed, so
the bed runs on under it from the dryer into the cooler. The air enters
each chamber through its floor (the outlet of a fan box, drawn only in
the picture) and leaves each hood through an exhaust in the roof, 0.3 m
long and as wide as the trough.

Cell zones: `chamber-dryer`, `chamber-cooler`, `bed`, `hood-dryer`,
`hood-cooler`. Boundaries: `hot-air`, `cool-air`, `exhaust-dryer`,
`exhaust-cooler`, `symmetry`, `walls`. Written in metres, MSH 4.1.
"""
import argparse
import os

import gmsh
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
X_PART = (0.88, 0.92)
Y_BED = (0.15, 0.35)
Y_GAP = 0.40  # the hoods' partition starts here
INLETS = {"hot-air": (0.0, 0.88), "cool-air": (0.92, 1.60)}  # x range on the floor y = 0
EXHAUSTS = {"exhaust-dryer": (0.30, 0.60), "exhaust-cooler": (1.10, 1.40)}  # x range on the roof y = 0.8


def axis(breaks, h):
    pts = [breaks[0]]
    for a, b in zip(breaks[:-1], breaks[1:]):
        n = max(1, int(round((b - a) / h)))
        pts += list(np.linspace(a, b, n + 1)[1:])
    return np.array(pts)


def build(fine, out):
    s = 0.5 if fine else 1.0
    x = axis([0.0, 0.30, 0.60, 0.88, 0.92, 1.10, 1.40, 1.60], 0.02 * s)
    y = axis([0.0, 0.12], 0.024 * s)
    y = np.concatenate([y, axis([0.12, 0.15], 0.01 * s)[1:]])
    y = np.concatenate([y, axis([0.15, 0.35], 0.01 * s)[1:], axis([0.35, 0.38], 0.01 * s)[1:], axis([0.38, 0.40], 0.02 * s)[1:], axis([0.40, 0.80], 0.025 * s)[1:]])
    z = axis([0.0, 0.30], 0.02 * s)
    nx, ny, nz = len(x), len(y), len(z)
    xc, yc, zc = 0.5 * (x[1:] + x[:-1]), 0.5 * (y[1:] + y[:-1]), 0.5 * (z[1:] + z[:-1])

    # zone of every cell (-1 = no cell: the partition)
    X, Y, Z = np.meshgrid(xc, yc, zc, indexing="ij")
    zone = np.full(X.shape, -1, int)
    names = ["chamber-dryer", "chamber-cooler", "bed", "hood-dryer", "hood-cooler", "grade-1", "grade-2", "grade-3"]
    part = (X > X_PART[0]) & (X < X_PART[1])
    below, inbed, above = Y < Y_BED[0], (Y > Y_BED[0]) & (Y < Y_BED[1]), Y > Y_BED[1]
    zone[below & (X < X_PART[0])] = 0
    zone[below & (X > X_PART[1])] = 1
    zone[inbed] = 2
    zone[above & (X < X_PART[0])] = 3
    zone[above & (X > X_PART[1])] = 4
    zone[above & part & (Y < Y_GAP)] = 3  # the gap under the hoods' partition belongs to the dryer hood
    # three layers of 10 mm on each side of the bed with a resistance that
    # falls by ten per layer (grade-1 next to the bed): the jump of the
    # resistance from the bed to the free air in one face makes the
    # pressure-velocity coupling put a false jet along the bed
    for g, (a, b) in enumerate(((0.14, 0.15), (0.13, 0.14), (0.12, 0.13))):
        zone[(Y > a) & (Y < b) & ~part] = 5 + g
    for g, (a, b) in enumerate(((0.35, 0.36), (0.36, 0.37), (0.37, 0.38))):
        zone[(Y > a) & (Y < b)] = 5 + g
    nid = lambda i, j, k: 1 + i + nx * (j + ny * k)
    I, J, K = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    coords = np.column_stack([x[I.ravel("F")], y[J.ravel("F")], z[K.ravel("F")]])
    # ravel("F") runs i fastest, then j, then k: matches nid

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("sugar_dryer_cooler")
    vol_tags = {}
    for zi, name in enumerate(names):
        vol_tags[name] = zi + 1
        gmsh.model.addDiscreteEntity(3, zi + 1)
    all_nodes = np.arange(1, nx * ny * nz + 1)
    gmsh.model.mesh.addNodes(3, 1, all_nodes, coords.ravel())

    etag = 1
    for zi, name in enumerate(names):
        idx = np.argwhere(zone == zi)
        conn = []
        for i, j, k in idx:
            conn += [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                     nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
        tags = np.arange(etag, etag + len(idx))
        etag += len(idx)
        gmsh.model.mesh.addElementsByType(zi + 1, 5, tags, conn)
        gmsh.model.addPhysicalGroup(3, [zi + 1], name=name)

    # boundary faces: every face of a cell with no cell on the other side
    faces = {}

    def add(name, quad):
        faces.setdefault(name, []).extend(quad)

    def has(i, j, k):
        return 0 <= i < nx - 1 and 0 <= j < ny - 1 and 0 <= k < nz - 1 and zone[i, j, k] >= 0

    for i, j, k in np.argwhere(zone >= 0):
        cx, cy, cz = xc[i], yc[j], zc[k]
        for d, (di, dj, dk) in enumerate(((-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1))):
            if has(i + di, j + dj, k + dk):
                continue
            if d < 2:
                a = i + (1 if di > 0 else 0)
                q = [nid(a, j, k), nid(a, j + 1, k), nid(a, j + 1, k + 1), nid(a, j, k + 1)]
            elif d < 4:
                b = j + (1 if dj > 0 else 0)
                q = [nid(i, b, k), nid(i, b, k + 1), nid(i + 1, b, k + 1), nid(i + 1, b, k)]
            else:
                c = k + (1 if dk > 0 else 0)
                q = [nid(i, j, c), nid(i + 1, j, c), nid(i + 1, j + 1, c), nid(i, j + 1, c)]
            name = "walls"
            if d == 4:
                name = "symmetry"
            elif d == 2 and j == 0:
                for n, (a, b) in INLETS.items():
                    if a < cx < b:
                        name = n
            elif d == 3 and j == ny - 2:
                for n, (a, b) in EXHAUSTS.items():
                    if a < cx < b:
                        name = n
            add(name, q)

    for si, (name, conn) in enumerate(sorted(faces.items())):
        gmsh.model.addDiscreteEntity(2, si + 1)
        n = len(conn) // 4
        gmsh.model.mesh.addElementsByType(si + 1, 3, np.arange(etag, etag + n), conn)
        etag += n
        gmsh.model.addPhysicalGroup(2, [si + 1], name=name)

    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(out)
    gmsh.finalize()
    print(f"{out}: {int((zone >= 0).sum())} cells, " + ", ".join(f"{k} {len(v) // 4}" for k, v in sorted(faces.items())))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--fine", action="store_true", help="half the spacing (about 400 k cells)")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    build(a.fine, a.out or os.path.join(HERE, "sugar_dryer_cooler_fine.msh" if a.fine else "sugar_dryer_cooler.msh"))
