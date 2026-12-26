"""A propeller from the run of one blade passage (step 36, stage CV5): the
pressure on the blades, the vapour on them and the flow in the passage.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.propeller blades OUT.png RUN "TITLE" [FILE.vtkhdf] [--level 0.5]
    python3 -m tools.plot.propeller cut OUT.png RUN "TITLE" [FILE.vtkhdf]

`blades`: the whole propeller seen from upstream and from downstream,
every blade a turned copy of the one that was computed. The colour is the
pressure coefficient (p - p_0) / (1/2 rho (n D)^2); the white surface is
where the vapour fills the share `level` of the cell (half).
`cut`: the axial speed, the pressure and, with cavitation, the share of
vapour over length and radius, each the mean round the whole ring.

The propeller turns about x, water flows in +x; the numbers of the
operating point come from the case file (`[constants] spin`) and the blade
count and diameter from the constants below.
"""

import itertools
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW

BLADES, DIAMETER = 5, 0.25
HUB = (-0.095, 0.135)  # m along the axis: the part of the hub shown
HEX_TETS = ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6))
WEDGE_TETS = ((0, 1, 2, 5), (0, 1, 5, 4), (0, 4, 5, 3))


class Run:
    """The cells of a fields file (own cells, the blocks put together)."""

    def __init__(self, folder, name=None):
        root = h5py.File(os.path.join(folder, name or "fields.vtkhdf"))["VTKHDF"]
        g = root["internal"]
        self.points, cells, offsets, a, b, c = g["Points"][:], [], [0], 0, 0, 0
        con, off = g["Connectivity"][:], g["Offsets"][:]
        for q, (nc, npt, nk) in enumerate(zip(g["NumberOfCells"][:], g["NumberOfPoints"][:], g["NumberOfConnectivityIds"][:])):
            cells.append(con[c:c + nk] + b)
            offsets.extend(off[a + q + 1:a + q + nc + 1] + offsets[a])
            a, b, c = a + nc, b + npt, c + nk
        self.nodes, self.offsets = np.concatenate(cells), np.array(offsets)
        self.data = g["CellData"]
        self.own = self.data["vtkGhostType"][:] == 0
        self.number = self.data["GlobalCellIds"][:]
        self.count = np.diff(self.offsets)
        self.root = root

    def field(self, name):
        if name not in self.data:
            sys.exit(f"no field `{name}` in the file; it has {', '.join(sorted(self.data))}")
        return self.data[name][:]

    def has(self, name):
        return name in self.data

    def at_nodes(self, v):
        """Mean of the cells about every node; points of equal place count as one."""
        _, same = np.unique(np.round(self.points, 9), axis=0, return_inverse=True)
        same = same.ravel()
        n = same[self.nodes]
        w = np.repeat(self.own.astype(float), self.count)
        total = np.bincount(n, w * np.repeat(v, self.count), same.max() + 1)
        return (total / np.maximum(np.bincount(n, w, same.max() + 1), 1.0))[same]

    def wall(self, name):
        """Polygons of a boundary and the owner cell of each."""
        g = self.root[name]
        con, off = g["Polygons/Connectivity"][:], g["Polygons/Offsets"][:]
        return g["Points"][:], [con[i:j] for i, j in itertools.pairwise(off)], g["CellData/OwnerCell"][:]

    def surface(self, v, level):
        """Triangles of the surface v = level (marching tetrahedra on node values)."""
        f = self.at_nodes(v)
        tets = []
        for size, table in ((8, HEX_TETS), (6, WEDGE_TETS)):
            i = np.where(self.own & (self.count == size))[0]
            if len(i):
                c = self.nodes[self.offsets[i][:, None] + np.arange(size)]
                tets.append(c[:, np.array(table)].reshape(-1, 4))
        t = np.vstack(tets)
        inside = f[t] > level
        t, inside = t[inside.any(1) & ~inside.all(1)], inside[inside.any(1) & ~inside.all(1)]
        out = []

        def cut(a, b):
            s = ((level - f[a]) / (f[b] - f[a]))[:, None]
            return self.points[a] + s * (self.points[b] - self.points[a])

        for flip in (False, True):
            m = inside if not flip else ~inside
            one = m.sum(1) == 1
            q = t[one]
            k = m[one].argmax(1)
            o = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])[k]
            r = np.arange(len(q))
            out.append(np.stack([cut(q[r, k], q[r, o[:, j]]) for j in range(3)], 1))
        two = inside.sum(1) == 2
        q, m = t[two], inside[two]
        if len(q):
            order = np.argsort(~m, axis=1, kind="stable")
            a, b, c, d = np.take_along_axis(q, order, 1).T
            p, r, s, u = cut(a, c), cut(a, d), cut(b, d), cut(b, c)
            out += [np.stack([p, r, s], 1), np.stack([p, s, u], 1)]
        return np.concatenate(out) if out else np.zeros((0, 3, 3))


def operating_point(folder):
    import tomllib

    with open(os.path.join(folder, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    n = abs(case["constants"]["spin"]) / (2 * math.pi)
    p0 = case["boundary"]["outlet"]["pressure"]
    if isinstance(p0, str):
        table = case["tables"][next(t for t in case["tables"] if t + "(" in p0)]
        p0 = table["y"][-1]
    elif case["fluid"].get("pressure_values") == "gauge":
        p0 += case["fluid"].get("operating_pressure", 0.0)
    return case["fluid"]["density"], n, p0


def turned(points, blade):
    a = 2 * math.pi * blade / BLADES
    c, s = math.cos(a), math.sin(a)
    x, y, z = points[..., 0], points[..., 1], points[..., 2]
    return np.stack([x, c * y - s * z, s * y + c * z], -1)


TILT = math.radians(28)


def view(points, upstream, tilt=TILT):
    """Picture coordinates (right, up) and the depth towards the viewer."""
    x, y, z = points[..., 0], points[..., 1], points[..., 2]
    side = -1.0 if upstream else 1.0
    right, towards = -side * y, side * x          # the viewer looks along the axis
    c, s = math.cos(tilt), math.sin(tilt)
    return c * right + s * towards, z, c * towards - s * right


def normal(p):
    n = np.cross(p[1] - p[0], p[2] - p[0]) if len(p) == 3 else np.cross(p[2] - p[0], p[3] - p[1])
    return n / max(np.linalg.norm(n), 1e-30)


def near_side(run, triangles, reach=0.004):
    """For vapour close to a blade the normal of the blade face it lies on
    (out of the water), zero for vapour that is free in the water."""
    out = np.zeros((len(triangles), 3))
    if not len(triangles):
        return out
    pts, faces, _ = run.wall("blade")
    centre, face = np.array([pts[f].mean(0) for f in faces]), np.array([normal(pts[f]) for f in faces])
    q = triangles.mean(1)
    k = np.concatenate([np.argsort(((part[:, None] - centre) ** 2).sum(-1), axis=1)[:, :12]
                        for part in np.array_split(q, len(q) // 500 + 1)])
    distance = np.linalg.norm(q[:, None] - centre[k], axis=-1)
    above = np.einsum("tj,tkj->tk", q, face[k]) - np.einsum("tkj,tkj->tk", centre[k], face[k]) < 0
    first = np.where(above.any(1), above.argmax(1), 0)
    row = np.arange(len(q))
    near = distance[row, first] < reach
    out[near] = face[k[row, first]][near]
    return out


def blades(out, folder, title, name=None, level=0.5):
    run = Run(folder, name)
    rho, n, p0 = operating_point(folder)
    p = np.zeros(run.number.max() + 1)
    p[run.number[run.own]] = run.field("pressure")[run.own]
    cp = (p - p0) / (0.5 * rho * (n * DIAMETER) ** 2)
    vapour = np.zeros((0, 3, 3))
    names = [k for k in run.data if k.startswith("alpha") or k.endswith("_fraction")]
    if names:
        vapour = run.surface(run.field(names[0]), level)
    side = near_side(run, vapour)
    thin = np.zeros(run.number.max() + 1, bool)     # wall cells full of vapour
    if names:
        thin[run.number[run.own]] = run.field(names[0])[run.own] > level
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 6.6), constrained_layout=True)
    limits = (-3.0, 1.0)
    colour = plt.Normalize(*limits)
    for ax, upstream in zip(axes, (True, False)):
        polys, colours, depth = [], [], []
        for wall in ("hub", "blade"):
            pts, faces, owner = run.wall(wall)
            for face, o in zip(faces, owner):
                q = pts[face]
                if wall == "hub" and (q[:, 0].min() < HUB[0] or q[:, 0].max() > HUB[1]):
                    continue
                base = np.array(plt.get_cmap(RAINBOW)(colour(cp[o]))[:3]) if wall == "blade" else np.array([0.55, 0.55, 0.58])
                if wall == "blade" and thin[o]:
                    base = np.ones(3)
                for b in range(BLADES):
                    w = turned(q, b)
                    a, up, d = view(w, upstream)
                    # the faces point out of the water: those that point to the
                    # viewer show their back (the blades are knife-thin at the tip)
                    if normal(w) @ np.stack(view(np.eye(3), upstream))[2] > 0:
                        continue
                    k = normal(np.stack([a, up, d], 1))
                    light = 0.62 + 0.38 * abs(k @ np.array([-0.35, 0.45, 0.82]))
                    polys.append(np.stack([a, up], 1) * 1e3)
                    colours.append(np.clip(base * light, 0, 1))
                    depth.append(d.mean())
        for x_end in HUB:                              # close the ends of the hub
            ring = run.wall("hub")[0]
            near = ring[(ring[:, 0] >= HUB[0]) & (ring[:, 0] <= HUB[1])]
            near = near[np.abs(near[:, 0] - x_end) == np.abs(near[:, 0] - x_end).min()]
            t = np.linspace(0, 2 * math.pi, 73)
            size = np.hypot(near[:, 1], near[:, 2]).max()
            disc = np.stack([np.full_like(t, near[0, 0]), size * np.cos(t), size * np.sin(t)], -1)
            a, up, d = view(disc, upstream)
            polys.append(np.stack([a, up], 1) * 1e3)
            colours.append(np.array([0.42, 0.42, 0.46]))
            depth.append(d.mean())
        for tri, away in zip(vapour, side):
            for b in range(BLADES):
                if turned(away, b) @ np.stack(view(np.eye(3), upstream))[2] > 0:
                    continue                       # on the far side of its blade
                a, up, d = view(turned(tri, b), upstream)
                k = normal(np.stack([a, up, d], 1))
                light = 0.72 + 0.28 * abs(k @ np.array([-0.35, 0.45, 0.82]))
                polys.append(np.stack([a, up], 1) * 1e3)
                colours.append(np.full(3, light))
                depth.append(d.mean() + 2e-4)
        order = np.argsort(depth)
        ax.add_collection(PolyCollection([polys[i] for i in order], facecolors=[colours[i] for i in order], edgecolors="face", linewidths=0.2))
        ax.set_xlim(-140, 140)
        ax.set_ylim(-135, 135)
        ax.set_aspect("equal")
        ax.set_facecolor("#20262e")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title("From upstream (suction side)" if upstream else "From downstream (pressure side)", fontsize=11)
    bar = fig.colorbar(plt.cm.ScalarMappable(colour, RAINBOW), ax=axes, pad=0.01, shrink=0.85)
    bar.set_label("pressure coefficient (p − p₀) / (½ ρ n² D²)")
    fig.suptitle(title, fontsize=12)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(json.dumps({"image": out, "vapour_triangles": len(vapour)}))


def ring_means(run, fields, x_edges, r_edges):
    """Sums over the passage in rings (x, r), and the volume: every hexahedron
    is cut into pieces no longer than a ring, its values linear in between."""
    i = np.where(run.own & (run.count == 8))[0]
    c = run.nodes[run.offsets[i][:, None] + np.arange(8)]
    p = run.points[c]
    values = np.stack([run.at_nodes(v)[c] for v in fields], -1)
    span = 0.7 * (x_edges[1] - x_edges[0])
    sides = (((0, 1), (3, 2), (4, 5), (7, 6)), ((0, 3), (1, 2), (4, 7), (5, 6)), ((0, 4), (1, 5), (2, 6), (3, 7)))
    length = np.stack([np.max([np.linalg.norm(p[:, a] - p[:, b], axis=1) for a, b in s], 0) for s in sides], 1)
    r = np.hypot(p[..., 1], p[..., 2])
    seen = (p[..., 0].max(1) > x_edges[0]) & (p[..., 0].min(1) < x_edges[-1]) & (r.min(1) < r_edges[-1])
    # powers of two: few different ways to cut
    pieces = 2 ** np.clip(np.ceil(np.log2(np.maximum(length / span, 1.0))), 0, 5).astype(int)
    shape = (len(x_edges) - 1, len(r_edges) - 1)
    sums, volume = np.zeros((len(fields), *shape)), np.zeros(shape)
    for cut3 in np.unique(pieces[seen], axis=0):
        e = np.where(seen & (pieces == cut3).all(1))[0]
        a, b, g = (m.ravel() for m in np.meshgrid(*[(np.arange(k) + 0.5) / k for k in cut3], indexing="ij"))
        w = np.stack([(1 - a) * (1 - b) * (1 - g), a * (1 - b) * (1 - g), a * b * (1 - g), (1 - a) * b * (1 - g),
                      (1 - a) * (1 - b) * g, a * (1 - b) * g, a * b * g, (1 - a) * b * g], 1)
        for part in np.array_split(e, max(1, len(e) * len(w) // 2_000_000)):
            q, v = np.einsum("sn,end->esd", w, p[part]), np.einsum("sn,enf->esf", w, values[part])
            d = [p[part][:, j] - p[part][:, 0] for j in (1, 3, 4)]
            size = np.abs(np.einsum("ij,ij->i", np.cross(d[0], d[1]), d[2])) / len(w)
            size = np.repeat(size, len(w))
            at = (q[..., 0].ravel(), np.hypot(q[..., 1], q[..., 2]).ravel())
            volume += np.histogram2d(*at, (x_edges, r_edges), weights=size)[0]
            for k in range(len(fields)):
                sums[k] += np.histogram2d(*at, (x_edges, r_edges), weights=size * v[..., k].ravel())[0]
    return sums, volume


def cut(out, folder, title, name=None):
    run = Run(folder, name)
    rho, n, p0 = operating_point(folder)
    u = run.field("velocity")[:, 0]
    panels = [("axial speed / inflow", u / np.median(u[run.own]), (0.0, 2.2)),
              ("pressure coefficient", (run.field("pressure") - p0) / (0.5 * rho * (n * DIAMETER) ** 2), (-1.5, 1.0))]
    names = [k for k in run.data if k.startswith("alpha") or k.endswith("_fraction")]
    if names:
        panels.append(("share of vapour", run.field(names[0]), (0.0, 0.1)))
    x_edges, r_edges = np.linspace(-0.15, 0.35, 251), np.linspace(0.0, 0.2, 101)
    sums, volume = ring_means(run, [v for _, v, _ in panels], x_edges, r_edges)
    fig, axes = plt.subplots(len(panels), 1, figsize=(8.8, 3.3 * len(panels)), sharex=True, constrained_layout=True)
    for ax, (label, _, lim), total in zip(axes, panels, sums):
        with np.errstate(invalid="ignore"):
            im = ax.pcolormesh(1e3 * x_edges, 1e3 * r_edges, (total / volume).T, cmap=RAINBOW, vmin=lim[0], vmax=lim[1])
        ax.set_ylabel("radius (mm)")
        ax.set_aspect("equal")
        ax.set_facecolor("#20262e")
        fig.colorbar(im, ax=ax, label=label, pad=0.01)
    axes[0].set_title(title, fontsize=11)
    axes[-1].set_xlabel("along the axis (mm)")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(json.dumps({"image": out}))


def main():
    a = sys.argv[1:]
    level = 0.5
    if "--level" in a:
        k = a.index("--level")
        level = float(a[k + 1])
        del a[k:k + 2]
    if len(a) in (4, 5) and a[0] == "blades":
        blades(*a[1:], level=level)
    elif len(a) in (4, 5) and a[0] == "cut":
        cut(*a[1:])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
