"""A mesh fitted to the plate-fin heat sink of
`examples/meshes/finned_heat_sink_surface.py`, in the same duct as
`examples/cases/flow/immersed_layered_heat_sink_cht.toml`: the reference for
the immersed heat sink of gallery entry 643.

    pip install gmsh numpy
    python3 examples/meshes/finned_heat_sink_mesh.py heat_sink_fitted.msh

Bricks lie along the fins, in the metal and up to 2.2 mm around it, with thin
layers on every wall. Gmsh fills the rest of the duct with quadrilaterals and
triangles, and the whole plan is swept over the height.

    --first    height of the first cells on the sides of the fins and on the
               base (m); at the two ends of the fins and at their tips from
               inside the gaps it is three times that
    --core     largest cells between the fins and around them (m)
    --growth   ratio of neighbouring layers
    --turn     angle of the fins against the wind (degrees)

To run it, take the case file, replace `[mesh.generate]` by
`file = "heat_sink_fitted.msh"` in `[mesh]` and remove the `[immersed]` tables.
The zones are `air` and `sink`, the boundaries carry the names of the box.
"""
import argparse
import math

import gmsh
import numpy as np

LENGTH, FIN, GAP, FINS = 0.030, 0.002, 0.004, 5
BASE, TOP = 0.003, 0.018
WIDTH = FINS * FIN + (FINS - 1) * GAP
X0, X1, HALF, HEIGHT = -0.044, 0.100, 0.032, 0.036
BAND = 0.0022


def layers(first, size, room, growth):
    """Growing cells from `first` up to `size` that fit in `room`."""
    out = []
    while sum(out) + first < room and first < size:
        out.append(first)
        first *= growth
    return out


def one_side(a, b, first, size, growth):
    """Points from `a` to `b`, fine at `a`."""
    d = layers(first, size, b - a, growth)
    rest = b - a - sum(d)
    n = max(1, round(rest / size))
    return points(a, b, d + [rest / n] * n)


def both_sides(a, b, first, size, growth):
    """Points from `a` to `b`, with the heights `first` at the two ends."""
    room, ends, height = b - a, ([], []), list(first)
    while True:
        k = 0 if height[0] <= height[1] else 1
        if sum(ends[0]) + sum(ends[1]) + height[k] > room or height[k] >= size:
            break
        ends[k].append(height[k])
        height[k] *= growth
    rest, last = room - sum(ends[0]) - sum(ends[1]), max(ends[0][-1], ends[1][-1])
    n = max(1, round(rest / min(size, last * growth))) if rest > 0.5 * last else 0
    d = ends[0] + [rest / n] * n + ends[1][::-1] if n else ends[0] + ends[1][::-1]
    return points(a, b, [v * room / sum(d) for v in d])


def points(a, b, steps):
    p = a + np.cumsum([0.0] + steps)
    p[-1] = b
    return p


def chain(*parts):
    return np.concatenate([parts[0]] + [p[1:] for p in parts[1:]])


def axes(first, core, growth):
    """The planes of the bricks along the fins, across them and upwards."""
    l, w = 0.5 * LENGTH, 0.5 * WIDTH
    end = one_side(l, l + BAND, first, core, growth)
    x = chain(-end[::-1], both_sides(-l, l, (3 * first, 3 * first), core, growth), end)
    side = one_side(w, w + BAND, first, core, growth)
    across, y = [-side[::-1]], -w
    for i in range(2 * FINS - 1):
        if i % 2 == 0:
            across.append(np.linspace(y, y + FIN, max(4, round(FIN / core)) + 1))
            y += FIN
        else:
            across.append(both_sides(y, y + GAP, (first, first), 0.7 * core, growth))
            y += GAP
    up = chain(
        np.linspace(0.0, BASE, max(4, round(BASE / core)) + 1),
        both_sides(BASE, TOP, (first, 3 * first), 1.3 * core, growth),
        one_side(TOP, HEIGHT, first, 1.8 * core, growth),
    )
    return x, chain(*across, side), up


def outside(ring, core):
    """Quadrilaterals and triangles between the closed line `ring` and the
    duct: nodes, elements, the edges on the sides of the duct and the nodes of
    the ring."""
    model = gmsh.model
    geo, mesh = model.geo, model.mesh
    inner = [geo.addPoint(x, y, 0, core) for x, y in ring]
    lines = [geo.addLine(a, b) for a, b in zip(inner, inner[1:] + inner[:1])]
    box = [(X0, -HALF), (X1, -HALF), (X1, HALF), (X0, HALF)]
    outer = [geo.addPoint(x, y, 0, 3 * core) for x, y in box]
    sides = [geo.addLine(a, b) for a, b in zip(outer, outer[1:] + outer[:1])]
    face = geo.addPlaneSurface([geo.addCurveLoop(sides), geo.addCurveLoop(lines)])
    geo.synchronize()
    for line in lines:
        mesh.setTransfiniteCurve(line, 2)
    size = mesh.field
    size.add("MathEval", 1)
    size.setString(1, "F", f"Min({core}*(1+(Sqrt(x*x+y*y)-0.018)/0.012), {2.3 * core})")
    size.setAsBackgroundMesh(1)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)
    mesh.setRecombine(2, face)
    mesh.generate(2)
    tags, xyz, _ = mesh.getNodes()
    at = np.zeros(int(tags.max()) + 1, int)
    at[tags.astype(int)] = np.arange(len(tags))
    kinds, _, nodes = mesh.getElements(2)
    cells = {int(k): at[n.astype(int)] for k, n in zip(kinds, nodes)}
    tri = cells.get(2, np.zeros(0, int)).reshape(-1, 3)
    quad = cells.get(3, np.zeros(0, int)).reshape(-1, 4)
    edges = [at[mesh.getElements(1, s)[2][0].astype(int)].reshape(-1, 2) for s in sides]
    corner = [at[int(mesh.getNodes(0, p)[0][0])] for p in inner]
    return xyz.reshape(-1, 3)[:, :2], tri, quad, edges, corner


def main():
    ask = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ask.add_argument("out")
    ask.add_argument("--first", type=float, default=1e-4)
    ask.add_argument("--core", type=float, default=1.4e-3)
    ask.add_argument("--growth", type=float, default=1.3)
    ask.add_argument("--turn", type=float, default=20.0)
    args = ask.parse_args()

    x, y, z = axes(args.first, args.core, args.growth)
    nx, ny, nz = len(x), len(y), len(z)
    c, s = math.cos(math.radians(args.turn)), math.sin(math.radians(args.turn))

    def turned(i, j):
        return c * x[i] - s * y[j], s * x[i] + c * y[j]

    around = [(i, 0) for i in range(nx - 1)] + [(nx - 1, j) for j in range(ny - 1)]
    around += [(i, ny - 1) for i in range(nx - 1, 0, -1)] + [(0, j) for j in range(ny - 1, 0, -1)]
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    plan, tri, quad, edges, corner = outside([turned(i, j) for i, j in around], args.core)

    # the plan of the bricks, on the nodes of the ring
    node = np.full((nx, ny), -1)
    for (i, j), n in zip(around, corner):
        node[i, j] = n
    more = []
    for i in range(nx):
        for j in range(ny):
            if node[i, j] < 0:
                node[i, j] = len(plan) + len(more)
                more.append(turned(i, j))
    plan = np.vstack([plan, more])
    brick = np.stack([node[:-1, :-1], node[1:, :-1], node[1:, 1:], node[:-1, 1:]], -1).reshape(-1, 4)
    xm, ym = (0.5 * (v[1:] + v[:-1]) for v in (x, y))
    xm, ym = (v.ravel() for v in np.meshgrid(xm, ym, indexing="ij"))
    base = (abs(xm) < 0.5 * LENGTH) & (abs(ym) < 0.5 * WIDTH)
    fin = base & ((ym + 0.5 * WIDTH) % (FIN + GAP) < FIN)

    def upright(cells):
        """The cells with their nodes counter-clockwise."""
        p = plan[cells]
        q = np.roll(p, -1, 1)
        area = np.sum(p[..., 0] * q[..., 1] - q[..., 0] * p[..., 1], 1)
        return np.where(area[:, None] < 0, cells[:, ::-1], cells)

    quads, tri = upright(np.vstack([quad, brick])), upright(tri)
    air = np.zeros(len(quad), bool)
    base, fin = np.concatenate([air, base]), np.concatenate([air, fin])

    # sweep the plan over the height
    m = len(plan)
    solid = np.concatenate([base if b <= BASE + 1e-9 else fin & (b <= TOP + 1e-9) for b in z[1:]])
    hexa = np.vstack([np.hstack([quads + k * m, quads + (k + 1) * m]) for k in range(nz - 1)])
    prism = np.vstack([np.hstack([tri + k * m, tri + (k + 1) * m]) for k in range(nz - 1)])
    xyz = np.vstack([np.column_stack([plan, np.full(m, h)]) for h in z])

    gmsh.clear()
    model, count = gmsh.model, 0
    for tag in range(1, 7):
        model.addDiscreteEntity(2, tag)
    model.addDiscreteEntity(3, 1, [1, 2, 3, 4, 5, 6])
    model.addDiscreteEntity(3, 2, [5])
    model.mesh.addNodes(3, 1, np.arange(1, len(xyz) + 1), xyz.ravel())

    def add(tag, kind, cells):
        nonlocal count
        if len(cells):
            model.mesh.addElementsByType(tag, kind, np.arange(count + 1, count + len(cells) + 1), cells.ravel() + 1)
            count += len(cells)

    for tag, e in zip((3, 2, 4, 1), edges):
        a, b = e[:, 0], e[:, 1]
        add(tag, 3, np.vstack([np.column_stack([a + k * m, b + k * m, b + (k + 1) * m, a + (k + 1) * m]) for k in range(nz - 1)]))
    for tag, k in ((5, 0), (6, nz - 1)):
        add(tag, 3, quads + k * m)
        add(tag, 2, tri + k * m)
    add(1, 5, hexa[~solid])
    add(1, 6, prism)
    add(2, 5, hexa[solid])
    for tag, name in enumerate(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), 1):
        model.addPhysicalGroup(2, [tag], tag, name)
    model.addPhysicalGroup(3, [1], 7, "air")
    model.addPhysicalGroup(3, [2], 8, "sink")
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(args.out)
    gmsh.finalize()
    print(f"{args.out}: {len(hexa) + len(prism)} cells, {int(solid.sum())} of them metal")


if __name__ == "__main__":
    main()
