"""A flattened heat pipe of a laptop as one conformal multi-region mesh:
copper wall, a two-layer wick (sintered powder on the wall, a coarse screen
towards the vapour) and the vapour core, closed at both ends.

    pip install gmsh
    python3 examples/applications/laptop_heat_pipe/mesh.py              # level 1, about 150 k cells
    python3 examples/applications/laptop_heat_pipe/mesh.py --level 0    # smoke, about 20 k cells
    python3 examples/applications/laptop_heat_pipe/mesh.py --level 2    # about 1.1 M cells

Geometry (mm; generic, not from a real product). The pipe runs along x,
180 mm long. Its section is a stadium (two flats and two half circles),
10 mm wide (z) and 2.5 mm thick (y); the half z >= 0 is meshed (z = 0 is a
symmetry plane). From the outside in: wall 0.25 mm, powder 0.3 mm, screen
0.15 mm, and the vapour core (1.1 mm high). The end caps have the same
three layers. On the lower flat (y = 0): the CPU at x = 10 to 25 mm, the
GPU at x = 35 to 50 mm, and the condenser at x = 110 to 180 mm.

Method. The section is drawn as rings of four-sided blocks (flat, two
quarter arcs, flat) per layer, the core as a rectangle and a half disc;
all blocks are structured apart from the half disc (unstructured quads).
The section is extruded along x in segments, so every cell is a hexahedron
(a few prisms in the half disc where a triangle is left). In the cap
segments the inner zones take the zone of the layer that closes the pipe.

Cell zones: `wall`, `powder`, `screen`, `core`. Boundaries: `cpu`, `gpu`,
`condenser`, `outer` (the rest of the outside and the two ends),
`symmetry`. Written in metres.
"""
import argparse, os
import gmsh

HERE = os.path.dirname(os.path.abspath(__file__))
LENGTH, HALF_WIDTH, THICK = 180.0, 5.0, 2.5
LAYERS = (("wall", 0.25), ("powder", 0.30), ("screen", 0.15))
ZONES = ("wall", "powder", "screen", "core")
# the patches of the lower flat: name, x from, x to
PATCHES = (("cpu", 10.0, 25.0), ("gpu", 35.0, 50.0), ("condenser", 110.0, 180.0))


def build(level, out):
    f = 2**level  # cells per direction against level 0
    n_layer = [max(2, f)] * 3  # cells across the wall, the powder and the screen
    n_flat, n_arc, n_core, dx = 8 * f, 6 * f, 4 * f, 1.2 / f
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setNumber("General.Verbosity", 2)
    geo = gmsh.model.geo
    r0 = THICK / 2
    flat = HALF_WIDTH - r0  # half length of the flats
    radii = [r0]
    for _, t in LAYERS:
        radii.append(radii[-1] - t)
    centre = geo.addPoint(0, r0, flat)
    # the points of every offset of the stadium: A (symmetry, low), B (arc
    # start), M (arc middle), D (arc end), E (symmetry, top)
    pts = []
    for r in radii:
        pts.append(
            [
                geo.addPoint(0, r0 - r, 0),
                geo.addPoint(0, r0 - r, flat),
                geo.addPoint(0, r0, flat + r),
                geo.addPoint(0, r0 + r, flat),
                geo.addPoint(0, r0 + r, 0),
            ]
        )
    # the contour of every offset (four curves) and the radial lines
    contour, radial = [], []
    for p in pts:
        contour.append(
            [
                geo.addLine(p[0], p[1]),
                geo.addCircleArc(p[1], centre, p[2]),
                geo.addCircleArc(p[2], centre, p[3]),
                geo.addLine(p[3], p[4]),
            ]
        )
    for k in range(len(LAYERS)):
        radial.append([geo.addLine(pts[k][j], pts[k + 1][j]) for j in range(5)])
    counts = [n_flat, n_arc, n_arc, n_flat]
    for c in contour:
        for curve, n in zip(c, counts):
            geo.mesh.setTransfiniteCurve(curve, n + 1)
    for k, lines in enumerate(radial):
        for line in lines:
            geo.mesh.setTransfiniteCurve(line, n_layer[k] + 1)
    section = []  # (surface, zone index)
    for k in range(len(LAYERS)):
        for j in range(4):
            loop = geo.addCurveLoop([contour[k][j], radial[k][j + 1], -contour[k + 1][j], -radial[k][j]])
            s = geo.addPlaneSurface([loop])
            geo.mesh.setTransfiniteSurface(s)
            geo.mesh.setRecombine(2, s)
            section.append((s, k))
    # the core: a rectangle and a half disc
    inner = pts[-1]
    low_high = geo.addLine(inner[1], inner[3])
    sym = geo.addLine(inner[4], inner[0])
    for line in (low_high, sym):
        geo.mesh.setTransfiniteCurve(line, n_core + 1)
    c = contour[-1]
    s = geo.addPlaneSurface([geo.addCurveLoop([c[0], low_high, c[3], sym])])
    geo.mesh.setTransfiniteSurface(s)
    geo.mesh.setRecombine(2, s)
    section.append((s, 3))
    s = geo.addPlaneSurface([geo.addCurveLoop([c[1], c[2], -low_high])])
    geo.mesh.setRecombine(2, s)
    section.append((s, 3))

    # the segments along x: the cap layers (depth = the innermost zone that
    # exists there), then the pipe cut at the patch ends
    caps, x = [], 0.0
    for depth, (_, t) in enumerate(LAYERS):
        caps.append((x, x + t, depth, n_layer[depth]))
        x += t
    cuts = sorted({x, LENGTH - x} | {v for _, a, b in PATCHES for v in (a, b) if x < v < LENGTH - x})
    segments = list(caps)
    for a, b in zip(cuts, cuts[1:]):
        segments.append((a, b, 3, max(1, round((b - a) / dx))))
    segments += [(LENGTH - b, LENGTH - a, depth, n) for a, b, depth, n in reversed(caps)]

    zones = {z: [] for z in ZONES}
    base = [s for s, _ in section]
    for a, b, depth, n in segments:
        ext = geo.extrude([(2, s) for s in base], b - a, 0, 0, numElements=[n], recombine=True)
        vols = [i for i, (d, _) in enumerate(ext) if d == 3]
        assert len(vols) == len(base)
        for (_, k), i in zip(section, vols):
            zones[ZONES[min(k, depth)]].append(ext[i][1])
        base = [ext[i - 1][1] for i in vols]
    geo.synchronize()
    for z in ZONES:
        gmsh.model.addPhysicalGroup(3, zones[z], name=z)

    # the outer faces by their position
    eps = 1e-4
    groups = {name: [] for name, _, _ in PATCHES}
    groups.update(outer=[], symmetry=[])
    for _, s in gmsh.model.getEntities(2):
        up, _ = gmsh.model.getAdjacencies(2, s)
        if len(up) != 1:
            continue
        x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(2, s)
        if z1 < eps and abs(x1 - x0) > eps:
            groups["symmetry"].append(s)
            continue
        name = "outer"
        if y1 < eps:  # the lower flat
            xm = 0.5 * (x0 + x1)
            name = next((p for p, a, b in PATCHES if a < xm < b), "outer")
        groups[name].append(s)
    for name, tags in groups.items():
        assert tags, name
        gmsh.model.addPhysicalGroup(2, tags, name=name)

    gmsh.option.setNumber("Mesh.MeshSizeMax", 2 * radii[-1] / n_core)
    gmsh.option.setNumber("Mesh.Algorithm", 8)  # frontal Delaunay for quads (the half disc)
    gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 3)
    gmsh.option.setNumber("Mesh.ScalingFactor", 0.001)
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(out)
    types, tags, _ = gmsh.model.mesh.getElements(3)
    names = {4: "tets", 5: "hexahedra", 6: "prisms", 7: "pyramids"}
    print(out, {names.get(t, t): len(v) for t, v in zip(types, tags)})
    gmsh.finalize()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--level", type=int, default=1, help="mesh level 0, 1 or 2 (default 1)")
    ap.add_argument("--out", default=None, help="mesh file (default heat_pipe_L<level>.msh beside this script)")
    a = ap.parse_args()
    build(a.level, a.out or os.path.join(HERE, f"heat_pipe_L{a.level}.msh"))
