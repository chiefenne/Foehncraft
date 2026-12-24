"""Finned tubes in a heated gap (stage F0 of the topology plan): body-fitted
2.5D meshes of the air, the metal and the glass plate, one cell layer deep.

    pip install gmsh shapely
    python3 examples/meshes/finned_tube_gap.py --fins branched --out branched.msh
    python3 examples/meshes/finned_tube_gap.py --fins straight --units 4 --inlet 0.16 --outlet 0.48 --out row.msh

A gap of height 80 mm lies between an insulated wall (y = 0) and a glass plate
of 8 mm (y = 80 to 88 mm). Air crosses it along x, normal to a tube of 12 mm
outer diameter (1 mm copper wall) in the middle of the gap. The tube carries
an aluminium profile: a collar of 2 mm and fins that end 32 mm from the axis,
8 mm away from the plate and from the wall. The section is constant along the
tube (z). A unit is 160 mm long; the unit repeats along x.

    --fins bare        the tube with its collar, no fins
    --fins straight    N straight radial fins of one thickness
    --fins branched    N stems that fork once or more; the forks of a stem
                       spread evenly, so the tips of all stems are equally
                       spaced on the circle

`--area` is the cross-section of the fins without the collar (mm²), the same
for both families, so that they carry the same aluminium mass per metre of
tube; the thickness follows from it. At a fork a stem of thickness t splits
into two of t 2^(-1/m) with the exponent `--murray` m: m = 1 (default) keeps
the summed thickness and is the best split for conduction alone, m = 3 is
Murray's law of round pipes. The mesh is refined to `--wall` at the metal, the
plate and the wall, with quadrilateral layers.

Zones: `air`, `tube`, `profile`, `glass`.
Boundaries: `air_in`, `air_out`, `glass_in`, `glass_out` (the two ends),
`coolant` (inside of the tube; in a row `coolant_1`, `coolant_2`, ...
per unit), `glass_top`, `floor`, `front`, `back`.
The default sizes are those of the turbulent runs. Lengths in m. Needs Gmsh
and Shapely.
"""
import argparse
import json
import math
import os

import gmsh
import shapely
from shapely.geometry import LineString, Point
from shapely.ops import unary_union

GAP, GLASS, PITCH = 0.080, 0.008, 0.160
TUBE_IN, TUBE_OUT, COLLAR, TIP = 0.005, 0.006, 0.008, 0.032
BAND = 0.004            # structured layers at the plate and the wall
DEPTH = 0.010           # one cell layer along the tube
STEMS = {"straight": 11, "branched": 7}


def segments(fins, stems, levels, murray):
    """Centre lines of the fins, [(r0, a0, r1, a1, relative thickness)]."""
    if fins == "bare":
        return []
    if fins == "straight":
        levels = 0
    out = []
    # radii of the forks: equal radial length per level, stem included
    radii = [COLLAR + (TIP - COLLAR) * i / (levels + 1) for i in range(levels + 2)]

    def grow(level, angle, start, thick):
        out.append((radii[level], start, radii[level + 1], angle, thick))
        if level < levels:
            spread = math.pi / stems / 2 ** (level + 1)
            for side in (-1, 1):
                grow(level + 1, angle + side * spread, angle, thick * 2 ** (-1 / murray))

    for i in range(stems):
        # one stem points up; an odd number of stems has no four-fold symmetry
        angle = math.pi / 2 + 2 * math.pi * i / stems
        grow(0, angle, angle, 1.0)
    return out


def polar(r, a):
    return r * math.cos(a), r * math.sin(a)


def thickness(segs, area):
    """Stem thickness (m) that gives the fins the cross-section `area` (m²)."""
    total = sum(math.dist(polar(r0, a0), polar(r1, a1)) * t for r0, a0, r1, a1, t in segs)
    return area / total


def geometric(first, length, count):
    """Ratio q of `count` layers with the first height `first` over `length`."""
    lo, hi = 1.0, 3.0
    for _ in range(200):
        q = 0.5 * (lo + hi)
        s = first * count if q == 1 else first * (q ** count - 1) / (q - 1)
        lo, hi = (q, hi) if s < length else (lo, q)
    return 0.5 * (lo + hi)


def outline(segs, t0, radius, edge):
    """The outline of a profile about the origin, a closed list of points: the
    union of collar and fins, its inner corners (fin roots and forks) rounded
    as an extrusion die does, resampled to cells of about `edge`, finer where
    it is curved."""
    parts = [Point(0, 0).buffer(COLLAR, 90)]
    for r0, a0, r1, a1, t in segs:
        line = LineString([polar(r0 - (0.001 if r0 == COLLAR else 0), a0), polar(r1, a1)])
        parts.append(line.buffer(t * t0 / 2, 24))
    shape = unary_union(parts).buffer(radius, 24).buffer(-radius, 24)
    ring = shapely.geometry.polygon.orient(shape).exterior.simplify(1e-6)
    # march along the ring: a new point after `edge` or after a turn of 30 degrees
    fine = [ring.interpolate(i * 2e-5) for i in range(int(ring.length / 2e-5))]
    pts, last, turned = [], -1e9, 0.0
    for i, p in enumerate(fine):
        a, b = fine[i - 1], fine[(i + 1) % len(fine)]
        d0, d1 = (p.x - a.x, p.y - a.y), (b.x - p.x, b.y - p.y)
        turned += abs(math.atan2(d0[0] * d1[1] - d0[1] * d1[0], d0[0] * d1[0] + d0[1] * d1[1]))
        if (i - last) * 2e-5 >= edge or turned > math.radians(30):
            pts.append((p.x, p.y))
            last, turned = i, 0.0
    if math.dist(pts[0], pts[-1]) < 0.5 * edge:
        pts.pop()
    return pts, shape


def build(a):
    geo, mesh = gmsh.model.geo, gmsh.model.mesh
    length = a.inlet + a.units * PITCH + a.outlet
    segs = segments(a.fins, a.stems, a.levels, a.murray)
    t0 = thickness(segs, a.area * 1e-6) if segs else 0.0

    def line_rows():
        """The horizontal lines of the bands, their points and the end curves."""
        ys = [0.0, BAND, GAP - BAND, GAP, GAP + GLASS]
        pts = [[geo.addPoint(x, y, 0) for x in (0.0, length)] for y in ys]
        rows = [geo.addLine(*p) for p in pts]
        ends = [[geo.addLine(pts[i][k], pts[i + 1][k]) for i in range(4)] for k in (0, 1)]
        return rows, ends

    rows, ends = line_rows()
    loops = [geo.addCurveLoop([rows[i], ends[1][i], -rows[i + 1], -ends[0][i]]) for i in range(4)]
    tube_faces, profile_faces, wall, holes, inner = [], [], [], [], {}
    profile_area = 0.0

    def circle(cx, cy, r, count):
        c = geo.addPoint(cx, cy, 0)
        p = [geo.addPoint(cx + r * math.cos(k * math.pi / 2), cy + r * math.sin(k * math.pi / 2), 0) for k in range(4)]
        arcs = [geo.addCircleArc(p[k], c, p[(k + 1) % 4]) for k in range(4)]
        for arc in arcs:
            mesh_later.append((arc, count))
        return arcs, geo.addCurveLoop(arcs)

    mesh_later = []
    around = max(8, round(math.pi / 2 * TUBE_OUT / a.edge))
    for u in range(a.units):
        for k in range(a.tubes):
            cx, cy = a.inlet + (u + (k + 0.5) / a.tubes) * PITCH, GAP / 2
            bore, bore_loop = circle(cx, cy, TUBE_IN, around)
            skin, skin_loop = circle(cx, cy, TUBE_OUT, around)
            inner |= dict.fromkeys(bore, "coolant" if a.units == 1 else f"coolant_{u + 1}")
            tube_faces.append(geo.addPlaneSurface([skin_loop, bore_loop]))
            xy, shape = outline(segs, t0, a.fillet, a.edge)
            profile_area = shape.area - math.pi * TUBE_OUT ** 2
            pts = [geo.addPoint(cx + x, cy + y, 0) for x, y in xy]
            rim = [geo.addLine(p, q) for p, q in zip(pts, pts[1:] + pts[:1])]
            mesh_later += [(c, 1) for c in rim]
            wall += rim
            loop = geo.addCurveLoop(rim)
            holes.append(loop)
            profile_faces.append(geo.addPlaneSurface([loop, skin_loop]))
    air_faces = [geo.addPlaneSurface([loops[0]]), geo.addPlaneSurface([loops[1], *holes]),
                 geo.addPlaneSurface([loops[2]])]
    glass_faces = [geo.addPlaneSurface([loops[3]])]
    # structured bands at the plate and the wall, the same points at both ends
    q = geometric(a.wall, BAND, a.layers)
    for c in rows:
        geo.mesh.setTransfiniteCurve(c, round(length / a.size) + 1)
    for end in ends:
        geo.mesh.setTransfiniteCurve(end[0], a.layers + 1, "Progression", q)
        geo.mesh.setTransfiniteCurve(end[1], round((GAP - 2 * BAND) / a.size) + 1)
        geo.mesh.setTransfiniteCurve(end[2], a.layers + 1, "Progression", 1 / q)
        geo.mesh.setTransfiniteCurve(end[3], a.glass_cells + 1)
    for c, n in mesh_later:
        geo.mesh.setTransfiniteCurve(c, n + 1)
    for f in (air_faces[0], air_faces[2], glass_faces[0]):
        geo.mesh.setTransfiniteSurface(f)
        geo.mesh.setRecombine(2, f)

    # one layer of cells along the tube
    zones = {"air": air_faces, "tube": tube_faces, "profile": profile_faces, "glass": glass_faces}
    named = {rows[0]: "floor", rows[4]: "glass_top", **inner}
    for side, end in zip(("in", "out"), ends):
        named |= {**dict.fromkeys(end[:3], f"air_{side}"), end[3]: f"glass_{side}"}
    volumes, groups = {}, {"front": [f for fs in zones.values() for f in fs], "back": []}
    geo.synchronize()
    for zone, faces in zones.items():
        for f in faces:
            rim = [abs(c) for _, c in gmsh.model.getBoundary([(2, f)], combined=False)]
            got = geo.extrude([(2, f)], 0, 0, DEPTH, numElements=[1], recombine=True)
            volumes.setdefault(zone, []).append(got[1][1])
            groups["back"].append(got[0][1])
            foot = {}
            geo.synchronize()
            for _, s in got[2:]:
                foot[s] = {abs(c) for _, c in gmsh.model.getBoundary([(2, s)], combined=False)}
            for c in rim:
                if c in named:
                    s = next(s for s, cs in foot.items() if c in cs)
                    groups.setdefault(named[c], []).append(s)
    geo.synchronize()
    for name, vs in volumes.items():
        gmsh.model.addPhysicalGroup(3, vs, name=name)
    for name, fs in groups.items():
        gmsh.model.addPhysicalGroup(2, fs, name=name)

    # the middle: fine at the metal, `size` away from it
    field = mesh.field
    dist = field.add("Distance")
    field.setNumbers(dist, "CurvesList", wall)
    field.setNumber(dist, "Sampling", 20)
    grow = field.add("MathEval")
    field.setString(grow, "F", f"min({a.size}, {a.edge} + {a.growth} * F{dist})")
    solid = field.add("Constant")
    field.setNumber(solid, "VIn", a.edge * 1.5)
    field.setNumber(solid, "VOut", a.size)
    field.setNumbers(solid, "SurfacesList", tube_faces + profile_faces)
    least = field.add("Min")
    field.setNumbers(least, "FieldsList", [grow, solid])
    field.setAsBackgroundMesh(least)
    layer = field.add("BoundaryLayer")
    field.setNumbers(layer, "CurvesList", wall)
    field.setNumbers(layer, "ExcludedSurfacesList", tube_faces + profile_faces)
    field.setNumber(layer, "Size", a.wall)
    field.setNumber(layer, "Ratio", a.ratio)
    field.setNumber(layer, "Thickness", a.band)
    field.setNumber(layer, "Quads", 1)
    field.setAsBoundaryLayer(layer)
    for key in ("MeshSizeExtendFromBoundary", "MeshSizeFromPoints", "MeshSizeFromCurvature"):
        gmsh.option.setNumber(f"Mesh.{key}", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Smoothing", 1)  # more would bend the bands
    mesh.generate(3)
    cells = {name: sum(len(e) for v in vs for e in mesh.getElements(3, v)[1]) for name, vs in volumes.items()}
    wetted = shape.exterior.length
    return {
        "fins": a.fins, "units": a.units, "tubes_per_unit": a.tubes, "length_m": length,
        "stem_thickness_mm": round(t0 * 1e3, 4),
        "tip_thickness_mm": round(t0 * 1e3 * min((s[4] for s in segs), default=0.0), 4),
        "profile_area_mm2": round(profile_area * 1e6, 3),
        "aluminium_kg_per_m": round(profile_area * 2700.0, 4),
        "wetted_mm": round(wetted * 1e3, 2),
        "cells": cells, "cells_total": sum(cells.values()),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fins", choices=["bare", "straight", "branched"], default="branched")
    ap.add_argument("--stems", type=int, help="fins or stems of a tube (11 straight, 7 branched)")
    ap.add_argument("--levels", type=int, default=1, help="forks from the collar to a tip")
    ap.add_argument("--murray", type=float, default=1.0, help="exponent of the thickness at a fork")
    ap.add_argument("--area", type=float, default=320.0, help="cross-section of the fins (mm²)")
    ap.add_argument("--tubes", type=int, default=1, help="tubes side by side in a unit")
    ap.add_argument("--units", type=int, default=1, help="units in a row")
    ap.add_argument("--inlet", type=float, default=0.0, help="free length before the row (m)")
    ap.add_argument("--outlet", type=float, default=0.0, help="free length behind the row (m)")
    ap.add_argument("--size", type=float, default=2.5e-3, help="cell size in the free gap (m)")
    ap.add_argument("--edge", type=float, default=6.0e-4, help="cell size along the metal (m)")
    ap.add_argument("--growth", type=float, default=0.15, help="growth of the cell size with the distance")
    ap.add_argument("--wall", type=float, default=1.0e-4, help="first cell height at every wall (m)")
    ap.add_argument("--layers", type=int, default=16, help="layers in the 4 mm at the plate and the wall")
    ap.add_argument("--ratio", type=float, default=1.25, help="growth of the layers at the metal")
    ap.add_argument("--band", type=float, default=9.0e-4, help="height of the layers at the metal (m)")
    ap.add_argument("--fillet", type=float, default=1.0e-3, help="radius of the inner corners (m)")
    ap.add_argument("--glass-cells", type=int, default=5)
    ap.add_argument("--out", default="finned_tube_gap.msh")
    a = ap.parse_args(argv)
    a.stems = a.stems or STEMS.get(a.fins, 0)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("finned-tube-gap")
    info = build(a)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    gmsh.write(a.out)
    gmsh.finalize()
    print(json.dumps({"mesh": a.out, **info}))
    return info


if __name__ == "__main__":
    main()
