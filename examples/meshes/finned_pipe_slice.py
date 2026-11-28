"""A slice of a finned pipe in crossflow: a copper pipe in a branched
aluminium fin (a 2.5D profile), extruded by one slice length along the
pipe, inside a box of air. Every outer face is one side of a periodic pair,
so the slice is one module of a long pipe in a bank of equal fins.

    pip install gmsh
    python3 examples/meshes/finned_pipe_slice.py                 # default
    python3 examples/meshes/finned_pipe_slice.py --size 2e-3 --layers 2

Writes `finned_pipe_slice.msh` next to this script. Geometry (lengths in
m, a parametric profile made for this example):

- pipe 10 x 0.4 mm (outer radius 5 mm), about the z axis;
- fin: a hub ring around the pipe (outer radius 6.5 mm), a base plate
  53 mm wide and 1.8 mm thick under the hub, a stem 1.5 mm thick up to
  y = 16 mm and two branches 1.2 mm thick that leave the stem top at
  50 degrees from the vertical, so the section is 53 mm wide and 29 mm high
  with about 179 mm² of aluminium;
- air box 0.16 m (crossflow, x) by 0.09 m (y), the pipe centre at x = 0;
- slice length 10 mm (z) in `--layers` prism layers.

Zones: `water`, `pipe`, `fin`, `air`. Boundaries, all periodic sides:
`water_z0`/`water_z1`, `pipe_z0`/`pipe_z1`, `fin_z0`/`fin_z1`,
`air_z0`/`air_z1` (along the pipe), `air_x0`/`air_x1` (the crossflow) and
`air_y0`/`air_y1` (across the stream). The box edges carry the same nodes
on opposite sides (gmsh periodic curves), so the faces are translated
copies.
"""
import argparse
import math
import os

import gmsh

R_IN, R_OUT, R_HUB = 4.6e-3, 5.0e-3, 6.5e-3
PLATE_W, PLATE_T = 53e-3, 1.8e-3
STEM_T, STEM_TOP = 1.5e-3, 16e-3
BRANCH_T, BRANCH_ANGLE = 1.2e-3, 50.0
TOP = 20.7e-3                     # y of the branch tips (the section is 29 mm high)
BOX = (-0.06, -0.04, 0.10, 0.05)  # x0, y0, x1, y1
DEPTH = 10e-3


def bar(occ, x0, y0, x1, y1, t):
    """A rectangle of thickness t along the segment (x0, y0)-(x1, y1)."""
    dx, dy = x1 - x0, y1 - y0
    l = math.hypot(dx, dy)
    nx, ny = -dy / l * t / 2, dx / l * t / 2
    pts = [occ.addPoint(x0 + nx, y0 + ny, 0), occ.addPoint(x1 + nx, y1 + ny, 0),
           occ.addPoint(x1 - nx, y1 - ny, 0), occ.addPoint(x0 - nx, y0 - ny, 0)]
    lines = [occ.addLine(pts[i], pts[(i + 1) % 4]) for i in range(4)]
    return occ.addPlaneSurface([occ.addCurveLoop(lines)])


def build(size, near, layers, path):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("finned_pipe_slice")
    occ = gmsh.model.occ
    x0, y0, x1, y1 = BOX
    box = occ.addRectangle(x0, y0, 0, x1 - x0, y1 - y0)
    water = occ.addDisk(0, 0, 0, R_IN, R_IN)
    pipe = occ.addDisk(0, 0, 0, R_OUT, R_OUT)
    hub = occ.addDisk(0, 0, 0, R_HUB, R_HUB)
    y_plate = -R_HUB + 0.3e-3          # the plate overlaps the hub
    plate = occ.addRectangle(-PLATE_W / 2, y_plate - PLATE_T, 0, PLATE_W, PLATE_T)
    stem = bar(occ, 0, R_HUB - 0.3e-3, 0, STEM_TOP, STEM_T)
    a = math.radians(BRANCH_ANGLE)
    lb = (TOP - STEM_TOP) / math.cos(a)
    br = [bar(occ, 0, STEM_TOP - 0.4e-3, s * lb * math.sin(a), STEM_TOP - 0.4e-3 + lb * math.cos(a), BRANCH_T)
          for s in (-1, 1)]
    fin, _ = occ.fuse([(2, hub)], [(2, plate), (2, stem)] + [(2, b) for b in br])
    occ.synchronize()
    out, _ = occ.fragment([(2, box)], fin + [(2, pipe), (2, water)])
    occ.synchronize()
    # classify the surfaces by a point inside
    zones = {"water": [], "pipe": [], "fin": [], "air": []}
    fin_area = 0.0
    for dim, tag in gmsh.model.getEntities(2):
        bb = gmsh.model.getBoundingBox(dim, tag)
        w, h = bb[3] - bb[0], bb[4] - bb[1]
        if w > 0.9 * (x1 - x0):
            zones["air"].append(tag)
        elif w < 2.01 * R_IN and h < 2.01 * R_IN:
            zones["water"].append(tag)
        elif w < 2.01 * R_OUT and h < 2.01 * R_OUT:
            zones["pipe"].append(tag)
        else:
            zones["fin"].append(tag)
            fin_area += occ.getMass(dim, tag)
    assert all(zones.values()), zones
    print(f"fin cross-section {fin_area * 1e6:.1f} mm²")
    # periodic box edges
    eps = 1e-6
    def edge(xa, ya, xb, yb):
        e = gmsh.model.getEntitiesInBoundingBox(xa - eps, ya - eps, -eps, xb + eps, yb + eps, eps, 1)
        return [t for _, t in e]
    left, right = edge(x0, y0, x0, y1), edge(x1, y0, x1, y1)
    bottom, top = edge(x0, y0, x1, y0), edge(x0, y1, x1, y1)
    tx = [1, 0, 0, x1 - x0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    ty = [1, 0, 0, 0, 0, 1, 0, y1 - y0, 0, 0, 1, 0, 0, 0, 0, 1]
    gmsh.model.mesh.setPeriodic(1, right, left, tx)
    gmsh.model.mesh.setPeriodic(1, top, bottom, ty)
    # sizes: `near` at the solids, growing to `size`
    solid_curves = []
    for t in zones["fin"] + zones["pipe"]:
        solid_curves += [abs(c) for _, c in gmsh.model.getBoundary([(2, t)], oriented=False)]
    f = gmsh.model.mesh.field
    d = f.add("Distance")
    f.setNumbers(d, "CurvesList", sorted(set(solid_curves)))
    f.setNumber(d, "Sampling", 200)
    th = f.add("Threshold")
    f.setNumber(th, "InField", d)
    f.setNumber(th, "SizeMin", near)
    f.setNumber(th, "SizeMax", size)
    f.setNumber(th, "DistMin", 1.5e-3)
    f.setNumber(th, "DistMax", 0.03)
    f.setAsBackgroundMesh(th)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    # extrude the whole section at once (shared side faces between the
    # zones) into prisms, then sort the volumes as the surfaces
    order = [(t, n) for n, ts in zones.items() for t in ts]
    out = occ.extrude([(2, t) for t, _ in order], 0, 0, DEPTH, numElements=[layers],
                      recombine=True)
    occ.synchronize()
    vols = {n: [] for n in zones}
    made = [tg for dm, tg in out if dm == 3]
    assert len(made) == len(order)
    for (_, n), v in zip(order, made):
        vols[n].append(v)
    # the boundary surfaces of the extruded volumes
    groups = {k: [] for k in ["water_z0", "water_z1", "pipe_z0", "pipe_z1", "fin_z0", "fin_z1",
                              "air_z0", "air_z1", "air_x0", "air_x1", "air_y0", "air_y1"]}
    for name, vs in vols.items():
        for v in vs:
            for _, s in gmsh.model.getBoundary([(3, v)], oriented=False):
                s = abs(s)
                b = gmsh.model.getBoundingBox(2, s)
                if b[5] < eps:
                    groups[f"{name}_z0"].append(s)
                elif b[2] > DEPTH - eps:
                    groups[f"{name}_z1"].append(s)
                elif name == "air" and b[3] < x0 + eps:
                    groups["air_x0"].append(s)
                elif name == "air" and b[0] > x1 - eps:
                    groups["air_x1"].append(s)
                elif name == "air" and b[4] < y0 + eps:
                    groups["air_y0"].append(s)
                elif name == "air" and b[1] > y1 - eps:
                    groups["air_y1"].append(s)
    for name, tags in groups.items():
        assert tags, name
        gmsh.model.addPhysicalGroup(2, sorted(set(tags)), name=name)
    for name, vs in vols.items():
        gmsh.model.addPhysicalGroup(3, vs, name=name)
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.write(path)
    n = len(gmsh.model.mesh.getElementsByType(6)[0])
    print(f"{path}: {n} prisms")
    gmsh.finalize()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--size", type=float, default=4e-3, help="cell size far from the fin (m)")
    p.add_argument("--near", type=float, default=0.45e-3, help="cell size at the fin and pipe (m)")
    p.add_argument("--layers", type=int, default=3, help="prism layers along the slice")
    p.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                 "finned_pipe_slice.msh"))
    a = p.parse_args()
    build(a.size, a.near, a.layers, a.out)
