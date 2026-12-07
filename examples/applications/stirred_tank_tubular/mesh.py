"""The 12 L PIV stirred tank of Lugo-Hinojosa, Martinez-Delgadillo, Yanez-Varela
and Alonzo Garcia, Chem. Eng. Process. Process Intensif. 216 (2025) 110466,
doi:10.1016/j.cep.2025.110466 (CC BY 4.0): a flat-bottom cylinder T = H =
0.25 m, a four-blade 45 degree pitched-blade turbine D = 83.3 mm (blade width
14.3 mm) at a bottom clearance of T/3, and either four flat baffles of width
T/10 or 4, 8 or 12 tubular baffles (each a row of four tubes of 6.3 mm
diameter, 5 mm apart, the outer one 5 mm from the wall). The geometry is
theirs, so the four-fold arrangement is shown with the reference.

    pip install gmsh
    python3 examples/applications/stirred_tank_tubular/mesh.py --baffles flat --level 1
    python3 examples/applications/stirred_tank_tubular/mesh.py --baffles tubes4 --level 1
    python3 examples/applications/stirred_tank_tubular/mesh.py --baffles tubes8 --level 0   # smoke

Writes `tank_<baffles>_L<level>.msh` next to this script. Levels divide every
cell size by 1.3 (about 2.2 times the cells, GCI ratio D67).

Not given in the paper and therefore named parameters below (marked
ASSUMED), to be replaced when the authors' data arrive: blade thickness, hub
and shaft diameters, flat-baffle thickness and wall gap, the azimuth of the
tube rows, how far the baffles reach down, and the blade phase. The default
phase puts one blade in the plane of a baffle, as in the phase-locked PIV.

Boundaries: `impeller` (hub and blades), `shaft`, `vessel` (wall and bottom),
`baffles`, `surface` (the liquid level, a flat symmetry plane). Cell zones:
`rotor` (a cylinder around the impeller and a column around the shaft up to
the surface, for `[[mrf]]`), `stator`. Lengths in m, z up from the bottom.
"""
import argparse
import math
import os

import gmsh

# --- from the paper
T = 0.25                    # tank diameter
H = 0.25                    # liquid height
R = 0.5 * T
D = 0.0833                  # impeller diameter
W_BLADE = 0.0143            # blade width (along the blade's chord, 45 degrees)
C = T / 3.0                 # clearance: bottom to the impeller mid-plane
N_BLADES = 4
W_FLAT = T / 10.0           # flat baffle width
D_TUBE, GAP_TUBE, GAP_WALL_TUBE, N_TUBES = 0.0063, 0.005, 0.005, 4

# --- ASSUMED (not in the paper)
T_BLADE = 0.0015            # blade thickness
R_HUB, L_HUB = 0.010, 0.020 # hub radius and height (centred on the blades)
R_SHAFT = 0.005             # shaft radius
T_FLAT = 0.003              # flat baffle thickness
GAP_WALL_FLAT = 0.0         # flat baffles on the wall
Z_BAFFLE = 0.0              # baffles and tubes reach down to the bottom
BAFFLE_ANGLE0 = 0.0         # azimuth of the first baffle (deg); x axis
BLADE_PHASE = 0.0           # azimuth of the first blade (deg); 0 = in a baffle plane

# --- rotor zone
R_ZONE = 0.060
Z0_ZONE, Z1_ZONE = C - 0.022, C + 0.022
R_COLUMN = 0.012
COLUMN = False             # --column: rotor zone up the shaft to the surface (old layout)

LEVEL_SIZES = {  # bulk, rotor zone, blades, baffles, shaft and hub
    0: (0.022, 0.009, 0.0045, 0.0055, 0.0065),
}


def sizes(level):
    if level in LEVEL_SIZES:
        return LEVEL_SIZES[level]
    base = (0.0120, 0.0050, 0.0025, 0.0030, 0.0035)   # level 1: about 1 M cells, the paper's coarse mesh M1
    f = 1.3 ** (level - 1)
    return tuple(s / f for s in base)


def blade(angle):
    """A flat 45 degree plate along +x, chord W_BLADE, turned about z by
    `angle`: for a positive rotation about +z the leading edge is up, so it
    pumps down."""
    occ = gmsh.model.occ
    b = occ.addBox(0.0, -0.5 * W_BLADE, -0.5 * T_BLADE, 0.5 * D, W_BLADE, T_BLADE)
    occ.rotate([(3, b)], 0, 0, 0, 1, 0, 0, math.radians(45.0))
    occ.translate([(3, b)], 0, 0, C)
    occ.rotate([(3, b)], 0, 0, 0, 0, 0, 1, angle)
    return [(3, b)]


def baffle_angles(n):
    return [math.radians(BAFFLE_ANGLE0) + 2.0 * math.pi * k / n for k in range(n)]


def baffles(kind):
    """Flat plates or rows of tubes, as OCC volumes."""
    occ = gmsh.model.occ
    out = []
    if kind == "flat":
        for a in baffle_angles(4):
            b = occ.addBox(R - GAP_WALL_FLAT - W_FLAT, -0.5 * T_FLAT, Z_BAFFLE,
                           W_FLAT + GAP_WALL_FLAT + 0.002, T_FLAT, H - Z_BAFFLE + 0.01)
            occ.rotate([(3, b)], 0, 0, 0, 0, 0, 1, a)
            out.append((3, b))
        return out
    n = int(kind.removeprefix("tubes"))
    for a in baffle_angles(n):
        for i in range(N_TUBES):
            r = R - GAP_WALL_TUBE - 0.5 * D_TUBE - i * (D_TUBE + GAP_TUBE)
            t = occ.addCylinder(r * math.cos(a), r * math.sin(a), Z_BAFFLE,
                                0, 0, H - Z_BAFFLE + 0.01, 0.5 * D_TUBE)
            out.append((3, t))
    return out


def baffle_inner_radius(kind):
    if kind == "flat":
        return R - GAP_WALL_FLAT - W_FLAT
    return R - GAP_WALL_TUBE - N_TUBES * D_TUBE - (N_TUBES - 1) * GAP_TUBE


def geometry(kind):
    occ = gmsh.model.occ
    tank = [(3, occ.addCylinder(0, 0, 0, 0, 0, H, R))]
    hub = occ.addCylinder(0, 0, C - 0.5 * L_HUB, 0, 0, L_HUB, R_HUB)
    shaft = occ.addCylinder(0, 0, C, 0, 0, H - C + 0.02, R_SHAFT)
    blades = []
    for k in range(N_BLADES):
        blades += blade(math.radians(BLADE_PHASE) + 2.0 * math.pi * k / N_BLADES)
    impeller, _ = occ.fuse([(3, hub)], blades + [(3, shaft)])
    fluid, _ = occ.cut(tank, impeller + baffles(kind))

    # rotor zone in four 90 degree sectors, cut midway between the blades, so
    # that each lateral interface face has four sides (structured, see interface())
    # COLUMN (old): the zone went up the shaft to the liquid surface, so the
    # interface met the symmetry plane at a ring next to the shaft; the run
    # blew up there (400 m/s after 10 iterations, 2026-12-07). Default now:
    # the zone ends above the impeller and the shaft crosses its top face, as
    # in examples/applications/stirred_tank (the shaft above is a wall moving
    # with Omega x r in the fixed frame).
    if COLUMN:
        corners = [(0, Z0_ZONE), (R_ZONE, Z0_ZONE), (R_ZONE, Z1_ZONE), (R_COLUMN, Z1_ZONE),
                   (R_COLUMN, H), (0, H)]
    else:
        corners = [(0, Z0_ZONE), (R_ZONE, Z0_ZONE), (R_ZONE, Z1_ZONE), (0, Z1_ZONE)]
    p = [occ.addPoint(r, 0, z) for r, z in corners]
    loop = occ.addCurveLoop([occ.addLine(p[i], p[(i + 1) % len(p)]) for i in range(len(p))])
    face = occ.addPlaneSurface([loop])
    occ.rotate([(2, face)], 0, 0, 0, 0, 0, 1, math.radians(BLADE_PHASE) + math.pi / N_BLADES)
    sectors = []
    for k in range(N_BLADES):
        f = occ.copy([(2, face)])
        occ.rotate(f, 0, 0, 0, 0, 0, 1, 2.0 * math.pi * k / N_BLADES)
        sectors += [e for e in occ.revolve(f, 0, 0, 0, 0, 0, 1, 2.0 * math.pi / N_BLADES)
                    if e[0] == 3]
    occ.remove([(2, face)], recursive=True)
    out, children = occ.fragment(fluid, sectors)
    occ.synchronize()
    fluid_children = set(t for _, t in children[0])
    zone_children = set(t for c in children[1:] for _, t in c)
    rotor = sorted(fluid_children & zone_children)
    stator = sorted(fluid_children - zone_children)
    junk = sorted(zone_children - fluid_children)
    if junk:
        occ.remove([(3, t) for t in junk], recursive=True)
        occ.synchronize()
    return rotor, stator


def classify(rotor, stator, kind):
    owners, count = {}, {}
    for name, vs in (("rotor", rotor), ("stator", stator)):
        for v in vs:
            for _, s in gmsh.model.getBoundary([(3, v)], oriented=False):
                owners.setdefault(s, set()).add(name)
                count[s] = count.get(s, 0) + 1
    groups = {n: [] for n in ("impeller", "shaft", "vessel", "baffles", "surface")}
    r_in = baffle_inner_radius(kind)
    for s, own in owners.items():
        if count[s] == 2:
            continue
        x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(2, s)
        span = max(x1 - x0, y1 - y0)
        rmax = max(math.hypot(x, y) for x in (x0, x1) for y in (y0, y1))
        if z0 > H - 1e-6:
            groups["surface"].append(s)
        elif rmax < 1.01 * R_SHAFT * math.sqrt(2) and z0 > C + 0.5 * L_HUB - 1e-6:
            groups["shaft"].append(s)
        elif own == {"rotor"}:
            groups["impeller"].append(s)
        elif span > 0.9 * T:
            groups["vessel"].append(s)
        elif rmax > r_in - 0.002:
            groups["baffles"].append(s)
        else:
            raise SystemExit(f"surface {s} not classified: bbox {x0, y0, z0, x1, y1, z1}")
    for name, tags in groups.items():
        if not tags:
            raise SystemExit(f"no surfaces for {name}")
        gmsh.model.addPhysicalGroup(2, sorted(tags), name=name)
    gmsh.model.addPhysicalGroup(3, rotor, name="rotor")
    gmsh.model.addPhysicalGroup(3, stator, name="stator")
    return groups


def interface(rotor, stator, level):
    """Vertical rectangles on the lateral interface, so that the frame flux
    through it vanishes (MRF003), see examples/applications/stirred_tank."""
    h_zone, h_col = sizes(level)[1], sizes(level)[4]
    rot = set(s for v in rotor for _, s in gmsh.model.getBoundary([(3, v)], oriented=False))
    sta = set(s for v in stator for _, s in gmsh.model.getBoundary([(3, v)], oriented=False))
    lateral = []
    for s in sorted(rot & sta):
        bb = gmsh.model.getBoundingBox(2, s)
        z0, z1 = bb[2], bb[5]
        if z1 - z0 < 1e-6:
            continue
        column = z0 > Z1_ZONE - 1e-6
        radius, h = (R_COLUMN, h_col) if column else (R_ZONE, h_zone)
        n_theta = max(3, math.ceil(2.0 * math.pi * radius / N_BLADES / h))
        n_z = max(2, math.ceil((z1 - z0) / h))
        for _, c in gmsh.model.getBoundary([(2, s)], oriented=False):
            cb = gmsh.model.getBoundingBox(1, c)
            vertical = cb[5] - cb[2] > 1e-6
            gmsh.model.mesh.setTransfiniteCurve(c, (n_z if vertical else n_theta) + 1)
        gmsh.model.mesh.setTransfiniteSurface(s, "Alternate")
        lateral.append(s)
    if len(lateral) != (2 if COLUMN else 1) * N_BLADES:
        raise SystemExit(f"expected {(2 if COLUMN else 1) * N_BLADES} lateral interface faces, found {lateral}")


def size_fields(groups, level):
    h_bulk, h_zone, h_blade, h_baffle, h_shaft = sizes(level)
    f = gmsh.model.mesh.field
    fields = []

    def near(surfs, h, dist_min, dist_max):
        d = f.add("Distance")
        f.setNumbers(d, "SurfacesList", surfs)
        f.setNumber(d, "Sampling", 40)
        t = f.add("Threshold")
        f.setNumber(t, "InField", d)
        f.setNumber(t, "SizeMin", h)
        f.setNumber(t, "SizeMax", h_bulk)
        f.setNumber(t, "DistMin", dist_min)
        f.setNumber(t, "DistMax", dist_max)
        fields.append(t)

    near(groups["impeller"], h_blade, 0.002, 0.025)
    near(groups["baffles"], h_baffle, 0.002, 0.03)
    near(groups["shaft"], h_shaft, 0.002, 0.02)
    near(groups["vessel"], 1.5 * h_baffle, 0.002, 0.03)
    c = f.add("Cylinder")
    f.setNumber(c, "Radius", R_ZONE + 0.01)
    f.setNumber(c, "XCenter", 0.0)
    f.setNumber(c, "YCenter", 0.0)
    f.setNumber(c, "ZCenter", C - 0.02)        # the discharge below the impeller too
    f.setNumber(c, "XAxis", 0.0)
    f.setNumber(c, "YAxis", 0.0)
    f.setNumber(c, "ZAxis", 0.5 * (Z1_ZONE - Z0_ZONE) + 0.03)
    f.setNumber(c, "VIn", h_zone)
    f.setNumber(c, "VOut", h_bulk)
    fields.append(c)
    m = f.add("Min")
    f.setNumbers(m, "FieldsList", fields)
    f.setAsBackgroundMesh(m)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 10)
    gmsh.option.setNumber("Mesh.MeshSizeMax", h_bulk)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.5 * h_blade)


def build(kind, level, path, threads):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setNumber("General.Verbosity", 2)
    gmsh.option.setNumber("General.NumThreads", threads)
    gmsh.model.add(f"tank_{kind}")
    rotor, stator = geometry(kind)
    groups = classify(rotor, stator, kind)
    size_fields(groups, level)
    interface(rotor, stator, level)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.option.setNumber("Mesh.OptimizeNetgen", 1)
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(path)
    n = 0
    for v in rotor + stator:
        _, tags, _ = gmsh.model.mesh.getElements(3, v)
        n += sum(len(t) for t in tags)
    gmsh.finalize()
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--baffles", default="flat", choices=["flat", "tubes4", "tubes8", "tubes12"])
    ap.add_argument("--level", type=int, default=1, help="0 smoke, 1 coarse, 2 medium, 3 fine")
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--column", action="store_true", help="old layout: rotor zone up the shaft to the liquid surface")
    a = ap.parse_args()
    global COLUMN
    COLUMN = a.column
    path = os.path.join(a.out, f"tank_{a.baffles}_L{a.level}.msh")
    n = build(a.baffles, a.level, path, a.threads)
    print(f"{path}: {n} cells")


if __name__ == "__main__":
    main()
