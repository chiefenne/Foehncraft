"""Two printed heat sinks in a flat air duct, as one conformal mesh each of
air, fins and base: an array of rectangular pins and a topology-optimised
layout, the pair measured by Park et al. (2025), engrXiv preprint 4142
(CC BY 4.0).

    pip install gmsh        (and shapely for --offset)
    python3 examples/meshes/printed_heat_sink.py pins                # level 1, about 0.3 M cells
    python3 examples/meshes/printed_heat_sink.py optimised
    python3 examples/meshes/printed_heat_sink.py optimised --level 2 # finer, for the mesh check
    python3 examples/meshes/printed_heat_sink.py optimised --offset 0.06 -o thick.msh  # every fin wall 0.06 mm out

Geometry (mm). The sinks are 20 x 20 mm with fins 7 mm tall on a base 2 mm
thick, in a duct 7 mm high and 20 mm wide, so the fins reach the lid. Each
sink is eight strips 2.5 mm wide, every strip the mirror image of its
neighbour; the mesh holds one strip between two symmetry planes (half a
strip for the pin row), with 10 mm of duct before and behind the sink. x
runs with the air (the sink from x = 0 to 20), y across the strip (0 to
2.5), z up (the floor of the duct and the top of the base at z = 0, the lid
at z = 7, the underside of the base at z = -2).

- `pins`: six pins in a row, each 2.3 mm long and 1 mm wide, 1.24 mm apart,
  in the middle of the strip (the dimensions of the source). The row is its
  own mirror image, so the mesh holds half of it, 1.25 mm wide, cut through
  the middle of the pins: that keeps the flow steady.
- `pins-full`: the whole strip of the pin row, 2.5 mm wide. On it the wake
  behind the last pin swings from side to side, and a steady run does not
  settle (the thermal resistance stays within 0.1 % of the half strip's).
- `optimised`: five fins whose outlines are traced from figure 4a of the
  source (`printed_heat_sink_layout.json`: the 0.5 level of the published
  design field, good to about 0.06 mm on each wall; `--offset` moves
  every wall by a distance, to see what that tolerance does to a result).

Mesh. The plan (x, y) is meshed with quadrilaterals, fine at the fin walls
and coarser away from them, and swept through the height in layers that are
thin at the floor and at the lid; the base below the sink takes the same
plan, so every face between air and metal is shared node for node.
Hexahedra, with a few prisms where a triangle was left. Written in metres
as Gmsh .msh 4.1.

Cell zones: `air`, `fins`, `base`. Boundaries: `inlet` (x = -10 mm),
`outlet` (x = 30 mm), `duct` (floor before and behind the sink, and the
lid), `fin_tips` (the fin ends at the lid), `base_bottom` (z = -2 mm, where
the heat enters), `base_ends` (the faces of the base at x = 0 and 20 mm),
`side_low` and `side_high` (y = 0 and the width of the mesh, air and metal). The faces between air and metal
carry no group: the solver finds them from the cell zones.
"""
import argparse
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
LENGTH, WIDTH, HEIGHT, BASE = 20.0, 2.5, 7.0, 2.0
EXTENSION = 10.0
# level: size at the fin walls, size away from them, size in the duct before
# and behind (mm); layers through the fin height and through the base
LEVELS = {
    0: (0.12, 0.30, 0.50, 12, 3),
    1: (0.06, 0.16, 0.30, 24, 4),
    2: (0.04, 0.11, 0.20, 36, 6),
}
PIN_LENGTH, PIN_WIDTH, PIN_GAP = 2.3, 1.0, 1.24
# the width of the mesh (mm): half a strip for the pin row, which is its own
# mirror image about the middle of the pins
WIDTH_OF = {"pins": 0.5 * WIDTH, "pins-full": WIDTH, "optimised": WIDTH}


def grown(polygon, distance):
    """A counter-clockwise outline with every wall moved outwards by
    `distance` (mm; inwards when negative), corners kept sharp up to twice
    the distance. Needs shapely (pip install shapely)."""
    from shapely.geometry import Polygon
    from shapely.geometry.polygon import orient

    moved = Polygon(polygon).buffer(distance, join_style="mitre", mitre_limit=2.0)
    if moved.geom_type != "Polygon" or moved.is_empty or moved.interiors:
        raise SystemExit(f"--offset {distance}: a fin does not stay one piece")
    return [tuple(p) for p in orient(moved.simplify(0.002)).exterior.coords[:-1]]


def outlines(which, offset=0.0):
    """The fin outlines of one strip, counter-clockwise, in mm; `offset`
    moves every wall of the traced fins outwards (mm)."""
    if which != "optimised":
        y0 = WIDTH_OF[which] - 0.5 * PIN_WIDTH if which == "pins" else 0.5 * (WIDTH - PIN_WIDTH)
        y1 = min(y0 + PIN_WIDTH, WIDTH_OF[which])
        out = []
        for i in range(6):
            x0 = i * (PIN_LENGTH + PIN_GAP)
            x1 = min(x0 + PIN_LENGTH, LENGTH)
            out.append([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
        return out
    with open(os.path.join(HERE, "printed_heat_sink_layout.json")) as f:
        fins = [[tuple(p) for p in fin] for fin in json.load(f)["fins"]]
    return [grown(fin, offset) for fin in fins] if offset else fins


def inside(point, polygon):
    """Even-odd test of a point against a polygon."""
    x, y = point
    hit = False
    for (x0, y0), (x1, y1) in zip(polygon, polygon[1:] + polygon[:1]):
        if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
            hit = not hit
    return hit


def layers(count, ratio=4.0):
    """Cumulative heights (0 to 1) of layers thin at both ends: the layer in
    the middle is `ratio` times as thick as the first and the last."""
    beta = math.log(ratio)
    weight = [math.exp(-beta * abs(2.0 * (i + 0.5) / count - 1.0)) for i in range(count)]
    total, heights, run = sum(weight), [], 0.0
    for w in weight:
        run += w / total
        heights.append(run)
    heights[-1] = 1.0
    return heights


def build(which, level, out, offset=0.0):
    import gmsh

    wall, far, duct, n_fin, n_base = LEVELS[level]
    fins = outlines(which, offset)
    width = WIDTH_OF[which]
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setNumber("General.Verbosity", 2)
    occ = gmsh.model.occ

    strip = [(2, occ.addRectangle(-EXTENSION, 0.0, 0.0, EXTENSION, width)),
             (2, occ.addRectangle(0.0, 0.0, 0.0, LENGTH, width)),
             (2, occ.addRectangle(LENGTH, 0.0, 0.0, EXTENSION, width))]
    tools = []
    for fin in fins:
        points = [occ.addPoint(x, y, 0.0) for x, y in fin]
        lines = [occ.addLine(a, b) for a, b in zip(points, points[1:] + points[:1])]
        tools.append((2, occ.addPlaneSurface([occ.addCurveLoop(lines)])))
    pieces, _ = occ.fragment(strip, tools)
    occ.synchronize()

    plan = {"up": [], "mid": [], "down": [], "fin": []}
    for dim, tag in pieces:
        x, y, _ = occ.getCenterOfMass(dim, tag)
        box = gmsh.model.getBoundingBox(dim, tag)
        if box[3] <= 1e-6:
            plan["up"].append(tag)
        elif box[0] >= LENGTH - 1e-6:
            plan["down"].append(tag)
        elif any(inside((x, y), fin) for fin in fins) and box[3] - box[0] < LENGTH - 1e-3:
            plan["fin"].append(tag)
        else:
            plan["mid"].append(tag)
    assert len(plan["fin"]) == len(fins) and len(plan["mid"]) == 1, plan

    # size: fine at the fin walls, coarser away, coarsest before and behind
    curves = set()
    for t in plan["fin"]:
        for _, c in gmsh.model.getBoundary([(2, t)], oriented=False):
            box = gmsh.model.getBoundingBox(1, c)
            if box[1] < width - 1e-6:     # a fin edge on the symmetry plane is no wall
                curves.add(c)
    field = gmsh.model.mesh.field
    distance = field.add("Distance")
    field.setNumbers(distance, "CurvesList", sorted(curves))
    field.setNumber(distance, "Sampling", 200)
    near = field.add("Threshold")
    field.setNumber(near, "InField", distance)
    field.setNumber(near, "SizeMin", wall)
    field.setNumber(near, "SizeMax", far)
    field.setNumber(near, "DistMin", 0.5 * wall)
    field.setNumber(near, "DistMax", 0.8)
    ends = field.add("MathEval")
    field.setString(ends, "F", f"{far} + ({duct} - {far}) * min(1, max(0, max(-x, x - {LENGTH}) / {EXTENSION}))")
    both = field.add("Min")
    field.setNumbers(both, "FieldsList", [near, ends])
    field.setAsBackgroundMesh(both)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 8)            # frontal-Delaunay for quadrilaterals
    gmsh.option.setNumber("Mesh.RecombineAll", 1)
    gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)
    gmsh.option.setNumber("Mesh.Smoothing", 10)
    gmsh.model.mesh.generate(2)

    # the plan: nodes and cells (quadrilaterals, a few triangles) with their kind
    tags, coords, _ = gmsh.model.mesh.getNodes()
    index = {int(t): i for i, t in enumerate(tags)}
    xy = [(coords[3 * i], coords[3 * i + 1]) for i in range(len(tags))]
    cells = []                            # (kind, node indices counter-clockwise)
    for kind, surfaces in plan.items():
        for surface in surfaces:
            for element_type, size in ((3, 4), (2, 3)):
                _, nodes = gmsh.model.mesh.getElementsByType(element_type, surface)
                for k in range(0, len(nodes), size):
                    ring = [index[int(n)] for n in nodes[k:k + size]]
                    area = sum(xy[a][0] * xy[b][1] - xy[b][0] * xy[a][1]
                               for a, b in zip(ring, ring[1:] + ring[:1]))
                    cells.append((kind, ring if area > 0.0 else ring[::-1]))
    gmsh.model.remove()
    write(out, xy, cells, layers(n_fin), n_base, width)
    gmsh.finalize()


def write(out, xy, cells, upper, n_base, width):
    """Sweeps the plan through the height and writes air, fins and base with
    their boundaries as discrete entities."""
    import gmsh

    z_up = [0.0] + [HEIGHT * h for h in upper]
    z_down = [-BASE * (n_base - k) / n_base for k in range(n_base)] + [0.0]
    nodes, node_of = [], {}

    def node(i, z):
        key = (i, round(z, 9))
        if key not in node_of:
            node_of[key] = len(nodes) + 1
            nodes.append((xy[i][0], xy[i][1], z))
        return node_of[key]

    zones = {"air": {5: [], 6: []}, "fins": {5: [], 6: []}, "base": {5: [], 6: []}}
    faces = {k: {3: [], 2: []} for k in
             ("inlet", "outlet", "duct", "fin_tips", "base_bottom", "base_ends", "side_low", "side_high")}

    def column(ring, levels, zone):
        kind = 5 if len(ring) == 4 else 6
        for z0, z1 in zip(levels, levels[1:]):
            zones[zone][kind].append([node(i, z0) for i in ring] + [node(i, z1) for i in ring])

    def flat(ring, z, name, up):
        order = ring if up else ring[::-1]
        faces[name][3 if len(ring) == 4 else 2].append([node(i, z) for i in order])

    owners = {}                           # edge -> kinds of the plan cells on it
    for kind, ring in cells:
        metal = kind == "fin"
        column(ring, z_up, "fins" if metal else "air")
        flat(ring, HEIGHT, "fin_tips" if metal else "duct", True)
        if kind in ("mid", "fin"):
            column(ring, z_down, "base")
            flat(ring, -BASE, "base_bottom", False)
        else:
            flat(ring, 0.0, "duct", False)
        for a, b in zip(ring, ring[1:] + ring[:1]):
            owners.setdefault((min(a, b), max(a, b)), []).append((kind, a, b))

    def wall(a, b, levels, name):
        for z0, z1 in zip(levels, levels[1:]):
            faces[name][3].append([node(a, z0), node(b, z0), node(b, z1), node(a, z1)])

    eps = 1e-9
    for sides in owners.values():
        kinds = [k for k, _, _ in sides]
        _, a, b = sides[0]
        (xa, ya), yb = xy[a], xy[b][1]
        below = [s for s in sides if s[0] in ("mid", "fin")]
        if len(sides) == 1:               # the outline of the plan
            if abs(ya - yb) < eps and (ya < eps or ya > width - eps):
                name = "side_low" if ya < eps else "side_high"
            elif xa < -EXTENSION + eps:
                name = "inlet"
            elif xa > LENGTH + EXTENSION - eps:
                name = "outlet"
            else:
                raise SystemExit(f"edge at {xa, ya} is on no side of the plan")
            assert kinds[0] != "fin" or name.startswith("side"), "a fin touches the inlet or the outlet"
            wall(a, b, z_up, name)
        if len(below) == 1:               # the outline of the base
            _, a, b = below[0]
            ends = abs(xy[a][0] - xy[b][0]) < eps and (xy[a][0] < eps or xy[a][0] > LENGTH - eps)
            side = "side_low" if xy[a][1] < eps else "side_high"
            wall(a, b, z_down, "base_ends" if ends else side)

    gmsh.model.add("printed_heat_sink")
    holder = gmsh.model.addDiscreteEntity(3)
    flat_nodes = [c * 0.001 for p in nodes for c in p]          # metres
    gmsh.model.mesh.addNodes(3, holder, list(range(1, len(nodes) + 1)), flat_nodes)
    counts, next_tag = {}, 1
    for dim, groups in ((3, zones), (2, faces)):
        for name, by_type in groups.items():
            entity = holder if (dim == 3 and name == "air") else gmsh.model.addDiscreteEntity(dim)
            for element_type, items in by_type.items():
                if not items:
                    continue
                tags = list(range(next_tag, next_tag + len(items)))
                next_tag += len(items)
                gmsh.model.mesh.addElementsByType(entity, element_type, tags,
                                                  [n for item in items for n in item])
                if dim == 3:
                    counts[name] = counts.get(name, 0) + len(items)
            assert any(by_type.values()), name
            gmsh.model.addPhysicalGroup(dim, [entity], name=name)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(out)
    prisms = sum(len(z[6]) for z in zones.values())
    print(f"{out}: {sum(counts.values())} cells {counts}, {prisms} of them prisms, {len(nodes)} nodes")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("which", choices=sorted(WIDTH_OF))
    parser.add_argument("--level", type=int, default=1, choices=sorted(LEVELS))
    parser.add_argument("--offset", type=float, default=0.0, metavar="MM",
                        help="optimised: move every traced fin wall outwards by this (mm; negative: thinner fins)")
    parser.add_argument("-o", "--out")
    args = parser.parse_args()
    if args.offset and args.which != "optimised":
        parser.error("--offset is for the traced fins of `optimised`; the pins have their dimensions")
    suffix = "" if args.level == 1 else f"_L{args.level}"
    out = args.out or os.path.join(HERE, f"printed_heat_sink_{args.which.replace('-', '_')}{suffix}.msh")
    build(args.which, args.level, out, args.offset)


if __name__ == "__main__":
    main()
