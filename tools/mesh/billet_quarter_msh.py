"""Writes examples/cases/structure/billet_quarter.msh: a quarter of a slice of
a round billet of 160 mm radius, 10 mm thick, as twenty-node hexahedra in the
Gmsh .msh 4.1 ASCII format, second order. A square core of 6 x 6 elements lies
inside a ring of 12 x 12, finer towards the surface. The axis of the billet is
z. The physical groups: the volume "billet", the planes of symmetry "xmid" and
"ymid" and the two cuts "zmin" and "zmax".

No Gmsh installation needed. Run from the repository root:

    python3 -m tools.mesh.billet_quarter_msh
"""
import math

from tools.mesh.stress_lattice_msh import GMSH_HEX20, NATURAL, XMIN, YMIN, ZMIN

OUT = "examples/cases/structure/billet_quarter.msh"
RADIUS, THICK = 0.160, 0.010
SIDE, RING = 6, 12
# the corners of the core on the axes and between them, over the radius
AXIS, CORNER = 0.42, 0.34
# the last element of the ring over the first
GROWTH = 0.4
# the face of an element at its largest z
ZMAX = [4, 5, 6, 7, 12, 13, 14, 15]


def core(u, v):
    x = AXIS * u * (1 - v) + CORNER * u * v
    y = AXIS * v * (1 - u) + CORNER * u * v
    return RADIUS * x, RADIUS * y


def ring(t, s, upper):
    """t from the core to the surface, s along 45 degrees of it."""
    x, y = core(1 - s, 1.0) if upper else core(1.0, s)
    angle = math.pi / 4 * (s + upper)
    # elements that get thinner towards the surface
    q = GROWTH ** (1 / (RING - 1))
    t = (1 - q ** (RING * t)) / (1 - q**RING)
    return (1 - t) * x + t * RADIUS * math.cos(angle), (1 - t) * y + t * RADIUS * math.sin(angle)


def main():
    ids, nodes = {}, []

    def node(x, y, z):
        key = tuple(round(c * 1e9) for c in (x, y, z))
        if key not in ids:
            ids[key] = len(nodes) + 1
            nodes.append((x, y, z))
        return ids[key]

    elements = []
    planes = {"xmid": [], "ymid": [], "zmin": [], "zmax": []}
    blocks = [
        (SIDE, SIDE, core),
        (RING, SIDE, lambda t, s: ring(t, s, 0)),
        (RING, SIDE, lambda t, s: ring(t, s, 1)),
    ]
    for b, (ni, nj, place) in enumerate(blocks):
        for j in range(nj):
            for i in range(ni):
                ours = [
                    node(*place((i + (n[0] + 1) / 2) / ni, (j + (n[1] + 1) / 2) / nj), THICK * (n[2] + 1) / 2)
                    for n in NATURAL
                ]
                gmsh = [0] * 20
                for a, g in enumerate(GMSH_HEX20):
                    gmsh[g] = ours[a]
                elements.append(gmsh)
                planes["zmin"].append([ours[a] for a in ZMIN])
                planes["zmax"].append([ours[a] for a in ZMAX])
                if b < 2 and j == 0:
                    planes["ymid"].append([ours[a] for a in YMIN])
                if b == 0 and i == 0:
                    planes["xmid"].append([ours[a] for a in XMIN])
                if b == 2 and j == nj - 1:
                    # the face at the largest s
                    planes["xmid"].append([ours[a] for a in (3, 2, 6, 7, 10, 18, 14, 19)])
    lo = [min(p[d] for p in nodes) for d in range(3)]
    hi = [max(p[d] for p in nodes) for d in range(3)]
    box = " ".join(f"{v:.9g}" for v in lo + hi)
    out = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(planes) + 1)]
    out += [f'2 {t} "{name}"' for t, name in enumerate(planes, 1)]
    out += ['3 10 "billet"', "$EndPhysicalNames", "$Entities", f"0 0 {len(planes)} 1"]
    out += [f"{t} {box} 1 {t} 0" for t in range(1, len(planes) + 1)]
    out += [f"1 {box} 1 10 0", "$EndEntities"]
    n = len(nodes)
    out += ["$Nodes", f"1 {n} 1 {n}", f"3 1 0 {n}"]
    out += [str(t) for t in range(1, n + 1)]
    out += [f"{p[0]:.12g} {p[1]:.12g} {p[2]:.12g}" for p in nodes]
    out += ["$EndNodes"]
    total = len(elements) + sum(map(len, planes.values()))
    out += ["$Elements", f"{len(planes) + 1} {total} 1 {total}"]
    tag = 1
    for t, faces in enumerate(planes.values(), 1):
        out.append(f"2 {t} 16 {len(faces)}")
        for f in faces:
            out.append(f"{tag} " + " ".join(map(str, f)))
            tag += 1
    out.append(f"3 1 17 {len(elements)}")
    for e in elements:
        out.append(f"{tag} " + " ".join(map(str, e)))
        tag += 1
    out.append("$EndElements")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    print(f"wrote {OUT}: {n} nodes, {len(elements)} twenty-node hexahedra")


if __name__ == "__main__":
    main()
