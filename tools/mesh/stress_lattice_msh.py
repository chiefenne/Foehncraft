"""Writes examples/cases/structure/stress_lattice.msh: an eighth of a stress
lattice, the test casting of the foundry for residual stress (three parallel
bars, the middle one thick, joined by a yoke at both ends), as twenty-node
hexahedra in the Gmsh .msh 4.1 ASCII format, second order. Half of the middle
bar is 15 mm wide, the outer bar 10 mm, both 80 mm long up to the yoke of
20 mm, and half of the depth is 10 mm. The physical groups: the volume
"casting" and the planes of symmetry "xmid", "ymid" and "zmid".

No Gmsh installation needed. Run from the repository root:

    python3 -m tools.mesh.stress_lattice_msh
"""
import os

OUT = "examples/cases/structure/stress_lattice.msh"
# breaks of the lattice and elements per interval
X = [0.0, 0.015, 0.050, 0.060]
NX = [4, 8, 3]
Y = [0.0, 0.080, 0.100]
NY = [16, 5]
Z = [0.010, 0.020]
NZ = [2]
BARS = {0, 2}  # x intervals that carry a bar below the yoke

CORNERS = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
           (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]
EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
         (0, 4), (1, 5), (2, 6), (3, 7)]
# Gmsh node of each of our nodes (crates/foehncraft-structure/src/solid.rs)
GMSH_HEX20 = [0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 9, 16, 18, 19, 17, 10, 12, 14, 15]
# the faces of an element at its smallest x, y and z: corners then edge nodes
XMIN = [0, 4, 7, 3, 16, 15, 19, 11]
YMIN = [0, 1, 5, 4, 8, 17, 12, 16]
ZMIN = [0, 3, 2, 1, 11, 10, 9, 8]
NATURAL = CORNERS + [tuple((CORNERS[a][d] + CORNERS[b][d]) / 2 for d in range(3)) for a, b in EDGES]


def lattice(breaks, counts):
    """Coordinates of the half-element lattice (corner and mid-edge nodes)
    and the interval of each element."""
    pts, owner = [breaks[0]], []
    for s, (a, b) in enumerate(zip(breaks, breaks[1:])):
        n = counts[s]
        for e in range(n):
            pts.append(a + (b - a) * (2 * e + 1) / (2 * n))
            pts.append(a + (b - a) * (2 * e + 2) / (2 * n))
            owner.append(s)
    return pts, owner


def main():
    xs, xo = lattice(X, NX)
    ys, yo = lattice(Y, NY)
    zs, _ = lattice(Z, NZ)
    ids, nodes = {}, []

    def node(p):
        if p not in ids:
            ids[p] = len(nodes) + 1
            nodes.append((xs[p[0]], ys[p[1]], zs[p[2]]))
        return ids[p]

    elements = []
    planes = {"xmid": [], "ymid": [], "zmid": []}
    for k in range(len(zs) // 2):
        for j in range(len(ys) // 2):
            for i in range(len(xs) // 2):
                if yo[j] == 0 and xo[i] not in BARS:
                    continue
                ours = [node((2 * i + int(n[0] + 1), 2 * j + int(n[1] + 1), 2 * k + int(n[2] + 1)))
                        for n in NATURAL]
                gmsh = [0] * 20
                for a, g in enumerate(GMSH_HEX20):
                    gmsh[g] = ours[a]
                elements.append(gmsh)
                for name, at, face in (("xmid", i, XMIN), ("ymid", j, YMIN), ("zmid", k, ZMIN)):
                    if at == 0:
                        planes[name].append([ours[a] for a in face])
    lo = [min(p[d] for p in nodes) for d in range(3)]
    hi = [max(p[d] for p in nodes) for d in range(3)]
    box = " ".join(f"{v:.9g}" for v in lo + hi)
    out = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(planes) + 1)]
    out += [f'2 {t} "{name}"' for t, name in enumerate(planes, 1)]
    out += ['3 10 "casting"', "$EndPhysicalNames", "$Entities", f"0 0 {len(planes)} 1"]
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
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    print(f"wrote {OUT}: {n} nodes, {len(elements)} twenty-node hexahedra")


if __name__ == "__main__":
    main()
