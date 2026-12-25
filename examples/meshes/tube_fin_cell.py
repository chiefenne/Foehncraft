"""Structured hexahedral mesh of a tube-and-fin exchanger cell as a Gmsh file
(format 4.1, ASCII), for examples/cases/flow/cht_tube_fin_cell.toml (D194,
check V7.35).

    python3 examples/meshes/tube_fin_cell.py OUT.msh [--n N]

Lengths in mm (the case scales them by 0.001). A row of three tubes one
behind the other in the air stream (x), with plate fins across them. The
cell is what symmetry leaves: y from the axis of the tubes to half the
transverse pitch, z from the middle of a fin to the middle of the gap.

- tubes: outer radius RO, inner radius RI, axes at x = 0, PL, 2 PL;
- fin: thickness TF (half of it in the cell) from x = -PL/2 to 2.5 PL;
- air: from L_UP before the fin to L_DOWN behind it, and in the gap.

The plane mesh is a ring of cells round every tube (tube wall, water side
ring, core) that opens to the rectangle of the tube's PL x PT/2, and
Cartesian cells before and behind. --n scales all counts (1 is the mesh of
the case; 0.667 and 1.5 are the coarse and the fine mesh of the grid study).

Cell zones: air, fin, tube, water. Boundaries: air_in, air_out, water_in
(z = 0), water_out, mid_fin (z = 0), mid_gap, axis (y = 0), mid_pitch.

Needs only the Python standard library.
"""

import math
import sys

PL, PT, RO, RI = 22.0, 25.0, 5.0, 4.5
PITCH, TF = 2.5, 0.2
L_UP, L_DOWN = 11.0, 33.0
H = PT / 2


def tanh_grid(n: int, k: float, both: bool = False) -> list:
    """n + 1 values from 0 to 1, clustered at 0 (or at both ends)."""
    if both:
        return [0.5 * (1.0 + math.tanh(k * (2.0 * i / n - 1.0)) / math.tanh(k)) for i in range(n + 1)]
    return [1.0 + math.tanh(k * (i / n - 1.0)) / math.tanh(k) for i in range(n + 1)]


def main() -> None:
    args, scale = sys.argv[1:], 1.0
    if "--n" in args:
        i = args.index("--n")
        scale = float(args[i + 1])
        del args[i:i + 2]
    if len(args) != 1:
        sys.exit(__doc__)

    def count(n: int) -> int:
        return max(2, round(n * scale))

    n1, n2 = count(14), 2 * count(10)             # cells on the short sides and on the long one
    n_air, n_wall, n_ring = count(16), count(2), count(12)
    n_up, n_down, nz_fin, nz_gap = count(8), count(30), count(2), count(8)

    # the plane mesh: points by key, quads with their zone
    pts, index = [], {}

    def point(x: float, y: float) -> int:
        key = (round(x, 7), round(y, 7))
        if key not in index:
            index[key] = len(pts)
            pts.append((x, y))
        return index[key]

    quads = []

    def block(grid: list, zone: str) -> None:
        for a, b in zip(grid, grid[1:]):
            for i in range(len(a) - 1):
                q = [point(*a[i]), point(*b[i]), point(*b[i + 1]), point(*a[i + 1])]
                s = sum(pts[q[m]][0] * pts[q[(m + 1) % 4]][1] - pts[q[(m + 1) % 4]][0] * pts[q[m]][1]
                        for m in range(4))
                assert abs(s) > 1e-9, "a flat cell"
                quads.append((q if s > 0 else q[::-1], zone))

    corner = math.atan2(H, PL / 2)
    angles = [corner * i / n1 for i in range(n1)]
    angles += [corner + (math.pi - 2 * corner) * i / n2 for i in range(n2)]
    angles += [math.pi - corner + corner * i / n1 for i in range(n1 + 1)]
    side = [(1.0, i / n1) for i in range(n1)] + [(1.0 - 2.0 * i / n2, 1.0) for i in range(n2)]
    side += [(-1.0, 1.0 - i / n1) for i in range(n1 + 1)]
    core = 0.5 * RI
    cx, cy = core * math.cos(corner), core * math.sin(corner)
    for k in range(3):
        x0 = k * PL

        def ring(a: list, b: list, s: list) -> list:
            return [[(x0 + p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])) for p, q in zip(a, b)]
                    for t in s]

        def circle(r: float) -> list:
            return [(r * math.cos(t), r * math.sin(t) if 0 < t < math.pi else 0.0) for t in angles]

        rect = [(PL / 2 * u, H * v) for u, v in side]
        # the core bulges between the square and the circle
        sq = [(0.75 * cx * u + 0.25 * core * math.cos(t),
               0.75 * cy * v + 0.25 * core * (math.sin(t) if 0 < t < math.pi else 0.0))
              for (u, v), t in zip(side, angles)]
        block(ring(circle(RO), rect, tanh_grid(n_air, 1.1)), "air")
        block(ring(circle(RI), circle(RO), [i / n_wall for i in range(n_wall + 1)]), "tube")
        block(ring(circle(RI), sq, tanh_grid(n_ring, 2.4)), "water")
        # the core by transfinite interpolation of its four sides
        right, top, left = sq[:n1 + 1], sq[n1:n1 + n2 + 1], sq[n1 + n2:][::-1]
        x_r, x_l = right[0][0], left[0][0]
        grid = []
        for j in range(n1 + 1):
            v, row = j / n1, []
            for i in range(n2 + 1):
                u = i / n2
                bottom = (x_r + u * (x_l - x_r), 0.0)
                p = []
                for m in (0, 1):
                    p.append((1 - u) * right[j][m] + u * left[j][m]
                             + (1 - v) * bottom[m] + v * top[i][m]
                             - (1 - u) * (1 - v) * right[0][m] - u * (1 - v) * left[0][m]
                             - (1 - u) * v * top[0][m] - u * v * top[n2][m])
                row.append((x0 + p[0], p[1]))
            grid.append(row)
        block(grid, "water")
    ys = [H * i / n1 for i in range(n1 + 1)]
    up = [-PL / 2 - L_UP * t for t in tanh_grid(n_up, 1.2)]
    down = [2.5 * PL + L_DOWN * t for t in tanh_grid(n_down, 1.2)]
    block([[(x, y) for y in ys] for x in up], "outside")
    block([[(x, y) for y in ys] for x in down], "outside")

    half, gap = TF / 2, PITCH / 2
    zs = [half * i / nz_fin for i in range(nz_fin)]
    zs += [half + (gap - half) * t for t in tanh_grid(nz_gap, 1.2)]
    np, nz = len(pts), len(zs)

    # the edges on the outside of the plane mesh
    edges = {}
    for q, zone in quads:
        for m in range(4):
            e = (q[m], q[(m + 1) % 4])
            k = (min(e), max(e))
            if k in edges:
                del edges[k]
            else:
                edges[k] = e
    names = ["air_in", "air_out", "water_in", "water_out", "mid_fin", "mid_gap", "axis", "mid_pitch"]
    surfaces = {n: [] for n in names}
    for a, b in edges.values():
        (xa, ya), (xb, yb) = pts[a], pts[b]
        if abs(ya) < 1e-6 and abs(yb) < 1e-6:
            n = "axis"
        elif abs(ya - H) < 1e-6 and abs(yb - H) < 1e-6:
            n = "mid_pitch"
        else:
            n = "air_in" if xa < 0 else "air_out"
        for z in range(nz - 1):
            surfaces[n].append((1 + a + np * z, 1 + b + np * z, 1 + b + np * (z + 1), 1 + a + np * (z + 1)))
    volumes = {"air": [], "fin": [], "tube": [], "water": []}
    for q, zone in quads:
        lo, hi = [1 + p for p in q], [1 + p + np * (nz - 1) for p in q]
        surfaces["water_in" if zone == "water" else "mid_fin"].append(tuple(lo))
        surfaces["water_out" if zone == "water" else "mid_gap"].append(tuple(hi))
        for z in range(nz - 1):
            v = "air" if zone == "outside" else "fin" if zone == "air" and z < nz_fin else zone
            volumes[v].append([1 + p + np * (z + d) for d in (0, 1) for p in q])

    box = f"{-PL / 2 - L_UP} 0 0 {2.5 * PL + L_DOWN} {H} {gap}"
    out = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames",
           str(len(surfaces) + len(volumes))]
    out += [f'2 {t} "{n}"' for t, n in enumerate(surfaces, 1)]
    out += [f'3 {t} "{n}"' for t, n in enumerate(volumes, 1)]
    out += ["$EndPhysicalNames", "$Entities", f"0 0 {len(surfaces)} {len(volumes)}"]
    out += [f"{t} {box} 1 {t} 0" for t in range(1, len(surfaces) + 1)]
    out += [f"{t} {box} 1 {t} 0" for t in range(1, len(volumes) + 1)]
    nn = np * nz
    out += ["$EndEntities", "$Nodes", f"1 {nn} 1 {nn}", f"3 1 0 {nn}"]
    out += [str(t) for t in range(1, nn + 1)]
    for z in zs:
        out += [f"{x:.7g} {y:.7g} {z:.7g}" for x, y in pts]
    n_el = sum(map(len, surfaces.values())) + sum(map(len, volumes.values()))
    out += ["$EndNodes", "$Elements", f"{len(surfaces) + len(volumes)} {n_el} 1 {n_el}"]
    tag = 0
    for dim, kind, sets in ((2, 3, surfaces), (3, 5, volumes)):
        for t, elements in enumerate(sets.values(), 1):
            out.append(f"{dim} {t} {kind} {len(elements)}")
            for e in elements:
                tag += 1
                out.append(f"{tag} " + " ".join(map(str, e)))
    out += ["$EndElements", ""]
    with open(args[0], "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out))
    sizes = ", ".join(f"{n} {len(v)}" for n, v in volumes.items())
    print(f"{args[0]}: {sum(map(len, volumes.values()))} cells ({sizes})")


if __name__ == "__main__":
    main()
