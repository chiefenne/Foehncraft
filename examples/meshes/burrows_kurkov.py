"""Structured quadrilateral mesh of the supersonic hydrogen combustor of
Burrows & Kurkov (1973) as an SU2 file (stage H6 of the hydrogen-first
reacting flows).

    python3 examples/meshes/burrows_kurkov.py OUT.su2 [--scale S]

Hydrogen enters a Mach 2.44 stream of vitiated air through a slot of
4.0 mm under a lip of 0.76 mm, parallel to the lower wall; the lower wall
of the combustor diverges at 1.776 degrees (0.4346 in over its 14.016 in),
the upper wall is flat at 93.76 mm. The coordinates are those of the grid
of the NASA NPARC Alliance Validation Archive (Burrows-Kurkov supersonic
combustor, study 2, https://www.grc.nasa.gov/WWW/wind/valid/bk/bk.html, a
work of the United States government): x = 0 at the end of the lip, y = 0
on the lower wall at the slot; an air duct of 16.535 in ahead of the lip
lets the boundary layers grow, the slot is 1 in long. Burrows & Kurkov,
NASA TM X-2828 (1973).

The mesh has three blocks that share their nodes at x = 0: the combustor
(x from 0 to 0.356 m), the air duct over the lip and the fuel slot under
it. Across, the rows of the slot, of the lip's end face and of the air
are the same in all three; in the combustor they follow the diverging
lower wall (each row a straight line). Along, the cells grow
geometrically away from the lip, where the hydrogen and the air meet.
`--scale` multiplies the number of cells in each direction (default 0.7:
162 x 66 in the combustor, 13 992 cells in all, the first cell at the
walls 57 um for wall functions; 1 gives 28 926 cells). Markers: air (the air inflow), fuel (the
hydrogen inflow), outlet, wall (every wall: upper, lower, the lip and the
slot). The case file takes `thickness` for the one layer in z:

    python3 examples/meshes/burrows_kurkov.py examples/meshes/burrows_kurkov.su2
"""

import math
import sys

INCH = 0.0254  # m
SLOT = 0.15748 * INCH  # top of the fuel slot, m
LIP = 0.1874016 * INCH  # top of the lip, m
TOP = 3.69134 * INCH  # upper wall, m
LENGTH = 14.0158 * INCH  # combustor, m
DROP = 0.4346457 * INCH  # fall of the lower wall over the combustor, m
DUCT = 16.535 * INCH  # air duct ahead of the lip, m
SLOT_LENGTH = 1.0 * INCH  # fuel slot, m


def graded(n: int, length: float, first: float) -> list[float]:
    """n intervals over `length`, the first of size `first`, growing
    geometrically (ratio found by bisection); returns n + 1 positions."""
    if n * first >= length:
        return [length * i / n for i in range(n + 1)]
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        if first * (r**n - 1.0) / (r - 1.0) > length:
            hi = r
        else:
            lo = r
    r = 0.5 * (lo + hi)
    out, s, d = [0.0], 0.0, first
    for _ in range(n):
        s += d
        out.append(s)
        d *= r
    out[-1] = length
    return out


def two_sided(n: int, length: float, first: float) -> list[float]:
    """n intervals (even) over `length`, graded from both ends."""
    half = graded(n // 2, 0.5 * length, first)
    return half + [length - p for p in reversed(half[:-1])]


def capped(length: float, first: float, ratio: float, largest: float) -> list[float]:
    """Positions from 0 to `length`: steps from `first` growing by `ratio`
    up to `largest`, then even; the last steps stretched to end at
    `length`."""
    out, s, d = [0.0], 0.0, first
    while s + d < length:
        s += d
        out.append(s)
        d = min(d * ratio, largest)
    if length - out[-1] < 0.3 * d and len(out) > 1:
        out.pop()
    out.append(length)
    return out


def write(path: str, scale: float) -> None:
    k = lambda n: max(2, int(round(n * scale)))  # noqa: E731
    wall = 4.0e-5 / scale
    # rows across at x = 0: the slot, the lip's end face, the air
    slot = two_sided(2 * (k(18) // 2), SLOT, wall)
    lip = [SLOT + p for p in two_sided(2 * (k(6) // 2), LIP - SLOT, wall)]
    air = [LIP + p for p in two_sided(2 * (k(72) // 2), TOP - LIP, wall)]
    rows = slot + lip[1:] + air[1:]
    nf, nl = len(slot) - 1, len(lip) - 1
    nj = len(rows) - 1
    # columns along: the combustor from the lip, the duct and the slot back
    near = 1.0e-4 / scale
    comb = capped(LENGTH, near, 1.0 + 0.04 / scale, 2.0e-3 / scale)
    duct = capped(DUCT, near, 1.0 + 0.08 / scale, 1.2e-2 / scale)
    fuel = capped(SLOT_LENGTH, near, 1.0 + 0.1 / scale, 2.5e-3 / scale)

    pts: list[tuple[float, float]] = []
    ids: dict[tuple[str, int, int], int] = {}

    def node(block: str, i: int, j: int, x: float, y: float) -> int:
        key = (block, i, j)
        if key not in ids:
            ids[key] = len(pts)
            pts.append((x, y))
        return ids[key]

    # combustor: column i at x = comb[i], rows mapped onto the diverging wall
    for i, x in enumerate(comb):
        yb = -DROP * x / LENGTH
        for j, r in enumerate(rows):
            node("c", i, j, x, yb + r * (TOP - yb) / TOP)
    # duct (columns from the lip back) and slot share the column x = 0
    for i, s in enumerate(duct):
        for j in range(nf + nl, nj + 1):
            if i == 0:
                ids[("d", 0, j)] = ids[("c", 0, j)]
            else:
                node("d", i, j, -s, rows[j])
    for i, s in enumerate(fuel):
        for j in range(nf + 1):
            if i == 0:
                ids[("f", 0, j)] = ids[("c", 0, j)]
            else:
                node("f", i, j, -s, rows[j])

    quads: list[tuple[int, int, int, int]] = []
    marks: dict[str, list[tuple[int, int]]] = {"air": [], "fuel": [], "outlet": [], "wall": []}
    n = ids
    for i in range(len(comb) - 1):
        for j in range(nj):
            quads.append((n["c", i, j], n["c", i + 1, j], n["c", i + 1, j + 1], n["c", i, j + 1]))
        marks["wall"].append((n["c", i, 0], n["c", i + 1, 0]))
        marks["wall"].append((n["c", i + 1, nj], n["c", i, nj]))
    for j in range(nj):
        marks["outlet"].append((n["c", len(comb) - 1, j], n["c", len(comb) - 1, j + 1]))
    for j in range(nf, nf + nl):  # the lip's end face
        marks["wall"].append((n["c", 0, j + 1], n["c", 0, j]))
    # duct: x decreasing with i, so the quads run the other way round
    for i in range(len(duct) - 1):
        for j in range(nf + nl, nj):
            quads.append((n["d", i + 1, j], n["d", i, j], n["d", i, j + 1], n["d", i + 1, j + 1]))
        marks["wall"].append((n["d", i + 1, nf + nl], n["d", i, nf + nl]))
        marks["wall"].append((n["d", i, nj], n["d", i + 1, nj]))
    for j in range(nf + nl, nj):
        marks["air"].append((n["d", len(duct) - 1, j + 1], n["d", len(duct) - 1, j]))
    for i in range(len(fuel) - 1):
        for j in range(nf):
            quads.append((n["f", i + 1, j], n["f", i, j], n["f", i, j + 1], n["f", i + 1, j + 1]))
        marks["wall"].append((n["f", i + 1, 0], n["f", i, 0]))
        marks["wall"].append((n["f", i, nf], n["f", i + 1, nf]))
    for j in range(nf):
        marks["fuel"].append((n["f", len(fuel) - 1, j + 1], n["f", len(fuel) - 1, j]))

    out = ["NDIME= 2", f"NELEM= {len(quads)}"]
    out += [f"9 {a} {b} {c} {d} {e}" for e, (a, b, c, d) in enumerate(quads)]
    out.append(f"NPOIN= {len(pts)}")
    out += [f"{x:.9e} {y:.9e} {p}" for p, (x, y) in enumerate(pts)]
    out.append(f"NMARK= {len(marks)}")
    for name, lines in marks.items():
        out.append(f"MARKER_TAG= {name}")
        out.append(f"MARKER_ELEMS= {len(lines)}")
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")
    print(
        f"{path}: {len(quads)} cells ({len(comb) - 1} x {nj} in the combustor, "
        f"{len(duct) - 1} x {nj - nf - nl} in the duct, {len(fuel) - 1} x {nf} in the slot), "
        f"{len(pts)} points"
    )


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0].startswith("-"):
        sys.exit(__doc__)
    scale = 0.7
    if "--scale" in args:
        scale = float(args[args.index("--scale") + 1])
    write(args[0], scale)
