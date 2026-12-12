"""Structured quadrilateral mesh of the (x, r) half plane of the TU Delft
partially premixed swirl burner as an SU2 file, for an axisymmetric wedge
(stage H5 of the hydrogen-first reacting flows, D469).

    python3 examples/meshes/tud_swirl_burner.py OUT.su2 [--scale S]

The burner of the 4TU.ResearchData set "Experimental data of the TU Delft
partially premixed swirl stabilized CH4/H2 burner" (Link, de Domenico,
Gangoli Rao, Eitelberg; CC BY 4.0, doi 10.4121/7e680c48-7408-4e35-8880-
10220814afd5.v1), with the dimensions of Link et al., Int. J. Hydrogen
Energy (2025), doi 10.1016/j.ijhydene.2024.12.286: an axial swirler
(outer radius 12 mm, hub radius 5 mm) feeds a mixing tube of 24 mm
diameter and 60 mm length, which dumps into a combustion chamber of
150 mm diameter and 400 mm length; axial air comes through a port of
8 mm diameter in the centre of the hub, and the fuel through four holes
of 3.175 mm in the wall of the tube, 6 mm after the swirler.

x runs along the axis, 0 at the dump plane (the PIV origin), y is the
radius. The mesh starts at the swirler exit (x = -60 mm): the inflow
there is `aai` (r < 4 mm), the face of the hub `hub` (4 to 5 mm, a wall)
and the swirling air `swirl` (5 to 12 mm). In the axisymmetric form the
four fuel holes are one slot `fuel` in the tube wall at x = -54 mm with
their area (0.42 mm wide), so that the fuel enters with the speed and the
momentum flux ratio of the holes. The other walls: `tube` (the mixing
tube), `dump` (the dump plane) and `liner` (the chamber), the end
`outlet`; the axis `axis` disappears when the mesh is revolved
(`[mesh] wedge`). Coordinates in metres.

Three blocks share their nodes: the tube (x < 0, r < 12 mm), the core of
the chamber (x > 0, r < 12 mm) and its outer part (r > 12 mm). Rows are
fine at the tube wall and its continuation, the shear layer of the
swirling jet; columns at the fuel slot and the dump plane. `--scale`
multiplies the number of cells in each direction (default 1: 13 236
cells).
"""

import math
import sys

MM = 1.0e-3
R_AAI = 4.0 * MM  # axial air port
R_HUB = 5.0 * MM  # hub of the swirler
R_TUBE = 12.0 * MM  # mixing tube
R_CC = 75.0 * MM  # combustion chamber
L_TUBE = 60.0 * MM
L_CC = 400.0 * MM
X_FUEL = -54.0 * MM  # centre of the fuel holes
D_FUEL = 3.175 * MM
SLOT = 4 * math.pi * D_FUEL**2 / 4 / (2 * math.pi * R_TUBE)  # 0.42 mm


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


def join(*parts: list[float]) -> list[float]:
    out = list(parts[0])
    for p in parts[1:]:
        out += p[1:]
    return out


def shift(a: float, p: list[float]) -> list[float]:
    return [a + x for x in p]


def back(a: float, p: list[float]) -> list[float]:
    """`p` (from 0) laid from `a` backwards, in increasing order."""
    return [a - x for x in reversed(p)]


def write(path: str, scale: float) -> None:
    k = lambda n: max(2, int(round(n * scale)))  # noqa: E731
    even = lambda n: 2 * max(1, int(round(n * scale / 2)))  # noqa: E731
    f = 1.0 / scale
    # rows: the axial air, the hub, the swirling air (fine at the tube
    # wall), then the chamber outwards from the shear layer
    rows = join(
        back(R_AAI, graded(k(10), R_AAI, 0.2 * MM * f)),
        shift(R_AAI, two_sided(even(4), R_HUB - R_AAI, 0.2 * MM * f)),
        shift(R_HUB, two_sided(even(22), R_TUBE - R_HUB, 0.12 * MM * f)),
    )
    n_aai, n_hub = k(10), even(4)
    outer = shift(R_TUBE, two_sided(even(56), R_CC - R_TUBE, 0.12 * MM * f))
    # columns: the tube (fine at the swirler exit, the fuel slot and the
    # dump plane), then the chamber
    a = X_FUEL - SLOT / 2
    b = X_FUEL + SLOT / 2
    tube = join(
        shift(-L_TUBE, two_sided(even(14), a + L_TUBE, 0.15 * MM * f)),
        shift(a, [SLOT * i / k(3) for i in range(k(3) + 1)]),
        shift(b, two_sided(even(44), -b, 0.12 * MM * f)),
    )
    chamber = join(
        graded(k(90), 120.0 * MM, 0.12 * MM * f),
        shift(120.0 * MM, graded(k(30), L_CC - 120.0 * MM, 5.0 * MM * f)),
    )
    n_up = even(14)
    nj = len(rows) - 1

    pts: list[tuple[float, float]] = []
    ids: dict[tuple[int, int], int] = {}

    def node(i: int, j: int, x: float, y: float) -> int:
        if (i, j) not in ids:
            ids[(i, j)] = len(pts)
            pts.append((x, y))
        return ids[(i, j)]

    cols = tube + chamber[1:]  # x of every column
    it = len(tube) - 1  # the column of the dump plane
    allrows = rows + outer[1:]
    for i, x in enumerate(cols):
        top = nj if i < it else len(allrows) - 1
        for j in range(top + 1):
            node(i, j, x, allrows[j])

    quads: list[tuple[int, int, int, int]] = []
    names = ["aai", "hub", "swirl", "fuel", "tube", "dump", "liner", "outlet", "axis"]
    marks: dict[str, list[tuple[int, int]]] = {m: [] for m in names}
    n = ids
    nall = len(allrows) - 1
    for i in range(len(cols) - 1):
        top = nj if i < it else nall
        for j in range(top):
            quads.append((n[i, j], n[i + 1, j], n[i + 1, j + 1], n[i, j + 1]))
        marks["axis"].append((n[i, 0], n[i + 1, 0]))
        if i < it:
            # the tube wall, with the fuel slot in it
            x0 = cols[i]
            name = "fuel" if X_FUEL - SLOT / 2 - 1e-12 <= x0 < X_FUEL + SLOT / 2 - 1e-12 else "tube"
            marks[name].append((n[i + 1, nj], n[i, nj]))
        else:
            marks["liner"].append((n[i + 1, nall], n[i, nall]))
    for j in range(nj):
        name = "aai" if j < n_aai else ("hub" if j < n_aai + n_hub else "swirl")
        marks[name].append((n[0, j + 1], n[0, j]))
    for j in range(nj, nall):
        marks["dump"].append((n[it, j + 1], n[it, j]))
    last = len(cols) - 1
    for j in range(nall):
        marks["outlet"].append((n[last, j], n[last, j + 1]))

    out = ["NDIME= 2", f"NELEM= {len(quads)}"]
    out += [f"9 {a} {b} {c} {d} {e}" for e, (a, b, c, d) in enumerate(quads)]
    out.append(f"NPOIN= {len(pts)}")
    out += [f"{x:.9e} {y:.9e} {p}" for p, (x, y) in enumerate(pts)]
    out.append(f"NMARK= {len(marks)}")
    for name, lines in marks.items():
        out.append(f"MARKER_TAG= {name}")
        out.append(f"MARKER_ELEMS= {len(lines)}")
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(
        f"{path}: {len(quads)} cells ({it} x {nj} in the tube, {len(chamber) - 1} x {nall} in "
        f"the chamber), {len(pts)} points; fuel slot {SLOT * 1e3:.3f} mm over "
        f"{len(marks['fuel'])} faces, {n_up} columns from the swirler to the slot"
    )


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0].startswith("-"):
        sys.exit(__doc__)
    scale = 1.0
    if "--scale" in args:
        scale = float(args[args.index("--scale") + 1])
    write(args[0], scale)
