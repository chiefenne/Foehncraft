"""Structured quadrilateral mesh of a plane converging-diverging nozzle that
exhausts into a box of still air, as an SU2 file: the start of a strong
under-expanded jet (examples/cases/flow/underexpanded_jet_start.toml, stage
AS9a, mesh examples/meshes/jet_start.su2 with --small) and the afterburner
plume hero case.

    python3 examples/meshes/jet_plume.py OUT.su2 [--coarse] [--wide] [--small]

The set-up of published steady under-expanded jets: the nozzle is part of
the domain and is fed from a total-pressure inlet, the jet leaves it into
air at ambient pressure.

Nozzle (plane, symmetric about y = 0), -0.27 m <= x <= 0:
  inlet half height 0.0889 m (A/A* = 3, Mach 0.197), a cosine contraction
  over 0.12 m to the throat (half height 0.02963 m), a cosine expansion
  over 0.15 m to the exit (half height 0.05 m, A/A* = 1.6875: Mach 2.0 in
  the quasi-one-dimensional flow). Both walls have zero slope at the inlet,
  the throat and the exit; the lip has no thickness. 135 cells along
  (2 mm), 100 cells across (1 mm at the exit, 0.59 mm at the throat).

Box, 0 <= x <= 2.0 m, -0.35 <= y <= 0.35 m: 1000 x 350 cells, 2 mm along,
1 mm across |y| <= 0.10 m, growing 2.8 % per cell to 7.8 mm at top and
bottom (the y spacing of the first hero case). The nozzle exit nodes are
the box nodes of |y| <= 0.05 m: one conformal mesh.

--coarse: half the cells across (2 mm in |y| <= 0.10 m, 50 across the
nozzle exit), 700 cells along the box (2.9 mm) and 68 along the nozzle:
126 600 cells, for a run about three times cheaper per iteration.

--small: the mesh of the check case: 34 cells along the nozzle (8 mm), 26
across (3.8 mm at the exit), 200 along the box (10 mm), 52 across
|y| <= 0.10 m (3.8 mm) and 50 on each side growing to 38 mm at |y| = 1.0 m:
31 284 cells (implies the wide box).

--wide: the box reaches |y| = 1.0 m instead of 0.35 m (10 nozzle exit
heights), the cells outside |y| = 0.10 m growing from the size of the
middle cells (1 mm, 2 mm with --coarse) to 40 mm: 381 500 cells, 171 400
with --coarse. Room for the blast of the starting jet, which reached the
open sides at |y| = 0.35 m (2.0 has no far field yet).

Markers: nozzle_inlet, nozzle_wall, ambient_left (x = 0 outside the
nozzle), outlet (x = 2.0), ambient_bottom, ambient_top. The case file
takes `thickness` for the one layer in z (zmin, zmax).
"""

import math
import sys

X_IN, X_THROAT, X_EXIT = -0.27, -0.15, 0.0
H_EXIT = 0.05
H_THROAT = H_EXIT / 1.6875
H_IN = 3.0 * H_THROAT
NX_NOZZLE, NY_NOZZLE = 135, 100
X_END, NX_BOX = 2.0, 1000
# cells of the box across: below |y| = 0.10 m, inside, above; the half
# height of the box and the growth of the side cells (last over first)
NY_SIDE, NY_MIDDLE = 75, 200
H_BOX, RATIO_SIDE, RATIO_LOW = 0.35, 7.8289, 0.12773


def coarse() -> None:
    global NX_NOZZLE, NY_NOZZLE, NX_BOX, NY_SIDE, NY_MIDDLE
    NX_NOZZLE, NY_NOZZLE, NX_BOX, NY_SIDE, NY_MIDDLE = 68, 50, 700, 38, 100


def small() -> None:
    """The check case of stage AS9a: 31 284 cells, the wide box."""
    global NX_NOZZLE, NY_NOZZLE, NX_BOX, NY_SIDE, NY_MIDDLE, H_BOX, RATIO_SIDE, RATIO_LOW
    NX_NOZZLE, NY_NOZZLE, NX_BOX, NY_SIDE, NY_MIDDLE = 34, 26, 200, 50, 52
    H_BOX, RATIO_SIDE, RATIO_LOW = 1.0, 10.0, 0.1


def wide() -> None:
    """|y| up to 1.0 m; the side cells start at the size of the middle
    cells and grow to 40 mm."""
    global H_BOX, NY_SIDE, RATIO_SIDE, RATIO_LOW
    H_BOX = 1.0
    NY_SIDE, RATIO_SIDE = (84, 40.0) if NY_MIDDLE == 200 else (70, 20.0)
    RATIO_LOW = 1.0 / RATIO_SIDE


def half_height(x: float) -> float:
    if x <= X_THROAT:
        s = (x - X_IN) / (X_THROAT - X_IN)
        return H_THROAT + (H_IN - H_THROAT) * 0.5 * (1.0 + math.cos(math.pi * s))
    s = (x - X_THROAT) / (X_EXIT - X_THROAT)
    return H_THROAT + (H_EXIT - H_THROAT) * 0.5 * (1.0 - math.cos(math.pi * s))


def graded(a: float, b: float, n: int, ratio: float) -> list[float]:
    """n + 1 nodes from a to b, last interval / first interval = ratio."""
    q = ratio ** (1.0 / (n - 1)) if n > 1 else 1.0
    d = [q**k for k in range(n)]
    total = sum(d)
    nodes = [a]
    for dk in d:
        nodes.append(nodes[-1] + (b - a) * dk / total)
    nodes[-1] = b
    return nodes


def box_y() -> list[float]:
    lower = graded(-H_BOX, -0.10, NY_SIDE, RATIO_LOW)
    middle = graded(-0.10, 0.10, NY_MIDDLE, 1.0)
    upper = graded(0.10, H_BOX, NY_SIDE, RATIO_SIDE)
    return lower + middle[1:] + upper[1:]


def write(path: str) -> None:
    ys = box_y()
    ny = len(ys) - 1
    j_core = NY_SIDE + NY_MIDDLE // 4  # box node at y = -0.05
    assert abs(ys[j_core] + 0.05) < 1e-9 and abs(ys[j_core + NY_NOZZLE] - 0.05) < 1e-9
    xs = [X_END * i / NX_BOX for i in range(NX_BOX + 1)]
    pts: list[tuple[float, float]] = [(x, y) for x in xs for y in ys]

    def box(i: int, j: int) -> int:
        return i * (ny + 1) + j

    nozzle_base = len(pts)
    nxs = [X_IN + (X_EXIT - X_IN) * i / NX_NOZZLE for i in range(NX_NOZZLE)]
    for x in nxs:
        h = half_height(x)
        pts += [(x, h * (-1.0 + 2.0 * j / NY_NOZZLE)) for j in range(NY_NOZZLE + 1)]

    def noz(i: int, j: int) -> int:
        if i == NX_NOZZLE:
            return box(0, j_core + j)
        return nozzle_base + i * (NY_NOZZLE + 1) + j

    cells = []
    for i in range(NX_BOX):
        for j in range(ny):
            cells.append((box(i, j), box(i + 1, j), box(i + 1, j + 1), box(i, j + 1)))
    for i in range(NX_NOZZLE):
        for j in range(NY_NOZZLE):
            cells.append((noz(i, j), noz(i + 1, j), noz(i + 1, j + 1), noz(i, j + 1)))

    markers = [
        ("nozzle_inlet", [(noz(0, j), noz(0, j + 1)) for j in range(NY_NOZZLE)]),
        (
            "nozzle_wall",
            [(noz(i, NY_NOZZLE), noz(i + 1, NY_NOZZLE)) for i in range(NX_NOZZLE)]
            + [(noz(i + 1, 0), noz(i, 0)) for i in range(NX_NOZZLE)],
        ),
        (
            "ambient_left",
            [(box(0, j), box(0, j + 1)) for j in range(ny) if j < j_core or j >= j_core + NY_NOZZLE],
        ),
        ("outlet", [(box(NX_BOX, j + 1), box(NX_BOX, j)) for j in range(ny)]),
        ("ambient_bottom", [(box(i + 1, 0), box(i, 0)) for i in range(NX_BOX)]),
        ("ambient_top", [(box(i, ny), box(i + 1, ny)) for i in range(NX_BOX)]),
    ]

    with open(path, "w") as f:
        f.write("NDIME= 2\n")
        f.write(f"NELEM= {len(cells)}\n")
        for e, (a, b, c, d) in enumerate(cells):
            f.write(f"9 {a} {b} {c} {d} {e}\n")
        f.write(f"NPOIN= {len(pts)}\n")
        for k, (x, y) in enumerate(pts):
            f.write(f"{x!r} {y!r} {k}\n")
        f.write(f"NMARK= {len(markers)}\n")
        for name, lines in markers:
            f.write(f"MARKER_TAG= {name}\nMARKER_ELEMS= {len(lines)}\n")
            for a, b in lines:
                f.write(f"3 {a} {b}\n")
    print(f"{path}: {len(cells)} cells, {len(pts)} nodes, throat half height {H_THROAT:.5f} m")


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--coarse" in args:
        args.remove("--coarse")
        coarse()
    if "--wide" in args:
        args.remove("--wide")
        wide()
    if "--small" in args:
        args.remove("--small")
        small()
    if len(args) != 1:
        sys.exit(__doc__)
    write(args[0])
