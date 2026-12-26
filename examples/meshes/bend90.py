"""Structured quadrilateral mesh of a two-dimensional 90 degree bend as an
SU2 file (adjoint demo, L17).

    python3 examples/meshes/bend90.py OUT.su2 [--level L]

Geometry in units of the duct height H = 1: the inner wall of the turn has
the radius 0.3 H, the outer wall 1.3 H, both about the origin. The inlet leg
of 2 H carries the flow in +x to the bend, the outlet leg of 8 H carries it
away in +y. One block follows the duct: i along (the legs stretched away
from the bend), j across from the inner wall to the outer one, clustered
towards both walls (tanh). Every level halves all intervals; the nodes are
nested. Markers: inlet, outlet, inner, outer. The case file takes
`thickness` for the one layer in z.
"""

import math
import sys

L_IN, L_OUT = 2.0, 8.0
R_INNER = 0.3
N_IN, N_BEND, N_OUT, N_ACROSS = 28, 40, 68, 36
CLUSTER = 1.4       # tanh clustering across the duct


def leg(n: int, length: float, first: float) -> list[float]:
    """n + 1 distances from the bend, geometric, the first interval `first`."""
    def last(k: float) -> float:
        return length * math.expm1(k / n) / math.expm1(k) - first
    lo, hi = 1e-6, 30.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if last(mid) > 0.0 else (lo, mid)
    return [length * math.expm1(lo * i / n) / math.expm1(lo) for i in range(n + 1)]


def mesh(level: int):
    f = 1 << level
    ni_in, ni_bend, ni_out, nj = N_IN * f, N_BEND * f, N_OUT * f, N_ACROSS * f
    eta = [0.5 * (1.0 + math.tanh(CLUSTER * (2.0 * j / nj - 1.0)) / math.tanh(CLUSTER))
           for j in range(nj + 1)]
    radii = [R_INNER + e for e in eta]
    step = 0.5 * math.pi * (R_INNER + 0.5) / ni_bend
    columns = [[(-d, -r) for r in radii] for d in reversed(leg(ni_in, L_IN, step)[1:])]
    for i in range(ni_bend + 1):
        a = -0.5 * math.pi * (1.0 - i / ni_bend)
        columns.append([(r * math.cos(a), r * math.sin(a)) for r in radii])
    columns += [[(r, d) for r in radii] for d in leg(ni_out, L_OUT, step)[1:]]
    ni = len(columns) - 1

    def node(i: int, j: int) -> int:
        return i * (nj + 1) + j

    quads = [(node(i, j), node(i, j + 1), node(i + 1, j + 1), node(i + 1, j))
             for i in range(ni) for j in range(nj)]
    marks = {
        "inlet": [(node(0, j + 1), node(0, j)) for j in range(nj)],
        "outlet": [(node(ni, j), node(ni, j + 1)) for j in range(nj)],
        "inner": [(node(i + 1, 0), node(i, 0)) for i in range(ni)],
        "outer": [(node(i, nj), node(i + 1, nj)) for i in range(ni)],
    }
    return [p for c in columns for p in c], quads, marks


def write(path: str, level: int) -> None:
    points, quads, marks = mesh(level)
    out = ["NDIME= 2", f"NELEM= {len(quads)}"]
    out += [f"9 {a} {b} {c} {d} {e}" for e, (a, b, c, d) in enumerate(quads)]
    out.append(f"NPOIN= {len(points)}")
    out += [f"{x!r} {y!r} {k}" for k, (x, y) in enumerate(points)]
    out.append(f"NMARK= {len(marks)}")
    for name, lines in marks.items():
        out += [f"MARKER_TAG= {name}", f"MARKER_ELEMS= {len(lines)}"]
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1].startswith("-"):
        sys.exit(__doc__)
    write(sys.argv[1], int(sys.argv[sys.argv.index("--level") + 1]) if "--level" in sys.argv else 0)
