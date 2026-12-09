"""Structured quadrilateral mesh of a plane channel whose lower wall turns
by an angle at a sharp corner, as an SU2 file (step 33, stage AS3c, check
V5): a wedge (the wall turns into the flow) or an expansion corner (the
wall turns away).

    python3 examples/meshes/wedge.py OUT.su2 [--angle DEG] [--nx N] [--ny M]
        [--length L] [--height H] [--corner XC]

The lower wall is y = 0 up to the corner at x = XC (default 0.5 m) and
the straight line y = (x - XC) tan(angle) behind it; `--angle` is in
degrees, positive for a wedge (default 10), negative for an expansion
corner. The upper boundary is y = H (default 1 m), the domain is L long
(default 1.5 m). The grid lines across the flow are vertical, `--nx`
intervals along x (default 90, uniform) and `--ny` from the wall to the
top (default 60, uniform on each line); the corner lies on a grid line
when XC/L is a multiple of 1/nx (the script refuses anything else: the
corner would be cut off).

A supersonic flow from the left meets the corner: at a wedge an oblique
shock starts there, at an expansion corner the fan of Prandtl and Meyer.
Both are exact solutions of the inviscid flow (tools/plot/wedge_exact.py),
as long as the wave leaves through the outlet and does not reach the top:
with the default sizes that holds for a shock angle below 45 degrees. The
meshes of the cases:

    python3 examples/meshes/wedge.py examples/meshes/wedge_10.su2
    python3 examples/meshes/wedge.py examples/meshes/expansion_10.su2 --angle -10

Markers: inlet (x = 0), outlet (x = L), wall (the lower wall), top. The
case file takes `thickness` for the one layer in z.
"""

import math
import sys


def wall(x: float, corner: float, angle: float) -> float:
    """The height of the lower wall at x (m); `angle` in degrees."""
    return max(0.0, x - corner) * math.tan(math.radians(angle))


def write(
    path: str, nx: int, ny: int, angle: float, length: float, height: float, corner: float
) -> None:
    at = corner / length * nx
    if abs(at - round(at)) > 1e-9:
        raise SystemExit(
            f"the corner x = {corner} is not on a grid line: with a length of {length} m "
            f"take --nx as a multiple of {length / corner:g}"
        )
    if wall(length, corner, angle) >= height:
        raise SystemExit("the wall reaches the top before the outlet: smaller --angle or --length")
    i_corner = round(at)
    # the corner itself, not corner + rounding
    xs = [corner if i == i_corner else length * i / nx for i in range(nx + 1)]
    pts = []
    for x in xs:
        y0 = wall(x, corner, angle)
        pts += [(x, y0 + (height - y0) * j / ny) for j in range(ny + 1)]

    def idx(i: int, j: int) -> int:
        return i * (ny + 1) + j

    out = ["NDIME= 2", f"NELEM= {nx * ny}"]
    e = 0
    for i in range(nx):
        for j in range(ny):
            out.append(f"9 {idx(i, j)} {idx(i + 1, j)} {idx(i + 1, j + 1)} {idx(i, j + 1)} {e}")
            e += 1
    out.append(f"NPOIN= {len(pts)}")
    out += [f"{x!r} {y!r} {k}" for k, (x, y) in enumerate(pts)]
    out.append("NMARK= 4")
    for name, lines in [
        ("inlet", [(idx(0, j + 1), idx(0, j)) for j in range(ny)]),
        ("outlet", [(idx(nx, j), idx(nx, j + 1)) for j in range(ny)]),
        ("wall", [(idx(i, 0), idx(i + 1, 0)) for i in range(nx)]),
        ("top", [(idx(i + 1, ny), idx(i, ny)) for i in range(nx)]),
    ]:
        out.append(f"MARKER_TAG= {name}")
        out.append(f"MARKER_ELEMS= {len(lines)}")
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def option(name: str, default: float) -> float:
    return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1].startswith("-"):
        raise SystemExit(__doc__)
    write(
        sys.argv[1],
        int(option("--nx", 90)),
        int(option("--ny", 60)),
        option("--angle", 10.0),
        option("--length", 1.5),
        option("--height", 1.0),
        option("--corner", 0.5),
    )
