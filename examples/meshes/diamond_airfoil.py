"""Structured quadrilateral mesh round a diamond airfoil (a double wedge)
in a rectangular box, as an SU2 file (step 33, stage AS10a).

    python3 examples/meshes/diamond_airfoil.py OUT.su2 [--thickness T] [--cells N]

The airfoil lies on 0 <= x <= 1 (chord 1 m), symmetric about y = 0, with
its largest thickness T (default 0.1) at half the chord: half angles of
atan(T) in front and behind. The box: -1 <= x <= 2.5, -1.5 <= y <= 1.5.
The mesh has one block above and one below y = 0, which share the nodes of
y = 0 ahead of and behind the airfoil. The lines are vertical; N cells
(default 80) along the chord, growing towards the ends of the box, and
0.6 N rows on each side, growing from 0.6/N at the airfoil.

Markers: upper_front, upper_back, lower_front, lower_back (the four faces),
far_left, far_right, far_top, far_bottom.
"""

import argparse
import math

FRONT, BACK, HEIGHT = -1.0, 2.5, 1.5


def growing(start, end, first, n):
    """n + 1 points from `start` to `end` with cells that grow geometrically from `first`."""
    length = abs(end - start)
    lo, hi = 1.0, 2.0
    for _ in range(100):
        g = 0.5 * (lo + hi)
        total = first * n if g == 1.0 else first * (g**n - 1.0) / (g - 1.0)
        lo, hi = (g, hi) if total < length else (lo, g)
    sign = math.copysign(1.0, end - start)
    points, x, h = [start], 0.0, first
    for _ in range(n):
        x += h
        h *= lo
        points.append(start + sign * length * min(x / length, 1.0))
    points[-1] = end
    return points


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("out")
    a.add_argument("--thickness", type=float, default=0.1)
    a.add_argument("--cells", type=int, default=80)
    a = a.parse_args()
    n = a.cells + a.cells % 2
    h = 1.0 / n
    front = growing(0.0, FRONT, h, round(0.5 * n))[::-1]
    back = growing(1.0, BACK, h, round(0.75 * n))
    xs = front + [i * h for i in range(1, n)] + back
    rows = round(0.6 * n)
    levels = [y / HEIGHT for y in growing(0.0, HEIGHT, 0.6 * h, rows)]
    nose, tail = len(front) - 1, len(front) - 1 + n

    def surface(x):
        return a.thickness * max(0.0, 0.5 - abs(x - 0.5)) if 0.0 < x < 1.0 else 0.0

    points, index = [], {}

    def node(i, j, side):
        """Node of the line i, row j (0: the airfoil or y = 0), on the upper (1) or lower (-1) side."""
        key = (i, j, side) if j > 0 or nose < i < tail else (i, 0, 0)
        if key not in index:
            y0 = surface(xs[i])
            index[key] = len(points)
            points.append((xs[i], side * (y0 + (HEIGHT - y0) * levels[j])))
        return index[key]

    cells = []
    for side in (1, -1):
        for i in range(len(xs) - 1):
            for j in range(rows):
                q = [node(i, j, side), node(i + 1, j, side), node(i + 1, j + 1, side), node(i, j + 1, side)]
                cells.append(q if side == 1 else q[::-1])
    last = len(xs) - 1
    markers = {
        **{
            f"{side}_{part}": [(node(i, 0, s), node(i + 1, 0, s)) for i in face]
            for side, s in (("upper", 1), ("lower", -1))
            for part, face in (("front", range(nose, nose + n // 2)), ("back", range(nose + n // 2, tail)))
        },
        "far_left": [(node(0, j, s), node(0, j + 1, s)) for s in (1, -1) for j in range(rows)],
        "far_right": [(node(last, j, s), node(last, j + 1, s)) for s in (1, -1) for j in range(rows)],
        "far_top": [(node(i, rows, 1), node(i + 1, rows, 1)) for i in range(last)],
        "far_bottom": [(node(i, rows, -1), node(i + 1, rows, -1)) for i in range(last)],
    }
    with open(a.out, "w", encoding="ascii") as f:
        f.write(f"NDIME= 2\nNELEM= {len(cells)}\n")
        for k, q in enumerate(cells):
            f.write("9 " + " ".join(str(v) for v in q) + f" {k}\n")
        f.write(f"NPOIN= {len(points)}\n")
        for k, (x, y) in enumerate(points):
            f.write(f"{x:.10g} {y:.10g} {k}\n")
        f.write(f"NMARK= {len(markers)}\n")
        for name, edges in markers.items():
            f.write(f"MARKER_TAG= {name}\nMARKER_ELEMS= {len(edges)}\n")
            for p, q in edges:
                f.write(f"3 {p} {q}\n")
    print(f"{a.out}: {len(cells)} cells, {len(points)} nodes")


if __name__ == "__main__":
    main()
