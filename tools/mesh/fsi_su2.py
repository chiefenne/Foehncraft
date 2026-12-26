#!/usr/bin/env python3
"""The 2D meshes of the cases with an elastic structure in a flow (stage MS6).

    python3 tools/mesh/fsi_su2.py

writes SU2 meshes (quadrilaterals, one plane; the solver extrudes them into
one cell layer, ``mesh.thickness``) next to the case files:

- ``examples/cases/flow/fsi_flag.su2``: the channel with the cylinder and
  the elastic flag of Turek & Hron 2006 (*Fluid-Structure Interaction*,
  LNCSE 53): 2.5 m x 0.41 m, the cylinder of radius 0.05 m at (0.2, 0.2),
  the flag 0.35 m x 0.02 m from the cylinder to (0.6, 0.2). An O-grid
  around the cylinder in a square, blocks along the flag and downstream;
- ``examples/cases/flow/fsi_reed_valve.su2``: the section of a reed valve:
  a port in a plate, the reed over it, clamped on the left, and the
  chamber above, open on the right.

Every block is a transfinite interpolation of its four edges; blocks that
share an edge take the same points on it, and equal points are one node.
"""

from __future__ import annotations

import math
from pathlib import Path

Point = tuple[float, float]


def graded(a: float, b: float, n: int, first: float, last: float) -> list[float]:
    """n intervals from a to b whose sizes go smoothly (in the logarithm)
    from about `first` to about `last`."""
    w = [math.log(first) + (math.log(last) - math.log(first)) * (i + 0.5) / n for i in range(n)]
    s = [math.exp(x) for x in w]
    f = (b - a) / sum(s)
    x = [a]
    for v in s:
        x.append(x[-1] + f * v)
    x[-1] = b
    return x


def cells_for(length: float, first: float, last: float) -> int:
    """The number of intervals of `graded` that gives sizes close to the
    wanted ones."""
    if abs(first - last) < 1e-12 * first:
        return max(1, round(length / first))
    mean = (last - first) / math.log(last / first)
    return max(1, round(length / mean))


def line(a: Point, b: Point, t: list[float]) -> list[Point]:
    """The points a + t (b - a)."""
    return [(a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])) for s in t]


def unit(n: int, first: float, last: float) -> list[float]:
    """`graded` on [0, 1] with relative sizes."""
    return graded(0.0, 1.0, n, first, last)


class Mesh2D:
    """Quadrilaterals with shared nodes and named boundaries."""

    def __init__(self, tolerance: float) -> None:
        self.tol = tolerance
        self.points: list[Point] = []
        self.index: dict[tuple[int, int], int] = {}
        self.quads: list[tuple[int, int, int, int]] = []

    def node(self, p: Point) -> int:
        """The node at p (one node per place)."""
        i, j = round(p[0] / self.tol), round(p[1] / self.tol)
        for di in (0, -1, 1):
            for dj in (0, -1, 1):
                k = self.index.get((i + di, j + dj))
                if k is not None:
                    return k
        self.index[(i, j)] = len(self.points)
        self.points.append(p)
        return len(self.points) - 1

    def block(
        self, south: list[Point], north: list[Point], west: list[Point], east: list[Point]
    ) -> None:
        """A block between its four edges (south and north from west to
        east, west and east from south to north), by transfinite
        interpolation."""
        m, n = len(south) - 1, len(west) - 1
        assert len(north) == m + 1 and len(east) == n + 1, "edges do not match"
        ids = [[0] * (n + 1) for _ in range(m + 1)]
        for i in range(m + 1):
            for j in range(n + 1):
                # the parameters from the arc length of the edges
                s = _share(south, i) * (1 - j / n) + _share(north, i) * j / n
                t = _share(west, j) * (1 - i / m) + _share(east, j) * i / m
                p = tuple(
                    (1 - t) * south[i][k]
                    + t * north[i][k]
                    + (1 - s) * west[j][k]
                    + s * east[j][k]
                    - (1 - s) * (1 - t) * south[0][k]
                    - s * (1 - t) * south[m][k]
                    - (1 - s) * t * north[0][k]
                    - s * t * north[m][k]
                    for k in (0, 1)
                )
                ids[i][j] = self.node((p[0], p[1]))
        for i in range(m):
            for j in range(n):
                q = (ids[i][j], ids[i + 1][j], ids[i + 1][j + 1], ids[i][j + 1])
                area = sum(
                    self.points[q[a]][0] * self.points[q[(a + 1) % 4]][1]
                    - self.points[q[(a + 1) % 4]][0] * self.points[q[a]][1]
                    for a in range(4)
                )
                assert area > 0, "a cell is turned over"
                self.quads.append(q)

    def boundary_edges(self) -> list[tuple[int, int]]:
        """The edges of one cell only."""
        seen: dict[tuple[int, int], tuple[int, int] | None] = {}
        for q in self.quads:
            for a in range(4):
                e = (q[a], q[(a + 1) % 4])
                k = (min(e), max(e))
                seen[k] = None if k in seen else e
        return [e for e in seen.values() if e is not None]

    def write(self, path: Path, name_of, head: str) -> None:
        """Writes the SU2 file; `name_of(x, y)` names the boundary with
        the edge middle (x, y)."""
        marks: dict[str, list[tuple[int, int]]] = {}
        for a, b in self.boundary_edges():
            pa, pb = self.points[a], self.points[b]
            marks.setdefault(name_of((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2), []).append((a, b))
        out = [f"% {head}", "% written by tools/mesh/fsi_su2.py", "NDIME= 2"]
        out.append(f"NELEM= {len(self.quads)}")
        out += [f"9 {a} {b} {c} {d}" for a, b, c, d in self.quads]
        out.append(f"NPOIN= {len(self.points)}")
        out += [f"{x:.10g} {y:.10g}" for x, y in self.points]
        out.append(f"NMARK= {len(marks)}")
        for name in sorted(marks):
            out.append(f"MARKER_TAG= {name}")
            out.append(f"MARKER_ELEMS= {len(marks[name])}")
            out += [f"3 {a} {b}" for a, b in marks[name]]
        path.write_text("\n".join(out) + "\n")
        print(f"{path}: {len(self.quads)} cells, {len(self.points)} nodes, {sorted(marks)}")


def _share(edge: list[Point], i: int) -> float:
    lengths = [math.dist(edge[k], edge[k + 1]) for k in range(len(edge) - 1)]
    return sum(lengths[:i]) / sum(lengths)


def flag(path: Path, h: float = 1.5) -> None:
    """The channel with cylinder and flag; `h` scales every cell size."""
    c, r = 0.2, 0.05
    y0, y1, y2, y3 = 0.0, 0.1, 0.3, 0.41
    x0, x1, x2, x3, x4 = 0.0, 0.1, 0.3, 0.6, 2.5
    yl, yu = 0.19, 0.21
    fine, mid, wall = 0.0022 * h, 0.0090 * h, 0.0060 * h
    m = Mesh2D(1e-9)
    root = math.asin(0.01 / r)
    n_diag = cells_for(0.0914, fine, mid)
    n_near = cells_for(yl - y1, mid, fine)
    n_side = 2 * round(0.1 / mid)
    n_tail = cells_for(x3 - x2, 0.0070 * h, fine)
    n_wake = cells_for(x4 - x3, fine, 0.06 * h)
    n_tip = max(4, round((yu - yl) / (1.6 * fine)))
    n_in = round((x1 - x0) / mid)
    n_strip = cells_for(y1 - y0, wall, mid)

    def circle(a: float, b: float, n: int, t: list[float] | None = None) -> list[Point]:
        t = t or [i / n for i in range(n + 1)]
        return [(c + r * math.cos(a + s * (b - a)), c + r * math.sin(a + s * (b - a))) for s in t]

    out = unit(n_diag, fine, mid)
    d = math.pi / 4
    sw, se, ne, nw = (x1, y1), (x2, y1), (x2, y2), (x1, y2)
    on = {
        k: (c + r * math.cos(a), c + r * math.sin(a))
        for k, a in (("sw", -3 * d), ("se", -d), ("ne", d), ("nw", 3 * d))
    }
    low_root = (c + r * math.cos(root), yl)
    top_root = (c + r * math.cos(root), yu)
    even = [i / n_side for i in range(n_side + 1)]
    # the O-grid: below, left, above the cylinder
    m.block(
        line(sw, se, even),
        circle(-3 * d, -d, n_side),
        line(sw, on["sw"], [1 - t for t in reversed(out)]),
        line(se, on["se"], [1 - t for t in reversed(out)]),
    )
    m.block(
        line(sw, on["sw"], [1 - t for t in reversed(out)]),
        line(nw, on["nw"], [1 - t for t in reversed(out)]),
        line(sw, nw, even),
        circle(-3 * d, -5 * d, n_side),
    )
    m.block(
        circle(3 * d, d, n_side),
        line(nw, ne, even),
        line(on["nw"], nw, out),
        line(on["ne"], ne, out),
    )
    # and the two wedges between the diagonals and the flag
    near = unit(n_near, mid, fine)
    m.block(
        line(on["se"], se, out),
        line(low_root, (x2, yl), out),
        circle(-d, -root, n_near, near),
        line(se, (x2, yl), near),
    )
    far = unit(n_near, fine, mid)
    m.block(
        line(top_root, (x2, yu), out),
        line(on["ne"], ne, out),
        circle(root, d, n_near, far),
        line((x2, yu), ne, far),
    )
    # the rest is a grid of lines
    xi, xb = graded(x0, x1, n_in, 1.0, 1.0), [x1 + (x2 - x1) * t for t in even]
    xf = graded(x2, x3, n_tail, 0.0070 * h, fine)
    xw = graded(x3, x4, n_wake, fine, 0.06 * h)
    ys = graded(y0, y1, n_strip, wall, mid)
    yt = graded(y2, y3, n_strip, mid, wall)
    yb = [y1 + (y2 - y1) * t for t in even]
    yn = [y1 + (yl - y1) * t for t in near]
    yf = [yu + (y2 - yu) * t for t in far]
    tip = graded(yl, yu, n_tip, 1.0, 1.0)

    def lines(xs: list[float], ys: list[float]) -> None:
        m.block(
            [(x, ys[0]) for x in xs],
            [(x, ys[-1]) for x in xs],
            [(xs[0], y) for y in ys],
            [(xs[-1], y) for y in ys],
        )

    for ys_ in (ys, yb, yt):
        lines(xi, ys_)
    for xs in (xb, xf, xw):
        lines(xs, ys)
        lines(xs, yt)
    for xs in (xf, xw):
        lines(xs, yn)
        lines(xs, yf)
    lines(xw, tip)

    def name(x: float, y: float) -> str:
        if x < 1e-9:
            return "inlet"
        if x > x4 - 1e-9:
            return "outlet"
        if y < 1e-9 or y > y3 - 1e-9:
            return "walls"
        return "cylinder" if math.hypot(x - c, y - c) < r + 1e-6 else "flag"

    m.write(path, name, "channel with a cylinder and an elastic flag (Turek & Hron 2006)")


def reed(path: Path) -> None:
    """The section of a reed valve (m)."""
    mm = 1e-3
    gap, thick = 0.2 * mm, 0.2 * mm
    tip, port = 30 * mm, (20 * mm, 26 * mm)
    right, bottom, top = 50 * mm, -12 * mm, 14 * mm
    g, f = 0.05 * mm, 0.12 * mm
    xs = [
        graded(0.0, port[0], cells_for(port[0], 1.0 * mm, f), 1.0 * mm, f),
        _middle(port[0], port[1], f, 0.35 * mm),
        _middle(port[1], tip, f, 0.25 * mm),
        graded(tip, right, cells_for(right - tip, f, 1.0 * mm), f, 1.0 * mm),
    ]
    below = graded(bottom, 0.0, cells_for(-bottom, 0.8 * mm, f), 0.8 * mm, f)
    in_gap = graded(0.0, gap, round(gap / g), 1.0, 1.0)
    side = graded(gap, gap + thick, 4, 1.0, 1.0)
    above = graded(gap + thick, top, cells_for(top - gap - thick, g, 0.7 * mm), g, 0.7 * mm)
    m = Mesh2D(1e-10)

    def lines(x: list[float], y: list[float]) -> None:
        m.block(
            [(v, y[0]) for v in x],
            [(v, y[-1]) for v in x],
            [(x[0], v) for v in y],
            [(x[-1], v) for v in y],
        )

    lines(xs[1], below)
    for x in xs:
        lines(x, in_gap)
        lines(x, above)
    lines(xs[3], side)

    def name(x: float, y: float) -> str:
        e = 1e-9
        if y < bottom + e:
            return "inlet"
        if x > right - e:
            return "outlet"
        if x < tip + e and gap - e < y < gap + thick + e and x > e:
            return "reed"
        if x < e:
            return "clamp"
        if y > top - e:
            return "top"
        return "seat" if y > -e else "port"

    m.write(path, name, "section of a reed valve: port, reed, chamber")


def _middle(a: float, b: float, end: float, mid: float) -> list[float]:
    c = 0.5 * (a + b)
    n = cells_for(c - a, end, mid)
    x = graded(a, c, n, end, mid)
    return x + [a + b - v for v in reversed(x[:-1])]


def main() -> None:
    """Writes both meshes."""
    flow = Path(__file__).resolve().parents[2] / "examples" / "cases" / "flow"
    flag(flow / "fsi_flag.su2")
    reed(flow / "fsi_reed_valve.su2")


if __name__ == "__main__":
    main()
