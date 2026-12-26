"""Structured quadrilateral mesh of a round afterburner with its nozzle and
the air behind it, as an SU2 file for a wedge: the half plane y >= 0, y the
radius, revolved by `[mesh] wedge`.

    python3 examples/meshes/afterburner.py OUT.su2 [--cells N]

Jet pipe, -2.40 m <= x <= -0.55 m, radius 0.40 m. In it two fuel
rings on the radii 0.17 and 0.31 m (x -1.95 to -1.91 m, wedge-shaped, 10 mm
thick at the back, where the fuel leaves) and behind them two flame-holder
rings on the radii 0.13 and 0.27 m, V gutters open to the back (x -1.65 to
-1.57 m, 10 mm thick in front, 40 mm at the back): the fuel passes the
gutters on one side, so that their wakes are not too rich to burn. Converging-diverging nozzle, -0.55 <= x <= 0: cosine contraction to
the throat at x = -0.30 m (radius 0.28 m), cosine expansion to the exit
(radius 0.364 m, 1.69 times the area of the throat). Box: 0 <= x <= 6 m, 0 <= y <= 3 m.

--cells N   cells across the pipe radius (default 80)
--throat R  radius of the throat (default 0.28 m); the exit keeps its ratio of
            the areas. An engine closes its nozzle when the afterburner is
            off: 0.2275 m lets the same air through at 1000 K as 0.28 m with
            the flame.

Markers: exhaust (x = -2.40), fuel, fuel_ring, gutter, pipe (pipe and nozzle
wall), ambient_left, ambient_top, outlet, axis (disappears in the wedge).
"""

import argparse
import math

X_IN, X_RING, X_RING_END, X_GUTTER, X_GUTTER_END = -2.40, -1.95, -1.91, -1.65, -1.57
X_PIPE_END, X_THROAT, X_EXIT, X_BOX, Y_BOX = -0.55, -0.30, 0.0, 6.0, 3.0
R_PIPE, R_THROAT, R_EXIT = 0.40, 0.28, 0.364
RINGS, GUTTERS, W_RING, W_GUTTER = (0.17, 0.31), (0.13, 0.27), 0.010, 0.040


def growing(start, end, first, n):
    """n + 1 points from start to end, cells growing geometrically from `first`."""
    length, lo, hi = end - start, 0.8, 2.0
    for _ in range(100):
        g = 0.5 * (lo + hi)
        total = first * n if abs(g - 1.0) < 1e-12 else first * (g**n - 1.0) / (g - 1.0)
        lo, hi = (g, hi) if total < length else (lo, g)
    x, h, out = 0.0, first, [start]
    for _ in range(n):
        x += h
        h *= lo
        out.append(start + x)
    out[-1] = end
    return out


def uniform(a, b, n):
    return [a + (b - a) * i / n for i in range(n + 1)]


def wall(x):
    """The radius of the pipe and the nozzle."""
    if x <= X_PIPE_END:
        return R_PIPE
    if x <= X_THROAT:
        s = (x - X_PIPE_END) / (X_THROAT - X_PIPE_END)
        return R_THROAT + (R_PIPE - R_THROAT) * 0.5 * (1.0 + math.cos(math.pi * s))
    s = (x - X_THROAT) / (X_EXIT - X_THROAT)
    return R_EXIT - (R_EXIT - R_THROAT) * 0.5 * (1.0 + math.cos(math.pi * s))


def gap(x):
    """The width of the band between the two lines that split at a ring."""
    if x <= X_RING:
        return 0.0
    if x <= X_RING_END:
        return W_RING * (x - X_RING) / (X_RING_END - X_RING)
    if x <= X_GUTTER:
        return W_RING
    if x <= X_GUTTER_END:
        return W_RING + (W_GUTTER - W_RING) * (x - X_GUTTER) / (X_GUTTER_END - X_GUTTER)
    return W_GUTTER


def centre(x, k):
    """The radius of the middle of the band of the ring k."""
    if x <= X_RING_END:
        return RINGS[k]
    if x >= X_GUTTER:
        return GUTTERS[k]
    s = (x - X_RING_END) / (X_GUTTER - X_RING_END)
    return GUTTERS[k] + (RINGS[k] - GUTTERS[k]) * 0.5 * (1.0 + math.cos(math.pi * s))


def main():
    global R_THROAT, R_EXIT
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out")
    p.add_argument("--cells", type=int, default=80)
    p.add_argument("--throat", type=float, default=R_THROAT)
    a = p.parse_args()
    R_EXIT *= a.throat / R_THROAT
    R_THROAT = a.throat
    f = a.cells / 80.0
    count = lambda n: max(2, round(n * f))
    h = R_PIPE / a.cells
    # the lines across the flow
    xs = uniform(X_IN, X_RING, count(50))
    ring0 = len(xs) - 1
    xs += uniform(X_RING, X_RING_END, count(10))[1:]
    ring1 = len(xs) - 1
    xs += uniform(X_RING_END, X_GUTTER, count(48))[1:]
    gutter0 = len(xs) - 1
    xs += uniform(X_GUTTER, X_GUTTER_END, count(16))[1:]
    gutter1 = len(xs) - 1
    xs += uniform(X_GUTTER_END, X_PIPE_END, count(140))[1:]
    xs += uniform(X_PIPE_END, X_EXIT, count(80))[1:]
    lip = len(xs) - 1
    xs += growing(X_EXIT, X_BOX, 1.4 * h, count(300))[1:]
    last = len(xs) - 1

    # the rows of the gas between the rings, and of the bands behind a ring and behind a gutter
    rows = [count(22), count(20), count(22)]
    band = {"ring": count(4), "gutter": count(12)}
    outside = count(70)
    index, points, cells, edges = {}, [], [], {}

    def node(key, x, y):
        if key not in index:
            index[key] = len(points)
            points.append((x, y))
        return index[key]

    def lines(i):
        """The radii that bound the three streams at the line i."""
        s = wall(xs[i]) / R_PIPE if i <= lip else R_EXIT / R_PIPE
        w = 0.5 * gap(xs[i])
        r1, r2 = centre(xs[i], 0), centre(xs[i], 1)
        return [(0.0, s * (r1 - w)), (s * (r1 + w), s * (r2 - w)), (s * (r2 + w), s * R_PIPE)]

    def stream(i, k, j):
        """Node j of the stream k at the line i; its first and last row may be shared with the next one."""
        lo, hi = lines(i)[k]
        # one point where the band has no width: the lower stream owns it
        if j == 0 and k > 0 and i <= ring0:
            return stream(i, k - 1, rows[k - 1])
        return node((i, k, j), xs[i], lo + (hi - lo) * j / rows[k])

    def middle(i, k, j, n):
        """Node j of n of the band above the stream k."""
        if j == 0:
            return stream(i, k, rows[k])
        if j == n:
            return stream(i, k + 1, 0)
        lo, hi = lines(i)[k][1], lines(i)[k + 1][0]
        return node((i, "band", k, j), xs[i], lo + (hi - lo) * j / n)

    ys = growing(R_EXIT, Y_BOX, 1.1 * h, outside)

    def outer(i, j):
        return stream(i, 2, rows[2]) if j == 0 else node((i, "out", j), xs[i], ys[j])

    def block(at, i0, i1, n):
        for i in range(i0, i1):
            for j in range(n):
                cells.append((at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)))

    def mark(name, p, q):
        edges.setdefault(name, []).append((p, q))

    for k in range(3):
        block(lambda i, j, k=k: stream(i, k, j), 0, last, rows[k])
        for j in range(rows[k]):
            mark("exhaust", stream(0, k, j), stream(0, k, j + 1))
            mark("outlet", stream(last, k, j), stream(last, k, j + 1))
    for k in range(2):
        n = band["ring"]
        block(lambda i, j, k=k, n=n: middle(i, k, j, n), ring1, gutter0, n)
        for j in range(n):
            mark("fuel", middle(ring1, k, j, n), middle(ring1, k, j + 1, n))
            mark("gutter", middle(gutter0, k, j, n), middle(gutter0, k, j + 1, n))
        n = band["gutter"]
        block(lambda i, j, k=k, n=n: middle(i, k, j, n), gutter1, last, n)
        for j in range(n):
            mark("gutter", middle(gutter1, k, j, n), middle(gutter1, k, j + 1, n))
            mark("outlet", middle(last, k, j, n), middle(last, k, j + 1, n))
        for name, i0, i1 in (("fuel_ring", ring0, ring1), ("gutter", gutter0, gutter1)):
            for i in range(i0, i1):
                mark(name, stream(i, k, rows[k]), stream(i + 1, k, rows[k]))
                mark(name, stream(i, k + 1, 0), stream(i + 1, k + 1, 0))
    block(outer, lip, last, outside)
    for j in range(outside):
        mark("ambient_left", outer(lip, j), outer(lip, j + 1))
        mark("outlet", outer(last, j), outer(last, j + 1))
    for i in range(last):
        mark("axis", stream(i, 0, 0), stream(i + 1, 0, 0))
        if i < lip:
            mark("pipe", stream(i, 2, rows[2]), stream(i + 1, 2, rows[2]))
        else:
            mark("ambient_top", outer(i, outside), outer(i + 1, outside))

    with open(a.out, "w", encoding="ascii") as out:
        out.write(f"NDIME= 2\nNELEM= {len(cells)}\n")
        out.writelines(f"9 {a} {b} {c} {d} {i}\n" for i, (a, b, c, d) in enumerate(cells))
        out.write(f"NPOIN= {len(points)}\n")
        out.writelines(f"{x:.10g} {y:.10g} {i}\n" for i, (x, y) in enumerate(points))
        out.write(f"NMARK= {len(edges)}\n")
        for name, pairs in edges.items():
            out.write(f"MARKER_TAG= {name}\nMARKER_ELEMS= {len(pairs)}\n")
            out.writelines(f"3 {p} {q}\n" for p, q in pairs)
    print(f"{a.out}: {len(cells)} cells, {len(points)} nodes")


if __name__ == "__main__":
    main()
