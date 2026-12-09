"""Structured quadrilateral mesh of the transonic diffuser of Bogar, Sajben
& Kroutil (1983) as an SU2 file (step 33, stage AS8, check V4).

    python3 examples/meshes/sajben.py OUT.su2 [--dx L] [--ny M] [--first H]

The diffuser is a plane channel with a flat lower wall and a contoured
upper wall: 1.4114 throat heights high at the inlet, the throat of
h* = 1.7322 in (44.0 mm) at x = 0, 1.5 throat heights at the exit. The
domain runs from x/h* = −4.04 to 8.65, as in the NASA NPARC Alliance
Validation Archive ("Transonic Diffuser", Sajben diffuser,
https://www.grc.nasa.gov/www/wind/valid/transdif/transdif.html), whose upper
wall points (`upper.pts`, inches, 81 points) are the table `UPPER` below;
the lower wall is y = 0. The archive is a work of the United States
government; its measured wall pressures are not in the repository (A10 of
the step page). Between the points the wall is the monotone cubic of
Fritsch & Carlson (1980), so it has no wiggles.

`--dx` is the largest cell length along the channel (default 2.8 mm;
shorter cells where the upper wall is curved, see `along`: 364 cells over
the length with the defaults), `--ny` the intervals from wall to wall
(default 80, even), `--first` the height of the first cell at both walls
at the throat in metres (default 5e-6: y⁺ between 0.2 and 4 along the
upper wall, mean 2, for the automatic wall treatment of k-ω SST). The
distribution across is geometric from both walls to the middle, the same
fraction of the local height at every x; the lines across are vertical
up to half the height and meet the upper wall at a right angle. Markers: inlet, outlet, top
(the contoured wall), bottom (the flat wall). The case file takes
`thickness` for the one layer in z:

    python3 examples/meshes/sajben.py examples/meshes/sajben.su2
"""

import sys

INCH = 0.0254  # m
THROAT = 1.7322 * INCH  # h*, m

# The upper wall of the archive (x, y) in inches.
UPPER = [
    (-6.99809, 2.44483), (-6.49822, 2.44483), (-5.99836, 2.44483), (-5.49850, 2.44483),
    (-4.99863, 2.44483), (-4.49877, 2.44483), (-3.99891, 2.39567), (-3.50047, 2.21847),
    (-3.00771, 2.03931), (-2.52776, 1.90947), (-2.06913, 1.82813), (-1.63982, 1.78116),
    (-1.24571, 1.75551), (-0.88973, 1.74219), (-0.57187, 1.73573), (-0.28975, 1.73299),
    (-0.03940, 1.73221), (0.18394, 1.73252), (0.38519, 1.73364), (0.56895, 1.73539),
    (0.73925, 1.73767), (0.89946, 1.74042), (1.05228, 1.74360), (1.19977, 1.74720),
    (1.34350, 1.75123), (1.48463, 1.75571), (1.62398, 1.76064), (1.76212, 1.76603),
    (1.89946, 1.77191), (2.03627, 1.77829), (2.17273, 1.78518), (2.30897, 1.79258),
    (2.44507, 1.80051), (2.58108, 1.80896), (2.71703, 1.81795), (2.85295, 1.82748),
    (2.98884, 1.83755), (3.12472, 1.84815), (3.26059, 1.85928), (3.39646, 1.87094),
    (3.53232, 1.88312), (3.66818, 1.89582), (3.80404, 1.90902), (3.93990, 1.92271),
    (4.07576, 1.93688), (4.21162, 1.95151), (4.34748, 1.96658), (4.48334, 1.98207),
    (4.61920, 1.99796), (4.75506, 2.01424), (4.89092, 2.03086), (5.02678, 2.04780),
    (5.16264, 2.06504), (5.29849, 2.08255), (5.43435, 2.10028), (5.57021, 2.11821),
    (5.70607, 2.13630), (5.84193, 2.15452), (5.97935, 2.17303), (6.12305, 2.19245),
    (6.28084, 2.21377), (6.46214, 2.23819), (6.67576, 2.26675), (6.92815, 2.29997),
    (7.22256, 2.33767), (7.55898, 2.37888), (7.93479, 2.42187), (8.34561, 2.46437),
    (8.78618, 2.50386), (9.25111, 2.53791), (9.73530, 2.56465), (10.23433, 2.58307),
    (10.74448, 2.59345), (11.26278, 2.59753), (11.78694, 2.59828), (12.31524, 2.59830),
    (12.84639, 2.59830), (13.37947, 2.59830), (13.91376, 2.59830), (14.44864, 2.59830),
    (14.98353, 2.59830),
]


def slopes(xs: list[float], ys: list[float]) -> list[float]:
    """The slopes of the monotone cubic of Fritsch & Carlson (1980): the
    harmonic mean of the neighbouring secants, zero at an extremum."""
    n = len(xs)
    d = [(ys[i + 1] - ys[i]) / (xs[i + 1] - xs[i]) for i in range(n - 1)]
    m = [d[0]] + [0.0] * (n - 2) + [d[-1]]
    for i in range(1, n - 1):
        if d[i - 1] * d[i] > 0.0:
            h0, h1 = xs[i] - xs[i - 1], xs[i + 1] - xs[i]
            w0, w1 = 2.0 * h1 + h0, h1 + 2.0 * h0
            m[i] = (w0 + w1) / (w0 / d[i - 1] + w1 / d[i])
    return m


def wall(x: float, xs: list[float], ys: list[float], m: list[float]) -> float:
    """The height of the upper wall at x (the units of the table)."""
    i = 0
    while i < len(xs) - 2 and x > xs[i + 1]:
        i += 1
    h = xs[i + 1] - xs[i]
    t = min(max((x - xs[i]) / h, 0.0), 1.0)
    return (
        (2 * t**3 - 3 * t**2 + 1) * ys[i]
        + (t**3 - 2 * t**2 + t) * h * m[i]
        + (-2 * t**3 + 3 * t**2) * ys[i + 1]
        + (t**3 - t**2) * h * m[i + 1]
    )


def slope(x: float, xs: list[float], ys: list[float], m: list[float]) -> float:
    """dy/dx of the upper wall at x (a central difference of the cubic)."""
    e = 1e-7
    return (wall(x + e, xs, ys, m) - wall(x - e, xs, ys, m)) / (2.0 * e)


def point(x: float, e: float, xs: list[float], ys: list[float], m: list[float]) -> tuple[float, float]:
    """The point at the fraction `e` of the height above the station x:
    on the vertical line up to half the height, then bent so that the top
    tenth runs along the normal of the upper wall at x. Thin cells along
    the sloping upper wall then have their neighbours along the wall, not
    a slope times their length above or below it (a skewness of many cell
    heights)."""
    h = wall(x, xs, ys, m)
    d = slope(x, xs, ys, m)
    c = (1.0 + d * d) ** 0.5
    s = (1.0 - e) * h  # the distance below the upper wall
    vx, vy = x, e * h
    nx, ny = x + s * d / c, h - s / c
    t = min(max((e - 0.5) / 0.4, 0.0), 1.0)
    w = t * t * (3.0 - 2.0 * t)
    return vx + w * (nx - vx), vy + w * (ny - vy)


def curvature(x: float, xs: list[float], ys: list[float], m: list[float]) -> float:
    """|κ| of the upper wall at x."""
    e = 2e-5
    a, b, c = (wall(x + k * e, xs, ys, m) for k in (-1.0, 0.0, 1.0))
    d2 = (a - 2.0 * b + c) / (e * e)
    d1 = (c - a) / (2.0 * e)
    return abs(d2) / (1.0 + d1 * d1) ** 1.5


def along(dx: float, first: float, xs: list[float], ys: list[float], m: list[float]) -> list[float]:
    """The stations along the channel: cells of at most `dx`, shorter
    where the upper wall is curved. A row of thin cells along a wall of
    the curvature κ bends by about κ Δx²/4 between the centres of two
    cells of the length Δx; the faces between the wall cells are then
    skewed by that much, and with skews of the order of the cell height
    the first iterations diverge (step page section 9.13). The lengths
    1/max(1/dx, √(κ/first)) keep the skew below a quarter of the first
    cell height `first`; they are smoothed over ±3 mm, and the stations
    spread so that each cell holds the same share of their inverse."""
    n = 20000
    grid = [xs[0] + (xs[-1] - xs[0]) * i / n for i in range(n + 1)]
    dens = [max(1.0 / dx, (curvature(x, xs, ys, m) / first) ** 0.5) for x in grid]
    half = max(1, round(0.003 / ((xs[-1] - xs[0]) / n)))
    # a running maximum, then a running mean, over ±3 mm
    peak = [max(dens[max(0, i - half) : i + half + 1]) for i in range(n + 1)]
    smooth = [sum(peak[max(0, i - half) : i + half + 1]) / len(peak[max(0, i - half) : i + half + 1]) for i in range(n + 1)]
    total = [0.0]
    for i in range(n):
        total.append(total[-1] + 0.5 * (smooth[i] + smooth[i + 1]) * (grid[i + 1] - grid[i]))
    cells = max(1, round(total[-1]))
    out, k = [], 0
    for c in range(cells + 1):
        target = total[-1] * c / cells
        while k < n - 1 and total[k + 1] < target:
            k += 1
        f = (target - total[k]) / (total[k + 1] - total[k])
        out.append(grid[k] + f * (grid[k + 1] - grid[k]))
    out[0], out[-1] = xs[0], xs[-1]
    return out


def across(ny: int, first: float) -> list[float]:
    """Fractions 0 … 1 of the height from wall to wall: geometric from both
    walls with the first cell `first` (a fraction of the height)."""
    half = ny // 2
    lo, hi = 1.0, 2.0
    # the ratio r with first (r^half − 1)/(r − 1) = ½
    total = lambda r: first * (r**half - 1.0) / (r - 1.0)
    while total(hi) < 0.5:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if total(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    r = 0.5 * (lo + hi)
    eta = [0.0]
    for j in range(half):
        eta.append(eta[-1] + first * r**j)
    eta = [e * 0.5 / eta[-1] for e in eta]
    return eta + [1.0 - e for e in reversed(eta[:-1])]


def write(path: str, dx: float, ny: int, first: float) -> None:
    if ny % 2:
        sys.exit("--ny must be even")
    xs = [p[0] * INCH for p in UPPER]
    ys = [p[1] * INCH for p in UPPER]
    m = slopes(xs, ys)
    stations = along(dx, first, xs, ys, m)
    nx = len(stations) - 1
    eta = across(ny, first / THROAT)
    pts = [point(x, e, xs, ys, m) for x in stations for e in eta]

    def idx(i: int, j: int) -> int:
        return i * (ny + 1) + j

    out = ["NDIME= 2", f"NELEM= {nx * ny}"]
    e = 0
    for i in range(nx):
        for j in range(ny):
            out.append(f"9 {idx(i, j)} {idx(i + 1, j)} {idx(i + 1, j + 1)} {idx(i, j + 1)} {e}")
            e += 1
    out.append(f"NPOIN= {len(pts)}")
    out += [f"{x:.10g} {y:.10g} {k}" for k, (x, y) in enumerate(pts)]
    out.append("NMARK= 4")
    for name, lines in [
        ("inlet", [(idx(0, j), idx(0, j + 1)) for j in range(ny)]),
        ("outlet", [(idx(nx, j + 1), idx(nx, j)) for j in range(ny)]),
        ("top", [(idx(i, ny), idx(i + 1, ny)) for i in range(nx)]),
        ("bottom", [(idx(i + 1, 0), idx(i, 0)) for i in range(nx)]),
    ]:
        out.append(f"MARKER_TAG= {name}")
        out.append(f"MARKER_ELEMS= {len(lines)}")
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def option(name: str, default: float) -> float:
    return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


if __name__ == "__main__":
    write(
        sys.argv[1],
        option("--dx", 2.8e-3),
        int(option("--ny", 80)),
        option("--first", 5e-6),
    )
