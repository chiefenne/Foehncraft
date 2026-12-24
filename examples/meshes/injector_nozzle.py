"""Structured quadrilateral mesh of an injector nozzle hole between its
sac and the chamber as an SU2 file (step 36, stage CV4, checks V10 to V12).

    python3 examples/meshes/injector_nozzle.py OUT.su2 --preset winklhofer
    python3 examples/meshes/injector_nozzle.py OUT.su2 --preset spray-c
    python3 examples/meshes/injector_nozzle.py OUT.su2 --profile RADIUS.csv
    python3 examples/meshes/injector_nozzle.py OUT.su2 --diameter-in D1 --diameter-out D2
        --length L --radius R

x runs along the hole, 0 at the plate (or, with `--profile`, as in the
file), y is the distance from the axis, in metres. Only the half above
the axis is meshed: `[mesh] wedge` revolves it for a round hole,
`[mesh] thickness` gives a plane channel its depth. Three blocks:

- the sac and the hole: the lines run along the wall, the rows across from
  the wall to the axis. The sac of a plate is a quarter circle about the
  inlet of the hole, its outer arc is the inlet. The rows are arcs there,
  turn upright round the rounded edge and stand upright in the hole; they
  meet the wall and the axis at right angles (rows slanted towards the
  axis let runs diverge in the sac);
- the chamber behind the hole, up to the edge of the exit, with the same
  rows;
- the chamber above the exit edge.

Markers: `inlet`, `outlet`, `sac` (the plate or the sac wall upstream of
the edge), `hole` (the rounded edge and the hole wall), `chamber` (the
back of the plate and the outer chamber wall) and `axis`. The faces
between the first two blocks are the exit of the hole: a plane of
interior faces normal to x, which `[[output.nozzle]] exit` takes as
`{ point, normal }`.

Presets:

- `winklhofer`: the throttle U of Winklhofer, Kull, Kelz and Morozov (2001,
  ILASS-Europe, Zurich): a plane channel 301 µm high at the inlet and
  284 µm at the outlet, 1 mm long, inlet edges rounded with 20 µm, 300 µm
  deep (the depth is the `thickness` of the case);
- `spray-c`: a round hole of the size of the cavitating ECN nozzle
  "Spray C" 210037: 186 µm at the inlet, 205 µm at the exit, 1 mm long,
  edge radius 40 µm (rounded numbers read from the axisymmetric wire frame
  on the ECN page; the hole opens towards the exit);
- `spray-a`: a round hole of the size of the ECN nozzle "Spray A" 210675:
  convergent, 89.4 µm at the exit, k factor 1.3 (102 µm at the inlet), 1 mm
  long, inlet radius 25 µm (the table of the ECN nozzle geometry page).

`--profile` takes the measured wall itself: a CSV file with a header line,
then the axial distance and the radius in millimetres, from the sac to
the exit, as the "wire frame hole and sac radius vs x" files of the ECN
pages (https://ecn.sandia.gov, Spray C and Spray D nozzle geometry). The
page states no licence for them, so neither the files nor meshes made of
them belong in the repository; `--from X` starts the mesh at x (mm).

`--first H` is the height of the first cell at the wall (m), `--rows N` the
rows from the wall to the axis, `--scale S` multiplies the cells in each
direction.
"""

import csv
import math
import sys

UM = 1.0e-6
PRESETS = {
    # inlet and exit size, length, edge radius, first cell
    "winklhofer": dict(d_in=301.0 * UM, d_out=284.0 * UM, length=1.0e-3, radius=20.0 * UM, first=1.0 * UM),
    "spray-c": dict(d_in=186.0 * UM, d_out=205.0 * UM, length=1.0e-3, radius=40.0 * UM, first=0.5 * UM),
    "spray-a": dict(d_in=102.4 * UM, d_out=89.4 * UM, length=1.0e-3, radius=25.0 * UM, first=0.3 * UM),
}


def geometric(total: float, first: float, n: int) -> list[float]:
    """n intervals summing to `total`, the first about `first`, growing (or
    shrinking) by a constant factor."""
    if first * n >= total:
        return [total / n] * n
    lo, hi = 1.0 + 1e-12, 10.0
    for _ in range(200):
        q = 0.5 * (lo + hi)
        if first * (q**n - 1.0) / (q - 1.0) < total:
            lo = q
        else:
            hi = q
    q = 0.5 * (lo + hi)
    h = [first * q**k for k in range(n)]
    s = sum(h)
    return [x * total / s for x in h]


def two_sided(total: float, a: float, b: float, n: int) -> list[float]:
    """n intervals summing to `total` with first interval about `a` and last
    about `b`: the sizes grow by one factor from each end to a common
    middle size."""
    lo, hi = max(a, b), 100.0 * max(a, b, total / n)
    size = lambda k, m: min(m, a * 1.15**k, b * 1.15 ** (n - 1 - k))
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if sum(size(k, m) for k in range(n)) < total:
            lo = m
        else:
            hi = m
    h = [size(k, 0.5 * (lo + hi)) for k in range(n)]
    s = sum(h)
    return [x * total / s for x in h]


def running(start: float, steps: list[float]) -> list[float]:
    out = [start]
    for h in steps:
        out.append(out[-1] + h)
    return out


def feet(wall, foot):
    """Smooths the points on the axis along the rows, keeps the first and
    the last and keeps them in order, never closer than a third of the wall
    spacing."""
    m = len(foot)
    for _ in range(60):
        foot = [foot[0]] + [0.25 * (foot[i - 1] + 2.0 * foot[i] + foot[i + 1]) for i in range(1, m - 1)] + [foot[-1]]
    for i in range(1, m - 1):
        foot[i] = max(foot[i], foot[i - 1] + 0.33 * abs(wall[i][0] - wall[i - 1][0]))
    return foot


def plate_block(d_in, d_out, length, radius, scale, sac):
    """The rows of the sac and the hole of a plate: the face of the plate
    from the radius `sac` down to the edge, the rounded edge, the hole.
    Returns [(wall point, normal there, x on the axis, marker of the wall
    edge before)]."""
    n = lambda k: max(2, round(k * scale))
    r_in, r_out = 0.5 * d_in, 0.5 * d_out
    slope = (r_out - r_in) / length
    # the arc turns from the plate (tangent radial) to the hole wall (its slope)
    turn = 0.5 * math.pi + math.atan(slope)
    xc = radius
    # the centre above the hole wall by the radius, measured along its normal
    yc = r_in + slope * xc + radius * math.hypot(1.0, slope)
    arc = [turn * i / n(20) for i in range(n(20) + 1)]
    first = radius * turn / n(20)
    wall, normal, foot, mark = [], [], [], []

    def row(w, d, x, name):
        wall.append(w), normal.append(d), foot.append(x), mark.append(name)

    # the face of the plate: arcs about the inlet of the hole
    for y in running(sac, [-h for h in geometric(sac - yc, first, n(30))[::-1]])[:-1]:
        row((0.0, y), (-1.0, 0.0), -y, "sac")
    # the rounded edge
    x0 = xc - radius * math.cos(turn)
    for phi in arc:
        c, t = math.cos(phi), math.sin(phi)
        x = -yc + (x0 + yc) * phi / turn
        row((xc - radius * c, yc - radius * t), (-c, -t), x, "sac" if phi == 0.0 else "hole")
    # the hole wall, the rows upright at the exit
    for x in running(x0, two_sided(length - x0, first, 1.5 * first, n(120)))[1:]:
        f = (length - x) / (length - x0)
        row((x, r_in + slope * x), (-math.cos(turn) * f, -1.0), x, "hole")
    return list(zip(wall, normal, feet(wall, foot), mark))


def profile_block(path, scale, start):
    """Wall and opposite points from a measured profile r(x): the wall by
    arc length with the size of the hole's radius, the rows from the wall
    to the axis, the steeper the wall the further upstream."""
    rows = [(float(a) * 1e-3, float(b) * 1e-3) for a, b in list(csv.reader(open(path)))[1:]]
    # the last value of an ECN file is the edge of the exit on the chamber side
    while rows[-1][1] > 1.03 * rows[-6][1]:
        rows.pop()
    # smooth the measuring noise (a few tenths of a micrometre) and the step
    # of the voxels: three passes of 1-2-1
    x = [a for a, _ in rows]
    r = [b for _, b in rows]
    for _ in range(3):
        r = [r[0]] + [0.25 * (r[i - 1] + 2.0 * r[i] + r[i + 1]) for i in range(1, len(r) - 1)] + [r[-1]]
    x0 = max(start, x[0])

    def at(s):
        for i in range(len(x) - 1):
            if s <= x[i + 1] or i == len(x) - 2:
                f = (s - x[i]) / (x[i + 1] - x[i])
                return r[i] + f * (r[i + 1] - r[i])
        return r[-1]

    narrow = min(range(len(r)), key=lambda i: r[i])
    r_min = r[narrow]
    # the wall by its length: cells of r_min/60 at the edge, r_min/12 in the
    # hole, growing into the sac
    fine = r_min / 30.0 / scale
    ds = (x[-1] - x0) / 4000.0
    s, wall, travelled, last = x0, [(x0, at(x0))], 0.0, (x0, at(x0))
    while s < x[-1] - 0.5 * ds:
        s = min(s + ds, x[-1])
        p = (s, at(s))
        travelled += math.hypot(p[0] - last[0], p[1] - last[1])
        last = p
        away = max(0.0, abs(s - x[narrow]) - r_min)
        size = fine * (1.0 + (4.0 if s < x[narrow] else 2.0) * min(away / (2.0 * r_min), 1.0))
        size = min(size, fine * (1.0 + 0.4 * (x[-1] - s) / fine * 0.2 + 0.5))
        if travelled >= size:
            wall.append(p)
            travelled = 0.0
    if math.hypot(wall[-1][0] - x[-1], wall[-1][1] - r[-1]) > 0.3 * fine:
        wall.append((x[-1], r[-1]))
    else:
        wall[-1] = (x[-1], r[-1])
    # the axis points: along the wall normal, limited, then smoothed and monotone
    m = len(wall)
    lean = [0.0] * m
    for i in range(1, m - 1):  # upright at the inlet and at the exit
        p, q = wall[i - 1], wall[i + 1]
        lean[i] = max(-1.0, min(1.0, (q[1] - p[1]) / max(q[0] - p[0], 1e-12)))
    for _ in range(60 * max(1, round(scale))):
        lean = [0.0] + [0.25 * (lean[i - 1] + 2.0 * lean[i] + lean[i + 1]) for i in range(1, m - 1)] + [0.0]
    foot = feet(wall, [a + 0.6 * t * b for (a, b), t in zip(wall, lean)])
    edge = x[narrow] - r_min
    return [(w, (t, -1.0), f, "sac" if w[0] < edge else "hole") for w, t, f in zip(wall, lean, foot)]


def across(w, d, foot, first, ny):
    """The points of a row from the wall point w, along the normal d, to the
    axis at x = foot: a cubic curve that meets both at right angles, its
    points by arc length with the first cell at the wall."""
    a = (foot, 0.0)
    reach = 0.39 * math.dist(w, a)  # (a quarter circle has 0.3905 of its chord)
    size = math.hypot(*d)
    b = (w[0] + reach * d[0] / size, w[1] + reach * d[1] / size)
    c = (foot, reach)
    n = 400
    curve = []
    for k in range(n + 1):
        t = k / n
        z = ((1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3)
        curve.append(tuple(sum(q * v[i] for q, v in zip(z, (w, b, c, a))) for i in (0, 1)))
    along = running(0.0, [math.dist(p, q) for p, q in zip(curve, curve[1:])])
    out, k = [w], 0
    for h in running(0.0, geometric(along[-1], first, ny))[1:-1]:
        while along[k + 1] < h:
            k += 1
        f = (h - along[k]) / (along[k + 1] - along[k])
        out.append(tuple(curve[k][i] + f * (curve[k + 1][i] - curve[k][i]) for i in (0, 1)))
    return out + [a]


def slant(pts, elems):
    """The largest angle (degrees) between a face and the normal plane of
    the line through the centres of its two cells."""
    edges, worst = {}, (0.0, None)
    centre = [tuple(sum(pts[k][i] for k in e) / 4.0 for i in (0, 1)) for e in elems]
    for c, e in enumerate(elems):
        for k in range(4):
            key = frozenset((e[k - 1], e[k]))
            if key not in edges:
                edges[key] = c
                continue
            p, q = (pts[v] for v in key)
            u, v = (q[1] - p[1], p[0] - q[0]), tuple(x - y for x, y in zip(centre[c], centre[edges[key]]))
            cos = abs(u[0] * v[0] + u[1] * v[1]) / (math.hypot(*u) * math.hypot(*v))
            worst = max(worst, (math.degrees(math.acos(min(1.0, cos))), p))
    return worst


def write(path, block, rows, first, chamber, chamber_length, scale):
    n = lambda k: max(2, round(k * scale))
    ny = n(rows)
    pts, elems = [], []
    marks = {k: [] for k in ("inlet", "outlet", "sac", "hole", "chamber", "axis")}

    def add(p):
        pts.append(p)
        return len(pts) - 1

    # block 1: j from the wall (0) to the axis (ny); the first row is the
    # inlet, the last one the exit of the hole
    grid = [[add(p) for p in across(w, d, foot, first, ny)] for w, d, foot, _ in block]
    m = len(grid) - 1
    for i in range(m):
        for j in range(ny):
            elems.append((grid[i][j + 1], grid[i + 1][j + 1], grid[i + 1][j], grid[i][j]))
        marks[block[i + 1][3]].append((grid[i + 1][0], grid[i][0]))
        marks["axis"].append((grid[i][ny], grid[i + 1][ny]))
    marks["inlet"] += [(grid[0][j], grid[0][j + 1]) for j in range(ny)]
    # block 2: the chamber behind the hole, the rows of the exit
    xe, re = block[-1][0]
    dx = block[-1][0][0] - block[-2][0][0]
    xs = running(xe, geometric(chamber_length, dx, n(60)))
    core = [grid[m]]
    for x in xs[1:]:
        core.append([add((x, pts[p][1])) for p in grid[m]])
    for i in range(len(xs) - 1):
        for j in range(ny):
            elems.append((core[i][j + 1], core[i + 1][j + 1], core[i + 1][j], core[i][j]))
        marks["axis"].append((core[i][ny], core[i + 1][ny]))
    # block 3: the chamber above the exit edge
    nu = n(36)
    ys = running(re, geometric(chamber - re, 2.0 * first, nu))
    upper = [[c[0]] + [add((x, y)) for y in ys[1:]] for c, x in zip(core, xs)]
    for i in range(len(xs) - 1):
        for j in range(nu):
            elems.append((upper[i][j], upper[i + 1][j], upper[i + 1][j + 1], upper[i][j + 1]))
        marks["chamber"].append((upper[i + 1][nu], upper[i][nu]))
    marks["chamber"] += [(upper[0][j + 1], upper[0][j]) for j in range(nu)]
    marks["outlet"] += [(core[-1][j + 1], core[-1][j]) for j in range(ny)]
    marks["outlet"] += [(upper[-1][j], upper[-1][j + 1]) for j in range(nu)]
    # every cell must turn the same way with a positive area
    for e in elems:
        q = [pts[k] for k in e]
        for k in range(4):
            a, b, c = q[k - 1], q[k], q[(k + 1) % 4]
            turn = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
            if turn <= 0.0:
                raise SystemExit(f"a cell at x = {b[0]:.6g} m, y = {b[1]:.6g} m is folded")
    out = ["NDIME= 2", f"NELEM= {len(elems)}"]
    out += [f"9 {a} {b} {c} {d} {k}" for k, (a, b, c, d) in enumerate(elems)]
    out.append(f"NPOIN= {len(pts)}")
    out += [f"{x:.9g} {y:.9g} {k}" for k, (x, y) in enumerate(pts)]
    out.append(f"NMARK= {len(marks)}")
    for name, lines in marks.items():
        out.append(f"MARKER_TAG= {name}")
        out.append(f"MARKER_ELEMS= {len(lines)}")
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")
    angle, at = slant(pts, elems)
    print(
        f"largest slant of a face {angle:.0f} degrees at x = {at[0]:.3g} m, y = {at[1]:.3g} m\n"
        f"{len(elems)} cells; exit at x = {xe:.6g} m, half height or radius {re:.6g} m; "
        f"first cell {first:.3g} m"
    )


def option(name, default):
    return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


def text(name):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else None


def main():
    scale = option("--scale", 1.0)
    base = PRESETS[text("--preset") or "winklhofer"]
    if text("--profile"):
        block = profile_block(text("--profile"), scale, option("--from", -1.75) * 1e-3)
        size = block[-1][0][1]
        first = option("--first", 0.5 * UM) / scale
        write(sys.argv[1], block, option("--rows", 40), first, 8.0 * size, 25.0 * size, scale)
        return
    d_in, d_out = option("--diameter-in", base["d_in"]), option("--diameter-out", base["d_out"])
    length, radius = option("--length", base["length"]), option("--radius", base["radius"])
    first = option("--first", base["first"]) / scale
    sac = option("--sac", 4.0 * d_in)
    # a short chamber: the vortex of the start holds the pressure at the exit
    # down until it has left
    block = plate_block(d_in, d_out, length, radius, scale, sac)
    write(sys.argv[1], block, option("--rows", 40), first, sac, option("--chamber", 4.0 * d_in), scale)


if __name__ == "__main__":
    main()
