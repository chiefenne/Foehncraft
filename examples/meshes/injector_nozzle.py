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

- the sac and the hole: the lines run along the wall and the rows are the
  wall normals, across to the axis (hole), to the axis and the inlet (the
  fan at the rounded edge) and to the inlet (the face of the plate), so
  the cells at the wall are orthogonal where the sheet of vapour starts;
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


def plate_block(d_in, d_out, length, radius, scale, sac, reach):
    """Wall points and their opposite points of the sac and the hole of a
    plate: the face from the sac wall to the edge, the rounded edge, the
    hole. Returns [(wall, opposite, marker of the wall edge before)]."""
    n = lambda k: max(2, round(k * scale))
    r_in, r_out = 0.5 * d_in, 0.5 * d_out
    slope = (r_out - r_in) / length
    # the arc turns from the plate (tangent radial) to the hole wall (its slope)
    turn = 0.5 * math.pi + math.atan(slope)
    xc = radius
    # the centre above the hole wall by the radius, measured along its normal
    yc = r_in + slope * xc + radius * math.hypot(1.0, slope)
    corner = math.atan2(yc, xc + reach)  # the ray from the centre to the corner of inlet and axis
    arc = [turn * i / n(20) for i in range(n(20) + 1)]
    pts = []
    first = radius * turn / n(20)
    # the face of the plate, from the sac wall down to the edge
    face = geometric(sac - yc, first, n(24))[::-1]
    for y in running(sac, [-h for h in face])[:-1]:
        pts.append(((0.0, y), (-reach, y), "sac"))
    # the rounded edge: rays from its centre, one of them into the corner
    k = min(range(1, len(arc) - 1), key=lambda i: abs(arc[i] - corner))
    arc[k] = corner
    for i in range(1, k):
        arc[i] = corner * i / k
    for i in range(k + 1, len(arc) - 1):
        arc[i] = corner + (turn - corner) * (i - k) / (len(arc) - 1 - k)
    for phi in arc:
        c, s = math.cos(phi), math.sin(phi)
        wall = (xc - radius * c, yc - radius * s)
        if phi < corner:
            opposite = (-reach, yc - (xc + reach) * math.tan(phi))
        elif phi == corner:
            opposite = (-reach, 0.0)
        else:
            opposite = (xc - yc / math.tan(phi), 0.0)
        pts.append((wall, opposite, "sac" if phi == 0.0 else "hole"))
    # the hole wall, the rows normal to it at its start and upright at the exit
    (x0, _), (a0, _), _ = pts[-1]
    xs = running(x0, two_sided(length - x0, first, 1.5 * first, n(120)))
    for x in xs[1:]:
        f = (x - x0) / (length - x0)
        pts.append(((x, r_in + slope * x), (x + (a0 - x0) * (1.0 - f), 0.0), "hole"))
    return pts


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
    foot = []
    for i, (a, b) in enumerate(wall):
        p, q = wall[max(i - 1, 0)], wall[min(i + 1, m - 1)]
        tilt = max(-1.0, min(1.0, (q[1] - p[1]) / max(q[0] - p[0], 1e-12)))
        foot.append(a + 0.7 * tilt * b)
    foot[0], foot[-1] = wall[0][0], wall[-1][0]
    for _ in range(60 * max(1, round(scale))):
        foot = [foot[0]] + [0.25 * (foot[i - 1] + 2.0 * foot[i] + foot[i + 1]) for i in range(1, m - 1)] + [foot[-1]]
    for i in range(1, m - 1):  # never closer than a third of the wall spacing
        foot[i] = max(foot[i], foot[i - 1] + 0.33 * (wall[i][0] - wall[i - 1][0]))
    edge = x[narrow] - r_min
    return [(w, (f, 0.0), "sac" if w[0] < edge else "hole") for w, f in zip(wall, foot)]


def write(path, block, axial_inlet, rows, first, chamber, chamber_length, scale):
    n = lambda k: max(2, round(k * scale))
    ny = n(rows)
    pts, elems = [], []
    marks = {k: [] for k in ("inlet", "outlet", "sac", "hole", "chamber", "axis")}

    def add(p):
        pts.append(p)
        return len(pts) - 1

    # block 1: j from the wall (0) to the opposite side (ny); the outlet end
    # is the exit of the hole
    grid = []
    for (wx, wy), (ox, oy), _ in block:
        d = math.hypot(ox - wx, oy - wy)
        eta = [min(1.0, h / d) for h in running(0.0, geometric(d, first, ny))]
        eta[-1] = 1.0
        grid.append([add((wx + e * (ox - wx), wy + e * (oy - wy))) for e in eta])
    m = len(grid) - 1
    for i in range(m):
        for j in range(ny):
            elems.append((grid[i][j + 1], grid[i + 1][j + 1], grid[i + 1][j], grid[i][j]))
        marks[block[i + 1][2]].append((grid[i + 1][0], grid[i][0]))
        a, b = block[i][1], block[i + 1][1]
        side = "inlet" if (a[0] == b[0] and a[0] < 0.0 and not axial_inlet) else "axis"
        marks[side].append((grid[i][ny], grid[i + 1][ny]))
    if axial_inlet:  # a profile: the first column is the inlet
        marks["inlet"] += [(grid[0][j], grid[0][j + 1]) for j in range(ny)]
    else:  # a plate: the first column is the outer wall of the sac
        marks["sac"] += [(grid[0][j], grid[0][j + 1]) for j in range(ny)]
    # block 2: the chamber behind the hole, the rows of the exit
    (xe, re), _, _ = block[-1]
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
    print(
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
        write(sys.argv[1], block, True, option("--rows", 40), first, 8.0 * size, 25.0 * size, scale)
        return
    d_in, d_out = option("--diameter-in", base["d_in"]), option("--diameter-out", base["d_out"])
    length, radius = option("--length", base["length"]), option("--radius", base["radius"])
    first = option("--first", base["first"]) / scale
    sac = option("--sac", 4.0 * d_in)
    # a short chamber: the vortex of the start holds the pressure at the exit
    # down until it has left
    block = plate_block(d_in, d_out, length, radius, scale, sac, sac)
    write(sys.argv[1], block, False, option("--rows", 40), first, sac, option("--chamber", 4.0 * d_in), scale)


if __name__ == "__main__":
    main()
