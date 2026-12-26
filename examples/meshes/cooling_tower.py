"""Hexahedral mesh of one natural-draft cooling tower in the wind, half of it
(y >= 0), as an SU2 file for the cases fog_tower_luenen.toml and
fog_tower_gardanne.toml (fog track C12).

    python3 examples/meshes/cooling_tower.py luenen   OUT.su2 [--fine]
    python3 examples/meshes/cooling_tower.py gardanne OUT.su2 [--fine]

The tower stands at the origin, the wind blows along x, z is the height. In
the plan view a square of half side 2.5 R around the tower holds an O-grid
(a square core and rings, R the radius of the exit); lines of cells go on
from it upstream, downstream and to the side. The plan is the same in every
layer. Below the rim the disc of the exit is left out, and the rings follow
the shell of the tower, from the base radius to the exit radius at the rim. The tower is a closed body: the air it draws in at its base is
not in the model.

Markers: inlet (upstream side), outlet (downstream side), side, top, ground,
symmetry (y = 0), shell, tower_exit (the open top, flow upwards).

--fine: 1.5 times as many cells in every direction.

    python3 examples/meshes/cooling_tower.py luenen --profiles

prints the tables of the case file instead: temperature, water vapour, wind
and turbulence over the height from the sounding, and the reduced pressure of
that air at rest, g ∫ (ρ_ref − ρ) dz, with the density as the solver takes it
(one thermodynamic pressure, that at the rim).
"""

import math
import sys

# height, exit radius, base radius, height of the box, length downstream (m)
TOWERS = {
    "luenen": (109.3, 25.65, 41.0, 500.0, 700.0),
    "gardanne": (120.0, 29.5, 45.0, 800.0, 900.0),
}

# the soundings: height (m), temperature (°C), relative humidity (%), wind
# (m/s), and the thermodynamic pressure p0 of the case (Pa)
SOUNDINGS = {
    "luenen": (
        (
            (0.0, 7.4, 54.0, 5.0),
            (166.0, 6.8, 64.0, 9.0),
            (225.0, 6.3, 67.0, 10.0),
            (411.0, 4.4, 69.0, 14.0),
            (506.0, 3.3, 70.0, 16.0),
        ),
        99450.0,
    ),
    "gardanne": (
        ((0.0, 8.0, 83.0, 4.2), (500.0, 4.9, 93.0, 8.0), (800.0, 3.04, 93.0, 8.0)),
        97300.0,
    ),
}
G, R = 9.81, 8.314462618
M_WATER, M_AIR = 0.018015, 0.028964


def saturation(celsius):
    """Vapour pressure over water (Pa), Buck (1981)."""
    return 611.21 * math.exp(17.502 * celsius / (240.97 + celsius))


def vapour(celsius, humidity, p0):
    """Mass fraction of water vapour in moist air of `humidity` (0 to 1)."""
    e = humidity * saturation(celsius)
    return M_WATER * e / (M_WATER * e + M_AIR * (p0 - e))


def profiles(name, step=25.0):
    rows, p0 = SOUNDINGS[name]
    height, _, _, top, _ = TOWERS[name]

    def at(z, column):
        for a, b in zip(rows, rows[1:]):
            if z <= b[0]:
                break
        w = min((z - a[0]) / (b[0] - a[0]), 1.0)
        return (1 - w) * a[column] + w * b[column]

    def state(z):
        t, rh, wind = (at(z, c) for c in (1, 2, 3))
        y = vapour(t, rh / 100.0, p0)
        rho = p0 / (R * (t + 273.15) * (y / M_WATER + (1 - y) / M_AIR))
        return t + 273.15, y, wind, rho

    rho_ref = state(height)[3]
    zs = [step * i for i in range(int(top / step) + 1)]
    pressure, p, fine = [0.0], 0.0, 50
    for a in zs[:-1]:
        for i in range(fine):
            p += G * (rho_ref - state(a + (i + 0.5) * step / fine)[3]) * step / fine
        pressure.append(p)
    # turbulence of a neutral boundary layer over open country (roughness
    # length 0.3 m): k = u*²/0.3, ω = u*/(0.3 κ z)
    friction = 0.41 * state(height)[2] / math.log(height / 0.3)
    k = friction**2 / 0.3
    columns = {
        "temperature": [f"{state(z)[0]:.3f}" for z in zs],
        "vapour": [f"{state(z)[1]:.6f}" for z in zs],
        "wind": [f"{state(z)[2]:.3f}" for z in zs],
        "pressure": [f"{v:.3f}" for v in pressure],
    }
    print(f"# reference density {rho_ref:.5f} kg/m3, k = {k:.3f} m2/s2,")
    print(f"# omega = {friction / (0.3 * 0.41):.3f}/z 1/s")
    for key, values in columns.items():
        print(f"[tables.{key}]\nx = [{', '.join(f'{z:g}' for z in zs)}]")
        print(f"y = [{', '.join(values)}]")


def spread(a, b, first, growth, largest):
    """Points from a to b: intervals from `first` growing by `growth` up to
    `largest`, scaled to end at b."""
    steps, h, total = [], first, 0.0
    length = abs(b - a)
    while total < length:
        steps.append(h)
        total += h
        h = min(h * growth, largest)
    if len(steps) > 1 and total - length > 0.5 * steps[-1]:
        total -= steps.pop()
    out, x = [], 0.0
    for s in steps:
        x += s * length / total
        out.append(a + math.copysign(x, b - a))
    out[-1] = b
    return out


def build(name, fine):
    height, r_exit, r_base, top, downstream = TOWERS[name]
    f = 1.5 if fine else 1.0
    n = round(9 * f)  # cells of the half side of the square
    rings, inner = round(4 * f), round(3 * f)
    side = 2.5 * r_exit
    core = 0.5 * r_exit
    h = side / n

    points, plan = [], {}

    def point(x, y, ring=None):
        """Node of the plan; `ring` 0 on the shell to 1 on the square."""
        key = (round(x, 6), round(y, 6))
        if key not in plan:
            plan[key] = len(points)
            points.append((x, max(y, 0.0), 1.0 if ring is None else ring))
        return plan[key]

    quads = []  # (four nodes, inside the exit disc)

    # the way round a half square, 4 n + 1 points, from +x over +y to -x
    def half_square(s):
        up = [(s, s * j / n) for j in range(n)]
        over = [(s - s * i / n, s) for i in range(2 * n)]
        down = [(-s, s - s * j / n) for j in range(n + 1)]
        return up + over + down

    # the core of the disc
    for i in range(2 * n):
        for j in range(n):
            c = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
            quads.append(
                ([point(-core + core * a / n, core * b / n, 0.0) for a, b in c], True)
            )
    outer, middle = half_square(side), half_square(core)
    circle = [
        (r_exit * math.cos(math.pi * k / (4 * n)), r_exit * math.sin(math.pi * k / (4 * n)))
        for k in range(4 * n + 1)
    ]
    for start, end, count, inside in ((middle, circle, inner, True), (circle, outer, rings, False)):
        for m in range(count):
            row = []
            for q in (m, m + 1):
                w = q / count
                row.append(
                    [
                        point(
                            (1 - w) * a[0] + w * b[0],
                            (1 - w) * a[1] + w * b[1],
                            0.0 if inside else w,
                        )
                        for a, b in zip(start, end)
                    ]
                )
            for k in range(4 * n):
                quads.append(([row[0][k], row[1][k], row[1][k + 1], row[0][k + 1]], inside))
    # the lines around the square
    xs = [-side + h * i for i in range(2 * n + 1)]
    ys = [h * j for j in range(n + 1)]
    xs = spread(-side, -7.0 * side, 1.15 * h, 1.2, 60.0)[::-1] + xs
    xs += spread(side, downstream, 1.03 * h, 1.03, 20.0 / f)
    ys += spread(side, 6.0 * side, 1.1 * h, 1.15, 50.0)
    for i in range(len(xs) - 1):
        for j in range(len(ys) - 1):
            mx, my = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1])
            if abs(mx) < side and my < side:
                continue
            quads.append(
                (
                    [
                        point(xs[a], ys[b])
                        for a, b in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))
                    ],
                    False,
                )
            )

    # the heights: fine at the rim
    low = spread(height, 0.0, 3.5 / f, 1.18, 14.0 / f)[::-1]
    high = spread(height, height + 200.0, 3.5 / f, 1.04, 7.0 / f)
    high += spread(height + 200.0, top, 7.5 / f, 1.15, 45.0)
    zs = [*low, height, *high]
    rim = len(low)

    # the shell: r² = a² + b (rim - z)² with the smallest radius at the rim
    def shell(z):
        d = max(height - z, 0.0) / height
        return math.sqrt(r_exit**2 + (r_base**2 - r_exit**2) * d * d)

    np = len(points)
    nodes = []
    for z in zs:
        grow = shell(z) - r_exit
        for x, y, w in points:
            s = 1.0 + grow * (1.0 - w) / max(math.hypot(x, y), r_exit)
            nodes.append((x * s, y * s, z))

    cells = []
    marks = {
        k: [] for k in ("inlet", "outlet", "side", "top", "ground", "symmetry", "shell")
    }
    marks["tower_exit"] = []
    seen = {}
    for q, inside in quads:
        for k in range(4):
            e = tuple(sorted((q[k], q[(k + 1) % 4])))
            seen.setdefault(e, []).append(inside)

    def which(a, b):
        (x0, y0, _), (x1, y1, _) = points[a], points[b]
        for value, coordinate, mark in (
            (xs[0], (x0, x1), "inlet"),
            (xs[-1], (x0, x1), "outlet"),
            (ys[-1], (y0, y1), "side"),
            (0.0, (y0, y1), "symmetry"),
        ):
            if all(abs(c - value) < 1e-6 for c in coordinate):
                return mark
        raise ValueError("an open edge inside the plan")

    for q, inside in quads:
        # counter-clockwise seen from above
        area = sum(
            points[q[k]][0] * points[q[(k + 1) % 4]][1]
            - points[q[(k + 1) % 4]][0] * points[q[k]][1]
            for k in range(4)
        )
        if area < 0:
            q = q[::-1]
        for layer in range(len(zs) - 1):
            if inside and layer < rim:
                continue
            lo, hi = layer * np, (layer + 1) * np
            cells.append([lo + p for p in q] + [hi + p for p in q])
            if layer == 0:
                marks["ground"].append([p for p in q])
            if inside and layer == rim:
                marks["tower_exit"].append([lo + p for p in q])
            if layer == len(zs) - 2:
                marks["top"].append([hi + p for p in q])
            for k in range(4):
                a, b = q[k], q[(k + 1) % 4]
                both = seen[tuple(sorted((a, b)))]
                face = [lo + a, lo + b, hi + b, hi + a]
                if len(both) == 1:
                    marks[which(a, b)].append(face)
                elif not inside and layer < rim and any(both):
                    marks["shell"].append(face)
    return nodes, cells, marks


def main():
    names = [a for a in sys.argv[1:] if not a.startswith("--")]
    if "--profiles" in sys.argv and names and names[0] in SOUNDINGS:
        profiles(names[0])
        return
    if len(names) != 2 or names[0] not in TOWERS:
        sys.exit(__doc__)
    nodes, cells, marks = build(names[0], "--fine" in sys.argv)
    with open(names[1], "w", encoding="ascii", newline="\n") as f:
        f.write(f"NDIME= 3\nNELEM= {len(cells)}\n")
        for c in cells:
            f.write("12 " + " ".join(map(str, c)) + "\n")
        f.write(f"NPOIN= {len(nodes)}\n")
        for p in nodes:
            f.write(f"{p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
        f.write(f"NMARK= {len(marks)}\n")
        for mark, faces in marks.items():
            f.write(f"MARKER_TAG= {mark}\nMARKER_ELEMS= {len(faces)}\n")
            for q in faces:
                f.write("9 " + " ".join(map(str, q)) + "\n")
    print(f"{names[1]}: {len(cells)} cells, {len(nodes)} nodes")


if __name__ == "__main__":
    main()
