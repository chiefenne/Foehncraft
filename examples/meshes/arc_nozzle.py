"""Structured quadrilateral mesh of a plane circular-arc nozzle as an SU2
file (fog track C10, the wet-steam nozzles).

    python3 examples/meshes/arc_nozzle.py OUT.su2 [--throat H] [--radius R]
        [--radius-in R1] [--height HE] [--length L] [--nx N] [--ny M]
        [--half-angle DEG] [--upstream L1]

The walls are circular arcs through the throat: with the throat height H
(full height, m) the half height is

    h(x) = H/2 + R - sqrt(R^2 - x^2)

downstream of the throat (x >= 0, radius R) and the same with R1 upstream
(x < 0, default R1 = R), up to the half height HE/2 of the inlet and
outlet; beyond that the walls are straight. The nozzle is L long and the
throat sits in its middle, x = 0, unless the straight parts at the two
ends would be negative; then the arcs end at the inlet and outlet. With
`--half-angle DEG` the arc downstream of the throat goes over into a
straight wall at that angle to the axis, up to the outlet (a Laval nozzle
with a constant opening angle), and `--upstream L1` puts the inlet L1
before the throat, the rest of L behind it. The
mesh is the upper half: the axis y = 0 is a symmetry line. Cells are
uniform in x and in y/h(x). Markers: inlet, outlet, wall, axis; the case
file takes `thickness` for the one layer in z.

The steam nozzle of the ITSM rig (University of Stuttgart) after the
geometry of Barschdorff (1971), as published in Int. J. Turbomach.
Propuls. Power 8 (2023) 40 (open access): L = 550 mm, inlet and outlet
180 mm high, throat 60 mm, wall radius 584 mm:

    python3 examples/meshes/arc_nozzle.py examples/meshes/arc_nozzle_barschdorff.su2 \\
        --throat 0.06 --radius 0.584 --height 0.18 --length 0.55 --nx 160 --ny 10   (committed)

The nozzle of the n-heptane case (fog track C11), after the opening half
angle of 3.19 degrees that Ogunronbi, Sepehri, Chen and Wyslouzil (2018),
J. Chem. Phys. 148, 144312, give for theirs; the throat height follows from
their density ratio at 7 cm (see the case file):

    python3 examples/meshes/arc_nozzle.py examples/meshes/heptane_nozzle.su2 \\
        --throat 0.0085 --radius 0.05 --height 0.024 --half-angle 3.19 \\
        --upstream 0.025 --length 0.1 --nx 200 --ny 6   (committed)
"""

import math
import sys


def half_height(x: float, throat: float, radius: float, radius_in: float, height: float,
                angle: float = 0.0) -> float:
    r = radius if x >= 0.0 else radius_in
    if x > 0.0 and angle > 0.0:
        # the arc to the point where its slope is that of the straight wall
        xa = min(x, r * math.sin(angle))
        return 0.5 * throat + r - math.sqrt(r * r - xa * xa) + (x - xa) * math.tan(angle)
    top = 0.5 * height
    # where the arc reaches the inlet/outlet height
    rise = top - 0.5 * throat
    xa = math.sqrt(max(r * r - (r - rise) ** 2, 0.0))
    ax = min(abs(x), xa)
    return 0.5 * throat + r - math.sqrt(r * r - ax * ax)


def write(path: str, throat: float, radius: float, radius_in: float, height: float,
          length: float, nx: int, ny: int, angle: float = 0.0,
          upstream: float | None = None) -> None:
    x0 = -0.5 * length if upstream is None else -upstream
    xs = [x0 + length * i / nx for i in range(nx + 1)]
    hs = [half_height(x, throat, radius, radius_in, height, angle) for x in xs]
    pts = [(x, h * j / ny) for x, h in zip(xs, hs) for j in range(ny + 1)]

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
        ("inlet", [(idx(0, j), idx(0, j + 1)) for j in range(ny)]),
        ("outlet", [(idx(nx, j + 1), idx(nx, j)) for j in range(ny)]),
        ("wall", [(idx(i, ny), idx(i + 1, ny)) for i in range(nx)]),
        ("axis", [(idx(i + 1, 0), idx(i, 0)) for i in range(nx)]),
    ]:
        out.append(f"MARKER_TAG= {name}")
        out.append(f"MARKER_ELEMS= {len(lines)}")
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def option(name: str, default: float) -> float:
    return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


if __name__ == "__main__":
    r = option("--radius", 0.584)
    write(
        sys.argv[1],
        option("--throat", 0.06),
        r,
        option("--radius-in", r),
        option("--height", 0.18),
        option("--length", 0.55),
        int(option("--nx", 220)),
        int(option("--ny", 18)),
        math.radians(option("--half-angle", 0.0)),
        option("--upstream", 0.0) or None,
    )
