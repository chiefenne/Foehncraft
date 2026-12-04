"""Structured quadrilateral mesh of a plane converging-diverging nozzle
as an SU2 file (step 33, stage AS3, check V3).

    python3 examples/meshes/nozzle.py OUT.su2 [--nx N] [--ny M] [--throat H]

The area law is the parabola of the textbook nozzle (Anderson 1995,
Computational Fluid Dynamics, chapter 7): with the throat height H*,

    H(x) = H* (1 + 2.2 (x/l - 1.5)^2),   0 <= x <= 3 l,   l = 0.1 m,

so the nozzle is 0.3 m long and inlet and outlet are 5.95 times as high
as the throat at x = 0.15 m. The mesh is the upper half: the axis y = 0 is
a symmetry line, the wall is y = H(x)/2. `--throat` is H* in metres
(default 0.01), `--nx` the intervals along the nozzle (default 120,
uniform in x), `--ny` the intervals from the axis to the wall (default 1).

With one cell from the axis to the wall and a slender nozzle the flow is
the quasi-one-dimensional one, whose exact solution (the area-Mach
relation and the normal shock) the case is checked against. Slender
matters: at the default throat the wall rises by 0.66 of the length at the
outlet, a single row of cells then holds a cross velocity of some 10 m/s
that the quasi-one-dimensional flow does not have, and its kinetic energy
is missing in the static temperature. The two meshes of the cases:

    python3 examples/meshes/nozzle.py examples/meshes/nozzle_row.su2 --throat 0.001
    python3 examples/meshes/nozzle.py examples/meshes/nozzle_plane.su2 --throat 0.004 --nx 180 --ny 16

With more cells across the flow is two-dimensional and the wall curvature
shows. Markers: inlet, outlet, wall, axis. The case file takes `thickness`
for the one layer in z.
"""

import sys

LENGTH_UNIT = 0.1  # m: the nozzle is three units long


def height(x: float, throat: float) -> float:
    """The full height of the nozzle at x (m)."""
    return throat * (1.0 + 2.2 * (x / LENGTH_UNIT - 1.5) ** 2)


def write(path: str, nx: int, ny: int, throat: float) -> None:
    xs = [3.0 * LENGTH_UNIT * i / nx for i in range(nx + 1)]
    pts = [(x, 0.5 * height(x, throat) * j / ny) for x in xs for j in range(ny + 1)]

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
    write(sys.argv[1], int(option("--nx", 120)), int(option("--ny", 1)), option("--throat", 0.01))
