"""Structured quadrilateral mesh of a round converging nozzle that exhausts
into still air, as an SU2 file for a wedge (step 33, stage AS9, check V10):
the half plane y >= 0, y the radius, revolved by `[mesh] wedge`.

    python3 examples/meshes/round_jet.py OUT.su2 [--cells N] [--length X] [--exit D]

The nozzle, -1.5 D <= x <= 0: a cosine contraction from the radius D (area
ratio 4, Mach 0.147) to the exit radius D/2, with zero slope at both ends:
the gas leaves it along the axis at Mach 1. The lip has no thickness.

The box, 0 <= x <= 16 D, 0 <= y <= 8 D: square cells of D/N up to x = X
(default 4 D) and y = 1.25 D, growing geometrically from there on. The exit
nodes of the nozzle are nodes of the box: one conformal mesh.

--cells N   cells across one exit diameter (even, default 40)
--length X  end of the fine cells in exit diameters (default 4): the Mach
            disk stands near 0.67 sqrt(p0/pa) D and must lie well inside
--exit D    exit diameter in metres (default 0.01)

Markers: nozzle_inlet, nozzle_wall, ambient_left (x = 0 outside the
nozzle), ambient_top (y = 8 D), outlet (x = 16 D), axis (disappears in the
wedge).
"""

import argparse
import math

LENGTH_NOZZLE, LENGTH_BOX, HEIGHT_BOX, HEIGHT_FINE = 1.5, 16.0, 8.0, 1.25


def growing(start: float, end: float, first: float, count: int) -> list[float]:
    """The nodes after `start` up to `end`: `count` cells in a geometric
    series whose first cell has the size `first`."""
    low, high = 1.0 + 1e-9, 2.0
    for _ in range(200):
        q = 0.5 * (low + high)
        if first * (q**count - 1.0) / (q - 1.0) > end - start:
            high = q
        else:
            low = q
    nodes = [start + first * (q ** (k + 1) - 1.0) / (q - 1.0) for k in range(count)]
    nodes[-1] = end
    return nodes


def radius(x: float) -> float:
    """The nozzle's radius over the exit diameter, x over the diameter."""
    s = (x + LENGTH_NOZZLE) / LENGTH_NOZZLE
    return 0.5 + 0.25 * (1.0 + math.cos(math.pi * s))


def write(path: str, n: int, length: float, exit_diameter: float) -> None:
    h = 1.0 / n
    fine_x, fine_y = round(length * n), round(HEIGHT_FINE * n)
    xs = [i * h for i in range(fine_x + 1)] + growing(length, LENGTH_BOX, h, round(1.5 * n))
    ys = [j * h for j in range(fine_y + 1)] + growing(HEIGHT_FINE, HEIGHT_BOX, h, round(1.1 * n))
    nx, ny, core = len(xs) - 1, len(ys) - 1, n // 2
    points = [(x, y) for x in xs for y in ys]
    nozzle_cells = round(0.75 * n)  # twice as long as high at the exit
    base = len(points)
    for i in range(nozzle_cells):
        x = -LENGTH_NOZZLE + LENGTH_NOZZLE * i / nozzle_cells
        points += [(x, radius(x) * j / core) for j in range(core + 1)]

    def box(i: int, j: int) -> int:
        return i * (ny + 1) + j

    def nozzle(i: int, j: int) -> int:
        return box(0, j) if i == nozzle_cells else base + i * (core + 1) + j

    cells = [
        (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1))
        for at, ni, nj in ((box, nx, ny), (nozzle, nozzle_cells, core))
        for i in range(ni)
        for j in range(nj)
    ]
    markers = {
        "nozzle_inlet": [(nozzle(0, j + 1), nozzle(0, j)) for j in range(core)],
        "nozzle_wall": [(nozzle(i + 1, core), nozzle(i, core)) for i in range(nozzle_cells)],
        "ambient_left": [(box(0, j + 1), box(0, j)) for j in range(core, ny)],
        "ambient_top": [(box(i + 1, ny), box(i, ny)) for i in range(nx)],
        "outlet": [(box(nx, j), box(nx, j + 1)) for j in range(ny)],
        "axis": [(nozzle(i, 0), nozzle(i + 1, 0)) for i in range(nozzle_cells)]
        + [(box(i, 0), box(i + 1, 0)) for i in range(nx)],
    }
    with open(path, "w", encoding="ascii") as f:
        f.write(f"NDIME= 2\nNELEM= {len(cells)}\n")
        for e, corners in enumerate(cells):
            f.write("9 " + " ".join(map(str, corners)) + f" {e}\n")
        f.write(f"NPOIN= {len(points)}\n")
        for k, (x, y) in enumerate(points):
            f.write(f"{x * exit_diameter!r} {y * exit_diameter!r} {k}\n")
        f.write(f"NMARK= {len(markers)}\n")
        for name, edges in markers.items():
            f.write(f"MARKER_TAG= {name}\nMARKER_ELEMS= {len(edges)}\n")
            f.writelines(f"3 {a} {b}\n" for a, b in edges)
    print(f"{path}: {len(cells)} cells, {len(points)} nodes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("out")
    parser.add_argument("--cells", type=int, default=40)
    parser.add_argument("--length", type=float, default=4.0)
    parser.add_argument("--exit", type=float, default=0.01)
    a = parser.parse_args()
    if a.cells < 4 or a.cells % 2 or not 1.0 <= a.length < 12.0 or a.exit <= 0.0:
        parser.error("--cells is even and >= 4, --length from 1 to 12, --exit > 0")
    write(a.out, a.cells, a.length, a.exit)
