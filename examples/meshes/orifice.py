"""Structured quadrilateral mesh of a sharp-edged orifice in a flat plate, as
an SU2 file for a wedge or a plane case (step 33, stage AS9, check V17): the
half plane y >= 0, y the radius (or the height over the plane of symmetry).

    python3 examples/meshes/orifice.py OUT.su2 [--cells N] [--plane]

Without --plane the round orifice of Callaghan & Bowden, NACA TN 1947 (1949):
a hole of 0.625 inch in a plate of 1/16 inch between a plenum of 6 inches and
still air. With --plane a slot of 10 mm between two vessels so large (60
half heights) that they count as endless: the flow of Chaplygin's solution.

One grid of straight lines with the plate left out, clustered at the edge of
the hole. The flow leaves the plate at its upstream edge, so the wall of the
hole, 0.2 radii long and shorter for the slot, lies in the dead air behind.

--cells N   cells from the axis to the edge (default 48); the cell at the
            edge has 0.24/N of that length
--plane     the slot instead of the round hole

Markers: inlet, vessel (its side wall), plate, axis, ambient (the left and the
upper side of the still air), outlet.
"""

import argparse
import math

import numpy as np

# Millimetres: radius of the hole, thickness of the plate, radius and length
# of the vessel, height and length of the still air.
ROUND = (7.9375, 1.5875, 76.2, 80.0, 120.0, 240.0)
PLANE = (5.0, 0.25, 300.0, 300.0, 100.0, 200.0)


def stretched(length: float, first: float, growth: float, largest: float) -> np.ndarray:
    """Distances from 0 to `length` whose steps start at `first` and grow up to `largest`."""
    x, step = [0.0], first
    while x[-1] < length:
        x.append(x[-1] + step)
        step = min(step * growth, largest)
    return np.array(x) * length / x[-1]


def lines(plane: bool, n: int) -> tuple[np.ndarray, np.ndarray, int, int, int, int]:
    """x and y of the grid lines (mm), and the indices of the plate's two
    faces in x, of the edge and of the vessel's side wall in y."""
    radius, thick, side, depth, height, reach = PLANE if plane else ROUND
    first, growth, coarse = 0.24 * radius / n, 1.0 + 3.6 / n, 48.0 / n
    # half of the thickness from each face, so that both faces are resolved
    half = stretched(0.5 * thick, first, growth, 0.05 * radius * coarse)
    plate = np.r_[half, thick - half[-2::-1]]
    left = -stretched(depth, first, growth, 0.12 * depth * coarse)[::-1]
    right = thick + stretched(reach, first, growth, 0.02 * reach * coarse)
    x = np.r_[left, plate[1:], right[1:]]
    inside = radius - stretched(radius, first, growth, 0.05 * radius * coarse)[::-1]
    low, high = min(side, height), max(side, height)
    outside = radius + stretched(low - radius, first, growth, 0.12 * low * coarse)
    step = outside[-1] - outside[-2]
    beyond = low + stretched(high - low, step, growth, 0.12 * high * coarse)
    y = np.r_[inside, outside[1:], beyond[1:]]
    y[0] = 0.0
    faces = len(left) - 1, len(left) + len(plate) - 2
    return x, y, faces[0], faces[1], len(inside) - 1, int(np.argmin(np.abs(y - side)))


def write(path: str, plane: bool, n: int) -> int:
    x, y, i0, i1, edge, side = lines(plane, n)
    top = int(np.argmin(np.abs(y - (PLANE if plane else ROUND)[4])))
    ni, nj = len(x) - 1, len(y) - 1
    gas = np.zeros((ni, nj), bool)
    gas[:i0, :side] = True
    gas[i0:i1, :edge] = True
    gas[i1:, :top] = True
    marks: dict[str, list[tuple]] = {k: [] for k in ("inlet", "vessel", "plate", "axis", "ambient", "outlet")}

    def name(i: int, j: int, di: int, dj: int) -> str:
        if di == -1:
            return "inlet" if i == 0 else "plate" if j < side else "ambient"
        if di == 1:
            return "outlet" if i == ni - 1 else "plate"
        if dj == -1:
            return "axis"
        return "vessel" if i < i0 else "plate" if i < i1 else "ambient"

    corners = {(-1, 0): ((0, 1), (0, 0)), (1, 0): ((1, 0), (1, 1)), (0, -1): ((0, 0), (1, 0)), (0, 1): ((1, 1), (0, 1))}
    for i, j in np.argwhere(gas):
        for (di, dj), ends in corners.items():
            a, b = i + di, j + dj
            if not (0 <= a < ni and 0 <= b < nj and gas[a, b]):
                marks[name(i, j, di, dj)].append(tuple((i + p, j + q) for p, q in ends))
    number: dict[tuple, int] = {}

    def at(node: tuple) -> int:
        return number.setdefault((int(node[0]), int(node[1])), len(number))

    cells = [[at((i + p, j + q)) for p, q in ((0, 0), (1, 0), (1, 1), (0, 1))] for i, j in np.argwhere(gas)]
    with open(path, "w", encoding="ascii") as f:
        f.write(f"NDIME= 2\nNELEM= {len(cells)}\n")
        for e, c in enumerate(cells):
            f.write(f"9 {c[0]} {c[1]} {c[2]} {c[3]} {e}\n")
        f.write(f"NPOIN= {len(number)}\n")
        for (i, j), k in number.items():
            f.write(f"{x[i] * 1e-3:.9g} {y[j] * 1e-3:.9g} {k}\n")
        used = {k: v for k, v in marks.items() if v}
        f.write(f"NMARK= {len(used)}\n")
        for key, faces in used.items():
            f.write(f"MARKER_TAG= {key}\nMARKER_ELEMS= {len(faces)}\n")
            for a, b in faces:
                f.write(f"3 {at(a)} {at(b)}\n")
    return len(cells)


def area(plane: bool, wedge: float = 2.0) -> float:
    """The open area (m2) of the mesh: of the wedge in degrees, or of half
    the slot, one metre deep."""
    radius = (PLANE if plane else ROUND)[0] * 1e-3
    return radius if plane else math.pi * radius**2 * wedge / 360.0


def main() -> None:
    p = argparse.ArgumentParser(description="Sharp-edged orifice (SU2, half plane).")
    p.add_argument("out")
    p.add_argument("--cells", type=int, default=48)
    p.add_argument("--plane", action="store_true")
    a = p.parse_args()
    if a.cells < 8:
        p.error("--cells at least 8")
    print(f"{a.out}: {write(a.out, a.plane, a.cells)} cells")


if __name__ == "__main__":
    main()
