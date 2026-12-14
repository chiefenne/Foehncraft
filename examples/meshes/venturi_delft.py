"""Structured quadrilateral mesh of the (x, r) half plane of the Delft
cavitating venturi as an SU2 file, for an axisymmetric wedge (step 36,
stage CV2, check V5).

    python3 examples/meshes/venturi_delft.py OUT.su2 [--scale S]

The converging-diverging nozzle of Jahangir, Hogendoorn & Poelma (2018,
Int. J. Multiphase Flow 106, 34-45) and of the X-ray void fractions of
Jahangir, Wagner, Mudde & Poelma (2019, Int. J. Multiphase Flow 120,
103085; data set doi 10.4121/uuid:d09a932c-15a3-476b-a0a9-0396097865b8,
CC0): a pipe of 50 mm diameter, a cone of 36° (18° to the axis) down to
the throat of 50/3 mm diameter, and a cone of 16° (8° to the axis) back to
50 mm (the area ratio 1:9 of the paper). The local radius of the diverging
cone is R(X) = 50/6 mm + sin(8°) X, X from the throat, as the read-me of
the data set gives it; the void fractions are given at stations X/L with
L = 93 mm.

x runs along the axis, 0 at the throat, y is the radius. The mesh starts
two diameters before the converging cone (`inlet`) and ends 150 mm after
the diverging cone (`outlet`); the wall is `wall`, the axis `axis`
(it disappears when the mesh is revolved, `[mesh] wedge`). Coordinates
in metres.

Columns are 0.4 mm long from the throat to 60 mm after it (the sheet
cavity and its re-entrant jet), longer before and after; rows are
geometric from the wall (first cell 0.04 mm at the throat, the same
fraction of the local radius at every station). The lines across are
vertical: the cones meet them at 18° and 8°. `--scale` multiplies the
number of cells in each direction (default 1: 270 × 40 = 10 800 cells).
"""

import math
import sys

MM = 1.0e-3
R_PIPE = 25.0 * MM
R_THROAT = 25.0 / 3.0 * MM
TAN_IN = math.tan(math.radians(18.0))
SIN_OUT = math.sin(math.radians(8.0))
X_IN = -(R_PIPE - R_THROAT) / TAN_IN  # start of the converging cone, -51.3 mm
X_OUT = (R_PIPE - R_THROAT) / SIN_OUT  # end of the diverging cone, 119.7 mm
X_START = X_IN - 2.0 * (2.0 * R_PIPE)
X_END = X_OUT + 150.0 * MM


def radius(x: float) -> float:
    """The wall radius at x (m)."""
    if x <= X_IN:
        return R_PIPE
    if x <= 0.0:
        return R_THROAT - TAN_IN * x
    if x <= X_OUT:
        return R_THROAT + SIN_OUT * x
    return R_PIPE


def graded(a: float, b: float, n: int, ratio: float) -> list[float]:
    """n intervals from a to b, the last `ratio` times the first."""
    if n == 1 or abs(ratio - 1.0) < 1e-12:
        return [a + (b - a) * i / n for i in range(n + 1)]
    q = ratio ** (1.0 / (n - 1))
    w = [q**i for i in range(n)]
    s = sum(w)
    out = [a]
    for x in w:
        out.append(out[-1] + (b - a) * x / s)
    out[-1] = b
    return out


def stations(scale: float) -> list[float]:
    """The x of the columns: the pipe, the converging cone (fine towards
    the throat), 0.4 mm cells over the first 60 mm of the diverging cone,
    then longer to the end."""
    n = lambda k: max(1, round(k * scale))
    xs = graded(X_START, X_IN, n(16), 0.5)
    xs += graded(X_IN, 0.0, n(40), 0.15)[1:]
    xs += graded(0.0, 0.060, n(150), 1.0)[1:]
    xs += graded(0.060, X_OUT, n(40), 4.0)[1:]
    xs += graded(X_OUT, X_END, n(24), 3.0)[1:]
    return xs


def across(ny: int, first: float) -> list[float]:
    """Fractions 0 (axis) to 1 (wall) of the radius: geometric from the
    wall with the first cell `first` (a fraction of the radius), at most
    12 % growth, uniform near the axis."""
    lo, hi = 1.0, 1.12
    total = lambda r: sum(min(first * r**j, 2.0 / ny) for j in range(ny))
    if total(hi) < 1.0:
        hi = 1.12
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if total(mid) < 1.0:
            lo = mid
        else:
            hi = mid
    r = 0.5 * (lo + hi)
    h = [min(first * r**j, 2.0 / ny) for j in range(ny)]
    s = sum(h)
    eta = [1.0]
    for x in h:
        eta.append(eta[-1] - x / s)
    eta[-1] = 0.0
    return list(reversed(eta))


def write(path: str, scale: float) -> None:
    xs = stations(scale)
    nx = len(xs) - 1
    ny = max(4, round(40 * scale))
    eta = across(ny, 0.04 * MM / R_THROAT / scale)
    pts = [(x, e * radius(x)) for x in xs for e in eta]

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
    write(sys.argv[1], option("--scale", 1.0))
