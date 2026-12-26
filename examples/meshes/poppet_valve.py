"""Structured quadrilateral mesh of a poppet valve at a fixed lift, as an SU2
file for a wedge (step 33, stage AS9, check V9): the half plane y >= 0, y the
radius, revolved by `[mesh] wedge`.

    python3 examples/meshes/poppet_valve.py OUT.su2 [--lift MM] [--across N] [--fine F]

The exhaust valve and seat of the flow bench of Winroth, Ford & Alfredsson
(2018), Exp. Fluids 59:24. From their text: port and outlet pipe 35 mm
wide, valve head 41 mm, seat and lead-in at 45 degrees. All other
dimensions are read off their figure 3, a sketch (to about 0.05 mm). The
valve's cone has 45.5 degrees on the bench and 45 here; that changes the
smallest open area by 0 to 4 % at 1 mm of lift and by 0 to 1 % at 4 mm.
x runs out of the cylinder into the pipe, x = 0 is the cylinder head.

- valve: flat bottom, rounded rim, cone, a back that is an ellipse, and the
  stem. At lift 0 the two cones touch.
- seat: a ledge of 0.3 mm by 0.9 mm at the end of the lead-in, whose edge is
  the start of the cone; the cone; a circular arc into the port. The bench has a
  groove of 1 mm behind the seat; here the port runs through smoothly.
- the stem's guide and the rest of the 15 diameters of pipe are left out:
  they lie behind the supersonic part of the flow.

Of the cylinder the mesh holds the part within 14 mm of the gap: the gas
there moves at Mach 0.05 and less, and its total state is given.

One block: grid lines leave both walls at right angles (cubic Hermite curves
between the valve and the seat) and are clustered at both walls.

--lift MM   valve lift in millimetres (1 to 8, default 4)
--across N  cells from the valve to the seat (even, default 56)
--fine F    factor on the number of cells along the flow (default 1)
--first UM  height of the first cell in micrometres (default 4)
--cylinder  the whole cylinder of 2 litres (120 mm by 177 mm) with the
            valve's rod instead of the 14 mm: the mesh of the blow-down

Markers: cylinder, outlet, valve, seat.
"""

import argparse
import math

import numpy as np

# Millimetres, (x, y = radius).
CONTACT = 24.03  # x + y on the line where the cones touch
CONE_SMALL, CONE_LARGE, RIM = 18.34, 20.5, 1.0
STEM, BOTTOM = 4.82, 4.55 - 2.51
# The valve's back: y = Y - A sqrt(1 - ((x - X)/B)^2), at a lift of 6 mm.
ELLIPSE = (29.15, 21.79, 30.14, 16.97)
SEAT_START, SEAT_END = 21.13, 18.72  # the cone starts at the edge of a ledge
ARC_X, PORT, ARC_RADIUS = 9.88, 17.50, 9.44
LEAD_IN, LEAD_END = 24.64, 22.02
REACH, PIPE_END = 14.0, 120.0
BORE, DEPTH, ROD = 60.0, 177.0, 5.0  # radius and length of the cylinder, the valve's rod


def polyline(parts: list[np.ndarray]) -> np.ndarray:
    points = np.vstack(parts)
    keep = np.r_[True, np.linalg.norm(np.diff(points, axis=0), axis=1) > 1e-9]
    return points[keep]


def line(a: tuple[float, float], b: tuple[float, float], n: int = 200) -> np.ndarray:
    t = np.linspace(0.0, 1.0, n)[:, None]
    return np.array(a) * (1.0 - t) + np.array(b) * t


def valve_wall(lift: float, whole: bool = False) -> np.ndarray:
    """From the bottom of the valve round the rim and up the stem; with
    `whole` from the end of the cylinder along the valve's rod."""
    cone_x = CONTACT - lift - CONE_LARGE  # the cone's large end
    bottom = cone_x - BOTTOM
    a = np.linspace(-0.5 * math.pi, 0.0, 60)
    rim = np.c_[bottom + RIM + RIM * np.sin(a), CONE_LARGE - RIM + RIM * np.cos(a)]
    small_x = CONTACT - lift - CONE_SMALL
    ex, ey, eb, ea = ELLIPSE
    x = np.linspace(0.0, ex, 1500)
    back = ey - ea * np.sqrt(1.0 - ((x - ex) / eb) ** 2)
    # Shift the ellipse along x so that it starts at the cone's small end.
    x0 = ex - eb * math.sqrt(1.0 - ((ey - CONE_SMALL) / ea) ** 2)
    x, back = x[x >= x0] - x0 + small_x, back[x >= x0]
    if whole:
        start = [
            line((-DEPTH, ROD), (bottom, ROD), 2000),
            line((bottom, ROD), (bottom, CONE_LARGE - RIM)),
        ]
    else:
        start = [line((bottom, CONE_LARGE - RIM - REACH), (bottom, CONE_LARGE - RIM))]
    return polyline(
        [
            *start,
            rim,
            line((bottom + RIM, CONE_LARGE), (cone_x, CONE_LARGE)),
            line((cone_x, CONE_LARGE), (small_x, CONE_SMALL)),
            np.c_[x, back],
            line((x[-1], STEM), (PIPE_END, STEM), 2000),
        ]
    )


def seat_wall(whole: bool = False) -> np.ndarray:
    """From the cylinder head through the lead-in and the seat into the
    pipe; with `whole` from the end of the cylinder along its wall."""
    a0 = math.asin((ARC_X - (CONTACT - SEAT_END)) / ARC_RADIUS)
    a = np.linspace(a0, 0.0, 200)
    centre = SEAT_END + ARC_RADIUS * math.cos(a0)
    # Scale so that the arc ends at the port's radius.
    arc_y = centre - ARC_RADIUS * np.cos(a)
    arc_y = SEAT_END + (arc_y - SEAT_END) * (PORT - SEAT_END) / (arc_y[-1] - SEAT_END)
    if whole:
        start = [
            line((-DEPTH, BORE), (0.0, BORE), 2000),
            line((0.0, BORE), (0.0, LEAD_IN), 500),
        ]
    else:
        start = [line((0.0, LEAD_IN + REACH), (0.0, LEAD_IN))]
    return polyline(
        [
            *start,
            line((0.0, LEAD_IN), (LEAD_IN - LEAD_END, LEAD_END)),
            line((LEAD_IN - LEAD_END, LEAD_END), (CONTACT - SEAT_START, LEAD_END), 20),
            line((CONTACT - SEAT_START, LEAD_END), (CONTACT - SEAT_START, SEAT_START)),
            line((CONTACT - SEAT_START, SEAT_START), (CONTACT - SEAT_END, SEAT_END)),
            np.c_[ARC_X - ARC_RADIUS * np.sin(a), arc_y],
            line((ARC_X, PORT), (PIPE_END, PORT), 2000),
        ]
    )


class Wall:
    """A wall as a function of its arc length, with normals smoothed over the
    corners."""

    def __init__(self, points: np.ndarray, side: float, smooth: float = 0.6):
        self.points = points
        self.s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
        fine = np.arange(0.0, self.s[-1], 0.02)
        at = self.at(fine)
        tangent = np.gradient(at, fine, axis=0)
        n = round(3.0 * smooth / 0.02)
        kernel = np.exp(-0.5 * (np.arange(-n, n + 1) * 0.02 / smooth) ** 2)
        kernel /= kernel.sum()
        tangent = np.c_[
            [np.convolve(np.pad(t, n, mode="edge"), kernel, "valid") for t in tangent.T]
        ].T
        tangent /= np.linalg.norm(tangent, axis=1)[:, None]
        self.fine, self.normals = fine, side * np.c_[-tangent[:, 1], tangent[:, 0]]

    def at(self, s: np.ndarray) -> np.ndarray:
        return np.c_[[np.interp(s, self.s, self.points[:, k]) for k in (0, 1)]].T

    def normal(self, s: np.ndarray) -> np.ndarray:
        n = np.c_[[np.interp(s, self.fine, self.normals[:, k]) for k in (0, 1)]].T
        return n / np.linalg.norm(n, axis=1)[:, None]

    def nearest(self, p: np.ndarray) -> float:
        return float(self.s[np.argmin(np.linalg.norm(self.points - p, axis=1))])


def spaced(keys: list[float], sizes: list[float], fine: float) -> np.ndarray:
    """Nodes from keys[0] to keys[-1] whose spacing follows `sizes`, given at
    the keys and interpolated in between."""
    s = np.linspace(keys[0], keys[-1], 20001)
    density = 1.0 / np.interp(s, keys, sizes)
    count = np.r_[0.0, np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(s))]
    n = round(count[-1] * fine)
    return np.interp(np.linspace(0.0, count[-1], n + 1), count, s)


def across(width: float, first: float, n: int) -> np.ndarray:
    """n + 1 values from 0 to 1, clustered at both ends (tanh), whose first
    step is first/width."""
    t = np.linspace(-1.0, 1.0, n + 1)
    low, high = 1e-3, 20.0
    for _ in range(80):
        b = 0.5 * (low + high)
        step = 0.5 * (1.0 + math.tanh(b * t[1]) / math.tanh(b))
        low, high = (b, high) if step > first / width else (low, b)
    return 0.5 * (1.0 + np.tanh(b * t) / math.tanh(b))


def grid(lift: float, n: int, fine: float, first: float, whole: bool = False) -> np.ndarray:
    """The nodes, (stations along the flow, n + 1 across, 2), millimetres."""
    valve, seat = Wall(valve_wall(lift, whole), 1.0), Wall(seat_wall(whole), -1.0)
    cone_x = CONTACT - lift
    gap = lift / math.sqrt(2.0)
    step = np.array([gap, gap]) / math.sqrt(2.0)
    large = np.array([cone_x - CONE_LARGE, CONE_LARGE])
    small = np.array([cone_x - CONE_SMALL, CONE_SMALL])
    seat_end = np.array([CONTACT - SEAT_END, SEAT_END])
    lead = np.array([0.0, LEAD_IN])
    rim = np.array([large[0] - BOTTOM, CONE_LARGE - RIM])
    # Pairs of arc lengths (valve, seat) that one grid line joins.
    if whole:
        start = [
            (0.0, 0.0),
            (valve.nearest(np.array([-70.0, ROD])), seat.nearest(np.array([-45.0, BORE]))),
            (valve.nearest(np.array([rim[0], ROD])), seat.nearest(np.array([0.0, 40.0]))),
        ]
    else:
        start = [(0.0, 0.0)]
    pairs = [
        *start,
        (valve.nearest(rim), seat.nearest(lead) - 0.5 * lift),
        (valve.nearest(large), seat.nearest(large + step)),
        (valve.nearest(small), seat.nearest(small + step)),
    ]
    arc_end = np.array([ARC_X, PORT])
    for p in (seat_end, arc_end):
        s = seat.nearest(p)
        v = valve.nearest(p)
        if s > pairs[-1][1] + 0.3 and v > pairs[-1][0] + 0.3:
            pairs.append((v, s))
    for x in (22.0, 40.0, PIPE_END):
        pairs.append((valve.nearest(np.array([x, STEM])), seat.nearest(np.array([x, PORT]))))
    keys = np.array(pairs)
    middle = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(keys, axis=0), axis=1) / math.sqrt(2.0))]
    first_sizes = [5.0, 3.5, 1.2] if whole else [1.2]
    keys_before = len(first_sizes) + 3
    sizes = [*first_sizes, 0.25, 0.06, 0.08] + [0.12] * (len(keys) - keys_before - 3) + [0.3, 0.6, 2.0]
    stations = spaced(list(middle), sizes, fine)
    # The arc lengths of the two walls, their kinks at the pairs rounded off.
    width = round(6 * fine)
    ends = np.arange(1, 3 * width + 1)
    kernel = np.exp(-0.5 * (np.arange(-3 * width, 3 * width + 1) / width) ** 2)
    kernel /= kernel.sum()

    def rounded(values: np.ndarray, wall: Wall, corners: list[np.ndarray]) -> np.ndarray:
        before = values[0] - ends[::-1] * (values[1] - values[0])
        after = values[-1] + ends * (values[-1] - values[-2])
        values = np.convolve(np.r_[before, values, after], kernel, "valid")
        for corner in corners:  # a node on every corner of the wall
            s = wall.nearest(corner)
            values[np.argmin(np.abs(values - s))] = s
        return values

    ledge = np.array([CONTACT - SEAT_START, LEAD_END])
    lead_end = np.array([LEAD_IN - LEAD_END, LEAD_END])
    seat_start = np.array([CONTACT - SEAT_START, SEAT_START])
    sv = rounded(np.interp(stations, middle, keys[:, 0]), valve, [large, small])
    ss = rounded(np.interp(stations, middle, keys[:, 1]), seat, [lead, lead_end, ledge, seat_start, seat_end])
    a, b, na, nb = valve.at(sv), seat.at(ss), valve.normal(sv), seat.normal(ss)
    nodes = np.empty((len(stations), n + 1, 2))
    gap_at = int(np.searchsorted(sv, valve.nearest(large)))
    for i in range(len(stations)):
        chord = float(np.linalg.norm(b[i] - a[i]))
        u = np.linspace(0.0, 1.0, 401)
        # The more the walls face the same way, the wider the curve swings out.
        size = chord * (1.0 + 0.5 * (1.0 + float(na[i] @ nb[i])))
        curve = (
            np.outer(2 * u**3 - 3 * u**2 + 1, a[i])
            + np.outer(u**3 - 2 * u**2 + u, size * na[i])
            + np.outer(-2 * u**3 + 3 * u**2, b[i])
            - np.outer(u**3 - u**2, size * nb[i])
        )
        length = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]
        # in the cylinder the walls need no boundary layer
        height = first * 1e-3 * (1.0 + (30.0 * max(0.0, (gap_at - i) / gap_at) if whole else 0.0))
        t = across(length[-1], height, n) * length[-1]
        nodes[i] = np.c_[np.interp(t, length, curve[:, 0]), np.interp(t, length, curve[:, 1])]
    return smoothed(nodes, int(np.searchsorted(ss, seat.nearest(lead) - 4.0))) if whole else nodes


def smoothed(nodes: np.ndarray, last: int, sweeps: int = 6000) -> np.ndarray:
    """The nodes of the stations before `last` from the elliptic equations of
    Winslow with the control functions of Thomas & Middlecoff, which keep the
    spacing at the walls: no line crosses another. The two walls, the first
    station and the station `last` hold still."""
    r = nodes[: last + 1].copy()

    def control(x: np.ndarray) -> np.ndarray:
        """-s''/s' of the spacing along the last axis of the arc lengths x."""
        d = np.diff(x, axis=-1)
        return -2.0 * (d[..., 1:] - d[..., :-1]) / (d[..., 1:] + d[..., :-1])

    chord = np.linalg.norm(np.diff(r, axis=1), axis=2)
    psi = control(np.c_[np.zeros(last + 1), np.cumsum(chord, axis=1)])[1:-1]
    walls = [np.linalg.norm(np.diff(r[:, j], axis=0), axis=1) for j in (0, -1)]
    phi = [control(np.r_[0.0, np.cumsum(w)]) for w in walls]
    t = np.linspace(0.0, 1.0, r.shape[1])[None, 1:-1]
    phi = phi[0][:, None] * (1.0 - t) + phi[1][:, None] * t
    # start from straight lines with the same spacing across
    share = np.c_[np.zeros(last + 1), np.cumsum(chord, axis=1)]
    share /= share[:, -1:]
    r[1:-1] = (r[:, :1] * (1.0 - share[..., None]) + r[:, -1:] * share[..., None])[1:-1]
    for _ in range(sweeps):
        xi = 0.5 * (r[2:, 1:-1] - r[:-2, 1:-1])
        eta = 0.5 * (r[1:-1, 2:] - r[1:-1, :-2])
        cross = 0.25 * (r[2:, 2:] - r[2:, :-2] - r[:-2, 2:] + r[:-2, :-2])
        alpha = (eta**2).sum(2, keepdims=True)
        beta = (xi * eta).sum(2, keepdims=True)
        gamma = (xi**2).sum(2, keepdims=True)
        new = (
            alpha * (r[2:, 1:-1] + r[:-2, 1:-1] + phi[..., None] * xi)
            - 2.0 * beta * cross
            + gamma * (r[1:-1, 2:] + r[1:-1, :-2] + psi[..., None] * eta)
        ) / (2.0 * (alpha + gamma) + 1e-30)
        r[1:-1, 1:-1] += 0.8 * (new - r[1:-1, 1:-1])
    out = nodes.copy()
    out[: last + 1] = r
    return out


def throat(lift: float) -> float:
    """The smallest area between valve and seat (mm2): the frusta between any
    two points of the two walls, equation 8 of the paper."""
    valve, seat = valve_wall(lift), seat_wall()
    valve = valve[(valve[:, 0] > -8.0) & (valve[:, 0] < 15.0)]
    seat = seat[(seat[:, 0] >= 0.0) & (seat[:, 0] < 15.0) & (seat[:, 1] < 25.0)]
    d = np.hypot(valve[:, None, 0] - seat[None, :, 0], valve[:, None, 1] - seat[None, :, 1])
    return float((math.pi * (valve[:, None, 1] + seat[None, :, 1]) * d).min())


def write(path: str, nodes: np.ndarray) -> None:
    ni, nj = nodes.shape[0] - 1, nodes.shape[1] - 1

    def at(i: int, j: int) -> int:
        return i * (nj + 1) + j

    markers = {
        "cylinder": [(at(0, j + 1), at(0, j)) for j in range(nj)],
        "outlet": [(at(ni, j), at(ni, j + 1)) for j in range(nj)],
        "valve": [(at(i, 0), at(i + 1, 0)) for i in range(ni)],
        "seat": [(at(i + 1, nj), at(i, nj)) for i in range(ni)],
    }
    with open(path, "w", encoding="ascii") as f:
        f.write(f"NDIME= 2\nNELEM= {ni * nj}\n")
        for e in range(ni * nj):
            i, j = divmod(e, nj)
            f.write(f"9 {at(i, j)} {at(i + 1, j)} {at(i + 1, j + 1)} {at(i, j + 1)} {e}\n")
        f.write(f"NPOIN= {(ni + 1) * (nj + 1)}\n")
        for k, (x, y) in enumerate(nodes.reshape(-1, 2) * 1e-3):
            f.write(f"{x:.9g} {y:.9g} {k}\n")
        f.write(f"NMARK= {len(markers)}\n")
        for name, edges in markers.items():
            f.write(f"MARKER_TAG= {name}\nMARKER_ELEMS= {len(edges)}\n")
            f.writelines(f"3 {a} {b}\n" for a, b in edges)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("out")
    parser.add_argument("--lift", type=float, default=4.0)
    parser.add_argument("--across", type=int, default=56)
    parser.add_argument("--fine", type=float, default=1.0)
    parser.add_argument("--first", type=float, default=4.0)
    parser.add_argument("--cylinder", action="store_true")
    o = parser.parse_args()
    if not 1.0 <= o.lift <= 8.0 or o.across < 8 or o.across % 2 or o.fine <= 0 or o.first <= 0:
        parser.error("--lift from 1 to 8, --across even and >= 8, --fine and --first > 0")
    mesh = grid(o.lift, o.across, o.fine, o.first, o.cylinder)
    write(o.out, mesh)
    cells = (mesh.shape[0] - 1) * (mesh.shape[1] - 1)
    print(f"{o.out}: {cells} cells, smallest open area {throat(o.lift):.1f} mm2")
