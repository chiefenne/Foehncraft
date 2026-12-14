"""Structured quadrilateral mesh of the (x, r) half plane of Hord's
0.357-inch quarter-caliber ogive in its tunnel as an SU2 file, for an
axisymmetric wedge (step 36, stage CV2b, check V13).

    python3 examples/meshes/hord_ogive.py OUT.su2 [--scale S]

The cryogenic cavitation experiments of J. Hord, "Cavitation in liquid
cryogens, III: Ogives", NASA CR-2242 (1973), National Bureau of Standards,
Boulder (public on the NASA Technical Reports Server). The body is a
cylinder of D = 0.357 in (9.068 mm) with a quarter-caliber rounded nose:
a flat face of diameter D/2 at x = 0 and a quarter circle of radius D/4
that meets the cylinder at x = D/4 (figures 3.10 and 3.15 of the report).
The tunnel of the 0.357-inch ogive (figure 3.13) has a bore of 1.160 in
(29.46 mm) at the nose, the 9.5 % blockage of the report, and widens
behind it to 1.351 in (34.32 mm) in two arcs of 2.000 in radius whose
first tangent line lies 0.178 in behind the nose; the mesh keeps that
bore to the outlet and the cylinder to the outlet (the ogive is 8 D long).

x runs along the axis, 0 at the nose, y is the radius, in metres. One
block: the i lines follow the body (the face, the nose arc and the
cylinder to the outlet at 110 mm) and the j lines are the body normals out
to the inlet plane (40 mm upstream, in the straight bore) or the tunnel
wall, so the cells at the body are orthogonal. Cells along the body are
fine at the nose and at the corner of face and arc, 0.15 mm long over the
cavity and the sensors (to 40 mm) and longer to the outlet; rows start
20 µm from the body. The fan of normals in front of the face is the only
skewed region (non-orthogonality up to 72°, far from the cavity). Markers:
`inlet`, `outlet`, `ogive` (the face, the nose and the cylinder), `wall`
(the tunnel) and `axis` (it disappears when the mesh is revolved,
`[mesh] wedge`). `--scale` multiplies the number of cells in each
direction (default 1: 15 440 cells).

The pressure taps sit 0.154, 0.254, 0.429, 0.729 and 1.129 in from the nose
along the axis and the thermocouples 0.169, 0.329, 0.529, 0.909 and
1.309 in (figure 3.10): see examples/studies/hord_ogive.
"""

import math
import sys

MM = 1.0e-3
INCH = 25.4 * MM
D = 0.357 * INCH
RB = 0.5 * D  # cylinder radius
RN = 0.25 * D  # nose arc radius (quarter caliber)
R_BORE = 0.5 * 1.160 * INCH
R_WIDE = 0.5 * 1.351 * INCH
R_ARC = 2.000 * INCH
X_WIDEN = 0.178 * INCH  # first tangent line of the widening
X_START = -40.0 * MM
X_END = 110.0 * MM


def widening() -> float:
    """The axial length of one of the two arcs of the S-curve."""
    dr = 0.5 * (R_WIDE - R_BORE)
    return math.sqrt(R_ARC**2 - (R_ARC - dr) ** 2)


def tunnel(x: float) -> float:
    """The tunnel radius at x (m): the bore, the S-curve of two arcs of
    radius R_ARC, the wide bore."""
    a = widening()
    if x <= X_WIDEN:
        return R_BORE
    s = x - X_WIDEN
    if s <= a:
        return R_BORE + R_ARC - math.sqrt(R_ARC**2 - s**2)
    if s <= 2.0 * a:
        return R_WIDE - R_ARC + math.sqrt(R_ARC**2 - (2.0 * a - s) ** 2)
    return R_WIDE


def body(x: float) -> float:
    """The body radius at x >= 0 (m): the quarter circle of the nose, then
    the cylinder."""
    if x >= RN:
        return RB
    return RN + math.sqrt(max(RN**2 - (RN - x) ** 2, 0.0))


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


def geometric(total: float, first: float, n: int) -> list[float]:
    """n intervals summing to `total`, the first `first`, growing by a
    constant factor (found by bisection)."""
    lo, hi = 1.0, 2.0
    for _ in range(200):
        q = 0.5 * (lo + hi)
        s = first * (q**n - 1.0) / (q - 1.0)
        if s < total:
            lo = q
        else:
            hi = q
    q = 0.5 * (lo + hi)
    h = [first * q**k for k in range(n)]
    s = sum(h)
    return [x * total / s for x in h]


def normal_ray(px: float, pr: float, nx: float, nr: float) -> tuple[float, float]:
    """Where the ray from the body point (px, pr) along the outward normal
    (nx, nr) meets the outer boundary: the inlet plane x = X_START or the
    tunnel wall."""
    if nr <= 1e-12:
        return X_START, pr
    t_in = (X_START - px) / nx if nx < 0.0 else math.inf
    # the wall: march to r = tunnel(x) (the bore before the widening)
    lo, hi = 0.0, min(t_in, 1.0)
    f = lambda t: pr + t * nr - tunnel(px + t * nx)
    if f(hi) < 0.0:
        return X_START, pr + t_in * nr
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) < 0.0 else (lo, mid)
    t = 0.5 * (lo + hi)
    return px + t * nx, pr + t * nr


def corner_angle() -> float:
    """The angle of the nose arc whose normal ray meets the corner of the
    inlet plane and the tunnel wall."""
    lo, hi = 0.0, 0.5 * math.pi
    for _ in range(100):
        phi = 0.5 * (lo + hi)
        px, pr = RN * (1.0 - math.cos(phi)), RN * (1.0 + math.sin(phi))
        t = (px - X_START) / math.cos(phi)
        lo, hi = (phi, hi) if pr + t * math.sin(phi) < R_BORE else (lo, phi)
    return 0.5 * (lo + hi)


def surface(scale: float) -> list[tuple[float, float, float, float]]:
    """The body points from the stagnation point on the axis along the
    face, the nose arc and the cylinder to the outlet, each with its
    outward normal: (x, r, n_x, n_r)."""
    n = lambda k: max(1, round(k * scale))
    pts = []
    # the face, x = 0, r from 0 to D/4, fine towards the arc
    for r in graded(0.0, RN, n(16), 0.2)[:-1]:
        pts.append((0.0, r, -1.0, 0.0))
    # the arc: the angle from the face (0) to the cylinder (90°), a node on
    # the ray through the corner of inlet and wall
    pc = corner_angle()
    phis = graded(0.0, pc, n(12), 1.0)[:-1] + graded(pc, 0.5 * math.pi, n(68), 1.0)[:-1]
    for phi in phis:
        c, s_ = math.cos(phi), math.sin(phi)
        pts.append((RN * (1.0 - c), RN * (1.0 + s_), -c, s_))
    # the cylinder
    first = 0.5 * math.pi * RN / n(80)
    xs = [RN]
    for h in geometric(2.0 * MM, first, n(12)):
        xs.append(xs[-1] + h)
    xs += graded(RN + 2.0 * MM, 40.0 * MM, n(238), 1.0)[1:]
    xs += graded(40.0 * MM, X_END, n(40), 8.0)[1:]
    pts += [(x, RB, 0.0, 1.0) for x in xs]
    return pts


def write(path: str, scale: float) -> None:
    body_pts = surface(scale)
    nx = len(body_pts) - 1
    ny = max(4, round(40 * scale))
    first = 0.02 * MM / scale
    grid = []
    on_inlet = []
    for px, pr, ex, er in body_pts:
        ox, orr = normal_ray(px, pr, ex, er)
        length = math.hypot(ox - px, orr - pr)
        eta = [0.0]
        for h in geometric(length, first, ny):
            eta.append(eta[-1] + h / length)
        eta[-1] = 1.0
        grid.append([(px + e * (ox - px), pr + e * (orr - pr)) for e in eta])
        on_inlet.append(abs(ox - X_START) < 1e-12)
    idx = lambda i, j: i * (ny + 1) + j
    pts = [p for col in grid for p in col]
    elems = [
        (idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1))
        for i in range(nx)
        for j in range(ny)
    ]
    # the outer edge: inlet where both ends lie on the inlet plane
    inlet = [(idx(i + 1, ny), idx(i, ny)) for i in range(nx) if on_inlet[i] and on_inlet[i + 1]]
    wall = [(idx(i + 1, ny), idx(i, ny)) for i in range(nx) if not (on_inlet[i] and on_inlet[i + 1])]
    marks = [
        ("inlet", inlet),
        ("outlet", [(idx(nx, j), idx(nx, j + 1)) for j in range(ny)]),
        ("ogive", [(idx(i, 0), idx(i + 1, 0)) for i in range(nx)]),
        ("wall", wall),
        ("axis", [(idx(0, j + 1), idx(0, j)) for j in range(ny)]),
    ]
    out = ["NDIME= 2", f"NELEM= {len(elems)}"]
    out += [f"9 {a} {b} {c} {d} {k}" for k, (a, b, c, d) in enumerate(elems)]
    out.append(f"NPOIN= {len(pts)}")
    out += [f"{x:.10g} {y:.10g} {k}" for k, (x, y) in enumerate(pts)]
    out.append(f"NMARK= {len(marks)}")
    for name, lines in marks:
        out.append(f"MARKER_TAG= {name}")
        out.append(f"MARKER_ELEMS= {len(lines)}")
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def option(name: str, default: float) -> float:
    return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


if __name__ == "__main__":
    write(sys.argv[1], option("--scale", 1.0))
