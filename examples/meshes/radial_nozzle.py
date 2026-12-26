"""Structured quadrilateral mesh of the (x, r) half plane of a pipe that
blows on a plate, the cavitation erosion rig of LEGI Grenoble, as an SU2
file for an axisymmetric wedge (step 36, stage CV6).

    python3 examples/meshes/radial_nozzle.py OUT.su2 [--scale S]

The dimensions are those published by Franc and co-workers and used by
Peters, Lantermann & el Moctar (2020, J. Fluid Mech. 894, A19): a pipe of
16 mm diameter ends 2.5 mm above a flat plate; its edge is rounded with
1 mm; the water turns into the radial channel between the plate and the
upper wall. The mesh starts 50 mm before the edge (`inlet`) and ends at a
radius of 100 mm (`outlet`).

x is the axis of the pipe towards the plate at x = 0 (`plate`), y the
radius. `upper` is the pipe with its edge and the upper wall of the
channel; the mesh ends at the axis, which disappears when it is revolved
(`[mesh] wedge`). Three blocks of straight lines meet in the middle of the
rounded edge: the pipe, the core between the pipe and the plate, and the
channel. With `--scale 1` the columns in the channel are 0.1 mm long up to
a radius of 34 mm and the rows geometric from both walls (first cell
0.02 mm), 16 132 cells; `--scale` multiplies the cells in each direction.
The mesh of the repository is the default, 0.7 (7952 cells).
"""

import math
import sys

MM = 1.0e-3
R_PIPE, GAP, EDGE, R_OUT, UP = 8.0, 2.5, 1.0, 100.0, 50.0  # mm
XE, RE = -(GAP + EDGE), R_PIPE + EDGE  # centre of the rounding
XC = XE + EDGE * math.sin(math.pi / 4)  # the middle of the edge
RC = RE - EDGE * math.cos(math.pi / 4)


def radius(x):
    """The radius of `upper` above the middle of the edge (x <= XC)."""
    return R_PIPE if x <= XE else RE - math.sqrt(EDGE**2 - (x - XE) ** 2)


def height(r):
    """The x of `upper` outside the middle of the edge (r >= RC)."""
    return -GAP if r >= RE else XE + math.sqrt(EDGE**2 - (r - RE) ** 2)


def spaced(length, first, growth, largest, scale):
    """Cell lengths that grow from `first` to `largest`, scaled to fit."""
    h, d = [], first / scale
    while sum(h) < length:
        h.append(d)
        d = min(d * (1.0 + (growth - 1.0) / scale), largest / scale)
    return [v * length / sum(h) for v in h]


def nodes(start, lengths):
    x = [start]
    for h in lengths:
        x.append(x[-1] + h)
    return x


def write(path, scale):
    # along the pipe to the edge, across the pipe, across the gap (as
    # fractions 0 at `upper` to 1 at the plate), along the channel
    xs = [XC - v for v in reversed(nodes(0.0, spaced(UP + EDGE, 0.05, 1.08, 3.0, scale)))]
    eta = [1.0 - v / RC for v in reversed(nodes(0.0, spaced(RC, 0.03, 1.15, 0.4, scale)))]
    half = spaced(0.5 * GAP, 0.02, 1.14, 0.1, scale)
    zeta = nodes(0.0, [h / GAP for h in half + half[::-1]])
    rs = nodes(RC, spaced(34.0 - RC, 0.05, 1.05, 0.1, scale))
    rs += nodes(rs[-1], spaced(R_OUT - 34.0, 0.1, 1.07, 4.0, scale))[1:]
    xs[-1], eta[0], eta[-1], zeta[-1] = XC, 0.0, 1.0, 1.0
    number, pts, quads = {}, [], []

    def point(x, r):
        key = (round(x, 9) + 0.0, round(r, 9) + 0.0)
        if key not in number:
            number[key] = len(pts)
            pts.append((x, r))
        return number[key]

    def block(p):
        """The quadrilaterals of a grid of point numbers p[i][j]."""
        for a, b in zip(p, p[1:]):
            quads.extend((a[j], b[j], b[j + 1], a[j + 1]) for j in range(len(a) - 1))

    pipe = [[point(x, e * radius(x)) for e in eta] for x in xs]
    core = [[point(XC * (1.0 - z), e * RC) for e in eta] for z in zeta]
    channel = [[point(height(r) * (1.0 - z), r) for r in rs] for z in zeta]
    for p in (pipe, core, channel):
        block(p)
    pairs = lambda p: list(zip(p, p[1:]))
    marks = [
        ("inlet", pairs(pipe[0])),
        ("outlet", pairs([row[-1] for row in channel])),
        ("upper", pairs([col[-1] for col in pipe]) + pairs(channel[0])),
        ("plate", pairs(core[-1]) + pairs(channel[-1])),
        ("axis", pairs([col[0] for col in pipe]) + pairs([row[0] for row in core])),
    ]
    worst = 180.0
    for q in quads:
        for k in range(4):
            o, a, b = (pts[q[(k + m) % 4]] for m in (0, 1, 3))
            u, v = (a[0] - o[0], a[1] - o[1]), (b[0] - o[0], b[1] - o[1])
            t = math.degrees(math.atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1]))
            worst = min(worst, t, 180.0 - t)
    out = ["NDIME= 2", f"NELEM= {len(quads)}"]
    out += [f"9 {a} {b} {c} {d} {e}" for e, (a, b, c, d) in enumerate(quads)]
    out.append(f"NPOIN= {len(pts)}")
    out += [f"{x * MM:.10g} {y * MM:.10g} {k}" for k, (x, y) in enumerate(pts)]
    out.append(f"NMARK= {len(marks)}")
    for name, lines in marks:
        out += [f"MARKER_TAG= {name}", f"MARKER_ELEMS= {len(lines)}"]
        out += [f"3 {a} {b}" for a, b in lines]
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out) + "\n")
    print(f"{path}: {len(quads)} cells, smallest corner angle {worst:.0f} degrees")


if __name__ == "__main__":
    write(sys.argv[1], float(sys.argv[sys.argv.index("--scale") + 1]) if "--scale" in sys.argv else 0.7)
