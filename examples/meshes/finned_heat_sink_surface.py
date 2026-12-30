"""The surface of a plate-fin heat sink as an STL file, for the immersed heat
sink of `examples/cases/flow/immersed_layered_heat_sink_cht.toml`.

A base 30 mm long, 26 mm wide and 3 mm thick with five fins 2 mm thick and
15 mm tall, 4 mm apart, turned about the vertical axis. The base goes 1 mm
below the floor z = 0, so that the floor of the mesh cuts it. Coordinates in
metres, the axis at x = y = 0.

    python3 examples/meshes/finned_heat_sink_surface.py examples/cases/flow/immersed_heat_sink.stl 20
"""
import math
import struct
import sys

LENGTH, FIN, GAP, FINS = 0.030, 0.002, 0.004, 5
BELOW, BASE, TOP = -0.001, 0.003, 0.018
WIDTH = FINS * FIN + (FINS - 1) * GAP


def section():
    """The outline in y and z, counter-clockwise, with a corner at every
    place where two rectangles of [`parts`] meet, and the rectangles."""
    y = [-0.5 * WIDTH]
    for i in range(2 * FINS - 1):
        y.append(y[-1] + (FIN if i % 2 == 0 else GAP))
    ring = [(v, BELOW) for v in y]
    for i in reversed(range(FINS)):
        a, b = y[2 * i], y[2 * i + 1]
        ring += [(b, BASE), (b, TOP), (a, TOP), (a, BASE)]
    parts = [(y[i], y[i + 1], BELOW, BASE) for i in range(2 * FINS - 1)]
    parts += [(y[2 * i], y[2 * i + 1], BASE, TOP) for i in range(FINS)]
    return ring, parts


def triangles():
    ring, parts = section()
    x0, x1 = -0.5 * LENGTH, 0.5 * LENGTH
    for (ya, za), (yb, zb) in zip(ring, ring[1:] + ring[:1]):
        a, b, c, d = (x0, ya, za), (x0, yb, zb), (x1, yb, zb), (x1, ya, za)
        yield a, b, c
        yield a, c, d
    for ya, yb, za, zb in parts:
        for x, outward in ((x0, False), (x1, True)):
            a, b, c, d = (x, ya, za), (x, yb, za), (x, yb, zb), (x, ya, zb)
            for t in ((a, b, c), (a, c, d)):
                yield t if outward else t[::-1]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    angle = math.radians(float(sys.argv[2]))
    s, c = math.sin(angle), math.cos(angle)
    out = [[(c * x - s * y, s * x + c * y, z) for x, y, z in t] for t in triangles()]
    with open(sys.argv[1], "wb") as f:
        f.write(f"plate-fin heat sink turned by {sys.argv[2]} degrees, metres".encode().ljust(80))
        f.write(struct.pack("<I", len(out)))
        for a, b, d in out:
            u = [b[i] - a[i] for i in range(3)]
            v = [d[i] - a[i] for i in range(3)]
            n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
            size = math.sqrt(sum(k * k for k in n))
            f.write(struct.pack("<12fH", *(k / size for k in n), *a, *b, *d, 0))
    print(f"{sys.argv[1]}: {len(out)} triangles")


if __name__ == "__main__":
    main()
