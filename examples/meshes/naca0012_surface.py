#!/usr/bin/env python3
"""The surface of the NACA 0012 airfoil as an STL file, for the immersed
airfoil of `examples/cases/flow/immersed_layered_airfoil.toml`.

The section is the one of the NASA Turbulence Modeling Resource: the NACA
0012 formula scaled so that it closes in a sharp trailing edge at x = 1
(chord 1 m), 200 points per side with cosine spacing. It is extruded along
z from -1 to 2 m, past both ends of the mesh, and closed there.

    python3 examples/meshes/naca0012_surface.py examples/cases/flow/immersed_naca0012.stl
"""
import math
import struct
import sys

POINTS = 200


def half_thickness(x):
    return 0.594689181 * (
        0.298222773 * math.sqrt(x) - 0.127125232 * x - 0.357907906 * x**2
        + 0.291984971 * x**3 - 0.105174606 * x**4)


def outline(n):
    """Counter-clockwise from the trailing edge over the upper side."""
    x = [0.5 * (1.0 - math.cos(math.pi * i / n)) for i in range(n + 1)]
    upper = [(v, half_thickness(v)) for v in x]
    upper[0], upper[-1] = (0.0, 0.0), (1.0, 0.0)
    return upper[::-1] + [(a, -b) for a, b in upper[1:-1]]


def triangles(p, z0, z1):
    n = len(p)
    for i in range(n):
        a, b = p[i], p[(i + 1) % n]
        yield (*a, z0), (*b, z0), (*b, z1)
        yield (*a, z0), (*b, z1), (*a, z1)
    # the ends: strips between the upper and the lower side
    for z, outward in ((z0, False), (z1, True)):
        for i in range(n // 2):
            q = p[i], p[i + 1], p[(n - i - 1) % n], p[(n - i) % n]
            for t in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
                if len(set(t)) == 3:
                    v = tuple((*c, z) for c in t)
                    yield v if outward else v[::-1]


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "immersed_naca0012.stl"
    tri = list(triangles(outline(POINTS), -1.0, 2.0))
    with open(out, "wb") as f:
        f.write(b"NACA 0012, sharp trailing edge, chord 1 m".ljust(80))
        f.write(struct.pack("<I", len(tri)))
        for t in tri:
            f.write(struct.pack("<12fH", 0.0, 0.0, 0.0, *t[0], *t[1], *t[2], 0))
    print(f"{out}: {len(tri)} triangles")


if __name__ == "__main__":
    main()
