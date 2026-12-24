"""A spur gear as a binary STL file (involute flanks), for immersed bodies
and for the particle solver.

    python3 -m tools.mesh.spur_gear_stl OUT.stl --module 3 --teeth 53 --width 24

Lengths in mm, the axis is z, the middle of the width lies at z = 0. The gear
has no bore and no undercut (from 17 teeth on at 20 degrees); its outline is
radial from the axis, so the two ends are fans of triangles.
"""
import argparse
import math
import struct


def outline(module, teeth, pressure_angle=20.0, addendum=1.0, dedendum=1.25, flank=5):
    """Points (x, y) of the outline, counter-clockwise."""
    pitch, alpha = 0.5 * module * teeth, math.radians(pressure_angle)
    base, tip, root = pitch * math.cos(alpha), pitch + addendum * module, pitch - dedendum * module
    inv = lambda r: math.sqrt(max((r / base) ** 2 - 1, 0.0)) - math.acos(min(base / r, 1.0))
    half = lambda r: math.pi / (2 * teeth) + inv(pitch) - inv(max(r, base))  # of the tooth at the radius r
    radii = [root + (tip - root) * k / (flank - 1) for k in range(flank)]
    points = []
    for t in range(teeth):
        middle = 2 * math.pi * t / teeth
        gap = middle - math.pi / teeth
        polar = [(root, gap)] + [(r, middle - half(r)) for r in radii]
        polar += [(tip, middle)] + [(r, middle + half(r)) for r in reversed(radii)]
        points += [(r * math.cos(a), r * math.sin(a)) for r, a in polar]
    return points


def triangles(points, width):
    """The closed surface: two ends and the flanks."""
    z = 0.5 * width
    out = []
    for (ax, ay), (bx, by) in zip(points, points[1:] + points[:1], strict=True):
        out.append(((0, 0, z), (ax, ay, z), (bx, by, z)))
        out.append(((0, 0, -z), (bx, by, -z), (ax, ay, -z)))
        out.append(((ax, ay, -z), (bx, by, -z), (bx, by, z)))
        out.append(((ax, ay, -z), (bx, by, z), (ax, ay, z)))
    return out


def write(path, tris, title):
    with open(path, "wb") as f:
        f.write(title.encode("ascii")[:80].ljust(80) + struct.pack("<I", len(tris)))
        for a, b, c in tris:
            u, v = [q - p for p, q in zip(a, b, strict=True)], [q - p for p, q in zip(a, c, strict=True)]
            n = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
            size = math.sqrt(sum(k * k for k in n))
            f.write(struct.pack("<12fH", *(k / size for k in n), *a, *b, *c, 0))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out")
    p.add_argument("--module", type=float, required=True)
    p.add_argument("--teeth", type=int, required=True)
    p.add_argument("--width", type=float, required=True)
    a = p.parse_args()
    tris = triangles(outline(a.module, a.teeth), a.width)
    write(a.out, tris, f"spur gear, module {a.module} mm, {a.teeth} teeth, width {a.width} mm")
    print(f"{a.out}: {len(tris)} triangles")


if __name__ == "__main__":
    main()
