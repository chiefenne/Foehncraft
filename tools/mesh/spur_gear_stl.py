"""A spur gear as a binary STL file (involute flanks), for immersed bodies
and for the particle solver.

    python3 -m tools.mesh.spur_gear_stl OUT.stl --module 3 --teeth 53 --width 24
    python3 -m tools.mesh.spur_gear_stl OUT.stl --module 4.5 --teeth 16 --width 14 --shift 0.1817 \
        --tip-diameter 82.45 --turn 11.25 --centre -91.5 0

Lengths in mm, the axis is z, the middle of the width lies at z = 0. The gear
has no bore and no undercut (from 17 teeth on at 20 degrees, or with a
profile shift that avoids it); its outline is radial from the axis, so the
two ends are fans of triangles.

`--shift` is the profile shift coefficient x (the tool is moved out by x
modules: thicker teeth, larger root circle), `--tip-diameter` a tip circle
other than the one that follows from the shift (shortened tips). `--turn`
turns the gear about its axis (degrees; half a pitch, 180/teeth, puts a gap
where a tooth was, for the partner of a pair) and `--centre` moves its axis.
`--shrink 0.98` scales the outline to 98 % about the axis: a pair then keeps
a gap in its mesh, which finite volumes and particles both need (Concli &
Gorla 2012).
"""
import argparse
import math
import struct


def outline(module, teeth, pressure_angle=20.0, addendum=1.0, dedendum=1.25, flank=5, shift=0.0, tip_diameter=None, turn=0.0, shrink=1.0, centre=(0.0, 0.0)):
    """Points (x, y) of the outline, counter-clockwise."""
    pitch, alpha = 0.5 * module * teeth, math.radians(pressure_angle)
    base, tip, root = pitch * math.cos(alpha), pitch + (addendum + shift) * module, pitch - (dedendum - shift) * module
    if tip_diameter is not None:
        tip = 0.5 * tip_diameter
    inv = lambda r: math.sqrt(max((r / base) ** 2 - 1, 0.0)) - math.acos(min(base / r, 1.0))
    # half the angle of the tooth at the radius r; the shift thickens it at the pitch circle
    half = lambda r: math.pi / (2 * teeth) + 2 * shift * math.tan(alpha) / teeth + inv(pitch) - inv(max(r, base))
    if half(tip) <= 0:
        raise SystemExit(f"the teeth are pointed below the tip circle of {2 * tip:g} mm: take a smaller tip diameter or shift")
    # the flank: an involute from the base circle on, radial below it
    start = max(root, base)
    radii = [start + (tip - start) * k / (flank - 1) for k in range(flank)]
    if root < base:
        radii = [root, *radii]
    points = []
    for t in range(teeth):
        middle = 2 * math.pi * t / teeth + math.radians(turn)
        gap = middle - math.pi / teeth
        polar = [(root, gap)] + [(r, middle - half(r)) for r in radii]
        polar += [(tip, middle)] + [(r, middle + half(r)) for r in reversed(radii)]
        points += [(r * math.cos(a), r * math.sin(a)) for r, a in polar]
    if shrink != 1.0 or tuple(centre) != (0.0, 0.0):
        points = [(shrink * x + centre[0], shrink * y + centre[1]) for x, y in points]
    return points


def triangles(points, width, centre=(0, 0)):
    """The closed surface: two ends and the flanks."""
    z = 0.5 * width
    cx, cy = centre
    out = []
    for (ax, ay), (bx, by) in zip(points, points[1:] + points[:1], strict=True):
        # (a radial piece of a flank has no area in the ends)
        if abs((ax - cx) * (by - cy) - (ay - cy) * (bx - cx)) > 1e-9 * math.hypot(ax - cx, ay - cy) * math.hypot(bx - cx, by - cy):
            out.append(((cx, cy, z), (ax, ay, z), (bx, by, z)))
            out.append(((cx, cy, -z), (bx, by, -z), (ax, ay, -z)))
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
    p.add_argument("--shift", type=float, default=0.0, help="profile shift coefficient x")
    p.add_argument("--tip-diameter", type=float, help="tip circle (mm), if not the one of the shift")
    p.add_argument("--turn", type=float, default=0.0, help="turn about the axis (degrees)")
    p.add_argument("--shrink", type=float, default=1.0, help="scale of the outline about the axis (0.98 for a pair)")
    p.add_argument("--centre", type=float, nargs=2, default=(0.0, 0.0), metavar=("X", "Y"), help="the axis (mm)")
    a = p.parse_args()
    centre = tuple(a.centre)
    points = outline(a.module, a.teeth, shift=a.shift, tip_diameter=a.tip_diameter, turn=a.turn, shrink=a.shrink, centre=centre)
    tris = triangles(points, a.width, centre if centre != (0.0, 0.0) else (0, 0))
    extra = "".join(f", {k} {v:g}" for k, v in (("shift", a.shift), ("turn", a.turn)) if v) + (f", shrunk to {a.shrink:g}" if a.shrink != 1.0 else "")
    write(a.out, tris, f"spur gear, module {a.module} mm, {a.teeth} teeth, width {a.width} mm{extra}")
    print(f"{a.out}: {len(tris)} triangles")


if __name__ == "__main__":
    main()
