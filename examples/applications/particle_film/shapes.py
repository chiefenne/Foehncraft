"""The solid shapes of the particle film (gallery entry "Four liquids in one
film"): a gearbox with three shafts, four jars, and the printed part of a fan
housing with the path of the nozzle.

    python3 examples/applications/particle_film/shapes.py

Writes binary STL files in millimetres (`scale = 0.001` in the cases) and
`path.csv` (s, m) beside the case files. All shapes are generic.
"""

import math
import struct
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from tools.mesh import spur_gear_stl


def write(name, triangles):
    """A closed surface as binary STL; prints its volume as a check."""
    t = np.asarray(triangles, float)
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
    record = np.zeros(
        len(t), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]
    )
    record["n"], record["v"] = n, t
    (HERE / name).write_bytes(
        b"particle film, mm".ljust(80) + struct.pack("<I", len(t)) + record.tobytes()
    )
    volume = np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6
    print(f"{name}: {len(t)} triangles, {volume / 1000:.1f} cm3")


def convex_hull(points):
    """Counter-clockwise corners (monotone chain)."""
    p = sorted(map(tuple, points))

    def chain(q):
        out = []
        for c in q:
            while len(out) > 1:
                (ax, ay), (bx, by) = out[-2:]
                if (bx - ax) * (c[1] - ay) - (by - ay) * (c[0] - ax) > 1e-9:
                    break
                out.pop()
            out.append(c)
        return out[:-1]

    return np.array(chain(p) + chain(p[::-1]))


def gearbox():
    """Two gear pairs of module 3 on three shafts, 47:19 and 41:20 teeth."""
    first, second = math.radians(35), math.radians(100)
    b = 99 * np.array([math.cos(first), math.sin(first)])
    a = b + 91.5 * np.array([math.cos(second), math.sin(second)])

    def gear(name, teeth, width, z, centre, turn):
        outline = spur_gear_stl.outline(
            3, teeth, turn=turn, shrink=0.98, centre=tuple(centre)
        )
        t = np.array(
            spur_gear_stl.triangles(outline, width, tuple(centre)), float
        ).reshape(-1, 3, 3)
        t[:, :, 2] += z
        write(name, t)

    gear("gear_47.stl", 47, 24, 13, (0, 0), 35)
    gear("gear_19.stl", 19, 24, 13, b, 35 + 180 + 180 / 19)
    gear("gear_41.stl", 41, 20, -14, b, 100)
    gear("gear_20.stl", 20, 20, -14, a, 100 + 180 + 9)
    # the housing: 12 mm around the tips
    angle = np.radians(np.arange(0, 360, 2))
    circle = np.c_[np.cos(angle), np.sin(angle)]
    rim = convex_hull(
        np.vstack(
            [
                np.array(c) + (r + 12) * circle
                for c, r in (((0, 0), 73.5), (b, 64.5), (a, 33))
            ]
        )
    )
    centre, out = (50, 60), []
    for p, q in zip(rim, np.roll(rim, -1, 0), strict=True):
        out += [[(*p, -33), (*q, -33), (*q, 33)], [(*p, -33), (*q, 33), (*p, 33)]]
        out += [
            [(*centre, 33), (*p, 33), (*q, 33)],
            [(*centre, -33), (*q, -33), (*p, -33)],
        ]
    write("gearbox.stl", out)


def jars():
    """Four cups: 60 mm inside, wall and floor 8 mm, 90 mm apart."""
    profile, parts, out = [(0, 0), (38, 0), (38, 84), (30, 84), (30, 8), (0, 8)], 72, []
    for k in range(parts):
        u, v = (
            (math.cos(2 * math.pi * j / parts), math.sin(2 * math.pi * j / parts))
            for j in (k, k + 1)
        )
        for (r0, z0), (r1, z1) in pairwise(profile):
            q = [
                (r0 * u[0], r0 * u[1], z0),
                (r0 * v[0], r0 * v[1], z0),
                (r1 * v[0], r1 * v[1], z1),
                (r1 * u[0], r1 * u[1], z1),
            ]
            if r0 > 0:
                out.append([q[0], q[1], q[2]])
            if r1 > 0:
                out.append([q[0], q[2], q[3]])
    for i in range(4):
        write(f"jar_{i}.stl", np.array(out) + [-135 + 90 * i, 0, -8])


def along(points, step):
    """The line with equal steps, and its length."""
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(points, axis=0).T))]
    q = np.linspace(0, s[-1], int(s[-1] / step) + 1)
    return np.c_[np.interp(q, s, points[:, 0]), np.interp(q, s, points[:, 1])], s[-1]


def smooth(points, width=7):
    """A Gaussian along the line, its ends held."""
    reach = 4 * width
    weight = np.exp(-0.5 * (np.arange(-reach, reach + 1) / width) ** 2)
    held = np.pad(points, ((reach, reach), (0, 0)), mode="edge")
    return np.c_[
        [np.convolve(held[:, i], weight / weight.sum(), mode="valid") for i in (0, 1)]
    ].T


def fan_housing():
    """The spiral wall of a fan housing: the layers below as one solid, 8.4 mm
    wide and 5 mm high, and the path of the nozzle over it at 0.1 m/s."""
    angle = np.linspace(0.38, 2 * math.pi, 400)
    radius = 70 + 46 * angle / (2 * math.pi)
    x, y = radius * np.cos(angle), -radius * np.sin(angle)
    line = np.r_[[(x[0] + 2.5, -105)], np.c_[x, y], [(x[-1], -105)]]
    line, length = along(smooth(along(line, 1.0)[0]), 1.0)
    with open(HERE / "path.csv", "w") as f:
        f.write("t,x,y,z\n")
        f.writelines(
            f"{i * length / (len(line) - 1) / 100:.5f},{p[0] / 1000:.6f},{p[1] / 1000:.6f},0.0032\n"
            for i, p in enumerate(line)
        )
    tangent = np.gradient(line, axis=0)
    tangent /= np.hypot(*tangent.T)[:, None]
    normal, half = np.c_[-tangent[:, 1], tangent[:, 0]], 4.2
    left, right, out = line + half * normal, line - half * normal, []
    top, low = (lambda p: (*p, 0.0)), (lambda p: (*p, -5.0))
    for i in range(len(line) - 1):
        a, b, c, d = right[i], right[i + 1], left[i + 1], left[i]
        out += [
            [top(a), top(b), top(c)],
            [top(a), top(c), top(d)],
            [low(a), low(c), low(b)],
            [low(a), low(d), low(c)],
        ]
        out += [
            [low(a), low(b), top(b)],
            [low(a), top(b), top(a)],
            [low(c), low(d), top(d)],
            [low(c), top(d), top(c)],
        ]
    # the round ends
    for end, sign in ((0, -1), (-1, 1)):
        turn = np.linspace(-math.pi / 2, math.pi / 2, 17)[:, None]
        ring = line[end] + half * (
            sign * np.cos(turn) * tangent[end] + sign * np.sin(turn) * normal[end]
        )
        ring[0], ring[-1] = (
            (right[end], left[end]) if sign > 0 else (left[end], right[end])
        )
        for p, q in pairwise(ring):
            if not np.allclose(p, ring[0]):
                out += [[top(ring[0]), top(p), top(q)], [low(ring[0]), low(q), low(p)]]
            out += [[low(p), low(q), top(q)], [low(p), top(q), top(p)]]
    write("lower_layers.stl", out)


if __name__ == "__main__":
    gearbox()
    jars()
    fan_housing()
