"""Writes the closed surface with two hills that honey is poured onto
(examples/cases/pour/two_hills.stl, step 42, PO6).

    python3 -m tools.mesh.pour_hills_stl examples/cases/pour/two_hills.stl

A tile of 220 mm by 160 mm in metres, its top 0 to 18 mm high, its bottom
10 mm below. Binary STL.
"""

import struct
import sys

import numpy as np

LOW, HIGH, STEP, BOTTOM = (-0.120, -0.080), (0.100, 0.080), 0.01, -0.010


def height(x, y):
    """Two round hills and the valley between them (m)."""
    a = 0.018 * np.exp(-(((x + 0.040) / 0.026) ** 2 + ((y + 0.008) / 0.030) ** 2))
    b = 0.012 * np.exp(-(((x - 0.038) / 0.030) ** 2 + ((y - 0.014) / 0.024) ** 2))
    return a + b


def triangles():
    nx, ny = (round((HIGH[i] - LOW[i]) / STEP) for i in (0, 1))
    x, y = np.linspace(LOW[0], HIGH[0], nx + 1), np.linspace(LOW[1], HIGH[1], ny + 1)
    gx, gy = np.meshgrid(x, y, indexing="ij")
    top, low = np.stack([gx, gy, height(gx, gy)], -1), np.stack([gx, gy, np.full_like(gx, BOTTOM)], -1)
    out = []

    def quads(a, b, c, d):
        """Two triangles each, seen counter-clockwise from outside."""
        out.append(np.stack([a, b, c], -2).reshape(-1, 3, 3))
        out.append(np.stack([a, c, d], -2).reshape(-1, 3, 3))

    quads(top[:-1, :-1], top[1:, :-1], top[1:, 1:], top[:-1, 1:])
    quads(low[:-1, :-1], low[:-1, 1:], low[1:, 1:], low[1:, :-1])
    quads(low[:-1, 0], low[1:, 0], top[1:, 0], top[:-1, 0])
    quads(low[1:, -1], low[:-1, -1], top[:-1, -1], top[1:, -1])
    quads(low[0, 1:], low[0, :-1], top[0, :-1], top[0, 1:])
    quads(low[-1, :-1], low[-1, 1:], top[-1, 1:], top[-1, :-1])
    return np.concatenate(out)


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    t = triangles()
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    record = np.zeros(len(t), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    record["n"], record["v"] = n, t
    with open(sys.argv[1], "wb") as f:
        f.write(b"two hills, metres".ljust(80) + struct.pack("<I", len(t)) + record.tobytes())
    volume = np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6
    print(f"{sys.argv[1]}: {len(t)} triangles, {1e6 * volume:.1f} cm3")


if __name__ == "__main__":
    main()
