"""The vanes of the flue gas channel as designs: a row placed by five numbers.

`place` writes a section file of KoflCraft with the vanes moved and turned,
`gaps` measures the room they leave, `ROW` names the five numbers of a row
with their bounds and `row` turns them into the place of every vane.
"""

from __future__ import annotations

import copy
import math

#: least room between two vanes and between a vane and a wall (m)
ROOM = 0.008

def _points(loop, step=0.002):
    """The outline as points, the arcs in pieces of `step`."""
    out = []
    for piece in loop:
        kind, d = next(iter(piece.items()))
        (x0, y0), (x1, y1) = d["from"], d["to"]
        if kind == "arc":
            cx, cy = d["centre"]
            a = math.atan2(y0 - cy, x0 - cx)
            b = math.atan2(y1 - cy, x1 - cx)
            if d["counter_clockwise"]:
                b += 2 * math.pi * (b <= a)
            else:
                b -= 2 * math.pi * (b >= a)
            r = math.hypot(x0 - cx, y0 - cy)
            n = max(6, math.ceil(abs(b - a) * r / step))
            out += [(cx + r * math.cos(a + (b - a) * i / n), cy + r * math.sin(a + (b - a) * i / n)) for i in range(n)]
        else:
            n = max(1, math.ceil(math.hypot(x1 - x0, y1 - y0) / step))
            out += [(x0 + (x1 - x0) * i / n, y0 + (y1 - y0) * i / n) for i in range(n)]
    return out

def _distance(a, b):
    """Distance of two closed outlines given by close points."""
    return min(math.hypot(p[0] - q[0], p[1] - q[1]) for p in a for q in b)

def _inside(p, loop):
    c = False
    for (x0, y0), (x1, y1) in zip(loop, loop[1:] + loop[:1]):
        if (y0 > p[1]) != (y1 > p[1]) and p[0] < x0 + (p[1] - y0) * (x1 - x0) / (y1 - y0):
            c = not c
    return c

def centre(loop):
    """The middle between the centres of nose and tail."""
    c = [p["arc"]["centre"] for p in loop if "arc" in p]
    return tuple(sum(v) / len(c) for v in zip(*c))

def place(section, poses):
    """The section with vane i at `poses[i]` = (x, y, turn in degrees, counter-clockwise from the drawn angle)."""
    s = copy.deepcopy(section)
    for i, (x, y, turn) in enumerate(poses):
        loop = s["loops"][i + 1]
        cx, cy = centre(loop)
        c, q = math.cos(math.radians(turn)), math.sin(math.radians(turn))

        def move(p):
            a, b = p[0] - cx, p[1] - cy
            return [x + c * a - q * b, y + q * a + c * b]

        for piece in loop:
            for d in piece.values():
                for k in ("from", "to", "centre"):
                    if k in d:
                        d[k] = move(d[k])
        # the ends of neighbouring pieces stay one point each
        for a, b in zip(loop, loop[1:] + loop[:1]):
            next(iter(b.values()))["from"] = list(next(iter(a.values()))["to"])
    return s

def gaps(section):
    """(smallest room between two vanes, smallest room to the wall); negative when a vane is outside."""
    wall = _points(section["loops"][0], 0.004)
    v = [_points(o) for o in section["loops"][1:]]
    w = min(_distance(p, wall) for p in v)
    if not all(_inside(p[0], wall) for p in v):
        w = -w
    b = 1.0
    for i in range(len(v)):
        for j in range(i + 1, len(v)):
            if _inside(v[i][0], v[j]) or _inside(v[j][0], v[i]):
                return -1.0, w
            b = min(b, _distance(v[i], v[j]))
    return b, w

#: the row: where the first and the last vane stand, how high, how the middle
#: one is turned, and by how much each vane is turned further than its left one
ROW = [
    dict(name="x_first", min=0.440, max=0.530),
    dict(name="x_last", min=0.630, max=0.730),
    dict(name="height", min=-0.170, max=-0.050),
    dict(name="turn", min=-45.0, max=45.0),
    dict(name="fan", min=-12.0, max=12.0),
]

def row(d):
    return [(d["x_first"] + i * (d["x_last"] - d["x_first"]) / 4, d["height"], d["turn"] + (i - 2) * d["fan"]) for i in range(5)]

DRAWN = dict(x_first=0.468082, x_last=0.668082, height=-0.075998, turn=0.0, fan=0.0)

#: every vane on its own: its place, its height and its turn
EACH = [
    p
    for i in range(5)
    for p in (
        dict(name=f"x_{i + 1}", min=0.42 + 0.0475 * i, max=0.55 + 0.0475 * i),
        dict(name=f"y_{i + 1}", min=-0.170, max=-0.050),
        dict(name=f"turn_{i + 1}", min=-90.0, max=45.0),
    )
]


def each(d):
    return [(d[f"x_{i}"], d[f"y_{i}"], d[f"turn_{i}"]) for i in range(1, 6)]


def as_each(d):
    """A row written in the numbers of `EACH`."""
    return {f"{k}_{i}": v for i, pose in enumerate(row(d), 1) for k, v in zip(("x", "y", "turn"), pose)}
