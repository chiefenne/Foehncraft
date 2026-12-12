"""The exact solution of a shock tube: the Riemann problem of an ideal gas
with constant heat capacities (Toro 2009, Riemann Solvers and Numerical
Methods for Fluid Dynamics, chapter 4), step 33, stage AS3b, check V2.

Two states (density, velocity, pressure), left and right of x0 at t = 0.
The solution has a shock or a rarefaction on either side and a contact
surface between them, all straight lines from (x0, 0) in the x-t plane.
Python only, no other module: the plot tool `tools.plot.shock_flux` and
the check command `tools/check/all_speed.py` both take the solution from
here; the solver has the same solution as `[analytic] type = "shock-tube"`.

    python3 -m tools.plot.shock_tube_exact RUN [RUN ...]

prints the errors of runs against the exact solution (a run needs a line
output along the tube with the temperature, as the cases
`examples/cases/flow/shock_tube_*.toml` have it); without a run it prints
the pressure and the velocity between the waves of the five tests of Toro.
"""

import math
import os
import tomllib


def star(left, right, g):
    """The pressure and the velocity between the two waves.

    The root of f_L(p) + f_R(p) + u_R - u_L = 0, where f_K is the fall of
    the velocity across the wave of side K: a shock for p > p_K
    (Rankine-Hugoniot), a rarefaction otherwise (isentropic).
    """
    al = math.sqrt(g * left[2] / left[0])
    ar = math.sqrt(g * right[2] / right[0])
    du = right[1] - left[1]
    if not 2.0 * (al + ar) / (g - 1.0) > du:
        raise ValueError("the two states move apart so fast that a vacuum opens between them")

    def side(p, s, a):
        if p > s[2]:
            ak = 2.0 / ((g + 1.0) * s[0])
            bk = (g - 1.0) / (g + 1.0) * s[2]
            q = math.sqrt(ak / (p + bk))
            return (p - s[2]) * q, q * (1.0 - 0.5 * (p - s[2]) / (p + bk))
        ratio = p / s[2]
        return (
            2.0 * a / (g - 1.0) * (ratio ** ((g - 1.0) / (2.0 * g)) - 1.0),
            ratio ** (-(g + 1.0) / (2.0 * g)) / (s[0] * a),
        )

    z = (g - 1.0) / (2.0 * g)
    p = ((al + ar - 0.5 * (g - 1.0) * du) / (al / left[2] ** z + ar / right[2] ** z)) ** (1.0 / z)
    for _ in range(200):
        fl, dl = side(p, left, al)
        fr, dr = side(p, right, ar)
        new = max(p - (fl + fr + du) / (dl + dr), 1e-6 * p)
        change = abs(new - p) / (0.5 * (new + p))
        p = new
        if change < 1e-14:
            break
    fl, _ = side(p, left, al)
    fr, _ = side(p, right, ar)
    return p, 0.5 * (left[1] + right[1]) + 0.5 * (fr - fl)


def sample(left, right, g, xi):
    """(density, velocity, pressure) on the ray x/t = xi."""
    ps, us = star(left, right, g)
    gm, gp = g - 1.0, g + 1.0

    def half(s, sign):
        u, x, st = sign * s[1], sign * xi, sign * us
        a = math.sqrt(g * s[2] / s[0])
        ratio = ps / s[2]
        if ps > s[2]:
            speed = u - a * math.sqrt(gp / (2.0 * g) * ratio + gm / (2.0 * g))
            if x <= speed:
                out = (s[0], u, s[2])
            else:
                out = (s[0] * (ratio + gm / gp) / (gm / gp * ratio + 1.0), st, ps)
        else:
            head = u - a
            tail = st - a * ratio ** (gm / (2.0 * g))
            if x <= head:
                out = (s[0], u, s[2])
            elif x >= tail:
                out = (s[0] * ratio ** (1.0 / g), st, ps)
            else:
                c = 2.0 / gp + gm / (gp * a) * (u - x)
                out = (s[0] * c ** (2.0 / gm), 2.0 / gp * (a + 0.5 * gm * u + x), s[2] * c ** (2.0 * g / gm))
        return (out[0], sign * out[1], out[2])

    return half(left, 1.0) if xi <= us else half(right, -1.0)


def waves(left, right, g):
    """The speeds of the waves: a dictionary with `contact`, and for either
    side `shock` (one speed) or `head` and `tail` of its rarefaction."""
    ps, us = star(left, right, g)
    out = {"contact": us, "pressure": ps}
    for name, s, sign in (("left", left, 1.0), ("right", right, -1.0)):
        a = math.sqrt(g * s[2] / s[0])
        ratio = ps / s[2]
        u, st = sign * s[1], sign * us
        if ps > s[2]:
            speed = u - a * math.sqrt((g + 1.0) / (2.0 * g) * ratio + (g - 1.0) / (2.0 * g))
            out[name] = {"shock": sign * speed}
        else:
            out[name] = {"head": sign * (u - a), "tail": sign * (st - a * ratio ** ((g - 1.0) / (2.0 * g)))}
    return out


def tube(run):
    """The two states (density, velocity, absolute pressure), the ratio of
    the heat capacities, the gas constant, x0 and the operating pressure of
    a run, from the `[analytic]` table of its `case.resolved.toml`."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    a = case.get("analytic", {})
    if a.get("type") != "shock-tube":
        raise SystemExit(f"{run}: the case has no [analytic] type = \"shock-tube\"")
    r, g = a["gas_constant"], a["heat_capacity_ratio"]

    def state(side):
        p, t = a[f"{side}_pressure"], a[f"{side}_temperature"]
        return (p / (r * t), a.get(f"{side}_velocity", 0.0), p)

    return {
        "left": state("left"),
        "right": state("right"),
        "gamma": g,
        "gas_constant": r,
        "position": a.get("position", 0.0),
        "operating_pressure": case["fluid"]["operating_pressure"],
    }


def read_line(run, name="axis"):
    """The time (s) and the points of a line output of a run: dictionaries
    with x (m), density (kg/m3), velocity (m/s) and absolute pressure (Pa).
    The line file holds the pressure relative to the operating pressure
    and the temperature; the density is that of the ideal gas."""
    t = tube(run)
    path = os.path.join(run, f"line_{name}.csv")
    time, points, header = None, [], None
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                # `# time = 3.4e-4` (the TOML header of format 2)
                words = line[1:].replace("=", " ").split()
                if words[:1] == ["time"] and len(words) > 1:
                    time = float(words[1])
                continue
            cells = line.strip().split(",")
            if header is None:
                header = cells
                continue
            q = dict(zip(header, map(float, cells)))
            p = q["p"] + t["operating_pressure"]
            points.append(
                {
                    "x": q["x"],
                    "density": p / (t["gas_constant"] * q["temperature"]),
                    "velocity": q["u"],
                    "pressure": p,
                }
            )
    if time is None:
        raise SystemExit(f"{path} has no time in its header: is the run transient?")
    return time, points


def errors(run):
    """A run against the exact solution: the mean errors of the density,
    the velocity and the pressure along the tube, over the largest
    density, sound speed and pressure of the two states; where the shocks
    stand, in cells from the exact place; and the largest overshoot of the
    pressure behind a shock, over the jump of that shock."""
    t = tube(run)
    left, right, g, x0 = t["left"], t["right"], t["gamma"], t["position"]
    time, points = read_line(run)
    scale = (
        max(left[0], right[0]),
        max(math.sqrt(g * s[2] / s[0]) for s in (left, right)),
        max(left[2], right[2]),
    )
    sums = [0.0, 0.0, 0.0]
    exact = []
    for q in points:
        e = sample(left, right, g, (q["x"] - x0) / time)
        exact.append(e)
        for i, key in enumerate(("density", "velocity", "pressure")):
            sums[i] += abs(q[key] - e[i]) / scale[i]
    out = {
        "time": time,
        "points": len(points),
        "density": sums[0] / len(points),
        "velocity": sums[1] / len(points),
        "pressure": sums[2] / len(points),
        "shocks": [],
    }
    w = waves(left, right, g)
    h = (points[-1]["x"] - points[0]["x"]) / (len(points) - 1)
    for name, s in (("left", left), ("right", right)):
        if "shock" not in w[name]:
            continue
        xs = x0 + w[name]["shock"] * time
        jump = w["pressure"] - s[2]
        mid = s[2] + 0.5 * jump
        # where the pressure crosses the middle of the jump
        found = None
        for a, b in zip(points, points[1:]):
            if (a["pressure"] - mid) * (b["pressure"] - mid) <= 0.0 and abs(a["x"] - xs) < 0.1:
                found = a["x"] + (mid - a["pressure"]) / (b["pressure"] - a["pressure"]) * (b["x"] - a["x"])
        # the largest pressure above the plateau, on the side of the plateau
        behind = [q["pressure"] for q in points if (xs - q["x"] if name == "right" else q["x"] - xs) > 0.0]
        near = [
            q["pressure"]
            for q in points
            if 0.0 < (xs - q["x"] if name == "right" else q["x"] - xs) < 12.0 * h
        ]
        over = (max(near) - w["pressure"]) / jump if near and behind else 0.0
        out["shocks"].append(
            {
                "side": name,
                "exact": xs,
                "found": found,
                "cells_off": None if found is None else (found - xs) / h,
                "overshoot": max(over, 0.0),
            }
        )
    return out


def report(run):
    """One line for a run: the mean errors and the shocks."""
    e = errors(run)
    text = (
        f"{run}: t = {1000.0 * e['time']:.3f} ms, {e['points']} points; mean error of the density "
        f"{e['density']:.4f}, the velocity {e['velocity']:.4f}, the pressure {e['pressure']:.4f} "
        "(over the largest density, sound speed and pressure of the two states)"
    )
    for s in e["shocks"]:
        if s["cells_off"] is None:
            text += f"; {s['side']} shock not found"
        else:
            text += (
                f"; {s['side']} shock {s['cells_off']:+.2f} cells from x = {s['exact']:.4f} m, "
                f"overshoot {100.0 * s['overshoot']:.1f} % of its jump"
            )
    return text


if __name__ == "__main__":
    import sys

    # runs of a case with `[analytic] type = "shock-tube"` and a line
    # output along the tube: their errors against the exact solution
    for run in sys.argv[1:]:
        print(report(run))
    if len(sys.argv) > 1:
        sys.exit(0)
    # no run: the pressure and the velocity between the waves of the five
    # tests of Toro (2009), table 4.1, for gamma = 1.4
    for name, l, r in (
        ("1", (1.0, 0.0, 1.0), (0.125, 0.0, 0.1)),
        ("2", (1.0, -2.0, 0.4), (1.0, 2.0, 0.4)),
        ("3", (1.0, 0.0, 1000.0), (1.0, 0.0, 0.01)),
        ("4", (1.0, 0.0, 0.01), (1.0, 0.0, 100.0)),
        ("5", (5.99924, 19.5975, 460.894), (5.99242, -6.19633, 46.0950)),
    ):
        p, u = star(l, r, 1.4)
        print(f"test {name}: p* = {p:.6g}, u* = {u:.6g}")
