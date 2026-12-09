"""The exact quasi-one-dimensional flow of an ideal gas through the
converging-diverging nozzle of step 33 (stage AS3, check V3): the
area-Mach relation, the isentropic ratios and the normal shock (Anderson
1995, Computational Fluid Dynamics, chapter 7).

The nozzle: A/A* = 1 + 2.2 (x/l - 1.5)^2 for 0 <= x <= 3 l. All positions
here are in units of l, all pressures in units of the total pressure of
the inlet. Python only, no other module: the plot tool
`tools.plot.nozzle_shock` and the check command `tools/check/all_speed.py`
both take the solution from here.
"""

import math

# the gas of the cases: the molar mass of dry air, c_p = 1005 J/(kg K)
R_GAS = 8.314462618 / 0.0289647
CP = 1005.0
GAMMA = CP / (CP - R_GAS)
# the total state of the inlet (Pa, K) and the length unit l (m)
P0 = 101325.0
T0 = 300.0
LENGTH_UNIT = 0.1
OUTLET = 3.0


def area(x):
    """A/A* of the nozzle at x."""
    return 1.0 + 2.2 * (x - 1.5) ** 2


def area_ratio(m, g=GAMMA):
    """A/A* of the Mach number."""
    return ((2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * m * m)) ** ((g + 1.0) / (2.0 * (g - 1.0))) / m


def mach_of_area(a, supersonic, g=GAMMA):
    """The Mach number of A/A* on the subsonic or the supersonic branch."""
    lo, hi = (1.0, 50.0) if supersonic else (1e-9, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (area_ratio(mid, g) > a) == supersonic:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def p_ratio(m, g=GAMMA):
    """p/p0 of the Mach number."""
    return (1.0 + 0.5 * (g - 1.0) * m * m) ** (-g / (g - 1.0))


def shock_p0(m1, g=GAMMA):
    """The total pressure behind a normal shock over the one in front."""
    return (((g + 1.0) * m1 * m1 / 2.0) / (1.0 + 0.5 * (g - 1.0) * m1 * m1)) ** (g / (g - 1.0)) * (
        (g + 1.0) / (2.0 * g * m1 * m1 - (g - 1.0))
    ) ** (1.0 / (g - 1.0))


def shock_m2(m1, g=GAMMA):
    """The Mach number behind a normal shock."""
    return math.sqrt((1.0 + 0.5 * (g - 1.0) * m1 * m1) / (g * m1 * m1 - 0.5 * (g - 1.0)))


def back_pressure_limits(g=GAMMA):
    """The back pressures between which a normal shock stands in the
    diverging part: (shock at the outlet, shock at the throat)."""
    ae = area(OUTLET)
    m1 = mach_of_area(ae, True, g)
    at_outlet = p_ratio(m1, g) * (1.0 + 2.0 * g / (g + 1.0) * (m1 * m1 - 1.0))
    return at_outlet, p_ratio(mach_of_area(ae, False, g), g)


def shock(pe, g=GAMMA):
    """(position, Mach number in front, p02/p01) of the normal shock for
    the back pressure `pe` at the outlet."""
    # (A_e/A*2)(p_e/p02) = p_e A_e/(p01 A*1) gives the Mach number of the
    # outlet (the left side falls with it on the subsonic branch)
    target = pe * area(OUTLET)
    lo, hi = 1e-6, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if area_ratio(mid, g) * p_ratio(mid, g) > target:
            lo = mid
        else:
            hi = mid
    p02 = pe / p_ratio(0.5 * (lo + hi), g)
    lo, hi = 1.0, 20.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if shock_p0(mid, g) > p02:
            lo = mid
        else:
            hi = mid
    m1 = 0.5 * (lo + hi)
    return 1.5 + math.sqrt((area_ratio(m1, g) - 1.0) / 2.2), m1, p02


def state(x, pe=None, g=GAMMA):
    """(Mach number, p/p01) at x: with a normal shock for the back pressure
    `pe`, or without one (supersonic to the outlet) for `pe = None`."""
    xs, _, p02 = shock(pe, g) if pe is not None else (math.inf, 0.0, 1.0)
    if x < xs:
        m = mach_of_area(area(x), x > 1.5, g)
        return m, p_ratio(m, g)
    # A*2 = A*1 p01/p02
    m = mach_of_area(area(x) * p02, False, g)
    return m, p02 * p_ratio(m, g)


def shock_pressures(pe, g=GAMMA):
    """p/p01 in front of and behind the shock for the back pressure `pe`."""
    _, m1, p02 = shock(pe, g)
    return p_ratio(m1, g), p02 * p_ratio(shock_m2(m1, g), g)


def mass_flow(throat_area, p0=P0, t0=T0, g=GAMMA, r=R_GAS):
    """The choked mass flow through the throat area (kg/s)."""
    return p0 * throat_area * math.sqrt(g / (r * t0)) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def read_line(path):
    """The points of a line output `line_<name>.csv` as a list of dicts of
    numbers (columns s, x, y, z, u, v, w, p, temperature; p is relative to
    the operating pressure)."""
    with open(path, encoding="utf-8") as f:
        rows = [r for r in f.read().splitlines() if r and not r.startswith("#")]
    head = rows[0].split(",")
    return [dict(zip(head, map(float, r.split(",")))) for r in rows[1:]]


def found_shock(points, pe, g=GAMMA):
    """Where the pressure of a line crosses the mean of the exact pressures
    in front of and behind the shock (in units of l), or None."""
    p1, p2 = shock_pressures(pe, g)
    mid = 0.5 * (p1 + p2)
    p = [(q["p"] + P0) / P0 for q in points]
    x = [q["x"] / LENGTH_UNIT for q in points]
    for i in range(len(x) - 1):
        if x[i] > 1.5 and p[i] < mid <= p[i + 1]:
            return x[i] + (mid - p[i]) / (p[i + 1] - p[i]) * (x[i + 1] - x[i])
    return None


if __name__ == "__main__":
    # Anderson's case: the shock at 2.1 l, Mach 2.07 in front, p02/p01 = 0.688
    print(shock(0.6784), back_pressure_limits(), mass_flow(0.5 * 0.001 * 0.01))
