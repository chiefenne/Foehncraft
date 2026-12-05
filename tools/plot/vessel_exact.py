"""The exact emptying of a vessel through a choked nozzle (step 33, stage
AS4c, check V8).

A vessel of an ideal gas with adiabatic walls empties through a
converging-diverging nozzle into surroundings of a lower pressure. While
the nozzle is choked, the mass flow depends on the state of the vessel
only,

    m = rho0 a0 A* G,   G = (2/(g + 1))^((g + 1)/(2 (g - 1))),

and the gas that stays in the vessel expands along its isentrope. With the
mass rho0 V in front of the throat this is one equation for the state of
the vessel, with the solution (e.g. Thompson 1972, Compressible-Fluid
Dynamics, the discharge of a reservoir)

    p0(t)/p0(t1) = (1 + (g - 1)/2 (t - t1)/tau)^(-2 g/(g - 1)),
    T0(t)/T0(t1) = (1 + (g - 1)/2 (t - t1)/tau)^(-2),
    tau = V / (A* G a0(t1)),

from any time t1 at which the nozzle is choked. It holds as long as the
nozzle flow follows the vessel (the gas passes the nozzle in a time much
shorter than tau) and until the pressure of the vessel has fallen to
1/0.9933 of the back pressure for the nozzle of the cases, where the
throat stops being sonic.

V is the volume in front of the throat, with the converging part of the
nozzle counted by the mass it holds: the sum of the cell volumes times
rho/rho0 of the area-Mach relation (0.63 at the throat, 1 in the vessel).
`volume` takes it from the mesh file, so the mesh and the reference
cannot drift apart.

Python only, no other module: the plot tool `tools.plot.vessel_emptying`
and the check command `tools/check/all_speed.py` both take the solution
from here.
"""

import math

from tools.plot import nozzle_exact as ex


def wall(mesh):
    """The wall of a one-row nozzle mesh (`examples/meshes/nozzle.py`,
    `--ny 1`): the points (x, half height) from left to right."""
    with open(mesh, encoding="utf-8") as f:
        lines = f.read().splitlines()
    start = next(i for i, s in enumerate(lines) if s.startswith("NPOIN"))
    n = int(lines[start].split()[1])
    pts = [tuple(map(float, s.split()[:2])) for s in lines[start + 1 : start + 1 + n]]
    return sorted((x, y) for x, y in pts if y > 0.0)


def throat(points):
    """(x, half height) of the throat."""
    return min(points, key=lambda p: p[1])


def volume(points, depth, g=ex.GAMMA):
    """(V, A*): the volume in front of the throat that the emptying law
    takes (m3, the cells of the converging part weighted with rho/rho0 of
    the quasi-one-dimensional flow) and the throat area (m2), for the half
    nozzle of the mesh and the depth `depth` (m)."""
    xt, ht = throat(points)
    total = 0.0
    for (x0, h0), (x1, h1) in zip(points, points[1:]):
        if x1 > xt + 1e-12:
            break
        h = 0.5 * (h0 + h1)
        m = ex.mach_of_area(max(h / ht, 1.0), False, g)
        total += (x1 - x0) * h * depth * (1.0 + 0.5 * (g - 1.0) * m * m) ** (-1.0 / (g - 1.0))
    return total, ht * depth


def time_scale(v, throat_area, t0, g=ex.GAMMA, r=ex.R_GAS):
    """tau of the law (s) for the total temperature `t0` (K) of the vessel
    at the start of the law."""
    flow = (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
    return v / (throat_area * flow * math.sqrt(g * r * t0))


def law(t, tau, g=ex.GAMMA):
    """(p0/p0(t1), T0/T0(t1)) the time `t` (s) after t1."""
    base = 1.0 + 0.5 * (g - 1.0) * t / tau
    return base ** (-2.0 * g / (g - 1.0)), base**-2.0


def choked_down_to(back_pressure, g=ex.GAMMA):
    """The pressure of the vessel (in the unit of `back_pressure`) below
    which the throat of the nozzle of the cases is no longer sonic."""
    return back_pressure / ex.back_pressure_limits(g)[1]


def read_probe(path, name):
    """The rows of `probes.csv` as (time s, pressure Pa, temperature K) of
    the probe `name`."""
    with open(path, encoding="utf-8") as f:
        rows = [r for r in f.read().splitlines() if r and not r.startswith("#")]
    head = rows[0].split(",")
    i_t, i_p, i_temp = head.index("time"), head.index(f"{name}_p"), head.index(f"{name}_T")
    out = []
    for r in rows[1:]:
        c = r.split(",")
        out.append((float(c[i_t]), float(c[i_p]), float(c[i_temp])))
    return out


def compare(rows, v, throat_area, start, g=ex.GAMMA, r=ex.R_GAS):
    """The run against the law from the first row at or after the time
    `start` (s): a dict with `tau` (s), the largest relative deviations
    `pressure` and `temperature` of the rows after it, and the last row
    with its exact values (`end`: time, p, p exact, T, T exact)."""
    first = next(i for i, row in enumerate(rows) if row[0] >= start - 1e-12)
    t1, p1, temp1 = rows[first]
    tau = time_scale(v, throat_area, temp1, g, r)
    worst_p = worst_t = 0.0
    end = None
    for t, p, temp in rows[first:]:
        fp, ft = law(t - t1, tau, g)
        worst_p = max(worst_p, abs(p / (p1 * fp) - 1.0))
        worst_t = max(worst_t, abs(temp / (temp1 * ft) - 1.0))
        end = (t, p, p1 * fp, temp, temp1 * ft)
    return {"tau": tau, "start": (t1, p1, temp1), "pressure": worst_p, "temperature": worst_t, "end": end}


if __name__ == "__main__":
    import sys

    points = wall(sys.argv[1] if len(sys.argv) > 1 else "examples/meshes/nozzle_vessel.su2")
    v, a = volume(points, 0.01)
    print(v, a, time_scale(v, a, 300.0), choked_down_to(101325.0))
