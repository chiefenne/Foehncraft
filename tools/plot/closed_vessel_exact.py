"""The exact end state of a closed vessel with heat release (step 33,
stage AS7, check V12): a uniform mixture of hydrogen, oxygen and an inert
gas in a closed, adiabatic, rigid vessel reacts by H2 + 1/2 O2 <=> H2O
until that reaction stands in equilibrium.

The vessel keeps its mass and volume, so the density ρ stays, and its
internal energy U = Σ Y_i u_i(T), u_i = h_i − R_i T with the absolute
enthalpy h_i of the NASA polynomials of the solver's species data
(formation included). The extent ξ (mol of H2 per kg) and the end
temperature are the solution of

    U(T, Y(ξ)) = U_0,
    [H2O] / ([H2] [O2]^(1/2)) = K_c(T) = K_p(T) (p°/(R T))^(−1/2),

with [X] = ρ Y_X/M_X (mol/m³), ln K_p = −Δ(g/(R T)), g/(R T) = h/(R T)
− s/R and p° = 101 325 Pa, the standard pressure of the data and of the
solver's equilibrium constants. The end pressure is p = ρ R/M T. A
mechanism whose reverse rates follow from these equilibrium constants
(the hydrogen step of `jones-lindstedt-4`) ends there; the way there
(the ignition delay) depends on the rates and is not checked here.

Python only, no other module.

    python3 -m tools.plot.closed_vessel_exact RUN [RUN ...]

prints a run's end state against the exact one; the case takes its start
from `[constants]` `p0` (absolute, Pa), `t0` (K) and the mass fractions
`y_<species>` of all species but the closure one. Without a run it prints
the end state of `examples/cases/flow/hydrogen_closed_vessel.toml`.
"""

import json
import math
import os

import tomllib

try:
    from tools.plot.two_gas_tube_exact import database
except ImportError:  # run as a script from this folder
    from two_gas_tube_exact import database

R = 8.314462618
P_STANDARD = 101325.0


def _poly(d, t):
    a = d[2][0] if t < d[1][1] else d[2][1]
    return a


def h_rt(d, t):
    """h/(R T) of a species (absolute: formation included)."""
    a = _poly(d, t)
    return (
        a[0]
        + t * (a[1] / 2 + t * (a[2] / 3 + t * (a[3] / 4 + t * a[4] / 5)))
        + a[5] / t
    )


def s_r(d, t):
    """s°/R of a species at the standard pressure."""
    a = _poly(d, t)
    return (
        a[0] * math.log(t)
        + t * (a[1] + t * (a[2] / 2 + t * (a[3] / 3 + t * a[4] / 4)))
        + a[6]
    )


def internal_energy(db, y, t):
    """U = Σ Y_i (h_i − R_i T) (J/kg)."""
    return sum(yi * R / db[n][0] * t * (h_rt(db[n], t) - 1.0) for n, yi in y.items())


def molar_mass(db, y):
    return 1.0 / sum(yi / db[n][0] for n, yi in y.items())


def end_state(y0, t0, p0, db=None):
    """The equilibrium end state: (T, p, Y) from the start (Y_0, T_0, p_0)."""
    db = db or database()
    y0 = dict(y0)
    for n in ("H2", "O2", "H2O"):
        y0.setdefault(n, 0.0)
    rho = p0 * molar_mass(db, y0) / (R * t0)
    u0 = internal_energy(db, y0, t0)
    m_h2, m_o2, m_h2o = db["H2"][0], db["O2"][0], db["H2O"][0]
    xi_max = min(y0["H2"] / m_h2, 2.0 * y0["O2"] / m_o2)

    def fractions(xi):
        y = dict(y0)
        y["H2"] = y0["H2"] - xi * m_h2
        y["O2"] = y0["O2"] - 0.5 * xi * m_o2
        y["H2O"] = y0["H2O"] + xi * m_h2o
        return y

    def temperature(y):
        lo, hi = 200.0, 6000.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if internal_energy(db, y, mid) > u0:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-10:
                break
        return 0.5 * (lo + hi)

    def gap(xi):
        y = fractions(xi)
        t = temperature(y)
        g = {n: h_rt(db[n], t) - s_r(db[n], t) for n in ("H2", "O2", "H2O")}
        ln_kc = -(g["H2O"] - g["H2"] - 0.5 * g["O2"]) - 0.5 * math.log(
            P_STANDARD / (R * t)
        )
        c = {n: rho * y[n] / db[n][0] for n in ("H2", "O2", "H2O")}
        return (
            math.log(c["H2O"]) - math.log(c["H2"]) - 0.5 * math.log(c["O2"]) - ln_kc,
            t,
            y,
        )

    # the quotient rises from 0 (no water) to infinity (a reactant gone)
    lo, hi = 1e-12 * xi_max, xi_max * (1.0 - 1e-15)
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if gap(mid)[0] > 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-15 * xi_max:
            break
    _, t, y = gap(0.5 * (lo + hi))
    return t, rho * R / molar_mass(db, y) * t, y


def vessel(run):
    """Start of a run from the `[constants]` of its `case.resolved.toml`."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    c = case["constants"]
    names = case["species"]["names"]
    closure = case["species"].get("closure") or names[-1]
    y = {n: c.get(f"y_{n}", 0.0) for n in names if n != closure}
    y[closure] = 1.0 - sum(y.values())
    return y, c["t0"], c["p0"], case["fluid"]["operating_pressure"]


def end_of_run(run):
    """The largest temperature, absolute pressure and mass fractions at the
    end of a run from its `flow.json` (`None` without the file)."""
    path = os.path.join(run, "flow.json")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        solve = json.load(f)["solves"][0]
    sc = {x["name"]: x for x in solve.get("scalars", [])}
    t = sc["temperature"]["max"]
    y = {n[2:]: x["max"] for n, x in sc.items() if n.startswith("Y_")}
    p = solve["density"]["compressible"]["pressure_max"]
    return t, p, y


def hydrogen_vessel():
    """Lean hydrogen and air (equivalence ratio 0.5) at 1000 K and 1 bar."""
    db = database()
    x = {"H2": 1.0, "O2": 1.0, "N2": 3.76}
    m = sum(x[n] * db[n][0] for n in x)
    y = {n: x[n] * db[n][0] / m for n in x}
    return y, 1000.0, 1.0e5


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 1:
        y, t0, p0 = hydrogen_vessel()
        t, p, ye = end_state(y, t0, p0)
        print(
            "start: "
            + ", ".join(f"Y_{n} = {v:.6f}" for n, v in y.items())
            + f", {t0} K, {p0:.0f} Pa"
        )
        print(
            f"end: T = {t:.3f} K, p = {p:.1f} Pa; "
            + ", ".join(f"Y_{n} = {v:.4e}" for n, v in ye.items())
        )
        sys.exit(0)
    for run in sys.argv[1:]:
        y, t0, p0, p_op = vessel(run)
        t, p, ye = end_state(y, t0, p0)
        text = (
            f"{run}: exact end T = {t:.3f} K, p = {p:.1f} Pa, Y_H2 = {ye['H2']:.4e}, "
            f"Y_H2O = {ye['H2O']:.6f}"
        )
        computed = end_of_run(run)
        if computed:
            tc, pc, yc = computed
            text += (
                f"; computed T = {tc:.3f} K ({tc - t:+.3f}), p = {pc:.1f} Pa "
                f"({pc / p - 1.0:+.1e}), Y_H2 = {yc.get('H2', 0.0):.4e} "
                f"({yc.get('H2', 0.0) / ye['H2'] - 1.0:+.1e}), Y_H2O = {yc.get('H2O', 0.0):.6f} "
                f"({yc.get('H2O', 0.0) - ye['H2O']:+.1e})"
            )
        print(text)
