"""The exact end state of a hydrogen deflagration in a closed box (relief
valve plan, stage RV4, case `hydrogen_deflagration_closed_box.toml`).

The box is closed, rigid and adiabatic: it keeps its mass, its volume and
its internal energy U = Σ Y_i u_i(T), u_i = h_i − R_i T with the absolute
enthalpies of the NASA polynomials of the solver's species data. The
flame-speed model burns by the one step H2 + 1/2 O2 -> H2O to completion
(no dissociation), so once all the hydrogen has burnt the gas at rest has
one temperature and one pressure: the adiabatic isochoric complete
combustion state (AICC). The start is integrated over the cells of the
case (the burnt kernel of the ignition included), from its `[constants]`
`p0`, `t0`, `tb`, `y_*`, `yb_*` and its kernel expression.

Python only, no other module.

    python3 -m tools.plot.deflagration_vessel_exact [RUN]

prints the exact end state, and with a run its end pressure against it.
"""

import json
import math
import os
import sys

import tomllib

try:
    from tools.plot.closed_vessel_exact import R, internal_energy, molar_mass
    from tools.plot.two_gas_tube_exact import database
except ImportError:  # run as a script from this folder
    from closed_vessel_exact import R, internal_energy, molar_mass
    from two_gas_tube_exact import database

CASE = os.path.join("examples", "cases", "flow", "hydrogen_deflagration_closed_box.toml")


def kernel(x, y):
    r = math.sqrt((x - 0.3) ** 2 + (y - 0.35) ** 2)
    return 0.5 * (1.0 - math.tanh((r - 0.05) / 0.01))


def start_cells(case):
    """Per cell (volume, Y, T, p) of the start of the case."""
    c = case["constants"]
    gen = case["mesh"]["generate"]
    (lx, ly, lz), (nx, ny, _) = gen["upper"], gen["cells"]
    vol = lx / nx * ly / ny * lz
    out = []
    for i in range(nx):
        for j in range(ny):
            b = kernel((i + 0.5) * lx / nx, (j + 0.5) * ly / ny)
            y = {
                "H2": c["y_H2"] * (1.0 - b),
                "O2": c["y_O2"] + (c["yb_O2"] - c["y_O2"]) * b,
                "H2O": c["yb_H2O"] * b,
            }
            y["N2"] = 1.0 - sum(y.values())
            out.append((vol, y, c["t0"] + (c["tb"] - c["t0"]) * b, c["p0"]))
    return out


def end_state(cells, db=None):
    """(T, p, Y) of the box once all its hydrogen has burnt."""
    db = db or database()
    mass, energy, volume = 0.0, 0.0, 0.0
    ym = {}
    for v, y, t, p in cells:
        rho = p * molar_mass(db, y) / (R * t)
        m = rho * v
        mass += m
        volume += v
        energy += m * internal_energy(db, y, t)
        for n, yi in y.items():
            ym[n] = ym.get(n, 0.0) + m * yi
    y = {n: v / mass for n, v in ym.items()}
    xi = min(y["H2"] / db["H2"][0], 2.0 * y["O2"] / db["O2"][0])
    y["H2"] -= xi * db["H2"][0]
    y["O2"] -= 0.5 * xi * db["O2"][0]
    y["H2O"] += xi * db["H2O"][0]
    u = energy / mass
    lo, hi = 200.0, 6000.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if internal_energy(db, y, mid) > u:
            hi = mid
        else:
            lo = mid
    t = 0.5 * (lo + hi)
    rho = mass / volume
    return t, rho * R / molar_mass(db, y) * t, y


def end_pressure(run):
    """The mean absolute pressure at the end of a run (from `flow.json`)."""
    path = os.path.join(run, "flow.json")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        comp = json.load(f)["solves"][0]["density"]["compressible"]
    lo, hi = comp["pressure_min"], comp["pressure_max"]
    return comp.get("pressure_mean", 0.5 * (lo + hi)), lo, hi


def main(argv):
    run = argv[1] if len(argv) > 1 else None
    path = os.path.join(run, "case.resolved.toml") if run else CASE
    with open(path, "rb") as f:
        case = tomllib.load(f)
    t, p, y = end_state(start_cells(case))
    print(
        f"AICC (complete combustion): T = {t:.1f} K, p = {p:.0f} Pa ({p / 1e5:.3f} bar), "
        + ", ".join(f"Y_{n} = {v:.5f}" for n, v in y.items())
    )
    if run:
        got = end_pressure(run)
        if got is None:
            print(f"{run}: no flow.json")
            return 1
        pm, lo, hi = got
        print(
            f"{run}: end pressure {pm:.0f} Pa ({pm / p - 1.0:+.2%}), range [{lo:.0f}, {hi:.0f}] Pa"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
