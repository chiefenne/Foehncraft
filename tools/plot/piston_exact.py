"""The exact solutions of three piston flows of an ideal gas with constant
heat capacities, for the all-speed form on a deforming mesh (step 33,
stage AS4, check V7).

A piston pushed into a gas at rest at a constant speed drives a shock: the
state behind it and its speed follow from the jump conditions (a textbook
problem, e.g. Liepmann & Roshko 1957, Elements of Gasdynamics, section
3.2). A piston pulled away leaves a simple wave, exact for any piston
path that only speeds up (e.g. Landau & Lifshitz 1987, Fluid Mechanics,
section 101): a sound wave that leaves the piston at the time tau keeps
the velocity of the piston at that time and runs along a straight line. A
closed cylinder compressed slowly follows the isentrope p V^g = const.

Python only, no other module: the plot tool `tools.plot.piston_flow` and
the check command `tools/check/all_speed.py` both take the solutions from
here.

    python3 -m tools.plot.piston_exact RUN [RUN ...]

prints the numbers of runs of `examples/cases/flow/compressible_piston_*.toml`
against their exact solutions (which of the three a run is follows from
the constants of its case file); without a run it prints the three
solutions for the values of those cases.
"""

import math
import os
import sys
import tomllib

R_UNIVERSAL = 8.314462618


def piston_shock(speed, p1, t1, g, r_gas):
    """The shock ahead of a piston that moves at `speed` into a gas at rest
    (p1, t1): its Mach number, its speed, and the pressure, temperature and
    density behind it (the gas there moves with the piston)."""
    a1 = math.sqrt(g * r_gas * t1)
    b = speed * (g + 1.0) / (2.0 * a1)
    mach = 0.5 * (b + math.sqrt(b * b + 4.0))
    p2 = p1 * (1.0 + 2.0 * g / (g + 1.0) * (mach * mach - 1.0))
    rho2 = p1 / (r_gas * t1) * (g + 1.0) * mach * mach / ((g - 1.0) * mach * mach + 2.0)
    return {"mach": mach, "speed": mach * a1, "p": p2, "t": p2 / (rho2 * r_gas), "rho": rho2}


def piston_path(t, speed, ramp):
    """The place and the velocity of a piston that is pulled away from the
    gas (towards -x) from x = 0: its speed rises as speed (1 - cos(pi t/ramp))/2
    up to the time `ramp` and is `speed` from then on (`ramp` 0: at once)."""
    s = min(t, ramp)
    if ramp > 0.0:
        x = speed * (0.5 * s - ramp / (2.0 * math.pi) * math.sin(math.pi * s / ramp) + t - s)
        v = speed if t >= ramp else 0.5 * speed * (1.0 - math.cos(math.pi * s / ramp))
    else:
        x, v = speed * t, speed
    return -x, -v


def simple_wave(x, t, speed, ramp, p1, t1, g, r_gas):
    """(velocity, pressure, temperature) at (x, t) of the gas right of a
    piston pulled away as `piston_path` says: undisturbed ahead of the
    first sound wave x = a1 t; behind it the wave that left the piston at
    the time tau, x = X(tau) + (u + a)(t - tau) with u the velocity of the
    piston at tau and a = a1 + (g - 1) u/2."""
    a1 = math.sqrt(g * r_gas * t1)
    if t <= 0.0 or x >= a1 * t:
        return 0.0, p1, t1

    def ahead(tau):
        xp, up = piston_path(tau, speed, ramp)
        return xp + (up + a1 + 0.5 * (g - 1.0) * up) * (t - tau) - x

    # ahead(0) = a1 t - x > 0 and ahead(t) = X(t) - x <= 0 right of the piston
    lo, hi = 0.0, t
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if ahead(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    _, u = piston_path(0.5 * (lo + hi), speed, ramp)
    a = a1 + 0.5 * (g - 1.0) * u
    return u, p1 * (a / a1) ** (2.0 * g / (g - 1.0)), t1 * (a / a1) ** 2


def isentrope(ratio, p1, t1, g):
    """Pressure and temperature of a gas compressed without heat or
    friction from (p1, t1) to the volume V0/`ratio`."""
    return p1 * ratio**g, t1 * ratio ** (g - 1.0)


def read_table(path):
    """The rows of a csv output of a run as dicts of numbers (the comment
    lines of its head left out)."""
    with open(path, encoding="utf-8") as f:
        rows = [r for r in f.read().splitlines() if r and not r.startswith("#")]
    head = rows[0].split(",")
    return [dict(zip(head, map(float, r.split(",")))) for r in rows[1:]]


def setup(run):
    """What a run was set up with: the gas (g, r_gas), its start state (p1,
    t1), the operating pressure, the constants of the case file, the end
    time and the time step, and `kind`: "cycle" (a closed cylinder,
    constants `compression` and `period`), "expansion" (a piston pulled
    away, constants `speed` and `ramp`) or "shock" (a piston pushed in,
    constant `speed`)."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    gas = case["materials"][case["fluid"]["material"]]
    r_gas = R_UNIVERSAL / gas["molar_mass"]
    c = case.get("constants", {})
    kind = "cycle" if "compression" in c else "expansion" if "ramp" in c else "shock"
    p_op = case["fluid"].get("operating_pressure", 101325.0)
    return {
        "kind": kind,
        "g": gas["specific_heat"] / (gas["specific_heat"] - r_gas),
        "r_gas": r_gas,
        "cp": gas["specific_heat"],
        "p1": p_op,
        "t1": case["energy"]["initial"],
        "p_op": p_op,
        "constants": c,
        "end": case["time"]["end_time"],
        "dt": case["time"]["time_step"],
    }


def line(run, s):
    """The points of the line `axis` of a run: x, velocity, absolute
    pressure and temperature, from the piston to the far end."""
    pts = read_table(os.path.join(run, "line_axis.csv"))
    return [(q["x"], q["u"], q["p"] + s["p_op"], q["temperature"]) for q in pts]


def compare_shock(run, s=None):
    """A piston pushed in against the exact shock: `behind`, the mean
    pressure, velocity and temperature between the piston and the shock
    (the middle 70 % of that stretch) over the exact ones (the velocity
    over the speed of the piston); `shock_offset`, the distance of the
    shock from its exact place in cells (where the pressure crosses the
    mean of the two exact states); `overshoot`, the largest pressure above
    the exact one over the jump; `wall_heating`, the temperature of the
    first cell at the piston above the exact one (K)."""
    s = s or setup(run)
    speed = s["constants"]["speed"]
    ex = piston_shock(speed, s["p1"], s["t1"], s["g"], s["r_gas"])
    pts = line(run, s)
    xp, xs = speed * s["end"], ex["speed"] * s["end"]
    inside = [q for q in pts if xp + 0.15 * (xs - xp) < q[0] < xs - 0.15 * (xs - xp)]
    mean = [sum(q[i] for q in inside) / len(inside) for i in (1, 2, 3)]
    mid = 0.5 * (s["p1"] + ex["p"])
    offset = None
    for a, b in zip(pts, pts[1:]):
        if a[2] >= mid > b[2]:
            found = a[0] + (a[2] - mid) / (a[2] - b[2]) * (b[0] - a[0])
            offset = (found - xs) / (b[0] - a[0])
    return {
        "exact": ex,
        "piston": xp,
        "shock": xs,
        "behind": (mean[1] / ex["p"], mean[0] / speed, mean[2] / ex["t"]),
        "shock_offset": offset,
        "overshoot": (max(q[2] for q in pts) - ex["p"]) / (ex["p"] - s["p1"]),
        "wall_heating": pts[0][3] - ex["t"],
    }


def compare_expansion(run, s=None):
    """A piston pulled away against the exact simple wave: the mean and the
    largest difference of the pressure over p1 (`pressure_error`,
    `pressure_worst`), of the velocity (m/s) and of the temperature (K)
    over the points of the line; `piston`, the pressure of the first cell
    over the exact one at the piston; `entropy`, the smallest and the
    largest change of the entropy of the gas (J/(kg K)), which the exact
    flow keeps."""
    s = s or setup(run)
    c = s["constants"]
    pts = line(run, s)
    errors = [[], [], []]
    for x, u, p, t in pts:
        ue, pe, te = simple_wave(x, s["end"], c["speed"], c["ramp"], s["p1"], s["t1"], s["g"], s["r_gas"])
        errors[0].append(abs(p - pe) / s["p1"])
        errors[1].append(abs(u - ue))
        errors[2].append(abs(t - te))
    xp, up = piston_path(s["end"], c["speed"], c["ramp"])
    _, p_piston, t_piston = simple_wave(xp, s["end"], c["speed"], c["ramp"], s["p1"], s["t1"], s["g"], s["r_gas"])
    entropy = [s["cp"] * math.log(q[3] / s["t1"]) - s["r_gas"] * math.log(q[2] / s["p1"]) for q in pts]
    n = len(pts)
    return {
        "piston_place": xp,
        "piston_speed": up,
        "exact": (p_piston, t_piston),
        "pressure_error": sum(errors[0]) / n,
        "pressure_worst": max(errors[0]),
        "velocity_error": sum(errors[1]) / n,
        "velocity_worst": max(errors[1]),
        "temperature_error": sum(errors[2]) / n,
        "temperature_worst": max(errors[2]),
        "piston": pts[0][2] / p_piston,
        "entropy": (min(entropy), max(entropy)),
    }


def cycle(run, s=None):
    """The steps of a closed cylinder: (time, V0/V, pressure, temperature)
    from the volume of `history.csv` and the probe `gas` of `probes.csv`."""
    s = s or setup(run)
    volume = {int(r["step"]): r["volume"] for r in read_table(os.path.join(run, "history.csv"))}
    probe = read_table(os.path.join(run, "probes.csv"))
    ratio, period = (s["constants"][k] for k in ("compression", "period"))

    def height(t):
        return 1.0 - (1.0 - 1.0 / ratio) * (1.0 - math.cos(2.0 * math.pi * t / period)) / 2.0

    v0 = volume[int(probe[0]["step"])] / height(probe[0]["time"])
    return [(r["time"], v0 / volume[int(r["step"])], r["gas_p"], r["gas_T"]) for r in probe]


def compare_cycle(run, s=None):
    """A closed cylinder against the isentrope: `top`, pressure and
    temperature at the top dead centre (the step nearest to half the
    period) over the exact ones; `end`, the same at the last step;
    `isentrope`, the largest |p V^g / (p1 V0^g) - 1| of the steps."""
    s = s or setup(run)
    steps = cycle(run, s)
    half = 0.5 * s["constants"]["period"]
    top = min(steps, key=lambda q: abs(q[0] - half))

    def over(q):
        p, t = isentrope(q[1], s["p1"], s["t1"], s["g"])
        return q[2] / p, q[3] / t

    return {
        "exact": isentrope(s["constants"]["compression"], s["p1"], s["t1"], s["g"]),
        "top_state": (top[2], top[3]),
        "top": over(top),
        "end": over(steps[-1]),
        "isentrope": max(abs(over(q)[0] - 1.0) for q in steps),
    }


def first_law(run):
    """The first-law table of the run of a case (J): the work on the
    moving walls, the change of the content and the balance, from
    `flow.json`."""
    import json

    with open(os.path.join(run, "flow.json"), encoding="utf-8") as f:
        table = json.load(f)["solves"][0]["balance"]["first_law_run"][0]
    work = sum(r["value"] for r in table["rows"] if r["name"] == "work on the moving wall")
    return {"wall_work": work, "storage": table["storage"], "balance": table["balance"], "relative": table["relative"]}


def report(run):
    s = setup(run)
    name = os.path.basename(os.path.normpath(run))
    law = first_law(run)
    if s["kind"] == "shock":
        c = compare_shock(run, s)
        ex = c["exact"]
        print(f"{name}: piston pushed in at {s['constants']['speed']:.0f} m/s, shock Mach number {ex['mach']:.4f}")
        print(
            f"  behind the shock: p {c['behind'][0] * ex['p']:.0f} Pa (exact {ex['p']:.0f}), "
            f"u {c['behind'][1] * s['constants']['speed']:.2f} m/s, T {c['behind'][2] * ex['t']:.2f} K "
            f"(exact {ex['t']:.2f})"
        )
        print(
            f"  shock {c['shock_offset']:+.2f} cells from {c['shock']:.4f} m, overshoot "
            f"{100.0 * c['overshoot']:.1f} % of the jump, first cell at the piston {c['wall_heating']:+.1f} K"
        )
    elif s["kind"] == "expansion":
        c = compare_expansion(run, s)
        print(f"{name}: piston pulled away at {s['constants']['speed']:.0f} m/s, at {c['piston_place']:.3f} m")
        print(
            f"  mean differences: pressure {c['pressure_error']:.2e} p1 (largest {c['pressure_worst']:.2e}), "
            f"velocity {c['velocity_error']:.3f} m/s (largest {c['velocity_worst']:.2f}), "
            f"temperature {c['temperature_error']:.3f} K (largest {c['temperature_worst']:.2f})"
        )
        print(
            f"  at the piston p {c['piston'] * c['exact'][0]:.1f} Pa (exact {c['exact'][0]:.1f}); entropy "
            f"{c['entropy'][0]:+.2f} to {c['entropy'][1]:+.2f} J/(kg K)"
        )
    else:
        c = compare_cycle(run, s)
        print(f"{name}: closed cylinder, compression {s['constants']['compression']:.1f}")
        print(
            f"  top dead centre: p {c['top_state'][0]:.0f} Pa ({c['top'][0] - 1.0:+.2e} of the isentrope), "
            f"T {c['top_state'][1]:.2f} K ({c['top'][1] - 1.0:+.2e}); exact at the full compression "
            f"{c['exact'][0]:.0f} Pa, {c['exact'][1]:.2f} K"
        )
        print(f"  after the period: p {c['end'][0] - 1.0:+.2e}, T {c['end'][1] - 1.0:+.2e}; largest {c['isentrope']:.2e}")
    print(
        f"  first law of the run: work on the moving wall {law['wall_work']:+.6e} J, change of the content "
        f"{law['storage']:+.6e} J, balance {law['balance']:+.1e} J"
    )


def main():
    runs = sys.argv[1:]
    if not runs:
        r_gas = R_UNIVERSAL / 0.0289647
        g = 1005.0 / (1005.0 - r_gas)
        ex = piston_shock(200.0, 101325.0, 300.0, g, r_gas)
        print(f"gas: R = {r_gas:.4f} J/(kg K), gamma = {g:.7f}")
        print(
            f"piston pushed in at 200 m/s: shock Mach number {ex['mach']:.5f}, speed {ex['speed']:.3f} m/s, "
            f"behind it {ex['p']:.1f} Pa, {ex['t']:.3f} K, {ex['rho']:.5f} kg/m3"
        )
        u, p, t = simple_wave(-0.27, 0.002, 150.0, 0.0004, 101325.0, 300.0, g, r_gas)
        print(f"piston pulled away at 150 m/s: at the piston {u:.1f} m/s, {p:.1f} Pa, {t:.3f} K")
        p, t = isentrope(4.0, 101325.0, 300.0, g)
        print(f"closed cylinder compressed to a quarter: {p:.1f} Pa, {t:.3f} K")
    for run in runs:
        report(run)


if __name__ == "__main__":
    main()
