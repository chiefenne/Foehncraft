"""The exact supersonic flow past a corner of a wall: the oblique shock of
a wedge and the expansion fan of Prandtl and Meyer (an ideal gas with
constant heat capacities, no viscosity; Anderson 2003, Modern Compressible
Flow, chapters 4 and 9; NACA Report 1135, 1953), step 33, stage AS3c,
check V5.

A uniform stream of Mach number M1 flows along a wall that turns by the
angle theta at a corner. Turning into the flow (theta > 0, a wedge) gives
a straight shock from the corner at the angle beta of the relation

    tan(theta) = 2 cot(beta) (M1^2 sin^2(beta) - 1) / (M1^2 (g + cos(2 beta)) + 2)

(the weak solution, the one a wedge in a free stream takes), with the
uniform state of the normal shock at Mach M1 sin(beta) behind it. Turning
away (theta < 0) gives a fan of straight rays from the corner, along each
of which the state is constant: the flow turns by delta where the
Prandtl-Meyer function nu(M) has risen by delta, and the ray of that state
stands at the Mach angle to the flow. Python only, no other module: the
plot tool `tools.plot.wedge_flow` and the check command
`tools/check/all_speed.py` both take the solution from here.

    python3 -m tools.plot.wedge_exact RUN [RUN ...]

prints the errors of runs of `examples/cases/flow/wedge_mach2.toml` and
`expansion_corner_mach2.toml` (or of cases like them: an inlet `inlet`
with velocity, pressure and temperature, the mesh of
`examples/meshes/wedge.py`, the line outputs `across` and `along`) against
the exact flow; without a run it prints the textbook numbers.
"""

import math
import os
import sys
import tomllib

R_UNIVERSAL = 8.314462618


def shock_angle(mach, theta, g):
    """The angle beta (rad) of the weak oblique shock that turns a stream
    of Mach number `mach` by `theta` (rad, > 0); ValueError when no
    attached shock turns the stream that far."""

    def turning(beta):
        s = math.sin(beta)
        return math.atan(
            2.0 / math.tan(beta) * (mach * mach * s * s - 1.0) / (mach * mach * (g + math.cos(2.0 * beta)) + 2.0)
        )

    # the largest turning lies between the Mach angle and 90 degrees
    lo, hi = math.asin(1.0 / mach), 0.5 * math.pi
    a, b = lo, hi
    for _ in range(200):
        m1, m2 = a + (b - a) / 3.0, b - (b - a) / 3.0
        if turning(m1) < turning(m2):
            a = m1
        else:
            b = m2
    peak = 0.5 * (a + b)
    if theta > turning(peak):
        raise ValueError(
            f"no attached shock turns Mach {mach:g} by {math.degrees(theta):g} degrees "
            f"(at most {math.degrees(turning(peak)):.2f})"
        )
    hi = peak
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if turning(mid) < theta:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def oblique_shock(mach, theta, g):
    """(beta, p2/p1, T2/T1, M2) of the weak oblique shock that turns a
    stream of Mach number `mach` by `theta` (rad, > 0)."""
    beta = shock_angle(mach, theta, g)
    n2 = (mach * math.sin(beta)) ** 2
    p = 1.0 + 2.0 * g / (g + 1.0) * (n2 - 1.0)
    rho = (g + 1.0) * n2 / ((g - 1.0) * n2 + 2.0)
    normal2 = (1.0 + 0.5 * (g - 1.0) * n2) / (g * n2 - 0.5 * (g - 1.0))
    return beta, p, p / rho, math.sqrt(normal2) / math.sin(beta - theta)


def prandtl_meyer(mach, g):
    """The Prandtl-Meyer function nu(M) (rad)."""
    k = math.sqrt((g + 1.0) / (g - 1.0))
    b = math.sqrt(mach * mach - 1.0)
    return k * math.atan(b / k) - math.atan(b)


def isentropic(m1, m2, g):
    """(p2/p1, T2/T1) between two Mach numbers of one streamline without a shock."""
    t = (1.0 + 0.5 * (g - 1.0) * m1 * m1) / (1.0 + 0.5 * (g - 1.0) * m2 * m2)
    return t ** (g / (g - 1.0)), t


def _root(f, lo, hi):
    """The root of the falling or rising function f between lo and hi."""
    rising = f(hi) > f(lo)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (f(mid) > 0.0) == rising:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def expansion(mach, delta, g):
    """(M2, p2/p1, T2/T1) behind the fan that turns a stream of Mach
    number `mach` away by `delta` (rad, > 0)."""
    nu = prandtl_meyer(mach, g) + delta
    limit = 0.5 * math.pi * (math.sqrt((g + 1.0) / (g - 1.0)) - 1.0)
    if nu >= limit:
        raise ValueError(f"a turn by {math.degrees(delta):g} degrees at Mach {mach:g} ends in a vacuum")
    m2 = _root(lambda m: prandtl_meyer(m, g) - nu, mach, 1e3)
    return (m2, *isentropic(mach, m2, g))


def state(x, y, mach, theta, g):
    """(p/p1, T/T1, Mach number, flow angle in rad) at the point (x, y)
    seen from the corner, the stream of Mach number `mach` along +x, the
    wall behind the corner turned by `theta` (rad; > 0 a wedge, < 0 an
    expansion corner). Points inside the wall give the state at the wall."""
    free = (1.0, 1.0, mach, 0.0)
    if theta == 0.0 or x <= 0.0 and y <= 0.0:
        return free
    phi = math.atan2(y, x)
    if theta > 0.0:
        beta, p, t, m2 = oblique_shock(mach, theta, g)
        return (p, t, m2, theta) if phi < beta else free
    mu1 = math.asin(1.0 / mach)
    if phi >= mu1:
        return free
    delta = -theta
    m2, p2, t2 = expansion(mach, delta, g)
    if phi <= math.asin(1.0 / m2) - delta:
        return p2, t2, m2, theta
    nu1 = prandtl_meyer(mach, g)
    # the ray of Mach number m stands at mu(m) - (nu(m) - nu1) to the stream
    m = _root(lambda m: math.asin(1.0 / m) - (prandtl_meyer(m, g) - nu1) - phi, mach, m2)
    return (*isentropic(mach, m, g), m, -(prandtl_meyer(m, g) - nu1))


def corner_of(mesh):
    """(x of the corner, the angle of the wall behind it in rad, the height
    of the top) of an SU2 mesh of `examples/meshes/wedge.py`: the lower wall
    is y = 0 up to the corner and a straight line behind it."""
    with open(mesh, encoding="utf-8") as f:
        rows = f.read().splitlines()
    start = next(i for i, r in enumerate(rows) if r.startswith("NPOIN="))
    n = int(rows[start].split("=")[1])
    low = {}
    top = 0.0
    for r in rows[start + 1 : start + 1 + n]:
        x, y = (float(v) for v in r.split()[:2])
        low[x] = min(low.get(x, y), y)
        top = max(top, y)
    xs = sorted(low)
    corner = max((x for x in xs if low[x] == 0.0 and x < xs[-1]), default=xs[0])
    return corner, math.atan2(low[xs[-1]], xs[-1] - corner), top


def read_line(path):
    """The points of a line output `line_<name>.csv` as dicts of numbers
    (columns s, x, y, z, u, v, w, p, temperature; p relative to the
    operating pressure)."""
    with open(path, encoding="utf-8") as f:
        rows = [r for r in f.read().splitlines() if r and not r.startswith("#")]
    head = rows[0].split(",")
    return [dict(zip(head, map(float, r.split(",")))) for r in rows[1:]]


def setup(run, mesh=None):
    """What a run was set up with: the Mach number, pressure (Pa) and
    temperature (K) of the inflow, the ratio g of the heat capacities, the
    gas constant, the operating pressure, and the corner of its mesh
    (x, angle, top). The mesh is the file the run names (relative to the
    folder the case was run from) or `mesh`."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    gas = case["materials"][case["fluid"]["material"]]
    r_gas = R_UNIVERSAL / gas["molar_mass"]
    g = gas["specific_heat"] / (gas["specific_heat"] - r_gas)
    inlet = case["boundary"]["inlet"]
    p_op = case["fluid"].get("operating_pressure", 101325.0)
    absolute = case["fluid"].get("pressure_values", "absolute") != "gauge"
    p1 = inlet["pressure"] + (0.0 if absolute else p_op)
    t1 = inlet["energy"]["temperature"]
    speed = math.sqrt(sum(v * v for v in inlet["velocity"]))
    mesh = mesh or case["mesh"]["file"]
    if not os.path.exists(mesh):
        raise SystemExit(
            f"{run}: its mesh {mesh} was not found from here; run this from the folder the case was run "
            "from, or give the mesh with --mesh FILE"
        )
    return {
        "mach": speed / math.sqrt(g * r_gas * t1),
        "p1": p1,
        "t1": t1,
        "g": g,
        "r_gas": r_gas,
        "p_op": p_op,
        "corner": corner_of(mesh),
    }


def compare(run, mesh=None):  # noqa: C901
    """The numbers of a run against the exact flow.

    On the line `across` (from the wall to the top, near the outlet) and
    the line `along` (through the wave, at a fixed height): the mean
    difference of the pressure over p1 (`pressure_error`), of the Mach
    number (`mach_error`) and of the flow angle in degrees
    (`angle_error`), each over all points of both lines. For a wedge also
    `shock_offset`, the distance of the shock from its exact place along
    each line in cell sizes `cell` (where the pressure crosses the mean of
    the two exact states), and `overshoot`, the largest pressure above the
    exact one behind the shock over the jump. `behind` holds the mean
    state of the points of `across` in the uniform flow behind the wave
    (p/p1, T/T1, Mach number, angle in degrees) and `exact` the same of
    the exact flow.
    """
    s = setup(run, mesh)
    xc, theta, _ = s["corner"]
    g, mach = s["g"], s["mach"]

    def numbers(q):
        speed = math.hypot(q["u"], q["v"])
        return (
            (q["p"] + s["p_op"]) / s["p1"],
            q["temperature"] / s["t1"],
            speed / math.sqrt(g * s["r_gas"] * q["temperature"]),
            math.atan2(q["v"], q["u"]),
        )

    lines = {name: read_line(os.path.join(run, f"line_{name}.csv")) for name in ("across", "along")}
    errors = [0.0, 0.0, 0.0]
    count = 0
    for pts in lines.values():
        for q in pts:
            have = numbers(q)
            want = state(q["x"] - xc, q["y"], mach, theta, g)
            for i, k in enumerate((0, 2, 3)):
                errors[i] += abs(have[k] - want[k])
            count += 1
    out = {
        "mach": mach,
        "angle": math.degrees(theta),
        "pressure_error": errors[0] / count,
        "mach_error": errors[1] / count,
        "angle_error": math.degrees(errors[2] / count),
    }
    # the uniform state behind the wave: the points of `across` below the
    # last ray (a shock: below it by a tenth of the height it stands at)
    across = lines["across"]
    if theta > 0.0:
        beta, p2, t2, m2 = oblique_shock(mach, theta, g)
        edge = math.tan(beta - 0.1 * (beta - theta))
    else:
        m2, p2, t2 = expansion(mach, -theta, g)
        edge = math.tan(math.asin(1.0 / m2) + theta - math.radians(1.0))
    inside = [numbers(q) for q in across if q["y"] < (q["x"] - xc) * edge]
    # without the row of cells at the wall
    inside = inside[max(1, len(inside) // 10) :]
    if inside:
        mean = [sum(v[i] for v in inside) / len(inside) for i in range(4)]
        out["behind"] = (mean[0], mean[1], mean[2], math.degrees(mean[3]))
    out["exact"] = (p2, t2, m2, math.degrees(theta))
    if theta > 0.0:
        mid = 0.5 * (1.0 + p2)
        offsets = []
        for name, axis in (("across", "y"), ("along", "x")):
            pts = lines[name]
            ratio = [(q["p"] + s["p_op"]) / s["p1"] for q in pts]
            step = abs(pts[1][axis] - pts[0][axis])
            exact_at = (
                (pts[0]["x"] - xc) * math.tan(beta) if axis == "y" else xc + pts[0]["y"] / math.tan(beta)
            )
            for i in range(len(pts) - 1):
                a, b = ratio[i], ratio[i + 1]
                if (a - mid) * (b - mid) <= 0.0 and a != b:
                    found = pts[i][axis] + (mid - a) / (b - a) * (pts[i + 1][axis] - pts[i][axis])
                    offsets.append((found - exact_at, step))
                    break
        out["shock_offsets"] = [o for o, _ in offsets]
        out["overshoot"] = max(
            ((q["p"] + s["p_op"]) / s["p1"] - p2) / (p2 - 1.0) for pts in lines.values() for q in pts
        )
    return out


def report(run, mesh=None):
    c = compare(run, mesh)
    name = os.path.basename(os.path.normpath(run))
    kind = "wedge" if c["angle"] > 0.0 else "expansion corner"
    print(f"{name}: Mach {c['mach']:.3f}, {kind} of {abs(c['angle']):.2f} degrees")
    print(
        f"  mean errors on the two lines: pressure {c['pressure_error']:.4f} p1, "
        f"Mach number {c['mach_error']:.4f}, flow angle {c['angle_error']:.3f} degrees"
    )
    e = c["exact"]
    print(f"  exact behind the wave:  p/p1 {e[0]:.4f}, T/T1 {e[1]:.4f}, Mach {e[2]:.4f}, angle {e[3]:.3f}")
    if "behind" in c:
        b = c["behind"]
        print(f"  found behind the wave:  p/p1 {b[0]:.4f}, T/T1 {b[1]:.4f}, Mach {b[2]:.4f}, angle {b[3]:.3f}")
    if "shock_offsets" in c:
        offs = ", ".join(f"{o * 1000.0:+.1f} mm" for o in c["shock_offsets"])
        print(f"  shock from its exact place (across, along): {offs}; overshoot {100.0 * c['overshoot']:.1f} % of the jump")


if __name__ == "__main__":
    args = sys.argv[1:]
    mesh = None
    if "--mesh" in args:
        mesh = args[args.index("--mesh") + 1]
        del args[args.index("--mesh") : args.index("--mesh") + 2]
    if not args:
        # Anderson's examples: Mach 2 and 3 at wedges, Mach 1.5 and 2 at corners
        for m, deg in [(2.0, 10.0), (3.0, 20.0), (2.0, 20.0)]:
            b, p, t, m2 = oblique_shock(m, math.radians(deg), 1.4)
            print(f"wedge {deg:g} deg at Mach {m:g}: beta {math.degrees(b):.3f} deg, p2/p1 {p:.4f}, T2/T1 {t:.4f}, M2 {m2:.4f}")
        for m, deg in [(1.5, 15.0), (2.0, 10.0)]:
            m2, p, t = expansion(m, math.radians(deg), 1.4)
            print(f"corner {deg:g} deg at Mach {m:g}: nu1 {math.degrees(prandtl_meyer(m, 1.4)):.3f} deg, M2 {m2:.4f}, p2/p1 {p:.4f}, T2/T1 {t:.4f}")
    for run in args:
        report(run, mesh)
