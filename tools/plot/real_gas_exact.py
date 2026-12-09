"""Exact solutions of a real gas with a cubic equation of state: the shock
tube (the Riemann problem) and the quasi-one-dimensional nozzle, step 33,
stage AS4b, check V15 (c).

The gas: the equation of Peng and Robinson (1976) or of Soave (1972) with
the critical temperature, the critical pressure and the acentric factor,
and a constant ideal-gas heat capacity c_p^ig, as the solver takes them
from a material with `density = { form = "peng-robinson", ... }` and a
number for `specific_heat`. The thermodynamics come from the residual
Helmholtz energy of the equation, written out here on their own (the
solver has its own kernel, `crates/foehncraft-kernels/src/cubic.rs`):

    a_r(T, v) = -R T ln(1 - b/v) - a(T)/((d1 - d2) b) ln((v + d1 b)/(v + d2 b))

per mole, with p = R T/v - da_r/dv, s_r = -da_r/dT, h - h_ig = a_r + T s_r
+ p v - R T, s - s_ig(T, p) = s_r + R ln Z, c_v - c_v^ig = -T d2a_r/dT2.

The shock tube (Toro 2009, chapter 4, for a general equation of state as
in Colella & Glaz 1985 and Quartapelle et al. 2003): across a shock the
Rankine-Hugoniot conditions, h - h_K = (p - p_K)(1/rho + 1/rho_K)/2 and
the velocity jump sqrt((p - p_K)(1/rho_K - 1/rho)); across a rarefaction
the isentrope with du = -dp/(rho c) (left wave) and the fan u - c = x/t.
The nozzle: the isentrope of the total state, the mass flux of the throat
at Mach 1, and with a back pressure a normal shock where the subsonic
isentrope behind it meets the outlet pressure.

Python only, no other module (the plot tools draw with matplotlib).

    python3 -m tools.plot.real_gas_exact RUN [RUN ...]

prints the errors of runs (shock tube or nozzle, from the case of the
run) against the exact solution; without a run it prints the states of
the cases `examples/cases/flow/real_gas_*.toml`.
"""

import math
import os
import sys
from itertools import pairwise

import tomllib

R_UNIV = 8.314462618

# the Gauss-Legendre rule of five points on [-1, 1]
GAUSS = [
    (0.0, 0.5688888888888889),
    (-0.5384693101056831, 0.4786286704993665),
    (0.5384693101056831, 0.4786286704993665),
    (-0.9061798459386640, 0.2369268850561891),
    (0.9061798459386640, 0.2369268850561891),
]


def brent(f, a, b, tol=1e-14, it=200):
    """A root of f in [a, b] (f(a), f(b) of opposite signs): bisection
    with the secant step where it stays inside the bracket."""
    fa, fb = f(a), f(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    if fa * fb > 0.0:
        raise ValueError(f"no sign change in [{a}, {b}]: {fa}, {fb}")
    for _ in range(it):
        m = 0.5 * (a + b)
        x = b - fb * (b - a) / (fb - fa) if fb != fa else m
        if not (min(a, b) < x < max(a, b)) or abs(x - m) > 0.5 * abs(b - a):
            x = m
        fx = f(x)
        if fx == 0.0:
            return x
        if fa * fx < 0.0:
            b, fb = x, fx
        else:
            a, fa = x, fx
        # a bisection step as well, so the bracket always halves
        m = 0.5 * (a + b)
        fm = f(m)
        if fa * fm < 0.0:
            b, fb = m, fm
        else:
            a, fa = m, fm
        if abs(b - a) <= tol * max(abs(a), abs(b)):
            break
    return 0.5 * (a + b)


class Gas:
    """A gas with a cubic equation of state and a constant c_p^ig."""

    def __init__(self, equation, tc, pc, omega, molar_mass, cp_ig, p_op=1e5, t_ref=298.15):
        if equation == "peng-robinson":
            self.d1, self.d2 = 1.0 + math.sqrt(2.0), 1.0 - math.sqrt(2.0)
            self.oa, self.ob = 0.45723552892138218938, 0.077796073903888455972
            self.kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
            if omega > 0.491:
                self.kappa = 0.379642 + 1.48503 * omega - 0.164423 * omega**2 + 0.016666 * omega**3
        elif equation == "soave-redlich-kwong":
            self.d1, self.d2 = 1.0, 0.0
            c = 2.0 ** (1.0 / 3.0) - 1.0
            self.oa, self.ob = 1.0 / (9.0 * c), c / 3.0
            self.kappa = 0.480 + 1.574 * omega - 0.176 * omega**2
        else:
            raise ValueError(f"unknown equation {equation}")
        self.equation = equation
        self.tc, self.pc, self.omega, self.mm = tc, pc, omega, molar_mass
        self.r = R_UNIV / molar_mass
        self.cp_ig = cp_ig
        self.p_op, self.t_ref = p_op, t_ref
        self.b = self.ob * R_UNIV * tc / pc

    def a(self, t):
        """a(T) and its first and second derivatives."""
        ac = self.oa * (R_UNIV * self.tc) ** 2 / self.pc
        k = self.kappa
        sq = math.sqrt(t / self.tc)
        al = 1.0 + k * (1.0 - sq)
        d_al = -k / (2.0 * math.sqrt(t * self.tc))
        dd_al = k / (4.0 * math.sqrt(self.tc) * t**1.5)
        return ac * al * al, ac * 2.0 * al * d_al, ac * 2.0 * (d_al * d_al + al * dd_al)

    def z_roots(self, p, t):
        """The real roots Z > B of the cubic in Z."""
        a, _, _ = self.a(t)
        A = a * p / (R_UNIV * t) ** 2
        B = self.b * p / (R_UNIV * t)
        u, w = self.d1 + self.d2, self.d1 * self.d2
        c2 = -(1.0 + B - u * B)
        c1 = A + w * B * B - u * B - u * B * B
        c0 = -(A * B + w * B * B + w * B**3)
        # depressed cubic x^3 + P x + Q with Z = x - c2/3
        P = c1 - c2 * c2 / 3.0
        Q = 2.0 * c2**3 / 27.0 - c2 * c1 / 3.0 + c0
        disc = (Q / 2.0) ** 2 + (P / 3.0) ** 3
        if disc > 0.0:
            s = math.sqrt(disc)
            x = math.copysign(abs(-Q / 2.0 + s) ** (1 / 3), -Q / 2.0 + s) + math.copysign(
                abs(-Q / 2.0 - s) ** (1 / 3), -Q / 2.0 - s
            )
            roots = [x]
        else:
            m = 2.0 * math.sqrt(-P / 3.0)
            th = math.acos(max(-1.0, min(1.0, 3.0 * Q / (P * m)))) / 3.0
            roots = [m * math.cos(th - 2.0 * math.pi * k / 3.0) for k in range(3)]
        out = []
        for x in roots:
            z = x - c2 / 3.0
            # one Newton step on the full cubic for the last digits
            f = z**3 + c2 * z * z + c1 * z + c0
            df = 3 * z * z + 2 * c2 * z + c1
            if df != 0.0:
                z -= f / df
            if z > B:
                out.append(z)
        return out, A, B

    def residual(self, t, v):
        """a_r, s_r = -da_r/dT, -T d2a_r/dT2 and the pressure derivatives
        (per mole)."""
        a, da, dda = self.a(t)
        b, d1, d2 = self.b, self.d1, self.d2
        lam = math.log((v + d1 * b) / (v + d2 * b)) / ((d1 - d2) * b)
        a_r = -R_UNIV * t * math.log(1.0 - b / v) - a * lam
        s_r = R_UNIV * math.log(1.0 - b / v) + da * lam
        cv_r = -t * (-dda * lam)
        D = (v + d1 * b) * (v + d2 * b)
        dp_dt = R_UNIV / (v - b) - da / D
        dp_dv = -R_UNIV * t / (v - b) ** 2 + a * (2.0 * v + (d1 + d2) * b) / D**2
        return a_r, s_r, cv_r, dp_dt, dp_dv

    def state(self, p, t):
        """A dict of the state at (p, T): rho, h, s, c, cp, z (per kg), or
        None where the equation has no gas state."""
        if not (p > 0.0 and t > 0.0):
            return None
        zs, _, _ = self.z_roots(p, t)
        if not zs:
            return None
        best = None
        for z in zs:
            v = z * R_UNIV * t / p
            a_r, s_r, cv_r, dp_dt, dp_dv = self.residual(t, v)
            # the molar Gibbs energy of departure: a_r + p v - R T - R T ln Z
            g = a_r + p * v - R_UNIV * t - R_UNIV * t * math.log(z)
            if best is None or g < best[0]:
                best = (g, z, v, a_r, s_r, cv_r, dp_dt, dp_dv)
        _, z, v, a_r, s_r, cv_r, dp_dt, dp_dv = best
        if dp_dv >= 0.0:
            return None
        mm = self.mm
        h_dep = (a_r + t * s_r + p * v - R_UNIV * t) / mm
        s_dep = (s_r + R_UNIV * math.log(z)) / mm
        cv = self.cp_ig - self.r + cv_r / mm
        cp = cv + (-t * dp_dt**2 / dp_dv) / mm
        rho = mm / v
        drho_dp = -mm / (v * v * dp_dv)
        c = math.sqrt(cp / cv / drho_dp)
        h = self.cp_ig * (t - self.t_ref) + h_dep
        s = self.cp_ig * math.log(t / self.t_ref) - self.r * math.log(p / self.p_op) + s_dep
        return {"p": p, "t": t, "rho": rho, "h": h, "s": s, "c": c, "cp": cp, "cv": cv,
                "z": z, "h_dep": h_dep}

    def t_of(self, p, s0, guess):
        """The temperature of entropy s0 at the pressure p (Newton)."""
        t = guess
        for _ in range(100):
            st = self.state(p, t)
            if st is None:
                raise ValueError(f"no gas state on the isentrope at p = {p}, T = {t}")
            step = (st["s"] - s0) / (st["cp"] / t)
            step = max(-0.2 * t, min(0.2 * t, step))
            t -= step
            if abs(step) < 1e-14 * t:
                return self.state(p, t)
        raise ValueError("the isentrope did not converge")

    def isentrope(self, p, s0, near):
        """The state of entropy s0 at the pressure p, from the state
        `near` (a guess by the ideal isentrope)."""
        g = near["cp"] / near["cv"]
        guess = near["t"] * (p / near["p"]) ** ((g - 1.0) / g)
        return self.t_of(p, s0, guess)

    def rarefaction_u(self, k, p, n=64):
        """The integral of dp/(rho c) along the isentrope of state k from
        p to p_K (positive for p < p_K): composite Gauss in ln p."""
        lo, hi = math.log(p), math.log(k["p"])
        if lo == hi:
            return 0.0
        total = 0.0
        h = (hi - lo) / n
        near = k
        for i in range(n):
            mid = lo + (i + 0.5) * h
            for x, w in GAUSS:
                pp = math.exp(mid + 0.5 * h * x)
                st = self.isentrope(pp, k["s"], near)
                total += w * 0.5 * h * pp / (st["rho"] * st["c"])
            near = st
        return total

    def hugoniot(self, k, p):
        """The state behind a shock of pressure p > p_K into state k."""
        def f(t):
            st = self.state(p, t)
            return st["h"] - k["h"] - 0.5 * (p - k["p"]) * (1.0 / st["rho"] + 1.0 / k["rho"])
        # the temperature rises across the shock: bracket it above T_K
        lo, hi = k["t"], k["t"] * 1.05
        while f(hi) < 0.0:
            hi *= 1.3
        return self.state(p, brent(f, lo, hi))


class ShockTube:
    """The Riemann problem of two states at rest or moving, left and
    right of x0."""

    def __init__(self, gas, left, right, x0=0.5):
        self.g = gas
        self.x0 = x0
        self.L = dict(gas.state(left[0], left[1]), u=left[2] if len(left) > 2 else 0.0)
        self.R = dict(gas.state(right[0], right[1]), u=right[2] if len(right) > 2 else 0.0)
        self._star()

    def side_u(self, k, p, sign):
        """The velocity behind the wave of side k (sign -1 left, +1 right)
        at the pressure p."""
        if p > k["p"]:
            st = self.g.hugoniot(k, p)
            return k["u"] + sign * math.sqrt((p - k["p"]) * (1.0 / k["rho"] - 1.0 / st["rho"])), st
        st = self.g.isentrope(p, k["s"], k) if p != k["p"] else k
        return k["u"] - sign * self.g.rarefaction_u(k, p), st

    def _star(self):
        L, R = self.L, self.R

        def f(p):
            return self.side_u(L, p, -1)[0] - self.side_u(R, p, +1)[0]

        # (two states at rest have p* between theirs; moving ones may need
        # a wider bracket, opened in small steps: an isentrope far below
        # the states can reach the two-phase region of the equation)
        lo, hi = min(L["p"], R["p"]), max(L["p"], R["p"])
        while f(lo) < 0.0:
            lo *= 0.8
        while f(hi) > 0.0:
            hi *= 1.25
        self.p = brent(f, lo, hi, tol=1e-13)
        self.u, self.SL = self.side_u(L, self.p, -1)
        self.u2, self.SR = self.side_u(R, self.p, +1)

    def speeds(self):
        """The wave speeds: (left head, left tail or shock, contact, right
        tail or shock, right head)."""
        L, R, sl, sr = self.L, self.R, self.SL, self.SR
        out = {}
        if self.p > L["p"]:
            s = (sl["rho"] * self.u - L["rho"] * L["u"]) / (sl["rho"] - L["rho"])
            out["left"] = (s, s)
        else:
            out["left"] = (L["u"] - L["c"], self.u - sl["c"])
        if self.p > R["p"]:
            s = (sr["rho"] * self.u - R["rho"] * R["u"]) / (sr["rho"] - R["rho"])
            out["right"] = (s, s)
        else:
            out["right"] = (self.u + sr["c"], R["u"] + R["c"])
        out["contact"] = self.u
        return out

    def at(self, x, t):
        """The state (rho, u, p, T) at x and time t."""
        xi = (x - self.x0) / t
        w = self.speeds()
        if xi < w["contact"]:
            k, sign, star, (a, b) = self.L, -1, self.SL, w["left"]
            if xi < a:
                return k["rho"], k["u"], k["p"], k["t"]
            if xi >= b:
                return star["rho"], self.u, self.p, star["t"]
            # inside the left fan: u - c = xi
            st = self._fan(k, xi, sign)
        else:
            k, sign, star, (b, a) = self.R, +1, self.SR, w["right"]
            if xi > a:
                return k["rho"], k["u"], k["p"], k["t"]
            if xi <= b:
                return star["rho"], self.u, self.p, star["t"]
            st = self._fan(k, xi, sign)
        return st

    def _fan(self, k, xi, sign):
        def f(p):
            u, st = self.side_u(k, p, sign)
            return u + sign * st["c"] - xi

        lo, hi = sorted([self.p, k["p"]])
        p = brent(f, lo, hi, tol=1e-12)
        u, st = self.side_u(k, p, sign)
        return st["rho"], u, p, st["t"]


class Isentrope:
    """The static states of the isentrope of entropy s0 and total enthalpy
    h0: at the pressure p the temperature of s(p, T) = s0, the speed
    sqrt(2 (h0 - h)) and the mass flux density rho u."""

    def __init__(self, gas, h0, s0, near):
        self.g, self.h0, self.s0 = gas, h0, s0
        # the total state: the pressure where the speed is zero
        def f(p):
            return self.g.isentrope(p, s0, near)["h"] - h0
        lo, hi = near["p"], near["p"] * 1.1
        while f(hi) < 0.0:
            hi *= 1.1
        self.total = self.g.isentrope(brent(f, lo, hi), s0, near)
        self.near = self.total

    def at(self, p):
        st = self.g.isentrope(p, self.s0, self.near)
        st = dict(st, u=math.sqrt(max(0.0, 2.0 * (self.h0 - st["h"]))))
        st["mach"] = st["u"] / st["c"]
        st["flux"] = st["rho"] * st["u"]
        return st

    def sonic(self):
        """The point of Mach 1 (the largest mass flux)."""
        p0 = self.total["p"]
        lo = 0.3 * p0
        while self.at(lo)["mach"] < 1.0:
            lo *= 0.8
        p = brent(lambda p: self.at(p)["mach"] - 1.0, lo, p0 * (1.0 - 1e-12))
        return self.at(p)

    def of_flux(self, g, supersonic, sonic):
        """The state of mass flux density g on the subsonic or the
        supersonic branch."""
        if supersonic:
            lo = sonic["p"] * 0.8
            while self.at(lo)["flux"] > g:
                lo *= 0.8
            p = brent(lambda p: self.at(p)["flux"] - g, lo, sonic["p"])
        else:
            p = brent(lambda p: self.at(p)["flux"] - g, sonic["p"], self.total["p"] * (1.0 - 1e-13))
        return self.at(p)


def normal_shock(gas, s1, u1):
    """The state behind a normal shock at rest with the state s1 and the
    speed u1 in front of it: the same mass flux, momentum and total
    enthalpy (the Rayleigh line on the Hugoniot)."""
    g = s1["rho"] * u1
    def f(p):
        st = gas.hugoniot(s1, p)
        return (p - s1["p"]) / (1.0 / s1["rho"] - 1.0 / st["rho"]) - g * g
    hi = s1["p"] * 2.0
    while f(hi) < 0.0:
        hi *= 2.0
    st = gas.hugoniot(s1, brent(f, s1["p"] * (1.0 + 1e-9), hi))
    return dict(st, u=g / st["rho"])


class Nozzle:
    """The quasi-one-dimensional flow through the nozzle of the ideal-gas
    cases, A/A* = 1 + 2.2 (x/l - 1.5)^2 for 0 <= x <= 3 l, from the total
    state (p0, T0); with `back` (Pa) a normal shock in the diverging part
    that brings the pressure of the outlet to it."""

    OUTLET = 3.0

    @staticmethod
    def area(x):
        return 1.0 + 2.2 * (x - 1.5) ** 2

    def __init__(self, gas, p0, t0, back=None):
        self.g = gas
        tot = gas.state(p0, t0)
        self.h0 = tot["h"]
        self.front = Isentrope(gas, tot["h"], tot["s"], tot)
        self.sonic = self.front.sonic()
        self.back = back
        self.xs = None
        if back is not None:
            # (a shock near the outlet would follow a supersonic expansion
            # far into the cold: the bracket ends at 2.8 l)
            self.xs = brent(lambda x: self._outlet(x)["p"] - back, 1.5 + 1e-6, 2.8)
            self._outlet(self.xs)

    def _outlet(self, xs):
        """The state at the outlet with the shock at xs."""
        g1 = self.sonic["flux"] / self.area(xs)
        s1 = self.front.of_flux(g1, True, self.sonic)
        s2 = normal_shock(self.g, s1, s1["u"])
        st2 = self.g.state(s2["p"], s2["t"])
        self.behind = Isentrope(self.g, self.h0, st2["s"], st2)
        self.behind_sonic = self.behind.sonic()
        self.shock = (s1, s2)
        return self.behind.of_flux(self.sonic["flux"] / self.area(self.OUTLET), False, self.behind_sonic)

    def at(self, x):
        """The state at x (in units of l)."""
        g = self.sonic["flux"] / self.area(x)
        if self.xs is None or x < self.xs:
            return self.front.of_flux(g, x > 1.5, self.sonic) if abs(x - 1.5) > 1e-12 else self.sonic
        return self.behind.of_flux(g, False, self.behind_sonic)


def gas_of_case(case):
    """The gas of a case file (dict): its material with a cubic density."""
    fluid = case["fluid"]
    m = case["materials"][fluid["material"]]
    d = m["density"]
    return Gas(
        d["form"],
        d["critical_temperature"],
        d["critical_pressure"],
        d["acentric_factor"],
        d.get("molar_mass", m.get("molar_mass")),
        float(m["specific_heat"]),
        p_op=fluid.get("operating_pressure", 1e5),
    )


def read_line(run, name="axis"):
    """The time (s) and the points of a line output of a run: dicts with
    x (m), u (m/s), p (absolute, Pa) and T (K). The line file holds the
    pressure relative to the operating pressure."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        p_op = tomllib.load(f)["fluid"]["operating_pressure"]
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
            points.append({"x": q["x"], "u": q["u"], "p": q["p"] + p_op, "T": q["temperature"]})
    return time, points


def tube_errors(run):
    """The errors of a shock-tube run against the exact solution."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    gas = gas_of_case(case)
    a = case["analytic"]
    tube = ShockTube(
        gas,
        (a["left_pressure"], a["left_temperature"]),
        (a["right_pressure"], a["right_temperature"]),
        a.get("position", 0.5),
    )
    t_end, rows = read_line(run)
    e = {"rho": 0.0, "u": 0.0, "p": 0.0, "T": 0.0}
    scale = {
        "rho": max(tube.L["rho"], tube.R["rho"]),
        "u": max(tube.L["c"], tube.R["c"]),
        "p": max(tube.L["p"], tube.R["p"]),
        "T": max(tube.L["t"], tube.R["t"]),
    }
    for r in rows:
        rho_x, u_x, p_x, t_x = tube.at(r["x"], t_end)
        st = gas.state(r["p"], r["T"])
        rho_num = st["rho"] if st else float("nan")
        e["rho"] += abs(rho_num - rho_x) / scale["rho"]
        e["u"] += abs(r["u"] - u_x) / scale["u"]
        e["p"] += abs(r["p"] - p_x) / scale["p"]
        e["T"] += abs(r["T"] - t_x) / scale["T"]
    n = len(rows)
    return tube, {k: v / n for k, v in e.items()}


def total_pressure(gas, h0, st):
    """The total pressure of a state (dict of p, T) moving with the total
    enthalpy h0: the pressure of its isentrope where h = h0."""
    k = gas.state(st["p"], st["t"])
    def f(p):
        return gas.isentrope(p, k["s"], k)["h"] - h0
    hi = k["p"] * 1.05
    while f(hi) < 0.0:
        hi *= 1.1
    return brent(f, k["p"], hi)


def nozzle_errors(run, height=0.5 * 0.001, depth=0.01, length=0.1):
    """A nozzle run (one row, the throat half height `height` and the depth
    `depth` in m, the length unit l in m) against the exact flow: the mass
    flow from `flow.json`, the place of the shock where the pressure
    crosses the mean of the exact ones in front of and behind it, the
    total pressure of the last point over the exact one behind the shock,
    and the largest error of the total enthalpy (h + u^2/2 - h0) / (h0 - h*)
    along the line outside the shock, h* that of the sonic point."""
    import json

    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    gas = gas_of_case(case)
    inlet = next(b for b in case["boundary"].values() if b.get("type") == "total-pressure-inlet")
    outlet = next(b for b in case["boundary"].values() if b.get("type") == "static-pressure-outlet")
    p_op = case["fluid"]["operating_pressure"]
    back = outlet["pressure"] + (0.0 if case["fluid"].get("pressure_values") == "absolute" else p_op)
    p0 = inlet["total_pressure"] + (0.0 if case["fluid"].get("pressure_values") == "absolute" else p_op)
    if p0 > 2.0 * p_op:  # (an absolute total pressure in a case of gauge values)
        p0 = inlet["total_pressure"]
    noz = Nozzle(gas, p0, inlet["total_temperature"], back)
    with open(os.path.join(run, "flow.json"), encoding="utf-8") as f:
        solve = json.load(f)["solves"][0]
    flows = {b["name"]: b["mass_flow"] for b in solve["boundaries"]}
    exact_flow = noz.sonic["flux"] * height * depth
    _, rows = read_line(run)
    s1, s2 = noz.shock
    mid = 0.5 * (s1["p"] + s2["p"])
    found = None
    for a, b in pairwise(rows):
        if a["x"] / length > 1.5 and a["p"] < mid <= b["p"]:
            found = (a["x"] + (mid - a["p"]) / (b["p"] - a["p"]) * (b["x"] - a["x"])) / length
            break
    last = rows[-1]
    h_last = gas.state(last["p"], last["T"])["h"] + 0.5 * last["u"] ** 2
    p02 = total_pressure(gas, h_last, {"p": last["p"], "t": last["T"]})
    scale = noz.h0 - noz.sonic["h"]
    # (the cells of the shock and the ringing behind it, 0.2 l = 8 cells
    # of the one-row mesh on each side, are left out)
    away = [r for r in rows if found is None or abs(r["x"] / length - found) > 0.2]
    enthalpy = max(
        abs(gas.state(r["p"], r["T"])["h"] + 0.5 * r["u"] ** 2 - noz.h0) / scale for r in away
    )
    return noz, {
        "mass_flow": flows["outlet"] / exact_flow - 1.0,
        "shock": found,
        "shock_exact": noz.xs,
        "mach_front": s1["u"] / s1["c"],
        "total_pressure": p02 / p0,
        "total_pressure_exact": noz.behind.total["p"] / p0,
        "enthalpy": enthalpy,
    }


def main(argv):
    if not argv:
        # the states of the cases examples/cases/flow/real_gas_*.toml
        for equation in ("peng-robinson", "soave-redlich-kwong"):
            co2 = Gas(equation, 304.1282, 7.3773e6, 0.2239, 0.0440095, 900.0, p_op=1e6)
            tube = ShockTube(co2, (1.0e7, 420.0), (2.0e6, 320.0))
            w = tube.speeds()
            print(f"CO2 ({equation}) shock tube 10 MPa 420 K | 2 MPa 320 K: p* = {tube.p:.6e} Pa, "
                  f"u* = {tube.u:.4f} m/s, T*L = {tube.SL['t']:.3f} K, T*R = {tube.SR['t']:.3f} K, "
                  f"Z = {tube.L['z']:.4f} | {tube.R['z']:.4f}, shock at {w['right'][0]:.2f} m/s")
            co2 = Gas(equation, 304.1282, 7.3773e6, 0.2239, 0.0440095, 970.0, p_op=1e7)
            noz = Nozzle(co2, 1.0e7, 500.0, 6.9e6)
            s1, _ = noz.shock
            print(f"CO2 ({equation}) nozzle 10 MPa 500 K, back 6.9 MPa: mass flux {noz.sonic['flux']:.4f} "
                  f"kg/(m2 s), throat {noz.sonic['p']:.5e} Pa {noz.sonic['t']:.3f} K Z = {noz.sonic['z']:.4f}, "
                  f"shock at {noz.xs:.4f} l, Mach {s1['u'] / s1['c']:.4f} in front, total pressure "
                  f"behind {noz.behind.total['p'] / 1e7:.5f}")
        return 0
    for run in argv:
        with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
            case = tomllib.load(f)
        if "analytic" in case:
            tube, e = tube_errors(run)
            print(f"{run}: p* = {tube.p:.6e} Pa, u* = {tube.u:.4f} m/s; mean errors density "
                  f"{e['rho']:.4f}, velocity {e['u']:.4f}, pressure {e['p']:.4f}, temperature {e['T']:.4f}")
        else:
            _, e = nozzle_errors(run)
            where = "no shock found" if e["shock"] is None else f"shock at {e['shock']:.4f} l"
            print(f"{run}: mass flow {e['mass_flow']:+.2e} off the exact one, {where} "
                  f"(exact {e['shock_exact']:.4f}), total pressure behind it {e['total_pressure']:.5f} "
                  f"({e['total_pressure_exact']:.5f}), total enthalpy within {e['enthalpy']:.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
