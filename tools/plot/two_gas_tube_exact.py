"""The exact solution of a shock tube with a different gas on either side
(step 33, stage AS7): two mixtures of thermally perfect gases, c_p(T)
from the NASA polynomials of the solver's species data
(`crates/foehncraft-flow/data/species-gri30.toml`).

Two states, left and right of x0 at t = 0, each with its own pressure,
temperature and mass fractions, set free at t = 0. As for one gas with
constant heat capacities (Toro 2009, chapter 4; `shock_tube_exact.py`) the
solution has a shock or a rarefaction on either side and a contact surface
between them, all straight lines from (x0, 0) in the x-t plane; the gases
do not mix (no diffusion, no reaction), so the mass fractions jump at the
contact surface only. What changes with c_p(T):

- across a rarefaction the entropy stays: c_p/T dT = R dp/p, and the
  velocity changes by the integral of c_p/c dT (the Riemann invariant
  u + ∫ c_p/c dT on the left, u − ∫ c_p/c dT on the right);
- across a shock the Rankine-Hugoniot conditions hold with the enthalpy
  h(T) of the mixture: h_2 − h_1 = (p_2 − p_1)(1/ρ_1 + 1/ρ_2)/2, solved for
  T_2; the mass flux m² = (p_2 − p_1)/(1/ρ_1 − 1/ρ_2) gives the velocity
  jump (p_2 − p_1)/m and the shock speed.

Python only, no other module.

    python3 -m tools.plot.two_gas_tube_exact RUN [RUN ...]

prints the errors of runs against the exact solution. The case holds the
two states in its `[analytic] type = "shock-tube"` (position, pressures,
temperatures, velocities; the run starts from them) and the mass
fractions of either side in its `[constants]`, `y_<species>_left` and
`y_<species>_right` of every species but the closure one (its start
fractions take them from there: `"if(x < x0, y_H2_left, y_H2_right)"`);
it needs a line output `axis` along the tube. Without a run it prints the waves of the hydrogen-driven tube of
`examples/cases/flow/hydrogen_shock_tube.toml`.
"""

import itertools
import math
import os

import tomllib

R_UNIVERSAL = 8.314462618  # J/(mol K), as the solver
H_REF_T = 298.15
DATA = os.path.join(
    os.path.dirname(__file__),
    "..",
    "..",
    "crates",
    "foehncraft-flow",
    "data",
    "species-gri30.toml",
)


def database(path=DATA):
    """The species of the data file: name -> (molar mass, ranges, coefficients)."""
    with open(path, "rb") as f:
        return {
            k: (v["molar_mass"], v["temperature"], v["coefficients"])
            for k, v in tomllib.load(f)["species"].items()
        }


class Gas:
    """A mixture of fixed composition (mass fractions by species name)."""

    def __init__(self, fractions, db=None):
        db = db or database()
        self.parts = [(y, db[n]) for n, y in fractions.items() if y > 0.0]
        self.r = R_UNIVERSAL * sum(y / d[0] for y, d in self.parts)

    @staticmethod
    def _coefficients(d, t):
        ranges, a = d[1], d[2]
        return a[0] if t < ranges[1] else a[1]

    def cp(self, t):
        """c_p (J/(kg K)); held outside the data range as the solver does."""
        out = 0.0
        for y, d in self.parts:
            x = min(max(t, d[1][0]), d[1][-1])
            a = self._coefficients(d, x)
            out += (
                y
                * R_UNIVERSAL
                / d[0]
                * (a[0] + x * (a[1] + x * (a[2] + x * (a[3] + x * a[4]))))
            )
        return out

    def h(self, t):
        """Sensible enthalpy (J/kg) from the reference temperature: the
        integral of c_p, inside the data range from the polynomials."""
        out = 0.0
        for y, d in self.parts:
            out += y * (self._h_species(d, t) - self._h_species(d, H_REF_T))
        return out

    def _h_species(self, d, t):
        lo, hi = d[1][0], d[1][-1]
        x = min(max(t, lo), hi)
        a = self._coefficients(d, x)
        h = (
            R_UNIVERSAL
            / d[0]
            * (
                x
                * (
                    a[0]
                    + x * (a[1] / 2 + x * (a[2] / 3 + x * (a[3] / 4 + x * a[4] / 5)))
                )
                + a[5]
            )
        )
        if t != x:
            # outside the range: c_p held at the end of the range
            a = self._coefficients(d, x)
            cp = (
                R_UNIVERSAL
                / d[0]
                * (a[0] + x * (a[1] + x * (a[2] + x * (a[3] + x * a[4]))))
            )
            h += cp * (t - x)
        return h

    def gamma(self, t):
        cp = self.cp(t)
        return cp / (cp - self.r)

    def sound(self, t):
        return math.sqrt(self.gamma(t) * self.r * t)

    def density(self, p, t):
        return p / (self.r * t)

    def isentrope(self, t0, p0, t, steps=400):
        """Pressure and the integral of c_p/c dT from t0 to t on the
        isentrope through (t0, p0): ln(p/p0) = ∫ c_p/(R T) dT (Simpson)."""
        if t == t0:
            return p0, 0.0
        n = steps + steps % 2
        dt = (t - t0) / n
        lnp, du = 0.0, 0.0
        for i in range(n + 1):
            x = t0 + i * dt
            w = 1 if i in (0, n) else (4 if i % 2 else 2)
            lnp += w * self.cp(x) / (self.r * x)
            du += w * self.cp(x) / self.sound(x)
        return p0 * math.exp(lnp * dt / 3.0), du * dt / 3.0

    def rarefaction_t(self, t0, p0, p):
        """The temperature on the isentrope through (t0, p0) at pressure p
        (the pressure rises with the temperature along it)."""
        lo, hi = (0.02 * t0, t0) if p <= p0 else (t0, 20.0 * t0)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if self.isentrope(t0, p0, mid, 64)[0] > p:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-11 * t0:
                break
        return 0.5 * (lo + hi)

    def hugoniot_t(self, t1, p1, p2):
        """The temperature behind a shock from (t1, p1) to p2 > p1."""
        v1 = 1.0 / self.density(p1, t1)
        h1 = self.h(t1)

        def f(t2):
            return self.h(t2) - h1 - 0.5 * (p2 - p1) * (v1 + 1.0 / self.density(p2, t2))

        lo, hi = t1, t1 * 2.0
        while f(hi) < 0.0:
            hi *= 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0.0:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-12 * t1:
                break
        return 0.5 * (lo + hi)


class Side:
    def __init__(self, gas, p, t, u):
        self.gas, self.p, self.t, self.u = gas, p, t, u
        self.rho = gas.density(p, t)

    def fall(self, p):
        """The fall f(p) of the velocity across the wave to pressure p
        (as f_K of Toro): a shock for p > p_K, a rarefaction otherwise."""
        if p > self.p:
            t2 = self.gas.hugoniot_t(self.t, self.p, p)
            v1, v2 = 1.0 / self.rho, 1.0 / self.gas.density(p, t2)
            m = math.sqrt((p - self.p) / (v1 - v2))
            return (p - self.p) / m
        t2 = self.gas.rarefaction_t(self.t, self.p, p)
        return self.gas.isentrope(self.t, self.p, t2)[1]


class Tube:
    """The Riemann problem of two gases."""

    def __init__(self, left, right, x0=0.0):
        self.left, self.right, self.x0 = left, right, x0
        du = right.u - left.u

        def g(p):
            return left.fall(p) + right.fall(p) + du

        lo, hi = 1e-6 * min(left.p, right.p), 10.0 * max(left.p, right.p)
        if g(lo) > 0.0:
            raise ValueError(
                "the two states move apart so fast that a vacuum opens between them"
            )
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if g(mid) > 0.0:
                hi = mid
            else:
                lo = mid
            if hi / lo - 1.0 < 1e-13:
                break
        self.p = math.sqrt(lo * hi)
        self.u = 0.5 * (left.u + right.u) + 0.5 * (
            right.fall(self.p) - left.fall(self.p)
        )
        self.star = {}
        self.waves = {"contact": self.u, "pressure": self.p}
        for name, s, sign in (("left", left, 1.0), ("right", right, -1.0)):
            if self.p > s.p:
                t2 = s.gas.hugoniot_t(s.t, s.p, self.p)
                rho2 = s.gas.density(self.p, t2)
                m = math.sqrt((self.p - s.p) / (1.0 / s.rho - 1.0 / rho2))
                self.star[name] = t2
                self.waves[name] = {"shock": s.u - sign * m / s.rho}
            else:
                t2 = s.gas.rarefaction_t(s.t, s.p, self.p)
                self.star[name] = t2
                self.waves[name] = {
                    "head": s.u - sign * s.gas.sound(s.t),
                    "tail": self.u - sign * s.gas.sound(t2),
                }

    def sample(self, x, time):
        """(side, pressure, velocity, temperature) at x and time > 0."""
        xi = (x - self.x0) / time
        name, s, sign = (
            ("left", self.left, 1.0) if xi <= self.u else ("right", self.right, -1.0)
        )
        w = self.waves[name]
        if "shock" in w:
            if sign * (xi - w["shock"]) < 0.0:
                return name, s.p, s.u, s.t
            return name, self.p, self.u, self.star[name]
        if sign * (xi - w["head"]) < 0.0:
            return name, s.p, s.u, s.t
        if sign * (xi - w["tail"]) > 0.0:
            return name, self.p, self.u, self.star[name]
        # in the fan: u ∓ c(T) = xi with u = u_K ± ∫_T^{T_K} c_p/c dT
        lo, hi = self.star[name], s.t
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            du = s.gas.isentrope(mid, 1.0, s.t, 64)[1]
            u = s.u + sign * du
            if sign * (u - sign * s.gas.sound(mid) - xi) > 0.0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-10 * s.t:
                break
        t = 0.5 * (lo + hi)
        du = s.gas.isentrope(t, 1.0, s.t, 64)[1]
        return name, s.gas.isentrope(s.t, s.p, t)[0], s.u + sign * du, t


def tube(run, db=None):
    """The tube of a run, the operating pressure, the species and the
    closure species: pressures, temperatures, velocities and x0 from the
    `[analytic]` table of its `case.resolved.toml`, the mass fractions of
    either side from its `[constants]`."""
    db = db or database()
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    a = case.get("analytic", {})
    if a.get("type") != "shock-tube":
        raise SystemExit(f'{run}: the case has no [analytic] type = "shock-tube"')
    c = case.get("constants", {})
    species = case["species"]["names"]
    closure = case["species"].get("closure") or species[-1]

    def side(name):
        y = {s: c.get(f"y_{s}_{name}", 0.0) for s in species if s != closure}
        y[closure] = 1.0 - sum(y.values())
        return Side(
            Gas(y, db),
            a[f"{name}_pressure"],
            a[f"{name}_temperature"],
            a.get(f"{name}_velocity", 0.0),
        )

    return (
        Tube(side("left"), side("right"), a.get("position", 0.0)),
        case["fluid"]["operating_pressure"],
        species,
        closure,
    )


def read_line(run, operating_pressure, name="axis"):
    """Time and points (x, absolute pressure, velocity, temperature, mass
    fractions by column name) of a line output."""
    path = os.path.join(run, f"line_{name}.csv")
    time, points, header = None, [], None
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                # `# time = 2.5e-4` (format 2) or `# ... time 2.5e-4 s ...`
                words = line[1:].replace("=", " ").split()
                if words[:1] == ["time"] and len(words) > 1:
                    time = float(words[1])
                continue
            cells = line.strip().split(",")
            if header is None:
                header = cells
                continue
            q = dict(zip(header, map(float, cells)))
            q["p_abs"] = q["p"] + operating_pressure
            points.append(q)
    if time is None:
        raise SystemExit(f"{path} has no time in its header: is the run transient?")
    return time, points


def errors(run):
    """Mean errors of pressure, velocity and temperature along the tube
    (over the largest pressure, sound speed and temperature of the two
    states), where the shock and the contact surface stand (cells from
    the exact place), and the smallest and largest mass fraction."""
    db = database()
    t, p_op, species, closure = tube(run, db)
    time, points = read_line(run, p_op)
    l, r = t.left, t.right
    scale = (
        max(l.p, r.p),
        max(l.gas.sound(l.t), r.gas.sound(r.t)),
        max(l.t, r.t, *t.star.values()),
    )
    sums = [0.0, 0.0, 0.0]
    for q in points:
        _, p, u, temp = t.sample(q["x"], time)
        sums[0] += abs(q["p_abs"] - p) / scale[0]
        sums[1] += abs(q["u"] - u) / scale[1]
        sums[2] += abs(q["temperature"] - temp) / scale[2]
    n = len(points)
    h = (points[-1]["x"] - points[0]["x"]) / (n - 1)
    out = {
        "time": time,
        "points": n,
        "pressure": sums[0] / n,
        "velocity": sums[1] / n,
        "temperature": sums[2] / n,
    }
    # the contact surface: where the first transported species crosses
    # the middle of its jump, in mass fraction and in mole fraction (the
    # share of the volume). Across a smeared contact with a large density
    # ratio the two middles differ: the middle of the mass fraction lies
    # on the side of the light gas
    first = next(s for s in species if s != closure)

    def column(name):
        return next(
            (k for k in points[0] if k in (name, f"Y_{name}", f"y_{name}")), None
        )

    col = column(first)
    xc = t.x0 + t.u * time

    def middle(value):
        a_, b_ = value(points[0]), value(points[-1])
        mid = 0.5 * (a_ + b_)
        found = None
        for a, b in itertools.pairwise(points):
            va, vb = value(a), value(b)
            if (va - mid) * (vb - mid) <= 0.0 and va != vb:
                found = a["x"] + (mid - va) / (vb - va) * (b["x"] - a["x"])
        return found

    if col is not None:
        found = middle(lambda q: q[col])
        out["contact"] = {
            "exact": xc,
            "found": found,
            "cells_off": None if found is None else (found - xc) / h,
        }
        cols = {s: column(s) for s in species if s != closure}
        if all(c is not None for c in cols.values()) and all(s in db for s in species):

            def mole_fraction(q):
                y = {s: q[c] for s, c in cols.items()}
                y[closure] = 1.0 - sum(y.values())
                n = {s: max(v, 0.0) / db[s][0] for s, v in y.items()}
                return n[first] / sum(n.values())

            found = middle(mole_fraction)
            out["contact"]["mole_cells_off"] = (
                None if found is None else (found - xc) / h
            )
        cols = [k for k in points[0] if k.startswith("Y_") or k in species]
        out["fractions"] = (
            min(q[k] for q in points for k in cols),
            max(q[k] for q in points for k in cols),
        )
    out["shocks"] = []
    for name, s in (("left", l), ("right", r)):
        if "shock" not in t.waves[name]:
            continue
        xs = t.x0 + t.waves[name]["shock"] * time
        mid = s.p + 0.5 * (t.p - s.p)
        found = None
        for a, b in itertools.pairwise(points):
            if (a["p_abs"] - mid) * (b["p_abs"] - mid) <= 0.0 and abs(
                a["x"] - xs
            ) < 0.1:
                found = a["x"] + (mid - a["p_abs"]) / (b["p_abs"] - a["p_abs"]) * (
                    b["x"] - a["x"]
                )
        out["shocks"].append(
            {
                "side": name,
                "exact": xs,
                "found": found,
                "cells_off": None if found is None else (found - xs) / h,
            }
        )
    return out


def species_masses(run):
    """The relative change of the mass per unit area of each transported
    species of a closed tube over the run: the end from the line output
    (cell centres; ρ from p, T and the composition), the start from the
    two states of the tube with their composition, apart at x0."""
    db = database()
    t, p_op, species, closure = tube(run, db)
    _, points = read_line(run, p_op)
    n = len(points)
    h = (points[-1]["x"] - points[0]["x"]) / (n - 1)
    x_lo, x_hi = points[0]["x"] - 0.5 * h, points[-1]["x"] + 0.5 * h
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        c = tomllib.load(f).get("constants", {})
    out = {}
    for s in species:
        if s == closure:
            continue
        col = next(k for k in points[0] if k in (s, f"Y_{s}", f"y_{s}"))
        end = 0.0
        for q in points:
            y = {
                k: q[next(j for j in q if j in (k, f"Y_{k}", f"y_{k}"))]
                for k in species
                if k != closure
            }
            y[closure] = 1.0 - sum(y.values())
            inv_m = sum(max(v, 0.0) / db[k][0] for k, v in y.items())
            rho = q["p_abs"] / (R_UNIVERSAL * inv_m * q["temperature"])
            end += rho * q[col] * h
        start = t.left.rho * c.get(f"y_{s}_left", 0.0) * (
            t.x0 - x_lo
        ) + t.right.rho * c.get(f"y_{s}_right", 0.0) * (x_hi - t.x0)
        out[s] = end / start - 1.0 if start > 0.0 else end
    return out


def contact_rim(run, window=0.025):
    """The hottest cell within `window` (m) of the exact contact less the
    hotter of the two gases beside it (K): +1.4 K in the hydrogen tube
    since the energy convects the enthalpy of the species' face
    composition, +52 K before (step page section 9.14)."""
    t, p_op, _, _ = tube(run)
    time, points = read_line(run, p_op)
    xc = t.x0 + t.u * time
    near = [q["temperature"] for q in points if abs(q["x"] - xc) < window]
    return max(near) - max(t.star.values()) if near else float("nan")


def report(run):
    e = errors(run)
    text = (
        f"{run}: t = {1000.0 * e['time']:.3f} ms, {e['points']} points; mean error of the pressure "
        f"{e['pressure']:.4f}, the velocity {e['velocity']:.4f}, the temperature {e['temperature']:.4f}"
    )
    for s in e["shocks"]:
        text += (
            f"; {s['side']} shock not found"
            if s["cells_off"] is None
            else f"; {s['side']} shock {s['cells_off']:+.2f} cells from x = {s['exact']:.4f} m"
        )
    c = e.get("contact")
    if c:
        text += (
            "; contact not found"
            if c["cells_off"] is None
            else f"; contact {c['cells_off']:+.2f} cells from x = {c['exact']:.4f} m"
        )
        if c.get("mole_cells_off") is not None:
            text += f" ({c['mole_cells_off']:+.2f} cells in mole fraction)"
        text += f", its hottest cell {contact_rim(run):+.1f} K above the gases beside it"
    if "fractions" in e:
        text += (
            f"; mass fractions in [{e['fractions'][0]:.3g}, {e['fractions'][1]:.6g}]"
        )
    return text


def hydrogen_tube():
    """The tube of `examples/cases/flow/hydrogen_shock_tube.toml`."""
    db = database()
    h2 = Gas({"H2": 1.0}, db)
    air = Gas({"O2": 0.2329, "N2": 0.7671}, db)
    return Tube(Side(h2, 1.0e6, 300.0, 0.0), Side(air, 1.0e5, 300.0, 0.0), 0.4)


if __name__ == "__main__":
    import sys

    for run in sys.argv[1:]:
        print(report(run))
    if len(sys.argv) > 1:
        sys.exit(0)
    t = hydrogen_tube()
    print(
        f"p* = {t.p:.6g} Pa, u* = {t.u:.6g} m/s, T* left {t.star['left']:.5g} K, right {t.star['right']:.5g} K"
    )
    print(f"waves: {t.waves}")
    print(
        f"gamma H2 300 K {t.left.gas.gamma(300.0):.5f}, c {t.left.gas.sound(300.0):.2f} m/s; "
        f"air {t.right.gas.gamma(300.0):.5f}, c {t.right.gas.sound(300.0):.2f} m/s"
    )
