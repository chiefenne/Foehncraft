"""One command that checks the solid fuel particle of step 35 (BFB-5, D462) on
this machine: the shared no_std kernel `solid_fuel` (drying,
devolatilisation, char oxidation and gasification) and the single-particle
tool `fuel.particle` (`foehn fuel particle`) on it.

    python3 tools/check/fuel_particle_bfb5.py

It builds foehn, runs the kernel's exact single-particle tests, then runs the
tool on particles with an exact solution (written below target/ from the
generic refuse-derived fuel of examples/cases/fuel/) and judges each against
its analytic answer and the band of the step 35 page (section 5):

    inert heating          T(t) = T_g - (T_g - T_0) exp(-t/tau)        1e-6
    drying plateau         heat = h A (T_g - T_e) t, latent heat        1e-6, 1 %
    drying time            m_w L / (h A (T_g - T_e))                    1 %
    isothermal release     V(t) = V_0 exp(-k t)                         1e-8
    TGA ramp, 3 fractions  quadrature of the Arrhenius integral         1e-5
    char, kinetic limit    burnout m_0/(pi d_0^2 r) and 3 m_0/(...)     0.5 %
    char, diffusion limit  the d^2 law with the kinetic resistance      1 %
    competing routes       char = V_0 Y_1 k_1/(k_1 + k_2)               1e-10
    radiation balance      h (T_g - T) + eps sigma (T_r^4 - T^4) = 0     0.5 %

then the generic RDF particle in a freeboard gas (closures of mass,
elements, energy and the formation enthalpy) and the gallery pictures. It
prints one line per step: PASS or FAIL and the numbers. Logs and results go
to target/fuel-particle-check/. The last line says whether every step
passed; the exit status is 0 only then.

The host tests of the tool (`cargo test -p foehncraft-flow --lib
fuel::particle`) are not part of the check: they need the test build of the
flow crate (over 10 minutes); the cases below run the same code through the
CLI.

Needs Python 3 with numpy and cargo; the picture step also needs
matplotlib. `--only WORDS` runs the build and then only the steps whose name
contains one of the words; `--profile ci` builds with the `ci` profile
instead of `release`.
"""

import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "fuel-particle-check"
CASES = REPO / "examples" / "cases" / "fuel"

R = 8.314_462_618  # J/(mol K), as the kernel
SIGMA = 5.670_374_419e-8
W_C = 12.0107e-3  # kg/mol
P = 101_325.0

results = []
only = []
FOEHN = ""

# the fuel of the examples: only its constituents matter below
FUEL = """[fuel]
name = "generic refuse-derived fuel"
mechanism = "westbrook-dryer-oxy-h2"

[fuel.measured]
basis = "dry"
ultimate = { C = 50.0, H = 6.8, O = 29.4, N = 0.9, S = 0.3, Cl = 0.6 }
ash = 12.0
moisture = 20.0
volatile_matter = 77.0
heating_value = 21.0
heating_value_kind = "lower"
heating_value_basis = "dry"

[fuel.assumed]
ratios = { "CO/CO2" = 10.0 }
"""

# fixed gas properties for the exact checks (Nu = Sh = 2 at zero slip)
MU, K, CP, RHO_G, D_O2 = 4.5e-5, 0.075, 1200.0, 0.31, 2.0e-4


def properties(diffusivity=False):
    text = f"""
[gas.properties]
viscosity = {MU}
conductivity = {K}
specific_heat = {CP}
density = {RHO_G}
"""
    if diffusivity:
        text += f"diffusivity = {{ O2 = {D_O2} }}\n"
    return text


def particle(d, rho, t, start, emissivity=0.0, extra=""):
    w, v, c, a = start
    return f"""
[particle]
diameter = {d}
density = {rho}
temperature = {t}
emissivity = {emissivity}
{extra}
[particle.start]
water = {w}
volatiles = {v}
char = {c}
ash = {a}
"""


def gas(t, x, extra=""):
    fractions = ", ".join(f"{k} = {v}" for k, v in x.items())
    return f"""
[gas]
temperature = {t}
mole_fractions = {{ {fractions} }}
{extra}"""


def run_section(end, every, isothermal=False):
    text = f"""
[run]
end_time = {end}
output_interval = {every}
"""
    if isothermal:
        text += "\n[run.temperature]\nrate = 0.0\n"
    return text


def write_case(name, *parts):
    path = WORK / "cases" / f"{name}.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(FUEL + "".join(parts))
    return path


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(commands):
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    return status, out, err, time.time() - start


def step(name, commands, judge, fresh=(), needs=()):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    missing = [n for n in needs if not (WORK / n).exists()]
    if missing:
        note = "needs " + ", ".join(missing) + " of an earlier step: run the whole check once, without --only"
        log.write_text(f"{lines}\n[not run]\n{note}\n")
        results.append((name, False, log))
        print(f"FAIL  {name:<34} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    for folder in fresh:
        shutil.rmtree(WORK / folder, ignore_errors=True)
    if sys.stdout.isatty():
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def counts(out):
    passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
    return passed, failed


def tests(least):
    def judge(status, out, err):
        passed, failed = counts(out)
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def tool(name, case):
    """The command that runs `case` and keeps its report and history."""
    return [FOEHN, "--json", "fuel", "particle", str(case), "--csv", str(WORK / f"{name}.csv")]


def report(name, out):
    (WORK / f"{name}.json").write_text(out)
    r = json.loads(out)
    return r.get("result", r)


def history(name):
    """The CSV history by column, the unit suffixes dropped (t_s -> t, temperature_K -> temperature)."""
    rows = list(csv.DictReader((WORK / f"{name}.csv").read_text().splitlines()))
    plain = {k: re.sub(r"_(s|K|m)$", "", k) for k in rows[0]}
    return {plain[k]: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def judged(name, judge):
    """Wraps a judge of (report, history) for the step runner."""

    def inner(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        return judge(report(name, out), history(name))

    return inner


def mass(d, rho):
    return rho * math.pi * d**3 / 6.0


# ---------------------------------------------------------------- the cases

D, T_G = 1.0e-3, 1100.0
HA = math.pi * D * K * 2.0  # h A with Nu = 2 (W/K)


def inert():
    rho, t0, ash_cp = 2000.0, 300.0, 1000.0
    tau = mass(D, rho) * ash_cp / HA
    case = write_case("inert", particle(D, rho, t0, (0, 0, 0, 1)), gas(T_G, {"N2": 1.0}), properties(),
                      run_section(10 * tau, 0.05))

    def judge(r, h):
        exact = T_G - (T_G - t0) * np.exp(-h["t"] / tau)
        err = float(np.max(np.abs(h["temperature"] - exact)) / (T_G - t0))
        return err < 1e-6, f"tau {tau:.3f} s, {len(h['t'])} outputs, max |T - exact| {err:.1e} of T_g - T_0 (band 1e-6)"

    return case, judge


T_E = 373.15


def plateau():
    rho, w = 1000.0, 0.3
    end = 0.5
    case = write_case("plateau", particle(D, rho, T_E, (w, 0, 0, 1 - w),
                                          extra='[particle.drying]\nmodel = "thermal"\ntemperature = 373.15\n'),
                      gas(T_G, {"N2": 1.0}), properties(), run_section(end, 0.01))

    def judge(r, h):
        tot = r["totals"]
        q = HA * (T_G - T_E) * end
        heat = abs(tot["heat"] / q - 1.0)
        latent = tot["heat"] / tot["evaporated"]
        steam = 2.2564e6  # J/kg at 100 C, steam tables
        (WORK / "latent.txt").write_text(repr(latent))
        passed, missed = all_of([("heat 1e-6", heat < 1e-6), ("latent heat 1 %", abs(latent / steam - 1) < 0.01)])
        return passed, (f"heat taken {heat:.1e} off h A (T_g - T_e) t; latent heat {latent / 1e6:.4f} MJ/kg, "
                        f"{latent / steam - 1:+.2%} of the steam tables" + missed)

    return case, judge


def drying():
    rho, w = 1000.0, 0.3
    case = write_case("drying", particle(D, rho, T_E, (w, 0, 0, 1 - w),
                                         extra='[particle.drying]\nmodel = "thermal"\ntemperature = 373.15\n'),
                      gas(T_G, {"N2": 1.0}), properties(), run_section(2.0, 0.01))

    def judge(r, h):
        latent = float((WORK / "latent.txt").read_text())
        exact = w * mass(D, rho) * latent / (HA * (T_G - T_E))
        t = r["events"]["drying_end"]
        err = abs(t / exact - 1.0)
        return err < 0.01, f"drying ends at {t:.6f} s, m_w L/(h A dT) {exact:.6f} s: {err:.1e} (band 1 %)"

    return case, judge


def isothermal():
    t, a, e = 800.0, 1.0e8, 125.0e3
    k = a * math.exp(-e / (R * t))
    case = write_case(
        "isothermal",
        particle(D, 600.0, t, (0, 0.8, 0, 0.2),
                 extra=f"[particle.devolatilisation]\nrate = {{ pre_exponential = {a}, activation_energy = {e} }}\n"),
        gas(t, {"N2": 1.0}), properties(), run_section(7.0 / k, 0.05 / k, isothermal=True))

    def judge(r, h):
        v0 = h["volatiles"][0]
        exact = v0 * np.exp(-k * h["t"])
        keep = exact > 1e-6 * v0
        err = float(np.max(np.abs(h["volatiles"][keep] / exact[keep] - 1.0)))
        return err < 1e-8, f"k {k:.4f} 1/s, {int(keep.sum())} outputs to exp(-7): max |V/V_exact - 1| {err:.1e} (band 1e-8)"

    return case, judge


def tga_reference(h, fractions, t0, beta, hold):
    """V(t)/V_0 of parallel first-order fractions on T = min(T_0 + beta t, hold): Gauss-Legendre, 8 points per second."""
    t_end = float(h["t"][-1])
    edges = np.linspace(0.0, t_end, int(t_end) + 1)
    if 0 < (hold - t0) / beta < t_end:
        edges = np.union1d(edges, [(hold - t0) / beta])
    x, w = np.polynomial.legendre.leggauss(8)
    out = np.zeros_like(h["t"])
    for share, a, e in fractions:
        lo, hi = edges[:-1], edges[1:]
        s = 0.5 * (hi - lo)[:, None] * x[None, :] + 0.5 * (hi + lo)[:, None]
        temp = np.minimum(t0 + beta * s, hold)
        part = (0.5 * (hi - lo)[:, None] * w[None, :] * a * np.exp(-e / (R * temp))).sum(axis=1)
        integral = np.concatenate([[0.0], np.cumsum(part)])
        out += share * np.exp(-np.interp(h["t"], edges, integral))
    return out


def tga():
    case = CASES / "particle_tga_three_components.toml"
    fractions = [(0.30, 1.0e7, 100.0e3), (0.45, 1.0e15, 200.0e3), (0.25, 1.0e16, 250.0e3)]

    def judge(r, h):
        v0 = h["volatiles"][0]
        exact = v0 * tga_reference(h, fractions, 303.15, 0.1666666666666667, 1173.15)
        err = float(np.max(np.abs(h["volatiles"] - exact)) / v0)
        ramp = h["temperature"] < 1173.15 - 1e-6
        dtg = -np.gradient(h["volatiles"][ramp], h["temperature"][ramp])
        peaks = [float(h["temperature"][ramp][i]) for i in range(1, len(dtg) - 1)
                 if dtg[i] > dtg[i - 1] and dtg[i] >= dtg[i + 1] and dtg[i] > 0.05 * dtg.max()]
        left = h["mass"][-1]
        return err < 1e-5, (f"{len(h['t'])} outputs at 10 K/min: max |V - quadrature| {err:.1e} of V_0 (band 1e-5); "
                            f"DTG peaks at {', '.join(f'{p:.0f}' for p in peaks)} K; residue {left:.4f}")

    return case, judge


def char_kinetic(alpha):
    rho, t, a, e, x = 300.0, 1200.0, 3.0e-3, 100.0e3, 0.21
    rate = a * math.exp(-e / (R * t)) * x * P  # kg C/(m2 s)
    exact = mass(D, rho) / (math.pi * D * D * rate) * (3.0 if alpha == 1 else 1.0)
    name = f"kinetic{int(alpha)}"
    case = write_case(
        name,
        particle(D, rho, t, (0, 0, 1, 0), extra=f"burning_mode = {float(alpha)}\n[particle.char]\n"
                 f"oxidation = {{ pre_exponential = {a}, activation_energy = {e} }}\n"),
        gas(t, {"O2": x, "N2": 1 - x}), properties(), run_section(1.2 * exact, exact / 400, isothermal=True))

    def judge(r, h):
        tb = r["events"]["burnout"]
        err = abs(tb / exact - 1.0)
        return err < 0.005, f"burnout {tb:.5f} s, exact {exact:.5f} s: {err:.1e} (band 0.5 %)"

    return case, judge


def char_diffusion():
    rho, t, x = 300.0, 1500.0, 0.21
    a = 1.0e3  # kg/(m2 s Pa): the kinetic resistance is 1e-7 of the film's
    g = 2.0 * D_O2 * P / (R * t)  # Sh D c (mol/(m s)), Sh = 2
    gk = a * P / W_C  # mol/(m2 s), CO2 only (nu = 1)
    coef = 2.0 * W_C * x / rho  # (d0^2 - d^2)/(2 g) + (d0 - d)/gk = coef t
    exact = (D * D / (2 * g) + D / gk) / coef
    case = write_case(
        "diffusion",
        particle(D, rho, t, (0, 0, 1, 0), extra="burning_mode = 1.0\n[particle.char]\n"
                 f"oxidation = {{ pre_exponential = {a}, activation_energy = 0.0 }}\n"
                 "co_co2 = { pre_exponential = 0.0, activation_energy = 0.0 }\n"),
        gas(t, {"O2": x, "N2": 1 - x}), properties(diffusivity=True), run_section(1.1 * exact, exact / 500, isothermal=True))

    def judge(r, h):
        # d of the exact solution: d^2/(2 g) + d/gk = d0^2/(2 g) + d0/gk - coef t
        rhs = D * D / (2 * g) + D / gk - coef * h["t"]
        aq, bq = 1 / (2 * g), 1 / gk
        d_exact = np.where(rhs > 0, (-bq + np.sqrt(bq * bq + 4 * aq * np.maximum(rhs, 0))) / (2 * aq), 0.0)
        keep = d_exact > 0.05 * D
        err = float(np.max(np.abs(h["diameter"][keep] - d_exact[keep])) / D)
        tb = r["events"]["burnout"]
        burn = abs(tb / exact - 1.0)
        passed, missed = all_of([("d^2 law 1 %", err < 0.01), ("burnout 1 %", burn < 0.01)])
        return passed, (f"{int(keep.sum())} outputs: max |d - exact| {err:.1e} of d_0; burnout {tb:.4f} s, "
                        f"exact {exact:.4f} s: {burn:.1e} (band 1 %)" + missed)

    return case, judge


def competing():
    t, d = 1500.0, 1.0e-4
    routes = [(2.0e5, 104.6e3, 0.7), (1.3e7, 167.0e3, 0.0)]  # the two steps of Kobayashi et al. (1977)
    k1, k2 = (a * math.exp(-e / (R * t)) for a, e, _ in routes)
    extra = f"""[[particle.devolatilisation.routes]]
pre_exponential = {routes[0][0]}
activation_energy = {routes[0][1]}
char_yield = {routes[0][2]}
products = {{ CO = 0.1, CO2 = 0.05, H2O = 0.1, CH4 = 0.05 }}

[[particle.devolatilisation.routes]]
pre_exponential = {routes[1][0]}
activation_energy = {routes[1][1]}
"""
    case = write_case("competing", particle(d, 600.0, t, (0, 0.8, 0, 0.2), extra=extra), gas(t, {"N2": 1.0}),
                      properties(), run_section(40.0 / (k1 + k2), 0.1 / (k1 + k2), isothermal=True))

    def judge(r, h):
        m0 = r["start"]["mass"]
        v0 = r["start"]["fractions"][1]
        exact = m0 * v0 * 0.7 * k1 / (k1 + k2)
        err = abs(r["totals"]["char_formed"] / exact - 1.0)
        return err < 1e-10, (f"k1/(k1 + k2) {k1 / (k1 + k2):.4f}: char formed {r['totals']['char_formed'] / (m0 * v0):.6f} "
                             f"of V_0, exact {exact / (m0 * v0):.6f}: {err:.1e} (band 1e-10)")

    return case, judge


def radiation():
    rho, t0, eps, t_r = 2000.0, 300.0, 0.9, 1400.0
    ea = eps * math.pi * D * D
    t = T_G
    for _ in range(60):  # Newton on h A (T_g - T) + eps sigma A (T_r^4 - T^4) = 0
        f = HA * (T_G - t) + ea * SIGMA * (t_r**4 - t**4)
        t += f / (HA + 4 * ea * SIGMA * t**3)
    tau = mass(D, rho) * 1000.0 / (HA + 4 * ea * SIGMA * t**3)
    case = write_case("radiation", particle(D, rho, t0, (0, 0, 0, 1), emissivity=eps),
                      gas(T_G, {"N2": 1.0}, extra=f"radiation_temperature = {t_r}\n"), properties(),
                      run_section(30 * tau, 0.1))

    def judge(r, h):
        err = abs(h["temperature"][-1] / t - 1.0)
        return err < 0.005, f"T_p {h['temperature'][-1]:.4f} K, balance {t:.4f} K: {err:.1e} (band 0.5 %)"

    return case, judge


def rdf(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    r = report("rdf", out)
    c = r["closure"]
    ev = r["events"]
    el = max(c["elements"].values())
    ordered = ev["drying_end"] < ev["devolatilisation_95"] < ev["burnout"] < r["series"][-1]["t"]
    passed, missed = all_of([
        ("mass 1e-10", c["mass"] < 1e-10),
        ("elements 1e-10", el < 1e-10),
        ("energy 1e-10", c["energy"] < 1e-10),
        ("formation 1e-10", c["formation"] < 1e-10),
        ("events in order", ordered),
    ])
    return passed, (f"dry {ev['drying_end']:.2f} s, 95 % volatiles {ev['devolatilisation_95']:.2f} s, burnout "
                    f"{ev['burnout']:.2f} s, peak {ev['peak_temperature'][0] - 273.15:.0f} C; closed: mass {c['mass']:.0e}, "
                    f"elements {el:.0e}, energy {c['energy']:.0e}, formation {c['formation']:.0e}" + missed)


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        missing = [n for n in names if not (WORK / "pictures" / n).exists()]
        return not missing, "wrote " + ", ".join(names) if not missing else "missing " + ", ".join(missing)

    return judge


def main():
    global FOEHN
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Solid fuel particle check (step 35, BFB-5). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("kernel single-particle tests", ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "solid_fuel"],
             tests(11))
        for name, make in [
            ("inert particle heating", inert),
            ("drying plateau, latent heat", plateau),
            ("drying time, heat-transfer limit", drying),
            ("isothermal devolatilisation", isothermal),
            ("TGA ramp, three fractions", tga),
            ("char kinetic limit, constant d", lambda: char_kinetic(0)),
            ("char kinetic limit, shrinking", lambda: char_kinetic(1)),
            ("char diffusion limit, d2 law", char_diffusion),
            ("competing routes", competing),
            ("radiation balance", radiation),
        ]:
            if only and not any(word in name.lower() for word in only):
                continue
            case, judge = make()
            key = re.sub("[^a-z0-9]+", "-", name.lower()).strip("-")
            step(name, tool(key, case), judged(key, judge), needs=("latent.txt",) if "time" in name else ())
        step("generic RDF particle, freeboard",
             tool("rdf", CASES / "particle_generic_rdf.toml"), rdf)
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.fuel_particle", "all", str(WORK / "pictures"), FOEHN, str(WORK)],
            pictures(["fuel_particle_history.png", "fuel_particle_map.png", "fuel_particle_tga.png"]),
            fresh=["pictures"],
            needs=["rdf.json", "tga-ramp-three-fractions.json"],
        )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
