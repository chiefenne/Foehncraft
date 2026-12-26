"""One command that checks the all-speed compressible solver (step 33,
stages AS1 to AS5, AS7 to AS9, AS10a and AS10b) on this machine.

    python3 tools/check/all_speed.py
    python3 tools/check/all_speed.py --gpu    (on a machine with an NVIDIA GPU, stage AS5)

It builds foehn, runs the tests of the feature (and those of the deforming
mesh with the low-Mach form, which stage AS4 touched), the cases of the
gallery entries (the nozzle at four back pressures, with both fluxes; four
shock tubes with both fluxes; a wedge and an expansion corner at Mach 2; a
uniform stream and three pistons on a deforming mesh; a vessel that empties
through the nozzle; three runs that are interrupted and continued; four
cases on several ranks against one rank, byte for byte; carbon dioxide as a
real gas in a shock tube and the nozzle with two cubic equations of state,
and a state where it would condense; the plane nozzle from start
velocities a thousandth apart, with the pressure solves left to the
solver; hydrogen and air: a shock tube of two gases, a closed vessel that
burns to its equilibrium, a sound pulse in the mixture, a shock on a
cylinder of hydrogen, a contact of hydrogen and air carried at 100 m/s,
and one carried at 10 m/s in the low-Mach form with its own tests; k-ω SST
on the TMR flat plate at Mach 0.2 and 0.8 and in the transonic diffuser
with a weak and a strong shock; a strong under-expanded jet started from
still air with the pseudo-time step per cell; stage AS9b: the tests of the
start from a run on a coarser mesh, of the ramp of the acoustic Courant
number and of the implicit cross diffusion of k-ω SST; stage AS9: the Mach disk
of a round under-expanded jet against its measured place and an exhaust
valve on a flow bench and in blow-down, a sharp-edged slot against its exact
jet and a round orifice against measurements; stage AS10a: the
far field, with an airfoil at Mach 2 and a pressure pulse;
stage AS10b: a water hammer and two vessels behind an outlet; a
reacting afterburner, lit and unlit) and their pictures, and
prints one line per step:
PASS or FAIL and the numbers that matter. The whole output of a step is kept in
target/all-speed-check/NN-step.log, the results of the cases and the
pictures below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 (3.11 or later for the nozzle pictures) and cargo; the
twenty-three picture steps also need `pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas), for example `--only cavity,nozzle` after a failure.

The numbers are judged against the exact solutions of the cases (the same
bands as crates/foehncraft-flow/tests/compressible.rs), never against
stored results.

`--gpu` (stage AS5) builds the PTX kernels for the GPU found by
`nvidia-smi` and foehn with the `cuda` feature (installing Rust where
there is none, as on Colab: tools/notebooks/all_speed_colab.ipynb), then
runs eleven cases once on the CPU and once on the GPU: each GPU run
against the exact solution of its case with the bands above, the cell
fields of the two runs to rounding (the CPU sums exactly, the GPU keeps
its block sums), a restart on the GPU byte for byte, and the time per
outer iteration of the wedge on 86 400 cells on both. Needs h5py and
numpy as well.
"""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from itertools import pairwise
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

# the exact nozzle flow, the exact shock tube, the exact flow past a corner,
# the exact piston flows and the exact flows of a real gas (Python only)
from tools.plot import afterburner as engine
from tools.plot import closed_vessel_exact as hydrogen_vessel
from tools.plot import diamond_airfoil as airfoil
from tools.plot import hydrogen_air_contact as low_mach_contact
from tools.plot import nozzle_exact as nozzle
from tools.plot import orifice
from tools.plot import piston_exact as piston
from tools.plot import plenum as vessel_behind
from tools.plot import poppet_valve as exhaust_valve
from tools.plot import pressure_pulse as pulse
from tools.plot import real_gas_exact as real_gas
from tools.plot import round_jet as mach_disk
from tools.plot import sajben_diffuser as diffuser
from tools.plot import shock_tube_exact as riemann
from tools.plot import two_gas_tube_exact as two_gas
from tools.plot import vessel_exact as vessel
from tools.plot import water_hammer as hammer
from tools.plot import wedge_exact as corner_flow

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "all-speed-check"
CASES = "examples/cases/flow"

# the gas of all cases but those of a real gas: the molar mass of dry air, c_p = 1005 J/(kg K)
R_GAS = 8.314462618 / 0.0289647
GAMMA = 1005.0 / (1005.0 - R_GAS)

results = []
only = []  # with --only: words, one of which the name of a step must contain


def shown(path):
    """A path for a message: relative to the repository where it is inside."""
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(command):
    """Exit status, stdout, stderr and seconds of a command run in the repository."""
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
        # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return final_line(text)[:110]


def final_line(text):
    """The last line of an output, whole (`last_line` cuts it for the line of a step)."""
    return (text.strip().splitlines() or ["no output"])[-1]


def built(status, out, err):
    if status == 0:
        return True, "foehn built"
    # the first error says why, on the line of the step (the log has the rest)
    errors = [line.strip() for line in (err + out).splitlines() if "error" in line.lower()]
    return False, "the build failed" + (f": {errors[0][:120]}" if errors else "")


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def case(name, judge, folder=None, settings=(), allowed=(), open_mass=0.0):
    """A step that runs a case file and judges its `flow.json`; `settings`
    are `key=value` changes of the case (`--set`), `folder` the name of the
    output folder where it is not the name of the case, `allowed` the codes
    of warnings that do not fail the step (the judge reports them), `open_mass`
    the net mass flow that the last step of a run may leave open
    (of the largest boundary flow; foehn itself asks for 1e-6 and then ends with status 2)."""
    out = WORK / (folder or name)

    def judged(status, stdout, stderr):
        only_mass = False
        if status == 2 and open_mass and (out / "flow.json").is_file():
            result = json.loads((out / "flow.json").read_text())
            only_mass = (
                all("net mass flow out of the domain" in str(p) for p in result["failures"])
                and abs(result["solves"][0]["mass_imbalance"]) < open_mass
            )
        if status != 0 and not only_mass:
            return False, last_line(stderr)
        result = json.loads((out / "flow.json").read_text())
        if only_mass:
            result["failures"] = []
        problems = [
            str(p)[:90]
            for p in result["failures"] + result["warnings"]
            if not (isinstance(p, dict) and p.get("code") in allowed)
        ]
        if problems:
            return False, f"{len(problems)} warnings or failures, the first: {problems[0]}"
        return judge(result, result["solves"])

    changes = [word for s in settings for word in ("--set", s)]
    return [FOEHN, "flow", f"{CASES}/{name}.toml", "--out", str(out)] + changes, judged


def all_of(checks):
    """(passed, the names of the checks that failed) of a list of (name, condition)."""
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def sound_pulse(result, solves):
    s = solves[0]
    e, d = s["errors"], s["density"]
    c = d["compressible"]
    mass = abs(d["mass"] / d["mass_start"] - 1.0)
    energy = abs(c["total_energy"] - c["total_energy_start"]) / abs(c["total_energy_start"])
    ok, missed = all_of([
        ("velocity", e["l2"] < 1.5e-3 and e["linf"] < 4.5e-3),
        ("pressure", e["pressure_linf"] < 4e-3),
        ("mass", mass < 1e-11),
        ("total energy", energy < 1e-11),
        ("Courant number", 0.25 < c["acoustic_courant"] < 0.30),
    ])
    return ok, (
        f"velocity {e['l2']:.1e} and pressure {e['pressure_linf']:.1e} off the exact pulse, "
        f"mass {mass:.0e}, total energy {energy:.0e}{missed}"
    )


def tube_filling(result, solves):
    s = solves[0]
    d = s["density"]
    c = d["compressible"]
    growth = GAMMA * 0.1  # γ u t / L with u = 1 m/s, t = 10 ms, L = 0.1 m
    p_exact = math.exp(growth)
    m_exact = 1.0 + (p_exact - 1.0) / GAMMA
    t_exact = 300.0 * math.exp((GAMMA - 1.0) * 0.1)
    p_lo, p_hi = (c[k] / c["operating_pressure"] for k in ("pressure_min", "pressure_max"))
    m = d["mass"] / d["mass_start"]
    t_hot = s["scalars"][0]["max"]
    account = s["balance"]["largest_mass_relative"]
    ok, missed = all_of([
        ("pressure", abs(p_lo / p_exact - 1.0) < 2e-5 and abs(p_hi / p_exact - 1.0) < 2e-5),
        ("mass", abs(m / m_exact - 1.0) < 3e-5),
        ("temperature", abs(t_hot - t_exact) < 0.02),
        ("mass account of a step", account < 1e-8),
    ])
    return ok, (
        f"pressure ratio {p_hi:.6f} (exact {p_exact:.6f}), mass ratio {m:.6f} ({m_exact:.6f}), "
        f"closed end {t_hot:.2f} K ({t_exact:.2f}){missed}"
    )


def cavity(result, solves):
    s = solves[0]
    heat = s["scalars"][0]["energy"]["source"]
    work = s["balance"]["first_law"][0]["e_work"]
    mach = s["density"]["mach_max"]
    gap = abs(heat / work - 1.0)
    ok, missed = all_of([
        ("convergence", s["converged"]),
        ("iterations", 400 <= s["iterations"] <= 490),  # 446 where it was written
        ("lid work is heat", gap < 1e-4),
        ("Mach number", mach < 0.01),
    ])
    return ok, (
        f"{s['iterations']} iterations, work of the lid {work:.4e} W is heat to {gap:.0e}, Mach {mach:.4f}{missed}"
    )


def gas_film(result, solves):
    # the Reynolds equation of a gas film: h³ (p₁² − p₂²) / (24 μ R T L) per metre of depth
    exact = 1e-9 * (4e10 - 1e10) / (24.0 * 0.125 * R_GAS * 300.0 * 0.1) * 1e-3
    flows = []
    for s in solves:
        b = {b["name"]: b["mass_flow"] for b in s["boundaries"]}
        flows.append(0.5 * (b["xmax"] - b["xmin"]))
    # on N cells across the gap the discrete film carries 1 + 2/N² times the exact flow
    on_mesh = [m / (exact * (1.0 + 2.0 / n**2)) - 1.0 for m, n in zip(flows, (16.0, 32.0, 64.0))]
    extrapolated = flows[2] + (flows[2] - flows[1]) / 3.0
    first = solves[0]
    t = first["scalars"][0]
    heat = max(abs(s["scalars"][0]["energy"]["imbalance"]) for s in solves)
    ok, missed = all_of([
        ("three meshes", len(solves) == 3 and all(s["converged"] for s in solves)),
        ("mass flow", all(abs(x) < 1e-4 for x in on_mesh)),
        ("extrapolated mass flow", abs(extrapolated / exact - 1.0) < 1e-4),
        ("temperature", 299.998 < t["min"] and t["max"] < 300.001),
        ("heat balance", heat < 1e-7),
    ])
    return ok, (
        f"mass flow {on_mesh[0]:+.1e}, {on_mesh[1]:+.1e}, {on_mesh[2]:+.1e} off the film law on three meshes, "
        f"heat balance {heat:.0e} W{missed}"
    )


def tone_burst(result, solves):
    s = solves[0]
    c = s["density"]["compressible"]
    p_lo, p_hi = (c[k] - c["operating_pressure"] for k in ("pressure_min", "pressure_max"))
    t = s["scalars"][0]
    t_lo, t_hi = 1e3 * (t["min"] - 300.0), 1e3 * (t["max"] - 300.0)
    steps = s["transient"]["steps"]
    ok, missed = all_of([
        ("pressure", -80.0 < p_lo < -55.0 and 45.0 < p_hi < 62.0),  # −67 and +53 Pa where it was written
        ("temperature", -68.0 < t_lo < -47.0 and 38.0 < t_hi < 53.0),  # −57 and +45 mK
        ("steps", steps == 440),
        ("Courant number", 0.25 < c["acoustic_courant"] < 0.30),
    ])
    return ok, (
        f"{steps} steps, pressure {p_lo:+.0f} to {p_hi:+.0f} Pa, temperature {t_lo:+.0f} to {t_hi:+.0f} mK{missed}"
    )


def mass_flows(solve):
    return {b["name"]: b["mass_flow"] for b in solve["boundaries"]}


def nozzle_row(pe, folder):
    """The one-row nozzle with a normal shock for the back pressure `pe`
    (over the total pressure of the inlet) against the exact flow."""

    def judge(result, solves):
        s = solves[0]
        points = nozzle.read_line(WORK / folder / "line_axis.csv")
        flow = mass_flows(s)["outlet"] / nozzle.mass_flow(0.5 * 0.001 * 0.01) - 1.0
        exact, _, p02 = nozzle.shock(pe)
        found = nozzle.found_shock(points, pe)
        last = points[-1]
        mach = last["u"] / math.sqrt(GAMMA * R_GAS * last["temperature"])
        p0 = (last["p"] + nozzle.P0) / nozzle.P0 / nozzle.p_ratio(mach)
        ok, missed = all_of([
            ("convergence", s["converged"]),
            ("mass flow", abs(flow) < 1e-4),
            ("shock position", found is not None and abs(found - exact) < 0.0125),  # half a cell
            ("total pressure", abs(p0 / p02 - 1.0) < 1.5e-3),
        ])
        where = "no shock found" if found is None else f"shock at {found:.3f} l"
        return ok, (
            f"mass flow {flow:+.1e} off the choked one, {where} (exact {exact:.3f}), "
            f"total pressure behind it {p0:.4f} ({p02:.4f}){missed}"
        )

    return judge


def nozzle_supersonic(folder):
    """The one-row nozzle against a back pressure too low for a shock."""

    def judge(result, solves):
        s = solves[0]
        c = s["density"]["compressible"]
        last = nozzle.read_line(WORK / folder / "line_axis.csv")[-1]
        mach = last["u"] / math.sqrt(GAMMA * R_GAS * last["temperature"])
        p = (last["p"] + nozzle.P0) / nozzle.P0
        m_exact, p_exact = nozzle.state(last["x"] / nozzle.LENGTH_UNIT)
        flow = mass_flows(s)["outlet"] / nozzle.mass_flow(0.5 * 0.001 * 0.01) - 1.0
        listed = [b["boundary"] for b in c.get("supersonic_outflow", [])]
        ok, missed = all_of([
            ("convergence", s["converged"]),
            ("mass flow", abs(flow) < 1e-4),
            ("Mach number", abs(mach / m_exact - 1.0) < 0.01),
            ("pressure", abs(p / p_exact - 1.0) < 2e-3),
            ("outlet listed as supersonic", listed == ["outlet"]),
        ])
        return ok, (
            f"leaves at Mach {mach:.3f} (exact {m_exact:.3f}) and {p:.5f} of the total pressure "
            f"({p_exact:.5f}); the back pressure of 0.1 is not imposed{missed}"
        )

    return judge


def nozzle_plane(result, solves):
    s = solves[0]
    c = s["density"]["compressible"]
    flow = mass_flows(s)["outlet"] / nozzle.mass_flow(0.5 * 0.004 * 0.01) - 1.0
    mach = s["density"]["mach_max"]
    limited, interior = c.get("limited_faces", 0), c["interior_faces"]
    ok, missed = all_of([
        ("convergence", s["converged"]),
        ("mass flow", abs(flow) < 5e-4),  # -3.7e-5 where it was written
        ("Mach number", 1.95 < mach < 2.12),  # 2.07 in front of the exact shock
        ("limiter", 0 < limited < 0.02 * interior),
        # (solves that stop at their limit make the start chaotic: AS4b, section 9.10)
        ("pressure solves at their limit", c.get("pressure_solves_at_limit", 0) == 0),
    ])
    return ok, (
        f"{s['iterations']} iterations, mass flow {flow:+.1e} off the choked one, Mach up to {mach:.2f}, "
        f"limiter on {limited} of {interior} faces{missed}"
    )


def tube_mass_inflow(result, solves):
    s = solves[0]
    d = s["density"]
    c = d["compressible"]
    rate, time_, volume = 7.3537e-6, 1.0e-2, 0.1 * 0.0025 * 0.0025
    gain = (d["mass"] - d["mass_start"]) / (rate * time_) - 1.0
    p_exact = c["operating_pressure"] + GAMMA * R_GAS * 300.0 * rate * time_ / volume
    account = s["balance"]["largest_mass_relative"]
    ok, missed = all_of([
        ("mass gain", abs(gain) < 1e-8),
        ("pressure", all(abs(c[k] / p_exact - 1.0) < 5e-5 for k in ("pressure_min", "pressure_max"))),
        ("inlet mass flow", abs(mass_flows(s)["xmin"] / -rate - 1.0) < 1e-12),
        ("mass account of a step", account < 1e-8),
    ])
    return ok, (
        f"mass gain {gain:+.0e} off the inflow, pressure {c['pressure_max']:.1f} Pa (exact {p_exact:.1f}), "
        f"mass account of a step {account:.0e}{missed}"
    )


def open_tube(result, solves):
    s = solves[0]
    c = s["density"]["compressible"]
    back = s["errors"]["linf"]  # the velocity left over the one of the pulse
    p_lo, p_hi = (c[k] - c["operating_pressure"] for k in ("pressure_min", "pressure_max"))
    account = s["balance"]["largest_mass_relative"]
    ok, missed = all_of([
        ("reflection", back < 0.04),
        ("pressure left", -1.5 < p_lo and p_hi < 2.5),
        ("mass account of a step", account < 1e-8),
        ("no reflecting boundary listed", not c.get("reflecting")),
    ])
    return ok, (
        f"{100.0 * back:.1f} % of the pulse came back, {p_lo:+.2f} to {p_hi:+.2f} Pa left of 50 Pa, "
        f"mass account of a step {account:.0e}{missed}"
    )


def open_tube_fixed(result, solves):
    c = solves[0]["density"]["compressible"]
    p_lo, p_hi = (c[k] - c["operating_pressure"] for k in ("pressure_min", "pressure_max"))
    ok, missed = all_of([
        ("the pulse came back", p_lo < -45.0 and p_hi < 1.0),
        ("both ends listed as reflecting", c.get("reflecting") == ["xmin", "xmax"]),
    ])
    return ok, f"each half came back inverted ({p_lo:+.1f} Pa of 50 Pa); the run lists both ends as reflecting{missed}"


def overshoot_behind(folder, pe):
    """The largest pressure above the exact one behind the nozzle shock,
    over the pressure jump of the shock (from half a cell to 0.3 l behind
    the exact place)."""
    xs, m1, p02 = nozzle.shock(pe)
    jump = p02 * nozzle.p_ratio(nozzle.shock_m2(m1)) - nozzle.p_ratio(m1)
    worst = 0.0
    for q in nozzle.read_line(WORK / folder / "line_axis.csv"):
        x = q["x"] / nozzle.LENGTH_UNIT
        if xs + 0.0125 < x < xs + 0.3:
            worst = max(worst, ((q["p"] + nozzle.P0) / nozzle.P0 - nozzle.state(x, pe)[1]) / jump)
    return worst


def nozzle_hybrid(pe, folder, base):
    """The one-row nozzle with the hybrid flux (stage AS3b) for the back
    pressure `pe`; `base` is the folder of the pressure-based run."""

    def judge(result, solves):
        s = solves[0]
        c = s["density"]["compressible"]
        points = nozzle.read_line(WORK / folder / "line_axis.csv")
        flow = mass_flows(s)["outlet"] / nozzle.mass_flow(0.5 * 0.001 * 0.01) - 1.0
        exact = nozzle.shock(pe)[0]
        found = nozzle.found_shock(points, pe)
        cells = None if found is None else (found - exact) / 0.025
        over = overshoot_behind(folder, pe)
        faces, interior = c.get("shock_faces", 0), c["interior_faces"]
        ok, missed = all_of([
            ("convergence", s["converged"]),
            ("mass flow", abs(flow) < 1e-4),
            ("shock position", cells is not None and abs(cells) < 0.3),
            ("overshoot", over < 0.04),
            ("faces of the shock flux", 4 <= faces <= 16),
        ])
        before = ""
        if (WORK / base / "line_axis.csv").is_file():
            before = f" ({100.0 * overshoot_behind(base, pe):.1f} % with the pressure-based flux)"
        where = "no shock found" if cells is None else f"shock {cells:+.2f} cells from its exact place"
        return ok, (
            f"overshoot behind the shock {100.0 * over:.1f} % of the jump{before}, {where}, "
            f"shock flux on {faces} of {interior} faces{missed}"
        )

    return judge


def plane_start(start):
    """The plane nozzle with the hybrid flux from another start velocity
    (stage AS5): the solves that stop at `max_iter` go on, so the run ends
    where the start of 20 m/s ends (until stage AS4b a start of 19.999
    m/s ended in CMP003)."""

    def judge(result, solves):
        s = solves[0]
        c = s["density"]["compressible"]
        ref = json.loads((WORK / "nozzle_plane_hybrid" / "flow.json").read_text())["solves"][0]
        gap = mass_flows(s)["outlet"] / mass_flows(ref)["outlet"] - 1.0
        ok, missed = all_of([
            ("convergence", s["converged"] and s["iterations"] < 1900),  # 934 where it was written
            ("the mass flow of the start of 20 m/s", abs(gap) < 1e-6),
            ("pressure solves at their limit", c.get("pressure_solves_at_limit", 0) == 0),
        ])
        return ok, (
            f"from {start} m/s: {s['iterations']} iterations, mass flow {gap:+.0e} off the start of 20 m/s, "
            f"{c.get('pressure_solves_continued', 0)} of {c['pressure_solves']} solves went past max_iter{missed}"
        )

    return judge


def nozzle_plane_hybrid(result, solves):
    s = solves[0]
    c = s["density"]["compressible"]
    flow = mass_flows(s)["outlet"] / nozzle.mass_flow(0.5 * 0.004 * 0.01) - 1.0
    faces, interior = c.get("shock_faces", 0), c["interior_faces"]
    ok, missed = all_of([
        ("convergence", s["converged"] and s["iterations"] < 1900),  # 932 where it was written
        ("mass flow", abs(flow) < 5e-4),
        ("faces of the shock flux", 50 < faces < 0.1 * interior),
        ("pressure solves at their limit", c.get("pressure_solves_at_limit", 0) == 0),
    ])
    return ok, (
        f"{s['iterations']} iterations, mass flow {flow:+.1e} off the choked one, "
        f"shock flux on {faces} of {interior} faces{missed}"
    )


def shock_tube(folder, bands, hybrid, shock=True, closed=False, overshoot=0.1):
    """A shock tube against the exact Riemann solution (stage AS3b, check
    V2): `bands` for the mean errors of density, velocity and pressure;
    with the hybrid flux also the place of the shock, the overshoot behind
    it and the mass account of every step."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        c = d["compressible"]
        e = riemann.errors(str(WORK / folder))
        account = s["balance"]["largest_mass_relative"]
        checks = [
            ("density", e["density"] < bands[0]),
            ("velocity", e["velocity"] < bands[1]),
            ("pressure", e["pressure"] < bands[2]),
        ]
        note = (
            f"density {100.0 * e['density']:.2f} %, velocity {100.0 * e['velocity']:.2f} %, "
            f"pressure {100.0 * e['pressure']:.2f} % off the exact solution"
        )
        right = [w for w in e["shocks"] if w["side"] == "right" and w["cells_off"] is not None]
        if shock:
            checks.append(("a shock", bool(right)))
        if right:
            note += f", shock {right[0]['cells_off']:+.2f} cells, overshoot {100.0 * right[0]['overshoot']:.1f} % of the jump"
        if hybrid:
            faces = c.get("shock_faces", 0)
            checks.append(("mass account of a step", account < 1e-8))
            if right:
                checks += [
                    ("shock position", abs(right[0]["cells_off"]) < 0.25),
                    ("overshoot", right[0]["overshoot"] < overshoot),
                    ("faces of the shock flux", 4 <= faces <= 20),
                ]
            else:
                checks.append(("faces of the shock flux", c.get("shock_faces_max", 0) < 20))
            note += f", shock flux on {faces} faces"
            if closed:
                mass = d["mass"] / d["mass_start"] - 1.0
                energy = c["total_energy"] - c["total_energy_start"]
                checks += [("mass", abs(mass) < 1e-7), ("total energy", abs(energy) < 1e-8)]
                note += f", mass {mass:+.0e}, total energy {energy:+.0e} J"
        elif result["warnings"]:
            note += f"; steps not converged with this flux (mass account {account:.0e}, BAL001)"
        ok, missed = all_of(checks)
        return ok, note + missed

    return judge


def wall_force(solve, exact):
    """The force of the gas on the boundary `wall` (x and y) over the exact
    one, less one."""
    force = next(b["force"] for b in solve["boundaries"] if b["name"] == "wall")
    return [force[i] / exact[i] - 1.0 for i in range(2)]


def wedge(folder, hybrid):
    """The wedge of 10 degrees at Mach 2 (stage AS3c, check V5) against the
    exact oblique shock: the state behind the shock, the place of the shock
    on the two lines of the output, the overshoot behind it and, with the
    hybrid flux, the force on the wall and the hold of the blending."""

    def judge(result, solves):
        s = solves[0]
        c = s["density"]["compressible"]
        e = corner_flow.compare(str(WORK / folder), str(REPO / "examples/meshes/wedge_10.su2"))
        (p2, _, m2, _), b = e["exact"], e["behind"]
        cells = [o / (1.5 / 90.0) for o in e["shock_offsets"]]
        inflow = [(q["boundary"], q["faces"]) for q in c.get("supersonic_inflow", [])]
        checks = [
            ("convergence", s["converged"]),
            ("pressure behind the shock", abs(b[0] / p2 - 1.0) < (1.5e-3 if hybrid else 5e-3)),
            ("shock position", len(cells) == 2 and all(abs(o) < 1.0 for o in cells)),
            ("supersonic inflow listed", inflow == [("inlet", 60)]),
            ("pressure solves at their limit", c.get("pressure_solves_at_limit", 0) == 0),
        ]
        note = (
            f"{s['iterations']} iterations, p2/p1 {b[0]:.4f} (exact {p2:.4f}), Mach {b[2]:.4f} ({m2:.4f}), "
            f"shock {' and '.join(f'{o:+.2f}' for o in cells)} cells off, "
            f"overshoot {100.0 * e['overshoot']:.1f} % of the jump"
        )
        if hybrid:
            rise = (p2 - 1.0) * 101325.0 * 0.01  # N per 10 mm of depth and metre of wall along x
            force = wall_force(s, [rise * math.tan(math.radians(10.0)), -rise])
            held = c.get("blending_held")
            checks += [
                ("Mach number behind the shock", abs(b[2] - m2) < 3e-3),
                ("flow angle", abs(b[3] - 10.0) < 0.05),
                ("overshoot", e["overshoot"] < 0.15),
                ("wall force", all(abs(f) < 0.02 for f in force)),
                ("blending held", held is not None),
            ]
            note += (
                f", wall force {100.0 * force[0]:+.2f} % and {100.0 * force[1]:+.2f} % off the exact one, "
                f"blending held from iteration {held}"
            )
        else:
            checks.append(("the overshoot this flux leaves", e["overshoot"] > 0.2))
        ok, missed = all_of(checks)
        return ok, note + missed

    return judge


def expansion_corner(folder):
    """The corner that turns away by 10 degrees at Mach 2 (stage AS3c, check
    V5) against the fan of Prandtl and Meyer."""

    def judge(result, solves):
        s = solves[0]
        c = s["density"]["compressible"]
        e = corner_flow.compare(str(WORK / folder), str(REPO / "examples/meshes/expansion_10.su2"))
        (p2, _, m2, _), b = e["exact"], e["behind"]
        drop = (p2 - 1.0) * 101325.0 * 0.01
        force = wall_force(s, [-drop * math.tan(math.radians(10.0)), -drop])
        ok, missed = all_of([
            ("convergence", s["converged"]),
            ("pressure behind the fan", abs(b[0] / p2 - 1.0) < 0.02),
            ("Mach number behind the fan", abs(b[2] / m2 - 1.0) < 5e-3),
            ("flow angle", abs(b[3] + 10.0) < 0.3),
            (
                "mean differences on the lines",
                e["pressure_error"] < 0.022 and e["mach_error"] < 0.023 and e["angle_error"] < 0.55,
            ),
            ("wall force", all(abs(f) < 0.02 for f in force)),
            ("pressure solves at their limit", c.get("pressure_solves_at_limit", 0) == 0),
        ])
        return ok, (
            f"{s['iterations']} iterations, p2/p1 {b[0]:.4f} (exact {p2:.4f}), Mach {b[2]:.4f} ({m2:.4f}), "
            f"flow at {b[3]:.2f} degrees, mean pressure difference {e['pressure_error']:.4f} p1, "
            f"wall force {100.0 * force[0]:+.2f} % and {100.0 * force[1]:+.2f} % off{missed}"
        )

    return judge


def first_law_note(folder, checks, band):
    """The first law of the total energy of a run on a deforming mesh
    (stage AS4): the row `work on the moving wall` of its table against
    the change of the content; adds its checks and returns the note."""
    law = piston.first_law(str(WORK / folder))
    checks += [
        ("first law of the run", abs(law["relative"]) < band),
        ("work is the change of the content", abs(law["storage"] - law["wall_work"]) < band * abs(law["wall_work"])),
    ]
    return (
        f"work on the moving wall {law['wall_work']:+.4g} J = change of the total energy "
        f"(balance {law['balance']:+.0e} J)"
    )


def swinging_mesh(folder):
    """A uniform stream on a mesh that swings (stage AS4, check V7a): the
    velocity, the pressure and the temperature on the two lines of the
    output stay uniform to round-off."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        motion = s["transient"]["mesh_motion"]
        pts = [q for n in ("lower", "upper") for q in piston.read_table(str(WORK / folder / f"line_{n}.csv"))]
        du = max(max(abs(q["u"] - 100.0), abs(q["v"])) for q in pts)
        dp = max(abs(q["p"]) for q in pts)
        dt = max(abs(q["temperature"] - 300.0) for q in pts)
        mass = d["mass"] / d["mass_start"] - 1.0
        ok, missed = all_of([
            ("the mesh deforms", motion["volume_ratio_min"] < 0.9 and motion["volume_ratio_max"] > 1.1),
            ("swept volumes add up", motion["closure_max"] < 1e-13),
            ("velocity", du < 1e-8),
            ("pressure", dp < 1e-7),
            ("temperature", dt < 1e-10),
            ("mass", abs(mass) < 1e-12),
        ])
        return ok, (
            f"cells between {motion['volume_ratio_min']:.2f} and {motion['volume_ratio_max']:.2f} of their volume; "
            f"from uniform: velocity {du:.0e} m/s, pressure {dp:.0e} Pa, temperature {dt:.0e} K; mass {mass:+.0e}"
            f"{missed}"
        )

    return judge


def closed_cylinder(folder):
    """A closed cylinder compressed to a quarter and released (stage AS4,
    check V7b) against the isentrope, with the first law of the total
    energy of every step and of the run."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        e = piston.compare_cycle(str(WORK / folder))
        mass = d["mass"] / d["mass_start"] - 1.0
        ledger = s["transient"]["heat_relative_max"]
        checks = [
            ("top dead centre", abs(e["top"][0] - 1.0) < 3e-4 and abs(e["top"][1] - 1.0) < 3e-4),
            ("back at the start", abs(e["end"][0] - 1.0) < 1.5e-4 and abs(e["end"][1] - 1.0) < 1.5e-4),
            ("on the isentrope", e["isentrope"] < 1e-3),
            ("mass", abs(mass) < 1e-10),
            ("heat ledger of every step", ledger < 1e-8),
        ]
        law = first_law_note(folder, checks, 1e-8)
        ok, missed = all_of(checks)
        return ok, (
            f"top dead centre {e['top_state'][0] / 1000.0:.2f} kPa, {e['top_state'][1]:.2f} K (isentrope "
            f"{e['exact'][0] / 1000.0:.2f} kPa, {e['exact'][1]:.2f} K), after the period {e['end'][0] - 1.0:+.1e}, "
            f"mass {mass:+.0e}, {law}{missed}"
        )

    return judge


def pushed_piston(folder):
    """A piston pushed into the gas at 200 m/s (stage AS4, check V7c)
    against the exact shock."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        e = piston.compare_shock(str(WORK / folder))
        ex, b = e["exact"], e["behind"]
        mass = d["mass"] / d["mass_start"] - 1.0
        faces = d["compressible"].get("shock_faces", 0)
        checks = [
            ("pressure behind the shock", abs(b[0] - 1.0) < 5e-4),
            ("velocity behind the shock", abs(b[1] - 1.0) < 5e-4),
            ("temperature behind the shock", abs(b[2] - 1.0) < 1e-3),
            ("shock position", e["shock_offset"] is not None and abs(e["shock_offset"]) < 0.5),
            ("overshoot", e["overshoot"] < 0.05),
            ("warm cells at the piston", 0.0 <= e["wall_heating"] < 20.0),
            ("mass", abs(mass) < 1e-7),
            ("mass account of a step", s["balance"]["largest_mass_relative"] < 1e-8),
            ("faces of the shock flux", 4 <= faces <= 30),
        ]
        law = first_law_note(folder, checks, 1e-6)
        ok, missed = all_of(checks)
        return ok, (
            f"shock Mach {ex['mach']:.4f}: behind it {b[0] * ex['p'] / 1000.0:.2f} kPa (exact {ex['p'] / 1000.0:.2f}), "
            f"{b[2] * ex['t']:.2f} K ({ex['t']:.2f}), shock {e['shock_offset']:+.2f} cells, overshoot "
            f"{100.0 * e['overshoot']:.1f} % of the jump, first cell {e['wall_heating']:+.0f} K (start-up), {law}{missed}"
        )

    return judge


def pulled_piston(folder):
    """A piston pulled away from the gas at 150 m/s (stage AS4, check V7d)
    against the exact simple wave."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        e = piston.compare_expansion(str(WORK / folder))
        mass = d["mass"] / d["mass_start"] - 1.0
        checks = [
            ("pressure", e["pressure_error"] < 3e-4 and e["pressure_worst"] < 6e-3),
            ("velocity", e["velocity_error"] < 0.1 and e["velocity_worst"] < 1.5),
            ("temperature", e["temperature_error"] < 0.04 and e["temperature_worst"] < 0.5),
            ("pressure at the piston", abs(e["piston"] - 1.0) < 1e-4),
            ("entropy", -2.0 < e["entropy"][0] and e["entropy"][1] < 2.0),
            ("mass", abs(mass) < 1e-8),
        ]
        law = first_law_note(folder, checks, 1e-7)
        ok, missed = all_of(checks)
        return ok, (
            f"mean differences from the exact wave: pressure {e['pressure_error']:.1e} p1, velocity "
            f"{e['velocity_error']:.3f} m/s, temperature {e['temperature_error']:.3f} K; at the piston "
            f"{e['piston'] * e['exact'][0] / 1000.0:.3f} kPa (exact {e['exact'][0] / 1000.0:.3f}); entropy "
            f"{e['entropy'][0]:+.1f} to {e['entropy'][1]:+.1f} J/(kg K), {law}{missed}"
        )

    return judge


def vessel_emptying(folder):
    """A vessel that empties through the choked nozzle (stage AS4c, check
    V8) against the emptying law from 4 ms on, its isentrope, and the
    quasi-steady exact nozzle flow at the end."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        back = 101325.0
        run = WORK / folder
        volume, throat = vessel.volume(vessel.wall(str(REPO / "examples/meshes/nozzle_vessel.su2")), 0.01)
        rows = vessel.read_probe(str(run / "probes.csv"), "vessel")
        e = vessel.compare(rows, volume, throat, 0.004)
        isentrope = max(abs(t / (300.0 * (p / (2.0 * back)) ** ((GAMMA - 1.0) / GAMMA)) - 1.0) for _, p, t in rows)
        _, p_end, _ = rows[-1]
        # the nozzle at the end: the flow of the pressure ratio of that moment
        points = nozzle.read_line(str(run / "line_axis.csv"))
        pe = back / p_end
        xs, _, _ = nozzle.shock(pe)
        p1, p2 = nozzle.shock_pressures(pe)
        mid = 0.5 * (p1 + p2)
        x = [q["x"] / nozzle.LENGTH_UNIT for q in points]
        p = [(q["p"] + back) / p_end for q in points]
        mach = [math.hypot(q["u"], q["v"]) / math.sqrt(GAMMA * R_GAS * q["temperature"]) for q in points]
        found = next(
            (
                x[i] + (mid - p[i]) / (p[i + 1] - p[i]) * (x[i + 1] - x[i])
                for i in range(len(x) - 1)
                if x[i] > 1.5 and p[i] < mid <= p[i + 1]
            ),
            None,
        )
        left = max(i for i in range(len(x)) if x[i] < 1.5)
        worst = max(
            abs(m - nozzle.state(a, pe)[0]) for a, m in zip(x, mach) if a > 0.05 and abs(a - xs) > 0.1
        )
        law = s["balance"]["first_law"][0]
        continuity = d["compressible"]["continuity"]
        checks = [
            ("pressure against the law", e["pressure"] < 2e-3),
            ("temperature against the law", e["temperature"] < 6e-4),
            ("isentrope of the vessel", isentrope < 2e-4),
            ("pressure at the end", abs(p_end - 123600.0) < 400.0),
            ("sonic throat", 0.96 < mach[left] < 1.0 < mach[left + 1] < 1.04),
            ("shock position", found is not None and abs(found - xs) < 0.025),
            ("Mach number of the nozzle", worst < 0.012),
            ("continuity of the last step", abs(continuity) < 1e-7),
            ("first law", abs(law["relative"]) < 1e-6),
        ]
        ok, missed = all_of(checks)
        return ok, (
            f"vessel {rows[0][1] / 1000.0:.2f} to {p_end / 1000.0:.2f} kPa in {1000.0 * rows[-1][0]:.0f} ms "
            f"(law {e['end'][2] / 1000.0:.2f}), within {e['pressure']:.1e} of the law from 4 ms, isentrope "
            f"{isentrope:.0e}; shock at {found:.3f} l (exact {xs:.3f}), Mach within {worst:.3f}, "
            f"first law {law['relative']:+.0e}{missed}"
        )

    return judge


def real_gas_note(c):
    """The equation and the range of the compressibility factor of a real-gas run."""
    g = c["real_gas"]
    return g, f"{g['equation']}, Z {g['compressibility_min']:.3f} to {g['compressibility_max']:.3f}"


def real_gas_tube(folder, equation):
    """The CO2 shock tube with a cubic equation of state (stage AS4b, check
    V15 (c)) against the exact Riemann solution of the same equation: the
    mean errors, the place of the shock, mass, total energy and the first
    law of the run."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        c = d["compressible"]
        run = WORK / folder
        tube, e = real_gas.tube_errors(str(run))
        t_end, points = real_gas.read_line(str(run))
        mid = 0.5 * (tube.p + tube.R["p"])
        found = next(
            (
                a["x"] + (mid - a["p"]) / (b["p"] - a["p"]) * (b["x"] - a["x"])
                for a, b in pairwise(points)
                if a["x"] > tube.x0 and a["p"] >= mid > b["p"]
            ),
            None,
        )
        cells = None if found is None else (found - (tube.x0 + tube.speeds()["right"][0] * t_end)) / 0.0025
        mass = d["mass"] / d["mass_start"] - 1.0
        energy = c["total_energy"] - c["total_energy_start"]
        law = s["balance"]["first_law_run"][0]["relative"]
        gas, named = real_gas_note(c)
        ok, missed = all_of([
            ("the equation", gas["equation"] == equation),
            ("density", e["rho"] < 0.004),  # 0.0023 where it was written
            ("velocity", e["u"] < 0.006),  # 0.0037
            ("pressure", e["p"] < 0.004),  # 0.0021
            ("temperature", e["T"] < 0.003),  # 0.0016
            ("shock position", cells is not None and abs(cells) < 0.25),
            ("mass", abs(mass) < 1e-9),
            ("total energy", abs(energy) < 1e-7),
            ("first law of the run", abs(law) < 1e-8),
        ])
        where = "no shock found" if cells is None else f"shock {cells:+.2f} cells"
        return ok, (
            f"{named}; density {100.0 * e['rho']:.2f} %, velocity {100.0 * e['u']:.2f} %, pressure "
            f"{100.0 * e['p']:.2f} %, temperature {100.0 * e['T']:.2f} % off the exact solution "
            f"(p* {tube.p / 1e6:.4f} MPa), {where}, mass {mass:+.0e}, total energy {energy:+.0e} J{missed}"
        )

    return judge


def real_gas_nozzle(folder, equation):
    """The one-row nozzle with CO2 from 10 MPa and 500 K as a real gas
    (stage AS4b, check V15 (c)) against the exact flow of the same
    equation: the choked mass flow, the shock, the total pressure behind
    it and the total enthalpy away from it."""

    def judge(result, solves):
        s = solves[0]
        _, e = real_gas.nozzle_errors(str(WORK / folder))
        flow, found, exact = e["mass_flow"], e["shock"], e["shock_exact"]
        p0 = e["total_pressure"] / e["total_pressure_exact"] - 1.0
        gas, named = real_gas_note(s["density"]["compressible"])
        ok, missed = all_of([
            ("the equation", gas["equation"] == equation),
            ("convergence", s["converged"]),
            ("mass flow", abs(flow) < 1e-4),
            ("shock position", found is not None and abs(found - exact) < 0.0125),  # half a cell
            ("total pressure", abs(p0) < 1.5e-3),
            ("total enthalpy", e["enthalpy"] < 2e-3),
        ])
        where = "no shock found" if found is None else f"shock at {found:.4f} l"
        return ok, (
            f"{named}; mass flow {flow:+.1e} off the exact one, {where} (exact {exact:.4f}), total pressure "
            f"{p0:+.0e}, total enthalpy within {e['enthalpy']:.0e}{missed}"
        )

    return judge


def real_gas_plane(result, solves):
    s = solves[0]
    c = s["density"]["compressible"]
    _, e = real_gas.nozzle_errors(str(WORK / "real_gas_nozzle_plane_co2"), height=2e-3)
    faces, interior = c.get("shock_faces", 0), c["interior_faces"]
    gas, named = real_gas_note(c)
    ok, missed = all_of([
        ("convergence", s["converged"] and s["iterations"] < 1900),  # 1176 where it was written
        ("mass flow", abs(e["mass_flow"]) < 5e-4),  # -1.7e-5
        ("faces of the shock flux", 50 < faces < 0.1 * interior),
        ("pressure solves at their limit", c.get("pressure_solves_at_limit", 0) == 0),
        ("denser than an ideal gas", 0.92 < gas["compressibility_min"] < gas["compressibility_max"] < 1.0),
    ])
    return ok, (
        f"{s['iterations']} iterations, {named}, mass flow {e['mass_flow']:+.1e} off the exact one, "
        f"shock flux on {faces} of {interior} faces{missed}"
    )


def condenses(status, out, err):
    """A rarefaction of CO2 into the two-phase region of the equation stops
    with CMP009, which names the liquid."""
    text = out + err
    ok = status != 0 and "CMP009" in text and "liquid" in text
    found = re.search(r"no gas state at p = (\S+) Pa and T = (\S+) K", text)
    where = f" at {float(found.group(1)) / 1e6:.2f} MPa and {float(found.group(2)):.1f} K" if found else ""
    return ok, (f"stopped with CMP009{where}: the liquid is the stable root" if ok else last_line(err or out))


def hydrogen_tube(folder):
    """Hydrogen at 10 bar drives a shock into air (stage AS7, check V16):
    the mean errors against the exact solution of two gases with c_p(T),
    the shock, the mass fractions within [0, 1], the masses of hydrogen and
    oxygen, mass and total energy of the closed tube, and the rim of the
    contact: the hottest cell within ten cells of the exact contact above
    the hotter of the two gases beside it (52 K with the upwind composition
    of the energy's convection, 1.4 K since the energy convects the
    species' face composition, section 9.14 of the step page)."""

    def judge(result, solves):
        s = solves[0]
        d = s["density"]
        c = d["compressible"]
        run = str(WORK / folder)
        e = two_gas.errors(run)
        shock = next((x for x in e["shocks"] if x["side"] == "right"), None)
        cells = None if shock is None else shock["cells_off"]
        lo, hi = e["fractions"]
        species = two_gas.species_masses(run)
        mass = d["mass"] / d["mass_start"] - 1.0
        energy = c["total_energy"] / c["total_energy_start"] - 1.0
        rim = two_gas.contact_rim(run)
        ok, missed = all_of([
            ("pressure", e["pressure"] < 0.005),  # 0.0026 where it was written
            ("velocity", e["velocity"] < 0.005),  # 0.0028
            ("temperature", e["temperature"] < 0.012),  # 0.0063
            ("shock position", cells is not None and abs(cells) < 0.5),  # +0.03
            ("mass fractions in [0, 1]", lo > -1e-10 and hi < 1.0 + 1e-10),  # -4e-13
            ("hydrogen and oxygen", max(abs(v) for v in species.values()) < 1e-8),  # 4e-10
            ("mass", abs(mass) < 1e-9),  # 3e-11
            ("total energy", abs(energy) < 1e-7),  # 2e-9
            ("contact rim", rim < 5.0),  # +1.4 K (+52 K before section 9.14)
        ])
        where = "no shock found" if cells is None else f"shock {cells:+.2f} cells"
        worst = max(species.values(), key=abs)
        return ok, (
            f"pressure {100.0 * e['pressure']:.2f} %, velocity {100.0 * e['velocity']:.2f} %, temperature "
            f"{100.0 * e['temperature']:.2f} % off the exact solution, {where}, Y in [{lo:.0e}, {hi:.6f}], "
            f"species {worst:+.0e}, mass {mass:+.0e}, contact rim {rim:+.1f} K{missed}"
        )

    return judge


def hydrogen_vessel_end(folder):
    """A closed vessel of hydrogen and air burns to the exact equilibrium
    at the internal energy of its start (stage AS7, check V12). The
    ledger of a gas at rest warns BAL001 and BAL004 (a known false alarm)."""

    def judge(result, solves):
        s = solves[0]
        run = str(WORK / folder)
        y0, t0, p0, _ = hydrogen_vessel.vessel(run)
        t, p, y = hydrogen_vessel.end_state(y0, t0, p0)
        tc, pc, yc = hydrogen_vessel.end_of_run(run)
        d = s["density"]
        mass = d["mass"] / d["mass_start"] - 1.0
        ok, missed = all_of([
            ("temperature", abs(tc - t) < 0.01),  # 1e-4 K where it was written
            ("pressure", abs(pc / p - 1.0) < 2e-5),  # 4e-8
            ("hydrogen left", abs(yc["H2"] / y["H2"] - 1.0) < 1e-3),  # 5e-7
            ("water", abs(yc["H2O"] - y["H2O"]) < 2e-6),  # 9e-10
            ("mass", abs(mass) < 1e-12),
            ("no failed reactor", s["chemistry"]["failed_cells"] == 0),
        ])
        return ok, (
            f"{tc:.3f} K and {pc:.1f} Pa (exact {t:.3f} K, {p:.1f} Pa), Y_H2 {yc['H2']:.4e} "
            f"(exact {y['H2']:.4e}), mass {mass:+.0e}{missed}"
        )

    return judge


def hydrogen_pulse(result, solves):
    """The pulse runs at the speed of sound of stoichiometric hydrogen and air (stage AS7, check V12)."""
    e = solves[0]["errors"]
    ok, missed = all_of([("velocity error", e["l2"] < 3e-3)])  # 1.2e-3 where it was written
    return ok, f"velocity error {e['l2']:.1e} (L2) against d'Alembert at 408.78 m/s{missed}"


def hydrogen_bubble(result, solves):
    """A shock rolls up a cylinder of hydrogen (stage AS7, the gallery case): the mass fractions stay
    within [0, 1], the shock flux acts."""
    s = solves[0]
    c = s["density"]["compressible"]
    ys = [x for x in s["scalars"] if x["name"].startswith("Y_")]
    lo, hi = min(x["min"] for x in ys), max(x["max"] for x in ys)
    ok, missed = all_of([
        ("mass fractions in [0, 1]", lo > -1e-8 and hi < 1.0 + 1e-8),
        ("shock flux", 0 < c.get("shock_faces_max", 0) < 0.1 * c["interior_faces"]),
    ])
    return ok, (
        f"Y in [{lo:.0e}, {hi:.9f}], shock flux on at most {c.get('shock_faces_max', 0)} of "
        f"{c['interior_faces']} faces{missed}"
    )


def moving_contact(folder):
    """A contact of hydrogen and air at 300 K and 1 bar moved at 100 m/s
    through the tube (stage AS8c): within 0.05 m of it the velocity and the
    pressure stay (±15 % and ±1.7 kPa with an interpolated face density,
    section 9.16 of the step page)."""

    def judge(result, solves):
        path = WORK / folder / "line_axis.csv"
        with open(path) as f:
            rows = [line for line in f if not line.startswith("#")]
        head = rows[0].strip().split(",")
        pts = [dict(zip(head, map(float, r.split(",")))) for r in rows[1:]]
        xc = 0.4 + 100.0 * solves[0]["transient"]["time"]
        near = [q for q in pts if abs(q["x"] - xc) < 0.05]
        u = [q["u"] for q in near]
        # the line holds the pressure over the operating pressure (101 325 Pa)
        p = [q["p"] + 101325.0 - 1.0e5 for q in near]
        ok, missed = all_of([
            ("velocity", 99.0 < min(u) and max(u) < 101.0),  # 99.6 to 100.0 m/s
            ("pressure", -300.0 < min(p) and max(p) < 300.0),  # -39 to +1 Pa
        ])
        return ok, (
            f"velocity {min(u):.2f} to {max(u):.2f} m/s, pressure {min(p):+.0f} to {max(p):+.0f} Pa "
            f"off 1 bar within 0.05 m of the contact{missed}"
        )

    return judge


def low_mach(equal):
    """A contact of hydrogen and air carried at 10 m/s in the low-Mach form
    (stage AS8c): the two temperatures stay, and the air behind the contact
    keeps its speed from step to step (3 to 19 m/s at one temperature
    before the conservative storage of ρY, section 9.16 of the step page)."""

    def judge(result, solves):
        r = low_mach_contact.ranges(str(WORK / ("h2_contact_300" if equal else "h2_contact")))
        tl, th = r["temperature"]
        al, ah = r["air"]
        if equal:
            checks = [("temperature", 299.5 < tl and th < 300.5), ("air", 9.95 < al and ah < 10.05)]  # 9.987-10.016
        else:
            checks = [("temperature", 299.9 < tl and th < 560.1), ("air", 9.7 < al and ah < 10.3)]  # 9.80-10.25
        ok, missed = all_of(checks)
        return ok, (
            f"temperature {tl:.2f} to {th:.2f} K at the contact, the air 0.3 m behind it "
            f"{al:.3f} to {ah:.3f} m/s (exact 10){missed}"
        )

    return judge


def plate_friction(result, solves):
    """C_f at x = 0.97 m and the convergence of a flat-plate run."""
    s = solves[0]
    return s["converged"], s["wall_probes"][0]["skin_friction"]


def plate_incompressible(result, solves):
    """The TMR plate with the low-Mach form, the reference of the two all-speed plates (stage AS8)."""
    converged, cf = plate_friction(result, solves)
    return converged, f"C_f(0.97) {cf:.4e}, {solves[0]['iterations']} iterations" + ("" if converged else "; NOT CONVERGED")


def incompressible_friction():
    """C_f of the incompressible plate of the step before, or None."""
    path = WORK / "tmr_plate_sst" / "flow.json"
    if not path.is_file():
        return None
    return json.loads(path.read_text())["solves"][0]["wall_probes"][0]["skin_friction"]


def plate_mach02(result, solves):
    """The plate at Mach 0.2 has the friction of the incompressible plate to 1 % (stage AS8)."""
    converged, cf = plate_friction(result, solves)
    ci = incompressible_friction()
    if ci is None:
        return False, "the incompressible plate has not run (its step comes first)"
    ok, missed = all_of([("converged", converged), ("C_f", abs(cf / ci - 1.0) < 0.01)])  # -0.38 %
    return ok, f"C_f(0.97) {cf:.4e} against {ci:.4e} incompressible ({100 * (cf / ci - 1):+.2f} %){missed}"


def plate_mach08(folder):
    """The adiabatic plate at Mach 0.8 (stage AS8): the recovery factor against Pr^(1/3) (band 0.03,
    measured factors of turbulent layers 0.87 to 0.91) and C_f against the incompressible plate by the
    transformation of van Driest II with the wall temperature of the run (band 2 %), the bands of
    adiabatic_plate_at_mach_0_8_has_the_recovery_temperature_and_the_friction_of_van_driest."""

    def judge(result, solves):
        converged, cf = plate_friction(result, solves)
        wall = next(x["wall"] for x in solves[0]["wall_probes"][0]["scalars"] if x["name"] == "temperature")
        edge = nozzle.read_line(WORK / folder / "line_x097.csv")[-1]
        r = (wall - edge["temperature"]) / (edge["u"] ** 2 / (2.0 * 1005.0))
        pr = 6.45124e-5 * 1005.0 / 0.0900488
        ci = incompressible_friction()
        if ci is None:
            return False, "the incompressible plate has not run (its step comes first)"
        m = wall / edge["temperature"] - 1.0
        fc = m / math.asin(math.sqrt(1.0 - edge["temperature"] / wall)) ** 2
        white = lambda re: 0.455 / math.log(0.06 * re) ** 2
        ratio = white(5.0e6 * 0.97 / fc) / fc / white(5.0e6 * 0.97)
        ok, missed = all_of([
            ("converged", converged),
            ("recovery factor", abs(r - pr ** (1.0 / 3.0)) < 0.03),  # 0.8756
            ("C_f against van Driest II", abs(cf / ci / ratio - 1.0) < 0.02),  # 0.9419 / 0.9418
        ])
        return ok, (
            f"recovery factor {r:.4f} (Pr^1/3 {pr ** (1.0 / 3.0):.4f}), C_f/C_f,inc {cf / ci:.4f} "
            f"(van Driest II {ratio:.4f}){missed}"
        )

    return judge


def sajben(folder, separated):
    """The transonic diffuser (stage AS8, check V4): a normal shock behind the throat on the middle line,
    the total pressure ahead of it that of the inlet to 1 % (the core is isentropic there), behind it
    the normal-shock ratio at the Mach number ahead to 2.5 % (the shock is smeared over about six cells
    and the core of the strong case speeds up behind it: -0.5 % and +1.4 % where it was written), and
    in the strong case flow turned back along the upper wall. Not compared with the measurements."""

    def judge(result, solves):
        sh = diffuser.shock(str(WORK / folder))
        top = nozzle.read_line(WORK / folder / "wall_top.csv")
        back = [q["x"] / diffuser.THROAT for q in top if q["tau_x"] < 0.0]
        checks = [
            ("converged", solves[0]["converged"]),
            ("a shock behind the throat", sh["mach_ahead"] > 1.05 and 0.5 < sh["x"] < 4.0),
            ("total pressure ahead", abs(sh["total_ahead"] - 1.0) < 0.01),
            ("normal-shock loss", abs(sh["total_ratio"] / sh["total_ratio_exact"] - 1.0) < 0.025),
        ]
        if separated:
            checks.append(("separation at the upper wall", len(back) > 10))
        ok, missed = all_of(checks)
        sep = f", reversed at the top x/h* {min(back):.2f} to {max(back):.2f}" if back else ""
        return ok, (
            f"shock at x/h* {sh['x']:.2f}, Mach {sh['mach_ahead']:.3f} ahead, p0 ahead {sh['total_ahead']:.4f}, "
            f"behind/ahead {sh['total_ratio']:.4f} (normal shock {sh['total_ratio_exact']:.4f}){sep}, "
            f"{solves[0]['iterations']} it.{missed}"
        )

    return judge


# the jet start (stage AS9a): the total temperature of the nozzle's reservoir (K)
JET_TOTAL_TEMPERATURE = 1709.7


def jet_start(result, solves):
    """The under-expanded jet started from still air (stage AS9a): the run converges, no cell
    is limited in its last outer iteration (a run that still limits is not converged), no cell is hotter
    than the total temperature of the reservoir (to 0.5 %) or colder than 250 K (the air is at 300 K), the
    plume reaches Mach 2.5 to 3.5 in its first shock cell, and the step per cell has ramped to its
    Courant number. No reference data: the Mach-disk check V10 is stage AS9."""
    s = solves[0]
    c = s["density"]["compressible"]
    ls = c["local_step"]
    t = next(x for x in s["scalars"] if x["name"] == "temperature")
    mach = s["density"]["mach_max"]
    last = ls["last_pressure_limited"] + ls["last_temperature_limited"] + ls["last_clipped"]
    checks = [
        ("converged", s["converged"]),
        ("no cell limited at the end", last == 0),
        ("no cell above the total temperature", t["max"] <= 1.005 * JET_TOTAL_TEMPERATURE),
        ("no cell below 250 K", t["min"] >= 250.0),
        ("Mach 2.5 to 3.5", 2.5 <= mach <= 3.5),
        ("pressure above a fifth of the ambient", c["pressure_min"] > 0.2 * c["operating_pressure"]),
        ("the step at its Courant number", ls.get("courant") == 200.0),
    ]
    ok, missed = all_of(checks)
    return ok, (
        f"Mach {mach:.2f} at most, T {t['min']:.0f} to {t['max']:.0f} K, lowest p {c['pressure_min'] / 1e3:.1f} kPa, "
        f"cells limited in {ls['iterations_limited']} of {s['iterations']} it., {last} at the end{missed}"
    )


def round_jet(result, solves):
    """The Mach disk of the round under-expanded jet (stage AS9, check V10): its distance from the exit
    within 5 % of the measured law x/D = 0.67 sqrt(p0/pa) (Ashkenas & Sherman 1966) and no cell limited in
    the last outer iteration."""
    d = mach_disk.disk(str(WORK / "underexpanded_round_jet"))
    ls = solves[0]["density"]["compressible"]["local_step"]
    last = ls["last_pressure_limited"] + ls["last_temperature_limited"] + ls["last_clipped"]
    checks = [
        ("no cell limited at the end", last == 0),
        ("the disk within 5 % of the measured law", abs(d["x"] / d["measured"] - 1.0) < 0.05),
        ("Mach 4 to 5 ahead of it", 4.0 < d["mach_ahead"] < 5.0),
    ]
    ok, missed = all_of(checks)
    return ok, mach_disk.describe(str(WORK / "underexpanded_round_jet")) + missed


def valve_bench(result, solves):
    """The exhaust valve held 4 mm open (stage AS9, check V9): the discharge coefficient and the pressure on
    the seat within 10 % of the bench of Winroth, Ford & Alfredsson (2018). Known: the computed
    coefficient lies 6 % above the measured one, whatever the mesh and the turbulence model."""
    run = str(WORK / "poppet_valve_bench")
    v = exhaust_valve.bench(run)
    coefficient, ratio = v["measured"]
    ls = solves[0]["density"]["compressible"]["local_step"]
    checks = [
        ("no cell limited at the end", ls["last_pressure_limited"] + ls["last_temperature_limited"] + ls["last_clipped"] == 0),
        ("no more than the flow without losses", v["in"] < 1.0),
        ("discharge coefficient within 10 %", abs(v["in"] / coefficient - 1.0) < 0.10),
        ("seat pressure within 10 %", abs(v["ratio"] / ratio - 1.0) < 0.10),
        ("the pipe passes on the flow within 0.5 %", abs(v["out"] / v["in"] - 1.0) < 0.005),
    ]
    ok, missed = all_of(checks)
    return ok, exhaust_valve.describe(run) + missed


def valve_blowdown(result, solves):
    """A cylinder of 2 litres empties while its valve opens (stage AS9, check V9): the gas left in it stays
    on its isentrope (exact without heat from the walls), and the discharge coefficient is that of the
    valve held at the same lift. The measured mass flow is lower by a third; it is reported, not judged."""
    run = str(WORK / "poppet_valve_blowdown")
    v = exhaust_valve.blowdown(run)
    late = v["lift"] > 2.0
    isentrope = v["T"][0] * (v["p"] / v["p"][0]) ** (1.0 - 1.0 / v["gamma"])
    off = max(abs(v["T"][late] / isentrope[late] - 1.0))
    held = [c for lift, c in zip(v["lift"], v["coefficient"]) if lift > 2.0 and c == c]
    checks = [
        ("opened to 7 mm", v["lift"].max() > 7.0),
        ("temperature on the isentrope within 0.5 %", off < 0.005),
        ("discharge coefficient 0.93 to 1", min(held) > 0.93 and max(held) < 1.0),
    ]
    ok, missed = all_of(checks)
    return ok, (
        f"{v['p'][0] / 1e5:.2f} to {v['p'][-1] / 1e5:.2f} bar, {100 * off:.2f} % off the isentrope; "
        f"{exhaust_valve.describe_blowdown(run)}{missed}"
    )


def sharp_edge(name, band):
    """The flow coefficient of a sharp-edged opening (stage AS9, check V17) within `band` of its reference:
    Chaplygin's exact plane jet for the slot, the measurements of Callaghan & Bowden (NACA TN 1947, flow
    meter accurate to 2 %) for the round hole."""

    def judge(result, solves):
        run = str(WORK / name)
        v = orifice.coefficient(run)
        ls = solves[0]["density"]["compressible"]["local_step"]
        checks = [
            ("no cell limited at the end", ls["last_pressure_limited"] + ls["last_temperature_limited"] + ls["last_clipped"] == 0),
            (f"within {100 * band:.0f} % of the reference", abs(v["computed"] / v["reference"] - 1.0) < band),
        ]
        ok, missed = all_of(checks)
        return ok, orifice.describe(run) + missed

    return judge


def far_airfoil(result, solves):
    """The diamond airfoil at Mach 2 in a box of far fields (stage AS10a): lift and wave drag within 2 % of
    the exact shock-expansion solution."""
    run = str(WORK / "diamond_airfoil_mach2")
    c = airfoil.compare(run)
    (lift, drag), (lift_exact, drag_exact) = c["computed"], c["exact"]
    checks = [
        ("lift within 2 %", abs(lift / lift_exact - 1.0) < 0.02),
        ("wave drag within 2 %", abs(drag / drag_exact - 1.0) < 0.02),
    ]
    ok, missed = all_of(checks)
    return ok, airfoil.describe(run) + missed


def far_pulse(result, solves):
    """A pressure pulse leaves the box through far fields (stage AS10a): against the exact solution of Tam &
    Webb (1993) over all the times written, within 5 % of the pulse at any cell (the oblique ring returns about 3 %)."""
    found = pulse.errors(str(WORK / "pressure_pulse_far_field"))
    big = max(e[1] for e in found)
    ok, missed = all_of([("within 5 % of the pulse at every cell and time", big < 0.05)])
    return ok, f"largest difference from the exact pulse {100 * big:.2f} % of it ({len(found)} times)" + missed


def fixed_pulse(result, solves):
    """The same box with a velocity inlet and fixed pressures, for comparison: the ring comes back."""
    big = max(e[1] for e in pulse.errors(str(WORK / "pressure_pulse_fixed_outlets")))
    return big > 0.10, f"the ring comes back: {100 * big:.0f} % of the pulse, more than twice the far field's band"


def afterburner_lit(result, solves):
    """The lit afterburner: converged, the carbon and the heat of the gas at the nozzle exit against the
    fuel, the exhaust gas and the reactions, and a flame that holds. No measurement of this geometry."""
    v = engine.numbers(str(WORK / "afterburner"), True)
    carbon, heat = v["carbon at the exit over that given"], v["heat of the gas over that of the reactions"]
    burnt = v["share of the fuel's heat released"]
    checks = [
        ("converged", solves[0]["converged"]),
        ("carbon within 2 %", abs(carbon - 1.0) < 0.02),
        ("heat within 4 %", abs(heat - 1.0) < 0.04),
        ("more than half of the fuel's heat released", burnt > 0.5),
    ]
    ok, missed = all_of(checks)
    return ok, (
        f"{v['total temperature at the exit (K)']:.0f} K at the nozzle exit, {100 * burnt:.0f} % of the heat released, "
        f"carbon {100 * (carbon - 1):+.1f} %, heat {100 * (heat - 1):+.1f} %, {solves[0]['iterations']} it.{missed}"
    )


def afterburner_unlit(result, solves):
    """The same engine unlit: the total temperature of the exhaust gas is kept, and the thrust per mass flow
    of the lit run is larger by the square root of the total temperatures."""
    cold, lit = engine.numbers(str(WORK / "afterburner_unlit"), False), engine.numbers(str(WORK / "afterburner"), True)
    t0, t0_lit = (v["total temperature at the exit (K)"] for v in (cold, lit))
    gain = lit["thrust per mass flow (N s/kg)"] / cold["thrust per mass flow (N s/kg)"]
    law = math.sqrt(t0_lit / t0)
    checks = [
        ("converged", solves[0]["converged"]),
        ("total temperature kept within 0.5 %", abs(t0 / 1000.0 - 1.0) < 0.005),
        ("thrust per mass flow as the root of the total temperatures within 3 %", abs(gain / law - 1.0) < 0.03),
    ]
    ok, missed = all_of(checks)
    return ok, (
        f"thrust {cold['thrust (kN)']:.1f} kN, lit {lit['thrust (kN)']:.1f}; per mass flow x{gain:.3f}, "
        f"root of the temperatures x{law:.3f}; {t0:.1f} K of 1000{missed}"
    )


def water_hammer(result, solves):
    """A valve stops water of 1 m/s (stage AS10b, check V11): against the exact pressure at the valve."""
    v = hammer.judge(str(WORK / "water_hammer"))
    checks = [
        ("rise within 0.5 % of Joukowsky's", abs(v["rise"] - 1.0) < 0.005),
        ("fall within 1 %", abs(v["fall"] - 1.0) < 0.01),
        ("period within 0.5 % of 4 L/c", abs(v["period"] - 1.0) < 0.005),
        ("within 3 % of the rise over two periods, root mean square", v["rms"] < 0.03),
    ]
    ok, missed = all_of(checks)
    return ok, (
        f"rise x{v['rise']:.4f} of rho c du, fall x{v['fall']:.4f}, period x{v['period']:.4f} of 4 L/c, "
        f"root mean square {100 * v['rms']:.1f} % of the rise{missed}"
    )


def tube_with_vessel(result, solves):
    """The standing wave of a tube with a vessel of its own volume behind the outlet (stage AS10b)."""
    v = vessel_behind.resonator(str(WORK / "plenum_resonator"))
    tone = [x for k, x in v.items() if "frequency" in k]
    height = [x for k, x in v.items() if "amplitude" in k]
    ok, missed = all_of([
        ("frequency within 0.2 %", max(abs(x - 1.0) for x in tone) < 0.002),
        ("amplitude within 1 %", max(abs(x - 1.0) for x in height) < 0.01),
    ])
    return ok, f"frequency x{tone[0]:.4f}, amplitude x{height[0]:.4f} and x{height[1]:.4f} of the exact wave{missed}"


def filled_vessel(result, solves):
    """A choked nozzle fills a vessel (stage AS10b): dp/dt against gamma R T0 m*/V."""
    rate = vessel_behind.filling(str(WORK / "nozzle_fills_vessel"))["pressure rise"]
    return abs(rate - 1.0) < 0.01, f"pressure rise x{rate:.4f} of gamma R T0 m*/V (within 1 %)"


def restart(case_file, at, folder, settings=()):
    """A step that runs a case to its end and again from its restart file
    of step `at` (stage AS4c): both ends have the same bytes."""
    command = [sys.executable, "-m", "tools.check.restart_continues", FOEHN, f"{CASES}/{case_file}.toml", str(at),
               str(WORK / folder)] + list(settings)

    def judge(status, out, err):
        note = last_line(out if status == 0 else err or out)
        return status == 0 and note.startswith("same:"), note

    return command, judge


def on_ranks(case_file, counts, folder, settings=()):
    """A step that runs a case on one rank and on the ranks of `counts`
    (stage AS4d): every output file is the same, and with `restart=STEP` in
    `settings` the restart file of the largest count continues on fewer."""
    command = [sys.executable, "-m", "tools.check.ranks_same", FOEHN, f"{CASES}/{case_file}.toml",
               str(WORK / folder), counts] + list(settings)

    def judge(status, out, err):
        note = last_line(out if status == 0 else err or out)
        return status == 0 and note.startswith("same:"), note

    return command, judge


def wedge_on_ranks(folder, count):
    """The wedge on `count` ranks (stage AS4d): the files of one rank, and
    the run of `count` ranks against the exact oblique shock."""
    command, same = on_ranks("ranks_run_wedge_mach2", str(count), folder)
    exact = wedge(f"{folder}/{count}", True)

    def judge(status, out, err):
        ok, note = same(status, out, err)
        if not ok:
            return ok, note
        result = json.loads((WORK / folder / str(count) / "flow.json").read_text())
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        if problems:
            return False, f"{len(problems)} warnings or failures, the first: {problems[0]}"
        ok, numbers = exact(result, result["solves"])
        files = re.search(r"same: (\d+) files", note)
        return ok, f"{files.group(1) if files else '?'} files as on one rank; " + numbers

    return command, judge


def pictures(names):
    def judge(status, out, err):
        if "ModuleNotFoundError" in err:
            return False, "a Python module is missing: pip install matplotlib h5py numpy"
        if status != 0:
            return False, last_line(err)
        missing = [n for n in names if not (WORK / "pictures" / n).is_file()]
        if missing:
            return False, "not written: " + ", ".join(missing)
        return True, ", ".join(names) + f" in {shown(WORK / 'pictures')}"

    return judge


# the largest difference of a cell field between the CPU and the GPU run of a case, relative to the
# range of the field (stage AS5): the CPU sums exactly and the GPU keeps its block sums, so the runs
# agree to rounding. Where the switch of the shock flux (`flux_blending`) flips in some cells the band
# does not apply: a flipped switch moves a shock by a fraction of a cell, and two CPU runs whose inputs
# differ in the last bit differ as much (measured: the pushed piston 1e-2 of the range in 10 of 400
# cells, the steady wedge, whose blending is held, 0.17 in 1000 of 5400 cells; the numbers against
# the exact solutions stay in their bands). Such a run is judged by its exact solution alone.
GPU_LIMIT = 1e-3
BACKEND = "cuda"


def on_gpu(name, judge_of, folder, settings=()):
    """A step that runs a case on the CPU and on the GPU (stage AS5): the
    GPU run against the exact solution of the case (`judge_of(folder)` is
    the judge of the CPU step for the output folder `folder`), the cell
    fields of the two to rounding (`GPU_LIMIT`), and the seconds of both."""
    gpu = f"{folder}/{BACKEND}"
    command = [sys.executable, "-m", "tools.check.gpu_same", FOEHN, f"{CASES}/{name}.toml", str(WORK / folder),
               BACKEND] + list(settings)
    exact = judge_of(gpu)

    def judge(status, out, err):
        note = final_line(out if status == 0 else err or out)
        if status != 0 or not note.startswith("near:"):
            return False, note[:110]
        result = json.loads((WORK / gpu / "flow.json").read_text())
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        if problems:
            return False, f"GPU run: {len(problems)} warnings or failures, the first: {problems[0]}"
        ok, numbers = exact(result, result["solves"])
        d = float(re.search(r"largest difference (\S+) of the range", note).group(1))
        flips = int(re.search(r"switch differs in (\d+) cells", note).group(1))
        cpu, gpu_s = re.search(r"cpu (\S+) s, \w+ (\S+) s", note).groups()
        if flips:
            # see GPU_LIMIT: judged by the exact solution alone
            return ok, f"switch flipped in {flips} cells, CPU-GPU {d:.0e}, {cpu} s / {gpu_s} s; {numbers}"
        near = d <= GPU_LIMIT
        return ok and near, f"CPU-GPU {d:.0e}{'' if near else ' OUT OF BAND'}, {cpu} s / {gpu_s} s; {numbers}"

    return command, judge


def gpu_found(status, out, err):
    """The GPU of `nvidia-smi` (compute capability 7.0 or newer for the single-source kernels)."""
    global SM
    if status != 0:
        return False, "no NVIDIA GPU or driver: " + last_line(err or out)
    name, cc = (x.strip() for x in out.strip().splitlines()[0].split(",")[:2])
    SM = cc.replace(".", "")
    return int(SM) >= 70, f"{name}, compute capability {cc}" + ("" if int(SM) >= 70 else " (7.0 or newer needed)")


def timing(status, out, err):
    note = final_line(out if status == 0 else err or out)
    if status != 0 or not note.startswith("near:"):
        return False, note[:110]
    cpu, gpu_s = (float(x) for x in re.search(r"cpu (\S+) s, \w+ (\S+) s", note).groups())
    d = re.search(r"largest difference (\S+) of the range", note).group(1)
    return True, f"{cpu:.0f} s on the CPU, {gpu_s:.0f} s on the GPU ({cpu / gpu_s:.1f} times), CPU-GPU {d}"


def gpu_main(cargo):
    """The GPU check (`--gpu`, stage AS5): the cases on the CPU and the GPU of this machine."""
    from tools.bench.stage5_cloud import rust

    print(f"All-speed compressible solver on the GPU (step 33, AS5). Logs and results: {shown(WORK)}/. "
          "About 30 minutes on a Colab T4, most of it the build.\n", flush=True)
    query = ["nvidia-smi", "--query-gpu=name,compute_cap", "--format=csv,noheader"]
    try:
        found = step("GPU found", query, gpu_found)
    except FileNotFoundError:
        found = False
        results.append(("GPU found", False, WORK))
        print("FAIL  GPU found                          nvidia-smi is missing: no NVIDIA driver", flush=True)
    if not found:
        return
    rust()  # (installs Rust where there is none, as on Colab)
    if not step("PTX kernels for the GPU", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"], built):
        return
    if not step("build foehn with CUDA", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli", "--features", "cuda"],
                built):
        return
    gpu_cases()


def gpu_cases():
    """The steps of the GPU check after the build (with `BACKEND = "cpu"` they check themselves on a
    machine without a GPU: every field difference is then 0)."""

    def same(judge):
        """A judge for any output folder (it reads no file of the folder)."""
        return lambda folder: judge

    hybrid = "compressible.flux=hybrid"
    step("GPU: sound pulse in a tube", *on_gpu("sound_pulse_tube", same(sound_pulse), "gpu/sound_pulse_tube"))
    step("GPU: tube filled through inlet",
         *on_gpu("compressible_tube_filling", same(tube_filling), "gpu/tube_filling"))
    step("GPU: lid cavity at Mach 0.003", *on_gpu("cavity_re100_compressible", same(cavity), "gpu/cavity"))
    step("GPU: nozzle with a normal shock",
         *on_gpu("nozzle_shock", lambda f: nozzle_row(0.6784, f), "gpu/nozzle_shock"))
    step("GPU: nozzle shock, hybrid flux",
         *on_gpu("nozzle_shock", lambda f: nozzle_hybrid(0.6784, f, "gpu/nozzle_shock/cpu"), "gpu/nozzle_hybrid",
                 [hybrid]))
    step("GPU: plane nozzle, hybrid flux",
         *on_gpu("nozzle_plane", same(nozzle_plane_hybrid), "gpu/nozzle_plane_hybrid", [hybrid]))
    step("GPU: Sod shock tube",
         *on_gpu("shock_tube_sod", lambda f: shock_tube(f, [0.004, 0.008, 0.003], True, closed=True, overshoot=0.04),
                 "gpu/shock_tube_sod"))
    step("GPU: wedge at Mach 2", *on_gpu("wedge_mach2", lambda f: wedge(f, True), "gpu/wedge_mach2"))
    pushed = "compressible_piston_shock"
    step("GPU: piston pushed in, shock", *on_gpu(pushed, pushed_piston, "gpu/piston_shock"))
    step("GPU: vessel empties", *on_gpu("vessel_emptying_nozzle", vessel_emptying, "gpu/vessel"))
    step("GPU: real gas, CO2 nozzle",
         *on_gpu("real_gas_nozzle_co2", lambda f: real_gas_nozzle(f, "peng-robinson"), "gpu/real_gas_nozzle"))
    step("GPU: restart of the shock tube",
         *restart("shock_tube_sod", 80, "gpu/restart_sod", ["time.end_time=0.00016", f"run.backend={BACKEND}"]))
    # the time per outer iteration on a mesh of 86 400 cells (the wedge, four times finer each way)
    fine = WORK / "gpu" / "wedge_fine.su2"
    fine.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "examples/meshes/wedge.py", str(fine), "--nx", "360", "--ny", "240"], cwd=REPO,
                   check=False, capture_output=True)
    command, _ = on_gpu("wedge_mach2", same(wedge), "gpu/wedge_fine",
                        ["--timing", f"mesh.file='{fine}'", "solver.max_iterations=100"])
    step("GPU: wedge on 86400 cells, timing", command, timing)


def main():
    global FOEHN
    profile = "release"
    # an option this script does not know (`--help` too) prints the text above and runs nothing
    known = {"--profile": 1, "--only": 1, "--gpu": 0}
    words = sys.argv[1:]
    while words:
        if words[0] not in known or len(words) <= known[words[0]]:
            print(__doc__)
            sys.exit(0 if words[0] in ("-h", "--help") else 2)
        words = words[1 + known[words[0]] :]
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:  # a run of chosen steps keeps the results of the others
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    if "--gpu" in sys.argv:
        gpu_main(cargo)
        finish()
        return
    print(
        f"All-speed compressible solver check (step 33, AS1 to AS5, AS7, AS8, AS8b, AS8c, AS9a and AS9b). Logs and results: {shown(WORK)}/. "
        "About an hour after the build.\n"
    )
    flow_tests = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow"]

    def out(name):
        return str(WORK / name)

    plot = [sys.executable, "-m"]
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("all-speed tests", flow_tests + ["--test", "flow", "compressible::"], tests(59))
        # stage AS8c: the species mixtures of the low-Mach forms
        step("low-Mach species tests", flow_tests + ["--test", "flow2", "species::"], tests(LOW_MACH_SPECIES_TESTS))
        step(
            "limitation and diagnostic tests",
            flow_tests + ["--lib", "--", "limitations", "diag", "first_law::tests::total_energy", "local_step",
                          "start_from"],
            tests(LIB_TESTS),
        )
        # stage AS9b: the positive cross diffusion of k-ω SST taken by its tangent (steady all-speed runs)
        step(
            "k-omega SST kernel tests",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "turb::sst"],
            tests(SST_KERNEL_TESTS),
        )
        # stage AS4 changed how a deforming mesh starts a time step with a variable density (a fix of
        # stage MS0): the tests of the deforming mesh and of the motion bundles with the low-Mach form
        step(
            "deforming mesh tests, low-Mach form",
            flow_tests + ["--test", "flow", "--", "mesh_motion::", "engine_bundle::"],
            tests(4),
        )
        step("sound pulse in a tube", *case("sound_pulse_tube", sound_pulse))
        step("tube filled through its inlet", *case("compressible_tube_filling", tube_filling))
        step("lid cavity at Mach 0.003", *case("cavity_re100_compressible", cavity))
        step("gas film, pressure ratio 2", *case("gas_film_gap", gas_film))
        step("tone burst in a closed box", *case("sound_burst_box", tone_burst))
        # stage AS3: the nozzle against four back pressures (Pa), the plane nozzle, the boundaries
        back = "boundary.outlet.pressure="
        step("nozzle with a normal shock", *case("nozzle_shock", nozzle_row(0.6784, "nozzle_shock")))
        step(
            "nozzle, back pressure 0.50",
            *case("nozzle_shock", nozzle_row(0.5, "nozzle_50"), "nozzle_50", [back + "50662.5"]),
        )
        step(
            "nozzle, back pressure 0.85",
            *case("nozzle_shock", nozzle_row(0.85, "nozzle_85"), "nozzle_85", [back + "86126.25"]),
        )
        step(
            "nozzle with a supersonic outlet",
            *case("nozzle_shock", nozzle_supersonic("nozzle_10"), "nozzle_10", [back + "10132.5"]),
        )
        step("plane nozzle, 2880 cells", *case("nozzle_plane", nozzle_plane))
        step("tube filled by a mass flow", *case("compressible_tube_mass_inflow", tube_mass_inflow))
        step("sound pulse leaves an open tube", *case("sound_pulse_open_tube", open_tube))
        step(
            "open tube with fixed pressures",
            *case(
                "sound_pulse_open_tube", open_tube_fixed, "open_tube_fixed",
                ["boundary.xmin.non_reflecting=false", "boundary.xmax.non_reflecting=false"],
            ),
        )
        # stage AS3b: the hybrid flux in the nozzle (the pressure-based runs are the ones above) …
        hybrid = "compressible.flux=hybrid"
        step(
            "nozzle shock, hybrid flux",
            *case("nozzle_shock", nozzle_hybrid(0.6784, "nozzle_shock_hybrid", "nozzle_shock"), "nozzle_shock_hybrid",
                  [hybrid]),
        )
        step(
            "nozzle 0.50, hybrid flux",
            *case("nozzle_shock", nozzle_hybrid(0.5, "nozzle_50_hybrid", "nozzle_50"), "nozzle_50_hybrid",
                  [back + "50662.5", hybrid]),
        )
        step(
            "nozzle 0.85, hybrid flux",
            *case("nozzle_shock", nozzle_hybrid(0.85, "nozzle_85_hybrid", "nozzle_85"), "nozzle_85_hybrid",
                  [back + "86126.25", hybrid]),
        )
        step(
            "plane nozzle, hybrid flux",
            *case("nozzle_plane", nozzle_plane_hybrid, "nozzle_plane_hybrid", [hybrid]),
        )
        # … and four shock tubes against the exact Riemann solution, with both fluxes
        tubes = [
            ("Sod shock tube", "shock_tube_sod", [0.004, 0.008, 0.003], {"closed": True, "overshoot": 0.04}),
            ("Lax shock tube", "shock_tube_lax", [0.02, 0.004, 0.0045], {}),
            ("two rarefactions", "shock_tube_two_rarefactions", [0.0055, 0.0075, 0.0055], {"shock": False}),
            ("tube, ratio 30", "shock_tube_strong", [0.004, 0.01, 0.0025], {}),
        ]
        for title, name, bands, more in tubes:
            step(f"{title}, hybrid flux", *case(name, shock_tube(name, bands, True, **more)))
            step(
                f"{title}, pressure-based",
                *case(
                    name, shock_tube(name + "_pb", bands, False, shock=more.get("shock", True)), name + "_pb",
                    ["compressible.flux=pressure-based"], allowed=("BAL001",),
                ),
            )
        # stage AS3c: the supersonic inflow, a wedge and an expansion corner at Mach 2
        step("wedge at Mach 2, hybrid flux", *case("wedge_mach2", wedge("wedge_mach2", True)))
        step(
            "wedge at Mach 2, pressure-based",
            *case("wedge_mach2", wedge("wedge_mach2_pb", False), "wedge_mach2_pb", ["compressible.flux=pressure-based"]),
        )
        step("expansion corner at Mach 2", *case("expansion_corner_mach2", expansion_corner("expansion_corner_mach2")))
        # stage AS4: the deforming mesh, a uniform stream and three pistons against their exact solutions
        swing = "compressible_moving_mesh_free_stream"
        step("uniform stream, swinging mesh", *case(swing, swinging_mesh(swing)))
        cylinder, pushed, pulled = (f"compressible_piston_{n}" for n in ("adiabatic", "shock", "expansion"))
        step("closed cylinder, isentrope", *case(cylinder, closed_cylinder(cylinder)))
        step("piston pushed in: shock", *case(pushed, pushed_piston(pushed)))
        step("piston pulled away: simple wave", *case(pulled, pulled_piston(pulled)))
        # stage AS4c: the vessel that empties through the choked nozzle, and runs that are interrupted and
        # continued from their restart file (time steps with a shock, on a moving mesh; a steady run)
        emptying = "vessel_emptying_nozzle"
        step("vessel empties through the nozzle", *case(emptying, vessel_emptying(emptying)))
        step("restart: shock tube", *restart("shock_tube_sod", 80, "restart_sod", ["time.end_time=0.00016"]))
        step(
            "restart: piston on a moving mesh",
            *restart("compressible_piston_shock", 60, "restart_piston", ["time.end_time=0.00024"]),
        )
        step(
            "restart: steady nozzle with shock",
            *restart("nozzle_shock", 150, "restart_nozzle", ['compressible.flux="hybrid"']),
        )
        # stage AS4d: runs on several ranks write the files of one rank, and a restart file written on
        # four ranks continues on two and on one (time steps with a shock, a moving mesh, a steady run)
        step(
            "ranks: shock tube on 2 and 4",
            *on_ranks("shock_tube_sod", "2,4", "ranks_sod", ["restart=80", "time.end_time=0.00016"]),
        )
        step(
            "ranks: piston on a moving mesh",
            *on_ranks("compressible_piston_shock", "2,4", "ranks_piston", ["restart=60", "time.end_time=0.00024"]),
        )
        step(
            "ranks: steady nozzle with shock",
            *on_ranks("nozzle_shock", "2,4", "ranks_nozzle", ["restart=150", 'compressible.flux="hybrid"']),
        )
        step("ranks: wedge at Mach 2 on 3", *wedge_on_ranks("ranks_wedge", 3))
        # stage AS4b: carbon dioxide as a real gas, the kernel of the cubic equations against their own
        # derivatives and the NIST reference data, a shock tube and the nozzle against the exact
        # solutions of the same equation, both equations, a state where the gas would condense, a restart
        # and two rank counts
        step(
            "real-gas kernel tests",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "cubic"],
            tests(8),
        )
        tube_co2, nozzle_co2 = "real_gas_shock_tube_co2", "real_gas_nozzle_co2"
        srk = 'materials.co2.density.form="soave-redlich-kwong"'
        step("real gas: CO2 shock tube", *case(tube_co2, real_gas_tube(tube_co2, "peng-robinson")))
        step(
            "real gas: tube, Soave equation",
            *case(tube_co2, real_gas_tube("tube_co2_srk", "soave-redlich-kwong"), "tube_co2_srk",
                  [srk, "time.end_time=0.0005"]),
        )
        step("real gas: CO2 nozzle", *case(nozzle_co2, real_gas_nozzle(nozzle_co2, "peng-robinson")))
        step(
            "real gas: nozzle, Soave equation",
            *case(nozzle_co2, real_gas_nozzle("nozzle_co2_srk", "soave-redlich-kwong"), "nozzle_co2_srk", [srk]),
        )
        step(
            "real gas: nozzle, pressure-based",
            *case(nozzle_co2, real_gas_nozzle("nozzle_co2_pb", "peng-robinson"), "nozzle_co2_pb",
                  ["compressible.flux=pressure-based"]),
        )
        step("real gas: plane nozzle", *case("real_gas_nozzle_plane_co2", real_gas_plane))
        cold = ["analytic.left_temperature=350.0", "analytic.right_pressure=1.0e6", "analytic.right_temperature=300.0"]
        step(
            "real gas that would condense",
            [FOEHN, "flow", f"{CASES}/{tube_co2}.toml", "--out", out("tube_co2_condenses")]
            + [word for s in cold for word in ("--set", s)],
            condenses,
        )
        step("restart: real-gas tube", *restart(tube_co2, 40, "restart_tube_co2", ["time.end_time=0.00016"]))
        step(
            "ranks: real-gas tube on 2 and 4",
            *on_ranks(tube_co2, "2,4", "ranks_tube_co2", ["restart=40", "time.end_time=0.00016"]),
        )
        # stage AS5: the pressure solves left to the solver: the plane nozzle from two other starts
        for start in ("19.999", "20.1"):
            step(
                f"plane nozzle, start {start} m/s",
                *case("nozzle_plane", plane_start(start), f"plane_start_{start}",
                      [hybrid, f"initial.velocity=[{start}, 0.0, 0.0]"]),
            )
        # stage AS7: species mixtures and reacting flows, hydrogen and air
        step(
            "mixture gas unit tests",
            flow_tests + ["--lib", "mixture_gas"],
            tests(2),
        )
        step("hydrogen shock tube", *case("hydrogen_shock_tube", hydrogen_tube("hydrogen_shock_tube")))
        step(
            "closed hydrogen vessel",
            *case("hydrogen_closed_vessel", hydrogen_vessel_end("hydrogen_closed_vessel"),
                  allowed=("BAL001", "BAL004")),
        )
        step("sound pulse in hydrogen and air", *case("sound_pulse_hydrogen_air", hydrogen_pulse))
        step("shock on a hydrogen cylinder", *case("hydrogen_bubble_shock", hydrogen_bubble))
        # stage AS8c: contacts of hydrogen and air, all-speed and low-Mach
        moving = ["analytic.left_pressure=1e5", "analytic.left_velocity=100", "analytic.right_velocity=100"]
        step(
            "hydrogen-air contact at 100 m/s",
            *case("hydrogen_shock_tube", moving_contact("contact_300"), "contact_300", moving),
        )
        step("low-Mach hydrogen-air contact", *case("hydrogen_air_contact", low_mach(False), "h2_contact"))
        step(
            "low-Mach contact at one temperature",
            *case("hydrogen_air_contact", low_mach(True), "h2_contact_300", ["energy.initial=300.0"]),
        )
        # stage AS8: turbulence in the all-speed form
        step("flat plate, incompressible", *case("tmr_plate_sst", plate_incompressible))
        step("flat plate at Mach 0.2", *case("tmr_plate_sst_compressible", plate_mach02))
        mach08 = [
            "materials.air.viscosity=6.45124e-5",
            "materials.air.conductivity=0.0900488",
            "initial.velocity=[277.7776, 0.0, 0.0]",
            "initial.omega=2170.1",
            "boundary.xmin.velocity=[277.7776, 0.0, 0.0]",
            "boundary.xmin.omega=2170.1",
            "output.reference.velocity=277.7776",
            'solver.algorithm="coupled"',
        ]
        step(
            "adiabatic plate at Mach 0.8",
            *case("tmr_plate_sst_compressible", plate_mach08("plate_mach08"), "plate_mach08", mach08),
        )
        step("diffuser, weak shock", *case("sajben_diffuser", sajben("sajben_weak", False), "sajben_weak"))
        step(
            "diffuser, strong shock",
            *case("sajben_diffuser", sajben("sajben_strong", True), "sajben_strong",
                  ["boundary.outlet.pressure=97216.0"]),
        )
        # stage AS9a: the jet from still air with the step per cell (the plume is nearly steady, so the
        # run does not converge; the start leaves the balances of mass and energy open)
        step(
            "jet start from still air",
            *case("underexpanded_jet_start", jet_start, allowed=("BAL001", "BAL004")),
        )
        # stage AS9, check V10: a turbulent jet with a nearly steady mean, as the one above
        step(
            "Mach disk of a round jet",
            *case("underexpanded_round_jet", round_jet, allowed=("BAL001", "BAL004")),
        )
        # stage AS9, check V9: an exhaust valve
        step(
            "exhaust valve on a flow bench",
            *case("poppet_valve_bench", valve_bench, allowed=("BAL001", "BAL004")),
        )
        step(
            "cylinder empties through the valve",
            *case("poppet_valve_blowdown", valve_blowdown, allowed=("BAL001", "BAL004"), open_mass=1e-3),
        )
        # stage AS9, check V17: separation at a sharp edge. The slot's jet never quite comes to rest
        # (BAL004, some percent of the energy; 1e-6 of the mass); k is at its floor in the core of the round jet (TURB002)
        step(
            "sharp-edged slot, exact",
            *case("sharp_edged_slot", sharp_edge("sharp_edged_slot", 0.01), allowed=("BAL001", "BAL004"), open_mass=1e-5),
        )
        step(
            "sharp-edged round orifice, measured",
            *case("sharp_edged_orifice", sharp_edge("sharp_edged_orifice", 0.02), allowed=("BAL001", "TURB002")),
        )
        # stage AS10a: the far field against two exact solutions
        step("airfoil in a far field", *case("diamond_airfoil_mach2", far_airfoil))
        step("pulse leaves through a far field", *case("pressure_pulse_far_field", far_pulse))
        step("pulse between fixed outlets", *case("pressure_pulse_fixed_outlets", fixed_pulse))
        # stage AS10b: a liquid with a speed of sound, vessels behind an outlet
        step("water hammer", *case("water_hammer", water_hammer))
        step("tube with a vessel at its end", *case("plenum_resonator", tube_with_vessel))
        step("nozzle fills a vessel", *case("nozzle_fills_vessel", filled_vessel, allowed=("BAL001",)))
        # the reacting afterburner: all parts together
        step("reacting afterburner, lit", *case("afterburner", afterburner_lit, allowed=("BAL001", "BAL004")))
        step("afterburner unlit, nozzle closed", *case("afterburner_unlit", afterburner_unlit, allowed=("BAL001", "BAL004")))
        step(
            "pictures of the sound waves",
            plot + ["tools.plot.sound_waves", out("pictures"), out("sound_burst_box"), out("sound_pulse_tube")],
            pictures(["sound_burst_box.png", "sound_pulse_tube.png"]),
        )
        step(
            "picture of the compression heat",
            plot + ["tools.plot.compression_heat", out("pictures"), out("sound_burst_box"), out("sound_pulse_tube"),
                    out("compressible_tube_filling")],
            pictures(["compression_heat.png"]),
        )
        step(
            "pictures of the nozzle",
            plot + ["tools.plot.nozzle_shock", out("pictures"), out("nozzle_plane"), out("nozzle_50"),
                    out("nozzle_shock"), out("nozzle_85"), out("nozzle_10")],
            pictures(["nozzle_shock_fields.png", "nozzle_shock_profiles.png"]),
        )
        step(
            "picture of the open tube",
            plot + ["tools.plot.open_tube", out("pictures"), out("sound_pulse_open_tube"), out("open_tube_fixed")],
            pictures(["sound_pulse_open_tube.png"]),
        )
        step(
            "pictures of the shock flux",
            plot + ["tools.plot.shock_flux", out("pictures"), "--plane", out("nozzle_plane_hybrid"), "--nozzle",
                    out("nozzle_50"), out("nozzle_50_hybrid"), out("nozzle_shock"), out("nozzle_shock_hybrid"),
                    out("nozzle_85"), out("nozzle_85_hybrid"), "--tubes"]
            + [out(name + tail) for _, name, _, _ in tubes for tail in ("_pb", "")],
            pictures(["shock_flux_fields.png", "shock_flux_nozzle.png", "shock_tubes.png"]),
        )
        step(
            "pictures of wedge and corner",
            plot + ["tools.plot.wedge_flow", out("pictures"), out("wedge_mach2"), out("wedge_mach2_pb"),
                    out("expansion_corner_mach2")],
            pictures(["wedge_fields.png", "expansion_fields.png", "wedge_profiles.png"]),
        )
        step(
            "pictures of the pistons",
            plot + ["tools.plot.piston_flow", out("pictures"), out(pushed), out(pulled), out(cylinder)],
            pictures(["piston_waves.png", "piston_profiles.png", "piston_cycle.png"]),
        )
        step(
            "pictures of the vessel",
            plot + ["tools.plot.vessel_emptying", out("pictures"), out(emptying)],
            pictures(["vessel_emptying_fields.png", "vessel_emptying_law.png"]),
        )
        step(
            "picture of the wedge on ranks",
            plot + ["tools.plot.wedge_ranks", out("pictures"), out("ranks_wedge/1"), out("ranks_wedge/3")],
            pictures(["wedge_ranks.png"]),
        )
        step(
            "pictures of the real gas",
            plot + ["tools.plot.real_gas", out("pictures"), out("real_gas_nozzle_plane_co2"), out(tube_co2),
                    out(nozzle_co2)],
            pictures(["real_gas_nozzle_fields.png", "real_gas_profiles.png"]),
        )
        step(
            "picture of the pressure solves",
            plot + ["tools.plot.pressure_solves", out("pictures"), out("nozzle_plane_hybrid"),
                    out("plane_start_19.999"), out("plane_start_20.1")],
            pictures(["pressure_solves.png"]),
        )
        step(
            "pictures of the hydrogen cylinder",
            plot + ["tools.plot.hydrogen_bubble", out("pictures"), out("hydrogen_bubble_shock")],
            pictures(["hydrogen_bubble_shock.png", "hydrogen_bubble_schlieren.png"]),
        )
        step(
            "pictures of the low-Mach contact",
            plot + ["tools.plot.hydrogen_air_contact", out("pictures"), out("h2_contact"), out("h2_contact_300")],
            pictures(["hydrogen_air_contact.png"]),
        )
        step(
            "pictures of the diffuser",
            plot + ["tools.plot.sajben_diffuser", out("pictures"), out("sajben_weak"), out("sajben_strong")],
            pictures(["sajben_diffuser_mach.png", "sajben_diffuser_turbulence.png"]),
        )
        step(
            "pictures of the jet start",
            plot + ["tools.plot.jet_start", out("pictures"), out("underexpanded_jet_start")],
            pictures(["jet_start_mach.png", "jet_start_temperature.png"]),
        )
        step(
            "pictures of the round jet",
            plot + ["tools.plot.round_jet", out("pictures"), out("underexpanded_round_jet")],
            pictures(["round_jet_fields.png", "round_jet_disk.png"]),
        )
        step(
            "pictures of the exhaust valve",
            plot + ["tools.plot.poppet_valve", out("pictures"), out("poppet_valve_bench"), "--blowdown",
                    out("poppet_valve_blowdown")],
            pictures(["poppet_valve_bench.png", "poppet_valve_curve.png", "poppet_valve_blowdown.png",
                      "poppet_valve_mass_flow.png"]),
        )
        step(
            "pictures of the orifice",
            plot + ["tools.plot.orifice", out("pictures"), out("sharp_edged_orifice"), "--slot", out("sharp_edged_slot")],
            pictures(["orifice_fields.png", "orifice_coefficient.png"]),
        )
        step(
            "picture of the airfoil",
            plot + ["tools.plot.diamond_airfoil", out("pictures"), out("diamond_airfoil_mach2")],
            pictures(["diamond_airfoil_fields.png"]),
        )
        step(
            "picture of the pulse",
            plot + ["tools.plot.pressure_pulse", out("pictures"), out("pressure_pulse_far_field"),
                    out("pressure_pulse_fixed_outlets")],
            pictures(["pressure_pulse_far_field.png"]),
        )
        step(
            "picture of the water hammer",
            plot + ["tools.plot.water_hammer", out("pictures"), out("water_hammer")],
            pictures(["water_hammer.png"]),
        )
        step(
            "picture of the filled vessel",
            plot + ["tools.plot.plenum", out("pictures"), out("nozzle_fills_vessel")],
            pictures(["nozzle_fills_vessel.png"]),
        )
        step(
            "pictures of the afterburner",
            plot + ["tools.plot.afterburner", out("pictures"), out("afterburner"), out("afterburner_unlit")],
            pictures(["afterburner_lit.png", "afterburner_pipe.png", "afterburner_axis.png"]),
        )
    finish()


def finish():
    failed = [name for name, passed, _ in results if not passed]
    print()
    for name, passed, log in results:
        if not passed:
            # the end of the log, for machines whose files are hard to reach (Colab)
            lines = log.read_text(errors="replace").strip().splitlines()
            print(f"--- last lines of {shown(log)}")
            print("\n".join(line[:200] for line in lines[-15:]))
            print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send these lines; the whole logs are the files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


# the unit tests of the run limitations, of the diagnostic codes, of the
# first-law table of the total energy, of the positivity limits and the acoustic ramp, and of the
# start from another run (at least this many)
LIB_TESTS = 16
# the kernel tests of k-ω SST, with the tangent of the cross diffusion (stage AS9b)
SST_KERNEL_TESTS = 14
# the tests of the species mixtures of the low-Mach forms (stage AS8c)
LOW_MACH_SPECIES_TESTS = 4
FOEHN = ""
SM = ""

if __name__ == "__main__":
    main()
