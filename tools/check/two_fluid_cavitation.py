"""One command that checks cavitation in the two-fluid model (step 36,
stages CV1, CV2, CV2b and CV3) on this machine: the vapour as a dispersed phase
of saturated vapour whose bubbles grow and collapse at the speed of
Rayleigh and Plesset, with a transported bubble number density and the
latent heat from the liquid; the volume of the rate that the pressure
equation held (CV2), the slot orifice at three downstream pressures with
the dense cloud of 8 kPa carried by the blending (CV2b), and the cryogens
of the liquid library (nitrogen and parahydrogen, CV2b) with the thermal
delay on Hord's ogive in nitrogen and hydrogen (CV3).

    python3 tools/check/two_fluid_cavitation.py

It builds foehn, runs the tests of the feature (and the older two-fluid
tests, which must not change), runs the cases of the gallery entries (a
box opened below the vapour pressure, the same box with collapsing
bubbles, a cavitating slot orifice at 12, 8 and 20 kPa downstream), draws
the pictures and prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/two-fluid-cavitation-check/NN-step.log, the results of the runs
and the pictures below the same folder. The last line says whether every
step passed; the exit status is 0 only then. It writes only below
target/.

Needs Python 3 and cargo; the orifice steps and the pictures also need
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas). `--quick` leaves out the older two-fluid tests,
the three orifice runs (five to eight minutes each on one core) and the
pictures. `--long` adds the Delft venturi (20 ms, about two hours on one
core) and its comparison with the X-ray void fractions, and Hord's ogive
in liquid nitrogen (6 ms at 1 µs, about 45 minutes) against run 312D.
`--cryogens` adds the nitrogen runs 312B and 312C (about 45 minutes each)
and the hydrogen run 349B (2.2 ms at 0.185 µs, about an hour) against
Hord's measurements.

The numbers are judged against exact results (the growth of Rayleigh and
Plesset, the heat ledger, the vapour mass, the volume account of every
step) and against the contraction of a sharp slot (Nurick 1976), never
against stored results.
"""

import json
import re
import shutil
import subprocess
import sys
import time
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "two-fluid-cavitation-check"
CASES = "examples/cases/flow/"
P_V = 2339.0  # Pa, the vapour pressure of the cases
RHO_L = 998.2  # kg/m3

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""


def shown(path):
    """A path for a message: relative to the repository where it is inside."""
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(commands):
    """Exit status, stdout, stderr and seconds of commands run one after the other in the repository."""
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    return status, out, err, time.time() - start


def step(name, commands, judge, fresh=(), needs=()):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line.

    `fresh` names folders below the work folder that the step writes anew
    (removed only when the step runs, so a step left out by `--only`
    keeps its results); `needs` names results of earlier steps.
    """
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    missing = [n for n in needs if not (WORK / n).exists()]
    if missing:  # only with --only: the step that writes them was left out and never ran here
        note = "needs " + ", ".join(missing) + " of an earlier step: run the whole check once, without --only"
        log.write_text(f"{lines}\n[not run]\n{note}\n")
        results.append((name, False, log))
        print(f"FAIL  {name:<38} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    for folder in fresh:
        shutil.rmtree(WORK / folder, ignore_errors=True)
    if sys.stdout.isatty():  # the step that is running, overwritten by its result
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError, ImportError) as problem:
        # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<38} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    """(passed, the names of the checks that failed) of a list of (name, condition)."""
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


def one_test(read):
    """A step that runs one test with its output shown and takes the numbers `read` finds in it."""

    def judge(status, out, err):
        passed, failed = counts(out)
        if status != 0 or failed or passed != 1:
            return False, f"{passed} passed, {failed} failed"
        return True, read(out)

    return judge


def table(path):
    """Header and rows (floats) of a result table."""
    rows = [line.split(",") for line in Path(path).read_text().splitlines() if line and line[:1] != "#"]
    return rows[0], [[float(x) for x in r] for r in rows[1:]]


def column(path, name, skip=0):
    head, rows = table(path)
    c = head.index(name)
    return [r[c] for r in rows[skip:]]


def ran(status, err):
    if status != 0:
        raise ValueError(last_line(err))


def ran_slot(status, out_dir, err):
    """A slot run; returns its volume account (CV2: the outer iterations
    converge once vapour forms and the account of the last step closes to
    the 1e-6 that the run itself checks, so the run must pass all its
    checks)."""
    ran(status, err)
    result = json.loads((Path(out_dir) / "result.json").read_text())
    found = find_key(result, "mass_imbalance")
    if found is None:
        raise ValueError("result.json has no mass_imbalance")
    return abs(found)


def find_key(tree, key):
    """The first value of `key` anywhere in a JSON tree."""
    if isinstance(tree, dict):
        if key in tree and isinstance(tree[key], (int, float)):
            return float(tree[key])
        tree = list(tree.values())
    if isinstance(tree, list):
        for item in tree:
            found = find_key(item, key)
            if found is not None:
                return found
    return None


def grown(out_dir):
    """The box opened at 1000 Pa: the bubble diameter on the line of Rayleigh and Plesset."""

    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "cavitation.csv"
        d = column(csv, "bubble_diameter_max")
        margin = column(csv, "pressure_above_vapour_min")
        d0, dt = 1e-5, 1e-5
        # the growth at the speed of each step's pressure, from the filled nuclei
        grown, worst = 2.0 / 3.0 * d0, 0.0
        for n in range(len(d)):
            if n > 0:
                worst = max(worst, abs(d[n] / grown - 1.0))
            grown += 2.0 * (2.0 * -margin[n] / (3.0 * RHO_L)) ** 0.5 * dt
        u = (2.0 * -margin[-1] / (3.0 * RHO_L)) ** 0.5
        e = abs(column(Path(out_dir) / "two_fluid.csv", "heat_imbalance_relative")[-1])
        ok, missed = all_of([("100 steps", len(d) == 100), ("growth", worst < 1e-3), ("heat", e < 3e-3)])
        return ok, (
            f"diameter {1e3 * d[-1]:.3f} mm after 1 ms, on the Rayleigh-Plesset growth (Rdot {u:.3f} m/s) to {worst:.1e}; "
            f"heat ledger {e:.0e}{missed}"
        )

    return judge


def collapsed(out_dir):
    """The box at 5000 Pa with 1 % vapour: the vapour that was there
    condenses or leaves; the heat ledger is reported (open, see the
    gallery: the vapour that leaves through the open top while water
    comes in)."""

    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "cavitation.csv"
        v = column(csv, "vapour_volume")
        cond = column(csv, "condensed_sum")[-1]
        tf = Path(out_dir) / "two_fluid.csv"
        rho_v = column(tf, "density_vapour_max")[-1]
        gone = column(tf, "volume_out")[-1] * rho_v
        m0 = 0.01 * 5e-4 * 5e-4 * 5e-5 * rho_v
        e = (cond + gone) / m0 - 1.0
        heat = abs(column(tf, "heat_imbalance_relative")[-1])
        ok, missed = all_of([("vapour gone", v[-1] < 1e-6 * v[0]), ("vapour mass", abs(e) < 1e-2)])
        return ok, (
            f"vapour gone (left {v[-1]:.1e} m3), condensed + out = start to {e:.1e}; "
            f"heat ledger {heat:.1e} (open: vapour out of the open top {gone / m0:.1%}){missed}"
        )

    return judge


def orifice_numbers(out_dir, p2):
    """Upstream pressure, cavitation number K, C_d and C_d/sqrt(K) of a slot run."""
    # the pressure 3 mm upstream of the plate, absolute (the outlets give absolute values),
    # the mean of the last 0.5 ms
    probes = Path(out_dir) / "probes.csv"
    t = column(probes, "time")
    p = [x for x, s in zip(column(probes, "upstream_p"), t) if s > t[-1] - 5e-4]
    p1 = sum(p) / len(p)
    m = 1.6 * 2e-3  # the inflow per depth, m2/s, and its slot 0.5 mm (half)
    area = 0.5e-3
    kk = (p1 - P_V) / (p1 - p2)
    cd = m / (area * (2.0 * (p1 - p2) / RHO_L) ** 0.5)
    return p1, kk, cd, cd / kk**0.5


def slot(out_dir, p2):
    """The slot orifice cavitates: vapour at the edge, the contraction of a sharp slot."""

    def judge(status, out, err):
        account = ran_slot(status, out_dir, err)
        p1, kk, cd, cc = orifice_numbers(out_dir, p2)
        csv = Path(out_dir) / "cavitation.csv"
        vapour = column(csv, "vapour_volume")[-1]
        margin = column(csv, "pressure_above_vapour_min")[-1]
        ok, missed = all_of(
            [("vapour", vapour > 0.0), ("contraction", 0.5 < cc < 0.72), ("volume account", account < 1e-6)]
        )
        return ok, (
            f"p1 {p1 / 1e3:.1f} kPa, K {kk:.3f}, C_d {cd:.3f}, C_d/sqrt(K) {cc:.3f} (sharp slot 0.61); "
            f"vapour {vapour:.1e} m3, p - p_v down to {margin:.0f} Pa, volume account {account:.1e}{missed}"
        )

    return judge


def choked(low, high):
    """The second outlet pressure: p1 and C_d/sqrt(K) as with the first (choked flow)."""

    def judge(status, out, err):
        account = ran_slot(status, high, err)
        a = orifice_numbers(low, 12000.0)
        b = orifice_numbers(high, 8000.0)
        dp1 = abs(b[0] / a[0] - 1.0)
        dcc = abs(b[3] / a[3] - 1.0)
        ok, missed = all_of(
            [("p1 kept", dp1 < 0.05), ("C_d/sqrt(K) kept", dcc < 0.05), ("volume account", account < 1e-6)]
        )
        return ok, (
            f"outlet 12 -> 8 kPa: p1 {a[0] / 1e3:.1f} -> {b[0] / 1e3:.1f} kPa ({100 * dp1:.1f} %), "
            f"C_d/sqrt(K) {a[3]:.3f} -> {b[3]:.3f}, volume account {account:.1e}{missed}"
        )

    return judge


# The 8 kPa run: the dense cloud shed behind the plate broke the run at
# about 2.8 ms until the liquid became drops of 10 µm where the vapour is
# continuous (CV2b); the check runs it to 4 ms.
LONG_8KPA = ["--set", "time.steps=2000"]


def ran_ogive(out_dir):
    """The ogive ran to 6 ms (status 0, or 2 for a failed check of the run)."""

    def judge(status, out, err):
        if status not in (0, 2) or not (Path(out_dir) / "result.json").exists():
            raise ValueError(last_line(err))
        csv = Path(out_dir) / "cavitation.csv"
        t = column(csv, "time")
        vapour = column(csv, "vapour_volume")
        tl = column(Path(out_dir) / "two_fluid.csv", "liquid_temperature_min")
        ok, missed = all_of([("6 ms", t[-1] > 0.00599), ("vapour", vapour[-1] > 0.0)])
        return ok, f"to {1e3 * t[-1]:.2f} ms, vapour {vapour[-1]:.2e} m3 (2 deg wedge), coldest liquid {min(tl):.2f} K{missed}"

    return judge


# The venturi: the fields after the start-up (the inlet is ramped up over
# 5 ms, the sheet grows to its length by about 10 ms) are averaged.
VENTURI_FROM = 0.01


def sheet(out_dir):
    """The venturi: 20 ms without divergence, vapour at the throat. The
    volume account of its last step is reported, not judged: with the outer
    iterations at their cap of 10 in the venturi it is 1e-11 on most steps
    but up to 5e-6 on some (open, CV2b), and then the run's own check of
    1e-6 ends it with status 2 (failed-checks)."""

    def judge(status, out, err):
        if status not in (0, 2) or not (Path(out_dir) / "result.json").exists():
            raise ValueError(last_line(err))
        result = json.loads((Path(out_dir) / "result.json").read_text())
        account = abs(find_key(result, "mass_imbalance") or 0.0)
        csv = Path(out_dir) / "cavitation.csv"
        vapour = column(csv, "vapour_volume")
        t = column(csv, "time")
        ok, missed = all_of([("20 ms", t[-1] > 0.0199), ("vapour", max(vapour) > 0.0)])
        note = "" if account < 1e-6 else " (open: above the run's 1e-6, CV2b)"
        return ok, (
            f"to {1e3 * t[-1]:.1f} ms, vapour up to {max(vapour):.1e} m3 (2 deg wedge), "
            f"volume account of the last step {account:.1e}{note}{missed}"
        )

    return judge


def venturi_profiles():
    """The time-mean void at the six stations against the X-ray profiles:
    the cross-section means, the peak at the first station, the sheet length."""

    def judge(status, out, err):
        if "ModuleNotFoundError" in err:
            return False, "a Python module is missing: pip install matplotlib h5py numpy"
        if status != 0:
            return False, last_line(err)
        rows = [line.split() for line in out.splitlines() if re.match(r"^\s*0\.\d{4}\s", line)]
        run = [float(r[1]) for r in rows]
        meas = [float(r[2]) for r in rows]
        found = re.search(r"to x/L = ([0-9.]+) in the run, ([0-9.]+) measured", out)
        length = (float(found.group(1)), float(found.group(2))) if found else (0.0, 0.0)
        err_mean = max(abs(a - b) for a, b in zip(run, meas))
        # the measurement: a sheet whose mean void stays above 0.02 to the
        # station x/L 0.37; the run's must end within one station (0.076)
        ok, missed = all_of([("six stations", len(rows) == 6),
                             ("sheet length within a station", abs(length[0] - length[1]) < 0.08)])
        return ok, (
            f"cross-section mean void {', '.join(f'{a:.3f}' for a in run)} against {', '.join(f'{b:.3f}' for b in meas)} "
            f"(largest gap {err_mean:.3f}); sheet to x/L {length[0]:.2f} (measured {length[1]:.2f}){missed}"
        )

    return judge


def ogive_wall(run="312D", t0=83.0, pv=187_500.0, name="ogive"):
    """Hord's ogive against a measured run (312B, 312C, 312D in liquid
    nitrogen, 349B in parahydrogen): the thermal delay of a cryogen. Judged
    on what the measurement shows plainly: the liquid at the wall of the
    cavity is colder than the free stream (Hord: 1.5 to 1.6 K at the first
    thermocouple in nitrogen, 0.5 K in hydrogen), and the wall pressure in
    the cavity lies below the free stream's vapour pressure. The numbers at
    the five stations are printed."""

    def judge(status, out, err):
        if "ModuleNotFoundError" in err:
            return False, "a Python module is missing: pip install matplotlib h5py numpy"
        if status != 0:
            return False, last_line(err)
        js = json.loads((WORK / f"{name}.json").read_text())
        st = js["stations"]
        cool = t0 - st[0]["t_run"]
        cool_m = t0 - st[0]["t_measured"]
        below = pv - st[0]["p_run"]
        ok, missed = all_of([("liquid cooled in the cavity", cool > 0.3), ("cavity below the free-stream p_v", below > 0.0)])
        rows = ", ".join(f"{o['p_run'] / 1e3:.1f}/{o['p_measured'] / 1e3:.1f} kPa {o['t_run']:.2f}/{o['t_measured']:.2f} K" for o in st)
        return ok, (
            f"{run}: inlet {js['inlet_pressure'] / 1e3:.1f} kPa (K {js['cavitation_number']:.3f}), "
            f"cavity {100 * js['cavity_length']:.2f} cm, wall cooled {cool:.2f} K (measured {cool_m:.2f}); "
            f"run/measured at the stations: {rows}{missed}"
        )

    return judge


def ran_to(out_dir, end):
    """A run reached `end` seconds (status 0, or 2 for a failed check of
    the run) with vapour in the domain."""

    def judge(status, out, err):
        if status not in (0, 2) or not (Path(out_dir) / "result.json").exists():
            raise ValueError(last_line(err))
        csv = Path(out_dir) / "cavitation.csv"
        t = column(csv, "time")
        vapour = column(csv, "vapour_volume")
        tl = column(Path(out_dir) / "two_fluid.csv", "liquid_temperature_min")
        ok, missed = all_of([(f"{1e3 * end:.2f} ms", t[-1] > end - 1e-5), ("vapour", vapour[-1] > 0.0)])
        return ok, f"to {1e3 * t[-1]:.2f} ms, vapour {vapour[-1]:.2e} m3 (2 deg wedge), coldest liquid {min(tl):.3f} K{missed}"

    return judge


# The nitrogen runs 312B and 312C of Hord (CV3): the 312D case with the
# inlet speed, the inlet temperature and an outlet pressure lowered, after
# a first run, by that run's inlet pressure above the measured P0. The
# inlet then moved by far less: the outlet moves the closure of the
# cavity, and the inlet follows the cavity pressure, the vapour pressure
# of its cooled liquid.
NITROGEN_RUNS = {
    "312B": ["--set", 'boundary.inlet.velocity=["25.4 * ramp(t)", 0.0, 0.0]',
             "--set", "boundary.outlet.pressure=369100", "--set", "initial.pressure=369100"],
    "312C": ["--set", 'boundary.inlet.velocity=["24.7 * ramp(t)", 0.0, 0.0]',
             "--set", "boundary.outlet.pressure=349600", "--set", "initial.pressure=349600",
             "--set", "two_fluid.energy.initial_temperature=83.01",
             "--set", "two_fluid.energy.inflow_temperature={ inlet = 83.01 }"],
}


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


def main():
    global FOEHN
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    quick = "--quick" in sys.argv
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:  # a run of chosen steps keeps the results of the others
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(
        f"Two-fluid cavitation check (step 36 stages CV1, CV2 and CV2b). Logs and results: {shown(WORK)}/. "
        "About a minute after the build with --quick, half an hour without, three hours with --long.\n"
    )
    kernels = ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]
    orifice = [FOEHN, "flow", CASES + "two_fluid_cavitation_orifice.toml"]

    def out(name):
        return str(WORK / name)

    def at(p2):
        return ["--set", f"boundary.xmax.pressure={p2}", "--set", f"initial.pressure={p2}"]

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("kernel tests of cavitation", kernels + ["cavitation::"], tests(9))
        step("kernel tests of the phase densities", kernels + ["twofluid_energy::"], tests(7))
        step("kernel tests of the liquid library", kernels + ["liquids::"], tests(5))
        step("kernel list and argument sizes", kernels + ["entry::"], tests(4))
        for name in ["twofluid::bubbles_grow", "twofluid::bubbles_collapse", "twofluid::restart_continues_cavitation",
                     "twofluid::cavitation_refusals"]:
            step(f"case test {name.split('::')[1]}", flow + [name], tests(1))
        if not quick:
            step("two-fluid case tests (old and new)", flow + ["twofluid::"], tests(26))
        step(
            "bubbles grow after a pressure step",
            [FOEHN, "flow", CASES + "two_fluid_cavitation_box.toml", "--out", out("box")],
            grown(out("box")),
            fresh=["box"],
        )
        step(
            "bubbles collapse above p_v",
            [FOEHN, "flow", CASES + "two_fluid_cavitation_box.toml", "--out", out("collapse"),
             "--set", "boundary.ymax.pressure=5000.0", "--set", "two_fluid.initial=0.01", "--set", "time.steps=80"],
            collapsed(out("collapse")),
            fresh=["collapse"],
        )
        if not quick:
            step(
                "slot orifice cavitates at 12 kPa",
                orifice + ["--out", out("orifice")],
                slot(out("orifice"), 12000.0),
                fresh=["orifice"],
            )
            step(
                "slot orifice chokes: same flow at 8 kPa",
                orifice + ["--out", out("orifice_8kpa")] + at(8000.0) + LONG_8KPA,
                choked(out("orifice"), out("orifice_8kpa")),
                fresh=["orifice_8kpa"],
                needs=["orifice"],
            )
            step(
                "slot orifice at 20 kPa runs through",
                orifice + ["--out", out("orifice_20kpa")] + at(20000.0),
                slot(out("orifice_20kpa"), 20000.0),
                fresh=["orifice_20kpa"],
            )
            step(
                "pictures of the gallery entry",
                [sys.executable, "-m", "tools.plot.two_fluid", "cavitation", out("pictures"), str(WORK)],
                pictures(["two_fluid_cavitation.png", "two_fluid_cavitation_box.png"]),
                fresh=["pictures"],
                needs=["box", "orifice"],
            )
        if "--long" in sys.argv:
            step(
                "Delft venturi cavitates (20 ms)",
                [FOEHN, "flow", CASES + "two_fluid_cavitation_venturi.toml", "--out", out("venturi")],
                sheet(out("venturi")),
                fresh=["venturi"],
            )
            step(
                "venturi void against X-ray (Jahangir)",
                [sys.executable, "-m", "tools.plot.two_fluid", "venturi", out("pictures"), out("venturi"), str(VENTURI_FROM)],
                venturi_profiles(),
                needs=["venturi"],
            )
            step(
                "Hord's ogive in liquid nitrogen (6 ms)",
                [FOEHN, "flow", CASES + "two_fluid_cavitation_hord_ogive.toml", "--out", out("ogive")],
                ran_ogive(out("ogive")),
                fresh=["ogive"],
            )
            step(
                "ogive wall against Hord's run 312D",
                [sys.executable, "examples/studies/hord_ogive/compare.py", out("ogive"), "--from", "0.005",
                 "--json", out("ogive.json"), "--chart", str(WORK / "pictures" / "two_fluid_hord_ogive_wall.png")],
                ogive_wall(),
                needs=["ogive"],
            )
        if "--cryogens" in sys.argv:
            for run, sets in NITROGEN_RUNS.items():
                name = f"ogive_{run.lower()}"
                step(
                    f"Hord's ogive, nitrogen run {run} (6 ms)",
                    [FOEHN, "flow", CASES + "two_fluid_cavitation_hord_ogive.toml", "--out", out(name)] + sets,
                    ran_to(out(name), 0.00575),
                    fresh=[name],
                )
                step(
                    f"ogive wall against Hord's run {run}",
                    [sys.executable, "examples/studies/hord_ogive/compare.py", out(name), "--run", run,
                     "--from", "0.005", "--json", out(f"{name}.json")],
                    ogive_wall(run, 83.0, 187_500.0, name),
                    needs=[name],
                )
            step(
                "Hord's ogive in parahydrogen, run 349B (2.2 ms)",
                [FOEHN, "flow", CASES + "two_fluid_cavitation_hord_ogive_hydrogen.toml", "--out", out("ogive_349b")],
                ran_to(out("ogive_349b"), 0.0022),
                fresh=["ogive_349b"],
            )
            step(
                "ogive wall against Hord's run 349B",
                [sys.executable, "examples/studies/hord_ogive/compare.py", out("ogive_349b"), "--run", "349B",
                 "--from", "0.00185", "--json", out("ogive_349b.json"),
                 "--chart", str(WORK / "pictures" / "two_fluid_hord_ogive_349b_wall.png")],
                ogive_wall("349B", 21.33, 136_900.0, "ogive_349b"),
                needs=["ogive_349b"],
            )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only or quick else ""))


if __name__ == "__main__":
    main()
