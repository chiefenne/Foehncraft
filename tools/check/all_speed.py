"""One command that checks the all-speed compressible solver (step 33,
stages AS1, AS1b and AS2) on this machine.

    python3 tools/check/all_speed.py

It builds foehn, runs the tests of the feature, the five cases of the
gallery entries and their pictures, and prints one line per step: PASS or
FAIL and the numbers that matter. The whole output of a step is kept in
target/all-speed-check/NN-step.log, the results of the cases and the
pictures below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the two picture steps also need
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas), for example `--only cavity,film` after a failure.

The numbers are judged against the exact solutions of the cases (the same
bands as crates/foehncraft-flow/tests/compressible.rs), never against
stored results.
"""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "all-speed-check"
CASES = "examples/cases/flow"

# the gas of all cases: the molar mass of dry air, c_p = 1005 J/(kg K)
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
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError) as problem:
        # output that is not what the step expects is a failure, with the reason
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def case(name, judge):
    """A step that runs a case file and judges its `flow.json`."""
    out = WORK / name

    def judged(status, stdout, stderr):
        if status != 0:
            return False, last_line(stderr)
        result = json.loads((out / "flow.json").read_text())
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        if problems:
            return False, f"{len(problems)} warnings or failures, the first: {problems[0]}"
        return judge(result, result["solves"])

    return [FOEHN, "flow", f"{CASES}/{name}.toml", "--out", str(out)], judged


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
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:  # a run of chosen steps keeps the results of the others
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(
        f"All-speed compressible solver check (step 33, AS1 to AS2). Logs and results: {shown(WORK)}/. "
        "About two minutes after the build.\n"
    )
    flow_tests = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow"]

    def out(name):
        return str(WORK / name)

    plot = [sys.executable, "-m"]
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("all-speed tests", flow_tests + ["--test", "flow", "compressible::"], tests(9))
        step("limitation and diagnostic tests", flow_tests + ["--lib", "--", "limitations", "diag"], tests(LIB_TESTS))
        step("sound pulse in a tube", *case("sound_pulse_tube", sound_pulse))
        step("tube filled through its inlet", *case("compressible_tube_filling", tube_filling))
        step("lid cavity at Mach 0.003", *case("cavity_re100_compressible", cavity))
        step("gas film, pressure ratio 2", *case("gas_film_gap", gas_film))
        step("tone burst in a closed box", *case("sound_burst_box", tone_burst))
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
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


# the unit tests of the run limitations and of the diagnostic codes (at least this many)
LIB_TESTS = 7
FOEHN = ""

if __name__ == "__main__":
    main()
