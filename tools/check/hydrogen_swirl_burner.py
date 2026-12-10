"""One command that checks swirl in axisymmetric wedges (D469) and the TU
Delft partially premixed swirl burner on pure hydrogen (reacting flows,
stage H5) against its PIV and NO measurements.

    python3 tools/check/hydrogen_swirl_burner.py     # about 1.5 hours after the build

It builds foehn, runs the test of the revolved file mesh (`[mesh] wedge`),
the wedge without swirl (pipe_wedge, unchanged by the swirl terms) and
the three swirl verification cases of the analytic solutions (rotating
pipe flow, Taylor-Couette flow between two cylinders, the swirling
outflow of a potential vortex with a radial sink), builds the premixed
flamelet table of the burner (konnov-nh3, phi 0.4 to 1, Karlovitz 1 and
3, NO), runs the burner as a 5 degree wedge and draws the pictures of the
gallery entry. It prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/hydrogen-swirl-burner-check/NN-step.log, the runs below the same
folder. The last line says whether every step passed; the exit status is
0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install matplotlib h5py numpy`.
`--profile ci` takes the build profile of the CI in place of the release
build. `--only WORDS` runs the build and then only the steps whose name
contains one of the words (separated by commas; the burner needs the
table).

Judged, never against stored results: each verification case meets the
observed order of its case file (the solver judges it and exits 0); the
burner run has no unexpected warning and burns the hydrogen that enters:
the net heat of the first-law ledger (the reaction heat release plus the
heat of the held cells) within 5 % of the lower heating value of the
inflowing hydrogen, the hydrogen atoms through the exit line within 2 %
of the inflow, and the mixing-cup temperature of the exit line within
1 % of the burnt temperature of the phi 0.62 flamelet (the chamber walls
of the case are adiabatic). Shown, not judged (owner's choice of
2026-12-10): the share of the held cells (about 20 %: the burnt ends of
the stretched flamelets hold more water than complete combustion, the
held cells give that heat back), the lowest axial velocity on the axis
over the first 80 mm after the dump, and the RMS of the axial velocity
against the mean PIV across the chamber at 5, 10, 20 and 40 mm after the
dump over r <= 40 mm, as a share of the bulk velocity of the mixing tube
(12.26 m/s, Table 1 of Link et al. 2025). Steady k-omega SST mixes the
axial air jet out in the swirling tube and opens an inner recirculation
zone the PIV does not show (the authors used LES); the curvature
correction that might hold the jet is refused in a wedge with swirl.
The bands of the PIV (an RMS of 30 % of the bulk velocity, no
recirculation) were set before the first run and missed (63 %); the
judged heat, hydrogen and temperature definitions were set after it.
The NO of the outlet (ppm, dry, at 15 % O2) against the 6.28 ppm of the
analyser is shown, not judged: the table is adiabatic and the chamber
walls of the measurement lose heat, so the run's NO is an upper bound.
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "hydrogen-swirl-burner-check"
CASES = "examples/cases"
TABLE = "table_hydrogen_swirl_burner_konnov"
BURNER = "swirl_burner_hydrogen_tud"
VERIFICATION = ("pipe_wedge", "rotating_pipe_wedge", "taylor_couette_wedge", "swirling_outflow_wedge")

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

# the lower heating value of hydrogen at 298 K (J/kg)
LHV_H2 = 119.96e6
# the hydrogen of the burner (92.81 mg/s through the four holes) and the
# share of it in the 5 degree wedge
H2_FLOW = 9.281e-5
WEDGE = 5.0 / 360.0
# the net heat of the ledger (reaction plus held cells) against the
# heating value of the inflow
HEAT = 0.05
# the hydrogen atoms through the exit line against the inflow
HYDROGEN = 0.02
# the mixing-cup temperature of the exit line against the burnt
# temperature of the phi 0.62 flamelet
TEMPERATURE = 0.01
# the bulk velocity of the mixing tube (Table 1 of Link et al. 2025): the
# RMS of the axial velocity against the mean PIV is shown as a share of it
U_BULK = 12.26
# the NO of the analyser (ppm, dry, 15 % O2; P12, pure hydrogen)
NO_MEASURED = 6.28
# expected warnings: the small negative numerical dissipation of kinetic
# energy (BAL003) and the changed constants of the turbulence model
# beside the reacting flow (TURB007)
EXPECTED = ("BAL003", "TURB007")


def shown(path):
    """A path for a message: relative to the repository where it is inside."""
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(command, cwd=REPO):
    """Exit status, stdout, stderr and seconds of a command."""
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge, cwd=REPO):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command, cwd) if command else (0, "", "", 0.0)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command or ["(no command)"]) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except ImportError as problem:
        passed, note = False, f"a Python module is missing ({problem.name}): pip install matplotlib h5py numpy"
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def built(status, out, err):
    if status == 0:
        return True, "foehn built"
    errors = [line.strip() for line in (err + out).splitlines() if "error" in line.lower()]
    return False, "the build failed" + (f": {errors[0][:120]}" if errors else "")


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def verification(name):
    """A verification case: the solver judges the observed order of the
    velocity against the case file's band and exits 0 when it is met."""

    def judge(status, out, err):
        result = json.loads((WORK / name / "result.json").read_text())
        orders = result["orders"]
        iterations = [s["iterations"] for s in result["solves"]]
        cells = [s["cells"] for s in result["solves"]]
        note = (
            f"orders {', '.join(f'{o:.2f}' for o in orders)} on {'/'.join(map(str, cells))} cells "
            f"({'/'.join(map(str, iterations))} iterations)"
        )
        if status != 0:
            note += f"; OUT: exit status {status}"
        return status == 0, note

    return judge


def table(status, out, err):
    t = json.loads((WORK / TABLE / "table.json").read_text())
    flamelets = t["flamelets"]
    stretched = [f for f in flamelets if f.get("karlovitz")]
    main = [f for f in flamelets if abs(f["equivalence_ratio"] - 0.62) < 1e-6 and not f.get("karlovitz")]
    note = f"{len(flamelets)} flamelets ({len(stretched)} stretched)"
    if main:
        note += f", phi 0.62: S_L {main[0]['speed']:.3f} m/s, T max {main[0]['max_temperature']:.0f} K"
    checks = [("exit status", status == 0), ("phi 0.62 flamelet", bool(main)), ("10 stretched flamelets", len(stretched) == 10)]
    missed = [n for n, ok in checks if not ok]
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def ledger(folder):
    """The reaction heat release (W) and the held-cell heat (W) of the last
    first-law block of the log."""
    log = (folder / "flow.log").read_text(errors="replace")
    number = r"\s+(-?[0-9.]+E[+-]?[0-9]+) W"
    release = [float(x) for x in re.findall("reaction heat release" + number, log)]
    held = [float(x) for x in re.findall("held cells" + number, log)]
    return (release[-1] if release else float("nan")), (held[-1] if held else 0.0)


def problems_of(result):
    found = [str(p)[:160] for p in result["failures"] + result["warnings"]]
    return [p for p in found if not any(c in p for c in EXPECTED)]


def burnt_temperature():
    """The highest temperature of the phi 0.62 flamelet of the table (K)."""
    t = json.loads((WORK / TABLE / "table.json").read_text())
    main = [f for f in t["flamelets"] if abs(f["equivalence_ratio"] - 0.62) < 1e-6 and not f.get("karlovitz")]
    return main[0]["max_temperature"] if main else float("nan")


def burner(status, out, err):
    from tools.plot.swirl_burner_hydrogen import (
        axis_minimum,
        outlet_mixing_cup,
        piv_errors,
    )

    folder = WORK / BURNER
    result = json.loads((folder / "flow.json").read_text())
    problems = problems_of(result)
    heat, held = ledger(folder)
    net = heat + held
    lhv = H2_FLOW * WEDGE * LHV_H2
    t_exit, _, h_exit = outlet_mixing_cup(str(folder))
    h_in = H2_FLOW * WEDGE
    t_burnt = burnt_temperature()
    rms, per = piv_errors(str(folder))
    u_min = axis_minimum(str(folder))
    checks = [
        ("exit status", status == 0),
        ("failures or warnings", not problems),
        (f"net heat within {HEAT:.0%} of the LHV inflow", abs(net / lhv - 1.0) <= HEAT),
        (f"hydrogen through the exit within {HYDROGEN:.0%}", abs(h_exit / h_in - 1.0) <= HYDROGEN),
        (f"exit temperature within {TEMPERATURE:.0%} of the flamelet", abs(t_exit / t_burnt - 1.0) <= TEMPERATURE),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"net heat {net:.1f} W of {lhv:.1f} W LHV ({net / lhv - 1.0:+.1%}; reaction {heat:.1f}, held {held:.1f}); "
        f"H out {h_exit / h_in - 1.0:+.1%}; exit T {t_exit:.0f} K, flamelet {t_burnt:.0f} K; "
        f"shown: axis u min {u_min:.2f} m/s, RMS u - PIV {rms:.2f} m/s ({rms / U_BULK:.0%} of U_bulk; "
        + ", ".join(f"{x:.0f} mm {e:.2f}" for x, e in per.items())
        + ")"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
    return not missed, note


def nitric_oxide(status, out, err):
    from tools.plot.swirl_burner_hydrogen import outlet_no

    wet, corrected, o2 = outlet_no(str(WORK / BURNER))
    note = (
        f"outlet NO {corrected:.2f} ppm dry at 15 % O2 (measured {NO_MEASURED:.2f}; shown, not judged: "
        f"adiabatic table), {wet:.2f} ppm wet, O2 {o2:.1f} % dry"
    )
    return corrected >= 0.0, note


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, "the plot script failed: " + (err.strip().splitlines() or ["no output"])[-1][:100]
        missing = [n for n in names if not (WORK / "pictures" / n).is_file()]
        if missing:
            return False, "not written: " + ", ".join(missing)
        return True, ", ".join(names) + f" in {shown(WORK / 'pictures')}"

    return judge


def finish():
    failed = [name for name, passed, _ in results if not passed]
    print()
    for name, passed, log in results:
        if not passed:
            lines = log.read_text(errors="replace").strip().splitlines()
            print(f"--- last lines of {shown(log)}")
            print("\n".join(line[:200] for line in lines[-15:]))
            print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send these lines; the whole logs are the files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


def main():
    global FOEHN
    profile = "release"
    known = {"--profile": 1, "--only": 1}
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
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(
        "Swirl in axisymmetric wedges and the TU Delft hydrogen swirl burner (reacting flows, stage H5, D469). "
        f"Logs and results: {shown(WORK)}/. About 1.5 hours after the build (table about 65 minutes, burner about 27).\n"
    )
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "test: revolved file mesh",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-mesh", "--test", "mesh", "--", "case_revolves"],
            tests(1),
        )
        for name in VERIFICATION:
            step(
                name.replace("_", " "),
                [FOEHN, "flow", f"{CASES}/flow/{name}.toml", "--out", str(WORK / name)],
                verification(name),
            )
        table_json = WORK / TABLE / "table.json"
        step(
            "burner flamelet table",
            [FOEHN, "--json", "chemistry", "table", f"{CASES}/chemistry/{TABLE}.toml", "--output", str(table_json)],
            table,
        )
        step(
            "burner run (5 deg wedge)",
            [FOEHN, "flow", f"{CASES}/flow/{BURNER}.toml", "--out", str(WORK / BURNER), "--set", f"chemistry.table={table_json}"],
            burner,
        )
        step("NO at the outlet", None, nitric_oxide)
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.swirl_burner_hydrogen", str(WORK / "pictures"), str(WORK / BURNER)],
            pictures(["swirl_burner_hydrogen_flame.png", "swirl_burner_hydrogen_flow.png", "swirl_burner_hydrogen_piv.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
