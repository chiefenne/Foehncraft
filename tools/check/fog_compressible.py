"""One command that checks the compressible fog and wet steam (fog track C10,
D499: the fog in the all-speed form, the droplet-temperature growth law,
Kantrowitz's non-isothermal rate) on this machine.

    python3 tools/check/fog_compressible.py

It builds foehn, checks the formatting, runs the nucleation kernel tests
(the inverse saturation temperature, the growth of pure steam by
conduction, the droplet-temperature law against Mason's at small
supersaturation, Kantrowitz), the unit tests of the fog step and the fog
tests of the flow crate (a closed box of supersaturated steam in the
all-speed form, the refusal of the parcel handover, and the C2-C9 tests),
runs the ITSM/Barschdorff steam nozzle and the humid-air nozzle, each with
condensation and frozen (`fog.nucleation = "none"`, the pair side by side),
draws the pictures of gallery 450, judges the numbers of the plot against
the measurements and the physics, and checks the verification grades and
the changelog. It prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/fog-compressible-check/NN-step.log, the runs and pictures below the
same folder. The last line says whether every step passed; the exit status
is 0 only then. It writes only below target/.

The pictures need `pip install matplotlib h5py numpy`. `--only WORDS`
runs the build and then only the steps whose name contains one of the
words (separated by commas), for example `--only tests`; `--fast` leaves
out the nozzle runs and the pictures (the steam pair takes about 15
minutes, the humid pair about as long, on two free cores each).

The bands: the steam nozzle's first droplets on the axis between 30 and
60 mm behind the throat (measured 45 mm), a Sauter diameter of 0.05 to
0.2 µm and 10¹⁵ to 10¹⁸ droplets per m³ at 100 mm (measured about 0.07 µm
and 10¹⁷), a pressure rise of the condensation shock of 2 to 20 % of p0
over the frozen run; the humid nozzle condensing behind its throat
(x = 0.15 m) with more than 5 g of liquid per kg. Never stored results.
"""

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "fog-compressible-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASES = "examples/cases/flow"
STEAM = "fog_steam_nozzle_barschdorff"
HUMID = "fog_humid_air_nozzle"

results = []
only = []
skip = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if any(word in name.lower() for word in skip):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<36} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def pair(case):
    """Run a case with condensation and frozen side by side; the shell
    prints both exit codes."""
    wet = WORK / case
    dry = WORK / f"{case}_dry"
    script = (
        f"{FOEHN} flow {CASES}/{case}.toml --out {wet} > {wet}.out 2>&1 & a=$!; "
        f"{FOEHN} flow {CASES}/{case}.toml --out {dry} --set fog.nucleation=none > {dry}.out 2>&1 & b=$!; "
        "wait $a; s=$?; wait $b; t=$?; echo \"exit $s $t\""
    )
    return ["sh", "-c", script]


def capped(run_dir):
    """The capped cell steps of the last step of fog.csv (the column
    `capped_cells`), or None when fog.csv has no such column."""
    rows = [line for line in open(run_dir / "fog.csv") if line.strip() and not line.startswith("#")]
    head = rows[0].strip().split(",")
    if "capped_cells" not in head:
        return None
    return int(float(rows[-1].strip().split(",")[head.index("capped_cells")]))


def mass_failures(text):
    """The failed run checks of a run's output: (all failures, the largest
    net mass flow out of the domain among them)."""
    failures = re.findall(r"^\s+\S.*?: (.+)$", text.split("check(s) failed:")[-1], re.M) if "check(s) failed:" in text else []
    mass = [abs(float(v)) for v in re.findall(r"net mass flow out of the domain (\S+) of the largest", text)]
    return failures, max(mass, default=0.0)


def ran(case):
    """Both runs finish. A run may miss only the continuity check of its
    last step (exit 2), and only below 1e-4 of the largest boundary flow:
    12 outer iterations leave 2e-6 to 1e-5 there while the shock moves
    (CI allows it, tools/check/ci_cases.py)."""

    def judge(status, out, err):
        notes = []
        for name in (case, f"{case}_dry"):
            text = open(WORK / f"{name}.out").read()
            failures, mass = mass_failures(text)
            other = [f for f in failures if "net mass flow" not in f]
            done = (WORK / name / "result.json").exists()
            if not done or other or mass > 1e-4:
                return False, f"{name}: " + (other[0] if other else f"continuity {mass:.1e}" if done else last_line(text))
            notes.append(f"{mass:.0e}" if mass else "0")
        steps = sum(1 for line in open(WORK / case / "history.csv") if line[:1].isdigit())
        c = capped(WORK / case)
        return True, f"{steps} steps, last-step continuity {notes[0]} wet, {notes[1]} frozen (band 1e-4)" + (
            "" if c is None else f", {c} capped cells"
        )

    return judge


def numbers():
    return json.load(open(WORK / "pictures" / "fog_nozzles.json"))


def judge_steam(status, out, err):
    s = numbers()["steam"]
    onset_mm = 1e3 * s["onset_m"]
    checks = [
        ("onset 30 to 60 mm", 30.0 <= onset_mm <= 60.0),
        ("d32 0.05 to 0.2 um", 0.05 <= s["d32_100mm_um"] <= 0.2),
        ("number 1e15 to 1e18", 1e15 <= s["number_100mm"] <= 1e18),
        ("pressure rise 2 to 20 %", 0.02 <= s["max_pressure_rise"] <= 0.2),
        ("subcooling 20 to 50 K", 20.0 <= s["max_subcooling_K"] <= 50.0),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"onset {onset_mm:.0f} mm (meas. 45), d32 {s['d32_100mm_um']:.3f} um (meas. ~0.07), "
        f"n {s['number_100mm']:.2e}/m3 (meas. ~1e17), dp {100 * s['max_pressure_rise']:.1f} % p0, "
        f"subcooling {s['max_subcooling_K']:.1f} K"
    )
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def judge_humid(status, out, err):
    h = numbers()["humid"]
    checks = [
        ("onset behind the throat", 0.15 < h["onset_m"] < 0.2),
        ("liquid above 5 g/kg", h["max_liquid_g_kg"] > 5.0),
        ("pressure rise 2 to 20 %", 0.02 <= h["max_pressure_rise"] <= 0.2),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"onset x = {h['onset_m']:.3f} m (throat 0.15), liquid up to {h['max_liquid_g_kg']:.1f} g/kg, "
        f"S max {h['max_saturation']:.1f}, dp {100 * h['max_pressure_rise']:.1f} % p0"
    )
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    if "--fast" in sys.argv:
        skip.extend(["nozzle", "picture"])
    WORK.mkdir(parents=True, exist_ok=True)
    print("Fog: compressible fog and wet steam in supersonic nozzles (fog track C10)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step(
        "nucleation kernel tests",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "--", "nucleation::"],
        tests(17),
    )
    step(
        "unit tests of the fog step",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "--", "fog::"],
        tests(10),
    )
    step(
        "fog tests of the flow crate",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow2", "--", "fog::"],
        tests(13),
    )
    step("steam nozzle, wet and frozen", pair(STEAM), ran(STEAM))
    step("humid nozzle, wet and frozen", pair(HUMID), ran(HUMID))
    step(
        "pictures 450",
        [
            sys.executable, "-m", "tools.plot.fog_nozzles", str(WORK / "pictures"),
            str(WORK / STEAM), str(WORK / f"{STEAM}_dry"), str(WORK / HUMID), str(WORK / f"{HUMID}_dry"),
            "--json", str(WORK / "pictures" / "fog_nozzles.json"),
        ],
        exit_ok("fog_steam_nozzle.png, fog_humid_air_nozzle.png"),
    )
    step("steam nozzle against the measurements", ["true"], judge_steam)
    step("humid nozzle bands", ["true"], judge_humid)
    step(
        "verification grades",
        [sys.executable, "-m", "tools.release.verification_status", "--check"],
        exit_ok("grades.json matches features.toml"),
    )
    step(
        "changelog fragments",
        [sys.executable, "-m", "tools.release.changelog", "--print"],
        exit_ok("fragments parse"),
    )
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only or skip else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
