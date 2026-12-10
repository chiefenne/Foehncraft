"""One command that checks the laminar hydrogen flames of stage H1
(reacting flows): the planar lean hydrogen-air flame at phi = 0.4 and the
cellular flame that grows from it in two dimensions (the thermodiffusive
instability), with chemistry in every cell (konnov-h2) and mixture-averaged
diffusion with the thermal diffusion of H and H2.

    python3 tools/check/hydrogen_h1.py           # about 25 minutes after the builds
    python3 tools/check/hydrogen_h1.py --full    # the whole 40 ms and the pictures, about two and a half hours on 3 cores

It builds foehn, runs the tests of the fixes of 2026-12-09 (the species
ledger where cells fall back to first order in time, periodic sides with
the variable density, the limiter across a periodic pair), the planar flame
(its burning speed with the cells and the time step of the cellular flame,
and the element accounts of its first 20 steps), the flame in a strip with
periodic sides shifted across the pair (tools/check/periodic_sides.py),
then the cellular flame: by default its first 4 ms, with --full the whole
case and the two pictures of the gallery entry. It prints one line per
step: PASS or FAIL and the numbers that matter. The whole output of a step is kept in
target/hydrogen-h1-check/NN-step.log, the results below the same folder.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas).

Judged: the elements of the planar flame conserved to 1e-8 of their
inflow (1e-5 in its first 20 steps, while the front forms), those of a
step of the cellular flame to 1e-4 of the element flow, no warnings, the
forced reactors that fell back to the reactor alone up to 1e-4 of the cell
steps (`chemistry.reactor_fallbacks` of the report), no mass fraction below
zero by more than 1e-7 (planar) and 1e-5 (cellular), a flame shifted across
the periodic pair equal to the unshifted one, and the physics of the
instability: the cellular front burns faster than the planar flame of the
same cells and time step (by at least half), never against stored results.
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
WORK = TARGET / "hydrogen-h1-check"
CASES = "examples/cases"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

# the cellular front over the planar flame of the same cells and time step:
# over the second half of the whole run, and over 2 to 4 ms (the cells have
# formed by 2 ms; the run of the gallery has 2.7 there)
CELLULAR_GAIN = 1.5
EARLY_GAIN = 1.5
# the element accounts of the planar flame close to about 2e-10 of the
# inflow with eight outer iterations per step, and to 1.2e-6 in its first
# 20 steps, while the front forms from the start fields (6e-4 before the
# ledger booked the storage of a cell at first order as its row takes it).
# Those of a step of the cellular flame close to 6e-9 of the element
# flow at 4 ms and 5e-8 at 40 ms with the 20 us of the case (2e-7 at
# 20 ms; 1.8e-8 at 40 ms with 40 us) (the rest is the residual of the
# eight outer iterations; 5e-12 with 24; numbers of 2026-12-10)
ELEMENTS = 1e-8
START_ELEMENTS = 1e-5
CELL_ELEMENTS = 1e-4
# a forced reactor that fails or ends below zero takes the reactor alone in
# that pass (with 40 us steps about 14 cells of every step late in the
# 40 ms run, 7e-4 of the cell steps; with the 20 us of the case none);
# allowed up to 1e-4 of the cell steps (above that the run warns, CHM002)
FALLBACKS = 1e-4
# no mass fraction below zero by more than this at the end of a run: the
# forced reactor starts from the mass fractions as the flow holds them, so
# the reactions repay a species that a step overdrew (with a start clipped
# at zero and one reactor pass, atomic hydrogen stood at -5e-5, half its
# peak, in 400 to 2100 cells ahead of the troughs of the cellular flame).
# What is left ahead of a trough that recedes fast is up to 4e-6, 2.7 % of
# the peak of atomic hydrogen, with 40 us steps, and below 1e-6 (0.4 %)
# with the 20 us of the case. Water dips further in the cold gas at the
# foot of the front: -1.4e-5 at 40 ms with 20 us (-3.3e-5 at 34 ms with
# 40 us), so the 40 ms step of --full fails until that is cured (see the
# gaps of chemistry.hydrogen in docs/verification/features.toml)
UNDERSHOOT = 1e-7
CELL_UNDERSHOOT = 1e-5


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
    status, out, err, seconds = run(command, cwd)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def built(status, out, err):
    if status == 0:
        return True, "foehn built"
    errors = [line.strip() for line in (err + out).splitlines() if "error" in line.lower()]
    return False, "the build failed" + (f": {errors[0][:120]}" if errors else "")


def elements(result):
    """The largest element imbalance of the last step relative to its inflow."""
    worst = 0.0
    for a in result["solves"][0]["balance"]["last"]["ledger"]:
        if str(a.get("quantity", "")).startswith("element") and a.get("relative") is not None:
            worst = max(worst, abs(a["relative"]))
    return worst


def lowest(result):
    """The lowest mass fraction at the end of the run and its species."""
    low = min((s for s in result["solves"][0]["scalars"] if s["name"].startswith("Y_")), key=lambda s: s["min"])
    return low["min"], low["name"][2:]


def flame(name, band, folder=None, settings=(), element_limit=1e-9):
    """A step that runs a flame case and judges its consumption speed (in
    `band`, None: reported only) and its element accounts (largest
    imbalance of the last step below `element_limit` of the inflow)."""
    out = WORK / (folder or name)

    def judged(status, stdout, stderr):
        result = json.loads((out / "flow.json").read_text())
        ch = result["solves"][0]["chemistry"]
        s = ch["flame_speed"]
        worst = elements(result)
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        low, species = lowest(result)
        checks = [
            ("exit status", status == 0),
            ("warnings or failures", not problems),
            ("elements", worst < element_limit),
            (f"a mass fraction below zero ({species} {low:.1e})", low > -UNDERSHOOT),
        ]
        if band is not None:
            checks.append((f"speed in [{band[0]}, {band[1]}] m/s", band[0] <= s <= band[1]))
        missed = [n for n, ok in checks if not ok]
        note = f"flame speed {s:.4f} m/s, elements {worst:.1e} of the inflow"
        if band is not None:
            note += f" (band {band[0]} to {band[1]})"
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    changes = [word for s in settings for word in ("--set", s)]
    return [FOEHN, "flow", f"{CASES}/flow/{name}.toml", "--out", str(out)] + changes, judged


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def start_elements(folder):
    """The element accounts of the last step of a short start of a flame
    (the front still forms: the end checks of a whole run do not apply)."""

    def judged(status, stdout, stderr):
        result = json.loads((WORK / folder / "flow.json").read_text())
        worst = elements(result)
        warnings = [str(w)[:90] for w in result["warnings"]]
        ok = worst < START_ELEMENTS and not warnings
        note = f"elements {worst:.1e} of the inflow (limit {START_ELEMENTS:.0e})"
        if warnings:
            note += f"; warnings: {warnings[0]}"
        return ok, note

    return judged


def said(status, out, err):
    """A check that prints its own line and judges by its exit status."""
    return status == 0, last_line(out or err)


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


def speed_of(name):
    """The flame speed of a finished flame step (m/s)."""
    result = json.loads((WORK / name / "flow.json").read_text())
    return result["solves"][0]["chemistry"]["flame_speed"]


def cellular(least):
    """The cellular flame: elements, warnings, and its speed over the planar
    flame's at least `least`."""
    out = WORK / "flame_hydrogen_cellular_konnov"

    def judged(status, stdout, stderr):
        result = json.loads((out / "flow.json").read_text())
        s = result["solves"][0]["chemistry"]["flame_speed"]
        planar = speed_of("flame_hydrogen_air_phi04_konnov")
        worst = elements(result)
        # the forced reactors that fell back to the reactor alone, and all
        # forced cell steps
        fallbacks, cell_steps = result["solves"][0]["chemistry"]["reactor_fallbacks"]
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        low, species = lowest(result)
        checks = [
            ("exit status", status == 0),
            ("warnings or failures", not problems),
            ("elements", worst < CELL_ELEMENTS),
            ("reactor fallbacks", fallbacks <= FALLBACKS * cell_steps),
            (f"a mass fraction below zero ({species} {low:.1e})", low > -CELL_UNDERSHOOT),
            (f"speed at least {least:.2f} of the planar", s >= least * planar),
        ]
        missed = [n for n, ok in checks if not ok]
        note = (
            f"flame speed {s:.4f} m/s = {s / planar:.2f} of the planar, elements {worst:.1e} of the element flow, "
            f"{fallbacks} reactor fallbacks in {cell_steps / 1e6:.1f} M cell steps, lowest mass fraction {low:.1e} ({species})"
        )
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    return judged


def main():
    global FOEHN
    profile = "release"
    known = {"--profile": 1, "--only": 1, "--full": 0}
    words = sys.argv[1:]
    while words:
        if words[0] not in known or len(words) <= known[words[0]]:
            print(__doc__)
            sys.exit(0 if words[0] in ("-h", "--help") else 2)
        words = words[1 + known[words[0]] :]
    full = "--full" in sys.argv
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
        f"Laminar hydrogen flames check (reacting flows, stage H1). Logs and results: {shown(WORK)}/. "
        + ("About two and a half hours after the builds.\n" if full else "About 25 minutes after the builds (--full: the whole run).\n")
    )
    test = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow"]
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "tests: ledger, periodic duct",
            test + ["--test", "flow2", "--", "the_accounts_close_where", "heated_duct_runs_with_periodic_sides"],
            tests(2),
        )
        step(
            "tests: limiter, diagnostics",
            test + ["--lib", "--", "limiter::tests", "interfaces_doc_lists_every_code", "chemistry_cases_are_checked"],
            tests(4),
        )
        # the planar flame with the cells and the time step of the cellular one
        step("planar flame, phi 0.4", *flame("flame_hydrogen_air_phi04_konnov", None, element_limit=ELEMENTS))
        command, _ = flame("flame_hydrogen_air_phi04_konnov", None, folder="planar_start", settings=["time.steps=20"])
        step("planar flame, first 20 steps", command, start_elements("planar_start"))
        step(
            "periodic sides: shifted flame",
            [sys.executable, "-m", "tools.check.periodic_sides", FOEHN, str(WORK / "periodic_sides")],
            said,
        )
        if full:
            command, _ = flame("flame_hydrogen_cellular_konnov", None, settings=["run.threads=3"])
            step("cellular flame, phi 0.4, 40 ms", command, cellular(CELLULAR_GAIN))
            step(
                "pictures",
                [
                    sys.executable, "-m", "tools.plot.hydrogen_cellular", str(WORK / "pictures"),
                    str(WORK / "flame_hydrogen_cellular_konnov"),
                    f"{speed_of('flame_hydrogen_air_phi04_konnov'):.5f}",
                ],
                pictures(["hydrogen_cellular_flame.png", "hydrogen_cellular_growth.png"]),
            )
        else:
            settings = ["time.steps=200", "output.fields_every=0", "chemistry.flame_speed.average_from=0.5"]
            command, _ = flame("flame_hydrogen_cellular_konnov", None, settings=settings)
            step("cellular flame, phi 0.4, 4 ms", command, cellular(EARLY_GAIN))
    finish()


if __name__ == "__main__":
    main()
