"""One command that checks balanced splitting of transport and chemistry
(reacting flows, `[chemistry] splitting = "balanced"`): the reactor of each
cell carries the transport rate of the cell, so that the burning speed of a
laminar flame no longer depends on the time step, nor on whether its front
stands in the mesh or moves across it.

    python3 tools/check/chemistry_splitting.py           # about 12 minutes after the build
    python3 tools/check/chemistry_splitting.py --full    # the step study and its picture, about an hour

It builds foehn, runs the tests of the feature (the forced reactor in the
kernels; the keys, their refusals, the forcing records and the range check
of a forced reactor in the flow crate),
then the planar lean hydrogen-air flame at phi = 0.4 (konnov-h2,
mixture-averaged diffusion, 0.1 mm cells) with balanced splitting at 40 and
20 us steps and with Lie splitting at 40 us, once continued from a
restart file at 12 ms, and with its front receding and advancing across
the mesh at 0.15 m/s (the inflow at 0.35 and 0.05 m/s in place of 0.2).
With --full also 10 us steps,
Lie at 20 and 10 us, the lean flame at phi = 0.5 of stage H0 with both
couplings, and the picture of the gallery entry. It prints one line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/chemistry-splitting-check/NN-step.log, the results below
the same folder. The last line says whether every step passed; the exit
status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib`. `--profile ci` takes the build profile of the CI
in place of the release build. `--only WORDS` runs the build and then only
the steps whose name contains one of the words (separated by commas).

Judged: the elements of the planar flame at phi = 0.4 conserved to 1e-8
of their inflow (1e-7 with Lie splitting and for the lean flame at steps
above that of its case), no warnings, no mass fraction below zero by more
than UNDERSHOOT, and the properties of the method: with balanced splitting
the speed changes by less than STEP_CHANGE between steps of 40 and 20 us
(and 10 us with --full), while Lie splitting, first order in the step,
stays apart from it; the front that moves across the mesh burns within
MOVING_CHANGE of the one that stands; never against stored results.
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
WORK = TARGET / "chemistry-splitting-check"
CASES = "examples/cases"
PLANAR = "flame_hydrogen_air_phi04_konnov"
LEAN = "flame_hydrogen_air_lean_konnov"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""
speeds = {}  # step folder -> burning speed

# balanced splitting: the largest relative change of the burning speed
# between two time steps of the study (the method removes the step from a
# steady flame; what is left is the transient of the run)
STEP_CHANGE = 0.01
# Lie splitting at the largest step stays at least this far from balanced
# (first order in the step: 17 % at 40 us for this flame)
LIE_APART = 0.03
# a run continued from a restart file has no record of the step before
# the restart; its first step takes the transport that balances the
# reactions there, and its second pass the transport of the step itself,
# which leaves the fuel consumption of the next steps within 0.1 % of the
# run without a restart (0.6 % with one pass; the reactor alone in that
# step: -52 % and then +17 % in the cellular flame)
RESTART_CHANGE = 0.02
# the element accounts of the last step close to about 5e-10 of the inflow
# with balanced splitting; Lie splitting leaves 2e-10 at 20 us and 4e-9 at
# 40 us (its flame moves against the cells from step to step); the lean
# flame of H0 on its 20 um cells closes to 2e-13 at 20 us (a CFL of 2.6 in
# the burnt gas, four times the step of its case; 3e-8 before the species
# ledger booked the storage of the conservative rows, 2026-12-09)
ELEMENTS = 1e-8
ELEMENTS_LOOSE = 1e-7
# a planar flame whose front moves across the mesh (the inflow above or
# below its burning speed) burns like the one that stands still: with the
# two reactor passes of a step within 0.7 % at 40 us where the front moves
# at 0.15 m/s (with one pass it burns 3.7 % slow where it recedes and
# 4.2 % fast where it advances)
MOVING_CHANGE = 0.015
MOVING_WINDOW = (0.010, 0.012)
# no mass fraction below zero by more than this at the end of a run with
# balanced splitting: the forced reactor starts from the mass fractions as
# the flow holds them, so that the reactions repay a species that a step
# overdrew (with a start clipped at zero the burnt gas of the planar flame
# held H2O2 at -5e-3 after its first steps and atomic hydrogen stood at
# -2e-6 ahead of the front that recedes, -1e-5 with one reactor pass).
# What is left is atomic hydrogen on the cold side: 1e-10 in the flame
# that stands, 3e-8 ahead of the front that advances
UNDERSHOOT = 1e-7
MOVING_UNDERSHOOT = 1e-6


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
    print(f"{mark}  {name:<38} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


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


def speed(folder):
    """The burning speed of the run in `folder` (this check's, or of an
    earlier check when --only skipped it), None without one."""
    if folder not in speeds:
        path = WORK / folder / "flow.json"
        if not path.is_file():
            return None
        speeds[folder] = json.loads(path.read_text())["solves"][0]["chemistry"]["flame_speed"]
    return speeds[folder]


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


def flame(case, split, dt, end, same_as=None, apart_from=None):
    """A step that runs the flame `case` with `split` splitting and steps of
    `dt` to the time `end`, and judges its elements, its warnings and its
    speed: within STEP_CHANGE of the speed of the folder `same_as`, or at
    least LIE_APART away from that of `apart_from`."""
    folder = f"{case}/{split}_{dt * 1e6:g}us"
    out = WORK / folder

    def judged(status, stdout, stderr):
        if status != 0:
            return False, last_line(stderr)
        result = json.loads((out / "flow.json").read_text())
        s = result["solves"][0]["chemistry"]["flame_speed"]
        speeds[folder] = s
        worst = elements(result)
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        limit = ELEMENTS if split == "balanced" and case == PLANAR else ELEMENTS_LOOSE
        checks = [("warnings or failures", not problems), ("elements", worst < limit)]
        note = f"flame speed {s:.4f} m/s, elements {worst:.1e}"
        if split == "balanced":
            low, name = lowest(result)
            checks.append((f"a mass fraction below zero ({name} {low:.1e})", low > -UNDERSHOOT))
        if same_as and speed(same_as):
            change = s / speed(same_as) - 1.0
            checks.append((f"within {STEP_CHANGE:.0%} of the other step", abs(change) < STEP_CHANGE))
            note += f", {change:+.2%} against {same_as.split('/')[1].split('_')[1]}"
        if apart_from and speed(apart_from):
            gap = s / speed(apart_from) - 1.0
            checks.append((f"at least {LIE_APART:.0%} from balanced", abs(gap) >= LIE_APART))
            note += f", {gap:+.1%} against balanced"
        missed = [n for n, ok in checks if not ok]
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    settings = [
        f'chemistry.splitting="{split}"',
        f"time.time_step={dt}",
        f"time.steps={round(end / dt)}",
        "output.fields_every=0",
        "run.threads=1",
    ]
    changes = [word for s in settings for word in ("--set", s)]
    command = [FOEHN, "flow", f"{CASES}/flow/{case}.toml", "--out", str(out)] + changes
    return command, judged, folder


def production(folder):
    """{time: net production of H2} of the run in `folder`, the rows of a
    continued run replacing those it repeats."""
    rows = [line for line in (WORK / folder / "chemistry.csv").read_text().splitlines() if not line.startswith("#")]
    head = rows[0].split(",")
    i, j = head.index("time"), head.index("production_H2")
    return {round(float(r.split(",")[i]), 9): float(r.split(",")[j]) for r in rows[1:]}


def restarted(straight):
    """Two commands that run the planar flame with balanced splitting and
    40 us steps to 12 ms, write a restart file, and continue it to 16 ms;
    the judge compares the fuel consumption of the 25 steps after the
    restart with the run in `straight` (no restart)."""
    folder = f"{PLANAR}/balanced_restart"
    out = WORK / folder
    base = [FOEHN, "flow", f"{CASES}/flow/{PLANAR}.toml", "--out", str(out), "--set", "run.threads=1",
            "--set", "output.fields_every=0", "--set", "time.time_step=4e-05"]
    first = base + ["--set", "time.steps=300", "--set", "run.restart_every=300"]
    second = base + ["--set", "time.steps=400", "--restart", str(out / "restart.h5")]

    def judged(status, stdout, stderr):
        if status != 0:
            return False, last_line(stderr)
        a, b = production(folder), production(straight)
        after = [t for t in sorted(a) if 0.012 < t <= 0.013 + 1e-9]
        worst = max(abs(a[t] / b[t] - 1.0) for t in after)
        ok = worst < RESTART_CHANGE and len(after) == 25
        return ok, f"fuel consumption of the 25 steps after the restart within {worst:.2%} of the run without one" + (
            "" if ok else f"; OUT: above {RESTART_CHANGE:.0%}")

    script = f"{' '.join(first)} && {' '.join(second)}"
    return ["sh", "-c", script], judged


def moving(standing, inflow):
    """A step that runs the planar flame with balanced splitting and 40 us
    steps to 12 ms with the inflow at `inflow` m/s in place of 0.2 (its
    burning speed is 0.204: the front recedes or advances across the mesh),
    and compares the fuel consumption over MOVING_WINDOW with the run in
    `standing`. The start fields do not fit the other inflow, so the mass
    account of the first step gets the tolerance of the cellular flame; a
    front that moves needs twelve outer iterations per step in place of
    eight for the mass check at the end of the run (1.2e-6 with eight)."""
    folder = f"{PLANAR}/balanced_inflow_{inflow:g}"
    out = WORK / folder

    def mean(rows):
        window = [v for t, v in rows.items() if MOVING_WINDOW[0] < t <= MOVING_WINDOW[1] + 1e-9]
        return sum(window) / len(window)

    def judged(status, stdout, stderr):
        if status != 0:
            return False, last_line(stderr)
        result = json.loads((out / "flow.json").read_text())
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        change = mean(production(folder)) / mean(production(standing)) - 1.0
        front = (inflow - 0.204) * 100.0
        low, name = lowest(result)
        checks = [
            ("warnings or failures", not problems),
            (f"within {MOVING_CHANGE:.1%}", abs(change) < MOVING_CHANGE),
            (f"a mass fraction below zero ({name} {low:.1e})", low > -MOVING_UNDERSHOOT),
        ]
        note = (
            f"front {'recedes' if front > 0 else 'advances'} at {abs(front):.0f} cm/s: fuel consumption over "
            f"{MOVING_WINDOW[0] * 1e3:g} to {MOVING_WINDOW[1] * 1e3:g} ms {change:+.2%} against the flame that stands"
            f", lowest mass fraction {low:.1e} ({name})"
        )
        missed = [n for n, ok in checks if not ok]
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    settings = [
        f"boundary.xmin.velocity=[{inflow},0,0]",
        f"initial.velocity=[{inflow},0,0]",
        "balance.tolerance_step=1.5e-5",
        "solver.outer_iterations=12",
        "time.time_step=4e-05",
        f"time.steps={round(MOVING_WINDOW[1] / 4e-5)}",
        "output.fields_every=0",
        "run.threads=1",
    ]
    changes = [word for s in settings for word in ("--set", s)]
    return [FOEHN, "flow", f"{CASES}/flow/{PLANAR}.toml", "--out", str(out)] + changes, judged


def pictures(names):
    def judge(status, out, err):
        if "ModuleNotFoundError" in err:
            return False, "a Python module is missing: pip install matplotlib"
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
        f"Balanced splitting check (reacting flows). Logs and results: {shown(WORK)}/. "
        + ("About an hour after the build.\n" if full else "About twelve minutes after the build (--full: the step study).\n")
    )
    test = ["cargo", "test"] + cargo
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("kernel test: forced reactor", test + ["-p", "foehncraft-kernels", "--lib", "--", "a_forced_reactor"], tests(1))
        step("chemistry tests: key, forcing", test + ["-p", "foehncraft-flow", "--lib", "chemistry::flow::tests"], tests(3))
        # the planar flame at phi = 0.4, 50 ms
        command, judge, b40 = flame(PLANAR, "balanced", 4e-5, 0.05)
        step("planar phi 0.4, balanced, 40 us", command, judge)
        command, judge, b20 = flame(PLANAR, "balanced", 2e-5, 0.05, same_as=b40)
        step("planar phi 0.4, balanced, 20 us", command, judge)
        command, judge, _ = flame(PLANAR, "lie", 4e-5, 0.05, apart_from=b40)
        step("planar phi 0.4, Lie, 40 us", command, judge)
        step("planar phi 0.4, balanced, restart", *restarted(b40))
        step("planar phi 0.4, front recedes", *moving(b40, 0.35))
        step("planar phi 0.4, front advances", *moving(b40, 0.05))
        if full:
            command, judge, _ = flame(PLANAR, "balanced", 1e-5, 0.05, same_as=b20)
            step("planar phi 0.4, balanced, 10 us", command, judge)
            for dt in (2e-5, 1e-5):
                command, judge, _ = flame(PLANAR, "lie", dt, 0.05)
                step(f"planar phi 0.4, Lie, {dt * 1e6:g} us", command, judge)
            # the lean flame of stage H0 at phi = 0.5 (20 um cells), 15 ms
            command, judge, l20 = flame(LEAN, "balanced", 2e-5, 0.015)
            step("lean phi 0.5, balanced, 20 us", command, judge)
            command, judge, l10 = flame(LEAN, "balanced", 1e-5, 0.015, same_as=l20)
            step("lean phi 0.5, balanced, 10 us", command, judge)
            command, judge, _ = flame(LEAN, "balanced", 5e-6, 0.015, same_as=l10)
            step("lean phi 0.5, balanced, 5 us", command, judge)
            for dt in (1e-5, 5e-6):
                command, judge, _ = flame(LEAN, "lie", dt, 0.015)
                step(f"lean phi 0.5, Lie, {dt * 1e6:g} us", command, judge)
            step(
                "picture",
                [
                    sys.executable, "-m", "tools.plot.chemistry_splitting", str(WORK / "pictures"),
                    f"planar flame, φ = 0.4, 0.1 mm cells={WORK / PLANAR}",
                    f"planar flame, φ = 0.5, 20 µm cells={WORK / LEAN}",
                ],
                pictures(["chemistry_splitting_steps.png"]),
            )
    finish()


if __name__ == "__main__":
    main()
