"""One command that checks balanced splitting of transport and chemistry
(reacting flows, `[chemistry] splitting = "balanced"`): the reactor of each
cell carries the transport rate of the last step, so that the burning speed
of a laminar flame no longer depends on the time step.

    python3 tools/check/chemistry_splitting.py           # about 5 minutes after the build
    python3 tools/check/chemistry_splitting.py --full    # the step study and its picture, about 45 minutes

It builds foehn, runs the tests of the feature (the forced reactor in the
kernels; the key, its refusals and the forcing records in the flow crate),
then the planar lean hydrogen-air flame at phi = 0.4 (konnov-h2,
mixture-averaged diffusion, 0.1 mm cells) with balanced splitting at 40 and
20 us steps and with Lie splitting at 40 us, and once continued from a
restart file at 12 ms. With --full also 10 us steps,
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
above that of its case), no warnings, and the property of the method: with balanced splitting the
speed changes by less than STEP_CHANGE between steps of 40 and 20 us (and
10 us with --full), while Lie splitting, first order in the step, stays
apart from it; never against stored results.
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
# (first order in the step: 18 % at 40 us for this flame)
LIE_APART = 0.03
# a run continued from a restart file has no record of the step before
# the restart; its first step takes the transport that balances the
# reactions there, which leaves the fuel consumption of the next steps
# within 0.6 % of the run without a restart (the reactor alone in that
# step: -52 % and then +17 % in the cellular flame)
RESTART_CHANGE = 0.02
# the element accounts of the last step close to about 1e-9 of the inflow
# with balanced splitting; Lie splitting leaves 4e-9 at 20 us and 5e-8 at
# 40 us (its flame moves against the cells from step to step), and the lean
# flame of H0 on its 20 um cells 3e-8 at 20 us (a CFL of 2.6 in the burnt
# gas, four times the step of its case)
ELEMENTS = 1e-8
ELEMENTS_LOOSE = 1e-7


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
            "--set", "output.fields_every=0"]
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
        + ("About 45 minutes after the build.\n" if full else "About five minutes after the build (--full: the step study).\n")
    )
    test = ["cargo", "test"] + cargo
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("kernel test: forced reactor", test + ["-p", "foehncraft-kernels", "--lib", "--", "a_forced_reactor"], tests(1))
        step("chemistry tests: key, forcing", test + ["-p", "foehncraft-flow", "--lib", "chemistry::flow::tests"], tests(2))
        # the planar flame at phi = 0.4, 50 ms
        command, judge, b40 = flame(PLANAR, "balanced", 4e-5, 0.05)
        step("planar phi 0.4, balanced, 40 us", command, judge)
        command, judge, b20 = flame(PLANAR, "balanced", 2e-5, 0.05, same_as=b40)
        step("planar phi 0.4, balanced, 20 us", command, judge)
        command, judge, _ = flame(PLANAR, "lie", 4e-5, 0.05, apart_from=b40)
        step("planar phi 0.4, Lie, 40 us", command, judge)
        step("planar phi 0.4, balanced, restart", *restarted(b40))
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
