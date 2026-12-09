"""One command that checks the numerics base of the two-fluid model (L3
stage MP5a) on this machine: the bounded transport of the fractions, the
virtual mass force, the restart and the timing line.

    python3 tools/check/two_fluid_numerics_base.py

It builds foehn, runs the tests of the feature, runs the three-phase
column and the gas front with both transports, runs the water, air and
steam pipe of the gallery entry (about six minutes on one core) and draws
its picture, runs the same pipe with virtual mass to 0.7 s (about three
minutes; it diverged at 0.51 s before the fix), and prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/two-fluid-numerics-check/NN-step.log, the results of the runs and
the picture below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas), for example `--only pipe,picture` after a failure.
`--quick` leaves out the pipes and the picture.

The numbers are judged against exact results (the sum of the fractions,
the start acceleration of a bubble with its added mass, the drag balance
of the column) and against the same run with the upwind transport, never
against stored results.
"""

import re
import shutil
import subprocess
import sys
import time
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "two-fluid-numerics-check"
CASES = "examples/cases/flow/"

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
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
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


def sum_kept(out):
    a = re.search(r"bounded: sum check ([-+0-9.e]+)", out).group(1)
    b = re.search(r"bounded-upwind: sum check ([-+0-9.e]+)", out).group(1)
    return f"|sum of the fractions - 1| at most {a} (second order), {b} (first order); drag balance within 0.3 %"


def front(out):
    m = re.search(r"front: (\d+) rows bounded, (\d+) rows upwind, peak ([0-9.]+)", out)
    return f"front over {m.group(1)} rows against {m.group(2)} with upwind, peak {m.group(3)} of the value behind it"


def started(out):
    parts = re.findall(r"start: C_VM ([0-9.]+): slip ([-+0-9.e]+) m/s, exact ([-+0-9.e]+)", out)
    return "; ".join(f"C_VM {c}: slip {float(s):.3e} m/s after 0.1 ms, exact {float(e):.3e}" for c, s, e in parts)


def restarted(out):
    gap = re.search(r"restart: profiles differ by ([-+0-9.e]+)", out).group(1)
    return f"60 steps in one piece and as 30 + 30 with a restart file differ by {gap}; wrong file refused (TWF003)"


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


def column_run(out_dir, upwind_dir=None):
    """The three-phase column: the sum check of the run in `out_dir`, against the upwind run if given."""

    def judge(status, out, err):
        ran(status, err)
        worst = max(column(Path(out_dir) / "two_fluid.csv", "alpha_sum_error", skip=1))
        clipped = column(Path(out_dir) / "two_fluid.csv", "sum_clipped")[-1]
        if upwind_dir is None:
            return worst < 0.05, f"upwind transport: |sum - 1| up to {worst:.1e} (a uniform column is easy for both)"
        before = max(column(Path(upwind_dir) / "two_fluid.csv", "alpha_sum_error", skip=1))
        ok, missed = all_of([("sum", worst < 1e-6), ("no clipping", clipped == 0.0)])
        return ok, (
            f"bounded transport and virtual mass: |sum - 1| up to {worst:.1e} (upwind {before:.1e}), "
            f"clipped {clipped:.0e} m3{missed}"
        )

    return judge


def pipe(out_dir):
    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "two_fluid.csv"
        errors = column(csv, "alpha_sum_error", skip=1)
        clipped = column(csv, "sum_clipped")[-1]
        top = max(column(csv, "alpha_max"))
        steps = len(errors) + 1
        line = [text for text in (Path(out_dir) / "flow.log").read_text().splitlines() if "two-fluid seconds" in text]
        share = re.search(r"one dispersed phase ([0-9.]+) %", line[-1]).group(1) if line else None
        ok, missed = all_of([
            ("1250 steps", steps == 1250),
            ("sum", max(errors) < 1e-4),
            ("no clipping", clipped < 1e-12),
            ("fraction below 1", top < 0.999),
            ("timing line", share is not None),
        ])
        return ok, (
            f"{steps} steps, |sum - 1| up to {max(errors):.1e} (upwind: 0.006 to 0.07), largest fraction {top:.2f}, "
            f"one dispersed phase {share} % of the two-fluid time{missed}"
        )

    return judge


def pipe_vm(out_dir, steps):
    """The pipe with virtual mass past the 0.51 s where it diverged before the fix."""

    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "two_fluid.csv"
        errors = column(csv, "alpha_sum_error", skip=1)
        done = len(errors) + 1
        ok, missed = all_of([(f"{steps} steps", done == steps), ("sum", max(errors) < 1e-4)])
        return ok, (
            f"{done} steps to {done * 2e-3:.2f} s (diverged at 0.51 s before), |sum - 1| up to {max(errors):.1e}{missed}"
        )

    return judge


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
        f"Two-fluid numerics base check (L3 stage MP5a). Logs and results: {shown(WORK)}/. "
        "About ten minutes after the build.\n"
    )
    kernels = ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]
    shown_test = ["--exact", "--nocapture"]

    def out(name):
        return str(WORK / name)

    column_case = CASES + "two_fluid_column_three_phase.toml"
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("kernel tests of the transport", kernels + ["twofluid::"], tests(8))
        step("kernel list and argument sizes", kernels + ["entry::"], tests(4))
        step(
            "diagnostic table tests",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "diag::"],
            tests(3),
        )
        step("two-fluid case tests (old and new)", flow + ["twofluid::"], tests(12))
        step(
            "fractions keep the sum 1",
            flow + ["twofluid::bounded_transport_keeps_the_sum"] + shown_test,
            one_test(sum_kept),
        )
        step(
            "sharper gas front",
            flow + ["twofluid::bounded_transport_sharpens_the_front"] + shown_test,
            one_test(front),
        )
        step(
            "virtual mass: start of a bubble",
            flow + ["twofluid::virtual_mass_slows_the_start_only"] + shown_test,
            one_test(started),
        )
        step(
            "restart of a two-fluid run",
            flow + ["twofluid::restart_continues_a_two_fluid_run"] + shown_test,
            one_test(restarted),
        )
        step(
            "three-phase column, upwind",
            [FOEHN, "flow", column_case, "--out", out("column_upwind")],
            column_run(out("column_upwind")),
            fresh=["column_upwind"],
        )
        step(
            "three-phase column, bounded",
            [FOEHN, "flow", column_case, "--out", out("column_bounded"), "--set", 'two_fluid.transport="bounded"',
             "--set", "two_fluid.virtual_mass=0.5"],
            column_run(out("column_bounded"), out("column_upwind")),
            fresh=["column_bounded"],
            needs=["column_upwind"],
        )
        if not quick:
            step(
                "water, air and steam pipe",
                [FOEHN, "flow", CASES + "bubbly_pipe_air_steam_bounded.toml", "--out", out("air_steam_bounded")],
                pipe(out("air_steam_bounded")),
                fresh=["air_steam_bounded"],
            )
            step(
                "pipe with virtual mass to 0.7 s",
                [FOEHN, "flow", CASES + "bubbly_pipe_air_steam_bounded.toml", "--out", out("air_steam_vm"),
                 "--set", "two_fluid.virtual_mass=0.5", "--set", "time.steps=350"],
                pipe_vm(out("air_steam_vm"), 350),
                fresh=["air_steam_vm"],
            )
            step(
                "picture of the pipe",
                [sys.executable, "-m", "tools.plot.two_fluid", "phases", out("pictures"), out("air_steam_bounded"),
                 "air=air bubbles, 3 mm", "steam=steam bubbles, 7 mm"],
                pictures(["two_fluid_air_steam_bounded.png"]),
                fresh=["pictures"],
                needs=["air_steam_bounded"],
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
