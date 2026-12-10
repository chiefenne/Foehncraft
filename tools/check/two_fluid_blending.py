"""One command that checks the blending of the continuous phase of the
two-fluid model (L3 stage MP5e) on this machine: each phase counts as
continuous by its own fraction, the drag of every pair of phases follows,
and the N x N solve couples them.

    python3 tools/check/two_fluid_blending.py

It builds foehn, runs the tests of the feature (and the older two-fluid
tests, which must not change), runs the oil and water settling box with
and without the blending, runs the water, air and steam pipe with virtual
mass and the blending to 2.5 s (it died at 0.77 s in the packed steam
layer without the blending), draws the pictures of the gallery entry and
prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/two-fluid-blending-check/NN-step.log,
the results of the runs and the pictures below the same folder. The last
line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas), for example `--only pipe,picture` after a failure.
`--quick` leaves out the pipe and the pictures.

The numbers are judged against exact results (the oil volume of the closed
box, the drag balance of drops and bubbles in a steam column, the profiles
of a bubbly column without the blending, the sum of the fractions), never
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
WORK = TARGET / "two-fluid-blending-check"
CASES = "examples/cases/flow/"
BOX = 0.04 * 0.1 * 0.001  # the volume of the settling box, m3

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


def unchanged(out):
    gaps = re.findall(r"profiles differ by ([-+0-9.e]+)", out)
    return (
        f"same profiles as without the blending to {max(float(g) for g in gaps):.0e} "
        "(liquid continuous everywhere; with and without virtual mass)"
    )


def balanced(out):
    worst = re.search(r"drag balance of drops and air within ([0-9.]+) %", out).group(1)
    return f"water drops and air bubbles carried by steam: drag balances the weight within {worst} %"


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


def interface(out_dir):
    """The height where the oil fraction on the centre line of the box crosses 0.5, and the mean above and below."""
    y = column(Path(out_dir) / "line_centre.csv", "y")
    a = column(Path(out_dir) / "line_centre.csv", "alpha_gas")
    level = float("nan")
    for i in range(len(y) - 1):
        lo, hi = a[i] - 0.5, a[i + 1] - 0.5
        if lo < 0.0 <= hi:
            level = y[i] + (y[i + 1] - y[i]) * lo / (lo - hi)
    top = [v for h, v in zip(y, a) if 0.07 < h < 0.1]
    bottom = [v for h, v in zip(y, a) if 0.0 < h < 0.03]
    return level, sum(top) / len(top), sum(bottom) / len(bottom)


def settled(out_dir):
    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "two_fluid.csv"
        volume = column(csv, "volume")
        inverted = column(csv, "liquid_dispersed_volume")[-1] / BOX
        level, top, bottom = interface(out_dir)
        y = column(Path(out_dir) / "line_centre.csv", "y")
        v = column(Path(out_dir) / "line_centre.csv", "v_gas")
        lid = max(abs(b) for h, b in zip(y, v) if h > 0.095)
        ok, missed = all_of([
            ("oil volume", abs(volume[-1] / (0.5 * BOX) - 1.0) < 1e-6),
            ("interface", abs(level - 0.05) < 2.5e-3),
            ("oil above", top > 0.95),
            ("water below", bottom < 0.05),
            ("water dispersed in the upper half", abs(inverted - 0.5) < 0.05),
            ("oil at rest under the lid", lid < 1e-3),
        ])
        return ok, (
            f"interface at {1e3 * level:.1f} mm (half the box: 50 mm), oil {top:.3f} above, {bottom:.3f} below, "
            f"water dispersed in {inverted:.2f} of the box, oil volume kept to {abs(volume[-1] / volume[0] - 1):.0e}, "
            f"oil under the lid {lid:.0e} m/s{missed}"
        )

    return judge


def unsettled(out_dir, blended_dir):
    """The same box without the blending: the water stays in the oil layer."""

    def judge(status, out, err):
        ran(status, err)
        level, top, bottom = interface(out_dir)
        _, top_b, _ = interface(blended_dir)
        return top < top_b, (
            f"without the blending the oil layer holds {top:.3f} oil (with it {top_b:.3f}), "
            f"interface at {1e3 * level:.1f} mm"
        )

    return judge


def pipe(out_dir, steps):
    """The pipe with virtual mass and the blending past the 0.77 s where it died before."""

    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "two_fluid.csv"
        errors = column(csv, "alpha_sum_error", skip=1)
        done = len(errors) + 1
        inverted = max(column(csv, "liquid_dispersed_volume"))
        low = min(column(csv, "liquid_share_min"))
        ok, missed = all_of([(f"{steps} steps", done == steps), ("sum", max(errors) < 1e-4)])
        return ok, (
            f"{done} steps to {done * 2e-3:.2f} s (died at 0.77 s without the blending), |sum - 1| up to "
            f"{max(errors):.1e}, water dispersed in up to {1e6 * inverted:.2f} cm3, liquid share down to {low:.2f}{missed}"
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
        f"Two-fluid blending check (L3 stage MP5e). Logs and results: {shown(WORK)}/. "
        "About fifteen minutes after the build.\n"
    )
    kernels = ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]
    shown_test = ["--exact", "--nocapture"]

    def out(name):
        return str(WORK / name)

    settling = CASES + "two_fluid_oil_water_settling.toml"
    # the same box without the blending: a copy without its table, below the work folder
    plain = WORK / "two_fluid_oil_water_settling_plain.toml"
    text = (REPO / settling).read_text()
    plain.write_text(text.replace("[two_fluid.blending]\nliquid_diameter = 1.0e-3\n", ""))
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("kernel tests of the two-fluid model", kernels + ["twofluid::"], tests(13))
        step("kernel list and argument sizes", kernels + ["entry::"], tests(4))
        step("two-fluid case tests (old and new)", flow + ["twofluid::"], tests(15))
        step(
            "bubbly column unchanged",
            flow + ["twofluid::blending_keeps_a_bubbly_column"] + shown_test,
            one_test(unchanged),
        )
        step(
            "drops and bubbles in steam",
            flow + ["twofluid::blending_balances_drops_in_a_steam_column"] + shown_test,
            one_test(balanced),
        )
        step(
            "oil and water settle, blended",
            [FOEHN, "flow", settling, "--out", out("settling")],
            settled(out("settling")),
            fresh=["settling"],
        )
        step(
            "oil and water settle, not blended",
            [FOEHN, "flow", str(plain), "--out", out("settling_plain")],
            unsettled(out("settling_plain"), out("settling")),
            fresh=["settling_plain"],
            needs=["settling"],
        )
        if not quick:
            step(
                "pipe with virtual mass to 2.5 s",
                [FOEHN, "flow", CASES + "bubbly_pipe_air_steam_blended.toml", "--out", out("air_steam_blended")],
                pipe(out("air_steam_blended"), 1250),
                fresh=["air_steam_blended"],
            )
            step(
                "pictures of the box and the pipe",
                [
                    [sys.executable, "-m", "tools.plot.two_fluid", "settling", out("pictures"), out("settling"),
                     out("settling_plain")],
                    [sys.executable, "-m", "tools.plot.two_fluid", "blended", out("pictures"),
                     out("air_steam_blended")],
                ],
                pictures(["two_fluid_settling.png", "two_fluid_air_steam_blended.png"]),
                fresh=["pictures"],
                needs=["settling", "air_steam_blended"],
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
