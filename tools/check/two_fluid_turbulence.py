"""One command that checks the turbulence of the phases of the two-fluid
model (L3 stage MP5b) on this machine: the turbulence the bubbles make in
the liquid after Ma et al. (2017) and an own k and epsilon (or omega) for
every dispersed phase.

    python3 tools/check/two_fluid_turbulence.py

It builds foehn, runs the unit tests of the feature, the two-fluid case
tests (the older ones must not change), the bubble column in which every
source and the gas's own turbulence have a closed-form balance, the
restart, the Wang et al. (1987) pipes at j_G = 0.1 and 0.4 m/s with and
without the turbulence of the phases, draws the pictures of the gallery
entry and prints one line per step: PASS or FAIL and the numbers that
matter. The whole output of a step is kept in
target/two-fluid-turbulence-check/NN-step.log, the results of the runs
and the pictures below the same folder. The last line says whether every
step passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas). `--quick` leaves out the four pipes (about eight
minutes each) and the pictures.

The numbers are judged against exact results (the source and balance of
the column, the restart, the gas and water flux through the pipe), never
against stored results; the distance to the measured profiles is printed,
not judged.
"""

import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))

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

WORK = TARGET / "two-fluid-turbulence-check"
CASES = "examples/cases/flow/"
JG = {"jg01": 0.1, "jg04": 0.4}
JL = 1.08  # the water's superficial velocity of both pipes, m/s
# Wang et al. (1987) at L/D = 35, read from their figures: the core (r/R < 0.6) and the wall peak
WANG = {"jg01": (0.038, 0.16), "jg04": (0.118, 0.42)}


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


def column_line(out):
    found = re.search(r"S_k ([-+0-9.e]+), eps ([-+0-9.e]+), k ([-+0-9.e]+), k_air ([-+0-9.e]+)", out)
    sk, eps, k, kg = found.groups()
    return (
        f"column in balance: S_k to {sk}, epsilon to {eps}, k to {k}, the air's own k to {kg}; "
        "the air with the water's viscosity gives the same water"
    )


def restarted(out):
    gap = re.search(r"restart with the phases' turbulence: profiles differ by ([-+0-9.e]+)", out).group(1)
    return f"20 + 20 steps from restart.h5 against 40 in one: profiles differ by {gap}"


def profile(out_dir):
    """r/R and the columns of the line at L/D = 35."""
    head, rows = table(Path(out_dir) / "line_ld35.csv")
    radius = max(r[head.index("y")] for r in rows)
    return radius, {name: [r[i] for r in rows] for i, name in enumerate(head)}


def integral(y, f, radius):
    """The area mean over the pipe's section of a profile f(y), trapezoids in y with weight 2y/R^2."""
    total = 0.0
    for i in range(len(y) - 1):
        g0, g1 = f[i] * 2 * y[i], f[i + 1] * 2 * y[i + 1]
        total += 0.5 * (g0 + g1) * (y[i + 1] - y[i])
    return total / radius**2


def pipe(out_dir, key, own):
    """A Wang pipe: the gas and water flux at L/D = 35, the void against the measurement."""

    def judge(status, out, err):
        ran(status, err)
        radius, c = profile(out_dir)
        y = c["y"]
        jg = integral(y, [a * u for a, u in zip(c["alpha_gas"], c["u_gas"])], radius)
        jl = integral(y, [(1 - a) * u for a, u in zip(c["alpha_gas"], c["u"])], radius)
        core = [a for h, a in zip(y, c["alpha_gas"]) if h < 0.6 * radius]
        core = sum(core) / len(core)
        peak = max(c["alpha_gas"])
        where = y[c["alpha_gas"].index(peak)] / radius
        checks = [
            ("gas flux", abs(jg / JG[key] - 1) < 0.02),
            ("water flux", abs(jl / JL - 1) < 0.02),
        ]
        extra = ""
        if own:
            ratio = [g / k for g, k in zip(c["k_air"], c["k"]) if k > 0]
            checks.append(("air's k above the water's", min(ratio) > 1.0))
            checks.append(("bubbles feed the water", min(c["bubble_turbulence_source"]) > 0.0))
            extra = f", k_air/k {min(ratio):.1f} to {max(ratio):.1f}"
        ok, missed = all_of(checks)
        wang = WANG[key]
        return ok, (
            f"j_G {jg:.3f} (set {JG[key]}), j_L {jl:.3f}; void core {core:.3f} (measured {wang[0]}), "
            f"wall peak {peak:.3f} at r/R {where:.2f} (measured {wang[1]}){extra}{missed}"
        )

    return judge


def main():
    global FOEHN
    profile_name = "release"
    if "--profile" in sys.argv:
        profile_name = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    quick = "--quick" in sys.argv
    FOEHN = str(TARGET / profile_name / "foehn")
    cargo = ["--locked", "--release"] if profile_name == "release" else ["--locked", "--profile", profile_name]
    if WORK.exists() and not only:  # a run of chosen steps keeps the results of the others
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(
        f"Two-fluid phase turbulence check (L3 stage MP5b). Logs and results: {shown(WORK)}/. "
        "About forty minutes after the build (two with --quick).\n"
    )
    lib = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]
    shown_test = ["--exact", "--nocapture"]

    def out(name):
        return str(WORK / name)

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("unit tests of the phase turbulence", lib + ["phase_turbulence"], tests(4))
        step("two-fluid case tests (old and new)", flow + ["twofluid::"], tests(18))
        step(
            "bubble column in balance",
            flow + ["twofluid::bubble_induced_turbulence_column_equilibrium"] + shown_test,
            one_test(column_line),
        )
        step(
            "restart with the phases' turbulence",
            flow + ["twofluid::restart_continues_with_phase_turbulence"] + shown_test,
            one_test(restarted),
        )
        if not quick:
            for key in ("jg01", "jg04"):
                for own in (True, False):
                    name = key + ("_bit" if own else "")
                    step(
                        f"Wang pipe j_G {JG[key]}" + (", MP5b" if own else ", before"),
                        [FOEHN, "flow", CASES + f"bubbly_pipe_wang_{name}.toml", "--out", out(name)],
                        pipe(out(name), key, own),
                        fresh=[name],
                    )
            step(
                "pictures of the pipes",
                [sys.executable, "-m", "tools.plot.two_fluid", "turbulence", out("pictures"), str(WORK)],
                pictures(["two_fluid_turbulence.png", "two_fluid_turbulence_fields.png"]),
                fresh=["pictures"],
                needs=["jg01_bit", "jg04_bit"],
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
