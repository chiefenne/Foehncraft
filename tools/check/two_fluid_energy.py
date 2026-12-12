"""One command that checks the full enthalpy of every phase of the
two-fluid model (L3 stage MP5c) on this machine: a temperature per phase
with the heat exchange between the phases, the density of each phase at the
local pressure (ideal gas or IF97) with its compressibility in the fractions
and the pressure, and water that flashes at the saturation temperature of
the local pressure.

    python3 tools/check/two_fluid_energy.py

It builds foehn, runs the tests of the feature (and the older two-fluid
tests, which must not change), runs the three cases of the gallery entry
(two phases that relax to one temperature, a 5 m column of air bubbles that
expand as they rise, superheated water that flashes), draws the pictures
and prints one line per step: PASS or FAIL and the numbers that matter.
The whole output of a step is kept in target/two-fluid-energy-check/NN-step.log,
the results of the runs and the pictures below the same folder. The last
line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3 and cargo; the column step and the pictures also need
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas). `--quick` leaves out the older two-fluid tests
(about ten minutes) and the pictures.

The numbers are judged against exact results (the closed form of the
relaxation, the ideal gas law along the column, the saturation temperature
of IF97, the heat ledger), never against stored results.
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
WORK = TARGET / "two-fluid-energy-check"
CASES = "examples/cases/flow/"
R_AIR = 8.314462618 / 0.028965  # J/(kg K), the molar mass of the column case
T_SAT = 453.0356323914666  # K, IF97 saturation temperature at 10 bar (region 4)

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




def relaxed(out_dir, steps):
    """Air at 350 K in water at 300 K: the closed form of backward Euler."""

    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "two_fluid.csv"
        ai = 6.0 * 0.1 / 2e-3
        hl, hg = 2.0 * 0.6 / 2e-3 * ai, 2.0 * 0.026 / 2e-3 * ai
        h = hl * hg / (hl + hg)
        cl, cg = 0.9 * 998.2 * 4180.0, 0.1 * 1.2 * 1005.0
        lam = h * (1.0 / cl + 1.0 / cg)
        tl = column(csv, "liquid_temperature_max")
        tg = column(csv, "temperature_air_max")
        worst = max(abs((g - l) - 50.0 / (1.0 + lam * 1e-3) ** (k + 1)) for k, (g, l) in enumerate(zip(tg, tl)))
        kept = abs(cl * tl[-1] + cg * tg[-1] - (cl * 300.0 + cg * 350.0)) / (cl * 300.0)
        ok, missed = all_of([(f"{steps} steps", len(tl) == steps), ("closed form", worst < 1e-8), ("heat", kept < 1e-12)])
        return ok, (
            f"temperature difference on the closed form 50/(1 + {lam:.1f} dt)^n to {worst:.0e} K, "
            f"heat kept to {kept:.0e}{missed}"
        )

    return judge


def expanded(out_dir):
    """The column: the gas mass flux constant, the volume flux as 1/p."""

    def judge(status, out, err):
        ran(status, err)
        import h5py  # pylint: disable=import-outside-toplevel
        import numpy as np  # pylint: disable=import-outside-toplevel

        with h5py.File(Path(out_dir) / "fields.vtkhdf", "r") as f:
            g = f["VTKHDF/internal"]
            pts, conn, offs = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
            a = g["CellData"]["volume_fraction"][:]
            rho = g["CellData"]["air_density"][:]
            vg = g["CellData"]["gas_velocity_y"][:]
        c = np.add.reduceat(pts[conn], offs[:-1], axis=0) / np.diff(offs)[:, None]
        first = np.isclose(c[:, 0], c[:, 0].min())
        order = np.argsort(c[first, 1])
        j = (a * vg)[first][order]
        p = (rho * R_AIR * 300.0)[first][order]
        m = j * p
        drift = float(np.max(np.abs(m / m[0] - 1.0)))
        grow, ratio = j[-1] / j[0], p[0] / p[-1]
        ok, missed = all_of([("mass flux", drift < 1.5e-2), ("volume flux as 1/p", abs(grow / ratio - 1.0) < 1.5e-2)])
        return ok, (
            f"gas mass flux constant to {100 * drift:.1f} % over 5 m; volume flux top/bottom {grow:.3f} "
            f"against the pressure ratio {ratio:.3f}; air {rho.max():.2f} to {rho.min():.2f} kg/m3{missed}"
        )

    return judge


def flashed(out_dir):
    """Superheated water at 10 bar ends at T_sat with the heat ledger closed."""

    def judge(status, out, err):
        ran(status, err)
        csv = Path(out_dir) / "two_fluid.csv"
        tl = column(csv, "liquid_temperature_max")[-1]
        tg = column(csv, "temperature_steam_max")[-1]
        e = abs(column(csv, "heat_imbalance_relative")[-1])
        steam = column(csv, "volume")
        ok, missed = all_of([
            ("water at T_sat", abs(tl - T_SAT) < 1e-6),
            ("steam at T_sat", abs(tg - T_SAT) < 1e-3),
            ("heat ledger", e < 3e-4),
            ("steam made", steam[-1] > steam[0]),
        ])
        return ok, (
            f"water {tl:.6f} K, steam {tg:.4f} K against T_sat(10 bar) {T_SAT:.6f} K; "
            f"heat ledger at the end to {e:.1e}; steam volume {steam[0]:.2e} to {steam[-1]:.2e} m3{missed}"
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
        f"Two-fluid energy check (L3 stage MP5c). Logs and results: {shown(WORK)}/. "
        "About two minutes after the build (fifteen with the older two-fluid tests).\n"
    )
    kernels = ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]

    def out(name):
        return str(WORK / name)

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("kernel tests of the phase energy", kernels + ["twofluid_energy::"], tests(4))
        step("kernel list and argument sizes", kernels + ["entry::"], tests(4))
        energy_tests = ["twofluid::phase_temperatures", "twofluid::superheated", "twofluid::restart_continues_the_phase",
                        "twofluid::energy_refusals"]
        for name in energy_tests:
            step(f"case test {name.split('::')[1]}", flow + [name], tests(1))
        if not quick:
            step("two-fluid case tests (old and new)", flow + ["twofluid::"], tests(19))
        step(
            "two phases relax to one temperature",
            [FOEHN, "flow", CASES + "two_fluid_heat_relaxation.toml", "--out", out("relaxation")],
            relaxed(out("relaxation"), 100),
            fresh=["relaxation"],
        )
        step(
            "air expands in a 5 m column",
            [FOEHN, "flow", CASES + "two_fluid_expanding_column.toml", "--out", out("column")],
            expanded(out("column")),
            fresh=["column"],
        )
        step(
            "superheated water flashes",
            [FOEHN, "flow", CASES + "two_fluid_flashing_box.toml", "--out", out("flashing")],
            flashed(out("flashing")),
            fresh=["flashing"],
        )
        if not quick:
            step(
                "pictures of the gallery entry",
                [sys.executable, "-m", "tools.plot.two_fluid", "energy", out("pictures"), str(WORK)],
                pictures(["two_fluid_energy.png", "two_fluid_flashing.png"]),
                fresh=["pictures"],
                needs=["relaxation", "column", "flashing"],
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
