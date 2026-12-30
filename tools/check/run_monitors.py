"""One command that checks the readable table files of D425 (CSV header
version 2, streamed tables, user monitors, the flow.log layout line and
table rows through the control port) on this machine.

    python3 tools/check/run_monitors.py

It builds foehn, runs the tests of the feature, runs the example of
gallery 402 and the two run-output fixtures, reads their tables back and
draws the gallery picture, and prints one line per step: PASS or FAIL, the
numbers that matter and the seconds. The whole output of a step is kept in
target/run-monitors-check/NN-step.log, the runs and the picture below the
same folder. The last line says whether every step passed; the exit status
is 0 only then. It writes only below target/.

Needs Python 3.11 or later and cargo; the picture step also needs
`pip install matplotlib numpy`. `--profile ci` takes the build profile of
the CI in place of the release build. `--only WORDS` runs the build and
then only the steps whose name contains one of the words (separated by
commas), for example `--only couette,log` after a failure.

The numbers are judged against exact results (the torque of Taylor-Couette
flow, the mean speed through the inlet of the cylinder channel, power =
torque x omega, an expression against its own formula) and against the
other files of the same run, never against stored results.
"""

import math
import os
import re
import shutil
import subprocess
import sys
import time
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "run-monitors-check"
COUETTE = "examples/cases/flow/monitors_taylor_couette.toml"
DYE = "examples/cases/flow/cavity_dye_mixing.toml"
FIXTURES = "tests/fixtures/run-output"
# Taylor-Couette: mu, omega, R1, R2, depth of the example
MU, OMEGA, R1, R2, DEPTH = 5e-4, 10.0, 0.05, 0.10, 0.01
T_EXACT = 4 * math.pi * MU * OMEGA * R1**2 * R2**2 / (R2**2 - R1**2) * DEPTH

results = []
only = []
FOEHN = ""


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(commands):
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(
            command, cwd=REPO, capture_output=True, text=True, check=False
        )
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    return status, out, err, time.time() - start


def step(name, commands, judge, fresh=(), needs=()):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = (
        WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    )
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    missing = [n for n in needs if not (WORK / n).exists()]
    if missing:
        note = (
            "needs "
            + ", ".join(missing)
            + " of an earlier step: run the whole check once, without --only"
        )
        log.write_text(f"{lines}\n[not run]\n{note}\n")
        results.append((name, False, log))
        print(f"FAIL  {name:<34} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    for folder in fresh:
        shutil.rmtree(WORK / folder, ignore_errors=True)
    if sys.stdout.isatty():
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (
        KeyError,
        IndexError,
        TypeError,
        ValueError,
        ArithmeticError,
        OSError,
        AttributeError,
    ) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return (
        status == 0,
        "foehn built" if status == 0 else "the build failed: " + last_line(err),
    )


def counts(out):
    passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    failed = sum(
        int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out)
    )
    return passed, failed


def tests(least):
    def judge(status, out, err):
        passed, failed = counts(out + err)
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + (
            "" if passed >= least else f" (expected {least})"
        )

    return judge


def table(path):
    """The TOML header, the column names and the rows (floats) of a CSV table."""
    text = Path(path).read_text(encoding="utf-8")
    comments = [
        line[2:] if line.startswith("# ") else line[1:]
        for line in text.splitlines()
        if line.startswith("#")
    ]
    header = tomllib.loads("\n".join(comments))
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    names = lines[0].split(",")
    rows = [[float(v) for v in line.split(",")] for line in lines[1:]]
    return header, names, rows


def couette(folder):
    def judge(status, out, err):
        if status != 0:
            return False, f"exit {status}: " + last_line(out + err)
        header, names, rows = table(folder / "monitors.csv")
        col = names.index
        inner, outer = rows[-1][col("torque_inner")], rows[-1][col("torque_outer")]
        e_in, e_out = abs(-inner / T_EXACT - 1), abs(outer / T_EXACT - 1)
        power = max(
            abs(r[col("shaft_power")] - OMEGA * r[col("torque_inner")])
            / abs(r[col("shaft_power")])
            for r in rows
        )
        log = (folder / "flow.log").read_text(encoding="utf-8")
        ok, missed = all_of(
            [
                ("inner torque within 2 %", e_in < 0.02),
                ("outer torque within 2 %", e_out < 0.02),
                ("power = torque x omega", power < 1e-14),
                (
                    "header version 2",
                    header["version"] == 2
                    and header["columns"]["torque_inner"]["unit"] == "N m",
                ),
                ("layout line", " %FOEHN-I-LOG, table layout 1" in log.splitlines()),
                ("log columns", "torque_inner shaft_power" in log),
            ]
        )
        return ok, (
            f"torque {inner:.4e} / {outer:.4e} N m, exact {T_EXACT:.4e} ({100 * e_in:.1f} %, {100 * e_out:.1f} %), "
            f"{len(rows)} rows" + missed
        )

    return judge


def steady_fixture(folder):
    def judge(status, out, err):
        if status != 0:
            return False, f"exit {status}: " + last_line(out + err)
        header, names, rows = table(folder / "monitors.csv")
        col = names.index
        coeff = max(
            abs(r[col("lid_drag_coefficient")] - r[col("lid_force.x")] / (0.5 * 0.0625))
            for r in rows
        )
        parts = max(
            abs(
                r[col("lid_force.x")]
                - r[col("lid_force.pressure_x")]
                - r[col("lid_force.viscous_x")]
            )
            for r in rows
        )
        _, rn, rr = table(folder / "residuals.csv")
        ok, missed = all_of(
            [
                ("40 rows", len(rows) == 40 and len(rr) == 40),
                ("expression", coeff < 1e-12),
                ("force parts", parts < 1e-15),
                ("steady header", header["solve"] == "steady"),
            ]
        )
        return (
            ok,
            f"{len(rows)} monitor rows, coefficient off by {coeff:.0e}, parts off by {parts:.0e}"
            + missed,
        )

    return judge


def transient_fixture(folder):
    def judge(status, out, err):
        if status != 0:
            return False, f"exit {status}: " + last_line(out + err)
        header, names, rows = table(folder / "monitors.csv")
        _, fn, fr = table(folder / "forces.csv")
        col = names.index
        inflow = max(abs(r[col("inflow")] + 0.41 * 0.01) for r in rows)
        force = max(
            abs(a[col("cylinder_force.x")] - b[fn.index("cylinder_fx")])
            / abs(b[fn.index("cylinder_fx")])
            for a, b in zip(rows, fr, strict=True)
        )
        ok, missed = all_of(
            [
                ("8 steps", len(rows) == 8),
                ("inflow 1 m/s x 0.41 m x 0.01 m", inflow < 1e-5),
                ("force = forces.csv", force < 1e-12),
                (
                    "transient header",
                    header["solve"] == "transient" and names[:2] == ["step", "time"],
                ),
            ]
        )
        return (
            ok,
            f"{len(rows)} steps, inflow off by {inflow:.0e} m3/s, force vs forces.csv {force:.0e}"
            + missed,
        )

    return judge


def dye_mixing(folder):
    def judge(status, out, err):
        if status != 0:
            return False, f"exit {status}: " + last_line(out + err)
        _, names, rows = table(folder / "monitors.csv")
        col = names.index
        mean = [r[col("dye_mean")] for r in rows]
        unmixed = [r[col("unmixed")] for r in rows]
        late = [r[col("time")] for r in rows if r[col("unmixed")] >= 5.0]
        ok, missed = all_of(
            [
                ("the dye stays", max(abs(m - 0.5) for m in mean) < 0.002),
                ("half dyed: 100 % at the start", abs(unmixed[0] - 100.0) < 1.0),
                ("mixed at the end", unmixed[-1] < 5.0),
            ]
        )
        return ok, f"below 5 % after {late[-1]:.1f} s, {unmixed[-1]:.2f} % at the end" + missed

    return judge


def picture(path):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err)
        size = Path(path).stat().st_size
        return size > 10_000, f"{shown(path)} ({size // 1000} kB)"

    return judge


def main():
    global FOEHN, only
    args = sys.argv[1:]
    profile = "release"
    if "--profile" in args:
        profile = args[args.index("--profile") + 1]
    if "--only" in args:
        only = [
            w.strip().lower()
            for w in args[args.index("--only") + 1].split(",")
            if w.strip()
        ]
    WORK.mkdir(parents=True, exist_ok=True)
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["cargo", "build", "--profile", profile, "-p", "foehncraft-cli"]
    test = ["cargo", "test", "--profile", profile, "-p", "foehncraft-flow"]

    def out(name):
        return str(WORK / name)

    step("build foehn", cargo, built)
    step(
        "csv header contract tests", test + ["--test", "flow2", "csv_header"], tests(1)
    )
    step("csv header unit tests", test + ["--lib", "csvhead"], tests(4))
    step("streamed tables tests", test + ["--test", "flow", "table_stream"], tests(2))
    step("user monitor tests", test + ["--test", "flow2", "monitors::"], tests(7))
    step("flow.log reader tests", test + ["--test", "flow2", "log_tables"], tests(2))
    step("control port rows and tables", test + ["--lib", "live::"], tests(1))
    step(
        "tool ids and categories",
        [
            "cargo",
            "test",
            "--profile",
            profile,
            "-p",
            "foehncraft-tools",
            "--lib",
            "ids_are_unique",
        ],
        tests(1),
    )
    step(
        "couette torque (gallery 402)",
        [FOEHN, "flow", COUETTE, "--out", out("couette")],
        couette(WORK / "couette"),
        fresh=["couette"],
    )
    step(
        "steady fixture case",
        [
            FOEHN,
            "flow",
            f"{FIXTURES}/steady_cavity_monitors.toml",
            "--out",
            out("steady"),
        ],
        steady_fixture(WORK / "steady"),
        fresh=["steady"],
    )
    step(
        "transient fixture case",
        [
            FOEHN,
            "flow",
            f"{FIXTURES}/transient_cylinder_monitors.toml",
            "--out",
            out("transient"),
        ],
        transient_fixture(WORK / "transient"),
        fresh=["transient"],
    )
    step(
        "picture of the monitors",
        [
            sys.executable,
            "-m",
            "tools.plot.monitors_chart",
            out("couette"),
            out("monitors_taylor_couette.png"),
        ],
        picture(WORK / "monitors_taylor_couette.png"),
        needs=["couette"],
    )
    step(
        "dye mixing case",
        [FOEHN, "flow", DYE, "--out", out("dye")],
        dye_mixing(WORK / "dye"),
        fresh=["dye"],
    )
    step(
        "picture of the dye",
        [
            sys.executable,
            "-m",
            "tools.plot.dye_mixing",
            out("dye"),
            out("cavity_dye_mixing.png"),
        ],
        picture(WORK / "cavity_dye_mixing.png"),
        needs=["dye"],
    )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(
        f"ALL {len(results)} STEPS PASSED"
        + (" (only the chosen steps)" if only else "")
    )


if __name__ == "__main__":
    main()
