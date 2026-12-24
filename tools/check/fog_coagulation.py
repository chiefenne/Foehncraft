"""One command that checks the fog that merges, settles and deposits (fog
track C8, D513) on this machine.

    python3 tools/check/fog_coagulation.py

It builds foehn, checks the formatting, runs the kernel tests of the
coagulation (Fuchs' kernel, the turbulent and gravitational parts, the fall
speed, Wood's deposition), the unit tests and the fog tests of the flow
crate, and then the cases of the gallery entry: the settling box (the floor
takes ρ Y_l V A per second, the other walls nothing), the merging box
against Smoluchowski's equation solved on size classes, the turbulent pipe
with six droplet sizes against Wood's fit to the measured deposition
velocities, and the settling chamber with its books. It draws the pictures
and checks the verification grades and the changelog. It prints one line
per step: PASS or FAIL and the numbers that matter. The whole output of a
step is kept in target/fog-coagulation-check/NN-step.log, the runs and
pictures below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

The runs' numbers and the pictures need `pip install matplotlib h5py
numpy`. `--only WORDS` runs the build and then only the steps whose name
contains one of the words (separated by commas), for example `--only box`.

The numbers are judged against exact solutions and published fits, never
against stored results.
"""

import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "fog-coagulation-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASES = "examples/cases/flow"

results = []
only = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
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
    print(f"{mark}  {name:<30} {note}  [{seconds:.0f} s]{tail}", flush=True)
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


def fog_history(run_dir):
    rows = [line for line in open(run_dir / "fog.csv") if not line.startswith("#")]
    head = rows[0].strip().split(",")
    vals = [[float(v) for v in line.split(",")] for line in rows[1:]]
    return {h: [r[i] for r in vals] for i, h in enumerate(head)}


def first_law(run_dir):
    """The relative first law of the whole run (flow.md)."""
    for line in open(run_dir / "flow.md"):
        if line.startswith("| relative (-) |"):
            return float(line.split("|")[2])
    raise ValueError("flow.md has no first law")


def table(path):
    """The rows of a CSV of a run as dictionaries."""
    rows = [line.strip().split(",") for line in open(path) if not line.startswith("#")]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def judged(checks, note):
    missed = [n for n, ok in checks if not ok]
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def settling_box(status, out, err):
    """Droplets of 10 µm radius in still, saturated air: Stokes' fall speed
    with slip, 2 ρ_l r² g C_c/(9 μ), brings ρ Y_l V A to the floor."""
    if status != 0:
        return False, last_line(err or out)
    from tools.plot.fog_coagulation import slip

    d = WORK / "fog_settling_box"
    dep = {r["boundary"]: float(r["liquid_kg"]) for r in table(d / "fog_deposition.csv")}
    mu, r, area, volume = 1.838e-5, 1e-5, 2e-4, 2e-5
    fall = 2.0 * 998.0 * r * r * 9.81 * float(slip(r, mu=mu)) / (9.0 * mu)
    h = fog_history(d)
    liquid = h["liquid_kg"][0] + h["deposited_kg_s"][0] * h["time"][0]
    exact = liquid / volume * fall * area * h["time"][-1]
    fl = first_law(d)
    kept = h["liquid_kg"][-1] + dep["ymin"]
    checks = [
        ("floor within 1 % of the exact rate", abs(dep["ymin"] / exact - 1.0) < 0.01),
        ("the other walls take nothing", dep["xmin"] == dep["xmax"] == dep["ymax"] == 0.0),
        ("liquid kept within 1 %", abs(kept / liquid - 1.0) < 0.01),
        ("first law below 1e-8", abs(fl) < 1e-8),
    ]
    return judged(checks, f"floor {dep['ymin'] * 1e9:.3f} µg against {exact * 1e9:.3f} µg, first law {fl:.1e}")


def merging_box(status, out, err):
    """The number of droplets against Smoluchowski's equation on 60 size
    classes, the liquid kept."""
    if status != 0:
        return False, last_line(err or out)
    from tools.plot.fog_coagulation import box_reference

    h = fog_history(WORK / "fog_merging_box")
    ref = box_reference(h)
    worst = max(abs(a / b - 1.0) for a, b in zip(h["number"], ref))
    lost = h["number"][0] / h["number"][-1]
    drift = h["liquid_kg"][-1] / h["liquid_kg"][0] - 1.0
    checks = [
        ("number within 2 % of Smoluchowski's equation", worst < 0.02),
        ("the number falls by more than 4", lost > 4.0),
        ("liquid kept to 0.5 %", abs(drift) < 5e-3),
    ]
    return judged(checks, f"number down {lost:.2f} times, at most {100 * worst:.1f} % from the reference, liquid {100 * drift:+.2f} %")


def pipe(size):
    """The deposition velocity of one droplet size on Wood's fit: within
    25 % (the measurements themselves scatter by a factor of 2 to 3)."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        from tools.plot.fog_coagulation import pipe_velocity

        _, ut, tau, got, ref = pipe_velocity(str(WORK / f"fog_pipe_{size}"))
        blasius = 62.0 * math.sqrt(0.3164 * 50000.0**-0.25 / 8.0)
        checks = [
            ("V+ within 25 % of Wood", abs(got / ref - 1.0) < 0.25),
            ("friction velocity within 10 % of Blasius", abs(ut / blasius - 1.0) < 0.10),
        ]
        return judged(checks, f"τ+ {tau:.3g}: V+ {got:.2e} against {ref:.2e} ({100 * (got / ref - 1):+.0f} %)")

    return judge


def chamber(status, out, err):
    """The settling chamber: the floor takes most of the fog, the coarse
    droplets first, and the books close."""
    if status != 0:
        return False, last_line(err or out)
    d = WORK / "fog_settling_chamber"
    dep = {r["boundary"]: float(r["liquid_kg"]) for r in table(d / "fog_deposition.csv")}
    floor, total = dep["ymin"], sum(dep.values())
    h = fog_history(d)
    fl = first_law(d)
    checks = [
        ("the floor takes more than 90 % of the deposit", floor > 0.9 * total),
        ("droplets merge", h["merged_s"][-1] > 0.0),
        ("no cell's drift was cut", sum(h["limited_cells"]) == 0),
        ("first law below 1e-4", abs(fl) < 1e-4),
    ]
    return judged(checks, f"{1e3 * total:.3g} g on the walls, {100 * floor / total:.1f} % on the floor, first law {fl:.1e}")


SIZES = ("0.4", "0.7", "1", "1.5", "2.5", "4")


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    print("Fog that merges, settles and deposits (fog track C8)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    cargo = ["cargo", "test", "--locked", "--profile", "ci", "-p"]
    step("kernel tests of coagulation", [*cargo, "foehncraft-kernels", "--lib", "--", "coagulation::"], tests(9))
    step("unit tests of the fog step", [*cargo, "foehncraft-flow", "--lib", "--", "fog::"], tests(14))
    step("fog tests of the flow crate", [*cargo, "foehncraft-flow", "--test", "flow2", "--", "fog::"], tests(11))

    def flow(case, name, *settings):
        extra = [w for s in settings for w in ("--set", s)]
        return [FOEHN, "flow", f"{CASES}/{case}.toml", "--out", str(WORK / name), *extra]

    step("settling box", flow("fog_settling_box", "fog_settling_box"), settling_box)
    step("merging box", flow("fog_merging_box", "fog_merging_box"), merging_box)
    for r in SIZES:
        step(
            f"pipe, radius {r} µm",
            flow(
                "fog_deposition_pipe",
                f"fog_pipe_{r}",
                f"fog.initial.median_radius={r}e-6",
                f"fog.boundary.xmin.median_radius={r}e-6",
            ),
            pipe(r),
        )
    step("settling chamber", flow("fog_settling_chamber", "fog_settling_chamber"), chamber)
    step(
        "pictures",
        [
            sys.executable, "-m", "tools.plot.fog_coagulation", str(WORK / "pictures"),
            str(WORK / "fog_settling_chamber"), str(WORK / "fog_merging_box"),
            *(str(WORK / f"fog_pipe_{r}") for r in SIZES),
        ],
        exit_ok("fog_settling_chamber.png, fog_deposition.png"),
    )
    step("verification grades", [sys.executable, "-m", "tools.release.verification_status", "--check"], exit_ok("grades.json matches features.toml"))
    step("changelog fragments", [sys.executable, "-m", "tools.release.changelog", "--print"], exit_ok("fragments parse"))
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
