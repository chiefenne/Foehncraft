"""One command that checks the rebuilt measured heat sinks (step 30, stage
V1, D532) on this machine: the printed pin array and the topology-optimised
sink of Park et al. (2025) against their measured thermal resistance.

    pip install gmsh matplotlib h5py numpy
    python3 tools/check/printed_heat_sink.py
    python3 tools/check/printed_heat_sink.py --level 1    (the meshes of the gallery, about 1.5 hours)

It builds foehn, makes the meshes of both sinks with Gmsh
(examples/meshes/printed_heat_sink.py), runs each sink at four air speeds
that span the measured pressure drops of 6 to 30 Pa
(examples/cases/flow/cht_printed_heat_sink_pins.toml and
cht_printed_heat_sink_optimised.toml), sets the thermal resistance over the
pressure drop against the measured values
(examples/studies/printed_heat_sink/compare.py), draws the chart and the
field picture, and runs the checks of the documentation. It prints one line
per step: PASS or FAIL and the numbers that matter. The whole output of a
step is kept in target/printed-heat-sink-check/NN-step.log, the meshes, the
runs and the pictures below the same folder. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

`--level 0` (default) takes the coarse meshes, about 20 000 and 40 000
cells, and ten minutes; `--level 1` the meshes of the gallery entry, 120 000
and 230 000 cells. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas), for example
`--only compare,chart` after the runs. `--profile NAME` builds with another
cargo profile (default `release`).

The numbers are judged against the measurement, never against stored
results: the thermal resistance of each sink within 10 % of the measured
one at every measured pressure drop that the runs span (15 % on the coarse
meshes, whose thermal resistance is about 10 % below that of the medium
ones), and the gain of the optimised sink over the pin array,
1 − R_optimised/R_pins, within 5 percentage points of the measured gain. A run counts when its heat balance
closes to 1e-6 and its pressure drop has settled to 2 % (the monitor
`pressure_drop` over the last third of the iterations). At the highest
speeds the wakes swing a little and the residuals stay above the tolerance;
such a run ends after its iteration limit (600 on the coarse meshes) and
counts with a heat balance of 1e-4, the balance of one instant.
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
WORK = TARGET / "printed-heat-sink-check"
CASES = "examples/cases/flow/cht_printed_heat_sink_{}.toml"
MESHER = "examples/meshes/printed_heat_sink.py"
COMPARE = "examples/studies/printed_heat_sink/compare.py"
# mean air speeds (m/s) that span 6 to 30 Pa
SPEEDS = {"pins": (1.1, 1.8, 2.6, 3.6), "optimised": (1.7, 3.0, 4.2, 6.4)}
RESISTANCE_BAND = {"0": 0.15}  # of the measured thermal resistance; other levels 0.10
GAIN_BAND = 0.05  # absolute, of 1 − R_optimised/R_pins
HEAT_BALANCE = 1e-6  # of the heat put in, for a converged run
HEAT_BALANCE_SWINGING = 1e-4  # for a run whose wakes swing: the balance of one instant
ITERATIONS = {"0": 600}  # outer iterations per run; other levels: the 2 500 of the case
SETTLED = 0.02  # half the swing of the pressure drop over its mean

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
    except (KeyError, IndexError, TypeError, ValueError, OSError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def meshed(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    cells = re.search(r"(\d+) cells", out)
    return cells is not None, f"{int(cells.group(1)):,} cells".replace(",", " ")


def flow_run(folder):
    """A run of a sink at one speed: results written, heat balance closed,
    pressure drop settled. A steady run whose residuals stay above the
    tolerance (exit status 2) counts when its pressure drop has settled."""
    sys.path.insert(0, str(REPO / "examples" / "studies" / "printed_heat_sink"))
    import compare

    def judge(status, out, err):
        if status not in (0, 2) or not (folder / "flow.json").exists():
            return False, last_line(err or out)
        r = compare.read_run(folder)
        swing = r["swing"] / r["pressure_drop"]
        checks = [
            ("heat balance", r["heat_balance"] < (HEAT_BALANCE if r["converged"] else HEAT_BALANCE_SWINGING)),
            ("pressure drop settled", swing < SETTLED),
        ]
        missed = [n for n, ok in checks if not ok]
        note = (
            f"{r['pressure_drop']:5.2f} Pa, {r['resistance']:.3f} K/W, heat balance {r['heat_balance']:.0e}, "
            f"{r['iterations']} iterations" + ("" if r["converged"] else f", residuals not below the tolerance, swing {100 * swing:.2f} %")
        )
        return not missed, note + ("" if not missed else "; FAILED: " + ", ".join(missed))

    return judge


def compared(path, band):
    """The thermal resistance of both sinks and the gain against the
    measurement, at every measured pressure drop the runs span."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rows = json.loads(path.read_text())["rows"]
        worst = {"pins": 0.0, "optimised": 0.0, "gain": 0.0}
        points = 0
        for row in rows:
            m, c = row["measured"], row["computed"]
            if c["pins"] is None or c["optimised"] is None:
                continue
            points += 1
            for sink in ("pins", "optimised"):
                d = c[sink] / m[sink] - 1.0
                worst[sink] = d if abs(d) > abs(worst[sink]) else worst[sink]
            d = c["gain"] - m["gain"]
            worst["gain"] = d if abs(d) > abs(worst["gain"]) else worst["gain"]
        at12 = next(row for row in rows if row["pressure_drop"] == 12.0)
        ok = (
            points >= 5
            and abs(worst["pins"]) <= band
            and abs(worst["optimised"]) <= band
            and abs(worst["gain"]) <= GAIN_BAND
        )
        note = (
            f"{points} measured pressure drops: R_th pins within {100 * worst['pins']:+.1f} %, optimised within "
            f"{100 * worst['optimised']:+.1f} % (band ±{100 * band:.0f} %); gain at 12 Pa "
            f"{100 * at12['computed']['gain']:.1f} % against {100 * at12['measured']['gain']:.1f} % measured, "
            f"largest difference {100 * worst['gain']:+.1f} points (band ±{100 * GAIN_BAND:.0f})"
        )
        return ok, note

    return judge


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    level = sys.argv[sys.argv.index("--level") + 1] if "--level" in sys.argv else "0"
    foehn = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Step 30, stage V1: the measured printed heat sinks rebuilt (D532), mesh level {level}")
    build = ["cargo", "build", "--locked", "-p", "foehncraft-cli"] + (["--release"] if profile == "release" else ["--profile", profile])
    if not step("build foehn", build, exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    folders = {}
    for sink, speeds in SPEEDS.items():
        mesh = WORK / f"{sink}_L{level}.msh"
        step(f"mesh of the {sink} sink", [sys.executable, MESHER, sink, "--level", level, "-o", str(mesh)], meshed)
        folders[sink] = []
        for speed in speeds:
            folder = WORK / f"{sink}_L{level}_{speed}"
            folders[sink].append(folder)
            step(
                f"{sink} at {speed} m/s",
                [
                    foehn, "flow", CASES.format(sink), "--out", str(folder),
                    "--set", f"mesh.file={mesh}", "--set", f"boundary.inlet.max_velocity={1.5 * speed:.6g}",
                    "--set", "output.vtkhdf=" + ("true" if speed == speeds[1] else "false"),
                    *(["--set", f"solver.max_iterations={ITERATIONS[level]}"] if level in ITERATIONS else []),
                ],
                flow_run(folder),
            )
    numbers = WORK / f"compare_L{level}.json"
    lists = ["--pins", ",".join(map(str, folders["pins"])), "--optimised", ",".join(map(str, folders["optimised"]))]
    step(
        "compare with the measurement",
        [sys.executable, COMPARE, *lists, "--json", str(numbers), "--chart", str(WORK / f"printed_heat_sink_measured_L{level}.png")],
        compared(numbers, RESISTANCE_BAND.get(level, 0.10)),
    )
    step(
        "field picture",
        [sys.executable, "-m", "tools.plot.printed_heat_sink", str(WORK / f"printed_heat_sink_fields_L{level}.png"), str(folders["pins"][1]), str(folders["optimised"][1])],
        exit_ok("air speed and temperature half way up the fins"),
    )
    step("case sets of the CI", [sys.executable, "-m", "tools.check.ci_cases", "--check"], exit_ok("every flow case is in a set"))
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
    step(
        "image sizes",
        [sys.executable, "-m", "tools.docs.images", "--check"],
        exit_ok("images carry their size"),
    )
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
