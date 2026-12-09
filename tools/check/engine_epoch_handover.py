"""One command that checks the hand-over between the epoch meshes of a
motion bundle (engine stage EN1, step 32) on this machine.

    python3 tools/check/engine_epoch_handover.py

It builds foehn, runs the tests of the feature, writes the example bundle
with layer events, replays it, runs the case of the gallery entry and
draws its picture, and prints one line per step: PASS or FAIL and the
numbers that matter. The whole output of a step is kept in
target/engine-handover-check/NN-step.log, the bundles, the results of the
runs and the picture below the same folder. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas), for example `--only stream,restart` after a
failure.

The numbers are judged against exact results (a uniform stream, the
isentrope of a closed gas volume, conservation to round-off) with the
bands of crates/foehncraft-flow/tests/engine_bundle.rs, never against
stored results.
"""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "engine-handover-check"
CASE = "examples/cases/flow/engine_piston_layer_events.toml"
COMMITTED = "examples/bundles/piston_box_layers"

# the gas of the case: the molar mass of dry air, c_p = 1005 J/(kg K)
R_GAS = 8.314462618 / 0.0289647
GAMMA = 1005.0 / (1005.0 - R_GAS)
P_START = 101_325.0
# the events of the example bundle in the order a run from 180 degrees meets them
EVENTS = [2, 3, 4, 0, 1]
# crank angle to time at 1200 rev/min from 180 degrees
T_EVENT_2 = (248.039 - 180.0) / 7200.0
T_EVENT_0 = (360.0 + 71.714 - 180.0) / 7200.0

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
        return read(out)

    return judge


def numbers(text):
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", text)]


def there_and_back(out):
    line = re.search(r"there and back: error \[(.*?)\], loss of the squares \[(.*?)\]", out)
    errors, losses = numbers(line.group(1)), numbers(line.group(2))
    orders = [math.log2(a / b) for a, b in zip(errors, errors[1:])]
    ok, missed = all_of([
        ("three meshes", len(errors) == 3),
        ("second order", all(o > 1.8 for o in orders)),
        ("the loss falls", all(b < a / 8.0 for a, b in zip(losses, losses[1:]))),
    ])
    return ok, (
        "error " + ", ".join(f"{e:.1e}" for e in errors) + " on three meshes (order "
        + ", ".join(f"{o:.1f}" for o in orders) + "), loss of squares " + ", ".join(f"{x:.0e}" for x in losses) + missed
    )


def stream(words):
    def read(out):
        line = re.search(words + r" ([-+0-9.e]+) m/s,(?: largest)? pressure ([-+0-9.e]+) Pa", out)
        du, p = float(line.group(1)), float(line.group(2))
        ok, missed = all_of([("velocity", du < 1e-10), ("pressure", p < 1e-8)])
        return ok, f"off the stream of 3.44 m/s by {du:.0e} m/s, pressure {p:.0e} Pa (exact: 0){missed}"

    return read


def restarted(out):
    line = re.search(r"p0 ([-+0-9.e]+) Pa after the restart, ([-+0-9.e]+) Pa without", out)
    a, b = float(line.group(1)), float(line.group(2))
    gap = abs(a / b - 1.0)
    same = "the same ten digits as" if gap == 0.0 else f"{gap:.0e} from"
    return gap < 1e-9, f"p0 {a:.6e} Pa after the restart, {same} the run without a stop"


def bundle_written(files):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err)
        written = json.loads(out)["files"]
        transfers = sum(1 for f in written if "transfer_" in f)
        epochs = sum(1 for f in written if "epoch_" in f)
        ok = len(written) == files
        return ok, f"{epochs} epoch meshes, {transfers} transfer files" + ("" if ok else f" (expected {files} files)")

    return judge


def replayed(status, out, err):
    answer = json.loads(out)
    report = answer["report"]
    checks = report["checks"]
    failed = [c["name"] for c in checks if not c["passed"]]
    closure = next(c for c in checks if c["name"] == "transfer_closure")
    ok = status == 0 and answer["passed"] and not failed and len(checks) == 13
    note = f"{len(checks) - len(failed)} of {len(checks)} checks passed, transfers close to {closure['worst']:.0e}"
    return ok, note + ("" if not failed else "; FAILED: " + ", ".join(failed))


def flow_result(out_dir, status, stderr):
    if status != 0:
        raise ValueError(last_line(stderr))
    result = json.loads((Path(out_dir) / "flow.json").read_text())
    failures = [str(p.get("code", p))[:60] for p in result["failures"]]
    if failures:
        raise ValueError("the run failed: " + ", ".join(failures))
    return result["solves"][0]


def at_top_dead_centre(out_dir):
    """p₀ of the step at 360 degrees (t = 0.025 s) from history.csv."""
    rows = [line.split(",") for line in (Path(out_dir) / "history.csv").read_text().splitlines() if line[:1] != "#"]
    head = rows[0]
    t, p = head.index("time"), head.index("p0")
    best = min(rows[1:], key=lambda r: abs(float(r[t]) - 0.025))
    return float(best[p])


def through_events(out_dir):
    def judge(status, out, err):
        s = flow_result(out_dir, status, err)
        events = s["transient"]["mesh_motion"]["events"]
        mass = max(abs(e["mass"][1] / e["mass"][0] - 1.0) for e in events)
        p0 = max(abs(e["p0"][1] / e["p0"][0] - 1.0) for e in events)
        closure = max(max(e["closure"].values()) for e in events)
        kinetic = [e["kinetic_energy"][1] / e["kinetic_energy"][0] - 1.0 for e in events]
        tdc = at_top_dead_centre(out_dir) / (P_START * 10.0**GAMMA) - 1.0
        end = s["density"]["p0"] / P_START - 1.0
        piston = next(b for b in s["balance"]["run"]["boundaries"] if b["boundary"] == "piston")
        through = abs(piston["convective_power"] / piston["pressure_power"])
        ok, missed = all_of([
            ("the five events", [e["event"] for e in events] == EVENTS),
            ("two time levels", all(e["levels"] == 2 for e in events)),
            ("mass", mass < 1e-12),
            ("p0", p0 < 1e-12),
            ("closure", closure < 1e-12),
            ("kinetic energy", all(abs(k) < 2e-2 for k in kinetic)),
            ("isentrope", abs(tdc) < 3e-3),
            ("start pressure", abs(end) < 2e-4),
            ("piston is a wall in the books", through < 1e-9),
        ])
        (WORK / "layer_events.json").write_text(json.dumps({"p0_end": s["density"]["p0"]}))
        return ok, (
            f"5 events: mass {mass:.0e}, p0 {p0:.0e} per event, kinetic energy "
            + ", ".join(f"{100.0 * k:+.2f}" for k in kinetic)
            + f" %; p0 at 360 deg {100.0 * tdc:+.3f} % off the isentrope, {100.0 * end:+.4f} % at the end{missed}"
        )

    return judge


def on_one_mesh(out_dir):
    def judge(status, out, err):
        s = flow_result(out_dir, status, err)
        events = s["transient"]["mesh_motion"].get("events", [])
        tdc = at_top_dead_centre(out_dir) / (P_START * 10.0**GAMMA) - 1.0
        end = s["density"]["p0"]
        with_events = json.loads((WORK / "layer_events.json").read_text())["p0_end"]
        gap = abs(with_events / end - 1.0)
        ok, missed = all_of([
            ("no event", not events),
            ("isentrope", abs(tdc) < 3e-3),
            ("p0 of both runs", gap < 5e-5),
        ])
        return ok, (
            f"p0 at 360 deg {100.0 * tdc:+.3f} % off the isentrope; at the end {end:.3f} Pa, "
            f"the run with events {gap:.0e} from it{missed}"
        )

    return judge


def picture_run(out_dir):
    def judge(status, out, err):
        s = flow_result(out_dir, status, err)
        events = s["transient"]["mesh_motion"]["events"]
        t = s["scalars"][0]
        mass = max(abs(e["mass"][1] / e["mass"][0] - 1.0) for e in events)
        ok, missed = all_of([
            ("the five events", [e["event"] for e in events] == EVENTS),
            ("mass", mass < 1e-12),
        ])
        cells = "/".join(str(e["cells_from"]) for e in events[:3])
        return ok, (
            f"{cells} cells, warm core {t['max'] - t['min']:.1f} K above {t['min']:.1f} K at the end "
            f"(30 K at the start), mass {mass:.0e} per event{missed}"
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
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:  # a run of chosen steps keeps the results of the others
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(
        f"Engine epoch hand-over check (step 32, stage EN1). Logs and results: {shown(WORK)}/. "
        "About three minutes after the build.\n"
    )
    unit = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--"]
    module = "engine_bundle::with_meshes::"
    shown_test = ["--exact", "--nocapture"]

    def out(name):
        return str(WORK / name)

    layers = ["--layers", "4,7,12", "--keep", "2", "--period", "360"]
    fine = ["--cells", "24,16,16", "--layers", "8,14,24", "--keep", "4", "--period", "360"]
    warm = "energy.initial=\"300 + 30*exp(-((x-0.055)^2 + (y-0.043)^2 + (z-0.043)^2)/(2*0.014^2))\""
    frames = f"output.fields_times=[{T_EVENT_2!r},0.0097,0.025,{T_EVENT_0!r},0.0352]"

    def bundle_of(name):
        return f'mesh_motion.bundle="{WORK / name}"'

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("transfer unit tests", unit + ["handover::"], tests(5))
        step(
            "there and back, three meshes (V2)",
            unit + ["handover::tests::there_and_back_is_conservative_and_of_second_order"] + shown_test,
            one_test(there_and_back),
        )
        step("diagnostic table tests", unit + ["diag::"], tests(3))
        step("engine bundle tests", flow + ["engine_bundle::"], tests(13))
        step(
            "damaged transfer and bundle files",
            flow + ["broken_inputs::transfer_file", "broken_inputs::motion_bundle"],
            tests(2),
        )
        step(
            "uniform stream, two events (V1)",
            flow + [module + "a_uniform_stream_passes_layer_events_unchanged"] + shown_test,
            one_test(stream("largest deviation from the stream")),
        )
        step(
            "the same stream on two ranks",
            flow + [module + "layer_events_on_two_ranks_are_those_of_one_rank"] + shown_test,
            one_test(stream("two ranks: deviation from the stream")),
        )
        step(
            "restart from a file, next event",
            flow + [module + "a_restart_from_a_file_passes_the_next_event"] + shown_test,
            one_test(restarted),
        )
        step(
            "example bundle with layer events",
            [FOEHN, "motion", "example", out("bundle"), "--cells", "12,6,6"] + layers + ["--json"],
            bundle_written(11),
            fresh=["bundle"],
        )
        step(
            "replay of the example bundle",
            [FOEHN, "motion", "replay", out("bundle"), "--out", out("replay"), "--json"],
            replayed,
            needs=["bundle"],
        )
        step(
            "replay of the committed bundle",
            [FOEHN, "motion", "replay", COMMITTED, "--out", out("replay_committed"), "--json"],
            replayed,
        )
        step(
            "piston through five events (V3)",
            [FOEHN, "flow", CASE, "--out", out("layer_events")],
            through_events(out("layer_events")),
        )
        step(
            "the same piston on one mesh",
            [
                [FOEHN, "motion", "example", out("bundle_one_mesh"), "--cells", "12,6,6", "--period", "360"],
                [FOEHN, "flow", CASE, "--out", out("one_mesh"), "--set", bundle_of("bundle_one_mesh")],
            ],
            on_one_mesh(out("one_mesh")),
            fresh=["bundle_one_mesh"],
            needs=["layer_events.json"],
        )
        step(
            "run for the picture, finer mesh",
            [
                [FOEHN, "motion", "example", out("bundle_fine")] + fine,
                [FOEHN, "flow", CASE, "--out", out("fine"), "--set", bundle_of("bundle_fine"), "--set", warm,
                 "--set", frames],
            ],
            picture_run(out("fine")),
            fresh=["bundle_fine"],
        )
        step(
            "picture of the hand-over",
            [sys.executable, "-m", "tools.plot.engine_epoch_handover", out("pictures"), out("fine"),
             out("layer_events"), out("one_mesh")],
            pictures(["engine_handover_events.png"]),
            needs=["fine", "layer_events", "one_mesh"],
        )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
