"""One command that checks the engine flows against measurements (step 32,
stage EN4) on this machine: the tumbling vortex of a square compression
machine (case V4) and the jet around a fixed open valve (case V5).

    python3 tools/check/engine_measurements.py

It builds foehn, runs the tests of the two example chambers, writes their
moving meshes and replays them. It runs the first revolution of the
compression machine (does the vortex form, break down, and is the mass kept?)
and the first 36 degrees of the cylinder with the fixed valve, and holds the
jet there against the measured velocity profiles. It prints one line per
step: PASS or FAIL and the numbers that matter. The whole output of a step is
kept in target/engine-measurements-check/NN-step.log, runs and pictures below
the same folder. The exit status is 0 only when every step passed. It writes
only below target/.

`--full` makes the runs of the gallery instead (hours): six cycles of the
machine for the centre of the averaged vortex, four of the cylinder for the
averaged velocity profiles. The first cycle of both starts from still air and
is left out.

Needs Python 3 and cargo; the comparisons and the pictures also need `pip
install matplotlib h5py numpy`. `--profile ci` takes the build profile of the
CI in place of the release build; `--only WORDS` runs the build and then only
the steps whose name contains one of the words (separated by commas);
`--fine` adds the runs on the finer meshes.

The bounds: the vortex centre of the averaged field may be off by 15 mm on
average over a stroke, in a chamber of 100 mm. The runs of the gallery are 10
to 11 mm off; the centres of single cycles scatter by 4 to 20 mm, so another
average of five cycles may lie several millimetres elsewhere. The mean
velocity around the valve may be off by 1.5 and the fluctuation by
1.0 of the mean piston speed on average over the profiles, with a jet of 8.7.
The run of the gallery is 1.0 and 0.6 off, its single cycles up to 1.2 in the
mean; the first cycle, with the jet on the wrong side, is more than 4 off.
"""

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import engine_epoch_handover as steps
from tools.check.engine_epoch_handover import TARGET, all_of, built, flow_result, shown, step, tests
from tools.check.engine_valve_closure import table

WORK = TARGET / "engine-measurements-check"
steps.WORK = WORK
CHAMBER_CASE = "examples/cases/flow/engine_square_chamber.toml"
VALVE_CASE = "examples/cases/flow/engine_fixed_valve.toml"
CHAMBER = ["--bore", "0.1", "--stroke", "0.075", "--rod", "0.3", "--compression-ratio", "4"]
CHAMBER_MESHES = {
    "coarse": ["--layers", "6,10,16", "--gate", "{}"],
    "fine": ["--layers", "12,20,32", "--gate", json.dumps({"channel_rows": 4, "cell": 0.0033, "growth": 1.12})],
}
VALVE = ["--bore", "0.075", "--stroke", "0.06", "--rod", "1000", "--compression-ratio", "3", "--period", "360",
         "--keep", "12"]
VALVE_MESHES = {
    "valve": ["--layers", "12,20,32", "--fixed-valve", "{}"],
    "valve_fine": ["--layers", "20,34,54", "--fixed-valve", json.dumps({"around": 64, "gap_cells": 6, "cell": 0.0013})],
}
# (mean, fluctuation), over the mean piston speed
VALVE_BOUNDS = (1.5, 1.0)
FIRST = 36.0
GAMMA_AIR = 1005.0 / (1005.0 - 8.314462618 / 0.0289647)


def replayed(status, out, err):
    text = out + err
    line = next((x.strip() for x in text.splitlines() if x.startswith("replay passed")), "")
    return status == 0 and bool(line), line or "the replay failed"


def revolution(out_dir):
    """The events change no mass; the closed cylinder keeps its mass."""

    def judge(status, out, err):
        flow_result(out_dir, status, err)
        with open(Path(out_dir) / "events.csv") as f:
            rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
        change = max(abs(float(e["mass_after"]) / float(e["mass_before"]) - 1.0) for e in rows)
        t = table(Path(out_dir) / "engine.csv")
        shut = [i for i, a in enumerate(t["crank_angle"]) if a > 180.5]
        mass = [t["mass"][i] for i in shut]
        leak = max(mass) / min(mass) - 1.0
        tumble = [abs(x) for x in t["tumble_ratio"]]
        top = max(range(len(tumble)), key=tumble.__getitem__)
        p = t["pressure"]
        ideal = p[shut[0]] * (t["volume"][shut[0]] / t["volume"][-1]) ** GAMMA_AIR
        ok, missed = all_of([
            ("events", len(rows) >= 5),
            ("mass at the events", change < 1e-13),
            ("mass of the closed cylinder", leak < 1e-12),
            ("tumble", 2.0 < tumble[top] < 6.0),
            ("breakdown", tumble[-1] < 0.6 * tumble[top]),
            # (the walls take heat, so the pressure stays below the isentrope)
            ("pressure at the top", 0.85 * ideal < p[-1] < ideal),
        ])
        return ok, (f"{len(rows)} events, mass to {change:.0e}, closed cylinder to {leak:.0e}; tumble ratio "
                    f"{tumble[top]:.1f} at {t['crank_angle'][top]:.0f} deg, {tumble[-1]:.1f} at the top; "
                    f"{p[-1] / 1e5:.2f} bar ({100.0 * p[-1] / ideal:.0f} % of the isentrope){missed}")

    return judge


def vortex(runs):
    """The pictures, and the distance of the vortex centre from the measured
    one in the field averaged over the cycles."""

    def judge(status, out, err):
        if status != 0:
            return False, (err.strip().splitlines() or ["no output"])[-1]
        from tools.plot.engine_square_chamber import path_of

        texts, checks = [], []
        for run in runs:
            rows = path_of(str(WORK / run))
            up, down = ([r[5] for r in rows if r[0] == s] for s in (1, -1))
            up, down = sum(up) / len(up), sum(down) / len(down)
            checks += [(f"{run}: intake", up < 15.0), (f"{run}: compression", down < 15.0)]
            texts.append(f"{run}: {up:.0f} mm off in the intake, {down:.0f} mm in the compression (chamber 100 mm)")
        ok, missed = all_of(checks)
        return ok, "; ".join(texts) + missed

    return judge


def first_jet(out_dir):
    """The mean velocity at 36 degrees against the measurement."""

    def judge(status, out, err):
        flow_result(out_dir, status, err)
        from tools.plot.engine_fixed_valve import distance

        off = [distance(str(out_dir), 36, d, "mean") for d in (10, 20, 30)]
        ok, missed = all_of([(f"{d} mm", o[0] < 0.15 * off[0][1]) for d, o in zip((10, 20, 30), off)])
        return ok, ("mean velocity " + ", ".join(f"{o[0]:.2f}" for o in off)
                    + f" of the mean piston speed off, 10, 20 and 30 mm below the head (jet: {off[0][1]:.1f}){missed}")

    return judge


def kept(out_dir):
    """The run ends, and its events change no mass."""

    def judge(status, out, err):
        flow_result(out_dir, status, err)
        with open(Path(out_dir) / "events.csv") as f:
            rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
        change = max(abs(float(e["mass_after"]) / float(e["mass_before"]) - 1.0) for e in rows)
        angle = table(Path(out_dir) / "engine.csv")["crank_angle"][-1]
        ok, missed = all_of([("events", len(rows) >= 15), ("mass at the events", change < 1e-13)])
        return ok, f"{len(rows)} events, mass to {change:.0e}, {angle:.0f} degrees{missed}"

    return judge


def velocity(runs):
    """The pictures, and the distance of the profiles from the measurement."""

    def judge(status, out, err):
        if status != 0:
            return False, (err.strip().splitlines() or ["no output"])[-1]
        from tools.plot.engine_fixed_valve import MEASURED, distance

        texts, checks = [], []
        for run in runs:
            off = {q: [] for q in ("mean", "rms")}
            for angle, depth, q in MEASURED:
                off[q].append(distance(str(WORK / run), angle, depth, q)[0])
            mean, rms = (sum(off[q]) / len(off[q]) for q in ("mean", "rms"))
            checks += [(f"{run}: mean", mean < VALVE_BOUNDS[0]), (f"{run}: fluctuation", rms < VALVE_BOUNDS[1])]
            texts.append(f"{run}: mean velocity {mean:.2f}, fluctuation {rms:.2f} of the mean piston speed off "
                         "(jet: 8.7)")
        ok, missed = all_of(checks)
        return ok, "; ".join(texts) + missed

    return judge


def bundle_written(epochs):
    """The files of a bundle with `epochs` meshes: a transfer for every change
    of mesh, the last one back to the first mesh."""
    def judge(status, out, err):
        names = [Path(f).name for f in json.loads(out)["files"]]
        meshes, transfers = (sum(n.startswith(w) for n in names) for w in ("epoch_", "transfer_"))
        return (status == 0 and meshes == transfers == epochs,
                f"{meshes} epoch meshes, {transfers} transfer files, {epochs} of each expected")
    return judge


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        steps.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    fine = "--fine" in sys.argv
    foehn = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Engine flows against measurements (step 32, stage EN4). Logs and results: {shown(WORK)}/.\n")
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--"]

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the two chambers", flow + ["with_a_gate", "a_gate_that", "a_fixed_valve"], tests(4))
        full = "--full" in sys.argv
        for case, chamber, epochs, meshes, quick, whole, tool, judge, name in [
            (CHAMBER_CASE, CHAMBER, 11, CHAMBER_MESHES, (360.0, revolution), (3960.0, kept), "engine_square_chamber",
             vortex, "vortex centre against the measurement"),
            (VALVE_CASE, VALVE, 5, VALVE_MESHES, (FIRST, first_jet), (1440.0, kept), "engine_fixed_valve",
             velocity, "velocity profiles against the measurement"),
        ]:
            end, run_judge = whole if full else quick
            used = list(meshes)[: 2 if fine else 1]
            for m in used:
                bundle, run = WORK / f"{m}_bundle", WORK / m
                step(f"moving mesh, {m}", [foehn, "motion", "example", str(bundle), "--json"] + chamber + meshes[m],
                     bundle_written(epochs), fresh=[f"{m}_bundle"])
                step(f"replay, {m}", [foehn, "motion", "replay", str(bundle)], replayed, needs=[f"{m}_bundle"])
                step(f"run, {m}", [foehn, "flow", case, "--out", str(run), "--set", f'mesh_motion.bundle="{bundle}"',
                                   "--set", f"engine.end_angle={end}"],
                     run_judge(run), fresh=[m], needs=[f"{m}_bundle"])
            if full:
                order = used[::-1]
                step(name, [sys.executable, "-m", f"tools.plot.{tool}", str(WORK / "pictures")]
                     + [str(WORK / m) for m in order], judge(order), needs=order)
    failed = [name for name, passed, _ in steps.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(steps.results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(steps.results)} STEPS PASSED" + (" (only the chosen steps)" if steps.only else ""))


if __name__ == "__main__":
    main()
