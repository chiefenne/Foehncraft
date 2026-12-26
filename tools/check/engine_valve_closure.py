"""One command that checks valves that close and open in a motion bundle
(engine stage EN2, step 32) on this machine.

    python3 tools/check/engine_valve_closure.py

It builds foehn, runs the tests of the feature, writes and replays the
example bundles with a valve, runs one engine cycle and the valve in a
channel, each also with a gap that stays open, and draws the pictures of
the gallery entry. It prints one line per step: PASS or FAIL and the
numbers that matter. The whole output of a step is kept in
target/engine-valve-check/NN-step.log, bundles, runs and pictures below the
same folder. The exit status is 0 only when every step passed. It writes
only below target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build; `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas).

The numbers are judged against exact results: nothing passes a closed
valve, the mass of a closed cylinder is constant, its pressure follows the
isentrope of its volume, and the film flow of a narrow gap is that of
lubrication theory.
"""

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import engine_epoch_handover as steps
from tools.check.engine_epoch_handover import GAMMA, REPO, TARGET, all_of, built, flow_result, shown, step, tests

WORK = TARGET / "engine-valve-check"
steps.WORK = WORK
CYCLE = "examples/cases/flow/engine_valve_cycle.toml"
CHANNEL = "examples/cases/flow/engine_valve_channel.toml"
P_OP = 101_325.0
# the committed bundles and the ones for the pictures
COARSE = {"cell": 0.003, "gap_cells": 2, "chamber_cells": 16}
FINE = {"cell": 0.0015, "gap_cells": 3, "chamber_cells": 32}
# the example valve (foehncraft_flow::valve_example): the smallest lift,
# the length of the seat and the depth of the slab (m)
GAP, SEAT, DEPTH = 0.0005, 0.004, 0.01
# the views of the pictures (tools/plot/engine_valve_closure.py)
CLOSES, OPENS = 200.0, 540.0
# crank angle of the views and what the panel says; the valve is closed
# from 200 to 540 degrees
CYCLE_START, CYCLE_RATE = 180.0, 7200.0  # degrees, degrees per second
CYCLE_SHOTS = [(300.0, "compression, valve closed"), (360.0, "top dead centre, valve closed"),
               (630.0, "exhaust stroke"), (810.0, "intake stroke")]
CHANNEL_START, CHANNEL_RATE = 0.0, 360.0
CHANNEL_SHOTS = [(120.0, "valve closing"), (210.0, "10° after the closing"),
                 (600.0, "valve opening"), (720.0, "valve open")]


def times(shots, start, rate):
    """`output.fields_times` of the views."""
    return [(a - start) / rate for a, _ in shots]


def table(path):
    """The columns of a csv file of a run."""
    with open(path) as f:
        rows = list(csv.reader(line for line in f if not line.startswith("#")))
    return {k: [float(r[i]) for r in rows[1:]] for i, k in enumerate(rows[0])}


def leaking_case(case, bundle, to):
    """A copy of a case file for a bundle whose gap stays open: without the
    conditions of the seal and without a closed volume."""
    keep, skip = [], False
    for line in (REPO / case).read_text().splitlines():
        if line.startswith("["):
            skip = line.startswith("[boundary.seat_")
        if line.startswith("bundle = "):
            line = f"bundle = {json.dumps(str(bundle))}"
        if not skip and not line.startswith("thermodynamic_pressure"):
            keep.append(line)
    Path(to).write_text("\n".join(keep) + "\n")
    return str(to)


def bundle_written(status, out, err):
    files = json.loads(out)["files"]
    ok = status == 0 and len(files) in (2, 5)
    return ok, f"{sum('epoch_' in f for f in files)} epoch meshes, {sum('transfer_' in f for f in files)} transfer files"


def replayed(status, out, err):
    # two reports, one per bundle
    decoder, answers = json.JSONDecoder(), []
    text = out.strip()
    while text:
        answer, end = decoder.raw_decode(text)
        answers.append(answer)
        text = text[end:].strip()
    checks = [c for a in answers for c in a["report"]["checks"]]
    failed = [c["name"] for c in checks if not c["passed"]]
    regions = sum(c["count"] for c in checks if c["name"] == "seal_regions")
    ok = status == 0 and not failed and len(checks) == 28 and regions == 4
    return ok, (f"{len(checks) - len(failed)} of {len(checks)} checks on {len(answers)} bundles, "
                f"the regions of {regions} events" + ("" if not failed else "; FAILED: " + ", ".join(failed)))


def events_of(solve):
    return solve["transient"]["mesh_motion"].get("events", [])


def cycle(out_dir):
    def judge(status, out, err):
        s = flow_result(out_dir, status, err)
        close, opening = events_of(s)
        h = table(Path(out_dir) / "history.csv")
        start = close["regions_after"][1]
        end = opening["regions_before"][1]
        at = h["volume"][h["step"].index(close["step"])]
        rows = range(h["step"].index(close["step"] + 1), h["step"].index(opening["step"]) + 1)
        off = max(
            abs(h["p0_cylinder"][k] / (P_OP * (start["volume"] / (start["volume"] + h["volume"][k] - at)) ** GAMMA) - 1.0)
            for k in rows
        )
        mass = abs(end["mass"] / start["mass"] - 1.0)
        ok, missed = all_of([
            ("two events", [close["seals_closed"], opening["seals_opened"]] == [["seat"], ["seat"]]),
            ("mass of the closed cylinder", mass < 1e-13),
            ("isentrope", off < 1e-3),
            ("port at the ambient", all(p == P_OP for p in h["p0_port"])),
        ])
        return ok, (f"{max(h['p0_cylinder']) / 1e5:.2f} bar at the top, at most {100.0 * off:.3f} % off the isentrope, "
                    f"mass of the closed cylinder {mass:.0e}, {100.0 * opening['pressure_jump']:.1f} % equalised at the opening{missed}")

    return judge


def cycle_leaking(out_dir):
    def judge(status, out, err):
        s = flow_result(out_dir, status, err)
        h = table(Path(out_dir) / "history.csv")
        left = min(h["mass"]) / h["mass"][0]
        ok, missed = all_of([("no event with a seal", not any(e.get("seals_closed") for e in events_of(s))),
                             ("the gas leaves", left < 0.5)])
        return ok, f"no compression: {100.0 * left:.0f} % of the gas is left at the top dead centre{missed}"

    return judge


def channel(out_dir):
    def judge(status, out, err):
        flow_result(out_dir, status, err)
        m = table(Path(out_dir) / "monitors.csv")
        closed = [k for k, n in enumerate(m["step"]) if 101 <= n <= 270]
        largest = max(m["outflow"])
        leak = max(max(abs(m["outflow"][k]), abs(m["inflow"][k])) for k in closed)
        balance = max(abs(a + b) for a, b in zip(m["inflow"], m["outflow"]))
        ok, missed = all_of([
            ("no leak", leak < 1e-13 * largest),
            ("in is out", balance < 1e-12 * largest),
            ("the flow comes back", m["outflow"][-1] > 0.5 * largest),
        ])
        return ok, f"{largest:.1e} kg/s open, {leak:.0e} kg/s closed, in minus out {balance:.0e} kg/s{missed}"

    return judge


def channel_leaking(out_dir):
    def judge(status, out, err):
        flow_result(out_dir, status, err)
        m = table(Path(out_dir) / "monitors.csv")
        # half way through the time at rest, 370 degrees
        q = m["outflow"][m["step"].index(185)]
        # two films of the height GAP under the total pressure of 0.3 Pa
        film = 2.0 * GAP**3 * DEPTH * 0.3 / (12.0 * 1.0e-4 * SEAT)
        ok, missed = all_of([("film flow", 0.7 < q / film < 1.05)])
        return ok, f"{q:.2e} kg/s pass the gap of 0.5 mm, {q / film:.2f} of the film flow of lubrication theory{missed}"

    return judge


def ran(names):
    def judge(status, out, err):
        cells = [events_of(flow_result(WORK / n, status, err))[0]["cells_to"] for n in names]
        return True, "/".join(str(c) for c in cells) + " cells"

    return judge


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        steps.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Engine valve closure check (step 32, stage EN2). Logs and results: {shown(WORK)}/. "
          "About three minutes after the build.\n")
    unit = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--"]

    def out(name):
        return str(WORK / name)

    def example(name, **keys):
        return [foehn, "motion", "example", out(name), "--json", "--valve", json.dumps(keys)]

    def bundle(name):
        return ["--set", f'mesh_motion.bundle="{WORK / name}"']

    def frames(shots, start, rate):
        return ["--set", f"output.fields_times={times(shots, start, rate)}"]

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("unit tests of seals and bundles", unit + ["seals::", "bundle::"], tests(12))
        step("tests with a closing valve", flow + ["engine_bundle::", "valve"], tests(17))
        step("replay of the committed bundles",
             [[foehn, "motion", "replay", f"examples/bundles/{b}", "--out", out(f"replay_{b}"), "--json"]
              for b in ("piston_valve", "channel_valve")], replayed)
        step("engine cycle, valve closes", [foehn, "flow", CYCLE, "--out", out("cycle")], cycle(out("cycle")))
        step("channel, valve closes", [foehn, "flow", CHANNEL, "--out", out("channel")], channel(out("channel")))
        step("bundle of the engine, gap stays open", example("cycle_gap", seals=False, **COARSE), bundle_written,
             fresh=["cycle_gap"])
        step("engine cycle, gap stays open",
             [foehn, "flow", leaking_case(CYCLE, WORK / "cycle_gap", WORK / "cycle_leaking.toml"),
              "--out", out("cycle_leaking")],
             cycle_leaking(out("cycle_leaking")), needs=["cycle_gap"])
        step("bundle of the channel, gap stays open", example("channel_gap", seals=False, channel=True, **COARSE),
             bundle_written, fresh=["channel_gap"])
        step("channel, gap stays open",
             [foehn, "flow", leaking_case(CHANNEL, WORK / "channel_gap", WORK / "channel_leaking.toml"),
              "--out", out("channel_leaking")],
             channel_leaking(out("channel_leaking")), needs=["channel_gap"])
        step("runs for the pictures, finer meshes",
             [
                 example("cycle_fine_bundle", **FINE),
                 example("channel_fine_bundle", channel=True, **FINE),
                 [foehn, "flow", CYCLE, "--out", out("cycle_fine")] + bundle("cycle_fine_bundle")
                 + frames(CYCLE_SHOTS, CYCLE_START, CYCLE_RATE),
                 [foehn, "flow", CHANNEL, "--out", out("channel_fine")] + bundle("channel_fine_bundle")
                 + frames(CHANNEL_SHOTS, CHANNEL_START, CHANNEL_RATE),
             ],
             ran(["cycle_fine", "channel_fine"]), fresh=["cycle_fine_bundle", "channel_fine_bundle"])
        runs = ["cycle", "cycle_leaking", "cycle_fine", "channel", "channel_leaking", "channel_fine"]
        step("pictures",
             [sys.executable, "-m", "tools.plot.engine_valve_closure", out("pictures")] + [out(r) for r in runs],
             steps.pictures(["engine_valve_cycle.png", "engine_valve_channel.png"]), needs=runs)
    failed = [name for name, passed, _ in steps.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(steps.results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(steps.results)} STEPS PASSED" + (" (only the chosen steps)" if steps.only else ""))


if __name__ == "__main__":
    main()
