"""One command that checks the engine frame of a run: the keys and tables in
degrees of crank angle, the numbers of the cylinder, `foehn engine estimate`
and `foehn engine report` (engine stage EN3, step 32), on this machine.

    python3 tools/check/engine_crank_angle.py

It builds foehn, runs the tests of the feature, estimates, runs and reports
two cycles of the example engine, checks the report against the table of the
cylinder with sums of its own, and draws the pictures of the gallery entry.
It prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/engine-crank-check/NN-step.log,
bundles, runs and pictures below the same folder. The exit status is 0 only
when every step passed. It writes only below target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build; `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas).

The numbers are judged against exact results: the crank angle of a row is
that of its time, the mass of a closed cylinder is constant, the exponent of
its compression is the ratio of the specific heats, and the work per cycle
is the sum over the rows of the table.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import engine_epoch_handover as steps
from tools.check.engine_epoch_handover import GAMMA, TARGET, all_of, built, flow_result, last_line, shown, step, tests
from tools.check.engine_valve_closure import FINE, bundle_written, table

WORK = TARGET / "engine-crank-check"
steps.WORK = WORK
CASE = "examples/cases/flow/engine_crank_cycles.toml"
START, SPEED, CYCLE = 180.0, 600.0, 720.0  # degrees, rev/min, degrees
RATE = 6.0 * SPEED  # degrees per second
# the views and the length of the run for the pictures
SHOTS = [90.0, 270.0, 360.0]
PICTURE_CYCLES = 5


def estimated(speed):
    """`engine estimate`: warned below the speed of sound, refused above it."""

    def judge(status, out, err):
        answer = json.loads(out)
        e = answer["estimate"]
        codes = [d["code"] for d in answer["diagnostics"]]
        mach = e["valve_flow"]["peak_mach"]
        refused = mach >= 1.0
        ok, missed = all_of([
            ("exit status", status == (2 if refused else 0)),
            ("ENG002", codes == (["ENG002"] if mach > 0.3 else [])),
            ("steps", e["steps"] == 1440),
            ("events", e["events"] == 4),
            ("Mach number in proportion to the speed", abs(mach / speed - estimated.per_speed) < 1e-9 * mach
             if estimated.per_speed else True),
        ])
        estimated.per_speed = estimated.per_speed or mach / speed
        return ok, (f"{e['steps']} steps, {e['events']} events, Mach {mach:.2f} in the valve at "
                    f"{e['valve_flow']['peak_angle']:.0f} degrees: " + ("refused" if refused else "accepted")
                    + (", ENG002" if codes else "") + missed)

    return judge


estimated.per_speed = None


def ran(out_dir):
    def judge(status, out, err):
        flow_result(out_dir, status, err)
        checked, worst = 0, 0.0
        for name in ("engine.csv", "history.csv", "monitors.csv"):
            path = Path(out_dir) / name
            if name == "monitors.csv" and not path.is_file():
                continue
            t = table(path)
            worst = max([worst] + [abs(a - START - RATE * s) for a, s in zip(t["crank_angle"], t["time"])])
            checked += 1
        t = table(Path(out_dir) / "engine.csv")
        angles = t["crank_angle"]
        ok, missed = all_of([
            ("crank angle of the time", worst < 1e-6),
            ("a row per degree", len(angles) == 1441 and angles[-1] == START + 2 * CYCLE),
            ("tables", checked >= 2),
        ])
        return ok, f"{len(angles)} rows from {angles[0]:.0f} to {angles[-1]:.0f} degrees in {checked} tables{missed}"

    return judge


def reported(out_dir):
    """The report against sums over `engine.csv` made here."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err)
        r = json.loads(out)["report"]
        t = table(Path(out_dir) / "engine.csv")
        a, p, v = t["crank_angle"], t["pressure"], t["volume"]
        dv = [0.0] + [v[i] - v[i - 1] for i in range(1, len(v))]
        # where the valves close or open the cylinder loses or gains the cells
        # at the valve: no work; the piston moves on as in the rows beside
        for i in range(2, len(v) - 1):
            if t["closed"][i] != t["closed"][i - 1]:
                dv[i] = 0.5 * (v[i - 1] - v[i - 2] + v[i + 1] - v[i])
        off = 0.0
        for c in r["cycles"]:
            rows = [i for i in range(1, len(a)) if c["from"] < a[i] <= c["to"]]
            w = sum(0.5 * (p[i] + p[i - 1]) * dv[i] for i in rows)
            off = max(off, abs(c["work"] - w) / abs(w))
        closed = r["closed_periods"]
        # the closed period that starts with a full compression
        n = [x for c in closed for x in (c["compression_exponent"], c["expansion_exponent"]) if x]
        mass = max(c["mass_change"] for c in closed)
        ok, missed = all_of([
            ("two complete cycles", [c["complete"] for c in r["cycles"]] == [True, True]),
            ("four strokes", all(len(c["strokes"]) == 4 for c in r["cycles"])),
            ("work", off < 1e-6),
            ("mass of the closed cylinder", mass < 1e-9),
            ("exponent", bool(n) and all(abs(x / GAMMA - 1.0) < 1e-3 for x in n)),
            ("phase averages", [m["angle"] for m in r["phase_means"]] == [270.0, 360.0, 810.0]
             or sorted(m["angle"] % CYCLE for m in r["phase_means"]) == SHOTS),
        ])
        work = ", ".join(f"{1e3 * c['work']:.2f}" for c in r["cycles"])
        return ok, (f"work {work} mJ per cycle ({off:.0e} off the sum over the rows), exponent "
                    + "/".join(f"{x:.4f}" for x in n[:2]) + f" (exact {GAMMA:.4f}), closed mass to {mass:.0e}, "
                    f"{len(r['phase_means'])} phase averages{missed}")

    return judge


def picture_run(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err)
        r = json.loads((Path(out_dir) / "engine_report.json").read_text())
        done = [c for c in r["cycles"] if c["complete"]]
        ok = len(done) == PICTURE_CYCLES and len(r["phase_means"]) == len(SHOTS)
        q = {s["quantity"]: s for s in r["statistics"]["quantities"]}
        t = q["tumble_at_tdc"]
        return ok, (f"{len(done)} cycles, tumble ratio at the top {t['mean']:+.3f}, deviation {t['deviation']:.3f}, "
                    f"pressure of the last two {100 * r['statistics']['periodicity']:.2f} % apart")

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
    print(f"Engine crank angle check (step 32, stage EN3). Logs and results: {shown(WORK)}/. "
          "About half an hour after the build.\n")
    unit = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]

    def out(name):
        return str(WORK / name)

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("unit tests of tables and reports", unit + ["engine_report::", "csvhead::"], tests(4))
        step("tests of the engine frame", flow + ["engine_cycle::"], tests(7))
        step("estimate at 600 rev/min", [foehn, "engine", "estimate", CASE, "--json"], estimated(600.0))
        step("estimate at 6000 rev/min", [foehn, "engine", "estimate", CASE, "--json", "--set", "engine.speed=6000"],
             estimated(6000.0))
        step("two cycles in degrees", [foehn, "flow", CASE, "--out", out("cycles")], ran(out("cycles")))
        step("report of the two cycles", [foehn, "engine", "report", out("cycles"), "--json"],
             reported(out("cycles")), needs=["cycles"])
        step("bundle for the pictures", [foehn, "motion", "example", out("fine_bundle"), "--json", "--valve",
                                         json.dumps(FINE)], bundle_written, fresh=["fine_bundle"])
        step(f"{PICTURE_CYCLES} cycles for the pictures",
             [
                 [foehn, "flow", CASE, "--out", out("fine"), "--set", f'mesh_motion.bundle="{WORK / "fine_bundle"}"',
                  "--set", f"engine.cycles={PICTURE_CYCLES}", "--set", "engine.step_angle=0.5"],
                 [foehn, "engine", "report", out("fine"), "--from-cycle", "2"],
             ],
             picture_run(out("fine")), needs=["fine_bundle"])
        step("pictures", [sys.executable, "-m", "tools.plot.engine_crank_angle", out("pictures"), out("fine")],
             steps.pictures(["engine_crank_tumble.png", "engine_crank_cycles.png"]), needs=["fine"])
    failed = [name for name, passed, _ in steps.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(steps.results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(steps.results)} STEPS PASSED" + (" (only the chosen steps)" if steps.only else ""))


if __name__ == "__main__":
    main()
