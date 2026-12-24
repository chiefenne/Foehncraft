"""One command that checks the finned tube in a heated gap (stage F0 of the
topology plan) on this machine.

    pip install gmsh shapely numpy
    python3 tools/check/finned_tube_gap.py [--profile ci] [--study DIR] [--only STEP ...]

It builds foehn, makes the meshes with examples/meshes/finned_tube_gap.py,
runs the start or the first steps of the four cases and prints one line per
step: PASS or FAIL and the numbers that matter. The output of each step is
kept in target/finned-tube-check/. `--only row laminar` runs these steps
again on what is there. The last line says whether every step
passed; the exit status is 0 only then. About 4 minutes on 4 cores after
the build.

    meshes            straight and branched fins carry the same aluminium,
                      1 %; every zone has cells
    steady start      no divergence, the mass flow is held (1e-9), what
                      leaves the plate downwards reaches the coolant (2 %)
    time-resolved     50 steps from the steady fields: the heat balance
                      closes in every step to 1e-5 of the largest flow
    radiation         the same with radiation between plate, fins and wall
    laminar           50 steps from rest at 0.1 m/s, the same balance
    row               a row of four units with inlet and outlet, the steady
                      start: every tube takes heat
    tests             the solver tests of the feature: a blocked periodic
                      unit driven by its mass flow, a schedule in a case with
                      a heated solid, the heat of the walls in heat.csv

The averages of the gallery entry need the whole study (about 3 hours on 4
cores, examples/studies/finned_tube_gap.py OUT). `--study OUT` checks its
results.json: the drift of every average below 2 % of the heat of the
plate, more heat captured with fins than without, and more with a higher
speed; the pictures are drawn from it.
"""

import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "finned-tube-check"
CASES = REPO / "examples" / "cases" / "flow"
TOTAL = 800.0 * 0.160 * 0.010      # W, the heat of the plate of one unit

TESTS = ["a_ribbed_module_is_driven_by_its_mass_flow", "a_schedule_runs_with_a_heated_solid", "heated_wall_switched_on"]

results = []


def step(name, action):
    start = time.time()
    try:
        ok, note = action()
    except (OSError, KeyError, ValueError, IndexError, subprocess.SubprocessError) as e:
        ok, note = False, f"{type(e).__name__}: {e}"
    results.append((name, ok))
    if not ok:
        note += f" (logs in {WORK})"
    print(f"{'PASS' if ok else 'FAIL'}  {name:18s} {note}  [{time.time() - start:.0f} s]", flush=True)


def command(name, args):
    done = subprocess.run([str(a) for a in args], cwd=REPO, capture_output=True, text=True, check=False)
    (WORK / f"{name}.log").write_text(done.stdout + done.stderr, encoding="utf-8")
    return done


def flow(foehn, name, case, mesh, *sets, restart=None):
    """Runs a case and returns its flow.json; the cases may end unconverged."""
    out = WORK / name
    args = [foehn, "flow", CASES / f"{case}.toml", "--out", out, "--set", f'mesh.file="{WORK / mesh}.msh"']
    for s in sets:
        args += ["--set", s]
    if restart:
        args += ["--restart", WORK / restart / "restart.h5"]
    (out / "flow.json").unlink(missing_ok=True)
    done = command(name, args)
    if done.returncode != 0 or not (out / "flow.json").exists():
        lines = [x for x in (done.stdout + done.stderr).splitlines() if "Error" in x or "FAILED" in x]
        raise ValueError(f"exit {done.returncode}, {lines[0].strip() if lines else 'see the log'}")
    return json.loads((out / "flow.json").read_text(encoding="utf-8"))["solves"][-1]


def heat(solve):
    return {b["boundary"]: b.get("heat_flow") for b in solve["scalars"][0]["boundaries"]}


def balance_of_steps(name, steps):
    with open(WORK / name / "heat.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(x for x in f if not x.startswith("#")))[-steps:]
    worst = max(abs(float(r["relative"])) for r in rows)
    last = rows[-1]
    note = (f"{len(rows)} steps, heat balance {worst:.1e} (1e-5), coolant {-float(last['coolant_heat']) / TOTAL:.3f} "
            "of the heat")
    return len(rows) == steps and worst < 1e-5, note


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--profile", default="release")
    ap.add_argument("--study", type=Path)
    ap.add_argument("--only", nargs="*", default=[], metavar="STEP")
    a = ap.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = TARGET / a.profile / ("foehn.exe" if os.name == "nt" else "foehn")

    def build():
        done = command("build", ["cargo", "build", "--profile", a.profile, "-p", "foehncraft-cli"])
        return done.returncode == 0, "cargo build"

    def meshes():
        mesher, info = REPO / "examples" / "meshes" / "finned_tube_gap.py", {}
        for fins in ("straight", "branched"):
            done = command(f"mesh-{fins}", [sys.executable, mesher, "--fins", fins, "--out", WORK / f"{fins}.msh"])
            info[fins] = json.loads(done.stdout.strip().splitlines()[-1])
        command("mesh-row", [sys.executable, mesher, "--fins", "branched", "--units", 4, "--inlet", 0.16,
                             "--outlet", 0.32, "--size", 4e-3, "--edge", 1e-3, "--wall", 2e-4, "--layers", 10, "--out", WORK / "row.msh"])
        kg = [info[f]["aluminium_kg_per_m"] for f in info]
        cells = [info[f]["cells_total"] for f in info]
        ok = abs(kg[0] / kg[1] - 1) < 0.01 and all(n > 0 for f in info for n in info[f]["cells"].values())
        return ok and (WORK / "row.msh").exists(), f"{cells} cells, {kg} kg/m of aluminium"

    def start():
        s = flow(foehn, "start", "finned_tube_gap", "straight")
        h, m = heat(s), s["periodic"][0]["mass_flow"]
        down, cool = 1 + h["glass_top"] / TOTAL, -h["coolant"] / TOTAL
        ok = abs(m / 8.825e-4 - 1) < 1e-9 and abs(down - cool) < 0.02 and 0 < cool < 1
        return ok, f"{s['iterations']} iterations, plate gives {down:.3f}, coolant takes {cool:.3f} of the heat"

    def unsteady():
        flow(foehn, "unsteady", "finned_tube_gap_unsteady", "straight", "time.end_time=0.1", restart="start")
        return balance_of_steps("unsteady", 50)

    def radiation():
        flow(foehn, "radiation", "finned_tube_gap_unsteady", "straight", "time.end_time=0.1",
             'radiation.regions=["fluid"]', "radiation.interval=20", "radiation.emissivity={floor=0.9}",
             "materials.plate-glass.emissivity=0.9", "materials.tube-copper.emissivity=0.9",
             "materials.fin-aluminium.emissivity=0.9", restart="start")
        return balance_of_steps("radiation", 50)

    def laminar():
        flow(foehn, "laminar", "finned_tube_gap_laminar", "branched", "time.end_time=0.5")
        return balance_of_steps("laminar", 50)

    def row():
        s = flow(foehn, "row", "finned_tube_gap_row", "row", "solver.max_iterations=300")
        e = s["scalars"][0]["energy"]
        cool = [-heat(s)[f"coolant_{i}"] / TOTAL for i in (1, 2, 3, 4)]
        return min(cool) > 0, f"heat balance {e['relative']:.1e}, the tubes take " + ", ".join(f"{c:.3f}" for c in cool)

    def study():
        r = json.loads((a.study / "results.json").read_text(encoding="utf-8"))
        drift = max(abs(x["drift"]) for x in r.values() if "drift" in x)
        more = all(r[f"{d}-{u}"]["share"] > r[f"bare-{u}"]["share"] for d in ("straight", "branched") for u in (0.1, 1, 2))
        faster = all(r[f"{d}-0.1"]["share"] < r[f"{d}-1"]["share"] < r[f"{d}-2"]["share"] for d in ("bare", "straight", "branched"))
        return drift < 0.02 and more and faster, f"{len(r)} averages, largest drift {drift:.3f} (0.02)"

    def tests():
        done = command("tests", ["cargo", "test", "--profile", a.profile, "-p", "foehncraft-flow", "--test", "flow",
                                 "--test", "flow2", "--", *TESTS])
        counts = [re.findall(r"(\d+) (passed|failed)", x) for x in done.stdout.splitlines() if x.startswith("test result")]
        passed, bad = (sum(int(n) for c in counts for n, k in c if k == word) for word in ("passed", "failed"))
        return done.returncode == 0 and passed == len(TESTS), f"{passed} passed, {bad} failed"

    def pictures():
        done = command("pictures", [sys.executable, "-m", "tools.plot.finned_tube_gap", WORK, a.study.resolve()])
        drawn = list(WORK.glob("finned_tube_gap_*.png"))
        return done.returncode == 0 and len(drawn) == 3, f"{len(drawn)} of 3 pictures"

    steps = {"build": build, "meshes": meshes, "steady start": start, "time-resolved": unsteady,
             "radiation": radiation, "laminar": laminar, "row": row, "tests": tests}
    if a.study:
        steps |= {"study averages": study, "pictures": pictures}
    unknown = [n for n in a.only if n not in steps]
    if unknown:
        ap.error(f"no step {unknown[0]!r}; the steps are: {', '.join(steps)}")
    for name, action in steps.items():
        if not a.only or name in a.only:
            step(name, action)
    failed = [n for n, ok in results if not ok]
    print(f"ALL {len(results)} STEPS PASSED" if not failed
          else f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
