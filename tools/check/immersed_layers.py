"""One command that checks boundary-fitted layers on immersed bodies (L13
stage 3, D230 to D232) on this machine.

    python3 tools/check/immersed_layers.py

It builds foehn, runs the tests of the mesh builder, and runs cases of
galleries 639, 640 and 643 against what is known about them: Taylor-Couette
flow (exact solution), Stokes flow through an array of spheres (series), the
cylinder at Re 20 (published range), a turbulent plate (the correlation of
White and the scatter from face to face), a heated cylinder and a hot block in
contact with cold water (exact solutions, layers around and inside a solid
region), and an airfoil whose first layer height is found from y+ (about seven
minutes; the other cases take two together). One line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/immersed-layers-check/. The last line says whether every step passed;
the exit status is 0 only then. It writes only below target/. Needs Python 3
and cargo. The tests of the flow crate (long to build) run with
--flow-tests; --only WORDS runs again the steps whose name holds one of the
words.
"""

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "immersed-layers-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASES = REPO / "examples" / "cases" / "flow"

results = []
only = []


def step(name, command, judge):
    """Run a command, let `judge(status, stdout)` say (passed, note), print one line."""
    if only and not any(word.lower() in name.lower() for word in only):
        return True
    number = len(results) + 1
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(
        "$ " + " ".join(command) + f"\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n"
    )
    try:
        passed, note = judge(done.returncode, done.stdout)
    except (KeyError, IndexError, TypeError, ValueError, OSError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    tail = "" if passed else f"   -> {log}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<30} {note}  [{time.time() - start:.0f} s]{tail}", flush=True)
    return passed


def built(status, _):
    return status == 0, "foehn built" if status == 0 else f"exit status {status}"


def tests(least):
    def judge(status, out):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"(\d+) failed", out))
        return status == 0 and passed >= least, f"{passed} passed, {failed} failed (at least {least} expected)"

    return judge


def case(name, judge, *settings):
    """The command of a case and a judge that gets its solves and its directory."""
    out = WORK / name

    def judged(status, _):
        if status != 0:
            return False, f"exit status {status}"
        with open(out / "result.json", encoding="utf-8") as f:
            return judge(json.load(f)["solves"], out)

    sets = [part for setting in settings for part in ("--set", setting)]
    return [FOEHN, "flow", str(CASES / f"{name}.toml"), "--out", str(out), "--set", "output.vtkhdf=false", *sets], judged


def wall(solve, name):
    return next(b for b in solve["boundaries"] if b["name"] == name)


def taylor_couette(solves, _):
    errors = [s["errors"]["l2"] for s in solves]
    torque = [-wall(s, "inner")["torque"] / 2.094395e-6 - 1.0 for s in solves]
    order = math.log(errors[0] / errors[1]) / math.log(2.0)
    ok = errors[1] < 1e-3 and order > 1.6 and max(map(abs, torque)) < 0.01
    shown = ", ".join(f"{100 * t:+.2f} %" for t in torque)
    return ok, f"velocity error {errors[0]:.2e}, {errors[1]:.2e} (order {order:.2f}), torque {shown} from exact"


def sphere_array(solves, _):
    speed = solves[0]["periodic"][0]["mass_flow"]
    off = 1.0 / (6.0 * math.pi * 0.2 * speed) / 2.1518 - 1.0
    return solves[0]["converged"] and abs(off) < 0.03, f"drag {100 * off:+.1f} % from the series (cut: -9.0 %)"


def cylinder(solves, _):
    values = {v["range"]["name"]: v for v in solves[0]["benchmark"]["values"]}
    drag, lift = values["C_D"], values["C_L"]
    ok = solves[0]["converged"] and max(abs(drag["deviation"]), abs(lift["deviation"])) < 0.02
    return ok, f"C_D {drag['value']:.3f} (5.57 to 5.59), C_L {lift['value']:.5f} (0.0104 to 0.0110)"


def plate(_, out):
    with open(out / "wall_plate.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    tilt = math.radians(2.0)
    ratios = []
    for row in rows:
        s = float(row["x"]) / math.cos(tilt)
        if 0.8 < s < 1.15:
            shear = abs(float(row["tau_x"]) * math.cos(tilt) + float(row["tau_y"]) * math.sin(tilt))
            ratios.append(2.0 * shear / (0.455 / math.log(0.06 * s / 2e-7) ** 2))
    mean = sum(ratios) / len(ratios)
    scatter = math.sqrt(sum((r - mean) ** 2 for r in ratios) / len(ratios))
    ok = abs(mean - 1.0) < 0.05 and scatter < 0.01
    return ok, f"C_f {100 * (mean - 1):+.1f} % from White, scatter {100 * scatter:.1f} % (cut: 8 %)"


def first_height(_, out):
    with open(out / "result.json", encoding="utf-8") as f:
        found = json.load(f)["layer_height"]
    last = found["looks"][-1]
    ok = last["first_height"] == found["first_height"] and abs(last["p95"] / found["y_plus"] - 1.0) <= 0.15
    return ok, (
        f"{1e6 * found['first_height']:.1f} um after {len(found['looks'])} looks (flat plate {1e6 * found['guess']['height']:.1f} um), "
        f"95 % of the wall below y+ {last['p95']:.2f} (asked for {found['y_plus']:g})"
    )


def heated_cylinder(solves, _):
    errors = [s["scalars"][0]["l2"] for s in solves]
    heat = [s["scalars"][0]["energy"] for s in solves]
    lost = max(abs(h["source"] + h["conduction"] + h["convection"]) / h["source"] for h in heat)
    passed = errors[0] < 0.055 and errors[1] < 0.0175 and lost < 1e-9
    return passed, f"error {errors[0]:.4f}, {errors[1]:.4f} K (cut: 0.0802, 0.0180), heat balance {lost:.0e}"


def contact(solves, out):
    error = solves[0]["scalars"][0]["l2"]
    with open(out / "heat.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    e1, e2 = math.sqrt(0.2 * 2e6), math.sqrt(0.6 * 4e6)
    area = 0.1 / math.cos(math.radians(25.0)) * 0.004
    off = max(
        abs(
            float(r["interface-block_heat"])
            / (e1 * e2 / (e1 + e2) * 100.0 * area / math.sqrt(math.pi * (float(r["time"]) + 5.0)))
            - 1.0
        )
        for r in rows
    )
    passed = error < 0.3 and off < 0.045 and len(rows) > 100
    return passed, f"error {error:.3f} K (cut: 1.24), heat flow within {100 * off:.1f} % (cut: 27 %)"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--flow-tests", action="store_true", help="also the tests of the flow crate")
    parser.add_argument("--only", nargs="+", default=[], metavar="WORD", help="only steps whose name holds a word")
    args = parser.parse_args()
    only.extend(args.only)
    WORK.mkdir(parents=True, exist_ok=True)
    test = ["cargo", "test", "--profile", "ci", "--locked", "-p"]
    if step("build foehn", ["cargo", "build", "--profile", "ci", "--locked", "-p", "foehncraft-cli"], built):
        step("tests of the mesh builder", [*test, "foehncraft-mesh", "--test", "mesh", "layers::"], tests(12))
        if args.flow_tests:
            step("tests of the flow crate", [*test, "foehncraft-flow", "--test", "flow", "immersed::layer"], tests(6))
        step("Taylor-Couette flow", *case("immersed_layered_taylor_couette", taylor_couette, "verification.levels=[0,1]"))
        step("sphere array, Stokes flow", *case("immersed_layered_sphere_array", sphere_array))
        step("cylinder at Re 20", *case("immersed_layered_cylinder_re20", cylinder))
        step("turbulent plate", *case("immersed_layered_plate_keps", plate))
        step("heated cylinder", *case("immersed_layered_cylinder_cht", heated_cylinder, "verification.levels=[0,1]"))
        step("hot block in cold water", *case("immersed_layered_contact_transient", contact))
        step("first height from y+", *case(
            "immersed_layered_airfoil_y_plus", first_height, "immersed.refine.levels=3", "solver.max_iterations=600",
            "verification.require_convergence=false"))
    failed = [name for name, passed in results if not passed]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
    else:
        print(f"ALL {len(results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
