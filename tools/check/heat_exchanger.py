"""One command that checks the heat exchanger stages (D194, stage 7 page
§9c) on this machine.

    pip install numpy h5py
    python3 tools/check/heat_exchanger.py [--profile ci] [--only STEP ...]

It builds foehn, runs the solver tests of the stages and the cases of the
gallery, and prints one line per step: PASS or FAIL and the numbers that
matter. The output of each step is kept in target/heat-exchanger-check/.
`--only gap` runs that step again on what is built. The last line says
whether every step passed; the exit status is 0 only then. About 6 minutes
on 4 cores after the build, 4 of them for `fins`.

    build             cargo build of the solver
    tests             the tests of the fluid parts, of the models per fluid
                      region and of the closed parts
    gap               laminar air beside turbulent water (stage MF-C): the
                      pressure drop of the air is that of Poiseuille flow
                      (2 %), the heat the air gives equals the heat the
                      water takes (1e-6)
    gap, one model    the same with SST in the gap too: more pressure drop
                      and more heat, the water side unchanged (1e-4)
    window            two sealed gases beside outdoor air (stage MF-B): the
                      pressure of each gas from its mass (1e-5), Nu against
                      the conduction regime (3 %), the heat balance (1e-3)
    plates            six air channels in counterflow with foils as thin
                      walls (stage MF-D), flat and corrugated: the warm air
                      gives what the cold air takes (1e-3), the flat stack
                      has the effectiveness of a model in one dimension
                      (5 %), the corrugated one more
    fins              one cell of a tube-and-fin exchanger (check V7.35) on
                      its coarse mesh, as it is and with fins and tubes that
                      conduct a hundred times better: the water gives what
                      the air takes (2e-3), the fin efficiency of Schmidt's
                      formula (2 %)
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.plot import cht_plate_stack, cht_triple_glazing, cht_tube_fin_cell  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "heat-exchanger-check"
CASES = REPO / "examples" / "cases" / "flow"
TESTS = ["fluids::", "region_models::"]
TESTS2 = ["closed_parts::", "thin_walls::", "fins::"]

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
    print(f"{'PASS' if ok else 'FAIL'}  {name:16s} {note}  [{time.time() - start:.0f} s]", flush=True)


def command(name, args):
    done = subprocess.run([str(a) for a in args], cwd=REPO, capture_output=True, text=True, check=False)
    (WORK / f"{name}.log").write_text(done.stdout + done.stderr, encoding="utf-8")
    return done


def flow(foehn, name, case, *sets):
    """Runs a case to its tolerance and returns its last solve."""
    out = WORK / name
    args = [foehn, "flow", CASES / f"{case}.toml", "--out", out]
    for s in sets:
        args += ["--set", s]
    (out / "flow.json").unlink(missing_ok=True)
    done = command(name, args)
    if done.returncode != 0 or not (out / "flow.json").exists():
        lines = [x for x in (done.stdout + done.stderr).splitlines() if "Error" in x or "FAILED" in x]
        raise ValueError(f"exit {done.returncode}, {lines[0].strip() if lines else 'see the log'}")
    return json.loads((out / "flow.json").read_text(encoding="utf-8"))["solves"][-1]


def pressure(solve, boundary):
    return next(b["mean_pressure"] for b in solve["boundaries"] if b["name"] == boundary)


def heat(solve, interface):
    """The heat (W) that the fluid at an interface takes up."""
    return next(b["heat_flow"] for b in solve["scalars"][0]["boundaries"] if b["boundary"] == interface)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--profile", default="release")
    ap.add_argument("--only", nargs="*", default=[], metavar="STEP")
    a = ap.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = TARGET / a.profile / ("foehn.exe" if os.name == "nt" else "foehn")

    def build():
        done = command("build", ["cargo", "build", "--profile", a.profile, "-p", "foehncraft-cli"])
        return done.returncode == 0, "cargo build"

    def tests():
        passed, bad, ok = 0, 0, True
        for program, names in (("flow", TESTS), ("flow2", TESTS2)):
            done = command(f"tests-{program}", ["cargo", "test", "--profile", a.profile, "-p", "foehncraft-flow",
                                                "--test", program, "--", *names])
            counts = [re.findall(r"(\d+) (passed|failed)", x) for x in done.stdout.splitlines()
                      if x.startswith("test result")]
            n, m = (sum(int(n) for c in counts for n, k in c if k == word) for word in ("passed", "failed"))
            passed, bad, ok = passed + n, bad + m, ok and done.returncode == 0 and n > 0
        return ok, f"{passed} passed, {bad} failed"

    def gap():
        s = flow(foehn, "gap", "cht_laminar_gas_turbulent_water")
        # 12 mu U L / h^2 with the air of the database at 325 K
        drop, exact = pressure(s, "xmin"), 12.0 * 1.9707e-5 * 6.75 * 0.5 / 0.002**2
        air, water = heat(s, "interface-gas-plate"), heat(s, "interface-plate")
        ok = s["converged"] and abs(drop / exact - 1) < 0.02 and abs(air + water) < 1e-6 * abs(air)
        return ok, (f"{s['iterations']} iterations, air {drop:.2f} Pa (Poiseuille {exact:.2f}), "
                    f"heat {abs(air):.5f} W, balance {abs(air + water) / abs(air):.1e}")

    def one_model():
        s = flow(foehn, "gap-sst", "cht_laminar_gas_turbulent_water", 'regions.gas.turbulence="k-omega-sst"')
        ref = json.loads((WORK / "gap" / "flow.json").read_text(encoding="utf-8"))["solves"][-1]
        p, p0 = pressure(s, "xmin"), pressure(ref, "xmin")
        q, q0 = heat(s, "interface-plate"), heat(ref, "interface-plate")
        w, w0 = pressure(s, "water_in"), pressure(ref, "water_in")
        return p > 1.1 * p0 and q > 1.05 * q0 and abs(w / w0 - 1) < 1e-4, (
            f"pressure drop of the air x {p / p0:.3f}, heat x {q / q0:.3f}, water x {w / w0:.6f}")

    def window():
        s = flow(foehn, "window", "cht_triple_glazing")
        rows, walls, q = cht_triple_glazing.gaps(WORK / "window")
        wrong = cht_triple_glazing.out_of_band(rows, walls)
        text = ", ".join(f"{g['name']} {g['p0'] / 100:.1f} mbar, Nu {g['nu']:.3f} ({g['nu_theory']:.3f})" for g in rows)
        return s["converged"] and not wrong, f"{s['iterations']} iterations, {q:.2f} W/m², {text}" + (
            f"; out of its band: {', '.join(wrong)}" if wrong else "")

    def plates():
        mesh = WORK / "plate_stack_flat.msh"
        command("plates-mesh", [sys.executable, REPO / "examples" / "meshes" / "plate_stack.py", mesh, "--flat"])
        s = flow(foehn, "plates", "cht_plate_stack")
        f = flow(foehn, "plates-flat", "cht_plate_stack", f'mesh.file="{mesh.as_posix()}"')
        x, y = s["exchangers"][0], f["exchangers"][0]
        theory = cht_plate_stack.network(y["hot"]["capacity_rate"] / 3 / 1e-3, cht_plate_stack.K_AIR)
        open_ = max(abs(e["unbalanced"] / e["duty"]) for e in (x, y))
        ok = (s["converged"] and f["converged"] and open_ < 1e-3 and x["effectiveness"] > y["effectiveness"]
              and abs(y["effectiveness"] / theory - 1) < 0.05)
        return ok, (f"effectiveness {x['effectiveness']:.4f} corrugated, {y['effectiveness']:.4f} flat "
                    f"(model {theory:.4f}), NTU {x['ntu']:.3f} and {y['ntu']:.3f}, balance {open_:.1e}")

    def fins():
        mesh = WORK / "tube_fin_coarse.msh"
        command("fins-mesh", [sys.executable, REPO / "examples" / "meshes" / "tube_fin_cell.py", mesh, "--n", "0.667"])
        here = f'mesh.file="{mesh.as_posix()}"'
        s = flow(foehn, "fins", "cht_tube_fin_cell", here)
        i = flow(foehn, "fins-isothermal", "cht_tube_fin_cell", here, "materials.fin-aluminium.conductivity=22000.0",
                 "materials.tube-copper.conductivity=39000.0")
        x = s["exchangers"][0]
        h, eta, schmidt = cht_tube_fin_cell.fin_efficiency(WORK / "fins", WORK / "fins-isothermal")
        open_ = abs(x["unbalanced"] / x["duty"])
        ok = s["converged"] and i["converged"] and open_ < 2e-3 and abs(eta / schmidt - 1) < 0.02
        return ok, (f"{s['iterations']} iterations, {x['duty']:.4f} W, balance {open_:.1e}, h {h:.1f} W/(m² K), "
                    f"fin efficiency {eta:.4f} (Schmidt {schmidt:.4f})")

    steps = {"build": build, "tests": tests, "gap": gap, "gap, one model": one_model, "window": window,
             "plates": plates, "fins": fins}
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
