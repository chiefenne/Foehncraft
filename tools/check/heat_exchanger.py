"""One command that checks the heat exchanger stages (D194, stage 7 page
§9c) on this machine.

    pip install numpy
    python3 tools/check/heat_exchanger.py [--profile ci] [--only STEP ...]

It builds foehn, runs the solver tests of the stages and the cases of the
gallery, and prints one line per step: PASS or FAIL and the numbers that
matter. The output of each step is kept in target/heat-exchanger-check/.
`--only gap` runs that step again on what is built. The last line says
whether every step passed; the exit status is 0 only then. About 2 minutes
on 4 cores after the build.

    build             cargo build of the solver
    tests             the tests of the fluid parts and of the models per
                      fluid region
    gap               laminar air beside turbulent water (stage MF-C): the
                      pressure drop of the air is that of Poiseuille flow
                      (2 %), the heat the air gives equals the heat the
                      water takes (1e-6)
    gap, one model    the same with SST in the gap too: more pressure drop
                      and more heat, the water side unchanged (1e-4)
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
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "heat-exchanger-check"
CASES = REPO / "examples" / "cases" / "flow"
TESTS = ["fluids::", "region_models::"]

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
        done = command("tests", ["cargo", "test", "--profile", a.profile, "-p", "foehncraft-flow", "--test", "flow",
                                 "--", *TESTS])
        counts = [re.findall(r"(\d+) (passed|failed)", x) for x in done.stdout.splitlines() if x.startswith("test result")]
        passed, bad = (sum(int(n) for c in counts for n, k in c if k == word) for word in ("passed", "failed"))
        return done.returncode == 0 and passed > 0, f"{passed} passed, {bad} failed"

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

    steps = {"build": build, "tests": tests, "gap": gap, "gap, one model": one_model}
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
