"""One command that checks the work of a piston in the first law of a
closed gas of the low-Mach form (gallery 453).

    python3 tools/check/piston_first_law.py [--profile ci] [--only WORDS]

It builds foehn and the tests, runs the unit tests of the first-law
summary and the deforming-mesh tests of the flow crate, then the L22
piston of gallery 296:

* adiabatic, compressed to a quarter of its volume: the row `work on the
  moving wall` of the run against the work of the isentrope,
  (p₂V₂ − p₁V₁)/(γ − 1) = 0.3003 J (within 10⁻³), the internal energy the
  gas stores against that work (10⁻⁶) and the balance of the run (10⁻⁸);
* adiabatic over the whole period: the work returns to zero (10⁻³ of the
  compression work);
* walls at 300 K over the whole period: the net work of the open p–V loop
  is the heat the walls take plus the change of the gas, the balance of
  the run below 10⁻⁶ of the work;

and draws the picture (needs `pip install matplotlib h5py numpy`). Prints
one line per step: PASS or FAIL, the step, the numbers and the seconds,
and ends with "ALL N STEPS PASSED". Logs and results:
target/piston-first-law-check/. Exit status 0 only when every step passed.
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
WORK = TARGET / "piston-first-law-check"
ADIABATIC = "examples/cases/flow/motion_piston_adiabatic.toml"
COOLED = "examples/cases/flow/motion_piston_cooled_walls.toml"

R_GAS = 8.314462618 / 0.0289647
CP = 1005.0
GAMMA = CP / (CP - R_GAS)
P0 = 101_325.0
V0 = 0.02 * 0.04 * 0.002
# the work of the isentrope from V₀ to V₀/4
W_EXACT = P0 * V0 * (4.0 ** (GAMMA - 1.0) - 1.0) / (GAMMA - 1.0)

profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
folder = "release" if profile == "release" else profile
results = []


def counts(out):
    p = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    f = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
    return p, f


def step(name, command, judge):
    if only and results and not any(w in name for w in only):
        return True
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    secs = time.time() - start
    out = done.stdout + done.stderr
    log = WORK / f"{len(results) + 1:02d}-{re.sub(r'[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(out)
    try:
        ok, note = judge(done, out)
    except (OSError, KeyError, IndexError, StopIteration, ValueError) as e:
        ok, note = False, f"no result ({e})"
    results.append(ok)
    tail = "" if ok else f"   -> {log}"
    print(f"{'PASS' if ok else 'FAIL'}  {name:<34} {note:<60} [{secs:.0f} s]{tail}", flush=True)
    return ok


def built(done, _):
    return done.returncode == 0, "built" if done.returncode == 0 else "build failed"


def tests(least):
    def judge(done, out):
        p, f = counts(out)
        ok = done.returncode == 0 and f == 0 and p >= least
        return ok, f"{p} passed, {f} failed" + ("" if p >= least else f" (at least {least})")

    return judge


def table(run):
    """The first-law table of the run (J) and the solve."""
    s = json.load(open(WORK / run / "result.json"))["solves"][0]
    return s["balance"]["first_law_run"][0], s


def rows(fl, name):
    return [r for r in fl["rows"] if r["name"] == name]


def compression(done, _):
    fl, s = table("adiabatic_tdc")
    work = rows(fl, "work on the moving wall")
    piston = sum(r["value"] for r in work if r.get("boundary") == "ymax")
    others = max([abs(r["value"]) for r in work if r.get("boundary") != "ymax"] + [0.0])
    stored = sum(r["value"] for r in fl["rows"] if r["name"] in ("enthalpy", "pressure, −p₀ V"))
    p = s["density"]["p0"]
    ok = (
        done.returncode == 0
        and fl.get("internal_energy", False)
        and abs(piston / W_EXACT - 1.0) < 1e-3
        and others < 1e-12 * piston
        and abs(stored / fl["e_work"] - 1.0) < 1e-6
        and abs(fl["relative"]) < 1e-8
    )
    return ok, (f"W {piston:.5f} J (isentrope {W_EXACT:.5f}), ΔU/W−1 {stored / fl['e_work'] - 1:.0e}, "
                f"p₀ {p / 1e3:.2f} kPa, bal {fl['relative']:.0e}")


def period(done, _):
    fl, _ = table("adiabatic")
    ok = done.returncode == 0 and abs(fl["e_work"]) < 1e-3 * W_EXACT and abs(fl["balance"]) < 1e-8 * W_EXACT
    return ok, f"work over the period {fl['e_work']:+.2e} J, balance {fl['balance']:+.1e} J"


def cooled(done, _):
    fl, _ = table("cooled")
    heat = fl["e_in"] - fl["e_out"]
    ok = (
        done.returncode == 0
        and fl.get("internal_energy", False)
        and fl["e_work"] > 0.0
        and heat < 0.0
        and abs(fl["balance"]) < 1e-6 * max(abs(fl["e_work"]), abs(heat))
    )
    return ok, (f"net work {fl['e_work']:+.4f} J, heat {heat:+.4f} J, ΔE {fl['storage']:+.4f} J, "
                f"bal {fl['balance']:+.0e} J")


def picture(done, _):
    png = WORK / "piston_first_law.png"
    ok = done.returncode == 0 and png.exists()
    return ok, str(png.relative_to(REPO)) if ok else "no picture"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Piston work in the first law check ({profile} build). Logs: {WORK}/\n")
    if not step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        print("\nFAILED: 1 of 1 steps (the build); nothing else ran")
        return 1
    unit = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "first_law::"]
    step("unit: first-law summary", unit, tests(8))
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "mesh_motion::"]
    step("flow: deforming-mesh tests", flow, tests(6))
    foehn = str(TARGET / folder / ("foehn.exe" if os.name == "nt" else "foehn"))
    every = ["--set", "output.history_every=1"]
    run = [foehn, "flow", ADIABATIC, "--out", str(WORK / "adiabatic_tdc"), "--set", "time.end_time=0.5"]
    step("case: adiabatic piston to TDC", run + every, compression)
    run = [foehn, "flow", ADIABATIC, "--out", str(WORK / "adiabatic")]
    step("case: adiabatic piston, period", run + every, period)
    run = [foehn, "flow", COOLED, "--out", str(WORK / "cooled")]
    step("case: walls at 300 K, period", run + every, cooled)
    plot = [sys.executable, "-m", "tools.plot.piston_first_law", str(WORK), str(WORK / "adiabatic"),
            str(WORK / "cooled")]
    step("picture", plot, picture)
    n, ok = len(results), sum(results)
    print()
    print(f"ALL {n} STEPS PASSED" if ok == n else f"{n - ok} OF {n} STEPS FAILED")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
