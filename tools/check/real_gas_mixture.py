"""One command that checks the real-gas mixture of the flow solver, stage
SA5 of Spray A (step 28, D317), on this machine: the density and the
enthalpy of a species mixture from the Peng-Robinson equation of state.

    python3 tools/check/real_gas_mixture.py

It builds foehn, runs the tests of the feature (a liquid that evaporates in
a box against the adiabatic mixing line of the same equation of state, the
refused keys) and the first 100 iterations of a steady supercritical fuel jet
with both equations of state, one line per step: PASS or FAIL and the numbers that
matter. The whole output of a step is kept in
target/real-gas-mixture-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the picture also needs `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). `--long` runs
the two jets of the gallery to convergence (about five minutes) and draws the
picture.
"""

import csv
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import all_of, built, pictures, step, tests  # noqa: E402

base.WORK = base.TARGET / "real-gas-mixture-check"
WORK = base.WORK
CASE = "examples/cases/flow/fuel_jet_supercritical.toml"
# name: (equation of state, the density of n-dodecane at 700 K and 6 MPa in
# kg/m³: p M / (R T) of the ideal gas, the vapour root of Peng-Robinson)
JETS = {"ideal": ("ideal-gas", 175.6), "real": ("peng-robinson", 351.2)}


def out(name):
    return str(WORK / name)


def jet(name, long, inlet):
    """The run reached its end and the densest gas is the fuel at the inlet;
    converged, the largest residual is below the tolerance of the case."""

    def judge(status, stdout, err):
        base.ran(status, err)
        with open(WORK / name / "residuals.csv", encoding="utf-8") as f:
            last = list(csv.DictReader(line for line in f if not line.startswith("#")))[-1]
        done = int(last["iteration"]) + 1
        worst = max(float(last[k]) for k in ("momentum_x", "momentum_y", "continuity", "energy"))
        rho = json.loads((WORK / name / "flow.json").read_text(encoding="utf-8"))["solves"][0]["density"]
        top, low = rho["rho_max"], rho["rho_min"]
        ok, missed = all_of(
            [
                ("iterations", done < 3000 if long else done == 100),
                ("residuals", worst < (1e-6 if long else 1.0)),
                ("density of the fuel", abs(top / inlet - 1.0) < 0.03),
                ("density of the nitrogen", 21.0 < low < 23.0),
            ]
        )
        return ok, (f"{done} iterations, residuals {worst:.0e}, density {low:.1f} to {top:.1f} kg/m3 "
                    f"(fuel {inlet:.0f}){missed}")

    return judge


def line(status, stdout, err):
    """The table of the mixing line is written and closes its energy balance."""
    base.ran(status, err)
    worst = float(stdout.split("(h_gas - h_fuel):")[1].split()[0])
    return (WORK / "mixing" / "jet_line.csv").is_file() and worst < 1e-12, f"energy balance to {worst:.0e}"


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        base.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    long = "--long" in sys.argv
    foehn = str(base.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"Real-gas mixture check (step 28, stage SA5). Logs and results: {base.shown(WORK)}/. "
          "A few minutes after the build, about five more with --long.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the real-gas mixture",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--", "real_gas_mixture"],
             tests(2))
        for name, (eos, inlet) in JETS.items():
            keys = [] if long else ["--set", "solver.max_iterations=100"]
            step(f"fuel jet, {eos}",
                 [foehn, "flow", CASE, "--set", f"species.equation_of_state={eos}", "--out", out(name)] + keys,
                 jet(name, long, inlet), fresh=[name])
        if long:
            step("mixing line",
                 ["cargo", "run"] + cargo + ["-p", "foehncraft-particles", "--example", "spray_a_mixing_line", "--",
                  out("mixing")], line)
            step("picture",
                 [sys.executable, "-m", "tools.plot.fuel_jet_supercritical", out("pictures"), out("ideal"), out("real"),
                  str(WORK / "mixing" / "jet_line.csv")],
                 pictures(["fuel_jet_supercritical.png"]), needs=list(JETS))
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only else ""))


if __name__ == "__main__":
    main()
