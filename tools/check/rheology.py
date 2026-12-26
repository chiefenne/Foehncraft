"""One command that checks the viscosity laws of melts and other
non-Newtonian fluids (step 41, stage P1) on this machine.

    python3 tools/check/rheology.py

It builds foehn, runs the tests of the feature, runs the power-law fluid in
a slit against its exact profile for four indices and its friction heat
against the exact temperature (three meshes each), presses the melt through
the slit die, and draws the pictures of the gallery entry. One line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/rheology-check/NN-step.log, the results below the same
folder. The last line says whether every step passed; the exit status is 0
only then. It writes only below target/.

Needs Python 3 and cargo; the pictures need `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).

The numbers are judged against the exact solutions and the bands of the
cases, never against stored ones.
"""

import json
import math
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"


def solves(folder):
    with open(Path(folder) / "flow.json", encoding="utf-8") as f:
        return json.load(f)["solves"]


def orders(errors):
    """Observed orders between meshes that halve the cell size."""
    return [math.log2(a / b) for a, b in zip(errors, errors[1:])]


def second_order(folder, scalar=False):
    """Every level converged and the error falls with an order of 1.8 to 2.2."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        runs = solves(folder)
        if scalar:
            errors = [q["l2"] for s in runs for q in s["scalars"] if q.get("l2") is not None]
        else:
            errors = [s["errors"]["l2"] for s in runs]
        found = orders(errors)
        ok = all(s["converged"] for s in runs) and len(found) == 2 and all(1.8 <= o <= 2.2 for o in found)
        steps = "/".join(str(s["iterations"]) for s in runs)
        return ok, (
            f"L2 error {errors[0]:.2e} to {errors[-1]:.2e}, orders "
            + ", ".join(f"{o:.2f}" for o in found)
            + f"; {steps} iterations"
        )

    return judge


def pressed(folder):
    """The die converges, the melt thins at least tenfold, shears at more
    than 300 1/s and warms by 1 to 10 K above the walls."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        from tools.plot.rheology import fields

        run = solves(folder)[0]
        _, data, _ = fields(str(folder))
        eta, rate = np.asarray(data["viscosity"]), np.asarray(data["shear_rate"])
        rise = float(np.max(np.asarray(data["temperature"]))) - 503.15
        ok = bool(run["converged"] and eta.max() / eta.min() > 10.0 and 1.0 < rise < 10.0 and rate.max() > 300.0)
        return ok, (
            f"{run['iterations']} iterations; viscosity {eta.min():.0f} to {eta.max():.0f} Pa s, "
            f"shear rate up to {rate.max():.0f} 1/s, {rise:.2f} K above the walls"
        )

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("rheology_*.png"))
        ok = status == 0 and len(files) == 2 and all(f.stat().st_size > 10_000 for f in files)
        return ok, ", ".join(str(frame.shown(f)) for f in files) if ok else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "rheology-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Viscosity laws check (step 41, stage P1). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "formulas of the laws, unit tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "rheology::"],
            frame.tests(8),
        )
        step(
            "viscosity law tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "rheology::"],
            frame.tests(5),
        )
        slit, heating = f"{CASES}power_law_slit.toml", f"{CASES}power_law_slit_heating.toml"
        for index in ("0.3", "0.5", "1.0", "1.5"):
            name = "slit_n" + index.replace(".", "")
            step(
                f"exact slit profile, index {index}",
                [foehn, "flow", slit, "--out", str(work / name), "--set",
                 f"materials.thinning.rheology.index={index}", "--set", f"analytic.index={index}"],
                second_order(work / name),
                fresh=[name],
            )
        step(
            "exact friction heat",
            [foehn, "flow", heating, "--out", str(work / "heating")],
            second_order(work / "heating", scalar=True),
            fresh=["heating"],
        )
        step(
            "melt through the slit die",
            [foehn, "flow", f"{CASES}melt_slit_die.toml", "--out", str(work / "die")],
            pressed(work / "die"),
            fresh=["die"],
        )
        one = ["--set", "verification.levels=[1]", "--set", "output.vtkhdf=true"]
        shown = []
        for name, case, more in (
            ("thin", slit, []),
            ("newton", slit, ["--set", "materials.thinning.rheology.index=1.0", "--set", "analytic.index=1.0"]),
            ("thick", slit, ["--set", "materials.thinning.rheology.index=1.5", "--set", "analytic.index=1.5"]),
            ("heat", heating, []),
        ):
            shown.append([foehn, "flow", case, "--out", str(work / f"show_{name}"), *one, *more])
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [
                *shown,
                [python, "-m", "tools.plot.rheology", str(pictures), str(work / "die"),
                 *(str(work / f"show_{n}") for n in ("thin", "newton", "thick", "heat")),
                 str(work / "slit_n05"), str(work / "heating")],
            ],
            drawn(pictures),
            fresh=["show_thin", "show_newton", "show_thick", "show_heat"],
            needs=["die", "slit_n05", "heating"],
        )
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(frame.results)} STEPS PASSED" + (" (only the chosen steps)" if frame.only else ""))


if __name__ == "__main__":
    main()
