"""One command that checks the adjoint solver (L17, stage A1) on this machine.

    python3 tools/check/adjoint.py

It builds foehn, runs the tests of the equations and of the derivatives,
computes the derivatives of the laminar bend (against the exact relations of
dimensional analysis, and the same bytes on one and four threads), compares
each of them with the tangent, a full solve in complex numbers and finite
differences, asks for a turbulent case to be refused, and draws the pictures
of the gallery entry. One line per step: PASS or FAIL and the numbers that
matter. The whole output of a step is kept in target/adjoint-check/NN-step.log,
the results below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the pictures need `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

BEND = "examples/cases/flow/adjoint_bend.toml"


def bend(folder):
    """The pressure drop is rho U^2 f(Re) and the force rho U^2 g(Re): the
    relative derivatives by U and mu add up to 2, those by mu and rho to 1."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        report = json.loads((folder / "adjoint.json").read_text())
        worst, iterations = 0.0, []
        for o in report["objectives"]:
            r = {g["parameter"]: g["relative"] for g in o["gradient"]}
            speed, viscosity, density = (r[k] for k in ("constants.speed", "fluid.viscosity", "fluid.density"))
            worst = max(worst, abs(speed + viscosity - 2.0), abs(viscosity + density - 1.0))
            iterations.append(o["iterations"])
        drop = report["objectives"][0]["value"]
        ok = worst < 1e-6 and all(o["converged"] for o in report["objectives"])
        return ok, f"drop {drop:.4f} Pa, {' and '.join(map(str, iterations))} iterations, sums 2 and 1 within {worst:.1e}"

    return judge


def same(one, four):
    """Every number but the seconds, and the fields byte for byte."""

    def numbers(folder):
        report = json.loads((folder / "adjoint.json").read_text())
        return [(o["value"], o["gradient"], o["residuals"]) for o in report["objectives"]]

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        a, b = numbers(one), numbers(four)
        return a == b, f"{sum(len(o[1]) for o in a)} derivatives " + ("equal bit for bit" if a == b else "DIFFER")

    return judge


def compared(status, out, err):
    report = json.loads(out)
    good = sum(c["passed"] for c in report["comparisons"])
    distance = max(c["finite_difference_distance"] for c in report["comparisons"])
    return (
        status == 0 and report["passed"],
        f"{good} of {len(report['comparisons'])} derivatives; exact ways within {report['max_error']:.1e}, "
        f"finite differences {distance:.1e}",
    )


def refused(status, out, err):
    ok = status != 0 and "ADJ001" in out + err
    return ok, "ADJ001, as it must be" if ok else "not refused"


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("adjoint_bend_*.png"))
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
    work = frame.WORK = frame.TARGET / "adjoint-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Adjoint solver check (L17, stage A1). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step("equations and products", ["cargo", "test", *cargo, "-p", "foehncraft-adjoint"], frame.tests(6))
        step(
            "derivatives, tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow", "--", "adjoint_gradients::"],
            frame.tests(5),
        )
        one, four = work / "bend", work / "bend_4_threads"
        step(
            "derivatives of the laminar bend",
            [foehn, "adjoint", BEND, "--out", str(one), "--threads", "1"],
            bend(one),
            fresh=["bend"],
        )
        step(
            "the same on four threads",
            [foehn, "adjoint", BEND, "--out", str(four), "--threads", "4"],
            same(one, four),
            needs=["bend"],
            fresh=["bend_4_threads"],
        )
        step("bend checked in three ways", [foehn, "--json", "adjoint", BEND, "--check"], compared)
        step(
            "a turbulent case is refused",
            [foehn, "--json", "adjoint", "examples/cases/flow/channel_sst.toml", "--objective", "a", "--parameter",
             "fluid.density", "--out", str(work / "refused")],
            refused,
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.adjoint_bend", str(pictures), str(one)],
            drawn(pictures),
            needs=["bend"],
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
