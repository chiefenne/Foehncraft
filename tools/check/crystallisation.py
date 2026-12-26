"""One command that checks the crystallisation of a melt by its cooling rate
(step 41, stage P4) on this machine.

    python3 tools/check/crystallisation.py

It builds foehn, runs the tests of the feature, holds a melt at a constant
temperature (the Avrami curve), lets one crystallise in an insulated box
(the exact temperature rise), cools a polypropylene at three constant rates
(the integral of the model's rate, and the measured peaks of the slow
rates), runs the moulding case with and without the heat of
crystallisation, and draws the pictures of the gallery entry. One line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/crystallisation-check/NN-step.log, the results below the
same folder. The last line says whether every step passed; the exit status
is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the exact curves and the pictures need `pip
install matplotlib h5py numpy`. `--profile ci` takes the build profile of
the CI in place of the release build. `--only WORDS` runs the build and
then only the steps whose name contains one of the words (separated by
commas). About 5 minutes on one thread after the build (the test step
builds the large test program first, 20 minutes more).

The numbers are judged against the exact solutions and the bands below,
never against stored ones.
"""

import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.mould_filling import table

CASES = "examples/cases/flow/"
# crystallisation_cooling.toml at these cooling rates (K/min; the case has
# 20), 0.1 K per time step
RATES = (5, 20, 600)
# the measured peaks (the fit of calorimeter peaks of another polypropylene,
# Polymers 12 (2020) 1515) hold the model's peak within this band (K) at
# the rates of an ordinary calorimeter; the band was set before the first
# comparison (found: 3.6 and 2.2 K at 5 and 20 K/min). 600 K/min is
# reported and not judged: 14 K, outside the band, a gap of the feature
SLOW, BAND = 20, 10.0
# the peak of the run against the peak of the model's own integral (K):
# the run has a temperature every 0.1 K
STEP = 0.15
# mould_crystallisation_slit.toml: a place has set at this share of its
# ultimate crystallinity
SET = 0.99


def column(folder, name):
    return [float(r[name]) for r in table(folder, "probes.csv")]


def avrami(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        from tools.plot.crystallisation import case, law, rate, relative

        setup = case(str(folder))
        _, c = law(setup)
        k = rate(c, setup["energy"]["initial"])
        time, found = column(folder, "time"), column(folder, "centre_crystallinity")
        worst = max(
            abs(x - relative(c, k * t)) for t, x in zip(time, found, strict=True)
        )
        half = next(t for t, x in zip(time, found, strict=True) if x >= 0.5)
        exact = 0.693147180559945 ** (1.0 / c["exponent"]) / k
        ok = worst < 1e-6 and abs(half - exact) <= setup["time"]["time_step"]
        return ok, (
            f"largest distance from 1 − exp(−(K t)³) {worst:.1e}; half at {half:.2f} s, exact {exact:.2f} s"
        )

    return judge


def warmed(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        from tools.plot.crystallisation import case, law

        setup = case(str(folder))
        phase, c = law(setup)
        rise = c["ultimate"] * c["heat"] / phase["specific_heat"]
        start = setup["energy"]["initial"]
        temp, crystal = (
            column(folder, "centre_T"),
            column(folder, "centre_crystallinity"),
        )
        # at every time: the melt is warmer by the heat of what has set
        worst = max(
            abs(t - start - rise * x / c["ultimate"])
            for t, x in zip(temp, crystal, strict=True)
        )
        ok = (
            worst < 2e-3 * rise
            and abs(temp[-1] - start - rise) < 1e-3 * rise
            and abs(crystal[-1] / c["ultimate"] - 1.0) < 1e-6
        )
        return ok, (
            f"warmer by {temp[-1] - start:.5f} K, X∞ ΔH / c_p = {rise:g} K; "
            f"largest distance from the balance on the way {worst:.1e} K; crystal {crystal[-1]:.4f}"
        )

    return judge


def ramped(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        from tools.plot.crystallisation import (
            case,
            cooling_rate,
            law,
            measured_peak,
            peak,
            ramp,
        )

        ok, parts = True, []
        for rate in RATES:
            folder = work / f"cooled_{rate}"
            setup = case(str(folder))
            _, c = law(setup)
            q = cooling_rate(setup)
            temp = np.array(column(folder, "centre_T"))
            found = np.array(column(folder, "centre_crystallinity"))
            temps, chi = ramp(c, setup["energy"]["initial"], q, temp[-1])
            run, exact, lab = peak(temp, found), peak(temps, chi), measured_peak(q)
            curve = float(np.abs(found - np.interp(-temp, -temps, chi)).max())
            ok = ok and abs(60.0 * q / rate - 1.0) < 1e-6
            ok = ok and abs(run - exact) < STEP and curve < 0.02
            if rate <= SLOW:
                ok = ok and abs(run - lab) < BAND
            parts.append(
                f"{rate} K/min: fastest at {run - 273.15:.1f} °C (integral {exact - 273.15:.1f}, "
                f"measured {lab - 273.15:.1f}{'' if rate <= SLOW else ', not judged'}), curve within {curve:.1e}"
            )
        return ok, "; ".join(
            parts
        ) + f"; band of the measured peaks {BAND:g} K up to {SLOW} K/min"

    return judge


def moulded(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        from tools.plot.crystallisation import case, law

        with_heat, without = work / "mould", work / "mould_no_heat"
        _, c = law(case(str(with_heat)))
        full = c["ultimate"]

        def done(folder, place):
            time, x = column(folder, "time"), column(folder, f"{place}_crystallinity")
            return next(
                (t for t, v in zip(time, x, strict=True) if v >= SET * full), None
            )

        skin, core, plain = (
            done(with_heat, "skin"),
            done(with_heat, "core"),
            done(without, "core"),
        )
        if None in (skin, core, plain):
            return (
                False,
                f"not set by the end: skin {skin}, core {core}, without heat {plain}",
            )
        # the core while it crystallises: the heat holds its temperature
        time, temp = column(with_heat, "time"), column(with_heat, "core_T")
        x = column(with_heat, "core_crystallinity")
        during = [
            t for t, v in zip(temp, x, strict=True) if 0.05 * full < v < 0.8 * full
        ]
        swing = max(during) - min(during)
        other = column(without, "core_T")
        y = column(without, "core_crystallinity")
        fall = [
            t for t, v in zip(other, y, strict=True) if 0.05 * full < v < 0.8 * full
        ]
        drop = max(fall) - min(fall)
        end = column(with_heat, "end_p")[-1] - 101325.0
        ok = (
            skin < 0.5 * core
            and core > plain + 1.0
            and swing < 0.5 * drop
            and end > 1.0e6
            and abs(time[-1] - 12.0) < 1e-6
        )
        return ok, (
            f"skin set at {skin:.1f} s, core at {core:.1f} s (without the heat {plain:.1f} s); "
            f"core while it sets: within {swing:.1f} K (without the heat it falls {drop:.1f} K); "
            f"locked in at the end of the cavity after the gate let go: {end / 1e5:.0f} bar"
        )

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("*.png"))
        ok = (
            status == 0
            and len(files) == 2
            and all(f.stat().st_size > 10_000 for f in files)
        )
        return ok, ", ".join(
            str(frame.shown(f)) for f in files
        ) if ok else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = (
        sys.argv[sys.argv.index("--profile") + 1]
        if "--profile" in sys.argv
        else "release"
    )
    if "--only" in sys.argv:
        frame.only.extend(
            w.strip().lower()
            for w in sys.argv[sys.argv.index("--only") + 1].split(",")
            if w.strip()
        )
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = (
        ["--locked", "--release"]
        if profile == "release"
        else ["--locked", "--profile", profile]
    )
    work = frame.WORK = frame.TARGET / "crystallisation-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(
        f"Crystallisation check (step 41, stage P4). Logs and results: {frame.shown(work)}/.\n"
    )
    python = sys.executable
    step = frame.step
    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "crystallisation law tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "crystallisation::", "no_flow"],
            frame.tests(6),
        )  # fmt: skip
        step(
            "crystallisation tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "crystallisation::"],
            frame.tests(4),
        )  # fmt: skip
        step(
            "constant temperature: the Avrami curve",
            [foehn, "flow", f"{CASES}crystallisation_isothermal.toml", "--out", str(work / "isothermal")],
            avrami(work / "isothermal"),
            fresh=["isothermal"],
        )  # fmt: skip
        step(
            "insulated melt: the heat of crystallisation",
            [foehn, "flow", f"{CASES}crystallisation_insulated.toml", "--out", str(work / "insulated")],
            warmed(work / "insulated"),
            fresh=["insulated"],
        )  # fmt: skip
        step(
            "polypropylene cooled at three rates",
            [
                [
                    foehn, "flow", f"{CASES}crystallisation_cooling.toml", "--out", str(work / f"cooled_{rate}"),
                    "--set", f"energy.source={-1.89e6 * rate / 60.0:.9e}",
                    "--set", f"time.time_step={6.0 / rate:.9g}",
                ]
                for rate in RATES
            ],
            ramped(work),
            fresh=[f"cooled_{rate}" for rate in RATES],
        )  # fmt: skip
        # the moulding case, and the same without the heat of its crystals
        case = REPO / CASES / "mould_crystallisation_slit.toml"
        plain = work / "mould_crystallisation_no_heat.toml"
        text = case.read_text(encoding="utf-8")
        if "heat = 2.0e5 " not in text:
            sys.exit(f"{case} holds no `heat = 2.0e5 `")
        plain.write_text(text.replace("heat = 2.0e5 ", "heat = 0.0 "), encoding="utf-8")
        step(
            "moulding: skin, core and the heat that keeps the core warm",
            [
                [foehn, "flow", str(case), "--out", str(work / "mould")],
                [foehn, "flow", str(plain), "--out", str(work / "mould_no_heat")],
            ],
            moulded(work),
            fresh=["mould", "mould_no_heat"],
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.crystallisation", str(pictures), str(work / "isothermal"),
             str(work / "insulated"), f"{work / 'mould'},{work / 'mould_no_heat'}",
             *(str(work / f"cooled_{rate}") for rate in RATES)],
            drawn(pictures),
            needs=["isothermal", "insulated", "mould", f"cooled_{RATES[0]}"],
        )  # fmt: skip
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(
            f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed)
        )
        print("Send the log files named above.")
        sys.exit(1)
    print(
        f"ALL {len(frame.results)} STEPS PASSED"
        + (" (only the chosen steps)" if frame.only else "")
    )


if __name__ == "__main__":
    main()
