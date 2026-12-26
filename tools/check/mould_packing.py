"""One command that checks packing and holding (step 41, stage P3) on this
machine.

    python3 tools/check/mould_packing.py

It builds foehn, runs the tests of the feature, lets a pressure spread
through a compressible melt and holds it against the exact law, heats a
melt in a closed cavity (the exact pressure) and cools it (the exact
void), runs a cycle of filling, holding and letting go at three holding
pressures and behind a gate that freezes at three holding times, and
draws the pictures of the gallery entry. One line per
step: PASS or FAIL and the numbers that matter. The whole output of a step
is kept in target/mould-packing-check/NN-step.log, the results below the
same folder. The last line says whether every step passed; the exit status
is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the exact law and the pictures need `pip install
matplotlib h5py numpy`. `--profile ci` takes the build profile of the CI in
place of the release build. `--only WORDS` runs the build and then only
the steps whose name contains one of the words (separated by commas).
About 7 minutes on one thread after the build (the test step builds the
large test program first, 20 minutes more).

The numbers are judged against the exact solutions and the bands below,
never against stored ones.
"""

import itertools
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.mould_filling import table

CASES = "examples/cases/flow/"
AIR = 101325.0
# melt_pressure_diffusion.toml: the largest distance of a probe from the
# exact law over the whole run, as a share of the gate pressure (found:
# 1.5 % on the 8 cells across)
SPREAD = 0.025
# melt_heated_cavity.toml: expansion, compressibility, the temperature at
# the start, the volume and the mass of the cavity
BETA, KAPPA, START, CAVITY, MASS = 1.0e-5, 1.0e-9, 500.0, 5.0e-9, 5.0e-6
# mould_packing_slit.toml: the volume of its cavity, the times at which the
# holding pressure comes and goes, and the holding pressures (bar; the
# case has 400)
SLIT, HOLD, GONE = 8.0e-8, 0.3, 3.0
HELD = (200, 400, 600)
# the weight may fall back by this share while the pressure holds: a row
# of cells that passes the transition of the Tait law changes its volume
# at once (found: 0.03 %)
DIP = 1.0e-3
# the lowest pressure at a probe after the release, below the air (Pa):
# the void rule holds the melt at the pressure of the air but for the
# moment at which a place arrives there (found: 0.04 bar; without the rule
# 50 bar)
TENSION = 1.0e4
# mould_packing_gate.toml: the volume of its cavity with the gate, and the
# times at which the gate pressure lets go (s; the case has 3)
GATED, LET_GO = 8.245e-8, (0.45, 0.9, 3.0)


def gate(bar):
    """The gate of the packing case with another holding pressure."""
    return (
        f'boundary.xmin.pressure="101325 + 8.0e6*min(t/0.02, 1)'
        f" + {(bar - 80) / 10:.1f}e6*min(max((t - 0.3)/0.05, 0), 1)"
        f' - {bar / 10:.1f}e6*min(max((t - 3.0)/0.05, 0), 1)"'
    )


def spread(folder):
    """The three probes against the exact law at every tenth step, and the
    mass against the volume that came in."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        from tools.plot.melting import case
        from tools.plot.mould_packing import diffusivity, probes, spreading
        from tools.plot.mould_packing import gate as ramp_of

        setup = case(str(folder))
        level, ramp = ramp_of(setup)
        length = setup["mesh"]["generate"]["upper"][0]
        rows = table(folder, "probes.csv")[9::10]
        names = probes(setup)
        time = [float(r["time"]) for r in rows]
        exact = spreading(
            time,
            length,
            diffusivity(setup),
            level,
            ramp,
            np.array([x for _, x in names]),
        )
        found = np.array(
            [[float(r[f"{name}_p"]) - AIR for name, _ in names] for r in rows]
        )
        worst = float(np.abs(found - exact).max()) / level
        vof = table(folder, "vof.csv")[-1]
        cavity = float(vof["volume"])
        gain = float(vof["pvt_mass"]) / (1000.0 * cavity) - 1.0
        came = float(vof["volume_out"])
        ok = (
            worst < SPREAD
            and gain > 0.0
            and abs(exact[-1, -1] / found[-1, -1] - 1.0) < 0.03
        )
        return ok, (
            f"largest distance from the exact law {100 * worst:.2f} % of the gate pressure (band {100 * SPREAD:.1f} %); "
            f"far end at {time[-1]:.2f} s: {found[-1, -1] / 1e5:.3f} bar, exact {exact[-1, -1] / 1e5:.3f}; "
            f"mass {100 * gain:+.3f} %"
            + (f", volume account {came:+.2e} m³" if came else "")
        )

    return judge


def heated(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        probe = table(folder, "probes.csv")[-1]
        rise = float(probe["centre_p"]) - AIR
        exact = BETA * (float(probe["centre_T"]) - START) / KAPPA
        mass = float(table(folder, "vof.csv")[-1]["pvt_mass"]) / MASS - 1.0
        ok = exact > 9.9e5 and abs(rise / exact - 1.0) < 2e-3 and abs(mass) < 1e-6
        return ok, (
            f"pressure rise {rise / 1e5:.5f} bar, β ΔT / κ = {exact / 1e5:.5f} bar; mass {mass:+.1e}"
        )

    return judge


def cooled(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import math

        probe = table(folder, "probes.csv")[-1]
        pressure = float(probe["centre_p"]) - AIR
        exact = 1.0 - math.exp(-BETA * (START + 100.0 - float(probe["centre_T"])))
        last = table(folder, "vof.csv")[-1]
        void = 1.0 - float(last["volume"]) / CAVITY
        mass = float(last["pvt_mass"]) / MASS - 1.0
        ok = (
            abs(pressure) < 1000.0
            and abs(void / exact - 1.0) < 0.01
            and abs(mass) < 1e-6
        )
        return ok, (
            f"pressure {pressure:+.2f} Pa from the air; void {100 * void:.5f} % of the cavity, "
            f"1 − exp(−β ΔT) = {100 * exact:.5f} %; mass {mass:+.1e}"
        )

    return judge


def at(rows, time):
    return next(i for i, r in enumerate(rows) if float(r["time"]) >= time)


def cycle(work):
    """Per holding pressure: the cavity is full before the hold, the weight
    rises all through it (but for the dips of `DIP`), the end of the cavity lies below the gate, melt
    runs back when the gate lets go, and no pressure falls more than
    `TENSION` below the air afterwards. Across them: more pressure, more weight."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        ok, notes, weights = True, [], []
        for bar in HELD:
            folder = work / f"hold_{bar}"
            vof, probe = table(folder, "vof.csv"), table(folder, "probes.csv")
            full, held = at(vof, HOLD - 0.05), at(vof, GONE - 0.02)
            mass = [float(r["pvt_mass"]) for r in vof]
            gate_p, end_p = (
                float(probe[held][f"{n}_p"]) - AIR for n in ("gate", "end")
            )
            lowest = min(
                float(r[f"{n}_p"]) - AIR
                for r in probe[held:]
                for n in ("gate", "middle", "end")
            )
            void = 1.0 - float(vof[-1]["volume"]) / SLIT
            gain = mass[held] / mass[full] - 1.0
            ok = ok and (
                abs(float(vof[full]["volume"]) / SLIT - 1.0) < 1e-6
                and all(m > peak - DIP * mass[held] for m, peak in zip(mass[full:held], itertools.accumulate(mass[full:held], max), strict=True))
                and abs(gate_p / (bar * 1e5) - 1.0) < 0.02
                and 0.0 < end_p < gate_p
                and mass[full] < mass[-1] < mass[held]
                and lowest > -TENSION
                and 0.0 < void < 0.02
            )  # fmt: skip
            weights.append(mass[held])
            notes.append(
                f"{bar} bar: +{100 * gain:.2f} % held ({1e6 * mass[held]:.2f} mg), end of the cavity {end_p / 1e5:.0f} bar, "
                f"{1e6 * mass[-1]:.2f} mg after letting go, voids {100 * void:.2f} %"
            )
        ok = ok and weights == sorted(weights) and weights[-1] > 1.01 * weights[0]
        return ok, "; ".join(notes)

    return judge


def late(time):
    """The gate of the gate case with the pressure let go at another time."""
    return (
        'boundary.xmin.pressure="101325 + 8.0e6*min(t/0.02, 1)'
        " + 3.2e7*min(max((t - 0.3)/0.05, 0), 1)"
        f' - 4.0e7*min(max((t - {time})/0.05, 0), 1)"'
    )


def frozen(work):
    """Behind a gate that freezes the weight after the release rises with
    the holding time and then stands (0.9 s against 3 s); held for 3 s, the
    part gains nothing after 1 s, its pressure falls to a quarter between
    0.5 s and 2 s although the machine still pushes, nothing runs back at
    the release, and the part ends with voids at the pressure of the air."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        weights = [
            float(table(work / f"gate_{t}", "vof.csv")[-1]["pvt_mass"]) for t in LET_GO
        ]
        folder = work / f"gate_{LET_GO[-1]}"
        vof, probe = table(folder, "vof.csv"), table(folder, "probes.csv")
        mass = [float(r["pvt_mass"]) for r in vof]
        early, mid, held = at(vof, 0.5), at(vof, 1.0), at(vof, 2.9)
        end = [float(r["end_p"]) - AIR for r in probe]
        decay = end[at(vof, 2.0)] / end[early]
        lowest = min(
            float(r[f"{n}_p"]) - AIR
            for r in probe[held:]
            for n in ("gate", "middle", "end")
        )
        void = 1.0 - float(vof[-1]["volume"]) / GATED
        creep = mass[held] / mass[mid] - 1.0
        ok = (
            weights == sorted(weights)
            and weights[0] < 0.98 * weights[2]
            and weights[1] > 0.998 * weights[2]
            and abs(float(vof[at(vof, 0.25)]["volume"]) / GATED - 1.0) < 1e-6
            and end[early] > 3.5e7
            and 0.0 < decay < 0.25
            and abs(creep) < 1e-3
            and mass[-1] > mass[held] * (1.0 - 1e-3)
            and lowest > -TENSION
            and 0.005 < void < 0.03
        )
        return ok, (
            "weight "
            + ", ".join(
                f"{1e6 * w:.2f} mg let go at {t} s"
                for w, t in zip(weights, LET_GO, strict=True)
            )
            + f"; held 3 s: {end[early] / 1e5:.0f} bar at 0.5 s, {100 * decay:.0f} % of it at 2 s, "
            f"weight {100 * creep:+.2f} % between 1 s and 2.9 s, voids {100 * void:.2f} % at the end"
        )

    return judge


def fields(folder):
    """The fields of `derived = ["packing"]` at the end of the case: the
    density from the weight of the part, and the shrinkage still to come
    largest where the melt is hottest."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        from tools.plot.mould_filling import layer

        _, data, _ = layer(str(folder))
        melt = np.asarray(data["volume_fraction"]) >= 0.99
        rho = np.asarray(data["melt_density"])[melt]
        shrink = np.asarray(data["volumetric_shrinkage"])[melt]
        t = np.asarray(data["temperature"])[melt]
        last = table(folder, "vof.csv")[-1]
        mean = float(last["pvt_mass"]) / float(last["volume"])
        hot, cold = shrink[t > t.max() - 5.0].mean(), shrink[t < t.min() + 5.0].mean()
        ok = bool(
            abs(rho.mean() / mean - 1.0) < 0.01
            and 0.0 <= cold < hot < 0.1
            and shrink.min() > -1e-3
        )
        return ok, (
            f"melt density {rho.min():.1f} to {rho.max():.1f} kg/m³ (weight over volume {mean:.1f}); "
            f"shrinkage still to come {100 * cold:.2f} % at the walls, {100 * hot:.2f} % in the middle"
        )

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("*.png"))
        ok = (
            status == 0
            and len(files) == 4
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
    work = frame.WORK = frame.TARGET / "mould-packing-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(
        f"Packing and holding check (step 41, stage P3). Logs and results: {frame.shown(work)}/.\n"
    )
    python = sys.executable
    step = frame.step
    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "pvt law tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "pvt::"],
            frame.tests(4),
        )
        step(
            "packing tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "packing::"],
            frame.tests(5),
        )  # fmt: skip
        step(
            "pressure spreads as the exact law",
            [foehn, "flow", f"{CASES}melt_pressure_diffusion.toml", "--out", str(work / "spread")],
            spread(work / "spread"),
            fresh=["spread"],
        )  # fmt: skip
        hot = REPO / CASES / "melt_heated_cavity.toml"
        step(
            "melt heated in a closed cavity",
            [foehn, "flow", str(hot), "--out", str(work / "heated")],
            heated(work / "heated"),
            fresh=["heated"],
        )
        # the same cavity the other way round: melt at 600 K, walls at 500 K
        cold = work / "melt_cooled_cavity.toml"
        cold.write_text(
            hot.read_text(encoding="utf-8")
            .replace("reference_temperature = 500.0 ", "reference_temperature = 600.0 ")
            .replace("\ninitial = 500.0", "\ninitial = 600.0")
            .replace("\ntemperature = 600.0", "\ntemperature = 500.0"),
            encoding="utf-8",
        )
        step(
            "melt cooled in a closed cavity leaves a void",
            [foehn, "flow", str(cold), "--out", str(work / "cooled")],
            cooled(work / "cooled"),
            fresh=["cooled"],
        )
        step(
            "fill, hold and let go at three holding pressures",
            [
                [
                    foehn, "flow", f"{CASES}mould_packing_slit.toml", "--out", str(work / f"hold_{bar}"),
                    "--set", gate(bar),
                ]
                for bar in HELD
            ],
            cycle(work),
            fresh=[f"hold_{bar}" for bar in HELD],
        )  # fmt: skip
        step(
            "a gate that freezes, three holding times",
            [
                [
                    foehn, "flow", f"{CASES}mould_packing_gate.toml", "--out", str(work / f"gate_{t}"),
                    "--set", late(t),
                ]
                for t in LET_GO
            ],
            frozen(work),
            fresh=[f"gate_{t}" for t in LET_GO],
        )  # fmt: skip
        step(
            "density and shrinkage fields",
            [python, "-c", "pass"],
            fields(work / "hold_400"),
            needs=["hold_400"],
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.mould_packing", str(pictures), str(work / "spread"), str(work / "hold_400"),
             *(str(work / f"hold_{bar}") for bar in HELD if bar != 400),
             "--gate", *(str(work / f"gate_{t}") for t in reversed(LET_GO))],
            drawn(pictures),
            needs=["spread", "hold_400", f"gate_{LET_GO[-1]}"],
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
