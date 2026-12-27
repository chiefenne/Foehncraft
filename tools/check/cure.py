"""One command that checks resins that cure (step 41, stage P7) on this
machine.

    python3 tools/check/cure.py

It builds foehn, runs the tests of the feature, cures a resin at a
constant temperature (against the exact logistic curve), in an insulated
box (the temperature against the heat of the cure), a rubber with an
induction time (against the exact curve after the wait), fills a hot mould
with a resin that cures in it, and draws the pictures of the gallery
entry. One line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/cure-check/NN-step.log, the
results below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install numpy h5py`; the pictures need
matplotlib. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). About
3 minutes on one thread after the build (the solver test step builds the
large test program first, 20 minutes more).

The numbers are judged against the exact curves computed here and the
bands below, never against stored ones.
"""

import math
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"
R = 8.314462618
# cure_isothermal.toml and cure_insulated.toml: A₁, A₂ (1/s), E (J/mol)
A1, A2, ENERGY = 6.0e3, 4.0e5, 5.0e4
# cure_insulated.toml: the start (K) and ΔH/c_p (K)
START, RISE = 380.0, 100.0
# rubber_scorch_isothermal.toml: t₀ (s), E_i (J/mol), k (1/s), T (K)
WAIT0, WAIT_ENERGY, RUBBER_RATE, RUBBER_T = 1.0e-6, 6.0e4, 0.05, 440.0
# the degree of cure of every row against the exact curve; set before the
# first run (found 1e-10)
CURVE = 1e-8
# the temperature of the insulated resin against the heat of the cure of
# the step before (K); set before the first run (found 5e-11)
HEAT = 1e-6
# mould_filling_cure.toml: the mould (K), the gel point
MOULD, GEL = 453.15, 0.6


def table(path):
    """The columns of a csv table of a run, by name."""
    import numpy as np

    lines = [
        line
        for line in Path(path).read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]
    names = lines[0].split(",")
    rows = np.array([[float(x) for x in line.split(",")] for line in lines[1:]])
    return {n: rows[:, i] for i, n in enumerate(names)}


def cells(file):
    """Cell centres and the cell fields of a field file."""
    import h5py
    import numpy as np

    with h5py.File(file) as f:
        found = {}

        def visit(name, item):
            if "/internal/" in "/" + name and hasattr(item, "shape"):
                found[("/" + name).split("/internal/")[-1]] = item[...]

        f["VTKHDF"].visititems(visit)
    points, joins, starts = found["Points"], found["Connectivity"], found["Offsets"]
    centre = np.array(
        [
            points[joins[starts[i] : starts[i + 1]]].mean(axis=0)
            for i in range(len(starts) - 1)
        ]
    )
    fields = {
        k.split("CellData/")[-1]: v
        for k, v in found.items()
        if k.startswith("CellData/")
    }
    return centre, fields


def logistic(time, temperature=400.0):
    """The exact cure with m = n = 1 at a constant temperature."""
    import numpy as np

    k1, k2 = (a * math.exp(-ENERGY / (R * temperature)) for a in (A1, A2))
    e = np.exp((k1 + k2) * time)
    return k1 * (e - 1.0) / (k2 + k1 * e)


def scorched(time):
    """The exact cure of the rubber case and its induction time."""
    import numpy as np

    wait = WAIT0 * math.exp(WAIT_ENERGY / (R * RUBBER_T))
    return np.where(time > wait, 1.0 - np.exp(-RUBBER_RATE * (time - wait)), 0.0), wait


def isothermal(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        t = table(folder / "probes.csv")
        off = float(np.abs(t["centre_cure"] - logistic(t["time"])).max())
        half = float(t["time"][np.argmax(t["centre_cure"] > 0.5)])
        ok = bool(off < CURVE and t["centre_cure"][-1] > 0.99)
        return ok, (
            f"{len(t['time'])} rows against the exact curve: off by at most {off:.1e} "
            f"(band {CURVE:.0e}); half cured at {half:.1f} s, {t['centre_cure'][-1]:.4f} at "
            f"{t['time'][-1]:.0f} s"
        )

    return judge


def insulated(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        t = table(folder / "probes.csv")
        warm, cure = t["centre_T"] - START, t["centre_cure"]
        off = float(np.abs(warm[1:] - RISE * cure[:-1]).max())
        tenth = float(t["time"][np.argmax(cure > 0.1)])
        most = float(t["time"][np.argmax(cure > 0.9)])
        ok = bool(off < HEAT and cure[-1] > 0.999 and abs(warm[-1] - RISE) < 0.1)
        return ok, (
            f"temperature against {RISE:.0f} K times the cure of the step before: off by at "
            f"most {off:.1e} K (band {HEAT:.0e}); a tenth cured at {tenth:.1f} s, nine tenths at "
            f"{most:.1f} s; ends {warm[-1]:.3f} K warmer with a cure of {cure[-1]:.5f}"
        )

    return judge


def rubber(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        t = table(folder / "probes.csv")
        exact, wait = scorched(t["time"])
        off = float(np.abs(t["centre_cure"] - exact).max())
        first = float(t["time"][np.argmax(t["centre_cure"] > 0.0)])
        ok = bool(off < CURVE and t["centre_cure"][-1] > 0.5)
        return ok, (
            f"induction time {wait:.2f} s, first cure in the row at {first:.1f} s; "
            f"{len(exact)} rows against the exact curve: off by at most {off:.1e} "
            f"(band {CURVE:.0e})"
        )

    return judge


def mould(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        t, v = table(folder / "probes.csv"), table(folder / "vof.csv")
        full = float(v["time"][np.argmax(v["volume"] > 0.999 * v["volume"].max())])

        def gelled(name):
            return float(t["time"][np.argmax(t[name + "_cure"] > GEL)])

        skin, core = gelled("skin"), gelled("core")
        peak = float(t["core_T"].max())
        at = float(t["time"][t["core_T"].argmax()])
        still = float(np.abs(t["core_u"][t["time"] > core + 1.0]).max())
        _, f = cells(folder / "fields.vtkhdf")
        cure = f["cure"]
        ok = bool(
            full < 1.0
            and skin < core
            and peak > MOULD + 20.0
            and still < 1e-6
            and cure.min() >= 0.0
            and cure.max() <= 1.0
            and cure.mean() > 0.9
        )
        return ok, (
            f"full at {full:.2f} s; gel point at the wall {skin:.1f} s, in the core {core:.1f} s; "
            f"core up to {peak - 273.15:.0f} °C at {at:.1f} s ({peak - MOULD:.0f} K above the "
            f"mould); speed in the core after its gel point below {still:.0e} m/s; "
            f"mean cure at {t['time'][-1]:.0f} s {cure.mean():.3f} ({cure.min():.2f} to {cure.max():.3f})"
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
    work = frame.WORK = frame.TARGET / "cure-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Cure check (step 41, stage P7). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step

    def run(name, case, folder, judge):
        step(
            name,
            [foehn, "flow", f"{CASES}{case}.toml", "--out", str(work / folder)],
            judge(work / folder),
            fresh=[folder],
        )

    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "law tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "cure::"],
            frame.tests(6),
        )
        step(
            "solver tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "cure::"],
            frame.tests(4),
        )  # fmt: skip
        run("constant temperature: the exact cure curve", "cure_isothermal", "isothermal", isothermal)  # fmt: skip
        run("insulated resin: the heat of the cure", "cure_insulated", "insulated", insulated)  # fmt: skip
        run("rubber: the induction time", "rubber_scorch_isothermal", "rubber", rubber)
        run("hot mould that fills and cures", "mould_filling_cure", "mould", mould)
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.cure", str(pictures), str(work / "isothermal"),
             str(work / "insulated"), str(work / "rubber"), str(work / "mould")],
            drawn(pictures),
            needs=["isothermal", "insulated", "rubber", "mould"],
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
