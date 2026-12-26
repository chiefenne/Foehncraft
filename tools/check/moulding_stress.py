"""One command that checks the residual stress, the shrinkage and the
warpage of a moulded part (step 41, stage R2) on this machine.

    python3 tools/check/moulding_stress.py

It builds foehn, runs the tests of the stress march, runs the moulding
cycle of the slit and the stress march of its strip (frozen-in pressure,
stress, shrinkage), the same with a relaxation time, the slit with one
warm wall and its strip (the bow), and draws the pictures of the gallery
entry. One line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/moulding-stress-check/NN-step.log,
the results below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install numpy`; the pictures need
matplotlib. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). About
7 minutes on one thread after the build.

The numbers are judged against the layer formulas and the bands below,
never against stored ones.
"""

import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.mould_filling import table

FLOW = "examples/cases/flow/"
STRUCTURE = REPO / "examples/cases/structure"
# the strip and its material (moulded_strip.toml)
LENGTH, HEIGHT = 0.040, 0.002
YOUNG, POISSON, EXPANSION, ROOM = 2.0e9, 0.35, 8.0e-5, 293.15
COOL_STEPS = 4
# The change of length of the free strip against that of its layers, each
# with the growth (1 − 2ν) p_s / E of its frozen-in pressure p_s and the
# shrinkage α (T_room − T_s) from the temperature T_s it set at, both read
# from the result. The formula is that of a beam with layers that are the
# same along its length; the band covers the gate end and the far end.
SHRINKAGE = 0.05
# the curvature of the middle half against 12/h³ ∫ ε(y) (y − h/2) dy of
# the same layers
BOW = 0.10
# the stress along the strip adds up to nothing over the thickness (share
# of the largest stress), and nothing acts across the free strip
BALANCE = 0.02
# both bands were set before the first comparison (found: 2 % and 0.5 %)


def layers(folder):
    """Fields of the last state on the lattice of the corner nodes of the
    plane z = 0: x, y and a function that maps a point field onto it."""
    import numpy as np

    from tools.plot.structure_solid import read_vtk

    path = max(Path(folder).glob("solidification_*.vtk"))
    pts, _, _, vec, sca = read_vtk(str(path))
    nx, ny = round(LENGTH / 1e-3) + 1, round(HEIGHT / 0.125e-3) + 1

    def grid(values):
        g = np.full((nx, ny), np.nan)
        for p, v in zip(pts, values, strict=True):
            i, j = p[0] / 1e-3, p[1] / 0.125e-3
            if (
                abs(p[2]) < 1e-9
                and abs(i - round(i)) < 1e-6
                and abs(j - round(j)) < 1e-6
            ):
                g[round(i), round(j)] = v
        return g

    fields = {k: grid(v) for k, v in sca.items()}
    fields["ux"] = grid(vec["displacement"][:, 0])
    fields["uy"] = grid(vec["displacement"][:, 1])
    return np.linspace(0.0, LENGTH, nx), np.linspace(0.0, HEIGHT, ny), fields


def measures(folder):
    """The strip against its layers: change of length (computed, formula),
    curvature of the middle half (computed, formula), bow, stress at the
    skin and in the core half way along, largest mean stress along and
    largest stress across over the largest stress."""
    import numpy as np

    x, y, f = layers(folder)
    free = (1.0 - 2.0 * POISSON) * f["frozen_pressure"] / YOUNG + EXPANSION * (
        ROOM - f["set_temperature"]
    )
    # (numpy 2 calls it trapezoid)
    area = getattr(np, "trapezoid", None) or np.trapz

    def across(v):
        return area(v, y, axis=1)

    length = area(across(free) / HEIGHT, x)
    curve = -12.0 / HEIGHT**3 * across(free * (y - 0.5 * HEIGHT))
    mid = slice(len(x) // 4, 3 * len(x) // 4 + 1)
    centre = len(y) // 2
    fit = np.polyfit(x[mid], f["uy"][mid, centre], 2)
    half = len(x) // 2
    bow = f["uy"][half, centre] - 0.5 * (f["uy"][0, centre] + f["uy"][-1, centre])
    top = np.nanmax(np.abs(f["stress_xx"]))
    inner = slice(5, len(x) - 5)
    return {
        "length": float(np.nanmean(f["ux"][-1]) - np.nanmean(f["ux"][0])),
        "length_formula": float(length),
        "curvature": float(2.0 * fit[0]),
        "curvature_formula": float(curve[mid].mean()),
        "bow": float(bow),
        "skin": float(f["stress_xx"][half, 0]),
        "core": float(f["stress_xx"][half, centre]),
        "balance": float(
            np.nanmax(np.abs(across(f["stress_xx"])[inner])) / HEIGHT / top
        ),
        "across": float(np.nanmax(np.abs(f["stress_yy"][inner])) / top),
        "frozen": [float(v) for v in f["frozen_pressure"][half]],
    }


def copied(work, name, series, more=""):
    """A copy of a strip case below target/ that reads the fields of
    `series`; `more`: lines added to the material."""
    text = (STRUCTURE / "moulded_strip.toml").read_text(encoding="utf-8")
    start = text.index('series = "')
    end = text.index("\n", start)
    text = (
        text[:start] + f'series = "{(series / "series.json").as_posix()}"' + text[end:]
    )
    if more:
        text = text.replace(
            "expansion = 8.0e-5\n", "expansion = 8.0e-5\n" + more + "\n"
        )
        if more not in text:
            sys.exit("moulded_strip.toml has no line `expansion = 8.0e-5`")
    case = work / f"{name}.toml"
    case.write_text(text, encoding="utf-8")
    call = work / f"{name}.json"
    call.write_text(
        f'{{ "case": "{case.as_posix()}", "out": "{(work / name).as_posix()}" }}\n',
        encoding="utf-8",
    )
    return str(call)


def strip(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        m = measures(folder)
        ok = (
            abs(m["length"] / m["length_formula"] - 1.0) < SHRINKAGE
            and m["balance"] < BALANCE
            and m["across"] < BALANCE
            and m["skin"] < 0.0 < m["core"]
            and abs(m["bow"]) < 0.02 * abs(m["length"])
        )
        frozen = m["frozen"]
        return ok, (
            f"frozen-in pressure {frozen[0] / 1e5:.0f} bar at the skin, {frozen[len(frozen) // 2] / 1e5:.0f} bar in the core; "
            f"stress along the strip {m['skin'] / 1e6:+.2f} MPa at the skin, {m['core'] / 1e6:+.2f} MPa in the core, "
            f"its mean over the thickness {m['balance']:.1e} and the stress across {m['across']:.1e} of the largest; "
            f"length {1e6 * m['length']:+.1f} µm ({100 * m['length'] / LENGTH:+.3f} %), "
            f"from the layers {1e6 * m['length_formula']:+.1f} µm; bow {1e6 * m['bow']:+.1f} µm"
        )

    return judge


def in_mould(folder):
    """The largest von Mises stress (Pa) in the last step before the mould
    lets go: the row before the release and the cooling steps."""
    rows = table(folder, "solidification.csv")
    return float(rows[-(COOL_STEPS + 2)]["max_von_mises"])


def relaxed(folder, plain):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        a, b = measures(plain), measures(folder)
        held = in_mould(plain), in_mould(folder)
        # In the held mould relaxation can only lower the stress. Which way
        # the stress of the free strip goes is not fixed: the layers that
        # were solid longer have given up more.
        ok = held[1] < 0.9 * held[0] and b["balance"] < BALANCE
        return ok, (
            f"largest von Mises stress in the mould before it lets go {held[1] / 1e6:.2f} MPa "
            f"({held[0] / 1e6:.2f} without relaxation); free strip: stress at the skin {b['skin'] / 1e6:+.2f} MPa ({a['skin'] / 1e6:+.2f} without relaxation), "
            f"in the core {b['core'] / 1e6:+.2f} MPa ({a['core'] / 1e6:+.2f}); "
            f"length {1e6 * b['length']:+.1f} µm ({1e6 * a['length']:+.1f})"
        )

    return judge


def warped(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        m = measures(folder)
        ok = (
            abs(m["curvature"] / m["curvature_formula"] - 1.0) < BOW
            and abs(m["length"] / m["length_formula"] - 1.0) < SHRINKAGE
            and m["balance"] < BALANCE
            and m["bow"] < -50e-6
        )
        return ok, (
            f"curvature {m['curvature']:.4f} 1/m, from the layers {m['curvature_formula']:.4f} 1/m; "
            f"the middle stands {-1e6 * m['bow']:.0f} µm towards the cold side of the line through the ends "
            f"(the strip is hollow on its warm side); length {1e6 * m['length']:+.1f} µm, "
            f"from the layers {1e6 * m['length_formula']:+.1f} µm"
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
    work = frame.WORK = frame.TARGET / "moulding-stress-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(
        f"Moulding stress check (step 41, stage R2). Logs and results: {frame.shown(work)}/.\n"
    )
    python = sys.executable
    step = frame.step
    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "stress march tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-structure", "--test", "structure", "--", "growing::"],
            frame.tests(11),
        )  # fmt: skip
        step(
            "moulding cycle of the slit",
            [foehn, "flow", f"{FLOW}mould_cycle_slit.toml", "--out", str(work / "cycle"),
             "--set", "output.fields_every=100"],
            lambda status, out, err: (status == 0, frame.last_line(out + err)),
            fresh=["cycle"],
        )  # fmt: skip
        step(
            "strip: frozen-in pressure, stress and shrinkage",
            [foehn, "call", "structure.run", "--input", copied(work, "strip", work / "cycle")],
            strip(work / "strip"),
            fresh=["strip"],
            needs=["cycle"],
        )  # fmt: skip
        step(
            "strip with a relaxation time",
            [foehn, "call", "structure.run", "--input",
             copied(work, "relaxing", work / "cycle",
                    "relaxation_time = [[293.15, 1.0e6], [323.15, 30.0], [363.15, 3.0], [393.15, 0.3]]")],
            relaxed(work / "relaxing", work / "strip"),
            fresh=["relaxing"],
            needs=["cycle", "strip"],
        )  # fmt: skip
        step(
            "slit with one warm wall",
            [foehn, "flow", f"{FLOW}mould_crystallisation_slit.toml", "--out", str(work / "warm_side"),
             "--set", "output.fields_every=100", "--set", "boundary.ymax.energy.temperature=353.15"],
            lambda status, out, err: (status == 0, frame.last_line(out + err)),
            fresh=["warm_side"],
        )  # fmt: skip
        step(
            "warped strip: the bow against its layers",
            [foehn, "call", "structure.run", "--input", copied(work, "warped", work / "warm_side")],
            warped(work / "warped"),
            fresh=["warped"],
            needs=["warm_side"],
        )  # fmt: skip
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.moulding_stress", str(pictures), str(work / "strip"),
             str(work / "warped"), str(work / "relaxing")],
            drawn(pictures),
            needs=["strip", "warped", "relaxing"],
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
