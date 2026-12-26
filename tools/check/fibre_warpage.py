"""One command that checks large deflection, buckling and the stiffness by
fibre direction of the structural solver (step 41, stage R4) on this
machine.

    python3 tools/check/fibre_warpage.py

It builds foehn, runs the tests of the fibre stiffness and of the two new
analyses, the flow that spreads behind a gate and the plate with its
fibre pattern (flat answer, buckling factors, warped shape), the slit that
fills and its strip (shrinkage along and across the flow), and draws the
pictures of the gallery entry. One line per step: PASS or FAIL and the
numbers that matter. The whole output of a step is kept in
target/fibre-warpage-check/NN-step.log, the results below the same folder.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.

Needs Python 3, cargo and `pip install numpy h5py`; the pictures need
matplotlib. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). About
8 minutes on one thread after the build.

The exact checks are in the tests (a stretched bar, the elastica, Euler's
column, a block with aligned fibres). The two cases are judged by the
rules below, which say what must hold whatever the numbers are, never
against stored numbers.
"""

import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

FLOW = "examples/cases/flow/"
STRUCTURE = REPO / "examples/cases/structure"
# the plate (fibre_plate_warpage.toml) and the strip
# (fibre_strip_shrinkage.toml)
THICKNESS = 0.001
STRIP_LENGTH, STRIP_HEIGHT, STRIP_START = 0.025, 0.002, 0.005
COOLING, MATRIX_EXPANSION = 100.0, 8.0e-5
# The plate, rules set before the first run of this command:
# - the small-deflection answer stays in its plane (share of the plate's
#   thickness);
FLAT = 1e-3
# - the large-deflection run leaves its plane in the load step that holds
#   the first buckling factor (it has left when the largest displacement is
#   this many times the one of a plate that only shrinks);
LEFT = 3.0
# - the tangent has no negative pivot on the way (a stable path).
# The strip is free: its supports carry nothing (share of the largest
# stress times the section). The mean over the thickness of the stress at
# the nodes is printed but not judged: a node between two elements with
# other fibres carries the mean of two stresses that differ, so that sum
# is not the balance of the elements (first run: 5 %).
FREE = 1e-6


def result(folder):
    return json.loads((Path(folder) / "result.json").read_text(encoding="utf-8"))


def copied(work, name, source, flow):
    """A copy of a structure case below target/ that reads the fibre
    fields of the flow result in `flow`."""
    text = (STRUCTURE / source).read_text(encoding="utf-8")
    start = text.index('file = "')
    end = text.index("\n", start)
    text = text[:start] + f'file = "{(flow / "fields.vtkhdf").as_posix()}"' + text[end:]
    case = work / f"{name}.toml"
    case.write_text(text, encoding="utf-8")
    call = work / f"{name}.json"
    call.write_text(
        f'{{ "case": "{case.as_posix()}", "out": "{(work / name).as_posix()}" }}\n',
        encoding="utf-8",
    )
    return str(call)


def plate(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        r = result(folder)
        flat = abs(r["static"]["points"]["corner"]["displacement"][2])
        factors = r["buckling"]["factors"]
        steps = r["large_deflection"]["steps"]
        first = steps[0]["max_displacement"] / steps[0]["factor"]
        left = next(
            (
                s["factor"]
                for s in steps
                if s["max_displacement"] > LEFT * first * s["factor"]
            ),
            None,
        )
        width = steps[0]["factor"]
        lift = [
            abs(r["large_deflection"]["points"][p]["displacement"][2])
            for p in ("corner", "middle")
        ]
        ok = (
            flat < FLAT * THICKNESS
            and r["buckling"]["converged"]
            and 0.0 < factors[0] < 1.0
            and left is not None
            and left - width - 1e-9 <= factors[0] <= left + 1e-9
            and all(s["negative_pivots"] == 0 for s in steps)
            and max(lift) > THICKNESS
        )
        f = r["fibres"][0]
        return ok, (
            f"mean orientation xx {f['mean_orientation'][0]:.2f}, yy {f['mean_orientation'][1]:.2f}; "
            f"small deflections: the corner leaves the plane by {1e6 * flat:.2f} µm; "
            f"buckling factors {', '.join(f'{v:.3f}' for v in factors)} of the {COOLING:.0f} K; "
            f"large deflections: the plate leaves its plane between {left - width if left else float('nan'):.1f} and "
            f"{left if left else float('nan'):.1f} of the cooling, at the end the corner stands {1e3 * lift[0]:.2f} mm "
            f"and the middle {1e3 * lift[1]:.2f} mm out of it; "
            f"{sum(s['iterations'] for s in steps)} iterations in {len(steps)} load steps"
        )

    return judge


def section(folder):
    """The strip on the lattice of its corner nodes in the plane z = 0:
    x, y and the point fields."""
    import numpy as np

    from tools.plot.structure_solid import read_vtk

    pts, _, _, vec, sca = read_vtk(str(Path(folder) / "structure.vtk"))
    nx, ny = round(STRIP_LENGTH / 1e-3) + 1, round(STRIP_HEIGHT / 0.25e-3) + 1

    def grid(values):
        g = np.full((nx, ny), np.nan)
        for p, v in zip(pts, values, strict=True):
            i, j = (p[0] - STRIP_START) / 1e-3, p[1] / 0.25e-3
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
    x = STRIP_START + np.linspace(0.0, STRIP_LENGTH, nx)
    return x, np.linspace(0.0, STRIP_HEIGHT, ny), fields


def strip(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        x, y, f = section(folder)
        along = -(np.nanmean(f["ux"][-1]) - np.nanmean(f["ux"][0])) / STRIP_LENGTH
        half = len(x) // 2
        across = -(f["uy"][half, -1] - f["uy"][half, 0]) / STRIP_HEIGHT
        area = getattr(np, "trapezoid", None) or np.trapz
        top = np.nanmax(np.abs(f["stress_xx"]))
        inner = slice(5, len(x) - 5)
        balance = np.nanmax(np.abs(area(f["stress_xx"], y, axis=1)[inner])) / (
            STRIP_HEIGHT * top
        )
        skin = 0.5 * (f["stress_xx"][half, 0] + f["stress_xx"][half, -1])
        core = f["stress_xx"][half, len(y) // 2]
        free = MATRIX_EXPANSION * COOLING
        held = max(abs(v) for v in result(folder)["static"]["reaction_force"])
        ok = (
            0.0 < along < 0.5 * free
            and across > 3.0 * along
            and held < FREE * top * STRIP_HEIGHT * THICKNESS
            and skin < 0.0 < core
        )
        return ok, (
            f"cooled by {COOLING:.0f} K: shrinkage along the flow {100 * along:.3f} %, across the thickness {100 * across:.3f} % "
            f"(the matrix alone {100 * free:.2f} %); stress along the strip {skin / 1e6:+.1f} MPa in the skins, "
            f"{core / 1e6:+.1f} MPa in the core (mean of the nodal stress over the thickness {balance:.1e} of the largest); "
            f"the supports carry {held:.1e} N"
        )

    return judge


def ran(status, out, err):
    return status == 0, frame.last_line(out + err)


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
    work = frame.WORK = frame.TARGET / "fibre-warpage-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(
        f"Fibre warpage check (step 41, stage R4). Logs and results: {frame.shown(work)}/.\n"
    )
    python = sys.executable
    step = frame.step
    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "fibre stiffness tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-structure", "--lib", "--", "fibre::"],
            frame.tests(5),
        )  # fmt: skip
        step(
            "large deflection and buckling tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-structure", "--test", "structure", "--", "finite::"],
            frame.tests(9),
        )  # fmt: skip
        step(
            "flow that spreads behind a gate",
            [foehn, "flow", f"{FLOW}fibres_diverging_flow.toml", "--out", str(work / "spreading")],
            ran,
            fresh=["spreading"],
        )  # fmt: skip
        step(
            "plate: flat answer, buckling factors, warped shape",
            [foehn, "call", "structure.run", "--input",
             copied(work, "plate", "fibre_plate_warpage.toml", work / "spreading")],
            plate(work / "plate"),
            fresh=["plate"],
            needs=["spreading"],
        )  # fmt: skip
        step(
            "slit that fills, with fibres",
            [foehn, "flow", f"{FLOW}mould_filling_fibres.toml", "--out", str(work / "filling")],
            ran,
            fresh=["filling"],
        )  # fmt: skip
        step(
            "strip: shrinkage along and across the flow",
            [foehn, "call", "structure.run", "--input",
             copied(work, "strip", "fibre_strip_shrinkage.toml", work / "filling")],
            strip(work / "strip"),
            fresh=["strip"],
            needs=["filling"],
        )  # fmt: skip
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.fibre_warpage", str(pictures), str(work / "spreading"),
             str(work / "plate"), str(work / "strip")],
            drawn(pictures),
            needs=["spreading", "plate", "strip"],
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
