"""One command that checks macrosegregation (step 41, stage M2) on this
machine: the solute that the melt of a freezing alloy carries.

    python3 tools/check/segregation.py

It builds foehn, runs the tests of the feature, runs melt that feeds a mush
against its exact solution, and the lead-tin ingot of Hebditch & Hunt against
the tin measured at 22 places, stops the ingot and continues it (the same
bytes as without a stop), and draws the pictures of the gallery entry. One
line per step: PASS or FAIL and the numbers that matter. The whole output of
a step is kept in target/segregation-check/NN-step.log, the results below the
same folder. The last line says whether every step passed; the exit status is
0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy`; the pictures need
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.melting import closes, rows

CASES = "examples/cases/flow/"
# Hebditch & Hunt 1974 as listed in figure 27 of arXiv:2303.10783: the
# distance to the cold wall (m), and by the height (mm) the tin over that of
# the alloy, C/C0 - 1 in percent
PLACES = (0.007, 0.023, 0.042, 0.058, 0.077, 0.093)
MEASURED = {
    5: (-12, -16, -12, -9, -5, -3),
    25: (-6, -10, -7, -4, 0, 0),
    35: (-5, -6, -5, 0, 5, 9),
    55: (0, 5, 12, 20, 32, 31),
}
# the bands, set before the first run: percent points (root mean square) and
# correlation over the 24 places
OFF, ALIKE = 7.0, 0.8
TIN = 0.48


def cells(folder, field):
    """The centres of the cells and `field` at the end of a run."""
    import h5py
    import numpy as np

    with h5py.File(Path(folder) / "fields.vtkhdf") as f:
        g = f["VTKHDF"]["internal"]
        values, ghost = g["CellData"][field][:], g["CellData"]["vtkGhostType"][:]
        points, nodes, first = (g[k][:] for k in ("Points", "Connectivity", "Offsets"))
        centre, p, n, o = [], 0, 0, 0
        # (a large mesh is written in parts, each with its own numbers)
        for cells, at, ids in zip(*(g[f"NumberOf{k}"][:] for k in ("Cells", "Points", "ConnectivityIds")), strict=True):
            part, ends = points[p:p + at][nodes[n:n + ids]], first[o:o + cells + 1]
            centre.append(np.add.reduceat(part, ends[:-1], axis=0) / np.diff(ends)[:, None])
            p, n, o = p + at, n + ids, o + cells + 1
        own = ghost == 0
        return np.concatenate(centre)[own], values[own]


def grid(folder, field):
    """The columns, the rows and the values of a field on a mesh of rows and
    columns."""
    import numpy as np

    centre, v = cells(folder, field)
    x, y = (np.unique(np.round(centre[:, i], 7)) for i in (0, 1))
    out = np.empty((len(y), len(x)))
    out[np.searchsorted(y, np.round(centre[:, 1], 7)), np.searchsorted(x, np.round(centre[:, 0], 7))] = v
    return x, y, out


def ingot_lines(folder, at=PLACES):
    """C/C0 - 1 (percent) by height at the distances `at`."""
    import numpy as np

    x, y, c = grid(folder, "solute")
    found = {}
    for h in MEASURED:
        j = int(np.clip(np.searchsorted(y, h / 1e3) - 1, 0, len(y) - 2))
        b = np.clip((h / 1e3 - y[j]) / (y[j + 1] - y[j]), 0, 1)
        found[h] = 100 * (np.interp(at, x, (1 - b) * c[j] + b * c[j + 1]) / TIN - 1)
    return found


def exact(x, t=50.0):
    """f and C/C0 of the feeding mush at the time `t`."""
    import numpy as np

    w, k = -0.1, 0.17
    melt = np.maximum(1.0, 1.0 - 1000.0 * (x - 1e-3 * t) / 15.3)
    f = np.where(melt > 1, w + (1 - w) * melt ** (-1 / (1 - k)), 1.0)
    return f, 1 + w * (melt - 1)


def kept(folder):
    """How far the mean of the solute moves over a run."""
    mean = [float(r["fluid_mean"]) for r in rows(Path(folder) / "segregation.csv")]
    return max(abs(m / mean[0] - 1) for m in mean)


def feeding(folder):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        centre, c = cells(folder, "solute")
        _, f = cells(folder, "liquid_fraction")
        x = centre[:, 0]
        # (the first cells froze from the outlet, before the mush had formed)
        on = x > 0.003
        ef, ec = exact(x)
        a, b = float(np.abs(f - ef)[on].max()), float(np.abs(c / 0.045 / ec - 1)[on].max())
        return a < 2e-3 and b < 2e-3, f"liquid fraction within {a:.1e}, copper within {100 * b:.2f} % of the exact values"

    return judge


def ingot(folder):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        found = ingot_lines(folder)
        a = np.concatenate([found[h] for h in MEASURED])
        b = np.concatenate([np.array(v, float) for v in MEASURED.values()])
        off, alike = float(np.sqrt(np.mean((a - b) ** 2))), float(np.corrcoef(a, b)[0, 1])
        drift, worst = kept(folder), closes(folder)
        ok = off <= OFF and alike >= ALIKE and found[5].mean() < 0 < found[55].mean()
        ok &= drift < 1e-10 and worst < 1e-7
        return bool(ok), (f"tin {off:.1f} percent points off at 24 places (band {OFF:.0f}), correlation {alike:.2f}; "
                          f"tin kept to {drift:.0e}, heat to {worst:.0e}")

    return judge


def restarted(status, out, err):
    return status == 0, frame.last_line(out + err)


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("segregation_*.png"))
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
    work = frame.WORK = frame.TARGET / "segregation-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Segregation check (step 41, stage M2). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "segregation tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "segregation::"],
            frame.tests(3),
        )
        step(
            "melt that feeds a mush",
            [foehn, "flow", f"{CASES}segregation_feeding.toml", "--out", str(work / "feeding")],
            feeding(work / "feeding"),
            fresh=["feeding"],
        )
        step(
            "ingot of lead and tin",
            [foehn, "flow", f"{CASES}segregation_lead_tin.toml", "--out", str(work / "ingot")],
            ingot(work / "ingot"),
            fresh=["ingot"],
        )
        step(
            "restart",
            [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}segregation_lead_tin.toml", "200",
             str(work / "restart"), "time.end_time=50.0", "time.time_step=0.125"],
            restarted,
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.segregation", str(pictures), str(work / "ingot"), str(work / "feeding")],
            drawn(pictures),
            needs=["ingot", "feeding"],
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
