"""One command that checks the orientation of short fibres (step 41, stage
P6) on this machine.

    python3 tools/check/fibre_orientation.py

It builds foehn, runs the tests of the feature, runs fibres through a
uniform shear flow (every cell against the law of Folgar and Tucker
integrated here along its streamline), through a flow that spreads behind
a narrow gate (fibres across the flow in the middle, along it at the
sides) and through a mould that fills, and draws the pictures of the
gallery entry. One line per step: PASS or FAIL and the numbers that
matter. The whole output of a step is kept in
target/fibre-orientation-check/NN-step.log, the results below the same
folder. The last line says whether every step passed; the exit status is 0
only then. It writes only below target/.

Needs Python 3, cargo and `pip install numpy h5py`; the pictures need
matplotlib. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). About
5 minutes on one thread after the build (the solver test step builds the
large test program first, 20 minutes more).

The numbers are judged against the law integrated here and the bands
below, never against stored ones.
"""

import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"
NAMES = ["fibre_xx", "fibre_yy", "fibre_zz", "fibre_xy", "fibre_yz", "fibre_zx"]
# fibres_shear_flow.toml: u = U0 + RATE y over LENGTH, C_I
U0, RATE, LENGTH, INTERACTION = 0.05, 10.0, 0.040, 0.01
# every component of every cell against the law at the time x/u(y) the
# fibres of the cell have been sheared; set before the first run (found
# 0.006: the first-order transport along the streamlines)
SHEAR = 0.02
# the trace of the orientation is 1
TRACE = 1e-9


def cells(folder):
    """Cell centres and the cell fields of the last field file of a run."""
    import h5py
    import numpy as np

    with h5py.File(Path(folder) / "fields.vtkhdf") as f:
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


def rate(a, grad, interaction=INTERACTION, shape=1.0):
    """dA/dt of Folgar and Tucker with the hybrid closure (3 × 3 arrays)."""
    import numpy as np

    d, w, unit = 0.5 * (grad + grad.T), 0.5 * (grad - grad.T), np.eye(3)
    a_d, trace = (a * d).sum(), np.trace(d)
    f = min(max(1.0 - 27.0 * np.linalg.det(a), 0.0), 1.0)
    quadratic = a * a_d
    linear = (
        -(unit * trace + 2.0 * d) / 35.0
        + (a * trace + unit * a_d + 2.0 * (a @ d + d @ a)) / 7.0
    )
    return (
        w @ a
        - a @ w
        + shape * (d @ a + a @ d - 2.0 * (f * quadratic + (1.0 - f) * linear))
        + 2.0 * interaction * np.sqrt(2.0 * (d * d).sum()) * (unit - 3.0 * a)
    )


def sheared(strains, steps=4000):
    """The orientation of fibres that start in all directions after the
    strains (rising) of a simple shear u = γ̇ y."""
    import numpy as np

    grad = np.zeros((3, 3))
    grad[0, 1] = 1.0
    a, at, out = np.eye(3) / 3.0, 0.0, []
    h = max(strains) / steps
    for s in strains:
        while at < s - 1e-12:
            k = min(h, s - at)
            k1 = rate(a, grad)
            k2 = rate(a + 0.5 * k * k1, grad)
            k3 = rate(a + 0.5 * k * k2, grad)
            k4 = rate(a + k * k3, grad)
            a = a + k / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            at += k
        out.append(a.copy())
    return out


def shear(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        centre, f = cells(folder)
        strain = RATE * centre[:, 0] / (U0 + RATE * centre[:, 1])
        order = np.argsort(strain)
        law = sheared(list(strain[order]))
        worst = 0.0
        for a, c in zip(law, order, strict=True):
            want = [a[0, 0], a[1, 1], a[2, 2], a[0, 1], a[1, 2], a[2, 0]]
            worst = max(
                worst, max(abs(f[n][c] - w) for n, w in zip(NAMES, want, strict=True))
            )
        trace = np.abs(f["fibre_xx"] + f["fibre_yy"] + f["fibre_zz"] - 1.0).max()
        ok = bool(worst < SHEAR and trace < TRACE)
        return ok, (
            f"{len(order)} cells, strains up to {strain.max():.1f}: largest distance of a component "
            f"from the law {worst:.4f} (band {SHEAR}); fibre_xx up to {f['fibre_xx'].max():.3f}; "
            f"trace off 1 by at most {trace:.1e}"
        )

    return judge


def spreading(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        centre, f = cells(folder)

        def at(x, y, name):
            c = np.argmin((centre[:, 0] - x) ** 2 + (centre[:, 1] - y) ** 2)
            return float(f[name][c])

        middle = at(0.030, 0.020, "fibre_yy"), at(0.030, 0.020, "fibre_xx")
        side = at(0.045, 0.004, "fibre_xx"), at(0.045, 0.004, "fibre_yy")
        trace = np.abs(f["fibre_xx"] + f["fibre_yy"] + f["fibre_zz"] - 1.0).max()
        low = min(f[n].min() for n in NAMES[:3])
        ok = (
            middle[0] > 0.8
            and middle[1] < 0.2
            and side[0] > 0.8
            and side[1] < 0.2
            and trace < TRACE
            and low > -1e-3
        )
        return ok, (
            f"middle of the cavity: {middle[0]:.2f} of the fibres across the flow, {middle[1]:.2f} along; "
            f"near the side wall: {side[0]:.2f} along, {side[1]:.2f} across; "
            f"trace off 1 by at most {trace:.1e}; smallest diagonal component {low:.3f}"
        )

    return judge


def filling(folder):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        centre, f = cells(folder)
        melt = f["volume_fraction"] > 0.99
        trace = np.abs(f["fibre_xx"] + f["fibre_yy"] + f["fibre_zz"] - 1.0)[melt].max()
        behind = melt & (centre[:, 0] > 0.010) & (centre[:, 0] < 0.020)
        along = float(f["fibre_xx"][behind].mean())
        air = f["volume_fraction"] < 0.01
        rest = float(np.abs(f["fibre_xx"][air] - 1.0 / 3.0).max()) if air.any() else 0.0
        low = min(f[n][melt].min() for n in NAMES[:3])
        ok = bool(along > 0.7 and trace < TRACE and rest < 1e-12 and low > -1e-3)
        return ok, (
            f"melt between 10 and 20 mm: mean share of the fibres along the flow {along:.2f}; "
            f"trace off 1 by at most {trace:.1e}; smallest diagonal component in the melt {low:.3f}; "
            f"the air keeps the orientation of the start"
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
    work = frame.WORK = frame.TARGET / "fibre-orientation-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(
        f"Fibre orientation check (step 41, stage P6). Logs and results: {frame.shown(work)}/.\n"
    )
    python = sys.executable
    step = frame.step
    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "law tests",
            [
                "cargo",
                "test",
                *cargo,
                "-p",
                "foehncraft-flow",
                "--lib",
                "--",
                "fibres::",
            ],
            frame.tests(5),
        )
        step(
            "solver tests",
            [
                "cargo",
                "test",
                *cargo,
                "-p",
                "foehncraft-flow",
                "--test",
                "flow2",
                "--",
                "fibres::",
            ],
            frame.tests(2),
        )
        step(
            "shear flow: every cell against the law",
            [
                foehn,
                "flow",
                f"{CASES}fibres_shear_flow.toml",
                "--out",
                str(work / "shear"),
            ],
            shear(work / "shear"),
            fresh=["shear"],
        )
        step(
            "flow that spreads behind a gate",
            [
                foehn,
                "flow",
                f"{CASES}fibres_diverging_flow.toml",
                "--out",
                str(work / "spreading"),
            ],
            spreading(work / "spreading"),
            fresh=["spreading"],
        )
        step(
            "mould that fills, with fibres",
            [
                foehn,
                "flow",
                f"{CASES}mould_filling_fibres.toml",
                "--out",
                str(work / "filling"),
            ],
            filling(work / "filling"),
            fresh=["filling"],
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.fibre_orientation", str(pictures), str(work / "shear"),
             str(work / "spreading"), str(work / "filling")],
            drawn(pictures),
            needs=["shear", "spreading", "filling"],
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
