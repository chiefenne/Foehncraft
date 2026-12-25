"""One command that checks the face-based pressure force of the two-fluid
model (D555) on this machine: layers of two phases at rest stay at rest, and
a two-layer wave swings at the period of theory.

    python3 tools/check/two_fluid_face_force.py

It builds foehn, runs the tests of the feature and the older two-fluid
tests, runs the oil and water box to 30 s with the force of the faces and
with that of the cells, runs the sloshing box, and draws the pictures of the
gallery entry. One line per step: PASS or FAIL and the numbers that matter.
The whole output of a step is kept in
target/two-fluid-face-force-check/NN-step.log, the results and the pictures
below the same folder. The last line says whether every step passed; the
exit status is 0 only then. It writes only below target/. About three
minutes after the build.

Needs Python 3, cargo and `pip install matplotlib h5py numpy` (the speeds
are read from the field files). `--profile ci` takes the build profile of
the CI in place of the release build. `--only WORDS` runs the build and then
only the steps whose name contains one of the words (separated by commas).

The numbers are judged against exact results (a fluid at rest, the period of
linear theory, the volume of a phase in a closed box), never against stored
ones.
"""

import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_blending as box
from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"
SETTLING_STEP = 1e-2  # s, the time step of two_fluid_oil_water_layers.toml


def speeds(folder):
    """(time, largest speed of the mixture) of the field files of the settling box."""
    from tools.plot import two_fluid as plot  # needs numpy, h5py and matplotlib

    out = []
    for time, path in plot.snapshots(str(folder), SETTLING_STEP):
        _, _, _, u, v = plot.mixture(path)
        out.append((time, float(((u * u + v * v) ** 0.5).max())))
    return out


def volume_change(folder):
    volume = frame.column(Path(folder) / "two_fluid.csv", "volume")
    return max(abs(v / volume[0] - 1.0) for v in volume)


def still(folder):
    """Below 1 mm/s at 30 s, slower than at 20 s, the interface at half the height."""

    def judge(status, out, err):
        frame.ran(status, err)
        run = speeds(folder)
        end, before = run[-1][1], next(s for t, s in run if t > 19.99)
        level, _, _ = box.interface(folder)
        lost = volume_change(folder)
        ok, missed = frame.all_of([
            ("speed", end < 1e-3),
            ("calming down", end < before),
            ("interface", abs(level - 0.05) < 2.5e-3),
            ("oil volume", lost < 1e-9),
        ])
        return ok, (
            f"largest speed {1e3 * before:.2f} mm/s at 20 s, {1e3 * end:.2f} mm/s at {run[-1][0]:.0f} s, "
            f"interface at {1e3 * level:.1f} mm (50), oil volume kept to {lost:.0e}{missed}"
        )

    return judge


def stirred(folder, faces):
    """The force of the cells: the currents the force of the faces removes."""

    def judge(status, out, err):
        frame.ran(status, err)
        cells, still_ones = speeds(folder)[-1][1], speeds(faces)[-1][1]
        return cells > 10.0 * still_ones, (
            f"largest speed {1e3 * cells:.0f} mm/s at 30 s, {cells / still_ones:.0f} times that of the faces"
        )

    return judge


def swings(folder):
    """The period from two passes through zero, the height after one swing, the water kept."""

    def judge(status, out, err):
        frame.ran(status, err)
        from tools.plot import two_fluid as plot

        t, tilt = plot.surface_tilt(str(folder))
        passes = [
            t[i] - tilt[i] * (t[i + 1] - t[i]) / (tilt[i + 1] - tilt[i])
            for i in range(len(t) - 1)
            if tilt[i] * tilt[i + 1] < 0.0
        ]
        period, exact = 2.0 * (passes[1] - passes[0]), plot.swing_period()
        start = tilt[0]
        after = max(q for s, q in zip(t, tilt) if s > 0.75 * exact) / start
        lost = volume_change(folder)
        ok, missed = frame.all_of([
            ("period", abs(period / exact - 1.0) < 0.015),
            ("height", 0.8 < after < 1.0),
            ("volume", lost < 1e-9),
        ])
        return ok, (
            f"{period:.4f} s per swing, theory {exact:.4f} s ({100 * (period / exact - 1):+.1f} %), "
            f"{after:.2f} of the height left after one, air volume kept to {lost:.0e}{missed}"
        )

    return judge


def drawn(folder, names):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        missing = [n for n in names if not (folder / n).is_file()]
        return not missing, "not written: " + ", ".join(missing) if missing else f"{len(names)} in {frame.shown(folder)}"

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "two-fluid-face-force-check"
    if work.exists() and not frame.only:  # a run of chosen steps keeps the results of the others
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Face-based pressure force of the two-fluid model (D555). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    tests = ["cargo", "test", *cargo, "-p"]
    faces, cells, wave = work / "settling", work / "settling_cell", work / "sloshing"
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "kernel tests of the two-fluid model",
            [*tests, "foehncraft-kernels", "--lib", "--", "twofluid::", "entry::"],
            frame.tests(22),
        )
        step(
            "two-fluid case tests (old and new)",
            [*tests, "foehncraft-flow", "--test", "flow2", "--", "twofluid::"],
            frame.tests(19),
        )
        layers = [foehn, "flow", f"{CASES}two_fluid_oil_water_layers.toml", "--out"]
        step("oil and water come to rest", [*layers, str(faces)], still(faces), fresh=["settling"])
        step(
            "the same with the force of the cells",
            [*layers, str(cells), "--set", "two_fluid.pressure_force=cell"],
            stirred(cells, faces),
            fresh=["settling_cell"],
            needs=["settling"],
        )
        step(
            "air over water sloshes",
            [foehn, "flow", f"{CASES}two_fluid_sloshing_layers.toml", "--out", str(wave)],
            swings(wave),
            fresh=["sloshing"],
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        plot = [sys.executable, "-m", "tools.plot.two_fluid"]
        step(
            "pictures",
            [
                [*plot, "layers", str(pictures), str(faces), str(cells)],
                [*plot, "sloshing", str(pictures), str(wave)],
            ],
            drawn(pictures, ["two_fluid_layers.png", "two_fluid_sloshing.png"]),
            needs=["settling", "settling_cell", "sloshing"],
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
