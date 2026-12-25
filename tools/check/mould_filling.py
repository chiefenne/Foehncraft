"""One command that checks the mould filling (step 41, stage P2) on this
machine.

    python3 tools/check/mould_filling.py

It builds foehn, runs the tests of the feature, fills the slit with the
power-law melt on three meshes and compares the pressure gradient behind
the front with the exact one, fills the cold slit with the hot melt and the
thin cavity around the core pin, and draws the pictures of the gallery
entry. One line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/mould-filling-check/NN-step.log,
the results below the same folder. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the pictures need `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas). About 20 minutes on
one thread after the build.

The numbers are judged against the exact solution and the bands below,
never against stored ones.
"""

import csv
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"
# the slit and its melt (mould_filling_slit.toml)
HEIGHT, DEPTH, START, SPEED = 0.002, 0.001, 0.002, 0.2
CONSISTENCY, INDEX = 2000.0, 0.5
GRADIENT = (
    CONSISTENCY
    * ((2 * INDEX + 1) / INDEX * SPEED) ** INDEX
    / (HEIGHT / 2) ** (INDEX + 1)
)
# cells across the slit, time step, and the two step counts 0.02 s apart
MESHES = ((8, 4.0e-4, 150, 200), (12, 2.0e-4, 300, 400), (16, 2.0e-4, 300, 400))
# the largest error of the gradient per mesh (found: -2.9 %, -1.4 %, -0.8 %)
BANDS = {8: 0.06, 12: 0.03, 16: 0.015}


def table(folder, name):
    with open(Path(folder) / name, encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def gate(folder):
    """The mean pressure at the inlet (Pa)."""
    with open(Path(folder) / "boundaries.csv", encoding="utf-8") as f:
        rows = [line for line in f if not line.startswith("#")]
    head = rows[0].strip().split(",")
    for row in rows[1:]:
        cells = row.strip().split(",")
        if cells[0] == "xmin":
            return float(cells[head.index("mean_pressure")])
    raise ValueError(f"no boundary xmin in {folder}/boundaries.csv")


def filled(work, cells, dt, early, late):
    """Front and volume as they came in, and the exact gradient between the
    two times."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        low, high = (work / f"slit_{cells}_{n}" for n in (early, late))
        last = table(high, "vof.csv")[-1]
        length = START + SPEED * dt * late
        volume = float(last["volume"]) / (length * HEIGHT * DEPTH) - 1.0
        front = float(last["x_max"]) - length
        found = (gate(high) - gate(low)) / (SPEED * dt * (late - early))
        error = found / GRADIENT - 1.0
        width = 0.04 / (10 * cells)
        ok = abs(volume) < 1e-6 and abs(front) < width and abs(error) < BANDS[cells]
        return ok, (
            f"gradient {found:.4e} Pa/m, exact {GRADIENT:.4e} ({100 * error:+.2f} %, band {100 * BANDS[cells]:.1f} %); "
            f"front {1e3 * front:+.3f} mm from its place; volume {volume:+.1e}"
        )

    return judge


def frozen(folder):
    """The melt at the cold walls stands at the cap of its viscosity (at rest
    3 to 10 mm from the gate, where it has cooled), the middle stays at the melt temperature, and the gate pressure lies above
    that of the exact gradient of no law (it needs more than 20 bar)."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        from tools.plot.mould_filling import layer

        _, data, centre = layer(str(folder))
        melt = np.asarray(data["volume_fraction"]) >= 0.5
        eta = np.asarray(data["viscosity"])[melt]
        t = np.asarray(data["temperature"])[melt]
        speed = np.asarray(data["speed"])[melt]
        y = centre[melt, 1]
        wall = (y < 0.13) | (y > 1.87)
        behind = (centre[melt, 0] > 3.0) & (centre[melt, 0] < 10.0)
        still = float(speed[wall & behind].max())
        pressure = gate(folder)
        ok = bool(
            eta.max() > 5e4
            and still < 0.01
            and abs(t.max() - 503.15) < 0.5
            and t.min() < 420.0
            and pressure > 2.0e6
        )
        return ok, (
            f"viscosity {eta.min():.0f} to {eta.max():.0f} Pa s, the wall layer moves at most {still:.4f} m/s, "
            f"melt {t.min() - 273.15:.0f} to {t.max() - 273.15:.0f} °C, gate pressure {pressure / 1e5:.1f} bar"
        )

    return judge


def met(folder):
    """The cavity is filled up to the front, behind the pin too, and the
    notch of the fill time behind the pin is there: the cell on the line
    behind the pin is reached later than the cells 4 mm to its sides."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        import numpy as np

        from tools.plot.mould_filling import layer

        _, data, centre = layer(str(folder))
        t = np.asarray(data["fill_time"])

        def at(x, y):
            return float(
                t[np.argmin((centre[:, 0] - x) ** 2 + (centre[:, 1] - y) ** 2)]
            )

        behind, sides = at(29.0, 13.0), 0.5 * (at(29.0, 9.0) + at(29.0, 17.0))
        empty = int(np.sum((t < 0.0) & (centre[:, 0] < 50.0)))
        ok = empty == 0 and behind > sides + 0.005
        return ok, (
            f"{empty} cells without melt behind the front; 2 mm behind the pin the melt comes at {behind:.3f} s, "
            f"4 mm to the sides at {sides:.3f} s; gate pressure {gate(folder) / 1e5:.1f} bar"
        )

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("mould_filling_*.png"))
        ok = (
            status == 0
            and len(files) == 3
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
    work = frame.WORK = frame.TARGET / "mould-filling-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(
        f"Mould filling check (step 41, stage P2). Logs and results: {frame.shown(work)}/.\n"
    )
    python = sys.executable
    step = frame.step
    if step(
        "build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built
    ):
        step(
            "viscosity law and filling tests",
            [
                "cargo",
                "test",
                *cargo,
                "-p",
                "foehncraft-flow",
                "--test",
                "flow2",
                "--",
                "rheology::",
            ],
            frame.tests(8),
        )
        slit = f"{CASES}mould_filling_slit.toml"
        for cells, dt, early, late in MESHES:
            runs, names = [], []
            for n in (early, late):
                name = f"slit_{cells}_{n}"
                names.append(name)
                runs.append([
                    foehn, "flow", slit, "--out", str(work / name),
                    "--set", f"mesh.generate.cells=[{10 * cells},{cells},1]",
                    "--set", f"time.time_step={dt}", "--set", f"time.steps={n}",
                ])  # fmt: skip
            step(
                f"exact pressure gradient, {cells} cells across",
                runs,
                filled(work, cells, dt, early, late),
                fresh=names,
            )
        step(
            "power-law melt, the whole slit",
            [foehn, "flow", slit, "--out", str(work / "slit")],
            lambda status, out, err: (
                status == 0,
                f"gate pressure {gate(work / 'slit') / 1e5:.2f} bar",
            ),
            fresh=["slit"],
        )
        step(
            "hot melt in the cold slit",
            [
                foehn,
                "flow",
                f"{CASES}mould_filling_cold_slit.toml",
                "--out",
                str(work / "cold"),
            ],
            frozen(work / "cold"),
            fresh=["cold"],
        )
        step(
            "thin cavity with a core pin",
            [
                foehn,
                "flow",
                f"{CASES}mould_filling_pin.toml",
                "--out",
                str(work / "pin"),
            ],
            met(work / "pin"),
            fresh=["pin"],
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [python, "-m", "tools.plot.mould_filling", str(pictures), str(work / "cold"), str(work / "slit"),
             str(work / "pin")],
            drawn(pictures),
            needs=["cold", "slit", "pin"],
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
