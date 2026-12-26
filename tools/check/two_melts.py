"""One command that checks two melts in one mould (step 41, stage P8) on this
machine.

    python3 tools/check/two_melts.py

It builds foehn, runs the test of the feature, lets two melts with two
viscosity laws flow in layers on three meshes and compares the profile with
the exact one, pushes a core melt into a slit full of skin melt at three
ratios of the viscosities, the middle one with an exact boundary between the
melts, and draws the picture of the gallery entry. One line per step: PASS or
FAIL and the numbers that matter. The whole output of a step is kept in
target/two-melts-check/NN-step.log, the results below the same folder. The
last line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy`; the picture needs
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import csv
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.gas_assist import section

CASES = "examples/cases/flow/"
# layers: half height, half height of the core (m), pressure gradient (Pa/m),
# consistency (Pa s^n) and index of core and skin
HALF, CORE, GRADIENT = 1e-3, 0.5e-3, 2e7
LAWS = ((5000.0, 0.4), (2000.0, 0.6))
MESHES = (20, 40, 80)
# core melt: speed in the middle (m/s), time (s), viscosity over that of the skin
SPEED, END = 0.1, 0.09
RATIOS = {"thin": 0.1, "same": 1.0, "thick": 10.0}
# set before the first run: the profile of the finest mesh (share of the
# largest speed), the boundary of the melts (share of its way), the volume
PROFILE, LINE, VOLUME = 0.02, 0.03, 1e-6


def exact(y):
    """The speed (m/s) of the layers at the distance `y` from the middle."""
    import numpy as np

    (k1, n1), (k2, n2) = LAWS
    m1, m2 = 1 + 1 / n1, 1 + 1 / n2

    def skin(y):
        return (GRADIENT / k2) ** (1 / n2) * (HALF**m2 - y**m2) / m2

    def core(y):
        return (GRADIENT / k1) ** (1 / n1) * (CORE**m1 - y**m1) / m1

    return np.where(y > CORE, skin(np.maximum(y, CORE)), skin(CORE) + core(np.minimum(y, CORE)))


def profile(folder):
    """y (m) and speed (m/s) of the cells of one column."""
    import h5py
    import numpy as np

    with h5py.File(Path(folder) / "fields.vtkhdf") as f:
        g = f["VTKHDF"]["internal"]
        u, p, n, o = (g[k][:] for k in ("CellData/velocity", "Points", "Connectivity", "Offsets"))
    c = np.add.reduceat(p[n], o[:-1], axis=0) / np.diff(o)[:, None]
    on = c[:, 0] < c[:, 0].min() + 1e-9
    order = np.argsort(c[on, 1])
    return c[on, 1][order], u[on, 0][order]


def layers(work):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        off = []
        for n in MESHES:
            y, u = profile(work / f"layers_{n}")
            off.append(float(np.abs(u - exact(y)).max() / exact(0.0)))
        return off[-1] < PROFILE and off[0] > off[-1], (
            "largest error of the speed " + ", ".join(f"{100 * e:.2f}" for e in off)
            + " % on " + ", ".join(map(str, MESHES)) + " cells"
        )

    return judge


def boundary(folder):
    """y (m) and the place (m) of the boundary of the melts per row."""
    import numpy as np

    x, y, a = section(max(Path(folder).glob("fields_0*.vtkhdf")))
    # the length of core melt in a row
    return y, (a * np.gradient(x)[:, None]).sum(axis=0), a, x


def kept(folder):
    """Core melt in the slit plus what has left it, over the core melt."""
    with open(Path(folder) / "vof.csv") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    first = float(rows[0]["volume"]) + float(rows[0]["volume_out"])
    whole = [float(r["volume"]) + float(r["volume_out"]) - first for r in rows]
    return max(abs(v) for v in whole) / float(rows[-1]["volume"])


def pushed(work):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        y, at, _, _ = boundary(work / "same")
        way = SPEED * END
        want = way * (1 - (y / HALF) ** 2)
        # the row at the wall moves by less than a cell
        off = float(np.abs(at - want)[:-1].max() / way)
        tips = {n: 1e3 * float(boundary(work / n)[1][0]) for n in RATIOS}
        worst = max(kept(work / n) for n in RATIOS)
        ok = off < LINE and tips["thin"] > tips["same"] > tips["thick"] and worst < VOLUME
        return ok, (
            f"same viscosity: boundary within {100 * off:.2f} % of its way; tip at "
            + ", ".join(f"{tips[n]:.2f} mm (core {RATIOS[n]:g} times as thick)" for n in RATIOS)
            + f"; volume to {worst:.0e}"
        )

    return judge


def variant(work, name):
    """The case with the core of `RATIOS[name]` times the viscosity (its
    first `consistency`)."""
    text = (REPO / CASES / "two_melts_core.toml").read_text()
    path = work / f"{name}.toml"
    path.write_text(text.replace("consistency = 1000.0", f"consistency = {1000.0 * RATIOS[name]}", 1))
    return str(path)


def drawn(picture):
    def judge(status, out, err):
        return status == 0 and picture.exists(), (
            f"{frame.shown(picture)}" if status == 0 else frame.last_line(out + err)
        )

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    build = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / build / "foehn")
    cargo = ["--locked", "--release"] if build == "release" else ["--locked", "--profile", build]
    work = frame.WORK = frame.TARGET / "two-melts-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Two melts check (step 41, stage P8). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "test of the feature",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "two_melts"],
            frame.tests(1),
        )
        step(
            "two laws in layers",
            [[foehn, "flow", f"{CASES}two_melts_layers.toml", "--out", str(work / f"layers_{n}"),
              "--set", f"mesh.generate.cells=[2,{n},1]"] for n in MESHES],
            layers(work),
            fresh=[f"layers_{n}" for n in MESHES],
        )
        step(
            "core pushed into skin",
            [[foehn, "flow", variant(work, name), "--out", str(work / name)] for name in RATIOS],
            pushed(work),
            fresh=list(RATIOS),
        )
        picture = work / "two_melts.png"
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.two_melts", str(picture), str(work)],
            drawn(picture),
            needs=[*RATIOS, *(f"layers_{n}" for n in MESHES)],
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
