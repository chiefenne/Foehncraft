"""One command that checks compression moulding (step 41, stage P8) on this
machine.

    python3 tools/check/compression.py

It builds foehn, presses a round charge of melt flat, once with a constant
viscosity and once with one that thins with the shear rate, compares the force
of the press with the exact one of a thin charge (Stefan 1874, Scott 1931),
and draws the picture of the gallery entry. One line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/compression-check/NN-step.log, the results below the same folder. The
last line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy`; the picture needs
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).
"""

import csv
import math
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"
# height and radius at the start (m), speed (m/s), time (s), half angle of the
# wedge
HEIGHT, RADIUS, SPEED, END, HALF = 2e-3, 0.04, 1e-3, 1.0, math.radians(2.0)
# consistency (Pa s^n) and index of the two melts
MELTS = {"plain": (1000.0, 1.0), "thinning": (5000.0, 0.5)}
# set after trial runs with the plain melt and before any run of the thinning
# one: the force over the second half of the stroke, and the volume
FORCE, VOLUME = 0.06, 1e-6


def height(t):
    return HEIGHT - SPEED * t


def radius(t):
    return RADIUS * math.sqrt(HEIGHT / height(t))


def force(name, t):
    """The exact force (N) on the whole charge after `t` seconds."""
    k, n = MELTS[name]
    return (((2 * n + 1) / n) ** n * 2 * math.pi * k * SPEED**n * radius(t) ** (n + 3)
            / ((n + 3) * height(t) ** (2 * n + 1)))


def rows(path):
    with open(path) as f:
        return [{k: float(v) for k, v in r.items() if v} for r in csv.DictReader(x for x in f if not x.startswith("#"))]


def pressed(folder):
    """Time (s) and force of the melt on the upper half (N), for the whole
    disc: the wedge has plane faces."""
    return [(r["time"], r["xmax_fx"] * math.pi / math.tan(HALF)) for r in rows(Path(folder) / "forces.csv")]


def forces(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        ok, words = True, []
        for name in MELTS:
            f = [(t, x, x / force(name, t) - 1) for t, x in pressed(work / name) if t > END / 2]
            worst = max((abs(e) for _, _, e in f))
            v = rows(work / name / "vof.csv")
            lost = abs(v[-1]["volume"] / v[0]["volume"] - 1)
            ok &= worst <= FORCE and lost < VOLUME
            t, x, _ = f[-1]
            words.append(f"{name} melt {x / 1e3:.1f} kN at the end (exact {force(name, t) / 1e3:.1f}), at most "
                         f"{100 * worst:.1f} % off in the second half, volume to {lost:.0e}")
        return ok, "; ".join(words)

    return judge


def variant(work, name):
    """The case with the melt `name`."""
    k, n = MELTS[name]
    text = (REPO / CASES / "compression_disc.toml").read_text()
    path = work / f"{name}.toml"
    path.write_text(text.replace("consistency = 1000.0", f"consistency = {k}", 1).replace("index = 1.0", f"index = {n}", 1))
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
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "compression-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Compression moulding check (step 41, stage P8). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "force of the press",
            [[foehn, "flow", variant(work, name), "--out", str(work / name)] for name in MELTS],
            forces(work),
            fresh=list(MELTS),
        )
        picture = work / "compression.png"
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.compression", str(picture), str(work)],
            drawn(picture),
            needs=list(MELTS),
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
