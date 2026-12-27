"""One command that checks resin infusion (step 41, stage P8) on this machine.

    python3 tools/check/infusion.py

It builds foehn, runs the test of the feature, presses resin through a strip
of dry fibres on three meshes and spreads it from a round gate, compares both
fronts with the exact ones, fills a plate with a gap along one edge and draws
the picture of the gallery entry. One line per step: PASS or FAIL and the
numbers that matter. The whole output of a step is kept in
target/infusion-check/NN-step.log, the results below the same folder. The
last line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3 and cargo; the picture needs `pip install h5py numpy
matplotlib`. `--profile ci` takes the build profile of the CI in place of the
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
# viscosity of resin and air (Pa s), permeability (m2), porosity, drop (Pa)
MU1, MU2, K, PHI, DP = 0.1, 1e-4, 1e-10, 0.5, 1e5
# strip: length, start, section (m, m2); radial: gate, rim, start (m)
LENGTH, START, SECTION = 0.3, 0.02, 1e-4
GATE, RIM, FIRST = 0.01, 0.2, 0.02
# strip cells: time step (s)
MESHES = {75: 0.2, 150: 0.1, 300: 0.05}
# set before the first run: 1 % of the length of the strip, of the radius of
# the plate, and the balance of the volume
STRIP, RADIAL, VOLUME = 0.003, 0.0019, 1e-6


def strip_front(t):
    """The exact front (m) after `t` seconds."""
    a, b = (MU1 - MU2) / 2, MU2 * LENGTH
    c = -(a * START**2 + b * START + K * DP * t / PHI)
    return (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a)


def radial_front(t, steps=20000):
    """The exact radius (m) after `t` seconds, by Runge-Kutta steps."""

    def rate(r):
        return K * DP / PHI / (r * (MU1 * math.log(r / GATE) + MU2 * math.log(RIM / r)))

    r, dt = FIRST, t / steps
    for _ in range(steps):
        a = rate(r)
        b = rate(r + dt * a / 2)
        c = rate(r + dt * b / 2)
        d = rate(r + dt * c)
        r += dt * (a + 2 * b + 2 * c + d) / 6
    return r


def rows(folder):
    with open(Path(folder) / "vof.csv") as f:
        return [{k: float(v) for k, v in r.items() if v} for r in csv.DictReader(x for x in f if not x.startswith("#"))]


def strip_of(row):
    return row["volume"] / SECTION


def radius_of(row):
    # a wedge of 4 degrees, 1 mm thick; its faces are planes
    return math.sqrt(GATE**2 + row["volume"] / (1e-3 * math.tan(math.radians(2.0))))


def worst(folder, front, exact):
    """The largest distance from the exact front (m) and the last two fronts."""
    r = rows(folder)
    off = max(abs(front(x) - exact(x["time"])) for x in r)
    return off, front(r[-1]), exact(r[-1]["time"])


def strips(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        off = {n: worst(work / f"strip_{n}", strip_of, strip_front) for n in MESHES}
        ok = max(o[0] for o in off.values()) <= STRIP and off[300][0] < off[75][0]
        return ok, "largest error of the front: " + ", ".join(
            f"{1e3 * o[0]:.2f} mm on {n} cells" for n, o in off.items()
        ) + f"; end {1e3 * off[150][1]:.1f} mm (exact {1e3 * off[150][2]:.1f})"

    return judge


def radial(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        off, end, want = worst(work / "radial", radius_of, radial_front)
        return off <= RADIAL, f"largest error {1e3 * off:.2f} mm; end {1e3 * end:.1f} mm (exact {1e3 * want:.1f})"

    return judge


def plate(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        r = rows(work / "plate")
        # what came in through the gate less what left at the vent
        off = max(abs(x["volume"] + x["volume_out"] - r[0]["volume"] - r[0]["volume_out"]) for x in r) / r[-1]["volume"]
        return off < VOLUME, f"resin in the fibres {1e6 * PHI * r[-1]['volume']:.1f} ml, balance to {off:.0e}"

    return judge


def run(foehn, work, case, name, *sets):
    out = [foehn, "flow", f"{CASES}infusion_{case}.toml", "--out", str(work / name)]
    for s in sets:
        out += ["--set", s]
    return out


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
    work = frame.WORK = frame.TARGET / "infusion-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Resin infusion check (step 41, stage P8). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "test of the feature",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "the_drag_adds_up"],
            frame.tests(1),
        )
        names = [f"strip_{n}" for n in MESHES]
        step(
            "front in a strip",
            [run(foehn, work, "strip", f"strip_{n}", f"mesh.generate.cells=[{n},1,1]", f"time.time_step={dt}")
             for n, dt in MESHES.items()],
            strips(work),
            fresh=names,
        )
        step("front from a round gate", run(foehn, work, "radial", "radial"), radial(work), fresh=["radial"])
        step("plate with a gap", run(foehn, work, "plate", "plate"), plate(work), fresh=["plate"])
        picture = work / "infusion.png"
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.infusion", str(picture), str(work)],
            drawn(picture),
            needs=[*names, "radial", "plate"],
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
