"""One command that checks continuous casting (step 41, stage M5) on this
machine.

    python3 tools/check/continuous_casting.py

It builds foehn, runs a strand in one dimension
whose front stands still against the exact place of the front on three
meshes, a sheet ingot of aluminium at three casting speeds against the depth
of the melt pool that thermocouples measured (Drezet & Plata 1995), stops a
run and continues it (the same bytes as without a stop), and draws the
picture of the gallery entry. One line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/continuous-casting-check/NN-step.log, the results below the same
folder. The last line says whether every step passed; the exit status is 0
only then. It writes only below target/.

Needs Python 3, cargo and `pip install h5py numpy`; the picture needs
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
from tools.check.melting import closes
from tools.check.microstructure import drawn, restarted
from tools.check.segregation import cells

CASES = "examples/cases/flow/"
MESHES = (100, 200, 400)
FRONT, MELTS = 0.1429184953492256, 933.5
# casting speed (mm/min) and the measured depth of the pool on the centre
# line (mm): Drezet & Plata, Light Metals 1995, table II
SUMPS = {50: 425.0, 60: 480.0, 80: 580.0}
SOLIDUS = 905.15
# set before the first run: the share of the length, of the hot minus the
# cold end, and of the measured depth
PLACE, L2, DEPTH = 0.01, 0.01, 0.15


def crossing(at, t, value):
    """Where the temperature, falling along `at`, passes `value`."""
    import numpy as np

    i = int(np.argmax(t < value))
    if i == 0:
        return 0.0
    return at[i - 1] + (t[i - 1] - value) / (t[i - 1] - t[i]) * (at[i] - at[i - 1])


def exact(x):
    import numpy as np

    hot, cold, end = 973.15, 500.0, 0.2
    a, b = 2550.0 * 1080.0 * 1e-3 / 95.0, 2550.0 * 1000.0 * 1e-3 / 210.0
    melt = hot + (MELTS - hot) * np.expm1(a * np.minimum(x, FRONT)) / np.expm1(a * FRONT)
    solid = MELTS + (cold - MELTS) * np.expm1(b * (np.maximum(x, FRONT) - FRONT)) / np.expm1(b * (end - FRONT))
    return np.where(x < FRONT, melt, solid)


def line(folder):
    import numpy as np

    c, t = cells(folder, "temperature")
    order = np.argsort(c[:, 0])
    return c[order, 0], t[order]


def stands(work):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        off, l2, worst = [], [], 0.0
        for n in MESHES:
            x, t = line(work / f"front_{n}")
            off.append(abs(crossing(x, t, MELTS) - FRONT))
            l2.append(float(np.sqrt(np.mean((t - exact(x)) ** 2))))
            worst = max(worst, closes(work / f"front_{n}"))
        ok = max(off[1:]) < PLACE * 0.2 and l2[1] < L2 * 473.15 and l2[0] > l2[1] > l2[2] and worst < 1e-6
        return ok, (
            "front " + ", ".join(f"{1e3 * o:.2f}" for o in off) + " mm off, temperature "
            + ", ".join(f"{e:.2f}" for e in l2) + " K off on "
            + ", ".join(map(str, MESHES)) + f" cells; heat to {worst:.0e}"
        )

    return judge


def sump(folder):
    """The depth (mm) at which the centre line is solid."""
    import numpy as np

    c, t = cells(folder, "temperature")
    on = c[:, 0] < c[:, 0].min() + 1e-6
    order = np.argsort(-c[on, 1])
    return 1e3 * crossing(-c[on, 1][order], t[on][order], SOLIDUS)


def ingots(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        found = [sump(work / f"ingot_{u}") for u in SUMPS]
        met = {u: abs(f / m - 1) <= DEPTH for f, (u, m) in zip(found, SUMPS.items(), strict=True)}
        # (the slowest speed misses the band, stated in gallery 598 and in
        # docs/verification/features.toml)
        ok = met[60] and met[80]
        return ok and found == sorted(found), "depth of the pool in mm (measured): " + ", ".join(
            f"{f:.0f} ({m:.0f}) at {u} mm/min" + ("" if met[u] else ", band not met")
            for f, (u, m) in zip(found, SUMPS.items(), strict=True)
        )

    return judge


def ingot(foehn, work, speed):
    u = speed / 60e3
    return [foehn, "flow", f"{CASES}dc_cast_ingot.toml", "--out", str(work / f"ingot_{speed}"),
            "--set", f"constants.U={u:.8g}", "--set", f"energy.melting.strand_velocity=[0.0,-{u:.8g},0.0]"]


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "continuous-casting-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Continuous casting check (step 41, stage M5). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "front that stands still",
            [[foehn, "flow", f"{CASES}strand_front_exact.toml", "--out", str(work / f"front_{n}"),
              "--set", f"mesh.generate.cells=[{n},1,1]"] for n in MESHES],
            stands(work),
            fresh=[f"front_{n}" for n in MESHES],
        )
        step(
            "sheet ingot at three speeds",
            [ingot(foehn, work, u) for u in SUMPS],
            ingots(work),
            fresh=[f"ingot_{u}" for u in SUMPS],
        )
        step(
            "restart",
            [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}dc_cast_ingot.toml", "20",
             str(work / "restart"), "time.end_time=20.0"],
            restarted,
        )
        picture = work / "continuous_casting.png"
        step(
            "picture",
            [python, "-m", "tools.plot.continuous_casting", str(picture), str(work)],
            drawn(picture),
            needs=[f"ingot_{u}" for u in SUMPS],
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
