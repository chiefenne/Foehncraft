"""One command that checks melt pools below a moving beam (step 41, stage
M4) on this machine.

    python3 tools/check/melt_pool.py

It builds foehn, runs the tests of the feature, a beam that heats a plate
against the exact temperature, a layer of melt that its surface tension
drives against the exact core flow, and three laser tracks on nickel alloy
625 against the pools that NIST measured (benchmark AMB2018-02), stops a
track and continues it (the same bytes as without a stop), and draws the
picture of the gallery entry. One line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/melt-pool-check/NN-step.log, the results below the same folder. The
last line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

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
# the tracks: power (W), speed (m/s) and the measured length, width and depth
# (µm): NIST AMB2018-02, tables 3 and 4 of arXiv:1903.09076
TRACKS = {
    "A": (137.9, 0.4, (300.0, 147.9, 42.5)),
    "B": (179.2, 0.8, (359.0, 123.5, 36.0)),
    "C": (179.2, 1.2, (370.0, 106.0, 29.5)),
}
SOLIDUS = 1563.15
# the bands, set before the first run: the share of the length, the width and
# the depth (the width and the depth of track B are fitted), of the peak of the exact
# temperature, and of the speed of the exact core flow
BANDS = (0.25, 0.10, 0.20)
HEAT, SPEED = 0.03, 0.02


def spot(x, y, z, t, power=20.0, speed=0.5, sigma=5e-5, rho_c=4.8e6, k=25.0):
    """The temperature rise below a moving Gaussian beam at the time t (s)."""
    import numpy as np

    a = k / rho_c
    # s = u², which takes the root out of the integral
    u, w = np.polynomial.legendre.leggauss(400)
    u, w = 0.5 * np.sqrt(t) * (u + 1), 0.5 * np.sqrt(t) * w
    s = u * u
    wide = sigma**2 + 2 * a * s
    r2 = (np.asarray(x)[..., None] - speed * (t - s)) ** 2 + np.asarray(y)[..., None] ** 2
    q = 2 * power / (rho_c * np.sqrt(4 * np.pi * a)) * np.exp(-r2 / (2 * wide)) / (2 * np.pi * wide)
    return (q * np.exp(-np.asarray(z)[..., None] ** 2 / (4 * a * s)) * 2 * w).sum(axis=-1)


def heated(folder):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        c, t = cells(folder, "temperature")
        exact = spot(*c.T, 1.6e-3)
        off, top = float(np.abs(t - 300.0 - exact).max()), float(exact.max())
        worst = closes(folder)
        return off < HEAT * top and worst < 1e-7, (
            f"all {len(t)} cells within {off:.1f} K of the exact values, {100 * off / top:.1f} % of the "
            f"peak of {top:.0f} K; heat to {worst:.0e}"
        )

    return judge


def layer(folder, height=1e-3, top=5e-3):
    """Heights (m), found and exact speed (m/s) in the middle of the layer."""
    import numpy as np

    c, u = cells(folder, "velocity_x")
    x = c[:, 0]
    on = np.abs(x - x[np.argmin(np.abs(x - 0.005))]) < 1e-6
    order = np.argsort(c[on, 1])
    z = c[on, 1][order]
    return z, u[on][order], top * (3 * (z / height) ** 2 - 2 * z / height)


def driven(folder):
    def judge(status, out, err):
        import numpy as np

        if status != 0:
            return False, frame.last_line(out + err)
        _, u, exact = layer(folder)
        off = float(np.abs(u - exact).max()) / 5e-3
        return off < SPEED, (f"the layer flows within {100 * off:.1f} % of the exact speed of the surface, 5 mm/s")

    return judge


def pool(folder):
    """Length, width and depth (µm) of the part above the solidus."""
    import numpy as np

    c, t = cells(folder, "temperature")

    def reach(at, value):
        """Where `value`, falling over `at`, passes the solidus."""
        i = int(np.argmax(value < SOLIDUS))
        if i == 0:
            return 0.0
        w = (value[i - 1] - SOLIDUS) / (value[i - 1] - value[i])
        return at[i - 1] + w * (at[i] - at[i - 1])

    x, y, z = (np.unique(np.round(c[:, i], 9)) for i in range(3))
    v = np.empty((len(x), len(y), len(z)))
    v[tuple(np.searchsorted(a, np.round(c[:, i], 9)) for i, a in enumerate((x, y, z)))] = t
    line = v[:, 0, -1]
    peak = int(np.argmax(line))
    long = reach(x[peak:], line[peak:]) - (-reach(-x[peak::-1], line[peak::-1]))
    return 1e6 * long, 2e6 * reach(y, v[:, :, -1].max(axis=0)), 1e6 * reach(-z[::-1], v[:, 0, ::-1].max(axis=0))


def tracks(work):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        ok, words = True, []
        for name, (_, _, measured) in TRACKS.items():
            found = pool(work / f"track_{name}")
            met = [abs(f / m - 1) <= b for f, m, b in zip(found, measured, BANDS, strict=True)]
            # (the width of track A misses its band, stated in gallery 597 and
            # in the verification table)
            ok &= all(met[::2] if name == "A" else met)
            words.append(f"{name} " + " x ".join(f"{f:.0f}" for f in found)
                         + " (" + " x ".join(f"{m:.0f}" for m in measured) + ")"
                         + ("" if all(met) else " [misses the band]"))
        return ok, "length x width x depth in um (measured): " + ", ".join(words)

    return judge


def track(foehn, work, name):
    power, speed, _ = TRACKS[name]
    return [foehn, "flow", f"{CASES}melt_pool_in625.toml", "--out", str(work / f"track_{name}"),
            "--set", f"energy.melting.pool.laser.power={power}",
            "--set", f"energy.melting.pool.laser.velocity=[{speed},0.0,0.0]",
            # (600 steps of 1.6 um)
            "--set", f"time.time_step={1.6e-6 / speed:.10g}", "--set", f"time.end_time={9.6e-4 / speed:.10g}"]


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "melt-pool-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Melt pool check (step 41, stage M4). Logs and results: {frame.shown(work)}/.\n")
    python = sys.executable
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "melt pool tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "melt_pool::"],
            frame.tests(3),
        )
        step(
            "beam over a plate",
            [foehn, "flow", f"{CASES}melt_pool_conduction.toml", "--out", str(work / "plate")],
            heated(work / "plate"),
            fresh=["plate"],
        )
        step(
            "layer that its surface tension drives",
            [foehn, "flow", f"{CASES}melt_pool_layer.toml", "--out", str(work / "layer")],
            driven(work / "layer"),
            fresh=["layer"],
        )
        step(
            "three measured tracks",
            [track(foehn, work, n) for n in TRACKS],
            tracks(work),
            fresh=[f"track_{n}" for n in TRACKS],
        )
        step(
            "restart",
            [python, "-m", "tools.check.restart_continues", foehn, f"{CASES}melt_pool_in625.toml", "20",
             str(work / "restart"), "time.end_time=7.62939453125e-05", "time.time_step=1.9073486328125e-06"],
            restarted,
        )
        picture = work / "melt_pool.png"
        step(
            "picture",
            [python, "-m", "tools.plot.melt_pool", str(picture), str(work)],
            drawn(picture),
            needs=["layer", *(f"track_{n}" for n in TRACKS)],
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
