"""One command that checks the flow laws of pastes (step 41, D676) on this
machine.

    python3 tools/check/paste.py

It builds foehn, runs the tests of the laws, presses a paste through a slit
with four laws (Herschel-Bulkley, Casson, Cross, Carreau-Yasuda) against the
exact profile on three meshes each, drags a layer of paste under a thinner
liquid, presses a dab of paste flat between two plates against the force of a
thin layer with a yield stress, and draws the pictures of the gallery entry.
One line per step: PASS or FAIL and the numbers that matter. The whole output
of a step is kept in target/paste-check/NN-step.log, the results below the
same folder. The last line says whether every step passed; the exit status is
0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install numpy`; the pictures need h5py and
matplotlib. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas).

The numbers are judged against exact solutions, never against stored ones.
"""

import math
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.compression import rows
from tools.check.rheology import second_order

CASES = "examples/cases/flow/"
# the laws of the slit: the keys that take the place of those of the case
LAWS = {
    "herschel_bulkley": {"yield_stress": 100.0, "consistency": 20.0, "index": 0.5},
    "casson": {"yield_stress": 100.0, "plastic_viscosity": 2.0},
    "cross": {"zero_shear": 200.0, "critical_stress": 50.0, "index": 0.3, "infinite_shear": 2.0},
    "carreau_yasuda": {"zero_shear": 200.0, "time": 2.0, "index": 0.4, "infinite_shear": 2.0, "transition": 1.5},
}
# the press: gap and radius at the start (m), speed (m/s), time (s), half
# angle of the wedge, the paste (Pa, Pa s^n, index)
GAP, RADIUS, SPEED, END, HALF = 4e-4, 0.01, 4e-4, 0.5, math.radians(2.0)
PASTE = (200.0, 100.0, 0.5)
# the bands of compression.py, which were set before this case was there
FORCE, VOLUME = 0.06, 1e-6
# the mean of so many time steps: single ones scatter
MEAN = 10
# the layers: cells over the height, exact stress at the wall (Pa), its area
LAYERS, STRESS, AREA = (17, 33, 65), 0.2, 24.0


def gap(t):
    return GAP - SPEED * t


def radius(t):
    return RADIUS * math.sqrt(GAP / gap(t))


def wall_stress(mean, h, paste=PASTE):
    """Stress at the wall (Pa) of a Herschel-Bulkley fluid that flows with the
    mean speed `mean` (m/s) between plates `h` (m) apart."""
    y, k, n = paste

    def speed(tau):
        plug = y / tau
        return (h / 2 * (tau / k) ** (1 / n) * (1 - plug) ** (1 / n + 1) * n / (n + 1)
                * (1 - n / (2 * n + 1) * (1 - plug)))

    low, high = y, 2 * y + 1.0
    while speed(high) < mean:
        high *= 2
    for _ in range(100):
        mid = 0.5 * (low + high)
        low, high = (mid, high) if speed(mid) < mean else (low, mid)
    return high


def force(t, parts=400):
    """Force (N) of the thin layer on the whole disc after `t` seconds."""
    h, d = gap(t), radius(t) / parts
    return sum(math.pi * r * r * 2 * wall_stress(SPEED * r / (2 * h), h) / h * d
               for r in ((i + 0.5) * d for i in range(parts)))


def pressed(folder):
    """Time (s) and force of the paste on the upper plate (N), for the whole
    disc, as means of `MEAN` time steps."""
    r = rows(Path(folder) / "forces.csv")
    full = [(x["time"], x["xmax_fx"] * math.pi / math.tan(HALF)) for x in r]
    return [tuple(sum(c) / MEAN for c in zip(*full[i:i + MEAN])) for i in range(0, len(full) - MEAN + 1, MEAN)]


def squeezed(folder):
    """The force over the stroke, the first tenth left out: the dab starts as
    a cylinder."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        f = [(t, x, force(t)) for t, x in pressed(folder) if t > END / 10]
        worst = max(abs(x / e - 1) for _, x, e in f)
        mean = sum(x / e - 1 for _, x, e in f) / len(f)
        v = rows(Path(folder) / "vof.csv")
        lost = abs(v[-1]["volume"] / v[0]["volume"] - 1)
        return worst <= FORCE and lost < VOLUME, (
            f"{f[-1][1]:.0f} N at the end (exact {f[-1][2]:.0f}), {100 * mean:+.1f} % on average and at most "
            f"{100 * worst:.1f} % off, volume to {lost:.0e}"
        )

    return judge


def dragged(work):
    """The stress of two layers comes closer to the exact one with the cell
    size: the cell that the surface cuts has one viscosity for both."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        off = [rows(work / f"layers_{n}" / "forces.csv")[-1]["ymin_fx"] / AREA / STRESS - 1 for n in LAYERS]
        ok = all(1.7 < a / b < 2.3 for a, b in zip(off, off[1:])) and 0 < off[-1] < 0.03
        return ok, "stress " + ", ".join(f"{100 * x:+.1f} %" for x in off) + " off on " + "/".join(map(str, LAYERS)) + " cells"

    return judge


def drawn(folder):
    def judge(status, out, err):
        files = sorted(folder.glob("paste_*.png"))
        ok = status == 0 and len(files) == 2 and all(f.stat().st_size > 10_000 for f in files)
        return ok, ", ".join(str(frame.shown(f)) for f in files) if ok else frame.last_line(out + err)

    return judge


def law_case(work, name):
    """The slit with the law `name`."""
    text = (REPO / CASES / "paste_slit.toml").read_text(encoding="utf-8")
    start, end = text.index('model = "'), text.index("max = ")
    keys = "".join(f"{k} = {v}\n" for k, v in LAWS[name].items())
    path = work / f"{name}.toml"
    path.write_text(f'{text[:start]}model = "{name}"\n{keys}{text[end:]}', encoding="utf-8")
    return str(path)


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "paste-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Check of the flow laws of pastes (step 41). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "formulas of the laws and of the exact profile, unit tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "rheology::", "analytic::"],
            frame.tests(11),
        )
        step(
            "viscosity law tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "rheology::"],
            frame.tests(5),
        )
        for name in LAWS:
            step(
                f"exact slit profile, {name}",
                [foehn, "flow", law_case(work, name), "--out", str(work / name)],
                second_order(work / name),
                fresh=[name],
            )
        step(
            "paste dragged by a thinner liquid",
            [[foehn, "flow", f"{CASES}paste_under_oil.toml", "--out", str(work / f"layers_{n}"),
              "--set", f"mesh.generate.cells=[4, {n}, 1]"] for n in LAYERS],
            dragged(work),
            fresh=[f"layers_{n}" for n in LAYERS],
        )
        step(
            "force of the press",
            [foehn, "flow", f"{CASES}paste_press.toml", "--out", str(work / "press")],
            squeezed(work / "press"),
            fresh=["press"],
        )
        pictures = work / "pictures"
        pictures.mkdir(exist_ok=True)
        step(
            "pictures",
            [
                *([foehn, "flow", law_case(work, name), "--out", str(work / f"show_{name}"),
                   "--set", "verification.levels=[1]"] for name in LAWS),
                [sys.executable, "-m", "tools.plot.paste", str(pictures), str(work)],
            ],
            drawn(pictures),
            fresh=[f"show_{name}" for name in LAWS],
            needs=[*LAWS, "press"],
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
