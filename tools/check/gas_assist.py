"""One command that checks gas assisted moulding (step 41, stage P8) on this
machine.

    python3 tools/check/gas_assist.py

It builds foehn, runs the test of the feature, lets a finger of gas push a
thick melt out of a flat channel at three capillary numbers and out of a
round one at two, compares the skin that stays on the wall with the
published ones (Halpern & Gaver 1994; the measurements of Taylor 1961 in the
form of Aussillous & Quere 2000), and draws the picture of the gallery
entry. One line per step: PASS or FAIL and the numbers that matter. The whole
output of a step is kept in target/gas-assist-check/NN-step.log, the results
below the same folder. The last line says whether every step passed; the exit
status is 0 only then. It writes only below target/.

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

CASES = "examples/cases/flow/"
# channel, speed on the axis of the gas pin (m/s), surface tension (N/m), time
# step (s): a third of viscosity times cell over surface tension at the most
RUNS = {
    "slit_1": ("slit", 0.15, 200.0, 5e-5),
    "slit_2": ("slit", 0.11, 50.0, 1e-4),
    "slit_3": ("slit", 0.11, 16.0, 1e-4),
    "tube_1": ("tube", 0.21, 250.0, 5e-5),
    "tube_2": ("tube", 0.21, 80.0, 1e-4),
}
# the end of a run and the time between its field files (s)
END, EVERY, VISCOSITY = 0.05, 0.01, 1000.0
# the skin is read this far behind the tip (m): 2 to 2.5 half gaps
BEHIND = (2.0e-3, 2.5e-3)
# set before these runs: the share of the published skin, and of the volume
BAND, VOLUME = 0.10, 1e-6


def published(channel, ca):
    """The share of the section that stays melt."""
    import numpy as np

    if channel == "slit":
        return 0.417 * (1 - np.exp(-1.69 * ca**0.5025))
    film = 1.34 * ca ** (2 / 3) / (1 + 3.35 * ca ** (2 / 3))
    return 1 - (1 - film) ** 2


def section(path):
    """x, y (m) and the share of melt on the block of cells of one file."""
    import h5py
    import numpy as np

    with h5py.File(path) as f:
        g = f["VTKHDF"]["internal"]
        a, p, n, o = (g[k][:] for k in ("CellData/volume_fraction", "Points", "Connectivity", "Offsets"))
    c = np.add.reduceat(p[n], o[:-1], axis=0) / np.diff(o)[:, None]
    x, y = (np.unique(np.round(c[:, i], 7)) for i in range(2))
    if len(x) * len(y) != len(a):
        # (the axis of a wedge: the last cells are prisms with a centre of their own)
        order = np.lexsort((np.round(c[:, 0], 7), np.round(c[:, 1], 6)))
        nx = int(np.argmax(np.diff(c[order, 0]) < 0)) + 1
        return c[order, 0][:nx], c[order, 1][::nx], a[order].reshape(-1, nx).T
    out = np.empty((len(x), len(y)))
    out[np.searchsorted(x, np.round(c[:, 0], 7)), np.searchsorted(y, np.round(c[:, 1], 7))] = a
    return x, y, out


def finger(folder, channel):
    """Speed of the tip (m/s) and share of melt behind it, over the last
    piece of the run."""
    import numpy as np

    tips = []
    for path in sorted(Path(folder).glob("fields_0*.vtkhdf"))[-2:]:
        x, y, a = section(path)
        i = int(np.argmax(a[:, 0] > 0.5))
        tips.append(x[i - 1] + (0.5 - a[i - 1, 0]) / (a[i, 0] - a[i - 1, 0]) * (x[i] - x[i - 1]))
    w = y if channel == "tube" else np.ones_like(y)
    share = (a * w).sum(axis=1) / w.sum()
    there = (x > tips[1] - BEHIND[1]) & (x < tips[1] - BEHIND[0])
    return (tips[1] - tips[0]) / EVERY, float(share[there].mean())


def kept(folder):
    """The largest change of melt in the channel plus melt that has left it,
    over the melt of the first step."""
    with open(Path(folder) / "vof.csv") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    whole = [float(r["volume"]) + float(r["volume_out"]) for r in rows]
    return max(abs(v / whole[0] - 1) for v in whole)


def skins(work, channel):
    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        ok, words, worst = True, [], 0.0
        for name, (kind, _, sigma, _) in RUNS.items():
            if kind != channel:
                continue
            speed, found = finger(work / name, kind)
            ca = VISCOSITY * speed / sigma
            want = published(kind, ca)
            ok &= abs(found / want - 1) <= BAND
            worst = max(worst, kept(work / name))
            words.append(f"{100 * found:.1f} % ({100 * want:.1f}) at Ca {ca:.2f}")
        return ok and worst < VOLUME, "melt left behind (published): " + ", ".join(words) + f"; volume to {worst:.0e}"

    return judge


def run(foehn, work, name):
    channel, speed, sigma, step = RUNS[name]
    return [foehn, "flow", f"{CASES}gas_assist_{channel}.toml", "--out", str(work / name),
            "--set", f"constants.V={speed}", "--set", f"vof.surface_tension={sigma}", "--set", f"time.time_step={step}",
            "--set", f"time.steps={round(END / step)}", "--set", f"output.fields_every={round(EVERY / step)}"]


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
    work = frame.WORK = frame.TARGET / "gas-assist-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"Gas assist check (step 41, stage P8). Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "test of the feature",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "the_whole_stress"],
            frame.tests(1),
        )
        for channel, title in (("slit", "flat channel"), ("tube", "round channel")):
            names = [n for n in RUNS if RUNS[n][0] == channel]
            step(f"skin in a {title}", [run(foehn, work, n) for n in names], skins(work, channel), fresh=names)
        picture = work / "gas_assist.png"
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.gas_assist", str(picture), str(work)],
            drawn(picture),
            needs=list(RUNS),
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
