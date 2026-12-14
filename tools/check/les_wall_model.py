"""One command that checks wall-modelled large-eddy simulation (step 37,
LES5, D484) on this machine.

    python3 tools/check/les_wall_model.py [--output WM_DIR TSSC_DIR NOWM_DIR] [--figure PREFIX]

It builds foehn, runs the kernel tests of the equilibrium wall model
(U⁺ = y⁺ at the wall, the log slope 1/κ, u_τ from U at the exchange point
back to the profile) and of the column slopes, checks that a broken
`[les.wall_model]` is refused (LES001), runs the channel of
examples/cases/flow/les_channel_wmles_re1000.toml for a short time with
the plain wall model and with the total-shear-stress-conserved correction
(t = 0 to 2: the wall force is that of a wall stress near Dean's value,
not of the unresolved wall gradient) and prints one line per step: PASS
or FAIL and the numbers that matter. The output of each step is kept in
target/les-wall-model-check/. The last line says whether every step
passed; the exit status is 0 only then.

The full runs (t = 160, statistics from t = 80, about 20 to 40 minutes
each on four cores) are not run here. `--output WM_DIR TSSC_DIR NOWM_DIR`
reads their output folders and checks the bands below; `--figure PREFIX`
writes the chart (PREFIX_profiles.png) and the field pictures
(PREFIX_fields.png) of the gallery entry.

The bands come from Dean's correlation and the law of the wall, not from
stored results: with the wall model (plain and tssc) Re_tau within 15 %
of Dean's C_f = 0.073 Re_b^-1/4 (Re_tau 1016 at Re_b 40 000) and U+
within 2 of the log law 2.5 ln y+ + 5.5 above the exchange point
(150 < y+ < 600); the run without a wall model is reported without a band
(its wall stress from the unresolved gradient is far too low).
"""

import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "check"))
from les_statistics import channel, table  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-wall-model-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_channel_wmles_re1000.toml"
NU = 5.0e-5
RE_B = 2.0 / NU
DEAN_RE_TAU = math.sqrt(0.073 * RE_B**-0.25 / 2.0) / NU
WALL_AREA = 2 * math.pi * math.pi

results = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    number = len(results) + 1
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<34} {note}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def tests(status, out, err):
    counts = [int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out + err)]
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out + err))
    return status == 0 and sum(counts) > 0, f"{sum(counts)} passed, {failed} failed"


def refused(status, out, err):
    text = out + err
    reason = next((l.strip() for l in text.splitlines() if "LES001" in l), last_line(text))
    return status != 0 and "LES001" in text, "refused: " + reason[-80:]


def wall_re_tau(folder):
    """Re_tau of the mean wall force of the last quarter of forces.csv
    (both walls)."""
    rows = table(Path(folder) / "forces.csv")
    tail = rows[len(rows) * 3 // 4 :]
    names = [k for k in rows[0] if k.endswith("_fx")]
    force = sum(sum(abs(r[k]) for k in names) for r in tail) / len(tail)
    return math.sqrt(force / (2 * WALL_AREA)) / NU


def short(name, extra):
    path = WORK / f"{name}.toml"
    text = CASE.read_text().replace("end_time = 160.0", "end_time = 2.0").replace("start = 80.0", "start = 1.0")
    text = text.replace("exchange_layer = 3 ", extra + "exchange_layer = 3 ")
    path.write_text(text)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rt = wall_re_tau(WORK / "output" / name)
        return 0.7 * DEAN_RE_TAU < rt < 1.3 * DEAN_RE_TAU, f"Re_tau of the wall force {rt:.0f} (Dean {DEAN_RE_TAU:.0f}; the unresolved gradient alone gives about 700)"

    return step(f"channel t 0..2, {name}", [FOEHN, "flow", str(path), "--quiet"], judge)


def summary(folder):
    """The profile in wall units of the u_tau of the wall force (the
    gradient at the wall of a wall-modelled run is not the wall stress)."""
    c = channel(folder, NU)
    rt = wall_re_tau(folder)
    ut = rt * NU
    prof = [(x["y"] * ut / NU, x["up"] * c["u_tau"] / ut) for x in c["profile"]]
    log = [(yp, up) for yp, up in prof if 150 < yp < 600]
    off = max(abs(up - (2.5 * math.log(yp) + 5.5)) for yp, up in log)
    mean = sum(up - (2.5 * math.log(yp) + 5.5) for yp, up in log) / len(log)
    return c, off, mean, rt


def bands(wm, tssc, nowm):
    notes, ok = [], True
    for label, folder, banded in (("wall model", wm, True), ("tssc", tssc, True), ("no wall model", nowm, False)):
        if not Path(folder).exists():
            notes.append(f"{label}: no output")
            ok = ok and not banded
            continue
        _, off, mean, rt = summary(folder)
        dev = rt / DEAN_RE_TAU - 1
        notes.append(f"{label}: Re_tau {rt:.0f} ({dev:+.0%}), log law within {off:.2f} (mean {mean:+.2f})")
        if banded:
            ok = ok and abs(dev) <= 0.15 and off <= 2.0
    return ok, "; ".join(notes)


def figure(wm, tssc, nowm, prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), dpi=160)
    for folder, label, col in ((wm, "equilibrium wall model", "#1f77b4"), (tssc, "wall model + TSSC", "#2ca02c"), (nowm, "no wall model", "#d62728")):
        if not Path(folder).exists():
            continue
        c = channel(folder, NU)
        rt = wall_re_tau(folder)
        ut = rt * NU
        yp = np.array([x["y"] * ut / NU for x in c["profile"]])
        ax[0].semilogx(yp, [x["up"] * c["u_tau"] / ut for x in c["profile"]], "o-", color=col, ms=3.5, label=f"{label} (Re_tau {rt:.0f})")
        ax[1].plot([x["y"] for x in c["profile"]], [x["urms"] * c["u_tau"] / ut for x in c["profile"]], "-", color=col, lw=1.6, label=f"{label}: u_rms+")
    yy = np.logspace(1, 3.1, 100)
    ax[0].semilogx(yy, 2.5 * np.log(yy) + 5.5, "k:", lw=1.4, label="2.5 ln y+ + 5.5")
    ax[0].axvline(2.5 * 2 / 24 * DEAN_RE_TAU, color="0.5", lw=0.8, ls="--")
    ax[0].text(2.5 * 2 / 24 * DEAN_RE_TAU * 1.05, 27, "exchange point", fontsize=8, color="0.4")
    ax[0].set_xlabel("y+ (with u_tau of the wall force)")
    ax[0].set_ylabel("U+")
    ax[0].set_title(f"Mean velocity (Dean: Re_tau {DEAN_RE_TAU:.0f})")
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].set_xlabel("y/δ")
    ax[1].set_title("Resolved streamwise fluctuations")
    ax[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Wall-modelled LES of a plane channel at Re_tau ≈ 1000 on 32 × 24 × 24 uniform cells (σ model)")
    fig.tight_layout()
    fig.savefig(f"{prefix}_profiles.png")
    plt.close(fig)

    from les_fields import plane, read_cells

    cents, data = read_cells(str(Path(wm) / "fields.vtkhdf"), ["velocity_x", "sgs_viscosity_ratio"])
    xa, za, g1, _ = plane(cents, data["velocity_x"], axis=1, at=0.21)
    xb, yb, g2, _ = plane(cents, data["velocity_x"], axis=2, at=1.3)
    fig, ax = plt.subplots(2, 1, figsize=(12, 9.2), dpi=160, gridspec_kw={"height_ratios": [math.pi, 2.0]}, constrained_layout=True)
    for a, (xx, yv, g, title, ylab) in zip(
        ax,
        (
            (xa, za, g1, "streamwise velocity u at the exchange point, y = 0.21 δ (y+ ≈ 210)", "z"),
            (xb, yb, g2, "streamwise velocity u on the plane z = 1.3", "y"),
        ),
    ):
        im = a.pcolormesh(xx, yv, g, cmap="RdYlBu_r", shading="gouraud")
        a.set_aspect("equal")
        a.set_title(title, fontsize=10)
        a.set_xlabel("x")
        a.set_ylabel(ylab)
        fig.colorbar(im, ax=a, shrink=0.85, pad=0.01)
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("LES5 wall-modelled LES: equilibrium wall model, exchange point, TSSC correction (D484)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("kernel tests of the wall model", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "turb::wall_model"], tests)
    step("column slope tests", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "les_wall"], tests)
    if ok:
        text = CASE.read_text()
        broken = WORK / "wall_model_broken.toml"
        broken.write_text(text.replace("exchange_layer = 3 ", "exchange_layer = 0 "))
        step("refuses exchange layer 0", [FOEHN, "flow", str(broken), "--check"], refused)
        nowall = WORK / "wall_model_no_wall.toml"
        nowall.write_text(text.replace("[les.wall_model]\n", '[les.wall_model]\nboundaries = ["xmin"]\n'))
        step("refuses a boundary not a wall", [FOEHN, "flow", str(nowall), "--check"], refused)
        short("wall-model", "")
        short("tssc", "tssc = true\ntssc_average = 0.5\n")
    if "--output" in sys.argv:
        i = sys.argv.index("--output")
        wm, tssc, nowm = sys.argv[i + 1 : i + 4]
        step("full runs against the bands", [sys.executable, "-c", "pass"], lambda s, o, e: bands(wm, tssc, nowm))
        if "--figure" in sys.argv:
            figure(wm, tssc, nowm, sys.argv[sys.argv.index("--figure") + 1])
    else:
        print("SKIP  full runs (t = 160, 20 to 40 min each): give their folders with --output")
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
