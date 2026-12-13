"""One command that checks hybrid RANS-LES on k-ω SST (step 37, LES3,
D482) on this machine.

    python3 tools/check/les_hybrid.py [--output IDDES_DIR DDES_DIR] [--figure PREFIX]

It builds foehn, runs the kernel tests of the hybrid length scales
(DDES, IDDES, vortex tilting and Kelvin–Helmholtz indicators), checks that
`[turbulence.hybrid]` is refused where it does not work, runs the channel
of examples/cases/flow/les_channel_iddes_re1000.toml for a short time with
IDDES, DDES with the shear-layer-adapted length and the shielded-sigma
blend (t = 0 to 2: the runs hold and write `les_region` between 0 and 1)
and prints one line per step: PASS or FAIL and the numbers that matter.
The output of each step is kept in target/les-hybrid-check/. The last line
says whether every step passed; the exit status is 0 only then.

The full runs (t = 160, statistics from t = 80, about 70 minutes each on
two cores) are not run here. `--output IDDES_DIR DDES_DIR` reads their
output folders and checks the bands below; `--figure PREFIX` writes the
chart (PREFIX_profiles.png) and the field pictures (PREFIX_fields.png) of
the gallery entry.

The bands come from Dean's correlation and the law of the wall, not from
stored results: with IDDES Re_tau within 15 % of Dean's
C_f = 0.073 Re_b^-1/4 (Re_tau 1016 at Re_b 40 000) and U+ within 2 of the
log law 2.5 ln y+ + 5.5 for 50 < y+ < 500; DDES is reported against the
same numbers without a band (its log-layer mismatch is the known flaw that
IDDES removes; Shur, Spalart, Strelets & Travin, Int. J. Heat Fluid Flow
29, 1638–1649 (2008)).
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
from les_statistics import channel  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-hybrid-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_channel_iddes_re1000.toml"
NU = 5.0e-5
RE_B = 2.0 / NU
DEAN_RE_TAU = math.sqrt(0.073 * RE_B**-0.25 / 2.0) / NU
VARIANTS = {
    "iddes": "",
    "ddes-sla": 'model = "ddes"\nlength = "sla"',
    "shielded-sigma": 'model = "shielded-sigma"',
}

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


def refused(code):
    def judge(status, out, err):
        text = out + err
        reason = next((l.strip() for l in text.splitlines() if code in l), last_line(text))
        return status != 0 and code in text, "refused: " + reason[-80:]

    return judge


def short(name, extra):
    path = WORK / f"{name}.toml"
    text = CASE.read_text().replace("end_time = 160.0", "end_time = 2.0").replace("start = 80.0", "start = 1.0")
    if extra:
        text = text.replace('[turbulence.hybrid]\nmodel = "iddes"\n', f"[turbulence.hybrid]\n{extra}\n")
    path.write_text(text)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        from les_fields import read_cells

        _, data = read_cells(str(WORK / "output" / name / "fields.vtkhdf"), ["les_region"])
        r = data["les_region"]
        return 0.0 <= r.min() and r.max() <= 1.0 and r.max() > 0.5, f"les_region {r.min():.2f}..{r.max():.2f}, mean {r.mean():.2f}"

    return step(f"channel t 0..2, {name}", [FOEHN, "flow", str(path), "--quiet"], judge)


def summary(folder):
    c = channel(folder, NU)
    log = [x for x in c["profile"] if 50 < x["yp"] < 500]
    off = max(abs(x["up"] - (2.5 * math.log(x["yp"]) + 5.5)) for x in log)
    mean = sum(x["up"] - (2.5 * math.log(x["yp"]) + 5.5) for x in log) / len(log)
    return c, off, mean


def bands(iddes, ddes):
    c, off, mean = summary(iddes)
    dev = c["re_tau"] / DEAN_RE_TAU - 1
    ok = abs(dev) <= 0.15 and off <= 2.0
    cd, offd, meand = summary(ddes)
    devd = cd["re_tau"] / DEAN_RE_TAU - 1
    return ok, (
        f"IDDES Re_tau {c['re_tau']:.0f} ({dev:+.0%} of Dean {DEAN_RE_TAU:.0f}), log law within {off:.2f} (mean {mean:+.2f}); "
        f"DDES Re_tau {cd['re_tau']:.0f} ({devd:+.0%}), log law within {offd:.2f} (mean {meand:+.2f})"
    )


def figure(iddes, ddes, prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), dpi=160)
    for folder, label, col in ((iddes, "IDDES", "#1f77b4"), (ddes, "DDES", "#d62728")):
        c = channel(folder, NU)
        yp = np.array([x["yp"] for x in c["profile"]])
        ax[0].semilogx(yp, [x["up"] for x in c["profile"]], "o-", color=col, ms=3.5, label=f"{label} (Re_tau {c['re_tau']:.0f})")
        ax[1].plot([x["y"] for x in c["profile"]], [x["urms"] for x in c["profile"]], "-", color=col, lw=1.6, label=f"{label} u_rms+ (resolved)")
        ax[1].plot([x["y"] for x in c["profile"]], [x["uv"] for x in c["profile"]], "--", color=col, lw=1.4, label=f"{label} −u'v'+ (resolved)")
    yy = np.logspace(0, 3.1, 100)
    ax[0].semilogx(yy[yy < 12], yy[yy < 12], "k--", lw=1, label="U+ = y+")
    ax[0].semilogx(yy[yy > 20], 2.5 * np.log(yy[yy > 20]) + 5.5, "k:", lw=1.4, label="2.5 ln y+ + 5.5")
    ax[0].set_xlabel("y+")
    ax[0].set_ylabel("U+")
    ax[0].set_title(f"Mean velocity (Dean: Re_tau {DEAN_RE_TAU:.0f})")
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].set_xlabel("y/δ")
    ax[1].set_title("Resolved fluctuations")
    ax[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Hybrid RANS-LES of a plane channel at Re_tau ≈ 1000 on 32 × 48 × 24 cells (k-ω SST)")
    fig.tight_layout()
    fig.savefig(f"{prefix}_profiles.png")
    plt.close(fig)

    from les_fields import plane, read_cells

    cents, data = read_cells(str(Path(iddes) / "fields.vtkhdf"), ["velocity_x", "les_region"])
    xa, ya, g1, _ = plane(cents, data["velocity_x"], axis=2, at=1.3)
    xb, yb, g2, _ = plane(cents, data["les_region"], axis=2, at=1.3)
    fig, ax = plt.subplots(2, 1, figsize=(12, 7.2), dpi=160)
    for a, (xx, yv, g, cmap, title) in zip(
        ax,
        (
            (xa, ya, g1, "RdYlBu_r", "streamwise velocity u on the plane z = 1.3, IDDES"),
            (xb, yb, g2, "viridis", "les_region: 0 = SST (RANS) near the walls, 1 = LES in the outer layer"),
        ),
    ):
        im = a.pcolormesh(xx, yv, g, cmap=cmap, shading="gouraud")
        a.set_aspect("equal")
        a.set_title(title, fontsize=10)
        a.set_xlabel("x")
        a.set_ylabel("y")
        fig.colorbar(im, ax=a, shrink=0.85, pad=0.01)
    fig.tight_layout()
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("LES3 hybrid RANS-LES on k-ω SST: DDES, IDDES, shear-layer-adapted length, shielded-sigma (D482)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("kernel tests of the hybrid lengths", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "turb::hybrid"], tests)
    if ok:
        text = CASE.read_text()
        steady = WORK / "hybrid_steady.toml"
        steady.write_text(text[: text.index("\n[time]\n")] + "\n")
        step("refuses hybrid in a steady case", [FOEHN, "flow", str(steady), "--check"], refused("LES001"))
        keps = WORK / "hybrid_k_epsilon.toml"
        keps.write_text(text.replace('model = "k-omega-sst"', 'model = "k-epsilon"'))
        step("refuses hybrid on k-epsilon", [FOEHN, "flow", str(keps), "--check"], lambda s, o, e: (s != 0 and "option of k-ω SST" in o + e, "refused: an option of k-ω SST"))
        for name, extra in VARIANTS.items():
            short(name, extra)
    if "--output" in sys.argv:
        i = sys.argv.index("--output")
        iddes, ddes = sys.argv[i + 1], sys.argv[i + 2]
        step("full runs against the bands", [sys.executable, "-c", "pass"], lambda s, o, e: bands(iddes, ddes))
        if "--figure" in sys.argv:
            figure(iddes, ddes, sys.argv[sys.argv.index("--figure") + 1])
    else:
        print("SKIP  full runs (t = 160, about 70 min each): give their folders with --output")
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
