"""One command that checks the thermal wall model of wall-modelled
large-eddy simulation and the high-Pr wall layer it rests on (step 37 with
D172 and D173 of step 21) on this machine.

    python3 tools/check/les_thermal_wall.py [--output KADER_DIR PR7_DIR NONE_DIR] [--figure PREFIX]

It builds foehn, runs the kernel tests of the integrated wall layer (the
P-function and T+(100) of the step 21 tables, 2016 and 2019 forms, Pr 1 to
50; the conduction and log limits; the quadrature) and of the high-Pr
turbulent Prandtl number (the wall values 1.02, 1.68, 2.20, 3.42 of the
specification, the limit Pr_t,inf), the unit test of the wall conductivity
of the LES wall model, checks that an unknown wall law is refused, runs the
RANS heated pipe (k-epsilon, Re 1e5) with `wall_function = "integrated"`
and `kays-crawford-hp` at Pr 0.71, 7 and 50 against Gnielinski's
correlation (band 10 %) and with a constant Pr_t inside the layer at
Pr 50, and runs the heated wall-modelled channel for a short time
(t = 0 to 2) at Pr 0.71 (Kader), at Pr 7 (integrated, kays-crawford-hp)
and without the thermal wall model: with it the walls take the heat of
the source (q_w = Q delta, band 15 %), without it the coarse wall cells
conduct far less. It prints one line per step: PASS or FAIL and the numbers
that matter. The output of each step is kept in
target/les-thermal-wall-check/. The last line says whether every step
passed; the exit status is 0 only then.

The full channel runs (t = 160, statistics from t = 80, about 30 minutes
each on one core) are not run here. `--output KADER_DIR PR7_DIR NONE_DIR`
reads their output folders and checks the bands below; `--figure PREFIX`
writes the chart (PREFIX_profiles.png) and the field picture
(PREFIX_fields.png) of the gallery entry.

The bands come from the heat balance and the thermal law of the wall, not
from stored results: with the thermal wall model the mean wall heat flux of
the statistics period is Q delta within 5 % (the balance of a statistically
steady state), and T+ = (T - T_w)/T_tau, with T_tau = q_w/(rho c_p u_tau)
and u_tau from the wall force, follows Kader's law
2.12 ln y+ + beta(Pr) within 10 % between the exchange point and the
centre (150 < y+ < 600); the run without the thermal wall model is
reported without a band.
"""

import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "check"))
from les_statistics import table  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-thermal-wall-check"
FOEHN = str(TARGET / "ci" / "foehn")
FLOW = REPO / "examples" / "cases" / "flow"
CASE = FLOW / "les_channel_wmles_heated_re1000.toml"
CASE7 = FLOW / "les_channel_wmles_heated_pr7.toml"
PIPE = FLOW / "pipe_heated_keps.toml"
NU = 5.0e-5
RHO_CP = 1000.0
Q = 50.8
DELTA = 1.0
WALL_AREA = 2 * math.pi * math.pi
VOLUME = 2 * math.pi * 2.0 * math.pi
DEAN_RE_TAU = math.sqrt(0.073 * (2.0 / NU) ** -0.25 / 2.0) / NU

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
    except (KeyError, IndexError, TypeError, ValueError, OSError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    if not passed:
        note += f" (log {log.relative_to(TARGET)})"
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<40} {note}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def tests(status, out, err):
    counts = [int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out + err)]
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out + err))
    return status == 0 and sum(counts) > 0, f"{sum(counts)} passed, {failed} failed"


def kader(yp, pr):
    """Kader's T+ (1981) in the log layer: 2.12 ln y+ + beta(Pr)."""
    beta = (3.85 * pr ** (1 / 3) - 1.3) ** 2 + 2.12 * math.log(pr)
    return 2.12 * math.log(yp) + beta


def gnielinski(re_d, pr):
    f = (0.79 * math.log(re_d) - 1.64) ** -2
    return f / 8 * (re_d - 1000) * pr / (1 + 12.7 * math.sqrt(f / 8) * (pr ** (2 / 3) - 1))


# ---------------------------------------------------------------- RANS pipe


def pipe_case(name, pr, model):
    text = PIPE.read_text()
    text = text.replace("diffusivity = 1.4084507042253522e-5   # ν/Pr, Pr = 0.71", f"diffusivity = {1e-5 / pr!r}")
    text = text.replace('wall_function = "kader"', f'wall_function = "integrated"\nturbulent_prandtl_model = "{model}"')
    path = WORK / f"{name}.toml"
    path.write_text(text)
    return path


def pipe_nusselt(name, pr):
    """Nu = q D/(Gamma (T_w - T_b)) of the periodic pipe (T_b = 0 at xmin,
    T_w the wall mean minus G L/2), as crates/foehncraft-flow/tests/thermal.rs."""
    r = json.loads((WORK / "output" / name / "result.json").read_text())
    b = {x["boundary"]: x for x in r["solves"][-1]["scalars"][0]["boundaries"]}
    q, u, radius, length = 1e-3, 1.0, 0.5, 0.1
    tw = b["ymax"]["mean"] - 2 * q / (u * radius) * length / 2
    return q * 1.0 / (1e-5 / pr * (tw - b["xmin"]["mixed_mean"]))


def pipe(pr, model="kays-crawford-hp"):
    name = f"pipe_pr{pr:g}_{model}"
    path = pipe_case(name, pr, model)
    want = gnielinski(1e5, pr)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        nu = pipe_nusselt(name, pr)
        return abs(nu / want - 1) <= 0.10, f"Nu {nu:.1f} against Gnielinski {want:.1f} ({nu / want - 1:+.1%})"

    return step(f"RANS pipe Pr {pr:g}, integrated, {model}", [FOEHN, "flow", str(path), "--quiet"], judge)


def pipe_closure_gain():
    name = "pipe_pr50_constant"
    path = pipe_case(name, 50.0, "constant")
    want = gnielinski(1e5, 50.0)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        c = pipe_nusselt(name, 50.0)
        hp = pipe_nusselt("pipe_pr50_kays-crawford-hp", 50.0)
        return abs(hp / want - 1) < abs(c / want - 1), f"constant Pr_t {c / want - 1:+.1%}, kays-crawford-hp {hp / want - 1:+.1%} (Gnielinski {want:.0f})"

    return step("RANS pipe Pr 50, constant Pr_t in the layer", [FOEHN, "flow", str(path), "--quiet"], judge)


def refused(status, out, err):
    text = out + err
    return status != 0 and "wall_function" in text, "refused: " + last_line(text)[-80:]


# ---------------------------------------------------------- the LES channel


def heat_series(folder):
    rows = table(Path(folder) / "heat.csv")
    return [(r["time"], -r["conduction"] / (Q * VOLUME)) for r in rows]


def heat_share(folder, start=None):
    """The mean wall heat over the source (both walls), after `start` (or
    over the last half of the run)."""
    s = heat_series(folder)
    t0 = start if start is not None else s[-1][0] / 2
    tail = [v for t, v in s if t >= t0]
    return sum(tail) / len(tail)


def short(name, case, extra=None):
    path = WORK / f"{name}.toml"
    text = case.read_text().replace("end_time = 160.0", "end_time = 2.0").replace("start = 80.0", "start = 1.0")
    if extra:
        text = text.replace(*extra)
    path.write_text(text)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        share = heat_share(WORK / "output" / name)
        if name == "no-thermal-model":
            return share < 0.6, f"walls take {share:.0%} of the source (molecular conduction at y+ 40 gives about 40 %)"
        return abs(share - 1) <= 0.15, f"walls take {share:.0%} of the source Q V (band 85 to 115 %)"

    return step(f"channel t 0..2, {name}", [FOEHN, "flow", str(path), "--quiet"], judge)


def wall_u_tau(folder):
    rows = table(Path(folder) / "forces.csv")
    tail = rows[len(rows) // 2 :]
    names = [k for k in rows[0] if k.endswith("_fx")]
    force = sum(sum(abs(r[k]) for k in names) for r in tail) / len(tail)
    return math.sqrt(force / (2 * WALL_AREA))


def thermal_profile(folder, start):
    """T+ against y+ (both halves averaged) with T_tau of the mean wall heat
    flux and u_tau of the mean wall force."""
    ut = wall_u_tau(folder)
    qw = heat_share(folder, start) * Q * DELTA
    t_tau = qw / (RHO_CP * ut)
    half = {}
    for r in table(Path(folder) / "statistics_profile.csv"):
        yw = r["y"] if r["y"] < 1.0 else 2.0 - r["y"]
        h = half.setdefault(round(yw, 4), [0, 0.0, 0.0])
        h[0] += 1
        h[1] += r["mean_temperature"]
        h[2] += r["rms_temperature"] ** 2
    prof = []
    for yw, (n, t, tt) in sorted(half.items()):
        prof.append({"y": yw, "yp": yw * ut / NU, "tp": (t / n - 300.0) / t_tau, "trms": math.sqrt(tt / n) / t_tau})
    return ut, qw, t_tau, prof


def bands(kader_dir, pr7_dir, none_dir):
    notes, ok = [], True
    for label, folder, pr, banded in (("Pr 0.71 kader", kader_dir, 0.71, True), ("Pr 7 integrated", pr7_dir, 7.0, True), ("no thermal model", none_dir, 0.71, False)):
        if not Path(folder).exists():
            notes.append(f"{label}: no output")
            ok = ok and not banded
            continue
        share = heat_share(folder, 80.0)
        ut, _, _, prof = thermal_profile(folder, 80.0)
        log = [(x["yp"], x["tp"]) for x in prof if 150 < x["yp"] < 600]
        off = max(abs(tp / kader(yp, pr) - 1) for yp, tp in log)
        notes.append(f"{label}: q_w {share:.1%} of Q delta, Re_tau {ut / NU:.0f}, T+ within {off:.1%} of Kader")
        if banded:
            ok = ok and abs(share - 1) <= 0.05 and off <= 0.10
    return ok, "; ".join(notes)


def figure(kader_dir, pr7_dir, none_dir, prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    runs = ((kader_dir, "Pr 0.71, kader", "#1f77b4", 0.71), (pr7_dir, "Pr 7, integrated + kays-crawford-hp", "#2ca02c", 7.0), (none_dir, "Pr 0.71, no thermal wall model", "#d62728", 0.71))
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), dpi=160)
    yy = np.logspace(np.log10(30), np.log10(1100), 100)
    for folder, label, col, pr in runs:
        if not Path(folder).exists():
            continue
        s = heat_series(folder)
        ax[0].plot([t for t, _ in s], [v for _, v in s], "-", color=col, lw=1.4, label=label)
        ut, qw, t_tau, prof = thermal_profile(folder, 80.0)
        a = ax[1] if pr < 1 else ax[2]
        a.semilogx([x["yp"] for x in prof], [x["tp"] for x in prof], "o-", color=col, ms=3.5, label=f"{label} (q_w {qw / (Q * DELTA):.0%} of Q δ)")
    for a, pr in ((ax[1], 0.71), (ax[2], 7.0)):
        a.semilogx(yy, [kader(y, pr) for y in yy], "k:", lw=1.4, label=f"Kader, Pr {pr:g}")
        a.axvline(2.5 * 2 / 24 * DEAN_RE_TAU, color="0.5", lw=0.8, ls="--")
        a.text(2.5 * 2 / 24 * DEAN_RE_TAU * 1.05, a.get_ylim()[0] + 1, "exchange point", fontsize=8, color="0.4")
        a.set_xlabel("y+ (u_tau of the wall force)")
        a.set_ylabel("T+ = (T − T_w)/T_tau")
        a.legend(frameon=False, fontsize=8)
    ax[1].set_title("Mean temperature, Pr 0.71")
    ax[2].set_title("Mean temperature, Pr 7")
    ax[0].axhline(1.0, color="k", lw=0.8, ls=":")
    ax[0].set_xlabel("t (δ/U_b)")
    ax[0].set_ylabel("wall heat / heat source")
    ax[0].set_ylim(0, 1.3)
    ax[0].set_title("Heat the walls take")
    ax[0].legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle("Thermal wall model of a wall-modelled LES: heated channel at Re_tau ≈ 1000 on 32 × 24 × 24 uniform cells (wall cell y+ ≈ 40)")
    fig.tight_layout()
    fig.savefig(f"{prefix}_profiles.png")
    plt.close(fig)

    from les_fields import plane, read_cells

    # the same flow (the temperature is passive) with and without the
    # thermal wall model on one colour scale, and the exchange plane
    planes = {}
    for key, folder in (("kader", kader_dir), ("none", none_dir)):
        cents, data = read_cells(str(Path(folder) / "fields.vtkhdf"), ["temperature"])
        planes[key] = (plane(cents, data["temperature"], axis=2, at=1.3), plane(cents, data["temperature"], axis=1, at=0.21))
    fig, ax = plt.subplots(2, 2, figsize=(15, 7.6), dpi=160, gridspec_kw={"height_ratios": [2.0, math.pi / 2]}, constrained_layout=True)
    for row, where in enumerate(("plane z = 1.3", "exchange point y = 0.21 δ (y+ ≈ 210)")):
        lo = min(float(np.nanmin(planes[k][row][2])) for k in planes)
        hi = max(float(np.nanmax(planes[k][row][2])) for k in planes)
        for col, (key, label) in enumerate((("kader", "with the thermal wall model (kader)"), ("none", "without it (molecular wall conduction)"))):
            a = ax[row][col]
            xx, yv, g, _ = planes[key][row]
            im = a.pcolormesh(xx, yv, g, cmap="inferno", shading="gouraud", vmin=lo, vmax=hi)
            a.set_aspect("equal")
            a.set_title(f"Pr 0.71, {label}: T (K), {where}", fontsize=9.5)
            a.set_xlabel("x")
            a.set_ylabel("y" if row == 0 else "z")
            fig.colorbar(im, ax=a, shrink=0.85, pad=0.01)
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("Thermal wall model of wall-modelled LES with the integrated wall layer (D173) and kays-crawford-hp (D172)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("kernel tests of the wall layer", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "turb::wall_layer"], tests)
    step("kernel tests of Pr_t and the laws", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "turb::thermal"], tests)
    step("wall conductivity of the wall model", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "les_wall"], tests)
    if ok:
        bad = WORK / "pipe_bad_law.toml"
        bad.write_text(PIPE.read_text().replace('wall_function = "kader"', 'wall_function = "integrated-spalding"'))
        step("refuses an unknown wall law", [FOEHN, "flow", str(bad), "--check"], refused)
        for pr in (0.71, 7.0, 50.0):
            pipe(pr)
        pipe_closure_gain()
        short("kader", CASE)
        short("integrated-pr7", CASE7)
        short("no-thermal-model", CASE, ('wall_function = "kader"', 'wall_function = "none"'))
    if "--output" in sys.argv:
        i = sys.argv.index("--output")
        kd, p7, nm = sys.argv[i + 1 : i + 4]
        step("full runs against the bands", [sys.executable, "-c", "pass"], lambda s, o, e: bands(kd, p7, nm))
        if "--figure" in sys.argv:
            figure(kd, p7, nm, sys.argv[sys.argv.index("--figure") + 1])
    else:
        print("SKIP  full runs (t = 160, about 30 min each): give their folders with --output")
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
