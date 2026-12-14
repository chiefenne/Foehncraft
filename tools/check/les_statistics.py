"""One command that checks the statistics of large-eddy simulation over
homogeneous directions (step 37, LES2) on this machine.

    python3 tools/check/les_statistics.py [--output DIR] [--figure PREFIX] [--compare DIR]

It builds foehn, runs the unit tests of the plane averages and spectra,
runs the plane channel of examples/cases/flow/les_channel_re180.toml for a
short time (t = 0 to 6, statistics from t = 3: the files are written and
the bulk velocity is held) and prints one line per step: PASS or FAIL and
the numbers that matter. The output of each step is kept in
target/les-statistics-check/. The last line says whether every step
passed; the exit status is 0 only then.

The full run (48 × 48 × 48 cells, t = 150, statistics from t = 70) takes
about an hour on four cores and is not run here. `--output DIR` reads its
output folder (output/les_channel_re180) and checks the bands below;
`--figure PREFIX` also writes the chart of the gallery entry
(PREFIX_profiles.png) and the field pictures (PREFIX_fields.png) from it;
`--compare DIR` adds the mean profile and u_rms+ of a second run (the
coarser mesh of the gallery entry) to the chart.

The bands come from Dean's correlation and the law of the wall, not from
stored results: Re_tau from the wall gradient within 12 % of Dean's
C_f = 0.073 Re_b^-1/4 (Re_tau 182 at Re_b 5600; Dean, J. Fluids Eng. 100,
215–223 (1978)); U+ = y+ within 10 % at y+ < 3; U+ within 2 of the log law
2.5 ln y+ + 5.5 for 30 < y+ < 100; the peak of u_rms+ between 2.2 and 3.6
at 8 < y+ < 30 (the DNS of Moser, Kim & Mansour, Phys. Fluids 11, 943
(1999), have 2.6 at y+ ≈ 15); the total shear stress ν dU/dy − ⟨u'v'⟩
within 10 % of the line u_tau² (1 − y/δ) over 0.2 < y/δ < 0.8; the
streamwise spectrum falls by at least 10² from its peak to its last
wavenumber.
"""

import math
import os
import re
import subprocess
import sys
import time
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "check"))
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-statistics-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_channel_re180.toml"
NU = 3.5714285714285714e-4
RE_B = 2.0 / NU
DEAN_RE_TAU = math.sqrt(0.073 * RE_B**-0.25 / 2.0) / NU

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


def table(path):
    """A table of foehn: the column names from the `# [columns]` block of
    the preamble (or a header line), the rows as numbers."""
    names, rows = [], []
    with open(path) as handle:
        for line in handle:
            m = re.match(r"#\s*([A-Za-z_][\w]*)\s*=\s*\{", line)
            if m:
                names.append(m.group(1))
            elif line.startswith("#") or not line.strip():
                continue
            elif not line.lstrip()[:1].isdigit() and line.lstrip()[:1] not in "-+.":
                # a header line: the names, unless the preamble gave them
                names = names or [c.strip() for c in line.split(",")]
            else:
                rows.append(dict(zip(names, (float(v) for v in line.split(",")))))
    return rows


def channel(folder, nu=NU):
    """The profiles of the channel in wall units, both halves averaged."""
    NU = nu  # noqa: N806
    rows = table(Path(folder) / "statistics_profile.csv")
    half = {}
    for r in rows:
        y = r["y"]
        yw, sign = (y, 1.0) if y < 1.0 else (2.0 - y, -1.0)
        key = round(yw, 4)
        h = half.setdefault(key, {"y": yw, "n": 0, "u": 0.0, "uu": 0.0, "vv": 0.0, "ww": 0.0, "uv": 0.0})
        h["n"] += 1
        h["u"] += r["mean_velocity_x"]
        h["uu"] += r["rms_velocity_x"] ** 2
        h["vv"] += r["rms_velocity_y"] ** 2
        h["ww"] += r["rms_velocity_z"] ** 2
        h["uv"] += sign * r["covariance_velocity_xy"]
    prof = sorted(half.values(), key=lambda h: h["y"])
    for h in prof:
        for k in ("u", "uu", "vv", "ww", "uv"):
            h[k] /= h["n"]
    # the wall gradient: the parabola through the wall and the first two points
    (y1, u1), (y2, u2) = (prof[0]["y"], prof[0]["u"]), (prof[1]["y"], prof[1]["u"])
    dudy = (u1 * y2**2 - u2 * y1**2) / (y1 * y2 * (y2 - y1))
    ut = math.sqrt(NU * dudy)
    bulk = sum(r["mean_velocity_x"] * r["volume"] for r in rows) / sum(r["volume"] for r in rows)
    out = {"u_tau": ut, "re_tau": ut / NU, "bulk": bulk, "profile": []}
    for i, h in enumerate(prof):
        if 0 < i < len(prof) - 1:
            g = (prof[i + 1]["u"] - prof[i - 1]["u"]) / (prof[i + 1]["y"] - prof[i - 1]["y"])
        else:
            g = float("nan")
        out["profile"].append(
            {
                "y": h["y"],
                "yp": h["y"] * ut / NU,
                "up": h["u"] / ut,
                "urms": math.sqrt(h["uu"]) / ut,
                "vrms": math.sqrt(h["vv"]) / ut,
                "wrms": math.sqrt(h["ww"]) / ut,
                "uv": -h["uv"] / ut**2,
                "total": (NU * g - h["uv"]) / ut**2,
            }
        )
    for axis in "xz":
        path = Path(folder) / f"statistics_spectra_{axis}.csv"
        out[f"spectra_{axis}"] = table(path) if path.exists() else []
    return out


def label(folder):
    """The mesh and the time scheme of a run, from its resolved case."""
    path = Path(folder) / "case.resolved.toml"
    try:
        case = tomllib.loads(path.read_text())
        cells = " × ".join(str(n) for n in case["mesh"]["generate"]["cells"])
        return f"{cells}, {case['time'].get('scheme', 'crank-nicolson')}"
    except (OSError, KeyError, tomllib.TOMLDecodeError):
        return Path(folder).name


def bands(folder):
    c = channel(folder)
    p = c["profile"]
    checks = []
    dev = c["re_tau"] / DEAN_RE_TAU - 1
    checks.append((f"Re_tau {c['re_tau']:.0f} within 12 % of Dean {DEAN_RE_TAU:.0f} ({dev:+.0%})", abs(dev) <= 0.12))
    sub = [x for x in p if x["yp"] < 3]
    worst = max(abs(x["up"] / x["yp"] - 1) for x in sub)
    checks.append((f"U+ = y+ below y+ 3 within {worst:.1%}", worst <= 0.10))
    log = [x for x in p if 30 < x["yp"] < 100]
    off = max(abs(x["up"] - (2.5 * math.log(x["yp"]) + 5.5)) for x in log)
    checks.append((f"log law 30 < y+ < 100 within {off:.2f}", off <= 2.0))
    peak = max(p, key=lambda x: x["urms"])
    checks.append((f"u_rms+ peak {peak['urms']:.2f} at y+ {peak['yp']:.1f}", 2.2 <= peak["urms"] <= 3.6 and 8 < peak["yp"] < 30))
    mid = [x for x in p if 0.2 < x["y"] < 0.8 and math.isfinite(x["total"])]
    tot = max(abs(x["total"] - (1 - x["y"])) for x in mid)
    checks.append((f"total shear stress line within {tot:.3f} u_tau²", tot <= 0.10))
    e = [r["E_uu"] for r in c["spectra_x"] if r["wavenumber"] > 0]
    drop = max(e) / max(e[-1], 1e-300)
    checks.append((f"E_uu(k_x) falls by {drop:.0e}", drop >= 1e2))
    failed = [t for t, ok in checks if not ok]
    note = "; ".join(t if ok else f"NOT MET: {t}" for t, ok in checks)
    return not failed, note


def figure(folder, prefix, compare=None):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    c = channel(folder)
    p = c["profile"]
    yp = np.array([x["yp"] for x in p])
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), dpi=160)
    other = channel(compare) if compare else None
    ax[0].semilogx(yp, [x["up"] for x in p], "o-", color="#1f77b4", ms=4, label=f"LES, σ model, {label(folder)}, Re_tau {c['re_tau']:.0f}")
    if other:
        q = other["profile"]
        ax[0].semilogx([x["yp"] for x in q], [x["up"] for x in q], "s--", color="0.55", ms=3, mfc="none", lw=1, label=f"LES, σ model, {label(compare)}, Re_tau {other['re_tau']:.0f}")
    yy = np.logspace(-0.5, math.log10(yp.max()), 100)
    ax[0].semilogx(yy[yy < 12], yy[yy < 12], "k--", lw=1, label="U+ = y+")
    ax[0].semilogx(yy[yy > 20], 2.5 * np.log(yy[yy > 20]) + 5.5, "k:", lw=1.4, label="2.5 ln y+ + 5.5")
    ax[0].set_xlabel("y+")
    ax[0].set_ylabel("U+")
    ax[0].set_title(f"Mean velocity (Dean: Re_tau {DEAN_RE_TAU:.0f})")
    ax[0].legend(frameon=False, fontsize=8)
    for k, col, lab in (("urms", "#d62728", "u_rms+"), ("vrms", "#2ca02c", "v_rms+"), ("wrms", "#ff7f0e", "w_rms+"), ("uv", "#9467bd", "−u'v'+")):
        ax[1].plot(yp, [x[k] for x in p], "o-", color=col, ms=3, label=lab)
    if other:
        q = other["profile"]
        ax[1].plot([x["yp"] for x in q], [x["urms"] for x in q], "s--", color="0.55", ms=3, mfc="none", lw=1, label=f"u_rms+, {label(compare)}")
    ax[1].set_xlabel("y+")
    ax[1].set_title("Velocity fluctuations (resolved)")
    ax[1].legend(frameon=False, fontsize=8)
    for name, col in (("spectra_x", "#1f77b4"), ("spectra_z", "#d62728")):
        s = [r for r in c[name] if r["wavenumber"] > 0]
        k = np.array([r["wavenumber"] for r in s])
        ax[2].loglog(k, [r["E_uu"] for r in s], "o-", color=col, ms=3, label=f"E_uu(k_{name[-1]})")
    kk = np.array([3.0, 15.0])
    ax[2].loglog(kk, 2e-3 * (kk / 3.0) ** (-5 / 3), "k:", lw=1.2, label="k^−5/3")
    ax[2].set_xlabel("wavenumber k (1/δ)")
    ax[2].set_title("Streamwise velocity spectra, plane-averaged")
    ax[2].legend(frameon=False, fontsize=8)
    fig.suptitle("Plane channel LES at Re_tau ≈ 180: statistics over the homogeneous directions x and z")
    fig.tight_layout()
    fig.savefig(f"{prefix}_profiles.png")
    plt.close(fig)

    from les_fields import plane, read_cells

    cents, data = read_cells(str(Path(folder) / "fields.vtkhdf"), ["velocity_x", "sgs_viscosity_ratio"])
    u = data["velocity_x"]
    # the streaks at y+ ≈ 15 and a cross-flow plane of the subgrid viscosity
    yplane = 15 * NU / c["u_tau"]
    xa, za, g1, _ = plane(cents, u, axis=1, at=yplane)
    xb, yb, g2, _ = plane(cents, data["sgs_viscosity_ratio"], axis=2, at=math.pi / 2)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 10.2), dpi=160, gridspec_kw={"height_ratios": [math.pi, 2.0]}, constrained_layout=True)
    im = a1.pcolormesh(xa, za, g1, cmap="RdYlBu_r", shading="gouraud")
    a1.set_aspect("equal")
    a1.set_title("streamwise velocity u at y+ ≈ 15: near-wall streaks", fontsize=10)
    a1.set_xlabel("x")
    a1.set_ylabel("z")
    fig.colorbar(im, ax=a1, shrink=0.9, pad=0.01)
    im = a2.pcolormesh(xb, yb, g2, cmap="viridis", shading="gouraud")
    a2.set_aspect("equal")
    a2.set_title("subgrid viscosity ν_sgs/ν on the plane z = π/2 (σ model, zero at the walls)", fontsize=10)
    a2.set_xlabel("x")
    a2.set_ylabel("y")
    fig.colorbar(im, ax=a2, shrink=0.9, pad=0.01)
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)


def short_run(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    folder = WORK / "output" / "channel_short"
    rows = table(folder / "statistics_profile.csv")
    files = [f for f in ("statistics_spectra_x.csv", "statistics_spectra_z.csv", "statistics_correlation_x.csv", "statistics_correlation_z.csv") if (folder / f).exists()]
    bulk = sum(r["mean_velocity_x"] * r["volume"] for r in rows) / sum(r["volume"] for r in rows)
    ok = len(rows) == 48 and len(files) == 4 and abs(bulk - 1) < 0.01
    return ok, f"{len(rows)} profile points, {len(files)} spectra/correlation files, bulk velocity {bulk:.4f}"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("LES2 statistics over homogeneous directions: plane channel at Re_tau ≈ 180")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("plane averages and spectra tests", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "homogeneous"], tests)
    if ok:
        short = WORK / "channel_short.toml"
        text = re.sub(r"(?m)^end_time = .*$", "end_time = 6.0", CASE.read_text())
        text = re.sub(r"(?m)^start = .*$", "start = 3.0", text)
        short.write_text(text.replace("vtkhdf = true", "vtkhdf = false"))
        step("channel t 0..6, statistics files", [FOEHN, "flow", str(short), "--quiet"], short_run)
    if "--output" in sys.argv:
        folder = sys.argv[sys.argv.index("--output") + 1]
        step("full run against the bands", [sys.executable, "-c", "pass"], lambda s, o, e: bands(folder))
        if "--figure" in sys.argv:
            compare = sys.argv[sys.argv.index("--compare") + 1] if "--compare" in sys.argv else None
            figure(folder, sys.argv[sys.argv.index("--figure") + 1], compare)
    else:
        print("SKIP  full run (t = 150, about 1 h on 4 cores): give its folder with --output")
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
