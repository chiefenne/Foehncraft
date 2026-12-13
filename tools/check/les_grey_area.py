#!/usr/bin/env python3
"""One command that checks the grey-area case of hybrid RANS-LES (step 37,
gallery 479p): SST-DDES of the backward-facing step of Driver & Seegmiller
(1985) with the LES length `max-extent` against the shear-layer-adapted
length `sla` of Shur, Spalart, Strelets & Travin (2015).

    python3 tools/check/les_grey_area.py                       # about 4 minutes after the build
    python3 tools/check/les_grey_area.py --output MAX_DIR SLA_DIR [--figure PREFIX]

It builds foehn, runs the 2D k-ω SST precursor of
examples/cases/flow/les_backstep_ddes_precursor.toml (its reattachment
against the experiment, and its line at x = −4 H against the committed
inflow table les_backstep_ddes_inflow.csv), and runs the 3D case
examples/cases/flow/les_backstep_ddes.toml for a few steps with each
length (the runs hold and write `les_region` between 0 and 1). One line
per step: PASS or FAIL and the numbers that matter; the output of each
step is in target/les-grey-area-check/. The last line says whether every
step passed; the exit status is 0 only then.

The full runs (t = 70, statistics over z and time from t = 20, 116 480
cells, four outer iterations per step, about 1.5 hours each on four
cores shared with the other run) are not
run here. `--output MAX_DIR SLA_DIR` reads their folders (each may list
the folders of continuations from the restart file, comma-separated: the
statistics of consecutive windows are combined): the
reattachment point x_r of the mean wall shear stress of the lower wall,
C_f and C_p of the lower wall up to x/H = 12, the mean velocity and the shear stress at
x/H = 1, 4, 6 and 10 against the measurements, and the resolved shear
stress of the shear layer at x/H = 1. `--figure PREFIX` draws the gallery
pictures (PREFIX_fields.png, PREFIX_profiles.png).

The bands come from the experiment (examples/studies/backstep/data, from
NASA's Turbulence Modeling Resource, CC0), not from stored results: the
2D SST precursor within 10 % of x_r/H = 6.26; with `sla` the
reattachment within 10 % and the shear layer at x/H = 1 already carrying
resolved stress: the peak of the resolved −1000 u'v'/U² at least half of
the measured total 7.05 there (the modelled part of DDES is not in the
statistics; with `sla` it is small in the shear layer). `max-extent` is reported against the
same numbers without a band: its delayed roll-up is the grey area the
other length is for.
"""

import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from itertools import pairwise
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "check"))
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-grey-area-check"
FOEHN = str(TARGET / "ci" / "foehn")
FLOW = REPO / "examples" / "cases" / "flow"
PRECURSOR = FLOW / "les_backstep_ddes_precursor.toml"
CASE = FLOW / "les_backstep_ddes.toml"
TABLE = FLOW / "les_backstep_ddes_inflow.csv"
X_RESOLVED = 12.0
DATA = REPO / "examples" / "studies" / "backstep" / "data"
NU = 2.7777777777777777e-5
X_EXP = 6.26
STATIONS = (1, 4, 6, 10)
ONLY = sys.argv[sys.argv.index("--only") + 1].lower().split(",") if "--only" in sys.argv else None

results = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    if ONLY and not any(w in name.lower() for w in ONLY):
        return True
    number = len(results) + 1
    start = time.time()
    status, out, err, _ = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    seconds = time.time() - start
    if not passed:
        note += f" (log {log.relative_to(TARGET)})"
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<44} {note}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def interp(x, pts):
    """Linear interpolation in points sorted by their first coordinate."""
    if x <= pts[0][0]:
        return pts[0][1]
    for (x0, y0), (x1, y1) in pairwise(pts):
        if x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0) if x1 > x0 else y1
    return pts[-1][1]


# ---------------------------------------------------------- experiment


def _zones(path):
    zones, name = {}, ""
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.lower().startswith("variables"):
            continue
        if s.lower().startswith("zone"):
            name = s.split("=", 1)[1].strip().strip('"')
            continue
        zones.setdefault(name, []).append([float(v) for v in s.split()])
    return zones


def experiment():
    """C_p of the lower wall referenced near x/H = −4 (`cp_orig`), C_f, and
    the profiles (y/H, u/U, 1000 u'u'/U², 1000 u'v'/U²) by station."""
    cp = _zones(DATA / "cp.expnew.dat")["bottom wall"]
    cf = _zones(DATA / "cf.exp.dat")[""]
    prof = {float(z.split("=")[1]): [(r[1], r[2], r[4], r[6]) for r in rows] for z, rows in _zones(DATA / "profiles.exp.dat").items()}
    return {"cp": [(r[0], r[2]) for r in cp], "cf": [(r[0], r[1]) for r in cf], "profiles": prof}


# --------------------------------------------------------------- runs


def table(path):
    names, rows = [], []
    with open(path) as handle:
        for line in handle:
            m = re.match(r"#\s*([A-Za-z_][\w]*)\s*=\s*\{", line)
            if m:
                names.append(m.group(1))
            elif line.startswith("#") or not line.strip():
                continue
            elif not line.lstrip()[:1].isdigit() and line.lstrip()[:1] not in "-+.":
                names = names or [c.strip() for c in line.split(",")]
            else:
                rows.append(dict(zip(names, (float(v) for v in line.split(",")))))
    return rows


def _window(folder):
    """The averaging window of a run's statistics: (start, end) in s."""
    start = end = None
    text = (Path(folder) / "case.resolved.toml").read_text()
    m = re.search(r"\[output\.statistics\][^\[]*?\bstart\s*=\s*([-+0-9.eE]+)", text, re.S)
    if m:
        start = float(m.group(1))
    for line in (Path(folder) / "statistics_profile.csv").open():
        m = re.match(r"#\s*time\s*=\s*([-+0-9.eE]+)", line)
        if m:
            end = float(m.group(1))
            break
    return start, end


def combined_rows(folders):
    """The statistics of consecutive windows of one run (a run and its
    continuations from the restart file, each with its own statistics)
    as one window: means weighted by the window lengths, the second
    moments combined about the common mean."""
    parts = []
    for f in folders:
        a, b = _window(f)
        parts.append((b - a, table(Path(f) / "statistics_profile.csv")))
    if len(parts) == 1:
        return parts[0][1]
    total = sum(w for w, _ in parts)
    out = []
    for rows in zip(*(r for _, r in parts)):
        assert all(abs(r["x"] - rows[0]["x"]) < 1e-9 and abs(r["y"] - rows[0]["y"]) < 1e-9 for r in rows)
        c = dict(rows[0])
        means = {}
        for key in rows[0]:
            if key.startswith("mean_"):
                means[key] = sum(w * r[key] for (w, _), r in zip(parts, rows)) / total
                c[key] = means[key]
        for key in rows[0]:
            if key.startswith("rms_"):
                m = "mean_" + key[4:]
                second = sum(w * (r[key] ** 2 + r[m] ** 2) for (w, _), r in zip(parts, rows)) / total
                c[key] = math.sqrt(max(second - means[m] ** 2, 0.0))
            elif key.startswith("covariance_velocity_"):
                i, j = key[-2], key[-1]
                mi, mj = f"mean_velocity_{i}", f"mean_velocity_{j}"
                second = sum(w * (r[key] + r[mi] * r[mj]) for (w, _), r in zip(parts, rows)) / total
                c[key] = second - means[mi] * means[mj]
        out.append(c)
    return out


def mean_flow(folder):
    """The span and time means of a run (statistics over z): rows by (x, y).
    FOLDER may list the folders of consecutive windows, comma-separated."""
    rows = combined_rows([f for f in str(folder).split(",") if f])
    xs = sorted({round(r["x"], 6) for r in rows})
    by_x = {x: sorted((r for r in rows if round(r["x"], 6) == x), key=lambda r: r["y"]) for x in xs}
    return xs, by_x


def evaluate(folder, exp):
    xs, by_x = mean_flow(folder)
    # the reference speed of the experiment: the mean velocity at
    # x/H = −4, y/H = 5 (the first column of cells)
    uref = interp(5.0, [(r["y"], r["mean_velocity_x"]) for r in by_x[xs[0]]])
    q = 0.5 * uref * uref
    # the lower wall: the first cell row above y = 0 behind the step
    lower = [(x, by_x[x][0]) for x in xs if x > 0.0]
    cf = [(x, NU * r["mean_velocity_x"] / r["y"] / q) for x, r in lower]
    # x_r: the first change of sign of the wall shear from − to + after
    # x = 2 H (behind the corner vortices) that stays positive over the
    # next H, linear between the cells (a patch of reversed mean flow far
    # downstream, on the long cells of the outlet zone, is not the bubble)
    xr = None
    for (x0, c0), (x1, c1) in pairwise(cf):
        if x0 >= 2.0 and c0 < 0.0 <= c1:
            x = x0 + (x1 - x0) * (-c0) / (c1 - c0)
            if all(c > 0.0 for xc, c in cf if x < xc <= x + 1.0):
                xr = x
                break
    # C_p of the lower wall, referenced to the first cells above the step
    # near x = −4 H as the original data (cp_orig) are
    up = [(x, by_x[x][0]) for x in xs if x < 0.0]
    p_ref = up[0][1]["mean_pressure"]
    cp = [(x, (r["mean_pressure"] - p_ref) / q) for x, r in lower]
    profiles = {}
    for s in STATIONS:
        x = min(xs, key=lambda v: abs(v - s))
        col = by_x[x]
        u = [(r["y"], r["mean_velocity_x"] / uref) for r in col]
        uv = [(r["y"], -1000.0 * r["covariance_velocity_xy"] / uref**2) for r in col]
        uu = [(r["y"], 1000.0 * r["rms_velocity_x"] ** 2 / uref**2) for r in col]
        ex = exp["profiles"][float(s)]
        du = math.sqrt(sum((interp(y, u) - ue) ** 2 for y, ue, _, _ in ex) / len(ex))
        profiles[s] = {"x": x, "u": u, "uv": uv, "uu": uu, "du": du}
    shear1 = max(v for y, v in profiles[1]["uv"] if 0.5 < y < 1.5)
    # C_f and C_p over the resolved part of the wake, x/H up to 12 (the
    # cells grow to 0.3 H there and to 2.6 H at the outlet)
    near_cf = [(x, c) for x, c in exp["cf"] if 0.0 < x <= X_RESOLVED]
    near_cp = [(x, c) for x, c in exp["cp"] if 0.0 < x <= X_RESOLVED]
    dcf = math.sqrt(sum((interp(x, cf) - c) ** 2 for x, c in near_cf) / len(near_cf))
    dcp = math.sqrt(sum((interp(x, cp) - c) ** 2 for x, c in near_cp) / len(near_cp))
    return {"uref": uref, "xr": xr, "cf": cf, "cp": cp, "profiles": profiles, "shear1": shear1, "dcf": dcf, "dcp": dcp}


def describe(r):
    xr = "none" if r["xr"] is None else f"{r['xr']:.2f} ({r['xr'] / X_EXP - 1:+.0%})"
    du = ", ".join(f"{s}: {r['profiles'][s]['du']:.3f}" for s in STATIONS)
    return f"x_r/H {xr}; resolved -u'v' peak at x/H 1: {r['shear1']:.1f} (x1000); rms dU at x/H {du}; C_p rms {r['dcp']:.3f}"


# --------------------------------------------------------------- steps


def inflow_rows(line_csv):
    """The inflow table from the precursor's line at x = −4 H: one row per
    cell at its centroid, y = 1 + wall distance, u interpolated between the
    samples of the line, k and ω of the cell; then the slip top at y = 9."""
    data = table(line_csv)
    cells = {}
    for d in data:
        cells.setdefault(round(d["wall_distance"], 12), []).append(d)
    out = []
    for wd, samples in sorted(cells.items()):
        yc = 1.0 + wd
        best = min(samples, key=lambda d: abs(d["y"] - yc))
        below = [d for d in data if d["y"] <= yc]
        above = [d for d in data if d["y"] >= yc]
        lo, hi = (below[-1] if below else data[0]), (above[0] if above else data[-1])
        u = lo["u"] if hi["y"] == lo["y"] else lo["u"] + (hi["u"] - lo["u"]) * (yc - lo["y"]) / (hi["y"] - lo["y"])
        out.append((yc, u, best["k"], best["omega"]))
    out.append((9.0,) + out[-1][1:])
    return out


def precursor():
    folder = WORK / "precursor"

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rep = json.loads((folder / "flow.json").read_text())
        s = rep["solves"][-1] if "solves" in rep else rep
        xr = next(c["position"] for c in s["wall_crossings"] if c["name"] == "xr")
        made = inflow_rows(folder / "line_x-4.csv")
        ref = [(r["y"], r["u_n"], r["k"], r["omega"]) for r in table(TABLE)]
        same = len(made) == len(ref)
        dev = max(abs(m - r) / max(abs(r), 1e-12) for a, b in zip(made, ref) for m, r in zip(a, b)) if same else math.inf
        ok = abs(xr / X_EXP - 1) <= 0.10 and dev <= 1e-6
        return ok, f"x_r/H {xr:.3f} ({xr / X_EXP - 1:+.1%} of {X_EXP}); inflow table: {len(made)} rows, largest relative difference {dev:.1e}"

    return step("2D SST precursor and the inflow table", [FOEHN, "flow", str(PRECURSOR), "--quiet", "--out", str(folder)], judge)


def short(label, length):
    folder = WORK / f"short_{label}"
    command = [FOEHN, "flow", str(CASE), "--quiet", "--out", str(folder), "--set", "time.end_time=0.2", "--set", "output.statistics.start=0.1",
               "--set", "output.fields_times=[]", "--set", f'turbulence.hybrid.length="{length}"']

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        from les_fields import read_cells

        _, data = read_cells(str(folder / "fields.vtkhdf"), ["les_region", "hybrid_length"])
        lr, hl = data["les_region"], data["hybrid_length"]
        ok = float(lr.min()) >= 0.0 and float(lr.max()) <= 1.0 and float(hl.min()) > 0.0
        return ok, f"4 steps; les_region {lr.min():.2f} to {lr.max():.2f}; hybrid length {hl.min():.2e} to {hl.max():.2e} m"

    return step(f"DDES, {label}, four steps", command, judge)


def bands(max_dir, sla_dir):
    exp = experiment()
    a, b = evaluate(max_dir, exp), evaluate(sla_dir, exp)
    step("DDES max-extent (reported, no band)", [sys.executable, "-c", "pass"], lambda s, o, e: (True, describe(a)))
    ok = b["xr"] is not None and abs(b["xr"] / X_EXP - 1) <= 0.10 and b["shear1"] >= 0.5 * 7.05
    step("DDES sla against the experiment", [sys.executable, "-c", "pass"], lambda s, o, e: (ok, describe(b)))
    return a, b


def figure(max_dir, sla_dir, prefix, a, b):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from les_fields import plane, read_cells

    exp = experiment()
    fig, ax = plt.subplots(2, 1, figsize=(13, 6.6), dpi=160, constrained_layout=True)
    for axis, (folder, title) in zip(ax, ((max_dir, "Δ = max-extent (largest cell size)"), (sla_dir, "Δ = Δ_SLA (shear-layer-adapted)"))):
        last = str(folder).split(",")[-1]
        t_end = _window(last)[1]
        cents, data = read_cells(str(Path(last) / "fields.vtkhdf"), ["vorticity_magnitude"])
        xx, yy, g, at = plane(cents, data["vorticity_magnitude"], axis=2, at=1.0)
        from matplotlib.colors import LogNorm

        im = axis.pcolormesh(xx, yy, np.clip(g, 0.05, None), cmap="inferno", norm=LogNorm(vmin=0.05, vmax=50), shading="gouraud")
        axis.set_xlim(-2, 14)
        axis.set_ylim(0, 3)
        axis.set_aspect("equal")
        axis.fill_between([-2, 0], 0, 1, color="0.75")
        axis.set_title(f"{title}: |ω| at t = {t_end:.0f} H/U on the plane z = {at:.2f} H", fontsize=10)
        axis.set_xlabel("x/H")
        axis.set_ylabel("y/H")
        fig.colorbar(im, ax=axis, shrink=0.9, pad=0.01, label="|ω| H/U")
    fig.suptitle("SST-DDES of the backward-facing step at Re_H 36 000: the shear layer behind the step edge")
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)

    fig, ax = plt.subplots(1, 4, figsize=(20, 4.8), dpi=160, gridspec_kw={"width_ratios": [1.4, 1.4, 1, 1]})
    for r, col, name in ((a, "#d62728", "max-extent"), (b, "#1f77b4", "Δ_SLA")):
        ax[0].plot([x for x, _ in r["cf"]], [1000 * c for _, c in r["cf"]], color=col, lw=1.6, label=f"DDES {name}, x_r {r['xr']:.2f} H" if r["xr"] else f"DDES {name}")
    ax[0].plot([x for x, _ in exp["cf"]], [1000 * c for _, c in exp["cf"]], "ko", ms=4, label=f"Driver & Seegmiller, x_r {X_EXP} H")
    ax[0].axhline(0, color="0.6", lw=0.8)
    ax[0].set_xlim(0, 16)
    ax[0].set_xlabel("x/H")
    ax[0].set_ylabel("1000 C_f, lower wall")
    ax[0].set_title("Skin friction behind the step")
    ax[0].legend(frameon=False, fontsize=8)
    # mean velocity profiles at the four stations, drawn at x/H + 1.8 u/U
    scale = 1.8
    for r, col in ((a, "#d62728"), (b, "#1f77b4")):
        for s in STATIONS:
            p = r["profiles"][s]
            ax[1].plot([s + scale * v for _, v in p["u"]], [y for y, _ in p["u"]], color=col, lw=1.4)
    for s in STATIONS:
        ex = exp["profiles"][float(s)]
        ax[1].plot([s + scale * e[1] for e in ex], [e[0] for e in ex], "ko", ms=2.5)
        ax[1].axvline(s, color="0.8", lw=0.6, zorder=0)
    ax[1].set_xlim(0, 12.5)
    ax[1].set_ylim(0, 3)
    ax[1].set_xlabel(f"x/H + {scale} u/U")
    ax[1].set_ylabel("y/H")
    ax[1].set_title("Mean velocity at x/H = 1, 4, 6 and 10")
    for k, s in enumerate((1, 4)):
        axis = ax[2 + k]
        for r, col in ((a, "#d62728"), (b, "#1f77b4")):
            p = r["profiles"][s]
            axis.plot([v for _, v in p["uv"]], [y for y, _ in p["uv"]], color=col, lw=1.6)
        ex = exp["profiles"][float(s)]
        axis.plot([e[3] * -1 for e in ex], [e[0] for e in ex], "ko", ms=3.5)
        axis.set_ylim(0, 3)
        axis.set_xlabel("−1000 u'v'/U², resolved")
        axis.set_ylabel("y/H")
        axis.set_title(f"Resolved shear stress at x/H = {s}")
    fig.tight_layout()
    fig.savefig(f"{prefix}_profiles.png")
    plt.close(fig)
    print(f"wrote {prefix}_fields.png and {prefix}_profiles.png")


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("Grey area of hybrid RANS-LES: DDES of a backward-facing step (step 37)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    if ok or ONLY:
        precursor()
        short("max-extent", "max-extent")
        short("sla", "sla")
    if "--output" in sys.argv:
        i = sys.argv.index("--output")
        a, b = bands(sys.argv[i + 1], sys.argv[i + 2])
        if "--figure" in sys.argv:
            figure(sys.argv[i + 1], sys.argv[i + 2], sys.argv[sys.argv.index("--figure") + 1], a, b)
    else:
        print("SKIP  full DDES runs (t = 70, about 1.5 h each): give their folders with --output MAX_DIR SLA_DIR")
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
