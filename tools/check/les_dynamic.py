#!/usr/bin/env python3
"""One command that checks the dynamic procedure of the subgrid models
(step 37, item 7 of the LES list: `[les.dynamic]`) on this machine.

    python3 tools/check/les_dynamic.py                 # about 6 minutes after the build
    python3 tools/check/les_dynamic.py --only ranks    # the steps whose names hold the words
    python3 tools/check/les_dynamic.py --channel DIR   # also the bands of a finished channel run
    python3 tools/check/les_dynamic.py --figure PREFIX # also the gallery pictures

It builds foehn, runs the kernel tests of the models and of the dynamic
procedure (Germano identity, Lilly's contraction, the test filter width,
the Lagrangian relaxation) and the flow tests of `[les.dynamic]` and of
the diagnostic rows, checks what LES001 refuses, runs the viscous
Taylor–Green vortex at Re 1600 of
examples/cases/flow/les_taylor_green_dynamic.toml (32³ cells,
Crank–Nicolson, t = 0 to 10) with dynamic Smagorinsky averaged over the
volume and dynamic σ averaged along the path lines, and runs a small
vortex on one rank and on three ranks for each averaging (`lagrangian`,
`volume`, `planes`, `local`) and through a restart. One line per step:
PASS or FAIL and the numbers that matter; the whole output of a step is in
target/les-dynamic-check/NN-<step>.log. The last line says whether every
step passed; the exit status is 0 only then.

The bands come from the DNS and the definitions, not from stored results:
the peak of the dissipation rate −dK/dt per unit volume within 25 % of the
DNS value 0.0127 (Brachet et al., J. Fluid Mech. 130 (1983), the reference
of DeBonis, AIAA 2013-0382; the band of tools/check/les_subgrid.py); the
subgrid row of the ledger above the numerical one at the peak (the model,
not the scheme, carries the cascade); C_s = √C of the dynamic Smagorinsky
model between 0.1 and 0.2 at t = 8, the range of the static constants in
use (0.1 in channels, 0.17 of Lilly 1967 for isotropic turbulence, 0.2);
the Lagrangian coefficient positive and varying in space. On ranks every
output file has the bytes of one rank (D93); a run continued from its
restart file has the bytes of the run without the stop, and without the
Lagrangian averages of the file it does not (they carry the state).

The channel at Re_tau 180 with dynamic Smagorinsky averaged over the
planes (examples/cases/flow/les_channel_dynamic_re180.toml, 48³ cells,
t = 150) takes about 1 to 1.5 hours on four cores and is not run here:
`--channel DIR` reads its output folder against the bands of
tools/check/les_statistics.py (Dean's Re_tau within 12 %, U+ = y+ at the
wall, the log law within 2, u_rms+ peak, total shear stress) and checks
that C falls toward the walls by itself: C of the first cell below 10 % of
its largest value (the static model would need a wall damping).
"""

import csv
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "check"))
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-dynamic-check"
FOEHN = str(TARGET / "ci" / "foehn")
FLOW = REPO / "examples" / "cases" / "flow"
CASE = FLOW / "les_taylor_green_dynamic.toml"
VOLUME = (2 * math.pi) ** 3
DNS_PEAK = 0.0127
ONLY = sys.argv[sys.argv.index("--only") + 1].lower().split(",") if "--only" in sys.argv else None

results = []
runs = {}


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


def tests(status, out, err):
    counts = [int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out + err)]
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out + err))
    return status == 0 and sum(counts) > 0, f"{sum(counts)} passed, {failed} failed"


# ------------------------------------------------------ Taylor-Green runs


def ledger(folder):
    with open(folder / "balance.csv") as handle:
        rows = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    series = []
    for r in rows:
        f = {k: float(v) for k, v in r.items() if v not in (None, "")}
        series.append(
            {
                "t": f["time"],
                "eps": -f["storage"] / VOLUME,
                "subgrid": f.get("subgrid_dissipation", 0.0) / VOLUME,
                "numerical": f["numerical_dissipation"] / VOLUME,
            }
        )
    return series


def coefficients(folder):
    """The coefficient fields of the run: time → (mean, min, max)."""
    from les_fields import read_cells

    out = {}
    for path in sorted(folder.glob("fields_*.vtkhdf")):
        steps = int(re.findall(r"(\d+)", path.name)[0])
        _, data = read_cells(str(path), ["sgs_dynamic_coefficient"])
        c = data["sgs_dynamic_coefficient"]
        out[round(steps * 0.05, 6)] = (float(c.mean()), float(c.min()), float(c.max()))
    return out


def variant(label, model, averaging, static=False):
    text = CASE.read_text().replace('model = "smagorinsky"', f'model = "{model}"')
    if static:
        text = text[: text.index("[les.dynamic]")]
    else:
        text = text.replace('averaging = "volume"', f'averaging = "{averaging}"')
    path = WORK / f"{label}.toml"
    path.write_text(text)
    return path


def taylor_green(label, model, averaging, judge_c):
    path = variant(label, model, averaging)
    folder = WORK / "output" / label

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        s = ledger(folder)
        peak = max(s, key=lambda x: x["eps"])
        cs = coefficients(folder)
        runs[label] = {"series": s, "coef": cs}
        dev = peak["eps"] / DNS_PEAK - 1
        ok_c, note_c = judge_c(cs)
        checks = [
            (s[-1]["t"] > 9.99, f"t_end {s[-1]['t']:.2f}"),
            (abs(dev) <= 0.25, f"peak {peak['eps']:.5f} ({dev:+.0%} of DNS) at t {peak['t']:.2f}"),
            (peak["subgrid"] > peak["numerical"], f"subgrid {peak['subgrid']:.4f} > numerical {peak['numerical']:.4f}"),
            (ok_c, note_c),
        ]
        return all(ok for ok, _ in checks), "; ".join(t if ok else f"NOT MET: {t}" for ok, t in checks)

    return step(f"Taylor-Green Re 1600, {label}", [FOEHN, "flow", str(path), "--quiet"], judge)


def smagorinsky_band(cs):
    mean, lo, hi = cs[8.0]
    c_s = math.sqrt(max(mean, 0.0))
    return 0.1 <= c_s <= 0.2 and lo == hi, f"C_s {c_s:.3f} at t 8 (one value: {lo == hi})"


def lagrangian_band(cs):
    mean, lo, hi = cs[8.0]
    return lo >= 0.0 and hi > lo and mean > 0.0, f"C at t 8 from {lo:.3f} to {hi:.3f}, mean {mean:.3f}"


# ----------------------------------------------------- ranks and restart

SMALL = """case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 3
upper = [6.283185307179586, 6.283185307179586, 6.283185307179586]
cells = [16, 16, 16]
[fluid]
density = 1.0
viscosity = 6.25e-4
[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "periodic"
partner = "ymax"
[boundary.ymax]
type = "periodic"
[boundary.zmin]
type = "periodic"
partner = "zmax"
[boundary.zmax]
type = "periodic"
[initial]
velocity = ["sin(x)*cos(y)*cos(z) + 0.1*sin(3*z)", "-cos(x)*sin(y)*cos(z)", "0.2*sin(2*x)*cos(y)"]
[solver]
algorithm = "piso"
outer_iterations = 3
rhie_chow = "transient"
[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true
[time]
scheme = "crank-nicolson"
time_step = 0.05
steps = 6
[les]
model = "{model}"
[les.dynamic]
averaging = "{averaging}"
{extra}
[balance]
every = 2
[output]
fields_every = 3
"""

SMALL_RUNS = {
    "lagrangian": ("sigma", ""),
    "volume": ("smagorinsky", ""),
    "planes": ("wale", 'homogeneous = ["x"]'),
    "local": ("vreman", "max_coefficient = 0.5"),
}


def small_case(averaging):
    model, extra = SMALL_RUNS[averaging]
    path = WORK / f"small_{averaging}.toml"
    path.write_text(SMALL.format(model=model, averaging=averaging, extra=extra))
    return path


def output_files(folder):
    return sorted(p.name for p in Path(folder).iterdir() if p.suffix in (".csv", ".vtkhdf", ".h5") and p.name != "ranks.vtkhdf")


def clean(folder):
    if folder.exists():
        for p in sorted(folder.rglob("*"), reverse=True):
            p.unlink() if p.is_file() else p.rmdir()


def same_as_one_rank(averaging):
    case = small_case(averaging)

    def go(n):
        out = WORK / f"ranks-{averaging}-{n}"
        clean(out)
        status, o, e, _ = run([FOEHN, "flow", str(case), "--quiet", "--ranks", str(n), "--out", str(out)])
        return status, o + e, out

    def judge(status, out, err):
        s1, t1, f1 = go(1)
        if s1 != 0:
            return False, "one rank failed: " + last_line(t1)
        s3, t3, f3 = go(3)
        if s3 != 0:
            return False, "three ranks failed: " + last_line(t3)
        files = output_files(f1)
        differ = [f for f in files if not (f3 / f).exists() or (f3 / f).read_bytes() != (f1 / f).read_bytes()]
        if differ:
            return False, f"{', '.join(differ)} differ from one rank"
        return True, f"{SMALL_RUNS[averaging][0]}: {len(files)} files bitwise one rank on 3 ranks"

    return step(f"{averaging} on ranks", [sys.executable, "-c", "pass"], judge)


def restart(averaging):
    case = small_case(averaging)

    def judge(status, out, err):
        base = [FOEHN, "flow", str(case), "--quiet", "--set", "output.fields_every=0"]
        straight, part, cont, bare = (WORK / f"restart-{averaging}-{k}" for k in ("straight", "part", "cont", "bare"))
        for f in (straight, part, cont, bare):
            clean(f)
        for cmd in (
            base + ["--out", str(straight)],
            base + ["--out", str(part), "--set", "time.steps=3"],
            base + ["--out", str(cont), "--restart", str(part / "restart.h5")],
        ):
            s, o, e, _ = run(cmd)
            if s != 0:
                return False, last_line(e or o)
        same = (cont / "fields.vtkhdf").read_bytes() == (straight / "fields.vtkhdf").read_bytes()
        note = f"6 steps against 3 + restart + 3: {'bitwise' if same else 'DIFFERENT'}"
        if averaging != "lagrangian":
            return same, note
        # the same restart without the averages: must differ
        import h5py

        bare_file = WORK / f"restart-{averaging}-bare.h5"
        bare_file.write_bytes((part / "restart.h5").read_bytes())
        with h5py.File(bare_file, "r+") as f:
            has = "les_dynamic_lm" in f and "les_dynamic_mm" in f
            for k in ("les_dynamic_lm", "les_dynamic_mm"):
                if k in f:
                    del f[k]
        s, o, e, _ = run(base + ["--out", str(bare), "--restart", str(bare_file)])
        if s != 0:
            return False, last_line(e or o)
        differs = (bare / "fields.vtkhdf").read_bytes() != (straight / "fields.vtkhdf").read_bytes()
        return same and has and differs, note + f"; averages in the file: {has}; without them the run differs: {differs}"

    return step(f"{averaging} through a restart", [sys.executable, "-c", "pass"], judge)


def refusal(text, words):
    path = WORK / f"refused_{len(results)}.toml"
    path.write_text(text)

    def judge(status, out, err):
        t = out + err
        ok = status != 0 and "LES001" in t and words in t
        line = next((l.strip() for l in t.splitlines() if "LES001" in l), last_line(t))
        line = line.split(".toml: ")[-1].split("LES001: ")[-1]
        return ok, ("LES001: " + line[:80]) if ok else "not refused: " + last_line(t)

    return [FOEHN, "flow", str(path), "--check"], judge


def refusals():
    base = SMALL.format(model="smagorinsky", averaging="volume", extra="")
    yield "refuses model none", base.replace('model = "smagorinsky"', 'model = "none"'), "needs a model"
    yield "refuses planes without directions", base.replace('averaging = "volume"', 'averaging = "planes"'), "homogeneous"
    yield "refuses a filter ratio below 1", base.replace('averaging = "volume"', 'averaging = "volume"\nfilter_ratio = 0.9'), "must be a number > 1"


# --------------------------------------------------------------- channel


def channel_bands(folder):
    import les_statistics as ls
    import numpy as np
    from les_fields import read_cells

    ok, note = ls.bands(folder)
    cents, data = read_cells(str(Path(folder) / "fields.vtkhdf"), ["sgs_dynamic_coefficient"])
    y = np.round(cents[:, 1], 6)
    c = data["sgs_dynamic_coefficient"]
    levels = np.unique(y)
    prof = np.array([c[y == v].mean() for v in levels])
    wall = 0.5 * (prof[0] + prof[-1])
    top = prof.max()
    ok_c = wall < 0.1 * top
    return ok and ok_c, note + f"; C at the wall cells {wall:.2e} {'<' if ok_c else 'NOT <'} 10 % of its largest {top:.4f} (C_s {math.sqrt(top):.3f})"


# --------------------------------------------------------------- figures


def figure(prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # the static models beside the dynamic ones
    for label, model in (("static_smagorinsky", "smagorinsky"), ("static_sigma", "sigma")):
        path = variant(label, model, "", static=True)
        s, o, e, _ = run([FOEHN, "flow", str(path), "--quiet"])
        if s == 0:
            runs[label] = {"series": ledger(WORK / "output" / label)}
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6), dpi=160)
    styles = {
        "dynamic_smagorinsky": ("#d62728", "-", "dynamic Smagorinsky, volume average"),
        "dynamic_sigma": ("#1f77b4", "-", "dynamic σ, Lagrangian average"),
        "static_smagorinsky": ("#d62728", ":", "Smagorinsky, C_s = 0.17"),
        "static_sigma": ("#1f77b4", ":", "σ, C = 1.35"),
    }
    for label, (col, ls_, name) in styles.items():
        if label not in runs:
            continue
        s = runs[label]["series"]
        ax[0].plot([x["t"] for x in s], [x["eps"] for x in s], ls_, color=col, lw=1.8, label=name)
    ax[0].plot([9.0], [DNS_PEAK], "k*", ms=12, label="DNS peak (Brachet et al. 1983)")
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("−dK/dt per unit volume")
    ax[0].set_title("Dissipation rate, Taylor–Green vortex Re 1600, 32³")
    ax[0].legend(frameon=False, fontsize=8)
    for label, col, name, f in (
        ("dynamic_smagorinsky", "#d62728", "C_s = √C, dynamic Smagorinsky", math.sqrt),
        ("dynamic_sigma", "#1f77b4", "√C / 1.35 · 0.17, dynamic σ (scaled)", lambda c: math.sqrt(c) / 1.35 * 0.17),
    ):
        cs = runs.get(label, {}).get("coef", {})
        t = sorted(cs)
        ax[1].plot(t, [f(max(cs[x][0], 0.0)) for x in t], "o-", color=col, ms=4, label=name)
    ax[1].axhline(0.17, color="0.5", ls=":", lw=1, label="Lilly's 0.17")
    ax[1].set_xlabel("t")
    ax[1].set_ylabel("coefficient (volume mean)")
    ax[1].set_ylim(0, 0.25)
    ax[1].set_title("The coefficient the procedure finds")
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{prefix}_taylor_green.png")
    plt.close(fig)

    # no field plane of the vortex: its symmetries make a symbol-like picture;
    # the field picture is the channel's (--channel DIR --figure PREFIX)
    print(f"wrote {prefix}_taylor_green.png")


def channel_figure(folder, prefix):
    import matplotlib

    matplotlib.use("Agg")
    import les_statistics as ls
    import matplotlib.pyplot as plt
    import numpy as np
    from les_fields import plane, read_cells

    c = ls.channel(folder)
    cents, data = read_cells(str(Path(folder) / "fields.vtkhdf"), ["sgs_dynamic_coefficient", "sgs_viscosity_ratio", "velocity_x"])
    y = np.round(cents[:, 1], 6)
    levels = np.unique(y)
    yw = np.minimum(levels, 2.0 - levels)
    co = np.array([data["sgs_dynamic_coefficient"][y == v].mean() for v in levels])
    ratio = np.array([data["sgs_viscosity_ratio"][y == v].mean() for v in levels])
    yp = yw * c["u_tau"] / ls.NU
    half = levels < 1.0
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6), dpi=160, gridspec_kw={"width_ratios": [1, 1, 1.5]})
    ax[0].semilogx(yp[half], np.sqrt(np.maximum(co[half], 0)), "o-", color="#d62728", ms=4, label="C_s = √C, lower half")
    ax[0].semilogx(yp[~half], np.sqrt(np.maximum(co[~half], 0)), "s--", color="#ff7f0e", ms=3, mfc="none", label="upper half")
    ax[0].axhline(0.17, color="0.5", ls=":", lw=1, label="static 0.17")
    ax[0].set_xlabel("y+")
    ax[0].set_title("Dynamic C_s over the planes y = const")
    ax[0].legend(frameon=False, fontsize=8)
    p = c["profile"]
    ax[1].semilogx([x["yp"] for x in p], [x["up"] for x in p], "o-", color="#1f77b4", ms=4, label=f"dynamic Smagorinsky, Re_tau {c['re_tau']:.0f}")
    yy = np.logspace(-0.5, math.log10(max(x["yp"] for x in p)), 100)
    ax[1].semilogx(yy[yy < 12], yy[yy < 12], "k--", lw=1, label="U+ = y+")
    ax[1].semilogx(yy[yy > 20], 2.5 * np.log(yy[yy > 20]) + 5.5, "k:", lw=1.4, label="2.5 ln y+ + 5.5")
    ax[1].set_xlabel("y+")
    ax[1].set_ylabel("U+")
    ax[1].set_title(f"Mean velocity (Dean: Re_tau {ls.DEAN_RE_TAU:.0f})")
    ax[1].legend(frameon=False, fontsize=8)
    xb, ybb, g, _ = plane(cents, data["sgs_viscosity_ratio"], axis=2, at=math.pi / 2)
    im = ax[2].pcolormesh(xb, ybb, g, cmap="magma", shading="gouraud")
    ax[2].set_aspect("equal")
    ax[2].set_xlabel("x")
    ax[2].set_ylabel("y")
    ax[2].set_title("ν_sgs/ν on the plane z = π/2: zero at both walls", fontsize=10)
    fig.colorbar(im, ax=ax[2], shrink=0.8, pad=0.01)
    fig.suptitle("Plane channel at Re_tau ≈ 180, 48³ cells: the Smagorinsky model with the dynamic procedure needs no wall damping")
    fig.tight_layout()
    fig.savefig(f"{prefix}_channel.png")
    plt.close(fig)
    print(f"wrote {prefix}_channel.png")


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("Dynamic procedure of the subgrid models (step 37, item 7)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("kernel tests: models, dynamic procedure", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "turb::sgs"], tests)
    step("flow tests: [les.dynamic]", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "les::"], tests)
    step("flow tests: diagnostic rows", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "diag::"], tests)
    if ok or ONLY:
        for name, text, words in refusals():
            command, judge = refusal(text, words)
            step(name, command, judge)
        taylor_green("dynamic_smagorinsky", "smagorinsky", "volume", smagorinsky_band)
        taylor_green("dynamic_sigma", "sigma", "lagrangian", lagrangian_band)
        for averaging in SMALL_RUNS:
            same_as_one_rank(averaging)
        for averaging in ("lagrangian", "volume"):
            restart(averaging)
    if "--channel" in sys.argv:
        folder = sys.argv[sys.argv.index("--channel") + 1]
        step("channel Re_tau 180 against the bands", [sys.executable, "-c", "pass"], lambda s, o, e: channel_bands(folder))
        if "--figure" in sys.argv:
            channel_figure(folder, sys.argv[sys.argv.index("--figure") + 1])
    else:
        print("SKIP  channel Re_tau 180 (t = 150, 1 to 1.5 h on 4 cores): give its folder with --channel")
    if "--figure" in sys.argv:
        figure(sys.argv[sys.argv.index("--figure") + 1])
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
