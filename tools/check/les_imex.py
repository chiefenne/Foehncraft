"""One command that checks the IMEX Runge–Kutta step (step 37, LES7,
D483) on this machine.

    python3 tools/check/les_imex.py [--only N[,N]] [--full] [--figure PATH]

`time.scheme = "rk3-imex"` takes the convection with the explicit RK3 of
Wray and the diffusion (molecular and subgrid stress) with the implicit
coefficients of Spalart, Moser & Rogers (1991), so that the diffusion
number ν Δt/Δy² of a wall-resolved mesh no longer limits the step. The
command builds foehn, runs the unit test of the two tables (order
conditions and the low-storage form), checks that the scheme is refused
with a RANS model (LES003), and then:

* the start-up of plane Poiseuille flow (2D channel, half height 1,
  body force G = 2ν, 64 cells across with a grading of 20: the first cell
  is 0.0048 high; rk3 runs at Δt 0.0015 and diverges at 0.0017). rk3 at
  Δt = 0.05 must diverge (a diffusion number of 21); rk3-imex at Δt = 0.4
  to 0.05 (250 to 31 times the explicit limit) must run, its kinetic
  energy at t = 20 must lie within 0.5 % of the analytic series solution
  (Fourier series of the suddenly forced channel; the band is the spatial
  error of the mesh) and the observed order of the step against
  Δt = 0.00625 must lie within 0.3 of 2;
* the order on the advected shear wave u = sin(y − t) e^(−νt) (convection
  and diffusion, no pressure; ν k/U = 0.01, so the explicit convection
  rules the error) within 0.3 of 3, the order of the convection part;
* the Taylor–Green vortex at Re 1600, t = 0 to 2, rk3-imex against rk3 at
  the same step: the kinetic energy within 0.5 %.

`--full` adds the Taylor–Green vortex to t = 12 (rk3-imex at Δt 0.05 and
0.1, rk3 at Δt 0.05; the dissipation peak within 25 % of the DNS value
0.0127 of Brachet et al. 1983). `--figure PATH` draws the gallery chart
(the channel start-up against the analytic solution and the order of both
studies). Each step prints PASS or FAIL with the numbers that matter;
the output is kept in target/les-imex-check/; the last line says whether
every step passed and the exit status is 0 only then. The bands come from
the order of the scheme, the analytic solution and the DNS, not from
stored results.
"""

import csv
import math
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-imex-check"
FOEHN = str(TARGET / "ci" / "foehn")
TGV = REPO / "examples" / "cases" / "flow" / "les_taylor_green_re1600.toml"
STARTUP = REPO / "examples" / "cases" / "flow" / "les_imex_channel_startup.toml"
VOLUME = (2 * math.pi) ** 3
DNS_PEAK = 0.0127
NU = 0.01
G = 2 * NU
END = 20.0
STARTUP_STEPS = ["0.4", "0.2", "0.1", "0.05"]
STARTUP_REFERENCE = "0.00625"
WAVE_STEPS = ["0.2", "0.1", "0.05", "0.025"]
WAVE_REFERENCE = "0.00625"

results = []
order = {}
startup = {}
full = {}

WAVE = """case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [6.283185307179586, 6.283185307179586, 0.2]
cells = [32, 32, 1]
[fluid]
density = 1.0
viscosity = 0.01
operating_pressure = 100000.0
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
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[initial]
velocity = ["sin(y)", "1.0", "0"]
[solver]
algorithm = "piso"
correctors = 2
rhie_chow = "transient"
[solver.pressure]
tolerance = 1e-12
[solver.momentum]
tolerance = 1e-12
scheme = "central"
kinetic_energy_preserving = true
[time]
scheme = "SCHEME"
time_step = DT
end_time = 2.0
[balance]
every = 1
[output]
vtkhdf = false
wall_csv = false
"""


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def wanted(number):
    if "--only" not in sys.argv:
        return True
    picked = sys.argv[sys.argv.index("--only") + 1]
    return str(number) in picked.split(",")


def step(name, command, judge):
    number = len(results) + 1
    if not wanted(number) and number > 1:
        results.append((name, None))
        print(f"SKIP  {name:<40} (--only)", flush=True)
        return True
    start = time.time()
    status, out, err, _ = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    seconds = time.time() - start
    results.append((name, passed))
    tail = "" if passed else f" (log {log.relative_to(TARGET)})"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<40} {note}{tail}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def tests(status, out, err):
    counts = [int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out + err)]
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out + err))
    return status == 0 and sum(counts) > 0, f"{sum(counts)} passed, {failed} failed"


def refused(status, out, err):
    text = out + err
    reason = next((l.strip() for l in text.splitlines() if "LES003" in l or "rk3" in l), last_line(text))
    return status != 0 and "LES003" in text, "refused: " + reason[-80:]


def ledger(name):
    with open(WORK / "output" / name / "balance.csv") as handle:
        rows = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    if not rows:
        raise ValueError(f"{name}: empty balance.csv")
    fields = list(rows[0])
    if "kinetic_energy" not in fields:
        raise KeyError(f"{name}: no kinetic_energy column; the columns are {', '.join(fields)}")
    return [{k: float(v) for k, v in r.items() if v not in (None, "")} for r in rows]


def flow(path, threads=None):
    command = [FOEHN, "flow", str(path), "--quiet"]
    if threads:
        command += ["--threads", str(threads)]
    start = time.time()
    done = subprocess.run(command, cwd=WORK, capture_output=True, text=True, check=False)
    return done.returncode, time.time() - start, done.stdout + done.stderr


def startup_case(scheme, dt, name):
    text = STARTUP.read_text()
    text = text.replace('scheme = "rk3-imex"', f'scheme = "{scheme}"').replace("time_step = 0.2", f"time_step = {dt}")
    path = WORK / f"{name}.toml"
    path.write_text(text)
    return path


def grading_heights(n_half, ratio):
    """The cell heights of one half of the symmetric geometric grading
    (first cell at the wall, last at the centre, ratio last/first)."""
    r = ratio ** (1.0 / (n_half - 1))
    h1 = 1.0 / sum(r**i for i in range(n_half))
    return [h1 * r**i for i in range(n_half)]


def analytic_u(yc, t):
    """The suddenly forced channel: u = G/(2ν)(1 − η²) minus its Fourier
    series decaying with exp(−(2n+1)²π²νt/4), η = y − 1."""
    eta = yc - 1.0
    u = G / (2 * NU) * (1 - eta * eta)
    for n in range(200):
        k = 2 * n + 1
        u -= 16 * G / (NU * math.pi**3 * k**3) * (-1) ** n * math.cos(k * math.pi * eta / 2) * math.exp(-(k * math.pi) ** 2 * NU * t / 4)
    return u


def analytic_k(t, cells, width):
    """The kinetic energy ½ Σ u_c² V_c of the analytic profile sampled at
    the cell centres of the mesh (the midpoint rule of the finite volumes)."""
    half = grading_heights(cells // 2, 20.0)
    heights = half + half[::-1]
    k, y = 0.0, 0.0
    for h in heights:
        u = analytic_u(y + h / 2, t)
        k += 0.5 * u * u * h * width
        y += h
    return k


def startup_explicit():
    path = startup_case("rk3", "0.05", "startup_rk3_0.05")

    def judge(status, out, err):
        code, seconds, text = flow(path, 1)
        says = "diverged" in text or "RUN" in text or "diverg" in text
        return code != 0 and says, f"rk3 at Δt 0.05 (diffusion number 21) stops: {last_line(text)[-70:]}"

    return step("channel start-up, rk3 at the IMEX step", [sys.executable, "-c", "pass"], judge)


def startup_study():
    names = {dt: f"startup_imex_{dt}" for dt in STARTUP_STEPS + [STARTUP_REFERENCE]}
    paths = {dt: startup_case("rk3-imex", dt, n) for dt, n in names.items()}

    def judge(status, out, err):
        with ThreadPoolExecutor(max_workers=4) as pool:
            done = dict(zip(paths, pool.map(lambda p: flow(p, 1), paths.values())))
        bad = [dt for dt, d in done.items() if d[0] != 0]
        if bad:
            return False, "runs failed at Δt " + ", ".join(bad)
        series = {dt: ledger(names[dt]) for dt in paths}
        k = {dt: s[-1]["kinetic_energy"] for dt, s in series.items()}
        exact = analytic_k(END, 64, 4.0)
        errors = [abs(k[dt] - k[STARTUP_REFERENCE]) for dt in STARTUP_STEPS]
        rates = [math.log2(a / b) for a, b in zip(errors, errors[1:])]
        dev = {dt: k[dt] / exact - 1 for dt in STARTUP_STEPS}
        startup.update({"series": series, "errors": errors, "rates": rates, "exact": exact, "dev": dev, "wall": {dt: d[1] for dt, d in done.items()}})
        order["startup"] = (STARTUP_STEPS, errors, rates)
        ok = all(abs(d) <= 0.005 for d in dev.values()) and abs(rates[-1] - 2.0) <= 0.3
        return ok, (
            f"K(t=20) vs analytic {', '.join(f'{dev[dt]:+.2%}' for dt in STARTUP_STEPS)} (Δt {', '.join(STARTUP_STEPS)}); "
            f"order {', '.join(f'{r:.2f}' for r in rates)} (expected 2)"
        )

    return step("channel start-up, rk3-imex vs analytic", [sys.executable, "-c", "pass"], judge)


def wave_order():
    paths = []
    for dt in WAVE_STEPS + [WAVE_REFERENCE]:
        path = WORK / f"wave_imex_{dt}.toml"
        path.write_text(WAVE.replace("SCHEME", "rk3-imex").replace("DT", dt))
        paths.append(path)

    def judge(status, out, err):
        with ThreadPoolExecutor(max_workers=4) as pool:
            done = list(pool.map(lambda p: flow(p, 1), paths))
        bad = [p.name for p, d in zip(paths, done) if d[0] != 0]
        if bad:
            return False, "runs failed: " + ", ".join(bad)
        k = {dt: ledger(f"wave_imex_{dt}")[-1]["kinetic_energy"] for dt in WAVE_STEPS + [WAVE_REFERENCE]}
        errors = [abs(k[dt] - k[WAVE_REFERENCE]) for dt in WAVE_STEPS]
        rates = [math.log2(a / b) for a, b in zip(errors, errors[1:])]
        order["wave"] = (WAVE_STEPS, errors, rates)
        return abs(rates[-1] - 3.0) <= 0.3, (
            f"errors {', '.join(f'{e:.1e}' for e in errors)}; order {', '.join(f'{r:.2f}' for r in rates)} (expected 3)"
        )

    return step("order on the shear wave, rk3-imex", [sys.executable, "-c", "pass"], judge)


def tgv(scheme, dt, end, name):
    text = TGV.read_text().replace('scheme = "crank-nicolson"', f'scheme = "{scheme}"')
    text = text.replace("time_step = 0.05", f"time_step = {dt}").replace("end_time = 12.0", f"end_time = {end}")
    text = text.replace("vtkhdf = true", "vtkhdf = false")
    path = WORK / f"{name}.toml"
    path.write_text(text)
    return path


def tgv_short():
    paths = {"imex": tgv("rk3-imex", 0.05, 2.0, "tgv_imex_short"), "rk3": tgv("rk3", 0.05, 2.0, "tgv_rk3_short")}

    def judge(status, out, err):
        with ThreadPoolExecutor(max_workers=2) as pool:
            done = dict(zip(paths, pool.map(lambda p: flow(p, 2), paths.values())))
        if any(d[0] != 0 for d in done.values()):
            return False, "a run failed"
        k = {s: ledger(f"tgv_{s}_short")[-1]["kinetic_energy"] / VOLUME for s in paths}
        dev = k["imex"] / k["rk3"] - 1
        return abs(dev) <= 0.005, (
            f"K(t=2) rk3-imex {k['imex']:.5f}, rk3 {k['rk3']:.5f} ({dev:+.2%}); wall {done['imex'][1]:.0f} s against {done['rk3'][1]:.0f} s"
        )

    return step("Taylor-Green t 0..2, rk3-imex vs rk3", [sys.executable, "-c", "pass"], judge)


def tgv_full():
    runs = {"rk05": ("rk3", 0.05), "im05": ("rk3-imex", 0.05), "im10": ("rk3-imex", 0.1)}
    paths = {n: tgv(s, dt, 12.0, f"tgv_{n}") for n, (s, dt) in runs.items()}

    def judge(status, out, err):
        with ThreadPoolExecutor(max_workers=3) as pool:
            done = dict(zip(paths, pool.map(lambda p: flow(p, 1), paths.values())))
        if any(d[0] != 0 for d in done.values()):
            return False, "a run failed"
        notes, ok = [], True
        for n in runs:
            s = ledger(f"tgv_{n}")
            series = [{"t": r["time"], "eps": -r["storage"] / VOLUME} for r in s]
            peak = max(series, key=lambda x: x["eps"])
            full[n] = {"series": series, "peak": peak, "wall": done[n][1], "dt": runs[n][1]}
            dev = peak["eps"] / DNS_PEAK - 1
            notes.append(f"{n} peak {peak['eps']:.4f} ({dev:+.0%}) {done[n][1]:.0f} s")
            ok = ok and abs(dev) <= 0.25
        return ok, "; ".join(notes)

    return step("Taylor-Green t 0..12, three runs", [sys.executable, "-c", "pass"], judge)


def explicit_runs():
    """rk3 just below and above its diffusion limit on the start-up channel
    (for the chart: Δt 0.0015 runs, 0.0017 diverges)."""
    paths = {dt: startup_case("rk3", dt, f"startup_rk3_{dt}") for dt in ("0.0015", "0.0017")}
    for path in paths.values():
        path.write_text(path.read_text().replace("every = 1", "every = 50"))
    with ThreadPoolExecutor(max_workers=2) as pool:
        done = dict(zip(paths, pool.map(lambda p: flow(p, 1), paths.values())))
    return {dt: {"series": ledger(f"startup_rk3_{dt}"), "wall": d[1], "ok": d[0] == 0} for dt, d in done.items()}


def figure(path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator

    explicit = explicit_runs()
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), dpi=160, constrained_layout=True)
    ts = [0.1 * i for i in range(1, 201)]
    ax[0].semilogy(ts, [analytic_k(t, 64, 4.0) for t in ts], color="black", lw=4.0, alpha=0.3, label="analytic (Fourier series)")
    for dt, color, style in (("0.0017", "#d62728", "-"), ("0.0015", "#7f7f7f", "-")):
        e = explicit[dt]
        s = [r for r in e["series"] if r["kinetic_energy"] > 0]
        steps = round(float(s[-1]["time"]) / float(dt))
        what = f"{steps} steps, {e['wall']:.0f} s" if e["ok"] else f"diverges at t {float(s[-1]['time']):.1f}"
        ax[0].semilogy([r["time"] for r in s], [r["kinetic_energy"] for r in s], color=color, ls=style, lw=1.6, label=f"rk3, Δt {dt} ({what})")
    for dt, color, marker in (("0.4", "#1f77b4", "o"), ("0.1", "#2ca02c", None)):
        s = startup["series"][dt]
        steps = round(END / float(dt))
        ax[0].semilogy([r["time"] for r in s], [r["kinetic_energy"] for r in s], color=color, lw=1.4, marker=marker, ms=3.2, ls="none" if marker else "--", label=f"rk3-imex, Δt {dt} ({steps} steps, {startup['wall'][dt]:.1f} s)")
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("kinetic energy ½∫u² dV")
    ax[0].set_ylim(1e-6, 1.0)
    ax[0].set_title("Suddenly forced channel, first cell 0.0048 high")
    ax[0].legend(frameon=False, fontsize=8, loc="lower right")
    marks = {"startup": ("channel start-up (diffusion)", "#1f77b4", "o-"), "wave": ("advected shear wave", "#2ca02c", "s-")}
    ticks = set()
    for key, (label, color, style) in marks.items():
        if key not in order:
            continue
        steps, errors, rates = order[key]
        dts = [float(d) for d in steps]
        ticks.update(dts)
        slope = 2 if key == "startup" else 3
        ax[1].loglog(dts, errors, style, color=color, lw=1.9, label=f"{label}: order {rates[-1]:.2f} (dotted: slope {slope})")
        ax[1].loglog(dts, [errors[-1] * (d / dts[-1]) ** slope for d in dts], color="black", ls=":", lw=1)
    ax[1].xaxis.set_major_locator(FixedLocator(sorted(ticks)))
    ax[1].xaxis.set_minor_locator(NullLocator())
    ax[1].set_xticklabels([f"{t:g}" for t in sorted(ticks)])
    ax[1].set_xlabel("time step Δt")
    ax[1].set_ylabel("error of the kinetic energy")
    ax[1].set_title("Order of the IMEX step")
    ax[1].legend(frameon=False, fontsize=8)
    fig.suptitle("IMEX Runge–Kutta 3 (rk3-imex): explicit convection, implicit diffusion")
    fig.savefig(path)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("LES7 IMEX Runge-Kutta step: stiff diffusion, order, Taylor-Green against rk3 (D483)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("IMEX table test", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "rk::"], tests)
    if ok:
        rans = WORK / "imex_with_sst.toml"
        text = tgv("rk3-imex", 0.05, 1.0, "imex_base").read_text()
        rans.write_text(text.replace("\n[les]\nmodel = \"sigma\"\n", '\n[turbulence]\nmodel = "k-omega-sst"\n').replace('filter_width = "cube-root"\n', ""))
        step("refuses rk3-imex with a RANS model", [FOEHN, "flow", str(rans), "--check"], refused)
        startup_explicit()
        startup_study()
        wave_order()
        tgv_short()
        if "--full" in sys.argv:
            tgv_full()
        else:
            print("SKIP  Taylor-Green to t = 12 (three runs, about 2 min): give --full")
    if "--figure" in sys.argv and startup:
        figure(sys.argv[sys.argv.index("--figure") + 1])
    ran = [(n, ok) for n, ok in results if ok is not None]
    failed = [n for n, ok in ran if not ok]
    if failed:
        print(f"{len(failed)} OF {len(ran)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(ran)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
