"""One command that checks the explicit Runge–Kutta step (step 37, LES7,
D483) on this machine.

    python3 tools/check/les_time.py [--full] [--figure PATH]

It builds foehn, runs the unit test of the Butcher table (the four order
conditions of a third-order scheme), checks that `scheme = "rk3"` with a
RANS model is refused (LES003), measures the order of the step on a
periodic shear wave u = sin(y − t) e^(−νt), v = 1 (convection and
diffusion, no pressure: the Rhie–Chow smoothing does not enter, so the
time error alone is measured) at Δt = 0.2 to 0.025 against Δt = 0.00625,
for rk3 and Crank–Nicolson, and runs the Taylor–Green vortex at Re 1600
for t = 0 to 2 with rk3 (Δt 0.05) and Crank–Nicolson (Δt 0.05). It prints
one line per step: PASS or FAIL and the numbers that matter. The output
of each step is kept in target/les-time-check/. The last line says
whether every step passed; the exit status is 0 only then.

`--full` runs the Taylor–Green vortex to t = 12 with Crank–Nicolson at
Δt 0.05 and rk3 at Δt 0.05, 0.1 and 0.2 (four runs side by side, one
thread each, about 2.5 minutes) and compares the peak of the dissipation
rate with the DNS value 0.0127 (Brachet et al. 1983) and the wall times;
`--figure PATH` then draws the gallery chart.

The bands come from the order of the schemes and the DNS, not from stored
results: the observed order of rk3 within 0.3 of 3 and of Crank–Nicolson
within 0.3 of 2; on the Taylor–Green vortex the kinetic energy of rk3 at
t = 2 within 0.5 % of Crank–Nicolson at the same step; with --full the
peak of each rk3 run within 25 % of the DNS (the band of the subgrid
check) and rk3 at Δt 0.05 faster than Crank–Nicolson at Δt 0.05.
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
WORK = TARGET / "les-time-check"
FOEHN = str(TARGET / "ci" / "foehn")
TGV = REPO / "examples" / "cases" / "flow" / "les_taylor_green_re1600.toml"
VOLUME = (2 * math.pi) ** 3
DNS_PEAK = 0.0127
STEPS = ["0.2", "0.1", "0.05", "0.025"]
REFERENCE = "0.00625"

results = []
order = {}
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
outer_iterations = 20
outer_tolerance = 1e-11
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
    print(f"{'PASS' if passed else 'FAIL'}  {name:<36} {note}  [{seconds:.0f} s]", flush=True)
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
    return [{k: float(v) for k, v in r.items() if v not in (None, "")} for r in rows]


def flow(path, threads=None):
    command = [FOEHN, "flow", str(path), "--quiet"]
    if threads:
        command += ["--threads", str(threads)]
    start = time.time()
    done = subprocess.run(command, cwd=WORK, capture_output=True, text=True, check=False)
    return done.returncode, time.time() - start, done.stdout + done.stderr


def order_study(scheme):
    """The kinetic energy of the shear wave at t = 2 for each step; the
    observed order between the two smallest steps."""
    paths = []
    for dt in STEPS + [REFERENCE]:
        path = WORK / f"wave_{scheme}_{dt}.toml"
        path.write_text(WAVE.replace("SCHEME", scheme).replace("DT", dt))
        paths.append(path)

    def judge(status, out, err):
        with ThreadPoolExecutor(max_workers=4) as pool:
            done = list(pool.map(lambda p: flow(p, 1), paths))
        bad = [str(p.name) for p, d in zip(paths, done) if d[0] != 0]
        if bad:
            return False, "runs failed: " + ", ".join(bad)
        k = {dt: ledger(f"wave_{scheme}_{dt}")[-1]["kinetic_energy"] for dt in STEPS + [REFERENCE]}
        errors = [abs(k[dt] - k[REFERENCE]) for dt in STEPS]
        rates = [math.log2(a / b) for a, b in zip(errors, errors[1:])]
        order[scheme] = (STEPS, errors, rates)
        expect = 3.0 if scheme == "rk3" else 2.0
        return abs(rates[-1] - expect) <= 0.3, (
            f"errors {', '.join(f'{e:.1e}' for e in errors)}; order {', '.join(f'{r:.2f}' for r in rates)} (expected {expect:.0f})"
        )

    label = "rk3" if scheme == "rk3" else "Crank-Nicolson"
    return step(f"order on the shear wave, {label}", [sys.executable, "-c", "pass"], judge)


def tgv(scheme, dt, end, name):
    text = TGV.read_text().replace('scheme = "crank-nicolson"', f'scheme = "{scheme}"')
    text = text.replace("time_step = 0.05", f"time_step = {dt}").replace("end_time = 12.0", f"end_time = {end}")
    text = text.replace("vtkhdf = true", "vtkhdf = false")
    path = WORK / f"{name}.toml"
    path.write_text(text)
    return path


def tgv_short():
    paths = {"rk3": tgv("rk3", 0.05, 2.0, "tgv_rk3_short"), "cn": tgv("crank-nicolson", 0.05, 2.0, "tgv_cn_short")}

    def judge(status, out, err):
        with ThreadPoolExecutor(max_workers=2) as pool:
            done = dict(zip(paths, pool.map(lambda p: flow(p, 2), paths.values())))
        if any(d[0] != 0 for d in done.values()):
            return False, "a run failed"
        k = {s: ledger(f"tgv_{s}_short")[-1]["kinetic_energy"] / VOLUME for s in paths}
        dev = k["rk3"] / k["cn"] - 1
        return abs(dev) <= 0.005, f"K(t=2) rk3 {k['rk3']:.5f}, Crank-Nicolson {k['cn']:.5f} ({dev:+.2%}); wall {done['rk3'][1]:.0f} s against {done['cn'][1]:.0f} s"

    return step("Taylor-Green t 0..2, rk3 vs CN", [sys.executable, "-c", "pass"], judge)


def tgv_full():
    runs = {"cn05": ("crank-nicolson", 0.05), "rk05": ("rk3", 0.05), "rk10": ("rk3", 0.1), "rk20": ("rk3", 0.2)}
    paths = {n: tgv(s, dt, 12.0, f"tgv_{n}") for n, (s, dt) in runs.items()}

    def judge(status, out, err):
        with ThreadPoolExecutor(max_workers=4) as pool:
            done = dict(zip(paths, pool.map(lambda p: flow(p, 1), paths.values())))
        if any(d[0] != 0 for d in done.values()):
            return False, "a run failed"
        notes, ok = [], True
        for n in runs:
            s = ledger(f"tgv_{n}")
            series = [{"t": r["time"], "eps": -r["storage"] / VOLUME, "num": r["numerical_dissipation"] / VOLUME} for r in s]
            peak = max(series, key=lambda x: x["eps"])
            full[n] = {"series": series, "peak": peak, "wall": done[n][1], "dt": runs[n][1]}
            dev = peak["eps"] / DNS_PEAK - 1
            notes.append(f"{n} peak {peak['eps']:.4f} ({dev:+.0%}) {done[n][1]:.0f} s")
            ok = ok and abs(dev) <= 0.25
        ok = ok and full["rk05"]["wall"] < full["cn05"]["wall"]
        return ok, "; ".join(notes)

    return step("Taylor-Green t 0..12, four runs", [sys.executable, "-c", "pass"], judge)


def figure(path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), dpi=160, constrained_layout=True)
    style = {
        "cn05": ("Crank–Nicolson, Δt 0.05", "#7f7f7f", "-"),
        "rk05": ("rk3, Δt 0.05", "#1f77b4", "-"),
        "rk10": ("rk3, Δt 0.1", "#2ca02c", "--"),
        "rk20": ("rk3, Δt 0.2", "#d62728", ":"),
    }
    for n, v in full.items():
        label, color, ls = style[n]
        s = v["series"]
        ax[0].plot([x["t"] for x in s], [x["eps"] for x in s], color=color, ls=ls, lw=1.9, label=f"{label} ({v['wall']:.0f} s)")
    ax[0].plot([9.0], [DNS_PEAK], "k*", ms=12, label="DNS peak (Brachet et al. 1983)")
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("dissipation rate −dK/dt per unit volume")
    ax[0].set_title("Taylor–Green vortex, Re 1600, 32³ (wall time, one core)")
    ax[0].set_ylim(bottom=0)
    ax[0].legend(frameon=False, fontsize=8)
    for scheme, color, label in (("rk3", "#1f77b4", "rk3"), ("crank-nicolson", "#7f7f7f", "Crank–Nicolson")):
        if scheme not in order:
            continue
        steps, errors, rates = order[scheme]
        dts = [float(d) for d in steps]
        ax[1].loglog(dts, errors, "o-", color=color, lw=1.9, label=f"{label}: order {rates[-1]:.2f} (dotted: slope {3 if scheme == 'rk3' else 2})")
        p = 3 if scheme == "rk3" else 2
        ax[1].loglog(dts, [errors[-1] * (d / dts[-1]) ** p for d in dts], color=color, ls=":", lw=1)
    ax[1].set_xlabel("time step Δt")
    ax[1].set_ylabel("error of the kinetic energy at t = 2")
    ax[1].set_title("Advected shear wave: order of the step")
    ax[1].legend(frameon=False, fontsize=8)
    fig.suptitle("The explicit Runge–Kutta step (rk3, three projected stages) against Crank–Nicolson")
    fig.savefig(path)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("LES7 explicit Runge-Kutta step: order, Taylor-Green against Crank-Nicolson (D483)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("Butcher table test", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "rk::"], tests)
    if ok:
        rans = WORK / "rk3_with_sst.toml"
        text = tgv("rk3", 0.05, 1.0, "rk3_base").read_text()
        rans.write_text(text.replace("\n[les]\nmodel = \"sigma\"\n", '\n[turbulence]\nmodel = "k-omega-sst"\n').replace('filter_width = "cube-root"\n', ""))
        step("refuses rk3 with a RANS model", [FOEHN, "flow", str(rans), "--check"], refused)
        order_study("rk3")
        order_study("crank-nicolson")
        tgv_short()
        if "--full" in sys.argv:
            tgv_full()
        else:
            print("SKIP  Taylor-Green to t = 12 (four runs, about 2.5 min): give --full")
    if "--figure" in sys.argv and full:
        figure(sys.argv[sys.argv.index("--figure") + 1])
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
