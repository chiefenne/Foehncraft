"""One command that checks the subgrid models of large-eddy simulation
(step 37, LES0b and LES1, D481) on this machine.

    python3 tools/check/les_subgrid.py [--models sigma,wale,...] [--figure PATH]

It builds foehn, runs the kernel tests of the models, checks that `[les]`
is refused where it does not work yet (LES001), runs the viscous
Taylor–Green vortex at Re = 1600 of
examples/cases/flow/les_taylor_green_re1600.toml (32³ cells,
Crank–Nicolson, t = 0 to 10) with each model and without one, reads the
kinetic-energy ledger (`balance.csv`: viscous, subgrid and numerical
dissipation) and prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in target/les-subgrid-check/.
The last line says whether every step passed; the exit status is 0 only
then. `--figure PATH` also writes the chart of the gallery entry.

The bands come from the DNS of the vortex and from the definitions, not
from stored results: the peak of the dissipation rate −dK/dt per unit
volume is 0.0127 near t = 9 (Brachet, Meiron, Orszag, Nickel, Morf & Frisch,
J. Fluid Mech. 130, 411–452 (1983); the reference of DeBonis, AIAA
2013-0382). Each model must put the peak within 25 % of it; a model must
dissipate more through its subgrid viscosity than the numerics do at the
peak (the condition of an LES whose model, not its scheme, carries the
energy cascade); without a model the subgrid row must be zero.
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
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-subgrid-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_taylor_green_re1600.toml"
VOLUME = (2 * math.pi) ** 3
DNS_PEAK = 0.0127
MODELS = ["sigma", "wale", "vreman", "amd", "none"]

results = []
ledger = {}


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


def read_ledger(name):
    with open(WORK / "output" / name / "balance.csv") as handle:
        rows = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    series = []
    for r in rows:
        f = {k: float(v) for k, v in r.items() if v not in (None, "")}
        series.append(
            {
                "t": f["time"],
                "eps": -f["storage"] / VOLUME,
                "resolved": (f["viscous_dissipation"] - f.get("subgrid_dissipation", 0.0)) / VOLUME,
                "subgrid": f.get("subgrid_dissipation", 0.0) / VOLUME,
                "numerical": f["numerical_dissipation"] / VOLUME,
                "k": f["kinetic_energy"] / VOLUME,
            }
        )
    peak = max(series, key=lambda s: s["eps"])
    return {"series": series, "peak": peak, "t_end": series[-1]["t"]}


def variant(model):
    text = CASE.read_text().replace('model = "sigma"', f'model = "{model}"')
    text = text.replace("end_time = 12.0", "end_time = 10.0").replace("vtkhdf = true", "vtkhdf = false")
    path = WORK / f"tgv_{model}.toml"
    path.write_text(text)
    return path


def flow_run(model):
    path = variant(model)
    label = f"tgv_{model}"

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        ledger[model] = read_ledger(label)
        p = ledger[model]["peak"]
        return ledger[model]["t_end"] > 9.99, (
            f"peak {p['eps']:.5f} at t {p['t']:.2f}: subgrid {p['subgrid']:.5f}, "
            f"resolved {p['resolved']:.5f}, numerical {p['numerical']:.5f}"
        )

    return step(f"Taylor-Green Re 1600, {model}", [FOEHN, "flow", str(path), "--quiet"], judge)


def refusal(key):
    def judge(status, out, err):
        text = out + err
        reason = next((l.strip() for l in text.splitlines() if "LES001" in l), last_line(text))
        return status != 0 and "LES001" in text, "refused: " + reason[-80:]

    return judge


def bands():
    checks = []
    for m, v in ledger.items():
        p = v["peak"]
        if m == "none":
            checks.append((f"none: subgrid row {max(abs(s['subgrid']) for s in v['series']):.1e} = 0", all(s["subgrid"] == 0.0 for s in v["series"])))
            continue
        dev = p["eps"] / DNS_PEAK - 1
        checks.append((f"{m}: peak {p['eps']:.4f} within 25 % of {DNS_PEAK} ({dev:+.0%})", abs(dev) <= 0.25))
        checks.append((f"{m}: subgrid {p['subgrid']:.4f} > numerical {p['numerical']:.4f} at the peak", p["subgrid"] > p["numerical"]))
    failed = [t for t, ok in checks if not ok]
    return not failed, "; ".join(failed) or f"{len(checks)} bands met"


def figure(path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"sigma": "#1f77b4", "wale": "#2ca02c", "vreman": "#ff7f0e", "amd": "#9467bd", "none": "#7f7f7f"}
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=160)
    for m, v in ledger.items():
        s = v["series"]
        ax[0].plot([x["t"] for x in s], [x["eps"] for x in s], color=colors.get(m), lw=1.8, label=m if m != "none" else "no model")
    ax[0].plot([9.0], [DNS_PEAK], "k*", ms=12, label="DNS peak (Brachet et al. 1983)")
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("dissipation rate −dK/dt per unit volume")
    ax[0].set_title("Total dissipation, 32³ cells")
    ax[0].legend(frameon=False, fontsize=8)
    ax[0].set_ylim(bottom=0)
    if "sigma" in ledger:
        s = ledger["sigma"]["series"]
        t = [x["t"] for x in s]
        ax[1].stackplot(
            t,
            [x["subgrid"] for x in s],
            [x["resolved"] for x in s],
            [x["numerical"] for x in s],
            colors=["#1f77b4", "#aec7e8", "#d62728"],
            labels=["subgrid (σ model)", "resolved viscous", "numerical"],
        )
        ax[1].set_xlabel("t")
        ax[1].set_title("Where the energy goes, σ model (ledger)")
        ax[1].legend(frameon=False, fontsize=8, loc="upper left")
        ax[1].set_ylim(bottom=0)
    fig.suptitle("Taylor–Green vortex at Re = 1600: the subgrid models and the kinetic-energy ledger")
    fig.tight_layout()
    fig.savefig(path)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    models = MODELS
    if "--models" in sys.argv:
        models = sys.argv[sys.argv.index("--models") + 1].split(",")
    print("LES1 subgrid models: σ, WALE, Vreman, AMD on the Taylor–Green vortex (D481)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("kernel tests of the models", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "turb::sgs"], tests)
    if ok:
        steady = WORK / "les_steady.toml"
        text = CASE.read_text()
        steady.write_text(text[: text.index("\n[time]\n")] + text[text.index("\n[les]\n") :])
        step("refuses LES in a steady case", [FOEHN, "flow", str(steady), "--check"], refusal("steady"))
        rans = WORK / "les_with_sst.toml"
        rans.write_text(CASE.read_text().replace("\n[les]\n", '\n[turbulence]\nmodel = "k-omega-sst"\n\n[les]\n'))
        step("refuses LES with a RANS model", [FOEHN, "flow", str(rans), "--check"], refusal("turbulence"))
        for m in models:
            flow_run(m)
        if ledger:
            step("bands against the DNS peak", [sys.executable, "-c", "pass"], lambda s, o, e: bands())
    if "--figure" in sys.argv and ledger:
        figure(sys.argv[sys.argv.index("--figure") + 1])
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
