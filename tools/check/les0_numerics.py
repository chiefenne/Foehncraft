"""One command that checks the numerics foundation of LES (step 37, LES0,
D487) on this machine.

    python3 tools/check/les0_numerics.py [--figure PATH]

It builds foehn, runs the inviscid 3D Taylor–Green vortex of
examples/cases/flow/les_taylor_green_3d_kep.toml (24³ cells, Crank–Nicolson)
with the three convection schemes and with the two forms of the Rhie–Chow
flux, reads the numerical dissipation of the kinetic-energy ledger
(`balance.csv`: the scheme part and the pressure part), refuses a case file
that asks for the kinetic-energy-preserving form with another scheme, and
prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/les0-numerics-check/. The last
line says whether every step passed; the exit status is 0 only then.
`--figure PATH` also writes the chart of the gallery entry (matplotlib).

The bands follow from the definitions, not from stored results: the energy
of the inviscid vortex is constant, so the loss is numerical; the
kinetic-energy-preserving scheme part is at least 10 times smaller than the
bounded central one; the transient Rhie–Chow pressure part is at least 5
times smaller than the step-independent form and falls by at least 1.5 when
the step is halved.
"""

import csv
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les0-numerics-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_taylor_green_3d_kep.toml"

results = []
ledger = {}


def run(command):
    start = time.time()
    # the output directory of a case is output/<name> below the working directory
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


def variant(name, scheme, dt, transient):
    text = CASE.read_text()
    text = text.replace("kinetic_energy_preserving = true\n", "kinetic_energy_preserving = true\n" if scheme == "kep" else "")
    if scheme == "linear-upwind":
        text = text.replace('scheme = "central"\n', 'scheme = "linear-upwind"\n', 1)
    if not transient:
        text = text.replace('rhie_chow = "transient"\n', "")
    text = text.replace("time_step = 0.05", f"time_step = {dt}")
    path = WORK / f"{name}.toml"
    path.write_text(text)
    return path


def read_ledger(name):
    with open(WORK / "output" / name / "balance.csv") as handle:
        rows = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    first, last = rows[0], rows[-1]
    k0 = float(rows[0]["kinetic_energy"]) if float(first["step"]) > 0 else float(first["kinetic_energy"])
    return {
        "loss": 100 * (k0 - float(last["kinetic_energy"])) / k0,
        "pressure": float(last["pressure_dissipation"]),
        "scheme": float(last["scheme_dissipation"]),
        "t": float(last["time"]),
    }


def flow_run(label, scheme, dt, transient):
    path = variant(label, scheme, dt, transient)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        ledger[label] = read_ledger(label)
        v = ledger[label]
        return v["t"] > 1.99, f"K loss {v['loss']:.2f} %, scheme {v['scheme']:.2e} W, pressure {v['pressure']:.2e} W"

    return step(label.replace("_", " "), [FOEHN, "flow", str(path), "--quiet"], judge)


def refusal(status, out, err):
    text = out + err
    reason = next((l.strip() for l in text.splitlines() if "kinetic_energy_preserving" in l), last_line(text))
    return status != 0 and "kinetic_energy_preserving" in text, "refused: " + reason[:80]


def bands():
    kep, cen, lud = ledger["kep_dt0.05"], ledger["central_dt0.05"], ledger["upwind_dt0.05"]
    rc, rc2 = ledger["kep_transient_dt0.05"], ledger["kep_transient_dt0.025"]
    checks = [
        (f"scheme part KEP {kep['scheme']:.1e} < central {cen['scheme']:.1e} / 10", kep["scheme"] < cen["scheme"] / 10),
        (f"central {cen['scheme']:.1e} < upwind {lud['scheme']:.1e}", cen["scheme"] < lud["scheme"]),
        (f"transient pressure part {rc['pressure']:.1e} < step-independent {kep['pressure']:.1e} / 5", rc["pressure"] < kep["pressure"] / 5),
        (f"pressure part falls with the step {rc['pressure'] / rc2['pressure']:.2f}", rc["pressure"] / rc2["pressure"] > 1.5),
    ]
    return all(ok for _, ok in checks), "; ".join(text for text, ok in checks if not ok) or "; ".join(f"{t}" for t, _ in checks[:1])


def figure(path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = [
        ("upwind_dt0.05", "linear upwind"),
        ("central_dt0.05", "bounded central"),
        ("kep_dt0.05", "KEP"),
        ("kep_transient_dt0.05", "KEP + transient RC"),
        ("kep_transient_dt0.025", "KEP + transient RC, half step"),
    ]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), dpi=160)
    labels = [n for _, n in names]
    colors = ["#c0504d", "#e0a030", "#4f81bd", "#2e8b57", "#1b5e3b"]
    ax[0].barh(labels, [ledger[k]["scheme"] for k, _ in names], color=colors)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("numerical dissipation of the convective scheme (W)")
    ax[0].invert_yaxis()
    ax[1].barh(labels, [ledger[k]["pressure"] for k, _ in names], color=colors)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("numerical dissipation of the pressure coupling (W)")
    ax[1].set_yticklabels([])
    ax[1].invert_yaxis()
    fig.suptitle("Inviscid 3D Taylor–Green vortex, 24³ cells, t = 0 … 2 s: where the kinetic energy goes")
    fig.tight_layout()
    fig.savefig(path)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("LES0 numerics: kinetic-energy-preserving convection and the Rhie–Chow form (D487)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    if ok:
        flow_run("upwind_dt0.05", "linear-upwind", 0.05, False)
        flow_run("central_dt0.05", "central", 0.05, False)
        flow_run("kep_dt0.05", "kep", 0.05, False)
        flow_run("kep_transient_dt0.05", "kep", 0.05, True)
        flow_run("kep_transient_dt0.025", "kep", 0.025, True)
        bad = WORK / "kep_with_upwind.toml"
        bad.write_text(CASE.read_text().replace('scheme = "central"', 'scheme = "linear-upwind"'))
        step("refuses KEP with another scheme", [FOEHN, "flow", str(bad), "--check"], refusal)
        if len(ledger) == 5:
            step("bands of the ledger", [sys.executable, "-c", "pass"], lambda s, o, e: bands())
    if "--figure" in sys.argv and len(ledger) == 5:
        figure(sys.argv[sys.argv.index("--figure") + 1])
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
