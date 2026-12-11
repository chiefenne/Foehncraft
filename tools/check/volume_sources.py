"""One command that checks the generic conservative volume sources
`[[sources]]` of step 35 (BFB-4a) on this machine.

    python3 tools/check/volume_sources.py

It builds foehn, runs the tests of the feature (a hot gas and a heater set
the outlet temperature of the heat balance, a mixture keeps its species,
elements and scalars, a plug flow takes the momentum of its sources, a
source at a turbulent inlet books or stops its back-diffusion, a ramped
transient source closes its mass in every step, the refusals SRC001 to
SRC004), the two duct examples and the generic staged furnace with its bed
volatiles as a volume source (3000 iterations, about five minutes on 3
cores), judges each against exact balances or the bands of the step 35
page, draws the two gallery pictures and prints one line per step: PASS or
FAIL and the numbers. Logs and results go to target/volume-sources-check/.
The last line says whether every step passed; the exit status is 0 only
then.

The furnace runs the eddy dissipation model, whose heat release swings by
about ±2 % between iterations and never converges to 1e-6 (as BFB-2c): it
is judged by its balances and bands, not by its residuals. The picture of
the furnace needs the BFB-2c furnace (`furnace_staged_reacting.toml`, about
four minutes) beside it; `--with-reference` runs it, otherwise the picture
step draws the duct alone.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--only WORDS` runs the build and then
only the steps whose name contains one of the words; `--profile ci` builds
with the `ci` profile instead of `release`; `--threads N` sets the threads
of the runs (default 3).
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "volume-sources-check"

# the heating value the bed stream of BFB-2c carries (fuel.surrogate), W
BED_GAS_LHV = 6.8746e6

results = []
only = []
FOEHN = ""


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(commands):
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    return status, out, err, time.time() - start


def step(name, commands, judge, fresh=(), needs=()):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    missing = [n for n in needs if not (WORK / n).exists()]
    if missing:
        note = "needs " + ", ".join(missing) + " of an earlier step: run the whole check once, without --only"
        log.write_text(f"{lines}\n[not run]\n{note}\n")
        results.append((name, False, log))
        print(f"FAIL  {name:<34} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    for folder in fresh:
        shutil.rmtree(WORK / folder, ignore_errors=True)
    if sys.stdout.isatty():
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def counts(out):
    passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
    return passed, failed


def tests(least):
    def judge(status, out, err):
        passed, failed = counts(out)
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def solve_of(out_dir):
    return json.loads((Path(out_dir) / "result.json").read_text())["solves"][-1]


def outlet_mean(s, boundary):
    return {x["name"]: next(b for b in x["boundaries"] if b["boundary"] == boundary)["mixed_mean"] for x in s["scalars"]}


def ledger(s):
    return {a["quantity"]: a for a in s["balance"]["last"]["ledger"]}


def mixture_duct(out_dir):
    """The mixture duct: mass, species, elements, scalar and the first law."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        s = solve_of(out_dir)
        flows = {b["name"]: b["mass_flow"] for b in s["boundaries"]}
        m_out = flows["xmax"] / 0.006 - 1.0
        mean = outlet_mean(s, "xmax")
        mixing = max(
            abs(mean["Y_CO2"] / (0.2 * 2.0 / 6.0) - 1.0),
            abs(mean["Y_H2O"] / (0.1 * 2.0 / 6.0) - 1.0),
            abs(mean["tracer"] / (2.0 / 6.0) - 1.0),
        )
        accounts = ledger(s)
        closure = max(abs(a["relative"]) for q, a in accounts.items() if q.startswith(("mass", "species", "element")))
        law = abs(s["balance"]["first_law"][0]["relative"])
        lows = min(x["min"] for x in s["scalars"] if x["name"] != "temperature")
        passed, missed = all_of(
            [
                ("outlet mass flow 1e-10", abs(m_out) < 1e-10),
                ("outlet mixing 1e-8", mixing < 1e-8),
                ("mass, species and element ledgers 1e-10", closure < 1e-10),
                ("first law 1e-6", law < 1e-6),
                ("fractions bounded", lows >= 0.0),
            ]
        )
        return passed, (
            f"outlet mass {m_out:+.0e}, mixing to {mixing:.0e}, ledgers to {closure:.0e}, first law {law:.0e}, "
            f"outlet {mean['temperature']:.2f} K" + missed
        )

    return judge


def momentum_duct(out_dir):
    """The plug flow: the momentum of the boundaries against that of the sources."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        s = solve_of(out_dir)
        rho, area, u_in = 1.1766, 0.02, 0.2
        flows = {b["name"]: b["mass_flow"] for b in s["boundaries"]}
        m_in, m_out = -flows["xmin"], flows["xmax"]
        u_out = m_out / (rho * area)
        walls = sum(b["force"][0] for b in s["boundaries"])
        seen = m_out * u_out - m_in * u_in + walls
        given = 0.002 * 2.0 + 0.003 - 0.001 * u_out
        mass = ledger(s)["mass"]["relative"]
        passed, missed = all_of(
            [
                ("mass ledger 1e-10", abs(mass) < 1e-10),
                ("momentum within 0.5 %", abs(seen / given - 1.0) < 5e-3),
            ]
        )
        return passed, f"momentum {seen * 1e3:.5f} mN against {given * 1e3:.5f} mN ({seen / given - 1.0:+.1e}), mass {mass:+.0e}" + missed

    return judge


def furnace(out_dir):
    """The furnace with the bed volatiles as a volume source."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        s = solve_of(out_dir)
        flows = {b["name"]: b["mass_flow"] for b in s["boundaries"]}
        given = {"ymin": 1.944813035, "secondary_left": 0.8, "secondary_right": 0.8, "tertiary_left": 0.5, "tertiary_right": 0.5}
        source = 0.793185079
        inlet = max(abs(-flows[n] - m) / m for n, m in given.items())
        reported = next(x for x in s["sources"] if x["name"] == "bed volatiles")["mass"]
        outlet = flows["ymax"] / (sum(given.values()) + source) - 1.0
        accounts = ledger(s)
        mass = abs(accounts["mass"]["relative"])
        carbon = abs(accounts["element C"]["imbalance"]) / 0.24
        law = abs(s["balance"]["first_law"][0]["relative"])
        q = s["chemistry"]["heat_release"]
        exit_value = outlet_mean(s, "ymax")
        passed, missed = all_of(
            [
                ("inlet mass flows 1e-9", inlet < 1e-9),
                ("source mass as given 1e-12", abs(reported / source - 1.0) < 1e-12),
                ("outlet mass flow 1e-6", abs(outlet) < 1e-6),
                ("mass ledger 1e-8", mass < 1e-8),
                ("carbon closure 1e-3 (EDM swings)", carbon < 1e-3),
                ("first law 1 %", law < 1e-2),
                ("heat release 0.95-1.05 of the bed gas LHV", 0.95 < q / BED_GAS_LHV < 1.05),
                ("exit CO below 1e-3", exit_value["Y_CO"] < 1e-3),
            ]
        )
        return passed, (
            f"inlets to {inlet:.0e}, outlet {outlet:+.0e}, mass {mass:.0e}, carbon {carbon:.0e}, "
            f"heat release {q / 1e6:.3f} MW ({q / BED_GAS_LHV:.3f} of the bed gas), first law {law:.1e}, exit "
            f"{exit_value['temperature'] - 273.15:.0f} C, CO {exit_value['Y_CO']:.1e}, O2 {exit_value['Y_O2']:.4f}" + missed
        )

    return judge


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        missing = [n for n in names if not (WORK / "pictures" / n).exists()]
        return not missing, "wrote " + ", ".join(names) if not missing else "missing " + ", ".join(missing)

    return judge


def main():
    global FOEHN
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    threads = sys.argv[sys.argv.index("--threads") + 1] if "--threads" in sys.argv else "3"
    reference = "--with-reference" in sys.argv
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Volume sources check (step 35, BFB-4a). Logs and results: {shown(WORK)}/.\n")
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow"]
    runs = ["--threads", threads]
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("volume source tests", flow + ["--test", "flow2", "--", "volume_sources"], tests(6))
        step("diagnostic codes listed", flow + ["--lib", "--", "diag::tests::interfaces_doc_lists_every_code"], tests(1))
        step(
            "mixture duct",
            [FOEHN, "flow", "examples/cases/flow/duct_volume_sources.toml", "--out", str(WORK / "duct")] + runs,
            mixture_duct(str(WORK / "duct")),
            fresh=["duct"],
        )
        step(
            "momentum of a plug flow",
            [FOEHN, "flow", "examples/cases/flow/duct_volume_sources_momentum.toml", "--out", str(WORK / "momentum")]
            + runs,
            momentum_duct(str(WORK / "momentum")),
            fresh=["momentum"],
        )
        step(
            "furnace, bed volatiles as a source",
            [FOEHN, "flow", "examples/cases/flow/furnace_staged_bed_sources.toml", "--out", str(WORK / "furnace")]
            + runs,
            furnace(str(WORK / "furnace")),
            fresh=["furnace"],
        )
        names = ["duct_volume_sources.png"]
        commands = [[sys.executable, "-m", "tools.plot.volume_sources", "duct", str(WORK / "pictures"), str(WORK / "duct")]]
        needs = ["duct"]
        if reference:
            step(
                "reference furnace, BFB-2c",
                [FOEHN, "flow", "examples/cases/flow/furnace_staged_reacting.toml", "--out", str(WORK / "reference")]
                + runs,
                lambda status, out, err: (status == 0, "ran" if status == 0 else last_line(err or out)),
                fresh=["reference"],
            )
            names.append("furnace_bed_sources.png")
            commands.append(
                [sys.executable, "-m", "tools.plot.volume_sources", "furnace", str(WORK / "pictures"),
                 str(WORK / "furnace"), str(WORK / "reference")]
            )
            needs += ["furnace", "reference"]
        step("pictures", commands, pictures(names), fresh=["pictures"], needs=needs)
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
