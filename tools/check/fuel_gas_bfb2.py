"""One command that checks the gas side of a solid fuel of step 35 (BFB-2) on
this machine: the fuel surrogate tool (BFB-2a), the global mechanisms
against GRI-Mech 3.0 (BFB-2b), the mass-flow inlet with the variable density
and the reacting staged furnace with the eddy dissipation model (BFB-2c).

    python3 tools/check/fuel_gas_bfb2.py

It builds foehn, runs the tests of the feature, the surrogate example, the
0D surrogate reactor, the mechanism matrix (216 reactors, under a minute)
and the furnace (about four minutes on 4 cores), judges each against exact
balances or the bands of the step 35 page, draws the three gallery pictures
and prints one line per step: PASS or FAIL and the numbers. Logs and results
go to target/fuel-gas-check/. The last line says whether every step passed;
the exit status is 0 only then.

The CO burnout band of the mechanism matrix (a factor 1.5 of GRI-Mech 3.0)
is an open gap: the step reports how many states hold it and does not fail
on it. The EDC and PaSR reference runs of the furnace (each about 15 min)
are not part of the check; gallery 406g gives their commands.

Needs Python 3 and cargo; the picture steps also need
`pip install matplotlib h5py numpy`. `--only WORDS` runs the build and then
only the steps whose name contains one of the words; `--profile ci` builds
with the `ci` profile instead of `release`.
"""

import csv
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
WORK = TARGET / "fuel-gas-check"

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
        print(f"FAIL  {name:<38} {note}  [0 s]   -> {shown(log)}", flush=True)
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
    print(f"{mark}  {name:<38} {note}  [{seconds:.0f} s]{tail}", flush=True)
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


def surrogate(path):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        r = json.loads(Path(path).read_text())
        r = r.get("result", r)
        hv = r["heating_value"]
        bed = r["bed"]
        closure = max(abs(c["relative"]) for c in bed["closure"])
        passed, missed = all_of(
            [
                ("elements 1e-12", r["largest_element_difference"] < 1e-12),
                ("heating value 0.01 %", abs(hv["relative_difference"]) < 1e-4),
                ("bed stream elements 1e-12", closure < 1e-12),
                ("bed stream sums to 1", abs(sum(bed["mass_fractions"].values()) - 1.0) < 1e-12),
            ]
        )
        return passed, (
            f"elements {r['largest_element_difference']:.0e}, LHV {hv['measured_lower'] / 1e6:.4f} MJ/kg "
            f"recovered to {abs(hv['relative_difference']):.0e}, bed stream {bed['mass_flow']:.4f} kg/s "
            f"closed to {closure:.0e}" + missed
        )

    return judge


def reactor(status, out, err):
    text = out + err
    if status != 0:
        return False, last_line(text)
    d = float(re.search(r"difference ([-+0-9.e]+) K", text).group(1))
    drift = float(re.search(r"element drift ([-+0-9.e]+)", text).group(1))
    passed, missed = all_of([("T_ad 1 K", abs(d) < 1.0), ("elements 1e-10", drift < 1e-10)])
    return passed and "checks passed" in text, f"end state - equilibrium {d:.1e} K, element drift {drift:.0e}" + missed


def compare(path):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rows = list(csv.DictReader(Path(path).read_text().splitlines()))
        mechs = sorted({r["mechanism"] for r in rows} - {"gri30"})
        states = len(rows) // (len(mechs) + 1)
        dilute = [
            abs(float(r["equilibrium_difference"]))
            for r in rows
            if r["mechanism"] != "gri30" and float(r["oxygen"]) <= 0.05 and r["equilibrium_difference"] not in ("", "NaN")
        ]
        judged = [r for r in rows if r["mechanism"] != "gri30" and float(r["temperature"]) >= 1100.0 and r["burnout_ratio"]]
        within = sum(1 for r in judged if 1 / 1.5 <= float(r["burnout_ratio"]) <= 1.5)
        passed, missed = all_of(
            [
                ("216 states", states == 216),
                ("equilibrium T within 20 K up to 5 % O2", max(dilute) <= 20.0),
            ]
        )
        return passed, (
            f"{states} states x {len(mechs)} mechanisms; |dT_eq| <= {max(dilute):.1f} K up to 5 % O2; "
            f"CO burnout within 1.5x in {within} of {len(judged)} (open gap, reported)" + missed
        )

    return judge


def furnace(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        r = json.loads((Path(out_dir) / "result.json").read_text())
        s = r["solves"][-1]
        flows = {b["name"]: b["mass_flow"] for b in s["boundaries"]}
        given = {"ymin": 2.737998114, "secondary_left": 0.8, "secondary_right": 0.8, "tertiary_left": 0.5, "tertiary_right": 0.5}
        inlet = max(abs(-flows[n] - m) / m for n, m in given.items())
        outlet = flows["ymax"] / sum(given.values()) - 1.0
        energy = abs(s["balance"]["first_law"][0]["relative"])
        q = s["chemistry"]["heat_release"]
        exit_value = {
            x["name"]: next(b for b in x["boundaries"] if b["boundary"] == "ymax")["mixed_mean"] for x in s["scalars"]
        }
        # the heating value the bed stream carries (fuel.surrogate): 6.875 MW
        passed, missed = all_of(
            [
                ("inlet mass flows 1e-9", inlet < 1e-9),
                ("outlet mass flow 1e-3", abs(outlet) < 1e-3),
                ("first law 1 %", energy < 1e-2),
                ("heat release 0.95-1.05 of the bed gas LHV", 0.95 < q / 6.8746e6 < 1.05),
                ("exit CO below 1e-3", exit_value["Y_CO"] < 1e-3),
            ]
        )
        return passed, (
            f"inlets to {inlet:.0e}, outlet {outlet:+.0e}, heat release {q / 1e6:.3f} MW "
            f"({q / 6.8746e6:.3f} of the bed gas), first law {energy:.1e}, exit "
            f"{exit_value['temperature'] - 273.15:.0f} C, CO {exit_value['Y_CO']:.1e}, O2 {exit_value['Y_O2']:.4f}, "
            f"above 850 C {exit_value['exposure']:.2f} s of {exit_value['age']:.2f} s" + missed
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
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Fuel gas check (step 35, BFB-2). Logs and results: {shown(WORK)}/.\n")
    lib = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test"]
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "surrogate and mechanism tests",
            lib + ["fuel::", "chemistry::mechanism", "chemistry::compare", "chemistry::tests::the_analytic"],
            tests(12),
        )
        step(
            "mass-flow inlet tests",
            [
                flow + ["flow2", "--", "mass_flow_inlet"],
                flow + ["flow", "--", "variable_density::heated_duct_with_a_mass_flow_inlet", "--include-ignored"],
            ],
            tests(2),
        )
        step(
            "fuel surrogate of a generic RDF",
            [
                [FOEHN, "fuel", "surrogate", "examples/cases/fuel/surrogate_generic_rdf.toml", "--json",
                 "--toml", str(WORK / "bed.toml")],
            ],
            lambda status, out, err: (
                Path(WORK / "surrogate.json").write_text(out),
                surrogate(WORK / "surrogate.json")(status, out, err),
            )[1],
        )
        step(
            "0D surrogate reactor, GRI-Mech 3.0",
            [FOEHN, "chemistry", "reactor", "examples/cases/chemistry/reactor_fuel_surrogate_gri30.toml",
             "--csv", str(WORK / "reactor.csv")],
            reactor,
        )
        step(
            "global mechanisms against GRI 3.0",
            [FOEHN, "chemistry", "compare", "examples/cases/chemistry/compare_fuel_gas_mechanisms.toml",
             "--csv", str(WORK / "compare" / "compare.csv")],
            compare(WORK / "compare" / "compare.csv"),
            fresh=["compare"],
        )
        step(
            "reacting staged furnace, EDM",
            [FOEHN, "flow", "examples/cases/flow/furnace_staged_reacting.toml", "--out", str(WORK / "furnace")],
            furnace(str(WORK / "furnace")),
            fresh=["furnace"],
        )
        step(
            "pictures",
            [
                [sys.executable, "-m", "tools.plot.fuel_gas", "surrogate", str(WORK / "pictures"), str(WORK / "surrogate.json")],
                [sys.executable, "-m", "tools.plot.fuel_gas", "mechanisms", str(WORK / "pictures"),
                 str(WORK / "compare" / "compare.csv")],
                [sys.executable, "-m", "tools.plot.fuel_gas", "furnace", str(WORK / "pictures"),
                 "EDM=" + str(WORK / "furnace")],
            ],
            pictures(["fuel_surrogate_generic_rdf.png", "fuel_gas_mechanisms.png", "furnace_staged_reacting.png"]),
            fresh=["pictures"],
            needs=["surrogate.json", "compare", "furnace"],
        )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
