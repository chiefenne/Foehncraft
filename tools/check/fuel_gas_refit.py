"""One command that checks our own fit of the CO burnout to GRI-Mech 3.0
(step 35, BFB-2d, D461): the mechanism `fuel-gas-gri-refit`.

    python3 tools/check/fuel_gas_refit.py

It builds foehn, runs the tests of the mechanisms (the equilibrium of the
fitted pairs, the analytic Jacobian, the comparison), the comparison with
GRI-Mech 3.0 over the 216 start states of the fit and over 54 hold-out
states between them (each under a minute on 4 cores), the staged furnace of
BFB-2c with the eddy dissipation model over the new mechanism and chemistry
relaxation 0.05 (with the case's 0.1 the refit swings the heat release by
±4.6 % and the first law at the last iteration misses 1 %; about seven
minutes on 4 cores), and draws the gallery picture. One line per step: PASS
or FAIL, the numbers and the seconds. Logs and results go to
target/fuel-gas-refit-check/. The last line says whether every step passed;
the exit status is 0 only then.

Judged, on the lean and stoichiometric states from 1100 K where GRI-Mech 3.0
burns its CO out (the fit states):
- the CO burnout time from the CO peak to 95 % (`chemistry.compare`) within
  the factor 1.5 of the step 35 page in at least half of the states, and in
  at least twice as many as `westbrook-dryer-oxy-h2`, whose steps the fit
  starts from (the band is not met in every state: a global step cannot
  follow GRI-Mech 3.0 everywhere, and the check says how far it holds);
- the median ratio to GRI-Mech 3.0 within the factor 1.5;
and on the rich states from 1100 K (phi 1.4 and 2): the temperature at
5 s within 20 K of where GRI-Mech 3.0 stands against its own equilibrium
(without the shift and reforming steps the global gas ended up to 105 K
off); on all states up to 5 % O2 the equilibrium temperature within 20 K
of GRI-Mech 3.0. The furnace: the mass flows of the inlets to 1e-9, the
outlet to 1e-3, the first law within 1 %, the heat release within 5 % of
the heating value of the bed gas, CO at the exit below 1e-3.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--only WORDS` runs the build and then
only the steps whose name contains one of the words; `--profile ci` builds
with the `ci` profile instead of `release`.
"""

import csv
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "fuel-gas-refit-check"
BED_GAS_LHV = 6.8746e6
GIVEN = {"ymin": 2.737998114, "secondary_left": 0.8, "secondary_right": 0.8, "tertiary_left": 0.5,
         "tertiary_right": 0.5}
REFIT = "fuel-gas-gri-refit"
BASE = "westbrook-dryer-oxy-h2"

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



def num(s):
    return float(s) if s not in ("", "NaN", "nan") else None


def matrix(path, states):
    """The comparison of a matrix of start states."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rows = list(csv.DictReader(Path(path).read_text().splitlines()))
        by = {}
        for r in rows:
            k = (float(r["temperature"]), float(r["oxygen"]), float(r["equivalence_ratio"]), float(r["recirculation"]))
            by.setdefault(k, {})[r["mechanism"]] = r
        within, ratios, judged = {REFIT: 0, BASE: 0}, [], 0
        gaps, dilute = [], []
        for k, m in by.items():
            for name in (REFIT, BASE):
                d = num(m[name]["equilibrium_difference"])
                if k[1] <= 0.05 and d is not None:
                    dilute.append(abs(d))
            if k[0] < 1100.0:
                continue
            if k[2] > 1.0:
                gap = lambda r: float(r["end_temperature"]) - float(r["equilibrium_temperature"])
                gaps.append(gap(m[REFIT]) - gap(m["gri30"]))
                continue
            tr = num(m["gri30"]["burnout_time"])
            if tr is None:
                continue
            judged += 1
            for name in (REFIT, BASE):
                t = num(m[name]["burnout_time"])
                if t is not None and 1 / 1.5 <= t / tr <= 1.5:
                    within[name] += 1
            t = num(m[REFIT]["burnout_time"])
            ratios.append(t / tr if t is not None else float("inf"))
        median = statistics.median(ratios)
        worst_gap = max(abs(g) for g in gaps)
        passed, missed = all_of(
            [
                (f"{states} states", len(by) == states),
                ("half the states within 1.5x", 2 * within[REFIT] >= judged),
                (f"twice the states of {BASE}", within[REFIT] >= 2 * within[BASE]),
                ("median ratio within 1.5x", 1 / 1.5 <= median <= 1.5),
                ("rich end states within 20 K", worst_gap <= 20.0),
                ("equilibrium T within 20 K up to 5 % O2", max(dilute) <= 20.0),
            ]
        )
        return passed, (
            f"{len(by)} states; CO burnout within 1.5x in {within[REFIT]} of {judged} ({BASE}: {within[BASE]}), "
            f"median ratio {median:.2f}, range {min(ratios):.2f}-{max(ratios):.2f}; rich end states "
            f"within {worst_gap:.0f} K of GRI; |dT_eq| <= {max(dilute):.1f} K up to 5 % O2" + missed
        )

    return judge


def furnace(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        s = json.loads((Path(out_dir) / "result.json").read_text())["solves"][-1]
        flows = {b["name"]: b["mass_flow"] for b in s["boundaries"]}
        inlet = max(abs(-flows[n] - m) / m for n, m in GIVEN.items())
        outlet = flows["ymax"] / sum(GIVEN.values()) - 1.0
        energy = abs(s["balance"]["first_law"][0]["relative"])
        q = s["chemistry"]["heat_release"]
        ex = {x["name"]: next(b for b in x["boundaries"] if b["boundary"] == "ymax")["mixed_mean"] for x in s["scalars"]}
        passed, missed = all_of(
            [
                ("inlet mass flows 1e-9", inlet < 1e-9),
                ("outlet mass flow 1e-3", abs(outlet) < 1e-3),
                ("first law 1 %", energy < 1e-2),
                ("heat release 0.95-1.05 of the bed gas LHV", 0.95 < q / BED_GAS_LHV < 1.05),
                ("exit CO below 1e-3", ex["Y_CO"] < 1e-3),
            ]
        )
        return passed, (
            f"inlets to {inlet:.0e}, outlet {outlet:+.0e}, heat release {q / 1e6:.3f} MW "
            f"({q / BED_GAS_LHV:.3f} of the bed gas), first law {energy:.1e}, exit "
            f"{ex['temperature'] - 273.15:.0f} C, CO {ex['Y_CO']:.1e}" + missed
        )

    return judge


def picture(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    ok = (WORK / "pictures" / "fuel_gas_refit.png").exists()
    return ok, "wrote fuel_gas_refit.png" if ok else "missing fuel_gas_refit.png"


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
    print(f"CO burnout refit check (step 35, BFB-2d). Logs and results: {shown(WORK)}/.\n")
    lib = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--"]
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "mechanism tests",
            lib + ["chemistry::mechanism", "chemistry::compare", "chemistry::tests::the_analytic"],
            tests(7),
        )
        for name, case, states in (
            ("fit matrix against GRI 3.0", "compare_fuel_gas_refit", 216),
            ("hold-out matrix against GRI 3.0", "compare_fuel_gas_refit_holdout", 54),
        ):
            step(
                name,
                [FOEHN, "chemistry", "compare", f"examples/cases/chemistry/{case}.toml",
                 "--csv", str(WORK / case / "compare.csv")],
                matrix(WORK / case / "compare.csv", states),
                fresh=[case],
            )
        step(
            "staged furnace, EDM over the refit",
            [FOEHN, "flow", "examples/cases/flow/furnace_staged_reacting.toml", "--out", str(WORK / "furnace"),
             "--set", f'chemistry.mechanism="{REFIT}"', "--set", "chemistry.relaxation=0.05"],
            furnace(str(WORK / "furnace")),
            fresh=["furnace"],
        )
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.fuel_gas", "refit", str(WORK / "pictures"),
             str(WORK / "compare_fuel_gas_refit" / "compare.csv"),
             str(WORK / "compare_fuel_gas_refit_holdout" / "compare.csv")],
            picture,
            fresh=["pictures"],
            needs=["compare_fuel_gas_refit", "compare_fuel_gas_refit_holdout"],
        )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
