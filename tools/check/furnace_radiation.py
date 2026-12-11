"""One command that checks the staged reacting furnace with thermal radiation
(step 35, BFB-3): the first case that joins reacting flows and radiation.

    python3 tools/check/furnace_radiation.py

It builds foehn, runs the unit tests of the table rules (the new
`radiation_walls.csv`), the furnace without radiation (BFB-2c, about four
minutes on 4 cores) and with radiation (WSGG of the local H2O and CO2,
membrane walls with emissivity 0.8, about ten minutes), judges each against
exact balances and the bands below, compares the two and draws the gallery
picture. One line per step: PASS or FAIL, the numbers and the seconds. Logs
and results go to target/furnace-radiation-check/. The last line says
whether every step passed; the exit status is 0 only then.

Judged:
- the mass flows of the five inlets to 1e-9, the outlet to 1e-3;
- the first law of the whole domain within 1 % (the eddy dissipation model
  swings the heat release by ±2 % between iterations, gallery 406g);
- the heat release within 5 % of the 6.87 MW of heating value of the bed gas;
- the radiation: every call closed its bundles (`ledger_closed`), the
  energy the gas radiates and the energy the surfaces take differ by at
  most 0.5 % of the latter averaged over the energy solves (`rest_mean`
  over `out_mean`: the volume row `thermal radiation` of the ledger; at
  the last solve alone it swings with the heat release of the EDM by a few
  per cent), and the net fluxes of `radiation_walls.csv`, summed over each boundary,
  are its ledger row to 1e-9;
- the comparison: the exit gas at least 300 K cooler with radiation; the
  membrane walls take 30 to 60 % of the heat release (an energy-balance
  sanity band of a furnace with cooled walls, not a measurement); radiation
  carries more than 80 % of it.

The EDC reference with radiation (about 40 minutes on 2 threads) is not part
of the check; gallery 406t gives its command.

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
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "furnace-radiation-check"
GIVEN = {"ymin": 2.737998114, "secondary_left": 0.8, "secondary_right": 0.8, "tertiary_left": 0.5,
         "tertiary_right": 0.5}
WALLS = ("xmin", "wall_left_middle", "wall_left_upper", "xmax", "wall_right_middle", "wall_right_upper")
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


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def solve(out_dir):
    return json.loads((Path(out_dir) / "result.json").read_text())["solves"][-1]


def rows(s, name, boundaries, group="out"):
    return sum(
        r["value"]
        for r in s["balance"]["first_law"][0]["rows"]
        if r["name"] == name and r.get("boundary") in boundaries and r["group"] == group
    )


def exit_values(s):
    return {x["name"]: next(b for b in x["boundaries"] if b["boundary"] == "ymax")["mixed_mean"] for x in s["scalars"]}


def common(s):
    """The judgements both runs share: inlets, outlet, first law, heat release, CO."""
    flows = {b["name"]: b["mass_flow"] for b in s["boundaries"]}
    inlet = max(abs(-flows[n] - m) / m for n, m in GIVEN.items())
    outlet = flows["ymax"] / sum(GIVEN.values()) - 1.0
    energy = abs(s["balance"]["first_law"][0]["relative"])
    q = s["chemistry"]["heat_release"]
    ex = exit_values(s)
    checks = [
        ("inlet mass flows 1e-9", inlet < 1e-9),
        ("outlet mass flow 1e-3", abs(outlet) < 1e-3),
        ("first law 1 %", energy < 1e-2),
        ("heat release 0.95-1.05 of the bed gas LHV", 0.95 < q / BED_GAS_LHV < 1.05),
        ("exit CO below 1e-3", ex["Y_CO"] < 1e-3),
    ]
    note = (
        f"inlets to {inlet:.0e}, outlet {outlet:+.0e}, heat release {q / 1e6:.3f} MW, first law {energy:.1e}, "
        f"exit {ex['temperature'] - 273.15:.0f} C, CO {ex['Y_CO']:.1e}"
    )
    return checks, note


def plain(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        checks, note = common(solve(out_dir))
        passed, missed = all_of(checks)
        return passed, note + missed

    return judge


def radiating(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        s = solve(out_dir)
        checks, note = common(s)
        rad = s["radiation"]
        to_surfaces = sum(
            r["value"] for r in s["balance"]["first_law"][0]["rows"] if r["name"] == "thermal radiation" and r["group"] == "out"
        ) - rows(s, "thermal radiation", ("ymin",), "in")
        rest = s["balance"]["first_law"][0]["e_radiation"]
        # radiation_walls.csv against the ledger rows, per boundary
        table = list(csv.DictReader(line for line in (Path(out_dir) / "radiation_walls.csv").read_text().splitlines()
                                    if not line.startswith("#")))
        per = {}
        for r in table:
            per[r["boundary"]] = per.get(r["boundary"], 0.0) + float(r["net"]) * float(r["area"])
        # the rows the energy equation booked (with `conserve` the absorbed
        # powers carry the scale of the last solve; the wall groups of the
        # summary keep the mean of the last call)
        ledger = {}
        for r in s["balance"]["first_law"][0]["rows"]:
            if r["name"] == "thermal radiation" and r.get("boundary") in per:
                sign = 1.0 if r["group"] == "out" else -1.0
                ledger[r["boundary"]] = ledger.get(r["boundary"], 0.0) + sign * r["value"]
        worst = max(abs(per[n] - ledger[n]) / max(abs(ledger[n]), 1.0) for n in ledger)
        mean_rest = rad["rest_mean"] / rad["out_mean"]
        checks += [
            ("every radiation call closed", rad["ledger_closed"]),
            ("gas radiation = surfaces within 0.5 % over the solves", abs(mean_rest) < 0.005),
            ("radiation_walls.csv = ledger rows 1e-9", worst < 1e-9),
        ]
        passed, missed = all_of(checks)
        return passed, (
            note + f", radiation to the surfaces {to_surfaces / 1e6:.3f} MW, gas minus surfaces "
            f"{100 * mean_rest:+.2f} % over the solves ({100 * rest / to_surfaces:+.1f} % at the last), "
            f"faces = ledger to {worst:.0e}, {rad['calls']} calls" + missed
        )

    return judge


def compare(cold, hot):
    def judge(status, out, err):
        a, b = solve(cold), solve(hot)
        drop = exit_values(a)["temperature"] - exit_values(b)["temperature"]
        q = b["chemistry"]["heat_release"]
        radiation = rows(b, "thermal radiation", WALLS)
        convection = rows(b, "conduction", WALLS)
        cold_walls = rows(a, "conduction", WALLS)
        share = (radiation + convection) / q
        passed, missed = all_of(
            [
                ("exit at least 300 K cooler", drop > 300.0),
                ("walls take 30-60 % of the heat release", 0.3 < share < 0.6),
                ("radiation over 80 % of the wall heat", radiation / (radiation + convection) > 0.8),
            ]
        )
        return passed, (
            f"exit {drop:.0f} K cooler; walls {(radiation + convection) / 1e6:.2f} MW = {100 * share:.0f} % of the "
            f"heat release ({100 * radiation / (radiation + convection):.0f} % radiation), "
            f"without radiation {cold_walls / 1e6:.2f} MW" + missed
        )

    return judge


def pictures(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    ok = (WORK / "pictures" / "furnace_reacting_radiation.png").exists()
    return ok, "wrote furnace_reacting_radiation.png" if ok else "missing furnace_reacting_radiation.png"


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
    print(f"Furnace radiation check (step 35, BFB-3). Logs and results: {shown(WORK)}/.\n")
    cold, hot = WORK / "furnace", WORK / "furnace_radiation"
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "table rules (radiation_walls.csv)",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "csvhead::"],
            tests(2),
        )
        step(
            "reacting furnace, no radiation",
            [FOEHN, "flow", "examples/cases/flow/furnace_staged_reacting.toml", "--set", "output.wall_csv=true",
             "--out", str(cold)],
            plain(cold),
            fresh=["furnace"],
        )
        step(
            "reacting furnace, radiation",
            [FOEHN, "flow", "examples/cases/flow/furnace_staged_reacting_radiation.toml", "--out", str(hot)],
            radiating(hot),
            fresh=["furnace_radiation"],
        )
        step("radiation against none", [sys.executable, "-c", "pass"], compare(cold, hot),
             needs=["furnace", "furnace_radiation"])
        step(
            "picture",
            [sys.executable, "-m", "tools.plot.furnace_radiation", str(WORK / "pictures"), str(cold), str(hot)],
            pictures,
            fresh=["pictures"],
            needs=["furnace", "furnace_radiation"],
        )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
