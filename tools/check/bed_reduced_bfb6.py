"""One command that checks the reduced fluidized bed of step 35 (BFB-6a,
D463) on this machine: the 0D bed at a preset temperature (`fuel.bed`,
`foehn fuel bed`) and the bed coupled to the freeboard of a flow case
(`[bed]`).

    python3 tools/check/bed_reduced_bfb6.py

It builds foehn and judges every step against exact properties and the
bands of the step 35 page (section 5, "Bed 0D model"):

    preset bed alone        the gas leaves at the preset T exactly; bed
                            energy balance, elements, surrogate heat     1e-10
    linear in radiation     df/dG = -eps A / (dQ_bed/df) over a sweep    1e-9
    bounds                  too hot: f = 0, surplus > 0; oxygen-limited:
                            f = f_max = (O2 in - O2 to char)/O2 all       1e-12
    same as the surrogate   fuel.surrogate at the solved share gives
                            the heat the routes take                     1e-10
    coupled furnace         coupling converged (1e-3 of the fuel heat),
                            bed account closes to that residual, its
                            radiation pairs with the freeboard's row
                            (1e-9 of the fuel heat),
                            inlet at the preset T and the bed's mass
                            flow, first law 1 %, exit CO below 1e-3
    pictures                bed_reduced_balance.png, bed_coupled_furnace.png

It prints one line per step: PASS or FAIL and the numbers. Logs and
results go to target/bed-reduced-check/. The last line says whether every
step passed; the exit status is 0 only then.

The coupled furnace (radiation every 10 iterations, 4000 outer iterations)
takes about 12 minutes on 4 threads; `--quick` leaves it (and the
pictures of it) out. The host tests of the bed (`cargo test -p
foehncraft-flow --lib fuel::bed`) need the test build of the flow crate
(over 10 minutes) and are not part of the check; the steps below run the
same code through the CLI.

Needs Python 3 with numpy and cargo; the picture step also needs matplotlib
and h5py. `--only WORDS` runs the build and then only the steps whose name
contains one of the words; `--profile ci` builds with the `ci` profile
instead of `release`.
"""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "bed-reduced-check"
BED = "examples/cases/fuel/bed_generic_rdf.toml"
FURNACE = "examples/cases/flow/furnace_staged_bed_coupled.toml"
SIGMA = 5.670_374_419e-8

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
        print(f"FAIL  {name:<30} {note}  [0 s]   -> {shown(log)}", flush=True)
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
    print(f"{mark}  {name:<30} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def bed(case=BED, incident=None):
    cmd = [FOEHN, "--json", "fuel", "bed", str(case)]
    if incident is not None:
        cmd += ["--incident", repr(float(incident))]
    done = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise ValueError(f"{' '.join(cmd)}: {last_line(done.stderr)}")
    return json.loads(done.stdout)


def closures(r):
    """The relative closures of one bed report: energy, elements, the surrogate's heat."""
    q = r["stream"]["fuel_heat_input"]
    energy = abs(sum(x["value"] for x in r["balance"])) / q
    elements = max(c["relative"] for c in r["stream"]["closure"])
    heat = abs(r["stream"]["heat_from_bed"] - r["heat_out"]) / q
    return energy, elements, heat


def alone(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    r = json.loads(out)
    energy, elements, heat = closures(r)
    preset = abs(r["stream"]["temperature"] - r["temperature"])
    f = r["volatiles_burnt"]
    checks = [
        ("gas at the preset T exactly", preset == 0.0),
        ("bed balance 1e-10", energy < 1e-10),
        ("elements 1e-10", elements < 1e-10),
        ("surrogate heat = routes 1e-10", heat < 1e-10),
        ("share inside its bounds", r["limit"] == "none" and 0.0 < f < r["volatiles_burnt_max"]),
    ]
    passed, missed = all_of(checks)
    return passed, (
        f"share {f:.4f} of max {r['volatiles_burnt_max']:.4f}, {100 * r['released_in_bed']:.1f} % of the heating "
        f"value in the bed; balance {energy:.0e}, elements {elements:.0e}, surrogate {heat:.0e}" + missed
    )


def linear(status, out, err):
    g = [0.0, 50e3, 100e3, 150e3, 200e3]
    reps = [bed(incident=v) for v in g]
    area = reps[0]["radiation"]["area"]
    eps = reps[0]["radiation"]["emissivity"]
    expect = -eps * area / reps[0]["heat_per_share"]
    slopes = [(b["volatiles_burnt"] - a["volatiles_burnt"]) / (gb - ga)
              for a, b, ga, gb in zip(reps, reps[1:], g, g[1:])]
    worst = max(abs(s - expect) / abs(expect) for s in slopes)
    worst_closure = max(max(closures(r)) for r in reps)
    emitted = abs(reps[0]["radiation"]["emitted"] - eps * SIGMA * reps[0]["temperature"] ** 4 * area) / reps[0]["radiation"]["emitted"]
    passed, missed = all_of([
        ("slope 1e-9", worst < 1e-9),
        ("closures 1e-10", worst_closure < 1e-10),
        ("emission eps sigma T^4 A 1e-12", emitted < 1e-12),
    ])
    return passed, (
        f"df/dG {expect * 1e6:.4f} per MW/m2 to {worst:.0e} over 0-200 kW/m2, closures {worst_closure:.0e}" + missed
    )


def bounds(status, out, err):
    hot = bed(incident=1.0e6)
    text = (REPO / BED).read_text().replace(
        "walls = { conductance = 600.0, temperature = 573.15 }",
        "walls = { conductance = 600.0, temperature = 573.15 }\ntubes = { conductance = 1.0e4, temperature = 573.15 }",
    )
    case = WORK / "bed_large_tubes.toml"
    case.write_text(text)
    lean = bed(case)
    s = lean["stream"]
    f_max = (s["oxygen_supplied"] - s["oxygen_to_char"]) / s["oxygen_to_all_volatiles"]
    o2_left = s["mole_fractions"].get("O2", 0.0)
    q = s["fuel_heat_input"]
    passed, missed = all_of([
        ("too hot: f = 0", hot["limit"] == "too-hot" and hot["volatiles_burnt"] == 0.0),
        ("too hot: surplus", hot["imbalance"] > 0.0),
        ("oxygen-limited", lean["limit"] == "oxygen"),
        ("f = f_max 1e-12", abs(lean["volatiles_burnt"] - min(1.0, f_max)) < 1e-12),
        ("no O2 left 1e-12", o2_left < 1e-12),
        ("shortfall", lean["imbalance"] < 0.0),
    ])
    return passed, (
        f"1 MW/m2: too hot by {hot['imbalance'] / 1e6:.3f} MW; tubes 10 kW/K: oxygen-limited at f = {lean['volatiles_burnt']:.4f}, "
        f"short by {-lean['imbalance'] / 1e6:.3f} MW ({-100 * lean['imbalance'] / q:.1f} % of the fuel heat)" + missed
    )


def surrogate(status, out, err):
    r = bed()
    text = (REPO / BED).read_text().replace(
        "# volatiles_burnt: solved, not given", f"volatiles_burnt = {r['volatiles_burnt']!r}")
    case = WORK / "surrogate_at_solved_share.toml"
    case.write_text(text)
    done = subprocess.run([FOEHN, "--json", "fuel", "surrogate", str(case)], cwd=REPO, capture_output=True,
                          text=True, check=False)
    if done.returncode != 0:
        return False, last_line(done.stderr)
    s = json.loads(done.stdout)["bed"]
    q = s["fuel_heat_input"]
    diff = abs(s["heat_from_bed"] - r["heat_out"]) / q
    comp = max(abs(s["mass_fractions"].get(k, 0.0) - v) for k, v in r["stream"]["mass_fractions"].items())
    passed, missed = all_of([("heat 1e-10", diff < 1e-10), ("composition 1e-14", comp < 1e-14)])
    return passed, f"heat from the bed {s['heat_from_bed'] / 1e6:.4f} MW = routes to {diff:.0e}, composition to {comp:.0e}" + missed


def result(out_dir):
    return json.loads((Path(out_dir) / "result.json").read_text())["solves"][-1]


def coupled(out_dir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        s = result(out_dir)
        b = s["bed"]
        r = b["report"]
        q = r["stream"]["fuel_heat_input"]
        flows = {x["name"]: x["mass_flow"] for x in s["boundaries"]}
        inlet = abs(-flows["ymin"] - r["stream"]["mass_flow"]) / r["stream"]["mass_flow"]
        ledger = s["balance"]["last"]
        bed_acc = [a for a in ledger["ledger"] if a["region"] == "bed"]
        pairs = [p for p in ledger["pairs"] if p["pair"] == 2902]
        pair = abs(pairs[0]["residual"]) / q if pairs else math.nan
        closure = abs(r["imbalance"]) / q
        energy = abs(s["balance"]["first_law"][0]["relative"])
        ex = {x["name"]: next(y for y in x["boundaries"] if y["boundary"] == "ymax")["mixed_mean"] for x in s["scalars"]}
        tin = {x["name"]: next(y for y in x["boundaries"] if y["boundary"] == "ymin")["mixed_mean"] for x in s["scalars"]}
        checks = [
            ("coupling converged 1e-3", b["converged"] and b["residual"] < 1e-3),
            ("bed account closes to the residual", closure <= max(1e-3, 1.01 * b["residual"])),
            ("bed account booked", len(bed_acc) == 1 and abs(bed_acc[0]["imbalance"] + r["imbalance"]) <= 1e-9 * q),
            ("radiation pair 1e-9", pair < 1e-9),
            ("inlet mass flow 1e-9", inlet < 1e-9),
            ("inlet at the preset T 1e-9", abs(tin["temperature"] - r["temperature"]) < 1e-9 * r["temperature"]),
            ("first law 1 %", energy < 1e-2),
            ("exit CO below 1e-3", ex["Y_CO"] < 1e-3),
            ("several bed solves", b["solves"] >= 3),
        ]
        passed, missed = all_of(checks)
        return passed, (
            f"{b['solves']} solves, residual {b['residual']:.1e}, share {b['volatiles_burnt']:.4f}, incident "
            f"{r['radiation']['incident'] / 1e3:.0f} kW/m2, bed closure {closure:.0e}, pair {pair:.0e}, first law "
            f"{energy:.1e}, exit {ex['temperature'] - 273.15:.0f} C, CO {ex['Y_CO']:.1e}" + missed
        )

    return judge


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        missing = [n for n in names if not (WORK / "pictures" / n).exists()]
        return not missing, ("wrote " + ", ".join(names)) if not missing else "missing " + ", ".join(missing)

    return judge


def main():
    global FOEHN
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    quick = "--quick" in sys.argv
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Reduced bed check (step 35, BFB-6a). Logs and results: {shown(WORK)}/.\n")
    hot = WORK / "furnace_bed"
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("preset bed alone", [FOEHN, "--json", "fuel", "bed", BED], alone)
        step("linear in the radiation", [sys.executable, "-c", "pass"], linear)
        step("bounds of the share", [sys.executable, "-c", "pass"], bounds)
        step("same as the surrogate", [sys.executable, "-c", "pass"], surrogate)
        if not quick:
            step(
                "coupled furnace",
                [FOEHN, "flow", FURNACE, "--out", str(hot)],
                coupled(hot),
                fresh=["furnace_bed"],
            )
            step(
                "pictures",
                [sys.executable, "-m", "tools.plot.bed_reduced", str(WORK / "pictures"), FOEHN, BED, str(hot)],
                pictures(["bed_reduced_balance.png", "bed_coupled_furnace.png"]),
                fresh=["pictures"],
                needs=["furnace_bed"],
            )
        else:
            step(
                "picture of the bed",
                [sys.executable, "-m", "tools.plot.bed_reduced", str(WORK / "pictures"), FOEHN, BED],
                pictures(["bed_reduced_balance.png"]),
                fresh=["pictures"],
            )
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
