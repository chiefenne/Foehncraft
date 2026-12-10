#!/usr/bin/env python3
"""One check command for the turbulent hydrogen jet flames (reacting
flows, stage H3): the partially stirred reactor, the local constants of
the eddy dissipation concept, the DLR H3 jet flame with four closures on
one mesh, and the lifted flame of Cabra et al. in a vitiated coflow.

    python3 tools/check/hydrogen_jets.py                  # everything
    python3 tools/check/hydrogen_jets.py --only pasr,lifted
    python3 tools/check/hydrogen_jets.py --profile ci     # the ci profile

It builds foehn, runs the unit tests of the new models and the case
checks, builds the diffusion table of stage H2, runs the DLR H3 jet with
the table, with the eddy dissipation concept (standard and local
constants) and with the partially stirred reactor, then the lifted flame,
and draws the gallery pictures. One line per step, PASS or FAIL with the
numbers that matter and the seconds; the whole output of each step goes
to target/hydrogen-jets-check/NN-<step>.log. Exit status 0 only when every
step passed.

Judged, never against stored results: a cold hydrogen jet into hot air
without reactions keeps the total enthalpy of every mixed cell on the
mixing line of its two inflows (within 12 K, 3 K on average; the energy
of a turbulent mixture carries the enthalpy of the species' turbulent
diffusion); the partially stirred reactor with the default C_mix 0.5
lets the jet flame go out within 300 iterations (its mixing-limited rate,
2 eps/k, is too slow to hold the flame at the rim; the case takes 0.1),
over the mixing time alone (Li, Cuoci & Parente 2018) within 100; every
other jet burns (its reaction heat within
5 % of the lower heating value of the hydrogen that enters), stays below
the hottest equilibrium temperature of its fuel and air (2026 K at
phi 1.0, unity Lewis number), closes its first law and its hydrogen atoms
(1 % of the inflow), peaks on its axis inside the domain and has no
failed reactor; the lifted flame is lifted, with its base (the first axial
position where the OH mass fraction reaches 2e-4) within half of the
measured lift-off height of about 10 jet diameters.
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
WORK = TARGET / "hydrogen-jets-check"
CASES = "examples/cases"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

# the hottest equilibrium state of the DLR H3 fuel (50 % H2, 50 % N2) with
# air from 300 K: 2025.2 K at phi 1.0 (foehn chemistry equilibrium); a
# closure with equal diffusivities stays below it
T_EQUILIBRIUM = 2026.0
# the hydrogen atoms that leave against those that enter
ELEMENTS = 0.01
# the lower heating value of hydrogen (J/kg at 298 K): the heat its fuel
# releases when it burns completely to water vapour; a jet flame that
# closes inside the domain releases it within HEAT (a flame that went out
# releases nothing)
LHV_H2 = 1.1996e8
HEAT = 0.05
# the lift-off height of the Cabra flame: about 10 jet diameters (Cabra et
# al. 2002); the band takes half of it either way, since the measured value
# is itself given as about 10 D and steady RANS has no flickering base
LIFT = (5.0, 15.0)
D_H3 = 0.008
D_CABRA = 0.00457
OH_LIFT = 2e-4
# warnings these runs are expected to give: the round-jet C_eps1 (TURB007),
# a small negative numerical dissipation of kinetic energy (BAL003) and the
# wall functions on the thin lip of the tube (TURB001)
EXPECTED = ("TURB007", "BAL003", "TURB001")


def shown(path):
    """A path for a message: relative to the repository where it is inside."""
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(command, cwd=REPO):
    """Exit status, stdout, stderr and seconds of a command."""
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge, cwd=REPO):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command, cwd)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def built(status, out, err):
    if status == 0:
        return True, "foehn built"
    errors = [line.strip() for line in (err + out).splitlines() if "error" in line.lower()]
    return False, "the build failed" + (f": {errors[0][:120]}" if errors else "")


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def envelope(out):
    data = json.loads(out)
    return data.get("result", data)


def diffusion(status, out, err):
    r = envelope(out)
    rows = sorted(r["flamelets"], key=lambda f: f["strain_rate"])
    ok = status == 0 and not r["failures"] and rows[0]["max_temperature"] > 1800.0
    return ok, f"{len(rows)} flamelets, T max {rows[0]['max_temperature']:.0f} K, last burning {rows[-1]['strain_rate']:.0f} 1/s"


def line(folder, name):
    rows = [r for r in (folder / f"line_{name}.csv").read_text().splitlines() if not r.startswith("#")]
    head = rows[0].split(",")
    data = [[float(v) for v in r.split(",")] for r in rows[1:]]
    return {h: [d[i] for d in data] for i, h in enumerate(head)}


def problems_of(result):
    found = [str(p)[:120] for p in result["failures"] + result["warnings"]]
    return [p for p in found if not any(c in p for c in EXPECTED)]


def log_numbers(folder):
    """The hydrogen imbalance over its inflow, the reaction heat of the
    first-law ledger (0 when nothing reacts) and the heating value of the
    fuel that enters (W) from a run's log."""
    log = (folder / "flow.log").read_text(errors="replace")
    m = re.findall(r"element H\s+inflow ([0-9.eE+-]+) kg/s, imbalance ([0-9.eE+-]+) kg/s", log)
    h = abs(float(m[-1][1])) / float(m[-1][0]) if m else float("inf")
    heat = re.findall(r"reaction heat release\s+(-?[0-9.]+E[+-]?[0-9]+) W", log)
    # in the DLR H3 jet every hydrogen atom enters as H2 with the fuel (not in
    # the Cabra flame, whose coflow carries water)
    value = float(m[-1][0]) * LHV_H2 if m else float("nan")
    return h, float(heat[-1]) if heat else 0.0, value


def axis_peak(folder):
    a = line(folder, "axis")
    i = max(range(len(a["temperature"])), key=lambda k: a["temperature"][k])
    return a["x"][i], a["temperature"][i], i == len(a["x"]) - 1


def jet(name):
    """The judge of a finite-rate DLR H3 jet run (or of the table run)."""

    def judge(status, out, err):
        folder = WORK / name
        result = json.loads((folder / "flow.json").read_text())
        problems = problems_of(result)
        x, t, at_end = axis_peak(folder)
        h, heat, value = log_numbers(folder)
        checks = [
            ("exit status", status == 0),
            ("failures or warnings", not problems),
            (f"burns: reaction heat within {HEAT:.0%} of the fuel's heating value", abs(heat / value - 1) <= HEAT),
            (f"axis peak below {T_EQUILIBRIUM:.0f} K", t <= T_EQUILIBRIUM),
            ("axis peak inside the domain", not at_end),
            (f"hydrogen atoms within {ELEMENTS:.0%}", h <= ELEMENTS),
        ]
        missed = [n for n, ok in checks if not ok]
        note = (
            f"axis peak {t:.0f} K at x/D {x / D_H3:.1f}, reaction heat {heat:.1f} W ({heat / value:.1%} of the fuel's), "
            f"H atoms {h:.2%}"
        )
        table = WORK / "jet_flame_hydrogen_table" / "line_axis.csv"
        if name != "jet_flame_hydrogen_table" and table.is_file():
            xt, tt, _ = axis_peak(WORK / "jet_flame_hydrogen_table")
            note += f" (table {tt:.0f} K at x/D {xt / D_H3:.1f})"
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    return judge


def heat_history(folder):
    """The heat release of each renewal from a run's chemistry.csv."""
    rows = [r for r in (folder / "chemistry.csv").read_text().splitlines() if r and not r.startswith("#")]
    head = rows[0].split(",")
    i = head.index("heat_release")
    return [float(r.split(",")[i]) for r in rows[1:]]


def dies(name):
    """A partially stirred reactor that cannot hold the jet flame (C_mix
    0.5, or the residence over the mixing time of Li, Cuoci & Parente
    2018) lets it go out: its heat release falls below a fifth of the
    start's within the run."""

    def judge(status, out, err):
        q = heat_history(WORK / name)
        ok = status == 0 and q[-1] < 0.2 * q[0]
        return ok, f"heat release {q[0]:.1f} W at the start, {max(q):.0f} W at most, {q[-1]:.2f} W after {len(q)} renewals (flame out)"

    return judge


def lift_off(folder):
    """The smallest x of a cell whose OH mass fraction reaches OH_LIFT, in
    jet diameters (with h5py), from the fields of a run."""
    import h5py  # noqa: PLC0415

    with h5py.File(folder / "fields.vtkhdf", "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        oh = g["CellData"]["Y_OH"][:]
    best = float("inf")
    for c, (a, b) in enumerate(zip(off[:-1], off[1:])):
        if oh[c] >= OH_LIFT:
            best = min(best, sum(pts[k][0] for k in conn[a:b]) / (b - a))
    return best / D_CABRA


def lifted(name):
    def judge(status, out, err):
        folder = WORK / name
        result = json.loads((folder / "flow.json").read_text())
        # the core of the fuel jet (131 m/s at 305 K) reaches Mach 0.37,
        # above the 0.3 of the low-Mach form (ENE004); it leaves at the
        # pressure of the coflow, so its density holds
        problems = [p for p in problems_of(result) if "ENE004" not in p]
        h = lift_off(folder)
        x, t, _ = axis_peak(folder)
        elements, heat, _ = log_numbers(folder)
        checks = [
            ("exit status", status == 0),
            ("failures or warnings", not problems),
            (f"lift-off within [{LIFT[0]:.0f}, {LIFT[1]:.0f}] D", LIFT[0] <= h <= LIFT[1]),
            (f"hydrogen atoms within {ELEMENTS:.0%}", elements <= ELEMENTS),
        ]
        missed = [n for n, ok in checks if not ok]
        note = (
            f"lift-off {h:.1f} D (Y_OH = 2e-4; measured about 10 D), axis peak {t:.0f} K at x/D "
            f"{x / D_CABRA:.0f}, reaction heat {heat:.1f} W, H atoms {elements:.2%}"
        )
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    return judge


# the mixing line of the cold jet into hot air: the total enthalpy of a
# cell against Z h_fuel + (1 - Z) h_air, over a heat capacity of 1500
# J/(kg K) as a temperature; without the turbulent diffusion of the
# species' enthalpy the axis was 40 K off
MIX_LINE = 12.0
MIX_MEAN = 3.0
FUEL = {"H2": 0.06713, "N2": 0.93287}
AIR = {"O2": 0.23292, "N2": 0.76708}
T_FUEL, T_AIR = 300.0, 1000.0


def nasa_h(species, t):
    """h (J/kg) of one GRI-Mech 3.0 species (its NASA polynomials)."""
    lo, mid, _ = species["temperature"]
    a = species["coefficients"][0 if t < mid else 1]
    hrt = a[0] + a[1] * t / 2 + a[2] * t**2 / 3 + a[3] * t**3 / 4 + a[4] * t**4 / 5 + a[5] / t
    return hrt * 8.314462618 * t / species["molar_mass"]


def mixing_line(name):
    """The cells of the mixing layer (0.02 < Z < 0.98) hold the total
    enthalpy of their mixture of the two inflows."""

    def judge(status, out, err):
        import tomllib  # noqa: PLC0415

        import h5py  # noqa: PLC0415
        import numpy as np  # noqa: PLC0415

        data = tomllib.loads((REPO / "crates/foehncraft-flow/data/species-gri30.toml").read_text())["species"]
        folder = WORK / name
        result = json.loads((folder / "flow.json").read_text())
        problems = problems_of(result)
        with h5py.File(folder / "fields.vtkhdf", "r") as f:
            d = f["VTKHDF/internal"]["CellData"]
            t = d["temperature"][:]
            y = {k: d[f"Y_{k}"][:] for k in ("H2", "O2")}
        y["N2"] = 1.0 - y["H2"] - y["O2"]
        z = y["H2"] / FUEL["H2"]
        hf = sum(v * nasa_h(data[k], T_FUEL) for k, v in FUEL.items())
        ha = sum(v * nasa_h(data[k], T_AIR) for k, v in AIR.items())
        h = sum(y[k] * np.array([nasa_h(data[k], x) for x in t]) for k in y)
        dev = (h - (z * hf + (1.0 - z) * ha)) / 1500.0
        mixed = (z > 0.02) & (z < 0.98)
        worst, mean = float(np.abs(dev[mixed]).max()), float(np.abs(dev[mixed]).mean())
        checks = [
            ("exit status", status == 0),
            ("failures or warnings", not problems),
            (f"largest offset within {MIX_LINE:.0f} K", worst <= MIX_LINE),
            (f"mean offset within {MIX_MEAN:.0f} K", mean <= MIX_MEAN),
        ]
        missed = [n for n, ok in checks if not ok]
        note = f"{int(mixed.sum())} mixed cells off their mixing line by {mean:.1f} K on average, {worst:.1f} K at most"
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    return judge


def pictures(names):
    def judge(status, out, err):
        if "ModuleNotFoundError" in err:
            return False, "a Python module is missing: pip install matplotlib h5py numpy"
        if status != 0:
            return False, last_line(err)
        missing = [n for n in names if not (WORK / "pictures" / n).is_file()]
        if missing:
            return False, "not written: " + ", ".join(missing)
        return True, ", ".join(names) + f" in {shown(WORK / 'pictures')}"

    return judge


def finish():
    failed = [name for name, passed, _ in results if not passed]
    print()
    for name, passed, log in results:
        if not passed:
            lines = log.read_text(errors="replace").strip().splitlines()
            print(f"--- last lines of {shown(log)}")
            print("\n".join(line[:200] for line in lines[-15:]))
            print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send these lines; the whole logs are the files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


def flow(case, out_name, extra=()):
    return [FOEHN, "flow", f"{CASES}/flow/{case}.toml", "--out", str(WORK / out_name)] + list(extra)


def main():
    global FOEHN
    profile = "release"
    known = {"--profile": 1, "--only": 1}
    words = sys.argv[1:]
    while words:
        if words[0] not in known or len(words) <= known[words[0]]:
            print(__doc__)
            sys.exit(0 if words[0] in ("-h", "--help") else 2)
        words = words[1 + known[words[0]] :]
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Hydrogen jet flames check (reacting flows, stage H3). Logs and results: {shown(WORK)}/. "
          "About 4 hours after the builds on 4 cloud cores (each finite-rate jet runs "
          "3000 iterations from its start fields: a steady variable-density run has no restart).\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "tests: PaSR, local EDC, chemical time",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "chemistry::edc"],
            tests(5),
        )
        step(
            "tests: case checks",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "chemistry_cases_are_checked"],
            tests(1),
        )
        step(
            "turbulent mixing of hot air",
            flow("jet_hydrogen_hot_air_mixing", "jet_hydrogen_hot_air_mixing"),
            mixing_line("jet_hydrogen_hot_air_mixing"),
        )
        header = WORK / "table_hydrogen_nitrogen_konnov" / "table.json"
        step(
            "diffusion table, DLR H3 fuel",
            [FOEHN, "--json", "chemistry", "table", f"{CASES}/chemistry/table_hydrogen_nitrogen_konnov.toml",
             "--output", str(header)],
            diffusion,
        )
        step(
            "DLR H3 jet, flamelet table",
            flow("jet_flame_hydrogen_table", "jet_flame_hydrogen_table", ["--set", f"chemistry.table={header}"]),
            jet("jet_flame_hydrogen_table"),
        )
        step("DLR H3 jet, EDC", flow("jet_flame_hydrogen_edc", "jet_flame_hydrogen_edc"), jet("jet_flame_hydrogen_edc"))
        step(
            "DLR H3 jet, EDC local constants",
            flow("jet_flame_hydrogen_edc", "jet_flame_hydrogen_edc_local",
                 ["--set", 'chemistry.edc.constants="local"', "--set", "chemistry.relaxation=0.1"]),
            jet("jet_flame_hydrogen_edc_local"),
        )
        step("DLR H3 jet, PaSR", flow("jet_flame_hydrogen_pasr", "jet_flame_hydrogen_pasr"), jet("jet_flame_hydrogen_pasr"))
        step(
            "DLR H3 jet, PaSR at C_mix 0.5",
            flow("jet_flame_hydrogen_pasr", "jet_flame_hydrogen_pasr_c05",
                 ["--set", "chemistry.pasr.c_mix=0.5", "--max-iterations", "300"]),
            dies("jet_flame_hydrogen_pasr_c05"),
        )
        step(
            "DLR H3 jet, PaSR over tau_mix",
            flow("jet_flame_hydrogen_pasr", "jet_flame_hydrogen_pasr_mixing",
                 ["--set", "chemistry.pasr.c_mix=0.5", "--set", 'chemistry.pasr.residence="mixing"',
                  "--max-iterations", "100"]),
            dies("jet_flame_hydrogen_pasr_mixing"),
        )
        step(
            "Cabra lifted flame, PaSR",
            flow("lifted_flame_hydrogen_cabra_pasr", "lifted_flame_hydrogen_cabra_pasr"),
            lifted("lifted_flame_hydrogen_cabra_pasr"),
        )
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.hydrogen_jets", str(WORK / "pictures"), str(WORK)],
            pictures(["hydrogen_jet_closures.png", "hydrogen_lifted_flame.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
