"""One command that checks the hydrogen flamelet tables of stage H2
(reacting flows): the one-dimensional flamelets, the premixed (FGM) and
diffusion tables built from them, and the flows that read a table in
their cells (`[chemistry] interaction = "table"`).

    python3 tools/check/hydrogen_tables.py           # about 10 minutes after the builds
    python3 tools/check/hydrogen_tables.py --full    # also the stretched premixed table (about 10 minutes more)

It builds foehn, runs the tests of the tables (lookup, files, beta-PDF
weights, strain scaling, the one-dimensional solver), builds the premixed
table (freely propagating flamelets from phi 0.4 to 3, a flame of C alone
with the table at every flamelet) and the diffusion table of the DLR H3
fuel (counterflow flamelets up to extinction, beta-PDF integrals), runs
the planar lean flame at phi 0.4 with the premixed table and the turbulent
DLR H3 jet flame with the diffusion table, and draws the pictures of the
gallery entry. It prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/hydrogen-tables-check/NN-step.log, the tables and results below
the same folder. The last line says whether every step passed; the exit
status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas; a flow step needs its table built before).

Judged, never against stored results: the flame of C alone with the table
burns at the speed of the detailed flamelet within 3 % at every
equivalence ratio, the stoichiometric flamelet within the measured band of
the laminar burning speed (2.11 +- 0.11 m/s), the diffusion flamelets cool
with the strain rate and the strain continuation finds extinction; the
planar flame of the flow burns at the speed of the table's own flamelet
within 1.5 %, with the first-law ledger closed (the held table
temperatures add less than 1e-3 of the heat release); the jet flame peaks
on its axis near the stoichiometric mixture fraction, no hotter than the
table, with a steady state in its monitored quantities.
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
WORK = TARGET / "hydrogen-tables-check"
CASES = "examples/cases"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

# the flame of C alone against the detailed flamelet, as [table.check] of
# the case (0.09 % at every flamelet when built)
FGM_BAND = 0.03
# the laminar burning speed of stoichiometric hydrogen-air at 298 K and
# 1 atm: 2.11 +- 0.11 m/s (the spread of the measurements, as in H0)
STOICH = (2.00, 2.22)
# the planar flame of the flow against the table's own flamelet: -0.6 %
# with the 0.1 mm cells and 20 us steps of the case
PLANAR = 0.015
# the heat the held table temperatures add to the energy balance, of the
# heat release over the run (4.0e-4 in the planar flame)
HELD = 1e-3
# the same in the steady jet flame with the unity-Lewis table (0.9 % after
# its 3000 iterations; 60 % with a mixture-averaged table, whose flamelets are hotter
# than the flow's mixing allows)
JET_HELD = 0.05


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


def table(name):
    """The command that builds the table of case `name` below WORK."""
    header = WORK / name / "table.json"
    return [FOEHN, "--json", "chemistry", "table", f"{CASES}/chemistry/{name}.toml", "--output", str(header)]


def envelope(out):
    """The result of a tool's JSON envelope."""
    data = json.loads(out)
    return data.get("result", data)


def premixed(status, out, err):
    r = envelope(out)
    rows = r["flamelets"]
    worst = max(abs(f["fgm_speed"] / f["speed"] - 1.0) for f in rows)
    stoich = next(f["speed"] for f in rows if abs(f["equivalence_ratio"] - 1.0) < 1e-9)
    checks = [
        ("exit status", status == 0),
        ("failures", not r["failures"]),
        (f"flame of C alone within {FGM_BAND:.0%}", worst <= FGM_BAND),
        (f"phi 1 in [{STOICH[0]}, {STOICH[1]}] m/s", STOICH[0] <= stoich <= STOICH[1]),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"{len(rows)} flamelets, phi 1 {stoich:.3f} m/s (measured 2.11 +- 0.11), "
        f"flame of C alone within {worst:.2%} of the detailed ones"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def diffusion(status, out, err):
    r = envelope(out)
    rows = sorted(r["flamelets"], key=lambda f: f["strain_rate"])
    temps = [f["max_temperature"] for f in rows]
    cooling = all(b < a for a, b in zip(temps, temps[1:]))
    asked = json.loads((WORK / "table_hydrogen_nitrogen_konnov" / "table.json").read_text())
    last = rows[-1]["strain_rate"]
    checks = [
        ("exit status", status == 0),
        ("failures", not r["failures"]),
        ("T max falls with the strain", cooling),
        ("extinction bracketed below the largest strain of the case", last < 20000.0),
        ("burning at the lowest strain (T max above 1800 K)", temps[0] > 1800.0),
        ("segregation axes", r["shape"][1] > 1 and r["shape"][3] > 1),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"{len(rows)} flamelets, T max {temps[0]:.0f} K at {rows[0]['strain_rate']:.0f} 1/s to "
        f"{temps[-1]:.0f} K at {last:.0f} 1/s (last burning), Z_st {asked['stoichiometric_mixture_fraction']:.3f}, "
        f"axes {r['shape']}"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def mixture_averaged_case():
    """The diffusion table case with mixture-averaged diffusion and Soret
    in place of unity Lewis number, written below WORK."""
    text = (REPO / CASES / "chemistry" / "table_hydrogen_nitrogen_konnov.toml").read_text()
    text = text.replace('transport = "unity-lewis"', 'transport = "mixture-averaged"\nsoret = true')
    path = WORK / "table_hydrogen_nitrogen_mixture_averaged.toml"
    path.write_text(text)
    return path


def differential(status, out, err):
    """The mixture-averaged diffusion flamelets against the unity-Lewis
    ones: hotter (the fast hydrogen gathers in the reaction zone) and
    harder to extinguish."""
    r = envelope(out)
    rows = sorted(r["flamelets"], key=lambda f: f["strain_rate"])
    unity = json.loads((WORK / "table_hydrogen_nitrogen_konnov" / "table.json").read_text())["flamelets"]
    unity = sorted(unity, key=lambda f: f["strain_rate"])
    hotter = rows[0]["max_temperature"] - unity[0]["max_temperature"]
    later = rows[-1]["strain_rate"] / unity[-1]["strain_rate"]
    checks = [
        ("exit status", status == 0),
        ("failures", not r["failures"]),
        ("hotter than unity Lewis at the lowest strain", hotter > 0.0),
        ("extinguished at a higher strain", later > 1.0),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"T max {rows[0]['max_temperature']:.0f} K at {rows[0]['strain_rate']:.0f} 1/s ({hotter:+.0f} K against unity Lewis), "
        f"last burning {rows[-1]['strain_rate']:.0f} 1/s ({later:.2f} times)"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def stretched(status, out, err):
    r = envelope(out)
    rows = r["flamelets"]
    by_phi = {}
    for f in rows:
        by_phi.setdefault(round(f["equivalence_ratio"], 6), []).append(f)
    # the consumption speed of a lean hydrogen flame rises with the stretch
    # (an effective Lewis number below one); at phi 0.8 it stays within
    # 1 % (0.8 % from Ka 0.3 to 3 when built), so only phi up to 0.5 count
    rising = all(
        all(b["speed"] > a["speed"] for a, b in zip(fs, fs[1:]))
        for phi, v in by_phi.items()
        if phi <= 0.5
        for fs in [sorted(v, key=lambda f: f["karlovitz"])]
    )
    ok = status == 0 and not r["failures"] and rising
    lean = sorted(by_phi[min(by_phi)], key=lambda f: f["karlovitz"])
    note = (
        f"{len(rows)} flamelets; phi {min(by_phi)}: S_c "
        + ", ".join(f"{f['speed']:.3f}" for f in lean)
        + " m/s at Ka "
        + ", ".join(f"{f['karlovitz']:g}" for f in lean)
    )
    if not rising:
        note += "; OUT: the speed of a lean flame does not rise with the stretch"
    return ok, note


def warnings_of(result):
    return [str(p)[:100] for p in result["failures"] + result["warnings"]]


def planar(status, out, err):
    folder = WORK / "flame_hydrogen_air_phi04_table"
    result = json.loads((folder / "flow.json").read_text())
    solve = result["solves"][0]
    s = solve["chemistry"]["flame_speed"]
    tab = json.loads((WORK / "table_hydrogen_premixed_konnov" / "table.json").read_text())
    ref = next(f["speed"] for f in tab["flamelets"] if abs(f["equivalence_ratio"] - 0.4) < 1e-9)
    share = held_share(folder)
    # expected: the kinetic-energy ledger of a 0.2 m/s flame (terms of
    # 1e-11 J) finds its numerical dissipation slightly negative (BAL003)
    problems = [p for p in warnings_of(result) if "BAL003" not in p]
    checks = [
        ("exit status", status == 0),
        ("warnings or failures", not problems),
        (f"speed within {PLANAR:.1%} of the flamelet", abs(s / ref - 1.0) <= PLANAR),
        (f"held heat below {HELD:.0e} of the release", share < HELD),
    ]
    missed = [n for n, ok in checks if not ok]
    note = f"flame speed {s:.4f} m/s, flamelet {ref:.4f} m/s ({s / ref - 1.0:+.2%}), held heat {share:.1e} of the release"
    if missed:
        note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
    return not missed, note


def held_share(folder):
    """The heat the held table temperatures add, over the reaction heat
    release, from the last first-law block of the log (of the run of a
    transient case, of the final state of a steady one)."""
    log = (folder / "flow.log").read_text(errors="replace")
    number = r"\s+(-?[0-9.]+E[+-]?[0-9]+) [JW]"
    held = [float(x) for x in re.findall("held cells" + number, log)]
    release = [float(x) for x in re.findall("reaction heat release" + number, log)]
    return abs(held[-1]) / abs(release[-1]) if held and release else float("inf")


def axis_profile(folder):
    """x, T, Z of the axis line of a jet run."""
    rows = [line for line in (folder / "line_axis.csv").read_text().splitlines() if not line.startswith("#")]
    head = rows[0].split(",")
    ix, it, iz = head.index("x"), head.index("temperature"), head.index("mixture_fraction")
    data = [[float(v) for v in r.split(",")] for r in rows[1:]]
    return [d[ix] for d in data], [d[it] for d in data], [d[iz] for d in data]


def jet(status, out, err):
    folder = WORK / "jet_flame_hydrogen_table"
    result = json.loads((folder / "flow.json").read_text())
    tab = json.loads((WORK / "table_hydrogen_nitrogen_konnov" / "table.json").read_text())
    t_tab = max(f["max_temperature"] for f in tab["flamelets"])
    z_st = tab["stoichiometric_mixture_fraction"]
    x, t, z = axis_profile(folder)
    i = max(range(len(t)), key=lambda k: t[k])
    # expected: the changed C_eps1 (TURB007), the small negative numerical
    # dissipation of kinetic energy (BAL003) and the wall functions on the
    # 0.25 mm lip of the tube (TURB001)
    expected = ("TURB007", "BAL003", "TURB001")
    problems = [p for p in warnings_of(result) if not any(c in p for c in expected)]
    share = held_share(folder)
    checks = [
        ("exit status", status == 0),
        ("failures or warnings", not problems),
        (f"held heat below {JET_HELD:.0%} of the release", share < JET_HELD),
        (f"axis peak no hotter than the table ({t_tab:.0f} K)", t[i] <= t_tab + 1.0),
        ("axis peak near Z_st (within 0.1)", abs(z[i] - z_st) < 0.1),
        ("axis peak inside the domain", i < len(t) - 1),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"axis peak {t[i]:.0f} K at x/D {x[i] / 0.008:.1f} where Z {z[i]:.3f} (Z_st {z_st:.3f}), "
        f"table max {t_tab:.0f} K, held heat {share:.1%} of the release"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
    return not missed, note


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


def flow(name, table_name, extra=()):
    out = WORK / name
    return [
        FOEHN, "flow", f"{CASES}/flow/{name}.toml", "--out", str(out),
        "--set", f"chemistry.table={WORK / table_name / 'table.json'}",
    ] + list(extra)


def main():
    global FOEHN
    profile = "release"
    known = {"--profile": 1, "--only": 1, "--full": 0}
    words = sys.argv[1:]
    while words:
        if words[0] not in known or len(words) <= known[words[0]]:
            print(__doc__)
            sys.exit(0 if words[0] in ("-h", "--help") else 2)
        words = words[1 + known[words[0]] :]
    full = "--full" in sys.argv
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(
        f"Hydrogen flamelet tables check (reacting flows, stage H2). Logs and results: {shown(WORK)}/. "
        + ("About 20 minutes after the builds.\n" if full else "About 10 minutes after the builds (--full: the stretched table too).\n")
    )
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "tests: tables, flamelets, 1D solver",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "chemistry::table", "chemistry::flamelet", "chemistry::oned"],
            tests(6),
        )
        step(
            "tests: case checks, tool catalogue",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "chemistry_cases_are_checked", "interfaces_doc_lists_every_code"],
            tests(2),
        )
        step("premixed table, phi 0.4 to 3", table("table_hydrogen_premixed_konnov"), premixed)
        step("diffusion table, DLR H3 fuel", table("table_hydrogen_nitrogen_konnov"), diffusion)
        step(
            "differential diffusion flamelets",
            [FOEHN, "--json", "chemistry", "table", str(mixture_averaged_case()), "--output",
             str(WORK / "table_hydrogen_nitrogen_mixture_averaged" / "table.json")],
            differential,
        )
        if full:
            step("stretched premixed table", table("table_hydrogen_stretched_konnov"), stretched)
        step("planar flame with the table", flow("flame_hydrogen_air_phi04_table", "table_hydrogen_premixed_konnov"), planar)
        step("DLR H3 jet with the table", flow("jet_flame_hydrogen_table", "table_hydrogen_nitrogen_konnov"), jet)
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.hydrogen_tables", str(WORK / "pictures"), str(WORK)],
            pictures(["hydrogen_table_flamelets.png", "hydrogen_table_jet.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
