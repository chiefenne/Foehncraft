#!/usr/bin/env python3
"""One check command for nitric oxide in hydrogen flames (reacting flows,
stage H4): the production and destruction of NO split for its own
transport equation, the flamelet table with nitrogen chemistry and the
DLR H3 jet flame with NO carried by the flow.

    python3 tools/check/hydrogen_nox.py                  # everything
    python3 tools/check/hydrogen_nox.py --only jet
    python3 tools/check/hydrogen_nox.py --profile ci     # the ci profile

It builds foehn, runs the unit tests of the split and the case checks,
builds the diffusion tables of the DLR H3 fuel with the hydrogen
mechanism (konnov-h2, stage H2) and with the hydrogen-ammonia mechanism
(konnov-nh3, 35 species, with the rates of NO), runs the jet flame with
both and draws the gallery picture. One line per step, PASS or FAIL with
the numbers that matter and the seconds; the whole output of each step
goes to target/hydrogen-nox-check/NN-<step>.log. Exit status 0 only when
every step passed.

Judged, never against stored results: the nitrogen chemistry leaves the
flame as it is (the flamelets of both mechanisms within 5 K, the axis
peak of the two jets within 10 K and 2 jet diameters), the table holds a
production of NO, the transported NO stays non-negative (to 10^-3 of its
peak: the undershoot of the convection scheme at the rim) and within a
factor 2 of the largest NO of the flamelets (it may lie above them where
the gas stays hot longer than in a flamelet, near the tip of the flame,
and below them downstream), and the emission index is positive and
steady (iterations 2500 and 3000 within 5 %). The measured NO of the DLR
H3 flame is not compared (the terms of use of the data are not stated).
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
WORK = TARGET / "hydrogen-nox-check"
CASES = "examples/cases"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

D_H3 = 0.008
# the nitrogen chemistry must not change the flame: the hottest flamelets
# of the two mechanisms (the same hydrogen-oxygen reactions) and the axis
# peaks of the two jets
FLAMELET_T = 5.0
AXIS_T = 10.0
AXIS_X = 2.0
# warnings these runs are expected to give: the round-jet C_eps1 (TURB007),
# a small negative numerical dissipation of kinetic energy (BAL003) and the
# wall functions on the thin lip of the tube (TURB001)
EXPECTED = ("TURB007", "BAL003", "TURB001")
Y_H2_FUEL = 0.06713
# the transported NO: the undershoot of the convection scheme allowed
# (relative to its peak), the band around the largest NO of the flamelets
# and the drift of the emission index over the last 500 iterations (cells
# at the base of the flame flip between iterations by up to 80 K, as in the
# table jet of stage H2, and move it by about 4 %)
NO_UNDERSHOOT = 1e-3
NO_FACTOR = 2.0
EI_BEFORE = 2500
EI_DRIFT = 0.05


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


def problems_of(result):
    found = [str(p)[:120] for p in result["failures"] + result["warnings"]]
    return [p for p in found if not any(c in p for c in EXPECTED)]


def table(name):
    """The command that builds the table of case `name` below WORK."""
    header = WORK / name / "table.json"
    return [FOEHN, "--json", "chemistry", "table", f"{CASES}/chemistry/{name}.toml", "--output", str(header)]


def hottest(name):
    """The hottest flamelet of a table built below WORK (K)."""
    tab = json.loads((WORK / name / "table.json").read_text())
    return max(f["max_temperature"] for f in tab["flamelets"])


def h2_table(status, out, err):
    r = envelope(out)
    rows = sorted(r["flamelets"], key=lambda f: f["strain_rate"])
    ok = status == 0 and not r["failures"] and rows[0]["max_temperature"] > 1800.0
    return ok, f"{len(rows)} flamelets, T max {rows[0]['max_temperature']:.0f} K, last burning {rows[-1]['strain_rate']:.0f} 1/s"


def nox_table(status, out, err):
    r = envelope(out)
    rows = sorted(r["flamelets"], key=lambda f: f["strain_rate"])
    tab = json.loads((WORK / "table_hydrogen_nitrogen_nox_konnov" / "table.json").read_text())
    names = tab["variables"]
    t_h2 = hottest("table_hydrogen_nitrogen_konnov")
    t_no = rows[0]["max_temperature"]
    checks = [
        ("exit status", status == 0),
        ("failures", not r["failures"]),
        ("NO rates in the table", "production_NO" in names and "destruction_NO" in names),
        (f"hottest flamelet within {FLAMELET_T:.0f} K of the hydrogen mechanism's", abs(t_no - t_h2) <= FLAMELET_T),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"{len(rows)} flamelets, {len(tab['species'])} species, T max {t_no:.1f} K "
        f"(konnov-h2 {t_h2:.1f} K), last burning {rows[-1]['strain_rate']:.0f} 1/s"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def axis(folder):
    """x and the columns of the axis line of a run."""
    rows = [r for r in (folder / "line_axis.csv").read_text().splitlines() if not r.startswith("#")]
    head = rows[0].split(",")
    data = [[float(v) for v in r.split(",")] for r in rows[1:]]
    return {h: [d[i] for d in data] for i, h in enumerate(head)}


def peak(folder):
    a = axis(folder)
    i = max(range(len(a["temperature"])), key=lambda k: a["temperature"][k])
    return a["x"][i], a["temperature"][i], i == len(a["x"]) - 1


def h2_jet(status, out, err):
    folder = WORK / "jet_flame_hydrogen_table"
    problems = problems_of(json.loads((folder / "flow.json").read_text()))
    x, t, at_end = peak(folder)
    ok = status == 0 and not problems and not at_end
    note = f"axis peak {t:.0f} K at x/D {x / D_H3:.1f}"
    if not ok:
        note += "; OUT" + (f" ({problems[0]})" if problems else "")
    return ok, note


def emission_index(folder, fields="fields.vtkhdf"):
    """EI_NO (g NO per kg H2) through the last column of cells (the
    hydrogen flux from the mixture fraction), the smallest and the largest
    transported NO and the largest NO of the table (with h5py)."""
    import h5py  # noqa: PLC0415

    with h5py.File(folder / fields, "r") as f:
        g = f["VTKHDF/internal"]
        pts = g["Points"][:]
        conn = g["Connectivity"][:]
        off = g["Offsets"][:]
        d = g["CellData"]
        rho, u = d["density"][:], d["velocity_x"][:]
        no, z = d["nitric_oxide"][:], d["mixture_fraction"][:]
        table_no = d["Y_NO"][:]
    cx = [sum(pts[k][0] for k in conn[a:b]) / (b - a) for a, b in zip(off[:-1], off[1:])]
    cy = [sum(pts[k][1] for k in conn[a:b]) / (b - a) for a, b in zip(off[:-1], off[1:])]
    end = max(cx)
    last = [c for c in range(len(cx)) if cx[c] >= end - 1e-9]
    w = [rho[c] * u[c] * cy[c] for c in last]
    flux_no = sum(wi * no[c] for wi, c in zip(w, last))
    flux_h2 = sum(wi * z[c] for wi, c in zip(w, last)) * Y_H2_FUEL
    return 1e3 * flux_no / flux_h2, float(min(no)), float(max(no)), float(max(table_no))


def nox_jet(status, out, err):
    folder = WORK / "jet_flame_hydrogen_nox_table"
    problems = problems_of(json.loads((folder / "flow.json").read_text()))
    x, t, at_end = peak(folder)
    x2, t2, _ = peak(WORK / "jet_flame_hydrogen_table")
    ei, lo, hi, tab = emission_index(folder)
    ei_before = emission_index(folder, f"fields_{EI_BEFORE:06d}.vtkhdf")[0]
    drift = abs(ei - ei_before) / ei if ei > 0.0 else float("inf")
    checks = [
        ("exit status", status == 0),
        ("failures or warnings", not problems),
        (f"axis peak within {AXIS_T:.0f} K and {AXIS_X:.0f} D of konnov-h2", abs(t - t2) <= AXIS_T and abs(x - x2) / D_H3 <= AXIS_X),
        ("axis peak inside the domain", not at_end),
        ("transported NO non-negative", lo >= -NO_UNDERSHOOT * hi),
        (f"transported NO within a factor {NO_FACTOR:.0f} of the flamelets'", tab / NO_FACTOR <= hi <= NO_FACTOR * tab),
        ("EI_NO positive", ei > 0.0),
        (f"EI_NO steady within {EI_DRIFT:.0%}", drift <= EI_DRIFT),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"EI_NO {ei:.3f} g/kg H2 ({EI_BEFORE} it. {ei_before:.3f}), NO max {hi:.2e} (flamelets {tab:.2e}), "
        f"axis peak {t:.0f} K at x/D {x / D_H3:.1f} (konnov-h2 {t2:.0f} K at {x2 / D_H3:.1f})"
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
    return [
        FOEHN, "flow", f"{CASES}/flow/{name}.toml", "--out", str(WORK / name),
        "--set", f"chemistry.table={WORK / table_name / 'table.json'}",
    ] + list(extra)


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
    print(f"Nitric oxide of hydrogen flames check (reacting flows, stage H4). Logs and results: {shown(WORK)}/. "
          "About 40 minutes after the builds on 4 cores.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "tests: NO production split",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "the_production_split_of_no"],
            tests(1),
        )
        step(
            "tests: case checks",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "chemistry_cases_are_checked"],
            tests(1),
        )
        step("diffusion table, konnov-h2", table("table_hydrogen_nitrogen_konnov"), h2_table)
        step("diffusion table with NO, konnov-nh3", table("table_hydrogen_nitrogen_nox_konnov"), nox_table)
        step("DLR H3 jet, konnov-h2 table", flow("jet_flame_hydrogen_table", "table_hydrogen_nitrogen_konnov"), h2_jet)
        step(
            "DLR H3 jet with NO",
            flow(
                "jet_flame_hydrogen_nox_table",
                "table_hydrogen_nitrogen_nox_konnov",
                ["--set", f"output.fields_at=[{EI_BEFORE}]"],
            ),
            nox_jet,
        )
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.hydrogen_nox", str(WORK / "pictures"), str(WORK)],
            pictures(["hydrogen_nox_jet.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
