"""One command that checks the turbulent lean premixed hydrogen models of
stage H5 (reacting flows): the Karlovitz number of the turbulence at which
the cells read a stretched premixed flamelet table (ITNFS efficiency of
Meneveau and Poinsot), the turbulent flame speed closure of Zimont for the
source of the progress variable, and the leading-point laminar speed of
lean hydrogen (the fastest stretched flamelet of the cell's mixture).

    python3 tools/check/hydrogen_premixed.py        # about 35 minutes after the build

It builds foehn, runs the tests of the closures and of the case checks,
builds the stretched premixed table (lean flamelets at Karlovitz numbers
0, 0.3, 1 and 3), runs the plane turbulent slot flame at phi 0.5 three
times (closure with the leading-point speed, closure with the unstretched
speed, the table's own source of the progress variable) and draws the
picture of the gallery entry. It prints one line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/hydrogen-premixed-check/NN-step.log, the table and runs below the
same folder. The last line says whether every step passed; the exit
status is 0 only then. It writes only below target/.

Needs Python 3, cargo and `pip install matplotlib h5py numpy` (the flame
fronts are drawn from the fields). `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas; a slot flame needs the table built before).

Judged, never against stored results: the consumption speed of the lean
flamelets rises with the stretch; every slot flame burns all its hydrogen
and has its flame tip on the axis inside the domain; with the closure
it burns all its hydrogen (the first-law ledger's reaction heat within 2 %
of the lower heating value of the inflowing hydrogen) and keeps its
elements within 1e-3, the flame's global
consumption speed (inflow velocity times slot half-width over the length
of the mean front c = 0.5) is within 10 % of the turbulent flame speed
the closure gives on that front, and the leading-point flame burns faster
than the unstretched one by the square root of the ratio of their laminar
speeds (S_T ~ S_L^1/2) within 10 %. The run with the table's own source
of C does not settle (its heat release swings by several per cent between
iterations): its numbers and the swing over the last 500 iterations are
shown, not judged.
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
WORK = TARGET / "hydrogen-premixed-check"
CASES = "examples/cases"
TABLE = "table_hydrogen_stretched_konnov"
SLOT = "slot_flame_hydrogen_lean_table"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

# the slot flame (examples/cases/flow/slot_flame_hydrogen_lean_table.toml):
# fresh hydrogen-air at phi 0.5 enters at 10 m/s through a slot of 5 mm
# half-width; the progress variable C = Y_H2O burns to C_b
U_IN = 10.0
HALF_WIDTH = 0.005
Y_H2 = 0.014458
C_BURNT = 0.1292
PHI = 0.5
# the lower heating value of hydrogen at 298 K: 241.83 kJ/mol of water
# vapour over 2.01588 g/mol
LHV_H2 = 119.96e6
# the ledger's reaction heat against the heating value of the inflowing
# hydrogen (+0.55 % when built: the sensible heat of the products at the
# reference temperature of the formation enthalpies). The progress model's
# own heat is shown, not judged: the closure's counts the C it makes,
# about 3 % more than leaves the flame (C made up to the burnt bound of a
# stretched flamelet is trimmed where the cells are read at less stretch)
HEAT = 0.02
# the elements of the transported species, of their inflow (H 6e-5 when
# built: the species of the table follow the progress variable)
ELEMENTS = 1e-3
# the global consumption speed of the closure's flame against the closure's
# turbulent flame speed on its mean front (-5.7 % when built: the mean
# front lies inside a brush that thickens with the distance)
SPEED = 0.10
# the leading-point flame against the unstretched one, on the ratio
# sqrt(S_L,max / S_L) of the closure (+4 % when built)
LEADING = 0.10
# expected warnings: the small negative numerical dissipation of kinetic
# energy (BAL003) and the wall functions on the 0.5 mm lip (TURB001)
EXPECTED = ("BAL003", "TURB001")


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
    except ImportError as problem:
        passed, note = False, f"a Python module is missing ({problem.name}): pip install matplotlib h5py numpy"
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
    """The result of a tool's JSON envelope."""
    data = json.loads(out)
    return data.get("result", data)


def speeds():
    """S_L and S_L,max (the fastest stretched flamelet) of the slot flame's
    mixture, from the built table."""
    tab = json.loads((WORK / TABLE / "table.json").read_text())
    rows = [f for f in tab["flamelets"] if abs(f["equivalence_ratio"] - PHI) < 1e-9]
    s_l = next(f["speed"] for f in rows if f["karlovitz"] == 0.0)
    return s_l, max(f["speed"] for f in rows)


def stretched(status, out, err):
    r = envelope(out)
    by_phi = {}
    for f in r["flamelets"]:
        by_phi.setdefault(round(f["equivalence_ratio"], 6), []).append(f)
    # the consumption speed of a lean hydrogen flame rises with the stretch
    # (an effective Lewis number below one); at phi 0.8 it stays within
    # 1 %, so only phi up to 0.5 count
    rising = all(
        all(b["speed"] > a["speed"] for a, b in zip(fs, fs[1:]))
        for phi, v in by_phi.items()
        if phi <= PHI
        for fs in [sorted(v, key=lambda f: f["karlovitz"])]
    )
    checks = [("exit status", status == 0), ("failures", not r["failures"]), ("lean speeds rise with Ka", rising)]
    missed = [n for n, ok in checks if not ok]
    rows = sorted(by_phi[PHI], key=lambda f: f["karlovitz"])
    note = (
        f"{len(r['flamelets'])} flamelets; phi {PHI}: S_c "
        + ", ".join(f"{f['speed']:.3f}" for f in rows)
        + " m/s at Ka "
        + ", ".join(f"{f['karlovitz']:g}" for f in rows)
    )
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


def ledger(folder):
    """The reaction heat release (W) and the held-cell heat of the last
    first-law block, the element imbalances over their inflow."""
    log = (folder / "flow.log").read_text(errors="replace")
    heat = float(re.findall(r"reaction heat release\s+(-?[0-9.]+E[+-]?[0-9]+) W", log)[-1])
    elements = {
        e: abs(float(v))
        for e, v in re.findall(r"element (H|O|N)\s+inflow [^(]*\((-?[0-9.]+e[+-]?[0-9]+) of the inflow\)", log)
    }
    return heat, elements


def tip(folder):
    """x (m) where the progress on the axis reaches half its burnt value."""
    rows = [line for line in (folder / "line_axis.csv").read_text().splitlines() if not line.startswith("#")]
    head = rows[0].split(",")
    ix, ic = head.index("x"), head.index("progress")
    data = sorted(([float(v) for v in r.split(",")] for r in rows[1:]), key=lambda d: d[ix])
    for a, b in zip(data, data[1:]):
        ca, cb = a[ic] / C_BURNT, b[ic] / C_BURNT
        if ca < 0.5 <= cb:
            return a[ix] + (0.5 - ca) / (cb - ca) * (b[ix] - a[ix])
    return float("nan")


def front(folder):
    """The length (m) of the mean flame front c = 0.5 of the half flame and
    the mean of the closure's turbulent flame speed along it (from the
    nearest cells; None without the closure)."""
    import h5py  # noqa: PLC0415
    import matplotlib  # noqa: PLC0415

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: PLC0415
    import matplotlib.tri as mtri  # noqa: PLC0415
    import numpy as np  # noqa: PLC0415

    with h5py.File(folder / "fields.vtkhdf", "r") as f:
        g = f["VTKHDF/internal"]
        pts, conn, off = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
        c = g["CellData"]["progress"][:] / C_BURNT
        s_t = g["CellData"]["turbulent_flame_speed"][:] if "turbulent_flame_speed" in g["CellData"] else None
    cen = np.array([pts[conn[a:b]].mean(axis=0) for a, b in zip(off[:-1], off[1:])])
    lines = plt.tricontour(mtri.Triangulation(cen[:, 0], cen[:, 1]), c, [0.5]).allsegs[0]
    plt.close("all")
    lines = [np.asarray(p) for p in lines if len(p) > 1]
    length = sum(float(np.sum(np.hypot(*np.diff(p, axis=0).T))) for p in lines)
    if s_t is None:
        return length, None
    on = np.vstack(lines)
    nearest = [int(np.argmin((cen[:, 0] - x) ** 2 + (cen[:, 1] - y) ** 2)) for x, y in on]
    return length, float(np.mean(s_t[nearest]))


def warnings_of(result):
    return [str(p)[:100] for p in result["failures"] + result["warnings"]]


def swing(folder, last=500):
    """The spread (max - min over the mean) of the chemistry's heat release
    over the last iterations of a run."""
    rows = [line.split(",") for line in (folder / "chemistry.csv").read_text().splitlines() if not line.startswith("#")]
    head = rows[0]
    q = [float(r[head.index("heat_release")]) for r in rows[1:]][-last:]
    return (max(q) - min(q)) / (sum(q) / len(q))


def slot(name, closure=True, leading=False):
    """The judge of one slot flame run in WORK/name: with the closure the
    whole judgement, with the table's source (which does not settle) only
    the exit, the warnings and the flame tip."""

    def judge(status, out, err):
        folder = WORK / name
        result = json.loads((folder / "flow.json").read_text())
        solve = result["solves"][0]
        inflow = abs(next(b["mass_flow"] for b in solve["boundaries"] if b["name"] == "xmin"))
        lhv = inflow * Y_H2 * LHV_H2
        heat, elements = ledger(folder)
        own = solve["chemistry"]["heat_release"]
        x_tip = tip(folder)
        length, s_front = front(folder)
        s_global = U_IN * HALF_WIDTH / length
        problems = [p for p in warnings_of(result) if not any(c in p for c in EXPECTED)]
        worst = max(elements.values()) if elements else float("inf")
        checks = [
            ("exit status", status == 0),
            ("failures or warnings", not problems),
            ("flame tip inside the domain", 0.0 < x_tip < 0.12),
        ]
        if closure:
            checks += [
                (f"ledger heat within {HEAT:.0%} of the hydrogen's heating value", abs(heat / lhv - 1.0) <= HEAT),
                (f"elements within {ELEMENTS:.0e}", worst <= ELEMENTS),
            ]
        else:
            note_swing = swing(folder)
        note = (
            f"tip {x_tip * 1000:.1f} mm, S_T global {s_global:.3f} m/s, "
            f"heat {heat:.2f} W ({heat / lhv - 1.0:+.1%} of the heating value; the model's "
            f"{own / heat - 1.0:+.1%}), elements {worst:.0e}"
        )
        if not closure:
            note += f", heat release swings by {note_swing:.1%} over the last 500 iterations (not judged)"
        if closure:
            checks.append(
                (f"S_T global within {SPEED:.0%} of the closure's", abs(s_global / s_front - 1.0) <= SPEED)
            )
            note += f", closure on the front {s_front:.3f} m/s ({s_global / s_front - 1.0:+.1%})"
            (folder / "speed.json").write_text(json.dumps({"global": s_global, "front": s_front}))
        if leading:
            s_l, s_max = speeds()
            other = json.loads((WORK / f"{SLOT}_unstretched" / "speed.json").read_text())
            want = (s_max / s_l) ** 0.5
            got = s_global / other["global"]
            checks.append(
                (f"leading point faster by sqrt(S_L,max/S_L) within {LEADING:.0%}", abs(got / want - 1.0) <= LEADING)
            )
            note += f"; {got:.3f} times the unstretched flame (sqrt({s_max:.3f}/{s_l:.3f}) = {want:.3f})"
        missed = [n for n, ok in checks if not ok]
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


def flow(run_name, *overrides):
    command = [
        FOEHN, "flow", f"{CASES}/flow/{SLOT}.toml", "--out", str(WORK / run_name),
        "--set", f"chemistry.table={WORK / TABLE / 'table.json'}",
    ]
    for o in overrides:
        command += ["--set", o]
    return command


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
    print(
        "Turbulent lean premixed hydrogen check (reacting flows, stage H5). "
        f"Logs and results: {shown(WORK)}/. About 35 minutes after the build.\n"
    )
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "tests: Karlovitz, flame speed closure",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "chemistry::premixed"],
            tests(3),
        )
        step(
            "tests: case checks",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "premixed_keys_are_checked", "chemistry_cases_are_checked"],
            tests(2),
        )
        step(
            "stretched premixed table",
            [FOEHN, "--json", "chemistry", "table", f"{CASES}/chemistry/{TABLE}.toml", "--output", str(WORK / TABLE / "table.json")],
            stretched,
        )
        step(
            "slot flame, unstretched speed",
            flow(f"{SLOT}_unstretched", "chemistry.turbulent_flame_speed.laminar_speed=unstretched"),
            slot(f"{SLOT}_unstretched"),
        )
        step("slot flame, leading point", flow(SLOT), slot(SLOT, leading=True))
        step(
            "slot flame, source of the table",
            flow(
                f"{SLOT}_source",
                "chemistry.progress_source=table",
                # the closure's section back to its defaults: it belongs to the closure
                "chemistry.turbulent_flame_speed.laminar_speed=unstretched",
            ),
            slot(f"{SLOT}_source", closure=False),
        )
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.hydrogen_premixed", str(WORK / "pictures"), str(WORK)],
            pictures(["hydrogen_slot_flame.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
