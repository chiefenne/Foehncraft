"""One command that checks the flamelet tables with heat-loss levels and the
ammonia flamelets of stages F1 and F2 (reacting flows): a premixed table
gets a sixth axis, the heat-loss level eta, filled with burner-stabilised
flamelets; a flow carries the enthalpy deficit psi that the walls take
and reads the table at the level of that deficit; ammonia and an
ammonia-hydrogen blend burn as free flamelets and as a cooled slot flame
with fuel NO.

    python3 tools/check/flamelet_heat_loss.py        # about 40 minutes after the build

It builds foehn, runs the tests of the heat-loss axis and of the case
checks, solves the free flamelets of ammonia and of the 60/40 blend,
builds the hydrogen table with and without heat-loss levels, runs the
lean hydrogen slot flame beside its cooled wall, reads both tables in the
same flow without the deficit, builds the blend's table and runs its
cooled slot flame, and draws the pictures of the gallery entry. It prints
one line per step: PASS or FAIL and the numbers that matter. The whole
output of a step is kept in target/flamelet-heat-loss-check/NN-step.log,
the tables and runs below the same folder. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

Needs Python 3, cargo and `pip install matplotlib h5py numpy`.
`--profile ci` takes the build profile of the CI in place of the release
build. `--only WORDS` runs the build and then only the steps whose name
contains one of the words (separated by commas; a flow needs its table
built before).

Judged, never against stored results:
- the flamelets' laminar speeds within their case bands (ammonia 5 to
  8 cm/s against the measured 6 to 7; the blend 28 to 42 cm/s against the
  measured about 35);
- every burner flamelet is colder than the one of the next higher mass
  flux, and in the table the largest source of C and the largest heat
  release fall from each heat-loss level to the next and vanish at
  eta = 1;
- the adiabatic level of the heat-loss table equals the table built
  without levels bit for bit, and a flow reads both alike (identical
  outlet lines) without the deficit;
- the cooled flames' first law: the deficit carried out through the
  outlet equals the heat the walls took plus the heat conducted across
  the inlets (energy ledger) within 5 %; the table's wall heat equals the
  ledger's wall conduction within 0.1 %; the burnt gas at the wall end
  of the outlet colder than the adiabatic flame by at least 100 K.
Shown, not judged: the held cells' heat (the tables of mixture-averaged
flamelets hold some heat already with adiabatic walls), the NO of the
blend at the outlet (ppm, dry), the element imbalances.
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
WORK = TARGET / "flamelet-heat-loss-check"
CASES = "examples/cases"
H2_TABLE = "table_hydrogen_heat_loss_konnov"
NH3_TABLE = "table_ammonia_hydrogen_heat_loss_konnov"
H2_SLOT = "slot_flame_hydrogen_cooled_wall"
NH3_SLOT = "slot_flame_ammonia_hydrogen_cooled_wall"
DEPTH = 0.0005  # the slot flames' thickness in z (m)

# the deficit carried out against the heat the walls took and the heat
# conducted across the inlets (energy ledger): the deficit diffuses with
# lambda/c_p, the ledger conducts the held temperature, so they differ by
# the model (+2.2 % for the hydrogen flame when built; the held cells
# measure the same mismatch)
FIRST_LAW = 0.05
# the table's wall heat against the ledger's wall conduction (1e-5 when
# built: the same boundary coefficients)
WALL = 1e-3
# the held cells' heat is shown, not judged: the lean hydrogen table of
# mixture-averaged flamelets holds heat already with adiabatic walls
# (preferential diffusion: the adiabatic enthalpy of its nodes varies with
# c, the flow carries Z and C with one diffusivity; -0.15 W, about -4 % of
# the reaction heat, in the hydrogen flame with adiabatic walls)
# the burnt gas at the cooled end of the outlet below the adiabatic flame
COOLED = 100.0
# expected warnings of the laminar slot flames: the steady solve does not
# settle below its residual target (LIM003), the small negative numerical
# dissipation of kinetic energy (BAL003)
EXPECTED = ("LIM003", "BAL003")
ATOMS = {"H": 1.008, "O": 15.999, "N": 14.007, "Ar": 39.948, "He": 4.0026, "C": 12.011}

results = []
only = []
FOEHN = ""


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(command, cwd=REPO):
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
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def verdict(checks, note):
    missed = [n for n, ok in checks if not ok]
    if missed:
        note += "; OUT: " + ", ".join(missed)
    return not missed, note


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


def flamelet(key):
    def judge(status, out, err):
        r = envelope(out)
        speed = r["flame_speed"]
        (WORK / f"speed_{key}.json").write_text(json.dumps(speed))
        return verdict(
            [("exit status", status == 0), ("case checks", not r.get("failures"))],
            f"S_L {speed * 100:.2f} cm/s, T max {r['max_temperature']:.1f} K",
        )

    return judge


def table(path):
    """Header and values [Z][S_Z][c][S_c][Ka][eta][variable] of a table."""
    import numpy as np  # noqa: PLC0415

    head = json.loads(Path(path).read_text())
    shape = [len(a["values"]) for a in head["axes"]] + [len(head["variables"])]
    data = np.fromfile(Path(path).parent / head["data"], dtype="<f8").reshape(shape)
    return head, data


def levels_table(name):
    """The judge of a table with heat-loss levels."""

    def judge(status, out, err):
        import numpy as np  # noqa: PLC0415

        r = envelope(out)
        head, d = table(WORK / name / "table.json")
        var = head["variables"]
        eta = head["axes"][5]["values"]
        rows = head["flamelets"]
        colder = True
        coolest = []
        for phi in sorted({f["equivalence_ratio"] for f in rows}):
            burners = sorted(
                (f for f in rows if f["equivalence_ratio"] == phi and f.get("burner_flux_ratio")),
                key=lambda f: -f["burner_flux_ratio"],
            )
            free = next(f for f in rows if f["equivalence_ratio"] == phi and f["strain_rate"] == 0.0 and not f.get("burner_flux_ratio"))
            temps = [free["max_temperature"]] + [f["max_temperature"] for f in burners]
            colder &= all(b < a for a, b in zip(temps, temps[1:]))
            coolest.append(f"{phi:g}: {temps[0]:.0f} -> {temps[-1]:.0f} K")
        # the largest source of C and heat release per level over the
        # laminar slice of every flamelet's Z
        falling = True
        peaks, best = [], float("inf")
        z = np.array(head["axes"][0]["values"])
        for f in rows:
            if f.get("burner_flux_ratio") or f["strain_rate"] != 0.0:
                continue
            iz = int(np.argmin(np.abs(z - f["mixture_fraction"])))
            s = d[iz, 0, :, 0, 0, :, :]
            for v in ("progress_source", "heat_release"):
                top = s[:, :, var.index(v)].max(axis=0)
                falling &= all(b < a for a, b in zip(top, top[1:-1])) and abs(top[-1]) <= 1e-12 * top[0]
                near = abs(f["mixture_fraction"] - head["stoichiometric_mixture_fraction"])
                if v == "progress_source" and near <= best:
                    best, peaks = near, top
        note = (
            f"axes {[len(a['values']) for a in head['axes']]}, {len(rows)} flamelets; burner flames "
            + ", ".join(coolest)
            + "; largest source of C by level (flamelet nearest Z_st) "
            + ", ".join(f"{p:.3g}" for p in peaks)
        )
        return verdict(
            [
                ("exit status", status == 0),
                ("table checks", not r.get("failures")),
                (f"{len(eta)} levels", len(eta) > 1),
                ("burner flames colder with less flux", colder),
                ("sources fall with the level", falling),
            ],
            note,
        )

    return judge


def adiabatic_slice(status, out, err):
    import numpy as np  # noqa: PLC0415

    hl, dl = table(WORK / H2_TABLE / "table.json")
    ha, da = table(WORK / f"{H2_TABLE}_adiabatic" / "table.json")
    same = np.array_equal(dl[:, :, :, :, :, 0, :], da[:, :, :, :, :, 0, :])
    ends = hl["progress_burnt"] == ha["progress_burnt"] and hl["progress_unburnt"] == ha["progress_unburnt"]
    return verdict(
        [("exit status", status == 0), ("eta = 0 slice bit for bit", same), ("C_u and C_b alike", ends)],
        f"{da.size} values of the adiabatic table, the eta = 0 slice of the levels "
        + ("identical" if same else f"differs by up to {np.abs(dl[..., 0, :] - da[..., 0, :]).max():.3e}"),
    )


def molar_mass(species):
    """kg/mol of a species name such as NH3, N2O or HONO."""
    if species.upper() in ("AR", "HE"):
        return ATOMS[species.capitalize()] * 1e-3
    w = 0.0
    for atom, count in re.findall(r"([A-Z][a-z]?)(\d*)", species):
        w += ATOMS[atom] * (int(count) if count else 1)
    return w * 1e-3


def outlet_cells(folder):
    """The cells of the last column before the outlet: a dict of arrays of
    the fields, with `area` the cells' face area on the outlet."""
    import h5py  # noqa: PLC0415
    import numpy as np  # noqa: PLC0415

    with h5py.File(folder / "fields.vtkhdf", "r") as f:
        g = f["VTKHDF/internal"]
        pts, conn, off = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
        cells = [pts[conn[a:b]] for a, b in zip(off[:-1], off[1:])]
        x = np.array([c[:, 0].mean() for c in cells])
        last = np.abs(x - x.max()) < 1e-12
        out = {k: g["CellData"][k][:][last] for k in g["CellData"] if g["CellData"][k].ndim == 1}
    out["area"] = np.array([np.ptp(c[:, 1]) * np.ptp(c[:, 2]) for c, keep in zip(cells, last) if keep])
    out["y"] = np.array([c[:, 1].mean() for c, keep in zip(cells, last) if keep])
    return out


def outflow(folder, mass_flow):
    """The deficit carried out through the outlet (W) from the cells next
    to it, and their mass flow against the boundary's (relative)."""
    c = outlet_cells(folder)
    flux = c["density"] * c["velocity_x"] * c["area"]
    return float((flux * c["enthalpy_deficit"]).sum()), float(flux.sum() / mass_flow - 1.0), c


def ledger(log):
    """The last first-law block's terms by name (W)."""
    block = log[log.rfind("Energy balance, first law") :]
    return {
        name.strip(): float(value)
        for name, value in re.findall(r"\*\s{5}(\S[^*]*?)\s{2,}(-?[0-9.]+E[+-][0-9]+) W", block)
    }


def cooled(name, nitric=False):
    """The judge of a cooled slot flame in WORK/name."""

    def judge(status, out, err):
        folder = WORK / name
        log = (folder / "flow.log").read_text(errors="replace")
        result = json.loads((folder / "flow.json").read_text())
        solve = result["solves"][0]
        xmax = next(b["mass_flow"] for b in solve["boundaries"] if b["name"] == "xmax")
        e = ledger(log)
        walls = -(e["ymax conduction"] + e["lip conduction"])
        inlets = e.get("pilot conduction", 0.0) - e.get("xmin conduction", 0.0)
        expected = walls + inlets
        psi_out, line_mass, cells = outflow(folder, xmax)
        table_walls = float(re.findall(r"heat loss: walls (-?[0-9.]+e[+-]?[0-9]+) W", log)[-1])
        beyond = int(re.findall(r"(\d+) cells beyond the last level", log)[-1])
        reaction, held = e["reaction heat release"], e["held cells"]
        temps = cells["temperature"]
        hot = int(temps.argmax())
        wall_t = float(temps[int(cells["y"].argmax())])
        flamelet_t = float(temps[hot])
        problems = [str(p)[:100] for p in result["failures"] + result["warnings"]]
        problems = [p for p in problems if not any(c in p for c in EXPECTED)]
        elements = {k: float(v) for k, v in re.findall(r"element (H|O|N)\s+inflow [^(]*\((-?[0-9.]+e[+-]?[0-9]+) of the inflow\)", log)}
        note = (
            f"deficit out {psi_out:.4f} W against walls {walls:.4f} + inlets {inlets:+.4f} W "
            f"({psi_out / expected - 1.0:+.2%}); table walls {table_walls:.4f} W; held {held:.3f} W "
            f"({held / reaction:+.1%} of {reaction:.3f} W, shown); outlet T {flamelet_t:.0f} K, at the wall "
            f"{wall_t:.0f} K; {beyond} cells beyond the last level; elements "
            + ", ".join(f"{k} {abs(v):.0e}" for k, v in sorted(elements.items()))
        )
        if nitric:
            # NO in ppm by volume, dry, at the hottest cell of the outlet:
            # X = Y W/W_k with the mixture's W = rho R T/p
            w = cells["density"][hot] * 8.314462618 * temps[hot] / (101325.0 + cells["pressure"][hot])
            x_no = cells["nitric_oxide"][hot] * w / molar_mass("NO")
            x_h2o = cells["Y_H2O"][hot] * w / molar_mass("H2O")
            note += f"; NO at the outlet {x_no / (1.0 - x_h2o) * 1e6:.0f} ppm dry (shown)"
        return verdict(
            [
                ("exit status", status == 0),
                ("failures or warnings", not problems),
                (f"deficit out within {FIRST_LAW:.0%} of walls and inlets", abs(psi_out / expected - 1.0) <= FIRST_LAW),
                (f"table wall heat within {WALL:.0e} of the ledger", abs(table_walls / walls - 1.0) <= WALL),
                (f"cooled gas {COOLED:.0f} K below the flame", flamelet_t - wall_t >= COOLED),
                ("outlet cells carry the outlet mass flow within 1e-3", abs(line_mass) <= 1e-3),
            ]
            + ([("no extra warning", True)] if not problems else [(problems[0], False)]),
            note,
        )

    return judge


def same_read(status, out, err):
    a = [r for r in (WORK / "read_adiabatic" / "line_outlet.csv").read_text().splitlines() if not r.startswith("#")]
    b = [r for r in (WORK / "read_levels" / "line_outlet.csv").read_text().splitlines() if not r.startswith("#")]
    return verdict(
        [("exit status", status == 0), ("outlet lines identical", a == b and len(a) > 2)],
        f"{len(a) - 1} points of the outlet line after 30 iterations "
        + ("identical" if a == b else "differ"),
    )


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
            print("\n".join(text[:200] for text in lines[-15:]))
            print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send these lines; the whole logs are the files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


def flow(case, out, tab, *overrides):
    command = [FOEHN, "flow", str(case), "--out", str(WORK / out), "--set", f"chemistry.table={WORK / tab / 'table.json'}"]
    for o in overrides:
        command += ["--set", o]
    return command


def without(case, key, out):
    """A copy of a case file in WORK without the line that sets `key`."""
    text = (REPO / case).read_text()
    kept = [r for r in text.splitlines() if not r.strip().startswith(f"{key} =")]
    path = WORK / out
    path.write_text("\n".join(kept) + "\n")
    return path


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
        "Flamelet heat-loss and ammonia check (reacting flows, stages F1, F2). "
        f"Logs and results: {shown(WORK)}/. About 40 minutes after the build.\n"
    )
    chem = f"{CASES}/chemistry"
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "tests: heat-loss levels",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "heat_loss"],
            tests(2),
        )
        step(
            "tests: case checks",
            ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "chemistry_cases_are_checked"],
            tests(1),
        )
        step(
            "ammonia flamelet",
            [FOEHN, "--json", "chemistry", "flamelet", f"{chem}/flamelet_ammonia_air_konnov.toml", "--csv", str(WORK / "flamelet_ammonia" / "flamelet.csv")],
            flamelet("ammonia"),
        )
        step(
            "ammonia-hydrogen flamelet",
            [FOEHN, "--json", "chemistry", "flamelet", f"{chem}/flamelet_ammonia_hydrogen_air_konnov.toml", "--csv", str(WORK / "flamelet_blend" / "flamelet.csv")],
            flamelet("blend"),
        )
        step(
            "hydrogen table, heat loss",
            [FOEHN, "--json", "chemistry", "table", f"{chem}/{H2_TABLE}.toml", "--output", str(WORK / H2_TABLE / "table.json")],
            levels_table(H2_TABLE),
        )
        plain = without(f"{chem}/{H2_TABLE}.toml", "heat_loss", f"{H2_TABLE}_adiabatic.toml")
        step(
            "hydrogen table, adiabatic",
            [FOEHN, "--json", "chemistry", "table", str(plain), "--output", str(WORK / f"{H2_TABLE}_adiabatic" / "table.json")],
            adiabatic_slice,
        )
        step(
            "hydrogen slot flame, cooled wall",
            flow(f"{CASES}/flow/{H2_SLOT}.toml", H2_SLOT, H2_TABLE),
            cooled(H2_SLOT),
        )
        unread = without(f"{CASES}/flow/{H2_SLOT}.toml", "enthalpy_deficit", f"{H2_SLOT}_adiabatic.toml")
        short = ("solver.max_iterations=30",)
        step(
            "adiabatic read, both tables",
            ["sh", "-c", " ".join(
                [f"'{a}'" for a in flow(unread, "read_adiabatic", f"{H2_TABLE}_adiabatic", *short)]
                + ["&&"]
                + [f"'{a}'" for a in flow(unread, "read_levels", H2_TABLE, *short)]
            )],
            same_read,
        )
        step(
            "ammonia-hydrogen table",
            [FOEHN, "--json", "chemistry", "table", f"{chem}/{NH3_TABLE}.toml", "--output", str(WORK / NH3_TABLE / "table.json")],
            levels_table(NH3_TABLE),
        )
        step(
            "ammonia-hydrogen slot flame",
            flow(f"{CASES}/flow/{NH3_SLOT}.toml", NH3_SLOT, NH3_TABLE),
            cooled(NH3_SLOT, nitric=True),
        )
        speeds = WORK / "speeds.json"
        if (WORK / "speed_ammonia.json").is_file() and (WORK / "speed_blend.json").is_file():
            speeds.write_text(json.dumps({
                "ammonia": json.loads((WORK / "speed_ammonia.json").read_text()),
                "blend": json.loads((WORK / "speed_blend.json").read_text()),
            }))
        step(
            "pictures",
            [sys.executable, "-m", "tools.plot.flamelet_heat_loss", str(WORK / "pictures"),
             str(WORK / NH3_TABLE / "table.json"), str(WORK / NH3_SLOT)] + ([str(speeds)] if speeds.is_file() else []),
            pictures(["flamelet_heat_loss_levels.png", "slot_flame_ammonia_hydrogen_cooled.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
