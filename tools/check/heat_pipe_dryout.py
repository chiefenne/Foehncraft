"""One command that checks stage HP7 of the heat pipes (step 31): a wick
that dries out, on this machine.

    python3 tools/check/heat_pipe_dryout.py

It builds foehn, checks the formatting and the lints of the files of HP7,
runs the heat pipe tests (crates/foehncraft-flow/tests/heat_pipe.rs) and
checks that docs/interfaces.md lists the heat pipe diagnostic codes as
diag.rs has them. Then it runs the tilted pipe below its capillary limit
with and without dry-out (the same result: the wick stays full), the
dry-out case heat_pipe_flat_3d_dryout.toml (60 degrees with the chips up,
100 µm pores) with dry-out and with a wet wick, and judges the dry share,
the saturation, the heat balance, the hotter evaporator, the wetness of
the faces against the Brooks-Corey curve by hand from `phase_<name>.csv`
and the `saturation` field of fields.vtkhdf; then a short tilt sweep, the
same case with another permeability floor, the two pictures of gallery
396h and the documentation checks. One line per step: PASS or FAIL and the
numbers that matter. The whole output of a step is kept in
target/heat-pipe-dryout-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only dry,floor`.
`--profile NAME` builds with another cargo profile (default `ci`).
"""

import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "heat-pipe-dryout-check"
CASES = "examples/cases/flow"

results = []
only = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


FILES = (
    "crates/foehncraft-flow/src/phase.rs",
    "crates/foehncraft-flow/src/porous.rs",
    "crates/foehncraft-flow/src/case.rs",
    "crates/foehncraft-flow/src/logblocks.rs",
    "crates/foehncraft-flow/src/diag.rs",
    "crates/foehncraft-flow/tests/heat_pipe.rs",
)


CODES = ("CHT004", "CHT005", "CHT006", "REG006", "POR002")


def doc_rows():
    """The rows of the heat pipe codes in docs/interfaces.md match diag.rs
    (the crate test checks every code, also those of other stages)."""
    src = (REPO / "crates/foehncraft-flow/src/diag.rs").read_text()
    doc = (REPO / "docs/interfaces.md").read_text()
    missing = []
    for code in CODES:
        m = re.search(r'= "' + code + r'", (Error|Warning), "((?:[^"\\]|\\.)*)";', src)
        if not m:
            missing.append(code + " (not in diag.rs)")
            continue
        title = m.group(2).replace('\\"', '"')
        if f"| `{code}` | {m.group(1).lower()} | {title} |" not in doc:
            missing.append(code)
    return not missing, ("rows of " + ", ".join(CODES) + " match diag.rs") if not missing else (
        "missing or stale: " + ", ".join(missing))


def flow_lints(status, out, err):
    """clippy: no error, and no warning in the files of HP7."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of HP7"
    return not here, note if not here else f"{len(here)} warnings, the first {here[0].strip()}"


def solve(name):
    return json.loads((WORK / name / "result.json").read_text())["solves"][0]


def judged(checks, note):
    missed = [n for n, ok in checks if not ok]
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


CASE = f"{CASES}/heat_pipe_flat_3d_dryout.toml"
TILTED = f"{CASES}/heat_pipe_flat_3d_tilted.toml"
WET = "interfaces.wick-surface.phase_change.dry_out=false"
SWEEP = (0, 30, 45)
LAMBDA = 2.0


def gravity(angle):
    a = math.radians(angle)
    return [9.81 * math.sin(a), -9.81 * math.cos(a), 0.0]


def result(name):
    return json.loads((WORK / name / "result.json").read_text())


def warnings(name):
    return {w["code"]: w["message"] for w in result(name).get("diagnostics", []) if w.get("severity") == "warning"}


def faces(name):
    path = WORK / name / "phase_wick-surface.csv"
    with path.open() as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def unchanged(status, out, err):
    """Below the capillary limit the wick stays full: the same result with
    and without dry-out."""
    if status != 0:
        return False, last_line(err)
    a, b = solve("below"), solve("below_wet")
    ha, hb = a["heat_pipe"][0], b["heat_pipe"][0]
    pa = a["phase_change"][0]
    keys = ("evaporator_temperature", "condenser_temperature", "thermal_resistance", "heat_rejected")
    worst = max(abs(ha[k] / hb[k] - 1) for k in keys)
    checks = [("dry share 0", pa["dry_fraction"] == 0.0), ("saturation 1", pa["saturation_min"] == 1.0),
              ("same result", worst < 1e-9), ("converged", a["converged"] and b["converged"])]
    return judged(checks, f"dry share {pa['dry_fraction']}, saturation {pa['saturation_min']}, "
                          f"largest difference to the wet wick {worst:.1e}")


def dried(status, out, err):
    """60 degrees, 100 µm pores: the CPU end drains, the load still leaves
    as latent heat."""
    if status != 0:
        return False, last_line(err)
    s = solve("dry")
    h, p = s["heat_pipe"][0], s["phase_change"][0]
    w = warnings("dry")
    checks = [("converged", s["converged"]), ("dry share 15-35 %", 0.15 < p["dry_fraction"] < 0.35),
              ("saturation below 0.1", p["saturation_min"] < 0.1),
              ("heat balance", abs(h["heat_rejected"] / h["heat_load"] - 1) < 1e-3),
              ("latent", h["latent_share"] > 0.99), ("CHT005 drains", "drains" in w.get("CHT005", ""))]
    return judged(checks, f"{100 * p['dry_fraction']:.1f} % dry, saturation down to {p['saturation_min']:.3f}, "
                          f"evaporator {h['evaporator_temperature'] - 273.15:.1f} C, R_th {h['thermal_resistance']:.2f} K/W, "
                          f"{s['iterations']} iterations")


def kept_wet(status, out, err):
    """The same case with a wet wick: CHT005 says it assumes a wet wick; the
    evaporator is far cooler, the condenser the same."""
    if status != 0:
        return False, last_line(err)
    d, wt = solve("dry"), solve("wet")
    hd, hw = d["heat_pipe"][0], wt["heat_pipe"][0]
    rise = hd["evaporator_temperature"] - hw["evaporator_temperature"]
    cond = abs(hd["condenser_temperature"] - hw["condenser_temperature"])
    checks = [("converged", wt["converged"]), ("no dry-out output", "dry_fraction" not in wt["phase_change"][0]),
              ("CHT005 wet wick", "wet wick" in warnings("wet").get("CHT005", "")),
              ("evaporator > 10 K hotter with dry-out", rise > 10.0), ("condenser within 0.5 K", cond < 0.5),
              ("R_th doubled", hd["thermal_resistance"] > 2 * hw["thermal_resistance"])]
    return judged(checks, f"wet evaporator {hw['evaporator_temperature'] - 273.15:.1f} C (dry-out +{rise:.1f} K), "
                          f"condenser differs {cond:.2f} K, R_th {hw['thermal_resistance']:.3f} K/W")


def brooks_corey(status, out, err):
    """The wetness of each face against s_e = (2σ/r / p_c)^λ by hand from the
    capillary pressure of the face (λ = 2), where the liquid is mobile."""
    p = solve("dry")["phase_change"][0]
    entry = p["capillary_limit"]
    rows = [(float(r["capillary"]), float(r["wetness"])) for r in faces("dry")]
    full = [w for pc, w in rows if pc < 0.9 * entry]
    mid = [(w, (entry / pc) ** LAMBDA) for pc, w in rows if 0.2 < w < 0.95]
    worst = max(abs(w / bc - 1) for w, bc in mid)
    checks = [("full below 0.9 p_e", min(full) == 1.0), ("faces on the curve", len(mid) > 20),
              ("within 1 %", worst < 0.01)]
    return judged(checks, f"{len(full)} faces below the entry pressure all wet, {len(mid)} faces on the curve "
                          f"within {100 * worst:.2f} % (p_e = {entry:.0f} Pa)")


def field(status, out, err):
    """The `saturation` cell field of fields.vtkhdf: NaN outside the wick,
    its lowest value the reported saturation_min."""
    if status != 0:
        return False, last_line(err)
    import h5py
    with h5py.File(WORK / "dry" / "fields.vtkhdf", "r") as f:
        data = f["VTKHDF/internal/CellData"]
        if "saturation" not in data:
            return False, f"no saturation field; fields: {sorted(data.keys())}"
        s = [float(x) for x in data["saturation"][:]]
    inside = [x for x in s if not math.isnan(x)]
    p = solve("dry")["phase_change"][0]
    checks = [("NaN outside", len(inside) < len(s)), ("min = saturation_min", abs(min(inside) - p["saturation_min"]) < 1e-9),
              ("max 1", max(inside) <= 1.0 + 1e-12)]
    return judged(checks, f"{len(inside)} wick cells of {len(s)}, saturation {min(inside):.3f} to {max(inside):.3f}")


def sweep(status, out, err):
    if status != 0:
        return False, last_line(err)
    rows = []
    for a in SWEEP:
        s = solve(f"tilt_{a}")
        rows.append((a, s["phase_change"][0]["dry_fraction"], s["heat_pipe"][0]["evaporator_temperature"], s["converged"]))
    rising = all(b[1] > a[1] for a, b in zip(rows[1:], rows[2:]))
    checks = [("flat stays wet", rows[0][1] == 0.0), ("dry share rises", rising), ("converged", all(r[3] for r in rows))]
    return judged(checks, ", ".join(f"{a}°: {100 * d:.1f} % dry, {t - 273.15:.1f} C" for a, d, t, _ in rows))


def floor(status, out, err):
    """The permeability floor 1e-3 instead of 1e-4: the dry share stays, the
    evaporator temperature moves by a few kelvin."""
    if status != 0:
        return False, last_line(err)
    a, b = solve("dry"), solve("floor")
    da, db = a["phase_change"][0]["dry_fraction"], b["phase_change"][0]["dry_fraction"]
    ta, tb = a["heat_pipe"][0]["evaporator_temperature"], b["heat_pipe"][0]["evaporator_temperature"]
    checks = [("dry share within 0.5 %", abs(da - db) < 0.005), ("evaporator within 5 K", abs(ta - tb) < 5.0),
              ("converged", b["converged"])]
    return judged(checks, f"floor 1e-3: {100 * db:.1f} % dry, evaporator {tb - 273.15:.1f} C "
                          f"(1e-4: {100 * da:.1f} %, {ta - 273.15:.1f} C)")


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    foehn = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    print("A heat pipe wick that dries out (step 31, stage HP7)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step("lints of the flow crate", ["cargo", "clippy", "-p", "foehncraft-flow", "--all-targets", "--locked"], flow_lints)
    step(
        "heat pipe tests",
        ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow", "--", "heat_pipe::"],
        tests(11),
    )
    step("diagnostic codes documented", ["true"], lambda st, o, e: doc_rows())
    step("below the limit nothing changes", ["sh", "-c", f"{foehn} flow {TILTED} --out {WORK / 'below'} && "
                                            f"{foehn} flow {TILTED} --out {WORK / 'below_wet'} --set {WET}"], unchanged)
    step("dry-out at 60 degrees", [foehn, "flow", CASE, "--out", str(WORK / "dry")], dried)
    step("the same with a wet wick", [foehn, "flow", CASE, "--out", str(WORK / "wet"), "--set", WET], kept_wet)
    step("wetness on the Brooks-Corey curve", ["true"], brooks_corey)
    step("saturation field", ["true"], field)
    sweep_cmd = ["sh", "-c", " && ".join(
        f"{foehn} flow {CASE} --out {WORK / f'tilt_{a}'} --set 'gravity.vector={gravity(a)}'" for a in SWEEP)]
    step("tilt sweep", sweep_cmd, sweep)
    step("permeability floor 1e-3", [foehn, "flow", CASE, "--out", str(WORK / "floor"), "--set",
                                     "interfaces.wick-surface.phase_change.permeability_floor=1e-3"], floor)
    step(
        "pictures of gallery 396h",
        [sys.executable, "-m", "tools.plot.heat_pipe_dryout", str(WORK / "pictures"), str(WORK / "wet"), str(WORK / "dry")]
        + [str(WORK / f"tilt_{a}") for a in SWEEP] + [str(WORK / "dry")],
        lambda st, o, e: (st == 0 and (WORK / "pictures" / "heat_pipe_dryout_tilt.png").exists(),
                          "heat_pipe_dryout.png, heat_pipe_dryout_tilt.png" if st == 0 else last_line(e)),
    )
    step("case sets", [sys.executable, "-m", "tools.check.ci_cases", "--check"], exit_ok("every flow case is in a CI set"))
    step("verification grades", [sys.executable, "-m", "tools.release.verification_status", "--check"],
         exit_ok("grades.json matches features.toml"))
    step("changelog fragments", [sys.executable, "-m", "tools.release.changelog", "--print"], exit_ok("fragments parse"))
    step("image sizes", [sys.executable, "-m", "tools.docs.images", "--check"], exit_ok("images carry their size"))
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
