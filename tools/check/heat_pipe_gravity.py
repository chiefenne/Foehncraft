"""One command that checks stage HP6 of the heat pipes (step 31): a heat
pipe against gravity, on this machine.

    python3 tools/check/heat_pipe_gravity.py

It builds foehn, checks the formatting and the lints of the files of HP6,
runs the heat pipe tests (crates/foehncraft-flow/tests/heat_pipe.rs) and
checks that docs/interfaces.md lists the heat pipe diagnostic codes as diag.rs has them, runs the
flat 3D pipe without gravity and tilted by 30 degrees with the chips up
(heat_pipe_flat_3d_tilted.toml) and judges the hydrostatic head against a
hand calculation from the face positions of `phase_<name>.csv`, the rise
of the capillary use by the head, and the capillary limit against the 1D
estimate Q (2σ/r - head) / Δp_friction; then a tilt sweep (the limit
falls with the tilt and follows the estimate), a coarse wick that cannot
lift the water (limit 0, CHT005), the two pictures of gallery 396g and
the documentation checks. One line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/heat-pipe-gravity-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only tilted,sweep`.
`--profile NAME` builds with another cargo profile (default `ci`).
"""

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
WORK = TARGET / "heat-pipe-gravity-check"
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
    "crates/foehncraft-flow/src/fluids.rs",
    "crates/foehncraft-flow/src/buoyancy.rs",
    "crates/foehncraft-flow/src/case.rs",
    "crates/foehncraft-flow/src/logblocks.rs",
    "crates/foehncraft-flow/tests/heat_pipe.rs",
)


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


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
    """clippy: no error, and no warning in the files of HP6."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of HP6"
    return not here, note if not here else f"{len(here)} warnings, the first {here[0].strip()}"


def solve(name):
    return json.loads((WORK / name / "result.json").read_text())["solves"][0]


def judged(checks, note):
    missed = [n for n, ok in checks if not ok]
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


# water at 330 K (the start of the case) and its vapour at 18.4 kPa
RHO_L = 984.7
R_GAS = 8.31446261815324 / 0.01801528


def gravity(angle):
    a = math.radians(angle)
    return [9.81 * math.sin(a), -9.81 * math.cos(a), 0.0]


def head_by_hand(name, g):
    """(ρ_l - ρ_v) times the range of g·x over the face centres."""
    s = solve(name)
    p = s["phase_change"][0]
    rows = [line for line in (WORK / name / f"phase_{p['interface']}.csv").read_text().splitlines()
            if line and not line.startswith("#")]
    head = rows[0].split(",")
    ix, iy, iz = head.index("x"), head.index("y"), head.index("z")
    gx = [sum(gi * float(r.split(",")[i]) for gi, i in zip(g, (ix, iy, iz))) for r in rows[1:]]
    rho_v = p["saturation_pressure"] / (R_GAS * p["saturation_temperature"])
    return (RHO_L - rho_v) * (max(gx) - min(gx))


def flat(status, out, err):
    if status != 0:
        return False, last_line(err)
    s = solve("flat")
    p, h = s["phase_change"][0], s["heat_pipe"][0]
    checks = [("converged", s["converged"]), ("no head", p["gravity_head"] == 0.0),
              ("capillary limiting", h["limiting"] == "capillary")]
    return judged(checks, f"capillary use {p['capillary_use']:.3f}, capillary limit {h['limits']['capillary']:.1f} W")


def estimate(angle):
    """The 1D capillary limit from the flat run: Q (2σ/r - ρ_l g L sin φ) / Δp_friction."""
    s = solve("flat")
    p, h = s["phase_change"][0], s["heat_pipe"][0]
    limit = p["capillary_limit"]
    length = 0.1786
    return h["heat_load"] * (limit - RHO_L * 9.81 * length * math.sin(math.radians(angle))) / (
        p["capillary_use"] * limit)


def tilted(status, out, err):
    if status != 0:
        return False, last_line(err)
    s, s0 = solve("tilted"), solve("flat")
    p, h = s["phase_change"][0], s["heat_pipe"][0]
    p0 = s0["phase_change"][0]
    hand = head_by_hand("tilted", gravity(30))
    added = (p["capillary_use"] - p0["capillary_use"]) * p["capillary_limit"]
    est = estimate(30)
    q = h["limits"]["capillary"]
    checks = [
        ("converged", s["converged"]),
        ("head by hand 1 %", abs(p["gravity_head"] / hand - 1) < 0.01),
        ("use rises by the head 5 %", abs(added / p["gravity_head"] - 1) < 0.05),
        ("limit on the 1D estimate 5 %", abs(q / est - 1) < 0.05),
        ("same operating point", abs(p["saturation_temperature"] - p0["saturation_temperature"]) < 0.05),
        ("same load", abs(p["heat"] / p0["heat"] - 1) < 1e-3),
    ]
    return judged(checks, (
        f"head {p['gravity_head']:.1f} Pa (hand {hand:.1f}), use {p0['capillary_use']:.3f} -> "
        f"{p['capillary_use']:.3f}, limit {q:.1f} W (1D {est:.1f})"))


SWEEP = (-30, 0, 60, 90)


def sweep(status, out, err):
    """The capillary limit falls with the tilt; chips up it follows the 1D
    estimate within 5 %, chips down it is above the flat limit."""
    if status != 0:
        return False, last_line(err)
    rows = []
    for a in SWEEP:
        h = solve(f"tilt_{a}")["heat_pipe"][0]
        rows.append((a, h["limits"]["capillary"], estimate(a)))
    falling = all(b[1] < a[1] for a, b in zip(rows, rows[1:]))
    checks = [("falls with the tilt", falling)] + [
        (f"{a}° on the 1D estimate", abs(q / e - 1) < 0.05) for a, q, e in rows if a >= 0]
    return judged(checks, ", ".join(f"{a}°: {q:.0f} W (1D {e:.0f})" for a, q, e in rows))


def coarse(status, out, err):
    """200 µm pores: 2σ/r = 660 Pa is below the head, the wick cannot lift
    the water: limit 0 and CHT005."""
    if status != 0:
        return False, last_line(err)
    s = json.loads((WORK / "coarse" / "result.json").read_text())
    h = s["solves"][0]["heat_pipe"][0]
    codes = {w["code"] for w in s.get("diagnostics", []) if w.get("severity") == "warning"}
    checks = [("limit 0", h["limits"]["capillary"] == 0.0), ("limit use null", h["limit_use"] is None),
              ("CHT005", "CHT005" in codes)]
    return judged(checks, f"capillary limit {h['limits']['capillary']} W, warnings {sorted(codes)}")


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    foehn = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    print("Heat pipe against gravity (step 31, stage HP6)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step("lints of the flow crate", ["cargo", "clippy", "-p", "foehncraft-flow", "--all-targets", "--locked"], flow_lints)
    step(
        "heat pipe tests",
        ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow", "--", "heat_pipe::"],
        tests(9),
    )
    step("diagnostic codes documented", ["true"], lambda st, o, e: doc_rows())
    tilted_case = f"{CASES}/heat_pipe_flat_3d_tilted.toml"
    step("flat 3D pipe, no gravity", [foehn, "flow", f"{CASES}/heat_pipe_flat_3d.toml", "--out", str(WORK / "flat")], flat)
    step("tilted 30 degrees, chips up", [foehn, "flow", tilted_case, "--out", str(WORK / "tilted")], tilted)
    sweep_cmd = ["sh", "-c", " && ".join(
        f"{foehn} flow {tilted_case} --out {WORK / f'tilt_{a}'} --set 'gravity.vector={gravity(a)}'" for a in SWEEP)]
    step("tilt sweep", sweep_cmd, sweep)
    step("coarse wick cannot lift", [foehn, "flow", tilted_case, "--out", str(WORK / "coarse"),
                                     "--set", "interfaces.wick-surface.phase_change.pore_radius=2e-4",
                                     "--set", "interfaces.wick-surface.phase_change.dry_out=false"], coarse)
    step(
        "pictures of gallery 396g",
        [sys.executable, "-m", "tools.plot.heat_pipe_tilt", str(WORK / "pictures")]
        + [str(WORK / f"tilt_{a}") for a in SWEEP] + [str(WORK / "tilted")],
        lambda st, o, e: (st == 0 and (WORK / "pictures" / "heat_pipe_tilt_limits.png").exists(),
                          "heat_pipe_tilt_capillary.png, heat_pipe_tilt_limits.png" if st == 0 else last_line(e)),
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
