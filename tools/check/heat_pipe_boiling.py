"""One command that checks stage HP8 of the heat pipes (step 31): the
boiling limit, on this machine.

    python3 tools/check/heat_pipe_boiling.py

It builds foehn, checks the formatting and the lints of the files of HP8,
runs the heat pipe tests (crates/foehncraft-flow/tests/heat_pipe.rs) and
checks that docs/interfaces.md lists the heat pipe diagnostic codes as
diag.rs has them. Then it runs the flat 3D pipe with the nuclei of a
smooth wall and the case heat_pipe_flat_3d_boiling.toml (10 µm nuclei),
and recomputes by hand what decides the boiling limit: 2σ/r_n with the
surface tension of water (IAPWS 1994), the nucleation superheat
T_sat(p_l + 2σ/r_n) − T₀ with the saturation line of IAPWS-IF97, and the
limit as the load times the ratio of the two superheats; then a sweep
over the nucleation radius, the dried pipe of gallery 396h (only the wet
wick counts), the picture of gallery 396i and the documentation checks.
One line per step: PASS or FAIL and the numbers that matter. The whole
output of a step is kept in target/heat-pipe-boiling-check/NN-step.log.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only smooth,sweep`.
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
WORK = TARGET / "heat-pipe-boiling-check"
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
    "crates/foehncraft-flow/src/logblocks.rs",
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
    """clippy: no error, and no warning in the files of HP8."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of HP8"
    return not here, note if not here else f"{len(here)} warnings, the first {here[0].strip()}"


def solve(name):
    return json.loads((WORK / name / "result.json").read_text())["solves"][0]


def judged(checks, note):
    missed = [n for n, ok in checks if not ok]
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


# IAPWS-IF97 region 4: the saturation line of water
N4 = (0.11670521452767e4, -0.72421316598389e6, -0.17073846940092e2, 0.12020824702470e5,
      -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6,
      -0.23855557567849, 0.65017534844798e3)


def p_sat(t):
    n = N4
    th = t + n[8] / (t - n[9])
    a, b, c = th * th + n[0] * th + n[1], n[2] * th * th + n[3] * th + n[4], n[5] * th * th + n[6] * th + n[7]
    return (2 * c / (-b + math.sqrt(b * b - 4 * a * c))) ** 4 * 1e6


def t_sat(p):
    n = N4
    be = (p / 1e6) ** 0.25
    e, f, g = be * be + n[2] * be + n[5], n[0] * be * be + n[3] * be + n[6], n[1] * be * be + n[4] * be + n[7]
    d = 2 * g / (-f - math.sqrt(f * f - 4 * e * g))
    return (n[9] + d - math.sqrt((n[9] + d) ** 2 - 4 * (n[8] + n[9] * d))) / 2


def sigma(t):
    """Surface tension of water, IAPWS 1994 (N/m)."""
    tau = 1 - t / 647.096
    return 235.8e-3 * tau ** 1.256 * (1 - 0.625 * tau)


BASE = f"{CASES}/heat_pipe_flat_3d.toml"
CASE = f"{CASES}/heat_pipe_flat_3d_boiling.toml"
DRY = f"{CASES}/heat_pipe_flat_3d_dryout.toml"
RADIUS = "interfaces.wick-surface.phase_change.nucleation_radius"
SWEEP = (1e-7, 1e-6, 3e-5)


def warnings(name):
    r = json.loads((WORK / name / "result.json").read_text())
    return {w["code"]: w["message"] for w in r.get("diagnostics", []) if w.get("severity") == "warning"}


def by_hand(h, rn):
    """The deviations of the reported boiling numbers from the hand values."""
    b = h["boiling"]
    t0 = b["wall_temperature"] - b["wall_superheat"]
    dp = abs(b["nucleation_pressure"] / (2 * sigma(t0) / rn) - 1)
    dt = abs(t_sat(b["liquid_pressure"] + b["nucleation_pressure"]) - t0 - b["nucleation_superheat"])
    dq = abs(h["limits"]["boiling"] / (h["heat_load"] * b["nucleation_superheat"] / b["wall_superheat"]) - 1)
    use = (p_sat(b["wall_temperature"]) - b["liquid_pressure"]) / b["nucleation_pressure"]
    return dp, dt, dq, use


def smooth(status, out, err):
    """The default nuclei (0.254 µm): far from boiling, decided under the GPU."""
    if status != 0:
        return False, last_line(err)
    h = solve("smooth")["heat_pipe"][0]
    b = h["boiling"]
    dp, dt, dq, use = by_hand(h, 2.54e-7)
    checks = [("2 sigma/r_n by hand", dp < 1e-9), ("nucleation superheat by IF97", dt < 1e-6),
              ("limit = load x ratio", dq < 1e-12), ("use at the face <= largest", use <= h["nucleation_use"] * (1 + 1e-6)),
              ("under the GPU", 0.035 < b["at"][0] < 0.050), ("on the wall of the powder", abs(b["at"][1] - 2.5e-4) < 1e-9),
              ("capillary limits", h["limiting"] == "capillary"), ("100-400 W", 100 < h["limits"]["boiling"] < 400)]
    return judged(checks, f"limit {h['limits']['boiling']:.1f} W: wall {b['wall_superheat']:.2f} K of "
                          f"{b['nucleation_superheat']:.2f} K (IF97 off by {dt:.1e} K), 2σ/r_n {b['nucleation_pressure']:.4g} Pa, "
                          f"at x = {1e3 * b['at'][0]:.2f} mm")


def boiling(status, out, err):
    """10 µm nuclei: bubbles grow at 20 W; the same wall superheat."""
    if status != 0:
        return False, last_line(err)
    h, h0 = solve("boiling")["heat_pipe"][0], solve("smooth")["heat_pipe"][0]
    b = h["boiling"]
    dp, dt, dq, _ = by_hand(h, 10e-6)
    w = warnings("boiling")
    checks = [("by hand", dp < 1e-9 and dt < 1e-6 and dq < 1e-12), ("below the load", h["limits"]["boiling"] < h["heat_load"]),
              ("limiting boiling", h["limiting"] == "boiling"), ("CHT006 boiling", "boiling" in w.get("CHT006", "")),
              ("same wall superheat", abs(b["wall_superheat"] - h0["boiling"]["wall_superheat"]) < 1e-9)]
    return judged(checks, f"limit {h['limits']['boiling']:.2f} W: wall {b['wall_superheat']:.2f} K of "
                          f"{b['nucleation_superheat']:.2f} K, nucleation use {h['nucleation_use']:.3f}")


def sweep(status, out, err):
    if status != 0:
        return False, last_line(err)
    rows = []
    for rn in SWEEP:
        h = solve(f"r_{rn:g}")["heat_pipe"][0]
        dp, dt, dq, _ = by_hand(h, rn)
        rows.append((rn, h["limits"]["boiling"], dp < 1e-9 and dt < 1e-6 and dq < 1e-12))
    falling = all(b[1] < a[1] for a, b in zip(rows, rows[1:]))
    checks = [("falls with the radius", falling), ("by hand", all(r[2] for r in rows))]
    return judged(checks, ", ".join(f"{rn * 1e6:g} µm: {q:.1f} W" for rn, q, _ in rows))


def dried(status, out, err):
    """The dried pipe of 396h: the boiling limit from the wet wick only."""
    if status != 0:
        return False, last_line(err)
    s = solve("dried")
    h = s["heat_pipe"][0]
    b = h["boiling"]
    dp, dt, dq, _ = by_hand(h, 2.54e-7)
    checks = [("converged", s["converged"]), ("by hand", dp < 1e-9 and dt < 1e-6 and dq < 1e-12),
              ("a finite limit", h["limits"]["boiling"] > 0)]
    return judged(checks, f"limit {h['limits']['boiling']:.1f} W at x = {1e3 * b['at'][0]:.2f} mm, "
                          f"{100 * s['phase_change'][0]['dry_fraction']:.1f} % of the wick surface dry")


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    foehn = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    print("The boiling limit of a heat pipe (step 31, stage HP8)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step("lints of the flow crate", ["cargo", "clippy", "-p", "foehncraft-flow", "--all-targets", "--locked"], flow_lints)
    step(
        "heat pipe tests",
        ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow", "--", "heat_pipe::"],
        tests(12),
    )
    step("diagnostic codes documented", ["true"], lambda st, o, e: doc_rows())
    step("smooth wall, 0.254 um nuclei", [foehn, "flow", BASE, "--out", str(WORK / "smooth")], smooth)
    step("10 um nuclei boil at 20 W", [foehn, "flow", CASE, "--out", str(WORK / "boiling")], boiling)
    sweep_cmd = ["sh", "-c", " && ".join(
        f"{foehn} flow {BASE} --out {WORK / f'r_{rn:g}'} --set {RADIUS}={rn:g}" for rn in SWEEP)]
    step("nucleation radius sweep", sweep_cmd, sweep)
    step("dried pipe, wet wick only", [foehn, "flow", DRY, "--out", str(WORK / "dried")], dried)
    step(
        "picture of gallery 396i",
        [sys.executable, "-m", "tools.plot.heat_pipe_boiling", str(WORK / "pictures"), str(WORK / "smooth"),
         str(WORK / "boiling")] + [str(WORK / f"r_{rn:g}") for rn in SWEEP],
        lambda st, o, e: (st == 0 and (WORK / "pictures" / "heat_pipe_boiling.png").exists(),
                          "heat_pipe_boiling.png" if st == 0 else last_line(e)),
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
