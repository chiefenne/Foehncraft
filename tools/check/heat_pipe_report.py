"""One command that checks stage HP4 of the heat pipes (step 31, D403): the
heat pipe report and the heat transport limits, on this machine.

    python3 tools/check/heat_pipe_report.py

It builds foehn, checks the formatting and the lints of the flow crate,
runs the heat pipe tests (crates/foehncraft-flow/tests/heat_pipe.rs) and
checks that docs/interfaces.md lists the heat pipe diagnostic codes as diag.rs has them, runs the
flat slab and the flat 3D pipe and judges their `heat_pipe` blocks against
hand calculations, sweeps the air temperature of the 3D pipe over three
values (the limits must rise with the operating temperature), draws the
two pictures of gallery 396f and runs the documentation checks. One line
per step: PASS or FAIL and the numbers that matter. The whole output of a
step is kept in target/heat-pipe-report-check/NN-step.log. The last line
says whether every step passed; the exit status is 0 only then. It writes
only below target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only slab,sweep`.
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
WORK = TARGET / "heat-pipe-report-check"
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
    """clippy: no error, and no warning in the files of HP4."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of HP4"
    return not here, note if not here else f"{len(here)} warnings, the first {here[0].strip()}"


def solve(name):
    return json.loads((WORK / name / "result.json").read_text())["solves"][0]


def judged(checks, note):
    missed = [n for n, ok in checks if not ok]
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


R_GAS = 8.31446261815324 / 0.01801528


def slab(status, out, err):
    """The flat slab at 1 W against hand calculations from the same run."""
    if status != 0:
        return False, last_line(err)
    s = solve("slab")
    p, h = s["phase_change"][0], s["heat_pipe"][0]
    e = next(x for x in s["scalars"] if x["name"] == "temperature")
    mean = {b["boundary"]: b["mean"] for b in e["boundaries"]}
    t0, p0, hfg = p["saturation_temperature"], p["saturation_pressure"], p["latent_heat"]
    rho = p0 / (R_GAS * t0)
    gamma = 1900.0 / (1900.0 - R_GAS)
    sonic = 1e-6 * rho * hfg * math.sqrt(gamma * R_GAS * t0 / (2 * (gamma + 1)))
    dt = mean["ymin"] - mean["condenser"]
    checks = [
        ("converged", s["converged"]),
        ("load 1 W", abs(h["heat_load"] - 1.0) < 1e-9),
        ("evaporator found", h["evaporator"] == ["ymin"] and h["condenser"] == ["condenser"]),
        ("R_th from the means", abs(h["thermal_resistance"] - dt) < 1e-9),
        ("L_eff 75 mm", abs(h["effective_length"] - 0.075) < 1e-9),
        ("A 1.8 mm2", abs(h["cross_section"] - 1.8e-6) < 1e-15),
        ("k_eq", abs(h["equivalent_conductivity"] / (0.075 / (1.8e-6 * dt)) - 1) < 1e-9),
        ("sonic by hand", abs(h["limits"]["sonic"] / sonic - 1) < 2e-3),
        ("capillary limiting", h["limiting"] == "capillary"),
    ]
    return judged(checks, (
        f"R_th {h['thermal_resistance']:.4f} K/W, k_eq {h['equivalent_conductivity']:.3g} W/(m K), "
        f"sonic {h['limits']['sonic']:.1f} W (hand {sonic:.1f}), capillary {h['limits']['capillary']:.3f} W"))


def box(status, out, err):
    """The flat 3D pipe at 20 W."""
    if status != 0:
        return False, last_line(err)
    s = solve("box3d")
    h = s["heat_pipe"][0]
    checks = [
        ("converged", s["converged"]),
        ("load 20 W", abs(h["heat_load"] - 20.0) < 1e-5),
        ("chips found", sorted(h["evaporator"]) == ["cpu", "gpu"]),
        ("latent", h["latent_share"] > 0.999),
        ("k_eq above copper", h["equivalent_conductivity"] > 5e3),
        ("capillary limiting", h["limiting"] == "capillary" and 0.15 < h["limit_use"] < 0.3),
        ("subsonic", 0.01 < h["vapour_mach"] < 0.2),
    ]
    return judged(checks, (
        f"R_th {h['thermal_resistance']:.3f} K/W, k_eq {h['equivalent_conductivity']:.3g}, "
        f"spread {h['uniformity']['wall_spread']:.1f} K, Mach {h['vapour_mach']:.3f}, "
        f"{h['limiting']} use {h['limit_use']:.3f}"))


SWEEP = (285, 315, 345)


def sweep(status, out, err):
    """The limits over the operating temperature: capillary, sonic and
    viscous limits rise with the saturation temperature."""
    if status != 0:
        return False, last_line(err)
    rows = []
    for t in SWEEP:
        s = solve(f"sweep_{t}")
        rows.append((s["phase_change"][0]["saturation_temperature"], s["heat_pipe"][0]["limits"]))
    rows.sort()
    rising = lambda k: all(b[1][k] > a[1][k] for a, b in zip(rows, rows[1:]))
    checks = [("saturation rises", rows[0][0] < rows[1][0] < rows[2][0])] + [
        (f"{k} rises", rising(k)) for k in ("capillary", "sonic", "viscous", "entrainment")]
    return judged(checks, "saturation " + ", ".join(f"{r[0] - 273.15:.0f} °C" for r in rows)
                  + "; sonic " + ", ".join(f"{r[1]['sonic']:.0f}" for r in rows) + " W")


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    foehn = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    print("Heat pipes HP4: the heat pipe report and the heat transport limits (D403)")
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
    step("flat slab report (gallery 396)", [foehn, "flow", f"{CASES}/heat_pipe_flat_slab.toml", "--out", str(WORK / "slab")], slab)
    step("flat 3D pipe report (396f)", [foehn, "flow", f"{CASES}/heat_pipe_flat_3d.toml", "--out", str(WORK / "box3d")], box)
    sweep_cmd = ["sh", "-c", " && ".join(
        f"{foehn} flow {CASES}/heat_pipe_flat_3d.toml --out {WORK / f'sweep_{t}'} "
        f"--set boundary.condenser.energy.ambient_temperature={t}.0" for t in SWEEP)]
    step("limits over the temperature", sweep_cmd, sweep)
    step(
        "pictures of gallery 396f",
        [sys.executable, "-m", "tools.plot.heat_pipe_report", str(WORK / "pictures"), str(WORK / "box3d")]
        + [str(WORK / f"sweep_{t}") for t in SWEEP],
        lambda st, o, e: (st == 0 and (WORK / "pictures" / "heat_pipe_limits_map.png").exists(),
                          "heat_pipe_report_3d.png, heat_pipe_limits_map.png" if st == 0 else last_line(e)),
    )
    step("case sets", [sys.executable, "-m", "tools.check.ci_cases", "--check"], exit_ok("every flow case is in a CI set"))
    step("verification grades", [sys.executable, "-m", "tools.release.verification_status", "--check"],
         exit_ok("grades.json matches features.toml"))
    step("changelog fragments", [sys.executable, "-m", "tools.release.changelog", "--print"], exit_ok("fragments parse"))
    step("image sizes", [sys.executable, "-m", "tools.docs.images", "--check"], exit_ok("images carry their size"))
    step("index tables", [sys.executable, "-m", "tools.docs.indexes"], exit_ok("tables can be generated"))
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
