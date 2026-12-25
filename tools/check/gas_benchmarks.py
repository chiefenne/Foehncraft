"""One command that checks the gas radiation models against the published
benchmark enclosures (RA4) on this machine.

    python3 tools/check/gas_benchmarks.py

It builds foehn, runs the tests of the enclosure solver (exact slabs, rays
against Monte Carlo, the diluted look-up, the published values, broken
inputs), runs the eight enclosures of examples/cases/radiation/enclosure_*
and draws the pictures of the gallery entry. Every case is judged by the
exact energy account, by Monte Carlo against the independent rays, and the
two-dimensional ones by the published narrow-band wall fluxes of Goutiere,
Liu & Charette (2000) with the bands of the tests. One line per step: PASS
or FAIL, the numbers and the seconds; logs, results and pictures below
target/gas-benchmarks-check/. The last line says whether every step passed;
the exit status is 0 only then. It writes only below target/. About ten
minutes on four cores.

Needs Python 3 and cargo; the picture step also needs `pip install
matplotlib numpy`. `--only WORDS` runs the build and the steps whose names
hold one of the words.
"""

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "gas-benchmarks-check"
FOEHN = TARGET / "ci" / "foehn"

# largest deviation of the wall fluxes from the published values
MIXTURE = {"WSGG Bordbar 2014": 0.13, "FSCK": 0.05, "SLW": 0.05, "FSCK 4 groups": 0.02}
CASES = {
    "2d_co2_uniform": {"FSCK": 0.05, "SLW": 0.05},
    "2d_co2_peak": {},
    "2d_h2o_uniform": {"FSCK": 0.03, "SLW": 0.03},
    "2d_h2o_peak": {},
    "2d_flame": MIXTURE,
    "3d_h2o_uniform": {},
    "3d_h2o_layered": {},
    "3d_flame": {},
}

results = []
only = []


def step(name, command, judge):
    """Run a command, let `judge(status, output)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return
    log = WORK / f"{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    start = time.time()
    done = subprocess.run([str(c) for c in command], cwd=REPO, capture_output=True, text=True, check=False)
    seconds = time.time() - start
    log.write_text(f"$ {' '.join(map(str, command))}\n[exit {done.returncode}]\n{done.stdout}\n{done.stderr}\n")
    try:
        passed, note = judge(done.returncode, done.stdout + done.stderr)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    tail = "" if passed else f"   -> {log}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<32} {note}  [{seconds:.0f} s]{tail}", flush=True)


def tests(status, out):
    passed = sum(int(n) for n in re.findall(r"(\d+) passed", out))
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out))
    return status == 0 and failed == 0 and passed > 0, f"{passed} passed, {failed} failed"


def enclosure(case, bands):
    def judge(status, out):
        if status != 0:
            return False, "the run failed"
        models = json.loads((WORK / case / "enclosure.json").read_text())["models"]
        probes = [(m["name"], p) for m in models for p in m["probes"]]
        worst = max(abs(p["value"] - p["monte_carlo"]) / p["error"] for _, p in probes)
        closed = all(m["closed"] for m in models)
        ok = closed and worst < 5.0
        notes = [f"{len(models)} models, account {'closed' if closed else 'OPEN'}",
                 f"Monte Carlo and rays within {worst:.1f} standard errors"]
        for name, band in bands.items():
            d = [p["deviation"] for m, p in probes if m == name and p["unit"] == "W/m²"]
            ok = ok and len(d) == 2 and all(abs(v) < band for v in d)
            notes.append(f"{name} {' '.join(f'{100 * v:+.1f}' for v in d)} % (band {100 * band:.0f})")
        return ok, "; ".join(notes)

    return judge


def main():
    args = sys.argv[1:]
    if args[:1] == ["--only"] and len(args) > 1:
        only.extend(word.lower() for word in args[1:])
    elif args:
        sys.exit(__doc__)
    WORK.mkdir(parents=True, exist_ok=True)
    cargo = ["cargo", "test", "--locked", "--profile", "ci", "--no-default-features", "-p"]
    step("build", ["cargo", "build", "--locked", "--profile", "ci", "--no-default-features", "-p", "foehncraft-cli"],
         lambda status, out: (status == 0, "foehn built" if status == 0 else "the build failed"))
    step("enclosure solver tests", [*cargo, "foehncraft-radiation", "--test", "enclosure"], tests)
    step("enclosure tool tests", [*cargo, "foehncraft-tools", "--lib", "enclosure"], tests)
    for case, bands in CASES.items():
        call = WORK / f"{case}.json"
        toml = REPO / "examples/cases/radiation" / f"enclosure_{case}.toml"
        call.write_text(json.dumps({"case": str(toml), "out": str(WORK / f"enclosure_{case}")}))
        step(f"case {case}", [FOEHN, "call", "radiation.enclosure", "--input", call], enclosure(f"enclosure_{case}", bands))
    step("pictures", [sys.executable, "-m", "tools.plot.enclosures", WORK, WORK / "figures"],
         lambda status, out: (status == 0, f"in {WORK / 'figures'}" if status == 0 else out.strip().splitlines()[-1][:110]))
    failed = [name for name, passed in results if not passed]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED")


if __name__ == "__main__":
    main()
