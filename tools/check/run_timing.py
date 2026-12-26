"""One command that checks the run time diagnosis and the faster CPU
multigrid on this machine.

    python3 tools/check/run_timing.py [--profile ci] [--only WORD ...]

It builds foehn, runs a small duct and prints one line per step: PASS or
FAIL and the numbers that matter. The logs are in target/run-timing-check/.
The last line says whether every step passed; the exit status is 0 only
then. About 2 minutes on 4 cores after the build.

    build             foehn and the tests compile
    solver tests      parallel transposes and matrix products bit for bit,
                      the findings, the slow iteration, the SIMPLEC cause
    cell order        the slow case names the random cell order and the
                      setting that helps
    fixed             with the two settings nothing stands out, and an
                      iteration is faster
    threads           residuals on 1 thread and on all, bit for bit
    slow iteration    a run that is stopped for 4 s in its middle names that
                      iteration (Linux and macOS)
"""

import argparse
import csv
import json
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "run-timing-check"
CASE = "examples/cases/flow/duct_run_timing.toml"
FIXES = ["mesh.renumber=rcm", "solver.amg_rebuild=5"]

results = []


def step(name, action):
    start = time.time()
    try:
        ok, note = action()
    except (OSError, KeyError, ValueError, IndexError, subprocess.SubprocessError) as e:
        ok, note = False, f"{type(e).__name__}: {e}"
    results.append((name, ok))
    if not ok:
        note += f" (logs in {WORK})"
    print(f"{'PASS' if ok else 'FAIL'}  {name:16s} {note}  [{time.time() - start:.0f} s]", flush=True)


def command(name, args):
    done = subprocess.run([str(a) for a in args], cwd=REPO, capture_output=True, text=True, check=False)
    (WORK / f"{name}.log").write_text(done.stdout + done.stderr, encoding="utf-8")
    return done


def rows(name):
    text = (WORK / name / "timing.csv").read_text(encoding="utf-8").splitlines()
    return list(csv.DictReader(line for line in text if not line.startswith("#")))


def median(name):
    walls = sorted(float(r["wall"]) for r in rows(name)[2:])
    return walls[len(walls) // 2]


def flow(foehn, name, *sets, threads=None):
    args = [foehn, "flow", CASE, "--out", WORK / name]
    for s in sets:
        args += ["--set", s]
    if threads:
        args += ["--threads", threads]
    done = command(name, args)
    if done.returncode != 0:
        raise ValueError(f"{name}: exit code {done.returncode}")
    return json.loads((WORK / name / "timing.json").read_text(encoding="utf-8"))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--profile", default="release", help="cargo profile (default release)")
    p.add_argument("--only", nargs="+", metavar="WORD", help="only the steps whose name holds one of the words")
    a = p.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = TARGET / a.profile / ("foehn.exe" if os.name == "nt" else "foehn")

    def build():
        done = command("build", ["cargo", "build", "--locked", "--profile", a.profile, "-p", "foehncraft-cli"])
        return done.returncode == 0, "foehn is built" if done.returncode == 0 else "cargo build failed"

    def tests():
        passed = failed = 0
        for crate, targets, words in [
            ("foehncraft-core", ["--lib"], ["sqrt_is_correctly_rounded"]),
            ("foehncraft-kernels", ["--lib"], ["a_slice_at_once"]),
            ("foehncraft-fv", ["--lib"], ["amg::csr"]),
            ("foehncraft-flow", ["--lib", "--test", "flow"], ["run_timing", "the_clock_of_a_run"]),
        ]:
            done = command(f"tests-{crate}", ["cargo", "test", "--locked", "--profile", a.profile, "-p", crate, *targets, "--", *words])
            for m in re.finditer(r"(\d+) passed; (\d+) failed", done.stdout):
                passed, failed = passed + int(m[1]), failed + int(m[2])
            failed += done.returncode != 0 and failed == 0
        return passed >= 9 and failed == 0, f"{passed} passed, {failed} failed"

    def order():
        t = flow(foehn, "slow")
        found = {f["id"]: f["fix"] for f in t["findings"]}
        ok = t["wall"] < 10 or found.get("cell-order") == ["mesh.renumber=rcm"]
        return ok, f"{t['count']} iterations, {median('slow'):.2f} s each, findings: {', '.join(found) or 'none (run too short)'}"

    def fixed():
        t = flow(foehn, "fast", *FIXES)
        found = [f["id"] for f in t["findings"] if f["id"] in ("cell-order", "multigrid-setup")]
        slow, fast = median("slow"), median("fast")
        return not found and fast < slow, f"{fast:.2f} s an iteration instead of {slow:.2f} s ({slow / fast:.1f} times faster)"

    def threads():
        sets = ["mesh.generate.cells=[64,24,24]"]
        flow(foehn, "threads-1", *sets, threads=1)
        flow(foehn, "threads-all", *sets)
        one, every = ((WORK / n / "residuals.csv").read_bytes() for n in ("threads-1", "threads-all"))
        return one == every, f"{len(one.splitlines())} lines are {'the same' if one == every else 'different'}"

    def pause():
        if os.name == "nt":
            return True, "not run on Windows (no stop signal)"
        out = WORK / "paused"
        args = [foehn, "flow", CASE, "--out", out, "--set", "solver.log_every=1", "--set", "solver.tolerance=1e-9",
                "--set", "solver.max_iterations=25", "--set", "mesh.generate.cells=[64,32,32]"]
        (out / "timing.csv").unlink(missing_ok=True)
        with open(WORK / "paused.log", "w", encoding="utf-8") as log:
            run = subprocess.Popen([str(x) for x in args], cwd=REPO, stdout=log, stderr=log)
            try:
                while run.poll() is None and not ((out / "timing.csv").exists() and len(rows("paused")) >= 10):
                    time.sleep(0.02)
                run.send_signal(signal.SIGSTOP)
                time.sleep(4)
            finally:
                run.send_signal(signal.SIGCONT)
            run.wait(timeout=120)
        log = (WORK / "paused.log").read_text(encoding="utf-8")
        m = re.search(r"RUN029: (iteration \d+ took [\d.]+ s instead of [\d.]+ s)", log)
        return m is not None, m[1] if m else "no message RUN029"

    steps = [("build", build), ("solver tests", tests), ("cell order", order), ("fixed", fixed),
             ("threads", threads), ("slow iteration", pause)]
    for name, action in steps:
        if not a.only or any(w in name for w in a.only):
            step(name, action)
    bad = [n for n, ok in results if not ok]
    if bad:
        print(f"{len(bad)} OF {len(results)} STEPS FAILED: {', '.join(bad)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
