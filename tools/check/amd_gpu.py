"""One command that checks the AMD GPU backend (L16, crate foehncraft-hip)
on this machine. It needs no AMD GPU and no ROCm: the HIP runtime is loaded
at run time, so here the checks cover what can be built and tested without one.

    python3 tools/check/amd_gpu.py

Prints one line per step (PASS or FAIL, counts, seconds) and ends with
`ALL N STEPS PASSED` or the failed steps. The whole output of a step is kept in
target/amd-gpu-check/NN-step.log. Exit status 0 only when every step passed.
`--only WORDS` runs the steps whose name contains one of the comma-separated
words (the first step, the checkout, always runs). Writes only below target/.

Needs cargo, a nightly toolchain with rust-src for the AMD kernels
(`rustup toolchain install nightly --component rust-src`) and Python 3.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "amd-gpu-check"
FAMILIES = ["gfx90a", "gfx942", "gfx950", "gfx10-3-generic", "gfx11-generic", "gfx12-generic"]
CRATES = ["foehncraft-hip", "foehncraft-fv", "foehncraft-flow", "foehncraft-radiation", "foehncraft-bench"]

results = []
only = []


def step(name, command, judge):
    if only and results and not any(w in name.lower() for w in only):
        return
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    seconds = time.time() - start
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(f"$ {' '.join(command)}\n[exit {done.returncode}]\n--- stdout\n{done.stdout}\n--- stderr\n{done.stderr}\n")
    try:
        passed, note = judge(done.returncode, done.stdout, done.stderr)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{'PASS' if passed else 'FAIL'}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)


def last(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def plain(ok_note):
    return lambda status, out, err: (status == 0, ok_note if status == 0 else last(err or out))


def tests(status, out, err, hip=False):
    passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
    return status == 0 and failed == 0 and (passed > 0 or hip), f"{passed} passed, {failed} failed"


def objects(status, out, err):
    found = [f for f in FAMILIES if (TARGET / f"amdgcn-amd-amdhsa/release/foehncraft_amdgpu_kernels.{f}.hsaco").exists()]
    return status == 0 and len(found) == len(FAMILIES), f"{len(found)} of {len(FAMILIES)} code objects"


def backends(status, out, err):
    missing = [b for b in ("hip-reference", "hip-rust") if b not in out]
    return status == 0 and not missing, "hip-reference, hip-rust registered" if not missing else f"missing: {', '.join(missing)}"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    args = sys.argv[1:]
    if "--only" in args:
        only.extend(w.strip().lower() for w in args[args.index("--only") + 1].split(","))
    head = lambda s, o, e: (s == 0 and bool(o.strip()), o.strip()[:40])
    step("checkout", ["git", "log", "--oneline", "-1"], head)
    step("build foehn with hip", ["cargo", "build", "-p", "foehncraft-cli", "--features", "hip"], plain("foehn built"))
    for crate in CRATES:
        # the HIP crate has no unit tests (they need a GPU): it must only compile and run clean
        step(f"tests {crate}", ["cargo", "test", "-p", crate],
             lambda s, o, e, h=crate == "foehncraft-hip": tests(s, o, e, h))
    step("hip backends registered", [str(TARGET / "debug/foehn"), "info"], backends)
    step("AMD kernels (6 families)", [sys.executable, "gpu/ptx-kernels/build.py", "--amd"], objects)
    step("R10 reproducibility (LLVM IR)", [sys.executable, "-m", "tools.check.kernels", "--amd"], plain("no contraction, fast math or denormal flush"))
    failed = [n for n, ok in results if not ok]
    print(f"ALL {len(results)} STEPS PASSED" if not failed else f"{len(failed)} of {len(results)} STEPS FAILED: {', '.join(failed)}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
