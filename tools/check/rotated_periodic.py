"""One command that checks the turned (rotational) periodic pairs (D29,
gallery 425).

    python3 tools/check/rotated_periodic.py [--profile ci] [--only WORDS]

It builds foehn and the tests, runs the matching tests of the mesh crate,
the periodic tests of the flow crate, the Taylor–Couette sector on three
meshes (judged against the exact solutions: velocity and scalar order in
1.8 to 2.6, finest velocity error below 4e-4), the rotating drum sector
that reaches the axis on three meshes (velocity order in 1.8 to 3.0,
finest error below 5e-5, gallery 426) and draws the picture
(needs `pip install matplotlib h5py numpy`). Prints one line per step:
PASS or FAIL, the step, the numbers and the seconds, and ends with
"ALL N STEPS PASSED". Logs and results: target/rotated-periodic-check/.
Exit status 0 only when every step passed.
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
WORK = TARGET / "rotated-periodic-check"
CASE = "examples/cases/flow/taylor_couette_sector.toml"
DRUM = "examples/cases/flow/rotating_drum_sector.toml"

profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "release"
only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
folder = "release" if profile == "release" else profile
results = []


def counts(out):
    p = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
    f = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
    return p, f


def step(name, command, judge):
    if only and results and not any(w in name for w in only):
        return True
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    secs = time.time() - start
    out = done.stdout + done.stderr
    log = WORK / f"{len(results) + 1:02d}-{re.sub(r'[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(out)
    ok, note = judge(done, out)
    results.append(ok)
    tail = "" if ok else f"   -> {log}"
    print(f"{'PASS' if ok else 'FAIL'}  {name:<34} {note:<52} [{secs:.0f} s]{tail}", flush=True)
    return ok


def built(done, _):
    return done.returncode == 0, "built" if done.returncode == 0 else "build failed"


def tests(least):
    def judge(done, out):
        p, f = counts(out)
        ok = done.returncode == 0 and f == 0 and p >= least
        return ok, f"{p} passed, {f} failed" + ("" if p >= least else f" (at least {least})")

    return judge


def sector(done, _):
    try:
        r = json.load(open(WORK / "sector" / "result.json"))
        ev = [s["errors"]["l2"] for s in r["solves"]]
        es = [next(x for x in s["scalars"] if x["name"] == "theta")["l2"] for s in r["solves"]]
    except (OSError, KeyError, StopIteration, ValueError) as e:
        return False, f"no result ({e})"
    import math

    ov = [math.log(ev[i] / ev[i + 1], 2) for i in range(len(ev) - 1)]
    os_ = [math.log(es[i] / es[i + 1], 2) for i in range(len(es) - 1)]
    ok = done.returncode == 0 and all(1.8 <= o <= 2.6 for o in ov + os_) and ev[-1] < 4e-4
    return ok, f"u {ev[-1]:.2e}, orders u {ov[0]:.2f} {ov[1]:.2f}, theta {os_[0]:.2f} {os_[1]:.2f}"


def drum(done, _):
    try:
        r = json.load(open(WORK / "drum" / "result.json"))
        ev = [s["errors"]["l2"] for s in r["solves"]]
    except (OSError, KeyError, ValueError) as e:
        return False, f"no result ({e})"
    import math

    ov = [math.log(ev[i] / ev[i + 1], 2) for i in range(len(ev) - 1)]
    ok = done.returncode == 0 and all(1.8 <= o <= 3.0 for o in ov) and ev[-1] < 5e-5
    return ok, f"u {ev[-1]:.2e}, orders u {ov[0]:.2f} {ov[1]:.2f}"


def picture(done, _):
    png = WORK / "periodic_sector.png"
    ok = done.returncode == 0 and png.exists()
    return ok, str(png.relative_to(REPO)) if ok else "no picture"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Turned periodic pairs check ({profile} build). Logs: {WORK}/\n")
    if not step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        print("\nFAILED: 1 of 1 steps (the build); nothing else ran")
        return 1
    mesh = ["cargo", "test"] + cargo + ["-p", "foehncraft-mesh", "--lib", "periodic::"]
    step("mesh: turned face matching", mesh, tests(8))
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "periodic::"]
    step("flow: periodic tests", flow, tests(9))
    foehn = TARGET / folder / ("foehn.exe" if os.name == "nt" else "foehn")
    run = [str(foehn), "flow", CASE, "--out", str(WORK / "sector"), "--set", "output.vtkhdf=true"]
    step("case: Taylor-Couette 45 deg sector", run, sector)
    run = [str(foehn), "flow", DRUM, "--out", str(WORK / "drum")]
    step("case: drum sector to the axis", run, drum)
    plot = [sys.executable, "-m", "tools.plot.periodic_sector", str(WORK / "sector"),
            str(WORK / "periodic_sector.png")]
    step("picture", plot, picture)
    n, ok = len(results), sum(results)
    print()
    print(f"ALL {n} STEPS PASSED" if ok == n else f"{n - ok} OF {n} STEPS FAILED")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
