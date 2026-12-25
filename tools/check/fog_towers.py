"""One command that checks the fog of cooling towers against photographs (fog
track C12, D570) on this machine.

    python3 tools/check/fog_towers.py

It builds foehn, checks the formatting, runs the unit test of the cooling of
rising gas against g/c_p, makes the two meshes, and computes the plumes of
the towers of Lünen (1972) and Gardanne (1975) and three variants of Lünen:
without the cooling of rising air, without droplets in the exit air, and on
a finer mesh. The end and the top of the visible plume are judged against
the photographs in EPRI CS-1683 (1981); nothing is fitted. Then it draws the
pictures and checks the verification grades and the changelog.

It prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/fog-towers-check/NN-step.log, the
meshes, runs and pictures below the same folder. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/ and the two git-ignored meshes in examples/meshes/.

The runs take about RUNTIME on 4 cores; the numbers and the pictures need
`pip install matplotlib h5py numpy`. `--only WORDS` runs the build and then
only the steps whose name contains one of the words (separated by commas),
for example `--only gardanne`.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "fog-towers-check"
FOEHN = str(TARGET / "ci" / "foehn")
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
    except (KeyError, IndexError, TypeError, ValueError, OSError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<30} {note}  [{seconds:.0f} s]{tail}", flush=True)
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


def fog_history(run_dir):
    rows = [line for line in open(run_dir / "fog.csv") if not line.startswith("#")]
    head = rows[0].strip().split(",")
    vals = [[float(v) for v in line.split(",")] for line in rows[1:]]
    return {h: [r[i] for r in vals] for i, h in enumerate(head)}


def first_law(run_dir):
    """The relative first law of the whole run (flow.md)."""
    for line in open(run_dir / "flow.md"):
        if line.startswith("| relative (-) |"):
            return float(line.split("|")[2])
    raise ValueError("flow.md has no first law")


def judged(checks, note):
    missed = [n for n, ok in checks if not ok]
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def tower(folder, name, end_band, top_band):
    """The visible plume against the photographs: end and top of the
    computed one over the observed ones, within the given bands."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        from tools.plot.fog_towers import extent, observed, side

        d = WORK / folder
        x, z, f = side(str(d), name)
        (end, top), (far, high) = extent(x, z, f["largest"]), observed(name)
        fl = first_law(d)
        checks = [
            ("end of the plume", end_band[0] < end / far < end_band[1]),
            ("top of the plume", top_band[0] < top / high < top_band[1]),
            ("first law below 1e-2", abs(fl) < 1e-2),
        ]
        return judged(checks, f"visible to {end:.0f} m (seen {far}), top {top:.0f} m (seen {high}), first law {fl:.1e}")

    return judge


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    print("Fog of cooling towers against photographs (fog track C12)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    cargo = ["cargo", "test", "--locked", "--profile", "ci", "-p"]
    step("variable density tests", [*cargo, "foehncraft-flow", "--test", "flow", "--", "variable_density::"], tests(TESTS))

    def flow(name, folder, *settings):
        extra = [w for s in settings for w in ("--set", s)]
        return [FOEHN, "flow", f"{CASES}/fog_tower_{name}.toml", "--out", str(WORK / folder), *extra]

    for name in ("luenen", "gardanne"):
        step(f"mesh of {name}", [sys.executable, "examples/meshes/cooling_tower.py", name, f"examples/meshes/cooling_tower_{name}.su2"], exit_ok("written"))
VARIANTS
    step(
        "pictures",
        [sys.executable, "-m", "tools.plot.fog_towers", str(WORK / "pictures"), str(WORK / "luenen"), str(WORK / "gardanne")],
        exit_ok("fog_towers.png, fog_towers_visible.png"),
    )
    step("verification grades", [sys.executable, "-m", "tools.release.verification_status", "--check"], exit_ok("grades.json matches features.toml"))
    step("changelog fragments", [sys.executable, "-m", "tools.release.changelog", "--print"], exit_ok("fragments parse"))
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
