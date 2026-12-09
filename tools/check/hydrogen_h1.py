"""One command that checks the laminar hydrogen flames of stage H1
(reacting flows): the planar lean hydrogen-air flame at phi = 0.4 and the
cellular flame that grows from it in two dimensions (the thermodiffusive
instability), with chemistry in every cell (konnov-h2) and mixture-averaged
diffusion with the thermal diffusion of H and H2.

    python3 tools/check/hydrogen_h1.py           # about 15 minutes after the build
    python3 tools/check/hydrogen_h1.py --full    # the whole 24 ms and the pictures, about an hour on 3 cores

It builds foehn, runs the planar flame (its burning speed with the cells and
the time step of the cellular flame), then the cellular flame: by default
its first 4 ms, with --full the whole case and the two pictures of the
gallery entry. It prints one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/hydrogen-h1-check/NN-step.log, the results below the same folder.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas).

Judged: the elements of the planar flame conserved to 1e-8 of their
inflow, those of a step of the cellular flame to 1e-3 of the element flow
(they scatter from 1e-6 to 4e-4 with the front), no warnings but the
count of the forced reactors that fell back to the reactor alone (CHM002,
up to 1e-4 of the cell steps), and the physics of the instability: the cellular front burns
faster than the planar flame of the same cells and time step (by at least
half), never against stored results.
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
WORK = TARGET / "hydrogen-h1-check"
CASES = "examples/cases"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""

# the cellular front over the planar flame of the same cells and time step:
# over the second half of the whole run, and over 2 to 4 ms (the cells have
# formed by 2 ms; the run of the gallery has 2.4 there)
CELLULAR_GAIN = 1.5
EARLY_GAIN = 1.5
# the element accounts of the planar flame close to about 4e-9 of the
# inflow with eight outer iterations per step. Those of a step of the
# cellular flame close to 1e-6 to 4e-4 of the element flow, varying with
# the front from step to step (6e-6 at 4 ms, 4e-4 at 24 ms): the species
# transport of the variable-density front carries a large continuity
# defect term, and the same scatter shows without chemistry; open item
ELEMENTS = 1e-8
CELL_ELEMENTS = 1e-3
# a forced reactor that fails takes the reactor alone in that step (CHM002):
# some 20 cells in the first 100 steps and 30 in all 600 (of 11.5 million
# cell steps); allowed up to 1e-4 of the cell steps, the count reported
CELLS = 160 * 120
FALLBACKS = 1e-4


def shown(path):
    """A path for a message: relative to the repository where it is inside."""
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(command, cwd=REPO):
    """Exit status, stdout, stderr and seconds of a command."""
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
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def built(status, out, err):
    if status == 0:
        return True, "foehn built"
    errors = [line.strip() for line in (err + out).splitlines() if "error" in line.lower()]
    return False, "the build failed" + (f": {errors[0][:120]}" if errors else "")


def elements(result):
    """The largest element imbalance of the last step relative to its inflow."""
    worst = 0.0
    for a in result["solves"][0]["balance"]["last"]["ledger"]:
        if str(a.get("quantity", "")).startswith("element") and a.get("relative") is not None:
            worst = max(worst, abs(a["relative"]))
    return worst


def flame(name, band, folder=None, settings=(), element_limit=1e-9):
    """A step that runs a flame case and judges its consumption speed (in
    `band`, None: reported only) and its element accounts (largest
    imbalance of the last step below `element_limit` of the inflow)."""
    out = WORK / (folder or name)

    def judged(status, stdout, stderr):
        result = json.loads((out / "flow.json").read_text())
        ch = result["solves"][0]["chemistry"]
        s = ch["flame_speed"]
        worst = elements(result)
        problems = [str(p)[:90] for p in result["failures"] + result["warnings"]]
        checks = [
            ("exit status", status == 0),
            ("warnings or failures", not problems),
            ("elements", worst < element_limit),
        ]
        if band is not None:
            checks.append((f"speed in [{band[0]}, {band[1]}] m/s", band[0] <= s <= band[1]))
        missed = [n for n, ok in checks if not ok]
        note = f"flame speed {s:.4f} m/s, elements {worst:.1e} of the inflow"
        if band is not None:
            note += f" (band {band[0]} to {band[1]})"
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    changes = [word for s in settings for word in ("--set", s)]
    return [FOEHN, "flow", f"{CASES}/flow/{name}.toml", "--out", str(out)] + changes, judged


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
            print("\n".join(line[:200] for line in lines[-15:]))
            print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send these lines; the whole logs are the files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


def speed_of(name):
    """The flame speed of a finished flame step (m/s)."""
    result = json.loads((WORK / name / "flow.json").read_text())
    return result["solves"][0]["chemistry"]["flame_speed"]


def cellular(least):
    """The cellular flame: elements, warnings, and its speed over the planar
    flame's at least `least`."""
    out = WORK / "flame_hydrogen_cellular_konnov"

    def judged(status, stdout, stderr):
        result = json.loads((out / "flow.json").read_text())
        s = result["solves"][0]["chemistry"]["flame_speed"]
        planar = speed_of("flame_hydrogen_air_phi04_konnov")
        worst = elements(result)
        # the forced reactors that fell back to the reactor alone (CHM002)
        fallbacks = 0
        for w in result["warnings"]:
            m = re.search(r"(\d+) times over the run", str(w.get("message", ""))) if w.get("code") == "CHM002" else None
            fallbacks += int(m.group(1)) if m else 0
        steps = round(result["solves"][0]["balance"]["run"]["step"])
        problems = [
            str(p)[:90]
            for p in result["failures"] + result["warnings"]
            if not (isinstance(p, dict) and p.get("code") == "CHM002")
        ]
        checks = [
            ("exit status", status == 0),
            ("warnings or failures", not problems),
            ("elements", worst < CELL_ELEMENTS),
            ("reactor fallbacks", fallbacks <= FALLBACKS * CELLS * steps),
            (f"speed at least {least:.2f} of the planar", s >= least * planar),
        ]
        missed = [n for n, ok in checks if not ok]
        note = (
            f"flame speed {s:.4f} m/s = {s / planar:.2f} of the planar, elements {worst:.1e} of the element flow, "
            f"{fallbacks} reactor fallbacks in {CELLS * steps / 1e6:.1f} M cell steps"
        )
        if missed:
            note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
        return not missed, note

    return judged


def main():
    global FOEHN
    profile = "release"
    known = {"--profile": 1, "--only": 1, "--full": 0}
    words = sys.argv[1:]
    while words:
        if words[0] not in known or len(words) <= known[words[0]]:
            print(__doc__)
            sys.exit(0 if words[0] in ("-h", "--help") else 2)
        words = words[1 + known[words[0]] :]
    full = "--full" in sys.argv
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
        f"Laminar hydrogen flames check (reacting flows, stage H1). Logs and results: {shown(WORK)}/. "
        + ("About an hour after the build.\n" if full else "About fifteen minutes after the build (--full: the whole run).\n")
    )
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        # the planar flame with the cells and the time step of the cellular one
        step("planar flame, phi 0.4", *flame("flame_hydrogen_air_phi04_konnov", None, element_limit=ELEMENTS))
        if full:
            command, _ = flame("flame_hydrogen_cellular_konnov", None, settings=["run.threads=3"])
            step("cellular flame, phi 0.4, 24 ms", command, cellular(CELLULAR_GAIN))
            step(
                "pictures",
                [
                    sys.executable, "-m", "tools.plot.hydrogen_cellular", str(WORK / "pictures"),
                    str(WORK / "flame_hydrogen_cellular_konnov"),
                    f"{speed_of('flame_hydrogen_air_phi04_konnov'):.5f}",
                ],
                pictures(["hydrogen_cellular_flame.png", "hydrogen_cellular_growth.png"]),
            )
        else:
            settings = ["time.steps=100", "output.fields_every=0", "chemistry.flame_speed.average_from=0.5"]
            command, _ = flame("flame_hydrogen_cellular_konnov", None, settings=settings)
            step("cellular flame, phi 0.4, 4 ms", command, cellular(EARLY_GAIN))
    finish()


if __name__ == "__main__":
    main()
