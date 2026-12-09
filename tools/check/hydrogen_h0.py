"""One command that checks the hydrogen chemistry base (reacting flows,
stage H0: the Lund mechanisms konnov-h2 and konnov-nh3 with PLOG rates,
mixture-averaged diffusion with the thermal diffusion of H and H2, the
consumption speed with the fuel left in the burnt gas) on this machine.

    python3 tools/check/hydrogen_h0.py

It builds foehn, runs the tests of the feature (the PLOG rates and the
mixture-averaged coefficients in the kernels, the mechanisms, Jacobians,
equilibria and reactors in the flow crate, the species module), the two
reactor cases, the stoichiometric hydrogen-air flame against its measured
speed, the methane flame of gallery 298 (the flame speed changed its
definition), the lean hydrogen flame and the pictures of the gallery entry,
and prints one line per step: PASS or FAIL and the numbers that matter.
The whole output of a step is kept in target/hydrogen-h0-check/NN-step.log,
the results of the cases and the pictures below the same folder. The last
line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3 and cargo; the picture step also needs
`pip install matplotlib h5py numpy`. `--profile ci` takes the build profile
of the CI in place of the release build. `--only WORDS` runs the build and
then only the steps whose name contains one of the words (separated by
commas), for example `--only flame` after a failure.

The numbers are judged against the measured flame speed (2.11 +- 0.11 m/s,
the band of the case), the Gibbs equilibrium of the reactors (their own
`[reactor.check]`), the conservation of the elements and the bands of the
tests, never against stored results.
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
WORK = TARGET / "hydrogen-h0-check"
CASES = "examples/cases"

results = []
only = []  # with --only: words, one of which the name of a step must contain
FOEHN = ""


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


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def reactor(status, out, err):
    """A reactor case checks itself (`[reactor.check]`): the end state at the
    Gibbs equilibrium, the element drift and the ignition band."""
    text = out + err
    ignition = re.search(r"ignition delay ([0-9.e+-]+) s", text)
    end = re.search(r"T end ([0-9.]+) K, equilibrium ([0-9.]+) K, difference ([0-9.e+-]+) K", text)
    drift = re.search(r"element drift ([0-9.e+-]+)", text)
    ok = status == 0 and "checks passed" in text and end is not None
    note = (
        f"ignition {float(ignition.group(1)) * 1e3:.3f} ms, T_eq {float(end.group(2)):.1f} K, "
        f"T_end - T_eq {float(end.group(3)):.1e} K, element drift {float(drift.group(1)):.1e}"
        if ignition and end and drift
        else last_line(text)
    )
    return ok, note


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


def main():
    global FOEHN
    profile = "release"
    known = {"--profile": 1, "--only": 1}
    words = sys.argv[1:]
    while words:
        if words[0] not in known or len(words) <= known[words[0]]:
            print(__doc__)
            sys.exit(0 if words[0] in ("-h", "--help") else 2)
        words = words[1 + known[words[0]] :]
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK / "reactors").mkdir(exist_ok=True)
    print(
        f"Hydrogen chemistry base check (reacting flows, stage H0). Logs and results: {shown(WORK)}/. "
        "About fifteen minutes after the build.\n"
    )
    test = ["cargo", "test"] + cargo
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step(
            "kernel tests: PLOG, diffusion",
            test + ["-p", "foehncraft-kernels", "--lib", "--", "diffusion_tests", "pressure_dependent"],
            tests(5),
        )
        step("chemistry tests", test + ["-p", "foehncraft-flow", "--lib", "chemistry::tests"], tests(10))
        step("species tests", test + ["-p", "foehncraft-flow", "--lib", "species::"], tests(8))
        for name, label in [
            ("reactor_hydrogen_air_konnov", "reactor, hydrogen-air"),
            ("reactor_ammonia_hydrogen_air_konnov", "reactor, ammonia-hydrogen, 10 atm"),
        ]:
            step(
                label,
                [FOEHN, "chemistry", "reactor", str(REPO / CASES / "chemistry" / f"{name}.toml")],
                reactor,
                cwd=WORK / "reactors",
            )
        # the measured speed of stoichiometric H2-air (FFCM-2 target fls_H2_1_5): 2.11 +- 0.11 m/s
        step("hydrogen-air flame, phi 1.0", *flame("flame_hydrogen_air_konnov", (2.00, 2.22)))
        # the methane flame of gallery 298 with its band: the speed now takes off the burnt-side fuel;
        # its C and H accounts close to about 1e-7 of the inflow (Lewis number 1, no clipping)
        step("methane-air flame, 4 steps", *flame("flame_methane_air_jl4", (0.38, 0.48), element_limit=1e-6))
        step("hydrogen-air flame, phi 0.5", *flame("flame_hydrogen_air_lean_konnov", None))
        step(
            "pictures",
            [
                sys.executable, "-m", "tools.plot.hydrogen_flames", str(WORK / "pictures"),
                str(WORK / "flame_hydrogen_air_konnov"), str(WORK / "flame_hydrogen_air_lean_konnov"),
            ],
            pictures(["hydrogen_flame_structure.png", "hydrogen_flame_speed.png"]),
        )
    finish()


if __name__ == "__main__":
    main()
