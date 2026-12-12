"""One command that checks fog on condensation nuclei and the fog numerics
(fog track C5 and C6, D479) on this machine.

    python3 tools/check/fog_nuclei.py

It builds foehn, checks the formatting, runs the kernel tests of the
nucleation (κ-Köhler critical point, Fletcher's factor, the Kelvin size of
wetting insoluble particles, erf, the log-normal), the unit tests of the
fog step (the exact implicit sink, nuclei freed by falling droplets) and
the fog tests of the flow crate (the closed nuclei box with BDF1 and BDF2,
the homogeneous box, the handover, the readers), runs the nuclei plume of
gallery 407x and the two cases of gallery 390d and draws their pictures,
and checks the verification grades and the changelog. It prints one line
per step: PASS or FAIL and the numbers that matter. The whole output of a
step is kept in target/fog-nuclei-check/NN-step.log, the runs and pictures
below the same folder. The last line says whether every step passed; the
exit status is 0 only then. It writes only below target/.

The pictures need `pip install matplotlib h5py numpy`. `--only WORDS`
runs the build and then only the steps whose name contains one of the
words (separated by commas), for example `--only plume`.

The numbers are judged against the bands of the tests and the physics of
the cases (the mixing line, no homogeneous nucleation below S = 2, closed
books), never against stored results.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "fog-nuclei-check"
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


def nuclei_plume(status, out, err):
    """The plume of 407x: S up to about 1.9 (the mixing line), no
    homogeneous nucleation, fog on the nuclei, the books closed."""
    if status != 0:
        return False, last_line(err)
    d = WORK / "fog_nuclei_plume"
    h = fog_history(d)
    smax = max(h["max_saturation"])
    act = sum(a * 1e-3 for a in h["activated_s"])
    number, liquid = h["number"][-1], h["liquid_kg"][-1]
    fl = first_law(d)
    checks = [
        ("S on the mixing line 1.7 to 2.1", 1.7 < smax < 2.1),
        ("no homogeneous nucleation", max(h["nucleated_s"]) == 0.0),
        ("nuclei activated", act > 1e3),
        ("droplets in the domain", number > 1e3),
        ("fog liquid", liquid > 0.0),
        ("first law below 1e-5", abs(fl) < 1e-5),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"S max {smax:.2f}, {act:.3g} nuclei activated, {number:.3g} droplets, "
        f"{liquid * 1e6:.2f} mg liquid, first law {fl:.1e}"
    )
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def homogeneous(name, law, most):
    """A case of 390d: homogeneous fog where the mixing line passes S ≈ 4,
    books closed to `law` (the band of 390d), at most `most` droplets in
    the domain at any time (the duct of 390d holds about 3e12; a broken
    liquid authority made 1e16)."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err)
        d = WORK / name
        h = fog_history(d)
        smax = max(h["max_saturation"])
        nuc = max(h["nucleated_s"])
        liquid = h["liquid_kg"][-1]
        fl = first_law(d)
        checks = [
            ("homogeneous nucleation", nuc > 0.0),
            ("fog liquid", liquid > 0.0),
            (f"first law below {law:.0e}", abs(fl) < law),
            (f"at most {most:.0e} droplets", max(h["number"]) < most),
        ]
        missed = [n for n, ok in checks if not ok]
        note = f"S max {smax:.2f}, {h['number'][-1]:.3g} droplets, {liquid * 1e6:.3g} mg liquid, first law {fl:.1e}"
        return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))

    return judge


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    print("Fog on condensation nuclei and fog numerics (fog track C5, C6)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step(
        "kernel tests of nucleation",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "--", "nucleation::"],
        tests(14),
    )
    step(
        "unit tests of the fog step",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "--", "fog::"],
        tests(6),
    )
    step(
        "fog tests of the flow crate",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow2", "--", "fog::"],
        tests(7),
    )
    step(
        "nuclei plume (407x)",
        [FOEHN, "flow", f"{CASES}/fog_nuclei_plume.toml", "--out", str(WORK / "fog_nuclei_plume")],
        nuclei_plume,
    )
    step(
        "humid plume (390d)",
        [FOEHN, "flow", f"{CASES}/fog_humid_plume.toml", "--out", str(WORK / "fog_humid_plume")],
        homogeneous("fog_humid_plume", 5e-5, 1e10),
    )
    step(
        "quench duct (390d)",
        [FOEHN, "flow", f"{CASES}/fog_quench_duct.toml", "--out", str(WORK / "fog_quench_duct")],
        homogeneous("fog_quench_duct", 2e-4, 1e13),
    )
    step(
        "picture 407x",
        [sys.executable, "-m", "tools.plot.fog_nuclei", str(WORK / "pictures"), str(WORK / "fog_nuclei_plume")],
        exit_ok(f"{(WORK / 'pictures' / 'fog_nuclei_plume.png').relative_to(REPO) if WORK.is_relative_to(REPO) else 'fog_nuclei_plume.png'}"),
    )
    step(
        "pictures 390d",
        [
            sys.executable, "-m", "tools.plot.fog_fields", str(WORK / "pictures"),
            str(WORK / "fog_humid_plume"), str(WORK / "fog_quench_duct"),
        ],
        exit_ok("fog_humid_plume.png, fog_quench_duct.png"),
    )
    step(
        "verification grades",
        [sys.executable, "-m", "tools.release.verification_status", "--check"],
        exit_ok("grades.json matches features.toml"),
    )
    step(
        "changelog fragments",
        [sys.executable, "-m", "tools.release.changelog", "--print"],
        exit_ok("fragments parse"),
    )
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
