"""One command that checks the turbulence–nucleation interaction of the fog
(fog track C7, D488: a presumed β-PDF of the two-stream mixture fraction)
on this machine.

    python3 tools/check/fog_turbulence_pdf.py

It builds foehn, checks the formatting, runs the kernel tests of the
β-PDF (ln Γ, the incomplete β-function against its closed forms, the
quadrature's mass, mean and variance, a sharp peak against a fine
integral), the unit tests of the fog step (the points of the PDF on the
adiabatic mixing line of the streams, the PDF nucleating on the flank of
the mixing line and less at its peak, and the C5/C6 tests) and the fog
tests of the flow crate (the turbulent duct with an algebraic and a
transported variance, the reader's refusals, and the C2-C6 tests), runs
the humid plume of gallery 390d at the cell mean and with the β-PDF
(gallery 407y) and draws their comparison, and checks the verification
grades and the changelog. It prints one line per step: PASS or FAIL and
the numbers that matter. The whole output of a step is kept in
target/fog-turbulence-pdf-check/NN-step.log, the runs and pictures below
the same folder. The last line says whether every step passed; the exit
status is 0 only then. It writes only below target/.

The pictures need `pip install matplotlib h5py numpy`. `--only WORDS`
runs the build and then only the steps whose name contains one of the
words (separated by commas), for example `--only tests`; `--fast` leaves
out the two plume runs and the picture (they take several minutes each).

The numbers are judged against the bands of the tests and the physics of
the cases (the peak of the mixing line, closed books, the band of 390d),
never against stored results.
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
WORK = TARGET / "fog-turbulence-pdf-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASES = "examples/cases/flow"

results = []
only = []
skip = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if any(word in name.lower() for word in skip):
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


def t_max(run_dir):
    """The highest gas temperature of the run's last fields (result.json)."""

    def find(node):
        if isinstance(node, dict):
            if node.get("name") == "temperature" and "max" in node:
                return node["max"]
            node = list(node.values())
        if isinstance(node, list):
            for item in node:
                found = find(item)
                if found is not None:
                    return found
        return None

    found = find(json.load(open(run_dir / "result.json")))
    if found is None:
        raise ValueError("result.json has no temperature")
    return found


#: the hot stream of the plume (90 °C); latent heat may not lift the gas
#: above it (growth averaged over the PDF did, by up to 36 K)
HOT_STREAM = 363.15


def plume(name, pdf):
    """The humid plume of 390d: homogeneous fog where the mixing line
    passes S ≈ 8, the books closed to the band of 390d (5e-5), no gas
    hotter than the hot stream; with the cell mean at most 1e10 droplets
    in the domain (the band of 390d). With the β-PDF the mixing layer
    integrates over the PDF, whose mean saturation stays on the mixing
    line (below its peak of about 8, so below 10), and its flanks keep
    nucleating to the end of the run (the cell mean stops after the
    first steps), at most 1e14 droplets."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err)
        d = WORK / name
        h = fog_history(d)
        smax = max(h["max_saturation"])
        nuc = sum(n * 1e-3 for n in h["nucleated_s"])
        liquid = h["liquid_kg"][-1]
        fl = first_law(d)
        tm = t_max(d)
        checks = [
            ("homogeneous nucleation", max(h["nucleated_s"]) > 0.0),
            ("fog liquid", liquid > 0.0),
            ("first law below 5e-5", abs(fl) < 5e-5),
            ("no gas above the hot stream", tm < HOT_STREAM + 0.5),
        ]
        note = f"S max {smax:.2f}, {nuc:.3g} nucleated, {h['number'][-1]:.3g} droplets, {liquid * 1e6:.3g} mg liquid, T max {tm:.2f} K, first law {fl:.1e}"
        if pdf:
            cells = max(h["pdf_cells"])
            spdf = max(h["max_pdf_saturation"])
            n = len(h["nucleated_s"])
            late = sum(h["nucleated_s"][n - n // 10 :]) / max(n // 10, 1)
            checks += [
                ("cells on the PDF", cells > 100),
                ("PDF saturation below 10", 1.0 < spdf < 10.0),
                ("nucleating in the last tenth", late > 0.0),
                ("at most 1e14 droplets", max(h["number"]) < 1e14),
            ]
            note += f", {cells:.0f} cells on the PDF, PDF S max {spdf:.2f}, {late:.2g} nucleated/s at the end"
        else:
            checks.append(("at most 1e10 droplets", max(h["number"]) < 1e10))
        missed = [n for n, ok in checks if not ok]
        return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))

    return judge


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    if "--fast" in sys.argv:
        skip.extend(["plume", "picture"])
    WORK.mkdir(parents=True, exist_ok=True)
    print("Fog: the turbulence-nucleation interaction, a beta-PDF of the mixture fraction (fog track C7)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step(
        "kernel tests of the beta-PDF",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "--", "beta_pdf::"],
        tests(5),
    )
    step(
        "unit tests of the fog step",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "--", "fog::"],
        tests(8),
    )
    step(
        "fog tests of the flow crate",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow2", "--", "fog::"],
        tests(9),
    )
    step(
        "humid plume, cell mean (390d)",
        [FOEHN, "flow", f"{CASES}/fog_humid_plume.toml", "--out", str(WORK / "fog_humid_plume")],
        plume("fog_humid_plume", False),
    )
    step(
        "humid plume, beta-PDF (407y)",
        [FOEHN, "flow", f"{CASES}/fog_pdf_plume.toml", "--out", str(WORK / "fog_pdf_plume")],
        plume("fog_pdf_plume", True),
    )
    step(
        "picture 407y",
        [
            sys.executable, "-m", "tools.plot.fog_turbulence_pdf", str(WORK / "pictures"),
            str(WORK / "fog_humid_plume"), str(WORK / "fog_pdf_plume"),
        ],
        exit_ok("fog_pdf_plume.png"),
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
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only or skip else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
