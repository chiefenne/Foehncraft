"""One command that checks the optics of the fog and the fog in the thermal
radiation (fog track C9, D489: a Lorenz-Mie table of water, the visibility,
droplets that absorb and scatter in the Monte Carlo radiation) on this
machine.

    python3 tools/check/fog_optics.py

It builds foehn, checks the formatting, runs the Mie tests (an independent
code, the Rayleigh limit, large spheres, the index of water), the
scattering tests of the radiation (the exact slab with isotropic
scattering, forward scattering, bitwise ranks, bitwise without particles,
the refusal of a device), the kernel tests of the radiation (the
Henyey-Greenstein directions, the bundle words), the unit tests of the
fog step (a monodisperse fog's optics, and the C5-C7 tests) and the fog
tests of the flow crate (a fog box beside a hot wall, the reader's
refusals, and the C2-C7 tests), runs the quench duct under a hot ceiling
with the fog in the radiation and transparent (gallery 407z), writes the
water table with the tool radiation.mie, draws the pictures, and checks
the verification grades and the changelog. It prints one line per step:
PASS or FAIL and the numbers that matter. The whole output of a step is
kept in target/fog-optics-check/NN-step.log, the runs and pictures below
the same folder. The last line says whether every step passed; the exit
status is 0 only then. It writes only below target/.

The pictures need `pip install matplotlib h5py numpy`. `--only WORDS`
runs the build and then only the steps whose name contains one of the
words (separated by commas), for example `--only tests`; `--fast` leaves
out the two duct runs and the picture (about 1.5 minutes each).

The numbers are judged against the bands of the tests and the physics
of the case (the Rayleigh and geometric limits of the table, a fog
absorbing between them, the floor shielded, closed books), never against
stored results.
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
WORK = TARGET / "fog-optics-check"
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


def radiation(run_dir):
    return json.load(open(run_dir / "result.json"))["solves"][0]["radiation"]


def wall(rad, name):
    return next(w["net"] for w in rad["walls"] if w["name"] == name)


def first_law(run_dir):
    """The relative first law of the whole run (flow.md)."""
    for line in open(run_dir / "flow.md"):
        if line.startswith("| relative (-) |"):
            return float(line.split("|")[2])
    raise ValueError("flow.md has no first law")


def duct(name, fog):
    """The quench duct under a ceiling at 200 °C. With the fog in the
    radiation: the record `radiation.fog` is there, the droplets absorb
    between the Rayleigh limit of submicron water (about 0.15 m² per gram,
    so at most about 2 1/m at 13 g/m³; the drifted moments without the
    liquid scaling gave 107 1/m) and nothing, the fog takes net power from
    the ceiling, the ledger closes. Transparent: no record, no power in
    the gas. Both: exit 0, the first law of the run below 1e-3."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err)
        d = WORK / name
        rad = radiation(d)
        fl = first_law(d)
        floor = wall(rad, "floor")
        checks = [("ledger closed", rad["ledger_closed"]), ("first law below 1e-3", abs(fl) < 1e-3)]
        note = f"floor {floor:.1f} W, ceiling {wall(rad, 'ymax'):.1f} W, gas {rad['gas']:.1f} W, first law {fl:.1e}"
        if fog:
            f = rad.get("fog")
            checks += [
                ("fog record", f is not None),
                ("absorption 0.1 to 5 1/m", f is not None and 0.1 < f["absorption_max"] < 5.0),
                ("fog takes power", rad["gas"] > 0.0),
                ("fog emits", f is not None and f["emitted"] > 0.0),
            ]
            if f is not None:
                note += f", kappa max {f['absorption_max']:.2f} 1/m, sigma max {f['scattering_max']:.1e} 1/m, g mean {f['asymmetry_mean']:.3f}"
        else:
            checks += [("no fog record", rad.get("fog") is None), ("transparent gas", rad["gas"] == 0.0)]
        missed = [n for n, ok in checks if not ok]
        return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))

    return judge


def shielded(status, out, err):
    """The fog shields the floor: it absorbs less with the fog in the
    radiation than with the fog transparent, by more than the noise of the
    bundles (the record's relative error, about 1 %)."""
    on, off = radiation(WORK / "fog_optics_duct"), radiation(WORK / "fog_optics_duct_off")
    a, b = wall(on, "floor"), wall(off, "floor")
    less = 1.0 - a / b
    return less > 0.03, f"floor {a:.1f} W with the fog, {b:.1f} W transparent: {100 * less:.1f} % less (band > 3 %)"


def mie_table(status, out, err):
    """The water table of the tool: the Rayleigh limit at small radii
    (Q_sca << Q_abs << 1, g near 0, no visible extinction), the geometric
    limit at large ones (green Q_ext near 2, Q_abs near 1 with its edge term (up to about 1.2), forward g)."""
    if status != 0:
        return False, last_line(err or out)
    table = json.load(open(WORK / "water_mie.json"))
    radii = table["radius"]
    i_small = min(range(len(radii)), key=lambda i: abs(radii[i] - 1e-8))
    i_large = min(range(len(radii)), key=lambda i: abs(radii[i] - 3e-5))
    t = min(range(len(table["temperature"])), key=lambda j: abs(table["temperature"][j] - 300.0))
    qa_s, qs_s, g_s = table["q_abs"][i_small][t], table["q_sca"][i_small][t], table["g"][i_small][t]
    qa_l, g_l = table["q_abs"][i_large][t], table["g"][i_large][t]
    qv_s, qv_l = table["q_ext_visible"][i_small], table["q_ext_visible"][i_large]
    checks = [
        ("Rayleigh", qs_s < 1e-3 * qa_s and qa_s < 0.05 and abs(g_s) < 0.01 and qv_s < 1e-3),
        ("geometric", 1.9 < qv_l < 2.2 and 0.7 < qa_l < 1.3 and g_l > 0.8),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"{len(radii)} radii x {len(table['temperature'])} T; 10 nm: Q_abs {qa_s:.2g}, Q_sca {qs_s:.1g}; "
        f"30 um: Q_abs {qa_l:.2f}, g {g_l:.2f}, green Q_ext {qv_l:.3f}"
    )
    return not missed, note + ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    if "--fast" in sys.argv:
        skip.extend(["duct", "picture"])
    WORK.mkdir(parents=True, exist_ok=True)
    print("Fog: optics of the droplets and the fog in the thermal radiation (fog track C9)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step(
        "Mie tests",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-radiation", "--lib", "--", "mie::"],
        tests(4),
    )
    step(
        "scattering tests of the radiation",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-radiation", "--test", "scattering"],
        tests(5),
    )
    step(
        "kernel tests of the radiation",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "--", "radiation::"],
        tests(5),
    )
    step(
        "unit tests of the fog step",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "--", "fog::"],
        tests(10),
    )
    step(
        "fog tests of the flow crate",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow2", "--", "fog::"],
        tests(11),
    )
    step(
        "duct, fog in the radiation (407z)",
        [FOEHN, "flow", f"{CASES}/fog_optics_duct.toml", "--out", str(WORK / "fog_optics_duct")],
        duct("fog_optics_duct", True),
    )
    step(
        "duct, fog transparent",
        [
            FOEHN, "flow", f"{CASES}/fog_optics_duct.toml", "--out", str(WORK / "fog_optics_duct_off"),
            "--set", "fog.optics.radiation=false",
        ],
        duct("fog_optics_duct_off", False),
    )
    step("duct, the fog shields the floor", ["true"], shielded)
    step(
        "tool radiation.mie",
        ["sh", "-c", f"echo '{{\"output\":\"{WORK / 'water_mie.json'}\"}}' | {FOEHN} call radiation.mie --input -"],
        mie_table,
    )
    step(
        "picture 407z",
        [
            sys.executable, "-m", "tools.plot.fog_optics", str(WORK / "pictures"),
            str(WORK / "fog_optics_duct"), str(WORK / "fog_optics_duct_off"), str(WORK / "water_mie.json"),
        ],
        exit_ok("fog_optics_duct.png, fog_optics_mie.png"),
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
