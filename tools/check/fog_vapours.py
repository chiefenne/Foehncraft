"""One command that checks the fog of other vapours and the fog in a
reacting gas (fog track C11, D550) on this machine.

    python3 tools/check/fog_vapours.py

It builds foehn, checks the formatting and the data files, runs the kernel
tests (the liquid library against the NIST tables, the nucleation of
n-heptane against the measured rates) and the fog tests of the flow crate
(boxes of n-heptane and methanol, a box that burns hydrogen while its cold
part makes fog, the refusals), and then the cases of the gallery entry:

- the exhaust of a hydrogen burner in air at -35 °C with fog; without
  nuclei, its highest saturation ratio against the exact mixing line of
  Schmidt and Appleman; and in air at -20 °C, where the line stays below
  saturation and no fog may form;
- n-heptane in argon expanding through a small Laval nozzle against the
  measurement of Ogunronbi et al. (2018): the temperature where the
  droplets form and their number 7 cm behind the throat, and the same
  without condensation.

It draws the pictures and checks the verification grades and the changelog.
It prints one line per step: PASS or FAIL and the numbers that matter. The
whole output of a step is kept in target/fog-vapours-check/NN-step.log, the
runs and pictures below the same folder. The last line says whether every
step passed; the exit status is 0 only then. It writes only below target/.

The runs take about RUNTIME minutes on 4 cores; the numbers and the pictures
need `pip install matplotlib h5py numpy`. `--only WORDS` runs the build and
then only the steps whose name contains one of the words (separated by
commas), for example `--only exhaust`.

The numbers are judged against exact solutions and measurements, never
against stored results.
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
WORK = TARGET / "fog-vapours-check"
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


def warmer_air():
    """The settings that put the exhaust case into air at -20 °C: the
    states of the air and of the exhaust of the same burner."""
    from tools.plot.fog_vapours import Line

    line = Line(T_WARM, HUMIDITY)
    burnt, t = line.burnt(0.6)
    sets = [f"fluid.temperature={T_WARM}", f"energy.initial={T_WARM}",
            f"boundary.coflow.energy.temperature={T_WARM}", f"boundary.xmin.energy.temperature={t:.1f}"]
    for name in ("H2O", "O2"):
        sets += [f"species.initial.mass_fractions.{name}={line.air[name]:.7f}",
                 f"boundary.coflow.species.mass_fractions.{name}={line.air[name]:.7f}"]
    return sets + [f"boundary.xmin.species.mass_fractions.{n}={burnt[n]:.6f}" for n in ("H2", "O2", "H2O")]


def exhaust(status, out, err):
    """Fog in the plume, the reactions and the fog in the books."""
    if status != 0:
        return False, last_line(err or out)
    from tools.plot.fog_fields import cells, field
    from tools.plot.fog_vapours import far_saturation

    d = WORK / "exhaust"
    h, fl = fog_history(d), first_law(d)
    _, f = cells(d)
    liquid = 1e3 * float(field(f, "Y_H2O_L").max())
    burnt = float(field(f, "heat_release_rate").max())
    s = far_saturation(d)
    checks = [
        ("fog of 0.05 to 0.5 g/kg", 0.05 < liquid < 0.5),
        ("hydrogen burns", burnt > 1e6),
        ("no homogeneous nucleation", max(h["nucleated_s"]) == 0.0),
        ("no cell short of sub-steps", sum(h["capped_cells"]) == 0),
        ("first law below 1e-2", abs(fl) < 1e-2),
    ]
    return judged(checks, f"up to {liquid:.3f} g/kg of fog, S up to {s:.2f} behind 0.1 m, first law {fl:.1e}")


def mixing_line(name, t_air, fog):
    """The highest saturation ratio behind the first 0.1 m against that of
    the exact mixing line (no droplets, so nothing holds it down)."""

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        from tools.plot.fog_vapours import Line, far_saturation

        d = WORK / name
        got, exact = far_saturation(d), Line(t_air, HUMIDITY).highest()
        if fog:
            checks = [("highest S within 2 % of the mixing line", abs(got / exact - 1.0) < 0.02)]
            note = f"highest S {got:.3f} against {exact:.3f} on the exact line"
        else:
            liquid = max(fog_history(d)["liquid_kg"])
            checks = [
                ("the plume stays below saturation", got < 1.0),
                ("within 2 % of the mixing line", abs(got / exact - 1.0) < 0.02),
                ("no fog", liquid == 0.0),
            ]
            note = f"highest S {got:.3f} (exact line {exact:.3f}), no fog"
        return judged(checks, note)

    return judge


def nozzle(status, out, err):
    """n-heptane in argon: the state where the droplets form and their
    number in the measured beam."""
    if status != 0:
        return False, last_line(err or out)
    from tools.plot.fog_vapours import MEASURED, nucleation_zone

    z = nucleation_zone(WORK / "heptane")
    n = z["n_beam"] / MEASURED["n"]
    checks = [
        ("temperature within 5 K", abs(z["t"] - MEASURED["t"]) < 5.0),
        ("vapour pressure within 20 %", abs(z["p_v"] / MEASURED["p_v"] - 1.0) < 0.2),
        ("droplets within a factor of 10", 0.1 < n < 10.0),
    ]
    return judged(
        checks,
        f"droplets form at {z['t']:.1f} K (measured {MEASURED['t']:.1f}), "
        f"{z['n_beam']:.1e} per cm³ ({MEASURED['n']:.1e})",
    )


T_COLD, T_WARM, HUMIDITY = 238.15, 253.15, 0.8


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    print("Fog of other vapours and fog in a reacting gas (fog track C11)")
    if not step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], exit_ok("foehn built")):
        print(f"1 OF {len(results)} STEPS FAILED: build foehn")
        return 1
    step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
    step("records of the liquids", [sys.executable, "tools/data/condensed_species.py", "--check"], exit_ok("species-condensed.toml matches the library"))
    cargo = ["cargo", "test", "--locked", "--profile", "ci", "-p"]
    step("kernel tests of the liquids", [*cargo, "foehncraft-kernels", "--lib", "--", "liquids::"], tests(8))
    step("kernel tests of nucleation", [*cargo, "foehncraft-kernels", "--lib", "--", "nucleation::"], tests(15))
    step("fog tests of the flow crate", [*cargo, "foehncraft-flow", "--test", "flow2", "--", "fog"], tests(24))

    def flow(case, name, *settings):
        extra = [w for s in settings for w in ("--set", s)]
        return [FOEHN, "flow", f"{CASES}/{case}.toml", "--out", str(WORK / name), *extra]

    clear = ("fog.nucleation=none", "fog.nuclei=[]")
    step("hydrogen exhaust, -35 °C", flow("fog_hydrogen_exhaust", "exhaust"), exhaust)
    step("exhaust without nuclei", flow("fog_hydrogen_exhaust", "exhaust_clear", *clear), mixing_line("exhaust_clear", T_COLD, True))
    step("exhaust in air at -20 °C", flow("fog_hydrogen_exhaust", "exhaust_warm", *warmer_air()), mixing_line("exhaust_warm", T_WARM, False))
    step("n-heptane nozzle", flow("fog_heptane_nozzle", "heptane"), nozzle)
    step("the nozzle without fog", flow("fog_heptane_nozzle", "heptane_dry", "fog.nucleation=none"), exit_ok("ran"))
    step(
        "pictures",
        [sys.executable, "-m", "tools.plot.fog_vapours", str(WORK / "pictures"),
         *(str(WORK / n) for n in ("heptane", "heptane_dry", "exhaust", "exhaust_clear", "exhaust_warm"))],
        exit_ok("fog_heptane_nozzle.png, fog_hydrogen_exhaust.png, fog_mixing_line.png"),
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
