"""One command that checks the explicit compressible path and the detonation
of relief valve stages RV6 and RV7 (gallery and recipes 530, 531) on this
machine.

    python3 tools/check/relief_valve_detonation.py

It builds foehn, runs the unit tests of the fluxes, the gas and the
ignition table and the tests of the path (a shock on the exact solution, the
detonation speed, gas at rest on a moving mesh, restart and threads bit for
bit, the refused settings), then four cases through the CLI and judges
them:

    shock tube               a shock at Mach 4.8 on the exact Riemann solution
    detonation tube          the wave runs at the Chapman-Jouguet speed of its
                             gas within 1 %, mass and energy close to round-off
    container                the wave crosses the container at the speed of a
                             detonation, before the plate has opened far; mass
                             and energy close on the moving mesh (5 to 15
                             minutes)
    flame between cargo      a slow flame opens the plate, then turns into a
                             detonation that ends within 3 % of the
                             Chapman-Jouguet speed (10 minutes)

then draws the gallery pictures and the animation. It prints one line per
step: PASS or FAIL and the numbers. Logs and results go to
target/relief-valve-detonation-check/. The last line says whether every
step passed; the exit status is 0 only then.

Needs Python 3 with numpy, matplotlib, h5py and pillow, and cargo. `--only
WORDS` runs the build and then only the steps whose name contains one of the
words; `--profile ci` builds with the `ci` profile instead of `release`.
"""

import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.plot import detonation as plot  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "relief-valve-detonation-check"
CASES = REPO / "examples" / "cases" / "flow"

results = []
only = []
FOEHN = ""


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


def run(commands):
    start = time.time()
    status, out, err = 0, "", ""
    for command in commands:
        done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
        status, out, err = done.returncode, out + done.stdout, err + done.stderr
        if status != 0:
            break
    return status, out, err, time.time() - start


def step(name, commands, judge, needs=()):
    """Run commands, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
        return True
    if commands and isinstance(commands[0], str):
        commands = [commands]
    number = len(results) + 1
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    lines = "\n".join("$ " + " ".join(str(c) for c in command) for command in commands)
    missing = [n for n in needs if not (WORK / n).exists()]
    if missing:
        note = "needs " + ", ".join(missing) + " of an earlier step: run the whole check once, without --only"
        log.write_text(f"{lines}\n[not run]\n{note}\n")
        results.append((name, False, log))
        print(f"FAIL  {name:<34} {note}  [0 s]   -> {shown(log)}", flush=True)
        return False
    if sys.stdout.isatty():
        print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(commands)
    log.write_text(f"{lines}\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, AttributeError, StopIteration) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<34} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return (text.strip().splitlines() or ["no output"])[-1][:110]


def all_of(checks):
    missed = [name for name, ok in checks if not ok]
    return not missed, ("" if not missed else "; OUT OF BAND: " + ", ".join(missed))


def built(status, out, err):
    return status == 0, "foehn built" if status == 0 else "the build failed"


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def pictures(names):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        missing = [n for n in names if not (WORK / "pictures" / n).exists()]
        return not missing, "wrote " + ", ".join(names) if not missing else "missing " + ", ".join(missing)

    return judge


def closed(run):
    """The defects of mass and energy of a run, relative."""
    e = plot.solve(run)["explicit"]
    return abs(e["mass_defect"]), abs(e["energy_defect"])


def shock(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    e = plot.solve(WORK / "shock")["explicit"]["exact"]
    ok, miss = all_of([(k, e[k] < 0.01) for k in ("density", "velocity", "pressure")])
    return ok, (f"mean distance from the exact solution: density {e['density']:.2%}, "
                f"velocity {e['velocity']:.2%}, pressure {e['pressure']:.2%}{miss}")


def tube(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    run = WORK / "tube"
    cj = plot.solve(run)["explicit"]["chapman_jouguet"]["speed"]
    speed = plot.front_speed(str(run), 1.0, 1.9)
    mass, energy = closed(run)
    ok, miss = all_of([("speed within 1 %", abs(speed / cj - 1.0) < 0.01), ("ledger", max(mass, energy) < 1e-10)])
    return ok, (f"front {speed:.0f} m/s against {cj:.0f} m/s ({speed / cj - 1.0:+.2%}), "
                f"mass {mass:.0e}, energy {energy:.0e}{miss}")


def container(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    run = WORK / "container"
    probes = plot.table(str(run / "probes.csv"))
    body = plot.table(str(run / "body_relief_plate.csv"))
    t, far = plot.column(probes, "time"), plot.column(probes, "far_wall_p")
    at = float(t[(far > 5.0e5).argmax()]) if (far > 5.0e5).any() else 0.0
    tb, lift = plot.column(body, "time"), plot.column(body, "lift")
    then = float(lift[abs(tb - at).argmin()])
    mass, energy = closed(run)
    ok, miss = all_of([
        ("the wave crosses 6 m in 2.5 to 3.5 ms", 2.5e-3 < at < 3.5e-3),
        ("the plate has not reached its stop by then", then < 0.09),
        ("the plate opens", float(lift.max()) > 0.09),
        ("ran to the end", float(t[-1]) > 0.01199),
        ("ledger", max(mass, energy) < 1e-10),
    ])
    return ok, (f"wave at the far wall at {at * 1e3:.2f} ms with the plate at {then * 1e3:.0f} mm, highest pressure there "
                f"{float(far.max()) / 1e5:.0f} bar, mass {mass:.0e}, energy {energy:.0e}{miss}")


def cargo_flame(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    run = WORK / "ddt"
    e = plot.solve(run)["explicit"]
    cj = e["chapman_jouguet"]["speed"]
    speed, start, _ = plot.last_front(str(run))
    body = plot.table(str(run / "body_relief_plate.csv"))
    tb, lift = plot.column(body, "time"), plot.column(body, "lift")
    opened, then = float(tb[(lift > 1e-5).argmax()]), float(lift[abs(tb - start).argmin()])
    mass, energy = closed(run)
    ok, miss = all_of([
        ("the front runs within 3 % of the Chapman-Jouguet speed", abs(speed / cj - 1.0) < 0.03),
        ("the plate opens before the detonation", opened < start),
        ("the plate has not reached its stop by then", then < 0.09),
        ("both ways of burning take part", min(e["ledger"]["burnt_by_flame"], e["ledger"]["burnt_by_ignition"]) > 0.0),
        ("ledger", max(mass, energy) < 1e-10),
    ])
    return ok, (f"plate opens at {opened * 1e3:.1f} ms, detonation in the last metre at {start * 1e3:.1f} ms with "
                f"{speed:.0f} m/s (Chapman-Jouguet {cj:.0f} m/s), mass {mass:.0e}, energy {energy:.0e}{miss}")


def main():
    global FOEHN
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow"]
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)

    def case(name, run):
        return [FOEHN, "--quiet", "flow", str(CASES / f"{name}.toml"), "--out", str(WORK / run)]

    print(f"The explicit path and the detonation (RV6, RV7). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("flux, gas and ignition table", flow + ["--lib", "--", "explicit::", "detonation::"], tests(6))
        step("tests of the explicit path", flow + ["--test", "flow", "explicit::"], tests(5))
        step("shock tube at Mach 4.8", case("shock_tube_mach5", "shock"), shock)
        step("detonation tube", case("detonation_tube", "tube"), tube)
        step("container with the plate", case("hydrogen_container_detonation", "container"), container)
        step("flame between cargo", case("hydrogen_container_ddt", "ddt"), cargo_flame)
        draw = [sys.executable, "-m", "tools.plot.detonation"]
        step("pictures", [draw + ["tube", str(WORK / "pictures"), str(WORK / "tube")],
                          draw + ["container", str(WORK / "pictures"), str(WORK / "container")]],
             pictures(["detonation_tube.png", "container_detonation_fields.png", "container_detonation_history.png",
                       "container_detonation.gif"]), needs=("container/result.json",))
        step("pictures of the flame between cargo", draw + ["ddt", str(WORK / "pictures"), str(WORK / "ddt")],
             pictures(["container_ddt_fields.png", "container_ddt_history.png", "container_ddt.gif"]),
             needs=("ddt/result.json",))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
