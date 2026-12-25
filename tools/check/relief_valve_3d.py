"""One command that checks the loaded container in three dimensions of relief
valve stage RV8 (gallery and recipe 533) on this machine.

    python3 tools/check/relief_valve_3d.py
    python3 tools/check/relief_valve_3d.py --full

It builds foehn, runs the tests of the morphing methods, and then checks

    the springs of the case      twice the table that `structure.coilcurve`
                                 computes from the wire, within 1 N
    the first millisecond in 3D  mass and energy close to round-off on the
                                 378 000 cells, the seated plate holds
    a picture                    the container, the plate and its springs

`--full` runs the case to its end (about an hour on 4 cores) and judges it: the
plate opens, a detonation follows and mass and energy close on the moving
mesh; then it draws the gallery pictures. It prints one line per step: PASS
or FAIL and the numbers. Logs and results go to target/relief-valve-3d-check/.
The last line says whether every step passed; the exit status is 0 only then.

Needs Python 3 with numpy, h5py, matplotlib, pillow and pyvista (without a
screen also the libraries OSMesa or EGL), and cargo. `--only WORDS` runs the
build and then only the steps whose name contains one of the words;
`--profile ci` builds with the `ci` profile instead of `release`.
"""

import json
import os
import re
import shutil
import subprocess
import sys
import time
import tomllib
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.plot import detonation as plot  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "relief-valve-3d-check"
CASE = REPO / "examples" / "cases" / "flow" / "hydrogen_container_3d.toml"
COIL = REPO / "examples" / "cases" / "structure" / "relief_valve_coil.toml"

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


def springs(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    with open(CASE, "rb") as f:
        given = next(s for s in tomllib.load(f)["bodies"][0]["springs"] if s["name"] == "coils")
    text = (WORK / "coil" / "spring.toml").read_text()
    made = tomllib.loads(text.replace("[[bodies.springs]]", "[[springs]]"))["springs"][0]
    x = np.asarray(given["deflection"])
    away = np.asarray(given["force"]) - 2.0 * np.interp(x, made["deflection"], made["force"])
    ok, miss = all_of([
        ("force within 1 N", abs(away).max() <= 1.0),
        ("mass of two springs", abs(given["mass"] - 2.0 * made["mass"]) < 0.01),
        ("share that moves", abs(given["mass_share"] - made["mass_share"]) < 1e-3),
    ])
    return ok, f"{len(x)} points, largest difference {abs(away).max():.2f} N, mass {given['mass']:.2f} kg{miss}"


def ledger(run):
    e = plot.solve(run)["explicit"]
    return abs(e["mass_defect"]), abs(e["energy_defect"])


def start(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    mass, energy = ledger(WORK / "start")
    body = plot.table(str(WORK / "start" / "body_relief_plate.csv"))
    ok, miss = all_of([
        ("ledger", max(mass, energy) < 1e-10),
        ("the plate stays on its seat", float(plot.column(body, "lift").max()) == 0.0),
    ])
    return ok, f"mass {mass:.0e}, energy {energy:.0e}, plate seated{miss}"


def whole(status, out, err):
    if status != 0:
        return False, last_line(err or out)
    run = WORK / "full"
    e = plot.solve(run)["explicit"]
    body = plot.table(str(run / "body_relief_plate.csv"))
    probes = plot.table(str(run / "probes.csv"))
    t, lift = plot.column(body, "time"), plot.column(body, "lift")
    opened, first = float(t[(lift > 1e-5).argmax()]), (e["first_ignition"] or [0.0])[0]
    mass, energy = ledger(run)
    far = float(plot.column(probes, "far_wall_p").max())
    ok, miss = all_of([
        ("the plate opens before the gas ignites by itself", 0.0 < opened < first),
        ("the far wall sees a detonation", far > 1.0e6),
        ("the plate reaches its stop", float(lift.max()) > 0.0999),
        ("ledger", max(mass, energy) < 1e-10),
    ])
    return ok, (f"plate opens at {opened * 1e3:.1f} ms, first self-ignition at {first * 1e3:.1f} ms, far wall up to "
                f"{far / 1e5:.0f} bar, mass {mass:.0e}, energy {energy:.0e}{miss}")


def main():
    global FOEHN
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    FOEHN = str(TARGET / profile / "foehn")
    cargo = ["--locked"] + (["--release"] if profile == "release" else ["--profile", profile])
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)

    print(f"The loaded container in 3D (RV8). Logs and results: {shown(WORK)}/.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the morphing", ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "morphing"], tests(3))
        (WORK / "coil.json").write_text(json.dumps({"case": str(COIL), "out": str(WORK / "coil")}))
        step("the springs of the case", [FOEHN, "call", "structure.coilcurve", "--input", str(WORK / "coil.json")], springs)
        flow = [FOEHN, "--quiet", "flow", str(CASE), "--out"]
        step("the first millisecond in 3D", flow + [str(WORK / "start"), "--set", "time.end_time=0.001"], start)
        draw = [sys.executable, "-m", "tools.plot.container_3d"]
        step("a picture", draw + ["--at", "1", str(WORK / "start"), str(WORK / "coil"), str(WORK / "pictures")],
             pictures(["container_3d_at.png"]), needs=("start/result.json", "coil/result.json"))
        if "--full" in sys.argv:
            step("the whole case", flow + [str(WORK / "full")], whole)
            step("the gallery pictures", draw + [str(WORK / "full"), str(WORK / "coil"), str(WORK / "pictures")],
                 pictures(["container_3d.png", "container_3d_springs.png", "container_3d_history.png", "container_3d.gif"]),
                 needs=("full/result.json", "coil/result.json"))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
