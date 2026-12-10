"""One command that checks thermal radiation without solid regions (step 35,
BFB-3a, D460) on this machine.

    python3 tools/check/radiation_single_fluid.py

It builds foehn, runs the new tests (the exact grey slab and the
conduction-radiation slab without solids, a convection wall and a flux
wall against their surface balance, the refusals), the radiation tests of
the conjugate cases (unchanged by this stage), the flue-gas pass without a
solid region and the conjugate pass of gallery 384a, compares the two, and
draws the pictures of the gallery entry. One line per step: PASS or FAIL,
the numbers that matter and the seconds; the whole output of a step goes to
target/radiation-single-fluid-check/NN-step.log, the results of the cases
and the pictures below the same folder. The last line says whether every
step passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the comparison and the picture step also need
`pip install matplotlib h5py numpy`. `--profile ci` takes the build profile
of the CI in place of the release build. `--only WORDS` runs the build and
then only the steps whose name contains one of the words (separated by
commas), for example `--only pass,pictures`.

The numbers are judged against exact solutions (the tests) and against the
surface balance of the wall and the conjugate run of the same pass (the
heat into the water within 3 %: the conduction along the steel, which a
wall condition leaves out, and the half cell of steel make the difference),
never against stored results.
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
sys.path.insert(0, str(REPO))

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "radiation-single-fluid-check"
CASES = "examples/cases/flow"

results = []
only = []


def shown(path):
    try:
        return Path(path).relative_to(REPO)
    except ValueError:
        return path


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
    except (KeyError, IndexError, TypeError, ValueError, ArithmeticError, OSError, StopIteration,
            ModuleNotFoundError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {shown(log)}"
    print(f"{mark}  {name:<38} {note}  [{seconds:.0f} s]{tail}", flush=True)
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
        lines = [l.strip() for l in (out + err).splitlines() if re.match(r"\s*(single-fluid|convection wall|flux wall)", l)]
        extra = ("; " + "; ".join(l[:90] for l in lines)) if lines and ok else ""
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})") + extra

    return judge


def flow_json(out):
    return json.loads((Path(out) / "flow.json").read_text())


def case(out):
    def judge(status, stdout, stderr):
        if status != 0:
            return False, last_line(stderr)
        r = flow_json(out)
        if r["failures"]:
            return False, f"failures: {str(r['failures'][0])[:90]}"
        s = r["solves"][0]
        rad = s["radiation"]
        t = next(x for x in s["scalars"] if x["name"] == "temperature")
        rel = t["energy"]["relative"]
        ok = rad["ledger_closed"] and rel < 1e-3 and s["iterations"] < 3000
        return ok, (f"{s['iterations']} iterations, {rad['calls']} radiation calls, energy balance {rel:.1e}, "
                    f"radiation ledger {'closed' if rad['ledger_closed'] else 'OPEN'}")

    return judge


def compare(single, conj):
    def judge(status, out, err):
        from tools.plot import flue_gas_channel_wsgg as cht
        from tools.plot import radiation_single_fluid_channel as rsf

        water, surface = rsf.balance(single)
        closes = abs(water - surface) / abs(water)
        q_cht = cht.wall_power(conj)[2]
        off = water / q_cht - 1.0
        ok = closes < 1e-3 and abs(off) < 0.03
        return ok, (f"into the water {2 * water / 1e3:.1f} kW/m without solids, {2 * q_cht / 1e3:.1f} kW/m "
                    f"with the steel as cells ({100 * off:+.1f} %, band 3 %); wall surface balance {closes:.1e}")

    return judge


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


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not only:
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Radiation without solid regions (BFB-3a). Logs and results: {shown(WORK)}/. "
          "About ten minutes after the build.\n")
    flow2 = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]
    single, conj = str(WORK / "fg_walls"), str(WORK / "fg_wsgg")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("new tests: slabs and walls", flow2 + ["radiation_single_fluid::", "--nocapture"], tests(5))
        step("conjugate radiation tests unchanged", flow2 + ["cht_periodic::"], tests(10))
        step("flue-gas pass without solids",
             [foehn, "flow", f"{CASES}/radiation_flue_gas_channel_walls.toml", "--out", single], case(single))
        step("flue-gas pass with steel cells (384a)",
             [foehn, "flow", f"{CASES}/cht_flue_gas_channel_wsgg.toml", "--out", conj], case(conj))
        step("pass: wall condition against steel", [sys.executable, "-c", "pass"], compare(single, conj))
        step("pictures of the pass",
             [sys.executable, "-m", "tools.plot.radiation_single_fluid_channel", single, conj,
              str(WORK / "pictures")],
             pictures(["radiation_single_fluid_temperature.png", "radiation_single_fluid_profiles.png"]))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
