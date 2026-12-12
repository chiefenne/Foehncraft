"""One command that checks the weighted sum of grey gases from the local
H2O and CO2 of every cell (step 35, BFB-3c) on this machine.

    python3 tools/check/radiation_local_wsgg.py

It builds foehn, runs the new tests (a slab of two layers of different
molar ratio against the exact sum of grey gases, fresh air that stays
transparent, a homogeneous gas local against uniform and the uniform
default bit for bit, the refusals) and those of BFB-3a, runs the flue-gas
pass of gallery 384a and compares it bit for bit with the run of the BFB-3a
check (`composition = "uniform"` must not change a bit; run
tools/check/radiation_single_fluid.py first, on the BFB-3a branch or this
one), runs the staged pass with the local and with the mean composition
and draws the pictures of the gallery entry. One line per step: PASS or
FAIL, the numbers and the seconds; logs, results and pictures below
target/radiation-local-wsgg-check/. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the comparison and picture steps also need
`pip install matplotlib h5py numpy`. `--profile ci` and `--only WORDS` as
in the other check commands.
"""

import json
import math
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
WORK = TARGET / "radiation-local-wsgg-check"
PREVIOUS = TARGET / "radiation-single-fluid-check" / "fg_wsgg"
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
        lines = [l.strip() for l in (out + err).splitlines() if re.match(r"\s*(local WSGG|homogeneous gas|single-fluid|convection wall|flux wall)", l)]
        extra = ("; " + "; ".join(l[:90] for l in lines)) if lines and ok else ""
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})") + extra

    return judge


def flow_json(out):
    return json.loads((Path(out) / "flow.json").read_text())


def converged(out, local):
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
        note = (f"{s['iterations']} iterations, {rad['calls']} radiation calls, energy balance {rel:.1e}, "
                f"radiation ledger {'closed' if rad['ledger_closed'] else 'OPEN'}")
        if local:
            loc = rad["spectral"]["local"]
            ok = ok and all(math.isfinite(v) for v in loc["ratio"] + loc["x_h2o"] + loc["x_co2"])
            note += (f"; x_H2O {loc['x_h2o'][0]:.3f} to {loc['x_h2o'][1]:.3f}, ratio {loc['ratio'][0]:.2f} to "
                     f"{loc['ratio'][1]:.2f}, held: ratio {loc['ratio_held']}, T {loc['temperature_held']}, "
                     f"fractions {loc['fractions_held']}, transparent {loc['transparent']}")
        return ok, note

    return judge


def same_bits(now, before):
    """The radiation record and the temperature field of two runs, bit for bit."""

    def judge(status, stdout, stderr):
        if status != 0:
            return False, last_line(stderr)
        if not (Path(before) / "flow.json").is_file():
            return False, f"no earlier run in {shown(before)}: run tools/check/radiation_single_fluid.py first"
        a, b = flow_json(now)["solves"][0], flow_json(before)["solves"][0]
        timing = ("seconds", "share")
        ra = {k: v for k, v in a["radiation"].items() if k not in timing}
        rb = {k: v for k, v in b["radiation"].items() if k not in timing}
        import h5py
        import numpy as np

        def field(d):
            with h5py.File(Path(d) / "fields.vtkhdf", "r") as f:
                g = f["VTKHDF"]["internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
                return np.asarray(g["CellData"]["temperature"][:])

        same_rad = ra == rb
        ta, tb = field(now), field(before)
        same_t = ta.shape == tb.shape and bool(np.array_equal(ta, tb))
        ok = same_rad and same_t and a["iterations"] == b["iterations"]
        return ok, (f"radiation record {'identical' if same_rad else 'DIFFERS'}, temperature field "
                    f"{'identical' if same_t else 'DIFFERS'} ({ta.size} cells), iterations {a['iterations']} and "
                    f"{b['iterations']}")

    return judge


def staged(local, uniform):
    """The exact property of the staged pass: a gas without H2O and CO2
    neither emits nor absorbs, so the core of the air half (no species
    mixed in, outside the thermal layer of the wall, which reaches
    y = 0.24 m at the outlet) keeps its inlet temperature of 1500 K;
    with the mean composition the same cells radiate and cool. The net
    radiation of each wall is reported (W per metre of depth)."""

    def judge(status, out, err):
        import numpy as np
        from tools.plot import radiation_local_wsgg_channel as p
        from tools.plot import flue_gas_channel_wsgg as fg

        def walls(d):
            s = flow_json(d)["solves"][0]
            return {w["name"]: w["net"] / 0.01 for w in s["radiation"]["walls"]}

        cen, frac = p.absorbing_fraction(str(Path(local) / "fields.vtkhdf"))
        _, t_l = fg.cells(str(Path(local) / "fields.vtkhdf"), "temperature")
        _, t_u = fg.cells(str(Path(uniform) / "fields.vtkhdf"), "temperature")
        core = (frac < 1e-9) & (cen[:, 1] > 0.19) & (cen[:, 1] < 0.23)
        off_l = float(np.max(np.abs(t_l[core] - 1500.0)))
        cool_u = float(1500.0 - np.min(t_u[core]))
        wl, wu = walls(local), walls(uniform)
        ok = core.sum() > 100 and off_l < 0.01 and cool_u > 10.0
        return ok, (f"air core ({core.sum()} cells) at 1500 K within {off_l:.1e} K local, down by {cool_u:.0f} K "
                    f"with the mean; net radiation into the walls local {wl['ymin'] / 1e3:.1f} (flue gas side) and "
                    f"{wl['ymax'] / 1e3:.1f} kW/m (air side), mean {wu['ymin'] / 1e3:.1f} and {wu['ymax'] / 1e3:.1f}")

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
    print(f"WSGG of the local composition (BFB-3c). Logs and results: {shown(WORK)}/. "
          "About fifteen minutes after the build.\n")
    flow2 = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--"]
    staged_case = f"{CASES}/radiation_staged_channel_local_wsgg.toml"
    fg, local, uniform = str(WORK / "fg_wsgg"), str(WORK / "staged_local"), str(WORK / "staged_uniform")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("new tests: local composition", flow2 + ["radiation_local_wsgg::", "--nocapture"], tests(4))
        step("tests of BFB-3a still pass", flow2 + ["radiation_single_fluid::", "--nocapture"], tests(5))
        step("uniform composition bit for bit",
             [foehn, "flow", f"{CASES}/cht_flue_gas_channel_wsgg.toml", "--out", fg], same_bits(fg, str(PREVIOUS)))
        step("staged pass, local composition", [foehn, "flow", staged_case, "--out", local], converged(local, True))
        step("staged pass, mean composition",
             [foehn, "flow", staged_case, "--out", uniform, "--set", 'radiation.gas.composition="uniform"',
              "--set", "radiation.gas.x_h2o=0.09", "--set", "radiation.gas.x_co2=0.045"],
             converged(uniform, False))
        step("staged pass: transparent air, local against mean", [sys.executable, "-c", "pass"], staged(local, uniform))
        step("pictures of the staged pass",
             [sys.executable, "-m", "tools.plot.radiation_local_wsgg_channel", local, uniform,
              str(WORK / "pictures")],
             pictures(["radiation_local_wsgg_fields.png", "radiation_local_wsgg_walls.png"]))
    failed = [name for name, passed, _ in results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))


if __name__ == "__main__":
    main()
