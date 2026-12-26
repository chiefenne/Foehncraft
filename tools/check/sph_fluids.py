"""Several fluids as particles: layers at rest, sloshing under a gas, a gear in oil and air (step 40, stage S8).

    python3 tools/check/sph_fluids.py                    # on the CPU threads, some minutes
    python3 tools/check/sph_fluids.py --backend cuda     # on an NVIDIA GPU, and against the CPU
    python3 tools/check/sph_fluids.py --only sloshing
    python3 tools/check/sph_fluids.py --backend cuda --gear 1.0 --size 1   # and the gear in oil and air (long)
    python3 tools/check/sph_fluids.py --binary target/release/foehn       # with a foehn that is built already

Every particle carries its fluid; all fluids have the speed of sound of the
run, and a pair of unlike fluids meets with the pressure and the velocity
that their densities weigh (Rezavand, Zhang & Hu 2020, J. Comput. Phys. 402).

- Two layers at rest in a closed tank for 2 s (examples/cases/sph/
  two_layers.toml), water under air and water under oil: the pressure within
  2 % of that at the bottom (rms), no particle faster than 3 % of
  2 sqrt(g H), the tank carries the weight of both within 3 %, and the
  surface between the two stays within one spacing.
- Water sloshes under a gas in a closed tank (sloshing_two_fluids.toml), with
  air and with a gas a fifth as heavy as the water: the period of the first
  mode within 3 % of the linear theory of two fluids,
  w^2 = g k (r1 - r2) / ((r1 + r2) / tanh(k h)), and under air the height
  after one period above 85 % of that at the start. Under the heavy gas the
  wave loses 28 % in its first period: a stated limit of the method, printed
  but not judged. Its cure, a reference density, has its own check
  (tools/check/sph_reference.py).
- With `--gear SECONDS`: the gear of the rig of Changenet & Velex in oil,
  with the rest of the housing full of air (gear_in_oil_and_air.toml) and
  without (gear_in_oil.toml), `--size` mm at the teeth: no particle lost,
  and the torque of the last turn with air within 15 % of that without.
  0.135 s are two turns; 1.0 s is the run of tools/check/sph_gear.py, whose
  folder it shares, so that a run without air from there is kept.

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs, runs and pictures: target/sph-fluids/ (the
gear: target/sph-gear/). The checks read the particle files: they need
`pip install matplotlib h5py numpy`.
"""

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-fluids"
CASES = ROOT / "examples/cases/sph"
G = 9.81

# name: case, density and viscosity of the second fluid, end (s)
RUNS = {
    "two layers, water under air": ("two_layers.toml", 1.2, 1.8e-5, 2.0),
    "two layers, water under oil": ("two_layers.toml", 900.0, 0.03, 2.0),
    "sloshing under air": ("sloshing_two_fluids.toml", 1.2, 1.82e-5, 3.0),
    "sloshing under a heavy gas": ("sloshing_two_fluids.toml", 200.0, 1.82e-5, 3.0),
}
# of the pressure at the bottom (rms), of 2 sqrt(g H), of the weight
PRESSURE, SPEED, WEIGHT = 0.02, 0.03, 0.03
# of the period of the linear theory; least height after a period over that at the start
PERIOD, HEIGHT = 0.03, 0.85
# the torque of the gear with air over that without
TORQUE = 0.15

results = []
only = []


def chosen(name):
    return not only or any(word in name.lower() for word in only)


def report(ok, name, text, seconds=0.0, log=None):
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:<30} {text}  [{seconds:.0f} s]" + ("" if ok or log is None else f"   -> {log}"), flush=True)
    return ok


def step(name, command, judge):
    """Runs a command; `judge` turns its output into (passed, text)."""
    if not chosen(name):
        return True
    sys.stdout.write(f"  ...  {name}\r")
    sys.stdout.flush()
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=ROOT, capture_output=True, text=True, check=False)
    log = WORK / f"{len(results) + 1:02}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = judge(r) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
    except (OSError, KeyError, ValueError, IndexError, ImportError, ZeroDivisionError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    return report(ok, name, text, time.time() - t0, log)


def rows(out):
    with (out / "sph.csv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def layers(out, light):
    """Two layers at rest: (passed, text)."""
    import h5py
    import numpy as np

    with (out / "series.json").open(encoding="utf-8") as f:
        last = json.load(f)["entries"][-1]
    with h5py.File(out / last["files"]["particles"], "r") as f:
        data = f["VTKHDF/PointData"]
        fluid = data["kind"][:] == 0
        y, p, kind = f["VTKHDF/Points"][:][fluid, 1], data["pressure"][:][fluid], data["fluid"][:][fluid]
    bottom = G * 0.25 * (1000.0 + light)
    exact = G * np.where(y > 0.25, light * (0.5 - y), light * 0.25 + 1000.0 * (0.25 - y))
    rms = float(np.sqrt(np.mean(((p - exact) / bottom) ** 2)))
    row = rows(out)[-1]
    speed = float(row["max_speed"]) / (2 * math.sqrt(G * 0.5))
    weight = float(row["tank_fy"]) / -(G * 0.125 * (1000.0 + light))
    high, low = float(y[kind == 0].max()), float(y[kind == 1].min())
    ok = rms < PRESSURE and speed < SPEED and abs(weight - 1) < WEIGHT and high < 0.26 and low > 0.24
    return ok, (
        f"pressure {100 * rms:.2f} % of that at the bottom (band {100 * PRESSURE:.0f} %), fastest particle {100 * speed:.2f} % of 2 sqrt(g H) (band {100 * SPEED:.0f} %), "
        f"weight on the tank {100 * (weight - 1):+.2f} % (band {100 * WEIGHT:.0f} %), water up to {1e3 * high:.1f} mm, the other fluid down to {1e3 * low:.1f} mm (surface at 250, band 10)"
    )


def mode(out):
    """Period (s) of the first mode from its passes through zero, and its height after a period over that at the start."""
    from tools.plot.sph import first_mode

    t, a = first_mode(str(out))
    zeros = [t[k - 1] + (t[k] - t[k - 1]) * a[k - 1] / (a[k - 1] - a[k]) for k in range(1, len(t)) if a[k - 1] * a[k] < 0]
    if len(zeros) < 4:
        raise ValueError(f"{len(zeros)} passes through zero")
    period = 2 * (zeros[-1] - zeros[0]) / (len(zeros) - 1)
    after = max(h for s, h in zip(t, a) if abs(s - period) < 0.25 * period)
    return period, after / a[0]


def sloshing(out, light, name):
    """Sloshing under a gas: (passed, text)."""
    k = math.pi
    exact = 2 * math.pi / math.sqrt(G * k * (1000.0 - light) / ((1000.0 + light) / math.tanh(0.5 * k)))
    period, height = mode(out)
    # under the heavy gas only the period counts: the loss there is a stated
    # limit of the method (step 40, findings of S8); stage S11 cures it with
    # a reference density, checked by tools/check/sph_reference.py
    air = light < 100.0
    ok = abs(period / exact - 1) < PERIOD and height < 1.02 and (height > HEIGHT or not air)
    band = f"at least {100 * HEIGHT:.0f} %" if air else "no band: a stated limit of the method"
    return ok, f"period {period:.3f} s, linear theory {exact:.3f} s ({100 * (period / exact - 1):+.1f} %, band {100 * PERIOD:.0f} %), height after a period {100 * height:.0f} % of the start ({band})"


def run(name, backend, foehn, end=None):
    """A run of a case with its second fluid; returns its folder, or None."""
    file, light, viscosity, whole = RUNS[name]
    end = end or whole
    label = re.sub("[^a-z0-9]+", "-", name.lower()) + ("" if backend == "cpu" else f"-{backend}") + ("" if end == whole else f"-{end:g}s")
    out = WORK / label
    text = (CASES / file).read_text(encoding="utf-8").replace("\r\n", "\n")
    for pattern, value in (
        (r"(?ms)(^\[fluids\.\w+\]\ndensity = )\S+", rf"\g<1>{light!r}"),
        (r"(?ms)(^\[fluids\.\w+\]\ndensity = \S+\nviscosity = )\S+", rf"\g<1>{viscosity!r}"),
        (r"(?m)^end = \S+", f"end = {end!r}"),
    ):
        text, n = re.subn(pattern, value, text)
        if n != 1:
            raise ValueError(f"{file}: {n} lines for `{pattern}`")
    case = WORK / f"{label}.toml"
    case.write_text(text + f'\n[run]\nbackend = "{backend}"\n', encoding="utf-8")
    given = WORK / f"{label}.json"
    given.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")

    def judge(_):
        s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
        speed = f"{s['particles']:,} particles, {s['particle_steps_per_second'] / 1e6:.2f} M particle steps/s"
        if end != whole:
            return s["lost"] == 0, f"{s['steps']:,} steps to {end:g} s; {speed}"
        ok, text = layers(out, light) if file.startswith("two") else sloshing(out, light, name)
        return ok and s["lost"] == 0, f"{text}; {speed}"

    shown = name + ("" if backend == "cpu" else f", {backend}") + ("" if end == whole else f", {end:g} s")
    ok = step(shown, [foehn, "call", "sph.run", "--input", given, "--json"], judge)
    return out if ok or (out / "sph.csv").exists() else None


def same(name, cpu, gpu):
    """The last monitor rows of a CPU and a GPU run: the largest difference of the loads and energies."""
    a, b = rows(cpu)[-1], rows(gpu)[-1]
    keys = [k for k in a if re.search(r"_[ft][xyz]$", k) or k.endswith("_energy")]
    scale = max(abs(float(a[k])) for k in keys if re.search(r"_[ft][xyz]$", k))
    worst = max((abs(float(a[k]) - float(b[k])) / (scale if re.search(r"_[ft][xyz]$", k) else abs(float(a[k])) + 1e-30), k) for k in keys)
    ok = a["step"] == b["step"] and worst[0] < 0.01
    report(ok, f"same flow, {name}", f"{a['step']} and {b['step']} steps, largest difference {100 * worst[0]:.3f} % ({worst[1]}, band 1 %)")


def gear(backend, foehn, size, end, fresh):
    """The gear in oil with and without air: the torque of the last turn."""
    from tools.check import sph_gear

    sph_gear.FOEHN = Path(foehn)
    sph_gear.WORK.mkdir(parents=True, exist_ok=True)
    rpm, torque, outs = 1000, {}, {}
    for air in (True, False):
        before = len(sph_gear.results)
        r = sph_gear.run(backend, size, rpm, end, fresh, air)
        name = f"gear, {size * 1e3:g} mm" + (", with air" if air else ", without air")
        results.extend((name, ok) for ok in sph_gear.results[before:])
        if r:
            with (r["out"] / "sph.csv").open(encoding="utf-8") as f:
                part = [-float(q["gear_tz"]) for q in csv.DictReader(f) if float(q["time"]) > end - 60 / rpm]
            torque[air], outs[air] = sum(part) / len(part), r["out"]
    if len(torque) == 2:
        ratio = torque[True] / torque[False]
        report(
            abs(ratio - 1) <= TORQUE,
            "gear, torque with air",
            f"{torque[True]:.3f} N m over the last turn with air, {torque[False]:.3f} N m without: {100 * (ratio - 1):+.0f} % (band {100 * TORQUE:.0f} %)",
        )
        picture = WORK / "pictures" / "sph_gear_in_oil_and_air.png"
        step("picture of the gear in air", [sys.executable, "-m", "tools.plot.sph", "air", picture, outs[True], outs[False]], lambda _: (picture.exists(), picture.name))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cpu", choices=["cpu", "cuda", "hip", "cpu-kernels"])
    p.add_argument("--only", default="", help="run only the steps whose name holds one of these words (commas)")
    p.add_argument("--gear", type=float, metavar="SECONDS", help="also the gear in oil with and without air, for this time (0.135: two turns; 1.0: as tools/check/sph_gear.py)")
    p.add_argument("--size", type=float, default=2.0, help="particles at the teeth of the gear in mm")
    p.add_argument("--fresh", action="store_true", help="start the runs of the gear again")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    a = p.parse_args()
    only.extend(w.strip().lower() for w in a.only.split(",") if w.strip())
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"Several fluids as particles ({a.backend})")
    exe = "foehn.exe" if os.name == "nt" else "foehn"
    built = True
    if a.binary:
        cpu = foehn = a.binary.resolve()
    else:
        built = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda _: (True, "foehn built"))
        cpu = foehn = TARGET / "ci" / exe
    if a.backend != "cpu" and not a.binary:
        features = []
        if a.backend != "cpu-kernels":
            features = ["--features", a.backend]
            build = [sys.executable, "gpu/ptx-kernels/build.py"] + (["--amd"] if a.backend == "hip" else [])
            built &= step("build the kernels", build, lambda r: (True, r.stdout.strip().splitlines()[-1]))
        built &= step(f"build foehn, {a.backend}", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", *features], lambda _: (True, "foehn built"))
        foehn = TARGET / "release" / exe
    if not built:
        print(f"1 OF {len(results)} STEPS FAILED: the build")
        return 1
    step(
        "kernel test",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "--", "sph::tests::a_pair_of_two_fluids"],
        lambda r: (" 0 failed" in r.stdout and "1 passed" in r.stdout, "a pair of a liquid and a gas: equal and opposite forces, one fluid as before: 1 passed"),
    )
    outs = {name: run(name, a.backend, foehn) for name in RUNS if chosen(name)}
    if a.backend != "cpu":
        name = "sloshing under air"
        if chosen(name):
            first, second = run(name, "cpu", cpu, 0.3), run(name, a.backend, foehn, 0.3)
            if first and second:
                same(f"{name}, 0.3 s", first, second)
    for name, kind, file in (
        ("two layers, water under air", "layers", "sph_two_layers.png"),
        ("sloshing under air", "wave", "sph_sloshing_under_air.png"),
        ("sloshing under a heavy gas", "wave", "sph_sloshing_under_a_heavy_gas.png"),
    ):
        if outs.get(name):
            picture = WORK / "pictures" / file
            step(f"picture, {name}", [sys.executable, "-m", "tools.plot.sph", kind, picture, outs[name]], lambda _, p=picture: (p.exists(), p.name))
    if a.gear and chosen("gear"):
        gear(a.backend, foehn, a.size * 1e-3, a.gear, a.fresh)
    failed = [name for name, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed) + f" (logs: {WORK})")
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
