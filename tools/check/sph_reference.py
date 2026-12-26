"""Particles in a full container over a reference density: fluids at rest, sloshing under a heavy gas (step 40, stage S11).

    python3 tools/check/sph_reference.py                    # on the CPU threads, some minutes
    python3 tools/check/sph_reference.py --backend cuda     # on an NVIDIA GPU, and against the CPU
    python3 tools/check/sph_reference.py --only sloshing
    python3 tools/check/sph_reference.py --binary target/release/foehn   # with a foehn that is built already

`sph.reference_density` counts the pressure of the particles from the weight
of a fluid of that density: every fluid feels its weight less that of the
reference, the walls get the weight of the reference back, and the particle
files hold the whole pressure. The lightest fluid of a full container then
stands under the start pressure of the container alone, not under its own
weight. `start = "shaken"` takes the particles off the rows of the lattice
before they are packed.

- Fluids at rest in a closed tank for 2 s (examples/cases/sph/
  two_layers.toml): water under oil over the density of the oil, and the tank
  full of water over the density of the water. The whole pressure within 2 %
  of that at the bottom (rms), no particle faster than 3 % of 2 sqrt(g H),
  the tank carries the whole weight within 3 %, and the surface between the
  two stays within one spacing: the bands of the layers without a reference
  density (tools/check/sph_fluids.py).
- Water sloshes under a gas a fifth as heavy in a closed tank
  (sloshing_heavy_gas.toml): the period of the first mode within 3 % of the
  linear theory of two fluids, and the height after one period above 85 % of
  that at the start. The same case without the two keys (72 %, the limit
  that stage S8 stated) and with the reference density alone (84 %) are
  printed for the parts of the cure; only their periods are judged.
- Water sloshes under air over the density of the air, from a shaken start:
  the bands of the heavy gas.

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs, runs and pictures: target/sph-reference/. The
checks read the particle files: they need `pip install matplotlib h5py numpy`.
"""

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tools.check import sph_fluids as fluids  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-reference"
CASES = ROOT / "examples/cases/sph"
G = fluids.G
# the bands of tools/check/sph_fluids.py
PRESSURE, SPEED, WEIGHT, PERIOD = fluids.PRESSURE, fluids.SPEED, fluids.WEIGHT, fluids.PERIOD
# least height after a period over that at the start (maintainer's band of 2026-12-25)
HEIGHT = 0.85

OIL = [(r"(?ms)(^\[fluids\.\w+\]\ndensity = )\S+\nviscosity = \S+", r"\g<1>900.0\nviscosity = 0.03")]
ONE = [(r"(?ms)^# a further fluid.*?^viscosity = \S+\n\n", ""), (r'(?m)^fluid = "air"\n', "")]
OVER = r"(?m)^(gravity = .*\n)"
PRESSED = r"(?m)^(viscosity = 1.0e-3\n)"
KEYS = r'(?m)^start = "shaken"\nreference_density = 200.0\n'
START = r"(?ms)^# the pressure of the full tank.*?^pressure = 100.0\n"
# name: case, changes of its text, density of the second fluid, start pressure (Pa), judged height
RUNS = {
    "two layers over the density of the oil": ("two_layers.toml", OIL + [(OVER, r"\1reference_density = 900.0\n"), (PRESSED, r"\1pressure = 100.0\n")], 900.0, 100.0, None),
    "water alone over its own density": ("two_layers.toml", ONE + [(OVER, r"\1reference_density = 1000.0\n"), (PRESSED, r"\1pressure = 100.0\n")], 1000.0, 100.0, None),
    "sloshing as before, without both": ("sloshing_heavy_gas.toml", [(KEYS, ""), (START, "")], 200.0, 0.0, False),
    "sloshing, reference density alone": ("sloshing_heavy_gas.toml", [(r'(?m)^start = "shaken"\n', "")], 200.0, 100.0, False),
    "sloshing under the heavy gas": ("sloshing_heavy_gas.toml", [], 200.0, 100.0, True),
    "sloshing under air": ("sloshing_heavy_gas.toml", [(r"(?m)^reference_density = 200.0\n", "reference_density = 1.2\n"), (START, ""), (r"(?ms)(^\[fluids\.\w+\]\ndensity = )\S+", r"\g<1>1.2")], 1.2, 0.0, True),
}


def at_rest(out, light, pressure):
    """Fluids at rest in the tank of two_layers.toml: (passed, text)."""
    import h5py
    import numpy as np

    with (out / "series.json").open(encoding="utf-8") as f:
        last = json.load(f)["entries"][-1]
    with h5py.File(out / last["files"]["particles"], "r") as f:
        data = f["VTKHDF/PointData"]
        fluid = data["kind"][:] == 0
        y, p = f["VTKHDF/Points"][:][fluid, 1], data["pressure"][:][fluid]
        kind = data["fluid"][:][fluid] if "fluid" in data else None
    bottom = G * 0.25 * (1000.0 + light)
    exact = pressure + G * np.where(y > 0.25, light * (0.5 - y), light * 0.25 + 1000.0 * (0.25 - y))
    rms = float(np.sqrt(np.mean(((p - exact) / bottom) ** 2)))
    row = fluids.rows(out)[-1]
    speed = float(row["max_speed"]) / (2 * math.sqrt(G * 0.5))
    weight = float(row["tank_fy"]) / -(G * 0.125 * (1000.0 + light))
    ok = rms < PRESSURE and speed < SPEED and abs(weight - 1) < WEIGHT
    text = (
        f"whole pressure {100 * rms:.2f} % of that at the bottom (band {100 * PRESSURE:.0f} %), fastest particle {100 * speed:.2f} % of 2 sqrt(g H) (band {100 * SPEED:.0f} %), "
        f"weight on the tank {100 * (weight - 1):+.2f} % (band {100 * WEIGHT:.0f} %)"
    )
    if kind is not None:
        high, low = float(y[kind == 0].max()), float(y[kind == 1].min())
        ok = ok and high < 0.26 and low > 0.24
        text += f", water up to {1e3 * high:.1f} mm, the oil down to {1e3 * low:.1f} mm (surface at 250, band 10)"
    return ok, text


def sloshing(out, light, judged):
    """Sloshing under a gas: (passed, text); the height counts when `judged`."""
    k = math.pi
    exact = 2 * math.pi / math.sqrt(G * k * (1000.0 - light) / ((1000.0 + light) / math.tanh(0.5 * k)))
    period, height = fluids.mode(out)
    ok = abs(period / exact - 1) < PERIOD and height < 1.02 and (height > HEIGHT or not judged)
    band = f"at least {100 * HEIGHT:.0f} %" if judged else "not judged: shown for the parts of the cure"
    return ok, f"period {period:.3f} s, linear theory {exact:.3f} s ({100 * (period / exact - 1):+.1f} %, band {100 * PERIOD:.0f} %), height after a period {100 * height:.1f} % of the start ({band})"


def run(name, backend, foehn, end=None):
    """A run of a case with its changes; returns its folder, or None."""
    file, changes, light, pressure, judged = RUNS[name]
    text = (CASES / file).read_text(encoding="utf-8").replace("\r\n", "\n")
    whole = float(re.search(r"(?m)^end = (\S+)", text).group(1))
    end = end or whole
    label = re.sub("[^a-z0-9]+", "-", name.lower()) + ("" if backend == "cpu" else f"-{backend}") + ("" if end == whole else f"-{end:g}s")
    out = WORK / label
    for pattern, value in [*changes, (r"(?m)^end = \S+", f"end = {end!r}")]:
        text, n = re.subn(pattern, value, text)
        if n != 1:
            raise ValueError(f"{file}: {n} places for `{pattern}`")
    case = WORK / f"{label}.toml"
    case.write_text(text + f'\n[run]\nbackend = "{backend}"\n', encoding="utf-8")
    given = WORK / f"{label}.json"
    given.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")

    def judge(_):
        s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
        speed = f"{s['particles']:,} particles, {s['particle_steps_per_second'] / 1e6:.2f} M particle steps/s"
        if end != whole:
            return s["lost"] == 0, f"{s['steps']:,} steps to {end:g} s; {speed}"
        ok, text = at_rest(out, light, pressure) if judged is None else sloshing(out, light, judged)
        return ok and s["lost"] == 0, f"{text}; {speed}"

    shown = name + ("" if backend == "cpu" else f", {backend}") + ("" if end == whole else f", {end:g} s")
    ok = fluids.step(shown, [foehn, "call", "sph.run", "--input", given, "--json"], judge)
    return out if ok or (out / "sph.csv").exists() else None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cpu", choices=["cpu", "cuda", "hip", "cpu-kernels"])
    p.add_argument("--only", default="", help="run only the steps whose name holds one of these words (commas)")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    a = p.parse_args()
    fluids.WORK = WORK
    fluids.only.extend(w.strip().lower() for w in a.only.split(",") if w.strip())
    step, chosen, results = fluids.step, fluids.chosen, fluids.results
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"Particles over a reference density ({a.backend})")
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
        lambda r: (" 0 failed" in r.stdout and "1 passed" in r.stdout, "the weight a fluid has over a reference density, equal and opposite pair forces: 1 passed"),
    )
    outs = {name: run(name, a.backend, foehn) for name in RUNS if chosen(name)}
    if a.backend != "cpu":
        name = "sloshing under the heavy gas"
        if chosen(name):
            first, second = run(name, "cpu", cpu, 0.3), run(name, a.backend, foehn, 0.3)
            if first and second:
                fluids.same(f"{name}, 0.3 s", first, second)
    wave = [outs.get(name) for name in ("sloshing under the heavy gas", "sloshing, reference density alone", "sloshing as before, without both")]
    if all(wave):
        picture = WORK / "pictures" / "sph_sloshing_heavy_gas.png"
        step("picture of the wave", [sys.executable, "-m", "tools.plot.sph", "heavy", picture, *wave], lambda _: (picture.exists(), picture.name))
        picture = WORK / "pictures" / "sph_shaken_start.png"
        step("picture of the starts", [sys.executable, "-m", "tools.plot.sph", "shaken", picture, *wave], lambda _, p=picture: (p.exists(), p.name))
    failed = [name for name, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed) + f" (logs: {WORK})")
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if fluids.only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
