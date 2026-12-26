"""Surface tension between a liquid and a gas as particles: drops, a wall, a meniscus (step 40, stage S12).

    python3 tools/check/sph_gas_surface.py                    # on the CPU threads, a quarter of an hour
    python3 tools/check/sph_gas_surface.py --backend cuda     # on an NVIDIA GPU, and against the CPU
    python3 tools/check/sph_gas_surface.py --only wall
    python3 tools/check/sph_gas_surface.py --binary target/release/foehn   # with a foehn that is built already

With `[fluids]`, the surface tension of a liquid is a stress of the particles
at the surface, as pair forces between particles of one fluid that are equal
and opposite, and at a wall the force of Young's law where the surface meets
it (docs/requirements/step40-sph.md, stage S12). All runs are 2D, water and
air, with 20 particles over the 1 mm radius of a drop unless named:

- A drop at rest in air (examples/cases/sph/drop_in_air.toml): the pressure
  in it less that of the air over the last 4 ms within 15 % of s/R = 72 Pa,
  with 40 particles over the radius within 10 %; the drop stays within 10 um
  of its place.
- A drop that swings (drop_swings_in_air.toml): the period within 5 % of
  Rayleigh's 9.565 ms.
- Drops on a wall at 60, 90 and 120 degrees (drop_on_wall_in_air.toml): the
  angle of the circle through the surface, mean of the last 10 ms, within 10
  degrees.
- Water in a channel of 2 mm under air (meniscus_in_tube.toml) at 60, 90 and
  120 degrees: the angle of the circle through the surface within 10 degrees,
  and the pressure of the air less that of the water within 25 % of
  2 s cos(angle)/W = 36, 0 and -36 Pa (at 90 degrees within 9 Pa).
- In every run the single particles that left the liquid are at most 1 % of
  its particles.

The bands were fixed on 2026-12-26 before the first run that is judged.
Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs, runs and pictures: target/sph-gas-surface/.
The checks read the particle files: they need `pip install matplotlib h5py
numpy`.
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
WORK = TARGET / "sph-gas-surface"
CASES = ROOT / "examples/cases/sph"

SIGMA, WATER, GAS, RADIUS, HALF = 0.072, 1000.0, 1.2, 1.0e-3, 1.0e-3
# of the exact pressure jump of a drop with 20 and with 40 particles over the radius
JUMP = {20: 0.15, 40: 0.10}
# m; of the exact period; degrees; of the pressure jump at 60 degrees; of the liquid's particles
DRIFT, PERIOD, ANGLE, MENISCUS, STRAY = 10.0e-6, 0.05, 10.0, 0.25, 0.01

ANGLES = (60, 90, 120)
FINE = ((r"(?m)^spacing = \S+", "spacing = 2.5e-5"),)


def angle_of(want):
    return ((r"(?m)^contact_angle = \S+", f"contact_angle = {want}"),)


# name: case, changes of its text, end of the run (None: that of the case), what is judged
RUNS = {
    "drop at rest": ("drop_in_air.toml", (), None, ("rest", 20)),
    "drop at rest, 40 per radius": ("drop_in_air.toml", FINE, 0.006, ("rest", 40)),
    "drop swings": ("drop_swings_in_air.toml", (), None, ("swing",)),
    **{f"drop on a wall, {a} degrees": ("drop_on_wall_in_air.toml", angle_of(a), None, ("wall", a)) for a in ANGLES},
    **{f"meniscus, {a} degrees": ("meniscus_in_tube.toml", angle_of(a), None, ("meniscus", a)) for a in ANGLES},
}


def late(out, span):
    """The particle files of the last `span` seconds of a run."""
    from tools.plot.sph import frames

    files = frames(str(out))
    return [(t, path) for t, path in files if t > files[-1][0] - span + 1e-12]


def at_rest(out, per_radius):
    """A drop at rest in air: (passed, text)."""
    import numpy as np

    from tools.plot.sph import frames, phases, read, strays

    files = frames(str(out))
    jumps = []
    for _, path in late(out, 4.0e-3):
        p = read(path, "pressure")[2]
        x, _, liquid, gas = phases(path)
        centre = x[liquid].mean(axis=0)
        from_centre = np.linalg.norm(x - centre, axis=1)
        jumps.append(float(p[liquid & (from_centre < 0.5 * RADIUS)].mean() - p[gas & (from_centre > 1.6 * RADIUS)].mean()))
    x0, _, liquid0, _ = phases(files[0][1])
    x, _, liquid, _ = phases(files[-1][1])
    drift = float(np.linalg.norm(x[liquid].mean(axis=0) - x0[liquid0].mean(axis=0)))
    dx = RADIUS / per_radius
    lost = int(strays(x[liquid, :2], dx).sum())
    jump, exact = sum(jumps) / len(jumps), SIGMA / RADIUS
    ok = abs(jump / exact - 1) < JUMP[per_radius] and drift < DRIFT and lost <= STRAY * liquid.sum()
    return ok, (
        f"pressure in the drop over that of the air {jump:.1f} Pa, exact {exact:.1f} Pa ({100 * (jump / exact - 1):+.1f} %, band {100 * JUMP[per_radius]:.0f} %), "
        f"the drop moved {1e6 * drift:.1f} um (band {1e6 * DRIFT:.0f}), {lost} of {int(liquid.sum())} particles left it"
    )


def swings(out):
    """A drop that swings in air: (passed, text)."""
    from tools.plot.sph import swing_fit, swing_of, swing_period

    time, shape, dim, radius, density, count = swing_of(str(out))
    exact = swing_period(dim, SIGMA, density + GAS, radius)
    period, damping, _, misfit = swing_fit(time, shape, exact)
    ok = abs(period / exact - 1) < PERIOD
    return ok, (
        f"period of the first two swings {1e3 * period:.3f} ms, exact {1e3 * exact:.3f} ms ({100 * (period / exact - 1):+.1f} %, band {100 * PERIOD:.0f} %), "
        f"damping {damping:.1f} /s, misfit {100 * misfit:.1f} % of the swing"
    )


def on_wall(out, want):
    """A drop on a wall in air: (passed, text)."""
    from tools.plot.sph import cap_of

    caps = [cap_of(path) for _, path in late(out, 1.0e-2)]
    angle = sum(c["angle"] for c in caps) / len(caps)
    lost, count = max(c["strays"] for c in caps), caps[-1]["particles"]
    ok = abs(angle - want) < ANGLE and lost <= STRAY * count
    return ok, f"angle {angle:.1f} degrees over the last 10 ms, asked {want} (band {ANGLE:.0f}), at most {lost} of {count} particles left the drop"


def meniscus(out, want):
    """Water in a channel under air: (passed, text)."""
    from tools.plot.sph import jump_of, meniscus_of

    files = late(out, 1.0e-2)
    shapes = [meniscus_of(path, HALF) for _, path in files]
    angle = sum(s["angle"] for s in shapes) / len(shapes)
    jump = sum(jump_of(path, HALF) for _, path in files) / len(files)
    exact = SIGMA * math.cos(math.radians(want)) / HALF
    band = MENISCUS * SIGMA * math.cos(math.radians(60)) / HALF
    if want != 90:
        band = MENISCUS * abs(exact)
    lost, count = max(s["strays"] for s in shapes), shapes[-1]["particles"]
    ok = abs(angle - want) < ANGLE and abs(jump - exact) < band and lost <= STRAY * count
    return ok, (
        f"angle {angle:.1f} degrees over the last 10 ms, asked {want} (band {ANGLE:.0f}), air over water {jump:.1f} Pa, "
        f"exact {exact if want != 90 else 0.0:.1f} Pa (band {band:.0f} Pa), at most {lost} of {count} particles left the water"
    )


def run(name, backend, foehn, end=None):
    """A run of a case with its changes; returns its folder, or None."""
    file, changes, span, judged = RUNS[name]
    text = (CASES / file).read_text(encoding="utf-8").replace("\r\n", "\n")
    whole = span or float(re.search(r"(?m)^end = (\S+)", text).group(1))
    stop = end or whole
    label = re.sub("[^a-z0-9]+", "-", name.lower()) + ("" if backend == "cpu" else f"-{backend}") + ("" if stop == whole else f"-{stop:g}s")
    out = WORK / label
    for pattern, value in [*changes, (r"(?m)^end = \S+", f"end = {stop!r}")]:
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
        if stop != whole:
            return s["lost"] == 0, f"{s['steps']:,} steps to {stop:g} s; {speed}"
        kind, *given_value = judged
        ok, what = {"rest": at_rest, "swing": swings, "wall": on_wall, "meniscus": meniscus}[kind](out, *given_value)
        return ok and s["lost"] == 0, f"{what}; {speed}"

    shown = name + ("" if backend == "cpu" else f", {backend}") + ("" if stop == whole else f", {stop:g} s")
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
    print(f"Surface tension between a liquid and a gas as particles ({a.backend})")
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
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "--", "sph::tests::a_skin_keeps_the_momentum"],
        lambda r: (" 0 failed" in r.stdout and "1 passed" in r.stdout, "the surface forces add up to what they put on the walls: 1 passed"),
    )
    outs = {name: run(name, a.backend, foehn) for name in RUNS if chosen(name)}
    if a.backend != "cpu":
        name = "drop on a wall, 60 degrees"
        if chosen(name):
            # (short: after 2 ms rounding differences grow tenfold in every 0.1 ms)
            first, second = run(name, "cpu", cpu, 2.0e-3), run(name, a.backend, foehn, 2.0e-3)
            if first and second:
                fluids.same(f"{name}, 2 ms", first, second)
    walls = [outs.get(f"drop on a wall, {a} degrees") for a in ANGLES]
    tubes = [outs.get(f"meniscus, {a} degrees") for a in ANGLES]
    if all(walls) and all(tubes):
        picture = WORK / "pictures" / "sph_surface_in_air.png"
        given = [f"{a}={out}" for a, out in zip(ANGLES, walls)] + [f"{a}={out}" for a, out in zip(ANGLES, tubes)]
        step("picture of the walls", [sys.executable, "-m", "tools.plot.sph", "contact", picture, *given], lambda _: (picture.exists(), picture.name))
    if outs.get("drop swings"):
        picture = WORK / "pictures" / "sph_drop_swings_in_air.png"
        step("picture of the swing", [sys.executable, "-m", "tools.plot.sph", "swing", picture, outs["drop swings"]], lambda _: (picture.exists(), picture.name))
    failed = [name for name, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed) + f" (logs: {WORK})")
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if fluids.only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
