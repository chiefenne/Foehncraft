"""The wall friction of the particle solver on a turning disc (step 40, stage S7).

    python3 tools/check/sph_disc.py                    # on the CPU threads
    python3 tools/check/sph_disc.py --backend cuda     # on an NVIDIA GPU, and against the CPU
    python3 tools/check/sph_disc.py --only housing
    python3 tools/check/sph_disc.py --particles 24     # 24 instead of 16 on the radius

A disc of the radius a turns at omega in a closed housing, with a gap of
0.25 a to the lid (examples/cases/sph/disc_in_housing.toml). The boundary
layers are thinner than the particles: the torque is the work of the wall
function alone. Four runs, C_m = 2 M / (0.5 rho omega^2 a^5) with the torque
M of one side of the disc:

- a laminar disc in oil at rest (Re = omega a^2 / nu = 1e4) and under oil
  that turns at 0.313 of its rate (Re = 1e5), against the exact similarity
  solutions of the Navier-Stokes equations for the swirl of the oil in the
  run (von Karman 1921 for oil at rest; the table below is from
  tools/verification/sph_turning_layers.py): within 5 %;
- the disc in the housing with a thin oil (Re = 1e5) and with water
  (Re = 1e6), against the fits of the torques that Daily & Nece (1960,
  J. Basic Eng. 82) measured: within 10 %, with the torques of disc and
  housing in balance within 5 % (the liquid starts near the swirl of the
  balance; from rest it takes about 40 turns).

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs, runs and pictures: target/sph-disc/. The
pictures and the swirl of the oil need `pip install matplotlib h5py numpy`.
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
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-disc"
CASE = ROOT / "examples/cases/sph/disc_in_housing.toml"

A, OMEGA, RHO, GAP = 0.1, 100.0, 1000.0, 0.025
# C_m of the two sides for the torque of one
UNIT = 0.25 * RHO * OMEGA**2 * A**5

# name: viscosity (Pa s), rate of the liquid at the start (rad/s), end (s), reference
RUNS = {
    "disc in oil at rest": (0.1, 0.0, 0.06, "exact"),
    "disc under turning oil": (0.01, 31.3, 0.06, "exact"),
    "housing, thin oil": (0.01, 42.0, 0.15, "measured"),
    "housing, water": (0.001, 40.0, 0.15, "measured"),
}

# -G'(0) / (1 - K) of the similarity solution of a disc under a liquid that
# turns at K of its rate: the shear stress is this times
# mu (1 - K) omega r sqrt(omega / nu)
SLOPE = [(0.0, 0.6159), (0.1, 0.6684), (0.2, 0.7151), (0.313, 0.7632), (0.4, 0.7978), (0.5, 0.8354), (0.6, 0.8711)]

results = []
only = []
# of every run: Reynolds number, C_m of the disc and of the housing, the reference
numbers = {}


def step(name, command, judge):
    """Runs a command; `judge` turns its output into (passed, text)."""
    if only and not any(word in name.lower() for word in only):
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
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:<32} {text}  [{time.time() - t0:.0f} s]" + ("" if ok else f"   -> {log}"), flush=True)
    return ok


def exact(swirl, reynolds):
    """C_m of the two sides of a laminar disc under a liquid that turns at `swirl` of its rate."""
    for (k0, s0), (k1, s1) in zip(SLOPE, SLOPE[1:]):
        if swirl <= k1 or k1 == SLOPE[-1][0]:
            slope = s0 + (s1 - s0) * (swirl - k0) / (k1 - k0)
            return 2 * math.pi * (1 - swirl) * slope / math.sqrt(reynolds)
    raise ValueError(swirl)


def measured(reynolds):
    """Daily & Nece: the larger of the laminar and the turbulent fit for layers apart."""
    g = (GAP / A) ** 0.1
    return max(3.70 * g / reynolds**0.5, 0.102 * g / reynolds**0.2)


def torques(out, since):
    """Means of C_m of the disc and of the housing after `since`."""
    with (out / "sph.csv").open(encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if float(r["time"]) > since]
    mean = lambda key: sum(float(r[key]) for r in rows) / len(rows)
    return -mean("rotor_tz") / UNIT, mean("housing_tz") / UNIT


def swirl(out, since, spacing):
    """The rate at which the liquid away from the walls turns, over that of the disc."""
    import h5py
    import numpy as np

    with (out / "series.json").open(encoding="utf-8") as f:
        entries = [e for e in json.load(f)["entries"] if e["time"] > since - 1e-9]
    rates = []
    for e in entries:
        with h5py.File(out / e["files"]["particles"], "r") as f:
            x, v, kind = f["VTKHDF/Points"][:], f["VTKHDF/PointData/velocity"][:], f["VTKHDF/PointData/kind"][:]
        r2 = x[:, 0] ** 2 + x[:, 1] ** 2
        core = (kind == 0) & (x[:, 2] > spacing) & (x[:, 2] < GAP - spacing) & (r2 > (0.3 * A) ** 2) & (r2 < (0.9 * A) ** 2)
        rates.append(np.sum(x[core, 0] * v[core, 1] - x[core, 1] * v[core, 0]) / np.sum(r2[core]) / OMEGA)
    return sum(rates) / len(rates)


def run(name, backend, spacing):
    """A run of the disc; returns its folder, or None."""
    viscosity, start, end, reference = RUNS[name]
    label = re.sub("[^a-z0-9]+", "-", name.lower()) + ("" if backend == "cpu" else f"-{backend}")
    out = WORK / label
    text = CASE.read_text(encoding="utf-8")
    edits = (
        (r"^spacing = \S+", f"spacing = {spacing}"),
        (r"^viscosity = \S+", f"viscosity = {viscosity}"),
        (r"^omega = \[0\.0, 0\.0, 40\.0\]", f"omega = [0.0, 0.0, {start}]"),
        (r"^end = \S+", f"end = {end}"),
        (r"^particles_every = \S+", "particles_every = 0.01"),
    )
    for pattern, value in edits:
        text, n = re.subn(f"(?m){pattern}", value, text)
        if n != 1:
            raise ValueError(f"{CASE}: {n} lines for `{pattern}`")
    case = WORK / f"{label}.toml"
    case.write_text(text + f'\n[run]\nbackend = "{backend}"\n', encoding="utf-8")
    given = WORK / f"{label}.json"
    given.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")
    reynolds = RHO * OMEGA * A**2 / viscosity

    def judge(_):
        s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
        speed = f"{s['particles']:,} particles, {s['particle_steps_per_second'] / 1e6:.2f} M particle steps/s"
        if reference == "exact":
            disc, _ = torques(out, end * 2 / 3)
            turns = swirl(out, end * 2 / 3, spacing)
            want = exact(turns, reynolds)
            numbers[name] = {"reynolds": reynolds, "disc": disc, "reference": want, "kind": reference, "swirl": turns, "particles": round(A / spacing)}
            ok = abs(disc / want - 1) < 0.05
            return ok and s["lost"] == 0, f"C_m {disc:.5f}, exact {want:.5f} with the oil at {turns:.3f} of the disc ({100 * (disc / want - 1):+.1f} %, band 5 %); {speed}"
        disc, housing = torques(out, end / 2)
        want = measured(reynolds)
        numbers[name] = {"reynolds": reynolds, "disc": disc, "housing": housing, "reference": want, "kind": reference, "particles": round(A / spacing)}
        ok = abs(disc / want - 1) < 0.10 and abs(housing / disc - 1) < 0.05
        return ok and s["lost"] == 0, (
            f"C_m {disc:.5f}, measured {want:.5f} ({100 * (disc / want - 1):+.1f} %, band 10 %), "
            f"housing {100 * (housing / disc - 1):+.1f} % of the disc (band 5 %); {speed}"
        )

    foehn = TARGET / ("ci" if backend == "cpu" else "release") / ("foehn.exe" if os.name == "nt" else "foehn")
    ok = step(name if backend == "cpu" else f"{name}, {backend}", [foehn, "call", "sph.run", "--input", given, "--json"], judge)
    return out if ok or (out / "sph.csv").exists() else None


def same(name, cpu, gpu):
    """The last monitor rows of a CPU and a GPU run: the largest difference of the loads."""
    rows = []
    for out in (cpu, gpu):
        with (out / "sph.csv").open(encoding="utf-8") as f:
            rows.append(list(csv.DictReader(f))[-1])
    a, b = rows
    keys = [k for k in a if re.search(r"_[ft][xyz]$", k) or k.endswith("_energy")]
    scale = max(abs(float(a[k])) for k in keys if re.search(r"_[ft][xyz]$", k))
    worst = max((abs(float(a[k]) - float(b[k])) / (scale if re.search(r"_[ft][xyz]$", k) else abs(float(a[k])) + 1e-30), k) for k in keys)
    ok = a["step"] == b["step"] and worst[0] < 0.01
    results.append((f"same flow, {name}", ok))
    print(f"{'PASS' if ok else 'FAIL'}  {f'same flow, {name}':<32} {a['step']} and {b['step']} steps, largest difference {100 * worst[0]:.3f} % ({worst[1]})  [0 s]", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cpu", choices=["cpu", "cuda", "hip", "cpu-kernels"])
    p.add_argument("--particles", type=int, default=16, help="particles on the radius of the disc")
    p.add_argument("--only", default="", help="run only the steps whose name holds one of these words (commas)")
    a = p.parse_args()
    only.extend(w.strip().lower() for w in a.only.split(",") if w.strip())
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    spacing = A / a.particles
    print(f"Wall friction of the particle solver on a turning disc ({a.backend}, {a.particles} particles on the radius)")
    built = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda _: (True, "foehn built"))
    if a.backend != "cpu":
        features = []
        if a.backend != "cpu-kernels":
            features = ["--features", a.backend]
            build = [sys.executable, "gpu/ptx-kernels/build.py"] + (["--amd"] if a.backend == "hip" else [])
            built &= step("build the kernels", build, lambda r: (True, r.stdout.strip().splitlines()[-1]))
        built &= step(f"build foehn, {a.backend}", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", *features], lambda _: (True, "foehn built"))
    if not built:
        print(f"1 OF {len(results)} STEPS FAILED: the build")
        return 1
    step(
        "kernel tests",
        ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "--", "sph::tests::the_layer", "sph::tests::spin", "sph::tests::the_wall_law"],
        lambda r: (" 0 failed" in r.stdout and "3 passed" in r.stdout, "the layers of turning walls and liquids, the spin of the liquid, the law of the wall: 3 passed"),
    )
    outs = {}
    for name in RUNS:
        if not only or any(word in name.lower() for word in only):
            outs[name] = run(name, a.backend, spacing)
    if a.backend != "cpu":
        name = "disc under turning oil"
        if outs.get(name) and (not only or any(word in name for word in only)):
            cpu = run(name, "cpu", spacing)
            if cpu:
                same(name, cpu, outs[name])
    for name, kind in (("housing, water", "disc"), ("housing, thin oil", "disc")):
        if outs.get(name):
            picture = WORK / "pictures" / f"sph_disc_{'water' if 'water' in name else 'oil'}.png"
            reynolds = RHO * OMEGA * A**2 / RUNS[name][0]
            step(f"picture {name}", [sys.executable, "-m", "tools.plot.sph", kind, picture, outs[name], reynolds], lambda _, p=picture: (p.exists(), p.name))
    if len(numbers) == len(RUNS):
        (WORK / "torques.json").write_text(json.dumps(numbers, indent=1), encoding="utf-8")
        picture = WORK / "pictures" / "sph_disc_torques.png"
        step("picture of the torques", [sys.executable, "-m", "tools.plot.sph", "torques", picture, WORK], lambda _: (picture.exists(), picture.name))
    failed = [name for name, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed) + f" (logs: {WORK})")
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
