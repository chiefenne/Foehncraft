"""Nozzles of the particle solver: a falling jet, a row of nozzles that moves over a plate (step 42, stage PO2).

    python3 tools/check/sph_nozzles.py                    # on the CPU threads, some minutes
    python3 tools/check/sph_nozzles.py --backend cuda     # on an NVIDIA GPU, and against the CPU
    python3 tools/check/sph_nozzles.py --only jet
    python3 tools/check/sph_nozzles.py --binary target/release/foehn       # with a foehn that is built already

- A jet of water falls out of a round nozzle of 10 mm
  (examples/cases/sph/falling_jet.toml): the mass that came out is the
  integral of the flow to one layer of particles; the particles that are
  free and those that left the domain are that mass to one layer; at 30,
  50, 70 and 90 mm the mean speed lies within 3 % of sqrt(u0^2 + 2 g z), the
  cross section (2 pi times the median of r^2, which single drops beside the
  jet do not change) within 8 % of the flow over that speed, and the flow
  through the slice within 3 % of that of the nozzle. Nearer than three
  diameters to the opening the slender jet of that formula does not hold:
  the liquid that starts to draw in is under suction and pulls back what
  falls.
- A row of three nozzles pours a thick liquid onto a plate along a path
  (examples/cases/sph/pour_row_on_plate.toml): the mass as above, no
  particle lost, and the plate bears the weight of the liquid within 3 %
  at the end.
- With a GPU backend (or cpu-kernels) both again, and against the CPU run:
  the mass on the plate the same to a layer, the extents of the liquid to
  two spacings, the load to 2 %.

Every step prints PASS or FAIL, its numbers and its seconds; the last line
is "ALL N STEPS PASSED". Logs and runs: target/sph-nozzles/. The check reads
the particle files: it needs `pip install h5py numpy matplotlib`.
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
WORK = TARGET / "sph-nozzles"
CASES = ROOT / "examples/cases/sph"
JET, ROW = "falling jet", "row of nozzles over a plate"
RUNS = {JET: "falling_jet.toml", ROW: "pour_row_on_plate.toml"}
GRAVITY = 9.81
SPEED, AREA, FLOW, LOAD = 0.03, 0.08, 0.03, 0.03

results = []
only = []


def chosen(name):
    return not only or any(word in name.lower() for word in only)


def report(ok, name, text, seconds=0.0, log=None):
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:<42} {text}  [{seconds:.0f} s]" + ("" if ok or log is None else f"   -> {log}"), flush=True)
    return ok


def step(name, command, judge):
    """Runs a command; `judge` turns its output into (passed, text)."""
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


def mass_of(out, name):
    """The mass poured, asked and left (kg), that of the free particles and
    of a layer of all openings."""
    from tools.plot.sph import frames, read

    s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]["poured"]
    x, liquid, nozzle, density, volume = read(frames(str(out))[-1][1], "nozzle", "density", "volume")
    one = float((density * volume)[liquid].mean())
    sites = {JET: 79, ROW: 3 * 20}[name]
    return s, one * int((nozzle[liquid] == 0).sum()), one * sites


def jet(out):
    """The falling jet: (passed, text)."""
    import numpy as np

    from tools.plot.sph import frames, read

    s, free, layer = mass_of(out, JET)
    ok = abs(s["poured"] - s["asked"]) <= layer and abs(free + s["left"] - s["poured"]) <= 1.001 * layer
    text = f"poured {1e3 * s['poured']:.3f} g of {1e3 * s['asked']:.3f} g, free or gone {1e3 * (free + s['left']):.3f} g (band: a layer, {1e3 * layer:.3f} g)"
    flow, rho, u0 = 0.0392699, 1000.0, 0.5
    half, worst = 0.005, [0.0, 0.0, 0.0]
    files = [f for t, f in frames(str(out)) if t > 0.15]
    for z in (0.03, 0.05, 0.07, 0.09):
        v, r2, n = [], [], 0
        for f in files:
            x, liquid, vel, density, volume = read(f, "velocity", "density", "volume")
            near = liquid & (np.abs(x[:, 2] + z) < half)
            v.append(-vel[near, 2])
            r2.append((x[near, :2] ** 2).sum(axis=1))
            n += (density * volume)[near].sum()
        speed, area = float(np.concatenate(v).mean()), 2 * math.pi * float(np.median(np.concatenate(r2)))
        u = math.sqrt(u0**2 + 2 * GRAVITY * z)
        for k, e in enumerate((speed / u - 1, area / (flow / rho / u) - 1, n / len(files) / (2 * half) * speed / flow - 1)):
            worst[k] = max(worst[k], e, key=abs)
    ok = ok and all(abs(e) < b for e, b in zip(worst, (SPEED, AREA, FLOW)))
    return ok, text + (
        f"; farthest from free fall at 30 to 90 mm: speed {100 * worst[0]:+.1f} % (band {100 * SPEED:.0f}), "
        f"cross section {100 * worst[1]:+.1f} % (band {100 * AREA:.0f}), flow {100 * worst[2]:+.1f} % (band {100 * FLOW:.0f})"
    )


def end_of(out):
    """The last row of `sph.csv`, and the mean load on the plate over the last tenth of the run (N)."""
    with (out / "sph.csv").open(encoding="utf-8") as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    late = [r["plate_fz"] for r in rows if r["time"] > 0.9 * rows[-1]["time"]]
    return rows[-1], sum(late) / len(late)


def row(out):
    """The row over the plate: (passed, text)."""
    s, free, layer = mass_of(out, ROW)
    last, load = end_of(out)
    weight = free * GRAVITY
    ok = (
        abs(s["poured"] - s["asked"]) <= layer
        and abs(free - s["poured"]) <= 1.001 * layer
        and s["left"] == 0
        and abs(-load / weight - 1) < LOAD
    )
    return ok, (
        f"poured {1e3 * s['poured']:.2f} g of {1e3 * s['asked']:.2f} g, on the plate {1e3 * free:.2f} g (band: a layer, {1e3 * layer:.2f} g), "
        f"none lost; load on the plate {-load:.3f} N, weight {weight:.3f} N ({100 * (-load / weight - 1):+.1f} %, band {100 * LOAD:.0f} %)"
    )


def run(name, backend, foehn):
    """A run of a case; returns its folder, or None."""
    label = re.sub("[^a-z0-9]+", "-", name.lower()) + ("" if backend == "cpu" else f"-{backend}")
    out = WORK / label
    text = (CASES / RUNS[name]).read_text(encoding="utf-8").replace("\r\n", "\n")
    case = WORK / f"{label}.toml"
    case.write_text(text + f'\n[run]\nbackend = "{backend}"\n', encoding="utf-8")
    given = WORK / f"{label}.json"
    given.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")

    def judge(_):
        ok, text = (jet if name == JET else row)(out)
        r = json.loads((out / "result.json").read_text(encoding="utf-8"))
        return ok, f"{text}; {r['final']['particles']:,} particles, {r['summary']['steps']:,} steps, {r['summary']['particle_steps_per_second'] / 1e6:.2f} M particle steps/s"

    ok = step(name + ("" if backend == "cpu" else f", {backend}"), [foehn, "call", "sph.run", "--input", given, "--json"], judge)
    return out if ok else None


def same(a, b):
    """The row on two backends: (passed, text)."""
    (ra, la), (rb, lb) = end_of(a), end_of(b)
    (sa, fa, layer), (sb, fb, _) = mass_of(a, ROW), mass_of(b, ROW)
    far = max(abs(ra[k] - rb[k]) for k in ("x_min", "x_max", "y_min", "y_max"))
    ok = abs(fa - fb) <= 1.001 * layer and far < 2 * 0.002 and abs(la / lb - 1) < 0.02
    return ok, f"on the plate {1e3 * fa:.2f} and {1e3 * fb:.2f} g, edges at most {1e3 * far:.2f} mm apart (band 4), load {-la:.3f} and {-lb:.3f} N (band 2 %)"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cpu", choices=["cpu", "cuda", "hip", "cpu-kernels"])
    p.add_argument("--only", default="", help="run only the steps whose name holds one of these words (commas)")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    a = p.parse_args()
    only.extend(w.strip().lower() for w in a.only.split(",") if w.strip())
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = a.binary.resolve() if a.binary else TARGET / "release" / ("foehn.exe" if os.name == "nt" else "foehn")
    if not a.binary:
        gpu = ["--features", a.backend] if a.backend in ("cuda", "hip") else []
        built = step("build foehn", ["cargo", "build", "--release", "-p", "foehncraft-cli", *gpu], lambda _: (True, str(foehn)))
        if built and a.backend == "cuda":
            built = step("build the GPU kernels", [sys.executable, "gpu/ptx-kernels/build.py"], lambda _: (True, "gpu/ptx-kernels"))
        if not built:
            return finish()
    for name in RUNS:
        if not chosen(name):
            continue
        cpu = run(name, "cpu", foehn)
        if a.backend != "cpu":
            other = run(name, a.backend, foehn)
            if name == ROW and cpu and other:
                t0 = time.time()
                ok, text = same(cpu, other)
                report(ok, f"{name}, {a.backend} = cpu", text, time.time() - t0)
    return finish()


def finish():
    bad = [n for n, ok in results if not ok]
    print(f"{len(bad)} OF {len(results)} STEPS FAILED: " + ", ".join(bad) if bad else f"ALL {len(results)} STEPS PASSED", flush=True)
    return 1 if bad or not results else 0


if __name__ == "__main__":
    sys.exit(main())
