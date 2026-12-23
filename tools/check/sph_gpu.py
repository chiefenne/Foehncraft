"""The particle solver on a GPU against the CPU (step 40, stage S2).

    python3 tools/check/sph_gpu.py                 # NVIDIA GPU
    python3 tools/check/sph_gpu.py --backend hip   # AMD GPU
    python3 tools/check/sph_gpu.py --backend cpu-kernels --sizes 0.05   # without a GPU

Builds foehn with the backend and the kernels, then runs the first 0.05 s of
the 3D water column (examples/cases/sph/column_on_block.toml) on the CPU
threads and on the GPU at several spacings, and compares the energies, the
extent of the liquid, the loads and the speed. The same with oil on no-slip
walls (the viscous stress) and with fine particles at the foot of the column
(splitting and merging), and a run on the GPU that stops and goes on from its
restart file. Every step prints PASS or
FAIL, what it counted and its seconds; the last line is "ALL N STEPS
PASSED". The table at the end goes into docs/gallery/particles.md. Logs and
results: target/sph-gpu/.
"""

import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-gpu"
CASE = ROOT / "examples/cases/sph/column_on_block.toml"
FOEHN = TARGET / "release" / ("foehn.exe" if os.name == "nt" else "foehn")
END = 0.05

# What a kind of run adds to the column on a block.
KINDS = {
    "water": ({}, ""),
    "oil": ({"viscosity": 1.0}, ""),
    "fine": ({}, '\n[[refine]]\nshape = "box"\nlower = [1.9, 0.3, 0.0]\nupper = [2.2, 0.7, 0.2]\nspacing = {fine}\n'),
}

results = []


def step(name, command, judge):
    """Runs a command; `judge` turns its output into (passed, text)."""
    sys.stdout.write(f"  ...  {name}\r")
    sys.stdout.flush()
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=ROOT, capture_output=True, text=True, check=False)
    log = WORK / f"{len(results) + 1:02}-{name.replace(' ', '-')}.log"
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = judge(r) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-400:])
    except (OSError, KeyError, ValueError, IndexError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<34} {text}  [{time.time() - t0:.0f} s]", flush=True)
    return ok


def run(backend, spacing, kind="water", end=END, into=None, restart=None):
    """A run of the column; returns its last monitor row and its summary."""
    name = f"{backend}-{kind}-{spacing}" + ("" if end == END and not into else f"-{end}")
    out = into or WORK / name
    values, extra = KINDS[kind]
    text = CASE.read_text(encoding="utf-8")
    for key, value in (("spacing", spacing), ("end", end), ("monitor_every", END / 5), ("particles_every", 0.0), *values.items()):
        text, n = re.subn(rf"(?m)^{key} = .*$", f"{key} = {value}", text)
        if n != 1:
            raise ValueError(f"{CASE}: {n} lines `{key}`")
    if kind == "oil":
        text = text.replace("[sph]\n", '[sph]\nwalls = "no-slip"\nviscous = "stress"\n', 1)
    text += extra.format(fine=spacing / 2)
    case = WORK / f"{name}.toml"
    case.write_text(text + f'\n[run]\nbackend = "{backend}"\n', encoding="utf-8")
    given = WORK / f"{name}.json"
    call = {"case": str(case), "out": str(out)} | ({"restart": str(restart)} if restart else {})
    given.write_text(json.dumps(call), encoding="utf-8")

    def judge(_):
        s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
        speed = s["particle_steps_per_second"] / 1e6
        sizes = f", {s['split']} split and {s['merged']} merged" if kind == "fine" else ""
        return s["lost"] == 0 and (kind != "fine" or end != END or s["split"] > 0), f"{s['particles']:,} particles, {s['steps']} steps{sizes}, {speed:.2f} million particle steps per second, {s['device']}"

    if not step(f"{backend}, {kind} at {spacing} m" + (" goes on" if restart else ""), [FOEHN, "call", "sph.run", "--input", given, "--json"], judge):
        return None
    with (out / "sph.csv").open(encoding="utf-8") as f:
        row = list(csv.DictReader(f))[-1]
    return row, json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]


def compare(spacing, kind, cpu, gpu):
    """The largest relative difference of the last monitor rows."""
    (a, sa), (b, sb) = cpu, gpu
    # a load that is zero by symmetry is compared with the largest load
    group = {k: "load" if re.search(r"_[ft][xyz]$", k) else k for k in a if k not in ("step", "time", "dt")}
    scale = {}
    for k, g in group.items():
        scale[g] = max(scale.get(g, 0.0), abs(float(a[k])))
    worst = max((abs(float(a[k]) - float(b[k])) / max(scale[g], 1e-9), k) for k, g in group.items())
    ok = sa["steps"] == sb["steps"] and worst[0] < 0.01
    text = f"{sa['steps']} and {sb['steps']} steps, largest difference {100 * worst[0]:.3f} % ({worst[1]})"
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {f'same flow, {kind} at {spacing} m':<34} {text}  [0 s]", flush=True)


def goes_on(backend, spacing, kind):
    """A run that stops half way and goes on ends with the numbers of one that
    does not stop."""
    whole = run(backend, spacing, kind, into=WORK / f"{backend}-{kind}-whole")
    half = WORK / f"{backend}-{kind}-parts"
    if not whole or not run(backend, spacing, kind, END / 2, half):
        return
    parts = run(backend, spacing, kind, into=half, restart=half / "restart.sph")
    if parts:
        ok = whole[0] == parts[0]
        results.append(ok)
        print(f"{'PASS' if ok else 'FAIL'}  {f'restart, {kind}':<34} {'the same digits' if ok else 'other numbers'} after {whole[1]['steps']} steps  [0 s]", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cuda", choices=["cuda", "hip", "cpu-kernels"])
    p.add_argument("--sizes", default="0.04,0.02,0.0125", help="spacings in m")
    a = p.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"Particles on the GPU ({a.backend}) against the CPU")
    built = True
    features = []
    if a.backend != "cpu-kernels":
        features = ["--features", a.backend]
        build = [sys.executable, "gpu/ptx-kernels/build.py"] + (["--amd"] if a.backend == "hip" else [])
        built = step("build the kernels", build, lambda r: (True, r.stdout.strip().splitlines()[-1]))
    built &= step("build foehn", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", *features], lambda _: (True, "foehn built"))
    table = []
    sizes = [float(x) for x in a.sizes.split(",")] if built else []
    # the kinds beside water at the first two sizes
    for kind in KINDS:
        for size in sizes if kind == "water" else sizes[:2]:
            cpu, gpu = run("cpu", size, kind), run(a.backend, size, kind)
            if cpu and gpu:
                compare(size, kind, cpu, gpu)
                speeds = [r[1]["particle_steps_per_second"] / 1e6 for r in (cpu, gpu)]
                table.append((kind, cpu[1]["particles"], *speeds, gpu[1]["seconds"]))
    if sizes:
        goes_on(a.backend, sizes[0], "oil")
        goes_on(a.backend, sizes[0], "fine")
    if table:
        print("\n| Run | Particles | CPU, million particle steps/s | GPU | GPU / CPU | GPU: lists, steps (s) |\n|---|---:|---:|---:|---:|---:|")
        for kind, n, c, g, s in table:
            print(f"| {kind} | {n:,} | {c:.2f} | {g:.2f} | {g / c:.1f} | {s['lists']:.2f}, {s['pairs']:.2f} |")
        print()
    failed = results.count(False)
    print(f"{failed} OF {len(results)} STEPS FAILED (logs: {WORK})" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
