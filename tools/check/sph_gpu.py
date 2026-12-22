"""The particle solver on a GPU against the CPU (step 40, stage S2).

    python3 tools/check/sph_gpu.py                 # NVIDIA GPU
    python3 tools/check/sph_gpu.py --backend hip   # AMD GPU
    python3 tools/check/sph_gpu.py --backend cpu-kernels --sizes 0.05   # without a GPU

Builds foehn with the backend and the kernels, then runs the first 0.05 s of
the 3D water column (examples/cases/sph/column_on_block.toml) on the CPU
threads and on the GPU at several spacings, and compares the energies, the
extent of the liquid, the loads and the speed. Every step prints PASS or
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
    print(f"{'PASS' if ok else 'FAIL'}  {name:<28} {text}  [{time.time() - t0:.0f} s]", flush=True)
    return ok


def run(backend, spacing):
    """A run of the column; returns its last monitor row and its summary."""
    out = WORK / f"{backend}-{spacing}"
    text = CASE.read_text(encoding="utf-8")
    for key, value in (("spacing", spacing), ("end", END), ("monitor_every", END / 5), ("particles_every", 0.0)):
        text, n = re.subn(rf"(?m)^{key} = .*$", f"{key} = {value}", text)
        if n != 1:
            raise ValueError(f"{CASE}: {n} lines `{key}`")
    case = WORK / f"{backend}-{spacing}.toml"
    case.write_text(text + f'\n[run]\nbackend = "{backend}"\n', encoding="utf-8")
    given = WORK / f"{backend}-{spacing}.json"
    given.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")

    def judge(_):
        s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
        speed = s["particle_steps_per_second"] / 1e6
        return s["lost"] == 0, f"{s['particles']:,} particles, {s['steps']} steps, {speed:.2f} million particle steps per second, {s['device']}"

    if not step(f"{backend} at {spacing} m", [FOEHN, "call", "sph.run", "--input", given, "--json"], judge):
        return None
    with (out / "sph.csv").open(encoding="utf-8") as f:
        row = list(csv.DictReader(f))[-1]
    return row, json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]


def compare(spacing, cpu, gpu):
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
    print(f"{'PASS' if ok else 'FAIL'}  {f'same flow at {spacing} m':<28} {text}  [0 s]", flush=True)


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
    for size in a.sizes.split(",") if built else []:
        cpu, gpu = run("cpu", float(size)), run(a.backend, float(size))
        if cpu and gpu:
            compare(size, cpu, gpu)
            speeds = [r[1]["particle_steps_per_second"] / 1e6 for r in (cpu, gpu)]
            table.append((cpu[1]["particles"], *speeds, gpu[1]["seconds"]))
    if table:
        print("\n| Particles | CPU, million particle steps/s | GPU | GPU / CPU | GPU: lists, steps (s) |\n|---:|---:|---:|---:|---:|")
        for n, c, g, s in table:
            print(f"| {n:,} | {c:.2f} | {g:.2f} | {g / c:.1f} | {s['lists']:.2f}, {s['pairs']:.2f} |")
        print()
    failed = results.count(False)
    print(f"{failed} OF {len(results)} STEPS FAILED (logs: {WORK})" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
