"""A gear churns in an oil bath: the torque against measured ones (step 40, stage S6).

    python3 tools/check/sph_gear.py                # NVIDIA GPU, particles of 2, 1 and 0.5 mm at the teeth
    python3 tools/check/sph_gear.py --sizes 2,1    # the two coarse sizes only
    python3 tools/check/sph_gear.py --backend hip  # AMD GPU
    python3 tools/check/sph_gear.py --backend cpu --sizes 2 --trial 0.005   # a short trial without a GPU
    python3 tools/check/sph_gear.py --binary target/ci/foehn ...            # with a foehn that is built already

Builds foehn with the backend and the kernels, then runs the gear of
examples/cases/sph/gear_in_oil.toml (the rig of Changenet & Velex 2008: a
gear of module 3 mm with 53 teeth, 24 mm wide, in a housing of 380 x 260 x
100 mm, in the oil up to half its pitch radius) at 1000 and at 3000 rpm, with
particles of 2, 1 and 0.5 mm at the teeth, and compares the mean torque of
the last quarter of each run with the published fit of the measured torques.

The runs are long (the finest ones take hours on a GPU). A run writes a
restart file every 20 ms; when the command is called again, a finished run is
kept and a stopped one goes on from its restart file. `--fresh` starts all of
them again; a run of another case or of an older solver is set aside and
started again. While a run is at work, a line shows its time and what is left.

Every step prints PASS or FAIL, what it counted and its seconds; the last
line is "ALL N STEPS PASSED". The table at the end goes into
docs/gallery/particles.md. Logs, results and pictures (the oil and the teeth
of the finest runs, the torques of all runs over the time): target/sph-gear/.
"""

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-gear"
CASE = ROOT / "examples/cases/sph/gear_in_oil.toml"
# the same rig with the rest of the housing full of air (stage S8, tools/check/sph_fluids.py)
AIR_CASE = ROOT / "examples/cases/sph/gear_in_oil_and_air.toml"
FOEHN = TARGET / "release" / ("foehn.exe" if os.name == "nt" else "foehn")

# Speeds (rpm) and the length of their runs (s): the oil that the teeth throw
# off needs about a second to come round at 1000 rpm.
SPEEDS = {1000: 1.0, 3000: 0.5}
# The torque of a run at the finest size must lie this near to the fit, and
# the two finest sizes this near to each other.
BAND, SIZES_AGREE = 0.15, 0.10
# The mean torque of the last quarter and of the quarter before it must lie
# this near to each other: the run has settled.
SETTLED = 0.15

# The rig (Changenet & Velex 2008, gear 3 and oil 1; SI units).
MODULE, TEETH, WIDTH, PRESSURE_ANGLE = 0.003, 53, 0.024, math.radians(20.0)
HOUSING = (0.380, 0.260, 0.100)  # inside
IMMERSION = 0.5  # depth of the pitch circle in the oil over the pitch radius
DENSITY, VISCOSITY = 885.0, 45e-6  # kg/m3, m2/s
GRAVITY = 9.81

results = []


def rig():
    """Pitch diameter, depth of the gear in the oil and volume of the oil."""
    dp = MODULE * TEETH
    h = IMMERSION * dp / 2
    theta = math.acos(1 - 2 * h / dp)
    # the gear stands in the middle of the housing
    level = HOUSING[1] / 2 - dp / 2 + h
    in_oil = (dp / 2) ** 2 * (theta - math.sin(theta) * math.cos(theta)) * WIDTH
    return dp, h, HOUSING[0] * HOUSING[2] * level - in_oil


def fit(rpm):
    """Churning torque (N m) of the fit of the measured torques.

    Changenet & Velex, "Housing influence on churning losses in geared
    transmissions", J. Mech. Des. 130 (2008) 062603, equations 1 to 5: the
    torque is 0.5 rho omega^2 Rp^3 Sm Cm, with one law for Cm below a
    Reynolds number of 6000 (with the width of the gear), one above 9000 and
    a straight line between.
    """
    dp, h, v0 = rig()
    r, b, w = dp / 2, WIDTH, rpm * math.pi / 30
    theta = math.acos(1 - 2 * h / dp)
    wetted = r * r * (2 * theta - math.sin(2 * theta)) + dp * b * theta + 2 * TEETH * theta * 2.25 * MODULE * b / (math.pi * math.cos(PRESSURE_ANGLE))
    re, re_width, froude = w * r * r / VISCOSITY, w * r * b / VISCOSITY, w * w * r / GRAVITY
    low = 1.366 * (h / dp) ** 0.45 * (v0 / dp**3) ** 0.1 * froude**-0.6 * re**-0.21
    high = 3.644 * (h / dp) ** 0.1 * (v0 / dp**3) ** -0.35 * froude**-0.88 * (b / dp) ** 0.85
    part = min(max((re_width - 6000) / 3000, 0.0), 1.0)
    return 0.5 * DENSITY * w * w * r**3 * wetted * (low + part * (high - low))


def report(ok, name, text, seconds=0.0):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<34} {text}  [{seconds:.0f} s]", flush=True)
    return ok


def step(name, command, judge):
    """Runs a command; `judge` turns its output into (passed, text)."""
    sys.stdout.write(f"  ...  {name}\r")
    sys.stdout.flush()
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=ROOT, capture_output=True, text=True, check=False)
    log = WORK / (re.sub(r"[^\w.,-]+", "-", name) + ".log")
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = judge(r) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-400:])
    except (OSError, KeyError, ValueError, IndexError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    return report(ok, name, text, time.time() - t0)


def case_text(size, rpm, end, backend, air=False):
    """The case of the catalogue with another size at the gear and speed."""
    w = rpm * math.pi / 30
    tip = w * (MODULE * TEETH / 2 + MODULE)
    text = (AIR_CASE if air else CASE).read_text(encoding="utf-8").replace("\r\n", "\n")
    stl = (CASE.parent / "spur_gear_m3_z53.stl").as_posix()
    for pattern, value in (
        (r"(?m)^max_speed = .*$", f"max_speed = {1.5 * tip:.4f}"),
        (r'(?m)^file = "spur_gear_m3_z53.stl"$', f'file = "{stl}"'),
        (r"(?m)^omega = .*$", f"omega = [0.0, 0.0, {w!r}]"),
        (r"(?m)^ramp = .*$", f"ramp = {math.pi / w:.6f}"),  # half a turn
        (r"(?ms)(^\[\[refine\]\]\n.*?^spacing = )\S+", rf"\g<1>{size!r}"),
        (r"(?m)^end = .*$", f"end = {end!r}"),
        (r"(?m)^particles_every = .*$", f"particles_every = {end / 10!r}"),
        (r"(?m)^monitor_every = .*$", f"monitor_every = {60 / rpm / 50!r}"),  # 50 in a turn
    ):
        text, n = re.subn(pattern, value, text)
        if n != 1:
            raise ValueError(f"{CASE}: {n} matches of `{pattern}`")
    return text + f'restart_every = 0.02\n\n[run]\nbackend = "{backend}"\n'


def code():
    """A digest of the sources of the particle solver: a run of other code does not count."""
    h = hashlib.sha256()
    for part in ("foehncraft-sph/src", "foehncraft-kernels/src"):
        for f in sorted((ROOT / "crates" / part).rglob("*.rs")):
            if part.startswith("foehncraft-sph") or f.name.startswith("sph"):
                h.update(f.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()[:16]


def settings(text):
    """A case text without its comments and blank lines: what a run depends on."""
    return [line for line in (re.sub(r"\s*#.*", "", raw).strip() for raw in text.splitlines()) if line]


def last_row(path):
    """The last whole row of a monitor file, without reading all of it."""
    with path.open("rb") as f:
        f.seek(0, os.SEEK_END)
        f.seek(max(f.tell() - 4096, 0))
        rows = f.read().decode("utf-8", "replace").split("\n")
    return rows[-2].split(",") if len(rows) > 2 else None


def summary(out):
    return json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]


def run(backend, size, rpm, end, fresh, air=False):
    """A run of the gear, from its start, from its restart file, or kept."""
    name = f"{size * 1e3:g} mm, {rpm} rpm" + (", with air" if air else "")
    key = f"{backend}-{size * 1e3:g}mm-{rpm}rpm" + ("" if end == SPEEDS[rpm] else f"-{end:g}s") + ("-air" if air else "")
    r = run_case(name, key, case_text(size, rpm, end, backend, air), end, end == SPEEDS[rpm], fresh, liquid="oil and air" if air else "oil")
    return r and r | {"size": size, "rpm": rpm}


def run_case(name, key, text, end, whole, fresh, loss=lambda row: -float(row["gear_tz"]), window=None, settled=None, liquid="oil"):
    """A run of a case text, from its start, from its restart file, or kept.

    `loss` takes the loss torque from a row of the monitor file. Its mean
    over the last part of `window` (three times; without it the last two
    quarters of the run) is the torque of the run; the part before shows
    whether the run has settled: within SETTLED of the torque, or within
    `settled` (N m) where that is given.
    """
    out = WORK / key
    if fresh and out.exists():
        shutil.rmtree(out)
    case = WORK / f"{key}.toml"
    made, now = WORK / f"{key}.code", code()
    if out.exists():
        changed = "case" if case.exists() and settings(case.read_text(encoding="utf-8")) != settings(text) else None
        if not made.exists() or made.read_text(encoding="utf-8") != now:
            changed = "solver"
        if changed:
            # its old run does not count, but stays on the disk
            old = out.with_name(f"{out.name}-old-{int(time.time())}")
            out.rename(old)
            print(f"The {changed} has changed since the run with {name}: the old run is now in {old}", flush=True)
    case.write_text(text, encoding="utf-8")
    made.write_text(now, encoding="utf-8")
    t0, how = time.time(), "kept from an earlier call"
    done = (out / "result.json").exists() and summary(out)["time"] >= end * (1 - 1e-9)
    if not done:
        restart = out / "restart.sph"
        call = {"case": str(case), "out": str(out)} | ({"restart": str(restart)} if restart.exists() else {})
        how = "went on from its restart file" if restart.exists() else "from the start"
        given = WORK / f"{key}.json"
        given.write_text(json.dumps(call), encoding="utf-8")
        with (WORK / f"{key}.log").open("a", encoding="utf-8") as log:
            p = subprocess.Popen([str(FOEHN), "call", "sph.run", "--input", str(given), "--json"], cwd=ROOT, stdout=log, stderr=log)
            first = None
            while p.poll() is None:
                try:
                    time.sleep(5)
                except KeyboardInterrupt:
                    # foehn got the interrupt too: it ends its step and writes its restart file
                    p.wait()
                    print(f"\nStopped in the run with {name}. Call the command again and it goes on from there.")
                    sys.exit(130)
                row = last_row(out / "sph.csv") if (out / "sph.csv").exists() else None
                try:
                    t = float(row[1]) if row else None
                except (ValueError, IndexError):
                    t = None
                left = ""
                if t is not None:
                    first = first or (time.time(), t)
                    if t > first[1]:
                        left = f", about {(end - t) * (time.time() - first[0]) / (t - first[1]) / 3600:.1f} h left"
                sys.stdout.write(f"  ...  {name}: {'t = ' + format(t, '.4f') if t is not None else 'starts'} of {end:g} s{left}      \r")
                sys.stdout.flush()
        if p.returncode != 0:
            tail = (WORK / f"{key}.log").read_text(encoding="utf-8", errors="replace").strip()[-400:]
            report(False, name, tail, time.time() - t0)
            return None
    s = summary(out)
    with (out / "sph.csv").open(encoding="utf-8") as f:
        rows = [(float(r["time"]), loss(r)) for r in csv.DictReader(f)]

    def mean(a, b):
        part = [q for t, q in rows if a < t <= b]
        return sum(part) / len(part) if part else math.nan

    t0w, t1w, t2w = window or (0.5 * end, 0.75 * end, end)
    torque, before = mean(t1w, t2w), mean(t0w, t1w)
    drift = abs(torque - before) / abs(torque)
    calm = drift <= SETTLED if settled is None else abs(torque - before) <= settled
    ok = s["lost"] == 0 and s["time"] >= end * (1 - 1e-9) and (calm or not whole)
    speed = s["particle_steps_per_second"] / 1e6
    # (the neighbour lists; with them the particles split and merge, on the host also in a GPU run)
    share = 100 * s["seconds"]["lists"] / max(sum(v for k, v in s["seconds"].items() if k != "start"), 1e-9)
    if not whole:
        told = f"torque at the end {rows[-1][1]:.3f} N m"
    elif settled is None:
        told = f"torque {torque:.3f} N m, {100 * drift:.0f} % off the quarter before"
    else:
        told = f"torque {before:.3f} and then {torque:.3f} N m in the two halves of the averaged time"
    text = (
        f"{s['particles']:,} particles of {liquid} and {s['wall_particles']:,} of the walls, {s['steps']:,} steps, {s['lost']} lost, "
        f"{told}, {speed:.2f} million particle steps per second ({share:.0f} % of the time for the lists and the sizes), {s['device']}, {how}"
    )
    report(ok, name, text, time.time() - t0)
    return {"torque": torque, "before": before, "drift": drift, "summary": s, "out": out}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cuda", choices=["cuda", "hip", "cpu-kernels", "cpu"])
    p.add_argument("--sizes", default="2,1,0.5", help="sizes of the particles at the teeth in mm, coarse to fine")
    p.add_argument("--speeds", default=",".join(str(s) for s in SPEEDS), help="speeds in rpm")
    p.add_argument("--trial", type=float, metavar="SECONDS", help="short runs of this length: they show that the case runs, not the torque")
    p.add_argument("--fresh", action="store_true", help="start every run again")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    a = p.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    sizes = [float(x) * 1e-3 for x in a.sizes.split(",")]
    speeds = [int(x) for x in a.speeds.split(",")]
    print(f"A gear in an oil bath ({a.backend}): the torque against the fit of measured ones")
    features = ["--features", a.backend] if a.backend in ("cuda", "hip") else []
    built = True
    if a.binary:
        global FOEHN
        FOEHN = a.binary.resolve()
    else:
        if features:
            build = [sys.executable, "gpu/ptx-kernels/build.py"] + (["--amd"] if a.backend == "hip" else [])
            built = step("build the kernels", build, lambda r: (True, r.stdout.strip().splitlines()[-1]))
        built = built and step("build foehn", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", *features], lambda _: (True, "foehn built"))
    runs = {}
    for size in sizes if built else []:
        for rpm in speeds:
            r = run(a.backend, size, rpm, a.trial or SPEEDS[rpm], a.fresh)
            if r:
                runs[size, rpm] = r
    fine = min(sizes)
    missing = [m for m in ("matplotlib", "h5py", "numpy") if importlib.util.find_spec(m) is None]
    if missing:
        print(f"No pictures: {', '.join(missing)} not installed (pip install matplotlib h5py numpy, then call again).")
    for rpm in speeds:
        if not missing and (fine, rpm) in runs:
            picture = WORK / f"gear-{fine * 1e3:g}mm-{rpm}rpm.png"
            step(f"picture, {rpm} rpm", [sys.executable, "-m", "tools.plot.sph", "rig", picture, runs[fine, rpm]["out"]], lambda _, p=picture: (p.stat().st_size > 20000, str(p)))
    if a.trial:
        print(f"\nShort runs of {a.trial:g} s: the torque is not judged.")
    else:
        if runs and not missing:
            picture = WORK / "torques.png"
            step("picture of the torques", [sys.executable, "-m", "tools.plot.sph", "sizes", picture, WORK], lambda _: (picture.stat().st_size > 20000, str(picture)))
        for rpm in speeds:
            if (fine, rpm) in runs:
                q, f = runs[fine, rpm]["torque"], fit(rpm)
                report(abs(q / f - 1) <= BAND, f"against the fit, {rpm} rpm", f"{q:.3f} N m with {fine * 1e3:g} mm against {f:.3f} N m of the fit: {100 * (q / f - 1):+.0f} % (band {100 * BAND:.0f} %)")
        two = sorted(sizes)[:2]
        for rpm in speeds:
            if len(two) == 2 and all((s, rpm) in runs for s in two):
                q, c = (runs[s, rpm]["torque"] for s in two)
                report(abs(c / q - 1) <= SIZES_AGREE, f"two finest sizes, {rpm} rpm", f"{c:.3f} N m with {two[1] * 1e3:g} mm against {q:.3f} N m with {two[0] * 1e3:g} mm: {100 * (c / q - 1):+.0f} % (band {100 * SIZES_AGREE:.0f} %)")
        print("\n| Speed | Particles at the teeth | Particles of oil | Steps | Torque (N m) | Fit (N m) | Difference | Hours |\n|---|---:|---:|---:|---:|---:|---:|---:|")
        for (size, rpm), r in sorted(runs.items(), key=lambda kv: (kv[0][1], -kv[0][0])):
            s, f = r["summary"], fit(rpm)
            hours = s["steps"] * s["particles"] / s["particle_steps_per_second"] / 3600  # of the steps, over all calls
            print(f"| {rpm} rpm | {size * 1e3:g} mm | {s['particles']:,} | {s['steps']:,} | {r['torque']:.3f} | {f:.3f} | {100 * (r['torque'] / f - 1):+.0f} % | {hours:.1f} |")
        print()
        if sorted(sizes) != [0.0005, 0.001, 0.002] or sorted(speeds) != sorted(SPEEDS):
            print("A part of the check only: the whole one runs 2, 1 and 0.5 mm at 1000 and 3000 rpm.")
    failed = results.count(False)
    print(f"{failed} OF {len(results)} STEPS FAILED (logs: {WORK})" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
