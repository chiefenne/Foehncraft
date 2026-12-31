"""A second measured gear rig: one wheel and a pair in oil, the churning torque (step 40).

    python3 tools/check/sph_gear_fzg.py                 # NVIDIA GPU: the wheel at 10 to 40 m/s, the pair at 10 to 30 m/s
    python3 tools/check/sph_gear_fzg.py --only wheel    # the single wheel only (or: --only pair)
    python3 tools/check/sph_gear_fzg.py --speeds 10,20  # these speeds only (m/s at the pitch circle)
    python3 tools/check/sph_gear_fzg.py --size 2 --backend cpu --only wheel --speeds 10   # coarse, without a GPU
    python3 tools/check/sph_gear_fzg.py --trial 0.01 --backend cpu                        # short runs: do the cases run?
    python3 tools/check/sph_gear_fzg.py --binary target/ci/foehn ...                      # with a foehn that is built already

The rig is the no-load loss rig of the FZG in Munich with its type C gears
(H. Liu, Numerische Berechnung der Ölströmung und der Leerlaufverluste von
Stirnrädern, TU München 2025, https://mediatum.ub.tum.de/doc/1772121/document.pdf):
examples/cases/sph/gear_fzg_wheel.toml and gear_fzg_pair.toml. The runs take
the wall up to its speed at 40 m/s2 and then go on for 0.345 s, as the runs
of the thesis; the mean loss torque of these 0.345 s is compared with the
measured churning torque, which is the measured loss of the gears in oil less
that of the same gears without oil. A run passes within 0.1 N m, the stated
accuracy of the torque sensor of the rig, and the torque must rise from each
speed to the next, as the measured one does.

The runs are long (hours on a GPU at the high speeds). A run writes a restart
file every 20 ms; when the command is called again, a finished run is kept
and a stopped one goes on from its restart file. `--fresh` starts all of them
again.

Every step prints PASS or FAIL, what it counted and its seconds; the last
line is "ALL N STEPS PASSED". Logs, results and pictures: target/sph-gear-fzg/.
"""

import argparse
import importlib.util
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sph_gear", HERE / "sph_gear.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

ROOT = base.ROOT
WORK = base.TARGET / "sph-gear-fzg"
CASES = {"wheel": ROOT / "examples/cases/sph/gear_fzg_wheel.toml", "pair": ROOT / "examples/cases/sph/gear_fzg_pair.toml"}

# The rig (SI units): pitch circle of the wheel in the pair, tip circles,
# teeth, and the run of the thesis.
PITCH_WHEEL, TIP_WHEEL, TIP_PINION = 0.1098, 0.11835, 0.08245
RATIO = 24 / 16  # the pinion turns this much faster than the wheel
RUN_UP, AVERAGED = 40.0, 0.345  # m/s2 at the pitch circle; s
SHRINK = 0.98  # of both gears in the pair
# One and a half times the tip speed bounds the speed of the oil at one
# wheel; in the mesh of a pair the teeth squeeze it out faster.
FASTEST = {"wheel": 1.5, "pair": 2.0}

# Measured churning torque (N m) at the shaft of the wheel over the speed at
# the pitch circle (m/s): reference state of the thesis (oil FVA 3, 3 modules
# deep at the lowest tip, counter-clockwise), read from its bar charts to
# about 0.01 N m.
MEASURED = {
    "wheel": {10: 0.005, 20: 0.04, 30: 0.165, 40: 0.215},
    "pair": {10: 0.085, 20: 0.38, 30: 0.62},
}
BAND = 0.1  # N m: the accuracy of the torque sensor
SETTLED = 0.05  # N m: the two halves of the averaged time lie this near to each other


def loss(row, what):
    """Loss torque at the shaft of the wheel (N m): the lost power over its speed."""
    q = -float(row["gear_tz"])
    return q + RATIO * float(row["pinion_tz"]) if what == "pair" else q


def case_text(what, speed, size, end, backend):
    """The case of the catalogue with another speed, size at the teeth and end."""
    case = CASES[what]
    w = speed / (PITCH_WHEEL / 2)
    tip = max(w * TIP_WHEEL / 2, RATIO * w * TIP_PINION / 2 if what == "pair" else 0.0) * (SHRINK if what == "pair" else 1.0)
    ramp = speed / RUN_UP
    text = case.read_text(encoding="utf-8").replace("\r\n", "\n")
    changes = [
        (r"(?m)^max_speed = \S+", f"max_speed = {FASTEST[what] * tip:.4f}", 1),
        (r'(?m)^file = "(fzg_c_\w+\.stl)"$', lambda m: f'file = "{(case.parent / m.group(1)).as_posix()}"', 2 if what == "pair" else 1),
        (r'(?ms)(^name = "gear"\n.*?^omega = )\[[^\]]*\]', rf"\g<1>[0.0, 0.0, {w!r}]", 1),
        (r"(?m)^ramp = \S+", f"ramp = {ramp!r}", 2 if what == "pair" else 1),
        (r"(?ms)(^\[\[refine\]\]\n.*?^spacing = )\S+", rf"\g<1>{size!r}", 2 if what == "pair" else 1),
        (r"(?m)^end = \S+", f"end = {end!r}", 1),
        (r"(?m)^particles_every = \S+", f"particles_every = {end / 10!r}", 1),
        (r"(?m)^monitor_every = \S+", f"monitor_every = {2 * math.pi / w / 50!r}", 1),  # 50 in a turn of the wheel
    ]
    if what == "pair":
        changes.append((r'(?ms)(^name = "pinion"\n.*?^omega = )\[[^\]]*\]', rf"\g<1>[0.0, 0.0, {-RATIO * w!r}]", 1))
    for pattern, value, count in changes:
        text, n = re.subn(pattern, value, text)
        if n != count:
            raise ValueError(f"{case}: {n} matches of `{pattern}`, not {count}")
    return text + f'restart_every = 0.02\n\n[run]\nbackend = "{backend}"\n'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cuda", choices=["cuda", "hip", "cpu-kernels", "cpu"])
    p.add_argument("--only", choices=sorted(CASES), help="one of the two cases")
    p.add_argument("--speeds", help="speeds at the pitch circle in m/s (default: all measured ones)")
    p.add_argument("--size", type=float, default=1.0, help="size of the particles at the teeth in mm (default 1)")
    p.add_argument("--trial", type=float, metavar="SECONDS", help="short runs of this length: they show that the cases run, not the torque")
    p.add_argument("--fresh", action="store_true", help="start every run again")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    a = p.parse_args()
    base.WORK = WORK
    WORK.mkdir(parents=True, exist_ok=True)
    size = a.size * 1e-3
    print(f"A wheel and a pair of gears in the oil of a measured rig ({a.backend}, particles of {a.size:g} mm at the teeth): the churning torque")
    features = ["--features", a.backend] if a.backend in ("cuda", "hip") else []
    built = True
    if a.binary:
        base.FOEHN = a.binary.resolve()
    else:
        if features:
            build = [sys.executable, "gpu/ptx-kernels/build.py"] + (["--amd"] if a.backend == "hip" else [])
            built = base.step("build the kernels", build, lambda r: (True, r.stdout.strip().splitlines()[-1]))
        built = built and base.step("build foehn", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", *features], lambda _: (True, "foehn built"))
    runs, whole = {}, True
    for what in [a.only] if a.only else ["wheel", "pair"]:
        speeds = [int(s) for s in a.speeds.split(",")] if a.speeds else list(MEASURED[what])
        whole = whole and speeds == list(MEASURED[what])
        for speed in speeds if built else []:
            if speed not in MEASURED[what]:
                print(f"No measured torque of the {what} at {speed} m/s: left out.")
                continue
            ramp = speed / RUN_UP
            end = a.trial or round(ramp + AVERAGED, 6)
            key = f"{what}-{a.backend}-{a.size:g}mm-{speed}ms" + (f"-{end:g}s" if a.trial else "")
            name = f"{what}, {speed} m/s"
            r = base.run_case(
                name,
                key,
                case_text(what, speed, size, end, a.backend),
                end,
                not a.trial,
                a.fresh,
                loss=lambda row, what=what: loss(row, what),
                window=(ramp, ramp + AVERAGED / 2, end),
                settled=SETTLED,
            )
            if r:
                # the torque of the run: the mean of the whole averaged time
                r["torque"] = 0.5 * (r["torque"] + r["before"])
                runs[what, speed] = r
    missing = [m for m in ("matplotlib", "h5py", "numpy") if importlib.util.find_spec(m) is None]
    if missing:
        print(f"No pictures: {', '.join(missing)} not installed (pip install matplotlib h5py numpy, then call again).")
    for (what, speed), r in runs.items() if not missing else []:
        picture = WORK / f"{what}-{speed}ms.png"
        base.step(f"picture, {what}, {speed} m/s", [sys.executable, "-m", "tools.plot.sph", "fzg", picture, r["out"]], lambda _, p=picture: (p.stat().st_size > 20000, str(p)))
    if a.trial:
        print(f"\nShort runs of {a.trial:g} s: the torque is not judged.")
    else:
        for (what, speed), r in runs.items():
            q, m = r["torque"], MEASURED[what][speed]
            base.report(abs(q - m) <= BAND, f"against the rig, {what}, {speed} m/s", f"{q:.3f} N m against {m:.3f} N m measured: {q - m:+.3f} N m (band {BAND:g} N m)")
        for what in CASES:
            mine = sorted((speed, r["torque"]) for (w, speed), r in runs.items() if w == what)
            if len(mine) > 1:
                rises = all(b[1] > a_[1] for a_, b in zip(mine, mine[1:], strict=False))
                base.report(rises, f"rises with the speed, {what}", ", ".join(f"{q:.3f} N m at {s} m/s" for s, q in mine))
        print("\n| Case | Speed | Particles of oil | Steps | Torque (N m) | Measured (N m) | Difference (N m) | Hours |\n|---|---:|---:|---:|---:|---:|---:|---:|")
        for (what, speed), r in runs.items():
            s, m = r["summary"], MEASURED[what][speed]
            hours = s["steps"] * s["particles"] / s["particle_steps_per_second"] / 3600  # of the steps, over all calls
            print(f"| {what} | {speed} m/s | {s['particles']:,} | {s['steps']:,} | {r['torque']:.3f} | {m:.3f} | {r['torque'] - m:+.3f} | {hours:.1f} |")
        print()
        if not whole or a.only or a.size != 1.0:
            print("A part of the check only: the whole one runs the wheel at 10, 20, 30 and 40 m/s and the pair at 10, 20 and 30 m/s with 1 mm at the teeth.")
    failed = base.results.count(False)
    print(f"{failed} OF {len(base.results)} STEPS FAILED (logs: {WORK})" if failed else f"ALL {len(base.results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
