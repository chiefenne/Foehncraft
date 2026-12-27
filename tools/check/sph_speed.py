"""The particle solver gives the same results in less time (step 40, stage S10).

    python3 tools/check/sph_speed.py --before REF                 # NVIDIA GPU
    python3 tools/check/sph_speed.py --before REF --backend hip   # AMD GPU
    python3 tools/check/sph_speed.py --before REF --backend cpu   # the CPU threads
    python3 tools/check/sph_speed.py --backend cpu --size 2       # without REF: the tests and where the time goes
    python3 tools/check/sph_speed.py --binary A --before-binary B ...   # with two foehn that are built already

Runs the tests of the stage (the neighbour lists are those of a plain
search, the loads on the walls that come with the accelerations are those of
their own pass, a restart keeps the bits), builds foehn with the backend and
the kernels, and runs the first steps of the gear in its oil bath
(examples/cases/sph/gear_in_oil.toml, 1000 rpm) with particles of `--size`
mm at the teeth (default 1) up to `--end` seconds (default 0.002). It prints
where the time of the steps goes.

With `--before REF` it does the same run with the solver of the commit
before the change, on the same machine and device: REF is any commit, branch
or tag (for the merged change the parent of its merge commit, `<merge
commit>~1`). That commit is checked out in a worktree below target/ with its
own build folder (docs/pitfalls.md: one build folder for two worktrees
serves the old binary). The two runs must give the same numbers, byte by
byte in the monitor file and in the restart file, and the steps of the run
of the present code must take less time.

On a machine with several GPUs select one by its UUID first (`nvidia-smi
-L`): CUDA_VISIBLE_DEVICES=GPU-... ; both runs then use that card.

Every step prints PASS or FAIL, what it counted and its seconds; the last
line is "ALL N STEPS PASSED". The table at the end goes into
docs/gallery/particles.md. Logs and results: target/sph-speed/. It writes
only below target/.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from tools.check.sph_gear import case_text  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
WORK = TARGET / "sph-speed"
TREE = WORK / "before-worktree"
BEFORE_TARGET = WORK / "before-target"
EXE = "foehn.exe" if os.name == "nt" else "foehn"
RPM = 1000
# The steps of the present code must take this much less time than those of
# the commit before: on the CPU threads, where the search for the lists is a
# third of the run with 1 mm at the teeth, and on any other device.
LESS = {"cpu": 1.15}
LESS_ELSEWHERE = 1.0
# (with one size of bins, 2 mm at the teeth, the lists are searched as before)
FINE = 0.0015
# The passes of a step, in the order of the summary.
PASSES = (("strain", "velocity slopes"), ("films", "surface tension"), ("forces", "forces and wall loads"), ("density", "densities"), ("moves", "moves"), ("build", "lists"), ("sizes", "split and merge"))

results = []


def report(ok, name, text, seconds=0.0, log=None):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<34} {text}  [{seconds:.0f} s]" + ("" if ok or log is None else f"   -> {log}"), flush=True)
    return ok


def step(name, command, judge, cwd=ROOT, env=None):
    """Runs a command; `judge` turns its output into (passed, text)."""
    sys.stdout.write(f"  ...  {name}\r")
    sys.stdout.flush()
    t0 = time.time()
    r = subprocess.run([str(c) for c in command], cwd=cwd, capture_output=True, text=True, check=False, env=dict(os.environ, **(env or {})))
    log = WORK / f"{len(results) + 1:02}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text(f"$ {command}\n[exit {r.returncode}]\n{r.stdout}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    try:
        ok, text = judge(r) if r.returncode == 0 else (False, (r.stderr or r.stdout).strip()[-300:])
    except (OSError, KeyError, ValueError, IndexError) as e:
        ok, text = False, f"{type(e).__name__}: {e}"
    return report(ok, name, text, time.time() - t0, log)


def tests(r):
    """The counts of `cargo test`: (passed, text)."""
    passed = sum(int(n) for n in re.findall(r"test result: ok\. (\d+) passed", r.stdout))
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", r.stdout))
    return passed > 0 and failed == 0, f"{passed} passed, {failed} failed"


def build(backend, cwd, env, which):
    """The kernels and foehn of a tree; whether both are built."""
    features = ["--features", backend] if backend in ("cuda", "hip") else []
    if features:
        kernels = [sys.executable, "gpu/ptx-kernels/build.py"] + (["--amd"] if backend == "hip" else [])
        if not step(f"build the kernels{which}", kernels, lambda r: (True, r.stdout.strip().splitlines()[-1][-110:]), cwd):
            return False
    return step(f"build foehn{which}", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", *features], lambda _: (True, "foehn built"), cwd, env)


def run(name, foehn, cwd, case):
    """A run of the gear with a foehn; its summary, or None."""
    key = re.sub("[^a-z0-9]+", "-", name.lower()).strip("-")
    out = WORK / key
    shutil.rmtree(out, ignore_errors=True)
    given = WORK / f"{key}.json"
    given.write_text(json.dumps({"case": str(case), "out": str(out)}), encoding="utf-8")
    found = {}

    def judge(_):
        s = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
        found.update(s, out=out)
        steps = sum(v for k, v in s["seconds"].items() if k != "start")
        text = (
            f"{s['particles']:,} particles of oil and {s['wall_particles']:,} of the walls, {s['steps']:,} steps in {steps:.1f} s after a start of {s['seconds']['start']:.0f} s, "
            f"{s['lost']} lost, {s['particle_steps_per_second'] / 1e6:.2f} million particle steps per second, {s['device']}"
        )
        return s["lost"] == 0, text

    ok = step(name, [foehn, "call", "sph.run", "--input", given, "--json"], judge, cwd)
    return found if ok else None


def seconds_of(s):
    """The seconds of the steps of a run: all but its start."""
    return sum(v for k, v in s["seconds"].items() if k != "start")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backend", default="cuda", choices=["cuda", "hip", "cpu-kernels", "cpu"])
    p.add_argument("--before", metavar="REF", help="the commit before the change: its solver runs the same steps")
    p.add_argument("--size", type=float, default=1.0, metavar="MM", help="size of the particles at the teeth")
    p.add_argument("--end", type=float, default=0.002, metavar="SECONDS", help="length of the runs")
    p.add_argument("--binary", type=Path, metavar="PATH", help="this foehn instead of a build")
    p.add_argument("--before-binary", type=Path, metavar="PATH", help="this foehn of the commit before instead of a worktree and a build")
    p.add_argument("--no-tests", action="store_true", help="without the tests")
    a = p.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    print(f"The particle solver ({a.backend}): the same results in less time" + (f" (CUDA_VISIBLE_DEVICES={os.environ['CUDA_VISIBLE_DEVICES']})" if os.environ.get("CUDA_VISIBLE_DEVICES") else ""))
    if not a.no_tests:
        step("tests: lists and loads", ["cargo", "test", "--locked", "--release", "-p", "foehncraft-sph", "--lib"], tests)
        kept = ["a_restart_keeps_the_bits", "results_do_not_depend_on_the_threads", "gpu_kernels_agree_with_the_cpu_solver"]
        step("tests: restart, threads, devices", ["cargo", "test", "--locked", "--release", "-p", "foehncraft-sph", "--test", "sph", "--", *kept], tests)

    size = a.size * 1e-3
    text = case_text(size, RPM, a.end, a.backend)
    for pattern, value in ((r"(?m)^particles_every = .*$", f"particles_every = {a.end!r}"), (r"(?m)^monitor_every = .*$", f"monitor_every = {a.end / 20!r}")):
        text, n = re.subn(pattern, value, text)
        if n != 1:
            raise ValueError(f"the gear case: {n} matches of `{pattern}`")
    case = WORK / f"gear-{a.size:g}mm-{a.backend}.toml"
    case.write_text(text, encoding="utf-8")

    foehn = a.binary.resolve() if a.binary else TARGET / "release" / EXE
    now = None
    if a.binary or build(a.backend, ROOT, {}, ""):
        now = run(f"gear, {a.size:g} mm, now", foehn, ROOT, case)
    if now and "passes" in now:
        total = seconds_of(now)
        split = ", ".join(f"{name} {100 * now['passes'][key] / total:.0f} %" for key, name in PASSES if now["passes"].get(key, 0.0) > 0.005 * total)
        print(f"      where the time of the steps goes: {split}")

    before = None
    if a.before_binary:
        before = run(f"gear, {a.size:g} mm, before", a.before_binary.resolve(), ROOT, case)
    elif a.before:
        t0 = time.time()
        quiet = {"capture_output": True, "text": True, "check": False, "cwd": ROOT}
        subprocess.run(["git", "worktree", "remove", "--force", str(TREE)], **quiet)
        shutil.rmtree(TREE, ignore_errors=True)
        subprocess.run(["git", "worktree", "prune"], **quiet)
        made = subprocess.run(["git", "worktree", "add", "--detach", str(TREE), a.before], **quiet)
        head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], **(quiet | {"cwd": TREE if made.returncode == 0 else ROOT}))
        here = subprocess.run(["git", "rev-parse", "--short", "HEAD"], **quiet)
        ok = report(made.returncode == 0, "worktree of the commit before", f"{a.before} = {head.stdout.strip()}, now {here.stdout.strip()}" if made.returncode == 0 else made.stderr.strip()[-200:], time.time() - t0)
        if ok and build(a.backend, TREE, {"CARGO_TARGET_DIR": str(BEFORE_TARGET)}, ", before"):
            # (from its own tree: the kernels of a GPU lie below it)
            before = run(f"gear, {a.size:g} mm, before", BEFORE_TARGET / "release" / EXE, TREE, case)
        subprocess.run(["git", "worktree", "remove", "--force", str(TREE)], **quiet)
    else:
        print("No commit before (--before REF): the tests and the run of the present code only.")

    if now and before:
        same = []
        for file in ("sph.csv", "restart.sph"):
            x, y = (r["out"] / file for r in (now, before))
            if not (x.exists() and y.exists()):
                same.append(f"{file} missing")
            elif x.read_bytes() != y.read_bytes():
                same.append(f"{file} differs")
        rows = len((now["out"] / "sph.csv").read_text(encoding="utf-8").splitlines()) - 1
        equal = not same and now["steps"] == before["steps"] and now["particles"] == before["particles"]
        report(equal, "the same results", f"{now['steps']:,} steps, {now['particles']:,} particles: the {rows} monitor rows and the restart file are the same byte by byte" if equal else f"{', '.join(same) or 'other steps or particles'}: {now['out']} against {before['out']}")
        t, b = seconds_of(now), seconds_of(before)
        floor = LESS.get(a.backend, LESS_ELSEWHERE) if size <= FINE else LESS_ELSEWHERE
        report(b / t > floor, "less time", f"the steps take {t:.1f} s, before {b:.1f} s: {b / t:.2f} times as fast (more than {floor:g}); lists {now['seconds']['lists']:.1f} s, before {before['seconds']['lists']:.1f} s")
        print("\n| Device | Particles at the teeth | Particles | Steps | Seconds before | Seconds now | Times as fast | Lists before | Lists now |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        print(f"| {now['device']} | {a.size:g} mm | {now['particles'] + now['wall_particles']:,} | {now['steps']:,} | {b:.1f} | {t:.1f} | {b / t:.2f} | {before['seconds']['lists']:.1f} s | {now['seconds']['lists']:.1f} s |\n")
    failed = results.count(False)
    print(f"{failed} OF {len(results)} STEPS FAILED (logs: {WORK})" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
