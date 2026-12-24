"""A GPU run before and after a change on one card (GPU plan G1c, recipe 438):
the sweep of `tools/check/gpu_sweep.py` on a commit before the change and on the
current checkout, on the same GPU, with the copies and the speed-up of each model
side by side.

    python3 tools/check/gpu_before_after.py --before REF            # a machine with an NVIDIA GPU
    python3 tools/check/gpu_before_after.py --before REF --only all-speed
    python3 tools/check/gpu_before_after.py --before REF --cpu-only # any machine: copies only

On a machine with several GPUs select one by its UUID first (`nvidia-smi -L`):
CUDA_VISIBLE_DEVICES=GPU-... ; both sweeps then run on that card, and each names
the GPU it used. REF is any commit, branch or tag (for a merged change, its
parent: `<merge commit>~1`). The commit before is checked out in a worktree
below target/ with its own build folder (docs/pitfalls.md: one build folder for
two worktrees serves the old binary) and runs the sweep script of the current
checkout, so models added with the change are measured before it, too.
`--only WORDS` (default `all-speed`) and `--no-sizes` go to both sweeps.

One line per step: PASS or FAIL, the step, its numbers and seconds; the last
line says whether every step passed (exit status 0 only then). The chart goes
to target/gpu-before-after/gpu_sweep_before_after.png, the two tables next to
it; without matplotlib, or when no model's copies changed by more than 5 %,
the chart step prints SKIP and is not counted. It
writes only below target/. A sweep with a failed row still gives its table;
tables and chart of an earlier run are removed at the start.
"""

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "gpu-before-after"
TREE = WORK / "before-worktree"

results = []


def arg(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def line(ok, name, note, seconds):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name:34s} {note}  [{seconds:.0f} s]", flush=True)
    return ok


def run(command, cwd=REPO, env=None):
    start = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False,
                          env=dict(os.environ, **(env or {})))
    return done, time.time() - start


def sweep(name, cwd, extra, env, log, summary, keep):
    """One sweep; its summary and table (in the folder `summary`) are copied to WORK as
    `keep`.json and `keep`_table.md if this run wrote them, also when a row failed."""
    began = time.time()
    done, s = run([sys.executable, "tools/check/gpu_sweep.py", *extra], cwd=cwd, env=env)
    log.write_text(done.stdout + done.stderr)
    last = ((done.stdout.strip().splitlines() or ["no output"])[-1])
    gpu = next((x for x in done.stdout.splitlines() if "compute capability" in x or "dry run" in x), "")
    ok = done.returncode == 0 and "STEPS PASSED" in last and "NOT" not in last
    line(ok, name, f"{last}; {gpu.strip()[:70]}", s)
    for source, target in (("sweep_summary.json", f"{keep}.json"), ("sweep_table.md", f"{keep}_table.md")):
        # (a file of an earlier run keeps its old time)
        if (summary / source).is_file() and (summary / source).stat().st_mtime >= began - 1.0:
            shutil.copy(summary / source, WORK / target)


def main():
    before = arg("--before")
    if not before:
        print(__doc__)
        return 2
    only = arg("--only", "all-speed")
    extra = ["--only", only]
    if "--cpu-only" in sys.argv:
        extra.append("--cpu-only")
    if "--no-sizes" in sys.argv:
        extra.append("--no-sizes")
    WORK.mkdir(parents=True, exist_ok=True)
    # nothing of an earlier run may stand in for a sweep that does not finish
    for old in ("before.json", "after.json", "before_table.md", "after_table.md", "gpu_sweep_before_after.png"):
        (WORK / old).unlink(missing_ok=True)
    print("GPU sweep before and after a change, one card"
          + (f" (CUDA_VISIBLE_DEVICES={os.environ['CUDA_VISIBLE_DEVICES']})"
             if os.environ.get("CUDA_VISIBLE_DEVICES") else ""))

    # the commit before, in its own worktree and build folder
    start = time.time()
    run(["git", "worktree", "remove", "--force", str(TREE)])
    shutil.rmtree(TREE, ignore_errors=True)
    run(["git", "worktree", "prune"])
    done, _ = run(["git", "worktree", "add", "--detach", str(TREE), before])
    head, _ = run(["git", "rev-parse", "--short", "HEAD"], cwd=TREE if done.returncode == 0 else REPO)
    if not line(done.returncode == 0, "worktree of the commit before",
                f"{before} = {head.stdout.strip()}" if done.returncode == 0 else done.stderr.strip()[-100:],
                time.time() - start):
        return finish()
    # the sweep of the current checkout in both trees: models added with the
    # change (the two-way sprays of G8) are measured before it, too
    if done.returncode == 0:
        shutil.copy(REPO / "tools" / "check" / "gpu_sweep.py", TREE / "tools" / "check" / "gpu_sweep.py")
    now, _ = run(["git", "rev-parse", "--short", "HEAD"])
    print(f"      after: the current checkout {now.stdout.strip()}")

    env_before = {"CARGO_TARGET_DIR": str(WORK / "before-target")}
    sweep("sweep before (build + runs)", TREE, extra, env_before, WORK / "before.log",
          WORK / "before-target" / "gpu-sweep", "before")
    sweep("sweep after (build + runs)", REPO, extra, {}, WORK / "after.log", TARGET / "gpu-sweep", "after")
    if not ((WORK / "before.json").exists() and (WORK / "after.json").exists()):
        return finish()

    # the same card, model by model
    b = {r["case"] + str(r["cells"]): r for r in json.loads((WORK / "before.json").read_text())["rows"]}
    a = json.loads((WORK / "after.json").read_text())
    gb = json.loads((WORK / "before.json").read_text())["gpu"]
    line(gb == a["gpu"], "same GPU before and after", f"{a['gpu']}", 0)
    for r in a["rows"]:
        o = b.get(r["case"] + str(r["cells"]))
        if o is None:
            continue
        fewer = r["fields_per_iteration"] <= o["fields_per_iteration"] * 1.001
        # parcels that moved to the device (G8) send their packed results instead of the gas
        # fields coming to the host: on a small mesh with many parcels these are more numbers,
        # so such a row is judged by the time the copies take
        moved = r.get("parcels_on_device", 0.0) > o.get("parcels_on_device", 0.0)
        if moved and not fewer:
            fewer = r["transfer_share"] <= o["transfer_share"] + 0.02
        line(fewer, f"copies: {r['model'][:26]}",
             f"{o['fields_per_iteration']:.1f} -> {r['fields_per_iteration']:.1f} fields/iteration, "
             f"speed-up {o['speed_up']:.2f}x -> {r['speed_up']:.2f}x, "
             f"copies {100 * o['transfer_share']:.1f} -> {100 * r['transfer_share']:.1f} % of the run"
             + (f", parcel passes {100 * r['parcel_share']:.1f} % of the run, "
                f"{100 * r.get('parcels_on_device', 0.0):.0f} % of the parcel tracks on the device"
                if r.get("spray_share") else ""), 0)

    # the chart needs matplotlib: without it the step is skipped (not
    # counted), the two tables carry the numbers
    if importlib.util.find_spec("matplotlib") is None:
        print(f"SKIP  {'chart':34s} matplotlib is not installed (pip install matplotlib); "
              "the numbers are in the tables  [0 s]", flush=True)
    else:
        start = time.time()
        done, _ = run([sys.executable, "-m", "tools.plot.gpu_sweep", str(WORK), str(WORK / "after.json"),
                       "--before", str(WORK / "before.json")])
        last = (done.stderr.strip().splitlines() or ["no output"])[-1][:100]
        if done.returncode != 0 and last.startswith("no model changed"):
            # the chart shows the copies; a change that only makes kernels
            # faster leaves them as they were (#498)
            print(f"SKIP  {'chart':34s} no model copies more or less than before: nothing to draw; "
                  "the numbers are in the tables  [0 s]", flush=True)
        else:
            line(done.returncode == 0, "chart", str(WORK / "gpu_sweep_before_after.png")
                 if done.returncode == 0 else last, time.time() - start)
    run(["git", "worktree", "remove", "--force", str(TREE)])
    return finish()


def finish():
    n = len(results)
    if all(results):
        print(f"ALL {n} STEPS PASSED")
        return 0
    print(f"{results.count(False)} OF {n} STEPS FAILED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
