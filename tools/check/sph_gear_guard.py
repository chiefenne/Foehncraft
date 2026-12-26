"""Does the gear get past the points where its 1 mm runs stopped?

    python3 tools/check/sph_gear_guard.py

Call it in the folder of the repository that holds the stopped runs of
tools/check/sph_gear.py (target/sph-gear/). It goes on from their restart
files with the solver of this checkout, to a little past the time at which
they stopped. It leaves the stopped runs as they are. Then it runs the check
of the surface tension between a gas and a liquid on the GPU. Output:
target/sph-gear-guard/. A throwaway check: the torque is judged by
sph_gear.py, not here.
"""

import csv
import json
import re
import shutil
import subprocess
import sys
import time

from sph_gear import FOEHN, ROOT, WORK, last_row, report, results, step

OUT = WORK.parent / "sph-gear-guard"
# run, time at which it stopped (s), time to run to (s)
RUNS = [("cuda-1mm-1000rpm", 0.4326, 0.47), ("cuda-1mm-3000rpm", 0.2671, 0.29)]


def head_of(restart):
    with restart.open("rb") as f:
        f.readline()
        return json.loads(f.readline())


def restart_of(run, stopped):
    """The newest restart file from before the point where the run stopped."""
    files = [WORK / run / "restart.sph", WORK.parent / "sph-gear-blowup" / run / "start.sph"]
    files += [d / "restart.sph" for d in WORK.glob(f"{run}-old-*")]
    before = [(head_of(f)["time"], f) for f in files if f.exists()]
    before = [(t, f) for t, f in before if stopped - 0.05 < t < stopped - 1e-4]
    return max(before)[1] if before else None


def go_on(run, stopped, end):
    name = f"{run[5:8]} at {run[9:]}"
    t0 = time.time()
    found = restart_of(run, stopped)
    case = WORK / f"{run}.toml"
    if not (found and case.exists()):
        report(False, name, f"no restart file from before {stopped} s or no case file below {WORK}", 0.0)
        return
    out = OUT / run
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    start = OUT / f"{run}.start.sph"
    shutil.copy2(found, start)
    first = head_of(start)["time"]
    text = case.read_text(encoding="utf-8")
    for key, value in (("end", end), ("particles_every", 0.0)):
        text, n = re.subn(rf"(?m)^{key} = .*$", f"{key} = {value!r}", text)
        if n != 1:
            report(False, name, f"the case has {n} lines `{key} =`", 0.0)
            return
    (OUT / f"{run}.toml").write_text(text, encoding="utf-8")
    given = OUT / f"{run}.json"
    given.write_text(json.dumps({"case": str(OUT / f"{run}.toml"), "out": str(out), "restart": str(start)}), encoding="utf-8")
    with (OUT / f"{run}.log").open("w", encoding="utf-8") as log:
        p = subprocess.Popen([str(FOEHN), "call", "sph.run", "--input", str(given), "--json"], cwd=ROOT, stdout=log, stderr=log)
        while p.poll() is None:
            time.sleep(5)
            row = last_row(out / "sph.csv") if (out / "sph.csv").exists() else None
            try:
                at = f"t = {float(row[1]):.4f}" if row else "starts"
            except (ValueError, IndexError):
                at = "starts"
            sys.stdout.write(f"  ...  {name}: {at} of {end:g} s      \r")
            sys.stdout.flush()
    rows = []
    if (out / "sph.csv").exists():
        with (out / "sph.csv").open(encoding="utf-8") as f:
            rows = [r for r in csv.DictReader(f) if r.get("max_speed")]
    fastest = max((float(r["max_speed"]) for r in rows), default=float("nan"))
    reached = float(rows[-1]["time"]) if rows else first
    said = re.findall(r'"message": "([^"]*)"', (OUT / f"{run}.log").read_text(encoding="utf-8", errors="replace"))
    text = f"from t = {first:.4f} to {reached:.4f} s, fastest {fastest:.1f} m/s (the run before stopped at {stopped} s)"
    if p.returncode != 0:
        text += f"; {said[-1] if said else 'see ' + str(OUT / (run + '.log'))}"
    report(p.returncode == 0 and reached >= end * (1 - 1e-3), name, text, time.time() - t0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("The gear past the points where its 1 mm runs stopped (cuda)")
    built = step("build the kernels", [sys.executable, "gpu/ptx-kernels/build.py"], lambda r: (True, r.stdout.strip().splitlines()[-1]))
    built = built and step("build foehn", ["cargo", "build", "--locked", "--release", "-p", "foehncraft-cli", "--features", "cuda"], lambda _: (True, "foehn built"))
    for run, stopped, end in RUNS if built else []:
        go_on(run, stopped, end)
    if built:
        # (the one GPU check of the stack that sph_stack.py does not hold)
        last = lambda r: r.stdout.strip().splitlines()[-1]
        step("surface tension of gas and water", [sys.executable, "tools/check/sph_gas_surface.py", "--backend", "cuda"], lambda r: (last(r).startswith("ALL"), last(r)))
    failed = results.count(False)
    print(f"{failed} OF {len(results)} STEPS FAILED (logs: {OUT})" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
