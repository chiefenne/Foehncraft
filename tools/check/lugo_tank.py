"""One command for the Lugo-Hinojosa stirred-tank benchmark (flat baffles, first round).

    python3 tools/check/lugo_tank.py
    python3 tools/check/lugo_tank.py --models realizable-k-epsilon,k-omega-sst --level 0 --iterations 2000

Paper: J.E. Lugo-Hinojosa et al., Chem. Eng. Process. Process Intensif. 216
(2025) 110466, doi:10.1016/j.cep.2025.110466. 12 L tank, 4-blade 45 degree
pitched-blade turbine, 500 rpm, water, measured power number Np = 1.18 with
four flat baffles.

It builds foehn, builds the Gmsh mesh (pip install gmsh), runs the steady MRF
case once per model and prints one line per step: PASS or FAIL, the power
number Np = P / (rho N^3 D^5) from the shaft power of the log, its distance to
the measurement and the iterations. A run passes when it finishes without
diverging and Np lies within 30 percent of the measurement; the distance is
printed either way, it is the result of the benchmark. Everything the steps
write is kept below target/lugo-tank-check/ (NN-step.log, the mesh, the run
folders). Nothing is written outside target/.
"""

import argparse
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "target" / "lugo-tank-check"
CASE = REPO / "examples/applications/stirred_tank_tubular"
RHO, D, N_REV, NP_PAPER = 998.2, 0.0833, 500.0 / 60.0, 1.18
results = []


def step(name, command, judge, cwd=REPO):
    n = len(results) + 1
    t0 = time.time()
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False)
    log = WORK / f"{n:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(map(str, command)) + f"\n[exit {done.returncode}]\n{done.stdout}\n--- stderr\n{done.stderr}\n")
    try:
        ok, note = judge(done.returncode, done.stdout + done.stderr)
    except (ValueError, IndexError, AttributeError) as problem:
        ok, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name:<44}  {note}  [{time.time() - t0:.0f} s]" + ("" if ok else f"   -> {log}"), flush=True)


def run_ok(code, out):
    return code == 0, "ok"


def judge_run(code, out):
    power = re.search(r"Shaft power[^\n]*?([+-]?\d\.\d+E[+-]\d+)\s*W", out)
    iters = re.findall(r"^\s*(\d+)\s", out, re.M)
    if code != 0 or power is None:
        return False, "no result (diverged or stopped)"
    p = float(power.group(1))
    np_ = p / (RHO * N_REV**3 * D**5)
    dist = 100.0 * (np_ / NP_PAPER - 1.0)
    return abs(dist) <= 30.0, f"Np {np_:.3f} ({dist:+.0f} % vs paper {NP_PAPER}), shaft power {p:.2f} W"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", default="realizable-k-epsilon,k-omega-sst")
    ap.add_argument("--level", type=int, default=0)
    ap.add_argument("--iterations", type=int, default=2000)
    ap.add_argument("--baffles", default="flat")
    a = ap.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = REPO / "target" / "release" / "foehn"
    step("build foehn (release)", ["cargo", "build", "--release", "-p", "foehncraft-cli"], run_ok)
    mesh = WORK / f"tank_{a.baffles}_L{a.level}.msh"
    step(f"mesh {a.baffles} level {a.level}", [sys.executable, str(CASE / "mesh.py"), "--baffles", a.baffles,
         "--level", str(a.level), "--out", str(WORK)], lambda c, o: (c == 0 and mesh.exists(), o.strip().splitlines()[-1].split(": ")[-1] if c == 0 else "failed"))
    for model in a.models.split(","):
        out = WORK / f"run_{model}"
        shutil.rmtree(out, ignore_errors=True)
        wall = "automatic" if model == "k-omega-sst" else "standard"
        step(f"run {model} ({a.iterations} iterations max)",
             [str(foehn), "flow", str(CASE / "case.toml"), "--set", f"mesh.file={mesh}", "--set", f"turbulence.model={model}",
              "--set", f"turbulence.wall_treatment={wall}", "--set", f"solver.max_iterations={a.iterations}", "--out", str(out)], judge_run)
    bad = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not bad else f"{bad} OF {len(results)} STEPS FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
