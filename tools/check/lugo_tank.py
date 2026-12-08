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
import json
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


def judge_run(code, out_text, folder=None):
    """A run that ends 'not converged' (exit 2) still has a result: judge it by what it wrote."""
    power = re.search(r"Shaft power[^\n]*?([+-]?\d\.\d+E[+-]\d+)\s*W", out_text)
    if code not in (0, 2) or power is None:
        return False, f"no result (exit {code}; see the log)"
    p = float(power.group(1))
    np_ = p / (RHO * N_REV**3 * D**5)
    dist = 100.0 * (np_ / NP_PAPER - 1.0)
    trend = ""
    run = (folder / "run.jsonl") if folder else None
    if run and run.exists():
        its = [json.loads(line) for line in run.read_text().splitlines() if line.startswith("{")]
        its = [d for d in its if d.get("type") == "iteration"]
        if its:
            last = its[-1]
            fl = max(d["turbulence_floors"][-1] for d in its[len(its) // 2:])
            trend = (f", {last['iteration']} its, momentum {max(last['momentum']):.1e}, continuity {last['continuity']:.1e}, "
                     f"turbulence {last['turbulence'][-1]:.1e}, floors max {fl} in 2nd half")
    return abs(dist) <= 30.0, f"Np {np_:.3f} ({dist:+.0f} % vs paper {NP_PAPER}), shaft power {p:.2f} W{trend}"


def cell_field(path, name):
    """The cell dataset `name` of a VTKHDF file (needs h5py and numpy)."""
    import h5py
    found = []
    with h5py.File(path, "r") as f:
        f.visititems(lambda n, o: found.append(o[()]) if n.split("/")[-1] == name and "CellData" in n and hasattr(o, "shape") else None)
    if not found:
        raise ValueError(f"no cell field {name} in {path}")
    return found[0]


def diagnose(a, foehn, mesh):
    """Mesh check, then a short run; prints where the worst cells are (VTKHDF files for MurmelCraft)."""
    import numpy as np
    mdir = WORK / "diagnose_mesh"
    step("mesh check (quality fields, mesh.vtkhdf)", [str(foehn), "mesh", str(mesh), "--out", str(mdir)], run_ok)

    def judge_mesh(code, out):
        sk = cell_field(mdir / "mesh.vtkhdf", "skewness")
        no = cell_field(mdir / "mesh.vtkhdf", "non_orthogonality")
        return code == 0, f"skewness max {sk.max():.2f} ({(sk > 0.9).sum()} cells above 0.9), non-orthogonality max {no.max():.0f} deg ({(no > 70).sum()} cells above 70)"
    step("mesh quality numbers", ["true"], judge_mesh)
    out = WORK / "diagnose_run"
    shutil.rmtree(out, ignore_errors=True)

    def judge_diag(code, text):
        f = out / "fields.vtkhdf"
        if not f.exists():
            return False, "no fields.vtkhdf written"
        mi = np.abs(cell_field(f, "mass_imbalance"))
        sk = cell_field(f, "skewness")
        cx = cell_field(f, "mass_imbalance")
        worst = int(np.argmax(mi))
        sp = cell_field(f, "speed")
        tip = 3.141592653589793 * N_REV * D
        ok = sp.max() < 2.0 * tip
        return ok, f"speed max {sp.max():.2f} m/s (tip {tip:.2f}, cell {int(np.argmax(sp))}); mass imbalance max {mi.max():.2e} (cell {worst}), {(mi > 1e-3).sum()} cells above 1e-3; skewness max {sk.max():.2f}; open {f} in MurmelCraft"
    step(f"run {a.models.split(',')[0]} {a.iterations} iterations with cell diagnostics",
         [str(foehn), "flow", str(CASE / "case.toml"), "--set", f"mesh.file={mesh}", "--set", f"turbulence.model={a.models.split(',')[0]}",
          "--set", f"solver.max_iterations={a.iterations}", "--set",
          'output.derived=["cell-diagnostics","y-plus","wall-distance","relative-velocity"]', "--out", str(out)],
         lambda c, t: judge_diag(0, t))
    bad = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not bad else f"{bad} OF {len(results)} STEPS FAILED")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", default="realizable-k-epsilon,k-omega-sst")
    ap.add_argument("--level", type=int, default=0)
    ap.add_argument("--iterations", type=int, default=2000)
    ap.add_argument("--baffles", default="flat")
    ap.add_argument("--wall", default="scalable", help="wall treatment of the k-epsilon models (the paper's standard wall functions trap k "
                    "in wall cells where the impeller jet hits the bottom: k floors, epsilon bursts; scalable does not); SST always uses automatic")
    ap.add_argument("--diagnose", action="store_true",
                    help="mesh check plus a short run (--iterations, default 10 here) that writes the cell diagnostics, then stop")
    a = ap.parse_args()
    if a.diagnose and "--iterations" not in sys.argv:
        a.iterations = 10
    WORK.mkdir(parents=True, exist_ok=True)
    foehn = REPO / "target" / "release" / "foehn"
    step("build foehn (release)", ["cargo", "build", "--release", "-p", "foehncraft-cli"], run_ok)
    mesh = WORK / f"tank_{a.baffles}_L{a.level}.msh"
    step(f"mesh {a.baffles} level {a.level}", [sys.executable, str(CASE / "mesh.py"), "--baffles", a.baffles,
         "--level", str(a.level), "--out", str(WORK)], lambda c, o: (c == 0 and mesh.exists(), o.strip().splitlines()[-1].split(": ")[-1] if c == 0 else "failed"))
    if a.diagnose:
        return diagnose(a, foehn, mesh)
    for model in a.models.split(","):
        out = WORK / f"run_{model}"
        shutil.rmtree(out, ignore_errors=True)
        wall = "automatic" if model == "k-omega-sst" else a.wall
        step(f"run {model} ({a.iterations} iterations max)",
             [str(foehn), "flow", str(CASE / "case.toml"), "--set", f"mesh.file={mesh}", "--set", f"turbulence.model={model}",
              "--set", f"turbulence.wall_treatment={wall}", "--set", f"solver.max_iterations={a.iterations}", "--out", str(out)], lambda c, t, o=out: judge_run(c, t, o))
    bad = results.count(False)
    print(f"ALL {len(results)} STEPS PASSED" if not bad else f"{bad} OF {len(results)} STEPS FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
