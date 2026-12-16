"""One command that checks stage A of the GPU multigrid setup plan: the
value refresh of a multigrid hierarchy, `[solver] multigrid_refresh =
"values"` (D498), the default since #422.

    python3 tools/check/multigrid_value_refresh.py           # any machine
    python3 tools/check/multigrid_value_refresh.py --gpu     # a machine with an NVIDIA GPU

On a machine with several GPUs select one by its UUID (`nvidia-smi -L`):
CUDA_VISIBLE_DEVICES=GPU-... ; the first step names the GPU it uses.

It builds foehn from this checkout and from a reference commit (default:
where this branch leaves origin/main; `--reference REV` takes another, for
example `v2.2.0`) in a worktree below target/, runs the multigrid unit
tests (a refresh keeps the structure of the full setup, gives the same
bits on 1 and 3 threads, falls back to a full setup when the strong
connections drift, has no history so that its seed rebuilds it, and its
preconditioned CG needs as many iterations),
and runs three cases:

- cavity_poly3d_gpu.toml (970 k cells, SIMPLEC, 30 iterations),
- cylinder_re100_gpu.toml (98 k cells, PISO, 200 steps),
- the laptop heat pipe (examples/applications/laptop_heat_pipe, level 1,
  127 k fluid cells, coupled, conjugate, 60 iterations; its energy
  hierarchy is set up on every outer iteration).

For each case: the reference, this checkout with `full` (which must give
the bits of a reference from before #422: `full` stays what 2.2 gives),
and this checkout with `values` (the default). The `values` line prints how many setups
were refreshes, the multigrid setup seconds (for the heat pipe the energy
setups are in the same row now), the time per cell and iteration, and the
inner iterations of the multigrid-preconditioned solves (pressure CG;
the energy BiCGSTAB of the heat pipe) summed over the run against those of
`full`; it passes when they are at most 25 % more (the kept aggregates of
the coupled solver's pressure cost the heat pipe about 16 %; the cavity
and the cylinder need fewer). The heat pipe also runs
to convergence with both settings: the outer iterations must agree to 10 %
and the thermal resistance to 0.5 %. A restart with `values` must
continue bit for bit (the conjugate heated wall from iteration 40 of 80,
the cylinder from step 20 of 40; tools/check/restart_continues.py). A refresh is the same on any number
of threads: the cylinder over 40 steps with `values` on one thread must
give the bits of the run on all threads.

With `--gpu` the cases run on the CPU and on the GPU (feature `cuda`); the
GPU line also prints the stage A target of the plan (RTX 2080: cavity
230, cylinder 650, heat pipe 2600 ns per cell and iteration); a missed
target is noted, not failed.

`--threads N` sets the CPU threads (default: all, at most 16). `--only
WORDS` runs the builds and then only the steps whose name contains one of
the words (comma separated). `--profile NAME` builds with another cargo
profile (default `ci`). One line per step: PASS or FAIL with the numbers;
the output of each step is kept in target/multigrid-refresh-check/NN-step.log.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.
"""

import csv
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.check.gpu_selected import QUERY, selected

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "multigrid-refresh-check"
HP_DIR = REPO / "examples" / "applications" / "laptop_heat_pipe"

# inner iterations of `values` may exceed those of `full` by this much
MORE_ITERATIONS = 1.25
# outer iterations to convergence and thermal resistance of the heat pipe
MORE_OUTER = 1.10
RESISTANCE = 0.005
# the GPU targets of stage A in ns per cell and iteration (RTX 2080, plan
# foehncraft/assessments/gpu-multigrid-setup-plan.md)
GPU_TARGET = {"cavity": 230, "cylinder": 650, "heat_pipe": 2600}
VALUES = ["--set", "solver.multigrid_refresh=values"]
FULL = ["--set", "solver.multigrid_refresh=full"]

results = []
only = []
numbers = {}
SM = ""


def run(command, env=None, cwd=REPO):
    start = time.time()
    full = dict(os.environ, **(env or {}))
    done = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False, env=full)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge, env=None, cwd=REPO, always=False):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and not always and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    try:
        status, out, err, seconds = run(command, env, cwd)
    except FileNotFoundError as problem:
        status, out, err, seconds = 127, "", str(problem), 0.0
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(map(str, command)) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, AttributeError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<44} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def tests(least):
    def judge(status, out, err):
        passed = sum(int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out))
        failed = sum(int(n) for n in re.findall(r"test result: \w+\. \d+ passed; (\d+) failed", out))
        ok = status == 0 and failed == 0 and passed >= least
        return ok, f"{passed} passed, {failed} failed" + ("" if passed >= least else f" (expected at least {least})")

    return judge


def inner(outdir):
    """Inner iterations of the multigrid-preconditioned solves, summed over the run."""
    for name in ("residuals.csv", "history.csv"):
        path = Path(outdir) / name
        if path.exists():
            rows = list(csv.DictReader(line for line in path.open() if not line.startswith("#")))
            return {col: sum(int(float(r[col])) for r in rows if r.get(col))
                    for col in ("cg", "bicgstab_energy") if rows and col in rows[0]}
    return {}


def report(text, outdir):
    """The time per cell, the setup rows of the run report and the inner iterations."""
    out = {}
    m = re.search(r"Per cell and (?:iteration|step)\s+(\d+) ns", text)
    if m:
        out["ns"] = int(m.group(1))
    m = re.search(r"\*\s+Multigrid setup\s+([\d.]+) s", text)
    out["setup"] = float(m.group(1)) if m else 0.0
    m = re.search(r"of which refreshes\s+(\d+) of (\d+) setups", text)
    out["refreshed"], out["setups"] = (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    out["inner"] = inner(outdir)
    result = Path(outdir) / "result.json"
    if result.exists():
        solve = json.loads(result.read_text())["solves"][0]
        out["iterations"], out["converged"] = solve.get("iterations"), solve.get("converged")
        pipes = solve.get("heat_pipe") or []
        if pipes:
            out["resistance"] = pipes[0]["thermal_resistance"]
    return out


def flow(key, binary, case, outdir, extra, threads, backend="cpu"):
    """A run of a case; it keeps the numbers of the report under `key`."""
    command = [str(binary), "flow", str(case), "--backend", backend, "--out", str(outdir), *extra]
    if threads:
        command += ["--threads", str(threads)]

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        got = report(out + err, outdir)
        numbers[key] = got
        note = f"{got.get('ns', '?')} ns/cell, setup {got['setup']:.2f} s"
        if got["setups"]:
            note += f" ({got['refreshed']} of {got['setups']} refreshed)"
        return "ns" in got, note

    return command, judge


def compare(a, b, what="bitwise equal"):
    """compare_runs of two run folders (across versions: the provenance differs by design)."""
    command = [sys.executable, "-m", "tools.check.compare_runs", "--across-versions", str(a), str(b)]
    return command, (lambda status, out, err: (status == 0, what if status == 0 else last_line(out or err)))


def values_judge(full_key, key, case, outdir, gpu):
    """A `values` run against the `full` run of the same binary."""
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        got = report(out + err, outdir)
        numbers[key] = got
        ref = numbers[full_key]
        ok = got["refreshed"] > 0 and "ns" in got
        note = (f"{got['refreshed']} of {got['setups']} refreshed; setup {ref['setup']:.2f} -> {got['setup']:.2f} s, "
                f"{ref['ns']} -> {got['ns']} ns/cell")
        for col, label in (("cg", "pressure"), ("bicgstab_energy", "energy")):
            if col in got["inner"] and col in ref["inner"]:
                a, b = ref["inner"][col], got["inner"][col]
                ok &= b <= MORE_ITERATIONS * a + 2
                note += f"; {label} {a} -> {b} inner"
        if gpu and case in GPU_TARGET:
            target = GPU_TARGET[case]
            note += f"; A target {target}: " + ("met" if got["ns"] <= target else "not met")
        return ok, note

    return judge


def converged_judge(full_key, key, outdir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        got = report(out + err, outdir)
        numbers[key] = got
        ref = numbers[full_key]
        ok = bool(got.get("converged")) and got["iterations"] <= MORE_OUTER * ref["iterations"] + 2
        dr = abs(got["resistance"] / ref["resistance"] - 1.0)
        ok &= dr <= RESISTANCE
        return ok, (f"{ref['iterations']} -> {got['iterations']} outer iterations, R_th {ref['resistance']:.4f} -> "
                    f"{got['resistance']:.4f} K/W ({100 * dr:.2f} %); setup {ref['setup']:.1f} -> "
                    f"{got['setup']:.1f} s ({got['refreshed']} of {got['setups']} refreshed), "
                    f"{ref['ns']} -> {got['ns']} ns/cell")

    return judge


def gpu_found(status, out, err):
    global SM
    if status != 0:
        return False, "no NVIDIA GPU or driver: " + last_line(err or out)
    name, cc, note = selected(out)
    SM = cc.replace(".", "")
    ok = int(SM) >= 70
    return ok, f"{name}, compute capability {cc} ({note})" + ("" if ok else "; 7.0 or newer needed")


def git(*args):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True, check=False).stdout.strip()


def main():
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    threads = int(sys.argv[sys.argv.index("--threads") + 1]) if "--threads" in sys.argv else min(os.cpu_count() or 1, 16)
    gpu = "--gpu" in sys.argv
    WORK.mkdir(parents=True, exist_ok=True)
    print("Multigrid value refresh, stage A: `full` unchanged, `values` refreshes and converges as fast"
          + (" - with this machine's GPU" if gpu else ""))

    if "--reference" in sys.argv:
        ref_rev = sys.argv[sys.argv.index("--reference") + 1]
    else:
        subprocess.run(["git", "fetch", "--quiet", "origin", "main"], cwd=REPO, check=False)
        ref_rev = git("merge-base", "HEAD", "origin/main") or "origin/main"
    ref_tree = WORK / "reference"
    ref_target = WORK / "reference-target"
    new_bin = TARGET / profile / "foehn"
    ref_bin = ref_target / profile / "foehn"
    feats = ["--features", "cuda"] if gpu else []

    if gpu:
        if not step("GPU found", QUERY, gpu_found, always=True):
            return finish()
        from tools.bench.stage5_cloud import rust

        rust()  # (installs Rust where there is none, as on Colab)
        if not step("PTX kernels for the GPU", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
                    exit_ok("kernels built"), always=True):
            return finish()
    have = subprocess.run([sys.executable, "-c", "import h5py, numpy"], capture_output=True, check=False).returncode == 0
    step("python modules h5py, numpy",
         [sys.executable, "-c", "import h5py, numpy"] if have else
         [sys.executable, "-m", "pip", "install", "--user", "h5py", "numpy"],
         exit_ok("present" if have else "installed with pip --user"), always=True)
    if not step("build foehn (this checkout)", ["cargo", "build", "--locked", "--profile", profile, "-p",
                                                "foehncraft-cli", *feats],
                exit_ok(f"{new_bin.relative_to(REPO) if new_bin.is_relative_to(REPO) else new_bin}"), always=True):
        return finish()
    short = git("rev-parse", "--short", ref_rev) or ref_rev
    if ref_tree.exists():
        command = ["git", "-C", str(ref_tree), "checkout", "--quiet", "--detach", ref_rev]
    else:
        command = ["git", "worktree", "add", "--quiet", "--detach", str(ref_tree), ref_rev]
    if not step("reference worktree", command, exit_ok(f"{ref_rev} ({short}) in target/"), always=True):
        return finish()
    if gpu:
        step("PTX kernels of the reference", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
             exit_ok("kernels built"), cwd=ref_tree, always=True)
    if not step("build foehn (reference)", ["cargo", "build", "--locked", "--profile", profile, "-p",
                                            "foehncraft-cli", *feats],
                exit_ok(f"reference {short} built"), env={"CARGO_TARGET_DIR": str(ref_target)}, cwd=ref_tree,
                always=True):
        return finish()

    step("multigrid unit tests", ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-fv",
                                  "--lib", "amg"], tests(24))

    mesh = HP_DIR / "heat_pipe_L1.msh"
    if not mesh.exists():
        step("heat pipe mesh (gmsh, level 1)", [sys.executable, str(HP_DIR / "mesh.py")],
             exit_ok("heat_pipe_L1.msh written"), cwd=HP_DIR, always=True)
    hp_extra = ["--max-iterations", "60", "--set", "verification.require_convergence=false"]
    cases = (
        ("cavity", REPO / "examples/cases/flow/cavity_poly3d_gpu.toml", []),
        ("cylinder", REPO / "examples/cases/flow/cylinder_re100_gpu.toml", []),
        ("heat_pipe", HP_DIR / "case.toml", hp_extra),
    )
    backends = (("cpu", "cpu"), ("gpu", "cuda")) if gpu else (("cpu", "cpu"),)
    for key, case, extra in cases:
        for label, backend in backends:
            where = WORK / key / label
            tag = f"{key} {label.upper()}"
            step(f"{tag}: reference", *flow(f"{key}-{label}-ref", ref_bin, case, where / "reference", extra,
                                             threads, backend))
            if step(f"{tag}: full", *flow(f"{key}-{label}-full", new_bin, case, where / "full", extra + FULL,
                                           threads, backend)):
                step(f"{tag}: full = reference bit for bit", *compare(where / "reference", where / "full"))
                command, _ = flow(f"{key}-{label}-values", new_bin, case, where / "values", extra + VALUES,
                                  threads, backend)
                step(f"{tag}: values", command,
                     values_judge(f"{key}-{label}-full", f"{key}-{label}-values", key, where / "values",
                                  gpu=label == "gpu"))

    # the heat pipe to convergence: outer iterations and result
    label, backend = backends[-1]
    conv = ["--max-iterations", "1500"]
    where = WORK / "heat_pipe_converged" / label
    if step(f"heat pipe converged {label.upper()}: full",
            *flow("hpc-full", new_bin, HP_DIR / "case.toml", where / "full", conv + FULL, threads, backend)):
        command, _ = flow("hpc-values", new_bin, HP_DIR / "case.toml", where / "values", conv + VALUES, threads,
                          backend)
        step(f"heat pipe converged {label.upper()}: values", command,
             converged_judge("hpc-full", "hpc-values", where / "values"))

    # a restart with values continues bit for bit (the restart file keeps
    # each slot's last full setup): a steady conjugate run (flow and energy
    # devices) and a transient run
    for name, case, at, more in (
        # (the heat pipe's variable density does not restart a steady run yet)
        ("heated wall", REPO / "examples/cases/flow/cht_heated_wall.toml", 40,
         ["solver.max_iterations=80", "verification.require_convergence=false"]),
        ("cylinder", REPO / "examples/cases/flow/cylinder_re100_gpu.toml", 20, ["time.steps=40"]),
    ):
        command = [sys.executable, "-m", "tools.check.restart_continues", str(new_bin), str(case), str(at),
                   str(WORK / "restart" / name.replace(" ", "_")), *more, f"run.threads={threads}"]
        step(f"{name}: restart with values continues bit for bit", command, exit_ok("same restart and fields"))

    # a refresh gives the same bits on any number of threads
    cyl = REPO / "examples/cases/flow/cylinder_re100_gpu.toml"
    shorter = ["--set", "time.steps=40", *VALUES]
    base = WORK / "cylinder-40"
    if threads > 1:
        step("cylinder 40 steps values, all threads", *flow("c40", new_bin, cyl, base / "all", shorter, threads))
        step("cylinder 40 steps values, 1 thread", *flow("c40-t1", new_bin, cyl, base / "one", shorter, 1))
        step("values: 1 thread = all threads bit for bit", *compare(base / "all", base / "one"))
    return finish()


def finish():
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
