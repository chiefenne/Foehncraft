"""One command that checks stage D of the GPU multigrid setup plan (D498):
the host loops of the laptop heat pipe on the device, or on the cells and
faces of the interfaces alone.

    python3 tools/check/gpu_heat_pipe_loops.py                  # any machine (CPU steps)
    python3 tools/check/gpu_heat_pipe_loops.py --gpu            # a machine with an NVIDIA GPU
    python3 tools/check/gpu_heat_pipe_loops.py --gpu --no-cpu   # the short GPU run (Colab)

On a machine with several GPUs select one by its UUID (`nvidia-smi -L`):
CUDA_VISIBLE_DEVICES=GPU-... ; the first step names the GPU it uses. Run
one check at a time in a folder: two builds would overwrite each other.

It builds the kernels and checks them (R10), builds foehn from this
checkout and from a reference commit (default: where this branch leaves
origin/main; on main itself the commit before stage D; `--reference REV`
takes another) in a worktree below target/, and runs the kernel tests (the
porous sink against a tensor worked out by hand, the matrix comparison).

Then the laptop heat pipe (examples/applications/laptop_heat_pipe, level
1, 127 k fluid cells, coupled, conjugate) runs for 60 iterations with the
reference and with this checkout, on the CPU and with `--gpu` on the GPU.
The two must give the same files bit for bit on each device: stage D moves
loops, it changes no number. The "after" line prints the time per cell and
iteration, the seconds of the whole run (the search for the nearest wick
surface at the start is in no phase of the run-time table), and the copies
between host and device per iteration, before and after. With `--gpu` the
heat pipe also runs to convergence with both.

The target of the plan is 1300 ns per cell and iteration on an RTX 2080; a
missed target is noted, not failed. Where Nsight Systems (`nsys`) is
installed the heat pipe runs once more under it (SKIP, not counted,
without it).

Options as in gpu_multigrid_staged.py: `--no-cpu`, `--threads N`, `--only
WORDS`, `--profile NAME`, `--reference REV`. One line per step: PASS or
FAIL with the numbers; the output of each step is kept in
target/gpu-heat-pipe-loops-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.
"""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.check import gpu_multigrid_staged as base
from tools.check.gpu_selected import QUERY

WORK = base.TARGET / "gpu-heat-pipe-loops-check"
# the last commit of main before stage D
BEFORE = "7e0f9fe"
TARGET_NS = 1300
CASE = base.HP_DIR / "case.toml"


def copies(outdir):
    """Copies and MB per iteration between host and device."""
    solve = json.loads((Path(outdir) / "flow.json").read_text())["solves"][0]
    n = solve["iterations"]
    book = solve["timings"]["host_transfers"].values()
    count = sum(t["downloads"] + t["uploads"] for t in book) / n
    return count, sum(t["bytes_down"] + t["bytes_up"] for t in book) / n / 1e6


def seconds(outdir):
    """Wall seconds of the solve with its start (the run writes them in run.jsonl or flow.log)."""
    text = (Path(outdir) / "flow.log").read_text(errors="replace")
    m = re.search(r"Elapsed time\s+(\d+):(\d+):(\d+)", text)
    return int(m.group(1)) * 3600 + int(m.group(2)) * 60 + int(m.group(3)) if m else float("nan")


def before(key, outdir):
    def judge(status, out, err):
        if status not in (0, 2):
            return False, base.last_line(err or out)
        got = base.report(out + err, outdir)
        got["copies"], got["wall"] = copies(outdir), seconds(outdir)
        base.numbers[key] = got
        n, mb = got["copies"]
        return "ns" in got, f"{got.get('ns', '?')} ns/cell, run {got['wall']:.0f} s, {n:.0f} copies and {mb:.0f} MB per iteration"

    return judge


def after(ref_key, key, outdir, gpu=False, converged=False):
    def judge(status, out, err):
        ok, note = before(key, outdir)(status, out, err)
        if not ok:
            return ok, note
        ref, got = base.numbers[ref_key], base.numbers[key]
        (n0, mb0), (n1, mb1) = ref["copies"], got["copies"]
        note = (f"{ref['ns']} -> {got['ns']} ns/cell, run {ref['wall']:.0f} -> {got['wall']:.0f} s, copies per iteration "
                f"{n0:.0f} -> {n1:.0f}, {mb0:.0f} -> {mb1:.0f} MB")
        ok = mb1 < 0.6 * mb0 and n1 < n0
        if converged:
            ok &= bool(got.get("converged")) and got["iterations"] == ref["iterations"]
            note += (f"; {ref['iterations']} -> {got['iterations']} outer iterations, R_th {ref['resistance']:.4f} -> "
                     f"{got['resistance']:.4f} K/W")
        if gpu:
            note += f"; target {TARGET_NS}: " + ("met" if got["ns"] <= TARGET_NS else "not met")
        return ok, note

    return judge


def main():
    argv = sys.argv
    if "--only" in argv:
        base.only.extend(w.strip().lower() for w in argv[argv.index("--only") + 1].split(",") if w.strip())
    profile = argv[argv.index("--profile") + 1] if "--profile" in argv else "ci"
    threads = int(argv[argv.index("--threads") + 1]) if "--threads" in argv else min(os.cpu_count() or 1, 16)
    gpu = "--gpu" in argv
    base.WORK = WORK
    WORK.mkdir(parents=True, exist_ok=True)
    step, git, ok = base.step, base.git, base.exit_ok
    print("Host loops of the heat pipe, stage D: before and after" + (" - with this machine's GPU" if gpu else ""))

    if "--reference" in argv:
        rev = argv[argv.index("--reference") + 1]
    else:
        subprocess.run(["git", "fetch", "--quiet", "origin", "main"], cwd=REPO, check=False)
        rev = git("merge-base", "HEAD", "origin/main") or BEFORE
        if git("rev-parse", "HEAD") == git("rev-parse", rev):
            rev = BEFORE
    tree, ref_target = WORK / "reference", WORK / "reference-target"
    new_bin, ref_bin = base.TARGET / profile / "foehn", ref_target / profile / "foehn"
    feats = ["--features", "cuda"] if gpu else []

    if gpu and not step("GPU found", QUERY, base.gpu_found, always=True):
        return base.finish()
    from tools.bench.stage5_cloud import rust

    rust()  # (installs Rust where there is none, as on Colab)
    if step("PTX kernels", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{base.SM}"], ok(f"built for sm_{base.SM}"),
            always=True):
        step("R10 PTX check", [sys.executable, "-m", "tools.check.kernels"], base.kernels_ok, always=True)
    have = subprocess.run([sys.executable, "-c", "import h5py, numpy"], capture_output=True, check=False).returncode == 0
    step("python modules h5py, numpy",
         [sys.executable, "-c", "import h5py, numpy"] if have else
         [sys.executable, "-m", "pip", "install", "--user", "h5py", "numpy"],
         ok("present" if have else "installed with pip --user"), always=True)
    build = ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli", *feats]
    if not step("build foehn (this checkout)", build, ok(f"commit {git('rev-parse', '--short', 'HEAD')}"), always=True):
        return base.finish()
    short = git("rev-parse", "--short", rev) or rev
    command = (["git", "-C", str(tree), "checkout", "--quiet", "--detach", rev] if tree.exists() else
               ["git", "worktree", "add", "--quiet", "--force", "--detach", str(tree), rev])
    if not step("reference worktree", command, ok(f"{short} in target/"), always=True):
        return base.finish()
    if gpu:
        step("PTX kernels of the reference", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{base.SM}"],
             ok("kernels built"), cwd=tree, always=True)
    if not step("build foehn (reference)", build, ok(f"commit {short}"), env={"CARGO_TARGET_DIR": str(ref_target)},
                cwd=tree, always=True):
        return base.finish()
    step("kernel tests (porous sink, matrix comparison)",
         ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-kernels", "--lib", "entry"], base.tests(10))
    if not (base.HP_DIR / "heat_pipe_L1.msh").exists():
        step("heat pipe mesh (gmsh, level 1)", [sys.executable, str(base.HP_DIR / "mesh.py")],
             ok("heat_pipe_L1.msh written"), cwd=base.HP_DIR, always=True)

    short_run = ["--max-iterations", "60", "--set", "verification.require_convergence=false"]
    backends = ([] if "--no-cpu" in argv else ["cpu"]) + (["cuda"] if gpu else [])
    for backend in backends:
        name = "GPU" if backend == "cuda" else "CPU"
        old, new = WORK / f"{backend}-before", WORK / f"{backend}-after"
        if step(f"heat pipe {name}: before", base.flow_command(ref_bin, CASE, old, short_run, threads, backend),
                before(f"{backend}-ref", old)) and f"{backend}-ref" in base.numbers:
            step(f"heat pipe {name}: after", base.flow_command(new_bin, CASE, new, short_run, threads, backend),
                 after(f"{backend}-ref", backend, new, backend == "cuda"))
            step(f"heat pipe {name}: same files bit for bit", *base.compare(old, new))
    if gpu:
        old, new = WORK / "converged-before", WORK / "converged-after"
        full = ["--max-iterations", "1500"]
        if step("heat pipe converged GPU: before", base.flow_command(ref_bin, CASE, old, full, threads, "cuda"),
                before("full-ref", old)) and "full-ref" in base.numbers:
            step("heat pipe converged GPU: after", base.flow_command(new_bin, CASE, new, full, threads, "cuda"),
                 after("full-ref", "full", new, True, converged=True))
        name = "heat pipe GPU under nsys"
        if shutil.which("nsys"):
            out = WORK / "nsys"
            out.mkdir(parents=True, exist_ok=True)
            step(name, ["nsys", "profile", "--force-overwrite", "true", "--trace", "cuda", "--stats", "true", "-o",
                        str(out / "heat_pipe"), *base.flow_command(new_bin, CASE, out / "run", short_run, threads, "cuda")],
                 base.nsys_summary(out))
        else:
            base.skip(name, "nsys not found (Nsight Systems); not counted")
    return base.finish()


if __name__ == "__main__":
    sys.exit(main())
