"""One command that checks stage A0 of the GPU multigrid setup plan: a
faster setup on the host that builds the same hierarchy, so every result
stays bit for bit what main gives (with `[solver] multigrid_refresh =
"full"` since #422, whose default `values` keeps the structure).

    python3 tools/check/multigrid_setup_speed.py           # any machine
    python3 tools/check/multigrid_setup_speed.py --gpu     # a machine with an NVIDIA GPU

It builds foehn from this checkout and from a reference commit (default:
where this branch leaves origin/main; `--reference REV` takes another,
for example `v2.2.0`) in a worktree below target/, runs the multigrid
unit tests (among them one that builds the hierarchy of three matrices
with the old setup and the new one and compares them bit for bit), and
runs three cases with both binaries:

- cavity_poly3d_gpu.toml (970 k cells, SIMPLEC, 30 iterations),
- cylinder_re100_gpu.toml (98 k cells, PISO, 200 steps),
- the laptop heat pipe (examples/applications/laptop_heat_pipe, level 1,
  127 k fluid cells, coupled, conjugate, 60 iterations).

Every output of the new binary must be bitwise equal to the reference
(tools/check/compare_runs.py --across-versions); the line prints the
time per cell and iteration and the multigrid setup seconds of both. The
setup of the energy equation of the heat pipe is booked under "Passive
scalars" in the run report, so its line shows that row too. A run on two
ranks and a run on one thread must give the same bits as well.

With `--gpu` it finds the GPU, builds the PTX kernels and both binaries
with the `cuda` feature, and runs the three cases on the CPU and on the
GPU with both. The GPU keeps its block sums, so a GPU run agrees with the
CPU to rounding, not bit for bit (D31 since MPI step W2); but the
hierarchy is still built on the host, so the GPU run of the new binary
must give the bits of the GPU run of the reference. The time per cell
and iteration on the GPU is printed against the A0 target of the plan; a
target missed is noted, not failed, but a binary slower than the
reference by more than SLOWER fails.

`--threads N` sets the CPU threads (default: all, at most 16). `--only
WORDS` runs the builds and then only the steps whose name contains one
of the words (comma separated). `--profile NAME` builds with another
cargo profile (default `ci`). One line per step: PASS or FAIL with the
numbers; the output of each step is kept in
target/multigrid-setup-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "multigrid-setup-check"
HP_DIR = REPO / "examples" / "applications" / "laptop_heat_pipe"

# a binary may be this much slower than the reference before the step fails
# (the time of one run on a busy machine varies by a few per cent)
SLOWER = 1.10
# the GPU targets of stage A0 in ns per cell and iteration (RTX 2080, plan
# foehncraft/assessments/gpu-multigrid-setup-plan.md)
GPU_TARGET = {"cavity": 300, "cylinder": 750, "heat_pipe": 3800}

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
    except (KeyError, IndexError, TypeError, ValueError, OSError, AttributeError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed, log))
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<40} {note}  [{seconds:.0f} s]{tail}", flush=True)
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


def report(text):
    """The time per cell and the setup rows of the run report."""
    out = {}
    m = re.search(r"Per cell and (?:iteration|step)\s+(\d+) ns", text)
    if m:
        out["ns"] = int(m.group(1))
    for key, row in (("setup", "Multigrid setup"), ("scalars", "Passive scalars")):
        m = re.search(rf"\*\s+{row}\s+([\d.]+) s", text)
        if m:
            out[key] = float(m.group(1))
    return out


def flow(key, binary, case, outdir, extra, threads, backend="cpu"):
    """A step that runs a case; it keeps the numbers of the report under `key`."""
    command = [str(binary), "flow", str(case), "--backend", backend, "--out", str(outdir), *extra]
    if threads:
        command += ["--threads", str(threads)]

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        got = report(out + err)
        numbers[key] = got
        note = f"{got.get('ns', '?')} ns/cell, setup {got.get('setup', 0.0):.2f} s"
        if "scalars" in got:
            note += f", passive scalars {got['scalars']:.2f} s"
        return "ns" in got, note

    return command, judge


def same_bits(a, b, what="bitwise equal"):
    """compare_runs across the two versions (the provenance differs by design)."""
    command = [sys.executable, "-m", "tools.check.compare_runs", "--across-versions", str(a), str(b)]
    return command, (lambda status, out, err: (status == 0, what if status == 0 else last_line(out or err)))


def faster(ref_key, new_key, case, gpu=False):
    """The branch run against the reference run: bits (judged elsewhere) and time."""
    def judge(status, out, err):
        if status != 0:
            return False, last_line(out or err)
        a, b = numbers[ref_key], numbers[new_key]
        ratio = b["ns"] / a["ns"]
        note = f"bitwise equal; {a['ns']} -> {b['ns']} ns/cell ({1 / ratio:.2f}x)"
        sa, sb = a.get("setup", 0.0), b.get("setup", 0.0)
        if sa > 0:
            note += f", setup {sa:.2f} -> {sb:.2f} s"
        if "scalars" in a and "scalars" in b:
            note += f", scalars {a['scalars']:.1f} -> {b['scalars']:.1f} s"
        if gpu and case in GPU_TARGET:
            target = GPU_TARGET[case]
            note += f"; A0 target {target}: " + ("met" if b["ns"] <= target else "not met")
        return ratio <= SLOWER, note

    return judge


def gpu_found(status, out, err):
    global SM
    if status != 0:
        return False, "no NVIDIA GPU or driver: " + last_line(err or out)
    sys.path.insert(0, str(REPO))
    from tools.check.gpu_selected import selected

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
    print("Multigrid setup on the host, stage A0: same bits as the reference, less time"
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
        query = ["nvidia-smi", "--query-gpu=index,uuid,name,compute_cap", "--format=csv,noheader"]
        if not step("GPU found", query, gpu_found, always=True):
            return finish()
        sys.path.insert(0, str(REPO))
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
        # the PTX kernels of the reference (same source unless the reference is older)
        step("PTX kernels of the reference", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
             exit_ok("kernels built"), cwd=ref_tree, always=True)
    if not step("build foehn (reference)", ["cargo", "build", "--locked", "--profile", profile, "-p",
                                            "foehncraft-cli", *feats],
                exit_ok(f"reference {short} built"), env={"CARGO_TARGET_DIR": str(ref_target)}, cwd=ref_tree,
                always=True):
        return finish()

    step("multigrid unit tests", ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-fv",
                                  "--lib", "amg"], tests(19))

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
            step(f"{key} {label.upper()}: reference",
                 *flow(f"{key}-{label}-ref", ref_bin, case, where / "reference", extra, threads, backend))
            if step(f"{key} {label.upper()}: this checkout",
                    *flow(f"{key}-{label}-new", new_bin, case, where / "new",
                          extra + ["--set", "solver.multigrid_refresh=full"], threads, backend)):
                cmd, _ = same_bits(where / "reference", where / "new")
                step(f"{key} {label.upper()}: same bits, faster", cmd,
                     faster(f"{key}-{label}-ref", f"{key}-{label}-new", key, gpu=label == "gpu"))

    # the threads of the setup are the run's own (--threads) and the ranks
    # replicate it: neither may change a bit
    cyl = REPO / "examples/cases/flow/cylinder_re100_gpu.toml"
    shorter = ["--set", "time.steps=40"]
    base = WORK / "cylinder-40"
    step("cylinder 40 steps: reference", *flow("c40-ref", ref_bin, cyl, base / "reference", shorter, threads))
    step("cylinder 40 steps: this checkout", *flow("c40-new", new_bin, cyl, base / "new", shorter, threads))
    step("cylinder 40 steps: same bits", *same_bits(base / "reference", base / "new"))
    if threads > 1:
        step("cylinder 40 steps, 1 thread", *flow("c40-t1", new_bin, cyl, base / "one-thread", shorter, 1))
        step("1 thread = all threads bit for bit", *same_bits(base / "new", base / "one-thread"))
    step("cylinder 40 steps, 2 ranks: reference",
         *flow("c40r-ref", ref_bin, cyl, base / "ranks-reference", shorter + ["--ranks", "2"], threads))
    step("cylinder 40 steps, 2 ranks", *flow("c40r-new", new_bin, cyl, base / "ranks-new", shorter + ["--ranks", "2"],
                                             threads))
    step("2 ranks: same bits as the reference", *same_bits(base / "ranks-reference", base / "ranks-new"))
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
