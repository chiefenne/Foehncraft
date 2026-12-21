"""One command that checks stage C of the GPU multigrid setup plan (D498):
the full setup of a multigrid hierarchy on the GPU in the kept-structure
form ("staged"). The host still finds the structure of each level (strong
connections, aggregates or the C/F split, the patterns of P, R and R A P),
the device computes the values of the level (the prolongator smoothing,
the Galerkin product, the λ_max power iterations from the start vector)
with the refresh entries of stage B. A refresh that drifts on a coarse
level keeps the levels above it and rebuilds only the ones below (a
partial rebuild). On the CPU nothing changes: its runs keep the bits of
main.

    python3 tools/check/gpu_multigrid_staged.py           # any machine (CPU steps)
    python3 tools/check/gpu_multigrid_staged.py --gpu     # a machine with an NVIDIA GPU

On a machine with several GPUs select one by its UUID (`nvidia-smi -L`):
CUDA_VISIBLE_DEVICES=GPU-... ; the first step names the GPU it uses.

It builds the kernels and checks them (R10), builds foehn from this
checkout and from a reference commit (default: where this branch leaves
origin/main; `--reference REV` takes another) in a worktree below target/,
and runs the multigrid tests: a staged full setup gives the structure of
the host setup and its values to rounding, a partial rebuild keeps the
levels above it, a staged setup on a device gives the bits of the same
setup on the host.

Then three cases, as in stages A and B:

- cavity_poly3d_gpu.toml (970 k cells, SIMPLEC, 30 iterations),
- cylinder_re100_gpu.toml (98 k cells, PISO, 200 steps),
- the laptop heat pipe (examples/applications/laptop_heat_pipe, level 1,
  127 k fluid cells, coupled, conjugate, 60 iterations).

On the CPU each case runs with the reference and with this checkout; the
cylinder and the heat pipe must give the same files bit for bit (the CPU
path is unchanged), the cavity line prints the times.

With `--gpu` each case runs on the GPU four times: the reference (before:
full setups on the host, stage B), this checkout (after: staged full
setups), this checkout with FOEHNCRAFT_MULTIGRID_SETUP_ON_HOST=1 (the
stage B algorithm in this binary) and this checkout with
FOEHNCRAFT_MULTIGRID_REFRESH_ON_HOST=1 (the same staged setups and
refreshes run by the host loops), which must give the files of the device
run bit for bit. The "after" line prints the setup seconds and the time per
cell and iteration before and after, the inner iterations (at most 10 %
more), the setup seconds per equation, and the targets of the plan (RTX
2080: cavity 200, cylinder 600, heat pipe 1900 ns per cell and iteration;
stage D heat pipe 1300); a missed target is noted, not failed. Note: the
reference times its setups without waiting for the GPU queue, so its
setup seconds also hold queued kernels; the time per cell and iteration
compares fairly.

The heat pipe also runs to convergence on the GPU (CPU without `--gpu`):
the outer iterations must agree with the reference's to 10 % and the
thermal resistance to 0.5 %. A restart on the GPU continues bit for bit
(the hierarchies and their partial rebuilds are rebuilt from the seeds of
the restart file: the conjugate heated wall from iteration 40 of 80, the
cylinder from step 20 of 40). Where Nsight Systems (`nsys`) is installed,
the heat pipe runs once more under it for stage D (where the remaining
host round trips are); its summary goes to
target/gpu-multigrid-staged-check/nsys/, the step is noted SKIP (not
counted) without nsys.

`--no-cpu` leaves out the CPU runs of the three cases (they only show
that the CPU path is unchanged; for a short GPU run, as on Colab).
`--threads N` sets the CPU threads (default: all, at most 16). `--only
WORDS` runs the builds and then only the steps whose name contains one of
the words (comma separated). `--profile NAME` builds with another cargo
profile (default `ci`). One line per step: PASS or FAIL with the numbers;
the output of each step is kept in target/gpu-multigrid-staged-check/NN-step.log.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.
"""

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.check.gpu_selected import QUERY, selected

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "gpu-multigrid-staged-check"
HP_DIR = REPO / "examples" / "applications" / "laptop_heat_pipe"

# inner iterations against the reference
MORE = 1.10
# outer iterations to convergence and thermal resistance of the heat pipe
MORE_OUTER = 1.10
RESISTANCE = 0.005
# the GPU targets of the plan in ns per cell and iteration (RTX 2080,
# foehncraft/assessments/gpu-multigrid-setup-plan.md)
GPU_TARGET = {"cavity": 200, "cylinder": 600, "heat_pipe": 1900}
D_TARGET = {"heat_pipe": 1300}
ON_HOST_SETUP = {"FOEHNCRAFT_MULTIGRID_SETUP_ON_HOST": "1"}
ON_HOST_REFRESH = {"FOEHNCRAFT_MULTIGRID_REFRESH_ON_HOST": "1"}
SLOT_NAMES = {0: "pressure", 1: "k", 2: "omega/eps", 3: "turb 3", 4: "turb 4", 5: "mom x", 6: "mom y",
              7: "mom z", 8: "scalar"}

results = []
only = []
numbers = {}
SM = "70"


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
    if "--out" in command:
        # a run starts from an empty folder: files of an earlier run would end up in this run's
        # file list and make two equal runs differ
        shutil.rmtree(command[command.index("--out") + 1], ignore_errors=True)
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
    print(f"{mark}  {name:<46} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def skip(name, why):
    """A step that cannot run here: noted, not counted."""
    if only and not any(word in name.lower() for word in only):
        return
    print(f"SKIP  {name:<46} {why}  [0 s]", flush=True)


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def kernels_ok(status, out, err):
    return status == 0, last_line(out) if status == 0 else last_line(err or out)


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


def slots(outdir):
    """Setup seconds per equation from flow.json (this checkout writes them)."""
    path = Path(outdir) / "flow.json"
    if not path.exists():
        return []
    timings = (json.loads(path.read_text()).get("solves") or [{}])[0].get("timings") or {}
    return timings.get("multigrid_slots") or []


def slot_note(outdir):
    parts = []
    for s in slots(outdir):
        name = "energy" if s.get("energy") else SLOT_NAMES.get(s["slot"], f"slot {s['slot']}")
        parts.append(f"{name} {s['full_seconds'] + s['refresh_seconds']:.2f} s "
                     f"({s['full']} full, {s['refreshed']} refreshed)")
    return "; per equation: " + ", ".join(parts) if parts else ""


def report(text, outdir):
    """The time per cell, the setup rows of the run report and the inner iterations."""
    out = {}
    m = re.search(r"Per cell and (?:iteration|step)\s+(\d+) ns", text)
    if m:
        out["ns"] = int(m.group(1))
    m = re.search(r"\*\s+Multigrid setup\s+([\d.]+) s", text)
    out["setup"] = float(m.group(1)) if m else 0.0
    m = re.search(r"of which refreshes\s+(\d+) of (\d+) setups(?: \((\d+) on the device\))?", text)
    out["refreshed"], out["setups"] = (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    out["device"] = int(m.group(3)) if m and m.group(3) else 0
    out["inner"] = inner(outdir)
    result = Path(outdir) / "result.json"
    if result.exists():
        solve = json.loads(result.read_text())["solves"][0]
        out["iterations"], out["converged"] = solve.get("iterations"), solve.get("converged")
        pipes = solve.get("heat_pipe") or []
        if pipes:
            out["resistance"] = pipes[0]["thermal_resistance"]
    return out


def flow_command(binary, case, outdir, extra, threads, backend):
    command = [str(binary), "flow", str(case), "--backend", backend, "--out", str(outdir), *extra]
    if threads:
        command += ["--threads", str(threads)]
    return command


def plain(key, outdir, per_slot=False):
    """A run that keeps its numbers under `key`."""
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        got = report(out + err, outdir)
        numbers[key] = got
        note = f"{got.get('ns', '?')} ns/cell, setup {got['setup']:.2f} s"
        if got["setups"]:
            note += f" ({got['refreshed']} of {got['setups']} refreshed)"
        if per_slot:
            note += slot_note(outdir)
        return "ns" in got, note

    return judge


def against(ref_key, key, outdir, case=None, gpu=False):
    """A run of this checkout against the reference run of the same backend."""
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        got = report(out + err, outdir)
        numbers[key] = got
        ref = numbers[ref_key]
        ok = "ns" in got
        note = f"setup {ref['setup']:.2f} -> {got['setup']:.2f} s, {ref['ns']} -> {got['ns']} ns/cell"
        for col, label in (("cg", "pressure"), ("bicgstab_energy", "energy")):
            if col in got["inner"] and col in ref["inner"]:
                a, b = ref["inner"][col], got["inner"][col]
                ok &= b <= MORE * a + 2
                note += f"; {label} {a} -> {b} inner"
        if gpu and case in GPU_TARGET:
            note += f"; target {GPU_TARGET[case]}: " + ("met" if got["ns"] <= GPU_TARGET[case] else "not met")
            if case in D_TARGET:
                note += f", D {D_TARGET[case]}: " + ("met" if got["ns"] <= D_TARGET[case] else "not met")
        note += slot_note(outdir)
        return ok, note

    return judge


def converged(ref_key, key, outdir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        got = report(out + err, outdir)
        numbers[key] = got
        ref = numbers[ref_key]
        ok = bool(got.get("converged")) and got["iterations"] <= MORE_OUTER * ref["iterations"] + 2
        dr = abs(got["resistance"] / ref["resistance"] - 1.0)
        ok &= dr <= RESISTANCE
        return ok, (f"{ref['iterations']} -> {got['iterations']} outer iterations, R_th {ref['resistance']:.4f} -> "
                    f"{got['resistance']:.4f} K/W ({100 * dr:.2f} %); setup {ref['setup']:.1f} -> "
                    f"{got['setup']:.1f} s, {ref['ns']} -> {got['ns']} ns/cell")

    return judge


def compare(a, b, what="bitwise equal", across=True):
    """compare_runs of two run folders."""
    command = [sys.executable, "-m", "tools.check.compare_runs", *(["--across-versions"] if across else []),
               str(a), str(b)]

    def judge(status, out, err):
        if status == 0:
            return True, what
        first = next((x.strip() for x in (out or "").splitlines() if x.startswith("  ")), "")
        return False, (first + "; " if first else "") + last_line(out or err)

    return command, judge


def nsys_summary(outdir):
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        (Path(outdir) / "stats.txt").write_text(out)
        # the largest memcpy rows and the share of the busiest CUDA API call
        copies = re.findall(r"^\s*([\d.]+)\s+[\d,]+\s+[\d,]+\s+.*\[CUDA memcpy (\w+)\]", out, re.M)
        note = ", ".join(f"memcpy {kind} {share} %" for share, kind in copies[:2]) or "summary written"
        return True, note + f"; {Path(outdir).relative_to(REPO) if Path(outdir).is_relative_to(REPO) else outdir}"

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
    cpu_cases = "--no-cpu" not in sys.argv
    WORK.mkdir(parents=True, exist_ok=True)
    print("Multigrid full setup on the GPU, stage C (kept structure): values on the device, partial rebuilds"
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

    if gpu and not step("GPU found", QUERY, gpu_found, always=True):
        return finish()
    from tools.bench.stage5_cloud import rust

    rust()  # (installs Rust where there is none, as on Colab)
    if step("PTX kernels", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
            exit_ok(f"built for sm_{SM}"), always=True):
        step("R10 PTX check", [sys.executable, "-m", "tools.check.kernels"], kernels_ok, always=True)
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

    test = ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-fv"]
    step("multigrid unit tests", [*test, "--lib", "amg"], tests(27))
    step("staged setup on a device = on the host", [*test, "--test", "multigrid_device_refresh"], tests(3))

    mesh = HP_DIR / "heat_pipe_L1.msh"
    if not mesh.exists():
        step("heat pipe mesh (gmsh, level 1)", [sys.executable, str(HP_DIR / "mesh.py")],
             exit_ok("heat_pipe_L1.msh written"), cwd=HP_DIR, always=True)
    hp_extra = ["--max-iterations", "60", "--set", "verification.require_convergence=false"]
    cases = (
        ("cavity", REPO / "examples/cases/flow/cavity_poly3d_gpu.toml", [], False),
        ("cylinder", REPO / "examples/cases/flow/cylinder_re100_gpu.toml", [], True),
        ("heat_pipe", HP_DIR / "case.toml", hp_extra, True),
    )
    for key, case, extra, bitwise in cases:
        where = WORK / key
        if cpu_cases and step(f"{key} CPU: reference", flow_command(ref_bin, case, where / "cpu-reference", extra, threads, "cpu"),
                plain(f"{key}-cpu-ref", where / "cpu-reference")):
            if step(f"{key} CPU: this checkout",
                    flow_command(new_bin, case, where / "cpu", extra, threads, "cpu"),
                    against(f"{key}-cpu-ref", f"{key}-cpu", where / "cpu")) and bitwise:
                step(f"{key} CPU: unchanged bit for bit", *compare(where / "cpu-reference", where / "cpu"))
        if not gpu:
            continue
        step(f"{key} GPU: before (reference, host setups)",
             flow_command(ref_bin, case, where / "gpu-reference", extra, threads, "cuda"),
             plain(f"{key}-gpu-ref", where / "gpu-reference"))
        if f"{key}-gpu-ref" in numbers:
            step(f"{key} GPU: after (staged setups)",
                 flow_command(new_bin, case, where / "gpu-staged", extra, threads, "cuda"),
                 against(f"{key}-gpu-ref", f"{key}-gpu", where / "gpu-staged", key, gpu=True))
        step(f"{key} GPU: stage B setups in this binary",
             flow_command(new_bin, case, where / "gpu-setup-on-host", extra, threads, "cuda"),
             plain(f"{key}-gpu-b", where / "gpu-setup-on-host", per_slot=True), env=ON_HOST_SETUP)
        if step(f"{key} GPU: staged setups by the host loops",
                flow_command(new_bin, case, where / "gpu-host-loops", extra, threads, "cuda"),
                plain(f"{key}-gpu-host", where / "gpu-host-loops"), env=ON_HOST_REFRESH):
            step(f"{key} GPU: device = host loops bit for bit",
                 *compare(where / "gpu-host-loops", where / "gpu-staged", across=False))

    # the heat pipe to convergence: outer iterations and result
    backend = "cuda" if gpu else "cpu"
    conv = ["--max-iterations", "1500"]
    where = WORK / "heat_pipe_converged"
    if step(f"heat pipe converged {backend}: reference",
            flow_command(ref_bin, HP_DIR / "case.toml", where / "reference", conv, threads, backend),
            plain("hpc-ref", where / "reference")):
        step(f"heat pipe converged {backend}: this checkout",
             flow_command(new_bin, HP_DIR / "case.toml", where / "new", conv, threads, backend),
             converged("hpc-ref", "hpc-new", where / "new"))

    # a restart continues bit for bit: hierarchies and partial rebuilds come back from the seeds
    for name, case, at, more in (
        ("heated wall", REPO / "examples/cases/flow/cht_heated_wall.toml", 40,
         ["solver.max_iterations=80", "verification.require_convergence=false"]),
        ("cylinder", REPO / "examples/cases/flow/cylinder_re100_gpu.toml", 20, ["time.steps=40"]),
    ):
        command = [sys.executable, "-m", "tools.check.restart_continues", str(new_bin), str(case), str(at),
                   str(WORK / "restart" / f"{name.replace(' ', '_')}_{backend}"), *more,
                   f"run.threads={threads}", f"run.backend={backend}"]
        step(f"{name} {backend}: restart continues bit for bit", command, exit_ok("same restart and fields"))

    # stage D: where the heat pipe still goes to the host
    if gpu:
        name = "heat pipe GPU under nsys (stage D)"
        if shutil.which("nsys"):
            out = WORK / "nsys"
            out.mkdir(parents=True, exist_ok=True)
            report_file = out / "heat_pipe"
            command = ["nsys", "profile", "--force-overwrite", "true", "--trace", "cuda,osrt", "--stats", "true",
                       "-o", str(report_file), *flow_command(new_bin, HP_DIR / "case.toml", out / "run", hp_extra,
                                                             threads, "cuda")]
            step(name, command, nsys_summary(out))
        else:
            skip(name, "nsys not found (Nsight Systems); not counted")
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
