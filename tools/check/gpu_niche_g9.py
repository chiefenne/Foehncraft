"""One command that checks GPU plan G9: the porous matrix with a temperature
of its own (POR002, stage PM5 of the porous plan) and turned periodic pairs
(BC030, the sides of a sector, D29) on the GPU backend.

    python3 tools/check/gpu_niche_g9.py           # any machine
    python3 tools/check/gpu_niche_g9.py --gpu     # a machine with an NVIDIA GPU

Both were refused on a GPU backend although their code is the code of every
device: the face kernels that turn the neighbour's values across a pair are
device kernels, and the two host solves (the extended gas + matrix system of
the porous matrix, the coupled momentum system of a turned pair) read their
rows from the device's buffers and write the solution back. G9 lifts the two
refusals; both run as hybrids (one download of the rows and one upload of the
solution per outer iteration).

Without `--gpu` it builds foehn with the `cuda` feature (the driver loads at
run time: no CUDA toolkit needed), checks the formatting and the lints of the
files of G9, runs the tests of the porous matrix, the turned pairs and the
GPU case checks, checks that docs/interfaces.md lists the codes as diag.rs
has them, and asks foehn for the GPU: every case of `GPU_CASES` must pass
every case check and reach the device (on a machine without a GPU it then
says that libcuda was not found). The steps of `--gpu` then run against
themselves with the CPU in place of the GPU (every difference must be 0), so
their judges are checked on a machine without a GPU too.

With `--gpu` it finds the GPU (`nvidia-smi`), builds the PTX kernels for it
and foehn with the `cuda` feature (installing Rust where there is none, as on
Colab), runs every case of `GPU_CASES` on the CPU and on the GPU
(`tools/check/gpu_same.py`; every cell field must agree to `GPU_LIMIT` of its
range: the GPU keeps its block sums, so the runs agree to rounding, not bit
for bit; a case of `SENSITIVE`, whose flow is unconverged, against
`NOISE_FACTOR` times the difference of two CPU runs one input bit apart),
and times two larger cases (`TIMED`, a set number of iterations:
the seconds of both runs are printed, not judged).

One line per step: PASS or FAIL, the numbers that matter and the seconds.
The whole output of a step is kept in target/gpu-niche-g9-check/NN-step.log.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only turned`.
`--profile NAME` builds with another cargo profile (default `ci`).
"""

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "gpu-niche-g9-check"
CASES = "examples/cases/flow"

results = []
only = []
FOEHN = ""
SM = ""

# the largest difference of a cell field between the CPU and the GPU run,
# relative to the range of the field (as heat_pipe_gpu.py, stage HP9)
GPU_LIMIT = 1e-3

# (case, what it is, settings): the cases of the two lifted refusals, run
# whole; the sectors on one level of their sweep with a field file
ONE_LEVEL = ("verification.levels=[1]", "output.vtkhdf=true")
GPU_CASES = (
    ("porous_schumann", "Schumann bed, two temperatures", ()),
    ("porous_storage_charge", "honeycomb store, two temperatures", ()),
    ("porous_sugar_batch_bed", "moist sugar bed, two temperatures", ()),
    ("taylor_couette_sector", "Taylor-Couette sector, turned pair", ONE_LEVEL),
    ("rotating_drum_sector", "drum sector to the axis, turned pair", ONE_LEVEL),
)

# transient porous cases whose clear-gas flow is unconverged within its
# outer iterations (the plenum swirl of the store, a features.toml gap; the
# sugar bed's plenum and freeboard): two CPU runs with the time step one bit
# apart differ in the velocity by 0.42 (store) and 0.53 (sugar bed) of its
# range and in the species of the sugar bed by more than their range, as
# much as CPU and GPU. Those runs are judged on the two temperatures, which
# G9 solves (CPU noise 7e-4 and 4e-3 of the range), against NOISE_FACTOR
# times their noise floor; the input that is bumped (as gpu_sweep.py, G0)
SENSITIVE = {
    "porous_storage_charge": "time.time_step",
    "porous_sugar_batch_bed": "time.time_step",
}
JUDGED = ("temperature", "matrix_temperature")
# a GPU difference up to this many times the noise floor is rounding
NOISE_FACTOR = 5.0

# (case, what, settings): larger meshes for the seconds, a set number of
# iterations or steps (gpu_same --timing: a run counts when it wrote its
# fields, converged or not)
TIMED = (
    ("taylor_couette_sector", "sector 49k cells, 200 its",
     ("mesh.generate.cells=[8,128,48]", "solver.max_iterations=200", "verification.levels=[0]",
      "output.vtkhdf=true")),
    ("porous_storage_stack_3d", "3D store 70k cells, 20 steps",
     ("time.end_time=2.0",)),
)

FILES = (
    "crates/foehncraft-flow/src/case.rs",
    "crates/foehncraft-flow/src/porous.rs",
    "crates/foehncraft-flow/src/porous_energy.rs",
    "crates/foehncraft-flow/src/simplec.rs",
    "crates/foehncraft-flow/src/diag.rs",
    "crates/foehncraft-flow/tests/heat_pipe.rs",
    "crates/foehncraft-flow/tests/periodic.rs",
)
CODES = ("POR002", "BC030")


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    # (the kernels and the build always run: the checkout check needs foehn of this commit)
    always = name.startswith(("PTX kernels", "build foehn"))
    if only and results and not always and not any(word in name.lower() for word in only):
        return True
    number = len(results) + 1
    print(f"  ...  {name}", end="\r", flush=True)
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, AttributeError) as problem:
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


def doc_rows():
    """The rows of the codes in docs/interfaces.md match diag.rs."""
    src = (REPO / "crates/foehncraft-flow/src/diag.rs").read_text()
    doc = (REPO / "docs/interfaces.md").read_text()
    missing = []
    for code in CODES:
        m = re.search(r'= "' + code + r'", (Error|Warning), "((?:[^"\\]|\\.)*)";', src)
        if not m:
            missing.append(code + " (not in diag.rs)")
            continue
        title = m.group(2).replace('\\"', '"')
        if f"| `{code}` | {m.group(1).lower()} | {title} |" not in doc:
            missing.append(code)
    return not missing, ("rows of " + ", ".join(CODES) + " match diag.rs") if not missing else (
        "missing or stale: " + ", ".join(missing))


def flow_lints(status, out, err):
    """clippy: no error, and no warning in the files of G9."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of G9"
    return not here, note if not here else f"{len(here)} warnings, the first {here[0].strip()}"


# --- the case checks on the GPU backend (any machine) -------------------------------------------

def diagnostics(out):
    """The (code, message) of the errors of `foehn --json` (format foehncraft.error)."""
    try:
        data = json.loads(out)
    except ValueError:
        return []
    return [(d.get("code") or "", d.get("message", "")) for d in data.get("diagnostics", [])
            if d.get("severity", "error") == "error"]


def reaches_device(status, out, err):
    """The case passes the case checks and reaches the device: a build without
    the `cuda` feature (or a machine without a GPU) refuses there, not with a
    case code; a build with it runs."""
    if status == 0:
        return True, "ran on the GPU"
    found = diagnostics(out)
    coded = [(c, m) for c, m in found if c and c != "GEN001"]  # (GEN001: the device itself)
    if coded:
        return False, f"refused with {coded[0][0]}: {coded[0][1][:80]}"
    text = " ".join(m for _, m in found) or last_line(err or out)
    if "cuda" not in text.lower() and "gpu" not in text.lower():
        return False, text[:110]
    return True, "case accepted; the device says: " + text[:60]


# --- the CPU and the GPU run of a case ----------------------------------------------------------

def noise_floor(case, folder, settings):
    """The largest field difference of two CPU runs of a sensitive case with
    its SENSITIVE input one bit larger in the second (`gpu_same` measures)."""
    import math
    import tomllib

    sys.path.insert(0, str(REPO))
    from tools.check.gpu_same import fields, largest

    key = SENSITIVE[case]
    value = tomllib.loads((REPO / CASES / f"{case}.toml").read_text())
    for part in key.split("."):
        value = value[part]
    out = WORK / folder / "noise"
    command = [FOEHN, "flow", f"{CASES}/{case}.toml", "--out", str(out), "--backend", "cpu", "--ranks", "1",
               "--set", f"{key}={math.nextafter(float(value), math.inf)!r}"]
    for change in settings:
        command += ["--set", change]
    subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return largest(judged(fields(WORK / folder / "cpu")), judged(fields(out)))[0]


def judged(f):
    """The fields of JUDGED."""
    return {k: v for k, v in f.items() if k in JUDGED}


def on_device(case, folder, backend, settings=(), timing=False):
    """A step that runs a case on the CPU and on `backend` (`gpu_same`)."""
    command = [sys.executable, "-m", "tools.check.gpu_same", FOEHN, f"{CASES}/{case}.toml", str(WORK / folder),
               backend] + list(settings) + (["--timing"] if timing else [])

    def judge(status, out, err):
        note = ((out if status == 0 else err or out).strip().splitlines() or ["no output"])[-1]
        if status != 0 or not note.startswith("near:"):
            return False, note[:110]
        flow = json.loads((WORK / folder / backend / "flow.json").read_text())
        if flow["failures"] and not timing:
            return False, f"{backend} run: {str(flow['failures'][0])[:90]}"
        d = float(re.search(r"largest difference (\S+) of the range \(([^)]*)\)", note).group(1))
        field = field_all = re.search(r"of the range \(([^)]*)\)", note).group(1)
        cpu, dev = re.search(r"cpu (\S+) s, \w+ (\S+) s", note).groups()
        what = f"fields {d:.0e} ({field}); cpu {cpu} s, {backend} {dev} s"
        if backend == "cpu":
            # the judges against themselves: the same binary on the same device
            return d == 0.0, what
        if timing:
            speed = float(cpu) / max(float(dev), 1e-9)
            return d <= GPU_LIMIT, what + f" ({speed:.2f}x)"
        if case in SENSITIVE:
            sys.path.insert(0, str(REPO))
            from tools.check.gpu_same import fields, largest

            t, field = largest(judged(fields(WORK / folder / "cpu")), judged(fields(WORK / folder / backend)))
            noise = noise_floor(case, folder, settings)
            return t <= max(GPU_LIMIT, NOISE_FACTOR * noise), (
                f"{field} {t:.0e}, noise floor {noise:.0e} ({t / noise if noise > 0 else float('inf'):.1f}x); "
                f"all fields {d:.0e} ({field_all}); cpu {cpu} s, {backend} {dev} s")
        return d <= GPU_LIMIT, what

    return command, judge


def same_checkout(status, out, err):
    """`foehn --json info` names the commit of this checkout: a check of
    another branch in the same folder (a second terminal) rebuilds
    target/ci/foehn and checks out its own sources under this run."""
    if status != 0:
        return False, last_line(err or out)
    built = json.loads(out)["commit"]
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True,
                          check=False).stdout.strip()
    ok = built.split("-")[0] == head
    return ok, (f"foehn built from {head[:10]}" if ok else
                f"foehn built from {built[:10]}, the checkout is {head[:10]}: another check ran in this "
                "folder; run this check alone")


def gpu_found(status, out, err):
    """The GPU of `nvidia-smi` (compute capability 7.0 or newer for the single-source kernels)."""
    global SM
    if status != 0:
        return False, "no NVIDIA GPU or driver: " + last_line(err or out)
    name, cc = (x.strip() for x in out.strip().splitlines()[0].split(",")[:2])
    SM = cc.replace(".", "")
    return int(SM) >= 70, f"{name}, compute capability {cc}" + ("" if int(SM) >= 70 else " (7.0 or newer needed)")


def gpu_main(profile):
    """`--gpu`: the cases on the CPU and the GPU of this machine."""
    sys.path.insert(0, str(REPO))  # (run as a script: the repository is not on the path)
    from tools.bench.stage5_cloud import rust

    query = ["nvidia-smi", "--query-gpu=name,compute_cap", "--format=csv,noheader"]
    try:
        found = step("GPU found", query, gpu_found)
    except FileNotFoundError:
        found = False
        results.append(("GPU found", False, WORK))
        print(f"FAIL  {'GPU found':<44} nvidia-smi is missing: no NVIDIA driver", flush=True)
    if not found:
        return
    rust()  # (installs Rust where there is none, as on Colab)
    if not step("PTX kernels for the GPU", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
                exit_ok("kernels built")):
        return
    if not step("build foehn with CUDA", ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli",
                                          "--features", "cuda"], exit_ok("foehn built with the cuda feature")):
        return
    info = [FOEHN, "--json", "info"]
    if not step("foehn of this checkout", info, same_checkout):
        return
    for case, what, settings in GPU_CASES:
        step(f"GPU: {what}", *on_device(case, f"gpu/{case}", "cuda", settings))
    for case, what, settings in TIMED:
        step(f"GPU timing: {what}", *on_device(case, f"timed/{case}", "cuda", settings, timing=True))
    step("foehn still of this checkout", info, same_checkout)


def main():
    global FOEHN
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    FOEHN = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    gpu = "--gpu" in sys.argv
    print("GPU plan G9: porous matrix of its own temperature and turned periodic pairs on the GPU"
          + (" - on this machine's GPU" if gpu else ""))
    if gpu:
        gpu_main(profile)
    else:
        # with the cuda feature: the CUDA driver and NVRTC load at run time, so
        # the build needs no CUDA toolkit, and the runs below reach the driver
        if not step("build foehn with the cuda feature",
                    ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli", "--features", "cuda"],
                    exit_ok("foehn built (no CUDA toolkit needed)")):
            print(f"1 OF {len(results)} STEPS FAILED: build foehn with the cuda feature")
            return 1
        step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
        step("lints of the flow crate", ["cargo", "clippy", "-p", "foehncraft-flow", "--all-targets", "--locked"],
             flow_lints)
        step("porous matrix and GPU case-check tests",
             ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow", "--",
              "porous", "heat_pipe::heat_pipe_is_not_refused_on_the_gpu"],
             tests(5))
        step("turned periodic pair tests",
             ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow2", "--",
              "periodic::turned", "periodic::taylor_couette_sector", "periodic::rotating_drum",
              "periodic::a_cell_that_is_its_own"],
             tests(5))
        step("diagnostic codes documented", ["true"], lambda st, o, e: doc_rows())
        for case, what, _ in GPU_CASES + TIMED:
            step(f"accepted on cuda: {what}", [FOEHN, "--json", "flow", f"{CASES}/{case}.toml", "--out",
                                               str(WORK / "accepted" / case), "--backend", "cuda"], reaches_device)
        for case, what, settings in (GPU_CASES[0], GPU_CASES[3]):
            step(f"self check of the GPU judge: {what}", *on_device(case, f"self/{case}", "cpu", settings))
        step("case sets", [sys.executable, "-m", "tools.check.ci_cases", "--check"],
             exit_ok("every flow case is in a CI set"))
        step("verification grades", [sys.executable, "-m", "tools.release.verification_status", "--check"],
             exit_ok("grades.json matches features.toml"))
        step("changelog fragments", [sys.executable, "-m", "tools.release.changelog", "--print"],
             exit_ok("fragments parse"))
    failed = [name for name, ok, _ in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: " + ", ".join(failed))
        return 1
    print(f"ALL {len(results)} STEPS PASSED" + (" (only the chosen steps)" if only else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
