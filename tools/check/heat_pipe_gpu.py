"""One command that checks stage HP9 of the heat pipes (step 31): heat
pipes, and porous regions of one temperature, on the GPU backend.

    python3 tools/check/heat_pipe_gpu.py           # any machine
    python3 tools/check/heat_pipe_gpu.py --gpu     # a machine with an NVIDIA GPU

Without `--gpu` it builds foehn with the `cuda` feature (the driver loads
at run time: no CUDA toolkit needed), checks the formatting and the lints
of the files of HP9, runs the heat pipe tests and those of the wick of one temperature, checks
that docs/interfaces.md lists the codes as diag.rs has them, and then asks
foehn for the GPU: the heat pipe cases and the porous cases of one
temperature or without the energy equation must pass every case check and
reach the device (on a machine without a GPU it then says that libcuda was
not found), while a store whose matrix has a temperature of its own must
still be refused with POR002 (stage PM5 of the porous plan). The steps of `--gpu` then run against themselves with the CPU
in place of the GPU (every difference must be 0), so their judges are
checked on a machine without a GPU too.

With `--gpu` it finds the GPU (`nvidia-smi`), builds the PTX kernels for
it and foehn with the `cuda` feature (installing Rust where there is none,
as on Colab), and runs the heat pipe cases on the CPU and on the GPU
(`tools/check/gpu_same.py`): every cell field of the two runs must agree
to `GPU_LIMIT` of its range, and the numbers of the heat pipe (`result.json`,
`heat_pipe` and `phase_change`) to the bands of `NUMBERS`. The GPU keeps
its block sums, so the two runs agree to rounding, not bit for bit.

One line per step: PASS or FAIL and the numbers that matter. The whole
output of a step is kept in target/heat-pipe-gpu-check/NN-step.log. The
last line says whether every step passed; the exit status is 0 only then.
It writes only below target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only refused,self`.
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
WORK = TARGET / "heat-pipe-gpu-check"
CASES = "examples/cases/flow"

results = []
only = []
FOEHN = ""
SM = ""

# the largest difference of a cell field between the CPU and the GPU run,
# relative to the range of the field (as in all_speed.py, stage AS5)
GPU_LIMIT = 1e-3
# the numbers of the heat pipe: (place in result.json, band, relative?)
NUMBERS = (
    (("heat_pipe", "thermal_resistance"), 1e-3, True),
    (("heat_pipe", "evaporator_temperature"), 0.02, False),
    (("heat_pipe", "condenser_temperature"), 0.02, False),
    (("heat_pipe", "limits", "capillary"), 1e-3, True),
    (("heat_pipe", "limits", "boiling"), 1e-3, True),
    (("phase_change", "saturation_temperature"), 0.02, False),
    (("phase_change", "heat"), 1e-3, True),
    (("phase_change", "dry_fraction"), 5e-3, False),
)


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    """Run a command, let `judge(status, stdout, stderr)` say (passed, note), print one line."""
    if only and results and not any(word in name.lower() for word in only):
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
    print(f"{mark}  {name:<38} {note}  [{seconds:.0f} s]{tail}", flush=True)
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


FILES = (
    "crates/foehncraft-flow/src/porous.rs",
    "crates/foehncraft-flow/src/diag.rs",
    "crates/foehncraft-flow/tests/heat_pipe.rs",
)
CODES = ("CHT005", "CHT006", "POR002")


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
    """clippy: no error, and no warning in the files of HP9."""
    if status != 0:
        return False, last_line(err)
    here = [line for line in err.splitlines() if any(line.strip().startswith(f"--> {f}:") for f in FILES)]
    note = "no clippy warning in the files of HP9"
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
    return True, "case accepted; the device says: " + text[:70]


def refused_por002(status, out, err):
    """The store with a matrix of its own temperature stays refused (PM5)."""
    found = diagnostics(out)
    hit = [m for c, m in found if c == "POR002"]
    ok = status != 0 and bool(hit) and "matrix" in hit[0]
    return ok, ("POR002: " + hit[0][:100]) if hit else (found[0][1][:110] if found else last_line(err or out))


# --- the CPU and the GPU run of a case ----------------------------------------------------------

def place(data, path):
    s = data["solves"][-1]
    first, rest = path[0], path[1:]
    v = s[first][0]
    for k in rest:
        v = v[k]
    return v


def numbers(folder, backend):
    """The heat pipe numbers of the two runs, against the bands of NUMBERS."""
    a = json.loads((WORK / folder / "cpu" / "result.json").read_text())
    b = json.loads((WORK / folder / backend / "result.json").read_text())
    out, worst = [], []
    for path, band, relative in NUMBERS:
        try:
            x, y = place(a, path), place(b, path)
        except (KeyError, IndexError, TypeError):
            continue
        if x is None or y is None:
            continue
        d = abs(y - x) / max(abs(x), 1e-300) if relative else abs(y - x)
        if not d <= band:
            worst.append(f"{path[-1]} {x:.6g} vs {y:.6g}")
        out.append(d)
    return worst, len(out)


def on_device(case, folder, backend, settings=()):
    """A step that runs a case on the CPU and on `backend` (`gpu_same`)."""
    command = [sys.executable, "-m", "tools.check.gpu_same", FOEHN, f"{CASES}/{case}.toml", str(WORK / folder),
               backend] + list(settings)

    def judge(status, out, err):
        note = ((out if status == 0 else err or out).strip().splitlines() or ["no output"])[-1]
        if status != 0 or not note.startswith("near:"):
            return False, note[:110]
        flow = json.loads((WORK / folder / backend / "flow.json").read_text())
        if flow["failures"]:
            return False, f"{backend} run: {str(flow['failures'][0])[:90]}"
        d = float(re.search(r"largest difference (\S+) of the range \(([^)]*)\)", note).group(1))
        field = re.search(r"of the range \(([^)]*)\)", note).group(1)
        cpu, dev = re.search(r"cpu (\S+) s, \w+ (\S+) s", note).groups()
        off, count = numbers(folder, backend)
        h = json.loads((WORK / folder / backend / "result.json").read_text())["solves"][-1]
        pipe = h.get("heat_pipe") or [{}]
        rth = pipe[0].get("thermal_resistance")
        near = d <= GPU_LIMIT and not off
        what = (f"fields {d:.0e} ({field}), {count} pipe numbers"
                + (f" OUT OF BAND: {'; '.join(off)}" if off else " in band")
                + (f", R_th {rth:.4f} K/W" if rth else "") + f"; {cpu} s / {dev} s")
        if backend == "cpu":
            # the judges against themselves: the same binary on the same device
            return d == 0.0 and not off, what
        return near, what

    return command, judge


GPU_CASES = (
    ("heat_pipe_flat_slab", "the slab, 1 W"),
    ("heat_pipe_flat_3d", "the 3D pipe, 20 W"),
    ("heat_pipe_flat_3d_tilted", "tilted 30 degrees, gravity"),
    ("heat_pipe_flat_3d_dryout", "60 degrees, dry-out"),
    ("heat_pipe_flat_3d_boiling", "10 um nuclei, boiling limit"),
    ("porous_equilibrium_wick_wall", "wick and wall, one temperature"),
    ("porous_honeycomb_channel", "porous channel, flow only"),
)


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
        print(f"FAIL  {'GPU found':<38} nvidia-smi is missing: no NVIDIA driver", flush=True)
    if not found:
        return
    rust()  # (installs Rust where there is none, as on Colab)
    if not step("PTX kernels for the GPU", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
                exit_ok("kernels built")):
        return
    if not step("build foehn with CUDA", ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli",
                                          "--features", "cuda"], exit_ok("foehn built with the cuda feature")):
        return
    for case, what in GPU_CASES:
        step(f"GPU: {what}", *on_device(case, f"gpu/{case}", "cuda"))


def main():
    global FOEHN
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    FOEHN = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    gpu = "--gpu" in sys.argv
    print("Heat pipes and porous regions of one temperature on the GPU (step 31, stage HP9)"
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
        step("heat pipe and wick tests",
             ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow", "--",
              "heat_pipe::", "porous_equilibrium::"],
             tests(16))
        step("diagnostic codes documented", ["true"], lambda st, o, e: doc_rows())
        for case, what in GPU_CASES:
            step(f"accepted on cuda: {what}", [FOEHN, "--json", "flow", f"{CASES}/{case}.toml", "--out",
                                               str(WORK / "accepted" / case), "--backend", "cuda"], reaches_device)
        step("refused on cuda: two-temperature store",
             [FOEHN, "--json", "flow", f"{CASES}/porous_storage_charge.toml", "--out", str(WORK / "refused"), "--backend",
              "cuda"], refused_por002)
        for case, what in GPU_CASES[:2]:
            step(f"self check of the GPU judge: {what}", *on_device(case, f"self/{case}", "cpu"))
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
