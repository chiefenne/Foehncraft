"""One command that checks GPU plan G7: the stiff chemistry of the cells on
the GPU with the pressure of each cell (the all-speed form, which was
refused with CMP001) and with the forcing of balanced splitting (which was
refused with CHM003).

    python3 tools/check/chemistry_gpu.py           # any machine
    python3 tools/check/chemistry_gpu.py --gpu     # a machine with an NVIDIA GPU (gryz01)

The GPU entry `chemistry_react` and the CPU threads run one kernel body,
`foehncraft_kernels::chemistry::react_entry`, which now reads a pressure
per cell and a forcing per cell when they are given. So the reactors of the
GPU give the bits of the CPU, also at a pressure per cell and with a
forcing.

Without `--gpu` it builds foehn with the `cuda` feature (the driver loads
at run time: no CUDA toolkit needed), checks the formatting, runs the
kernel test of the entry (pressure and forcing per cell against the body)
and the case checks of the flow crate, then asks foehn for the GPU with
the cases that were refused before: each must pass every case check and
reach the device (on a machine without a GPU it then says that libcuda was
not found). The steps of `--gpu` then run against themselves with the CPU
in place of the GPU (every difference must be 0), so their judges are
checked on a machine without a GPU too.

With `--gpu` it finds the GPU (`nvidia-smi`), builds the PTX kernels for
it and foehn with the `cuda` feature (installing Rust where there is none),
runs the example `chemistry_gpu` (4096 methane-air cells, GRI-Mech 3.0 and
Jones-Lindstedt, each with one interval, an interval per cell, a pressure
per cell and a forcing: all 8 rows must be bitwise equal on CPU and GPU),
and runs the reacting cases on the CPU and on the GPU
(`tools/check/gpu_same.py`): every cell field of the two runs must agree to
`FIELD_LIMIT` of its range. The flow of a GPU keeps its block sums, so the
runs agree to rounding, not bit for bit; a flame front amplifies rounding,
so the flames have a band of their own. Some fields of the all-speed cases
are dominated by rounding (the heat release of a vessel at equilibrium, the
chemical time of cells that hardly react): for those cases a second CPU run
with a start temperature changed by 1e-13 measures that scatter, and a field
beyond the band passes only within `NOISE_FACTOR` times its own scatter.

One line per step: PASS or FAIL and the numbers that matter. The whole
output of a step is kept in target/chemistry-gpu-check/NN-step.log. The
last line says whether every step passed; the exit status is 0 only then.
It writes only below target/.

`--only WORDS` runs the build and then only the steps whose name contains
one of the words (separated by commas), for example `--only example,vessel`.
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
WORK = TARGET / "chemistry-gpu-check"
CASES = "examples/cases/flow"

results = []
only = []
FOEHN = ""
SM = ""

# the largest difference of a cell field between the CPU and the GPU run,
# relative to the range of the field (as in all_speed.py, stage AS5)
FIELD_LIMIT = 1e-3
# a flame front amplifies the rounding of the block sums: its position
# moves by a fraction of a cell, which is a large difference in the cells
# of the front (a 1-bit change of the start of a CPU run moves it as much)
FLAME_LIMIT = 5e-2
# a field beyond its band passes within this factor of the difference that
# two CPU runs show in the same field (as in gpu_sweep.py)
NOISE_FACTOR = 5.0

# (case, what, settings for both runs, band of the fields, the setting of the
# second CPU run that measures the scatter): the cases that were refused on a
# GPU before G7
GPU_CASES = (
    ("hydrogen_closed_vessel", "all-speed: closed hydrogen vessel", (), FIELD_LIMIT,
     "energy.initial=1000.0000000001"),
    # (1 iteration, one renewal of all reactors: from the second iteration on
    # the coupled flow of CPU and GPU takes different paths through its loose
    # linear solves, without chemistry too; with tight solves they agree)
    ("supersonic_hydrogen_burrows_kurkov", "all-speed: supersonic H2 combustor, PaSR",
     ("--timing", "solver.max_iterations=1"), FIELD_LIMIT, "constants.t_air=1270.0000000001"),
    ("flame_hydrogen_air_phi04_konnov", "balanced: planar H2 flame",
     ("--timing", "time.steps=300"), FLAME_LIMIT, None),
    ("flashback_hydrogen_tube_konnov", "balanced: H2 flame in a cold tube",
     ("--timing", "time.steps=40"), FLAME_LIMIT, None),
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


def diagnostics(out):
    """The (code, message) of the errors of `foehn --json` (format foehncraft.error)."""
    try:
        data = json.loads(out)
    except ValueError:
        return []
    return [(d.get("code") or "", d.get("message", "")) for d in data.get("diagnostics", [])
            if d.get("severity", "error") == "error"]


def reaches_device(status, out, err):
    """The case passes the case checks and reaches the device: a machine
    without a GPU refuses there, not with a case code; with a GPU it runs."""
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


def scatter(case, folder, settings, perturb):
    """The fields of a second CPU run, its start changed by `perturb`."""
    command = [FOEHN, "flow", f"{CASES}/{case}.toml", "--out", str(WORK / folder / "scatter"), "--backend", "cpu",
               "--ranks", "1", "--set", "output.vtkhdf=true"]
    for change in [w for w in settings if w != "--timing"] + [perturb]:
        command += ["--set", change]
    status, out, err, _ = run(command)
    (WORK / folder / "scatter.log").write_text("$ " + " ".join(command) + f"\n[exit {status}]\n{out}\n{err}\n")


def by_field(case, folder, backend, settings, limit, perturb):
    """(passed, note): every cell field within the band, or within
    `NOISE_FACTOR` times the difference of two CPU runs in that field."""
    sys.path.insert(0, str(REPO))  # (run as a script: the repository is not on the path)
    from tools.check.gpu_same import SWITCHES, fields, scale_of

    scatter(case, folder, settings, perturb)
    a, b, c = (fields(WORK / folder / name) for name in ("cpu", backend, "scatter"))
    beyond, noisy = [], []
    largest = 0.0
    for k, va in a.items():
        if k in SWITCHES:
            continue
        d, n = (float(abs(va - x[k]).max()) / scale_of(k, va, a) for x in (b, c))
        if d <= limit:
            largest = max(largest, d)
        elif d <= NOISE_FACTOR * n:
            noisy.append((d, n, k))
        else:
            beyond.append((d, n, k))
    if beyond:
        d, n, k = max(beyond)
        return False, f"{len(beyond)} fields beyond band and scatter, {k} {d:.0e} (two CPU runs {n:.0e})"
    note = f"{len(a) - len(noisy)} fields within {largest:.0e} (band {limit:.0e})"
    if noisy:
        d, n, k = max(noisy)
        note += f", {len(noisy)} at the CPU's own scatter ({k} {d:.0e}, two CPU runs {n:.0e})"
    return True, note


def on_device(case, folder, backend, settings, limit, perturb=None):
    """A step that runs a case on the CPU and on `backend` (`gpu_same`)."""
    command = [sys.executable, "-m", "tools.check.gpu_same", FOEHN, f"{CASES}/{case}.toml", str(WORK / folder),
               backend] + list(settings)

    def judge(status, out, err):
        note = ((out if status == 0 else err or out).strip().splitlines() or ["no output"])[-1]
        if status != 0 or not note.startswith("near:"):
            return False, note[:110]
        flow = json.loads((WORK / folder / backend / "flow.json").read_text())
        if flow.get("failures") and "--timing" not in settings:
            return False, f"{backend} run: {str(flow['failures'][0])[:90]}"
        d = float(re.search(r"largest difference (\S+) of the range", note).group(1))
        field = re.search(r"of the range \(([^)]*)\)", note).group(1)
        cpu, dev = re.search(r"cpu (\S+) s, \w+ (\S+) s", note).groups()
        times = f"; {cpu} s / {dev} s"
        if backend == "cpu":
            # the judge against itself: the same binary on the same device
            return d == 0.0, f"largest difference {d:.0e} (itself: must be 0){times}"
        if perturb:
            passed, what = by_field(case, folder, backend, settings, limit, perturb)
            return passed, what + times
        return d <= limit, f"fields {d:.0e} of the range ({field}), band {limit:.0e}{times}"

    return command, judge


def example_rows(status, out, err):
    """The table of the example: 8 rows, every one bitwise equal."""
    rows = [line for line in out.splitlines() if line.startswith("| ") and "mechanism" not in line]
    same = [r for r in rows if r.rstrip().endswith("| yes |")]
    modes = sorted({r.split("|")[2].strip() for r in rows})
    ok = status == 0 and len(rows) == 8 and len(same) == 8
    speedups = []
    for r in rows:
        cells = [c.strip() for c in r.strip().strip("|").split("|")]
        try:
            speedups.append(float(cells[3]) / max(float(cells[4]), 1e-9))
        except (ValueError, IndexError):
            pass
    best = f"{max(speedups):.1f}x" if speedups else "-"
    return ok, f"{len(same)} of {len(rows)} rows bitwise ({', '.join(modes)}); best GPU speed-up per cell {best}"


def gpu_found(status, out, err):
    """The GPU of `nvidia-smi` (compute capability 7.0 or newer for the single-source kernels)."""
    global SM
    if status != 0:
        return False, "no NVIDIA GPU or driver: " + last_line(err or out)
    name, cc = (x.strip() for x in out.strip().splitlines()[0].split(",")[:2])
    SM = cc.replace(".", "")
    return int(SM) >= 70, f"{name}, compute capability {cc}" + ("" if int(SM) >= 70 else " (7.0 or newer needed)")


def gpu_main(profile):
    """`--gpu`: the example and the cases on the CPU and the GPU of this machine."""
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
    step("example chemistry_gpu: CPU = GPU bitwise",
         ["cargo", "run", "--locked", "--profile", profile, "-p", "foehncraft-cuda", "--features", "cuda",
          "--example", "chemistry_gpu"], example_rows)
    for case, what, settings, limit, perturb in GPU_CASES:
        step(f"CPU vs GPU: {what}", *on_device(case, f"gpu/{case}", "cuda", settings, limit, perturb))


def main():
    global FOEHN
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    FOEHN = str(TARGET / profile / "foehn")
    WORK.mkdir(parents=True, exist_ok=True)
    gpu = "--gpu" in sys.argv
    print("Chemistry of the cells on the GPU: pressure per cell and balanced splitting (GPU plan G7)"
          + (" - on this machine's GPU" if gpu else ""))
    if gpu:
        gpu_main(profile)
    else:
        if not step("build foehn with the cuda feature",
                    ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli", "--features", "cuda"],
                    exit_ok("foehn built (no CUDA toolkit needed)")):
            print(f"1 OF {len(results)} STEPS FAILED: build foehn with the cuda feature")
            return 1
        step("formatting", ["cargo", "fmt", "--all", "--check"], exit_ok("cargo fmt clean"))
        step("kernel entry: pressure and forcing per cell",
             ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-kernels", "--lib", "--",
              "chemistry::tests::the_entry_gives_the_bits_of_the_cell_body"], tests(1))
        step("case checks: chemistry, all-speed species, valve",
             ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--lib", "--",
              "chemistry::flow::tests::chemistry_cases_are_checked", "valve::tests::a_moving_body_runs_on_a_gpu_backend"],
             tests(2))
        step("case checks: all-speed species",
             ["cargo", "test", "--locked", "--profile", profile, "-p", "foehncraft-flow", "--test", "flow", "--",
              "compressible::species_settings_are_checked"], tests(1))
        for case, what, *_ in GPU_CASES:
            step(f"accepted on cuda: {what}", [FOEHN, "--json", "flow", f"{CASES}/{case}.toml", "--out",
                                               str(WORK / "accepted" / case), "--backend", "cuda",
                                               "--set", "time.steps=1"] if "flame" in case or "vessel" in case else
                 [FOEHN, "--json", "flow", f"{CASES}/{case}.toml", "--out", str(WORK / "accepted" / case),
                  "--backend", "cuda", "--set", "solver.max_iterations=1"], reaches_device)
        case, what, settings, limit, _ = GPU_CASES[0]
        step(f"self check of the GPU judge: {what}", *on_device(case, f"self/{case}", "cpu", settings, limit))
        case, what, _, limit, _ = GPU_CASES[2]
        step(f"self check of the GPU judge: {what}",
             *on_device(case, f"self/{case}", "cpu", ("--timing", "time.steps=40"), limit))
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
