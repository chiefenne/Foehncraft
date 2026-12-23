"""Where the CPU and the GPU run of the supersonic hydrogen combustor part
(GPU plan G7): the case after 1, 2 and 11 iterations, and the same case
without chemistry (flow, species and turbulence alone) and without chemistry
and turbulence, each on the CPU and the GPU.

    python3 tools/check/chemistry_gpu_diagnose.py          # gryz01, NVIDIA GPU
    python3 tools/check/chemistry_gpu_diagnose.py --narrow # the second round, see below
    python3 tools/check/chemistry_gpu_diagnose.py --cpu    # any machine: CPU against itself

The first round showed that the flow alone differs, without chemistry and
turbulence. `--narrow` takes that laminar case and asks which part: the
first iteration that differs, tight linear solves, the momentum sweep
without multigrid, and two coupled all-speed cases without species.

One line per step: PASS when every cell field agrees to 1e-3 of its range,
else FAIL with the number of fields beyond and the worst of them. The list of
all fields beyond goes to target/chemistry-gpu-diagnose/fields.txt.
Needs h5py and numpy.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.check.gpu_same import SWITCHES, fields, scale_of  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "chemistry-gpu-diagnose"
FOEHN = TARGET / "ci" / "foehn"
CASE = REPO / "examples/cases/flow/supersonic_hydrogen_burrows_kurkov.toml"
LIMIT = 1e-3
NARROW = (
    ("tight solves", ("solver.coupled.tolerance=1e-6", "solver.coupled.max_iter=200",
                      "solver.coupled.pressure_tolerance=1e-6", "solver.coupled.pressure_max_iter=200")),
    ("bicgstab sweeps", ('solver.coupled.momentum_sweep="bicgstab"',)),
)

results = []


def line(passed, name, note, seconds):
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<40} {note}  [{seconds:.0f} s]", flush=True)


def variant(name, drop, turbulence):
    """The case without the tables of `drop`, written beside the runs."""
    keep, skip = [], False
    for row in CASE.read_text().splitlines():
        head = re.match(r"\s*\[\[?([\w.\-]+)\]\]?\s*$", row)
        if head:
            skip = any(head[1] == d or head[1].startswith(d + ".") for d in drop)
        if skip:
            continue
        if not turbulence and re.match(r"\s*(turbulence_intensity|viscosity_ratio|turbulent_\w+|wall_treatment)\b", row):
            continue
        if "chemistry" in drop:
            row = row.replace('"O3", ', "")  # (its data come with the mechanism)
        keep.append(row.replace('"../../meshes/', f'"{(REPO / "examples/meshes").as_posix()}/'))
    path = WORK / f"{name}.toml"
    path.write_text("\n".join(keep) + "\n")
    return path


def compare(name, case, iterations, backend, report, settings=()):
    start = time.time()
    out = WORK / re.sub("[^a-z0-9]+", "-", name.lower()).strip("-")
    command = [sys.executable, "-m", "tools.check.gpu_same", str(FOEHN), str(case), str(out), backend, "--timing",
               f"solver.max_iterations={iterations}", *settings]
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        line(False, name, (done.stderr.strip().splitlines() or ["no output"])[-1][:110], time.time() - start)
        return
    a, b = fields(out / "cpu"), fields(out / backend)
    beyond = []
    for k, va in a.items():
        if k in SWITCHES:
            continue
        diff = abs(va - b[k])
        d = float(diff.max()) / scale_of(k, va, a)
        if not d <= LIMIT:
            cells = int((diff / scale_of(k, va, a) > LIMIT).reshape(len(va), -1).any(axis=1).sum())
            beyond.append((d, k, cells, len(va)))
    beyond.sort(reverse=True)
    report.write(f"== {name}\n" + "".join(f"  {k:<28} {d:.1e} in {c} of {n} cells\n" for d, k, c, n in beyond))
    if beyond:
        d, k, c, n = beyond[0]
        note = f"{len(beyond)} of {len(a)} fields beyond, worst {k} {d:.0e} in {c} of {n} cells"
    else:
        note = f"all {len(a)} fields within {LIMIT:.0e}"
    line(not beyond, name, note, time.time() - start)


def build(name, command):
    start = time.time()
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    line(done.returncode == 0, name, "done" if done.returncode == 0 else done.stderr.strip()[-300:],
         time.time() - start)
    return done.returncode == 0


def main():
    backend = "cpu" if "--cpu" in sys.argv else "cuda"
    WORK.mkdir(parents=True, exist_ok=True)
    cuda = ["--features", "cuda"] if backend == "cuda" else []
    if backend == "cuda":
        cc = subprocess.run(["nvidia-smi", "--query-gpu=compute_cap", "--format=csv,noheader"],
                            capture_output=True, text=True, check=True).stdout.split()[0]
        if not build("PTX kernels", [sys.executable, "gpu/ptx-kernels/build.py", "sm_" + cc.replace(".", "")]):
            return 1
    if not build("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli", *cuda]):
        return 1
    frozen = variant("no-chemistry", ["chemistry"], True)
    laminar = variant("laminar", ["chemistry", "turbulence"], False)
    with open(WORK / "fields.txt", "w") as report:
        if "--narrow" in sys.argv:
            for n in (2, 3, 5):
                compare(f"laminar, {n} iterations", laminar, n, backend, report)
            for name, settings in NARROW:
                compare(f"laminar, {name}, 11 its", laminar, 11, backend, report, settings)
            for case in ("gas_film_gap", "underexpanded_jet_start"):
                compare(f"{case}, 11 its", REPO / f"examples/cases/flow/{case}.toml", 11, backend, report)
        else:
            for n in (1, 2, 11):
                compare(f"combustor, {n} iterations", CASE, n, backend, report)
            for n in (1, 11):
                compare(f"without chemistry, {n} iterations", frozen, n, backend, report)
            for n in (1, 11):
                compare(f"without chemistry, laminar, {n} its", laminar, n, backend, report)
    failed = [name for name, ok in results if not ok]
    print(f"{len(failed)} OF {len(results)} STEPS FAILED" if failed else f"ALL {len(results)} STEPS PASSED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
