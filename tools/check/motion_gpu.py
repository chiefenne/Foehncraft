"""One command that checks the deforming mesh (stage MS0, L22) on a GPU: the
first step of the GPU path of moving-mesh cases (the relief valve, bodies
moved by the flow).

    python3 tools/check/motion_gpu.py              # a machine with an NVIDIA GPU
    python3 tools/check/motion_gpu.py --cpu-only   # any machine: a dry run, the
                                                   # "GPU" runs use the CPU too

On a machine with several GPUs select one by its UUID (`nvidia-smi -L`):
CUDA_VISIBLE_DEVICES=GPU-... ; the first step names the GPU it uses.

It builds the kernels (R10 check) and foehn with the `cuda` feature, then
runs the deforming-mesh cases twice, once with the flow loop on the CPU and
once on the GPU (one rank: ranks run on the CPU device), and judges
the GPU run:

- motion_free_stream: a uniform flow on a deforming mesh stays uniform (MS0.1);
- motion_channel_ranks: the breathing channel with a dye stripe, and its
  continuation from restart_000075.h5 on the GPU, which must end where the
  GPU run without a break ends (bit for bit);
- motion_piston_adiabatic: the L22 piston with the variable density; p0 must
  follow p0 V^gamma to 1e-3;
- compressible_moving_mesh_free_stream and compressible_piston_adiabatic:
  the all-speed form on a deforming mesh (step 33, AS4).

The CPU sums exactly and a GPU keeps its block sums, so the two runs agree to
rounding: each line gives the largest difference of a cell field of the
last field file relative to the range of the field (at most 1e-9 for the
incompressible cases, 1e-6 for the all-speed ones: a number is printed
either way). Then the relief valve (stage RV2g, hybrid: the body, the
morphing or the smoother and the geometry on the host, the flow on the
device): the cold blowdown on the morphing mesh (10 ms), the blowdown on
the block grid with its smoother (5 ms) and the first 5 ms of the hydrogen
hero (the flame-speed closure on the CPU threads, the plate seated); the
lift of the GPU run must agree with the CPU run to 2e-3 relative (the valve is
sensitive, see LIMIT_BODY_LIFT; the fields are printed), and each line gives the seconds of the
mesh motion (the host part).

`--only WORDS` runs the builds and then only the steps whose name contains
one of the words (comma separated). `--profile NAME` builds with another
cargo profile (default `ci`). One line per step: PASS or FAIL with the
numbers; the output of each step is kept in target/motion-gpu-check/NN-step.log.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.
"""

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
from tools.check.gpu_same import fields, largest  # noqa: E402
from tools.check.gpu_selected import QUERY, selected  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "motion-gpu-check"
CASES = REPO / "examples" / "cases" / "flow"

# largest CPU-GPU difference of a field relative to its range
LIMIT = 1e-9
LIMIT_ALL_SPEED = 1e-6

results = []
only = []
SM = "70"
GPU_NAME = "none (dry run on the CPU)"
summary = {}
seconds_of = {}
ran_steps = set()  # the names of the steps that ran in this invocation (not skipped by --only)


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
    ran_steps.add(name)
    print(f"  ...  {name}", end="\r", flush=True)
    if "--out" in command:
        # a run starts from an empty folder (files of an earlier run would end up in the file lists)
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
    seconds_of[name] = seconds
    mark = "PASS" if passed else "FAIL"
    tail = "" if passed else f"   -> {log.relative_to(REPO) if log.is_relative_to(REPO) else log}"
    print(f"{mark}  {name:<46} {note}  [{seconds:.0f} s]{tail}", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def exit_ok(what):
    def judge(status, out, err):
        return status == 0, what if status == 0 else last_line(err or out)

    return judge


def kernels_ok(status, out, err):
    return status == 0, last_line(out) if status == 0 else last_line(err or out)


def gpu_found(status, out, err):
    global SM
    if status != 0:
        return False, "no NVIDIA GPU or driver: " + last_line(err or out)
    global GPU_NAME
    name, cc, note = selected(out)
    GPU_NAME = name
    SM = cc.replace(".", "")
    ok = int(SM) >= 70
    return ok, f"{name}, compute capability {cc} ({note})" + ("" if ok else "; 7.0 or newer needed")


def solve(folder):
    return json.loads((Path(folder) / "result.json").read_text())["solves"][-1]


def solve_timed(folder):
    """The last solve of the full report (`flow.json`): with its timings, which `result.json`
    leaves out."""
    return json.loads((Path(folder) / "flow.json").read_text())["solves"][-1]


def physics(case, folder):
    """The physics check of a case on the GPU: (ok, text)."""
    import numpy as np

    s = solve(folder)
    m = s["transient"]["mesh_motion"]
    text = f"closure {m['closure_max']:.1e}"
    ok = m["closure_max"] < 1e-12
    if case == "motion_free_stream":
        u = fields(Path(folder))
        vel = [k for k in u if k.startswith("velocity_")]
        spread = max(float(np.ptp(u[k])) for k in vel) if vel else float("inf")
        text += f", velocity spread {spread:.1e} m/s"
        ok &= spread < 1e-9
    if case == "motion_piston_adiabatic":
        r, cp, p_op, v0 = 8.314462618 / 0.0289647, 1005.0, 101325.0, 0.02 * 0.04 * 0.002
        gamma = cp / (cp - r)
        exact = p_op * (v0 / m["volume"]) ** gamma
        p0 = s["density"]["p0"]
        text += f", p0 {p0:.4e} Pa vs {exact:.4e}"
        ok &= abs(p0 / exact - 1) < 1e-3
    return ok, text


def flow_command(binary, case, outdir, backend, extra=()):
    return [str(binary), "flow", str(CASES / f"{case}.toml"), "--backend", backend, "--ranks", "1",
            "--out", str(outdir), *extra]


def ran(case, outdir, gpu_side):
    """A run that wrote its result; on the GPU side its physics check."""
    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        if not gpu_side:
            return True, "done"
        ok, text = physics(case, outdir)
        return ok, text

    return judge


def same(a, b, limit):
    """The largest CPU-GPU difference of the two run folders against `limit`."""
    def judge(status, out, err):
        d, name = largest(fields(Path(a)), fields(Path(b)))
        return d <= limit, f"{d:.1e} of the range ({name}), limit {limit:.0e}"

    return [sys.executable, "-c", "pass"], judge


def continued(unbroken, restarted):
    def judge(status, out, err):
        d, name = largest(fields(Path(unbroken)), fields(Path(restarted)))
        return d == 0.0, f"continued run against unbroken run {d:.1e} ({name or 'all fields'})"

    return [sys.executable, "-c", "pass"], judge


# the valve cases, shortened: the plate lifts off at once in both blowdowns; the hero's
# first 5 ms burn with the flame-speed closure (on the CPU threads) while the plate is seated
VALVES = (
    ("relief_valve_cold_blowdown", ["--set", "time.end_time=0.01", "--set", "output.fields_times=[]"]),
    ("relief_valve_block_blowdown", ["--set", "time.end_time=0.005", "--set", "run.restart_times=[]"]),
    ("hydrogen_container_relief_valve_block", ["--set", "time.end_time=0.005", "--set", "run.restart_times=[]"]),
)
# a body run: its lift against the CPU's, relative. The body follows the force of the flow, and
# the valve is sensitive: a change of the spring preload by 1e-12 (relative) moves the 10 ms lift
# of the cold blowdown on the CPU alone by about 1e-3 (measured 12-19), so the rounding of the
# GPU sums reaches the lift at that size. The fields of a body run are printed, not gated: a
# small shift of the plate moves the flow in the vent region by the whole range there.
LIMIT_BODY_LIFT = 2e-3


def body_rows(folder):
    """The rows of the body's csv file of a run (step, time, lift, ...)."""
    path = next(Path(folder).glob("body_*.csv"))
    return [line.split(",") for line in path.read_text().splitlines() if line and not line.startswith(("#", "step"))]


def body_ran(folder):
    """A run with a body: its lift at the end, the host seconds of the mesh motion."""
    def judge(status, out, err):
        # exit 2: the run ended but a case check failed (the hydrogen container's first 5 ms
        # end with the net flow out of the domain of the start, as in CI, ALLOWED_FAILURE RUN007)
        if status not in (0, 2) or not (Path(folder) / "result.json").is_file():
            return False, last_line(err or out)
        s = solve_timed(folder)
        m = s["transient"]["mesh_motion"]
        body = m.get("body") or {}
        lift = float(body_rows(folder)[-1][2])
        note = f"lift {1e3 * lift:.4f} mm, closure {m['closure_max']:.1e}, mesh motion {m.get('host_seconds', 0.0):.1f} s"
        if body.get("events") is not None:
            note += f", {len(body['events'])} events"
        if status == 2:
            note += " (a case check failed, as in CI)"
        return m["closure_max"] < 1e-12, note

    return judge


def body_summary(folder, seconds, points=40):
    """The lift history (at most `points` rows), the run seconds and the seconds of the mesh
    motion of a body run, for the gallery chart (tools/plot/relief_valve_gpu.py)."""
    rows = body_rows(folder)
    every = max(1, len(rows) // points)
    pick = rows[::every] + ([rows[-1]] if (len(rows) - 1) % every else [])
    tr = solve_timed(folder)["transient"]
    return {
        "time": [float(r[1]) for r in pick],
        "lift": [float(r[2]) for r in pick],
        "steps": len(rows),
        "seconds": round(seconds, 2),
        "motion_seconds": round(float(tr["mesh_motion"].get("host_seconds", 0.0)), 2),
        "ns_per_cell_step": round(float(tr.get("ns_per_cell_step") or 0.0)),
    }


def same_body(a, b):
    """Lift of two body runs against `LIMIT_BODY_LIFT`; the fields are printed."""
    def judge(status, out, err):
        d, name = largest(fields(Path(a)), fields(Path(b)))
        la, lb = float(body_rows(a)[-1][2]), float(body_rows(b)[-1][2])
        dl = abs(la - lb) / max(abs(la), 1e-6)
        ok = dl <= LIMIT_BODY_LIFT
        return ok, (f"lift {dl:.1e} (limit {LIMIT_BODY_LIFT:.0e}), fields {d:.1e} of the range "
                    f"({name}, printed only)")

    return [sys.executable, "-c", "pass"], judge


def modules_or_venv():
    """h5py and numpy for the comparisons: where they are missing and pip refuses to install
    into the system Python (Debian, Ubuntu: externally managed), make a virtual environment
    below target/ and start this script again with its Python."""
    if subprocess.run([sys.executable, "-c", "import h5py, numpy"], capture_output=True, check=False).returncode == 0:
        return
    venv = WORK / "venv"
    python = venv / "bin" / "python"
    print(f"h5py or numpy missing: making the virtual environment {venv.relative_to(REPO) if venv.is_relative_to(REPO) else venv}",
          flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    for command in ([sys.executable, "-m", "venv", str(venv)], [str(python), "-m", "pip", "install", "-q", "h5py", "numpy"]):
        done = subprocess.run(command, capture_output=True, text=True, check=False)
        if done.returncode != 0:
            print(f"FAIL  python modules h5py, numpy    {last_line(done.stderr or done.stdout)}\n"
                  "      (on Debian or Ubuntu: sudo apt install python3-venv, or python3-h5py python3-numpy)")
            sys.exit(1)
    os.execv(str(python), [str(python), *sys.argv])


def main():
    modules_or_venv()
    if "--only" in sys.argv:
        only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    cpu_only = "--cpu-only" in sys.argv
    side = "cpu" if cpu_only else "cuda"
    feats = [] if cpu_only else ["--features", "cuda"]
    WORK.mkdir(parents=True, exist_ok=True)
    print("Deforming mesh (MS0) on the GPU" + (" - dry run on the CPU" if cpu_only else ""))
    binary = TARGET / profile / "foehn"

    if not cpu_only:
        if not step("GPU found", QUERY, gpu_found, always=True):
            return finish()
        if step("PTX kernels", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{SM}"],
                exit_ok(f"built for sm_{SM}"), always=True):
            step("R10 PTX check", [sys.executable, "-m", "tools.check.kernels"], kernels_ok, always=True)
    step("python modules h5py, numpy", [sys.executable, "-c", "import h5py, numpy"],
         exit_ok("present"), always=True)
    if not step("build foehn" + ("" if cpu_only else " with cuda"),
                ["cargo", "build", "--locked", "--profile", profile, "-p", "foehncraft-cli", *feats],
                exit_ok(f"{binary.relative_to(REPO) if binary.is_relative_to(REPO) else binary}"), always=True):
        return finish()

    runs = (
        ("motion_free_stream", LIMIT),
        ("motion_channel_ranks", LIMIT),
        ("motion_piston_adiabatic", LIMIT),
        ("compressible_moving_mesh_free_stream", LIMIT_ALL_SPEED),
        ("compressible_piston_adiabatic", LIMIT_ALL_SPEED),
    )
    for case, limit in runs:
        where = WORK / case
        a = step(f"{case}: CPU", flow_command(binary, case, where / "cpu", "cpu"), ran(case, where / "cpu", False))
        b = step(f"{case}: {side.upper()}", flow_command(binary, case, where / side, side),
                 ran(case, where / side, True) if case.startswith("motion") else
                 (lambda status, out, err: (status == 0, "done" if status == 0 else last_line(err or out))))
        if a and b:
            command, judge = same(where / "cpu", where / side, limit)
            step(f"{case}: CPU = {side.upper()} to rounding", command, judge)
        if case == "motion_channel_ranks" and b:
            restart = where / side / "restart_000075.h5"
            step(f"{case}: {side.upper()} continued from restart",
                 flow_command(binary, case, where / "continued", side, ["--restart", str(restart)]),
                 exit_ok("continued"))
            command, judge = continued(where / side, where / "continued")
            step(f"{case}: continued = unbroken ({side.upper()})", command, judge)

    # bodies moved by the flow that move the mesh (relief valve stage RV2g): the body, the
    # morphing or the smoother and the geometry on the host, the flow on the device
    for case, extra in VALVES:
        where = WORK / case
        a = step(f"{case}: CPU", flow_command(binary, case, where / "cpu", "cpu", extra), body_ran(where / "cpu"))
        b = step(f"{case}: {side.upper()}", flow_command(binary, case, where / side, side, extra),
                 body_ran(where / side))
        if a and b:
            command, judge = same_body(where / "cpu", where / side)
            step(f"{case}: CPU = {side.upper()} to rounding", command, judge)
            # the chart needs the seconds of both runs: only from runs made in this invocation
            # (a run skipped by --only would write zero seconds over a good summary)
            if f"{case}: CPU" in ran_steps and f"{case}: {side.upper()}" in ran_steps:
                summary[case] = {be: body_summary(where / be, seconds_of[f"{case}: {be.upper()}"])
                                 for be in ("cpu", side)}
    if summary:
        out = WORK / "valve_summary.json"
        out.write_text(json.dumps({"backend": side, "gpu": GPU_NAME, "cases": summary}, separators=(",", ":")))
        print(f"      valve summary for the gallery chart: {out.relative_to(REPO) if out.is_relative_to(REPO) else out}")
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
