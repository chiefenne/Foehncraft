"""One command for the coupled radiation on the GPU (GPU plan G5): the bundles of
every radiation call on the device of the flow, against the same run with the
bundles on the CPU threads.

    python3 tools/check/gpu_radiation.py              # a machine with an NVIDIA GPU
    python3 tools/check/gpu_radiation.py --cpu-only   # any machine: a dry run, the
                                                      # device data path on the CPU
    python3 tools/check/gpu_radiation.py --no-sizes   # without the large meshes
    python3 tools/check/gpu_radiation.py --no-tests   # without the Rust tests

On a machine with several GPUs select one by its UUID (`nvidia-smi -L`):
CUDA_VISIBLE_DEVICES=GPU-... ; the first step names the GPU it uses.

It builds the kernels (R10 check) and foehn with the `cuda` feature, runs the
tests of the feature, then runs each case of CASES, shortened, on one rank:

- `CPU`: flow and bundles on the CPU (the reference of the run time);
- `bundles on threads`: the flow on the GPU, the bundles on the CPU threads
  beside it (`radiation.device=cpu`: what a GPU run did before G5);
- `bundles on device`: flow and bundles on the GPU (`radiation.device=auto`):
  the bundles are emitted and moved on the device;
- `device, emitted on host`: the same with FOEHN_HOST_EMISSION=1, the bundles
  emitted on the host and sent as records (what a device did before it emitted
  them itself): the reference of the emission on the device
  (`--no-host-emission` leaves this run out).

and judges, case by case:

- `same bits`: the GPU runs give the same bits in every cell field, the
  same iterations and the same radiation numbers (calls, bundles, wall powers).
  The tallies of the bundles are whole numbers of quanta, so the device may not
  change one bit of the run. This is the gate of the device path;
- `calls`: the wall-clock time of the radiation calls with the bundles on the
  threads and on the device, the speed-up, the share of a call that is the
  device (launches with their copies) and the megabytes copied per call, and
  the same for the run with the bundles emitted on the host. The rest of a
  call is the host: the emitters and the sums. Printed, not gated, on meshes
  below 20 000 cells (a small mesh is all launch overhead); on the meshes of
  SIZES the calls must not be slower on the device than on the threads, nor
  slower than with the bundles emitted on the host.

The CPU run and a GPU run differ by more than rounding in these cases: one
bundle more or less of one emitter changes the sample, so the difference is of
the size of the Monte Carlo noise. It is printed, not gated.

With --cpu-only the "GPU" is the CPU: `bundles on device` runs the data path of
the GPU on the CPU threads (`radiation.device=cpu-device-path`: flat emitter
records in, integer tallies out), so `same bits` checks the path and the book
of the copies without a GPU, and no speed is judged.

The table goes to target/gpu-radiation/radiation_table.md and
radiation_summary.json (for the gallery chart, `python3 -m
tools.plot.gpu_radiation`). `--only WORDS` runs the builds and then only the
steps whose name contains one of the words (comma separated); `--profile NAME`
builds with another cargo profile (default `ci`); `--binary PATH` runs a foehn
built elsewhere instead of building one. One line per step: PASS or
FAIL with the numbers; the output of each step is kept in
target/gpu-radiation/NN-step.log. The last line says whether every step passed;
the exit status is 0 only then. It writes only below target/.
"""

import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tools.check import gpu_sweep as sweep  # noqa: E402
from tools.check.gpu_same import largest  # noqa: E402
from tools.check.gpu_selected import QUERY  # noqa: E402

TARGET = sweep.TARGET
WORK = TARGET / "gpu-radiation"
sweep.WORK = WORK


def iterations(n):
    return ["--set", f"solver.max_iterations={n}"]


def until(t):
    return ["--set", f"time.end_time={t}", "--set", "output.fields_times=[]"]


# (what the case covers, case, extra arguments)
CASES = (
    ("grey walls, periodic gap, CHT", "cht_concentric_pipes_radiation_periodic", iterations(200)),
    ("WSGG gas, CHT", "cht_flue_gas_channel_wsgg", iterations(100)),
    ("FSCK table, CHT", "cht_flue_gas_duct_fsck", iterations(60)),
    ("controlled bundles, march", "cht_honeycomb_channel_radiation", until(60.0)),
    ("walls of the mesh, no solids", "radiation_flue_gas_channel_walls", iterations(100)),
    ("local WSGG, species", "radiation_staged_channel_local_wsgg", iterations(100)),
    ("scattering fog", "fog_optics_duct", until(0.04)),
)

# meshes where the GPU is full, with the bundles of a production run
SIZES = (
    ("size: WSGG gas, 276k cells", "cht_flue_gas_channel_wsgg",
     ["--set", "mesh.generate.cells=[640,432,1]", "--set", "radiation.bundles=1000000", *iterations(30)]),
    ("size: grey gas and walls, 256k cells", "radiation_flue_gas_channel_walls",
     ["--set", "mesh.generate.cells=[640,400,1]", "--set", "radiation.bundles=1000000", *iterations(30)]),
)

rows = []
# also run every case with the bundles emitted on the host (`--no-host-emission` leaves it out)
HOST_EMISSION = "--no-host-emission" not in sys.argv


def radiation(folder):
    """The radiation summary and the iterations (or steps) of a run's last solve."""
    s = json.loads((Path(folder) / "flow.json").read_text())["solves"][-1]
    its = int((s.get("transient") or {}).get("steps") or s.get("iterations") or 0)
    return s["radiation"], its, int(s.get("cells") or 0)


def numbers(rad):
    """What a run's radiation gave, without its clocks and the book of the device."""
    return {k: v for k, v in rad.items() if k not in ("seconds", "share", "device")}


def ran(folder, want_device):
    def judge(status, out, err):
        if status not in (0, 2) or not (Path(folder) / "flow.json").is_file():
            return False, sweep.last_line(err or out)
        rad, its, cells = radiation(folder)
        dev = (rad.get("device") or {}).get("name")
        note = (f"{cells} cells, {its} iterations, {rad['calls']} calls, {rad['bundles_total']} bundles, "
                f"radiation {rad['seconds']:.2f} s ({100 * rad['share']:.0f} % of the run), "
                f"bundles on {dev or 'the CPU threads'}")
        return (dev is not None) == want_device, note + (" (a case check failed)" if status == 2 else "")

    return judge


def same_bits(model, case, a, b, host, cpu, sized, gpu):
    """`a`: bundles on the threads, `b`: on the device, `host`: on the device but emitted on the
    host (or None), all with the same flow device; `cpu`: the CPU run."""
    def judge(status, out, err):
        fa, fb = sweep.state(a), sweep.state(b)
        import numpy as np

        def other(fx):
            return [k for k in fa if k not in fx or fa[k].shape != fx[k].shape
                    or not np.array_equal(fa[k], fx[k], equal_nan=True)]

        differ = other(fb)
        ra, ia, cells = radiation(a)
        rb, ib, _ = radiation(b)
        same = not differ and ia == ib and numbers(ra) == numbers(rb)
        rh = None
        if host:
            rh, ih, _ = radiation(host)
            differ_host = other(sweep.state(host))
            if differ_host or ih != ia or numbers(rh) != numbers(ra):
                return False, ("bundles emitted on the host differ from the threads: "
                               + (f"fields {', '.join(differ_host[:4])}" if differ_host else "iterations or radiation numbers"))
        d = rb["device"]
        calls = max(rb["calls"], 1)
        row = {
            "model": model, "case": case, "cells": cells, "iterations": ib, "calls": rb["calls"],
            "bundles": rb["bundles_total"], "device": d["name"], "launches": d["launches"],
            "seconds_threads": round(ra["seconds"], 3), "seconds_device": round(rb["seconds"], 3),
            "device_seconds": round(d["seconds"], 3),
            "mb_up_per_call": round(d["bytes_up"] / 1e6 / calls, 2),
            "mb_down_per_call": round(d["bytes_down"] / 1e6 / calls, 2),
            "run_threads": round(sweep.seconds_of.get(f"{model}: bundles on threads", 0.0), 1),
            "run_device": round(sweep.seconds_of.get(f"{model}: bundles on device", 0.0), 1),
            "same_bits": same, "sized": sized,
        }
        if rh:
            row["seconds_host_emission"] = round(rh["seconds"], 3)
            row["device_seconds_host_emission"] = round(rh["device"]["seconds"], 3)
            row["mb_up_per_call_host_emission"] = round(rh["device"]["bytes_up"] / 1e6 / calls, 2)
        if cpu:
            rc, _, _ = radiation(cpu)
            row["run_cpu"] = round(sweep.seconds_of.get(f"{model}: CPU", 0.0), 1)
            row["seconds_cpu"] = round(rc["seconds"], 3)
            row["cpu_gpu_difference"], row["field"] = largest(sweep.state(cpu), fb)
        rows.append(row)
        if not same:
            what = (f"fields {', '.join(differ[:4])}" if differ else
                    f"iterations {ia} and {ib}" if ia != ib else "the radiation numbers")
            return False, f"bundles on the threads and on the device differ: {what}"
        return True, (f"{len(fa)} fields, {ib} iterations, {rb['calls']} calls and their wall powers"
                      + (", also with the bundles emitted on the host" if rh else ""))

    return [sys.executable, "-c", "pass"], judge


def calls(model, gpu, sized):
    def judge(status, out, err):
        r = rows[-1]
        speed = r["seconds_threads"] / r["seconds_device"] if r["seconds_device"] > 0 else 0.0
        share = r["device_seconds"] / r["seconds_device"] if r["seconds_device"] > 0 else 0.0
        r["speed_up_calls"] = round(speed, 2)
        r["device_share"] = round(share, 3)
        note = (f"{r['seconds_threads']:.2f} s on the threads, {r['seconds_device']:.2f} s on the device "
                f"({speed:.2f}x), device {100 * share:.0f} % of a call, "
                f"{r['mb_up_per_call']:.1f} MB up and {r['mb_down_per_call']:.1f} MB down per call")
        emitted = True
        if "seconds_host_emission" in r:
            # (the emission on the device must not cost time: 5 % for the noise of two runs)
            emitted = r["seconds_device"] <= 1.05 * r["seconds_host_emission"]
            note += (f"; emitted on the host {r['seconds_host_emission']:.2f} s "
                     f"({r['seconds_host_emission'] / max(r['seconds_device'], 1e-9):.2f}x), "
                     f"{r['mb_up_per_call_host_emission']:.1f} MB up")
        if "run_cpu" in r:
            note += f"; run {r['run_cpu']:.0f} s CPU, {r['run_threads']:.0f} s, {r['run_device']:.0f} s"
        if gpu and sized:
            return speed >= 1.0 and emitted, note
        return True, note + ("" if gpu else " (dry run: no speed judged)")

    return [sys.executable, "-c", "pass"], judge


def triple(binary, model, case, extra, side, device, sized=False):
    where = WORK / ("sizes" if sized else "cases") / case
    gpu = side != "cpu"
    cpu = None
    if gpu and sweep.step(f"{model}: CPU", sweep.flow_command(binary, case, where / "cpu", "cpu", extra),
                          ran(where / "cpu", False)):
        cpu = where / "cpu"
    a = sweep.step(f"{model}: bundles on threads",
                   sweep.flow_command(binary, case, where / "threads", side, [*extra, "--set", "radiation.device=cpu"]),
                   ran(where / "threads", False))
    b = sweep.step(f"{model}: bundles on device",
                   sweep.flow_command(binary, case, where / "device", side,
                                      [*extra, "--set", f"radiation.device={device}"]),
                   ran(where / "device", True))
    # (the reference of the emission on the device: the same run with the bundles emitted on the host)
    host = None
    if HOST_EMISSION and sweep.step(
            f"{model}: device, emitted on host",
            sweep.flow_command(binary, case, where / "host", side, [*extra, "--set", f"radiation.device={device}"]),
            ran(where / "host", True), env={"FOEHN_HOST_EMISSION": "1"}):
        host = where / "host"
    if a and b:
        command, judge = same_bits(model, case, where / "threads", where / "device", host, cpu, sized, gpu)
        if sweep.step(f"{model}: same bits", command, judge) is not None:
            command, judge = calls(model, gpu, sized)
            sweep.step(f"{model}: calls", command, judge)


def table(side):
    lines = [f"# Coupled radiation on the device ({sweep.GPU_NAME}, backend {side})", "",
             "| Case | Cells | Calls | Bundles | Calls on threads (s) | Calls on device (s) | Speed-up | "
             "Device share of a call | MB up / down per call | Emitted on host: calls (s), MB up | Same bits |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for r in rows:
        lines.append(f"| {r['model']} (`{r['case']}`) | {r['cells']} | {r['calls']} | {r['bundles']} | "
                     f"{r['seconds_threads']:.2f} | {r['seconds_device']:.2f} | {r.get('speed_up_calls', 0):.2f}x | "
                     f"{100 * r.get('device_share', 0):.0f} % | {r['mb_up_per_call']:.1f} / "
                     f"{r['mb_down_per_call']:.1f} | "
                     + (f"{r['seconds_host_emission']:.2f}, {r['mb_up_per_call_host_emission']:.1f}"
                        if "seconds_host_emission" in r else "-")
                     + f" | {'yes' if r['same_bits'] else 'NO'} |")
    return "\n".join(lines) + "\n"


def main():
    sweep.modules_or_venv()
    if "--only" in sys.argv:
        sweep.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    profile_name = sys.argv[sys.argv.index("--profile") + 1] if "--profile" in sys.argv else "ci"
    cpu_only = "--cpu-only" in sys.argv
    side = "cpu" if cpu_only else "cuda"
    device = "cpu-device-path" if cpu_only else "auto"
    feats = [] if cpu_only else ["--features", "cuda"]
    WORK.mkdir(parents=True, exist_ok=True)
    print("Coupled radiation on the GPU (G5)" + (" - dry run on the CPU" if cpu_only else ""))
    binary = TARGET / profile_name / "foehn"

    if not cpu_only:
        if not sweep.step("GPU found", QUERY, sweep.gpu_found, always=True):
            return sweep.finish(side)
        if sweep.step("PTX kernels", [sys.executable, "gpu/ptx-kernels/build.py", f"sm_{sweep.SM}"],
                      sweep.exit_ok(f"built for sm_{sweep.SM}"), always=True):
            sweep.step("R10 PTX check", [sys.executable, "-m", "tools.check.kernels"],
                       sweep.exit_ok("R10 holds"), always=True)
    sweep.step("python modules h5py, numpy", [sys.executable, "-c", "import h5py, numpy"],
               sweep.exit_ok("present"), always=True)
    given = sys.argv[sys.argv.index("--binary") + 1] if "--binary" in sys.argv else None
    if given:
        binary = Path(given).resolve()
        if not sweep.step("foehn given", [str(binary), "--version"], sweep.exit_ok(str(binary)), always=True):
            return sweep.finish(side)
    elif not sweep.step("build foehn" + ("" if cpu_only else " with cuda"),
                      ["cargo", "build", "--locked", "--profile", profile_name, "-p", "foehncraft-cli", *feats],
                      sweep.exit_ok(f"{binary.relative_to(REPO) if binary.is_relative_to(REPO) else binary}"),
                      always=True):
        return sweep.finish(side)

    if "--no-tests" not in sys.argv:
        def counted(status, out, err):
            done = [x for x in out.splitlines() if x.startswith("test result:")]
            passed = sum(int(x.split(" passed")[0].split()[-1]) for x in done)
            failed = sum(int(x.split(" failed")[0].split()[-1]) for x in done)
            return status == 0 and passed > 0, f"{passed} passed, {failed} failed"

        test = ["cargo", "test", "--locked", "--profile", profile_name]
        sweep.step("tests: a device scatters as the threads",
                   [*test, "-p", "foehncraft-radiation", "--test", "scattering"], counted)
        sweep.step("tests: coupled radiation on the device path",
                   [*test, "-p", "foehncraft-flow", "--test", "flow2", "radiation_device"], counted)
        sweep.step("tests: fog scatters on the device path",
                   [*test, "-p", "foehncraft-flow", "--test", "flow2", "fog_scatters_on_the_device_path"], counted)

    for model, case, extra in CASES:
        triple(binary, model, case, list(extra), side, device)
    if "--no-sizes" not in sys.argv:
        for model, case, extra in SIZES:
            triple(binary, model, case, list(extra), side, device, sized=True)

    if rows:
        (WORK / "radiation_summary.json").write_text(json.dumps(
            {"backend": side, "gpu": sweep.GPU_NAME, "rows": rows}, indent=1))
        (WORK / "radiation_table.md").write_text(table(side))
        print("\n" + table(side))
    return sweep.finish(side)


if __name__ == "__main__":
    sys.exit(main())
