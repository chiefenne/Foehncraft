"""One command that compares the subgrid closures of a large-eddy simulation
with the volume of fluid on meshes that are 2, 3, 4 and 6 times coarser than
a fine run (step 38, LM5) on this machine.

    python3 tools/check/les_vof_closures.py

It builds foehn, runs the tests of `post.aposteriori`, makes a small fine run
of the two flows (Rayleigh-Taylor mixing, turbulence around two flat
interfaces) and coarse runs with and without closures, and compares them. One
line per step: PASS or FAIL and the numbers that matter. The whole output of
a step is kept in target/les-vof-closures/NN-step.log. The last line says
whether every step passed; the exit status is 0 only then. It writes only
below target/.

The numbers are judged against exact properties (the volumes stay, a run
compared with itself gives 1) and against the filtered fine run of the same
machine, never against stored results.

Needs Python 3 and cargo; the picture needs `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI. `--only WORDS` runs
the build and then only the steps whose name contains one of the words.

    python3 tools/check/les_vof_closures.py --study [FLOW ...] [--jobs N] [--foehn PROGRAM]

makes the runs of the gallery entry instead: the fine runs of 72 cells over
the width (746 496 and 373 248 cells), the closures at every mesh ratio, and
the comparison in target/les-vof-closures/study/<flow>.json. FLOW is mixing
or turbulence (default both). About three hours on four cores. A run that is
finished is not made again, a fine run that was stopped goes on from its last
restart file. `--foehn PROGRAM` takes a finished build.
"""

import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame
from tools.check.les_vof import rows

CASES = "examples/cases/flow/"

NO_MODEL = {"les.model": "none", "les.interface.volume_fraction_flux": "none"}
NO_FLUX = {"les.interface.volume_fraction_flux": "none"}
SIMILARITY = {"les.interface.volume_fraction_flux": "scale-similarity"}
BIMODAL = {"les.interface.volume_fraction_flux": "bimodal"}

# the closures: name, the keys that differ from the case file
CLOSURES = {
    "none": NO_MODEL,
    "sigma": {"les.model": "sigma", **NO_FLUX},
    "k": NO_FLUX,
    "k+similarity": SIMILARITY,
    "k+similarity x2": {**SIMILARITY, "les.interface.flux_constant": "2.0"},
    "k+bimodal": BIMODAL,
    "k+bimodal x2": {**BIMODAL, "les.interface.flux_constant": "1.0"},
    "similarity": {"les.model": "none", **SIMILARITY},
    "k+tension": {**NO_FLUX, "les.interface.surface_tension": "scale-similarity"},
    "k+tension x4": {**NO_FLUX, "les.interface.surface_tension": "scale-similarity",
                     "les.interface.tension_constant": "4.0"},
    "k+damping": {**NO_FLUX, "les.interface.damping": "1.0"},
    "k+upwind": {**NO_FLUX, "les.interface.central_blending": "0.5"},
}
# the ones that also run on the mesh of ratio 2, which takes longer than all others together
AT_RATIO_2 = ("none", "sigma", "k", "k+similarity", "k+bimodal", "k+tension")

# the flows: case, cells per width of the box in z, end, output interval,
# time steps per output interval for the cells over the width, comparison
FLOWS = {
    "mixing": {
        "case": "les_vof_rayleigh_taylor",
        "height": 2,
        "end": 3.0,
        "every": 0.5,
        "steps": {72: 110, 36: 55, 24: 50, 18: 50, 12: 50},
        "compare": {"density": [3.0, 1.0], "periodic": ["x", "y"], "axis": "z"},
    },
    "turbulence": {
        "case": "les_vof_decaying_turbulence",
        "height": 1,
        "end": 1.2,
        "every": 0.1,
        "steps": {72: 75, 36: 38, 24: 25, 18: 19, 12: 13},
        "compare": {"density": [1.0, 1.0], "periodic": ["x", "y", "z"], "axis": "z"},
    },
}


def command(foehn, flow, out, n, keys, end, threads=None):
    """The run of `flow` with n cells over the width of the box."""
    f = FLOWS[flow]
    steps = f["steps"][n]
    sets = {
        "mesh.generate.cells": f"[{n},{n},{n * f['height']}]",
        "time.time_step": repr(f["every"] / steps),
        "time.steps": str(round(end / f["every"]) * steps),
        "output.fields_every": str(steps),
        **({"run.threads": str(threads)} if threads else {}),
        **keys,
    }
    line = [foehn, "flow", f"{CASES}{f['case']}.toml", "--out", str(out)]
    for k, v in sets.items():
        line += ["--set", f"{k}={v}"]
    return line


def comparison(flow, reference, runs, path):
    """Writes the input of `post.aposteriori`; returns its command arguments."""
    path.write_text(json.dumps({
        "reference": str(reference),
        "runs": [{"name": n, "directory": str(d)} for n, d in runs],
        **FLOWS[flow]["compare"],
    }))
    return ["call", "post.aposteriori", "--input", str(path)]


def study(foehn, flows, jobs, work):
    """The runs of the gallery entry, and their comparison."""

    def make(entry, threads):
        flow, name, out, n, keys = entry
        if (out / "result.json").is_file():
            return
        out.parent.mkdir(parents=True, exist_ok=True)
        start = time.time()
        line = command(foehn, flow, out, n, keys, FLOWS[flow]["end"], threads)
        if name == "fine":
            line += ["--set", f"run.restart_every={FLOWS[flow]['steps'][n]}"]
            if (out / "restart.h5").is_file():
                line += ["--restart", "latest"]
        with open(f"{out}.log", "a", encoding="utf-8") as log:
            done = subprocess.run(line, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=False)
        mark = "done" if done.returncode == 0 else "FAILED"
        print(f"{mark}  {flow} {n} {name}  [{time.time() - start:.0f} s]", flush=True)

    fine = [(f, "fine", work / f / "fine", 72, NO_MODEL) for f in flows]
    plan = [(f, name, work / f / f"{n}-{name.replace(' ', '-')}", n, keys)
            for n in (12, 18, 24, 36) for f in flows for name, keys in CLOSURES.items()
            if n < 36 or name in AT_RATIO_2]
    # (a small mesh keeps one core busy: several at a time, half of the cores for the fine run)
    half = max(1, jobs // 2)
    with ThreadPoolExecutor(1) as large, ThreadPoolExecutor(half) as small:
        for e in fine:
            large.submit(make, e, half)
        for e in plan:
            small.submit(make, e, 1)
    for flow in flows:
        runs = [(f"{n} {name}", out) for f, name, out, n, _ in plan if f == flow and (out / "result.json").is_file()]
        done = subprocess.run([foehn, *comparison(flow, work / flow / "fine", runs, work / flow / "input.json")],
                              cwd=REPO, capture_output=True, text=True, check=False)
        (work / f"{flow}.json").write_text(done.stdout)
        print(done.stderr.strip() or f"{frame.shown(work / flow)}.json", flush=True)


def volume(folder):
    v = rows(folder / "vof.csv")
    return abs(v[-1]["volume"] / v[0]["volume"] - 1.0)


def ran(folders):
    """The volumes of the fluids stay in every run."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        worst = max(volume(f) for f in folders)
        return worst < 1e-11, f"{len(folders)} runs, volumes change by {worst:.0e} at most"

    return judge


def report(out):
    r = json.loads(out)
    return {c["name"]: c for c in r.get("result", r)["runs"]}


def with_itself(status, out, err):
    if status != 0:
        return False, frame.last_line(out + err)
    m = report(out)["itself"]["moments"][-1]
    ok = all(abs(m[k] - 1.0) < 1e-12 for k in ("kinetic_energy_ratio", "interface_area_ratio", "field_correlation"))
    return ok and m["field_error"] == 0.0 and m["spectrum_error"] == 0.0, f"every ratio 1 at t = {m['time']:g} s"


def closer(measure, of, base, runs):
    """`runs` are nearer to the fine run at the end than `base`, by the ratio `measure`."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        last = {n: c["moments"][-1][measure] for n, c in report(out).items()}
        ok = all(abs(last[n] - 1.0) < abs(last[base] - 1.0) for n in runs)
        return ok, f"{of}, run over fine: " + ", ".join(f"{n} {v:.2f}" for n, v in last.items())

    return judge


def picture(path):
    def judge(status, out, err):
        return status == 0 and path.is_file(), frame.shown(path) if status == 0 else frame.last_line(out + err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)

    def option(name, default=None):
        return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default

    profile = option("--profile", "release")
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in option("--only").split(",") if w.strip())
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    build = ["cargo", "build", *cargo, "-p", "foehncraft-cli"]
    work = frame.WORK = frame.TARGET / "les-vof-closures"
    work.mkdir(parents=True, exist_ok=True)
    if "--study" in sys.argv:
        foehn = option("--foehn", foehn)
        if "--foehn" not in sys.argv:
            subprocess.run(build, cwd=REPO, check=True)
        flows = [f for f in FLOWS if f in sys.argv] or list(FLOWS)
        study(foehn, flows, int(option("--jobs", os.cpu_count() or 1)), work / "study")
        return
    print(f"LES with the volume of fluid, closures at larger mesh ratios (step 38, LM5). "
          f"Logs and results: {frame.shown(work)}/.\n")
    step = frame.step
    if step("build foehn", build, frame.built):
        step("tests of the comparison",
             ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "aposteriori::"], frame.tests(4))
        chosen = ("none", "k", "k+similarity", "k+bimodal")
        # (the subgrid model holds the energy of the turbulence; the flux of the volume fraction widens the mixing layer)
        judged = {"mixing": closer("layer_thickness_ratio", "thickness of the layer", "k", ("k+similarity", "k+bimodal")),
                  "turbulence": closer("kinetic_energy_ratio", "kinetic energy", "none", chosen[1:])}
        for flow, end, fine, ratios in (("mixing", 3.0, 36, (2, 3)), ("turbulence", 0.8, 36, (2, 3))):
            folder = work / flow
            if not frame.only or any(w in f"{flow}: runs" for w in frame.only):
                shutil.rmtree(folder, ignore_errors=True)
            folder.mkdir(parents=True, exist_ok=True)
            step(f"{flow}: the fine run", command(foehn, flow, folder / "fine", fine, NO_MODEL, end), ran([folder / "fine"]))
            step(f"{flow}: compared with itself",
                 [foehn, *comparison(flow, folder / "fine", [("itself", folder / "fine")], folder / "itself.json")],
                 with_itself)
            for m in ratios:
                outs = [(c, folder / f"{fine // m}-{c}") for c in chosen]
                step(f"{flow}: runs at mesh ratio {m}",
                     [command(foehn, flow, out, fine // m, CLOSURES[c], end) for c, out in outs],
                     ran([out for _, out in outs]))
                step(f"{flow}: closures at mesh ratio {m}",
                     [foehn, *comparison(flow, folder / "fine", outs, folder / f"{m}.json")], judged[flow])
        for flow, t in (("mixing", "2.5"), ("turbulence", "0.5")):
            step(f"{flow}: picture", [sys.executable, "-m", "tools.plot.les_vof", "meshes", str(work), str(work), flow, t,
                                      "none", "k", "k+bimodal"], picture(work / f"les_vof_meshes_{flow}.png"))
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(frame.results)} STEPS PASSED" + (" (only the chosen steps)" if frame.only else ""))


if __name__ == "__main__":
    main()
