"""Baselines of a finned tube in a heated gap (stage F0 of the topology plan):
bare tube, straight fins and branched fins with the same aluminium mass, at
0.1 m/s (laminar), 1 and 2 m/s (SST), without and with radiation.

    pip install gmsh shapely numpy
    cargo build --release -p foehncraft-cli
    python3 examples/studies/finned_tube_gap.py OUT [--jobs 4] [--only WORDS] [--quick]

Every design is meshed by examples/meshes/finned_tube_gap.py and run with the
case files examples/cases/flow/finned_tube_gap*.toml: at 1 and 2 m/s a steady
run gives the start fields of the time-resolved one. Finished runs (a
flow.json in their folder) are kept; delete a folder to run it again.
`--quick` takes a few steps of every run (does everything start?).

The results are averages over the last part of a run (report.md,
results.json):

    share     heat the coolant takes up over the heat of the plate (800 W/m²)
    T_plate   temperature of the side of the plate that faces the gap
    U         conductance from the plate to the coolant, share × 800 W/m² /
              (T_plate − T_coolant). Without radiation the problem is linear
              in T, so U holds for any plate source, ambient and coolant
    dp        pressure drop of one unit
    units     the same share for every tube of a row, with inlet and outlet
    drift     heat that leaves the plate minus heat the metal takes up, over
              the heat of the plate: 0 in a settled average
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "examples/cases/flow"
MESHER = ROOT / "examples/meshes/finned_tube_gap.py"
PITCH, GAP, DEPTH, PLATE = 0.160, 0.080, 0.010, 0.008
SOURCE, LOSS, T_AMBIENT, T_COOLANT, K_PLATE = 800.0, 10.0, 300.0, 300.0, 1.0
FLOW_1 = 8.825e-4        # kg/s of the slice at 1 m/s

DESIGNS = {
    "bare": ["--fins", "bare"],
    "straight": ["--fins", "straight"],
    "branched": ["--fins", "branched"],
    "row": ["--fins", "branched", "--units", "4", "--inlet", "0.16", "--outlet", "0.32"],
    "row12": ["--fins", "branched", "--units", "12", "--inlet", "0.16", "--outlet", "0.32"],
    # two smaller tubes would share the aluminium: half of the fins on each
    "two-tubes": ["--fins", "branched", "--tubes", "2", "--area", "160"],
}
# cells of the mesh script: its defaults are those of the turbulent runs
GRIDS = {
    "sst": [],
    "laminar": ["--edge", "8e-4", "--wall", "2.5e-4", "--layers", "10", "--ratio", "1.2",
                "--band", "8e-4", "--glass-cells", "4"],
    "row": ["--size", "3.5e-3", "--edge", "9e-4", "--wall", "1.5e-4", "--layers", "12", "--glass-cells", "4"],
    "sst-fine": ["--size", "1.8e-3", "--edge", "4e-4", "--wall", "7e-5", "--layers", "21", "--ratio", "1.18"],
}
# the row in time: what finned_tube_gap_unsteady.toml has and the row's own
# case, a steady start, has not. The first unit sheds hard: 2 ms with a
# multigrid kept for 10 steps broke down after 0.14 s
IN_TIME = [
    "time.time_step=0.001", 'solver.algorithm="piso"', "solver.outer_iterations=2", "solver.amg_rebuild=5",
    "schedule=[]", 'solver.momentum.scheme="linear-upwind"', "solver.momentum.relaxation=1.0",
    "solver.momentum.tolerance=1e-3", "solver.pressure.tolerance=1e-3", "solver.turbulence.tolerance=1e-3",
    "solver.energy.tolerance=1e-7", "output.monitor_every=10", "materials.plate-glass.density=1.25",
    "materials.fin-aluminium.density=1.35", "materials.tube-copper.density=4.465",
]
EMISSIVITY = {"bright": 0.1, "dark": 0.9}   # bare aluminium; a dark coating


def radiation(eps):
    """Grey surfaces seen through clear air: glass and insulated wall 0.9."""
    return [
        'radiation.regions=["fluid"]',
        "radiation.bundles=100000",
        "radiation.interval=200",        # energy solves: every 100 time steps
        "radiation.average=4",
        "radiation.emissivity={floor=0.9}",
        "materials.plate-glass.emissivity=0.9",
        "materials.tube-copper.emissivity=0.9",
        f"materials.fin-aluminium.emissivity={eps}",
    ]


def runs():
    """name -> design, grid, case, overrides, run to start from, end (s), share averaged"""
    out = {}

    def add(name, design, grid, case, sets=(), start=None, end=None, part=0.4):
        out[name] = dict(design=design, grid=grid, case=case, sets=list(sets), start=start, end=end, part=part)

    def turbulent(name, design, grid, u, end, step=None):
        flow = [f"boundary.air_in.mass_flow={FLOW_1 * u:.6g}"]
        add(name + "-start", design, grid, "finned_tube_gap", flow)
        add(name, design, grid, "finned_tube_gap_unsteady", flow + [f"time.time_step={step or 0.002 / u:g}"],
            name + "-start", end)

    for d in ("bare", "straight", "branched"):
        add(f"{d}-0.1", d, "laminar", "finned_tube_gap_laminar", end=60.0 if d == "bare" else 40.0)
        # the air below the bare tube is hardly stirred and warms slowly
        turbulent(f"{d}-1", d, "sst", 1.0, 15.0 if d == "bare" else 5.0)
        turbulent(f"{d}-2", d, "sst", 2.0, 6.0 if d == "bare" else 2.5)
        for name, eps in EMISSIVITY.items():
            if d == "bare" and name == "bright":
                continue            # no fins to coat
            add(f"{d}-0.1-{name}", d, "laminar", "finned_tube_gap_laminar", radiation(eps), f"{d}-0.1", 85.0 if d == "bare" or name == "dark" else 60.0, 0.2)
            add(f"{d}-1-{name}", d, "sst", "finned_tube_gap_unsteady", radiation(eps), f"{d}-1", 25.0 if d == "bare" else 11.0 if name == "dark" else 7.5, 0.2)
    # the periodic unit on the mesh of the row, and the row
    turbulent("branched-1-coarse", "branched", "row", 1.0, 5.0)
    add("row-1-start", "row", "row", "finned_tube_gap_row")
    add("row-1", "row", "row", "finned_tube_gap_row", IN_TIME, "row-1-start", 1.2, 0.5)
    # the air needs many units to warm up; the steady run gives the same shares
    add("row12-1", "row12", "row", "finned_tube_gap_row", [
        f"boundary.coolant_{i}.{x}" for i in range(5, 13)
        for x in ('type="wall"', "energy.heat_transfer_coefficient=3000.0", "energy.ambient_temperature=300.0")])
    turbulent("two-tubes-1", "two-tubes", "sst", 1.0, 3.5)
    # the numerics: finer meshes, half the time step
    add("branched-0.1-fine", "branched", "sst", "finned_tube_gap_laminar", end=40.0)
    turbulent("branched-1-fine", "branched", "sst-fine", 1.0, 3.0)
    add("branched-1-step", "branched", "sst", "finned_tube_gap_unsteady", ["time.time_step=0.001"], "branched-1", 5.8, 0.1)
    return out


def table(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def mean(t, v, start):
    """Time average from `start` on and its standard error from 8 batches."""
    v = v[t > start]
    batches = [b.mean() for b in np.array_split(v, 8)]
    return v.mean(), np.std(batches, ddof=1) / np.sqrt(8)


def steady_row(folder):
    """The share of every unit at the end of a steady run."""
    solve = json.loads((folder / "flow.json").read_text(encoding="utf-8"))["solves"][0]
    heat = {b["boundary"]: b["heat_flow"] for b in solve["scalars"][0]["boundaries"]}
    n = sum(b.startswith("coolant_") for b in heat)
    units = [-heat[f"coolant_{i + 1}"] / (SOURCE * PITCH * DEPTH) for i in range(n)]
    return dict(units=units, units_error=[0.0] * n)


def evaluate(folder, spec):
    heat, force = table(folder / "heat.csv"), table(folder / "forces.csv")
    if spec["design"] == "row":
        # the share of every unit; the plate and the drift need the whole row
        start = heat["time"][-1] * (1 - spec["part"])
        units = [mean(heat["time"], heat[f"coolant_{i}_heat"], start) for i in (1, 2, 3, 4)]
        total = SOURCE * PITCH * DEPTH
        return dict(units=[-m / total for m, _ in units], units_error=[e / total for _, e in units],
                    end=heat["time"][-1], averaged_from=start)
    total = SOURCE * PITCH * DEPTH
    end = heat["time"][-1]
    start = end * (1 - spec["part"])
    plate, _ = mean(heat["time"], heat["glass_top_heat"], start)
    metal, error = mean(heat["time"], heat["coolant_heat"], start)
    plate = 1 + plate / total            # what does not leave upward
    share = -metal / total
    # the mean temperature of the plate from its own heat balance
    top = T_AMBIENT + (1 - plate) * SOURCE / LOSS
    inner = top + (1 - plate) * SOURCE * PLATE / K_PLATE - SOURCE * PLATE / (2 * K_PLATE)
    drag = sum(force[k] for k in force if k.endswith("_fx"))
    dp, dp_error = mean(force["time"], drag / (GAP * DEPTH), start)
    return dict(share=share, share_error=error / total, T_plate=inner, U=share * SOURCE / (inner - T_COOLANT),
                dp=dp, dp_error=dp_error, drift=plate - share, end=end, averaged_from=start)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", nargs="*", default=[], help="runs by name (with those they start from)")
    ap.add_argument("--foehn", type=Path, default=ROOT / "target/release/foehn")
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    out = a.out.resolve()
    todo = runs()
    if a.only:
        wanted = set()
        for n in a.only:
            while n:
                wanted.add(n)
                n = todo[n]["start"]
        todo = {n: r for n, r in todo.items() if n in wanted}

    def make_mesh(key):
        path = out / f"mesh-{key[0]}-{key[1]}.msh"
        if not path.exists():
            subprocess.run([sys.executable, str(MESHER), *DESIGNS[key[0]], *GRIDS[key[1]], "--out", str(path)],
                           check=True, stdout=subprocess.DEVNULL)
        return path

    def one(name, before):
        spec, folder = todo[name], out / name
        if before:
            before.result()
        if not (folder / "flow.json").exists():
            folder.mkdir(exist_ok=True)
            sets = [f'mesh.file="{meshes[spec["design"], spec["grid"]].result()}"', *spec["sets"]]
            if spec["end"]:
                sets.append(f"time.end_time={spec['end']}")
            if a.quick:
                sets.append("run.limits.max_steps=20" if spec["end"] else "solver.max_iterations=5")
            cmd = [str(a.foehn), "flow", str(CASES / f"{spec['case']}.toml"), "--threads", "1", "--out", str(folder)]
            for s in sets:
                cmd += ["--set", s]
            if spec["start"]:
                cmd += ["--restart", str(out / spec["start"] / "restart.h5")]
            with open(folder / "log.txt", "w", encoding="utf-8") as log:
                code = subprocess.run(cmd, stdout=log, stderr=log, check=False).returncode
            if not (folder / "flow.json").exists():
                raise RuntimeError(f"{name} failed ({code}), see {folder / 'log.txt'}")
        r = evaluate(folder, spec) if spec["end"] else steady_row(folder) if "row" in name else {}
        print(f"{name:22s}", "  ".join(f"{k} {np.round(v, 4)}" for k, v in r.items()), flush=True)
        return r

    with ThreadPoolExecutor(a.jobs) as pool, ThreadPoolExecutor(4) as mesh_pool:
        meshes = {k: mesh_pool.submit(make_mesh, k) for k in {(r["design"], r["grid"]) for r in todo.values()}}
        # runs that others start from go first, so that no worker waits for a queued one
        depth = {n: 0 if not r["start"] else 1 + (1 if todo[r["start"]]["start"] else 0) for n, r in todo.items()}
        jobs = {}
        for n in sorted(todo, key=depth.get):
            jobs[n] = pool.submit(one, n, jobs.get(todo[n]["start"]))
        results, failed = {}, []
        for n in todo:
            try:
                r = jobs[n].result()
                if r:
                    results[n] = r
            except (RuntimeError, subprocess.CalledProcessError) as e:
                failed.append(str(e))
    (out / "results.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
    lines = ["| run | share captured | plate, gap side (K) | U (W/m²K) | pressure drop of a unit (Pa) | drift |",
             "|---|---|---|---|---|---|"]
    for n, r in results.items():
        if "units" in r:
            continue
        lines.append(f"| {n} | {100 * r['share']:.1f} ± {200 * r['share_error']:.1f} % | {r['T_plate']:.1f} "
                     f"| {r['U']:.1f} | {r['dp']:.3g} ± {2 * r['dp_error']:.1g} | {100 * r['drift']:+.1f} % |")
    for n, r in results.items():
        if "units" in r:
            lines += ["", f"{n}: share captured by the units in the direction of the flow: "
                      + ", ".join(f"{100 * s:.1f} ± {200 * e:.1f} %" for s, e in zip(r["units"], r["units_error"]))]
    (out / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    for f in failed:
        print("FAIL", f)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
