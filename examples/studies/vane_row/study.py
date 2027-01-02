#!/usr/bin/env python3
"""A row of five vanes, moved and turned for even flow and for low loss.

    python3 examples/studies/vane_row/study.py drawn            # the vanes as drawn, and none
    python3 examples/studies/vane_row/study.py search           # all strategies and targets
    python3 examples/studies/vane_row/study.py wide             # goes on with wider bounds
    python3 examples/studies/vane_row/study.py each             # every vane free, from the rows on
    python3 examples/studies/vane_row/study.py fine NAME ...    # designs on a wall-resolving mesh
    python3 examples/studies/vane_row/study.py time NAME ...    # designs run with `drawn`, in time
    python3 examples/studies/vane_row/study.py settle NAME ...  # steady again from there: one flow or two

Every design is a section file with the vanes moved (`vanes.py`), meshed
anew by KoflCraft (`kofl mesh`) and run by FoehnCraft; `study.propose` says
which designs come next. Two targets, both smaller is better:

- `unevenness`: the root mean square of v/v_mean - 1 over 40 points of the
  entry plane of the porous layer (0: the same flow everywhere);
- `loss`: the loss of total pressure from the inlet to that plane in Pa,
  both averaged by the mass flow.

The wakes of stalled vanes swing in a steady run and never settle. Both
targets are therefore averages over the iterations 400 to 800, and the swing
is reported beside them. A design fails when its vanes do not fit (no run is
spent) or when the averages themselves still drift.

All runs go to `runs.jsonl`; a study that stops goes on from there, and the
strategies share the runs they have in common (the first designs).

Programs: `kofl` and `foehn` on the PATH, or KOFL and FOEHN.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))

from vanes import DRAWN, EACH, ROOM, ROW, as_each, each, gaps, place, row

CASE = ROOT / "examples/cases/flow/vane_channel.toml"
SECTION = json.loads((HERE / "channel.section.json").read_text())
KOFL = os.environ.get("KOFL", "kofl")
FOEHN = os.environ.get("FOEHN", str(ROOT / "target/release/foehn"))
DENSITY = 1.204
#: the averages start at this iteration; the scheme changes at 201
FROM = 400
#: largest difference of the unevenness between the two halves of the
#: averaging for a design that counts
DRIFT = 0.1
#: the bounds of `wide`, where the most even designs of the searches pointed to
WIDE = {"turn": {"min": -90.0, "max": 0.0}, "fan": {"min": -20.0, "max": 20.0}}
STRATEGIES = ("sampling", "genetic", "bayesian")
TARGETS = {"even": ["unevenness"], "loss": ["loss"], "both": ["unevenness", "loss"]}


def table(path: Path) -> list[dict]:
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    return list(csv.DictReader(lines, skipinitialspace=True))


def inlet_head() -> float:
    """Dynamic pressure of the inlet profile, averaged by the mass flow."""
    r = table(ROOT / "examples/cases/flow/vane_channel_inlet.csv")
    y, u = [float(a["y"]) for a in r], [float(a["u_n"]) for a in r]
    mass = power = 0.0
    for i in range(1, len(y)):
        h = (y[i] - y[i - 1]) / 2
        mass += h * (u[i] + u[i - 1])
        power += h * (u[i] ** 3 + u[i - 1] ** 3)
    return 0.5 * DENSITY * power / mass


def unevenness(v: list[float]) -> float:
    mean = sum(v) / len(v)
    return (sum((w / mean - 1) ** 2 for w in v) / len(v)) ** 0.5


def measure(out: Path, start: int = FROM) -> dict:
    """The two targets from the averages over the iterations from `start` on.

    `swing` is the standard deviation of the unevenness over these
    iterations, `drift` how far the averages of their two halves lie apart.
    """
    rows = [r for line in (out / "run.jsonl").open() if '"table_row"' in line for r in [json.loads(line)]]
    rows = [r["values"] for r in rows if r["table"] == "iteration" and r["index"] >= start]
    n = sum(k.startswith("probe.") and k.endswith("pressure") for k in rows[0])

    def strips(field):
        return [[r[f"probe.p{i:02d}.{field}"] for i in range(n)] for r in rows]

    def mean(table):
        return [sum(c) / len(c) for c in zip(*table)]

    u, p = strips("velocity_x"), strips("pressure")
    down = [[-w for w in r] for r in strips("velocity_y")]
    power = [[(c + 0.5 * DENSITY * (a * a + b * b)) * b for a, b, c in zip(*r)] for r in zip(u, down, p)]
    profile = mean(down)
    share = [w / (sum(profile) / n) for w in profile]
    each = [unevenness(r) for r in down]
    half = len(rows) // 2
    inlet = [float(r["inlet_pressure"]) for r in table(out / "monitors.csv") if int(r["iteration"]) >= start]
    inlet = sum(inlet) / len(inlet)
    return {
        "unevenness": unevenness(profile),
        "loss": inlet + inlet_head() - sum(mean(power)) / sum(profile),
        "static_rise": sum(mean(p)) / n - inlet,
        "peak": max(share),
        "back_flow": sum(s < 0 for s in share) / n,
        "within_15_percent": sum(abs(s - 1) < 0.15 for s in share) / n,
        "swing": (sum((e - sum(each) / len(each)) ** 2 for e in each) / len(each)) ** 0.5,
        "drift": abs(unevenness(mean(down[:half])) - unevenness(mean(down[half:]))),
        "share": [round(s, 4) for s in share],
    }


def in_time(out: Path, end: float, threads: int) -> dict:
    """A kept design of `drawn` run on in time; the targets over the last 0.25 s."""
    text = (out / "case.toml").read_text()
    text = text[: text.index("[solver]")] + f"""[solver]
log_every = 500
[solver.momentum]
scheme = "linear-upwind"

[time]
scheme = "bdf2"
time_step = 1e-4
end_time = {end}
adaptive = true
max_cfl = 2.0

[run]
restart = "{out / "flow/restart.h5"}"

""" + text[text.index("[output]") : text.index("# the flow through the entry plane")]
    case = out / "time.toml"
    case.write_text(text)
    subprocess.run([FOEHN, "--quiet", "flow", str(case), "--out", str(out / "time"), "--threads", str(threads)], check=False)
    rows = [r for r in table(out / "time/probes.csv") if float(r["time"]) > end - 0.25]
    inlet = [float(r["inlet_pressure"]) for r in table(out / "time/monitors.csv") if float(r["time"]) > end - 0.25]
    n = sum(k.endswith("_p") for k in rows[0])
    mass, power = [0.0] * n, 0.0
    for r in rows:
        for i in range(n):
            u, v, p = (float(r[f"p{i:02d}_{k}"]) for k in "uvp")
            mass[i] -= v
            power -= (p + 0.5 * DENSITY * (u * u + v * v)) * v
    share = [m * n / sum(mass) for m in mass]
    each_row = [unevenness([-float(r[f"p{i:02d}_v"]) for i in range(n)]) for r in rows]
    return {
        "unevenness": unevenness(mass),
        "loss": sum(inlet) / len(inlet) + inlet_head() - power / sum(mass),
        "peak": max(share),
        "back_flow": sum(s < 0 for s in share) / n,
        "within_15_percent": sum(abs(s - 1) < 0.15 for s in share) / n,
        "swing": max(each_row) - min(each_row),
        "share": [round(s, 4) for s in share],
    }


def settle(out: Path) -> dict:
    """The steady run of a design started from the end of its run in time.

    Where it stays there and its residuals fall, the flow in time is a steady
    solution; where the quick run gave another flow, the design has two.
    """
    mesh, text = out / "mesh/foehncraft.vtkhdf", (out / "case.toml").read_text()
    shutil.rmtree(out / "same", ignore_errors=True)
    subprocess.run([KOFL, "motion", "transfer", str(mesh), str(mesh), str(out / "same")], capture_output=True, check=True)
    text = text[: text.index("[[schedule]]")] + text[text.index("[output]") :]
    text = text.replace('scheme = "upwind"', 'scheme = "linear-upwind"').replace("potential_flow = true\n", "")
    text = text.replace("max_iterations = 800", "max_iterations = 1600")
    text = text.replace("[boundary.inlet]", f"""[initial.from]
mesh = "{mesh}"
fields = "{out / "time/fields.vtkhdf"}"
transfer = "{out / "same/transfer.h5"}"

[boundary.inlet]""", 1)
    (out / "settle.toml").write_text(text)
    subprocess.run([FOEHN, "--quiet", "flow", str(out / "settle.toml"), "--out", str(out / "settle"), "--threads", "1"], check=False)
    return measure(out / "settle", 1000)


def around(best: dict) -> list[dict]:
    """The bounds of `EACH` narrowed around a design.

    Fifteen numbers are too many for a kriging model of the whole box: nearly
    every place it has not seen is one where the vanes touch.
    """
    reach = {"x": 0.015, "y": 0.025, "turn": 25.0}
    box = []
    for b in EACH:
        middle, half = best[b["name"]], reach[b["name"].split("_")[0]]
        box.append({"name": b["name"], "min": max(b["min"], middle - half), "max": min(b["max"], middle + half)})
    return box


def designed(d: dict) -> dict:
    return place(SECTION, each(d) if "x_1" in d else row(d))


def without_vanes() -> dict:
    s = json.loads(json.dumps(SECTION))
    s["loops"] = s["loops"][:1]
    s["boundaries"] = s["boundaries"][:3]
    s["regions"][0]["loops"] = [0]
    return s


def evaluate(section: dict, out: Path, mesh: str = "mesh_search.json", sets=(), threads: int = 1, keep: bool = False, start: int = FROM) -> dict:
    """Meshes a section and runs it: the measures, or `failed` with why."""
    t0 = time.time()
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    (out / "design.section.json").write_text(json.dumps(section))
    p = subprocess.run(
        [KOFL, "mesh", str(out / "design.section.json"), str(out / "mesh"), "--settings", str(HERE / mesh)],
        capture_output=True, text=True, check=False,
    )
    if p.returncode != 0:
        return {"failed": "mesh: " + (p.stderr or p.stdout).strip()[-300:]}
    names = {b["name"] for b in section["boundaries"]}
    text = CASE.read_text()
    text = text.replace("../../meshes/vane_channel.vtkhdf", str((out / "mesh/foehncraft.vtkhdf").resolve()))
    text = text.replace('"vane_channel_inlet.csv"', f'"{CASE.parent / "vane_channel_inlet.csv"}"')
    text = text.replace("solver.tolerance = 6e-3", "solver.tolerance = 1e-6")
    for i in range(1, 6):
        if f"vane_{i}" not in names:
            text = text.replace(f'[boundary.vane_{i}]\ntype = "wall"\n', "")
    case = out / "case.toml"
    case.write_text(text)
    for s in sets:
        key, value = s.split("=", 1)
        text = replaced(text, key, value)
    case.write_text(text)
    p = subprocess.run(
        [FOEHN, "--quiet", "flow", str(case), "--out", str(out / "flow"), "--threads", str(threads)],
        capture_output=True, text=True, check=False,
    )
    # exit 2: the residuals are above the tolerance
    if p.returncode not in (0, 2):
        return {"failed": "flow: " + (p.stderr or p.stdout).strip()[-300:]}
    m = measure(out / "flow", start)
    m["seconds"] = round(time.time() - t0, 1)
    if m["drift"] > DRIFT:
        m["failed"] = f"no steady average: the unevenness drifts by {m['drift']:.2f}"
    if not keep:
        shutil.rmtree(out)
    return m


def replaced(text: str, key: str, value: str) -> str:
    """The case text with the plain line `key = ...` changed (keys that occur once)."""
    lines = text.splitlines()
    at = [i for i, line in enumerate(lines) if line.split("=")[0].strip() == key]
    if len(at) != 1:
        raise SystemExit(f"{key}: {len(at)} lines in the case")
    lines[at[0]] = f"{key} = {value}"
    return "\n".join(lines) + "\n"


def propose(strategy: str, target: str, done: list[dict], count: int, seed: int, box: list[dict]) -> dict:
    evaluated = []
    for r in done:
        e = {"parameters": r["parameters"]}
        if "failed" not in r:
            e["objectives"] = {k: r[k] for k in ("unevenness", "loss")}
        evaluated.append(e)
    p = subprocess.run(
        [FOEHN, "--quiet", "call", "study.propose", "--input", "-"],
        input=json.dumps({
            "strategy": strategy, "parameters": box, "objectives": TARGETS[target],
            "evaluated": evaluated, "count": count, "seed": seed,
        }),
        capture_output=True, text=True, check=False,
    )
    r = json.loads(p.stdout)
    if r["status"] != "finished":
        raise SystemExit(json.dumps(r["diagnostics"]))
    return r["result"]


class Runs:
    """Every design run so far, by its numbers, on disk."""

    def __init__(self, path: Path):
        self.path = path
        self.known = {}
        if path.exists():
            for line in path.read_text().splitlines():
                r = json.loads(line)
                self.known[self.key(r["parameters"])] = r

    @staticmethod
    def key(d: dict) -> str:
        return json.dumps({k: round(v, 9) for k, v in sorted(d.items())})

    def add(self, d: dict, r: dict) -> dict:
        r = {"parameters": d, **r}
        self.known[self.key(d)] = r
        with self.path.open("a") as f:
            f.write(json.dumps(r) + "\n")
        return r


def search(root: Path, strategy: str, target: str, budget: int, jobs: int, seed: int, runs: Runs, box=ROW, known=(), name="", poses=row) -> list[dict]:
    """One search: `budget` flow runs, `jobs` at once. The list of its designs in order.

    `known` are designs the strategy knows beforehand; they cost nothing here.
    """
    name = name or f"{strategy}-{target}"
    done: list[dict] = []
    spent = 0
    while spent < budget:
        todo = propose(strategy, target, [*known, *done], min(jobs, budget - spent), seed, box)["designs"]

        def one(item):
            i, d = item
            old = runs.known.get(runs.key(d))
            if old:
                return d, old, True
            s = place(SECTION, poses(d))
            if min(gaps(s)) < ROOM:
                return d, {"failed": "the vanes do not fit", "no_run": True}, False
            return d, evaluate(s, root / "work" / f"{name}-{i}"), False

        with ThreadPoolExecutor(jobs) as ex:
            for d, r, old in ex.map(one, enumerate(todo)):
                r = r if old else runs.add(d, r)
                done.append(r)
                spent += "no_run" not in r
        good = [r for r in done if "failed" not in r]
        if good:
            print(
                f"{name:14s} {spent:3d} of {budget} runs, {len(done) - len(good)} failed, best: "
                f"unevenness {min(r['unevenness'] for r in good):.3f}, loss {min(r['loss'] for r in good):.1f} Pa",
                flush=True,
            )
    (root / f"{name}.json").write_text(json.dumps(done, indent=1))
    return done


def main() -> int:
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("what", choices=["drawn", "search", "wide", "each", "fine", "time", "settle"])
    a.add_argument("names", nargs="*", help="drawn, none, or NAME=JSON of the five numbers; time, settle: names run before with `drawn`, `time`")
    a.add_argument("--out", type=Path, default=ROOT / "output/vane_row")
    a.add_argument("--budget", type=int, default=40, help="flow runs per search")
    a.add_argument("--jobs", type=int, default=4, help="runs at once, one thread each")
    a.add_argument("--end", type=float, default=1.2, help="time: simulated seconds")
    a.add_argument("--seed", type=int, default=1)
    a.add_argument("--strategy", action="append", choices=STRATEGIES)
    a.add_argument("--target", action="append", choices=list(TARGETS))
    o = a.parse_args()
    o.out = o.out.resolve()
    o.out.mkdir(parents=True, exist_ok=True)
    if o.what == "search":
        runs = Runs(o.out / "runs.jsonl")
        for s in o.strategy or STRATEGIES:
            # the sampling does not look at the results: one set for all targets
            for t in ["both"] if s == "sampling" else o.target or TARGETS:
                search(o.out, s, t, o.budget, o.jobs, o.seed, runs)
        return 0
    if o.what == "wide":
        # every design of the searches is known; the turn may go on to 90 degrees
        runs = Runs(o.out / "runs.jsonl")
        box = [{**p, **WIDE.get(p["name"], {})} for p in ROW]
        inside = [r for r in runs.known.values() if all(b["min"] <= r["parameters"][b["name"]] <= b["max"] for b in box)]
        for t in o.target or ["even"]:
            search(o.out, "bayesian", t, o.budget, o.jobs, o.seed, runs, box, inside, f"wide-{t}")
        return 0
    if o.what == "each":
        # every vane free, starting from the rows
        runs = Runs(o.out / "runs_each.jsonl")
        rows = [{**r, "parameters": as_each(r["parameters"])} for r in Runs(o.out / "runs.jsonl").known.values()]
        best = min((r for r in rows if "failed" not in r), key=lambda r: r["unevenness"])["parameters"]
        for s in o.strategy or STRATEGIES[1:]:
            box = EACH if s == "genetic" else around(best)
            inside = [r for r in rows if all(b["min"] <= r["parameters"][b["name"]] <= b["max"] for b in box)]
            print(f"{s}: {len(inside)} of {len(rows)} rows lie inside the bounds", flush=True)
            for t in o.target or ["both"]:
                search(o.out, s, t, o.budget, o.jobs, o.seed, runs, box, inside, f"each-{s}-{t}", each)
        return 0
    if o.what == "settle":
        with ThreadPoolExecutor(o.jobs) as ex:
            for name, m in zip(o.names, ex.map(lambda n: settle(o.out / n), o.names)):
                print(name, {k: v for k, v in m.items() if k != "share"}, flush=True)
        return 0
    if o.what == "time":
        with ThreadPoolExecutor(o.jobs) as ex:
            for name, m in zip(o.names, ex.map(lambda n: in_time(o.out / n, o.end, 1), o.names)):
                (o.out / f"{name}-time.json").write_text(json.dumps(m, indent=1))
                print(name, {k: v for k, v in m.items() if k != "share"}, flush=True)
        return 0
    fine = o.what == "fine"
    sets = ["wall_treatment=\"low-re\"", "max_iterations=2000", "vtkhdf=true"] if fine else ["vtkhdf=true"]
    mesh = "mesh_fine.json" if fine else "mesh_search.json"
    designs = {}
    for n in o.names or ["drawn", "none"]:
        name, _, numbers = n.partition("=")
        designs[name] = without_vanes() if name == "none" else designed(json.loads(numbers) if numbers else DRAWN)

    def run(item):
        name, s = item
        return name, evaluate(s, o.out / (name + "-fine" * fine), mesh, sets, keep=True, start=1000 if fine else FROM)

    with ThreadPoolExecutor(o.jobs) as ex:
        for name, m in ex.map(run, designs.items()):
            (o.out / f"{name}{'-fine' * fine}.json").write_text(json.dumps(m, indent=1))
            print(name, {k: round(v, 4) if isinstance(v, float) else v for k, v in m.items() if k != "share"}, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
