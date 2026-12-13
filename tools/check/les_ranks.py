#!/usr/bin/env python3
"""Check of large-eddy simulation on ranks and of the subgrid kernels on the
device (step 37, LES6): one command, one PASS or FAIL line per step.

    python3 tools/check/les_ranks.py              # build, tests, rank checks (about 3 minutes after the build)
    python3 tools/check/les_ranks.py --figure P   # also the four-rank runs of the gallery, P_fields.png and P_wall_fields.png

It builds foehn, runs the kernel tests of the entry list (every entry has
its name for the CUDA backend) and of the subgrid entries, and runs small
transient cases on one rank and on two to four ranks (`foehn flow
--ranks N`): the σ model on polyhedra, synthetic turbulence at an inlet
with the σ model (examples/cases/flow/les_inflow_box_ranks.toml), the
hybrid RANS-LES models DDES with the shear-layer-adapted length, IDDES and
shielded σ, and the wall model with TSSC, the time filter and the thermal
wall model on a box whose cuts run parallel to the walls, so that the
wall-normal columns of the wall model cross the parts. A step passes when
history.csv, balance.csv, the wall tables and every field file of the
ranks have the bytes of the run on one rank: the property of D93, not a
stored result. One refusal: a periodic mesh. With `--figure PREFIX` it
runs the box (to t = 8) and the heated channel entrance of
examples/cases/flow/les_wmles_channel_inflow_ranks.toml (to t = 12) on
four ranks and draws the rank of every cell with the velocity, vorticity,
temperature and subgrid viscosity.

Every step writes its output to target/les-ranks-check/NN-<step>.log.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "check"))

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-ranks-check"
FOEHN = str(TARGET / "ci" / "foehn")
FLOW = REPO / "examples" / "cases" / "flow"
BOX = FLOW / "les_inflow_box_ranks.toml"

results = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    number = len(results) + 1
    start = time.time()
    status, out, err, _ = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    seconds = time.time() - start
    if not passed:
        note += f" (log {log.relative_to(TARGET)})"
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<44} {note}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def tests(status, out, err):
    counts = [int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out + err)]
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out + err))
    return status == 0 and sum(counts) > 0, f"{sum(counts)} passed, {failed} failed"


# ------------------------------------------------------------- the cases

POLY = """case_format = "0.7"
[mesh.generate]
type = "poly"
dimension = 3
upper = [2.0, 1.0, 0.5]
cells = [16, 8, 6]
perturb = 0.15
[fluid]
density = 1.0
viscosity = 0.002
[initial]
velocity = ["1.0", "0.2*sin(6.283*x)*sin(3.14*y)", "0.1*cos(6.283*x)"]
{initial}
[boundary.xmin]
type = "velocity-inlet"
velocity = [1.0, 0.1, 0.0]
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [0.5, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "wall"
[solver]
algorithm = "piso"
outer_iterations = 2
[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true
{model}
[time]
scheme = "crank-nicolson"
time_step = 0.02
steps = 6
[balance]
every = 2
[output]
fields_every = 3
"""

TURB_START = "turbulence_intensity = 0.05\nviscosity_ratio = 10.0"

MODELS = {
    "sigma": ('[les]\nmodel = "sigma"', ""),
    "ddes-sla": ('[turbulence]\nmodel = "k-omega-sst"\n[turbulence.hybrid]\nmodel = "ddes"\nlength = "sla"', TURB_START),
    "iddes": ('[turbulence]\nmodel = "k-omega-sst"\n[turbulence.hybrid]\nmodel = "iddes"', TURB_START),
    "shielded-sigma": ('[turbulence]\nmodel = "k-omega-sst"\n[turbulence.hybrid]\nmodel = "shielded-sigma"', TURB_START),
}

# a column of the wall model that crosses the cuts: the box is tallest
# along the wall normal y, so the bisection cuts parallel to the walls, and
# the columns of the exchange layer 5 with TSSC reach 0.75 from the wall
# (cuts at y = 0.5, 1, 1.5 on four ranks); energy with the thermal wall
# model, a fixed wall temperature and a heat-flux wall
WALL_MODEL = """case_format = "0.7"
[mesh.generate]
type = "poly"
dimension = 3
upper = [0.6, 2.0, 0.5]
cells = [5, 16, 4]
perturb = 0.15
[fluid]
density = 1.0
viscosity = 0.0002
specific_heat = 1000.0
conductivity = 0.28
[initial]
velocity = ["1.0", "0.2*sin(10*x)*sin(3.14*y)", "0.1*cos(10*x)"]
[energy]
initial = "300 + 10*y"
[boundary.xmin]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
[boundary.xmin.energy]
temperature = 300.0
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
temperature = 320.0
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "wall"
[boundary.zmax.energy]
heat_flux = 50.0
[solver]
algorithm = "piso"
outer_iterations = 2
[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true
[les]
model = "sigma"
[les.wall_model]
exchange_layer = 5
time_filter = 0.05
tssc = true
tssc_average = 0.04
[time]
scheme = "crank-nicolson"
time_step = 0.02
steps = 8
[balance]
every = 2
[output]
fields_every = 4
"""


def wall_model_case():
    path = WORK / "wall_model_columns_cut.toml"
    path.write_text(WALL_MODEL)
    return path


def poly_case(name):
    model, initial = MODELS[name]
    path = WORK / f"poly_{name}.toml"
    path.write_text(POLY.format(model=model, initial=initial))
    return path


def output_files(folder):
    """The tables, field files and the restart file of a run (not the
    partition file of the ranks, not the logs and summaries with times)."""
    keep = (".csv", ".vtkhdf", ".h5")
    return sorted(p.name for p in Path(folder).iterdir() if p.suffix in keep and p.name != "ranks.vtkhdf")


def same_as_one_rank(label, case, ranks, extra=()):
    """Runs `case` on one rank and on each count of `ranks`; passes when
    every compared file has the bytes of one rank."""
    folders = {}

    def go(n):
        out = WORK / f"{label}-{n}"
        if out.exists():
            for p in sorted(out.rglob("*"), reverse=True):
                p.unlink() if p.is_file() else p.rmdir()
        command = [FOEHN, "flow", str(case), "--quiet", "--ranks", str(n), "--out", str(out), *extra]
        status, out_text, err, _ = run(command)
        folders[n] = out
        return status, out_text + err

    def judge(status, out, err):
        s1, t1 = go(1)
        if s1 != 0:
            return False, "one rank failed: " + last_line(t1)
        files = output_files(folders[1])
        notes = []
        for n in ranks:
            sn, tn = go(n)
            if sn != 0:
                return False, f"{n} ranks failed: " + last_line(tn)
            differ = [f for f in files if not (folders[n] / f).exists() or (folders[n] / f).read_bytes() != (folders[1] / f).read_bytes()]
            if differ:
                return False, f"{n} ranks: {', '.join(differ)} differ from one rank"
            notes.append(str(n))
        return True, f"{len(files)} files bitwise one rank on {' and '.join(notes)} ranks"

    return step(f"{label} on ranks", [sys.executable, "-c", "pass"], judge)


def refused(code, words):
    def judge(status, out, err):
        text = out + err
        ok = status != 0 and code in text and words in text
        return ok, (f"refused ({code})" if ok else "not refused: " + last_line(text))

    return judge


# ---------------------------------------------------------------- picture


def figure(folder, prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from les_fields import plane, read_cells

    import h5py

    wanted = ["speed", "vorticity_magnitude", "sgs_viscosity_ratio"]
    with h5py.File(str(Path(folder) / "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF"]["internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        have = list(g["CellData"].keys())
    missing = [w for w in wanted if w not in have]
    if missing:
        return False, f"fields.vtkhdf has no {', '.join(missing)}; it has {', '.join(have)}"
    from matplotlib.colors import BoundaryNorm, ListedColormap

    cents_r, rank = read_cells(str(Path(folder) / "ranks.vtkhdf"), ["rank"])
    cents, data = read_cells(str(Path(folder) / "fields.vtkhdf"), wanted)
    n_ranks = int(rank["rank"].max()) + 1
    colours = ListedColormap(["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f"][:n_ranks])
    fig, ax = plt.subplots(4, 1, figsize=(12, 10.6), dpi=160, constrained_layout=True)
    panels = [
        (cents_r, rank["rank"], "rank of every cell (recursive coordinate bisection)", colours, "rank"),
        (cents, data["speed"], "|u| (m/s) at t = 8, computed on four ranks", "viridis", "smooth"),
        (cents, data["vorticity_magnitude"], "|ω| (1/s)", "inferno", "smooth"),
        (cents, data["sgs_viscosity_ratio"], "ν_sgs/ν of the σ model (cell values)", "magma", "cells"),
    ]
    for a, (c, v, title, cmap, kind) in zip(ax, panels):
        xx, zz, g, _ = plane(c, v, axis=1, at=0.47)
        if kind == "rank":
            im = a.pcolormesh(xx, zz, g, cmap=cmap, norm=BoundaryNorm(np.arange(-0.5, n_ranks), n_ranks), shading="nearest")
            fig.colorbar(im, ax=a, shrink=0.9, pad=0.01, ticks=range(n_ranks))
        else:
            im = a.pcolormesh(xx, zz, g, cmap=cmap, shading="gouraud" if kind == "smooth" else "nearest")
            fig.colorbar(im, ax=a, shrink=0.9, pad=0.01)
        a.set_xlim(0.0, 4.0)
        a.set_ylim(0.0, 1.0)
        a.set_aspect("equal")
        a.set_title(title, fontsize=10)
        a.set_ylabel("z")
    ax[-1].set_xlabel("x")
    fig.suptitle("Synthetic turbulence behind an inlet, σ model, solved on four ranks: bitwise the run on one rank (plane y = 0.47)")
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)
    return True, f"{prefix}_fields.png"


def wall_figure(folder, prefix):
    """The heated channel entrance on four ranks: rank, speed, temperature
    and ν_sgs/ν in the plane z = 1 (mid-span)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from les_fields import plane, read_cells

    import h5py

    wanted = ["speed", "temperature", "sgs_viscosity_ratio"]
    with h5py.File(str(Path(folder) / "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF"]["internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        have = list(g["CellData"].keys())
    missing = [w for w in wanted if w not in have]
    if missing:
        return False, f"fields.vtkhdf has no {', '.join(missing)}; it has {', '.join(have)}"
    from matplotlib.colors import BoundaryNorm, ListedColormap

    cents_r, rank = read_cells(str(Path(folder) / "ranks.vtkhdf"), ["rank"])
    cents, data = read_cells(str(Path(folder) / "fields.vtkhdf"), wanted)
    n_ranks = int(rank["rank"].max()) + 1
    colours = ListedColormap(["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f"][:n_ranks])
    fig, ax = plt.subplots(4, 1, figsize=(12, 12.4), dpi=160, constrained_layout=True)
    panels = [
        (cents_r, rank["rank"], "rank of every cell (recursive coordinate bisection)", colours, "rank"),
        (cents, data["speed"], "|u| (m/s) at t = 12, computed on four ranks", "viridis", "smooth"),
        (cents, data["temperature"], "T (K, power scale): air at 290 K between walls at 310 K, wall flux from the exchange point", "plasma", "power"),
        (cents, data["sgs_viscosity_ratio"], "ν_sgs/ν of the σ model (cell values)", "magma", "cells"),
    ]
    for a, (c, v, title, cmap, kind) in zip(ax, panels):
        xx, yy, g, _ = plane(c, v, axis=2, at=1.0)
        if kind == "rank":
            im = a.pcolormesh(xx, yy, g, cmap=cmap, norm=BoundaryNorm(np.arange(-0.5, n_ranks), n_ranks), shading="nearest")
            fig.colorbar(im, ax=a, shrink=0.9, pad=0.01, ticks=range(n_ranks))
        elif kind == "power":
            from matplotlib.colors import PowerNorm

            lo = float(np.nanmin(g))
            im = a.pcolormesh(xx, yy, g, cmap=cmap, norm=PowerNorm(0.35, vmin=lo, vmax=float(np.nanmax(g))), shading="gouraud")
            fig.colorbar(im, ax=a, shrink=0.9, pad=0.01)
        else:
            im = a.pcolormesh(xx, yy, g, cmap=cmap, shading="gouraud" if kind == "smooth" else "nearest")
            fig.colorbar(im, ax=a, shrink=0.9, pad=0.01)
        a.set_xlim(0.0, 8.0)
        a.set_ylim(0.0, 2.0)
        a.set_aspect("equal")
        a.set_title(title, fontsize=10)
        a.set_ylabel("y")
    ax[-1].set_xlabel("x")
    fig.suptitle("Wall-modelled LES of a heated channel entrance on four ranks: bitwise the run on one rank (plane z = 1)")
    fig.savefig(f"{prefix}_wall_fields.png")
    plt.close(fig)
    return True, f"{prefix}_wall_fields.png"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("Large-eddy simulation on ranks and the subgrid kernels on the device (step 37, LES6)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("kernel entries (names, subgrid entries)", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "entry::"], tests)
    step("kernel tests of the subgrid models", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "turb::sgs"], tests)
    if ok:
        same_as_one_rank("sigma, polyhedra", poly_case("sigma"), [2, 3])
        same_as_one_rank("synthetic inflow, sigma, box", BOX, [4], ["--end-time", "1.0", "--set", "output.statistics.start=0.5"])
        same_as_one_rank("DDES, shear-layer-adapted length", poly_case("ddes-sla"), [3])
        same_as_one_rank("IDDES", poly_case("iddes"), [2])
        same_as_one_rank("shielded sigma", poly_case("shielded-sigma"), [4])
        step("refuses a periodic mesh on ranks", [FOEHN, "flow", str(FLOW / "les_taylor_green_re1600.toml"), "--quiet", "--ranks", "2", "--end-time", "0.05", "--out", str(WORK / "periodic")], refused("", "periodic boundary pairs"))
        same_as_one_rank("wall model, columns across cuts", wall_model_case(), [2, 3, 4])
    if "--figure" in sys.argv and ok:
        prefix = sys.argv[sys.argv.index("--figure") + 1]
        out = WORK / "box-4-full"
        step("box on four ranks to t = 8", [FOEHN, "flow", str(BOX), "--quiet", "--out", str(out)], lambda s, o, e: (s == 0, "done" if s == 0 else last_line(o + e)))
        step("picture", [sys.executable, "-c", "pass"], lambda s, o, e: figure(out, prefix))
        wall = WORK / "wall-channel-4-full"
        step("heated channel entrance on four ranks to t = 12", [FOEHN, "flow", str(FLOW / "les_wmles_channel_inflow_ranks.toml"), "--quiet", "--out", str(wall)], lambda s, o, e: (s == 0, "done" if s == 0 else last_line(o + e)))
        step("picture of the wall model", [sys.executable, "-c", "pass"], lambda s, o, e: wall_figure(wall, prefix))
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
