#!/usr/bin/env python3
"""Check of periodic meshes on ranks (MPI step W10): one command, one PASS
or FAIL line per step.

    python3 tools/check/ranks_periodic.py              # build, tests, rank checks (about 4 minutes after the build)
    python3 tools/check/ranks_periodic.py --figure P   # also the channel of the gallery on three ranks, P_fields.png

It builds foehn, runs the decomposition tests of the mesh crate (periodic
hexahedra, polyhedra and tetrahedra cut into 2 to 5 parts: every periodic
face once, on the rank of its owner, partners on the same rank or in the
halo, geometry bitwise that of the whole mesh) and the rank tests of the
flow crate, and runs periodic cases on one rank and on two to four ranks
(`foehn flow --ranks N`): the wall-resolved channel of
examples/cases/flow/les_channel_ranks.toml (σ model, Runge-Kutta 3, mass
flow, statistics and spectra over the homogeneous planes), a laminar
periodic channel on perturbed hexahedra held at its mass flow, and a
periodic box of polyhedra with the σ model. A step passes when
history.csv, balance.csv, the statistics and every field file of the ranks
have the bytes of the run on one rank: the property of D93, not a stored
result. One refusal: the heat-flux mode of a periodic pair (D109), which
still runs on one rank. With `--figure PREFIX` it runs the channel to
t = 20 on three ranks and draws the rank of every cell with the streaks
at y+ ≈ 15 and a cross-section.

Every step writes its output to target/ranks-periodic-check/NN-<step>.log.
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
WORK = TARGET / "ranks-periodic-check"
FOEHN = str(TARGET / "ci" / "foehn")
FLOW = REPO / "examples" / "cases" / "flow"
CHANNEL = FLOW / "les_channel_ranks.toml"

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

POISEUILLE = """case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [2.0, 1.0, 0.1]
cells = [32, 16, 1]
perturb = 0.15

[fluid]
density = 1.0
viscosity = 0.1
operating_pressure = 100000.0

[boundary.xmin]
type = "periodic"
partner = "xmax"
mass_flow = 0.1
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[solver]
tolerance = 1e-9
max_iterations = 200

[solver.momentum]
relaxation = 0.9

[output]
vtkhdf = true
"""

POLY_BOX = """case_format = "0.7"
[mesh.generate]
type = "poly"
dimension = 3
upper = [2.0, 1.0, 1.0]
cells = [12, 8, 8]
perturb = 0.15

[fluid]
density = 1.0
viscosity = 2e-3
operating_pressure = 100000.0

[boundary.xmin]
type = "periodic"
partner = "xmax"
mass_flow = 1.0
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "periodic"
partner = "zmax"
[boundary.zmax]
type = "periodic"

[initial]
velocity = ["1.5*y*(1-y)*4 + 0.3*sin(6.283*z)*y*(1-y)", "0.1*sin(3.1416*x)*sin(6.283*z)*y*(1-y)", "0.2*cos(3.1416*x)*y*(1-y)"]

[solver]
algorithm = "piso"
outer_iterations = 4
correctors = 2
rhie_chow = "transient"

[solver.momentum]
tolerance = 1e-8
scheme = "central"
kinetic_energy_preserving = true

[les]
model = "sigma"

[time]
scheme = "crank-nicolson"
time_step = 0.02
end_time = 0.1

[output]
vtkhdf = true
"""


def write_case(name, text):
    path = WORK / f"{name}.toml"
    path.write_text(text)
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
        out = WORK / f"{re.sub('[^a-z0-9]+', '-', label.lower())}-{n}"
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
        return True, f"{len(files)} files bitwise one rank on {', '.join(notes)} ranks"

    return step(f"{label} on ranks", [sys.executable, "-c", "pass"], judge)


def refused(words):
    def judge(status, out, err):
        text = out + err
        ok = status != 0 and all(w in text for w in words)
        return ok, ("refused: " + words[-1] if ok else "not refused: " + last_line(text))

    return judge


# ---------------------------------------------------------------- picture

def figure(folder, prefix):
    import math

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from les_fields import plane, read_cells
    from matplotlib.colors import BoundaryNorm, ListedColormap

    import h5py

    wanted = ["velocity_x", "vorticity_magnitude"]
    with h5py.File(str(Path(folder) / "fields.vtkhdf"), "r") as f:
        g = f["VTKHDF"]["internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        have = list(g["CellData"].keys())
    missing = [w for w in wanted if w not in have]
    if missing:
        return False, f"fields.vtkhdf has no {', '.join(missing)}; it has {', '.join(have)}"
    cents_r, rank = read_cells(str(Path(folder) / "ranks.vtkhdf"), ["rank"])
    cents, data = read_cells(str(Path(folder) / "fields.vtkhdf"), wanted)
    n_ranks = int(rank["rank"].max()) + 1
    colours = ListedColormap(["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f"][:n_ranks])
    nu, u_tau = 3.5714285714285714e-4, 0.064
    y15 = 15 * nu / u_tau
    from matplotlib.colors import LogNorm

    fig, ax = plt.subplots(3, 1, figsize=(12, 15.2), dpi=160, constrained_layout=True, gridspec_kw={"height_ratios": [math.pi, math.pi, 2.0]})
    xr, zr, gr, _ = plane(cents_r, rank["rank"], axis=1, at=y15)
    im = ax[0].pcolormesh(xr, zr, gr, cmap=colours, norm=BoundaryNorm(np.arange(-0.5, n_ranks), n_ranks), shading="nearest")
    fig.colorbar(im, ax=ax[0], shrink=0.9, pad=0.01, ticks=range(n_ranks), label="rank")
    ax[0].set_title(f"rank of every cell on the plane y+ ≈ 15 (recursive coordinate bisection, {n_ranks} ranks; the periodic pairs x and z cross the cuts)", fontsize=10)
    xa, za, gu, _ = plane(cents, data["velocity_x"], axis=1, at=y15)
    im = ax[1].pcolormesh(xa, za, gu, cmap="RdYlBu_r", shading="gouraud")
    fig.colorbar(im, ax=ax[1], shrink=0.9, pad=0.01, label="u")
    ax[1].set_title("streamwise velocity u at y+ ≈ 15 at t = 20: near-wall streaks, computed on the ranks", fontsize=10)
    xb, yb, gw, _ = plane(cents, data["vorticity_magnitude"], axis=2, at=math.pi / 2)
    im = ax[2].pcolormesh(xb, yb, gw, cmap="inferno", shading="gouraud", norm=LogNorm(vmin=0.2, vmax=float(np.nanpercentile(gw, 99.5))))
    fig.colorbar(im, ax=ax[2], shrink=0.9, pad=0.01, label="|ω|")
    ax[2].set_title("vorticity magnitude on the plane z = π/2 (logarithmic scale)", fontsize=10)
    # the same frame for the three panels: the cell centres of the smooth maps
    for a, ylabel, ys in zip(ax, ["z", "z", "y"], [za, za, yb]):
        a.set_aspect("equal")
        a.set_ylabel(ylabel)
        a.set_xlim(xa[0], xa[-1])
        a.set_ylim(ys[0], ys[-1])
    ax[-1].set_xlabel("x")
    fig.suptitle("Periodic channel LES (Re_tau ≈ 180, σ model) on three ranks: every output file bitwise the run on one rank", fontsize=11)
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)
    return True, f"{prefix}_fields.png"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("Periodic meshes on ranks (MPI step W10)")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("decomposition tests (periodic pairs)", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-mesh", "--test", "mesh", "decompose::"], tests)
    step("flow tests on ranks", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--test", "flow", "ranks::"], tests)
    if ok:
        same_as_one_rank("LES channel, sigma, rk3", CHANNEL, [2, 3, 4], ["--end-time", "1.0", "--set", "output.statistics.start=0.5"])
        same_as_one_rank("laminar channel, mass flow", write_case("poiseuille_periodic_ranks", POISEUILLE), [2, 3])
        same_as_one_rank("polyhedra, periodic x and z, sigma", write_case("poly_periodic_ranks", POLY_BOX), [2, 3])
        # one mesh of the heated channel (its sweep over levels does not run on ranks either)
        heated = write_case("channel_heated_periodic_one_level", (FLOW / "channel_heated_periodic.toml").read_text().replace("levels = [0, 1, 2]", ""))
        step("refuses the heat-flux mode on ranks", [FOEHN, "flow", str(heated), "--quiet", "--ranks", "2", "--out", str(WORK / "heat-flux")], refused(["W10", "heat-flux"]))
    if "--figure" in sys.argv and ok:
        prefix = sys.argv[sys.argv.index("--figure") + 1]
        out = WORK / "channel-3-full"
        step("channel on three ranks to t = 20", [FOEHN, "flow", str(CHANNEL), "--quiet", "--out", str(out)], lambda s, o, e: (s == 0, "done" if s == 0 else last_line(o + e)))
        step("picture", [sys.executable, "-c", "pass"], lambda s, o, e: figure(out, prefix))
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
