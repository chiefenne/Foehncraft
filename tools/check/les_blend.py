"""One command that checks the per-face convection blend (D174) and the
kinetic-energy-preserving convection on polyhedra (step 37) on this
machine.

    python3 tools/check/les_blend.py [--only WORDS] [--fields FOLDER PREFIX] [--figure PREFIX RUN=FOLDER ...]

It builds foehn, runs the kernel tests of the wiggle sensor and the unit
tests of the mesh-quality field, runs the inviscid 3D Taylor–Green vortex
(12³ hexahedra) with `blending = "constant"` and with the blends at
`blending_upwind = 0` (the per-face field must give the same history bit
for bit) and with the wiggle sensor at full strength (it must stay quiet on
the smooth vortex), makes the T-junction mesh with Gmsh and runs 100 steps
of the kinetic-energy-preserving LES on its 46 000 polyhedra twice: as the
solver sets it up (the Gauss pressure gradient, D174) and with
`solver.remediation = "off"` (the least-squares gradient), and prints one
line per step: PASS or FAIL and the numbers that matter. The output of each
step is kept in target/les-blend-check/. The last line says whether every
step passed; the exit status is 0 only then.

The bands follow from the energy ledger, not from stored results. The
pressure part of the numerical dissipation is the work the pressure does on
the cell velocities beyond the boundary pressure work; negative, it feeds
kinetic energy. Over steps 80 to 100 of the T-junction it must stay above
−10 % of the viscous dissipation with the Gauss gradient and is expected
below −50 % with least squares (the source that made the run diverge at
step 414).

`--only taylor,kernel` runs only the steps whose names contain one of the
comma-separated words (and the build).
`--fields FOLDER PREFIX` draws the field picture (PREFIX_fields.png) from
the output folder of the full T-junction run.
`--figure PREFIX RUN=FOLDER ...` draws the chart of gallery entry 479i
(PREFIX_energy.png) from the output folders of longer runs, for example
`least-squares=... gauss=... wiggle=... gauss-wiggle=...`.
"""

import csv
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-blend-check"
FOEHN = str(TARGET / "ci" / "foehn")
TGV = REPO / "examples" / "cases" / "flow" / "les_taylor_green_3d_kep.toml"
TJ = REPO / "examples" / "cases" / "flow" / "les_tjunction_thermal_mixing.toml"
GEO = REPO / "examples" / "meshes" / "tjunction_les.geo"
MESH = WORK / "tjunction_les.msh"

results = []


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


ONLY = sys.argv[sys.argv.index("--only") + 1].lower().split(",") if "--only" in sys.argv else None


def step(name, command, judge):
    if ONLY and name != "build foehn" and not any(w in name.lower() for w in ONLY):
        return True
    number = len(results) + 1
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError, ZeroDivisionError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<38} {note}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def tests(status, out, err):
    counts = [int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out + err)]
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out + err))
    return status == 0 and sum(counts) > 0, f"{sum(counts)} passed, {failed} failed"


def table(path):
    with open(path) as handle:
        rows = list(csv.DictReader(line for line in handle if not line.startswith("#")))
    return [{k: float(v) for k, v in r.items() if v not in (None, "")} for r in rows]


def tgv_case(name, momentum):
    text = TGV.read_text().replace("cells = [24, 24, 24]", "cells = [12, 12, 12]").replace("end_time = 2.0", "end_time = 0.5")
    text = text.replace("kinetic_energy_preserving = true", "kinetic_energy_preserving = true\n" + momentum)
    text = text.replace("[balance]\nevery = 10", "[balance]\nevery = 1")
    path = WORK / f"{name}.toml"
    path.write_text(text)
    return path


def history(name):
    # the numbers, not the header comments (they name the case)
    text = (WORK / "output" / name / "history.csv").read_text()
    return [line for line in text.splitlines() if not line.startswith("#")]


def tgv():
    runs = {
        "tgv_constant": "",
        "tgv_quality_zero": 'blending = "mesh-quality-wiggle"\nblending_upwind = 0.0',
        "tgv_wiggle_full": 'blending = "wiggle"\nblending_upwind = 1.0',
    }
    for name, momentum in runs.items():
        path = tgv_case(name, momentum)

        def judge(status, out, err, name=name):
            if status != 0:
                return False, last_line(err or out)
            k = table(WORK / "output" / name / "balance.csv")
            lost = 1.0 - k[-1]["kinetic_energy"] / k[0]["kinetic_energy"]
            if name == "tgv_constant":
                return True, f"10 steps, energy lost {100 * lost:.4f} %"
            same = history(name) == history("tgv_constant")
            if name == "tgv_quality_zero":
                return same, "history bit for bit as constant" if same else "history differs from constant"
            k0 = table(WORK / "output" / "tgv_constant" / "balance.csv")
            lost0 = 1.0 - k0[-1]["kinetic_energy"] / k0[0]["kinetic_energy"]
            extra = lost - lost0
            return abs(extra) < 1e-4 * max(lost0, 1e-12) + 1e-9, (
                f"energy lost {100 * lost:.4f} % (constant {100 * lost0:.4f} %, {extra / lost0:+.1e} of it): the sensor stays quiet"
                + (" (bit for bit)" if same else "")
            )

        step(f"Taylor–Green {name[4:].replace('_', ' ')}", [FOEHN, "flow", str(path), "--quiet", "--threads", "4"], judge)


def tjunction(name, extra, gauss):
    text = TJ.read_text().replace('file = "../../meshes/tjunction_les.msh"', f'file = "{MESH}"')
    text = text.replace("end_time = 2.5", "end_time = 0.05").replace("[output.statistics]\nstart = 1.0", "")
    text = text.replace("vtkhdf = true", "vtkhdf = false").replace('derived = ["q-criterion", "vorticity"]', "derived = []")
    text = text.replace('rhie_chow = "transient"', 'rhie_chow = "transient"\n' + extra)
    path = WORK / f"{name}.toml"
    path.write_text(text)

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rows = [r for r in table(WORK / "output" / name / "balance.csv") if r["step"] >= 80]
        p = sum(r["pressure_dissipation"] for r in rows) / len(rows)
        v = sum(r["viscous_dissipation"] for r in rows) / len(rows)
        log = (WORK / "output" / name / "flow.log").read_text()
        switched = "kinetic-energy-preserving convection (D174" in log
        ratio = p / v
        if gauss:
            ok = switched and ratio > -0.1
            note = f"Gauss gradient {'set' if switched else 'NOT set'}; pressure part {ratio:+.3f} of the viscous dissipation"
        else:
            ok = not switched and ratio < -0.5
            note = f"least squares: pressure part {ratio:+.2f} of the viscous dissipation (an energy source)"
        return ok, note

    return step(f"T-junction KEP {name[3:].replace('_', ' ')} 100 steps", [FOEHN, "flow", str(path), "--quiet", "--threads", "4"], judge)


def figure(prefix, runs):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # categorical slots 1 to 4 of the dataviz palette (validated, light)
    colours = ["#257de0", "#f47230", "#00b894", "#f2a600"]
    ink, grid = "#666666", "#e7e7e7"
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), dpi=160, constrained_layout=True)
    for (label, folder), colour in zip(runs, colours):
        # from step 5 (the start from the uniform field) to the last step
        # before a divergence (energy above three times its start)
        rows = [r for r in table(Path(folder) / "balance.csv") if r["step"] >= 5]
        rows = [r for r in rows if r["kinetic_energy"] < 3.0 * rows[0]["kinetic_energy"]]
        t = [r["time"] for r in rows]
        k = [1e3 * r["kinetic_energy"] for r in rows]
        p = [1e3 * r["pressure_dissipation"] for r in rows]
        ax[0].plot(t, k, color=colour, lw=2, label=label)
        ax[1].plot(t, p, color=colour, lw=2, label=label)
    ax[0].set_title("kinetic energy in the pipe (mJ)", fontsize=10, color="#191919")
    ax[0].set_ylim(1.7, 3.0)
    ax[1].set_title("pressure part of the numerical dissipation (mW)\nbelow zero the pressure feeds kinetic energy", fontsize=10, color="#191919")
    ax[1].set_yscale("symlog", linthresh=0.01)
    ax[1].set_ylim(-100, 1)
    ax[1].axhline(0, color=ink, lw=0.8)
    for a in ax:
        a.set_xlabel("t (s)", color=ink)
        a.grid(color=grid, lw=0.6)
        a.tick_params(colors=ink)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    ax[0].legend(frameon=False, fontsize=8, loc="upper right")
    fig.suptitle("Kinetic-energy-preserving LES on 46 000 polyhedra: which pressure gradient", fontsize=11)
    fig.savefig(f"{prefix}_energy.png")
    plt.close(fig)


def fields(folder, prefix):
    """The field picture of gallery entry 479i from the full T-junction run
    (fields.vtkhdf at its end): speed and vorticity magnitude in the plane
    z = 0, kinetic-energy-preserving convection without linear upwind."""
    import math

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    import numpy as np

    sys.path.insert(0, str(REPO / "tools" / "check"))
    from les_fields import read_cells

    c, f = read_cells(str(Path(folder) / "fields.vtkhdf"), ["velocity_x", "velocity_y", "velocity_z", "vorticity_magnitude"])
    keep = np.abs(c[:, 2]) < 0.004
    x, y = c[keep, 0], c[keep, 1]
    speed = np.sqrt(f["velocity_x"] ** 2 + f["velocity_y"] ** 2 + f["velocity_z"] ** 2)[keep]
    vort = f["vorticity_magnitude"][keep]
    tri = mtri.Triangulation(x, y)
    xm, ym = x[tri.triangles].mean(axis=1), y[tri.triangles].mean(axis=1)
    edge = np.max(np.hypot(np.diff(x[tri.triangles][:, [0, 1, 2, 0]], axis=1), np.diff(y[tri.triangles][:, [0, 1, 2, 0]], axis=1)), axis=1)
    inside = ((xm >= 0) & (xm <= 0.8) & (np.abs(ym) <= 0.05)) | ((np.abs(xm - 0.2) <= 0.025) & (ym >= 0) & (ym <= 0.25))
    tri.set_mask(~inside | (edge > 0.02))
    fig, ax = plt.subplots(2, 1, figsize=(12, 6.2), dpi=160, constrained_layout=True)
    # the walls hold the largest vorticity; the scale shows the jet
    top = float(10 * math.ceil(np.percentile(vort, 90) / 10))
    panels = (
        (speed, "speed |u| (m/s)", "viridis", np.linspace(0, 1.2, 41)),
        (vort, "vorticity magnitude |ω| (1/s)", "magma", np.linspace(0, top, 41)),
    )
    for a, (val, title, cmap, levels) in zip(ax, panels):
        im = a.tricontourf(tri, val, levels=levels, cmap=cmap, extend="max")
        a.set_aspect("equal")
        a.set_xlim(-0.01, 0.81)
        a.set_ylim(-0.055, 0.15)
        a.set_title(title, fontsize=10)
        a.set_xlabel("x (m)")
        a.set_ylabel("y (m)")
        fig.colorbar(im, ax=a, shrink=0.9, pad=0.01)
    fig.suptitle("T-junction LES with kinetic-energy-preserving convection, no linear upwind, t = 2.5 s, plane z = 0")
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("D174 per-face convection blend; kinetic-energy-preserving LES on polyhedra")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("kernel tests of the wiggle sensor", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-kernels", "--lib", "flow::blend"], tests)
    step("unit tests of the mesh-quality field", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "convection_blend"], tests)
    if ok:
        tgv()
    if shutil.which("gmsh") is None:
        results.append(("mesh by Gmsh", False))
        print("FAIL  mesh by Gmsh                           gmsh is not on the path (pip install gmsh)  [0 s]")
        ok = False
    elif not MESH.exists():
        ok = step(
            "mesh by Gmsh",
            ["gmsh", "-3", str(GEO), "-setnumber", "h", "0.005", "-format", "msh41", "-o", str(MESH)],
            lambda s, o, e: (s == 0 and MESH.exists(), f"{MESH.stat().st_size / 1e6:.1f} MB" if MESH.exists() else last_line(e or o)),
        ) and ok
    if ok:
        tjunction("tj_gauss", "", True)
        tjunction("tj_least_squares", 'remediation = "off"', False)
    if "--fields" in sys.argv:
        at = sys.argv.index("--fields")
        fields(sys.argv[at + 1], sys.argv[at + 2])
    if "--figure" in sys.argv:
        at = sys.argv.index("--figure")
        runs = [a.split("=", 1) for a in sys.argv[at + 2 :] if "=" in a]
        figure(sys.argv[at + 1], runs)
    failed = [n for n, passed in results if not passed]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
