"""One command that checks the erosion indicators of step 36, stage CV6, on
this machine: the share of a wall face against exact solid angles, the
energy books of collapsing bubbles, a restart, the mesh of the radial rig
of LEGI Grenoble, and the places where the rig erodes against the places
where the experiment found damage.

    python3 tools/check/cavitation_erosion.py

It builds foehn, runs the tests of the feature, writes the mesh again and
compares it with the one of the repository, runs the rig and draws the
pictures, one line per step: PASS or FAIL and the numbers that matter. The whole output of a step is kept in
target/cavitation-erosion-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). `--quick`
runs the rig for its first 100 steps only and leaves out the pictures.
"""

import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import all_of, built, pictures, step, table, tests  # noqa: E402

base.WORK = base.TARGET / "cavitation-erosion-check"
WORK = base.WORK
CASE = "examples/cases/flow/two_fluid_cavitation_erosion.toml"
MESH = "examples/meshes/radial_nozzle.su2"


def out(name):
    return str(WORK / name)


def study():
    import importlib.util

    spec = importlib.util.spec_from_file_location("radial_compare", base.REPO / "examples/studies/radial_nozzle/compare.py")
    rc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rc)
    return rc


def same_mesh(status, stdout, err):
    """The script writes the mesh of the repository again: the same cells and points."""
    base.ran(status, err)

    def rows(path):
        return [x.split() for x in Path(path).read_text().splitlines() if x.strip()]

    def close(a, b):
        try:
            return abs(float(a) - float(b)) < 1e-9
        except ValueError:
            return a == b

    a, b = rows(WORK / "mesh.su2"), rows(base.REPO / MESH)
    same = len(a) == len(b) and all(len(x) == len(y) and all(map(close, x, y)) for x, y in zip(a, b))
    return same, stdout.strip().splitlines()[-1][:90] + ("" if same else "; NOT the mesh of the repository")


def starts(status, stdout, err):
    base.ran(status, err)
    head, rows = table(WORK / "rig/erosion.csv")
    return len(rows) == 100, f"{len(rows)} steps, erosion.csv with {len(head)} columns"


def erodes(status, stdout, err):
    """The strongest attack within 8 mm of the deepest damage of the
    experiment (the model puts it 6 to 8 mm too close to the inlet, gallery
    entry `cavitation-erosion`) and energy books that close (status 2: the
    inlet and outlet differ by the vapour that grows, a check of the run
    that a cavitating rig does not pass at every step)."""
    if status not in (0, 2) or not (WORK / "rig/result.json").exists():
        raise ValueError(base.last_line(err))
    rc = study()
    p = rc.places(WORK / "rig", "plate")
    head, rows = table(WORK / "rig/erosion.csv")
    last = dict(zip(head, rows[-1]))
    books = last["released_energy"] + last["returned_energy"] + last["outflow_energy"] + last["held_energy"]
    ok, missed = all_of(
        [
            ("largest energy within 8 mm of the deepest damage", abs(p["peak"] - rc.PLATE[2]) <= 8.0),
            ("energy books", abs(books / last["collapse_energy"] - 1.0) < 1e-6),
        ]
    )
    return ok, (
        f"plate: largest at {p['peak']:.1f} mm, middle 80 % {p['middle'][0]:.1f} to {p['middle'][1]:.1f} mm "
        f"(measured {rc.PLATE[0]:.0f} to {rc.PLATE[1]:.0f}, deepest {rc.PLATE[2]:.0f}){missed}"
    )


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        base.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    quick = "--quick" in sys.argv
    foehn = str(base.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(
        f"Cavitation erosion check (step 36, stage CV6). Logs and results: {base.shown(WORK)}/. "
        "A few minutes after the build with --quick, about one and a half hours without.\n"
    )
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the share of a wall face",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--lib", "--", "erosion::"], tests(4))
        step("tests of the energy books",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--", "erosion", "collapse_energy"],
             tests(3))
        step("mesh of the radial rig", [sys.executable, "examples/meshes/radial_nozzle.py", out("mesh.su2")], same_mesh)
        run = [foehn, "flow", CASE, "--out", out("rig")]
        if quick:
            step("radial rig, first 100 steps", run + ["--set", "time.steps=100"], starts, fresh=["rig"])
        else:
            step("radial rig against the damage", run, erodes, fresh=["rig"])
            plot = [sys.executable, "-m", "tools.plot.erosion"]
            names = ["erosion_fields.png", "erosion_damage.png", "erosion_wall.png"]
            step("pictures",
                 [plot + ["fields", out("pictures/" + names[0]), out("rig"), "Radial rig, 31 m/s, 10.1 bar"],
                  plot + ["damage", out("pictures/" + names[1]), out("rig")],
                  plot + ["wall", out("pictures/" + names[2]), "Foehncraft=" + out("rig")]],
                 pictures(names), needs=["rig"])
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only or quick else ""))


if __name__ == "__main__":
    main()
