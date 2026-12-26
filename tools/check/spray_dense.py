"""One command that checks the dense spray of Spray A, stage SA4 part 2
(step 28, D316), on this machine: the liquid takes its volume from the gas,
the parcels exchange momentum, heat and vapour with the gas over a sphere of
fixed radius, and they collide.

    python3 tools/check/spray_dense.py

It builds foehn, runs the tests of the feature and the first 20 µs of the
Spray A case, one line per step: PASS or FAIL and the numbers that matter.
The whole output of a step is kept in target/spray-dense-check/NN-step.log.
The last line says whether every step passed; the exit status is 0 only
then. It writes only below target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). `--long` adds
the mesh study of the gallery (0.1 ms on two meshes, the exchange over
the sphere and in the own cell; an hour or two in all) and draws its
pictures.
"""

import csv
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import all_of, built, pictures, step, tests  # noqa: E402

base.WORK = base.TARGET / "spray-dense-check"
WORK = base.WORK
CASE = "examples/cases/flow/spray_a_dense.toml"
# exchange in the parcel's own cell: a sphere far smaller than any cell. Such
# a run diverges at 49 to 52 us on both meshes, so it ends before
OWN = ["--set", "spray.coupling.spreading_radius=1e-7", "--set", "time.end_time=4e-5"]
FINE = ["--set", "mesh.generate.cells=[80, 28, 28]"]
# name: keys, steps
STUDY = {"sphere_coarse": ([], 200), "sphere_fine": (FINE, 200), "own_coarse": (OWN, 80), "own_fine": (OWN + FINE, 80)}


def out(name):
    return str(WORK / name)


def rows(name):
    with open(WORK / name / "spray.csv", encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def spray_run(name, steps):
    """The run reached its end, its mass book closes and the liquid took room."""

    def judge(status, stdout, err):
        base.ran(status, err)
        table = rows(name)
        last = {k: float(v) for k, v in table[-1].items() if v}
        book = last["injected_kg"] - last["in_flow_kg"] - last["evaporated_kg"] - last["deposited_kg"] - last["escaped_kg"]
        share = max(float(r["liquid_share_max"]) for r in table)
        ok, missed = all_of(
            [
                ("steps", len(table) == steps),
                ("liquid mass book", abs(book) < 1e-9 * last["injected_kg"]),
                ("room of the liquid", 0.0 < share <= 0.6),
                ("collisions", sum(float(r["collisions"]) for r in table) > 0),
                ("lost parcels", last["lost_parcels"] == 0),
            ]
        )
        ll, vp = last["spray-a.liquid_length_1_m"], last["spray-a.vapour_penetration_m"]
        return ok, f"{last['time'] * 1e6:.0f} us: liquid {1e3 * ll:.2f} mm, vapour {1e3 * vp:.2f} mm, liquid share up to {100 * share:.1f} %{missed}"

    return judge


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        base.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    long = "--long" in sys.argv
    foehn = str(base.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"Dense spray check (step 28, stage SA4 part 2). Logs and results: {base.shown(WORK)}/. "
          "A few minutes after the build, an hour or two with --long.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the exchange over a sphere",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-particles", "--test", "spreading"], tests(5))
        step("tests of the dense spray in the gas",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--", "the_liquid_pushes_its",
              "displaced_gas_needs", "the_dense_duct"], tests(4))
        step("Spray A, first 20 us", [foehn, "flow", CASE, "--set", "time.end_time=2e-5", "--out", out("short")],
             spray_run("short", 40), fresh=["short"])
        if long:
            for name, (keys, steps) in STUDY.items():
                step(f"Spray A, {name.replace('_', ' ')}", [foehn, "flow", CASE, "--out", out(name)] + keys,
                     spray_run(name, steps), fresh=[name])
            step("pictures",
                 [sys.executable, "-m", "tools.plot.spray_a_dense", out("pictures")] + [out(n) for n in STUDY],
                 pictures(["spray_a_dense.png", "spray_a_dense_gas.png"]), needs=list(STUDY))
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only else ""))


if __name__ == "__main__":
    main()
