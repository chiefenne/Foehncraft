"""One command that checks the propeller of step 36, stage CV5, on this
machine: the rotating frame in the twisted cells round a blade, the start of
a two-fluid run from a steady run, and the thrust of the Potsdam propeller.

    python3 tools/check/propeller.py [--blade BLADE.stp]

It builds foehn and runs the tests of the feature, one line per step: PASS
or FAIL and the numbers that matter. With `--blade`, the CAD file of the
propeller VP1304 from the web page of SVA Potsdam (see
examples/meshes/pptc_propeller.py), it also writes the mesh, runs the
propeller without cavitation and compares its thrust with the measured one
(about 15 minutes); `--long` adds the run with cavitation and the pictures
(several hours). The whole output of a step is kept in
target/propeller-check/NN-step.log. The last line says whether every step
passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the mesh also needs `pip install gmsh numpy`, the
pictures `pip install matplotlib h5py numpy`. `--profile ci` takes the build
profile of the CI in place of the release build. `--only WORDS` runs the
build and then only the steps whose name contains one of the words
(separated by commas).
"""

import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import built, pictures, step, tests  # noqa: E402

base.WORK = base.TARGET / "propeller-check"
WORK = base.WORK
STUDY = "examples/studies/pptc_propeller/"


def out(name):
    return str(WORK / name)


def study():
    import importlib.util

    spec = importlib.util.spec_from_file_location("pptc_compare", base.REPO / STUDY / "compare.py")
    pc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pc)
    return pc


def meshed(status, stdout, err):
    base.ran(status, err)
    size = (WORK / "blade.su2").stat().st_size
    return size > 1e6, f"{size / 1e6:.0f} MB; {base.last_line(stdout)[:80]}"


def thrust(status, stdout, err):
    """K_T within 4 % of the measured one."""
    if status not in (0, 2, 3) or not (WORK / "steady/boundaries.csv").exists():
        raise ValueError(base.last_line(err))
    pc = study()
    c = pc.coefficients(out("steady"))
    off = c["KT"] / pc.KT_MEASURED - 1.0
    return abs(off) < 0.04, f"K_T {c['KT']:.4f}, measured {pc.KT_MEASURED} ({100 * off:+.1f} %), 10 K_Q {c['10KQ']:.3f}"


def cavitates(status, stdout, err):
    if status not in (0, 2, 3) or not (WORK / "cavitation/forces.csv").exists():
        raise ValueError(base.last_line(err))
    r = study().compare(out("steady"), out("cavitation"))
    note = (
        f"thrust {100 * r['change of KT']:+.1f} % by cavitation (measured {100 * r['change of KT measured']:+.1f} %), "
        f"{r['vapour per blade (cm3)']} cm3 of vapour per blade"
    )
    return r["vapour per blade (cm3)"] > 0.1 and abs(r["change of KT"]) < 0.1, note


def main():
    args = sys.argv[1:]
    profile = args[args.index("--profile") + 1] if "--profile" in args else "release"
    blade = args[args.index("--blade") + 1] if "--blade" in args else None
    if "--only" in args:
        base.only.extend(w.strip().lower() for w in args[args.index("--only") + 1].split(",") if w.strip())
    foehn = str(base.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"Propeller check (step 36, stage CV5). Logs and results: {base.shown(WORK)}/. A minute after the build without --blade.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        flow = ["cargo", "test"] + cargo + ["-p", "foehncraft-flow"]
        step("rotating frame in twisted cells", flow + ["--tests", "--", "the_relative_flux_closes"], tests(1))
        step("two-fluid run from a steady run", flow + ["--test", "flow2", "--", "a_steady_run_of_the_liquid"], tests(1))
        if blade:
            mesh = ["--set", f"mesh.file={out('blade.su2')}"]
            step("mesh of the Potsdam propeller",
                 [sys.executable, "examples/meshes/pptc_propeller.py", blade, out("blade.su2")], meshed)
            step("thrust without cavitation", [foehn, "flow", STUDY + "steady.toml", "--out", out("steady")] + mesh,
                 thrust, fresh=["steady"], needs=["blade.su2"])
        if blade and "--long" in args:
            step("propeller with cavitation",
                 [foehn, "flow", STUDY + "cavitation.toml", "--restart", out("steady/restart.h5"), "--out", out("cavitation")] + mesh,
                 cavitates, fresh=["cavitation"], needs=["steady"])
            step("pictures",
                 [[sys.executable, "-m", "tools.plot.propeller", "blades", out("pictures/blades.png"), out("cavitation"), "Potsdam propeller"],
                  [sys.executable, STUDY + "compare.py", out("steady"), out("cavitation"), "--from", "0.022", "--out", out("pictures/thrust.png")]],
                 pictures(["blades.png", "thrust.png"]), needs=["cavitation"])
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only else ""))


if __name__ == "__main__":
    main()
