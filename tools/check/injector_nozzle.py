"""One command that checks the injector nozzle of step 36, stage CV4, on
this machine: a cavitating run through the hole writes its flow
coefficients into `nozzle.json`, the injector of a spray reads them, and
the throttle of Winklhofer and the ECN nozzles Spray C and Spray A stand
against their measurements (checks V10 to V12).

    python3 tools/check/injector_nozzle.py

It builds foehn, runs the tests of the feature, writes the three meshes
again and compares them with those of the repository, runs the throttle at
a choked pressure drop (70 bar), hands a nozzle file over to a spray and
draws the pictures, one line per step: PASS or FAIL and the numbers that
matter. The whole output of a step is kept in
target/injector-nozzle-check/NN-step.log. The last line says whether every
step passed; the exit status is 0 only then. It writes only below target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). `--quick`
leaves out the runs of the nozzles and the pictures (the hand-over runs
with the nozzle file of the repository). `--long` adds the throttle at the
other pressure drops, Spray C and Spray A.
"""

import json
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import all_of, built, pictures, step, tests  # noqa: E402

base.WORK = base.TARGET / "injector-nozzle-check"
WORK = base.WORK
CASES = "examples/cases/flow/"
MESHES = {"winklhofer": "winklhofer_throttle.su2", "spray-c": "injector_spray_c.su2", "spray-a": "injector_spray_a.su2"}
STUDY = "examples/studies/injector_nozzles/compare.py"
DROPS = (20, 45, 60, 80)  # bar, with --long; 70 bar always


def out(name):
    return str(WORK / name)


def hole(run):
    return json.loads((WORK / run / "nozzle.json").read_text())["nozzles"][0]


def same_mesh(preset):
    """The script writes the mesh of the repository again: the same cells and points."""

    def numbers(path):
        lines = [x for x in Path(path).read_text().splitlines() if x.strip()]
        return [x if not re.match(r"^[-\d]", x) else [float(v) for v in x.split()] for x in lines]

    def judge(status, stdout, err):
        base.ran(status, err)
        a, b = numbers(WORK / f"{preset}.su2"), numbers(base.REPO / "examples/meshes" / MESHES[preset])
        same = len(a) == len(b) and all(
            x == y if isinstance(x, str) or isinstance(y, str) else len(x) == len(y) and max(abs(p - q) for p, q in zip(x, y)) < 1e-9
            for x, y in zip(a, b)
        )
        return same, stdout.strip().splitlines()[-1][:90] + ("" if same else "; NOT the mesh of the repository")

    return judge


def nozzle_run(name, checks):
    """A nozzle run; `checks(record)` gives (note, [(name, condition)])."""

    def judge(status, stdout, err):
        base.ran(status, err)
        note, tried = checks(hole(name))
        ok, missed = all_of(tried)
        return ok, note + missed

    return judge


def measured_throttle(band):
    """The mass flow of the throttle within `band` of the measured points."""

    def checks(r):
        import importlib.util

        spec = importlib.util.spec_from_file_location("nozzle_compare", base.REPO / STUDY)
        nc = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(nc)
        dp = (r["upstream_pressure"] - r["downstream_pressure"]) / 1e5
        ref = nc.at(dp, *nc.throttle_points())
        m = 1e3 * r["mass_flow"]
        e = m / ref - 1.0
        note = f"{dp:.1f} bar: {m:.3f} g/s, measured {ref:.3f} ({100 * e:+.1f} %), C_d {r['discharge_coefficient']:.3f}, C_a {r['area_contraction']:.3f}"
        return note, [("mass flow", abs(e) < band)]

    return checks


def spray_c(r):
    m = 1e3 * r["mass_flow"]
    note = f"{m:.2f} g/s (measured 10.1), C_d {r['discharge_coefficient']:.3f}, C_a {r['area_contraction']:.3f}, vapour {r['vapour_fraction']:.3f}"
    return note, [("mass flow", abs(m / 10.1 - 1.0) < 0.1), ("cavitates", r["vapour_fraction"] > 0.01)]


def spray_a(r):
    note = f"C_d {r['discharge_coefficient']:.3f} (ECN 0.90), C_a {r['area_contraction']:.3f} (0.98), vapour {r['vapour_fraction']:.1e}"
    return note, [
        ("C_d", abs(r["discharge_coefficient"] - 0.90) < 0.05),
        ("C_a", abs(r["area_contraction"] - 0.98) < 0.03),
        ("no vapour", r["vapour_fraction"] < 1e-3),
    ]


def handed_over(name, record):
    """The spray took the hole of the file: the injector of the resolved
    case and the liquid injected."""

    def judge(status, stdout, err):
        base.ran(status, err)
        import tomllib

        r = record()
        case = tomllib.loads((WORK / name / "case.resolved.toml").read_text())
        i = case["spray"]["injector"][0]
        peak = max(p[1] for p in i["rate"])
        ok, missed = all_of(
            [
                ("diameter", abs(i["hole_diameter"] / r["hole_diameter"] - 1.0) < 1e-12),
                ("area contraction", abs(i["area_contraction"] / r["area_contraction"] - 1.0) < 1e-12),
                ("mass flow", abs(peak / r["mass_flow"] - 1.0) < 1e-12),
                ("turbulence", i.get("nozzle_k") == r["k"] and i.get("nozzle_epsilon") == r["epsilon"]),
            ]
        )
        return ok, (
            f"hole {1e6 * i['hole_diameter']:.1f} um, C_a {i['area_contraction']:.3f}, {1e3 * peak:.2f} g/s, "
            f"exit {r['exit_velocity']:.0f} m/s from the file{missed}"
        )

    return judge


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        base.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    quick, long = "--quick" in sys.argv, "--long" in sys.argv
    foehn = str(base.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(
        f"Injector nozzle check (step 36, stage CV4). Logs and results: {base.shown(WORK)}/. "
        "A few minutes after the build with --quick, about an hour without, three hours with --long.\n"
    )

    def throttle(drop):
        p2 = 100e5 - drop * 1e5
        return [foehn, "flow", CASES + "two_fluid_cavitation_winklhofer.toml", "--out", out(f"throttle{drop}"),
                "--set", f"boundary.outlet.pressure={p2}", "--set", f"initial.pressure={p2}"]

    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the nozzle file",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-particles", "--lib", "--", "nozzle::"], tests(3))
        step("tests of the nozzle exit and the injector",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow", "--", "nozzle::"], tests(5))
        for preset in MESHES:
            step(f"mesh {preset}",
                 [sys.executable, "examples/meshes/injector_nozzle.py", out(f"{preset}.su2"), "--preset", preset],
                 same_mesh(preset))
        spray = [foehn, "flow", CASES + "spray_c_handover.toml", "--set", "time.end_time=" + ("2e-5" if quick else "4e-4")]
        shipped = json.loads((base.REPO / CASES / "spray_c_nozzle.json").read_text())["nozzles"][0]
        step("spray with the nozzle file", spray + ["--out", out("handover")], handed_over("handover", lambda: shipped),
             fresh=["handover"])
        if not quick:
            step("throttle, choked at 70 bar", throttle(70), nozzle_run("throttle70", measured_throttle(0.05)),
                 fresh=["throttle70"])
            step("spray with the nominal hole",
                 spray + ["--set", "spray.include=spray_c_nominal_injectors.toml", "--out", out("nominal")],
                 lambda status, stdout, err: (status == 0, base.last_line(stdout if status == 0 else err)),
                 fresh=["nominal"])
            plot = [sys.executable, "-m", "tools.plot.nozzle"]
            step("pictures",
                 [plot + ["fields", out("pictures/nozzle_throttle_fields.png"), out("throttle70"), "Throttle, 100 to 30 bar"],
                  plot + ["spray", out("pictures/nozzle_spray_handover.png"), out("handover"), out("nominal")]],
                 pictures(["nozzle_throttle_fields.png", "nozzle_spray_handover.png"]),
                 needs=["throttle70", "handover", "nominal"])
        if long:
            for drop in DROPS:
                step(f"throttle at {drop} bar", throttle(drop), nozzle_run(f"throttle{drop}", measured_throttle(0.08)),
                     fresh=[f"throttle{drop}"])
            step("ECN Spray C", [foehn, "flow", CASES + "two_fluid_cavitation_spray_c.toml", "--out", out("spray_c")],
                 nozzle_run("spray_c", spray_c), fresh=["spray_c"])
            step("ECN Spray A", [foehn, "flow", CASES + "two_fluid_nozzle_spray_a.toml", "--out", out("spray_a")],
                 nozzle_run("spray_a", spray_a), fresh=["spray_a"])
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only or quick else ""))


if __name__ == "__main__":
    main()
