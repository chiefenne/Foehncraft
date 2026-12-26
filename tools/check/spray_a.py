"""One command that runs ECN Spray A against its measurements, stage SA6
(step 28), on this machine: n-dodecane at 150 MPa into inert gas at 900 K
and 22.8 kg/m³.

    python3 tools/check/spray_a.py

It builds foehn and runs the first 40 µs of the case (about ten minutes),
one line per step: PASS or FAIL and the numbers that matter. `--long` runs
the whole injection (1.4 ms, some hours), judges the liquid length and the
vapour penetration against the measurements and draws the pictures; it
downloads the measured data from ecn.sandia.gov. The whole output of a step
is kept in target/spray-a-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas).
"""

import csv
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import all_of, built, pictures, step  # noqa: E402

base.WORK = base.TARGET / "spray-a-check"
WORK = base.WORK
CASE = "examples/cases/flow/spray_a.toml"


def out(name):
    return str(WORK / name)


def rows(name):
    with open(WORK / name / "spray.csv", encoding="utf-8") as f:
        return [{k: float(v) for k, v in r.items() if v}
                for r in csv.DictReader(line for line in f if not line.startswith("#"))]


def mean(table, key, start, end):
    values = [r[key] for r in table if start <= r["time"] <= end]
    return 1e3 * sum(values) / len(values)


def spray_run(name, steps, bands):
    """The run reached its end, its liquid book closes and the lengths (mm,
    means over a time window) lie in their bands."""

    def judge(status, stdout, err):
        base.ran(status, err)
        table = rows(name)
        last = table[-1]
        book = last["injected_kg"] - last["in_flow_kg"] - last["evaporated_kg"] - last["deposited_kg"] - last["escaped_kg"]
        checks = [
            ("steps", len(table) == steps),
            ("liquid mass book", abs(book) < 1e-9 * last["injected_kg"]),
            ("lost parcels", last["lost_parcels"] == 0),
        ]
        said = []
        for label, key, start, end, low, high in bands:
            value = mean(table, key, start, end)
            checks.append((label, low <= value <= high))
            said.append(f"{label} {value:.1f} mm ({low:g} to {high:g})")
        ok, missed = all_of(checks)
        return ok, f"{last['time'] * 1e3:.2f} ms: " + ", ".join(said) + missed

    return judge


LIQUID, VAPOUR = "spray-a.liquid_length_1_m", "spray-a.vapour_penetration_m"
# label, column, window (s), band (mm). Measured, ECN: liquid 10.0 mm by Mie
# scattering and 11.1 mm by projected liquid volume; vapour by schlieren
# 32.3 and 33.6 mm at 0.5 ms and 55.1 mm at 1.4 ms (two sets of images)
LONG = [("liquid", LIQUID, 5e-4, 1.4e-3, 9.0, 12.0),
        ("vapour at 0.5 ms", VAPOUR, 4.9e-4, 5.1e-4, 30.5, 35.5),
        ("vapour at 1.4 ms", VAPOUR, 1.39e-3, 1.4e-3, 50.0, 60.0)]


def main():
    profile = "release"
    if "--profile" in sys.argv:
        profile = sys.argv[sys.argv.index("--profile") + 1]
    if "--only" in sys.argv:
        base.only.extend(w.strip().lower() for w in sys.argv[sys.argv.index("--only") + 1].split(",") if w.strip())
    foehn = str(base.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    if WORK.exists() and not base.only:
        shutil.rmtree(WORK)
    (WORK / "pictures").mkdir(parents=True, exist_ok=True)
    print(f"ECN Spray A check (step 28, stage SA6). Logs and results: {base.shown(WORK)}/. "
          "About ten minutes after the build, some hours with --long.\n")
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        # measured at 40 µs: liquid 7.9 mm, vapour 8.2 mm; the computed spray
        # starts about 2 mm late
        step("Spray A, first 40 us", [foehn, "flow", CASE, "--end-time", "4e-5", "--out", out("short")],
             spray_run("short", 20, [("liquid", LIQUID, 3.9e-5, 4.1e-5, 5.5, 8.0),
                                     ("vapour", VAPOUR, 3.9e-5, 4.1e-5, 5.5, 8.5)]), fresh=["short"])
        if "--long" in sys.argv:
            step("Spray A, 1.4 ms", [foehn, "flow", CASE, "--out", out("long")], spray_run("long", 700, LONG),
                 fresh=["long"])
            step("pictures and measurements",
                 [sys.executable, "-m", "tools.plot.spray_a", out("pictures"), out("long"), out("measured")],
                 pictures(["spray_a.png", "spray_a_mixture.png"]), needs=["long"])
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only else ""))


if __name__ == "__main__":
    main()
