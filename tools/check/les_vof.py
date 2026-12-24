"""One command that checks large-eddy simulation with the volume of fluid
(step 38, LM3) on this machine.

    python3 tools/check/les_vof.py

It builds foehn, runs the tests of the feature, stops the Rayleigh-Taylor
mixing and continues it (byte for byte as the run without a stop), runs its
first 2 s, measures the subgrid terms in it (`foehn call post.apriori`), runs
the dam break up to the first pressure peak on the box and compares it with
the measured curves, and draws its pictures. One line per step: PASS or FAIL
and the numbers that matter. The whole output of a step is kept in
target/les-vof-check/NN-step.log, the results below the same folder. The
last line says whether every step passed; the exit status is 0 only then. It
writes only below target/.

Needs Python 3 and cargo; the pictures need `pip install matplotlib h5py
numpy`. `--profile ci` takes the build profile of the CI in place of the
release build. `--only WORDS` runs the build and then only the steps whose
name contains one of the words (separated by commas). `--quick` leaves out
the dam break (about 15 minutes on four cores) and its pictures.
`--dam DIR` judges the finished run of the dam break in DIR in place of a
new one.

The numbers are judged against exact results (the volumes that must stay)
and the measured pressures of Kleefsman et al. (2005), never against stored
results.
"""

import csv
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.check import two_fluid_numerics_base as frame

CASES = "examples/cases/flow/"
MEASURED = REPO / CASES / "les_vof_dam_break_obstacle.csv"


def rows(path):
    with open(path, encoding="utf-8") as f:
        return [{k: float(v) for k, v in r.items() if v} for r in csv.DictReader(x for x in f if not x.startswith("#"))]


def same(status, out, err):
    return status == 0, frame.last_line(out + err)


def mixing(folder):
    """The volume of the heavy fluid stays, α stays in [0, 1], and the waves grow."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        v, i = rows(folder / "vof.csv"), rows(folder / "les_interface.csv")
        change = abs(v[-1]["volume"] / v[0]["volume"] - 1.0)
        low, high = min(r["alpha_min"] for r in v), max(r["alpha_max"] for r in v)
        growth = i[-1]["interface_area"] / i[0]["interface_area"]
        ok = change < 1e-11 and low >= 0.0 and high <= 1.0 and growth > 1.1
        return ok, f"volume changes by {change:.1e}, alpha in [{low:g}, {high:g}], interface area {growth:.2f} times"

    return judge


def measured_terms(status, out, err):
    """The closures against the exact subgrid terms: correlated, and better than a diffusion."""
    if status != 0:
        return False, frame.last_line(out + err)
    report = json.loads(out)
    w = report.get("result", report)["widths"][0]["volume_fraction_flux"]
    c = {k: w[k]["correlation"] for k in ("scale_similarity", "bimodal", "gradient_diffusion")}
    ok = min(c["scale_similarity"], c["bimodal"]) > max(0.5, c["gradient_diffusion"])
    return ok, "correlation of the flux: " + ", ".join(f"{k.replace('_', ' ')} {v:.2f}" for k, v in c.items())


def impact(folder):
    """The first pressure peak on the box: height within 25 %, time within 0.05 s; the water stays."""

    def judge(status, out, err):
        if status != 0:
            return False, frame.last_line(out + err)
        told, ok = [], True
        probes, exact = rows(folder / "probes.csv"), rows(MEASURED)
        # (the measured curves are means over 0.02 s: the same of the run)
        for p in ("p1", "p2"):
            peak = max((r for r in exact if r["time"] < 0.6), key=lambda r: r[p])
            smooth = []
            for r in probes:
                if r["time"] < 0.6:
                    near = [q[f"{p}_p"] for q in probes if abs(q["time"] - r["time"]) <= 0.01]
                    smooth.append((sum(near) / len(near) - 101325.0, r["time"]))
            height, time = max(smooth)
            ok &= abs(height / peak[p] - 1.0) < 0.25 and abs(time - peak["time"]) < 0.05
            told.append(f"{p} {height / 1e3:.1f} kPa at {time:.3f} s (measured {peak[p] / 1e3:.1f} at {peak['time']:.2f})")
        v = rows(folder / "vof.csv")
        change = abs(v[-1]["volume"] / v[0]["volume"] - 1.0)
        return ok and change < 1e-9, ", ".join(told) + f", volume changes by {change:.1e}"

    return judge


def drawn(path):
    def judge(status, out, err):
        size = path.stat().st_size if path.is_file() else 0
        return status == 0 and size > 10_000, f"{frame.shown(path)}, {size} bytes" if size else frame.last_line(err)

    return judge


def main():
    if "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)

    def option(name, default=None):
        return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default

    profile = option("--profile", "release")
    if "--only" in sys.argv:
        frame.only.extend(w.strip().lower() for w in option("--only").split(",") if w.strip())
    quick, finished = "--quick" in sys.argv, option("--dam")
    foehn = str(frame.TARGET / profile / "foehn")
    cargo = ["--locked", "--release"] if profile == "release" else ["--locked", "--profile", profile]
    work = frame.WORK = frame.TARGET / "les-vof-check"
    if work.exists() and not frame.only:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"LES with the volume of fluid (step 38, LM3). Logs and results: {frame.shown(work)}/.\n")
    python, step = sys.executable, frame.step
    if step("build foehn", ["cargo", "build", *cargo, "-p", "foehncraft-cli"], frame.built):
        step(
            "kernel tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-kernels", "--lib", "--", "sgs_interface::"],
            frame.tests(5),
        )
        step(
            "a-priori tests",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--lib", "--", "apriori::"],
            frame.tests(4),
        )
        step(
            "LES with two fluids: volume, momentum, k, restart, ranks",
            ["cargo", "test", *cargo, "-p", "foehncraft-flow", "--test", "flow2", "--", "les_vof::"],
            frame.tests(9),
        )
        case, coarse = f"{CASES}les_vof_rayleigh_taylor.toml", "mesh.generate.cells=[16,16,32]"
        step(
            "restart, Rayleigh-Taylor mixing",
            [python, "-m", "tools.check.restart_continues", foehn, case, "20", str(work / "restart"), "time.steps=40", coarse],
            same,
        )
        run = work / "mixing"
        step(
            "Rayleigh-Taylor mixing, the first 2 s",
            [foehn, "flow", case, "--out", str(run), "--set", "time.steps=200"],
            mixing(run),
            fresh=["mixing"],
        )
        (work / "apriori.json").write_text(
            json.dumps({"source": str(run / "fields.vtkhdf"), "widths": [2], "periodic": ["x", "y"], "viscosity": [3e-4, 3e-4]})
        )
        step(
            "the closures against the exact terms",
            [foehn, "call", "post.apriori", "--input", str(work / "apriori.json")],
            measured_terms,
            needs=["mixing"],
        )
        if finished or not quick:
            dam = Path(finished) if finished else work / "dam"
            command = [foehn, "flow", f"{CASES}les_vof_dam_break_obstacle.toml", "--out", str(dam), "--set", "time.end_time=0.6"]
            step(
                "dam break: the first impact against the experiment",
                [foehn, "--version"] if finished else command,
                impact(dam),
                fresh=[] if finished else ["dam"],
            )
            step(
                "pictures of the dam break",
                [python, "-m", "tools.plot.les_vof", "dam", str(work / "pictures"), f"LES={dam}"],
                drawn(work / "pictures" / "les_vof_dam_break.png"),
                needs=[] if finished else ["dam"],
            )
    failed = [name for name, passed, _ in frame.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(frame.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(frame.results)} STEPS PASSED" + (" (only the chosen steps)" if frame.only or quick else ""))


if __name__ == "__main__":
    main()
