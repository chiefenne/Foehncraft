"""One command that checks the cavitation nuclei of step 36, stage CV7, on
this machine: the bubble equation against exact solutions, the parcels of
nuclei in a flow, the hybrid with the vapour of the two-fluid model, and
the slot orifice, where the threshold of Blake decides which nuclei grow.

    python3 tools/check/cavitation_nuclei.py

It builds foehn, runs the tests of the feature and the two example cases
and draws the pictures, one line per step: PASS or FAIL and the numbers
that matter. The whole output of a step is kept in
target/cavitation-nuclei-check/NN-step.log. The last line says whether
every step passed; the exit status is 0 only then. It writes only below
target/.

Needs Python 3 and cargo; the pictures also need `pip install matplotlib
h5py numpy`. `--profile ci` takes the build profile of the CI in place of
the release build. `--only WORDS` runs the build and then only the steps
whose name contains one of the words (separated by commas). `--quick`
leaves out the two cases and the pictures.
"""

import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.check import two_fluid_cavitation as base  # noqa: E402
from tools.check.two_fluid_cavitation import all_of, built, pictures, step, table, tests  # noqa: E402

base.WORK = base.TARGET / "cavitation-nuclei-check"
WORK = base.WORK
CASES = "examples/cases/flow/"


def out(name):
    return str(WORK / name)


def nuclei(run):
    return json.loads((WORK / run / "result.json").read_text())["solves"][0]["nuclei"]


def sorted_by_size(status, stdout, err):
    """Small nuclei pass the slot, large ones cavitate, none is lost."""
    if status not in (0, 2) or not (WORK / "inception/result.json").exists():
        raise ValueError(base.last_line(err))
    n = nuclei("inception")
    share = {round(1e6 * s["diameter"], 1): s["activated"] / max(s["released"], 1.0) for s in n["sizes"]}
    small, large = min(share), max(share)
    ok, missed = all_of(
        [
            ("the smallest pass", share[small] == 0.0),
            ("the largest cavitate", share[large] > 0.2),
            ("none lost", n["lost"] == 0.0),
        ]
    )
    first = min(d for d, s in share.items() if s > 0.0) if any(share.values()) else float("nan")
    return ok, (
        f"{n['released']:.0f} nuclei, the smallest that cavitates {first:.0f} um, "
        f"{100 * share[large]:.0f} % of those of {large:.0f} um{missed}"
    )


def hybrid(status, stdout, err):
    """Nuclei become vapour, and no nucleus is lost on the way."""
    if status not in (0, 2) or not (WORK / "hybrid/result.json").exists():
        raise ValueError(base.last_line(err))
    n = nuclei("hybrid")
    head, rows = table(WORK / "hybrid/cavitation.csv")
    vapour = max(r[head.index("vapour_volume")] for r in rows)
    ok, missed = all_of([("bubbles handed over", n["handed"] > 0.0), ("vapour", vapour > 0.0), ("none lost", n["lost"] == 0.0)])
    return ok, f"{n['handed']:.0f} bubbles became vapour, {n['returned']:.0f} came back, at most {1e9 * vapour:.2e} mm3 of vapour{missed}"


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
        f"Cavitation nuclei check (step 36, stage CV7). Logs and results: {base.shown(WORK)}/. "
        "A minute after the build with --quick, about half an hour without.\n"
    )
    if step("build foehn", ["cargo", "build"] + cargo + ["-p", "foehncraft-cli"], built):
        step("tests of the bubble equation",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-kernels", "--lib", "--", "nucleus::"], tests(7))
        step("tests of the parcels",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-particles", "--test", "nuclei"], tests(5))
        step("tests of the nuclei in a flow and of the hybrid",
             ["cargo", "test"] + cargo + ["-p", "foehncraft-flow", "--test", "flow2", "--", "nuclei::"], tests(4))
        if not quick:
            step("slot orifice, which nuclei cavitate",
                 [foehn, "flow", CASES + "cavitation_nuclei_inception.toml", "--out", out("inception")],
                 sorted_by_size, fresh=["inception"])
            step("slot orifice, from nuclei to vapour",
                 [foehn, "flow", CASES + "two_fluid_cavitation_nuclei.toml", "--out", out("hybrid")],
                 hybrid, fresh=["hybrid"])
            plot = [sys.executable, "-m", "tools.plot.nuclei"]
            names = ["nuclei_inception.png", "nuclei_hybrid.png"]
            step("pictures",
                 [plot + ["inception", out("pictures/" + names[0]), out("inception")],
                  plot + ["hybrid", out("pictures/" + names[1]), out("hybrid")]],
                 pictures(names), needs=["inception", "hybrid"])
    failed = [name for name, passed, _ in base.results if not passed]
    print()
    if failed:
        print(f"{len(failed)} OF {len(base.results)} STEPS FAILED: " + ", ".join(failed))
        print("Send the log files named above.")
        sys.exit(1)
    print(f"ALL {len(base.results)} STEPS PASSED" + (" (only the chosen steps)" if base.only or quick else ""))


if __name__ == "__main__":
    main()
