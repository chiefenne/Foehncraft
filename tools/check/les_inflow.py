"""One command that checks the synthetic turbulence at velocity inlets of
large-eddy simulation (step 37, LES4) on this machine.

    python3 tools/check/les_inflow.py [--figure PREFIX] [--reuse]

It builds foehn, runs the unit tests of the eddies (the sampled Reynolds
stresses of both methods are the set ones), checks that
`[[synthetic_inflow]]` is refused where it does not work (LES002), runs
the box of examples/cases/flow/les_synthetic_inflow_box.toml (64 × 16 × 16
cells, t = 0 to 8, statistics from t = 4 over the planes x = const) with
the divergence-free eddies and with the synthetic-eddy method, and prints
one line per step: PASS or FAIL and the numbers that matter. The output
of each step is kept in target/les-inflow-check/. The last line says
whether every step passed; the exit status is 0 only then. `--figure
PREFIX` writes the chart (PREFIX_decay.png) and the field pictures
(PREFIX_fields.png) of the gallery entry; `--reuse` draws them from
the runs of an earlier call instead of running the boxes again.

The bands come from the set values, not from stored results: at the first
plane the rms of each velocity component within 15 % of the set 0.1 and
the mean velocity within 1 % of 1; the turbulence decays downstream (rms
of u at x > 3.5 below 0.7 of its inlet value) with no forcing behind the
inlet.
"""

import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools" / "check"))
from les_statistics import table  # noqa: E402

TARGET = Path(os.environ.get("CARGO_TARGET_DIR", REPO / "target"))
WORK = TARGET / "les-inflow-check"
FOEHN = str(TARGET / "ci" / "foehn")
CASE = REPO / "examples" / "cases" / "flow" / "les_synthetic_inflow_box.toml"
SET_RMS = 0.1
METHODS = {"divergence-free": "df", "sem": "sem"}

results = []
profiles = {}


def run(command):
    start = time.time()
    done = subprocess.run(command, cwd=WORK if command[0] == FOEHN else REPO, capture_output=True, text=True, check=False)
    return done.returncode, done.stdout, done.stderr, time.time() - start


def step(name, command, judge):
    number = len(results) + 1
    status, out, err, seconds = run(command)
    log = WORK / f"{number:02d}-{re.sub('[^a-z0-9]+', '-', name.lower()).strip('-')}.log"
    log.write_text("$ " + " ".join(command) + f"\n[exit {status}]\n--- stdout\n{out}\n--- stderr\n{err}\n")
    try:
        passed, note = judge(status, out, err)
    except (KeyError, IndexError, TypeError, ValueError, OSError) as problem:
        passed, note = False, f"unexpected output ({type(problem).__name__}: {problem})"
    results.append((name, passed))
    print(f"{'PASS' if passed else 'FAIL'}  {name:<34} {note}  [{seconds:.0f} s]", flush=True)
    return passed


def last_line(text):
    return ((text.strip().splitlines() or ["no output"])[-1])[:110]


def tests(status, out, err):
    counts = [int(n) for n in re.findall(r"test result: \w+\. (\d+) passed", out + err)]
    failed = sum(int(n) for n in re.findall(r"(\d+) failed", out + err))
    return status == 0 and sum(counts) > 0, f"{sum(counts)} passed, {failed} failed"


def refused(status, out, err):
    text = out + err
    reason = next((l.strip() for l in text.splitlines() if "LES002" in l), last_line(text))
    return status != 0 and "LES002" in text, "refused: " + reason[-80:]


def box(method):
    label = METHODS[method]

    def judge(status, out, err):
        if status != 0:
            return False, last_line(err or out)
        rows = table(WORK / "output" / label / "statistics_profile.csv")
        profiles[method] = rows
        first = rows[0]
        rms = [first[f"rms_velocity_{c}"] for c in "xyz"]
        far = [r["rms_velocity_x"] for r in rows if r["x"] > 3.5]
        decay = sum(far) / len(far) / rms[0]
        checks = [all(abs(r / SET_RMS - 1) <= 0.15 for r in rms), abs(first["mean_velocity_x"] - 1) <= 0.01, decay < 0.7]
        return all(checks), (
            f"inlet rms {rms[0]:.4f} {rms[1]:.4f} {rms[2]:.4f} (set {SET_RMS}), "
            f"U {first['mean_velocity_x']:.4f}, rms_u at x>3.5 {decay:.2f} of inlet, "
            f"p_rms at inlet {first['rms_pressure']:.3f} Pa"
        )

    path = WORK / f"{label}.toml"
    text = CASE.read_text().replace("vtkhdf = true", "vtkhdf = true" if method == "divergence-free" else "vtkhdf = false")
    if method != "divergence-free":
        text = text.replace("length_scale = 0.15\n", f'length_scale = 0.15\nmethod = "{method}"\n')
    path.write_text(text)
    return step(f"inflow box, {method}", [FOEHN, "flow", str(path), "--quiet"], judge)


def figure(prefix):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"divergence-free": "#1f77b4", "sem": "#d62728"}
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4), dpi=160)
    for m, rows in profiles.items():
        x = [r["x"] for r in rows]
        for c, ls in (("x", "-"), ("y", "--"), ("z", ":")):
            ax[0].plot(x, [r[f"rms_velocity_{c}"] for r in rows], ls, color=colors[m], lw=1.6, label=f"{m}: {c}-rms" if c != "z" else None)
        ax[1].plot(x, [r["rms_pressure"] for r in rows], color=colors[m], lw=1.8, label=m)
    ax[0].axhline(SET_RMS, color="k", lw=0.8, ls="-.", label="set at the inlet")
    ax[0].set_xlabel("x (distance from the inlet)")
    ax[0].set_ylabel("rms of the velocity")
    ax[0].set_title("Decay of the synthetic turbulence along the box")
    ax[0].legend(frameon=False, fontsize=8)
    ax[0].set_ylim(bottom=0)
    ax[1].set_xlabel("x")
    ax[1].set_ylabel("rms of the pressure (Pa)")
    ax[1].set_title("Pressure answer to the inflow fluctuations")
    ax[1].legend(frameon=False, fontsize=8)
    ax[1].set_ylim(bottom=0)
    fig.suptitle("Synthetic inflow turbulence (LES4): 10 % intensity, σ = 0.15, σ subgrid model")
    fig.tight_layout()
    fig.savefig(f"{prefix}_decay.png")
    plt.close(fig)

    from les_fields import plane, read_cells

    cents, data = read_cells(str(WORK / "output" / "df" / "fields.vtkhdf"), ["velocity_x", "vorticity_magnitude"])
    xa, za, g1, _ = plane(cents, data["velocity_x"], axis=1, at=0.47)
    xb, zb, g2, _ = plane(cents, data["vorticity_magnitude"], axis=1, at=0.47)
    fig, ax = plt.subplots(2, 1, figsize=(12, 6.2), dpi=160)
    for a, (xx, zz, g, cmap, title) in zip(
        ax,
        (
            (xa, za, g1, "RdYlBu_r", "streamwise velocity u on the plane y = 0.47 (inlet at the left)"),
            (xb, zb, g2, "magma", "vorticity magnitude |ω| on the same plane"),
        ),
    ):
        im = a.pcolormesh(xx, zz, g, cmap=cmap, shading="gouraud")
        a.set_aspect("equal")
        a.set_title(title, fontsize=10)
        a.set_xlabel("x")
        a.set_ylabel("z")
        fig.colorbar(im, ax=a, shrink=0.85, pad=0.01)
    fig.tight_layout()
    fig.savefig(f"{prefix}_fields.png")
    plt.close(fig)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    print("LES4 synthetic inflow turbulence: divergence-free eddies and the synthetic-eddy method")
    ok = step("build foehn", ["cargo", "build", "--locked", "--profile", "ci", "-p", "foehncraft-cli"], lambda s, o, e: (s == 0, "foehn built" if s == 0 else last_line(e)))
    step("unit tests of the eddies", ["cargo", "test", "--locked", "--profile", "ci", "-p", "foehncraft-flow", "--lib", "synthetic"], tests)
    if ok:
        text = CASE.read_text()
        steady = WORK / "inflow_steady.toml"
        steady.write_text(text[: text.index("\n[les]\n")] + "\n[output]\nwall_csv = false\n")
        step("refuses a steady case", [FOEHN, "flow", str(steady), "--check"], refused)
        wall = WORK / "inflow_on_outlet.toml"
        wall.write_text(text.replace('boundary = "xmin"', 'boundary = "xmax"'))
        step("refuses a boundary not an inlet", [FOEHN, "flow", str(wall), "--check"], refused)
        for m in METHODS:
            if "--reuse" in sys.argv and (WORK / "output" / METHODS[m] / "statistics_profile.csv").exists():
                profiles[m] = table(WORK / "output" / METHODS[m] / "statistics_profile.csv")
                continue
            box(m)
    if "--figure" in sys.argv and profiles:
        figure(sys.argv[sys.argv.index("--figure") + 1])
    failed = [n for n, ok in results if not ok]
    if failed:
        print(f"{len(failed)} OF {len(results)} STEPS FAILED: {', '.join(failed)}")
        return 1
    print(f"ALL {len(results)} STEPS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
