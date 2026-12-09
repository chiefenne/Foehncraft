"""Periodic sides with the variable density, species and chemistry: a small
hydrogen flame in a channel whose sides are a periodic pair must not care
where the pair lies.

    python3 -m tools.check.periodic_sides FOEHN WORK [STEPS]

Three runs of a strip of the cellular flame of the gallery
(examples/cases/flow/flame_hydrogen_cellular_konnov.toml), 6 x 3.2 mm with
0.1 mm cells and one cosine wave on the start front:

- `centred`: the crest of the wave on the periodic pair. The pair then lies
  on a mirror line of the solution, and nothing flows through it.
- `shifted`: the same start fields moved by a quarter of the width (8
  cells). The pair now lies in the flank of the wave, with convection and
  diffusion through it. The fields must be those of `centred` moved by 8
  cells: a term that counted the faces of the pair twice (they stand once
  on each side of the pair) or not at all would show here.
- `mirror`: the lower half of `centred` between slip walls (mirror planes),
  the form the case ran in before. A wall cell takes its pressure gradient
  from the wall face and not from a mirror cell, so the fields differ a
  little at the walls from the first step on, and the igniting front
  amplifies that (17 K at the trough after 20 steps). The heat release of
  the half channel must be half that of `centred` within 0.5 %.

Prints one line and exits with 0 when the largest difference of the
temperature of `shifted` and the difference of the heat release of `mirror`
are below their limits and the element accounts of `shifted` close.
"""

import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CASE = REPO / "examples" / "cases" / "flow" / "flame_hydrogen_cellular_konnov.toml"
SEED = (
    "0.6*sin(2*pi*(3*y/width + 0.07)) + 0.3*sin(2*pi*(5*y/width + 0.33)) + 0.2*sin(2*pi*(8*y/width + 0.64))"
)
PERIODIC = """[boundary.ymin]
type = "periodic"
partner = "ymax"

[boundary.ymax]
type = "periodic"
"""
MIRROR = """[boundary.ymin]
type = "slip-wall"

[boundary.ymin.energy]
heat_flux = 0.0

[boundary.ymax]
type = "slip-wall"

[boundary.ymax.energy]
heat_flux = 0.0
"""
NY, SHIFT = 32, 8
# K: the largest difference of the temperature of `shifted` (range 1100 K;
# measured 3.5e-7 K after 20 steps of the case's 20 us, the tolerance of
# the linear solvers; with 40 us steps the forced reactors of this steeper
# wave overdraw and the run warns, CHM002)
SHIFT_LIMIT = 1e-5
# the heat release of `mirror` times two against that of `centred`
# (measured 4e-5 after 20 steps)
MIRROR_LIMIT = 5e-3
# the largest element imbalance of the last step of `shifted`, of the
# element's flow (measured 1e-6 with the case's 8 outer iterations)
ELEMENTS = 5e-5


def variant(text, phase, mirror):
    """The case text of a run: the strip, its seed and its sides."""
    changes = [
        ("upper = [0.016, 0.012, 1.0e-4]", f"upper = [0.006, {0.0016 if mirror else 0.0032}, 1.0e-4]"),
        ("cells = [160, 120, 1]", f"cells = [60, {NY // 2 if mirror else NY}, 1]"),
        ("xf = 0.006\n", "xf = 0.0025\n"),
        ("width = 0.012\n", f"width = 0.0032\nphase = {phase}\n"),
        (SEED, "cos(2*pi*(y/width + phase))"),
    ]
    if mirror:
        changes.append((PERIODIC, MIRROR))
    for old, new in changes:
        if old not in text:
            raise ValueError(f"the cellular case lost `{old.splitlines()[0][:50]}`")
        text = text.replace(old, new)
    return text


def run(foehn, work, name, text, steps):
    case = work / f"{name}.toml"
    case.write_text(text)
    out = work / name
    command = [
        foehn, "flow", str(case), "--out", str(out),
        "--set", f"time.steps={steps}", "--set", f"output.fields_every={steps}", "--set", "run.threads=2",
        "--set", "chemistry.flame_speed.average_from=0.5",
        # the first step from the start fields of this steeper wave leaves 2.6e-5 of the mass flow
        "--set", "balance.tolerance_step=1e-4",
    ]
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True, check=False)
    (work / f"{name}.log").write_text(done.stdout + "\n--- stderr\n" + done.stderr)
    if done.returncode != 0:
        tail = (done.stderr.strip().splitlines() or done.stdout.strip().splitlines() or ["no output"])[-1]
        raise RuntimeError(f"run `{name}` failed: {tail[:140]}")
    return out


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    foehn, work = sys.argv[1], Path(sys.argv[2])
    steps = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    try:
        import numpy as np

        from tools.plot.hydrogen_cellular import grid
    except ImportError as missing:
        print(f"a Python module is missing ({missing.name}): pip install matplotlib h5py numpy")
        return 1
    work.mkdir(parents=True, exist_ok=True)
    text = CASE.read_text()
    try:
        runs = {
            "centred": run(foehn, work, "centred", variant(text, 0.0, False), steps),
            "shifted": run(foehn, work, "shifted", variant(text, SHIFT / NY, False), steps),
            "mirror": run(foehn, work, "mirror", variant(text, 0.0, True), steps),
        }
    except (RuntimeError, ValueError) as problem:
        print(problem)
        return 1
    t = {}
    for name, out in runs.items():
        files = sorted(out.glob("fields*.vtkhdf"))
        if not files:
            print(f"run `{name}` wrote no fields")
            return 1
        t[name] = grid(str(files[-1]))[2]["temperature"]
    # shifted(i, j) = centred(i, j + SHIFT)
    shift = float(np.abs(t["shifted"] - np.roll(t["centred"], -SHIFT, axis=0)).max())
    heat = {}
    for name in ("centred", "mirror"):
        rows = (runs[name] / "chemistry.csv").read_text().strip().splitlines()
        head = [h for h in rows if not h.startswith("#")][0].split(",")
        heat[name] = float(rows[-1].split(",")[head.index("heat_release")])
    mirror = abs(2.0 * heat["mirror"] / heat["centred"] - 1.0)
    wave = float(np.ptp(t["shifted"], axis=0).max())
    result = json.loads((runs["shifted"] / "flow.json").read_text())
    ledger = result["solves"][0]["balance"]["last"]["ledger"]
    elements = max(
        abs(a["relative"])
        for a in ledger
        if str(a.get("quantity", "")).startswith("element") and a.get("relative") is not None
    )
    problems = [w.get("code", "?") if isinstance(w, dict) else str(w)[:40] for w in result["failures"] + result["warnings"]]
    checks = [
        ("shift", shift < SHIFT_LIMIT),
        ("mirror", mirror < MIRROR_LIMIT),
        ("a front that varies across the channel", wave > 100.0),
        ("elements", elements < ELEMENTS),
        ("warnings or failures", not problems),
    ]
    missed = [n for n, ok in checks if not ok]
    note = (
        f"shifted by {SHIFT} cells: T differs by {shift:.1e} K; heat release of the mirror half differs by "
        f"{mirror:.1e}; elements {elements:.1e} of the element flow"
    )
    if missed:
        note += "; OUT: " + ", ".join(missed) + (f" ({problems[0]})" if problems else "")
    print(note)
    return 1 if missed else 0


if __name__ == "__main__":
    sys.exit(main())
