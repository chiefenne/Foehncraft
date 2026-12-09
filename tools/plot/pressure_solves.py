"""The pressure solves of the all-speed form, left to the solver (step 33,
stage AS5): the plane nozzle with the hybrid flux from start velocities a
thousandth apart.

pressure_solves.png, left: the continuity residual over the outer
iterations, of the runs whose solves go on past `[solver.pressure]
max_iter` until they converge (solid), and, where given, of runs of stage
AS4b, whose solves stopped at the limit (dashed; a cross where a run ended
with CMP003). Right: the iterations of the pressure solve of every outer
iteration of the first runs, with the limit of 100.

    pip install matplotlib numpy
    python3 -m tools.plot.pressure_solves OUT_DIR RUN [RUN ...] [--before RUN [RUN ...]]

RUN: output directories of

    target/release/foehn flow examples/cases/flow/nozzle_plane.toml --set compressible.flux=hybrid \\
        --set 'initial.velocity=[19.999,0,0]' --out output/plane_19.999

The start velocity is read from the `case.resolved.toml` of a run, the
residuals and the iterations of the pressure solves from its `run.jsonl`
(the records of the outer iterations), so a run that failed is drawn up to
where it stopped.
"""

import json
import os
import sys

import matplotlib
import tomllib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLOURS = ["#1f77b4", "#ff7f0e", "#9467bd", "#2ca02c", "#d62728"]
LIMIT = 100


def history(run):
    """(start velocity m/s, iterations, continuity residuals, pressure iterations, failed) of a run."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    start = case["initial"]["velocity"][0]
    its, res, pressure, failed = [], [], [], False
    with open(os.path.join(run, "run.jsonl")) as f:
        for line in f:
            r = json.loads(line)
            if r.get("type") == "iteration":
                its.append(r["iteration"])
                res.append(r["continuity"])
                pressure.append(r.get("cg"))
            elif r.get("type") == "end":
                failed = r.get("status") != "ok" and r.get("exit_code", 0) != 0
    if not its:
        sys.exit(f"{run}: run.jsonl holds no outer iterations")
    return start, its, res, pressure, failed


def main():
    args = sys.argv[1:]
    if len(args) < 2 or args[0].startswith("-"):
        sys.exit(__doc__)
    out = args[0]
    words = args[1:]
    cut = words.index("--before") if "--before" in words else len(words)
    after, before = words[:cut], words[cut + 1 :]
    if not after:
        sys.exit(__doc__)
    os.makedirs(out, exist_ok=True)
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.0, 4.8), constrained_layout=True)
    starts = {}
    for run in after + before:
        starts.setdefault(history(run)[0], COLOURS[len(starts) % len(COLOURS)])
    for run in after:
        start, its, res, pressure, failed = history(run)
        colour = starts[start]
        end = "" if not failed else ", failed"
        left.semilogy(its, res, color=colour, linewidth=1.2, label=f"{start:g} m/s: {its[-1]} iterations{end}")
    for run in before:
        start, its, res, pressure, failed = history(run)
        colour = starts[start]
        # (a run that fails stops inside the iteration after its last record)
        end = f"CMP003 in iteration {its[-1] + 1}" if failed else f"{its[-1]} iterations"
        left.semilogy(its, res, color=colour, linewidth=1.0, linestyle="--", label=f"{start:g} m/s, stage AS4b: {end}")
        if failed:
            left.plot(its[-1], res[-1], "x", color=colour, markersize=9, markeredgewidth=2.0)
    left.set_xlabel("outer iteration")
    left.set_ylabel("continuity residual")
    left.set_title("from three starts the same history (solid: the solves go on; dashed: they stopped at the limit)",
                   fontsize=10)
    left.legend(fontsize=8.5, loc="upper right")
    left.grid(True, which="major", color="0.9")
    for k, run in enumerate(after):
        start, its, res, pressure, failed = history(run)
        pairs = [(i, n) for i, n in zip(its, pressure) if n is not None]
        right.plot([i for i, _ in pairs], [n for _, n in pairs], ".", color=starts[start], markersize=2.5 if k else 3.5,
                   alpha=0.8, label=f"{start:g} m/s")
    right.axhline(LIMIT, color="k", linewidth=1.0, linestyle=":")
    right.text(5, LIMIT * 1.04, f"max_iter = {LIMIT}: until stage AS4b a solve stopped here", fontsize=9,
               bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.5})
    right.set_xlabel("outer iteration")
    right.set_ylabel("iterations of the pressure solve")
    right.set_title("each solve goes on until it converges (at most ten times max_iter)", fontsize=10)
    right.legend(fontsize=8.5, loc="upper right", markerscale=4)
    right.grid(True, color="0.9")
    fig.suptitle("Plane nozzle at Mach 2 with the hybrid flux, 2880 cells: pressure solves left to the solver (stage AS5)",
                 fontsize=11)
    path = os.path.join(out, "pressure_solves.png")
    fig.savefig(path, dpi=100)
    print(path)


if __name__ == "__main__":
    main()
