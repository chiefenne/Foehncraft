"""The first law of a piston on a closed gas of the low-Mach form (gallery
453): the work of p₀ on the piston (row `work on the moving wall`) against
the change of the internal energy U = H − p₀V, for the adiabatic and the
cooled cylinder of gallery 296, read from balance.csv (one row per step)
and result.json of the two runs.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.piston_first_law OUT_DIR ADIABATIC_RUN COOLED_RUN

e.g.

    target/release/foehn flow examples/cases/flow/motion_piston_adiabatic.toml --out output/adiabatic
    target/release/foehn flow examples/cases/flow/motion_piston_cooled_walls.toml --out output/cooled
    python3 -m tools.plot.piston_first_law docs/figures/gallery output/adiabatic output/cooled

The figure is piston_first_law.png. A run without the needed columns
lists the columns it has.
"""

import csv
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

NEEDED = ["time", "E_in", "E_out", "E_source", "E_work", "dE_dt", "first_law_balance"]


def balance(run):
    """The columns of balance.csv as arrays (the rows with a first law)."""
    path = os.path.join(run, "balance.csv")
    with open(path) as f:
        rows = [r for r in csv.reader(line for line in f if not line.startswith("#"))]
    head, body = rows[0], rows[1:]
    missing = [k for k in NEEDED if k not in head]
    if missing:
        sys.exit(f"{path}: no column {', '.join(missing)}; it has: {', '.join(head)}")
    body = [r for r in body if r[head.index("E_work")] != ""]
    return {k: np.array([float(r[i]) for r in body]) for i, k in enumerate(head) if k in NEEDED}


def run_table(run):
    """The first-law table of the whole run (J) of result.json."""
    with open(os.path.join(run, "result.json")) as f:
        s = json.load(f)["solves"][0]
    fl = s["balance"]["first_law_run"][0]
    if not fl.get("internal_energy"):
        sys.exit(f"{run}: the run has no first law of the internal energy")
    return fl


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, adiabatic, cooled = sys.argv[1:]
    fig = plt.figure(figsize=(15.0, 4.6), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.0, 1.0])
    # the cooled cylinder at the top dead centre
    ax = fig.add_subplot(gs[0])
    quads, _, d = read(os.path.join(cooled, "fields_000050.vtkhdf"))
    pc = PolyCollection(quads * 100.0, array=d["temperature"], cmap=RAINBOW,
                        edgecolors="none", antialiased=False)
    ax.add_collection(pc)
    ax.set_xlim(0, 2.0)
    ax.set_ylim(-0.05, 1.05)
    ax.set_aspect("equal")
    ax.set_xlabel("x (cm)")
    ax.set_ylabel("y (cm)")
    ax.set_title("walls at 300 K, top dead centre")
    fig.colorbar(pc, ax=ax, label="T (K)", shrink=0.7)
    # the two runs over the period
    for k, (run, title) in enumerate([(adiabatic, "adiabatic walls"), (cooled, "walls at 300 K")]):
        ax = fig.add_subplot(gs[1 + k])
        b = balance(run)
        t = b["time"]
        ax.axhline(0.0, color="0.6", lw=0.8)
        ax.plot(t, b["E_work"] * 1e3, color="#e8590c", lw=4.0, alpha=0.55,
                label="work on the moving wall (E_work)")
        if k == 1:
            ax.plot(t, (b["E_in"] - b["E_out"]) * 1e3, color="#1971c2", lw=2.0,
                    label="heat from the walls (E_in − E_out)")
        ax.plot(t, b["dE_dt"] * 1e3, "k--", lw=1.3, label="dU/dt + dK/dt of the gas")
        fl = run_table(run)
        text = (f"over the run: work {fl['e_work']:+.3e} J\n"
                f"heat {fl['e_in'] - fl['e_out']:+.3e} J, ΔE {fl['storage']:+.3e} J\n"
                f"balance {fl['balance']:+.1e} J")
        ax.text(0.97, 0.86, text, transform=ax.transAxes, fontsize=8, family="monospace", va="top", ha="right",
                bbox=dict(facecolor="white", edgecolor="0.7", alpha=0.9))
        ax.set_xlabel("t (s)")
        ax.set_ylabel("power (mW)")
        ax.set_title(f"{title}: first law of the gas in every step")
        ax.legend(loc="lower left", fontsize=8)
        ax.grid(True, alpha=0.3)
    path = os.path.join(out, "piston_first_law.png")
    fig.savefig(path, dpi=110)
    print(path)


if __name__ == "__main__":
    main()
