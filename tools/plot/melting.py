"""Melting and solidification, stage C1 (gallery entry 508).

melting_wax_fins.png: wax melting between aluminium fins, the temperature
and the liquid fraction at three times.
melting_neumann.png: the freezing front of Neumann's problem, the profile
against the exact one, the thickness of the ice over time and the error
over the cell size.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.melting OUT_DIR FINS_RUN NEUMANN_RUN [NEUMANN_RUN ...]

with the output directories of

    target/release/foehn flow examples/cases/flow/wax_fins_melting.toml --out output/wax_fins
    target/release/foehn flow examples/cases/flow/freezing_front_neumann.toml --out output/neumann

(the further runs are the second one with other `mesh.generate.cells`).
"""
import csv
import json
import math
import os
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.turbulence_fields import read

STEPS = (40, 120, 180)


def case(run):
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        return tomllib.load(f)


def table(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def frame(run, step):
    path = os.path.join(run, f"fields_{step:06d}.vtkhdf")
    return read(path if os.path.isfile(path) else os.path.join(run, "fields.vtkhdf"))


def fins(out, run):
    setup = case(run)
    dt = setup["time"]["time_step"]
    boxes = setup["mesh"]["generate"]["zones"]
    fig, axes = plt.subplots(len(STEPS), 2, figsize=(14.0, 9.6), constrained_layout=True)
    maps = [("temperature", "inferno", (293.15, 343.15)), ("liquid_fraction", "viridis", (0.0, 1.0))]
    for row, step in zip(axes, STEPS):
        quads, _, d = frame(run, step)
        centre = np.array([np.mean(q, axis=0) for q in quads])
        metal = np.zeros(len(quads), dtype=bool)
        for b in boxes:
            lo, hi = b["lower"], b["upper"]
            metal |= np.all([(centre[:, i] > lo[i]) & (centre[:, i] < hi[i]) for i in (0, 1)], axis=0)
        for ax, (name, colours, limits) in zip(row, maps):
            values = np.array(d[name])
            if name == "liquid_fraction":
                values = np.ma.masked_array(values, metal)
                ax.set_facecolor("#9aa3ad")
            mm = [np.asarray(q) * 1e3 for q in quads]
            pc = PolyCollection(mm, array=values, cmap=colours, edgecolors="face", linewidths=0.2)
            pc.set_clim(*limits)
            if name == "liquid_fraction":
                pc.set_facecolor(None)
                pc.cmap.set_bad((0, 0, 0, 0))
            ax.add_collection(pc)
            ax.set_aspect("equal")
            ax.set_xlim(0, 90)
            ax.set_ylim(0, 40)
            ax.set_title(f"t = {step * dt / 60:.0f} min", loc="left", fontsize=11)
            ax.set_ylabel("y (mm)")
            if step == STEPS[-1]:
                ax.set_xlabel("x (mm)")
                label = {"temperature": "temperature (K)", "liquid_fraction": "liquid fraction (metal grey)"}
                fig.colorbar(pc, ax=axes[:, 0 if name == "temperature" else 1], label=label[name],
                             orientation="horizontal", shrink=0.8, pad=0.02)
    fig.savefig(os.path.join(out, "melting_wax_fins.png"), dpi=110)
    plt.close(fig)


def neumann(out, runs):
    k = case(runs[0])["constants"]
    lam, alpha = float(k["lam"]), 2.2 / 2.1e6
    area = 1e-6
    fig, (left, mid, right) = plt.subplots(1, 3, figsize=(15.0, 4.6), constrained_layout=True)
    p = table(os.path.join(runs[0], "line_profile.csv"))
    x = p["x"]
    t = 3600.0
    front = 2 * lam * math.sqrt(alpha * t)
    al = 0.6 / 4.2e6
    exact = [
        263.15 + 10 * math.erf(v / (2 * math.sqrt(alpha * t))) / math.erf(lam)
        if v < front
        else 278.15 - 5 * math.erfc(v / (2 * math.sqrt(al * t))) / math.erfc(lam * math.sqrt(alpha / al))
        for v in x
    ]
    left.plot(x * 1e3, exact, color="black", lw=1.4, label="exact (Neumann)")
    left.plot(x[::4] * 1e3, p["temperature"][::4], "o", ms=4, color="tab:red", label="cells")
    left.axvspan(0, front * 1e3, color="tab:blue", alpha=0.12, label="ice")
    left.set_xlabel("x (mm)")
    left.set_ylabel("temperature (K)")
    left.set_title("After one hour")
    left.legend()
    m = table(os.path.join(runs[0], "melting.csv"))
    time = m["time"]
    mid.plot(time / 60, 2e3 * lam * np.sqrt(alpha * time), color="black", lw=1.4, label="exact")
    mid.plot(time[::40] / 60, m["fluid_solid_volume"][::40] / area * 1e3, "o", ms=4, color="tab:blue", label="run")
    mid.set_xlabel("time (min)")
    mid.set_ylabel("thickness of the ice (mm)")
    mid.set_title("The front")
    mid.legend()


    sizes, errors = [], []
    for run in runs:
        c = case(run)["mesh"]["generate"]
        with open(os.path.join(run, "result.json"), encoding="utf-8") as f:
            r = json.load(f)
        s = next(s for s in r["solves"][-1]["scalars"] if s["name"] == "temperature")
        sizes.append(c["upper"][0] / c["cells"][0] * 1e3)
        errors.append(s["l2"])
    order = np.argsort(sizes)
    sizes, errors = np.array(sizes)[order], np.array(errors)[order]
    right.loglog(sizes, errors, "o-", color="tab:red", label="L2 error of T")
    right.loglog(sizes, errors[0] * sizes / sizes[0], "--", color="grey", label="slope 1")
    right.set_xlabel("cell size (mm)")
    right.set_ylabel("error (K)")
    right.set_title("Mesh refinement")
    right.legend()
    for ax in (left, mid, right):
        ax.grid(alpha=0.3, which="both")
    fig.savefig(os.path.join(out, "melting_neumann.png"), dpi=110)
    plt.close(fig)


def main():
    if len(sys.argv) < 4 or "-h" in sys.argv:
        sys.exit(__doc__)
    fins(sys.argv[1], sys.argv[2])
    neumann(sys.argv[1], sys.argv[3:])


if __name__ == "__main__":
    main()
