"""The shock flux of the all-speed compressible form, `[compressible] flux =
"hybrid"` (step 33, stage AS3b, checks V2 and V3).

shock_flux_fields.png: the plane nozzle with the shock flux: the Mach
number, where the flux acts (the field `flux_blending`) and the pressure
(drawn mirrored at its axis and about four times higher than it is).

shock_flux_nozzle.png: the pressure at the normal shock of the one-row
nozzle with the pressure-based and with the hybrid flux against the exact
quasi-one-dimensional flow, for several back pressures.

shock_tubes.png: the density, the velocity and the pressure of the shock
tubes against the exact solution of the Riemann problem.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.shock_flux OUT_DIR --plane RUN --nozzle RUN RUN [RUN RUN ...] \\
        --tubes RUN RUN [RUN RUN ...]

`--nozzle` and `--tubes` take pairs of output directories, the
pressure-based run first and the hybrid one second:

    target/release/foehn flow examples/cases/flow/nozzle_plane.toml --out output/plane_hybrid \\
        --set compressible.flux=hybrid
    target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle
    target/release/foehn flow examples/cases/flow/nozzle_shock.toml --out output/nozzle_hybrid \\
        --set compressible.flux=hybrid
    target/release/foehn flow examples/cases/flow/shock_tube_sod.toml --out output/sod \\
        --set compressible.flux=pressure-based
    target/release/foehn flow examples/cases/flow/shock_tube_sod.toml --out output/sod_hybrid

Any part can be left out; the pictures of the parts given are drawn.
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot import nozzle_exact as ex
from tools.plot import shock_tube_exact as st
from tools.plot.colormaps import RAINBOW
from tools.plot.nozzle_shock import back_pressure, field

RED, BLUE = "#d62728", "#1f77b4"


def fields_picture(out, run):
    quads, d = field(run, ["mach", "flux_blending", "pressure"])
    upper = quads[:, :, :2] * 1000.0
    lower = upper * np.array([1.0, -1.0])
    both = np.concatenate([upper, lower])
    pressure = d["pressure"] + (ex.P0 if d["pressure"].min() < 0.0 else 0.0)
    panels = [
        (d["mach"], "Mach number"),
        (d["flux_blending"], "share of the shock flux"),
        (pressure / ex.P0, "pressure / total pressure of the inlet"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(13.0, 8.4), sharex=True, constrained_layout=True)
    half = upper[:, :, 1].max()
    for ax, (v, label) in zip(axes, panels):
        pc = PolyCollection(both, array=np.concatenate([v, v]), cmap=RAINBOW, edgecolors="face", linewidths=0.2)
        ax.add_collection(pc)
        fig.colorbar(pc, ax=ax, label=label, pad=0.01)
        ax.set_xlim(0.0, 1000.0 * ex.OUTLET * ex.LENGTH_UNIT)
        ax.set_ylim(-half, half)
        ax.set_aspect("auto")
        ax.set_ylabel("y (mm), stretched")
    axes[-1].set_xlabel("x (mm)")
    axes[0].set_title(
        "The plane nozzle with the hybrid flux: the shock flux acts in the cells of the shock, "
        "everywhere else the flux is the pressure-based one",
        fontsize=11,
    )
    fig.savefig(os.path.join(out, "shock_flux_fields.png"), dpi=100)
    plt.close(fig)


def nozzle_picture(out, pairs):
    fig, axes = plt.subplots(1, len(pairs), figsize=(5.0 * len(pairs), 4.6), constrained_layout=True, squeeze=False)
    for ax, (base, hybrid) in zip(axes[0], pairs):
        pe = back_pressure(base)
        xs = ex.shock(pe)[0]
        xe = np.linspace(xs - 0.3, xs + 0.45, 601)
        ax.plot(xe, [ex.state(a, pe)[1] for a in xe], color="k", linewidth=1.0, label="exact")
        for run, colour, label in [(base, RED, "pressure-based"), (hybrid, BLUE, "hybrid")]:
            pts = ex.read_line(os.path.join(run, "line_axis.csv"))
            x = np.array([q["x"] / ex.LENGTH_UNIT for q in pts])
            p = np.array([(q["p"] + ex.P0) / ex.P0 for q in pts])
            keep = (x > xs - 0.3) & (x < xs + 0.45)
            ax.plot(x[keep], p[keep], "o-", color=colour, markersize=3.5, linewidth=0.8, label=label)
        ax.set_xlabel("x / l")
        ax.set_title(f"back pressure {pe:.2f} p₀, Mach {ex.shock(pe)[1]:.2f} in front", fontsize=11)
        ax.grid(True, linewidth=0.4, alpha=0.5)
    axes[0][0].set_ylabel("pressure / total pressure of the inlet")
    axes[0][0].legend(frameon=False, loc="upper left")
    fig.savefig(os.path.join(out, "shock_flux_nozzle.png"), dpi=100)
    plt.close(fig)


def case_name(run):
    """The name of the case of a run (flow.json), else of its folder."""
    try:
        with open(os.path.join(run, "flow.json"), encoding="utf-8") as f:
            return json.load(f)["name"]
    except (OSError, KeyError, ValueError):
        return os.path.basename(os.path.normpath(run))


def tubes_picture(out, pairs):
    fig, axes = plt.subplots(3, len(pairs), figsize=(4.4 * len(pairs), 8.6), constrained_layout=True, squeeze=False, sharex=True)
    rows = [("density", "density (kg/m³)"), ("velocity", "velocity (m/s)"), ("pressure", "pressure (bar)")]
    for column, (base, hybrid) in enumerate(pairs):
        t = st.tube(hybrid)
        time, _ = st.read_line(hybrid)
        xe = np.linspace(0.0, 1.0, 2001)
        exact = np.array([st.sample(t["left"], t["right"], t["gamma"], (x - t["position"]) / time) for x in xe])
        for row, (key, label) in enumerate(rows):
            ax = axes[row][column]
            factor = 1e-5 if key == "pressure" else 1.0
            ax.plot(xe, exact[:, row] * factor, color="k", linewidth=1.0, label="exact")
            for run, colour, name in [(base, RED, "pressure-based"), (hybrid, BLUE, "hybrid")]:
                _, pts = st.read_line(run)
                ax.plot(
                    [q["x"] for q in pts],
                    [q[key] * factor for q in pts],
                    color=colour,
                    linewidth=1.0,
                    label=name,
                )
            ax.grid(True, linewidth=0.4, alpha=0.5)
            if column == 0:
                ax.set_ylabel(label)
        ratio = max(t["left"][2], t["right"][2]) / min(t["left"][2], t["right"][2])
        name = case_name(hybrid).replace("_", " ")
        axes[0][column].set_title(f"{name}\npressure ratio {ratio:.3g}, t = {1000.0 * time:.2f} ms", fontsize=10)
        axes[-1][column].set_xlabel("x (m)")
    axes[0][0].legend(frameon=False, loc="lower left", fontsize=9)
    fig.savefig(os.path.join(out, "shock_tubes.png"), dpi=100)
    plt.close(fig)


def pairs_of(runs, option):
    if len(runs) % 2 != 0 or not runs:
        sys.exit(f"{option} takes pairs of runs: the pressure-based one, then the hybrid one")
    return list(zip(runs[0::2], runs[1::2]))


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    out, parts, current = sys.argv[1], {}, None
    for a in sys.argv[2:]:
        if a in ("--plane", "--nozzle", "--tubes"):
            current = a
            parts[current] = []
        elif current is None:
            sys.exit(__doc__)
        else:
            parts[current].append(a)
    os.makedirs(out, exist_ok=True)
    if parts.get("--plane"):
        fields_picture(out, parts["--plane"][0])
    if "--nozzle" in parts:
        nozzle_picture(out, pairs_of(parts["--nozzle"], "--nozzle"))
    if "--tubes" in parts:
        tubes_picture(out, pairs_of(parts["--tubes"], "--tubes"))


if __name__ == "__main__":
    main()
