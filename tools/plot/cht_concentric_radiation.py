"""Two concentric pipes with radiation across the air gap (gallery entry of R1b).

cht_concentric_radiation.png: left, a cut-away view of a length of the
pipe-in-pipe exchanger with the computed temperature (transparent gap, both
steel walls at ε = 0.8) revolved about the axis; right, the temperature
along the radius without radiation, with radiation across a transparent
gap and with a participating gap gas (κ = 100 1/m), and the heat flow per
metre of each against the exact value of the transparent gap.

    pip install matplotlib numpy
    python3 -m tools.plot.cht_concentric_radiation PLAIN_DIR RADIATION_DIR PARTICIPATING_DIR PNG

with the output directories of

    target/release/foehn flow examples/cases/flow/cht_concentric_pipes_periodic.toml --out output/plain
    target/release/foehn flow examples/cases/flow/cht_concentric_pipes_radiation_periodic.toml --out output/radiation
    target/release/foehn flow examples/cases/flow/cht_concentric_pipes_radiation_periodic.toml \\
        --set materials.gap-air.absorption_coefficient=100 --out output/participating
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tools.plot.cht_concentric_pipes import LAYERS, cutaway, heat_per_metre, radial
from tools.plot.colormaps import RAINBOW

EXACT_PLAIN = 28.73  # W/m, conduction only (cht_concentric_pipes_periodic.toml)
EXACT_RADIATION = 44.23  # W/m, conduction and radiation in parallel (case file header)


def main():
    plain, rad, part, png = sys.argv[1:5]
    runs = [
        (plain, "no radiation", "#7f8c8d", "-", EXACT_PLAIN),
        (rad, "radiation, transparent gap", "#c0392b", "-", EXACT_RADIATION),
        (part, "radiation, gap gas κ = 100 1/m", "#8e44ad", "--", None),
    ]
    r, _, t = radial(rad)
    cmap = matplotlib.colormaps[RAINBOW]
    norm = matplotlib.colors.Normalize(vmin=t.min(), vmax=t.max())
    fig = plt.figure(figsize=(12.0, 5.2))
    ax3 = fig.add_axes([0.0, 0.12, 0.5, 0.82], projection="3d")
    cutaway(ax3, r, t, norm, cmap)
    cax = fig.add_axes([0.1, 0.1, 0.3, 0.03])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_label("temperature (K)")
    ax3.set_title("Radiation and conduction across the air gap (steel walls, ε = 0.8)", fontsize=10)

    ax = fig.add_axes([0.57, 0.13, 0.38, 0.72])
    for r0, r1, name, colour in LAYERS:
        ax.axvspan(r0, r1, color=colour, zorder=0)
        ax.text(0.5 * (r0 + r1), 363.5, name, ha="center", va="top", fontsize=7.5,
                rotation=90 if r1 - r0 < 3 else 0)
    lines = []
    for out, label, colour, ls, exact in runs:
        rr, _, tt = radial(out)
        q = heat_per_metre(out, "interface-inner_tube")
        ref = f", exact {exact:.2f}" if exact else ""
        ax.plot(rr, tt, color=colour, ls=ls, lw=2.0, label=f"{label}: q' = {q:.2f} W/m{ref}")
        lines.append(q)
    ax.set_xlim(0.0, r.max())
    ax.set_ylim(295.0, 365.0)
    ax.set_xlabel("radius (mm)")
    ax.set_ylabel("temperature (K)")
    ax.legend(loc="lower left", fontsize=7.5, frameon=False)
    ax.set_title("Temperature along the radius and the heat flow per metre", fontsize=9.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.savefig(png, dpi=110)
    print(png, " ".join(f"{q:.4f}" for q in lines))


if __name__ == "__main__":
    main()
