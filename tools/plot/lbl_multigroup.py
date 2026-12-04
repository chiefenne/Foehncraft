"""Multi-group FSCK against one k-distribution on the hot-core slab (gallery 393c).

lbl_multigroup.png: top, the temperature across the slab as a coloured
strip; left, the radiative source of the layers, exact line by line, FSCK
with one k-distribution over the whole spectrum (32 g points) and FSCK
with 4 spectral groups of 8 g points; right, the error of the source in
per cent of its largest exact value and, in the legend, the error of the
net flux into the two walls.

    pip install matplotlib numpy
    python3 -m tools.plot.lbl_multigroup output/lbl_synthetic_slw output/lbl_synthetic_multigroup docs/figures/gallery/lbl_multigroup.png

with the outputs of

    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_slw.json
    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_multigroup.json
"""
import csv
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW


def read(out):
    with open(os.path.join(out, "slab.csv")) as f:
        rows = list(csv.DictReader(f))
    need = ("x_m", "thickness_m", "temperature_K", "source_exact_W_m3", "source_fsck_W_m3")
    for c in need:
        if c not in rows[0]:
            sys.exit(f"{out}/slab.csv has no column {c}; it has: {', '.join(rows[0])}")
    col = lambda c: np.array([float(r[c]) for r in rows])
    with open(os.path.join(out, "lbl.json")) as f:
        slab = json.load(f)["slab"]
    return {c: col(c) for c in need}, [100.0 * e for e in slab["fsck_wall_error"]]


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    one, e_one = read(sys.argv[1])
    four, e_four = read(sys.argv[2])
    x, dx, t = one["x_m"], one["thickness_m"], one["temperature_K"]
    exact = one["source_exact_W_m3"] / 1e3
    peak = np.abs(exact).max()
    runs = [
        ("FSCK, one k-distribution, 32 g points", one["source_fsck_W_m3"] / 1e3, e_one, "#e08a1e", "--"),
        ("FSCK, 4 spectral groups of 8 g points", four["source_fsck_W_m3"] / 1e3, e_four, "#c0392b", "-"),
    ]
    fig = plt.figure(figsize=(12, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.12, 1.0], hspace=0.32, wspace=0.22)
    strip = fig.add_subplot(gs[0, :])
    edges = np.append(x - dx / 2, x[-1] + dx[-1] / 2)
    im = strip.pcolormesh(edges, [0.0, 1.0], t[None, :], cmap=RAINBOW, vmin=300.0, vmax=1800.0, shading="flat")
    strip.set_yticks([])
    strip.set_xlim(edges[0], edges[-1])
    strip.set_title("Gas temperature across the slab (walls at 300 K on both sides)", fontsize=10)
    cb = fig.colorbar(im, ax=strip, pad=0.01, aspect=6)
    cb.set_label("K")
    a = fig.add_subplot(gs[1, 0])
    b = fig.add_subplot(gs[1, 1])
    a.plot(x, exact, color="k", lw=2.2, label="exact, line by line")
    for label, src, e, color, ls in runs:
        a.plot(x, src, color=color, ls=ls, lw=1.8, label=label)
        b.plot(x, 100.0 * (src - exact) / peak, color=color, ls=ls, lw=1.8,
               label=f"{label}: walls {err(e)}")
    a.axhline(0.0, color="0.6", lw=0.6)
    a.set_xlabel("x (m)")
    a.set_ylabel("radiative source of the layer (kW/m³)")
    a.set_title("Absorbed minus emitted", fontsize=10)
    a.legend(fontsize=8)
    a.grid(alpha=0.3)
    b.axhline(0.0, color="k", lw=0.8)
    b.set_xlabel("x (m)")
    b.set_ylabel("error of the source (% of the largest exact value)")
    b.set_title("Against the exact slab", fontsize=10)
    b.legend(fontsize=8)
    b.grid(alpha=0.3)
    os.makedirs(os.path.dirname(os.path.abspath(sys.argv[3])), exist_ok=True)
    fig.savefig(sys.argv[3], dpi=130, bbox_inches="tight")
    plt.close(fig)
    for label, src, e, _, _ in runs:
        print(f"{label}: walls {err(e)}, largest source error {100.0 * np.abs(src - exact).max() / peak:.2f} % of the peak")


def err(e):
    return f"{e[0]:+.1f} % and {e[1]:+.1f} %"


if __name__ == "__main__":
    main()
