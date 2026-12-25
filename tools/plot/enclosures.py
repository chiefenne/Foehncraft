"""The benchmark enclosures of the non-grey gas models: fields, lines and deviations.

enclosure_fields.png: the flame in a 1 m x 0.5 m enclosure (temperature and
radiative source) and the flame in a 2 m x 2 m x 4 m box (temperature on the
mid-plane, flux into the side wall).
enclosure_models.png: the flux into the top wall and the source along the
middle of the two-dimensional flame with every gas model, the published
narrow-band values as points; and the deviation of every model from the
published wall fluxes in the five two-dimensional cases of Goutiere, Liu &
Charette, JQSRT 64 (2000) 299-326.

    pip install matplotlib numpy
    python3 -m tools.plot.enclosures output docs/figures/gallery

with the outputs of `foehn call radiation.enclosure` for
examples/cases/tools/enclosure_2d_*.json and enclosure_3d_flame.json in
`output/enclosure_*`.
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

FIELD_MODEL = "FSCK 4 groups"
COLOURS = {
    "WSGG Bordbar 2014": ("#e08a1e", "--"),
    "WSGG Bordbar 2021": ("#b8860b", ":"),
    "WSGG Ehlme 2025": ("#2e8b57", "--"),
    "FSCK": ("#2b6cb0", "-"),
    "SLW": ("#7b3fa0", "-."),
    "FSCK 4 groups": ("#c0392b", "-"),
}
CASES = [
    ("2d_co2_uniform", "10 % CO$_2$\n1000 K"),
    ("2d_co2_peak", "CO$_2$ peak\n1200–1600 K"),
    ("2d_h2o_uniform", "20 % H$_2$O\n1000 K"),
    ("2d_h2o_peak", "H$_2$O peak\n1200–1600 K"),
    ("2d_flame", "flame, H$_2$O + CO$_2$\n400–1800 K"),
]


def table(out, case, name):
    path = os.path.join(out, f"enclosure_{case}", name)
    if not os.path.isfile(path):
        sys.exit(f"{path} is missing: run foehn call radiation.enclosure for enclosure_{case}")
    with open(path) as f:
        return list(csv.DictReader(f))


def column(rows, name):
    if name not in rows[0]:
        sys.exit(f"no column {name}; the file has: {', '.join(rows[0])}")
    return np.array([float(r[name]) for r in rows])


def grid(rows, u, v, name):
    """The values of `name` on the regular points of the columns u and v, with the cell edges."""
    a, b, c = column(rows, u), column(rows, v), column(rows, name)
    ua, ub = np.unique(a), np.unique(b)
    z = np.full((ub.size, ua.size), np.nan)
    z[np.searchsorted(ub, b), np.searchsorted(ua, a)] = c

    def edges(x):
        h = x[1] - x[0]
        return np.append(x - h / 2, x[-1] + h / 2)

    return edges(ua), edges(ub), z


def panel(fig, ax, data, label, title, xlabel, ylabel, scale=1.0, **kw):
    x, y, z = data
    im = ax.pcolormesh(x, y, z * scale, cmap=RAINBOW, shading="flat", **kw)
    ax.set_aspect("equal")
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(y[0], y[-1])
    ax.set_title(title, fontsize=10)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.colorbar(im, ax=ax, pad=0.015, aspect=14).set_label(label)


def fields(out, file):
    two = table(out, "2d_flame", "cells.csv")
    three = table(out, "3d_flame", "cells.csv")
    # the four side walls see the same flame: their mean, and that of the
    # mirrored halves, has less noise than one wall
    walls = {}
    for r in table(out, "3d_flame", "walls.csv"):
        if r["side"][0] == "z":
            continue
        across = float(r["y"] if r["side"][0] == "x" else r["x"])
        for v in (across, 2.0 - across):
            walls.setdefault((round(float(r["z"]), 5), round(v, 5)), []).append(float(r[f"net {FIELD_MODEL}"]))
    walls = [{"z": z, "y": v, "net": sum(q) / len(q)} for (z, v), q in walls.items()]
    y = column(three, "y")
    middle = [r for r, v in zip(three, y) if abs(v - 1.0) < 1e-6]
    fig, ax = plt.subplots(2, 2, figsize=(13, 6.6), layout="constrained")
    panel(fig, ax[0, 0], grid(two, "x", "y", "temperature"), "K",
          "Flame in 20 % H$_2$O and 10 % CO$_2$, 1 m × 0.5 m: gas temperature", "x (m)", "y (m)")
    panel(fig, ax[0, 1], grid(two, "x", "y", f"source {FIELD_MODEL}"), "kW/m³",
          "Radiative source (absorbed minus emitted), FSCK with 4 groups", "x (m)", "y (m)", 1e-3)
    panel(fig, ax[1, 0], grid(middle, "z", "x", "temperature"), "K",
          "Flame in the box 2 m × 2 m × 4 m: gas temperature on the mid-plane", "z (m)", "x (m)")
    panel(fig, ax[1, 1], grid(walls, "z", "y", "net"), "kW/m²",
          "Net flux into a side wall at 300 K (mean of the four), FSCK with 4 groups", "z (m)", "y (m)", 1e-3)
    fig.savefig(file, dpi=130)
    plt.close(fig)


def lines(out, file):
    rows = table(out, "2d_flame", "lines.csv")
    with open(os.path.join(out, "enclosure_2d_flame", "enclosure.json")) as f:
        probes = json.load(f)["models"][0]["probes"]
    fig = plt.figure(figsize=(13, 8.4), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.9])
    for k, (name, unit, title) in enumerate([
        ("top wall", "kW/m²", "Flux into the cold top wall of the flame enclosure"),
        ("centre line", "kW/m³", "Radiative source along the middle of the flame"),
    ]):
        ax = fig.add_subplot(gs[0, k])
        part = [r for r in rows if r["line"] == name]
        for m, (c, ls) in COLOURS.items():
            ax.plot(column(part, "x"), column(part, m) / 1e3, color=c, ls=ls, lw=1.8, label=m)
        side = "W/m²" if k == 0 else "W/m³"
        first = True
        for p in probes:
            on = p["at"][1] > 0.49 if k == 0 else p["unit"] == side
            if p["reference"] is not None and p["unit"] == side and on:
                ax.plot(p["at"][0], p["reference"] / 1e3, "ko", ms=7, zorder=5,
                        label="narrow band, Goutière et al. 2000" if first else None)
                first = False
        ax.set_xlabel("x (m)")
        ax.set_ylabel(unit)
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    ax = fig.add_subplot(gs[1, :])
    seen = set()
    ticks = []
    x = 0.0
    for case, label in CASES:
        with open(os.path.join(out, f"enclosure_{case}", "enclosure.json")) as f:
            models = json.load(f)["models"]
        start = x
        for m in models:
            name = next((n for n in COLOURS if m["name"] == n or m["name"].startswith(n + " ")), m["name"])
            name = m["name"] if m["name"] in COLOURS else name
            d = [100.0 * p["deviation"] for p in m["probes"] if p["unit"] == "W/m²" and p["deviation"] is not None]
            for v, hatch in zip(d, ("", "///")):
                ax.bar(x, v, width=0.9, color=COLOURS[name][0], hatch=hatch, edgecolor="white", lw=0.5,
                       label=name if name not in seen else None)
                seen.add(name)
                x += 1.0
            x += 0.25
        ticks.append(((start + x - 1.25) / 2, label))
        x += 1.6
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xticks([t for t, _ in ticks], [t for _, t in ticks])
    ax.set_ylabel("deviation of the wall flux (%)")
    ax.set_title("Deviation from the published narrow-band wall fluxes: top wall (plain) and end wall (hatched)", fontsize=10)
    ax.grid(alpha=0.3, axis="y")
    handles = dict(zip(*reversed(ax.get_legend_handles_labels())))
    order = [n for n in COLOURS if n in handles]
    ax.legend([handles[n] for n in order], order, fontsize=8, ncol=2, loc="upper right")
    fig.savefig(file, dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, figures = sys.argv[1:]
    os.makedirs(figures, exist_ok=True)
    fields(out, os.path.join(figures, "enclosure_fields.png"))
    lines(out, os.path.join(figures, "enclosure_models.png"))


if __name__ == "__main__":
    main()
