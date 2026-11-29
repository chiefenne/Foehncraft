"""One quarter channel of a ceramic honeycomb store with thermal radiation (gallery entry 384).

honeycomb_channel_temperature.png: the temperature of air and ceramic in
the plane through the channel centre (z = first cell row) at 300, 600 and
900 s of charging, the height stretched four times; the thermal front
moves into the brick from the hot inlet.

honeycomb_channel_profiles.png: left, the ceramic temperature along the
channel at the four times, with radiation (controlled, solid), with
radiation on a fixed dense schedule (the own reference, dots) and without
radiation (dashed); right, the air leaving the channel over time for the
three runs.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.honeycomb_channel_radiation RAD NORAD FIXED OUT_DIR

with the output directories of

    target/release/foehn flow examples/cases/flow/cht_honeycomb_channel_radiation.toml --out output/hc_rad

and the same case without its [radiation] table (NORAD) and with
`bundles = 200000`, `interval = 2` and without `error`, `min_bundles`,
`max_bundles`, `max_interval` (FIXED). A run directory may be `-` to leave
that run out.
"""
import json
import os
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW

L, H, W = 0.15, 0.0069, 0.00345  # channel length, half pitch, half channel (m)


def snapshots(out):
    """(time, file) of the fields the run wrote."""
    s = json.load(open(os.path.join(out, "series.json")))
    return [(e["time"], os.path.join(out, e["files"]["fields"])) for e in s["entries"]]


def cells(path, field="temperature"):
    """Cell centroids and one cell field of a VTKHDF file."""
    with h5py.File(path, "r") as f:
        g = f["VTKHDF"]["internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        data = g["CellData"]
        if field not in data:
            sys.exit(f"{path}: no cell field `{field}`; the file has {sorted(data.keys())}")
        pts = g["Points"][:]
        off = g["Offsets"][:]
        con = g["Connectivity"][:]
        cen = np.array([pts[con[a:b]].mean(axis=0) for a, b in zip(off[:-1], off[1:])])
        return cen, data[field][:]


def plane(cen, v, z):
    """The cells of the row nearest z as an (ny, nx) grid."""
    zs = np.unique(np.round(cen[:, 2], 9))
    z0 = zs[np.argmin(abs(zs - z))]
    m = abs(cen[:, 2] - z0) < 1e-9
    x, y, t = cen[m, 0], cen[m, 1], v[m]
    xs, ys = np.unique(np.round(x, 9)), np.unique(np.round(y, 9))
    g = np.full((len(ys), len(xs)), np.nan)
    g[np.searchsorted(ys, np.round(y, 9)), np.searchsorted(xs, np.round(x, 9))] = t
    return xs, ys, g


def line(cen, v, y, z):
    """The values along the cells nearest the line (y, z)."""
    d = (cen[:, 1] - y) ** 2 + (cen[:, 2] - z) ** 2
    m = d <= d.min() + 1e-12
    o = np.argsort(cen[m, 0])
    return cen[m, 0][o], v[m][o]


def probe(out, name):
    with open(os.path.join(out, "probes.csv")) as f:
        rows = [l.strip().split(",") for l in f if not l.startswith("#")]
    head, data = rows[0], np.array(rows[1:], dtype=float)
    col = {k: data[:, i] for i, k in enumerate(head)}
    key = f"{name}_T"
    if key not in col:
        sys.exit(f"{out}/probes.csv: no column `{key}`; it has {head}")
    return col["time"], col[key]


def field_picture(rad, png):
    snaps = [s for s in snapshots(rad) if s[0] in (300.0, 600.0, 900.0)]
    fig, axes = plt.subplots(len(snaps), 1, figsize=(11, 1.15 + 1.25 * len(snaps)), sharex=True)
    lo, hi = 300.0, 1073.0
    for ax, (t, f) in zip(np.atleast_1d(axes), snaps):
        cen, v = cells(f)
        xs, ys, g = plane(cen, v, 0.0)
        dx, dy = xs[1] - xs[0], ys[1] - ys[0]
        im = ax.pcolormesh(
            np.append(xs - dx / 2, xs[-1] + dx / 2) * 1e3,
            np.append(ys - dy / 2, ys[-1] + dy / 2) * 1e3,
            g, cmap=RAINBOW, vmin=lo, vmax=hi, shading="flat")
        ax.axhline(W * 1e3, color="k", lw=0.8)
        ax.set_aspect(4.0)
        ax.set_ylabel("y (mm)")
        ax.text(1.0, 1.04, f"t = {t:.0f} s", transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
        ax.text(2.0, W * 1e3 / 2, "air", va="center", fontsize=9, color="w")
        ax.text(2.0, (W + H) * 1e3 / 2, "ceramic", va="center", fontsize=9, color="w")
    axes[-1].set_xlabel("x (mm), hot air enters at x = 0")
    cb = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.015)
    cb.set_label("temperature (K)")
    fig.suptitle("Honeycomb channel charged with air at 1073 K, radiation between the channel walls",
                 fontsize=11, x=0.45)
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)


def profile_picture(runs, png):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.5, 1]})
    colours = {300.0: "#1f5fa8", 600.0: "#2a9d5b", 900.0: "#e08a1e", 1200.0: "#c0392b"}
    styles = {"rad": dict(ls="-", lw=1.8), "fixed": dict(ls="none", marker="o", ms=3.0),
              "norad": dict(ls="--", lw=1.3)}
    labels = {"rad": "radiation, controlled", "fixed": "radiation, fixed dense schedule",
              "norad": "no radiation"}
    for key, out in runs.items():
        if out is None:
            continue
        for t, f in snapshots(out):
            cen, v = cells(f)
            x, tw = line(cen, v, 0.0052, 0.0017)
            if key == "fixed":
                x, tw = x[::3], tw[::3]
            a.plot(x * 1e3, tw, color=colours.get(t, "k"), **styles[key])
        tt, ta = probe(out, "outlet_air")
        b.plot(tt, ta, color={"rad": "#c0392b", "fixed": "k", "norad": "#1f5fa8"}[key],
               label=labels[key], **({"ls": "none", "marker": "o", "ms": 2.5} if key == "fixed" else styles[key]))
    for t, c in colours.items():
        a.plot([], [], color=c, label=f"t = {t:.0f} s")
    a.plot([], [], color="0.3", **styles["rad"], label=labels["rad"])
    a.plot([], [], color="0.3", **styles["fixed"], label=labels["fixed"])
    a.plot([], [], color="0.3", **styles["norad"], label=labels["norad"])
    a.set_xlabel("x (mm)")
    a.set_ylabel("ceramic temperature (K)")
    a.set_title("Ceramic along the channel (y = 5.2 mm, z = 1.7 mm)", fontsize=10)
    a.legend(fontsize=8, ncol=2)
    a.grid(alpha=0.3)
    b.set_xlabel("time (s)")
    b.set_ylabel("air leaving the channel (K)")
    b.set_title("Air at the outlet (channel centre)", fontsize=10)
    b.legend(fontsize=8)
    b.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(png, dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    rad, norad, fixed, out = sys.argv[1:]
    runs = {k: (None if v == "-" else v) for k, v in (("rad", rad), ("fixed", fixed), ("norad", norad))}
    os.makedirs(out, exist_ok=True)
    field_picture(rad, os.path.join(out, "honeycomb_channel_temperature.png"))
    profile_picture(runs, os.path.join(out, "honeycomb_channel_profiles.png"))


if __name__ == "__main__":
    main()
