"""A flue-gas pass of a boiler with the radiation of the gas by the weighted sum of grey gases (gallery entry wsgg-ra2).

flue_gas_channel_temperature.png: the temperature of gas and steel in the
full channel (the half channel of the case mirrored at its centre plane),
the height stretched two times; top with the WSGG radiation of the gas,
bottom without radiation.

flue_gas_channel_profiles.png: left, the heat flux through the steel wall
into the water side along the channel; right, the gas temperature on the
centre plane; for WSGG, the two grey gases and no radiation.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.flue_gas_channel_wsgg WSGG GREY_BEAM GREY_PLANCK NORAD OUT_DIR

with the output directories of

    target/release/foehn flow examples/cases/flow/cht_flue_gas_channel_wsgg.toml --out output/fg_wsgg

and the same case with `--set radiation.gas.model=grey --set
materials.flue-gas.absorption_coefficient=0.365` (GREY_BEAM), with
`absorption_coefficient=1.151` (GREY_PLANCK) and without its [radiation]
table (NORAD). A run directory may be `-` to leave that run out.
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

L, H, D = 2.0, 0.162, 0.012  # length, half channel with the wall, wall thickness (m)
K_STEEL, T_WATER, DY = 40.0, 600.0, 0.003  # conductivity, water side, cell height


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


def grid(cen, v):
    """The cells as an (ny, nx) grid."""
    x, y = np.round(cen[:, 0], 9), np.round(cen[:, 1], 9)
    xs, ys = np.unique(x), np.unique(y)
    g = np.full((len(ys), len(xs)), np.nan)
    g[np.searchsorted(ys, y), np.searchsorted(xs, x)] = v
    return xs, ys, g


def line(out, name):
    """x and temperature of an output line."""
    path = os.path.join(out, f"line_{name}.csv")
    with open(path) as f:
        rows = [l.strip().split(",") for l in f if not l.startswith("#")]
    head, data = rows[0], np.array(rows[1:], dtype=float)
    if "temperature" not in head:
        sys.exit(f"{path}: no column `temperature`; it has {head}")
    return data[:, head.index("x")], data[:, head.index("temperature")]


def radiation(out):
    """The radiation record of a run (None without radiation)."""
    with open(os.path.join(out, "flow.json")) as f:
        return json.load(f)["solves"][0].get("radiation")


def wall_power(out):
    """Heat through the outer face of the wall (W per metre of depth)."""
    x, t = line(out, "wall_outer")
    q = K_STEEL * (t - T_WATER) / (DY / 2)
    return x, q, np.sum(q) * (x[1] - x[0])


def field_picture(runs, png):
    shown = [(k, runs[k]) for k in ("wsgg", "norad") if runs.get(k)]
    fig, axes = plt.subplots(len(shown), 1, figsize=(12, 0.9 + 2.2 * len(shown)), sharex=True)
    titles = {"wsgg": "gas radiates (WSGG, Bordbar 2014)", "norad": "no radiation"}
    for ax, (key, out) in zip(np.atleast_1d(axes), shown):
        cen, v = cells(os.path.join(out, "fields.vtkhdf"))
        xs, ys, g = grid(cen, v)
        # mirror the half channel at its centre plane y = H
        ys = np.concatenate([ys, 2 * H - ys[::-1]])
        g = np.vstack([g, g[::-1]])
        dx, dy = xs[1] - xs[0], DY
        im = ax.pcolormesh(np.append(xs - dx / 2, xs[-1] + dx / 2),
                           np.append(ys - dy / 2, ys[-1] + dy / 2) * 1e3,
                           g, cmap=RAINBOW, vmin=600.0, vmax=1500.0, shading="flat")
        for y in (D, 2 * H - D):
            ax.axhline(y * 1e3, color="k", lw=0.7)
        ax.set_aspect(1.0 / 1e3 * 2.0)
        ax.set_ylabel("y (mm)")
        ax.set_yticks([0, 81, 162, 243, 324])
        ax.text(1.0, 1.03, titles[key], transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
    np.atleast_1d(axes)[-1].set_xlabel("x (m), flue gas at 1500 K enters at x = 0; steel walls at y < 12 mm and y > 312 mm")
    cb = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.015)
    cb.set_label("temperature (K)")
    fig.suptitle("Flue-gas pass between cooled steel walls (x_H2O 0.18, x_CO2 0.09, 600 K water side)",
                 fontsize=11, x=0.45)
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)


def profile_picture(runs, png):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6))
    style = {
        "wsgg": dict(color="#c0392b", ls="-", lw=2.0, label="WSGG, Bordbar 2014"),
        "grey_beam": dict(color="#2a9d5b", ls="-.", lw=1.5, label="grey, κ = 0.365 1/m (mean beam length)"),
        "grey_planck": dict(color="#e08a1e", ls=":", lw=1.8, label="grey, κ = 1.151 1/m (Planck mean)"),
        "norad": dict(color="#1f5fa8", ls="--", lw=1.4, label="no radiation"),
    }
    for key in ("wsgg", "grey_beam", "grey_planck", "norad"):
        out = runs.get(key)
        if not out:
            continue
        x, q, total = wall_power(out)
        s = dict(style[key])
        s["label"] = f"{s['label']}: {total / 1e3 * 2:.0f} kW/m"
        a.plot(x, q / 1e3, **s)
        xc, tc = line(out, "gas_centre")
        b.plot(xc, tc, **style[key])
    a.set_xlabel("x (m)")
    a.set_ylabel("heat flux into the water side (kW/m²)")
    a.set_title("Heat through the steel wall (both walls per metre of depth in the legend)", fontsize=10)
    a.set_ylim(bottom=0.0)
    a.legend(fontsize=8)
    a.grid(alpha=0.3)
    b.set_xlabel("x (m)")
    b.set_ylabel("gas temperature on the centre plane (K)")
    b.set_title("Flue gas along the pass", fontsize=10)
    b.legend(fontsize=8)
    b.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(png, dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    keys = ("wsgg", "grey_beam", "grey_planck", "norad")
    runs = {k: (None if v == "-" else v) for k, v in zip(keys, sys.argv[1:5])}
    out = sys.argv[5]
    os.makedirs(out, exist_ok=True)
    for k, r in runs.items():
        if r:
            rad = radiation(r)
            if rad:
                print(f"{k}: radiation into the wall {rad['walls'][0]['net']:.1f} W, "
                      f"relative error {rad['relative_error']:.2e}, calls {rad['calls']}")
            print(f"{k}: through the wall {wall_power(r)[2]:.0f} W per metre of depth (half channel)")
    field_picture(runs, os.path.join(out, "flue_gas_channel_temperature.png"))
    profile_picture(runs, os.path.join(out, "flue_gas_channel_profiles.png"))


if __name__ == "__main__":
    main()
