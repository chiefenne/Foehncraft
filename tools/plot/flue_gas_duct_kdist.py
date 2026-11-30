"""A flue-gas duct whose gas radiates by FSCK or SLW look-up tables (gallery entry kdist-flow, RA4 part 2).

flue_gas_duct_kdist_temperature.png: the temperature of gas and steel in
the duct, the height stretched two times; top with the FSCK table, middle
with a grey gas of the table's Planck mean, bottom without radiation.

flue_gas_duct_kdist_profiles.png: left, the heat flux through the lower
steel wall into the cooling along the duct; right, the gas temperature on
the centre plane; for FSCK, SLW, the grey gas and no radiation.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.flue_gas_duct_kdist FSCK SLW GREY NORAD OUT_DIR

with the output directories of

    target/release/foehn flow examples/cases/flow/cht_flue_gas_duct_fsck.toml --out output/duct_fsck

and the same case with `--set radiation.gas.model=slw --set
radiation.gas.table=flue_gas_slw.json` (SLW), with `--set
radiation.gas.model=grey --set
materials.flue-gas.absorption_coefficient=0.1506` (GREY, the Planck mean
of the FSCK table at 1500 K) and without its [radiation] tables (NORAD). A
run directory may be `-` to leave that run out.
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

L, H, D, DEPTH = 2.0, 0.24, 0.02, 0.02  # length, height with the walls, wall thickness, depth (m)
K_STEEL, T_COOL, DY = 30.0, 400.0, 0.01  # conductivity, outer face, cell height
KEYS = ("fsck", "slw", "grey", "norad")
STYLE = {
    "fsck": dict(color="#c0392b", ls="-", lw=2.2, label="FSCK table, 16 g points"),
    "slw": dict(color="#7b2cbf", ls="--", lw=1.6, label="SLW table, 10 grey gases"),
    "grey": dict(color="#e08a1e", ls=":", lw=1.9, label="grey, κ = 0.151 1/m (Planck mean)"),
    "norad": dict(color="#1f5fa8", ls="-.", lw=1.4, label="no radiation"),
}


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


def record(out):
    with open(os.path.join(out, "result.json")) as f:
        return json.load(f)["solves"][0]


def wall_power(out):
    """Heat through the outer face of the lower wall: flux (W/m²) and W per metre of depth."""
    x, t = line(out, "wall_outer")
    q = K_STEEL * (t - T_COOL) / (DY / 2)
    return x, q, np.sum(q) * (x[1] - x[0])


def field_picture(runs, png):
    shown = [(k, runs[k]) for k in ("fsck", "grey", "norad") if runs.get(k)]
    fig, axes = plt.subplots(len(shown), 1, figsize=(12, 0.9 + 2.25 * len(shown)), sharex=True)
    titles = {"fsck": "gas radiates, FSCK look-up table",
              "grey": "grey gas of the table's Planck mean",
              "norad": "no radiation"}
    for ax, (key, out) in zip(np.atleast_1d(axes), shown):
        cen, v = cells(os.path.join(out, "fields.vtkhdf"))
        xs, ys, g = grid(cen, v)
        dx = xs[1] - xs[0]
        im = ax.pcolormesh(np.append(xs - dx / 2, xs[-1] + dx / 2),
                           np.append(ys - DY / 2, ys[-1] + DY / 2) * 1e3,
                           g, cmap=RAINBOW, vmin=400.0, vmax=1500.0, shading="flat")
        for y in (D, H - D):
            ax.axhline(y * 1e3, color="k", lw=0.7)
        ax.set_aspect(1.0 / 1e3 * 2.0)
        ax.set_ylabel("y (mm)")
        ax.set_yticks([0, 60, 120, 180, 240])
        ax.text(1.0, 1.03, titles[key], transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
    np.atleast_1d(axes)[-1].set_xlabel(
        "x (m), flue gas at 1500 K enters at x = 0; steel walls at y < 20 mm and y > 220 mm, cooled to 400 K outside")
    cb = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.015)
    cb.set_label("temperature (K)")
    fig.suptitle("Flue-gas duct between cooled steel walls (synthetic gas, x_H2O 0.10, x_CO2 0.06, 1 m/s)",
                 fontsize=11, x=0.45)
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)


def profile_picture(runs, png):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6))
    for key in KEYS:
        out = runs.get(key)
        if not out:
            continue
        x, q, total = wall_power(out)
        s = dict(STYLE[key])
        s["label"] = f"{s['label']}: {total * 2 / 1e3:.1f} kW/m"
        a.plot(x, q / 1e3, **s)
        xc, tc = line(out, "gas_centre")
        b.plot(xc, tc, **STYLE[key])
    a.set_xlabel("x (m)")
    a.set_ylabel("heat flux into the cooling (kW/m²)")
    a.set_title("Heat through the steel wall (both walls, per metre of depth, in the legend)", fontsize=10)
    a.set_yscale("log")
    a.legend(fontsize=8)
    a.grid(alpha=0.3, which="both")
    b.set_xlabel("x (m)")
    b.set_ylabel("gas temperature on the centre plane (K)")
    b.set_title("Flue gas along the duct", fontsize=10)
    b.legend(fontsize=8)
    b.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(png, dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    runs = {k: (None if v == "-" else v) for k, v in zip(KEYS, sys.argv[1:5])}
    out = sys.argv[5]
    os.makedirs(out, exist_ok=True)
    for k, r in runs.items():
        if not r:
            continue
        s = record(r)
        rad = s.get("radiation")
        msg = f"{k}: {s['iterations']} iterations, through both walls {wall_power(r)[2] * 2:.0f} W per metre of depth"
        if rad:
            walls = sum(w["net"] for w in rad["walls"] if w["name"].startswith("interface"))
            msg += (f", radiation into the walls {walls / DEPTH:.0f} W/m, gas {rad['gas'] / DEPTH:.0f} W/m, "
                    f"calls {rad['calls']}, relative error {rad['relative_error']:.1e}")
            sp = rad.get("spectral")
            if sp:
                msg += f", {sp['model']} {sp['gases']} gases ({sp['source'].rsplit('(', 1)[-1].rstrip(')')})"
        print(msg)
    field_picture(runs, os.path.join(out, "flue_gas_duct_kdist_temperature.png"))
    profile_picture(runs, os.path.join(out, "flue_gas_duct_kdist_profiles.png"))


if __name__ == "__main__":
    main()
