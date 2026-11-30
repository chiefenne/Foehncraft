"""The flue-gas duct of gallery 387a with FSCK and SLW tables built from HITEMP (gallery entry kdist-hitemp).

flue_gas_duct_hitemp_temperature.png: the temperature of gas and steel in
the duct, the height stretched two times; top with the FSCK table from
HITEMP, middle with WSGG (Bordbar 2014), bottom with a grey gas of the
table's Planck mean.

flue_gas_duct_hitemp_profiles.png: left, the heat flux through the lower
steel wall into the cooling along the duct; right, the gas temperature on
the centre plane; for FSCK and SLW from HITEMP, WSGG, the grey gas, the
synthetic FSCK table of gallery 387a and no radiation.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.flue_gas_duct_hitemp FSCK SLW WSGG GREY SYNTHETIC NORAD OUT_DIR

with the output directories of

    target/release/foehn flow examples/cases/flow/cht_flue_gas_duct_fsck.toml --out output/hitemp_fsck --set radiation.gas.table=hitemp_fsck.json

and the same case with `--set radiation.gas.model=slw --set
radiation.gas.table=hitemp_slw.json` (SLW), with `--set
radiation.gas.model=wsgg` (WSGG, Bordbar 2014), with `--set
radiation.gas.model=grey --set
materials.flue-gas.absorption_coefficient=0.8247` (GREY, the Planck mean
of the HITEMP table at 1500 K), as it is (SYNTHETIC, the synthetic table
of gallery 387a) and without its [radiation] tables (NORAD). A run
directory may be `-` to leave that run out.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.flue_gas_duct_kdist import D, DEPTH, DY, H, cells, grid, line, record, wall_power

KEYS = ("fsck", "slw", "wsgg", "grey", "synthetic", "norad")
STYLE = {
    "fsck": dict(color="#c0392b", ls="-", lw=2.4, label="FSCK table from HITEMP, 16 g points"),
    "slw": dict(color="#7b2cbf", ls="--", lw=1.6, label="SLW table from HITEMP, 10 grey gases"),
    "wsgg": dict(color="#138d75", ls="-", lw=1.5, label="WSGG, Bordbar et al. 2014, 4 grey gases"),
    "grey": dict(color="#e08a1e", ls=":", lw=2.0, label="grey, κ = 0.825 1/m (Planck mean)"),
    "synthetic": dict(color="#8a8a8a", ls="-", lw=1.1, label="FSCK table of the synthetic gas (387a)"),
    "norad": dict(color="#1f5fa8", ls="-.", lw=1.4, label="no radiation"),
}
TITLES = {
    "fsck": "FSCK look-up table built from HITEMP (water vapour 2010, carbon dioxide 2024)",
    "wsgg": "WSGG of Bordbar et al. 2014 (4 grey gases)",
    "grey": "grey gas of the table's Planck mean, κ = 0.825 1/m",
}


def field_picture(runs, png):
    shown = [(k, runs[k]) for k in ("fsck", "wsgg", "grey") if runs.get(k)]
    fig, axes = plt.subplots(len(shown), 1, figsize=(12, 0.9 + 2.25 * len(shown)), sharex=True)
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
        ax.text(1.0, 1.03, TITLES[key], transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
    np.atleast_1d(axes)[-1].set_xlabel(
        "x (m), flue gas at 1500 K enters at x = 0; steel walls at y < 20 mm and y > 220 mm, cooled to 400 K outside")
    cb = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.015)
    cb.set_label("temperature (K)")
    fig.suptitle("Flue-gas duct between cooled steel walls, real H₂O/CO₂ spectra (x_H2O 0.10, x_CO2 0.06, 1 m/s)",
                 fontsize=11, x=0.45)
    fig.savefig(png, dpi=130, bbox_inches="tight")
    plt.close(fig)


def profile_picture(runs, png):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.8))
    for key in ("synthetic", "norad", "grey", "wsgg", "slw", "fsck"):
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
    hs, ls = a.get_legend_handles_labels()
    order = [ls.index(l) for k in KEYS for l in ls if l.startswith(STYLE[k]["label"])]
    a.legend([hs[i] for i in order], [ls[i] for i in order], fontsize=7.5)
    a.grid(alpha=0.3, which="both")
    b.set_xlabel("x (m)")
    b.set_ylabel("gas temperature on the centre plane (K)")
    b.set_title("Flue gas along the duct", fontsize=10)
    hs, ls = b.get_legend_handles_labels()
    order = [ls.index(STYLE[k]["label"]) for k in KEYS if STYLE[k]["label"] in ls]
    b.legend([hs[i] for i in order], [ls[i] for i in order], fontsize=7.5)
    b.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(png, dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    runs = {k: (None if v == "-" else v) for k, v in zip(KEYS, sys.argv[1:7])}
    out = sys.argv[7]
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
                    f"calls {rad['calls']}, {rad['seconds']:.1f} s, relative error {rad['relative_error']:.1e}")
        print(msg)
    field_picture(runs, os.path.join(out, "flue_gas_duct_hitemp_temperature.png"))
    profile_picture(runs, os.path.join(out, "flue_gas_duct_hitemp_profiles.png"))


if __name__ == "__main__":
    main()
