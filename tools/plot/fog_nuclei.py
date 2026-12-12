"""Fog on condensation nuclei (fog track C6; gallery and recipe
`fog-nuclei`).

fog_nuclei_plume.png: the warm, nearly saturated exhaust into cold humid
air on its axisymmetric wedge, mirrored about the axis: temperature,
saturation ratio of the vapour, fog liquid (H2O(L) mass fraction), number
of fog droplets per cm³ and their mean diameter d10 from the QMOM
moments, and over time the nuclei activated per second and the vapour that
turns into fog (fog.csv).

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/fog_nuclei_plume.toml --out output/fog_nuclei_plume
    python3 -m tools.plot.fog_nuclei OUT_DIR output/fog_nuclei_plume
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.fog_fields import NUMBER_SCALE, cells, col, field, history, panel

#: molar masses (kg/mol) of the species of the case, the closure N2 last
MOLAR = {"H2O": 0.018015, "O2": 0.031999, "N2": 0.028013}
P0, R = 101325.0, 8.314462618


def density(d):
    """Gas density from the ideal gas of the mixture (the fog liquid holds
    no moles)."""
    yv, yo, yl = field(d, "Y_H2O"), field(d, "Y_O2"), field(d, "Y_H2O_L")
    yn = 1.0 - yv - yo - yl
    moles = yv / MOLAR["H2O"] + yo / MOLAR["O2"] + yn / MOLAR["N2"]
    return P0 / (R * field(d, "temperature") * np.maximum(moles, 1e-12))


def nuclei_fields(d):
    """Temperature (°C), saturation ratio, fog liquid (g/kg), droplets per
    cm³, d10 (µm)."""
    t = field(d, "temperature") - 273.15
    s = field(d, "saturation_ratio")
    yl = field(d, "Y_H2O_L") * 1000.0
    m0, m1 = field(d, "fog_m0"), field(d, "fog_m1")
    ok = (yl > 0.01) & (m0 > 0.0) & (m1 > 0.0)
    n = np.where(ok, m0 / NUMBER_SCALE * density(d) * 1e-6, np.nan)
    d10 = np.where(ok, 2.0 * m1 / np.where(ok, m0, 1.0), np.nan)
    return [
        (t, RAINBOW, "temperature (°C)", None),
        (s, "viridis", "saturation ratio of the vapour (-)", (0.0, None)),
        (yl, "magma", "fog liquid H2O(L) (g per kg gas)", (0.0, None)),
        (n, "cividis", "fog droplets per cm³", "log"),
        (d10, "plasma", "mean fog droplet diameter d10 (µm)", "log"),
    ]


def history_panel(fig, ax, run):
    h = history(run)
    t = col(h, "time")
    ax.semilogy(t, np.maximum(col(h, "activated_s"), 1.0), color="tab:orange", lw=1.5)
    ax.set_ylabel("nuclei activated per second (-)", color="tab:orange")
    ax.set_xlabel("time (s)")
    ax.grid(alpha=0.3)
    a2 = ax.twinx()
    a2.plot(t, col(h, "condensed_kg_s") * 1e6, color="tab:blue", lw=1.8)
    a2.set_ylabel("vapour turned into fog (mg/s)", color="tab:blue")


def plume(out, run):
    cen, d = cells(run)
    x = cen[:, 0]
    r = np.hypot(cen[:, 1], cen[:, 2])
    X = np.concatenate([x, x]) * 1000.0
    Rr = np.concatenate([r, -r]) * 1000.0
    tri = mtri.Triangulation(X, Rr)
    xy = np.c_[X, Rr][tri.triangles]
    tri.set_mask(np.ptp(xy, axis=1).max(axis=1) > 25.0)
    fig = plt.figure(figsize=(12.0, 15.5), constrained_layout=True)
    gs = fig.add_gridspec(6, 1, height_ratios=[1, 1, 1, 1, 1, 0.9])
    for i, (v, cmap, label, lim) in enumerate(nuclei_fields(d)):
        ax = fig.add_subplot(gs[i])
        t = mtri.Triangulation(tri.x, tri.y, tri.triangles, mask=tri.mask)
        panel(fig, ax, t, np.concatenate([v, v]), cmap, label, lim)
        ax.set_xlim(0.0, X.max())
        ax.set_ylim(-50.0, 50.0)
        ax.set_ylabel("r (mm)")
        ax.plot([0, 0], [-10, 10], color="tab:red", lw=5, solid_capstyle="butt")
        if i == 0:
            ax.set_title(
                "Exhaust at 40 °C, 95 % RH into air at 0 °C: fog on condensation nuclei at S up to 1.9",
                fontsize=11,
            )
        if i == 4:
            ax.set_xlabel("x (mm)")
    history_panel(fig, fig.add_subplot(gs[5]), run)
    fig.savefig(os.path.join(out, "fog_nuclei_plume.png"), dpi=100)
    plt.close(fig)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    plume(out, sys.argv[2])


if __name__ == "__main__":
    main()
