"""Fog optics and the fog in the radiation (fog track C9, D489; gallery and
recipe `fog-optics`).

fog_optics_duct.png: the exhaust duct of fog_optics_duct.toml under its
heated ceiling, with the fog droplets in the radiation: the fog liquid,
the Sauter diameter of the droplets, the visibility of green light
(Koschmieder) and the Planck-mean absorption coefficient of the droplets
(derived field `fog-optics`), the temperature, and along the floor the
radiation it absorbs with and without the fog in the radiation (the run
`--set fog.optics.radiation=false`).

fog_optics_mie.png: the Mie table of liquid water (tool `radiation.mie`):
the Planck-mean absorption and scattering efficiencies and the asymmetry
factor over the droplet radius at three temperatures, the extinction
efficiency of green light, and the absorption per gram of liquid (the mass
absorption coefficient) over the radius.

    pip install matplotlib h5py numpy
    target/ci/foehn flow examples/cases/flow/fog_optics_duct.toml --out output/fog_optics_duct
    target/ci/foehn flow examples/cases/flow/fog_optics_duct.toml --out output/fog_optics_duct_off \
        --set fog.optics.radiation=false
    echo '{"output":"output/water_mie.json"}' | target/ci/foehn call radiation.mie --input -
    python3 -m tools.plot.fog_optics OUT_DIR output/fog_optics_duct output/fog_optics_duct_off output/water_mie.json
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.fog_fields import cells, field


def wall_rows(run, name):
    """x (m) and the absorbed radiation (W/m²) of the faces of one wall."""
    path = os.path.join(run, "radiation_walls.csv")
    rows = [l.strip().split(",") for l in open(path) if not l.startswith("#")]
    head = rows[0]
    if "absorbed" not in head:
        raise SystemExit(f"radiation_walls.csv has no column `absorbed`; it has {', '.join(head)}")
    ix, ia = head.index("x"), head.index("absorbed")
    pts = sorted((float(r[ix]), float(r[ia])) for r in rows[1:] if r[0] == name)
    if not pts:
        names = sorted({r[0] for r in rows[1:]})
        raise SystemExit(f"radiation_walls.csv has no wall `{name}`; it has {', '.join(names)}")
    return np.array(pts).T


def panel(fig, ax, tri, v, cmap, label, lim, log=False):
    cm = plt.get_cmap(cmap).copy()
    cm.set_bad("white")
    fin = v[np.isfinite(v) & ((v > 0) if log else True)]
    if log:
        v = np.where(v > 0, v, np.nan)
    lo, hi = lim if lim is not None else (np.percentile(fin, [1, 99]) if fin.size else (1.0, 10.0))
    t = mtri.Triangulation(tri.x, tri.y, tri.triangles)
    t.set_mask(np.isnan(v[tri.triangles]).any(axis=1))
    norm = matplotlib.colors.LogNorm(vmin=lo, vmax=hi) if log else matplotlib.colors.Normalize(lo, hi)
    tc = ax.tripcolor(t, np.where(np.isfinite(v), np.clip(v, lo, hi), lo), shading="gouraud", cmap=cm, norm=norm)
    fig.colorbar(tc, ax=ax, label=label, shrink=0.95, pad=0.01)
    ax.set_aspect("equal")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 0.2)
    ax.set_ylabel("y (m)")
    ax.plot([0.0, 0.05], [0.0, 0.0], color="tab:cyan", lw=5, solid_capstyle="butt")
    ax.plot([0.0, 1.0], [0.2, 0.2], color="tab:red", lw=4, solid_capstyle="butt")


def duct(out, run, ref):
    cen, d = cells(run)
    tri = mtri.Triangulation(cen[:, 0], cen[:, 1])
    lwc = field(d, "fog_liquid_content") * 1000.0
    fog = lwc > 0.01
    nan = np.where(fog, 1.0, np.nan)
    d32 = field(d, "fog_d32") * 1e6 * nan
    vis = field(d, "fog_visibility")
    kap = field(d, "fog_absorption") * nan
    temp = field(d, "temperature") - 273.15
    fig = plt.figure(figsize=(12.0, 15.0), constrained_layout=True)
    gs = fig.add_gridspec(6, 1, height_ratios=[1, 1, 1, 1, 1, 1.15])
    rows = [
        (np.where(fog, lwc, np.nan), "magma", "fog liquid (g/m³)", (0.01, max(lwc.max(), 0.1)), True),
        (d32, "plasma", "Sauter diameter d32 (µm)", None, True),
        (vis, "cividis", "visibility, green light (m)", (0.1, 100.0), True),
        (kap, "inferno", "droplet absorption κ (1/m, Planck mean)", None, True),
        (temp, "turbo", "temperature (°C)", None, False),
    ]
    for i, (v, cmap, label, lim, log) in enumerate(rows):
        ax = fig.add_subplot(gs[i])
        panel(fig, ax, tri, v, cmap, label, lim, log)
        if i == 0:
            ax.set_title(
                "Fog in an exhaust duct under a ceiling at 200 °C: the droplets absorb its radiation (Mie, water)",
                fontsize=11,
            )
        if i == 4:
            ax.set_xlabel("x (m)")
    ax = fig.add_subplot(gs[5])
    for path, label, color in [(run, "fog in the radiation", "tab:red"), (ref, "fog transparent", "tab:gray")]:
        x, a = wall_rows(path, "floor")
        ax.plot(x, a, color=color, lw=2.0, label=label)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("radiation the floor absorbs (W/m²)")
    ax.set_xlim(0.0, 1.0)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.savefig(os.path.join(out, "fog_optics_duct.png"), dpi=100)
    plt.close(fig)


def mie(out, table):
    t = json.load(open(table))
    r = np.array(t["radius"]) * 1e6
    temps = np.array(t["temperature"])
    qa, qs, g = (np.array(t[k]) for k in ("q_abs", "q_sca", "g"))
    qv = np.array(t["q_ext_visible"])
    fig, axs = plt.subplots(2, 2, figsize=(12.0, 8.5), constrained_layout=True)
    colors = {300.0: "tab:blue", 600.0: "tab:orange", 1200.0: "tab:red"}
    for temp, color in colors.items():
        j = int(np.argmin(abs(temps - temp)))
        axs[0, 0].loglog(r, qa[:, j], color=color, lw=2, label=f"Q_abs, {temps[j]:.0f} K")
        axs[0, 0].loglog(r, np.maximum(qs[:, j], 1e-12), color=color, lw=1.5, ls="--", label=f"Q_sca, {temps[j]:.0f} K")
        axs[0, 1].semilogx(r, g[:, j], color=color, lw=2, label=f"{temps[j]:.0f} K")
        mass = 3.0 * qa[:, j] / (4.0 * r * 1e-6 * 998.0e3)
        axs[1, 1].loglog(r, mass, color=color, lw=2, label=f"{temps[j]:.0f} K")
    axs[0, 0].set_ylim(1e-6, 5.0)
    axs[0, 0].set_ylabel("Planck-mean efficiency (-)")
    axs[0, 0].set_title("absorption and scattering of thermal radiation")
    axs[0, 1].set_ylabel("asymmetry factor g (-)")
    axs[0, 1].set_title("forward scattering of the droplets")
    axs[1, 0].semilogx(r, qv, color="tab:green", lw=2)
    axs[1, 0].axhline(2.0, color="k", lw=0.8, ls=":")
    axs[1, 0].set_ylabel("Q_ext of green light (-)")
    axs[1, 0].set_title("visible extinction (0.50 to 0.60 µm): → 2 for large droplets")
    axs[1, 1].set_ylabel("absorption per gram of liquid (m²/g)")
    axs[1, 1].set_title("mass absorption: flat for small droplets, ∝ 1/r for large")
    for ax in axs.flat:
        ax.set_xlabel("droplet radius (µm)")
        ax.grid(alpha=0.3, which="both")
        ax.set_xlim(r[0], r[-1])
    for ax in (axs[0, 0], axs[0, 1], axs[1, 1]):
        ax.legend(fontsize=8)
    fig.suptitle(f"Mie table of liquid water ({t['provenance']})", fontsize=11)
    fig.savefig(os.path.join(out, "fog_optics_mie.png"), dpi=100)
    plt.close(fig)


def main():
    out, run, ref, table = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    duct(out, run, ref)
    mie(out, table)


if __name__ == "__main__":
    main()
