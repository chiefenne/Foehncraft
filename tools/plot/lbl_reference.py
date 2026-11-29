"""Line-by-line reference of gas radiation (RA3, gallery entry of radiation.lbl).

lbl_slab.png: left, the spectral absorption coefficient of the open synthetic
gas (bands filed as water vapour and carbon dioxide, not their real spectra)
in the hottest and in a cold layer, line by line; middle, the spectral net
flux into the wall; right, temperature and radiative source along the slab,
exact line-by-line against spectral Monte Carlo.

lbl_box.png: the radiative source on a cut through the hot zone of the box
and the net flux into the floor and the grey end wall, spectral Monte Carlo.

lbl_fsck_wsgg.png (RA3 part 2): left, the k-distributions k(g) of the hottest
and a cold layer at several Planck temperatures; middle, the total
emissivities line by line and our own fitted WSGG model; right, the radiative
source along the slab, exact line by line, FSCK and the fitted WSGG model.

    pip install matplotlib numpy
    python3 -m tools.plot.lbl_reference slab output/lbl_synthetic_slab docs/figures/gallery/lbl_slab.png
    python3 -m tools.plot.lbl_reference box output/lbl_synthetic_box docs/figures/gallery/lbl_box.png
    python3 -m tools.plot.lbl_reference fsck output/lbl_synthetic_fsck_wsgg docs/figures/gallery/lbl_fsck_wsgg.png

after

    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_slab.json
    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_box.json
    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_fsck_wsgg.json
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW


def read_csv(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    head = rows[0]
    data = {h: [] for h in head}
    for r in rows[1:]:
        for h, v in zip(head, r):
            data[h].append(v)
    return data


def need(data, key, path):
    if key not in data:
        sys.exit(f"{path}: no column `{key}`; the file has: {', '.join(data)}")
    return np.array(data[key], dtype=float)


def slab(out, png):
    out = Path(out)
    sp = read_csv(out / "spectra.csv")
    eta = need(sp, "wavenumber", out / "spectra.csv")
    sl = read_csv(out / "slab.csv")
    x = need(sl, "x_m", out / "slab.csv")
    t = need(sl, "temperature_K", out / "slab.csv")
    ex = need(sl, "source_exact_W_m3", out / "slab.csv")
    mc = need(sl, "source_mc_W_m3", out / "slab.csv")
    err = need(sl, "source_mc_error_W_m3", out / "slab.csv")
    hot = sl["state"][int(np.argmax(t))]
    cold = sl["state"][int(np.argmin(t))]
    fl = read_csv(out / "slab_spectral_flux.csv")
    q0 = need(fl, "wall0_net_W_m2_cm", out / "slab_spectral_flux.csv")
    res = json.loads((out / "lbl.json").read_text())
    s = res["slab"]

    cmap = matplotlib.colormaps[RAINBOW]
    fig, axs = plt.subplots(1, 3, figsize=(14.0, 4.6), gridspec_kw={"width_ratios": [1.25, 1.0, 1.0]})
    ax = axs[0]
    for name, colour, lw in [(cold, cmap(0.12), 0.35), (hot, cmap(0.88), 0.35)]:
        k = need(sp, f"kappa_{name}", out / "spectra.csv")
        tt = t[sl["state"].index(name)]
        ax.semilogy(eta, np.maximum(k, 1e-8), color=colour, lw=lw, label=f"{name}, {tt:.0f} K")
    ax.set_ylim(1e-6, 1e3)
    ax.set_xlim(eta[0], eta[-1])
    ax.set_xlabel("wavenumber (cm⁻¹)")
    ax.set_ylabel("absorption coefficient κ_η (1/m)")
    ax.set_title("Line by line: κ_η of the hottest and a cold layer", fontsize=9.5)
    ax.legend(loc="upper right", fontsize=8, frameon=False)

    ax = axs[1]
    ax.fill_between(eta, 0.0, q0, color=cmap(0.7), lw=0)
    ax.plot(eta, q0, color=cmap(0.95), lw=0.3)
    ax.set_xlim(eta[0], eta[-1])
    ax.set_xlabel("wavenumber (cm⁻¹)")
    ax.set_ylabel("spectral net flux into the wall (W/(m² cm⁻¹))")
    ax.set_title(f"Into the wall at x = 0: {s['exact_wall_net'][0]:.0f} W/m² (exact)", fontsize=9.5)

    ax = axs[2]
    ax2 = ax.twinx()
    ax2.plot(x, t, color=cmap(0.9), lw=1.6, label="temperature")
    ax2.set_ylabel("temperature (K)", color=cmap(0.9))
    ax.plot(x, ex / 1e3, color=cmap(0.05), lw=2.0, label="source, exact line by line")
    ax.errorbar(x, mc / 1e3, yerr=3 * err / 1e3, fmt="o", ms=3.5, color=cmap(0.35), label="source, spectral Monte Carlo (±3σ)")
    ax.axhline(0.0, color="#999999", lw=0.6)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("radiative source (kW/m³)")
    dev = s.get("largest_deviation_in_errors")
    ax.set_title(f"Exact and Monte Carlo: largest difference {dev:.1f} σ", fontsize=9.5)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    print(png, s["exact_wall_net"], s["monte_carlo_wall_net"], dev)


def box(out, png):
    out = Path(out)
    c = read_csv(out / "box_cells.csv")
    x = need(c, "x_m", out / "box_cells.csv")
    y = need(c, "y_m", out / "box_cells.csv")
    z = need(c, "z_m", out / "box_cells.csv")
    src = need(c, "source_W_m3", out / "box_cells.csv")
    xs, ys, zs = np.unique(x), np.unique(y), np.unique(z)
    nx, ny, nz = len(xs), len(ys), len(zs)
    s3 = src.reshape(nz, ny, nx)
    w = read_csv(out / "box_walls.csv")
    wall = need(w, "wall", out / "box_walls.csv").astype(int)
    a = need(w, "a", out / "box_walls.csv").astype(int)
    b = need(w, "b", out / "box_walls.csv").astype(int)
    q = need(w, "net_flux_W_m2", out / "box_walls.csv")
    res = json.loads((out / "lbl.json").read_text())

    k = int(np.argmin(np.abs(zs - 0.4)))
    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.4), gridspec_kw={"width_ratios": [1.6, 1.6, 1.0]})
    ax = axs[0]
    m = ax.pcolormesh(xs, ys, s3[k] / 1e3, cmap=RAINBOW + "_r", shading="nearest")
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(f"Radiative source on the cut z = {zs[k]:.2f} m", fontsize=9.5)
    fig.colorbar(m, ax=ax, label="absorbed − emitted (kW/m³)", shrink=0.85)

    ax = axs[1]
    sel = wall == 4
    grid = np.zeros((ny, nx))
    grid[b[sel], a[sel]] = q[sel]
    m = ax.pcolormesh(xs, ys, grid / 1e3, cmap=RAINBOW, shading="nearest")
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    p = res["box"]["wall_power"][4]
    ax.set_title(f"Net flux into the floor z = 0: {p[0] / 1e3:.2f} ± {p[1] / 1e3:.2f} kW", fontsize=9.5)
    fig.colorbar(m, ax=ax, label="net flux (kW/m²)", shrink=0.85)

    ax = axs[2]
    sel = wall == 1
    grid = np.zeros((nz, ny))
    grid[b[sel], a[sel]] = q[sel]
    m = ax.pcolormesh(ys, zs, grid / 1e3, cmap=RAINBOW, shading="nearest")
    ax.set_aspect("equal")
    ax.set_xlabel("y (m)")
    ax.set_ylabel("z (m)")
    p = res["box"]["wall_power"][1]
    ax.set_title(f"Grey end wall x = 2 m (ε 0.7): {p[0] / 1e3:.2f} kW", fontsize=9.5)
    fig.colorbar(m, ax=ax, label="net flux (kW/m²)", shrink=0.85)
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    print(png, res["box"]["wall_power"], res["box"]["balance"])


def fsck(out, png):
    out = Path(out)
    kd = read_csv(out / "kdist.csv")
    g = need(kd, "g", out / "kdist.csv")
    kk = need(kd, "k_1_m", out / "kdist.csv")
    tp = need(kd, "planck_temperature_K", out / "kdist.csv")
    tg = need(kd, "temperature_K", out / "kdist.csv")
    state = np.array(kd["state"])
    wt = read_csv(out / "wsgg_table.csv")
    wtt = need(wt, "temperature_K", out / "wsgg_table.csv")
    pl = need(wt, "path_m_atm", out / "wsgg_table.csv")
    el = need(wt, "emissivity_lbl", out / "wsgg_table.csv")
    ew = need(wt, "emissivity_wsgg", out / "wsgg_table.csv")
    sl = read_csv(out / "slab.csv")
    x = need(sl, "x_m", out / "slab.csv")
    t = need(sl, "temperature_K", out / "slab.csv")
    ex = need(sl, "source_exact_W_m3", out / "slab.csv")
    fs = need(sl, "source_fsck_W_m3", out / "slab.csv")
    ws = need(sl, "source_wsgg_W_m3", out / "slab.csv")
    res = json.loads((out / "lbl.json").read_text())
    s = res["slab"]
    w = res["wsgg"]
    cmap = matplotlib.colormaps[RAINBOW]

    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.7))
    ax = axs[0]
    hot = sl["state"][int(np.argmax(t))]
    cold = sl["state"][int(np.argmin(t))]
    tps = sorted(set(tp))
    for name, style in [(hot, "-"), (cold, "--")]:
        for i, tv in enumerate(tps):
            sel = (state == name) & (tp == tv)
            lab = f"{name} ({tg[sel][0]:.0f} K), T_p {tv:.0f} K"
            ax.semilogy(g[sel], np.maximum(kk[sel], 1e-6), style, color=cmap(0.1 + 0.8 * i / max(len(tps) - 1, 1)), lw=1.5, label=lab)
    ax.set_xlabel("g (Planck-weighted fraction of the spectrum)")
    ax.set_ylabel("k(g) (1/m)")
    ax.set_xlim(0.0, 1.0)
    ax.set_title("k-distributions (k < 10⁻⁶ 1/m: the windows)", fontsize=9.5)
    ax.legend(loc="upper left", fontsize=6.5, frameon=False)

    ax = axs[1]
    temps = sorted(set(wtt))
    show = temps[::2]
    for i, tv in enumerate(show):
        sel = wtt == tv
        c = cmap(0.05 + 0.9 * i / max(len(show) - 1, 1))
        ax.loglog(pl[sel], el[sel], "o", ms=3.5, color=c, label=f"{tv:.0f} K line by line")
        ax.loglog(pl[sel], ew[sel], "-", lw=1.4, color=c)
    ax.set_xlabel("pressure path p_a L (m atm)")
    ax.set_ylabel("total emissivity ε")
    ax.set_title(f"Own WSGG fit, {len(w['k'])} grey gases: rms {100 * w['rms_error']:.1f} %, largest {100 * w['max_error']:.1f} %", fontsize=9.5)
    ax.legend(loc="lower right", fontsize=7, frameon=False, title="points: line by line, lines: WSGG", title_fontsize=7)

    ax = axs[2]
    ax2 = ax.twinx()
    ax2.plot(x, t, color="#bbbbbb", lw=1.2, label="temperature")
    ax2.set_ylabel("temperature (K)", color="#888888")
    ex0 = s["exact_wall_net"][0]
    fe = s["fsck_wall_error"][0]
    we = s["wsgg_wall_net"][0] / ex0 - 1.0
    ax.plot(x, ex / 1e3, color=cmap(0.02), lw=2.2, label="exact line by line")
    ax.plot(x, fs / 1e3, "o-", ms=3.5, lw=1.0, color=cmap(0.45), label=f"FSCK, 32 g points (wall {100 * fe:+.1f} %)")
    ax.plot(x, ws / 1e3, "s-", ms=3.5, lw=1.0, color=cmap(0.92), label=f"own WSGG fit (wall {100 * we:+.1f} %)")
    ax.axhline(0.0, color="#999999", lw=0.6)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("radiative source (kW/m³)")
    ax.set_title(f"Slab of 1 m, peak 1800 K: wall flux {ex0:.0f} W/m² exact", fontsize=9.5)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    print(png, s["exact_wall_net"], s["fsck_wall_net"], s["wsgg_wall_net"], w["rms_error"], w["max_error"])


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("slab", "box", "fsck"):
        sys.exit("usage: python3 -m tools.plot.lbl_reference slab|box|fsck OUT_DIR PNG")
    {"slab": slab, "box": box, "fsck": fsck}[sys.argv[1]](sys.argv[2], sys.argv[3])


if __name__ == "__main__":
    main()
