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

lbl_slw.png (RA4 groundwork): left, the absorption-line blackbody
distribution function F(C) of the hottest and a cold layer at several
blackbody temperatures (the SLW tables); middle, the SLW wall flux error
against the exact slab as grey gases are added, next to FSCK with 32 g
points; right, the radiative source along the slab, exact, FSCK and SLW.

lbl_tables.png (RA4 part 1): left, the FSCK look-up table: k(T₀, φ; g)
over the gas temperature and g for the middle mixture of the table; middle,
the stretching factors a(T, T₀, g) of the reference spectrum; right, the
radiative source along the slab, exact, FSCK and SLW from the layers' own
spectra and from the interpolating tables.

    pip install matplotlib numpy
    python3 -m tools.plot.lbl_reference slab output/lbl_synthetic_slab docs/figures/gallery/lbl_slab.png
    python3 -m tools.plot.lbl_reference box output/lbl_synthetic_box docs/figures/gallery/lbl_box.png
    python3 -m tools.plot.lbl_reference fsck output/lbl_synthetic_fsck_wsgg docs/figures/gallery/lbl_fsck_wsgg.png
    python3 -m tools.plot.lbl_reference slw output/lbl_synthetic_slw docs/figures/gallery/lbl_slw.png
    python3 -m tools.plot.lbl_reference tables output/lbl_synthetic_tables docs/figures/gallery/lbl_tables.png

after

    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_slab.json
    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_box.json
    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_fsck_wsgg.json
    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_slw.json
    target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_tables.json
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


def slw(out, png):
    out = Path(out)
    ad = read_csv(out / "albdf.csv")
    cs = need(ad, "cross_section_m2_mol", out / "albdf.csv")
    ff = need(ad, "F", out / "albdf.csv")
    tb = need(ad, "planck_temperature_K", out / "albdf.csv")
    tg = need(ad, "temperature_K", out / "albdf.csv")
    state = np.array(ad["state"])
    cv = read_csv(out / "slw_convergence.csv")
    ng = need(cv, "gases", out / "slw_convergence.csv")
    e0 = need(cv, "error_0", out / "slw_convergence.csv")
    e1 = need(cv, "error_1", out / "slw_convergence.csv")
    sl = read_csv(out / "slab.csv")
    x = need(sl, "x_m", out / "slab.csv")
    t = need(sl, "temperature_K", out / "slab.csv")
    ex = need(sl, "source_exact_W_m3", out / "slab.csv")
    fs = need(sl, "source_fsck_W_m3", out / "slab.csv")
    sw = need(sl, "source_slw_W_m3", out / "slab.csv")
    s = json.loads((out / "lbl.json").read_text())["slab"]
    cmap = matplotlib.colormaps[RAINBOW]

    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.7))
    ax = axs[0]
    hot = sl["state"][int(np.argmax(t))]
    cold = sl["state"][int(np.argmin(t))]
    tbs = sorted(set(tb))
    for name, style in [(hot, "-"), (cold, "--")]:
        for i, tv in enumerate(tbs):
            sel = (state == name) & (tb == tv)
            lab = f"{name} ({tg[sel][0]:.0f} K), T_b {tv:.0f} K"
            ax.semilogx(cs[sel], ff[sel], style, color=cmap(0.1 + 0.8 * i / max(len(tbs) - 1, 1)), lw=1.5, label=lab)
    ax.set_xlabel("absorption cross section C (m²/mol)")
    ax.set_ylabel("F(C): blackbody fraction with C_η < C")
    ax.set_ylim(0.0, 1.02)
    ax.set_title("ALBDF of the states (SLW tables)", fontsize=9.5)
    ax.legend(loc="lower right", fontsize=6.5, frameon=False)

    ax = axs[1]
    fe = s["fsck_wall_error"]
    lo, hi = -30.0, 20.0
    for k, (err, mk, c, lab) in enumerate([(e0, "o", cmap(0.15), "SLW, wall at x = 0"), (e1, "s", cmap(0.85), "SLW, wall at x = 1 m")]):
        y = 100 * err
        ax.semilogx(ng, np.clip(y, lo, hi), mk + "-", ms=4, lw=1.4, color=c, label=lab)
        for n, v in zip(ng, y):
            if v > hi or v < lo:
                ax.annotate(f"{v:+.0f} %", (n, np.clip(v, lo, hi)), textcoords="offset points", xytext=(7, -4 - 10 * k if v > hi else 2 + 10 * (1 - k)), fontsize=7, color=c)
    ax.set_ylim(lo - 2.0, hi + 2.0)
    ax.axhline(100 * fe[0], color=cmap(0.15), lw=1.0, ls=":", label=f"FSCK 32 g points, x = 0 ({100 * fe[0]:+.1f} %)")
    ax.axhline(100 * fe[1], color=cmap(0.85), lw=1.0, ls=":", label=f"FSCK 32 g points, x = 1 m ({100 * fe[1]:+.1f} %)")
    ax.axhline(0.0, color="#999999", lw=0.6)
    ax.set_xlabel("number of grey gases (plus the transparent one)")
    ax.set_ylabel("wall flux error against line by line (%)")
    ax.set_title("SLW converges to the FSCK answer (off-scale values labelled)", fontsize=9.5)
    ax.legend(loc="lower right", fontsize=7, frameon=False)

    ax = axs[2]
    ax2 = ax.twinx()
    ax2.plot(x, t, color="#bbbbbb", lw=1.2, label="temperature")
    ax2.set_ylabel("temperature (K)", color="#888888")
    ex0 = s["exact_wall_net"][0]
    se = s["slw_wall_error"][0]
    ax.plot(x, ex / 1e3, color=cmap(0.02), lw=2.2, label="exact line by line")
    ax.plot(x, fs / 1e3, "o-", ms=3.5, lw=1.0, color=cmap(0.45), label=f"FSCK, 32 g points (wall {100 * fe[0]:+.1f} %)")
    ax.plot(x, sw / 1e3, "s-", ms=3.5, lw=1.0, color=cmap(0.92), label=f"SLW, 10 grey gases (wall {100 * se:+.1f} %)")
    ax.axhline(0.0, color="#999999", lw=0.6)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("radiative source (kW/m³)")
    ax.set_title(f"Slab of 1 m, peak 1800 K: wall flux {ex0:.0f} W/m² exact", fontsize=9.5)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    print(png, s["exact_wall_net"], s["fsck_wall_net"], s["slw_wall_net"])


def tables(out, png):
    out = Path(out)
    tf = out / "fsck_table.json"
    if not tf.exists():
        sys.exit(f"{tf}: missing; the folder has: {', '.join(p.name for p in out.iterdir())}")
    tab = json.loads(tf.read_text())
    sl = read_csv(out / "slab.csv")
    x = need(sl, "x_m", out / "slab.csv")
    t = need(sl, "temperature_K", out / "slab.csv")
    ex = need(sl, "source_exact_W_m3", out / "slab.csv")
    fs = need(sl, "source_fsck_W_m3", out / "slab.csv")
    sw = need(sl, "source_slw_W_m3", out / "slab.csv")
    ft = need(sl, "source_fsck_table_W_m3", out / "slab.csv")
    st = need(sl, "source_slw_table_W_m3", out / "slab.csv")
    s = json.loads((out / "lbl.json").read_text())["slab"]
    cmap = matplotlib.colormaps[RAINBOW]

    temps = np.array(tab["temperatures"])
    g = np.array(tab["g"])
    n = len(g)
    dims = [len(f) for f in tab["fractions"]]
    mid = [d // 2 for d in dims]
    k = np.array(tab["k"]).reshape([len(temps)] + dims + [n])
    kk = k[(slice(None),) + tuple(mid)]  # [T, node]
    a = np.array(tab["a"]).reshape(len(temps), n)
    mix = ", ".join(f"x_{sp} {tab['fractions'][i][mid[i]]:g}" for i, sp in enumerate(tab["species"]))

    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.7))
    ax = axs[0]
    lk = np.log10(np.maximum(kk.T, 1e-4))
    m = ax.pcolormesh(temps, g, lk, shading="gouraud", cmap=cmap, vmin=-4, vmax=np.ceil(lk.max()))
    fig.colorbar(m, ax=ax, label="log₁₀ k (1/m)")
    ax.set_xlabel("gas temperature T (K)")
    ax.set_ylabel("g₀ (Planck-weighted at T₀)")
    ax.set_title(f"FSCK table k(T₀, φ; g), {mix}, T₀ {tab['t0']:.0f} K", fontsize=9.5)

    ax = axs[1]
    m = ax.pcolormesh(temps, g, a.T, shading="gouraud", cmap=cmap, vmin=0.0, vmax=min(4.0, a.max()))
    fig.colorbar(m, ax=ax, label="a(T, T₀, g)")
    ax.set_xlabel("gas temperature T (K)")
    ax.set_ylabel("g₀")
    ax.set_title(f"Stretching factors of the reference spectrum ({n} g points)", fontsize=9.5)

    ax = axs[2]
    ax2 = ax.twinx()
    ax2.plot(x, t, color="#bbbbbb", lw=1.2, label="temperature")
    ax2.set_ylabel("temperature (K)", color="#888888")
    ex0 = s["exact_wall_net"][0]
    errs = {r["table"]: r["wall_error"][0] for r in s["tables"]}
    ax.plot(x, ex / 1e3, color=cmap(0.02), lw=2.2, label="exact line by line")
    ax.plot(x, fs / 1e3, "o", ms=4, color=cmap(0.3), label=f"FSCK, own spectra ({100 * s['fsck_wall_error'][0]:+.1f} %)")
    ax.plot(x, ft / 1e3, "-", lw=1.3, color=cmap(0.3), label=f"FSCK, table ({100 * errs['fsck_table.json']:+.1f} %)")
    ax.plot(x, sw / 1e3, "s", ms=4, color=cmap(0.85), label=f"SLW, own spectra ({100 * s['slw_wall_error'][0]:+.1f} %)")
    ax.plot(x, st / 1e3, "--", lw=1.3, color=cmap(0.85), label=f"SLW, table ({100 * errs['slw_table.json']:+.1f} %)")
    ax.axhline(0.0, color="#999999", lw=0.6)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("radiative source (kW/m³)")
    ax.set_title(f"Slab of 1 m: wall flux {ex0:.0f} W/m² exact (errors at x = 0)", fontsize=9.5)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.5, frameon=False)
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    print(png, s["exact_wall_net"], s["fsck_wall_net"], s["slw_wall_net"], [(r["table"], r["wall_net"], r["clamped"]) for r in s["tables"]])


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("slab", "box", "fsck", "slw", "tables"):
        sys.exit("usage: python3 -m tools.plot.lbl_reference slab|box|fsck|slw|tables OUT_DIR PNG")
    {"slab": slab, "box": box, "fsck": fsck, "slw": slw, "tables": tables}[sys.argv[1]](sys.argv[2], sys.argv[3])


if __name__ == "__main__":
    main()
