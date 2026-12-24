"""Fog with the turbulence–nucleation interaction (fog track C7; gallery and
recipe `fog-turbulence`).

fog_pdf_plume.png: the warm humid jet of gallery 390d into cold air on its
axisymmetric wedge, the cell mean (fog_humid_plume, upper half) against
the presumed β-PDF of the mixture fraction (fog_pdf_plume, lower half):
the segregation of the mixture fraction with its contours, the nucleation
rate at the cell mean and over the PDF (both from the PDF run, at the same
state), the fog liquid, the droplets per cm³ and their mean diameter, and
over time the droplets nucleated per second and the vapour turned into fog
of both runs (fog.csv).

    pip install matplotlib h5py numpy
    target/release/foehn flow examples/cases/flow/fog_humid_plume.toml --out output/fog_humid_plume
    target/release/foehn flow examples/cases/flow/fog_pdf_plume.toml --out output/fog_pdf_plume
    python3 -m tools.plot.fog_turbulence_pdf OUT_DIR output/fog_humid_plume output/fog_pdf_plume
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from tools.plot.fog_fields import NUMBER_SCALE, cells, col, field, history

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


def fog_of(d):
    """Fog liquid (g/kg), droplets per cm³, d10 (nm); NaN without fog."""
    yl = field(d, "Y_H2O_L") * 1000.0
    m0, m1 = field(d, "fog_m0"), field(d, "fog_m1")
    ok = (yl > 0.01) & (m0 > 0.0) & (m1 > 0.0)
    n = np.where(ok, m0 / NUMBER_SCALE * density(d) * 1e-6, np.nan)
    d10 = np.where(ok, 2.0 * m1 / np.where(ok, m0, 1.0) * 1000.0, np.nan)
    return yl, n, d10


def log_rate(j):
    """log10 of a nucleation rate per cm³ and second; NaN below 1."""
    j = j * 1e-6
    return np.where(j >= 1.0, np.log10(np.maximum(j, 1.0)), np.nan)


def halves(upper, lower):
    return np.concatenate([upper, lower])


def panel(fig, ax, tri, v, cmap, label, lim, log=False):
    """One field over the mirrored halves; NaN cells white."""
    cm = plt.get_cmap(cmap).copy()
    cm.set_bad("white")
    fin = v[np.isfinite(v)]
    if lim is None:
        lim = (np.percentile(fin, [1, 99]) if fin.size else (1.0, 10.0))
    lo, hi = lim
    t = mtri.Triangulation(tri.x, tri.y, tri.triangles, mask=tri.mask)
    t.set_mask(np.isnan(v[tri.triangles]).any(axis=1) | (tri.mask if tri.mask is not None else False))
    norm = matplotlib.colors.LogNorm(vmin=lo, vmax=hi) if log else matplotlib.colors.Normalize(lo, hi)
    tc = ax.tripcolor(t, np.where(np.isfinite(v), np.clip(v, lo, hi), lo), shading="gouraud", cmap=cm, norm=norm)
    fig.colorbar(tc, ax=ax, label=label, shrink=0.95, pad=0.01)
    ax.set_aspect("equal")
    return t


def plume(out, mean_run, pdf_run):
    cen, dm = cells(mean_run)
    cen2, dp = cells(pdf_run)
    if cen.shape != cen2.shape or np.abs(cen - cen2).max() > 1e-9:
        raise SystemExit("the two runs are not on the same mesh")
    x = cen[:, 0]
    r = np.hypot(cen[:, 1], cen[:, 2])
    X = np.concatenate([x, x]) * 1000.0
    Rr = np.concatenate([r, -r]) * 1000.0
    tri = mtri.Triangulation(X, Rr)
    xy = np.c_[X, Rr][tri.triangles]
    # no triangles across the axis (the two halves are different runs)
    tri.set_mask((np.ptp(xy, axis=1).max(axis=1) > 25.0) | (np.ptp(np.sign(xy[:, :, 1]), axis=1) > 1.0))
    seg, xi = field(dp, "fog_segregation"), field(dp, "fog_mixture_fraction")
    jm, jp = log_rate(field(dp, "fog_mean_nucleation")), log_rate(field(dp, "fog_pdf_nucleation"))
    ylm, nm_, dm10 = fog_of(dm)
    ylp, np_, dp10 = fog_of(dp)

    def shared(a, b):
        f = np.concatenate([a[np.isfinite(a)], b[np.isfinite(b)]])
        return tuple(np.percentile(f, [1, 99])) if f.size else (1.0, 10.0)

    jhi = np.nanmax(np.concatenate([jm, jp])) if np.isfinite(np.concatenate([jm, jp])).any() else 10.0
    fig = plt.figure(figsize=(12.0, 17.5), constrained_layout=True)
    gs = fig.add_gridspec(6, 1, height_ratios=[1, 1, 1, 1, 1, 0.9])
    rows = [
        (halves(seg, seg), "viridis", "segregation of the mixture fraction (-)", (0.0, max(np.nanmax(seg), 1e-3)), False),
        (halves(jm, jp), "inferno", "nucleation rate: log10 J (1/(cm³ s))", (0.0, jhi), False),
        (halves(ylm, ylp), "magma", "fog liquid H2O(L) (g per kg gas)", shared(ylm, ylp), False),
        (halves(nm_, np_), "cividis", "fog droplets per cm³", shared(nm_, np_), True),
        (halves(dm10, dp10), "plasma", "mean fog droplet diameter d10 (nm)", shared(dm10, dp10), True),
    ]
    tags = [
        ("mixture fraction (contours)", "β-PDF run"),
        ("at the cell mean", "over the β-PDF"),
        ("cell mean (390d)", "β-PDF (407y)"),
        ("cell mean (390d)", "β-PDF (407y)"),
        ("cell mean (390d)", "β-PDF (407y)"),
    ]
    for i, (v, cmap, label, lim, log) in enumerate(rows):
        ax = fig.add_subplot(gs[i])
        if i == 1:
            # single cells nucleate: marks, triangles would drop them
            ok = np.isfinite(v)
            sc = ax.scatter(X[ok], Rr[ok], c=v[ok], s=14, marker="s", linewidths=0, cmap=cmap, vmin=lim[0], vmax=lim[1])
            fig.colorbar(sc, ax=ax, label=label, shrink=0.95, pad=0.01)
            ax.set_aspect("equal")
        else:
            t = panel(fig, ax, tri, v, cmap, label, lim, log)
        if i == 0:
            cs = ax.tricontour(t, halves(xi, xi), levels=[0.05, 0.14, 0.3, 0.6], colors="white", linewidths=0.8)
            ax.clabel(cs, fmt="ξ %.2f", fontsize=7)
        ax.set_xlim(0.0, X.max())
        ax.set_ylim(-50.0, 50.0)
        ax.set_ylabel("r (mm)")
        ax.axhline(0.0, color="k", lw=0.6)
        ax.plot([0, 0], [-10, 10], color="tab:red", lw=5, solid_capstyle="butt")
        for y, text in [(44.0, tags[i][0]), (-48.0, tags[i][1])]:
            ax.text(X.max() * 0.99, y, text, ha="right", va="bottom", fontsize=9,
                    bbox=dict(facecolor="white", alpha=0.75, edgecolor="none", pad=1.5))
        if i == 0:
            ax.set_title(
                "Humid air at 90 °C into air at −5 °C: fog nucleation at the cell mean (top) and over a β-PDF of the mixture fraction (bottom)",
                fontsize=11,
            )
        if i == len(rows) - 1:
            ax.set_xlabel("x (mm)")
    ax = fig.add_subplot(gs[5])
    for run, name, c in [(mean_run, "cell mean", "tab:blue"), (pdf_run, "β-PDF", "tab:red")]:
        h = history(run)
        ax.semilogy(col(h, "time"), np.maximum(col(h, "nucleated_s"), 1.0), color=c, lw=1.6, label=f"{name}: droplets nucleated per second")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("droplets nucleated per second (-)")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=9)
    a2 = ax.twinx()
    for run, c in [(mean_run, "tab:blue"), (pdf_run, "tab:red")]:
        h = history(run)
        a2.plot(col(h, "time"), col(h, "condensed_kg_s") * 1e6, color=c, lw=1.0, ls="--")
    a2.set_ylabel("vapour turned into fog (mg/s, dashed)")
    fig.savefig(os.path.join(out, "fog_pdf_plume.png"), dpi=100)
    plt.close(fig)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    plume(out, sys.argv[2], sys.argv[3])


if __name__ == "__main__":
    main()
