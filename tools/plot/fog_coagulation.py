"""Fog that merges, settles and deposits (fog track C8, D512; gallery and
recipe `fog-drift`).

fog_settling_chamber.png: a coarse fog blown into a settling chamber at the
top left: gas speed, fog liquid, Sauter mean diameter d32, droplets per
cm³, how fast merging takes droplets away, and the fog the floor took along
the chamber.
fog_deposition.png: the deposition velocity of six droplet sizes on the
wall of a turbulent pipe on Wood's curve through the measurements, and the
number of droplets of the merging box on the solution of Smoluchowski's
equation by size classes (`merging_number`, written apart from Foehncraft).

    pip install matplotlib h5py numpy
    target/ci/foehn flow examples/cases/flow/fog_settling_chamber.toml --out output/fog_settling_chamber
    target/ci/foehn flow examples/cases/flow/fog_merging_box.toml --out output/fog_merging_box
    for r in 0.4 0.7 1 1.5 2.5 4; do
      target/ci/foehn flow examples/cases/flow/fog_deposition_pipe.toml --out output/fog_pipe_$r \\
        --set fog.initial.median_radius=${r}e-6 --set fog.boundary.xmin.median_radius=${r}e-6
    done
    python3 -m tools.plot.fog_coagulation OUT_DIR output/fog_settling_chamber output/fog_merging_box output/fog_pipe_*
"""
import math
import os
import sys

import numpy as np

K_B, N_A = 1.380649e-23, 6.02214076e23


# ---------------------------------------------------------------- references


def slip(r, t=300.0, p=101325.0, mu=1.85e-5):
    """Cunningham's slip factor (Davies' constants) and the mean free path."""
    free = mu / p * math.sqrt(math.pi * K_B * N_A * t / (2.0 * 0.02885))
    kn = free / r
    return 1.0 + kn * (1.257 + 0.4 * np.exp(-1.1 / kn))


def merging_number(radius, factor, times, start, t=300.0, mu=1.85e-5, classes=60, ratio=1.18):
    """Droplets per m³ at `times` (s) of a fog that starts with `start`
    droplets per m³ of one `radius` (m) and merges by Brownian motion,
    `factor` times as fast: Smoluchowski's equation on size classes (fixed
    pivots of Kumar and Ramkrishna, 1996, which keep number and volume),
    continuum kernel with slip, explicit steps of at most 1 % of the number."""
    v = 4.0 / 3.0 * math.pi * radius**3 * ratio ** np.arange(classes)
    r = np.cbrt(3.0 * v / (4.0 * math.pi))
    b = slip(r, t, mu=mu) / r
    beta = factor * 2.0 * K_B * t / (3.0 * mu) * (r[:, None] + r[None, :]) * (b[:, None] + b[None, :])
    # where the merged droplet of two classes goes
    w = v[:, None] + v[None, :]
    k = np.clip(np.searchsorted(v, w, side="right") - 1, 0, classes - 2)
    up = np.clip((w - v[k]) / (v[k + 1] - v[k]), 0.0, None)
    n = np.zeros(classes)
    n[0] = start
    out, now = [], 0.0
    for end in times:
        while now < end - 1e-12:
            rate = beta * n[:, None] * n[None, :]
            loss = rate.sum(axis=1)
            gain = np.bincount(k.ravel(), (0.5 * rate * (1.0 - up)).ravel(), classes)
            gain += np.bincount((k + 1).ravel(), (0.5 * rate * up).ravel(), classes)
            h = min(end - now, 0.01 * n.sum() / max(0.5 * loss.sum(), 1e-300))
            n = n + h * (gain - loss)
            now += h
        out.append(n.sum())
    return np.array(out)


def wood(tau, schmidt):
    """Wood's (1981) fit to the measured deposition velocities on smooth
    pipe walls, V⁺ over the relaxation time τ⁺: diffusion, the inertia of
    the eddies, the plateau."""
    return np.minimum(0.057 * schmidt ** (-2.0 / 3.0) + 4.5e-4 * tau**2, 0.13)


# --------------------------------------------------------------------- runs


def read(run):
    """Cell centroids and cell data (needs h5py)."""
    from tools.plot.fog_fields import cells

    return cells(run)


def pipe_velocity(run, rho=1.17, mu=1.84e-5, rho_l=920.0, radius=6.35e-3, lo=0.35, hi=0.75):
    """(r, u_τ, τ⁺, V⁺, Wood's V⁺) of a run of fog_deposition_pipe: the rate
    the wall takes over the mean concentration of the station (weighted
    with the flow), averaged over the stations from `lo` to `hi`; u_τ from
    the pressure drop."""
    from tools.plot.fog_fields import field

    cen, d = read(run)
    x, r = np.round(cen[:, 0], 6), cen[:, 1]
    u, y, p = field(d, "velocity_x"), field(d, "Y_H2O_L"), field(d, "pressure")
    dep = field(d, "fog_deposition_rate")
    m0, m1 = field(d, "fog_m0"), field(d, "fog_m1")
    size = 1e-6 * float(np.median(m1 / m0))
    rows = []
    for s in np.unique(x):
        i = x == s
        if lo < s < hi:
            rows.append((s, rho * (y * u * r)[i].sum() / (u * r)[i].sum(), dep[i].max(), (p * r)[i].sum() / r[i].sum()))
    rows = np.array(rows)
    ut = math.sqrt(-np.polyfit(rows[:, 0], rows[:, 3], 1)[0] * radius / 2.0 / rho)
    cc = float(slip(size, 298.15, mu=mu))
    tau = 2.0 * rho_l * size**2 * cc / (9.0 * mu) * ut**2 * rho / mu
    schmidt = mu / rho * 6.0 * math.pi * mu * size / (K_B * 298.15 * cc)
    return size, ut, tau, float((rows[:, 2] / rows[:, 1]).mean() / ut), float(wood(tau, schmidt))


# ------------------------------------------------------------------ pictures


def chamber(out, run):
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri

    from tools.plot.colormaps import RAINBOW
    from tools.plot.fog_fields import NUMBER_SCALE, field, panel

    cen, d = read(run)
    x, y = cen[:, 0], cen[:, 1]
    t = field(d, "temperature")
    rho = 101325.0 * 0.02885 / (8.314462618 * t)
    yl = field(d, "Y_H2O_L") * 1000.0
    number = field(d, "fog_m0") / NUMBER_SCALE * rho * 1e-6
    d32 = field(d, "fog_d32") * 1e6
    fog = yl > 0.02
    merging = np.maximum(field(d, "fog_merging_rate"), 0.0) * 1e-6
    fields = [
        (field(d, "speed"), RAINBOW, "gas speed (m/s)", (0.0, None)),
        (yl, "magma", "fog liquid (g per kg gas)", (0.0, None)),
        (np.where(fog, d32, np.nan), "plasma", "Sauter mean diameter d32 (µm)", "log"),
        (np.where(fog & (number > 0), number, np.nan), "viridis", "droplets per cm³", "log"),
        (np.where(fog & (merging > 0), merging, np.nan), "cividis", "droplets lost by merging\nper cm³ and second", "log"),
    ]
    fig = plt.figure(figsize=(11.0, 15.5), constrained_layout=True)
    gs = fig.add_gridspec(6, 1, height_ratios=[1, 1, 1, 1, 1, 0.9])
    for i, (v, cmap, label, lim) in enumerate(fields):
        ax = fig.add_subplot(gs[i])
        panel(fig, ax, mtri.Triangulation(x, y), v, cmap, label, lim)
        ax.set_ylabel("y (m)")
        ax.set_xlim(0.0, 4.0)
        ax.set_ylim(0.0, 1.0)
        ax.plot([0, 0], [0.75, 1.0], color="tab:red", lw=6, solid_capstyle="butt")
        ax.plot([4, 4], [0.75, 1.0], color="tab:blue", lw=6, solid_capstyle="butt")
        if i == 0:
            ax.set_title("Settling chamber: coarse fog enters top left (red) at 0.8 m/s and leaves top right (blue)", fontsize=11)
    ax = fig.add_subplot(gs[5])
    dep = field(d, "fog_deposited")
    floor = y == y.min()
    o = np.argsort(x[floor])
    ax.fill_between(x[floor][o], 1000.0 * dep[floor][o], color="tab:cyan", alpha=0.7)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("water on the floor (g/m²)")
    ax.set_xlim(0.0, 4.0)
    ax.set_ylim(bottom=0.0)
    ax.grid(alpha=0.3)
    fig.savefig(os.path.join(out, "fog_settling_chamber.png"), dpi=100)
    plt.close(fig)


def validation(out, box, pipes):
    import matplotlib.pyplot as plt

    from tools.plot.fog_fields import col, history

    fig, (a, b) = plt.subplots(1, 2, figsize=(12.0, 4.8), constrained_layout=True)
    got = np.array(sorted(pipe_velocity(p) for p in pipes))
    tau = np.logspace(-1, math.log10(270.0), 200)
    # the Schmidt number over τ⁺ from the runs' sizes
    size = np.sqrt(tau / got[-1, 2]) * got[-1, 0]
    schmidt = 1.84e-5 / 1.17 * 6.0 * math.pi * 1.84e-5 * size / (K_B * 298.15 * slip(size, 298.15, mu=1.84e-5))
    a.fill_between(tau, wood(tau, schmidt) / 2, wood(tau, schmidt) * 2, color="tab:blue", alpha=0.15, label="factor 2 around it")
    a.loglog(tau, wood(tau, schmidt), color="tab:blue", lw=1.8, label="Wood (1981), fit to measurements")
    a.loglog(got[:, 2], got[:, 3], "o", color="tab:orange", ms=8, label="Foehncraft, radius 0.4 to 4 µm")
    a.set_xlabel("relaxation time of the droplets τ⁺ (-)")
    a.set_ylabel("deposition velocity V⁺ = V/u_τ (-)")
    a.set_title("Turbulent pipe, Re = 50 000", fontsize=11)
    a.grid(alpha=0.3, which="both", lw=0.4)
    a.legend()
    h = history(box)
    t, n = col(h, "time"), col(h, "number")
    ref = box_reference(h)
    b.semilogy(t, ref, color="tab:blue", lw=1.8, label="Smoluchowski's equation, 60 size classes")
    b.semilogy(t[::6], n[::6], "o", color="tab:orange", ms=6, label="Foehncraft, moments with 2 nodes")
    b.set_xlabel("time (s), Brownian merging 10⁵ times as fast")
    b.set_ylabel("droplets in the box (-)")
    b.set_title("Closed box, droplets of 5 µm radius at the start", fontsize=11)
    b.grid(alpha=0.3, which="both", lw=0.4)
    b.legend()
    fig.savefig(os.path.join(out, "fog_deposition.png"), dpi=110)
    plt.close(fig)


def box_reference(h, volume=2e-5, rho_l=998.0):
    """The reference of the merging box at the times of its fog.csv, from
    the number and the liquid of the first row (one size)."""
    t, n, m = (np.asarray(h[k]) for k in ("time", "number", "liquid_kg"))
    radius = (3.0 * m[0] / (4.0 * math.pi * rho_l * n[0])) ** (1.0 / 3.0)
    return volume * merging_number(radius, 1e5, t - t[0], n[0] / volume)


def main():
    import matplotlib

    matplotlib.use("Agg")
    if len(sys.argv) < 5:
        raise SystemExit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    chamber(out, sys.argv[2])
    validation(out, sys.argv[3], sys.argv[4:])


if __name__ == "__main__":
    main()
