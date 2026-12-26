"""The visible plumes of two cooling towers against what was observed (fog
track C12; gallery and recipe `fog-towers`).

fog_towers.png: for each tower (Lünen 1972, Gardanne 1975) the plume seen
from the side: the fog liquid summed along the line of sight, the outline of
the visible plume and the observed one; and from the side in the middle
plane the temperature above that of the air at the same height.
fog_towers_visible.png: the end and the top of the visible plume over the
liquid from which on a cell counts as visible, with the observed values.

    pip install matplotlib h5py numpy
    for t in luenen gardanne; do
      python3 examples/meshes/cooling_tower.py $t examples/meshes/cooling_tower_$t.su2
      target/ci/foehn flow examples/cases/flow/fog_tower_$t.toml --out output/tower_$t
    done
    python3 -m tools.plot.fog_towers OUT_DIR output/tower_luenen output/tower_gardanne

The observations are read off the figures 3-8 and 3-7 of Policastro and
Wastag, "Studies on Mathematical Models for Characterizing Plume and
Drift Behavior From Cooling Towers", EPRI CS-1683, volume 1 (1981),
OSTI 6663552, to about 5 m (Lünen) and 15 m (Gardanne).
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from examples.meshes.cooling_tower import SOUNDINGS, TOWERS
from tools.plot.colormaps import RAINBOW
from tools.plot.fog_fields import cells, field

#: fog liquid (g/kg) from which on a cell counts as visible
VISIBLE = 0.1
#: The observed plumes. Lünen: the outline of the averaged photographs
#: (x, z in m, the wind along x from the axis of the tower, z over ground).
#: Gardanne: the points of the photogrammetry on the upper edge (2, 4 to 11)
#: and at the far end (12); x from the plan, z from the photograph with the
#: scale of the plan.
OBSERVED = {
    "luenen": [
        (-22, 109), (0, 122), (30, 139), (62, 151), (100, 158), (150, 167), (195, 174),
        (216, 174), (226, 165), (221, 155), (212, 146), (200, 141), (150, 128), (100, 111),
        (72, 100), (40, 98), (0, 105), (-22, 109),
    ],
    "gardanne": [
        (13, 136), (42, 180), (82, 191), (92, 214), (145, 229), (193, 260), (230, 289),
        (278, 327), (308, 289), (330, 263),
    ],
}
LABEL = {
    "luenen": "Lünen, 30 November 1972, 13:00",
    "gardanne": "Gardanne, 9 December 1975, 09:30",
}
VIEW = {"luenen": (-80, 420, 0, 300), "gardanne": (-80, 880, 0, 480)}


def side(run, name):
    """The plume on a grid of the side view: liquid summed over the width
    (g/m2, both halves), its largest value over the width (g/kg), and in the
    middle plane the liquid and the temperature above the air's."""
    cen, d = cells(run)
    liquid = field(d, "Y_H2O_L") * 1000.0
    rho, t = field(d, "density"), field(d, "temperature")
    x0, x1, _, z1 = VIEW[name]
    x = np.arange(x0, x1 + 1.0, 4.0)
    y = np.concatenate([[0.0], np.arange(2.0, 150.0, 4.0)])
    heights = np.unique(np.round(cen[:, 2], 3))
    heights = heights[heights < z1 + 40.0]
    gx, gy = np.meshgrid(x, y)
    out = {k: np.zeros((len(heights), len(x))) for k in ("sum", "largest", "middle", "warm")}
    layer = np.round(cen[:, 2], 3)
    rows = SOUNDINGS[name][0]
    for i, z in enumerate(heights):
        at = np.flatnonzero((layer == z) & (cen[:, 0] > x0 - 60) & (cen[:, 0] < x1 + 60) & (cen[:, 1] < 200))
        # the mirror image closes the gap between the first cells and y = 0
        px = np.concatenate([cen[at, 0], cen[at, 0]])
        py = np.concatenate([cen[at, 1], -cen[at, 1]])
        tri = mtri.Triangulation(px, py)
        find = tri.get_trifinder()

        def on(v):
            return np.nan_to_num(
                mtri.LinearTriInterpolator(tri, np.concatenate([v[at], v[at]]), find)(gx, gy).filled(np.nan)
            )

        fog = on(liquid)
        dense = on(liquid * rho)
        out["sum"][i] = 2.0 * np.sum(0.5 * (dense[1:] + dense[:-1]) * np.diff(y)[:, None], axis=0)
        out["largest"][i] = fog.max(axis=0)
        out["middle"][i] = fog[0]
        air = np.interp(z, [r[0] for r in rows], [r[1] for r in rows]) + 273.15
        out["warm"][i] = on(t)[0] - air
    return x, heights, out


def extent(x, z, largest, threshold=VISIBLE):
    """End (m downwind) and top (m over ground) of the visible plume, with
    linear interpolation between the points of the grid."""

    def last(coordinate, profile):
        k = np.flatnonzero(profile >= threshold)
        if not k.size:
            return float("nan")
        k = k[-1]
        if k + 1 == len(profile):
            return float(coordinate[k])
        w = (profile[k] - threshold) / (profile[k] - profile[k + 1])
        return float(coordinate[k] + w * (coordinate[k + 1] - coordinate[k]))

    return last(x, largest.max(axis=0)), last(z, largest.max(axis=1))


def upper_edge(x, z, largest, at, threshold=VISIBLE):
    """Height (m) of the upper edge of the visible plume at the distances
    `at` (m downwind), nan where nothing is visible."""
    edges = []
    for a in at:
        column = np.array([np.interp(a, x, row) for row in largest])
        k = np.flatnonzero(column >= threshold)
        if not k.size:
            edges.append(float("nan"))
        elif k[-1] + 1 == len(z):
            edges.append(float(z[-1]))
        else:
            k = k[-1]
            w = (column[k] - threshold) / (column[k] - column[k + 1])
            edges.append(float(z[k] + w * (z[k + 1] - z[k])))
    return np.array(edges)


def observed_edge(name):
    """The observed upper edge (m): distances downwind and heights, up to
    the highest point of the plume."""
    p = OBSERVED[name]
    top = max(range(len(p)), key=lambda i: p[i][1])
    return np.array([a for a, _ in p[: top + 1]]), np.array([b for _, b in p[: top + 1]])


def observed(name):
    """End and top of the observed visible plume (m)."""
    p = OBSERVED[name]
    return max(a for a, _ in p), max(b for _, b in p)


def shell(name):
    height, r_exit, r_base = TOWERS[name][:3]
    z = np.linspace(0.0, height, 40)
    r = np.sqrt(r_exit**2 + (r_base**2 - r_exit**2) * (1 - z / height) ** 2)
    return np.concatenate([-r, r[::-1]]), np.concatenate([z, z[::-1]])


def name_of(run):
    for name in TOWERS:
        if name in os.path.basename(os.path.normpath(run)):
            return name
    raise SystemExit(f"{run}: the folder must carry the name of its tower ({', '.join(TOWERS)})")


def pictures(out, runs):
    fig, axes = plt.subplots(len(runs), 2, figsize=(14, 4.6 * len(runs)), squeeze=False)
    for (name, (x, z, f)), row in zip(runs.items(), axes):
        for ax, v, cmap, label, low, high in (
            (row[0], np.maximum(f["sum"], 0.0), "Blues_r", "fog liquid along the line of sight (g/m²)", 0.0, None),
            (row[1], f["warm"], RAINBOW, "temperature above the air at that height (K)", 0.0, 12.0),
        ):
            high = high or float(np.percentile(v[v > 0.5], 97))
            ax.set_facecolor(plt.get_cmap(cmap)(0.0))  # below the first cell centres
            c = ax.contourf(x, z, np.clip(v, low, high), np.linspace(low, high, 41), cmap=cmap)
            fig.colorbar(c, ax=ax, label=label, ticks=np.linspace(low, high, 5).round(1))
            ax.contour(x, z, f["largest"], [VISIBLE], colors="white" if ax is row[0] else "black", linewidths=1.8)
            ax.plot([], [], color="white" if ax is row[0] else "black", lw=1.8, label=f"computed, {VISIBLE:g} g/kg")
            px, pz = zip(*OBSERVED[name])
            ax.plot(px, pz, "--" if name == "luenen" else "o", color="orangered" if ax is row[0] else "magenta",
                    lw=2.0, ms=6, label="observed outline" if name == "luenen" else "observed, photogrammetry")
            ax.fill(*shell(name), color="0.55", zorder=3)
            ax.set(xlim=VIEW[name][:2], ylim=VIEW[name][2:], xlabel="downwind of the tower (m)",
                   ylabel="height (m)", aspect="equal")
            ax.legend(loc="upper left", fontsize=8, facecolor="0.4" if ax is row[0] else "white",
                      labelcolor="white" if ax is row[0] else "black")
        row[0].set_title(LABEL[name])
        row[1].set_title("in the middle plane")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fog_towers.png"), dpi=110)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    limits = np.geomspace(0.01, 1.0, 25)
    for (name, (x, z, f)), color in zip(runs.items(), ("tab:blue", "tab:red")):
        e = np.array([extent(x, z, f["largest"], v) for v in limits])
        for ax, i in zip(axes, (0, 1)):
            ax.semilogx(limits, e[:, i], color=color, label=f"{name.replace('ue', 'ü').capitalize()}, computed")
            ax.axhline(observed(name)[i], color=color, ls="--", label="observed")
            ax.axvline(VISIBLE, color="0.7", lw=0.8)
    axes[0].set(xlabel="fog liquid that counts as visible (g/kg)", ylabel="end of the visible plume (m)")
    axes[1].set(xlabel="fog liquid that counts as visible (g/kg)", ylabel="top of the visible plume (m)")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fog_towers_visible.png"), dpi=110)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, folders = sys.argv[1], sys.argv[2:]
    os.makedirs(out, exist_ok=True)
    runs = {name_of(r): side(r, name_of(r)) for r in folders}
    for name, (x, z, f) in runs.items():
        end, top = extent(x, z, f["largest"])
        far, high = observed(name)
        print(f"{name}: visible to {end:.0f} m (observed {far} m), top {top:.0f} m (observed {high} m)")
        at, seen = observed_edge(name)
        edge = upper_edge(x, z, f["largest"], at)
        print("    upper edge at " + ", ".join(f"{a:.0f} m: {e:.0f} ({o:.0f})" for a, e, o in zip(at, edge, seen)))
        print(f"    mean difference {np.nanmean(edge - seen):+.0f} m, r.m.s. {np.sqrt(np.nanmean((edge - seen) ** 2)):.0f} m")
        for v in (0.03, 0.3):
            a, b = extent(x, z, f["largest"], v)
            print(f"    counted from {v} g/kg: {a:.0f} m, {b:.0f} m")
    pictures(out, runs)


if __name__ == "__main__":
    main()
