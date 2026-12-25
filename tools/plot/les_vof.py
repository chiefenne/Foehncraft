"""Large-eddy simulation of two fluids by the volume of fluid (step 38, LM3
and LM5; gallery and recipe of their pull requests).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.les_vof mixing OUT_DIR FINE NAME=RUN [NAME=RUN ...]
    python3 -m tools.plot.les_vof dam OUT_DIR NAME=RUN [NAME=RUN ...]
    python3 -m tools.plot.les_vof jet OUT_DIR RUN
    python3 -m tools.plot.les_vof closures OUT_DIR FIELDS [FIELDS ...]  (post.apriori output, JSON)
    python3 -m tools.plot.les_vof ratios OUT_DIR STUDY_DIR
    python3 -m tools.plot.les_vof meshes OUT_DIR STUDY_DIR FLOW TIME NAME [NAME ...]
    python3 -m tools.plot.les_vof times OUT_DIR STUDY_DIR FLOW TIME [TIME ...]

mixing: les_vof_mixing.png, the density of the Rayleigh-Taylor mixing in a
plane at three times, fine and coarse, and les_vof_mixing_height.png, how far
the bubbles and the spikes have come. dam: les_vof_dam_break.png, the free
surface of the dam break onto a box coloured by its speed, and
les_vof_dam_break_gauges.png against the measured curves. jet:
les_vof_plunging_jet.png, the plunging jet in its middle plane, and
les_vof_plunging_jet_gauges.png, the passing of the cavities. closures:
les_vof_apriori.png, the correlation of each closure with the exact term.
ratios: les_vof_ratios.png, energy, small scales or thickness of the layer,
interface area and number of drops of the closures over the mesh ratio, from the folder of
`tools/check/les_vof_closures.py --study`. meshes: les_vof_meshes_<flow>.png,
one plane of the fine run filtered to each mesh beside the runs NAME on it.
times: les_vof_times_<flow>.png, the same plane of the fine run at several times.
"""

import csv
import json
import os
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import internal

REPO = Path(__file__).resolve().parents[2]
MEASURED = REPO / "examples/cases/flow/les_vof_dam_break_obstacle.csv"
COLOURS = ("#c0392b", "#2471a3", "#1e8449", "#b9770e", "#7d3c98", "#117a65")


def lattice(path, names):
    """The cell fields `names` of a file of a generated box as arrays
    (x, y, z), NaN where a part was cut out, the coordinates of the cell
    centres and the time."""
    with h5py.File(path, "r") as f:
        g = internal(f)
        data = g["CellData"]
        for n in names:
            if n not in data:
                raise SystemExit(f"{path} has no cell field `{n}`; it has {', '.join(sorted(data))}")
        points, cells = g["Points"][:], g["Connectivity"][:]
        # (the points of each block of the file count from 0)
        shift = np.concatenate(([0], np.cumsum(g["NumberOfPoints"][:])[:-1]))
        cells = (cells + np.repeat(shift, g["NumberOfConnectivityIds"][:])).reshape(-1, 8)
        own = data["vtkGhostType"][:] == 0 if "vtkGhostType" in data else np.ones(len(cells), bool)
        x = points[cells].mean(axis=1)[own]
        values = {n: data[n][:][own] for n in names}
        time = float(f.attrs["time"]) if "time" in f.attrs else float("nan")
    axes, index = zip(*(np.unique(x[:, i].round(9), return_inverse=True) for i in range(3)), strict=True)
    out = {}
    for n, v in values.items():
        a = np.full([len(a) for a in axes] + list(v.shape[1:]), np.nan)
        a[index] = v
        out[n] = a
    return axes, out, time


def table(path):
    """The columns of a CSV file with `#` lines."""
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(line for line in f if not line.startswith("#")))
    values = np.array([[float(v) for v in r] for r in rows[1:]])
    return {n: values[:, i] for i, n in enumerate(rows[0])}


def files(run):
    """The fields files of a run by step."""
    found = sorted(Path(run).glob("fields_[0-9]*.vtkhdf"))
    if not found:
        raise SystemExit(f"{run} has no fields_<step>.vtkhdf; it has {', '.join(sorted(os.listdir(run)))}")
    return {int(p.stem.split("_")[1]): p for p in found}


def at_times(run, times):
    """The files of a run nearest to `times`."""
    have = []
    for p in files(run).values():
        with h5py.File(p, "r") as f:
            have.append((float(f.attrs["time"]), p))
    return [min(have, key=lambda h: abs(h[0] - t))[1] for t in times]


def edges(c):
    """Cell edges from the centres (exact for equal cells)."""
    m = 0.5 * (c[1:] + c[:-1])
    return np.concatenate(([2 * c[0] - m[0]], m, [2 * c[-1] - m[-1]]))


def heights(path, level=0.02):
    """Time, height of the bubbles above and depth of the spikes below the
    middle plane: where the plane mean of α leaves 0 and 1 by `level`."""
    (_, _, z), d, time = lattice(path, ["volume_fraction"])
    mean = d["volume_fraction"].mean(axis=(0, 1))
    middle = 0.5 * (edges(z)[0] + edges(z)[-1])

    def cross(value):
        i = int(np.argmax(mean > value))
        if i == 0:
            return z[0]
        return z[i - 1] + (value - mean[i - 1]) / (mean[i] - mean[i - 1]) * (z[i] - z[i - 1])

    # (the bubbles go to the last plane that is not all heavy)
    j = len(z) - 1 - int(np.argmax(mean[::-1] < 1.0 - level))
    top = z[j]
    if j + 1 < len(z):
        top += (1.0 - level - mean[j]) / (mean[j + 1] - mean[j]) * (z[j + 1] - z[j])
    return time, top - middle, middle - cross(level)


def named(args):
    out = []
    for a in args:
        if "=" not in a:
            raise SystemExit(f"{a}: give each run as NAME=DIRECTORY")
        out.append(tuple(a.split("=", 1)))
    return out


def mixing(out, fine, runs):
    times = (2.0, 3.0, 4.0)
    columns = [("fine mesh, no model", fine), *runs[:3]]
    fig, axes = plt.subplots(len(times), len(columns), figsize=(3.1 * len(columns) + 1.0, 12.6),
                             constrained_layout=True, sharex=True, sharey=True, squeeze=False)
    for j, (name, run) in enumerate(columns):
        for ax, path in zip(axes[:, j], at_times(run, times), strict=True):
            (x, _, z), d, time = lattice(path, ["volume_fraction", "velocity"])
            a = d["volume_fraction"]
            k = a.shape[1] // 3
            im = ax.pcolormesh(edges(x), edges(z), 1.0 + 2.0 * a[:, k].T, cmap=RAINBOW, vmin=1.0, vmax=3.0)
            ax.set_aspect("equal")
            ax.set_ylim(0.3, 1.7)
            ax.set_title(f"{name}\nt = {time:.1f} s" if ax is axes[0, j] else f"t = {time:.1f} s", fontsize=11)
    for ax in axes[:, 0]:
        ax.set_ylabel("z (m)")
    for ax in axes[-1]:
        ax.set_xlabel("x (m)")
    fig.colorbar(im, ax=axes, location="right", shrink=0.5, label="density (kg/m³)")
    fig.savefig(os.path.join(out, "les_vof_mixing.png"), dpi=100)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2), constrained_layout=True)
    for i, (name, run) in enumerate([("fine mesh", fine), *runs]):
        h = np.array([heights(p) for p in files(run).values()])
        style = {"color": "black", "lw": 2.4} if i == 0 else {"color": COLOURS[(i - 1) % 6], "lw": 1.5, "marker": "o"}
        for ax, k in zip(axes, (1, 2), strict=True):
            ax.plot(h[:, 0], h[:, k], label=name, **style)
    for ax, what in zip(axes, ("height of the bubbles (m)", "depth of the spikes (m)"), strict=True):
        ax.set_xlabel("time (s)")
        ax.set_ylabel(what)
        ax.grid(alpha=0.3)
    axes[0].legend(frameon=False)
    fig.savefig(os.path.join(out, "les_vof_mixing_height.png"), dpi=100)
    plt.close(fig)


def dam(out, runs):
    times = (0.4, 0.6, 1.0, 1.8)
    fig = plt.figure(figsize=(14.0, 9.4))
    norm, cmap = plt.Normalize(0.0, 4.0), plt.get_cmap(RAINBOW)
    for i, path in enumerate(at_times(runs[0][1], times)):
        (x, y, z), d, time = lattice(path, ["volume_fraction", "velocity"])
        a = np.nan_to_num(d["volume_fraction"])
        speed = np.nan_to_num(np.linalg.norm(d["velocity"], axis=-1))
        dz = np.diff(edges(z))
        water = (a * dz).sum(axis=2)
        mean = (a * dz * speed).sum(axis=2) / np.maximum(water, 1e-9)
        # (the water on the box stands on it)
        hole = np.isnan(d["volume_fraction"][:, :, 0])
        height = water + np.where(hole, 0.161, 0.0)
        # (axes that overlap: a 3D box leaves the corners of its own empty)
        ax = fig.add_axes((-0.04 + 0.49 * (i % 2), 0.41 - 0.44 * (i // 2), 0.56, 0.66), projection="3d",
                          computed_zorder=False)
        ax.patch.set_alpha(0.0)
        xx, yy = np.meshgrid(x, y, indexing="ij")
        colours = cmap(norm(mean))
        colours[water < 2e-3] = (0.88, 0.88, 0.88, 1.0)
        colours[hole & (water < 5e-3)] = (0.35, 0.35, 0.38, 1.0)
        ax.plot_surface(xx, yy, height, facecolors=colours, rstride=1, cstride=1, shade=False,
                        edgecolor=(0, 0, 0, 0.18), linewidth=0.2)
        ax.set_xlim(0, 3.22)
        ax.set_ylim(0, 1)
        ax.set_zlim(0, 0.8)
        ax.set_box_aspect((3.22, 1.0, 0.8), zoom=1.0)
        ax.view_init(elev=28, azim=-62)
        ax.set_xticks([0, 1, 2, 3])
        ax.set_yticks([])
        ax.set_zticks([0, 0.4, 0.8])
        ax.set_xlabel("x (m)", labelpad=12)
        fig.text(0.25 + 0.49 * (i % 2), 0.955 - 0.44 * (i // 2), f"t = {time:.2f} s, height (m)", ha="center", fontsize=12)
    bar = fig.add_axes((0.25, 0.07, 0.5, 0.018))
    fig.colorbar(plt.cm.ScalarMappable(norm, cmap), cax=bar, extend="max", orientation="horizontal",
                 label="mean speed of the water in the column (m/s)")
    fig.savefig(os.path.join(out, "les_vof_dam_break.png"), dpi=100)
    plt.close(fig)

    measured = table(MEASURED)
    panels = (("p1", "pressure 25 mm above the floor (kPa)", "probes.csv", "p1_p"),
              ("p2", "pressure 63 mm above the floor (kPa)", "probes.csv", "p2_p"),
              ("h2", "water height at x = 1.732 m (m)", "vof.csv", "h2_height"),
              ("h3", "water height at x = 2.228 m (m)", "vof.csv", "h3_height"))
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.4), constrained_layout=True)
    for ax, (key, label, file, column) in zip(axes.flat, panels, strict=True):
        pressure = key.startswith("p")
        ax.plot(measured["time"], measured[key] * (1e-3 if pressure else 1.0), color="black", lw=2.2,
                label="measured (Kleefsman et al. 2005)")
        end = 0.0
        for i, (name, run) in enumerate(runs):
            t = table(os.path.join(run, file))
            v = (t[column] - 101325.0) * 1e-3 if pressure else t[column]
            ax.plot(t["time"], v, color=COLOURS[i % 6], lw=1.1, label=name)
            end = max(end, t["time"][-1])
        ax.set_xlim(0, end)
        ax.set_xlabel("time (s)")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    axes[0, 0].legend(frameon=False)
    fig.savefig(os.path.join(out, "les_vof_dam_break_gauges.png"), dpi=100)
    plt.close(fig)


def jet(out, run):
    pick = at_times(run, [0.24, 0.36, 0.46, 0.57])
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 7.0), constrained_layout=True, sharex=True, sharey=True)
    for ax, path in zip(axes.flat, pick, strict=True):
        (x, _, z), d, time = lattice(path, ["volume_fraction", "velocity"])
        a = d["volume_fraction"]
        k = a.shape[1] // 2
        speed = 0.5 * np.linalg.norm(d["velocity"][:, k - 1 : k + 1], axis=-1).sum(axis=1)
        mean = 0.5 * a[:, k - 1 : k + 1].sum(axis=1)
        im = ax.pcolormesh(edges(x), edges(z), np.where(mean > 0.5, speed, np.nan).T, cmap=RAINBOW, vmin=0, vmax=5)
        ax.contour(x, z, mean.T, levels=[0.5], colors="black", linewidths=0.9)
        ax.set_facecolor("#f2f3f4")
        ax.set_xlim(0, 1.0)
        ax.set_aspect("equal")
        ax.set_title(f"t = {time:.2f} s", fontsize=11)
    for ax in axes[:, 0]:
        ax.set_ylabel("z (m)")
    for ax in axes[1]:
        ax.set_xlabel("x (m)")
    fig.colorbar(im, ax=axes, location="bottom", shrink=0.5, label="speed of the water (m/s)")
    fig.savefig(os.path.join(out, "les_vof_plunging_jet.png"), dpi=100)
    plt.close(fig)

    t = table(os.path.join(run, "vof.csv"))
    fig, ax = plt.subplots(figsize=(13.0, 4.6), constrained_layout=True)
    for i, n in enumerate(n for n in t if n.endswith("_height")):
        ax.plot(t["time"], t[n] - 0.35, color=COLOURS[i % 6], lw=1.2, label=f"x = 0.{n[1:3]} m")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("water on the wire over the still pool (m)")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, ncols=4)
    fig.savefig(os.path.join(out, "les_vof_plunging_jet_gauges.png"), dpi=100)
    plt.close(fig)


def closures(out, reports):
    rows = (("volume_fraction_flux", "scale_similarity", "volume fraction flux:\nscale similarity"),
            ("volume_fraction_flux", "bimodal", "volume fraction flux:\nbimodal"),
            ("volume_fraction_flux", "gradient_diffusion", "volume fraction flux:\ngradient diffusion"),
            ("surface_tension", "scale_similarity", "surface tension:\nscale similarity"),
            ("surface_tension", "power", "power of the\nsurface tension"))
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.4), constrained_layout=True, sharey=True)
    bars = []
    for path in reports:
        with open(path, encoding="utf-8") as f:
            r = json.load(f)
        for w in r.get("result", r)["widths"]:
            bars.append((f"{Path(path).stem}, filter {w['cells_across']} cells", w))
    height = 0.8 / len(bars)
    for ax, key, label in ((axes[0], "correlation", "correlation with the exact term"),
                           (axes[1], "coefficient", "coefficient of the best fit (1: none needed)")):
        for i, (name, w) in enumerate(bars):
            v = [w[a][b][key] for a, b, _ in rows]
            y = np.arange(len(rows)) + (i - 0.5 * (len(bars) - 1)) * height
            ax.barh(y, v, height, label=name, color=COLOURS[i % 6])
            for a, b in zip(y, v, strict=True):
                if key == "coefficient" and b > 4.0:  # (a bar that leaves the chart)
                    ax.text(3.95, a, f"{b:.0f}", ha="right", va="center", color="white", fontsize=8)
        ax.set_xlabel(label)
        ax.grid(axis="x", alpha=0.3)
    axes[0].set_yticks(range(len(rows)), [r[2] for r in rows])
    axes[0].invert_yaxis()
    axes[0].set_xlim(0, 1)
    axes[1].axvline(1.0, color="black", lw=1.0, ls="--")
    axes[1].set_xlim(0, 4)
    axes[0].legend(frameon=False, loc="lower right")
    fig.savefig(os.path.join(out, "les_vof_apriori.png"), dpi=100)
    plt.close(fig)


# the closures of the chart: name in the study, label, colour, line
SHOWN = (("none", "no model", "#7f8c8d", "--"),
         ("sigma", "σ model", "#b9770e", "-"),
         ("k", "k equation", "#2471a3", "-"),
         ("k+similarity", "k, flux: scale similarity", "#c0392b", "-"),
         ("k+bimodal", "k, flux: bimodal", "#1e8449", "-"),
         ("k+tension", "k, surface tension", "#7d3c98", "-"))
WINDOWS = {"mixing": ("Rayleigh–Taylor mixing", 2.0, 3.0), "turbulence": ("decaying turbulence", 0.4, 0.8)}


def study_means(path, window):
    """{closure: {mesh ratio: {measure: mean over the window}}} of a report of post.aposteriori."""
    with open(path, encoding="utf-8") as f:
        r = json.load(f)
    out = {}
    for c in r.get("result", r)["runs"]:
        inside = [m for m in c["moments"] if window[0] - 1e-6 <= m["time"] <= window[1] + 1e-6]
        means = {k: float(np.mean([m[k] for m in inside])) for k, v in inside[0].items() if isinstance(v, float)}
        number = {k: sum(m[k][d]["number"] for m in inside for d in ("drops_1", "drops_2")) for k in ("run", "fine")}
        means["drops_ratio"] = number["run"] / max(number["fine"], 1)
        out.setdefault(c["name"].split(" ", 1)[1], {})[c["mesh_ratio"]] = means
    return out


def ratios(out, folder):
    measures = {"kinetic_energy_ratio": "resolved kinetic energy", "small_scales_ratio": "energy of the small scales",
                "layer_thickness_ratio": "thickness of the layer", "interface_area_ratio": "interface area",
                "drops_ratio": "number of drops"}
    # (the layer of the turbulence fills the box, its thickness says nothing)
    left_out = {"mixing": "small_scales_ratio", "turbulence": "layer_thickness_ratio"}
    flows = [f for f in WINDOWS if (Path(folder) / f"{f}.json").is_file()]
    fig, axes = plt.subplots(len(flows), 4, figsize=(15.0, 4.0 * len(flows) + 0.7), constrained_layout=True,
                             squeeze=False, sharex=True)
    for row, flow in zip(axes, flows, strict=True):
        title, *window = WINDOWS[flow]
        means = study_means(Path(folder) / f"{flow}.json", window)
        for ax, key in zip(row, [k for k in measures if k != left_out[flow]], strict=True):
            ax.axhline(1.0, color="black", lw=1.0)
            for name, text, colour, line in SHOWN:
                m = means.get(name, {})
                ax.plot(sorted(m), [m[r][key] for r in sorted(m)], color=colour, ls=line, lw=2.0, marker="o", ms=5,
                        label=text)
            ax.set_title(f"{title}:\n{measures[key]}", fontsize=11)
            ax.set_xticks([2, 3, 4, 6])
            if key in ("kinetic_energy_ratio", "small_scales_ratio"):
                ax.set_yscale("log")
                low, high = ax.get_ylim()
                ticks = [t for t in (0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0) if low <= t <= high]
                ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
                ax.minorticks_off()
            else:
                ax.set_ylim(bottom=0.0)
            ax.grid(alpha=0.3)
        row[0].set_ylabel("run / filtered fine run")
    for ax in axes[-1]:
        ax.set_xlabel("mesh ratio (coarse cell / fine cell)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False)
    fig.savefig(os.path.join(out, "les_vof_ratios.png"), dpi=100)
    plt.close(fig)


def meshes(out, folder, flow, time, names):
    """One plane, the fine run filtered to each mesh and the runs on it: the density of the mixing, the speed
    of the turbulence with the interface."""
    base = Path(folder) / flow
    mixing = flow == "mixing"
    fine = volume_and_velocity(at_times(base / "fine", [time])[0])
    cells = [n for n in ((36, 18, 12) if mixing else (36, 18)) if (base / f"{n}-{names[0]}").is_dir()]
    tall = fine.shape[2] / fine.shape[0]
    low, high = (0.3, 1.5) if mixing else (0.0, tall)
    top = 3.0 if mixing else float(np.percentile(np.linalg.norm(fine[..., 1:], axis=-1), 99.5))
    fig, axes = plt.subplots(len(cells), 1 + len(names), figsize=(3.2 * (1 + len(names)) + 1.0, 3.2 * (high - low) * len(cells) + 0.6),
                             constrained_layout=True, squeeze=False, sharex=True, sharey=True)
    label = {k: t for k, t, *_ in SHOWN}
    for i, (row, n) in enumerate(zip(axes, cells, strict=True)):
        m = fine.shape[0] // n
        s = [k // m for k in fine.shape[:3]]
        shown = [("fine run, filtered", fine.reshape(s[0], m, s[1], m, s[2], m, 4).mean(axis=(1, 3, 5)))]
        for name in names:
            run = base / f"{n}-{name.replace(' ', '-')}"
            shown.append((label.get(name, name), volume_and_velocity(at_times(run, [time])[0])))
        for ax, (name, f) in zip(row, shown, strict=True):
            im = plane(ax, f, tall, mixing, top)
            ax.set_title(f"{name}\nmesh ratio {m}" if i == 0 else f"mesh ratio {m}", fontsize=11)
        row[0].set(ylabel="z (m)", ylim=(low, high))
    for ax in axes[-1]:
        ax.set_xlabel("x (m)")
    fig.colorbar(im, ax=axes, location="right", shrink=0.5, label="density (kg/m³)" if mixing else "speed (m/s)",
                 extend="neither" if mixing else "max")
    fig.savefig(os.path.join(out, f"les_vof_meshes_{flow}.png"), dpi=100)
    plt.close(fig)


def volume_and_velocity(path):
    _, d, _ = lattice(path, ["volume_fraction", "velocity"])
    return np.concatenate([d["volume_fraction"][..., None], d["velocity"]], axis=-1)


def plane(ax, f, tall, mixing, top):
    """The plane at a third of the depth, the colour between the cell centres interpolated."""
    f = f[:, f.shape[1] // 3]
    # (the box is periodic in x: one cell more on each side fills the picture)
    f = np.concatenate([f[-1:], f, f[:1]])
    f = np.concatenate([f[:, :1], f, f[:, -1:]], axis=1)
    x = (np.arange(f.shape[0]) - 0.5) / (f.shape[0] - 2)
    z = (np.arange(f.shape[1]) - 0.5) / (f.shape[1] - 2) * tall
    value = 1.0 + 2.0 * f[..., 0] if mixing else np.linalg.norm(f[..., 1:], axis=-1)
    im = ax.pcolormesh(x, z, value.T, cmap=RAINBOW, vmin=1.0 if mixing else 0.0, vmax=top, shading="gouraud")
    if not mixing:
        ax.contour(x, z, f[..., 0].T, levels=[0.5], colors="black", linewidths=1.4)
    ax.set(xlim=(0.0, 1.0), ylim=(0.0, tall), aspect="equal")
    return im


def times(out, folder, flow, at):
    """The fine run at several times."""
    base = Path(folder) / flow / "fine"
    paths = at_times(base, at)
    shown = [volume_and_velocity(p) for p in paths]
    at = [lattice(p, [])[2] for p in paths]
    tall = shown[0].shape[2] / shown[0].shape[0]
    mixing = flow == "mixing"
    top = 3.0 if mixing else float(np.percentile(np.linalg.norm(shown[0][..., 1:], axis=-1), 99.5))
    fig, axes = plt.subplots(1, len(at), figsize=(3.2 * len(at) + 1.0, 3.2 * tall + 0.6), constrained_layout=True,
                             sharex=True, sharey=True, squeeze=False)
    for ax, f, t in zip(axes[0], shown, at, strict=True):
        im = plane(ax, f, tall, mixing, top)
        ax.set_title(f"t = {t:g} s", fontsize=11)
        ax.set_xlabel("x (m)")
    axes[0, 0].set_ylabel("z (m)")
    fig.colorbar(im, ax=axes, location="right", shrink=0.8, label="density (kg/m³)" if mixing else "speed (m/s)",
                 extend="neither" if mixing else "max")
    fig.savefig(os.path.join(out, f"les_vof_times_{flow}.png"), dpi=100)
    plt.close(fig)


def main():
    a = sys.argv[1:]
    least = {"mixing": 3, "dam": 3, "jet": 3, "closures": 3, "ratios": 3, "meshes": 6, "times": 5}
    if not a or len(a) < least.get(a[0], 99):
        raise SystemExit(__doc__)
    os.makedirs(a[1], exist_ok=True)
    if a[0] == "mixing":
        mixing(a[1], a[2], named(a[3:]))
    elif a[0] == "dam":
        dam(a[1], named(a[2:]))
    elif a[0] == "jet":
        jet(a[1], a[2])
    elif a[0] == "ratios":
        ratios(a[1], a[2])
    elif a[0] == "meshes":
        meshes(a[1], a[2], a[3], float(a[4]), a[5:])
    elif a[0] == "times":
        times(a[1], a[2], a[3], [float(t) for t in a[4:]])
    else:
        closures(a[1], a[2:])


if __name__ == "__main__":
    main()
