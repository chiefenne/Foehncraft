"""A vessel that empties through a choked nozzle, the all-speed
compressible form against the exact emptying law (step 33, stage AS4c,
check V8).

vessel_emptying_fields.png: the pressure of the vessel and the nozzle, and
the Mach number of the nozzle at three times (drawn mirrored at the axis,
the nozzle much higher than it is): the shock walks towards the throat as
the vessel empties.

vessel_emptying_law.png: the pressure of the vessel over time against the
law, its deviation from it, and the Mach number along the nozzle at the
three times against the quasi-steady exact flow of the pressure ratio of
each moment.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.vessel_emptying OUT_DIR RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/vessel_emptying_nozzle.toml --out output/vessel

The mesh, the depth, the time step and the back pressure are read from the
`case.resolved.toml` of the run, the pressure of the vessel from its
`probes.csv` (probe `vessel`), the fields from `fields_<step>.vtkhdf` and
`fields.vtkhdf`.
"""

import glob
import os
import sys

import matplotlib
import tomllib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot import nozzle_exact as ex
from tools.plot import vessel_exact as ve
from tools.plot.colormaps import RAINBOW
from tools.plot.turbulence_fields import read

# the law is compared from this time on (s): the nozzle is choked and the
# waves of the sudden opening have passed the vessel a few times
START = 0.004
COLOURS = ["#1f77b4", "#2ca02c", "#d62728"]


def case_of(run):
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        return tomllib.load(f)


def snapshots(run, case):
    """(time s, path) of the field files of the run, in time order."""
    dt = case["time"]["time_step"]
    out = []
    for path in glob.glob(os.path.join(run, "fields_*.vtkhdf")):
        step = int(os.path.basename(path)[len("fields_") : -len(".vtkhdf")])
        out.append((step * dt, path))
    out.sort()
    out.append((case["time"]["end_time"], os.path.join(run, "fields.vtkhdf")))
    return out


def fields(path, names):
    quads, _, d = read(path)
    for n in names:
        if n not in d:
            sys.exit(f"{path} has no field `{n}`; it has: {', '.join(sorted(d))}")
    return quads, d


def vessel_at(rows, t):
    """(p, T) of the vessel at the time nearest to `t`."""
    row = min(rows, key=lambda r: abs(r[0] - t))
    return row[1], row[2]


def fields_picture(out, snaps, rows, back):
    fig, axes = plt.subplots(
        len(snaps) + 1,
        1,
        figsize=(13.0, 2.6 + 2.2 * len(snaps)),
        constrained_layout=True,
        gridspec_kw={"height_ratios": [1.3] + [1.0] * len(snaps)},
    )
    # the whole domain at the second time: the pressure
    t_mid, path = snaps[min(1, len(snaps) - 1)]
    quads, d = fields(path, ["pressure", "mach"])
    upper = quads[:, :, :2] * 1000.0
    both = np.concatenate([upper, upper * np.array([1.0, -1.0])])
    pressure = d["pressure"] + (back if d["pressure"].min() < 0.0 else 0.0)
    ax = axes[0]
    pc = PolyCollection(
        both, array=np.concatenate([pressure, pressure]) / 1000.0, cmap=RAINBOW, edgecolors="face", linewidths=0.2
    )
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label="pressure (kPa)", pad=0.01)
    ax.set_xlim(upper[:, :, 0].min(), upper[:, :, 0].max())
    half = upper[:, :, 1].max()
    ax.set_ylim(-half, half)
    ax.set_ylabel("y (mm)")
    ax.set_title(
        f"A vessel of air at 2 atm empties through a nozzle with a throat of 1 mm into 1 atm: "
        f"the pressure after {1000.0 * t_mid:.0f} ms (the vessel left, the nozzle from x = 0)",
        fontsize=11,
    )
    # the nozzle at the times of the field files: the Mach number
    top = max(fields(p, ["mach"])[1]["mach"].max() for _, p in snaps)
    for ax, (t, path) in zip(axes[1:], snaps):
        quads, d = fields(path, ["mach"])
        upper = quads[:, :, :2] * 1000.0
        keep = upper[:, :, 0].min(axis=1) >= -1e-9
        upper = upper[keep]
        both = np.concatenate([upper, upper * np.array([1.0, -1.0])])
        mach = d["mach"][keep]
        pc = PolyCollection(both, array=np.concatenate([mach, mach]), cmap=RAINBOW, edgecolors="face", linewidths=0.2)
        pc.set_clim(0.0, top)
        ax.add_collection(pc)
        fig.colorbar(pc, ax=ax, label="Mach number", pad=0.01)
        ax.set_xlim(0.0, 1000.0 * ex.OUTLET * ex.LENGTH_UNIT)
        half = upper[:, :, 1].max()
        ax.set_ylim(-half, half)
        ax.set_ylabel("y (mm), stretched")
        p0, _ = vessel_at(rows, t)
        ax.text(
            0.5,
            0.88,
            f"{1000.0 * t:.0f} ms: vessel at {p0 / 1000.0:.1f} kPa",
            transform=ax.transAxes,
            fontsize=10,
            ha="center",
        )
    axes[-1].set_xlabel("x (mm)")
    fig.savefig(os.path.join(out, "vessel_emptying_fields.png"), dpi=100)
    plt.close(fig)


def law_picture(out, snaps, rows, numbers, back):
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.0), constrained_layout=True)
    t = np.array([r[0] for r in rows])
    p = np.array([r[1] for r in rows])
    t1, p1, _ = numbers["start"]
    tau = numbers["tau"]
    later = t >= t1
    exact = np.array([p1 * ve.law(a - t1, tau)[0] for a in t])

    ax = axes[0]
    ax.plot(1000.0 * t[::20], p[::20] / 1000.0, "o", color=COLOURS[0], markersize=3.5, label="Foehncraft, 180 cells")
    ax.plot(1000.0 * t[later], exact[later] / 1000.0, color="k", linewidth=1.0, label="emptying law")
    ax.plot(1000.0 * t[~later], exact[~later] / 1000.0, color="k", linewidth=1.0, linestyle=":")
    ax.axhline(ve.choked_down_to(back) / 1000.0, color="0.6", linewidth=0.6, linestyle=":")
    ax.text(0.2, ve.choked_down_to(back) / 1000.0 + 1.5, "the nozzle chokes above this", fontsize=9, color="0.4")
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("pressure of the vessel (kPa)")
    ax.set_title(f"The vessel empties (τ = {1000.0 * tau:.1f} ms)", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="upper right")

    ax = axes[1]
    ax.plot(1000.0 * t, 1000.0 * (p / exact - 1.0), color=COLOURS[0], linewidth=1.0)
    ax.axvline(1000.0 * t1, color="0.6", linewidth=0.6, linestyle=":")
    ax.set_ylim(-4.0, 4.0)
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("pressure over the law − 1 (per mille)")
    ax.set_title(
        f"Against the law from {1000.0 * t1:.0f} ms: within {1000.0 * numbers['pressure']:.1f} per mille",
        fontsize=11,
    )
    ax.grid(True, linewidth=0.4, alpha=0.5)

    ax = axes[2]
    xe = np.linspace(0.0, ex.OUTLET, 1201)
    for (time, path), colour in zip(snaps, COLOURS):
        quads, d = fields(path, ["mach"])
        x = quads[:, :, 0].mean(axis=1) / ex.LENGTH_UNIT
        keep = x > 0.0
        p0, _ = vessel_at(rows, time)
        if time >= t1:
            ax.plot(xe, [ex.state(a, back / p0)[0] for a in xe], color="k", linewidth=1.0)
        ax.plot(
            x[keep][::2],
            d["mach"][keep][::2],
            "o",
            color=colour,
            markersize=3.5,
            label=f"{1000.0 * time:.0f} ms, back pressure {back / p0:.2f} p₀",
        )
    ax.set_xlim(0.0, ex.OUTLET)
    ax.set_ylim(0.0, None)
    ax.set_xlabel("x / l")
    ax.set_ylabel("Mach number")
    ax.set_title("Along the nozzle (black: quasi-steady exact flow)", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="upper left")
    fig.savefig(os.path.join(out, "vessel_emptying_law.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, run = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    case = case_of(run)
    # (the resolved case holds the path as the run saw it, from the folder
    # the run was started in)
    mesh = case["mesh"]["file"]
    if not os.path.exists(mesh):
        sys.exit(f"the mesh {mesh} of {run}/case.resolved.toml is not here: start from the folder of the run")
    volume, throat = ve.volume(ve.wall(mesh), case["mesh"]["thickness"])
    back = case["boundary"]["outlet"]["pressure"]
    if case["fluid"].get("pressure_values", "absolute") == "gauge":
        back += case["fluid"]["operating_pressure"]
    rows = ve.read_probe(os.path.join(run, "probes.csv"), "vessel")
    numbers = ve.compare(rows, volume, throat, START)
    snaps = snapshots(run, case)
    fields_picture(out, snaps, rows, back)
    law_picture(out, snaps, rows, numbers, back)


if __name__ == "__main__":
    main()
