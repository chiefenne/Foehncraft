"""An exhaust valve on the flow bench and in blow-down against measurements
(step 33, stage AS9, check V9).

poppet_valve_bench.png: the Mach number and the pressure around the valve in
the steady runs, one row per lift.

poppet_valve_curve.png: the discharge coefficient and the pressure on the
seat over the lift, computed and measured.

poppet_valve_blowdown.png (with `--blowdown RUN`): the Mach number at the
times written while the valve opens and the cylinder empties, and
poppet_valve_mass_flow.png: the mass flow over the lift, computed and
measured, with the pressure in the cylinder.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.poppet_valve OUT_DIR RUN [RUN ...] [--blowdown RUN]
    python3 -m tools.plot.poppet_valve --numbers RUN [RUN ...]

with output directories of examples/cases/flow/poppet_valve_bench.toml (other
lifts: a mesh of examples/meshes/poppet_valve.py --lift MM and
`--set mesh.file=...`) and of poppet_valve_blowdown.toml. The lift is read
from the mesh.

The measured values are single points read off figures 9, 10 and 13 of
M. Winroth, C. L. Ford & P. H. Alfredsson, "On discharge from poppet valves:
effects of pressure and system dynamics", Experiments in Fluids 59:24 (2018),
CC BY 4.0. The discharge coefficient is the mass flow over that of a choked
flow without losses through the smallest area between the valve and the seat
(their equations 4 and 8).
"""

import csv
import math
import os
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
R_GAS, WEDGE = 8.314462618, 2.0

#: lift (mm): (discharge coefficient, cylinder over seat pressure) at 300 kPa, steady
STEADY = {
    1: (0.745, 1.509),
    2: (0.908, 1.736),
    3: (0.903, 1.952),
    4: (0.910, 2.190),
    5: (0.934, 2.427),
    6: (0.939, 2.518),
}
#: (lift (mm), mass flow (kg/s)) of the blow-down from 500 kPa at 1350 rpm
BLOWDOWN = [(1, 0.0644), (2, 0.1303), (3, 0.2005), (4, 0.2678), (5, 0.3351), (6, 0.4039), (6.83, 0.4595)]
#: place of the pressure tap behind the edge where the seat's cone starts (mm along x)
TAP = 0.9


def geometry():
    """The mesh script: the walls of the valve and the seat, and the smallest open area."""
    folder = os.path.normpath(os.path.join(HERE, "..", "..", "examples", "meshes"))
    if folder not in sys.path:
        sys.path.insert(0, folder)
    import poppet_valve as mesh

    return mesh


def conditions(run):
    """The resolved case of a run, the specific gas constant and γ."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    gas = case["materials"]["gas"]
    r, cp = R_GAS / gas["molar_mass"], gas["specific_heat"]
    return case, r, cp / (cp - r)


def absolute(case, pressure):
    """The resolved case keeps the pressures relative to the operating one."""
    gauge = case["fluid"].get("pressure_values") == "gauge"
    return pressure + (case["fluid"]["operating_pressure"] if gauge else 0.0)


def choked(area, p0, t0, r, gamma):
    """Mass flow (kg/s) of a choked flow without losses through an area (m2)."""
    power = (gamma + 1.0) / (2.0 * (gamma - 1.0))
    return area * p0 * math.sqrt(gamma / (r * t0)) * (2.0 / (gamma + 1.0)) ** power


def table(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def patch(f, name):
    """(points of every face (list of arrays), cells that own them) of a boundary."""
    group = f["VTKHDF"][name]
    points, nodes = group["Points"][:], group["Polygons"]["Connectivity"][:]
    offsets = group["Polygons"]["Offsets"][:]
    faces = [points[nodes[a:b]] for a, b in zip(offsets[:-1], offsets[1:])]
    return faces, group["CellData"]["OwnerCell"][:]


def lift_of(f, mesh):
    """The lift (mm) of the mesh in an open field file, from the place of the valve's bottom."""
    import numpy as np

    points = np.vstack(patch(f, "valve")[0])
    radius = np.hypot(points[:, 1], points[:, 2]) * 1e3
    bottom = points[(radius > 12.0) & (radius < mesh.CONE_LARGE + 0.01), 0].min() * 1e3
    return mesh.CONTACT - mesh.CONE_LARGE - mesh.BOTTOM - float(bottom)


def bench(run):
    """A steady run: lift (mm), discharge coefficients of the gas that enters and leaves, cylinder over
    seat pressure, the largest Mach number."""
    import h5py
    import numpy as np

    mesh = geometry()
    case, r, gamma = conditions(run)
    inlet = case["boundary"]["cylinder"]
    p0 = absolute(case, inlet["total_pressure"])
    with h5py.File(os.path.join(run, "fields.vtkhdf"), "r") as f:
        lift = lift_of(f, mesh)
        faces, owner = patch(f, "seat")
        cells = f["VTKHDF"]["internal"]["CellData"]
        ids, p, mach = cells["GlobalCellIds"][:], cells["pressure"][:], float(cells["mach"][:].max())
    place = np.empty(ids.max() + 1, int)
    place[ids] = np.arange(len(ids))
    x = np.array([q[:, 0].mean() for q in faces]) * 1e3
    order = np.argsort(x)
    seat = float(np.interp(mesh.CONTACT - mesh.SEAT_START + TAP, x[order], p[place[owner]][order]))
    flow = {row["boundary"]: float(row["mass_flow"]) for row in table(os.path.join(run, "boundaries.csv"))}
    ideal = choked(mesh.throat(lift) * 1e-6, p0, inlet["total_temperature"], r, gamma) * WEDGE / 360.0
    return {
        "lift": lift,
        "in": -flow["cylinder"] / ideal,
        "out": flow["outlet"] / ideal,
        "ratio": p0 / seat,
        "mach": mach,
        "measured": STEADY.get(round(lift)) if abs(lift - round(lift)) < 0.01 else None,
    }


def describe(run):
    v = bench(run)
    text = f"lift {v['lift']:.2f} mm: discharge coefficient {v['in']:.3f}"
    if v["measured"]:
        text += f" (measured {v['measured'][0]:.3f}, {100 * (v['in'] / v['measured'][0] - 1):+.1f} %)"
    text += f", cylinder over seat pressure {v['ratio']:.2f}"
    return text + (f" (measured {v['measured'][1]:.2f})" if v["measured"] else "")


def lift_at(time):
    """The lift (mm) at a time (s) of poppet_valve_blowdown.toml, the law of its `[mesh_motion]`: a fit of the
    measured opening at 1350 rpm. The run starts at a lift of 1 mm."""
    ms = 1e3 * time + 2.42
    return 0.15985 * ms**2 + 0.009451 * ms**3 - 0.0017273 * ms**4


def blowdown(run):
    """The cylinder that empties, as lists over the steps: lift (mm), pressure (Pa) and temperature (K) of the
    cylinder, mass flow (kg/s) out of it, discharge coefficient.

    The mass flow is the fall of the mass in the cylinder. The mean over eight places along the cylinder
    leaves out the sound that runs to and fro in it, and the valve that moves in takes some of the volume:
    without that the mass flow would be 2 to 5 % smaller."""
    import numpy as np

    mesh = geometry()
    _, r, gamma = conditions(run)
    rows = table(os.path.join(run, "probes.csv"))
    places = [name[:-2] for name in rows[0] if name.endswith("_p")]
    t = np.array([float(q["time"]) for q in rows])
    p, temperature = (np.array([[float(q[f"{k}_{x}"]) for k in places] for q in rows]) for x in ("p", "T"))
    volume = math.pi * (mesh.BORE**2 - mesh.ROD**2) * mesh.DEPTH * 1e-9
    lift = lift_at(t)
    volume -= math.pi * (mesh.CONE_LARGE**2 - mesh.ROD**2) * (mesh.BOTTOM + lift) * 1e-9
    gas = (p / (r * temperature)).mean(axis=1) * volume
    p, temperature = p.mean(axis=1), temperature.mean(axis=1)
    half = 1.5e-4  # the slope over 0.3 ms
    flow = np.full(len(t), np.nan)
    for i in range(len(t)):
        near = np.abs(t - t[i]) <= half * 1.001
        if t[i] - t[0] >= half and t[-1] - t[i] >= half * 0.999:
            flow[i] = -np.polyfit(t[near] - t[i], gas[near], 1)[0]
    knots = np.linspace(lift.min(), lift.max(), 13)
    area = np.interp(lift, knots, [mesh.throat(float(v)) for v in knots]) * 1e-6
    ideal = np.array([choked(a, q, temp, r, gamma) for a, q, temp in zip(area, p, temperature)])
    return {
        "time": t,
        "lift": lift,
        "p": p,
        "T": temperature,
        "gamma": gamma,
        "flow": flow,
        "coefficient": flow / ideal,
        "ideal": ideal,
    }


def describe_blowdown(run):
    import numpy as np

    v = blowdown(run)
    good = np.isfinite(v["flow"])
    parts = []
    for lift, measured in BLOWDOWN[1:-1]:
        if v["lift"][good].max() >= lift:
            flow = float(np.interp(lift, v["lift"][good], v["flow"][good]))
            coefficient = float(np.interp(lift, v["lift"][good], v["coefficient"][good]))
            parts.append(f"{lift} mm: {flow:.3f} kg/s, coefficient {coefficient:.3f} (measured {measured:.3f} kg/s)")
    return "blow-down " + "; ".join(parts)


def read(path):
    """(faces of the cells on one plane of the wedge (n, 4, 2) in (x, radius), millimetres, fields)."""
    import h5py
    import numpy as np

    from tools.plot.vtkhdf import internal

    with h5py.File(path, "r") as f:
        g = internal(f)
        points, nodes, offsets = g["Points"][:], g["Connectivity"][:], g["Offsets"][:]
        data = {k: g["CellData"][k][:] for k in g["CellData"]}
    for name in ("mach", "pressure"):
        if name not in data:
            sys.exit(f"{path} has no field {name!r}; it has: {', '.join(sorted(data))}")
    p = points[nodes].reshape(-1, 8, 3)
    if not np.all(np.diff(offsets) == 8):
        sys.exit(f"{path} has cells that are no hexahedra")
    p = np.take_along_axis(p, np.argsort(p[:, :, 2], axis=1, kind="stable")[:, :4, None], axis=1)
    quads = np.stack([p[:, :, 0], np.hypot(p[:, :, 1], p[:, :, 2])], axis=2)
    c = quads - quads.mean(axis=1, keepdims=True)
    order = np.argsort(np.arctan2(c[:, :, 1], c[:, :, 0]), axis=1)
    return np.take_along_axis(quads, order[:, :, None], axis=1) * 1e3, data


def panel(ax, quads, values, norm, cmap, box):
    """The field of one plane; the metal stays grey."""
    from matplotlib.collections import PolyCollection

    c = quads.mean(axis=1)
    x0, x1, y0, y1 = box
    keep = (c[:, 0] > x0 - 3) & (c[:, 0] < x1 + 3) & (c[:, 1] > y0 - 3) & (c[:, 1] < y1 + 3)
    drawn = PolyCollection(
        quads[keep], array=values[keep], cmap=cmap, norm=norm, edgecolors="face", linewidths=0.3, antialiased=False
    )
    ax.add_collection(drawn)
    ax.set_facecolor("0.72")
    ax.set(xlim=(x0, x1), ylim=(y0, y1), aspect="equal")
    return drawn


def save(fig, out, name):
    import matplotlib.pyplot as plt

    path = os.path.join(out, name)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(path)


def draw_bench(out, runs):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, Normalize

    from tools.plot.colormaps import RAINBOW, SECOND

    box = (-10.0, 42.0, 4.0, 28.0)
    fig, axes = plt.subplots(len(runs), 2, figsize=(11.5, 2.9 * len(runs) + 0.5), squeeze=False, constrained_layout=True)
    for row, run in zip(axes, runs):
        lift = bench(run)["lift"]
        quads, data = read(os.path.join(run, "fields.vtkhdf"))
        mach = panel(row[0], quads, data["mach"], Normalize(0.0, 3.0), RAINBOW, box)
        p = panel(row[1], quads, data["pressure"] / 1e5, LogNorm(0.1, 3.0), SECOND, box)
        row[0].set_title(f"lift {lift:.0f} mm: Mach number", loc="left", fontsize=10)
        row[1].set_title("absolute pressure", loc="left", fontsize=10)
        row[0].set_ylabel("radius (mm)")
    for ax in axes[-1]:
        ax.set_xlabel("x (mm)")
    fig.colorbar(mach, ax=axes[:, 0], label="Mach number", location="bottom", shrink=0.7, pad=0.02)
    bar = fig.colorbar(p, ax=axes[:, 1], label="pressure (bar)", location="bottom", shrink=0.7, pad=0.02)
    bar.set_ticks([0.1, 0.2, 0.5, 1.0, 2.0, 3.0], labels=["0.1", "0.2", "0.5", "1", "2", "3"])
    save(fig, out, "poppet_valve_bench.png")


def draw_curve(out, runs):
    import matplotlib.pyplot as plt

    found = sorted((bench(run) for run in runs), key=lambda v: v["lift"])
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.6, 3.8), constrained_layout=True)
    lifts = [v["lift"] for v in found]
    source = "Winroth, Ford & Alfredsson 2018"
    left.plot(list(STEADY), [m[0] for m in STEADY.values()], "o", color="black", label=source)
    left.plot(lifts, [v["in"] for v in found], "s-", color="tab:red", label="computed")
    left.set(xlabel="lift (mm)", ylabel="discharge coefficient", ylim=(0.6, 1.02))
    right.plot(list(STEADY), [m[1] for m in STEADY.values()], "o", color="black", label=source)
    right.plot(lifts, [v["ratio"] for v in found], "s-", color="tab:red", label="computed")
    right.axhline(1.893, color="0.5", linestyle=":", linewidth=1.0)
    right.text(6.0, 1.86, "Mach 1", ha="right", va="top", fontsize=8.5, color="0.4")
    right.set(xlabel="lift (mm)", ylabel="cylinder over seat pressure")
    left.legend(frameon=False, loc="lower right")
    right.legend(frameon=False, loc="upper left")
    save(fig, out, "poppet_valve_curve.png")


def draw_blowdown(out, run):
    import glob

    import h5py
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import Normalize

    from tools.plot.colormaps import RAINBOW

    mesh = geometry()
    files = {}
    for path in [*glob.glob(os.path.join(run, "fields_*.vtkhdf")), os.path.join(run, "fields.vtkhdf")]:
        with h5py.File(path, "r") as f:
            files[round(lift_of(f, mesh), 2)] = path
    lifts = sorted(files)
    rows = (len(lifts) + 1) // 2
    fig, axes = plt.subplots(rows, 2, figsize=(11.5, 2.9 * rows + 0.5), squeeze=False, constrained_layout=True)
    v = blowdown(run)
    for ax in axes.flat[len(lifts) :]:
        ax.set_axis_off()
    for ax, lift in zip(axes.flat, lifts):
        quads, data = read(files[lift])
        mach = panel(ax, quads, data["mach"], Normalize(0.0, 3.0), RAINBOW, (-10.0, 42.0, 4.0, 28.0))
        p = float(np.interp(lift, v["lift"], v["p"])) / 1e5
        ax.set_title(f"lift {lift:.1f} mm, {p:.1f} bar in the cylinder", loc="left", fontsize=10)
    for ax in axes[:, 0]:
        ax.set_ylabel("radius (mm)")
    for ax in axes[-1]:
        ax.set_xlabel("x (mm)")
    fig.colorbar(mach, ax=axes, label="Mach number", shrink=0.8, pad=0.01)
    save(fig, out, "poppet_valve_blowdown.png")

    fig, (left, right) = plt.subplots(1, 2, figsize=(9.6, 3.8), constrained_layout=True)
    left.plot(*zip(*BLOWDOWN), "o", color="black", label="Winroth, Ford & Alfredsson 2018")
    left.plot(v["lift"], v["flow"], color="tab:red", label="computed")
    left.plot(v["lift"], v["ideal"], color="0.5", linestyle=":", label="without losses")
    left.set(xlabel="lift (mm)", ylabel="mass flow out of the cylinder (kg/s)", ylim=(0.0, None))
    left.legend(frameon=False)
    right.plot(v["lift"], v["p"] / 1e5, color="tab:blue")
    right.set(xlabel="lift (mm)", ylabel="pressure in the cylinder (bar)")
    save(fig, out, "poppet_valve_mass_flow.png")


def main():
    words = sys.argv[1:]
    moving = []
    while "--blowdown" in words[:-1]:
        at = words.index("--blowdown")
        moving.append(words[at + 1])
        del words[at : at + 2]
    if words and words[0] == "--numbers":
        for run in words[1:]:
            print(describe(run))
        for run in moving:
            print(describe_blowdown(run))
        return
    if not words or (len(words) < 2 and not moving):
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    out, runs = words[0], words[1:]
    os.makedirs(out, exist_ok=True)
    if runs:
        draw_bench(out, runs if len(runs) <= 3 else [runs[i] for i in (0, len(runs) // 2, -1)])
        draw_curve(out, runs)
    for run in moving:
        draw_blowdown(out, run)


if __name__ == "__main__":
    main()
