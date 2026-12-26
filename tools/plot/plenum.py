"""Vessels behind an outlet (`plenum`), against their exact solutions
(step 33, stage AS10b).

nozzle_fills_vessel.png: the Mach number along the nozzle while the vessel
fills, with the exact place of the shock, and the pressure in the vessel.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.plenum OUT_DIR FILLING_RUN

with the output directory of examples/cases/flow/nozzle_fills_vessel.toml.

    python3 -m tools.plot.plenum --filling RUN
    python3 -m tools.plot.plenum --resonator RUN

print the rate of the pressure rise over gamma R T0 m*/V, and the
frequency and the pressures of plenum_resonator.toml over those of linear
acoustics.
"""

import csv
import glob
import math
import os
import sys

import numpy as np
import tomllib

from tools.plot import nozzle_exact as nozzle

VOLUME, START = 6.0e-4, 0.5 * nozzle.P0
THROAT = 0.5e-3 * 0.01
RATE = nozzle.GAMMA * nozzle.R_GAS * nozzle.T0 * nozzle.mass_flow(THROAT) / VOLUME

WAVE = 2.02875784  # the first root of tan(k) = -k
SOUND = math.sqrt(nozzle.GAMMA * nozzle.R_GAS * 300.0)


def probe(run, name):
    """(times (s), pressure (Pa)) of a probe."""
    with open(os.path.join(run, "probes.csv")) as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    key = f"{name}_p"
    if key not in rows[0]:
        sys.exit(f"{run}/probes.csv has no column '{key}'; it has: {', '.join(rows[0])}")
    return (np.array([float(r[k]) for r in rows]) for k in ("time", key))


def filling(run):
    """The rate of the pressure rise over the exact one, between 0.6 and 0.9 p0."""
    t, p = probe(run, "vessel")
    inside = (p > 0.6 * nozzle.P0) & (p < 0.9 * nozzle.P0)
    return {"pressure rise": float(np.polyfit(t[inside], p[inside], 1)[0]) / RATE}


def resonator(run):
    """Frequency and amplitudes over the exact ones."""
    out = {}
    for name, x in (("closed", 0.0025), ("vessel", 0.9975)):
        t, p = probe(run, name)
        p = p - 101325.0
        # p = a cos(w t) + b sin(w t) + c: the frequency of the least error
        best = None
        for f in np.linspace(0.97, 1.03, 601):
            w = f * WAVE * SOUND
            m = np.stack([np.cos(w * t), np.sin(w * t), np.ones_like(t)], axis=1)
            q, rest, _, _ = np.linalg.lstsq(m, p, rcond=None)
            rest = float(rest[0]) if len(rest) else 0.0
            if best is None or rest < best[0]:
                best = (rest, f, math.hypot(q[0], q[1]))
        out[f"{name} end, frequency"] = best[1]
        out[f"{name} end, amplitude"] = best[2] / abs(100.0 * math.cos(WAVE * x))
    return out


def main():
    if len(sys.argv) == 3 and sys.argv[1] in ("--filling", "--resonator"):
        found = filling(sys.argv[2]) if sys.argv[1] == "--filling" else resonator(sys.argv[2])
        for name, value in found.items():
            print(f"{name:22} {value:.4f} of the exact value")
        return
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from tools.plot.colormaps import RAINBOW
    from tools.plot.turbulence_fields import read

    out, run = sys.argv[1:]
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        dt = tomllib.load(f)["time"]["time_step"]
    times, rows = [], []
    for path in sorted(glob.glob(os.path.join(run, "fields_[0-9]*.vtkhdf"))):
        quads, _, data = read(path)
        x = quads[:, :, 0].mean(axis=1)
        order = np.argsort(x)
        if "mach" not in data:
            sys.exit(f"{path} has no field 'mach'; it has: {', '.join(sorted(data))}")
        times.append(1e3 * dt * int(os.path.basename(path)[len("fields_") : -len(".vtkhdf")]))
        rows.append(data["mach"][order])
    if not rows:
        sys.exit(f"{run} has no fields_*.vtkhdf: run the case with its [output] fields_every")
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(9.6, 5.2), sharey=True, constrained_layout=True, gridspec_kw={"width_ratios": [1.6, 1]}
    )
    im = a.pcolormesh(1e3 * np.sort(x), times, np.array(rows), cmap=RAINBOW, shading="nearest", rasterized=True)
    _, high = nozzle.back_pressure_limits()
    ends = np.linspace(START / nozzle.P0, high - 2e-3, 80)
    where = [100.0 * nozzle.shock(pe)[0] for pe in ends]  # (in lengths of 0.1 m)
    when = [1e3 * (pe * nozzle.P0 - START) / RATE for pe in ends]
    a.plot(where, when, "w--", lw=1.4)
    a.axvline(150.0, color="white", lw=0.7, ls=":")
    a.set_xlabel("distance along the nozzle (mm), throat at 150 mm")
    a.set_ylabel("time (ms)")
    fig.colorbar(im, ax=a, label="Mach number (dashed: exact place of the shock)", location="top", shrink=0.8)
    t, p = probe(run, "vessel")
    b.plot(p / nozzle.P0, 1e3 * t, color="#b2182b", lw=1.6, label="computed")
    b.plot([pe for pe in ends], when, "k--", lw=1.0, label="exact, choked")
    b.set_xlabel("pressure in the vessel over that of the reservoir")
    b.legend(fontsize=8, loc="upper left", frameon=False)
    b.set_ylim(0.0, max(times))
    path = os.path.join(out, "nozzle_fills_vessel.png")
    fig.savefig(path, dpi=140)
    print(path)


if __name__ == "__main__":
    main()
