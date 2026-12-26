"""The pressure waves of a valve that closes within a millisecond, against
the law of Joukowsky and the exact solution (step 33, stage AS10b, check V11).

water_hammer.png: the pressure along the pipe over the time, and the
pressure at the valve with the exact one.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.water_hammer OUT_DIR RUN

with the output directory of examples/cases/flow/water_hammer.toml.
`python3 -m tools.plot.water_hammer --check RUN` prints the pressure rise
at the valve over rho c du, the period over 4 L/c and the lowest plateau.
"""

import csv
import glob
import os
import sys

import numpy as np
import tomllib

RHO, SOUND, SPEED, LENGTH, P0 = 998.2, 1482.0, 1.0, 10.0, 2.0e6
RISE = RHO * SOUND * SPEED
PERIOD = 4.0 * LENGTH / SOUND
CLOSING = 1.0e-3  # s, the velocity falls evenly


def exact(t):
    """The exact pressure (Pa) at the valve: every half period the reservoir
    sends the front back with its sign turned, and the valve doubles it."""
    front = lambda s: np.clip(s / CLOSING, 0.0, 1.0)
    p, sign = front(t), -2.0
    for n in range(1, int(np.max(t) / (0.5 * PERIOD)) + 2):
        p = p + sign * front(t - 0.5 * n * PERIOD)
        sign = -sign
    return P0 + RISE * p


def valve(run):
    """(times (s), pressure (Pa)) at the valve."""
    with open(os.path.join(run, "probes.csv")) as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    if "valve_p" not in rows[0]:
        sys.exit(f"{run}/probes.csv has no column 'valve_p'; it has: {', '.join(rows[0])}")
    return (np.array([float(r[k]) for r in rows]) for k in ("time", "valve_p"))


def judge(run):
    """The numbers over the exact ones: first plateau, low plateau, period, highest pressure; and
    the root mean square difference from the exact pressure over the rise."""
    t, p = valve(run)

    def plateau(start, end):
        inside = (t > start * PERIOD) & (t < end * PERIOD)
        return float(p[inside].mean())

    high, low = plateau(0.1, 0.4), plateau(0.6, 0.9)
    # the falling edges of two periods cross the pressure of the reservoir
    falls = [
        float(np.interp(P0, [p[i + 1], p[i]], [t[i + 1], t[i]]))
        for i in range(len(p) - 1)
        if p[i] > P0 >= p[i + 1]
    ]
    period = falls[1] - falls[0] if len(falls) > 1 else float("nan")
    return {
        "rise": (high - P0) / RISE,
        "fall": (P0 - low) / RISE,
        "period": period / PERIOD,
        "peak": (float(p.max()) - P0) / RISE,
        "rms": float(np.sqrt(np.mean((p - exact(t)) ** 2))) / RISE,
    }


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        for name, value in judge(sys.argv[2]).items():
            print(f"{name:7} {value:.4f} of the exact value" if name != "rms" else f"rms     {value:.4f} of the rise")
        return
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from tools.plot.colormaps import UNIFORM
    from tools.plot.turbulence_fields import read

    out, run = sys.argv[1:]
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        dt = tomllib.load(f)["time"]["time_step"]
    times, rows = [], []
    for path in sorted(glob.glob(os.path.join(run, "fields_[0-9]*.vtkhdf"))):
        quads, _, data = read(path)
        x = quads[:, :, 0].mean(axis=1)
        order = np.argsort(x)
        times.append(1e3 * dt * int(os.path.basename(path)[len("fields_") : -len(".vtkhdf")]))
        rows.append(data["pressure"][order] / 1e5)
    if not rows:
        sys.exit(f"{run} has no fields_*.vtkhdf: run the case with its [output] fields_every")
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(9.6, 5.2), sharey=True, constrained_layout=True, gridspec_kw={"width_ratios": [1.6, 1]}
    )
    im = a.pcolormesh(np.sort(x), times, np.array(rows), cmap=UNIFORM, shading="nearest", rasterized=True)
    a.set_xlabel("distance from the reservoir (m), valve at 10 m")
    a.set_ylabel("time after the valve began to close (ms)")
    fig.colorbar(im, ax=a, label="pressure (bar)", location="top", shrink=0.8)
    t, p = valve(run)
    b.plot(p / 1e5, 1e3 * t, color="#b2182b", lw=1.6, label="computed")
    s = np.linspace(0.0, t[-1], 4000)
    b.plot(exact(s) / 1e5, 1e3 * s, "k--", lw=1.0, label="exact (Joukowsky)")
    b.set_xlabel("pressure at the valve (bar)")
    b.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=2, frameon=False)
    b.set_ylim(0.0, max(times))
    path = os.path.join(out, "water_hammer.png")
    fig.savefig(path, dpi=140)
    print(path)


if __name__ == "__main__":
    main()
