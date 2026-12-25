"""A round pressure pulse in a stream at Mach 0.5 that leaves a box through
its far field, against the exact solution of linear acoustics (step 33,
stage AS10a; the benchmark of Tam & Webb 1993, J. Comput. Phys. 107).

pressure_pulse_far_field.png: the pressure of the far-field run at three
times (above) and of the same box with a velocity inlet and fixed
pressures (below).

    pip install matplotlib h5py numpy
    python3 -m tools.plot.pressure_pulse OUT_DIR FAR_RUN FIXED_RUN

with the output directories of
examples/cases/flow/pressure_pulse_far_field.toml and
examples/cases/flow/pressure_pulse_fixed_outlets.toml.

`python3 -m tools.plot.pressure_pulse --errors RUN ...` prints the largest
and the root mean square difference from the exact pressure at every
output time, over the 100 Pa of the start pulse.

With a pulse eps exp(-alpha r^2) at the start and the speed of sound c the
exact pressure is (Tam & Webb 1993, equation 4.3)

    p = eps/(2 alpha) int_0^inf exp(-xi^2/(4 alpha)) cos(xi c t) J_0(xi eta) xi dxi

with eta the distance from the centre of the pulse, which moves with the
stream.
"""

import glob
import math
import os
import sys

import numpy as np
import tomllib

AMPLITUDE, WIDTH, MACH = 100.0, 0.06, 0.5
P_OP, T0 = 101325.0, 300.0
R = 8.314462618 / 0.0289647
GAMMA = 1005.0 / (1005.0 - R)
SOUND = math.sqrt(GAMMA * R * T0)


def exact(x, y, t):
    """The exact pressure above that of the stream (Pa) at the points (x, y) and the time t."""
    alpha = math.log(2.0) / WIDTH**2
    drift = MACH * SOUND * t / math.sqrt(2.0)
    eta = np.hypot(x - drift, y - drift)
    grid = np.linspace(0.0, eta.max(), 400)
    xi = np.linspace(0.0, 12.0 * math.sqrt(alpha), 600)
    angles = (np.arange(250) + 0.5) * math.pi / 250
    weight = np.exp(-(xi**2) / (4.0 * alpha)) * np.cos(xi * SOUND * t) * xi
    step = xi[1] - xi[0]
    # J_0(z) is the mean of cos(z sin(a)) over half a turn
    radial = np.zeros_like(grid)
    for a in angles:
        radial += np.cos(np.outer(grid * math.sin(a), xi)) @ weight
    radial *= AMPLITUDE / (2.0 * alpha) * step / len(angles)
    return np.interp(eta, grid, radial)


def fields(run):
    """[(time, centres (n, 2), corners (n, 4, 2), pressure above the stream (Pa))] of a run."""
    from tools.plot.turbulence_fields import read

    found = []
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        dt = tomllib.load(f)["time"]["time_step"]
    for path in sorted(glob.glob(os.path.join(run, "fields_[0-9]*.vtkhdf"))):
        t = dt * int(os.path.basename(path)[len("fields_") : -len(".vtkhdf")])
        quads, _, data = read(path)
        if "pressure" not in data:
            sys.exit(f"{path} has no field 'pressure'; it has: {', '.join(sorted(data))}")
        found.append((t, quads.mean(axis=1), quads, data["pressure"] - P_OP))
    if not found:
        sys.exit(f"{run} has no fields_*.vtkhdf: run the case with its [output] fields_every")
    return found


def errors(run):
    """[(time, largest, root mean square)] of the difference from the exact pressure over the pulse."""
    out = []
    for t, c, _, p in fields(run):
        d = (p - exact(c[:, 0], c[:, 1], t)) / AMPLITUDE
        out.append((t, float(np.abs(d).max()), float(np.sqrt((d**2).mean()))))
    return out


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--errors":
        for run in sys.argv[2:]:
            print(run)
            for t, big, rms in errors(run):
                print(f"  t {1e3 * t:.2f} ms: largest {100 * big:.2f} %, root mean square {100 * rms:.2f} % of the pulse")
        return
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    from tools.plot.colormaps import UNIFORM

    out, far, fixed = sys.argv[1:]
    fig, axes = plt.subplots(2, 3, figsize=(9.8, 6.4), sharex=True, sharey=True, constrained_layout=True)
    for row, run, name in ((0, far, "far field"), (1, fixed, "fixed pressure")):
        steps = fields(run)
        for ax, share in zip(axes[row], (0.3, 0.6, 0.9)):
            t, _, quads, p = steps[round(share * (len(steps) - 1))]
            pc = PolyCollection(quads, array=p, cmap=UNIFORM, edgecolors="face", linewidths=0.3, antialiased=False)
            pc.set_clim(-20.0, 20.0)
            ax.add_collection(pc)
            ax.set_xlim(-0.5, 0.5)
            ax.set_ylim(-0.5, 0.5)
            ax.set_aspect("equal")
            ax.set_title(f"{name}, {1e3 * t:.1f} ms", fontsize=9)
    for ax in axes[1]:
        ax.set_xlabel("x (m)")
    for ax in axes[:, 0]:
        ax.set_ylabel("y (m)")
    fig.colorbar(pc, ax=axes, label="pressure above the stream (Pa)", shrink=0.9, pad=0.01)
    path = os.path.join(out, "pressure_pulse_far_field.png")
    fig.savefig(path, dpi=140)
    print(path)


if __name__ == "__main__":
    main()
