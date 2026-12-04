"""Sound waves with the all-speed compressible form (step 33, stages AS1 and AS2).

sound_burst_box.png: a tone burst from a membrane in the wall of a closed
box, the pressure against the operating pressure and the speed of the gas.
sound_pulse_tube.png: a pressure pulse in a closed tube that splits into two
pulses running apart at the isentropic speed of sound, the pressure and the
velocity against the exact solution of d'Alembert. (The temperature of the
same runs: tools/plot/compression_heat.py.)

    pip install matplotlib h5py numpy
    python3 -m tools.plot.sound_waves OUT_DIR BURST_RUN TUBE_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/sound_burst_box.toml --out output/sound_burst
    target/release/foehn flow examples/cases/flow/sound_pulse_tube.toml --out output/sound_pulse
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import RAINBOW, UNIFORM
from tools.plot.turbulence_fields import read

P_OP = 101325.0  # Pa, the operating pressure of both cases
R_GAS = 8.314462618 / 0.0289647  # J/(kg K), the gas of both cases
T_GAS = 300.0  # K
GAMMA = 1005.0 / (1005.0 - R_GAS)  # c_p / c_v with c_p = 1005 J/(kg K)


def field(run, names):
    """The cell quadrilaterals and the named cell fields of a run."""
    path = os.path.join(run, "fields.vtkhdf")
    quads, _, d = read(path)
    for n in names:
        if n not in d:
            sys.exit(f"{path} has no field `{n}`; it has: {', '.join(sorted(d))}")
    return quads, d


def burst(out, run):
    quads, d = field(run, ["pressure", "speed"])
    p = d["pressure"] - P_OP
    m = np.abs(p).max()
    fig, axs = plt.subplots(1, 2, figsize=(14.0, 4.5), constrained_layout=True)
    q = quads * 100.0
    pc = PolyCollection(q, array=p, cmap=UNIFORM, edgecolors="face", linewidths=0.2)
    pc.set_clim(-m, m)
    axs[0].add_collection(pc)
    fig.colorbar(pc, ax=axs[0], label="pressure − operating pressure (Pa)", shrink=0.95, pad=0.01)
    axs[0].set_title(
        f"Pressure after 2.2 ms: −{-p.min():.0f} to +{p.max():.0f} Pa around 101 325 Pa", fontsize=11
    )
    sc = PolyCollection(q, array=d["speed"], cmap=RAINBOW, edgecolors="face", linewidths=0.2)
    axs[1].add_collection(sc)
    fig.colorbar(sc, ax=axs[1], label="speed (m/s)", shrink=0.95, pad=0.01)
    axs[1].set_title(f"Speed of the gas, up to {d['speed'].max():.2f} m/s", fontsize=11)
    for ax in axs:
        # the membrane: the strip of the left wall around y = 20 cm
        ax.plot([0.0, 0.0], [17.0, 23.0], color="k", linewidth=5, solid_capstyle="butt")
        ax.set_xlim(0.0, 100.0)
        ax.set_ylim(0.0, 60.0)
        ax.set_aspect("equal")
        ax.set_xlabel("x (cm)")
        ax.set_ylabel("y (cm)")
    fig.savefig(os.path.join(out, "sound_burst_box.png"), dpi=100)
    plt.close(fig)


def pulse(out, run):
    quads, d = field(run, ["pressure", "velocity_x", "density"])
    x = quads.mean(axis=1)[:, 0]
    order = np.argsort(x)
    x = x[order]
    p = d["pressure"][order] - P_OP
    u = d["velocity_x"][order]
    # the case: a pulse of 100 Pa and width 5 cm at x = 0.5 m, after 0.84 ms
    amplitude, width, centre, t = 100.0, 0.05, 0.5, 0.84e-3
    a = np.sqrt(GAMMA * R_GAS * T_GAS)
    rho = P_OP / (R_GAS * T_GAS)

    def g(s):
        return np.exp(-((s / width) ** 2))

    xe = np.linspace(0.0, 1.0, 2001)
    right, left = g(xe - centre - a * t), g(xe - centre + a * t)
    fig, axs = plt.subplots(1, 2, figsize=(14.0, 4.2), constrained_layout=True)
    axs[0].plot(xe, amplitude * g(xe - centre), color="0.6", linestyle="--", label="start (t = 0)")
    axs[0].plot(xe, 0.5 * amplitude * (right + left), color="k", linewidth=1.2, label="exact, t = 0.84 ms")
    axs[0].plot(x[::4], p[::4], "o", color="#d62728", markersize=3.5, label="Foehncraft, 400 cells")
    axs[0].set_ylabel("pressure − operating pressure (Pa)")
    axs[0].set_title(
        f"The pulse splits into two halves at the speed of sound {a:.1f} m/s (isentropic)",
        fontsize=11,
    )
    axs[1].plot(
        xe, amplitude / (2.0 * rho * a) * (right - left), color="k", linewidth=1.2, label="exact, t = 0.84 ms"
    )
    axs[1].plot(x[::4], u[::4], "o", color="#1f77b4", markersize=3.5, label="Foehncraft, 400 cells")
    axs[1].set_ylabel("velocity (m/s)")
    axs[1].set_title("The gas moves with each pulse, u = ± p′/(ρ a)", fontsize=11)
    for ax in axs:
        ax.set_xlim(0.0, 1.0)
        ax.set_xlabel("x (m)")
        ax.grid(True, linewidth=0.4, alpha=0.5)
        ax.legend(frameon=False)
    fig.savefig(os.path.join(out, "sound_pulse_tube.png"), dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, burst_run, tube_run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    burst(out, burst_run)
    pulse(out, tube_run)


if __name__ == "__main__":
    main()
