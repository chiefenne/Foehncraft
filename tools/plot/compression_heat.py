"""Compression heats a gas: the total energy of the all-speed form (step 33, stage AS2).

compression_heat.png, three panels:

* the temperature in the closed box of the tone burst (sound_burst_box),
  as the difference to the 300 K of the start: the gas is warmer in the
  crests of the waves and colder in the troughs;
* the temperature along the tube of the sound pulse (sound_pulse_tube)
  against the isentrope of each gas particle, T = T₀ (p/p_start)^((γ−1)/γ):
  the two pulses are warm, and the gas of the start pulse, which went back
  to the pressure level, stays cold in the middle;
* the temperature along the tube that is filled through its inlet
  (compressible_tube_filling) against the exact solution: the gas that was
  in the tube is compressed along one isentrope, the gas that entered
  later is compressed less.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.compression_heat OUT_DIR BURST_RUN TUBE_RUN FILLING_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/sound_burst_box.toml --out output/burst
    target/release/foehn flow examples/cases/flow/sound_pulse_tube.toml --out output/pulse
    target/release/foehn flow examples/cases/flow/compressible_tube_filling.toml --out output/filling
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection

from tools.plot.colormaps import UNIFORM
from tools.plot.sound_waves import GAMMA, P_OP, T_GAS, field

K = (GAMMA - 1.0) / GAMMA  # the exponent of the isentrope T ~ p^K


def along(run, names):
    """The named cell fields of a tube along x."""
    quads, d = field(run, names)
    x = quads.mean(axis=1)[:, 0]
    order = np.argsort(x)
    return x[order], [d[n][order] for n in names]


def box(fig, ax, run):
    quads, d = field(run, ["temperature"])
    t = (d["temperature"] - T_GAS) * 1000.0
    m = np.abs(t).max()
    pc = PolyCollection(quads * 100.0, array=t, cmap=UNIFORM, edgecolors="face", linewidths=0.2)
    pc.set_clim(-m, m)
    ax.add_collection(pc)
    fig.colorbar(pc, ax=ax, label="temperature − 300 K (mK)", shrink=0.8, pad=0.01)
    # the membrane: the strip of the left wall around y = 20 cm
    ax.plot([0.0, 0.0], [17.0, 23.0], color="k", linewidth=5, solid_capstyle="butt")
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(0.0, 60.0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (cm)")
    ax.set_ylabel("y (cm)")
    ax.set_title(
        f"A tone burst warms and cools the gas: −{-t.min():.0f} to +{t.max():.0f} mK", fontsize=11
    )


def pulse(ax, run):
    x, (p, t) = along(run, ["pressure", "temperature"])
    # the case: a pulse of 100 Pa and width 5 cm at x = 0.5 m, after 0.84 ms
    amplitude, width, centre, time = 100.0, 0.05, 0.5, 0.84e-3
    a = np.sqrt(GAMMA * 8.314462618 / 0.0289647 * T_GAS)

    def g(s):
        return np.exp(-((s / width) ** 2))

    xe = np.linspace(0.0, 1.0, 2001)
    start = P_OP + amplitude * g(xe - centre)
    now = P_OP + 0.5 * amplitude * (g(xe - centre - a * time) + g(xe - centre + a * time))
    exact = T_GAS * (now / start) ** K
    ax.plot(xe, (exact - T_GAS) * 1000.0, color="k", linewidth=1.2, label="isentrope of each particle")
    ax.plot(x[::4], (t[::4] - T_GAS) * 1000.0, "o", color="#d62728", markersize=3.5,
            label="Foehncraft, 400 cells")
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("temperature − 300 K (mK)")
    ax.set_title("A pulse of 100 Pa after 0.84 ms: warm waves, a cold spot", fontsize=11)
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.set_ylim(-95.0, 75.0)
    ax.legend(frameon=False, loc="upper center", fontsize=9)


def filling(ax, run):
    x, (p, t) = along(run, ["pressure", "temperature"])
    # the case: a tube of 0.1 m filled at 1 m/s with gas at 300 K for 10 ms
    length, u, time = 0.1, 1.0, 1.0e-2
    xe = np.linspace(0.0, length, 2001)
    contact = length * (1.0 - np.exp(-u * time / length))
    exact = np.where(
        xe < contact,
        T_GAS * (1.0 - np.minimum(xe, contact) / length) ** (-(GAMMA - 1.0)),
        T_GAS * np.exp((GAMMA - 1.0) * u * time / length),
    )
    ax.plot(xe * 1000.0, exact, color="k", linewidth=1.2, label="exact (no conduction)")
    ax.plot(x * 1000.0, t, "o", color="#d62728", markersize=3.5, label="Foehncraft, 40 cells")
    ax.axvline(contact * 1000.0, color="0.6", linestyle="--", linewidth=0.8)
    ax.text(contact * 1000.0 + 1.5, 301.6, "← gas that entered", fontsize=9, color="0.3")
    ax.text(contact * 1000.0 + 1.5, 310.9, "gas of the start, on one isentrope →", fontsize=9,
            color="0.3")
    ax.set_xlim(0.0, length * 1000.0)
    ax.set_ylim(299.0, 314.0)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("temperature (K)")
    ax.set_title(
        f"A tube pumped up to {p.mean() / P_OP:.3f} p₀ in 10 ms: up to {t.max():.1f} K", fontsize=11
    )
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="lower right")


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    out, burst_run, tube_run, filling_run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    fig, axs = plt.subplots(
        1, 3, figsize=(16.0, 4.0), constrained_layout=True, gridspec_kw={"width_ratios": [1.35, 1.0, 1.0]}
    )
    box(fig, axs[0], burst_run)
    pulse(axs[1], tube_run)
    filling(axs[2], filling_run)
    fig.savefig(os.path.join(out, "compression_heat.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
