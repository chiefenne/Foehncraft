"""A sound pulse leaves a tube through non-reflecting outlets (step 33,
stage AS3).

sound_pulse_open_tube.png: the pressure along the tube at the end of the
run, when both halves of the pulse have reached the open ends: with
`non_reflecting = true` the tube is quiet, with the pressure fixed at the
ends each half came back with the opposite sign. The pulse of the start is
drawn for scale.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.open_tube OUT_DIR OPEN_RUN FIXED_RUN

with the output directories of

    target/release/foehn flow examples/cases/flow/sound_pulse_open_tube.toml --out output/open_tube
    target/release/foehn flow examples/cases/flow/sound_pulse_open_tube.toml --out output/open_tube_fixed \
        --set boundary.xmin.non_reflecting=false --set boundary.xmax.non_reflecting=false
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.plot.turbulence_fields import read

# the case: operating pressure (Pa), the pulse of the start (Pa, m, m), the
# speed of sound (m/s) and the end of the run (s)
P_OP, AMPLITUDE, WIDTH, CENTRE, SOUND, END = 101325.0, 100.0, 0.05, 0.5, 347.20075, 2.2e-3


def pressure(run):
    """x and the pressure over the operating pressure along the tube."""
    path = os.path.join(run, "fields.vtkhdf")
    quads, _, d = read(path)
    if "pressure" not in d:
        sys.exit(f"{path} has no field `pressure`; it has: {', '.join(sorted(d))}")
    x = quads[:, :, 0].mean(axis=1)
    order = np.argsort(x)
    p = d["pressure"][order]
    # absolute values (the default of a case file, D239) or gauge ones
    return x[order], p - (P_OP if p.mean() > 0.5 * P_OP else 0.0)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    out, open_run, fixed_run = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    fig, ax = plt.subplots(figsize=(11.0, 4.8), constrained_layout=True)
    xe = np.linspace(0.0, 1.0, 801)
    ax.plot(
        xe, AMPLITUDE * np.exp(-((xe - CENTRE) / WIDTH) ** 2), color="0.6", linestyle="--", linewidth=1.0,
        label="the pulse at the start (it splits into two halves of 50 Pa)",
    )
    x, p = pressure(fixed_run)
    ax.plot(x, p, color="#1f77b4", linewidth=1.6, label="fixed pressure at both ends: each half came back inverted")
    x, p = pressure(open_run)
    ax.plot(x, p, color="#d62728", linewidth=1.6, label="non-reflecting ends: the halves left")
    travelled = SOUND * END - CENTRE
    for xa in (travelled, 1.0 - travelled):
        ax.axvline(xa, color="0.8", linewidth=0.6)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-60.0, 110.0)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("pressure over the level of the gas (Pa)")
    ax.set_title(
        f"A sound pulse in an open tube, {1000.0 * END:.1f} ms after the start "
        "(thin lines: where a reflected half would stand)",
        fontsize=11,
    )
    ax.grid(True, linewidth=0.4, alpha=0.5)
    ax.legend(frameon=False, loc="upper right")
    fig.savefig(os.path.join(out, "sound_pulse_open_tube.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()
