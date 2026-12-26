"""Resins that cure (step 41, stage P7).

cure.png: a hot mould that fills with a cool resin and cures it: the
temperature while it fills, the degree of cure when the layers at the
walls pass their gel point, the temperature when the core has overtaken
the mould, and the course of both at the wall and in the core.
cure_curves.png: the three closed boxes against their exact curves: a
constant temperature, an insulated resin, a rubber that waits.

    pip install matplotlib numpy h5py
    python3 -m tools.plot.cure OUT_DIR ISOTHERMAL INSULATED RUBBER MOULD

The four folders are results of cure_isothermal.toml, cure_insulated.toml,
rubber_scorch_isothermal.toml and mould_filling_cure.toml
(python3 tools/check/cure.py makes them).
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tools.check.cure import GEL, MOULD, RISE, START, cells, logistic, scorched, table


def lattice(centre, values):
    """The values on the lattice of a generated mesh: x, y and the array."""
    x, y = np.unique(np.round(centre[:, 0], 9)), np.unique(np.round(centre[:, 1], 9))
    i = np.searchsorted(x, np.round(centre[:, 0], 9))
    j = np.searchsorted(y, np.round(centre[:, 1], 9))
    out = np.full((len(y), len(x)), np.nan)
    out[j, i] = values
    return x, y, out


def frame_at(folder, time):
    """The field file of the frame nearest to `time` and its time."""
    with open(os.path.join(folder, "series.json"), encoding="utf-8") as f:
        entries = json.load(f)["entries"]
    e = min(entries, key=lambda e: abs(e["time"] - time))
    return os.path.join(folder, e["files"]["fields"]), e["time"]


def need(fields, name, file):
    if name not in fields:
        sys.exit(f"{file} has no field `{name}`; it has: {', '.join(sorted(fields))}")
    return fields[name]


def mould(out, folder):
    fig, ax = plt.subplots(
        4, 1, figsize=(10, 9.4), gridspec_kw={"height_ratios": [1, 1, 1, 2.6]}
    )
    shown = [
        (0.13, "temperature", "inferno", (90.0, 150.0), "temperature (°C)"),
        (10.0, "cure", "viridis", (0.0, 1.0), "degree of cure"),
        (13.0, "temperature", "inferno", (90.0, 220.0), "temperature (°C)"),
    ]
    texts = [
        "while it fills: cool resin, hot walls",
        "the layers at the walls have passed their gel point (white line), the core has not",
        "the heat of the reaction: the core is hotter than the mould",
    ]
    for a, (time, name, colours, (low, high), label), text in zip(
        ax[:3], shown, texts, strict=True
    ):
        file, at = frame_at(folder, time)
        centre, f = cells(file)
        values = need(f, name, file)
        if name == "temperature":
            values = values - 273.15
        x, y, z = lattice(centre, values)
        _, _, resin = lattice(centre, need(f, "volume_fraction", file))
        z = np.where(resin > 0.5, z, np.nan)
        m = a.pcolormesh(
            x * 1e3, y * 1e3, z, cmap=colours, vmin=low, vmax=high, shading="nearest"
        )
        a.set_facecolor("0.85")
        plt.colorbar(m, ax=a, pad=0.01, label=label)
        if name == "cure":
            a.contour(x * 1e3, y * 1e3, z, levels=[GEL], colors="white", linewidths=1.2)
        a.set_title(f"{at:.2f} s, {text}", fontsize=10, loc="left")
        a.set_ylabel("y (mm)")
        a.set_xlim(0.0, 40.0)
        a.set_ylim(0.0, 2.0)
    ax[2].set_xlabel("x (mm); the slit is drawn higher than it is")
    t = table(os.path.join(folder, "probes.csv"))
    # (before the resin reaches the probes they sit in the air)
    t = {k: v[t["time"] > 0.2] for k, v in t.items()}
    a = ax[3]
    a.plot(t["time"], t["skin_T"] - 273.15, color="tab:red", lw=1.2, ls="--", label="temperature at the wall")  # fmt: skip
    a.plot(t["time"], t["core_T"] - 273.15, color="tab:red", lw=1.8, label="temperature in the core")  # fmt: skip
    a.axhline(MOULD - 273.15, color="0.4", lw=0.8, ls=":")
    a.text(0.3, MOULD - 273.15 + 2.0, "mould", color="0.3", fontsize=9)
    a.set_xlabel("time (s)")
    a.set_ylabel("temperature (°C)", color="tab:red")
    a.set_xlim(0.0, 30.0)
    a.set_ylim(80.0, 230.0)
    b = a.twinx()
    b.plot(t["time"], t["skin_cure"], color="tab:blue", lw=1.2, ls="--", label="cure at the wall")  # fmt: skip
    b.plot(t["time"], t["core_cure"], color="tab:blue", lw=1.8, label="cure in the core")  # fmt: skip
    b.axhline(GEL, color="tab:blue", lw=0.8, ls=":")
    b.text(0.3, GEL + 0.02, "gel point", color="tab:blue", fontsize=9)
    b.set_ylabel("degree of cure", color="tab:blue")
    b.set_ylim(0.0, 1.05)
    lines = a.get_lines()[:2] + b.get_lines()[:2]
    a.legend(lines, [line.get_label() for line in lines], loc="lower right", fontsize=9)  # fmt: skip
    a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "cure.png"), dpi=130)
    plt.close(fig)


def curves(out, isothermal, insulated, rubber):
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
    t = table(os.path.join(isothermal, "probes.csv"))
    fine = np.linspace(0.0, t["time"][-1], 400)
    ax[0].plot(
        fine, logistic(fine), color="0.2", lw=1.0, label="exact (logistic curve)"
    )
    ax[0].plot(t["time"][::40], t["centre_cure"][::40], "o", ms=5, mfc="none", color="tab:blue", label="run")  # fmt: skip
    ax[0].set_title("constant 400 K: the cure speeds itself up", fontsize=10)
    ax[0].set_ylabel("degree of cure")
    t = table(os.path.join(insulated, "probes.csv"))
    ax[1].plot(t["time"], t["centre_cure"], color="tab:blue", lw=1.6, label="degree of cure")  # fmt: skip
    ax[1].set_xlim(0.0, 100.0)
    ax[1].set_title("insulated: 100 K from the heat of the cure", fontsize=10)
    b = ax[1].twinx()
    b.plot(t["time"], t["centre_T"], color="tab:red", lw=1.6, label="temperature")
    b.plot(t["time"][::150], START + RISE * t["centre_cure"][::150], "o", ms=5, mfc="none", color="0.2", label="start + ΔH/c_p · cure")  # fmt: skip
    b.set_ylabel("temperature (K)", color="tab:red")
    lines = ax[1].get_lines() + b.get_lines()
    ax[1].legend(lines, [line.get_label() for line in lines], loc="center right", fontsize=8)  # fmt: skip
    t = table(os.path.join(rubber, "probes.csv"))
    fine = np.linspace(0.0, t["time"][-1], 600)
    exact, wait = scorched(fine)
    ax[2].plot(fine, exact, color="0.2", lw=1.0, label="exact")
    ax[2].plot(t["time"][::25], t["centre_cure"][::25], "o", ms=5, mfc="none", color="tab:blue", label="run")  # fmt: skip
    ax[2].axvline(wait, color="tab:orange", lw=0.9, ls=":")
    ax[2].text(wait + 0.8, 0.02, f"induction time {wait:.1f} s", color="tab:orange", fontsize=9)  # fmt: skip
    ax[2].set_title("rubber at 440 K: it waits, then cures", fontsize=10)
    for a in ax:
        a.set_xlabel("time (s)")
        a.set_ylim(0.0, 1.05)
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=9)
    ax[2].legend(fontsize=9, loc="center right")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "cure_curves.png"), dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    curves(out, *sys.argv[2:5])
    mould(out, sys.argv[5])


if __name__ == "__main__":
    main()
