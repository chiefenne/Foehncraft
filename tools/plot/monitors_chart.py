"""The user monitors of the Taylor-Couette example (gallery 402) as a chart,
drawn from `monitors.csv` alone: the labels and units come from the TOML
header of the file (CSV header version 2, D425), as a log viewer reads them.

Left: the torque of the fluid on the inner and the outer cylinder over the
outer iterations, with the exact torque 4 pi mu omega R1^2 R2^2 / (R2^2 -
R1^2) times the depth. Right: the relative difference to it, on a log axis.

    pip install matplotlib numpy
    target/release/foehn flow examples/cases/flow/monitors_taylor_couette.toml --out output/monitors_tc
    python3 -m tools.plot.monitors_chart output/monitors_tc docs/figures/gallery/monitors_taylor_couette.png
"""

import math
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(path: Path):
    """The TOML header, the column names and the rows of a table."""
    text = path.read_text(encoding="utf-8")
    comments = [
        line[2:] if line.startswith("# ") else line[1:]
        for line in text.splitlines()
        if line.startswith("#")
    ]
    header = tomllib.loads("\n".join(comments))
    rows = [line for line in text.splitlines() if not line.startswith("#")]
    names = rows[0].split(",")
    data = np.array([[float(v) for v in r.split(",")] for r in rows[1:]])
    return header, names, data


def main(run: str, out: str) -> None:
    header, names, data = read(Path(run) / "monitors.csv")
    cols = header["columns"]
    if "torque_inner" not in names:
        sys.exit(f"no column torque_inner in monitors.csv; columns: {', '.join(names)}")
    it = data[:, names.index(header["index"])]
    mu, omega, r1, r2, depth = 5e-4, 10.0, 0.05, 0.10, 0.01
    exact = 4 * math.pi * mu * omega * r1**2 * r2**2 / (r2**2 - r1**2) * depth
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), dpi=100)
    for name, sign, colour in (
        ("torque_inner", -1, "#d1495b"),
        ("torque_outer", 1, "#00798c"),
    ):
        c = cols[name]
        v = sign * data[:, names.index(name)]
        label = f"{'−' if sign < 0 else ''}{c['label']}"
        a.plot(it, v, color=colour, lw=2, label=label)
        b.semilogy(it, np.abs(v - exact) / exact, color=colour, lw=2, label=name)
    a.axhline(exact, color="#30343f", ls="--", lw=1.2, label="exact")
    unit = cols["torque_inner"]["unit"]
    a.set_xlabel(f"{cols[header['index']]['label']}")
    a.set_ylabel(f"torque [{unit}]")
    a.set_ylim(0, 2.5 * exact)
    a.legend(fontsize=8, loc="upper right")
    a.set_title("monitors.csv: torque on the cylinders")
    b.set_xlabel(f"{cols[header['index']]['label']}")
    b.set_ylabel("|T − T_exact| / T_exact")
    b.set_title("difference to the exact torque")
    b.legend(fontsize=8)
    for ax in (a, b):
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out)
    print(f"wrote {out}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
