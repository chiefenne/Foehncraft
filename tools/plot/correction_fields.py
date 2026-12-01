"""Figure of the model-correction fields (D104): the asymmetric diffuser of
examples/cases/flow/diffuser_sst.toml without and with the β field of
examples/cases/flow/diffuser_sst_corrected.toml.

    python3 -m tools.plot.correction_fields OUT.png [WORKDIR]

Runs both cases with vertical sample lines between the walls (as
tools/plot/diffuser_chart.py) and draws β, the turbulent viscosity ratio
of both runs and the speed of both, with the separation and reattachment
points of the lower wall from `result.json`. Needs the `foehn` executable
(FOEHN=target/release/foehn) and matplotlib, numpy.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FOEHN = os.environ.get("FOEHN", str(ROOT / "target/release/foehn"))
sys.path.insert(0, str(ROOT / "examples/meshes"))
from diffuser import y_low as ylow

from tools.plot.diffuser_chart import read, stations


def beta(x):
    return 1.0 - 0.3 * np.exp(-(((x - 10.0) / 6.0) ** 2))


def run(name: str, w: Path) -> tuple:
    text = (ROOT / f"examples/cases/flow/{name}.toml").read_text()
    text = text.replace('file = "../../meshes/diffuser_coarse.su2"', f'file = "{ROOT / "examples/meshes/diffuser_coarse.su2"}"')
    text = text.replace('table = "diffuser_inlet_profile.csv"', f'table = "{ROOT / "examples/cases/flow/diffuser_inlet_profile.csv"}"')
    text = text.replace("vtkhdf = true", "vtkhdf = false")
    lines = ", ".join(
        f'{{ name = "s{i}", from = [{x}, {ylow(x) + 0.004}, 0.5], to = [{x}, 0.996, 0.5], points = 70 }}'
        for i, x in enumerate(stations()))
    text = text.replace("wall_csv = true\n", f"wall_csv = true\nlines = [ {lines} ]\n", 1)
    case = w / f"{name}.toml"
    case.write_text(text)
    out = w / name
    subprocess.run([FOEHN, "flow", str(case), "--out", str(out)], check=True, stdout=subprocess.DEVNULL)
    xs, ys, sp, nt = [], [], [], []
    for i, _ in enumerate(stations()):
        for d in read(out / f"line_s{i}.csv"):
            xs.append(d["x"]); ys.append(d["y"])
            sp.append((d["u"] ** 2 + d["v"] ** 2) ** 0.5); nt.append(d["nu_t"] / 5e-5)
    res = json.loads((out / "result.json").read_text())
    cross = {}
    for s in [res, *res.get("solves", [])]:
        for c in s.get("wall_crossings", []) or []:
            # the position is the distance from x = 0 along x (the case's `from`)
            cross[c["kind"]] = c.get("position")
    return np.array(xs), np.array(ys), np.array(sp), np.array(nt), cross


def main(out: str, work: str = "/tmp/correction_fields") -> None:
    w = Path(work)
    w.mkdir(parents=True, exist_ok=True)
    base = run("diffuser_sst", w)
    corr = run("diffuser_sst_corrected", w)
    xs, ys = base[0], base[1]
    tri = mtri.Triangulation(xs, ys)
    cx, cy = xs[tri.triangles].mean(axis=1), ys[tri.triangles].mean(axis=1)
    tri.set_mask(cy < np.array([ylow(x) for x in cx]) - 1e-9)
    fig, axs = plt.subplots(5, 1, figsize=(10, 10.5), dpi=150)
    nmax = max(base[3].max(), corr[3].max())
    smax = max(base[2].max(), corr[2].max())
    panels = [
        (beta(xs), "β on P_k (correction field)", "viridis", 0.65, 1.0),
        (base[3], "ν_t / ν, SST", "magma", 0, nmax),
        (corr[3], "ν_t / ν, SST with β", "magma", 0, nmax),
        (base[2], "speed |u| / U_c, SST", "turbo", 0, smax),
        (corr[2], "speed |u| / U_c, SST with β", "turbo", 0, smax),
    ]
    for ax, (v, lab, cmap, lo, hi) in zip(axs, panels):
        t = ax.tricontourf(tri, v, levels=np.linspace(lo, hi, 41), cmap=cmap, extend="both")
        fig.colorbar(t, ax=ax, label=lab, pad=0.01, ticks=np.linspace(lo, hi, 5))
        ax.set_aspect("equal"); ax.set_ylabel("y / H"); ax.set_xlim(-5, 50)
    for ax, r in [(axs[3], base), (axs[4], corr)]:
        for k, m in [("separation", "v"), ("reattachment", "^")]:
            x = r[4].get(k)
            if x is not None:
                ax.plot([x], [ylow(x) + 0.15], m, color="white", ms=7, mec="black")
    axs[-1].set_xlabel("x / H")
    fig.tight_layout()
    fig.savefig(out)
    print("separation, reattachment (x/H): SST", base[4], "with β", corr[4])


if __name__ == "__main__":
    main(*sys.argv[1:])
