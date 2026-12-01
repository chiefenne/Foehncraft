"""Training-data export (D106): a study as a learning dataset.

    python examples/python/dataset_cavity_study.py [--root DIR] [--image PNG]

A study of the lid-driven cavity (session_cavity_teacher.toml) at three
Reynolds numbers on two meshes (24 x 24 and 48 x 48 cells, fidelity 0 and
1) is run, and `foehncraft.dataset.export_study` writes every finished
run as one HDF5 sample (cell centres and volumes, the fields, the face
graph and the boundary faces) and the manifest `dataset.json` with the
table `dataset.parquet` (`dataset.csv` without pyarrow): one row per run
with its parameters, fidelity, file and provenance. A learning code then
reads the samples with `foehncraft.dataset.read` (h5py), without knowing
the solver.

The figure shows the speed of the three fine samples, drawn from the
dataset files, and the face graph of a coarse sample near the lid: the
edges are the interior faces (owner to neighbour), the nodes the cell
centres coloured by pressure.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import foehncraft as fc
import numpy as np
from foehncraft.study import Study, grid

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples/cases/flow/session_cavity_teacher.toml"
RE = [100, 200, 400]
CELLS = [[24, 24, 1], [48, 48, 1]]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT / "output/dataset_cavity")
    ap.add_argument("--image", type=Path, help="write the figure (PNG)")
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()

    base = fc.Case.load(CASE)
    variants = [
        {**v, "output.vtkhdf": True, "solver.tolerance": 1e-6}
        for v in grid(
            {"fluid.viscosity": [1.0 / r for r in RE], "mesh.generate.cells": CELLS}
        )
    ]
    rows = Study(base, variants, a.root).run(jobs=a.jobs)
    print(f"{len(rows)} runs: " + ", ".join(f"{r['id']} {r['status']}" for r in rows))

    manifest = fc.dataset.export_study(
        a.root, fidelity=lambda row: CELLS.index(json.loads(row["mesh.generate.cells"]))
    )
    m = json.loads(manifest.read_text())
    print(f"manifest {manifest}: {len(m['runs'])} samples, licence {m['licence']}")
    for r in m["runs"]:
        print(
            f"  {r['file']}: fidelity {r['fidelity']}, {r['cells']} cells, "
            f"{r['interior_faces']} edges, viscosity {r['fluid.viscosity']}"
        )

    samples = {r["id"]: fc.dataset.read(manifest.parent / r["file"]) for r in m["runs"]}
    fine = [r for r in m["runs"] if r["fidelity"] == 1]
    coarse = next(r for r in m["runs"] if r["fidelity"] == 0)

    if a.image:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection

        fig, ax = plt.subplots(1, 4, figsize=(17, 4.3), constrained_layout=True)
        vmax = 1.0
        for k, r in enumerate(fine):
            s = samples[r["id"]]
            x, y = s["cells"]["x"], s["cells"]["y"]
            u = s["fields"]["velocity"]
            speed = np.hypot(u[:, 0], u[:, 1])
            n = math.isqrt(len(x))
            order = np.lexsort((np.round(x, 9), np.round(y, 9)))
            im = ax[k].imshow(
                speed[order].reshape(n, n),
                origin="lower",
                extent=(0, 1, 0, 1),
                cmap="turbo",
                vmin=0,
                vmax=vmax,
            )
            re = round(1.0 / float(r["fluid.viscosity"]))
            ax[k].set_title(f"sample {r['id']}: Re {re}, |u| (m/s)")
            ax[k].set_xlabel("x (m)")
        ax[0].set_ylabel("y (m)")
        fig.colorbar(im, ax=ax[:3], shrink=0.85, label="speed (m/s)")

        s = samples[coarse["id"]]
        x, y = s["cells"]["x"], s["cells"]["y"]
        g = s["graph"]
        seg = np.stack(
            [
                np.c_[x[g["owner"]], y[g["owner"]]],
                np.c_[x[g["neighbour"]], y[g["neighbour"]]],
            ],
            axis=1,
        )
        ax[3].add_collection(LineCollection(seg, colors="0.55", linewidths=0.6))
        p = s["fields"]["pressure"]
        lo, hi = np.percentile(p, [3, 97])
        sc = ax[3].scatter(x, y, c=p, s=14, cmap="coolwarm", vmin=lo, vmax=hi, zorder=3)
        ax[3].set_xlim(0.45, 1.0)
        ax[3].set_ylim(0.55, 1.0)
        ax[3].set_aspect("equal")
        ax[3].set_title(f"face graph of {coarse['id']} near the lid")
        ax[3].set_xlabel("x (m)")
        fig.colorbar(sc, ax=ax[3], shrink=0.85, label="pressure (Pa)")
        a.image.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(a.image, dpi=110)
        print(f"figure: {a.image}")


if __name__ == "__main__":
    main()
