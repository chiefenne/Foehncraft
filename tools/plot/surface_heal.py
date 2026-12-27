"""A dirty STL body before and after `mesh.heal` (gallery
`docs/gallery/immersed.md`): what the solver takes as solid on a slice.

    pip install matplotlib numpy
    cargo run --release -p foehncraft-mesh --example surface_slice -- output/surface
    echo '{"input": "output/surface/body.stl", "output": "output/healed.stl", "all": true}' \\
      | target/release/foehn call mesh.heal --input -
    cargo run --release -p foehncraft-mesh --example surface_slice -- output/healed output/healed.stl
    python3 -m tools.plot.surface_heal output/surface output/healed docs/figures/gallery/immersed_surface_heal.png
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

from tools.plot.colormaps import RAINBOW, UNIFORM


def main(before, after, png):
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.6), constrained_layout=True)
    images = [None, None]
    for row, (run, when) in enumerate(((before, "as given"), (after, "after mesh.heal"))):
        d = np.loadtxt(os.path.join(run, "slice.csv"), delimiter=",", skiprows=1)
        tr = np.loadtxt(os.path.join(run, "trace.csv"), delimiter=",", skiprows=1)
        with open(os.path.join(run, "summary.json")) as summary:
            n = json.load(summary)["triangles"]
        xs, zs = np.unique(d[:, 0]), np.unique(d[:, 1])
        shape = (len(zs), len(xs))
        w, phi = d[:, 2].reshape(shape), d[:, 4].reshape(shape)
        ext = (xs[0], xs[-1], zs[0], zs[-1])
        segs, flipped = tr[:, :4].reshape(-1, 2, 2), tr[:, 4] > 0
        for col, ax in enumerate(axes[row]):
            if col == 0:
                images[0] = ax.imshow(w, origin="lower", extent=ext, cmap=RAINBOW, vmin=-0.1, vmax=2.1)
                ax.contour(xs, zs, w, levels=[0.5], colors="w", linewidths=1.0, linestyles="--")
                ax.set_title(f"winding number, {when} ({n} triangles)")
            else:
                images[1] = ax.imshow(phi, origin="lower", extent=ext, cmap=UNIFORM, vmin=-1.1, vmax=1.1)
                ax.contour(xs, zs, phi, levels=np.arange(-1.0, 1.01, 0.1), colors="k", linewidths=0.4)
                ax.set_title(f"signed distance, {when}")
            line = "k" if col == 0 else "w"
            ax.add_collection(LineCollection(segs[~flipped], colors=line, linewidths=1.1))
            ax.add_collection(LineCollection(segs[flipped], colors="#ff2fd0", linewidths=2.0))
            ax.set_xlim(ext[0], ext[1])
            ax.set_ylim(ext[2], ext[3])
            ax.set_aspect("equal")
            ax.set_xlabel("x (m)")
            ax.set_ylabel("z (m)")
    fig.colorbar(images[0], ax=axes[:, 0], shrink=0.6, location="bottom", label="generalised winding number")
    fig.colorbar(images[1], ax=axes[:, 1], shrink=0.6, location="bottom", label="signed distance φ (m), < 0 inside")
    fig.savefig(png, dpi=110)
    print("wrote", png)


if __name__ == "__main__":
    main(*sys.argv[1:4])
