"""Field pictures of the LES checks (step 37): a plane of cells of a
structured hex mesh from fields.vtkhdf, one panel per field.

    from les_fields import plane_figure
    plane_figure("fields.vtkhdf", [("vorticity_magnitude", "|ω|", "magma")], axis=2, at=3.14, path="out.png")

Needs h5py and matplotlib.
"""

import numpy as np


def read_cells(path, names):
    import h5py

    with h5py.File(path, "r") as f:
        g = f["VTKHDF"]["internal"] if "internal" in f["VTKHDF"] else f["VTKHDF"]
        points = g["Points"][()]
        conn = g["Connectivity"][()]
        offsets = g["Offsets"][()]
        n = len(offsets) - 1
        sizes = np.diff(offsets)
        if np.all(sizes == sizes[0]):
            centroids = points[conn.reshape(n, sizes[0])].mean(axis=1)
        else:
            centroids = np.array([points[conn[offsets[i]:offsets[i + 1]]].mean(axis=0) for i in range(n)])
        data = {k: g["CellData"][k][()] for k in names}
    return centroids, data


def plane(centroids, values, axis, at):
    """The cells nearest to the plane coordinate `at` along `axis`, as a
    2D array over the two other axes (structured meshes)."""
    c = centroids[:, axis]
    level = np.unique(np.round(c, 9))
    pick = level[np.argmin(np.abs(level - at))]
    mask = np.abs(c - pick) < 1e-8 * max(1.0, abs(pick))
    others = [d for d in range(3) if d != axis]
    a = np.round(centroids[mask][:, others[0]], 9)
    b = np.round(centroids[mask][:, others[1]], 9)
    ua, ub = np.unique(a), np.unique(b)
    grid = np.full((len(ub), len(ua)), np.nan)
    grid[np.searchsorted(ub, b), np.searchsorted(ua, a)] = values[mask]
    return ua, ub, grid, pick


def plane_figure(path, fields, axis, at, out, title, labels=("x", "y"), size=(12, 4.2), log=()):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    centroids, data = read_cells(path, [f[0] for f in fields])
    fig, axes = plt.subplots(1, len(fields), figsize=size, dpi=160)
    axes = np.atleast_1d(axes)
    for ax, (name, label, cmap) in zip(axes, fields):
        ua, ub, grid, pick = plane(centroids, data[name], axis, at)
        if name in log:
            v = grid[np.isfinite(grid) & (grid > 0)]
            norm = LogNorm(vmin=max(v.min(), v.max() * 1e-4), vmax=v.max())
            im = ax.pcolormesh(ua, ub, np.where(grid > 0, grid, np.nan), cmap=cmap, norm=norm, shading="nearest")
        else:
            im = ax.pcolormesh(ua, ub, grid, cmap=cmap, shading="nearest")
        ax.set_aspect("equal")
        ax.set_xlabel(labels[0])
        ax.set_ylabel(labels[1])
        ax.set_title(label, fontsize=10)
        fig.colorbar(im, ax=ax, shrink=0.8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
