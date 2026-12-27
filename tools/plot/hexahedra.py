"""Read the hexahedra of a field file (VTKHDF) of a run: every cell once,
also from files in several parts, as they are written for large meshes and by
several ranks (the ghost cells of the parts are left out)."""
import h5py
import numpy as np


def hexahedra(path, field="velocity"):
    """Points, connectivity (eight nodes per cell) and a field of the cells."""
    with h5py.File(path) as f:
        root = f["VTKHDF"]
        g = root.get("internal", root)
        data = g["CellData"]
        points = g["NumberOfPoints"][:]
        counts = g["NumberOfCells"][:]
        # (the offsets of every part start at zero and have one entry more
        # than its cells)
        first = np.concatenate([[0], np.cumsum(counts + 1)])
        for k, n in enumerate(counts):
            if not (np.diff(g["Offsets"][first[k] : first[k] + n + 1]) == 8).all():
                raise ValueError(f"{path}: not only hexahedra")
        shift = np.repeat(np.concatenate([[0], np.cumsum(points)[:-1]]), counts)
        c = g["Connectivity"][:].reshape(-1, 8) + shift[:, None]
        own = data["vtkGhostType"][:] == 0 if "vtkGhostType" in data else np.ones(len(c), bool)
        return g["Points"][:], c[own], data[field][:][own]
