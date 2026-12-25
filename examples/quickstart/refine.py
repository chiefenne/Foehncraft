"""Reads a finished run of the quick start, finds where the mesh should be
finer and writes the settings for the next mesh (docs/quickstart.md).

    pip install numpy scipy h5py
    python3 refine.py run_coarse mesh_coarse.json mesh_p.json --by pressure-gradient
    python3 refine.py run_coarse mesh_coarse.json mesh_ti.json --by turbulence-intensity

The pipe is divided into cubes. The cubes where the quantity is largest,
together --share of the volume, are joined into boxes, and each box becomes
a source of KoflCraft's size field that asks for cells of --size. Outside
the boxes the mesh keeps the sizes of the settings it started from. The
stretches next to the inlets and the outlet (--clear) are left out.

pressure-gradient      the size of the gradient of the pressure (Pa/m)
turbulence-intensity   u'/U with u' = sqrt(2 k / 3) and U the mean speed at
                       the outlet, one number for the whole pipe: with the
                       speed of each cell, every slow cell would count as
                       turbulent
"""
import argparse
import json

import h5py
import numpy as np
from scipy.spatial import cKDTree


def read(run):
    """Centres of the cells (m), their fields, the mean speed at the outlet and
    the distance of each cell from the nearest opening (m)."""
    names = ("pressure", "k", "speed", "temperature")
    with h5py.File(f"{run}/fields.vtkhdf") as f:
        grid = f["VTKHDF/internal"]
        # a larger mesh is written in several parts, one behind the other,
        # each with copies of the cells beside it
        centres, point, corner, start = [], 0, 0, 0
        for cells, points, corners in zip(*(grid[n][:] for n in (
                "NumberOfCells", "NumberOfPoints", "NumberOfConnectivityIds"))):
            offsets = grid["Offsets"][start:start + cells + 1]
            at = grid["Points"][point:point + points][grid["Connectivity"][corner:corner + corners]]
            centres.append(np.add.reduceat(at, offsets[:-1]) / np.diff(offsets)[:, None])
            point, corner, start = point + points, corner + corners, start + cells + 1
        own = grid["CellData/vtkGhostType"][:] == 0
        order = np.argsort(grid["CellData/GlobalCellIds"][:][own])
        centres = np.concatenate(centres)[own][order]
        data = {name: grid["CellData"][name][:][own][order] for name in names}
        outlet = data["speed"][f["VTKHDF/outlet/CellData/OwnerCell"][:]].mean()
        openings = np.concatenate([f[f"VTKHDF/{name}/Points"][:] for name in ("inlet_cold", "inlet_hot", "outlet")])
    return centres, data, outlet, cKDTree(openings).query(centres)[0]


def gradient(centres, values, neighbours=14):
    """The size of the gradient, by least squares over the nearest cells."""
    _, near = cKDTree(centres).query(centres, neighbours + 1)
    d = centres[near[:, 1:]] - centres[:, None]
    dv = values[near[:, 1:]] - values[:, None]
    w = 1 / np.einsum("cni,cni->cn", d, d)
    matrix = np.einsum("cn,cni,cnj->cij", w, d, d)
    right = np.einsum("cn,cni,cn->ci", w, d, dv)
    return np.linalg.norm(np.linalg.solve(matrix, right[..., None])[..., 0], axis=1)


def boxes(cubes):
    """Joins marked cubes into boxes: as long as possible in y, then in x, then in z."""
    left, found = set(map(tuple, cubes)), []
    while left:
        low = min(left)
        high = list(low)
        for axis in (1, 0, 2):
            while True:
                span = [range(a, b + 1) for a, b in zip(low, high)]
                span[axis] = [high[axis] + 1]
                layer = {(x, y, z) for x in span[0] for y in span[1] for z in span[2]}
                if not layer <= left:
                    break
                high[axis] += 1
        left -= {(x, y, z) for x in range(low[0], high[0] + 1)
                 for y in range(low[1], high[1] + 1) for z in range(low[2], high[2] + 1)}
        found.append((np.array(low), np.array(high) + 1))
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run", help="folder of the finished run")
    parser.add_argument("settings", help="mesh settings to start from")
    parser.add_argument("output", help="mesh settings to write")
    parser.add_argument("--by", required=True, choices=["pressure-gradient", "turbulence-intensity"])
    parser.add_argument("--share", type=float, default=0.1, help="share of the volume to refine (0.1)")
    parser.add_argument("--size", type=float, default=1.4, help="cell size there, in mm (1.4)")
    parser.add_argument("--cube", type=float, default=5.0, help="edge of the cubes, in mm (5)")
    parser.add_argument("--clear", type=float, default=25.0, help="leave out what is closer to an opening, in mm (25)")
    args = parser.parse_args()
    if not 0 < args.share < 1:
        parser.error("--share must lie between 0 and 1")

    centres, data, outlet, distance = read(args.run)
    if args.by == "pressure-gradient":
        value, unit = gradient(centres, data["pressure"]), "Pa/m"
    else:
        value, unit = 100 * np.sqrt(2 * data["k"] / 3) / outlet, "%"

    # the pressure given at an opening bends the flow there, which is no
    # reason to refine
    value[distance * 1000 < args.clear] = 0

    # one value per cube: the largest of the cells in it
    cube = np.floor(centres * 1000 / args.cube).astype(int)  # the mesh settings are in mm
    ids, where = np.unique(cube, axis=0, return_inverse=True)
    top = np.full(len(ids), -np.inf)
    np.maximum.at(top, where.ravel(), value)
    marked = np.argsort(-top, kind="stable")[: max(1, round(args.share * len(ids)))]
    found = boxes(ids[marked])

    with open(args.settings) as f:
        settings = json.load(f)
    size = settings.setdefault("size", {})
    size["min"] = min(size.get("min", args.size), args.size)
    size["sources"] = size.get("sources", []) + [
        {"kind": "region", "name": f"refine_{i + 1}", "size": args.size,
         "shape": {"type": "box", "min": (low * args.cube).tolist(), "max": (high * args.cube).tolist()}}
        for i, (low, high) in enumerate(found)]
    with open(args.output, "w") as f:
        json.dump(settings, f, indent=1)
    print(f"{args.by} from {top[marked].min():.3g} {unit} up (largest {value.max():.3g} {unit}): "
          f"{len(marked)} of {len(ids)} cubes, {len(found)} boxes with cells of {args.size:g} mm, wrote {args.output}")


if __name__ == "__main__":
    main()
