"""Structured hexahedral mesh of a stack of corrugated plates as a Gmsh file
(format 4.1, ASCII), for examples/cases/flow/cht_plate_stack.toml (D194,
stage MF-D).

    python3 examples/meshes/plate_stack.py OUT.msh [--flat] [--level L]

Lengths in mm (the case scales them by 0.001). CHANNELS channels of height B
lie one above the other, x along the flow. The plates between them, and the
two outer walls, are sine waves in phase, y = j B + a(x) sin(2 pi x/W) over
WAVES wave lengths W, with a straight inlet and outlet length L_END; a(x)
rises from 0 to A over the first quarter wave and falls likewise, so the
corrugation starts and ends without a kink. --flat sets A = 0.

The plates have no thickness and no cells: neighbouring channels share their
nodes, and the case gives the faces between them a thin wall. The channels
0, 2, 4, ... are the cell zone `warm`, the channels 1, 3, 5, ... `cold`.
One cell layer in z. The cells are clustered towards the plates (tanh).
Boundaries: warm_in (left), warm_out (right), cold_in (right), cold_out
(left), bottom, top, front and back (z). Level L halves every interval L times.

Needs only the Python standard library.
"""

import math
import sys

CHANNELS, B = 6, 3.0
A, W, WAVES, L_END = 2.0, 12.0, 6, 6.0
N_WAVE, N_END, N_J = 20, 8, 14
CLUSTER, DEPTH = 1.6, 1.0
LENGTH = 2 * L_END + WAVES * W


def plate(x: float, a: float) -> float:
    """The shift of a plate at x."""
    s = x - L_END
    if s <= 0.0 or s >= WAVES * W:
        return 0.0
    ramp = min(1.0, 4.0 * min(s, WAVES * W - s) / W)
    ramp *= ramp * (3.0 - 2.0 * ramp)
    return a * ramp * math.sin(2.0 * math.pi * s / W)


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    level = 0
    if "--level" in sys.argv:
        v = sys.argv[sys.argv.index("--level") + 1]
        args.remove(v)
        level = int(v)
    if len(args) != 1:
        sys.exit(__doc__)
    a = 0.0 if "--flat" in sys.argv else A
    k = 2 ** level
    n_end, n_wave, n_j = N_END * k, N_WAVE * WAVES * k, N_J * k
    xs = [L_END * i / n_end for i in range(n_end)]
    xs += [L_END + WAVES * W * i / n_wave for i in range(n_wave)]
    xs += [LENGTH - L_END + L_END * i / n_end for i in range(n_end + 1)]
    ys = []
    for c in range(CHANNELS):
        for j in range(n_j):
            t = math.tanh(CLUSTER * (2.0 * j / n_j - 1.0)) / math.tanh(CLUSTER)
            ys.append(B * (c + 0.5 * (1.0 + t)))
    ys.append(B * CHANNELS)
    ni, nj = len(xs), len(ys)

    def node(i: int, j: int, z: int) -> int:
        return 1 + i + ni * (j + nj * z)

    warm = lambda j: (j // n_j) % 2 == 0
    volumes = {
        "warm": [(i, j) for j in range(nj - 1) for i in range(ni - 1) if warm(j)],
        "cold": [(i, j) for j in range(nj - 1) for i in range(ni - 1) if not warm(j)],
    }
    side_faces = {
        "warm_in": [(0, j) for j in range(nj - 1) if warm(j)],
        "cold_out": [(0, j) for j in range(nj - 1) if not warm(j)],
        "warm_out": [(ni - 1, j) for j in range(nj - 1) if warm(j)],
        "cold_in": [(ni - 1, j) for j in range(nj - 1) if not warm(j)],
    }
    surfaces = {
        n: [(node(i, j, 0), node(i, j + 1, 0), node(i, j + 1, 1), node(i, j, 1)) for i, j in f]
        for n, f in side_faces.items()
    }
    for n, j in (("bottom", 0), ("top", nj - 1)):
        surfaces[n] = [(node(i, j, 0), node(i + 1, j, 0), node(i + 1, j, 1), node(i, j, 1))
                       for i in range(ni - 1)]
    for n, z in (("front", 0), ("back", 1)):
        surfaces[n] = [(node(i, j, z), node(i + 1, j, z), node(i + 1, j + 1, z), node(i, j + 1, z))
                       for j in range(nj - 1) for i in range(ni - 1)]

    box = f"0 {-A} 0 {LENGTH} {B * CHANNELS + A} {DEPTH}"
    out = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames",
           str(len(surfaces) + len(volumes))]
    out += [f'2 {t} "{n}"' for t, n in enumerate(surfaces, 1)]
    out += [f'3 {t} "{n}"' for t, n in enumerate(volumes, 1)]
    out += ["$EndPhysicalNames", "$Entities", f"0 0 {len(surfaces)} {len(volumes)}"]
    out += [f"{t} {box} 1 {t} 0" for t in range(1, len(surfaces) + 1)]
    out += [f"{t} {box} 1 {t} 0" for t in range(1, len(volumes) + 1)]
    nn = 2 * ni * nj
    out += ["$EndEntities", "$Nodes", f"1 {nn} 1 {nn}", f"3 1 0 {nn}"]
    out += [str(t) for t in range(1, nn + 1)]
    for z in (0.0, DEPTH):
        for y in ys:
            out += [f"{x:.6g} {y + plate(x, a):.6g} {z:g}" for x in xs]
    n_el = sum(map(len, surfaces.values())) + sum(map(len, volumes.values()))
    out += ["$EndNodes", "$Elements", f"{len(surfaces) + len(volumes)} {n_el} 1 {n_el}"]
    tag = 0
    for t, faces in enumerate(surfaces.values(), 1):
        out.append(f"2 {t} 3 {len(faces)}")
        for f in faces:
            tag += 1
            out.append(f"{tag} {f[0]} {f[1]} {f[2]} {f[3]}")
    for t, cells in enumerate(volumes.values(), 1):
        out.append(f"3 {t} 5 {len(cells)}")
        for i, j in cells:
            tag += 1
            c = [node(i, j, z) for z in (0, 1)]
            q = [c[z] + d for z in (0, 1) for d in (0, 1, ni + 1, ni)]
            out.append(f"{tag} " + " ".join(map(str, q)))
    out += ["$EndElements", ""]
    with open(args[0], "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out))
    print(f"{args[0]}: {(ni - 1) * (nj - 1)} cells")


if __name__ == "__main__":
    main()
