"""The diamond airfoil at Mach 2 in a far-field box against the exact
shock-expansion solution (step 33, stage AS10a).

diamond_airfoil_fields.png: the Mach number of the whole box, with the
exact places of the shocks and of the edges of the fans.

    pip install matplotlib h5py numpy
    python3 -m tools.plot.diamond_airfoil OUT_DIR RUN

with the output directory of

    target/release/foehn flow examples/cases/flow/diamond_airfoil_mach2.toml --out RUN

`python3 -m tools.plot.diamond_airfoil --forces RUN` prints the pressure
on the four faces, the lift and the wave drag against the exact ones (no
package needed). Each face is a flat plate behind one oblique shock (the
front) or behind that shock and one fan (the back): the exact pressure is
uniform on it (Ackeret's method; Anderson, Modern Compressible Flow,
section 4.15).
"""

import csv
import math
import os
import sys
import tomllib

from tools.plot import wedge_exact as exact

#: the largest thickness over the chord (examples/meshes/diamond_airfoil.py)
THICKNESS = 0.1

FACES = ("upper front", "upper back", "lower front", "lower back")


def setup(run):
    """(Mach number, incidence, gamma, pressure) of the stream of a run."""
    with open(os.path.join(run, "case.resolved.toml"), "rb") as f:
        case = tomllib.load(f)
    gas = case["materials"]["gas"]
    r = exact.R_UNIVERSAL / gas["molar_mass"]
    g = gas["specific_heat"] / (gas["specific_heat"] - r)
    far = case["boundary"]["far_left"]
    constants = case.get("constants", {})
    alpha, speed = constants["incidence"], constants["speed"]
    return speed / math.sqrt(g * r * far["temperature"]), alpha, g, case["fluid"]["operating_pressure"]


def solution(mach, alpha, g):
    """Of each face: (p/p_inf, Mach number), and the angles of the waves (rad, from the x axis)."""
    delta = math.atan(THICKNESS)
    faces, waves = {}, []
    for side, sign in (("upper", 1.0), ("lower", -1.0)):
        turn = delta - sign * alpha
        beta, p, _, m = exact.oblique_shock(mach, turn, g)
        faces[f"{side} front"] = (p, m)
        waves.append((0.0, 0.0, alpha + sign * beta))
        m2, fan, _ = exact.expansion(m, 2.0 * delta, g)
        faces[f"{side} back"] = (p * fan, m2)
        for mach_at, flow in ((m, sign * delta), (m2, -sign * delta)):
            waves.append((0.5, sign * 0.5 * THICKNESS, flow + sign * math.asin(1.0 / mach_at)))
    return faces, waves


def coefficients(pressures, mach, alpha, g):
    """(lift, drag) coefficients of the four uniform face pressures (over that of the stream)."""
    slope = THICKNESS
    q = 0.5 * g * mach * mach
    pu, qu, pl, ql = (pressures[f] for f in FACES)
    normal = 0.5 * (pl + ql - pu - qu) / q
    axial = 0.5 * slope * (pu + pl - qu - ql) / q
    return (
        normal * math.cos(alpha) - axial * math.sin(alpha),
        normal * math.sin(alpha) + axial * math.cos(alpha),
    )


def computed(run):
    """The mean pressure of each face over that of the stream (all cells of a face are equal along the chord)."""
    _, _, _, p_op = setup(run)
    faces = {}
    for side in ("upper", "lower"):
        with open(os.path.join(run, f"wall_airfoil_{side}.csv"), encoding="utf-8") as f:
            rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
        for part, inside in (("front", lambda x: x < 0.5), ("back", lambda x: x > 0.5)):
            p = [float(q["p"]) for q in rows if inside(float(q["x"]))]
            faces[f"{side} {part}"] = 1.0 + sum(p) / len(p) / p_op
    return faces


def compare(run):
    """The faces, the lift and the drag of a run and the exact ones."""
    mach, alpha, g, _ = setup(run)
    faces, _ = solution(mach, alpha, g)
    exact_p = {f: p for f, (p, _) in faces.items()}
    p = computed(run)
    return {
        "faces": {f: (p[f], exact_p[f]) for f in FACES},
        "computed": coefficients(p, mach, alpha, g),
        "exact": coefficients(exact_p, mach, alpha, g),
    }


def describe(run):
    c = compare(run)
    faces = ", ".join(f"{f} {p:.4f} ({e:.4f})" for f, (p, e) in c["faces"].items())
    (cl, cd), (el, ed) = c["computed"], c["exact"]
    return (
        f"p/p_inf (exact): {faces}; lift {cl:.4f} against {el:.4f} ({100 * (cl / el - 1):+.1f} %), "
        f"drag {cd:.5f} against {ed:.5f} ({100 * (cd / ed - 1):+.1f} %)"
    )


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--forces":
        print(describe(sys.argv[2]))
        return
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    from tools.plot.colormaps import RAINBOW
    from tools.plot.turbulence_fields import read

    out, run = sys.argv[1:]
    path = os.path.join(run, "fields.vtkhdf")
    quads, _, data = read(path)
    if "mach" not in data:
        sys.exit(f"{path} has no field 'mach'; it has: {', '.join(sorted(data))}")
    mach, alpha, g, _ = setup(run)
    _, waves = solution(mach, alpha, g)
    fig, ax = plt.subplots(figsize=(9.6, 7.6), constrained_layout=True)
    pc = PolyCollection(quads, array=data["mach"], cmap=RAINBOW, edgecolors="face", linewidths=0.3, antialiased=False)
    pc.set_clim(1.7, 2.35)
    ax.add_collection(pc)
    for x, y, angle in waves:
        ax.plot([x, x + 4.0 * math.cos(angle)], [y, y + 4.0 * math.sin(angle)], "k--", linewidth=0.8)
    ax.set_xlim(-1.0, 2.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect("equal")
    ax.set_xlabel("x/c")
    ax.set_ylabel("y/c")
    ax.set_title("Mach 2, incidence 3°: one far field on all four sides (dashed: exact shocks and fan edges)", fontsize=10)
    fig.colorbar(pc, ax=ax, label="Mach number", shrink=0.85, pad=0.01)
    path = os.path.join(out, "diamond_airfoil_fields.png")
    fig.savefig(path, dpi=140)
    print(path)


if __name__ == "__main__":
    main()
