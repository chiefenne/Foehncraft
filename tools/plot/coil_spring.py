"""The coil spring of the relief plate from beam elements (relief valve plan,
stage RV9): the wire at four deflections and the force over the deflection.

    pip install matplotlib numpy pillow
    target/release/foehn call structure.coilcurve --input examples/cases/tools/relief_valve_coil.json
    python3 -m tools.plot.coil_spring output/relief_valve_coil docs/figures/gallery

The first argument is the output folder of `structure.coilcurve`, the second
where the pictures go: relief_valve_coil_shapes.png (the wire, coloured by
how far it has moved), relief_valve_coil_curve.png (the force against the
closed law of a conical spring, the coils on the base) and
relief_valve_coil.gif (one stroke from the seat to the stop and back).
"""

import json
import os
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.gridspec import GridSpec
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

BLUE, RED, GREY = "#1f5fa8", "#c0392b", "#8a8a8a"
CASE = os.path.join(os.path.dirname(__file__), "..", "..", "examples", "cases", "structure", "relief_valve_coil.toml")


def load(run):
    with open(os.path.join(run, "spring_shapes.json")) as f:
        s = json.load(f)
    with open(os.path.join(run, "result.json")) as f:
        r = json.load(f)
    return s, r


def shape_at(s, x):
    """The nodes of the wire at a deflection, linear between two shapes."""
    d = np.asarray(s["deflections"])
    k = int(np.clip(np.searchsorted(d, x), 1, len(d) - 1))
    w = (x - d[k - 1]) / (d[k] - d[k - 1])
    return (1.0 - w) * np.asarray(s["shapes"][k - 1]) + w * np.asarray(s["shapes"][k])


def tube(points, radius, sides=14):
    """Quadrilaterals of a tube about a line, and the normals of its faces."""
    t = np.gradient(points, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    up = np.array([0.0, 0.0, 1.0])
    a = np.cross(t, up)
    a /= np.linalg.norm(a, axis=1)[:, None]
    b = np.cross(a, t)
    phi = np.linspace(0.0, 2.0 * np.pi, sides, endpoint=False)
    n = np.cos(phi)[None, :, None] * a[:, None, :] + np.sin(phi)[None, :, None] * b[:, None, :]
    ring = points[:, None, :] + radius * n
    after, up_, both = np.roll(ring, -1, axis=1), ring[1:], np.roll(ring, -1, axis=1)[1:]
    quads = np.stack([ring[:-1], after[:-1], both, up_], axis=2).reshape(-1, 4, 3)
    normal = (n[:-1] + np.roll(n, -1, axis=1)[:-1]).reshape(-1, 3)
    return quads, normal / np.linalg.norm(normal, axis=1)[:, None], np.repeat(np.arange(len(points) - 1), sides)


def disc(z, r, thick, n=60):
    """The faces of a round plate from z to z + thick."""
    # (four corners each: matplotlib pads shorter faces with unset numbers)
    p = np.linspace(0.0, 2.0 * np.pi, n)
    ring = np.c_[r * np.cos(p), r * np.sin(p)]
    faces = []
    for a, b in zip(ring[:-1], ring[1:]):
        faces += [[[0.0, 0.0, h], [*a, h], [*b, h], [*b, h]] for h in (z, z + thick)]
        faces.append([[*a, z], [*b, z], [*b, z + thick], [*a, z + thick]])
    return np.array(faces)


def draw(ax, s, x, norm, cmap="turbo"):
    """The wire at deflection `x` between its base and the plate."""
    free, now, r = np.asarray(s["shapes"][0]), shape_at(s, x), s["half_height"]
    quads, normal, seg = tube(now, r)
    moved = np.linalg.norm(now - free, axis=1)
    light = np.array([-0.45, -0.65, 0.62])
    shade = 0.45 + 0.55 * np.clip(normal @ light, 0.0, 1.0)
    colour = plt.get_cmap(cmap)(norm(1e3 * 0.5 * (moved[seg] + moved[seg + 1])))
    colour[:, :3] *= shade[:, None]
    top = free[-1, 2] - x
    ax.set_proj_type("persp", focal_length=0.6)
    base = Poly3DCollection(disc(-r - 0.012, 0.19, 0.012), facecolor="#b9bec4", edgecolor="#b9bec4", linewidth=0.3, zorder=1)
    wire = Poly3DCollection(quads, facecolors=colour, edgecolors=colour, linewidths=0.2, zorder=2)
    plate = Poly3DCollection(disc(top + r, 0.10, 0.012), facecolor="#59616b", edgecolor="#59616b", linewidth=0.3, zorder=3)
    for c in (base, wire, plate):
        ax.add_collection3d(c)
    ax.computed_zorder = False
    ax.set(xlim=(-0.17, 0.17), ylim=(-0.17, 0.17), zlim=(-0.03, 0.45))
    ax.set_box_aspect((0.34, 0.34, 0.48), zoom=1.12)
    ax.view_init(elev=14, azim=-62)
    ax.set_axis_off()


def turns():
    with open(CASE, "rb") as f:
        return tomllib.load(f)["beams"][0]["helix"]["turns"]


def closed_law(x):
    """The conical spring of the text books at the deflections `x`: every
    piece of wire closes when its own share of the free length is used up."""
    with open(CASE, "rb") as f:
        c = tomllib.load(f)
    m, b = c["materials"]["spring_steel"], c["beams"][0]
    g, d = m["young"] / (2.0 * (1.0 + m["poisson"])), c["sections"]["wire"]["diameter"]
    h = b["helix"]
    u = (np.arange(4000) + 0.5) / 4000
    dia = h["diameter"] + (h["end_diameter"] - h["diameter"]) * u
    soft = 8.0 * dia**3 / (g * d**4) * h["turns"] / len(u)
    gap = (b["to"][2] - b["from"][2]) / len(u)
    f = np.linspace(0.0, 2.0e4, 4001)
    path = np.array([np.minimum(v * soft, gap).sum() for v in f])
    return np.interp(x, path, f)


def shapes_picture(s, r, out):
    at = [0.0, s["installed"], s["installed"] + 0.05, s["installed"] + 0.10]
    label = ["free length", "installed, plate on its seat", "plate lift 50 mm", "plate lift 100 mm, at the stop"]
    p = np.asarray([q[:2] for q in r["points"]])
    norm = Normalize(0.0, 1e3 * at[-1])
    fig = plt.figure(figsize=(12.0, 5.6))
    grid = GridSpec(2, 4, height_ratios=[1.0, 0.045], left=0.01, right=0.99, top=0.9, bottom=0.13, wspace=0.0, hspace=0.02)
    for k, (x, text) in enumerate(zip(at, label)):
        ax = fig.add_subplot(grid[0, k], projection="3d")
        draw(ax, s, x, norm)
        ax.set_title(f"{text}\n{np.interp(x, p[:, 0], p[:, 1]) / 1e3:.1f} kN", fontsize=10, y=1.0)
    bar = fig.add_axes([0.3, 0.1, 0.4, 0.025])
    fig.colorbar(plt.cm.ScalarMappable(norm, "turbo"), cax=bar, orientation="horizontal", label="displacement of the wire (mm)")
    path = os.path.join(out, "relief_valve_coil_shapes.png")
    fig.savefig(path, dpi=130, bbox_inches="tight", pad_inches=0.1)
    plt.close(fig)
    print(path)


def curve_picture(s, r, out):
    p = np.asarray([q[:2] for q in r["points"]])
    landed = np.asarray([q[2][0] for q in r["points"]]) / (len(s["shapes"][0]) - 1) * turns()
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.6, 6.2), sharex=True, height_ratios=[2.4, 1.0], constrained_layout=True)
    x = p[:, 0] * 1e3
    a.axvspan(1e3 * s["installed"], 1e3 * s["installed"] + 100.0, color="#e9eef5", label="stroke of the plate")
    a.plot(x, r["stiffness"] * p[:, 0] / 1e3, color=GREY, lw=1.2, ls="--", label=f"all coils free, {r['stiffness'] / 1e3:.2f} kN/m")
    a.plot(x, closed_law(p[:, 0]) / 1e3, color=RED, lw=1.4, label="closed law of a conical spring")
    a.plot(x, p[:, 1] / 1e3, color=BLUE, lw=0, marker="o", ms=3.5, label="beam elements")
    a.set_ylabel("force (kN)")
    a.legend(fontsize=9, loc="upper left")
    b.step(x, landed, color=BLUE, lw=1.4, where="post")
    b.axvspan(1e3 * s["installed"], 1e3 * s["installed"] + 100.0, color="#e9eef5")
    b.set_ylabel("turns on the base")
    b.set_xlabel("deflection from the free length (mm)")
    path = os.path.join(out, "relief_valve_coil_curve.png")
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print(path)
    away = p[1:, 1] / closed_law(p[1:, 0]) - 1.0
    print(f"beam elements against the closed law: {away.min():+.1%} to {away.max():+.1%}")


def animation(s, r, out):
    from PIL import Image

    p = np.asarray([q[:2] for q in r["points"]])
    norm = Normalize(0.0, 1e3 * (s["installed"] + 0.10))
    frames = []
    for lift in 0.05 * (1.0 - np.cos(np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False))):
        fig = plt.figure(figsize=(4.4, 4.8), dpi=90)
        ax = fig.add_axes([0.0, 0.0, 1.0, 0.92], projection="3d")
        x = s["installed"] + lift
        draw(ax, s, x, norm)
        fig.suptitle(f"lift {1e3 * lift:5.1f} mm, {np.interp(x, p[:, 0], p[:, 1]) / 1e3:.2f} kN", fontsize=11)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3]))
        plt.close(fig)
    path = os.path.join(out, "relief_valve_coil.gif")
    frames[0].save(path, save_all=True, append_images=frames[1:], duration=70, loop=0)
    print(path)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    run, out = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    s, r = load(run)
    shapes_picture(s, r, out)
    curve_picture(s, r, out)
    animation(s, r, out)


if __name__ == "__main__":
    main()
