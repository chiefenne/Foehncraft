"""The burning gas and the pressure wave of a reduced frame (see fields.py)
on a regular grid of 2 cm, for the volume the renderer draws. NumPy only, so
that it also runs in the Python of the renderer.

The grid has the axes of the picture: X along the container (the x of the
case), Y across it (the -z of the case, both halves of the mirror plane) and
Z up (the y of the case). Everything drawn comes from the fields:

    temperature  K, the temperature of the gas
    glow         the light of the hot gas: the root of its density times the
                 square of its temperature above 1300 K (1 at 2400 K), so
                 burnt gas at 1 bar glows weakly and the dense gas behind a
                 detonation front brightly
    front        the flame front: the change of the temperature from cell to cell
    shock        the pressure wave: the relative change of the pressure from
                 cell to cell
"""

import numpy as np

H = 0.02                        # m, the voxel
DX = 0.04                       # m, the cell of the case
TOP = 4.0                       # m, the height the grid covers
SHAPE = (300, 120, int(round(TOP / H)))
ORIGIN = (0.5 * H, -1.2 + 0.5 * H, 0.5 * H)    # centre of voxel (0, 0, 0)
RHO_0 = 1.17                    # kg/m3, the unburnt gas
T_GLOW = 1300.0                 # K, gas colder than this gives no light

# the solids of hydrogen_container_3d.toml (x0, x1, height, half gap), the
# vent (x0, x1, half width) and the plate (x0, x1, half width, bottom, top)
STACKS = ((1.0, 1.6, 1.52, 0.16), (2.2, 2.8, 1.12, 0.0), (3.4, 4.0, 1.72, 0.0), (4.6, 5.2, 1.32, 0.24))
VENT = (2.52, 3.48, 0.48)
PLATE = (2.32, 3.68, 0.68, 2.52, 2.56)
ROOF = (2.4, 2.5)


def neighbours(a, axis):
    """|a[i+1] - a[i-1]| / 2 along an axis, one-sided at the ends and next to
    solid cells (NaN), zero where a cell has no neighbour."""
    up = np.roll(a, -1, axis)
    down = np.roll(a, 1, axis)
    edge = [slice(None)] * 3
    edge[axis] = -1
    up[tuple(edge)] = np.nan
    edge[axis] = 0
    down[tuple(edge)] = np.nan
    both = np.abs(up - down) / 2.0
    one = np.where(np.isnan(up), np.abs(a - down), np.abs(up - a))
    return np.nan_to_num(np.where(np.isnan(both), one, both))


def cell_fields(frame):
    """The four drawn fields on the cells of the case (NaN in solids)."""
    t, p, rho = frame["temperature"], frame["pressure"], frame["density"]
    hot = np.clip((t - T_GLOW) / (2400.0 - T_GLOW), 0.0, None)
    glow = np.sqrt(np.clip(rho, 0.0, None) / RHO_0) * hot ** 2
    dt = np.sqrt(sum(neighbours(t, a) ** 2 for a in range(3)))
    front = np.sqrt(np.clip(rho, 0.0, None) / RHO_0) * dt / 1000.0
    lp = np.log(np.clip(p, 1.0, None))
    shock = np.sqrt(sum(neighbours(lp, a) ** 2 for a in range(3)))
    return {"temperature": t, "glow": glow, "front": front, "shock": shock}


def to_heights(values, y, background):
    """Cell values (150, 100, 30) with the heights y of their centres, on
    the regular heights of the grid: (150, nz, 30)."""
    nz = SHAPE[2]
    zt = (np.arange(nz) + 0.5) * H
    out = np.full((values.shape[0], nz, values.shape[2]), background, dtype=np.float32)
    ok = ~np.isnan(y)
    for i in range(values.shape[0]):
        for k in range(values.shape[2]):
            m = ok[i, :, k]
            if m.any():
                out[i, :, k] = np.interp(zt, y[i, m, k], values[i, m, k])
    return out


def finer(a, axis):
    """Twice the cells along an axis, linear between the cell centres."""
    lo = np.concatenate([np.take(a, [0], axis), np.take(a, range(a.shape[axis] - 1), axis)], axis)
    hi = np.concatenate([np.take(a, range(1, a.shape[axis]), axis), np.take(a, [-1], axis)], axis)
    out = np.stack([0.75 * a + 0.25 * lo, 0.75 * a + 0.25 * hi], axis=axis + 1)
    shape = list(a.shape)
    shape[axis] *= 2
    return out.reshape(shape)


def solid(lift):
    """True in the voxels inside the cargo, the roof and the plate."""
    x = (np.arange(SHAPE[0]) + 0.5) * H
    y = -1.2 + (np.arange(SHAPE[1]) + 0.5) * H
    z = (np.arange(SHAPE[2]) + 0.5) * H
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    A = np.abs(Y)
    s = np.zeros(SHAPE, dtype=bool)
    for x0, x1, h, gap in STACKS:
        s |= (X > x0) & (X < x1) & (Z < h) & (A > gap)
    x0, x1, half = VENT
    s |= (Z > ROOF[0]) & (Z < ROOF[1]) & ~((X > x0) & (X < x1) & (A < half))
    x0, x1, half, z0, z1 = PLATE
    s |= (X > x0) & (X < x1) & (A < half) & (Z > z0 + lift) & (Z < z1 + lift)
    return s


FRONT_FROM = 0.02               # a change of 20 K a cell is no flame front
SHOCK_FROM, SHOCK_MOST = 0.03, 0.6   # jumps of the pressure of 3 % to 60 % a cell are drawn


def grids(frame, lift, blend=None):
    """The regular grids {name: array (300, 120, nz)} of a frame; `blend`
    = (other frame, weight) mixes a second frame in (between two snapshots).
    Where nothing is drawn the grids hold their background (0, and 300 K),
    so the renderer steps only through the gas that gives light."""
    cells = cell_fields(frame)
    y = frame["y"]
    if blend is not None:
        other, w = blend
        more = cell_fields(other)
        cells = {k: (1.0 - w) * cells[k] + w * more[k] for k in cells}
        y = (1.0 - w) * y + w * other["y"]
    inside = solid(lift)
    out = {}
    for name, values in cells.items():
        background = 300.0 if name == "temperature" else 0.0
        a = to_heights(values, y, background)          # (150, nz, 30): x, height, half width
        a = finer(finer(a, 0), 2)                      # (300, nz, 60)
        a = np.concatenate([a[:, :, ::-1], a], axis=2)  # the mirror: z = -1.2 .. 1.2
        a = np.transpose(a, (0, 2, 1))[:, ::-1, :]     # X, Y = -z, Z
        a = np.ascontiguousarray(a, dtype=np.float32)
        a[inside] = background
        out[name] = a
    out["front"] = np.clip(out["front"] - FRONT_FROM, 0.0, None)
    out["shock"] = np.clip(out["shock"] - SHOCK_FROM, 0.0, SHOCK_MOST - SHOCK_FROM)
    dark = (out["glow"] < 1e-3) & (out["front"] < 1e-3)
    out["glow"][dark] = 0.0
    out["front"][dark] = 0.0
    out["temperature"][dark] = 300.0
    return out


LOOK = {"glow": 0.7, "front": 2.5, "shock": 3.0, "colour_from": 1900.0, "colour": 1.0,
        "shock_colour": (0.50, 0.74, 1.0)}


def black_body(t):
    """Roughly the colour of a black body of t K (linear RGB, red = 1 below
    6600 K): an array (..., 3)."""
    t = np.clip(np.asarray(t, dtype=np.float32), 1000.0, 6500.0) / 100.0
    g = np.clip(99.4708 * np.log(t) - 161.1196, 0.0, 255.0) / 255.0
    b = np.where(t <= 19.0, 0.0, np.clip(138.5177 * np.log(np.maximum(t - 10.0, 1e-3)) - 305.0448, 0.0, 255.0) / 255.0)
    return np.stack([np.ones_like(g), g ** 2.2, b ** 2.2], axis=-1).astype(np.float32)


def colour_of(temperature, look=LOOK):
    """The temperature of the black body whose colour gas of a temperature gets."""
    return look["colour_from"] + (temperature - T_GLOW) * look["colour"]


def light(g, look=LOOK):
    """The light of the gas as one colour grid (X, Y, Z, 3): `glow` and
    `front` by their strengths in the colour of the temperature, and the
    pressure wave as a pale blue."""
    strength = look["glow"] * g["glow"] + look["front"] * g["front"]
    rgb = black_body(colour_of(g["temperature"], look)) * strength[..., None]
    rgb += look["shock"] * g["shock"][..., None] * np.asarray(look["shock_colour"], dtype=np.float32)
    return np.ascontiguousarray(rgb, dtype=np.float32)


def lights(frame, weights=(1.0, 2.5), box=0.5):
    """Point lights that stand for the light of the gas on the walls: one per
    box of `box` m with the summed light (glow, front by `weights`), at its
    centre of light, with its mean temperature. Returns rows (X, Y, Z,
    strength, temperature) in the axes of the picture, both halves."""
    cells = cell_fields(frame)
    e = np.nan_to_num(weights[0] * cells["glow"] + weights[1] * cells["front"])
    y = frame["y"]
    t = np.nan_to_num(frame["temperature"])
    # the height of a cell: half the distance of its neighbours
    dy = np.nan_to_num(neighbours(y, 1), nan=0.0)
    dy = np.where(dy > 0.0, dy, DX)
    e = e * DX * DX * dy
    x = (np.arange(e.shape[0]) + 0.5) * DX
    z = (np.arange(e.shape[2]) + 0.5) * DX
    X, _, Zc = np.meshgrid(x, np.arange(e.shape[1]), z, indexing="ij")
    Yc = np.nan_to_num(y)
    key = (np.floor(X / box).astype(int) * 1000 + np.floor(Yc / box).astype(int)) * 1000 + np.floor(Zc / box).astype(int)
    rows = []
    flat = key.ravel()
    order = np.argsort(flat, kind="stable")
    cuts = np.flatnonzero(np.diff(flat[order])) + 1
    for part in np.split(order, cuts):
        w = e.ravel()[part]
        total = float(w.sum())
        if total <= 0.0:
            continue
        cx = float((w * X.ravel()[part]).sum() / total)
        cy = float((w * Yc.ravel()[part]).sum() / total)
        cz = float((w * Zc.ravel()[part]).sum() / total)
        ct = float((w * t.ravel()[part]).sum() / total)
        rows.append((cx, -cz, cy, total, ct))
        rows.append((cx, cz, cy, total, ct))
    return rows
