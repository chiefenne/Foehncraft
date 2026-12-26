"""Hexahedral mesh of one blade passage of the Potsdam propeller VP1304
(PPTC) in its cavitation tunnel as an SU2 file (step 36, stage CV5).

    python3 examples/meshes/pptc_propeller.py BLADE.stp OUT.su2 [SCALE] [SHIFT]

The geometry is not part of this repository. SVA Potsdam offers it for
download, with its measurements, as the Potsdam Propeller Test Case
(https://www.sva-potsdam.de/en/potsdam-propeller-test-case-pptc/, the CAD
file of the propeller); credit SVA Potsdam when you publish results. The
script reads the first blade from the STEP file with Gmsh (`pip install
gmsh numpy`) and writes a mesh in millimetres (`[mesh] scale = 0.001`).

The propeller has 5 blades and a diameter of 250 mm. The mesh holds a
sector of 72 degrees: an O block of thin layers round the blade section and
an H block across the passage, on surfaces between the hub and the tunnel
wall (a round tunnel of the cross-section of the K15A, 600 x 600 mm). The
lines leave the blade upright, also at its knife-sharp edges, where each
layer of the O block is an offset of the section whose turn round the nose
is spread over its own distance. Winslow's equations smooth the H block.
The first cells beside the two noses are prisms. The shaft, the hub and the
cap are one body of revolution that runs out into a thin rod.

SCALE multiplies the size of the cells (default 1.25: 104 000 cells; 1:
152 000), SHIFT is the number of nodes beside the noses where the lines from
the inlet and to the outlet meet the O block (default 6). Markers: `inlet`,
`outlet`, `tunnel`, `hub`, `blade` and the pair `side_a`, `side_b`.
"""

import math
import sys

import gmsh
import numpy as np

if len(sys.argv) < 3:
    sys.exit(__doc__)

R_TIP, R_OUT, X_IN, X_OUT, R_HUB = 125.0, 338.5, -400.0, 750.0, 38.0
Z = 5
stp, out = sys.argv[1], sys.argv[2]
SC = float(sys.argv[3]) if len(sys.argv) > 3 else 1.25


def spaced(length, first, last, largest, growth=1.25):
    """nodes 0..length: cells grow from `first` and from `last` up to `largest`"""
    a, b = [first], [last]
    while sum(a) + sum(b) < length:
        if a[-1] <= b[-1]:
            a.append(min(a[-1] * growth, largest))
        else:
            b.append(min(b[-1] * growth, largest))
    h = np.array(a + b[::-1])
    # shrink the large ones to fit
    ex = h.sum() - length
    w = h - np.minimum(h, np.minimum(first, last))
    w = w if w.sum() > ex else h
    h = h - ex * w / w.sum()
    return np.concatenate([[0], np.cumsum(h)])


# ---------- sections of the blade -------------------------------------------


def sections(radii):
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", 1)
    gmsh.model.occ.importShapes(stp)
    gmsh.model.occ.synchronize()
    lo, hi = gmsh.model.getParametrizationBounds(2, 16)
    nu, nv = 721, 700
    U = np.linspace(lo[0], hi[0], nu)
    V = np.linspace(lo[1], hi[1], nv)
    # finer in u at both noses: the curvature of the section at mid radius
    X = np.array(
        gmsh.model.getValue(2, 16, np.array([[a, V[nv // 2]] for a in U]).ravel())
    ).reshape(-1, 3)
    d = np.linalg.norm(np.diff(X, axis=0), axis=1)
    t = np.diff(X, axis=0) / d[:, None]
    turn = np.concatenate([[0], np.arccos(np.clip((t[1:] * t[:-1]).sum(1), -1, 1)), [0]])
    w = d / d.sum() + 0.8 * 0.5 * (turn[1:] + turn[:-1]) / turn.sum() + 0.2 / len(d)
    c = np.concatenate([[0], np.cumsum(w)])
    U = np.interp(np.linspace(0, c[-1], nu), c, U)
    X = np.array(
        gmsh.model.getValue(2, 16, np.array([[a, b] for a in U for b in V]).ravel())
    ).reshape(nu, nv, 3)
    gmsh.finalize()
    R = np.hypot(X[..., 1], X[..., 2])
    res = []
    for r0 in radii:
        q = np.empty((nu, 3))
        for i in range(nu):
            k = np.where((R[i, :-1] - r0) * (R[i, 1:] - r0) <= 0)[0][0]
            f = (r0 - R[i, k]) / (R[i, k + 1] - R[i, k])
            q[i] = X[i, k] + f * (X[i, k + 1] - X[i, k])
        th = np.unwrap(np.arctan2(q[:, 2], q[:, 1]))
        res.append(np.column_stack([q[:, 0], r0 * th]))
    return res


known = np.concatenate(
    [[41, 44, 48, 53], np.arange(58, 118, 5), [118, 120, 122, 123, 124, 124.6, 124.9]]
)
S = sections(known)
info = []
for r0, s in zip(known, S):
    # chord direction: the two points farthest apart
    D = np.linalg.norm(s[:, None] - s[None], axis=2)
    i, j = np.unravel_index(D.argmax(), D.shape)
    a, b = (s[i], s[j]) if s[i, 0] < s[j, 0] else (s[j], s[i])  # leading edge upstream
    info.append((a, b))
LE = np.array([i[0] for i in info])
TE = np.array([i[1] for i in info])
core = known <= 118


# reference ends of the grid's chord in (x, theta): of the blade up to 118 mm, beyond that a parabola through the last radii
def ends(E):
    x, t = E[:, 0], E[:, 1] / known
    fit = (known >= 98) & core

    def f(r):
        r = min(max(r, 41.0), 130.0)
        if r <= 118:
            return np.array(
                [np.interp(r, known[core], x[core]), np.interp(r, known[core], t[core])]
            )
        px, pt = np.polyfit(known[fit] - 118, x[fit], 1), np.polyfit(known[fit] - 118, t[fit], 1)
        return np.array([x[core][-1] + px[0] * (r - 118), t[core][-1] + pt[0] * (r - 118)])

    return f


fLE, fTE = ends(LE), ends(TE)


def profile(k, a, e, n, xi):
    """y (normal to the chord) of the two sides of section k at the chord coordinates xi; thickness 0 beyond its ends"""
    s = S[k]
    c = (s - a) @ e
    y = (s - a) @ n
    i0, i1 = c.argmin(), c.argmax()
    m = len(s)

    def side(step):
        idx = [i0]
        while idx[-1] != i1:
            idx.append((idx[-1] + step) % m)
        cc, yy = c[idx], y[idx]
        cc = np.maximum.accumulate(cc)
        return cc, yy

    p, q = side(1), side(-1)
    if np.interp(0.5 * (c[i0] + c[i1]), *p) < np.interp(0.5 * (c[i0] + c[i1]), *q):
        p, q = q, p
    up, lo = np.interp(xi, *p), np.interp(xi, *q)
    l, h = c[i0], c[i1]
    L = h - l
    # beyond the ends the camber line goes on straight
    cam = lambda z: 0.5 * (np.interp(z, *p) + np.interp(z, *q))
    for mask, z0, z1 in ((xi <= l, l, l + 0.12 * L), (xi >= h, h, h - 0.12 * L)):
        sl = (cam(z1) - cam(z0)) / (z1 - z0)
        v = cam(z0) + sl * (xi[mask] - z0)
        up[mask] = v
        lo[mask] = v
    return up, lo


# ---------- node counts -------------------------------------------------------
frac0 = spaced(100.0, 0.32 * SC, 0.30 * SC, 3.4 * SC, 1.22) / 100.0
NC = len(frac0) - 1
DEL0 = 4.5
ow0 = spaced(DEL0, 0.1, 1.0 * SC, 1.0 * SC, 1.3) / DEL0
NO = len(ow0) - 1
j_f = spaced(70.0, 1.1 * SC, 1.1 * SC, 5.5 * SC, 1.25) / 70.0
NJ = len(j_f) - 1
rad_in = R_HUB + spaced(R_TIP - R_HUB, 0.8 * SC, 0.8 * SC, 4.0 * SC, 1.25)
rad_out = R_TIP + spaced(R_OUT - R_TIP, 0.8 * SC, 40 * SC, 40 * SC, 1.25)
rads = np.concatenate([rad_in, rad_out[1:]])
NK = len(rads) - 1
up_n = spaced(1.0, 0.008 * SC, 0.16 * SC, 0.16 * SC, 1.25)  # fraction of the way to the inlet
dn_n = spaced(1.0, 0.004 * SC, 0.10 * SC, 0.10 * SC, 1.17)
SHIFT = (
    int(sys.argv[4]) if len(sys.argv) > 4 else 6
)  # the lines from the inlet and to the outlet meet the O block so many nodes beside the noses, where it stands upright
NU, ND = len(up_n) - 1, len(dn_n) - 1
print(
    "cells: chord",
    NC,
    "O",
    NO,
    "passage",
    NJ,
    "up",
    NU,
    "down",
    ND,
    "radial",
    NK,
    "total",
    NK * (2 * NC * NO + NJ * (NU + NC + ND)),
)


def hub(x):
    """radius of the shaft, hub and cap (the cap runs out into a thin rod)"""
    x = np.asarray(x, float)
    s = lambda a, b: np.clip((x - a) / (b - a), 0, 1) ** 2 * (
        3 - 2 * np.clip((x - a) / (b - a), 0, 1)
    )
    return 25 + (R_HUB - 25) * s(-90, -48) - (R_HUB - 12) * s(32, 130)


def layer(r):
    """the nodes (x, theta) of the grid at blade radius r: O block and H block"""
    a2, b2 = fLE(r), fTE(r)
    far = min(max((r - 125) / 30, 0.0), 1.0)
    far = far * far * (3 - 2 * far)  # away from the tip: wider O block, even spacing
    DEL = DEL0 * (1 + 1.2 * far)
    thick = min(max((r - 113) / 22, 0.0), 1.0)
    ow = (1 - thick) * ow0 + thick * np.linspace(0, 1, NO + 1)
    frac = (1 - far) * frac0 + far * (0.5 * frac0 + 0.5 * np.linspace(0, 1, NC + 1))
    if r > 130:  # the sections stand more upright towards the tunnel
        m = 0.5 * (a2 + b2)
        f = np.array([1.0, 130 / r])
        a2, b2 = m + (a2 - m) * f, m + (b2 - m) * f
    a, b = a2 * [1, r], b2 * [1, r]
    L = np.linalg.norm(b - a)
    e = (b - a) / L
    n = np.array([-e[1], e[0]])
    xi = frac * L
    rr = min(max(r, 41.0), known[-1])
    k = min(int(np.searchsorted(known, rr, side="right")) - 1, len(known) - 2)
    w = (rr - known[k]) / (known[k + 1] - known[k])
    U = W = 0.0
    for kk, ww in ((k, 1 - w), (k + 1, w)):
        # the section in its own axes at its own ends, then carried to this radius in chord fractions
        A, B = fLE(known[kk]) * [1, known[kk]], fTE(known[kk]) * [1, known[kk]]
        l = np.linalg.norm(B - A)
        ee = (B - A) / l
        nn = np.array([-ee[1], ee[0]])
        p, q = profile(kk, A, ee, nn, frac * l)
        U = U + ww * p
        W = W + ww * q
    c = 0.5 * (U + W)
    t = 0.5 * (U - W)
    thin = 1.0 if r <= 123.5 else max(0.0, (R_TIP - r) / 1.5) ** 0.5
    t = t * thin
    if r >= R_TIP:
        t[:] = 0
    t[0] = t[-1] = 0
    t[t < 0.02] = 0
    blade_u = a + np.outer(xi, e) + np.outer(c + t, n)
    blade_l = a + np.outer(xi, e) + np.outer(c - t, n)

    # outer line of the O block: DEL off the blade. Its nodes follow the
    # normals of the blade, whose turn round the thin noses is spread over a
    # length of about DEL
    def off(sign, DEL):
        z = 0.5 * L * (1 - np.cos(np.linspace(0, math.pi, 1201)))
        root = lambda v: np.sqrt(np.maximum(v, 0))
        # thickness between the nodes: like a root at the noses
        g = root(xi * (L - xi)) / L
        q = np.divide(t, g, out=np.zeros_like(t), where=g > 0)
        q[0], q[-1] = q[1], q[-2]
        y = np.interp(z, xi, c) + sign * np.interp(z, xi, q) * root(z * (L - z)) / L
        d = np.column_stack([np.diff(z), np.diff(y)])
        ds = np.linalg.norm(d, axis=1)
        sg = np.concatenate([[0], np.cumsum(ds)])
        ang = (
            np.unwrap(np.arctan2(d[:, 1], d[:, 0])) * sign
        )  # from +90 at the leading to -90 degrees at the trailing edge
        m = 0.5 * (sg[1:] + sg[:-1])
        T = sg[-1]
        am, a0, a1 = (
            ang,
            sign * math.atan2(c[1] - c[0], xi[1]),
            sign * math.atan2(c[-1] - c[-2], xi[-1] - xi[-2]),
        )
        qs = np.linspace(-3 * DEL, T + 3 * DEL, 9000)
        v = np.empty_like(qs)
        top, end = a0 + math.pi / 2, a1 - math.pi / 2
        inside = (qs >= 0) & (qs <= T)
        v[inside] = np.interp(
            qs[inside], np.concatenate([[0], m, [T]]), np.concatenate([[top], am, [end]])
        )
        v[qs < 0] = 2 * top - np.interp(
            -qs[qs < 0], np.concatenate([[0], m]), np.concatenate([[top], am])
        )
        v[qs > T] = 2 * end - np.interp(
            2 * T - qs[qs > T], np.concatenate([m, [T]]), np.concatenate([am, [end]])
        )
        h = qs[1] - qs[0]
        kw = int(2.2 * DEL / h)
        ker = np.exp(-0.5 * (np.arange(-kw, kw + 1) * h / (0.8 * DEL)) ** 2)
        ker /= ker.sum()
        w = np.convolve(np.pad(v, kw, mode="edge"), ker, "valid")
        sn = np.interp(xi, z, sg)
        phi = np.interp(sn, qs, w)
        phi[0], phi[-1] = top, end
        px, py = xi, c + sign * t
        N = np.column_stack([-np.sin(phi), np.cos(phi) * sign])
        p = np.column_stack([px, py]) + DEL * N
        return a + np.outer(p[:, 0], e) + np.outer(p[:, 1], n)

    ou, ol = off(1, DEL), off(-1, DEL)
    ol[0], ol[-1] = ou[0], ou[-1]
    # every layer is such a line, with the turn spread over its own distance:
    # the lines leave the blade upright, also beside a knife-sharp edge
    Ou = np.stack([blade_u] + [off(1, DEL * w) for w in ow[1:-1]] + [ou], axis=1)
    Ol = np.stack([blade_l] + [off(-1, DEL * w) for w in ow[1:-1]] + [ol], axis=1)
    Ol[0], Ol[-1] = Ou[0], Ou[-1]

    # the lines to the inlet and the outlet: leave along the chord, end along the axis
    def tail(p, q_x, fr, sgn):
        far = abs(q_x - p[0])
        s = fr * far
        slope = e[1] / e[0]
        ell = 45.0
        return np.column_stack(
            [p[0] + sgn * s, p[1] + sgn * 0.8 * slope * ell * (1 - np.exp(-s / ell))]
        )

    upl = tail(ou[SHIFT], X_IN, up_n, -1)[::-1]
    dnl = tail(ol[NC - SHIFT], X_OUT, dn_n, 1)
    # low side of the H block: upper outer line of this blade; high side: the lower one of the next (n points to +theta?)
    assert n[1] > 0
    s0, s1 = np.vstack([ou[SHIFT:], ol[::-1][1 : SHIFT + 1]]), np.vstack(
        [ou[SHIFT::-1], ol[1 : NC - SHIFT + 1]]
    )
    A = np.vstack([upl[:-1], s0, dnl[1:]])
    B = np.vstack([upl[:-1], s1, dnl[1:]])
    B = B + [0, r * 2 * math.pi / Z]
    H = A[:, None] + j_f[None, :, None] * (B - A)[:, None]
    H = smooth(H, r)
    for q in (Ou, Ol, H):
        q[..., 1] /= r
    return Ou, Ol, H


def smooth(H, r, it=400):
    """Winslow's equations on the H block: the harmonic map onto a rectangle
    whose coordinates are the lengths along the O block and across the
    passage. The nodes on the O block, the inlet and the outlet stay; those
    on the two repeating lines move together."""
    pitch = np.array([0, r * 2 * math.pi / Z])
    ln = lambda q: np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))])
    xi = 0.5 * (ln(H[:, 0]) + ln(H[:, -1]))
    eta = np.concatenate([j_f, [1 + j_f[1]]]) * r * 2 * math.pi / Z
    eta = np.concatenate([[eta[-3] - eta[-2]], eta])
    free = np.ones(len(H), bool)
    free[NU : NU + NC + 1] = False
    free[0] = free[-1] = False
    hm, hp = np.diff(xi)[:-1, None, None], np.diff(xi)[1:, None, None]
    km, kp = np.diff(eta)[:-1][None, :, None], np.diff(eta)[1:][None, :, None]
    for _ in range(it):
        G = np.concatenate(
            [H[:, -2:-1] - pitch, H, H[:, 1:2] + pitch], axis=1
        )  # one ghost line on either side
        C = G[1:-1, 1:-1]
        E_, W_, N_, S_ = G[2:, 1:-1], G[:-2, 1:-1], G[1:-1, 2:], G[1:-1, :-2]
        dx = (hm**2 * E_ - hp**2 * W_ + (hp**2 - hm**2) * C) / (hm * hp * (hm + hp))
        dy = (km**2 * N_ - kp**2 * S_ + (kp**2 - km**2) * C) / (km * kp * (km + kp))
        cross = (G[2:, 2:] - G[2:, :-2] - G[:-2, 2:] + G[:-2, :-2]) / ((hm + hp) * (km + kp))
        al = (dy**2).sum(-1, keepdims=True)
        be = (dx * dy).sum(-1, keepdims=True)
        ga = (dx**2).sum(-1, keepdims=True)
        D = 2 * al / (hm * hp) + 2 * ga / (km * kp)
        new = (
            2 * al * (E_ / hp + W_ / hm) / (hm + hp)
            + 2 * ga * (N_ / kp + S_ / km) / (km + kp)
            - 2 * be * cross
        ) / D
        new = C + 0.8 * (new - C)
        H[1:-1, 1:-1] = new[:, 1:-1]
        f = free[1:-1]
        H[1:-1, 0][f] = new[f, 0]
        H[1:-1, -1][f] = new[f, 0] + pitch
    return H


def main():
    nn = 0
    lays = [layer(r) for r in rads]
    pts = []
    quads = {k: [] for k in ("inlet", "outlet", "tunnel", "hub", "blade", "side_a", "side_b")}
    ids = []
    for k, r in enumerate(rads):
        Ou, Ol, H = lays[k]

        def add(q, r=r):
            nonlocal nn
            x, th = q[..., 0], q[..., 1]
            f = (r - R_HUB) / (R_OUT - R_HUB)
            rr = hub(x) + (R_OUT - hub(x)) * f if r > R_HUB else hub(x)
            pts.append(np.stack([x, rr * np.cos(th), rr * np.sin(th)], -1).reshape(-1, 3))
            i = np.arange(nn, nn + x.size).reshape(x.shape)
            nn += x.size
            return i

        iu, il, ih = add(Ou), add(Ol), add(H)
        il[0], il[-1] = iu[0], iu[-1]  # the two sides share the nose lines
        same = np.abs(Ou[:, 0] - Ol[:, 0]).max(axis=1) < 1e-12
        il[same, 0] = iu[same, 0]
        # the H block shares the outer line of the O block on its low side
        ih[NU : NU + NC + 1, 0] = np.concatenate([iu[SHIFT:, -1], il[::-1, -1][1 : SHIFT + 1]])
        back = np.concatenate([iu[SHIFT::-1, -1], il[1 : NC - SHIFT + 1, -1]])
        ids.append((iu, il, ih, back, same))
    X = np.vstack(pts)
    cells = []
    prisms = []

    def block(a0, a1, flip):
        q = [
            a0[:-1, :-1],
            a0[1:, :-1],
            a0[1:, 1:],
            a0[:-1, 1:],
            a1[:-1, :-1],
            a1[1:, :-1],
            a1[1:, 1:],
            a1[:-1, 1:],
        ]
        q = np.stack(q, -1).reshape(-1, 8)
        q = q[:, [1, 0, 3, 2, 5, 4, 7, 6]] if flip else q
        if a0.shape == (NC + 1, NO + 1):
            # next to a nose the cell at the blade is cut into two prisms: beyond the
            # tip the cells of the two sides would share two faces
            i = [0, (NC - 1) * NO]
            for c, z in zip(q[i], (0, 1)):
                # corner at the nose line on the blade, the node beside it, and the two above
                near = (1 if z == 0 else 0) if flip else (0 if z == 0 else 1)
                far = 1 - near
                n0, n1, u1, nose = c[near], c[far], c[{0: 3, 1: 2}[far]], c[{0: 3, 1: 2}[near]]
                m0, m1, v1, mose = (
                    c[near + 4],
                    c[far + 4],
                    c[{0: 7, 1: 6}[far]],
                    c[{0: 7, 1: 6}[near]],
                )
                prisms.append([n0, u1, nose, m0, v1, mose])
                prisms.append([n0, n1, u1, m0, m1, v1])
            q = np.delete(q, i, axis=0)
        cells.append(q)

    def strip(a0, a1):
        return np.stack([a0[:-1], a0[1:], a1[1:], a1[:-1]], -1)

    F = {k: [] for k in quads}
    for k in range(NK):
        (iu, il, ih, b0, s0), (ju, jl, jh, b1, s1) = ids[k], ids[k + 1]
        block(iu, ju, False)
        block(il, jl, True)
        block(ih, jh, False)
        both = s0[:-1] & s0[1:] & s1[:-1] & s1[1:]
        F["blade"] += [strip(iu[:, 0], ju[:, 0])[~both], strip(il[:, 0], jl[:, 0])[~both]]
        F["inlet"].append(strip(ih[0], jh[0]))
        F["outlet"].append(strip(ih[-1], jh[-1]))
        F["side_b"].append(strip(ih[:, -1], jh[:, -1]))
        F["side_a"] += [
            strip(ih[: NU + 1, 0], jh[: NU + 1, 0]),
            strip(b0, b1),
            strip(ih[NU + NC :, 0], jh[NU + NC :, 0]),
        ]
    tri = {}
    for name, k in (("hub", 0), ("tunnel", NK)):
        for q in ids[k][:3]:
            F[name].append(
                np.stack([q[:-1, :-1], q[1:, :-1], q[1:, 1:], q[:-1, 1:]], -1).reshape(-1, 4)
            )
        tri[name] = []
        for z, q in enumerate(ids[k][:2]):  # the ends of the prisms at the noses
            F[name][z] = np.delete(F[name][z], [0, (NC - 1) * NO], axis=0)
            for i, o in ((0, 1), (NC, NC - 1)):
                tri[name] += [[q[i, 0], q[o, 1], q[i, 1]], [q[i, 0], q[o, 0], q[o, 1]]]
    C = np.vstack(cells)
    F = {k: np.vstack(v) for k, v in F.items()}
    prisms = np.array(prisms)
    used = np.union1d(C, prisms)
    new = np.full(len(X), -1)
    new[used] = np.arange(len(used))
    X = X[used]
    C = new[C]
    prisms = new[prisms]
    F = {k: new[v] for k, v in F.items()}
    tri = {k: new[np.array(v)] for k, v in tri.items()}
    # signed volumes at the corners
    J = np.array(
        [
            np.einsum(
                "ij,ij->i",
                np.cross(X[C[:, b]] - X[C[:, a]], X[C[:, c]] - X[C[:, a]]),
                X[C[:, d]] - X[C[:, a]],
            )
            for a, b, c, d in (
                (0, 1, 3, 4),
                (1, 2, 0, 5),
                (2, 3, 1, 6),
                (3, 0, 2, 7),
                (4, 7, 5, 0),
                (5, 4, 6, 1),
                (6, 5, 7, 2),
                (7, 6, 4, 3),
            )
        ]
    )
    if np.median(J) < 0:
        C = C[:, [1, 0, 3, 2, 5, 4, 7, 6]]
        J = -J
    bad = J.min(0) <= 0
    print("cells", len(C), "nodes", len(X), "corners turned inside out in", bad.sum(), "cells")
    for i in np.where(bad)[0][:: max(1, bad.sum() // 12)]:
        m = X[C[i]].mean(0)
        print("   at", m.round(1), "r", round(float(np.hypot(m[1], m[2])), 1))
    with open(out, "w") as f:
        v = np.einsum(
            "ij,ij->i",
            np.cross(X[prisms[:, 1]] - X[prisms[:, 0]], X[prisms[:, 2]] - X[prisms[:, 0]]),
            X[prisms[:, 3]] - X[prisms[:, 0]],
        )
        prisms[v < 0] = prisms[v < 0][:, [0, 2, 1, 3, 5, 4]]
        f.write(f"NDIME= 3\nNELEM= {len(C) + len(prisms)}\n")
        np.savetxt(
            f,
            np.column_stack([np.full(len(prisms), 13), prisms, np.arange(len(prisms)) + len(C)]),
            fmt="%d",
        )
        np.savetxt(f, np.column_stack([np.full(len(C), 12), C, np.arange(len(C))]), fmt="%d")
        f.write(f"NPOIN= {len(X)}\n")
        for i, p in enumerate(X):
            f.write(f"{p[0]:.12g} {p[1]:.12g} {p[2]:.12g} {i}\n")
        f.write(f"NMARK= {len(F)}\n")
        for k, v in F.items():
            t = tri.get(k, np.zeros((0, 3), int))
            f.write(f"MARKER_TAG= {k}\nMARKER_ELEMS= {len(v) + len(t)}\n")
            np.savetxt(f, np.column_stack([np.full(len(t), 5), t]), fmt="%d")
            np.savetxt(f, np.column_stack([np.full(len(v), 9), v]), fmt="%d")


if __name__ == "__main__":
    main()
