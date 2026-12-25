"""The boundary layers of turning walls and liquids behind the wall function
of the particle solver (step 40, stage S7; `wall_layer` in
crates/foehncraft-kernels/src/sph.rs).

    pip install numpy scipy
    python3 -m tools.verification.sph_turning_layers

Prints the numbers that the kernel and its checks hold as constants, from
the equations themselves. Not run in CI.

Laminar. A wall that turns at w under a liquid that turns at k (both over
the larger of the two rates, Omega) has the similarity solution of the
Navier-Stokes equations (von Karman 1921, Z. Angew. Math. Mech. 1; Boedewadt
1940, ibid. 20; Batchelor 1951, Q. J. Mech. Appl. Math. 4), with
zeta = z sqrt(Omega/nu), u = Omega r F, v = Omega r G, w = sqrt(nu Omega) H:

    F'' = F^2 - G^2 + H F' + k^2,   G'' = 2 F G + H G',   H' = -2 F,
    F(0) = 0, G(0) = w, H(0) = 0, F(inf) = 0, G(inf) = k.

The shear stress along the slip u = |w - k| Omega r is
mu u sqrt(Omega/nu) |G'(0)| / |w - k|; the displacement thickness of the slip
is the integral of (G - k)/(w - k). No solution exists for a wall that turns
slower than 0.2286 of the liquid, other than the wall at rest.

Turbulent. Von Karman's momentum integrals (same paper) with a liquid that
turns at K of the rate omega of the wall, s = 1 - K. With eta = z/delta, the
slip U = s omega r, the profiles of the 1/7 power law

    v = K omega r + U (1 - eta^(1/7)),   u = a U eta^(1/7) (1 - eta),

the wall stress 0.0225 rho V^(7/4) (nu/delta)^(1/4) along the slip at the
wall, V = U sqrt(1 + a^2), and delta ~ r^(3/5), the integrals over the layer
of the momentum equations along the radius and around the axis give

    a^2 (1.05877 s + 0.8167 K) = (9 K + s) / 36,
    delta = X^(4/5) U^(3/5) nu^(1/5) omega^(-4/5),
    X = 0.0225 (1 + a^2)^(3/8) / (a (0.3131 s + 0.8167 K)),

with 0.8167 = 49/60, 0.3131 = 23/5 (49/120 - 49/144), 1.05877 = 0.3131 +
18/5 * 343/1656 from the integrals of the profiles. K = 0 is von Karman's
disc: C_m = 0.146 Re^(-1/5). The power law of Werner & Wengle (1991) has the
same stress with a layer of the thickness delta (0.0246389 / (0.0225 (1 +
a^2)^(3/8)))^4, and the factor of the kernel is
8.3^(-7/4) G (Re_y^3 y^2 Omega/nu)^(1/5) with G = (that thickness's
coefficient)^(-1/4).
"""

import numpy as np
from scipy.integrate import solve_bvp


def laminar(w, k, far=40.0):
    """|G'(0)|/|w - k|, the displacement thickness of the slip, and the flow along the wall."""

    def rhs(_, y):
        f, fp, g, gp, h = y
        return np.vstack([fp, f * f - g * g + h * fp + k * k, gp, 2 * f * g + h * gp, -2 * f])

    def ends(a, b):
        return np.array([a[0], a[2] - w, a[4], b[0], b[2] - k])

    z = np.linspace(0, far, 4000)
    y = np.zeros((5, z.size))
    y[2] = k + (w - k) * np.exp(-z)
    y[3] = -(w - k) * np.exp(-z)
    s = solve_bvp(rhs, ends, z, y, tol=1e-8, max_nodes=200000)
    if not s.success:
        raise RuntimeError(f"w = {w}, k = {k}: {s.message}")
    z = np.linspace(0, far, 200001)
    y = s.sol(z)
    return abs(y[3][0]) / abs(w - k), np.trapezoid((y[2] - k) / (w - k), z), np.trapezoid(y[0], z)


def turbulent(k):
    """a, the coefficient of the layer thickness, and that of the Werner & Wengle layer."""
    s = 1 - k
    a2 = (9 * k + s) / (36 * (1.05877 * s + 0.8167 * k))
    x = 0.0225 * (1 + a2) ** 0.375 / (np.sqrt(a2) * (0.3131 * s + 0.8167 * k))
    layer = x**0.8
    return np.sqrt(a2), layer, layer * (0.0246389 / (0.0225 * (1 + a2) ** 0.375)) ** 4


def main():
    print("Laminar: wall w, liquid k | stress slope, fit of the kernel | displacement times slope, fit | flow")
    worst = [0.0, 0.0]
    for w, k in [(1, 0), (1, 0.1), (1, 0.2), (1, 0.313), (1, 0.4), (1, 0.5), (1, 0.6), (1, 0.8), (1, 0.95), (0.95, 1), (0.8, 1), (0.6, 1), (0.4, 1), (0.3, 1), (0, 1)]:
        slope, thick, flow = laminar(w, k, 25.0 if k == 0 else 40.0)
        fit = (0.1439 * w * w + 0.4993 * w * k + 0.3569 * k * k) ** 0.25
        x = (w - k) / (w + k)
        c = 0.5 + x * (0.31 + x * (-0.0355 + 0.0085 * x))
        worst = [max(worst[0], abs(fit / slope - 1)), max(worst[1], abs(c - thick * slope))]
        print(f"  {w:4.2f} {k:5.3f} | {slope:.4f} {fit:.4f} | {thick * slope:.4f} {c:.4f} | {flow:+.4f}")
    print(f"  largest errors of the fits: {100 * worst[0]:.2f} % of the slope, {worst[1]:.3f} of the displacement times slope")

    print("Turbulent: K | a | layer | Werner & Wengle layer | G, cubic of the kernel")
    ks = np.linspace(0, 1, 201)
    g = turbulent(ks)[2] ** -0.25
    cubic = 1.09109 + ks * (1.05659 + ks * (-0.61461 + ks * 0.27303))
    for k in (0, 0.2, 0.4, 0.6, 0.8, 1.0):
        a, layer, same = turbulent(k)
        i = int(round(k * 200))
        print(f"  {k:.1f} | {a:.4f} | {layer:.4f} | {same:.4f} | {g[i]:.4f} {cubic[i]:.4f}")
    print(f"  largest error of the cubic: {100 * np.abs(cubic / g - 1).max():.2f} %")
    # the layer over the Werner & Wengle one, and its line in the kernel (an eighth of it is the displacement)
    ratio = turbulent(ks)[1] / turbulent(ks)[2]
    line = 8 * (0.0904 + 0.0394 * ks)
    print(f"  layer over the Werner & Wengle layer: {ratio[0]:.3f} to {ratio[-1]:.3f}, line of the kernel within {100 * np.abs(line / ratio - 1).max():.1f} %")
    # von Karman's free disc: C_m of two sides
    _, layer, _ = turbulent(0.0)
    a = turbulent(0.0)[0]
    stress = 0.0225 * (1 + a * a) ** 0.375 * layer**-0.25
    print(f"  free disc: C_m Re^(1/5) = {4 * np.pi * stress / 4.6 * 2:.4f} (von Karman: 0.146)")


if __name__ == "__main__":
    main()
