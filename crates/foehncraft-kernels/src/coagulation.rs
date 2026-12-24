//! Fog: droplets that meet and merge, settle and deposit on walls (stage
//! C8 of the fog plan). The size distribution is that of
//! [`crate::nucleation`]: N quadrature nodes of radius r_i and weight w_i.
//!
//! Own implementation from the equations of the cited papers (clean-room,
//! D201), with the in-house exp and ln (D93 (6)).
//!
//! **Coagulation.** Two droplets that touch merge into one of their volume,
//! r = (r_i³ + r_j³)^⅓ (coalescence efficiency 1), at the rate β_ij w_i w_j
//! per volume, so the moments change by (McGraw 1997; Marchisio, Vigil and
//! Fox 2003)
//!
//! dμ_k/dt = ½ Σ_i Σ_j w_i w_j β_ij ((r_i³ + r_j³)^(k/3) − r_i^k − r_j^k):
//!
//! the number μ₀ falls, the volume μ₃ stays (exactly, the term is zero).
//! The rate β is the sum of ([`kernel`])
//!
//! - **Brownian** motion over all Knudsen numbers, Fuchs (1964) in the form
//!   of Seinfeld and Pandis: 2π(D_i + D_j)(d_i + d_j) with D = kT C_c/(6πμr)
//!   in large droplets, the kinetic collision rate in small ones ([`fuchs`]);
//! - the **shear of turbulence** below the Kolmogorov length, Saffman and
//!   Turner (1956): √(8π/15) (r_i + r_j)³ √(ε/ν) = 1.294 (r_i + r_j)³ √(ε/ν);
//! - **relative motion** of droplets of different size, which lag the
//!   turbulent accelerations and fall at different speeds. As in equation
//!   (10) of Saffman and Turner it adds to the shear in the mean square; the
//!   constant of the fall is the exact π (r_i + r_j)² |V_i − V_j| (theirs is
//!   8 % below). A small droplet is swept around a larger one that overtakes
//!   it, so this part takes the collision efficiency of Long (1974),
//!   E = 4.5·10⁴ R² (1 − 3·10⁻⁴/r) with the radii R ≥ r in cm, at least
//!   10⁻³ and at most 1 ([`collision_efficiency`]); without it a fog of
//!   10 µm droplets would merge about a hundred times too fast.
//!
//! **Settling.** The terminal velocity of a droplet with Cunningham's slip
//! correction and the drag of Schiller and Naumann ([`fall_speed`]).
//!
//! **Deposition** from a turbulent flow on a smooth wall: the deposition
//! velocity V⁺ = V/u_τ of Wood (1981), 0.057 Sc^(−2/3) + 4.5·10⁻⁴ τ⁺², at
//! most 0.13 and falling again above τ⁺ = 270 (his fit to the measurements
//! of Liu and Agarwal 1974 in a vertical pipe; [`wood`]). It belongs to
//! the mean concentration of the pipe; [`at_wall_distance`] moves it to the
//! concentration of the wall cell. Gravity onto or
//! away from the wall joins it as the exact solution of a layer of constant
//! flux with a resistance 1/V_t and a drift V_g towards the wall,
//! V_g/(1 − exp(−V_g/V_t)) ([`wall_velocity`]): V_t on a vertical wall, V_g
//! on a floor where it is the larger, next to nothing on a ceiling.

// `!(x > 0.0)` is deliberate (a NaN takes the refusing branch).
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use crate::nucleation::{K_B, MAX_NODES, Quadrature};
use foehncraft_core::Real;

const PI: f64 = core::f64::consts::PI;

/// The gas and the droplets' liquid of one cell.
#[derive(Clone, Copy, Debug)]
pub struct CoagInput {
    /// Gas temperature (K).
    pub t: f64,
    /// Dynamic viscosity of the gas (Pa s).
    pub mu: f64,
    /// Density of the gas (kg/m³).
    pub rho_g: f64,
    /// Density of the liquid (kg/m³).
    pub rho_l: f64,
    /// Mean free path of the gas (m).
    pub lambda: f64,
    /// Magnitude of the gravity (m/s²; 0: no gravitational collisions).
    pub g: f64,
    /// Dissipation rate of the turbulence (m²/s³; 0: no turbulence).
    pub eps: f64,
    /// Brownian coagulation on.
    pub brownian: bool,
    /// Factor on the rate (1; the knob of a calibration).
    pub factor: f64,
}

/// Cunningham's slip correction, C_c = 1 + Kn (1.257 + 0.4 exp(−1.1/Kn)),
/// Kn = λ/r.
#[inline]
pub fn cunningham(lambda: f64, r: f64) -> f64 {
    let kn = lambda / r;
    if !(kn > 0.0) {
        return 1.0;
    }
    1.0 + kn * (1.257 + 0.4 * (-1.1 / kn).exp_of())
}

/// The relaxation time of a droplet in Stokes' regime,
/// τ = 2 ρ_l r² C_c/(9 μ) (s).
#[inline]
pub fn relaxation_time(i: &CoagInput, r: f64) -> f64 {
    2.0 * i.rho_l * r * r * cunningham(i.lambda, r) / (9.0 * i.mu)
}

/// The Brownian diffusivity of a droplet, k T C_c/(6π μ r) (m²/s).
#[inline]
pub fn brownian_diffusivity(i: &CoagInput, r: f64) -> f64 {
    K_B * i.t * cunningham(i.lambda, r) / (6.0 * PI * i.mu * r)
}

/// The speed (m/s) at which a droplet falls through the gas under the
/// gravity `i.g`: τ g (1 − ρ_g/ρ_l) over the drag factor of Schiller and
/// Naumann, 1 + 0.15 Re^0.687 (a fixed point; a droplet of 50 µm radius has
/// Re ≈ 2 and falls 20 % slower than after Stokes).
#[inline]
pub fn fall_speed(i: &CoagInput, r: f64) -> f64 {
    let vs = relaxation_time(i, r) * i.g * (1.0 - i.rho_g / i.rho_l);
    if !(vs > 0.0) {
        return 0.0;
    }
    let per = 2.0 * r * i.rho_g / i.mu;
    if per * vs < 1e-3 {
        return vs;
    }
    let mut v = vs;
    for _ in 0..12 {
        v = vs / (1.0 + 0.15 * (0.687 * (per * v).ln_of()).exp_of());
    }
    v
}

/// Brownian coagulation of droplets of the radii `a` and `b` (m³/s) after
/// Fuchs (1964): the diffusive rate outside a distance of about a mean free
/// path of the droplets, the kinetic one inside.
#[inline]
pub fn fuchs(i: &CoagInput, a: f64, b: f64) -> f64 {
    let one = |r: f64| -> (f64, f64, f64) {
        let d = brownian_diffusivity(i, r);
        let m = 4.0 / 3.0 * PI * i.rho_l * r * r * r;
        // mean thermal speed squared, mean free path of the droplet
        let c2 = 8.0 * K_B * i.t / (PI * m);
        let l = 8.0 * d / (PI * c2.sqrt_of());
        let dp = 2.0 * r;
        // the mean distance from the sphere at which it was last deflected;
        // the difference of the two cubes loses its digits for l ≪ d_p,
        // where it is l/2 (1 + l/(…)) to first order
        let x = l / dp;
        let del = if x < 1e-4 {
            0.5 * l
        } else {
            let s = 1.0 + x;
            let q = 1.0 + x * x;
            dp * ((s * s * s - q * q.sqrt_of()) / (3.0 * x) - 1.0)
        };
        (d, c2, del)
    };
    let (d1, c1, g1) = one(a);
    let (d2, c2, g2) = one(b);
    let (d, c) = (d1 + d2, (c1 + c2).sqrt_of());
    let s = 2.0 * (a + b);
    let g = (g1 * g1 + g2 * g2).sqrt_of();
    2.0 * PI * d * s / (s / (s + 2.0 * g) + 8.0 * d / (c * s))
}

/// The collision efficiency of Long (1974) of a droplet that overtakes a
/// smaller one (radii in m).
#[inline]
pub fn collision_efficiency(a: f64, b: f64) -> f64 {
    let (big, small) = if a > b { (a, b) } else { (b, a) };
    // (radii in cm)
    let (big, small) = (100.0 * big, 100.0 * small);
    if big > 50e-4 {
        return 1.0;
    }
    (4.5e4 * big * big * (1.0 - 3e-4 / small)).clamp(1e-3, 1.0)
}

/// The rate β (m³/s) at which droplets of the radii `a` and `b` merge.
#[inline]
pub fn kernel(i: &CoagInput, a: f64, b: f64) -> f64 {
    if !(a > 0.0) || !(b > 0.0) {
        return 0.0;
    }
    let mut beta = if i.brownian { fuchs(i, a, b) } else { 0.0 };
    let s = a + b;
    let nu = i.mu / i.rho_g;
    // the squares of the rates of the shear and of the relative motion
    let mut q = 0.0;
    if i.eps > 0.0 {
        q += 8.0 * PI / 15.0 * s * s * s * s * s * s * i.eps / nu;
    }
    if a != b && (i.eps > 0.0 || i.g > 0.0) {
        let e = collision_efficiency(a, b);
        let mut w = 0.0;
        if i.eps > 0.0 {
            // (Du/Dt)² = 1.3 ε^(3/2) ν^(−1/2) per component (Batchelor 1951)
            let dt = (relaxation_time(i, a) - relaxation_time(i, b)) * (1.0 - i.rho_g / i.rho_l);
            w += 8.0 * PI * dt * dt * 1.3 * i.eps * (i.eps / nu).sqrt_of();
        }
        if i.g > 0.0 {
            let dv = fall_speed(i, a) - fall_speed(i, b);
            w += PI * PI * dv * dv;
        }
        q += w * s * s * s * s * e * e;
    }
    if q > 0.0 {
        beta += q.sqrt_of();
    }
    i.factor * beta
}

/// The sources of the moments dμ_k/dt (per volume and second) of the
/// droplets of `q` that merge at the rates `beta(i, j)` of its nodes, into
/// `out`; returns the merging events per volume and second (−dμ₀/dt).
pub fn sources(q: &Quadrature, beta: &[[f64; MAX_NODES]; MAX_NODES], out: &mut [f64]) -> f64 {
    out.fill(0.0);
    for i in 0..q.n {
        for j in 0..=i {
            // a pair of two nodes counts twice in the double sum
            let f = if i == j { 0.5 } else { 1.0 };
            let rate = f * q.w[i] * q.w[j] * beta[i][j];
            if !(rate > 0.0) {
                continue;
            }
            let (a, b) = (q.r[i], q.r[j]);
            let c = ((a * a * a + b * b * b).ln_of() / 3.0).exp_of();
            let (mut pa, mut pb, mut pc) = (1.0, 1.0, 1.0);
            for (k, o) in out.iter_mut().enumerate() {
                // (the volume, k = 3, is kept to the last bit)
                if k != 3 {
                    *o += rate * (pc - pa - pb);
                }
                pa *= a;
                pb *= b;
                pc *= c;
            }
        }
    }
    -out[0]
}

/// The rates β of the nodes of `q`.
pub fn node_kernels(i: &CoagInput, q: &Quadrature) -> [[f64; MAX_NODES]; MAX_NODES] {
    let mut b = [[0.0; MAX_NODES]; MAX_NODES];
    for m in 0..q.n {
        for n in 0..=m {
            b[m][n] = kernel(i, q.r[m], q.r[n]);
            b[n][m] = b[m][n];
        }
    }
    b
}

/// Wood's (1981) deposition velocity V⁺ = V/u_τ on a smooth vertical wall,
/// of the relaxation time `tau` in wall units, τ⁺ = τ u_τ²/ν, and the
/// Schmidt number `sc` = ν/D of the droplets' Brownian motion.
#[inline]
pub fn wood(tau: f64, sc: f64) -> f64 {
    let d = if sc > 0.0 {
        0.057 * (-2.0 / 3.0 * sc.ln_of()).exp_of()
    } else {
        0.0
    };
    if tau >= 270.0 {
        return 2.6 / tau.sqrt_of() * (1.0 - 50.0 / tau);
    }
    (d + 4.5e-4 * tau * tau).min(0.13)
}

/// The mean velocity of the pipe over its friction velocity, U/u_τ, in
/// the measurements behind [`wood`] (Liu and Agarwal 1974, Reynolds number
/// 50 000).
pub const PIPE_BULK: f64 = 20.0;

/// The deposition velocity over u_τ that belongs to the concentration at
/// the wall distance `y` (in wall units), from the `v` of [`wood`], which
/// belongs to the mean concentration of the pipe: the resistance of the
/// turbulent core between them, Sc_t (U⁺ − u⁺(y)) after the analogy of
/// momentum and mass, is in 1/V⁺ and the flow solver resolves it. At most
/// 1: droplets do not reach the wall faster than the eddies.
#[inline]
pub fn at_wall_distance(v: f64, y: f64, sc_t: f64) -> f64 {
    if !(v > 0.0) {
        return 0.0;
    }
    // the law of the wall, viscous below 11.06
    let u = if y > 11.06 {
        (9.8 * y).ln_of() / 0.41
    } else {
        y.max(0.0)
    };
    let r = 1.0 / v - sc_t * (PIPE_BULK - u).max(0.0);
    1.0 / r.max(1.0)
}

/// The velocity (m/s) at which droplets reach a wall: turbulent transport
/// `vt` ≥ 0 through the wall layer and the fall `vg` towards the wall
/// (negative: away from it).
#[inline]
pub fn wall_velocity(vt: f64, vg: f64) -> f64 {
    if !(vt > 0.0) {
        return vg.max(0.0);
    }
    let x = vg / vt;
    if x.abs() < 1e-6 {
        return vt * (1.0 + 0.5 * x);
    }
    if x > 700.0 {
        return vg;
    }
    if x < -700.0 {
        return 0.0;
    }
    vg / (1.0 - (-x).exp_of())
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use crate::nucleation::{moments_of, quadrature};
    use std::vec;
    use std::vec::Vec;

    /// Air at 298 K and 1 atm with water droplets.
    fn air() -> CoagInput {
        CoagInput {
            t: 298.15,
            mu: 1.84e-5,
            rho_g: 1.184,
            rho_l: 997.0,
            lambda: 67e-9,
            g: 0.0,
            eps: 0.0,
            brownian: true,
            factor: 1.0,
        }
    }

    fn mono(n: f64, r: f64) -> Quadrature {
        let mut q = Quadrature {
            n: 1,
            ..Default::default()
        };
        q.w[0] = n;
        q.r[0] = r;
        q
    }

    /// Integrates the moments under `beta(r_i, r_j)` to the time `t` by the
    /// midpoint rule, the number falling by at most 2 % per step.
    fn march(mu: &mut [f64], nodes: usize, t: f64, beta: &dyn Fn(f64, f64) -> f64) {
        let nm = mu.len();
        let rates = |m: &[f64]| {
            let q = quadrature(m, nodes);
            let mut b = [[0.0; MAX_NODES]; MAX_NODES];
            for i in 0..q.n {
                for j in 0..q.n {
                    b[i][j] = beta(q.r[i], q.r[j]);
                }
            }
            let mut s = vec![0.0; nm];
            sources(&q, &b, &mut s);
            s
        };
        let mut left = t;
        while left > 0.0 {
            let s = rates(mu);
            let h = left.min(0.02 * mu[0] / -s[0]);
            let half: Vec<f64> = mu.iter().zip(&s).map(|(m, s)| m + 0.5 * h * s).collect();
            let s = rates(&half);
            for (m, s) in mu.iter_mut().zip(&s) {
                *m += h * s;
            }
            left -= h;
        }
    }

    #[test]
    fn a_constant_kernel_follows_smoluchowski() {
        // N = N₀/(1 + β N₀ t/2), exact whatever the sizes
        let (n0, r, beta) = (1e12, 1e-6, 1e-14);
        for nodes in [2, 3] {
            let mut mu = vec![0.0; 2 * nodes];
            let mut q = mono(n0 * 0.5, r);
            q.n = 2;
            q.w[1] = n0 * 0.5;
            q.r[1] = 2.0 * r;
            moments_of(&q, &mut mu);
            let v0 = mu[3];
            let t = 2000.0;
            march(&mut mu, nodes, t, &|_, _| beta);
            let exact = n0 / (1.0 + 0.5 * beta * n0 * t);
            assert!((mu[0] / exact - 1.0).abs() < 2e-3, "{} {exact}", mu[0]);
            assert_eq!(mu[3], v0, "the liquid is kept");
        }
    }

    #[test]
    fn a_shear_kernel_closes_in_the_moments() {
        // Σ Σ w_i w_j (r_i + r_j)³ = 2 (μ₀ μ₃ + 3 μ₁ μ₂) holds for every
        // distribution, so the number rate of a turbulent shear is exact
        let i = CoagInput {
            brownian: false,
            eps: 1.0,
            ..air()
        };
        let mut q = mono(3e9, 4e-6);
        q.n = 2;
        q.w[1] = 1e9;
        q.r[1] = 4.0000001e-6;
        let mut m = [0.0; 4];
        moments_of(&q, &mut m);
        let mut s = [0.0; 4];
        sources(&q, &node_kernels(&i, &q), &mut s);
        let g = (i.eps / (i.mu / i.rho_g)).sqrt();
        let exact = -(8.0 * PI / 15.0_f64).sqrt() * g * (m[0] * m[3] + 3.0 * m[1] * m[2]);
        assert!((s[0] / exact - 1.0).abs() < 1e-6, "{} {exact}", s[0]);
        // equal droplets: the constant 1.30 of Saffman and Turner
        let b = kernel(&i, 4e-6, 4e-6);
        assert!((b / (1.30 * 8e-6_f64.powi(3) * g) - 1.0).abs() < 0.01);
    }

    #[test]
    fn brownian_rates_have_both_limits() {
        // large droplets: 8 k T/(3 μ) for equal ones (Smoluchowski)
        let i = CoagInput {
            lambda: 1e-12,
            ..air()
        };
        let cont = 8.0 * K_B * i.t / (3.0 * i.mu);
        // (the droplets' own mean free path still counts for 0.6 % at 5 µm
        // and falls with the radius)
        let b = fuchs(&i, 5e-6, 5e-6);
        assert!(b < cont && b > 0.99 * cont, "{b:e} {cont:e}");
        let b = fuchs(&i, 100e-6, 100e-6);
        assert!((b / cont - 1.0).abs() < 2e-3, "{b:e} {cont:e}");
        // (r_i + r_j)(1/r_i + 1/r_j) of unequal ones
        let b = fuchs(&i, 100e-6, 400e-6);
        let e = 2.0 * K_B * i.t / (3.0 * i.mu) * 5.0 * (1.0 + 1.0 / 4.0);
        assert!((b / e - 1.0).abs() < 2e-3, "{b:e} {e:e}");
        // tiny droplets: the kinetic theory, (r_i + r_j)² √(8π k T (1/m_i + 1/m_j))
        let i = CoagInput {
            lambda: 1e-3,
            ..air()
        };
        let (a, b) = (1e-9, 2e-9);
        let m = |r: f64| 4.0 / 3.0 * PI * i.rho_l * r * r * r;
        let e = (a + b) * (a + b) * (8.0 * PI * K_B * i.t * (1.0 / m(a) + 1.0 / m(b))).sqrt();
        let k = fuchs(&i, a, b);
        assert!((k / e - 1.0).abs() < 1e-3, "{k:e} {e:e}");
        // in between the rate of equal droplets has its maximum near 10 nm
        // radius, a few times that of large ones
        let i = air();
        let big = fuchs(&i, 5e-6, 5e-6);
        let mid = fuchs(&i, 10e-9, 10e-9);
        let tiny = fuchs(&i, 0.5e-9, 0.5e-9);
        assert!(mid / big > 2.5 && mid / big < 4.0, "{}", mid / big);
        assert!(tiny < mid);
    }

    #[test]
    fn brownian_coagulation_reaches_the_self_preserving_decay() {
        // The size distribution under the Brownian kernel of large droplets
        // forgets its start: dN/dt = −(2kT/3μ) α N² with α = 2.147
        // (Friedlander and Wang 1966), 7 % above the 2 of equal droplets.
        // The quadrature reaches it within 1 %
        let unit = |a: f64, b: f64| (a + b) * (1.0 / a + 1.0 / b);
        for nodes in [2, 3] {
            let mut mu = vec![0.0; 2 * nodes];
            let mut q = mono(0.5, 1.0);
            q.n = 2;
            q.w[1] = 0.5;
            q.r[1] = 1.3;
            moments_of(&q, &mut mu);
            march(&mut mu, nodes, 1000.0, &unit);
            let q = quadrature(&mu, nodes);
            let mut b = [[0.0; MAX_NODES]; MAX_NODES];
            for i in 0..q.n {
                for j in 0..q.n {
                    b[i][j] = unit(q.r[i], q.r[j]);
                }
            }
            let mut s = vec![0.0; 2 * nodes];
            sources(&q, &b, &mut s);
            let alpha = -s[0] / (mu[0] * mu[0]);
            assert!((alpha / 2.147 - 1.0).abs() < 0.01, "{nodes} nodes: {alpha}");
        }
    }

    #[test]
    fn droplets_fall_at_the_measured_speeds() {
        // Gunn and Kinzer (1949) and Beard (1976), water drops in air at
        // 20 °C and 1 atm: 0.27 m/s at 0.1 mm diameter is the smallest of
        // their table; Stokes with slip below
        let i = CoagInput { g: 9.81, ..air() };
        let v = fall_speed(&i, 50e-6);
        assert!((v / 0.27 - 1.0).abs() < 0.1, "{v}");
        let v = fall_speed(&i, 5e-6);
        let stokes = 2.0 / 9.0 * (i.rho_l - i.rho_g) * 9.81 * 25e-12 / i.mu;
        assert!(v > stokes && v < 1.03 * stokes, "{v} {stokes}");
        assert_eq!(fall_speed(&air(), 5e-6), 0.0);
    }

    #[test]
    fn the_larger_droplet_sweeps_the_smaller_with_its_efficiency() {
        // pure gravity: π (r_i + r_j)² |ΔV| E
        let i = CoagInput {
            g: 9.81,
            brownian: false,
            ..air()
        };
        let (a, b) = (20e-6, 10e-6);
        let e = collision_efficiency(a, b);
        assert!((e - 4.5e4 * 4e-6 * 0.7).abs() < 1e-12, "{e}");
        let k = kernel(&i, a, b);
        let x = PI * 900e-12 * (fall_speed(&i, a) - fall_speed(&i, b)) * e;
        assert!((k / x - 1.0).abs() < 1e-12, "{k:e} {x:e}");
        // droplets below 3 µm radius are swept around, equal ones never meet
        assert_eq!(collision_efficiency(10e-6, 2e-6), 1e-3);
        assert_eq!(kernel(&i, a, a), 0.0);
        assert_eq!(collision_efficiency(60e-6, 10e-6), 1.0);
    }

    #[test]
    fn deposition_velocities_of_wood() {
        // the three regimes: diffusion, impaction, moderated by inertia
        let d = wood(1e-3, 1e6);
        assert!((d / (0.057e-4 + 4.5e-10) - 1.0).abs() < 1e-9, "{d:e}");
        assert!((wood(5.0, 1e7) / 0.01125 - 1.0).abs() < 1e-3);
        assert_eq!(wood(50.0, 1e7), 0.13);
        // both pieces meet at τ⁺ = 270 within 2 %
        assert!((wood(270.0, 1e7) / 0.13 - 1.0).abs() < 0.02);
        assert!(wood(1000.0, 1e7) < 0.08);
    }

    #[test]
    fn the_core_of_the_pipe_is_taken_off_the_deposition() {
        // small rates hardly change, the plateau near y⁺ = 40 grows from
        // 0.13 to about a quarter of u_τ; never above u_τ, none without
        assert!((at_wall_distance(1e-3, 40.0, 0.7) / 1e-3 - 1.0).abs() < 5e-3);
        let v = at_wall_distance(0.13, 40.0, 0.7);
        assert!(v > 0.2 && v < 0.3, "{v}");
        assert_eq!(at_wall_distance(0.13, 1.0, 0.7), 1.0);
        assert_eq!(at_wall_distance(0.0, 40.0, 0.7), 0.0);
        // beyond the mean velocity nothing is taken off
        assert!((at_wall_distance(0.13, 1e4, 0.7) - 0.13).abs() < 1e-12);
    }

    #[test]
    fn gravity_and_turbulence_share_the_wall_layer() {
        let v = 1e-3;
        // a vertical wall, a floor under heavy droplets, a ceiling
        assert_eq!(wall_velocity(v, 0.0), v);
        assert!((wall_velocity(v, 1.0) - 1.0).abs() < 1e-12);
        assert!(wall_velocity(v, -0.02) < 1e-9);
        // floor less ceiling is the fall itself (the exact solution)
        for g in [1e-10, 1e-4, 3e-3] {
            let d = wall_velocity(v, g) - wall_velocity(v, -g);
            assert!((d / g - 1.0).abs() < 1e-6, "{g}: {d}");
        }
        // no turbulence: the fall alone
        assert_eq!(wall_velocity(0.0, 0.01), 0.01);
        assert_eq!(wall_velocity(0.0, -0.01), 0.0);
    }
}
