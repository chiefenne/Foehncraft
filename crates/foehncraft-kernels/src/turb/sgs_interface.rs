//! The subgrid terms of large-eddy simulation with an interface (step 38,
//! LM3, D490 and D491): two fluids by the volume of fluid with the volume
//! fraction α of phase 1, filtered over the cell size Δ.
//!
//! The filtered equations have two terms that a single fluid does not have
//! (Labourasse et al., Int. J. Multiphase Flow 33, 1–39 (2007)): the
//! subgrid flux of the volume fraction τ_α = (αu)‾ − ᾱū and the subgrid
//! part of the surface tension σ((κ n δ)‾ − κ̄ n̄ δ̄).
//!
//! **Scale similarity** (tested against resolved simulations by
//! Hasslberger, Ketterl & Klein, Flow Turb. Combust. 105, 1075 (2020)): the
//! term between the grid filter and a second filter ⟨·⟩, scaled to the grid
//! filter. ⟨·⟩ is the volume mean over the cell and its face neighbours,
//! the test filter of [`super::sgs_dynamic`]. To leading order the term of
//! a filter is its second moment per direction times ∇α·∇u, so the scale is
//!
//!   s = (Δ²/12)/(m/3),
//!
//! Δ²/12 the moment of the box filter Δ and m the second moment of the
//! stencil over its three directions: 0.29 on a hexahedral mesh, no
//! constant to fit. The surface-tension term takes the mean weighted with
//! |∇α̃| (their surface-weighted filter).
//!
//! **Bimodal** (their algebraic model of the Bray–Moss–Libby form
//! α(1 − α)): each phase is on its own side of a plane through the cell.
//! The centroids of the two parts of a cell cut by a plane across n are Δ/2
//! apart, for every α, so a linear velocity gives exactly
//!
//!   τ_α = ½ α(1 − α) Δ (n·∇)u.
//!
//! **One-equation model** (Yoshizawa & Horiuti, J. Phys. Soc. Jpn 54, 2834
//! (1985)): ν = C_k Δ √k and ε = C_ε k^{3/2}/Δ with the transport equation
//! of the subgrid kinetic energy k, whose sources take the work of the
//! subgrid surface tension and of gravity on the subgrid flux of mass.

use super::invariants::{Tensor, contract, strain_rotation, trace};
use foehncraft_core::Real;

/// No subgrid flux of the volume fraction.
pub const FLUX_NONE: u32 = 0;
/// Scale similarity.
pub const FLUX_SIMILARITY: u32 = 1;
/// Two uniform phases at a plane.
pub const FLUX_BIMODAL: u32 = 2;

/// C_k of ν = C_k Δ √k (Yoshizawa & Horiuti 1985 as used for the
/// Kolmogorov spectrum).
pub const C_K: f64 = 0.094;
/// C_ε of ε = C_ε k^{3/2}/Δ.
pub const C_EPSILON: f64 = 1.048;
/// The coefficient of the bimodal flux: the plane and the linear velocity
/// give it (see the module text).
pub const C_BIMODAL: f64 = 0.5;

/// The scale s = (Δ²/12)/(m/3) from a stencil of second moment `m2` to the
/// box filter of width `delta`; 0 for a cell without neighbours.
#[inline(always)]
pub fn similarity_scale<T: Real>(delta: T, m2: T) -> T {
    if m2 > T::ZERO {
        T::from_f64(0.25) * delta * delta / m2
    } else {
        T::ZERO
    }
}

/// τ_α of the bimodal model with the coefficient `c` from α, the gradient
/// `ga` of the (smoothed) α with its norm `gn` (below `tiny`: no
/// interface) and the velocity gradient `g` (g_ij = ∂u_i/∂x_j).
#[inline(always)]
pub fn bimodal_flux<T: Real>(
    c: T,
    alpha: T,
    ga: [T; 3],
    gn: T,
    tiny: T,
    delta: T,
    g: &Tensor<T>,
) -> [T; 3] {
    if gn <= tiny {
        return [T::ZERO; 3];
    }
    let a = c * (alpha * (T::ONE - alpha)).max_of(T::ZERO) * delta / gn;
    [
        a * (g[0][0] * ga[0] + g[0][1] * ga[1] + g[0][2] * ga[2]),
        a * (g[1][0] * ga[0] + g[1][1] * ga[1] + g[1][2] * ga[2]),
        a * (g[2][0] * ga[0] + g[2][1] * ga[1] + g[2][2] * ga[2]),
    ]
}

/// The factor of the subgrid viscosity near the interface,
/// f = 1 − exp(−(d/(C Δ))²) with the distance d = |α̃ − ½|/|∇α̃| to the
/// interface; with `side` = 0 on both sides, 1 in phase 1 only, 2 in phase
/// 2 only (the factor weighted with the share of that phase).
#[inline(always)]
pub fn damping<T: Real>(c: T, side: u32, alpha: T, alpha_s: T, gn: T, delta: T) -> T {
    let h = T::from_f64(0.5);
    // (without a gradient the interface is far away)
    let x = (alpha_s - h).abs() / (c * delta * gn).max_of(T::from_f64(1e-30));
    let f = if x > T::from_f64(6.0) {
        T::ONE
    } else {
        T::ONE - (-(x * x)).exp_of()
    };
    let w = match side {
        1 => alpha,
        2 => T::ONE - alpha,
        _ => T::ONE,
    };
    T::ONE - w * (T::ONE - f)
}

/// ν = C_k Δ √k.
#[inline(always)]
pub fn k_viscosity<T: Real>(ck: T, delta: T, k: T) -> T {
    ck * delta * k.max_of(T::ZERO).sqrt_of()
}

/// 2 S:S of the traceless strain rate of `g`.
#[inline(always)]
pub fn strain_squared<T: Real>(g: &Tensor<T>) -> T {
    let (mut s, _) = strain_rotation(g);
    let t = trace(&s) * T::from_f64(1.0 / 3.0);
    s[0][0] -= t;
    s[1][1] -= t;
    s[2][2] -= t;
    T::from_f64(2.0) * contract(&s, &s)
}

/// k where production and dissipation balance, (C_k/C_ε) Δ² 2S:S: the
/// start of the equation from the resolved field.
#[inline(always)]
pub fn k_equilibrium<T: Real>(ck: T, ce: T, delta: T, s2: T) -> T {
    ck / ce * delta * delta * s2
}

/// The sources (S_u ≥ 0 in m²/s³, S_p ≤ 0 in 1/s) of the equation of k:
/// the production ν 2S:S, the dissipation C_ε k^{3/2}/Δ, and the work
/// `power` (W/kg) that subgrid surface tension and gravity do, implicit
/// where it takes from k.
#[inline(always)]
pub fn k_sources<T: Real>(ce: T, delta: T, k: T, floor: T, nu: T, s2: T, power: T) -> (T, T) {
    let k = k.max_of(floor);
    let su = nu * s2 + power.max_of(T::ZERO);
    let sp = -ce * k.sqrt_of() / delta + power.min_of(T::ZERO) / k;
    (su, sp)
}

/// The share (0 to 1) of an interface face between cells of the volume
/// fractions `p` and `n`: 1 where one of them is half full or the two
/// differ by 1.
#[inline(always)]
pub fn interface_share<T: Real>(p: T, n: T) -> T {
    let four = T::from_f64(4.0);
    let m = |a: T| four * a * (T::ONE - a);
    m(p).max_of(m(n))
        .max_of((p - n).abs())
        .max_of(T::ZERO)
        .min_of(T::ONE)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The mean of `f` over the box [−h/2, h/2]³ by the midpoint rule.
    fn mean(h: f64, f: &dyn Fn([f64; 3]) -> f64) -> f64 {
        const N: usize = 40;
        let x = |i: usize| ((i as f64 + 0.5) / N as f64 - 0.5) * h;
        let mut s = 0.0;
        for i in 0..N {
            for j in 0..N {
                for k in 0..N {
                    s += f([x(i), x(j), x(k)]);
                }
            }
        }
        s / (N * N * N) as f64
    }

    #[test]
    fn the_bimodal_flux_is_exact_for_a_plane_in_a_linear_velocity() {
        let g = [[0.4, -0.3, 0.2], [1.1, 0.5, 0.0], [0.7, 0.1, -0.9]];
        let u = |x: [f64; 3], i: usize| {
            g[i][0] * x[0] + g[i][1] * x[1] + g[i][2] * x[2] + [2.0, -1.0, 0.5][i]
        };
        let h = 0.1;
        // phase 1 above x = c: α = 0.75 and 0.5
        for (cut, alpha) in [(-0.025, 0.75), (0.0, 0.5)] {
            let ind = |x: [f64; 3]| if x[0] > cut { 1.0 } else { 0.0 };
            let a = mean(h, &ind);
            assert!((a - alpha).abs() < 1e-12);
            let t = bimodal_flux(C_BIMODAL, alpha, [3.0, 0.0, 0.0], 3.0, 1e-9, h, &g);
            for (i, t) in t.iter().enumerate() {
                let exact = mean(h, &|x| ind(x) * u(x, i)) - a * mean(h, &|x| u(x, i));
                assert!((t - exact).abs() < 1e-12, "{i}: {t} {exact}");
            }
        }
        assert_eq!(
            bimodal_flux(C_BIMODAL, 0.5, [0.0; 3], 0.0, 1e-9, h, &g),
            [0.0; 3]
        );
    }

    #[test]
    fn the_similarity_scale_gives_the_term_of_the_box_filter() {
        // α and u linear: (αu)‾ − ᾱū = Δ²/12 ∇α·∇u, by the stencil mean
        // over a cell and its six neighbours at h, scaled
        let h = 0.2f64;
        let (a, u) = ([0.3, 0.1, -0.2], [1.0, 2.0, 0.5]);
        let mut pts = [[0.0f64; 3]; 7];
        for d in 0..3 {
            pts[1 + 2 * d][d] = -h;
            pts[2 + 2 * d][d] = h;
        }
        let dot = |a: [f64; 3], x: [f64; 3]| a[0] * x[0] + a[1] * x[1] + a[2] * x[2];
        let m = |f: &dyn Fn([f64; 3]) -> f64| pts.iter().map(|&x| f(x)).sum::<f64>() / 7.0;
        let diff = m(&|x| dot(a, x) * dot(u, x)) - m(&|x| dot(a, x)) * m(&|x| dot(u, x));
        let s = similarity_scale(h, m(&|x| dot(x, x)));
        assert!((s - 7.0 / 24.0).abs() < 1e-14);
        assert!((s * diff - h * h / 12.0 * dot(a, u)).abs() < 1e-15);
        assert_eq!(similarity_scale(h, 0.0), 0.0);
    }

    #[test]
    fn the_damping_is_zero_at_the_interface_and_one_away_from_it() {
        assert_eq!(damping(1.0, 0, 0.5, 0.5, 10.0, 0.1), 0.0);
        assert_eq!(damping(1.0, 0, 1.0, 1.0, 0.0, 0.1), 1.0);
        let f = damping(1.0, 0, 0.8, 0.8, 5.0, 0.1);
        assert!((f - (1.0 - (-0.36f64).exp())).abs() < 1e-14);
        // one side only: the share of the other phase keeps its viscosity
        assert_eq!(damping(1.0, 1, 0.25, 0.5, 5.0, 0.1), 0.75);
        assert_eq!(damping(1.0, 2, 0.25, 0.5, 5.0, 0.1), 0.25);
    }

    #[test]
    fn the_sources_of_k_balance_at_its_equilibrium() {
        let g = [[0.3, 1.0, -0.2], [0.4, -0.5, 0.7], [-0.6, 0.1, 0.2]];
        let (d, s2) = (0.05, strain_squared(&g));
        let k = k_equilibrium(C_K, C_EPSILON, d, s2);
        let nu = k_viscosity(C_K, d, k);
        let (su, sp) = k_sources(C_EPSILON, d, k, 1e-20, nu, s2, 0.0);
        assert!(su > 0.0 && (su + sp * k).abs() < 1e-14 * su);
        // the Smagorinsky constant of this balance: C_s² = C_k (C_k/C_ε)^½
        let cs = (nu / (d * d * s2.sqrt())).sqrt();
        assert!((cs - 0.168).abs() < 1e-3, "{cs}");
        // work taken from k is implicit, work given explicit
        let (a, b) = k_sources(C_EPSILON, d, k, 1e-20, nu, s2, -1.0);
        assert!(a == su && (b * k - sp * k + 1.0).abs() < 1e-14);
        let (a, b) = k_sources(C_EPSILON, d, k, 1e-20, nu, s2, 1.0);
        assert!((a - su - 1.0).abs() < 1e-15 && b == sp);
    }

    #[test]
    fn the_interface_share_of_a_face() {
        assert_eq!(interface_share(1.0, 1.0), 0.0);
        assert_eq!(interface_share(1.0, 0.0), 1.0);
        assert_eq!(interface_share(0.5, 0.0), 1.0);
        assert!((interface_share(0.99f64, 1.0) - 0.0396).abs() < 1e-12);
    }
}
