//! The dynamic procedure of the subgrid models (step 37, item 7 of the
//! LES list, P17 of step 21): the coefficient C of ν = C Δ² 𝒟(g) of every
//! model of [`super::sgs`] from the resolved field itself.
//!
//! The model gives the deviatoric subgrid stress τᵈ_ij = −2 C Δ² 𝒟(g) S_ij
//! at the grid filter Δ and −2 C Δ̂² 𝒟(ĝ) Ŝ_ij at a test filter Δ̂ > Δ
//! (ˆ: the test filter). The identity of Germano, Piomelli, Moin & Cabot
//! (Phys. Fluids A 3, 1760 (1991)), L_ij = T_ij − τ̂_ij, with the resolved
//! stress of the scales between the two filters
//!
//!   L_ij = (u_i u_j)ˆ − û_i û_j,
//!
//! gives Lᵈ_ij = C M_ij with
//!
//!   M_ij = 2 [ (Δ² 𝒟 S_ij)ˆ − Δ̂² 𝒟(ĝ) Ŝ_ij ],
//!
//! the filter width inside the test filter on a mesh of varying cells. The
//! least-squares solution of Lilly (Phys. Fluids A 4, 633 (1992)) is
//! C = ⟨L_ij M_ij⟩/⟨M_ij M_ij⟩ with ⟨·⟩ an average (over the volume,
//! homogeneous planes, the test-filter stencil, or along the path lines,
//! [`lagrangian`]); M is traceless, so L_ij M_ij = Lᵈ_ij M_ij.
//!
//! The test filter of a polyhedral mesh is the volume-weighted mean over
//! the cell and its face neighbours (the periodic partners included). Its
//! width follows from its second moment m = Σ V_k |x_k − x̄|²/Σ V_k about
//! the weighted centroid x̄ of the stencil: a top hat of the same variance
//! per direction (m/3) has the width Δ_f = (4 m)^{1/2}, and the variances
//! of the grid filter and the discrete filter add, so
//!
//!   Δ̂² = Δ² + 4 m,
//!
//! α = Δ̂/Δ ≈ 2.10 on a uniform hexahedral mesh (6 neighbours at h). The
//! velocity gradient is filtered with the velocity (ĝ = (g)ˆ, which
//! commutes with the gradient on a uniform mesh).

use super::invariants::{Tensor, strain_rotation, trace};
use super::sgs::operator;
use foehncraft_core::Real;

/// The number of cell quantities of the test filter.
pub const N: usize = 24;
/// u_i at [U, U + 3).
pub const U: usize = 0;
/// u_i u_j at [UU, UU + 6) in the order xx, yy, zz, xy, xz, yz.
pub const UU: usize = 3;
/// Δ² 𝒟(g) S_ij at [DS, DS + 6), the order of `UU`.
pub const DS: usize = 9;
/// g_ij at [G, G + 9), row-major.
pub const G: usize = 15;

/// The index pairs of the symmetric components.
pub const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The traceless strain rate of `g`.
#[inline(always)]
fn deviatoric_strain<T: Real>(g: &Tensor<T>) -> Tensor<T> {
    let (mut s, _) = strain_rotation(g);
    let t = trace(&s) * T::from_f64(1.0 / 3.0);
    s[0][0] -= t;
    s[1][1] -= t;
    s[2][2] -= t;
    s
}

/// The quantities of a cell for the test filter: u, u u, Δ² 𝒟(g) S
/// (with the traceless S) and g, from the velocity `u`, its gradient `g`
/// (g_ij = ∂u_i/∂x_j) and the filter width `delta` of the cell.
#[inline(always)]
pub fn inputs<T: Real>(model: u32, delta: T, u: [T; 3], g: &Tensor<T>) -> [T; N] {
    let mut q = [T::ZERO; N];
    q[U] = u[0];
    q[U + 1] = u[1];
    q[U + 2] = u[2];
    let s = deviatoric_strain(g);
    let d = delta * delta * operator(model, g);
    let mut k = 0;
    while k < 6 {
        let (i, j) = PAIRS[k];
        q[UU + k] = u[i] * u[j];
        q[DS + k] = d * s[i][j];
        k += 1;
    }
    let mut i = 0;
    while i < 3 {
        let mut j = 0;
        while j < 3 {
            q[G + 3 * i + j] = g[i][j];
            j += 1;
        }
        i += 1;
    }
    q
}

/// L_ij M_ij and M_ij M_ij of the Germano identity from the test-filtered
/// quantities `q` ([`inputs`] filtered) and Δ̂² of the cell.
#[inline(always)]
pub fn germano<T: Real>(model: u32, q: &[T; N], delta_hat2: T) -> (T, T) {
    let mut gh = [[T::ZERO; 3]; 3];
    let mut i = 0;
    while i < 3 {
        let mut j = 0;
        while j < 3 {
            gh[i][j] = q[G + 3 * i + j];
            j += 1;
        }
        i += 1;
    }
    let sh = deviatoric_strain(&gh);
    let dh = delta_hat2 * operator(model, &gh);
    let two = T::from_f64(2.0);
    let (mut lm, mut mm) = (T::ZERO, T::ZERO);
    let mut k = 0;
    while k < 6 {
        let (i, j) = PAIRS[k];
        let m = two * (q[DS + k] - dh * sh[i][j]);
        let l = q[UU + k] - q[U + i] * q[U + j];
        // the off-diagonal components count twice
        let w = if k < 3 { T::ONE } else { two };
        lm += w * l * m;
        mm += w * m * m;
        k += 1;
    }
    (lm, mm)
}

/// The coefficient C = lm/mm, 0 where mm ≤ 0, clipped to [0, `cmax`].
#[inline(always)]
pub fn coefficient<T: Real>(lm: T, mm: T, cmax: T) -> T {
    if mm > T::ZERO {
        (lm / mm).max_of(T::ZERO).min_of(cmax)
    } else {
        T::ZERO
    }
}

/// The relaxation of the Lagrangian averages of Meneveau, Lund & Cabot
/// (J. Fluid Mech. 319, 353–385 (1996)) over one time step `dt`:
///
///   I^{n+1} = ε (L:M)^{n+1} + (1 − ε) I*,  ε = (Δt/T)/(1 + Δt/T),
///   T = θ Δ (I*_LM I*_MM)^{−1/8},  θ = 1.5,
///
/// with I* the averages of the last step carried along the path lines to
/// the cell ([`upwind`]); I_LM ≥ 0 (their clipping). Where I*_LM = 0 the
/// time scale would stay infinite and the cell would keep C = 0: T takes
/// I*_LM ≥ 10⁻³ I*_MM (C ≥ 10⁻³ in T only). Returns (I_LM, I_MM).
#[inline(always)]
pub fn lagrangian<T: Real>(
    lm: T,
    mm: T,
    ilm_star: T,
    imm_star: T,
    delta: T,
    dt: T,
    theta: T,
) -> (T, T) {
    let prod = ilm_star.max_of(T::from_f64(1e-3) * imm_star) * imm_star;
    let eps = if prod > T::ZERO && delta > T::ZERO {
        // T = θ Δ prod^{−1/8}
        let t = theta * delta * (T::from_f64(-0.125) * prod.ln_of()).exp_of();
        let x = dt / t;
        x / (T::ONE + x)
    } else {
        T::ONE
    };
    let ilm = (eps * lm + (T::ONE - eps) * ilm_star).max_of(T::ZERO);
    let imm = (eps * mm + (T::ONE - eps) * imm_star).max_of(T::ZERO);
    (ilm, imm)
}

/// The value of the last step at the foot of the path line through a cell
/// of volume `v`: one point-Jacobi sweep of the implicit upwind transport
/// over `dt`, I* = (I_P + (Δt/V) Σ_in |Q_f| I_N)/(1 + (Δt/V) Σ_in |Q_f|),
/// with `inflow` = Σ_in |Q_f| (m³/s) and `inflow_value` = Σ_in |Q_f| I_N
/// over the faces with inflow (volume flux Q_f into the cell). A convex
/// combination of the cell's and its upstream neighbours' values for every
/// Courant number: positive and bounded.
#[inline(always)]
pub fn upwind<T: Real>(i_p: T, inflow: T, inflow_value: T, v: T, dt: T) -> T {
    let k = dt / v;
    (i_p + k * inflow_value) / (T::ONE + k * inflow)
}

#[cfg(test)]
mod tests {
    use super::super::sgs::{SIGMA, SMAGORINSKY, static_coefficient};
    use super::*;

    /// The quantities of a linear field u = u₀ + g x at `x`.
    fn at(model: u32, delta: f64, g: &Tensor<f64>, u0: [f64; 3], x: [f64; 3]) -> [f64; N] {
        let mut u = u0;
        for i in 0..3 {
            for j in 0..3 {
                u[i] += g[i][j] * x[j];
            }
        }
        inputs(model, delta, u, g)
    }

    /// The test filter over a cell and its six neighbours at ±h of a
    /// uniform hexahedral mesh (equal volumes) and its Δ̂².
    fn filtered(model: u32, h: f64, g: &Tensor<f64>, u0: [f64; 3]) -> ([f64; N], f64) {
        let mut pts = [[0.0; 3]; 7];
        for d in 0..3 {
            pts[1 + 2 * d][d] = -h;
            pts[2 + 2 * d][d] = h;
        }
        let mut q = [0.0; N];
        for x in &pts {
            let v = at(model, h, g, u0, *x);
            for k in 0..N {
                q[k] += v[k] / pts.len() as f64;
            }
        }
        let m: f64 = pts
            .iter()
            .map(|x| x.iter().map(|a| a * a).sum::<f64>())
            .sum::<f64>()
            / pts.len() as f64;
        (q, h * h + 4.0 * m)
    }

    #[test]
    fn the_filter_ratio_of_a_hexahedral_stencil_is_about_two() {
        let (_, dh2) = filtered(SIGMA, 1.0, &[[0.0; 3]; 3], [0.0; 3]);
        assert!(((dh2).sqrt() - (1.0f64 + 24.0 / 7.0).sqrt()).abs() < 1e-14);
        assert!((dh2.sqrt() - 2.104).abs() < 1e-3);
    }

    #[test]
    fn a_linear_field_has_the_resolved_stress_of_its_gradient() {
        // L_ij of a linear field over the stencil: the variance term
        // Σ_k w_k g_ik g_jk x_k² (the gradient model of the filter)
        let g = [[0.1, 1.0, 0.0], [0.0, -0.3, 0.2], [0.5, 0.0, 0.2]];
        let (q, _) = filtered(SMAGORINSKY, 0.1, &g, [1.0, 2.0, 3.0]);
        let w = 2.0 * 0.01 / 7.0; // Σ_k w_k x_k,d² per direction d
        for (k, &(i, j)) in PAIRS.iter().enumerate() {
            let l = q[UU + k] - q[U + i] * q[U + j];
            let e: f64 = (0..3).map(|d| g[i][d] * g[j][d] * w).sum();
            assert!((l - e).abs() < 1e-14, "{k}: {l} {e}");
        }
    }

    #[test]
    fn a_uniform_gradient_gives_m_of_the_two_filter_widths() {
        // in a uniform gradient, (Δ²𝒟S)ˆ = Δ²𝒟S and ĝ = g: M = 2Δ²𝒟S(1 − α²)
        let g = [[0.3, 1.0, -0.2], [0.4, -0.5, 0.7], [-0.6, 0.1, 0.2]];
        let (q, dh2) = filtered(SMAGORINSKY, 0.1, &g, [0.0; 3]);
        let s = deviatoric_strain(&g);
        let d = operator(SMAGORINSKY, &g);
        let (_, mm) = germano(SMAGORINSKY, &q, dh2);
        let mut e = 0.0;
        for (k, &(i, j)) in PAIRS.iter().enumerate() {
            let m = 2.0 * (0.01 - dh2) * d * s[i][j];
            e += if k < 3 { m * m } else { 2.0 * m * m };
        }
        assert!((mm - e).abs() < 1e-12 * e, "{mm} {e}");
    }

    #[test]
    fn the_coefficient_recovers_a_model_that_produced_the_stress() {
        // a stress L = C M built in: C comes back exactly
        let g = [[0.3, 1.0, -0.2], [0.4, -0.5, 0.7], [-0.6, 0.1, 0.2]];
        let (mut q, dh2) = filtered(SIGMA, 0.1, &g, [0.0; 3]);
        for k in 0..6 {
            let (i, j) = PAIRS[k];
            q[UU + k] = q[U + i] * q[U + j];
        }
        let (lm0, mm) = germano(SIGMA, &q, dh2);
        assert!(lm0.abs() < 1e-14);
        let c = static_coefficient(SIGMA, 1.35);
        let gh: Tensor<f64> = g;
        let sh = deviatoric_strain(&gh);
        let dhv = dh2 * operator(SIGMA, &gh);
        for k in 0..6 {
            let (i, j) = PAIRS[k];
            q[UU + k] += c * 2.0 * (q[DS + k] - dhv * sh[i][j]);
        }
        let (lm, mm2) = germano(SIGMA, &q, dh2);
        assert!((mm2 - mm).abs() < 1e-14 * mm);
        assert!((coefficient(lm, mm, 1e9) - c).abs() < 1e-12 * c);
        assert_eq!(coefficient(-1.0, 2.0, 1.0), 0.0);
        assert_eq!(coefficient(1.0, 0.0, 1.0), 0.0);
        assert_eq!(coefficient(3.0, 1.0, 2.0), 2.0);
    }

    #[test]
    fn lagrangian_relaxation_and_upwind_are_bounded() {
        // ε → 1 for Δt ≫ T, → 0 for Δt ≪ T
        let (a, b) = lagrangian(2.0, 4.0, 1.0, 1.0, 1.0, 1e6, 1.5);
        assert!((a - 2.0).abs() < 1e-3 && (b - 4.0).abs() < 1e-3);
        let (a, b) = lagrangian(2.0, 4.0, 1.0, 1.0, 1.0, 1e-9, 1.5);
        assert!((a - 1.0).abs() < 1e-8 && (b - 1.0).abs() < 1e-8);
        // T = 1.5 Δ (I_LM I_MM)^{−1/8}: Δt = T gives ε = ½
        let t = 1.5 * 0.2 * (0.5f64 * 2.0).powf(-0.125);
        let (a, _) = lagrangian(1.0, 2.0, 0.5, 2.0, 0.2, t, 1.5);
        assert!((a - 0.75).abs() < 1e-12, "{a}");
        // negative L:M clips at zero; zero averages take the new values
        assert_eq!(lagrangian(-5.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.5).0, 0.0);
        assert_eq!(lagrangian(3.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.5), (3.0, 1.0));
        // upwind: convex, the cell value without inflow, the upstream
        // value for a large Courant number
        assert_eq!(upwind(2.0, 0.0, 0.0, 1.0, 1.0), 2.0);
        assert!((upwind(2.0, 1.0, 5.0, 1.0, 1e9) - 5.0).abs() < 1e-8);
        let v = upwind(2.0, 3.0, 3.0 * 4.0, 1.0, 0.1);
        assert!(v > 2.0 && v < 4.0);
    }
}
