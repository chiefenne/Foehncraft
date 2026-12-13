//! Hybrid RANS-LES on the k-ω SST model (step 37, LES3, D482), per cell,
//! generic over [`foehncraft_core::Real`].
//!
//! The destruction of k, β* k ω = k^{3/2}/l_RANS with l_RANS = √k/(β* ω),
//! becomes k^{3/2}/l_hyb: the implicit coefficient S_p = −β* ω of the k
//! equation is multiplied by F = l_RANS/l_hyb ≥ 1.
//!
//! - DDES, the SST form of Gritskevich, Garbaruk, Schütze & Menter (Flow
//!   Turb. Combust. 88, 431–449 (2012)) of the delayed DES of Spalart et
//!   al. (2006): l_hyb = l_RANS − f_d max(0, l_RANS − C_DES Δ),
//!   f_d = 1 − tanh((C_d1 r_d)^C_d2), r_d = (ν_t + ν)/(κ² d² √(½(S² + Ω²))),
//!   C_d1 = 20, C_d2 = 3, C_DES = 0.78 F₁ + 0.61 (1 − F₁).
//! - IDDES (Shur, Spalart, Strelets & Travin, Int. J. Heat Fluid Flow 29,
//!   1638–1649 (2008), with the SST constants of Gritskevich et al. 2012):
//!   l_hyb = f̃_d (1 + f_e) l_RANS + (1 − f̃_d) C_DES Δ with the
//!   wall-modified Δ = min(max(C_w d, C_w h_max, h_wn), h_max), C_w = 0.15,
//!   f̃_d = max(1 − f_dt, f_B), f_dt = 1 − tanh((C_dt1 r_dt)^C_dt2),
//!   r_dt = ν_t/(κ² d² √(½(S² + Ω²))), C_dt1 = 20, C_dt2 = 3,
//!   f_B = min(2 e^{−9α²}, 1), α = 0.25 − d/h_max, and the elevating
//!   function f_e = max(f_e1 − 1, 0) f_e2, f_e1 = 2 e^{−11.09α²} (α ≥ 0)
//!   or 2 e^{−9α²}, f_e2 = 1 − max(f_t, f_l), f_t = tanh((c_t² r_dt)³),
//!   f_l = tanh((c_l² r_dl)^10), r_dl = ν/(κ² d² √(½(S² + Ω²))),
//!   c_t = 1.87, c_l = 5.
//!
//! The length Δ of DDES is given per cell (the largest extent, or the
//! shear-layer-adapted Δ_SLA of the host); IDDES builds its own from the
//! wall distance, the largest extent h_max and the smallest h_wn.

use super::invariants::{Tensor, s2_omega2};
use foehncraft_core::Real;

/// No hybrid model (RANS).
pub const OFF: u32 = 0;
/// DDES.
pub const DDES: u32 = 1;
/// IDDES.
pub const IDDES: u32 = 2;

const KAPPA: f64 = 0.41;

/// The inputs of one cell.
#[derive(Clone, Copy, Debug)]
pub struct HybridInputs<T> {
    /// k.
    pub k: T,
    /// ω.
    pub w: T,
    /// F₁ of SST.
    pub f1: T,
    /// ν_t of SST.
    pub nu_t: T,
    /// ν.
    pub nu: T,
    /// Wall distance (+∞ without walls).
    pub d: T,
    /// Velocity gradient.
    pub grad_u: Tensor<T>,
    /// Δ of DDES (the largest extent or Δ_SLA).
    pub delta: T,
    /// The largest extent h_max of the cell (IDDES).
    pub h_max: T,
    /// The smallest extent of the cell, the wall-normal step h_wn of IDDES.
    pub h_min: T,
}

/// The factor F ≥ 1 of the destruction of k, the LES-mode indicator
/// (1 − f_d for DDES, 1 − f̃_d for IDDES: 0 in RANS mode, 1 in LES mode)
/// and the length Δ used.
#[inline(always)]
pub fn destruction<T: Real>(mode: u32, beta_star: f64, i: &HybridInputs<T>) -> (T, T, T) {
    let f = T::from_f64;
    if mode == OFF {
        return (T::ONE, T::ZERO, i.delta);
    }
    let w = i.w.max_of(f(1e-300));
    let l_rans = i.k.max_of(T::ZERO).sqrt_of() / (f(beta_star) * w);
    let c_des = i.f1 * f(0.78) + (T::ONE - i.f1) * f(0.61);
    let (s2, o2) = s2_omega2(&i.grad_u);
    let rate = (f(0.5) * (s2 + o2)).sqrt_of().max_of(f(1e-300));
    let k2d2 = f(KAPPA * KAPPA) * i.d * i.d;
    let r_d = (i.nu_t + i.nu) / (k2d2 * rate);
    let three = |x: T| x * x * x;
    if mode == DDES {
        let fd = T::ONE - three(f(20.0) * r_d).tanh_of();
        let l_les = c_des * i.delta;
        let l = l_rans - fd * (l_rans - l_les).max_of(T::ZERO);
        let l = l.max_of(f(1e-300));
        return ((l_rans / l).max_of(T::ONE), fd, i.delta);
    }
    // IDDES
    let cw = f(0.15);
    let hmax = i.h_max.max_of(f(1e-300));
    let delta = (cw * i.d).max_of(cw * hmax).max_of(i.h_min).min_of(hmax);
    let r_dt = i.nu_t / (k2d2 * rate);
    let r_dl = i.nu / (k2d2 * rate);
    let f_dt = T::ONE - three(f(20.0) * r_dt).tanh_of();
    let alpha = f(0.25) - i.d / hmax;
    let a2 = alpha * alpha;
    let f_b = (f(2.0) * (f(-9.0) * a2).exp_of()).min_of(T::ONE);
    let fd_t = (T::ONE - f_dt).max_of(f_b);
    let f_e1 = if alpha >= T::ZERO {
        f(2.0) * (f(-11.09) * a2).exp_of()
    } else {
        f(2.0) * (f(-9.0) * a2).exp_of()
    };
    let ct2 = f(1.87 * 1.87);
    let cl2 = f(25.0);
    let f_t = three(ct2 * r_dt).tanh_of();
    let x = cl2 * r_dl;
    let x2 = x * x;
    let x10 = x2 * x2 * x2 * x2 * x2;
    let f_l = x10.tanh_of();
    let f_e2 = T::ONE - f_t.max_of(f_l);
    let f_e = (f_e1 - T::ONE).max_of(T::ZERO) * f_e2;
    let l = fd_t * (T::ONE + f_e) * l_rans + (T::ONE - fd_t) * c_des * delta;
    let l = l.max_of(f(1e-300));
    ((l_rans / l).max_of(T::ONE), T::ONE - fd_t, delta)
}

/// The vortex-tilting measure of Shur, Spalart, Strelets & Travin (Flow
/// Turb. Combust. 95, 709–737 (2015)):
/// VTM = √6 |(S·ω) × ω|/(|ω|² √(3 tr(S²) − tr(S)²)), 0 where the
/// vorticity is aligned with an eigenvector of S (a two-dimensional shear
/// layer), up to 1 in three-dimensional turbulence.
#[inline(always)]
pub fn vortex_tilting<T: Real>(g: &Tensor<T>) -> T {
    let f = T::from_f64;
    let h = f(0.5);
    let mut s = [[T::ZERO; 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            s[a][b] = h * (g[a][b] + g[b][a]);
        }
    }
    let om = [g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]];
    let so = [
        s[0][0] * om[0] + s[0][1] * om[1] + s[0][2] * om[2],
        s[1][0] * om[0] + s[1][1] * om[1] + s[1][2] * om[2],
        s[2][0] * om[0] + s[2][1] * om[1] + s[2][2] * om[2],
    ];
    let c = [
        so[1] * om[2] - so[2] * om[1],
        so[2] * om[0] - so[0] * om[2],
        so[0] * om[1] - so[1] * om[0],
    ];
    let cn = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt_of();
    let o2 = om[0] * om[0] + om[1] * om[1] + om[2] * om[2];
    let mut ss = T::ZERO;
    for (a, row) in s.iter().enumerate() {
        for (b, x) in row.iter().enumerate() {
            ss += *x * s[b][a];
        }
    }
    let tr = s[0][0] + s[1][1] + s[2][2];
    let den = o2 * (f(3.0) * ss - tr * tr).max_of(T::ZERO).sqrt_of();
    if den > f(1e-300) {
        (f(2.449_489_742_783_178) * cn / den).min_of(T::ONE)
    } else {
        T::ZERO
    }
}

/// F_KH of Δ_SLA (Shur et al. 2015): 0.1 below ⟨VTM⟩ = 0.15, 1 above 0.3,
/// linear between.
#[inline(always)]
pub fn kelvin_helmholtz<T: Real>(vtm: T) -> T {
    let f = T::from_f64;
    let (lo, hi) = (f(0.1), T::ONE);
    let t = ((vtm - f(0.15)) / f(0.15)).max_of(T::ZERO).min_of(T::ONE);
    lo + (hi - lo) * t
}

#[cfg(test)]
mod tests {
    use super::*;

    fn inputs(d: f64) -> HybridInputs<f64> {
        let mut g = [[0.0; 3]; 3];
        g[0][1] = 100.0;
        HybridInputs {
            k: 1.0,
            w: 100.0,
            f1: 0.0,
            nu_t: 0.01,
            nu: 1e-5,
            d,
            grad_u: g,
            delta: 0.01,
            h_max: 0.01,
            h_min: 0.002,
        }
    }

    #[test]
    fn ddes_shields_the_boundary_layer_and_switches_far_from_walls() {
        // near a wall: r_d ≫ 1, f_d = 0, RANS (F = 1)
        let (f, fd, _) = destruction(DDES, 0.09, &inputs(1e-4));
        assert!((f - 1.0).abs() < 1e-12 && fd < 1e-9, "{f} {fd}");
        // far away: f_d = 1, l = C_DES Δ = 0.0061 < l_RANS = 0.111
        let (f, fd, _) = destruction(DDES, 0.09, &inputs(10.0));
        let l_rans = 1.0 / (0.09 * 100.0);
        assert!((fd - 1.0).abs() < 1e-9);
        assert!((f - l_rans / (0.61 * 0.01)).abs() < 1e-6 * f, "{f}");
        assert_eq!(destruction(OFF, 0.09, &inputs(10.0)).0, 1.0);
    }

    #[test]
    fn iddes_is_les_far_from_walls_with_its_own_delta() {
        let (f, les, delta) = destruction(IDDES, 0.09, &inputs(10.0));
        assert!((les - 1.0).abs() < 1e-9 && (delta - 0.01).abs() < 1e-12);
        assert!(f > 10.0);
        let (f, les, _) = destruction(IDDES, 0.09, &inputs(1e-5));
        assert!(les < 1e-6 && f >= 1.0);
    }

    #[test]
    fn vortex_tilting_is_zero_in_a_plane_shear_layer() {
        let mut g = [[0.0; 3]; 3];
        g[0][1] = 3.0;
        assert!(vortex_tilting(&g).abs() < 1e-12);
        let g = [[0.3, 1.0, -0.2], [0.4, -0.5, 0.7], [-0.6, 0.1, 0.2]];
        let v = vortex_tilting(&g);
        assert!(v > 0.0 && v <= 1.0);
        assert!((kelvin_helmholtz(0.0) - 0.1).abs() < 1e-15);
        assert!((kelvin_helmholtz(1.0) - 1.0).abs() < 1e-15);
    }
}
