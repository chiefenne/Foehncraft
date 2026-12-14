//! The equation-free subgrid-scale models of large-eddy simulation (step
//! 37, LES1, D481), per cell from the resolved velocity gradient
//! g_ij = ∂u_i/∂x_j and the filter width Δ, generic over
//! [`foehncraft_core::Real`] so that CPU and device share one body.
//!
//! - σ (Nicoud, Baya Toda, Cabrit, Bose & Lee, Phys. Fluids 23, 085106
//!   (2011)): ν = (C Δ)² σ₃(σ₁ − σ₂)(σ₂ − σ₃)/σ₁² with the singular values
//!   σ₁ ≥ σ₂ ≥ σ₃ of g; zero in pure shear, in solid rotation, in
//!   axisymmetric and isotropic expansion and at walls (ν ∝ y³). C = 1.35.
//! - WALE (Nicoud & Ducros, Flow Turb. Combust. 62, 183–200 (1999)):
//!   ν = (C Δ)² (S^d:S^d)^{3/2}/((S:S)^{5/2} + (S^d:S^d)^{5/4}) with the
//!   traceless symmetric part S^d of g²; zero in pure shear and at walls,
//!   not in solid rotation. C = 0.325.
//! - Vreman (Phys. Fluids 16, 3670–3681 (2004)), isotropic Δ:
//!   ν = c Δ² √(B/(g:g)) with B the second invariant of g gᵀ. c = 0.07
//!   (≈ 2.5 C_s², C_s = 0.17).
//! - AMD, the anisotropic minimum-dissipation model (Rozema, Bae, Moin &
//!   Verstappen, Phys. Fluids 27, 085107 (2015)), isotropic Δ:
//!   ν = C Δ² max(0, −(g gᵀ):S)/(g:g). C = 0.3 for second-order schemes.
//!
//! - Smagorinsky (Lilly 1967 value): ν = (C Δ)² |S|, |S| = (2 S:S)^{1/2}.
//!   C = 0.17. Not zero at walls or in pure shear: the classic baseline of
//!   the dynamic procedure ([`super::sgs_dynamic`]).
//!
//! Every model returns ν ≥ 0 and 0 for a zero gradient.

use super::invariants::{Tensor, contract, product, strain_rotation, trace};
use foehncraft_core::Real;

/// The σ model.
pub const SIGMA: u32 = 0;
/// The WALE model.
pub const WALE: u32 = 1;
/// The Vreman model.
pub const VREMAN: u32 = 2;
/// The anisotropic minimum-dissipation model.
pub const AMD: u32 = 3;
/// The Smagorinsky model.
pub const SMAGORINSKY: u32 = 4;

/// The published constant of each model.
pub const fn default_constant(model: u32) -> f64 {
    match model {
        SIGMA => 1.35,
        WALE => 0.325,
        VREMAN => 0.07,
        SMAGORINSKY => 0.17,
        _ => 0.3,
    }
}

/// The coefficient C of ν = C Δ² 𝒟(g) ([`operator`]) that the constant
/// `c` of `model` gives: c² for σ, WALE and Smagorinsky, c for Vreman and
/// AMD. The dynamic procedure computes this C.
pub const fn static_coefficient(model: u32, c: f64) -> f64 {
    match model {
        VREMAN | AMD => c,
        _ => c * c,
    }
}

/// The model operator 𝒟(g) of ν = C Δ² 𝒟(g) (1/s): the model with C = 1
/// and Δ = 1.
#[inline(always)]
pub fn operator<T: Real>(model: u32, g: &Tensor<T>) -> T {
    eddy_viscosity(model, T::ONE, T::ONE, g)
}

#[inline(always)]
fn transpose<T: Real>(a: &Tensor<T>) -> Tensor<T> {
    let mut t = [[T::ZERO; 3]; 3];
    let mut i = 0;
    while i < 3 {
        let mut j = 0;
        while j < 3 {
            t[i][j] = a[j][i];
            j += 1;
        }
        i += 1;
    }
    t
}

#[inline(always)]
fn det<T: Real>(a: &Tensor<T>) -> T {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

/// x^p for x ≥ 0 (0 for x ≤ 0).
#[inline(always)]
fn pow<T: Real>(x: T, p: f64) -> T {
    if x > T::ZERO {
        (T::from_f64(p) * x.ln_of()).exp_of()
    } else {
        T::ZERO
    }
}

/// The singular values σ₁ ≥ σ₂ ≥ σ₃ ≥ 0 of `g`: the square roots of the
/// eigenvalues of the symmetric G = gᵀg, from its invariants in closed
/// form (Nicoud et al. 2011, appendix; the trigonometric root of a
/// symmetric cubic).
pub fn singular_values<T: Real>(g: &Tensor<T>) -> [T; 3] {
    let gg = product(&transpose(g), g);
    let i1 = trace(&gg);
    let i2 = T::from_f64(0.5) * (i1 * i1 - contract(&gg, &transpose(&gg)));
    let i3 = det(&gg);
    let third = T::from_f64(1.0 / 3.0);
    let a1 = (i1 * i1 * T::from_f64(1.0 / 9.0) - i2 * third).max_of(T::ZERO);
    let m = i1 * third;
    if a1 <= T::ZERO {
        // three equal eigenvalues
        let s = m.max_of(T::ZERO).sqrt_of();
        return [s, s, s];
    }
    let a2 = i1 * i1 * i1 * T::from_f64(1.0 / 27.0) - i1 * i2 * T::from_f64(1.0 / 6.0)
        + i3 * T::from_f64(0.5);
    let r = a1.sqrt_of();
    let x = (a2 / (a1 * r)).max_of(-T::ONE).min_of(T::ONE);
    // c = cos α₃, α₃ = ⅓ arccos x ∈ [0, π/3]
    let c = x.cos_acos3_of();
    let s = (T::ONE - c * c).max_of(T::ZERO).sqrt_of();
    let r3 = T::from_f64(1.732_050_807_568_877_2);
    let l1 = m + T::from_f64(2.0) * r * c;
    let l2 = m - r * (c - r3 * s);
    let l3 = m - r * (c + r3 * s);
    [
        l1.max_of(T::ZERO).sqrt_of(),
        l2.max_of(T::ZERO).sqrt_of(),
        l3.max_of(T::ZERO).sqrt_of(),
    ]
}

/// ν_sgs of `model` with the constant `c` and the filter width `delta`
/// from the velocity gradient `g` (g_ij = ∂u_i/∂x_j).
pub fn eddy_viscosity<T: Real>(model: u32, c: T, delta: T, g: &Tensor<T>) -> T {
    let d2 = delta * delta;
    match model {
        SIGMA => {
            let [s1, s2, s3] = singular_values(g);
            if s1 <= T::ZERO {
                return T::ZERO;
            }
            let d = s3 * (s1 - s2) * (s2 - s3) / (s1 * s1);
            (c * c * d2 * d).max_of(T::ZERO)
        }
        WALE => {
            let (s, _) = strain_rotation(g);
            let g2 = product(g, g);
            let tr = trace(&g2) * T::from_f64(1.0 / 3.0);
            let mut sd = [[T::ZERO; 3]; 3];
            let mut i = 0;
            while i < 3 {
                let mut j = 0;
                while j < 3 {
                    sd[i][j] = T::from_f64(0.5) * (g2[i][j] + g2[j][i]);
                    j += 1;
                }
                sd[i][i] -= tr;
                i += 1;
            }
            let ss = contract(&s, &s);
            let qd = contract(&sd, &sd);
            let den = pow(ss, 2.5) + pow(qd, 1.25);
            if den > T::ZERO {
                c * c * d2 * pow(qd, 1.5) / den
            } else {
                T::ZERO
            }
        }
        VREMAN => {
            let a = product(g, &transpose(g));
            let i1 = trace(&a);
            if i1 <= T::ZERO {
                return T::ZERO;
            }
            let b = a[0][0] * a[1][1] - a[0][1] * a[0][1] + a[0][0] * a[2][2] - a[0][2] * a[0][2]
                + a[1][1] * a[2][2]
                - a[1][2] * a[1][2];
            c * d2 * (b / i1).max_of(T::ZERO).sqrt_of()
        }
        SMAGORINSKY => {
            let (s, _) = strain_rotation(g);
            c * c * d2 * (T::from_f64(2.0) * contract(&s, &s)).sqrt_of()
        }
        _ => {
            let (s, _) = strain_rotation(g);
            let a = product(g, &transpose(g));
            let gg = contract(g, g);
            if gg <= T::ZERO {
                return T::ZERO;
            }
            c * d2 * (-contract(&a, &s)).max_of(T::ZERO) / gg
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn nu(model: u32, g: [[f64; 3]; 3]) -> f64 {
        eddy_viscosity(model, default_constant(model), 1.0, &g)
    }

    #[test]
    fn singular_values_of_a_diagonal_and_a_shear() {
        let s = singular_values(&[[3.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 2.0]]);
        assert!((s[0] - 3.0).abs() < 1e-12 && (s[1] - 2.0).abs() < 1e-12);
        assert!((s[2] - 1.0).abs() < 1e-12, "{s:?}");
        // pure shear du/dy = 1: σ = 1, 0, 0... gᵀg = diag(0, 1, 0)
        let s = singular_values(&[[0.0, 1.0, 0.0], [0.0; 3], [0.0; 3]]);
        assert!((s[0] - 1.0).abs() < 1e-12 && s[1].abs() < 1e-7 && s[2].abs() < 1e-7);
    }

    #[test]
    fn sigma_vanishes_in_shear_and_rotation() {
        let shear = [[0.0, 1.0, 0.0], [0.0; 3], [0.0; 3]];
        let rot = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]];
        assert!(nu(SIGMA, shear).abs() < 1e-10);
        assert!(nu(SIGMA, rot).abs() < 1e-10);
        assert!(nu(WALE, shear).abs() < 1e-12);
        // WALE does not vanish in solid rotation (Nicoud et al. 2011,
        // table 1); σ does
        assert!(nu(WALE, rot) > 0.0);
        // Vreman and AMD are zero in pure shear (2D gradient)
        assert!(nu(VREMAN, shear).abs() < 1e-12);
        assert!(nu(AMD, shear).abs() < 1e-12);
        // Smagorinsky does not: |S| = 1 in a shear of rate 1
        assert!((nu(SMAGORINSKY, shear) - 0.17f64.powi(2)).abs() < 1e-15);
        assert_eq!(nu(SMAGORINSKY, rot), 0.0);
    }

    #[test]
    fn operator_times_the_static_coefficient_is_the_model() {
        let g = [[0.3, 1.0, -0.2], [0.4, -0.5, 0.7], [-0.6, 0.1, 0.2]];
        for m in [SIGMA, WALE, VREMAN, AMD, SMAGORINSKY] {
            let c = default_constant(m);
            let a = static_coefficient(m, c) * 0.3 * 0.3 * operator(m, &g);
            let b = eddy_viscosity(m, c, 0.3, &g);
            assert!((a - b).abs() <= 1e-14 * b.abs(), "model {m}: {a} {b}");
        }
    }

    #[test]
    fn models_are_positive_in_a_three_dimensional_gradient() {
        let g = [[0.3, 1.0, -0.2], [0.4, -0.5, 0.7], [-0.6, 0.1, 0.2]];
        for m in [SIGMA, WALE, VREMAN, AMD, SMAGORINSKY] {
            let v = nu(m, g);
            assert!(v >= 0.0 && v.is_finite(), "model {m}: {v}");
        }
        assert!(nu(SIGMA, g) > 0.0 && nu(WALE, g) > 0.0 && nu(VREMAN, g) > 0.0);
        // the singular values of an SVD (numpy.linalg.svd)
        let s = singular_values(&g);
        for (a, b) in s.iter().zip([1.244_011_52, 0.801_059_01, 0.500_739_25]) {
            assert!((a - b).abs() < 1e-7, "{s:?}");
        }
        assert!((nu(SIGMA, g) - 1.35f64.powi(2) * 0.043_043_136_4).abs() < 1e-8);
        assert_eq!(nu(SIGMA, [[0.0; 3]; 3]), 0.0);
    }

    #[test]
    fn axisymmetric_expansion_has_no_sigma_viscosity() {
        // σ₁ = σ₂ (two equal singular values): D_σ = 0
        let g = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -2.0]];
        assert!(nu(SIGMA, g).abs() < 1e-9, "{}", nu(SIGMA, g));
    }
}
