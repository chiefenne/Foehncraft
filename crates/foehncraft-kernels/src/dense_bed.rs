//! Kernel bodies of dense gas-solid flow with parcels (sugar drying,
//! variant B; the multiphase particle-in-cell method of Andrews and
//! O'Rourke 1996 and Snider 2001): the drag, the heat and the vapour
//! transfer of a particle among others, the stress of the particles near
//! close packing and the damping of their fluctuations by collisions.
//!
//! **Drag.** ε is the gas share of the volume, φ = 1 − ε that of the
//! particles, w the slip u − v of the interstitial gas. The gas momentum
//! equation of the solver keeps the whole pressure gradient, and the weight
//! of a particle holds the buoyancy of the gas density alone (the "model B"
//! of Gidaspow 1994). The force of a particle is then its whole exchange
//! with the gas, 1/ε times the drag of the correlations that leave the
//! pressure gradient to both phases. Every law is written as the factor f
//! on the drag 3 π μ d w of Stokes:
//!
//! - `ergun`: f = 150 φ/(18 ε²) + 1.75 Re/(18 ε), Re = ρ |w| d/μ, which
//!   gives the pressure drop of Ergun (1952) for a fixed bed;
//! - `wen_yu`: f = f_SN(ε Re) ε^−3.65 with f_SN of Schiller and Naumann
//!   (Wen and Yu 1966);
//! - `gidaspow`: Ergun in the dense, Wen and Yu in the dilute flow, joined
//!   around ε = 0.8 by the arctangent of Huilin and Gidaspow (2003);
//! - `beetstra`: lattice-Boltzmann fits of Beetstra, van der Hoef and
//!   Kuipers (2007) for equal spheres.
//!
//! All but Ergun's tend to the drag of a single sphere for ε → 1.
//!
//! **Heat and vapour.** Gunn (1978): Nu = (7 − 10 ε + 5 ε²)(1 + 0.7
//! Re_s^0.2 Pr^⅓) + (1.33 − 2.4 ε + 1.2 ε²) Re_s^0.7 Pr^⅓ with Re_s = ε Re,
//! for ε from 0.35 to 1; Sh with Sc in place of Pr.
//!
//! **Particle stress.** Harris and Crighton (1994) with the exponent of
//! Snider (2001): τ = P_s φ^β/(φ_cp − φ), isotropic, unbounded at the close
//! packing φ_cp ([`stress`], [`stress_slope`]).
//!
//! **Collision damping.** Particles that collide with the restitution e
//! lose their fluctuation about the mean velocity. The rate is that of the
//! kinetic theory of granular flow (Lun, Savage, Jeffrey and Chepurniy
//! 1984): dΘ/dt = −8 (1 − e²) φ g₀ Θ^{3/2}/(√π d) for the granular
//! temperature Θ = ⟨|v − v̄|²⟩/3, so the fluctuation speed √Θ obeys
//! dσ/dt = −σ²/L with L = √π d/(4 (1 − e²) φ g₀), whose exact solution is
//! Haff's law σ = σ₀/(1 + σ₀ t/L) ([`damping_factor`]). The contact value
//! is g₀ = 1/(1 − (φ/φ_cp)^⅓).

use foehncraft_core::Real;

/// x^y for x > 0.
#[inline(always)]
fn pow<T: Real>(x: T, y: f64) -> T {
    (T::from_f64(y) * x.ln_of()).exp_of()
}

/// The drag laws of [`drag_factor`].
pub mod law {
    /// Ergun and Wen-Yu joined around ε = 0.8.
    pub const GIDASPOW: u32 = 0;
    /// Wen and Yu.
    pub const WEN_YU: u32 = 1;
    /// Beetstra, van der Hoef and Kuipers.
    pub const BEETSTRA: u32 = 2;
    /// Ergun at every ε (fixed beds).
    pub const ERGUN: u32 = 3;
}

/// Ergun's factor on the drag of Stokes.
#[inline]
pub fn ergun<T: Real>(eps: T, re: T) -> T {
    let phi = T::ONE - eps;
    T::from_f64(150.0 / 18.0) * phi / (eps * eps) + T::from_f64(1.75 / 18.0) * re / eps
}

/// Wen and Yu's factor on the drag of Stokes.
#[inline]
pub fn wen_yu<T: Real>(eps: T, re: T) -> T {
    crate::particle::drag_correction(eps * re) * pow(eps, -3.65)
}

/// The factor of Beetstra et al. on the drag of Stokes. The fit is that of
/// crowds (φ from 0.1): a single sphere at Re = 400 gets 43 % more drag
/// than from Schiller and Naumann.
#[inline]
pub fn beetstra<T: Real>(eps: T, re: T) -> T {
    let c = T::from_f64;
    let phi = (T::ONE - eps).max_of(T::ZERO);
    let e2 = eps * eps;
    let slow = c(10.0) * phi / e2 + e2 * (T::ONE + c(1.5) * phi.sqrt_of());
    let r = eps * re;
    if r <= c(1e-12) {
        return slow;
    }
    let num = T::ONE / eps + c(3.0) * eps * phi + c(8.4) * pow(r, -0.343);
    let ten = (c(3.0 * core::f64::consts::LN_10) * phi).exp_of();
    let x = c(-0.5) * (T::ONE + c(4.0) * phi);
    let den = T::ONE + ten * (x * r.ln_of()).exp_of();
    slow + c(0.413 / 24.0) * r / e2 * num / den
}

/// The factor f of drag law `kind` ([`law`]) on the drag 3 π μ d w of
/// Stokes at the gas share `eps` and Re = ρ |w| d/μ of the interstitial
/// slip.
#[inline]
pub fn drag_factor<T: Real>(kind: u32, eps: T, re: T) -> T {
    let e = eps.max_of(T::from_f64(0.05)).min_of(T::ONE);
    match kind {
        law::WEN_YU => wen_yu(e, re),
        law::BEETSTRA => beetstra(e, re),
        law::ERGUN => ergun(e, re),
        _ => {
            // ψ = ½ + atan(262.5 (0.2 − φ))/π: 1 dilute, 0 dense
            let x = T::from_f64(150.0 * 1.75) * (e - T::from_f64(0.8));
            let psi = T::from_f64(0.5) + x.atan_of() * T::from_f64(core::f64::consts::FRAC_1_PI);
            (T::ONE - psi) * ergun(e, re) + psi * wen_yu(e, re)
        }
    }
}

/// The Nusselt number of Gunn (1978) at the gas share `eps`, Re = ρ |w|
/// d/μ of the interstitial slip and the Prandtl number `pr` (the Sherwood
/// number with the Schmidt number).
#[inline]
pub fn gunn<T: Real>(eps: T, re: T, pr: T) -> T {
    let c = T::from_f64;
    let e = eps.max_of(c(0.35)).min_of(T::ONE);
    let a = c(7.0) - c(10.0) * e + c(5.0) * e * e;
    let b = c(1.33) - c(2.4) * e + c(1.2) * e * e;
    let r = e * re;
    if r <= c(1e-30) || pr <= c(1e-30) {
        return a;
    }
    let p3 = pow(pr, 1.0 / 3.0);
    a * (T::ONE + c(0.7) * pow(r, 0.2) * p3) + b * pow(r, 0.7) * p3
}

/// The particle stress τ (Pa) at the solids share `phi` below the close
/// packing `cp`, with the pressure constant `ps` and the exponent `beta`.
#[inline]
pub fn stress<T: Real>(phi: T, cp: T, ps: T, beta: f64) -> T {
    if phi <= T::ZERO {
        return T::ZERO;
    }
    ps * pow(phi, beta) / (cp - phi)
}

/// dτ/dφ of [`stress`].
#[inline]
pub fn stress_slope<T: Real>(phi: T, cp: T, ps: T, beta: f64) -> T {
    if phi <= T::ZERO {
        return T::ZERO;
    }
    let gap = cp - phi;
    ps * pow(phi, beta) / gap * (T::from_f64(beta) / phi + T::ONE / gap)
}

/// The contact value g₀ of the pair distribution at the solids share
/// `phi` (infinite at the close packing `cp`).
#[inline]
pub fn contact_value<T: Real>(phi: T, cp: T) -> T {
    if phi <= T::ZERO {
        return T::ONE;
    }
    T::ONE / (T::ONE - pow(phi / cp, 1.0 / 3.0))
}

/// The factor by which collisions shrink the velocity fluctuations of
/// particles of diameter `d` over `dt` (Haff's law): `sigma` = √Θ is the
/// fluctuation speed of one direction, `e` the restitution, `phi` the
/// solids share, `cp` the close packing. Zero at close packing.
#[inline]
pub fn damping_factor<T: Real>(sigma: T, dt: T, d: T, e: T, phi: T, cp: T) -> T {
    if phi <= T::ZERO || sigma <= T::ZERO {
        return T::ONE;
    }
    if phi >= cp {
        return T::ZERO;
    }
    let k = T::from_f64(4.0 * core::f64::consts::FRAC_2_SQRT_PI * 0.5);
    let rate = k * (T::ONE - e * e) * phi * contact_value(phi, cp) * sigma / d;
    T::ONE / (T::ONE + rate * dt)
}

/// The superficial gas velocity (m/s) at which the pressure drop of Ergun
/// carries the weight of the bed: the minimum fluidisation velocity for
/// particles of diameter `d` and density `rho_p` at the gas share `eps`
/// (the root of a quadratic).
pub fn minimum_fluidisation(
    eps: f64,
    d: f64,
    rho_p: f64,
    rho_g: f64,
    mu: f64,
    gravity: f64,
) -> f64 {
    let phi = 1.0 - eps;
    let a = 1.75 * rho_g / (eps * eps * eps * d);
    let b = 150.0 * phi * mu / (eps * eps * eps * d * d);
    let c = (rho_p - rho_g) * gravity;
    2.0 * c / (b + (b * b + 4.0 * a * c).sqrt_of())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ergun_gives_the_pressure_drop_of_a_fixed_bed() {
        // n F = Δp/L with n = φ/(π d³/6) and F = 3 π μ d w f, w = U/ε
        let (eps, d, mu, rho, u) = (0.42, 5e-4, 1.8e-5, 1.2, 0.3);
        let phi: f64 = 1.0 - eps;
        let w = u / eps;
        let f = ergun(eps, rho * w * d / mu);
        let pi = core::f64::consts::PI;
        let n = phi / (pi * d.powi(3) / 6.0);
        let got = n * 3.0 * pi * mu * d * w * f;
        let e3 = eps.powi(3);
        let want = 150.0 * phi * phi * mu * u / (e3 * d * d) + 1.75 * phi * rho * u * u / (e3 * d);
        assert!((got / want - 1.0).abs() < 1e-12, "{got} {want}");
        // at the minimum fluidisation the drop is the weight
        let umf = minimum_fluidisation(eps, d, 1588.0, rho, mu, 9.81);
        let dp =
            150.0 * phi * phi * mu * umf / (e3 * d * d) + 1.75 * phi * rho * umf * umf / (e3 * d);
        let weight = phi * (1588.0 - rho) * 9.81;
        assert!((dp / weight - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_drag_laws_end_at_the_single_sphere() {
        for re in [0.01, 1.0, 50.0, 400.0] {
            let one = crate::particle::drag_correction(re);
            assert!((wen_yu(1.0, re) / one - 1.0).abs() < 1e-14);
            // (the arctangent keeps 0.6 % of Ergun at ε = 1)
            assert!((drag_factor(law::GIDASPOW, 1.0, re) / one - 1.0).abs() < 2e-2);
            // the lattice-Boltzmann fit, made for crowds, has its own
            // single sphere: above Schiller and Naumann, 43 % at Re = 400
            let b = beetstra(1.0, re) / one;
            assert!(
                (0.93..1.0 + 0.1 * f64::max(re, 1.0).ln()).contains(&b),
                "{re}: {b}"
            );
        }
        // dense: Gidaspow is Ergun, and Beetstra's Stokes limit is Carman's
        // 180 φ²/ε³ to the order φ² of its second term
        let g = drag_factor(law::GIDASPOW, 0.45, 20.0);
        assert!((g / ergun(0.45, 20.0) - 1.0).abs() < 1e-2);
        let b: f64 = beetstra(0.4, 0.0);
        let want = 10.0 * 0.6 / 0.16 + 0.16 * (1.0 + 1.5 * 0.6f64.sqrt());
        assert!((b / want - 1.0).abs() < 1e-14);
    }

    #[test]
    fn gunn_ends_at_the_sphere_at_rest() {
        assert!((gunn(1.0, 0.0, 0.7) - 2.0f64).abs() < 1e-14);
        // Gunn's own value at ε = 0.4, Re_s = 100, Pr = 1
        let want = (7.0 - 4.0 + 0.8) * (1.0 + 0.7 * 100f64.powf(0.2))
            + (1.33 - 0.96 + 0.192) * 100f64.powf(0.7);
        assert!((gunn(0.4, 250.0, 1.0) / want - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_slope_is_the_derivative_of_the_stress() {
        for phi in [0.01, 0.3, 0.55, 0.62] {
            let h = 1e-7;
            let s = |x: f64| stress(x, 0.63, 50.0, 3.0);
            let fd = (s(phi + h) - s(phi - h)) / (2.0 * h);
            let k = stress_slope(phi, 0.63, 50.0, 3.0);
            assert!((fd / k - 1.0).abs() < 1e-5, "{phi}: {fd} {k}");
        }
    }

    #[test]
    fn haffs_law_in_one_step_and_in_many() {
        let f = |s: f64, dt: f64| s * damping_factor(s, dt, 1e-3, 0.9, 0.3, 0.63);
        let one = f(0.5, 0.1);
        let mut s = 0.5;
        for _ in 0..1000 {
            s = f(s, 1e-4);
        }
        assert!((s / one - 1.0).abs() < 1e-12, "{s} {one}");
        assert!(one < 0.5 && one > 0.0);
        // packed: no fluctuation is left
        assert_eq!(damping_factor(0.5, 1e-9, 1e-3, 0.9, 0.63, 0.63), 0.0);
        assert_eq!(damping_factor(0.5, 1.0, 1e-3, 1.0, 0.3, 0.63), 1.0);
    }
}
