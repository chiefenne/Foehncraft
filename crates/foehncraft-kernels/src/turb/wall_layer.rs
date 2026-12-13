//! The integrated thermal wall layer of D173 (step 21, section 6.3) with
//! the turbulent Prandtl number of D172, generic over [`Real`] so that
//! one body serves the host and the device.
//!
//! Inside the wall layer the total shear stress and the total heat flux
//! are those of the wall (τ⁺ = q⁺ = 1). With the wall values as reference
//! (y⁺ = ρ_w u_τ y/μ_w, starred ratios μ* = μ/μ_w, ρ* = ρ/ρ_w) the
//! momentum and enthalpy profiles follow (Steiner & Irrenfried, Int. J.
//! Heat Fluid Flow 2019, eqs. 1, 2, 5, 12):
//!
//! dw⁺/dy⁺ = 2 (1/μ*) / (1 + √(1 + 4 l⁺² ρ*/μ*²)),
//! μ_T/μ = (ρ*/μ*) l⁺² dw⁺/dy⁺,
//! dχ⁺/dy⁺ = 1 / (μ* (1/Pr + (μ_T/μ)/Pr_T)),
//!
//! χ⁺ = (h_w − h) ρ_w u_τ/q_w the enthalpy difference in wall units (for a
//! constant c_p the temperature T⁺). The mixing length l⁺ comes from one
//! of two damping functions:
//!
//! - [`VARIABLE`] (the 2019 form, after Grifoll & Giralt 2000):
//!   l⁺ = κ y⁺ [1 − exp(−y⁺/(A_m⁺ μ*))], A_m⁺ = A₀ [1 − exp(−y⁺/C_A)]^½,
//!   C_A = b A₀²/κ², so that μ_T/μ ∼ y⁺³ at the wall; κ 0.40, A₀ 33,
//!   b 0.001 (their Table 1, Re_τ ≥ 750);
//! - [`VAN_DRIEST`] (the 2016 form of Irrenfried & Steiner):
//!   l⁺ = κ y⁺ [1 − exp(−y⁺/A⁺)], A⁺ = 26.
//!
//! The profiles are integrated with Simpson's rule on [`INTERVALS`]
//! intervals in s = ln(1 + y⁺): a fixed number of evaluations and no
//! data-dependent loop, so the result is deterministic and the same on
//! every device (the quadrature error is below 10⁻⁴ for Pr up to 200 and
//! y⁺ up to 10⁵).
//!
//! In a general geometry the bulk viscosity ratio μ_b* of the pipe papers
//! is replaced by μ* at the end of the integration (the first cell centre
//! of a RANS wall function, the exchange point of a wall-modelled LES;
//! D173). The property ratios along the layer are taken constant: the
//! variable-property integration of D173 (H-2) is not built yet, so the
//! solver passes μ* = ρ* = 1.

use super::thermal;
use foehncraft_core::Real;

/// The damping of the mixing length: the 2019 form (default of D173).
pub const VARIABLE: u32 = 0;
/// See [`VARIABLE`]: van Driest with A⁺ = 26 (the 2016 form).
pub const VAN_DRIEST: u32 = 1;

/// κ of the wall layer (Steiner & Irrenfried 2019, Table 1).
pub const KAPPA: f64 = 0.40;
/// A₀ of the variable damping.
pub const A0: f64 = 33.0;
/// b of the variable damping.
pub const B: f64 = 0.001;
/// A⁺ of van Driest's damping.
pub const A_VAN_DRIEST: f64 = 26.0;
/// Simpson intervals of the integration (even).
pub const INTERVALS: usize = 64;

/// The constants of one wall layer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layer {
    /// [`VARIABLE`] or [`VAN_DRIEST`].
    pub damping: u32,
    /// κ.
    pub kappa: f64,
    /// A₀ ([`VARIABLE`]) or A⁺ ([`VAN_DRIEST`]).
    pub a: f64,
    /// b of [`VARIABLE`].
    pub b: f64,
    /// The turbulent Prandtl number: `thermal::PRT_*`.
    pub prt_model: u32,
    /// Pr_t of [`thermal::PRT_CONSTANT`].
    pub prt: f64,
}

impl Layer {
    /// The defaults of D173 with the damping `damping` and the closure
    /// `prt_model` (constant value `prt`).
    pub fn new(damping: u32, prt_model: u32, prt: f64) -> Self {
        Self {
            damping,
            kappa: KAPPA,
            a: if damping == VAN_DRIEST {
                A_VAN_DRIEST
            } else {
                A0
            },
            b: B,
            prt_model,
            prt,
        }
    }
}

/// The mixing length l⁺ at y⁺ (μ* the viscosity ratio of the damping).
#[inline(always)]
fn mixing_length<T: Real>(l: &Layer, yp: T, mu_star: T) -> T {
    if yp.to_f64() <= 0.0 {
        return T::ZERO;
    }
    let kappa = T::from_f64(l.kappa);
    let a = if l.damping == VAN_DRIEST {
        T::from_f64(l.a)
    } else {
        let ca = T::from_f64(l.b * l.a * l.a / (l.kappa * l.kappa));
        T::from_f64(l.a) * (T::ONE - (-(yp / ca)).exp_of()).sqrt_of()
    };
    let a = (a * mu_star).max_of(T::from_f64(1e-300));
    kappa * yp * (T::ONE - (-(yp / a)).max_of(T::from_f64(-700.0)).exp_of())
}

/// The slopes (dw⁺/dy⁺, dχ⁺/dy⁺) at y⁺ for the wall Prandtl number `pr`
/// and the viscosity ratio `mu_star` (constant properties along the
/// layer: μ* only in the damping and the wall value of Pr_T).
#[inline(always)]
pub fn slopes<T: Real>(l: &Layer, yp: T, pr: T, mu_star: T) -> (T, T) {
    let lm = mixing_length(l, yp, mu_star);
    let dw = T::from_f64(2.0) / (T::ONE + (T::ONE + T::from_f64(4.0) * lm * lm).sqrt_of());
    let nut = lm * lm * dw;
    let prt = thermal::prandtl_t_star(l.prt_model, T::from_f64(l.prt), nut, pr, mu_star);
    (dw, T::ONE / (T::ONE / pr + nut / prt))
}

/// (w⁺, χ⁺) at y⁺ ≥ 0: the velocity and the enthalpy difference (the
/// temperature T⁺ for a constant c_p) of the wall layer.
#[inline(always)]
pub fn profile<T: Real>(l: &Layer, yp: T, pr: T, mu_star: T) -> (T, T) {
    let yp = yp.max_of(T::ZERO);
    if yp.to_f64() <= 0.0 {
        return (T::ZERO, T::ZERO);
    }
    let smax = (T::ONE + yp).ln_of();
    let ds = smax / T::from_f64(INTERVALS as f64);
    let (mut w, mut t) = (T::ZERO, T::ZERO);
    let mut i = 0;
    while i <= INTERVALS {
        let wgt = if i == 0 || i == INTERVALS {
            T::ONE
        } else if i % 2 == 1 {
            T::from_f64(4.0)
        } else {
            T::from_f64(2.0)
        };
        let e = (ds * T::from_f64(i as f64)).exp_of();
        let (a, b) = slopes(l, e - T::ONE, pr, mu_star);
        // dy⁺/ds = 1 + y⁺ = e^s
        w += wgt * a * e;
        t += wgt * b * e;
        i += 1;
    }
    let f = ds / T::from_f64(3.0);
    (w * f, t * f)
}

/// T⁺ (χ⁺) of the D173 defaults at y⁺ for the damping `damping`, the
/// closure `prt_model` (constant value `prt`) and the Prandtl number `pr`
/// (constant properties).
#[inline(always)]
pub fn t_plus<T: Real>(damping: u32, prt_model: u32, yp: T, pr: T, prt: T) -> T {
    profile(
        &Layer::new(damping, prt_model, prt.to_f64()),
        yp,
        pr,
        T::ONE,
    )
    .1
}

#[cfg(test)]
mod tests {
    use super::*;

    /// P = ∫₀^∞ (Pr_tot/Pr_t,∞ − 1) dw⁺ = χ⁺/Pr_t,∞ − w⁺ far from the wall.
    fn p_function(l: &Layer, pr: f64, prt_inf: f64) -> f64 {
        let (w, t) = profile(l, 1e5, pr, 1.0);
        t / prt_inf - w
    }

    fn layer(damping: u32, kappa: f64, b: f64, prt_model: u32, prt: f64) -> Layer {
        Layer {
            kappa,
            b,
            ..Layer::new(damping, prt_model, prt)
        }
    }

    fn near(a: f64, b: f64, tol: f64, what: &str) {
        assert!((a - b).abs() <= tol, "{what}: {a} against {b}");
    }

    #[test]
    fn the_2016_form_reproduces_the_checked_numbers() {
        // step 21 section 6.3: κ 0.34, van Driest A⁺ 26, kays-crawford-hp
        // set 2016: P 1.2, 59.2, 105.5 and T⁺(100) 17.5, 69.6, 111.3 for
        // Pr 1, 10, 20 (to the rounding of the table)
        let l = layer(VAN_DRIEST, 0.34, B, thermal::PRT_KC_HP_2016, 0.9);
        for (pr, p, t100) in [(1.0, 1.2, 17.5), (10.0, 59.2, 69.6), (20.0, 105.5, 111.3)] {
            near(p_function(&l, pr, 0.9), p, 0.06, "P");
            near(profile(&l, 100.0, pr, 1.0).1, t100, 0.11, "T+(100)");
        }
        // constant Pr_t 0.9 at Pr 20: P 99.7
        let c = layer(VAN_DRIEST, 0.34, B, thermal::PRT_CONSTANT, 0.9);
        near(p_function(&c, 20.0, 0.9), 99.7, 0.11, "P constant Pr_t");
    }

    #[test]
    fn the_2019_form_reproduces_the_checked_numbers() {
        // step 21 section 6.3, the table "checked by us" with the 2019
        // form and constant properties
        let hi = layer(VARIABLE, 0.40, 0.001, thermal::PRT_KC_HP, 0.85);
        let lo = layer(VARIABLE, 0.34, 0.0006, thermal::PRT_KC_HP, 0.85);
        for (pr, p, t100, p_lo) in [
            (1.0, 1.7, 16.4, 1.9),
            (10.0, 54.5, 61.3, 62.0),
            (20.0, 93.4, 94.3, 106.7),
            (50.0, 182.5, 170.1, 209.9),
        ] {
            near(p_function(&hi, pr, 0.85), p, 0.11, "P");
            near(profile(&hi, 100.0, pr, 1.0).1, t100, 0.06, "T+(100)");
            near(p_function(&lo, pr, 0.85), p_lo, 0.11, "P low Re");
        }
    }

    #[test]
    fn limits_of_the_profile() {
        let l = Layer::new(VARIABLE, thermal::PRT_KC_HP, 0.85);
        // the conduction and viscous limits at the wall
        let (w, t) = profile(&l, 0.1, 7.0, 1.0);
        near(w, 0.1, 1e-6, "w+ = y+");
        near(t, 0.7, 1e-5, "T+ = Pr y+");
        assert_eq!(profile(&l, 0.0, 7.0, 1.0), (0.0, 0.0));
        // the log slopes 1/κ and Pr_t,∞/κ far from the wall
        let (w1, t1) = profile(&l, 2e3, 0.71, 1.0);
        let (w2, t2) = profile(&l, 4e3, 0.71, 1.0);
        let ln2 = 2f64.ln();
        near((w2 - w1) / ln2 * KAPPA, 1.0, 2e-3, "momentum log slope");
        near((t2 - t1) / ln2 * KAPPA, 0.85, 2e-3, "thermal log slope");
        // T⁺ grows with Pr and with y⁺
        let mut last = 0.0;
        for pr in [0.025, 0.71, 7.0, 50.0] {
            let t = t_plus(VARIABLE, thermal::PRT_KC_HP, 50.0, pr, 0.85);
            assert!(t > last, "{pr}: {t}");
            last = t;
        }
    }

    #[test]
    fn the_quadrature_is_converged() {
        // the Simpson sum against the same integral on 16 times as many
        // points (trapezoid in y⁺)
        let l = Layer::new(VARIABLE, thermal::PRT_KC_HP, 0.85);
        for pr in [0.01, 0.71, 50.0, 200.0] {
            for yp in [3.0, 30.0, 1e3, 1e5] {
                let n = 16 * INTERVALS;
                let smax = (1.0f64 + yp).ln();
                let (mut w, mut t, mut y0) = (0.0, 0.0, 0.0);
                let (mut a0, mut b0) = slopes(&l, 0.0, pr, 1.0);
                for i in 1..=n {
                    let y1 = (smax * i as f64 / n as f64).exp() - 1.0;
                    // four trapezoids per interval
                    for k in 1..=4 {
                        let y = y0 + (y1 - y0) * k as f64 / 4.0;
                        let (a1, b1) = slopes(&l, y, pr, 1.0);
                        let h = (y1 - y0) / 4.0;
                        w += 0.5 * h * (a0 + a1);
                        t += 0.5 * h * (b0 + b1);
                        (a0, b0) = (a1, b1);
                    }
                    y0 = y1;
                }
                let (ws, ts) = profile(&l, yp, pr, 1.0);
                assert!((ws / w - 1.0).abs() < 2e-4, "w {pr} {yp}: {ws} {w}");
                assert!((ts / t - 1.0).abs() < 2e-4, "T {pr} {yp}: {ts} {t}");
            }
        }
    }

    #[test]
    fn the_device_precision_follows() {
        // the f32 body agrees with the f64 one to single precision
        let l = Layer::new(VARIABLE, thermal::PRT_KC_HP, 0.85);
        let a: f64 = profile(&l, 300.0, 7.0, 1.0).1;
        let b: f32 = profile(&l, 300.0f32, 7.0f32, 1.0f32).1;
        assert!((b as f64 / a - 1.0).abs() < 1e-4, "{a} {b}");
    }
}
