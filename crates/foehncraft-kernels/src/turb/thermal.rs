//! Thermal wall functions and the turbulent Prandtl number (D135; stage 6
//! specification section 5), generic over [`Real`] like the other turbulence
//! kernels.
//!
//! - [`kader`]: the temperature (or scalar) profile of B. A. Kader, *Temperature
//!   and concentration profiles in fully turbulent boundary layers*, Int. J.
//!   Heat Mass Transfer 24, 1541–1544 (1981), valid for all y⁺ and any Pr:
//!   T⁺ = Pr y⁺ e^{−Γ} + [2.12 ln(1 + y⁺) + β(Pr)] e^{−1/Γ},
//!   β = (3.85 Pr^⅓ − 1.3)² + 2.12 ln Pr, Γ = 0.01 (Pr y⁺)⁴/(1 + 5 Pr³ y⁺);
//! - [`jayatilleke`]: the log-region form of C. L. V. Jayatilleke, *The
//!   influence of Prandtl number and surface roughness on the resistance of
//!   the laminar sublayer to momentum and heat transfer*, Prog. Heat Mass
//!   Transfer 1, 193–329 (1969): T⁺ = Pr_t [u⁺ + P(Pr/Pr_t)],
//!   P = 9.24 [(Pr/Pr_t)^¾ − 1][1 + 0.28 e^{−0.007 Pr/Pr_t}], blended with
//!   the conduction limit T⁺ = Pr y⁺ by the Γ of the Kader form;
//! - [`kays_crawford`]: W. M. Kays, *Turbulent Prandtl number — where are
//!   we?*, J. Heat Transfer 116, 284–295 (1994), the correlation of Kays &
//!   Crawford: 1/Pr_t = 1/(2 Pr_t∞) + C Pe_t/√Pr_t∞
//!   − (C Pe_t)² [1 − exp(−1/(C Pe_t √Pr_t∞))], Pe_t = (ν_t/ν) Pr.
//! - [`kays_crawford_hp`]: the modified Kays–Crawford model of the TU Graz
//!   group for high Prandtl numbers (D172, step 21 section 6.2):
//!   Pr_t = {γ + C Pe_t a − (C Pe_t)² [1 − exp(−a/(C Pe_t))]}⁻¹,
//!   a = √(2 (1/Pr_t,∞ − γ)), with the set `2019` (Steiner & Irrenfried,
//!   Int. J. Heat Fluid Flow 2019, eqs. 9–11: γ = μ*/(Pr_t,∞ + 0.166
//!   Pr^0.7), C 1.5, Pr_t,∞ 0.85) or `2016` (Irrenfried & Steiner 2016,
//!   eq. 23: γ = 1/(Pr_t,∞ + Pr^0.88/10), C 0.8, Pr_t,∞ 0.9); the wall
//!   value 1/γ rises with Pr as in the DNS (1.02, 1.68, 2.20 at Pr 1, 10,
//!   20 for `2019`);
//! - [`INTEGRATED`]: the wall layer of D173 integrated from the wall
//!   ([`super::wall_layer`]), with the Pr_t closure of the scalar packed
//!   into the law ([`integrated_law`]).
//!
//! The heat-transfer coefficient of a wall face is h_w = ρ c_p u*/T⁺ (for a
//! passive scalar ρ u*/φ⁺); [`wall_conductance`] returns the face
//! diffusivity Γ_w = h_w y_P that replaces the molecular one, so the face
//! conductance of the scalar equation is h_w.

use super::wall::LOG_LAW_E;
use foehncraft_core::Real;

/// Constants of the Kader profile (the 2.12 is 1/κ_T of the log region).
const KADER_SLOPE: f64 = 2.12;
/// The thermal wall law of a scalar.
pub const NONE: u32 = 0;
/// See [`NONE`]: the profile of Kader (all y⁺, any Pr).
pub const KADER: u32 = 1;
/// See [`NONE`]: the log-region form of Jayatilleke.
pub const JAYATILLEKE: u32 = 2;
/// See [`NONE`]: the integrated wall layer of D173 with the variable
/// damping (the 2019 form); bits 8 to 15 of the law carry its Pr_t closure
/// ([`integrated_law`]).
pub const INTEGRATED: u32 = 3;
/// See [`INTEGRATED`]: with van Driest's damping (the 2016 form).
pub const INTEGRATED_VAN_DRIEST: u32 = 4;

/// The law code of the integrated wall layer with van Driest's damping
/// (`van_driest`) or the variable one, and the Pr_t closure `prt_model`
/// (a `PRT_*` code) in bits 8 to 15.
pub const fn integrated_law(van_driest: bool, prt_model: u32) -> u32 {
    (if van_driest {
        INTEGRATED_VAN_DRIEST
    } else {
        INTEGRATED
    }) | ((prt_model & 0xff) << 8)
}

/// The turbulent Prandtl number: a constant.
pub const PRT_CONSTANT: u32 = 0;
/// The turbulent Prandtl number: Kays & Crawford.
pub const PRT_KAYS_CRAWFORD: u32 = 1;
/// The turbulent Prandtl number: the modified Kays–Crawford model for high
/// Pr, set `2019` (D172, the default set).
pub const PRT_KC_HP: u32 = 2;
/// See [`PRT_KC_HP`]: set `2016`.
pub const PRT_KC_HP_2016: u32 = 3;

/// Pr_t∞ and C of Kays & Crawford.
pub const KC_PRT_INF: f64 = 0.85;
/// See [`KC_PRT_INF`].
pub const KC_C: f64 = 0.3;

/// Kármán constant of the log region of Jayatilleke.
const KAPPA: f64 = 0.41;

#[inline(always)]
fn cbrt<T: Real>(x: T) -> T {
    (x.ln_of() / T::from_f64(3.0)).exp_of()
}

/// The blending variable Γ of Kader (1981): zero at the wall.
#[inline(always)]
fn gamma_t<T: Real>(yp: T, pr: T) -> T {
    let a = pr * yp;
    T::from_f64(0.01) * a * a * a * a / (T::ONE + T::from_f64(5.0) * pr * pr * pr * yp)
}

/// e^{−1/Γ} without the overflow at Γ → 0.
#[inline(always)]
fn exp_inv<T: Real>(g: T) -> T {
    let g = g.max_of(T::from_f64(1e-30));
    (-(T::ONE / g)).max_of(T::from_f64(-700.0)).exp_of()
}

/// T⁺ of Kader (1981) for y⁺ ≥ 0 and Pr > 0.
#[inline(always)]
pub fn kader<T: Real>(yp: T, pr: T) -> T {
    let s = T::from_f64(3.85) * cbrt(pr) - T::from_f64(1.3);
    let beta = s * s + T::from_f64(KADER_SLOPE) * pr.ln_of();
    let g = gamma_t(yp, pr);
    pr * yp * (-g).exp_of() + (T::from_f64(KADER_SLOPE) * (T::ONE + yp).ln_of() + beta) * exp_inv(g)
}

/// T⁺ of the log region of Jayatilleke (1969), blended with Pr y⁺ at the
/// wall; `prt` is the turbulent Prandtl number of the log layer.
#[inline(always)]
pub fn jayatilleke<T: Real>(yp: T, pr: T, prt: T) -> T {
    let r = pr / prt;
    let p = T::from_f64(9.24)
        * ((T::from_f64(0.75) * r.ln_of()).exp_of() - T::ONE)
        * (T::ONE + T::from_f64(0.28) * (-(T::from_f64(0.007) * r)).exp_of());
    let u = (T::from_f64(LOG_LAW_E) * yp.max_of(T::ONE / T::from_f64(LOG_LAW_E))).ln_of()
        / T::from_f64(KAPPA);
    let g = gamma_t(yp, pr);
    pr * yp * (-g).exp_of() + prt * (u + p) * exp_inv(g)
}

/// The wall function selected by `law` ([`KADER`], [`JAYATILLEKE`], the
/// integrated wall layer of [`integrated_law`]); with [`NONE`] the
/// conduction limit Pr y⁺.
#[inline(always)]
pub fn t_plus<T: Real>(law: u32, yp: T, pr: T, prt: T) -> T {
    let base = law & 0xff;
    if base == KADER {
        kader(yp, pr)
    } else if base == JAYATILLEKE {
        jayatilleke(yp, pr, prt)
    } else if base == INTEGRATED || base == INTEGRATED_VAN_DRIEST {
        let damping = if base == INTEGRATED_VAN_DRIEST {
            super::wall_layer::VAN_DRIEST
        } else {
            super::wall_layer::VARIABLE
        };
        super::wall_layer::t_plus(damping, (law >> 8) & 0xff, yp, pr, prt)
    } else {
        pr * yp
    }
}

/// The turbulent Prandtl number of Kays & Crawford for the ratio
/// ν_t/ν and the molecular Prandtl number `pr`.
#[inline(always)]
pub fn kays_crawford<T: Real>(nut_over_nu: T, pr: T) -> T {
    let pe = (nut_over_nu * pr).max_of(T::ZERO);
    if pe.to_f64() < 1e-12 {
        return T::from_f64(2.0 * KC_PRT_INF);
    }
    let c = T::from_f64(KC_C) * pe;
    let root = T::from_f64(KC_PRT_INF).sqrt_of();
    let inv = T::ONE / T::from_f64(2.0 * KC_PRT_INF) + c / root
        - c * c
            * (T::ONE
                - (-(T::ONE / (c * root)))
                    .max_of(T::from_f64(-700.0))
                    .exp_of());
    T::ONE / inv
}

/// Pr_t,∞ and C of the set `2019` of [`kays_crawford_hp`].
pub const KC_HP_2019: (f64, f64) = (0.85, 1.5);
/// Pr_t,∞ and C of the set `2016` of [`kays_crawford_hp`].
pub const KC_HP_2016: (f64, f64) = (0.9, 0.8);

#[inline(always)]
fn powf<T: Real>(x: T, e: f64) -> T {
    (T::from_f64(e) * x.max_of(T::from_f64(1e-300)).ln_of()).exp_of()
}

/// The turbulent Prandtl number of the modified Kays–Crawford model for
/// high Pr (D172): ν_t/ν, the Prandtl number `pr` (the wall value inside a
/// wall layer, the local one in the field), the viscosity ratio `mu_star`
/// of the set `2019` (1 in the field) and the set ([`PRT_KC_HP`] or
/// [`PRT_KC_HP_2016`]). Where μ* makes γ larger than 1/Pr_t,∞, a = 0 and
/// Pr_t = 1/γ.
#[inline(always)]
pub fn kays_crawford_hp<T: Real>(nut_over_nu: T, pr: T, mu_star: T, set: u32) -> T {
    let ((prt_inf, c), gamma) = if set == PRT_KC_HP_2016 {
        let (pi, c) = KC_HP_2016;
        (
            (pi, c),
            T::ONE / (T::from_f64(pi) + powf(pr, 0.88) / T::from_f64(10.0)),
        )
    } else {
        let (pi, c) = KC_HP_2019;
        (
            (pi, c),
            mu_star / (T::from_f64(pi) + T::from_f64(0.166) * powf(pr, 0.7)),
        )
    };
    let a2 = (T::from_f64(2.0) * (T::ONE / T::from_f64(prt_inf) - gamma)).max_of(T::ZERO);
    let a = a2.sqrt_of();
    let cp = T::from_f64(c) * (nut_over_nu * pr).max_of(T::ZERO);
    if cp.to_f64() < 1e-12 {
        return T::ONE / gamma;
    }
    let x = a / cp;
    let inv = if x.to_f64() < 0.05 {
        // C Pe a − (C Pe)² (1 − e^{−x}) by its series: no cancellation
        // where C Pe is large
        let half = T::from_f64(0.5);
        gamma + half * a2 - a2 * a / (T::from_f64(6.0) * cp)
            + a2 * a2 / (T::from_f64(24.0) * cp * cp)
            - a2 * a2 * a / (T::from_f64(120.0) * cp * cp * cp)
            + a2 * a2 * a2 / (T::from_f64(720.0) * cp * cp * cp * cp)
    } else {
        gamma + cp * a - cp * cp * (T::ONE - (-x).max_of(T::from_f64(-700.0)).exp_of())
    };
    T::ONE / inv
}

/// The turbulent Prandtl number of `model` ([`PRT_CONSTANT`]: `prt`).
#[inline(always)]
pub fn prandtl_t<T: Real>(model: u32, prt: T, nut_over_nu: T, pr: T) -> T {
    prandtl_t_star(model, prt, nut_over_nu, pr, T::ONE)
}

/// [`prandtl_t`] with the viscosity ratio μ* of [`kays_crawford_hp`].
#[inline(always)]
pub fn prandtl_t_star<T: Real>(model: u32, prt: T, nut_over_nu: T, pr: T, mu_star: T) -> T {
    if model == PRT_KAYS_CRAWFORD {
        kays_crawford(nut_over_nu, pr)
    } else if model == PRT_KC_HP || model == PRT_KC_HP_2016 {
        kays_crawford_hp(nut_over_nu, pr, mu_star, model)
    } else {
        prt
    }
}

/// The wall diffusivity Γ_w = μ y⁺/T⁺ (= ρ u* y_P/T⁺ = h_w y_P) of a wall
/// face; μ/Pr (the molecular value) where y⁺ vanishes.
#[inline(always)]
pub fn wall_conductance<T: Real>(law: u32, mu: T, yp: T, pr: T, prt: T) -> T {
    wall_conductance_at(law, mu, yp, yp, pr, prt)
}

/// Γ_w = μ y⁺/T⁺(ỹ⁺): the conductance h_w = ρ u*/T⁺ with the thermal law
/// taken at ỹ⁺ ≥ y⁺ (the scalable treatment's virtual wall distance).
#[inline(always)]
pub fn wall_conductance_at<T: Real>(law: u32, mu: T, yp: T, yt: T, pr: T, prt: T) -> T {
    if yt.to_f64() < 1e-10 {
        return mu / pr;
    }
    mu * yp / t_plus(law, yt, pr, prt)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12 * b.abs(), "{a} against {b}");
    }

    #[test]
    fn the_conductance_takes_the_thermal_law_at_the_floor() {
        let (mu, pr, prt) = (1e-3, 0.71, 0.85);
        for law in [KADER, JAYATILLEKE] {
            for yp in [0.5, 5.0, 30.0] {
                close(
                    wall_conductance_at(law, mu, yp, yp, pr, prt),
                    wall_conductance(law, mu, yp, pr, prt),
                );
                let yt = f64::max(yp, 11.06);
                close(
                    wall_conductance_at(law, mu, yp, yt, pr, prt),
                    mu * yp / t_plus(law, yt, pr, prt),
                );
            }
        }
        // the floor lowers the conductance below y⁺ = 11.06 only
        assert!(
            wall_conductance_at(KADER, mu, 5.0, 11.06, pr, prt)
                < wall_conductance(KADER, mu, 5.0, pr, prt)
        );
    }

    #[test]
    fn kader_matches_the_formula_evaluated_apart() {
        // values of the formula in extended precision (Python, 2026-11-18)
        let table: [(f64, [f64; 3]); 4] = [
            (
                0.01,
                [
                    0.009999999999000005,
                    0.09999990000504975,
                    0.9900547815368125,
                ],
            ),
            (
                0.71,
                [0.7093535141584629, 6.087968473786469, 13.604990779252585],
            ),
            (
                7.0,
                [6.902739125663779, 42.819908941411086, 50.68738208125302],
            ),
            (
                100.0,
                [83.79879006578386, 287.97181173595175, 294.1143234202137],
            ),
        ];
        for (pr, v) in table {
            for (yp, want) in [1.0, 10.0, 100.0].into_iter().zip(v) {
                close(kader(yp, pr), want);
            }
        }
    }

    #[test]
    fn limits_of_the_wall_functions() {
        // the conduction limit and the log slope 2.12 per ln y⁺
        close(kader(1e-3, 0.71), 0.71e-3);
        let slope = (kader(2e5, 0.71) - kader(1e5, 0.71)) / 2f64.ln();
        assert!((slope - 2.12).abs() < 1e-3, "{slope}");
        // wall diffusivity: molecular where the wall law is none
        close(wall_conductance(NONE, 2.0, 30.0, 0.71, 0.85), 2.0 / 0.71);
        close(wall_conductance(KADER, 2.0, 0.0, 0.71, 0.85), 2.0 / 0.71);
    }

    #[test]
    fn jayatilleke_matches_the_formula_evaluated_apart() {
        for (yp, want) in [
            (1.0, 0.7093535141584629),
            (10.0, 5.765681315425503),
            (100.0, 13.000639520594774),
        ] {
            close(jayatilleke(yp, 0.71, 0.85), want);
        }
    }

    #[test]
    fn kays_crawford_hp_wall_values_and_core() {
        // step 21 section 6.2: wall values 1/γ with constant properties,
        // 1.02, 1.68, 2.20, 3.42 (set 2019) and 1.00, 1.66, 2.30 (set 2016)
        // for Pr 1, 10, 20 (50)
        for (pr, want) in [(1.0, 1.02), (10.0, 1.68), (20.0, 2.20), (50.0, 3.42)] {
            let w = kays_crawford_hp(0.0, pr, 1.0, PRT_KC_HP);
            assert!((w - want).abs() < 0.006, "{pr}: {w}");
        }
        for (pr, want) in [(1.0, 1.00), (10.0, 1.66), (20.0, 2.30)] {
            let w = kays_crawford_hp(0.0, pr, 1.0, PRT_KC_HP_2016);
            assert!((w - want).abs() < 0.006, "{pr}: {w}");
        }
        // the turbulent core: Pr_t → Pr_t,∞, the series and the closed
        // form meet where they switch
        for (set, inf) in [(PRT_KC_HP, 0.85), (PRT_KC_HP_2016, 0.9)] {
            for pr in [0.71, 7.0, 50.0] {
                let v = kays_crawford_hp(1e7, pr, 1.0, set);
                assert!((v - inf).abs() < 1e-6, "{set} {pr}: {v}");
                let prev = kays_crawford_hp(1e-3, pr, 1.0, set);
                assert!(v < prev, "falls from the wall value");
            }
        }
        let a = (2.0f64 * (1.0 / 0.85 - 1.0 / (0.85 + 0.166))).sqrt();
        let cp = a / 0.05;
        let lo = kays_crawford_hp(cp / 1.5 * (1.0 - 1e-9), 1.0, 1.0, PRT_KC_HP);
        let hi = kays_crawford_hp(cp / 1.5 * (1.0 + 1e-9), 1.0, 1.0, PRT_KC_HP);
        assert!((lo - hi).abs() < 1e-10, "{lo} {hi}");
        // μ* > 1 lowers the wall value; beyond 1/Pr_t,∞ the closure is 1/γ
        assert!(
            kays_crawford_hp(0.0, 20.0, 1.5, PRT_KC_HP)
                < kays_crawford_hp(0.0, 20.0, 1.0, PRT_KC_HP)
        );
        let g = 3.0 / (0.85 + 0.166);
        assert!((kays_crawford_hp(5.0, 1.0, 3.0, PRT_KC_HP) - 1.0 / g).abs() < 1e-12);
        // the dispatch
        close(
            prandtl_t(PRT_KC_HP, 0.85, 3.0, 7.0),
            kays_crawford_hp(3.0, 7.0, 1.0, PRT_KC_HP),
        );
        close(prandtl_t(PRT_CONSTANT, 0.9, 3.0, 7.0), 0.9);
    }

    #[test]
    fn the_integrated_law_carries_its_closure() {
        let law = integrated_law(false, PRT_KC_HP);
        assert_eq!(law & 0xff, INTEGRATED);
        let t = t_plus(law, 30.0, 7.0, 0.85);
        let l = super::super::wall_layer::Layer::new(
            super::super::wall_layer::VARIABLE,
            PRT_KC_HP,
            0.85,
        );
        close(t, super::super::wall_layer::profile(&l, 30.0, 7.0, 1.0).1);
        // with a constant Pr_t and van Driest's damping
        let vd = integrated_law(true, PRT_CONSTANT);
        assert!(t_plus(vd, 30.0, 7.0, 0.85) != t);
        // conductance: μ y⁺/T⁺, molecular at the wall
        close(wall_conductance(law, 2.0, 30.0, 7.0, 0.85), 2.0 * 30.0 / t);
        // near the wall all laws give Pr y⁺
        let tw = t_plus(law, 0.05, 7.0, 0.85);
        assert!((tw / 0.35 - 1.0).abs() < 1e-4, "{tw}");
    }

    #[test]
    fn kays_crawford_values_and_limits() {
        for (r, want) in [
            (1.0, 1.2916959734455915),
            (10.0, 0.9189982190150322),
            (100.0, 0.857183326364018),
        ] {
            close(kays_crawford(r, 0.71), want);
        }
        close(kays_crawford(0.0, 0.71), 1.7);
        assert_eq!(prandtl_t(PRT_CONSTANT, 0.85, 50.0, 0.71), 0.85);
    }
}
