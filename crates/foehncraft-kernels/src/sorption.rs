//! Moisture of a porous or granular solid in humid air (sugar drying
//! baseline, variant 0 of the drying assessment): the water activity a_w of
//! the moisture X (kg water per kg dry solid) by a sorption isotherm, and
//! the vapour mass fraction of the gas in equilibrium with it.
//!
//! The gas at the surface holds the vapour pressure p_v = a_w(X, T) p_sat(T)
//! (p_sat of water, Wagner and Pruss 1993). Free water has a_w = 1; bound
//! water less. Three isotherms:
//!
//! - **GAB** (Guggenheim, Anderson, de Boer; van den Berg 1984):
//!   X = X_m C K a / ((1 − K a)(1 − K a + C K a)), solved for a. With K < 1
//!   the isotherm reaches X(a = 1) = X_m C K / ((1 − K)(1 − K + C K)); above
//!   it the water is free (a = 1).
//! - **Table**: a_w(X) piecewise linear through given points, held at the
//!   last activity above the last point.
//! - **Sucrose film**: crystalline sugar from a centrifuge carries its
//!   water as a film of saturated sucrose solution on the crystals. While
//!   the film lasts (X ≥ X_c) the activity is that of the saturated
//!   solution, a_sat(T): the solubility of Vavrinecz (1962) and the water
//!   activity of Norrish (1966), a_w = x_w exp(−K x_s²), K = 6.47 for
//!   sucrose (Starzak and Mathlouthi 2006 give the same within 1 % at
//!   saturation). Below X_c the remaining water is held more strongly
//!   (thin film, amorphous layer); the baseline takes a_w = a_sat X/X_c
//!   there, the falling-rate period. The film physics of variant A replaces
//!   this ramp.

use foehncraft_core::Real;

/// Molar mass of sucrose (kg/mol).
pub const SUCROSE_MOLAR_MASS: f64 = 0.342_296_5;
/// Norrish constant of sucrose solutions.
pub const NORRISH_SUCROSE: f64 = 6.47;

/// The activity of the GAB isotherm at the moisture `x`: the positive root
/// u = K a of X (C − 1) u² − (X (C − 2) − X_m C) u − X = 0 (C ≠ 1), a = 1
/// above the isotherm's moisture at a = 1.
pub fn gab_activity(x: f64, xm: f64, c: f64, k: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if k < 1.0 {
        let top = xm * c * k / ((1.0 - k) * (1.0 - k + c * k));
        if x >= top {
            return 1.0;
        }
    }
    let qa = x * (c - 1.0);
    let qb = -(x * (c - 2.0) - xm * c);
    let qc = -x;
    let u = if qa.abs() < 1e-14 * x.max(1e-300) {
        -qc / qb
    } else {
        let d = (qb * qb - 4.0 * qa * qc).max(0.0).sqrt_of();
        // the root in (0, 1/…): the stable form of (−b + √d)/(2a)
        if qb < 0.0 {
            (-qb + d) / (2.0 * qa)
        } else {
            2.0 * (-qc) / (qb + d)
        }
    };
    (u / k).min(1.0)
}

/// a_w(X) piecewise linear through the points `p` (X ascending), linear
/// from zero below the first point, the last activity above the last.
pub fn table_activity(p: &[(f64, f64)], x: f64) -> f64 {
    let Some(&(x0, a0)) = p.first() else {
        return 1.0;
    };
    if x <= x0 {
        return if x0 > 0.0 { a0 * x / x0 } else { a0 };
    }
    for w in p.windows(2) {
        let ((xa, aa), (xb, ab)) = (w[0], w[1]);
        if x <= xb {
            return aa + (ab - aa) * (x - xa) / (xb - xa);
        }
    }
    p.last().map_or(1.0, |l| l.1)
}

/// The solubility of sucrose in water (kg sucrose per kg solution) at `t`
/// (K): Vavrinecz (1962), w = 64.447 + 0.08222 ϑ + 1.6169·10⁻³ ϑ² −
/// 1.558·10⁻⁶ ϑ³ − 4.63·10⁻⁸ ϑ⁴ (%, ϑ in °C, 0 to 90 °C; held at the ends
/// outside).
pub fn sucrose_solubility(t: f64) -> f64 {
    let th = (t - 273.15).clamp(0.0, 90.0);
    (64.447 + 0.08222 * th + 1.6169e-3 * th * th
        - 1.558e-6 * th * th * th
        - 4.63e-8 * th * th * th * th)
        / 100.0
}

/// The water activity of a sucrose solution with the sucrose mass fraction
/// `w` (Norrish 1966).
pub fn sucrose_activity(w: f64) -> f64 {
    let ns = w / SUCROSE_MOLAR_MASS;
    let nw = (1.0 - w) / crate::evaporation::water::MOLAR_MASS;
    let xs = ns / (ns + nw);
    (1.0 - xs) * (-NORRISH_SUCROSE * xs * xs).exp_of()
}

/// The water activity of a saturated sucrose solution at `t` (K).
pub fn sucrose_saturated_activity(t: f64) -> f64 {
    sucrose_activity(sucrose_solubility(t))
}

/// The vapour mass fraction of a gas with the water activity `a` at the
/// surface temperature `t` (K) and the pressure `p` (Pa), with the molar
/// mass `m_dry` of the gas without the vapour (kg/mol).
pub fn surface_fraction(a: f64, t: f64, p: f64, m_dry: f64) -> f64 {
    let ps = crate::evaporation::water::saturation_pressure(t);
    crate::evaporation::surface_fraction(a * ps, p, crate::evaporation::water::MOLAR_MASS, m_dry)
}

/// The latent heat of water (J/kg) at `t` (K) with the constant heat
/// capacities of the vapour `cpv` and of the liquid `cw` (Kirchhoff):
/// L(T) = 2.4417·10⁶ + (c_pv − c_w)(T − 298.15).
pub fn latent_heat(t: f64, cpv: f64, cw: f64) -> f64 {
    2.4417e6 + (cpv - cw) * (t - 298.15)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The GAB activity inverts the isotherm.
    #[test]
    fn gab_inverts_its_isotherm() {
        let (xm, c, k) = (0.06, 10.0, 0.9);
        for a in [0.05, 0.2, 0.5, 0.8, 0.95, 1.0] {
            let x = xm * c * k * a / ((1.0 - k * a) * (1.0 - k * a + c * k * a));
            let back = gab_activity(x, xm, c, k);
            assert!((back - a).abs() < 1e-10, "a {a}: {back}");
        }
        assert_eq!(gab_activity(10.0, xm, c, k), 1.0);
        assert_eq!(gab_activity(0.0, xm, c, k), 0.0);
    }

    /// A saturated sucrose solution has a_w ≈ 0.85 at 25 °C (published
    /// values 0.84 to 0.86) and a solubility of 67.5 % (Vavrinecz).
    #[test]
    fn saturated_sucrose_solution_at_room_temperature() {
        let w = sucrose_solubility(298.15);
        assert!((w - 0.6747).abs() < 1e-3, "{w}");
        let a = sucrose_saturated_activity(298.15);
        assert!((0.84..0.86).contains(&a), "{a}");
    }

    /// Free water in air at 1 atm, 25 °C: Y_s = 0.0197.
    #[test]
    fn surface_fraction_of_free_water() {
        let y = surface_fraction(1.0, 298.15, 101_325.0, 0.028_965);
        assert!((y - 0.0197).abs() < 2e-4, "{y}");
    }
}
