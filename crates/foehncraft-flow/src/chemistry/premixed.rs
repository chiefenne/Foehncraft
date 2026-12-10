//! Turbulent premixed flames with a flamelet table (stage H5): the
//! Karlovitz number of the cells, at which a stretched premixed table is
//! read, and the turbulent flame speed closure of the progress variable.
//!
//! **Stretch of the cells.** A premixed table with a stretch axis
//! (`[table] karlovitz`, counterflow flamelets at Ka = a δ_L/S_L) is read
//! at the Karlovitz number of each cell, Ka = K_t δ_L/S_L with δ_L and S_L
//! of the unstretched flamelet at the cell's mixture fraction. With a
//! turbulence model the strain the flamelets feel is the turbulent
//! stretch of the intermittent turbulent net flame stretch model (ITNFS,
//! Meneveau & Poinsot 1991, Combust. Flame 86:311): K_t = Γ_K ε/k, where
//! the efficiency Γ_K of the eddies of all sizes follows from
//!
//!   log₁₀ Γ_K = −exp(−(s + 0.4))/(s + 0.4)
//!               + (1 − exp(−(s + 0.4))) (σ₁ s − 0.11),
//!   σ₁ = ⅔ (1 − ½ exp(−(u'/S_L)^⅓)),  s = log₁₀(l_t/δ_L),
//!
//! with u' = (2k/3)^½ and l_t = C_D u'³/ε (C_D = 0.37). Eddies smaller
//! than about 0.4 δ_L do not strain the flame (Γ_K → 0). A fixed
//! Karlovitz number reads the whole flow at one stretch: a fixed-strain
//! manifold predicts the consumption speed of lean hydrogen within about
//! 10 % over a wide band of strain rates, where an unstretched one is
//! about 20 % fast (Porcarelli et al. 2025, arXiv 2510.03324).
//!
//! **Turbulent flame speed closure.** With `progress_source =
//! "flame-speed"` the source of C is that of the turbulent flame speed
//! closure of Zimont (2000, Exp. Therm. Fluid Sci. 21:179) in place of the
//! table's: ω̇_C = ρ_u S_T |∇c̃| (C_b − C_u), c̃ = (C − C_u)/(C_b − C_u)
//! the normalised progress at the cell's Z, ρ_u the density of the fresh
//! mixture there and
//!
//!   S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼,  A = 0.52,
//!
//! α_u = λ/(ρ c_p) of the fresh mixture. For lean hydrogen the laminar
//! speed of the closure is better the largest consumption speed of the
//! stretched flamelets at that mixture, the leading-point speed S_L,max
//! (Lipatnikov & Chomiak 2005, Prog. Energy Combust. Sci. 31:1;
//! Venkateswaran et al. 2011, Combust. Flame 158:1602): the thermodiffusive
//! response of a lean hydrogen flame to stretch raises its turbulent speed
//! well above that of the unstretched flame, which S_L alone misses.

use serde::{Deserialize, Serialize};

/// The Karlovitz number a premixed table with a stretch axis is read at
/// (`[chemistry] karlovitz`, stage H5).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(untagged)]
pub enum Stretch {
    /// One Karlovitz number for the whole flow (a fixed-strain manifold).
    Fixed(f64),
    /// A model of the stretch of the cells.
    Model(StretchModel),
}

/// A model of the stretch of the cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum StretchModel {
    /// The ITNFS stretch Γ_K ε/k of the turbulence of each cell.
    Turbulent,
}

/// The source of the progress variable of a premixed table
/// (`[chemistry] progress_source`, stage H5).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum ProgressSource {
    /// The flamelets' source of C, read from the table.
    #[default]
    Table,
    /// The turbulent flame speed closure, ρ_u S_T |∇c̃| (C_b − C_u).
    FlameSpeed,
}

/// The laminar speed of the turbulent flame speed closure.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum LaminarSpeed {
    /// S_L of the unstretched flamelet at the cell's mixture.
    #[default]
    Unstretched,
    /// The largest consumption speed of the stretched flamelets at the
    /// cell's mixture, S_L,max (the leading point); needs a table with a
    /// stretch axis.
    LeadingPoint,
}

/// `[chemistry.turbulent_flame_speed]` (stage H5).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TurbulentFlameSpeedSection {
    /// A of S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼ (Zimont 2000: 0.52).
    #[serde(default = "default_a")]
    pub a: f64,
    /// The laminar speed: `"unstretched"` (S_L) or `"leading-point"` (the
    /// largest consumption speed of the stretched flamelets, for lean
    /// hydrogen).
    #[serde(default)]
    pub laminar_speed: LaminarSpeed,
}

fn default_a() -> f64 {
    ZIMONT_A
}

impl Default for TurbulentFlameSpeedSection {
    fn default() -> Self {
        Self {
            a: ZIMONT_A,
            laminar_speed: LaminarSpeed::default(),
        }
    }
}

/// C_D of the integral length scale, l_t = C_D u'³/ε (Zimont 2000).
pub const C_LENGTH: f64 = 0.37;

/// A of the turbulent flame speed (Zimont 2000).
pub const ZIMONT_A: f64 = 0.52;

/// The turbulent velocity and integral length scale of k and ε:
/// u' = (2k/3)^½, l_t = C_D u'³/ε. `None` without turbulence.
pub fn turbulence_scales(k: f64, eps: f64) -> Option<(f64, f64)> {
    if !(k > 0.0 && eps > 0.0) || !k.is_finite() || !eps.is_finite() {
        return None;
    }
    let u = (2.0 * k / 3.0).sqrt();
    Some((u, C_LENGTH * u * u * u / eps))
}

/// The efficiency Γ_K of the ITNFS model (Meneveau & Poinsot 1991):
/// the share of ε/k that strains a flame of speed S_L and thickness δ_L,
/// of the velocity ratio u'/S_L and the length ratio l_t/δ_L. Zero where
/// the eddies are smaller than about 0.4 δ_L (s ≤ −0.4).
pub fn itnfs_efficiency(u_over_sl: f64, lt_over_delta: f64) -> f64 {
    if !(u_over_sl > 0.0 && lt_over_delta > 0.0) {
        return 0.0;
    }
    let s = lt_over_delta.log10();
    let x = s + 0.4;
    if x <= 0.0 {
        return 0.0;
    }
    let sigma = 2.0 / 3.0 * (1.0 - 0.5 * (-u_over_sl.cbrt()).exp());
    let e = (-x).exp();
    let lg = -e / x + (1.0 - e) * (sigma * s - 0.11);
    let g = 10f64.powf(lg);
    if g.is_finite() { g } else { 0.0 }
}

/// The turbulent stretch K_t = Γ_K ε/k of a flame of speed `sl` and
/// thickness `delta` in turbulence k, ε (1/s); 0 without turbulence or
/// without a flame.
pub fn turbulent_stretch(k: f64, eps: f64, sl: f64, delta: f64) -> f64 {
    match turbulence_scales(k, eps) {
        Some((u, lt)) if sl > 0.0 && delta > 0.0 => itnfs_efficiency(u / sl, lt / delta) * eps / k,
        _ => 0.0,
    }
}

/// The turbulent flame speed of Zimont, S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼
/// (m/s), of the laminar speed `sl`, the thermal diffusivity `alpha` of
/// the fresh mixture and k, ε; 0 without turbulence or without a flame.
pub fn zimont_speed(a: f64, k: f64, eps: f64, sl: f64, alpha: f64) -> f64 {
    match turbulence_scales(k, eps) {
        Some((u, lt)) if sl > 0.0 && alpha > 0.0 => {
            a * u.powf(0.75) * sl.sqrt() * alpha.powf(-0.25) * lt.powf(0.25)
        }
        _ => 0.0,
    }
}

/// Linear interpolation of `y` over the ascending `x`, held at the ends;
/// `None` for an empty table.
pub fn interpolate(x: &[f64], y: &[f64], at: f64) -> Option<f64> {
    let n = x.len().min(y.len());
    if n == 0 {
        return None;
    }
    if at <= x[0] {
        return Some(y[0]);
    }
    if at >= x[n - 1] {
        return Some(y[n - 1]);
    }
    let j = x[..n].partition_point(|v| *v <= at).clamp(1, n - 1);
    let w = (at - x[j - 1]) / (x[j] - x[j - 1]);
    Some(y[j - 1] + w * (y[j] - y[j - 1]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itnfs_efficiency_has_its_limits() {
        // eddies below 0.4 flame thicknesses do not strain the flame, and
        // the efficiency rises from zero continuously past that size
        assert_eq!(itnfs_efficiency(5.0, 0.3), 0.0);
        assert_eq!(itnfs_efficiency(5.0, 10f64.powf(-0.4)), 0.0);
        let near = itnfs_efficiency(5.0, 10f64.powf(-0.39));
        assert!((0.0..1e-6).contains(&near), "{near}");
        // large eddies strain like the integral scale times the growth
        // of the inertial range: log10 Γ → σ₁ s − 0.11
        let (u, l): (f64, f64) = (2.0, 1e30);
        let sigma = 2.0 / 3.0 * (1.0 - 0.5 * (-u.cbrt()).exp());
        let lg = itnfs_efficiency(u, l).log10();
        assert!((lg - (sigma * 30.0 - 0.11)).abs() < 1e-9, "{lg}");
        // more efficient with larger eddies and with faster turbulence
        let g = |u: f64, l: f64| itnfs_efficiency(u, l);
        assert!(g(2.0, 10.0) < g(2.0, 100.0) && g(2.0, 100.0) < g(2.0, 1000.0));
        assert!(g(0.5, 100.0) < g(5.0, 100.0));
        // one value by hand: u'/S_L = 1, l_t/δ_L = 10
        let x: f64 = 1.4;
        let s1 = 2.0 / 3.0 * (1.0 - 0.5 * (-1.0f64).exp());
        let by_hand = 10f64.powf(-(-x).exp() / x + (1.0 - (-x).exp()) * (s1 - 0.11));
        assert!((g(1.0, 10.0) - by_hand).abs() < 1e-14);
        assert!((g(1.0, 10.0) - 1.4156).abs() < 1e-3);
    }

    #[test]
    fn turbulent_scales_and_speeds() {
        let (k, eps) = (1.5, 300.0);
        let (u, lt) = turbulence_scales(k, eps).unwrap();
        assert!((u - 1.0).abs() < 1e-15 && (lt - 0.37 / 300.0).abs() < 1e-15);
        assert!(turbulence_scales(0.0, eps).is_none());
        assert!(turbulence_scales(k, 0.0).is_none());
        // Zimont: S_T ∝ u'^¾ S_L^½ α^−¼ l_t^¼
        let (sl, alpha) = (0.5, 2e-5);
        let st = zimont_speed(ZIMONT_A, k, eps, sl, alpha);
        let by_hand = 0.52 * sl.sqrt() * alpha.powf(-0.25) * lt.powf(0.25);
        assert!((st - by_hand).abs() < 1e-12 * by_hand);
        let st4 = zimont_speed(ZIMONT_A, k, eps, 4.0 * sl, alpha);
        assert!((st4 / st - 2.0).abs() < 1e-12);
        assert_eq!(zimont_speed(ZIMONT_A, 0.0, eps, sl, alpha), 0.0);
        assert_eq!(zimont_speed(ZIMONT_A, k, eps, 0.0, alpha), 0.0);
        // the stretch is the efficiency times ε/k
        let (sl, delta) = (0.2, 4e-4);
        let kt = turbulent_stretch(k, eps, sl, delta);
        let g = itnfs_efficiency(u / sl, lt / delta);
        assert!((kt - g * eps / k).abs() < 1e-12 * kt);
        assert_eq!(turbulent_stretch(k, eps, 0.0, delta), 0.0);
    }

    #[test]
    fn interpolation_is_held_at_the_ends() {
        let x = [0.1, 0.2, 0.4];
        let y = [1.0, 3.0, 2.0];
        assert_eq!(interpolate(&x, &y, 0.0), Some(1.0));
        assert_eq!(interpolate(&x, &y, 0.5), Some(2.0));
        assert!((interpolate(&x, &y, 0.15).unwrap() - 2.0).abs() < 1e-15);
        assert!((interpolate(&x, &y, 0.3).unwrap() - 2.5).abs() < 1e-15);
        assert_eq!(interpolate(&x, &y, 0.2), Some(3.0));
        assert_eq!(interpolate(&[], &[], 0.2), None);
    }
}
