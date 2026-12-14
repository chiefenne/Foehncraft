//! Kernel bodies of cavitation in the two-fluid model (step 36, stage
//! CV1, D470 to D473): the rate of vapour made or condensed from the
//! pressure, after the Rayleigh–Plesset equation without its inertia and
//! surface-tension terms, on the interfacial area of a transported bubble
//! number density, and the heat the mass transfer takes from the liquid.
//!
//! As the other kernel modules, every body computes the outputs of one
//! index from its inputs (a gather), so CPU loops and GPU threads give
//! bitwise the same values (D31).
//!
//! **Bubble size.** n (1/m³) bubbles per volume of mixture, each of
//! diameter d = (6 α_v/(π n))^⅓, bounded by the nucleus diameter d₀ below
//! (a cell with less vapour than the nuclei hold, n π d₀³/6, still has
//! nuclei of size d₀) and by `d_max` above (a larger bubble breaks up: n
//! rises to 6 α_v/(π d_max³), [`size`]).
//!
//! **Rate** ([`rate`]): the growth speed of a bubble at a pressure
//! difference Δ = p_v − p is Ṙ = √(2/3 |Δ|/ρ_l) (Rayleigh 1917, Plesset
//! 1949, the asymptotic speed of the inertial equation), so the vapour
//! mass made per volume is
//!
//!   Γ = sign(Δ) ρ_v a_i √(2/3 |Δ|/ρ_l),  a_i = n π d²,
//!
//! the same form as the model of Schnerr & Sauer (2001) with the number
//! density transported instead of fixed. Over a time step the speed is
//! integrated at the frozen pressure ([`step`]: the diameter moves by
//! 2 Ṙ Δt, the nuclei first fill to d₀), so a step of any size follows the
//! bubble's growth exactly and Γ is the vapour of that step. Its
//! slope −∂Γ/∂p ≥ 0 goes onto the diagonal of the pressure equation (the
//! continuity source Γ (1/ρ_v − 1/ρ_l) implicit in p, as Senocak & Shyy
//! 2002 in the one-fluid form). The slope is the chord |Γ|/|Δ| through
//! Γ = 0 at p = p_v (the source linearisation of Patankar 1980, section
//! 7.2), at least the tangent with |Δ| at least `dp_min`: the tangent of
//! Γ ∝ √|Δ| is half the chord, and Newton's step with it takes a cell
//! near p_v from Δ to −Δ, so the outer iterations of a cavity swung
//! between growth and collapse without converging (CV1: the continuity
//! of every outer iteration stayed at 5e-4 to 2e-3 of the throughflow);
//! the chord takes it to p_v ([`CHORD_DP_MIN`]). Bounds: one
//! step makes vapour until `alpha_max` at most ([`VAPOUR_MAX`] by default:
//! the liquid momentum of a cell without liquid has no row; with the
//! blending of the continuous phase a sheet cavity fills its cells to
//! [`VAPOUR_MAX_BLENDED`], CV2) and condenses at most the vapour above
//! `floor`; a bound that acts makes the rate independent of p (no
//! diagonal).
//!
//! **After the pressure correction** ([`corrected`]): the pressure
//! equation holds the rate linear in the correction p′, Γ − s p′ with the
//! slope s;
//! the vapour, the continuity source and the heat of the step take that
//! rate, so the fluxes and the fractions carry the same volume in every
//! outer iteration, also when the iterations stop at their cap (CV2).
//!
//! **Vapour pressure**: a number, or p_sat(T_l) of IF97 from the liquid's
//! temperature, so that the heat the vapour takes lowers p_v (the thermal
//! delay of cavitation in hot water and cryogens). The interface sits at
//! T_s = T_sat(p_v); vapour made takes h_fg(T_s) plus the heat to bring
//! the liquid to T_s from the liquid, condensed vapour gives h_fg plus its
//! own superheat back (the form of the phase change of MP5c, so the heat
//! ledger with the latent part of the vapour closes).

use crate::{liquids, steam};
use foehncraft_core::math::{pow, sqrt};

/// The vapour pressure is the number `p_v`.
pub const VAPOUR_PRESSURE_CONSTANT: u32 = 0;
/// The vapour pressure is p_sat(T_l) of IAPWS-IF97.
pub const VAPOUR_PRESSURE_WATER: u32 = 1;
/// The vapour pressure is p_sat(T_l) of a liquid of the library
/// ([`crate::liquids`], `liquid` its index in [`crate::liquids::ALL`]):
/// the cryogens of Hord's experiments (CV2b).
pub const VAPOUR_PRESSURE_LIBRARY: u32 = 2;

/// The largest vapour fraction the rate makes in a cell by default: the
/// liquid keeps at least a tenth of the cell.
pub const VAPOUR_MAX: f64 = 0.9;

/// The default largest vapour fraction with the blending of the
/// continuous phase (MP5e): the vapour becomes the continuous phase of a
/// sheet cavity and the liquid keeps a hundredth (CV2).
pub const VAPOUR_MAX_BLENDED: f64 = 0.99;

const PI: f64 = core::f64::consts::PI;

/// The smallest |p_v − p| (Pa) of the chord slope: a cell of a cavity sits
/// within a few pascals of p_v, where the chord |Γ|/|Δ| of Γ ∝ √|Δ| is
/// steep; floored at `dp_min` (10 Pa) the slope fell below the chord there
/// and Newton's step swung such cells between growth and collapse (the
/// cloud of the slot orifice, p − p_v = ±4 Pa from one outer iteration to
/// the next, CV2).
pub const CHORD_DP_MIN: f64 = 1e-3;

/// The constants of cavitation (shared by the CPU and the GPU: `repr(C)`).
#[repr(C)]
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct CavitationConst {
    /// [`VAPOUR_PRESSURE_CONSTANT`], [`VAPOUR_PRESSURE_WATER`] or
    /// [`VAPOUR_PRESSURE_LIBRARY`].
    pub model: u32,
    /// The index of the liquid in [`crate::liquids::ALL`]
    /// ([`VAPOUR_PRESSURE_LIBRARY`]).
    pub liquid: u32,
    /// The vapour pressure (Pa) of the constant model.
    pub p_v: f64,
    /// The nucleus diameter d₀ and the largest diameter (m).
    pub d0: f64,
    /// See `d0`.
    pub d_max: f64,
    /// The vapour fraction that condensation leaves.
    pub floor: f64,
    /// The smallest |p_v − p| (Pa) of the derivative.
    pub dp_min: f64,
    /// The bubbles per volume (1/m³) at the inflows and at the start.
    pub n0: f64,
    /// The largest vapour fraction the rate makes in a cell.
    pub alpha_max: f64,
}

/// The vapour pressure (Pa) at the liquid temperature `t_l` (K).
#[inline(always)]
pub fn vapour_pressure(c: &CavitationConst, t_l: f64) -> f64 {
    if c.model == VAPOUR_PRESSURE_WATER {
        steam::p_sat(t_l.clamp(steam::T_MIN, steam::T_CRIT - 1e-6))
    } else if c.model == VAPOUR_PRESSURE_LIBRARY {
        liquids::by_index(c.liquid).saturation_pressure(t_l)
    } else {
        c.p_v
    }
}

/// The interface temperature T_s (K) and h_fg (J/kg) at T_s: T_sat(p_v)
/// of IF97 (T_l itself for the vapour pressure of the liquid; for a liquid
/// of the library its latent heat at T_l within the range of its fits).
#[inline(always)]
pub fn interface(c: &CavitationConst, t_l: f64, p_v: f64) -> (f64, f64) {
    if c.model == VAPOUR_PRESSURE_LIBRARY {
        let l = liquids::by_index(c.liquid);
        let ts = t_l.clamp(l.t_min, 0.999 * l.tc);
        return (ts, l.latent_heat(ts));
    }
    let p = p_v.clamp(steam::P_SAT_MIN, steam::P_CRIT * (1.0 - 1e-9));
    let ts = if c.model == VAPOUR_PRESSURE_WATER {
        t_l.clamp(steam::T_MIN, steam::T_CRIT - 1e-6)
    } else {
        steam::t_sat(p)
    };
    let ps = steam::p_sat(ts).clamp(steam::P_SAT_MIN, steam::P_CRIT * (1.0 - 1e-9));
    (ts, steam::region2(ps, ts).h - steam::region1(ps, ts).h)
}

/// The bubble diameter (m) and the number density (1/m³) after break-up
/// of `n` bubbles holding the vapour fraction `alpha`.
#[inline(always)]
pub fn size(c: &CavitationConst, alpha: f64, n: f64) -> (f64, f64) {
    let a = alpha.max(0.0);
    let n = n.max(0.0);
    let big = 6.0 * a / (PI * c.d_max * c.d_max * c.d_max);
    let n = n.max(big);
    if n <= 0.0 {
        return (c.d0, 0.0);
    }
    let v = 6.0 * a / (PI * n);
    let d = if v > 0.0 { pow(v, 1.0 / 3.0) } else { 0.0 };
    let d = d.clamp(c.d0, c.d_max);
    (d, n)
}

/// The rate of one cell.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Rate {
    /// Vapour made per volume (kg/(m³ s)); negative: condensed.
    pub gamma: f64,
    /// The slope −∂Γ/∂p of the pressure equation (kg/(m³ s Pa)): the
    /// chord |Γ|/|p_v − p|, at least the tangent; 0 where a bound acts.
    pub dgdp: f64,
    /// The interfacial area per volume (1/m).
    pub area: f64,
    /// The diameter (m).
    pub d: f64,
}

/// The vapour fraction after a step `dt` of bubble growth or collapse at
/// the wall speed `u` (m/s; > 0 growth, < 0 collapse) of `n` bubbles per
/// volume holding the fraction `alpha`, and its derivative ∂α/∂|u|
/// (the Rayleigh–Plesset speed integrated over the step at a frozen
/// pressure: the diameter moves by 2 u Δt).
#[inline(always)]
pub fn step(c: &CavitationConst, alpha: f64, n: f64, u: f64, dt: f64) -> (f64, f64) {
    let a = alpha.max(0.0);
    if n <= 0.0 {
        return (a, 0.0);
    }
    let k = PI * n;
    let cube = |d: f64| k * d * d * d / 6.0;
    let v = 6.0 * a / k;
    let d = if v > 0.0 { pow(v, 1.0 / 3.0) } else { 0.0 };
    if u >= 0.0 {
        // growth; below the volume of the nuclei the area is that of d₀
        let full = cube(c.d0);
        if a < full {
            let fill = (full - a) / (k * c.d0 * c.d0 * u.max(f64::MIN_POSITIVE));
            if fill >= dt {
                return (a + k * c.d0 * c.d0 * u * dt, k * c.d0 * c.d0 * dt);
            }
            let dn = c.d0 + 2.0 * u * (dt - fill);
            return (cube(dn), k * dn * dn * dt);
        }
        let dn = d + 2.0 * u * dt;
        (cube(dn), k * dn * dn * dt)
    } else {
        let dn = (d + 2.0 * u * dt).max(0.0);
        (cube(dn), k * dn * dn * dt)
    }
}

/// The rate at the absolute pressure `p` (Pa) and the vapour pressure
/// `p_v`, for the vapour fraction `alpha`, the liquid fraction `alpha_l`,
/// `n` bubbles per volume and the densities of vapour and liquid, over a
/// step `dt`: Γ = ρ_v (α(t + Δt) − α(t))/Δt of [`step`] (→ ρ_v a_i Ṙ for
/// a short step), bounded.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub fn rate(
    c: &CavitationConst,
    p: f64,
    p_v: f64,
    alpha: f64,
    alpha_l: f64,
    n: f64,
    rho_v: f64,
    rho_l: f64,
    dt: f64,
) -> Rate {
    let (d, n) = size(c, alpha, n);
    let area = n * PI * d * d;
    let delta = p_v - p;
    let speed = sqrt(2.0 * delta.abs() / (3.0 * rho_l));
    let u = if delta >= 0.0 { speed } else { -speed };
    let a = alpha.max(0.0);
    let (an, da) = step(c, a, n, u, dt);
    let mut gamma = rho_v * (an - a) / dt;
    // the tangent ∂Γ/∂|Δ| = ρ_v/Δt ∂α/∂|u| · |u|/(2 |Δ|), |Δ| at least
    // dp_min, and the chord |Γ|/|Δ|: the larger
    let tangent =
        rho_v / dt * da * sqrt(2.0 / (3.0 * rho_l)) / (2.0 * sqrt(delta.abs().max(c.dp_min)));
    let chord = gamma.abs() / delta.abs().max(CHORD_DP_MIN);
    let mut dgdp = tangent.max(chord);
    let (down, up) = bounds(c, alpha, alpha_l, rho_v, dt);
    if gamma > up {
        gamma = up;
        dgdp = 0.0;
    } else if gamma < down {
        gamma = down;
        dgdp = 0.0;
    }
    Rate {
        gamma,
        dgdp,
        area,
        d,
    }
}

/// The saturation temperature (K) at the absolute pressure `p` and the
/// slope dp_s/dT (Pa/K) there, of the liquid of a temperature-dependent
/// vapour pressure ([`VAPOUR_PRESSURE_WATER`], [`VAPOUR_PRESSURE_LIBRARY`]),
/// the pressure held within the range of the saturation line.
#[inline(always)]
pub fn saturation_at(c: &CavitationConst, p: f64) -> (f64, f64) {
    if c.model == VAPOUR_PRESSURE_LIBRARY {
        let l = liquids::by_index(c.liquid);
        let ts = l.saturation_temperature(p);
        return (ts, l.saturation_slope(ts));
    }
    let lo = steam::p_sat(steam::T_MIN + 0.02);
    let ts = steam::t_sat(p.clamp(lo, steam::P_CRIT * 0.999));
    let dt = 0.01;
    let slope = (steam::p_sat(ts + dt) - steam::p_sat(ts - dt)) / (2.0 * dt);
    (ts, slope)
}

/// The thermal bound of the rate `r` (CV2b): the latent heat of one step
/// cannot take the liquid of the cell past the saturation temperature of
/// its pressure, T_s(p). Vapour made cools the liquid by Γ Δt h_fg/C_l,
/// C_l = α_l ρ_l c_l, and the growth stops where p_v(T_l) has fallen to
/// p, so Γ ≤ C_l (T_l − T_s(p))/(h_fg Δt); condensed vapour heats it at
/// most to T_s(p) likewise. Where the bound acts, its own slope
/// C_l/(h_fg Δt dp_s/dT) is −∂Γ/∂p. In water at room temperature the
/// liquid's heat holds hundreds of times the vapour of a step and the
/// bound does not act; in a cryogen, whose vapour is hundreds of times
/// denser, it is the thermal delay of cavitation, and without it the few
/// per cent of liquid in a sheet cavity were heated by condensation past
/// the critical temperature (Hord's ogive in nitrogen, liquid at 180 K).
/// Only for a vapour pressure of the liquid temperature.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub fn thermal_bound(
    c: &CavitationConst,
    r: Rate,
    p: f64,
    t_l: f64,
    alpha_l: f64,
    rho_l: f64,
    cp_l: f64,
    dt: f64,
) -> Rate {
    if c.model == VAPOUR_PRESSURE_CONSTANT || r.gamma == 0.0 {
        return r;
    }
    let (_, h_fg) = interface(c, t_l, vapour_pressure(c, t_l));
    let (ts, slope) = saturation_at(c, p);
    let cap = alpha_l.max(0.0) * rho_l * cp_l / (h_fg.max(1.0) * dt);
    let mut out = r;
    if r.gamma > 0.0 {
        let most = cap * (t_l - ts).max(0.0);
        if r.gamma > most {
            out.gamma = most;
            out.dgdp = cap / slope.max(1e-12);
        }
    } else {
        let most = cap * (ts - t_l).max(0.0);
        if -r.gamma > most {
            out.gamma = -most;
            out.dgdp = cap / slope.max(1e-12);
        }
    }
    out
}

/// The bounds (down ≤ 0 ≤ up) of the rate of one step: the vapour above
/// `floor` condenses at most, the vapour grows until `alpha_max` at most.
#[inline(always)]
pub fn bounds(c: &CavitationConst, alpha: f64, alpha_l: f64, rho_v: f64, dt: f64) -> (f64, f64) {
    let up = (alpha_l - (1.0 - c.alpha_max)).max(0.0) * rho_v / dt;
    let down = -(alpha - c.floor).max(0.0) * rho_v / dt;
    (down, up)
}

/// The rate `r` after the pressure correction `dp` (Pa) of the solver:
/// Γ − s p′ with the slope s of [`Rate::dgdp`], the rate the pressure
/// equation held (linear in p′), within the [`bounds`] of the step.
#[inline(always)]
pub fn corrected(
    c: &CavitationConst,
    r: &Rate,
    dp: f64,
    alpha: f64,
    alpha_l: f64,
    rho_v: f64,
    dt: f64,
) -> f64 {
    let (down, up) = bounds(c, alpha.max(0.0), alpha_l, rho_v, dt);
    (r.gamma - r.dgdp * dp).max(down).min(up)
}

/// The heat sources of the liquid and the vapour (W/m³ and W/(m³ K)) of
/// the rate `gamma` with the interface at `t_s` (h_fg `h_fg`), the vapour
/// exchanging `h_g` (W/(m³ K)) with the interface: (su_l, sp_l, su_g,
/// sp_g), the source of a phase su + sp T.
///
/// Where the interface sits at the liquid's own temperature (`t_s ==
/// t_l`: a vapour pressure of the liquid temperature), the heat the vapour
/// gives the interface, and the superheat of the vapour condensed, reach
/// the liquid implicit in T_l, (h_g + Γ⁻ c_g)(T_g − T_l) with its slope on
/// the liquid's diagonal; the sum of the sources at T_l is the same. Taken
/// explicitly, the exchange of a cell with a few per cent of liquid, h_g
/// Δt hundreds of times its heat capacity α_l ρ_l c_l, swung the liquid's
/// temperature by hundreds of kelvin (CV2b, Hord's ogive in nitrogen).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub fn heat(
    gamma: f64,
    t_s: f64,
    h_fg: f64,
    t_l: f64,
    t_g: f64,
    cp_l: f64,
    cp_g: f64,
    h_g: f64,
) -> (f64, f64, f64, f64) {
    let made = gamma.max(0.0);
    let gone = (-gamma).max(0.0);
    // the vapour: made at T_s, relaxing to T_s; the heat it gives the
    // interface goes to the liquid
    let ag = h_g + made * cp_g;
    // the liquid: the latent heat of the vapour made (and its heating to
    // T_s), the latent heat and the superheat of the vapour condensed,
    // the condensate arriving at T_s
    if t_s == t_l {
        let k = h_g + gone * cp_g;
        let su_l = (gone - made) * h_fg + k * t_g + gone * cp_l * t_s;
        return (su_l, -gone * cp_l - k, ag * t_s, -ag);
    }
    let su_l = -made * (h_fg + cp_l * (t_s - t_l))
        + gone * (h_fg + cp_g * (t_g - t_s))
        + h_g * (t_g - t_s)
        + gone * cp_l * t_s;
    (su_l, -gone * cp_l, ag * t_s, -ag)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> CavitationConst {
        CavitationConst {
            model: VAPOUR_PRESSURE_CONSTANT,
            liquid: 0,
            p_v: 2339.0,
            d0: 1e-5,
            d_max: 1e-3,
            floor: 0.0,
            dp_min: 10.0,
            n0: 1e10,
            alpha_max: VAPOUR_MAX,
        }
    }

    #[test]
    fn size_from_the_number_density() {
        let c = water();
        // nuclei only: d0
        let (d, n) = size(&c, 0.0, 1e10);
        assert_eq!((d, n), (1e-5, 1e10));
        // α = n π d³/6 with d = 50 µm
        let a = 1e10 * PI * 5e-5_f64.powi(3) / 6.0;
        let (d, _) = size(&c, a, 1e10);
        assert!((d - 5e-5).abs() < 1e-14, "{d}");
        // break-up: the diameter stays at d_max, n rises
        let (d, n) = size(&c, 0.5, 1e8);
        assert!((d - 1e-3).abs() < 1e-12, "{d}");
        assert!((n * PI * 1e-9 / 6.0 - 0.5).abs() < 1e-12);
    }

    #[test]
    fn rate_is_the_rayleigh_plesset_speed() {
        let c = water();
        let (rv, rl) = (0.0173, 998.0);
        let a = 1e10 * PI * 5e-5_f64.powi(3) / 6.0;
        let p = 2339.0 - 1e4;
        // a short step: Γ = ρ_v a_i Ṙ
        let r = rate(&c, p, 2339.0, a, 1.0 - a, 1e10, rv, rl, 1e-9);
        let area = 1e10 * PI * 2.5e-9;
        let exact = rv * area * (2.0 / 3.0 * 1e4 / rl).sqrt();
        assert!(
            (r.gamma - exact).abs() < 1e-3 * exact,
            "{} {exact}",
            r.gamma
        );
        let s = rate(&c, 2339.0 + 1e4, 2339.0, a, 1.0 - a, 1e10, rv, rl, 1e-9);
        assert!((s.gamma + exact).abs() < 1e-3 * exact);
        // the slope: the chord |Γ|/|Δ|, twice the tangent of a short step
        // (Γ ∝ √|Δ|), against a finite difference
        for (p, dt) in [(p, 1e-9), (2339.0 + 1e4, 1e-9)] {
            let r = rate(&c, p, 2339.0, a, 1.0 - a, 1e10, rv, rl, dt);
            assert!((r.dgdp - r.gamma.abs() / 1e4).abs() < 1e-12 * r.dgdp);
            let h = 1e-2;
            let up = rate(&c, p + h, 2339.0, a, 1.0 - a, 1e10, rv, rl, dt).gamma;
            let dn = rate(&c, p - h, 2339.0, a, 1.0 - a, 1e10, rv, rl, dt).gamma;
            let fd = -(up - dn) / (2.0 * h);
            assert!((r.dgdp - 2.0 * fd).abs() < 1e-3 * fd, "{} {fd}", r.dgdp);
        }
        // near p_v (within dp_min) still the chord
        let r = rate(&c, 2339.0 - 4.0, 2339.0, a, 1.0 - a, 1e10, rv, rl, 1e-9);
        assert!((r.dgdp - r.gamma.abs() / 4.0).abs() < 1e-12 * r.dgdp);
        // at p_v itself (no rate) the tangent with |Δ| = dp_min
        let r = rate(&c, 2339.0, 2339.0, a, 1.0 - a, 1e10, rv, rl, 1e-9);
        let tangent = rv / 1e-9 * 1e10 * PI * 2.5e-9 * 1e-9 * (2.0 / (3.0 * rl)).sqrt()
            / (2.0 * c.dp_min.sqrt());
        assert!(
            r.gamma.abs() < 1e-9 && (r.dgdp / tangent - 1.0).abs() < 1e-6,
            "{r:?}"
        );
    }

    #[test]
    fn steps_follow_the_bubble_exactly() {
        // 100 steps of 10 µs at 1339 Pa below p_v: d = d₀ + 2 Ṙ (t − d₀/(6 Ṙ))
        let c = CavitationConst {
            d_max: 5e-3,
            ..water()
        };
        let (n, rv, rl): (f64, f64, f64) = (1e8, 0.0074, 998.2);
        let u = (2.0 / 3.0 * 1339.0 / rl).sqrt();
        let mut a = 0.0;
        for _ in 0..100 {
            let r = rate(&c, 1000.0, 2339.0, a, 1.0 - a, n, rv, rl, 1e-5);
            a += 1e-5 * r.gamma / rv;
        }
        let d = (6.0 * a / (PI * n)).powf(1.0 / 3.0);
        let exact = 1e-5 + 2.0 * u * (1e-3 - 1e-5 / (6.0 * u));
        assert!((d - exact).abs() < 1e-9 * exact, "{d} {exact}");
        // and the collapse back: d − 2 Ṙ t to zero
        let mut b = a;
        for _ in 0..50 {
            let r = rate(&c, 2339.0 + 1339.0, 2339.0, b, 1.0 - b, n, rv, rl, 1e-5);
            b += 1e-5 * r.gamma / rv;
        }
        let d2 = (6.0 * b / (PI * n)).powf(1.0 / 3.0);
        assert!((d2 - (exact - 2.0 * u * 5e-4)).abs() < 1e-9 * exact, "{d2}");
    }

    #[test]
    fn bounds_of_one_step() {
        let c = water();
        // a huge rate: at most up to VAPOUR_MAX in one step
        let r = rate(&c, -1e9, 2339.0, 0.5, 0.5, 1e14, 0.0173, 998.0, 1.0);
        assert!((r.gamma - (VAPOUR_MAX - 0.5) * 0.0173).abs() < 1e-15);
        assert_eq!(r.dgdp, 0.0);
        let f = CavitationConst { floor: 0.01, ..c };
        let r = rate(&f, 1e9, 2339.0, 0.5, 0.5, 1e14, 0.0173, 998.0, 1.0);
        assert!((r.gamma + 0.49 * 0.0173).abs() < 1e-15);
        // with the blending: up to VAPOUR_MAX_BLENDED
        let b = CavitationConst {
            alpha_max: VAPOUR_MAX_BLENDED,
            ..c
        };
        let r = rate(&b, -1e9, 2339.0, 0.5, 0.5, 1e14, 0.0173, 998.0, 1.0);
        assert!((r.gamma - (VAPOUR_MAX_BLENDED - 0.5) * 0.0173).abs() < 1e-15);
    }

    #[test]
    fn rate_after_the_pressure_correction() {
        // Γ − s p′ with the chord s: zero where the correction brings the
        // pressure to p_v, the rate of the new pressure where it brings it
        // halfway for Γ ∝ √|Δ| (within 1/(2 + √2) of the change), and always
        // within the bounds of the step
        let c = water();
        let (rv, rl, dt) = (0.0173, 998.0, 1e-9);
        let a = 1e10 * PI * 5e-5_f64.powi(3) / 6.0;
        for p in [2339.0 - 3e3, 2339.0 + 2e3] {
            let r = rate(&c, p, 2339.0, a, 1.0 - a, 1e10, rv, rl, dt);
            let g = corrected(&c, &r, 2339.0 - p, a, 1.0 - a, rv, dt);
            assert!(g.abs() < 1e-12 * r.gamma.abs(), "{g}");
            // a correction of 1 %: the chord is the secant through p_v
            let dp = 0.01 * (2339.0 - p);
            let g = corrected(&c, &r, dp, a, 1.0 - a, rv, dt);
            let exact = rate(&c, p + dp, 2339.0, a, 1.0 - a, 1e10, rv, rl, dt).gamma;
            assert!((g - exact).abs() < 0.006 * exact.abs(), "{g} {exact}");
            // a large correction stays within the bounds
            let (down, up) = bounds(&c, a, 1.0 - a, rv, dt);
            for dp in [-1e12, 1e12] {
                let g = corrected(&c, &r, dp, a, 1.0 - a, rv, dt);
                assert!((down..=up).contains(&g), "{g}");
            }
        }
    }

    #[test]
    fn heat_of_the_mass_transfer_is_kept() {
        // the change of Σ heat of a cell with the latent part of the
        // vapour ((c_l − c_g) T_s + h_fg per kg) is the sum of the sources
        let (cl, cg, ts, hfg) = (4180.0, 2000.0, 300.0, 2.4e6);
        for (gamma, tl, tg, hg) in [
            (0.3, 301.0, 305.0, 0.0),
            (-0.2, 299.0, 310.0, 50.0),
            (0.1, 300.5, 290.0, 7.0),
        ] {
            let (sul, spl, sug, spg) = heat(gamma, ts, hfg, tl, tg, cl, cg, hg);
            let sources = sul + spl * tl + sug + spg * tg;
            // the mass moved at the temperatures of its phases and the
            // latent part of the vapour
            let change = -gamma * cl * tl + gamma * cg * tg + gamma * ((cl - cg) * ts + hfg);
            assert!(
                (sources + change).abs() < 1e-9 * hfg,
                "{gamma}: {sources} {change}"
            );
            // the interface at the liquid's temperature (CV2b): the same
            // sum, the vapour's exchange implicit in T_l
            let (sul, spl, sug, spg) = heat(gamma, tl, hfg, tl, tg, cl, cg, hg);
            let sources = sul + spl * tl + sug + spg * tg;
            let change = -gamma * cl * tl + gamma * cg * tg + gamma * ((cl - cg) * tl + hfg);
            assert!(
                (sources + change).abs() < 1e-9 * hfg,
                "{gamma}: {sources} {change}"
            );
            assert_eq!(spl, -(-gamma).max(0.0) * cl - hg - (-gamma).max(0.0) * cg);
        }
    }

    #[test]
    fn vapour_pressure_of_water() {
        let c = CavitationConst {
            model: VAPOUR_PRESSURE_WATER,
            ..water()
        };
        let p = vapour_pressure(&c, 293.15);
        assert!((p - 2339.2).abs() < 1.0, "{p}");
        let (ts, hfg) = interface(&c, 293.15, p);
        assert_eq!(ts, 293.15);
        assert!((hfg - 2.4535e6).abs() < 2e3, "{hfg}");
    }

    #[test]
    fn vapour_pressure_of_a_cryogen() {
        // liquid nitrogen of the library (CV2b): Hord's run 312D gives
        // 18.75 N/cm² at 83.00 K (NIST about 187.3 kPa)
        let i = crate::liquids::index_of("nitrogen").unwrap();
        let c = CavitationConst {
            model: VAPOUR_PRESSURE_LIBRARY,
            liquid: i,
            ..water()
        };
        let p = vapour_pressure(&c, 83.0);
        assert!((p / 187_500.0 - 1.0).abs() < 3e-3, "{p}");
        // the interface at the liquid's temperature with its latent heat
        // (NIST: 191.4 kJ/kg at 83 K)
        let (ts, hfg) = interface(&c, 83.0, p);
        assert_eq!(ts, 83.0);
        assert!((hfg / 191.4e3 - 1.0).abs() < 5e-3, "{hfg}");
        // below the triple point the fits hold their lowest temperature
        let (ts, _) = interface(&c, 50.0, p);
        assert_eq!(ts, crate::liquids::NITROGEN.t_min);
    }

    #[test]
    fn latent_heat_stops_at_the_saturation_temperature() {
        // CV2b: a cloud cell of liquid nitrogen at 83 K with 20 % liquid,
        // 2 kPa below p_v: the Rayleigh–Plesset rate of a 2 µs step would
        // cool its liquid past T_s(p) (0.11 K lower), where the growth stops
        let i = crate::liquids::index_of("nitrogen").unwrap();
        let c = CavitationConst {
            model: VAPOUR_PRESSURE_LIBRARY,
            liquid: i,
            alpha_max: VAPOUR_MAX_BLENDED,
            ..water()
        };
        let (rho_l, cp_l, rho_v, dt, t_l, alpha_l) = (779.75, 2075.6, 7.6, 2e-6, 83.0, 0.2);
        let pv = vapour_pressure(&c, t_l);
        let p = pv - 2e3;
        let n = 1e12;
        let r = rate(&c, p, pv, 1.0 - alpha_l, alpha_l, n, rho_v, rho_l, dt);
        let b = thermal_bound(&c, r, p, t_l, alpha_l, rho_l, cp_l, dt);
        let (ts, slope) = saturation_at(&c, p);
        let (_, h_fg) = interface(&c, t_l, pv);
        let cooled = b.gamma * dt * h_fg / (alpha_l * rho_l * cp_l);
        assert!(
            r.gamma > b.gamma && b.gamma > 0.0,
            "{} {}",
            r.gamma,
            b.gamma
        );
        assert!((t_l - cooled - ts).abs() < 1e-9, "{cooled} {ts}");
        // its slope is that of the bound: C_l/(h_fg Δt dp_s/dT)
        let cap = alpha_l * rho_l * cp_l / (h_fg * dt);
        assert!((b.dgdp * slope / cap - 1.0).abs() < 1e-12);
        // the saturation temperature of the pressure: p_s(T_s) = p
        let ps = crate::liquids::NITROGEN.saturation_pressure(ts);
        assert!((ps / p - 1.0).abs() < 1e-9, "{ps} {p}");
        // vapour of a sheet cell (1 % liquid) condensing 60 kPa above p_v
        // would heat the liquid by about 100 K in one step (the ogive run
        // that diverged with liquid at 180 K); it heats it to T_s(p)
        let p = pv + 60e3;
        let r = rate(&c, p, pv, 0.99, 0.01, n, rho_v, rho_l, dt);
        let b = thermal_bound(&c, r, p, t_l, 0.01, rho_l, cp_l, dt);
        let (ts, _) = saturation_at(&c, p);
        let free = -r.gamma * dt * h_fg / (0.01 * rho_l * cp_l);
        let heated = -b.gamma * dt * h_fg / (0.01 * rho_l * cp_l);
        assert!(free > 20.0, "{free}");
        assert!(b.gamma < 0.0 && b.gamma > r.gamma);
        assert!((t_l + heated - ts).abs() < 1e-9, "{heated} {ts}");
        // water at 20 °C with half its volume liquid: the liquid's heat
        // holds far more than the vapour of the step, the bound does not act
        let w = CavitationConst {
            model: VAPOUR_PRESSURE_WATER,
            alpha_max: VAPOUR_MAX_BLENDED,
            ..water()
        };
        let pv = vapour_pressure(&w, 293.15);
        let p = pv - 1000.0;
        let r = rate(&w, p, pv, 0.5, 0.5, 1e12, 0.0173, 998.2, 5e-6);
        let b = thermal_bound(&w, r, p, 293.15, 0.5, 998.2, 4182.0, 5e-6);
        assert!(r.gamma > 0.0);
        assert_eq!(b, r);
        // and a constant vapour pressure has no bound
        let k = water();
        let r = rate(&k, 1000.0, 2339.0, 0.5, 0.5, 1e12, 0.0173, 998.2, 5e-6);
        assert_eq!(
            thermal_bound(&k, r, 1000.0, 293.15, 1e-6, 998.2, 4182.0, 5e-6),
            r
        );
    }
}
