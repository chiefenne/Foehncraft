//! Kernel bodies of the full enthalpy of the two-fluid model (L3, stage
//! MP5c): the density of each phase from its pressure and temperature,
//! the volume source of a phase whose density changes along its path, the
//! heat exchange of each dispersed phase with the liquid, and the phase
//! change at the local saturation temperature (flashing and condensation).
//!
//! As the other kernel modules, every body computes the outputs of one
//! index from its inputs (a gather), so CPU loops and GPU threads give
//! bitwise the same values (D31).
//!
//! **Density** ([`density`]): constant; ideal gas ρ = p/(R_s T); water and
//! steam of IAPWS-IF97 ([`crate::steam`]), region 1 for a liquid and
//! region 2 for a vapour at any (p, T), so a superheated liquid or a
//! subcooled vapour takes the metastable extension of its own equation
//! (IAPWS R7-97(2012), sections 5 and 6) and the density stays smooth
//! through the saturation line.
//!
//! **Volume source.** The continuity of phase k, ∂(α_k ρ_k)/∂t +
//! ∇·(α_k ρ_k u_k) = Γ_k, divided by ρ_k:
//!
//!   ∂α_k/∂t + ∇·(α_k u_k) = S_k = Γ_k/ρ_k − (α_k/ρ_k) D_kρ_k/Dt.
//!
//! The momentum and the mass fluxes keep the reference density of the
//! phase (the volume flux of a face is ṁ/ρ_ref); S_k enters α_k after
//! the advection of a step and the volume continuity Σ_k ∇·(α_k u_k) =
//! Σ_k S_k of the pressure. D_kρ/Dt takes the change of the last step
//! and the upwind face gather (1/V) Σ_f α_f F_f (ρ_up − ρ_P) of the
//! phase's volume flux F_f, the difference of the conservative and the
//! non-conservative convection of ρ.
//!
//! **Heat exchange** with the liquid (two resistances in series): the
//! liquid side H_l = Nu_l (k_l/d) a_i with Nu_l = 2 + 0.6 Re^½ Pr^⅓ of
//! Ranz & Marshall (1952), Re = ρ_l |u_k − u_l| d/μ_l, and the inside
//! H_k = Nu_in (k_k/d) a_i (Nu_in = 2 by default: conduction in a
//! sphere without internal circulation), a_i = 6 α_k/d; a phase without
//! phase change exchanges H = H_l H_k/(H_l + H_k) times T_l − T_k. The
//! exchange of all phases with the liquid is solved per cell implicitly
//! (backward Euler of the star system, [`exchange`]): Σ C T of a cell is
//! kept to round-off and no step size overshoots.
//!
//! **Phase change** ([`phase_change`]): the interface of the vapour sits
//! at T_sat(p) of IF97; the net heat H_l (T_l − T_sat) + H_g (T_g −
//! T_sat) makes vapour, divided by the enthalpy jump of the mass that
//! crosses (the form of MP4, [`crate::boiling`]), condensation implicit
//! in α_g.

use crate::steam;
use foehncraft_core::math::{pow, sqrt};

/// The density models of a phase.
pub const DENSITY_CONSTANT: u32 = 0;
/// ρ = p/(R_s T).
pub const DENSITY_IDEAL_GAS: u32 = 1;
/// Liquid water of IAPWS-IF97 region 1 at (p, T).
pub const DENSITY_IF97_LIQUID: u32 = 2;
/// Steam of IAPWS-IF97 region 2 at (p, T).
pub const DENSITY_IF97_VAPOUR: u32 = 3;
/// Saturated steam of IAPWS-IF97 at its temperature, ρ₂(p_s(T), T), at
/// any pressure of the liquid: the vapour inside cavitation bubbles, which
/// Rayleigh and Plesset hold at the vapour pressure (CV2).
pub const DENSITY_IF97_SATURATED: u32 = 4;

/// The saturated vapour of a liquid of the library at its temperature,
/// ρ''(T) of [`crate::liquids::LiquidData::vapour_density`], at any
/// pressure of the liquid (`liquid` the index of the liquid): the vapour
/// of cavitation in the cryogens (CV2b).
pub const DENSITY_LIBRARY_SATURATED: u32 = 5;

/// The lowest pressure (Pa) of the IF97 densities: the triple point.
pub const P_MIN: f64 = steam::P_SAT_MIN;
/// The temperature range (K) of the IF97 densities (regions 1 and 2).
pub const T_RANGE: [f64; 2] = [steam::T_MIN, steam::T_MAX_2];
/// The lowest temperature (K) and pressure (Pa) of the ideal gas.
pub const IDEAL_MIN: [f64; 2] = [1.0, 1.0];

/// The constants of one phase.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PhaseConst {
    /// The density model (`DENSITY_*`).
    pub model: u32,
    /// The index of the liquid in [`crate::liquids::ALL`]
    /// ([`DENSITY_LIBRARY_SATURATED`]).
    pub liquid: u32,
    /// The reference density of the momentum and the mass fluxes (kg/m³).
    pub rho_ref: f64,
    /// The specific gas constant R/M of the ideal gas (J/(kg K)).
    pub r_gas: f64,
    /// Specific heat c_p (J/(kg K)).
    pub cp: f64,
    /// Thermal conductivity (W/(m K)).
    pub k: f64,
    /// Dynamic viscosity (Pa s).
    pub mu: f64,
    /// Diameter of the bubbles or drops (m; dispersed phases).
    pub d: f64,
    /// Nu of the inside of a bubble or drop.
    pub nu_in: f64,
}

/// The density (kg/m³) of a phase of constants `c` at the absolute
/// pressure `p` (Pa) and the temperature `t` (K); pressure and temperature
/// are clipped to the range of the model.
#[inline(always)]
pub fn density(c: &PhaseConst, p: f64, t: f64) -> f64 {
    match c.model {
        DENSITY_IDEAL_GAS => p.max(IDEAL_MIN[1]) / (c.r_gas * t.max(IDEAL_MIN[0])),
        DENSITY_IF97_LIQUID => {
            let t = t.clamp(T_RANGE[0], T_RANGE[1]);
            steam::region1(p.max(P_MIN), t).rho
        }
        DENSITY_IF97_VAPOUR => {
            let t = t.clamp(T_RANGE[0], T_RANGE[1]);
            let (q, f) = vapour_point(p, t);
            steam::region2(q, t).rho * f
        }
        DENSITY_IF97_SATURATED => {
            let t = t.clamp(T_RANGE[0], T_SATURATED_MAX);
            steam::region2(steam::p_sat(t).max(P_MIN), t).rho
        }
        DENSITY_LIBRARY_SATURATED => crate::liquids::by_index(c.liquid).vapour_density(t),
        _ => c.rho_ref,
    }
}

/// The highest temperature (K) of [`DENSITY_IF97_SATURATED`]: just below
/// the critical point, where region 2 still holds on the saturation line.
pub const T_SATURATED_MAX: f64 = 623.15;

/// The lowest pressure (Pa) at which region 2 of IF97 gives the density
/// of the vapour; below it the vapour is an ideal gas down to zero
/// pressure ([`vapour_point`]).
pub const P_VAPOUR_LOW: f64 = 1.0;

/// The pressure (Pa) at which region 2 of IF97 gives the density of the
/// vapour at (`p`, `t`), and the factor on that density (CV2).
///
/// Above the saturation pressure p_s(T) the vapour is subcooled: region 2
/// there is an extrapolation that holds a few times p_s at most (at 20 °C
/// and 93 kPa, forty times p_s, it gives a negative density), so the
/// vapour follows the ideal-gas law from its saturated state, ρ = ρ₂(p_s,
/// T) p/p_s (the nuclei of cavitation in the liquid at its pressure).
/// Region 2 itself holds down to zero pressure; below [`P_VAPOUR_LOW`]
/// the density goes on linearly in p (an ideal gas), so that a cavity
/// whose pressure the solver drives low keeps a density that answers the
/// pressure (a constant density there left the pressure without a bound:
/// the slot orifice at 8 kPa reached −2 kPa absolute in CV1).
#[inline(always)]
pub fn vapour_point(p: f64, t: f64) -> (f64, f64) {
    if p < P_VAPOUR_LOW {
        return (P_VAPOUR_LOW, p.max(1e-6 * P_VAPOUR_LOW) / P_VAPOUR_LOW);
    }
    if t < steam::T_CRIT {
        let ps = steam::p_sat(t).max(P_MIN);
        if p > ps {
            return (ps, p / ps);
        }
    }
    (p, 1.0)
}

/// ψ = (∂ρ/∂p)_T (s²/m²) of a phase of constants `c` at (`p`, `t`): 0 for
/// a constant density and for the saturated vapour of cavitation.
#[inline(always)]
pub fn compressibility(c: &PhaseConst, p: f64, t: f64) -> f64 {
    match c.model {
        DENSITY_IDEAL_GAS => 1.0 / (c.r_gas * t.max(IDEAL_MIN[0])),
        DENSITY_IF97_LIQUID => {
            let t = t.clamp(T_RANGE[0], T_RANGE[1]);
            steam::region1(p.max(P_MIN), t).drho_dp.max(0.0)
        }
        DENSITY_IF97_VAPOUR => {
            let t = t.clamp(T_RANGE[0], T_RANGE[1]);
            let (q, f) = vapour_point(p, t);
            if f != 1.0 {
                // ρ₂(q, T)/q of the ideal-gas extensions
                steam::region2(q, t).rho / q
            } else {
                steam::region2(q, t).drho_dp.max(0.0)
            }
        }
        _ => 0.0,
    }
}

/// The heat transfer coefficients per volume (W/(m³ K)) of the liquid
/// side and the inside of dispersed phase `g` in the liquid `l` of
/// density `rho_l` at the fraction `alpha` and the slip speed `slip`.
#[inline(always)]
pub fn sides(l: &PhaseConst, g: &PhaseConst, rho_l: f64, alpha: f64, slip: f64) -> (f64, f64) {
    let a = alpha.max(0.0);
    let d = g.d;
    let re = rho_l * slip.max(0.0) * d / l.mu;
    let pr = l.mu * l.cp / l.k;
    let nu = 2.0 + 0.6 * sqrt(re) * pow(pr, 1.0 / 3.0);
    let ai = 6.0 * a / d;
    (nu * l.k / d * ai, g.nu_in * g.k / d * ai)
}

/// The series coefficient H = H_l H_k/(H_l + H_k) of [`sides`]
/// (W/(m³ K)); 0 without the phase.
#[inline(always)]
pub fn series(hl: f64, hk: f64) -> f64 {
    let s = hl + hk;
    if s > 0.0 { hl * hk / s } else { 0.0 }
}

/// The implicit heat exchange of one cell over `dt`: the liquid's
/// temperature `t_l` and capacity `c_l` (J/(m³ K)), and per dispersed
/// phase its temperature, capacity and series coefficient `h`
/// (W/(m³ K)); the temperatures are replaced by those of backward Euler,
///
///   C_k (T_k' − T_k)/Δt = H_k (T_l' − T_k'),
///   C_l (T_l' − T_l)/Δt = Σ_k H_k (T_k' − T_l'),
///
/// solved in closed form: T_l' = (a_l T_l + Σ e_k T_k)/(a_l + Σ e_k),
/// a = C/Δt, e_k = a_k H_k/(a_k + H_k), then T_k' = (a_k T_k + H_k
/// T_l')/(a_k + H_k). Σ C T is kept to round-off.
#[inline(always)]
pub fn exchange(dt: f64, t_l: &mut f64, c_l: f64, t: &mut [f64], c: &[f64], h: &[f64]) {
    let al = c_l / dt;
    let mut num = al * *t_l;
    let mut den = al;
    let n = t.len().min(c.len()).min(h.len());
    let mut i = 0;
    while i < n {
        let a = c[i] / dt;
        let s = a + h[i];
        if s > 0.0 {
            let e = a * h[i] / s;
            num += e * t[i];
            den += e;
        }
        i += 1;
    }
    let tl = num / den;
    i = 0;
    while i < n {
        let a = c[i] / dt;
        let s = a + h[i];
        if s > 0.0 {
            t[i] = (a * t[i] + h[i] * tl) / s;
        }
        i += 1;
    }
    *t_l = tl;
}

/// The saturation state of water at `p` (Pa) for the phase change: T_sat
/// (K) and the enthalpies h′, h″ (J/kg) of IF97, the pressure clipped to
/// the saturation line.
#[inline(always)]
pub fn saturation(p: f64) -> (f64, f64, f64) {
    let p = p.clamp(P_MIN, steam::P_CRIT * (1.0 - 1e-9));
    let t = steam::t_sat(p);
    (t, steam::region1(p, t).h, steam::region2(p, t).h)
}

/// The phase change of one cell: the vapour made per volume Γ
/// (kg/(m³ s); negative: condensation) and α_g of the new level.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Change {
    /// α_g after the step.
    pub alpha: f64,
    /// Γ.
    pub gamma: f64,
    /// The liquid side and inside coefficients with the α_g they act on
    /// (W/(m³ K)): the sources of the temperatures towards T_sat.
    pub h_l: f64,
    /// See `h_l`.
    pub h_g: f64,
    /// T_sat (K) and h_fg (J/kg) of the cell.
    pub t_sat: f64,
    /// See `t_sat`.
    pub h_fg: f64,
}

/// The phase change of a cell at the pressure `p` (Pa) with the vapour
/// fraction `alpha`, the temperatures `t_l`, `t_g`, the liquid side and
/// inside coefficients per unit vapour fraction `hl1`, `hg1` (W/(m³ K))
/// and the vapour density `rho_g` over `dt`. The heat to the interface
/// makes vapour, Γ = α r with r = (h_l (T_l − T_sat) + h_g (T_g −
/// T_sat))/L, L = h_fg + c_p,l (T_sat − T_l) evaporating and h_fg +
/// c_p,g (T_g − T_sat) condensing (MP4); condensation is implicit in α_g,
/// so α_g stays positive for any step.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub fn phase_change(
    l: &PhaseConst,
    g: &PhaseConst,
    p: f64,
    alpha: f64,
    t_l: f64,
    t_g: f64,
    hl1: f64,
    hg1: f64,
    rho_g: f64,
    dt: f64,
) -> Change {
    let a = alpha.max(0.0);
    let (ts, hf, hg) = saturation(p);
    let h_fg = hg - hf;
    let q = hl1 * (t_l - ts) + hg1 * (t_g - ts);
    let r = if q > 0.0 {
        q / (h_fg + l.cp * (ts - t_l)).max(0.1 * h_fg)
    } else {
        q / (h_fg + g.cp * (t_g - ts)).max(0.1 * h_fg)
    };
    let (an, ai) = if r < 0.0 {
        let n = a / (1.0 - dt * r / rho_g);
        (n, n)
    } else {
        (a + dt * a * r / rho_g, a)
    };
    Change {
        alpha: an,
        gamma: rho_g * (an - a) / dt,
        h_l: hl1 * ai,
        h_g: hg1 * ai,
        t_sat: ts,
        h_fg,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> PhaseConst {
        PhaseConst {
            model: DENSITY_IF97_LIQUID,
            rho_ref: 998.0,
            cp: 4180.0,
            k: 0.6,
            mu: 1e-3,
            ..Default::default()
        }
    }

    fn air() -> PhaseConst {
        PhaseConst {
            model: DENSITY_IDEAL_GAS,
            rho_ref: 1.2,
            r_gas: 287.0,
            cp: 1005.0,
            k: 0.026,
            mu: 1.8e-5,
            d: 2e-3,
            nu_in: 2.0,
            ..Default::default()
        }
    }

    #[test]
    fn densities_of_the_models() {
        let a = air();
        assert!((density(&a, 101_325.0, 300.0) - 101_325.0 / (287.0 * 300.0)).abs() < 1e-12);
        let w = density(&water(), 101_325.0, 293.15);
        assert!((w - 998.2).abs() < 0.1, "{w}");
        let s = PhaseConst {
            model: DENSITY_IF97_VAPOUR,
            ..Default::default()
        };
        // saturated steam at 1 bar: 0.590 kg/m³
        let (ts, _, _) = saturation(1e5);
        let v = density(&s, 1e5, ts);
        assert!((v - 0.5903).abs() < 1e-3, "{v}");
        let c = PhaseConst {
            rho_ref: 7.0,
            ..Default::default()
        };
        assert_eq!(density(&c, 1e5, 300.0), 7.0);
        assert_eq!(compressibility(&c, 1e5, 300.0), 0.0);
        let rho = |p: f64| density(&a, p, 300.0);
        let fd = (rho(1.01e5) - rho(0.99e5)) / 2e3;
        assert!((compressibility(&a, 1e5, 300.0) - fd).abs() < 1e-9 * fd);
        let w = water();
        let fd = (density(&w, 1.01e5, 300.0) - density(&w, 0.99e5, 300.0)) / 2e3;
        assert!((compressibility(&w, 1e5, 300.0) - fd).abs() < 1e-3 * fd);
    }

    #[test]
    fn subcooled_vapour_is_an_ideal_gas_from_saturation() {
        // vapour at 20 °C above its saturation pressure 2339 Pa (the nuclei
        // of cavitation in water at 93 kPa): positive, continuous at p_s,
        // linear in p with the slope ψ
        let s = PhaseConst {
            model: DENSITY_IF97_VAPOUR,
            ..Default::default()
        };
        let t = 293.15;
        let ps = steam::p_sat(t);
        let at = density(&s, ps, t);
        assert!((at - 0.01731).abs() < 1e-4, "{at}");
        for p in [1.2e4, 9.33e4, 1e6] {
            let v = density(&s, p, t);
            assert!((v - at * p / ps).abs() < 1e-12 * v, "{p}: {v}");
            assert!((compressibility(&s, p, t) - at / ps).abs() < 1e-15, "{p}");
        }
        // below p_s region 2 itself, continuous across p_s
        let below = density(&s, ps * (1.0 - 1e-12), t);
        assert!((below - at).abs() < 1e-9 * at);
        assert_eq!(vapour_point(1000.0, t), (1000.0, 1.0));
        // region 2 down to low pressures (no floor at the triple point),
        // then an ideal gas to zero pressure, with a density that answers p
        let low = density(&s, 100.0, t);
        assert!((low - 100.0 / (461.526 * t)).abs() < 1e-3 * low, "{low}");
        let r1 = density(&s, P_VAPOUR_LOW, t);
        let half = density(&s, 0.5 * P_VAPOUR_LOW, t);
        assert!((half - 0.5 * r1).abs() < 1e-12 * r1);
        assert!(density(&s, -5.0, t) > 0.0);
        assert!((compressibility(&s, 0.5, t) - r1 / P_VAPOUR_LOW).abs() < 1e-15);
    }

    #[test]
    fn bubbles_of_cavitation_hold_saturated_vapour() {
        // the vapour of the bubbles at its own temperature, whatever the
        // pressure of the liquid: ρ₂(p_s(T), T), without compressibility
        let s = PhaseConst {
            model: DENSITY_IF97_SATURATED,
            ..Default::default()
        };
        let v = PhaseConst {
            model: DENSITY_IF97_VAPOUR,
            ..Default::default()
        };
        for t in [280.0, 293.15, 373.15, 450.0] {
            let at = density(&v, steam::p_sat(t), t);
            for p in [-500.0, 0.0, 800.0, 9.33e4, 1e6] {
                assert_eq!(density(&s, p, t), at, "{t} K, {p} Pa");
                assert_eq!(compressibility(&s, p, t), 0.0);
            }
        }
        assert!((density(&s, 1e5, 293.15) - 0.01731).abs() < 1e-4);
        // near the critical point the temperature is held at T_SATURATED_MAX
        assert_eq!(density(&s, 1e5, 640.0), density(&s, 1e5, T_SATURATED_MAX));
        assert!(density(&s, 1e5, 640.0).is_finite());
    }

    #[test]
    fn bubbles_of_a_cryogen_hold_its_saturated_vapour() {
        // nitrogen of the library (CV2b): ρ''(T) at any pressure, no
        // compressibility; NIST 7.4237 kg/m³ at 82 K, 12.770 at 88 K
        let s = PhaseConst {
            model: DENSITY_LIBRARY_SATURATED,
            liquid: crate::liquids::index_of("nitrogen").unwrap(),
            ..Default::default()
        };
        for (t, rho) in [(82.0, 7.4237), (88.0, 12.770)] {
            for p in [-500.0, 0.0, 1.5e5, 3e5] {
                assert!((density(&s, p, t) / rho - 1.0).abs() < 8e-3, "{t} K {p} Pa");
                assert_eq!(compressibility(&s, p, t), 0.0);
            }
        }
    }

    #[test]
    fn exchange_keeps_the_heat_and_relaxes() {
        let dt = 0.01;
        let mut tl = 300.0;
        let mut t = [350.0, 400.0];
        let c = [10.0, 5.0];
        let h = [1e3, 2e5];
        let cl = 4e6;
        let e0 = cl * tl + c[0] * t[0] + c[1] * t[1];
        exchange(dt, &mut tl, cl, &mut t, &c, &h);
        let e1 = cl * tl + c[0] * t[0] + c[1] * t[1];
        assert!(((e1 - e0) / e0).abs() < 1e-15, "{e0} {e1}");
        assert!(t[0] < 350.0 && t[0] > tl && t[1] < t[0]);
        // large H dt/C: one step brings the phase to the liquid
        assert!((t[1] - tl).abs() < 0.5);
    }

    #[test]
    fn ranz_marshall_at_rest_is_conduction() {
        let (hl, hk) = sides(&water(), &air(), 998.0, 0.1, 0.0);
        let ai = 6.0 * 0.1 / 2e-3;
        assert!((hl - 2.0 * 0.6 / 2e-3 * ai).abs() < 1e-9 * hl);
        assert!((hk - 2.0 * 0.026 / 2e-3 * ai).abs() < 1e-9 * hk);
        assert!(series(hl, hk) < hk);
    }

    #[test]
    fn superheated_liquid_flashes_and_subcooled_condenses() {
        let l = water();
        let g = PhaseConst {
            model: DENSITY_IF97_VAPOUR,
            cp: 2080.0,
            k: 0.025,
            d: 1e-3,
            nu_in: 2.0,
            ..Default::default()
        };
        let (ts, _, _) = saturation(1e5);
        let hot = phase_change(&l, &g, 1e5, 0.01, ts + 2.0, ts, 1e6, 1e4, 0.59, 1e-3);
        assert!(hot.gamma > 0.0 && hot.alpha > 0.01);
        let cold = phase_change(&l, &g, 1e5, 0.01, ts - 2.0, ts, 1e9, 1e4, 0.59, 1.0);
        assert!(cold.gamma < 0.0 && cold.alpha > 0.0 && cold.alpha < 0.01);
    }
}
