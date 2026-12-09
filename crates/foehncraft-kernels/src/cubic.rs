//! Cubic equations of state of one gas for the all-speed compressible
//! form (step 33, stage AS4b, D417): the Peng–Robinson equation (Peng and
//! Robinson 1976) and the Soave–Redlich–Kwong equation (Soave 1972), with
//! the density and its derivatives, the departure functions of the
//! enthalpy, the entropy and the heat capacities, and the speed of sound.
//!
//! **Equation.** Both are of the form
//!
//! ```text
//! p = R T/(v − b) − a(T)/((v + δ₁ b)(v + δ₂ b)),
//! ```
//!
//! δ₁ = 1 + √2, δ₂ = 1 − √2 (Peng–Robinson) or δ₁ = 1, δ₂ = 0
//! (Soave–Redlich–Kwong), v the molar volume, b = Ω_b R T_c/p_c and
//! a = Ω_a R² T_c²/p_c · α(T), √α = 1 + κ (1 − √(T/T_c)) with κ(ω) of the
//! acentric factor: 0.37464 + 1.54226 ω − 0.26992 ω² (Peng and Robinson
//! 1976; Robinson and Peng 1978 above ω = 0.491) or 0.480 + 1.574 ω −
//! 0.176 ω² (Soave 1972). Ω_a and Ω_b make T_c and p_c the critical point of
//! the equation (a triple root of the cubic in Z there).
//!
//! **Root.** In Z = p v/(R T), with A = a p/(R T)², B = b p/(R T) and
//! u = δ₁ + δ₂, w = δ₁ δ₂:
//!
//! ```text
//! Z³ − (1 + B − u B) Z² + (A + w B² − u B − u B²) Z − (A B + w B² + w B³) = 0.
//! ```
//!
//! Of its real roots above B the state takes the one of the lower Gibbs
//! energy (the stable phase; one gas has one root above the critical
//! temperature). A state without a root above B, or on the spinodal
//! ((∂p/∂v)_T ≥ 0), has no density: [`Gas::state`] returns `None`. The
//! flow solver takes [`Gas::gas_state`], which has no state either where
//! the stable root is the liquid one (of three roots the smallest, or one
//! root below the critical temperature whose volume is below the critical
//! volume of the equation), and stops with CMP009.
//!
//! **Departure functions** (from the residual Helmholtz energy, the
//! standard results, own derivation for the general δ₁, δ₂), with
//! Λ = ln((v + δ₁ b)/(v + δ₂ b))/((δ₁ − δ₂) b):
//!
//! ```text
//! h − h^ig = (T a′ − a) Λ + p v − R T
//! s − s^ig(T, p) = R ln(Z − B) + a′ Λ
//! c_v − c_v^ig = T a″ Λ
//! c_p − c_v = −T (∂p/∂T)_v²/(∂p/∂v)_T
//! ```
//!
//! with (∂p/∂T)_v = R/(v − b) − a′/D, (∂p/∂v)_T = −R T/(v − b)² +
//! a (2v + u b)/D², D = (v + δ₁ b)(v + δ₂ b). The ideal-gas part (c_p^ig of
//! the material) is the caller's: c_p = c_p^ig + (c_p − c_p^ig), c_v =
//! c_p^ig − R/M + (c_v − c_v^ig), and the speed of sound
//! c² = (c_p/c_v)/(∂ρ/∂p)_T.
//!
//! Everything is a function of its inputs with the in-house `exp`, `ln`,
//! `sqrt`, `acos` and `cos` of `foehncraft_core::math`, so CPU and GPU agree
//! bit for bit (D93 (6)).

use crate::realfluid::{OMEGA_A, OMEGA_B, R, cubic_roots};
use foehncraft_core::math;

const SQRT2: f64 = core::f64::consts::SQRT_2;

/// Ω_b of the Soave–Redlich–Kwong equation, (2^(1/3) − 1)/3 (the critical
/// point of the equation; to 40 digits, own calculation).
pub const SRK_OMEGA_B: f64 = 0.086_640_349_964_957_72;
/// Ω_a of the Soave–Redlich–Kwong equation, 1/(9 (2^(1/3) − 1)).
pub const SRK_OMEGA_A: f64 = 0.427_480_233_540_341_4;

/// The cubic equation of state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Equation {
    /// Peng and Robinson (1976).
    PengRobinson,
    /// Soave (1972), the Redlich–Kwong equation with Soave's α(T).
    SoaveRedlichKwong,
}

impl Equation {
    /// δ₁ and δ₂ of the attractive term.
    #[inline]
    pub fn deltas(self) -> (f64, f64) {
        match self {
            Self::PengRobinson => (1.0 + SQRT2, 1.0 - SQRT2),
            Self::SoaveRedlichKwong => (1.0, 0.0),
        }
    }

    /// Ω_a and Ω_b.
    #[inline]
    pub fn omegas(self) -> (f64, f64) {
        match self {
            Self::PengRobinson => (OMEGA_A, OMEGA_B),
            Self::SoaveRedlichKwong => (SRK_OMEGA_A, SRK_OMEGA_B),
        }
    }

    /// κ of the acentric factor ω.
    #[inline]
    pub fn kappa(self, w: f64) -> f64 {
        match self {
            Self::PengRobinson if w <= 0.491 => 0.374_64 + 1.542_26 * w - 0.269_92 * w * w,
            Self::PengRobinson => {
                0.379_642 + 1.485_03 * w - 0.164_423 * w * w + 0.016_666 * w * w * w
            }
            Self::SoaveRedlichKwong => 0.480 + 1.574 * w - 0.176 * w * w,
        }
    }

    /// The name of the equation in a case file.
    pub fn name(self) -> &'static str {
        match self {
            Self::PengRobinson => "peng-robinson",
            Self::SoaveRedlichKwong => "soave-redlich-kwong",
        }
    }
}

/// One gas: its equation, critical point, acentric factor and molar mass.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gas {
    /// The equation of state.
    pub equation: Equation,
    /// Critical temperature (K).
    pub tc: f64,
    /// Critical pressure (Pa).
    pub pc: f64,
    /// Acentric factor.
    pub omega: f64,
    /// Molar mass (kg/mol).
    pub molar_mass: f64,
}

/// The state of the gas at a pressure and a temperature, per unit mass.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct State {
    /// The temperature (K).
    pub t: f64,
    /// The density (kg/m³).
    pub rho: f64,
    /// The compressibility factor Z = p/(ρ R T/M).
    pub z: f64,
    /// (∂ρ/∂p)_T (kg/(m³ Pa)).
    pub drho_dp: f64,
    /// (∂ρ/∂T)_p (kg/(m³ K)).
    pub drho_dt: f64,
    /// h − h^ig (J/kg).
    pub h_dep: f64,
    /// s − s^ig at the same T and p (J/(kg K)).
    pub s_dep: f64,
    /// c_v − c_v^ig (J/(kg K)).
    pub cv_dep: f64,
    /// c_p − c_p^ig (J/(kg K)).
    pub cp_dep: f64,
    /// The number of real roots of the cubic above B (1 or 3).
    pub roots: u32,
    /// True for a liquid below the critical temperature, above the vapour
    /// pressure of the equation: of three roots the smallest is the stable
    /// one, or the one root has a volume below the critical volume of the
    /// equation ([`Gas::gas_state`] has no state there).
    pub liquid: bool,
}

impl State {
    /// c_p (J/(kg K)) with the ideal-gas part `cp_ig`.
    #[inline]
    pub fn cp(&self, cp_ig: f64) -> f64 {
        cp_ig + self.cp_dep
    }

    /// c_v (J/(kg K)) with the ideal-gas part `cp_ig` − `r`, `r` = R/M.
    #[inline]
    pub fn cv(&self, cp_ig: f64, r: f64) -> f64 {
        cp_ig - r + self.cv_dep
    }

    /// γ = c_p/c_v.
    #[inline]
    pub fn gamma(&self, cp_ig: f64, r: f64) -> f64 {
        self.cp(cp_ig) / self.cv(cp_ig, r)
    }

    /// The speed of sound √((c_p/c_v)/(∂ρ/∂p)_T) (m/s).
    #[inline]
    pub fn sound_speed(&self, cp_ig: f64, r: f64) -> f64 {
        math::sqrt(self.gamma(cp_ig, r) / self.drho_dp)
    }

    /// (∂h/∂p)_T = (1 + (T/ρ)(∂ρ/∂T)_p)/ρ (J/(kg Pa)): zero for an ideal
    /// gas.
    #[inline]
    pub fn dh_dp(&self) -> f64 {
        (1.0 + self.t / self.rho * self.drho_dt) / self.rho
    }

    /// (∂T/∂p)_s = −T (∂ρ/∂T)_p/(ρ² c_p) (K/Pa): 1/(ρ c_p) for an ideal
    /// gas.
    #[inline]
    pub fn isentropic_dt_dp(&self, cp_ig: f64) -> f64 {
        -self.t * self.drho_dt / (self.rho * self.rho * self.cp(cp_ig))
    }
}

impl Gas {
    /// The specific gas constant R/M (J/(kg K)).
    #[inline]
    pub fn r(&self) -> f64 {
        R / self.molar_mass
    }

    /// The co-volume b (m³/mol).
    #[inline]
    pub fn b(&self) -> f64 {
        self.equation.omegas().1 * R * self.tc / self.pc
    }

    /// The attraction a(T) (Pa m⁶/mol²) and its first and second
    /// derivatives in T: with s = 1 − √(T/T_c), s′ = −1/(2√(T T_c)),
    /// s″ = 1/(4 T √(T T_c)) and m = 1 + κ s, a = a_c m², a′ = 2 a_c m κ s′,
    /// a″ = 2 a_c κ (κ s′² + m s″).
    #[inline]
    pub fn a(&self, t: f64) -> (f64, f64, f64) {
        let ac = self.equation.omegas().0 * R * R * self.tc * self.tc / self.pc;
        let k = self.equation.kappa(self.omega);
        let sq = math::sqrt(t * self.tc);
        let m = 1.0 + k * (1.0 - math::sqrt(t / self.tc));
        let s1 = -0.5 / sq;
        let s2 = 0.25 / (t * sq);
        (
            ac * m * m,
            2.0 * ac * m * k * s1,
            2.0 * ac * k * (k * s1 * s1 + m * s2),
        )
    }

    /// The state at the pressure `p` (Pa) and the temperature `t` (K);
    /// `None` where the equation has no stable root (not positive or not
    /// finite inputs, no root above B, a state on the spinodal).
    pub fn state(&self, p: f64, t: f64) -> Option<State> {
        if !(p > 0.0 && t > 0.0 && p.is_finite() && t.is_finite()) {
            return None;
        }
        let (d1, d2) = self.equation.deltas();
        let (u, w) = (d1 + d2, d1 * d2);
        let (a, da, d2a) = self.a(t);
        let b = self.b();
        let rt = R * t;
        let aa = a * p / (rt * rt);
        let bb = b * p / rt;
        let (r, n) = cubic_roots(
            -(1.0 + bb - u * bb),
            aa + w * bb * bb - u * bb - u * bb * bb,
            -(aa * bb + w * bb * bb + w * bb * bb * bb),
        );
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        let mut count = 0u32;
        for &z in r.iter().take(n) {
            if z > bb && z.is_finite() {
                lo = lo.min(z);
                hi = hi.max(z);
                count += 1;
            }
        }
        if count == 0 {
            return None;
        }
        // ln((Z + δ₁ B)/(Z + δ₂ B)) = (δ₁ − δ₂) b Λ
        let log_ratio = |z: f64| math::ln((z + d1 * bb) / (z + d2 * bb));
        // the Gibbs departure over R T: Z − 1 − ln(Z − B) − (A/B) ln(…)/(δ₁ − δ₂)
        let gibbs = |z: f64| z - 1.0 - math::ln(z - bb) - aa / bb * log_ratio(z) / (d1 - d2);
        // three roots: the one of the lower Gibbs energy; one root below the
        // critical temperature: a liquid where its volume is below the
        // critical one of the equation (the isotherm crosses only its
        // liquid branch above the largest pressure of the spinodal, whose
        // volumes lie on either side of the critical volume); Z_c is the
        // triple root of the cubic at the critical point, (1 + (1 − u) Ω_b)/3
        let liquid = if count > 1 {
            gibbs(lo) < gibbs(hi)
        } else {
            let (_, omega_b) = self.equation.omegas();
            let zc = (1.0 + (1.0 - u) * omega_b) / 3.0;
            t < self.tc && hi * rt / p < zc * R * self.tc / self.pc
        };
        let z = if liquid { lo } else { hi };
        let v = z * rt / p;
        let lam = log_ratio(z) / ((d1 - d2) * b);
        let dd = (v + d1 * b) * (v + d2 * b);
        let dp_dt = R / (v - b) - da / dd;
        let dp_dv = -rt / ((v - b) * (v - b)) + a * (2.0 * v + u * b) / (dd * dd);
        if dp_dv.is_nan() || dp_dv >= 0.0 {
            return None;
        }
        let mm = self.molar_mass;
        let h_dep = (t * da - a) * lam + p * v - rt;
        let s_dep = R * math::ln(z - bb) + da * lam;
        let cv_dep = t * d2a * lam;
        let cp_dep = cv_dep - t * dp_dt * dp_dt / dp_dv - R;
        let rho = mm / v;
        let drho_dp = -mm / (v * v * dp_dv);
        let drho_dt = mm / (v * v) * dp_dt / dp_dv;
        Some(State {
            t,
            rho,
            z,
            drho_dp,
            drho_dt,
            h_dep: h_dep / mm,
            s_dep: s_dep / mm,
            cv_dep: cv_dep / mm,
            cp_dep: cp_dep / mm,
            roots: count,
            liquid,
        })
    }

    /// The state of the gas (or of the fluid above its critical
    /// temperature) at `p` and `t`: [`Gas::state`], and `None` also where
    /// the stable root is the liquid one (the gas would condense there).
    /// The all-speed form takes its states from here.
    #[inline]
    pub fn gas_state(&self, p: f64, t: f64) -> Option<State> {
        self.state(p, t).filter(|s| !s.liquid)
    }

    /// The density (kg/m³) at `p` (Pa) and `t` (K), or `None` (see
    /// [`Gas::state`]).
    #[inline]
    pub fn density(&self, p: f64, t: f64) -> Option<f64> {
        self.state(p, t).map(|s| s.rho)
    }

    /// The pressure (Pa) of the equation at the density `rho` (kg/m³) and
    /// the temperature `t` (K).
    pub fn pressure(&self, rho: f64, t: f64) -> f64 {
        let (d1, d2) = self.equation.deltas();
        let (a, _, _) = self.a(t);
        let b = self.b();
        let v = self.molar_mass / rho;
        R * t / (v - b) - a / ((v + d1 * b) * (v + d2 * b))
    }
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use std::{format, vec, vec::Vec};

    /// Nitrogen (T_c, p_c, ω of Poling, Prausnitz & O'Connell 2001).
    fn nitrogen(e: Equation) -> Gas {
        Gas {
            equation: e,
            tc: 126.2,
            pc: 3.398e6,
            omega: 0.037,
            molar_mass: 0.028_013_4,
        }
    }

    /// Carbon dioxide (the same source).
    fn carbon_dioxide(e: Equation) -> Gas {
        Gas {
            equation: e,
            tc: 304.12,
            pc: 7.374e6,
            omega: 0.225,
            molar_mass: 0.044_009_5,
        }
    }

    const EQUATIONS: [Equation; 2] = [Equation::PengRobinson, Equation::SoaveRedlichKwong];

    /// The states of the identity checks: a dilute and a dense gas, above
    /// and below the critical temperature, near the critical point.
    fn states(g: &Gas) -> Vec<(f64, f64)> {
        vec![
            (1.0e5, 2.0 * g.tc),
            (5.0 * g.pc, 1.5 * g.tc),
            (2.0 * g.pc, 1.1 * g.tc),
            (0.5 * g.pc, 1.3 * g.tc),
            (1.2 * g.pc, 1.02 * g.tc),
            (0.3 * g.pc, 0.9 * g.tc),
        ]
    }

    fn rel(a: f64, b: f64) -> f64 {
        (a - b).abs() / b.abs().max(1e-300)
    }

    #[test]
    fn critical_point_is_that_of_the_equation() {
        // at T_c, p_c the cubic has a triple root: (∂p/∂v)_T and
        // (∂²p/∂v²)_T vanish at the critical volume Z_c R T_c/p_c
        for e in EQUATIONS {
            let g = nitrogen(e);
            let zc = match e {
                Equation::PengRobinson => crate::realfluid::Z_CRITICAL,
                Equation::SoaveRedlichKwong => 1.0 / 3.0,
            };
            let vc = zc * R * g.tc / g.pc;
            let rho_c = g.molar_mass / vc;
            assert!(rel(g.pressure(rho_c, g.tc), g.pc) < 1e-12, "{e:?}");
            let h = 1e-4 * rho_c;
            let (lo, mid, hi) = (
                g.pressure(rho_c - h, g.tc),
                g.pressure(rho_c, g.tc),
                g.pressure(rho_c + h, g.tc),
            );
            // first and second differences in ρ against p_c/ρ_c (third
            // order in h at a triple root)
            assert!((hi - lo).abs() / (2.0 * h) < 1e-6 * g.pc / rho_c, "{e:?}");
            assert!((hi - 2.0 * mid + lo).abs() / (h * h) < 1e-3 * g.pc / (rho_c * rho_c));
        }
    }

    #[test]
    fn dilute_gas_is_ideal() {
        for e in EQUATIONS {
            let g = nitrogen(e);
            let (p, t) = (1.0, 300.0);
            let s = g.state(p, t).expect("a state");
            assert!((s.z - 1.0).abs() < 1e-6);
            assert!(rel(s.rho, p / (g.r() * t)) < 1e-6);
            // the departures fall with p: at 1 Pa a few parts in 10⁸ of R/M
            let r = g.r();
            assert!(s.h_dep.abs() < 1e-6 * r * t, "{}", s.h_dep);
            assert!(s.cp_dep.abs() < 1e-6 * r && s.cv_dep.abs() < 1e-6 * r);
        }
    }

    #[test]
    fn density_solves_the_equation() {
        for e in EQUATIONS {
            for g in [nitrogen(e), carbon_dioxide(e)] {
                for (p, t) in states(&g) {
                    let s = g.state(p, t).expect("a state");
                    assert!(rel(g.pressure(s.rho, t), p) < 1e-11, "{e:?} {p} {t}");
                }
            }
        }
    }

    /// V15 (a): the derivatives of the state are those of the equation and
    /// of the departure functions (centred differences of the second order,
    /// steps 10⁻⁵ of p and T), and the identities between them hold.
    #[test]
    fn identities_of_the_property_set() {
        for e in EQUATIONS {
            for g in [nitrogen(e), carbon_dioxide(e)] {
                for (p, t) in states(&g) {
                    let s = g.state(p, t).expect("a state");
                    let (dp, dt) = (1e-5 * p, 1e-5 * t);
                    let at = |p: f64, t: f64| g.state(p, t).expect("a state");
                    let (pu, pd) = (at(p + dp, t), at(p - dp, t));
                    let (tu, td) = (at(p, t + dt), at(p, t - dt));
                    let what = format!("{e:?} M = {} at {p} Pa, {t} K", g.molar_mass);
                    // (∂ρ/∂p)_T and (∂ρ/∂T)_p
                    assert!(
                        rel((pu.rho - pd.rho) / (2.0 * dp), s.drho_dp) < 1e-7,
                        "{what}"
                    );
                    assert!(
                        rel((tu.rho - td.rho) / (2.0 * dt), s.drho_dt) < 1e-7,
                        "{what}"
                    );
                    // c_p − c_p^ig = (∂(h − h^ig)/∂T)_p
                    let dh = (tu.h_dep - td.h_dep) / (2.0 * dt);
                    assert!(
                        (dh - s.cp_dep).abs() < 1e-6 * (g.r() + s.cp_dep.abs()),
                        "{what}"
                    );
                    // (∂h/∂p)_T = (1 + (T/ρ)(∂ρ/∂T)_p)/ρ (h^ig does not depend on p)
                    let dhp = (pu.h_dep - pd.h_dep) / (2.0 * dp);
                    assert!((dhp - s.dh_dp()).abs() < 1e-6 * (1.0 / s.rho), "{what}");
                    // Maxwell: (∂s/∂p)_T = −(∂v/∂T)_p = (∂ρ/∂T)_p/ρ², with
                    // s^ig(T, p) = … − (R/M) ln p
                    let ds = (pu.s_dep - pd.s_dep) / (2.0 * dp) - g.r() / p;
                    let maxwell = s.drho_dt / (s.rho * s.rho);
                    assert!((ds - maxwell).abs() < 1e-6 * g.r() / p, "{what}");
                    // c_p/T = (∂s/∂T)_p: the departure parts
                    let dst = (tu.s_dep - td.s_dep) / (2.0 * dt);
                    assert!(
                        (dst - s.cp_dep / t).abs() < 1e-6 * (g.r() + s.cp_dep.abs()) / t,
                        "{what}"
                    );
                    // c_p − c_v = T (∂p/∂T)_ρ² (∂ρ/∂p)_T/ρ² (the ideal parts
                    // differ by R/M)
                    let rho = s.rho;
                    let dpt = (g.pressure(rho, t + dt) - g.pressure(rho, t - dt)) / (2.0 * dt);
                    let diff = t * dpt * dpt * s.drho_dp / (rho * rho);
                    let cp_ig = 1000.0;
                    let lhs = s.cp(cp_ig) - s.cv(cp_ig, g.r());
                    assert!(rel(lhs, diff) < 1e-7, "{what}");
                    // c_v − c_v^ig = ∂(u − u^ig)/∂T at constant ρ, u − u^ig
                    // = h − h^ig − p/ρ + R T/M
                    let u_dep = |p: f64, t: f64| {
                        let s = at(p, t);
                        s.h_dep - p / s.rho + g.r() * t
                    };
                    let (pu, pd) = (g.pressure(rho, t + dt), g.pressure(rho, t - dt));
                    let du = (u_dep(pu, t + dt) - u_dep(pd, t - dt)) / (2.0 * dt);
                    assert!(
                        (du - s.cv_dep).abs() < 1e-6 * (g.r() + s.cv_dep.abs()),
                        "{what}"
                    );
                    // the speed of sound from the isentrope: (∂p/∂ρ)_s with
                    // (∂T/∂p)_s along it
                    let dts = s.isentropic_dt_dp(cp_ig);
                    let (up, dn) = (at(p + dp, t + dts * dp), at(p - dp, t - dts * dp));
                    let c2 = 2.0 * dp / (up.rho - dn.rho);
                    let c = s.sound_speed(cp_ig, g.r());
                    assert!(rel(c2, c * c) < 1e-7, "{what}");
                }
            }
        }
    }

    #[test]
    fn stable_root_below_the_critical_temperature() {
        // carbon dioxide at 280 K: a gas at 2 MPa, a liquid at 6 MPa (the
        // saturation pressure of the equation lies between); three roots
        // above B near saturation
        for e in EQUATIONS {
            let g = carbon_dioxide(e);
            let gas = g.state(2.0e6, 280.0).expect("a state");
            let liquid = g.state(6.0e6, 280.0).expect("a state");
            assert!(
                gas.rho < 100.0 && liquid.rho > 600.0,
                "{e:?}: {} {}",
                gas.rho,
                liquid.rho
            );
            let near = g.state(4.0e6, 280.0).expect("a state");
            assert_eq!(near.roots, 3, "{e:?}");
            // the gas of the all-speed form: no state where the liquid is
            // stable (at 6 MPa the one root of the liquid branch), the same
            // state where the gas is
            assert_eq!(liquid.roots, 1, "{e:?}");
            assert!(liquid.liquid && !gas.liquid && !near.liquid, "{e:?}");
            assert!(g.gas_state(6.0e6, 280.0).is_none(), "{e:?}");
            assert_eq!(g.gas_state(2.0e6, 280.0), Some(gas), "{e:?}");
            assert_eq!(g.gas_state(4.0e6, 280.0), Some(near), "{e:?}");
            // above the critical temperature one root, never a liquid
            let dense = g.state(20.0e6, 320.0).expect("a state");
            assert!(!dense.liquid && dense.roots == 1, "{e:?}");
        }
    }

    #[test]
    fn no_state_without_a_root() {
        let g = nitrogen(Equation::PengRobinson);
        assert!(g.state(-1.0, 300.0).is_none());
        assert!(g.state(1e5, 0.0).is_none());
        assert!(g.state(f64::NAN, 300.0).is_none());
    }

    /// One state of the reference data (check V15 (b)): temperature (K),
    /// pressure (Pa), density (kg/m³), speed of sound (m/s), Joule–Thomson
    /// coefficient (K/MPa), and the ideal-gas c_p (J/(kg K)) of the same
    /// temperature (the tables at 1 kPa).
    struct Reference {
        t: f64,
        p: f64,
        rho: f64,
        sound: f64,
        jt: f64,
        cp_ig: f64,
    }

    /// The reference equations of state of nitrogen (Span, Lemmon,
    /// Jacobsen, Wagner and Yokozeki 2000), carbon dioxide (Span and Wagner
    /// 1996) and n-dodecane (Lemmon and Huber 2004), values of the NIST
    /// Chemistry WebBook fluid tables (SRD 69), read 2026-12-05
    /// (`docs/verification/DATA_SOURCES.md`, section 3o).
    const NITROGEN: [Reference; 3] = [
        Reference {
            t: 300.0,
            p: 5.0e6,
            rho: 56.3445,
            sound: 363.420,
            jt: 1.75005,
            cp_ig: 1039.74,
        },
        Reference {
            t: 300.0,
            p: 20.0e6,
            rho: 212.537,
            sound: 425.963,
            jt: 0.716253,
            cp_ig: 1039.74,
        },
        Reference {
            t: 200.0,
            p: 10.0e6,
            rho: 199.439,
            sound: 307.710,
            jt: 2.65463,
            cp_ig: 1039.10,
        },
    ];
    const CARBON_DIOXIDE: [Reference; 3] = [
        Reference {
            t: 350.0,
            p: 10.0e6,
            rho: 228.804,
            sound: 248.624,
            jt: 6.04349,
            cp_ig: 895.160,
        },
        Reference {
            t: 420.0,
            p: 10.0e6,
            rho: 147.475,
            sound: 298.768,
            jt: 4.08525,
            cp_ig: 955.515,
        },
        Reference {
            t: 500.0,
            p: 10.0e6,
            rho: 113.071,
            sound: 337.450,
            jt: 2.69482,
            cp_ig: 1014.15,
        },
    ];
    const DODECANE: [Reference; 2] = [
        Reference {
            t: 700.0,
            p: 3.0e6,
            rho: 249.474,
            sound: 96.3970,
            jt: 9.92864,
            cp_ig: 3128.72,
        },
        Reference {
            t: 700.0,
            p: 6.0e6,
            rho: 387.424,
            sound: 253.366,
            jt: 1.04289,
            cp_ig: 3128.72,
        },
    ];

    /// V15 (b): density, speed of sound and Joule–Thomson coefficient of
    /// the two equations against the reference data, with the critical
    /// points of the reference equations and the acentric factors of the
    /// kernel (`realfluid::gases`, `realfluid::fuels`). The bounds are the
    /// errors of the equations themselves (the step page lists them, check
    /// V15): nitrogen and carbon dioxide within 3.5 % in density, 9 % in the
    /// speed of sound and 15 % in the Joule–Thomson coefficient; the
    /// heavy, long molecule of n-dodecane near its critical point 9 to
    /// 20 % in density, the known weakness of a cubic equation without a
    /// volume translation (a gap of the feature row).
    #[test]
    fn reference_data_of_three_gases() {
        use crate::realfluid::{Component, fuels, gases};
        let gas = |c: &Component, e: Equation| Gas {
            equation: e,
            tc: c.tc,
            pc: c.pc,
            omega: c.omega,
            molar_mass: c.molar_mass,
        };
        let sets: [(&str, Component, &[Reference], [f64; 3]); 3] = [
            ("nitrogen", gases::N2, &NITROGEN, [0.035, 0.09, 0.15]),
            (
                "carbon dioxide",
                gases::CO2,
                &CARBON_DIOXIDE,
                [0.035, 0.09, 0.15],
            ),
            (
                "n-dodecane",
                fuels::N_DODECANE.component,
                &DODECANE,
                [0.21, 0.26, 0.42],
            ),
        ];
        for (name, c, refs, bound) in sets {
            for e in EQUATIONS {
                let g = gas(&c, e);
                for x in refs {
                    let s = g.state(x.p, x.t).expect("a gas state");
                    let rho = s.rho / x.rho - 1.0;
                    let sound = s.sound_speed(x.cp_ig, g.r()) / x.sound - 1.0;
                    // μ_JT = −(∂h/∂p)_T/c_p, in K/MPa
                    let jt = -s.dh_dp() / s.cp(x.cp_ig) * 1e6 / x.jt - 1.0;
                    std::println!(
                        "{name} {} {} K {} MPa: density {:+.2} %, sound {:+.2} %, \
                         Joule-Thomson {:+.1} %",
                        e.name(),
                        x.t,
                        x.p / 1e6,
                        100.0 * rho,
                        100.0 * sound,
                        100.0 * jt
                    );
                    assert!(
                        rho.abs() < bound[0],
                        "{name} {e:?} {} K: density {rho}",
                        x.t
                    );
                    assert!(
                        sound.abs() < bound[1],
                        "{name} {e:?} {} K: sound {sound}",
                        x.t
                    );
                    assert!(jt.abs() < bound[2], "{name} {e:?} {} K: JT {jt}", x.t);
                }
            }
        }
    }
}
