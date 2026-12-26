//! A premixed hydrogen deflagration on meshes far coarser than the flame
//! (relief valve plan, stage RV4): the flame-speed closure carried to the
//! all-speed form.
//!
//! A laminar hydrogen flame is about 0.4 mm thick; a container meshed in
//! centimetres cannot resolve it. With `[chemistry] interaction =
//! "flame-speed"` the species H2, O2 and H2O react by the one step
//! H2 + ½ O2 → H2O at the rate a flame of burning speed S gives:
//!
//!   ω̇_F = ρ_u S |∇c| (Y_F,u − Y_F,b)   (kg of fuel per m³ and s),
//!
//! the source of the turbulent flame speed closure (Zimont 2000, Exp.
//! Therm. Fluid Sci. 21:179) written in the fuel. The progress
//! c = (Y_F,u − Y_F)/(Y_F,u − Y_F,b) follows from the elements of each
//! cell: the fresh fuel Y_F,u = Y_H2 + Y_H2O M_H2/M_H2O (the hydrogen the
//! cell holds, the fresh gas carries no water), the fresh oxygen likewise,
//! and the burnt fuel Y_F,b what is left when the oxygen runs out (rich
//! mixtures). The heat release is the formation enthalpy the step turns
//! into sensible heat, so the all-speed energy carries it and the burnt
//! state is complete combustion (no dissociation: about 3 % hot near
//! stoichiometry, less for lean mixtures).
//!
//! **Burning speed.** S = max(Ξ S_L, S_T): the laminar speed of the fresh
//! gas, which the compression ahead of the flame heats,
//!
//!   S_L = S_L,0 (T_u/T_0)^α (1 + β ln(p/p_0)),  T_u = T_0 (p/p_0)^((γ−1)/γ),
//!
//! (α = 1.54, β = 0.43 for hydrogen-air, Iijima & Takeno 1986, Combust.
//! Flame 65:35), wrinkled by Ξ = Ξ_lp Ξ_DL:
//!
//! - Ξ_lp, the leading-point factor of lean hydrogen (its thermodiffusive
//!   cells burn faster than the flat flame; Lipatnikov & Chomiak 2005,
//!   Prog. Energy Combust. Sci. 31:1), a number of the case;
//! - Ξ_DL = max(1, (r/R_0)^β_DL) the self-similar growth of the
//!   Darrieus–Landau wrinkles with the flame radius r from the ignition
//!   point (fractal excess β_DL = 1/3, Gostintsev, Istratov & Shulenin
//!   1988, Combust. Explos. Shock Waves 24:563), capped at `max_wrinkling`.
//!
//! With a turbulence model S_T = A u'^¾ (Ξ_lp S_L)^½ α_u^−¼ l_t^¼ of
//! Zimont, A = 0.52. Within a time step a cell burns at most the fuel it
//! holds above Y_F,b, at most half of it per step (the source is held
//! over the step while the transport moves fuel too). The model constants are tuned values; results depend
//! on them (limitations page, case stated as a demonstration).

use anyhow::Result;
use serde::{Deserialize, Serialize};

/// The molar masses of the step (kg/mol).
pub const M_H2: f64 = 2.015_88e-3;
/// Oxygen.
pub const M_O2: f64 = 31.998_8e-3;
/// Water.
pub const M_H2O: f64 = 18.015_28e-3;
/// The share of a cell's burnable fuel that may burn within one time step.
pub const STEP_SHARE: f64 = 0.5;
/// The universal gas constant (J/(mol K)).
const R_GAS: f64 = 8.314_462_618;

/// `[chemistry.deflagration]` (stage RV4).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DeflagrationSection {
    /// The laminar burning speed S_L,0 of the fresh mixture at
    /// `fresh_temperature` and `fresh_pressure` (m/s).
    pub laminar_speed: f64,
    /// The temperature of the fresh gas at the start (K; default: the
    /// fluid's temperature).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fresh_temperature: Option<f64>,
    /// The pressure of the fresh gas at the start (Pa, absolute; default:
    /// `[initial] pressure`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fresh_pressure: Option<f64>,
    /// γ of the fresh gas, which the pressure rise compresses
    /// adiabatically (default 1.4).
    #[serde(default = "gamma_default")]
    pub fresh_gamma: f64,
    /// α of S_L ∝ (T_u/T_0)^α (default 1.54, hydrogen-air).
    #[serde(default = "alpha_default")]
    pub temperature_exponent: f64,
    /// β of S_L ∝ 1 + β ln(p/p_0) (default 0.43, hydrogen-air).
    #[serde(default = "beta_default")]
    pub pressure_exponent: f64,
    /// The thermal diffusivity of the fresh gas α_u (m²/s) of the
    /// turbulent speed (default 3.0e-5, lean hydrogen-air at 300 K).
    #[serde(default = "diffusivity_default")]
    pub fresh_diffusivity: f64,
    /// The leading-point factor Ξ_lp of lean hydrogen (default 1).
    #[serde(default = "one")]
    pub leading_point: f64,
    /// The Darrieus–Landau wrinkling of a growing flame.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wrinkling: Option<WrinklingSection>,
    /// A of Zimont's turbulent speed (default 0.52).
    #[serde(default = "zimont_a")]
    pub a: f64,
}

/// `[chemistry.deflagration.wrinkling]`: Ξ_DL = max(1, (r/R_0)^β).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct WrinklingSection {
    /// The ignition point the flame radius is measured from (m).
    pub ignition: [f64; 3],
    /// R_0, the radius at which the wrinkles start to grow (m, default 1.0).
    #[serde(default = "one")]
    pub radius: f64,
    /// β, the fractal excess (default 1/3).
    #[serde(default = "third")]
    pub exponent: f64,
    /// The largest Ξ_DL (default 3).
    #[serde(default = "three")]
    pub max_wrinkling: f64,
}

fn gamma_default() -> f64 {
    1.4
}
fn alpha_default() -> f64 {
    1.54
}
fn beta_default() -> f64 {
    0.43
}
fn diffusivity_default() -> f64 {
    3.0e-5
}
fn one() -> f64 {
    1.0
}
fn third() -> f64 {
    1.0 / 3.0
}
fn three() -> f64 {
    3.0
}
fn zimont_a() -> f64 {
    super::premixed::ZIMONT_A
}

impl DeflagrationSection {
    /// Checks the numbers.
    pub fn check(&self) -> Result<()> {
        let bad = |k: &str, m: &str| {
            Err(super::mechanism::bad(
                format!("chemistry.deflagration.{k}"),
                format!("`chemistry.deflagration.{k}` {m}"),
            ))
        };
        if !(self.laminar_speed.is_finite() && self.laminar_speed > 0.0) {
            return bad("laminar_speed", "must be positive (m/s)");
        }
        if !(self.fresh_gamma > 1.0 && self.fresh_gamma < 2.0) {
            return bad("fresh_gamma", "must lie between 1 and 2");
        }
        if !(self.fresh_diffusivity > 0.0) {
            return bad("fresh_diffusivity", "must be positive (m²/s)");
        }
        if !(self.leading_point >= 1.0 && self.leading_point.is_finite()) {
            return bad("leading_point", "must be at least 1");
        }
        if !(self.a > 0.0) {
            return bad("a", "must be positive");
        }
        for (k, v) in [
            ("fresh_temperature", self.fresh_temperature),
            ("fresh_pressure", self.fresh_pressure),
        ] {
            if let Some(v) = v
                && !(v.is_finite() && v > 0.0)
            {
                return bad(k, "must be positive");
            }
        }
        if let Some(w) = &self.wrinkling {
            if !(w.radius > 0.0) {
                return bad("wrinkling.radius", "must be positive (m)");
            }
            if !(w.exponent >= 0.0 && w.exponent < 1.0) {
                return bad("wrinkling.exponent", "must lie in [0, 1)");
            }
            if !(w.max_wrinkling >= 1.0) {
                return bad("wrinkling.max_wrinkling", "must be at least 1");
            }
        }
        Ok(())
    }
}

/// The compiled model of a run.
#[derive(Debug, Clone)]
pub struct Deflagration {
    /// The section.
    pub sec: DeflagrationSection,
    /// T_0 and p_0 of the fresh gas.
    pub t0: f64,
    /// p_0.
    pub p0: f64,
    /// Indices of H2, O2, H2O among the species of the case.
    pub fuel: usize,
    /// O2.
    pub oxygen: usize,
    /// H2O.
    pub water: usize,
}

/// The fresh and burnt fuel and the fresh oxygen of a cell from its
/// elements: (Y_F,u, Y_O2,u, Y_F,b).
pub fn fresh_and_burnt(y_f: f64, y_o: f64, y_w: f64) -> (f64, f64, f64) {
    let (y_f, y_o, y_w) = (y_f.max(0.0), y_o.max(0.0), y_w.max(0.0));
    let fu = y_f + y_w * M_H2 / M_H2O;
    let ou = y_o + y_w * 0.5 * M_O2 / M_H2O;
    // the fuel the fresh oxygen can burn
    let burnable = ou * M_H2 / (0.5 * M_O2);
    (fu, ou, (fu - burnable).max(0.0))
}

/// The progress c of a cell, 0 fresh, 1 burnt; 0 where there is no fuel
/// to burn.
pub fn progress(y_f: f64, y_o: f64, y_w: f64) -> f64 {
    let (fu, _, fb) = fresh_and_burnt(y_f, y_o, y_w);
    let d = fu - fb;
    if d <= 1e-9 {
        return 0.0;
    }
    ((fu - y_f.max(0.0)) / d).clamp(0.0, 1.0)
}

impl Deflagration {
    /// The laminar speed of the fresh gas at the pressure `p` and the
    /// temperature T_u of the fresh gas compressed to it; returns (S_L, T_u).
    pub fn laminar(&self, p: f64) -> (f64, f64) {
        let s = &self.sec;
        let ratio = (p / self.p0).max(1e-3);
        let tu = self.t0 * ratio.powf((s.fresh_gamma - 1.0) / s.fresh_gamma);
        (self.laminar_at(p, tu), tu)
    }

    /// The laminar speed of fresh gas at the pressure `p` and the
    /// temperature `tu`, however it came there (a shock heats it more than
    /// the isentrope of [`laminar`](Self::laminar)).
    fn laminar_at(&self, p: f64, tu: f64) -> f64 {
        let s = &self.sec;
        let ratio = (p / self.p0).max(1e-3);
        s.laminar_speed
            * (tu / self.t0).powf(s.temperature_exponent)
            * (1.0 + s.pressure_exponent * ratio.ln()).max(0.0)
    }

    /// Ξ_lp S_L of fresh gas at `p` and `tu`: the burning speed without the
    /// Darrieus–Landau wrinkling and without turbulence.
    pub fn leading_speed(&self, p: f64, tu: f64) -> f64 {
        self.sec.leading_point * self.laminar_at(p, tu)
    }

    /// The Darrieus–Landau factor at a point.
    pub fn wrinkling(&self, x: [f64; 3]) -> f64 {
        match &self.sec.wrinkling {
            None => 1.0,
            Some(w) => {
                let r = ((x[0] - w.ignition[0]).powi(2)
                    + (x[1] - w.ignition[1]).powi(2)
                    + (x[2] - w.ignition[2]).powi(2))
                .sqrt();
                (r / w.radius).powf(w.exponent).clamp(1.0, w.max_wrinkling)
            }
        }
    }

    /// The burning speed S and the fresh density ρ_u of a cell at pressure
    /// `p` with the mass fractions of the fresh gas `fresh_inv_m` (Σ Y/M
    /// of the fresh mixture, mol/kg), Ξ_DL `xi_dl` and turbulence k, ε
    /// (zero without a model): (S, ρ_u, S_L).
    pub fn speed(&self, p: f64, fresh_inv_m: f64, xi_dl: f64, k: f64, eps: f64) -> (f64, f64, f64) {
        let (sl, tu) = self.laminar(p);
        let rho_u = p / (R_GAS * fresh_inv_m * tu);
        let slp = self.sec.leading_point * sl;
        let st = super::premixed::zimont_speed(self.sec.a, k, eps, slp, self.sec.fresh_diffusivity);
        ((slp * xi_dl).max(st), rho_u, sl)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model() -> Deflagration {
        Deflagration {
            sec: DeflagrationSection {
                laminar_speed: 1.0,
                fresh_temperature: None,
                fresh_pressure: None,
                fresh_gamma: 1.4,
                temperature_exponent: 1.54,
                pressure_exponent: 0.43,
                fresh_diffusivity: 3e-5,
                leading_point: 1.5,
                wrinkling: Some(WrinklingSection {
                    ignition: [0.0; 3],
                    radius: 1.0,
                    exponent: 1.0 / 3.0,
                    max_wrinkling: 3.0,
                }),
                a: 0.52,
            },
            t0: 300.0,
            p0: 1e5,
            fuel: 0,
            oxygen: 1,
            water: 2,
        }
    }

    #[test]
    fn the_elements_give_the_fresh_and_the_burnt_state() {
        // lean: 0.02 H2, 0.23 O2 -> all the fuel burns
        let (fu, ou, fb) = fresh_and_burnt(0.02, 0.23, 0.0);
        assert_eq!((fu, ou, fb), (0.02, 0.23, 0.0));
        // half burnt: the water holds the burnt half
        let w = 0.01 * M_H2O / M_H2;
        let o = 0.23 - 0.01 * 0.5 * M_O2 / M_H2;
        let (fu, ou, _) = fresh_and_burnt(0.01, o, w);
        assert!((fu - 0.02).abs() < 1e-12 && (ou - 0.23).abs() < 1e-12);
        assert!((progress(0.01, o, w) - 0.5).abs() < 1e-12);
        // rich: the oxygen runs out first
        let (_, _, fb) = fresh_and_burnt(0.05, 0.23, 0.0);
        assert!((fb - (0.05 - 0.23 * M_H2 / (0.5 * M_O2))).abs() < 1e-12);
        assert_eq!(progress(0.0, 0.23, 0.0), 0.0);
    }

    #[test]
    fn the_burning_speed_follows_pressure_wrinkling_and_turbulence() {
        let m = model();
        assert_eq!(m.laminar(1e5), (1.0, 300.0));
        let (sl, tu) = m.laminar(2e5);
        let tu_exact = 300.0 * 2f64.powf(0.4 / 1.4);
        assert!((tu - tu_exact).abs() < 1e-9);
        let exact = (tu_exact / 300.0).powf(1.54) * (1.0 + 0.43 * 2f64.ln());
        assert!((sl - exact).abs() < 1e-12);
        assert_eq!(m.wrinkling([0.5, 0.0, 0.0]), 1.0);
        assert!((m.wrinkling([8.0, 0.0, 0.0]) - 2.0).abs() < 1e-12);
        assert_eq!(m.wrinkling([100.0, 0.0, 0.0]), 3.0);
        // laminar: Ξ_lp Ξ_DL S_L
        let (s, rho_u, _) = m.speed(1e5, 1.0 / 0.029, 2.0, 0.0, 0.0);
        assert!((s - 3.0).abs() < 1e-12);
        assert!((rho_u - 1e5 * 0.029 / (R_GAS * 300.0)).abs() < 1e-12);
        // strong turbulence wins
        let (s, _, _) = m.speed(1e5, 1.0 / 0.029, 1.0, 50.0, 500.0);
        assert!(s > 1.5, "S_T {s}");
    }
}
