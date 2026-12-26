//! A plenum behind an outlet of the all-speed form (step 33, stage AS10b):
//! a vessel, a manifold or a crank case of the volume V that is not meshed.
//!
//! The vessel holds one well-mixed gas at rest. What leaves the domain
//! fills it, what enters the domain empties it, and a nozzle of the area A
//! may let gas out to a surrounding pressure:
//!
//! ```text
//! dM/dt = ṁ − ṁ_n                       ṁ: out of the domain, both signs
//! dE/dt = Σ ṁ (c_p T + ½|u|²) − ṁ_n c_p T_v      E = p V/(γ − 1)
//! p = (γ − 1) E/V        T_v = p V/(M R)
//! ```
//!
//! with the total enthalpy of the gas that crosses each face (that of the
//! vessel where gas flows back). ṁ_n is the isentropic flow through the
//! nozzle, choked where the pressure ratio asks for it. The trapezoidal
//! rule joins the ends of a time step, the new end with the fluxes of the
//! last outer iteration, so vessel and flow close together.

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// `plenum = { volume = ..., temperature = ... }` of a static-pressure
/// outlet: the start pressure is the `pressure` of the outlet.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PlenumSection {
    /// Volume V (m³) of the vessel; of a wedge or a half model the share
    /// that belongs to it.
    pub volume: f64,
    /// Temperature (K) of the gas in it at the start.
    pub temperature: f64,
    /// Area (m²) of a nozzle that lets gas out of the vessel; default none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub discharge_area: Option<f64>,
    /// Absolute pressure (Pa) behind that nozzle.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub discharge_pressure: Option<f64>,
}

/// The rates of the vessel: the mass flow into it (kg/s) and the enthalpy
/// flow into it (W).
pub type Rates = [f64; 2];

/// The state of a vessel.
#[derive(Debug, Clone, PartialEq)]
pub struct Plenum {
    section: PlenumSection,
    gamma: f64,
    r: f64,
    /// Mass (kg) and internal energy (J) now, and their rates.
    now: ([f64; 2], Rates),
    /// The same at the start of the time step.
    start: ([f64; 2], Rates),
    /// `start` before the last step start (taking a step back).
    saved: Option<([f64; 2], Rates)>,
}

impl Plenum {
    /// The vessel of `section` at the absolute pressure `p` (Pa) with a gas
    /// of the ratio `gamma` and the gas constant `r` (J/(kg K)).
    pub fn new(section: PlenumSection, p: f64, gamma: f64, r: f64) -> Self {
        let v = section.volume;
        let state = [p * v / (r * section.temperature), p * v / (gamma - 1.0)];
        Self {
            section,
            gamma,
            r,
            now: (state, [0.0; 2]),
            start: (state, [0.0; 2]),
            saved: None,
        }
    }

    /// The absolute pressure (Pa).
    pub fn pressure(&self) -> f64 {
        (self.gamma - 1.0) * self.now.0[1] / self.section.volume
    }

    /// The temperature (K).
    pub fn temperature(&self) -> f64 {
        self.pressure() * self.section.volume / (self.now.0[0] * self.r)
    }

    /// The mass (kg).
    pub fn mass(&self) -> f64 {
        self.now.0[0]
    }

    /// The mass flow out through the nozzle (kg/s) at the present state.
    pub fn discharge(&self) -> f64 {
        let (Some(area), Some(out)) =
            (self.section.discharge_area, self.section.discharge_pressure)
        else {
            return 0.0;
        };
        let (p, t, g) = (self.pressure(), self.temperature(), self.gamma);
        if p <= out {
            return 0.0;
        }
        let critical = (2.0 / (g + 1.0)).powf(g / (g - 1.0));
        let x = (out / p).max(critical);
        let flow = 2.0 * g / (g - 1.0) * (x.powf(2.0 / g) - x.powf((g + 1.0) / g));
        area * p * (flow / (self.r * t)).sqrt()
    }

    /// The step of `dt` (s) from the start of the step, with the mass flow
    /// `inflow[0]` (kg/s) and the enthalpy flow `inflow[1]` (W, c_p T and
    /// kinetic energy) that the domain sends into the vessel at its end.
    pub fn advance(&mut self, dt: f64, inflow: Rates) {
        // the nozzle follows the end state: a few passes settle it
        let cp = self.gamma * self.r / (self.gamma - 1.0);
        for _ in 0..8 {
            let out = self.discharge();
            let rates = [inflow[0] - out, inflow[1] - out * cp * self.temperature()];
            let (y, r) = self.start;
            let mut next = [0.0; 2];
            for i in 0..2 {
                // (never below a thousandth: the vessel does not run empty)
                next[i] = (y[i] + 0.5 * dt * (r[i] + rates[i])).max(1e-3 * y[i]);
            }
            let settled = (next[1] - self.now.0[1]).abs() <= 1e-14 * next[1];
            self.now = (next, rates);
            if settled || self.section.discharge_area.is_none() {
                break;
            }
        }
    }

    /// The end of the last step becomes the start of the next one.
    pub fn step_start(&mut self) {
        self.saved = Some(self.start);
        self.start = self.now;
    }

    /// Takes the last [`Self::step_start`] back.
    pub fn step_back(&mut self) {
        if let Some(s) = self.saved.take() {
            self.now = self.start;
            self.start = s;
        }
    }

    /// Mass, energy and their rates, for a restart file.
    pub fn state(&self) -> [f64; 4] {
        let ([m, e], [a, b]) = self.now;
        [m, e, a, b]
    }

    /// Takes [`Self::state`] back.
    pub fn restore(&mut self, s: [f64; 4]) {
        self.now = ([s[0], s[1]], [s[2], s[3]]);
        self.start = self.now;
        self.saved = None;
    }
}

/// A vessel at the end of a run, for the report.
#[derive(Debug, Clone, Serialize)]
pub struct PlenumSummary {
    /// The boundary it stands behind.
    pub boundary: String,
    /// Absolute pressure (Pa).
    pub pressure: f64,
    /// Temperature (K).
    pub temperature: f64,
    /// Mass (kg).
    pub mass: f64,
    /// Mass flow out through its nozzle (kg/s).
    pub discharge: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    const GAMMA: f64 = 1.4;
    const R: f64 = 287.0;

    fn vessel(area: Option<f64>) -> Plenum {
        let s = PlenumSection {
            volume: 2.0e-3,
            temperature: 300.0,
            discharge_area: area,
            discharge_pressure: area.map(|_| 1.0e4),
        };
        Plenum::new(s, 1.0e5, GAMMA, R)
    }

    /// Filled with a constant flow of gas of the total temperature T₀:
    /// V dp/dt = γ R T₀ ṁ exactly, and the mass adds up.
    #[test]
    fn filling_raises_the_pressure_by_the_enthalpy() {
        let mut v = vessel(None);
        let (m, t0, dt) = (0.01, 350.0, 1e-3);
        let cp = GAMMA * R / (GAMMA - 1.0);
        // (the rate of the first step start is that of a vessel at rest)
        v.advance(0.0, [m, m * cp * t0]);
        for _ in 0..100 {
            v.step_start();
            v.advance(dt, [m, m * cp * t0]);
        }
        let want = 1.0e5 + GAMMA * R * t0 * m * 0.1 / 2.0e-3;
        assert!((v.pressure() - want).abs() < 1e-9 * want);
        assert!((v.mass() - (1.0e5 * 2.0e-3 / (R * 300.0) + 1e-3)).abs() < 1e-15);
    }

    /// Emptied through a choked nozzle the vessel follows its exact law,
    /// p/p₀ = (1 + ½(γ − 1) t/τ)^(−2γ/(γ − 1)) with τ = M₀/ṁ₀, on the
    /// isentrope, to second order in the step.
    #[test]
    fn a_choked_nozzle_empties_it_on_the_exact_law() {
        let error = |n: usize| {
            let mut v = vessel(Some(1.0e-6));
            v.advance(0.0, [0.0; 2]);
            let tau = v.mass() / v.discharge();
            let end = 0.5 * tau;
            for _ in 0..n {
                v.step_start();
                v.advance(end / n as f64, [0.0; 2]);
            }
            let x: f64 = 1.0 + 0.5 * (GAMMA - 1.0) * 0.5;
            let p = 1.0e5 * x.powf(-2.0 * GAMMA / (GAMMA - 1.0));
            let t = 300.0 * x.powf(-2.0);
            assert!((v.temperature() - t).abs() < 0.05, "{}", v.temperature());
            (v.pressure() / p - 1.0).abs()
        };
        let (coarse, fine) = (error(20), error(40));
        assert!(coarse < 2e-4, "{coarse}");
        assert!((3.5..4.5).contains(&(coarse / fine)), "{coarse} {fine}");
    }

    /// A step taken back leaves the state of its start.
    #[test]
    fn a_step_can_be_taken_back() {
        let mut v = vessel(Some(1.0e-6));
        v.advance(0.0, [0.0; 2]);
        v.step_start();
        v.advance(1e-3, [0.01, 3000.0]);
        let before = v.clone();
        v.step_start();
        v.advance(1e-3, [0.02, 6000.0]);
        v.step_back();
        assert_eq!(v.state(), before.state());
        assert_eq!(v.start, before.start);
    }
}
