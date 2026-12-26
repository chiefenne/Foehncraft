//! Melts that foam (step 41, stage P8, D604): a gas that is dissolved in
//! the melt goes into bubbles, and the melt grows with them,
//! `[vof.phase.foam]`.
//!
//! The model is the cell model of the foaming literature (Amon & Denson,
//! Polymer Engineering and Science 24 (1984) 1026): every kilogram of melt
//! holds the same number of bubbles, and each has its own shell of melt.
//! Per cell of the mesh there are two numbers, both transported with the
//! melt:
//!
//! - `foam`, the volume x of the bubbles over the volume of the melt; the
//!   foam is 1 + x times as large as the melt, the radius of a bubble is
//!   R = (3x/(4π N))^(1/3) with N bubbles per m³ of melt;
//! - `foam_gas`, the gas g in the bubbles (kg per kg of melt). The rest of
//!   the gas is in the melt.
//!
//! Two things hold a bubble back.
//!
//! - The thick melt: 4η Ṙ/R (1 − (R/S)³) = p_gas − p − 2σ/R, with the
//!   radius S of the shell and the ideal gas in the bubble.
//! - The way of the gas through the melt: it comes out of a layer around
//!   the bubble with a parabolic profile (Rosner & Epstein, Chemical
//!   Engineering Science 27 (1972) 69) and by steady diffusion. At the wall
//!   of the bubble the melt holds what Henry's law gives at the pressure of
//!   the bubble; far from it, the mean of what is left. A foam that stands
//!   long enough ends with the gas of both in equilibrium.
//!
//! p is the pressure of the flow. The growth stands in the pressure rows,
//! with its change with the pressure, so a mould that is full holds the
//! foam back and gets its pressure from it
//! ([`foehncraft_kernels::plastics::FoamStep`]).
//!
//! The run has one temperature. Not in this stage: bubbles that appear one
//! after the other, that merge or break, the viscosity of the foam by its
//! bubbles, and its weight (the density of the phase stays that of the
//! melt).

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::case::FlowCase;
use crate::device::{Buf, FlowDevice, PlasticsOp};
use crate::simplec::Flow;
use foehncraft_kernels::plastics::{self, FoamLaw};

/// The name of the transported scalar x, the volume of the bubbles over
/// that of the melt.
pub const SCALAR: &str = "foam";

/// The name of the transported scalar g, the gas in the bubbles.
pub const GAS: &str = "foam_gas";

/// The gas constant (J/(mol K)).
const R: f64 = 8.314_462_618;

/// `[vof.phase.foam]`: the gas of a melt that foams.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FoamSection {
    /// The gas in the melt (kg per kg of melt).
    pub gas_content: f64,
    /// Its solubility after Henry (kg per kg of melt and Pa).
    pub solubility: f64,
    /// Its diffusivity in the melt (m²/s).
    pub diffusivity: f64,
    /// Its molar mass (kg/mol): 0.04401 for carbon dioxide, 0.02801 for
    /// nitrogen.
    pub molar_mass: f64,
    /// The number of bubbles per m³ of melt.
    pub bubble_density: f64,
    /// The radius of a bubble at the start (m; default 1e-6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bubble_radius: Option<f64>,
    /// The surface tension of the bubbles (N/m; default 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<f64>,
    /// The density of the melt (kg/m³), where the phase has another one, as
    /// a slow flow with a raised density does (default: that of the phase).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub melt_density: Option<f64>,
    /// Where the numbers come from (a paper, a data sheet); free text.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

impl FoamSection {
    /// The law of a melt of the density `rho` and the viscosity `viscosity`
    /// at the temperature `t`, or what is wrong with the table.
    fn law(&self, name: &str, rho: f64, viscosity: f64, t: f64) -> Result<FoamLaw> {
        let radius = self.bubble_radius.unwrap_or(1.0e-6);
        let sigma = self.surface_tension.unwrap_or(0.0);
        let rho = self.melt_density.unwrap_or(rho);
        for (key, x) in [
            ("gas_content", self.gas_content),
            ("solubility", self.solubility),
            ("diffusivity", self.diffusivity),
            ("molar_mass", self.molar_mass),
            ("bubble_density", self.bubble_density),
            ("bubble_radius", radius),
            ("melt_density", rho),
        ] {
            crate::need!(
                x > 0.0 && x.is_finite(),
                FOAM,
                "[[vof.phase]] `{name}` foam: {key} = {x:e} must be above 0"
            );
        }
        crate::need!(
            sigma >= 0.0 && sigma.is_finite(),
            FOAM,
            "[[vof.phase]] `{name}` foam: surface_tension = {sigma:e} must be 0 or more"
        );
        let law = FoamLaw {
            rho,
            viscosity,
            content: self.gas_content,
            solubility: self.solubility,
            diffusivity: self.diffusivity,
            gas: rho * R * t / self.molar_mass,
            sigma,
            number: self.bubble_density,
            nucleus: 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3) * self.bubble_density,
        };
        crate::need!(
            law.nucleus <= 0.1 && law.nucleus_gas() <= 0.5 * law.content,
            FOAM,
            "[[vof.phase]] `{name}` foam: the bubbles at the start take {:.3} of the volume of \
             the melt and hold {:.3} of its gas; a start needs small ones (at most 0.1 and 0.5; \
             fix: a smaller `bubble_radius` or `bubble_density`)",
            law.nucleus,
            law.nucleus_gas() / law.content
        );
        Ok(law)
    }
}

/// The phase of `[vof]` that foams and its law, `None` without one, or what
/// the case lacks for it (FOM001, FOM002).
pub fn phase(case: &FlowCase) -> Result<Option<(usize, FoamLaw)>> {
    let v = &case.vof;
    let Some(i) = v.phase.iter().position(|p| p.foam.is_some()) else {
        return Ok(None);
    };
    let p = &v.phase[i];
    let Some(table) = p.foam.as_ref() else {
        return Ok(None);
    };
    let mut no: Vec<&str> = Vec::new();
    if v.phase.iter().filter(|p| p.foam.is_some()).count() > 1 {
        no.push("a `foam` table in both phases");
    }
    if v.phase.iter().filter(|p| p.rheology.is_some()).count() != 1 || p.rheology.is_none() {
        no.push("any but one `rheology` table, that of the phase that foams");
    }
    if p.pvt.is_some() || p.cure.is_some() || p.crystallisation.is_some() || p.melting.is_some() {
        no.push("a `pvt`, `cure`, `crystallisation` or `melting` table of the phase");
    }
    if v.phase_change.is_some() {
        no.push("[vof.phase_change]");
    }
    if v.preform.is_some() {
        no.push("[vof.preform]");
    }
    if case.energy.is_some() {
        no.push("[energy] (a foam has the temperature of the run)");
    }
    if case.mesh_motion.is_some() {
        no.push("[mesh_motion]");
    }
    crate::need!(
        no.is_empty(),
        FOAM_UNSUPPORTED,
        "[[vof.phase]] `{}` foam does not work yet with: {}",
        p.name,
        no.join(", ")
    );
    crate::need!(
        case.time.is_some(),
        FOAM_UNSUPPORTED,
        "[[vof.phase]] `{}` foam: bubbles take their time to grow, which needs `[time]`",
        p.name
    );
    let viscosity = crate::rheology::reference_viscosity(case)?.unwrap_or(p.viscosity);
    let (t, _) = crate::rheology::conditions(case);
    Ok(Some((i, table.law(&p.name, p.density, viscosity, t)?)))
}

/// Puts the two scalars of a phase that foams into `[scalars]`. A table
/// with a mistake is left to [`phase`], which the check of the case calls.
pub(crate) fn declare(case: &mut FlowCase) {
    if let Ok(Some((_, law))) = phase(case) {
        crate::cure::carry(case, &[(SCALAR, law.nucleus), (GAS, law.nucleus_gas())]);
    }
}

/// The foam of a run: a part of [`crate::vof::Vof`].
#[derive(Debug)]
pub(crate) struct Foam {
    pub law: FoamLaw,
    pub phase: usize,
    /// The absolute pressure of the pressure field's zero (Pa).
    operating: f64,
    /// The time step of the rates (s; 0 before the first).
    pub dt: f64,
    /// The volume that the bubbles gained in the last pressure solve, per
    /// cell volume and second (host copy of the end of the step).
    pub gained: Vec<f64>,
    /// x and g at the start of the step, ε and −∂ε/∂p (device).
    bufs: Option<[Buf; 4]>,
}

impl Foam {
    /// The foam of `case` on `n` cells, if it has one.
    pub(crate) fn of(case: &FlowCase, n: usize) -> Result<Option<Self>> {
        Ok(phase(case)?.map(|(phase, law)| Self {
            law,
            phase,
            operating: crate::rheology::conditions(case).1,
            dt: 0.0,
            gained: vec![0.0; n],
            bufs: None,
        }))
    }

    /// The start of a step `dt`: the bubbles `state` (x, g) as they are.
    pub(crate) fn begin(
        &mut self,
        dev: &mut dyn FlowDevice,
        state: [Buf; 2],
        dt: f64,
    ) -> Result<()> {
        self.dt = dt;
        let n = self.gained.len();
        let b = match self.bufs {
            Some(b) => b,
            None => [dev.alloc(n)?, dev.alloc(n)?, dev.alloc(n)?, dev.alloc(n)?],
        };
        self.bufs = Some(b);
        dev.copy(state[0], b[0])?;
        dev.copy(state[1], b[1])
    }

    fn step(
        &self,
        dev: &mut dyn FlowDevice,
        op: u64,
        alpha: Buf,
        p: Buf,
        state: Option<[Buf; 2]>,
        rows: Option<(Buf, Buf)>,
    ) -> Result<()> {
        let Some([x, g, rate, slope]) = self.bufs else {
            return Ok(());
        };
        let [bubbles, gas] = state.unwrap_or([x, g]);
        dev.plastics(&PlasticsOp::Foam {
            op,
            law: self.law,
            dt: self.dt,
            phase: self.phase,
            operating: self.operating,
            alpha,
            p,
            bubbles,
            gas,
            rate: [rate, slope],
            rows,
        })
    }

    /// The growth at the pressure `p` of now in the pressure rows.
    pub(crate) fn rows(
        &self,
        dev: &mut dyn FlowDevice,
        alpha: Buf,
        p: Buf,
        rows: (Buf, Buf),
    ) -> Result<()> {
        self.step(dev, plastics::FOAM_ROWS, alpha, p, None, Some(rows))
    }

    /// The growth after the pressure correction `pc`.
    pub(crate) fn correct(&self, dev: &mut dyn FlowDevice, alpha: Buf, pc: Buf) -> Result<()> {
        self.step(dev, plastics::FOAM_CORRECT, alpha, pc, None, None)
    }

    /// The host copy of the growth, with the volume fraction `alpha` of
    /// the first phase.
    pub(crate) fn sync(&mut self, dev: &mut dyn FlowDevice, alpha: &[f64]) -> Result<()> {
        let Some([_, _, rate, _]) = self.bufs else {
            return Ok(());
        };
        let e = dev.download(rate)?;
        let first = self.phase == 0;
        for ((g, e), a) in self.gained.iter_mut().zip(&e).zip(alpha) {
            let a = a.clamp(0.0, 1.0);
            *g = if first { a } else { 1.0 - a } * e;
        }
        Ok(())
    }
}

/// The bubbles of `fl` at the end of a time step: they are as large as the
/// flow let them grow, and the gas goes on into them.
pub fn advance(fl: &mut Flow) -> Result<()> {
    let (Some(sc), Some(v)) = (fl.scalars.as_ref(), fl.vof.as_deref()) else {
        return Ok(());
    };
    let Some(f) = v.foam.as_ref().filter(|f| f.dt > 0.0) else {
        return Ok(());
    };
    let state = [sc.field_buffer(SCALAR)?, sc.field_buffer(GAS)?];
    f.step(
        fl.dev.as_mut(),
        plastics::FOAM_GROW,
        v.alpha,
        fl.f.p,
        Some(state),
        None,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 2 % of carbon dioxide in polystyrene at 200 °C or so.
    fn law() -> FoamLaw {
        let s: FoamSection = toml::from_str(
            "gas_content = 0.02\nsolubility = 4.0e-9\ndiffusivity = 1.0e-9\n\
             molar_mass = 0.04401\nbubble_density = 1.0e12\n",
        )
        .expect("a table");
        s.law("melt", 1000.0, 1000.0, 473.0).expect("a law")
    }

    #[test]
    fn a_foam_ends_where_melt_and_bubbles_are_in_equilibrium() {
        let l = law();
        let p = 1.0e5;
        let (mut x, mut g) = (l.nucleus, l.nucleus_gas());
        for _ in 0..40_000 {
            let (e, _) = l.growth(x, g, p, 0.01);
            x = (1.0 + x) * (1.0 + e * 0.01) - 1.0;
            g = l.diffused(x, g, 0.01);
        }
        let end = l.gas * (l.content - l.solubility * p) / p;
        assert!((x / end - 1.0).abs() < 1e-6, "{x} against {end}");
    }

    #[test]
    fn a_thick_melt_lets_a_bubble_grow_as_an_exponential() {
        // p_gas − p stays: d ln(x/(1 + x))/dt = 3 Δp/(4η)
        let mut l = law();
        l.viscosity = 1.0e6;
        l.nucleus = 1.0e-6;
        let (first, over, end) = (1.0e-4, 1.0e6, 4.0);
        let grown = first / (1.0 + first) * (3.0 * over / (4.0 * l.viscosity) * end).exp();
        let exact = grown / (1.0 - grown);
        // the step takes the gas pressure of its end, which gives an error
        // that goes with the step
        let off = |steps: i32| {
            let (mut x, dt) = (first, end / f64::from(steps));
            for _ in 0..steps {
                let (e, _) = l.growth(x, over * x / l.gas, 0.0, dt);
                x = (1.0 + x) * (1.0 + e * dt) - 1.0;
            }
            x / exact - 1.0
        };
        let (coarse, fine) = (off(4000), off(8000));
        assert!(coarse.abs() < 5e-3, "{coarse}");
        assert!((2.0 * fine - coarse).abs() < 1e-5, "{coarse} {fine}");
    }

    /// Scriven (Chemical Engineering Science 10 (1959) 1): R = 2β √(D t)
    /// with Ja = 2β³ e^{3β²} ∫_β^∞ s⁻² exp(−s² − 2β³/s) ds.
    fn jakob(beta: f64) -> f64 {
        let n = 200_000;
        let top = beta + 12.0;
        let h = (top - beta) / f64::from(n);
        let f = |s: f64| (3.0 * beta * beta - s * s - 2.0 * beta.powi(3) / s).exp() / (s * s);
        let sum: f64 = (0..n).map(|i| f(beta + h * (f64::from(i) + 0.5))).sum();
        2.0 * beta.powi(3) * sum * h
    }

    #[test]
    fn a_bubble_fed_by_diffusion_follows_scriven() {
        for beta in [0.3, 1.0, 3.0, 10.0] {
            let ja = jakob(beta);
            // one bubble in a very large shell, a thin melt
            let mut l = law();
            l.viscosity = 1.0e-3;
            l.number = 1.0;
            l.nucleus = 4.0 / 3.0 * std::f64::consts::PI * 1.0e-21;
            let p = 1.0e5;
            // Ja = ρ Δc/ρ_gas with ρ_gas = ρ p/gas
            l.solubility = 1.0e-12;
            l.content = ja * p / l.gas + l.solubility * p;
            let gas = |x: f64| p * x / l.gas;
            let (mut x, dt) = (l.nucleus, 1.0e-3);
            for _ in 0..4000 {
                let mut to = x;
                for _ in 0..60 {
                    to = l.gas * l.diffused(to, gas(x), dt) / p;
                }
                x = to;
            }
            let r = l.radius(x);
            let exact = 2.0 * beta * (l.diffusivity * 4.0).sqrt();
            assert!(
                (r / exact - 1.0).abs() < 0.12,
                "beta {beta}, Ja {ja}: {r:e} against {exact:e}"
            );
        }
    }

    #[test]
    fn a_step_of_the_flow_grows_the_bubbles_as_many_short_ones_do() {
        let mut l = law();
        l.content = 0.002;
        l.nucleus = 4.0 / 3.0 * std::f64::consts::PI * 1.0e-6;
        l.sigma = 0.028;
        let p = 1.0e5;
        let run = |dt: f64, end: f64| {
            let (mut x, mut g) = (l.nucleus, l.nucleus_gas());
            for _ in 0..(end / dt).round() as usize {
                (x, g, _) = l.path(x, g, p, dt, 0.0);
            }
            x
        };
        for end in [0.1_f64, 0.4, 1.0] {
            let (mut x, mut g) = (l.nucleus, l.nucleus_gas());
            let h = 5.0e-6_f64;
            for _ in 0..(end / h).round() as usize {
                let (e, _) = l.growth(x, g, p, h);
                x = (1.0 + x) * (1.0 + e * h) - 1.0;
                g = l.diffused(x, g, h);
            }
            for dt in [0.01, 0.0025] {
                let y = run(dt, end);
                eprintln!("{end} {dt}: {y} against {x}");
                assert!((y / x - 1.0).abs() < 0.02, "{end} s, {dt}: {y} against {x}");
                let rise = (1.0 + y) / (1.0 + x) - 1.0;
                assert!(rise.abs() < 0.005, "{end} s, {dt}: {y} against {x}");
            }
        }
    }

    #[test]
    fn a_whole_step_gives_way_to_the_pressure_as_its_slope_says() {
        let l = law();
        for (x, dt) in [(0.4, 0.01), (1.0e-4, 1.0e-3), (5.0, 0.05)] {
            // (1 % of the pressure: the number of short steps changes with
            // it, which a smaller difference would pick up)
            let (g, p, h) = (1.5e5 * x / l.gas, 1.0e5, 1.0e3);
            let (_, slope) = l.swelling(x, g, p, dt);
            let exact = (l.swelling(x, g, p - h, dt).0 - l.swelling(x, g, p + h, dt).0) / (2.0 * h);
            eprintln!("{x}: {slope:e} {exact:e}");
            assert!(
                (slope / exact - 1.0).abs() < 0.02,
                "{x}: {slope:e} {exact:e}"
            );
        }
    }

    #[test]
    fn the_growth_gives_way_to_the_pressure_as_its_slope_says() {
        let l = law();
        let (x, g) = (0.4, 0.01);
        let p = 1.0e5;
        let (_, slope) = l.growth(x, g, p, 0.01);
        let h = 10.0;
        let (up, down) = (l.growth(x, g, p + h, 0.01).0, l.growth(x, g, p - h, 0.01).0);
        let exact = (down - up) / (2.0 * h);
        assert!((slope / exact - 1.0).abs() < 1e-4, "{slope:e} {exact:e}");
    }
}
