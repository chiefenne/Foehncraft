//! Resins that cure (step 41, stage P7): thermosets, rubber and casting
//! resins set by a chemical reaction, not by cooling. The module carries
//! the degree of cure with the flow, gives its heat to the energy equation
//! and lets the viscosity rise to the gel point.
//!
//! The rate is that of Kamal & Sourour (Polymer Engineering and Science 13
//! (1973) 59):
//!
//! ```text
//! dα/dt = (k₁ + k₂ αᵐ) (1 − α)ⁿ,   k_i = A_i exp(−E_i/(R T))
//! ```
//!
//! with the degree of cure α (0 the fresh resin, 1 fully cured). Without
//! the second rate it is the reaction of order n; with it the reaction
//! speeds itself up (epoxies, unsaturated polyesters). Two exact curves at
//! a constant temperature are what the tests hold it to: order one,
//! α = 1 − exp(−k₁ t), and m = n = 1, the logistic curve
//! α = k₁ (e^{(k₁+k₂) t} − 1)/(k₂ + k₁ e^{(k₁+k₂) t}).
//!
//! Rubber does nothing for a while and then cures (scorch). The time it
//! waits at a temperature is t_i = t₀ exp(E_i/(R T)) (Claxton & Liska,
//! Rubber Age 95 (1964) 237); at a temperature that changes the cure
//! starts when ∫ dt/t_i(T) reaches 1 (Isayev & Deng, Rubber Chemistry and
//! Technology 61 (1988) 340). The integral is a second scalar,
//! `cure_induction`.
//!
//! Both scalars move with the resin as transported scalars (the module
//! puts them into `[scalars]` itself); after each time step every cell
//! cures for the step at its temperature ([`advance`]). The heat a
//! kilogram sets free from α to α + dα is ΔH dα (`heat`, J/kg); the heat
//! of the step enters the energy equation of the next step, so that the
//! heat of a run sums to the cure it made.
//!
//! The viscosity: the law of the phase times (α_g/(α_g − α))^(C₁ + C₂ α)
//! (Castro & Macosko, AIChE Journal 28 (1982) 250) with the gel point α_g
//! (`gel`); from the gel point on the resin has the largest viscosity of
//! its law and does not flow.
//!
//! Not in this stage: the glass transition that stops a cure before it is
//! complete (diffusion control), the specific volume by the degree of
//! cure (cure shrinkage), and several ranks.

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::case::FlowCase;
use crate::simplec::Flow;

/// The name of the transported scalar α, the degree of cure.
pub const SCALAR: &str = "cure";

/// The name of the transported scalar ∫ dt/t_i of a resin with an
/// induction time.
pub const INDUCTION: &str = "cure_induction";

/// The diffusivity (m²/s) of the two scalars: a scalar needs one above 0;
/// this one moves nothing.
const DIFFUSIVITY: f64 = 1.0e-30;

/// The gas constant (J/(mol K)).
const R: f64 = 8.314_462_618;

/// The largest change of α in one substep of a cell.
const SUBSTEP: f64 = 0.02;

/// `[vof.phase.cure]`: the cure of a phase.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct CureSection {
    /// A₁ (1/s) of the rate k₁ = A₁ exp(−E₁/(R T)); default 0 (needs
    /// `autocatalytic_rate` and an `initial` cure above 0 then).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rate: Option<f64>,
    /// E₁ (J/mol); default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub activation_energy: Option<f64>,
    /// A₂ (1/s) of the rate k₂ = A₂ exp(−E₂/(R T)) that grows with the
    /// cure; default none.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub autocatalytic_rate: Option<f64>,
    /// E₂ (J/mol); default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub autocatalytic_energy: Option<f64>,
    /// m, the exponent of α in k₂ αᵐ (default 1).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exponent_m: Option<f64>,
    /// n, the exponent of 1 − α (default 1).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exponent_n: Option<f64>,
    /// t₀ (s) of the induction time t_i = t₀ exp(E_i/(R T)); default none
    /// (the cure starts at once).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub induction_time: Option<f64>,
    /// E_i (J/mol) of the induction time; default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub induction_energy: Option<f64>,
    /// The heat ΔH (J/kg) of the whole cure; default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub heat: Option<f64>,
    /// The gel point α_g of the viscosity factor
    /// (α_g/(α_g − α))^(C₁ + C₂ α); default none (the viscosity does not
    /// follow the cure).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gel: Option<f64>,
    /// C₁ of the viscosity factor; needed with `gel`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub viscosity_c1: Option<f64>,
    /// C₂ of the viscosity factor (default 0).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub viscosity_c2: Option<f64>,
    /// The degree of cure at the start and at the inlets (default 0).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub initial: Option<f64>,
    /// Where the numbers come from (a paper, a data sheet); free text.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// The checked law of a `[vof.phase.cure]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Law {
    /// A₁, E₁.
    first: [f64; 2],
    /// A₂, E₂.
    second: [f64; 2],
    m: f64,
    n: f64,
    /// t₀, E_i of the induction time.
    induction: Option<[f64; 2]>,
    heat: f64,
    /// α_g, C₁, C₂.
    viscosity: Option<[f64; 3]>,
    initial: f64,
}

impl Law {
    /// The law of a table of the phase `name`, or what is wrong with it.
    pub fn new(s: &CureSection, name: &str) -> Result<Self> {
        let at = format!("[[vof.phase]] `{name}` cure:");
        let whole = |x: Option<f64>| x.unwrap_or(0.0);
        let first = [whole(s.rate), whole(s.activation_energy)];
        let second = [whole(s.autocatalytic_rate), whole(s.autocatalytic_energy)];
        crate::need!(
            first
                .iter()
                .chain(&second)
                .all(|v| v.is_finite() && *v >= 0.0),
            CURE,
            "{at} `rate`, `activation_energy`, `autocatalytic_rate` and `autocatalytic_energy` \
             are not below 0"
        );
        crate::need!(
            first[0] > 0.0 || second[0] > 0.0,
            CURE,
            "{at} needs a `rate` (1/s) or an `autocatalytic_rate` (1/s) above 0"
        );
        crate::need!(
            s.autocatalytic_rate.is_some()
                || (s.autocatalytic_energy.is_none() && s.exponent_m.is_none()),
            CURE,
            "{at} `autocatalytic_energy` and `exponent_m` belong to an `autocatalytic_rate`"
        );
        let m = s.exponent_m.unwrap_or(1.0);
        let n = s.exponent_n.unwrap_or(1.0);
        crate::need!(
            m.is_finite() && m > 0.0 && n.is_finite() && n > 0.0,
            CURE,
            "{at} needs `exponent_m` > 0 and `exponent_n` > 0"
        );
        let initial = whole(s.initial);
        crate::need!(
            (0.0..1.0).contains(&initial),
            CURE,
            "{at} initial = {initial}: the degree of cure at the start is from 0 to below 1"
        );
        crate::need!(
            first[0] > 0.0 || initial > 0.0,
            CURE,
            "{at} without a `rate` the cure never starts from `initial` = 0"
        );
        crate::need!(
            s.induction_time.is_some() || s.induction_energy.is_none(),
            CURE,
            "{at} `induction_energy` belongs to an `induction_time`"
        );
        let induction = match s.induction_time {
            None => None,
            Some(t0) => {
                let e = whole(s.induction_energy);
                crate::need!(
                    t0.is_finite() && t0 > 0.0 && e.is_finite() && e >= 0.0,
                    CURE,
                    "{at} needs `induction_time` > 0 (s) and `induction_energy` ≥ 0 (J/mol)"
                );
                Some([t0, e])
            }
        };
        let heat = whole(s.heat);
        crate::need!(
            heat.is_finite() && heat >= 0.0,
            CURE,
            "{at} needs `heat` ≥ 0"
        );
        crate::need!(
            s.gel.is_some() == s.viscosity_c1.is_some()
                && (s.gel.is_some() || s.viscosity_c2.is_none()),
            CURE,
            "{at} `gel` and `viscosity_c1` come together (`viscosity_c2` with them)"
        );
        let viscosity = match (s.gel, s.viscosity_c1) {
            (Some(g), Some(c1)) => {
                let c2 = whole(s.viscosity_c2);
                crate::need!(
                    g > 0.0
                        && g <= 1.0
                        && c1.is_finite()
                        && c1 >= 0.0
                        && c2.is_finite()
                        && c2 >= 0.0,
                    CURE,
                    "{at} needs a `gel` point above 0 up to 1, `viscosity_c1` ≥ 0 and \
                     `viscosity_c2` ≥ 0"
                );
                crate::need!(
                    initial < g,
                    CURE,
                    "{at} initial = {initial} is not below the `gel` point {g}: the resin \
                     would not flow at all"
                );
                Some([g, c1, c2])
            }
            _ => None,
        };
        Ok(Self {
            first,
            second,
            m,
            n,
            induction,
            heat,
            viscosity,
            initial,
        })
    }

    /// k₁ and k₂ (1/s) at the temperature `t` (K).
    pub fn rates(&self, t: f64) -> [f64; 2] {
        let k = |[a, e]: [f64; 2]| {
            if a > 0.0 && t > 0.0 {
                a * (-e / (R * t)).exp()
            } else {
                0.0
            }
        };
        [k(self.first), k(self.second)]
    }

    /// dα/dt (1/s) at the degree of cure `alpha` and the temperature `t`
    /// (K), once the induction time is over.
    pub fn rate(&self, alpha: f64, t: f64) -> f64 {
        let a = alpha.clamp(0.0, 1.0);
        let [k1, k2] = self.rates(t);
        let grown = if k2 > 0.0 && a > 0.0 {
            k2 * a.powf(self.m)
        } else {
            0.0
        };
        (k1 + grown) * (1.0 - a).powf(self.n)
    }

    /// The induction time (s) at the temperature `t` (K); 0 without one.
    pub fn induction_time(&self, t: f64) -> f64 {
        match self.induction {
            Some([t0, e]) if t > 0.0 => t0 * (e / (R * t)).exp(),
            Some(_) => f64::INFINITY,
            None => 0.0,
        }
    }

    /// Whether the resin waits before it cures (a second scalar).
    pub fn waits(&self) -> bool {
        self.induction.is_some()
    }

    /// The heat ΔH (J/kg) of the whole cure.
    pub fn heat(&self) -> f64 {
        self.heat
    }

    /// The degree of cure at the start and at the inlets.
    pub fn initial(&self) -> f64 {
        self.initial
    }

    /// The gel point, if the viscosity follows the cure.
    pub fn gel(&self) -> Option<f64> {
        self.viscosity.map(|v| v[0])
    }

    /// The degree of cure and the induction integral after the time `dt`
    /// (s) at the temperature `t` (K), from `alpha` and `waited`.
    pub fn after(&self, alpha: f64, waited: f64, t: f64, dt: f64) -> (f64, f64) {
        if dt <= 0.0 || dt.is_nan() {
            return (alpha, waited);
        }
        let mut left = dt;
        let mut waited = waited;
        if self.waits() && waited < 1.0 {
            let ti = self.induction_time(t);
            let need = (1.0 - waited) * ti;
            if need >= left {
                return (alpha, waited + left / ti);
            }
            waited = 1.0;
            left -= need;
        }
        let mut a = alpha.clamp(0.0, 1.0);
        // the rate is largest where α^m (1 − α)^n is: a bound from the
        // rate at the start and the two constants
        let [k1, k2] = self.rates(t);
        let bound = (k1 + k2).max(self.rate(a, t));
        let steps = ((left * bound / SUBSTEP).ceil()).clamp(1.0, 100_000.0) as usize;
        let h = left / steps as f64;
        for _ in 0..steps {
            let f = |x: f64| self.rate(x, t);
            let s1 = f(a);
            let s2 = f(a + 0.5 * h * s1);
            let s3 = f(a + 0.5 * h * s2);
            let s4 = f(a + h * s3);
            a = (a + h * (s1 + 2.0 * s2 + 2.0 * s3 + s4) / 6.0).clamp(0.0, 1.0);
        }
        (a, waited)
    }

    /// The factor of the viscosity at the degree of cure `alpha`.
    pub fn viscosity_factor(&self, alpha: f64) -> f64 {
        match self.viscosity {
            Some([g, c1, c2]) if alpha > 0.0 => {
                if alpha >= g {
                    GELLED
                } else {
                    (g / (g - alpha)).powf(c1 + c2 * alpha).min(GELLED)
                }
            }
            _ => 1.0,
        }
    }
}

/// The viscosity factor of a resin past its gel point: the cap of the
/// law's viscosity takes over.
const GELLED: f64 = 1.0e30;

/// The phase of `[vof]` that cures and its law, `None` without one, or
/// what the case lacks for it (CUR001, CUR002).
pub fn phase(case: &FlowCase) -> Result<Option<(usize, Law)>> {
    let v = &case.vof;
    let with: Vec<usize> = (0..v.phase.len())
        .filter(|&i| v.phase[i].cure.is_some())
        .collect();
    let Some(&i) = with.first() else {
        return Ok(None);
    };
    crate::need!(
        with.len() == 1,
        CURE_UNSUPPORTED,
        "[vof] both phases have a `cure` table: one phase can cure"
    );
    let p = &v.phase[i];
    let Some(table) = p.cure.as_ref() else {
        return Ok(None);
    };
    let law = Law::new(table, &p.name)?;
    crate::need!(
        case.energy.is_some(),
        CURE_UNSUPPORTED,
        "[[vof.phase]] `{}` cure: the rate follows the temperature, which needs `[energy]`",
        p.name
    );
    crate::need!(
        case.time.is_some(),
        CURE_UNSUPPORTED,
        "[[vof.phase]] `{}` cure: a cure takes its time, which needs `[time]`",
        p.name
    );
    crate::need!(
        law.viscosity.is_none() || p.rheology.is_some(),
        CURE_UNSUPPORTED,
        "[[vof.phase]] `{}` cure: a `gel` point needs the `rheology` table of the phase whose \
         viscosity it raises",
        p.name
    );
    crate::need!(
        p.crystallisation.is_none() && case.vof.phase_change.is_none(),
        CURE_UNSUPPORTED,
        "[[vof.phase]] `{}` cure does not work yet with: a `crystallisation` table of the same \
         phase, [vof.phase_change]",
        p.name
    );
    Ok(Some((i, law)))
}

/// Puts the scalars of a phase that cures into `[scalars]`: no diffusion
/// to speak of, the start value at the start and at the inlets. A table
/// with a mistake is left to [`phase`], which the check of the case calls.
pub(crate) fn declare(case: &mut FlowCase) {
    if case.energy.is_none() {
        return;
    }
    let Some(law) = (case.vof.phase.iter()).find_map(|p| Law::new(p.cure.as_ref()?, &p.name).ok())
    else {
        return;
    };
    use crate::bc::BoundaryCondition as B;
    let inlets: Vec<String> = (case.boundary.iter())
        .filter(|(_, b)| {
            matches!(
                b,
                B::VelocityInlet { .. }
                    | B::MassFlowInlet { .. }
                    | B::StaticPressureInlet { .. }
                    | B::TotalPressureInlet { .. }
            )
        })
        .map(|(n, _)| n.clone())
        .collect();
    let mut scalars = vec![(SCALAR, law.initial)];
    if law.waits() {
        scalars.push((INDUCTION, 0.0));
    }
    for (name, value) in scalars {
        let text = format!("diffusivity = {DIFFUSIVITY:e}\ninitial = {value:e}\n");
        if let Ok(s) = toml::from_str::<crate::scalar::ScalarSection>(&text) {
            case.scalars.insert(name.into(), s);
        }
        for inlet in &inlets {
            let table = case.boundary_scalar.entry(inlet.clone()).or_default();
            // (an inlet with a cure of its own keeps it)
            table
                .entry(name.into())
                .or_insert_with(|| crate::scalar::ScalarBoundary {
                    value: Some(crate::expr::Scalar::Number(value)),
                    ..Default::default()
                });
        }
    }
}

/// The cure of a run.
pub struct Cure {
    law: Law,
    phase: usize,
    /// The density of the phase (kg/m³).
    rho: f64,
    /// The degree of cure per cell after the last step (empty before the
    /// first).
    alpha: Vec<f64>,
}

impl Cure {
    /// The factor of the viscosity per cell, if the law has one.
    pub(crate) fn viscosity_factors(&self) -> Option<Vec<f64>> {
        self.law.viscosity?;
        Some(
            (self.alpha.iter())
                .map(|&a| self.law.viscosity_factor(a))
                .collect(),
        )
    }
}

/// Gives `fl` the cure of the case's phase (nothing without one).
pub fn attach(fl: &mut Flow, case: &FlowCase) -> Result<()> {
    let Some((phase, law)) = phase(case)? else {
        return Ok(());
    };
    crate::need!(
        fl.dev.comm().is_none(),
        CURE_UNSUPPORTED,
        "a cure ([vof.phase.cure]) does not work yet with: several ranks"
    );
    fl.cure = Some(Box::new(Cure {
        law,
        phase,
        rho: case.vof.phase[phase].density,
        alpha: Vec::new(),
    }));
    Ok(())
}

/// Lets every cell cure for the time step `dt` (s) that just ended, at
/// its temperature, and hands the heat of that cure to the energy
/// equation of the next step.
pub fn advance(fl: &mut Flow, dt: f64) -> Result<()> {
    let Some(mut c) = fl.cure.take() else {
        return Ok(());
    };
    let out = cured(fl, &mut c, dt);
    fl.cure = Some(c);
    out
}

fn cured(fl: &mut Flow, c: &mut Cure, dt: f64) -> Result<()> {
    if dt <= 0.0 || dt.is_nan() {
        return Ok(());
    }
    let (Some(sc), Some(v)) = (fl.scalars.as_mut(), fl.vof.as_deref()) else {
        return Ok(());
    };
    let dev = fl.dev.as_mut();
    let nc = fl.disc.n_cells;
    let mut alpha = sc.field_cells(dev, SCALAR)?;
    let mut waited = if c.law.waits() {
        sc.field_cells(dev, INDUCTION)?
    } else {
        Vec::new()
    };
    let t = sc.energy_temperature(dev)?;
    let share = |cell: usize| {
        let a = v.alpha_host.get(cell).copied().unwrap_or(0.0);
        if c.phase == 0 { a } else { 1.0 - a }
    };
    let heat = c.law.heat();
    let mut q = vec![0.0; nc];
    for i in 0..nc {
        let s = share(i);
        if s < 0.5 {
            // the other phase does not cure
            alpha[i] = c.law.initial;
            if let Some(w) = waited.get_mut(i) {
                *w = 0.0;
            }
            continue;
        }
        let before = alpha[i].clamp(0.0, 1.0);
        let w = waited.get(i).copied().unwrap_or(1.0);
        let (a, w) = c.law.after(before, w, t[i], dt);
        alpha[i] = a;
        if let Some(x) = waited.get_mut(i) {
            *x = w;
        }
        q[i] = c.rho * s * v.volume[i] * heat * (a - before) / dt;
    }
    sc.set_field_cells(dev, SCALAR, &alpha)?;
    if c.law.waits() {
        sc.set_field_cells(dev, INDUCTION, &waited)?;
    }
    if heat > 0.0 {
        sc.set_energy_extra_heat(Some(q));
    }
    c.alpha = alpha;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn law(text: &str) -> Law {
        let s: CureSection = toml::from_str(text).expect("a table");
        Law::new(&s, "resin").expect("a law")
    }

    fn code(text: &str) -> String {
        let s: CureSection = toml::from_str(text).expect("a table");
        let e = Law::new(&s, "resin").expect_err("a mistake");
        crate::diag::of_error(&e).code.to_string()
    }

    #[test]
    fn a_first_order_cure_follows_its_exponential() {
        // k = 2e5 exp(−60000/(R 450)) 1/s
        let l = law("rate = 2.0e5\nactivation_energy = 6.0e4\n");
        let k = 2.0e5 * (-6.0e4 / (R * 450.0)).exp();
        let (mut a, mut time) = (0.0_f64, 0.0_f64);
        let mut worst = 0.0_f64;
        for _ in 0..400 {
            (a, _) = l.after(a, 1.0, 450.0, 0.5);
            time += 0.5;
            worst = worst.max((a - (1.0 - (-k * time).exp())).abs());
        }
        assert!(a > 0.98, "nearly cured after 200 s: {a}");
        assert!(worst < 1e-9, "distance to 1 − exp(−k t): {worst:e}");
    }

    #[test]
    fn a_cure_that_speeds_itself_up_follows_the_logistic_curve() {
        let l = law("rate = 0.002\nautocatalytic_rate = 0.1\n");
        let (k1, k2) = (0.002, 0.1);
        let (mut a, mut time) = (0.0_f64, 0.0_f64);
        let mut worst = 0.0_f64;
        let mut fastest = (0.0, 0.0);
        for _ in 0..300 {
            let before = a;
            (a, _) = l.after(a, 1.0, 400.0, 0.5);
            time += 0.5;
            let e = ((k1 + k2) * time).exp();
            worst = worst.max((a - k1 * (e - 1.0) / (k2 + k1 * e)).abs());
            if a - before > fastest.1 {
                fastest = (0.5 * (a + before), a - before);
            }
        }
        assert!(worst < 1e-9, "distance to the logistic curve: {worst:e}");
        // the rate (k1 + k2 α)(1 − α) is largest at α = (k2 − k1)/(2 k2)
        assert!(
            (fastest.0 - 0.49).abs() < 0.02,
            "fastest at α = {}",
            fastest.0
        );
    }

    #[test]
    fn a_general_cure_agrees_with_a_fine_integration() {
        let l = law(
            "rate = 1.0e4\nactivation_energy = 5.0e4\nautocatalytic_rate = 3.0e6\n\
             autocatalytic_energy = 6.0e4\nexponent_m = 0.7\nexponent_n = 1.4\n",
        );
        let t = 430.0;
        // steps of the run against a midpoint rule 2000 times finer
        let mut a = 0.0;
        for _ in 0..60 {
            (a, _) = l.after(a, 1.0, t, 1.0);
        }
        let mut fine = 0.0;
        let h = 60.0 / 120_000.0;
        for _ in 0..120_000 {
            let mid = fine + 0.5 * h * l.rate(fine, t);
            fine += h * l.rate(mid, t);
        }
        assert!(a > 0.3 && a < 1.0, "a cure under way: {a}");
        assert!((a - fine).abs() < 1e-6, "{a} against {fine}");
    }

    #[test]
    fn rubber_waits_its_induction_time_and_then_cures() {
        let l = law("rate = 0.05\ninduction_time = 1.0e-6\ninduction_energy = 6.0e4\n");
        let t = 440.0;
        let ti = 1.0e-6 * (6.0e4 / (R * t)).exp();
        assert!((l.induction_time(t) - ti).abs() < 1e-12 * ti);
        let (mut a, mut w, mut time) = (0.0_f64, 0.0_f64, 0.0_f64);
        let dt = ti / 7.3;
        for _ in 0..40 {
            (a, w) = l.after(a, w, t, dt);
            time += dt;
            let exact = if time > ti {
                1.0 - (-0.05 * (time - ti)).exp()
            } else {
                0.0
            };
            assert!((a - exact).abs() < 1e-9, "at {time} s: {a} against {exact}");
        }
        assert!(w == 1.0);
        // a temperature that changes: two halves of two induction times
        let (hot, cold) = (460.0, 420.0);
        let (_, w) = l.after(0.0, 0.0, hot, 0.5 * l.induction_time(hot));
        let (a, w) = l.after(0.0, w, cold, 0.5 * l.induction_time(cold));
        assert!(
            a == 0.0 && (w - 1.0).abs() < 1e-12,
            "the scorch integral: {w}"
        );
    }

    #[test]
    fn the_viscosity_rises_to_the_gel_point() {
        let l = law("rate = 1.0\ngel = 0.6\nviscosity_c1 = 2.0\nviscosity_c2 = 1.0\n");
        assert!(l.viscosity_factor(0.0) == 1.0);
        let at = l.viscosity_factor(0.3);
        assert!((at - 2.0_f64.powf(2.3)).abs() < 1e-12, "{at}");
        assert!(l.viscosity_factor(0.59) > 1.0e4);
        assert!(l.viscosity_factor(0.6) >= 1.0e30 && l.viscosity_factor(0.9) >= 1.0e30);
        let plain = law("rate = 1.0\n");
        assert!(plain.viscosity_factor(0.9) == 1.0 && plain.gel().is_none());
    }

    #[test]
    fn a_cure_table_says_what_is_wrong_with_it() {
        for text in [
            "heat = 1.0e5\n",
            "rate = -1.0\n",
            "autocatalytic_rate = 1.0\n",
            "rate = 1.0\nexponent_m = 2.0\n",
            "rate = 1.0\nexponent_n = 0.0\n",
            "rate = 1.0\ninitial = 1.0\n",
            "rate = 1.0\ninduction_energy = 1.0e4\n",
            "rate = 1.0\ninduction_time = 0.0\n",
            "rate = 1.0\ngel = 0.6\n",
            "rate = 1.0\ngel = 1.2\nviscosity_c1 = 1.0\n",
            "rate = 1.0\ngel = 0.5\nviscosity_c1 = 1.0\ninitial = 0.5\n",
            "rate = 1.0\nheat = -1.0\n",
        ] {
            assert_eq!(code(text), "CUR001", "{text}");
        }
        // a start above 0 lets a purely autocatalytic cure start
        let l = law("autocatalytic_rate = 1.0\ninitial = 0.01\n");
        assert!(l.rate(0.01, 400.0) > 0.0);
    }
}
