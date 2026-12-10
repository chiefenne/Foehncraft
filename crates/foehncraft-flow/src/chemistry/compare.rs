//! Mechanisms compared in 0D (step 35, BFB-2b, D461): reduced or global
//! mechanisms against a detailed reference over a matrix of start states,
//! the check of the gas-phase chain of a reacting furnace.
//!
//! Each start state is a constant-pressure adiabatic reactor
//! ([`super::reactor`]) of a fuel gas and an oxidiser at the start
//! temperature T₀: the oxidiser holds the O₂ mole fraction x_O₂, and its
//! diluent is the share r (the recirculation) of flue gas, the rest N₂.
//! The flue gas is the products of the complete reaction of the fuel with
//! air at φ = 1 (CO₂, H₂O, N₂) unless given. The fuel and the oxidiser
//! meet at the equivalence ratio φ. Every mechanism runs every state; each
//! is judged against the reference by
//!
//! - its **equilibrium temperature** at the start enthalpy over its own
//!   species (a global mechanism without radicals ends hotter than the
//!   detailed one where the products dissociate);
//! - its **CO burnout time** t_b = t₉₅ − t_peak: from the CO peak to the
//!   time t₉₅ from which x_CO − x_CO,eq stays below 5 % of
//!   x_CO,peak − x_CO,eq (each mechanism against its own equilibrium),
//!   interpolated between the output times; none when the CO has not
//!   burnt out at `end_time`. Measured from the peak, it leaves out the
//!   ignition delay, which a global mechanism does not hold (the time of
//!   the CO peak is reported beside it).
//!
//! The ignition delay, the time to half of the temperature rise
//! T_eq − T₀, is reported and not judged.
//!
//! `[compare.check]` gives the bands of the step 35 page: |ΔT_eq| ≤ 20 K,
//! t_b within a factor 1.5 of the reference for T₀ ≥ 1100 K. A study
//! reports the states outside a band; it does not fail on them.
//!
//! ```toml
//! [compare]
//! reference = "gri30"
//! mechanisms = ["jones-lindstedt-oxy", "westbrook-dryer-oxy-h2"]
//! end_time = 5.0
//! fuel = { CO = 0.3, H2 = 0.1, CH4 = 0.1, CO2 = 0.1, H2O = 0.4 }
//! temperatures = [900.0, 1100.0, 1300.0]
//! oxygen = [0.05, 0.21]
//! equivalence_ratios = [0.5, 1.0]
//! recirculation = [0.0, 0.4]
//! [compare.check]
//! equilibrium_temperature = 20.0
//! burnout_factor = 1.5
//! burnout_min_temperature = 1100.0
//! ```

use super::mechanism::bad;
use super::reactor::{self, IntegratorSection, ReactorCase, ReactorSection, Spacing};
use anyhow::Result;
use rayon::prelude::*;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

fn default_pressure() -> f64 {
    101_325.0
}
fn default_recirculation() -> Vec<f64> {
    vec![0.0]
}
fn default_samples() -> usize {
    400
}

/// `[compare.check]`: the bands.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareCheck {
    /// The largest |T_eq − T_eq,ref| (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub equilibrium_temperature: Option<f64>,
    /// The largest factor between the CO burnout times (≥ 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub burnout_factor: Option<f64>,
    /// The burnout band holds from this start temperature on (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub burnout_min_temperature: Option<f64>,
}

/// `[compare]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareSection {
    /// The reference mechanism (built-in name or YAML file).
    pub reference: String,
    /// The mechanisms compared with it.
    pub mechanisms: Vec<String>,
    /// Pressure (Pa).
    #[serde(default = "default_pressure")]
    pub pressure: f64,
    /// The time each reactor runs (s).
    pub end_time: f64,
    /// The fuel gas (mole fractions; species of every mechanism).
    pub fuel: BTreeMap<String, f64>,
    /// Start temperatures (K).
    pub temperatures: Vec<f64>,
    /// O₂ mole fractions of the oxidiser.
    pub oxygen: Vec<f64>,
    /// Equivalence ratios.
    pub equivalence_ratios: Vec<f64>,
    /// Shares of the oxidiser's diluent that are flue gas (0 … 1);
    /// default `[0.0]`.
    #[serde(default = "default_recirculation")]
    pub recirculation: Vec<f64>,
    /// The flue gas (mole fractions); default the products of the fuel
    /// with air at φ = 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flue_gas: Option<BTreeMap<String, f64>>,
    /// Output times of each reactor, evenly in log t from end_time/10⁶.
    #[serde(default = "default_samples")]
    pub samples: usize,
    /// The integrator.
    #[serde(default)]
    pub integrator: IntegratorSection,
    /// The bands.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub check: Option<CompareCheck>,
}

/// A comparison case file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareCase {
    /// The comparison.
    pub compare: CompareSection,
}

/// Reads a comparison case file and its folder.
pub fn read(path: &std::path::Path) -> Result<(CompareCase, Option<std::path::PathBuf>)> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| bad("compare", format!("{}: {e}", path.display())))?;
    let c: CompareCase = toml::from_str(&text)
        .map_err(|e| bad("compare", format!("{}: {}", path.display(), e.message())))?;
    Ok((c, path.parent().map(std::path::Path::to_path_buf)))
}

/// One mechanism at one start state.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Run {
    /// The mechanism.
    pub mechanism: String,
    /// Equilibrium temperature at the start enthalpy (K).
    pub equilibrium_temperature: f64,
    /// Temperature at `end_time` (K).
    pub end_temperature: f64,
    /// The time of the CO peak (s).
    pub co_peak_time: Option<f64>,
    /// The CO burnout time t₉₅ − t_peak (s), if the CO burnt out.
    pub burnout_time: Option<f64>,
    /// The ignition delay (s): the time at which the temperature has
    /// risen by half of T_eq − T₀ (the largest dT/dt of the reactor is
    /// misled by a little H₂ that a global mechanism burns at once).
    pub ignition_delay: Option<f64>,
    /// T_eq − T_eq,ref (K); 0 for the reference.
    pub equilibrium_difference: f64,
    /// t_b/t_b,ref, if both burnt out.
    pub burnout_ratio: Option<f64>,
    /// The integrator failed (the message).
    pub error: Option<String>,
}

/// One start state.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct State {
    /// Start temperature (K).
    pub temperature: f64,
    /// O₂ of the oxidiser.
    pub oxygen: f64,
    /// Equivalence ratio.
    pub equivalence_ratio: f64,
    /// Recirculation.
    pub recirculation: f64,
    /// The reference first, then the mechanisms.
    pub runs: Vec<Run>,
}

/// Per mechanism: how it did.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Summary {
    /// The mechanism.
    pub mechanism: String,
    /// The largest |T_eq − T_eq,ref| (K).
    pub largest_equilibrium_difference: f64,
    /// States outside the equilibrium band.
    pub equilibrium_outside: usize,
    /// States judged for burnout (T₀ in range, the reference burnt out).
    pub burnout_judged: usize,
    /// Of those, within the factor.
    pub burnout_within: usize,
    /// The smallest and largest t₉₅/t₉₅,ref of the judged states.
    pub burnout_ratio_range: Option<[f64; 2]>,
    /// Runs that failed.
    pub errors: usize,
}

/// The result of a comparison.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct CompareResult {
    /// The reference.
    pub reference: String,
    /// The start states.
    pub states: Vec<State>,
    /// Per compared mechanism.
    pub summary: Vec<Summary>,
    /// One line per state and mechanism outside a band.
    pub outside: Vec<String>,
    /// The flue gas of the recirculation (mole fractions).
    pub flue_gas: BTreeMap<String, f64>,
    /// Wall time (s).
    pub seconds: f64,
}

/// The time of the CO peak and the CO burnout time (from the peak) of a
/// reactor result.
fn burnout(r: &reactor::ReactorResult) -> (Option<f64>, Option<f64>) {
    let Some(k) = r.species.iter().position(|s| s == "CO") else {
        return (None, None);
    };
    let x: Vec<f64> = r.mole_fractions.iter().map(|v| v[k]).collect();
    let eq = r.equilibrium.mole_fractions[k];
    let (ipk, peak) = x.iter().enumerate().fold(
        (0, f64::MIN),
        |b, (i, v)| if *v > b.1 { (i, *v) } else { b },
    );
    let t_peak = r.time.get(ipk).copied();
    let span = peak - eq;
    if !(span > 1e-9) {
        return (t_peak, None);
    }
    let lim = eq + 0.05 * span;
    // the last sample above the limit; burnt out when it is not the last
    let Some(last_above) = (ipk..x.len()).rev().find(|&i| x[i] > lim) else {
        return (t_peak, None);
    };
    if last_above + 1 >= x.len() {
        return (t_peak, None);
    }
    let (i, j) = (last_above, last_above + 1);
    let f = (x[i] - lim) / (x[i] - x[j]);
    let t95 = r.time[i] + f * (r.time[j] - r.time[i]);
    (t_peak, t_peak.map(|tp| t95 - tp))
}

/// The time at which the temperature has risen by half of T_eq − T₀,
/// interpolated between the output times; none below a rise of 50 K.
fn half_rise(r: &reactor::ReactorResult) -> Option<f64> {
    let t0 = *r.temperature.first()?;
    let rise = r.equilibrium.temperature - t0;
    if !(rise > 50.0) {
        return None;
    }
    let lim = t0 + 0.5 * rise;
    let j = r.temperature.iter().position(|&t| t >= lim)?;
    if j == 0 {
        return Some(r.time[0]);
    }
    let (a, b) = (r.temperature[j - 1], r.temperature[j]);
    let f = (lim - a) / (b - a);
    Some(r.time[j - 1] + f * (r.time[j] - r.time[j - 1]))
}

/// The products of the complete reaction of `fuel` with air at φ = 1.
fn flue_gas_of(fuel: &BTreeMap<String, f64>) -> Result<BTreeMap<String, f64>> {
    let db = crate::species::database();
    let (mut c, mut h, mut o, mut n) = (0.0, 0.0, 0.0, 0.0);
    for (s, x) in fuel {
        let r = db.get(s).ok_or_else(|| {
            bad(
                "compare.fuel",
                format!("`{s}` is not in the species data: give `flue_gas`"),
            )
        })?;
        let a = |e: &str| r.composition.get(e).copied().unwrap_or(0.0);
        c += x * a("C");
        h += x * a("H");
        o += x * a("O");
        n += x * a("N");
    }
    let o2 = c + h / 4.0 - o / 2.0;
    if !(o2 > 0.0) {
        return Err(bad("compare.fuel", "the fuel needs no oxygen"));
    }
    let n2 = n / 2.0 + o2 * 0.79 / 0.21;
    let tot = c + h / 2.0 + n2;
    let mut g = BTreeMap::new();
    for (s, v) in [("CO2", c), ("H2O", h / 2.0), ("N2", n2)] {
        if v > 0.0 {
            g.insert(s.to_string(), v / tot);
        }
    }
    Ok(g)
}

/// Runs a comparison; `base` is the folder of relative mechanism files.
pub fn run(case: &CompareCase, base: Option<&std::path::Path>) -> Result<CompareResult> {
    let c = &case.compare;
    let started = std::time::Instant::now();
    if c.mechanisms.is_empty() {
        return Err(bad("compare.mechanisms", "name at least one mechanism"));
    }
    let lists = [
        ("compare.temperatures", &c.temperatures),
        ("compare.oxygen", &c.oxygen),
        ("compare.equivalence_ratios", &c.equivalence_ratios),
        ("compare.recirculation", &c.recirculation),
    ];
    for (k, l) in lists {
        if l.is_empty() || l.iter().any(|v| !v.is_finite()) {
            return Err(bad(k, "give at least one finite value"));
        }
    }
    if c.oxygen.iter().any(|o| !(*o > 0.0 && *o <= 1.0)) {
        return Err(bad("compare.oxygen", "O2 fractions must lie in (0, 1]"));
    }
    if c.recirculation.iter().any(|r| !(*r >= 0.0 && *r <= 1.0)) {
        return Err(bad("compare.recirculation", "shares must lie in [0, 1]"));
    }
    let flue = match &c.flue_gas {
        Some(g) => g.clone(),
        None => flue_gas_of(&c.fuel)?,
    };
    // the start states, in the order of the lists
    let mut states = Vec::new();
    for &t in &c.temperatures {
        for &o in &c.oxygen {
            for &phi in &c.equivalence_ratios {
                for &r in &c.recirculation {
                    states.push((t, o, phi, r));
                }
            }
        }
    }
    let mut mechs = vec![c.reference.clone()];
    mechs.extend(c.mechanisms.iter().cloned());
    let oxidiser = |o: f64, r: f64| {
        let mut x: BTreeMap<String, f64> = BTreeMap::new();
        *x.entry("O2".into()).or_default() += o;
        *x.entry("N2".into()).or_default() += (1.0 - o) * (1.0 - r);
        for (s, v) in &flue {
            *x.entry(s.clone()).or_default() += (1.0 - o) * r * v;
        }
        x.retain(|_, v| *v > 0.0);
        x
    };
    let section = |m: &str, (t, o, phi, r): (f64, f64, f64, f64)| ReactorSection {
        mechanism: m.to_string(),
        pressure: c.pressure,
        temperature: t,
        end_time: c.end_time,
        mole_fractions: None,
        mass_fractions: None,
        equivalence_ratio: Some(phi),
        fuel: Some(c.fuel.clone()),
        oxidiser: Some(oxidiser(o, r)),
        samples: c.samples,
        spacing: Spacing::Log,
        integrator: c.integrator,
        check: None,
    };
    // check every mechanism once on the first state (bad names, species)
    for m in &mechs {
        reactor::prepare(
            &ReactorCase {
                reactor: section(m, states[0]),
            },
            base,
        )?;
    }
    let jobs: Vec<(usize, usize)> = (0..states.len())
        .flat_map(|i| (0..mechs.len()).map(move |j| (i, j)))
        .collect();
    let results: Vec<std::result::Result<reactor::ReactorResult, String>> = jobs
        .par_iter()
        .map(|&(i, j)| {
            reactor::run(
                &ReactorCase {
                    reactor: section(&mechs[j], states[i]),
                },
                base,
            )
            .map_err(|e| e.to_string())
        })
        .collect();
    let check = c.check.clone().unwrap_or_default();
    let mut out_states = Vec::new();
    let mut outside = Vec::new();
    let nm = mechs.len();
    let mut summary: Vec<Summary> = c
        .mechanisms
        .iter()
        .map(|m| Summary {
            mechanism: m.clone(),
            largest_equilibrium_difference: 0.0,
            equilibrium_outside: 0,
            burnout_judged: 0,
            burnout_within: 0,
            burnout_ratio_range: None,
            errors: 0,
        })
        .collect();
    for (i, &(t, o, phi, r)) in states.iter().enumerate() {
        let res = &results[i * nm..(i + 1) * nm];
        let reference = res[0].as_ref().ok();
        let ref_teq = reference.map(|r| r.equilibrium.temperature);
        let ref_t95 = reference.and_then(|x| burnout(x).1);
        let label = format!("T0 {t} K, O2 {o}, phi {phi}, recirculation {r}");
        let mut runs = Vec::new();
        for (j, rr) in res.iter().enumerate() {
            let run = match rr {
                Ok(x) => {
                    let teq = x.equilibrium.temperature;
                    let (t_peak, t95) = burnout(x);
                    Run {
                        mechanism: mechs[j].clone(),
                        equilibrium_temperature: teq,
                        end_temperature: *x.temperature.last().unwrap_or(&t),
                        co_peak_time: t_peak,
                        burnout_time: t95,
                        ignition_delay: half_rise(x),
                        equilibrium_difference: ref_teq.map_or(f64::NAN, |rt| teq - rt),
                        burnout_ratio: match (t95, ref_t95) {
                            (Some(a), Some(b)) if b > 0.0 => Some(a / b),
                            _ => None,
                        },
                        error: None,
                    }
                }
                Err(e) => Run {
                    mechanism: mechs[j].clone(),
                    equilibrium_temperature: f64::NAN,
                    end_temperature: f64::NAN,
                    co_peak_time: None,
                    burnout_time: None,
                    ignition_delay: None,
                    equilibrium_difference: f64::NAN,
                    burnout_ratio: None,
                    error: Some(e.clone()),
                },
            };
            if j == 0 {
                if let Some(e) = &run.error {
                    outside.push(format!("{label}: the reference failed: {e}"));
                }
                runs.push(run);
                continue;
            }
            let s = &mut summary[j - 1];
            if let Some(e) = &run.error {
                s.errors += 1;
                outside.push(format!("{label}: {} failed: {e}", run.mechanism));
                runs.push(run);
                continue;
            }
            let d = run.equilibrium_difference;
            if d.is_finite() {
                s.largest_equilibrium_difference = s.largest_equilibrium_difference.max(d.abs());
                if let Some(b) = check.equilibrium_temperature
                    && d.abs() > b
                {
                    s.equilibrium_outside += 1;
                    outside.push(format!(
                        "{label}: {} T_eq {:.1} K off the reference ({b} K band)",
                        run.mechanism, d
                    ));
                }
            }
            let judged = check.burnout_factor.is_some()
                && t >= check.burnout_min_temperature.unwrap_or(0.0)
                && ref_t95.is_some();
            if let (true, Some(f)) = (judged, check.burnout_factor) {
                s.burnout_judged += 1;
                match run.burnout_ratio {
                    Some(q) => {
                        let rg = s.burnout_ratio_range.get_or_insert([q, q]);
                        rg[0] = rg[0].min(q);
                        rg[1] = rg[1].max(q);
                        if q <= f && q >= 1.0 / f {
                            s.burnout_within += 1;
                        } else {
                            outside.push(format!(
                                "{label}: {} CO burnout time {q:.3} times the reference \
                                 (factor {f} band)",
                                run.mechanism
                            ));
                        }
                    }
                    None => outside.push(format!(
                        "{label}: {} CO not burnt out within {} s (the reference: {:.3e} s)",
                        run.mechanism,
                        c.end_time,
                        ref_t95.unwrap_or(f64::NAN)
                    )),
                }
            }
            runs.push(run);
        }
        out_states.push(State {
            temperature: t,
            oxygen: o,
            equivalence_ratio: phi,
            recirculation: r,
            runs,
        });
    }
    Ok(CompareResult {
        reference: c.reference.clone(),
        states: out_states,
        summary,
        outside,
        flue_gas: flue,
        seconds: started.elapsed().as_secs_f64(),
    })
}

/// The CSV text of a comparison: one row per state and mechanism.
pub fn csv(r: &CompareResult) -> String {
    let mut s = String::from(
        "temperature,oxygen,equivalence_ratio,recirculation,mechanism,equilibrium_temperature,\
         end_temperature,co_peak_time,burnout_time,ignition_delay,equilibrium_difference,\
         burnout_ratio\n",
    );
    let opt = |v: Option<f64>| v.map_or(String::new(), |v| format!("{v:.6e}"));
    for st in &r.states {
        for run in &st.runs {
            s.push_str(&format!(
                "{},{},{},{},{},{:.4},{:.4},{},{},{},{:.4},{}\n",
                st.temperature,
                st.oxygen,
                st.equivalence_ratio,
                st.recirculation,
                run.mechanism,
                run.equilibrium_temperature,
                run.end_temperature,
                opt(run.co_peak_time),
                opt(run.burnout_time),
                opt(run.ignition_delay),
                run.equilibrium_difference,
                opt(run.burnout_ratio),
            ));
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_mechanism_against_itself_is_exact_and_the_flue_gas_closes() {
        let c: CompareCase = toml::from_str(
            r#"
            [compare]
            reference = "jones-lindstedt-4"
            mechanisms = ["jones-lindstedt-4"]
            end_time = 1.0
            fuel = { CO = 0.4, H2 = 0.1, CH4 = 0.1, CO2 = 0.1, H2O = 0.3 }
            temperatures = [1200.0]
            oxygen = [0.05, 0.21]
            equivalence_ratios = [0.8]
            recirculation = [0.0, 0.4]
            samples = 200
            [compare.check]
            equilibrium_temperature = 20.0
            burnout_factor = 1.5
            burnout_min_temperature = 1100.0
            "#,
        )
        .unwrap();
        let r = run(&c, None).unwrap();
        assert_eq!(r.states.len(), 4);
        for s in &r.states {
            let m = &s.runs[1];
            assert_eq!(m.equilibrium_difference, 0.0);
            assert_eq!(m.burnout_ratio, Some(1.0), "{s:?}");
        }
        assert_eq!(r.summary[0].burnout_judged, 4);
        assert_eq!(r.summary[0].burnout_within, 4);
        assert!(r.outside.is_empty(), "{:?}", r.outside);
        // the flue gas: CO2 0.6 and H2O 0.6 per mole of fuel (C 0.6, H 1.2),
        // with the N2 of the air for O2 = C + H/4 − O/2 = 0.6 + 0.3 − 0.45
        let n2 = 0.45 * 0.79 / 0.21;
        let tot = 0.6 + 0.6 + n2;
        assert!((r.flue_gas["CO2"] - 0.6 / tot).abs() < 1e-12);
        assert!((r.flue_gas["H2O"] - 0.6 / tot).abs() < 1e-12);
        // the diluted, recirculated state burns out later than the one
        // with air
        let t = |o: f64, rc: f64| {
            r.states
                .iter()
                .find(|s| s.oxygen == o && s.recirculation == rc)
                .and_then(|s| s.runs[0].burnout_time)
                .unwrap()
        };
        assert!(t(0.05, 0.0) > t(0.21, 0.0));
        assert!(!csv(&r).is_empty());
    }
}
