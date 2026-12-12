//! `fuel.*`: solid fuels (step 35): the gas surrogate of a fuel and the
//! gas stream at the surface of a fluidized bed (BFB-2a, D464), and one
//! converting fuel particle on the shared kernel (BFB-5, D462), and the
//! reduced bed at a preset temperature (BFB-6a, D463).

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_flow::diag;
use foehncraft_flow::fuel::bed as fb;
use foehncraft_flow::fuel::particle as fp;
use foehncraft_flow::fuel::surrogate as fs;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Input of `fuel.surrogate`, the options of `foehn fuel surrogate`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SurrogateInput {
    /// A surrogate case file (TOML with `[fuel]` and optionally `[bed]`).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the `[fuel]` table inline.
    #[serde(default)]
    pub fuel: Option<fs::FuelSection>,
    /// And the `[bed]` table inline.
    #[serde(default)]
    pub bed: Option<fs::BedSection>,
    /// Write the TOML fragment of the bed inlet to this file.
    #[serde(default)]
    pub toml: Option<PathBuf>,
}

/// `fuel.surrogate`.
pub struct Surrogate;

impl Tool for Surrogate {
    const ID: &'static str = "fuel.surrogate";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Write a solid fuel as an equivalent gas over the species of a mechanism, closing its elements and heating value (step 35, BFB-2a), with measured and assumed inputs kept apart; with [bed], the gas stream at the surface of a fluidized bed at its preset temperature and the heat the bed must give off.";
    const CATEGORY: Category = Category::Fuel;
    const ACTION: Action = Action::WriteFiles;
    type Input = SurrogateInput;
    type Output = fs::Surrogate;

    fn effects(a: &SurrogateInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: a.toml.iter().cloned().collect(),
            ..Default::default()
        })
    }

    fn call(a: SurrogateInput, ctx: &mut Ctx<'_>) -> Result<fs::Surrogate> {
        let (case, base) = match (&a.case, &a.fuel) {
            (Some(p), None) => {
                ctx.roots.check_read(p, "the surrogate case file")?;
                let (mut c, base) = fs::read(p)?;
                if a.bed.is_some() {
                    c.bed = a.bed.clone();
                }
                (c, base)
            }
            (None, Some(f)) => (
                fs::SurrogateCase {
                    fuel: f.clone(),
                    bed: a.bed.clone(),
                },
                None,
            ),
            _ => {
                return Err(diag::err(
                    diag::Diagnostic::new(diag::FUEL, "give one of `case` and `fuel`").key("fuel"),
                ));
            }
        };
        if let Some(p) = &a.toml {
            ctx.roots.check_write(p)?;
        }
        let s = fs::compute(&case, base.as_deref())?;
        ctx.line(&format!("fuel surrogate: {} over {}", s.name, s.mechanism));
        let hv = &s.heating_value;
        ctx.line(&format!(
            "  as received: moisture {:.2} %, ash {:.2} %, volatiles {:.2} %, char {:.2} %",
            100.0 * s.as_received.moisture,
            100.0 * s.ash,
            100.0 * s.as_received.volatile_matter,
            100.0 * s.char
        ));
        ctx.line(&format!(
            "  LHV as received {:.4} MJ/kg: volatiles {:.4}, char {:.4}, sulphur {:.4}, \
             moisture {:.4}; recovered within {:.2e}",
            hv.measured_lower / 1e6,
            hv.volatiles / 1e6,
            hv.char / 1e6,
            hv.sulphur / 1e6,
            hv.moisture / 1e6,
            hv.relative_difference
        ));
        let vol: Vec<String> = s
            .volatiles
            .iter()
            .map(|v| format!("{} {:.4}", v.species, v.mass))
            .collect();
        ctx.line(&format!("  volatiles (kg/kg fuel): {}", vol.join(", ")));
        ctx.line(&format!(
            "  elements closed within {:.2e}",
            s.largest_element_difference
        ));
        for v in s.assumed.iter() {
            ctx.line(&format!(
                "  assumed {} = {}{}",
                v.key,
                v.value,
                if v.default { " (default)" } else { "" }
            ));
        }
        if let Some(b) = &s.bed {
            ctx.line(&format!(
                "  bed stream: {:.4} kg/s at {:.2} K, bed air ratio {:.3}; heat from the bed \
                 {:.4} MW ({:.1} % of {:.4} MW fuel input)",
                b.mass_flow,
                b.temperature,
                b.bed_air_ratio,
                b.heat_from_bed / 1e6,
                100.0 * b.heat_from_bed_share,
                b.fuel_heat_input / 1e6
            ));
        }
        for n in &s.notes {
            ctx.line(&format!("  note: {n}"));
        }
        if let (Some(p), Some(t)) = (&a.toml, &s.boundary_toml) {
            if let Some(d) = p.parent().filter(|d| !d.as_os_str().is_empty()) {
                std::fs::create_dir_all(d).map_err(|e| anyhow::anyhow!("{}: {e}", d.display()))?;
            }
            std::fs::write(p, t).map_err(|e| anyhow::anyhow!("{}: {e}", p.display()))?;
            ctx.line(&format!("wrote {}", p.display()));
        }
        Ok(s)
    }
}

/// Input of `fuel.particle`, the options of `foehn fuel particle`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ParticleInput {
    /// A particle case file (TOML with `[fuel]`, `[particle]`, `[gas]`,
    /// `[run]`).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the case inline.
    #[serde(default)]
    pub inline: Option<fp::ParticleCase>,
    /// Write the history as CSV to this file.
    #[serde(default)]
    pub csv: Option<PathBuf>,
}

/// `fuel.particle`.
pub struct Particle;

impl Tool for Particle {
    const ID: &'static str = "fuel.particle";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Follow one converting solid fuel particle in a frozen gas on the shared kernel (step 35, BFB-5): drying, devolatilisation (single, parallel or competing rates), char oxidation and gasification with diffusion and kinetics in series; the history, the event times, the gas released and the closures of mass, elements and energy.";
    const CATEGORY: Category = Category::Fuel;
    const ACTION: Action = Action::WriteFiles;
    type Input = ParticleInput;
    type Output = fp::ParticleReport;

    fn effects(a: &ParticleInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: a.csv.iter().cloned().collect(),
            ..Default::default()
        })
    }

    fn call(a: ParticleInput, ctx: &mut Ctx<'_>) -> Result<fp::ParticleReport> {
        let (case, base) = match (&a.case, &a.inline) {
            (Some(p), None) => {
                ctx.roots.check_read(p, "the particle case file")?;
                fp::read(p)?
            }
            (None, Some(c)) => (c.clone(), None),
            _ => {
                return Err(diag::err(
                    diag::Diagnostic::new(diag::FUEL_PARTICLE, "give one of `case` and `inline`")
                        .key("particle"),
                ));
            }
        };
        if let Some(p) = &a.csv {
            ctx.roots.check_write(p)?;
        }
        let r = fp::compute(&case, base.as_deref())?;
        ctx.line(&format!(
            "fuel particle: {} over {}, d {:.3} mm, {:.4e} kg, start fractions water {:.4} \
             volatiles {:.4} char {:.4} ash {:.4}",
            r.name,
            r.mechanism,
            1e3 * r.start.diameter,
            r.start.mass,
            r.start.fractions[0],
            r.start.fractions[1],
            r.start.fractions[2],
            r.start.fractions[3]
        ));
        let ev = &r.events;
        let t = |x: Option<f64>| x.map_or("not reached".to_string(), |v| format!("{v:.5} s"));
        ctx.line(&format!(
            "  drying ends {}, devolatilisation 95 % {}, ends {}, char burnout {}",
            t(ev.drying_end),
            t(ev.devolatilisation_95),
            t(ev.devolatilisation_end),
            t(ev.burnout)
        ));
        ctx.line(&format!(
            "  peak temperature {:.2} K at {:.4} s; at the end {:.2} K, d {:.4} mm, mass {:.5} of \
             the start",
            ev.peak_temperature[0],
            ev.peak_temperature[1],
            r.end.temperature,
            1e3 * r.end.diameter,
            r.end.mass
        ));
        let rel: Vec<String> = r
            .released
            .iter()
            .map(|(k, v)| format!("{k} {v:.5}"))
            .collect();
        ctx.line(&format!("  released (kg/kg particle): {}", rel.join(", ")));
        let worst_el = r.closure.elements.values().fold(0.0f64, |m, v| m.max(*v));
        ctx.line(&format!(
            "  closures: mass {:.2e}, energy {:.2e}, elements {:.2e}{}",
            r.closure.mass,
            r.closure.energy,
            worst_el,
            r.closure
                .formation
                .map_or(String::new(), |f| format!(", formation enthalpy {f:.2e}"))
        ));
        ctx.line(&format!(
            "  {} internal steps over {} output intervals",
            r.totals.inner_steps,
            r.series.len() - 1
        ));
        for n in &r.notes {
            ctx.line(&format!("  note: {n}"));
        }
        if let Some(p) = &a.csv {
            fp::write_csv(&r, p)?;
            ctx.line(&format!("wrote {}", p.display()));
        }
        Ok(r)
    }
}

/// Input of `fuel.bed`, the options of `foehn fuel bed`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BedInput {
    /// A bed case file (the surrogate format with `[fuel]`, `[bed]` and
    /// `[bed.heat]`).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the case inline.
    #[serde(default)]
    pub inline: Option<fs::SurrogateCase>,
    /// The radiation incident on the bed surface (W/m²), in place of
    /// `[bed.heat] incident_radiation`.
    #[serde(default)]
    pub incident: Option<f64>,
    /// Write the TOML fragment of the bed inlet to this file.
    #[serde(default)]
    pub toml: Option<PathBuf>,
}

/// `fuel.bed`.
pub struct Bed;

impl Tool for Bed {
    const ID: &'static str = "fuel.bed";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Solve the reduced fluidized bed at its preset temperature (step 35, BFB-6a): the share of the volatiles that must burn in the bed so that its energy balance closes against the radiation to the freeboard, immersed tubes and walls; the bed balance, the bounds (too hot, oxygen-limited) and the gas stream of the bed inlet.";
    const CATEGORY: Category = Category::Fuel;
    const ACTION: Action = Action::WriteFiles;
    type Input = BedInput;
    type Output = fb::BedReport;

    fn effects(a: &BedInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: a.toml.iter().cloned().collect(),
            ..Default::default()
        })
    }

    fn call(a: BedInput, ctx: &mut Ctx<'_>) -> Result<fb::BedReport> {
        let (mut case, base) = match (&a.case, &a.inline) {
            (Some(p), None) => {
                ctx.roots.check_read(p, "the bed case file")?;
                fs::read(p)?
            }
            (None, Some(c)) => (c.clone(), None),
            _ => {
                return Err(diag::err(
                    diag::Diagnostic::new(diag::FUEL_BED, "give one of `case` and `inline`")
                        .key("bed"),
                ));
            }
        };
        if let (Some(g), Some(b)) = (a.incident, case.bed.as_mut()) {
            b.heat
                .get_or_insert_with(Default::default)
                .incident_radiation = Some(g);
        }
        if let Some(p) = &a.toml {
            ctx.roots.check_write(p)?;
        }
        let r = fb::BedModel::new(case, base)?.solve(fb::Radiation::Declared)?;
        ctx.line(&format!(
            "reduced bed: {} over {} at the preset {:.2} K",
            r.name, r.mechanism, r.temperature
        ));
        ctx.line(&format!(
            "  volatiles burnt in the bed {:.6} (max {:.6} by the oxygen), {:.2} % of the \
             heating value released in the bed{}",
            r.volatiles_burnt,
            r.volatiles_burnt_max,
            100.0 * r.released_in_bed,
            match r.limit {
                fb::Limit::None => String::new(),
                l => format!(
                    ", limit: {}",
                    serde_json::to_value(l)?.as_str().unwrap_or("")
                ),
            }
        ));
        let rad = &r.radiation;
        ctx.line(&format!(
            "  radiation of the surface ({}): {:.3} m², emissivity {}, incident {:.1} kW/m²: \
             emitted {:.4} MW, absorbed {:.4} MW",
            rad.mode,
            rad.area,
            rad.emissivity,
            rad.incident / 1e3,
            rad.emitted / 1e6,
            rad.absorbed / 1e6
        ));
        let rows: Vec<String> = r
            .balance
            .iter()
            .filter(|x| x.value != 0.0)
            .map(|x| format!("{} {:.4}", x.name, x.value / 1e6))
            .collect();
        ctx.line(&format!(
            "  balance (MW, into the bed +): {}",
            rows.join(", ")
        ));
        ctx.line(&format!(
            "  closure {:.3e} MW ({:.2e} of the fuel heat input {:.4} MW); elements within {:.2e}",
            r.imbalance / 1e6,
            r.imbalance_share,
            r.stream.fuel_heat_input / 1e6,
            r.stream
                .closure
                .iter()
                .map(|c| c.relative)
                .fold(0.0, f64::max)
        ));
        ctx.line(&format!(
            "  bed stream: {:.6} kg/s at {:.2} K, bed air ratio {:.4}",
            r.stream.mass_flow, r.stream.temperature, r.stream.bed_air_ratio
        ));
        for n in &r.notes {
            ctx.line(&format!("  note: {n}"));
        }
        if let Some(p) = &a.toml {
            if let Some(d) = p.parent().filter(|d| !d.as_os_str().is_empty()) {
                std::fs::create_dir_all(d).map_err(|e| anyhow::anyhow!("{}: {e}", d.display()))?;
            }
            std::fs::write(p, &r.boundary_toml)
                .map_err(|e| anyhow::anyhow!("{}: {e}", p.display()))?;
            ctx.line(&format!("wrote {}", p.display()));
        }
        Ok(r)
    }
}
