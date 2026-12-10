//! `fuel.*`: solid fuels (step 35): the gas surrogate of a fuel and the
//! gas stream at the surface of a fluidized bed (BFB-2a, D464).

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_flow::diag;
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
