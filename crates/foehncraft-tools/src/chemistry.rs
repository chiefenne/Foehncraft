//! `chemistry.*`: gas-phase chemistry (stage SF2): the 0D reactor and the
//! chemical equilibrium of a mechanism; the one-dimensional flamelets and
//! their tables (stage H2).

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_flow::chemistry::{
    compare, equilibrium, flamelet, mechanism::Mechanism, reactor, table,
};
use foehncraft_flow::diag;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// The reactor of a call: a case file or the table inline, and the folder
/// relative mechanism files are read from.
fn section(
    case: &Option<PathBuf>,
    inline: &Option<reactor::ReactorSection>,
    ctx: &mut Ctx<'_>,
) -> Result<(reactor::ReactorSection, Option<PathBuf>)> {
    match (case, inline) {
        (Some(p), None) => {
            ctx.roots.check_read(p, "the reactor case file")?;
            let (c, base) = reactor::read(p)?;
            Ok((c.reactor, base))
        }
        (None, Some(r)) => Ok((r.clone(), None)),
        _ => Err(diag::err(
            diag::Diagnostic::new(diag::CHEMISTRY, "give one of `case` and `reactor`")
                .key("reactor"),
        )),
    }
}

/// Input of `chemistry.reactor`, the options of `foehn chemistry reactor`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReactorInput {
    /// A reactor case file (TOML with `[reactor]`).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the `[reactor]` table inline.
    #[serde(default)]
    pub reactor: Option<reactor::ReactorSection>,
    /// The CSV file of the trace (time, temperature, mole fractions);
    /// default `output/<case name>/reactor.csv` (as the output directory
    /// of a flow case), none for an inline reactor.
    #[serde(default)]
    pub csv: Option<PathBuf>,
}

/// Output of `chemistry.reactor`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ReactorOutput {
    /// `foehncraft.reactor`.
    pub format: &'static str,
    /// The mechanism.
    pub mechanism: String,
    /// Number of species and reactions.
    pub species: usize,
    /// Number of reactions.
    pub reactions: usize,
    /// The ignition delay (s), the time of the largest dT/dt.
    pub ignition_delay: Option<f64>,
    /// The start and end temperature (K).
    pub temperature: [f64; 2],
    /// The equilibrium temperature at the start enthalpy (K).
    pub equilibrium_temperature: f64,
    /// T_end − T_eq (K).
    pub temperature_difference: f64,
    /// The largest |x_end − x_eq|.
    pub largest_mole_fraction_difference: f64,
    /// The largest relative change of an element mass.
    pub element_drift: f64,
    /// Accepted and rejected integrator steps.
    pub steps: [u32; 2],
    /// Wall time of the integration (s).
    pub seconds: f64,
    /// The end mole fractions above 1e-6, by species.
    pub final_mole_fractions: Vec<(String, f64)>,
    /// The CSV file written, if one.
    pub csv: Option<PathBuf>,
    /// The bands of `[reactor.check]` not met.
    pub failures: Vec<String>,
}

fn csv_path(a: &ReactorInput) -> Option<PathBuf> {
    a.csv.clone().or_else(|| {
        a.case.as_ref().and_then(|c| {
            c.file_stem()
                .map(|s| Path::new("output").join(s).join("reactor.csv"))
        })
    })
}

/// `chemistry.reactor`.
pub struct Reactor;

impl Tool for Reactor {
    const ID: &'static str = "chemistry.reactor";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Integrate the 0D constant-pressure adiabatic reactor of a mechanism (SF2) and compare its end state with the chemical equilibrium.";
    const CATEGORY: Category = Category::Chemistry;
    const ACTION: Action = Action::WriteFiles;
    type Input = ReactorInput;
    type Output = ReactorOutput;

    fn effects(a: &ReactorInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: csv_path(a).into_iter().collect(),
            ..Default::default()
        })
    }

    fn call(a: ReactorInput, ctx: &mut Ctx<'_>) -> Result<ReactorOutput> {
        let (r, base) = section(&a.case, &a.reactor, ctx)?;
        let csv = csv_path(&a);
        if let Some(p) = &csv {
            ctx.roots.check_write(p)?;
        }
        let res = reactor::run(
            &reactor::ReactorCase { reactor: r.clone() },
            base.as_deref(),
        )?;
        let n = res.species.len();
        let last = res.mole_fractions.last().cloned().unwrap_or_default();
        let t1 = *res.temperature.last().unwrap_or(&r.temperature);
        ctx.line(&format!(
            "reactor: {} ({} species, {} reactions), p = {} Pa, T₀ = {} K, {} s",
            res.mechanism, n, res.reactions, r.pressure, r.temperature, r.end_time
        ));
        match res.ignition_delay {
            Some(t) => ctx.line(&format!("  ignition delay {t:.6e} s")),
            None => ctx.line("  no ignition (the temperature rose by less than 400 K)"),
        }
        ctx.line(&format!(
            "  T end {t1:.3} K, equilibrium {:.3} K, difference {:.3e} K",
            res.equilibrium.temperature, res.temperature_difference
        ));
        ctx.line(&format!(
            "  largest |x_end − x_eq| {:.3e}, element drift {:.3e}",
            res.largest_mole_fraction_difference, res.element_drift
        ));
        ctx.line(&format!(
            "  {} steps, {} rejected, {:.3} s",
            res.steps, res.rejected, res.seconds
        ));
        if let Some(p) = &csv {
            if let Some(d) = p.parent().filter(|d| !d.as_os_str().is_empty()) {
                std::fs::create_dir_all(d).map_err(|e| anyhow::anyhow!("{}: {e}", d.display()))?;
            }
            std::fs::write(p, reactor::csv(&res))
                .map_err(|e| anyhow::anyhow!("{}: {e}", p.display()))?;
            ctx.line(&format!("wrote {}", p.display()));
        }
        let mut fin: Vec<(String, f64)> = res
            .species
            .iter()
            .cloned()
            .zip(last)
            .filter(|(_, x)| *x > 1e-6)
            .collect();
        fin.sort_by(|a, b| b.1.total_cmp(&a.1));
        let failures = r
            .check
            .as_ref()
            .map(|c| c.failures(&res))
            .unwrap_or_default();
        for f in &failures {
            ctx.line(&format!("check failed: {f}"));
        }
        if r.check.is_some() && failures.is_empty() {
            ctx.line("checks passed");
        }
        Ok(ReactorOutput {
            format: "foehncraft.reactor",
            mechanism: res.mechanism,
            species: n,
            reactions: res.reactions,
            ignition_delay: res.ignition_delay,
            temperature: [r.temperature, t1],
            equilibrium_temperature: res.equilibrium.temperature,
            temperature_difference: res.temperature_difference,
            largest_mole_fraction_difference: res.largest_mole_fraction_difference,
            element_drift: res.element_drift,
            steps: [res.steps, res.rejected],
            seconds: res.seconds,
            final_mole_fractions: fin,
            csv,
            failures,
        })
    }

    fn exit_code(o: &ReactorOutput) -> i32 {
        if o.failures.is_empty() { 0 } else { 2 }
    }
}

/// What the equilibrium holds fixed.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Constant {
    /// Enthalpy and pressure: the adiabatic flame state.
    #[default]
    Enthalpy,
    /// Temperature and pressure.
    Temperature,
}

/// Input of `chemistry.equilibrium`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EquilibriumInput {
    /// A reactor case file (TOML with `[reactor]`; `end_time` is not used).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the `[reactor]` table inline.
    #[serde(default)]
    pub reactor: Option<reactor::ReactorSection>,
    /// What is held fixed with the pressure.
    #[serde(default)]
    pub constant: Constant,
}

/// Output of `chemistry.equilibrium`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct EquilibriumOutput {
    /// `foehncraft.equilibrium`.
    pub format: &'static str,
    /// The mechanism (its species are the species of the equilibrium).
    pub mechanism: String,
    /// The species.
    pub species: Vec<String>,
    /// The state.
    pub state: equilibrium::State,
}

/// `chemistry.equilibrium`.
pub struct Equilibrium;

impl Tool for Equilibrium {
    const ID: &'static str = "chemistry.equilibrium";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "The chemical equilibrium of a mixture by Gibbs minimisation (SF2), at fixed enthalpy and pressure (adiabatic flame) or temperature and pressure.";
    const CATEGORY: Category = Category::Chemistry;
    const ACTION: Action = Action::Read;
    type Input = EquilibriumInput;
    type Output = EquilibriumOutput;

    fn call(a: EquilibriumInput, ctx: &mut Ctx<'_>) -> Result<EquilibriumOutput> {
        let (r, base) = section(&a.case, &a.reactor, ctx)?;
        if !(r.pressure > 0.0 && r.temperature > 0.0) {
            return Err(diag::err(
                diag::Diagnostic::new(diag::CHEMISTRY, "pressure and temperature must be > 0")
                    .key("reactor"),
            ));
        }
        let m = Mechanism::load(&r.mechanism, base.as_deref())?;
        let x = reactor::mixture(&m, &r)?;
        let y = reactor::mass_of_mole(&m, &x);
        let s = match a.constant {
            Constant::Enthalpy => equilibrium::hp(&m, &y, r.temperature, r.pressure)?,
            Constant::Temperature => equilibrium::tp(&m, &y, r.temperature, r.pressure, None)?,
        };
        ctx.line(&format!(
            "equilibrium ({}) of {}: T = {:.3} K, p = {} Pa",
            match a.constant {
                Constant::Enthalpy => "h, p",
                Constant::Temperature => "T, p",
            },
            m.name,
            s.temperature,
            s.pressure
        ));
        let mut rows: Vec<(usize, f64)> = s.mole_fractions.iter().copied().enumerate().collect();
        rows.sort_by(|a, b| b.1.total_cmp(&a.1));
        for (k, v) in rows.iter().take_while(|(_, v)| *v > 1e-6) {
            ctx.line(&format!("  {:<8} {v:.6e}", m.species[*k]));
        }
        Ok(EquilibriumOutput {
            format: "foehncraft.equilibrium",
            mechanism: m.name.clone(),
            species: m.species.clone(),
            state: s,
        })
    }
}

/// Input of `chemistry.flamelet`, the options of `foehn chemistry flamelet`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FlameletInput {
    /// A flamelet case file (TOML with `[flamelet]`).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the `[flamelet]` table inline.
    #[serde(default)]
    pub flamelet: Option<flamelet::FlameletSection>,
    /// The CSV file of the profile (z, velocities, temperature, density,
    /// heat release, mole fractions); default `output/<case name>/flamelet.csv`,
    /// none for an inline flame.
    #[serde(default)]
    pub csv: Option<PathBuf>,
}

/// Output of `chemistry.flamelet`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct FlameletOutput {
    /// `foehncraft.flamelet`.
    pub format: &'static str,
    /// The flame kind.
    pub kind: String,
    /// The mechanism.
    pub mechanism: String,
    /// Free and burner flames: ṁ/ρ_u (m/s).
    pub flame_speed: Option<f64>,
    /// Premixed flames: the fuel consumption speed (m/s).
    pub consumption_speed: Option<f64>,
    /// Premixed flames: the thermal thickness (m).
    pub thermal_thickness: Option<f64>,
    /// Premixed flames: the thermal diffusivity λ/(ρ c_p) of the fresh
    /// mixture (m²/s).
    pub fresh_thermal_diffusivity: Option<f64>,
    /// Free premixed flames: the critical velocity gradient of boundary
    /// layer flashback S_L²/(Pe_p α) with Pe_p = 10 (1/s; Lewis & von Elbe
    /// 1943, stage H7).
    pub flashback_gradient: Option<f64>,
    /// The largest temperature (K).
    pub max_temperature: f64,
    /// Premixed flames: the adiabatic equilibrium temperature (K).
    pub equilibrium_temperature: Option<f64>,
    /// Counterflow flames: the global strain rate (1/s).
    pub strain_rate: Option<f64>,
    /// Counterflow premixed flames: the largest −du/dz ahead of the flame (1/s).
    pub upstream_strain: Option<f64>,
    /// Diffusion flames: the stoichiometric mixture fraction.
    pub stoichiometric_mixture_fraction: Option<f64>,
    /// Diffusion flames: the scalar dissipation rate at it (1/s).
    pub stoichiometric_dissipation: Option<f64>,
    /// Free and burner flames: the largest relative element drift between
    /// inflow and outflow.
    pub element_drift: Option<f64>,
    /// Points of the final grid.
    pub points: usize,
    /// Newton steps, Jacobians, pseudo-time steps, refinements.
    pub work: [usize; 4],
    /// Wall time (s).
    pub seconds: f64,
    /// The CSV file written, if one.
    pub csv: Option<PathBuf>,
    /// The bands of `[flamelet.check]` not met.
    pub failures: Vec<String>,
}

fn flamelet_csv_path(a: &FlameletInput) -> Option<PathBuf> {
    a.csv.clone().or_else(|| {
        a.case.as_ref().and_then(|c| {
            c.file_stem()
                .map(|s| Path::new("output").join(s).join("flamelet.csv"))
        })
    })
}

/// `chemistry.flamelet`.
pub struct Flamelet;

impl Tool for Flamelet {
    const ID: &'static str = "chemistry.flamelet";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Solve a one-dimensional laminar flame (stage H2): freely propagating or burner-stabilised premixed, strained premixed or counterflow diffusion, with mixture-averaged or unit-Lewis transport.";
    const CATEGORY: Category = Category::Chemistry;
    const ACTION: Action = Action::WriteFiles;
    type Input = FlameletInput;
    type Output = FlameletOutput;

    fn effects(a: &FlameletInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: flamelet_csv_path(a).into_iter().collect(),
            ..Default::default()
        })
    }

    fn call(a: FlameletInput, ctx: &mut Ctx<'_>) -> Result<FlameletOutput> {
        let (s, base) = match (&a.case, &a.flamelet) {
            (Some(p), None) => {
                ctx.roots.check_read(p, "the flamelet case file")?;
                let (c, base) = flamelet::read(p)?;
                (c.flamelet, base)
            }
            (None, Some(f)) => (f.clone(), None),
            _ => {
                return Err(diag::err(
                    diag::Diagnostic::new(diag::CHEMISTRY, "give one of `case` and `flamelet`")
                        .key("flamelet"),
                ));
            }
        };
        let csv = flamelet_csv_path(&a);
        if let Some(p) = &csv {
            ctx.roots.check_write(p)?;
        }
        let res = flamelet::run(
            &flamelet::FlameletCase {
                flamelet: s.clone(),
            },
            base.as_deref(),
        )?;
        ctx.line(&format!(
            "flamelet: {} flame, {} ({} species), p = {} Pa, {} points, {:.2} s",
            s.kind.name(),
            res.mechanism,
            res.profile.species.len(),
            s.pressure,
            res.points,
            res.seconds
        ));
        let opt = |name: &str, v: Option<f64>, unit: &str, ctx: &mut Ctx<'_>| {
            if let Some(v) = v {
                ctx.line(&format!("  {name} {v:.6} {unit}"));
            }
        };
        opt("flame speed", res.flame_speed, "m/s", ctx);
        opt("consumption speed", res.consumption_speed, "m/s", ctx);
        opt(
            "thermal thickness",
            res.thermal_thickness.map(|v| v * 1e3),
            "mm",
            ctx,
        );
        opt(
            "fresh thermal diffusivity",
            res.fresh_thermal_diffusivity.map(|v| v * 1e6),
            "mm²/s",
            ctx,
        );
        // the critical velocity gradient of flashback of a free flame:
        // g_c = S_L²/(Pe_p α) with Pe_p = 10 (`[output.flashback]`, H7)
        let flashback = match (
            s.kind.name(),
            res.flame_speed,
            res.fresh_thermal_diffusivity,
        ) {
            ("free", Some(sl), Some(a)) => {
                Some(sl * sl / (foehncraft_flow::derived::FlashbackValues::PENETRATION_PECLET * a))
            }
            _ => None,
        };
        opt(
            "flashback critical gradient (Pe_p 10)",
            flashback,
            "1/s",
            ctx,
        );
        ctx.line(&format!(
            "  largest temperature {:.2} K",
            res.max_temperature
        ));
        opt(
            "equilibrium temperature",
            res.equilibrium_temperature,
            "K",
            ctx,
        );
        opt("global strain rate", res.strain_rate, "1/s", ctx);
        opt("upstream strain rate", res.upstream_strain, "1/s", ctx);
        opt(
            "stoichiometric mixture fraction",
            res.stoichiometric_mixture_fraction,
            "",
            ctx,
        );
        opt(
            "stoichiometric scalar dissipation",
            res.stoichiometric_dissipation,
            "1/s",
            ctx,
        );
        opt("element drift", res.element_drift, "", ctx);
        if let Some(p) = &csv {
            if let Some(d) = p.parent().filter(|d| !d.as_os_str().is_empty()) {
                std::fs::create_dir_all(d).map_err(|e| anyhow::anyhow!("{}: {e}", d.display()))?;
            }
            let m = Mechanism::load(&s.mechanism, base.as_deref())?;
            std::fs::write(p, flamelet::csv(&res.profile, &m))
                .map_err(|e| anyhow::anyhow!("{}: {e}", p.display()))?;
            ctx.line(&format!("wrote {}", p.display()));
        }
        let failures = s
            .check
            .as_ref()
            .map(|c| flamelet::failures(c, &res))
            .unwrap_or_default();
        for f in &failures {
            ctx.line(&format!("check failed: {f}"));
        }
        if s.check.is_some() && failures.is_empty() {
            ctx.line("checks passed");
        }
        Ok(FlameletOutput {
            format: "foehncraft.flamelet",
            kind: s.kind.name().to_string(),
            mechanism: res.mechanism,
            flame_speed: res.flame_speed,
            consumption_speed: res.consumption_speed,
            thermal_thickness: res.thermal_thickness,
            fresh_thermal_diffusivity: res.fresh_thermal_diffusivity,
            flashback_gradient: flashback,
            max_temperature: res.max_temperature,
            equilibrium_temperature: res.equilibrium_temperature,
            strain_rate: res.strain_rate,
            upstream_strain: res.upstream_strain,
            stoichiometric_mixture_fraction: res.stoichiometric_mixture_fraction,
            stoichiometric_dissipation: res.stoichiometric_dissipation,
            element_drift: res.element_drift,
            points: res.points,
            work: res.work,
            seconds: res.seconds,
            csv,
            failures,
        })
    }

    fn exit_code(o: &FlameletOutput) -> i32 {
        if o.failures.is_empty() { 0 } else { 2 }
    }
}

/// Input of `chemistry.table`, the options of `foehn chemistry table`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableInput {
    /// A table case file (TOML with `[table]`).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the `[table]` section inline.
    #[serde(default)]
    pub table: Option<table::TableSection>,
    /// The header file of the table (`.json`; the values go next to it as
    /// `.bin`); default `output/<case name>/table.json`, required for an
    /// inline table.
    #[serde(default)]
    pub output: Option<PathBuf>,
}

/// Output of `chemistry.table`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct TableOutput {
    /// `foehncraft.flamelet-table-build`.
    pub format: &'static str,
    /// `premixed` or `diffusion`.
    pub kind: String,
    /// The mechanism.
    pub mechanism: String,
    /// The header file written.
    pub header: PathBuf,
    /// The values file written.
    pub data: PathBuf,
    /// The lengths of the axes: mixture fraction, its segregation,
    /// progress, its segregation, strain rate.
    pub shape: [usize; 5],
    /// The variables per node.
    pub variables: usize,
    /// The stoichiometric mixture fraction.
    pub stoichiometric_mixture_fraction: f64,
    /// The flamelets the table was built from.
    pub flamelets: Vec<table::FlameletRow>,
    /// Premixed: the largest relative difference of the flame speed of a
    /// flame of C alone with the table from the detailed one.
    pub fgm_error: Option<f64>,
    /// Wall time (s).
    pub seconds: f64,
    /// The bands of `[table.check]` not met.
    pub failures: Vec<String>,
}

fn table_path(a: &TableInput) -> Option<PathBuf> {
    a.output.clone().or_else(|| {
        a.case.as_ref().and_then(|c| {
            c.file_stem()
                .map(|s| Path::new("output").join(s).join("table.json"))
        })
    })
}

/// `chemistry.table`.
pub struct Table;

impl Tool for Table {
    const ID: &'static str = "chemistry.table";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Build a flamelet table (stage H2): premixed flamelet-generated manifold (FGM) or diffusion flamelet/progress-variable (FPV) table, laminar or integrated over presumed beta PDFs, with an optional strain (stretch) axis.";
    const CATEGORY: Category = Category::Chemistry;
    const ACTION: Action = Action::WriteFiles;
    type Input = TableInput;
    type Output = TableOutput;

    fn effects(a: &TableInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: table_path(a)
                .into_iter()
                .flat_map(|p| [p.with_extension("bin"), p])
                .collect(),
            ..Default::default()
        })
    }

    fn call(a: TableInput, ctx: &mut Ctx<'_>) -> Result<TableOutput> {
        let (s, base) = match (&a.case, &a.table) {
            (Some(p), None) => {
                ctx.roots.check_read(p, "the table case file")?;
                let (c, base) = table::read(p)?;
                (c.table, base)
            }
            (None, Some(t)) => (t.clone(), None),
            _ => {
                return Err(diag::err(
                    diag::Diagnostic::new(diag::CHEMISTRY, "give one of `case` and `table`")
                        .key("table"),
                ));
            }
        };
        let Some(path) = table_path(&a) else {
            return Err(diag::err(
                diag::Diagnostic::new(diag::CHEMISTRY, "give `output` for an inline table")
                    .key("output"),
            ));
        };
        ctx.roots.check_write(&path)?;
        ctx.roots.check_write(&path.with_extension("bin"))?;
        let run = {
            let mut log = |l: &str| ctx.line(l);
            table::run(
                &table::TableCase { table: s.clone() },
                base.as_deref(),
                &mut log,
            )?
        };
        let mut tab = run.table;
        let data = tab.write(&path)?;
        let h = &tab.header;
        let shape = [
            h.axes[0].values.len(),
            h.axes[1].values.len(),
            h.axes[2].values.len(),
            h.axes[3].values.len(),
            h.axes[4].values.len(),
        ];
        let kind = match s.kind {
            table::TableKind::Premixed => "premixed",
            table::TableKind::Diffusion => "diffusion",
        };
        ctx.line(&format!(
            "table: {kind}, {} ({} species), {} flamelets, axes {:?}, {} variables, {:.1} s",
            h.mechanism,
            h.species.len(),
            h.flamelets.len(),
            shape,
            h.variables.len(),
            run.seconds
        ));
        if let Some(e) = run.fgm_error {
            ctx.line(&format!(
                "  flame of C alone: largest difference {:.3} % from the detailed flames",
                100.0 * e
            ));
        }
        ctx.line(&format!("wrote {} and {}", path.display(), data.display()));
        for f in &run.failures {
            ctx.line(&format!("check failed: {f}"));
        }
        if s.check.is_some() && run.failures.is_empty() {
            ctx.line("checks passed");
        }
        Ok(TableOutput {
            format: "foehncraft.flamelet-table-build",
            kind: kind.into(),
            mechanism: h.mechanism.clone(),
            header: path,
            data,
            shape,
            variables: h.variables.len(),
            stoichiometric_mixture_fraction: h.stoichiometric_mixture_fraction,
            flamelets: h.flamelets.clone(),
            fgm_error: run.fgm_error,
            seconds: run.seconds,
            failures: run.failures,
        })
    }

    fn exit_code(o: &TableOutput) -> i32 {
        if o.failures.is_empty() { 0 } else { 2 }
    }
}

/// Input of `chemistry.compare`, the options of `foehn chemistry compare`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompareInput {
    /// A comparison case file (TOML with `[compare]`).
    #[serde(default)]
    pub case: Option<PathBuf>,
    /// Or the `[compare]` table inline.
    #[serde(default)]
    pub compare: Option<compare::CompareSection>,
    /// The CSV file of the results (one row per state and mechanism);
    /// default `output/<case name>/compare.csv`, none for an inline
    /// comparison.
    #[serde(default)]
    pub csv: Option<PathBuf>,
}

/// Output of `chemistry.compare`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct CompareOutput {
    /// `foehncraft.mechanism-comparison`.
    pub format: &'static str,
    /// The comparison.
    #[serde(flatten)]
    pub result: compare::CompareResult,
    /// The CSV file written, if one.
    pub csv: Option<PathBuf>,
}

fn compare_csv_path(a: &CompareInput) -> Option<PathBuf> {
    a.csv.clone().or_else(|| {
        a.case.as_ref().and_then(|c| {
            c.file_stem()
                .map(|s| Path::new("output").join(s).join("compare.csv"))
        })
    })
}

/// `chemistry.compare`.
pub struct Compare;

impl Tool for Compare {
    const ID: &'static str = "chemistry.compare";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Compare reduced or global mechanisms with a detailed reference over a matrix of 0D reactors (start temperature, oxidiser O2, equivalence ratio, flue gas recirculation): equilibrium temperatures and CO burnout times, with the states outside the bands reported (step 35, BFB-2b).";
    const CATEGORY: Category = Category::Chemistry;
    const ACTION: Action = Action::WriteFiles;
    type Input = CompareInput;
    type Output = CompareOutput;

    fn effects(a: &CompareInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: compare_csv_path(a).into_iter().collect(),
            ..Default::default()
        })
    }

    fn call(a: CompareInput, ctx: &mut Ctx<'_>) -> Result<CompareOutput> {
        let (c, base) = match (&a.case, &a.compare) {
            (Some(p), None) => {
                ctx.roots.check_read(p, "the comparison case file")?;
                compare::read(p)?
            }
            (None, Some(c)) => (compare::CompareCase { compare: c.clone() }, None),
            _ => {
                return Err(diag::err(
                    diag::Diagnostic::new(diag::CHEMISTRY, "give one of `case` and `compare`")
                        .key("compare"),
                ));
            }
        };
        let csv = compare_csv_path(&a);
        if let Some(p) = &csv {
            ctx.roots.check_write(p)?;
        }
        let r = compare::run(&c, base.as_deref())?;
        ctx.line(&format!(
            "compare: {} states against {} in {:.1} s",
            r.states.len(),
            r.reference,
            r.seconds
        ));
        for s in &r.summary {
            let range = s
                .burnout_ratio_range
                .map_or("-".to_string(), |[a, b]| format!("{a:.3} … {b:.3}"));
            ctx.line(&format!(
                "  {}: |ΔT_eq| ≤ {:.1} K ({} outside the band); CO burnout {} of {} within the \
                 factor, ratios {range}; {} failed runs",
                s.mechanism,
                s.largest_equilibrium_difference,
                s.equilibrium_outside,
                s.burnout_within,
                s.burnout_judged,
                s.errors
            ));
        }
        if let Some(p) = &csv {
            if let Some(d) = p.parent().filter(|d| !d.as_os_str().is_empty()) {
                std::fs::create_dir_all(d).map_err(|e| anyhow::anyhow!("{}: {e}", d.display()))?;
            }
            std::fs::write(p, compare::csv(&r))
                .map_err(|e| anyhow::anyhow!("{}: {e}", p.display()))?;
            ctx.line(&format!("wrote {}", p.display()));
        }
        Ok(CompareOutput {
            format: "foehncraft.mechanism-comparison",
            result: r,
            csv,
        })
    }
}
