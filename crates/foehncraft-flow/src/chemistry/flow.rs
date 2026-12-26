//! Chemistry in the cells of a flow (steam furnace stage SF2b): laminar
//! reacting flows with the mechanisms of [`super::mechanism`].
//!
//! `[chemistry]` of a transient flow case with `[species]`, `[energy]` and
//! the variable density. The species of the case are the species of the
//! mechanism. Each time step is split (Lie splitting, chemistry first): at
//! the first outer iteration of the step every cell is integrated as a
//! constant-pressure adiabatic reactor over the step Δt from its state of
//! the old level, (Y, T) → (Y*, T*), with the stiff integrator of
//! [`foehncraft_kernels::chemistry`] (the same code as the 0D reactor and
//! the GPU). The change is the source of the step:
//!
//! - species i: S_i = (Y*_i − Y_i)/Δt (1/s, the scalar source, times ρ V
//!   in the rows);
//! - energy: q = −ρ Σ_i h_i(T) (Y*_i − Y_i)/Δt (W/m³), h_i the absolute
//!   enthalpy (formation included) per kg, so that the heat release is the
//!   enthalpy the reactor turned into sensible heat.
//!
//! The transport of the step then solves with these sources held, which is
//! first order in Δt in the coupling (Lie–Trotter splitting; the symmetric
//! splitting of Strang 1968 is second order, not done). The sources conserve every element exactly as the
//! reactor does (the rows of the species and the closure carry them), and
//! the ledger books them as the term `reaction` of each species account
//! (zero in each element account). Cells below `min_temperature` are not
//! integrated (no source).
//!
//! # Turbulent flames (SF3, D349)
//!
//! With a turbulence model `interaction` is `"edc"` or `"edm"` (see
//! [`super::edc`]) and the mean rate of a cell is R_i = ρ κ (Y*_i − Y_i)
//! (EDC, the fine structures integrated over their residence time τ* from
//! the mean state) or the rates of the eddy dissipation model. Steady and
//! transient cases:
//!
//! - **transient**: at the first outer iteration of each step the rates of
//!   the old level are held over the step, as for a laminar flame. The EDC
//!   increment is the exact solution of dY/dt = κ (Y* − Y) with Y* held,
//!   ΔY = (1 − e^(−κ Δt)) (Y* − Y): bounded by Y* for any Δt, one factor for
//!   all species of a cell, so every element is conserved exactly. The EDM
//!   rates of a cell are scaled down together when a species would become
//!   negative within the step (also exact in the elements);
//! - **steady**: every `update_every` outer iterations the sources are
//!   renewed from the state of the renewal in value-plus-slope form,
//!   S_i = S_u,i + S_p,i Y_i with S_p ≤ 0 on the diagonal of the species
//!   rows (EDC: S_u = κ Y*, S_p = −κ; EDM: a sink as S_p = S/Y at the
//!   iterate, a production in S_u), relaxed with `relaxation` between
//!   renewals. The heat release is linear in the same species,
//!   q = −ρ Σ_j (h_j − h_N)(S_u,j + S_p,j Y_j) (h at the temperature of the
//!   renewal, N the closure species), and is taken with the mass fractions
//!   of each refresh of the energy: the energy gets the enthalpy of the
//!   conversion the implicit rows actually make. (A heat held from the
//!   renewal, κ Σ h (Y − Y*) of the renewal state, heats by the factor
//!   (a_P + ρ V κ)/a_P more than the rows convert while the iterate moves,
//!   and the flame ran away above its adiabatic temperature.) At the
//!   converged state both are the rates of that state; the ledger books
//!   S_u + S_p Y.
//!
//! Cells where the fine-structure reactor fails (too many steps, a step too
//! small, a state out of range) keep the rates of their last renewal in a
//! steady run and get no source in that step of a transient one; they are
//! counted (CHM004), as are the cells where γ* is held at its guard.

use super::edc::{EdcConstants, EdcSection, EdmSection, Interaction, PasrSection};
use super::mechanism::{Mechanism, bad};
use super::reactor::IntegratorSection;
use crate::diag;
use crate::transient::OuterHook;
use anyhow::{Context, Result};
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_kernels::chemistry as kc;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// `[chemistry]` of a flow case (SF2b).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ChemistrySection {
    /// The mechanism: a built-in one (`gri30`, `westbrook-dryer-2`,
    /// `jones-lindstedt-4`) or a YAML mechanism file (D103), relative to
    /// the case file. Its species must be the species of `[species]`.
    pub mechanism: String,
    /// Cells colder than this are not integrated (K); 0 integrates all.
    #[serde(default)]
    pub min_temperature: f64,
    /// The stiff integrator in every cell.
    #[serde(default)]
    pub integrator: IntegratorSection,
    /// The speed of a premixed flame from the fuel consumption, for the
    /// report and its check.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flame_speed: Option<FlameSpeedSection>,
    /// The turbulence–chemistry interaction (SF3): `"laminar"` (the rates
    /// of the mean state; laminar flows only), `"edc"` (eddy dissipation
    /// concept), `"edm"` (eddy dissipation model, global mechanisms),
    /// `"pasr"` (partially stirred reactor, stage H3),
    /// `"table"` (a flamelet table, stage H2: the flow transports the
    /// mixture fraction and the progress variable, the table gives the
    /// temperature, species, density and the source of the progress
    /// variable; laminar or with a turbulence model) or `"flame-speed"`
    /// (a premixed hydrogen flame that burns by its speed, stage RV4,
    /// keys `[chemistry.deflagration]`; laminar or with a turbulence
    /// model).
    #[serde(default)]
    pub interaction: Interaction,
    /// The constants of the eddy dissipation concept.
    #[serde(default)]
    pub edc: EdcSection,
    /// The constants of the eddy dissipation model.
    #[serde(default)]
    pub edm: EdmSection,
    /// The partially stirred reactor (stage H3).
    #[serde(default)]
    pub pasr: PasrSection,
    /// Steady cases: the outer iterations between renewals of the
    /// reaction sources.
    #[serde(default = "one")]
    pub update_every: usize,
    /// Steady cases: the relaxation of the reaction sources between
    /// renewals, S ← S + α (S_new − S); with `interaction = "table"` the
    /// held temperatures and the species move by α towards the table's per
    /// renewal.
    #[serde(default = "unit")]
    pub relaxation: f64,
    /// Laminar flames: how the reactions couple to the flow in a time
    /// step: `"lie"` (each cell's reactor alone over the step; its change
    /// is the source of the flow, first order in the step) or
    /// `"balanced"` (the reactor also carries the transport rate of the
    /// cell, so that a flame does not depend on the step).
    #[serde(default)]
    pub splitting: Splitting,
    /// Balanced splitting: the reactor passes of a time step, 1 to 3
    /// (default 2). The first pass carries the transport rate of the step
    /// before. A second pass, before the second outer iteration, starts
    /// again from the state at the start of the step and carries the
    /// transport of this step: a front that moves across the mesh needs it
    /// (with one pass and 40 µs steps a lean hydrogen flame that moves at
    /// 0.15 m/s burns 4 % fast where it advances and 5 % slow where it
    /// recedes; with two 0.6 %). Each pass costs the chemistry of a step
    /// once more.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub passes: Option<usize>,
    /// `interaction = "table"` (stage H2c): the header file of the
    /// flamelet table (`.json`, written by `foehn chemistry table`),
    /// relative to the case file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub table: Option<String>,
    /// `interaction = "table"`: the `[scalars]` entry that carries the
    /// mixture fraction (default `mixture_fraction`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mixture_fraction: Option<String>,
    /// `interaction = "table"`: the `[scalars]` entry that carries the
    /// progress variable C of the table (default `progress`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub progress: Option<String>,
    /// `interaction = "table"` (stage H4): species too slow to follow the
    /// flamelets, each carried by a `[scalars]` entry of its own,
    /// `{ NO = "nitric_oxide" }`. Its source is the table's production
    /// plus its destruction scaled by the transported over the table's mass
    /// fraction, ρ (ω̃⁺ + ω̃⁻ Y/Ỹ_table)/ρ̄ (Ihme & Pitsch 2008), implicit in
    /// Y; the table must hold them (`[table] transported_species`).
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub transported: std::collections::BTreeMap<String, String>,
    /// `interaction = "table"` with a table that has heat-loss levels
    /// (stage F1, `[table] heat_loss`): the `[scalars]` entry that carries
    /// the enthalpy deficit ψ (J/kg), the heat a unit of mass has given to
    /// the walls (≤ 0). The flow gives it the heat that the walls of the
    /// energy equation take from each wall cell; the table is read at the
    /// level whose enthalpy lies ψ below its adiabatic one. Inlets at the
    /// table's stream temperatures take the value 0. Without it a table
    /// with levels is read at η = 0 (adiabatic).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub enthalpy_deficit: Option<String>,
    /// `interaction = "table"` with a premixed table that has a stretch
    /// axis (stage H5): the Karlovitz number Ka = a δ_L/S_L the cells read
    /// it at, a number (the whole flow at one stretch, a fixed-strain
    /// manifold) or `"turbulent"` (with a turbulence model: the ITNFS
    /// stretch Γ_K ε/k of each cell over S_L/δ_L of the unstretched flamelet
    /// at its mixture, Meneveau & Poinsot 1991). Default: Ka = 0, the
    /// unstretched flamelets.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub karlovitz: Option<super::premixed::Stretch>,
    /// `interaction = "table"`, premixed tables with a turbulence model
    /// (stage H5): the source of the progress variable, `"table"` (the
    /// flamelets', default) or `"flame-speed"` (the turbulent flame speed
    /// closure of Zimont, ρ_u S_T |∇c̃| (C_b − C_u), see
    /// `[chemistry.turbulent_flame_speed]`).
    #[serde(default)]
    pub progress_source: super::premixed::ProgressSource,
    /// The turbulent flame speed closure (stage H5).
    #[serde(default)]
    pub turbulent_flame_speed: super::premixed::TurbulentFlameSpeedSection,
    /// `interaction = "flame-speed"` (relief valve plan, stage RV4): the
    /// burning speed of a premixed hydrogen deflagration on a mesh coarser
    /// than the flame.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub deflagration: Option<super::deflagration::DeflagrationSection>,
    /// The detonation of the premixed gas (relief valve plan, stage RV6),
    /// with `[compressible] method = "explicit"`: gas that a shock heats
    /// ignites after the induction time of a detailed mechanism.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub detonation: Option<super::detonation::DetonationSection>,
}

/// The reactor passes of a time step with balanced splitting when the
/// case does not give them.
pub const BALANCED_PASSES: usize = 2;

/// Balanced splitting: a forced reactor that ends with a mass fraction
/// below minus this has left the physical range (the forcing overdrew the
/// species) and the cell takes the reactor alone in that pass. A hundredth
/// of the peak of atomic hydrogen in a lean hydrogen flame: smaller
/// undershoots are repaid by the reactions of the next step, and the
/// planar flames never reach it (at 1e-9 the reactor alone took 37 cells
/// of every step of the cellular flame, 2 % of its front).
pub const OVERDRAWN: f64 = 1e-6;

/// True when a forced reactor left the physical range: a mass fraction
/// ends below −[`OVERDRAWN`] and below its start (a species that starts
/// below zero and is repaid has not).
fn overdrawn(end: &[f64], start: &[f64]) -> bool {
    end.iter().zip(start).any(|(e, s)| *e < -OVERDRAWN && e < s)
}

/// Balanced splitting: the first steps of a run, or of a run continued
/// from a restart file, are its start-up (start fields are no flame in
/// balance, and the first step has no step before it); the cells that
/// take the reactor alone in them are not counted.
pub const START_STEPS: u64 = 10;

/// `[chemistry] splitting`: the coupling of the reactions of a laminar
/// flame to the flow within a time step.
///
/// The flow takes the reactions as a source S held over the step, from a
/// reactor in every cell integrated over the step from the state z^n of
/// the start of the step.
///
/// `lie`: the reactor integrates dz/dt = R(z) alone and S = (z* − z^n)/Δt.
/// A flame in a steady state then balances the transport against this
/// average over the step instead of the rate R itself: the burning speed
/// carries an error of first order in Δt (lean hydrogen flames: some 5 %
/// at 10 µs, stage H0).
///
/// `balanced`: the reactor integrates dz/dt = R(z) + c with c the rate of
/// the transport, and the flow takes S = (z* − z^n)/Δt − c. The first pass
/// of a step takes the transport over the last step,
/// c = (z^n − z^{n−1})/Δt_{n−1} − S^{n−1}; a second pass (`passes`), before
/// the second outer iteration, starts again from z^n with the transport of
/// the step itself, the change of the first outer iteration less the
/// source it took: a front that moves across the mesh needs it. At a
/// steady state the reactor stays at z (R + c = 0) and the flow balances
/// T + R = 0 exactly, whatever the step (the idea of balanced splitting,
/// Speth, Green, MacNamara & Strang 2013; the constant forcing of the
/// reactions by the transport and the repeated passes as in the
/// deferred-correction scheme of Nonaka et al. 2012). The forced reactor
/// starts from the mass fractions as the flow holds them, not clipped at
/// zero, and one that fails or leaves the physical range ([`OVERDRAWN`])
/// takes the reactor alone in that pass. The first step of a new run has
/// no last step and takes c = 0 in its first pass; the first step after a
/// restart takes the transport that balances the reactions of the restart
/// state, c = −R(z^n), the balance of a steady flame.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Splitting {
    /// The reactor alone over the step (first order in the step).
    #[default]
    Lie,
    /// The reactor forced by the transport rate of the cell.
    Balanced,
}

impl Splitting {
    /// The name in the case file.
    pub fn name(self) -> &'static str {
        match self {
            Self::Lie => "lie",
            Self::Balanced => "balanced",
        }
    }
}

fn one() -> usize {
    1
}
fn unit() -> f64 {
    1.0
}

/// `[chemistry.flame_speed]`: the burning speed of a premixed flame from
/// the fuel the reactions consume, S_c = −ṁ_F/(ρ_u (Y_F,u − Y_F,b) A),
/// with ṁ_F the net production of the fuel (kg/s), ρ_u and Y_F,u the
/// density and fuel mass fraction of the fresh mixture at the inlet, Y_F,b
/// the fuel mass fraction of the burnt gas that leaves through the
/// outflow boundaries at the end of the run, and A the inlet area;
/// averaged over the end of the run (the consumption speed, Poinsot &
/// Veynante 2005, chapter 2). For a flat flame that translates steadily
/// it is the laminar burning velocity, whatever the flame does in the
/// frame of the mesh. Y_F,b matters where fuel is left in the burnt gas: a
/// rich flame, or hydrogen near stoichiometry (dissociation, and the slow
/// recombination behind the flame, stage H0).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FlameSpeedSection {
    /// The fuel species.
    pub fuel: String,
    /// The inlet of the fresh mixture.
    pub inlet: String,
    /// The average is taken over the part of the run after this fraction
    /// of its time.
    #[serde(default = "default_average_from")]
    pub average_from: f64,
    /// The band the speed must lie in (m/s): the run fails outside it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub range: Option<[f64; 2]>,
}

fn default_average_from() -> f64 {
    0.5
}

/// The chemistry of a run for the report.
#[derive(Debug, Clone, Serialize)]
pub struct Summary {
    /// The mechanism.
    pub mechanism: String,
    /// The heat release of the last step (W).
    pub heat_release: f64,
    /// Integrator steps of all cells over the run, accepted and rejected.
    pub steps: [u64; 2],
    /// The flame speed S_c (m/s), with `[chemistry.flame_speed]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub flame_speed: Option<f64>,
    /// Its band.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub flame_speed_range: Option<[f64; 2]>,
    /// The time window of the average (s).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub flame_speed_window: Option<[f64; 2]>,
    /// The turbulence–chemistry interaction.
    pub interaction: &'static str,
    /// The fine structures of the last renewal (EDC).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fine_structures: Option<FineStats>,
    /// Cells whose fine-structure reactor failed, summed over the renewals.
    pub failed_cells: u64,
    /// Balanced splitting: the cell steps whose forced reactor fell back
    /// to the reactor alone, and all forced cell steps of the run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reactor_fallbacks: Option<[u64; 2]>,
    /// A premixed table (stage H5): the range of the Karlovitz number the
    /// cells read it at in the last renewal.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub karlovitz: Option<[f64; 2]>,
    /// The turbulent flame speed closure of the last renewal (stage H5).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub turbulent_flame_speed: Option<super::table_flow::FlameSpeedStats>,
    /// A table with heat-loss levels (stage F1): the wall heat, the range
    /// of the levels and the cells beyond the last level, last renewal.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub heat_loss: Option<super::table_flow::HeatLossStats>,
}

/// The fine structures of a renewal (EDC).
#[derive(Debug, Clone, Copy, Default, Serialize, PartialEq)]
pub struct FineStats {
    /// Cells with fine structures (turbulent and hot enough).
    pub cells: usize,
    /// Cells with γ* held at `max_fine_fraction`.
    pub clipped: usize,
    /// The smallest and the largest residence time τ* (s).
    pub tau: [f64; 2],
    /// The largest fine-structure fraction γ*.
    pub fraction_max: f64,
}

impl Summary {
    /// The log line of the fine structures (EDC) or the reacting fractions
    /// (PaSR) of the last renewal, if any.
    pub fn fine_structure_line(&self) -> Option<String> {
        let f = self.fine_structures.as_ref()?;
        Some(if self.interaction == "pasr" {
            format!(
                "partially stirred reactor: {} cells, tau* {:.3e} … {:.3e} s, largest \
                 reacting fraction {:.3}",
                f.cells, f.tau[0], f.tau[1], f.fraction_max
            )
        } else {
            format!(
                "fine structures: {} cells, tau* {:.3e} … {:.3e} s, largest gamma* {:.3}, {} \
                 cells at max_fine_fraction",
                f.cells, f.tau[0], f.tau[1], f.fraction_max, f.clipped
            )
        })
    }

    /// The log line of the stretch and of the turbulent flame speed
    /// closure of a premixed table (stage H5), if any.
    pub fn premixed_line(&self) -> Option<String> {
        let ka = self
            .karlovitz
            .map(|[a, b]| format!("Karlovitz number of the cells {a:.3} … {b:.3}"));
        let tfs = self.turbulent_flame_speed.map(|f| {
            format!(
                "turbulent flame speed closure: {} cells, S_T up to {:.3} m/s, S_T/S_L up to {:.2}",
                f.cells, f.largest, f.ratio
            )
        });
        let hl = self.heat_loss.map(|h| {
            format!(
                "heat loss: walls {:.4e} W, levels {:.3} … {:.3}, {} cells beyond the last level",
                h.wall_heat, h.level[0], h.level[1], h.beyond
            )
        });
        let parts: Vec<String> = ka.into_iter().chain(tfs).chain(hl).collect();
        (!parts.is_empty()).then(|| parts.join("; "))
    }

    /// The failure of the flame-speed band, if any.
    pub fn failure(&self) -> Option<String> {
        let (s, [lo, hi]) = (self.flame_speed?, self.flame_speed_range?);
        (!(s >= lo && s <= hi)).then(|| {
            format!("flame speed {s:.4} m/s outside [chemistry.flame_speed] range [{lo}, {hi}]")
        })
    }
}

impl ChemistrySection {
    /// Resolves a mechanism file against the folder of the case file.
    pub fn resolve_paths(&mut self, dir: &std::path::Path) {
        let m = &self.mechanism;
        let file = m.ends_with(".yaml") || m.ends_with(".yml") || m.contains('/');
        if file && std::path::Path::new(m).is_relative() {
            self.mechanism = dir.join(m).to_string_lossy().into_owned();
        }
        if let Some(t) = &self.table
            && std::path::Path::new(t).is_relative()
        {
            self.table = Some(dir.join(t).to_string_lossy().into_owned());
        }
    }

    /// The `[scalars]` entries of a table: mixture fraction, progress.
    pub fn table_scalars(&self) -> (String, String) {
        (
            self.mixture_fraction
                .clone()
                .unwrap_or_else(|| "mixture_fraction".into()),
            self.progress.clone().unwrap_or_else(|| "progress".into()),
        )
    }
}

/// What a reacting flow does not have yet (CHM003).
fn unsupported(key: &str, what: impl std::fmt::Display) -> anyhow::Error {
    diag::err(
        diag::Diagnostic::new(diag::CHEMISTRY_UNSUPPORTED, format!("[chemistry] {what}"))
            .key(key.to_string()),
    )
}

/// The checks of `[chemistry]` (CHM001, CHM003).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let Some(ch) = &case.chemistry else {
        return Ok(());
    };
    let Some(sp) = &case.species else {
        return Err(bad(
            "chemistry",
            "[chemistry] needs the species of its mechanism in [species]",
        ));
    };
    if case.energy.is_none() {
        return Err(bad(
            "chemistry",
            "[chemistry] needs the energy equation ([energy]) for the temperature and the heat \
             release",
        ));
    }
    if !crate::density::wanted(case) {
        return Err(bad(
            "chemistry",
            "[chemistry] needs the variable density ([energy] density = \"variable\"): the \
             density follows the heat release",
        ));
    }
    let laminar = case.turbulence.model == crate::turbulence::TurbulenceModel::Laminar;
    match (ch.interaction, laminar) {
        (Interaction::Laminar, false) => {
            return Err(unsupported(
                "chemistry.interaction",
                "with a turbulence model needs a turbulence–chemistry interaction: \
                 interaction = \"edc\" (eddy dissipation concept), \"pasr\" (partially \
                 stirred reactor), \"edm\" (eddy dissipation model) or \"table\" (a \
                 flamelet table)",
            ));
        }
        (Interaction::Table, _) => table_checks(case, ch)?,
        (Interaction::FlameSpeed, _) => deflagration_checks(case, ch, sp)?,
        (Interaction::Edc | Interaction::Edm | Interaction::Pasr, true) => {
            return Err(unsupported(
                "chemistry.interaction",
                format!(
                    "\"{}\" needs a turbulence model ([turbulence] model): laminar flames take \
                     interaction = \"laminar\"",
                    ch.interaction.name()
                ),
            ));
        }
        _ => {}
    }
    if ch.interaction != Interaction::Table
        && (ch.table.is_some()
            || ch.mixture_fraction.is_some()
            || ch.progress.is_some()
            || !ch.transported.is_empty()
            || ch.enthalpy_deficit.is_some()
            || ch.karlovitz.is_some()
            || ch.progress_source != super::premixed::ProgressSource::Table)
    {
        return Err(bad(
            "chemistry.table",
            "`table`, `mixture_fraction`, `progress`, `transported`, `enthalpy_deficit`, \
             `karlovitz` and `progress_source` belong to interaction = \"table\"",
        ));
    }
    if case.time.is_none() && laminar && ch.interaction != Interaction::Table {
        return Err(unsupported(
            "chemistry",
            "in a steady laminar case: a laminar flame runs in a transient case (a time step \
             splits transport and chemistry); steady reacting flows take a turbulence model \
             and interaction = \"edc\", \"pasr\" or \"edm\"",
        ));
    }
    if ch.interaction != Interaction::FlameSpeed && ch.deflagration.is_some() {
        return Err(bad(
            "chemistry.deflagration",
            "belongs to interaction = \"flame-speed\"",
        ));
    }
    ch.edc.check()?;
    ch.pasr.check()?;
    if ch.interaction != Interaction::Pasr && ch.pasr != PasrSection::default() {
        return Err(bad("chemistry.pasr", "belongs to interaction = \"pasr\""));
    }
    if ch.interaction != Interaction::Edc && ch.edc.constants == EdcConstants::Local {
        return Err(bad(
            "chemistry.edc.constants",
            "\"local\" belongs to interaction = \"edc\"",
        ));
    }
    if ch.update_every == 0 {
        return Err(bad("chemistry.update_every", "must be ≥ 1"));
    }
    if !(ch.relaxation > 0.0 && ch.relaxation <= 1.0) {
        return Err(bad("chemistry.relaxation", "must lie in (0, 1]"));
    }
    if crate::spray::parcels(case) {
        return Err(unsupported(
            "chemistry",
            "with sprays: evaporating and reacting sprays come later (SP5, SF15)",
        ));
    }
    if !(ch.min_temperature >= 0.0 && ch.min_temperature.is_finite()) {
        return Err(bad("chemistry.min_temperature", "must be a number ≥ 0 K"));
    }
    ch.integrator.check()?;
    if let Some(n) = ch.passes {
        if ch.splitting != Splitting::Balanced {
            return Err(bad(
                "chemistry.passes",
                "belongs to splitting = \"balanced\" (the reactor alone, splitting = \"lie\", has \
                 one pass)",
            ));
        }
        if !(1..=3).contains(&n) {
            return Err(bad("chemistry.passes", "must be 1, 2 or 3"));
        }
    }
    if ch.splitting == Splitting::Balanced {
        if ch.interaction != Interaction::Laminar {
            return Err(unsupported(
                "chemistry.splitting",
                "\"balanced\" is for laminar flames (interaction = \"laminar\"): the turbulent \
                 interactions keep the reactions of each step on their own",
            ));
        }
        if crate::compressible::wanted(case) {
            return Err(unsupported(
                "chemistry.splitting",
                "\"balanced\" runs with the low-Mach density; the all-speed form \
                 ([energy] density = \"compressible\") integrates the reactor of each cell at \
                 its own pressure without the transport rate (take splitting = \"lie\" there)",
            ));
        }
    }
    if let Some(f) = &ch.flame_speed {
        if !case.boundary.contains_key(&f.inlet) || !case.boundary_species.contains_key(&f.inlet) {
            return Err(bad(
                "chemistry.flame_speed.inlet",
                format!(
                    "`{}` is not an inlet with [boundary.{}.species]",
                    f.inlet, f.inlet
                ),
            ));
        }
        if !(f.average_from >= 0.0 && f.average_from < 1.0) {
            return Err(bad(
                "chemistry.flame_speed.average_from",
                "must lie in [0, 1)",
            ));
        }
        if let Some([lo, hi]) = f.range
            && !(lo < hi)
        {
            return Err(bad(
                "chemistry.flame_speed.range",
                "needs [low, high] with low < high",
            ));
        }
    }
    let m = Mechanism::load(&ch.mechanism, None)?;
    if ch.interaction == Interaction::Edm {
        ch.edm.check(&m.program(), &m.name)?;
    }
    if ch.flame_speed.is_some() && case.time.is_none() {
        return Err(bad(
            "chemistry.flame_speed",
            "the flame speed is an average over the time of a transient run",
        ));
    }
    let names = crate::species::Resolved::of(sp)?.names;
    let fog = case.fog.as_ref().map(crate::fog::FogSection::liquid);
    let missing: Vec<&str> = m
        .species
        .iter()
        .filter(|s| !names.contains(s))
        .map(String::as_str)
        .collect();
    let extra: Vec<&str> = names
        .iter()
        // (the liquid of a fog takes no part in the reactions, C11)
        .filter(|s| !m.species.contains(s) && fog.as_ref() != Some(*s))
        .map(String::as_str)
        .collect();
    if let Some(f) = &ch.flame_speed
        && !names.contains(&f.fuel)
    {
        return Err(bad(
            "chemistry.flame_speed.fuel",
            format!("`{}` is not a species of [species]", f.fuel),
        ));
    }
    if !missing.is_empty() || !extra.is_empty() {
        return Err(bad(
            "species.names",
            format!(
                "[species] names must be the species of the mechanism `{}`{}{}",
                m.name,
                if missing.is_empty() {
                    String::new()
                } else {
                    format!("; missing: {}", missing.join(", "))
                },
                if extra.is_empty() {
                    String::new()
                } else {
                    format!("; not in the mechanism: {}", extra.join(", "))
                }
            ),
        ));
    }
    Ok(())
}

/// The checks of `interaction = "table"` (stage H2c).
/// The compiled flame-speed closure of a case with `interaction =
/// "flame-speed"` (`None` for the others).
pub(crate) fn deflagration_of(
    case: &crate::case::FlowCase,
) -> Result<Option<super::deflagration::Deflagration>> {
    let (Some(ch), Some(sp)) = (&case.chemistry, &case.species) else {
        return Ok(None);
    };
    let (Some(d), Interaction::FlameSpeed) = (&ch.deflagration, ch.interaction) else {
        return Ok(None);
    };
    let names = crate::species::Resolved::of(sp)?.names;
    let at = |s: &str| names.iter().position(|n| n == s).context("species");
    let cond = case.fluid.conditions();
    Ok(Some(super::deflagration::Deflagration {
        sec: d.clone(),
        t0: d.fresh_temperature.unwrap_or(cond.temperature),
        p0: d.fresh_pressure.unwrap_or(match &case.initial.pressure {
            crate::expr::Scalar::Number(v) if *v > 0.0 => *v,
            _ => cond.pressure,
        }),
        fuel: at("H2")?,
        oxygen: at("O2")?,
        water: at("H2O")?,
    }))
}

/// The checks of `interaction = "flame-speed"` (stage RV4).
fn deflagration_checks(
    case: &crate::case::FlowCase,
    ch: &ChemistrySection,
    sp: &crate::species::SpeciesSection,
) -> Result<()> {
    let Some(d) = &ch.deflagration else {
        return Err(bad(
            "chemistry.deflagration",
            "interaction = \"flame-speed\" needs [chemistry.deflagration] with the \
             `laminar_speed` of the fresh mixture",
        ));
    };
    d.check()?;
    if let Some(d) = &ch.detonation {
        d.check()?;
        if !crate::explicit::wanted(case) {
            return Err(unsupported(
                "chemistry.detonation",
                "a detonation outside the explicit path: add [energy] density = \"compressible\" \
                 and [compressible] method = \"explicit\"",
            ));
        }
    }
    if case.time.is_none() {
        return Err(unsupported(
            "chemistry.interaction",
            "\"flame-speed\" in a steady case: a deflagration runs in a transient case",
        ));
    }
    let names = crate::species::Resolved::of(sp)?.names;
    for s in ["H2", "O2", "H2O"] {
        if !names.iter().any(|n| n == s) {
            return Err(bad(
                "chemistry.interaction",
                format!(
                    "\"flame-speed\" burns hydrogen, H2 + 1/2 O2 -> H2O: `{s}` must be a species of [species]"
                ),
            ));
        }
    }
    Ok(())
}

/// The stretch of the cells and the turbulent flame speed closure
/// (stage H5) against the case and the table.
fn premixed_checks(
    case: &crate::case::FlowCase,
    ch: &ChemistrySection,
    tab: &super::table::Table,
) -> Result<()> {
    use super::premixed::{LaminarSpeed, ProgressSource, Stretch};
    let premixed = tab.header.kind == super::table::TableKind::Premixed;
    let stretched = tab.header.axes.iter().any(|a| a.name == "karlovitz");
    let turbulent = case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar;
    match ch.karlovitz {
        Some(Stretch::Fixed(k)) if !(k.is_finite() && k >= 0.0) => {
            return Err(bad(
                "chemistry.karlovitz",
                format!("the Karlovitz number must be finite and >= 0, not {k}"),
            ));
        }
        Some(_) if !(premixed && stretched) => {
            return Err(bad(
                "chemistry.karlovitz",
                "the table has no stretch axis: build a premixed table with [table] karlovitz",
            ));
        }
        Some(Stretch::Model(_)) if !turbulent => {
            return Err(bad(
                "chemistry.karlovitz",
                "\"turbulent\" takes the stretch of a turbulence model: give [turbulence] a \
                 model or a number here",
            ));
        }
        _ => {}
    }
    let tfs = &ch.turbulent_flame_speed;
    if ch.progress_source == ProgressSource::FlameSpeed {
        if !premixed {
            return Err(bad(
                "chemistry.progress_source",
                "the turbulent flame speed closure needs a premixed table",
            ));
        }
        if !turbulent {
            return Err(bad(
                "chemistry.progress_source",
                "the turbulent flame speed closure needs a turbulence model",
            ));
        }
        if !(tfs.a.is_finite() && tfs.a > 0.0) {
            return Err(bad(
                "chemistry.turbulent_flame_speed.a",
                format!("A must be finite and > 0, not {}", tfs.a),
            ));
        }
        if tfs.laminar_speed == LaminarSpeed::LeadingPoint && !stretched {
            return Err(bad(
                "chemistry.turbulent_flame_speed.laminar_speed",
                "the leading-point speed is the largest speed of stretched flamelets: build the \
                 table with [table] karlovitz",
            ));
        }
    } else if *tfs != super::premixed::TurbulentFlameSpeedSection::default() {
        return Err(bad(
            "chemistry.turbulent_flame_speed",
            "belongs to progress_source = \"flame-speed\"",
        ));
    }
    Ok(())
}

fn table_checks(case: &crate::case::FlowCase, ch: &ChemistrySection) -> Result<()> {
    let Some(path) = &ch.table else {
        return Err(bad(
            "chemistry.table",
            "interaction = \"table\" needs the header file of a flamelet table (`foehn \
             chemistry table`)",
        ));
    };
    if ch.splitting != Splitting::Lie || ch.passes.is_some() {
        return Err(bad(
            "chemistry.splitting",
            "a table has no reactor to split: leave `splitting` and `passes` out",
        ));
    }
    if ch.flame_speed.is_some() && case.time.is_none() {
        return Err(bad(
            "chemistry.flame_speed",
            "the flame speed is an average over the time of a transient run",
        ));
    }
    let (zn, cn) = ch.table_scalars();
    for (key, n) in [
        ("chemistry.mixture_fraction", &zn),
        ("chemistry.progress", &cn),
    ] {
        if !case.scalars.contains_key(n) {
            return Err(bad(
                key,
                format!("the table transports `{n}`: the case needs [scalars.{n}]"),
            ));
        }
    }
    let tab = super::table::Table::load(std::path::Path::new(path))?;
    // the species carried by their own equations (stage H4)
    for (s, n) in &ch.transported {
        if !case.scalars.contains_key(n) {
            return Err(bad(
                "chemistry.transported",
                format!("`{s}` is carried by `{n}`: the case needs [scalars.{n}]"),
            ));
        }
        let v = &tab.header.variables;
        if !v.contains(&format!("production_{s}")) || !v.contains(&format!("destruction_{s}")) {
            return Err(bad(
                "chemistry.transported",
                format!(
                    "the table has no rates of `{s}`: build it with [table] transported_species = [\"{s}\"]"
                ),
            ));
        }
        if [ch.table_scalars().0, ch.table_scalars().1].contains(n) {
            return Err(bad(
                "chemistry.transported",
                format!("`{n}` already carries Z or C of the table"),
            ));
        }
    }
    // the enthalpy deficit of a table with heat-loss levels (stage F1)
    if let Some(n) = &ch.enthalpy_deficit {
        if !case.scalars.contains_key(n) {
            return Err(bad(
                "chemistry.enthalpy_deficit",
                format!("the table reads the enthalpy deficit `{n}`: the case needs [scalars.{n}]"),
            ));
        }
        if [zn.clone(), cn.clone()].contains(n) || ch.transported.values().any(|s| s == n) {
            return Err(bad(
                "chemistry.enthalpy_deficit",
                format!("`{n}` already carries Z, C or a slow species of the table"),
            ));
        }
        if tab.heat_loss_axis().len() < 2 {
            return Err(bad(
                "chemistry.enthalpy_deficit",
                "the table has no heat-loss levels: build it with [table] heat_loss = [0.0, …]",
            ));
        }
    }
    premixed_checks(case, ch, &tab)?;
    let sp = case.species.as_ref().context("species")?;
    let names = crate::species::Resolved::of(sp)?.names;
    let h = &tab.header;
    let missing: Vec<&str> = h
        .species
        .iter()
        .filter(|s| !names.contains(s))
        .map(String::as_str)
        .collect();
    if !missing.is_empty() || names.len() != h.species.len() {
        return Err(bad(
            "species.names",
            format!(
                "[species] names must be the species of the table ({}): {}",
                h.mechanism,
                h.species.join(", ")
            ),
        ));
    }
    let p = case.fluid.conditions().pressure;
    if (p - h.pressure).abs() > 1e-3 * h.pressure {
        return Err(bad(
            "chemistry.table",
            format!(
                "the table was built at {} Pa, the case runs at {p} Pa",
                h.pressure
            ),
        ));
    }
    Ok(())
}

/// The reaction state of a run: the mechanism in the order of the
/// species of the case, and the rows of the reaction log.
pub struct Chemistry {
    /// A premixed table (stage H5): the Karlovitz range and the flame
    /// speed closure of the last renewal.
    premixed: Option<(Option<[f64; 2]>, Option<super::table_flow::FlameSpeedStats>)>,
    /// Stage F1: the heat-loss levels of the last renewal.
    heat_loss: Option<super::table_flow::HeatLossStats>,
    mech: Mechanism,
    /// For each species of the mechanism its index among the species of
    /// the case (closure last).
    to_flow: Vec<usize>,
    settings: kc::Settings,
    min_temperature: f64,
    pressure: f64,
    volume: Vec<f64>,
    /// The turbulence–chemistry interaction (SF3).
    interaction: Interaction,
    edc: EdcSection,
    edm: EdmSection,
    pasr: PasrSection,
    /// The species of the chemical time τ_c (mechanism indices; empty:
    /// every species with Y ≥ 10⁻³), for PaSR and local EDC constants.
    tc_species: Vec<usize>,
    update_every: usize,
    relaxation: f64,
    /// Steady: the rates and slopes held between renewals (R, S_p per
    /// transported species and cell).
    held: Option<Held>,
    /// The reaction of the last step (a rejected step is overwritten by
    /// its repetition).
    pub last: Option<Row>,
    /// Per step: (end time, Δt, net production of the flame-speed fuel).
    fuel: Vec<(f64, f64, f64)>,
    /// The index of the flame-speed fuel among the species of the case.
    fuel_index: Option<usize>,
    /// Integrator steps of the run.
    steps: [u64; 2],
    /// Cells whose fine-structure reactor failed, over the run.
    failed: u64,
    /// The GPU that integrates the cells (`[run] backend` other than
    /// `cpu`); none: the CPU threads.
    gpu: Option<Box<dyn super::device::Device>>,
    /// The coupling of the reactions of a laminar flame to the flow.
    splitting: Splitting,
    /// Balanced splitting: the states and sources of the last steps.
    balance: Balance,
    /// Balanced splitting: cells whose forced reactor failed or left the
    /// physical range and that took the reactor alone in that step, over
    /// the run (the steps after the first [`START_STEPS`]).
    unbalanced: u64,
    /// Those of the current step (a second pass replaces the count of the
    /// first).
    unbalanced_step: u64,
    /// Balanced splitting: the reactor passes of a time step.
    passes: usize,
    /// Balanced splitting: the cells that reacted with a forcing, over the
    /// run (cells × steps, the steps after the first [`START_STEPS`]).
    forced: u64,
    /// Those of the current step (counted once, whichever pass carried
    /// the first forcing).
    forced_step: u64,
    /// The steps reacted since the run began or continued, and the start
    /// time of the last one.
    started: u64,
    step_start: f64,
    /// `interaction = "table"` (stage H2c): the flamelet table of the
    /// cells.
    table: Option<Box<super::table_flow::TableLink>>,
    /// `interaction = "flame-speed"` (stage RV4): the deflagration model.
    deflagration: Option<super::deflagration::Deflagration>,
    /// The fuel source of the last outer iteration (kg/kg/s per cell):
    /// the flame-speed source follows every outer iteration, and the
    /// fuel a cell holds without it is its iterate plus this.
    flame_rf: Vec<f64>,
    /// True at the first outer iteration of a step.
    flame_first: bool,
}

/// Balanced splitting: the share of the forced cell steps that may fall
/// back to the reactor alone before the run ends with the warning CHM002
/// (below it the count is a note of the log and a number of the report).
/// A cell falls back where the front passes it in fewer than about three
/// time steps: the transport of the step before then no longer fits its
/// state and drains radicals below zero (the method does not keep the
/// fractions positive; its authors advise this fallback).
pub const FALLBACK_SHARE: f64 = 1e-4;

/// One step of balanced splitting: its start time and step, and per cell
/// (species of the mechanism, then the temperature) the state at its
/// start and the reaction source the flow took.
#[derive(Debug, Clone)]
struct Record {
    start: f64,
    dt: f64,
    z: Vec<f64>,
    s: Vec<f64>,
}

/// The records of balanced splitting: the step before the current one,
/// and the current one (replaced when a step is taken back and repeated).
#[derive(Debug, Clone, Default)]
struct Balance {
    prev: Option<Record>,
    cur: Option<Record>,
    /// A run continued from a restart file: a step without the record of
    /// the step before (the first one) takes the transport of a flame in
    /// balance, c = −R(z^n).
    restarted: bool,
}

impl Balance {
    /// The forcing c (per cell and value, cell-major) of the step that
    /// starts at `start` from the states `z` at its start: the rate of the
    /// transport over the step before, none without one (the first step of
    /// a run or restart). Moves the current record to the previous one
    /// when the step is a new one.
    fn forcing(&mut self, start: f64, dt: f64, z: &[f64]) -> Option<Vec<f64>> {
        let tol = 1e-9 * dt;
        match &self.cur {
            // the same step again (taken back and repeated): the step
            // before stays the one before
            Some(c) if (c.start - start).abs() <= tol => {}
            Some(c) if c.start < start => self.prev = self.cur.take(),
            Some(_) => {
                self.prev = None;
                self.cur = None;
            }
            None => {}
        }
        let p = self.prev.as_ref()?;
        if (p.start + p.dt - start).abs() > tol.max(1e-9 * p.dt) || p.z.len() != z.len() {
            return None;
        }
        Some(
            z.iter()
                .zip(&p.z)
                .zip(&p.s)
                .map(|((a, b), s)| (a - b) / p.dt - s)
                .collect(),
        )
    }
}

/// The sources of a steady run held between renewals.
#[derive(Debug, Clone)]
struct Held {
    rate: Vec<Vec<f64>>,
    sp: Vec<Vec<f64>>,
}

/// One row of the reaction log.
#[derive(Debug, Clone, Serialize)]
pub struct Row {
    /// The time at the end of the step (s); 0 in a steady run.
    pub time: f64,
    /// The heat release Σ q V (W).
    pub heat_release: f64,
    /// The net production Σ ρ V S per species of the case (kg/s).
    pub production: Vec<f64>,
    /// Accepted and rejected integrator steps over all cells.
    pub steps: [u64; 2],
    /// Cells integrated.
    pub cells: usize,
    /// Cells whose fine-structure reactor failed (EDC).
    pub failed: usize,
    /// The fine structures (EDC).
    pub fine: Option<FineStats>,
}

/// The result of the reactions of one cell.
#[derive(Debug, Clone, Default)]
struct CellOut {
    /// S_u per species of the case (1/s); empty: no reaction.
    su: Vec<f64>,
    /// S_p (≤ 0) per species of the case (1/s), steady runs.
    sp: Vec<f64>,
    /// The heat release per unit density (W/kg).
    heat: f64,
    steps: u32,
    rejected: u32,
    failed: bool,
}

/// Whether the reactions of `interaction` are evaluated on the CPU threads
/// also when the flow runs on a GPU: the eddy dissipation model, the
/// flamelet tables and the flame-speed closure have no stiff integration
/// (no GPU kernel); they take the fields of the step from the device and
/// give their sources back, with the absolute pressure of every cell in
/// the all-speed form.
pub fn on_host(interaction: Interaction) -> bool {
    matches!(
        interaction,
        Interaction::Edm | Interaction::Table | Interaction::FlameSpeed
    )
}

impl Chemistry {
    /// The chemistry of `case`, if it has `[chemistry]`; `volume` are the
    /// cell volumes.
    pub fn of(case: &crate::case::FlowCase, volume: &[f64]) -> Result<Option<Self>> {
        let Some(ch) = &case.chemistry else {
            return Ok(None);
        };
        validate(case)?;
        let mech = Mechanism::load(&ch.mechanism, None)?;
        // the eddy dissipation model runs on the CPU threads (no stiff
        // integration)
        let gpu = if case.run.backend == "cpu" || on_host(ch.interaction) {
            None
        } else {
            Some(super::device::create_gpu(
                &case.run.backend,
                &mech.program(),
                0,
                &case.run.ptx,
            )?)
        };
        let sp = case.species.as_ref().context("species")?;
        let names = crate::species::Resolved::of(sp)?.names;
        let table = match (ch.interaction, &ch.table) {
            (Interaction::Table, Some(path)) => {
                let (zn, cn) = ch.table_scalars();
                Some(Box::new(
                    super::table_flow::TableLink::new(path, zn, cn, &names, &ch.transported)?
                        .with_heat_loss(ch.enthalpy_deficit.clone())?
                        .with_premixed(
                            ch.karlovitz,
                            ch.progress_source,
                            ch.turbulent_flame_speed.clone(),
                        )?,
                ))
            }
            _ => None,
        };
        let to_flow = mech
            .species
            .iter()
            .map(|s| names.iter().position(|n| n == s).context("species"))
            .collect::<Result<Vec<_>>>()?;
        let tc_species = ch
            .pasr
            .species
            .iter()
            .map(|s| {
                mech.species.iter().position(|m| m == s).ok_or_else(|| {
                    bad(
                        "chemistry.pasr.species",
                        format!("`{s}` is not a species of the mechanism `{}`", mech.name),
                    )
                })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Some(Self {
            mech,
            to_flow,
            settings: ch.integrator.settings(),
            min_temperature: ch.min_temperature,
            pressure: case.fluid.conditions().pressure,
            volume: volume.to_vec(),
            interaction: ch.interaction,
            edc: ch.edc.clone(),
            edm: ch.edm.clone(),
            pasr: ch.pasr.clone(),
            tc_species,
            update_every: ch.update_every,
            relaxation: ch.relaxation,
            held: None,
            last: None,
            premixed: None,
            heat_loss: None,
            fuel: Vec::new(),
            fuel_index: ch
                .flame_speed
                .as_ref()
                .and_then(|f| names.iter().position(|n| *n == f.fuel)),
            steps: [0, 0],
            failed: 0,
            gpu,
            splitting: ch.splitting,
            balance: Balance {
                restarted: case.run.restart.is_some(),
                ..Balance::default()
            },
            unbalanced: 0,
            unbalanced_step: 0,
            forced_step: 0,
            started: 0,
            step_start: f64::NAN,
            passes: match ch.splitting {
                Splitting::Balanced => ch.passes.unwrap_or(BALANCED_PASSES),
                Splitting::Lie => 1,
            },
            forced: 0,
            table,
            deflagration: deflagration_of(case)?,
            flame_rf: Vec::new(),
            flame_first: true,
        }))
    }

    /// Before the first step or iteration of a run that does not continue
    /// a restart file: a flamelet table (stage H2c) puts its temperature
    /// and species at the start values of Z and C into the fields.
    pub fn start(&mut self, fl: &mut crate::simplec::Flow) -> Result<()> {
        if let Some(tl) = self.table.as_mut() {
            tl.update(fl, &self.volume, 1.0)?;
            tl.impose(fl)?;
            // the sources and diffusivities at the imposed fields
            tl.update(fl, &self.volume, 1.0)?;
        }
        Ok(())
    }

    /// The mechanism.
    pub fn mechanism(&self) -> &Mechanism {
        &self.mech
    }

    /// The interaction.
    pub fn interaction(&self) -> Interaction {
        self.interaction
    }

    /// Steady runs: renews the reaction sources before outer iteration
    /// `it` (every `update_every` iterations after `first`, the iteration
    /// the run starts from); true when it renewed them.
    pub fn before_iteration(
        &mut self,
        fl: &mut crate::simplec::Flow,
        it: usize,
        first: usize,
    ) -> Result<bool> {
        if self.table.is_some() {
            let due = it
                .saturating_sub(first + 1)
                .is_multiple_of(self.update_every)
                || self.last.is_none();
            if due {
                self.react_table(fl, None, 0.0)?;
            }
            return Ok(due);
        }
        let due = self.held.is_none()
            || it
                .saturating_sub(first + 1)
                .is_multiple_of(self.update_every);
        if due {
            self.react_turbulent(fl, None, 0.0)?;
        }
        Ok(due)
    }

    /// Integrates every cell over `dt` from the current fields and sets
    /// the sources of the step; `time` is the time at the end of the step.
    pub fn react(&mut self, fl: &mut crate::simplec::Flow, dt: f64, time: f64) -> Result<()> {
        if self.table.is_some() {
            return self.react_table(fl, Some(dt), time);
        }
        self.flame_first = true;
        if self.interaction != Interaction::Laminar {
            // (the deflagration of stage RV4 also takes this path)
            return self.react_turbulent(fl, Some(dt), time);
        }
        self.react_laminar(fl, dt, time, false)
    }

    /// Balanced splitting with more than one pass: the reactors of the
    /// step once more from the states at its start, forced by the
    /// transport of this step as its last outer iteration found it, in
    /// place of that of the step before. Called before outer iteration
    /// `k` (2 for the second pass).
    pub fn react_again(
        &mut self,
        fl: &mut crate::simplec::Flow,
        dt: f64,
        time: f64,
        k: usize,
    ) -> Result<()> {
        if k > self.passes() || self.balance.cur.is_none() {
            return Ok(());
        }
        self.react_laminar(fl, dt, time, true)
    }

    /// The reactor passes of a time step (1 without balanced splitting).
    pub fn passes(&self) -> usize {
        if self.interaction == Interaction::Laminar && self.splitting == Splitting::Balanced {
            self.passes
        } else {
            1
        }
    }

    /// Balanced splitting: the cell steps whose forced reactor fell back
    /// to the reactor alone and all forced cell steps of the run.
    pub fn fallbacks(&self) -> Option<[u64; 2]> {
        (self.splitting == Splitting::Balanced).then_some([self.unbalanced, self.forced])
    }

    /// True when more than [`FALLBACK_SHARE`] of the forced cell steps
    /// fell back to the reactor alone.
    fn many_fallbacks(&self) -> bool {
        self.unbalanced as f64 > FALLBACK_SHARE * self.forced as f64
    }

    /// The note of the log on the few forced reactors that fell back to
    /// the reactor alone (up to [`FALLBACK_SHARE`] of the cell steps).
    pub fn fallback_note(&self) -> Option<String> {
        (self.unbalanced > 0 && !self.many_fallbacks()).then(|| {
            format!(
                "balanced splitting: {} of {} cell steps took the reactor alone (their forced \
                 reactor did not reach the end of the step or ended below zero; share {:.1e}, \
                 a warning above {:.0e})",
                self.unbalanced,
                self.forced,
                self.unbalanced as f64 / self.forced as f64,
                FALLBACK_SHARE
            )
        })
    }

    /// The finding of the cells whose reactor failed: the forced reactors
    /// of balanced splitting (more than [`FALLBACK_SHARE`] of the cell
    /// steps) or the fine-structure reactors.
    pub fn finding(&self) -> Option<diag::Diagnostic> {
        if self.unbalanced > 0 && self.many_fallbacks() {
            return Some(
                diag::Diagnostic::new(
                    diag::CHEMISTRY_INTEGRATOR,
                    format!(
                        "the reactor forced by the transport (splitting = \"balanced\") did not \
                         reach the end of the step, or ended with a mass fraction below zero, in \
                         {} of {} cell steps ({:.1e} of them); those cells took the reactor alone \
                         in that step (splitting = \"lie\"). The front passes a cell in too few \
                         time steps: use a smaller time step",
                        self.unbalanced,
                        self.forced,
                        self.unbalanced as f64 / self.forced as f64
                    ),
                )
                .key("chemistry.splitting"),
            );
        }
        (self.failed > 0).then(|| {
            diag::Diagnostic::new(
                diag::CHEMISTRY_FINE_STRUCTURES,
                format!(
                    "the fine-structure reactor failed {} times over the run (cells × renewals); \
                     those cells kept the rates of their last renewal (steady) or got no \
                     reaction source in that step (transient)",
                    self.failed
                ),
            )
            .key("chemistry.integrator")
        })
    }

    /// The reactions of a turbulent flame (SF3) from the current fields:
    /// over the step `dt` of a transient run, or the renewal of the held
    /// sources of a steady one (`dt` none, `time` the outer iteration).
    /// The table at the state of the cells (stage H2c): sources,
    /// diffusivities, species and temperatures of the next outer
    /// iteration. `dt` is the step of a transient run (the burning rate is
    /// recorded once per step, at its last renewal).
    fn react_table(
        &mut self,
        fl: &mut crate::simplec::Flow,
        dt: Option<f64>,
        time: f64,
    ) -> Result<()> {
        let tl = self.table.as_mut().context("table")?;
        // a steady run moves the temperatures and species towards the
        // table's by `relaxation` per renewal
        let a = if dt.is_some() { 1.0 } else { self.relaxation };
        let u = tl.update(fl, &self.volume, a)?;
        self.premixed = (u.karlovitz.is_some() || u.flame_speed.is_some())
            .then_some((u.karlovitz, u.flame_speed));
        self.heat_loss = u.heat_loss;
        if let Some(dt) = dt {
            // one entry per step: the last renewal of the step replaces
            // the earlier ones
            if self
                .fuel
                .last()
                .is_some_and(|r| (r.0 - time).abs() <= 1e-12 * time.abs().max(1.0))
            {
                self.fuel.pop();
            }
            self.fuel.push((time, dt, -u.burning));
        }
        self.last = Some(Row {
            time,
            heat_release: u.heat_release,
            production: u.production,
            steps: [0, 0],
            cells: self.volume.len(),
            failed: 0,
            fine: None,
        });
        Ok(())
    }

    fn react_turbulent(
        &mut self,
        fl: &mut crate::simplec::Flow,
        dt: Option<f64>,
        time: f64,
    ) -> Result<()> {
        let p = fl.density.as_ref().map_or(self.pressure, |d| d.p0);
        // the all-speed form (step 33, stage AS7): the absolute pressure of
        // each cell
        let p_cell = fl.compressible_cell_pressure();
        let sc = fl.scalars.as_ref().context("scalars")?;
        let link = sc.species().context("species")?;
        let t = sc.temperature(fl.dev.as_mut())?.context("energy")?;
        let (k, eps) = match fl.turbulence.as_ref() {
            Some(tm) => tm.k_and_epsilon(fl.dev.as_mut())?,
            // a laminar deflagration (stage RV4)
            None if self.interaction == Interaction::FlameSpeed => {
                let nc = self.volume.len();
                (vec![0.0; nc], vec![0.0; nc])
            }
            None => anyhow::bail!("turbulence"),
        };
        let n = self.mech.len();
        let nflow = link.res.names.len();
        let transported = nflow - 1;
        let nc = self.volume.len();
        let y = &link.y_cell;
        let h_flow: Vec<&foehncraft_kernels::species::Species> = link.res.data.iter().collect();
        let rho: Vec<f64> = (0..nc).map(|c| fl.phys.rho_at(c)).collect();
        // the viscosity of a cell: the mean of its faces
        let mu: Vec<f64> = match fl.phys.mu_face.as_deref() {
            Some(mf) => {
                let d = &fl.disc;
                let (mut sum, mut cnt) = (vec![0.0; nc], vec![0u32; nc]);
                for (f, &m) in mf.iter().enumerate().take(d.n_faces) {
                    let o = d.owner[f] as usize;
                    if o < nc {
                        sum[o] += m;
                        cnt[o] += 1;
                    }
                    // (a periodic face stands once on each side of its pair)
                    if f < d.periodic.min(d.n_interior) {
                        let nb = d.neighbour[f] as usize;
                        if nb < nc {
                            sum[nb] += m;
                            cnt[nb] += 1;
                        }
                    }
                }
                sum.iter()
                    .zip(&cnt)
                    .map(|(s, &c)| s / f64::from(c.max(1)))
                    .collect()
            }
            None => vec![fl.phys.mu; nc],
        };
        let tmin = self.min_temperature;
        let map = &self.to_flow;
        let nz = n + 1;
        let mut state = vec![0.0; nc * nz];
        // with the liquid of a fog among the species (C11) the reacting
        // gas is only a part of the mass of a cell: its share per cell
        let mut share = (nflow > n).then(|| vec![1.0; nc]);
        // the mean state of each cell: the mass fractions clipped at zero
        // and scaled to sum to 1 (an undershoot of the transport is no
        // mixture of its own)
        for (c, z) in state.chunks_mut(nz).enumerate() {
            for (kk, &j) in map.iter().enumerate() {
                z[kk] = y[j][c].max(0.0);
            }
            let sum = z[..n].iter().exact_sum();
            if sum > 0.0 {
                z[..n].iter_mut().for_each(|v| *v /= sum);
            }
            z[n] = t[c];
            if let Some(g) = share.as_mut() {
                g[c] = sum.min(1.0);
            }
        }
        let hot = |c: usize| t[c] >= tmin && t[c] > 0.0;
        // h_i(T) per kg of species j of the case at the temperature of c
        let h_of = |j: usize, c: usize| {
            let sp = h_flow[j];
            sp.h_over_rt(t[c]) * foehncraft_kernels::species::R * t[c] / sp.molar_mass
        };
        let mut fine = None;
        let mut fields: Vec<(String, Vec<f64>)> = Vec::new();
        let out: Vec<CellOut> = match self.interaction {
            Interaction::Edc | Interaction::Pasr => {
                let pasr = self.interaction == Interaction::Pasr;
                // the chemical time of each hot cell from the formation
                // rates of its mean state (PaSR and the local EDC
                // constants, stage H3)
                let tc: Option<Vec<f64>> = (pasr || self.edc.constants == EdcConstants::Local)
                    .then(|| {
                        let prog = self.mech.program();
                        let active = &self.tc_species;
                        (0..nc)
                            .into_par_iter()
                            .map_init(
                                || (vec![0.0; nz], vec![0.0; kc::rhs_work_len(n)]),
                                |(f, work), c| {
                                    if !hot(c) {
                                        return f64::INFINITY;
                                    }
                                    let pc = p_cell.as_deref().map_or(p, |pc| pc[c]);
                                    super::edc::chemical_time(
                                        &prog,
                                        pc,
                                        &state[c * nz..(c + 1) * nz],
                                        active,
                                        f,
                                        work,
                                    )
                                },
                            )
                            .collect()
                    });
                let fs: Vec<Option<super::edc::FineStructure>> = (0..nc)
                    .map(|c| {
                        if !hot(c) {
                            return None;
                        }
                        let tcc = tc.as_ref().map_or(f64::INFINITY, |t| t[c]);
                        if pasr {
                            super::edc::pasr(&self.pasr, k[c], eps[c], tcc)
                        } else {
                            super::edc::fine_structure_at(
                                &self.edc,
                                mu[c] / rho[c],
                                k[c],
                                eps[c],
                                tcc,
                            )
                        }
                    })
                    .collect();
                let taus: Vec<f64> = fs.iter().map(|f| f.map_or(0.0, |f| f.tau)).collect();
                let start = state.clone();
                let mut stats = vec![kc::Stats::default(); nc];
                let set = self.settings;
                // the all-speed form (step 33, stage AS7): every cell at
                // its own pressure, on the GPU too (G7)
                let l = super::device::Launch {
                    p_cell: p_cell.as_deref(),
                    dt_cell: Some(&taus),
                    ..super::device::Launch::new(p, 0.0, tmin, &set)
                };
                match self.gpu.as_mut() {
                    Some(g) => g.react(&l, &mut state, &mut stats)?,
                    None => super::device::react_cpu_launch(
                        &self.mech.program(),
                        &l,
                        &mut state,
                        &mut stats,
                    ),
                }
                let mut st = FineStats {
                    tau: [f64::INFINITY, 0.0],
                    ..FineStats::default()
                };
                for f in fs.iter().flatten() {
                    st.cells += 1;
                    st.clipped += usize::from(f.clipped);
                    st.tau = [st.tau[0].min(f.tau), st.tau[1].max(f.tau)];
                    st.fraction_max = st.fraction_max.max(f.fraction);
                }
                if st.cells == 0 {
                    st.tau = [0.0, 0.0];
                }
                fine = Some(st);
                let (frac_name, time_name) = if pasr {
                    ("reacting_fraction", "residence_time")
                } else {
                    ("fine_structure_fraction", "fine_structure_time")
                };
                fields.push((
                    frac_name.into(),
                    fs.iter().map(|f| f.map_or(0.0, |f| f.fraction)).collect(),
                ));
                fields.push((time_name.into(), taus.clone()));
                if pasr {
                    // τ_mix = C_mix k/ε of the reacting cells
                    let cm = self.pasr.c_mix;
                    fields.push((
                        "mixing_time".into(),
                        (0..nc)
                            .map(|c| fs[c].map_or(0.0, |_| cm * k[c] / eps[c]))
                            .collect(),
                    ));
                }
                if let Some(tc) = &tc {
                    // ∞ where nothing reacts: written as 0
                    fields.push((
                        "chemical_time".into(),
                        tc.iter()
                            .map(|&v| if v.is_finite() { v } else { 0.0 })
                            .collect(),
                    ));
                }
                (0..nc)
                    .into_par_iter()
                    .map(|c| {
                        let Some(f) = fs[c] else {
                            return CellOut::default();
                        };
                        let s = stats[c];
                        if s.status != 0 {
                            return CellOut {
                                steps: s.steps,
                                rejected: s.rejected,
                                failed: true,
                                ..CellOut::default()
                            };
                        }
                        let z = &state[c * nz..(c + 1) * nz];
                        // a fine-structure state outside its range (a mass
                        // fraction below −10⁻⁶, a temperature outside the
                        // data of the species) counts as a failure
                        if z[..n].iter().any(|v| !(*v >= -1e-6)) || !(z[n] > 200.0 && z[n] < 6000.0)
                        {
                            return CellOut {
                                steps: s.steps,
                                rejected: s.rejected,
                                failed: true,
                                ..CellOut::default()
                            };
                        }
                        // Y* − Y per species of the case
                        let mut dy = vec![0.0; nflow];
                        for (kk, &j) in map.iter().enumerate() {
                            dy[j] = z[kk] - start[c * nz + kk];
                        }
                        let (su, sp, heat) = match dt {
                            // the exact increment of dY/dt = κ (Y* − Y) over
                            // the step with Y* held
                            Some(dt) => {
                                let g = -(-f.kappa * dt).exp_m1();
                                let inc: Vec<f64> = dy.iter().map(|d| g * d).collect();
                                let dh: f64 = (0..nflow).map(|j| -h_of(j, c) * inc[j]).exact_sum();
                                (inc.iter().map(|d| d / dt).collect(), Vec::new(), dh / dt)
                            }
                            // R = κ (Y* − Y): Y* of the state of the
                            // renewal held, −κ on the diagonal of every
                            // species (the Picard form); the heat is that of
                            // the fine-structure reaction of that state
                            None => {
                                let dh: f64 = (0..nflow).map(|j| -h_of(j, c) * dy[j]).exact_sum();
                                let mut su = vec![0.0; nflow];
                                for (kk, &j) in map.iter().enumerate() {
                                    su[j] = f.kappa * z[kk];
                                }
                                (su, vec![-f.kappa; nflow], f.kappa * dh)
                            }
                        };
                        CellOut {
                            su,
                            sp,
                            heat,
                            steps: s.steps,
                            rejected: s.rejected,
                            failed: false,
                        }
                    })
                    .collect()
            }
            Interaction::Edm => {
                let prog = self.mech.program();
                let edm = &self.edm;
                let wk: Vec<f64> = self
                    .mech
                    .program()
                    .species
                    .iter()
                    .map(|s| s.molar_mass)
                    .collect();
                (0..nc)
                    .into_par_iter()
                    .map_init(
                        || {
                            (
                                vec![0.0; n],
                                vec![0.0; super::edc::edm_work_len(n)],
                                vec![0.0; n],
                            )
                        },
                        |(w, work, conc), c| {
                            if !hot(c) || !(k[c] > 0.0 && eps[c] > 0.0) {
                                return CellOut::default();
                            }
                            let z = &state[c * nz..(c + 1) * nz];
                            super::edc::edm_rates(
                                &prog,
                                edm,
                                p,
                                t[c],
                                &z[..n],
                                eps[c] / k[c],
                                w,
                                work,
                            );
                            let (rk, _) = kc::concentrations(prog.species, p, t[c], &z[..n], conc);
                            // dY/dt per species of the case
                            let mut s = vec![0.0; nflow];
                            for (kk, &j) in map.iter().enumerate() {
                                s[j] = wk[kk] * w[kk] / rk;
                            }
                            match dt {
                                Some(dt) => {
                                    // one factor for the cell: no species
                                    // below zero within the step
                                    let mut f: f64 = 1.0;
                                    for kk in 0..n {
                                        if w[kk] < 0.0 {
                                            f = f.min(conc[kk] / (-w[kk] * dt));
                                        }
                                    }
                                    let f = f.max(0.0);
                                    let su: Vec<f64> = s.iter().map(|v| f * v).collect();
                                    let dh: f64 =
                                        (0..nflow).map(|j| -h_of(j, c) * su[j]).exact_sum();
                                    CellOut {
                                        su,
                                        heat: dh,
                                        ..CellOut::default()
                                    }
                                }
                                None => {
                                    let dh: f64 =
                                        (0..nflow).map(|j| -h_of(j, c) * s[j]).exact_sum();
                                    let mut su = vec![0.0; nflow];
                                    let mut sp = vec![0.0; nflow];
                                    for j in 0..nflow {
                                        if s[j] >= 0.0 {
                                            su[j] = s[j];
                                        } else {
                                            sp[j] = s[j] / y[j][c].max(1e-12);
                                        }
                                    }
                                    CellOut {
                                        su,
                                        sp,
                                        heat: dh,
                                        ..CellOut::default()
                                    }
                                }
                            }
                        },
                    )
                    .collect()
            }
            Interaction::FlameSpeed => {
                let dm = self
                    .deflagration
                    .as_ref()
                    .context("[chemistry.deflagration]")?;
                let dt = dt.context("a deflagration runs in a transient case")?;
                let (jf, jo, jw) = (dm.fuel, dm.oxygen, dm.water);
                let mw: Vec<f64> = h_flow.iter().map(|s| s.molar_mass).collect();
                let cvals: Vec<f64> = (0..nc)
                    .map(|c| super::deflagration::progress(y[jf][c], y[jo][c], y[jw][c]))
                    .collect();
                let grad = super::table_flow::gradient(&fl.disc, &cvals);
                let cc = &fl.disc.cell_centroid;
                let p_of = |c: usize| p_cell.as_deref().map_or(p, |pc| pc[c]);
                let mut speed = vec![0.0; nc];
                let mut progress_field = cvals.clone();
                if self.flame_first || self.flame_rf.len() != nc {
                    self.flame_rf = vec![0.0; nc];
                }
                let rf_prev = &self.flame_rf;
                let out: Vec<CellOut> = (0..nc)
                    .into_par_iter()
                    .map(|c| {
                        let (fu, ou, fb) =
                            super::deflagration::fresh_and_burnt(y[jf][c], y[jo][c], y[jw][c]);
                        let g = grad[c];
                        let gn = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
                        let room = (y[jf][c] + rf_prev[c] * dt).max(0.0) - fb;
                        if fu - fb <= 1e-9 || gn <= 0.0 || room <= 0.0 {
                            return (CellOut::default(), 0.0);
                        }
                        // Σ Y/M of the fresh gas: the other species as
                        // they are, the fuel and the oxygen fresh
                        let mut inv_m = fu / mw[jf] + ou / mw[jo];
                        for j in 0..nflow {
                            if j != jf && j != jo && j != jw {
                                inv_m += y[j][c].max(0.0) / mw[j];
                            }
                        }
                        let xi = dm.wrinkling([cc.x[c], cc.y[c], cc.z[c]]);
                        let (sb, rho_u, _) = dm.speed(p_of(c), inv_m, xi, k[c], eps[c]);
                        // kg of fuel per m³ and s, at most half of what
                        // the cell holds above its burnt state within the
                        // step: the source is held over the step while the
                        // transport moves fuel too, and a cell that burnt
                        // all of it overdrew its fuel below zero (2 % of
                        // the fuel of a closed box, +1.8 % on its end
                        // pressure)
                        let w = (rho_u * sb * gn * (fu - fb))
                            .min(super::deflagration::STEP_SHARE * rho[c] * room / dt);
                        if !(w.is_finite() && w > 0.0) {
                            return (CellOut::default(), sb);
                        }
                        let rf = w / rho[c];
                        let mut su = vec![0.0; nflow];
                        su[jf] = -rf;
                        su[jo] = -rf * 0.5 * mw[jo] / mw[jf];
                        su[jw] = rf * mw[jw] / mw[jf];
                        let dh: f64 = (0..nflow).map(|j| -h_of(j, c) * su[j]).exact_sum();
                        (
                            CellOut {
                                su,
                                heat: dh,
                                ..CellOut::default()
                            },
                            sb,
                        )
                    })
                    .collect::<Vec<_>>()
                    .into_iter()
                    .enumerate()
                    .map(|(c, (o, sb))| {
                        speed[c] = sb;
                        o
                    })
                    .collect();
                self.flame_rf = out
                    .iter()
                    .map(|o| if o.su.is_empty() { 0.0 } else { -o.su[jf] })
                    .collect();
                progress_field
                    .iter_mut()
                    .for_each(|v| *v = v.clamp(0.0, 1.0));
                fields.push(("burning_speed".into(), speed));
                fields.push(("reaction_progress".into(), progress_field));
                out
            }
            Interaction::Laminar | Interaction::Table => {
                unreachable!("laminar flames take react_laminar, tables react_table")
            }
        };
        // the sources of the transported species and the heat (W/m³)
        let mut su = vec![vec![0.0; nc]; transported];
        let mut sp = vec![vec![0.0; nc]; transported];
        let mut heat = vec![0.0; nc];
        let (mut steps, mut rejected, mut cells, mut failed) = (0u64, 0u64, 0usize, 0usize);
        for (c, o) in out.iter().enumerate() {
            steps += u64::from(o.steps);
            rejected += u64::from(o.rejected);
            if o.failed {
                failed += 1;
            }
            if o.su.is_empty() {
                continue;
            }
            cells += 1;
            for j in 0..transported {
                su[j][c] = o.su[j];
                if !o.sp.is_empty() {
                    sp[j][c] = o.sp[j];
                }
            }
            heat[c] = rho[c] * o.heat;
            if let Some(g) = &share {
                su.iter_mut().for_each(|s| s[c] *= g[c]);
                heat[c] *= g[c];
            }
        }
        // steady: the rate at the state of the renewal, R = S_u + S_p Y, and
        // the slope relaxed against those held, then split again at this
        // state (S_u = R − S_p Y ≥ 0; a sink beyond goes on the diagonal):
        // relaxing S_u itself would pull a cell back towards the fine
        // structures of an older iterate
        if dt.is_none() {
            let a = self.relaxation;
            let mut rate = vec![vec![0.0; nc]; transported];
            let mut slope = vec![vec![0.0; nc]; transported];
            for j in 0..transported {
                for c in 0..nc {
                    let yc = y[j][c];
                    let (mut r, mut p) = (su[j][c] + sp[j][c] * yc, sp[j][c]);
                    if !hot(c) {
                        // a cell below `min_temperature` does not react: it
                        // drops the rates it held at once instead of letting
                        // them relax away (a held rate goes on releasing its
                        // heat in a cell that has cooled, which drove the
                        // start of a steady flame to swing to negative
                        // temperatures)
                        (r, p) = (0.0, 0.0);
                    } else if let Some(h) = self.held.as_ref() {
                        if out[c].failed {
                            // a cell whose reactor failed keeps its rates
                            (r, p) = (h.rate[j][c], h.sp[j][c]);
                        } else {
                            r = h.rate[j][c] + a * (r - h.rate[j][c]);
                            p = h.sp[j][c] + a * (p - h.sp[j][c]);
                        }
                    }
                    rate[j][c] = r;
                    slope[j][c] = p;
                    let u = r - p * yc;
                    if u >= 0.0 {
                        (su[j][c], sp[j][c]) = (u, p);
                    } else {
                        su[j][c] = 0.0;
                        sp[j][c] = if yc > 1e-12 { r / yc } else { p };
                    }
                }
            }
            self.held = Some(Held { rate, sp: slope });
        }
        // steady: the heat release linear in the transported species,
        // q = −ρ Σ_j (h_j − h_N)(S_u,j + S_p,j Y_j) with h at the temperature
        // of the renewal and N the closure (which takes the rest), taken
        // with the mass fractions of each refresh of the energy; reported
        // here at the state of the renewal
        let linear = dt.is_none().then(|| {
            let mut a = vec![0.0; nc];
            let mut b = vec![vec![0.0; nc]; transported];
            for c in 0..nc {
                let hn = h_of(transported, c);
                let mut s = 0.0;
                for j in 0..transported {
                    let dh = -rho[c] * (h_of(j, c) - hn);
                    s += dh * su[j][c];
                    b[j][c] = dh * sp[j][c];
                }
                a[c] = s;
                heat[c] = s + (0..transported).map(|j| b[j][c] * y[j][c]).sum::<f64>();
            }
            (a, b)
        });
        // the net production at the state of the renewal, S_u + S_p Y; the
        // closure species takes the rest
        let mut production: Vec<f64> = (0..transported)
            .map(|j| {
                (0..nc)
                    .map(|c| rho[c] * self.volume[c] * (su[j][c] + sp[j][c] * y[j][c]))
                    .exact_sum()
            })
            .collect();
        production.push(-production.iter().exact_sum());
        let heat_release = (0..nc).map(|c| heat[c] * self.volume[c]).exact_sum();
        if let Some(t) = dt {
            let start = time - t;
            while self.fuel.last().is_some_and(|r| r.0 > start + 1e-9 * t) {
                self.fuel.pop();
            }
            if let Some(i) = self.fuel_index {
                self.fuel.push((time, t, production[i]));
            }
        }
        self.steps[0] += steps;
        self.steps[1] += rejected;
        self.failed += failed as u64;
        self.last = Some(Row {
            time,
            heat_release,
            production,
            steps: [steps, rejected],
            cells,
            failed,
            fine,
        });
        fields.insert(0, ("heat_release_rate".into(), heat.clone()));
        fl.phys.reaction_fields = Some(std::sync::Arc::new(fields));
        let sc = fl.scalars.as_mut().context("scalars")?;
        match dt {
            Some(_) => sc.set_reaction(fl.dev.as_mut(), su, heat),
            None => {
                sc.set_reaction_with(fl.dev.as_mut(), su, Some(sp), heat)?;
                let (a, b) = linear.context("linear heat")?;
                sc.set_reaction_heat_linear(a, b)
            }
        }
    }

    /// A laminar flame (SF2b): every cell integrated over `dt` from the
    /// current fields, the sources of the step.
    fn react_laminar(
        &mut self,
        fl: &mut crate::simplec::Flow,
        dt: f64,
        time: f64,
        again: bool,
    ) -> Result<()> {
        let p = fl.density.as_ref().map_or(self.pressure, |d| d.p0);
        // the all-speed form (step 33, stage AS7): the absolute pressure of
        // each cell
        let p_cell = fl.compressible_cell_pressure();
        let sc = fl.scalars.as_ref().context("scalars")?;
        let link = sc.species().context("species")?;
        let t = sc.temperature(fl.dev.as_mut())?.context("energy")?;
        let n = self.mech.len();
        let nflow = link.res.names.len();
        let nc = self.volume.len();
        let y = &link.y_cell;
        let h_flow: Vec<&foehncraft_kernels::species::Species> = link.res.data.iter().collect();
        let set = self.settings;
        let tmin = self.min_temperature;
        let map = &self.to_flow;
        // the states (Y, T) of all cells, cell-major. Lie splitting takes
        // Y ≥ 0. Balanced splitting takes the mass fractions as the flow
        // holds them: the transport of a step is then exactly the change of
        // the flow less its source, and a species that an earlier step
        // overdrew is repaid by the reactions within the step (their
        // reverse rates), where a start clipped at zero hides the debt
        // from them and the forcing forgets it only over many steps
        let nz = n + 1;
        let balanced = self.splitting == Splitting::Balanced;
        let mut state = vec![0.0; nc * nz];
        for (c, z) in state.chunks_mut(nz).enumerate() {
            for (k, &j) in map.iter().enumerate() {
                z[k] = if balanced { y[j][c] } else { y[j][c].max(0.0) };
            }
            z[n] = t[c];
        }
        let mut stats = vec![kc::Stats::default(); nc];
        let start = time - dt;
        if !again {
            // a new step (not one taken back and repeated)
            if !((self.step_start - start).abs() <= 1e-9 * dt) {
                self.started += 1;
                self.step_start = start;
            }
            self.forced_step = 0;
        }
        // the start-up steps are not counted
        let counted = self.started > START_STEPS;
        // balanced splitting: the states at the start of the step, and the
        // transport rate of the last step per cell (none in the first step)
        let mut z0 = balanced.then(|| state.clone());
        let mut forcing = if again {
            // the second pass: the transport of this step so far, the
            // change of the iterate over the step less the source it took,
            // and the reactors from the states at the start of the step
            let cur = self.balance.cur.as_ref().context("the first pass")?;
            let c: Vec<f64> = state
                .iter()
                .zip(&cur.z)
                .zip(&cur.s)
                .map(|((a, b), s)| (a - b) / dt - s)
                .collect();
            state.copy_from_slice(&cur.z);
            z0 = Some(cur.z.clone());
            Some(c)
        } else if balanced {
            self.balance.forcing(start, dt, &state)
        } else {
            None
        };
        let prog = self.mech.program();
        // the first step after a restart has no record of the step before:
        // it takes the transport that balances the reactions at the state
        // of the restart, c = −R(z^n) (a steady flame; the first step of a
        // new run takes the reactor alone)
        if balanced && !again && forcing.is_none() && self.balance.restarted {
            let mut c = vec![0.0; nc * nz];
            c.par_chunks_mut(nz)
                .zip(state.par_chunks(nz))
                .for_each_init(
                    || vec![0.0; kc::rhs_work_len(n)],
                    |work, (f, z)| {
                        if z[n] >= tmin && z[n] > 0.0 && kc::reactor_rhs(&prog, p, z, f, None, work)
                        {
                            for v in f.iter_mut() {
                                *v = -*v;
                            }
                        } else {
                            f.fill(0.0);
                        }
                    },
                );
            forcing = Some(c);
        }
        // the all-speed form (step 33, stage AS7): every cell at its own
        // pressure (balanced splitting is refused there, CHM003); the GPU
        // takes the pressure of each cell and the forcing too (G7)
        if forcing.is_some() && counted && self.forced_step == 0 {
            self.forced_step = nc as u64;
            self.forced += nc as u64;
        }
        let l = super::device::Launch {
            p_cell: p_cell.as_deref(),
            forcing: forcing.as_deref(),
            ..super::device::Launch::new(p, dt, tmin, &set)
        };
        match self.gpu.as_mut() {
            Some(g) => g.react(&l, &mut state, &mut stats)?,
            None => super::device::react_cpu_launch(&prog, &l, &mut state, &mut stats),
        }
        // the state each reactor started from: that of the flow where it
        // was forced, with Y ≥ 0 where it ran alone (the kernel clips there)
        let mut base = z0.clone();
        if let (Some(b), None) = (base.as_mut(), forcing.as_ref()) {
            for z in b.chunks_mut(nz) {
                for v in &mut z[..n] {
                    *v = v.max(0.0);
                }
            }
        }
        // a cell whose forced reactor failed, or left the physical range,
        // takes the reactor alone from Y ≥ 0: the constant forcing took
        // more of a species than the cell holds and makes (a mass fraction
        // that ends below zero and below its start), and the rates of
        // negative concentrations have no meaning there (a reaction of
        // second order in a negative species runs away)
        if let (Some(f), Some(base)) = (forcing.as_mut(), base.as_mut()) {
            let mut work = Vec::new();
            let failed: Vec<usize> = (0..nc)
                .filter(|&c| {
                    let cell = c * nz..c * nz + n;
                    stats[c].status != 0 || overdrawn(&state[cell.clone()], &base[cell])
                })
                .collect();
            // the count of the step is that of its last pass
            if again {
                self.unbalanced -= self.unbalanced_step;
            }
            self.unbalanced_step = if counted { failed.len() as u64 } else { 0 };
            self.unbalanced += self.unbalanced_step;
            for c in failed {
                work.resize(kc::work_len(n), 0.0);
                let z = &mut state[c * nz..(c + 1) * nz];
                let b = &mut base[c * nz..(c + 1) * nz];
                for v in &mut b[..n] {
                    *v = v.max(0.0);
                }
                z.copy_from_slice(b);
                stats[c] = kc::react_cell(&prog, p, z, dt, &set, tmin, &mut work);
                f[c * nz..(c + 1) * nz].fill(0.0);
            }
        } else {
            self.unbalanced_step = 0;
        }
        let fc = forcing.as_deref();
        // per cell: (ΔY per flow species, heat release W/m³ per unit ρ,
        // steps, rejected, status); a cell that did not react has no ΔY;
        // balanced splitting takes the transport c Δt out of the change of
        // the reactor
        let out: Vec<(Vec<f64>, f64, u32, u32, u32)> = (0..nc)
            .into_par_iter()
            .map(|c| {
                // the state the reactor started from (a second pass reads
                // the fields of its first outer iteration)
                let from = base.as_ref().map(|z| &z[c * nz..(c + 1) * nz]);
                let tc = from.map_or(t[c], |z| z[n]);
                if !(tc >= tmin) || !(tc > 0.0) {
                    return (Vec::new(), 0.0, 0, 0, 0);
                }
                let z = &state[c * nz..(c + 1) * nz];
                let mut dy = vec![0.0; nflow];
                for (k, &j) in map.iter().enumerate() {
                    let ct = fc.map_or(0.0, |f| f[c * nz + k] * dt);
                    dy[j] = z[k] - from.map_or(y[j][c].max(0.0), |z| z[k]) - ct;
                }
                // −Σ h_i(T) ΔY_i, h_i = (h/RT)_i R T / W_i (J/kg)
                let dh: f64 = (0..nflow)
                    .map(|j| {
                        let sp = h_flow[j];
                        -sp.h_over_rt(tc) * foehncraft_kernels::species::R * tc / sp.molar_mass
                            * dy[j]
                    })
                    .exact_sum();
                let st = stats[c];
                (dy, dh, st.steps, st.rejected, st.status)
            })
            .collect();
        if let Some(c) = out.iter().position(|o| o.4 != 0) {
            return Err(diag::err(
                diag::Diagnostic::new(
                    diag::CHEMISTRY_INTEGRATOR,
                    format!(
                        "the chemistry of cell {c} (T = {:.1} K) did not reach the end of the \
                         time step {dt:.3e} s ({})",
                        t[c],
                        if out[c].4 == 1 {
                            "too many steps"
                        } else {
                            "the step became too small"
                        }
                    ),
                )
                .key("chemistry.integrator"),
            ));
        }
        let rho: Vec<f64> = (0..nc).map(|c| fl.phys.rho_at(c)).collect();
        let transported = nflow - 1;
        let mut src = vec![vec![0.0; nc]; transported];
        let mut heat = vec![0.0; nc];
        let (mut steps, mut rejected, mut cells) = (0u64, 0u64, 0usize);
        for (c, (dy, dh, s, r, _)) in out.iter().enumerate() {
            if dy.is_empty() {
                continue;
            }
            cells += 1;
            steps += u64::from(*s);
            rejected += u64::from(*r);
            for (j, row) in src.iter_mut().enumerate() {
                row[c] = dy[j] / dt;
            }
            heat[c] = rho[c] * dh / dt;
        }
        let production: Vec<f64> = (0..nflow)
            .map(|j| {
                (0..nc)
                    .map(|c| match out[c].0.get(j) {
                        Some(d) => rho[c] * self.volume[c] * d / dt,
                        None => 0.0,
                    })
                    .exact_sum()
            })
            .collect();
        let heat_release = (0..nc).map(|c| heat[c] * self.volume[c]).exact_sum();
        // a step taken back and repeated replaces the rows from its start
        while self.fuel.last().is_some_and(|r| r.0 > start + 1e-9 * dt) {
            self.fuel.pop();
        }
        if let Some(i) = self.fuel_index {
            self.fuel.push((time, dt, production[i]));
        }
        self.steps[0] += steps;
        self.steps[1] += rejected;
        if let (Some(z0), Some(base)) = (z0, base) {
            // the source of the step per cell and value (species of the
            // mechanism, temperature): the change of the reactor less the
            // transport it carried; none in a cell that did not react
            let mut s = vec![0.0; nc * nz];
            s.par_chunks_mut(nz).enumerate().for_each(|(c, sc)| {
                if out[c].0.is_empty() {
                    return;
                }
                for (k, v) in sc.iter_mut().enumerate() {
                    let i = c * nz + k;
                    *v = (state[i] - base[i]) / dt - fc.map_or(0.0, |f| f[i]);
                }
            });
            self.balance.cur = Some(Record {
                start,
                dt,
                z: z0,
                s,
            });
        }
        self.last = Some(Row {
            time,
            heat_release,
            production,
            steps: [steps, rejected],
            cells,
            failed: 0,
            fine: None,
        });
        fl.phys.reaction_fields = Some(std::sync::Arc::new(vec![(
            "heat_release_rate".into(),
            heat.clone(),
        )]));
        let sc = fl.scalars.as_mut().context("scalars")?;
        sc.set_reaction(fl.dev.as_mut(), src, heat)
    }

    /// The report of the run; `boundaries` are the boundary summaries of
    /// the end (the inlet area).
    pub fn summary(
        &self,
        case: &crate::case::FlowCase,
        boundaries: &[crate::case::BoundarySummary],
        burnt_fuel: Option<f64>,
    ) -> Result<Summary> {
        let fs = case.chemistry.as_ref().and_then(|c| c.flame_speed.as_ref());
        let (mut speed, mut window) = (None, None);
        if let (Some(f), Some(sp), Some((t_end, _, _))) =
            (fs, case.species.as_ref(), self.fuel.last())
        {
            let res = crate::species::Resolved::of(sp)?;
            let comp = case.boundary_species.get(&f.inlet).context("inlet")?;
            // the transported species, then the closure
            let mut y: Vec<f64> = res
                .mass_fractions(comp, &format!("boundary.{}.species", f.inlet))?
                .iter()
                .map(|v| match v {
                    crate::expr::Scalar::Number(x) => Ok(*x),
                    _ => Err(bad(
                        "chemistry.flame_speed.inlet",
                        "the fresh mixture of the inlet must be numbers",
                    )),
                })
                .collect::<Result<_>>()?;
            y.push(1.0 - y.iter().exact_sum());
            let t_u = case
                .boundary_energy
                .get(&f.inlet)
                .and_then(|e| match &e.temperature {
                    Some(crate::expr::Scalar::Number(t)) => Some(*t),
                    _ => None,
                })
                .context("the inlet needs a fixed temperature")?;
            let w: f64 = y
                .iter()
                .zip(&res.data)
                .map(|(y, s)| y / s.molar_mass)
                .exact_sum();
            let rho_u = self.pressure / (foehncraft_kernels::species::R * t_u * w);
            let area = boundaries
                .iter()
                .find(|b| b.name == f.inlet)
                .map(|b| b.area)
                .context("inlet area")?;
            let k = res
                .names
                .iter()
                .position(|n| *n == f.fuel)
                .context("fuel")?;
            let t0 = self.fuel.first().map_or(0.0, |r| r.0 - r.1);
            let from = t0 + f.average_from * (t_end - t0);
            let rows: Vec<&(f64, f64, f64)> = self
                .fuel
                .iter()
                .filter(|r| r.0 - r.1 >= from - 1e-12)
                .collect();
            let dt: f64 = rows.iter().map(|r| r.1).exact_sum();
            let m: f64 = rows.iter().map(|r| r.1 * r.2).exact_sum();
            // a table books its burning rate as fresh mixture (kg/s)
            let consumed = if self.table.is_some() {
                1.0
            } else {
                y[k] - burnt_fuel.unwrap_or(0.0).max(0.0)
            };
            if dt > 0.0 && consumed > 0.0 && area > 0.0 {
                speed = Some(-m / dt / (rho_u * consumed * area));
                window = Some([from, *t_end]);
            }
        }
        Ok(Summary {
            mechanism: self.mech.name.clone(),
            heat_release: self.last.as_ref().map_or(0.0, |r| r.heat_release),
            steps: self.steps,
            flame_speed: speed,
            flame_speed_range: fs.and_then(|f| f.range),
            flame_speed_window: window,
            interaction: self.interaction.name(),
            fine_structures: self.last.as_ref().and_then(|r| r.fine),
            failed_cells: self.failed,
            reactor_fallbacks: self.fallbacks(),
            karlovitz: self.premixed.and_then(|p| p.0),
            turbulent_flame_speed: self.premixed.and_then(|p| p.1),
            heat_loss: self.heat_loss,
        })
    }

    /// The header of `chemistry.csv`.
    pub fn csv_head(names: &[String]) -> String {
        let mut s = String::from("step,time,heat_release");
        for n in names {
            s.push_str(&format!(",production_{n}"));
        }
        s.push_str(",steps,rejected,cells,failed,clipped,tau_min,tau_max,fraction_max");
        s
    }

    /// The row of `chemistry.csv` of step `step`, if a step reacted.
    pub fn csv_row(&self, step: usize) -> Option<String> {
        let r = self.last.as_ref()?;
        let mut s = format!("{step},{:.9e},{:.9e}", r.time, r.heat_release);
        for v in &r.production {
            s.push_str(&format!(",{v:.9e}"));
        }
        let f = r.fine.unwrap_or_default();
        s.push_str(&format!(
            ",{},{},{},{},{},{:.6e},{:.6e},{:.6e}",
            r.steps[0],
            r.steps[1],
            r.cells,
            r.failed,
            f.clipped,
            f.tau[0],
            f.tau[1],
            f.fraction_max
        ));
        Some(s)
    }
}

/// The reaction step of one time step as an outer-iteration hook: the
/// cells are integrated at the first outer iteration.
pub struct Step<'a> {
    chem: &'a mut Chemistry,
    dt: f64,
    time: f64,
}

impl<'a> Step<'a> {
    /// The step of size `dt` that ends at `time`.
    pub fn new(chem: &'a mut Chemistry, dt: f64, time: f64) -> Self {
        Self { chem, dt, time }
    }
}

impl OuterHook for Step<'_> {
    fn max_outer(&self) -> usize {
        // every pass needs its outer iteration
        match self.chem.passes() {
            1 => 0,
            n => n,
        }
    }

    fn before_momentum(&mut self, fl: &mut crate::simplec::Flow, k: usize) -> Result<()> {
        if self.chem.table.is_some() {
            // the table at each outer iteration: Z and C move within the
            // step
            return self.chem.react_table(fl, Some(self.dt), self.time);
        }
        if k == 1 {
            self.chem.react(fl, self.dt, self.time)?;
        } else if self.chem.deflagration.is_some() {
            // the flame source follows the fuel of every outer iteration:
            // held over the step it overdrew cells that the expansion
            // flow filled with burnt gas
            self.chem.flame_first = false;
            self.chem.react_turbulent(fl, Some(self.dt), self.time)?;
        } else {
            self.chem.react_again(fl, self.dt, self.time, k)?;
        }
        Ok(())
    }

    fn after_solve(&mut self, _fl: &mut crate::simplec::Flow, k: usize) -> Result<bool> {
        Ok(k < self.chem.passes())
    }
}

#[cfg(test)]
mod tests {
    use crate::case::FlowCase;
    use crate::diag;
    use std::path::Path;

    const CASE: &str = include_str!("../../../../examples/cases/flow/flame_methane_air_jl4.toml");

    fn code(text: &str) -> Option<String> {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
        FlowCase::from_toml(text, &dir)
            .err()
            .map(|e| diag::of_error(&e).code.to_string())
    }

    /// The flame case reads; steady and turbulent runs, a constant density,
    /// species other than the mechanism's, a broken flame-speed table and
    /// an incomplete flamelet-table case are refused with their codes.
    #[test]
    fn chemistry_cases_are_checked() {
        // the checkout may carry CRLF line ends (Windows)
        let case = CASE.replace("\r\n", "\n");
        let case = case.as_str();
        assert_eq!(code(case), None);
        // the case without its [time] table
        let (head, rest) = case.split_once("[time]\n").unwrap();
        let steady = format!("{head}{}", &rest[rest.find("\n\n").unwrap()..]);
        assert_eq!(code(&steady).as_deref(), Some("CHM003"));
        let turbulent = format!("{case}\n[turbulence]\nmodel = \"k-omega-sst\"\n");
        assert_eq!(code(&turbulent).as_deref(), Some("CHM003"));
        // SF3: an interaction needs a turbulence model, the eddy
        // dissipation model a mechanism in one direction, and the
        // constants are checked
        let with = |extra: &str| {
            case.replace(
                "min_temperature = 400.0",
                &format!("min_temperature = 400.0\n{extra}"),
            )
        };
        assert_eq!(
            code(&with("interaction = \"edc\"")).as_deref(),
            Some("CHM003")
        );
        let edc = with("interaction = \"edc\"");
        let edc_turb = format!("{edc}\n[turbulence]\nmodel = \"k-omega-sst\"\n");
        assert_eq!(code(&edc_turb), None);
        let edm = format!(
            "{}\n[turbulence]\nmodel = \"k-epsilon\"\n",
            with("interaction = \"edm\"")
        );
        assert_eq!(code(&edm).as_deref(), Some("CHM001"));
        let guard = format!(
            "{}\n[turbulence]\nmodel = \"k-epsilon\"\n",
            with("interaction = \"edc\"\nedc = { max_fine_fraction = 1.0 }")
        );
        assert_eq!(code(&guard).as_deref(), Some("CHM001"));
        let every = format!(
            "{}\n[turbulence]\nmodel = \"k-epsilon\"\n",
            with("interaction = \"edc\"\nupdate_every = 0")
        );
        assert_eq!(code(&every).as_deref(), Some("CHM001"));
        let constant = case.replace("density = \"variable\"", "density = \"constant\"");
        assert_ne!(constant, case);
        assert!(code(&constant).is_some());
        let fewer = case.replace("\"H2\", ", "");
        assert_ne!(fewer, case);
        assert_eq!(code(&fewer).as_deref(), Some("CHM001"));
        let fuel = case.replace("fuel = \"CH4\"", "fuel = \"C3H8\"");
        assert_ne!(fuel, case);
        assert_eq!(code(&fuel).as_deref(), Some("CHM001"));
        let range = case.replace("range = [0.38, 0.48]", "range = [0.48, 0.38]");
        assert_ne!(range, case);
        assert_eq!(code(&range).as_deref(), Some("CHM001"));
        let inlet = case.replace("inlet = \"xmin\"", "inlet = \"xmax\"");
        assert_ne!(inlet, case);
        assert_eq!(code(&inlet).as_deref(), Some("CHM001"));
        // balanced splitting: laminar flames, on the CPU threads and on a
        // GPU (G7)
        let balanced = with("splitting = \"balanced\"");
        assert_eq!(code(&balanced), None);
        let balanced_edc = format!(
            "{}\n[turbulence]\nmodel = \"k-omega-sst\"\n",
            with("interaction = \"edc\"\nsplitting = \"balanced\"")
        );
        assert_eq!(code(&balanced_edc).as_deref(), Some("CHM003"));
        let balanced_gpu = format!("{balanced}\n[run]\nbackend = \"cuda\"\n");
        assert_eq!(code(&balanced_gpu), None);
        // the all-speed form reacts each cell at its own pressure and has
        // no forced reactor
        let all_speed = |text: &str| {
            let t = text.replace("density = \"variable\"", "density = \"compressible\"");
            assert_ne!(t, text);
            t
        };
        assert_eq!(code(&all_speed(&balanced)).as_deref(), Some("CHM003"));
        assert_ne!(code(&all_speed(case)).as_deref(), Some("CHM003"));
        assert!(code(&with("splitting = \"strang\"")).is_some());
        // the reactor passes of balanced splitting: 1 to 3, and only there
        assert_eq!(code(&with("splitting = \"balanced\"\npasses = 1")), None);
        assert_eq!(code(&with("splitting = \"balanced\"\npasses = 3")), None);
        assert_eq!(
            code(&with("splitting = \"balanced\"\npasses = 4")).as_deref(),
            Some("CHM001")
        );
        assert_eq!(
            code(&with("splitting = \"balanced\"\npasses = 0")).as_deref(),
            Some("CHM001")
        );
        assert_eq!(code(&with("passes = 2")).as_deref(), Some("CHM001"));
        // a flamelet table (H2): its keys only with interaction = "table",
        // a header file, no reactor splitting and the two scalars
        assert_eq!(code(&with("table = \"t.json\"")).as_deref(), Some("CHM001"));
        assert_eq!(code(&with("progress = \"c\"")).as_deref(), Some("CHM001"));
        assert_eq!(
            code(&with("interaction = \"table\"")).as_deref(),
            Some("CHM001")
        );
        let table = "interaction = \"table\"\ntable = \"t.json\"";
        assert_eq!(
            code(&with(&format!("{table}\nsplitting = \"balanced\""))).as_deref(),
            Some("CHM001")
        );
        assert_eq!(code(&with(table)).as_deref(), Some("CHM001"));
        // H3: the partially stirred reactor needs a turbulence model, its
        // keys and the local EDC constants belong to their interactions
        assert_eq!(
            code(&with("interaction = \"pasr\"")).as_deref(),
            Some("CHM003")
        );
        let pasr = format!(
            "{}\n[turbulence]\nmodel = \"k-epsilon\"\n",
            with("interaction = \"pasr\"\npasr = { c_mix = 0.3 }")
        );
        assert_eq!(code(&pasr), None);
        assert_eq!(
            code(&with("pasr = { c_mix = 0.3 }")).as_deref(),
            Some("CHM001")
        );
        let bad_mix = format!(
            "{}\n[turbulence]\nmodel = \"k-epsilon\"\n",
            with("interaction = \"pasr\"\npasr = { c_mix = 0.0 }")
        );
        assert_eq!(code(&bad_mix).as_deref(), Some("CHM001"));
        assert_eq!(
            code(&edc_turb.replace(
                "interaction = \"edc\"",
                "interaction = \"edc\"\nedc = { constants = \"local\" }"
            )),
            None
        );
        assert_eq!(
            code(&with("edc = { constants = \"local\" }")).as_deref(),
            Some("CHM001")
        );
        // H4: a slow species carried by its own scalar belongs to a table
        assert_eq!(
            code(&with("transported = { NO = \"nitric_oxide\" }")).as_deref(),
            Some("CHM001")
        );
    }

    /// H5: the stretch of a premixed table and the turbulent flame speed
    /// closure are checked against the table (its kind, its stretch axis)
    /// and the turbulence model of the case, and belong to tables only.
    #[test]
    fn premixed_keys_are_checked() {
        use super::super::table::{Axis, Header, Table, TableKind};
        use super::{ChemistrySection, premixed_checks};
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
        let case = CASE.replace("\r\n", "\n");
        let with = |extra: &str| {
            case.replace(
                "min_temperature = 400.0",
                &format!("min_temperature = 400.0\n{extra}"),
            )
        };
        // the keys belong to interaction = "table"
        assert_eq!(code(&with("karlovitz = 0.5")).as_deref(), Some("CHM001"));
        assert_eq!(
            code(&with("progress_source = \"flame-speed\"")).as_deref(),
            Some("CHM001")
        );
        let laminar = FlowCase::from_toml(&case, &dir).expect("laminar case");
        let turbulent = FlowCase::from_toml(
            &format!(
                "{}\n[turbulence]\nmodel = \"k-epsilon\"\n",
                with("interaction = \"edc\"")
            ),
            &dir,
        )
        .expect("turbulent case");
        let table = |kind: TableKind, stretched: bool| {
            let mut names = vec!["mixture_fraction", "progress"];
            if stretched {
                names.push("karlovitz");
            }
            Table {
                header: Header {
                    format: "foehncraft.flamelet-table".into(),
                    version: 1,
                    kind,
                    mechanism: "test".into(),
                    species: vec![],
                    pressure: 101325.0,
                    fuel: (vec![], 300.0),
                    oxidiser: (vec![], 300.0),
                    progress_weights: vec![],
                    stoichiometric_mixture_fraction: 0.03,
                    axes: names
                        .iter()
                        .map(|n| Axis {
                            name: (*n).into(),
                            values: vec![0.0, 1.0],
                        })
                        .collect(),
                    variables: vec![],
                    progress_unburnt: vec![],
                    progress_burnt: vec![],
                    flamelets: vec![],
                    laminar_speed: vec![],
                    laminar_thickness: vec![],
                    floor_temperature: None,
                    data: String::new(),
                },
                data: vec![],
            }
        };
        let section = |keys: &str| -> ChemistrySection {
            toml::from_str(&format!(
                "mechanism = \"konnov-h2\"\ninteraction = \"table\"\n{keys}"
            ))
            .expect("chemistry section")
        };
        let check = |case: &FlowCase, keys: &str, tab: &Table| {
            premixed_checks(case, &section(keys), tab)
                .err()
                .map(|e| diag::of_error(&e).code.to_string())
        };
        let stretched = table(TableKind::Premixed, true);
        let plain = table(TableKind::Premixed, false);
        let diffusion = table(TableKind::Diffusion, false);
        // nothing asked: every table and case
        assert_eq!(check(&laminar, "", &plain), None);
        assert_eq!(check(&laminar, "", &diffusion), None);
        // a fixed Karlovitz number: a stretch axis, a finite number >= 0
        assert_eq!(check(&laminar, "karlovitz = 0.5", &stretched), None);
        assert_eq!(check(&laminar, "karlovitz = 0.0", &stretched), None);
        assert_eq!(
            check(&laminar, "karlovitz = -0.5", &stretched).as_deref(),
            Some("CHM001")
        );
        assert_eq!(
            check(&laminar, "karlovitz = 0.5", &plain).as_deref(),
            Some("CHM001")
        );
        assert_eq!(
            check(&laminar, "karlovitz = 0.5", &diffusion).as_deref(),
            Some("CHM001")
        );
        // the stretch of the turbulence: a turbulence model
        assert_eq!(
            check(&turbulent, "karlovitz = \"turbulent\"", &stretched),
            None
        );
        assert_eq!(
            check(&laminar, "karlovitz = \"turbulent\"", &stretched).as_deref(),
            Some("CHM001")
        );
        // the turbulent flame speed: a premixed table and turbulence; the
        // leading point needs the stretched flamelets; A > 0
        let fs = "progress_source = \"flame-speed\"";
        assert_eq!(check(&turbulent, fs, &plain), None);
        assert_eq!(check(&laminar, fs, &plain).as_deref(), Some("CHM001"));
        assert_eq!(check(&turbulent, fs, &diffusion).as_deref(), Some("CHM001"));
        let lp = format!("{fs}\nturbulent_flame_speed = {{ laminar_speed = \"leading-point\" }}");
        assert_eq!(check(&turbulent, &lp, &stretched), None);
        assert_eq!(check(&turbulent, &lp, &plain).as_deref(), Some("CHM001"));
        let a0 = format!("{fs}\nturbulent_flame_speed = {{ a = 0.0 }}");
        assert_eq!(check(&turbulent, &a0, &plain).as_deref(), Some("CHM001"));
        // the closure's section without the closure
        assert_eq!(
            check(&turbulent, "turbulent_flame_speed = { a = 0.6 }", &plain).as_deref(),
            Some("CHM001")
        );
    }

    /// Balanced splitting: the forcing of a step is the transport rate of
    /// the step before, (z^n − z^{n−1})/Δt − S; a repeated step keeps the
    /// step before; the first step and a step after a gap have none.
    #[test]
    fn the_forcing_is_the_transport_rate_of_the_last_step() {
        use super::{Balance, Record};
        let mut b = Balance::default();
        assert!(b.forcing(0.0, 0.1, &[1.0, 2.0]).is_none());
        b.cur = Some(Record {
            start: 0.0,
            dt: 0.1,
            z: vec![1.0, 2.0],
            s: vec![0.5, -1.0],
        });
        // the next step: (z − z_prev)/Δt − S
        let f = b.forcing(0.1, 0.05, &[1.2, 1.9]).unwrap();
        assert!(
            (f[0] - 1.5).abs() < 1e-12 && (f[1] - 0.0).abs() < 1e-12,
            "{f:?}"
        );
        // that step again, from the same state (cur is its own record)
        b.cur = Some(Record {
            start: 0.1,
            dt: 0.05,
            z: vec![1.2, 1.9],
            s: vec![9.0, 9.0],
        });
        let g = b.forcing(0.1, 0.025, &[1.2, 1.9]).unwrap();
        assert_eq!(f, g);
        // a step after a gap: none
        b.cur = None;
        assert!(b.forcing(0.3, 0.05, &[1.2, 1.9]).is_none());
        // a step back before the records: they are dropped
        let mut c = Balance {
            prev: None,
            cur: Some(Record {
                start: 0.5,
                dt: 0.1,
                z: vec![0.0],
                s: vec![0.0],
            }),
            restarted: false,
        };
        assert!(c.forcing(0.2, 0.1, &[0.0]).is_none());
        assert!(c.cur.is_none() && c.prev.is_none());
    }

    /// Balanced splitting: a forced reactor has left the physical range
    /// when a mass fraction ends below −OVERDRAWN and below its start; a
    /// small undershoot, and a species that starts below zero and is
    /// repaid, have not.
    #[test]
    fn a_forced_reactor_that_ends_below_zero_is_overdrawn() {
        use super::{OVERDRAWN, overdrawn};
        // the forcing took more than the cell holds and makes
        assert!(overdrawn(&[1e-3, -2.0 * OVERDRAWN], &[1e-3, 1e-7]));
        assert!(overdrawn(&[-5e-3, 0.2], &[-1e-5, 0.2]));
        // a small undershoot
        assert!(!overdrawn(&[1e-3, -0.5 * OVERDRAWN], &[1e-3, 1e-7]));
        // below zero at the start, repaid in part
        assert!(!overdrawn(&[-2.0 * OVERDRAWN, 0.2], &[-1e-4, 0.2]));
        assert!(!overdrawn(&[0.1, 0.9], &[0.2, 0.8]));
    }
}
