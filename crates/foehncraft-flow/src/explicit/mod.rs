//! The explicit path of the compressible form (relief valve plan, stage
//! RV6): a density-based Godunov scheme for detonations, blast waves and
//! fast deflagrations, `[compressible] method = "explicit"`.
//!
//! The all-speed form of [`crate::compressible`] solves for the pressure,
//! implicit in the sound, and is made for flow from Mach 0 to about 3. A
//! detonation runs at Mach 5 with a pressure ratio of 28 across its
//! leading shock, and its time step is that of the sound anyway. Such a
//! case takes this path: the same case file, mesh, moving bodies, seal
//! and deflagration model, but the Euler equations of the mixture in
//! conservative form,
//!
//! ```text
//! ∂/∂t ∫ U dV + Σ_f F_f S_f = ∫ S dV ,   U = (ρ, ρu, ρE, ρY_k, ρθ) ,
//! ```
//!
//! with E the internal energy (formation included) plus ½|u|², so a
//! reaction moves mass between the species and leaves U otherwise alone.
//!
//! - **Fluxes** ([`flux`]): HLLC (Toro, Spruce & Speares 1994) with the
//!   wave speeds of Einfeldt; HLL on the faces of the cells that touch a
//!   strong shock (pressure ratio above [`STRONG`]), since HLLC alone lets
//!   a shock along the mesh lines grow a carbuncle (Quirk 1994); the
//!   low-Mach correction of Thornber et al. (2008) elsewhere.
//! - **Reconstruction** ([`grid`]): ρ, u, p, Y and θ linear from both
//!   cells with the limiter of van Leer; a face value lies between those of
//!   its cells.
//! - **Time**: the two-stage strong-stability-preserving Runge–Kutta scheme
//!   (Shu & Osher 1988), with a step from the acoustic Courant number
//!   `[compressible] courant`; the reaction follows as its own fractional
//!   step.
//! - **Moving mesh**: the fluxes go through faces that move, with the
//!   volumes the faces sweep, so a uniform state stays uniform. The body
//!   and the mesh move once every [`BODY_STEPS`] steps: a plate of
//!   kilograms sees nothing of a microsecond.
//! - **Seal**: a face of the seal is open by the share lift/(lift + gap):
//!   the mesh needs a gap of finite height, the seated plate has none.
//! - **Ledger**: mass, total energy and each element are conserved to
//!   round-off; the report gives the defect.
//!
//! No viscosity, heat conduction or turbulence model: walls are smooth and
//! adiabatic, and what mixes is the mesh.

pub mod flux;
pub mod gas;
pub mod grid;
mod restart;
mod run;
mod solver;

pub use run::{Summary, run};

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use anyhow::Result;

/// The pressure ratio of two neighbour cells above which their faces take
/// the HLL flux.
pub const STRONG: f64 = 1.5;

/// The steps between two positions of the body and the mesh.
pub const BODY_STEPS: usize = 8;

/// The default of `[compressible] courant`.
pub const COURANT: f64 = 0.5;

/// How the compressible form advances in time (`[compressible] method`).
#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Default,
    serde::Serialize,
    serde::Deserialize,
    schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Method {
    /// The pressure-based all-speed form, implicit in the sound.
    #[default]
    PressureBased,
    /// The density-based explicit path of this module.
    Explicit,
}

/// The case asks for the explicit path.
pub fn wanted(case: &FlowCase) -> bool {
    crate::compressible::wanted(case)
        && case
            .compressible
            .is_some_and(|c| c.method == Method::Explicit)
}

/// The checks of the explicit path: what it does not run with (CMP001).
pub fn validate(case: &FlowCase) -> Result<()> {
    if !wanted(case) {
        return Ok(());
    }
    use crate::bc::BoundaryCondition as B;
    let refuse = |what: &str, key: &str| -> Result<()> {
        Err(diag::err(
            Diagnostic::new(
                diag::CMP_UNSUPPORTED,
                format!("[compressible] method = \"explicit\" does not run with {what}"),
            )
            .key(key),
        ))
    };
    let checks: [(bool, &str, &str); 20] = [
        (case.time.is_none(), "a steady case: add [time]", "time"),
        (
            case.compressible.is_some_and(|c| {
                c.flux != crate::compressible::FluxForm::default()
                    || c.limiter != crate::compressible::Limiter::default()
            }),
            "`flux` and `limiter`: its flux is HLLC with the limiter of van Leer; remove the keys",
            "compressible.flux",
        ),
        (
            case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar
                || case.les.is_some(),
            "a turbulence model: it solves the Euler equations",
            "turbulence.model",
        ),
        (case.gravity.is_some(), "gravity", "gravity"),
        (case.radiation.is_some(), "radiation", "radiation"),
        (
            case.fog.is_some() || !case.spray.is_empty(),
            "fog or sprays",
            "spray",
        ),
        (
            !case.vof.is_empty() || !case.two_fluid.is_empty(),
            "two phases",
            "vof",
        ),
        (!case.immersed.is_empty(), "immersed bodies", "immersed"),
        (!case.sources.is_empty(), "[[sources]]", "sources"),
        (!case.scalars.is_empty(), "passive scalars", "scalars"),
        (
            !case.mrf.is_empty() || !case.sliding.is_empty(),
            "turning zones",
            "mrf",
        ),
        (
            case.engine.is_some()
                || case
                    .mesh_motion
                    .as_ref()
                    .is_some_and(|m| m.bundle.is_some()),
            "a motion bundle",
            "mesh_motion.bundle",
        ),
        (
            case.analytic
                .is_some_and(|a| !matches!(a, crate::analytic::Analytic::ShockTube { .. })),
            "this [analytic] solution: the shock tube is the one it knows",
            "analytic",
        ),
        (
            !case.monitors.is_empty(),
            "[[monitor]]: history.csv holds the mass flow of every open boundary",
            "monitor",
        ),
        (!case.schedule.is_empty(), "[[schedule]]", "schedule"),
        (
            case.run.rank_count > 1 || !case.run.ranks.is_empty(),
            "ranks: it runs on the threads of one process",
            "run.ranks",
        ),
        (
            !matches!(case.run.backend.as_str(), "auto" | "cpu" | "simd" | ""),
            "a GPU backend",
            "run.backend",
        ),
        (
            !case.verification.levels.is_empty() || !case.verification.time_steps.is_empty(),
            "a sweep over levels or time steps",
            "verification.levels",
        ),
        (
            case.output.statistics.is_some() || !case.output.derived.is_empty(),
            "[output.statistics] and derived fields",
            "output.statistics",
        ),
        (
            !case.output.lines.is_empty()
                || !case.output.wall_probes.is_empty()
                || !case.output.wall_crossings.is_empty()
                || case.output.coefficients.is_some()
                || !case.output.machines.is_empty()
                || !case.output.nozzle.is_empty()
                || !case.output.exchangers.is_empty(),
            "lines, wall probes, coefficients and device reports: it writes the fields, \
             history.csv, the probes and the body",
            "output",
        ),
    ];
    for (bad, what, key) in checks {
        if bad {
            return refuse(what, key);
        }
    }
    for (name, b) in &case.boundary {
        match b {
            B::Wall { .. } => {}
            B::StaticPressureOutlet { .. } => {}
            b if b.is_symmetry_like() => {}
            _ => {
                return refuse(
                    "this type of boundary (walls, symmetry planes and static-pressure outlets \
                     run)",
                    &format!("boundary.{name}.type"),
                );
            }
        }
    }
    if let Some(s) = &case.species
        && s.names.len() > gas::MAX_SPECIES
    {
        return refuse(
            &format!("more than {} species", gas::MAX_SPECIES),
            "species.names",
        );
    }
    if let Some(ch) = &case.chemistry
        && ch.interaction != crate::chemistry::edc::Interaction::FlameSpeed
    {
        return refuse(
            "this chemistry: give interaction = \"flame-speed\" with [chemistry.deflagration], \
             and [chemistry.detonation] for a detonation",
            "chemistry.interaction",
        );
    }
    let c = case.compressible.and_then(|c| c.courant).unwrap_or(COURANT);
    crate::need!(
        c > 0.0 && c <= 1.0,
        CASE_RANGE,
        "[compressible] courant must lie in (0, 1]: the explicit scheme is unstable above 1"
    );
    Ok(())
}
