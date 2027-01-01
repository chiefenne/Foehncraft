//! Passive scalars (D51) on the generic transport equation of D116
//! (stage 6, PR 6a):
//!
//! ∂(ρφ)/∂t + ∇·(ṁ φ) − φ ∇·ṁ − ∇·(ρΓ ∇φ) = ρ S,
//!
//! carried by the face mass fluxes of the flow solver and solved after its
//! pressure correction: once per outer iteration of a steady run, once per
//! outer iteration of a time step (with BDF1 or BDF2; a Crank–Nicolson run
//! takes BDF2 for the scalars, as the stage 6 specification sets for every
//! bounded variable). A temperature with constant properties is such a
//! scalar, with Γ = ν/Pr = λ/(ρ c_p).
//!
//! Case file:
//!
//! ```toml
//! [scalars.temperature]
//! diffusivity = 2.1e-5          # Γ (m²/s): number or expression of x, y, z
//! initial = 300.0               # start value (number or expression)
//! source = 0.0                  # S ([φ]/s): number or expression of x, y, z, t
//! bounds = [0.0, 1.0]           # optional: bounded BDF2 (D28 (1))
//!
//! [boundary.wall.scalar.temperature]   # per-physics sub-table (D116)
//! flux = 1.0e-3                 # diffusive flux into the domain ([φ] m/s)
//! # value = 310.0               # or a fixed value
//!
//! [solver.scalar]               # one block for every scalar
//! scheme = "linear-upwind"
//! limiter = "venkatakrishnan"
//! ```
//!
//! Boundaries without a sub-table: walls, slip walls, symmetry planes and
//! wedges have zero flux, inlets the value 0, outlets a zero normal
//! gradient (the backflow carries the owner value), periodic pairs carry
//! the scalar across unchanged. An inlet takes `value`, a wall-like
//! boundary `value` or `flux`, an outlet neither, one boundary of a
//! periodic pair `periodic = "heat-flux"` (the jump Δ = Q/ṁ of D109 (1))
//! with its `bulk` value.
//!
//! The device work lives in [`Scalars`]: one set of buffers per scalar
//! (value, gradient, limiter, the boundary coefficients φ_f = a φ_P + b of
//! `foehncraft_kernels::fv`, the least-squares weights of its own boundary
//! kinds, the face diffusivity, the source) and one set of work buffers
//! shared by all of them.

use crate::bc::BoundaryCondition;
use crate::device::{
    Buf, Buf3, Eps2, FlowDevice, MlpOps, ScalarFaceArgs, ScalarRowArgs, ScalarTime, ScalarTurbOps,
    ScalarWallOps,
};
use crate::diag::{self, Diagnostic};
use crate::expr::{self, Env, Scalar, Value, Vars};
use crate::hostloop;
use crate::limiter::{EpsilonScaling, LimiterFunction};
use anyhow::{Context as _, Result};
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_fv::disc::Discretisation;
use foehncraft_fv::problem::BoundaryKind;
use foehncraft_fv::solver::{LimiterKind, Preconditioner, Scheme};
use foehncraft_kernels::turb::thermal;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The linearised radiation sources of the energy rows (R1b): the rows
/// (cell, Q + G T*, G) and Q per row.
pub(crate) type RadiationRows = (Vec<(u32, f64, f64)>, Vec<f64>);

/// Temperature, specific heat and conductivity per cell (the gas the
/// parcels see, SP2b).
pub(crate) type CellGas = (Vec<f64>, Vec<f64>, Vec<f64>);

/// `[scalars.<name>]`: a passive scalar.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScalarSection {
    /// Molecular diffusivity Γ (m²/s): ν/Pr for a temperature, ν/Sc for a
    /// concentration; a number or an expression of x, y, z (D53), evaluated
    /// at the face centroids.
    pub diffusivity: Scalar,
    /// Start value: a number or an expression of x, y, z (D53).
    #[serde(default)]
    pub initial: Scalar,
    /// Source per unit mass S (the unit of the scalar per second): a number
    /// or an expression of x, y, z and, in a transient case, t (D53);
    /// explicit in the equation. It may read the solution fields `T` (the
    /// temperature, with `[energy]`) and the scalars by name (species as
    /// `Y_<species>`), renewed every outer iteration: the mean age of the
    /// gas is `1`, the time above 850 °C `if(T > 1123.15, 1, 0)`.
    #[serde(default)]
    pub source: Scalar,
    /// Lower and upper bound of the scalar (a mixture fraction: [0, 1]).
    /// The second-order time integration falls back to first order in the
    /// cells where it would leave them (bounded BDF2, D28 (1)), and the log
    /// reports the extremes against them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bounds: Option<[f64; 2]>,
    /// The exact solution, for the verification (an expression of x, y, z
    /// and, in a transient case, t): the report gives the L2 and largest
    /// error at the cell centroids, a mesh sweep the observed order
    /// (`[verification] scalar_order`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exact: Option<Scalar>,
    /// Turbulent Prandtl (Schmidt) number Pr_t of the `constant` model; the
    /// turbulent diffusivity is ν_t/Pr_t (D135). Used with a turbulence
    /// model only.
    #[serde(default = "default_prt")]
    pub turbulent_prandtl: f64,
    /// Model of the turbulent Prandtl number: `constant` (the number
    /// above), `kays-crawford` (Pr_t from ν_t/ν and Pr, Pr_t∞ = 0.85),
    /// `kays-crawford-hp` (the high-Pr form of D172, set 2019, Pr_t∞ =
    /// 0.85) or `kays-crawford-hp-2016` (its set 2016, Pr_t∞ = 0.9).
    #[serde(default)]
    pub turbulent_prandtl_model: PrandtlModel,
    /// Thermal wall function at the walls of a turbulent flow and of the
    /// LES wall model: `kader` (all y⁺ and any Pr; it reduces to the
    /// conduction law Pr y⁺ where the wall is resolved), `jayatilleke` (log
    /// region, blended), `integrated` (the wall layer of D173 integrated
    /// from the wall with the `turbulent_prandtl_model` inside, for high
    /// Pr with `kays-crawford-hp`), `integrated-van-driest` (the same with
    /// van Driest's damping) or `none` (the molecular diffusivity at the
    /// wall).
    #[serde(default)]
    pub wall_function: ThermalWallFunction,
}

fn default_prt() -> f64 {
    0.85
}

/// The model of the turbulent Prandtl number (D135).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum PrandtlModel {
    /// A constant `turbulent_prandtl`.
    #[default]
    Constant,
    /// Kays & Crawford (1993): Pr_t falls from 2 Pr_t∞ at ν_t → 0 to
    /// Pr_t∞ in the turbulent core.
    KaysCrawford,
    /// The modified Kays–Crawford model for high Pr (D172, set `2019` of
    /// Steiner & Irrenfried): the wall value rises with Pr (1.02, 1.68,
    /// 2.20 at Pr 1, 10, 20), Pr_t∞ = 0.85.
    KaysCrawfordHp,
    /// The set `2016` of the same model (Irrenfried & Steiner, constant
    /// properties, Pr ≤ 20), Pr_t∞ = 0.9.
    #[serde(rename = "kays-crawford-hp-2016")]
    KaysCrawfordHp2016,
}

impl PrandtlModel {
    /// The kernel code (`turb::thermal::PRT_*`).
    pub(crate) fn code(self) -> u32 {
        use foehncraft_kernels::turb::thermal as th;
        match self {
            Self::Constant => th::PRT_CONSTANT,
            Self::KaysCrawford => th::PRT_KAYS_CRAWFORD,
            Self::KaysCrawfordHp => th::PRT_KC_HP,
            Self::KaysCrawfordHp2016 => th::PRT_KC_HP_2016,
        }
    }

    /// The Pr_t of the log layer: `constant` the number of the case,
    /// the closures their Pr_t∞.
    pub(crate) fn log_layer(self, constant: f64) -> f64 {
        use foehncraft_kernels::turb::thermal as th;
        match self {
            Self::Constant => constant,
            Self::KaysCrawford => th::KC_PRT_INF,
            Self::KaysCrawfordHp => th::KC_HP_2019.0,
            Self::KaysCrawfordHp2016 => th::KC_HP_2016.0,
        }
    }
}

/// The thermal wall function of a scalar (D135).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum ThermalWallFunction {
    /// Kader (1981), all y⁺, any Pr.
    #[default]
    Kader,
    /// Jayatilleke (1969), log region, blended to the conduction limit.
    Jayatilleke,
    /// The wall layer integrated from the wall (D173, the 2019 form of
    /// Steiner & Irrenfried with the variable damping), with the
    /// `turbulent_prandtl_model` of the scalar inside the layer
    /// (`kays-crawford-hp` for high Pr).
    Integrated,
    /// As `integrated` with van Driest's damping (A⁺ = 26, the 2016 form).
    IntegratedVanDriest,
    /// No wall function: the molecular diffusivity at the wall.
    None,
}

impl ThermalWallFunction {
    /// The kernel law (`turb::thermal`), with the Pr_t closure `prt` of
    /// the scalar in the integrated forms.
    pub(crate) fn law(self, prt: PrandtlModel) -> u32 {
        use foehncraft_kernels::turb::thermal as th;
        match self {
            Self::Kader => th::KADER,
            Self::Jayatilleke => th::JAYATILLEKE,
            Self::Integrated => th::integrated_law(false, prt.code()),
            Self::IntegratedVanDriest => th::integrated_law(true, prt.code()),
            Self::None => th::NONE,
        }
    }
}

/// The faces and buffers of the flow a turbulent scalar couples to.
#[derive(Debug, Clone, Copy)]
pub struct TurbCoupling {
    /// Laminar viscosity per face.
    pub mu: Buf,
    /// The face viscosity of the flow (μ + ρ ν_t).
    pub mu_eff: Buf,
    /// 1 on the wall faces (per boundary face).
    pub wall: Buf,
    /// The y⁺ of the thermal law per wall face (y* = C_μ^¼ k_P^½ y_P/ν of
    /// the k-ε family and ζ-f/EB, y⁺ of SST), if the flow has walls.
    pub y_plus: Option<Buf>,
    /// The thermal law is taken at ỹ⁺ = max(y⁺, `y_floor`): 11.06 with the
    /// scalable momentum treatment, 0 otherwise.
    pub y_floor: f64,
}

/// The turbulent part of one scalar on the device (D135).
#[derive(Debug, Clone)]
struct TurbField {
    /// ρ Γ per face, molecular (the working `gamma` follows ν_t).
    gamma0: Buf,
    /// q d_n per boundary face.
    fq: Buf,
    law: u32,
    prt_model: u32,
    prt: f64,
    /// Pr_t per face of the fluid regions with one of their own (D194,
    /// stage MF-C); the energy equation alone.
    prt_face: Option<Buf>,
    /// d_n per boundary face.
    dn: Vec<f64>,
    /// ρ Γ per face with the turbulent part of the current turbulence, as
    /// the solve of the species takes it (a species of a mixture with the
    /// energy equation in a turbulent flow; empty otherwise), for the
    /// h-form correction of the mixture, which carries the enthalpy of the
    /// turbulent diffusion of the species with it
    /// ([`Scalars::species_turbulent_gamma`]).
    gamma_turbulent: Vec<f64>,
}

/// Pr_t per face from its value per cell: the owner's on the boundary, and
/// between two regions of one fluid with different values the mean of the
/// turbulent diffusivities they give.
fn face_prandtl(mesh: &Mesh, cell: &[f64], other: f64) -> Vec<f64> {
    let at = |c: u32| cell.get(c as usize).copied().unwrap_or(other);
    let ni = mesh.n_interior_faces();
    (0..mesh.n_faces())
        .map(|f| {
            let p = at(mesh.owner[f]);
            let n = if f < ni { at(mesh.neighbour[f]) } else { p };
            if p == n { p } else { 2.0 / (1.0 / p + 1.0 / n) }
        })
        .collect()
}

/// `[boundary.<name>.scalar.<scalar>]`: the condition of a scalar on a
/// boundary (D116). One of the two keys.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScalarBoundary {
    /// Fixed value of the scalar on the boundary: a number or an expression
    /// of x, y, z and, in a transient case, t (D53). Inlets and walls; on a
    /// static-pressure outlet or a far field the value of what enters
    /// there (without it, what enters has the value of the cell).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub value: Option<Scalar>,
    /// Diffusive flux into the domain per unit area, Γ ∂φ/∂n (the unit of
    /// the scalar times m/s; a temperature: q_w/(ρ c_p) in K m/s): a number
    /// or an expression (D53). Walls, slip walls, symmetry planes, wedges.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flux: Option<Scalar>,
    /// Periodic pairs (D109 (1)), on one boundary of the pair: `"periodic"`
    /// (the scalar crosses the pair unchanged, the default without a
    /// sub-table) or `"heat-flux"` (it rises by Δ = Q/ṁ from the boundary
    /// the flow enters through to its partner: Q the scalar the walls and
    /// sources put in per second, ρ times their flux and source integrals,
    /// ṁ the mass flow through the pair; the linear trend of a thermally
    /// developed flow with a given wall heat flux).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    #[schemars(with = "PeriodicMode")]
    pub periodic: Option<PeriodicMode>,
    /// `periodic = "heat-flux"`: the bulk (mixing-cup) value of the scalar
    /// on this boundary, which fixes its level in a steady run (default
    /// 0; a transient run keeps the level of the start value).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bulk: Option<f64>,
    /// With `value` on an inlet: the scalar enters by convection only, with
    /// no diffusion (molecular or turbulent) across the faces (the
    /// Danckwerts inlet; step 35, BFB-1). For the mean age, zero where the
    /// gas enters: with a plain `value` the turbulent diffusion carries age
    /// out through a turbulent inlet, and the mean age at the outlet falls
    /// short of the mass of gas over its mass flow.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub convective_only: bool,
}

/// How a scalar crosses a periodic pair (D109 (1), (2)).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum PeriodicMode {
    /// Unchanged (a = 1, b = 0).
    Periodic,
    /// With the jump Δ = Q/ṁ of a uniform heat input (a = 1, b = ±Δ).
    HeatFlux,
}

/// `[solver.scalar]`: the transport equations of the passive scalars.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct ScalarSettings {
    /// Convection scheme of the scalars.
    pub scheme: Scheme,
    /// `scheme = "central"`: fraction of the bounded central scheme.
    pub central_blending: f64,
    /// `scheme = "central"`: β of the normalised-variable bounding.
    pub central_bounding: f64,
    /// Limiter of the scalar gradients.
    pub limiter: LimiterKind,
    /// Constant K of the limiter.
    pub limiter_k: f64,
    /// `limiter = "mlp"`: the limiter function at the vertices (default
    /// Nishikawa's R3).
    pub limiter_function: LimiterFunction,
    /// `limiter = "mlp"`: the threshold ε of the limiter function as a
    /// fraction of the range of the field over the domain, ε = c (φ_max −
    /// φ_min) in the units of the field (Wang 2000): below ε the limiter
    /// lets smooth extrema pass, so a new extremum stays within about ε
    /// (0: strictly bounded).
    pub limiter_epsilon: f64,
    /// `limiter = "mlp"`: ε for the whole domain (`domain`, default) or
    /// per cell, shrinking with the cell size (`cell`: ε_c = c (φ_max −
    /// φ_min) √(V_c / V_domain)). The shrinking ε tightens the bounds as
    /// the mesh is refined and, like ε = 0, can stall a steady residual
    /// on fine meshes (the medium T-junction mesh of gallery 196 with
    /// c = 0.5).
    pub limiter_epsilon_scaling: EpsilonScaling,
    /// `limiter = "mlp"`: relaxation β of the limiter value between outer
    /// iterations, ψ ← ψ + β (ψ_new − ψ). A steady deferred correction can
    /// lock into a two-iteration cycle of ψ in the cells of a mixing layer
    /// (the residual then stalls); β < 1 damps it. The converged ψ is the
    /// unrelaxed one, so the converged solution keeps its bounds (1: no
    /// relaxation).
    pub limiter_relaxation: f64,
    /// Linear-upwind face values clipped to the interval of the two cell
    /// values of the face (the convection boundedness criterion): with a
    /// limiter the converged cell values make no new extrema on any mesh
    /// (default false: the plain linear-upwind face value).
    pub bounded: bool,
    /// Under-relaxation of the scalars (default 0.9 steady, 1 transient).
    pub relaxation: Option<f64>,
    /// Relative tolerance of each scalar solve (default 1e-3 steady, 1e-8
    /// transient).
    pub tolerance: Option<f64>,
    /// Largest number of BiCGStab iterations per scalar solve.
    pub max_iter: usize,
    /// Solves of each scalar per outer iteration (each with new deferred
    /// corrections).
    pub sweeps: usize,
    /// Preconditioner of the BiCGStab solves: `"jacobi"` (default) or
    /// `"reduction"`, one V-cycle of the reduction multigrid (D179) on the
    /// matrix, set up for every solve. For conduction-dominated
    /// temperatures (conjugate cases with thin layers, large conductivity
    /// ratios or stretched cells), where Jacobi needs hundreds of
    /// iterations. A failed setup falls back to Jacobi for that solve.
    pub preconditioner: ScalarPreconditioner,
}

/// Preconditioner of the scalar solves.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum ScalarPreconditioner {
    /// Diagonal (Jacobi).
    #[default]
    Jacobi,
    /// One V-cycle of the reduction multigrid (D179) on the matrix.
    Reduction,
}

/// The multigrid slot of the scalar solves (0: pressure, 1 to 4: turbulence,
/// 5 to 7: momentum).
const SCALAR_SLOT: usize = 8;

impl Default for ScalarSettings {
    fn default() -> Self {
        Self {
            scheme: Scheme::LinearUpwind,
            central_blending: 1.0,
            central_bounding: 0.1,
            limiter: LimiterKind::Venkatakrishnan,
            limiter_k: 5.0,
            limiter_function: LimiterFunction::R3,
            limiter_epsilon: 0.01,
            limiter_epsilon_scaling: EpsilonScaling::Domain,
            limiter_relaxation: 0.5,
            bounded: false,
            relaxation: None,
            tolerance: None,
            max_iter: 50,
            sweeps: 1,
            preconditioner: ScalarPreconditioner::Jacobi,
        }
    }
}

impl ScalarSettings {
    /// α of the scalars.
    pub fn alpha(&self, transient: bool) -> f64 {
        self.relaxation.unwrap_or(if transient { 1.0 } else { 0.9 })
    }

    /// Relative tolerance of a solve.
    pub fn tol(&self, transient: bool) -> f64 {
        self.tolerance
            .unwrap_or(if transient { 1e-8 } else { 1e-3 })
    }

    /// Checks the ranges.
    pub fn validate(&self, transient: bool) -> Result<()> {
        let a = self.alpha(transient);
        crate::need!(
            a > 0.0 && a <= 1.0,
            CASE_RANGE,
            "[solver.scalar] relaxation must be in (0, 1], is {a}"
        );
        crate::need!(
            self.tol(transient) > 0.0,
            CASE_RANGE,
            "[solver.scalar] tolerance must be > 0"
        );
        crate::need!(
            self.max_iter >= 1 && self.sweeps >= 1,
            CASE_RANGE,
            "[solver.scalar] max_iter and sweeps must be >= 1"
        );
        crate::need!(
            self.limiter_k > 0.0,
            CASE_RANGE,
            "[solver.scalar] limiter_k must be > 0"
        );
        let top = match self.limiter_epsilon_scaling {
            EpsilonScaling::Domain => 1.0,
            EpsilonScaling::Cell => 100.0,
        };
        crate::need!(
            (0.0..top).contains(&self.limiter_epsilon),
            CASE_RANGE,
            "[solver.scalar] limiter_epsilon must be in [0, {top}) with limiter_epsilon_scaling = {:?}, is {}",
            self.limiter_epsilon_scaling,
            self.limiter_epsilon
        );
        crate::need!(
            self.limiter_relaxation > 0.0 && self.limiter_relaxation <= 1.0,
            CASE_RANGE,
            "[solver.scalar] limiter_relaxation must be in (0, 1], is {}",
            self.limiter_relaxation
        );
        crate::need!(
            (0.0..=1.0).contains(&self.central_blending)
                && (0.0..1.0).contains(&self.central_bounding),
            CASE_RANGE,
            "[solver.scalar] central_blending must be in [0, 1] and central_bounding in [0, 1)"
        );
        Ok(())
    }
}

/// Names a scalar cannot take: the fields of the output and the variables
/// of the expressions.
const RESERVED: &[&str] = &[
    "velocity",
    "velocity_x",
    "velocity_y",
    "velocity_z",
    "speed",
    "pressure",
    "static_pressure",
    "density",
    "velocity_error",
    "wall_distance",
    "x",
    "y",
    "z",
    "t",
];

/// Moves the per-physics sub-tables `scalar` out of the `[boundary.<name>]`
/// tables of a parsed case (the flow conditions keep only their own keys)
/// and returns them per boundary.
pub fn extract_boundary_tables(
    v: &mut toml::Table,
) -> Result<BTreeMap<String, BTreeMap<String, ScalarBoundary>>> {
    let mut out = BTreeMap::new();
    let Some(toml::Value::Table(bs)) = v.get_mut("boundary") else {
        return Ok(out);
    };
    for (name, b) in bs.iter_mut() {
        let toml::Value::Table(t) = b else { continue };
        let Some(s) = t.remove("scalar") else {
            continue;
        };
        let m: BTreeMap<String, ScalarBoundary> = s.try_into().map_err(|e: toml::de::Error| {
            diag::err(
                Diagnostic::new(
                    diag::CASE_BAD_VALUE,
                    format!("[boundary.{name}.scalar]: {}", e.message()),
                )
                .key(format!("boundary.{name}.scalar")),
            )
        })?;
        out.insert(name.clone(), m);
    }
    Ok(out)
}

/// What a boundary of the flow is for a scalar.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    /// Walls, slip walls, symmetry planes, wedges: value or flux, default
    /// zero flux.
    WallLike,
    /// Inlets: value, default 0.
    Inlet,
    /// Outlets: zero normal gradient.
    Outlet,
    /// Periodic pairs: across the pair (D109 (1)).
    Periodic,
}

fn side(b: &BoundaryCondition) -> Option<Side> {
    use BoundaryCondition as B;
    Some(match b {
        B::Wall { .. } | B::SlipWall | B::Symmetry | B::Wedge => Side::WallLike,
        B::VelocityInlet { .. }
        | B::MassFlowInlet { .. }
        | B::StaticPressureInlet { .. }
        | B::TotalPressureInlet { .. } => Side::Inlet,
        B::StaticPressureOutlet { .. }
        | B::FarField { .. }
        | B::TotalPressureOutlet { .. }
        | B::ConvectiveOutlet { .. } => Side::Outlet,
        B::Periodic { .. } => Side::Periodic,
    })
}

/// An outlet that may be given the scalars of what enters through it: gas is
/// drawn in through the pressure boundary beside a jet, and the stream
/// enters through a far field (step 33, stage AS10a).
fn takes_backflow(b: &BoundaryCondition) -> bool {
    matches!(
        b,
        BoundaryCondition::StaticPressureOutlet { .. } | BoundaryCondition::FarField { .. }
    )
}

/// The environment of the sources of `[scalars]` (step 35, BFB-1b): the
/// case's constants and tables, and the solution fields `T` (with the
/// energy equation) and every scalar by name (the species as
/// `Y_<species>`), so that a source such as the time above a temperature,
/// `if(T > 1123.15, 1, 0)`, reads the cell values of the current fields.
pub fn source_env(env: &Env, scalars: &BTreeMap<String, ScalarSection>, energy: bool) -> Env {
    let mut f: Vec<String> = Vec::new();
    if energy {
        f.push("T".into());
    }
    f.extend(scalars.keys().cloned());
    env.with_fields(f)
}

/// Checks the `[scalars]` tables and the boundary sub-tables of a case.
pub fn validate(
    scalars: &BTreeMap<String, ScalarSection>,
    tables: &BTreeMap<String, BTreeMap<String, ScalarBoundary>>,
    boundary: &BTreeMap<String, BoundaryCondition>,
    settings: &ScalarSettings,
    env: &Env,
    energy: bool,
    transient: bool,
) -> Result<()> {
    let time = if transient { Vars::T } else { Vars::NONE };
    let senv = source_env(env, scalars, energy);
    for (name, s) in scalars {
        let ok = name
            .chars()
            .next()
            .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
            && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
        crate::need!(
            ok && !RESERVED.contains(&name.as_str())
                && !expr::reserved(name)
                && !crate::derived::Derived::ALL
                    .iter()
                    .flat_map(|d| d.datasets())
                    .any(|(n, _)| n == name)
                && !name.ends_with("_error"),
            CASE_BAD_VALUE,
            "[scalars.{name}]: a scalar name is letters, digits and _ (not starting with a digit) \
             and not one of the output fields (also the derived ones and names ending in \
             `_error`) or expression names ({})",
            RESERVED.join(", ")
        );
        let d = expr::value(
            &s.diffusivity,
            env,
            Vars::SPACE,
            &format!("scalars.{name}.diffusivity"),
        )?;
        if let Some(v) = d.constant() {
            crate::need!(
                v > 0.0 && v.is_finite(),
                CASE_RANGE,
                "[scalars.{name}] diffusivity must be > 0, is {v}"
            );
        }
        expr::value(
            &s.initial,
            env,
            Vars::SPACE,
            &format!("scalars.{name}.initial"),
        )?;
        if let Some(e) = &s.exact {
            expr::value(
                e,
                env,
                Vars::SPACE.with(time),
                &format!("scalars.{name}.exact"),
            )?;
        }
        expr::value(
            &s.source,
            &senv,
            Vars::SPACE.with(time).with(Vars::FIELDS),
            &format!("scalars.{name}.source"),
        )?;
        if let Some([lo, hi]) = s.bounds {
            crate::need!(
                lo < hi,
                CASE_RANGE,
                "[scalars.{name}] bounds must be [lower, upper] with lower < upper"
            );
        }
    }
    for (b, m) in tables {
        let Some(bc) = boundary.get(b) else {
            return Err(diag::err(
                Diagnostic::new(
                    diag::SCALAR_BOUNDARY,
                    format!(
                        "[boundary.{b}.scalar] belongs to no boundary condition `[boundary.{b}]`"
                    ),
                )
                .key(format!("boundary.{b}.scalar")),
            ));
        };
        for (n, t) in m {
            let key = format!("boundary.{b}.scalar.{n}");
            if !scalars.contains_key(n) {
                let names: Vec<&str> = scalars.keys().map(String::as_str).collect();
                return Err(diag::err(
                    Diagnostic::new(
                        diag::SCALAR_BOUNDARY,
                        format!(
                            "[{key}]: no scalar `{n}` in [scalars] (the case has {})",
                            if names.is_empty() {
                                "none".into()
                            } else {
                                names.join(", ")
                            }
                        ),
                    )
                    .key(key),
                ));
            }
            let sd = side(bc);
            if sd == Some(Side::Periodic) {
                crate::need!(
                    t.value.is_none() && t.flux.is_none(),
                    SCALAR_BOUNDARY,
                    "[{key}]: a periodic boundary takes `periodic` (\"periodic\" or \"heat-flux\"), \
                     not a value or a flux: the scalar comes across the pair"
                );
                crate::need!(
                    t.periodic.is_some(),
                    SCALAR_BOUNDARY,
                    "[{key}] needs `periodic` (\"periodic\" or \"heat-flux\")"
                );
                crate::need!(
                    t.bulk.is_none() || t.periodic == Some(PeriodicMode::HeatFlux),
                    SCALAR_BOUNDARY,
                    "[{key}]: `bulk` belongs to `periodic = \"heat-flux\"`"
                );
                if let Some(v) = t.bulk {
                    crate::need!(
                        v.is_finite(),
                        CASE_RANGE,
                        "[{key}] bulk must be a finite number"
                    );
                }
                continue;
            }
            crate::need!(
                t.periodic.is_none() && t.bulk.is_none(),
                SCALAR_BOUNDARY,
                "[{key}]: `periodic` and `bulk` belong to periodic boundaries"
            );
            crate::need!(
                t.value.is_some() != t.flux.is_some(),
                SCALAR_BOUNDARY,
                "[{key}] needs one of `value` and `flux`"
            );
            let allowed = match sd {
                Some(Side::WallLike) => true,
                Some(Side::Inlet) => t.value.is_some(),
                Some(Side::Outlet) => takes_backflow(bc) && t.value.is_some(),
                _ => false,
            };
            crate::need!(
                allowed,
                SCALAR_BOUNDARY,
                "[{key}]: a {} takes {} (outlets keep a zero normal gradient)",
                bc.type_name(),
                match sd {
                    Some(Side::Outlet) if takes_backflow(bc) =>
                        "a `value` (of what enters there), not a flux",
                    Some(Side::Inlet) => "a `value`, not a flux",
                    Some(Side::Outlet) => "no scalar condition",
                    _ => "no scalar condition here",
                }
            );
            let vars = Vars::SPACE.with(time);
            if let Some(v) = &t.value {
                expr::value(v, env, vars, &format!("{key}.value"))?;
            }
            if let Some(v) = &t.flux {
                expr::value(v, env, vars, &format!("{key}.flux"))?;
            }
        }
    }
    if !scalars.is_empty() {
        settings.validate(transient)?;
        // the periodic modes (D109 (4)): one sub-table per pair; the
        // heat-flux mode needs a temperature level that no fixed value sets
        let pairs = crate::bc::periodic_pairs(boundary)?;
        for name in scalars.keys() {
            let table = |b: &str| tables.get(b).and_then(|m| m.get(name));
            for p in &pairs {
                let (a, b) = (&p.spec.a, &p.spec.b);
                crate::need!(
                    table(a).is_none() || table(b).is_none(),
                    SCALAR_BOUNDARY,
                    "[boundary.{a}.scalar.{name}] and [boundary.{b}.scalar.{name}]: give the \
                     periodic mode of the pair on one of the two"
                );
                let heat_flux = [a, b]
                    .iter()
                    .any(|x| table(x).is_some_and(|t| t.periodic == Some(PeriodicMode::HeatFlux)));
                if !heat_flux {
                    continue;
                }
                for (bn, bc) in boundary {
                    let t = table(bn);
                    let fixed = match side(bc) {
                        Some(Side::Inlet) => true,
                        Some(Side::WallLike) => t.is_some_and(|t| t.value.is_some()),
                        _ => false,
                    };
                    crate::need!(
                        !fixed,
                        SCALAR_BOUNDARY,
                        "[boundary.{a}.scalar.{name}]: `periodic = \"heat-flux\"` with the fixed \
                         value of `{name}` on `{bn}`: the heat-flux mode is the trend of a flow \
                         heated by given fluxes only; with fixed values the developed field is \
                         plain periodic (use `periodic = \"periodic\"`) or decays exponentially \
                         (the wall-temperature mode of the energy stage)"
                    );
                }
            }
        }
    }
    Ok(())
}

/// How the boundary faces of one scalar are set.
#[derive(Debug, Clone)]
enum FaceRule {
    /// Zero normal gradient (a = 1, b = 0).
    ZeroGradient,
    /// Fixed value.
    Value(Value),
    /// Fixed diffusive flux into the domain; with d_n/Γ_f of the face.
    Flux(Value, f64),
    /// The value of the gas that enters through an outlet or a far field: a
    /// fixed value where the flow of the last iteration enters, a zero
    /// normal gradient where it leaves ([`Scalars::refresh_backflow`]).
    Backflow(Value),
}

/// One scalar on the device.
#[derive(Debug, Clone)]
struct Field {
    name: String,
    phi: Buf,
    grad: Buf3,
    psi: Buf,
    bc_a: Buf,
    bc_b: Buf,
    /// The jump per periodic face of the heat-flux mode (D109 (1)).
    jump: Option<Buf>,
    /// The heat-flux mode, if a pair has it.
    heat_flux: Option<HeatFlux>,
    lsq: Buf3,
    gamma: Buf,
    turb: TurbField,
    su: Option<Buf>,
    eps2: Option<Buf>,
    /// The vertex stencil of `limiter = "mlp"` on the device.
    mlp: Option<usize>,
    /// φⁿ, φⁿ⁻¹ and the φⁿ⁻¹ of the step before (taking a step back).
    old: Option<(Buf, Buf, Buf)>,
    /// The sliding mesh (D182): φⁿ and φⁿ⁻¹ with the data of the moved
    /// cells shifted, which the time term sees instead of `old`.
    content: Option<(Buf, Buf)>,
    /// The last valid value (D63).
    valid: Option<Buf>,
    bounds: (f64, f64),
    /// Integrated to first order in time in a BDF2 case: the fields of
    /// the fog (C5), whose sources are events (bursts of nucleation,
    /// activation) that BDF2 would carry on as trends.
    first_order: bool,
    rules: Vec<FaceRule>,
    /// The source S, when it is not zero.
    source: Option<Value>,
    time_dependent: bool,
    /// The settings of its solves (`[solver.scalar]`, the energy equation
    /// `[solver.energy]`).
    settings: ScalarSettings,
    /// The energy equation (stage 7a1): the temperature with its property
    /// refresh.
    energy: Option<Box<EnergyField>>,
    /// The reaction source per cell of a species of a reacting flow
    /// (SF2b, [φ]/s), added to `source`.
    reaction: Option<Vec<f64>>,
    /// The implicit part S_p ≤ 0 of the reaction source per cell (1/s;
    /// SF3, steady turbulent flames): the source is S_u + S_p φ, with
    /// `reaction` the part S_u; on the device and on the host.
    reaction_sp: Option<(Buf, Vec<f64>)>,
    /// The values of `source` per cell of the last upload (empty: none).
    source_cells: Vec<f64>,
    /// The kinematic molecular diffusivity Γ per face (m²/s) of a passive
    /// scalar: with a variable density (step 35, BFB-1a) the molecular
    /// ρ_f Γ_f follows the face density of each refresh.
    kin_gamma: Option<Vec<f64>>,
    /// `source` reads solution fields (`T`, scalars; step 35, BFB-1b): it
    /// is evaluated at the start of every solve from the current fields.
    field_source: bool,
    /// The boundary faces with `convective_only` (step 35, BFB-1): their
    /// face diffusivity is zero in every solve.
    no_diffusion: Vec<usize>,
}

/// A thermal condition per boundary face of the energy equation.
#[derive(Debug, Clone)]
enum ECond {
    /// Zero normal gradient.
    Zero,
    /// Fixed temperature.
    Temperature(Value),
    /// Heat flux into the fluid (W/m²).
    Flux(Value),
    /// h and T_amb.
    Convection(Value, Value),
}

/// The energy equation on the device and its host data (stage 7a1).
#[derive(Debug, Clone)]
struct EnergyField {
    /// The materials: the fluid first, then the solid regions (7d1).
    mats: Vec<crate::energy::Material>,
    /// The material of each cell (index into `mats`; 32 bits, D194: no
    /// fixed limit on the regions).
    mat_cell: Vec<u32>,
    /// The region of each material (`fluid` first).
    regions: Vec<String>,
    /// Refresh c_p, k and μ every outer iteration.
    dependent: bool,
    viscous_heating: bool,
    /// The friction heat per cell (W/m³) of a melt beside a gas
    /// ([`crate::rheology`]), in place of the one of the cell gradients.
    friction: Option<Vec<f64>>,
    /// The heat of the friction at walls where the liquid slips
    /// ([`crate::slip`]), per cell (W/m³).
    slip_heat: Option<Vec<f64>>,
    /// The potential −g·x (J/kg) of the cells and of the faces, for
    /// `pressure_work = "hydrostatic"` (empty without it).
    potential: (Vec<f64>, Vec<f64>),
    /// q''' (W/m³), if not zero.
    source: Option<Value>,
    /// ρ c_p per cell.
    capacity: Buf,
    /// Ċ_f = ṁ_f c_p,f per face.
    cflux: Buf,
    /// μ c_p and μ_eff c_p per face (the turbulent conductivity, D135).
    mu_cp: Buf,
    mu_eff_cp: Buf,
    /// Per boundary face.
    conds: Vec<ECond>,
    /// The faces of the outlets (boundary face index) with the temperature
    /// of their backflow (`[boundary.<outlet>.energy] temperature`), or
    /// none: where the flow enters through them the face takes that
    /// temperature (else the cell's of the last iteration) as a fixed
    /// value, so the inflow never takes from the diagonal of its cell.
    outflow: Vec<(usize, Option<Value>)>,
    /// The temperature (K) of boundary faces that the all-speed form sets
    /// (step 33, stage AS3: the static temperature of a total-temperature
    /// inlet and of the backflow of an outlet), sorted by face.
    face_temperature: Vec<(usize, f64)>,
    /// The coefficients (a, b) of the outlet faces at the last solve, in
    /// the order of `outflow`: the solve applies them, the boundary state
    /// between the iterations is a zero gradient, the summary books them.
    outflow_ab: Vec<(f64, f64)>,
    /// Host copies of the connectivity and geometry.
    owner: Vec<u32>,
    neighbour: Vec<u32>,
    /// The first periodic face (the number of interior faces without
    /// periodic faces, D29): a periodic face stands once on each side of
    /// its pair, so what a host loop adds per face goes to its owner alone.
    inner: usize,
    weight: Vec<f64>,
    /// d_n per boundary face.
    dn: Vec<f64>,
    /// Cell volumes.
    volume: Vec<f64>,
    /// c_p per cell and per face, k per face, of the last refresh.
    cp_cell: Vec<f64>,
    cp_face: Vec<f64>,
    k_face: Vec<f64>,
    /// The heat source per cell of the last refresh (W/m³), q''' + Φ.
    heat: Vec<f64>,
    /// Of `heat`, the heat release of the reactions of a reacting flow
    /// (W/m³, SF2b/SF3), empty without reactions: the first-law summary
    /// lists it as its own row.
    reaction_cell: Vec<f64>,
    /// Of `heat`, the pressure work of a closed volume of the last
    /// refresh: dp₀/dt (Pa/s) and Σ V dp₀/dt over the fluid cells (W);
    /// zero without it. The first-law summary takes it apart into the work
    /// on the moving walls and the storage of p₀ V.
    compression: (f64, f64),
    /// Cell centroids (the source expression).
    cells: Vec<[f64; 3]>,
    /// μ(T) per face of the last refresh, if the viscosity follows T.
    mu_face: Option<Vec<f64>>,
    /// The properties of a species mixture (stage SF1, `properties =
    /// "mixture"`): c_p per cell and face, λ and μ per face, in place of
    /// the fluid's.
    mixture: Option<MixtureProps>,
    /// With `properties = "mixture"`: what the h-form correction (D150)
    /// of the mixture takes, set before each refresh.
    mix_h: Option<MixtureEnthalpy>,
    /// Steady refreshes of the energy equation with a mixture so far, and
    /// the iteration from which the mixture's correction acts.
    mix_count: usize,
    mix_start: usize,
    /// `[energy] mixture_enthalpy`.
    mix_on: bool,
    /// h_s(T) per material, in which the equation is conservative (D150).
    h: Vec<crate::energy::Enthalpy>,
    /// The thermal wall function on the fluid side of the interface faces
    /// of a turbulent conjugate case (stage 7d5), with the slot of each
    /// face of the mesh (`u32::MAX`: none).
    iface: Option<(InterfaceWall, Vec<[u32; 2]>)>,
    /// Per boundary face the fluid part of its cell (`u32::MAX`: a solid)
    /// and the number of parts, for `[[output.exchangers]]`.
    streams: Option<(Vec<u32>, usize)>,
    /// The thermal law, its Pr_t (of the log layer) and the floor of ỹ⁺ at
    /// the interfaces.
    iface_law: (u32, f64),
    /// Pr_t per cell of the fluid regions with one of their own (D194,
    /// stage MF-C).
    prt_cell: Option<Vec<f64>>,
    /// Per interface face of the last refresh: the conductance of the fluid
    /// side times d_n (the `k_P/(1 − w)` of the series), for the face
    /// temperature of the report.
    iface_g: Vec<f64>,
    /// The conduction across region interfaces and in orthotropic solids
    /// (stage 7d2): contact resistances, one-sided gradients, cross terms.
    cond: Option<crate::conduction::Conduction>,
    /// The heat-flux mode on periodic pairs (D109 (1)).
    periodic: Vec<EnergyPeriodic>,
    /// With the heat-flux mode in a domain whose temperature no boundary
    /// fixes: the heat of all flux walls (W), which the jumps carry out.
    periodic_total: Option<f64>,
    /// The heat sources of single regions (`[[energy.sources]]`): the
    /// cells and the power density (W/m³) as a value of x, y, z, t.
    region_src: Vec<(Vec<u32>, RegionSrc)>,
    /// Unit normals of the faces (the normal conductivity of an
    /// orthotropic solid), when the case has one.
    normals: Vec<[f64; 3]>,
    /// The face area vectors S, when the case has an orthotropic solid.
    areas: Vec<[f64; 3]>,
    /// The factor on ρ c_p per material (thermal acceleration of the
    /// solids, D213; 1 for the fluid and every solid that is not
    /// accelerated).
    inertia: Vec<f64>,
    /// Fixed temperatures (mask, values) of the energy rows: the solids
    /// held while the conductance of the fluid side is measured (D213).
    frozen: Option<(Buf, Buf)>,
    /// Host copy of the mask of `frozen` (the ledger books the heat into
    /// the held cells, D204).
    held: Option<Vec<bool>>,
    /// S_p of the Robin conditions of the solid phase of the cycle loop
    /// (D204), per cell; allocated with the first solid phase.
    robin_sp: Option<Buf>,
    /// Heat added to cells (W per cell): the defect of the mean-flow model
    /// of the cycle loop's solid phase (D204).
    extra_heat: Option<Vec<f64>>,
    /// The sum of `extra_heat` that the rows of the last solve took (W):
    /// crystals and curing set the heat of the next step before the account
    /// of this one is taken.
    extra_taken: Option<f64>,
    /// Two fluids by the volume of fluid: ρ c_p per own cell of level n, the
    /// storage of the rows. As for the passive scalars
    /// ([`Scalars::set_storage`]) the step is then the conservative one,
    /// ((ρc_p)ⁿ⁺¹ Tⁿ⁺¹ − (ρc_p)ⁿ Tⁿ) V/Δt + Σ Ċ_f T_f.
    capacity_before: Option<Vec<f64>>,
    /// The variable density of the fluid (stage 7c), set by the flow
    /// after each refresh of ρ(T, p₀).
    var_rho: Option<VarRho>,
    /// The all-speed form (step 33, stage AS2): the source per cell
    /// (W/m³) that makes the residual of this equation the one of the
    /// total energy, set by the flow before each energy solve
    /// ([`crate::simplec::Flow::total_energy_source`]). It holds the work
    /// of the viscous stress, so `viscous_heating` is not read with it.
    total_energy: Option<Vec<f64>>,
    /// The all-speed form with a real gas (stage AS4b): c_p/c_p^ig per
    /// cell (with the halo), set by the flow before each energy solve. The
    /// heat capacity of the matrix (ρ c_p and the heat capacity flux) takes
    /// the c_p of the real gas, the h-form correction keeps the residual
    /// that of h_s(T): the departure of the enthalpy is in the source of
    /// the total energy.
    capacity_ratio: Option<Vec<f64>>,
    /// The all-speed form with the hybrid flux (stage AS3b): the
    /// coefficient k ρ̄ c̄_p (W/K) per interior face of the temperature part
    /// k ρ̄ c̄_p (T_P − T_N) of the shock flux, implicit in the matrix; set
    /// by the flow before each energy solve
    /// ([`crate::simplec::Flow::compressible_shock_faces`]).
    shock_faces: Option<Vec<f64>>,
    /// The matrix temperatures of the porous regions (D271), solved with
    /// the energy rows in one system.
    porous: Option<Box<crate::porous_energy::Matrix>>,
    /// The liquid fraction of melting materials (step 41, C1) with its
    /// latent rows.
    melt: Option<Box<crate::melting::Melt>>,
    /// ∫k dT of each melting material over its phases.
    kint: Vec<Option<crate::energy::Enthalpy>>,
    /// The heat of a two-way coupled spray (SP2b, D250), per spray cell
    /// (cell, Q + G T*, G): S = Q − G (T − T*) in W, G on the diagonal.
    spray_heat: Option<Vec<(u32, f64, f64)>>,
    /// The rows of the volume sources (step 35, BFB-4a).
    volume_heat: Option<VolumeHeat>,
    /// The latent heat of the phase change of a volume-of-fluid case (MP2):
    /// per interface cell (cell, Q + G T_sat, G) in W and W/K, the cell held
    /// near T_sat by S = Q − G (T − T_sat).
    phase_heat: Option<Vec<(u32, f64, f64)>>,
    /// The mass that leaves the cells through a phase-change interface
    /// (D401), as (cell, ṁ_out in kg/s): its sensible heat ṁ h(T) is in
    /// the heat balance only, the energy rows carry it in their
    /// convection.
    phase_carry: Option<Vec<(u32, f64)>>,
    /// The heat release of a reacting flow per cell (SF2b, W/m³).
    reaction_heat: Option<Vec<f64>>,
    /// Thermal radiation (R1b): per cell (cell, Q + G T*, G) in W and W/K,
    /// S = Q − G (T − T*), with Q the averaged net radiative power at the
    /// temperature T* of the last radiation call; and Q per row.
    radiation_heat: Option<RadiationRows>,
    /// What thermal radiation takes out of the domain by boundary (W, RA1):
    /// through openings and into walls at a fixed temperature, at the last
    /// radiation call.
    radiation_out: Vec<(String, f64)>,
    /// The walls of a radiating gas whose heat flow is not fixed by a
    /// temperature (BFB-3a): per boundary face (face, h_r, c, Q*), the net
    /// radiative flux into the surface q = c − h_r T_b (W/m²) that joins
    /// the wall's thermal condition, Q* its power at the last call (W).
    radiation_walls: Vec<(usize, f64, f64, f64)>,
    /// The heat release of a steady turbulent flame (SF3) linear in the
    /// species: q = A + Σ B_j Y_j per cell (W/m³), with Y_j the current
    /// mass fractions of the species fields `phi` (replaces
    /// `reaction_heat` in the energy rows).
    reaction_linear: Option<ReactionLinear>,
    /// What the refresh keeps on the device between its calls (GPU plan
    /// G2, [`light_refresh`]).
    kept: KeptRefresh,
}

/// The arrays of the energy refresh that stay on the device between its
/// calls (GPU plan G2): where the properties do not follow the
/// temperature, c_p per face and the face conductivity are the same in
/// every refresh, so they are uploaded only when they change, and the heat
/// capacity flux ṁ c_p (and μ c_p of a turbulence model) is a product on
/// the device.
#[derive(Debug, Clone, Default)]
struct KeptRefresh {
    /// c_p per face on the device (allocated by the first light refresh),
    /// with the values it holds.
    cp_face: Option<(Buf, Vec<f64>)>,
    /// The face conductivity that `gamma0` holds (the light refresh
    /// copies it to `gamma` on the device; empty: unknown).
    gamma0: Vec<f64>,
    /// ρ c_p per cell that the capacity buffer holds (empty: unknown).
    cap: Vec<f64>,
    /// The last refresh took the light path: `cp_face` is current.
    light: bool,
}

/// The heat release q = A + Σ_j B_j Y_j of a steady turbulent flame (SF3).
#[derive(Debug, Clone)]
struct ReactionLinear {
    a: Vec<f64>,
    b: Vec<Vec<f64>>,
    phi: Vec<Buf>,
}

/// The variable density of the fluid in the energy equation (stage 7c):
/// ρ per cell of the energy mesh (the solids keep their own), ∂ρ/∂t per
/// cell (the mass source of the continuity, for the ledger) and the
/// pressure work dp₀/dt of a closed volume (W/m³ in the fluid cells).
#[derive(Debug, Clone, Default)]
pub struct VarRho {
    /// ρ per cell (kg/m³); NaN where a solid keeps its own density.
    pub rho: Vec<f64>,
    /// ∂ρ/∂t per cell (kg/(m³ s)); empty outside a time step.
    pub drho_dt: Vec<f64>,
    /// dp₀/dt (Pa/s), the heat source of the pressure work in the fluid.
    pub pressure_work: f64,
    /// dp₀/dt per cell in place of the one value: the closed parts of
    /// several fluids, each with its own p₀ (empty without them).
    pub pressure_work_cells: Vec<f64>,
}

/// The properties of a species mixture for the energy equation and the
/// flow (stage SF1).
#[derive(Debug, Clone, Default)]
pub struct MixtureProps {
    /// c_p per cell (own and halo cells).
    pub cp_cell: Vec<f64>,
    /// c_p per face.
    pub cp_face: Vec<f64>,
    /// λ per face.
    pub k_face: Vec<f64>,
    /// μ per face.
    pub mu_face: Vec<f64>,
}

/// The h-form correction (D150) of a species mixture: the energy equation
/// is conservative in the sensible enthalpy of the mixture
/// h_s(T, Y) = Σ_i Y_i h_s,i(T), and its residual at convergence is that of
///
///   ∂(ρ h_s)/∂t + ∇·(ρ u h_s) = ∇·(λ ∇T) − ∇·(Σ_i h_s,i J_i) − Σ_i h°_f,i ω_i
///
/// (convection and storage in h_s, the enthalpy that the diffusion of the
/// species carries, the standard heat of reaction).
/// Mass fractions per species per cell.
type Fractions = Vec<Vec<f64>>;

#[derive(Debug, Clone, Default)]
struct MixtureEnthalpy {
    /// The species (closure last).
    species: Vec<foehncraft_kernels::species::Species>,
    /// Y per species per cell (own and halo cells), per boundary face.
    y: Vec<Vec<f64>>,
    yb: Vec<Vec<f64>>,
    /// Y per species of the two old levels of a transient case.
    old: Option<(Fractions, Fractions)>,
    /// ρD_i |S|²/(d·S) per face of each transported species (with the
    /// turbulent part of its last solve).
    diff: Vec<Vec<f64>>,
    /// The explicit diffusive mass flux of each transported species into
    /// the owner per face (kg/s) of the mixture-averaged diffusion (stage
    /// H0; empty otherwise).
    extra: Vec<Vec<f64>>,
    /// −V Σ_i h°_f,i ω_i per cell (W), with reactions.
    formation: Option<Vec<f64>>,
    /// An evaporating spray: the vapour species and the vapour mass source
    /// S_v per cell (cell, kg/s) of the iterate.
    spray: Option<(foehncraft_kernels::species::Species, Vec<(u32, f64)>)>,
    /// The liquid the fog hands over to parcels (C3, D400): the liquid
    /// species and the mass source per cell (cell, kg/s, ≤ 0).
    fog: Option<(foehncraft_kernels::species::Species, Vec<(u32, f64)>)>,
    /// The sensible enthalpy the drift of the fog's droplets brings each
    /// cell (W; C8); empty: none.
    fog_heat: Vec<f64>,
    /// Per transported species per interior face (stage AS8b, the low-Mach
    /// forms since stage AS8c), the increment Y_f − Y_U of the face value
    /// that its convection takes over the upwind value (the linear-upwind
    /// reconstruction with its limiter); empty: none. The energy then
    /// convects h_s(T_U, Y_f) in place of h_s(T_U, Y_U), so that it carries
    /// the enthalpy of the mass the species carry: with the upwind
    /// composition a hydrogen–air contact took the enthalpy of the
    /// hydrogen-rich side into the air beside it, which came out 48 K too
    /// hot (step page section 9.14).
    dy: Vec<Vec<f64>>,
    /// A real-gas mixture (Spray A, SA5, D317): every enthalpy above is
    /// h_s(T, Y) plus the departure of the equation of state, and the
    /// enthalpy a species carries its partial value.
    real: Option<crate::species::RealMixture>,
    /// Of a real-gas mixture, the partial departure enthalpies of the
    /// species (J/kg) per cell at the temperature of the refresh.
    partial: Vec<[f64; foehncraft_kernels::realfluid::MAX]>,
}

/// The partial departure enthalpies of the species of a real-gas mixture.
type Partial = [f64; foehncraft_kernels::realfluid::MAX];

/// The weight of the mixture's h-form correction in steady refresh `k`
/// (from 1) with the correction from iteration `start` on: 0 up to
/// `start`, then growing linearly to 1 over
/// [`crate::energy::MIXTURE_ENTHALPY_RAMP`] iterations.
fn mixture_weight(k: usize, start: usize) -> f64 {
    let ramp = crate::energy::MIXTURE_ENTHALPY_RAMP;
    if k <= start {
        0.0
    } else {
        ((k - start) as f64 / ramp as f64).min(1.0)
    }
}

impl MixtureEnthalpy {
    fn of(&self, y: &[Vec<f64>], i: usize, t: f64) -> f64 {
        let h: f64 = self
            .species
            .iter()
            .zip(y)
            .map(|(d, y)| y[i] * species_sensible(d, t))
            .sum();
        match &self.real {
            Some(r) => h + r.departure(&|k| y[k][i], t),
            None => h,
        }
    }

    /// The partial departure enthalpies of the fractions `y` at index `i`
    /// (zero for an ideal gas).
    fn partial_at(&self, y: &[Vec<f64>], i: usize, t: f64) -> Partial {
        self.real
            .as_ref()
            .map_or_else(Partial::default, |r| r.partial(&|k| y[k][i], t))
    }

    /// Those of the interior face between the cells `o` and `n`: the mean
    /// of the two.
    fn partial_face(&self, o: usize, n: usize) -> Partial {
        let mut p = Partial::default();
        if let (Some(a), Some(b)) = (self.partial.get(o), self.partial.get(n)) {
            for ((p, a), b) in p.iter_mut().zip(a).zip(b) {
                *p = 0.5 * (a + b);
            }
        }
        p
    }

    /// h_i − h_N of species `i` against the closure species at `t` with the
    /// partial departures `p`.
    fn over_closure(&self, i: usize, t: f64, p: &Partial) -> f64 {
        let n = self.species.len() - 1;
        let h = species_sensible(&self.species[i], t) - species_sensible(&self.species[n], t);
        if self.real.is_some() {
            h + p[i] - p[n]
        } else {
            h
        }
    }

    /// h_s of cell `c` at T.
    fn cell(&self, c: usize, t: f64) -> f64 {
        self.of(&self.y, c, t)
    }

    /// h_s of boundary face `fb` at T.
    fn face(&self, fb: usize, t: f64) -> f64 {
        self.of(&self.yb, fb, t)
    }

    /// h_s of cell `c` at T with the mass fractions of old level `k` (1, 2).
    fn cell_old(&self, k: usize, c: usize, t: f64) -> f64 {
        match &self.old {
            Some((y1, y2)) => self.of(if k == 1 { y1 } else { y2 }, c, t),
            None => self.cell(c, t),
        }
    }

    /// The enthalpy that the diffusion of the species carries into the
    /// owner through face `f` (W): Σ_i (h_s,i − h_s,N)(T_f) (ρD_i
    /// |S|²/(d·S) (Y_i,N − Y_i,P) + the explicit mixture-averaged flux),
    /// the closure species N taking the rest of the mass flux; `y_n` the
    /// neighbour's (or the boundary face's) fractions at index `j`, `p` the
    /// partial departures at the face.
    fn diffusion(
        &self,
        f: usize,
        o: usize,
        y_n: &[Vec<f64>],
        j: usize,
        t: f64,
        p: &Partial,
    ) -> f64 {
        let n = self.species.len();
        (0..n - 1)
            .map(|i| {
                let d = self.diff[i][f];
                let x = self.extra.get(i).map_or(0.0, |e| e[f]);
                if d == 0.0 && x == 0.0 {
                    return 0.0;
                }
                self.over_closure(i, t, p) * (d * (y_n[i][j] - self.y[i][o]) + x)
            })
            .sum()
    }
}

impl EnergyField {
    /// The true density of cell `c` (the variable one of the fluid in stage
    /// 7c, else that of its material; no thermal acceleration).
    fn cell_rho(&self, c: usize) -> f64 {
        match self.var_rho.as_ref().map(|v| v.rho[c]) {
            Some(r) if !r.is_nan() => r,
            _ => self.mats[self.mat_cell[c] as usize].rho,
        }
    }
}

/// The power density of a region source.
#[derive(Debug, Clone)]
enum RegionSrc {
    /// W/m³ as a value of x, y, z (t).
    Density(Value),
    /// W over the region (a value of t) and the region's volume.
    Power(Value, f64),
}

/// The fluid side of the interface faces of a turbulent conjugate case
/// (stage 7d5, stage 7 specification §9.4): the y⁺ of the fluid view's
/// wall treatment per face, with which the energy view puts the wall
/// conductance h_w = ρ c_p u*/T⁺ of the thermal wall function (D135) in
/// series with the solid half cell, q = (T_P − T_N)/(1/h_w + δ_N/k_N).
#[derive(Debug, Clone, Default)]
pub struct InterfaceWall {
    /// The interface faces (interior faces of the full mesh).
    pub faces: Vec<u32>,
    /// True where the fluid cell is the owner of the face.
    pub fluid_owner: Vec<bool>,
    /// The wall distance y_P of the fluid cell (that of the wall
    /// treatment).
    pub y: Vec<f64>,
    /// y* of the thermal law per face (the fluid view's wall data).
    pub y_star: Vec<f64>,
    /// The laminar viscosity per face (the fluid view's).
    pub mu: Vec<f64>,
    /// The thermal law is taken at ỹ* = max(y*, `y_floor`) (the scalable
    /// treatment).
    pub y_floor: f64,
}

/// The buffers of the flow the energy equation reads (stage 7a1).
#[derive(Debug, Clone, Copy)]
pub struct EnergyLink {
    /// The velocity gradients ∇u_i (viscous heating).
    pub grad_u: [Buf3; 3],
    /// The face viscosity of the momentum equations (μ, or μ + μ_t with a
    /// turbulence model).
    pub mu_face: Buf,
    /// A viscosity law sets the face viscosity (step 41, P1): the μ(T) of
    /// the material stays out.
    pub law: bool,
}

/// The heat-flux mode of one scalar on one periodic pair (D109 (1), (2)).
#[derive(Debug, Clone)]
struct HeatFlux {
    /// The pair.
    pair: usize,
    /// Per periodic face: −1 on side `a`, +1 on side `b` of the pair, 0
    /// on the faces of other pairs; jump = Δ · sign.
    sign: Buf,
    /// The input Q/ρ per second of the flux boundaries and the source
    /// (the unit of the scalar times m³/s), at the time of the values.
    q_in: f64,
    /// Δ of the last solve.
    delta: f64,
    /// Bulk value and the side it is given on (−1 `a`, +1 `b`), for the
    /// level of a steady run.
    bulk: (f64, f64),
    /// The faces of side `b`, their owners, the cells across (on side
    /// `a`) and the interpolation weights, for the bulk value.
    faces: Vec<u32>,
    owners: Vec<u32>,
    across: Vec<u32>,
    /// x_f − x_P and x_f − (x_N + T) per face of side `b`, for the face
    /// values from both sides with their gradients.
    to_face: Vec<([f64; 3], [f64; 3])>,
}

impl HeatFlux {
    /// The heat-flux mode on pair `k` of the periodic mesh `mesh`, with
    /// the bulk value and its side.
    fn on(
        dev: &mut dyn FlowDevice,
        mesh: &Mesh,
        geo: &Geometry,
        k: usize,
        bulk: (f64, f64),
    ) -> Result<Self> {
        let per = mesh.periodic.as_ref().context("a periodic mesh")?;
        let pair = &per.pairs[k];
        let np = per.len();
        let mut sign = vec![0.0; np];
        for f in pair.a_faces.clone() {
            sign[f - per.start] = -1.0;
        }
        for f in pair.b_faces.clone() {
            sign[f - per.start] = 1.0;
        }
        let sign_b = dev.alloc(np)?;
        dev.upload(sign_b, &sign)?;
        let faces: Vec<u32> = pair.b_faces.clone().map(|f| f as u32).collect();
        Ok(HeatFlux {
            pair: k,
            sign: sign_b,
            q_in: 0.0,
            delta: 0.0,
            bulk,
            owners: faces.iter().map(|&f| mesh.owner[f as usize]).collect(),
            across: faces.iter().map(|&f| mesh.neighbour[f as usize]).collect(),
            to_face: faces
                .iter()
                .map(|&f| {
                    let f = f as usize;
                    let xf = geo.face_centroid[f];
                    let xo = geo.cell_centroid[mesh.owner[f] as usize];
                    let xn = geo.cell_centroid[mesh.neighbour[f] as usize];
                    let t = per.shift[f - per.start];
                    (
                        [xf[0] - xo[0], xf[1] - xo[1], xf[2] - xo[2]],
                        [
                            xf[0] - xn[0] - t[0],
                            xf[1] - xn[1] - t[1],
                            xf[2] - xn[2] - t[2],
                        ],
                    )
                })
                .collect(),
            faces,
        })
    }
}

/// The largest implicit relaxation of a steady energy solve with the
/// heat-flux mode of a periodic pair in a domain without a fixed
/// temperature (see [`Scalars::solve`]).
pub const PERIODIC_ENERGY_RELAXATION: f64 = 0.9;

/// The heat-flux mode of the energy equation on one periodic pair (D109
/// (1)): the fluid part of the pair gains the heat Q through its walls and
/// interfaces, T jumps by Δ = Q/Σ ṁ c_p per period, and the part is shifted
/// after each steady solve so that its bulk temperature is the given one.
#[derive(Debug, Clone)]
struct EnergyPeriodic {
    /// The pair, its jump and bulk value (Δ in K).
    hf: HeatFlux,
    /// The cells of the fluid part (of the energy mesh) and per cell
    /// whether it is one of them.
    cells: Vec<u32>,
    member: Vec<bool>,
    /// The heat flow of the given flux walls of the part (W).
    q_walls: f64,
    /// Q of the last jump (W) and Σ ṁ c_p through side `b` (W/K).
    q: f64,
    capacity_flow: f64,
}

/// Device copy of one scalar on the host (restart, output).
#[derive(Debug, Clone, PartialEq)]
pub struct ScalarState {
    /// Name.
    pub name: String,
    /// Cell values.
    pub phi: Vec<f64>,
    /// Transient: the cell values of the level before (φⁿ⁻¹ of the next
    /// step).
    pub old: Option<Vec<f64>>,
    /// The limiter value ψ per cell of `limiter = "mlp"` (D237): its
    /// relaxation (`limiter_relaxation`) carries ψ from one outer iteration
    /// to the next, so a restart needs it to continue bit-identically.
    /// `None` with the other limiters, which keep no memory.
    pub psi: Option<Vec<f64>>,
    /// The boundary coefficients of the last solve.
    pub wall: Option<ScalarWall>,
}

/// The boundary values of a scalar per boundary face: φ_b = a φ_P + b and
/// the face diffusivity Γ_f = ρ (Γ + ν_t/Pr_t) (the wall function included
/// on the walls of a turbulent flow).
#[derive(Debug, Clone, PartialEq)]
pub struct ScalarWall {
    /// a per boundary face (0: fixed value).
    pub a: Vec<f64>,
    /// b per boundary face.
    pub b: Vec<f64>,
    /// ρ Γ per boundary face; of the temperature, whose equation is
    /// weighted with ρ c_p, the conductivity k.
    pub gamma: Vec<f64>,
    /// The temperature: ρ c_p of the cell of each boundary face (J/(m³ K)),
    /// for the dimensionless wall temperature; none for the other scalars
    /// (and in restart files).
    pub capacity: Option<Vec<f64>>,
}

/// Results of the scalar solves of one outer iteration.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ScalarResiduals {
    /// Scaled residual per scalar (before the solve, as the momentum's).
    pub residual: Vec<f64>,
    /// BiCGStab iterations per scalar (all sweeps).
    pub iterations: Vec<usize>,
    /// Cells where the bounded BDF2 fell back to first order, per scalar.
    pub first_order: Vec<usize>,
}

impl ScalarResiduals {
    /// No scalars.
    pub fn is_empty(&self) -> bool {
        self.residual.is_empty()
    }
}

/// Time terms of the scalars in a step.
#[derive(Debug, Clone, Copy)]
pub struct StepTime {
    /// Time of the new level (s).
    pub time: f64,
    /// Δt (s).
    pub dt: f64,
    /// a₀, a₁, a₂.
    pub a: [f64; 3],
}

/// The reaction source of one species per cell, S_u, and its implicit part
/// S_p (SF3: the source is S_u + S_p Y).
pub type SpeciesReaction<'a> = (&'a [f64], Option<&'a [f64]>);

/// The passive scalars of a flow on its device.
pub struct Scalars {
    fields: Vec<Field>,
    /// Settings.
    pub settings: ScalarSettings,
    nc: usize,
    cp: Buf,
    cn: Buf,
    bf: Buf,
    val: Buf,
    rhs: Buf,
    diag: Buf,
    order: Buf,
    /// Boundary face centroids (for the expressions).
    xf: Vec<[f64; 3]>,
    /// The solution fields the sources may read, variable 4 + i of their
    /// programs ([`source_env`]; step 35, BFB-1b).
    source_fields: Vec<String>,
    /// The cell centroids, for the sources that read solution fields.
    source_cells_x: Vec<[f64; 3]>,
    /// ρ |S| per boundary face and ρ V per cell (the heat input of the
    /// heat-flux mode).
    rho_area: Vec<f64>,
    rho_volume: Vec<f64>,
    /// The last boundary time the time-dependent values were set for.
    t_set: f64,
    /// The time terms of the last step solved (the heat storage of the
    /// balance, stage 7d6).
    /// Two fluids by the volume of fluid: ρⁿ (Vⁿ/Vⁿ⁺¹) per cell, the storage
    /// of the passive scalars in a time step ([`Scalars::set_storage`]).
    storage: Option<Buf>,
    last_step: Option<StepTime>,
    /// The vertex stencil on the device, once a field uses
    /// `limiter = "mlp"` (one per mesh, shared by the fields); on a
    /// periodic mesh with the cells across the pairs.
    vert: Option<usize>,
    /// The vertex stencil of the fields that jump across a periodic pair
    /// (the heat-flux mode): the cells on a vertex's own side of the pair.
    vert_side: Option<usize>,
    /// The factors of `limiter_epsilon_scaling = "cell"` on the device.
    eps_cell: Option<Buf>,
    /// The species of a mixture (stage SF1): their fields among the
    /// scalars and the mixture of the last refresh.
    species: Option<Box<crate::species::Link>>,
    /// The phase change of a fog in a reacting flow (C11):
    /// [`Self::set_phase_reaction`].
    #[allow(clippy::type_complexity)]
    phase_reaction: Option<(Vec<Vec<f64>>, Vec<f64>)>,
    /// The source buffer of a species with the explicit part of the
    /// mixture-averaged diffusion (stage H0) added.
    extra_su: Option<Buf>,
    /// The wall faces of the LES wall model (step 37): their wall flux
    /// comes from the exchange point ([`crate::les_wall`]).
    les_wall: crate::les::WallHeat,
    /// The vapour and the mass a spray gives the gas (SP4, SP5), per
    /// spray cell, for the species equations.
    spray_species: Option<SpraySpecies>,
    /// The source buffers (S_u, S_p) of the fields that take the spray.
    spray_bufs: BTreeMap<String, (Buf, Buf)>,
    /// The liquid the fog hands over to parcels in the step (fog track C3,
    /// D400).
    fog_sink: Option<FogSink>,
    /// The mass the volume sources put in (step 35, BFB-4a).
    volume_species: Option<VolumeSpecies>,
    /// The face diffusivity ρΓ (molecular and turbulent) of the last
    /// assembly of each species field (by field index), for the ledger:
    /// the mixture refresh at the end of a solve puts the molecular one
    /// back into the field's buffer, and the boundary diffusion of a
    /// turbulent inlet booked with it fell short (BFB-4a: 2.8 % of the
    /// carbon of a source next to a bed inlet went unbooked)
    gamma_used: BTreeMap<usize, Vec<f64>>,
    /// The all-speed form with the hybrid flux (step 33, stage AS7): the
    /// coefficient k ρ̄ (kg/s) per interior face of the part k ρ̄ (Y_P − Y_N)
    /// of the shock flux of each mass fraction, implicit in the species
    /// rows (empty: no shock face).
    shock_mass: Option<Vec<f64>>,
    /// The device copies of the shock-flux coefficients of the energy
    /// equation (0) and of the mass fractions (1), GPU plan G1c.
    shock_slots: [ShockSlot; 2],
    /// The interior faces of the mesh.
    n_interior: usize,
    /// A variable density in a time step (stage AS7 for the all-speed form,
    /// stage AS8c for the low-Mach forms): per own cell (ρ_k − ρ)/(ρ Δt)
    /// (1/s) of the density levels k = n, n − 1, with which the species
    /// rows store ρY conservatively (empty: none).
    species_storage: Option<Vec<[f64; 2]>>,
    /// Passive scalars whose diffusivities a flamelet table sets (the
    /// mixture fraction, the progress variable and the slow species of a
    /// table, stages H2c and H4): [`Self::set_passive_density`] leaves
    /// them alone. Their rows store ρφ as every passive scalar does.
    conservative: Vec<String>,
    /// Steady runs: the species rows solved without under-relaxation (a
    /// flamelet table holds them at its mass fractions through a stiff
    /// source; under-relaxed, the source of an unconverged iteration would
    /// be κ (1 − α) times the change of the table, stage H2c).
    unrelaxed_species: bool,
    /// Steady runs: the species before the energy equation (stage H3:
    /// steady finite-rate chemistry, whose heat release is linear in the
    /// species of the energy refresh and must take the fractions this
    /// iteration's rows convert to; see [`Self::set_species_before_energy`]).
    species_before_energy: bool,
    /// S_u and S_p of the species rows with that storage, per field.
    storage_bufs: BTreeMap<usize, (Buf, Buf)>,
    /// The pseudo-time coefficient ρ c_p V/Δτ_P per cell of the energy
    /// equation in a steady all-speed run with a step per cell (step 33,
    /// stage AS9a); `None`: the steady energy row without one.
    pub(crate) energy_pseudo: Option<Buf>,
    /// ρΓ = 0 per face: the face values of the species' convection alone.
    zero_faces: Option<Buf>,
    /// Scratch per face and per boundary face for the turbulent face
    /// diffusivities of the species ([`Scalars::species_turbulent_gamma`]).
    turbulent_scratch: Option<(Buf, Buf)>,
    /// The gradient and the limiter of one species per cell and the face
    /// coefficients (c_P, c_N, b) of its convection, for the face
    /// composition of the face density ([`Scalars::species_face_molar`]):
    /// its own buffers, because the energy ledger reads the coefficients
    /// of the last energy solve after the density refresh.
    face_scratch: Option<(Buf3, [Buf; 5])>,
}

/// The liquid the fog hands over to parcels in a time step (fog track C3,
/// D400): a sink of the gas at the gas's own state. Per cell (cell, m) with
/// m ≥ 0 the mass (kg/s) the liquid species loses and the continuity with
/// it; in the non-conservative form of the equations (D116) the liquid
/// field takes −m (on the diagonal, so that it stays ≥ 0) and every field
/// +m Y (the concentration by the mass removed), so that the conserved
/// liquid loses exactly m and the other species nothing. The energy
/// equation gets no T-form source (the mass leaves at the cell's
/// temperature); the mixture's h-form correction takes −m (h_s,l − h_s).
#[derive(Debug, Clone, Default)]
pub struct FogSink {
    /// The scalar field of the liquid species (`Y_H2O(L)`).
    pub field: String,
    /// (cell, m) with m ≥ 0 (kg/s).
    pub rows: Vec<(u32, f64)>,
    /// The liquid that deposits on the walls in the step (fog track C8,
    /// D513): a sink like that of `rows`.
    pub deposit: Vec<(u32, f64)>,
    /// The drift of the droplets relative to the gas (C8): per field its
    /// net flow into every cell (kg/s times the field), explicit; the
    /// mass flows of the species sum to zero in a cell. The deposited
    /// moments are in it, the deposited liquid is not.
    pub drift: Vec<(String, Vec<f64>)>,
    /// The sensible enthalpy the drift brings a cell (W); empty: none.
    pub heat: Vec<f64>,
}

impl FogSink {
    /// The liquid that leaves the gas: to parcels, then to the walls.
    pub fn sinks(&self) -> impl Iterator<Item = &(u32, f64)> {
        self.rows.iter().chain(&self.deposit)
    }
}

/// The sources of an evaporating spray in the species equations (SP4,
/// SP5, D250). Per spray cell (cell, a, b, s_c, ρV): the vapour the cell
/// receives is S_v(Y) = a − b Y (kg/s, the value plus the chord slope of
/// the records, a = E + β Y*), the continuity takes s_c (kg/s, S_v of the
/// iterate before the pressure solve). In the non-conservative form of the
/// equations (D116) the vapour field takes S_v(Y) − Y s_c and every other
/// field −Y s_c (the dilution by the mass added), so that the conserved
/// vapour gains exactly S_v and the other species nothing.
#[derive(Debug, Clone, Default)]
pub struct SpraySpecies {
    /// The scalar field of the vapour (`Y_H2O`).
    pub vapour: String,
    /// (cell, a, b, s_c, ρ V).
    pub rows: Vec<(u32, f64, f64, f64, f64)>,
    /// Where the vapour comes from.
    pub origin: VapourOrigin,
}

/// The source of the vapour rows of [`SpraySpecies`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum VapourOrigin {
    /// Evaporating droplets (SP4, SP5).
    #[default]
    Spray,
    /// The moist matrix of porous regions ([`crate::moisture`]).
    BedMoisture,
}

impl VapourOrigin {
    /// The name in the ledger.
    pub fn label(self) -> &'static str {
        match self {
            Self::Spray => "spray",
            Self::BedMoisture => "bed moisture",
        }
    }
}

/// The mass the volume sources put in (step 35, BFB-4a), for the species
/// and scalar rows: per cell and source (cell, S_m > 0 in kg/s, source,
/// ρ V of the current density). In the non-conservative form of the
/// equations (D116) a field takes S_m (φ_s − φ), with φ_s the value the
/// source carries (0 where it carries none), the dilution −S_m φ on the
/// diagonal; mass that leaves takes the cell's own values and needs no row.
#[derive(Debug, Clone, Default)]
pub struct VolumeSpecies {
    /// (cell, S_m, source, ρ V).
    pub rows: Vec<(u32, f64, u32, f64)>,
    /// What the mass of each source carries.
    pub carried: Vec<crate::sources::Carried>,
}

/// The rows of the volume sources in the energy equation (step 35,
/// BFB-4a): the mass, the heat and the exchange per cell and source, and
/// the value-plus-slope rows of the last refresh.
#[derive(Debug, Clone, Default)]
pub struct VolumeHeat {
    /// The rows of the sources.
    pub rows: Vec<crate::sources::Row>,
    /// What the mass of each source carries.
    pub carried: Vec<crate::sources::Carried>,
    /// (cell, Q + G T*, G) per row of the last refresh: S = Q − G (T − T*)
    /// in W, with S_m (h_s(T_s, Y_s) − h_s(T*, Y)) + power + G_x (T_amb −
    /// T*) in Q and S_m c_p + G_x in G.
    pub last: Vec<(u32, f64, f64)>,
    /// Whether the last refresh took the mixture's h_s(T, Y) (the h-form
    /// of a species mixture) or the material's h(T).
    pub mixture: bool,
}

impl SpraySpecies {
    /// The source of field `is_vapour` at the value `y` of row `r` (kg/s).
    pub fn source(r: &(u32, f64, f64, f64, f64), is_vapour: bool, y: f64) -> f64 {
        let (_, a, b, sc, _) = *r;
        if is_vapour {
            a - b * y - sc * y
        } else {
            -sc * y
        }
    }
}

/// What a solid that melts does to the flow (step 41, C2 and C4).
pub(crate) struct MeltDrag {
    /// The drag per volume and velocity in every cell (kg/(m³ s)).
    pub drag: Vec<f64>,
    /// With a sharp front: the factor on the friction of every interior
    /// face.
    pub friction: Option<Vec<f64>>,
}

impl Scalars {
    /// The scalars of a case on the device `dev` of a flow with the
    /// discretisation `disc`.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        dev: &mut dyn FlowDevice,
        mesh: &Mesh,
        geo: &Geometry,
        disc: &Discretisation,
        rho: f64,
        scalars: &BTreeMap<String, ScalarSection>,
        tables: &BTreeMap<String, BTreeMap<String, ScalarBoundary>>,
        boundary: &BTreeMap<String, BoundaryCondition>,
        settings: &ScalarSettings,
        env: &Env,
        energy: bool,
        transient: bool,
    ) -> Result<Self> {
        let (nc, nf, ni) = (disc.n_cells, disc.n_faces, disc.n_interior);
        let senv = source_env(env, scalars, energy);
        let nb = nf - ni;
        let stored = disc.sell.stored();
        let time = if transient { Vars::T } else { Vars::NONE };
        // boundary of each boundary face
        let mut fb_boundary = vec![0usize; nb];
        for (bi, p) in mesh.boundaries.iter().enumerate() {
            for f in p.range() {
                fb_boundary[f - ni] = bi;
            }
        }
        let xf: Vec<[f64; 3]> = (ni..nf).map(|f| geo.face_centroid[f]).collect();
        // d_n = (x_f − x_P)·n̂ per boundary face
        let dn: Vec<f64> = (ni..nf)
            .map(|f| {
                let (s, _) = geo.normal_area(f);
                let o = mesh.owner[f] as usize;
                let d = [
                    geo.face_centroid[f][0] - geo.cell_centroid[o][0],
                    geo.face_centroid[f][1] - geo.cell_centroid[o][1],
                    geo.face_centroid[f][2] - geo.cell_centroid[o][2],
                ];
                d[0] * s[0] + d[1] * s[1] + d[2] * s[2]
            })
            .collect();
        let mut fields = Vec::new();
        let (mut vert, mut vert_side) = (None, None);
        let eps_cell = if settings.limiter == LimiterKind::Mlp
            && settings.limiter_epsilon_scaling == EpsilonScaling::Cell
            && !scalars.is_empty()
        {
            let b = dev.alloc(nc)?;
            let f = crate::limiter::cell_factors(&disc.cell_volume[..nc], dev.comm().as_ref());
            dev.upload(b, &f)?;
            Some(b)
        } else {
            None
        };
        for (name, s) in scalars {
            let dif = expr::value(
                &s.diffusivity,
                env,
                Vars::SPACE,
                &format!("scalars.{name}.diffusivity"),
            )?;
            let gam_face: Vec<f64> = (0..nf).map(|f| dif.at(geo.face_centroid[f], 0.0)).collect();
            if let Some(f) = gam_face.iter().position(|g| !(*g > 0.0 && g.is_finite())) {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::EXPR_VALUE,
                        format!(
                            "[scalars.{name}] diffusivity is {} at the face centroid {:?}; it must be > 0",
                            gam_face[f], geo.face_centroid[f]
                        ),
                    )
                    .key(format!("scalars.{name}.diffusivity")),
                ));
            }
            // the face rules and the stencil points of the gradient
            let mut points = BTreeMap::new();
            let mut rules = Vec::with_capacity(nb);
            let mut time_dependent = false;
            let mut per_boundary: Vec<FaceRule> = Vec::new();
            for p in &mesh.boundaries {
                let bc = boundary.get(&p.name);
                let t = tables.get(&p.name).and_then(|m| m.get(name));
                let key = format!("boundary.{}.scalar.{name}", p.name);
                let rule = match (bc.and_then(side), t) {
                    (Some(Side::Outlet), Some(ScalarBoundary { value: Some(v), .. })) => {
                        FaceRule::Backflow(expr::value(
                            v,
                            env,
                            Vars::SPACE.with(time),
                            &format!("{key}.value"),
                        )?)
                    }
                    (_, Some(ScalarBoundary { value: Some(v), .. })) => FaceRule::Value(
                        expr::value(v, env, Vars::SPACE.with(time), &format!("{key}.value"))?,
                    ),
                    (_, Some(ScalarBoundary { flux: Some(v), .. })) => FaceRule::Flux(
                        expr::value(v, env, Vars::SPACE.with(time), &format!("{key}.flux"))?,
                        0.0,
                    ),
                    (Some(Side::Inlet), _) => FaceRule::Value(Value::Number(0.0)),
                    _ => FaceRule::ZeroGradient,
                };
                let kind = match rule {
                    FaceRule::Value(_) => BoundaryKind::FixedValue,
                    _ => BoundaryKind::ZeroGradient,
                };
                match &rule {
                    FaceRule::Value(v) | FaceRule::Flux(v, _) | FaceRule::Backflow(v) => {
                        time_dependent |= v.uses().time();
                    }
                    FaceRule::ZeroGradient => {}
                }
                points.insert(p.name.clone(), kind);
                per_boundary.push(rule);
            }
            let convective: Vec<bool> = mesh
                .boundaries
                .iter()
                .map(|p| {
                    tables
                        .get(&p.name)
                        .and_then(|m| m.get(name))
                        .is_some_and(|t| t.convective_only)
                })
                .collect();
            for (p, &c) in mesh.boundaries.iter().zip(&convective) {
                if c {
                    let ok = boundary.get(&p.name).and_then(side) == Some(Side::Inlet)
                        && tables
                            .get(&p.name)
                            .and_then(|m| m.get(name))
                            .is_some_and(|t| t.value.is_some());
                    anyhow::ensure!(
                        ok,
                        "[boundary.{}.scalar.{name}] convective_only needs an inlet and a `value`",
                        p.name
                    );
                }
            }
            let no_diffusion: Vec<usize> =
                (0..nb).filter(|&fb| convective[fb_boundary[fb]]).collect();
            for fb in 0..nb {
                let r = per_boundary[fb_boundary[fb]].clone();
                rules.push(match r {
                    FaceRule::Flux(v, _) => {
                        // b = g d_n with g = q/Γ_f
                        FaceRule::Flux(v, dn[fb] / gam_face[ni + fb])
                    }
                    r => r,
                });
            }
            let lsq = crate::simplec::lsq_with(mesh, geo, &points)?;
            let mut put = |v: &[f64]| -> Result<Buf> {
                let b = dev.alloc(v.len())?;
                dev.upload(b, v)?;
                Ok(b)
            };
            let lsq_b = Buf3 {
                x: put(&lsq.x)?,
                y: put(&lsq.y)?,
                z: put(&lsq.z)?,
            };
            let gamma = put(&gam_face.iter().map(|g| rho * g).collect::<Vec<_>>())?;
            let turb = {
                anyhow::ensure!(
                    s.turbulent_prandtl > 0.0 && s.turbulent_prandtl.is_finite(),
                    "[scalars.{name}] turbulent_prandtl is {}; it must be > 0",
                    s.turbulent_prandtl
                );
                TurbField {
                    gamma0: put(&gam_face.iter().map(|g| rho * g).collect::<Vec<_>>())?,
                    fq: put(&vec![0.0; nb])?,
                    law: s.wall_function.law(s.turbulent_prandtl_model),
                    prt_model: s.turbulent_prandtl_model.code(),
                    prt: s.turbulent_prandtl_model.log_layer(s.turbulent_prandtl),
                    prt_face: None,
                    dn: dn.clone(),
                    gamma_turbulent: Vec::new(),
                }
            };
            let a: Vec<f64> = rules
                .iter()
                .map(|r| {
                    if matches!(r, FaceRule::Value(_)) {
                        0.0
                    } else {
                        1.0
                    }
                })
                .collect();
            let bc_a = put(&a)?;
            let ini = expr::value(
                &s.initial,
                env,
                Vars::SPACE,
                &format!("scalars.{name}.initial"),
            )?;
            let phi0: Vec<f64> = (0..nc).map(|c| ini.at(geo.cell_centroid[c], 0.0)).collect();
            let phi = put(&phi0)?;
            let bc_b = dev.alloc(nb)?;
            let src = expr::value(
                &s.source,
                &senv,
                Vars::SPACE.with(time).with(Vars::FIELDS),
                &format!("scalars.{name}.source"),
            )?;
            let field_source = src.uses().fields();
            let source = (src.constant() != Some(0.0)).then_some(src);
            time_dependent |= source.as_ref().is_some_and(|v| v.uses().time());
            let su = match &source {
                Some(_) => Some(dev.alloc(nc)?),
                None => None,
            };
            let eps2 = if settings.limiter == LimiterKind::Venkatakrishnan {
                let e = disc.venkat_eps2(settings.limiter_k);
                let b = dev.alloc(nc)?;
                dev.upload(b, &e)?;
                Some(b)
            } else {
                None
            };
            // (a scalar that jumps across a periodic pair, the heat-flux
            // mode, keeps the bounds of the cells on its own side of it)
            let jumps = tables.values().any(|m| {
                m.get(name)
                    .is_some_and(|t| t.periodic == Some(PeriodicMode::HeatFlux))
            });
            let mlp = if settings.limiter == LimiterKind::Mlp {
                let slot = if jumps { &mut vert_side } else { &mut vert };
                if slot.is_none() {
                    *slot = Some(dev.vertex_setup(&crate::limiter::vertex_stencil(mesh, !jumps))?);
                }
                *slot
            } else {
                None
            };
            let psi = dev.alloc(nc)?;
            dev.fill(psi, 1.0)?;
            let old = if transient {
                Some((dev.alloc(nc)?, dev.alloc(nc)?, dev.alloc(nc)?))
            } else {
                None
            };
            let bounds = s
                .bounds
                .map_or((f64::NEG_INFINITY, f64::INFINITY), |[l, h]| (l, h));
            // the heat-flux mode of a periodic pair (D109 (1))
            let mut heat_flux = None;
            let mut jump = None;
            if let Some(per) = &mesh.periodic {
                for (k, pair) in per.pairs.iter().enumerate() {
                    let given =
                        [(&pair.a, -1.0), (&pair.b, 1.0)]
                            .into_iter()
                            .find_map(|(b, sd)| {
                                tables
                                    .get(b)
                                    .and_then(|m| m.get(name))
                                    .filter(|t| t.periodic == Some(PeriodicMode::HeatFlux))
                                    .map(|t| (t.bulk.unwrap_or(0.0), sd))
                            });
                    let Some(bulk) = given else { continue };
                    anyhow::ensure!(
                        heat_flux.is_none(),
                        "[scalars.{name}]: the heat-flux mode on more than one periodic pair"
                    );
                    jump = Some(dev.alloc(per.len())?);
                    heat_flux = Some(HeatFlux::on(dev, mesh, geo, k, bulk)?);
                }
            }
            fields.push(Field {
                first_order: false,
                name: name.clone(),
                phi,
                grad: Buf3 {
                    x: dev.alloc(nc)?,
                    y: dev.alloc(nc)?,
                    z: dev.alloc(nc)?,
                },
                psi,
                bc_a,
                bc_b,
                jump,
                heat_flux,
                lsq: lsq_b,
                gamma,
                turb,
                su,
                eps2,
                mlp,
                old,
                content: None,
                valid: None,
                bounds,
                rules,
                source,
                time_dependent,
                settings: settings.clone(),
                energy: None,
                reaction: None,
                reaction_sp: None,
                source_cells: Vec::new(),
                kin_gamma: Some(gam_face.clone()),
                field_source,
                no_diffusion,
            });
        }
        let mut s = Self {
            fields,
            settings: settings.clone(),
            nc,
            cp: dev.alloc(nf)?,
            cn: dev.alloc(nf)?,
            bf: dev.alloc(nf)?,
            val: dev.alloc(stored)?,
            rhs: dev.alloc(nc)?,
            diag: dev.alloc(nc)?,
            order: dev.alloc(nc)?,
            xf,
            source_fields: senv.fields.clone(),
            source_cells_x: geo.cell_centroid[..nc].to_vec(),
            rho_area: (ni..nf).map(|f| rho * geo.normal_area(f).1).collect(),
            rho_volume: geo.cell_volume[..nc].iter().map(|v| rho * v).collect(),
            t_set: f64::NAN,
            storage: None,
            last_step: None,
            vert,
            vert_side,
            eps_cell,
            species: None,
            phase_reaction: None,
            extra_su: None,
            les_wall: crate::les::WallHeat::default(),
            spray_species: None,
            spray_bufs: BTreeMap::new(),
            fog_sink: None,
            volume_species: None,
            gamma_used: BTreeMap::new(),
            shock_mass: None,
            shock_slots: Default::default(),
            n_interior: ni,
            species_storage: None,
            conservative: Vec::new(),
            unrelaxed_species: false,
            species_before_energy: false,
            storage_bufs: BTreeMap::new(),
            energy_pseudo: None,
            zero_faces: None,
            turbulent_scratch: None,
            face_scratch: None,
        };
        let cells: Vec<[f64; 3]> = geo.cell_centroid[..nc].to_vec();
        s.set_values(dev, &cells, 0.0, true)?;
        Ok(s)
    }

    /// The sources that read solution fields (step 35, BFB-1b), from the
    /// current cell values of `T` and the scalars: explicit, renewed at
    /// the start of every solve (an outer iteration, a time step).
    fn refresh_field_sources(&mut self, dev: &mut dyn FlowDevice, t: f64) -> Result<()> {
        if !self.fields.iter().any(|f| f.field_source) {
            return Ok(());
        }
        let cells = &self.source_cells_x;
        let n = cells.len();
        let mut vals: Vec<Vec<f64>> = Vec::with_capacity(self.source_fields.len());
        for name in &self.source_fields {
            let f = if name == "T" {
                self.fields.iter().find(|f| f.energy.is_some())
            } else {
                self.fields
                    .iter()
                    .find(|f| f.energy.is_none() && f.name == *name)
            };
            let Some(f) = f else {
                anyhow::bail!("a source reads `{name}`, which this run does not solve");
            };
            let mut v = dev.download(f.phi)?;
            v.truncate(n);
            vals.push(v);
        }
        let mut vars = vec![0.0; 4 + vals.len()];
        for f in &mut self.fields {
            if !f.field_source {
                continue;
            }
            let (Some(src), Some(su)) = (&f.source, f.su) else {
                continue;
            };
            let src_v: Vec<f64> = cells
                .iter()
                .enumerate()
                .map(|(c, x)| {
                    vars[..3].copy_from_slice(x);
                    vars[3] = t;
                    for (k, v) in vals.iter().enumerate() {
                        vars[4 + k] = v[c];
                    }
                    src.at_vars(&vars)
                })
                .collect();
            match &f.reaction {
                Some(r) => {
                    let v: Vec<f64> = src_v.iter().zip(r).map(|(a, b)| a + b).collect();
                    dev.upload(su, &v)?;
                }
                None => dev.upload(su, &src_v)?,
            }
            f.source_cells = src_v;
        }
        Ok(())
    }

    /// Number of scalars.
    pub fn len(&self) -> usize {
        self.fields.len()
    }

    /// No scalars.
    pub fn is_empty(&self) -> bool {
        self.fields.is_empty()
    }

    /// The names, in the order of the fields.
    pub fn names(&self) -> Vec<String> {
        self.fields.iter().map(|f| f.name.clone()).collect()
    }

    /// The fields in the order a step solves them, which is the order of
    /// its residuals ([`ScalarResiduals`]): a transient mixture with the
    /// energy equation, and a steady one with finite-rate chemistry
    /// ([`Self::set_species_before_energy`]), solves its species first and
    /// the energy last.
    fn solve_order(&self, transient: bool) -> Vec<usize> {
        let species_first = (transient || self.species_before_energy)
            && self.fields.iter().any(|f| f.energy.is_some())
            && self
                .species
                .as_deref()
                .is_some_and(|sp| !sp.fields.is_empty());
        let mut order: Vec<usize> = (0..self.fields.len()).collect();
        if species_first && let Some(ei) = self.fields.iter().position(|f| f.energy.is_some()) {
            order.retain(|&i| i != ei);
            order.push(ei);
        }
        order
    }

    /// The columns of `history.csv` of the scalars of a transient run, a
    /// pair per residual in the order of [`ScalarResiduals`]: the residual
    /// (`energy`, or `scalar_` and the field name) and the cells at first
    /// order (`first_order_` and the name).
    pub fn history_columns(&self) -> Vec<(String, String)> {
        self.solve_order(true)
            .into_iter()
            .map(|i| {
                let f = &self.fields[i];
                if f.energy.is_some() {
                    ("energy".to_string(), "first_order_energy".to_string())
                } else {
                    (
                        format!("scalar_{}", f.name),
                        format!("first_order_{}", f.name),
                    )
                }
            })
            .collect()
    }

    /// Boundary values and sources at time `t` (only those that depend on
    /// t, unless `all`).
    fn set_values(
        &mut self,
        dev: &mut dyn FlowDevice,
        cells: &[[f64; 3]],
        t: f64,
        all: bool,
    ) -> Result<()> {
        for f in &mut self.fields {
            if !all && !f.time_dependent {
                continue;
            }
            let b: Vec<f64> = f
                .rules
                .iter()
                .zip(&self.xf)
                .map(|(r, &x)| match r {
                    FaceRule::ZeroGradient | FaceRule::Backflow(_) => 0.0,
                    FaceRule::Value(v) => v.at(x, t),
                    FaceRule::Flux(v, dn_g) => v.at(x, t) * dn_g,
                })
                .collect();
            dev.upload(f.bc_b, &b)?;
            let fq: Vec<f64> = f
                .rules
                .iter()
                .zip(&self.xf)
                .zip(&f.turb.dn)
                .map(|((r, &x), &d)| match r {
                    FaceRule::Flux(v, _) => v.at(x, t) * d,
                    _ => 0.0,
                })
                .collect();
            dev.upload(f.turb.fq, &fq)?;
            let mut src_v = Vec::new();
            if f.field_source {
                // evaluated from the current fields at the start of each
                // solve ([`Scalars::refresh_field_sources`])
                src_v.clone_from(&f.source_cells);
            } else if let (Some(src), Some(su)) = (&f.source, f.su) {
                src_v = cells.iter().map(|&x| src.at(x, t)).collect();
                match &f.reaction {
                    Some(r) => {
                        let v: Vec<f64> = src_v.iter().zip(r).map(|(a, b)| a + b).collect();
                        dev.upload(su, &v)?;
                    }
                    None => dev.upload(su, &src_v)?,
                }
                f.source_cells.clone_from(&src_v);
            }
            if let Some(hf) = f.heat_flux.as_mut() {
                // Q/ρ... times ρ: the flux faces and the source, in face
                // and cell order
                let mut q = 0.0;
                for ((r, &x), &ra) in f.rules.iter().zip(&self.xf).zip(&self.rho_area) {
                    if let FaceRule::Flux(v, _) = r {
                        q += v.at(x, t) * ra;
                    }
                }
                for (s, &rv) in src_v.iter().zip(&self.rho_volume) {
                    q += s * rv;
                }
                hf.q_in = q;
            }
        }
        self.t_set = t;
        Ok(())
    }

    /// Sets the faces of outlets with a given value of what enters
    /// ([`FaceRule::Backflow`]) by the direction of the flow through them:
    /// that value where it enters, a zero normal gradient where it leaves.
    fn refresh_backflow(&mut self, dev: &mut dyn FlowDevice, mass_flux: Buf, t: f64) -> Result<()> {
        let nb = self.xf.len();
        let mut out: Option<Vec<f64>> = None;
        for f in &self.fields {
            let given = |r: &FaceRule| matches!(r, FaceRule::Backflow(_));
            if !f.rules.iter().any(given) {
                continue;
            }
            if out.is_none() {
                let m = dev.download(mass_flux)?;
                out = Some(m[m.len() - nb..].to_vec());
            }
            let m = out.as_deref().unwrap_or_default();
            let (mut a, mut b) = (dev.download(f.bc_a)?, dev.download(f.bc_b)?);
            for (fb, r) in f.rules.iter().enumerate() {
                if let FaceRule::Backflow(v) = r {
                    (a[fb], b[fb]) = if m[fb] < 0.0 {
                        (0.0, v.at(self.xf[fb], t))
                    } else {
                        (1.0, 0.0)
                    };
                }
            }
            dev.upload(f.bc_a, &a)?;
            dev.upload(f.bc_b, &b)?;
        }
        Ok(())
    }

    /// New fixed values of the field `name` on the boundary faces `faces`
    /// (indices among the boundary faces) that already hold a fixed value:
    /// the composition of a coupled bed inlet that changes during a steady
    /// run (step 35, BFB-6a). Returns false when there is no such field.
    pub(crate) fn set_boundary_values(
        &mut self,
        dev: &mut dyn FlowDevice,
        name: &str,
        faces: &[usize],
        value: f64,
    ) -> Result<bool> {
        let Some(f) = self.fields.iter_mut().find(|f| f.name == name) else {
            return Ok(false);
        };
        for &fb in faces {
            anyhow::ensure!(
                matches!(f.rules.get(fb), Some(FaceRule::Value(_))),
                "scalar `{name}`: boundary face {fb} holds no fixed value"
            );
            f.rules[fb] = FaceRule::Value(Value::Number(value));
        }
        let t = if self.t_set.is_finite() {
            self.t_set
        } else {
            0.0
        };
        let b: Vec<f64> = f
            .rules
            .iter()
            .zip(&self.xf)
            .map(|(r, &x)| match r {
                FaceRule::ZeroGradient | FaceRule::Backflow(_) => 0.0,
                FaceRule::Value(v) => v.at(x, t),
                FaceRule::Flux(v, dn_g) => v.at(x, t) * dn_g,
            })
            .collect();
        dev.upload(f.bc_b, &b)?;
        Ok(true)
    }

    /// The scalar solves of one outer iteration with the fluxes
    /// `mass_flux`; `step` carries the time terms of a time step (and the
    /// new time, for time-dependent values; `cells` are the cell centroids).
    #[allow(clippy::too_many_arguments)]
    pub fn solve(
        &mut self,
        dev: &mut dyn FlowDevice,
        mass_flux: Buf,
        periodic_flow: &[f64],
        step: Option<StepTime>,
        cells: &[[f64; 3]],
        turb: Option<TurbCoupling>,
        link: Option<EnergyLink>,
    ) -> Result<ScalarResiduals> {
        if let Some(st) = step
            && st.time != self.t_set
        {
            self.set_values(dev, cells, st.time, false)?;
        }
        if step.is_some() {
            self.last_step = step;
        }
        let tr = step.is_some();
        let time_now = step.map_or(0.0, |st| st.time);
        self.refresh_field_sources(dev, time_now)?;
        self.refresh_backflow(dev, mass_flux, time_now)?;
        let mut out = ScalarResiduals::default();
        // the jumps of the heat-flux mode: Δ = Q/ṁ with the mass flow of
        // the current fluxes, so that the scalar balance of the module
        // closes (D109 (1))
        for f in &mut self.fields {
            if let (Some(hf), Some(jump)) = (f.heat_flux.as_mut(), f.jump) {
                let m = periodic_flow[hf.pair];
                anyhow::ensure!(
                    m.abs() > 0.0,
                    "scalar `{}`: the heat-flux mode needs a mass flow through the periodic pair",
                    f.name
                );
                hf.delta = hf.q_in / m;
                dev.lincomb(jump, hf.delta, hf.sign, 0.0, hf.sign)?;
            }
        }
        // ρΓ = 0 per face for the species' face values
        // ([`Scalars::species_face_flux`])
        if self.zero_faces.is_none()
            && let Some(nf) = self
                .species
                .as_deref()
                .filter(|sp| !sp.fields.is_empty())
                .map(|sp| sp.dgeo.len())
        {
            let b = dev.alloc(nf)?;
            dev.upload(b, &vec![0.0; nf])?;
            self.zero_faces = Some(b);
        }
        let (w_cp, w_cn, w_bf, w_val, w_rhs, w_diag, w_order) = (
            self.cp, self.cn, self.bf, self.val, self.rhs, self.diag, self.order,
        );
        let xf = &self.xf;
        let eps_cell = self.eps_cell;
        // the h-form of a species mixture (D150 for mixtures): the fractions,
        // the species' face diffusivities and the standard heat of reaction
        // of this solve's start
        Self::species_turbulent_gamma(
            &mut self.fields,
            self.species.as_deref(),
            &mut self.turbulent_scratch,
            dev,
            turb,
        )?;
        let mut mix_h = self.mixture_enthalpy(dev, tr)?;
        if let Some(mx) = mix_h.as_mut() {
            self.species_face_flux(dev, mass_flux, mx)?;
        }
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.mix_h = mix_h;
        }
        // the fog's handover (C3, D400) per unit ρ V of the current density
        #[allow(clippy::type_complexity)]
        let fog_rows: Option<(String, Vec<(usize, f64, f64)>)> = match (
            self.fog_sink.as_ref(),
            self.fields.iter().find_map(|f| f.energy.as_deref()),
        ) {
            (Some(fs), Some(e)) => Some((
                fs.field.clone(),
                fs.sinks()
                    .map(|&(c, m)| {
                        let c = c as usize;
                        (c, m, e.cell_rho(c) * e.volume[c])
                    })
                    .collect(),
            )),
            _ => None,
        };
        // the drift of the fog's droplets (C8): the cells it reaches and
        // their ρ V
        let drift_rows: Vec<(u32, f64)> = match (
            self.fog_sink.as_ref().filter(|s| !s.drift.is_empty()),
            self.fields.iter().find_map(|f| f.energy.as_deref()),
        ) {
            (Some(fs), Some(e)) => (0..self.nc)
                .filter(|&c| fs.drift.iter().any(|(_, v)| v[c] != 0.0))
                .map(|c| (c as u32, e.cell_rho(c) * e.volume[c]))
                .collect(),
            _ => Vec::new(),
        };
        // the mixture (SF1) is that of the fields at the start of the solve
        // and is renewed at its end, so that it depends on the solved fields
        // only (a restart continues bitwise)
        // a transient mixture with the energy equation solves its species
        // first and renews the mixture before the energy equation: the
        // h-form correction (D150 for mixtures) then takes the fractions of
        // this iteration, not those of the step before (with one outer
        // iteration per step the correction lagged a step, a fog box missed
        // 2.2 % of its first law; with the species first 7e-4, and 1e-10 with
        // two outer iterations)
        // the transported species (the shock flux of their mass fractions,
        // stage AS7)
        let species_ix: Vec<usize> = self
            .species
            .as_deref()
            .map_or_else(Vec::new, |s| s.fields.clone());
        let unrelaxed_species = self.unrelaxed_species;
        let species_first = (tr || self.species_before_energy)
            && self.fields.iter().any(|f| f.energy.is_some())
            && self
                .species
                .as_deref()
                .is_some_and(|sp| !sp.fields.is_empty());
        let energy_ix = self.fields.iter().position(|f| f.energy.is_some());
        let mut queue: std::collections::VecDeque<usize> = self.solve_order(tr).into();
        // the repeats of the energy equation of a case that melts (step 41)
        let mut pass = 0;
        while let Some(idx) = queue.pop_front() {
            if species_first && Some(idx) == energy_ix {
                refresh_species(dev, self.species.as_deref_mut(), &mut self.fields)?;
                Self::species_turbulent_gamma(
                    &mut self.fields,
                    self.species.as_deref(),
                    &mut self.turbulent_scratch,
                    dev,
                    turb,
                )?;
                let mut mix_h = self.mixture_enthalpy(dev, tr)?;
                if let Some(mx) = mix_h.as_mut() {
                    self.species_face_flux(dev, mass_flux, mx)?;
                }
                if let Some(e) = self.fields[idx].energy.as_deref_mut() {
                    e.mix_h = mix_h;
                }
            }
            // the explicit part of the mixture-averaged diffusion of a
            // species (stage H0) per unit ρ V of the current density
            let extra: Option<Vec<f64>> = match (
                self.species.as_deref().filter(|sp| sp.mixture_averaged()),
                self.fields.iter().find_map(|f| f.energy.as_deref()),
            ) {
                (Some(sp), Some(e)) => sp
                    .fields
                    .iter()
                    .position(|&i| i == idx)
                    .and_then(|k| sp.extra_cell.get(k))
                    .map(|ec| {
                        ec.iter()
                            .enumerate()
                            .map(|(c, v)| v / (e.cell_rho(c) * e.volume[c]))
                            .collect()
                    }),
                _ => None,
            };
            let extra_buf = self.extra_su;
            let les_wall = &self.les_wall;
            let f = &mut self.fields[idx];
            let s = f.settings.clone();
            let alpha = if unrelaxed_species && species_ix.contains(&idx) {
                1.0
            } else {
                s.alpha(tr)
            };
            // the heat-flux mode in a domain whose temperature no boundary
            // fixes: the steady rows alone are singular (all flux
            // conditions), and the Krylov solver stalls on them; the
            // implicit relaxation of at most PERIODIC_ENERGY_RELAXATION
            // makes them regular and leaves the converged field unchanged
            let alpha = match f.energy.as_deref() {
                Some(e) if !tr && e.periodic_total.is_some() => {
                    alpha.min(PERIODIC_ENERGY_RELAXATION)
                }
                _ => alpha,
            };
            // the energy equation: properties from the current T, the heat
            // capacity flux, the boundary coefficients and the heat source
            let mut conv = mass_flux;
            let mut capacity = self.storage.filter(|_| f.energy.is_none());
            let frozen = f.energy.as_deref().and_then(|e| e.frozen);
            let robin_sp = f
                .energy
                .as_deref()
                .filter(|e| {
                    e.cond.as_ref().is_some_and(|c| c.robin.is_some())
                        || e.spray_heat.is_some()
                        || e.phase_heat.is_some()
                        || e.radiation_heat.is_some()
                        || e.volume_heat.is_some()
                        || e.melt.is_some()
                })
                .and_then(|e| e.robin_sp);
            // a melting case solves the energy equation again until the
            // liquid fraction stands still, each time from the last result:
            // a loose tolerance per solve ends at the same residual
            let tol = match f.energy.as_deref() {
                Some(e) if e.melt.is_some() => s.tol(tr).max(crate::melting::PASS_TOLERANCE),
                _ => s.tol(tr),
            };
            let mut mus = turb.map(|tc| (tc.mu, tc.mu_eff));
            let jump_b = f.jump;
            if let Some(e) = f.energy.as_deref_mut() {
                refresh_energy(
                    dev,
                    e,
                    f.phi,
                    f.bc_a,
                    f.bc_b,
                    f.gamma,
                    f.turb.gamma0,
                    f.turb.fq,
                    f.su,
                    mass_flux,
                    xf,
                    time_now,
                    turb,
                    link,
                    match (step, f.old) {
                        (Some(st), Some((o1, o2, _))) => Some((
                            st,
                            f.content.map_or(o1, |c| c.0),
                            f.content.map_or(o2, |c| c.1),
                        )),
                        _ => None,
                    },
                    pass == 0,
                )?;
                conv = e.cflux;
                capacity = Some(e.capacity);
                // the heat-flux mode of periodic pairs (D109 (1))
                energy_jumps(dev, e, conv, jump_b)?;
                if let Some(tc) = turb {
                    // the turbulent conductivity c_p μ_t/Pr_t and the
                    // Prandtl number μ c_p/k of the thermal law (after a
                    // light refresh the products on the device, GPU plan
                    // G2)
                    match e.kept.cp_face.as_ref().filter(|_| e.kept.light) {
                        Some(&(cpf, _)) => {
                            dev.product(e.mu_cp, 1.0, tc.mu, cpf)?;
                            dev.product(e.mu_eff_cp, 1.0, tc.mu_eff, cpf)?;
                        }
                        None => {
                            let mu = dev.download(tc.mu)?;
                            let me = dev.download(tc.mu_eff)?;
                            let a: Vec<f64> =
                                mu.iter().zip(&e.cp_face).map(|(m, c)| m * c).collect();
                            let b: Vec<f64> =
                                me.iter().zip(&e.cp_face).map(|(m, c)| m * c).collect();
                            dev.upload(e.mu_cp, &a)?;
                            dev.upload(e.mu_eff_cp, &b)?;
                        }
                    }
                    mus = Some((e.mu_cp, e.mu_eff_cp));
                }
            }
            if let (Some(tc), Some((mu_t, mu_eff_t))) = (turb, mus) {
                // the turbulent diffusivity of this iteration (D135)
                dev.scalar_turb_faces(&ScalarTurbOps {
                    mu: mu_t,
                    mu_eff: mu_eff_t,
                    gamma0: f.turb.gamma0,
                    wall: tc.wall,
                    fq: f.turb.fq,
                    bc_a: f.bc_a,
                    prt: (f.turb.prt_model, f.turb.prt),
                    prt_face: f.turb.prt_face,
                    gamma: f.gamma,
                    bc_b: f.bc_b,
                })?;
                if let (Some(y_plus), true) = (tc.y_plus, f.turb.law != thermal::NONE) {
                    dev.scalar_wall_faces(&ScalarWallOps {
                        y_plus,
                        mu: mu_t,
                        gamma0: f.turb.gamma0,
                        fq: f.turb.fq,
                        bc_a: f.bc_a,
                        law: f.turb.law,
                        prt: f.turb.prt,
                        prt_face: f.turb.prt_face,
                        y_floor: tc.y_floor,
                        gamma: f.gamma,
                        bc_b: f.bc_b,
                        t_plus: None,
                    })?;
                }
                // the thermal wall model of wall-modelled LES (step 37)
                if les_wall.active() && f.turb.law != thermal::NONE {
                    les_wall_faces(dev, les_wall, f, mu_t)?;
                }
            }
            if let Some(e) = f.energy.as_deref() {
                convection_faces(dev, e, f.bc_a, f.bc_b, f.gamma, xf, time_now)?;
            }
            // the Danckwerts inlets (`convective_only`): no diffusion
            // across their faces
            if !f.no_diffusion.is_empty() {
                let mut g = dev.download(f.gamma)?;
                let ni = g.len() - f.rules.len();
                for &fb in &f.no_diffusion {
                    g[ni + fb] = 0.0;
                }
                dev.upload(f.gamma, &g)?;
            }
            if species_ix.contains(&idx) {
                self.gamma_used.insert(idx, dev.download(f.gamma)?);
            }
            let mut res = f64::NAN;
            let mut its = 0;
            let mut first = 0;
            for sweep in 0..s.sweeps {
                dev.gradient_with(f.lsq, f.phi, f.bc_a, f.bc_b, f.jump, f.grad)?;
                // the one-sided gradients of the interface cells (stage 7d2)
                let (phi_b, grad_b, bca, bcb) = (f.phi, f.grad, f.bc_a, f.bc_b);
                if let Some(cd) = f
                    .energy
                    .as_deref_mut()
                    .and_then(|e| e.cond.as_mut())
                    .filter(|c| c.is_active())
                {
                    cd.one_sided(dev, phi_b, grad_b, bca, bcb)?;
                }
                if let (Some(slot), false) = (f.mlp, s.scheme == Scheme::Upwind) {
                    // ε in the units of the field (Wang 2000)
                    let (mn, mx) = dev.min_max(f.phi)?;
                    dev.mlp_limiter(&MlpOps {
                        slot,
                        phi: f.phi,
                        bc_a: f.bc_a,
                        bc_b: f.bc_b,
                        grad: f.grad,
                        func: s.limiter_function.code(),
                        eps: s.limiter_epsilon * (mx - mn),
                        eps_cell: eps_cell
                            .filter(|_| s.limiter_epsilon_scaling == EpsilonScaling::Cell),
                        relax: s.limiter_relaxation,
                        out: f.psi,
                    })?;
                } else if s.scheme != Scheme::Upwind && s.limiter != LimiterKind::None {
                    let eps2 = match (s.limiter, f.eps2) {
                        (LimiterKind::Venkatakrishnan, Some(b)) => Eps2::Cells(b),
                        // a negative single ε² selects Barth–Jespersen
                        (LimiterKind::BarthJespersen, _) => Eps2::Single(-1.0),
                        _ => {
                            let (mn, mx) = dev.min_max(f.phi)?;
                            let e = s.limiter_k * (mx - mn);
                            Eps2::Single(e * e)
                        }
                    };
                    dev.limiter_with(f.phi, f.bc_a, f.bc_b, f.jump, f.grad, eps2, f.psi)?;
                }
                dev.scalar_faces(&ScalarFaceArgs {
                    bc_a: f.bc_a,
                    bc_b: f.bc_b,
                    jump: f.jump,
                    mass_flux: conv,
                    gamma: f.gamma,
                    phi: f.phi,
                    grad: f.grad,
                    psi: f.psi,
                    blend: if s.scheme == Scheme::Upwind { 0.0 } else { 1.0 },
                    central: if s.scheme == Scheme::Central {
                        s.central_blending
                    } else {
                        0.0
                    },
                    beta: s.central_bounding,
                    nonorth: 1.0,
                    bound: if s.bounded { 1.0 } else { 0.0 },
                    cp: w_cp,
                    cn: w_cn,
                    bf: w_bf,
                })?;
                // the exact interface flux and the orthotropic cross terms
                let gamma_b = f.gamma;
                if let Some(cd) = f
                    .energy
                    .as_deref_mut()
                    .and_then(|e| e.cond.as_mut())
                    .filter(|c| c.is_active())
                {
                    cd.correct(dev, gamma_b, w_bf)?;
                }
                // the shock flux of the all-speed form (stage AS7): the part
                // k ρ̄ (Y_P − Y_N) of a mass fraction, implicit, so that ρY
                // has the flux of ρ, ρu and ρE (its mass part, the shock
                // flux in the mass flux, carries the upwind Y): a positive
                // coefficient on both sides keeps 0 ≤ Y ≤ 1
                if let Some(k) = self
                    .shock_mass
                    .as_ref()
                    .filter(|_| f.energy.is_none() && species_ix.contains(&idx))
                {
                    let ni = self.n_interior;
                    shock_coefficients(dev, &mut self.shock_slots[1], k, ni, w_cp, w_cn)?;
                }
                // the shock flux of the all-speed form (stage AS3b): its
                // temperature part k ρ̄ c̄_p (T_P − T_N) out of the owner
                if let Some(k) = f.energy.as_deref().and_then(|e| e.shock_faces.as_ref()) {
                    let ni = self.n_interior;
                    shock_coefficients(dev, &mut self.shock_slots[0], k, ni, w_cp, w_cn)?;
                }
                let time = match (step, f.old) {
                    (Some(st), Some((o1, o2, _))) => Some(ScalarTime {
                        inv_dt: 1.0 / st.dt,
                        a: if f.first_order { bdf(false, 1.0) } else { st.a },
                        old: f.content.map_or(o1, |c| c.0),
                        old2: f.content.map_or(o2, |c| c.1),
                        bounds: f.bounds,
                    }),
                    _ => None,
                };
                // the vapour and the dilution of an evaporating spray
                // (SP4, SP5): S_u and S_p per unit ρ V, the slope implicit
                let fog = fog_rows.as_ref().filter(|_| f.energy.is_none());
                let drift = self
                    .fog_sink
                    .as_ref()
                    .filter(|_| fog.is_some())
                    .and_then(|s| s.drift.iter().find(|d| d.0 == f.name))
                    .map(|d| &d.1);
                let vs = self.volume_species.as_ref().filter(|_| f.energy.is_none());
                let (su, sp) = match (
                    self.spray_species.as_ref().filter(|_| f.energy.is_none()),
                    self.spray_bufs.get(&f.name),
                ) {
                    (ss, Some(&(bu, bp))) if ss.is_some() || fog.is_some() || vs.is_some() => {
                        // the rows of the source cells alone (GPU plan
                        // G8): S_u and S_p start as copies on the device,
                        // the values of the source cells come to the host,
                        // take the sources in the order of before and go
                        // back
                        match f.su {
                            Some(b) => dev.copy(b, bu)?,
                            None => dev.fill(bu, 0.0)?,
                        }
                        match robin_sp.or(f.reaction_sp.as_ref().map(|r| r.0)) {
                            Some(b) => dev.copy(b, bp)?,
                            None => dev.fill(bp, 0.0)?,
                        }
                        let mut cells: Vec<u32> = ss
                            .iter()
                            .flat_map(|ss| ss.rows.iter().map(|r| r.0))
                            .chain(
                                fog.iter()
                                    .flat_map(|(_, rows)| rows.iter().map(|r| r.0 as u32)),
                            )
                            .chain(vs.iter().flat_map(|vs| vs.rows.iter().map(|r| r.0)))
                            .chain(drift.iter().flat_map(|_| drift_rows.iter().map(|r| r.0)))
                            .collect();
                        cells.sort_unstable();
                        cells.dedup();
                        let mut at = dev.gather_many(&[f.phi, bu, bp], &cells)?;
                        let slot = |c: usize| cells.binary_search(&(c as u32));
                        {
                            let (y, rest) = at.split_at_mut(1);
                            let (u, p) = rest.split_at_mut(1);
                            let (y, u, p) = (&y[0], &mut u[0], &mut p[0]);
                            if let Some(ss) = ss {
                                let vap = f.name == ss.vapour;
                                for &(c, a, b, sc, rv) in &ss.rows {
                                    let Ok(c) = slot(c as usize) else {
                                        continue;
                                    };
                                    if vap {
                                        // a net sink (a < 0) goes on the
                                        // diagonal at the iterate, a/Y_k · Y,
                                        // so that Y stays positive; the
                                        // converged value is the same
                                        if a >= 0.0 {
                                            u[c] += a / rv;
                                        } else {
                                            p[c] += a / (rv * y[c].max(1e-12));
                                        }
                                        p[c] -= b / rv;
                                    }
                                    if sc > 0.0 {
                                        p[c] -= sc / rv;
                                    } else {
                                        u[c] -= sc * y[c] / rv;
                                    }
                                }
                            }
                            // the fog's liquid handed over to parcels (C3,
                            // D400): −m on the diagonal of the liquid, +m Y
                            // of every field (the mass removed)
                            if let Some((liquid, rows)) = fog {
                                let own = f.name == *liquid;
                                for &(c, m, rv) in rows {
                                    let Ok(c) = slot(c) else {
                                        continue;
                                    };
                                    if own {
                                        p[c] -= m / (rv * y[c].max(1e-12));
                                    }
                                    u[c] += m * y[c] / rv;
                                }
                            }
                            // the droplets that drift between the cells
                            // (C8)
                            if let Some(v) = drift {
                                for &(c, rv) in &drift_rows {
                                    if let Ok(i) = slot(c as usize) {
                                        u[i] += v[c as usize] / rv;
                                    }
                                }
                            }
                            // the mass the volume sources put in (BFB-4a):
                            // S_m (φ_s − φ), the dilution on the diagonal
                            if let Some(vs) = vs {
                                for &(c, m, k, rv) in &vs.rows {
                                    let Ok(c) = slot(c as usize) else {
                                        continue;
                                    };
                                    let phi_s = vs
                                        .carried
                                        .get(k as usize)
                                        .and_then(|x| x.fields.get(&f.name))
                                        .copied()
                                        .unwrap_or(0.0);
                                    u[c] += m * phi_s / rv;
                                    p[c] -= m / rv;
                                }
                            }
                        }
                        dev.scatter_many(&[bu, bp], &cells, &at[1..])?;
                        (Some(bu), Some(bp))
                    }
                    _ => (f.su, robin_sp.or(f.reaction_sp.as_ref().map(|r| r.0))),
                };
                let su = match (&extra, extra_buf) {
                    (Some(x), Some(b)) => {
                        let mut u = match su {
                            Some(b0) => dev.download(b0)?,
                            None => vec![0.0; x.len()],
                        };
                        for (u, x) in u.iter_mut().zip(x) {
                            *u += x;
                        }
                        dev.upload(b, &u)?;
                        Some(b)
                    }
                    _ => su,
                };
                // a species mixture with a variable density (stage AS7, the
                // low-Mach forms since stage AS8c): the
                // rows store ρ (a₀Y + a₁Yⁿ + a₂Yⁿ⁻¹) and take −Y ∇·ṁ with
                // the continuity of the step, which differs from the change
                // of ρY by Σ_k a_k (ρ_k − ρ)(Y_k − Y) (k = n, n − 1): a
                // species gained or lost mass where a shock and a contact
                // meet (hydrogen 6·10⁻⁵ in the tube of check V16). That sum
                // is added (per unit ρV, with r_k = (ρ_k − ρ)/(ρ Δt) of the
                // flow), implicit where it adds to the diagonal; a cell
                // where the bounded BDF2 falls back to first order takes
                // the coefficients of BDF1, as its row
                let (su, sp) = match (
                    self.species_storage.as_ref().filter(|_| f.energy.is_none()),
                    time.as_ref(),
                ) {
                    (Some(r), Some(t)) => {
                        let y = dev.download(f.phi)?;
                        let y1 = dev.download(t.old)?;
                        let y2 = if t.a[2] == 0.0 {
                            vec![0.0; y.len()]
                        } else {
                            dev.download(t.old2)?
                        };
                        let n = y.len();
                        let mut u = match su {
                            Some(b) => dev.download(b)?,
                            None => vec![0.0; n],
                        };
                        let mut p = match sp {
                            Some(b) => dev.download(b)?,
                            None => vec![0.0; n],
                        };
                        let [a0, a1, a2] = t.a;
                        for (c, rc) in r.iter().enumerate().take(n) {
                            let star = -(a1 * y1[c] + a2 * y2[c]) / a0;
                            let (b1, b2) = if star >= t.bounds.0 && star <= t.bounds.1 {
                                (a1, a2)
                            } else {
                                (-1.0, 0.0)
                            };
                            let w = b1 * rc[0] + b2 * rc[1];
                            u[c] -= b1 * rc[0] * y1[c] + b2 * rc[1] * y2[c];
                            if w <= 0.0 {
                                p[c] = p[c].min(0.0) + w;
                            } else {
                                u[c] += w * y[c];
                            }
                        }
                        let (bu, bp) = match self.storage_bufs.get(&idx) {
                            Some(&b) => b,
                            None => {
                                let b = (dev.alloc(n)?, dev.alloc(n)?);
                                self.storage_bufs.insert(idx, b);
                                b
                            }
                        };
                        dev.upload(bu, &u)?;
                        dev.upload(bp, &p)?;
                        (Some(bu), Some(bp))
                    }
                    _ => (su, sp),
                };
                // the step per cell of a steady all-speed run (stage AS9a):
                // the energy equation marches with the momentum equations
                let energy_pseudo = self
                    .energy_pseudo
                    .filter(|_| f.energy.is_some() && time.is_none());
                dev.scalar_rows(&ScalarRowArgs {
                    cp: w_cp,
                    cn: w_cn,
                    bf: w_bf,
                    mass_flux: conv,
                    phi: f.phi,
                    su,
                    sp,
                    alpha,
                    time,
                    fix: frozen,
                    positive: false,
                    pseudo: energy_pseudo,
                    capacity,
                    val: w_val,
                    rhs: w_rhs,
                    diag: w_diag,
                    order: w_order,
                })?;
                let porous = f
                    .energy
                    .as_deref_mut()
                    .and_then(|e| e.porous.as_deref_mut());
                let (it, r0, scale) = if let Some(pm) = porous {
                    // the matrix temperatures in the same system (D271)
                    pm.solve(
                        dev,
                        w_val,
                        w_rhs,
                        w_diag,
                        f.phi,
                        alpha,
                        time.map(|t| (t.inv_dt, t.a)),
                        tol,
                        s.max_iter,
                    )?
                } else {
                    let scale = dev.scalar_scale(f.phi, w_rhs, w_diag, alpha, energy_pseudo)?;
                    let amg = s.preconditioner == ScalarPreconditioner::Reduction
                        && match dev.reduction_setup_slot(
                            SCALAR_SLOT,
                            w_val,
                            &foehncraft_fv::amg::reduction::ReductionSettings::default(),
                        ) {
                            Ok(()) => true,
                            Err(_) => {
                                dev.amg_select(0)?;
                                false
                            }
                        };
                    let pc = if amg {
                        Preconditioner::Amg
                    } else {
                        Preconditioner::Jacobi
                    };
                    let (it, r0) = dev.solve(w_val, w_rhs, f.phi, pc, false, tol, s.max_iter)?;
                    if amg {
                        dev.amg_select(0)?;
                    }
                    (it, r0, scale)
                };
                if sweep == 0 {
                    // a field that grew out of range has an infinite scale,
                    // which would read as a residual of zero
                    res = if scale.is_finite() {
                        r0 / scale
                    } else {
                        f64::NAN
                    };
                    if time.is_some() {
                        first = dev.sum_sq(w_order)?.round() as usize;
                    }
                }
                its += it;
            }
            // the interface report from the solved temperature
            let phi_b = f.phi;
            if let Some(cd) = f
                .energy
                .as_deref_mut()
                .and_then(|e| e.cond.as_mut())
                .filter(|c| c.is_active())
            {
                cd.settle(dev, phi_b)?;
            }
            // the liquid fraction at the solved temperature: the energy
            // equation again until it stands still (step 41, C1)
            let phi_t = f.phi;
            let mut repeated = false;
            if let Some(e) = f.energy.as_deref_mut()
                && let Some(ml) = e.melt.as_deref_mut()
            {
                repeated = pass > 0;
                let t = dev.download(phi_t)?;
                let t_old = match (ml.wants_front(), f.old) {
                    (true, Some((o1, _, _))) => dev.download(o1)?,
                    _ => Vec::new(),
                };
                let (mats, mat_cell) = (&e.mats, &e.mat_cell);
                let model = |c: usize| mats[mat_cell[c] as usize].melting.as_ref();
                let ni = e.neighbour.len();
                let faces = (&e.owner[..ni], &e.neighbour[..]);
                // (below a free surface f counts the volume of the solid)
                let cp: Vec<f64> = match (&ml.free, &e.var_rho) {
                    (Some(w), Some(v)) => (e.cp_cell.iter().zip(&v.rho))
                        .map(|(x, r)| x * r / w.rho[1])
                        .collect(),
                    _ => Vec::new(),
                };
                let cp = if cp.is_empty() { &e.cp_cell } else { &cp };
                if ml.update(&t, &t_old, cp, &model, faces, pass) {
                    queue.push_front(idx);
                    pass += 1;
                } else {
                    pass = 0;
                }
            }
            if repeated {
                // (the residual is that of the first solve)
                if let Some(n) = out.iterations.last_mut() {
                    *n += its;
                }
            } else {
                out.residual.push(res);
                out.iterations.push(its);
                out.first_order.push(first);
            }
            // the level of a steady heat-flux field: its bulk value where
            // it is given (a transient run keeps the level of its start)
            if let (Some(hf), false) = (&f.heat_flux, tr) {
                let (bulk_b, _) = bulk_of(dev, f.phi, f.grad, mass_flux, hf)?;
                let at = if hf.bulk.1 < 0.0 {
                    bulk_b - hf.delta
                } else {
                    bulk_b
                };
                dev.subtract(f.phi, at - hf.bulk.0)?;
            }
            if let (Some(e), false) = (f.energy.as_deref(), tr) {
                energy_levels(dev, e, f.phi, f.grad, conv)?;
            }
            // the backflow condition of the outlets holds for the solve
            // only: between the iterations an outlet is a zero gradient
            // again, the state a restart rebuilds (D93)
            if let Some(e) = f.energy.as_deref().filter(|e| !e.outflow.is_empty()) {
                let (mut a, mut b) = (dev.download(f.bc_a)?, dev.download(f.bc_b)?);
                for (fb, _) in &e.outflow {
                    (a[*fb], b[*fb]) = (1.0, 0.0);
                }
                dev.upload(f.bc_a, &a)?;
                dev.upload(f.bc_b, &b)?;
            }
        }
        refresh_species(dev, self.species.as_deref_mut(), &mut self.fields)?;
        Ok(out)
    }

    /// Per scalar with the heat-flux mode: the pair, Δ and the bulk values
    /// on side `a` and side `b` (for the report).
    pub fn periodic_bulk(
        &self,
        dev: &mut dyn FlowDevice,
        mass_flux: Buf,
    ) -> Result<Vec<Option<PeriodicBulk>>> {
        self.fields
            .iter()
            .map(|f| match &f.heat_flux {
                Some(hf) => {
                    let (b, _) = bulk_of(dev, f.phi, f.grad, mass_flux, hf)?;
                    Ok(Some((hf.pair, hf.delta, b - hf.delta, b)))
                }
                None => Ok(None),
            })
            .collect()
    }

    /// The heat-flux pairs of the energy equation: (pair, Δ (K), bulk
    /// temperature on side `a` and side `b` (K), Q (W)).
    pub fn energy_periodic_bulk(&self, dev: &mut dyn FlowDevice) -> Result<Vec<PairHeat>> {
        let Some(f) = self
            .fields
            .iter()
            .find(|f| f.energy.as_deref().is_some_and(|e| !e.periodic.is_empty()))
        else {
            return Ok(Vec::new());
        };
        let e = f.energy.as_deref().expect("the energy equation");
        e.periodic
            .iter()
            .map(|p| {
                let (b, _) = bulk_of(dev, f.phi, f.grad, e.cflux, &p.hf)?;
                Ok((p.hf.pair, p.hf.delta, b - p.hf.delta, b, p.q))
            })
            .collect()
    }

    /// Start of a time step: φⁿ⁻¹ ← φⁿ (when an old level exists), φⁿ ← φ;
    /// the φⁿ⁻¹ before is kept for [`step_back`](Self::step_back).
    ///
    /// With `extrapolate = Some(ω)` (BDF2 from the second step, ω =
    /// Δt/Δt_prev) the start value of the step is the linear extrapolation
    /// φ ← φⁿ + ω (φⁿ − φⁿ⁻¹): the deferred correction of the convection
    /// is evaluated from φ, so with one outer iteration per step (PISO) it
    /// would otherwise lag by a whole step and make the scheme first order
    /// in time; extrapolated, its lag error is O(Δt²).
    pub fn step_start(
        &mut self,
        dev: &mut dyn FlowDevice,
        has_old: bool,
        extrapolate: Option<f64>,
    ) -> Result<()> {
        // a moist matrix (crate::moisture) holds its gas at the sorption
        // equilibrium within a small fraction of a step: an extrapolated
        // start value overshoots it, and the latent heat of the matrix rows,
        // linearised at that start value, would pin the matrix temperature
        // to it; such runs start each step from the values of the last
        // (and a melting cell is held at its temperature the same way)
        let extrapolate = if self.porous_matrix().is_some_and(|pm| pm.moisture.is_some())
            || self.melt().is_some()
        {
            None
        } else {
            extrapolate
        };
        for f in &mut self.fields {
            if let Some(pm) = f
                .energy
                .as_deref_mut()
                .and_then(|e| e.porous.as_deref_mut())
            {
                pm.step_start(has_old, extrapolate);
            }
            if let Some(ml) = f.energy.as_deref_mut().and_then(|e| e.melt.as_deref_mut()) {
                ml.step_start(has_old);
            }
            let Some((o1, o2, keep)) = f.old else {
                continue;
            };
            dev.copy(o2, keep)?;
            if has_old {
                dev.copy(o1, o2)?;
            }
            dev.copy(f.phi, o1)?;
            if has_old && let Some(w) = extrapolate {
                dev.lincomb(f.phi, 1.0 + w, o1, -w, o2)?;
            }
        }
        Ok(())
    }

    /// The sliding mesh (D182): the time terms see the old levels with the
    /// data of the cells that move shifted along (`shift`: by one step for
    /// the level n, by two for the level n−1); call after
    /// [`step_start`](Self::step_start).
    pub fn shift_old(
        &mut self,
        dev: &mut dyn FlowDevice,
        shift: &crate::sliding::Shift,
    ) -> Result<()> {
        for f in &mut self.fields {
            let Some((o1, o2, _)) = f.old else {
                continue;
            };
            let (c1, c2) = match f.content {
                Some(c) => c,
                None => {
                    let c = (dev.alloc(self.nc)?, dev.alloc(self.nc)?);
                    f.content = Some(c);
                    c
                }
            };
            for (src, dst, steps) in [(o1, c1, 1), (o2, c2, 2)] {
                shift.moved(dev, src, dst, steps)?;
            }
        }
        Ok(())
    }

    /// Takes the last step back exactly: φ ← φⁿ, φⁿ ← φⁿ⁻¹, φⁿ⁻¹ ← the
    /// one before.
    pub fn step_back(&mut self, dev: &mut dyn FlowDevice) -> Result<()> {
        for f in &mut self.fields {
            if let Some(pm) = f
                .energy
                .as_deref_mut()
                .and_then(|e| e.porous.as_deref_mut())
            {
                pm.step_back();
            }
            if let Some(ml) = f.energy.as_deref_mut().and_then(|e| e.melt.as_deref_mut()) {
                ml.step_back();
            }
            let Some((o1, o2, keep)) = f.old else {
                continue;
            };
            dev.copy(o1, f.phi)?;
            dev.copy(o2, o1)?;
            dev.copy(keep, o2)?;
        }
        Ok(())
    }

    /// Keeps a device copy of the values as the last valid state (D63).
    pub fn keep_valid(&mut self, dev: &mut dyn FlowDevice) -> Result<()> {
        for f in &mut self.fields {
            let v = match f.valid {
                Some(v) => v,
                None => dev.alloc(self.nc)?,
            };
            dev.copy(f.phi, v)?;
            f.valid = Some(v);
            if let Some(pm) = f
                .energy
                .as_deref_mut()
                .and_then(|e| e.porous.as_deref_mut())
            {
                pm.keep_valid();
            }
            if let Some(ml) = f.energy.as_deref_mut().and_then(|e| e.melt.as_deref_mut()) {
                ml.keep_valid();
            }
        }
        Ok(())
    }

    /// Puts the last valid values back.
    pub fn rewind(&mut self, dev: &mut dyn FlowDevice) -> Result<()> {
        for f in &mut self.fields {
            if let Some(pm) = f
                .energy
                .as_deref_mut()
                .and_then(|e| e.porous.as_deref_mut())
            {
                pm.rewind();
            }
            if let Some(ml) = f.energy.as_deref_mut().and_then(|e| e.melt.as_deref_mut()) {
                ml.rewind();
            }
            if let Some(v) = f.valid {
                dev.copy(v, f.phi)?;
            }
        }
        Ok(())
    }

    /// After a rewind of a time step: the old level of n−1 back into φⁿ.
    pub fn rewind_levels(&mut self, dev: &mut dyn FlowDevice) -> Result<()> {
        for f in &mut self.fields {
            if let Some(pm) = f
                .energy
                .as_deref_mut()
                .and_then(|e| e.porous.as_deref_mut())
            {
                pm.rewind_levels();
            }
            if let Some(ml) = f.energy.as_deref_mut().and_then(|e| e.melt.as_deref_mut()) {
                ml.rewind_levels();
            }
            if let Some((o1, o2, _)) = f.old {
                dev.copy(o2, o1)?;
            }
        }
        Ok(())
    }

    /// The liquid fraction of melting materials (step 41).
    pub(crate) fn melt(&self) -> Option<&crate::melting::Melt> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.melt.as_deref())
    }

    /// The latent heat stored in the last time step (W, step 41).
    fn melting_rate(&self) -> Option<f64> {
        let st = self.last_step?;
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let ml = e.melt.as_deref()?;
        Some(
            ml.cells
                .iter()
                .filter_map(|&c| {
                    let c = c as usize;
                    let m = &e.mats[e.mat_cell[c] as usize];
                    let l = m.melting.as_ref()?.latent;
                    let rho = ml.free.as_ref().map_or(m.rho, |w| w.rho[1]);
                    Some(rho * e.volume[c] * l * ml.rate(c, st.a) / st.dt)
                })
                .exact_sum(),
        )
    }

    /// The drag of the solid on the melt per volume and velocity in every
    /// cell (kg/(m³ s), step 41, stage C2; [`crate::melting`]): None when no
    /// fluid of the case melts.
    pub(crate) fn melt_drag(&mut self, dev: &mut dyn FlowDevice) -> Result<Option<MeltDrag>> {
        let Some((phi, e)) = self
            .fields
            .iter_mut()
            .find_map(|f| f.energy.as_deref_mut().map(|e| (f.phi, e)))
        else {
            return Ok(None);
        };
        let Some(ml) = e.melt.as_deref_mut() else {
            return Ok(None);
        };
        if !e.mats.iter().any(|m| m.fluid && m.melting.is_some()) {
            return Ok(None);
        }
        let (mats, mat_cell) = (&e.mats, &e.mat_cell);
        // the cell that holds a sharp front is at rest, and the melt beside
        // it feels the front at its true distance
        let front = if ml.wants_front() {
            let t = dev.download(phi)?;
            ml.friction(&t, &|c| mats[mat_cell[c] as usize].melting.as_ref())
                .map(|(x, holds)| (x.to_vec(), holds))
        } else {
            None
        };
        let holds = |c: usize| front.as_ref().is_some_and(|(_, h)| h[c]);
        let drag =
            ml.f.iter()
                .zip(mat_cell)
                .enumerate()
                .map(|(c, (&f, &m))| {
                    let m = &mats[m as usize];
                    match &m.melting {
                        Some(x) if m.fluid => x.resistance(if holds(c) {
                            0.0
                        } else if ml.free.is_some() {
                            ml.liquid(c)
                        } else {
                            f
                        }),
                        _ => 0.0,
                    }
                })
                .collect();
        Ok(Some(MeltDrag {
            drag,
            friction: front.map(|(x, _)| x),
        }))
    }

    /// The temperature from which on there is melt in every cell (K, step 41,
    /// stage C2), −∞ where nothing melts: None when no fluid of the case
    /// melts.
    pub(crate) fn melt_from(&self) -> Option<Vec<f64>> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        e.melt.as_deref()?;
        if !e.mats.iter().any(|m| m.fluid && m.melting.is_some()) {
            return None;
        }
        let from = |m: &u32| {
            let m = &e.mats[*m as usize];
            match &m.melting {
                Some(x) if m.fluid => x.solute.as_ref().map_or(x.solidus, |s| s.eutectic),
                _ => f64::NEG_INFINITY,
            }
        };
        Some(e.mat_cell.iter().map(from).collect())
    }

    /// The pull of the surface tension on a melt pool per cell of the flow
    /// (N; stage M4); empty where nothing pulls.
    pub(crate) fn pool_pull(&self, t: &[f64]) -> Vec<(u32, [f64; 3])> {
        (self.fields.iter())
            .find_map(|f| f.energy.as_deref()?.melt.as_deref())
            .and_then(|m| Some(m.pool.as_deref()?.pull(t, &m.f)))
            .unwrap_or_default()
    }

    /// True where `[energy.melting.pool]` has a `surface_tension_slope`.
    pub(crate) fn pool_pulls(&self) -> bool {
        (self.fields.iter())
            .find_map(|f| f.energy.as_deref()?.melt.as_deref()?.pool.as_deref())
            .is_some_and(|p| p.pulls())
    }

    /// The velocity of the solid that is drawn away (stage M5).
    pub(crate) fn strand_velocity(&self) -> Option<[f64; 3]> {
        Some(self.melt()?.strand.as_deref()?.velocity)
    }

    /// The end of a time step for `[energy.melting.casting]` (stage M1).
    pub(crate) fn casting_step(
        &mut self,
        dev: &mut dyn FlowDevice,
        time: f64,
        dt: f64,
    ) -> Result<()> {
        for f in &mut self.fields {
            let (phi, old) = (f.phi, f.old);
            let Some(e) = f.energy.as_deref_mut() else {
                continue;
            };
            let Some(ml) = e.melt.as_deref_mut().filter(|m| m.casting.is_some()) else {
                continue;
            };
            let Some((o1, _, _)) = old else { continue };
            let (t, told) = (dev.download(phi)?, dev.download(o1)?);
            let (mats, cell) = (&e.mats, &e.mat_cell);
            ml.casting_step([&t, &told], (time, dt), &|c| {
                mats[cell[c] as usize].melting.as_ref()
            });
        }
        Ok(())
    }

    /// Whether the melt carries a solute (stage M2).
    pub(crate) fn has_solute(&self) -> bool {
        self.melt().is_some_and(|m| m.solute.is_some())
    }

    /// The end of a time step for the solute, with the mass fluxes of the
    /// faces (stage M2, [`crate::segregation`]).
    pub(crate) fn solute_step(&mut self, flux: &[f64], dt: f64) {
        for f in &mut self.fields {
            let Some(e) = f.energy.as_deref_mut() else {
                continue;
            };
            let rho: Vec<f64> = (0..e.volume.len()).map(|c| e.cell_rho(c)).collect();
            let (mats, cell) = (&e.mats, &e.mat_cell);
            if let Some(ml) = e.melt.as_deref_mut() {
                ml.solute_step(flux, &rho, dt, &|c| mats[cell[c] as usize].melting.as_ref());
            }
        }
    }

    /// What the solute adds to β (T − T_ref) of the buoyancy, β_C (C_l − C₀),
    /// per cell as [a, b, T₀] of a + b (T₀ − T): None without a solute. The
    /// melt of the mush lies on the liquidus line, so that its share follows
    /// from the temperature; a cell without crystals has its own C.
    pub(crate) fn solute_expansion(&self) -> Option<Vec<[f64; 3]>> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let ml = e.melt.as_deref()?;
        let s = ml.solute.as_deref()?;
        let of = |(c, &i): (usize, &u32)| {
            let m = e.mats[i as usize].melting.as_ref()?;
            let x = &m.solute.as_ref()?.section;
            Some(match m.solvent() {
                Some(tm) if ml.f[c] < 1.0 => {
                    let slope = x.expansion * x.initial / (tm - m.liquidus);
                    [0.0, slope, m.liquidus]
                }
                _ => [x.expansion * (s.melt(m, c, 1.0) - x.initial), 0.0, 0.0],
            })
        };
        Some(
            e.mat_cell
                .iter()
                .enumerate()
                .map(|x| of(x).unwrap_or([0.0; 3]))
                .collect(),
        )
    }

    /// How the solute lies per region of [`Self::melting_report`].
    pub(crate) fn solute_report(&self) -> Option<Vec<crate::segregation::Spread>> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let s = e.melt.as_deref()?.solute.as_deref()?;
        let model = |c: usize| e.mats[e.mat_cell[c] as usize].melting.as_ref();
        let per = |r: usize| s.spread(&model, &|c| e.mat_cell[c] as usize == r);
        Some((0..e.regions.len()).filter_map(per).collect())
    }

    /// The pools of melt per region of [`Self::melting_report`], and the hot
    /// spots so far; `None` without `[energy.melting.casting]`.
    pub(crate) fn casting_report(
        &self,
    ) -> Option<(Vec<crate::casting::Pools>, Vec<crate::casting::HotSpot>)> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let ml = e.melt.as_deref()?;
        let k = ml.casting.as_deref()?;
        let n = e.regions.len();
        let pools = k.pools(&ml.f, &ml.cells, &|c| e.mat_cell[c] as usize, n);
        let mut has = vec![false; n];
        for &c in &ml.cells {
            has[e.mat_cell[c as usize] as usize] = true;
        }
        let pools = pools.into_iter().zip(has).filter(|x| x.1).map(|x| x.0);
        Some((pools.collect(), k.hot_spots(&ml.cells)))
    }

    /// The solid and the liquid of every region that melts (step 41).
    pub(crate) fn melting_report(&self) -> Vec<crate::melting::RegionMelt> {
        let Some(e) = self.fields.iter().find_map(|f| f.energy.as_deref()) else {
            return Vec::new();
        };
        let Some(ml) = e.melt.as_deref() else {
            return Vec::new();
        };
        if let (Some(w), Some(x), Some(name)) = (&ml.free, &e.mats[0].melting, e.regions.first()) {
            let cells: Vec<_> = (ml.f.iter().zip(&w.alpha).zip(&e.volume))
                .map(|((&f, &a), &v)| (f, a, v))
                .collect();
            let heat = w.rho[0] * x.latent;
            return vec![crate::melting::region_free(name, &cells, heat)];
        }
        let mut per = vec![Vec::new(); e.regions.len()];
        for &c in &ml.cells {
            let c = c as usize;
            let m = e.mat_cell[c] as usize;
            if let Some(x) = &e.mats[m].melting {
                per[m].push((ml.f[c], e.volume[c], e.cell_rho(c) * x.latent));
            }
        }
        e.regions
            .iter()
            .zip(&per)
            .filter(|(_, v)| !v.is_empty())
            .map(|(n, v)| crate::melting::region(n, v))
            .collect()
    }

    /// Host copies (restart, output).
    pub fn states(&self, dev: &mut dyn FlowDevice) -> Result<Vec<ScalarState>> {
        let mut out = self.field_states(dev)?;
        // the liquid fraction of melting materials (step 41)
        if let Some(ml) = self.melt() {
            let (phi, old) = ml.state();
            out.push(ScalarState {
                name: crate::melting::FIELD.to_string(),
                phi,
                old: Some(old),
                psi: None,
                wall: None,
            });
            // the solute and the state of its path (stage M2)
            if let Some(s) = ml.solute.as_deref() {
                let [c, path] = s.levels();
                let melt = (self.fields.iter())
                    .find_map(|f| f.energy.as_deref())
                    .map(|e| {
                        let of = |c: usize| {
                            let m = e.mats[e.mat_cell[c] as usize].melting.as_ref()?;
                            let on = m.solute.is_some() && ml.f[c] > 0.0;
                            on.then(|| s.melt(m, c, ml.f[c]))
                        };
                        (0..c.len()).map(|c| of(c).unwrap_or(0.0)).collect()
                    });
                for (name, phi, old) in [
                    (crate::segregation::FIELD, Some(c), Some(path)),
                    (crate::segregation::FIELD_MELT, melt, None),
                ] {
                    out.extend(phi.map(|phi| ScalarState {
                        name: name.to_string(),
                        phi,
                        old,
                        psi: None,
                        wall: None,
                    }));
                }
            }
            // what [energy.melting.casting] keeps (stage M1)
            if let Some(k) = ml.casting.as_deref() {
                let names = crate::casting::FIELDS.iter().take(k.settings.fields());
                out.extend(names.enumerate().map(|(i, name)| ScalarState {
                    name: name.to_string(),
                    phi: k.field(i),
                    old: Some(k.way(i)),
                    psi: None,
                    wall: None,
                }));
            }
        }
        // the matrix temperature of the porous regions (D271): its rows on
        // the energy cells, the gas temperature elsewhere
        if let Some((f, pm)) = self.fields.iter().find_map(|f| {
            f.energy
                .as_deref()
                .and_then(|e| e.porous.as_deref())
                .map(|pm| (f, pm))
        }) {
            let t = dev.download(f.phi)?;
            let old = match f.old {
                Some((o1, _, _)) => pm.old_field(&dev.download(o1)?),
                None => None,
            };
            out.push(ScalarState {
                name: crate::porous_energy::FIELD.to_string(),
                phi: pm.field(&t),
                old,
                psi: None,
                wall: None,
            });
            // the moisture of a moist matrix (crate::moisture)
            if let Some((x, xo)) = pm.moisture_field(t.len()) {
                out.push(ScalarState {
                    name: crate::moisture::FIELD.to_string(),
                    phi: x,
                    old: f.old.map(|_| xo),
                    psi: None,
                    wall: None,
                });
            }
            // and its water activity and drying rate (outputs only)
            if let Some((aw, rate, sticky)) = pm.moisture_outputs(t.len()) {
                let mut list = vec![
                    (crate::moisture::ACTIVITY_FIELD, aw),
                    (crate::moisture::RATE_FIELD, rate),
                ];
                if let Some(s) = sticky {
                    list.push((crate::moisture::STICKY_FIELD, s));
                }
                for (name, phi) in list {
                    out.push(ScalarState {
                        name: name.to_string(),
                        phi,
                        old: None,
                        psi: None,
                        wall: None,
                    });
                }
            }
        }
        Ok(out)
    }

    fn field_states(&self, dev: &mut dyn FlowDevice) -> Result<Vec<ScalarState>> {
        self.fields
            .iter()
            .map(|f| {
                Ok(ScalarState {
                    name: f.name.clone(),
                    phi: dev.download(f.phi)?,
                    old: match f.old {
                        Some((o1, _, _)) => Some(dev.download(o1)?),
                        None => None,
                    },
                    psi: match f.mlp {
                        Some(_) => Some(dev.download(f.psi)?),
                        None => None,
                    },
                    wall: {
                        let g = dev.download(f.gamma)?;
                        let ni = g.len() - f.rules.len();
                        let capacity = match f.energy.as_deref() {
                            Some(e) => {
                                let c = dev.download(e.capacity)?;
                                Some((ni..g.len()).map(|fi| c[e.owner[fi] as usize]).collect())
                            }
                            None => None,
                        };
                        Some(ScalarWall {
                            a: dev.download(f.bc_a)?,
                            b: dev.download(f.bc_b)?,
                            gamma: g[ni..].to_vec(),
                            capacity,
                        })
                    },
                })
            })
            .collect()
    }

    /// Loads host copies (a restart): by name; a scalar of the case that
    /// the file does not hold keeps its start value.
    pub fn load(
        &mut self,
        dev: &mut dyn FlowDevice,
        states: &[ScalarState],
    ) -> Result<Vec<String>> {
        let mut missing = Vec::new();
        for f in &self.fields {
            match states.iter().find(|s| s.name == f.name) {
                Some(s) => {
                    dev.upload(f.phi, &s.phi)?;
                    if let (Some((o1, _, _)), Some(o)) = (f.old, &s.old) {
                        dev.upload(o1, o)?;
                    }
                    // the memory of the MLP relaxation (a file without it
                    // starts from ψ = 1, as a new run)
                    if let (Some(_), Some(p)) = (f.mlp, &s.psi)
                        && p.len() == s.phi.len()
                    {
                        dev.upload(f.psi, p)?;
                    }
                }
                None => missing.push(f.name.clone()),
            }
        }
        if let Some(ml) = self
            .fields
            .iter_mut()
            .find_map(|f| f.energy.as_deref_mut())
            .and_then(|e| e.melt.as_deref_mut())
        {
            match states.iter().find(|s| s.name == crate::melting::FIELD) {
                Some(s) => ml.load(&s.phi, s.old.as_deref()),
                None => missing.push(crate::melting::FIELD.to_string()),
            }
            if let Some(k) = ml.solute.as_deref_mut() {
                match states.iter().find(|s| s.name == crate::segregation::FIELD) {
                    Some(s) => k.load(&s.phi, s.old.as_deref().unwrap_or(&s.phi)),
                    None => missing.push(crate::segregation::FIELD.to_string()),
                }
            }
            if let Some(k) = ml.casting.as_deref_mut() {
                let names = crate::casting::FIELDS.iter().take(k.settings.fields());
                for (i, name) in names.enumerate() {
                    match states.iter().find(|s| s.name == *name) {
                        Some(s) => k.load(i, &s.phi, s.old.as_deref().unwrap_or(&s.phi)),
                        None => missing.push(name.to_string()),
                    }
                }
            }
        }
        if let Some(pm) = self.porous_matrix_mut() {
            match states
                .iter()
                .find(|s| s.name == crate::porous_energy::FIELD)
            {
                Some(s) => pm.load(&s.phi, s.old.as_deref())?,
                None => missing.push(crate::porous_energy::FIELD.to_string()),
            }
            if pm.moisture.is_some() {
                match states.iter().find(|s| s.name == crate::moisture::FIELD) {
                    Some(s) => pm.load_moisture(&s.phi, s.old.as_deref()),
                    None => missing.push(crate::moisture::FIELD.to_string()),
                }
            }
        }
        // the mixture of the loaded mass fractions and temperature
        refresh_species(dev, self.species.as_deref_mut(), &mut self.fields)?;
        Ok(missing)
    }

    /// Puts the boundary coefficients of the last solve (φ_b = a φ_P + b,
    /// [`ScalarWall`]) of the fields of `states` back on the device, after
    /// [`load`](Self::load). They are rebuilt before every solve; what
    /// reads them before the next one sees those of the start otherwise.
    /// The all-speed form reads them at once (step 33, stage AS4c): the
    /// density of its boundary faces follows the temperature of the face,
    /// which at a total-pressure inlet is the static temperature of the
    /// last iteration, not the given total temperature. A field without
    /// coefficients in `states`, or with those of another mesh, keeps its
    /// own. Without `all` only the faces with a heat transfer coefficient
    /// take them: a new wall value of the continued case stays.
    pub(crate) fn load_boundary(
        &mut self,
        dev: &mut dyn FlowDevice,
        states: &[ScalarState],
        all: bool,
    ) -> Result<()> {
        for f in &self.fields {
            let convection = |fb: usize| {
                (f.energy.as_deref())
                    .is_some_and(|e| matches!(e.conds.get(fb), Some(ECond::Convection(..))))
            };
            let wall = states
                .iter()
                .find(|s| s.name == f.name)
                .and_then(|s| s.wall.as_ref());
            if let Some(w) = wall {
                let (mut a, mut b) = (dev.download(f.bc_a)?, dev.download(f.bc_b)?);
                if w.a.len() == a.len() && w.b.len() == b.len() {
                    for fb in (0..a.len()).filter(|&fb| all || convection(fb)) {
                        (a[fb], b[fb]) = (w.a[fb], w.b[fb]);
                    }
                    dev.upload(f.bc_a, &a)?;
                    dev.upload(f.bc_b, &b)?;
                }
            }
        }
        Ok(())
    }

    /// Per scalar: the cell values, the boundary coefficients a and b and
    /// the face diffusivity ρΓ.
    #[allow(clippy::type_complexity)]
    fn host_data(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Vec<(String, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)>> {
        self.fields
            .iter()
            .map(|f| {
                let (mut a, mut b) = (dev.download(f.bc_a)?, dev.download(f.bc_b)?);
                // the outlets as the last solve had them (backflow)
                if let Some(e) = f.energy.as_deref() {
                    for ((fb, _), &(ao, bo)) in e.outflow.iter().zip(&e.outflow_ab) {
                        (a[*fb], b[*fb]) = (ao, bo);
                    }
                }
                Ok((
                    f.name.clone(),
                    dev.download(f.phi)?,
                    a,
                    b,
                    dev.download(f.gamma)?,
                ))
            })
            .collect()
    }

    /// What the convection scheme of the energy equation carries out of an
    /// outflow boundary face: the gradient and the limiter of T per cell
    /// and the weights of the linear-upwind and of the central parts, so
    /// that T_out = T_P + w_lu ψ_P ∇T_P·(x_f − x_P) + w_c (T_b − T_P), as in
    /// [`foehncraft_kernels::fv::face_coefficients`].
    pub(crate) fn energy_outflow(&self, dev: &mut dyn FlowDevice) -> Result<Option<Outflow>> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(None);
        };
        let s = &f.settings;
        let blend = if s.scheme == Scheme::Upwind { 0.0 } else { 1.0 };
        let central = if s.scheme == Scheme::Central {
            s.central_blending
        } else {
            0.0
        };
        Ok(Some(Outflow {
            grad: [
                dev.download(f.grad.x)?,
                dev.download(f.grad.y)?,
                dev.download(f.grad.z)?,
            ],
            psi: dev.download(f.psi)?,
            linear: if central > 0.0 {
                (1.0 - central) * blend
            } else {
                blend
            },
            central,
        }))
    }

    /// The energy equation's h_s(T) and the heat sources over the volume
    /// (W) of the last refresh, if the case has it.
    /// (D194: h_s of the material of each cell, for the boundary enthalpy
    /// flow of every fluid).
    #[allow(clippy::type_complexity)]
    fn energy_host(&self) -> Option<((Vec<crate::energy::Enthalpy>, Vec<u32>), f64)> {
        self.fields.iter().find_map(|f| {
            f.energy.as_deref().map(|e| {
                let src: f64 = e.heat.iter().zip(&e.volume).map(|(h, v)| h * v).exact_sum();
                ((e.h.clone(), e.mat_cell.clone()), src)
            })
        })
    }

    /// The heat stored per region in the last time step (W, transient runs,
    /// stage 7d6): Σ ρ V (a₀ h_s(T) + a₁ h_s(Tⁿ) + a₂ h_s(Tⁿ⁻¹))/Δt over
    /// the cells of each region (`fluid` first), the time terms the energy
    /// equation was solved with; `None` in a steady run.
    pub fn energy_storage(&self, dev: &mut dyn FlowDevice) -> Result<Option<Vec<RegionHeat>>> {
        self.energy_storage_of(dev, None)
    }

    /// The heat stored in the held cells of the cycle loop in the last
    /// time step (W, D204): with the skin swing their temperature moves,
    /// and the heat the holding takes is what flows into them less this.
    fn energy_held_storage(&self, dev: &mut dyn FlowDevice) -> Result<f64> {
        let Some(held) = self
            .fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.held.clone())
        else {
            return Ok(0.0);
        };
        Ok(self
            .energy_storage_of(dev, Some(&held))?
            .map_or(0.0, |r| r.iter().map(|x| x.storage).sum()))
    }

    /// See [`Scalars::energy_storage`]; with `only`, the cells where it is
    /// true.
    fn energy_storage_of(
        &self,
        dev: &mut dyn FlowDevice,
        only: Option<&[bool]>,
    ) -> Result<Option<Vec<RegionHeat>>> {
        self.energy_storage_of_on(dev, only, None)
    }

    /// The pressure work of a closed volume in the heat sources of the
    /// last refresh: dp₀/dt (Pa/s) and Σ V dp₀/dt over the fluid cells
    /// (W); `None` without it.
    fn energy_compression(&self) -> Option<(f64, f64)> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        (e.compression.0 != 0.0).then_some(e.compression)
    }

    /// The heat release of the reactions per cell (W, of
    /// [`Scalars::energy_source_cells`]); `None` without reactions.
    fn energy_reaction_cells(&self) -> Option<Vec<f64>> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        (!e.reaction_cell.is_empty()).then(|| {
            e.reaction_cell
                .iter()
                .zip(&e.volume)
                .map(|(q, v)| q * v)
                .collect()
        })
    }

    /// With `properties = "mixture"` and the energy equation: the sensible
    /// enthalpy h_s(T, Y) = Σ_i Y_i (h_i(T) − h_i(T₀)), T₀ = 298.15 K, of
    /// the mixture at boundary face `fb` (J/kg), with the mass fractions
    /// of that face; `None` otherwise (the material's h_s is used).
    fn mixture_sensible(&self, fb: usize, t: f64) -> Option<f64> {
        let sp = self.species.as_deref()?;
        if sp.properties() != crate::species::PropertyModel::Mixture
            || sp.y_bface.first().is_none_or(|y| y.len() <= fb)
        {
            return None;
        }
        let h: f64 = sp
            .res
            .data
            .iter()
            .zip(&sp.y_bface)
            .map(|(d, y)| y[fb] * species_sensible(d, t))
            .sum();
        Some(match &sp.res.real {
            Some(r) => h + r.departure(&|k| sp.y_bface[k][fb], t),
            None => h,
        })
    }

    /// With reactions and `properties = "mixture"`: the heat release of the
    /// reactions at the standard state per cell, −V Σ_i h°_f,i ω_i (W),
    /// ω_i = ρ (S_u + S_p Y_i) the net production of the transported
    /// species and the closure species the rest. It is what the boundary
    /// flows of the sensible enthalpy of the mixture balance; the energy
    /// rows take −Σ h_i(T) ω_i, which differs by Σ h_s,i ω_i.
    fn reaction_formation_cells(&self, dev: &mut dyn FlowDevice) -> Result<Option<Vec<f64>>> {
        if self
            .fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .is_none_or(|e| e.reaction_cell.is_empty())
        {
            return Ok(None);
        }
        self.formation_cells(dev)
    }

    /// With `properties = "mixture"`, the energy equation and reactions:
    /// −V Σ_i h°_f,i ω_i per cell (W), see [`Self::reaction_formation_cells`].
    fn formation_cells(&self, dev: &mut dyn FlowDevice) -> Result<Option<Vec<f64>>> {
        let (Some(sp), Some(e)) = (
            self.species.as_deref(),
            self.fields.iter().find_map(|f| f.energy.as_deref()),
        ) else {
            return Ok(None);
        };
        if sp.properties() != crate::species::PropertyModel::Mixture {
            return Ok(None);
        }
        let Some(rs) = self.species_reaction() else {
            return Ok(None);
        };
        let n = sp.res.data.len();
        let hf = |i: usize| species_sensible_zero(&sp.res.data[i]);
        let hn = hf(n - 1);
        let nc = self.nc;
        let mut out = vec![0.0; nc];
        for (j, ((r, slope), &fi)) in rs.iter().zip(&sp.fields).enumerate() {
            let y = match slope {
                Some(_) => dev.download(self.fields[fi].phi)?,
                None => Vec::new(),
            };
            let dh = hf(j) - hn;
            for c in 0..nc {
                let mut w = r[c];
                if let Some(p) = slope {
                    w += p[c] * y[c];
                }
                out[c] -= e.cell_rho(c) * e.volume[c] * dh * w;
            }
        }
        Ok(Some(out))
    }

    /// The face diffusivities ρΓ of the species of a mixture with the
    /// energy equation in a turbulent flow, with the turbulent part of the
    /// current turbulence as their solves take it (D135), for the h-form
    /// correction of the mixture ([`MixtureEnthalpy::diff`]). The working
    /// `gamma` of a species does not hold it there: the mixture refresh
    /// puts the molecular values back after every solve, and the
    /// correction then missed the enthalpy that the turbulent diffusion of
    /// the species carries (a hydrogen jet at 300 K into air at 1000 K
    /// left its mixing line by up to 40 K on the axis, a turbulent hydrogen
    /// flame ran 190 K above its equilibrium temperature). A function of
    /// the current state, so that a restart continues bit for bit.
    fn species_turbulent_gamma(
        fields: &mut [Field],
        species: Option<&crate::species::Link>,
        scratch: &mut Option<(Buf, Buf)>,
        dev: &mut dyn FlowDevice,
        turb: Option<TurbCoupling>,
    ) -> Result<()> {
        let on = fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .is_some_and(|e| e.mix_on);
        let Some(sp) = species else {
            return Ok(());
        };
        let ix = &sp.fields;
        let (Some(tc), true) = (turb, on) else {
            for &i in ix {
                fields[i].turb.gamma_turbulent.clear();
            }
            return Ok(());
        };
        let Some(first) = ix.first() else {
            return Ok(());
        };
        let (g, b) = match *scratch {
            Some(x) => x,
            None => {
                let f = &fields[*first];
                let nf = dev.download(f.gamma)?.len();
                let nb = dev.download(f.bc_b)?.len();
                let x = (dev.alloc(nf)?, dev.alloc(nb)?);
                *scratch = Some(x);
                x
            }
        };
        for &i in ix {
            let f = &fields[i];
            dev.scalar_turb_faces(&ScalarTurbOps {
                mu: tc.mu,
                mu_eff: tc.mu_eff,
                gamma0: f.turb.gamma0,
                wall: tc.wall,
                fq: f.turb.fq,
                bc_a: f.bc_a,
                prt: (f.turb.prt_model, f.turb.prt),
                prt_face: f.turb.prt_face,
                gamma: g,
                bc_b: b,
            })?;
            if let (Some(y_plus), true) = (tc.y_plus, f.turb.law != thermal::NONE) {
                dev.scalar_wall_faces(&ScalarWallOps {
                    y_plus,
                    mu: tc.mu,
                    gamma0: f.turb.gamma0,
                    fq: f.turb.fq,
                    bc_a: f.bc_a,
                    law: f.turb.law,
                    prt: f.turb.prt,
                    prt_face: f.turb.prt_face,
                    y_floor: tc.y_floor,
                    gamma: g,
                    bc_b: b,
                    t_plus: None,
                })?;
            }
            fields[i].turb.gamma_turbulent = dev.download(g)?;
        }
        Ok(())
    }

    /// With `properties = "mixture"` and the energy equation: what the
    /// h-form correction of the mixture takes ([`MixtureEnthalpy`]), from
    /// the mixture of the last refresh, the old levels of the fractions in
    /// a transient solve (`transient`) and the face diffusivities of the
    /// species' last solve.
    fn mixture_enthalpy(
        &self,
        dev: &mut dyn FlowDevice,
        transient: bool,
    ) -> Result<Option<MixtureEnthalpy>> {
        let Some(sp) = self.species.as_deref() else {
            return Ok(None);
        };
        // (not yet with a phase change of the VOF or the two-fluid model,
        // whose mass sources carry an enthalpy its heat books in T form; an
        // evaporating spray is corrected below, [`MixtureEnthalpy::spray`])
        let plain = self
            .fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .is_some_and(|e| e.mix_on && e.phase_heat.is_none());
        if sp.properties() != crate::species::PropertyModel::Mixture
            || sp.y_cell.is_empty()
            || !plain
        {
            return Ok(None);
        }
        let spray = match &self.spray_species {
            Some(ss) => match self.spray_vapour_species() {
                Some(v) => Some((v, ss.rows.iter().map(|r| (r.0, r.3)).collect())),
                // the vapour is not a transported species of the mixture
                None => return Ok(None),
            },
            None => None,
        };
        let fog = match &self.fog_sink {
            Some(fs) => {
                let k = sp
                    .fields
                    .iter()
                    .position(|&i| self.fields[i].name == fs.field);
                match k.and_then(|k| sp.res.data.get(k).copied()) {
                    Some(d) => Some((d, fs.sinks().map(|&(c, m)| (c, -m)).collect())),
                    None => return Ok(None),
                }
            }
            None => None,
        };
        let nf = sp.dgeo.len();
        let mut diff = Vec::with_capacity(sp.fields.len());
        for &i in &sp.fields {
            // with its turbulent part, as its last solve had it
            let kept = &self.fields[i].turb.gamma_turbulent;
            let g = if kept.len() == nf {
                kept.clone()
            } else {
                dev.download(self.fields[i].gamma)?
            };
            diff.push(if g.len() == nf {
                g.iter().zip(&sp.dgeo).map(|(g, d)| g * d).collect()
            } else {
                Vec::new()
            });
        }
        if diff.iter().any(Vec::is_empty) {
            diff.clear();
        }
        let old = if transient {
            self.species_old_levels(dev)?.map(|[l1, l2]| (l1, l2))
        } else {
            None
        };
        Ok(Some(MixtureEnthalpy {
            species: sp.res.data.clone(),
            y: sp.y_cell.clone(),
            yb: sp.y_bface.clone(),
            old,
            diff,
            extra: if sp.mixture_averaged() {
                sp.extra_face.clone()
            } else {
                Vec::new()
            },
            formation: self.formation_cells(dev)?,
            spray,
            fog,
            fog_heat: self
                .fog_sink
                .as_ref()
                .map_or_else(Vec::new, |s| s.heat.clone()),
            dy: Vec::new(),
            real: sp.res.real.clone(),
            partial: Vec::new(),
        }))
    }

    /// A species mixture with a variable density (stage AS8c): per interior
    /// face the ratios M(Y_f)/M(Y_o) and M(Y_f)/M(Y_n) of the molar mass of
    /// the composition that the species convect through it with the fluxes
    /// `mass_flux` to those of its owner and neighbour cells, for the face
    /// density ([`crate::simplec::Flow::refresh_density`]); `None` without
    /// transported species.
    ///
    /// Y_f is the face value of each species' convection, Y_U plus the
    /// increment of its scheme (linear upwind with its limiter), from
    /// gradients and limiters of the current fields: a function of the
    /// state (the fields, their boundary values and the fluxes), so that a
    /// restart continues bit for bit (with `limiter = "mlp"` the limiter of
    /// the last solve, which the restart file keeps). The closure species
    /// takes 1 − Σ of the others; M = 1/Σ max(Y_i, 0)/M_i over the gaseous
    /// species, as the density of the mixture counts it
    /// (`crate::mixture_gas`). A face without flux keeps [1, 1].
    ///
    /// `direction`, the mass flux per face at the step start in a time
    /// step, gives the fluxes of the face composition in place of
    /// `mass_flux`: its upwind cells do not change between the outer
    /// iterations of the step.
    pub fn species_face_molar(
        &mut self,
        dev: &mut dyn FlowDevice,
        mass_flux: Buf,
        direction: Option<&[f64]>,
    ) -> Result<Option<Vec<[f64; 2]>>> {
        let Some((nf, transported)) = self
            .species
            .as_deref()
            .map(|sp| (sp.dgeo.len(), sp.fields.clone()))
        else {
            return Ok(None);
        };
        if transported.is_empty() {
            return Ok(None);
        }
        if self.zero_faces.is_none() {
            let b = dev.alloc(nf)?;
            dev.upload(b, &vec![0.0; nf])?;
            self.zero_faces = Some(b);
        }
        if self.face_scratch.is_none() {
            let nc = self.nc;
            let g = Buf3 {
                x: dev.alloc(nc)?,
                y: dev.alloc(nc)?,
                z: dev.alloc(nc)?,
            };
            let b = [
                dev.alloc(nc)?,
                dev.alloc(nf)?,
                dev.alloc(nf)?,
                dev.alloc(nf)?,
                dev.alloc(nf)?,
            ];
            self.face_scratch = Some((g, b));
        }
        let (Some(zero), Some((g, [psi_s, w_cp, w_cn, w_bf, w_m]))) =
            (self.zero_faces, self.face_scratch)
        else {
            return Ok(None);
        };
        let (mass_flux, m) = match direction {
            Some(d) if d.len() == nf => {
                dev.upload(w_m, d)?;
                (w_m, d.to_vec())
            }
            _ => (mass_flux, dev.download(mass_flux)?),
        };
        let ni = nf - self.xf.len();
        let mut dy = Vec::with_capacity(transported.len());
        for &i in &transported {
            let f = &self.fields[i];
            let s = &f.settings;
            let upwind = s.scheme == Scheme::Upwind;
            // the gradient and the limiter of the current field, as the
            // species' own solve takes them (`Scalars::solve`)
            let (grad, psi) = if upwind {
                (f.grad, f.psi)
            } else {
                dev.gradient_with(f.lsq, f.phi, f.bc_a, f.bc_b, f.jump, g)?;
                if f.mlp.is_some() || s.limiter == LimiterKind::None {
                    (g, f.psi)
                } else {
                    let eps2 = match (s.limiter, f.eps2) {
                        (LimiterKind::Venkatakrishnan, Some(b)) => Eps2::Cells(b),
                        (LimiterKind::BarthJespersen, _) => Eps2::Single(-1.0),
                        _ => {
                            let (mn, mx) = dev.min_max(f.phi)?;
                            let e = s.limiter_k * (mx - mn);
                            Eps2::Single(e * e)
                        }
                    };
                    dev.limiter_with(f.phi, f.bc_a, f.bc_b, f.jump, g, eps2, psi_s)?;
                    (g, psi_s)
                }
            };
            dev.scalar_faces(&ScalarFaceArgs {
                bc_a: f.bc_a,
                bc_b: f.bc_b,
                jump: f.jump,
                mass_flux,
                gamma: zero,
                phi: f.phi,
                grad,
                psi,
                blend: if upwind { 0.0 } else { 1.0 },
                central: if s.scheme == Scheme::Central {
                    s.central_blending
                } else {
                    0.0
                },
                beta: s.central_bounding,
                nonorth: 0.0,
                bound: if s.bounded { 1.0 } else { 0.0 },
                cp: w_cp,
                cn: w_cn,
                bf: w_bf,
            })?;
            // b_f = ṁ (Y_f − Y_U) on an interior face without diffusion
            let b = dev.download(w_bf)?;
            dy.push(
                (0..ni)
                    .map(|f| if m[f] != 0.0 { b[f] / m[f] } else { 0.0 })
                    .collect::<Vec<f64>>(),
            );
        }
        let Some(sp) = self.species.as_deref() else {
            return Ok(None);
        };
        let data = &sp.res.data;
        let n = data.len();
        if dy.len() + 1 != n || sp.y_cell.len() != n {
            return Ok(None);
        }
        let molar = |y: &dyn Fn(usize) -> f64| {
            let mut inv = 0.0;
            for (i, s) in data.iter().enumerate() {
                if !s.is_condensed() {
                    inv += y(i).max(0.0) / s.molar_mass;
                }
            }
            1.0 / inv
        };
        let yc = &sp.y_cell;
        let out = (0..ni)
            .map(|f| {
                if m[f] == 0.0 {
                    return [1.0, 1.0];
                }
                let (o, nb) = (sp.owner_of(f), sp.neighbour_of(f));
                let u = if m[f] > 0.0 { o } else { nb };
                let mf = molar(&|i| {
                    if i + 1 < n {
                        yc[i][u] + dy[i][f]
                    } else {
                        yc[i][u] - (0..n - 1).map(|k| dy[k][f]).sum::<f64>()
                    }
                });
                [mf / molar(&|i| yc[i][o]), mf / molar(&|i| yc[i][nb])]
            })
            .collect();
        Ok(Some(out))
    }

    /// The increments Y_f − Y_U of the species' face values on the
    /// interior faces with the fluxes `mass_flux` (from the face kernel of
    /// their own convection, with their gradients and limiters of the last
    /// solve, ρΓ = 0), into `mx`: the energy of a species mixture convects
    /// the enthalpy of the face composition that the species convect
    /// (stage AS8b for the all-speed form, stage AS8c for the low-Mach
    /// forms). Boundary faces keep the composition of the boundary
    /// (inflow) or of the owner (outflow), as the ledger books it.
    fn species_face_flux(
        &self,
        dev: &mut dyn FlowDevice,
        mass_flux: Buf,
        mx: &mut MixtureEnthalpy,
    ) -> Result<()> {
        let (Some(sp), Some(zero)) = (self.species.as_deref(), self.zero_faces) else {
            return Ok(());
        };
        let nf = sp.dgeo.len();
        let m = dev.download(mass_flux)?;
        let ni = nf - self.xf.len();
        let mut dy = Vec::with_capacity(sp.fields.len());
        for &i in &sp.fields {
            let f = &self.fields[i];
            let s = &f.settings;
            dev.scalar_faces(&ScalarFaceArgs {
                bc_a: f.bc_a,
                bc_b: f.bc_b,
                jump: f.jump,
                mass_flux,
                gamma: zero,
                phi: f.phi,
                grad: f.grad,
                psi: f.psi,
                blend: if s.scheme == Scheme::Upwind { 0.0 } else { 1.0 },
                central: if s.scheme == Scheme::Central {
                    s.central_blending
                } else {
                    0.0
                },
                beta: s.central_bounding,
                nonorth: 0.0,
                bound: if s.bounded { 1.0 } else { 0.0 },
                cp: self.cp,
                cn: self.cn,
                bf: self.bf,
            })?;
            // b_f = ṁ (Y_f − Y_U) on an interior face without diffusion
            let b = dev.download(self.bf)?;
            dy.push(
                (0..ni)
                    .map(|f| if m[f] != 0.0 { b[f] / m[f] } else { 0.0 })
                    .collect(),
            );
        }
        mx.dy = dy;
        Ok(())
    }

    /// The mass fractions of a species mixture (closure last) per own cell
    /// at the old levels n and n − 1 of a time step (`None` without species
    /// or outside a time step).
    pub(crate) fn species_old_levels(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Option<[Vec<Vec<f64>>; 2]>> {
        let Some(sp) = self.species.as_deref() else {
            return Ok(None);
        };
        if sp.fields.is_empty() {
            return Ok(None);
        }
        let mut l1 = Vec::with_capacity(sp.res.len());
        let mut l2 = Vec::with_capacity(sp.res.len());
        for &i in &sp.fields {
            let f = &self.fields[i];
            match f.old {
                Some((o1, o2, _)) => {
                    l1.push(dev.download(f.content.map_or(o1, |c| c.0))?);
                    l2.push(dev.download(f.content.map_or(o2, |c| c.1))?);
                }
                None => return Ok(None),
            }
        }
        for l in [&mut l1, &mut l2] {
            let n = l.first().map_or(0, Vec::len);
            let last = (0..n)
                .map(|c| (1.0 - l.iter().map(|y| y[c]).sum::<f64>()).max(0.0))
                .collect();
            l.push(last);
        }
        Ok(Some([l1, l2]))
    }

    /// The species data of the vapour of an evaporating spray, when the
    /// vapour is a transported species of a `properties = "mixture"` gas
    /// whose energy equation takes the mixture's h-form correction (D150,
    /// `[energy] mixture_enthalpy`); `None` otherwise.
    fn spray_vapour_species(&self) -> Option<foehncraft_kernels::species::Species> {
        let ss = self.spray_species.as_ref()?;
        let sp = self.species.as_deref()?;
        if sp.properties() != crate::species::PropertyModel::Mixture {
            return None;
        }
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        if !e.mix_on || e.phase_heat.is_some() {
            return None;
        }
        let k = sp
            .fields
            .iter()
            .position(|&i| self.fields[i].name == ss.vapour)?;
        sp.res.data.get(k).copied()
    }

    /// q''' V per cell of the energy equation (W; empty without it).
    fn energy_source_cells(&self) -> Vec<f64> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .map(|e| e.heat.iter().zip(&e.volume).map(|(h, v)| h * v).collect())
            .unwrap_or_default()
    }

    /// [`Scalars::energy_storage_of`] with the cell arrays gathered by `g`
    /// into the order of the whole mesh (a run on ranks, MPI step W7;
    /// collective), so that the sums run in the order of one rank.
    pub(crate) fn energy_storage_of_on(
        &self,
        dev: &mut dyn FlowDevice,
        only: Option<&[bool]>,
        g: Option<&mut crate::ranks::Fields<'_>>,
    ) -> Result<Option<Vec<RegionHeat>>> {
        let Some(st) = self.last_step else {
            return Ok(None);
        };
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(None);
        };
        let (Some(e), Some((o1, o2, _))) = (f.energy.as_deref(), f.old) else {
            return Ok(None);
        };
        let mut t = dev.download(f.phi)?;
        let mut t1 = dev.download(o1)?;
        let mut t2 = if st.a[2] != 0.0 {
            dev.download(o2)?
        } else {
            vec![0.0; t.len()]
        };
        let (mut mat_cell, mut volume) = (
            std::borrow::Cow::Borrowed(&e.mat_cell[..]),
            std::borrow::Cow::Borrowed(&e.volume[..]),
        );
        // the variable density (stage 7c): ρ and ∂ρ/∂t per cell
        let mut var_rho = e.var_rho.as_ref().map(std::borrow::Cow::Borrowed);
        // a mixture (one rank): its h_s(T, Y), with the fractions of each
        // level, as the equation stores it
        let mix = if g.is_none() {
            self.mixture_enthalpy(dev, true)?
                .filter(|mx| mx.old.is_some() && mx.y.first().is_some_and(|y| y.len() >= t.len()))
        } else {
            None
        };
        // two fluids: ρ c_p of the levels n + 1 and n
        let mut two = match (&e.capacity_before, &e.mixture) {
            (Some(b), Some(_)) => Some((
                (0..b.len())
                    .map(|c| e.cell_rho(c) * e.cp_cell[c])
                    .collect::<Vec<f64>>(),
                b.clone(),
            )),
            _ => None,
        };
        if let Some(g) = g {
            use crate::restart::FieldMap as _;
            if let Some((now, before)) = two.as_mut() {
                *now = g.cells(now)?;
                *before = g.cells(before)?;
            }
            t = g.cells(&t)?;
            t1 = g.cells(&t1)?;
            t2 = g.cells(&t2)?;
            let mc: Vec<f64> = e.mat_cell.iter().map(|&x| f64::from(x)).collect();
            mat_cell = g.cells(&mc)?.into_iter().map(|x| x as u32).collect();
            volume = std::borrow::Cow::Owned(g.cells(&e.volume)?);
            if let Some(v) = e.var_rho.as_ref() {
                // the same branch on every rank: an empty ∂ρ/∂t is empty
                // on all of them (outside a time step)
                let drho_dt = if v.drho_dt.is_empty() {
                    Vec::new()
                } else {
                    g.cells(&v.drho_dt)?
                };
                var_rho = Some(std::borrow::Cow::Owned(VarRho {
                    rho: g.cells(&v.rho)?,
                    drho_dt,
                    pressure_work: v.pressure_work,
                    pressure_work_cells: v.pressure_work_cells.clone(),
                }));
            }
        }
        let [a0, a1, a2] = st.a;
        let mut per = vec![0.0; e.regions.len()];
        for c in 0..mat_cell.len() {
            if only.is_some_and(|o| !o[c]) {
                continue;
            }
            let m = mat_cell[c] as usize;
            if let Some((now, before)) = &two {
                // what the rows store and what the bounded convection adds,
                // T ∂(ρ c_p)/∂t: with BDF1 the change of ρ c_p T
                let l = a0 * t[c] + a1 * t1[c] + if a2 != 0.0 { a2 * t2[c] } else { 0.0 };
                per[m] += volume[c] / st.dt
                    * (before[c] * l + (now[c] - before[c]) * (t[c] - crate::energy::H_REF_T));
                continue;
            }
            let h = &e.h[m];
            let hn = |x: f64| match &mix {
                Some(mx) if m == 0 => mx.cell(c, x),
                _ => h.at(x),
            };
            let ho = |k: usize, x: f64| match &mix {
                Some(mx) if m == 0 => mx.cell_old(k, c, x),
                _ => h.at(x),
            };
            if let (Some(w), Some(x)) = (
                e.melt.as_deref().and_then(|ml| ml.free.as_ref()),
                &e.mats[m].melting,
            ) {
                // a phase that melts below a free surface: the heat of what
                // is in the cell, and that of the water which took the place
                // of the gas in the step, both from the melting point on
                let heat = |t: f64| w.heat(h, x, t);
                let gas = |t: f64| w.gas_capacity * (t - x.solidus);
                let sum = |g: &dyn Fn(f64) -> f64| {
                    a0 * g(t[c]) + a1 * g(t1[c]) + if a2 != 0.0 { a2 * g(t2[c]) } else { 0.0 }
                };
                let (a, was) = (w.alpha[c], w.before[c]);
                per[m] += volume[c] / st.dt
                    * (a * sum(&heat)
                        + (1.0 - a) * sum(&gas)
                        + (a - was) * (heat(t[c]) - gas(t[c])));
                let ml = e.melt.as_deref().map_or(0.0, |ml| ml.rate(c, st.a));
                per[m] += w.rho[1] * volume[c] * x.latent * ml / st.dt;
                continue;
            }
            let mut l = a0 * hn(t[c]) + a1 * ho(1, t1[c]);
            if a2 != 0.0 {
                l += a2 * ho(2, t2[c]);
            }
            match var_rho.as_deref().filter(|v| !v.rho[c].is_nan()) {
                // the bounded convection Σ ṁ (h_f − h_P) adds h_P ∂ρ/∂t
                // to the boundary outflow Σ ṁ h_f: the storage of the
                // ledger is ∂(ρ h)/∂t (stage 7c)
                Some(v) => {
                    let d = v.drho_dt.get(c).copied().unwrap_or(0.0);
                    per[m] += volume[c] * (v.rho[c] * l / st.dt + hn(t[c]) * d);
                }
                None => per[m] += e.mats[m].rho * volume[c] * l / st.dt,
            }
            // the latent heat of a melting material (step 41; one rank)
            if let (Some(ml), Some(x)) = (e.melt.as_deref(), &e.mats[m].melting) {
                per[m] += e.mats[m].rho * volume[c] * x.latent * ml.rate(c, st.a) / st.dt;
            }
        }
        // with a thermal acceleration (D213) the equation stores f times
        // the heat of the true ρ c_p; the rest is booked as inertia scaling
        let mut out: Vec<RegionHeat> = e
            .regions
            .iter()
            .zip(per)
            .zip(&e.inertia)
            .map(|((r, s), &f)| RegionHeat {
                region: r.clone(),
                storage: f * s,
                inertia_scaling: (1.0 - f) * s,
            })
            .collect();
        // the matrices of the porous regions (D271)
        if let (Some(pm), None) = (e.porous.as_deref(), only) {
            for (name, s) in pm.names().iter().zip(pm.storage(st.a, st.dt)) {
                out.push(RegionHeat {
                    region: crate::porous_energy::Matrix::label(name),
                    storage: s,
                    inertia_scaling: 0.0,
                });
            }
        }
        Ok(Some(out))
    }

    /// The heat flow through the faces between two regions of the energy
    /// equation (W, the flux of the last assembly, exact with the one-sided
    /// gradients and the contact resistance of stage 7d2), with the area
    /// and the area-mean face temperature: (name, heat flow, area, mean
    /// temperature). Between the fluid and a solid region the name is
    /// `interface-<solid>`, the heat flows into the fluid and the
    /// temperature is the fluid side's; between two solids, or two fluids
    /// with a thin wall between them, `interface-<a>-<b>`, into `a`.
    pub fn energy_interfaces(&self) -> Vec<(String, f64, f64, f64)> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.cond.as_ref())
            .map(|c| c.report())
            .unwrap_or_default()
    }

    /// The two regions of each interface of [`Scalars::energy_interfaces`],
    /// in its order: `[into, from]`.
    pub fn energy_interface_regions(&self) -> Vec<[String; 2]> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.cond.as_ref())
            .map(|c| c.report_regions())
            .unwrap_or_default()
    }

    /// The heat flow into the domain per boundary face that the cross
    /// terms of orthotropic solids add (W, of the last assembly).
    fn energy_boundary_cross(&self) -> Option<&[f64]> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.cond.as_ref())
            .filter(|c| !c.cross.is_empty())
            .map(|c| c.boundary_cross.as_slice())
    }

    /// The regions of [`Scalars::energy_storage`]: those of the energy
    /// equation, then the matrices of the porous regions.
    pub fn energy_storage_names(&self) -> Vec<String> {
        let mut v = self.energy_regions();
        if let Some(pm) = self.porous_matrix() {
            v.extend(
                pm.names()
                    .iter()
                    .map(|n| crate::porous_energy::Matrix::label(n)),
            );
        }
        v
    }

    /// The matrix temperatures of the porous regions (D271).
    pub fn porous_matrix(&self) -> Option<&crate::porous_energy::Matrix> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.porous.as_deref())
    }

    /// See [`Scalars::porous_matrix`].
    pub fn porous_matrix_mut(&mut self) -> Option<&mut crate::porous_energy::Matrix> {
        self.fields
            .iter_mut()
            .find_map(|f| f.energy.as_deref_mut())
            .and_then(|e| e.porous.as_deref_mut())
    }

    /// The regions of the energy equation (`fluid` first, then the solid
    /// regions), the first entries of [`Scalars::energy_storage`]; empty without
    /// the energy equation.
    pub fn energy_regions(&self) -> Vec<String> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref().map(|e| e.regions.clone()))
            .unwrap_or_default()
    }

    /// The factor on ρ c_p per region of the energy equation (the order of
    /// [`Scalars::energy_regions`]; thermal acceleration, D213).
    pub fn energy_inertia(&self) -> Vec<f64> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref().map(|e| e.inertia.clone()))
            .unwrap_or_default()
    }

    /// The device arrays of T_b = a T_P + b of the energy equation: T per
    /// cell, a and b per boundary face (GPU plan G1c).
    pub(crate) fn energy_boundary_bufs(&self) -> Option<(Buf, Buf, Buf)> {
        self.fields
            .iter()
            .find(|f| f.energy.is_some())
            .map(|f| (f.phi, f.bc_a, f.bc_b))
    }

    /// The temperature per boundary face of the energy equation, T_b = a
    /// T_P + b with the boundary coefficients of the last refresh (stage
    /// 7c: the density of the boundary faces).
    pub fn energy_boundary_temperature(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Option<Vec<f64>>> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(None);
        };
        let e = f.energy.as_deref().expect("energy");
        let ni = e.neighbour.len();
        let a = dev.download(f.bc_a)?;
        let b = dev.download(f.bc_b)?;
        // the temperature of the boundary cells alone where they are fewer
        // than the cells (GPU plan G1b)
        let owners: Vec<u32> = e.owner[ni..].to_vec();
        if owners.len() < e.volume.len() {
            let t = dev.gather(f.phi, &owners)?;
            return Ok(Some((0..a.len()).map(|fb| a[fb] * t[fb] + b[fb]).collect()));
        }
        let t = dev.download(f.phi)?;
        Ok(Some(
            (0..a.len())
                .map(|fb| a[fb] * t[e.owner[ni + fb] as usize] + b[fb])
                .collect(),
        ))
    }

    /// The boundary coefficients of the energy equation per boundary face
    /// of its last refresh, T_b = a T_P + b, with the face conductivity k_f
    /// (the wall function included) and T_P of the owner cell (stage F1:
    /// the heat a wall takes from a non-adiabatic flamelet table's flow,
    /// k_f dgeo (T_b − T_P) per face); `None` without the energy equation.
    #[allow(clippy::type_complexity)]
    pub(crate) fn energy_boundary_coefficients(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Option<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)>> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(None);
        };
        let e = f.energy.as_deref().expect("energy");
        let ni = e.neighbour.len();
        let t = dev.download(f.phi)?;
        let a = dev.download(f.bc_a)?;
        let b = dev.download(f.bc_b)?;
        let g = dev.download(f.gamma)?;
        let gb = g[g.len() - a.len()..].to_vec();
        let tp = (0..a.len())
            .map(|fb| t[e.owner[ni + fb] as usize])
            .collect();
        Ok(Some((a, b, gb, tp)))
    }

    /// Sets the temperature of boundary faces (boundary-face index, K) that
    /// the all-speed form computes (step 33, stage AS3): on the faces of
    /// an inlet with a temperature it replaces the given value, on the
    /// faces of an outlet it is the temperature of the backflow. Acts from
    /// the next energy refresh.
    pub fn set_energy_face_temperatures(&mut self, mut v: Vec<(usize, f64)>) {
        v.sort_by_key(|x| x.0);
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.face_temperature = v;
        }
    }

    /// Sets the source of the total energy per cell (W/m³; the all-speed
    /// form, step 33): it acts in the next energy solve.
    pub fn set_total_energy(&mut self, v: Option<Vec<f64>>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.total_energy = v;
        }
    }

    /// Sets the ratio c_p/c_p^ig of a real gas per cell (with the halo;
    /// the all-speed form, stage AS4b): it acts in the next energy solve.
    pub fn set_capacity_ratio(&mut self, v: Option<Vec<f64>>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.capacity_ratio = v;
        }
    }

    /// Sets the coefficients (W/K per interior face) of the temperature
    /// part of the shock flux of the all-speed form (stage AS3b): they act
    /// in the next energy solve.
    pub fn set_shock_faces(&mut self, v: Option<Vec<f64>>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.shock_faces = v;
        }
        self.shock_slots[0].fresh = false;
    }

    /// Sets the coefficients k ρ̄ (kg/s) per interior face of the mass
    /// fractions' part of the shock flux of the all-speed form (stage
    /// AS7): they act in the next species solves.
    pub fn set_shock_mass(&mut self, v: Option<Vec<f64>>) {
        self.shock_mass = v;
        self.shock_slots[1].fresh = false;
    }

    /// Sets (ρ_k − ρ)/(ρ Δt) per own cell of the density levels n and
    /// n − 1, with which the species rows of a time step with a variable
    /// density store ρY conservatively (stages AS7 and AS8c): they act in
    /// the next species solves.
    pub fn set_species_storage(&mut self, v: Option<Vec<[f64; 2]>>) {
        self.species_storage = v;
    }

    /// The rates of [`Self::set_species_storage`] that the species rows
    /// of the last solves took, for the species ledger.
    pub fn species_storage(&self) -> Option<&[[f64; 2]]> {
        self.species_storage.as_deref()
    }

    /// Sets the molecular ρ_f Γ_f of the passive scalars (not the energy
    /// equation, not the species, whose diffusivities the mixture gives)
    /// from the face densities `rho_face` of a variable density (step 35,
    /// BFB-1a): mean age and exposure scalars of a furnace diffuse with
    /// the local density.
    pub fn set_passive_density(
        &mut self,
        dev: &mut dyn FlowDevice,
        rho_face: &[f64],
    ) -> Result<()> {
        let species: Vec<usize> = self
            .species
            .as_deref()
            .map_or_else(Vec::new, |s| s.fields.clone());
        for (i, f) in self.fields.iter().enumerate() {
            if f.energy.is_some() || species.contains(&i) || self.conservative.contains(&f.name) {
                continue;
            }
            let Some(g) = f.kin_gamma.as_deref() else {
                continue;
            };
            anyhow::ensure!(
                g.len() == rho_face.len(),
                "scalar {}: {} face diffusivities, {} face densities",
                f.name,
                g.len(),
                rho_face.len()
            );
            let v: Vec<f64> = g.iter().zip(rho_face).map(|(g, r)| r * g).collect();
            dev.upload(f.gamma, &v)?;
            dev.upload(f.turb.gamma0, &v)?;
        }
        Ok(())
    }

    /// Sets ρ_f Γ_f of the passive scalar `name` per face (two fluids by
    /// the volume of fluid, each with its own diffusivity).
    pub(crate) fn set_conductivity(
        &mut self,
        dev: &mut dyn FlowDevice,
        name: &str,
        g: &[f64],
    ) -> Result<()> {
        if let Some(f) = self.fields.iter().find(|f| f.name == name) {
            dev.upload(f.gamma, g)?;
            dev.upload(f.turb.gamma0, g)?;
        }
        Ok(())
    }

    /// Sets the variable density of the fluid (stage 7c): it acts from the
    /// next energy solve.
    pub fn set_energy_density(&mut self, v: Option<VarRho>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.var_rho = v;
        }
    }

    /// The density of level n per cell as the storage of the passive scalars.
    /// The rows take the convection relative to c_P, ρⁿ(cⁿ⁺¹ − cⁿ)V/Δt +
    /// Σ ṁ_f (c_f − cⁿ⁺¹): with Σ ṁ_f = −(ρⁿ⁺¹ − ρⁿ)V/Δt that is the
    /// conservative (ρⁿ⁺¹cⁿ⁺¹ − ρⁿcⁿ)V/Δt + Σ ṁ_f c_f.
    pub(crate) fn set_storage(&mut self, dev: &mut dyn FlowDevice, rho: &[f64]) -> Result<()> {
        let b = match self.storage {
            Some(b) => b,
            None => dev.alloc(rho.len())?,
        };
        self.storage = Some(b);
        dev.upload(b, rho)
    }

    /// True with the energy equation among the fields.
    pub fn has_energy(&self) -> bool {
        self.fields.iter().any(|f| f.energy.is_some())
    }

    /// Sets the factor on ρ c_p per region (D213); it acts from the next
    /// energy solve. Only between time steps: the storage of a step is
    /// then that of one factor.
    pub fn set_energy_inertia(&mut self, factors: &[f64]) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            for (a, &b) in e.inertia.iter_mut().zip(factors) {
                *a = b;
            }
        }
    }

    /// Per region of the energy equation (the order of
    /// [`Scalars::energy_regions`]): the volume (m³), the true heat
    /// capacity Σ ρ c_p V (J/K, c_p of the last refresh) and the
    /// volume-mean temperature (K).
    pub fn energy_region_state(&self, dev: &mut dyn FlowDevice) -> Result<Vec<(f64, f64, f64)>> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(Vec::new());
        };
        let Some(e) = f.energy.as_deref() else {
            return Ok(Vec::new());
        };
        let t = dev.download(f.phi)?;
        let mut out = vec![(0.0, 0.0, 0.0); e.regions.len()];
        for (c, (((&m, &v), &cp), &tc)) in e
            .mat_cell
            .iter()
            .zip(&e.volume)
            .zip(&e.cp_cell)
            .zip(&t)
            .enumerate()
        {
            let m = m as usize;
            out[m].0 += v;
            out[m].1 += e.cell_rho(c) * cp * v;
            out[m].2 += tc * v;
        }
        for o in &mut out {
            if o.0 > 0.0 {
                o.2 /= o.0;
            }
        }
        Ok(out)
    }

    /// Per region of the energy equation: the volume means of ρ c_p
    /// (J/(m³ K)) and of the conductivity k (W/(m K); the mean of the
    /// diagonal of an orthotropic region) at the current temperature, from
    /// the materials themselves (D204: the effusivity and the skin depth of
    /// the skin swing, also before the first refresh of the face values).
    pub fn energy_region_material(&self, dev: &mut dyn FlowDevice) -> Result<Vec<(f64, f64)>> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(Vec::new());
        };
        let Some(e) = f.energy.as_deref() else {
            return Ok(Vec::new());
        };
        let t = dev.download(f.phi)?;
        let mut sum = vec![(0.0, 0.0, 0.0); e.regions.len()];
        for (c, (&m, &v)) in e.mat_cell.iter().zip(&e.volume).enumerate() {
            let mat = &e.mats[m as usize];
            let tc = if e.dependent { t[c] } else { mat.t_ref };
            let k = mat.tensor(tc);
            let s = &mut sum[m as usize];
            s.0 += v;
            s.1 += e.cell_rho(c) * mat.cp.at(tc) * v;
            s.2 += (k[0][0] + k[1][1] + k[2][2]) / 3.0 * v;
        }
        Ok(sum
            .iter()
            .map(|&(v, c, k)| if v > 0.0 { (c / v, k / v) } else { (0.0, 0.0) })
            .collect())
    }

    /// The mean conductivity per region of the energy equation (W/(m K),
    /// over the internal faces between two cells of the region, of the
    /// last refresh; the skin depth of D213).
    pub fn energy_region_conductivity(&self) -> Vec<f64> {
        let Some(e) = self.fields.iter().find_map(|f| f.energy.as_deref()) else {
            return Vec::new();
        };
        let mut sum = vec![(0.0, 0.0); e.regions.len()];
        for (f, &n) in e.neighbour.iter().enumerate() {
            let a = e.mat_cell[e.owner[f] as usize];
            if a == e.mat_cell[n as usize] {
                sum[a as usize].0 += e.k_face[f];
                sum[a as usize].1 += 1.0;
            }
        }
        sum.iter()
            .map(|&(k, n)| if n > 0.0 { k / n } else { 0.0 })
            .collect()
    }

    /// The fluid–solid interface faces of the energy equation with their
    /// state of the last solve (D204): (slot, face, whether the solid cell
    /// is the owner, [area, G, G_fluid, heat into the solid, T_s*, T_w])
    /// as `Conduction::face_states`.
    pub fn energy_fluid_solid_faces(&self) -> Vec<(usize, u32, bool, [f64; 6])> {
        let Some(e) = self.fields.iter().find_map(|f| f.energy.as_deref()) else {
            return Vec::new();
        };
        let Some(cd) = e.cond.as_ref() else {
            return Vec::new();
        };
        let mc = &e.mat_cell;
        let fo: Vec<Option<bool>> = cd
            .faces
            .iter()
            .map(
                |fa| match (mc[fa.o as usize] == 0, mc[fa.n as usize] == 0) {
                    (true, false) => Some(true),
                    (false, true) => Some(false),
                    _ => None,
                },
            )
            .collect();
        cd.face_states(&fo)
            .into_iter()
            .enumerate()
            .zip(&cd.faces)
            .filter_map(|((i, st), fa)| st.map(|x| (i, fa.f, !fo[i].unwrap_or(true), x)))
            .collect()
    }

    /// The report pair (index of [`Scalars::energy_interfaces`]) of the
    /// interface face in `slot`.
    pub fn energy_interface_pair(&self, slot: usize) -> usize {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.cond.as_ref())
            .map_or(0, |c| c.faces[slot].pair)
    }

    /// The owner and neighbour cells of the interface face in `slot`.
    pub fn energy_interface_cells(&self, slot: usize) -> (u32, u32) {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.cond.as_ref())
            .map_or((0, 0), |c| (c.faces[slot].o, c.faces[slot].n))
    }

    /// The sum of the heat added to cells from outside (W, D204), if any.
    fn energy_extra_total(&self) -> Option<f64> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.extra_heat.as_ref())
            .map(|x| x.iter().exact_sum())
    }

    /// The heat added to cells that the rows of the last solve took (W).
    fn energy_extra_taken(&self) -> f64 {
        (self.fields.iter())
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.extra_taken)
            .unwrap_or(0.0)
    }

    /// Sets or clears the heat of a two-way coupled spray (SP2b): per spray
    /// cell (cell, Q + G T*, G) in W and W/K.
    pub(crate) fn set_energy_spray(
        &mut self,
        dev: &mut dyn FlowDevice,
        rows: Option<Vec<(u32, f64, f64)>>,
    ) -> Result<()> {
        let nc = self.nc;
        let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) else {
            return Ok(());
        };
        if rows.is_some() && e.robin_sp.is_none() {
            e.robin_sp = Some(dev.alloc(nc)?);
        }
        e.spray_heat = rows;
        Ok(())
    }

    /// Sets or clears the heat of thermal radiation (R1b): per cell (cell,
    /// Q + G T*, G) in W and W/K, and Q per row (the power at T*).
    pub(crate) fn set_energy_radiation(
        &mut self,
        dev: &mut dyn FlowDevice,
        rows: Option<RadiationRows>,
    ) -> Result<()> {
        let nc = self.nc;
        let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) else {
            return Ok(());
        };
        if rows.is_some() && e.robin_sp.is_none() {
            e.robin_sp = Some(dev.alloc(nc)?);
        }
        e.radiation_heat = rows;
        Ok(())
    }

    /// Sets what thermal radiation takes out of the domain by boundary (W,
    /// RA1), for the boundary rows of the ledger.
    pub(crate) fn set_energy_radiation_out(&mut self, out: Vec<(String, f64)>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.radiation_out = out;
        }
    }

    /// Sets the radiative flux of the walls whose heat flow is not fixed by
    /// a temperature (BFB-3a), `(boundary face, h_r, c, Q*)`: q = c − h_r
    /// T_b (W/m²) adds to the wall's thermal condition from the next
    /// energy solve, implicit in T_b like a convection condition.
    pub(crate) fn set_energy_radiation_walls(&mut self, mut v: Vec<(usize, f64, f64, f64)>) {
        v.sort_by_key(|x| x.0);
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.radiation_walls = v;
        }
    }

    /// What thermal radiation takes out of the domain by boundary (W, RA1).
    pub(crate) fn energy_radiation_out(&self) -> Vec<(String, f64)> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .map(|e| e.radiation_out.clone())
            .unwrap_or_default()
    }

    /// The heat thermal radiation puts into the cells at the temperature
    /// `t` (W), Σ (Q + G T* − G T), if set (R1b): what leaves through open
    /// boundaries and fixed-temperature walls, with the opposite sign, and
    /// the statistical part of the Monte Carlo account.
    pub(crate) fn energy_radiation_total(&self, t: &[f64]) -> Option<f64> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let rows = &e.radiation_heat.as_ref()?.0;
        Some(
            rows.iter()
                .map(|&(c, q, g)| q - g * t[c as usize])
                .exact_sum(),
        )
    }

    /// The material index of every cell of the energy equation and the
    /// regions of the materials (`fluid` first), the conductivity per cell
    /// at the temperature `t` (the first principal value of an orthotropic
    /// solid); `None` without the energy equation.
    pub(crate) fn energy_cell_materials(
        &self,
        t: &[f64],
    ) -> Option<(Vec<u32>, Vec<String>, Vec<f64>)> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let k = e
            .mat_cell
            .iter()
            .zip(t)
            .map(|(&m, &tc)| e.mats[m as usize].k.at(tc))
            .collect();
        Some((e.mat_cell.clone(), e.regions.clone(), k))
    }

    /// The conductivity of the cells `cells` at their temperatures in `t`
    /// (of all cells), zero for the others; `None` without the energy
    /// equation.
    pub(crate) fn energy_conductivity_at(&self, cells: &[u32], t: &[f64]) -> Option<Vec<f64>> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let mut k = vec![0.0; t.len()];
        for &c in cells {
            let c = c as usize;
            k[c] = e.mats[e.mat_cell[c] as usize].k.at(t[c]);
        }
        Some(k)
    }

    /// Whether the heat source of the energy equation reads the velocity
    /// gradient and the viscosity of the flow (Φ of `viscous_heating`).
    pub(crate) fn energy_heats_viscously(&self) -> bool {
        self.fields
            .iter()
            .filter_map(|f| f.energy.as_deref())
            .any(|e| e.viscous_heating)
    }

    /// Sets or clears the friction heat per cell (W/m³) of a melt beside a
    /// gas ([`crate::rheology`]).
    pub(crate) fn set_friction(&mut self, heat: Option<Vec<f64>>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.friction = heat;
        }
    }

    /// Sets or clears the heat of the friction at slipping walls per cell
    /// (W/m³, [`crate::slip`]).
    pub(crate) fn set_slip_heat(&mut self, heat: Option<Vec<f64>>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.slip_heat = heat;
        }
    }

    /// Sets or clears the latent heat of the phase change of a
    /// volume-of-fluid case (MP2): per interface cell (cell, Q + G T_sat,
    /// G) in W and W/K.
    pub(crate) fn set_energy_phase(
        &mut self,
        dev: &mut dyn FlowDevice,
        rows: Option<Vec<(u32, f64, f64)>>,
    ) -> Result<()> {
        let nc = self.nc;
        let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) else {
            return Ok(());
        };
        if rows.is_some() && e.robin_sp.is_none() {
            e.robin_sp = Some(dev.alloc(nc)?);
        }
        e.phase_heat = rows;
        e.phase_carry = None;
        Ok(())
    }

    /// The mass flows of a phase-change interface out of its cells (kg/s,
    /// negative into a cell), for the heat balance: the energy rows are
    /// not in conservation form, so the sensible heat ṁ h(T) that crosses
    /// the interface with the mass is no source of theirs.
    pub(crate) fn set_energy_phase_carry(&mut self, rows: Vec<(u32, f64)>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.phase_carry = Some(rows);
        }
    }

    /// Sets the two-fluid mixture of a volume-of-fluid case (MP2): ρ per
    /// cell and c_p per cell and face, λ and μ per face, in place of the
    /// fluid's.
    pub(crate) fn set_energy_vof(&mut self, rho: Vec<f64>, mix: MixtureProps) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.var_rho = Some(VarRho {
                rho,
                drho_dt: Vec::new(),
                pressure_work: 0.0,
                pressure_work_cells: Vec::new(),
            });
            e.mixture = Some(mix);
        }
    }

    /// ρ c_p per own cell of level n of two fluids, the storage of the
    /// energy equation's rows (`None`: that of the present mixture).
    pub(crate) fn set_energy_capacity_before(&mut self, cap: Option<Vec<f64>>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.capacity_before = cap;
        }
    }

    /// Two fluids whose energy equation keeps the heat of a step: what the
    /// heat balance needs of the last solve on own cells and faces, ρ c_p of
    /// the levels n + 1 and n, and the heat capacity flux Ċ_f.
    fn two_fluid_heat(&self, dev: &mut dyn FlowDevice) -> Result<Option<TwoFluidHeat>> {
        let Some(e) = self.fields.iter().find_map(|f| f.energy.as_deref()) else {
            return Ok(None);
        };
        let (Some(before), Some(_)) = (&e.capacity_before, &e.mixture) else {
            return Ok(None);
        };
        Ok(Some(TwoFluidHeat {
            now: (0..before.len())
                .map(|c| e.cell_rho(c) * e.cp_cell[c])
                .collect(),
            before: before.clone(),
            flux: dev.download(e.cflux)?,
        }))
    }

    /// The free surface above a melting phase (step 41, C3).
    pub(crate) fn set_melt_free(&mut self, w: crate::melting::Free) {
        for f in &mut self.fields {
            if let Some(ml) = f.energy.as_deref_mut().and_then(|e| e.melt.as_deref_mut()) {
                ml.set_free(w);
                return;
            }
        }
    }

    /// The heat the phase change takes from the fluid at the temperature
    /// `t` (W, negative for evaporation), Σ (Q + G T_sat − G T), if set.
    /// The volume terms of the energy equation summed per region (the
    /// index of [`Scalars::energy_regions`]): q''' V, thermal radiation,
    /// the latent heat of a volume-of-fluid case and the heat of a spray,
    /// each `None` where the case has none (as the totals).
    pub(crate) fn energy_volume_by_region(
        &self,
        t: &[f64],
        n: usize,
        formation: Option<&[f64]>,
    ) -> RegionVolume {
        let mut out = RegionVolume {
            source: vec![0.0; n],
            ..Default::default()
        };
        let Some(e) = self.fields.iter().find_map(|f| f.energy.as_deref()) else {
            return out;
        };
        let reg = |c: usize| e.mat_cell.get(c).copied().unwrap_or(0) as usize;
        let mut src: Vec<Vec<f64>> = vec![Vec::new(); n];
        for (c, (h, v)) in e.heat.iter().zip(&e.volume).enumerate() {
            src[reg(c)].push(h * v);
        }
        if let Some(fc) = formation.filter(|f| f.len() == e.reaction_cell.len()) {
            // the standard heat of reaction of a mixture in place of the
            // energy rows' −Σ h_i(T) ω_i
            for (c, (q, v)) in e.reaction_cell.iter().zip(&e.volume).enumerate() {
                src[reg(c)].push(fc[c] - q * v);
            }
        }
        out.source = src.iter().map(|s| s.iter().exact_sum()).collect();
        if !e.reaction_cell.is_empty() {
            let mut r: Vec<Vec<f64>> = vec![Vec::new(); n];
            for (c, (q, v)) in e.reaction_cell.iter().zip(&e.volume).enumerate() {
                r[reg(c)].push(formation.map_or(q * v, |f| f[c]));
            }
            out.reaction = Some(r.iter().map(|s| s.iter().exact_sum()).collect());
        }
        let rows = |r: &[(u32, f64, f64)]| {
            let mut s: Vec<Vec<f64>> = vec![Vec::new(); n];
            for &(c, q, g) in r {
                s[reg(c as usize)].push(q - g * t[c as usize]);
            }
            s.iter().map(|x| x.iter().exact_sum()).collect::<Vec<f64>>()
        };
        out.radiation = e.radiation_heat.as_ref().map(|r| rows(&r.0));
        out.phase_change = e.phase_heat.as_ref().map(|r| {
            let mut v = rows(r);
            if let Some(carry) = e.phase_carry.as_ref() {
                let mut s: Vec<Vec<f64>> = vec![Vec::new(); n];
                for &(c, m) in carry {
                    let c = c as usize;
                    s[reg(c)].push(-m * e.h[reg(c)].at(t[c]));
                }
                for (a, b) in v.iter_mut().zip(&s) {
                    *a += b.iter().exact_sum();
                }
            }
            v
        });
        if let Some(sr) = e.spray_heat.as_ref() {
            let mut s: Vec<Vec<f64>> = vec![Vec::new(); n];
            for &(c, q, g) in sr {
                s[reg(c as usize)].push(q - g * t[c as usize]);
            }
            if let Some(sp) = &self.spray_species {
                for &(c, _, _, sc, _) in &sp.rows {
                    let c = c as usize;
                    let h = &e.h[reg(c)];
                    s[reg(c)].push(h.at(t[c]) * sc);
                }
            }
            out.spray = Some(s.iter().map(|x| x.iter().exact_sum()).collect());
        }
        out
    }

    /// The latent heat of a volume-of-fluid case at the current temperature
    /// over the cells of all ranks (W): the whole and per region (the
    /// index of [`Scalars::energy_regions`]). Collective.
    fn energy_phase_on(
        &self,
        dev: &mut dyn FlowDevice,
        comm: &foehncraft_mesh::decompose::SharedComm,
    ) -> Result<Option<(f64, Vec<f64>)>> {
        let Some((e, phi)) = self
            .fields
            .iter()
            .find_map(|f| f.energy.as_deref().map(|e| (e, f.phi)))
        else {
            return Ok(None);
        };
        let Some(rows) = e.phase_heat.as_ref() else {
            return Ok(None);
        };
        let t = dev.download(phi)?;
        let mut sums = vec![foehncraft_core::exact::ExactSum::default(); e.h.len().max(1)];
        let mut all = foehncraft_core::exact::ExactSum::default();
        for &(c, q, g) in rows {
            let c = c as usize;
            let x = q - g * t[c];
            all.add(x);
            sums[e.mat_cell.get(c).copied().unwrap_or(0) as usize].add(x);
        }
        Ok(Some((comm.sum_exact(&all), comm.sum_exact_many(&sums))))
    }

    pub(crate) fn energy_phase_total(&self, t: &[f64]) -> Option<f64> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let rows = e.phase_heat.as_ref()?;
        let carry = e.phase_carry.iter().flatten().map(|&(c, m)| {
            let c = c as usize;
            let r = e.mat_cell.get(c).copied().unwrap_or(0) as usize;
            -m * e.h[r].at(t[c])
        });
        Some(
            rows.iter()
                .map(|&(c, q, g)| q - g * t[c as usize])
                .chain(carry)
                .exact_sum(),
        )
    }

    /// Sets the reaction sources of a reacting flow (SF2b): per transported
    /// species of the mixture (in the order of [`crate::species::Link`])
    /// the source dY/dt per cell (1/s), and the heat release per cell
    /// (W/m³) of the energy equation. Both stay until the next call.
    pub(crate) fn set_reaction(
        &mut self,
        dev: &mut dyn FlowDevice,
        species: Vec<Vec<f64>>,
        heat: Vec<f64>,
    ) -> Result<()> {
        self.set_reaction_with(dev, species, None, heat)
    }

    /// [`set_reaction`](Self::set_reaction) with the implicit parts
    /// S_p ≤ 0 (1/s) per transported species (SF3): the source of species
    /// i is S_u,i + S_p,i Y_i, the slope on the diagonal of its rows.
    pub(crate) fn set_reaction_with(
        &mut self,
        dev: &mut dyn FlowDevice,
        species: Vec<Vec<f64>>,
        implicit: Option<Vec<Vec<f64>>>,
        heat: Vec<f64>,
    ) -> Result<()> {
        let nc = self.nc;
        let (mut species, mut heat) = (species, heat);
        if let Some((ys, q)) = &self.phase_reaction {
            for (r, s) in species.iter_mut().zip(ys) {
                r.iter_mut().zip(s).for_each(|(r, s)| *r += s);
            }
            heat.iter_mut().zip(q).for_each(|(h, q)| *h += q);
        }
        let idx: Vec<usize> = self
            .species
            .as_deref()
            .map(|s| s.fields.clone())
            .unwrap_or_default();
        anyhow::ensure!(
            idx.len() == species.len(),
            "reaction sources for {} species, the mixture has {}",
            species.len(),
            idx.len()
        );
        for (&i, r) in idx.iter().zip(species) {
            let f = &mut self.fields[i];
            let su = match f.su {
                Some(b) => b,
                None => {
                    let b = dev.alloc(nc)?;
                    f.su = Some(b);
                    b
                }
            };
            if f.source_cells.len() == r.len() {
                let v: Vec<f64> = f.source_cells.iter().zip(&r).map(|(a, b)| a + b).collect();
                dev.upload(su, &v)?;
            } else {
                dev.upload(su, &r)?;
            }
            f.reaction = Some(r);
        }
        match implicit {
            Some(sp) => {
                anyhow::ensure!(sp.len() == idx.len(), "implicit reaction sources");
                for (&i, p) in idx.iter().zip(sp) {
                    let f = &mut self.fields[i];
                    let b = match &f.reaction_sp {
                        Some((b, _)) => *b,
                        None => dev.alloc(nc)?,
                    };
                    dev.upload(b, &p)?;
                    f.reaction_sp = Some((b, p));
                }
            }
            None => {
                // (a run keeps one form; the buffer of a switch is left)
                for &i in &idx {
                    self.fields[i].reaction_sp = None;
                }
            }
        }
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.reaction_heat = Some(heat);
            e.reaction_linear = None;
        }
        Ok(())
    }

    /// The phase change of a fog in a reacting flow (fog track C11): the
    /// sources dY/dt per transported species and cell (1/s) and the heat
    /// (W/m³) that every later call of [`Self::set_reaction_with`] adds to
    /// those of the reactions, until the next call.
    pub(crate) fn set_phase_reaction(&mut self, species: Vec<Vec<f64>>, heat: Vec<f64>) {
        self.phase_reaction = Some((species, heat));
    }

    /// Sets the mass fractions of the transported species per cell (in
    /// the order of [`crate::species::Link`], one vector per species) and
    /// refreshes the mixture (stage H2c: the start fields of a flamelet
    /// table).
    pub(crate) fn set_species_cells(
        &mut self,
        dev: &mut dyn FlowDevice,
        y: &[Vec<f64>],
    ) -> Result<()> {
        let idx: Vec<usize> = self
            .species
            .as_deref()
            .map(|s| s.fields.clone())
            .unwrap_or_default();
        anyhow::ensure!(
            idx.len() == y.len(),
            "mass fractions of {} species, the mixture transports {}",
            y.len(),
            idx.len()
        );
        for (&i, v) in idx.iter().zip(y) {
            anyhow::ensure!(v.len() == self.nc, "mass fractions: one value per cell");
            dev.upload(self.fields[i].phi, v)?;
        }
        refresh_species(dev, self.species.as_deref_mut(), &mut self.fields)
    }

    /// Marks the passive scalars `names` as set by a flamelet table (stage
    /// H2c): their face diffusivities stay those the table gives.
    pub(crate) fn set_conservative(&mut self, names: Vec<String>) {
        self.conservative = names;
    }

    /// Solves the species rows of a steady run without under-relaxation
    /// (stage H2c: species held at a flamelet table by a stiff source).
    pub(crate) fn set_unrelaxed_species(&mut self, on: bool) {
        self.unrelaxed_species = on;
    }

    /// Solves the species of a steady run before its energy equation, as a
    /// transient run does (stage H3). The heat release of steady
    /// finite-rate chemistry is linear in the species, q = A + Σ B_j Y_j,
    /// taken with the fractions of the energy refresh: solved after the
    /// species, they are those the implicit rows of this iteration convert
    /// to. With the energy first they were the fractions of the renewal
    /// itself, and the heat that of the renewal state: larger by
    /// (a_P + ρ V κ)/a_P than the conversion of the rows while the iterate
    /// moves. With the fast fine structures of hydrogen (κ near 10⁵ 1/s)
    /// a steady EDC jet flame ran 300 K above its adiabatic temperature and
    /// released four times the heat of its fuel before settling.
    pub(crate) fn set_species_before_energy(&mut self, on: bool) {
        self.species_before_energy = on;
    }

    /// The cell values of the transported scalar `name` (stage H2c).
    pub(crate) fn field_cells(&self, dev: &mut dyn FlowDevice, name: &str) -> Result<Vec<f64>> {
        let f = self
            .fields
            .iter()
            .find(|f| f.name == name)
            .with_context(|| format!("no transported scalar `{name}`"))?;
        dev.download(f.phi)
    }

    /// The device buffer of the cell values of the transported scalar
    /// `name`.
    pub(crate) fn field_buffer(&self, name: &str) -> Result<Buf> {
        (self.fields.iter().find(|f| f.name == name).map(|f| f.phi))
            .with_context(|| format!("no transported scalar `{name}`"))
    }

    /// Sets the cell values of the transported scalar `name` (stage H2c:
    /// the start progress variable of a flamelet table).
    pub(crate) fn set_field_cells(
        &mut self,
        dev: &mut dyn FlowDevice,
        name: &str,
        v: &[f64],
    ) -> Result<()> {
        let f = self
            .fields
            .iter()
            .find(|f| f.name == name)
            .with_context(|| format!("no transported scalar `{name}`"))?;
        anyhow::ensure!(v.len() == self.nc, "`{name}`: one value per cell");
        dev.upload(f.phi, v)
    }

    /// Sets the molecular face diffusivity ρΓ (kg/(m s), one value per
    /// face) of the transported scalar `name` (stage H2c: the diffusivity
    /// of a flamelet table); the turbulent part is added to it in each
    /// solve as to the diffusivity of the case.
    pub(crate) fn set_field_gamma(
        &mut self,
        dev: &mut dyn FlowDevice,
        name: &str,
        g: &[f64],
    ) -> Result<()> {
        let f = self
            .fields
            .iter()
            .find(|f| f.name == name)
            .with_context(|| format!("no transported scalar `{name}`"))?;
        dev.upload(f.turb.gamma0, g)?;
        dev.upload(f.gamma, g)?;
        // (what the light energy refresh kept in gamma0 is gone, GPU G2)
        if let Some(e) = self
            .fields
            .iter_mut()
            .find(|f| f.name == name)
            .and_then(|f| f.energy.as_deref_mut())
        {
            e.kept.gamma0.clear();
        }
        Ok(())
    }

    /// The source of the step of one transported scalar by its name (per
    /// m³ and s of ρφ; the fog moments, C2), added to its own source like
    /// a reaction of the species; `implicit` S_p ≤ 0 (1/s) puts a sink on
    /// the diagonal (the source S_u + S_p φ), so that the sink falls with
    /// what the flow leaves in the cell and cannot drive φ below zero.
    pub(crate) fn set_field_reaction(
        &mut self,
        dev: &mut dyn FlowDevice,
        name: &str,
        r: Vec<f64>,
        implicit: Option<Vec<f64>>,
    ) -> Result<()> {
        let nc = self.nc;
        let f = self
            .fields
            .iter_mut()
            .find(|f| f.name == name)
            .with_context(|| format!("no transported scalar `{name}`"))?;
        anyhow::ensure!(
            r.len() == nc,
            "source of `{name}`: {} cells, the mesh has {nc}",
            r.len()
        );
        let su = match f.su {
            Some(b) => b,
            None => {
                let b = dev.alloc(nc)?;
                f.su = Some(b);
                b
            }
        };
        if f.source_cells.len() == r.len() {
            let v: Vec<f64> = f.source_cells.iter().zip(&r).map(|(a, b)| a + b).collect();
            dev.upload(su, &v)?;
        } else {
            dev.upload(su, &r)?;
        }
        f.reaction = Some(r);
        match implicit {
            Some(p) => {
                anyhow::ensure!(p.len() == nc, "implicit source of `{name}`");
                let b = match &f.reaction_sp {
                    Some((b, _)) => *b,
                    None => dev.alloc(nc)?,
                };
                dev.upload(b, &p)?;
                f.reaction_sp = Some((b, p));
            }
            None => f.reaction_sp = None,
        }
        Ok(())
    }

    /// Makes the heat release of the energy rows linear in the transported
    /// species (SF3, steady): q = A + Σ_j B_j Y_j per cell (W/m³), taken
    /// with the mass fractions of the fields at each refresh of the energy,
    /// so that the energy gets the enthalpy of the conversion the implicit
    /// species rows make (and not that of the state of the renewal).
    pub(crate) fn set_reaction_heat_linear(&mut self, a: Vec<f64>, b: Vec<Vec<f64>>) -> Result<()> {
        let idx: Vec<usize> = self
            .species
            .as_deref()
            .map(|s| s.fields.clone())
            .unwrap_or_default();
        anyhow::ensure!(idx.len() == b.len(), "linear heat release per species");
        let phi: Vec<Buf> = idx.iter().map(|&i| self.fields[i].phi).collect();
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.reaction_linear = Some(ReactionLinear { a, b, phi });
        }
        Ok(())
    }

    /// The reaction sources dY/dt per cell (1/s) of the transported species
    /// of a reacting flow (SF2b), in the order of the mixture, with their
    /// implicit parts S_p (SF3: the source is S_u + S_p Y); `None` before
    /// the first reaction step.
    pub fn species_reaction(&self) -> Option<Vec<SpeciesReaction<'_>>> {
        let sp = self.species.as_deref()?;
        sp.fields
            .iter()
            .map(|&i| {
                let f = &self.fields[i];
                f.reaction
                    .as_deref()
                    .map(|r| (r, f.reaction_sp.as_ref().map(|p| p.1.as_slice())))
            })
            .collect()
    }

    /// The temperature per cell of the energy equation, if there is one.
    pub(crate) fn temperature(&self, dev: &mut dyn FlowDevice) -> Result<Option<Vec<f64>>> {
        match self.fields.iter().find(|f| f.energy.is_some()) {
            Some(f) => Ok(Some(dev.download(f.phi)?)),
            None => Ok(None),
        }
    }

    /// Sets or clears the vapour and mass sources of an evaporating spray in
    /// the species equations (SP4, SP5).
    pub(crate) fn set_spray_species(
        &mut self,
        dev: &mut dyn FlowDevice,
        s: Option<SpraySpecies>,
    ) -> Result<()> {
        if s.is_some() {
            for f in &self.fields {
                if f.energy.is_none() && !self.spray_bufs.contains_key(&f.name) {
                    let a = dev.alloc(self.nc)?;
                    let b = dev.alloc(self.nc)?;
                    self.spray_bufs.insert(f.name.clone(), (a, b));
                }
            }
        }
        self.spray_species = s;
        Ok(())
    }

    /// Sets or clears the liquid the fog hands over to parcels in the step
    /// (fog track C3, D400).
    pub(crate) fn set_fog_sink(
        &mut self,
        dev: &mut dyn FlowDevice,
        s: Option<FogSink>,
    ) -> Result<()> {
        if s.is_some() {
            for f in &self.fields {
                if f.energy.is_none() && !self.spray_bufs.contains_key(&f.name) {
                    let a = dev.alloc(self.nc)?;
                    let b = dev.alloc(self.nc)?;
                    self.spray_bufs.insert(f.name.clone(), (a, b));
                }
            }
        }
        self.fog_sink = s;
        Ok(())
    }

    /// Sets or clears the mass the volume sources put in, for the species
    /// and scalar rows (step 35, BFB-4a).
    pub(crate) fn set_volume_species(
        &mut self,
        dev: &mut dyn FlowDevice,
        s: Option<VolumeSpecies>,
    ) -> Result<()> {
        if s.is_some() {
            for f in &self.fields {
                if f.energy.is_none() && !self.spray_bufs.contains_key(&f.name) {
                    let a = dev.alloc(self.nc)?;
                    let b = dev.alloc(self.nc)?;
                    self.spray_bufs.insert(f.name.clone(), (a, b));
                }
            }
        }
        self.volume_species = s;
        Ok(())
    }

    /// Sets (non-empty) or clears the wall faces of the LES wall model
    /// whose scalar wall flux comes from the exchange point (step 37).
    pub(crate) fn set_les_wall(&mut self, faces: crate::les::WallHeat) {
        self.les_wall = faces;
    }

    /// Sets or clears the rows of the volume sources in the energy
    /// equation (step 35, BFB-4a).
    pub(crate) fn set_energy_volume(
        &mut self,
        dev: &mut dyn FlowDevice,
        rows: Option<VolumeHeat>,
    ) -> Result<()> {
        let nc = self.nc;
        let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) else {
            return Ok(());
        };
        if rows.is_some() && e.robin_sp.is_none() {
            e.robin_sp = Some(dev.alloc(nc)?);
        }
        // keep the rows of the last refresh while the cells stay
        let last = e
            .volume_heat
            .take()
            .filter(|v| rows.as_ref().is_some_and(|r| r.rows.len() == v.rows.len()));
        e.volume_heat = rows.map(|mut r| {
            if let Some(l) = last {
                r.last = l.last;
                r.mixture = l.mixture;
            }
            r
        });
        Ok(())
    }

    /// h(T) of cell `c` as the energy equation counts it: the mixture's
    /// h_s(T, Y) with the current fractions (`mixture`), else the
    /// material's.
    fn cell_enthalpy(&self, e: &EnergyField, mixture: bool, c: usize, t: f64) -> f64 {
        if mixture
            && let Some(sp) = self.species.as_deref()
            && sp.y_cell.len() == sp.res.data.len()
            && sp.y_cell.first().is_some_and(|y| y.len() > c)
        {
            let h: f64 = sp
                .res
                .data
                .iter()
                .zip(&sp.y_cell)
                .map(|(d, y)| y[c] * species_sensible(d, t))
                .sum();
            return match &sp.res.real {
                Some(r) => h + r.departure(&|k| sp.y_cell[k][c], t),
                None => h,
            };
        }
        e.h[e.mat_cell.get(c).copied().unwrap_or(0) as usize].at(t)
    }

    /// The enthalpy that the mass of a volume source brings, per kg: the
    /// mixture's h_s(T_s, Y_s) (`mixture`) or the material's h(T_s) of cell
    /// `c`; with its chemical enthalpy Σ Y_i h°_f,i (J/kg) with species.
    fn carried_enthalpy(
        &self,
        e: &EnergyField,
        mixture: bool,
        c: usize,
        src: &crate::sources::Carried,
    ) -> (f64, Option<f64>) {
        let Some(ts) = src.temperature else {
            return (0.0, None);
        };
        let data = self.species.as_deref().map(|sp| &sp.res.data);
        let formation = data.filter(|d| d.len() == src.y.len()).map(|d| {
            d.iter()
                .zip(&src.y)
                .map(|(d, y)| y * species_sensible_zero(d))
                .sum()
        });
        match data.filter(|d| mixture && d.len() == src.y.len()) {
            Some(d) => (
                d.iter()
                    .zip(&src.y)
                    .map(|(d, y)| y * species_sensible(d, ts))
                    .sum(),
                formation,
            ),
            None => (
                e.h[e.mat_cell.get(c).copied().unwrap_or(0) as usize].at(ts),
                formation,
            ),
        }
    }

    /// The heat the volume sources give the gas at the temperature `t`
    /// (W), as the ledger of the energy equation sees it: the rows of the
    /// last refresh, Σ (Q + G T* − G T), and the enthalpy the mass takes in
    /// the non-conservative form, Σ S_m h(T_P), so that together they are
    /// the enthalpy the mass brings (out: takes) and the heat; `None`
    /// without them.
    pub(crate) fn energy_volume_total(&self, t: &[f64]) -> Option<f64> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let vh = e.volume_heat.as_ref()?;
        let mut v: Vec<f64> = vh
            .last
            .iter()
            .map(|&(c, q, g)| q - g * t[c as usize])
            .collect();
        for r in vh.rows.iter().filter(|r| r.mass != 0.0) {
            let c = r.cell as usize;
            v.push(r.mass * self.cell_enthalpy(e, vh.mixture, c, t[c]));
        }
        Some(v.iter().exact_sum())
    }

    /// Per volume source at the current temperature: the sensible enthalpy
    /// its mass brings or takes (W), the chemical enthalpy it brings (W,
    /// with species) and its heat (W, power and exchange); `None` without
    /// the energy equation or volume sources.
    #[allow(clippy::type_complexity)]
    pub(crate) fn volume_source_heat(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Option<Vec<(f64, Option<f64>, f64)>>> {
        let Some(e) = self.fields.iter().find_map(|f| f.energy.as_deref()) else {
            return Ok(None);
        };
        let Some(vh) = e.volume_heat.as_ref() else {
            return Ok(None);
        };
        let t = self.energy_temperature(dev)?;
        let n = vh.carried.len();
        let mut h = vec![Vec::new(); n];
        let mut f: Vec<Option<Vec<f64>>> = vec![None; n];
        let mut q = vec![Vec::new(); n];
        for r in &vh.rows {
            let k = r.source as usize;
            let c = r.cell as usize;
            let src = &vh.carried[k];
            if r.mass > 0.0 {
                let (hs, hf) = self.carried_enthalpy(e, vh.mixture, c, src);
                h[k].push(r.mass * hs);
                if let Some(hf) = hf {
                    f[k].get_or_insert_with(Vec::new).push(r.mass * hf);
                }
            } else if r.mass < 0.0 {
                h[k].push(r.mass * self.cell_enthalpy(e, vh.mixture, c, t[c]));
            }
            q[k].push(r.power + r.conductance * (src.ambient - t[c]));
        }
        Ok(Some(
            (0..n)
                .map(|k| {
                    (
                        h[k].iter().exact_sum(),
                        f[k].as_ref().map(|v| v.iter().exact_sum()),
                        q[k].iter().exact_sum(),
                    )
                })
                .collect(),
        ))
    }

    /// The enthalpy (W, ≤ 0) the liquid the fog hands over to parcels takes
    /// out of the gas at the temperature `t`, Σ −m h_s,l(T) in cell order,
    /// as the ledger of the energy equation (in h_s) sees it; `None`
    /// without a handover or when the energy equation is not in the
    /// mixture's h-form.
    pub(crate) fn energy_fog_total(&self, t: &[f64]) -> Option<f64> {
        self.fog_enthalpy(t, |s| &s.rows)
    }

    /// As [`energy_fog_total`](Self::energy_fog_total) for the liquid that
    /// deposits on the walls (C8, D513).
    pub(crate) fn energy_fog_deposition(&self, t: &[f64]) -> Option<f64> {
        self.fog_enthalpy(t, |s| &s.deposit)
    }

    /// Σ −m h_s,l(T) of the fog liquid that leaves by the rows `of`.
    fn fog_enthalpy(&self, t: &[f64], of: fn(&FogSink) -> &[(u32, f64)]) -> Option<f64> {
        let fs = self.fog_sink.as_ref()?;
        let sp = self.species.as_deref()?;
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        if !e.mix_on || e.phase_heat.is_some() {
            return None;
        }
        let k = sp
            .fields
            .iter()
            .position(|&i| self.fields[i].name == fs.field)?;
        let l = sp.res.data.get(k).copied()?;
        Some(
            of(fs)
                .iter()
                .map(|&(c, m)| -m * species_sensible(&l, t[c as usize]))
                .exact_sum(),
        )
    }

    /// The liquid the fog hands over in the step, if set (C3, D400).
    pub(crate) fn fog_sink(&self) -> Option<&FogSink> {
        self.fog_sink.as_ref()
    }

    /// The heat the spray gives the gas at the temperature `t` (W),
    /// Σ (Q + G T* − G T) in cell order, if a spray is set.
    ///
    /// With an evaporating spray (SP5) the enthalpy the added mass carries
    /// in the non-conservative form, Σ h(T_P) S_c, joins: what the boundary
    /// enthalpy flows of the balance see leave with it.
    pub(crate) fn energy_spray_total(&self, t: &[f64]) -> Option<f64> {
        if self
            .spray_species
            .as_ref()
            .is_some_and(|s| s.origin == VapourOrigin::BedMoisture)
        {
            return None;
        }
        self.energy_vapour_rows_total(t)
    }

    /// The heat of the moist matrices ([`crate::moisture`]) at the gas
    /// temperature `t` (W): what the vapour brings the gas (its rows and
    /// the enthalpy of the added mass, as [`Scalars::energy_spray_total`])
    /// plus the latent heat into the matrices; `None` without them.
    pub(crate) fn energy_moisture_total(&self, t: &[f64]) -> Option<f64> {
        if !self
            .spray_species
            .as_ref()
            .is_some_and(|s| s.origin == VapourOrigin::BedMoisture)
        {
            return None;
        }
        let gas = self.energy_vapour_rows_total(t)?;
        let latent = self
            .porous_matrix()
            .and_then(|pm| pm.latent_total())
            .unwrap_or(0.0);
        Some([gas, latent].iter().exact_sum())
    }

    /// As [`Scalars::energy_spray_total`] with the gas temperature of the
    /// cells of the rows alone, gathered from the device (GPU plan G8).
    pub(crate) fn energy_spray_total_on(&self, dev: &mut dyn FlowDevice) -> Result<Option<f64>> {
        if self
            .spray_species
            .as_ref()
            .is_some_and(|s| s.origin == VapourOrigin::BedMoisture)
        {
            return Ok(None);
        }
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(None);
        };
        let Some(rows) = f.energy.as_deref().and_then(|e| e.spray_heat.as_ref()) else {
            return Ok(None);
        };
        let mut cells: Vec<u32> = rows
            .iter()
            .map(|r| r.0)
            .chain(
                self.spray_species
                    .iter()
                    .flat_map(|s| s.rows.iter().map(|r| r.0)),
            )
            .collect();
        cells.sort_unstable();
        cells.dedup();
        let t = dev.gather_many(&[f.phi], &cells)?.pop().unwrap_or_default();
        Ok(self.energy_vapour_rows_total_by(&|c| {
            cells.binary_search(&(c as u32)).map_or(f64::NAN, |j| t[j])
        }))
    }

    fn energy_vapour_rows_total(&self, t: &[f64]) -> Option<f64> {
        self.energy_vapour_rows_total_by(&|c| t[c])
    }

    /// The total of the rows with the gas temperature `t` of a cell.
    fn energy_vapour_rows_total_by(&self, t: &dyn Fn(usize) -> f64) -> Option<f64> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let rows = e.spray_heat.as_ref()?;
        let mut v: Vec<f64> = rows
            .iter()
            .map(|&(c, q, g)| q - g * t(c as usize))
            .collect();
        if let Some(sp) = &self.spray_species {
            // the enthalpy the added mass carries: with the mixture's
            // h-form correction the sensible enthalpy of the vapour (the
            // boundaries and the storage of the ledger are in h_s(T, Y)),
            // else that of the material
            let vap = self.spray_vapour_species();
            for &(c, _, _, sc, _) in &sp.rows {
                let c = c as usize;
                let hv = match &vap {
                    Some(d) => species_sensible(d, t(c)),
                    None => e.h[e.mat_cell.get(c).copied().unwrap_or(0) as usize].at(t(c)),
                };
                v.push(hv * sc);
            }
        }
        Some(v.iter().exact_sum())
    }

    /// The cell values of the scalar field `name`, if the case has it.
    pub(crate) fn field_values(
        &self,
        dev: &mut dyn FlowDevice,
        name: &str,
    ) -> Result<Option<Vec<f64>>> {
        match self.fields.iter().find(|f| f.name == name) {
            Some(f) => Ok(Some(dev.download(f.phi)?)),
            None => Ok(None),
        }
    }

    /// The species sources of an evaporating spray, if set (SP5).
    pub(crate) fn spray_species(&self) -> Option<&SpraySpecies> {
        self.spray_species.as_ref()
    }

    /// The device buffer of the cell values of the scalar field `name`, if
    /// the case has it (for values at a few cells, GPU plan G8).
    pub(crate) fn field_phi(&self, name: &str) -> Option<Buf> {
        self.fields.iter().find(|f| f.name == name).map(|f| f.phi)
    }

    /// As [`Scalars::energy_gas`] at the cells `cells` alone, in their
    /// order: the temperature gathered from the device, c_p and the
    /// conductivity of the material of each cell (GPU plan G8).
    pub(crate) fn energy_gas_at(
        &self,
        dev: &mut dyn FlowDevice,
        cells: &[u32],
    ) -> Result<Option<CellGas>> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(None);
        };
        let Some(e) = f.energy.as_deref() else {
            return Ok(None);
        };
        let t = dev.gather_many(&[f.phi], cells)?.pop().unwrap_or_default();
        let mut cp = Vec::with_capacity(t.len());
        let mut k = Vec::with_capacity(t.len());
        for (&c, &tc) in cells.iter().zip(&t) {
            let mat = &e.mats[e.mat_cell[c as usize] as usize];
            let tm = if e.dependent { tc } else { mat.t_ref };
            let kt = mat.tensor(tm);
            cp.push(mat.cp.at(tm));
            k.push((kt[0][0] + kt[1][1] + kt[2][2]) / 3.0);
        }
        Ok(Some((t, cp, k)))
    }

    /// The gas as the parcels see it for the heat exchange (SP2b): per
    /// cell the temperature, c_p and the conductivity of the material at
    /// that temperature (no turbulent part).
    pub(crate) fn energy_gas(&self, dev: &mut dyn FlowDevice) -> Result<Option<CellGas>> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok(None);
        };
        let Some(e) = f.energy.as_deref() else {
            return Ok(None);
        };
        let t = dev.download(f.phi)?;
        let mut cp = Vec::with_capacity(t.len());
        let mut k = Vec::with_capacity(t.len());
        for (c, &tc) in t.iter().enumerate() {
            let mat = &e.mats[e.mat_cell[c] as usize];
            let tm = if e.dependent { tc } else { mat.t_ref };
            let kt = mat.tensor(tm);
            cp.push(mat.cp.at(tm));
            k.push((kt[0][0] + kt[1][1] + kt[2][2]) / 3.0);
        }
        Ok(Some((t, cp, k)))
    }

    /// The buffer of the temperature of the energy equation and, when
    /// the gas properties do not follow the temperature, c_p and the mean
    /// conductivity per cell as [`energy_gas`](Self::energy_gas) gives
    /// them (GPU plan G8): what a parcel pass on the device reads, without
    /// a copy of the temperature. `None` without an energy equation or
    /// with properties of the temperature.
    pub(crate) fn energy_gas_at_rest(&self) -> Option<(Buf, Vec<f64>, Vec<f64>)> {
        let f = self.fields.iter().find(|f| f.energy.is_some())?;
        let e = f.energy.as_deref()?;
        if e.dependent {
            return None;
        }
        let (mut cp, mut k) = (
            Vec::with_capacity(e.mat_cell.len()),
            Vec::with_capacity(e.mat_cell.len()),
        );
        for &m in e.mat_cell.iter() {
            let mat = &e.mats[m as usize];
            let kt = mat.tensor(mat.t_ref);
            cp.push(mat.cp.at(mat.t_ref));
            k.push((kt[0][0] + kt[1][1] + kt[2][2]) / 3.0);
        }
        Some((f.phi, cp, k))
    }

    /// Sets or clears the heat added to cells (W per cell, D204).
    pub(crate) fn set_energy_extra_heat(&mut self, x: Option<Vec<f64>>) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.extra_heat = x;
        }
    }

    /// The temperature of the energy equation and its old time levels
    /// (φ, φⁿ, φⁿ⁻¹; the levels are φ without a time step).
    pub fn energy_levels(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
        let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) else {
            return Ok((Vec::new(), Vec::new(), Vec::new()));
        };
        let t = dev.download(f.phi)?;
        Ok(match f.old {
            Some((o1, o2, _)) => (t, dev.download(o1)?, dev.download(o2)?),
            None => (t.clone(), t.clone(), t),
        })
    }

    /// Sets the temperature and its old time levels (D204).
    pub fn set_energy_levels3(
        &mut self,
        dev: &mut dyn FlowDevice,
        t: &[f64],
        o1: &[f64],
        o2: &[f64],
    ) -> Result<()> {
        if let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) {
            dev.upload(f.phi, t)?;
            if let Some((b1, b2, _)) = f.old {
                dev.upload(b1, o1)?;
                dev.upload(b2, o2)?;
            }
        }
        Ok(())
    }

    /// Sets the convection condition h (T_amb − T_b) of single boundary
    /// faces of the energy equation, `(boundary face, h, T_amb)`: the water
    /// side of walls coupled to a circuit (SF7c). It acts from the next
    /// energy solve, implicit in the matrix like any convection condition.
    pub fn set_energy_convection(&mut self, faces: &[(usize, f64, f64)]) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            for &(fb, h, t) in faces {
                e.conds[fb] = ECond::Convection(Value::Number(h), Value::Number(t));
            }
        }
    }

    /// The number of interface faces (slots) of the energy equation.
    pub fn energy_interface_slots(&self) -> usize {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .and_then(|e| e.cond.as_ref())
            .map_or(0, |c| c.faces.len())
    }

    /// Sets (`Some`, per interface slot) or clears the Robin conditions of
    /// the solid phase of the cycle loop (D204).
    pub(crate) fn set_energy_robin(
        &mut self,
        dev: &mut dyn FlowDevice,
        robin: Option<Vec<Option<crate::conduction::RobinFace>>>,
    ) -> Result<()> {
        let nc = self.nc;
        let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) else {
            return Ok(());
        };
        if robin.is_some() && e.robin_sp.is_none() {
            e.robin_sp = Some(dev.alloc(nc)?);
        }
        if let Some(cd) = e.cond.as_mut() {
            cd.robin = robin;
        }
        Ok(())
    }

    /// Sets the temperature and its old time levels (φ, φⁿ, φⁿ⁻¹) of the
    /// energy equation, so that the next time step stores nothing in the
    /// cells whose value did not change since (D204: the solids updated
    /// between two fluid phases).
    pub fn set_energy_levels(&mut self, dev: &mut dyn FlowDevice, t: &[f64]) -> Result<()> {
        if let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) {
            dev.upload(f.phi, t)?;
            if let Some((o1, o2, _)) = f.old {
                dev.upload(o1, t)?;
                dev.upload(o2, t)?;
            }
        }
        Ok(())
    }

    /// The held cells of the energy equation (D204) and, per held set, the
    /// heat into them through the interface faces from the cells that are
    /// solved (W, the faces without a Robin condition), their heat sources
    /// (W) and the heat into the solids through the Robin conditions (W).
    fn energy_held(&self) -> Option<(&[bool], f64, f64, f64)> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        let held = e.held.as_deref()?;
        let mut iface = 0.0;
        let mut robin = 0.0;
        if let Some(cd) = e.cond.as_ref() {
            for (i, fa) in cd.faces.iter().enumerate() {
                let rb = cd.robin.as_ref().and_then(|r| r[i]);
                // heat[i]: from the owner to the neighbour
                if let Some(r) = rb {
                    robin += if r.solid_owner {
                        -cd.heat[i]
                    } else {
                        cd.heat[i]
                    };
                    continue;
                }
                match (held[fa.o as usize], held[fa.n as usize]) {
                    (false, true) => iface += cd.heat[i],
                    (true, false) => iface -= cd.heat[i],
                    _ => {}
                }
            }
        }
        let src: f64 = held
            .iter()
            .zip(&e.heat)
            .zip(&e.volume)
            .filter(|((h, _), _)| **h)
            .map(|((_, q), v)| q * v)
            .exact_sum();
        Some((held, iface, src, robin))
    }

    /// Per material of the energy equation (as [`Scalars::energy_regions`]):
    /// true for a fluid (D194: one material per fluid of the case).
    pub fn energy_fluid_flags(&self) -> Vec<bool> {
        self.fields
            .iter()
            .find_map(|f| {
                f.energy
                    .as_deref()
                    .map(|e| e.mats.iter().map(|m| m.fluid).collect())
            })
            .unwrap_or_default()
    }

    /// The material (region index) of every cell of the energy equation.
    pub fn energy_cell_regions(&self) -> Vec<u32> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref().map(|e| e.mat_cell.clone()))
            .unwrap_or_default()
    }

    /// The temperature of the energy equation per cell.
    pub fn energy_temperature(&self, dev: &mut dyn FlowDevice) -> Result<Vec<f64>> {
        match self.fields.iter().find(|f| f.energy.is_some()) {
            Some(f) => dev.download(f.phi),
            None => Ok(Vec::new()),
        }
    }

    /// Sets the temperature of the energy equation per cell (restores the
    /// state after a measurement of the conductances, D213).
    pub fn set_energy_temperature(&mut self, dev: &mut dyn FlowDevice, t: &[f64]) -> Result<()> {
        if let Some(f) = self.fields.iter().find(|f| f.energy.is_some()) {
            dev.upload(f.phi, t)?;
        }
        Ok(())
    }

    /// Holds the temperatures of the cells with `Some(T)` in the following
    /// energy solves (fixed rows), or releases all with `None` (D213).
    pub fn set_energy_frozen(
        &mut self,
        dev: &mut dyn FlowDevice,
        fixed: Option<&[Option<f64>]>,
    ) -> Result<()> {
        let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) else {
            return Ok(());
        };
        e.held = fixed.map(|v| v.iter().map(Option::is_some).collect());
        match fixed {
            None => e.frozen = None,
            Some(v) => {
                let mask: Vec<f64> = v.iter().map(|x| f64::from(u8::from(x.is_some()))).collect();
                let val: Vec<f64> = v.iter().map(|x| x.unwrap_or(0.0)).collect();
                let (bm, bv) = match e.frozen {
                    Some(b) => b,
                    None => (dev.alloc(mask.len())?, dev.alloc(mask.len())?),
                };
                dev.upload(bm, &mask)?;
                dev.upload(bv, &val)?;
                e.frozen = Some((bm, bv));
            }
        }
        Ok(())
    }

    /// The conductance (W/K) from each region of the energy equation to
    /// the outside through its boundaries with a fixed temperature or a
    /// convection condition, at time `t`: Σ A k/d_n, and Σ A h k/d_n/(h +
    /// k/d_n) at convection faces, with the face conductivity of the last
    /// refresh; `areas` are the areas of the boundary faces (D213).
    pub fn energy_outer_conductance(&self, areas: &[f64], t: f64) -> Vec<f64> {
        let Some(e) = self.fields.iter().find_map(|f| f.energy.as_deref()) else {
            return Vec::new();
        };
        let ni = e.neighbour.len();
        let mut g = vec![0.0; e.regions.len()];
        for (fb, c) in e.conds.iter().enumerate() {
            let m = e.mat_cell[e.owner[ni + fb] as usize] as usize;
            let kd = e.k_face[ni + fb] / e.dn[fb];
            let a = areas[fb];
            match c {
                ECond::Temperature(_) => g[m] += a * kd,
                ECond::Convection(h, _) => {
                    let h = h.at(self.xf[fb], t);
                    g[m] += a * h * kd / (h + kd);
                }
                _ => {}
            }
        }
        g
    }

    /// The temperatures Tⁿ and Tⁿ⁻¹ of the energy equation in a time step
    /// (the second is valid from the second step on).
    pub fn energy_old(&self) -> Option<(Buf, Buf)> {
        self.fields
            .iter()
            .find(|f| f.energy.is_some())
            .and_then(|f| f.old)
            .map(|(o1, o2, _)| (o1, o2))
    }

    /// The device buffer of the temperature of the energy equation, if
    /// the scalars have one.
    pub fn energy_phi(&self) -> Option<Buf> {
        self.fields
            .iter()
            .find(|f| f.energy.is_some())
            .map(|f| f.phi)
    }

    /// The laminar viscosity μ(T) per face of the energy equation's last
    /// refresh, when the fluid's viscosity follows the temperature.
    pub fn energy_viscosity(&self) -> Option<&[f64]> {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref().and_then(|e| e.mu_face.as_deref()))
    }

    /// μ at the thin walls between two fluids (stage MF-D): per face of
    /// `faces` the viscosity of the fluid of its owner (`false`) or of its
    /// neighbour (`true`), at the wall temperature of that side; `None`
    /// where the viscosity does not follow the temperature.
    pub(crate) fn energy_wall_viscosity(&self, faces: &[(u32, bool)]) -> Option<Vec<f64>> {
        let e = self.fields.iter().find_map(|f| f.energy.as_deref())?;
        e.mu_face.as_ref()?;
        let cd = e.cond.as_ref()?;
        faces
            .iter()
            .map(|&(f, nb)| {
                let i = *cd.slot.get(f as usize)? as usize;
                let fa = cd.faces.get(i)?;
                let (c, t) = if nb {
                    (fa.n, cd.t_n[i])
                } else {
                    (fa.o, cd.t_o[i])
                };
                let m = &e.mats[e.mat_cell[c as usize] as usize];
                Some(m.mu.as_ref()?.at(if e.dependent { t } else { m.t_ref }))
            })
            .collect()
    }

    /// True when the energy equation gives the flow a viscosity that
    /// follows the temperature (μ(T) of the fluid, refreshed with T): the
    /// flow then depends on the temperature (the frozen flow of D118).
    pub fn energy_viscosity_follows(&self) -> bool {
        self.fields
            .iter()
            .find_map(|f| f.energy.as_deref())
            .is_some_and(|e| e.dependent && e.mats.iter().any(|m| m.mu.is_some()))
    }

    /// The fluid part of every boundary face: the heat balance then sums
    /// what each of the `n` parts carries (`[[output.exchangers]]`).
    pub(crate) fn set_energy_streams(&mut self, part: Vec<u32>, n: usize) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            e.streams = Some((part, n));
        }
    }

    /// See [`Scalars::set_energy_streams`].
    fn energy_streams(&self) -> Option<&(Vec<u32>, usize)> {
        (self.fields.iter()).find_map(|f| f.energy.as_deref()?.streams.as_ref())
    }

    /// The fluid side of the interface faces for the next energy solves
    /// (a turbulent conjugate case, stage 7d5): the faces and distances
    /// once, y* and μ of the fluid view every outer iteration.
    pub fn set_energy_interfaces(&mut self, w: InterfaceWall) {
        if let Some(e) = self.fields.iter_mut().find_map(|f| f.energy.as_deref_mut()) {
            let slot = match e.iface.take() {
                Some((_, slot)) => slot,
                None => {
                    let mut slot = vec![[u32::MAX; 2]; e.owner.len()];
                    for (i, &f) in w.faces.iter().enumerate() {
                        slot[f as usize][usize::from(!w.fluid_owner[i])] = i as u32;
                    }
                    slot
                }
            };
            e.iface = Some((w, slot));
        }
    }

    /// The minimum and maximum of each scalar.
    pub fn extremes(&self, dev: &mut dyn FlowDevice) -> Result<Vec<(f64, f64)>> {
        self.fields.iter().map(|f| dev.min_max(f.phi)).collect()
    }
}

impl Scalars {
    /// Adds the energy equation of `case` (stage 7a1): the field
    /// [`crate::energy::FIELD`] with its thermal conditions, solved with the
    /// settings `[solver.energy]`.
    #[allow(clippy::too_many_arguments)]
    pub fn add_energy(
        &mut self,
        dev: &mut dyn FlowDevice,
        mesh: &Mesh,
        geo: &Geometry,
        disc: &Discretisation,
        case: &crate::case::FlowCase,
        env: &Env,
        transient: bool,
    ) -> Result<()> {
        use crate::energy::Condition;
        let Some(sec) = &case.energy else {
            return Ok(());
        };
        let fluid = crate::energy::fluid(case, env)?;
        let (nc, nf, ni) = (disc.n_cells, disc.n_faces, disc.n_interior);
        let nb = nf - ni;
        let mut area = BTreeMap::new();
        for p in &mesh.boundaries {
            let a: f64 = p.range().map(|f| geo.normal_area(f).1).exact_sum();
            area.insert(p.name.clone(), a);
        }
        let by_name = crate::energy::conditions(case, env, &area)?;
        let mut conds = vec![ECond::Zero; nb];
        let mut points = BTreeMap::new();
        for p in &mesh.boundaries {
            let c = match by_name.get(&p.name) {
                Some(Condition::Temperature(v)) => ECond::Temperature(v.clone()),
                Some(Condition::HeatFlux(v)) => ECond::Flux(v.clone()),
                Some(Condition::Convection(h, t)) => ECond::Convection(h.clone(), t.clone()),
                Some(Condition::ZeroGradient) | None => ECond::Zero,
            };
            let kind = match c {
                ECond::Temperature(_) | ECond::Convection(..) => BoundaryKind::FixedValue,
                _ => BoundaryKind::ZeroGradient,
            };
            points.insert(p.name.clone(), kind);
            for f in p.range() {
                conds[f - ni] = c.clone();
            }
        }
        let mut outflow = Vec::new();
        for p in &mesh.boundaries {
            let Some(bc) = case.boundary.get(&p.name) else {
                continue;
            };
            if crate::energy::side(bc) != crate::energy::Side::Outlet {
                continue;
            }
            let back = crate::energy::backflow_temperature(case, env, &p.name)?;
            for f in p.range() {
                outflow.push((f - ni, back.clone()));
            }
        }
        let dn: Vec<f64> = (ni..nf)
            .map(|f| {
                let (s, _) = geo.normal_area(f);
                let o = mesh.owner[f] as usize;
                (0..3)
                    .map(|d| (geo.face_centroid[f][d] - geo.cell_centroid[o][d]) * s[d])
                    .sum()
            })
            .collect();
        let t_ref = case.fluid.conditions().temperature;
        let k0 = fluid.k.at(t_ref);
        let cp0 = fluid.cp.at(t_ref);
        // the materials: the fluid, the fluid regions with a fluid (or a
        // temperature) of their own (D194), then the solid regions by their
        // zones
        let mut mats = vec![crate::energy::fluid_material(&fluid, "fluid", t_ref)];
        let mut zone_mat = vec![0u32; mesh.zones.len()];
        let mut regions = vec!["fluid".to_string()];
        for (name, r) in &case.regions {
            if r.kind != crate::materials::RegionKind::Fluid
                || !crate::fluids::a_fluid_of_its_own(case, name)
            {
                continue;
            }
            let f = crate::energy::fluid_of(case, env, Some(name))?;
            let label = f.material.clone().unwrap_or_else(|| "fluid".to_string());
            mats.push(crate::energy::fluid_material(
                &f,
                &label,
                r.temperature.unwrap_or(t_ref),
            ));
            regions.push(name.clone());
            for z in &r.zones {
                if let Some(i) = mesh.zones.iter().position(|y| y == z) {
                    zone_mat[i] = (mats.len() - 1) as u32;
                }
            }
        }
        // the porous regions (D271): their gas with ε ρ_g and ε k_g, and the
        // material of their matrix
        let mut porous_specs = Vec::new();
        for (name, r) in &case.regions {
            if r.kind != crate::materials::RegionKind::Porous {
                continue;
            }
            let Some(p) = &r.porous else {
                continue;
            };
            // one temperature (local thermal equilibrium, the wick of a heat
            // pipe): the fluid's row with k_eff and the storage of both
            if let Some(ke) = p.effective_conductivity {
                let eps = p.resolve().map_err(anyhow::Error::msg)?.porosity;
                let f = crate::energy::fluid_of(case, env, Some(name))?;
                let tr = r.temperature.unwrap_or(t_ref);
                let mut m = crate::energy::fluid_material(&f, name, tr);
                let solid = match p.solid.as_deref() {
                    Some(s) => Some(crate::energy::solid_material(
                        case,
                        env,
                        name,
                        s,
                        format!("regions.{name}.porous.solid"),
                    )?),
                    None => None,
                };
                let ks = solid.as_ref().map_or(f64::NAN, |s| s.k.at(tr));
                m.k = crate::materials::Curve::constant(ke.value(eps, f.k.at(tr), ks));
                // the storage ε ρ_f c_f + (1 − ε) ρ_s c_s on the fluid's c_f
                m.rho = eps * m.rho
                    + solid
                        .as_ref()
                        .map_or(0.0, |s| (1.0 - eps) * s.rho * s.cp.at(tr) / f.cp.at(tr));
                mats.push(m);
                regions.push(name.clone());
                let index = (mats.len() - 1) as u32;
                for z in &r.zones {
                    if let Some(i) = mesh.zones.iter().position(|y| y == z) {
                        zone_mat[i] = index;
                    }
                }
                continue;
            }
            let th = p
                .thermal()
                .map_err(|m| anyhow::anyhow!("[regions.{name}.porous] {m}"))?;
            let f = crate::energy::fluid_of(case, env, Some(name))?;
            let mut m = crate::energy::fluid_material(&f, name, r.temperature.unwrap_or(t_ref));
            m.rho *= th.porosity;
            m.k = m.k.scaled(th.porosity);
            mats.push(m);
            regions.push(name.clone());
            let index = (mats.len() - 1) as u32;
            for z in &r.zones {
                if let Some(i) = mesh.zones.iter().position(|y| y == z) {
                    zone_mat[i] = index;
                }
            }
            let solid = crate::energy::solid_material(
                case,
                env,
                name,
                p.solid.as_deref().unwrap_or_default(),
                format!("regions.{name}.porous.solid"),
            )?;
            anyhow::ensure!(
                solid.aniso.is_none(),
                "[regions.{name}.porous] solid `{}`: the matrix material needs one \
                 conductivity (the porous region gives the direction-dependent effective \
                 values)",
                solid.name
            );
            let axes = match r.axes {
                Some(a) => crate::porous::frame(a).map_err(|m| anyhow::anyhow!("{m}"))?,
                None => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            };
            porous_specs.push((
                index,
                crate::porous_energy::RegionSpec {
                    name: name.clone(),
                    solid,
                    dependent: sec.temperature_dependent,
                    thermal: th,
                    k_gas: f.k.clone(),
                    mu_gas: f
                        .mu
                        .clone()
                        .unwrap_or_else(|| crate::materials::Curve::constant(case.mu())),
                    cp_gas: f.cp.clone(),
                    storage: p.storage,
                    axes,
                    cells: Vec::new(),
                },
            ));
        }
        for (name, r) in &case.regions {
            if r.kind != crate::materials::RegionKind::Solid {
                continue;
            }
            let m = crate::energy::solid(case, env, name)?;
            mats.push(m);
            regions.push(name.clone());
            for z in &r.zones {
                if let Some(i) = mesh.zones.iter().position(|y| y == z) {
                    zone_mat[i] = (mats.len() - 1) as u32;
                }
            }
        }
        let mat_cell: Vec<u32> = mesh.cell_zone[..nc]
            .iter()
            .map(|&z| zone_mat[z as usize])
            .collect();
        let es = &case.solver.energy;
        let mlp = if es.limiter == LimiterKind::Mlp {
            // (a temperature that jumps across a periodic pair, the
            // heat-flux mode, keeps the bounds of the cells on its own side)
            let jumps = case
                .boundary_energy
                .values()
                .any(|t| t.periodic == Some(PeriodicMode::HeatFlux));
            let slot = if jumps {
                &mut self.vert_side
            } else {
                &mut self.vert
            };
            if slot.is_none() {
                *slot = Some(dev.vertex_setup(&crate::limiter::vertex_stencil(mesh, !jumps))?);
            }
            let stencil = *slot;
            if es.limiter_epsilon_scaling == EpsilonScaling::Cell && self.eps_cell.is_none() {
                let b = dev.alloc(nc)?;
                let f = crate::limiter::cell_factors(&disc.cell_volume[..nc], dev.comm().as_ref());
                dev.upload(b, &f)?;
                self.eps_cell = Some(b);
            }
            stencil
        } else {
            None
        };
        let mut put = |v: &[f64]| -> Result<Buf> {
            let b = dev.alloc(v.len())?;
            dev.upload(b, v)?;
            Ok(b)
        };
        let lsq = crate::simplec::lsq_with(mesh, geo, &points)?;
        let lsq_b = Buf3 {
            x: put(&lsq.x)?,
            y: put(&lsq.y)?,
            z: put(&lsq.z)?,
        };
        let ini = expr::value(&sec.initial, env, Vars::SPACE, "energy.initial")?;
        let mut phi0: Vec<f64> = (0..nc).map(|c| ini.at(geo.cell_centroid[c], 0.0)).collect();
        // the start temperatures of the regions (D238)
        crate::start::temperature(case, mesh, geo, env, &mut phi0)?;
        // an exact solution with a temperature (the shock tube) as the start
        if case.initial.from_analytic
            && let Some(a) = case.analytic()
        {
            let a = a.at_time(case.time.map_or(0.0, |t| t.start_time));
            for (c, t) in phi0.iter_mut().enumerate() {
                if let Some(v) = a.temperature(geo.cell_centroid[c]) {
                    *t = v;
                }
            }
        }
        if let Some(c) = phi0.iter().position(|t| !(*t > 0.0 && t.is_finite())) {
            return Err(diag::err(
                Diagnostic::new(
                    diag::EXPR_VALUE,
                    format!(
                        "[energy] initial is {} K at the cell centroid {:?}; a temperature must \
                         be > 0 K",
                        phi0[c], geo.cell_centroid[c]
                    ),
                )
                .key("energy.initial"),
            ));
        }
        let phi = put(&phi0)?;
        let porous = if porous_specs.is_empty() {
            None
        } else {
            let mut ts0 = phi0.clone();
            let mut specs = Vec::with_capacity(porous_specs.len());
            for (i, mut sp) in porous_specs {
                sp.cells = (0..nc as u32)
                    .filter(|&c| mat_cell[c as usize] == i)
                    .collect();
                let key = format!("regions.{}.porous.solid_initial", sp.name);
                if let Some(t) = case.regions[&sp.name]
                    .porous
                    .as_ref()
                    .and_then(|p| p.solid_initial.as_ref())
                {
                    let v = expr::value(t, env, Vars::SPACE, &key)?;
                    for &c in &sp.cells {
                        let x = v.at(geo.cell_centroid[c as usize], 0.0);
                        crate::need!(
                            x > 0.0 && x.is_finite(),
                            EXPR_VALUE,
                            "[regions.{}.porous] solid_initial is {x} K at {:?}; a temperature \
                             must be > 0 K",
                            sp.name,
                            geo.cell_centroid[c as usize]
                        );
                        ts0[c as usize] = x;
                    }
                }
                specs.push(sp);
            }
            let names: Vec<String> = specs.iter().map(|s| s.name.clone()).collect();
            let mut pm = crate::porous_energy::Matrix::new(disc, specs, &ts0, transient)?;
            // the contact of the matrices with the solid regions (D274)
            let solid_of: Vec<Option<u32>> = mat_cell
                .iter()
                .map(|&m| (!mats[m as usize].fluid).then_some(m))
                .collect();
            pm.set_contact(disc, &solid_of, mats.clone());
            // the moisture of moist matrices (crate::moisture)
            if let Some((field, models)) = crate::moisture::of(case) {
                let mut x0 = vec![0.0; nc];
                for (rname, _) in &models {
                    let key = format!("regions.{rname}.porous.moisture.initial");
                    let Some(init) = case.regions[rname]
                        .porous
                        .as_ref()
                        .and_then(|p| p.moisture.as_ref())
                        .and_then(|m| m.initial.as_ref())
                    else {
                        continue;
                    };
                    let v = expr::value(init, env, Vars::SPACE, &key)?;
                    let i = mats
                        .iter()
                        .zip(&regions)
                        .position(|(_, r)| r == rname)
                        .map(|i| i as u32);
                    for c in 0..nc {
                        if Some(mat_cell[c]) == i {
                            let x = v.at(geo.cell_centroid[c], 0.0);
                            crate::need!(
                                x >= 0.0 && x.is_finite(),
                                EXPR_VALUE,
                                "[regions.{rname}.porous.moisture] initial is {x} at {:?}; a \
                                 moisture must be ≥ 0",
                                geo.cell_centroid[c]
                            );
                            x0[c] = x;
                        }
                    }
                }
                let per: Vec<Option<crate::moisture::Model>> = names
                    .iter()
                    .map(|n| models.iter().find(|m| &m.0 == n).map(|m| m.1.clone()))
                    .collect();
                pm.set_moisture(
                    per,
                    field,
                    case.fluid.operating_pressure.unwrap_or(101_325.0),
                    &x0,
                );
            }
            Some(Box::new(pm))
        };
        // the start coefficients: the fixed temperatures, zero gradients
        // elsewhere (the first refresh sets them all)
        let (mut a0, mut b0) = (vec![1.0; nb], vec![0.0; nb]);
        for (fb, c) in conds.iter().enumerate() {
            if let ECond::Temperature(v) = c {
                a0[fb] = 0.0;
                b0[fb] = v.at(self.xf[fb], 0.0);
            }
        }
        let bc_a = put(&a0)?;
        let bc_b = put(&b0)?;
        let gamma = put(&vec![k0; nf])?;
        let time = if transient { Vars::T } else { Vars::NONE };
        let src = expr::value(&sec.source, env, Vars::SPACE.with(time), "energy.source")?;
        let source = (src.constant() != Some(0.0)).then_some(src);
        let enthalpy: Vec<crate::energy::Enthalpy> = mats
            .iter()
            .map(|m| m.enthalpy(sec.temperature_dependent))
            .collect();
        // the work of the hydrostatic pressure (fog track C12, D570)
        let hydrostatic = case
            .gravity
            .as_ref()
            .filter(|_| sec.pressure_work == Some(crate::density::PressureWork::Hydrostatic));
        let potential = hydrostatic.map_or_else(Default::default, |g| {
            let phi =
                |x: &[f64; 3]| -(g.vector[0] * x[0] + g.vector[1] * x[1] + g.vector[2] * x[2]);
            (
                geo.cell_centroid[..nc].iter().map(phi).collect(),
                geo.face_centroid[..nf].iter().map(phi).collect(),
            )
        });
        // the liquid fraction of melting materials (step 41, C1)
        let melt = mats.iter().any(|m| m.melting.is_some()).then(|| {
            let mut shape = vec![0.0; nc];
            for f in 0..nf {
                for c in [Some(mesh.owner[f]), mesh.neighbour.get(f).copied()]
                    .into_iter()
                    .flatten()
                {
                    if let Some(x) = shape.get_mut(c as usize) {
                        *x += disc.dgeo[f];
                    }
                }
            }
            let mut melt = crate::melting::Melt::new(
                sec.melting.clone().unwrap_or_default(),
                &phi0,
                &|c| mats[mat_cell[c] as usize].melting.as_ref(),
                &|c| f64::from(u8::from(mats[mat_cell[c] as usize].fluid)),
                shape,
            );
            if melt.wants_front() {
                melt.set_front(crate::melting_front::Geometry::new(disc, &mat_cell));
            }
            melt.casting = sec
                .melting
                .as_ref()
                .and_then(|s| s.casting.clone())
                .map(|s| {
                    let geo = crate::melting_front::Geometry::new(disc, &mat_cell);
                    let centre = (0..nc).map(|c| disc.cell_centroid.get(c)).collect();
                    Box::new(crate::casting::Casting::new(s, geo, centre))
                });
            melt.pool = (sec.melting.as_ref())
                .and_then(|s| s.pool.clone())
                .map(|s| Box::new(crate::melt_pool::Pool::new(s, mesh, geo)));
            melt.strand = (sec.melting.as_ref())
                .and_then(|s| s.strand_velocity)
                .map(|v| {
                    let geo = crate::melting_front::Geometry::new(disc, &mat_cell);
                    Box::new(crate::strand::Strand::new(v, geo))
                });
            if mats
                .iter()
                .any(|m| m.melting.as_ref().is_some_and(|x| x.solute.is_some()))
            {
                let geo = crate::melting_front::Geometry::new(disc, &mat_cell);
                melt.solute = Some(Box::new(crate::segregation::Solute::new(geo, &|c| {
                    mats[mat_cell[c] as usize].melting.as_ref()
                })));
            }
            Box::new(melt)
        });
        let su = if source.is_some()
            || sec.viscous_heating
            || hydrostatic.is_some()
            || !sec.sources.is_empty()
            || enthalpy.iter().any(|h| !h.is_constant())
            || sec.cycle.is_some()
            || crate::density::wanted(case)
            || case.spray.coupling.two_way()
            || case.chemistry.is_some()
            || case.vof.phase_change.is_some()
            || case.vof.phase.iter().any(|p| p.crystallisation.is_some())
            || case.vof.phase.iter().any(|p| p.cure.is_some())
            || case.radiation.is_some()
            // a species mixture: the h-form correction of its h_s(T, Y)
            // (D150 for mixtures) goes through the source, also without
            // any heat source of the case
            || case
                .species
                .as_ref()
                .is_some_and(|s| s.properties == crate::species::PropertyModel::Mixture)
        {
            Some(put(&vec![0.0; nc])?)
        } else {
            None
        };
        let settings = case.solver.energy.clone();
        let eps2 = if settings.limiter == LimiterKind::Venkatakrishnan {
            Some(put(&disc.venkat_eps2(settings.limiter_k))?)
        } else {
            None
        };

        let psi = put(&vec![1.0; nc])?;
        // Pr_t per fluid region (D194, stage MF-C): the value of the face's
        // cell (a face joins cells of one fluid part, or is a wall)
        let prt0 = sec.turbulent_prandtl_model.log_layer(sec.turbulent_prandtl);
        let prt_cell: Option<Vec<f64>> =
            crate::fluids::zone_turbulent_prandtl(case, mesh).map(|z| {
                (0..nc)
                    .map(|c| z[mesh.cell_zone[c] as usize].unwrap_or(prt0))
                    .collect()
            });
        let turb = TurbField {
            gamma0: put(&vec![k0; nf])?,
            fq: put(&vec![0.0; nb])?,
            law: sec.wall_function.law(sec.turbulent_prandtl_model),
            prt_model: sec.turbulent_prandtl_model.code(),
            prt: prt0,
            prt_face: match &prt_cell {
                Some(p) => Some(put(&face_prandtl(mesh, p, prt0))?),
                None => None,
            },
            dn: dn.clone(),
            gamma_turbulent: Vec::new(),
        };
        let cap0: Vec<f64> = mat_cell
            .iter()
            .map(|&m| {
                let m = &mats[m as usize];
                m.rho * m.cp.at(m.t_ref)
            })
            .collect();
        let capacity = put(&cap0)?;
        let old = if transient {
            Some((dev.alloc(nc)?, dev.alloc(nc)?, dev.alloc(nc)?))
        } else {
            None
        };
        // the region interfaces (stage 7d2): contact resistances, thin
        // walls, one-sided gradients
        let cond = if regions.len() > 1 {
            let specs = crate::cht::interface_specs(case, env, mesh, &mat_cell, &regions)?;
            let fixed: Vec<bool> = conds
                .iter()
                .map(|c| matches!(c, ECond::Temperature(_) | ECond::Convection(..)))
                .collect();
            let (res, of_face) = specs;
            Some(crate::conduction::Conduction::new(
                mesh,
                geo,
                disc,
                &mat_cell,
                &regions,
                &|f| of_face.get(&(f as u32)).copied(),
                res,
                &fixed,
            )?)
        } else {
            None
        };
        // the heat sources of regions
        let mut region_src = Vec::new();
        for (i, src) in sec.sources.iter().enumerate() {
            let key = format!("energy.sources[{i}]");
            let cells = crate::cht::region_cells(case, mesh, &mat_cell, &regions, &src.region)
                .ok_or_else(|| {
                    diag::err(
                        Diagnostic::new(
                            diag::ENE_SOURCE,
                            format!(
                                "[[energy.sources]] region `{}` is not a region of the case \
                                 (`fluid` or a key of [regions]: {})",
                                src.region,
                                case.regions.keys().cloned().collect::<Vec<_>>().join(", ")
                            ),
                        )
                        .key(format!("{key}.region")),
                    )
                })?;
            let v = match (&src.power, &src.power_density) {
                (Some(p), None) => {
                    let vol: f64 = cells
                        .iter()
                        .map(|&c| geo.cell_volume[c as usize])
                        .exact_sum();
                    crate::need!(
                        vol > 0.0,
                        ENE_SOURCE,
                        "[[energy.sources]] region `{}` has no cells",
                        src.region
                    );
                    RegionSrc::Power(expr::value(p, env, time, &format!("{key}.power"))?, vol)
                }
                (None, Some(d)) => RegionSrc::Density(expr::value(
                    d,
                    env,
                    Vars::SPACE.with(time),
                    &format!("{key}.power_density"),
                )?),
                _ => {
                    return Err(diag::err(
                        Diagnostic::new(
                            diag::ENE_SOURCE,
                            format!(
                                "[[energy.sources]] region `{}`: give one of `power` (W) and \
                                 `power_density` (W/m³)",
                                src.region
                            ),
                        )
                        .key(key),
                    ));
                }
            };
            region_src.push((cells, v));
        }
        let aniso = mats.iter().any(|m| m.aniso.is_some());
        let (normals, areas) = if aniso {
            (
                (0..nf).map(|f| geo.normal_area(f).0).collect(),
                geo.face_area[..nf].to_vec(),
            )
        } else {
            (Vec::new(), Vec::new())
        };
        let energy = EnergyField {
            outflow_ab: vec![(1.0, 0.0); outflow.len()],
            outflow,
            face_temperature: Vec::new(),
            dependent: sec.temperature_dependent,
            viscous_heating: sec.viscous_heating,
            friction: None,
            slip_heat: None,
            potential,
            source,
            capacity,
            cflux: dev.alloc(nf)?,
            mu_cp: dev.alloc(nf)?,
            mu_eff_cp: dev.alloc(nf)?,
            conds,
            owner: mesh.owner[..nf].to_vec(),
            neighbour: mesh.neighbour[..ni].to_vec(),
            inner: mesh.periodic_start().min(ni),
            weight: disc.weight[..ni].to_vec(),
            dn,
            volume: geo.cell_volume[..nc].to_vec(),
            cells: geo.cell_centroid[..nc].to_vec(),
            cp_cell: vec![cp0; nc],
            cp_face: vec![cp0; nf],
            k_face: vec![k0; nf],
            heat: vec![0.0; nc],
            mu_face: None,
            mixture: None,
            mix_h: None,
            mix_count: 0,
            mix_start: sec.mixture_enthalpy_start,
            mix_on: sec.mixture_enthalpy,
            h: enthalpy,
            iface: None,
            iface_law: (turb.law, turb.prt),
            prt_cell,
            iface_g: Vec::new(),
            streams: None,
            cond,
            periodic: Vec::new(),
            periodic_total: None,
            region_src,
            normals,
            areas,
            inertia: vec![1.0; mats.len()],
            frozen: None,
            held: None,
            robin_sp: match melt {
                Some(_) => Some(dev.alloc(nc)?),
                None => None,
            },
            extra_heat: None,
            extra_taken: None,
            capacity_before: None,
            spray_heat: None,
            volume_heat: None,
            phase_heat: None,
            phase_carry: None,
            reaction_heat: None,
            reaction_cell: Vec::new(),
            compression: (0.0, 0.0),
            radiation_heat: None,
            radiation_out: Vec::new(),
            radiation_walls: Vec::new(),
            reaction_linear: None,
            var_rho: None,
            total_energy: None,
            capacity_ratio: None,
            shock_faces: None,
            porous,
            melt,
            kint: mats
                .iter()
                .map(|m| m.conduction_integral(sec.temperature_dependent))
                .collect(),
            mats,
            mat_cell,
            regions,
            kept: KeptRefresh::default(),
        };
        let mut energy = energy;
        energy.periodic = energy_periodic(dev, mesh, geo, case, &energy, &energy.conds)?;
        // a domain without a temperature or convection boundary: the jumps
        // must carry out exactly the heat of the flux walls, else the
        // all-Neumann system has no solution
        if !energy.periodic.is_empty() {
            let mut q = 0.0;
            let mut anchored = false;
            for (fb, c) in energy.conds.iter().enumerate() {
                match c {
                    ECond::Flux(v) => {
                        let f = ni + fb;
                        q += v.at(geo.face_centroid[f], 0.0) * geo.normal_area(f).1;
                    }
                    ECond::Temperature(_) | ECond::Convection(..) => anchored = true,
                    ECond::Zero => {}
                }
            }
            // the heat put in: flux walls and every volume source
            q += part_source(&energy, geo, &vec![true; mesh.n_cells]);
            energy.periodic_total = (!anchored).then_some(q);
        }
        let jump = if energy.periodic.is_empty() {
            None
        } else {
            let per = mesh.periodic.as_ref().context("a periodic mesh")?;
            Some(dev.alloc(per.len())?)
        };
        let grad = Buf3 {
            x: dev.alloc(nc)?,
            y: dev.alloc(nc)?,
            z: dev.alloc(nc)?,
        };
        self.fields.push(Field {
            first_order: false,
            name: crate::energy::FIELD.to_string(),
            phi,
            grad,
            psi,
            bc_a,
            bc_b,
            jump,
            heat_flux: None,
            lsq: lsq_b,
            gamma,
            turb,
            su,
            eps2,
            mlp,
            old,
            content: None,
            valid: None,
            bounds: (f64::NEG_INFINITY, f64::INFINITY),
            rules: vec![FaceRule::ZeroGradient; nb],
            source: None,
            time_dependent: false,
            settings,
            energy: Some(Box::new(energy)),
            reaction: None,
            reaction_sp: None,
            source_cells: Vec::new(),
            kin_gamma: None,
            field_source: false,
            no_diffusion: Vec::new(),
        });
        Ok(())
    }
}

/// One heat-flux pair of the energy equation in the summaries: (pair,
/// Δ (K), bulk temperature on side `a` and side `b` (K), Q (W)).
pub type PairHeat = (usize, f64, f64, f64, f64);

/// The heat-flux mode of the energy equation per periodic pair whose side
/// has `periodic = "heat-flux"` (D109 (1)): the fluid part that the pair's
/// faces belong to (fluid cells joined by faces between two fluid cells),
/// the heat flow of its flux walls and volume sources; THM010 when the
/// part has a boundary whose heat flow follows the temperature (a fixed
/// temperature, a convection condition).
fn energy_periodic(
    dev: &mut dyn FlowDevice,
    mesh: &Mesh,
    geo: &Geometry,
    case: &crate::case::FlowCase,
    e: &EnergyField,
    conds: &[ECond],
) -> Result<Vec<EnergyPeriodic>> {
    use crate::scalar::PeriodicMode;
    let Some(per) = &mesh.periodic else {
        return Ok(Vec::new());
    };
    let nc = mesh.n_cells;
    let ni = mesh.n_interior_faces();
    let fluid = |c: usize| e.mats[e.mat_cell[c] as usize].fluid;
    let mut out = Vec::new();
    for (k, pair) in per.pairs.iter().enumerate() {
        let given = [(&pair.a, -1.0), (&pair.b, 1.0)]
            .into_iter()
            .find_map(|(b, sd)| {
                case.boundary_energy
                    .get(b)
                    .filter(|t| t.periodic == Some(PeriodicMode::HeatFlux))
                    .map(|t| (b.clone(), t.bulk_temperature.unwrap_or(0.0), sd))
            });
        let Some((side, bulk, sd)) = given else {
            continue;
        };
        let err = |msg: String| {
            crate::diag::err(
                crate::diag::Diagnostic::new(
                    crate::diag::ENE_BOUNDARY,
                    format!("[boundary.{side}.energy] periodic = \"heat-flux\": {msg}"),
                )
                .key(format!("boundary.{side}.energy")),
            )
        };
        // the thermal part of the pair: from the owners of its faces through
        // the faces between cells of the materials that the pair crosses
        // (a pair of fluid faces: that fluid; a pair across a fluid and its
        // walls: both, which then carry the same jump)
        let mut on_pair = vec![false; e.mats.len()];
        for f in pair.a_faces.clone().chain(pair.b_faces.clone()) {
            on_pair[e.mat_cell[mesh.owner[f] as usize] as usize] = true;
        }
        let inside = |c: usize| on_pair[e.mat_cell[c] as usize];
        let mut member = vec![false; nc];
        let mut stack: Vec<usize> = Vec::new();
        for f in pair.a_faces.clone().chain(pair.b_faces.clone()) {
            let o = mesh.owner[f] as usize;
            if !member[o] {
                member[o] = true;
                stack.push(o);
            }
        }
        while let Some(c) = stack.pop() {
            for (f, _) in mesh.cell_face_iter(c) {
                if f >= ni {
                    continue;
                }
                let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let other = if o == c { n } else { o };
                if other < nc && !member[other] && inside(other) {
                    member[other] = true;
                    stack.push(other);
                }
            }
        }
        if !(0..nc).any(|c| member[c] && fluid(c)) {
            return Err(err(format!(
                "the pair `{}`–`{}` has no fluid faces: the heat-flux mode is the trend of a \
                 fluid that gains heat",
                pair.a, pair.b
            )));
        }
        let mut q_walls = 0.0;
        for f in ni..mesh.n_faces() {
            let o = mesh.owner[f] as usize;
            if !member[o] {
                continue;
            }
            match &conds[f - ni] {
                ECond::Zero => {}
                ECond::Flux(v) => {
                    // a steady run: an expression of x, y, z at its face
                    q_walls += v.at(geo.face_centroid[f], 0.0) * geo.normal_area(f).1;
                }
                ECond::Temperature(_) | ECond::Convection(..) => {
                    let b = mesh
                        .boundary_of(f)
                        .map_or("?", |p| mesh.boundaries[p].name.as_str());
                    return Err(err(format!(
                        "boundary `{b}` of the part of the pair (regions {}) has a temperature \
                         or a convection condition: its heat flow follows the temperature \
                         level, so the part has no linear thermally developed state; use flux \
                         walls, or give the regions of the pair periodic pairs of their own \
                         (the heat-flux mode on the fluid's pair, the plain mode on the \
                         others)",
                        e.regions
                            .iter()
                            .zip(&on_pair)
                            .filter(|(_, o)| **o)
                            .map(|(r, _)| r.as_str())
                            .collect::<Vec<_>>()
                            .join(", ")
                    )));
                }
            }
        }
        let cells: Vec<u32> = (0..nc as u32).filter(|&c| member[c as usize]).collect();
        // the volume sources of the part are a constant part of Q
        q_walls += part_source(e, geo, &member);
        out.push(EnergyPeriodic {
            hf: HeatFlux::on(dev, mesh, geo, k, (bulk, sd))?,
            cells,
            member,
            q_walls,
            q: 0.0,
            capacity_flow: 0.0,
        });
    }
    Ok(out)
}

/// The heat of the volume sources in the cells of `member` (W), steady:
/// `[energy] source` and the region sources at t = 0.
fn part_source(e: &EnergyField, geo: &Geometry, member: &[bool]) -> f64 {
    let mut q = Vec::new();
    if let Some(src) = &e.source {
        for (c, m) in member.iter().enumerate() {
            if *m {
                q.push(src.at(e.cells[c], 0.0) * geo.cell_volume[c]);
            }
        }
    }
    for (cells, src) in &e.region_src {
        for &c in cells {
            let c = c as usize;
            if member.get(c) != Some(&true) {
                continue;
            }
            q.push(match src {
                RegionSrc::Density(v) => v.at(e.cells[c], 0.0) * geo.cell_volume[c],
                RegionSrc::Power(p, vol) => p.at([0.0; 3], 0.0) / vol * geo.cell_volume[c],
            });
        }
    }
    q.iter().copied().exact_sum()
}

/// The jumps of the heat-flux mode of the energy equation before a solve:
/// Δ = Q/Σ Ċ per pair, Q from the interface heat flows of the last solve
/// and the flux walls, Ċ the heat capacity flux `conv`.
fn energy_jumps(
    dev: &mut dyn FlowDevice,
    e: &mut EnergyField,
    conv: Buf,
    jump: Option<Buf>,
) -> Result<()> {
    let Some(jump) = jump else {
        return Ok(());
    };
    if e.periodic.is_empty() {
        return Ok(());
    }
    dev.fill(jump, 0.0)?;
    for i in 0..e.periodic.len() {
        let q_if = e
            .cond
            .as_ref()
            .map_or(0.0, |c| c.heat_into(&e.periodic[i].member));
        // the radiation of the walls with a radiative flux (BFB-3a), at the
        // temperature of the last radiation call
        let ni = e.neighbour.len();
        let q_rad_walls = e
            .radiation_walls
            .iter()
            .filter(|(fb, ..)| e.periodic[i].member.get(e.owner[ni + fb] as usize) == Some(&true))
            .map(|w| w.3)
            .exact_sum();
        let p = &mut e.periodic[i];
        let m = dev.gather(conv, &p.hf.faces)?;
        let den = m.iter().copied().exact_sum();
        anyhow::ensure!(
            den.abs() > 0.0,
            "the heat-flux mode of the energy equation needs a flow through the periodic pair"
        );
        // the radiation absorbed in the cells of the part (R1b), at the
        // temperature of the last radiation call
        let q_rad = e.radiation_heat.as_ref().map_or(0.0, |(rows, q)| {
            rows.iter()
                .zip(q)
                .filter(|((c, _, _), _)| p.member.get(*c as usize) == Some(&true))
                .map(|(_, &q)| q)
                .exact_sum()
        });
        p.q = q_if + p.q_walls + q_rad + q_rad_walls;
        p.capacity_flow = den;
    }
    // without a fixed temperature the jumps take out exactly the heat of
    // the flux walls (the interface heat of the last solve does not sum
    // to it before convergence): the difference spread over the pairs by
    // their |Q|
    if let Some(total) = e.periodic_total {
        let sum: f64 = e.periodic.iter().map(|p| p.q).exact_sum();
        let w: f64 = e.periodic.iter().map(|p| p.q.abs()).exact_sum();
        let n = e.periodic.len() as f64;
        for p in &mut e.periodic {
            let share = if w > 0.0 { p.q.abs() / w } else { 1.0 / n };
            p.q -= (sum - total) * share;
        }
    }
    for p in &e.periodic {
        dev.lincomb(jump, 1.0, jump, p.q / p.capacity_flow, p.hf.sign)?;
    }
    for p in &mut e.periodic {
        p.hf.delta = p.q / p.capacity_flow;
    }
    Ok(())
}

/// The level of the heat-flux mode of the energy equation after a steady
/// solve: each part shifted so that its bulk temperature on the given side
/// is the given one.
fn energy_levels(
    dev: &mut dyn FlowDevice,
    e: &EnergyField,
    phi: Buf,
    grad: Buf3,
    conv: Buf,
) -> Result<()> {
    if e.periodic.is_empty() {
        return Ok(());
    }
    let mut t = dev.download(phi)?;
    for p in &e.periodic {
        let (bulk_b, _) = bulk_of(dev, phi, grad, conv, &p.hf)?;
        let at = if p.hf.bulk.1 < 0.0 {
            bulk_b - p.hf.delta
        } else {
            bulk_b
        };
        let shift = at - p.hf.bulk.0;
        for &c in &p.cells {
            t[c as usize] -= shift;
        }
    }
    dev.upload(phi, &t)
}

/// The energy refresh needs neither T nor ṁ on the host but at the
/// outflow faces (GPU plan G2): one rank, one material whose c_p and k do
/// not follow the temperature (a μ(T) reads T, but not ṁ), h_s of a constant c_p, no
/// conjugate regions, orthotropic solids, porous matrices, species mixture,
/// real gas, convection walls or volume sources. The properties, the heat
/// capacity, the conditions and the source are then those of the host
/// loop, bit for bit, and ṁ c_p is a product on the device.
fn light_refresh(dev: &dyn FlowDevice, e: &EnergyField) -> bool {
    let fixed = |c: &crate::materials::Curve| !e.dependent || c.is_constant();
    dev.comm().is_none()
        && e.potential.0.is_empty()
        && e.melt.is_none()
        && e.mats.len() == 1
        && e.mats
            .iter()
            .all(|m| m.aniso.is_none() && fixed(&m.cp) && fixed(&m.k))
        && e.h.iter().all(|h| h.is_constant())
        && e.cond.is_none()
        && e.porous.is_none()
        && e.normals.is_empty()
        && e.iface.is_none()
        && e.mixture.is_none()
        && e.mix_h.is_none()
        && e.capacity_ratio.is_none()
        && e.volume_heat.is_none()
        && !e.conds.iter().any(|c| matches!(c, ECond::Convection(..)))
}

/// The energy refresh before a solve (stage 7a1): c_p, k (and μ) from the
/// current temperature per cell and face, the heat capacity ρ c_p per
/// cell, the heat capacity flux ṁ c_p per face, the face conductivity, the
/// boundary coefficients of the thermal conditions and the heat source
/// (q''' + Φ) per unit heat capacity.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
fn refresh_energy(
    dev: &mut dyn FlowDevice,
    e: &mut EnergyField,
    phi: Buf,
    bc_a: Buf,
    bc_b: Buf,
    gamma: Buf,
    gamma0: Buf,
    fq: Buf,
    su: Option<Buf>,
    mass_flux: Buf,
    xf: &[[f64; 3]],
    t: f64,
    turb: Option<TurbCoupling>,
    link: Option<EnergyLink>,
    step: Option<(StepTime, Buf, Buf)>,
    melt_first: bool,
) -> Result<()> {
    let nc = e.volume.len();
    let nf = e.owner.len();
    let ni = e.neighbour.len();
    let nb = nf - ni;
    // (GPU plan G2) where nothing of the refresh reads T or ṁ but the
    // outflow faces, only their values cross: the arrays hold them there
    // and zero elsewhere, which no property reads (they do not follow T)
    let light = light_refresh(dev, e);
    e.kept.light = light;
    // (a μ(T) of the faces reads T of every face: the light refresh takes
    // T and the boundary coefficients then, ṁ still only at the outflows)
    let face_t = light && e.dependent && e.mats.iter().any(|m| m.mu.is_some());
    let (tv, a_old, b_old, m) = if light {
        let (mut tv, mut m) = (vec![0.0; nc], vec![0.0; nf]);
        let (mut a_old, mut b_old) = (vec![0.0; nb], vec![0.0; nb]);
        if face_t {
            tv = dev.download(phi)?;
            a_old = dev.download(bc_a)?;
            b_old = dev.download(bc_b)?;
        }
        if !e.outflow.is_empty() {
            let faces: Vec<u32> = e.outflow.iter().map(|(fb, _)| (ni + fb) as u32).collect();
            let cells: Vec<u32> = faces.iter().map(|&f| e.owner[f as usize]).collect();
            let mo = dev.gather(mass_flux, &faces)?;
            let to = dev.gather(phi, &cells)?;
            for ((&f, &c), (x, y)) in faces.iter().zip(&cells).zip(mo.into_iter().zip(to)) {
                m[f as usize] = x;
                tv[c as usize] = y;
            }
        }
        (tv, a_old, b_old, m)
    } else {
        // (on ranks with the halo cells, which faces read; MPI step W5)
        (
            dev.download_with_halo(phi)?,
            dev.download(bc_a)?,
            dev.download(bc_b)?,
            dev.download(mass_flux)?,
        )
    };
    // the heat transfer of porous matrices that follows the flow (D273)
    if let Some(pm) = e.porous.as_deref_mut() {
        pm.set_flow(&m, &tv);
    }
    let mut tf = hostloop::map(dev, nf, |f| {
        let o = e.owner[f] as usize;
        if f < ni {
            let w = e.weight[f];
            w * tv[o] + (1.0 - w) * tv[e.neighbour[f] as usize]
        } else {
            a_old[f - ni] * tv[o] + b_old[f - ni]
        }
    });
    // an outlet face from the present flux and T only, not the condition
    // of the last refresh (a restart does not store it, D93)
    for (fb, back) in &e.outflow {
        let f = ni + *fb;
        tf[f] = match back {
            Some(v) if m[f] < 0.0 => v.at(xf[*fb], t),
            _ => tv[e.owner[f] as usize],
        };
    }
    let dep = e.dependent;
    // the sharp front of a pure substance: its factors on the conductances
    let near = match e.melt.as_deref_mut() {
        Some(ml) => {
            let (mats, mat_cell) = (&e.mats, &e.mat_cell);
            let of = |c: usize| &mats[mat_cell[c] as usize];
            ml.conductance(
                &tv,
                &tf,
                &|c| of(c).melting.as_ref(),
                &|c, f| of(c).k_at(if dep { tv[c] } else { of(c).t_ref }, f),
                &|f| {
                    let Some(&n) = e.neighbour.get(f) else {
                        return tf[f];
                    };
                    // the two half cells in series
                    let (o, n, w) = (e.owner[f] as usize, n as usize, e.weight[f]);
                    let k = |c: usize| {
                        let t = if dep { tv[c] } else { of(c).t_ref };
                        of(c).k_at(t, if of(c).fluid { 1.0 } else { 0.0 })
                    };
                    let (gp, gn) = (k(o) / (1.0 - w), k(n) / w);
                    (gp * tv[o] + gn * tv[n]) / (gp + gn)
                },
                melt_first,
            )
            .map(<[_]>::to_vec)
        }
        None => None,
    };
    // the material of a cell; a halo cell (on ranks, one material only, see
    // `add_energy`) has the fluid's
    let mc = |c: usize| e.mat_cell.get(c).copied().unwrap_or(0);
    let mats = &e.mats;
    // a property at T (or at the material's temperature when they do not
    // follow T)
    let at = |m: &crate::energy::Material, c: &crate::materials::Curve, x: f64| {
        c.at(if dep { x } else { m.t_ref })
    };
    // c_p and k of a cell; a melting material has those of its phases
    let liquid = e.melt.as_deref().map(|ml| &ml.f);
    let frac = |c: usize| liquid.map_or(1.0, |f| f[c].clamp(0.0, 1.0));
    let cell_cp = |c: usize| {
        let m = &mats[mc(c) as usize];
        m.cp_at(if dep { tv[c] } else { m.t_ref }, frac(c))
    };
    let cell_k = |c: usize| {
        let m = &mats[mc(c) as usize];
        m.k_at(if dep { tv[c] } else { m.t_ref }, frac(c))
    };
    // the mean conductivity between the temperature of cell `c` and `x`,
    // ∫k dT/ΔT over the phases between them: what conducts from a cell at
    // T_m to a colder one is solid, to a warmer one liquid, wherever the
    // front lies in it, and nothing jumps when a cell ends its change
    let kint = &e.kint;
    let mean_k = |c: usize, x: f64| {
        let t = tv[c];
        match &kint[mc(c) as usize] {
            Some(k) if (x - t).abs() > 1e-9 * t => (k.at(x) - k.at(t)) / (x - t),
            _ => cell_k(c),
        }
    };
    e.cp_cell = hostloop::map(dev, nc, cell_cp);
    // c_p and k inside the regions; the loop below sets k on the faces
    // between two of them and in orthotropic solids
    let of_owner = hostloop::map(dev, nf, |f| {
        let m = &mats[mc(e.owner[f] as usize) as usize];
        let series = f < ni && mc(e.neighbour[f] as usize) != mc(e.owner[f] as usize);
        let k = if series || (!e.normals.is_empty() && m.aniso.is_some()) {
            0.0
        } else if m.melting.is_some() {
            let o = e.owner[f] as usize;
            if f < ni {
                let (w, n) = (e.weight[f], e.neighbour[f] as usize);
                return (w * cell_cp(o) + (1.0 - w) * cell_cp(n), mean_k(o, tv[n]));
            }
            return (cell_cp(o), mean_k(o, tf[f]));
        } else {
            at(m, &m.k, tf[f])
        };
        (at(m, &m.cp, tf[f]), k)
    });
    let (cp_face, mut k_face): (Vec<f64>, Vec<f64>) = of_owner.into_iter().unzip();
    let mut iface_g = vec![0.0; e.iface.as_ref().map_or(0, |(w, _)| w.faces.len())];
    let tt = |m: &crate::energy::Material, x: f64| if dep { x } else { m.t_ref };
    let aniso = !e.normals.is_empty();
    let mut cross = Vec::new();
    // the cross vector K n̂ − k_n n̂ of a cell's material at a face
    let side_cross = |m: &crate::energy::Material, t: f64, n: [f64; 3]| -> [f64; 3] {
        if m.aniso.is_none() {
            return [0.0; 3];
        }
        let k = m.tensor(t);
        let kn = m.k_normal(t, n);
        let mut v = [0.0; 3];
        for i in 0..3 {
            v[i] = (0..3).map(|j| k[i][j] * n[j]).sum::<f64>() - kn * n[i];
        }
        v
    };
    for f in 0..nf {
        let o = e.owner[f] as usize;
        let mo = &mats[mc(o) as usize];
        if f < ni && mc(e.neighbour[f] as usize) != mc(o) {
            // two regions: the series of the two half cells and the
            // contact resistance (D157 §9.1), δ_P/(δ_P+δ_N) = 1 − w
            let n = e.neighbour[f] as usize;
            let w = e.weight[f];
            let cd = e.cond.as_mut().expect("the interfaces of a conjugate case");
            let slot = cd.slot[f] as usize;
            let (nrm, dn, spec) = {
                let fa = &cd.faces[slot];
                (fa.normal, fa.area / fa.dgeo, fa.spec)
            };
            let mn = &mats[mc(n) as usize];
            let side = |c: usize, m: &crate::energy::Material| match &m.melting {
                Some(_) => cell_k(c),
                None => m.k_normal(tt(m, tv[c]), nrm),
            };
            let (mut kp, mut kn) = (side(o, mo), side(n, mn));
            if mo.melting.is_some() || mn.melting.is_some() {
                // a melting side: the mean between its cell and the
                // interface, whose temperature the two halves give
                let [xp, xn] = near.as_ref().map_or([1.0; 2], |x| x[f]);
                let (gp, gn) = (kp * xp / (1.0 - w), kn * xn / w);
                let ti = (gp * tv[o] + gn * tv[n]) / (gp + gn);
                if mo.melting.is_some() {
                    kp = mean_k(o, ti) * xp;
                }
                if mn.melting.is_some() {
                    kn = mean_k(n, ti) * xn;
                }
            }
            let rc = spec.map_or(0.0, |i| {
                let metal = |c: usize, m: &crate::energy::Material| {
                    let x = m.melting.as_ref()?;
                    let f = e.melt.as_deref().map_or(1.0, |ml| ml.f[c]);
                    Some([f, tv[c], x.solidus])
                };
                let of = metal(o, mo).or_else(|| metal(n, mn));
                cd.specs[i].at(tt(mo, 0.5 * (tv[o] + tv[n])), of)
            });
            let (mut d_p, mut d_n) = ((1.0 - w) * dn, w * dn);
            let (mut r_p, mut r_n) = (d_p / kp, d_n / kn);
            // (a thin wall between two fluids has one on each side)
            for i in e.iface.as_ref().map_or([u32::MAX; 2], |(_, slot)| slot[f]) {
                if let (true, Some((iw, _))) = (i != u32::MAX, e.iface.as_ref()) {
                    // a turbulent fluid side (§9.4): 1/h_w in place of
                    // δ_P/k_P, h_w = Γ_w/y_P with the wall diffusivity
                    // Γ_w = μ c_p y*/T⁺(ỹ*) of the thermal law (D135); the
                    // solid half cell keeps δ/k
                    let i = i as usize;
                    let cf = if iw.fluid_owner[i] { o } else { n };
                    let fl = &mats[mc(cf) as usize];
                    let cpf = at(fl, &fl.cp, tv[cf]);
                    let kf = at(fl, &fl.k, tv[cf]);
                    let muc = iw.mu[i] * cpf;
                    let yp = iw.y_star[i];
                    let gw = thermal::wall_conductance_at(
                        e.iface_law.0,
                        muc,
                        yp,
                        yp.max(iw.y_floor),
                        muc / kf,
                        e.prt_cell.as_ref().map_or(e.iface_law.1, |p| p[cf]),
                    );
                    // (with the distance `dn` of the matrix: along the
                    // normal of one piece of a bent wall it can be negative)
                    iface_g[i] = gw / iw.y[i] * dn;
                    let (d, r) = if iw.fluid_owner[i] {
                        (&mut d_p, &mut r_p)
                    } else {
                        (&mut d_n, &mut r_n)
                    };
                    *d = iw.y[i];
                    *r = iw.y[i] / gw;
                }
            }
            k_face[f] = dn / (r_p + rc + r_n);
            let fa = &mut cd.faces[slot];
            fa.stand_off(d_p, d_n);
            fa.r_p = r_p;
            fa.r_c = rc;
            fa.r_n = r_n;
            fa.a_p = side_cross(mo, tt(mo, tv[o]), nrm);
            fa.a_n = side_cross(mn, tt(mn, tv[n]), nrm);
        } else if aniso && mo.aniso.is_some() {
            // an orthotropic region: k_n of the face normal in the matrix,
            // the tangential rest K S − k_n S as a deferred correction
            let nrm = e.normals[f];
            let t = tt(mo, tf[f]);
            let kn = mo.k_normal(t, nrm);
            k_face[f] = kn;
            let k = mo.tensor(t);
            let sv = e.areas[f];
            let mut tv3 = [0.0; 3];
            for i in 0..3 {
                tv3[i] = (0..3).map(|j| k[i][j] * sv[j]).sum::<f64>() - kn * sv[i];
            }
            cross.push(crate::conduction::CrossFace {
                f: f as u32,
                o: o as u32,
                n: if f < ni { e.neighbour[f] } else { u32::MAX },
                w: if f < ni { e.weight[f] } else { 1.0 },
                t: tv3,
            });
        }
    }
    if let Some(cd) = e.cond.as_mut() {
        cd.cross = cross;
    }
    if let Some(x) = &near {
        for (f, k) in k_face.iter_mut().enumerate() {
            if f >= ni || mc(e.neighbour[f] as usize) == mc(e.owner[f] as usize) {
                *k *= x[f][0];
            }
        }
    }
    e.iface_g = iface_g;
    e.cp_face = cp_face;
    e.k_face = k_face;
    if let Some(mx) = e.mixture.as_ref() {
        // a species mixture (SF1): its c_p and λ in place of the fluid's
        let n = nc.min(mx.cp_cell.len());
        e.cp_cell[..n].copy_from_slice(&mx.cp_cell[..n]);
        if mx.cp_face.len() == nf {
            e.cp_face.copy_from_slice(&mx.cp_face);
            e.k_face.copy_from_slice(&mx.k_face);
        }
    }
    if let Some((ml, w)) = e.melt.as_deref().and_then(|m| Some((m, m.free.as_ref()?))) {
        // a phase that melts below a free surface (step 41, C3): the
        // capacity of its solid and liquid beside the gas, and its
        // conduction in series with that of the gas
        let m = &mats[0];
        for c in 0..nc {
            let t = if dep { tv[c] } else { m.t_ref };
            let cp = [m.cp_at(t, 0.0), m.cp_at(t, 1.0)];
            e.cp_cell[c] = w.capacity(w.alpha[c], ml.f[c], cp) / e.cell_rho(c);
        }
        e.k_face = hostloop::map(dev, nf, |f| {
            let o = e.owner[f] as usize;
            let half = |c: usize, k: f64| {
                let a = w.alpha[c].max(1.0 - ml.f[c]).clamp(0.0, 1.0);
                a / k + (1.0 - a) / w.gas_k
            };
            if f >= ni {
                return 1.0 / half(o, mean_k(o, tf[f]));
            }
            let (n, x) = (e.neighbour[f] as usize, e.weight[f]);
            let k = mean_k(o, tv[n]);
            1.0 / ((1.0 - x) * half(o, k) + x * half(n, k))
        });
    }
    // a real gas (step 33, stage AS4b): the c_p of its equation of state in
    // the heat capacity of the matrix, c_p^ig times the ratio of the cell
    // (interpolated on an interior face, of the owner on a boundary face);
    // the h-form correction below keeps the residual that of h_s
    if let Some(r) = e.capacity_ratio.as_ref().filter(|r| r.len() >= nc) {
        for (c, x) in e.cp_cell.iter_mut().enumerate() {
            *x *= r[c];
        }
        for (f, x) in e.cp_face.iter_mut().enumerate() {
            let o = e.owner[f] as usize;
            *x *= match (f < ni).then(|| e.neighbour[f] as usize) {
                Some(n) if n < r.len() => e.weight[f] * r[o] + (1.0 - e.weight[f]) * r[n],
                _ => r.get(o).copied().unwrap_or(1.0),
            };
        }
    }
    for (what, vals, ts, cell) in [
        ("specific_heat", &e.cp_cell, &tv, true),
        ("specific_heat", &e.cp_face, &tf, false),
        ("conductivity", &e.k_face, &tf, false),
    ] {
        if let Some(i) = vals.iter().position(|v| !(*v > 0.0 && v.is_finite())) {
            let m = if cell { mc(i) } else { mc(e.owner[i] as usize) };
            let name = &mats[m as usize].name;
            let (whose, key) = if m == 0 && name == "fluid" {
                ("the fluid's".to_string(), format!("fluid.{what}"))
            } else {
                (
                    format!("material `{name}`'s"),
                    format!("materials.{name}.{what}"),
                )
            };
            return Err(diag::err(
                Diagnostic::new(
                    diag::MAT_VALUE,
                    format!(
                        "{whose} {what} is {} at T = {} K (the temperature of the energy \
                         equation reached it); a property must be positive and finite",
                        vals[i], ts[i]
                    ),
                )
                .key(key),
            ));
        }
    }
    // ρ with the factor of a thermal acceleration (D213): the time term and
    // the storage of h_s take it, the convection (Ċ) does not
    let rho: Vec<f64> = (0..nc)
        .map(|c| e.cell_rho(c) * e.inertia[mc(c) as usize])
        .collect();
    let mut cap: Vec<f64> = e.cp_cell.iter().zip(&rho).map(|(c, r)| r * c).collect();
    // two fluids: the storage of level n (the source below is per unit of it)
    if let Some(x) = &e.capacity_before {
        for (c, x) in cap.iter_mut().zip(x) {
            *c = *x;
        }
    }
    // (the capacity buffer is written here only: an unchanged ρ c_p stays)
    if !light || e.kept.cap != cap {
        dev.upload(e.capacity, &cap)?;
        e.kept.cap = if light { cap.clone() } else { Vec::new() };
    }
    // the heat capacity flux ṁ c_p (the light refresh: on the device, the
    // same product of each face)
    let cf: Vec<f64> = if light {
        let cpf = match e.kept.cp_face.take() {
            Some((b, v)) if v == e.cp_face => (b, v),
            kept => {
                let b = match kept {
                    Some((b, _)) => b,
                    None => dev.alloc(nf)?,
                };
                dev.upload(b, &e.cp_face)?;
                (b, e.cp_face.clone())
            }
        };
        dev.product(e.cflux, 1.0, mass_flux, cpf.0)?;
        e.kept.cp_face = Some(cpf);
        Vec::new()
    } else {
        let cf: Vec<f64> = m.iter().zip(&e.cp_face).map(|(m, c)| m * c).collect();
        dev.upload(e.cflux, &cf)?;
        cf
    };
    // the solid phase of the cycle loop (D204): the fluid–solid faces with
    // a Robin condition carry no conduction in the matrix
    let robin = e
        .cond
        .as_ref()
        .and_then(|cd| cd.robin.as_ref().map(|r| (cd, r)))
        .map(|(cd, r)| {
            let mut kf = e.k_face.clone();
            for (fa, x) in cd.faces.iter().zip(r) {
                if x.is_some() {
                    kf[fa.f as usize] = 0.0;
                }
            }
            (kf, cd.robin_sources())
        });
    let kf = robin.as_ref().map_or(&e.k_face, |r| &r.0);
    if light {
        // gamma0 is written by the refresh only (a turbulence model adds
        // to gamma): an unchanged conductivity stays, and gamma takes it
        // on the device
        if e.kept.gamma0 != *kf {
            dev.upload(gamma0, kf)?;
            e.kept.gamma0 = kf.clone();
        }
        dev.copy(gamma0, gamma)?;
    } else {
        dev.upload(gamma0, kf)?;
        dev.copy(gamma0, gamma)?;
        e.kept.gamma0.clear();
    }
    // μ(T) for the next momentum solve (the laminar viscosity of a
    // turbulence model, which adds μ_t to it)
    // (D194: per face the μ(T) of its fluid; a fluid whose viscosity does
    // not follow T keeps its values)
    if dep && !link.is_some_and(|l| l.law) && e.mats.iter().any(|m| m.mu.is_some()) {
        let target = turb.map(|tc| tc.mu).or(link.map(|l| l.mu_face));
        if let Some(b) = target {
            let single = e.mats.len() == 1;
            let mut v = if single {
                Vec::new()
            } else {
                match e.mu_face.take() {
                    Some(v) => v,
                    None => dev.download(b)?,
                }
            };
            if single {
                let mu = e.mats[0].mu.as_ref().expect("checked");
                v = hostloop::map(dev, nf, |f| mu.at(tf[f]));
            } else {
                let mc = |c: usize| e.mat_cell.get(c).copied().unwrap_or(0);
                v = hostloop::map(dev, nf, |f| {
                    let o = mc(e.owner[f] as usize) as usize;
                    let m = if e.mats[o].fluid || f >= ni {
                        o
                    } else {
                        mc(e.neighbour[f] as usize) as usize
                    };
                    match &e.mats[m].mu {
                        Some(mu) => mu.at(tf[f]),
                        None => v[f],
                    }
                });
            }
            dev.upload(b, &v)?;
            e.mu_face = Some(v);
        }
    }
    // the mixture's μ of a species case (SF1)
    if let Some(mu) = e
        .mixture
        .as_ref()
        .map(|m| &m.mu_face)
        .filter(|m| m.len() == nf)
        && let Some(b) = turb.map(|tc| tc.mu).or(link.map(|l| l.mu_face))
    {
        dev.upload(b, mu)?;
        e.mu_face = Some(mu.clone());
    }
    // the thermal conditions
    let (mut a, mut b, mut q) = (vec![1.0; nb], vec![0.0; nb], vec![0.0; nb]);
    for (fb, c) in e.conds.iter().enumerate() {
        match c {
            ECond::Zero => {}
            ECond::Temperature(v) => {
                a[fb] = 0.0;
                b[fb] = v.at(xf[fb], t);
            }
            ECond::Flux(v) => {
                let qv = v.at(xf[fb], t);
                q[fb] = qv * e.dn[fb];
                b[fb] = q[fb] / e.k_face[ni + fb];
            }
            ECond::Convection(..) => {
                // set from the final face conductivity
                a[fb] = a_old[fb];
                b[fb] = b_old[fb];
            }
        }
    }
    // the all-speed form (step 33, stage AS3): the static temperature of
    // the faces of a total-temperature inlet
    let set = |fb: usize| {
        e.face_temperature
            .binary_search_by_key(&fb, |x| x.0)
            .ok()
            .map(|i| e.face_temperature[i].1)
    };
    for (fb, c) in e.conds.iter().enumerate() {
        if let (ECond::Temperature(_), Some(tb)) = (c, set(fb)) {
            b[fb] = tb;
        }
    }
    // backflow at the outlets: the given temperature, or the cell's of the
    // last iteration, as a fixed value (a zero gradient would let the
    // inflow take ṁ c_p from the diagonal of the cell)
    let mut outflow_ab = Vec::with_capacity(e.outflow.len());
    for (fb, back) in &e.outflow {
        let fb = *fb;
        if m[ni + fb] < 0.0 {
            a[fb] = 0.0;
            b[fb] = set(fb).unwrap_or_else(|| {
                back.as_ref()
                    .map_or(tv[e.owner[ni + fb] as usize], |v| v.at(xf[fb], t))
            });
        }
        outflow_ab.push((a[fb], b[fb]));
    }
    e.outflow_ab = outflow_ab;
    dev.upload(bc_a, &a)?;
    dev.upload(bc_b, &b)?;
    dev.upload(fq, &q)?;
    // the heat source per unit heat capacity
    if let Some(su) = su {
        let mut heat = vec![0.0; nc];
        if let Some(src) = &e.source {
            for (c, h) in heat.iter_mut().enumerate() {
                *h = src.at(e.cells[c], t);
            }
        }
        for (cells, src) in &e.region_src {
            match src {
                RegionSrc::Density(v) => {
                    for &c in cells {
                        let c = c as usize;
                        heat[c] += v.at(e.cells[c], t);
                    }
                }
                RegionSrc::Power(p, vol) => {
                    let q = p.at([0.0; 3], t) / vol;
                    for &c in cells {
                        heat[c as usize] += q;
                    }
                }
            }
        }
        // the heat release of a reacting flow (SF2b), kept per cell for
        // its row of the first-law summary
        let mut reaction = Vec::new();
        if let Some(l) = &e.reaction_linear {
            // (SF3, steady) with the current mass fractions
            reaction = l.a.clone();
            for (b, &f) in l.b.iter().zip(&l.phi) {
                let y = dev.download(f)?;
                for ((r, b), y) in reaction.iter_mut().zip(b).zip(&y) {
                    *r += b * y;
                }
            }
        } else if let Some(r) = &e.reaction_heat {
            reaction = r.clone();
        }
        for (h, q) in heat.iter_mut().zip(&reaction) {
            *h += q;
        }
        e.reaction_cell = reaction;
        // the pressure work dp₀/dt of a closed volume (stage 7c)
        e.compression = (0.0, 0.0);
        if let Some(v) = e.var_rho.as_ref().filter(|v| v.pressure_work != 0.0) {
            let mut vol = Vec::with_capacity(nc);
            for ((h, r), dv) in heat.iter_mut().zip(&v.rho).zip(&e.volume) {
                if !r.is_nan() {
                    *h += v.pressure_work;
                    vol.push(*dv);
                }
            }
            e.compression = (v.pressure_work, v.pressure_work * vol.iter().exact_sum());
        } else if let Some(v) = (e.var_rho.as_ref()).filter(|v| !v.pressure_work_cells.is_empty()) {
            // closed parts with their own p₀
            let w = &v.pressure_work_cells;
            for (h, w) in heat.iter_mut().zip(w) {
                *h += w;
            }
            let largest = w
                .iter()
                .fold(0.0, |m: f64, &x| if x.abs() > m.abs() { x } else { m });
            let sum = w.iter().zip(&e.volume).map(|(w, v)| w * v).exact_sum();
            e.compression = (largest, sum);
        }
        // the work ρ g·u of the hydrostatic pressure as −Σ ṁ_f (φ_f − φ_P),
        // φ = −g·x: over the cells it adds up to the potential energy that
        // the flow carries through the boundaries
        if !e.potential.0.is_empty() {
            let (pc, pf) = &e.potential;
            let mut work = vec![0.0; nc];
            for f in 0..nf {
                let o = e.owner[f] as usize;
                work[o] -= m[f] * (pf[f] - pc[o]);
                if f < ni {
                    let n = e.neighbour[f] as usize;
                    work[n] += m[f] * (pf[f] - pc[n]);
                }
            }
            for ((h, w), v) in heat.iter_mut().zip(&work).zip(&e.volume) {
                *h += w / v;
            }
        }
        // the all-speed form (step 33): pressure change, kinetic energy
        // and the work of the viscous stress, from the flow
        if let Some(te) = &e.total_energy {
            for (h, q) in heat.iter_mut().zip(te) {
                *h += q;
            }
        }
        if let (true, Some(q)) = (e.viscous_heating, &e.slip_heat) {
            for (h, q) in heat.iter_mut().zip(q) {
                *h += q;
            }
        }
        if let (true, Some(q)) = (e.viscous_heating, &e.friction) {
            for (h, q) in heat.iter_mut().zip(q) {
                *h += q;
            }
        } else if let (true, None, Some(l)) = (e.viscous_heating, &e.total_energy, link) {
            let mut g = Vec::with_capacity(3);
            for b in &l.grad_u {
                g.push([dev.download(b.x)?, dev.download(b.y)?, dev.download(b.z)?]);
            }
            let mu_f = dev.download(l.mu_face)?;
            let (mut sum, mut cnt) = (vec![0.0; nc], vec![0.0; nc]);
            for f in 0..nf {
                let o = e.owner[f] as usize;
                sum[o] += mu_f[f];
                cnt[o] += 1.0;
                if f < e.inner {
                    let n = e.neighbour[f] as usize;
                    sum[n] += mu_f[f];
                    cnt[n] += 1.0;
                }
            }
            for c in 0..nc {
                let mu = sum[c] / cnt[c];
                let mut p = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        p += (g[i][j][c] + g[j][i][c]) * g[i][j][c];
                    }
                }
                heat[c] += mu * p;
            }
        }
        // the correction to the h-form (D150): the matrix is in T with
        // the heat capacity flux and ρ c_p; the difference of the upwind
        // convection and of the storage in h_s at the current temperature
        // goes to the right-hand side, so that at convergence the residual
        // is that of h_s (zero for a constant c_p)
        let mut corr = vec![0.0; nc];
        // a species mixture: h_s(T, Y) of the mixture in place of the
        // material's, the enthalpy of the diffusing species and the
        // standard heat of reaction
        let mut mix = e.mix_h.take();
        // a real-gas mixture (D317): the partial departures per cell
        if let Some(mx) = mix.as_mut().filter(|m| m.real.is_some()) {
            let n = mx.y.first().map_or(0, Vec::len).min(tv.len());
            let p = hostloop::map(dev, n, |c| mx.partial_at(&mx.y, c, tv[c]));
            mx.partial = p;
        }
        let free = e.melt.as_deref().and_then(|m| m.free.as_ref());
        if let (Some(w), Some(x), Some((st, o1, o2))) = (free, &mats[0].melting, step) {
            // a phase that melts below a free surface: its heat between two
            // temperatures is that of the solid below the melting range and
            // of the liquid above it, whatever the cell holds now
            let t1 = dev.download(o1)?;
            let t2 = if st.a[2] != 0.0 {
                dev.download(o2)?
            } else {
                vec![0.0; nc]
            };
            for c in 0..nc {
                let ts = [tv[c], t1[c], t2[c]];
                let sum = |g: &dyn Fn(f64) -> f64| -> f64 {
                    (st.a.iter().zip(ts))
                        .filter(|(a, _)| **a != 0.0)
                        .map(|(a, t)| a * g(t))
                        .sum()
                };
                let dt = sum(&|t| t);
                let a = w.alpha[c].clamp(0.0, 1.0);
                let held = a * sum(&|t| w.heat(&e.h[0], x, t)) + (1.0 - a) * w.gas_capacity * dt;
                corr[c] = e.volume[c] * (cap[c] * dt - held) / st.dt;
            }
        } else if mix.is_some()
            || e.h.iter().any(|h| !h.is_constant())
            || e.capacity_ratio.is_some()
        {
            // on ranks `tv` holds the halo cells too (their material is
            // the fluid's, `mc`); the correction of a halo cell belongs to
            // its own rank
            let hc = |c: usize, x: f64| match &mix {
                Some(mx) if mx.y.first().is_some_and(|y| y.len() > c) => mx.cell(c, x),
                _ => e.h[mc(c) as usize].at(x),
            };
            let hb = |f: usize, o: usize, x: f64| match &mix {
                Some(mx) if mx.yb.first().is_some_and(|y| y.len() > f - ni) => mx.face(f - ni, x),
                _ => hc(o, x),
            };
            let hold = |k: usize, c: usize, x: f64| match &mix {
                Some(mx) if mx.y.first().is_some_and(|y| y.len() > c) => mx.cell_old(k, c, x),
                _ => hc(c, x),
            };
            let hv = hostloop::map(dev, tv.len(), |c| hc(c, tv[c]));
            for f in 0..nf {
                let o = e.owner[f] as usize;
                let mf = m[f];
                let (tu, hu) = if f < ni {
                    let n = e.neighbour[f] as usize;
                    if mf >= 0.0 {
                        (tv[o], hv[o])
                    } else {
                        (tv[n], hv[n])
                    }
                } else if mf >= 0.0 {
                    (tv[o], hv[o])
                } else {
                    (tf[f], hb(f, o, tf[f]))
                };
                // the enthalpy of the face composition the species
                // convect (stages AS8b and AS8c), h_s(T_U, Y_f) =
                // h_s(T_U, Y_U) + Σ_i (Y_i,f − Y_i,U)(h_s,i − h_s,N)(T_U)
                let hu = match &mix {
                    Some(mx)
                        if f < ni
                            && mx.dy.len() + 1 == mx.species.len()
                            && mx.dy.iter().all(|d| d.len() >= ni) =>
                    {
                        let up = if mf >= 0.0 {
                            o
                        } else {
                            e.neighbour[f] as usize
                        };
                        let p = mx.partial.get(up).copied().unwrap_or_default();
                        hu + (0..mx.species.len() - 1)
                            .map(|i| mx.dy[i][f] * mx.over_closure(i, tu, &p))
                            .sum::<f64>()
                    }
                    _ => hu,
                };
                // the enthalpy the diffusing species carry into the owner
                let jd = match &mix {
                    Some(mx) if mx.diff.first().is_some_and(|d| d.len() == nf) => {
                        if f < ni {
                            let n = e.neighbour[f] as usize;
                            mx.diffusion(f, o, &mx.y, n, tf[f], &mx.partial_face(o, n))
                        } else if mx.yb.first().is_some_and(|y| y.len() > f - ni) {
                            let p = mx.partial_at(&mx.yb, f - ni, tf[f]);
                            mx.diffusion(f, o, &mx.yb, f - ni, tf[f], &p)
                        } else {
                            0.0
                        }
                    }
                    _ => 0.0,
                };
                if o < nc {
                    corr[o] += cf[f] * (tu - tv[o]) - mf * (hu - hv[o]) + jd;
                }
                // (the partner of a periodic face gives the cell across
                // the period its share)
                if f < e.inner {
                    let n = e.neighbour[f] as usize;
                    if n < nc {
                        corr[n] += -cf[f] * (tu - tv[n]) + mf * (hu - hv[n]) - jd;
                    }
                }
            }
            // an evaporating spray: its T-form rows take the vapour away
            // from the mixture at the vapour's enthalpy, −S_v h_v(T) (in the
            // liquid's reference, a constant apart); the h-form of the
            // mixture, ρ Dh/Dt = E − S_v h_s(T, Y), takes the mixture's,
            // so the difference S_v (h_s,v − h_s)(T) goes to the right
            if let Some((v, rows)) = mix.as_ref().and_then(|mx| mx.spray.as_ref()) {
                for &(c, sv) in rows {
                    let c = c as usize;
                    if c < nc {
                        corr[c] += sv * (species_sensible(v, tv[c]) - hv[c]);
                    }
                }
            }
            // the fog's liquid handed over to parcels (C3, D400): it leaves
            // at its own enthalpy, ρ Dh/Dt = S (h_s,l − h_s) with S ≤ 0 (no
            // T-form row: the temperature of the gas is not changed by it)
            if let Some((l, rows)) = mix.as_ref().and_then(|mx| mx.fog.as_ref()) {
                for &(c, sm) in rows {
                    let c = c as usize;
                    if c < nc {
                        corr[c] += sm * (species_sensible(l, tv[c]) - hv[c]);
                    }
                }
            }
            // the enthalpy the droplets that drift between the cells carry,
            // with the gas that flows back (C8): −∇·(Σ h_i J_i)
            if let Some(mx) = &mix {
                for (c, q) in corr.iter_mut().zip(&mx.fog_heat) {
                    *c += q;
                }
            }
            // the standard heat of reaction in place of −Σ h_i(T) ω_i
            if let Some(fm) = mix.as_ref().and_then(|mx| mx.formation.as_ref()) {
                for c in 0..nc.min(fm.len()).min(e.reaction_cell.len()) {
                    corr[c] += fm[c] - e.reaction_cell[c] * e.volume[c];
                }
            }
            if let Some((st, o1, o2)) = step {
                let t1 = dev.download(o1)?;
                let t2 = if st.a[2] != 0.0 {
                    dev.download(o2)?
                } else {
                    vec![0.0; nc]
                };
                let [a0, a1, a2] = st.a;
                for c in 0..nc {
                    let lt = cap[c] * (a0 * tv[c] + a1 * t1[c] + a2 * t2[c]);
                    let lh = rho[c]
                        * (a0 * hv[c]
                            + a1 * hold(1, c, t1[c])
                            + if a2 != 0.0 {
                                a2 * hold(2, c, t2[c])
                            } else {
                                0.0
                            });
                    corr[c] += e.volume[c] * (lt - lh) / st.dt;
                }
            }
        }
        // a mixture: the correction holds the residuals of the species
        // equations weighted with h_s,i, large while the fractions are far
        // from their balance; a steady run takes it from iteration
        // `mixture_enthalpy_start` on and lets it grow to full effect over
        // MIXTURE_ENTHALPY_RAMP iterations (the converged field is that of
        // the full correction)
        if mix.is_some() && step.is_none() {
            e.mix_count += 1;
            let w = mixture_weight(e.mix_count, e.mix_start);
            if w < 1.0 {
                corr.iter_mut().for_each(|c| *c *= w);
            }
        }
        // the volume sources (step 35, BFB-4a): the mass put in brings
        // h_s(T_s, Y_s) and the cell's h_s(T, Y) leaves the row (the
        // non-conservative form), linearised at the iterate with the slope
        // S_m c_p on the diagonal; the heat, and the exchange G (T_amb − T)
        // implicit; mass that leaves takes h_s(T, Y) and needs no row
        if let Some(vh) = e.volume_heat.as_ref() {
            let mixture = mix
                .as_ref()
                .filter(|mx| mx.y.first().is_some_and(|y| y.len() >= nc));
            let mut last = Vec::with_capacity(vh.rows.len());
            for r in &vh.rows {
                let c = r.cell as usize;
                let src = &vh.carried[r.source as usize];
                let mut q = r.power + r.conductance * src.ambient;
                let mut g = r.conductance;
                if r.mass > 0.0
                    && let Some(ts) = src.temperature
                {
                    let (h_in, h_c) = match mixture {
                        Some(mx) if src.y.len() == mx.species.len() => (
                            mx.species
                                .iter()
                                .zip(&src.y)
                                .map(|(d, y)| y * species_sensible(d, ts))
                                .sum::<f64>(),
                            mx.cell(c, tv[c]),
                        ),
                        _ => {
                            let h = &e.h[mc(c) as usize];
                            (h.at(ts), h.at(tv[c]))
                        }
                    };
                    let cp = e.cp_cell[c];
                    q += r.mass * (h_in - h_c + cp * tv[c]);
                    g += r.mass * cp;
                }
                last.push((r.cell, q, g));
            }
            let on = mixture.is_some();
            if let Some(vh) = e.volume_heat.as_mut() {
                vh.last = last;
                vh.mixture = on;
            }
        }
        // the beam and the losses of a melt pool (step 41, M4), as the
        // radiation of the accounts
        if let Some(p) = e.melt.as_deref().and_then(|m| m.pool.as_deref()) {
            e.radiation_heat = Some(p.heat(t, &tv));
        }
        // the latent heat that the solid of a strand does not carry (M5)
        if let Some(ml) = e.melt.as_deref()
            && let Some(s) = ml.strand.as_deref()
        {
            let model = |c: usize| {
                let m = &e.mats[e.mat_cell[c] as usize];
                Some((m.melting.as_ref().filter(|_| m.fluid)?, m.rho))
            };
            e.radiation_heat = Some(s.heat(&ml.f, &model));
        }
        // the latent heat of melting materials (step 41, C1)
        if let (Some(ml), Some((st, _, _))) = (e.melt.as_deref_mut(), step) {
            let mats = &e.mats;
            let of = |c: usize| &mats[e.mat_cell[c] as usize];
            // (below a free surface f counts the volume of the solid)
            let solid = ml.free.as_ref().map(|w| vec![w.rho[1]; nc]);
            ml.refresh(
                &crate::melting::RowInput {
                    model: &|c| of(c).melting.as_ref(),
                    cap: &cap,
                    rho: solid.as_ref().unwrap_or(&rho),
                    k: &|c| {
                        let m = of(c);
                        let t = if dep { tv[c] } else { m.t_ref };
                        m.k_at(t, 0.0).max(m.k_at(t, 1.0))
                    },
                    volume: &e.volume,
                    a: st.a,
                    dt: st.dt,
                },
                melt_first,
            );
        }
        let mut v: Vec<f64> = (0..nc)
            .map(|c| (heat[c] + corr[c] / e.volume[c]) / cap[c])
            .collect();
        // the Robin conditions of the cycle loop's solid phase (D204):
        // Ḡ (T̄_ref − δT) explicit, −Ḡ on the diagonal, per unit heat capacity
        e.extra_taken = e.extra_heat.as_ref().map(|x| x.iter().exact_sum());
        if let Some(x) = &e.extra_heat {
            for (c, q) in x.iter().enumerate() {
                v[c] += q / (e.volume[c] * cap[c]);
            }
        }
        // and the heat of a two-way coupled spray (SP2b) in the same
        // value-plus-slope form
        if let Some(spb) = e.robin_sp
            && (robin.is_some()
                || e.spray_heat.is_some()
                || e.phase_heat.is_some()
                || e.radiation_heat.is_some()
                || e.volume_heat.is_some()
                || e.melt.is_some())
        {
            let mut sp = vec![0.0; nc];
            let rows = robin.iter().flat_map(|(_, rs)| rs.iter());
            for &(c, q, g) in rows
                .chain(e.spray_heat.iter().flatten())
                .chain(e.phase_heat.iter().flatten())
                .chain(e.radiation_heat.iter().flat_map(|r| r.0.iter()))
                .chain(e.volume_heat.iter().flat_map(|v| v.last.iter()))
                .chain(e.melt.iter().flat_map(|m| m.rows.iter()))
            {
                let c = c as usize;
                let w = e.volume[c] * cap[c];
                v[c] += q / w;
                sp[c] -= g / w;
            }
            dev.upload(spb, &sp)?;
        }
        dev.upload(su, &v)?;
        e.heat = heat;
    }
    Ok(())
}

/// The wall conductivities of the LES wall model (step 37, D172/D173 on
/// L41): on each of its wall faces k_w = μ (d_n/h) r h⁺/T⁺(h⁺) with the
/// thermal law of the scalar and its μ per face `mu` (μ c_p for the energy
/// equation), so that the wall flux is that of the exchange point
/// ([`crate::les_wall::heat_ratio`]); b = q d_n/k_w on heat-flux faces,
/// the equilibrium ratio on every wall that does not fix the value.
///
/// On one rank only the values of the wall faces and of their wall and
/// exchange cells cross to the host and the new conductivities go back to
/// their faces alone (`gather` and `scatter`, GPU plan G6); the arithmetic
/// per face is that of the loop over whole fields, which the ranks keep.
fn les_wall_faces(
    dev: &mut dyn FlowDevice,
    heat: &crate::les::WallHeat,
    f: &Field,
    mu: Buf,
) -> Result<()> {
    if heat.gather.is_none() {
        return les_wall_faces_picked(dev, heat, f, mu);
    }
    let mut gamma = dev.download(f.gamma)?;
    let phi = dev.download(f.phi)?;
    // on ranks (LES6) the exchange cells are column cells of any part
    let exchange = heat
        .gather
        .as_ref()
        .map(|g| g.gather(&[&phi]).pop().unwrap_or_default());
    let faces = &heat.faces;
    let a = dev.download(f.bc_a)?;
    let mut b = dev.download(f.bc_b)?;
    let mu = dev.download(mu)?;
    let g0 = dev.download(f.turb.gamma0)?;
    let fq = dev.download(f.turb.fq)?;
    let ni = gamma.len() - a.len();
    let (law, prt) = (f.turb.law, f.turb.prt);
    for hf in faces {
        let fc = hf.face;
        let Some(fb) = fc.checked_sub(ni).filter(|&fb| fb < a.len()) else {
            continue;
        };
        let pe = match &exchange {
            Some(v) => v.get(hf.exchange_cell),
            None => phi.get(hf.exchange_cell),
        };
        let (Some(&p1), Some(&pe)) = (phi.get(hf.wall_cell), pe) else {
            continue;
        };
        if !(g0[fc] > 0.0 && mu[fc] > 0.0) {
            continue;
        }
        let pr = mu[fc] / g0[fc];
        // the wall's condition: a fixed value (its b is the wall value), a
        // flux (b = q d_n/k_w), or a convection or radiation wall, whose a
        // and b follow from k_w afterwards ([`convection_faces`])
        let (fixed, flux) = match f.energy.as_deref().and_then(|e| e.conds.get(fb)) {
            Some(ECond::Temperature(_)) => (true, false),
            Some(ECond::Flux(_) | ECond::Zero) => (false, true),
            Some(ECond::Convection(..)) => (false, false),
            None => match f.rules.get(fb) {
                Some(FaceRule::Value(_)) => (true, false),
                _ => (false, a[fb] > 0.5),
            },
        };
        let r = crate::les_wall::heat_ratio(
            hf,
            |y| thermal::t_plus(law, y, pr, prt),
            b[fb],
            p1,
            pe,
            !fixed,
        );
        let dn = f.turb.dn.get(fb).copied().unwrap_or(hf.y_wall);
        let k = mu[fc] * dn / hf.h * r;
        if !(k.is_finite() && k > 0.0) {
            continue;
        }
        gamma[fc] = k;
        if flux {
            b[fb] = fq[fb] / k;
        }
    }
    dev.upload(f.gamma, &gamma)?;
    dev.upload(f.bc_b, &b)
}

/// [`les_wall_faces`] on one rank, with the values of the wall faces alone.
fn les_wall_faces_picked(
    dev: &mut dyn FlowDevice,
    heat: &crate::les::WallHeat,
    f: &Field,
    mu: Buf,
) -> Result<()> {
    let (ni, nb) = heat.sizes;
    // the wall faces of the mesh (every one, on one rank)
    let faces: Vec<&crate::les_wall::HeatFace> = heat
        .faces
        .iter()
        .filter(|hf| hf.face.checked_sub(ni).is_some_and(|fb| fb < nb))
        .collect();
    let list = |of: &dyn Fn(&crate::les_wall::HeatFace) -> usize| -> Vec<u32> {
        faces.iter().map(|hf| of(hf) as u32).collect()
    };
    let (fcs, fbs) = (list(&|hf| hf.face), list(&|hf| hf.face - ni));
    let mut gamma = dev.gather(f.gamma, &fcs)?;
    let p1 = dev.gather(f.phi, &list(&|hf| hf.wall_cell))?;
    let pe = dev.gather(f.phi, &list(&|hf| hf.exchange_cell))?;
    let a = dev.gather(f.bc_a, &fbs)?;
    let mut b = dev.gather(f.bc_b, &fbs)?;
    let mu = dev.gather(mu, &fcs)?;
    let g0 = dev.gather(f.turb.gamma0, &fcs)?;
    let fq = dev.gather(f.turb.fq, &fbs)?;
    let (law, prt) = (f.turb.law, f.turb.prt);
    for (i, hf) in faces.iter().enumerate() {
        let fb = hf.face - ni;
        if !(g0[i] > 0.0 && mu[i] > 0.0) {
            continue;
        }
        let pr = mu[i] / g0[i];
        let (fixed, flux) = match f.energy.as_deref().and_then(|e| e.conds.get(fb)) {
            Some(ECond::Temperature(_)) => (true, false),
            Some(ECond::Flux(_) | ECond::Zero) => (false, true),
            Some(ECond::Convection(..)) => (false, false),
            None => match f.rules.get(fb) {
                Some(FaceRule::Value(_)) => (true, false),
                _ => (false, a[i] > 0.5),
            },
        };
        let r = crate::les_wall::heat_ratio(
            hf,
            |y| thermal::t_plus(law, y, pr, prt),
            b[i],
            p1[i],
            pe[i],
            !fixed,
        );
        let dn = f.turb.dn.get(fb).copied().unwrap_or(hf.y_wall);
        let k = mu[i] * dn / hf.h * r;
        if !(k.is_finite() && k > 0.0) {
            continue;
        }
        gamma[i] = k;
        if flux {
            b[i] = fq[i] / k;
        }
    }
    dev.scatter(f.gamma, &fcs, &gamma)?;
    dev.scatter(f.bc_b, &fbs, &b)
}

/// The convection conditions h (T_amb - T_b) = k (T_b - T_P)/d_n with the
/// final face conductivity of the iteration (after the turbulent one and
/// the wall function): T_b = a T_P + b.
fn convection_faces(
    dev: &mut dyn FlowDevice,
    e: &EnergyField,
    bc_a: Buf,
    bc_b: Buf,
    gamma: Buf,
    xf: &[[f64; 3]],
    t: f64,
) -> Result<()> {
    if e.radiation_walls.is_empty() && !e.conds.iter().any(|c| matches!(c, ECond::Convection(..))) {
        return Ok(());
    }
    let ni = e.neighbour.len();
    // the conductivity of the boundary faces alone (D498 stage D)
    let faces: Vec<u32> = (ni..e.owner.len()).map(|f| f as u32).collect();
    let g = dev.gather(gamma, &faces)?;
    let mut a = dev.download(bc_a)?;
    let mut b = dev.download(bc_b)?;
    for (fb, c) in e.conds.iter().enumerate() {
        if let ECond::Convection(h, ta) = c {
            let kd = g[fb] / e.dn[fb];
            let h = h.at(xf[fb], t);
            a[fb] = kd / (kd + h);
            b[fb] = h * ta.at(xf[fb], t) / (kd + h);
        }
    }
    // the net radiative flux of a wall, q = c − h_r T_b (BFB-3a), in the
    // surface balance k/d (T_b − T_P) = q_wall(T_b) + c − h_r T_b with the
    // wall's own condition q_wall: adiabatic 0, a flux q₀, a convection
    // condition h (T_amb − T_b)
    for &(fb, h_r, c, _) in &e.radiation_walls {
        let kd = g[fb] / e.dn[fb];
        let (h, s) = match &e.conds[fb] {
            ECond::Temperature(_) => continue,
            ECond::Zero => (0.0, 0.0),
            ECond::Flux(v) => (0.0, v.at(xf[fb], t)),
            ECond::Convection(h, ta) => {
                let h = h.at(xf[fb], t);
                (h, h * ta.at(xf[fb], t))
            }
        };
        let den = kd + h + h_r;
        if den > 0.0 {
            a[fb] = kd / den;
            b[fb] = (s + c) / den;
        }
    }
    dev.upload(bc_a, &a)?;
    dev.upload(bc_b, &b)?;
    Ok(())
}

/// A scalar on a heat-flux pair: the pair, Δ and the bulk values on side
/// `a` and side `b`.
pub type PeriodicBulk = (usize, f64, f64, f64);

/// The bulk (mixing-cup) value Σ ṁ_f φ_f / Σ ṁ_f over the faces of side
/// `b` of a heat-flux pair and Σ ṁ_f: φ_f the mean of the values
/// reconstructed with the gradients from the owner and from the cell
/// across (seen with the jump +Δ), second order also on skewed faces.
fn bulk_of(
    dev: &mut dyn FlowDevice,
    phi: Buf,
    grad: Buf3,
    mass_flux: Buf,
    hf: &HeatFlux,
) -> Result<(f64, f64)> {
    let po = dev.gather(phi, &hf.owners)?;
    let pn = dev.gather(phi, &hf.across)?;
    let m = dev.gather(mass_flux, &hf.faces)?;
    let mut go = Vec::new();
    let mut gn = Vec::new();
    for g in grad.all() {
        go.push(dev.gather(g, &hf.owners)?);
        gn.push(dev.gather(g, &hf.across)?);
    }
    let (mut num, mut den) = (0.0, 0.0);
    for i in 0..m.len() {
        let (dxo, dxn) = hf.to_face[i];
        let fo = po[i] + (0..3).map(|d| go[d][i] * dxo[d]).sum::<f64>();
        let fnb = pn[i] + hf.delta + (0..3).map(|d| gn[d][i] * dxn[d]).sum::<f64>();
        let pf = 0.5 * (fo + fnb);
        num += m[i] * pf;
        den += m[i];
    }
    Ok((num / den, den))
}

/// BDF coefficients of the scalars for a step: BDF2 with ω = Δt/Δt_prev
/// when `second`, else BDF1.
pub fn bdf(second: bool, omega: f64) -> [f64; 3] {
    if second {
        [
            (1.0 + 2.0 * omega) / (1.0 + omega),
            -(1.0 + omega),
            omega * omega / (1.0 + omega),
        ]
    } else {
        [1.0, -1.0, 0.0]
    }
}

/// Adds the passive scalars of `case` to the flow solver `fl` (no-op
/// without `[scalars]`); call before loading a restart.
pub fn attach(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<()> {
    if case.scalars.is_empty() && case.energy.is_none() && case.species.is_none() {
        return Ok(());
    }
    // conjugate heat transfer: the energy equation on the full mesh
    if let Some(v) = &case.fluid_view {
        return crate::cht::attach(fl, v.clone());
    }
    let env = case.env()?;
    let transient = case.time.is_some();
    let (scalars, tables) = crate::species::scalar_sections(case)?;
    let mut s = Scalars::new(
        fl.dev.as_mut(),
        mesh,
        geo,
        &fl.disc,
        fl.phys.rho,
        &scalars,
        &tables,
        &case.boundary,
        &case.solver.scalar,
        &env,
        case.energy.is_some(),
        transient,
    )?;
    s.add_energy(fl.dev.as_mut(), mesh, geo, &fl.disc, case, &env, transient)?;
    s.add_species(fl.dev.as_mut(), &fl.disc, case, fl.phys.rho)?;
    for f in &mut s.fields {
        f.first_order = crate::fog::is_fog_field(case, &f.name);
    }
    fl.add_scalars(s);
    // thermal radiation without solid regions (BFB-3a, D460)
    crate::radiation::OwnMesh::attach(fl, case, mesh, geo)
}

/// Recomputes the mixture of a species case (SF1) from the current mass
/// fractions and temperature: the face diffusivities ρ D_i of the species
/// fields and, with `properties = "mixture"`, c_p, λ and μ of the energy
/// equation.
fn refresh_species(
    dev: &mut dyn FlowDevice,
    sp: Option<&mut crate::species::Link>,
    fields: &mut [Field],
) -> Result<()> {
    let Some(sp) = sp else { return Ok(()) };
    let mut y = Vec::with_capacity(sp.fields.len());
    let mut yb = Vec::with_capacity(sp.fields.len());
    let bvals = |dev: &mut dyn FlowDevice, f: &Field, v: &[f64], owner: &dyn Fn(usize) -> usize| {
        let a = dev.download(f.bc_a)?;
        let b = dev.download(f.bc_b)?;
        Ok::<_, anyhow::Error>(
            (0..a.len())
                .map(|fb| a[fb] * v[owner(fb)] + b[fb])
                .collect::<Vec<f64>>(),
        )
    };
    let owner = |fb: usize| sp.boundary_owner(fb);
    for &i in &sp.fields {
        let f = &fields[i];
        let v = dev.download_with_halo(f.phi)?;
        yb.push(bvals(dev, f, &v, &owner)?);
        y.push(v);
    }
    let temp = match fields.iter().find(|f| f.energy.is_some()) {
        Some(f) => {
            let v = dev.download_with_halo(f.phi)?;
            let b = bvals(dev, f, &v, &owner)?;
            Some((v, b))
        }
        None => None,
    };
    sp.compute(
        &y,
        &yb,
        temp.as_ref().map(|(a, b)| (a.as_slice(), b.as_slice())),
    );
    for (k, &i) in sp.fields.iter().enumerate() {
        let g = sp.gamma(k);
        dev.upload(fields[i].gamma, &g)?;
        dev.upload(fields[i].turb.gamma0, &g)?;
    }
    if sp.properties() == crate::species::PropertyModel::Mixture
        && let Some(e) = fields.iter_mut().find_map(|f| f.energy.as_deref_mut())
    {
        e.mixture = Some(MixtureProps {
            cp_cell: sp.cell.iter().map(|m| m.cp).collect(),
            cp_face: sp.face.iter().map(|m| m.cp).collect(),
            k_face: sp.face.iter().map(|m| m.conductivity).collect(),
            mu_face: sp.face.iter().map(|m| m.viscosity).collect(),
        });
    }
    Ok(())
}

impl Scalars {
    /// Adds the species of `case` (stage SF1), whose mass fractions are
    /// among the scalars, and computes the start mixture.
    pub fn add_species(
        &mut self,
        dev: &mut dyn FlowDevice,
        disc: &Discretisation,
        case: &crate::case::FlowCase,
        rho: f64,
    ) -> Result<()> {
        let Some(s) = &case.species else {
            return Ok(());
        };
        let res = crate::species::Resolved::of(s)?;
        let fields = res
            .transported()
            .iter()
            .map(|n| {
                let name = crate::species::field_name(n);
                self.fields
                    .iter()
                    .position(|f| f.name == name)
                    .ok_or_else(|| anyhow::anyhow!("species field {name} missing"))
            })
            .collect::<Result<Vec<_>>>()?;
        let p = case.properties()?;
        let mu = p.fluid.viscosity.value.constant().unwrap_or(f64::NAN);
        let t_fluid = case.fluid.conditions().temperature;
        let (k, cp) = match self.fields.iter().find_map(|f| f.energy.as_deref()) {
            Some(e) => {
                let m = &e.mats[0];
                (m.k.at(m.t_ref), m.cp.at(m.t_ref))
            }
            None => (f64::NAN, f64::NAN),
        };
        let m_fluid = if crate::density::wanted(case) {
            crate::species::fluid_molar_mass(case)?
        } else {
            None
        };
        let _ = rho;
        let mut link = crate::species::Link::new(res, fields, disc, t_fluid, (mu, k, cp), m_fluid);
        link.pressure = case.fluid.conditions().pressure;
        if let Some(real) = link.res.real.as_mut() {
            real.pressure = link.pressure;
        }
        if link.mixture_averaged() {
            self.extra_su = Some(dev.alloc(self.nc)?);
        }
        self.species = Some(Box::new(link));
        refresh_species(dev, self.species.as_deref_mut(), &mut self.fields)
    }

    /// The face viscosity of the last mixture of a species case with
    /// mixture properties (SF1): what the next momentum solve takes.
    pub fn species_viscosity(&self) -> Option<Vec<f64>> {
        let sp = self.species.as_deref()?;
        (sp.properties() == crate::species::PropertyModel::Mixture)
            .then(|| sp.face.iter().map(|m| m.viscosity).collect())
    }

    /// The species of the case, if it has any.
    pub fn species(&self) -> Option<&crate::species::Link> {
        self.species.as_deref()
    }

    /// Whether a passive scalar is transported (not the energy equation,
    /// not a species mass fraction).
    pub fn has_passive(&self) -> bool {
        let species = self
            .species
            .as_deref()
            .map_or(&[][..], |s| s.fields.as_slice());
        self.fields
            .iter()
            .enumerate()
            .any(|(i, f)| f.energy.is_none() && !species.contains(&i))
    }

    /// The factor M/M_fluid of the density per cell and per boundary face
    /// of a species mixture with a variable density (SF1).
    pub fn species_molar_factor(&self) -> Option<(Vec<f64>, Vec<f64>)> {
        self.species.as_deref().and_then(|s| s.molar_factor())
    }

    /// The fields of the transported species for the ledger: per species
    /// the cell values, the boundary coefficients, ρΓ per face and the
    /// outflow reconstruction (gradient, limiter, weights).
    #[allow(clippy::type_complexity)]
    pub fn species_host(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Vec<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Outflow)>> {
        let Some(sp) = self.species.as_deref() else {
            return Ok(Vec::new());
        };
        let mut out = Vec::new();
        for &i in &sp.fields {
            let f = &self.fields[i];
            let s = &f.settings;
            let blend = if s.scheme == Scheme::Upwind { 0.0 } else { 1.0 };
            let central = if s.scheme == Scheme::Central {
                s.central_blending
            } else {
                0.0
            };
            // the diffusivity the rows took (see `gamma_used`)
            let gamma = match self.gamma_used.get(&i) {
                Some(g) => g.clone(),
                None => dev.download(f.gamma)?,
            };
            out.push((
                dev.download(f.phi)?,
                dev.download(f.bc_a)?,
                dev.download(f.bc_b)?,
                gamma,
                Outflow {
                    grad: [
                        dev.download(f.grad.x)?,
                        dev.download(f.grad.y)?,
                        dev.download(f.grad.z)?,
                    ],
                    psi: dev.download(f.psi)?,
                    linear: if central > 0.0 {
                        (1.0 - central) * blend
                    } else {
                        blend
                    },
                    central,
                },
            ));
        }
        Ok(out)
    }

    /// The time terms of the last step (a₀, a₁, a₂, Δt) and φⁿ, φⁿ⁻¹ of the
    /// transported species, for the storage of the ledger.
    #[allow(clippy::type_complexity)]
    pub fn species_old(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Option<(StepTime, Vec<(Vec<f64>, Vec<f64>)>)>> {
        let (Some(sp), Some(st)) = (self.species.as_deref(), self.last_step) else {
            return Ok(None);
        };
        let mut v = Vec::new();
        for &i in &sp.fields {
            let Some((o1, o2, _)) = self.fields[i].old else {
                return Ok(None);
            };
            v.push((dev.download(o1)?, dev.download(o2)?));
        }
        Ok(Some((st, v)))
    }

    /// The bounds [lo, hi] of the bounded BDF2 (D28 (1)) of each
    /// transported species, in the order of the mixture: a cell whose
    /// second-order old value leaves them takes that step at first order,
    /// and the ledger takes the storage of that cell the same way.
    pub fn species_bounds(&self) -> Vec<(f64, f64)> {
        self.species.as_deref().map_or_else(Vec::new, |sp| {
            sp.fields.iter().map(|&i| self.fields[i].bounds).collect()
        })
    }
}

/// The outflow face values of the energy equation's convection scheme
/// (`Scalars::energy_outflow`).
pub struct Outflow {
    grad: [Vec<f64>; 3],
    psi: Vec<f64>,
    linear: f64,
    central: f64,
}

impl Outflow {
    /// The arrays of this rank's part gathered into the order of the whole
    /// mesh (a run on ranks, MPI step W7). Collective.
    pub(crate) fn gather(&mut self, g: &mut crate::ranks::Fields<'_>) -> Result<()> {
        use crate::restart::FieldMap as _;
        for gr in &mut self.grad {
            *gr = g.cells(gr)?;
        }
        self.psi = g.cells(&self.psi)?;
        Ok(())
    }

    /// The value carried out through boundary face `f` of cell `o` with
    /// the boundary value `tb`.
    pub fn at(&self, geo: &Geometry, f: usize, o: usize, tp: f64, tb: f64) -> f64 {
        let (xf, xc) = (geo.face_centroid[f], geo.cell_centroid[o]);
        self.along([0, 1, 2].map(|d| xf[d] - xc[d]), o, tp, tb)
    }

    /// [`Outflow::at`] a face at `r` from the centroid of its cell `o`.
    pub fn along(&self, r: [f64; 3], o: usize, tp: f64, tb: f64) -> f64 {
        let r: f64 = (0..3).map(|d| self.grad[d][o] * r[d]).sum();
        tp + self.linear * self.psi[o] * r + self.central * (tb - tp)
    }
}

/// A scalar on one boundary, for the report.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct ScalarBoundarySummary {
    /// Boundary name.
    pub boundary: String,
    /// Area-weighted mean of the face values.
    pub mean: f64,
    /// Mean weighted with the mass flux through the faces (the mixed-mean
    /// or bulk value), where mass crosses the boundary.
    pub mixed_mean: Option<f64>,
    /// Area-weighted mean diffusive flux into the domain, Γ ∂φ/∂n (the unit
    /// of the scalar times m/s); of the temperature: the heat flux k ∂T/∂n
    /// into the domain (W/m²).
    pub flux: f64,
    /// The temperature: the heat flow by conduction into the domain (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub heat_flow: Option<f64>,
    /// The temperature: the sensible enthalpy the flow carries into the
    /// domain, −Σ ṁ_f h_s(T_f) (W), where mass crosses the boundary.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub enthalpy_flow: Option<f64>,
    /// An interface between two regions of a conjugate case, not a boundary
    /// of the domain: the regions `[into, from]`, `heat_flow` going into
    /// the first. The energy ledger books it as an internal exchange, which
    /// cancels in the domain balance.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub interface: Option<[String; 2]>,
}

/// The power thermal radiation takes out of the domain through one
/// boundary (RA1).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct RadiationOut {
    /// The boundary: an opening or a wall at a fixed temperature.
    pub boundary: String,
    /// The power that leaves (W).
    pub power: f64,
}

/// The enthalpy a periodic pair in the heat-flux mode carries into the
/// domain: the stream enters side `a` with the bulk temperature of side `b`
/// plus the jump, −ṁ c_p Δ = −Q (W, D109 (1)).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct PeriodicHeat {
    /// The pair, `<a>–<b>`.
    pub pair: String,
    /// The enthalpy carried into the domain (W).
    pub enthalpy_flow: f64,
}

/// The figures of a dryer ([`crate::moisture`]): what the moist matrices
/// give the gas and what it costs the gas.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct DryerSummary {
    /// The liquid evaporated into the gas (kg/h; negative: condensed).
    pub evaporation_kg_h: f64,
    /// The latent heat into the matrices (W; negative while drying).
    pub latent_w: f64,
    /// The sensible enthalpy the gas brings in and does not take out,
    /// the convection of the balance (W): the heat the air gives up.
    pub air_heat_w: f64,
    /// `air_heat_w` per kg evaporated (kJ/kg), with evaporation.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub specific_energy_kj_kg: Option<f64>,
    /// The latent heat over the heat the air gives up, with evaporation and
    /// heat from the air.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub thermal_efficiency: Option<f64>,
    /// The air that leaves the dryer, at the outlet that carries the most
    /// mass out (`crate::moisture::outlet_air`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub outlet: Option<OutletAir>,
}

/// The state of the air at an outlet of a dryer: the mixed-mean
/// temperature and vapour mass fraction of the boundary, and their humid
/// state ([`foehncraft_kernels::humid`]).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct OutletAir {
    /// The outlet.
    pub boundary: String,
    /// Mixed-mean temperature (K).
    pub temperature: f64,
    /// Mixed-mean vapour mass fraction.
    pub vapour_fraction: f64,
    /// Relative humidity (−, 1 = 100 %).
    pub relative_humidity: f64,
    /// Dew point (K).
    pub dew_point: f64,
    /// Thermodynamic wet bulb (K).
    pub wet_bulb: f64,
    /// Humidity ratio (kg vapour per kg of the gas without it).
    pub humidity_ratio: f64,
}

/// The volume terms of the energy equation per region (W), see
/// [`Scalars::energy_volume_by_region`].
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct RegionVolume {
    pub source: Vec<f64>,
    pub radiation: Option<Vec<f64>>,
    pub phase_change: Option<Vec<f64>>,
    pub spray: Option<Vec<f64>>,
    /// Of `source`, the heat release of the reactions.
    pub reaction: Option<Vec<f64>>,
}

/// The heat flows of one boundary into one region (W).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct RegionBoundaryHeat {
    /// The boundary.
    pub boundary: String,
    /// Conduction into the region through the faces of the boundary that
    /// belong to its cells.
    pub conduction: f64,
    /// The enthalpy the flow carries into the region there.
    pub enthalpy: f64,
}

/// The heat balance of one region of a case with several regions (a
/// conjugate case): its boundaries, volume terms and storage; its
/// interfaces are the rows of the temperature summary with `interface`
/// set. The first-law summary closes it per region.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct RegionBalance {
    /// The region (`fluid` first, as [`EnergyBalance::storage_regions`]).
    pub region: String,
    /// The boundaries with faces on the region's cells.
    pub boundaries: Vec<RegionBoundaryHeat>,
    /// The streams of periodic pairs in the heat-flux mode (W).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub periodic: Vec<PeriodicHeat>,
    /// The heat sources q''' + Φ (reactions included) in its cells (W).
    pub source: f64,
    /// Of `source`, the heat release of the reactions of a reacting flow
    /// in its cells (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reaction: Option<f64>,
    /// Thermal radiation into its cells, net (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub radiation: Option<f64>,
    /// The latent heat of a volume-of-fluid case in its cells (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub phase_change: Option<f64>,
    /// The heat a two-way coupled spray gives its cells (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spray: Option<f64>,
    /// The matrix of a porous region (`<region> matrix`): the heat from
    /// its gas, Σ h a V (T_g − T_s) (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gas_heat: Option<f64>,
    /// The matrix of a moist porous region: the latent heat into it (W,
    /// negative while it dries).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub latent: Option<f64>,
    /// The matrix of a porous region in contact with solid regions
    /// (D274): the heat from those solids into it (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub solid_heat: Option<f64>,
    /// The heat stored in the last time step (W), zero in a steady run.
    pub storage: f64,
}

/// The heat balance of the energy equation over the domain (stage 7a1).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct EnergyBalance {
    /// Conduction into the domain through the boundaries (W).
    pub conduction: f64,
    /// Enthalpy carried into the domain by the flow (W).
    pub convection: f64,
    /// The heat sources q''' + Φ over the volume (W), the heat release
    /// of reactions included.
    pub source: f64,
    /// Of `source`, the heat release of the reactions of a reacting flow
    /// (W, SF2b/SF3); the first-law summary lists it as its own row. With
    /// `properties = "mixture"` the heat of reaction at the standard state,
    /// −Σ h°_f,i ω_i V, which the boundary flows of the mixture's sensible
    /// enthalpy balance.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reaction: Option<f64>,
    /// With `properties = "mixture"`: the heat release the energy rows
    /// take, −Σ h_i(T) ω_i V (W); the T-form of the energy equation, which
    /// differs from `reaction` by Σ h_s,i ω_i V.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reaction_energy_rows: Option<f64>,
    /// The heat stored in the last time step (W), transient runs (stage
    /// 7d6).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub storage: Option<f64>,
    /// The stored heat per region (`fluid` first, then the solid regions).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub storage_regions: Vec<RegionHeat>,
    /// The heat the true ρ c_p of accelerated solids would have stored in
    /// addition (W, D213), when a region is accelerated: conduction +
    /// convection + source − storage − inertia_scaling is the balance of
    /// the true solids, which the accelerated run does not close.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub inertia_scaling: Option<f64>,
    /// The heat into the cells held at fixed temperatures (W, D204): the
    /// solids in a fluid phase of the cycle-averaged loop, the fluid in its
    /// solid phase (their heat flows in through faces and boundaries and
    /// their sources, and is not stored).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub held: Option<f64>,
    /// The heat into the solids from outside the model in the solid phase
    /// of the cycle-averaged loop (W, D204): through the Robin conditions,
    /// or the defect of the mean-flow model.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub robin: Option<f64>,
    /// The heat a two-way coupled spray gives the gas (W, SP2b); the
    /// ledger books it as the spray's exchange pair, not as a term of this
    /// balance.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spray: Option<f64>,
    /// The heat of the moist porous matrices (W, [`crate::moisture`]): the
    /// latent heat into the matrices (negative while they dry) plus what
    /// the vapour brings the gas.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub moisture: Option<f64>,
    /// The heat of the volume sources (W, step 35, BFB-4a): the sensible
    /// enthalpy their mass brings (or takes where it leaves), their heat
    /// and their exchange.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub volume_sources: Option<f64>,
    /// Of `storage`, the latent heat of melting materials (W, step 41;
    /// positive while they melt).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub latent_storage: Option<f64>,
    /// The solid and the liquid of every region that melts (step 41).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub melting: Vec<crate::melting::RegionMelt>,
    /// The enthalpy (W, ≤ 0 above the reference temperature) of the fog
    /// liquid that left the gas in the last step: to the walls (`[fog.drift]`,
    /// C8) and to the parcels of a spray (C3).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fog: Option<f64>,
    /// The figures of a dryer with moist porous matrices.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dryer: Option<DryerSummary>,
    /// The heat of the phase change of a volume-of-fluid case (W, MP2;
    /// negative where liquid evaporates): the latent heat the interface
    /// cells give up.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub phase_change: Option<f64>,
    /// The heat thermal radiation puts into the mesh (W, R1b): minus what
    /// leaves through open boundaries and fixed-temperature walls.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub radiation: Option<f64>,
    /// Of `radiation`, what leaves by boundary (W, RA1): through openings
    /// and into walls at a fixed temperature (positive out of the domain).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub radiation_out: Vec<RadiationOut>,
    /// Per periodic pair in the heat-flux mode, the enthalpy it carries
    /// into the domain (W, in `convection`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub periodic: Vec<PeriodicHeat>,
    /// Per region of a case with several regions (a conjugate case, one
    /// rank, no held cells, porous matrices or cycle loop): the region's
    /// heat balance; empty otherwise.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub regions: Vec<RegionBalance>,
    /// What each fluid part carries through its open boundaries, for
    /// `[[output.exchangers]]` ([`crate::exchanger`]); empty without.
    #[serde(skip)]
    pub streams: Vec<crate::exchanger::StreamFlow>,
    /// The all-speed form (step 33, stage AS4; one rank): what the source
    /// of the total energy, a part of `source`, is made of. With it the
    /// heat balance reads as the first law of the total energy.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub total_energy: Option<TotalEnergyBalance>,
    /// The low-Mach form of a closed volume in a time step (one rank):
    /// what the pressure work V dp₀/dt, a part of `source`, is made of.
    /// With it the heat balance reads as the first law of the internal
    /// energy, with the work of the moving walls.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub compression: Option<CompressionWork>,
    /// The heat that crystals and curing set free in the last step (W;
    /// volume of fluid).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub released: Option<f64>,
    /// Two fluids: the heat (W, from 298.15 K on) of the volume that came
    /// into the cells other than through their faces, negative where a
    /// phase gives up volume: gas through venting walls, melt that shrinks
    /// or gives way to the pressure.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub volume_heat: Option<f64>,
    /// conduction + convection + source − storage (W): zero in a
    /// converged steady run and in every converged time step.
    pub imbalance: f64,
    /// |imbalance| over the largest single heat flow of a boundary, the
    /// source or the storage.
    pub relative: f64,
    /// The porous regions with two temperatures (D271).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub porous: Vec<crate::porous_energy::PorousHeat>,
}

/// What the heat balance of two fluids needs of the last solve
/// ([`Scalars::two_fluid_heat`]).
struct TwoFluidHeat {
    /// ρ c_p per own cell at level n + 1 (J/(m³ K)).
    now: Vec<f64>,
    /// ρ c_p per own cell at level n.
    before: Vec<f64>,
    /// The heat capacity flux ṁ c_p per face (W/K).
    flux: Vec<f64>,
}

/// The source of the total energy of the all-speed form in the heat
/// balance (step 33, stage AS4), by its parts (W; those of the last outer
/// iteration, [`crate::compressible::EnergyParts`]). With the continuity
/// closed in every cell
///
/// ```text
/// source = pressure_storage − kinetic_storage + enthalpy_levels
///          − departure_storage
///          + Σ (wall_work + kinetic_flow + viscous_work + departure_flow) ,
/// ```
///
/// (the departures of a real gas, stage AS4b, zero for an ideal gas)
///
/// so that the heat balance conduction + convection + source = storage is
/// the first law of the total energy Σ V (ρ (h_s + ½|u|²) − p): its change
/// is what conduction, the flow (enthalpy and kinetic energy) and the work
/// on the boundaries bring.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct TotalEnergyBalance {
    /// The source of the total energy in the temperature equation, Σ q V.
    pub source: f64,
    /// Σ |q V| over the cells: what they exchange between the enthalpy,
    /// the kinetic energy and pV (in a sound wave the sums over the domain
    /// cancel; this is the size of what cancels). The first-law summary
    /// measures its balance against it.
    pub exchange: f64,
    /// d(pV)/dt of the domain, with the absolute pressure and the weights
    /// of the time scheme (zero in a steady run).
    pub pressure_storage: f64,
    /// The change of the kinetic energy, d(ρ V ½|u|²)/dt.
    pub kinetic_storage: f64,
    /// What the storage of the heat balance (M dh/dt + h dM/dt) is above
    /// d(M h)/dt with the weights of the time scheme.
    pub enthalpy_levels: f64,
    /// A real gas (stage AS4b): the storage of the departure of the
    /// enthalpy from the ideal gas, d(M (h − h^ig))/dt (zero for an ideal
    /// gas and in a steady run).
    #[serde(skip_serializing_if = "is_zero")]
    pub departure_storage: f64,
    /// The boundaries with a part that is not zero.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub boundaries: Vec<TotalEnergyBoundary>,
}

/// The pressure work V dp₀/dt of a closed volume of the low-Mach form in
/// the heat balance, taken apart (W, a time step with the coefficients
/// (a₀, −a₁, −a₂) and Δt of the step; one rank). With p₀ and V of the
/// levels n+1, n, n−1 and δV_bᵏ the volume a boundary sweeps in the step
/// to level k,
///
/// ```text
/// V dp₀/dt = d(p₀V)/dt + Σ_b W_b ,
/// d(p₀V)/dt = (a₀ p₀ⁿ⁺¹ Vⁿ⁺¹ − a₁ p₀ⁿ Vⁿ − a₂ p₀ⁿ⁻¹ Vⁿ⁻¹)/Δt ,
/// W_b = −((a₁ p₀ⁿ + a₂ p₀ⁿ⁻¹) δV_bⁿ⁺¹ + a₂ p₀ⁿ⁻¹ δV_bⁿ)/Δt ,
/// ```
///
/// exact for the discrete equations wherever the swept volumes add up to
/// the change of the volume (the space conservation law of the deforming
/// mesh). W_b is the work of p₀ on the moving wall b, −p₀ dV_b/dt with the
/// pressures of the old levels that the time scheme weighs; with a
/// constant p₀ it is −p₀ Ḟ_b. So the heat balance in enthalpy, whose
/// heat sources hold V dp₀/dt, reads as the first law of the internal
/// energy U = H − p₀V of the gas: dU/dt = heat + Σ_b W_b.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct CompressionWork {
    /// Σ V dp₀/dt over the fluid cells, the part of the heat sources.
    pub power: f64,
    /// d(p₀V)/dt of the gas with the weights of the time scheme.
    pub pressure_storage: f64,
    /// The boundaries whose faces sweep a volume.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub boundaries: Vec<WallWork>,
}

/// The work of p₀ on one moving boundary (W, into the gas).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct WallWork {
    /// The boundary.
    pub boundary: String,
    /// W_b of [`CompressionWork`].
    pub work: f64,
}

impl CompressionWork {
    /// The parts of the pressure work `power` (W) of the gas of the cells
    /// `vol` (the fluid cells; all cells of the mesh) with dp₀/dt `dp` of
    /// the heat sources, the old levels of p₀ `p_old` (n, n−1), the
    /// coefficients `a` and the step `dt`; `grid` the deforming mesh, if
    /// any (its swept volumes and old cell volumes).
    pub(crate) fn of(
        (dp, power): (f64, f64),
        p_old: [f64; 2],
        (a, dt): ([f64; 3], f64),
        vol: &[f64],
        grid: Option<&crate::motion::Grid>,
        mesh: &Mesh,
    ) -> Self {
        // p₀ of the new level as the heat sources had it
        let p_new = (dp * dt + a[1] * p_old[0] + a[2] * p_old[1]) / a[0];
        let v_new = vol.iter().exact_sum();
        let (v_n, v_n1) = match grid {
            Some(g) => {
                let [o1, o2] = g.old_volumes();
                (
                    o1[..vol.len()].iter().exact_sum(),
                    o2[..vol.len()].iter().exact_sum(),
                )
            }
            None => (v_new, v_new),
        };
        let mut terms = vec![a[0] * p_new * v_new, -a[1] * p_old[0] * v_n];
        if a[2] != 0.0 {
            terms.push(-a[2] * p_old[1] * v_n1);
        }
        let pressure_storage = terms.iter().exact_sum() / dt;
        let mut boundaries = Vec::new();
        if let Some(g) = grid {
            boundaries = Self::walls(&g.pressure_work(a, dt, |_| p_old), mesh);
        }
        Self {
            power,
            pressure_storage,
            boundaries,
        }
    }

    /// The work `w` of the faces summed over the boundaries that sweep a
    /// volume.
    fn walls(w: &[f64], mesh: &Mesh) -> Vec<WallWork> {
        let mut boundaries = Vec::new();
        for b in &mesh.boundaries {
            let r = b.start..b.start + b.len;
            if w.len() < r.end || w[r.clone()].iter().all(|x| *x == 0.0) {
                continue;
            }
            boundaries.push(WallWork {
                boundary: b.name.clone(),
                work: w[r].iter().exact_sum(),
            });
        }
        boundaries
    }

    /// As [`CompressionWork::of`] where every closed part of the domain has
    /// a p₀ of its own (`levels` of a cell: n + 1, n, n − 1; `None` in an
    /// open part, whose p₀ is constant): the sums over the closed parts.
    pub(crate) fn of_parts(
        power: f64,
        levels: impl Fn(usize) -> Option<[f64; 3]>,
        (a, dt): ([f64; 3], f64),
        disc: &Discretisation,
        grid: Option<&crate::motion::Grid>,
        mesh: &Mesh,
    ) -> Self {
        let vol = &disc.cell_volume[..disc.n_cells];
        let old = grid.map(|g| g.old_volumes());
        let mut terms = Vec::new();
        for (c, &v) in vol.iter().enumerate() {
            let Some(p) = levels(c) else { continue };
            let [v1, v2] = old.map_or([v, v], |o| [o[0][c], o[1][c]]);
            terms.push(a[0] * p[0] * v);
            terms.push(-a[1] * p[1] * v1);
            if a[2] != 0.0 {
                terms.push(-a[2] * p[2] * v2);
            }
        }
        Self {
            power,
            pressure_storage: terms.iter().exact_sum() / dt,
            boundaries: grid.map_or(Vec::new(), |g| {
                let w = g.pressure_work(a, dt, |f| {
                    levels(disc.owner[f] as usize).map_or([0.0; 2], |p| [p[1], p[2]])
                });
                Self::walls(&w, mesh)
            }),
        }
    }
}

/// The parts of [`TotalEnergyBalance`] of one boundary (W, into the gas).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct TotalEnergyBoundary {
    /// The boundary.
    pub boundary: String,
    /// The work of the pressure on the faces that move with the mesh,
    /// −Σ p Ḟ_f with the absolute pressure (a piston; zero on a boundary
    /// at rest).
    pub wall_work: f64,
    /// The kinetic energy the flow carries in.
    pub kinetic_flow: f64,
    /// The work of the viscous stress on the boundary velocity (a wall
    /// that slides or moves).
    pub viscous_work: f64,
    /// A real gas (stage AS4b): the departure of the enthalpy from the
    /// ideal gas that the flow carries in.
    #[serde(skip_serializing_if = "is_zero")]
    pub departure_flow: f64,
}

impl TotalEnergyBalance {
    /// The parts `p` of the solver on `mesh` (one rank), per boundary.
    pub(crate) fn of(p: &crate::compressible::EnergyParts, mesh: &Mesh) -> Option<Self> {
        let ni = mesh.n_interior_faces();
        let nb = mesh.n_faces() - ni;
        if p.wall_work.len() != nb || p.kinetic_flow.len() != nb || p.viscous_work.len() != nb {
            return None;
        }
        let mut boundaries = Vec::new();
        for b in &mesh.boundaries {
            let r = b.start - ni..b.start + b.len - ni;
            let sum = |v: &[f64]| v[r.clone()].iter().exact_sum();
            let row = TotalEnergyBoundary {
                boundary: b.name.clone(),
                wall_work: sum(&p.wall_work),
                kinetic_flow: sum(&p.kinetic_flow),
                viscous_work: sum(&p.viscous_work),
                departure_flow: if p.departure_flow.len() == nb {
                    sum(&p.departure_flow)
                } else {
                    0.0
                },
            };
            if row.wall_work != 0.0
                || row.kinetic_flow != 0.0
                || row.viscous_work != 0.0
                || row.departure_flow != 0.0
            {
                boundaries.push(row);
            }
        }
        Some(Self {
            source: p.source,
            exchange: p.exchange,
            pressure_storage: p.pressure_storage,
            kinetic_storage: p.kinetic_storage,
            enthalpy_levels: p.enthalpy_levels,
            departure_storage: p.departure_storage,
            boundaries,
        })
    }
}

/// The heat stored in a region in the last time step (stage 7d6).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct RegionHeat {
    /// The region (`fluid` or a solid region).
    pub region: String,
    /// The heat stored (W), with the heat capacity the equation was solved
    /// with.
    pub storage: f64,
    /// The heat the true ρ c_p would have stored in addition (W): (1 − f)
    /// times the true storage, zero without a thermal acceleration (D213).
    /// storage + inertia_scaling is the true storage.
    #[serde(skip_serializing_if = "is_zero")]
    pub inertia_scaling: f64,
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// A scalar in the report of a solve.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct ScalarSummary {
    /// Name.
    pub name: String,
    /// Smallest cell value.
    pub min: f64,
    /// Largest cell value.
    pub max: f64,
    /// `bounds` of the scalar, if set.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bounds: Option<[f64; 2]>,
    /// Mesh size h (as the velocity errors).
    pub h: f64,
    /// Volume-weighted L2 error against `exact` (absolute).
    pub l2: Option<f64>,
    /// Largest error at a cell centroid against `exact` (absolute).
    pub linf: Option<f64>,
    /// Per boundary.
    pub boundaries: Vec<ScalarBoundarySummary>,
    /// The temperature of the energy equation: the heat balance.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub energy: Option<EnergyBalance>,
}

/// The scalars of `fl` for the report, at time `t` (for the exact
/// solutions); `dim` is 2 for a mesh one cell layer thick.
pub fn summaries(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    dim: u8,
    t: f64,
) -> Result<Vec<ScalarSummary>> {
    summaries_on(fl, case, mesh, geo, dim, t, None)
}

/// [`summaries`] of a run on ranks (MPI step W7): `mesh` and `geo` are
/// those of the whole mesh, every array of this rank's part is gathered
/// into the order of the whole mesh and summed there by the code of one
/// rank, so the summary is bitwise that of one rank. Collective on ranks.
pub(crate) fn summaries_on(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    dim: u8,
    t: f64,
    on: Option<&crate::ranks::OnRanks>,
) -> Result<Vec<ScalarSummary>> {
    if fl.cht.is_some() {
        return crate::cht::summaries(fl, dim, t);
    }
    let Some(sc) = fl.scalars.as_ref() else {
        return Ok(Vec::new());
    };
    // on ranks: the arrays in the order of the whole mesh, its
    // discretisation
    let mut g = on.map(crate::ranks::OnRanks::fields);
    let disc = on.map_or(&fl.disc, |o| &o.disc);
    if on.is_some() {
        let held = sc.energy_held().is_some();
        let unsupported = sc.energy_boundary_cross().is_some()
            || held
            || sc.energy_extra_total().is_some()
            || sc.porous_matrix().is_some()
            || sc.fields.iter().any(|f| f.heat_flux.is_some())
            || sc
                .fields
                .iter()
                .find_map(|f| f.energy.as_deref())
                .is_some_and(|e| e.spray_heat.is_some() || e.radiation_heat.is_some());
        // the same answer on every rank: the case decides it
        anyhow::ensure!(
            !unsupported,
            "the scalar summary of orthotropic solids, held cells, porous matrices, heat-flux \
             pairs or sprays does not run on ranks yet (MPI step W7)"
        );
    }
    let mut data = sc.host_data(fl.dev.as_mut())?;
    // the latent heat of a volume-of-fluid case, summed over the ranks
    let phase = match on {
        Some(o) => sc.energy_phase_on(fl.dev.as_mut(), &o.comm)?,
        None => None,
    };
    // the heat-flux pairs: Δ and the bulk values of the level fix
    let deltas = sc.periodic_bulk(fl.dev.as_mut(), fl.f.mass_flux)?;
    let energy_pairs = sc.energy_periodic_bulk(fl.dev.as_mut())?;
    let mut m = fl.dev.download(fl.f.mass_flux)?;
    // the flow relative to a deforming mesh (stage MS0; one rank only)
    if let Some(gf) = &fl.phys.grid_flux {
        for (mf, g) in m.iter_mut().zip(gf.iter()) {
            *mf -= g;
        }
    }
    let mut heat = sc.energy_host();
    // the all-speed form (step 33, stage AS4): the parts of the source of
    // the total energy, per boundary. On ranks (stage AS4d) the sums are
    // those of all ranks already, and the parts of the boundary faces are
    // gathered into the order of the whole mesh.
    let total_energy = match fl.compressible.as_deref().and_then(|st| st.energy_parts()) {
        Some(p) => match g.as_mut() {
            Some(g) => {
                use crate::restart::FieldMap as _;
                let whole = crate::compressible::EnergyParts {
                    wall_work: g.boundary(&p.wall_work)?,
                    kinetic_flow: g.boundary(&p.kinetic_flow)?,
                    viscous_work: g.boundary(&p.viscous_work)?,
                    // (a real gas, stage AS4b)
                    departure_flow: if p.departure_flow.is_empty() {
                        Vec::new()
                    } else {
                        g.boundary(&p.departure_flow)?
                    },
                    ..p.clone()
                };
                TotalEnergyBalance::of(&whole, mesh)
            }
            None => TotalEnergyBalance::of(p, mesh),
        },
        None => None,
    };
    // the low-Mach form of a closed volume in a time step (one rank): the
    // pressure work V dp₀/dt of the heat sources, taken apart into the
    // work on the moving walls and the storage of p₀ V
    let compression = match (
        sc.energy_compression(),
        fl.density.as_deref(),
        fl.density_time,
        g.is_none() && fl.compressible.is_none(),
    ) {
        (Some((_, power)), Some(d), Some(at), true) if d.has_parts() => {
            Some(CompressionWork::of_parts(
                power,
                |c| d.part_levels(c),
                at,
                &fl.disc,
                fl.grid.as_deref(),
                mesh,
            ))
        }
        (Some(c), Some(d), Some(at), true) => Some(CompressionWork::of(
            c,
            d.p0_old(),
            at,
            &fl.disc.cell_volume[..fl.disc.n_cells],
            fl.grid.as_deref(),
            mesh,
        )),
        _ => None,
    };
    let mut reaction = sc.energy_reaction_cells();
    // a reacting mixture: the heat release at the standard state, which
    // the sensible enthalpy of the mixture at the boundaries balances (one
    // rank; on ranks the material's h_s and the energy rows' heat stay)
    let formation = match (&reaction, g.is_none()) {
        (Some(_), true) => sc.reaction_formation_cells(fl.dev.as_mut())?,
        _ => None,
    };
    let mixture_h = g.is_none();
    // the enthalpy that the diffusing species carry through the
    // boundaries (one rank, as the mixture's h_s)
    let mixture_d = match (heat.is_some(), mixture_h) {
        (true, true) => sc
            .mixture_enthalpy(fl.dev.as_mut(), false)?
            .filter(|mx| mx.diff.first().is_some_and(|d| d.len() == disc.dgeo.len())),
        _ => None,
    };
    let mut outflow = if heat.is_some() {
        sc.energy_outflow(fl.dev.as_mut())?
    } else {
        None
    };
    let mut stored = match heat {
        Some(_) if g.is_none() => sc.energy_storage(fl.dev.as_mut())?,
        _ => None,
    };
    // two fluids: the balance of ρ c_p T with the heat capacity flux
    let mut two = match heat {
        Some(_) => sc.two_fluid_heat(fl.dev.as_mut())?,
        None => None,
    };
    if let Some(g) = g.as_mut() {
        use crate::restart::FieldMap as _;
        for (_, phi, a, b, gamma) in &mut data {
            *phi = g.cells(phi)?;
            *a = g.boundary(a)?;
            *b = g.boundary(b)?;
            *gamma = g.faces(gamma)?;
        }
        m = g.faces(&m)?;
        if let Some(w) = two.as_mut() {
            w.now = g.cells(&w.now)?;
            w.before = g.cells(&w.before)?;
            w.flux = g.faces(&w.flux)?;
        }
        if let Some(((_, mat), src)) = heat.as_mut() {
            let mc: Vec<f64> = mat.iter().map(|&x| f64::from(x)).collect();
            *mat = g.cells(&mc)?.into_iter().map(|x| x as u32).collect();
            // Σ q''' V in the order of the whole mesh (an exact sum: the
            // same value in any order)
            *src = g.cells(&sc.energy_source_cells())?.iter().exact_sum();
        }
        if let Some(r) = reaction.as_mut() {
            *r = g.cells(r)?;
        }
        if let Some(w) = outflow.as_mut() {
            for gr in &mut w.grad {
                *gr = g.cells(gr)?;
            }
            w.psi = g.cells(&w.psi)?;
        }
        if heat.is_some() {
            stored = sc.energy_storage_of_on(fl.dev.as_mut(), None, Some(g))?;
        }
    }
    let env = case.env()?;
    let transient = case.time.is_some();
    let time = if transient { Vars::T } else { Vars::NONE };
    let nc = mesh.n_cells;
    let ni = mesh.n_interior_faces();
    let rho = fl.phys.rho;
    let vol: f64 = geo.cell_volume[..nc].iter().exact_sum();
    let h = if dim == 2 {
        let (lo, hi) = mesh.bounding_box();
        (vol / (hi[2] - lo[2]) / nc as f64).sqrt()
    } else {
        (vol / nc as f64).cbrt()
    };
    let mut out = Vec::new();
    for ((name, phi, a, b, gamma), delta) in data.into_iter().zip(deltas) {
        let (mut mn, mut mx) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in &phi {
            mn = mn.min(v);
            mx = mx.max(v);
        }
        let (mut l2, mut linf) = (None, None);
        if let Some((e, key)) = exact_of(case, &name) {
            let ex = expr::value(e, &env, Vars::SPACE.with(time), &key)?;
            let (mut e2, mut ei) = (0.0, 0.0f64);
            for ((&v, &x), &vc) in phi[..nc]
                .iter()
                .zip(&geo.cell_centroid[..nc])
                .zip(&geo.cell_volume[..nc])
            {
                let d = v - ex.at(x, t);
                e2 += d * d * vc;
                ei = ei.max(d.abs());
            }
            l2 = Some((e2 / vol).sqrt());
            linf = Some(ei);
        }
        let mut bs = Vec::new();
        // the energy equation: the flux in W/m² (k, not ρΓ), the heat
        // flows and the balance
        let heat = (name == crate::energy::FIELD)
            .then(|| heat.clone())
            .flatten();
        let div = if heat.is_some() { 1.0 } else { rho };
        let outflow = if heat.is_some() { outflow.take() } else { None };
        let cross = if heat.is_some() {
            sc.energy_boundary_cross()
        } else {
            None
        };
        let mut bal = EnergyBalance::default();
        let mut largest = 0.0f64;
        let held = if heat.is_some() {
            sc.energy_held()
        } else {
            None
        };
        let mut held_b = 0.0;
        // the regions of a case with several (one rank, no held cells,
        // porous matrices or cycle loop): per region and boundary the heat
        let region_names = if heat.is_some() {
            sc.energy_regions()
        } else {
            Vec::new()
        };
        let split = region_names.len() > 1
            && g.is_none()
            && held.is_none()
            && sc.porous_matrix().is_none()
            && sc.energy_extra_total().is_none();
        let streams = heat.is_some().then(|| sc.energy_streams()).flatten();
        let mut stream_flow =
            vec![crate::exchanger::StreamFlow::default(); streams.map_or(0, |s| s.1)];
        // per fluid part the net Σ ṁ, Σ ṁ h, Σ ṁ T and the conduction of the
        // boundary at hand
        let mut through = vec![([0.0; 3], 0.0); stream_flow.len()];
        let mut by_region: Vec<RegionBalance> = if split {
            region_names
                .iter()
                .map(|r| RegionBalance {
                    region: r.clone(),
                    ..Default::default()
                })
                .collect()
        } else {
            Vec::new()
        };
        for p in &mesh.boundaries {
            let (mut area, mut sum, mut flux, mut mf, mut msum) = (0.0, 0.0, 0.0, 0.0, 0.0);
            let mut enthalpy = 0.0;
            let mut rb: Vec<(f64, f64, bool)> = vec![(0.0, 0.0, false); by_region.len()];
            for f in p.range() {
                let fb = f - ni;
                let o = mesh.owner[f] as usize;
                let (_, ar) = geo.normal_area(f);
                let pf = a[fb] * phi[o] + b[fb];
                let (flux0, enthalpy0) = (flux, enthalpy);
                area += ar;
                sum += ar * pf;
                // the diffusive flux into the domain, orthogonal part (the
                // whole flux at a flux face): ρΓ |S|²/(d·S) (φ_f − φ_P)
                let dgeo = disc.dgeo[f];
                flux += gamma[f] / div * dgeo * (pf - phi[o]);
                if let (Some(w), true) = (&outflow, heat.is_some()) {
                    // the energy equation: the whole flux of the assembly,
                    // with its non-orthogonal part (1 − a) k ∇T_P·k_f and the
                    // cross term of an orthotropic solid (stage 7d2), so that
                    // the balance closes on skewed meshes too
                    let kv = [disc.k.x[f], disc.k.y[f], disc.k.z[f]];
                    let g: f64 = (0..3).map(|d| w.grad[d][o] * kv[d]).sum();
                    flux += (1.0 - a[fb]) * gamma[f] * g;
                    if let Some(x) = cross {
                        flux += x[fb];
                    }
                }
                mf += m[f].abs();
                msum += m[f].abs() * pf;
                if let Some(((hs, mc), _)) = &heat {
                    let h = &hs[mc[o] as usize];
                    // the value the scheme convects: the boundary value at
                    // inflow, the scheme's reconstruction at outflow
                    let crossed = two.as_ref().map_or(m[f], |w| w.flux[f]);
                    let tc = match &outflow {
                        Some(w) if crossed > 0.0 => w.at(geo, f, o, phi[o], pf),
                        _ => pf,
                    };
                    // the sensible enthalpy of a mixture case (with the
                    // mass fractions of the face), else the material's
                    let hv = mixture_h
                        .then(|| sc.mixture_sensible(fb, tc))
                        .flatten()
                        .unwrap_or_else(|| h.at(tc));
                    enthalpy -= match &two {
                        Some(w) => w.flux[f] * (tc - crate::energy::H_REF_T),
                        None => m[f] * hv,
                    };
                    if let Some(s) = streams
                        .and_then(|s| s.0.get(fb))
                        .and_then(|&k| through.get_mut(k as usize))
                        .filter(|_| m[f] != 0.0)
                    {
                        s.0[0] += m[f];
                        s.0[1] += m[f] * hv;
                        s.0[2] += m[f] * tc;
                        s.1 += flux - flux0;
                    }
                    // with a mixture: the enthalpy of the diffusing species
                    if let Some(mx) = &mixture_d {
                        let p = mx.partial_at(&mx.yb, fb, pf);
                        enthalpy += mx.diffusion(f, o, &mx.yb, fb, pf, &p);
                    }
                }
                if held.is_some_and(|h| h.0[o]) {
                    held_b += flux - flux0 + enthalpy - enthalpy0;
                }
                if let (false, Some(((_, mc), _))) = (rb.is_empty(), &heat) {
                    let r = &mut rb[mc[o] as usize];
                    r.0 += flux - flux0;
                    r.1 += enthalpy - enthalpy0;
                    r.2 = true;
                }
            }
            for (s, x) in stream_flow.iter_mut().zip(&mut through) {
                let (net, q) = std::mem::take(x);
                if net != [0.0; 3] {
                    s.add(net, q);
                }
            }
            for (reg, (c, h, on)) in by_region.iter_mut().zip(&rb) {
                if *on {
                    reg.boundaries.push(RegionBoundaryHeat {
                        boundary: p.name.clone(),
                        conduction: *c,
                        enthalpy: *h,
                    });
                }
            }
            if area > 0.0 {
                let (heat_flow, enthalpy_flow) = match heat {
                    Some(_) => {
                        bal.conduction += flux;
                        bal.convection += enthalpy;
                        largest = largest.max(flux.abs()).max(enthalpy.abs());
                        (Some(flux), (mf > 0.0).then_some(enthalpy))
                    }
                    None => (None, None),
                };
                bs.push(ScalarBoundarySummary {
                    boundary: p.name.clone(),
                    mean: sum / area,
                    mixed_mean: (mf > 0.0).then_some(msum / mf),
                    flux: flux / area,
                    heat_flow,
                    enthalpy_flow,
                    interface: None,
                });
            }
        }
        let stored = match heat {
            Some(_) => stored.take(),
            None => None,
        };
        let held_stored = match held {
            Some(_) => sc.energy_held_storage(fl.dev.as_mut())?,
            None => 0.0,
        };
        // the heat-flux mode of the energy equation: the heat that leaves
        // with the jump of each pair, ṁ c_p Δ, is convection out of the
        // module
        if heat.is_some() {
            for p in &energy_pairs {
                bal.convection -= p.4;
                largest = largest.max(p.4.abs());
                if let Some(pp) = mesh.periodic.as_ref().and_then(|m| m.pairs.get(p.0)) {
                    let ph = PeriodicHeat {
                        pair: format!("{}–{}", pp.a, pp.b),
                        enthalpy_flow: -p.4,
                    };
                    // the stream belongs to the region of the pair's cells
                    if let (Some(((_, mc), _)), Some(f)) = (&heat, pp.a_faces.clone().next())
                        && let Some(r) = by_region.get_mut(mc[mesh.owner[f] as usize] as usize)
                    {
                        r.periodic.push(ph.clone());
                    }
                    bal.periodic.push(ph);
                }
            }
        }
        let energy = heat.as_ref().map(|(_, src)| {
            bal.source = *src;
            bal.reaction = reaction.as_ref().map(|r| r.iter().exact_sum());
            if let (Some(fc), Some(q)) = (&formation, bal.reaction) {
                // the standard heat of reaction in place of −Σ h_i(T) ω_i
                // of the energy rows, which is listed
                let qf = fc.iter().exact_sum();
                bal.source += qf - q;
                bal.reaction_energy_rows = Some(q);
                bal.reaction = Some(qf);
            }
            largest = largest.max(src.abs());
            let total: f64 = stored.iter().flatten().map(|r| r.storage).exact_sum();
            if let Some(rs) = &stored {
                bal.storage = Some(total);
                largest = largest.max(total.abs());
                for r in rs {
                    largest = largest.max(r.storage.abs());
                }
                bal.storage_regions = rs.clone();
                if rs.iter().any(|r| r.inertia_scaling != 0.0) {
                    bal.inertia_scaling = Some(rs.iter().map(|r| r.inertia_scaling).sum());
                }
            }
            // the latent part of the storage (step 41)
            if sc.melt().is_some() {
                bal.latent_storage = sc.melting_rate();
                bal.melting = sc.melting_report();
            }
            // the held cells of the cycle loop (D204): what flows into them
            // is not stored; the Robin heat comes from outside the mesh
            let mut out = 0.0;
            // the defect of the cycle loop's mean-flow model (D204), heat
            // from outside the model like the Robin heat
            match (sc.energy_extra_total(), fl.vof.is_some()) {
                (Some(x), false) => {
                    bal.robin = Some(x);
                    largest = largest.max(x.abs());
                    out -= x;
                }
                // of two fluids: what crystals and curing set free, as the
                // last solve took it
                (Some(_), true) => {
                    let x = sc.energy_extra_taken();
                    bal.released = Some(x);
                    largest = largest.max(x.abs());
                    out -= x;
                }
                (None, _) => {}
            }
            // two fluids: the volume that came or went inside the cells
            if let (Some(w), Some(dt)) = (&two, sc.last_step.map(|s| s.dt)) {
                let mut net: Vec<f64> = (w.now.iter().zip(&w.before))
                    .zip(&geo.cell_volume)
                    .map(|((n, b), v)| (n - b) * v / dt)
                    .collect();
                for (f, x) in w.flux.iter().enumerate() {
                    net[mesh.owner[f] as usize] += x;
                    if f < ni {
                        net[mesh.neighbour[f] as usize] -= x;
                    }
                }
                let x = (net.iter().zip(&phi))
                    .map(|(q, t)| q * (t - crate::energy::H_REF_T))
                    .exact_sum();
                bal.volume_heat = Some(x);
                largest = largest.max(x.abs());
                out -= x;
            }
            // the heat of a two-way coupled spray (SP2b)
            if let Some(x) = sc.energy_spray_total(&phi) {
                bal.spray = Some(x);
                largest = largest.max(x.abs());
                out -= x;
            }
            // the moist porous matrices: latent heat and vapour heat
            if let Some(x) = sc.energy_moisture_total(&phi) {
                bal.moisture = Some(x);
                largest = largest.max(x.abs());
                out -= x;
                if let Some(pm) = sc.porous_matrix() {
                    let rep = pm.report(&phi);
                    let vapour: f64 = rep.iter().filter_map(|p| p.vapour).sum();
                    let latent: f64 = rep.iter().filter_map(|p| p.latent).sum();
                    let air = bal.convection;
                    // the figures of a dryer at work: the air gives up heat
                    // and the matrices take latent heat (not a dry bed in
                    // equilibrium, where both are round-off)
                    let evaporating = vapour > 0.0 && air > 0.0 && -latent > 1e-9 * largest;
                    bal.dryer = Some(DryerSummary {
                        evaporation_kg_h: vapour * 3600.0,
                        latent_w: latent,
                        air_heat_w: air,
                        specific_energy_kj_kg: evaporating.then_some(air / vapour / 1000.0),
                        thermal_efficiency: evaporating.then_some(-latent / air),
                        outlet: None,
                    });
                }
            }
            // the volume sources (BFB-4a): the enthalpy of their mass and
            // their heat
            if let Some(x) = sc.energy_volume_total(&phi) {
                bal.volume_sources = Some(x);
                largest = largest.max(x.abs());
                out -= x;
            }
            // the fog liquid the walls and the parcels took (C8, C3)
            if let Some(x) = sc
                .energy_fog_deposition(&phi)
                .zip(sc.energy_fog_total(&phi))
                .map(|(a, b)| a + b)
            {
                bal.fog = Some(x);
                largest = largest.max(x.abs());
                out -= x;
            }
            // the latent heat of a volume-of-fluid case (MP2)
            let latent = match &phase {
                Some((x, _)) => Some(*x),
                None => sc.energy_phase_total(&phi),
            };
            if let Some(x) = latent {
                bal.phase_change = Some(x);
                largest = largest.max(x.abs());
                out -= x;
            }
            // thermal radiation (R1b): net zero inside a closed enclosure,
            // what leaves through open boundaries and fixed-temperature
            // walls otherwise
            if let Some(x) = sc.energy_radiation_total(&phi) {
                bal.radiation = Some(x);
                bal.radiation_out = sc
                    .energy_radiation_out()
                    .into_iter()
                    .map(|(boundary, power)| RadiationOut { boundary, power })
                    .collect();
                largest = largest.max(x.abs());
                out -= x;
            }
            if let Some((mask, iface, src_held, robin)) = held {
                // the reaction heat of the held cells (the temperatures a
                // flamelet table holds, H2c), as the balance books it
                let react_held: f64 = formation
                    .as_deref()
                    .or(reaction.as_deref())
                    .filter(|r| r.len() >= mask.len())
                    .map_or(0.0, |r| {
                        r.iter()
                            .zip(mask)
                            .filter(|(_, h)| **h)
                            .map(|(q, _)| *q)
                            .exact_sum()
                    });
                // less what the held cells store when their temperature
                // moves (the skin swing)
                let h = held_b + iface + src_held + react_held - held_stored;
                bal.held = Some(h);
                largest = largest.max(h.abs());
                out += h;
                if robin != 0.0 {
                    bal.robin = Some(bal.robin.unwrap_or(0.0) + robin);
                    largest = largest.max(robin.abs());
                    out -= robin;
                }
            }
            bal.imbalance = bal.conduction + bal.convection + bal.source - total - out;
            bal.relative = if largest > 0.0 {
                bal.imbalance.abs() / largest
            } else {
                0.0
            };
            if let Some(pm) = sc.porous_matrix() {
                bal.porous = pm.report(&phi);
                // the matrix of each porous region as a region of its own:
                // the heat from the gas and the latent heat against its
                // storage (the gas side stays in the domain)
                for p in &bal.porous {
                    let region = crate::porous_energy::Matrix::label(&p.region);
                    let storage = bal
                        .storage_regions
                        .iter()
                        .find(|s| s.region == region)
                        .map_or(0.0, |s| s.storage);
                    bal.regions.push(RegionBalance {
                        region,
                        gas_heat: Some(p.exchange),
                        latent: p.latent,
                        solid_heat: p.contact.map(|q| -q),
                        storage,
                        ..Default::default()
                    });
                }
            }
            if !by_region.is_empty() {
                let mut v = sc.energy_volume_by_region(&phi, by_region.len(), formation.as_deref());
                if let Some((_, r)) = &phase {
                    v.phase_change = Some(r.clone());
                }
                for (i, r) in by_region.iter_mut().enumerate() {
                    r.source = v.source[i];
                    r.radiation = v.radiation.as_ref().map(|x| x[i]);
                    r.phase_change = v.phase_change.as_ref().and_then(|x| x.get(i).copied());
                    r.spray = v.spray.as_ref().map(|x| x[i]);
                    r.reaction = v.reaction.as_ref().map(|x| x[i]);
                    r.storage = bal
                        .storage_regions
                        .iter()
                        .find(|s| s.region == r.region)
                        .map_or(0.0, |s| s.storage);
                }
                bal.regions = std::mem::take(&mut by_region);
            }
            bal.streams = std::mem::take(&mut stream_flow);
            bal.total_energy = total_energy.clone();
            bal.compression = compression.clone();
            bal.clone()
        });
        // the two sides of each periodic pair: the face value interpolated
        // with the cell across (with the jump of the heat-flux mode), the
        // diffusive flux into the domain the axial conduction
        if let Some(per) = &mesh.periodic {
            for (k, pair) in per.pairs.iter().enumerate() {
                let hf = delta.filter(|d| d.0 == k).or_else(|| {
                    energy_pairs
                        .iter()
                        .filter(|_| heat.is_some())
                        .find(|d| d.0 == k)
                        .map(|d| (d.0, d.1, d.2, d.3))
                });
                let dk = hf.map_or(0.0, |d| d.1);
                for (bname, faces, sd, bulk) in [
                    (&pair.a, pair.a_faces.clone(), -1.0, hf.map(|d| d.2)),
                    (&pair.b, pair.b_faces.clone(), 1.0, hf.map(|d| d.3)),
                ] {
                    let (mut area, mut sum, mut flux, mut mf, mut msum) = (0.0, 0.0, 0.0, 0.0, 0.0);
                    for f in faces {
                        let o = mesh.owner[f] as usize;
                        let n = mesh.neighbour[f] as usize;
                        let (_, ar) = geo.normal_area(f);
                        let pn = phi[n] + sd * dk;
                        let w = disc.weight[f];
                        let pf = w * phi[o] + (1.0 - w) * pn;
                        area += ar;
                        sum += ar * pf;
                        flux += gamma[f] / div * disc.dgeo[f] * (pn - phi[o]);
                        mf += m[f].abs();
                        msum += m[f].abs() * pf;
                    }
                    if area > 0.0 {
                        bs.push(ScalarBoundarySummary {
                            boundary: bname.clone(),
                            mean: sum / area,
                            mixed_mean: bulk.or((mf > 0.0).then_some(msum / mf)),
                            flux: flux / area,
                            heat_flow: None,
                            enthalpy_flow: None,
                            interface: None,
                        });
                    }
                }
            }
        }
        out.push(ScalarSummary {
            bounds: case.scalars.get(&name).and_then(|s| s.bounds),
            name,
            min: mn,
            max: mx,
            h,
            l2,
            linf,
            boundaries: bs,
            energy,
        });
    }
    Ok(out)
}

/// The error fields `<name>_error` = φ − φ_exact of the scalars with an
/// exact solution, for the field output; `at` as in the fields file (the
/// time of a transient step).
pub fn field_errors(
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    fl: &crate::simplec::Solution,
    at: Option<(usize, Option<f64>)>,
) -> Result<Vec<(String, Vec<f64>)>> {
    let mut out = Vec::new();
    if fl.state.scalars.is_empty() {
        return Ok(out);
    }

    let env = case.env()?;
    let time = if case.time.is_some() {
        Vars::T
    } else {
        Vars::NONE
    };
    let t = at.and_then(|(_, t)| t).unwrap_or(0.0);
    for st in &fl.state.scalars {
        if let Some((e, key)) = exact_of(case, &st.name) {
            let ex = expr::value(e, &env, Vars::SPACE.with(time), &key)?;
            let err = (0..mesh.n_cells)
                .map(|c| st.phi[c] - ex.at(geo.cell_centroid[c], t))
                .collect();
            out.push((format!("{}_error", st.name), err));
        }
    }
    Ok(out)
}

/// One log line of a scalar summary.
pub fn summary_line(s: &ScalarSummary) -> String {
    let mut l = format!("scalar {}: min {:.6e}, max {:.6e}", s.name, s.min, s.max);
    if let Some([lo, hi]) = s.bounds {
        let inside = s.min >= lo && s.max <= hi;
        l.push_str(&format!(
            " ({} the bounds [{lo}, {hi}])",
            if inside { "inside" } else { "OUTSIDE" }
        ));
    }
    if let (Some(a), Some(b)) = (s.l2, s.linf) {
        l.push_str(&format!(", error L2 {a:.4e}, max {b:.4e}"));
    }
    if let Some(e) = &s.energy {
        l.push_str(&format!(
            "; heat balance: conduction {:.6e} W, convection {:.6e} W, sources {:.6e} W, ",
            e.conduction, e.convection, e.source
        ));
        if let Some(st) = e.storage {
            let per: Vec<String> = e
                .storage_regions
                .iter()
                .map(|r| format!("{} {:.6e} W", r.region, r.storage))
                .collect();
            l.push_str(&format!(
                "storage in the last step {st:.6e} W ({}), ",
                per.join(", ")
            ));
        }
        l.push_str(&format!(
            "imbalance {:.3e} W ({:.2e} of the largest flow)",
            e.imbalance, e.relative
        ));
    }
    l
}

/// ENE007: the heat balance of a converged steady run that does not close
/// to 1 % of its largest heat flow. The scaled residual of the temperature
/// can be small while the solve is far from converged, e.g. in a conjugate
/// case, whose solid coefficients dominate the scaling. (The reported
/// boundary fluxes take the orthogonal part of the gradient, so a coarse
/// perturbed mesh shows a gap of up to a few 10⁻³; 1 % stays clear of it.)
pub fn heat_balance_finding(s: &ScalarSummary) -> Option<crate::diag::Diagnostic> {
    let e = s.energy.as_ref()?;
    (e.relative > 1e-2).then(|| {
        crate::diag::Diagnostic::new(
            crate::diag::ENE_BALANCE,
            format!(
                "the run converged, but its heat balance closes only to {:.2e} of the largest \
                 heat flow ({:.3e} W): the temperature is not converged although its residual \
                 is; tighten [solver.energy] tolerance and raise max_iter (conjugate cases: \
                 1e-10 and 300)",
                e.relative, e.imbalance
            ),
        )
    })
}

/// The exact solution of a scalar or of the temperature, with its key.
fn exact_of<'a>(case: &'a crate::case::FlowCase, name: &str) -> Option<(&'a Scalar, String)> {
    if let Some(e) = case.scalars.get(name).and_then(|s| s.exact.as_ref()) {
        return Some((e, format!("scalars.{name}.exact")));
    }
    if let Some(sp) = &case.species
        && let Some((n, e)) = sp
            .exact
            .iter()
            .find(|(n, _)| crate::species::field_name(n) == name)
    {
        return Some((e, format!("species.exact.{n}")));
    }
    if name == crate::energy::FIELD {
        return case
            .energy
            .as_ref()
            .and_then(|e| e.exact.as_ref())
            .map(|e| (e, "energy.exact".to_string()));
    }
    None
}

/// The checks of the scalars over the solves of a report: the largest
/// error and, for a mesh sweep, the observed orders.
pub fn check_sweep(
    rep: &mut crate::case::FlowReport,
    v: &crate::case::VerificationSection,
    levels: usize,
    log: &mut dyn FnMut(&str),
) {
    let Some(first) = rep.solves.first() else {
        return;
    };
    if let Some([lo, hi]) = v.scalar_range {
        let mut out = Vec::new();
        for (k, s) in rep.solves.iter().enumerate() {
            for x in &s.scalars {
                // a NaN extreme fails too
                if !(x.min >= lo && x.max <= hi) {
                    out.push(format!(
                        "scalar {}: [{:.6}, {:.6}] on mesh {k} leaves the accepted range [{lo}, {hi}]",
                        x.name, x.min, x.max
                    ));
                }
            }
        }
        rep.failures.extend(out);
    }
    let names: Vec<String> = first
        .scalars
        .iter()
        .filter(|s| s.l2.is_some())
        .map(|s| s.name.clone())
        .collect();
    for name in names {
        let e: Vec<(f64, f64)> = rep
            .solves
            .iter()
            .filter_map(|s| s.scalars.iter().find(|x| x.name == name))
            .filter_map(|x| x.l2.map(|l2| (x.h, l2)))
            .collect();
        if let Some(tol) = v.scalar_max_error
            && let Some(&(_, l2)) = e.last()
            // a NaN error fails too
            && !matches!(
                l2.partial_cmp(&tol),
                Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
            )
        {
            rep.failures.push(format!(
                "scalar {name}: L2 error {l2:.4e} on the finest mesh above {tol}"
            ));
        }
        if levels >= 2 && e.len() == rep.solves.len() {
            let orders: Vec<f64> = e
                .windows(2)
                .map(|w| (w[0].1 / w[1].1).ln() / (w[0].0 / w[1].0).ln())
                .collect();
            log(&format!("scalar {name}: observed orders {orders:.3?}"));
            if let (Some([lo, hi]), Some(&o)) = (v.scalar_order, orders.last())
                && !(lo..=hi).contains(&o)
            {
                rep.failures.push(format!(
                    "scalar {name}: observed order {o:.3} on the finest pair, outside [{lo}, {hi}]"
                ));
            }
            rep.scalar_orders.push((name, orders));
        }
    }
}
/// h_i(T) − h_i(T₀) of one species (J/kg), T₀ = 298.15 K.
pub(crate) fn species_sensible(d: &foehncraft_kernels::species::Species, t: f64) -> f64 {
    let r = foehncraft_kernels::species::R / d.molar_mass;
    r * (t * d.h_over_rt(t)) - species_sensible_zero(d)
}

/// h_i(T₀) of one species (J/kg), its enthalpy of formation.
fn species_sensible_zero(d: &foehncraft_kernels::species::Species) -> f64 {
    let t0 = 298.15;
    foehncraft_kernels::species::R / d.molar_mass * t0 * d.h_over_rt(t0)
}

/// A device copy of shock-flux coefficients per interior face (GPU plan
/// G1c), uploaded once after each change.
#[derive(Debug, Clone, Copy, Default)]
struct ShockSlot {
    /// The device array (allocated at its first use).
    buf: Option<Buf>,
    /// The array holds the current coefficients.
    fresh: bool,
}

/// The implicit part of a shock flux, k (φ_P − φ_N), in the face
/// coefficients: `cp` += k and `cn` −= k per interior face. On one rank on
/// the device (GPU plan G1c, with the arithmetic of the host loop: the
/// same bits), on ranks and for coefficients of another mesh on the host.
fn shock_coefficients(
    dev: &mut dyn FlowDevice,
    slot: &mut ShockSlot,
    k: &[f64],
    ni: usize,
    cp: Buf,
    cn: Buf,
) -> Result<()> {
    use crate::device::AllSpeedOp;
    if dev.comm().is_none() && k.len() == ni && ni > 0 {
        let b = match slot.buf {
            Some(b) => b,
            None => {
                let b = dev.alloc(ni)?;
                slot.buf = Some(b);
                b
            }
        };
        if !slot.fresh {
            dev.upload(b, k)?;
            slot.fresh = true;
        }
        dev.all_speed(AllSpeedOp::FacesAdd {
            only: None,
            x: b,
            out: cp,
        })?;
        dev.all_speed(AllSpeedOp::FacesSubtract {
            only: None,
            x: b,
            out: cn,
        })?;
        return Ok(());
    }
    let mut p = dev.download(cp)?;
    let mut n = dev.download(cn)?;
    for ((p, n), k) in p.iter_mut().zip(n.iter_mut()).zip(k) {
        *p += k;
        *n -= k;
    }
    dev.upload(cp, &p)?;
    dev.upload(cn, &n)
}
