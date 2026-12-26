//! Two fluids by the Euler–Euler two-fluid model (L3, stage MP3, D352 to
//! D355): dispersed gas bubbles in a liquid, one momentum equation per
//! phase and one pressure.
//!
//! **Equations** (D352). Per phase k (l liquid, g gas), with p the pressure
//! less the hydrostatic part of the liquid, p = p_true − ρ_l g·x:
//!
//! α_k ρ_k (∂u_k/∂t + u_k·∇u_k) = −α_k ∇p + ∇·(α_k μ_k,eff ∇u_k)
//!     + α_k (ρ_k − ρ_l) g + M_k,
//!
//! ∂α_g/∂t + ∇·(α_g u_g) = 0, α_l = 1 − α_g, and the volume continuity
//! ∇·(α_l u_l + α_g u_g) = 0 for the pressure. The interphase forces M_g =
//! −M_l (drag, lift, wall lubrication, turbulent dispersion) are those of
//! [`foehncraft_kernels::twofluid`] (D353).
//!
//! **Discretisation.** One device holds both phases: the liquid in the
//! fields of the [`Flow`], the gas in a second set of the same buffers
//! that is swapped in for its operations, and the material arrays of a
//! phase (α_k ρ_k per cell, ρ_k per face, α_k,f μ_k,eff per face, the cell
//! force b_k and the face offsets) are copied into the device's material
//! buffers before them. So the momentum rows, the Rhie–Chow flux and the
//! pressure coefficients of the single fluid serve both phases, and a case
//! without `[two_fluid]` runs bit for bit as before.
//!
//! - The momentum equations are in the non-conservative form: the time
//!   term α_kⁿ⁺¹ ρ_k (u − uⁿ)/Δt and the convection with the phase mass
//!   flux α_k,f ṁ_k less u_P Σ_f α_k,f ṁ_k (the continuity error of the
//!   phase, an implicit sink), so a cell's velocity does not take the
//!   change of its phase fraction.
//! - The pressure term α_k ∇p and the cell force α_k b_k enter the rows;
//!   D of the phase is α_k V/a_P, so the Rhie–Chow flux of the phase, the
//!   pressure coefficient and the velocity correction carry α_k.
//! - Drag is implicit in the rows of both phases (K V on the diagonal, K V
//!   u of the other phase on the right, the latest one; the gas first).
//! - The pressure equation is the volume continuity Σ_k α_k,f ṁ_k/ρ_k = 0
//!   with the coefficients Σ_k α_k,f c_k,f/ρ_k; both fluxes and both
//!   velocities take the correction.
//! - α_g advances explicitly at the start of a step with the gas volume
//!   flux of the step before, first-order upwind with sub-steps of a
//!   bounded Courant number (D354); the face fractions α_k,f of the step
//!   are upwind of the phase fluxes.
//! - Turbulence (D355): the liquid's model on the liquid velocity and mass
//!   flux (ρ_l), the gas viscosity μ_g + μ_t ρ_g/ρ_l, the liquid's
//!   viscosity plus the bubble-induced μ_BIT of Sato.
//!
//! The time step is backward Euler; the outer iterations of
//! `[solver] outer_iterations` couple the phases.

use crate::device::{
    BlendBufs, Buf, Buf3, EliminateBufs, EliminatePhase, FlowDevice, ForceBufs, Lsq, Mask,
    MaterialBufs, TransportBufs, TransportPhase, TwoFluidBufs, TwoFluidOp, VofBufs, VofOp,
    WeightBufs, WeightPhase,
};
use crate::diag::{self, Diagnostic};
use crate::expr::{self, Scalar, Vars};
use crate::simplec::{Fields, Flow, Residuals, Work};
use anyhow::{Context, Result};
use foehncraft_core::exact::ExactSumIter;
use foehncraft_kernels::twofluid as k;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::time::Instant;

#[path = "twofluid_boiling.rs"]
pub mod boiling;
pub use boiling::{BoilingSection, BoilingTotals};

#[path = "twofluid_turbulence.rs"]
pub mod phase_turbulence;

#[path = "twofluid_energy.rs"]
pub mod heat;
pub use heat::{
    CavitationSection, CavitationTotals, EnergySection, EnergyTotals, ErosionSection, ErosionTotals,
};

/// The lift model.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Lift {
    /// Tomiyama et al. (2002).
    #[default]
    Tomiyama,
    /// The constant `lift_coefficient`.
    Constant,
    /// No lift.
    None,
}

/// The wall lubrication model.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum WallLubrication {
    /// Hosokawa et al. (2002), in the form of Rzehak et al. (2012).
    #[default]
    Hosokawa,
    /// None.
    None,
}

/// The transport of the phase fractions (MP5a).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Transport {
    /// Each dispersed phase with its own flux, first-order upwind (MP3,
    /// MP5); the liquid is the remainder and its own transport a check.
    #[default]
    Upwind,
    /// All phases in the mixture form with a limited second-order face
    /// value (van Leer): the fractions of all phases keep the sum 1 in
    /// every sub-step.
    Bounded,
    /// The mixture form of `bounded` with the first-order face value.
    BoundedUpwind,
}

impl Transport {
    fn is_default(&self) -> bool {
        *self == Transport::Upwind
    }
}

/// The pressure force of the phases' momentum equations (D555).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum PressureForce {
    /// The gradient of the pressure at the cell centre less the weight of
    /// the phase (MP3).
    #[default]
    Cell,
    /// Built from the faces: each face's pressure jump less the hydrostatic
    /// jump of the mixture, so that a layered mixture at rest (oil on
    /// water, a steam dome over a pool) has no force left in the cells
    /// beside its interface.
    Face,
}

impl PressureForce {
    fn is_default(&self) -> bool {
        *self == PressureForce::Cell
    }
}

/// `[two_fluid.gas]`: the dispersed phase.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GasSection {
    /// Name (output).
    #[serde(default = "gas_name")]
    pub name: String,
    /// Density ρ_g (kg/m³).
    pub density: f64,
    /// Dynamic viscosity μ_g (Pa s).
    pub viscosity: f64,
    /// Bubble diameter d (m), one size.
    pub diameter: f64,
}

fn gas_name() -> String {
    "gas".into()
}

/// One `[two_fluid.inflow.<boundary>]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InflowSection {
    /// α_g of the inflow.
    pub alpha: f64,
    /// Gas velocity of the inflow (m/s); default: the liquid's plus the
    /// terminal rise velocity against gravity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity: Option<[f64; 3]>,
}

/// One `[[two_fluid.phase]]` (MP5, D380): a dispersed phase with its own
/// properties, start and inflow, and optionally its own closures (default:
/// those of `[two_fluid]`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhaseSection {
    /// Name (output columns and fields: letters, digits, `_`).
    pub name: String,
    /// Density ρ (kg/m³), below that of the liquid.
    pub density: f64,
    /// Dynamic viscosity μ (Pa s).
    pub viscosity: f64,
    /// Bubble or droplet diameter d (m), one size per phase.
    pub diameter: f64,
    /// Surface tension σ (N/m) of the phase against the liquid (default:
    /// that of `[two_fluid]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<f64>,
    /// α of the phase at the start (default 0): a number or an expression
    /// of x, y, z.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<Scalar>,
    /// The inflow of the phase per boundary (a boundary named by any phase
    /// is an inflow of all phases; a phase without an entry there has α = 0).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub inflow: BTreeMap<String, InflowSection>,
    /// Lift (default: that of `[two_fluid]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lift: Option<Lift>,
    /// C_L of `lift = "constant"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lift_coefficient: Option<f64>,
    /// Near-wall damping of the lift (default: that of `[two_fluid]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lift_wall_damping: Option<bool>,
    /// Wall lubrication (default: that of `[two_fluid]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_lubrication: Option<WallLubrication>,
    /// C_TD of the turbulent dispersion (default: that of `[two_fluid]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulent_dispersion: Option<f64>,
    /// C_μb of the bubble-induced viscosity (default: that of
    /// `[two_fluid]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bubble_viscosity: Option<f64>,
}

/// A dispersed phase with its settings resolved against `[two_fluid]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Dispersed {
    /// Name.
    pub name: String,
    /// Density (kg/m³).
    pub density: f64,
    /// Viscosity (Pa s).
    pub viscosity: f64,
    /// Diameter (m).
    pub diameter: f64,
    /// σ against the liquid (default: that of `[two_fluid]`).
    pub surface_tension: Option<f64>,
    /// α at the start.
    pub initial: Scalar,
    /// Inflow per boundary.
    pub inflow: BTreeMap<String, InflowSection>,
    /// Lift.
    pub lift: Lift,
    /// C_L of the constant lift.
    pub lift_coefficient: Option<f64>,
    /// Near-wall damping of the lift.
    pub lift_wall_damping: bool,
    /// Wall lubrication.
    pub wall_lubrication: WallLubrication,
    /// C_TD.
    pub turbulent_dispersion: Option<f64>,
    /// C_μb.
    pub bubble_viscosity: Option<f64>,
}

/// `[two_fluid.blending]` (MP5e): every phase is the continuous one where
/// its fraction is high. A phase of a fraction below `continuous_start`
/// is dispersed, from `continuous_full` on it is the continuous phase of
/// the cell, and between its share moves smoothly; the drag of each pair
/// of phases blends the laws of either dispersed in the other by these
/// shares (the liquid as droplets of `liquid_diameter` in a phase), so a
/// layer packed with gas carries liquid droplets in place of bubbles. The
/// other forces of bubbles in the liquid (lift, wall force, turbulent
/// dispersion, bubble-induced viscosity, virtual mass) act with the
/// liquid's share.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BlendingSection {
    /// The droplet diameter of the liquid where it is dispersed in
    /// another phase (m).
    pub liquid_diameter: f64,
    /// The fraction from which a phase begins to be continuous (default
    /// 0.3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub continuous_start: Option<f64>,
    /// The fraction from which a phase is the continuous phase of the cell
    /// alone (default 0.7).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub continuous_full: Option<f64>,
}

impl BlendingSection {
    /// The fractions (start, full) of the blending.
    pub fn range(&self) -> (f64, f64) {
        (
            self.continuous_start.unwrap_or(0.3),
            self.continuous_full.unwrap_or(0.7),
        )
    }
}

/// The source of the liquid's turbulence that the bubbles make
/// (`[two_fluid.turbulence] bubble_induced`, MP5b).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum BubbleInduced {
    /// The sources of Ma, Santarelli, Ziegenhein, Lucas & Fröhlich (2017,
    /// Phys. Rev. Fluids 2, 034301), fitted to direct simulations of
    /// bubbly channel flow: S_k = min(0.18 Re_b^0.23, 1) F_D·u_r in k and
    /// S_ε = 0.3 C_D S_k/τ with τ = d/|u_r| in ε (in ω: S_ε/(C_μ k) −
    /// (ω/k) S_k).
    #[default]
    Ma2017,
    /// None: the bubbles act on the liquid's turbulence only through
    /// Sato's viscosity (the model before MP5b).
    None,
}

/// The turbulence of the dispersed phases (`[two_fluid.turbulence]
/// dispersed`, MP5b).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum DispersedTurbulence {
    /// Each dispersed phase solves its own k and ε (or ω) with the model
    /// of `[turbulence]`, convected with its own velocity, and relaxes
    /// towards the response of a particle of its inertia to the liquid's
    /// eddies (Tchen's theory) by an exchange term with the time scale of
    /// the drag; its eddy viscosity ρ_k C_μ k_k²/ε_k enters its momentum.
    #[default]
    Own,
    /// The liquid's eddy viscosity scaled by the density, μ_t ρ_k/ρ_l (the
    /// model before MP5b).
    Liquid,
}

/// `[two_fluid.turbulence]` (L3 stage MP5b): the bubble-induced
/// turbulence in the liquid's model and the turbulence of each dispersed
/// phase. Without the section the model is that of MP5e bit for bit.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhaseTurbulenceSection {
    /// The bubbles' source in the liquid's k and ε or ω (default
    /// `ma2017`). With it Sato's viscosity is off unless
    /// `bubble_viscosity` is given: both describe the same turbulence.
    #[serde(default)]
    pub bubble_induced: BubbleInduced,
    /// The turbulence of the dispersed phases (default `own`).
    #[serde(default)]
    pub dispersed: DispersedTurbulence,
    /// C_A of the added mass in the response of a dispersed particle to
    /// the liquid's eddies (default 0.5, a sphere): the inertia ρ_k + C_A
    /// ρ_l of the response time and the amplitude ratio of Tchen's theory.
    /// Independent of `virtual_mass`, which is the force in the momentum
    /// equations.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub added_mass: Option<f64>,
}

impl PhaseTurbulenceSection {
    /// C_A of the response (default 0.5).
    pub fn c_a(&self) -> f64 {
        self.added_mass.unwrap_or(0.5)
    }
}

/// `[two_fluid]`: bubbles or droplets dispersed in the liquid of `[fluid]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TwoFluidSection {
    /// The gas: the shorthand of one dispersed phase (with `initial`,
    /// `inflow` and the closures below), or use `[[two_fluid.phase]]`
    /// for any number of dispersed phases (not both).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gas: Option<GasSection>,
    /// The dispersed phases (MP5, D380): each its own momentum equation
    /// and closures against the liquid, one pressure.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub phase: Vec<PhaseSection>,
    /// Surface tension σ (N/m) of the Eötvös numbers.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<f64>,
    /// α_g at the start (default 0): a number or an expression of x, y, z,
    /// e.g. a layer `"if(y > 0.05, 1, 0)"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<Scalar>,
    /// The inflow of gas per boundary (default: none).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub inflow: BTreeMap<String, InflowSection>,
    /// Lift (default Tomiyama).
    #[serde(default)]
    pub lift: Lift,
    /// C_L of `lift = "constant"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lift_coefficient: Option<f64>,
    /// Damp the lift near walls after Shaver & Podowski (2015): none
    /// closer than a bubble radius, full beyond a diameter (default true).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lift_wall_damping: Option<bool>,
    /// Wall lubrication (default Hosokawa).
    #[serde(default)]
    pub wall_lubrication: WallLubrication,
    /// C_TD of the turbulent dispersion of Burns et al. (default 1; 0
    /// none; needs a turbulence model).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulent_dispersion: Option<f64>,
    /// C_μb of the bubble-induced viscosity of Sato et al. (default 0.6
    /// with a turbulence model, 0 without).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bubble_viscosity: Option<f64>,
    /// The largest outflow Courant number of a cell in one α sub-step
    /// (default 0.5).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_courant: Option<f64>,
    /// The transport of the fractions (default upwind; `bounded`: second
    /// order, the fractions of all phases keep the sum 1; MP5a).
    #[serde(default, skip_serializing_if = "Transport::is_default")]
    pub transport: Transport,
    /// The pressure force of the phases (default `cell`; `face`: built from
    /// the pressure jumps of the faces less the weight of the mixture, which
    /// leaves no false currents at a sharp interface between two
    /// continuous phases).
    #[serde(default, skip_serializing_if = "PressureForce::is_default")]
    pub pressure_force: PressureForce,
    /// C_VM of the virtual mass force between each dispersed phase and the
    /// liquid (default 0: none; 0.5 for spheres; MP5a).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub virtual_mass: Option<f64>,
    /// The blending of the continuous phase by the fractions (MP5e):
    /// where a dispersed phase packs, it becomes the continuous phase and
    /// the liquid droplets in it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blending: Option<BlendingSection>,
    /// The bubble-induced turbulence and the turbulence of each dispersed
    /// phase (MP5b).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence: Option<PhaseTurbulenceSection>,
    /// Boiling at heated walls with the energy equations of both phases
    /// (MP4).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boiling: Option<BoilingSection>,
    /// The temperature of every phase, the heat exchange with the liquid
    /// and the density of each phase from its pressure and temperature
    /// (MP5c).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy: Option<EnergySection>,
    /// Vapour made where the pressure falls below the vapour pressure:
    /// the rate of Rayleigh and Plesset on a transported number density of
    /// bubbles (step 36, CV1; needs `[two_fluid.energy]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cavitation: Option<CavitationSection>,
}

/// The most dispersed phases of one case.
pub const MAX_PHASES: usize = k::MAX_DISP;

impl TwoFluidSection {
    /// True without `[two_fluid]`.
    pub fn is_empty(&self) -> bool {
        self.gas.is_none() && self.phase.is_empty()
    }

    /// The dispersed phases, the shorthand `gas` as one phase.
    pub fn dispersed(&self) -> Vec<Dispersed> {
        let lift = |p: Option<Lift>| p.unwrap_or(self.lift);
        let mut v = Vec::new();
        if let Some(g) = &self.gas {
            v.push(Dispersed {
                name: g.name.clone(),
                density: g.density,
                viscosity: g.viscosity,
                diameter: g.diameter,
                surface_tension: self.surface_tension,
                initial: self.initial.clone().unwrap_or_default(),
                inflow: self.inflow.clone(),
                lift: self.lift,
                lift_coefficient: self.lift_coefficient,
                lift_wall_damping: self.lift_wall_damping.unwrap_or(true),
                wall_lubrication: self.wall_lubrication,
                turbulent_dispersion: self.turbulent_dispersion,
                bubble_viscosity: self.bubble_viscosity,
            });
        }
        for p in &self.phase {
            v.push(Dispersed {
                name: p.name.clone(),
                density: p.density,
                viscosity: p.viscosity,
                diameter: p.diameter,
                surface_tension: p.surface_tension.or(self.surface_tension),
                initial: p.initial.clone().unwrap_or_default(),
                inflow: p.inflow.clone(),
                lift: lift(p.lift),
                lift_coefficient: p.lift_coefficient.or(self.lift_coefficient),
                lift_wall_damping: p
                    .lift_wall_damping
                    .or(self.lift_wall_damping)
                    .unwrap_or(true),
                wall_lubrication: p.wall_lubrication.unwrap_or(self.wall_lubrication),
                turbulent_dispersion: p.turbulent_dispersion.or(self.turbulent_dispersion),
                bubble_viscosity: p.bubble_viscosity.or(self.bubble_viscosity),
            });
        }
        v
    }

    fn courant(&self) -> f64 {
        self.max_courant.unwrap_or(0.5)
    }
}

fn bad(key: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::TWO_FLUID_CONFIG, msg).key(key.to_string()))
}

/// The ranges of `[two_fluid]` and the settings it does not work with yet
/// (TWF001, TWF002).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let t = &case.two_fluid;
    if t.is_empty() {
        return Ok(());
    }
    if t.gas.is_some() && !t.phase.is_empty() {
        return Err(bad(
            "two_fluid.phase",
            "[two_fluid] has both [two_fluid.gas] and [[two_fluid.phase]]; use one form".into(),
        ));
    }
    let phases = t.dispersed();
    if phases.len() > MAX_PHASES {
        return Err(bad(
            "two_fluid.phase",
            format!(
                "[[two_fluid.phase]] has {} phases; at most {MAX_PHASES} are supported",
                phases.len()
            ),
        ));
    }
    let pos = |x: f64| x > 0.0 && x.is_finite();
    let key = if t.gas.is_some() {
        "two_fluid.gas"
    } else {
        "two_fluid.phase"
    };
    for (i, g) in phases.iter().enumerate() {
        if t.gas.is_none()
            && (g.name.is_empty()
                || !g
                    .name
                    .chars()
                    .all(|c| c.is_ascii_alphanumeric() || c == '_')
                || phases[..i].iter().any(|o| o.name == g.name))
        {
            return Err(bad(
                key,
                format!(
                    "[[two_fluid.phase]] name `{}` must be unique, non-empty, letters, digits \
                     and `_`",
                    g.name
                ),
            ));
        }
        if !(pos(g.density) && pos(g.viscosity) && pos(g.diameter)) {
            return Err(bad(
                key,
                format!(
                    "[{key}] `{}`: density, viscosity and diameter must be > 0",
                    g.name
                ),
            ));
        }
        if g.density >= case.rho() {
            return Err(bad(
                key,
                format!(
                    "[{key}] `{}`: density {} must be below that of the liquid in [fluid] ({})",
                    g.name,
                    g.density,
                    case.rho()
                ),
            ));
        }
        if let Some(sg) = g.surface_tension
            && !(sg >= 0.0 && sg.is_finite())
        {
            return Err(bad(
                "two_fluid.surface_tension",
                format!(
                    "[two_fluid] `{}`: surface_tension {sg} must be >= 0",
                    g.name
                ),
            ));
        }
        // (an expression is checked cell by cell when the run starts)
        if let Scalar::Expr(_) = &g.initial {
            expr::value(&g.initial, &case.env()?, Vars::SPACE, "two_fluid.initial")?;
        } else if !(0.0..1.0).contains(&g.initial.number().unwrap_or(f64::NAN)) {
            return Err(bad(
                "two_fluid.initial",
                format!(
                    "[two_fluid] `{}`: initial {} must be in [0, 1)",
                    g.name, g.initial
                ),
            ));
        }
        for (name, inflow) in &g.inflow {
            if !(0.0..1.0).contains(&inflow.alpha) {
                return Err(bad(
                    "two_fluid.inflow",
                    format!(
                        "[two_fluid.inflow.{name}] `{}`: alpha {} must be in [0, 1)",
                        g.name, inflow.alpha
                    ),
                ));
            }
            if !case.boundary.contains_key(name) {
                return Err(bad(
                    "two_fluid.inflow",
                    format!(
                        "[two_fluid.inflow] names the boundary `{name}`, which the case does not \
                         have"
                    ),
                ));
            }
        }
        if g.lift == Lift::Constant && g.lift_coefficient.is_none() {
            return Err(bad(
                "two_fluid.lift_coefficient",
                "[two_fluid] lift = \"constant\" needs lift_coefficient".into(),
            ));
        }
        for (k, v) in [
            ("turbulent_dispersion", g.turbulent_dispersion),
            ("bubble_viscosity", g.bubble_viscosity),
        ] {
            if let Some(v) = v
                && !(v >= 0.0 && v.is_finite())
            {
                return Err(bad(
                    &format!("two_fluid.{k}"),
                    format!("[two_fluid] {k} {v} must be >= 0"),
                ));
            }
        }
    }
    // the total dispersed fraction must leave room for the liquid
    let total0: f64 = phases.iter().filter_map(|g| g.initial.number()).sum();
    if total0 >= 1.0 {
        return Err(bad(
            "two_fluid.initial",
            format!("[two_fluid] the initial fractions add up to {total0}, which must be < 1"),
        ));
    }
    let mut bnames: Vec<&String> = phases.iter().flat_map(|g| g.inflow.keys()).collect();
    bnames.sort();
    bnames.dedup();
    for b in bnames {
        let sum: f64 = phases
            .iter()
            .filter_map(|g| g.inflow.get(b.as_str()))
            .map(|i| i.alpha)
            .sum();
        if sum >= 1.0 {
            return Err(bad(
                "two_fluid.inflow",
                format!(
                    "[two_fluid.inflow.{b}] the phases' alpha add up to {sum}, which must be < 1"
                ),
            ));
        }
    }
    let s = t.surface_tension.unwrap_or(0.0);
    if !(s >= 0.0 && s.is_finite()) {
        return Err(bad(
            "two_fluid.surface_tension",
            format!("[two_fluid] surface_tension {s} must be >= 0"),
        ));
    }
    let c = t.courant();
    if !(c > 0.0 && c <= 1.0) {
        return Err(bad(
            "two_fluid.max_courant",
            format!("[two_fluid] max_courant {c} must be in (0, 1]"),
        ));
    }
    for (key, v) in [
        ("turbulent_dispersion", t.turbulent_dispersion),
        ("bubble_viscosity", t.bubble_viscosity),
        ("virtual_mass", t.virtual_mass),
    ] {
        if let Some(v) = v
            && !(v >= 0.0 && v.is_finite())
        {
            return Err(bad(
                &format!("two_fluid.{key}"),
                format!("[two_fluid] {key} {v} must be >= 0"),
            ));
        }
    }
    if t.pressure_force == PressureForce::Face && t.transport == Transport::Upwind {
        return Err(bad(
            "two_fluid.pressure_force",
            "[two_fluid] pressure_force = \"face\" needs transport = \"bounded\" (or \
             \"bounded-upwind\"): the fractions of the faces then add up to one"
                .into(),
        ));
    }
    if let Some(b) = &t.blending {
        let (a0, a1) = b.range();
        if !(b.liquid_diameter > 0.0 && b.liquid_diameter.is_finite()) {
            return Err(bad(
                "two_fluid.blending.liquid_diameter",
                format!(
                    "[two_fluid.blending] liquid_diameter {} must be > 0",
                    b.liquid_diameter
                ),
            ));
        }
        if !(0.0 <= a0 && a0 < a1 && a1 <= 1.0) {
            return Err(bad(
                "two_fluid.blending.continuous_start",
                format!(
                    "[two_fluid.blending] continuous_start {a0} and continuous_full {a1} must \
                     satisfy 0 <= start < full <= 1"
                ),
            ));
        }
    }
    let mut no = Vec::new();
    if let Some(pt) = &t.turbulence {
        let ca = pt.c_a();
        if !(ca >= 0.0 && ca.is_finite()) {
            return Err(bad(
                "two_fluid.turbulence.added_mass",
                format!("[two_fluid.turbulence] added_mass {ca} must be >= 0"),
            ));
        }
        if case.turbulence.is_laminar() {
            return Err(bad(
                "two_fluid.turbulence",
                "[two_fluid.turbulence] needs a turbulence model in [turbulence]".into(),
            ));
        }
        let m = case.turbulence.model;
        if pt.dispersed == DispersedTurbulence::Own
            && !(m.is_keps() || m == crate::turbulence::TurbulenceModel::KOmegaSst)
        {
            no.push(
                "an own turbulence per dispersed phase with a model other than k-epsilon, \
                 realizable-k-epsilon or k-omega-sst ([two_fluid.turbulence] dispersed = \
                 \"liquid\" works with every model)",
            );
        }
    }
    match &case.time {
        None => no.push("a steady case (the two-fluid model needs [time])"),
        Some(tm) => {
            if tm.scheme != crate::transient::TimeScheme::Bdf1 {
                no.push("a time scheme other than bdf1 ([time] scheme = \"bdf1\")");
            }
            if tm.adaptive || tm.error_tolerance.is_some() {
                no.push("an adaptive time step");
            }
        }
    }
    if !case.vof.is_empty() {
        no.push("[vof]");
    }
    if case.energy.is_some() {
        no.push(
            "[energy] (the phase temperatures come from [two_fluid.energy] or \
             [two_fluid.boiling])",
        );
    }
    if !case.scalars.is_empty() {
        no.push("passive scalars or species");
    }
    if case.buoyancy.model != crate::buoyancy::Model::None {
        no.push("a [buoyancy] model (gravity acts through [gravity] alone)");
    }
    if !case.regions.is_empty() {
        no.push("regions or several fluids");
    }
    if crate::spray::parcels(case) {
        no.push("sprays");
    }
    if !case.immersed.is_empty() {
        no.push("immersed bodies");
    }
    if case.solver.algorithm == Some(crate::simplec::Algorithm::Coupled) {
        no.push("the coupled algorithm");
    }
    if !case.sliding.is_empty() {
        no.push("sliding interfaces ([[mrf]] turns a zone in a moving reference frame)");
    }
    if case.flow.frame_rotation != [0.0; 3] {
        no.push("a rotating domain ([flow] frame_rotation; [[mrf]] works)");
    }
    if case.mesh_motion.is_some() {
        no.push("a moving or deforming mesh");
    }
    if case.boundary.values().any(|b| {
        matches!(
            b,
            crate::bc::BoundaryCondition::Periodic { mass_flow, pressure_gradient, .. }
                if mass_flow.is_some() || pressure_gradient.is_some()
        )
    }) {
        no.push("a periodic pair driven by `mass_flow` or `pressure_gradient`");
    }
    if t.pressure_force == PressureForce::Face
        && case.boundary.values().any(|b| {
            matches!(b, crate::bc::BoundaryCondition::Periodic { rotation_angle, .. }
                if rotation_angle.is_some())
        })
    {
        no.push("pressure_force = \"face\" with a turned periodic pair (`rotation_angle`)");
    }
    if case.boundary.values().any(|b| b.is_convective_outlet()) {
        no.push("convective outlets");
    }
    if case.uniform_body_force() != Some([0.0; 3]) {
        no.push("[flow] body_force (gravity acts through [gravity])");
    }
    if !no.is_empty() {
        return Err(diag::err(Diagnostic::new(
            diag::TWO_FLUID_UNSUPPORTED,
            format!(
                "[two_fluid] does not work with {} in this version",
                no.join(", ")
            ),
        )));
    }
    boiling::validate(case)?;
    heat::validate(case)?;
    heat::cavitation::validate(case)
}

/// The material arrays of one phase (copied into the device's material
/// buffers before its operations).
#[derive(Debug, Clone, Copy)]
struct Material {
    rho: Buf,
    rho_face: Buf,
    mu: Buf,
    body: Buf3,
    jump: Buf,
}

/// The moving reference frames of a two-fluid run (`[[mrf]]`, step 36,
/// CV5). Within a step the fluxes of all phases are the relative ones,
/// ṁ_k − ρ_k **S**·**V**, which transport everything the phases carry
/// ([`frame_shift`]); the velocities stay absolute, so the momentum of each
/// phase takes −α_k ρ_k V **Ω** × **u**_k.
#[derive(Debug, Clone, Copy)]
struct Rotation {
    /// **S**·**V** per face (m³/s).
    unit: Buf,
    /// **Ω** and **V** = **Ω** × r per cell.
    omega: Buf3,
    velocity: Buf3,
    /// Scratch.
    work: Buf3,
    scratch: Buf,
}

impl Rotation {
    /// out = Ω × u.
    fn cross(&self, dev: &mut dyn FlowDevice, u: Buf3, out: Buf3) -> Result<()> {
        let (o, u) = (self.omega.all(), u.all());
        for (i, t) in out.all().into_iter().enumerate() {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            dev.product(t, 1.0, o[j], u[k])?;
            dev.product(self.scratch, 1.0, o[k], u[j])?;
            dev.lincomb(t, 1.0, t, -1.0, self.scratch)?;
        }
        Ok(())
    }
}

/// What one phase keeps besides its fields.
#[derive(Debug, Clone, Copy)]
struct Phase {
    mat: Material,
    /// α_k per cell (clipped) and per face.
    alpha: Buf,
    alpha_f: Buf,
    /// The convecting flux α_k,f ṁ_k.
    conv: Buf,
    /// The implicit sink K V − Σ_f α_k,f ṁ_k per cell.
    sink: Buf,
    /// The explicit interphase source per cell (N).
    src: Buf3,
    /// α_k (∇p − b_k) of the rows.
    gp: Buf3,
    /// uⁿ.
    u_old: Buf3,
    /// The old-level Rhie–Chow difference ṁ − ρ ū·S.
    x_old: Buf,
    /// c_f of the pressure correction.
    cf: Buf,
    /// ρ_k.
    rho: f64,
}

/// The totals of one dispersed phase (several phases only).
#[derive(Debug, Clone, Default, Serialize, Deserialize, schemars::JsonSchema, PartialEq)]
pub struct PhaseTotals {
    /// Name of the phase.
    pub name: String,
    /// Volume of the phase at the start (m³).
    pub volume_start: f64,
    /// Volume now (m³).
    pub volume: f64,
    /// Volume that left through the boundaries (m³, net).
    pub volume_out: f64,
    /// Volume clipped to keep 0 ≤ α ≤ 1 (m³, signed sum).
    pub clipped_volume: f64,
    /// Sub-steps of α in the last step.
    pub substeps: usize,
    /// Iterations of the implicit dispersion of α in the last step.
    pub dispersion_iterations: usize,
    /// Smallest and largest α of the phase after the last step.
    pub alpha_range: [f64; 2],
    /// The largest momentum residual of the phase in the last outer
    /// iteration.
    pub residual: f64,
}

/// The totals of a run (for `result.json` and `two_fluid.csv`). With
/// several dispersed phases the volumes are sums over the phases and
/// `phases` has the totals of each.
#[derive(Debug, Clone, Default, Serialize, Deserialize, schemars::JsonSchema, PartialEq)]
pub struct Totals {
    /// Dispersed volume at the start (m³).
    pub volume_start: f64,
    /// Dispersed volume now (m³).
    pub volume: f64,
    /// Dispersed volume that left through the boundaries (m³, net).
    pub volume_out: f64,
    /// Dispersed volume clipped to keep 0 ≤ α ≤ 1 (m³, signed sum).
    pub clipped_volume: f64,
    /// Sub-steps of α in the last step (the largest of the phases).
    pub substeps: usize,
    /// Iterations of the implicit dispersion of α in the last step (the
    /// largest of the phases).
    pub dispersion_iterations: usize,
    /// Smallest and largest total dispersed fraction after the last step.
    pub alpha_range: [f64; 2],
    /// The largest momentum residual of the dispersed phases in the last
    /// outer iteration.
    pub gas_residual: f64,
    /// The totals of each dispersed phase (more than one phase).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub phases: Vec<PhaseTotals>,
    /// The largest |α_l + Σ α_k − 1| of the last step, α_l advected with
    /// its own flux as a check on the remainder form (more than one
    /// phase).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha_sum_error: Option<f64>,
    /// Volume removed to keep the total dispersed fraction below
    /// [`TOTAL_MAX`] (m³, more than one phase).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub sum_clipped_volume: f64,
    /// The volume of the cells where the liquid is no longer the
    /// continuous phase, its share below one half (m³; MP5e,
    /// `[two_fluid.blending]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid_dispersed_volume: Option<f64>,
    /// The smallest continuity share of the liquid after the last step
    /// (MP5e).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid_share_min: Option<f64>,
    /// The boiling (MP4).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boiling: Option<BoilingTotals>,
    /// The energy of the phases (MP5c).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy: Option<EnergyTotals>,
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// The header of `two_fluid.csv` (`boiling`: with the columns of MP4;
/// `names`: the phases when there are several, MP5; `blending`: the
/// columns of MP5e; `energy`: those of MP5c).
pub fn csv_head(boiling: bool, names: &[String], blending: bool, energy: bool) -> String {
    let mut h = String::from(
        "step,time,volume,volume_out,clipped,substeps,dispersion_iterations,alpha_min,alpha_max,\
         gas_residual",
    );
    if names.len() > 1 {
        h.push_str(",alpha_sum_error,sum_clipped");
        for n in names {
            h.push_str(&format!(",volume_{n},alpha_max_{n}"));
        }
    }
    if blending {
        h.push_str(",liquid_dispersed_volume,liquid_share_min");
    }
    if boiling {
        h.push_str(
            ",wall_heat,wall_evaporation_heat,wall_vapour_heat,wall_vapour,interface_vapour,\
             max_wall_temperature,enthalpy_out,energy_iterations_liquid,energy_iterations_vapour",
        );
    }
    if energy {
        h.push_str(
            ",heat,wall_heat,enthalpy_out,heat_imbalance_relative,volume_source_max,\
             liquid_temperature_min,liquid_temperature_max",
        );
        for n in names {
            h.push_str(&format!(
                ",temperature_{n}_min,temperature_{n}_max,density_{n}_min,density_{n}_max"
            ));
        }
    }
    h
}

/// Iterations of the implicit dispersion of α at most (D354).
const DISPERSION_MAX_ITER: usize = 2000;

/// The largest total dispersed fraction (MP5): where the advection of
/// several phases overshoots it, the phases are scaled down together and
/// the volume is booked in `sum_clipped_volume`.
pub const TOTAL_MAX: f64 = 1.0 - 1e-5;

/// One dispersed phase: its own fields and momentum rows, its closures
/// against the liquid and its fraction (MP5, D380).
#[derive(Debug)]
struct Disp {
    name: String,
    /// The constants of the phase (the liquid's are the same in every
    /// phase's).
    k: k::Constants<f64>,
    ph: Phase,
    /// The fields and work of the phase (swapped with the flow's for its
    /// operations).
    f: Fields,
    w: Work,
    /// α of the inflow per boundary face
    /// ([`foehncraft_kernels::vof::CLOSED`]: no flow).
    alpha_b: Buf,
    grad_alpha: Buf3,
    gnorm: Buf,
    kv: Buf,
    /// The virtual mass of the phase over the step, C_VM ρ_l α_l α_k V/Δt
    /// (kg/s; 0 without virtual mass): the coupling of the two time terms,
    /// which the partial elimination makes implicit as the drag.
    kv_vm: Buf,
    fv: Buf3,
    mu_bit: Buf,
    disp: Buf,
    /// The dispersion conductance of the α equation per face (D354).
    td: Buf,
    /// The continuity share of the phase per cell (MP5e blending).
    share: Option<Buf>,
    /// The drag of the phase's rows with the liquid and every other
    /// dispersed phase, K V + Σ_m K_km V (MP5e, several phases).
    kv_row: Option<Buf>,
    /// The velocity of the phase at the start of the outer iteration: the
    /// lagged velocity of the drag between dispersed phases (MP5e).
    u_lag: Option<Buf3>,
    alpha_host: Vec<f64>,
    velocity: [Vec<f64>; 3],
    totals: PhaseTotals,
}

/// The blending of the continuous phases (MP5e, `[two_fluid.blending]`).
#[derive(Debug, Clone)]
struct Blend {
    /// The fractions from which a phase begins to be and is fully
    /// continuous.
    start: f64,
    full: f64,
    /// The liquid's continuity share per cell and per face (upwind of the
    /// liquid's flux, the inflow's share at the inflows).
    share_l: Buf,
    share_lf: Buf,
    /// The liquid's share of the inflow per boundary face.
    share_b: Buf,
    /// α_l s_l per cell and α_l,f s_l,f per face: the liquid fraction of
    /// the virtual mass, which acts between bubbles and a continuous
    /// liquid.
    vm_al: Buf,
    vm_alf: Buf,
    /// K V of each pair of dispersed phases (`k::pair_index`; several
    /// phases).
    pairs: Vec<Buf>,
    /// The liquid's share per cell of the end of the last step (host).
    share_host: Vec<f64>,
}

/// The wall-clock seconds of the parts of the two-fluid steps of a run
/// (MP5a): what one more dispersed phase costs.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Timing {
    /// The transport of the fractions of all phases (with the phase
    /// change of the boiling).
    pub transport: f64,
    /// The interphase arrays (drag, lift, wall force, dispersion).
    pub interphase: f64,
    /// The momentum rows and solves of each dispersed phase.
    pub dispersed: Vec<f64>,
    /// The momentum rows and solves of the liquid.
    pub liquid: f64,
    /// The elimination of the drag and the predicted fluxes.
    pub elimination: f64,
    /// The pressure equation and the corrections of all phases.
    pub pressure: f64,
    /// The turbulence model of the liquid.
    pub turbulence: f64,
    /// The rest of the steps (old levels, energy of the boiling, host
    /// copies).
    pub rest: f64,
}

impl Timing {
    /// The seconds of all parts.
    pub fn total(&self) -> f64 {
        self.transport
            + self.interphase
            + self.dispersed.iter().sum::<f64>()
            + self.liquid
            + self.elimination
            + self.pressure
            + self.turbulence
            + self.rest
    }

    /// One line for the log: the seconds per part and the share of one
    /// dispersed phase.
    pub fn line(&self, names: &[String]) -> String {
        let total = self.total().max(f64::MIN_POSITIVE);
        let mut s = format!(
            "two-fluid seconds: transport {:.2}, interphase {:.2}",
            self.transport, self.interphase
        );
        for (n, t) in names.iter().zip(&self.dispersed) {
            s.push_str(&format!(", momentum {n} {t:.2}"));
        }
        let mean = self.dispersed.iter().sum::<f64>() / self.dispersed.len().max(1) as f64;
        s.push_str(&format!(
            ", momentum liquid {:.2}, elimination {:.2}, pressure {:.2}, turbulence {:.2}, rest \
             {:.2}; total {:.2}, the momentum of one dispersed phase {:.1} % of it",
            self.liquid,
            self.elimination,
            self.pressure,
            self.turbulence,
            self.rest,
            self.total(),
            100.0 * mean / total
        ));
        s
    }
}

/// The two-fluid state of a flow.
#[derive(Debug)]
pub struct TwoFluid {
    /// The settings.
    pub section: TwoFluidSection,
    /// The constants of the kernels (those of the first dispersed phase;
    /// the liquid's are the same in all).
    pub k: k::Constants<f64>,
    /// The dispersed phases.
    disp: Vec<Disp>,
    liq: Phase,
    /// α_l of the inflow per boundary face
    /// ([`foehncraft_kernels::vof::CLOSED`]: no flow).
    alpha_lb: Buf,
    /// The total dispersed fraction (several phases).
    alpha_tot: Buf,
    /// Σ K V and Σ μ_BIT of the phases (several phases).
    kv_sum: Buf,
    mu_bit_sum: Buf,
    alpha_new: Buf,
    flux: Buf,
    clipped: Buf,
    work: Buf,
    wall_y: Buf,
    /// The cell size h (the dispersion limiter, D354).
    cell_h: Buf,
    wall_n: Buf3,
    /// μ_l + μ_t per face (the turbulence model's face viscosity).
    mu_eff: Buf,
    /// The material of the turbulence model: ρ_l everywhere.
    turb: Material,
    tmp: Buf,
    tmp3: Buf3,
    tmp_f: Buf,
    /// The liquid velocity of the rows of the dispersed phases (the
    /// elimination).
    u_lag: Buf3,
    cv: Buf,
    mv: Buf,
    /// The cell volumes, α of the step start, the change of the step and
    /// the liquid's check.
    vol: Buf,
    alpha_n: Buf,
    delta: Buf,
    alpha_chk: Buf,
    volume: Vec<f64>,
    /// The boiling (MP4).
    boil: Option<Box<boiling::Boil>>,
    /// The energy of the phases (MP5c).
    energy: Option<Box<heat::Energy>>,
    /// The blending of the continuous phases (MP5e).
    blend: Option<Blend>,
    /// The turbulence of the phases (MP5b).
    pt: Option<Box<phase_turbulence::PhaseTurb>>,
    /// The hydrostatic rows of the walls that are not parallel to gravity
    /// (MP5e): per cell −Σ w_f (g·r̃_f) over its wall and symmetry faces,
    /// and a cell buffer for ρ_mix − ρ_l; `None` where every such face is
    /// parallel to gravity ([`wall_rows`]).
    wall_hydro: Option<(Buf3, Buf)>,
    /// The face-based pressure force (D555, `pressure_force = "face"`): its
    /// buffers and g·d per face.
    force: Option<(ForceBufs, Buf)>,
    /// The rotating zones (`[[mrf]]`, step 36, CV5).
    rotation: Option<Rotation>,
    /// The totals.
    pub totals: Totals,
    /// The seconds of the parts of the steps.
    pub timing: Timing,
    /// The total dispersed fraction per cell of the end of the last step
    /// (host).
    pub alpha_host: Vec<f64>,
    /// The velocity of the first dispersed phase of the end of the last
    /// step (host).
    pub gas_velocity: [Vec<f64>; 3],
}

/// The terminal rise speed (m/s) of a bubble of the constants `c` in still
/// liquid: K(U) U = (ρ_l − ρ_g) |g| α, by fixed-point iteration.
pub fn terminal_speed(c: &k::Constants<f64>) -> f64 {
    let g = (c.g[0] * c.g[0] + c.g[1] * c.g[1] + c.g[2] * c.g[2]).sqrt();
    if g == 0.0 {
        return 0.0;
    }
    let a = 1e-3;
    let mut u: f64 = 0.1;
    for _ in 0..200 {
        let kk = k::drag_k(c, a, u);
        let n = a * (c.rho_l - c.rho_g) * g / kk;
        if (n - u).abs() < 1e-12 * u.max(1e-12) {
            u = n;
            break;
        }
        u = 0.5 * (u + n);
    }
    u
}

impl TwoFluid {
    /// The constants of each dispersed phase of `case`.
    pub fn constants_all(case: &crate::case::FlowCase) -> Result<Vec<k::Constants<f64>>> {
        let t = &case.two_fluid;
        let turbulent = case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar;
        let bit = t
            .turbulence
            .as_ref()
            .is_some_and(|s| s.bubble_induced == BubbleInduced::Ma2017);
        let ph = t.dispersed();
        anyhow::ensure!(!ph.is_empty(), "[two_fluid.gas] or [[two_fluid.phase]]");
        Ok(ph
            .iter()
            .map(|g| k::Constants {
                rho_l: case.rho(),
                rho_g: g.density,
                mu_l: case.mu(),
                mu_g: g.viscosity,
                sigma: g
                    .surface_tension
                    .or_else(|| t.boiling.as_ref().and_then(boiling::surface_tension))
                    .unwrap_or(0.0),
                d: g.diameter,
                g: case.gravity.as_ref().map(|g| g.vector).unwrap_or([0.0; 3]),
                lift: match g.lift {
                    Lift::Tomiyama => k::LIFT_TOMIYAMA,
                    Lift::Constant => k::LIFT_CONSTANT,
                    Lift::None => k::LIFT_NONE,
                },
                c_lift: g.lift_coefficient.unwrap_or(0.0),
                lift_damping: u32::from(g.lift_wall_damping),
                wall: match g.wall_lubrication {
                    WallLubrication::Hosokawa => k::WALL_HOSOKAWA,
                    WallLubrication::None => k::WALL_NONE,
                },
                c_td: if turbulent {
                    g.turbulent_dispersion.unwrap_or(1.0)
                } else {
                    0.0
                },
                // (MP5b: with the bubbles' sources in k and ε or ω, Sato's
                // viscosity only when it is asked for: both describe the
                // turbulence the bubbles make)
                sato: g
                    .bubble_viscosity
                    .unwrap_or(if turbulent && !bit { 0.6 } else { 0.0 }),
                alpha_min: 1e-6,
                d_l: t.blending.as_ref().map_or(0.0, |b| b.liquid_diameter),
            })
            .collect())
    }

    /// The constants of the first dispersed phase of `case`.
    pub fn constants(case: &crate::case::FlowCase) -> Result<k::Constants<f64>> {
        Ok(Self::constants_all(case)?[0])
    }

    /// The continuity source per cell (m³/s, −the volume made) of the
    /// phase change (MP4) or of the density change (MP5c).
    fn volume_source(&self) -> Option<Buf> {
        match (&self.boil, &self.energy) {
            (Some(b), _) => Some(b.source()),
            (None, Some(e)) => e.source(),
            (None, None) => None,
        }
    }

    /// One row of `cavitation.csv` after step `n` at `time` (step 36,
    /// CV1), `None` without cavitation.
    pub fn cavitation_row(&self, n: usize, time: f64) -> Option<String> {
        let c = self.totals.energy.as_ref()?.cavitation.as_ref()?;
        Some(format!(
            "{n},{time:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{}",
            c.vapour_volume,
            c.vaporised,
            c.condensed,
            c.vaporised_sum,
            c.condensed_sum,
            c.margin_min,
            c.bubbles,
            c.diameter_max,
            c.iterations
        ))
    }

    /// One row of `erosion.csv` after step `n` at `time` (step 36, CV6),
    /// `None` without the indicators.
    pub fn erosion_row(&self, n: usize, time: f64) -> Option<String> {
        let c = self.totals.energy.as_ref()?.cavitation.as_ref()?;
        Some(c.erosion.as_ref()?.csv_row(n, time))
    }

    /// Writes `erosion_<wall>.csv` (step 36, CV6).
    pub fn write_erosion(
        &self,
        out: &std::path::Path,
        case: &str,
        at: (usize, Option<f64>),
    ) -> Result<()> {
        match &self.energy {
            Some(e) => e.write_erosion(out, case, at),
            None => Ok(()),
        }
    }

    /// The vapour pressure (Pa) of cavitation at the liquid temperature
    /// `t` (K); `None` without `[two_fluid.cavitation]`.
    pub fn vapour_pressure(&self, t: f64) -> Option<f64> {
        self.energy.as_ref()?.vapour_pressure(t)
    }

    /// One row of `two_fluid.csv` after step `n` at `time`.
    pub fn csv_row(&self, n: usize, time: f64) -> String {
        let t = &self.totals;
        let mut r = format!(
            "{n},{time:e},{:e},{:e},{:e},{},{},{:e},{:e},{:e}",
            t.volume,
            t.volume_out,
            t.clipped_volume,
            t.substeps,
            t.dispersion_iterations,
            t.alpha_range[0],
            t.alpha_range[1],
            t.gas_residual
        );
        if t.phases.len() > 1 {
            r.push_str(&format!(
                ",{:e},{:e}",
                t.alpha_sum_error.unwrap_or(0.0),
                t.sum_clipped_volume
            ));
            for p in &t.phases {
                r.push_str(&format!(",{:e},{:e}", p.volume, p.alpha_range[1]));
            }
        }
        if let (Some(v), Some(s)) = (t.liquid_dispersed_volume, t.liquid_share_min) {
            r.push_str(&format!(",{v:e},{s:e}"));
        }
        if let Some(b) = &t.boiling {
            r.push_str(&format!(
                ",{:e},{:e},{:e},{:e},{:e},{:e},{:e},{},{}",
                b.wall_heat,
                b.wall_evaporation_heat,
                b.wall_vapour_heat,
                b.wall_vapour,
                b.interface_vapour,
                b.max_wall_temperature,
                b.enthalpy_out,
                b.energy_iterations[0],
                b.energy_iterations[1]
            ));
        }
        if let Some(e) = &t.energy {
            r.push_str(&format!(
                ",{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
                e.heat,
                e.wall_heat,
                e.enthalpy_out,
                e.imbalance_relative,
                e.volume_source_max,
                e.liquid_temperature[0],
                e.liquid_temperature[1]
            ));
            for (t, d) in e.phase_temperature.iter().zip(&e.phase_density) {
                r.push_str(&format!(",{:e},{:e},{:e},{:e}", t[0], t[1], d[0], d[1]));
            }
        }
        r
    }

    /// The fractions of the cells and the material arrays of all phases
    /// from the current α of the dispersed phases (device): the total
    /// dispersed fraction, α_l = 1 − that, and α_k ρ_k with the residual
    /// fraction.
    fn refresh_fractions(&self, fl: &mut Flow) -> Result<()> {
        let dev = fl.dev.as_mut();
        let g0 = self.disp[0].ph.alpha;
        let tot = if self.disp.len() == 1 {
            g0
        } else {
            dev.copy(g0, self.alpha_tot)?;
            for d in &self.disp[1..] {
                dev.lincomb(self.alpha_tot, 1.0, self.alpha_tot, 1.0, d.ph.alpha)?;
            }
            self.alpha_tot
        };
        // α_l = 1 − Σ α_k
        dev.lincomb(self.liq.alpha, -1.0, tot, 0.0, tot)?;
        dev.subtract(self.liq.alpha, -1.0)?;
        // α_k ρ_k with the residual fraction
        for ph in self.disp.iter().map(|d| &d.ph).chain([&self.liq]) {
            dev.copy(ph.alpha, ph.mat.rho)?;
            dev.floor(ph.mat.rho, self.k.alpha_min, 1.0, None, self.work)?;
            dev.lincomb(ph.mat.rho, ph.rho, ph.mat.rho, 0.0, ph.mat.rho)?;
        }
        Ok(())
    }

    /// Copies the material of `m` into the device's buffers.
    fn select(fl: &mut Flow, m: &Material, d: &MaterialBufs) -> Result<()> {
        let dev = fl.dev.as_mut();
        dev.copy(m.rho, d.rho)?;
        dev.copy(m.rho_face, d.rho_face)?;
        dev.copy(m.mu, d.mu)?;
        if let Some(b) = d.body {
            for (s, t) in m.body.all().into_iter().zip(b.all()) {
                dev.copy(s, t)?;
            }
        }
        if let Some(j) = d.jump {
            dev.copy(m.jump, j)?;
        }
        Ok(())
    }

    /// Swaps the fields of dispersed phase `i` with the flow's (twice
    /// restores).
    fn swap(&mut self, fl: &mut Flow, i: usize) {
        let d = &mut self.disp[i];
        std::mem::swap(&mut fl.f, &mut d.f);
        std::mem::swap(&mut fl.w, &mut d.w);
    }

    /// The face fractions α_k,f of the volume balance: upwind of the
    /// current phase fluxes, or with the face-based pressure force (D555)
    /// interpolated linearly. At a sharp interface at rest the residual
    /// fraction of each phase drifts towards its own side, so both upwind
    /// fractions of the face come from the cell where the phase is absent:
    /// they add up to zero, the face drops out of the pressure equation and
    /// the pressures of the two layers lose their link. The linear ones add
    /// up to one on every face.
    fn face_fractions(&self, fl: &mut Flow) -> Result<()> {
        let scheme = if self.force.is_some() {
            foehncraft_kernels::vof::SCHEME_LINEAR
        } else {
            foehncraft_kernels::vof::SCHEME_UPWIND
        };
        let g0 = self.disp[0].grad_alpha;
        let dev = fl.dev.as_mut();
        let mut list: Vec<(Phase, Buf, Buf, Buf3)> = self
            .disp
            .iter()
            .map(|d| (d.ph, d.f.mass_flux, d.alpha_b, d.grad_alpha))
            .collect();
        list.push((self.liq, fl.f.mass_flux, self.alpha_lb, g0));
        for (ph, m, ab, grad) in list {
            dev.lincomb(self.flux, 1.0 / ph.rho, m, 0.0, m)?;
            dev.vof(
                VofOp::Faces,
                &VofBufs {
                    flux: Some(self.flux),
                    alpha: Some(ph.alpha),
                    grad: Some(grad),
                    alpha_b: Some(ab),
                    scheme,
                    dt: 0.0,
                    beta: 1.0,
                    out: Some(ph.alpha_f),
                    ..Default::default()
                },
            )?;
        }
        Ok(())
    }

    /// Advances α over `dt` by first-order upwind with the volume flux
    /// `mass`/`rho`, sub-stepped to the Courant limit: α of `alpha` in
    /// place, the face fractions into `alpha_f`. Returns the sub-steps,
    /// and the clipped volume; the volume that leaves through the boundaries
    /// is added to `out`.
    #[allow(clippy::too_many_arguments)]
    fn advect(
        &self,
        fl: &mut Flow,
        alpha: Buf,
        alpha_f: Buf,
        alpha_b: Buf,
        grad: Buf3,
        mass: Buf,
        rho: f64,
        dt: f64,
        out: &mut f64,
    ) -> Result<(usize, f64)> {
        let ni = fl.disc.n_interior;
        let dev = fl.dev.as_mut();
        dev.lincomb(self.flux, 1.0 / rho, mass, 0.0, mass)?;
        dev.vof(
            VofOp::OutflowRate,
            &VofBufs {
                flux: Some(self.flux),
                out: Some(self.work),
                ..Default::default()
            },
        )?;
        let rate = dev.min_max(self.work)?.1;
        let co = rate * dt;
        let n = if co.is_finite() && co > 0.0 {
            ((co / self.section.courant()).ceil() as usize).max(1)
        } else {
            1
        };
        if n > 100_000 {
            // name the cell, so that the cause can be looked at
            let r = dev.download(self.work)?;
            let a = dev.download(alpha)?;
            let c = (0..r.len().min(a.len()))
                .max_by(|&i, &j| r[i].total_cmp(&r[j]))
                .unwrap_or(0);
            let x = &fl.disc.cell_centroid;
            anyhow::bail!(
                "[two_fluid]: {n} sub-steps of α in one time step (outflow Courant number \
                 {co:.3e}, largest in cell {c} at ({:.4}, {:.4}, {:.4}) m with α {:.3e}); \
                 the phase velocity has run away or the time step is far too long",
                x.x[c],
                x.y[c],
                x.z[c],
                a[c]
            );
        }
        let h = dt / n as f64;
        // the outflow of α through the boundary faces: only those cross to
        // the host (GPU plan G1a)
        let boundary: Vec<u32> = (ni as u32..fl.disc.n_faces as u32).collect();
        let fl_host = dev.gather(self.flux, &boundary)?;
        let mut clip = 0.0;
        dev.copy(alpha, self.alpha_n)?;
        for _ in 0..n {
            dev.vof(
                VofOp::Faces,
                &VofBufs {
                    flux: Some(self.flux),
                    alpha: Some(alpha),
                    grad: Some(grad),
                    alpha_b: Some(alpha_b),
                    scheme: foehncraft_kernels::vof::SCHEME_UPWIND,
                    dt: h,
                    beta: 1.0,
                    out: Some(alpha_f),
                    ..Default::default()
                },
            )?;
            dev.vof(
                VofOp::Update,
                &VofBufs {
                    flux: Some(self.flux),
                    alpha_f: Some(alpha_f),
                    alpha: Some(alpha),
                    dt: h,
                    out: Some(self.alpha_new),
                    out2: Some(self.clipped),
                    ..Default::default()
                },
            )?;
            dev.copy(self.alpha_new, alpha)?;
            let c = dev.download(self.clipped)?;
            clip += c.iter().copied().exact_sum();
            // the boundary faces only (GPU plan G1a)
            let af = dev.gather(alpha_f, &boundary)?;
            *out += fl_host.iter().zip(&af).map(|(m, a)| m * a * h).exact_sum();
        }
        Ok((n, clip))
    }

    /// Advances the fractions of all dispersed phases over `dt` with the
    /// volume fluxes of the last step.
    fn advance(&mut self, fl: &mut Flow, dt: f64) -> Result<()> {
        if self.section.transport != Transport::Upwind {
            return self.advance_bounded(fl, dt);
        }
        for i in 0..self.disp.len() {
            self.advance_phase(fl, i, dt)?;
        }
        if self.disp.len() > 1 {
            self.close_fractions(fl, dt)?;
        }
        Ok(())
    }

    /// Advances α of dispersed phase `i`.
    fn advance_phase(&mut self, fl: &mut Flow, i: usize, dt: f64) -> Result<()> {
        let (ph, ab, ga, mg) = {
            let d = &self.disp[i];
            (d.ph, d.alpha_b, d.grad_alpha, d.f.mass_flux)
        };
        let mut out = self.disp[i].totals.volume_out;
        let (n, clip) = self.advect(fl, ph.alpha, ph.alpha_f, ab, ga, mg, ph.rho, dt, &mut out)?;
        self.disp[i].totals.volume_out = out;
        self.disperse(fl, i, dt, n, clip)
    }

    /// The implicit dispersion of α of phase `i` after its advection in
    /// `n` sub-steps (α of the step start in `alpha_n`), and the booking of
    /// the clipped volume `clip`.
    fn disperse(&mut self, fl: &mut Flow, i: usize, dt: f64, n: usize, clip: f64) -> Result<()> {
        let mut clip = clip;
        let (ph, td, kc) = {
            let d = &self.disp[i];
            (d.ph, d.td, d.k)
        };
        let w = fl.w;
        let dev = fl.dev.as_mut();
        let t = &mut self.disp[i].totals;
        t.dispersion_iterations = 0;
        // the dispersion implicit (D354): the drift of the step start
        // drives the whole step, which is stable only for Γ Δt/h² < ½ with
        // Γ = C_TD (ν_t/σ_TD)/α_l (a near-wall layer of α_g ≈ 0.7 in a pipe
        // reached 4, and α and the gas velocity alternated from cell to
        // cell); the backward-Euler correction (V/Δt + Σ_f c_f) δ − Σ_f c_f
        // δ_N = V/Δt δ* of the change δ* = α* − α^n makes the dispersion
        // implicit, keeps the volume and leaves a steady state unchanged
        if kc.c_td > 0.0 && fl.turbulence.is_some() {
            dev.lincomb(self.delta, 1.0, ph.alpha, -1.0, self.alpha_n)?;
            dev.pressure_rows(td, w.zero_face, w.pval, w.prhs)?;
            dev.throughflow(td, self.work)?;
            dev.lincomb(self.work, 1.0, self.work, 1.0 / dt, self.vol)?;
            dev.set_diagonal(w.pval, self.work)?;
            dev.product(w.prhs, 1.0 / dt, self.vol, self.delta)?;
            dev.copy(self.delta, w.pc)?;
            let (it, _) = dev.solve(
                w.pval,
                w.prhs,
                w.pc,
                foehncraft_fv::solver::Preconditioner::Jacobi,
                true,
                1e-10,
                DISPERSION_MAX_ITER,
            )?;
            t.dispersion_iterations = it;
            // (a solve that did not converge keeps the explicit α*)
            if it >= DISPERSION_MAX_ITER {
                t.clipped_volume += clip;
                t.substeps = n;
                return Ok(());
            }
            dev.lincomb(self.alpha_new, 1.0, self.alpha_n, 1.0, w.pc)?;
            // (bounded to [0, 1] as the advection: the update without flux)
            dev.vof(
                VofOp::Update,
                &VofBufs {
                    flux: Some(w.zero_face),
                    alpha_f: Some(ph.alpha_f),
                    alpha: Some(self.alpha_new),
                    dt,
                    out: Some(ph.alpha),
                    out2: Some(self.clipped),
                    ..Default::default()
                },
            )?;
            let c = dev.download(self.clipped)?;
            clip += c.iter().copied().exact_sum();
        }
        t.clipped_volume += clip;
        t.substeps = n;
        Ok(())
    }

    /// After the advection of several phases (MP5, D380): α_l advected with
    /// its own flux is the check of the remainder form (the largest
    /// |α_l + Σ α_k − 1| is booked), and where the phases together exceed
    /// [`TOTAL_MAX`] they are scaled down together.
    fn close_fractions(&mut self, fl: &mut Flow, dt: f64) -> Result<()> {
        let (liq, g0, lm) = (self.liq, self.disp[0].grad_alpha, fl.f.mass_flux);
        // the liquid on a copy of its fraction of the step start
        let chk = self.alpha_chk;
        fl.dev.copy(liq.alpha, chk)?;
        let af = self.tmp_f;
        let mut out = 0.0;
        self.advect(fl, chk, af, self.alpha_lb, g0, lm, liq.rho, dt, &mut out)?;
        let dev = fl.dev.as_mut();
        dev.copy(self.disp[0].ph.alpha, self.alpha_tot)?;
        for d in &self.disp[1..] {
            dev.lincomb(self.alpha_tot, 1.0, self.alpha_tot, 1.0, d.ph.alpha)?;
        }
        dev.lincomb(self.work, 1.0, chk, 1.0, self.alpha_tot)?;
        dev.subtract(self.work, 1.0)?;
        let (lo, hi) = dev.min_max(self.work)?;
        self.totals.alpha_sum_error = Some(lo.abs().max(hi.abs()));
        self.cap_total(fl)
    }

    /// Where the dispersed phases together (in `alpha_tot`) exceed
    /// [`TOTAL_MAX`] they are scaled down together and the volume is
    /// booked.
    fn cap_total(&mut self, fl: &mut Flow) -> Result<()> {
        let dev = fl.dev.as_mut();
        let (_, top) = dev.min_max(self.alpha_tot)?;
        if top > TOTAL_MAX {
            let t = dev.download(self.alpha_tot)?;
            let mut lost = 0.0;
            for d in &self.disp {
                let mut a = dev.download(d.ph.alpha)?;
                for (c, x) in a.iter_mut().enumerate() {
                    if t[c] > TOTAL_MAX {
                        let s = TOTAL_MAX / t[c];
                        lost += *x * (1.0 - s) * self.volume[c];
                        *x *= s;
                    }
                }
                dev.upload(d.ph.alpha, &a)?;
            }
            self.totals.sum_clipped_volume += lost;
        }
        Ok(())
    }

    /// Advances the fractions of all dispersed phases together in the
    /// mixture form (MP5a, [`k::transport_interior`]): with the mixture
    /// volume flux j of the last pressure solution, which is free of
    /// divergence, the fluxes of all phases (the liquid included) add up
    /// to j on every face, so the fractions keep the sum 1 in every
    /// sub-step and the liquid as the remainder is the liquid advected
    /// with its own flux. `alpha_sum_error` is then the volume defect of j
    /// over the step, Δt |Σ_f j_f|/V (the tolerance of the pressure
    /// solution).
    fn advance_bounded(&mut self, fl: &mut Flow, dt: f64) -> Result<()> {
        let np = self.disp.len();
        let ni = fl.disc.n_interior;
        let lm = fl.f.mass_flux;
        let scheme = if self.section.transport == Transport::Bounded {
            k::TRANSPORT_VAN_LEER
        } else {
            k::TRANSPORT_UPWIND
        };
        let courant = self.section.courant();
        let dev = fl.dev.as_mut();
        // j = Σ α_k,f ṁ_k/ρ_k with the face fractions of the pressure
        // equation of the last step
        dev.product(self.mv, 1.0 / self.liq.rho, self.liq.alpha_f, lm)?;
        for d in &self.disp {
            dev.product(self.flux, 1.0 / d.ph.rho, d.ph.alpha_f, d.f.mass_flux)?;
            dev.lincomb(self.mv, 1.0, self.mv, 1.0, self.flux)?;
        }
        if np > 1 {
            dev.net_outflow(self.mv, self.work)?;
            if let Some(b) = self.volume_source() {
                dev.lincomb(self.work, 1.0, self.work, 1.0, b)?;
            }
            let w = dev.download(self.work)?;
            let e = w
                .iter()
                .zip(&self.volume)
                .map(|(x, v)| (x * dt / v).abs())
                .fold(0.0, f64::max);
            self.totals.alpha_sum_error = Some(e);
        }
        // the sub-steps of all phases: the largest outflow Courant number
        // of any phase's own flux
        let mut rate: f64 = 0.0;
        let mut worst = self.liq.alpha;
        for (m, rho, a) in self
            .disp
            .iter()
            .map(|d| (d.f.mass_flux, d.ph.rho, d.ph.alpha))
            .chain([(lm, self.liq.rho, self.liq.alpha)])
        {
            dev.lincomb(self.flux, 1.0 / rho, m, 0.0, m)?;
            dev.vof(
                VofOp::OutflowRate,
                &VofBufs {
                    flux: Some(self.flux),
                    out: Some(self.work),
                    ..Default::default()
                },
            )?;
            let r = dev.min_max(self.work)?.1;
            if r > rate || !r.is_finite() {
                rate = r;
                worst = a;
            }
        }
        let co = rate * dt;
        let n = if co.is_finite() && co > 0.0 {
            ((co / courant).ceil() as usize).max(1)
        } else {
            1
        };
        if n > 100_000 {
            let a = dev.download(worst)?;
            let (lo, hi) = a
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &x| {
                    (l.min(x), h.max(x))
                });
            anyhow::bail!(
                "[two_fluid]: {n} sub-steps of α in one time step (outflow Courant number \
                 {co:.3e}; the fraction of the fastest phase is between {lo:.3e} and {hi:.3e}); \
                 a phase velocity has run away or the time step is far too long"
            );
        }
        let h = dt / n as f64;
        // α of the step start of each phase (the implicit dispersion), in
        // the sink buffers that the momentum rows fill later
        for d in &self.disp {
            dev.copy(d.ph.alpha, d.ph.sink)?;
        }
        dev.fill(self.tmp_f, 1.0)?;
        let mut clip = vec![0.0; np];
        let mut out: Vec<f64> = self.disp.iter().map(|d| d.totals.volume_out).collect();
        for _ in 0..n {
            for d in &self.disp {
                dev.vof(
                    VofOp::Gradient,
                    &VofBufs {
                        alpha: Some(d.ph.alpha),
                        out: Some(self.work),
                        out3: Some(d.grad_alpha),
                        ..Default::default()
                    },
                )?;
            }
            dev.two_fluid_transport(&TransportBufs {
                phases: self
                    .disp
                    .iter()
                    .map(|d| TransportPhase {
                        alpha: d.ph.alpha,
                        grad: d.grad_alpha,
                        alpha_b: d.alpha_b,
                        mass: d.f.mass_flux,
                        rho: d.ph.rho,
                        out: d.ph.conv,
                    })
                    .collect(),
                mass_l: lm,
                rho_l: self.liq.rho,
                mix: self.mv,
                scheme,
            })?;
            for (i, d) in self.disp.iter().enumerate() {
                // (the flux of the fraction is whole: face value 1)
                dev.vof(
                    VofOp::Update,
                    &VofBufs {
                        flux: Some(d.ph.conv),
                        alpha_f: Some(self.tmp_f),
                        alpha: Some(d.ph.alpha),
                        dt: h,
                        out: Some(self.alpha_new),
                        out2: Some(self.clipped),
                        ..Default::default()
                    },
                )?;
                dev.copy(self.alpha_new, d.ph.alpha)?;
                let c = dev.download(self.clipped)?;
                clip[i] += c.iter().copied().exact_sum();
                let g = dev.download(d.ph.conv)?;
                out[i] += (ni..g.len()).map(|f| g[f] * h).exact_sum();
            }
        }
        for i in 0..np {
            self.disp[i].totals.volume_out = out[i];
            let old = self.disp[i].ph.sink;
            fl.dev.copy(old, self.alpha_n)?;
            self.disperse(fl, i, dt, n, clip[i])?;
        }
        if np > 1 {
            let dev = fl.dev.as_mut();
            dev.copy(self.disp[0].ph.alpha, self.alpha_tot)?;
            for d in &self.disp[1..] {
                dev.lincomb(self.alpha_tot, 1.0, self.alpha_tot, 1.0, d.ph.alpha)?;
            }
            self.cap_total(fl)?;
        }
        Ok(())
    }

    /// The continuity shares of all phases and the drag between dispersed
    /// phases of the current fields (MP5e; nothing without blending), at
    /// the first outer iteration of a step, as the other cell arrays: the
    /// liquid's share per cell and per face, its virtual-mass fractions
    /// α_l s_l, and K V of each pair of dispersed phases.
    fn blend_shares(&self, fl: &mut Flow) -> Result<()> {
        let Some(b) = &self.blend else {
            return Ok(());
        };
        let lm = fl.f.mass_flux;
        let dev = fl.dev.as_mut();
        dev.two_fluid_blend(&BlendBufs {
            alpha: self.disp.iter().map(|d| d.ph.alpha).collect(),
            u: self.disp.iter().map(|d| d.f.u).collect(),
            k: self.disp.iter().map(|d| d.k).collect(),
            start: b.start,
            full: b.full,
            share: self
                .disp
                .iter()
                .map(|d| d.share.context("the share of a dispersed phase"))
                .collect::<Result<_>>()?,
            share_l: b.share_l,
            pairs: b.pairs.clone(),
        })?;
        // the face share upwind of the liquid's volume flux
        dev.lincomb(self.flux, 1.0 / self.liq.rho, lm, 0.0, lm)?;
        dev.vof(
            VofOp::Faces,
            &VofBufs {
                flux: Some(self.flux),
                alpha: Some(b.share_l),
                grad: Some(self.disp[0].grad_alpha),
                alpha_b: Some(b.share_b),
                scheme: foehncraft_kernels::vof::SCHEME_UPWIND,
                dt: 0.0,
                beta: 1.0,
                out: Some(b.share_lf),
                ..Default::default()
            },
        )?;
        dev.product(b.vm_al, 1.0, self.liq.alpha, b.share_l)?;
        dev.product(b.vm_alf, 1.0, self.liq.alpha_f, b.share_lf)?;
        Ok(())
    }

    /// The liquid fraction of the virtual mass per cell: α_l, with the
    /// blending α_l s_l (MP5e).
    fn vm_al(&self) -> Buf {
        self.blend.as_ref().map_or(self.liq.alpha, |b| b.vm_al)
    }

    /// The liquid fraction of the virtual mass per face (as
    /// [`Self::vm_al`]).
    fn vm_alf(&self) -> Buf {
        self.blend.as_ref().map_or(self.liq.alpha_f, |b| b.vm_alf)
    }

    /// The interphase arrays of the current fields: K V, the lift and wall
    /// forces, μ_BIT, D, the cell forces b_k and the face arrays of every
    /// dispersed phase against the liquid, and the sums the liquid takes.
    ///
    /// The cell arrays (K V, the lift and wall forces, μ_BIT, D, b_k) are
    /// those of the first outer iteration of the step (`first`), with the
    /// slip of the last step: K grows about 25-fold from the Stokes value
    /// at zero slip to the distorted regime, and renewed in every
    /// iteration it made the outer iterations swing at the inlet corner of
    /// a pipe (gas radial velocity ±7 m/s from one iteration to the next).
    /// With the drag linear in the step the partial elimination is exact.
    /// The face arrays follow μ_t in every iteration.
    fn interphase(&self, fl: &mut Flow, first: bool) -> Result<()> {
        if first {
            self.blend_shares(fl)?;
        }
        let nu_t = fl.turbulence.as_ref().map(|t| t.nu_t_buf());
        let lf = fl.f;
        let several = self.disp.len() > 1;
        let tot = several.then_some(self.alpha_tot);
        let share_l = self.blend.as_ref().map(|b| b.share_l);
        let dev = fl.dev.as_mut();
        for (i, d) in self.disp.iter().enumerate() {
            if first {
                dev.vof(
                    VofOp::Gradient,
                    &VofBufs {
                        alpha: Some(d.ph.alpha),
                        out: Some(d.gnorm),
                        out3: Some(d.grad_alpha),
                        ..Default::default()
                    },
                )?;
                // (the liquid's cell force: the phases' reactions add up)
                let body_l = if i == 0 { self.liq.mat.body } else { self.tmp3 };
                dev.two_fluid(
                    TwoFluidOp::Cells,
                    &TwoFluidBufs {
                        alpha: Some(d.ph.alpha),
                        alpha_tot: tot,
                        ul: Some(lf.u),
                        ug: Some(d.f.u),
                        grad_ul: Some(lf.grad_u),
                        wall_y: Some(self.wall_y),
                        wall_n: Some(self.wall_n),
                        nu_t,
                        grad_alpha: Some(d.grad_alpha),
                        cell_h: Some(self.cell_h),
                        kv: Some(d.kv),
                        fv: Some(d.fv),
                        mu_bit: Some(d.mu_bit),
                        disp: Some(d.disp),
                        body_g: Some(d.ph.mat.body),
                        body_l: Some(body_l),
                        // the local bubble size of wall boiling (MP4) or of
                        // cavitation (step 36)
                        diam: if i == 0
                            && let Some(b) = self.boil.as_ref()
                        {
                            Some(b.diameter())
                        } else {
                            self.energy.as_deref().and_then(|e| e.bubble_diameter(i))
                        },
                        share_l,
                        share_g: d.share,
                        ..Default::default()
                    },
                    &d.k,
                )?;
                if i > 0 {
                    for (a, b) in self.liq.mat.body.all().into_iter().zip(self.tmp3.all()) {
                        dev.lincomb(a, 1.0, a, 1.0, b)?;
                    }
                }
            }
        }
        // the hydrostatic rows of the walls (MP5e): each phase's cell force
        // takes (ρ_mix − ρ_l) times the part of g that the zero-gradient
        // rows of the walls leave out of the pressure gradient
        if let (Some((h, ex)), true) = (self.wall_hydro, first) {
            dev.fill(ex, 0.0)?;
            for d in &self.disp {
                dev.lincomb(ex, 1.0, ex, d.k.rho_g - d.k.rho_l, d.ph.alpha)?;
            }
            let bodies =
                std::iter::once(self.liq.mat.body).chain(self.disp.iter().map(|d| d.ph.mat.body));
            for body in bodies {
                for (b, hc) in body.all().into_iter().zip(h.all()) {
                    dev.product(self.tmp, 1.0, ex, hc)?;
                    dev.lincomb(b, 1.0, b, 1.0, self.tmp)?;
                }
            }
        }
        // the weight and the density of the mixture that the face-based
        // pressure force sees (D555, [`k::mixture_weight`]), with the
        // eliminated D_k of the last iteration (of the last step in the
        // first one) and the slip of the step start, then the jumps and
        // densities of the faces
        if let Some((b, _)) = &self.force {
            let weight = |ph: &Phase, d: Buf, kv: Buf| WeightPhase {
                alpha: ph.alpha,
                d,
                rho: ph.rho,
                kv,
                u: ph.u_old,
            };
            let w = WeightBufs {
                g: self.k.g,
                alpha_min: self.k.alpha_min,
                phases: (self.disp.iter())
                    .map(|d| weight(&d.ph, d.w.d, d.kv))
                    .collect(),
                liquid: weight(&self.liq, fl.w.d, self.disp[0].kv),
            };
            dev.two_fluid_weight(&w, b)?;
            dev.two_fluid_jump(b)?;
        }
        if several && first {
            dev.copy(self.disp[0].kv, self.kv_sum)?;
            dev.copy(self.disp[0].mu_bit, self.mu_bit_sum)?;
            for d in &self.disp[1..] {
                dev.lincomb(self.kv_sum, 1.0, self.kv_sum, 1.0, d.kv)?;
                dev.lincomb(self.mu_bit_sum, 1.0, self.mu_bit_sum, 1.0, d.mu_bit)?;
            }
            // (MP5e: the rows of a dispersed phase carry its drag with the
            // liquid and with every other dispersed phase)
            if let Some(b) = self.blend.as_ref().filter(|b| !b.pairs.is_empty()) {
                let np = self.disp.len();
                for (i, d) in self.disp.iter().enumerate() {
                    let Some(row) = d.kv_row else { continue };
                    dev.copy(d.kv, row)?;
                    for m in (0..np).filter(|&m| m != i) {
                        let q = b.pairs[k::pair_index(np, i.min(m), i.max(m))];
                        dev.lincomb(row, 1.0, row, 1.0, q)?;
                    }
                }
            }
        }
        let bit = if several {
            self.mu_bit_sum
        } else {
            self.disp[0].mu_bit
        };
        for (i, d) in self.disp.iter().enumerate() {
            let off_l = if i == 0 {
                self.liq.mat.jump
            } else {
                self.tmp_f
            };
            dev.two_fluid(
                TwoFluidOp::Faces,
                &TwoFluidBufs {
                    alpha: Some(d.ph.alpha),
                    alpha_b: Some(d.alpha_b),
                    alpha_gf: Some(d.ph.alpha_f),
                    alpha_lf: Some(self.liq.alpha_f),
                    mu_eff: Some(self.mu_eff),
                    mu_bit: Some(bit),
                    disp: Some(d.disp),
                    mu_g: Some(d.ph.mat.mu),
                    mu_l: Some(self.liq.mat.mu),
                    off_g: Some(d.ph.mat.jump),
                    off_l: Some(off_l),
                    td: Some(d.td),
                    share_l,
                    ..Default::default()
                },
                &d.k,
            )?;
            if i > 0 {
                dev.lincomb(self.liq.mat.jump, 1.0, self.liq.mat.jump, 1.0, self.tmp_f)?;
            }
        }
        // (D555: the offsets of the fluxes take the weight of the mixture in
        // place of the phase's own; the difference drives the slip, which the
        // cell velocities carry)
        if let Some((b, gd)) = &self.force {
            for d in &self.disp {
                let j = d.ph.mat.jump;
                dev.lincomb(j, 1.0, j, d.k.rho_l - d.k.rho_g, *gd)?;
                dev.lincomb(j, 1.0, j, 1.0, b.offset)?;
            }
            let j = self.liq.mat.jump;
            dev.lincomb(j, 1.0, j, 1.0, b.offset)?;
        }
        // (MP5b: the phases with their own turbulence take their own eddy
        // viscosity)
        phase_turbulence::phase_viscosity(fl, self)?;
        // (D555: no stress of a phase across the interface where it ends)
        if self.force.is_some() {
            for ph in self.disp.iter().map(|d| &d.ph).chain([&self.liq]) {
                fl.dev.two_fluid_stress(ph.alpha, ph.mat.mu)?;
            }
        }
        Ok(())
    }

    /// The face-based pressure force (D555) in place of the pressure
    /// gradient of the flow's fields: ∇p → G + B with G the part of the
    /// faces' jumps that the weight B of the mixture leaves
    /// ([`k::face_force`]). The rows then take α_k (G + B − (ρ_k − ρ_l) g):
    /// the acceleration of the mixture, zero at rest in every cell, plus
    /// the buoyancy of the phase in the mixture, which moves no net volume
    /// and vanishes where a phase is alone.
    fn pressure_force(&self, fl: &mut Flow) -> Result<()> {
        if let Some((b, _)) = &self.force {
            let f = fl.f;
            fl.dev
                .two_fluid_force(b, true, f.p, Mask::Pressure, f.pb, f.grad_p)?;
        }
        Ok(())
    }

    /// The cell force of the Rhie–Chow flux of a phase of density `rho` in
    /// the device's material buffers (D555): the weight of the mixture in
    /// place of the phase's own, as its face offsets.
    fn flux_body(&self, fl: &mut Flow, d: &MaterialBufs, rho: f64) -> Result<()> {
        let (Some((b, _)), Some(body)) = (&self.force, d.body) else {
            return Ok(());
        };
        for ((x, m), g) in (body.all().into_iter()).zip(b.body.all()).zip(self.k.g) {
            fl.dev.lincomb(x, 1.0, x, 1.0, m)?;
            fl.dev.subtract(x, (rho - self.liq.rho) * g)?;
        }
        Ok(())
    }

    /// The momentum equation of dispersed phase `which` (`Some(i)`, its
    /// fields swapped in) or of the liquid (`None`) in the flow's fields,
    /// solved with the drag implicit on its own diagonal and the other
    /// phases lagged; `w.d`, `w.ds`, `w.dc` stay V/a of the row (the
    /// elimination adds α_k and the drag).
    fn momentum(
        &self,
        fl: &mut Flow,
        which: Option<usize>,
        dt: f64,
        alpha: f64,
        d: &MaterialBufs,
        res: &mut Residuals,
    ) -> Result<()> {
        let ph = match which {
            Some(i) => self.disp[i].ph,
            None => self.liq,
        };
        Self::select(fl, &ph.mat, d)?;
        let t = Instant::now();
        fl.update_boundaries()?;
        fl.gradients()?;
        self.pressure_force(fl)?;
        if alpha < 1.0 {
            fl.relaxation_term(alpha)?;
            if let Some(r) = &self.rotation {
                // (of the absolute flux)
                let x = fl.w.relax;
                fl.dev.lincomb(x, 1.0, x, (1.0 - alpha) * ph.rho, r.unit)?;
            }
        }
        let (f, w) = (fl.f, fl.w);
        {
            let dev = fl.dev.as_mut();
            // the convecting flux α_k,f ṁ_k and the sink K V − Σ α_k,f ṁ_k
            let vm = self.section.virtual_mass.unwrap_or(0.0);
            if vm > 0.0 || self.force.is_some() {
                // (with virtual mass α_k,f upwind of the CURRENT flux of the
                // outer iteration, not of the step start: where the flux
                // of a face turned in the iterations, the step-start α_k,f
                // is that of the other cell, and an empty cell beside a
                // full one lost momentum at the full cell's fraction; the
                // sink −Σ α_k,f ṁ_k then outweighed its time term, the
                // diagonal fell to 1/250 of its neighbours' and the phase
                // velocity ran away within one step (the turbulent pipe
                // at 0.514 s, ahead of the gas front, with lift and
                // turbulent dispersion turning the flux). The added
                // inertia multiplies that flux by C_VM ρ_l/ρ_k, 400-800
                // for gas in water, so this matters only with it; without
                // virtual mass the step-start fractions stay (results bit
                // for bit as before). With the face-based pressure force the
                // fractions of the step start are the linear ones of the
                // volume balance, D555.)
                let (ab, grad) = match which {
                    Some(i) => (self.disp[i].alpha_b, self.disp[i].grad_alpha),
                    None => (self.alpha_lb, self.disp[0].grad_alpha),
                };
                dev.lincomb(self.flux, 1.0 / ph.rho, f.mass_flux, 0.0, f.mass_flux)?;
                dev.vof(
                    VofOp::Faces,
                    &VofBufs {
                        flux: Some(self.flux),
                        alpha: Some(ph.alpha),
                        grad: Some(grad),
                        alpha_b: Some(ab),
                        scheme: foehncraft_kernels::vof::SCHEME_UPWIND,
                        dt: 0.0,
                        beta: 1.0,
                        out: Some(self.tmp_f),
                        ..Default::default()
                    },
                )?;
                dev.product(ph.conv, 1.0, self.tmp_f, f.mass_flux)?;
            } else {
                dev.product(ph.conv, 1.0, ph.alpha_f, f.mass_flux)?;
            }
            // (the virtual mass, MP5a: the phase's own acceleration is
            // implicit as added inertia C_VM ρ_l α_l α_d in the time term
            // and in the convecting flux: of the phase itself for a
            // dispersed phase, of the total dispersed fraction for the
            // liquid, whose flux carries 1 − α_l,f of it)
            if vm > 0.0 {
                match which {
                    Some(_) => {
                        let fac = vm * self.liq.rho / ph.rho;
                        dev.product(self.flux, fac, ph.conv, self.vm_alf())?;
                        dev.lincomb(ph.conv, 1.0, ph.conv, 1.0, self.flux)?;
                    }
                    None => match &self.blend {
                        None => {
                            dev.product(self.flux, vm, ph.conv, self.tmp_f)?;
                            dev.lincomb(ph.conv, 1.0 + vm, ph.conv, -1.0, self.flux)?;
                        }
                        // (the liquid's added inertia C_VM α_d s_l with the
                        // liquid's share on the face)
                        Some(b) => {
                            dev.product(self.flux, vm, ph.conv, self.tmp_f)?;
                            dev.lincomb(self.flux, vm, ph.conv, -1.0, self.flux)?;
                            dev.product(self.flux, 1.0, self.flux, b.share_lf)?;
                            dev.lincomb(ph.conv, 1.0, ph.conv, 1.0, self.flux)?;
                        }
                    },
                }
            }
            dev.net_outflow(ph.conv, self.tmp)?;
            let kv = match which {
                Some(i) => self.disp[i].kv_row.unwrap_or(self.disp[i].kv),
                None if self.disp.len() == 1 => self.disp[0].kv,
                None => self.kv_sum,
            };
            dev.lincomb(ph.sink, 1.0, kv, -1.0, self.tmp)?;
            // α_k (∇p − b_k)
            for ((g, b), o) in f
                .grad_p
                .all()
                .into_iter()
                .zip(ph.mat.body.all())
                .zip(self.tmp3.all())
            {
                dev.lincomb(o, 1.0, g, -1.0, b)?;
            }
            // (with the residual fraction of the cell density, as the drag:
            // an empty cell carries the bubbles' terminal slip)
            dev.scale_vector(ph.mat.rho, self.tmp3, ph.gp)?;
            for g in ph.gp.all() {
                dev.lincomb(g, 1.0 / ph.rho, g, 0.0, g)?;
            }
            // the drag of the other phases and the lift and wall forces
            match which {
                Some(i) => {
                    // (the liquid's fields are swapped into the phase's
                    // slot)
                    let dd = &self.disp[i];
                    for ((s, u), q) in ph.src.all().into_iter().zip(dd.f.u.all()).zip(dd.fv.all()) {
                        dev.product(s, 1.0, dd.kv, u)?;
                        dev.lincomb(s, 1.0, s, 1.0, q)?;
                    }
                    // (MP5e: the drag of the other dispersed phases with
                    // their velocities of the start of the outer iteration)
                    if let Some(b) = self.blend.as_ref().filter(|b| !b.pairs.is_empty()) {
                        let np = self.disp.len();
                        for (m, dm) in self.disp.iter().enumerate() {
                            let Some(ul) = dm.u_lag.filter(|_| m != i) else {
                                continue;
                            };
                            let q = b.pairs[k::pair_index(np, i.min(m), i.max(m))];
                            for (s, u) in ph.src.all().into_iter().zip(ul.all()) {
                                dev.product(self.tmp, 1.0, q, u)?;
                                dev.lincomb(s, 1.0, s, 1.0, self.tmp)?;
                            }
                        }
                    }
                }
                None => {
                    for (c, s) in ph.src.all().into_iter().enumerate() {
                        for (k, dd) in self.disp.iter().enumerate() {
                            let (u, q) = (dd.f.u.all()[c], dd.fv.all()[c]);
                            if k == 0 {
                                dev.product(s, 1.0, dd.kv, u)?;
                            } else {
                                dev.product(self.tmp, 1.0, dd.kv, u)?;
                                dev.lincomb(s, 1.0, s, 1.0, self.tmp)?;
                            }
                            dev.lincomb(s, 1.0, s, -1.0, q)?;
                        }
                    }
                }
            }
        }
        self.virtual_mass(fl, which, dt, d)?;
        if let Some(r) = &self.rotation {
            // the Coriolis source −ρ V Ω × u, ρ with the fraction and the
            // added inertia of the phase
            let dev = fl.dev.as_mut();
            r.cross(dev, f.u, r.work)?;
            dev.product(self.work, 1.0, d.rho, self.vol)?;
            for (s, t) in ph.src.all().into_iter().zip(r.work.all()) {
                dev.product(t, 1.0, self.work, t)?;
                dev.lincomb(s, 1.0, s, -1.0, t)?;
            }
        }
        fl.momentum_assembly_faces(ph.conv)?;
        let time = crate::device::TimeTerms {
            a: [1.0, 1.0, 0.0],
            dt,
            inv_dt: None,
            u_old: ph.u_old,
            u_old2: ph.u_old,
            explicit: (0.0, ph.u_old),
        };
        fl.dev.momentum_rows(&crate::device::MomentumRowArgs {
            cp: w.cp,
            cn: w.cn,
            bf: w.bf,
            grad_p: ph.gp,
            body_force: [0.0; 3],
            u: f.u,
            alpha,
            theta: 1.0,
            time: Some(time),
            sink: Some(ph.sink),
            val: w.val,
            rhs: w.rhs,
            d: w.d,
            ds: w.ds,
            dc: w.dc,
            diag: w.diag,
        })?;
        for (r, q) in w.rhs.all().into_iter().zip(ph.src.all()) {
            fl.dev.lincomb(r, 1.0, r, 1.0, q)?;
        }
        // (the virtual mass's added inertia counts with the rows without
        // the time term, d^s = V/(a^s + C_VM ρ_l α_l α_k V/Δt): the
        // Rhie–Chow flux keeps the old-level difference with the weight
        // 1 − D/D^s, and with the added inertia only in D that weight was
        // near 1 for a gas of little drag; in a nearly empty cell, where
        // D^s ~ 1/K is large, the face flux then drifted away from the
        // cell velocities over the steps (the pipe at 0.636 s: a steam
        // face flux 400 times its neighbours'))
        let vm = self.section.virtual_mass.unwrap_or(0.0);
        if vm > 0.0 {
            let dev = fl.dev.as_mut();
            match which {
                Some(i) => dev.copy(self.disp[i].kv_vm, self.work)?,
                None => {
                    let tot = if self.disp.len() == 1 {
                        self.disp[0].ph.alpha
                    } else {
                        self.alpha_tot
                    };
                    dev.product(self.work, vm * self.liq.rho / dt, tot, self.vm_al())?;
                    dev.product(self.work, 1.0, self.work, self.vol)?;
                }
            }
            dev.quotient(self.tmp, 1.0, self.vol, w.ds)?;
            dev.lincomb(self.tmp, 1.0, self.tmp, 1.0 / alpha, self.work)?;
            dev.quotient(w.ds, 1.0, self.vol, self.tmp)?;
        }
        if fl.settings.algorithm(true) == crate::simplec::Algorithm::Simple {
            fl.dev.copy(w.d, w.dc)?;
        }
        let scale = fl.dev.residual_scale(f.u, w.rhs, w.diag, alpha)?;
        fl.timings.momentum_assembly += t.elapsed().as_secs_f64();
        let t = Instant::now();
        fl.momentum_solve(scale, res)?;
        fl.timings.momentum_solve += t.elapsed().as_secs_f64();
        Ok(())
    }

    /// The virtual mass force (MP5a) in the rows of phase `which`: on a
    /// dispersed phase k, C_VM ρ_l α_l α_k (D_l u_l/Dt − D_k u_k/Dt) (the
    /// liquid fraction α_l lets the force fade where no liquid is left to
    /// be displaced, and keeps the lagged pair converging there), and the
    /// opposite on the liquid, with D_m u_m/Dt = ∂u_m/∂t + u_m·∇u_m. The
    /// acceleration of the phase of the rows is implicit: the cell density
    /// of the time term takes the added inertia here (and the convecting
    /// flux in [`Self::momentum`]); the acceleration of the other phase is
    /// a source with its latest velocity, so the pair is equal and
    /// opposite once the outer iterations of the step have converged.
    fn virtual_mass(
        &self,
        fl: &mut Flow,
        which: Option<usize>,
        dt: f64,
        d: &MaterialBufs,
    ) -> Result<()> {
        let vm = self.section.virtual_mass.unwrap_or(0.0);
        if vm <= 0.0 {
            return Ok(());
        }
        let dev = fl.dev.as_mut();
        let rl = self.liq.rho;
        // src += m (u − u_old)/Δt + m (u·∇)u of the fields `f` with the
        // inertia m = C_VM ρ_l α_l α V in `self.tmp` (scratch: `self.work`,
        // `self.tmp3`)
        let add = |dev: &mut dyn crate::device::FlowDevice,
                   src: Buf3,
                   u: Buf3,
                   u_old: Buf3,
                   grad: &[Buf3; 3]|
         -> Result<()> {
            let (ua, oa) = (u.all(), u_old.all());
            for (i, (s, t)) in src.all().into_iter().zip(self.tmp3.all()).enumerate() {
                dev.lincomb(t, 1.0 / dt, ua[i], -1.0 / dt, oa[i])?;
                for (j, g) in grad[i].all().into_iter().enumerate() {
                    dev.product(self.work, 1.0, ua[j], g)?;
                    dev.lincomb(t, 1.0, t, 1.0, self.work)?;
                    if let Some(r) = &self.rotation {
                        // (in a rotating zone (u − V)·∇u + Ω × u)
                        dev.product(self.work, 1.0, r.velocity.all()[j], g)?;
                        dev.lincomb(t, 1.0, t, -1.0, self.work)?;
                    }
                }
                if let Some(r) = &self.rotation {
                    if i == 0 {
                        r.cross(dev, u, r.work)?;
                    }
                    dev.lincomb(t, 1.0, t, 1.0, r.work.all()[i])?;
                }
                dev.product(t, 1.0, self.tmp, t)?;
                dev.lincomb(s, 1.0, s, 1.0, t)?;
            }
            Ok(())
        };
        match which {
            Some(i) => {
                let dd = &self.disp[i];
                let ph = dd.ph;
                // (the liquid's fields are swapped into the phase's slot)
                dev.product(self.tmp, vm * rl / ph.rho, ph.mat.rho, self.vol)?;
                dev.product(self.tmp, 1.0, self.tmp, self.vm_al())?;
                add(dev, ph.src, dd.f.u, self.liq.u_old, &dd.f.grad_u)?;
                // (the coupling M V/Δt of the two time terms for the
                // elimination)
                dev.lincomb(dd.kv_vm, 1.0 / dt, self.tmp, 0.0, self.tmp)?;
                dev.product(self.work, vm * rl / ph.rho, ph.mat.rho, self.vm_al())?;
                dev.lincomb(d.rho, 1.0, ph.mat.rho, 1.0, self.work)?;
            }
            None => {
                let ph = self.liq;
                for dd in &self.disp {
                    dev.product(self.tmp, vm * rl / dd.ph.rho, dd.ph.mat.rho, self.vol)?;
                    dev.product(self.tmp, 1.0, self.tmp, self.vm_al())?;
                    add(dev, ph.src, dd.f.u, dd.ph.u_old, &dd.f.grad_u)?;
                }
                let tot = if self.disp.len() == 1 {
                    self.disp[0].ph.alpha
                } else {
                    self.alpha_tot
                };
                dev.product(self.work, vm * rl, tot, self.vm_al())?;
                dev.lincomb(d.rho, 1.0, ph.mat.rho, 1.0, self.work)?;
            }
        }
        Ok(())
    }

    /// The predicted flux of the phase in the flow's fields into `w.m`
    /// and its pressure coefficients, after the elimination (the D of
    /// `w` carry α_k).
    fn phase_flux(&self, fl: &mut Flow, ph: &Phase, d: &MaterialBufs, alpha: f64) -> Result<()> {
        Self::select(fl, &ph.mat, d)?;
        self.flux_body(fl, d, ph.rho)?;
        fl.update_boundaries()?;
        let w = fl.w;
        let relax = if alpha < 1.0 { w.relax } else { w.zero_face };
        // (the time-step term of the flux with the old-level difference)
        let a = fl.flux_args(Some(w.d), relax, Some((w.ds, ph.x_old, alpha)));
        if let Some((b, _)) = &self.force {
            (fl.dev).two_fluid_flux(b, &a, ph.alpha, Some((w.dc, ph.cf)), w.m)?;
        } else {
            fl.dev.mass_flux(&a, w.m)?;
            fl.dev.pressure_faces(w.dc, ph.cf)?;
        }
        if let Some(r) = &self.rotation {
            fl.dev.lincomb(w.m, 1.0, w.m, -ph.rho, r.unit)?;
        }
        Ok(())
    }

    /// The old-level Rhie–Chow difference ṁ − ρ ū·S of the phase in the
    /// flow's fields into `x_old`.
    fn finish_phase(&self, fl: &mut Flow, ph: &Phase, d: &MaterialBufs) -> Result<()> {
        Self::select(fl, &ph.mat, d)?;
        fl.update_boundaries()?;
        fl.gradients()?;
        let a = fl.flux_args(None, fl.w.zero_face, None);
        match &self.force {
            Some((b, _)) => fl.dev.two_fluid_flux(b, &a, ph.alpha, None, ph.x_old)?,
            None => fl.dev.mass_flux(&a, ph.x_old)?,
        }
        fl.dev
            .scaled_difference(ph.x_old, 1.0, fl.f.mass_flux, ph.x_old)?;
        if let Some(r) = &self.rotation {
            fl.dev.lincomb(ph.x_old, 1.0, ph.x_old, ph.rho, r.unit)?;
        }
        Ok(())
    }

    /// The rotating zones of a run (`[[mrf]]`): **S**·**V** per face, Ω and
    /// the frame velocity per cell.
    pub(crate) fn set_rotation(
        &mut self,
        dev: &mut dyn FlowDevice,
        unit: &[f64],
        omega: &[[f64; 3]],
        velocity: &[[f64; 3]],
    ) -> Result<()> {
        let nc = omega.len();
        let face = dev.alloc(unit.len())?;
        dev.upload(face, unit)?;
        let mut cells = |v: Option<&[[f64; 3]]>| -> Result<Buf3> {
            let mut one = |i: usize| -> Result<Buf> {
                let b = dev.alloc(nc)?;
                if let Some(v) = v {
                    dev.upload(b, &v.iter().map(|x| x[i]).collect::<Vec<_>>())?;
                }
                Ok(b)
            };
            Ok(Buf3 {
                x: one(0)?,
                y: one(1)?,
                z: one(2)?,
            })
        };
        let (omega, velocity, work) = (cells(Some(omega))?, cells(Some(velocity))?, cells(None)?);
        self.rotation = Some(Rotation {
            unit: face,
            omega,
            velocity,
            work,
            scratch: dev.alloc(nc)?,
        });
        Ok(())
    }

    /// Adds `sign` ρ_k **S**·**V** to the flux of every phase.
    fn frame_shift(&self, fl: &mut Flow, sign: f64) -> Result<()> {
        let Some(r) = &self.rotation else {
            return Ok(());
        };
        let phases = self.disp.iter().map(|d| (d.f.mass_flux, d.ph.rho));
        for (m, rho) in phases.chain([(fl.f.mass_flux, self.liq.rho)]) {
            fl.dev.lincomb(m, 1.0, m, sign * rho, r.unit)?;
        }
        Ok(())
    }

    /// The names of the dispersed phases.
    pub fn names(&self) -> Vec<String> {
        self.disp.iter().map(|d| d.name.clone()).collect()
    }

    /// The host copies of α and the velocities, the totals; `dt` is the step
    /// that ended (`None` at the start).
    fn download(&mut self, fl: &mut Flow, dt: Option<f64>) -> Result<()> {
        let n = self.disp.len();
        let dev = fl.dev.as_mut();
        for d in &mut self.disp {
            d.alpha_host = dev.download(d.ph.alpha)?;
            let u = d.f.u;
            d.velocity = [dev.download(u.x)?, dev.download(u.y)?, dev.download(u.z)?];
            d.totals.volume = d
                .alpha_host
                .iter()
                .zip(&self.volume)
                .map(|(a, v)| a * v)
                .exact_sum();
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &a in &d.alpha_host {
                lo = lo.min(a);
                hi = hi.max(a);
            }
            d.totals.alpha_range = [lo, hi];
        }
        self.alpha_host = if n == 1 {
            self.disp[0].alpha_host.clone()
        } else {
            let mut t = self.disp[0].alpha_host.clone();
            for d in &self.disp[1..] {
                for (a, b) in t.iter_mut().zip(&d.alpha_host) {
                    *a += b;
                }
            }
            t
        };
        self.gas_velocity = self.disp[0].velocity.clone();
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &a in &self.alpha_host {
            lo = lo.min(a);
            hi = hi.max(a);
        }
        let t = &mut self.totals;
        t.alpha_range = [lo, hi];
        let ds = &self.disp;
        t.volume = ds.iter().map(|d| d.totals.volume).sum();
        t.volume_out = ds.iter().map(|d| d.totals.volume_out).sum();
        t.clipped_volume = ds.iter().map(|d| d.totals.clipped_volume).sum();
        t.substeps = ds.iter().map(|d| d.totals.substeps).max().unwrap_or(0);
        t.dispersion_iterations = ds
            .iter()
            .map(|d| d.totals.dispersion_iterations)
            .max()
            .unwrap_or(0);
        t.gas_residual = ds.iter().map(|d| d.totals.residual).fold(0.0, f64::max);
        t.phases = if n > 1 {
            ds.iter().map(|d| d.totals.clone()).collect()
        } else {
            Vec::new()
        };
        // the volume account of all phases on the boundary
        dev.product(
            self.mv,
            1.0 / self.liq.rho,
            self.liq.alpha_f,
            fl.f.mass_flux,
        )?;
        for d in &self.disp {
            dev.product(self.flux, 1.0 / d.ph.rho, d.ph.alpha_f, d.f.mass_flux)?;
            dev.lincomb(self.mv, 1.0, self.mv, 1.0, self.flux)?;
        }
        let q = dev.download(self.mv)?;
        let qb = &q[fl.disc.n_interior..];
        // (a closed vessel, MP5e: the walls carry round-off only, so the
        // scale is at least 10⁻¹² of the volume flux through the interior
        // faces; any case with an inflow keeps its own)
        let inner = 0.5 * q[..fl.disc.n_interior].iter().map(|x| x.abs()).exact_sum();
        let mut big = (0.5 * qb.iter().map(|x| x.abs()).exact_sum()).max(1e-12 * inner);
        // (layers at rest, D555: nothing flows inside either, so the scale
        // is at least a billionth of the volume of the box per step)
        if let (Some(dt), Some(_)) = (dt, &self.force) {
            big = big.max(1e-9 * self.volume.iter().copied().exact_sum() / dt);
        }
        // (the volume the phase change makes leaves too, MP4)
        let made = match self.volume_source() {
            Some(b) => -dev.download(b)?.into_iter().exact_sum(),
            None => 0.0,
        };
        fl.phys.two_fluid_volume = Some(if big > 0.0 {
            (qb.iter().copied().exact_sum() - made) / big
        } else {
            0.0
        });
        // the blending (MP5e): the liquid's share and the volume where the
        // liquid is the dispersed phase
        if let Some(b) = &mut self.blend {
            b.share_host = dev.download(b.share_l)?;
            let lo = b.share_host.iter().copied().fold(f64::INFINITY, f64::min);
            self.totals.liquid_share_min = Some(lo);
            self.totals.liquid_dispersed_volume = Some(
                b.share_host
                    .iter()
                    .zip(&self.volume)
                    .filter(|(s, _)| **s < 0.5)
                    .map(|(_, v)| *v)
                    .exact_sum(),
            );
        }
        fl.phys.vof_alpha = Some(std::sync::Arc::new(self.alpha_host.clone()));
        let share = self
            .blend
            .as_ref()
            .map(|b| ("liquid_continuous_share".to_string(), b.share_host.clone()));
        // (MP5b: the bubbles' source of turbulence, k and ν_t of the phases)
        let turb = phase_turbulence::download(fl, self)?;
        if n == 1 {
            fl.phys.gas_velocity = Some(std::sync::Arc::new(self.gas_velocity.clone()));
            let mut v: Vec<(String, Vec<f64>)> = share.into_iter().collect();
            v.extend(turb);
            fl.phys.phase_fields = (!v.is_empty()).then(|| std::sync::Arc::new(v));
        } else {
            fl.phys.gas_velocity = None;
            let mut v = Vec::new();
            for d in &self.disp {
                v.push((format!("alpha_{}", d.name), d.alpha_host.clone()));
                for (c, x) in ["x", "y", "z"].into_iter().enumerate() {
                    v.push((format!("{}_velocity_{x}", d.name), d.velocity[c].clone()));
                }
            }
            v.extend(share);
            v.extend(turb);
            fl.phys.phase_fields = Some(std::sync::Arc::new(v));
        }
        boiling::download(fl, self)?;
        self.totals.boiling = self.boil.as_ref().map(|b| b.totals.clone());
        heat::download(fl, self, false)?;
        self.totals.energy = self.energy.as_ref().map(|e| e.totals.clone());
        Ok(())
    }
}

/// The hydrostatic rows of the walls (MP5e). The least-squares gradient
/// of the pressure takes a zero normal gradient at walls and symmetry
/// planes (their stencil point projected on the normal, r̃ = (r·n̂) n̂), so
/// in a fluid at rest the gradient of a cell at a wall that is not
/// parallel to gravity misses the part −Σ_f w_f ((ρ_mix − ρ_l) g·r̃_f) of
/// those rows (with the pressure p_rgh of the liquid's density). A layer
/// of a lighter phase under a ceiling then feels half its buoyancy against
/// the wall: the oil at the lid of the settling box moved at 0.24 m/s into
/// the wall. Per cell the vector −Σ_f w_f (g·r̃_f) over those faces; the
/// cell force of every phase takes it times ρ_mix − ρ_l, so that
/// ∇p − b_k is zero in a layer at rest at any wall. `None` where every
/// such face is parallel to gravity (|g·n̂| ≤ 10⁻⁶ |g|: the walls of a
/// vertical pipe or column), which leaves those runs as before bit for
/// bit.
fn wall_rows(fl: &Flow, geo: &Geometry, g: [f64; 3]) -> Option<[Vec<f64>; 3]> {
    let (nc, ni) = (fl.disc.n_cells, fl.disc.n_interior);
    let gl = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
    let mut h = [vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]];
    let mut any = false;
    for c in 0..nc {
        let (lo, hi) = (
            fl.disc.cell_ptr[c] as usize,
            fl.disc.cell_ptr[c + 1] as usize,
        );
        for e in lo..hi {
            let (f, _) = foehncraft_kernels::unpack_face(fl.disc.cell_faces[e]);
            if f < ni || fl.bc.p_zero_gradient.get(f - ni).copied().unwrap_or(0.0) == 0.0 {
                continue;
            }
            let s = geo.face_area[f];
            let a = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if a == 0.0 {
                continue;
            }
            let n = [s[0] / a, s[1] / a, s[2] / a];
            let gn = g[0] * n[0] + g[1] * n[1] + g[2] * n[2];
            if gn.abs() <= 1e-6 * gl {
                continue;
            }
            let (x, p) = (geo.face_centroid[f], geo.cell_centroid[c]);
            let rn = (x[0] - p[0]) * n[0] + (x[1] - p[1]) * n[1] + (x[2] - p[2]) * n[2];
            let jump = rn * gn;
            let w = [fl.lsq_p.x[e], fl.lsq_p.y[e], fl.lsq_p.z[e]];
            for (hc, wc) in h.iter_mut().zip(w) {
                hc[c] -= wc * jump;
            }
            any = true;
        }
    }
    any.then_some(h)
}

/// The fraction of every dispersed phase per cell at the start: the numbers
/// of the case, or its expressions at the cell centres (each from 0 to 1,
/// together at most 1; TWF001).
fn start_fractions(
    case: &crate::case::FlowCase,
    specs: &[Dispersed],
    geo: &Geometry,
    nc: usize,
) -> Result<Vec<Vec<f64>>> {
    let env = case.env()?;
    let mut out = Vec::with_capacity(specs.len());
    let mut total = vec![0.0; nc];
    for g in specs {
        let v = expr::value(&g.initial, &env, Vars::SPACE, "two_fluid.initial")?;
        let a: Vec<f64> = (0..nc).map(|c| v.at(geo.cell_centroid[c], 0.0)).collect();
        for (c, (x, t)) in a.iter().zip(&mut total).enumerate() {
            *t += x;
            if !(0.0..=1.0).contains(x) || *t > 1.0 + 1e-12 {
                return Err(bad(
                    "two_fluid.initial",
                    format!(
                        "[two_fluid] `{}`: initial is {x} at {:?} (all phases to here {t}); a \
                         fraction must be from 0 to 1 and the fractions add up to at most 1",
                        g.name, geo.cell_centroid[c]
                    ),
                ));
            }
        }
        out.push(a);
    }
    Ok(out)
}

/// Attaches `[two_fluid]` of `case` to the flow (after the start fields
/// and the turbulence model; nothing without `[two_fluid]`).
pub fn attach(
    fl: &mut Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<()> {
    if case.two_fluid.is_empty() {
        return Ok(());
    }
    let sec = case.two_fluid.clone();
    let specs = sec.dispersed();
    let kcs = TwoFluid::constants_all(case)?;
    let kc = kcs[0];
    let np = specs.len();
    let (nc, nf, ni) = (fl.disc.n_cells, fl.disc.n_faces, fl.disc.n_interior);
    let nb = nf - ni;
    // the inflow α of every phase and the flags of the face arrays (a
    // boundary named by any phase is an inflow of all)
    let mut ab = vec![vec![0.0; nb]; np];
    let mut inflow = vec![0u32; nb];
    let mut gas_ub: Vec<Vec<Option<[f64; 3]>>> = vec![vec![None; nb]; np];
    let mut is_in = vec![false; nb];
    for b in &mesh.boundaries {
        for (p, g) in specs.iter().enumerate() {
            if let Some(i) = g.inflow.get(&b.name) {
                for f in b.range() {
                    if f >= ni && f - ni < nb {
                        ab[p][f - ni] = i.alpha;
                        gas_ub[p][f - ni] = i.velocity;
                    }
                }
            }
        }
        if specs.iter().any(|g| g.inflow.contains_key(&b.name)) {
            for f in b.range() {
                if f >= ni && f - ni < nb {
                    inflow[f - ni] = 1;
                    is_in[f - ni] = true;
                }
            }
        }
    }
    // the wall distance and the wall normal
    let walls: Vec<usize> = mesh
        .boundaries
        .iter()
        .enumerate()
        .filter(|(_, p)| {
            matches!(
                case.boundary.get(&p.name),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            )
        })
        .map(|(i, _)| i)
        .collect();
    let (wy, wn) = match foehncraft_mesh::query::wall_distance(mesh, geo, &walls) {
        Some(c) => {
            let mut n = [vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]];
            for (i, q) in c.iter().enumerate().take(nc) {
                let x = geo.cell_centroid[i];
                let d = [x[0] - q.point[0], x[1] - q.point[1], x[2] - q.point[2]];
                let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let v = if l > 0.0 {
                    [d[0] / l, d[1] / l, d[2] / l]
                } else {
                    q.normal
                };
                for j in 0..3 {
                    n[j][i] = v[j];
                }
            }
            (c.iter().take(nc).map(|q| q.distance).collect(), n)
        }
        None => (
            vec![f64::INFINITY; nc],
            [vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]],
        ),
    };
    let volume = fl.disc.cell_volume[..nc].to_vec();
    let start = start_fractions(case, &specs, geo, nc)?;
    let mut slots = Vec::new();
    for _ in 0..np {
        slots.push(fl.phase_slot()?);
    }
    // (the face-based pressure force has the hydrostatic part of the wall
    // rows in its faces, D555)
    let by_faces = sec.pressure_force == PressureForce::Face;
    let hydro = if by_faces {
        None
    } else {
        wall_rows(fl, geo, kc.g)
    };
    let (lf, lw) = (fl.f, fl.w);
    let dev = fl.dev.as_mut();
    // the device material buffers with a cell force and offsets
    dev.set_body_force(&[vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]])?;
    dev.set_balanced_force(&vec![0.0; nf], &vec![0.0; nb])?;
    dev.two_fluid_inflow(&inflow)?;
    let cell = |dev: &mut dyn crate::device::FlowDevice| dev.alloc(nc);
    let face = |dev: &mut dyn crate::device::FlowDevice| dev.alloc(nf);
    let cell3 = |dev: &mut dyn crate::device::FlowDevice| -> Result<Buf3> {
        Ok(Buf3 {
            x: dev.alloc(nc)?,
            y: dev.alloc(nc)?,
            z: dev.alloc(nc)?,
        })
    };
    let phase = |dev: &mut dyn crate::device::FlowDevice, rho: f64| -> Result<Phase> {
        let rf = face(dev)?;
        dev.fill(rf, rho)?;
        Ok(Phase {
            mat: Material {
                rho: cell(dev)?,
                rho_face: rf,
                mu: face(dev)?,
                body: cell3(dev)?,
                jump: face(dev)?,
            },
            alpha: cell(dev)?,
            alpha_f: face(dev)?,
            conv: face(dev)?,
            sink: cell(dev)?,
            src: cell3(dev)?,
            gp: cell3(dev)?,
            u_old: cell3(dev)?,
            x_old: face(dev)?,
            cf: face(dev)?,
            rho,
        })
    };
    let liq = phase(dev, kc.rho_l)?;
    let turb = {
        let r = cell(dev)?;
        dev.fill(r, kc.rho_l)?;
        let rf = face(dev)?;
        dev.fill(rf, kc.rho_l)?;
        Material {
            rho: r,
            rho_face: rf,
            mu: face(dev)?,
            body: cell3(dev)?,
            jump: face(dev)?,
        }
    };
    for b in turb.body.all() {
        dev.fill(b, 0.0)?;
    }
    dev.fill(turb.jump, 0.0)?;
    dev.fill(liq.x_old, 0.0)?;
    // the faces that nothing flows through take the fractions of their cell
    // (the flux there is round-off, whose sign must not choose)
    let mut closed = vec![false; nb];
    for b in &mesh.boundaries {
        let kind = case.boundary.get(&b.name);
        if kind.is_some_and(|c| !c.is_open() && !c.has_wall_mass_flux()) {
            for f in b.range() {
                if f >= ni && f - ni < nb {
                    closed[f - ni] = !is_in[f - ni];
                }
            }
        }
    }
    let at_faces = |a: &dyn Fn(usize) -> f64| -> Vec<f64> {
        let value = |i: usize| match closed[i] {
            true => foehncraft_kernels::vof::CLOSED,
            false => a(i),
        };
        (0..nb).map(value).collect()
    };
    let alpha_lb = dev.alloc(nb)?;
    let lb = at_faces(&|i| 1.0 - ab.iter().map(|a| a[i]).sum::<f64>());
    dev.upload(alpha_lb, &lb)?;
    let wall_y = cell(dev)?;
    dev.upload(wall_y, &wy)?;
    // h: the shortest distance from a cell centre to a neighbour's
    let mut h = vec![f64::INFINITY; mesh.n_cells];
    for (f, &n) in mesh.neighbour.iter().enumerate() {
        let (p, n) = (mesh.owner[f] as usize, n as usize);
        if p < mesh.n_cells && n < mesh.n_cells {
            let (a, b) = (geo.cell_centroid[p], geo.cell_centroid[n]);
            let d = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
            h[p] = h[p].min(d);
            h[n] = h[n].min(d);
        }
    }
    for x in &mut h {
        if !x.is_finite() {
            *x = 0.0;
        }
    }
    let cell_h = cell(dev)?;
    dev.upload(cell_h, &h)?;
    let wall_n = cell3(dev)?;
    for (b, v) in wall_n.all().into_iter().zip(&wn) {
        dev.upload(b, v)?;
    }
    let vol = cell(dev)?;
    dev.upload(vol, &fl.disc.cell_volume[..nc])?;
    // μ_l on every face until the turbulence model sets μ_l + μ_t
    let mu_eff = face(dev)?;
    dev.fill(mu_eff, kc.mu_l)?;
    let ubl = [
        dev.download(lf.ub_set.x)?,
        dev.download(lf.ub_set.y)?,
        dev.download(lf.ub_set.z)?,
    ];
    let mut disp = Vec::new();
    for (p, ((g, kp), (gas_f, gas_w))) in specs.iter().zip(&kcs).zip(slots).enumerate() {
        let ph = phase(dev, kp.rho_g)?;
        dev.fill(ph.x_old, 0.0)?;
        dev.upload(ph.alpha, &start[p])?;
        let alpha_b = dev.alloc(nb)?;
        dev.upload(alpha_b, &at_faces(&|i| ab[p][i]))?;
        // the phase: the liquid's start velocity plus its terminal rise;
        // at the inflows the given velocity
        let ut = terminal_speed(kp);
        let gm = (kp.g[0] * kp.g[0] + kp.g[1] * kp.g[1] + kp.g[2] * kp.g[2]).sqrt();
        let up: [f64; 3] = if gm > 0.0 {
            [-kp.g[0] / gm * ut, -kp.g[1] / gm * ut, -kp.g[2] / gm * ut]
        } else {
            [0.0; 3]
        };
        for (i, (gb, l)) in gas_f.u.all().into_iter().zip(lf.u.all()).enumerate() {
            dev.copy(l, gb)?;
            dev.subtract(gb, -up[i])?;
        }
        for i in 0..3 {
            let v: Vec<f64> = (0..nb)
                .map(|fb| match gas_ub[p][fb] {
                    Some(u) => u[i],
                    None if is_in[fb] => ubl[i][fb] + up[i],
                    None => ubl[i][fb],
                })
                .collect();
            dev.upload(gas_f.ub_set.all()[i], &v)?;
        }
        let td = face(dev)?;
        dev.fill(td, 0.0)?;
        let blend = sec.blending.is_some();
        let pairs = blend && np > 1;
        disp.push(Disp {
            name: g.name.clone(),
            k: *kp,
            ph,
            f: gas_f,
            w: gas_w,
            alpha_b,
            grad_alpha: cell3(dev)?,
            gnorm: cell(dev)?,
            kv: cell(dev)?,
            kv_vm: {
                let b = cell(dev)?;
                dev.fill(b, 0.0)?;
                b
            },
            fv: cell3(dev)?,
            mu_bit: cell(dev)?,
            disp: cell(dev)?,
            td,
            share: if blend { Some(cell(dev)?) } else { None },
            kv_row: if pairs { Some(cell(dev)?) } else { None },
            u_lag: if pairs { Some(cell3(dev)?) } else { None },
            alpha_host: start[p].clone(),
            velocity: [Vec::new(), Vec::new(), Vec::new()],
            totals: PhaseTotals {
                name: g.name.clone(),
                ..Default::default()
            },
        });
    }
    let a0: Vec<f64> = (0..nc).map(|c| start.iter().map(|a| a[c]).sum()).collect();
    // the blending (MP5e): the liquid's share of the inflows from their
    // fractions
    let blend = match &sec.blending {
        None => None,
        Some(b) => {
            let (start, full) = b.range();
            let sb: Vec<f64> = (0..nb)
                .map(|fb| {
                    let mut a = [0.0; k::MAX_DISP];
                    for (p, x) in a.iter_mut().enumerate().take(np) {
                        *x = ab[p][fb];
                    }
                    if is_in[fb] {
                        k::blend_shares(np, &a, start, full)[np]
                    } else {
                        1.0
                    }
                })
                .collect();
            let share_b = dev.alloc(nb)?;
            dev.upload(share_b, &sb)?;
            let mut pairs = Vec::new();
            if np > 1 {
                for _ in 0..np * (np - 1) / 2 {
                    let q = cell(dev)?;
                    dev.fill(q, 0.0)?;
                    pairs.push(q);
                }
            }
            let one = |dev: &mut dyn crate::device::FlowDevice, n: usize| -> Result<Buf> {
                let x = dev.alloc(n)?;
                dev.fill(x, 1.0)?;
                Ok(x)
            };
            Some(Blend {
                start,
                full,
                share_l: one(dev, nc)?,
                share_lf: one(dev, nf)?,
                share_b,
                vm_al: cell(dev)?,
                vm_alf: face(dev)?,
                pairs,
                share_host: vec![1.0; nc],
            })
        }
    };
    let force = if by_faces {
        let b = ForceBufs {
            body: cell3(dev)?,
            rho: cell(dev)?,
            offset: face(dev)?,
            rho_f: face(dev)?,
        };
        // g·d per face: the jump of a cell force g
        let gd = face(dev)?;
        for (x, g) in b.body.all().into_iter().zip(kc.g) {
            dev.fill(x, g)?;
        }
        dev.fill(b.rho, kc.rho_l)?;
        dev.two_fluid_jump(&b)?;
        dev.copy(b.offset, gd)?;
        // (before the first momentum equations: the density of the mixture)
        for d in disp.iter().map(|d| d.w.d).chain([lw.d]) {
            dev.fill(d, 1.0)?;
        }
        Some((b, gd))
    } else {
        None
    };
    let tf = TwoFluid {
        section: sec,
        k: kc,
        disp,
        liq,
        alpha_lb,
        alpha_tot: cell(dev)?,
        kv_sum: cell(dev)?,
        mu_bit_sum: cell(dev)?,
        alpha_new: cell(dev)?,
        flux: face(dev)?,
        clipped: cell(dev)?,
        work: cell(dev)?,
        wall_y,
        cell_h,
        wall_n,
        mu_eff,
        turb,
        tmp: cell(dev)?,
        tmp3: cell3(dev)?,
        tmp_f: face(dev)?,
        u_lag: cell3(dev)?,
        cv: face(dev)?,
        mv: face(dev)?,
        vol,
        alpha_n: cell(dev)?,
        delta: cell(dev)?,
        alpha_chk: cell(dev)?,
        volume,
        wall_hydro: match hydro {
            Some(h) => {
                let b = cell3(dev)?;
                for (x, v) in b.all().into_iter().zip(&h) {
                    dev.upload(x, v)?;
                }
                Some((b, cell(dev)?))
            }
            None => None,
        },
        force,
        rotation: None,
        boil: None,
        energy: None,
        blend,
        pt: None,
        totals: Totals::default(),
        timing: Timing {
            dispersed: vec![0.0; np],
            ..Default::default()
        },
        alpha_host: a0,
        gas_velocity: [Vec::new(), Vec::new(), Vec::new()],
    };
    let mut tf = Box::new(tf);
    tf.boil = boiling::attach(fl, case, mesh, geo)?;
    tf.energy = heat::attach(fl, &tf, case, mesh, geo)?;
    tf.refresh_fractions(fl)?;
    // the start fluxes: ρ_k ū_k·S of all phases
    let d = fl.dev.material_bufs();
    for i in 0..=np {
        let swapped = i < np;
        let mat = if swapped {
            tf.disp[i].ph.mat
        } else {
            tf.liq.mat
        };
        if swapped {
            tf.swap(fl, i);
        }
        TwoFluid::select(fl, &mat, &d)?;
        fl.update_boundaries()?;
        fl.gradients()?;
        let a = fl.flux_args(None, fl.w.zero_face, None);
        let m = fl.f.mass_flux;
        fl.dev.mass_flux(&a, m)?;
        if swapped {
            tf.swap(fl, i);
        }
    }
    tf.face_fractions(fl)?;
    phase_turbulence::attach_own(fl, &mut tf, case, mesh, geo)?;
    tf.download(fl, None)?;
    if tf.energy.is_some() {
        heat::download(fl, &mut tf, true)?;
        tf.totals.energy = tf.energy.as_ref().map(|e| e.totals.clone());
    }
    tf.totals.volume_start = tf.totals.volume;
    for d in &mut tf.disp {
        d.totals.volume_start = d.totals.volume;
    }
    if np > 1 {
        tf.totals.phases = tf.disp.iter().map(|d| d.totals.clone()).collect();
    }
    fl.two_fluid = Some(tf);
    Ok(())
}

/// The JSON state of the two-fluid model in a restart file (MP5a).
#[derive(Debug, Serialize, Deserialize)]
struct Saved {
    /// The names of the dispersed phases, in the order of the case.
    phases: Vec<String>,
    /// The names of the cell arrays.
    cells: Vec<String>,
    /// The names of the face arrays.
    faces: Vec<String>,
    /// The totals of the run.
    totals: Totals,
    /// The totals of each dispersed phase.
    phase_totals: Vec<PhaseTotals>,
}

/// The start velocity of the dispersed phases with the virtual mass
/// (MP5a), called once the start field of the liquid is set (not at a
/// restart): the phases start with the liquid, at rest against it, and
/// take up their slip with their added mass over the first milliseconds.
/// Without the virtual mass nothing changes: the phases keep the terminal
/// rise speed alone as start value (they have no inertia to speak of and
/// follow the drag within the first step), bit for bit as before. Phases
/// started from an expression (layers) start with the liquid too: a layer
/// that starts with the rise speed of its drops runs into the lid.
pub fn start_with_liquid(fl: &mut Flow) -> Result<()> {
    let Some(tf) = fl.two_fluid.as_ref() else {
        return Ok(());
    };
    let layered = tf
        .section
        .dispersed()
        .iter()
        .any(|g| g.initial.number().is_none());
    if tf.section.virtual_mass.unwrap_or(0.0) <= 0.0 && !layered {
        return Ok(());
    }
    let pairs: Vec<(Buf, Buf)> = tf
        .disp
        .iter()
        .flat_map(|g| fl.f.u.all().into_iter().zip(g.f.u.all()))
        .collect();
    for (l, g) in pairs {
        fl.dev.copy(l, g)?;
    }
    // (the fluxes of the start still hold the terminal rise; they move the
    // fractions in the first step)
    if layered {
        let lm = fl.f.mass_flux;
        let fluxes: Vec<(Buf, f64)> = tf
            .disp
            .iter()
            .map(|g| (g.f.mass_flux, g.ph.rho / tf.liq.rho))
            .collect();
        for (m, r) in fluxes {
            fl.dev.lincomb(m, r, lm, 0.0, lm)?;
        }
    }
    Ok(())
}

/// One phase at some faces of the mesh, for the reports of a nozzle.
#[derive(Debug, Clone)]
pub struct PhaseFaces {
    /// α of the face.
    pub fraction: Vec<f64>,
    /// The volume flow α **u**·**S** out of the owner (m³/s).
    pub volume_flow: Vec<f64>,
    /// The density of the phase in the given cell beside the face (kg/m³).
    pub density: Vec<f64>,
}

/// The phases (the liquid first) at the `faces`, with their densities in
/// the `cells` (one per face); empty without `[two_fluid]`.
pub fn phase_faces(fl: &mut Flow, faces: &[u32], cells: &[u32]) -> Result<Vec<PhaseFaces>> {
    let Some(tf) = fl.two_fluid.take() else {
        return Ok(Vec::new());
    };
    let r = (|| {
        let mut out = Vec::new();
        for i in 0..=tf.disp.len() {
            let (ph, flux) = match i.checked_sub(1) {
                None => (&tf.liq, fl.f.mass_flux),
                Some(d) => (&tf.disp[d].ph, tf.disp[d].f.mass_flux),
            };
            let fraction = fl.dev.gather(ph.alpha_f, faces)?;
            let m = fl.dev.gather(flux, faces)?;
            out.push(PhaseFaces {
                volume_flow: fraction
                    .iter()
                    .zip(&m)
                    .map(|(a, m)| a * m / ph.rho)
                    .collect(),
                fraction,
                density: match &tf.energy {
                    Some(e) => fl.dev.gather(e.density(i), cells)?,
                    None => vec![ph.rho; cells.len()],
                },
            });
        }
        Ok(out)
    })();
    fl.two_fluid = Some(tf);
    r
}

/// The state of the two-fluid model for a restart file (MP5a; none
/// without `[two_fluid]`): see [`crate::restart::TwoFluidRestart`].
pub fn restart_part(fl: &mut Flow) -> Result<Option<crate::restart::TwoFluidRestart>> {
    let Some(tf) = fl.two_fluid.take() else {
        return Ok(None);
    };
    let r = (|| -> Result<crate::restart::TwoFluidRestart> {
        let dev = fl.dev.as_mut();
        let mut cells = Vec::new();
        let mut faces = Vec::new();
        for (i, d) in tf.disp.iter().enumerate() {
            cells.push((format!("alpha_{i}"), dev.download(d.ph.alpha)?));
            for (c, b) in ["ux", "uy", "uz"].into_iter().zip(d.f.u.all()) {
                cells.push((format!("{c}_{i}"), dev.download(b)?));
            }
            faces.push((format!("mass_flux_{i}"), dev.download(d.f.mass_flux)?));
            faces.push((format!("x_old_{i}"), dev.download(d.ph.x_old)?));
            faces.push((format!("alpha_f_{i}"), dev.download(d.ph.alpha_f)?));
            // the face coefficients of the turbulent dispersion of the last
            // interphase forces: the transport of the next step's start
            // uses them before the forces are evaluated again
            faces.push((format!("td_{i}"), dev.download(d.td)?));
            // (D555: the density of the mixture takes the D of the last step)
            if tf.force.is_some() {
                cells.push((format!("d_{i}"), dev.download(d.w.d)?));
            }
        }
        if tf.force.is_some() {
            cells.push(("d_l".to_string(), dev.download(fl.w.d)?));
        }
        faces.push(("x_old_l".to_string(), dev.download(tf.liq.x_old)?));
        faces.push(("alpha_f_l".to_string(), dev.download(tf.liq.alpha_f)?));
        faces.push(("mu_eff".to_string(), dev.download(tf.mu_eff)?));
        if let Some(b) = &tf.boil {
            cells.extend(b.restart_cells(dev)?);
        }
        if let Some(e) = &tf.energy {
            cells.extend(e.restart_cells(dev)?);
        }
        cells.extend(phase_turbulence::restart_cells(fl, &tf)?);
        faces.extend(phase_turbulence::restart_faces(fl, &tf)?);
        let saved = Saved {
            phases: tf.disp.iter().map(|d| d.name.clone()).collect(),
            cells: cells.iter().map(|(n, _)| n.clone()).collect(),
            faces: faces.iter().map(|(n, _)| n.clone()).collect(),
            totals: tf.totals.clone(),
            phase_totals: tf.disp.iter().map(|d| d.totals.clone()).collect(),
        };
        Ok(crate::restart::TwoFluidRestart {
            state: serde_json::to_vec(&saved)?,
            cells,
            faces,
        })
    })();
    fl.two_fluid = Some(tf);
    r.map(Some)
}

/// Takes the state of the two-fluid model from a restart file (after the
/// liquid's fields were loaded): the fractions, velocities and fluxes of
/// the dispersed phases, the face fractions of the last pressure solution
/// and the totals. TWF003 where the file was written without the model or
/// with other dispersed phases.
pub fn restore(
    fl: &mut Flow,
    r: Option<&crate::restart::TwoFluidRestart>,
    path: &std::path::Path,
) -> Result<()> {
    let Some(mut tf) = fl.two_fluid.take() else {
        return Ok(());
    };
    let res = (|| -> Result<()> {
        let bad = |msg: String| {
            diag::err(
                Diagnostic::new(
                    diag::TWO_FLUID_RESTART,
                    format!("the restart file {}: {msg}", path.display()),
                )
                .key("run.restart"),
            )
        };
        let Some(r) = r else {
            return Err(bad(
                "it holds no state of the two-fluid model (a run without [two_fluid] wrote it)"
                    .into(),
            ));
        };
        let saved: Saved = serde_json::from_slice(&r.state)
            .map_err(|e| bad(format!("its two-fluid state cannot be read ({e})")))?;
        let names: Vec<String> = tf.disp.iter().map(|d| d.name.clone()).collect();
        if saved.phases != names {
            return Err(bad(format!(
                "it was written with the dispersed phases {:?}, the case has {:?}",
                saved.phases, names
            )));
        }
        let get = |list: &[(String, Vec<f64>)], name: &str, n: usize| -> Result<Vec<f64>> {
            let v = list
                .iter()
                .find(|(k, _)| k == name)
                .map(|(_, v)| v)
                .ok_or_else(|| bad(format!("the two-fluid array `{name}` is missing")))?;
            if v.len() != n {
                return Err(bad(format!(
                    "the two-fluid array `{name}` has {} values, the mesh needs {n}",
                    v.len()
                )));
            }
            Ok(v.clone())
        };
        let (nc, nf) = (fl.disc.n_cells, fl.disc.n_faces);
        {
            let dev = fl.dev.as_mut();
            for (i, d) in tf.disp.iter().enumerate() {
                dev.upload(d.ph.alpha, &get(&r.cells, &format!("alpha_{i}"), nc)?)?;
                for (c, b) in ["ux", "uy", "uz"].into_iter().zip(d.f.u.all()) {
                    dev.upload(b, &get(&r.cells, &format!("{c}_{i}"), nc)?)?;
                }
                dev.upload(
                    d.f.mass_flux,
                    &get(&r.faces, &format!("mass_flux_{i}"), nf)?,
                )?;
                dev.upload(d.ph.x_old, &get(&r.faces, &format!("x_old_{i}"), nf)?)?;
                dev.upload(d.ph.alpha_f, &get(&r.faces, &format!("alpha_f_{i}"), nf)?)?;
                // (files written before 2026-12-11 lack them: the start
                // values of the attach stay)
                let td = format!("td_{i}");
                if r.faces.iter().any(|(k, _)| *k == td) {
                    dev.upload(d.td, &get(&r.faces, &td, nf)?)?;
                }
            }
            // (D555; a file written with the cell form lacks them: the first
            // step takes the density of the mixture)
            if tf.force.is_some() && r.cells.iter().any(|(k, _)| k == "d_l") {
                for (i, d) in tf.disp.iter().enumerate() {
                    dev.upload(d.w.d, &get(&r.cells, &format!("d_{i}"), nc)?)?;
                }
                dev.upload(fl.w.d, &get(&r.cells, "d_l", nc)?)?;
            }
            dev.upload(tf.liq.x_old, &get(&r.faces, "x_old_l", nf)?)?;
            dev.upload(tf.liq.alpha_f, &get(&r.faces, "alpha_f_l", nf)?)?;
            dev.upload(tf.mu_eff, &get(&r.faces, "mu_eff", nf)?)?;
            if let Some(b) = tf.boil.as_mut() {
                b.restore_cells(dev, &mut |name| get(&r.cells, name, nc))?;
            }
            if let Some(e) = tf.energy.as_mut() {
                e.restore_cells(
                    dev,
                    &mut |name| get(&r.cells, name, nc),
                    saved.totals.energy.as_ref(),
                )?;
            }
        }
        phase_turbulence::restore(fl, &mut tf, &mut |cell, name| {
            if cell {
                get(&r.cells, name, nc)
            } else {
                get(&r.faces, name, nf)
            }
        })?;
        if saved.phase_totals.len() != tf.disp.len() {
            return Err(bad("the totals of its phases do not fit the case".into()));
        }
        for (d, t) in tf.disp.iter_mut().zip(saved.phase_totals) {
            d.totals = t;
        }
        if let (Some(b), Some(t)) = (tf.boil.as_mut(), saved.totals.boiling.clone()) {
            b.totals = t;
        }
        if let (Some(e), Some(t)) = (tf.energy.as_mut(), saved.totals.energy.clone()) {
            e.totals = t;
        }
        tf.totals = saved.totals;
        tf.refresh_fractions(fl)?;
        tf.download(fl, None)
    })();
    fl.two_fluid = Some(tf);
    res
}

/// The vapour pressure (Pa) of `[two_fluid.cavitation]` at the start
/// temperature of the liquid, for the nuclei (step 36, CV7).
pub fn start_vapour_pressure(case: &crate::case::FlowCase) -> Result<f64> {
    use heat::VapourPressure as V;
    let t = &case.two_fluid;
    let (Some(c), Some(e)) = (&t.cavitation, &t.energy) else {
        anyhow::bail!("[two_fluid.cavitation] is missing");
    };
    let tl = e.initial_temperature;
    Ok(match &c.vapour_pressure {
        V::Value(p) => *p,
        V::Liquid { liquid } if liquid == "water" => foehncraft_kernels::steam::p_sat(tl),
        V::Liquid { liquid } => foehncraft_kernels::liquids::by_name(liquid)
            .ok_or_else(|| anyhow::anyhow!("[two_fluid.cavitation] liquid `{liquid}`"))?
            .saturation_pressure(tl),
    })
}

/// The liquid fraction per cell and, with `[two_fluid.energy]`, the base of
/// the absolute pressure (with the head of the liquid), for the nuclei
/// (CV7); `None` without a two-fluid model.
#[allow(clippy::type_complexity)]
pub(crate) fn nuclei_view(fl: &mut Flow) -> Result<Option<(Vec<f64>, Option<Vec<f64>>)>> {
    let Some(tf) = fl.two_fluid.as_deref() else {
        return Ok(None);
    };
    let dev = fl.dev.as_mut();
    let alpha = dev.download(tf.liq.alpha)?;
    let base = match tf.energy.as_deref() {
        Some(e) => Some(dev.download(e.p_base())?),
        None => None,
    };
    Ok(Some((alpha, base)))
}

/// A cell, a volume (m³) and a number of bubbles.
pub(crate) type CellBubbles = (usize, f64, f64);

/// The exchange of bubbles with the nuclei (`[nuclei.hybrid]`, CV7): the
/// vapour phase of `[two_fluid.cavitation]` takes `given`, and each cell
/// for which `back(cell, α, n)` holds gives its bubbles up, returned here
/// with the volume of `given` that its cells could not hold (above
/// `vapour_max`). The change of volume enters the continuity over the next
/// steps (`smoothing_steps`).
pub(crate) fn nuclei_exchange(
    fl: &mut Flow,
    given: &[CellBubbles],
    back: impl Fn(usize, f64, f64) -> bool,
) -> Result<(Vec<CellBubbles>, f64)> {
    let Some(tf) = fl.two_fluid.take() else {
        return Ok((Vec::new(), 0.0));
    };
    let r = heat::nuclei_exchange(fl, &tf, given, back);
    fl.two_fluid = Some(tf);
    r
}

pub use heat::cavitation::erosion::CSV_HEAD as EROSION_CSV_HEAD;

/// The head of `cavitation.csv` (step 36, CV1).
pub const CAVITATION_CSV_HEAD: &str = "step,time,vapour_volume,vaporised,condensed,vaporised_sum,\
     condensed_sum,pressure_above_vapour_min,bubbles,bubble_diameter_max,number_substeps";

/// One backward-Euler time step of size `dt` of a two-fluid flow.
pub fn step(
    tr: &mut crate::transient::Transient,
    fl: &mut Flow,
    dt: f64,
) -> Result<crate::transient::StepReport> {
    let mut tf = fl.two_fluid.take().context("a two-fluid flow")?;
    // in rotating zones the step works with the relative fluxes, and the
    // rest of the solver (turbulence, Courant number) takes them as they
    // are: without the frames
    tf.frame_shift(fl, -1.0)?;
    let frames = fl.frames.take();
    let r = step_inner(tr, fl, &mut tf, dt);
    fl.frames = frames;
    tf.frame_shift(fl, 1.0)?;
    fl.two_fluid = Some(tf);
    r
}

fn step_inner(
    tr: &mut crate::transient::Transient,
    fl: &mut Flow,
    tf: &mut TwoFluid,
    dt: f64,
) -> Result<crate::transient::StepReport> {
    anyhow::ensure!(dt > 0.0 && dt.is_finite(), "time step {dt} must be > 0");
    let s = fl.settings.clone();
    let alpha = s.alpha_u(true);
    let alpha_p = s.alpha_p(true);
    let d = fl.dev.material_bufs();
    let np = tf.disp.len();
    // 1. α of the new level, the face fractions, the old levels
    let clock = Instant::now();
    tf.advance(fl, dt)?;
    boiling::phase_change(fl, tf, dt)?;
    heat::start(fl, tf, dt)?;
    tf.refresh_fractions(fl)?;
    tf.face_fractions(fl)?;
    tf.timing.transport += clock.elapsed().as_secs_f64();
    let clock_rest = Instant::now();
    let mut in_loop = 0.0;
    for (ph, u) in tf
        .disp
        .iter()
        .map(|g| (g.ph, g.f.u))
        .chain([(tf.liq, fl.f.u)])
    {
        for (a, b) in u.all().into_iter().zip(ph.u_old.all()) {
            fl.dev.copy(a, b)?;
        }
    }
    let levels = tr.clock.levels;
    if let Some(t) = fl.turbulence.as_mut() {
        t.step_start(fl.dev.as_mut(), levels >= 1, None)?;
    }
    phase_turbulence::step_start(fl, tf, levels >= 1)?;
    let scalar_step = fl.turbulence.as_ref().map(|_| crate::scalar::StepTime {
        time: tr.clock.time + dt,
        dt,
        a: crate::scalar::bdf(false, 1.0),
    });
    let mut first = Residuals::default();
    let mut last = Residuals::default();
    let mut outer = 0;
    tr.outer_log.clear();
    for kk in 1..=s.outer_iterations {
        let clock_loop = Instant::now();
        outer = kk;
        fl.iteration += 1;
        let mut res = Residuals {
            iteration: fl.iteration,
            ..Default::default()
        };
        // the liquid's gradients for the lift (the dispersed phases' follow
        // in their momentum)
        TwoFluid::select(fl, &tf.liq.mat, &d)?;
        fl.update_boundaries()?;
        fl.gradients()?;
        tf.interphase(fl, kk == 1)?;
        tf.timing.interphase += clock_loop.elapsed().as_secs_f64();
        // (MP5e: the velocities of the dispersed phases at the start of
        // the iteration, which the drag between them lags)
        for g in &tf.disp {
            if let Some(ul) = g.u_lag {
                for (a, b) in g.f.u.all().into_iter().zip(ul.all()) {
                    fl.dev.copy(a, b)?;
                }
            }
        }
        // the dispersed phases, the liquid lagged
        let mut rg_mom = [0.0_f64; 3];
        for i in 0..np {
            let clock = Instant::now();
            let mut rg = Residuals::default();
            tf.swap(fl, i);
            let r = tf.momentum(fl, Some(i), dt, alpha, &d, &mut rg);
            tf.swap(fl, i);
            r?;
            tf.timing.dispersed[i] += clock.elapsed().as_secs_f64();
            for (a, b) in rg_mom.iter_mut().zip(rg.momentum) {
                *a = a.max(b);
            }
            tf.disp[i].totals.residual = rg.momentum.iter().copied().fold(0.0, f64::max);
        }
        for (a, b) in fl.f.u.all().into_iter().zip(tf.u_lag.all()) {
            fl.dev.copy(a, b)?;
        }
        // the liquid
        let clock = Instant::now();
        tf.momentum(fl, None, dt, alpha, &d, &mut res)?;
        tf.timing.liquid += clock.elapsed().as_secs_f64();
        // the partial elimination of the drag, then the predicted fluxes
        let clock = Instant::now();
        let lw = fl.w;
        fl.dev.two_fluid_eliminate(&EliminateBufs {
            phases: tf
                .disp
                .iter()
                .map(|g| EliminatePhase {
                    alpha: g.ph.alpha,
                    kv: g.kv,
                    kv_time: (tf.section.virtual_mass.unwrap_or(0.0) > 0.0).then_some(g.kv_vm),
                    diag: g.w.diag,
                    u: g.f.u,
                    d: [g.w.d, g.w.ds, g.w.dc],
                    u_lag: g.u_lag,
                })
                .collect(),
            diag_l: lw.diag,
            ul: fl.f.u,
            ul_lag: tf.u_lag,
            d_l: [lw.d, lw.ds, lw.dc],
            pairs: tf
                .blend
                .as_ref()
                .map(|b| b.pairs.clone())
                .unwrap_or_default(),
        })?;
        for i in 0..np {
            let g = tf.disp[i].ph;
            tf.swap(fl, i);
            let r = tf.phase_flux(fl, &g, &d, alpha);
            tf.swap(fl, i);
            r?;
        }
        let l = tf.liq;
        tf.phase_flux(fl, &l, &d, alpha)?;
        tf.totals.gas_residual = tf
            .disp
            .iter()
            .map(|g| g.totals.residual)
            .fold(0.0, f64::max);
        tf.timing.elimination += clock.elapsed().as_secs_f64();
        // the pressure correction of the volume continuity
        let clock = Instant::now();
        let t = Instant::now();
        let w = fl.w;
        // (MP5c: the volume sources of the densities at this pressure)
        heat::pressure_source(fl, tf, dt)?;
        {
            let dev = fl.dev.as_mut();
            let l = &tf.liq;
            dev.product(tf.cv, 1.0 / l.rho, l.alpha_f, l.cf)?;
            dev.product(tf.mv, 1.0 / l.rho, l.alpha_f, w.m)?;
            for g in &tf.disp {
                dev.product(tf.flux, 1.0 / g.ph.rho, g.ph.alpha_f, g.ph.cf)?;
                dev.lincomb(tf.cv, 1.0, tf.cv, 1.0, tf.flux)?;
                dev.product(tf.flux, 1.0 / g.ph.rho, g.ph.alpha_f, g.w.m)?;
                dev.lincomb(tf.mv, 1.0, tf.mv, 1.0, tf.flux)?;
            }
            dev.net_outflow(tf.mv, w.defect)?;
            if let Some(b) = tf.volume_source() {
                // (less the volume the phase change makes, MP4, and the
                // density change, MP5c)
                dev.lincomb(w.defect, 1.0, w.defect, 1.0, b)?;
            }
            dev.throughflow(tf.mv, w.through)?;
            let dd = dev.sum_sq(w.defect)?.sqrt();
            let tt = dev.sum_sq(w.through)?.sqrt();
            res.continuity = dd / tt.max(f64::MIN_POSITIVE);
            dev.pressure_rows(tf.cv, tf.mv, w.pval, w.prhs)?;
        }
        heat::storage(fl, tf, w.pval, dt)?;
        if let Some(r) = fl.reference_cell {
            let pos = fl.disc.sell.pos(r, 0);
            fl.dev.scale_entry(w.pval, pos, 2.0)?;
        }
        fl.timings.pressure_assembly += t.elapsed().as_secs_f64();
        fl.pressure_amg(kk == 1)?;
        let t = Instant::now();
        fl.dev.fill(w.pc, 0.0)?;
        let (it, _) = fl.dev.solve(
            w.pval,
            w.prhs,
            w.pc,
            s.pressure.preconditioner,
            true,
            s.pressure_tol(true),
            s.pressure.max_iter,
        )?;
        res.pressure_iterations = it;
        if let Some(shift) = fl.reference_value(w.pc)? {
            fl.dev.subtract(w.pc, shift)?;
        }
        // (CV2: the volume sources and the rate of cavitation that the
        // pressure equation held, before the pressure moves)
        heat::correct(fl, tf, w.pc, dt)?;
        fl.timings.pressure_solve += t.elapsed().as_secs_f64();
        // the corrections of all phases
        let t = Instant::now();
        {
            let dev = fl.dev.as_mut();
            dev.gradient(
                Lsq::Pressure,
                w.pc,
                Mask::PressureCorrection,
                w.zero_boundary,
                w.gpc,
            )?;
            // (D555: the cells take the correction as their faces do)
            if let Some((b, _)) = &tf.force {
                dev.two_fluid_force(
                    b,
                    false,
                    w.pc,
                    Mask::PressureCorrection,
                    w.zero_boundary,
                    w.gpc,
                )?;
            }
            dev.correct_fluxes(tf.liq.cf, w.m, w.pc, w.mc)?;
            dev.correct_velocity(w.dc, w.gpc, fl.f.u)?;
            for g in &tf.disp {
                dev.correct_fluxes(g.ph.cf, g.w.m, w.pc, g.w.mc)?;
                dev.correct_velocity(g.w.dc, w.gpc, g.f.u)?;
            }
            dev.lincomb(fl.f.p, 1.0, fl.f.p, alpha_p, w.pc)?;
        }
        std::mem::swap(&mut fl.f.mass_flux, &mut fl.w.mc);
        for g in &mut tf.disp {
            std::mem::swap(&mut g.f.mass_flux, &mut g.w.mc);
        }
        fl.timings.pressure_assembly += t.elapsed().as_secs_f64();
        tf.timing.pressure += clock.elapsed().as_secs_f64();
        // the turbulence of the liquid (ρ_l), then its face viscosity μ_l +
        // μ_t for the phases
        let clock = Instant::now();
        if res.finite() && fl.turbulence.is_some() {
            TwoFluid::select(fl, &tf.turb, &d)?;
            fl.dev.fill(d.mu, tf.k.mu_l)?;
            if let Some(t) = fl.turbulence.as_mut() {
                t.amg_rebuild = kk == 1;
            }
            // (MP5b: the bubbles' sources in the liquid's model, then the
            // phases' own models with the liquid's new fields)
            phase_turbulence::liquid_sources(fl, tf)?;
            fl.solve_scalars(scalar_step, &mut res)?;
            fl.dev.copy(d.mu, tf.mu_eff)?;
            phase_turbulence::solve_dispersed(fl, tf, &d, scalar_step, kk == 1, &mut res)?;
        }
        tf.timing.turbulence += clock.elapsed().as_secs_f64();
        in_loop += clock_loop.elapsed().as_secs_f64();
        if !res.finite() || !tf.totals.gas_residual.is_finite() {
            fl.diverged = Some(res.clone());
            return Err(diag::err(Diagnostic::new(
                diag::RUN_DIVERGED,
                format!(
                    "the solution diverged in time step {} (t = {:.6e} s, Δt = {dt:.3e} s; \
                     liquid residuals {:?}, gas {:.3e}, continuity {:.3e})",
                    tr.clock.step + 1,
                    tr.clock.time + dt,
                    res.momentum,
                    tf.totals.gas_residual,
                    res.continuity
                ),
            )));
        }
        for (a, b) in res.momentum.iter_mut().zip(rg_mom) {
            *a = a.max(b);
        }
        if kk == 1 {
            first = res.clone();
        } else {
            first.pressure_iterations += res.pressure_iterations;
        }
        last = res.clone();
        tr.outer_log.push(res.clone());
        if kk > 1 && res.max() < s.outer_tolerance {
            break;
        }
    }
    // the old-level differences of the next step
    let t = Instant::now();
    for i in 0..np {
        let g = tf.disp[i].ph;
        tf.swap(fl, i);
        let r = tf.finish_phase(fl, &g, &d);
        tf.swap(fl, i);
        r?;
    }
    let l = tf.liq;
    tf.finish_phase(fl, &l, &d)?;
    boiling::energy(fl, tf, dt)?;
    heat::energy(fl, tf, dt)?;
    tf.download(fl, Some(dt))?;
    tf.timing.rest += (clock_rest.elapsed().as_secs_f64() - in_loop).max(0.0);
    let cfl = tr.courant(fl, dt)?;
    fl.timings.gradients += t.elapsed().as_secs_f64();
    tr.clock.time += dt;
    tr.clock.step += 1;
    tr.clock.dt_prev2 = tr.clock.dt_prev;
    tr.clock.dt_prev = dt;
    tr.clock.levels = (tr.clock.levels + 1).min(2);
    Ok(crate::transient::StepReport {
        step: tr.clock.step,
        time: tr.clock.time,
        dt,
        residuals: first,
        last,
        outer,
        cfl,
        error: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn air_water() -> k::Constants<f64> {
        k::Constants {
            rho_l: 998.2,
            rho_g: 1.2,
            mu_l: 1.0e-3,
            mu_g: 1.8e-5,
            sigma: 0.072,
            d: 4.0e-3,
            g: [0.0, -9.81, 0.0],
            lift: k::LIFT_TOMIYAMA,
            c_lift: 0.0,
            lift_damping: 1,
            wall: k::WALL_HOSOKAWA,
            c_td: 1.0,
            sato: 0.6,
            alpha_min: 1e-6,
            d_l: 0.0,
        }
    }

    /// The lift damping is 0 inside a bubble radius, 1 beyond a diameter,
    /// smooth and monotone between.
    #[test]
    fn lift_damping_near_walls() {
        assert_eq!(k::lift_wall_damping(0.3), 0.0);
        assert_eq!(k::lift_wall_damping(0.5), 0.0);
        assert_eq!(k::lift_wall_damping(1.0), 1.0);
        assert_eq!(k::lift_wall_damping(f64::INFINITY), 1.0);
        assert!((k::lift_wall_damping(0.75_f64) - 0.5).abs() < 1e-15);
        let mut last = 0.0;
        for i in 0..=100 {
            let v: f64 = k::lift_wall_damping(0.5 + 0.005 * f64::from(i));
            assert!(v >= last);
            last = v;
        }
    }

    /// The partial elimination solves the drag pair exactly and gives the
    /// separate rows' D without drag.
    #[test]
    fn elimination_solves_the_drag_pair() {
        let (kv, ag, al) = (3.0_f64, 5.0_f64, 40.0_f64);
        let (ug0, ul0, lag) = (0.7_f64, 0.4_f64, 0.45_f64);
        let (ug, ul) = k::eliminate(kv, ag, al, ug0, ul0, lag);
        let hg = ag * ug0 - kv * lag;
        let hl = al * ul0 - kv * ug0;
        assert!((ag * ug - kv * ul - hg).abs() < 1e-12);
        assert!((al * ul - kv * ug - hl).abs() < 1e-12);
        let (dg, dl): (f64, f64) = k::eliminate_d(2.0, 0.0, 0.25, 0.1, 0.3);
        assert!((dg - 0.025).abs() < 1e-15 && (dl - 0.225).abs() < 1e-15);
    }

    /// The distorted regime of Ishii & Zuber: C_D = ⅔ √Eo gives the rise
    /// speed U = √2 (g Δρ σ)^¼ / √ρ_l, independent of d.
    #[test]
    fn terminal_speed_of_a_distorted_bubble() {
        let c = air_water();
        let u = terminal_speed(&c);
        let exact = 2f64.sqrt() * (9.81 * (998.2 - 1.2) * 0.072f64).powf(0.25) / 998.2f64.sqrt();
        assert!((u / exact - 1.0).abs() < 1e-9, "{u} vs {exact}");
        assert!((u - 0.2306).abs() < 1e-3, "{u}");
    }

    /// Stokes drag at a vanishing slip: K = 18 μ_m α / d².
    #[test]
    fn drag_tends_to_stokes() {
        let c = air_water();
        let a = 0.01;
        let kk = k::drag_k(&c, a, 0.0);
        let mu_m = c.mu_l / (1.0 - a);
        assert!((kk / (18.0 * mu_m * a / (c.d * c.d)) - 1.0).abs() < 1e-12);
    }

    /// C_L of Tomiyama: positive for 4 mm air bubbles in water (towards
    /// the wall in up-flow), negative for 7 mm ones.
    #[test]
    fn lift_changes_sign_with_size() {
        let mut c = air_water();
        assert!(k::lift_tomiyama(&c, 900.0) > 0.2);
        c.d = 7.0e-3;
        assert!(k::lift_tomiyama(&c, 1500.0) < 0.0);
    }
}
