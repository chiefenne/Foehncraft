//! Two immiscible fluids by the volume-of-fluid method (L3, stage MP1).
//!
//! One set of momentum equations carries the mixture; the volume fraction
//! α of phase 1 (α = 1 in phase 1, 0 in phase 2) moves with the flow,
//!
//! ∂α/∂t + ∇·(α u) = 0,
//!
//! and sets the density ρ = α ρ₁ + (1 − α) ρ₂ and the viscosity
//! μ = α μ₁ + (1 − α) μ₂ per cell and face.
//!
//! **A time step.** At the start of each step α is advanced explicitly
//! with the volume fluxes F_f = ṁ_f/ρ_f of the step before, in sub-steps
//! that keep the outflow Courant number of every cell below
//! `max_courant`; the face values come from THINC (default), CICSAM or
//! upwind ([`foehncraft_kernels::vof`]). The mean face value of the
//! sub-steps gives the face density, so that the mass flux ṁ_f = ρ_f F_f
//! that convects the momentum is the one that moved α. The new densities
//! enter the time term of the momentum rows as level n + 1 (level n is the
//! density before the advection). The continuity of the two incompressible
//! phases is that of the volume, Σ_f F_f = 0: the pressure-correction rows
//! take the face coefficients and the fluxes divided by the face density
//! ([`FlowDevice::quotient`]); the corrections of the mass fluxes are the
//! same as for one fluid.
//!
//! **Surface tension** by the continuum surface force (Brackbill, Kothe &
//! Zemach 1992) in balanced-force form (Francois et al. 2006): the face
//! jump σ κ_f (α_N − α_P) is an offset of the reduced pressure jump, beside
//! the gravity offset ½ (b_P + b_N)·d of the balanced-force interpolation
//! (D154), so a static interface of constant curvature is in discrete
//! equilibrium with p′ = σ κ α. The curvature κ = −∇·(∇α̃/|∇α̃|) is taken
//! from α smoothed `smoothing` times; walls and symmetry planes have a
//! contact angle of 90°.
//!
//! **Ledger.** The update is conservative: the volume of phase 1 changes
//! by the boundary fluxes alone, except for the part clipped to keep
//! 0 ≤ α ≤ 1, which is booked and reported (`clipped_volume`).
//!
//! Case file:
//!
//! ```toml
//! [vof]
//! surface_tension = 0.072      # σ (N/m), default 0
//! scheme = "thinc"             # "thinc" (default) | "cicsam" | "upwind"
//! thinc_beta = 3.5             # steepness of THINC
//! max_courant = 0.25           # outflow Courant number of the α sub-steps
//! smoothing = 2                # passes of α̃ for the curvature
//! initial = 0.0                # α of the cells outside every region
//!
//! [[vof.phase]]                # phase 1 (α = 1), then phase 2
//! name = "water"
//! density = 998.2
//! viscosity = 1.0e-3
//!
//! [[vof.phase]]
//! name = "air"
//! density = 1.205
//! viscosity = 1.82e-5
//!
//! [[vof.region]]               # start regions, in order
//! shape = "box"                # "box" | "sphere" | "cylinder" | "field"
//! lower = [0.0, 0.0, 0.0]
//! upper = [0.146, 0.292, 1.0]
//! alpha = 1.0
//!
//! [vof.inflow]                 # α of the inflow per boundary (default 0)
//! inlet = 1.0
//! ```
//!
//! **Energy and phase change (stage MP2, SF14).** With `[energy]` each
//! phase gives `specific_heat` and `conductivity`; the energy equation of
//! the run (in T, D150) then takes the mixture ρ c_p = α ρ₁c₁ + (1 − α)
//! ρ₂c₂ per cell, (ρ c_p)_f of the advected face α in the heat-capacity
//! flux Ċ_f = F_f (ρ c_p)_f, and the conductivity in series, 1/λ = α/λ₁ +
//! (1 − α)/λ₂ per cell and the harmonic mean of the two cells per face
//! (the resistance of a layered interface).
//!
//! `[vof.phase_change]` adds evaporation and condensation by the energy
//! of the interface (after Rattner & Garimella 2014): the interface cells
//! (0 < α < 1, and the cell on the side of a sharp face that can change
//! phase: liquid when it is above T_sat, vapour below) are held at the
//! saturation temperature by the implicit sink S = −G (T − T_sat),
//! G = `relaxation` ρ c_p V/Δt, and the heat G (T − T_sat) of a step
//! turns into the mass rate ṁ = G (T − T_sat)/h_lv of the cell (positive:
//! evaporation), limited to the liquid (vapour) the cell holds; the heat
//! that the limit leaves is given back to the cell in the next step. The
//! rate ṁ then (one step later) adds the volume ṁ (1/ρ_v − 1/ρ_l) to the
//! continuity rows of the volume and takes ṁ/ρ_l of liquid out of α in
//! the next advance (or adds ṁ/ρ_v of vapour, if phase 1 is the vapour),
//! so that the volume source the fluxes carry is the one α loses: the
//! phase masses change by the evaporated mass alone.
//!
//! ```toml
//! [[vof.phase]]
//! name = "water"
//! density = 958.4
//! viscosity = 2.82e-4
//! specific_heat = 4216.0
//! conductivity = 0.679
//!
//! [vof.phase_change]
//! liquid = "water"                # the liquid phase (default: the denser)
//! saturation_temperature = 373.15 # T_sat (K)
//! latent_heat = 2.257e6           # h_lv (J/kg)
//! # pressure = 7.0e6              # or water: T_sat and h_lv of IAPWS-IF97
//! relaxation = 100.0              # G in units of ρ c_p V/Δt
//! ```

use crate::device::{Buf, Buf3, FlowDevice, MeltVolumeBufs, PlasticsOp, VofBufs, VofOp};
use crate::diag::{self, Diagnostic};
use crate::hostloop;
use anyhow::{Context, Result};
use foehncraft_core::exact::ExactSum;
use foehncraft_kernels::plastics;
use foehncraft_mesh::decompose::SharedComm;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The face scheme of α.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Scheme {
    /// THINC with the time-integrated face value (Xiao et al. 2005, 2011).
    #[default]
    Thinc,
    /// CICSAM (Ubbink & Issa 1999).
    Cicsam,
    /// First-order upwind (smears the interface; for checks).
    Upwind,
}

impl Scheme {
    fn code(self) -> u32 {
        use foehncraft_kernels::vof as k;
        match self {
            Self::Thinc => k::SCHEME_THINC,
            Self::Cicsam => k::SCHEME_CICSAM,
            Self::Upwind => k::SCHEME_UPWIND,
        }
    }

    /// The name of the case file.
    pub fn name(self) -> &'static str {
        match self {
            Self::Thinc => "thinc",
            Self::Cicsam => "cicsam",
            Self::Upwind => "upwind",
        }
    }
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// One `[[vof.phase]]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhaseSection {
    /// Name of the phase (output, report).
    pub name: String,
    /// Density ρ (kg/m³).
    pub density: f64,
    /// Dynamic viscosity μ (Pa s); left out for a phase with a
    /// `rheology` table.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub viscosity: f64,
    /// The viscosity law of this phase by shear rate, temperature and
    /// pressure, in place of `viscosity` (a melt that fills a mould; step
    /// 41, P2; [`crate::rheology`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rheology: Option<crate::rheology::RheologySection>,
    /// The specific volume of this phase by pressure and temperature: the
    /// phase gives way to the pressure and shrinks as it cools (a melt in
    /// the packing stage; step 41, P3; [`crate::pvt`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pvt: Option<crate::pvt::PvtSection>,
    /// The crystallisation of this phase by its cooling rate (a
    /// semi-crystalline polymer; step 41, P4; [`crate::crystallisation`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub crystallisation: Option<crate::crystallisation::CrystallisationSection>,
    /// The cure of this phase by a chemical reaction (a thermoset, a
    /// rubber, a casting resin; step 41, P7; [`crate::cure`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cure: Option<crate::cure::CureSection>,
    /// The gas dissolved in this phase that makes it foam (step 41, P8;
    /// [`crate::foam`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub foam: Option<crate::foam::FoamSection>,
    /// Specific heat c_p (J/(kg K)); needed with `[energy]` (MP2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<f64>,
    /// Thermal conductivity λ (W/(m K)); needed with `[energy]` (MP2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<f64>,
    /// The change between solid and liquid of this phase (step 41, C3;
    /// [`crate::melting`]): the keys above are those of the liquid. The
    /// solid stands still; where `solid.density` differs from `density`,
    /// the change of volume moves the free surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub melting: Option<crate::melting::MeltingSection>,
}

/// `[vof.phase_change]`: evaporation and condensation at the interface
/// (stage MP2, SF14).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PhaseChangeSection {
    /// The name of the liquid phase (default: the denser phase).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid: Option<String>,
    /// Saturation temperature T_sat (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub saturation_temperature: Option<f64>,
    /// Latent heat h_lv (J/kg).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub latent_heat: Option<f64>,
    /// Water at this pressure (Pa): T_sat and h_lv of IAPWS-IF97 (stage
    /// SF7a), where they are not given; also σ(T_sat) where `[vof]
    /// surface_tension` is not given.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure: Option<f64>,
    /// The sink G that holds the interface cells at T_sat, in units of
    /// ρ c_p V/Δt (default 100: T − T_sat ends at about 1 % of what one
    /// step of heating would give).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relaxation: Option<f64>,
}

impl PhaseChangeSection {
    /// T_sat and h_lv: given, or of IAPWS-IF97 water at `pressure`.
    pub fn saturation(&self) -> Option<(f64, f64)> {
        let sat = self
            .pressure
            .and_then(foehncraft_kernels::steam::saturation_p);
        let t = self.saturation_temperature.or(sat.as_ref().map(|s| s.t))?;
        let h = self.latent_heat.or(sat.as_ref().map(|s| s.h_fg()))?;
        Some((t, h))
    }

    /// The relaxation of the sink.
    pub fn relax(&self) -> f64 {
        self.relaxation.unwrap_or(100.0)
    }
}

/// One `[[vof.region]]`: α = `alpha` inside the shape (cell fractions by
/// the quadrature of the immersed bodies, D226), applied in order over the
/// cells' current α.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RegionSection {
    /// Shape.
    pub shape: crate::immersed::Shape,
    /// Cylinder: a point on the axis; sphere: the centre (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub centre: Option<[f64; 3]>,
    /// Radius of a cylinder or sphere (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius: Option<f64>,
    /// Axis of a cylinder (default z).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// Length of a cylinder (m); default endless.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// Lower corner of a box (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lower: Option<[f64; 3]>,
    /// Upper corner of a box (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub upper: Option<[f64; 3]>,
    /// The fraction (0 to 1) of a `field` region, an expression of x, y, z.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fraction: Option<crate::expr::Scalar>,
    /// α inside (default 1).
    #[serde(default = "one")]
    pub alpha: f64,
}

fn one() -> f64 {
    1.0
}

/// One `[[vof.gauge]]`: the height of phase 1 as a wire along gravity
/// measures it, ∫α dl on the line through `point`. A column
/// `<name>_height` of `vof.csv`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GaugeSection {
    /// The name, the column of `vof.csv` (letters, digits and `_`).
    pub name: String,
    /// A point of the wire (m); its coordinate along gravity does not count.
    pub point: [f64; 3],
}

/// `[vof]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VofSection {
    /// The two phases: phase 1 (α = 1) first.
    #[serde(default)]
    pub phase: Vec<PhaseSection>,
    /// Surface tension σ (N/m), default 0.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<f64>,
    /// Face scheme of α.
    #[serde(default)]
    pub scheme: Scheme,
    /// Steepness β of THINC (default 3.5).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thinc_beta: Option<f64>,
    /// The largest outflow Courant number of a cell in one α sub-step
    /// (default 0.25, at most 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_courant: Option<f64>,
    /// Smoothing passes of α for the curvature (default 2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smoothing: Option<u32>,
    /// α outside every region at the start (default 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<f64>,
    /// Start regions.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub region: Vec<RegionSection>,
    /// α of the inflow per boundary (default 0): a number, or an expression
    /// of x, y, z at the centre of each face (a jet that enters through a
    /// part of a side).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub inflow: BTreeMap<String, crate::expr::Scalar>,
    /// With a turbulence model: the damping factor B of the turbulence at
    /// the interface (Egorov et al. 2004; default 10, 0: none). The
    /// interface then acts on the turbulence of both phases like a moving
    /// wall; without it the shear of the interface makes far too much
    /// turbulence in the gas.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interface_damping: Option<f64>,
    /// Contact angle (degrees, through phase 1) per wall, where the
    /// interface meets it with surface tension: below 90 phase 1 wets the
    /// wall. Default 90.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub contact_angle: BTreeMap<String, f64>,
    /// The diffusivities (m²/s) of a passive scalar in phase 1 and in
    /// phase 2, in place of the one of `[scalars.<name>]`: with 0 in one
    /// phase the scalar stays in the other (a dye in water).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub scalar_diffusivity: BTreeMap<String, [f64; 2]>,
    /// Evaporation and condensation (MP2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase_change: Option<PhaseChangeSection>,
    /// Gauges of the height of phase 1 (needs `[gravity]` along an axis and
    /// a mesh at rest).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gauge: Vec<GaugeSection>,
    /// Walls that let the gas out where the other phase has reached them
    /// (the vents and gaps of a mould; step 41, P2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub venting: Option<VentingSection>,
    /// The whole viscous stress μ(∇u + ∇uᵀ) of the two phases (step 41,
    /// P8). Without it the part μ∇uᵀ is left out, which is right only where
    /// the viscosity is uniform: beside a free surface of a thick melt it
    /// is as large as the rest. Needs a phase with a `rheology` and several
    /// `outer_iterations`. Default false.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub full_stress: bool,
    /// Dry fibres that fill the whole mesh and that the phases flow through
    /// (resin infusion; step 41, P8).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub preform: Option<crate::infusion::PreformSection>,
    /// Nozzles inside the mesh that pour the first phase (step 42, PO5;
    /// [`crate::pour_nozzles`]), with the keys of `[[nozzle]]` of a particle
    /// case.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub nozzle: Vec<foehncraft_sph::nozzle::Nozzle>,
}

/// `[vof.venting]`: walls that let the lighter phase out (step 41, P2). A
/// cell at such a wall that holds some of the heavier phase loses its gas
/// at the rate (1 − α)/(`steps` Δt) times min(1, (p − `pressure`)/
/// `pressure_scale`): gas under the pressure of the melt leaves, gas ahead
/// of the front, at the pressure of the vents, stays. Without it a film of
/// gas stays between a thick melt and the wall and takes the friction and
/// the heat flow of the wall away.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VentingSection {
    /// The walls that vent (default: every wall).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub walls: Vec<String>,
    /// The pressure behind the vents (Pa, as the pressures of the case;
    /// default the operating pressure).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure: Option<f64>,
    /// The pressure above that of the vents at which a cell vents at its
    /// full rate (Pa, default 1000).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure_scale: Option<f64>,
    /// The time steps in which the gas of a cell leaves (default 4).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub steps: Option<f64>,
    /// The walls are open to the gas wherever it stands: a cell at a
    /// venting wall loses its gas also where it holds no melt yet, at the
    /// rate (1 − α)/(`steps` Δt) (p − `pressure`)/`pressure_scale` with the
    /// pressure of this very step (the term is in the pressure rows), so
    /// the gas ahead of the front leaves through the walls at a pressure
    /// just above that of the vents. For a cavity that has no outlet: the
    /// melt of a gate with a given pressure then fills it to the last
    /// cell and stops. Default false: only the gas that the melt presses
    /// on leaves, and the gas ahead of the front needs an outlet.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub open: bool,
    /// The gas leaves from every cell, not only from the cells at the
    /// venting walls: the gas is a void that the melt takes the place of,
    /// the usual model of a filling of a thin cavity, where no cell is far
    /// from a wall. Without it gas that two fronts enclose between them
    /// away from the walls stays where it is (the phases do not
    /// compress); where air would be caught shows the field `air_trap`
    /// of `[output] derived = ["filling"]`. Default false.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub everywhere: bool,
}

/// The venting walls of a run ([`VentingSection`]).
#[derive(Debug, Clone)]
struct Vent {
    /// The cells at the venting walls.
    cells: Vec<u32>,
    /// The phase that leaves (the lighter one).
    gas: usize,
    /// The pressure behind the vents, as the pressure field (Pa).
    pressure: f64,
    /// [`VentingSection::pressure_scale`].
    scale: f64,
    /// [`VentingSection::steps`].
    steps: f64,
    /// The volume that leaves per cell volume and time (1/s), per cell.
    rate: Vec<f64>,
    /// [`VentingSection::open`].
    open: bool,
    /// The time step of the rates (s; 0 before the first step).
    dt: f64,
    /// With `open`, on the device: 1 in the cells, the rate and its change
    /// with the pressure (1/(s Pa)).
    bufs: Option<[Buf; 3]>,
}

impl VofSection {
    /// True without `[vof]`.
    pub fn is_empty(&self) -> bool {
        self.phase.is_empty()
    }

    /// σ (N/m): given, or of IAPWS-IF97 water at T_sat when the phase
    /// change names a pressure.
    pub fn sigma(&self) -> f64 {
        if let Some(s) = self.surface_tension {
            return s;
        }
        match self.phase_change.as_ref().filter(|p| p.pressure.is_some()) {
            Some(p) => p
                .saturation()
                .map_or(0.0, |(t, _)| foehncraft_kernels::steam::surface_tension(t)),
            None => 0.0,
        }
    }

    /// The phase that melts and its melting (step 41, C3).
    pub fn melts(&self) -> Option<(usize, &crate::melting::MeltingSection)> {
        (self.phase.iter().enumerate()).find_map(|(i, p)| Some((i, p.melting.as_ref()?)))
    }

    /// The index of the liquid phase of the phase change.
    pub fn liquid(&self) -> usize {
        let named = self
            .phase_change
            .as_ref()
            .and_then(|p| p.liquid.as_ref())
            .and_then(|n| self.phase.iter().position(|p| &p.name == n));
        named.unwrap_or(
            if self.phase.len() == 2 && self.phase[1].density > self.phase[0].density {
                1
            } else {
                0
            },
        )
    }

    /// β of THINC.
    pub fn beta(&self) -> f64 {
        self.thinc_beta.unwrap_or(3.5)
    }

    /// The Courant number of a sub-step.
    pub fn courant(&self) -> f64 {
        self.max_courant.unwrap_or(0.25)
    }

    /// B of the damping of the turbulence at the interface.
    pub fn damping(&self) -> f64 {
        self.interface_damping.unwrap_or(10.0)
    }

    /// Smoothing passes.
    pub fn passes(&self) -> u32 {
        self.smoothing.unwrap_or(2)
    }
}

fn bad(key: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::VOF_CONFIG, msg).key(key.to_string()))
}

fn unsupported(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::VOF_UNSUPPORTED, msg))
}

/// Ranges of `[vof]` and the settings it does not work with yet (VOF001,
/// VOF002).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let v = &case.vof;
    if v.is_empty() {
        return Ok(());
    }
    if v.phase.len() != 2 {
        return Err(bad(
            "vof.phase",
            format!(
                "[vof] needs exactly two [[vof.phase]] tables, not {}",
                v.phase.len()
            ),
        ));
    }
    if let Some(p) = &v.preform {
        crate::infusion::validate(case, p)?;
    }
    if v.full_stress && !v.phase.iter().any(|p| p.rheology.is_some()) {
        return Err(bad(
            "vof.full_stress",
            "[vof] full_stress is for a thick melt: give that phase a [vof.phase.rheology] \
             (power_law with index = 1.0 is a constant viscosity). It chooses the solver \
             settings without which the run diverges"
                .to_string(),
        ));
    }
    for (i, p) in v.phase.iter().enumerate() {
        // (a phase with a viscosity law has no `viscosity`: RHE001 says so)
        let law = p.rheology.is_some() && p.viscosity == 0.0;
        if !(p.density > 0.0
            && p.density.is_finite()
            && (law || p.viscosity > 0.0)
            && p.viscosity.is_finite())
        {
            return Err(bad(
                "vof.phase",
                format!(
                    "[[vof.phase]] {} (`{}`): density and viscosity must be > 0",
                    i + 1,
                    p.name
                ),
            ));
        }
    }
    let s = v.sigma();
    if !(s >= 0.0 && s.is_finite()) {
        return Err(bad(
            "vof.surface_tension",
            format!("[vof] surface_tension {s} must be >= 0"),
        ));
    }
    let b = v.beta();
    if !(b > 0.0 && b <= 20.0) {
        return Err(bad(
            "vof.thinc_beta",
            format!("[vof] thinc_beta {b} must be in (0, 20]"),
        ));
    }
    let c = v.courant();
    if !(c > 0.0 && c <= 1.0) {
        return Err(bad(
            "vof.max_courant",
            format!("[vof] max_courant {c} must be in (0, 1]"),
        ));
    }
    if v.passes() > 10 {
        return Err(bad(
            "vof.smoothing",
            "[vof] smoothing must be at most 10".into(),
        ));
    }
    let d = v.damping();
    if !(d >= 0.0 && d.is_finite()) {
        return Err(bad(
            "vof.interface_damping",
            format!("[vof] interface_damping {d} must be >= 0"),
        ));
    }
    let a0 = v.initial.unwrap_or(0.0);
    if !(0.0..=1.0).contains(&a0) {
        return Err(bad(
            "vof.initial",
            format!("[vof] initial {a0} must be in [0, 1]"),
        ));
    }
    for (i, r) in v.region.iter().enumerate() {
        if !(0.0..=1.0).contains(&r.alpha) {
            return Err(bad(
                "vof.region",
                format!(
                    "[[vof.region]] {}: alpha {} must be in [0, 1]",
                    i + 1,
                    r.alpha
                ),
            ));
        }
    }
    let mut names = std::collections::BTreeSet::new();
    for g in &v.gauge {
        let refuse = |what: &str| {
            Err(bad(
                "vof.gauge",
                format!("[[vof.gauge]] {}: {what}", g.name),
            ))
        };
        if g.name.is_empty()
            || !g
                .name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || c == '_')
            || !names.insert(&g.name)
        {
            return refuse("the name must be new, of letters, digits and `_`");
        }
        if gravity_axis(case).is_none() {
            return refuse("the height needs [gravity] along x, y or z");
        }
        if case.mesh_motion.is_some() || case.engine.is_some() || !case.sliding.is_empty() {
            return refuse("a gauge needs a mesh at rest");
        }
    }
    for (name, a) in &v.inflow {
        inflow_alpha(case, name, a)?;
        if !case.boundary.contains_key(name) {
            return Err(bad(
                "vof.inflow",
                format!("[vof.inflow] names the boundary `{name}`, which the case does not have"),
            ));
        }
    }
    for (name, a) in &v.contact_angle {
        if !(0.0..=180.0).contains(a) {
            return Err(bad(
                "vof.contact_angle",
                format!("[vof.contact_angle] {name} = {a} must be in [0, 180] degrees"),
            ));
        }
        if !matches!(
            case.boundary.get(name),
            Some(crate::bc::BoundaryCondition::Wall { .. })
        ) {
            return Err(bad(
                "vof.contact_angle",
                format!("[vof.contact_angle] names `{name}`, which is no wall of the case"),
            ));
        }
        if v.sigma() == 0.0 {
            return Err(bad(
                "vof.contact_angle",
                "[vof.contact_angle] needs a surface tension > 0".into(),
            ));
        }
    }
    // what the first version does not have
    let mut no = Vec::new();
    if case.time.is_none() {
        no.push("a steady case (VOF needs [time])");
    }
    let model = case.turbulence.model;
    if model.has_zeta() {
        no.push(
            "a turbulence model with an elliptic equation (use k-omega-sst, k-epsilon or \
             realizable-k-epsilon)",
        );
    }
    if case.turbulence.hybrid.is_some() {
        no.push("a hybrid RANS-LES model ([turbulence.hybrid])");
    }
    if let Some(e) = &case.energy {
        for (i, p) in v.phase.iter().enumerate() {
            let ok = |x: Option<f64>| x.is_some_and(|x| x > 0.0 && x.is_finite());
            if !(ok(p.specific_heat) && ok(p.conductivity)) {
                return Err(bad(
                    "vof.phase",
                    format!(
                        "[[vof.phase]] {} (`{}`): with [energy] each phase needs \
                         specific_heat and conductivity > 0",
                        i + 1,
                        p.name
                    ),
                ));
            }
        }
        if e.density != crate::density::DensityModel::Constant {
            no.push("[energy] density = \"variable\" (the phases have their own densities)");
        }
    }
    if let Some(pc) = &v.phase_change {
        if case.energy.is_none() {
            return Err(bad(
                "vof.phase_change",
                "[vof.phase_change] needs the energy equation ([energy])".into(),
            ));
        }
        if let Some(n) = &pc.liquid
            && !v.phase.iter().any(|p| &p.name == n)
        {
            return Err(bad(
                "vof.phase_change.liquid",
                format!("[vof.phase_change] liquid = `{n}` is not the name of a [[vof.phase]]"),
            ));
        }
        if let Some(p) = pc.pressure
            && foehncraft_kernels::steam::saturation_p(p).is_none()
        {
            return Err(bad(
                "vof.phase_change.pressure",
                format!(
                    "[vof.phase_change] pressure {p} Pa is outside the saturation line of \
                     IAPWS-IF97 (611.2 Pa to 22.064 MPa)"
                ),
            ));
        }
        match pc.saturation() {
            Some((t, h)) if t > 0.0 && t.is_finite() && h > 0.0 && h.is_finite() => {}
            Some(_) => {
                return Err(bad(
                    "vof.phase_change",
                    "[vof.phase_change] saturation_temperature and latent_heat must be > 0".into(),
                ));
            }
            None => {
                return Err(bad(
                    "vof.phase_change",
                    "[vof.phase_change] needs saturation_temperature and latent_heat, or the \
                     pressure of water"
                        .into(),
                ));
            }
        }
        let r = pc.relax();
        if !(r > 0.0 && r.is_finite()) {
            return Err(bad(
                "vof.phase_change.relaxation",
                format!("[vof.phase_change] relaxation {r} must be > 0"),
            ));
        }
    }
    if case.species.is_some() {
        no.push("species");
    }
    for (name, g) in &v.scalar_diffusivity {
        if g.iter().any(|g| !(*g >= 0.0 && g.is_finite())) {
            return Err(bad(
                "vof.scalar_diffusivity",
                format!("[vof.scalar_diffusivity] {name} = {g:?} must be >= 0"),
            ));
        }
        if !case.scalars.contains_key(name) {
            return Err(bad(
                "vof.scalar_diffusivity",
                format!("[vof.scalar_diffusivity] names `{name}`, which is not in [scalars]"),
            ));
        }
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
    // (cut bodies are ordinary walls of an ordinary mesh)
    if !case.immersed.is_empty() && !case.immersed.is_cut() {
        no.push("penalised immersed bodies (use [immersed] method = \"cut\")");
    }
    if case.solver.algorithm == Some(crate::simplec::Algorithm::Coupled) {
        no.push("the coupled algorithm (PISO and SIMPLEC only)");
    }
    if case.flow.frame_rotation != [0.0; 3] {
        no.push("a rotating domain (flow.frame_rotation; use [[mrf]] without a zone)");
    }
    if case.sliding.iter().any(|s| !s.imprinted()) {
        no.push("conformal [[sliding]] (give rotor_interface and stator_interface)");
    }
    // (the mass flow through one section changes as the interface passes
    // it; only the volume flow is the same in every section)
    if case.boundary.values().any(|b| {
        matches!(
            b,
            crate::bc::BoundaryCondition::Periodic {
                mass_flow: Some(_),
                ..
            }
        )
    }) {
        no.push(
            "a periodic pair driven by `mass_flow` (the mass flow through a section changes \
             with the phase that passes it; give `pressure_gradient`)",
        );
    }
    if !no.is_empty() {
        return Err(unsupported(format!(
            "[vof] does not work with {} in this version",
            no.join(", ")
        )));
    }
    Ok(())
}

/// The account of a filling: which phase fills, and when it reached each
/// cell.
struct Fill {
    /// The phase that fills (0 or 1).
    phase: usize,
    /// The time at which its fraction in a cell first reached one half
    /// (s; −1: not yet).
    at: Vec<f64>,
    /// The fraction α at the end of the step before.
    before: Vec<f64>,
}

/// The volume-of-fluid state of a flow.
pub struct Vof {
    /// The settings.
    pub section: VofSection,
    /// The dry fibres that the phases flow through (step 41, P8).
    pub(crate) preform: Option<crate::infusion::Preform>,
    pub(crate) rho: [f64; 2],
    mu: [f64; 2],
    /// α per cell.
    pub alpha: Buf,
    alpha_start: Buf,
    alpha_new: Buf,
    alpha_f: Buf,
    alpha_f_mean: Buf,
    flux: Buf,
    inv_rho_f: Buf,
    /// ρ per face on the device (the divisor of the volume fluxes).
    pub rho_f: Buf,
    /// The density by which the reconstruction of the pressure force divides
    /// at a face: ρ_f, or that of `Vof::drive`.
    pub drive_f: Buf,
    /// Owner and neighbour of the faces, where `drive_f` is not ρ_f.
    sides: Option<std::sync::Arc<[Vec<u32>; 2]>>,
    grad: Buf3,
    /// |∇α̃| per cell.
    pub(crate) gnorm: Buf,
    clipped: Buf,
    pub(crate) work: Buf,
    work2: Buf,
    kappa: Buf,
    tension: Buf,
    alpha_b: Buf,
    /// cos θ of the contact angle per boundary face and the gradient of the
    /// smoothed α turned to it.
    contact: Option<(Buf, Buf3)>,
    /// The raw face offsets o_f of gravity and surface tension (device).
    pub offset: Buf,
    /// ρ per cell (device).
    pub rho_c: Buf,
    /// A phase has a viscosity law (step 41, P2): a thick fluid.
    thick: bool,
    /// The phase with the law.
    thick_phase: usize,
    /// A phase whose volume follows the pressure and the temperature
    /// (`[vof.phase.pvt]`; step 41, P3).
    squeeze: Option<Squeeze>,
    /// A phase that foams (step 41, P8).
    pub(crate) foam: Option<crate::foam::Foam>,
    /// Scratch of [`Vof::wall_mobility`] on the device: the cell volumes,
    /// the mobility and the diagonal of its rows.
    mobility: Option<(Buf, Buf, Buf)>,
    /// 1 in the cells of the melt away from the front
    /// ([`Vof::wall_mobility`]; device), and whether α has moved since.
    inside: (Option<Buf>, bool),
    /// The device has newer rates of the vents and of the phase with a
    /// `pvt` table than the host.
    rates_newer: bool,
    /// A filling (venting walls or a phase with a viscosity law): the
    /// phase that fills and the time at which its fraction in a cell first
    /// reached one half (s; −1: not yet), the field `fill_time`.
    fill: Option<Fill>,
    /// The balanced body force B_P per unit volume (device).
    pub body: Buf3,
    /// Scratch of the volume-based pressure rows: c_f/ρ_f.
    pub cf_vol: Buf,
    /// Scratch: ṁ_f/ρ_f.
    pub m_vol: Buf,
    /// The mass fluxes that moved α from level n to n + 1: Σ ṁ_f of them
    /// is −(ρⁿ⁺¹ − ρⁿ)V/Δt, so a passive scalar that moves with them keeps
    /// its total Σ ρ V c. The fluxes after the pressure solve move the next
    /// α.
    pub m_moved: Option<Buf>,
    /// ρ per cell of the last mix (host).
    pub rho_cell: Vec<f64>,
    /// ρ per face of the last mix (host).
    pub rho_face: Vec<f64>,
    /// α per cell of the last mix (host).
    pub alpha_host: Vec<f64>,
    /// α per face of the last mix (host).
    pub(crate) alpha_face: Vec<f64>,
    /// ρ at the time levels n and n − 1.
    old: Option<[Vec<f64>; 2]>,
    saved: Option<Saved>,
    /// σ κ_f (α_N − α_P) per face of the last refresh.
    pub tension_offset: Vec<f64>,
    /// α from the particles for the next advance.
    pub given: Option<Given>,
    /// The source of the nozzles inside the mesh.
    pub(crate) pour: Option<crate::pour_nozzles::Pour>,
    /// Storage of mass of the last step (kg/s) where α was given: the one
    /// that its mass fluxes balance.
    pub mass_rate: Option<f64>,
    /// The totals of the run.
    pub totals: Totals,
    pub(crate) volume: Vec<f64>,
    /// The cells of each gauge with the length of its wire in them (m).
    gauges: Vec<Vec<(u32, f64)>>,
    /// c_p and λ of the two phases, with `[energy]` (MP2).
    pub(crate) thermal: Option<([f64; 2], [f64; 2])>,
    /// The phase change (MP2).
    pub pc: Option<PhaseChange>,
    /// The phase that melts (step 41, C3).
    melt: Option<Melting>,
    /// Walls that let the gas out (step 41, P2).
    vent: Option<Vent>,
    /// The sink rate of α per cell (1/s) of the phase change (device).
    sink: Buf,
    /// Host copies of the connectivity: owner, neighbour, weight.
    owner: Vec<u32>,
    neighbour: Vec<u32>,
    weight: Vec<f64>,
    /// The face neighbours of the cells (with a phase change only).
    adjacent: Adjacent,
    /// On a deforming mesh: the cell volumes of the start of the step.
    volume_old: Option<Buf>,
    /// On a deforming mesh with walls that accelerate: their acceleration
    /// along the normal, per boundary face (m/s²).
    wall_accel: Option<Buf>,
    /// The ranks of the run (MPI), for sums and extremes over all cells.
    comm: Option<SharedComm>,
    /// The normals of gradients below this length are zero: 10⁻⁶ over the
    /// mean cell size (1/m).
    delta: f64,
    /// The subgrid terms of a large-eddy simulation (`[les.interface]`,
    /// step 38, LM3).
    pub(crate) subgrid: Option<crate::les_interface::Subgrid>,
}

/// The volume that the solid of a melting phase makes (step 41, C3).
///
/// The advection of a step takes the volume fluxes of the step before, so
/// α must take the volume source that those fluxes carry: what the solid
/// made in step n enters the continuity rows of step n + 1 and α in step
/// n + 2. `owed` holds what is still to come, so that nothing is lost when
/// the time step changes.
#[derive(Debug, Clone)]
struct Melting {
    /// The phase that melts.
    phase: usize,
    /// The density of its solid (kg/m³).
    rho_solid: f64,
    /// Volume still to be made, over the cell volume.
    owed: Vec<f64>,
    /// The rate in the fluxes of now (1/s).
    rate: Vec<f64>,
}

/// The volume fraction that the particles of a coupled run give (step 40,
/// S5): cells, α there and its weight against the advected one.
#[derive(Debug, Clone, Default)]
pub struct Given {
    /// Cells, ascending.
    pub cells: Vec<u32>,
    /// α of the particles.
    pub alpha: Vec<f64>,
    /// 0: the advected α stays, 1: that of the particles.
    pub weight: Vec<f64>,
}

/// β of the ω equation in the damping of Egorov et al. (2004).
const BETA_DAMPING: f64 = 0.075;

/// The length of the cell `c` of volume `v` along the unit vector `n`:
/// 2 V/Σ_f |S_f·n| (exact for a box along its axes).
fn normal_length(disc: &foehncraft_fv::disc::Discretisation, c: usize, n: [f64; 3], v: f64) -> f64 {
    let (lo, hi) = (disc.cell_ptr[c] as usize, disc.cell_ptr[c + 1] as usize);
    let s: f64 = disc.cell_faces[lo..hi]
        .iter()
        .map(|&e| {
            let f = foehncraft_kernels::unpack_face(e).0;
            let a = &disc.face_area;
            (a.x[f] * n[0] + a.y[f] * n[1] + a.z[f] * n[2]).abs()
        })
        .sum();
    2.0 * v / s
}

/// The exact sum of `x` over the values of all ranks (collective), the same
/// bits for any number of ranks.
fn sum_over(comm: &Option<SharedComm>, x: impl Iterator<Item = f64>) -> f64 {
    // (a slice is summed in batches, much faster than value by value)
    let x: Vec<f64> = x.collect();
    let mut s = ExactSum::default();
    s.add_slice(&x);
    comm.as_ref().map_or_else(|| s.value(), |c| c.sum_exact(&s))
}

/// The state of the phase change (MP2).
#[derive(Debug, Clone)]
pub struct PhaseChange {
    /// T_sat (K).
    pub t_sat: f64,
    /// h_lv (J/kg).
    pub h_lv: f64,
    /// The index of the liquid phase.
    pub liquid: usize,
    relax: f64,
    /// The interface cells of the current step and their G (W/K).
    rows: Vec<(u32, f64)>,
    /// The heat per cell (W) the limit of the last conversion left, given
    /// back in the current step.
    carry: Vec<f64>,
    /// The mass rate per cell (kg/s, evaporation positive) of the
    /// continuity rows of the current step; it leaves α in the next
    /// advance.
    pub used: Vec<f64>,
    /// `used` moved into the pure vapour cells beside the interface (kg/s
    /// per cell): where the vapour volume appears.
    vap: Vec<f64>,
    /// `used` moved into the pure liquid cells beside the interface: where
    /// the liquid volume vanishes.
    liq: Vec<f64>,
    /// Δt of the current step.
    dt: f64,
}

/// What [`Vof::step_back`] restores.
#[derive(Debug)]
struct Saved {
    old: Option<[Vec<f64>; 2]>,
    rho_cell: Vec<f64>,
    rho_face: Vec<f64>,
    alpha: Vec<f64>,
    alpha_face: Vec<f64>,
    totals: Totals,
    pc: Option<PhaseChange>,
    melt: Option<Melting>,
    vent: Option<Vent>,
    pour: Option<crate::pour_nozzles::Pour>,
    /// The host copies of the phase with a `pvt` table: temperature and
    /// pressure seen, rate and inflow.
    squeeze: Option<[Vec<f64>; 4]>,
}

/// The totals of a run (for `result.json` and `vof.csv`).
#[derive(Debug, Clone, Default, Serialize, Deserialize, schemars::JsonSchema, PartialEq)]
pub struct Totals {
    /// Volume of phase 1 at the start (m³).
    pub volume_start: f64,
    /// Volume of phase 1 now (m³).
    pub volume: f64,
    /// Volume of phase 1 that left through the boundaries (m³, net).
    pub volume_out: f64,
    /// Volume clipped to keep 0 ≤ α ≤ 1 (m³, signed sum).
    pub clipped_volume: f64,
    /// Sub-steps of the last step.
    pub substeps: usize,
    /// Most sub-steps in a step.
    pub max_substeps: usize,
    /// Smallest and largest α after the last step.
    pub alpha_range: [f64; 2],
    /// Volume of phase 1 the phase change took out (m³, net; MP2).
    #[serde(default)]
    pub volume_phase_change: f64,
    /// The mass evaporated over the run (kg, net; condensation negative).
    #[serde(default)]
    pub evaporated: f64,
    /// The evaporation rate of the current step (kg/s, net).
    #[serde(default)]
    pub phase_rate: f64,
    /// The interface cells held at T_sat in the current step.
    #[serde(default)]
    pub interface_cells: usize,
    /// Volume of phase 1 that the particles of a coupled run added (m³, net).
    #[serde(default)]
    pub volume_given: f64,
    /// Volume of gas that left through venting walls (m³; step 41, P2).
    pub volume_vented: f64,
}

/// The part of each cell inside each of the shapes `regions` of `key`.
fn region_parts(
    case: &crate::case::FlowCase,
    key: &'static str,
    regions: &[RegionSection],
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<Vec<Vec<f64>>> {
    let sec = crate::immersed::ImmersedSection {
        // (the permeability is not used: only the cell fractions)
        permeability: Some(1.0),
        samples: Some(6),
        body: regions
            .iter()
            .enumerate()
            .map(|(i, r)| crate::immersed::BodySection {
                name: format!("vof-region-{}", i + 1),
                shape: r.shape,
                centre: r.centre,
                radius: r.radius,
                axis: r.axis,
                normal: None,
                length: r.length,
                lower: r.lower,
                upper: r.upper,
                fraction: r.fraction.clone(),
                file: None,
                scale: None,
                resolution: None,
                invert: None,
                omega: None,
                patches: None,
            })
            .collect(),
        topology: None,
        ..Default::default()
    };
    let bodies = crate::immersed::bodies_with(&sec, &case.env()?)
        .map_err(|e| bad(key, format!("[[{key}]]: {e:#}")))?;
    Ok(crate::immersed::fractions(&bodies, 6, mesh, geo))
}

/// The start field of α from `[vof] initial` and the regions.
pub fn start_alpha(case: &crate::case::FlowCase, mesh: &Mesh, geo: &Geometry) -> Result<Vec<f64>> {
    let v = &case.vof;
    let nc = mesh.n_cells;
    let mut a = vec![v.initial.unwrap_or(0.0); nc];
    if !v.region.is_empty() {
        let fr = region_parts(case, "vof.region", &v.region, mesh, geo)?;
        for (r, f) in v.region.iter().zip(&fr) {
            for c in 0..nc {
                a[c] = a[c] * (1.0 - f[c]) + r.alpha * f[c];
            }
        }
    }
    if let Some(n) = crate::pour_nozzles::Nozzles::of(case, mesh, geo)? {
        n.fill(&mut a)?;
    }
    Ok(a)
}

impl Vof {
    /// The VOF state of `case` with the start field `alpha` (per cell) on a
    /// flow device; `open` marks the boundary faces whose curvature takes
    /// the owner's normal, `alpha_b` is the inflow α per boundary face.
    pub fn new(
        section: VofSection,
        dev: &mut dyn FlowDevice,
        disc: &foehncraft_fv::disc::Discretisation,
        alpha: &[f64],
        open: &[u32],
        alpha_b: &[f64],
        cos_b: &[f64],
    ) -> Result<Self> {
        let (nc, nf) = (disc.n_cells, disc.n_faces);
        let cell = |dev: &mut dyn FlowDevice| dev.alloc(nc);
        let face = |dev: &mut dyn FlowDevice| dev.alloc(nf);
        let a = cell(dev)?;
        dev.upload(a, alpha)?;
        let grad = Buf3 {
            x: cell(dev)?,
            y: cell(dev)?,
            z: cell(dev)?,
        };
        let ab = dev.alloc(nf - disc.n_interior)?;
        dev.upload(ab, alpha_b)?;
        dev.vof_open(open)?;
        let contact = if section.contact_angle.is_empty() {
            None
        } else {
            let cos = dev.alloc(nf - disc.n_interior)?;
            dev.upload(cos, cos_b)?;
            let turned = Buf3 {
                x: cell(dev)?,
                y: cell(dev)?,
                z: cell(dev)?,
            };
            Some((cos, turned))
        };
        let p = section.phase.clone();
        let rho = [p[0].density, p[1].density];
        let mu = [p[0].viscosity, p[1].viscosity];
        let comm = dev.comm();
        // α with the halo cells of a run on ranks (without: the cells)
        let alpha = &dev.download_with_halo(a)?;
        let all = sum_over(&comm, disc.cell_volume[..nc].iter().copied());
        let count = sum_over(&comm, std::iter::once(nc as f64));
        let rho_f = face(dev)?;
        let sides = (section.full_stress || !section.nozzle.is_empty()).then(|| {
            std::sync::Arc::new([
                disc.owner.clone(),
                disc.neighbour[..disc.n_interior].to_vec(),
            ])
        });
        let drive_f = if sides.is_some() { face(dev)? } else { rho_f };
        let mut v = Self {
            comm,
            delta: 1e-6 / (all / count).cbrt(),
            rho,
            mu,
            alpha: a,
            alpha_start: cell(dev)?,
            alpha_new: cell(dev)?,
            alpha_f: face(dev)?,
            alpha_f_mean: face(dev)?,
            flux: face(dev)?,
            inv_rho_f: face(dev)?,
            rho_f,
            drive_f,
            sides,
            grad,
            gnorm: cell(dev)?,
            clipped: cell(dev)?,
            work: cell(dev)?,
            work2: cell(dev)?,
            kappa: cell(dev)?,
            tension: face(dev)?,
            offset: face(dev)?,
            rho_c: cell(dev)?,
            thick: false,
            thick_phase: 0,
            squeeze: None,
            foam: None,
            mobility: None,
            inside: (None, true),
            rates_newer: false,
            fill: None,
            body: Buf3 {
                x: cell(dev)?,
                y: cell(dev)?,
                z: cell(dev)?,
            },
            alpha_b: ab,
            contact,
            cf_vol: face(dev)?,
            m_vol: face(dev)?,
            m_moved: None,
            rho_cell: Vec::new(),
            rho_face: Vec::new(),
            alpha_host: alpha.to_vec(),
            preform: None,
            alpha_face: Vec::new(),
            old: None,
            saved: None,
            tension_offset: vec![0.0; nf],
            given: None,
            pour: (!section.nozzle.is_empty())
                .then(|| crate::pour_nozzles::Pour::new(section.nozzle.len(), nc)),
            mass_rate: None,
            totals: Totals::default(),
            volume: disc.cell_volume[..nc].to_vec(),
            thermal: None,
            pc: None,
            melt: None,
            vent: None,
            sink: cell(dev)?,
            owner: disc.owner[..nf].to_vec(),
            neighbour: disc.neighbour[..disc.n_interior].to_vec(),
            weight: disc.weight[..nf].to_vec(),
            adjacent: Adjacent::default(),
            volume_old: None,
            wall_accel: None,
            gauges: Vec::new(),
            subgrid: None,
            section,
        };
        if p.iter()
            .all(|x| x.specific_heat.is_some() && x.conductivity.is_some())
        {
            let c = |i: usize| p[i].specific_heat.unwrap_or(1.0);
            let k = |i: usize| p[i].conductivity.unwrap_or(1.0);
            v.thermal = Some(([c(0), c(1)], [k(0), k(1)]));
        }
        if let Some((phase, s)) = v.section.melts() {
            v.melt = Some(Melting {
                phase,
                rho_solid: s.solid.density.unwrap_or(rho[phase]),
                owed: vec![0.0; nc],
                rate: vec![0.0; nc],
            });
        }
        if let Some((t_sat, h_lv)) = v.section.phase_change.as_ref().and_then(|q| q.saturation()) {
            let q = v.section.phase_change.as_ref().expect("phase change");
            v.adjacent = Adjacent::new(disc);
            v.pc = Some(PhaseChange {
                t_sat,
                h_lv,
                liquid: v.section.liquid(),
                relax: q.relax(),
                rows: Vec::new(),
                carry: vec![0.0; nc],
                used: vec![0.0; nc],
                vap: vec![0.0; nc],
                liq: vec![0.0; nc],
                dt: 0.0,
            });
        }
        // the start face values: linear between the cells
        let af = linear_faces(disc, alpha);
        dev.upload(v.alpha_f_mean, &af)?;
        v.mix(dev, alpha, &af);
        v.totals.volume_start = v.phase_volume(dev, alpha);
        v.totals.volume = v.totals.volume_start;
        v.totals.alpha_range = v.range(alpha);
        Ok(v)
    }

    /// Sets the volume fluxes F_f (m³/s) of the next advance (a prescribed
    /// velocity: the advection checks).
    pub fn set_flux(&mut self, dev: &mut dyn FlowDevice, flux: &[f64]) -> Result<()> {
        dev.upload(self.flux, flux)
    }

    /// A face buffer for the density ratio of a step start (free outside
    /// the pressure rows).
    pub fn ratio_buf(&self) -> Buf {
        self.cf_vol
    }

    /// The buffer of the volume fluxes.
    pub fn flux_buf(&self) -> Buf {
        self.flux
    }

    /// α per face of the last mix (host).
    pub fn face_alpha(&self) -> Vec<f64> {
        self.alpha_face.clone()
    }

    /// The device buffer of [`Vof::face_alpha`].
    pub(crate) fn alpha_face_buffer(&self) -> Buf {
        self.alpha_f_mean
    }

    /// The densities and viscosities of phase 1 and 2.
    pub fn properties(&self) -> ([f64; 2], [f64; 2]) {
        (self.rho, self.mu)
    }

    fn phase_volume(&self, dev: &dyn FlowDevice, a: &[f64]) -> f64 {
        let v = &self.volume;
        let n = a.len().min(v.len());
        let [s] = hostloop::run(dev, n, || hostloop::accumulate(n, |c| [a[c] * v[c]]));
        (self.comm.as_ref()).map_or_else(|| s.value(), |c| c.sum_exact(&s))
    }

    /// The length of a gradient below which there is no interface (1/m).
    pub(crate) fn smallest_gradient(&self) -> f64 {
        self.delta
    }

    /// The exact sum of the values `x` of the own cells over all ranks.
    pub(crate) fn sum(&self, x: &[f64]) -> f64 {
        sum_over(&self.comm, x.iter().copied())
    }

    /// The smallest and the largest of the cell values `a` over all ranks.
    fn range(&self, a: &[f64]) -> [f64; 2] {
        let own = &a[..self.volume.len()];
        let lo = own.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = own.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        match &self.comm {
            Some(c) => [c.min(lo), c.max(hi)],
            None => [lo, hi],
        }
    }

    /// ρ and μ from α per cell and per face (host).
    fn mix(&mut self, dev: &dyn FlowDevice, a: &[f64], af: &[f64]) {
        let [r1, r2] = self.rho;
        self.rho_cell = hostloop::map_light(dev, a.len(), |c| a[c] * r1 + (1.0 - a[c]) * r2);
        self.rho_face = hostloop::map_light(dev, af.len(), |f| af[f] * r1 + (1.0 - af[f]) * r2);
        self.alpha_host = a.to_vec();
        self.alpha_face = af.to_vec();
        self.inside.1 = true;
    }

    /// The drag of the preform per cell (kg/s) at the α of the last mix.
    pub(crate) fn preform_drag(&self) -> Option<Vec<f64>> {
        Some(self.preform.as_ref()?.drag(&self.alpha_host, self.mu))
    }

    /// μ per face of the last mix.
    pub fn mu_face(&self, dev: &dyn FlowDevice, af: &[f64]) -> Vec<f64> {
        let [m1, m2] = self.mu;
        hostloop::map_light(dev, af.len(), |f| af[f] * m1 + (1.0 - af[f]) * m2)
    }

    /// Advances α over a step `dt` with the volume fluxes of the current
    /// mass flux `mass_flux` (divided by the face densities of the last
    /// mix): sub-steps, clipping, the mean face values. `frames`: the
    /// volume fluxes **S**·**V** of rotating zones, which α does not feel.
    /// Returns the face values α_f (mean over the sub-steps).
    pub fn advance(
        &mut self,
        dev: &mut dyn FlowDevice,
        mass_flux: Buf,
        frames: Option<Buf>,
        dt: f64,
        boundary_start: usize,
    ) -> Result<Vec<f64>> {
        dev.quotient(self.flux, 1.0, mass_flux, self.rho_f)?;
        let Some(frames) = frames else {
            return self.advance_flux(dev, dt, boundary_start);
        };
        dev.lincomb(self.flux, 1.0, self.flux, -1.0, frames)?;
        let af = self.advance_flux(dev, dt, boundary_start)?;
        dev.lincomb(self.flux, 1.0, self.flux, 1.0, frames)?;
        Ok(af)
    }

    /// [`Vof::advance`] on a deforming mesh: α goes with the fluxes relative
    /// to the faces, F_f − δV_f/Δt (`flux`, `sweep`), from the cell volumes
    /// `volume_old` to those of the mesh, so that the volume of the phase is
    /// kept to round-off. The buffer of the fluxes then holds F_f again.
    pub fn advance_moved(
        &mut self,
        dev: &mut dyn FlowDevice,
        flux: &[f64],
        sweep: &[f64],
        volume_old: &[f64],
        dt: f64,
        boundary_start: usize,
    ) -> Result<Vec<f64>> {
        let nc = self.volume.len();
        let b = match self.volume_old {
            Some(b) => b,
            None => dev.alloc(nc)?,
        };
        self.volume_old = Some(b);
        dev.upload(b, &volume_old[..nc])?;
        let relative: Vec<f64> = flux.iter().zip(sweep).map(|(f, s)| f - s).collect();
        dev.upload(self.flux, &relative)?;
        let af = self.advance_flux(dev, dt, boundary_start)?;
        dev.upload(self.flux, flux)?;
        Ok(af)
    }

    /// The acceleration of the walls along their normal (m/s², per boundary
    /// face): the fluid beside them has it too, which the reconstruction of
    /// the pressure force takes.
    pub(crate) fn set_wall_acceleration(
        &mut self,
        dev: &mut dyn FlowDevice,
        a: &[f64],
    ) -> Result<()> {
        if a.is_empty() {
            return Ok(());
        }
        let b = match self.wall_accel {
            Some(b) => b,
            None => dev.alloc(a.len())?,
        };
        self.wall_accel = Some(b);
        dev.upload(b, a)
    }

    /// The buffer of [`Vof::set_wall_acceleration`].
    pub(crate) fn wall_acceleration(&self) -> Option<Buf> {
        self.wall_accel
    }

    /// [`Vof::advance`] with the volume fluxes already in their buffer
    /// ([`Vof::set_flux`]).
    pub fn advance_flux(
        &mut self,
        dev: &mut dyn FlowDevice,
        dt: f64,
        boundary_start: usize,
    ) -> Result<Vec<f64>> {
        dev.copy(self.alpha, self.alpha_start)?;
        // the phase change of the step before (MP2): ṁ/ρ_l of liquid leaves
        // α (or ṁ/ρ_v of vapour joins it, if phase 1 is the vapour)
        if let Some(pc) = &self.pc {
            // (the liquid leaves in the pure liquid cells beside the
            // interface, the vapour joins in the pure vapour cells: the
            // rates moved off the interface, `spread`)
            let l = pc.liquid;
            let (r, m) = if l == 0 {
                (self.rho[0], &pc.liq)
            } else {
                (-self.rho[1], &pc.vap)
            };
            let s: Vec<f64> = m
                .iter()
                .zip(&self.volume)
                .map(|(m, v)| m / (r * v))
                .collect();
            dev.upload(self.sink, &s)?;
            let removed = self.phase_volume(dev, &s);
            self.totals.volume_phase_change += removed * dt;
            let net = sum_over(&self.comm, pc.used.iter().copied());
            self.totals.evaporated += net * dt;
            self.totals.phase_rate = net;
        }
        // the volume that a solid made (step 41, C3) joins its phase
        if let Some(x) = &mut self.melt {
            for (o, r) in x.owed.iter_mut().zip(&x.rate) {
                *o -= r * dt;
            }
        }
        if let Some(x) = &mut self.pour {
            x.limit(&self.alpha_host, &self.volume, dt);
        }
        if self.melt.is_some() || self.vents() || self.pour.is_some() {
            let mut s = vec![0.0; self.volume.len()];
            // what the nozzles pour (step 42, PO5)
            if let Some(x) = &self.pour {
                for ((s, r), w) in s.iter_mut().zip(&x.flows.rate).zip(&x.flows.soaked) {
                    *s += w - r;
                }
            }
            if let Some(x) = self.melt.as_ref().filter(|x| x.phase == 0) {
                for (s, r) in s.iter_mut().zip(&x.rate) {
                    *s -= r;
                }
            }
            if let Some(q) = self.squeeze.as_ref().filter(|q| q.phase == 0) {
                for (s, r) in s.iter_mut().zip(&q.rate) {
                    *s += r;
                }
            }
            if let Some(f) = self.foam.as_ref().filter(|f| f.phase == 0) {
                for (s, r) in s.iter_mut().zip(&f.gained) {
                    *s -= r;
                }
            }
            // the gas that left through venting walls (step 41, P2): out
            // of α only where the gas is phase 1 of the case file
            if let Some(x) = &self.vent {
                if x.gas == 0 {
                    for (s, r) in s.iter_mut().zip(&x.rate) {
                        *s += r;
                    }
                }
                self.totals.volume_vented += self.phase_volume(dev, &x.rate) * dt;
            }
            dev.upload(self.sink, &s)?;
            let removed = self.phase_volume(dev, &s);
            self.totals.volume_phase_change += removed * dt;
        }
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
        anyhow::ensure!(
            n <= 2_000,
            "[vof]: {n} sub-steps of α in one time step (outflow Courant number {co:.3e}): the \
             velocity has run away or the time step is far too long (fix: a smaller \
             `time.time_step`, or `time.adaptive = true` with `time.max_cfl` below 1)"
        );
        let h = dt / n as f64;
        dev.fill(self.alpha_f_mean, 0.0)?;
        let boundary: Vec<u32> = (boundary_start as u32..self.owner.len() as u32).collect();
        let through = dev.gather(self.flux, &boundary)?;
        let mut clip = 0.0;
        for i in 0..n {
            dev.vof(
                VofOp::Gradient,
                &VofBufs {
                    alpha: Some(self.alpha),
                    out: Some(self.gnorm),
                    out3: Some(self.grad),
                    ..Default::default()
                },
            )?;
            dev.vof(
                VofOp::Faces,
                &VofBufs {
                    flux: Some(self.flux),
                    alpha: Some(self.alpha),
                    grad: Some(self.grad),
                    alpha_b: Some(self.alpha_b),
                    scheme: self.section.scheme.code(),
                    dt: h,
                    beta: self.section.beta(),
                    gnorm: self.volume_old,
                    s: i as f64 / n as f64,
                    out: Some(self.alpha_f),
                    ..Default::default()
                },
            )?;
            dev.vof(
                VofOp::Update,
                &VofBufs {
                    flux: Some(self.flux),
                    alpha_f: Some(self.alpha_f),
                    alpha: Some(self.alpha),
                    kappa: (self.pc.is_some()
                        || self.melt.is_some()
                        || self.vents()
                        || self.pour.is_some())
                    .then_some(self.sink),
                    gnorm: self.volume_old,
                    beta: i as f64 / n as f64,
                    s: (i + 1) as f64 / n as f64,
                    dt: h,
                    out: Some(self.alpha_new),
                    out2: Some(self.clipped),
                    ..Default::default()
                },
            )?;
            dev.copy(self.alpha_new, self.alpha)?;
            dev.lincomb(
                self.alpha_f_mean,
                1.0,
                self.alpha_f_mean,
                1.0 / n as f64,
                self.alpha_f,
            )?;
            // (most sub-steps clip nothing: no copy to the host for them)
            if dev.min_max(self.clipped)? != (0.0, 0.0) {
                let c = dev.download(self.clipped)?;
                clip += sum_over(&self.comm, c.iter().copied());
            }
            // the volume of phase 1 through the boundary faces
            let af = dev.gather(self.alpha_f, &boundary)?;
            self.totals.volume_out += sum_over(
                &self.comm,
                through.iter().zip(&af).map(|(fl, af)| fl * af * h),
            );
        }
        // the subgrid flux of a large-eddy simulation over the whole step
        if self.subgrid.as_ref().is_some_and(|s| s.moves_alpha()) {
            self.subgrid_flux(dev, dt)?;
        }
        if let Some(x) = &mut self.pour {
            x.moved(dt);
        }
        self.totals.clipped_volume += clip;
        self.totals.substeps = n;
        self.totals.max_substeps = self.totals.max_substeps.max(n);
        let mut a = dev.download_with_halo(self.alpha)?;
        let mut af = dev.download(self.alpha_f_mean)?;
        let given = self.given.take();
        self.mass_rate = None;
        if let Some(g) = &given {
            self.take_given(dev, g, &mut a, &mut af);
            dev.upload(self.alpha, &a)?;
            dev.upload(self.alpha_f_mean, &af)?;
        }
        self.totals.volume = self.phase_volume(dev, &a);
        self.totals.alpha_range = self.range(&a);
        self.mix(dev, &a, &af);
        if let Some(g) = &given {
            let flux = dev.download(self.flux)?;
            self.balance_given(g, &flux, dt);
        }
        Ok(af)
    }

    /// The smoothed α̃ of the present α (`smoothing` passes), its buffer, and
    /// its gradient and norm in `grad` and `gnorm`.
    pub(crate) fn smoothed(&self, dev: &mut dyn FlowDevice) -> Result<Buf> {
        // (the passes alternate between two buffers)
        let mut src = self.alpha;
        let bufs = [self.work, self.work2];
        for i in 0..self.section.passes() as usize {
            let dst = bufs[i % 2];
            dev.vof(
                VofOp::Smooth,
                &VofBufs {
                    alpha: Some(src),
                    out: Some(dst),
                    ..Default::default()
                },
            )?;
            src = dst;
        }
        dev.vof(
            VofOp::Gradient,
            &VofBufs {
                alpha: Some(src),
                out: Some(self.gnorm),
                out3: Some(self.grad),
                ..Default::default()
            },
        )?;
        Ok(src)
    }

    /// Moves α with the subgrid flux of `[les.interface]` over the step.
    fn subgrid_flux(&mut self, dev: &mut dyn FlowDevice, dt: f64) -> Result<()> {
        let Some(s) = &self.subgrid else {
            return Ok(());
        };
        if s.flux_needs_gradient() {
            self.smoothed(dev)?;
        }
        s.move_alpha(dev, dt, self.alpha, (self.grad, self.gnorm), self.alpha_new)?;
        dev.copy(self.alpha_new, self.alpha)
    }

    /// Sets α of the particles in the cells, and on the faces between two
    /// of them.
    fn take_given(&mut self, dev: &dyn FlowDevice, g: &Given, a: &mut [f64], af: &mut [f64]) {
        let mut set = vec![false; self.volume.len()];
        let mut mixed = Vec::with_capacity(g.cells.len());
        let (mut before, mut change) = (0.0, 0.0);
        for ((c, x), w) in g.cells.iter().zip(&g.alpha).zip(&g.weight) {
            let c = *c as usize;
            let new = (w * x + (1.0 - w) * a[c]).clamp(0.0, 1.0);
            before += self.volume[c] * a[c];
            change += self.volume[c] * (new - a[c]);
            mixed.push(new);
            set[c] = true;
        }
        // the liquid of the start and of the boundaries, less what is
        // outside of the zone, is what the zone has: the cells of the
        // surface take up the difference, each by its α (1 − α)
        let want = self.totals.volume_start - self.totals.volume_out;
        let missing = want - (self.phase_volume(dev, a) + change);
        let room = |s: f64, x: f64| (x + 4.0 * s * x * (1.0 - x)).clamp(0.0, 1.0);
        let volume = |s: f64| {
            (g.cells.iter().zip(&mixed))
                .map(|(c, x)| self.volume[*c as usize] * room(s, *x))
                .sum::<f64>()
        };
        let (mut lo, mut hi) = (-0.25, 0.25);
        for _ in 0..40 {
            let s = 0.5 * (lo + hi);
            if volume(s) < before + change + missing {
                lo = s;
            } else {
                hi = s;
            }
        }
        let shift = 0.5 * (lo + hi);
        let mut change = 0.0;
        for (c, x) in g.cells.iter().zip(&mixed) {
            let c = *c as usize;
            let new = room(shift, *x);
            change += self.volume[c] * (new - a[c]);
            a[c] = new;
        }
        self.totals.volume_given += change;
        let ni = self.neighbour.len();
        for (f, af) in af.iter_mut().enumerate() {
            let p = self.owner[f] as usize;
            if !set.get(p).is_some_and(|s| *s) {
                continue;
            }
            if f >= ni {
                *af = a[p];
                continue;
            }
            let n = self.neighbour[f] as usize;
            if set.get(n).is_some_and(|s| *s) {
                // the lighter side: what comes into a cell of gas then has the
                // density of gas, and the density that `balance_given` finds
                // stays positive up to a Courant number of 1
                *af = a[p].min(a[n]);
            }
        }
    }

    /// The density of level n in the cells of the particles: the one that
    /// the mass fluxes of the step balance, so that the time term of the
    /// momentum is ρ Du/Dt and the given change of α pushes nothing.
    fn balance_given(&mut self, g: &Given, flux: &[f64], dt: f64) {
        let mut net = vec![0.0; self.volume.len()];
        let ni = self.neighbour.len();
        for (f, q) in flux.iter().enumerate() {
            let m = q * self.rho_face[f];
            if let Some(x) = net.get_mut(self.owner[f] as usize) {
                *x += m;
            }
            if f < ni
                && let Some(x) = net.get_mut(self.neighbour[f] as usize)
            {
                *x -= m;
            }
        }
        if let Some(old) = &mut self.old {
            for c in &g.cells {
                let c = *c as usize;
                old[0][c] = self.rho_cell[c] + dt / self.volume[c] * net[c];
            }
            let stored = (self.volume.iter().zip(&self.rho_cell).zip(&old[0]))
                .map(|((v, now), old)| v * (now - old) / dt);
            self.mass_rate = Some(stored.sum());
        }
    }

    /// Starts a step: the density of now becomes level n (level n − 1 the
    /// one before); keeps what [`Vof::step_back`] restores.
    pub fn start_step(&mut self) {
        let prev = self.old.take();
        self.saved = Some(Saved {
            old: prev.clone(),
            rho_cell: self.rho_cell.clone(),
            rho_face: self.rho_face.clone(),
            alpha: self.alpha_host.clone(),
            alpha_face: self.alpha_face.clone(),
            totals: self.totals.clone(),
            pc: self.pc.clone(),
            melt: self.melt.clone(),
            vent: self.vent.clone(),
            pour: self.pour.clone(),
            squeeze: (self.squeeze.as_ref())
                .map(|q| [&q.seen, &q.p_seen, &q.rate, &q.inflow].map(Vec::clone)),
        });
        let n1 = match prev {
            Some([n, _]) => n,
            None => self.rho_cell.clone(),
        };
        self.old = Some([self.rho_cell.clone(), n1]);
    }

    /// ν = μ/ρ and ρ of the mixture per own cell and boundary face (the
    /// turbulence model) of a mesh with `ni` interior faces.
    pub(crate) fn fluid_cells(&self, ni: usize) -> crate::turbulence::FluidCells {
        let nc = self.volume.len();
        let nu = |a: &[f64], rho: &[f64]| -> Vec<f64> {
            let [m1, m2] = self.mu;
            a.iter()
                .zip(rho)
                .map(|(&a, r)| (a * m1 + (1.0 - a) * m2) / r)
                .collect()
        };
        let rho_b = self.rho_face[ni..].to_vec();
        crate::turbulence::FluidCells {
            nu: nu(&self.alpha_host[..nc], &self.rho_cell),
            rho: self.rho_cell[..nc].to_vec(),
            boundary: [nu(&self.alpha_face[ni..], &rho_b), rho_b],
        }
    }

    /// Gives the turbulence model `t` the mixture of the present α (`mu`
    /// its viscosity per face) and the damping at the interface.
    pub(crate) fn turbulence_mixture(
        &self,
        dev: &mut dyn FlowDevice,
        disc: &foehncraft_fv::disc::Discretisation,
        t: &mut crate::turbulence::Turbulence,
        mu: &[f64],
    ) -> Result<()> {
        if let Some(s) = self.interface_damping(dev, disc)? {
            t.set_interface_source(dev, &s)?;
        }
        t.set_mixture(dev, self.fluid_cells(disc.n_interior), mu)
    }

    /// The damping of the turbulence at the interface (Egorov et al. 2004,
    /// EVOL-ECORA-D07): the source of ω that makes the interface act as a
    /// moving wall for the turbulence of both phases,
    /// Σ_i 2 α_i |∇α_i| Δn β ρ_i (B 6 μ_i/(β ρ_i Δn²))², per unit mass of the
    /// mixture (1/s²), with Δn the length of the cell along the normal of
    /// the interface. `None` with `interface_damping = 0`.
    pub(crate) fn interface_damping(
        &self,
        dev: &mut dyn FlowDevice,
        disc: &foehncraft_fv::disc::Discretisation,
    ) -> Result<Option<Vec<f64>>> {
        let b = self.section.damping();
        if b == 0.0 {
            return Ok(None);
        }
        dev.vof(
            VofOp::Gradient,
            &VofBufs {
                alpha: Some(self.alpha),
                out: Some(self.gnorm),
                out3: Some(self.grad),
                ..Default::default()
            },
        )?;
        let g = [
            dev.download(self.grad.x)?,
            dev.download(self.grad.y)?,
            dev.download(self.grad.z)?,
        ];
        let nc = self.volume.len();
        Ok(Some(
            (0..nc)
                .map(|c| {
                    let g = [g[0][c], g[1][c], g[2][c]];
                    let m = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
                    if m < self.delta {
                        return 0.0;
                    }
                    let dn = normal_length(disc, c, g.map(|x| x / m), self.volume[c]);
                    let a = self.alpha_host[c];
                    let sum: f64 = [a, 1.0 - a]
                        .iter()
                        .zip(self.rho.iter().zip(&self.mu))
                        .map(|(a, (rho, mu))| {
                            let w = b * 6.0 * mu / (BETA_DAMPING * rho * dn * dn);
                            2.0 * a * m * dn * BETA_DAMPING * rho * w * w
                        })
                        .sum();
                    sum / self.rho_cell[c]
                })
                .collect(),
        ))
    }

    /// The old density levels of the time term (n, n − 1).
    pub fn old_levels(&self) -> Option<&[Vec<f64>; 2]> {
        self.old.as_ref()
    }

    /// Takes the last step back (a rejected step): α, the densities and
    /// the levels as before [`Vof::start_step`].
    pub fn step_back(&mut self, dev: &mut dyn FlowDevice) -> Result<()> {
        if let Some(sv) = self.saved.take() {
            self.old = sv.old;
            self.rho_cell = sv.rho_cell;
            self.rho_face = sv.rho_face;
            self.alpha_host = sv.alpha;
            self.alpha_face = sv.alpha_face;
            self.inside.1 = true;
            self.totals = sv.totals;
            self.pc = sv.pc;
            self.melt = sv.melt;
            self.vent = sv.vent;
            self.pour = sv.pour;
            self.rates_newer = false;
            if let (Some(q), Some([seen, p_seen, rate, inflow])) = (&mut self.squeeze, sv.squeeze) {
                // (before the first step there is nothing to go back to)
                if let Some(b) = q.bufs.filter(|_| !seen.is_empty()) {
                    dev.upload(b[1], &seen)?;
                    (q.seen, q.p_seen, q.rate, q.inflow) = (seen, p_seen, rate, inflow);
                }
            }
            dev.copy(self.alpha_start, self.alpha)?;
            dev.upload(self.alpha_f_mean, &self.alpha_face)?;
            if let Some(s) = &self.subgrid {
                s.step_back(dev)?;
            }
            // the volume fluxes of the start of the step (ṁ/ρ_f of the
            // restored densities follow in `upload_faces`)
        }
        Ok(())
    }

    /// The densities of the reconstruction of the pressure force per face.
    ///
    /// The force per volume of a cell P is ρ_P times the mean over its faces
    /// of (∇p)_f/ρ: with ρ_f a heavy cell beside a light face gets the
    /// acceleration of the light fluid, right where nothing but the density
    /// resists. The two cells of a face together then take
    /// (ρ_P + ρ_N)/(2ρ) of its pressure difference. That is 1 only for the
    /// mean of the two densities, and the whole viscous stress
    /// (`full_stress`) balances the pressure across the surface of a thick
    /// liquid as a force: with ρ_f its pressure comes out several times too
    /// small, and a thread stretches too easily.
    ///
    /// A cell that a nozzle holds resists by the force of the nozzle; beside
    /// the air in the wall of the tube its velocity would be corrected some
    /// hundred times too far. There the face takes the larger density.
    fn drive(&self, dev: &dyn FlowDevice, sides: &[Vec<u32>; 2]) -> Vec<f64> {
        let (rho, cell) = (&self.rho_face, &self.rho_cell);
        let [owner, neighbour] = sides;
        let mean = self.section.full_stress;
        hostloop::map_light(dev, rho.len(), |f| {
            let o = owner[f] as usize;
            let n = neighbour.get(f).map(|n| *n as usize);
            let at = n.unwrap_or(o);
            let held = |p: &crate::pour_nozzles::Pour| p.holds(o) || p.holds(at);
            if self.pour.as_ref().is_some_and(held) {
                rho[f].max(cell[o]).max(cell[at])
            } else if mean && n.is_some() {
                0.5 * (cell[o] + cell[at])
            } else {
                rho[f]
            }
        })
    }

    /// 1/ρ_f and ρ_f of the last mix (the density of the device, set before)
    /// for the advection, and rescales the mass flux to
    /// the new face densities: ṁ_f = ρ_f F_f with the volume flux of the
    /// advection.
    pub fn upload_faces(&mut self, dev: &mut dyn FlowDevice, mass_flux: Option<Buf>) -> Result<()> {
        let rho = &self.rho_face;
        let inv = hostloop::map_light(dev, rho.len(), |f| 1.0 / rho[f]);
        dev.upload(self.inv_rho_f, &inv)?;
        dev.copy(dev.material_bufs().rho_face, self.rho_f)?;
        if let Some(s) = &self.sides {
            dev.upload(self.drive_f, &self.drive(dev, s))?;
        }
        if let Some(m) = mass_flux {
            dev.quotient(m, 1.0, self.flux, self.inv_rho_f)?;
        }
        Ok(())
    }

    /// The surface-tension offsets σ κ_f (α_N − α_P) per face from the
    /// current α (zero for σ = 0), with the subgrid part of a large-eddy
    /// simulation, into [`Vof::tension_offset`]; the damping of its
    /// subgrid viscosity at the interface.
    pub fn refresh_tension(&mut self, dev: &mut dyn FlowDevice) -> Result<()> {
        let sigma = self.section.sigma();
        let damps = self.subgrid.as_ref().is_some_and(|s| s.damps());
        if sigma == 0.0 && !damps {
            return Ok(());
        }
        let smooth = self.smoothed(dev)?;
        if let Some(s) = &self.subgrid {
            s.update_damping(dev, self.alpha, smooth, self.gnorm)?;
        }
        if sigma == 0.0 {
            return Ok(());
        }
        // the interface under the contact angle in the cells at the walls
        let mut grad = self.grad;
        if let Some((cos, turned)) = self.contact {
            dev.vof(
                VofOp::Contact,
                &VofBufs {
                    grad: Some(self.grad),
                    alpha_b: Some(cos),
                    out3: Some(turned),
                    ..Default::default()
                },
            )?;
            grad = turned;
        }
        dev.vof(
            VofOp::Curvature,
            &VofBufs {
                grad: Some(grad),
                alpha_b: self.contact.map(|x| x.0),
                s: self.delta,
                out: Some(self.kappa),
                ..Default::default()
            },
        )?;
        dev.vof(
            VofOp::Tension,
            &VofBufs {
                alpha: Some(self.alpha),
                kappa: Some(self.kappa),
                gnorm: Some(self.gnorm),
                s: sigma,
                out: Some(self.tension),
                ..Default::default()
            },
        )?;
        let total = match &self.subgrid {
            Some(s) => s.add_tension(
                dev,
                sigma,
                (self.grad, self.gnorm),
                self.kappa,
                self.tension,
            )?,
            None => self.tension,
        };
        self.tension_offset = dev.download(total)?;
        Ok(())
    }

    /// The cells per diameter of a drop of the local curvature, 4/(|κ| Δ),
    /// in the cells of the interface (0 elsewhere), Δ per cell in `delta`;
    /// empty without a surface tension. Below about 4 the curvature is not
    /// resolved.
    pub(crate) fn cells_per_diameter(
        &self,
        dev: &mut dyn FlowDevice,
        delta: &[f64],
    ) -> Result<Vec<f64>> {
        if self.section.sigma() == 0.0 {
            return Ok(Vec::new());
        }
        let k = dev.download(self.kappa)?;
        Ok((self.alpha_host.iter().zip(&k))
            .zip(delta)
            .map(|((&a, k), d)| {
                if a > 1e-3 && a < 1.0 - 1e-3 {
                    (4.0 / (k.abs() * d).max(1e-300)).min(1e6)
                } else {
                    0.0
                }
            })
            .collect())
    }

    /// The curvature per cell of the last [`Vof::refresh_tension`].
    pub fn curvature(&self, dev: &mut dyn FlowDevice) -> Result<Vec<f64>> {
        dev.download(self.kappa)
    }
}

impl Vof {
    /// The face values of the conductivities `kc` per cell in series: the
    /// weight of the owner is the share of the neighbour's distance.
    fn series_faces(&self, kc: &[f64]) -> Vec<f64> {
        let ni = self.neighbour.len();
        (0..self.owner.len())
            .map(|f| {
                let o = self.owner[f] as usize;
                if f < ni {
                    let n = self.neighbour[f] as usize;
                    let w = self.weight[f];
                    1.0 / ((1.0 - w) / kc[o] + w / kc[n])
                } else {
                    kc[o]
                }
            })
            .collect()
    }

    /// ρ Γ per face of the passive scalar `name`, whose diffusivity depends
    /// on the phase (`[vof.scalar_diffusivity]`): those of the cells in
    /// series, so that nothing passes into a phase of diffusivity 0.
    /// `None` for a scalar with one diffusivity.
    pub(crate) fn scalar_conductivity(&self, name: &str) -> Option<Vec<f64>> {
        let [g1, g2] = *self.section.scalar_diffusivity.get(name)?;
        let [k1, k2] = [g1 * self.rho[0], g2 * self.rho[1]];
        let kc: Vec<f64> = self
            .alpha_host
            .iter()
            .map(|&a| match (a <= 0.0, a >= 1.0) {
                (true, _) => k2,
                (_, true) => k1,
                _ => 1.0 / (a / k1 + (1.0 - a) / k2),
            })
            .collect();
        Some(self.series_faces(&kc))
    }

    /// The thermal mixture of the last mix (MP2), with `[energy]`: ρ per
    /// cell and the mixture of the energy rows: c_p per cell
    /// ((ρ c_p)/ρ) and per face (of the advected face α, so that ṁ_f c_p,f
    /// = F_f (ρ c_p)_f), λ per face (the harmonic mean of the cells' series
    /// conductivities) and μ per face.
    pub fn thermal_mixture(&self) -> Option<(Vec<f64>, crate::scalar::MixtureProps)> {
        let (cp, k) = self.thermal?;
        let [r1, r2] = self.rho;
        let rc = |a: f64| a * r1 * cp[0] + (1.0 - a) * r2 * cp[1];
        let cp_cell: Vec<f64> = self
            .alpha_host
            .iter()
            .zip(&self.rho_cell)
            .map(|(&a, r)| rc(a) / r)
            .collect();
        let cp_face: Vec<f64> = self
            .alpha_face
            .iter()
            .zip(&self.rho_face)
            .map(|(&a, r)| rc(a) / r)
            .collect();
        let kc: Vec<f64> = self
            .alpha_host
            .iter()
            .map(|&a| 1.0 / (a / k[0] + (1.0 - a) / k[1]))
            .collect();
        let k_face = self.series_faces(&kc);
        let [m1, m2] = self.mu;
        let mu_face = (self.alpha_face.iter())
            .map(|&a| a * m1 + (1.0 - a) * m2)
            .collect();
        Some((
            self.rho_cell.clone(),
            crate::scalar::MixtureProps {
                cp_cell,
                cp_face,
                k_face,
                mu_face,
            },
        ))
    }

    /// True where the energy equation moves with the fluxes that moved α and
    /// stores the ρ c_p of level n, so that a step keeps the heat of the two
    /// fluids: every case without a phase that boils or freezes below a free
    /// surface (the rows of those hold the cells of the surface at the
    /// temperature of the change).
    pub fn keeps_heat(&self) -> bool {
        self.thermal.is_some() && self.pc.is_none() && self.melt.is_none()
    }

    /// ρ c_p per own cell at level n, before the present step moved α.
    pub(crate) fn capacity_before(&self) -> Option<Vec<f64>> {
        let (cp, _) = self.thermal?;
        let [r1, r2] = self.rho;
        let a = &self.saved.as_ref()?.alpha;
        Some(
            (a.iter().take(self.volume.len()))
                .map(|&a| a * r1 * cp[0] + (1.0 - a) * r2 * cp[1])
                .collect(),
        )
    }

    /// ρ c_p per cell of the last mix (MP2).
    fn capacity(&self) -> Option<Vec<f64>> {
        let (cp, _) = self.thermal?;
        let [r1, r2] = self.rho;
        Some(
            self.alpha_host
                .iter()
                .map(|&a| a * r1 * cp[0] + (1.0 - a) * r2 * cp[1])
                .collect(),
        )
    }

    /// The liquid fraction per cell of the last mix.
    fn liquid_fraction(&self, liquid: usize) -> Vec<f64> {
        self.alpha_host
            .iter()
            .map(|&a| if liquid == 0 { a } else { 1.0 - a })
            .collect()
    }

    /// The start of a step `dt` with the phase change (MP2), before the
    /// advance: the heat G (T − T_sat) the interface cells gave up in the
    /// last step at the temperature `t` (per cell) becomes the mass rate
    /// ṁ = G (T − T_sat)/h_lv, limited to the liquid (evaporation) or
    /// vapour (condensation) the cell holds over `dt`; the heat the limit
    /// leaves is carried into this step. Returns the rates (kg/s per cell)
    /// of this step's continuity rows.
    pub fn phase_convert(&mut self, t: &[f64], dt: f64) -> Option<Vec<f64>> {
        let liquid = self.pc.as_ref()?.liquid;
        let al = self.liquid_fraction(liquid);
        let (rl, rv) = (self.rho[liquid], self.rho[1 - liquid]);
        let pc = self.pc.as_mut()?;
        let nc = self.volume.len();
        let mut next = vec![0.0; nc];
        let mut carry = vec![0.0; nc];
        let scale = if pc.dt > 0.0 { pc.dt / dt } else { 1.0 };
        for &(c, g) in &pc.rows {
            let c = c as usize;
            let heat = g * (t[c] - pc.t_sat);
            let m = heat / pc.h_lv;
            let v = self.volume[c];
            let hi = al[c] * rl * v / dt;
            let lo = -(1.0 - al[c]) * rv * v / dt;
            let ml = m.clamp(lo, hi);
            next[c] = ml;
            // the heat of the last step over this one's duration
            carry[c] = (heat - ml * pc.h_lv) * scale;
        }
        pc.carry = carry;
        Some(next)
    }

    /// After the advance of a step `dt` (MP2): the rates `next` become those
    /// of the continuity rows, and the interface cells of the new α at the
    /// temperature `t` (per cell) take G = `relaxation` ρ c_p V/Δt.
    pub fn phase_rows(
        &mut self,
        dev: &mut dyn FlowDevice,
        t: &[f64],
        next: Vec<f64>,
        dt: f64,
    ) -> Result<()> {
        let Some(liquid) = self.pc.as_ref().map(|p| p.liquid) else {
            return Ok(());
        };
        let al = self.liquid_fraction(liquid);
        let cap = self.capacity().unwrap_or_else(|| vec![0.0; al.len()]);
        // the own cells have rows; `al` and `t` hold the halo cells too
        let nc = self.volume.len();
        let mut halo = |x: &mut Vec<f64>| -> Result<()> {
            if self.comm.is_some() {
                dev.upload(self.work, &x[..nc])?;
                *x = dev.download_with_halo(self.work)?;
            }
            Ok(())
        };
        let vap = self
            .adjacent
            .spread(&next, &al, false, &self.comm, &mut halo)?;
        let liq = self
            .adjacent
            .spread(&next, &al, true, &self.comm, &mut halo)?;
        let Some(pc) = self.pc.as_mut() else {
            return Ok(());
        };
        const EPS: f64 = 1e-3;
        let mut on = vec![false; al.len()];
        for (c, &a) in al.iter().enumerate() {
            on[c] = a > EPS && a < 1.0 - EPS;
        }
        // a sharp face: the liquid side when it is above T_sat, the vapour
        // side below (the side that can change phase)
        for f in 0..self.neighbour.len() {
            let (o, n) = (self.owner[f] as usize, self.neighbour[f] as usize);
            let (lo, vn) = (al[o] >= 0.5, al[n] >= 0.5);
            if lo == vn {
                continue;
            }
            let (l, v) = if lo { (o, n) } else { (n, o) };
            if t[l] >= pc.t_sat {
                on[l] = true;
            }
            if t[v] < pc.t_sat {
                on[v] = true;
            }
        }
        pc.rows = (0..nc)
            .filter(|&c| on[c])
            .map(|c| (c as u32, pc.relax * cap[c] * self.volume[c] / dt))
            .collect();
        // carried heat of cells that are no interface cells any more
        for (c, q) in pc.carry.iter().enumerate() {
            if *q != 0.0 && !on[c] {
                pc.rows.push((c as u32, 0.0));
            }
        }
        pc.rows.sort_unstable_by_key(|r| r.0);
        pc.rows.dedup_by_key(|r| r.0);
        pc.vap = vap;
        pc.liq = liq;
        pc.used = next;
        pc.dt = dt;
        let count = on[..nc].iter().filter(|&&x| x).count() as f64;
        self.totals.interface_cells = sum_over(&self.comm, std::iter::once(count)) as usize;
        Ok(())
    }

    /// The energy rows of the phase change (MP2): per interface cell (cell,
    /// Q + G T_sat, G) in W and W/K, Q the carried heat.
    pub fn energy_rows(&self) -> Option<Vec<(u32, f64, f64)>> {
        let pc = self.pc.as_ref()?;
        Some(
            pc.rows
                .iter()
                .map(|&(c, g)| (c, pc.carry[c as usize] + g * pc.t_sat, g))
                .collect(),
        )
    }

    /// The source of the continuity rows of the volume (m³/s per cell, in
    /// the form V ∂ρ/∂t − S of the variable density): −(ṁ_v/ρ_v − ṁ_l/ρ_l)
    /// with the rates moved off the interface (`Adjacent::spread`).
    pub fn volume_source(&self) -> Option<Vec<f64>> {
        if self.melt.is_some() || self.vent.is_some() || self.pour.is_some() {
            let mut s = vec![0.0; self.volume.len()];
            if let Some(x) = &self.pour {
                for ((s, r), v) in s.iter_mut().zip(&x.flows.rate).zip(&self.volume) {
                    *s -= r * v;
                }
            }
            if let Some(x) = &self.melt {
                for ((s, r), v) in s.iter_mut().zip(&x.rate).zip(&self.volume) {
                    *s -= r * v;
                }
            }
            // (gas that leaves through a venting wall: volume taken away;
            // open walls have their term in the pressure rows,
            // `Flow::vent_rows`)
            if let Some(x) = self.vent.as_ref().filter(|x| !x.open) {
                for ((s, r), v) in s.iter_mut().zip(&x.rate).zip(&self.volume) {
                    *s += r * v;
                }
            }
            return Some(s);
        }
        let pc = self.pc.as_ref()?;
        let (rl, rv) = (self.rho[pc.liquid], self.rho[1 - pc.liquid]);
        Some(
            pc.vap
                .iter()
                .zip(&pc.liq)
                .map(|(v, l)| -(v / rv - l / rl))
                .collect(),
        )
    }

    /// The cells `cells` at the walls that vent ([`VentingSection`]);
    /// `pressure`: that behind the vents, as the pressure field.
    pub(crate) fn set_vent(&mut self, section: &VentingSection, cells: Vec<u32>, pressure: f64) {
        self.vent = Some(Vent {
            cells,
            gas: usize::from(self.rho[1] < self.rho[0]),
            pressure,
            scale: section.pressure_scale.unwrap_or(1000.0),
            steps: section.steps.unwrap_or(4.0),
            rate: vec![0.0; self.volume.len()],
            open: section.open,
            dt: 0.0,
            bufs: None,
        });
    }

    /// True with venting walls, or with a phase whose volume changes with
    /// the pressure.
    pub(crate) fn vents(&self) -> bool {
        self.vent.is_some() || self.squeeze.is_some() || self.foam.is_some()
    }

    /// After the advance of a step `dt`: the rate at which the gas of the
    /// cells at venting walls leaves in this step, from the pressure `p`
    /// of the cells (open walls: at each pressure solve,
    /// [`Vof::vent_rows`]).
    ///
    /// A phase with a `pvt` table: the specific volume of its cells at the
    /// start of the step, from the pressure `p` and the temperature that
    /// the last pressure solve saw (`t`, the temperature of now, in the
    /// first step).
    pub(crate) fn vent_rates(
        &mut self,
        dev: &mut dyn FlowDevice,
        p: Buf,
        t: Option<Buf>,
        dt: f64,
    ) -> Result<()> {
        let n = self.volume.len();
        if let Some(q) = &mut self.squeeze {
            q.dt = dt;
            if q.bufs.is_none() {
                let mut b = [p; 7];
                for b in &mut b {
                    *b = dev.alloc(n)?;
                }
                if q.seen.is_empty() {
                    match t.filter(|_| q.law.thermal()) {
                        Some(t) => dev.copy(t, b[1])?,
                        None => dev.fill(b[1], q.temperature)?,
                    }
                    q.seen = dev.download(b[1])?;
                } else {
                    // (a restart)
                    dev.upload(b[1], &q.seen)?;
                }
                q.bufs = Some(b);
            }
        }
        if let Some(x) = &mut self.vent {
            x.dt = dt;
            if x.open && x.bufs.is_none() {
                let mut on = vec![0.0; n];
                for &c in &x.cells {
                    on[c as usize] = 1.0;
                }
                let b = [dev.alloc(n)?, dev.alloc(n)?, dev.alloc(n)?];
                dev.upload(b[0], &on)?;
                x.bufs = Some(b);
            }
        }
        if self.vent.as_ref().is_some_and(|x| !x.open) {
            let p = dev.download(p)?;
            self.vent_rates_now(&p, dt);
        }
        if self.squeeze.is_some() {
            dev.plastics(&PlasticsOp::Volume {
                op: plastics::VOLUME_START,
                dt,
                alpha: self.alpha,
                p,
                t: None,
                rows: None,
                b: self.volume_bufs(),
            })?;
        }
        Ok(())
    }

    /// The state of the vents and of the phase with a `pvt` table on the
    /// device.
    fn volume_bufs(&self) -> MeltVolumeBufs {
        let mut b = MeltVolumeBufs::default();
        if let Some(x) = &self.vent {
            b.vent = x.bufs;
            b.gas = x.gas;
            b.vents = [x.pressure, x.scale, x.steps];
        }
        if let Some(q) = &self.squeeze {
            b.squeeze = q.bufs;
            b.law = q.law.kernel();
            b.phase = q.phase;
            b.operating = q.operating;
            b.floor = q.floor;
        }
        b
    }

    /// The time step of the rates (s).
    fn rates_dt(&self) -> f64 {
        let of_vent = self.vent.as_ref().map(|x| x.dt);
        (self.squeeze.as_ref().map(|q| q.dt))
            .or(of_vent)
            .unwrap_or(0.0)
    }

    /// True when the pressure rows need the temperature
    /// ([`Vof::vent_rows`]).
    pub(crate) fn squeeze_thermal(&self) -> bool {
        self.squeeze.as_ref().is_some_and(|q| q.law.thermal())
    }

    /// The rates of venting walls that are not open to the gas alone.
    fn vent_rates_now(&mut self, p: &[f64], dt: f64) {
        let Some(x) = &mut self.vent else {
            return;
        };
        x.rate.fill(0.0);
        for &c in &x.cells {
            let c = c as usize;
            let a = self.alpha_host[c].clamp(0.0, 1.0);
            let gas = if x.gas == 1 { 1.0 - a } else { a };
            // (some of the other phase has arrived, and gas is left)
            if !(1e-9..=0.99).contains(&gas) {
                continue;
            }
            let over = (p[c] - x.pressure) / x.scale;
            x.rate[c] = gas * over.clamp(0.0, 1.0) / (x.steps * dt);
        }
    }

    /// True with venting walls that are open to the gas
    /// ([`VentingSection::open`]).
    pub(crate) fn vent_open(&self) -> bool {
        self.vent.as_ref().is_some_and(|x| x.open && x.dt > 0.0)
            || self.squeeze.as_ref().is_some_and(|q| q.dt > 0.0)
            || self.foam.as_ref().is_some_and(|f| f.dt > 0.0)
    }

    /// Open venting walls, before a pressure solve, in its matrix `val` and
    /// right-hand side `rhs`: the rates from the pressure `p` of now, per
    /// venting cell the volume that leaves at this pressure (m³/s) and its
    /// change with the pressure (m³/(s Pa)). Below the full rate the rows
    /// hold the rate as a term of the pressure of this step (also below the
    /// pressure of the vents, where they would have no solution in a closed
    /// cavity: the rate that comes out may then be inward).
    ///
    /// A phase with a `pvt` table loses the share 1 − v(T, p)/v_old of its
    /// volume in the step, with the temperature `t` of now, and κ v/v_old
    /// more per pascal: the compressibility of the phase in the pressure
    /// rows ([`foehncraft_kernels::plastics::MeltVolume`]).
    pub(crate) fn vent_rows(
        &mut self,
        dev: &mut dyn FlowDevice,
        p: Buf,
        t: Option<Buf>,
        rows: (Buf, Buf),
    ) -> Result<()> {
        self.rates_newer = true;
        dev.plastics(&PlasticsOp::Volume {
            op: plastics::VOLUME_ROWS,
            dt: self.rates_dt(),
            alpha: self.alpha,
            p,
            t: t.filter(|_| self.squeeze_thermal()),
            rows: Some(rows),
            b: self.volume_bufs(),
        })?;
        match &self.foam {
            Some(f) => f.rows(dev, self.alpha, p, rows),
            None => Ok(()),
        }
    }

    /// Open venting walls, after a pressure solve: the rates with the
    /// pressure correction `pc`, as the corrected fluxes hold them.
    pub(crate) fn vent_correct(&mut self, dev: &mut dyn FlowDevice, pc: Buf) -> Result<()> {
        dev.plastics(&PlasticsOp::Volume {
            op: plastics::VOLUME_CORRECT,
            dt: self.rates_dt(),
            alpha: self.alpha,
            p: pc,
            t: None,
            rows: None,
            b: self.volume_bufs(),
        })?;
        match &self.foam {
            Some(f) => f.correct(dev, self.alpha, pc),
            None => Ok(()),
        }
    }

    /// The host copies of the rates at the end of a time step, which the
    /// next advance, the accounts and the output read. Returns whether the
    /// device had newer ones.
    pub(crate) fn sync_rates(&mut self, dev: &mut dyn FlowDevice) -> Result<bool> {
        if !std::mem::take(&mut self.rates_newer) {
            return Ok(false);
        }
        if let Some(x) = &mut self.vent
            && let Some([_, rate, _]) = x.bufs
        {
            x.rate = dev.download(rate)?;
        }
        if let Some(q) = &mut self.squeeze
            && let Some([_, seen, p_seen, rate, _, inflow, _]) = q.bufs
        {
            if q.law.thermal() {
                q.seen = dev.download(seen)?;
            }
            q.p_seen = dev.download(p_seen)?;
            q.rate = dev.download(rate)?;
            q.inflow = dev.download(inflow)?;
        }
        if let Some(f) = &mut self.foam {
            f.sync(dev, &self.alpha_host)?;
        }
        Ok(true)
    }

    /// The volume that leaves through open venting walls and that a phase
    /// with a `pvt` table loses, at the rates of the last pressure solve
    /// (m³/s), for the volume account of the run.
    pub(crate) fn vented(&self) -> f64 {
        let squeezed = self.squeeze.as_ref().map_or(0.0, |q| {
            sum_over(
                &self.comm,
                (q.rate.iter().zip(&q.inflow))
                    .zip(&self.volume)
                    .map(|((r, i), v)| (r - i) * v),
            )
        });
        let grown = self.foam.as_ref().map_or(0.0, |f| {
            sum_over(
                &self.comm,
                f.gained.iter().zip(&self.volume).map(|(g, v)| g * v),
            )
        });
        squeezed - grown
            + (self.vent.as_ref().filter(|x| x.open)).map_or(0.0, |x| {
                sum_over(
                    &self.comm,
                    x.cells
                        .iter()
                        .map(|&c| x.rate[c as usize] * self.volume[c as usize]),
                )
            })
    }

    /// After the advance of a step `dt`: the volume `made` by the solid of
    /// the last step (over the cell volume; step 41, C3) enters the
    /// continuity rows of this one.
    pub(crate) fn melt_expands(&mut self, made: &[f64], dt: f64) {
        if let Some(x) = &mut self.melt {
            for ((o, r), m) in x.owed.iter_mut().zip(&mut x.rate).zip(made) {
                *o += m;
                *r = *o / dt;
            }
        }
    }

    /// The melting phase for the energy equation (step 41, C3).
    pub(crate) fn melting_state(&self) -> Option<crate::melting::Free> {
        let x = self.melt.as_ref()?;
        let (cp, k) = self.thermal?;
        let gas = 1 - x.phase;
        Some(crate::melting::Free {
            alpha: self.liquid_fraction(x.phase),
            before: self.saved.as_ref().map_or_else(
                || self.liquid_fraction(x.phase),
                |s| {
                    let of = |&a: &f64| if x.phase == 0 { a } else { 1.0 - a };
                    s.alpha.iter().map(of).collect()
                },
            ),
            rho: [self.rho[x.phase], x.rho_solid],
            gas_capacity: self.rho[gas] * cp[gas],
            gas_k: k[gas],
        })
    }

    /// Starts the account of the fill time for the phase `phase`: the
    /// cells it holds now count as filled at the time zero.
    pub(crate) fn start_fill(&mut self, phase: usize) {
        if self.fill.is_none() {
            let at = self
                .alpha_host
                .iter()
                .map(|&a| {
                    let a = if phase == 0 { a } else { 1.0 - a };
                    if a >= 0.5 { 0.0 } else { -1.0 }
                })
                .collect();
            self.fill = Some(Fill {
                phase,
                at,
                before: self.alpha_host.clone(),
            });
        }
    }

    /// Notes the cells that the filling phase has reached by the time
    /// `time`, the end of an accepted step of the length `dt`. The time
    /// of a cell lies within the step, where its fraction passed one half
    /// on the straight line between the two ends of the step: the front
    /// normals of the weld lines ([`crate::derived`]) need fill times
    /// that are finer than the time step.
    pub fn record_fill(&mut self, time: f64, dt: f64) {
        let Some(f) = self.fill.as_mut() else {
            return;
        };
        let of = |a: f64| if f.phase == 0 { a } else { 1.0 - a };
        for ((t, b), a) in f.at.iter_mut().zip(&mut f.before).zip(&self.alpha_host) {
            let (was, now) = (of(*b), of(*a));
            if *t < 0.0 && now >= 0.5 {
                let late = if now > was {
                    ((now - 0.5) / (now - was)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                *t = (time - late * dt).max(0.0);
            }
            *b = *a;
        }
    }

    /// The fill time per cell of a filling (s; −1 where the filling phase
    /// has not come), for the field output.
    pub fn fill_time(&self) -> Option<&[f64]> {
        self.fill.as_ref().map(|f| f.at.as_slice())
    }

    /// A phase has a viscosity law (step 41, P2).
    pub fn thick(&self) -> bool {
        self.thick
    }

    /// Bounds the mobility D^C_P = V/(a_P + Σ a_N) of the SIMPLEC-type
    /// corrector of a time step by Δt/(a₀ ρ_P) with the density of the new
    /// time. The row sum of a cell is its time term less the mass it
    /// gains, ρ_P V/Δt + Σ ṁ_f = ρ_Pⁿ V/Δt: in a cell that the melt has
    /// just entered that is the density of the air that was there, and the
    /// correction of the cell's velocity, which the reconstruction of the
    /// pressure force scales with the new density, comes out too large by
    /// the ratio of the two (a hundredfold at a melt front).
    pub fn bound_mobility(
        &self,
        dev: &mut dyn FlowDevice,
        dc: Buf,
        a0: f64,
        dt: f64,
    ) -> Result<()> {
        dev.plastics(&PlasticsOp::Mobility {
            op: plastics::MOBILITY_BOUND,
            step: (a0, dt),
            x: [Some(self.rho_c), None, None],
            d: dc,
        })
    }

    /// The specific volume of the phase with a `pvt` table in the cell `c`
    /// as the last pressure solve left it (m³/kg), and its volume
    /// fraction.
    fn squeezed(&self, q: &Squeeze, c: usize) -> (f64, f64) {
        let a = self.alpha_host[c].clamp(0.0, 1.0);
        let a = if q.phase == 0 { a } else { 1.0 - a };
        let v = match q.seen.get(c) {
            Some(&t) => q.law.volume(t, q.operating + q.p_seen[c]),
            None => q.law.volume(q.temperature, q.operating),
        };
        (v, a)
    }

    /// The mass of the phase with a `pvt` table (kg): Σ α V/v(T, p), in a
    /// cavity that is as wide as the pressure opens it.
    pub fn pvt_mass(&self) -> Option<f64> {
        let q = self.squeeze.as_ref()?;
        Some(sum_over(
            &self.comm,
            (0..self.volume.len()).map(|c| {
                let (v, a) = self.squeezed(q, c);
                let p = q.p_seen.get(c).copied().unwrap_or(0.0);
                let wide = 1.0 + q.law.widening(q.operating + p);
                a * self.volume[c] * wide / v
            }),
        ))
    }

    /// The share of its volume per second that cell `c` lost in the last
    /// pressure solve because its phase with a `pvt` table shrank or gave
    /// way to the pressure (1/s; 0 without such a phase).
    pub(crate) fn shrink_rate(&self, c: usize) -> f64 {
        (self.squeeze.as_ref())
            .and_then(|q| q.rate.get(c))
            .copied()
            .unwrap_or(0.0)
    }

    /// The fields of `derived = ["packing"]` per cell: the density of the
    /// phase with a `pvt` table (kg/m³) and the shrinkage that is still
    /// to come (-), 0 where the cell holds less than half of the phase.
    pub fn packing_fields(&self) -> Option<(Vec<f64>, Vec<f64>)> {
        let q = self.squeeze.as_ref()?;
        let n = self.volume.len();
        let (mut density, mut shrinkage) = (vec![0.0; n], vec![0.0; n]);
        for c in 0..n {
            let (v, a) = self.squeezed(q, c);
            if a >= 0.5 {
                density[c] = 1.0 / v;
                shrinkage[c] = match q.seen.get(c) {
                    Some(&t) => q.law.shrinkage(t, q.operating + q.p_seen[c]),
                    None => q.law.shrinkage(q.temperature, q.operating),
                };
            }
        }
        Some((density, shrinkage))
    }

    /// True when a phase has a `pvt` table (step 41, P3) or foams (P8).
    pub fn squeezes(&self) -> bool {
        self.squeeze.is_some() || self.foam.is_some()
    }

    /// The mobility of the corrector inside a thick melt as the answer of
    /// the momentum rows to a pressure gradient that is the same in all
    /// cells, D = A⁻¹ V, in place of the row-sum form V/(a_P + Σ a_N)
    /// (step 41, P3). The row sum is that answer far from walls: Δt/ρ, a
    /// plug that slides. Between the walls of a cavity a melt answers a
    /// pressure gradient with its viscosity, ten thousand times less, and
    /// a correction with the row sum is taken back by the next momentum
    /// solve: the pressure of a full cavity took a thousand time steps to
    /// level out. With D = A⁻¹ V the pressure rows are those of the flow
    /// between the walls (Σ D over a gap is h³/(12 η) for a constant
    /// viscosity, the conductance of the Hele-Shaw flow), also with a
    /// frozen layer, and with the compressibility of the melt they carry
    /// the pressure into the cavity at the right speed.
    ///
    /// `val` holds the momentum rows with the diagonal `diag` of the
    /// components (the smallest of the three counts: the flow along a
    /// plane of symmetry). The melt takes it and the gas keeps the row
    /// sum; a cell of both takes 1/D = α/D_melt + (1 − α)/D_gas. (Such a
    /// cell, thin and at a wall, is light and yet held by the friction of
    /// its neighbours. With the row sum Δt/ρ its velocity ran far ahead of
    /// the melt, and that came back as friction heat.
    /// With D = A⁻¹ V in the gas as well a filling channel runs away.)
    /// A melt that can be compressed (`pvt`, foam) takes it only in the
    /// cells with `FRONT_MARGIN` cells of melt around them. Returns the
    /// iterations of the solve.
    pub fn wall_mobility(
        &mut self,
        dev: &mut dyn FlowDevice,
        val: Buf,
        diag: Option<[Buf; 3]>,
        friction: Option<Buf>,
        dc: Buf,
        max: usize,
    ) -> Result<usize> {
        let nc = self.volume.len();
        let (vol, x, least) = match self.mobility {
            Some(b) => b,
            None => {
                let b = (dev.alloc(nc)?, dev.alloc(nc)?, dev.alloc(nc)?);
                dev.upload(b.0, &self.volume)?;
                dev.copy(dc, b.1)?;
                self.mobility = Some(b);
                b
            }
        };
        if let Some([a, b, c]) = diag {
            dev.plastics(&PlasticsOp::Mobility {
                op: plastics::MOBILITY_LEAST,
                step: (0.0, 0.0),
                x: [Some(a), Some(b), Some(c)],
                d: least,
            })?;
            // at a wall where the melt slips the least is the component across
            // the wall, which has none of the friction: the flow along the
            // wall would seem free
            if let Some(f) = friction {
                dev.lincomb(least, 1.0, least, 1.0, f)?;
            }
            dev.set_diagonal(val, least)?;
        }
        let (it, _) = dev.solve(
            val,
            vol,
            x,
            foehncraft_fv::solver::Preconditioner::Jacobi,
            false,
            1e-6,
            max,
        )?;
        let share = self.share_of_the_melt(dev)?;
        dev.plastics(&PlasticsOp::Mobility {
            op: plastics::MOBILITY_WALL,
            step: (0.0, 0.0),
            x: [Some(x), Some(share), None],
            d: dc,
        })?;
        Ok(it)
    }

    /// The share of a cell that takes the mobility of the melt
    /// ([`Self::wall_mobility`]), for the α of the last mix (device): the
    /// melt in it; with a melt that can be compressed 1 in the cells with
    /// [`FRONT_MARGIN`] cells of melt around them and 0 elsewhere.
    fn share_of_the_melt(&mut self, dev: &mut dyn FlowDevice) -> Result<Buf> {
        let nc = self.volume.len();
        let b = match self.inside {
            (Some(b), false) => return Ok(b),
            (Some(b), true) => b,
            (None, _) => dev.alloc(nc)?,
        };
        let melt = |a: f64| if self.thick_phase == 0 { a } else { 1.0 - a };
        let mut on: Vec<f64> = (self.alpha_host.iter())
            .map(|&a| melt(a).clamp(0.0, 1.0))
            .collect();
        if self.squeezes() {
            let mut inside: Vec<bool> = on.iter().map(|&a| a > 0.999).collect();
            for _ in 0..FRONT_MARGIN {
                let was = inside.clone();
                for c in 0..nc {
                    if was[c]
                        && (self.adjacent.of(c).iter())
                            .any(|&o| (o as usize) < nc && !was[o as usize])
                    {
                        inside[c] = false;
                    }
                }
            }
            on = inside.iter().map(|&i| f64::from(u8::from(i))).collect();
        }
        dev.upload(b, &on)?;
        self.inside = (Some(b), false);
        Ok(b)
    }

    /// The cap of the pressure reconstruction ([`crate::device::VofOp::
    /// Reconstruct`]): 1 with a phase change (MP2), 0 without (MP1 rows
    /// unchanged).
    pub fn reconstruct_cap(&self) -> f64 {
        if self.pc.is_some() || self.melt.is_some() {
            1.0
        } else {
            0.0
        }
    }

    /// The phase-change rate per cell of the current step (kg/(m³ s),
    /// evaporation positive), for the field output.
    pub fn phase_rate_density(&self) -> Option<Vec<f64>> {
        let pc = self.pc.as_ref()?;
        Some(
            pc.used
                .iter()
                .zip(&self.volume)
                .map(|(m, v)| m / v)
                .collect(),
        )
    }
}

/// Cells of melt between a cell and the front, below which the corrector
/// keeps the row-sum mobility ([`Vof::wall_mobility`]). With none or one
/// the gate pressure of a filling at a given speed came out 5 % low (the
/// venting of the cells at the walls of the front follows their pressure);
/// with three it is that of the row sum.
const FRONT_MARGIN: usize = 3;

/// A phase whose specific volume follows the pressure and the temperature
/// (`[vof.phase.pvt]`; step 41, P3). The continuity rows are those of the
/// volume: a cell loses the share 1 − v/v_old of the volume of the phase
/// in a step, where v_old is the specific volume at the start of the step.
/// The loss enters the pressure rows with its slope by the pressure, the
/// compressibility ([`Vof::vent_rows`]), and leaves the fraction of the
/// phase in the next advance, so that a full cell stays full. Only the
/// change in the cell counts: what the melt carries with it from where it
/// came (u·∇v) does not.
#[derive(Debug)]
struct Squeeze {
    phase: usize,
    law: crate::pvt::Pvt,
    /// The absolute pressure of the pressure field's zero (Pa).
    operating: f64,
    /// The temperature of a run without `[energy]` (K).
    temperature: f64,
    dt: f64,
    /// The pressure below which a void opens (Pa, as the pressure field):
    /// the reference pressure of the law.
    floor: f64,
    /// Host copies of the end of the step ([`Vof::sync_rates`]): the
    /// temperature the last pressure solve saw (K; empty before the first
    /// step).
    seen: Vec<f64>,
    /// The pressure of the last pressure solve (Pa, as the pressure
    /// field).
    p_seen: Vec<f64>,
    /// Volume lost per cell volume and second.
    rate: Vec<f64>,
    /// Gas that takes the room of the shrinking melt there (voids), per
    /// cell volume and second.
    inflow: Vec<f64>,
    /// The state on the device ([`crate::device::MeltVolumeBufs`]):
    /// v at the start of the step, the temperature and the pressure seen,
    /// the rate and its change with the pressure (1/(Pa s)), the inflow
    /// and its change.
    bufs: Option<[Buf; 7]>,
}

/// The cells that share a face, per cell in the order of the faces (on ranks
/// the halo cells too).
#[derive(Debug, Default)]
pub struct Adjacent {
    ptr: Vec<usize>,
    nb: Vec<u32>,
}

impl Adjacent {
    /// The neighbours of the cells of `disc`, those of the own cells in the
    /// order of their faces (the same on ranks as on one rank). A periodic
    /// face is listed by its owner only: its partner face lists the other
    /// cell.
    pub fn new(disc: &foehncraft_fv::disc::Discretisation) -> Self {
        let (ni, nc) = (disc.n_interior, disc.n_cells);
        let mut ptr = vec![0];
        let mut nb = Vec::new();
        for c in 0..nc {
            let (lo, hi) = (disc.cell_ptr[c] as usize, disc.cell_ptr[c + 1] as usize);
            for &e in &disc.cell_faces[lo..hi] {
                let (f, across) = foehncraft_kernels::unpack_face(e);
                if f < ni {
                    nb.push(if across {
                        disc.owner[f]
                    } else {
                        disc.neighbour[f]
                    });
                }
            }
            ptr.push(nb.len());
        }
        // the halo cells: their own cells of this rank (who receives)
        let mut of = vec![Vec::new(); disc.n_halo];
        for f in 0..if disc.n_halo > 0 { ni } else { 0 } {
            let (o, k) = (disc.owner[f], disc.neighbour[f]);
            for (a, b) in [(o, k), (k, o)] {
                if a as usize >= nc && (b as usize) < nc {
                    of[a as usize - nc].push(b);
                }
            }
        }
        for v in of {
            nb.extend(v);
            ptr.push(nb.len());
        }
        Self { ptr, nb }
    }

    fn of(&self, c: usize) -> &[u32] {
        &self.nb[self.ptr[c]..self.ptr[c + 1]]
    }

    /// Moves the phase-change rates `m` (per own cell) off the interface
    /// into the pure cells of one phase beside it (MP2): the liquid
    /// (`liquid`, α_l > 0.99) or the vapour (α_l < 0.01), with the liquid
    /// fraction `al` per cell. A cell that holds a rate and is not pure
    /// passes it on to its face neighbours in proportion to their fraction
    /// of the phase, up to eight times; what finds no pure cell stays where
    /// it is. The sum is kept to round-off. With the volume sources in pure
    /// cells, the pressure rows see no source inside the jump of the density
    /// (a source in the interface cell of a water–steam interface drives a
    /// checkerboard of the velocity), and α stays at 0 and 1 there; the
    /// interface moves by the flux of the vapour into it. The shift is that
    /// of the smeared sources of Hardt & Wondra (2008, J. Comput. Phys. 227,
    /// 5871–5895), local here instead of normalised over the domain.
    ///
    /// Each cell gathers what its neighbours pass on, in the order of its
    /// faces, so that the ranks of `comm` get the bits of one rank; `halo`
    /// fills the halo cells of a cell array.
    fn spread(
        &self,
        m: &[f64],
        al: &[f64],
        liquid: bool,
        comm: &Option<SharedComm>,
        halo: &mut dyn FnMut(&mut Vec<f64>) -> Result<()>,
    ) -> Result<Vec<f64>> {
        let (nc, n) = (m.len(), al.len());
        let frac = |c: usize| if liquid { al[c] } else { 1.0 - al[c] };
        let any = |x: bool| match comm {
            Some(c) => c.max(f64::from(u8::from(x))) > 0.0,
            None => x,
        };
        let mut a = m.to_vec();
        // (the cells that hold a rate; the others are never looked at)
        let mut held: Vec<u32> = (0..nc as u32).filter(|&c| a[c as usize] != 0.0).collect();
        let mut seen = vec![false; n];
        for _ in 0..8 {
            // the rate a cell passes on per unit fraction of a neighbour
            let mut share = vec![0.0; n];
            let mut moved = false;
            for &c in &held {
                let c = c as usize;
                if frac(c) > 0.99 {
                    continue;
                }
                let w: f64 = self.of(c).iter().map(|&k| frac(k as usize)).sum();
                if w > 0.0 {
                    share[c] = a[c] / w;
                    moved |= share[c] != 0.0;
                }
            }
            if !any(moved) {
                break;
            }
            halo(&mut share)?;
            // the cells that hold a rate now: those that kept theirs and
            // the neighbours of those that passed it on
            let giving = held
                .iter()
                .map(|&c| c as usize)
                .chain(nc..n)
                .filter(|&c| share[c] != 0.0);
            let mut next: Vec<u32> = Vec::new();
            for c in giving {
                for &k in self.of(c) {
                    if (k as usize) < nc && !seen[k as usize] {
                        seen[k as usize] = true;
                        next.push(k);
                    }
                }
            }
            for &c in &held {
                if share[c as usize] == 0.0 && !seen[c as usize] {
                    seen[c as usize] = true;
                    next.push(c);
                }
            }
            let new: Vec<f64> = next
                .iter()
                .map(|&c| {
                    let c = c as usize;
                    let kept = if share[c] == 0.0 { a[c] } else { 0.0 };
                    self.of(c)
                        .iter()
                        .fold(kept, |s, &k| s + share[k as usize] * frac(c))
                })
                .collect();
            for &c in &held {
                a[c as usize] = 0.0;
            }
            for (&c, x) in next.iter().zip(new) {
                a[c as usize] = x;
                seen[c as usize] = false;
            }
            held = next;
        }
        Ok(a)
    }
}

/// The JSON part of a [`crate::restart::VofRestart`].
#[derive(Debug, Serialize, Deserialize)]
struct SavedState {
    phases: Vec<String>,
    cells: Vec<String>,
    faces: Vec<String>,
    totals: Totals,
    phase_change_dt: Option<f64>,
    /// The flow of every nozzle, what its wall gives back and what it has
    /// poured.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pour: Option<[Vec<f64>; 3]>,
}

/// The volume of fluid of `fl` for a restart file (`None` without
/// `[vof]`).
pub fn restart_part(fl: &mut crate::simplec::Flow) -> Result<Option<crate::restart::VofRestart>> {
    let dev = fl.dev.as_mut();
    let Some(v) = fl.vof.as_deref() else {
        return Ok(None);
    };
    let flux = match &v.subgrid {
        Some(s) => s.flux_values(dev)?,
        None => None,
    };
    v.restart_part(flux).map(Some)
}

/// The volume of fluid `v` of the previous mesh on the next one of a sliding
/// interface ([`crate::sliding::carry`]): the cells are the same, the face
/// values of α follow the faces, and the new faces take the interpolated α.
/// Their mass fluxes in `st`, made with the density `rho`, get that of the
/// mixture.
pub(crate) fn carry(
    v: &mut crate::restart::VofRestart,
    st: &mut crate::simplec::State,
    map: &crate::sliding::FaceMap,
    disc: &foehncraft_fv::disc::Discretisation,
    rho: f64,
    of: Option<&Vof>,
) -> Result<()> {
    let [r1, r2] = of.context("a sliding mesh without its [vof]")?.rho;
    let find = |l: &[(String, Vec<f64>)], n: &str| l.iter().position(|(k, _)| k == n);
    let cells = find(&v.cells, "alpha").context("the volume fraction")?;
    let faces = find(&v.faces, "alpha_mean").context("the volume fraction of the faces")?;
    let old = std::mem::take(&mut v.faces[faces].1);
    let a = &v.cells[cells].1;
    let mut next: Vec<f64> = map.face.iter().map(|o| o.map_or(0.0, |f| old[f])).collect();
    for &f in &map.pieces {
        let (o, n) = (disc.owner[f] as usize, disc.neighbour[f] as usize);
        let w = disc.weight[f];
        next[f] = w * a[o] + (1.0 - w) * a[n];
        st.mass_flux[f] *= (next[f] * r1 + (1.0 - next[f]) * r2) / rho;
    }
    v.faces[faces].1 = next;
    Ok(())
}

impl Vof {
    /// What a restart file keeps ([`crate::restart::VofRestart`]).
    /// `subgrid`: the fluxes of the subgrid model of α.
    fn restart_part(&self, subgrid: Option<Vec<f64>>) -> Result<crate::restart::VofRestart> {
        let named = |n: &str, v: &[f64]| (n.to_string(), v.to_vec());
        // (the own cells: on ranks these arrays have the halo too)
        let own = self.volume.len();
        let mut cells = vec![named("alpha", &self.alpha_host[..own])];
        let mut faces = vec![named("alpha_mean", &self.alpha_face)];
        if let Some(j) = subgrid {
            faces.push(("subgrid_flux".into(), j));
        }
        if let Some(f) = &self.fill {
            cells.push(named("fill_time", &f.at[..own]));
        }
        if let Some([n, n1]) = &self.old {
            cells.push(named("rho_old_0", &n[..own]));
            cells.push(named("rho_old_1", &n1[..own]));
        }
        if let Some(pc) = &self.pc {
            let mut g = vec![0.0; self.volume.len()];
            for &(c, x) in &pc.rows {
                g[c as usize] = x;
            }
            cells.push(named("sink", &g));
            cells.push(named("carry", &pc.carry));
            cells.push(named("rate", &pc.used));
            cells.push(named("rate_vapour", &pc.vap));
            cells.push(named("rate_liquid", &pc.liq));
        }
        if let Some(x) = &self.melt {
            cells.push(named("melt_owed", &x.owed));
            cells.push(named("melt_rate", &x.rate));
        }
        if let Some(q) = self.squeeze.as_ref().filter(|q| !q.seen.is_empty()) {
            cells.push(named("pvt_rate", &q.rate));
            cells.push(named("pvt_pressure", &q.p_seen));
            cells.push(named("pvt_temperature", &q.seen));
        }
        if let Some(f) = self.foam.as_ref().filter(|f| f.dt > 0.0) {
            cells.push(named("foam_rate", &f.gained));
        }
        if let Some(x) = &self.pour {
            cells.push(named("pour_rate", &x.flows.rate));
            cells.push(named("pour_soaked", &x.flows.soaked));
        }
        let names = |l: &[(String, Vec<f64>)]| l.iter().map(|(n, _)| n.clone()).collect();
        let state = SavedState {
            phases: self.section.phase.iter().map(|p| p.name.clone()).collect(),
            cells: names(&cells),
            faces: names(&faces),
            totals: self.totals.clone(),
            phase_change_dt: self.pc.as_ref().map(|p| p.dt),
            pour: (self.pour.as_ref())
                .map(|x| [x.flows.now.clone(), x.flows.back.clone(), x.poured.clone()]),
        };
        Ok(crate::restart::VofRestart {
            state: serde_json::to_vec(&state)?,
            cells,
            faces,
        })
    }

    /// Takes the state of a restart file (VOF004 when it does not fit);
    /// the caller refreshes the arrays of the flow that follow from it.
    pub(crate) fn restore(
        &mut self,
        dev: &mut dyn FlowDevice,
        r: Option<&crate::restart::VofRestart>,
        path: &std::path::Path,
    ) -> Result<()> {
        let misfit = |msg: String| {
            diag::err(
                Diagnostic::new(
                    diag::VOF_RESTART,
                    format!("the restart file {}: {msg}", path.display()),
                )
                .key("run.restart"),
            )
        };
        let Some(r) = r else {
            return Err(misfit(
                "it holds no volume fraction (a run without [vof] wrote it)".into(),
            ));
        };
        let s: SavedState = serde_json::from_slice(&r.state)
            .map_err(|e| misfit(format!("its volume-of-fluid state cannot be read ({e})")))?;
        let phases: Vec<String> = self.section.phase.iter().map(|p| p.name.clone()).collect();
        if s.phases != phases {
            return Err(misfit(format!(
                "it was written with the phases {:?}, the case has {phases:?}",
                s.phases
            )));
        }
        let (nc, nf) = (self.volume.len(), self.owner.len());
        let get = |list: &[(String, Vec<f64>)], name: &str, n: usize| -> Result<Vec<f64>> {
            match list.iter().find(|(k, _)| k == name) {
                Some((_, v)) if v.len() == n => Ok(v.clone()),
                Some((_, v)) => Err(misfit(format!(
                    "the array `{name}` has {} values, the mesh needs {n}",
                    v.len()
                ))),
                None => Err(misfit(format!("the array `{name}` is missing"))),
            }
        };
        let a = get(&r.cells, "alpha", nc)?;
        let af = get(&r.faces, "alpha_mean", nf)?;
        // (a file of before the fill time: the cells count from now on)
        if let Some(f) = self.fill.as_mut() {
            if r.cells.iter().any(|(k, _)| k == "fill_time") {
                f.at = get(&r.cells, "fill_time", nc)?;
            }
            // (the fraction at the end of the last step is the one read)
            f.before.clone_from(&a);
        }
        self.old = if r.cells.iter().any(|(k, _)| k == "rho_old_0") {
            Some([
                get(&r.cells, "rho_old_0", nc)?,
                get(&r.cells, "rho_old_1", nc)?,
            ])
        } else {
            None
        };
        if let Some(pc) = self.pc.as_mut() {
            let g = get(&r.cells, "sink", nc)?;
            pc.carry = get(&r.cells, "carry", nc)?;
            // (a cell that only gives carried heat back has a row with G = 0)
            pc.rows = (0..nc)
                .filter(|&c| g[c] != 0.0 || pc.carry[c] != 0.0)
                .map(|c| (c as u32, g[c]))
                .collect();
            pc.used = get(&r.cells, "rate", nc)?;
            pc.vap = get(&r.cells, "rate_vapour", nc)?;
            pc.liq = get(&r.cells, "rate_liquid", nc)?;
            pc.dt = s.phase_change_dt.unwrap_or(0.0);
        }
        if let Some(x) = self.melt.as_mut() {
            x.owed = get(&r.cells, "melt_owed", nc)?;
            x.rate = get(&r.cells, "melt_rate", nc)?;
        }
        // (a file written before the first step has neither)
        if let Some(q) = self.squeeze.as_mut()
            && r.cells.iter().any(|(n, _)| n == "pvt_rate")
        {
            q.rate = get(&r.cells, "pvt_rate", nc)?;
            q.p_seen = get(&r.cells, "pvt_pressure", nc)?;
            q.seen = get(&r.cells, "pvt_temperature", nc)?;
        }
        if let Some(f) = self.foam.as_mut()
            && r.cells.iter().any(|(n, _)| n == "foam_rate")
        {
            f.gained = get(&r.cells, "foam_rate", nc)?;
        }
        if let Some(x) = self.pour.as_mut() {
            let Some([now, back, poured]) = s.pour.filter(|[a, ..]| a.len() == x.flows.now.len())
            else {
                return Err(misfit(format!(
                    "the case has {} [[vof.nozzle]], the file another number",
                    x.flows.now.len()
                )));
            };
            x.flows.rate = get(&r.cells, "pour_rate", nc)?;
            x.flows.soaked = get(&r.cells, "pour_soaked", nc)?;
            (x.flows.now, x.flows.back, x.poured) = (now, back, poured);
        }
        // (a file of a run without the subgrid flux: none in the last step)
        if let Some(sg) = &self.subgrid
            && r.faces.iter().any(|(k, _)| k == "subgrid_flux")
        {
            sg.set_flux_values(dev, &get(&r.faces, "subgrid_flux", nf)?)?;
        }
        dev.upload(self.alpha, &a)?;
        dev.upload(self.alpha_f_mean, &af)?;
        let a = dev.download_with_halo(self.alpha)?;
        self.mix(dev, &a, &af);
        self.saved = None;
        self.totals = s.totals;
        Ok(())
    }
}

/// The linear face values of a cell field (the owner value on boundary
/// faces).
pub fn linear_faces(disc: &foehncraft_fv::disc::Discretisation, a: &[f64]) -> Vec<f64> {
    (0..disc.n_faces)
        .map(|f| {
            let p = disc.owner[f] as usize;
            if f < disc.n_interior {
                let n = disc.neighbour[f] as usize;
                let w = disc.weight[f];
                w * a[p] + (1.0 - w) * a[n]
            } else {
                a[p]
            }
        })
        .collect()
}

/// The compiled α of the inflow through the boundary `name`; a number must
/// lie in [0, 1], an expression is held there.
fn inflow_alpha(
    case: &crate::case::FlowCase,
    name: &str,
    a: &crate::expr::Scalar,
) -> Result<crate::expr::Value> {
    if let crate::expr::Scalar::Number(v) = a
        && !(0.0..=1.0).contains(v)
    {
        return Err(bad(
            "vof.inflow",
            format!("[vof.inflow] {name} = {v} must be in [0, 1]"),
        ));
    }
    crate::expr::value(
        a,
        &case.env()?,
        crate::expr::Vars::SPACE,
        &format!("vof.inflow.{name}"),
    )
}

/// The open-boundary flags (1: inlets and outlets, 0: walls and symmetry)
/// and the inflow α per boundary face of a case ([`CLOSED`] at a face that
/// nothing flows through: the flux through the slanted side planes of a
/// wedge is ±1e-25 kg/s of round-off, and its sign must not put phase 2,
/// with its density and viscosity, on one of the two planes).
///
/// [`CLOSED`]: foehncraft_kernels::vof::CLOSED
pub fn boundary_arrays(
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    n_interior: usize,
    n_faces: usize,
) -> Result<(Vec<u32>, [Vec<f64>; 2])> {
    let ni = n_interior;
    let nb = n_faces - ni;
    let mut open = vec![0u32; nb];
    let mut ab = vec![0.0; nb];
    let mut cos = vec![foehncraft_kernels::vof::NO_CONTACT; nb];
    for b in &mesh.boundaries {
        let kind = case.boundary.get(&b.name);
        let o = kind.is_some_and(|c| c.is_open());
        let closed = kind.is_some_and(|c| !c.is_open() && !c.has_wall_mass_flux());
        let given = match case.vof.inflow.get(&b.name) {
            Some(a) => Some(inflow_alpha(case, &b.name, a)?),
            None => None,
        };
        let a = |f: usize| match &given {
            Some(v) => {
                let nodes = mesh.face(f);
                let w = 1.0 / nodes.len() as f64;
                let x = std::array::from_fn(|d| {
                    nodes.iter().map(|&n| w * mesh.points[n as usize][d]).sum()
                });
                v.at(x, 0.0).clamp(0.0, 1.0)
            }
            None if closed => foehncraft_kernels::vof::CLOSED,
            None => 0.0,
        };
        let angle = case.vof.contact_angle.get(&b.name);
        let angle = angle.map(|t| t.to_radians().cos());
        for f in b.range() {
            if f >= ni && f - ni < nb {
                ab[f - ni] = a(f);
                open[f - ni] = u32::from(o);
                if let Some(t) = angle {
                    cos[f - ni] = t;
                }
            }
        }
    }
    Ok((open, [ab, cos]))
}

/// Attaches `[vof]` of `case` to the flow (after the start fields; nothing
/// without `[vof]`).
pub fn attach(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<()> {
    if case.vof.is_empty() {
        return Ok(());
    }
    let alpha = start_alpha(case, mesh, geo)?;
    attach_with(fl, case, mesh, &alpha)?;
    let v = fl.vof.as_deref_mut().expect("just attached");
    v.gauges = gauges(case, mesh, geo, v.volume.len());
    if let Some(p) = &case.vof.preform {
        let p = crate::infusion::Preform::new(case, p, geo, v.volume.len())?;
        v.preform = Some(p);
    }
    Ok(())
}

/// The cells that the wires of `[[vof.gauge]]` cross, among the first `own`
/// ones, with the length in each: the line cut with the planes of the
/// faces of the (convex) cell.
fn gauges(
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    own: usize,
) -> Vec<Vec<(u32, f64)>> {
    let axis = gravity_axis(case).unwrap_or(2);
    let wire = |g: &GaugeSection| {
        let mut cells = Vec::new();
        for c in 0..own {
            let xc = geo.cell_centroid[c];
            // (moved by a tiny part of the cell, a different one in each
            // direction, so that a wire in a plane of faces runs through
            // the cells of one side)
            let h = geo.cell_volume[c].cbrt();
            let mut p = g.point;
            p[axis] = xc[axis];
            for (d, shift) in [1.0, 1.7, 2.3].into_iter().enumerate() {
                if d != axis {
                    p[d] += 1e-7 * shift * h;
                }
            }
            let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
            for (f, inward) in mesh.cell_face_iter(c) {
                let (a, x) = (geo.face_area[f], geo.face_centroid[f]);
                let sign = if inward { -1.0 } else { 1.0 };
                // inside where a·(x_f − p − t e) ≥ 0
                let gap: f64 = (0..3).map(|d| sign * a[d] * (x[d] - p[d])).sum();
                let along = sign * a[axis];
                if along.abs() > 1e-12 * geo.cell_volume[c].cbrt().powi(2) {
                    let t = gap / along;
                    if along > 0.0 {
                        hi = hi.min(t);
                    } else {
                        lo = lo.max(t);
                    }
                } else if gap < 0.0 {
                    hi = f64::NEG_INFINITY;
                }
            }
            if hi > lo && hi.is_finite() && lo.is_finite() {
                cells.push((c as u32, hi - lo));
            }
        }
        cells
    };
    case.vof.gauge.iter().map(wire).collect()
}

/// The axis that gravity goes along, if it goes along one.
fn gravity_axis(case: &crate::case::FlowCase) -> Option<usize> {
    let g = case.gravity.as_ref()?.vector;
    let mut along = (0..3).filter(|&d| g[d] != 0.0);
    along.next().filter(|_| along.next().is_none())
}

/// The header of `vof.csv` with the gauges of the case.
pub fn csv_head(v: &VofSection) -> String {
    let mut s = String::from(CSV_HEAD);
    for g in &v.gauge {
        s.push_str(&format!(",{}_height", g.name));
    }
    if v.phase.iter().any(|p| p.pvt.is_some()) {
        s.push_str(",pvt_mass");
    }
    if !v.nozzle.is_empty() {
        s.push_str(",poured,in_nozzles,in_walls");
    }
    s
}

/// [`attach`] with the start field `alpha` (per own cell).
fn attach_with(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    alpha: &[f64],
) -> Result<()> {
    let (open, b) = boundary_arrays(case, mesh, fl.disc.n_interior, fl.disc.n_faces)?;
    let gravity = crate::buoyancy::hydrostatic(case).map(|h| (h.g, h.rho_ref));
    fl.attach_vof(case.vof.clone(), alpha, &open, [&b[0], &b[1]], gravity)?;
    if let Some(s) = &case.vof.venting {
        let ni = fl.disc.n_interior;
        let mut cells: Vec<u32> = Vec::new();
        for b in &mesh.boundaries {
            let wall = matches!(
                case.boundary.get(&b.name),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            );
            if wall && (s.walls.is_empty() || s.walls.contains(&b.name)) {
                cells.extend(
                    b.range()
                        .filter(|&f| f >= ni && f < fl.disc.n_faces)
                        .map(|f| fl.disc.owner[f]),
                );
            }
        }
        if s.everywhere {
            cells = (0..fl.disc.n_cells as u32).collect();
        }
        cells.sort_unstable();
        cells.dedup();
        let operating = crate::rheology::conditions(case).1;
        let pressure = s.pressure.map_or(0.0, |p| p - operating);
        if let Some(v) = fl.vof.as_deref_mut() {
            v.set_vent(s, cells, pressure);
            let gas = usize::from(v.rho[1] < v.rho[0]);
            v.start_fill(1 - gas);
        }
    }
    let mut pinned = true;
    // a phase with a viscosity law starts with the value at 1/s
    if let (Some((i, _)), Some(mu), Some(v)) = (
        crate::rheology::phase(case),
        crate::rheology::reference_viscosity(case)?,
        fl.vof.as_deref_mut(),
    ) {
        v.mu[i] = mu;
        if let Some(mu) = crate::rheology::second_viscosity(case)? {
            v.mu[1 - i] = mu;
        }
        v.thick = true;
        v.thick_phase = i;
        if let Some((phase, law)) = crate::pvt::phase(case)? {
            let n = v.volume.len();
            let (temperature, operating) = crate::rheology::conditions(case);
            v.squeeze = Some(Squeeze {
                phase,
                law,
                operating,
                temperature,
                dt: 0.0,
                floor: law.reference_pressure() - operating,
                seen: Vec::new(),
                p_seen: vec![0.0; n],
                rate: vec![0.0; n],
                inflow: vec![0.0; n],
                bufs: None,
            });
            // (the compressibility fixes the level of the pressure, also
            // in a cavity that no boundary opens)
            pinned = false;
        }
        if let Some(f) = crate::foam::Foam::of(case, v.volume.len())? {
            v.foam = Some(f);
            pinned = false;
        }
        if v.adjacent.ptr.is_empty() {
            v.adjacent = Adjacent::new(&fl.disc);
        }
        v.start_fill(i);
    }
    if !pinned {
        fl.reference_cell = None;
    }
    Ok(())
}

/// Attaches the volume of fluid of `old` to the flow `fl` built again on the
/// moved mesh `mesh` (its state follows as from a restart file).
pub(crate) fn attach_moved(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    old: &crate::simplec::Flow,
) -> Result<()> {
    let Some(v) = old.vof.as_deref() else {
        return Ok(());
    };
    // (the cells keep their numbers; on ranks a rank its own ones)
    let mut alpha = v.alpha_host[..v.volume.len()].to_vec();
    alpha.resize(fl.disc.n_cells, 0.0);
    attach_with(fl, case, mesh, &alpha)
}

/// The result of [`advect`].
#[derive(Debug, Clone)]
pub struct Advected {
    /// The cell volumes.
    pub volume: Vec<f64>,
    /// α at the start.
    pub start: Vec<f64>,
    /// α at the end.
    pub end: Vec<f64>,
    /// The totals (volume, clipped volume, sub-steps).
    pub totals: Totals,
}

/// The advection of the start α of `case` alone, in the prescribed
/// velocity `u(x, t)` (m/s) for `steps` steps of `dt`, on the flow device
/// of the case (the kernels of the run; verification: Zalesak's disk, the
/// shear reversal). The face fluxes are u(x_f, t + Δt/2)·S_f.
pub fn advect(
    case: &crate::case::FlowCase,
    u: &dyn Fn([f64; 3], f64) -> [f64; 3],
    dt: f64,
    steps: usize,
    threads: Option<usize>,
) -> Result<Advected> {
    let (mesh, geo, _) = crate::case::mesh_for(case, None)?;
    let (mesh, geo) = (&mesh, &geo);
    let phys = crate::simplec::Physics::constant(case.rho(), case.mu(), [0.0; 3], true);
    let arrays = crate::bc::arrays(
        mesh,
        geo,
        &case.boundary,
        phys.rho,
        crate::bc::At::numbers(None),
    )?;
    let disc = crate::simplec::discretisation(mesh, geo, &arrays)?;
    let mut fl = crate::simplec::Flow::new(
        disc,
        arrays,
        phys,
        case.solver.clone(),
        [0.0; 3],
        0.0,
        Some(0),
        &crate::simplec::Target {
            device: "cpu".into(),
            threads,
            ptx: Default::default(),
            ranks: None,
        },
    )?;
    let alpha = start_alpha(case, mesh, geo)?;
    let (open, b) = boundary_arrays(case, mesh, fl.disc.n_interior, fl.disc.n_faces)?;
    let mut v = Vof::new(
        case.vof.clone(),
        fl.dev.as_mut(),
        &fl.disc,
        &alpha,
        &open,
        &b[0],
        &b[1],
    )?;
    let nf = fl.disc.n_faces;
    let ni = fl.disc.n_interior;
    let mut t = 0.0;
    for _ in 0..steps {
        let tm = t + 0.5 * dt;
        let flux: Vec<f64> = (0..nf)
            .map(|f| {
                let x = geo.face_centroid[f];
                let s = geo.face_area[f];
                let w = u(x, tm);
                w[0] * s[0] + w[1] * s[1] + w[2] * s[2]
            })
            .collect();
        v.set_flux(fl.dev.as_mut(), &flux)?;
        v.advance_flux(fl.dev.as_mut(), dt, ni)?;
        t += dt;
    }
    Ok(Advected {
        volume: geo.cell_volume[..mesh.n_cells].to_vec(),
        start: alpha,
        end: v.alpha_host.clone(),
        totals: v.totals.clone(),
    })
}

/// The header of `vof.csv`.
pub const CSV_HEAD: &str = "step,time,volume,volume_out,clipped,substeps,alpha_min,alpha_max,\
    x_min,x_max,y_min,y_max,z_min,z_max,evaporated,phase_rate,interface_cells";

impl Vof {
    /// One row of `vof.csv` after step `n` at `time`, with the cell
    /// centroids `x`. Collective on ranks.
    pub fn csv_row(&self, n: usize, time: f64, x: &foehncraft_fv::disc::Soa3) -> String {
        let t = &self.totals;
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (i, x) in [&x.x, &x.y, &x.z].into_iter().enumerate() {
            for (&a, &x) in self.alpha_host[..self.volume.len()].iter().zip(x) {
                if a > 0.5 {
                    lo[i] = lo[i].min(x);
                    hi[i] = hi[i].max(x);
                }
            }
            if let Some(c) = &self.comm {
                lo[i] = c.min(lo[i]);
                hi[i] = c.max(hi[i]);
            }
        }
        let mut row = format!(
            "{n},{time:e},{:e},{:e},{:e},{},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{}",
            t.volume,
            t.volume_out,
            t.clipped_volume,
            t.substeps,
            t.alpha_range[0],
            t.alpha_range[1],
            lo[0],
            hi[0],
            lo[1],
            hi[1],
            lo[2],
            hi[2],
            t.evaporated,
            t.phase_rate,
            t.interface_cells
        );
        for g in &self.gauges {
            let h = g.iter().map(|&(c, w)| w * self.alpha_host[c as usize]);
            row.push_str(&format!(",{:e}", sum_over(&self.comm, h)));
        }
        if let Some(m) = self.pvt_mass() {
            row.push_str(&format!(",{m:e}"));
        }
        if let Some(x) = &self.pour {
            let held = x.held(&self.alpha_host, &self.volume);
            let soaked = x.soaked(&self.alpha_host, &self.volume);
            let poured = x.poured.iter().sum::<f64>();
            row.push_str(&format!(",{poured:e},{held:e},{soaked:e}"));
        }
        row
    }
}
