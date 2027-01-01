//! The SPH case file (TOML).

use crate::friction::PRESSURE;
use crate::rheology::{Law, RheologySection};
use crate::shape::ShapeSpec;
use crate::{Error, codes};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Version of the case format.
pub const CASE_FORMAT: &str = "sph-0.2";
/// The format before: a surface file without `scale` is in metres, not in
/// millimetres (D589).
const CASE_FORMAT_METRES: &str = "sph-0.1";

/// The temperature (K) of a fluid that gives none.
const TEMPERATURE: f64 = 293.15;

/// An SPH case.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Case {
    /// Format of the file: `sph-0.2` (`sph-0.1` is read too: there a surface
    /// file without `scale` is in metres).
    pub case_format: String,
    /// The method.
    pub sph: Sph,
    /// The liquid.
    pub fluid: Fluid,
    /// Further fluids by name, `[fluids.air]`: a gas above the liquid, a
    /// second liquid. A `[[fill]]` names the one it holds.
    #[serde(default)]
    pub fluids: BTreeMap<String, OtherFluid>,
    /// Where the liquid is at the start.
    #[serde(default)]
    pub fill: Vec<Fill>,
    /// The walls.
    #[serde(default)]
    pub wall: Vec<Wall>,
    /// Openings through which liquid comes in.
    #[serde(default)]
    pub nozzle: Vec<crate::nozzle::Nozzle>,
    /// Where the particles are smaller than `sph.spacing`.
    #[serde(default)]
    pub refine: Vec<Refine>,
    /// The temperature of the liquid. Without the table the run has none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy: Option<Energy>,
    /// The time.
    pub time: Time,
    /// The files.
    #[serde(default)]
    pub output: Output,
    /// Where the run computes.
    #[serde(default)]
    pub run: Run,
    /// Folder of the case file.
    #[serde(skip)]
    #[schemars(skip)]
    pub base: PathBuf,
}

/// `[energy]`: the temperature of every particle. Heat is conducted between
/// the particles and comes in through the walls and the free surface; a
/// viscosity law reads the temperature of its particle.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct Energy {
    /// The heat of the viscous friction, as `[energy] viscous_heating` of a
    /// flow case.
    pub viscous_heating: bool,
    /// The air at the free surface (default: no heat through it).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub surface: Option<SurfaceHeat>,
}

/// `[energy.surface]`: the heat between the free surface and the air.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SurfaceHeat {
    /// Heat transfer coefficient (W/(m² K)).
    #[serde(default)]
    pub heat_transfer_coefficient: f64,
    /// Temperature of the air and of what surrounds the liquid (K).
    pub ambient_temperature: f64,
    /// Emissivity of the surface for the heat radiation.
    #[serde(default)]
    pub emissivity: f64,
}

/// `[sph]`: the method.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Sph {
    /// Name of the case (default: the file name).
    #[serde(default)]
    pub name: Option<String>,
    /// 2 (x and y) or 3.
    pub dimension: usize,
    /// Spacing of the particles Δx (m); with `[[refine]]` the largest one.
    pub spacing: f64,
    /// How fast the spacing grows with the distance from a `[[refine]]`
    /// (m per m).
    #[serde(default = "growth")]
    pub growth: f64,
    /// Smoothing length over the spacing, h/Δx (default 1.45 in 2D, 1.3 in 3D);
    /// the kernel ends at 2h.
    #[serde(default)]
    pub smoothing: Option<f64>,
    /// `riemann` or `delta`.
    #[serde(default)]
    pub stabilisation: StabilisationSpec,
    /// Coefficient δ of the density diffusion (`delta`).
    #[serde(default = "delta")]
    pub delta: f64,
    /// Coefficient α of the artificial viscosity (`delta`).
    #[serde(default = "alpha")]
    pub alpha: f64,
    /// Limiter constant η of the Riemann dissipation (`riemann`).
    #[serde(default = "limiter")]
    pub limiter: f64,
    /// Particle shifting inside the liquid.
    #[serde(default = "yes")]
    pub shifting: bool,
    /// The particles at the start: `lattice` or `packed`.
    #[serde(default)]
    pub start: StartSpec,
    /// `f64` or `f32` pair sums (positions, velocities and densities are
    /// always f64).
    #[serde(default)]
    pub precision: Precision,
    /// Largest speed expected in the run (m/s); the speed of sound is ten
    /// times that. Default: 2 √(g H) with H the height of the liquid, or
    /// the speed of the walls.
    #[serde(default)]
    pub max_speed: Option<f64>,
    /// Lower and upper corner of the space the liquid may reach (m);
    /// particles that leave it are removed and counted. Default: the
    /// containers, or without one the liquid and the walls with a margin of
    /// their own size.
    #[serde(default)]
    pub domain: Option<[[f64; 3]; 2]>,
    /// `slip`, `no-slip` or `wall-function` walls.
    #[serde(default)]
    pub walls: WallSpec,
    /// The viscous force: `stress` (default with no-slip walls), `pairs`
    /// (default with slip walls) or `implicit` (for thick liquids; default
    /// when a fluid has a `rheology`).
    #[serde(default)]
    pub viscous: Option<ViscousSpec>,
    /// The eddies smaller than the particles: `none` or `sigma`.
    #[serde(default)]
    pub turbulence: TurbulenceSpec,
    /// Gravity (m/s²).
    #[serde(default)]
    pub gravity: [f64; 3],
    /// Reference density of the pressure (kg/m³, default 0: none), for a
    /// container full of fluids: the pressure of the run is counted from
    /// the weight of a fluid of this density at rest, so every fluid feels
    /// its weight less that of the reference, and the loads on the walls
    /// get the weight of the reference back. Give the density of the
    /// lightest fluid: it then stands under no pressure of its own weight,
    /// and waves between two fluids of similar weight keep their height.
    /// Not with a free surface.
    #[serde(default)]
    pub reference_density: f64,
    /// `[sph.rules]`: the rules that stand in for the pressure of the air at
    /// walls and in foam, each on by default. For studies of what each one
    /// does; with all on a run is as without the table.
    #[serde(default)]
    pub rules: Rules,
}

/// `[sph.rules]`: switches of the rules D606, D607, D611 and D608
/// (docs/requirements/step40-sph.md).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Rules {
    /// A wall that passes fast does not damp (D606).
    #[serde(default = "yes")]
    pub passing: bool,
    /// A flat wall that slides fast holds the liquid (D607).
    #[serde(default = "yes")]
    pub holds: bool,
    /// Air gets in where a held layer is thin (D611).
    #[serde(default = "yes")]
    pub thin: bool,
    /// Foam closes (D608).
    #[serde(default = "yes")]
    pub foam: bool,
}

impl Default for Rules {
    fn default() -> Self {
        Self {
            passing: true,
            holds: true,
            thin: true,
            foam: true,
        }
    }
}

impl Rules {
    /// The bits of `foehncraft_kernels::sph::Params::rules`.
    pub fn bits(&self) -> u32 {
        use foehncraft_kernels::sph::{FOAM, HOLDS, PASSING, THIN};
        [
            (self.passing, PASSING),
            (self.holds, HOLDS),
            (self.thin, THIN),
            (self.foam, FOAM),
        ]
        .into_iter()
        .filter(|(on, _)| *on)
        .fold(0, |a, (_, bit)| a | bit)
    }
}

impl Sph {
    /// h/Δx: 1.45 in two dimensions, where narrower kernels let the
    /// particles line up in rows, which brakes a shear flow and lets the
    /// pressure of a closed gap creep up; 1.3 in three, for speed.
    pub fn smoothing(&self) -> f64 {
        self.smoothing
            .unwrap_or(if self.dimension == 2 { 1.45 } else { 1.3 })
    }

    /// The viscous force: from the stress where the friction at walls counts.
    pub fn viscous(&self) -> ViscousSpec {
        self.viscous.unwrap_or(match self.walls {
            WallSpec::NoSlip | WallSpec::WallFunction => ViscousSpec::Stress,
            WallSpec::Slip => ViscousSpec::Pairs,
        })
    }
}

fn growth() -> f64 {
    0.1
}
fn delta() -> f64 {
    0.1
}
fn alpha() -> f64 {
    0.02
}
fn limiter() -> f64 {
    3.0
}
fn yes() -> bool {
    true
}

/// The stabilisation of the pair sums.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum StabilisationSpec {
    /// A linear Riemann problem per pair with a dissipation limiter.
    #[default]
    Riemann,
    /// Density diffusion and artificial viscosity.
    Delta,
}

/// How the particles are placed at the start.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum StartSpec {
    /// On a cubic lattice (exact for boxes on the lattice).
    #[default]
    Lattice,
    /// The lattice relaxed onto the shapes.
    Packed,
    /// As `packed`, after every particle of the liquid was moved off its
    /// place on the lattice by up to 0.2 spacings: the particles then lie
    /// without rows, as they do in a flow. The first shear of the rows of
    /// a lattice costs a slow wave a tenth of its height.
    Shaken,
}

/// Precision of the pair sums.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Precision {
    /// 64 bits.
    F64,
    /// 32 bits (the state of the particles stays in 64 bits).
    #[default]
    F32,
}

/// The friction of the walls.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum WallSpec {
    /// The liquid slides along the wall.
    #[default]
    Slip,
    /// The liquid moves with the wall.
    NoSlip,
    /// The liquid moves with the wall, through a boundary layer thinner than
    /// a particle: the stress comes from the law of the wall (Werner &
    /// Wengle 1991), and from the linear profile where that is thicker.
    WallFunction,
}

/// The eddies smaller than the particles (large-eddy simulation).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum TurbulenceSpec {
    /// No model.
    #[default]
    None,
    /// The σ model (Nicoud et al. 2011), C = 1.35: no eddy viscosity in
    /// plain shear, in solid rotation and at walls.
    Sigma,
}

/// The viscous force.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum ViscousSpec {
    /// The stress from corrected velocity gradients, a pass over the pairs
    /// more: right torques and drags.
    Stress,
    /// Along the pairs: faster, for water that splashes.
    Pairs,
    /// As `stress`, in an implicit step: the time step does not fall with the
    /// viscosity. For thick liquids, and the only way with a viscosity law.
    Implicit,
}

/// `[fluid]`: the liquid.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Fluid {
    /// Density (kg/m³).
    pub density: f64,
    /// Dynamic viscosity (Pa s).
    #[serde(default)]
    pub viscosity: f64,
    /// A viscosity law by shear rate and temperature, in place of
    /// `viscosity`: the keys of `[materials.<name>.rheology]` of a flow
    /// case, among them the yield stress of a paste.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rheology: Option<RheologySection>,
    /// Temperature (K; default 293.15): that of the start with `[energy]`,
    /// else the one at which a law that follows it is read.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Conductivity (W/(m K)), with `[energy]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<f64>,
    /// Specific heat (J/(kg K)), with `[energy]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<f64>,
    /// Pressure at the start on top of the hydrostatic one (Pa), for a
    /// container full of liquid: high enough that the pressure of the flow
    /// falls nowhere below 0. With a free surface it stays 0.
    #[serde(default)]
    pub pressure: f64,
    /// The largest tension the liquid bears (Pa); at more it cavitates and
    /// the pressure stays there. Without it the liquid holds on under any
    /// tension, which hurls single particles away where a fast wall tears it.
    #[serde(default)]
    pub tension: Option<f64>,
    /// Surface tension against a gas (N/m; 0: none). With one fluid it acts
    /// on the free surface as the pressure of the tension times the curvature
    /// (continuum surface force: Brackbill, Kothe & Zemach 1992, J. Comput.
    /// Phys. 100; with particles Morris 2000, Int. J. Numer. Methods Fluids
    /// 33) and needs the relaxed particles of `sph.start = "packed"` at a
    /// curved surface. With `[fluids]` the surface between two fluids is a
    /// stress of the particles (Lafaurie et al. 1994, J. Comput. Phys. 113)
    /// that keeps the momentum. The walls set the contact angle
    /// (`contact_angle` of a `[[wall]]`).
    #[serde(default)]
    pub surface_tension: f64,
}

/// `[fluids.<name>]`: a further fluid. All fluids have the speed of sound
/// of the run; a pair of particles of two fluids weighs its two sides by
/// their densities (Rezavand, Zhang & Hu 2020, J. Comput. Phys. 402).
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OtherFluid {
    /// Density (kg/m³).
    pub density: f64,
    /// Dynamic viscosity (Pa s).
    #[serde(default)]
    pub viscosity: f64,
    /// A viscosity law by shear rate and temperature, in place of
    /// `viscosity`: the keys of `[materials.<name>.rheology]` of a flow
    /// case, among them the yield stress of a paste.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rheology: Option<RheologySection>,
    /// Temperature (K; default 293.15): that of the start with `[energy]`,
    /// else the one at which a law that follows it is read.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Conductivity (W/(m K)), with `[energy]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<f64>,
    /// Specific heat (J/(kg K)), with `[energy]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<f64>,
    /// The largest tension the fluid bears (Pa), as `fluid.tension`.
    /// Without it a gas, which is a fluid lighter than a tenth of the
    /// heaviest of the run, bears none: stretched, it leaves a gap.
    #[serde(default)]
    pub tension: Option<f64>,
    /// Surface tension against a gas (N/m), as `fluid.surface_tension`; a
    /// gas has none. The surface between two fluids has the difference of
    /// their two tensions (Antonow's rule, exact with a gas; checked for
    /// water and air).
    #[serde(default)]
    pub surface_tension: f64,
}

/// A fluid of the run: that of `[fluid]` first, then those of `[fluids]` in
/// the order of their names.
#[derive(Debug, Clone, PartialEq)]
pub struct Material {
    /// Name; that of `[fluid]` is `fluid`.
    pub name: String,
    /// Density (kg/m³).
    pub density: f64,
    /// Dynamic viscosity (Pa s).
    pub viscosity: f64,
    /// Its viscosity law, if it has one; `viscosity` is then that at a
    /// shear rate of 1/s.
    pub law: Option<Law>,
    /// The temperature (K) of the start, or at which the law is read.
    pub temperature: f64,
    /// Conductivity (W/(m K)) and specific heat (J/(kg K)), with `[energy]`.
    pub conductivity: f64,
    /// See `conductivity`.
    pub specific_heat: f64,
    /// The largest tension it bears (Pa).
    pub tension: Option<f64>,
    /// Surface tension against a gas (N/m).
    pub surface_tension: f64,
}

/// `[[fill]]`: a shape full of liquid (less the walls). Where two overlap,
/// the later one holds its fluid.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
pub struct Fill {
    /// The shape.
    #[serde(flatten)]
    pub shape: ShapeSpec,
    /// Name of a fluid of `[fluids]`; without it the liquid of `[fluid]`.
    #[serde(default)]
    pub fluid: Option<String>,
    /// Temperature at the start (K; default: that of its fluid), with
    /// `[energy]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Velocity at the start (m/s).
    #[serde(default)]
    pub velocity: [f64; 3],
    /// Angular velocity at the start (rad/s), about `pivot`: the liquid
    /// turns as a solid body.
    #[serde(default)]
    pub omega: [f64; 3],
    /// Point of the axis of `omega` (m) and centre of `stretch`.
    #[serde(default)]
    pub pivot: [f64; 3],
    /// Rate of stretching along x, y and z at the start (1/s), about
    /// `pivot`: the liquid moves away from it with this rate times the
    /// distance along each axis. The three add up to zero, the liquid keeps
    /// its volume. A drop then swings in its lowest mode.
    #[serde(default)]
    pub stretch: [f64; 3],
}

impl Fill {
    /// The velocity at the start at a point.
    pub(crate) fn start(&self, x: [f64; 3]) -> [f64; 3] {
        let r = [0, 1, 2].map(|d| x[d] - self.pivot[d]);
        let u = crate::solve::cross(self.omega, r);
        [0, 1, 2].map(|d| self.velocity[d] + u[d] + self.stretch[d] * r[d])
    }
}

/// The side of a wall's surface that is solid.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Solid {
    /// A body in the liquid.
    #[default]
    Inside,
    /// A container around the liquid.
    Outside,
}

/// `[[wall]]`: a wall, at rest or in rigid motion.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
pub struct Wall {
    /// Name.
    pub name: String,
    /// The shape.
    #[serde(flatten)]
    pub shape: ShapeSpec,
    /// Which side is solid.
    #[serde(default)]
    pub solid: Solid,
    /// Velocity (m/s).
    #[serde(default)]
    pub velocity: [f64; 3],
    /// Angular velocity about `pivot` (rad/s).
    #[serde(default)]
    pub omega: [f64; 3],
    /// Point on the axis of the rotation at the start, and reference point
    /// of the torque (m).
    #[serde(default)]
    pub pivot: [f64; 3],
    /// Time over which the wall comes up to its speed, evenly (s; 0: at
    /// once). A wall that jumps to its speed in the liquid tears it.
    #[serde(default)]
    pub ramp: f64,
    /// The angle at which the surface of a liquid with a surface tension
    /// meets the wall, measured through the liquid (degrees): below 90 the
    /// liquid wets the wall and spreads, above 90 it draws back.
    #[serde(default = "right_angle")]
    pub contact_angle: f64,
    /// How far the contact angle of an edge that moves differs from
    /// `contact_angle` (degrees): an edge that moves to the dry side meets
    /// the wall at `contact_angle` plus this, the advancing angle, one that
    /// moves back at `contact_angle` minus this, the receding angle. An
    /// edge between the two is held, as on every real surface; with 0, an
    /// ideal surface, nothing holds a drop in its place.
    #[serde(default)]
    pub contact_hysteresis: f64,
    /// The liquid slides along the wall against a friction (`[wall.slip]`).
    /// The other walls of the case hold the liquid, or with `sph.walls =
    /// "slip"` let it slide freely.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slip: Option<crate::slip::SlipSpec>,
    /// Temperature of the surface (K), with `[energy]`. Without a key of the
    /// heat no heat passes the wall.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Heat flux into the liquid (W/m²).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat_flux: Option<f64>,
    /// Heat transfer coefficient (W/(m² K)) to `ambient_temperature`: what
    /// lies between the liquid and a surface of known temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat_transfer_coefficient: Option<f64>,
    /// The temperature (K) behind `heat_transfer_coefficient`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ambient_temperature: Option<f64>,
    /// `[[wall.part]]`: named parts of the wall, for the shares of its load
    /// in `sph_loads.csv`. A wall particle belongs to the first part that
    /// takes it, by its place at the start; the part moves with the wall.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub part: Vec<WallPart>,
}

/// `[[wall.part]]`: a named part of the `[[wall]]` above it.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
pub struct WallPart {
    /// Name of the part (letters, digits, `_` and `-`).
    pub name: String,
    /// The shape that holds the part, at the start.
    #[serde(flatten)]
    pub shape: ShapeSpec,
    /// The part is what of the wall lies outside of the shape.
    #[serde(default)]
    pub outside: bool,
}

fn right_angle() -> f64 {
    90.0
}

/// `[[refine]]`: smaller particles at a wall, with which the zone moves, or
/// in and around a shape. Particles split on their way in and merge on their
/// way out.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
pub struct Refine {
    /// Name of the wall.
    #[serde(default)]
    pub wall: Option<String>,
    /// The shape, instead of a wall.
    #[serde(flatten)]
    pub shape: Option<ShapeSpec>,
    /// Spacing of the particles there (m), at least an eighth of
    /// `sph.spacing`.
    pub spacing: f64,
    /// Distance up to which the spacing stays the same (m); from there it
    /// grows by `sph.growth`.
    #[serde(default)]
    pub distance: f64,
}

/// `[time]`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Time {
    /// End of the run (s).
    pub end: f64,
    /// Acoustic Courant number (c₀ + |v|) Δt/h.
    #[serde(default = "courant")]
    pub courant: f64,
}

fn courant() -> f64 {
    0.6
}

/// `[run]`: where the run computes.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct Run {
    /// `cpu`, `cuda` (NVIDIA) or `hip` (AMD); `cpu-kernels` runs the GPU
    /// kernels on the CPU threads, for tests.
    pub backend: Backend,
    /// The kernel module of the GPU (`gpu/ptx-kernels/build.py`).
    pub rust_ptx: PathBuf,
}

impl Default for Run {
    fn default() -> Self {
        Self {
            backend: Backend::Cpu,
            rust_ptx: "target/nvptx64-nvidia-cuda/release/foehncraft_ptx_kernels.ptx".into(),
        }
    }
}

/// The device of a run.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Backend {
    /// The CPU threads.
    #[default]
    Cpu,
    /// The GPU kernels on the CPU threads.
    CpuKernels,
    /// An NVIDIA GPU.
    Cuda,
    /// An AMD GPU.
    Hip,
}

/// `[output]`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Output {
    /// Time between particle files (s); 0 for the first and the last only.
    #[serde(default)]
    pub particles_every: f64,
    /// Time between rows of `sph.csv` (s); 0 for a hundredth of the run.
    #[serde(default)]
    pub monitor_every: f64,
    /// Time between restart files (s); 0 for one at the end only.
    #[serde(default)]
    pub restart_every: f64,
    /// Wall particles in the particle files too.
    #[serde(default = "yes")]
    pub walls: bool,
    /// `sph_loads.csv`: the load of every wall in shares (push, suction,
    /// friction, pull of the surface tension) for each of its parts, with
    /// the wetted share of the part.
    #[serde(default = "yes")]
    pub loads: bool,
    /// `sph_gaps.csv`: the volume of the liquid, of the space it takes up,
    /// and of the empty space that is open to the air or closed off from
    /// it; the particle files then hold the fields `region`, `wetted` and
    /// `wall_pressure`.
    #[serde(default = "yes")]
    pub gaps: bool,
    /// `[output.budget]`: the axis of `sph_budget.csv`, the angular momentum
    /// of the liquid about an axis against the torques on it. Without the
    /// table: the axis and the pivot of the first wall that turns, else z
    /// through the origin.
    #[serde(default)]
    pub budget: Option<Budget>,
}

/// `[output.budget]`: the axis of the angular momentum budget.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Budget {
    /// Direction of the axis.
    pub axis: [f64; 3],
    /// A point on the axis (m).
    #[serde(default)]
    pub point: [f64; 3],
}

impl Default for Output {
    fn default() -> Self {
        Self {
            particles_every: 0.0,
            monitor_every: 0.0,
            restart_every: 0.0,
            walls: true,
            loads: true,
            gaps: true,
            budget: None,
        }
    }
}

/// Refuses unknown keys of `[[fill]]` and `[[wall]]` (serde cannot, in a
/// table with a flattened shape).
fn unknown_keys(t: &toml::Table) -> Result<(), Error> {
    for (name, own) in [
        (
            "fill",
            &[
                "fluid",
                "temperature",
                "velocity",
                "omega",
                "pivot",
                "stretch",
            ][..],
        ),
        (
            "wall",
            &[
                "name",
                "solid",
                "velocity",
                "omega",
                "pivot",
                "ramp",
                "contact_angle",
                "contact_hysteresis",
                "slip",
                "part",
                "temperature",
                "heat_flux",
                "heat_transfer_coefficient",
                "ambient_temperature",
            ][..],
        ),
        ("refine", &["wall", "spacing", "distance"][..]),
    ] {
        let Some(toml::Value::Array(list)) = t.get(name) else {
            continue;
        };
        let check = |name: &str, own: &[&str], entry: &toml::Table| {
            let shape: &[&str] = match entry.get("shape").and_then(toml::Value::as_str) {
                Some("box") => &["lower", "upper"],
                Some("sphere") => &["center", "radius"],
                Some("cylinder") => &["center", "axis", "radius", "length"],
                None if name == "refine" => &[],
                _ => &["file", "scale"],
            };
            for k in entry.keys() {
                let k = k.as_str();
                if k != "shape" && !own.contains(&k) && !shape.contains(&k) {
                    return Err(Error::new(
                        codes::CASE,
                        format!(
                            "unknown key `{k}` in `[[{name}]]`; it takes {}",
                            [own, shape].concat().join(", ")
                        ),
                    ));
                }
            }
            Ok(())
        };
        for entry in list.iter().filter_map(toml::Value::as_table) {
            check(name, own, entry)?;
            if let Some(toml::Value::Array(parts)) = entry.get("part") {
                for part in parts.iter().filter_map(toml::Value::as_table) {
                    check("wall.part", &["name", "outside"], part)?;
                }
            }
        }
    }
    Ok(())
}

impl Case {
    /// Reads and checks a case from its text; `base` is the folder of the
    /// file, for the surface files.
    pub fn from_toml(text: &str, base: &Path) -> Result<Self, Error> {
        let broken = |e: toml::de::Error| Error::new(codes::CASE, e.to_string());
        let mut c: Self = toml::from_str(text).map_err(broken)?;
        unknown_keys(&toml::from_str(text).map_err(broken)?)?;
        c.base = base.to_path_buf();
        if c.case_format == CASE_FORMAT_METRES {
            c.case_format = CASE_FORMAT.into();
            for s in c.shapes_mut() {
                if let ShapeSpec::Surface { scale, .. } = s {
                    scale.get_or_insert(1.0);
                }
            }
        }
        c.check()?;
        Ok(c)
    }

    fn check(&self) -> Result<(), Error> {
        let bad = |m: &str| Err(Error::new(codes::CASE, m));
        let pos = |v: f64| v.is_finite() && v > 0.0;
        let not_neg = |v: f64| v.is_finite() && v >= 0.0;
        let fin = |v: &[f64; 3]| v.iter().all(|x| x.is_finite());
        let s = &self.sph;
        if self.case_format != CASE_FORMAT {
            return bad(&format!(
                "`case_format` is \"{}\", this version reads \"{CASE_FORMAT}\"",
                self.case_format
            ));
        }
        if s.dimension != 2 && s.dimension != 3 {
            return bad("`sph.dimension` is 2 or 3");
        }
        if !pos(s.spacing) {
            return bad("`sph.spacing` must be positive");
        }
        if !(1.0..=2.0).contains(&s.smoothing()) {
            return bad("`sph.smoothing` must lie between 1 and 2");
        }
        if !not_neg(s.delta) || !not_neg(s.alpha) || !not_neg(s.limiter) {
            return bad("`sph.delta`, `sph.alpha` and `sph.limiter` must not be negative");
        }
        if s.max_speed.is_some_and(|v| !pos(v)) {
            return bad("`sph.max_speed` must be positive");
        }
        if let Some([lo, hi]) = &s.domain
            && (!fin(lo) || !fin(hi) || (0..s.dimension).any(|d| lo[d] >= hi[d]))
        {
            return bad("`sph.domain` needs its lower corner below its upper corner");
        }
        if !fin(&s.gravity) {
            return bad("`sph.gravity` must be finite");
        }
        if !pos(self.fluid.density) || !not_neg(self.fluid.viscosity) {
            return bad("the liquid needs a positive `density` and a `viscosity` of at least 0");
        }
        for (name, f) in &self.fluids {
            if name.is_empty() || name == "fluid" {
                return bad("a fluid of `[fluids]` needs a name other than `fluid`");
            }
            if !pos(f.density)
                || !not_neg(f.viscosity)
                || f.tension.is_some_and(|t| !not_neg(t))
                || !not_neg(f.surface_tension)
            {
                return bad(&format!(
                    "`[fluids.{name}]` needs a positive `density`, a `viscosity` of at least 0 and no negative `tension` or `surface_tension`"
                ));
            }
        }
        if self.fluids.len() > 15 {
            return bad("a case takes at most 15 fluids beside that of `[fluid]`");
        }
        for f in &self.fill {
            if let Some(name) = &f.fluid
                && !self.fluids.contains_key(name)
            {
                return bad(&format!(
                    "a `[[fill]]` holds `{name}`, which `[fluids]` does not have"
                ));
            }
        }
        let thin = self.materials().iter().any(|m| m.viscosity == 0.0);
        if (s.walls == WallSpec::WallFunction || s.turbulence != TurbulenceSpec::None)
            && (thin || self.viscous() != ViscousSpec::Stress)
        {
            return bad(
                "`sph.walls = \"wall-function\"` and `sph.turbulence` need a `viscosity` above 0 and `sph.viscous = \"stress\"`",
            );
        }
        let laws = std::iter::once((
            "fluid",
            self.fluid.viscosity,
            &self.fluid.rheology,
            self.fluid.temperature,
        ))
        .chain(
            (self.fluids.iter())
                .map(|(n, f)| (n.as_str(), f.viscosity, &f.rheology, f.temperature)),
        );
        for (name, viscosity, law, t) in laws {
            if t.is_some_and(|t| !(t.is_finite() && t > 0.0)) {
                return bad(&format!("the `temperature` of `{name}` must be above 0 K"));
            }
            let Some(l) = law else { continue };
            Law::new(l, name)?;
            if viscosity != 0.0 {
                return bad(&format!(
                    "`{name}` has a `viscosity` and a `rheology`: give one of the two"
                ));
            }
            if self.viscous() != ViscousSpec::Implicit {
                return bad(
                    "a `rheology` needs `sph.viscous = \"implicit\"`, which is the default with it",
                );
            }
        }
        if !not_neg(self.fluid.pressure) {
            return bad("`fluid.pressure` must not be negative");
        }
        let lightest = (self.materials().iter())
            .map(|m| m.density)
            .fold(f64::INFINITY, f64::min);
        if !(s.reference_density >= 0.0 && s.reference_density <= lightest) {
            return bad(
                "`sph.reference_density` lies between 0 and the density of the lightest fluid",
            );
        }
        if s.reference_density > 0.0 && self.fluid.pressure == 0.0 {
            // the fluid at the reference density has no weight that keeps it
            // under pressure: under tension its particles are hurled apart
            let all = self.materials();
            let heaviest = all.iter().map(|m| m.density).fold(0.0, f64::max);
            let bears = all
                .iter()
                .filter(|m| m.density == lightest)
                .any(|m| match m.tension {
                    Some(t) => t > 0.0,
                    None => all.len() == 1 || crate::solve::GAS * m.density >= heaviest,
                });
            if bears {
                return bad(
                    "with `sph.reference_density` the lightest fluid has no weight that keeps it under pressure: give the start pressure of the full container, `fluid.pressure` (about the density of that fluid times the square of the speeds of the flow), or `tension = 0.0` for that fluid",
                );
            }
        }
        if s.reference_density > 0.0 && self.materials().iter().any(|m| m.surface_tension > 0.0) {
            return bad(
                "`sph.reference_density` is for a container full of fluids: not with a `surface_tension`, which needs a free surface",
            );
        }
        if self.fluid.tension.is_some_and(|t| !not_neg(t)) {
            return bad("`fluid.tension` must not be negative");
        }
        if !not_neg(self.fluid.surface_tension) {
            return bad("`fluid.surface_tension` must not be negative");
        }
        // (a coupled run may start without liquid: it comes in later)
        if self.fill.is_empty() && self.nozzle.is_empty() && self.sph.domain.is_none() {
            return bad("no `[[fill]]` and no `[[nozzle]]`: the case has no liquid");
        }
        self.check_energy()?;
        crate::slip::check(self)?;
        if !self.nozzle.is_empty() {
            if self.fill.is_empty() && self.wall.is_empty() && self.sph.domain.is_none() {
                return bad("a `[[nozzle]]` without walls and liquid needs `sph.domain`");
            }
            if !self.refine.is_empty() {
                return bad("`[[nozzle]]` needs particles of one size: leave `[[refine]]` out");
            }
            if self.fluid.pressure > 0.0 || s.reference_density > 0.0 {
                return bad(
                    "`[[nozzle]]` needs a free surface: `fluid.pressure` and `sph.reference_density` are for containers that are full",
                );
            }
            for (k, n) in self.nozzle.iter().enumerate() {
                if self.nozzle[..k].iter().any(|o| o.name == n.name) {
                    return bad(&format!("two nozzles are named `{}`", n.name));
                }
            }
            crate::nozzle::Nozzles::new(self)?;
        }
        if !pos(self.time.end) || !(pos(self.time.courant) && self.time.courant <= 1.0) {
            return bad("`time.end` must be positive and `time.courant` in (0, 1]");
        }
        let o = &self.output;
        if ![o.particles_every, o.monitor_every, o.restart_every]
            .into_iter()
            .all(not_neg)
        {
            return bad("the output intervals must not be negative");
        }
        if let Some(b) = &o.budget
            && (!fin(&b.axis) || !fin(&b.point) || b.axis == [0.0; 3])
        {
            return bad(
                "`output.budget` needs an `axis` that is finite and not zero, and a finite `point`",
            );
        }
        for f in &self.fill {
            if !fin(&f.velocity) || !fin(&f.omega) || !fin(&f.pivot) || !fin(&f.stretch) {
                return bad(
                    "`velocity`, `omega`, `pivot` and `stretch` of a `[[fill]]` must be finite",
                );
            }
            let (sum, size) = (
                f.stretch.iter().sum::<f64>(),
                f.stretch.iter().fold(0.0, |a: f64, b| a.max(b.abs())),
            );
            if sum.abs() > 1e-9 * size {
                return bad(
                    "the three rates of `stretch` of a `[[fill]]` add up to zero: the liquid keeps its volume",
                );
            }
        }
        for (k, w) in self.wall.iter().enumerate() {
            if !fin(&w.velocity) || !fin(&w.omega) || !fin(&w.pivot) {
                return bad(&format!("wall `{}`: the motion must be finite", w.name));
            }
            if !not_neg(w.ramp) {
                return bad(&format!("wall `{}`: `ramp` must not be negative", w.name));
            }
            if !(0.0..=180.0).contains(&w.contact_angle) {
                return bad(&format!(
                    "wall `{}`: `contact_angle` lies between 0 and 180 degrees",
                    w.name
                ));
            }
            let spread = w.contact_hysteresis;
            if !not_neg(spread)
                || w.contact_angle - spread < 0.0
                || w.contact_angle + spread > 180.0
            {
                return bad(&format!(
                    "wall `{}`: `contact_angle` plus and minus `contact_hysteresis` lie \
                     between 0 and 180 degrees",
                    w.name
                ));
            }
            if self.wall[..k].iter().any(|o| o.name == w.name) {
                return bad(&format!("two walls are named `{}`", w.name));
            }
            for (q, part) in w.part.iter().enumerate() {
                let plain = |c: char| c.is_ascii_alphanumeric() || c == '_' || c == '-';
                let taken = ["all", "leading", "trailing", "sliding", "unassigned"];
                if part.name.is_empty()
                    || !part.name.chars().all(plain)
                    || taken.contains(&part.name.as_str())
                {
                    return bad(&format!(
                        "wall `{}`: the name of a `[[wall.part]]` is made of letters, digits, `_` and `-`, and is none of {}",
                        w.name,
                        taken.join(", ")
                    ));
                }
                if w.part[..q].iter().any(|o| o.name == part.name) {
                    return bad(&format!(
                        "wall `{}`: two parts are named `{}`",
                        w.name, part.name
                    ));
                }
            }
            if w.part.len() > crate::detail::MOST_PARTS {
                return bad(&format!(
                    "wall `{}`: at most {} `[[wall.part]]`",
                    w.name,
                    crate::detail::MOST_PARTS
                ));
            }
            let planar = s.dimension == 2;
            if planar && (w.velocity[2] != 0.0 || w.omega[0] != 0.0 || w.omega[1] != 0.0) {
                return bad(&format!("wall `{}`: a 2D wall moves in the plane", w.name));
            }
        }
        if !not_neg(s.growth) || s.growth > 0.5 {
            return bad("`sph.growth` must lie between 0 and 0.5");
        }
        for r in &self.refine {
            if !(pos(r.spacing) && r.spacing <= s.spacing && r.spacing >= 0.125 * s.spacing) {
                return bad(
                    "the `spacing` of a `[[refine]]` must lie between an eighth of `sph.spacing` and `sph.spacing`",
                );
            }
            if !not_neg(r.distance) {
                return bad("the `distance` of a `[[refine]]` must not be negative");
            }
            match (&r.wall, &r.shape) {
                (Some(n), None) if self.wall.iter().any(|w| w.name == *n) => {}
                (Some(n), None) => return bad(&format!("`[[refine]]`: no wall is named `{n}`")),
                (None, Some(_)) => {}
                _ => return bad("a `[[refine]]` needs either a `wall` or a `shape`"),
            }
        }
        if s.dimension == 2
            && (s.gravity[2] != 0.0
                || self
                    .fill
                    .iter()
                    .any(|f| f.velocity[2] != 0.0 || f.stretch[2] != 0.0))
        {
            return bad("a 2D case has no z component of gravity, velocity or stretch");
        }
        Ok(())
    }

    /// The fluids of the case: that of `[fluid]`, then those of `[fluids]`
    /// in the order of their names.
    pub fn materials(&self) -> Vec<Material> {
        // (`check` has read the laws before)
        let of = |name: &str,
                  density,
                  viscosity,
                  tension,
                  surface_tension,
                  t: Option<f64>,
                  s: &Option<RheologySection>,
                  heat: [Option<f64>; 2]| {
            let law = s.as_ref().and_then(|s| Law::new(s, name).ok());
            let temperature = t.unwrap_or(TEMPERATURE);
            Material {
                name: name.into(),
                density,
                viscosity: (law.as_ref())
                    .map_or(viscosity, |l| l.viscosity(1.0, temperature, PRESSURE)),
                law,
                temperature,
                tension,
                surface_tension,
                conductivity: heat[0].unwrap_or(0.0),
                specific_heat: heat[1].unwrap_or(0.0),
            }
        };
        let f = &self.fluid;
        let first = of(
            "fluid",
            f.density,
            f.viscosity,
            f.tension,
            f.surface_tension,
            f.temperature,
            &f.rheology,
            [f.conductivity, f.specific_heat],
        );
        let more = (self.fluids.iter()).map(|(name, f)| {
            of(
                name,
                f.density,
                f.viscosity,
                f.tension,
                f.surface_tension,
                f.temperature,
                &f.rheology,
                [f.conductivity, f.specific_heat],
            )
        });
        std::iter::once(first).chain(more).collect()
    }

    /// The keys of the heat.
    fn check_energy(&self) -> Result<(), Error> {
        let bad = |what: String| Err(Error::new(codes::CASE, what));
        let pos = |v: f64| v.is_finite() && v > 0.0;
        let starts = (self.fill.iter().map(|f| f.temperature))
            .chain(self.nozzle.iter().map(|n| n.temperature))
            .flatten();
        let Some(e) = &self.energy else {
            let walls = self.wall.iter().any(|w| {
                let keys = [
                    w.temperature,
                    w.heat_flux,
                    w.heat_transfer_coefficient,
                    w.ambient_temperature,
                ];
                keys.iter().any(Option::is_some)
            });
            if walls || starts.count() > 0 {
                return bad("a `temperature` of a `[[fill]]` or `[[nozzle]]` and the heat of a `[[wall]]` need the table `[energy]`".into());
            }
            return Ok(());
        };
        for m in self.materials() {
            if !pos(m.conductivity) || !pos(m.specific_heat) {
                return bad(format!(
                    "`[energy]` needs the `conductivity` and the `specific_heat` of `{}`, both above 0",
                    m.name
                ));
            }
        }
        if starts.into_iter().any(|t| !pos(t)) {
            return bad("a `temperature` must be above 0 K".into());
        }
        for w in &self.wall {
            let kinds = [
                w.temperature.is_some(),
                w.heat_flux.is_some(),
                w.heat_transfer_coefficient.is_some(),
            ];
            if kinds.iter().filter(|k| **k).count() > 1 {
                return bad(format!(
                    "wall `{}`: give one of `temperature`, `heat_flux` and `heat_transfer_coefficient`",
                    w.name
                ));
            }
            if w.heat_transfer_coefficient.is_some() != w.ambient_temperature.is_some() {
                return bad(format!(
                    "wall `{}`: `heat_transfer_coefficient` and `ambient_temperature` belong together",
                    w.name
                ));
            }
            if w.temperature
                .into_iter()
                .chain(w.ambient_temperature)
                .any(|t| !pos(t))
                || w.heat_flux.is_some_and(|q| !q.is_finite())
                || (w.heat_transfer_coefficient).is_some_and(|h| !(h.is_finite() && h >= 0.0))
            {
                return bad(format!(
                    "wall `{}`: temperatures must be above 0 K, the heat transfer coefficient not below 0",
                    w.name
                ));
            }
        }
        if let Some(s) = &e.surface
            && !(pos(s.ambient_temperature)
                && s.heat_transfer_coefficient.is_finite()
                && s.heat_transfer_coefficient >= 0.0
                && (0.0..=1.0).contains(&s.emissivity))
        {
            return bad("`[energy.surface]` needs an `ambient_temperature` above 0 K, a `heat_transfer_coefficient` not below 0 and an `emissivity` from 0 to 1".into());
        }
        if !self.refine.is_empty() {
            return bad("`[energy]` needs particles of one size: leave `[[refine]]` out".into());
        }
        if e.viscous_heating && self.viscous() == ViscousSpec::Pairs {
            return bad(
                "`energy.viscous_heating` needs `sph.viscous = \"stress\"` or `\"implicit\"`, which give the shear rate".into(),
            );
        }
        Ok(())
    }

    /// The viscous force: as the case says, or implicit with a viscosity
    /// law.
    pub fn viscous(&self) -> ViscousSpec {
        let law =
            self.fluid.rheology.is_some() || self.fluids.values().any(|f| f.rheology.is_some());
        match self.sph.viscous {
            None if law || crate::slip::slides(self) => ViscousSpec::Implicit,
            _ => self.sph.viscous(),
        }
    }

    /// The number of the fluid of a fill in [`Case::materials`].
    pub fn fluid_of(&self, f: &Fill) -> u8 {
        let at = |name: &String| self.fluids.keys().position(|k| k == name);
        f.fluid.as_ref().and_then(at).map_or(0, |k| k as u8 + 1)
    }

    fn shapes_mut(&mut self) -> impl Iterator<Item = &mut ShapeSpec> {
        let shapes = self.fill.iter_mut().map(|f| &mut f.shape);
        shapes
            .chain(self.wall.iter_mut().flat_map(|w| {
                std::iter::once(&mut w.shape).chain(w.part.iter_mut().map(|p| &mut p.shape))
            }))
            .chain(self.refine.iter_mut().filter_map(|r| r.shape.as_mut()))
    }

    /// The surface files and the path files of the case.
    pub fn files(&self) -> Vec<PathBuf> {
        let shapes = self.fill.iter().map(|f| &f.shape);
        shapes
            .chain(
                self.wall
                    .iter()
                    .flat_map(|w| std::iter::once(&w.shape).chain(w.part.iter().map(|p| &p.shape))),
            )
            .chain(self.refine.iter().filter_map(|r| r.shape.as_ref()))
            .filter_map(|s| match s {
                ShapeSpec::Surface { file, .. } => Some(self.base.join(file)),
                _ => None,
            })
            .chain(self.nozzle.iter().filter_map(|n| match &n.path {
                Some(crate::nozzle::Track::File(f)) => Some(self.base.join(f)),
                _ => None,
            }))
            .collect()
    }
}
