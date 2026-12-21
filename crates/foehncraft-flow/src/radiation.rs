//! Thermal radiation in the energy equation (step 29, R1b): the Monte Carlo
//! transport of `foehncraft-radiation` on the gas regions of the case,
//! coupled to the temperature of the full mesh of a conjugate case, or of
//! the flow's own mesh in a case without solid regions ([`OwnMesh`], step
//! 35, BFB-3a, D460: the walls of the gas are then the boundaries of the
//! mesh with their emissivity and their thermal condition).
//!
//! `[radiation] regions` names the fluid regions whose gas radiates (`fluid`
//! for every fluid cell, or fluid regions of `[regions]`); they may be any
//! number and need not touch. Their cells form the *radiation mesh*:
//!
//! - the faces between two radiating cells stay inner faces, and the
//!   periodic pairs of the radiating cells stay periodic, so a bundle that
//!   leaves through a periodic face goes on from its partner (the walk
//!   wraps, R1b);
//! - every face between a radiating cell and another cell (a solid, or a
//!   fluid that does not radiate) is a grey diffuse wall at the face
//!   temperature, with the `emissivity` of the material on the other side;
//! - the boundaries of the mesh keep their kind: walls (also slip walls)
//!   are grey with `[radiation] emissivity.<boundary>` at the boundary
//!   temperature, symmetry and wedge planes are mirrors, inlets and outlets
//!   are open to cold surroundings.
//!
//! The gas absorbs with the `absorption_coefficient` κ of its material (0,
//! the default, is a transparent gas: radiation from wall to wall only), or
//! by `[radiation.gas]`: WSGG of one composition, or (BFB-3c, `composition =
//! "local"`) of the H₂O and CO₂ of every cell from the species fields, κ_j
//! = K_j(M_r) p_a and a_j(M_r, T) of each cell from its own molar ratio
//! (held in the range of the set and counted), a wall's a_j at its
//! temperature with the mixture of the gas cell in front of it.
//!
//! **Coupling.** Every `interval` energy solves (the first one included) a
//! radiation call takes the temperatures of the last solve. Its net powers
//! (absorbed − emitted, W) go into a running mean over the last `average`
//! calls (the window grows to half of the calls made, so the statistical
//! noise of the bundles falls as a steady run settles). The energy rows
//! take them as linearised sources S = Q − G (T − T*) (Fleck and Cummings,
//! J. Comput. Phys. 8 (1971) 313–342, the emission implicit):
//!
//! - in each radiating cell, Q the mean net power and G = 16 κ σ T*³ V;
//! - at each wall face between the gas and a solid, the net power the wall
//!   absorbs goes into the cell behind the face (the opaque surface belongs
//!   to it), with G = 4 ε σ T_f*³ A ∂T_f/∂T, the face temperature T_f
//!   interpolated with the conductances k/δ of the two cells;
//! - at a wall boundary of the mesh whose heat flow is not fixed by a
//!   temperature (adiabatic, a flux, a convection condition, the water side
//!   of a circuit), into the wall's own surface balance (BFB-3a): the net
//!   flux q = c − h_r T_b, h_r = 4 ε σ T*³, joins the condition, k/d (T_b −
//!   T_P) = q_wall(T_b) + q, implicit in T_b like a convection condition.
//!   The wall temperature then carries the radiation, and a convection
//!   condition passes its share to the outside (before BFB-3a the power went
//!   into the gas cell at the gas temperature); a wall at a fixed
//!   temperature takes it out of the domain.
//!
//! Between two calls the rows stay as they are (the source frozen, its
//! emission part linearised about T*), so the energy equation stays stable
//! however far apart the calls are.
//!
//! **Cost control (RA1).** Two keys turn the fixed schedule into a
//! controlled one:
//!
//! - `error` > 0: the bundles of the next call follow from the estimated
//!   standard error of the running mean (the D69 health number
//!   `mean_error`): the largest standard error of the absorbed power of a
//!   wall group or of the gas over the largest absorbed power of a group,
//!   divided by √(calls in the mean). The error of a call falls as
//!   1/√bundles, so the next call takes `bundles (e/e_target)²` bundles,
//!   at most 4 times more or fewer than the last, within `min_bundles` and
//!   `max_bundles`. As the window of the mean grows the calls get cheaper.
//! - `max_interval` > `interval`: after `interval` solves a call comes only
//!   when the power the cells and walls emit at the current temperatures
//!   differs from the power they emitted at the last call by more than
//!   `change` of the total (0, the default: by more than a third of the
//!   mean error, so no call while the source is converged within its own
//!   noise), and at the latest after `max_interval` solves. The change is
//!   summed with its sign within blocks of about √n neighbouring cells
//!   (faces of a wall group), so the cell-by-cell noise of an optically
//!   thick gas, which moves every cell's temperature at random, does not
//!   count as a moving field, while a moving front does. The running mean
//!   starts again when the emission has drifted by more than the noise of
//!   one call since its first call.
//!
//! `surroundings.<boundary>` gives an inlet or outlet the temperature of
//! what it opens to (a black opening at that temperature, such as the hot
//! plenum in front of a channel inlet); without it the opening looks into
//! cold surroundings at 0 K.
//!
//! The ledger books the sum of the cell sources as `thermal radiation`
//! (the radiation of a wall with its own surface balance is part of that
//! wall's heat flow): the
//! power that leaves through each open boundary and fixed-temperature wall
//! as a boundary row of that boundary, the rest (zero in a closed enclosure
//! up to the roulette of the bundles and the statistics of the running
//! mean, plus the linearised change of the emission since the last call)
//! as a volume row.
//!
//! **Device (GPU plan G5).** With `[run] backend = "cuda"` or `"hip"` the
//! bundles of every call move on that GPU (`[radiation] device = "auto"`,
//! the default): the coupling makes one device for its radiation mesh
//! (`foehncraft_radiation::Domain::gpu_device`, the mesh uploaded once)
//! and lends it to every call, the grey gases of a WSGG gas and the g
//! points of a table included, and the scattering fog droplets (C9). The
//! bundles are emitted and transported on the device: a launch sends the
//! records of its emitters (40 bytes each), the shapes they start from are
//! on the device with the mesh. The emission is the kernel body of the CPU
//! threads and the tallies are whole numbers of quanta, so a call gives
//! the bits of the CPU threads and a run does not depend on where its
//! bundles moved. `FOEHN_HOST_EMISSION=1` in the environment emits the
//! bundles on the host as before and sends their records (184 bytes per
//! bundle): the reference of a timing.
//! `device = "cpu"` keeps the bundles on the CPU threads beside a GPU
//! flow; `"cpu-device-path"` runs the data path of the GPU on the CPU
//! threads (the check without a GPU). The summary names the device and
//! books its launches, its time and the bytes copied to and from it.
//!
//! Not in this version: ranks, moving and sliding meshes, a second phase,
//! non-grey walls.

use crate::case::FlowCase;
use crate::materials::RegionKind;
use anyhow::{Result, anyhow};
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::builder::MeshBuilder;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_radiation::kdist_table::KdistTable;
use foehncraft_radiation::wsgg::{self, GreyGas, Mixture, Model};
use foehncraft_radiation::{
    CpuDevicePath, Domain, HostEmission, Lent, Metered, Particles, SIGMA, Settings, Wall,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::Mutex;
use std::time::Instant;

/// The boundary of the radiation mesh between a radiating gas and the
/// cells that do not radiate.
pub const INTERFACE: &str = "radiation-interface";

/// `[radiation]`: thermal radiation of gas regions (R1b).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct RadiationSection {
    /// The fluid regions whose gas radiates: `fluid` (every fluid cell) or
    /// fluid regions of `[regions]`.
    pub regions: Vec<String>,
    /// Energy bundles of a radiation call (about; every emitter gets its
    /// share of the power, at least one); with `error` those of the first
    /// call.
    pub bundles: u64,
    /// Target standard error of the running mean (RA1): the largest
    /// standard error of the absorbed power of a wall group or of the gas,
    /// over the largest absorbed power of a group, over √(calls in the
    /// mean). Above 0 each call takes the bundles that bring the mean to
    /// it, within `min_bundles` and `max_bundles`; 0 (the default) keeps
    /// `bundles` fixed.
    pub error: f64,
    /// Fewest bundles of a call with `error` (default 10 000).
    pub min_bundles: u64,
    /// Most bundles of a call with `error` (default 10 000 000).
    pub max_bundles: u64,
    /// Energy solves (outer iterations; a transient step has several)
    /// between two radiation calls (with `max_interval`, at least); the
    /// first solve makes one.
    pub interval: u32,
    /// Most energy solves between two calls (RA1): above `interval`, a call
    /// comes after `interval` solves only when the emitted power has changed
    /// since the last call by more than `change`, and after `max_interval`
    /// solves in any case; 0 (the default) keeps the calls every `interval`
    /// solves.
    pub max_interval: u32,
    /// With `max_interval`: the change of the power the cells and walls
    /// emit since the last call, as a fraction of the total, that makes a
    /// call (Σ_blocks |Σ_block (E(T) − E(T*))| / Σ E(T*), blocks of about
    /// √n neighbouring cells, or faces of one wall group); 0 (the default)
    /// takes a third of the mean error, so that no call comes while the
    /// source is converged within its own noise.
    pub change: f64,
    /// Calls in the running mean of the net powers (at least; the window
    /// grows to half of the calls made).
    pub average: u32,
    /// Batches of the statistical error of a call (≥ 2).
    pub batches: u32,
    /// A steady run stops when, besides the residuals, the running mean of
    /// the net wall powers changed in the last call by less than this
    /// fraction of the largest one (and the window of `average` calls is
    /// full).
    pub tolerance: f64,
    /// A steady run stops only when the radiation balance of the running
    /// mean closes to this fraction of the largest wall group (absorbed
    /// minus emitted over walls and gas, plus what escapes); while it does
    /// not, the temperatures still move and the window stays at `average`
    /// calls.
    pub balance: f64,
    /// Rescale the running mean of the absorbed powers before every energy
    /// solve so that, at the temperatures of the last solve, the gas, walls
    /// and openings absorb what they emit (BFB-3): the mean of earlier
    /// calls and the emission linearised about the call temperatures then
    /// no longer leave a rest in the ledger while the temperatures move
    /// (a swinging steady run, a reacting flow). The scale is one factor
    /// for all absorbers (about 1 ± the statistical error); the walls whose
    /// heat flow is not fixed by a temperature count at their call
    /// temperature. Off by default.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub conserve: bool,
    /// Emissivity of the walls (boundaries of the mesh of `type = "wall"`
    /// or `"slip-wall"`) that bound a radiating gas, by boundary.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub emissivity: BTreeMap<String, f64>,
    /// Temperature (K) of what an inlet or outlet opens to, by boundary: the
    /// opening is black at that temperature (the plenum in front of an
    /// inlet). Without it an opening looks into surroundings at 0 K.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub surroundings: BTreeMap<String, f64>,
    /// `[radiation.gas]`: the spectral model of the gas (RA2); without it the
    /// gas is grey with the `absorption_coefficient` of its material.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gas: Option<GasSection>,
    /// Where the bundles of the calls move (GPU plan G5): `auto` (the
    /// default) on the GPU of `[run] backend` when that is `cuda` or `hip`
    /// and on the CPU threads when it is `cpu`; `cpu` on the CPU threads
    /// also beside a GPU flow; `cpu-device-path` runs the data path of the
    /// GPU on the CPU threads (a check without a GPU). The tallies are whole
    /// numbers of quanta, so every choice gives the same bits.
    #[serde(skip_serializing_if = "BundleDevice::is_auto")]
    pub device: BundleDevice,
}

/// Where the bundles of the radiation calls move (`[radiation] device`).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum BundleDevice {
    /// The GPU of `[run] backend` (`cuda`, `hip`), the CPU threads with
    /// `backend = "cpu"`.
    #[default]
    Auto,
    /// The CPU threads, also beside a GPU flow.
    Cpu,
    /// The data path of the GPU on the CPU threads: flat emitter records
    /// in, integer tallies out.
    CpuDevicePath,
}

impl BundleDevice {
    fn is_auto(&self) -> bool {
        *self == Self::Auto
    }
}

/// Whether `FOEHN_HOST_EMISSION` asks for the bundles of a device to be
/// emitted on the host (the reference of a timing; the bits are the same).
fn host_emission() -> bool {
    std::env::var_os("FOEHN_HOST_EMISSION").is_some_and(|v| !v.is_empty() && v != "0")
}

/// The spectral model of a radiating gas.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "lowercase")]
pub enum GasModel {
    /// Grey: the `absorption_coefficient` of the gas material.
    #[default]
    Grey,
    /// Weighted sum of grey gases of an H₂O–CO₂ mixture (R1f, RA2).
    Wsgg,
    /// Full-spectrum correlated k from a look-up table (RA4): one grey gas
    /// per g point of the table.
    Fsck,
    /// Rank-correlated SLW from a look-up table (RA4): one grey gas per
    /// supplemental cross section of the table.
    Slw,
}

/// Where the H₂O and CO₂ of a WSGG gas come from (BFB-3c).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "lowercase")]
pub enum Composition {
    /// One composition for every cell: `x_h2o`, `x_co2` (the default).
    #[default]
    Uniform,
    /// The composition of every cell from the species fields `H2O` and
    /// `CO2` of `[species]`: κ_j and a_j of each cell from its own mole
    /// fractions (the molar ratio form of Bordbar et al. 2014).
    Local,
}

impl Composition {
    fn is_uniform(&self) -> bool {
        *self == Composition::Uniform
    }
}

/// `[radiation.gas]`: the spectral model of the radiating gas (RA2).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct GasSection {
    /// `grey` (the default: the `absorption_coefficient` of the material),
    /// `wsgg` (weighted sum of grey gases from the composition below), or
    /// `fsck` or `slw` (a look-up table of `radiation.lbl`, see `table`).
    pub model: GasModel,
    /// WSGG: the name of a published set of coefficients: `bordbar2014`
    /// (the default; Bordbar, Węcel & Hyppänen, Combust. Flame 161 (2014),
    /// 0.01 ≤ x_H₂O/x_CO₂ ≤ 4, 300 to 2400 K, 1 atm), `bordbar2021` (Bordbar
    /// et al., Int. J. Heat Mass Transfer 173 (2021): sets at 0.1, 0.5, 1, 2,
    /// 5, 10, 20, 30, 50 and 80 atm, `pressure` must be one of them;
    /// 0.1 ≤ x_H₂O/x_CO₂ ≤ 4, 300 to 3000 K), `ehlme2025` (Ehlmé et al., ACS
    /// Omega 10 (2025): 0.4 ≤ x_H₂O/x_CO₂ ≤ 4, 500 to 5000 K, 1 atm),
    /// `ehlme2025_h2o` and `ehlme2025_co2` (the same paper, one gas alone);
    /// or `table` for the own table of `k`, `b`, `reference_temperature`,
    /// `temperature_range`.
    pub coefficients: String,
    /// WSGG: `uniform` (the default: `x_h2o` and `x_co2` in every cell) or
    /// `local` (BFB-3c: the mole fractions of the species `H2O` and `CO2`
    /// of `[species]` in each cell; the molar ratio is held in the range of
    /// the set and the temperature in its range, both counted).
    #[serde(skip_serializing_if = "Composition::is_uniform")]
    pub composition: Composition,
    /// Mole fraction of H₂O in the radiating gas.
    pub x_h2o: f64,
    /// Mole fraction of CO₂ in the radiating gas.
    pub x_co2: f64,
    /// Total pressure of the gas (Pa, absolute; default 101 325).
    pub pressure: f64,
    /// `table`: the pressure absorption coefficient K_j of each grey gas
    /// (1/(atm m)); κ_j = K_j (x_H₂O + x_CO₂) p.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub k: Vec<f64>,
    /// `table`: per grey gas the coefficients b_j0, b_j1, … of its weight
    /// a_j = Σ_i b_ji (T/T_ref)^i; the window takes 1 − Σ a_j.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub b: Vec<Vec<f64>>,
    /// `table`: T_ref of the weights (K, default 1000).
    pub reference_temperature: f64,
    /// `table`: the temperatures of the fit (K, default 300 to 2500); the
    /// weights are evaluated with T held inside.
    pub temperature_range: [f64; 2],
    /// FSCK and SLW: the look-up table (JSON of `radiation.lbl`
    /// `[[lbl.table]]`, format `foehncraft-kdist-table-1`), relative to the
    /// case file.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub table: String,
}

impl Default for GasSection {
    fn default() -> Self {
        Self {
            model: GasModel::Grey,
            coefficients: String::new(),
            composition: Composition::Uniform,
            x_h2o: 0.0,
            x_co2: 0.0,
            pressure: wsgg::ATM,
            k: Vec::new(),
            b: Vec::new(),
            reference_temperature: 1000.0,
            temperature_range: [300.0, 2500.0],
            table: String::new(),
        }
    }
}

/// The WSGG model of a run, for its record (the provenance of the
/// coefficients).
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct RadiationGas {
    /// `wsgg`.
    pub model: String,
    /// The name of the set (`table` for an own table).
    pub coefficients: String,
    /// Where the coefficients come from.
    pub source: String,
    /// Grey gases without the window.
    pub gases: usize,
    /// Molar ratio x_H₂O/x_CO₂ of the gas.
    pub ratio: f64,
    /// Partial pressure of H₂O and CO₂ (atm).
    pub partial_pressure: f64,
    /// κ_j of the grey gases (1/m).
    pub absorption: Vec<f64>,
    /// The local composition (BFB-3c), with its bounds and counters; absent
    /// for a uniform one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub local: Option<LocalComposition>,
}

/// The local composition of a WSGG gas over the radiating cells at the last
/// call, and what had to be held (BFB-3c).
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct LocalComposition {
    /// Smallest and largest x_H₂O.
    pub x_h2o: [f64; 2],
    /// Smallest and largest x_CO₂.
    pub x_co2: [f64; 2],
    /// Smallest and largest molar ratio x_H₂O/x_CO₂ of the cells that
    /// absorb (before it is held in the range of the set).
    pub ratio: [f64; 2],
    /// The molar ratios of the set (the ratio is held inside).
    pub ratio_range: [f64; 2],
    /// Cells of the last call whose ratio was held in the range of the set.
    pub ratio_held: u64,
    /// Cells of the last call whose temperature lay outside the range of
    /// the set (the weights take the edge).
    pub temperature_held: u64,
    /// Cells of the last call without H₂O and CO₂: transparent (κ = 0).
    pub transparent: u64,
    /// Mass fractions held in [0, 1] (or not finite, taken as 0) in the last
    /// call.
    pub fractions_held: u64,
    /// Cells of all calls whose ratio was held.
    pub ratio_held_total: u64,
}

/// The tallies of one radiation call summed over the grey gases (W).
struct Tally {
    absorbed: Vec<f64>,
    source_error: Vec<f64>,
    wall_absorbed: Vec<f64>,
    wall_incident: Vec<f64>,
    wall_net_error: Vec<f64>,
    escaped: f64,
    bundles: i64,
    closed: bool,
}

impl Default for RadiationSection {
    fn default() -> Self {
        Self {
            regions: Vec::new(),
            bundles: 100_000,
            error: 0.0,
            min_bundles: 10_000,
            max_bundles: 10_000_000,
            interval: 10,
            max_interval: 0,
            change: 0.0,
            average: 10,
            batches: 8,
            tolerance: 1e-3,
            balance: 1e-2,
            conserve: false,
            emissivity: BTreeMap::new(),
            surroundings: BTreeMap::new(),
            gas: None,
            device: BundleDevice::Auto,
        }
    }
}

/// What a radiation call and its running mean gave, for the run summary.
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct RadiationSummary {
    /// Radiation calls of the run.
    pub calls: u64,
    /// Bundles of the last call.
    pub bundles: i64,
    /// Bundles of all calls.
    pub bundles_total: i64,
    /// Energy solves from the call before the last to the last call.
    pub interval: u64,
    /// Wall-clock time of the radiation calls (s).
    pub seconds: f64,
    /// `seconds` over the wall-clock time since the radiation was set up
    /// (the share of the run that radiation takes).
    pub share: f64,
    /// Cells of the radiation mesh.
    pub cells: usize,
    /// The net power the walls absorb, mean of the running window (W), by
    /// wall: `interface-<region>` for the faces to a region, the boundary
    /// name for a wall of the mesh.
    pub walls: Vec<RadiationWall>,
    /// The net power the gas absorbs (W, absorbed − emitted, mean).
    pub gas: f64,
    /// The power that leaves through open boundaries (W, last call).
    pub escaped: f64,
    /// The largest standard error of the last call's net power of a wall
    /// group, relative to the largest absolute net power of a group.
    pub relative_error: f64,
    /// The estimated standard error of the running mean (the health number
    /// of RA1, D69): the largest standard error of the absorbed power of a
    /// wall group or of the gas in the last call, over the largest absorbed
    /// power of a group, reduced by the calls in the mean.
    pub mean_error: f64,
    /// Whether the energy account of every call closed to the quantum.
    pub ledger_closed: bool,
    /// Calls in the running mean now (it starts again when the emission
    /// moved by more than the noise of one call).
    pub in_mean: u64,
    /// How much the last call changed the mean net power of the wall
    /// groups, over the largest (a steady run stops below `tolerance`).
    pub change: f64,
    /// The radiation balance of the running mean, over the largest wall
    /// group (a steady run stops below `balance`).
    pub imbalance: f64,
    /// Whether the radiation counts as settled for a steady stop: the
    /// window full, `change` below `tolerance`, `imbalance` below `balance`.
    pub settled: bool,
    /// The volume row `thermal radiation` of the ledger (W: the heat the
    /// cell sources put into the gas plus what the fixed-temperature walls
    /// and openings take out; the statistics of the running mean and the
    /// linearised change of the emission since the last call), averaged
    /// over the energy solves of the last `interval` × `average` solves or
    /// the last quarter of the run, whichever is longer (BFB-3). The row of
    /// the ledger is that of the last solve; when the temperatures swing
    /// from solve to solve (a swinging steady run), this mean says whether
    /// the coupling conserves energy over the swing.
    pub rest_mean: f64,
    /// What thermal radiation takes out through fixed-temperature walls and
    /// openings (W), averaged like `rest_mean`.
    pub out_mean: f64,
    /// With `conserve`: the factor on the mean absorbed powers of the last
    /// energy solve (1 without).
    pub scale: f64,
    /// With `conserve`: the largest |scale − 1| of the last `interval` ×
    /// `average` solves or the last quarter of the run (0 without).
    pub scale_spread: f64,
    /// The WSGG model and the source of its coefficients (RA2).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spectral: Option<RadiationGas>,
    /// The fog droplets in the radiation (C9), at the last call.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fog: Option<FogRadiation>,
    /// The device that moved the bundles when not the CPU threads (GPU plan
    /// G5), with the book of its launches.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub device: Option<RadiationDevice>,
}

/// The device of the radiation calls and what its launches cost (GPU plan
/// G5). `seconds` is part of the summary's `seconds`; the rest of those is
/// the host's part of a call (the emitters, the sums).
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct RadiationDevice {
    /// `cuda`, `hip` or `cpu-device-path`.
    pub name: String,
    /// Launches of the run (a call makes one per 2²⁰ bundles and grey gas).
    pub launches: u64,
    /// Bundles the device moved.
    pub bundles: u64,
    /// Wall-clock time of the launches with their copies (s).
    pub seconds: f64,
    /// Bytes copied to the device: the emitter records (40 bytes each),
    /// the medium of each launch and once the shapes the bundles start
    /// from; with `FOEHN_HOST_EMISSION=1` the bundle records (184 bytes
    /// each) instead of emitters and shapes.
    pub bytes_up: u64,
    /// Bytes copied from the device: the integer tallies of each launch.
    pub bytes_down: u64,
}

/// The fog droplets of the last radiation call (C9, D497).
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct FogRadiation {
    /// `mie` or `geometric`.
    pub model: String,
    /// Whether the droplets scatter in the calls.
    pub scattering: bool,
    /// The largest absorption coefficient of a cell (1/m).
    pub absorption_max: f64,
    /// The largest scattering coefficient of a cell (1/m).
    pub scattering_max: f64,
    /// The asymmetry factor, mean weighted by σ_s V.
    pub asymmetry_mean: f64,
    /// The power the droplets emit, 4 κ_p σ T⁴ V summed (W).
    pub emitted: f64,
}

/// The fog's optical coefficients per cell of the radiation mesh (C9).
#[derive(Debug, Clone, Default)]
struct FogCloud {
    absorption: Vec<f64>,
    scattering: Vec<f64>,
    asymmetry: Vec<f64>,
}

/// One wall group of [`RadiationSummary`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct RadiationWall {
    /// `interface-<region>` or a boundary name.
    pub name: String,
    /// Net power absorbed (W, mean of the running window).
    pub net: f64,
    /// Area (m²).
    pub area: f64,
    /// Area-mean temperature of the last call (K).
    pub temperature: f64,
}

/// What a boundary face of the radiation mesh is.
#[derive(Debug, Clone, Copy)]
enum Role {
    /// A face between the gas cell `gas` and the cell `other` of the full
    /// mesh that does not radiate (full face `face`).
    Interface { gas: u32, other: u32, face: u32 },
    /// A wall of the full mesh: its boundary face (index from the first
    /// boundary face), whether its temperature is fixed.
    Wall { bface: u32, fixed: bool },
    /// A symmetry or wedge plane.
    Mirror,
    /// An inlet or outlet: its boundary face, the temperature of the
    /// surroundings it opens to (0: cold).
    Open { bface: u32, t: f64 },
}

/// One boundary face of the radiation mesh.
#[derive(Debug, Clone, Copy)]
struct Face {
    role: Role,
    /// Emissivity of a wall.
    eps: f64,
    /// Wall group (index of [`Coupling::groups`]).
    group: u32,
}

/// The radiation of a conjugate case.
#[derive(Debug)]
pub struct Coupling {
    section: RadiationSection,
    mesh: Mesh,
    geo: Geometry,
    /// Per cell of the radiation mesh: the cell of the full mesh.
    cell: Vec<u32>,
    /// Absorption coefficient per cell of the radiation mesh (grey).
    kappa: Vec<f64>,
    /// The WSGG model and the mixture (RA2), with κ_j of its grey gases.
    wsgg: Option<(Model, Mixture, Vec<f64>)>,
    /// The FSCK or SLW look-up table and the mixture (RA4).
    kdist: Option<Kdist>,
    /// The local composition of the WSGG gas (BFB-3c): the mixture per cell
    /// of the radiation mesh at the last call and its record.
    local: Option<(Vec<Mixture>, LocalComposition)>,
    /// The fog's optics (C9) when its droplets join the radiation.
    fog: Option<crate::fog::FogOpticsSetup>,
    /// The fog's coefficients of the current call.
    cloud: Option<FogCloud>,
    /// The device that moves the bundles, if not the CPU threads (G5): made
    /// once for the radiation mesh, lent to every call.
    device: Option<Mutex<Metered>>,
    /// Per boundary face of the radiation mesh.
    faces: Vec<Face>,
    /// Names of the wall groups.
    groups: Vec<String>,
    solves: u64,
    calls: u64,
    /// The solve of the last call.
    last_call: u64,
    /// Bundles of the next call.
    next_bundles: u64,
    /// Bundles of all calls.
    bundles_total: i64,
    /// The power emitted per cell and per boundary face of the radiation
    /// mesh at the last call (W), and its total.
    emitted_cell: Vec<f64>,
    emitted_face: Vec<f64>,
    emitted_total: f64,
    /// The emission at the first call of the running mean (the anchor of
    /// its drift).
    anchor_cell: Vec<f64>,
    anchor_face: Vec<f64>,
    anchor_total: f64,
    /// The estimated relative standard error of the running mean, and of
    /// the last call.
    mean_error: f64,
    call_error: f64,
    /// Calls in the running mean since it last started again.
    in_mean: u64,
    /// Time in radiation calls, and since the set-up.
    seconds: f64,
    started: Instant,
    /// The relative change of the running mean of the wall groups in the
    /// last call.
    change: f64,
    /// The relative imbalance of the running mean in the last call.
    imbalance: f64,
    /// The call from which the window of the running mean grows (the last
    /// call whose mean did not balance).
    since: u64,
    /// Running mean of the escaped power (W).
    mean_escaped: f64,
    /// Running means of the net powers (W): per cell and per boundary face
    /// of the radiation mesh.
    mean_cell: Vec<f64>,
    mean_face: Vec<f64>,
    /// The volume rest of the ledger and what leaves by boundary (W),
    /// averaged over the energy solves (BFB-3), and the solves in it.
    rest_mean: f64,
    out_mean: f64,
    rest_solves: u64,
    /// With `conserve`: the rows of the last call at scale 1 and the factor
    /// of the last solve, with its recent spread (BFB-3).
    base: Option<ConserveBase>,
    scale: f64,
    scale_spread: Vec<f64>,
    summary: RadiationSummary,
}

/// The sources of the last radiation call at scale 1, each with the part
/// that is a mean absorbed power (W), for `conserve` (BFB-3): a scale s
/// turns the part a of a source q into q + (s − 1) a.
#[derive(Debug, Clone, Default)]
struct ConserveBase {
    /// (cell, Q + G T*, G), Q and the absorbed part of Q.
    rows: Vec<(u32, f64, f64)>,
    qs: Vec<f64>,
    rows_a: Vec<f64>,
    /// (boundary face, h_r, c, Q*), the absorbed part of Q* and the area.
    walls: Vec<(usize, f64, f64, f64)>,
    walls_a: Vec<(f64, f64)>,
    /// What leaves by boundary at scale 1 and its absorbed part.
    out: BTreeMap<String, (f64, f64)>,
    /// Σ of the absorbed parts.
    absorbed: f64,
}

fn err(msg: String) -> anyhow::Error {
    crate::diag::err(
        crate::diag::Diagnostic::new(crate::diag::RAD_CONFIG, msg).key("radiation".to_string()),
    )
}

/// The WSGG model and the mixture of `[radiation.gas]`, with κ_j.
fn gas_model(g: &GasSection) -> Result<(Model, Mixture, Vec<f64>)> {
    let gerr = |m: String| {
        crate::diag::err(
            crate::diag::Diagnostic::new(crate::diag::RAD_CONFIG, m)
                .key("radiation.gas".to_string()),
        )
    };
    if !(g.x_h2o >= 0.0 && g.x_co2 >= 0.0 && g.x_h2o + g.x_co2 > 0.0 && g.x_h2o + g.x_co2 <= 1.0) {
        return Err(gerr(format!(
            "[radiation.gas] x_h2o = {}, x_co2 = {}: mole fractions ≥ 0 with a sum in (0, 1]",
            g.x_h2o, g.x_co2
        )));
    }
    if !(g.pressure > 0.0 && g.pressure.is_finite()) {
        return Err(gerr(format!(
            "[radiation.gas] pressure = {}: an absolute pressure > 0 (Pa)",
            g.pressure
        )));
    }
    let mixture = Mixture {
        x_h2o: g.x_h2o,
        x_co2: g.x_co2,
        pressure: g.pressure,
    };
    let model = match g.coefficients.as_str() {
        "table" => Model::table(
            g.reference_temperature,
            g.k.clone(),
            g.b.clone(),
            (g.temperature_range[0], g.temperature_range[1]),
        ),
        "" if !g.k.is_empty() || !g.b.is_empty() => Err(anyhow!(
            "[radiation.gas] k and b are an own table: set coefficients = \"table\""
        )),
        "" => wsgg::select("bordbar2014", &mixture),
        name => {
            if !g.k.is_empty() || !g.b.is_empty() {
                return Err(gerr(format!(
                    "[radiation.gas] k and b belong to coefficients = \"table\", not to `{name}`"
                )));
            }
            wsgg::select(name, &mixture)
        }
    }
    .map_err(|e| gerr(format!("{e}")))?;
    let kappa = model.absorption(&mixture);
    Ok((model, mixture, kappa))
}

/// An FSCK or SLW look-up table of `[radiation.gas]` with the mole
/// fractions of its species (RA4).
#[derive(Debug)]
struct Kdist {
    /// `fsck` or `slw`.
    model: GasModel,
    table: KdistTable,
    /// The file of the table, for the record.
    file: String,
    /// The mole fractions in the order of the table's species.
    x: Vec<f64>,
    mixture: Mixture,
    /// Look-ups clamped to the edges of the table so far.
    clamped: u64,
}

/// The FSCK or SLW table of `[radiation.gas]` (RA4): read, checked against
/// the section (model, species, pressure).
fn kdist_model(g: &GasSection) -> Result<Kdist> {
    let gerr = |m: String| {
        crate::diag::err(
            crate::diag::Diagnostic::new(crate::diag::RAD_CONFIG, m)
                .key("radiation.gas".to_string()),
        )
    };
    let name = if g.model == GasModel::Fsck {
        "fsck"
    } else {
        "slw"
    };
    if g.table.is_empty() {
        return Err(gerr(format!(
            "[radiation.gas] model = \"{name}\" needs `table`: the JSON of a look-up table \
             (`foehn call radiation.lbl` with [[lbl.table]])"
        )));
    }
    if !g.coefficients.is_empty() || !g.k.is_empty() || !g.b.is_empty() {
        return Err(gerr(format!(
            "[radiation.gas] coefficients, k and b belong to model = \"wsgg\", not to `{name}`"
        )));
    }
    if !(g.x_h2o >= 0.0 && g.x_co2 >= 0.0 && g.x_h2o + g.x_co2 > 0.0 && g.x_h2o + g.x_co2 <= 1.0) {
        return Err(gerr(format!(
            "[radiation.gas] x_h2o = {}, x_co2 = {}: mole fractions ≥ 0 with a sum in (0, 1]",
            g.x_h2o, g.x_co2
        )));
    }
    let text = std::fs::read_to_string(&g.table)
        .map_err(|e| gerr(format!("[radiation.gas] table `{}`: {e}", g.table)))?;
    let table = KdistTable::from_json(&text)
        .map_err(|e| gerr(format!("[radiation.gas] table `{}`: {e:#}", g.table)))?;
    if table.model != name {
        return Err(gerr(format!(
            "[radiation.gas] model = \"{name}\" but the table `{}` is a {} table",
            g.table, table.model
        )));
    }
    let mut x = Vec::with_capacity(table.species.len());
    for sp in &table.species {
        x.push(match sp.as_str() {
            "H2O" => g.x_h2o,
            "CO2" => g.x_co2,
            other => {
                return Err(gerr(format!(
                    "[radiation.gas] the table `{}` has the species `{other}`; the gas \
                     section gives only x_h2o and x_co2",
                    g.table
                )));
            }
        });
    }
    for (sp, v) in [("H2O", g.x_h2o), ("CO2", g.x_co2)] {
        if v > 0.0 && !table.species.iter().any(|s| s == sp) {
            return Err(gerr(format!(
                "[radiation.gas] x_{} = {v} but the table `{}` has no {sp} axis",
                sp.to_lowercase(),
                g.table
            )));
        }
    }
    if g.pressure.is_nan()
        || g.pressure <= 0.0
        || ((g.pressure - table.pressure) / table.pressure).abs() > 0.01
    {
        return Err(gerr(format!(
            "[radiation.gas] pressure = {} Pa but the table `{}` is for {} Pa (a table holds \
             one pressure; build one for this pressure)",
            g.pressure, g.table, table.pressure
        )));
    }
    let file = std::path::Path::new(&g.table)
        .file_name()
        .map_or_else(|| g.table.clone(), |f| f.to_string_lossy().into_owned());
    Ok(Kdist {
        model: g.model,
        table,
        file,
        x,
        mixture: Mixture {
            x_h2o: g.x_h2o,
            x_co2: g.x_co2,
            pressure: g.pressure,
        },
        clamped: 0,
    })
}

/// Reads and checks the look-up table of an FSCK or SLW gas section as a
/// run does (the broken-input corpus goes through it, D202); `Ok` for the
/// other models.
pub fn check_gas_table(g: &GasSection) -> Result<()> {
    if matches!(g.model, GasModel::Fsck | GasModel::Slw) {
        kdist_model(g)?;
    }
    Ok(())
}

impl Kdist {
    /// Per cell at `t` the κ_j of the g points (`kappa[j][c]`) and the
    /// emission shares (`share[j][c]`, w_j a_j f of σT⁴); per boundary face
    /// at `tf` the shares of the walls (`face[j][f]`).
    #[allow(clippy::type_complexity)]
    fn points(&mut self, t: &[f64], tf: &[f64]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let n = self.table.n();
        let mut look = self.table.lookup();
        let mut kap = vec![vec![0.0; t.len()]; n];
        let mut share = vec![vec![0.0; t.len()]; n];
        let mut face = vec![vec![0.0; tf.len()]; n];
        let (mut k, mut s) = (vec![0.0; n], vec![0.0; n]);
        for (c, &tc) in t.iter().enumerate() {
            look.kappa(tc, &self.x, &mut k);
            look.shares(tc, &mut s);
            for j in 0..n {
                kap[j][c] = k[j];
                share[j][c] = s[j];
            }
        }
        for (f, &x) in tf.iter().enumerate() {
            if x > 0.0 {
                look.shares(x, &mut s);
                for j in 0..n {
                    face[j][f] = s[j];
                }
            }
        }
        self.clamped += look.clamped;
        (kap, share, face)
    }
}

/// The material of an energy region (`fluid` the fluid's).
fn region_material(case: &FlowCase, region: &str) -> Option<String> {
    if region == "fluid" {
        return case.fluid.material.clone();
    }
    let r = case.regions.get(region)?;
    r.material.clone().or_else(|| {
        (r.kind == RegionKind::Fluid)
            .then(|| case.fluid.material.clone())
            .flatten()
    })
}

/// A key of the material of `region` (`None` when the region has no
/// material of its own or the material lacks the key).
fn material_key(
    case: &FlowCase,
    region: &str,
    key: impl Fn(&crate::materials::MaterialSection) -> Option<f64>,
) -> Result<Option<(String, Option<f64>)>> {
    let Some(name) = region_material(case, region) else {
        return Ok(None);
    };
    let m = crate::materials::lookup(&name, &case.materials)?;
    Ok(Some((name, key(&m))))
}

impl Coupling {
    /// The radiation of `case` (the full case of a conjugate case) on its
    /// full mesh: `mat_cell` and `regions` the materials of the energy
    /// equation per cell; `None` without `[radiation]`.
    pub fn build(
        case: &FlowCase,
        mesh: &Mesh,
        mat_cell: &[u32],
        regions: &[String],
    ) -> Result<Option<Self>> {
        let Some(sec) = case.radiation.clone() else {
            return Ok(None);
        };
        if sec.regions.is_empty() {
            return Err(err(
                "[radiation] regions is empty: name the fluid regions whose gas radiates \
                 (`fluid` for every fluid cell)"
                    .into(),
            ));
        }
        if sec.bundles == 0
            || sec.interval == 0
            || sec.average == 0
            || sec.batches < 2
            || !(sec.tolerance > 0.0 && sec.tolerance < 1.0)
            || !(sec.balance > 0.0 && sec.balance < 1.0)
        {
            return Err(err(format!(
                "[radiation] needs bundles ≥ 1, interval ≥ 1, average ≥ 1, batches ≥ 2 and \
                 0 < tolerance, balance < 1 (given {}, {}, {}, {}, {}, {})",
                sec.bundles, sec.interval, sec.average, sec.batches, sec.tolerance, sec.balance
            )));
        }
        if !(sec.error >= 0.0 && sec.error < 1.0)
            || sec.min_bundles == 0
            || sec.max_bundles < sec.min_bundles
            || (sec.max_interval != 0 && sec.max_interval < sec.interval)
            || !(sec.change >= 0.0 && sec.change.is_finite())
        {
            return Err(err(format!(
                "[radiation] needs 0 ≤ error < 1, 1 ≤ min_bundles ≤ max_bundles, max_interval 0 \
                 or ≥ interval and change ≥ 0 (given {}, {}, {}, {}, {})",
                sec.error, sec.min_bundles, sec.max_bundles, sec.max_interval, sec.change
            )));
        }
        for (b, &t) in &sec.surroundings {
            if !(t > 0.0 && t.is_finite()) {
                return Err(err(format!(
                    "[radiation] surroundings.{b} = {t}: a temperature is > 0 K"
                )));
            }
            if mesh.boundary(b).is_none() {
                return Err(err(format!(
                    "[radiation] surroundings.{b}: the mesh has no boundary `{b}`"
                )));
            }
            use crate::bc::BoundaryCondition as Bc;
            if matches!(
                case.boundary.get(b),
                Some(
                    Bc::Wall { .. } | Bc::SlipWall | Bc::Symmetry | Bc::Wedge | Bc::Periodic { .. }
                )
            ) {
                return Err(err(format!(
                    "[radiation] surroundings.{b}: `{b}` is not an inlet or outlet (a wall \
                     radiates at its own temperature with `emissivity.{b}`)"
                )));
            }
        }
        for (b, &e) in &sec.emissivity {
            if !(e > 0.0 && e <= 1.0) {
                return Err(err(format!(
                    "[radiation] emissivity.{b} = {e}: an emissivity is in (0, 1]"
                )));
            }
            if mesh.boundary(b).is_none() {
                return Err(err(format!(
                    "[radiation] emissivity.{b}: the mesh has no boundary `{b}`"
                )));
            }
        }
        // the spectral model of the gas
        let local_wanted = sec
            .gas
            .as_ref()
            .is_some_and(|g| g.composition == Composition::Local);
        if let Some(g) = sec.gas.as_ref().filter(|_| local_wanted) {
            if g.model != GasModel::Wsgg {
                return Err(err(
                    "[radiation.gas] composition = \"local\" is for model = \"wsgg\" in this \
                     version (FSCK and SLW tables of the local composition follow RA4)"
                        .into(),
                ));
            }
            if g.x_h2o != 0.0 || g.x_co2 != 0.0 {
                return Err(err(
                    "[radiation.gas] composition = \"local\" takes x_H₂O and x_CO₂ of every \
                     cell from [species]: leave out x_h2o and x_co2"
                        .into(),
                ));
            }
            let names = case
                .species
                .as_ref()
                .and_then(|sp| crate::species::Resolved::of(sp).ok())
                .map(|r| r.names)
                .unwrap_or_default();
            if !names.iter().any(|n| n == "H2O" || n == "CO2") {
                return Err(err(
                    "[radiation.gas] composition = \"local\" needs [species] with H2O or CO2 \
                     among its names"
                        .into(),
                ));
            }
        }
        let wsgg = match &sec.gas {
            Some(g) if g.model == GasModel::Wsgg && local_wanted => {
                // the set is chosen at the pressure of the case; the
                // composition of each cell comes with each call
                let mut probe = g.clone();
                probe.x_h2o = 0.1;
                probe.x_co2 = 0.1;
                Some(gas_model(&probe)?)
            }
            Some(g) if g.model == GasModel::Wsgg => Some(gas_model(g)?),
            _ => None,
        };
        let kdist = match &sec.gas {
            Some(g) if matches!(g.model, GasModel::Fsck | GasModel::Slw) => Some(kdist_model(g)?),
            _ => None,
        };
        // the radiating cells
        let nc = mesh.n_cells;
        let mut gas = vec![false; nc];
        for r in &sec.regions {
            let fluid_region = r == "fluid"
                || case
                    .regions
                    .get(r)
                    .is_some_and(|x| x.kind == RegionKind::Fluid);
            if !fluid_region {
                return Err(err(format!(
                    "[radiation] regions: `{r}` is not a fluid region (`fluid` or a \
                     [regions.<name>] of kind \"fluid\"); a solid does not radiate inside"
                )));
            }
            let cells = crate::cht::region_cells(case, mesh, mat_cell, regions, r)
                .ok_or_else(|| err(format!("[radiation] regions: unknown region `{r}`")))?;
            for c in cells {
                gas[c as usize] = true;
            }
        }
        // κ per material, ε per material (read where needed)
        let mut kappa_mat = vec![0.0; regions.len()];
        let mut eps_mat: Vec<Option<f64>> = vec![None; regions.len()];
        for (i, r) in regions.iter().enumerate() {
            if let Some((name, k)) = material_key(case, r, |m| m.absorption_coefficient)? {
                let k = k.unwrap_or(0.0);
                if !(k >= 0.0 && k.is_finite()) {
                    return Err(err(format!(
                        "material `{name}`: absorption_coefficient = {k}; it is ≥ 0 (1/m)"
                    )));
                }
                kappa_mat[i] = k;
            }
            if let Some((name, e)) = material_key(case, r, |m| m.emissivity)? {
                if let Some(e) = e
                    && !(e > 0.0 && e <= 1.0)
                {
                    return Err(err(format!(
                        "material `{name}`: emissivity = {e}; an emissivity is in (0, 1]"
                    )));
                }
                eps_mat[i] = e;
            }
        }
        let eps_of = |c: usize| -> Result<f64> {
            let m = mat_cell[c] as usize;
            eps_mat[m].ok_or_else(|| {
                let mat = region_material(case, &regions[m])
                    .map_or_else(|| "(none)".to_string(), |n| format!("`{n}`"));
                err(format!(
                    "region `{}` (material {mat}) faces a radiating gas: its material needs an \
                     `emissivity` (0 < ε ≤ 1) in [materials.<name>]",
                    regions[m]
                ))
            })
        };

        // the radiation mesh: nodes of the gas cells in the order of the full mesh
        let mut local = vec![u32::MAX; nc];
        let mut cell = Vec::new();
        for c in 0..nc {
            if gas[c] {
                local[c] = cell.len() as u32;
                cell.push(c as u32);
            }
        }
        if cell.is_empty() {
            return Err(err("[radiation] regions hold no cell".into()));
        }
        let mut node = vec![u32::MAX; mesh.n_points()];
        let mut used = Vec::new();
        for &c in &cell {
            for (f, _) in mesh.cell_face_iter(c as usize) {
                for &v in mesh.face(f) {
                    if node[v as usize] == u32::MAX {
                        node[v as usize] = 0;
                        used.push(v);
                    }
                }
            }
        }
        used.sort_unstable();
        for (i, &v) in used.iter().enumerate() {
            node[v as usize] = i as u32;
        }
        let points: Vec<[f64; 3]> = used.iter().map(|&v| mesh.points[v as usize]).collect();
        let mut b = MeshBuilder::new(points, cell.len());
        b.allow_shared_pairs();
        b.set_zones(
            mesh.zones.clone(),
            cell.iter().map(|&c| mesh.cell_zone[c as usize]).collect(),
        );
        for p in &mesh.boundaries {
            if p.range().any(|f| gas[mesh.owner[f] as usize]) {
                b.declare_boundary(&p.name);
            }
        }
        let ni = mesh.n_interior_faces();
        let per_start = mesh.periodic_start();
        let remap = |nodes: &[u32], rev: bool| -> Vec<u32> {
            let mut v: Vec<u32> = nodes.iter().map(|&n| node[n as usize]).collect();
            if rev {
                v[1..].reverse();
            }
            v
        };
        let mut pairs: Vec<usize> = Vec::new();
        // (insertion order) the role of each boundary face, None: inner
        let mut inserted: Vec<Option<(Role, u32)>> = Vec::new();
        let mut groups: Vec<String> = Vec::new();
        let mut group = |name: String| -> u32 {
            match groups.iter().position(|g| *g == name) {
                Some(i) => i as u32,
                None => {
                    groups.push(name);
                    (groups.len() - 1) as u32
                }
            }
        };
        let mut eps_face: Vec<f64> = Vec::new();
        for f in 0..mesh.n_faces() {
            let o = mesh.owner[f] as usize;
            if f >= per_start && f < ni {
                let n = mesh.neighbour[f] as usize;
                if !gas[o] {
                    continue;
                }
                let per = mesh.periodic.as_ref().expect("periodic faces");
                let k = per.pair[f - per_start] as usize;
                let pr = &per.pairs[k];
                if !gas[n] {
                    return Err(err(format!(
                        "periodic pair `{}`–`{}`: a radiating cell meets a cell that does not \
                         radiate across the pair (face at {:?}); the regions must repeat",
                        pr.a,
                        pr.b,
                        crate::fluids::face_centroid(mesh, f)
                    )));
                }
                if !pairs.contains(&k) {
                    pairs.push(k);
                    b.declare_boundary(&pr.a);
                    b.declare_boundary(&pr.b);
                }
                let name = if pr.a_faces.contains(&f) {
                    &pr.a
                } else {
                    &pr.b
                };
                b.add_boundary(&remap(mesh.face(f), false), local[o], name);
                // paired again below: an inner face of the radiation mesh
                inserted.push(None);
                eps_face.push(0.0);
            } else if f < ni {
                let n = mesh.neighbour[f] as usize;
                match (gas[o], gas[n]) {
                    (true, true) => {
                        b.add_interior(&remap(mesh.face(f), false), local[o], local[n]);
                        inserted.push(None);
                        eps_face.push(0.0);
                    }
                    (true, false) | (false, true) => {
                        let (g, other) = if gas[o] { (o, n) } else { (n, o) };
                        b.add_boundary(&remap(mesh.face(f), !gas[o]), local[g], INTERFACE);
                        // the name the energy summary gives these faces
                        let (rg, ro) = (
                            &regions[mat_cell[g] as usize],
                            &regions[mat_cell[other] as usize],
                        );
                        let gr = group(if rg == "fluid" {
                            crate::cht::interface_name(ro)
                        } else {
                            crate::cht::interface_name(&format!("{rg}-{ro}"))
                        });
                        inserted.push(Some((
                            Role::Interface {
                                gas: g as u32,
                                other: other as u32,
                                face: f as u32,
                            },
                            gr,
                        )));
                        eps_face.push(eps_of(other)?);
                    }
                    (false, false) => {}
                }
            } else if gas[o] {
                let p = mesh.boundary_of(f).expect("a boundary face");
                let name = &mesh.boundaries[p].name;
                b.add_boundary(&remap(mesh.face(f), false), local[o], name);
                use crate::bc::BoundaryCondition as Bc;
                let (role, eps) = match case.boundary.get(name) {
                    Some(Bc::Wall { .. } | Bc::SlipWall) => {
                        let e = *sec.emissivity.get(name).ok_or_else(|| {
                            err(format!(
                                "wall `{name}` bounds a radiating gas: give its emissivity \
                                 [radiation] emissivity.{name} (0 < ε ≤ 1)"
                            ))
                        })?;
                        let fixed = case
                            .boundary_energy
                            .get(name)
                            .is_some_and(|t| t.temperature.is_some());
                        (
                            Role::Wall {
                                bface: (f - ni) as u32,
                                fixed,
                            },
                            e,
                        )
                    }
                    Some(Bc::Symmetry | Bc::Wedge) => (Role::Mirror, 0.0),
                    Some(Bc::Periodic { .. }) => {
                        return Err(err(format!(
                            "boundary `{name}`: an unpaired periodic boundary bounds a \
                             radiating gas"
                        )));
                    }
                    _ => (
                        Role::Open {
                            bface: (f - ni) as u32,
                            t: sec.surroundings.get(name).copied().unwrap_or(0.0),
                        },
                        0.0,
                    ),
                };
                let gr = group(name.clone());
                inserted.push(Some((role, gr)));
                eps_face.push(eps);
            }
        }
        let (sub, order) = b
            .finish_with_order()
            .map_err(|e| anyhow!("radiation mesh: {e}"))?;
        let mut role: Vec<Option<(Role, u32)>> =
            order.iter().map(|&i| inserted[i as usize]).collect();
        let mut eps: Vec<f64> = order.iter().map(|&i| eps_face[i as usize]).collect();
        let sub = match &mesh.periodic {
            Some(per) if !pairs.is_empty() => {
                pairs.sort_unstable();
                let specs: Vec<foehncraft_mesh::periodic::PairSpec> = pairs
                    .iter()
                    .map(|&k| foehncraft_mesh::periodic::PairSpec {
                        a: per.pairs[k].a.clone(),
                        b: per.pairs[k].b.clone(),
                        translation: per.pairs[k]
                            .rotation
                            .is_none()
                            .then_some(per.pairs[k].translation),
                        rotation: per.pairs[k].rotation,
                    })
                    .collect();
                let (m, ord) = foehncraft_mesh::periodic::pair_with_order(&sub, &specs)
                    .map_err(|e| anyhow!("radiation mesh: {e}"))?;
                role = ord.iter().map(|&i| role[i]).collect();
                eps = ord.iter().map(|&i| eps[i]).collect();
                m
            }
            _ => sub,
        };
        let sni = sub.n_interior_faces();
        let mut faces = Vec::with_capacity(sub.n_faces() - sni);
        for f in sni..sub.n_faces() {
            let (r, g) = role[f].ok_or_else(|| anyhow!("radiation mesh: face {f} has no role"))?;
            faces.push(Face {
                role: r,
                eps: eps[f],
                group: g,
            });
        }
        let geo = Geometry::compute(&sub);
        let kappa: Vec<f64> = cell
            .iter()
            .map(|&c| kappa_mat[mat_cell[c as usize] as usize])
            .collect();
        if (wsgg.is_some() || kdist.is_some()) && kappa.iter().any(|&k| k > 0.0) {
            return Err(err(
                "[radiation.gas] model = \"wsgg\", \"fsck\" or \"slw\": the gas absorbs by its \
                 composition; leave `absorption_coefficient` out of the material of the \
                 radiating regions"
                    .into(),
            ));
        }
        let n_cells = sub.n_cells;
        let nb = faces.len();
        let next_bundles = sec.bundles;
        // the device of the bundles (G5): the GPU of the flow, or the CPU
        // threads
        let backend = case.run.backend.as_str();
        let device = match sec.device {
            BundleDevice::Cpu => None,
            BundleDevice::CpuDevicePath => Some(Metered::new(Box::new(CpuDevicePath))),
            BundleDevice::Auto if backend == "cuda" || backend == "hip" => Some(Metered::new(
                Domain::whole(&sub, &geo)
                    .gpu_device(Some(backend), 0, &case.run.ptx)
                    .map_err(|e| {
                        err(format!(
                            "[radiation] device = \"auto\" with [run] backend = \"{backend}\": \
                             {e:#} (device = \"cpu\" keeps the bundles on the CPU threads)"
                        ))
                    })?,
            )),
            BundleDevice::Auto => None,
        }
        .map(Mutex::new);
        Ok(Some(Self {
            section: sec,
            mesh: sub,
            geo,
            cell,
            kappa,
            wsgg,
            kdist,
            local: local_wanted.then(|| (Vec::new(), LocalComposition::default())),
            fog: match &case.fog {
                Some(f) if f.optics.as_ref().is_some_and(|o| o.radiation) => {
                    Some(crate::fog::FogOpticsSetup::of(f)?)
                }
                _ => None,
            },
            cloud: None,
            device,
            faces,
            groups,
            solves: 0,
            calls: 0,
            last_call: 0,
            next_bundles,
            bundles_total: 0,
            emitted_cell: Vec::new(),
            emitted_face: Vec::new(),
            emitted_total: 0.0,
            anchor_cell: Vec::new(),
            anchor_face: Vec::new(),
            anchor_total: 0.0,
            mean_error: f64::INFINITY,
            call_error: f64::INFINITY,
            in_mean: 0,
            seconds: 0.0,
            started: Instant::now(),
            change: f64::INFINITY,
            imbalance: f64::INFINITY,
            since: 0,
            mean_escaped: 0.0,
            mean_cell: vec![0.0; n_cells],
            mean_face: vec![0.0; nb],
            rest_mean: 0.0,
            out_mean: 0.0,
            rest_solves: 0,
            base: None,
            scale: 1.0,
            scale_spread: Vec::new(),
            summary: RadiationSummary::default(),
        }))
    }

    /// Whether a steady run may stop: the window of the running mean is
    /// full and the last call changed the mean net power of the wall groups
    /// by less than `tolerance` of the largest. Between calls the energy
    /// converges to the sources of the last call, so the residuals alone do
    /// not tell whether the radiation has settled.
    pub fn settled(&self) -> bool {
        self.calls >= self.since + u64::from(self.section.average).max(2)
            && self.change < self.section.tolerance
            && self.imbalance < self.section.balance
    }

    /// One radiation call at the cell temperatures `t` and the boundary
    /// face temperatures `tf` of the radiation mesh, with about `bundles`
    /// bundles: one grey call, or one per grey gas of the WSGG model with
    /// the bundles shared by the power of each gas (RA2), or one per g
    /// point of the FSCK or SLW table (`points`: κ_j and the shares of the
    /// cells and of the walls, RA4).
    #[allow(clippy::type_complexity)]
    fn transport(
        &self,
        t: &[f64],
        tf: &[f64],
        bundles: u64,
        points: Option<&(Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>)>,
    ) -> Result<Tally> {
        let none: Vec<f64>;
        let mut lent = match &self.device {
            Some(d) => Some(
                d.lock()
                    .map_err(|_| anyhow!("the radiation device is poisoned"))?,
            ),
            None => None,
        };
        let dom = match (&self.cloud, &self.fog) {
            (Some(cl), Some(f)) => {
                let sc: &[f64] = if f.cfg.scattering {
                    &cl.scattering
                } else {
                    none = vec![0.0; cl.scattering.len()];
                    &none
                };
                Domain::whole(&self.mesh, &self.geo).with_particles(Particles {
                    absorption: &cl.absorption,
                    scattering: sc,
                    asymmetry: &cl.asymmetry,
                })
            }
            _ => Domain::whole(&self.mesh, &self.geo),
        };
        let dom = match lent.as_deref_mut() {
            Some(device) if host_emission() => {
                dom.on_device(Box::new(HostEmission(Lent(device))))?
            }
            Some(device) => dom.on_device(Box::new(Lent(device)))?,
            None => dom,
        };
        let nf = self.faces.len();
        // the wall of face f at its temperature times s
        let wall = |f: usize, s: f64| -> Wall {
            let fc = &self.faces[f];
            match fc.role {
                Role::Interface { .. } | Role::Wall { .. } => Wall::grey(fc.eps, s * tf[f]),
                Role::Mirror => Wall::mirror(),
                Role::Open { t: 0.0, .. } => Wall::open(),
                Role::Open { t: x, .. } => Wall::black(s * x),
            }
        };
        let settings = |bundles: u64, call: u64| Settings {
            bundles,
            batches: self.section.batches,
            call,
            ..Settings::default()
        };
        if let Some((kap, share, face)) = points {
            // the transparent part of the walls' emission: outside the band
            // of the table and the part the g points miss (1 − Σ shares)
            let nc = t.len();
            let window: Vec<f64> = (0..nf)
                .map(|f| (1.0 - face.iter().map(|s| s[f]).sum::<f64>()).max(0.0))
                .collect();
            // with fog droplets (C9) the window of the cells carries their
            // emission outside the g points, as the window of a WSGG gas
            let cell_window: Vec<f64> = if self.cloud.is_some() {
                (0..nc)
                    .map(|c| (1.0 - share.iter().map(|s| s[c]).sum::<f64>()).max(0.0))
                    .collect()
            } else {
                vec![0.0; nc]
            };
            let mut gases = vec![GreyGas {
                kappa: vec![0.0; nc],
                cell_weight: cell_window,
                face_weight: window,
            }];
            for j in 0..kap.len() {
                gases.push(GreyGas {
                    kappa: kap[j].clone(),
                    cell_weight: share[j].clone(),
                    face_weight: face[j].clone(),
                });
            }
            let walls: Vec<Wall> = (0..nf).map(|f| wall(f, 1.0)).collect();
            let sum =
                wsgg::solve_grey_sum(&dom, t, &walls, &gases, &settings(bundles, self.calls))?;
            return Ok(Tally {
                absorbed: sum.absorbed,
                source_error: sum.source_error,
                wall_absorbed: sum.wall_absorbed,
                wall_incident: sum.wall_incident,
                wall_net_error: sum.wall_net_error,
                escaped: sum.escaped,
                bundles: sum.bundles,
                closed: sum.closed,
            });
        }
        let Some((model, mixture, _)) = &self.wsgg else {
            let walls: Vec<Wall> = (0..nf).map(|f| wall(f, 1.0)).collect();
            let sol = dom.solve_faces(t, &self.kappa, &walls, &settings(bundles, self.calls))?;
            let q = sol.quantum;
            return Ok(Tally {
                absorbed: sol.absorbed.iter().map(|&x| x as f64 * q).collect(),
                source_error: sol.source_error,
                wall_absorbed: sol.wall_absorbed.iter().map(|&x| x as f64 * q).collect(),
                wall_incident: sol.wall_incident,
                wall_net_error: sol.wall_net_error,
                escaped: sol.ledger.escaped as f64 * q,
                bundles: sol.bundles,
                closed: sol.ledger.closes(),
            });
        };
        let walls: Vec<Wall> = (0..nf).map(|f| wall(f, 1.0)).collect();
        let sum = match &self.local {
            // the local composition (BFB-3c): κ_j and a_j of every cell from
            // its own mixture, a wall's a_j at its temperature with the
            // mixture of the gas cell in front of it
            Some((mixes, _)) => {
                let sfirst = self.mesh.n_interior_faces();
                let nc = t.len();
                let kap: Vec<Vec<f64>> = mixes.iter().map(|m| model.absorption(m)).collect();
                let a_cell: Vec<Vec<f64>> =
                    (0..nc).map(|c| model.weights(&mixes[c], t[c])).collect();
                let a_face: Vec<Vec<f64>> = (0..nf)
                    .map(|f| {
                        let c = self.mesh.owner[sfirst + f] as usize;
                        model.weights(&mixes[c], walls[f].temperature)
                    })
                    .collect();
                let gases: Vec<GreyGas> = (0..=model.gases())
                    .map(|j| GreyGas {
                        kappa: kap
                            .iter()
                            .map(|k| if j == 0 { 0.0 } else { k[j - 1] })
                            .collect(),
                        cell_weight: a_cell.iter().map(|a| a[j]).collect(),
                        face_weight: a_face.iter().map(|a| a[j]).collect(),
                    })
                    .collect();
                wsgg::solve_grey_sum(&dom, t, &walls, &gases, &settings(bundles, self.calls))?
            }
            None => model.solve(&dom, mixture, t, &walls, &settings(bundles, self.calls))?,
        };
        Ok(Tally {
            absorbed: sum.absorbed,
            source_error: sum.source_error,
            wall_absorbed: sum.wall_absorbed,
            wall_incident: sum.wall_incident,
            wall_net_error: sum.wall_net_error,
            escaped: sum.escaped,
            bundles: sum.bundles,
            closed: sum.closed,
        })
    }

    /// The summary of the last call.
    pub fn summary(&self) -> &RadiationSummary {
        &self.summary
    }

    /// The radiation of the boundary `name` (a wall group or an opening;
    /// step 35, BFB-6a, the coupled bed): the power its faces emit at the
    /// temperatures of the last call, the running mean of the power they
    /// absorb (with `conserve` at the scale of the last energy solve, as
    /// `radiation_walls.csv` and the ledger), and their area. `None` before
    /// the first call or when the radiation mesh has no such boundary.
    pub(crate) fn group_powers(&self, name: &str) -> Option<(f64, f64, f64)> {
        if self.calls == 0 {
            return None;
        }
        let g = self.groups.iter().position(|n| n == name)? as u32;
        let first = self.mesh.n_interior_faces();
        let (mut em, mut ab, mut ar) = (Vec::new(), Vec::new(), Vec::new());
        for (f, fc) in self.faces.iter().enumerate() {
            if fc.group != g || matches!(fc.role, Role::Mirror) {
                continue;
            }
            let a = self.geo.face_area[first + f];
            ar.push((a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt());
            ab.push(self.scale * self.mean_face[f]);
            em.push(match fc.role {
                Role::Open { t: 0.0, .. } => 0.0,
                _ => self.emitted_face[f],
            });
        }
        if ar.is_empty() {
            return None;
        }
        Some((
            em.iter().copied().exact_sum(),
            ab.iter().copied().exact_sum(),
            ar.iter().copied().exact_sum(),
        ))
    }

    /// `radiation_walls.csv` (BFB-3): per boundary face of the radiation
    /// mesh that the gas sees (walls, interfaces with non-radiating cells,
    /// openings; not the mirror planes), the running mean of the absorbed
    /// power, the emission at the temperatures of the last call and the net
    /// flux into the surface, in W/m², in the face order of the radiation
    /// mesh. The net fluxes times the face areas, summed over the faces of a
    /// group, are the `net` of `walls` in the summary and, for a wall at a
    /// fixed temperature or an opening, its `thermal radiation` row of the
    /// ledger (an opening to cold surroundings: what leaves through it, its
    /// ledger row; the summary counts it as escaped). Only a header before
    /// the first call.
    pub(crate) fn walls_csv(&self, case: &str, at: Option<(usize, Option<f64>)>) -> String {
        let head = "boundary,x,y,z,area,temperature,emissivity,absorbed,emitted,net";
        let mut csv = crate::csvhead::Header::new("radiation_walls", case, head)
            .at(at)
            .block();
        csv.push_str(head);
        csv.push('\n');
        if self.calls == 0 {
            return csv;
        }
        let first = self.mesh.n_interior_faces();
        for (f, fc) in self.faces.iter().enumerate() {
            if matches!(fc.role, Role::Mirror) {
                continue;
            }
            let a = self.geo.face_area[first + f];
            let area = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            if area <= 0.0 {
                continue;
            }
            let x = self.geo.face_centroid[first + f];
            // with `conserve` the scale of the last energy solve, so that
            // the table is what the ledger booked
            let absorbed = self.scale * self.mean_face[f] / area;
            let emitted = self.emitted_face[f] / area;
            let (eps, t, net) = match fc.role {
                Role::Open { t: 0.0, .. } => (1.0, 0.0, absorbed),
                Role::Open { t, .. } => (1.0, t, absorbed - emitted),
                _ => {
                    let t = if fc.eps > 0.0 {
                        (emitted / (fc.eps * SIGMA)).max(0.0).powf(0.25)
                    } else {
                        0.0
                    };
                    (fc.eps, t, absorbed - emitted)
                }
            };
            let _ = writeln!(
                csv,
                "{},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
                self.groups[fc.group as usize],
                x[0],
                x[1],
                x[2],
                area,
                t,
                eps,
                absorbed,
                emitted,
                net
            );
        }
        csv
    }

    /// The volume rest of the ledger at the temperatures of the last energy
    /// solve, folded into its mean over the solves (BFB-3): a plain mean
    /// while it fills, then an exponential mean over the window of
    /// `interval` × `average` solves or a quarter of the solves made,
    /// whichever is longer.
    fn track_rest(&mut self, fe: &mut crate::simplec::Flow) -> Result<()> {
        let Some(sc) = fe.scalars.as_ref() else {
            return Ok(());
        };
        let dev = fe.dev.as_mut();
        let Some(t) = sc.temperature(dev)? else {
            return Ok(());
        };
        let Some(total) = sc.energy_radiation_total(&t) else {
            return Ok(());
        };
        let out: f64 = sc.energy_radiation_out().iter().map(|o| o.1).sum();
        let window = (u64::from(self.section.interval) * u64::from(self.section.average))
            .max(self.solves / 4)
            .max(1);
        self.rest_solves += 1;
        let w = 1.0 / self.rest_solves.min(window) as f64;
        self.rest_mean += w * (total + out - self.rest_mean);
        self.out_mean += w * (out - self.out_mean);
        self.summary.rest_mean = self.rest_mean;
        self.summary.out_mean = self.out_mean;
        Ok(())
    }

    /// Before an energy solve of the energy view `fe` (on the full mesh
    /// `mesh`, `geo`): when a call is due (every `interval` solves, or as
    /// the controller of `max_interval` decides) a radiation call, and the
    /// linearised sources of the running mean into the energy rows.
    pub(crate) fn update(
        &mut self,
        fe: &mut crate::simplec::Flow,
        mesh: &Mesh,
        geo: &Geometry,
    ) -> Result<()> {
        self.call_if_due(fe, mesh, geo)?;
        if self.section.conserve {
            self.rescale(fe)?;
        }
        Ok(())
    }

    /// With `conserve` (BFB-3): the sources of the last call with the mean
    /// absorbed powers scaled by s, so that at the temperatures of the last
    /// energy solve the rest of the ledger is nil, s = 1 − rest(1) / Σ
    /// absorbed. The energy solve then moves the rest only by the change of
    /// the emission over one solve.
    fn rescale(&mut self, fe: &mut crate::simplec::Flow) -> Result<()> {
        let Some(base) = self.base.as_ref() else {
            return Ok(());
        };
        let Some(sc) = fe.scalars.as_mut() else {
            return Ok(());
        };
        let dev = fe.dev.as_mut();
        let Some(t) = sc.temperature(dev)? else {
            return Ok(());
        };
        // the rest at scale 1 and the temperatures of the last solve (the
        // walls whose heat flow is not fixed at their call temperature)
        let rest1 = base
            .rows
            .iter()
            .map(|&(c, q, g)| q - g * t[c as usize])
            .chain(base.walls.iter().map(|w| w.3))
            .chain(base.out.values().map(|o| o.0))
            .exact_sum();
        let s = if base.absorbed > 0.0 {
            1.0 - rest1 / base.absorbed
        } else {
            1.0
        };
        let d = s - 1.0;
        let rows: Vec<(u32, f64, f64)> = base
            .rows
            .iter()
            .zip(&base.rows_a)
            .map(|(&(c, q, g), a)| (c, q + d * a, g))
            .collect();
        let qs: Vec<f64> = base
            .qs
            .iter()
            .zip(&base.rows_a)
            .map(|(q, a)| q + d * a)
            .collect();
        let walls: Vec<(usize, f64, f64, f64)> = base
            .walls
            .iter()
            .zip(&base.walls_a)
            .map(|(&(b, h, c, q), &(a, ar))| (b, h, c + d * a / ar, q + d * a))
            .collect();
        let out: Vec<(String, f64)> = base
            .out
            .iter()
            .map(|(k, (v, a))| (k.clone(), v + d * a))
            .collect();
        sc.set_energy_radiation(dev, Some((rows, qs)))?;
        sc.set_energy_radiation_walls(walls);
        sc.set_energy_radiation_out(out);
        self.scale = s;
        let window = (u64::from(self.section.interval) * u64::from(self.section.average))
            .max(self.solves / 4)
            .max(1) as usize;
        self.scale_spread.push(d.abs());
        if self.scale_spread.len() > window {
            let cut = self.scale_spread.len() - window;
            self.scale_spread.drain(..cut);
        }
        self.summary.scale = s;
        self.summary.scale_spread = self.scale_spread.iter().fold(0.0, |m: f64, x| m.max(*x));
        Ok(())
    }

    /// The radiation call of [`Self::update`], when one is due.
    fn call_if_due(
        &mut self,
        fe: &mut crate::simplec::Flow,
        mesh: &Mesh,
        geo: &Geometry,
    ) -> Result<()> {
        let k = self.solves;
        self.solves += 1;
        if self.calls > 0 {
            self.track_rest(fe)?;
        }
        let since = k - self.last_call;
        let first = self.calls == 0;
        if !first && since < u64::from(self.section.interval) {
            return Ok(());
        }
        let adaptive = self.section.max_interval > self.section.interval;
        // the density of the radiating cells for the fog's moments (C9)
        let rho_fog: Option<Vec<f64>> = self.fog.as_ref().map(|_| {
            let ph = fe.physics();
            self.cell.iter().map(|&c| ph.rho_at(c as usize)).collect()
        });
        let Some(sc) = fe.scalars.as_mut() else {
            return Ok(());
        };
        let dev = fe.dev.as_mut();
        let Some(t) = sc.temperature(dev)? else {
            return Ok(());
        };
        let tb = sc.energy_boundary_temperature(dev)?.unwrap_or_default();
        let (_, _, cond) = sc
            .energy_cell_materials(&t)
            .ok_or_else(|| anyhow!("radiation without the energy equation"))?;
        let ni = mesh.n_interior_faces();
        // the face temperature of an interface from the two cells, and its
        // slope in the temperature of the cell behind the face
        let face_t = |gas: usize, other: usize, f: usize| -> (f64, f64) {
            let (n, _) = geo.normal_area(f);
            let xf = geo.face_centroid[f];
            let dist = |c: usize| -> f64 {
                let x = geo.cell_centroid[c];
                ((xf[0] - x[0]) * n[0] + (xf[1] - x[1]) * n[1] + (xf[2] - x[2]) * n[2])
                    .abs()
                    .max(1e-300)
            };
            let cg = cond[gas] / dist(gas);
            let co = cond[other] / dist(other);
            let w = co / (cg + co);
            ((1.0 - w) * t[gas] + w * t[other], w)
        };
        let t_sub: Vec<f64> = self.cell.iter().map(|&c| t[c as usize]).collect();
        // the temperature of each boundary face of the radiation mesh (0 on
        // mirrors and cold openings)
        let tf: Vec<f64> = self
            .faces
            .iter()
            .map(|fc| match fc.role {
                Role::Interface { gas, other, face } => {
                    face_t(gas as usize, other as usize, face as usize).0
                }
                Role::Wall { bface, .. } => tb
                    .get(bface as usize)
                    .copied()
                    .unwrap_or_else(|| t[mesh.owner[ni + bface as usize] as usize]),
                Role::Mirror => 0.0,
                Role::Open { t: x, .. } => x,
            })
            .collect();
        // the local composition of a WSGG gas (BFB-3c): the mole fractions
        // of H₂O and CO₂ of every radiating cell from the species fields
        if let (Some((model, mix0, _)), Some((mixes, rec))) =
            (self.wsgg.as_ref(), self.local.as_mut())
        {
            let link = sc.species().ok_or_else(|| {
                err("[radiation.gas] composition = \"local\" needs the species fields".into())
            })?;
            let (x, held) = link.mole_fractions(&["H2O", "CO2"], &self.cell);
            *mixes = (0..self.cell.len())
                .map(|c| Mixture {
                    x_h2o: x[0][c],
                    x_co2: x[1][c],
                    pressure: mix0.pressure,
                })
                .collect();
            let total = rec.ratio_held_total;
            *rec = local_record(model, mixes, &t_sub, held);
            rec.ratio_held_total = total + rec.ratio_held;
        }
        // FSCK or SLW (RA4): κ_j and the emission shares of the g points at
        // the cell and wall temperatures, looked up in the table
        let points = self.kdist.as_mut().map(|k| k.points(&t_sub, &tf));
        // the absorption coefficient of the emission per cell: the grey κ,
        // or the Planck mean Σ a_j κ_j of the grey gases (RA2), or
        // Σ_j κ_j w_j a_j f of the g points of the table (RA4)
        let kap: Vec<f64> = match (&points, &self.wsgg) {
            (Some((k, sh, _)), _) => (0..t_sub.len())
                .map(|c| k.iter().zip(sh).map(|(k, s)| k[c] * s[c]).sum())
                .collect(),
            (None, Some((m, x, _))) => match &self.local {
                Some((mixes, _)) => t_sub
                    .iter()
                    .zip(mixes)
                    .map(|(&tc, x)| m.planck_mean(x, tc))
                    .collect(),
                None => t_sub.iter().map(|&tc| m.planck_mean(x, tc)).collect(),
            },
            (None, None) => self.kappa.clone(),
        };
        // the fog droplets (C9, D497): Planck-mean absorption, scattering
        // and asymmetry of every radiating cell at its temperature; their
        // absorption adds to every grey gas, so they emit 4 κ_p σ T⁴ times
        // the sum of the emission weights of the grey gases (1 for a grey
        // gas and a WSGG gas with its window)
        let mut kap = kap;
        self.cloud = None;
        if let (Some(f), Some(rho)) = (&self.fog, &rho_fog) {
            let nm = f.moments();
            let mut phi: Vec<Vec<f64>> = Vec::with_capacity(nm);
            for k in 0..nm {
                phi.push(
                    sc.field_values(dev, &crate::fog::moment_field(k))?
                        .ok_or_else(|| anyhow!("the fog's moment fields"))?,
                );
            }
            let yl = sc.field_values(dev, f.liquid_field())?;
            let n = self.cell.len();
            let mut cl = FogCloud {
                absorption: vec![0.0; n],
                scattering: vec![0.0; n],
                asymmetry: vec![0.0; n],
            };
            for (c, &full) in self.cell.iter().enumerate() {
                let mu = crate::fog::moments_per_volume(&phi, rho[c], full as usize);
                let lwc = yl.as_ref().map(|y| rho[c] * y[full as usize].max(0.0));
                let o = f.cell(&mu, t_sub[c], lwc);
                cl.absorption[c] = o.cloud.absorption;
                cl.scattering[c] = o.cloud.scattering;
                cl.asymmetry[c] = o.cloud.asymmetry;
            }
            let weight_sum = |c: usize| -> f64 {
                match (&points, &self.wsgg) {
                    (Some((_, sh, _)), _) => sh.iter().map(|s| s[c]).sum::<f64>().max(1.0),
                    (None, Some((m, x, _))) => match &self.local {
                        Some((mixes, _)) => m.weights(&mixes[c], t_sub[c]).iter().sum(),
                        None => m.weights(x, t_sub[c]).iter().sum(),
                    },
                    (None, None) => 1.0,
                }
            };
            let mut rec = FogRadiation {
                model: match f.cfg.model {
                    crate::fog::OpticsModel::Mie => "mie".into(),
                    crate::fog::OpticsModel::Geometric => "geometric".into(),
                },
                scattering: f.cfg.scattering,
                ..Default::default()
            };
            let mut gw = (0.0, 0.0);
            for c in 0..n {
                let v = self.geo.cell_volume[c];
                let w = weight_sum(c);
                kap[c] += cl.absorption[c] * w;
                rec.absorption_max = rec.absorption_max.max(cl.absorption[c]);
                rec.scattering_max = rec.scattering_max.max(cl.scattering[c]);
                gw.0 += cl.asymmetry[c] * cl.scattering[c] * v;
                gw.1 += cl.scattering[c] * v;
                rec.emitted += 4.0 * cl.absorption[c] * w * SIGMA * t_sub[c].powi(4) * v;
            }
            rec.asymmetry_mean = if gw.1 > 0.0 { gw.0 / gw.1 } else { 0.0 };
            self.summary.fog = Some(rec);
            self.cloud = Some(cl);
        }
        let sfirst = self.mesh.n_interior_faces();
        let area = |f: usize| -> f64 {
            let a = self.geo.face_area[sfirst + f];
            (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
        };
        let t4 = |x: f64| x * x * x * x;
        // the exact emission at these temperatures (W)
        let em_cell: Vec<f64> = (0..self.cell.len())
            .map(|c| 4.0 * kap[c] * SIGMA * t4(t_sub[c]) * self.geo.cell_volume[c])
            .collect();
        let em_face: Vec<f64> = self
            .faces
            .iter()
            .enumerate()
            .map(|(f, fc)| match fc.role {
                Role::Interface { .. } | Role::Wall { .. } => fc.eps * SIGMA * t4(tf[f]) * area(f),
                Role::Open { t, .. } => SIGMA * t4(t) * area(f),
                Role::Mirror => 0.0,
            })
            .collect();
        // the controller: a call only when the emission has moved by more
        // than the threshold since the last call, or at `max_interval`. The
        // change is summed with its sign within blocks of neighbouring cells
        // and faces (`moved_by_blocks`): in an optically thick gas each cell
        // emits nearly what it absorbs, so the noise of a call moves every
        // cell's temperature and emission at random; a sum of |change| per
        // cell sees that noise as a moving field and calls at every interval
        let moved = if first || !adaptive {
            0.0
        } else {
            moved_by_blocks(
                &em_cell,
                &self.emitted_cell,
                &em_face,
                &self.emitted_face,
                self.faces.iter().map(|fc| fc.group as usize),
                self.groups.len(),
            ) / self.emitted_total.max(f64::MIN_POSITIVE)
        };
        if !first && adaptive && since < u64::from(self.section.max_interval) {
            // by default a third of the mean error: between calls the
            // absorbed power stays frozen, so in a transient the lag of the
            // source adds up over the calls (the honeycomb charge of gallery
            // 384: 1 to 2 K against a dense schedule at a third, 3 K at the
            // full mean error)
            let threshold = if self.section.change > 0.0 {
                self.section.change
            } else {
                (self.mean_error / 3.0).max(1e-6)
            };
            if moved <= threshold {
                return Ok(());
            }
        }
        // the running mean starts again when the emission has moved by more
        // than the noise of one call since the first call of the mean: the
        // earlier calls saw temperatures the field has left (their absorbed
        // powers would bias the mean). The drift is measured from that first
        // call, not from the last one: calls that come often, each after a
        // small move, would otherwise keep a mean of a field that has long
        // moved on (a transient charge)
        if adaptive && !first && self.in_mean > 0 {
            let drift = moved_by_blocks(
                &em_cell,
                &self.anchor_cell,
                &em_face,
                &self.anchor_face,
                self.faces.iter().map(|fc| fc.group as usize),
                self.groups.len(),
            ) / self.anchor_total.max(f64::MIN_POSITIVE);
            if moved > self.call_error || drift > self.call_error {
                self.in_mean = 0;
            }
        }
        if self.in_mean == 0 {
            self.anchor_cell.clone_from(&em_cell);
            self.anchor_face.clone_from(&em_face);
            self.anchor_total = em_cell.iter().chain(&em_face).sum();
        }
        self.in_mean += 1;
        let bundles = self.next_bundles;
        let clock = Instant::now();
        let sol = self.transport(&t_sub, &tf, bundles, points.as_ref())?;
        self.seconds += clock.elapsed().as_secs_f64();
        self.calls += 1;
        let interval = if first { 0 } else { since };
        self.last_call = k;
        self.bundles_total += sol.bundles;
        self.emitted_total = em_cell.iter().chain(&em_face).sum();
        // the window of the running mean: `average` calls, growing with
        // the run to half of its calls, so the noise falls as the run
        // settles while the early calls (far from the final temperatures)
        // drop out
        let window = u64::from(self.section.average).max((self.calls - self.since) / 2);
        let wgt = 1.0 / (self.in_mean.min(window) as f64);
        // only the absorbed powers are averaged: the emission is known
        // exactly from the temperatures of each solve, so the mean does not
        // lag behind the temperatures while they still move
        for (c, m) in self.mean_cell.iter_mut().enumerate() {
            let p = sol.absorbed[c];
            *m += wgt * (p - *m);
        }
        self.mean_escaped += wgt * (sol.escaped - self.mean_escaped);
        // on a cold opening the power that leaves through each face (what a
        // black opening at a temperature absorbs is in its tallies)
        for (f, m) in self.mean_face.iter_mut().enumerate() {
            let p = match self.faces[f].role {
                Role::Open { t: 0.0, .. } => sol.wall_incident[f] * area(f),
                _ => sol.wall_absorbed[f],
            };
            *m += wgt * (p - *m);
        }
        // the net powers of the mean: absorbed minus the exact emission
        let net_cell: Vec<f64> = (0..self.cell.len())
            .map(|c| self.mean_cell[c] - em_cell[c])
            .collect();
        let net_face: Vec<f64> = self
            .faces
            .iter()
            .enumerate()
            .map(|(f, fc)| match fc.role {
                Role::Interface { .. } | Role::Wall { .. } => self.mean_face[f] - em_face[f],
                Role::Open { t, .. } if t > 0.0 => self.mean_face[f] - em_face[f],
                Role::Mirror | Role::Open { .. } => 0.0,
            })
            .collect();
        self.emitted_cell = em_cell;
        self.emitted_face = em_face;
        // the rows S = Q − G (T − T*) as (cell, Q + G T*, G) and Q
        let t3 = |x: f64| x * x * x;
        let mut rows: Vec<(u32, f64, f64)> = Vec::new();
        let mut qs: Vec<f64> = Vec::new();
        for (c, &full) in self.cell.iter().enumerate() {
            let tc = t_sub[c];
            let g = 16.0 * kap[c] * SIGMA * t3(tc) * self.geo.cell_volume[c];
            let q = net_cell[c];
            if q != 0.0 || g != 0.0 {
                rows.push((full, q + g * tc, g));
                qs.push(q);
            }
        }
        // what leaves the domain by boundary (W): fixed-temperature walls and
        // openings, for the boundary rows of the ledger
        let mut out: BTreeMap<String, f64> = BTreeMap::new();
        // the walls whose heat flow is not fixed by a temperature, as
        // (boundary face, h_r, c, net power at T*)
        let mut walls: Vec<(usize, f64, f64, f64)> = Vec::new();
        for (f, fc) in self.faces.iter().enumerate() {
            let q = net_face[f];
            let (cell, g, tc) = match fc.role {
                Role::Interface { gas, other, face } => {
                    let (x, w) = face_t(gas as usize, other as usize, face as usize);
                    let g = 4.0 * fc.eps * SIGMA * t3(x) * area(f) * w;
                    (other, g, t[other as usize])
                }
                Role::Wall {
                    fixed: false,
                    bface,
                } => {
                    // the wall's own surface balance (BFB-3a, D460): the net
                    // flux, linearised about the face temperature T*,
                    // q = c − h_r T_b with h_r = 4 ε σ T*³, joins the wall's
                    // thermal condition (adiabatic, a flux, a convection
                    // condition or a circuit), so the wall temperature
                    // carries the radiation and a convection condition
                    // passes its share to the outside
                    let a = area(f);
                    let x = tf[f];
                    let h_r = 4.0 * fc.eps * SIGMA * t3(x);
                    let c = self.mean_face[f] / a - fc.eps * SIGMA * t4(x) + h_r * x;
                    walls.push((bface as usize, h_r, c, q));
                    continue;
                }
                Role::Wall { fixed: true, bface } | Role::Open { bface, .. } => {
                    let p = match fc.role {
                        Role::Open { t: 0.0, .. } => self.mean_face[f],
                        _ => q,
                    };
                    let name = &mesh.boundaries[mesh
                        .boundary_of(ni + bface as usize)
                        .expect("a boundary face")]
                    .name;
                    *out.entry(name.clone()).or_insert(0.0) += p;
                    continue;
                }
                Role::Mirror => continue,
            };
            rows.push((cell, q + g * tc, g));
            qs.push(q);
        }
        if self.section.conserve {
            // the absorbed part of every source, in the order of the rows
            let mut rows_a: Vec<f64> = Vec::with_capacity(rows.len());
            for (c, _) in self.cell.iter().enumerate() {
                let g = 16.0 * kap[c] * SIGMA * t3(t_sub[c]) * self.geo.cell_volume[c];
                if net_cell[c] != 0.0 || g != 0.0 {
                    rows_a.push(self.mean_cell[c]);
                }
            }
            let mut walls_a = Vec::new();
            let mut out_a: BTreeMap<String, f64> = BTreeMap::new();
            for (f, fc) in self.faces.iter().enumerate() {
                match fc.role {
                    Role::Interface { .. } => rows_a.push(self.mean_face[f]),
                    Role::Wall { fixed: false, .. } => walls_a.push((self.mean_face[f], area(f))),
                    Role::Wall { fixed: true, bface } | Role::Open { bface, .. } => {
                        let name = &mesh.boundaries[mesh
                            .boundary_of(ni + bface as usize)
                            .expect("a boundary face")]
                        .name;
                        *out_a.entry(name.clone()).or_insert(0.0) += self.mean_face[f];
                    }
                    Role::Mirror => {}
                }
            }
            debug_assert_eq!(rows_a.len(), rows.len());
            // the order of `walls` is that of the faces until the setter
            // sorts it, so keep the pairs together
            let absorbed = rows_a
                .iter()
                .chain(walls_a.iter().map(|w| &w.0))
                .sum::<f64>()
                + out_a.values().sum::<f64>();
            self.base = Some(ConserveBase {
                rows: rows.clone(),
                qs: qs.clone(),
                rows_a,
                walls: walls.clone(),
                walls_a,
                out: out
                    .iter()
                    .map(|(k, v)| (k.clone(), (*v, out_a.get(k).copied().unwrap_or(0.0))))
                    .collect(),
                absorbed,
            });
        }
        sc.set_energy_radiation(dev, Some((rows, qs)))?;
        sc.set_energy_radiation_walls(walls);
        sc.set_energy_radiation_out(out.into_iter().collect());

        // the summary
        let ng = self.groups.len();
        let (mut net, mut ar, mut tm) = (vec![0.0; ng], vec![0.0; ng], vec![0.0; ng]);
        let mut err2 = vec![0.0; ng];
        // the absorbed power of the call and its error, per group and in the
        // gas, for the controller
        let mut absorbed = vec![0.0; ng];
        for (f, fc) in self.faces.iter().enumerate() {
            if matches!(fc.role, Role::Mirror) {
                continue;
            }
            let g = fc.group as usize;
            let a = area(f);
            net[g] += net_face[f];
            ar[g] += a;
            tm[g] += tf[f] * a;
            err2[g] += (sol.wall_net_error[f] * a).powi(2);
            absorbed[g] += match fc.role {
                Role::Open { t: 0.0, .. } => sol.wall_incident[f] * a,
                _ => sol.wall_absorbed[f],
            };
        }
        let gas_absorbed: f64 = sol.absorbed.iter().sum();
        let gas_err: f64 = sol
            .source_error
            .iter()
            .zip(&self.geo.cell_volume)
            .map(|(e, v)| (e * v).powi(2))
            .sum::<f64>()
            .sqrt();
        let largest_abs = absorbed.iter().fold(gas_absorbed, |m, &x| m.max(x.abs()));
        let call_error = if largest_abs > 0.0 {
            err2.iter().fold(gas_err, |m, &x| m.max(x.sqrt())) / largest_abs
        } else {
            0.0
        };
        // the mean is the plain mean of the calls while they fill the window,
        // then an exponential mean of weight 1/w, whose variance is that of a
        // call times 1/(2w − 1)
        let reduction = |calls: u64| -> f64 {
            let w = window.max(1) as f64;
            if calls as f64 <= w {
                1.0 / calls.max(1) as f64
            } else {
                1.0 / (2.0 * w - 1.0)
            }
        };
        self.call_error = call_error;
        self.mean_error = call_error * reduction(self.in_mean).sqrt();
        if self.section.error > 0.0 && call_error > 0.0 {
            // the call error that brings a full window of the mean to the
            // target, and the bundles for it (error ∝ 1/√bundles)
            let wanted = self.section.error / reduction(window.max(self.in_mean + 1)).sqrt();
            let factor = (call_error / wanted).powi(2).clamp(0.25, 4.0);
            self.next_bundles = ((bundles as f64 * factor).round() as u64)
                .clamp(self.section.min_bundles, self.section.max_bundles);
        }
        let largest = net.iter().fold(0.0f64, |m, &x| m.max(x.abs()));
        let old: Vec<f64> = self.summary.walls.iter().map(|w| w.net).collect();
        let new: Vec<f64> = (0..ng).filter(|&g| ar[g] > 0.0).map(|g| net[g]).collect();
        self.change = if old.len() == new.len() && largest > 0.0 {
            old.iter()
                .zip(&new)
                .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()))
                / largest
        } else if largest > 0.0 {
            f64::INFINITY
        } else {
            0.0
        };
        let gas: f64 = net_cell.iter().sum();
        self.imbalance = if largest > 0.0 {
            (net.iter().sum::<f64>() + gas + self.mean_escaped).abs() / largest
        } else {
            0.0
        };
        if self.imbalance >= self.section.balance {
            self.since = self.calls;
        }
        let rel = if largest > 0.0 {
            err2.iter().fold(0.0f64, |m, &x| m.max(x.sqrt())) / largest
        } else {
            0.0
        };
        let closed = sol.closed && (self.calls == 1 || self.summary.ledger_closed);
        let elapsed = self.started.elapsed().as_secs_f64();
        let fog_rec = self.summary.fog.take();
        self.summary = RadiationSummary {
            calls: self.calls,
            bundles: sol.bundles,
            bundles_total: self.bundles_total,
            interval,
            seconds: self.seconds,
            share: if elapsed > 0.0 {
                (self.seconds / elapsed).min(1.0)
            } else {
                0.0
            },
            cells: self.cell.len(),
            walls: (0..ng)
                .filter(|&g| ar[g] > 0.0)
                .map(|g| RadiationWall {
                    name: self.groups[g].clone(),
                    net: net[g],
                    area: ar[g],
                    temperature: tm[g] / ar[g],
                })
                .collect(),
            gas,
            escaped: sol.escaped,
            relative_error: rel,
            mean_error: self.mean_error,
            ledger_closed: closed,
            in_mean: self.in_mean,
            change: self.change,
            imbalance: self.imbalance,
            settled: self.calls >= self.since + u64::from(self.section.average).max(2)
                && self.change < self.section.tolerance
                && self.imbalance < self.section.balance,
            rest_mean: self.rest_mean,
            scale: self.scale,
            scale_spread: self.scale_spread.iter().fold(0.0, |m: f64, x| m.max(*x)),
            out_mean: self.out_mean,
            spectral: self
                .wsgg
                .as_ref()
                .map(|(m, x, k)| match &self.local {
                    // the local composition: the means over the cells, the
                    // ranges and counters in `local`
                    Some((mixes, rec)) => {
                        let n = mixes.len().max(1) as f64;
                        let pa = mixes.iter().map(Mixture::partial_pressure).sum::<f64>() / n;
                        RadiationGas {
                            model: "wsgg".into(),
                            coefficients: m.name.clone(),
                            source: m.source.clone(),
                            gases: m.gases(),
                            ratio: 0.5 * (rec.ratio[0] + rec.ratio[1]),
                            partial_pressure: pa,
                            absorption: Vec::new(),
                            local: Some(rec.clone()),
                        }
                    }
                    None => RadiationGas {
                        model: "wsgg".into(),
                        coefficients: m.name.clone(),
                        source: m.source.clone(),
                        gases: m.gases(),
                        ratio: x.ratio(),
                        partial_pressure: x.partial_pressure(),
                        absorption: k.clone(),
                        local: None,
                    },
                })
                .or_else(|| {
                    self.kdist.as_ref().map(|k| RadiationGas {
                        model: if k.model == GasModel::Fsck {
                            "fsck".into()
                        } else {
                            "slw".into()
                        },
                        coefficients: k.file.clone(),
                        source: format!(
                            "{} (look-ups clamped to the table so far: {})",
                            k.table.provenance, k.clamped
                        ),
                        gases: k.table.n(),
                        ratio: k.mixture.ratio(),
                        partial_pressure: k.mixture.partial_pressure(),
                        absorption: Vec::new(),
                        local: None,
                    })
                }),
            fog: None,
            device: self.device.as_ref().and_then(|d| {
                let d = d.lock().ok()?;
                Some(RadiationDevice {
                    name: foehncraft_radiation::Transport::name(&*d).to_string(),
                    launches: d.used.launches,
                    bundles: d.used.bundles,
                    seconds: d.used.seconds,
                    bytes_up: d.used.bytes_up,
                    bytes_down: d.used.bytes_down,
                })
            }),
        };
        self.summary.fog = fog_rec;
        Ok(())
    }
}

/// The record of the local composition of the radiating cells `mixes` at
/// the cell temperatures `t` (BFB-3c); `held` mass fractions were held.
fn local_record(model: &Model, mixes: &[Mixture], t: &[f64], held: u64) -> LocalComposition {
    let range = |v: &mut [f64; 2], x: f64| {
        v[0] = v[0].min(x);
        v[1] = v[1].max(x);
    };
    let empty = [f64::INFINITY, f64::NEG_INFINITY];
    let mut r = LocalComposition {
        x_h2o: empty,
        x_co2: empty,
        ratio: empty,
        ratio_range: [model.ratio.0, model.ratio.1],
        fractions_held: held,
        ..Default::default()
    };
    for (m, &tc) in mixes.iter().zip(t) {
        range(&mut r.x_h2o, m.x_h2o);
        range(&mut r.x_co2, m.x_co2);
        if m.x_h2o + m.x_co2 <= 0.0 {
            r.transparent += 1;
            continue;
        }
        let mr = m.ratio();
        if mr.is_finite() {
            range(&mut r.ratio, mr);
        }
        if mr < model.ratio.0 || mr > model.ratio.1 {
            r.ratio_held += 1;
        }
        if tc < model.temperature.0 || tc > model.temperature.1 {
            r.temperature_held += 1;
        }
    }
    // JSON has no infinities: an empty range reads 0 (a cell without CO₂
    // has an infinite ratio: it is counted as held, not in the range)
    for v in [&mut r.x_h2o, &mut r.x_co2, &mut r.ratio] {
        for x in v.iter_mut() {
            if !x.is_finite() {
                *x = 0.0;
            }
        }
    }
    r
}

/// The radiation of a case without solid regions (BFB-3a, D460): the
/// coupling on the flow's own mesh, which the energy equation of the flow
/// solves on (a conjugate case keeps its coupling in the energy view).
pub struct OwnMesh {
    /// The coupling (radiation mesh, running mean, controller).
    pub(crate) coupling: Coupling,
    mesh: Mesh,
    geo: Geometry,
}

impl OwnMesh {
    /// Attaches `[radiation]` of a case without solid regions to the flow
    /// `fl`, whose scalars hold the energy equation on `mesh` (no-op
    /// without `[radiation]` or for a conjugate case).
    pub(crate) fn attach(
        fl: &mut crate::simplec::Flow,
        case: &FlowCase,
        mesh: &Mesh,
        geo: &Geometry,
    ) -> Result<()> {
        if case.radiation.is_none() || case.fluid_view.is_some() {
            return Ok(());
        }
        let t0 = vec![0.0; mesh.n_cells];
        let (mat_cell, regions, _) = fl
            .scalars
            .as_ref()
            .and_then(|s| s.energy_cell_materials(&t0))
            .ok_or_else(|| err("[radiation] needs the energy equation ([energy])".into()))?;
        fl.radiation = Coupling::build(case, mesh, &mat_cell, &regions)?.map(|coupling| {
            Box::new(Self {
                coupling,
                mesh: mesh.clone(),
                geo: geo.clone(),
            })
        });
        Ok(())
    }

    /// Before an energy solve of `fl`: [`Coupling::update`] on the flow's
    /// own mesh.
    pub(crate) fn update(&mut self, fl: &mut crate::simplec::Flow) -> Result<()> {
        self.coupling.update(fl, &self.mesh, &self.geo)
    }
}

/// The change of the emission since the last call, summed with its sign
/// within blocks of neighbouring cells (and of neighbouring faces of one
/// wall group) and without it over the blocks. A block holds about √n of
/// the n cells (faces) of its group, consecutive in the mesh order, so the
/// random cell-by-cell noise of a call cancels within a block (it falls as
/// n^(-1/4) against the sum of |change| per cell), while a field that
/// moves over more than a block, such as a front, counts in full.
fn moved_by_blocks(
    cell: &[f64],
    cell_then: &[f64],
    face: &[f64],
    face_then: &[f64],
    face_group: impl Iterator<Item = usize> + Clone,
    groups: usize,
) -> f64 {
    let block = |n: usize| ((n as f64).sqrt().ceil() as usize).max(1);
    let mut total = 0.0;
    let b = block(cell.len());
    for (now, then) in cell.chunks(b).zip(cell_then.chunks(b)) {
        total += now.iter().zip(then).map(|(a, b)| a - b).sum::<f64>().abs();
    }
    let mut count = vec![0usize; groups];
    for g in face_group.clone() {
        count[g] += 1;
    }
    let size: Vec<usize> = count.iter().map(|&n| block(n)).collect();
    let mut sum = vec![0.0f64; groups];
    let mut filled = vec![0usize; groups];
    for ((a, b), g) in face.iter().zip(face_then).zip(face_group) {
        sum[g] += a - b;
        filled[g] += 1;
        if filled[g] == size[g] {
            total += sum[g].abs();
            sum[g] = 0.0;
            filled[g] = 0;
        }
    }
    total + sum.iter().map(|s| s.abs()).sum::<f64>()
}
