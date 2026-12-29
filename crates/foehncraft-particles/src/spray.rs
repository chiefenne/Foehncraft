//! The parcels and their tracking through the mesh.

use crate::config::{BoundaryMode, Dispersion, Injector, Penetration, SpraySection};
use crate::coupling::{CellSources, Record, StepBooks};
use crate::datum::{Crossing, Datum, DatumTally, Moments, Shape, Surface, plane_crossing};
use crate::dense::Deposit;
use crate::equilibrium::{SurfacePoint, SurfaceTable};
use anyhow::{Result, bail};
use foehncraft_core::Real;
use foehncraft_core::rng::{self, stream};
use foehncraft_kernels::breakup as brk;
use foehncraft_kernels::distortion as cdm;
use foehncraft_kernels::evaporation::{self as evap, EvapInput, EvapStep};
use foehncraft_kernels::particle::{
    HeatInput, ParcelInput, drag_correction, eddy_times, heat_step_nu, nusselt, parcel_step_drag,
};
use foehncraft_mesh::geometry::Geometry;
use foehncraft_mesh::locate::{Locator, Position, TrackEnd, WalkEnd, step_limit};
use foehncraft_mesh::mesh::Mesh;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

mod fast;
mod steady;
use crate::spreading::{SpreadGas, Spreading};
pub use fast::{Begun, FastMesh, Round, Tracks};
pub use steady::{MomentumFlows, StreamBooks, StreamPass, Streams};

/// The gas at a point: what the parcel step needs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GasState {
    /// Velocity (m/s).
    pub u: [f64; 3],
    /// Density (kg/m³).
    pub rho: f64,
    /// Dynamic viscosity (Pa s).
    pub mu: f64,
    /// Temperature (K); NaN without an energy equation (no heat exchange).
    pub t: f64,
    /// Specific heat at constant pressure (J/(kg K)).
    pub cp: f64,
    /// Thermal conductivity (W/(m K)); zero: no heat exchange.
    pub k: f64,
    /// Turbulent kinetic energy (m²/s²); zero: no turbulent dispersion.
    pub tke: f64,
    /// Its dissipation rate ε (m²/s³).
    pub eps: f64,
    /// Mass fraction of the liquid's vapour in the gas (SP5); NaN without
    /// the vapour species (no evaporation).
    pub y_v: f64,
    /// Thermodynamic pressure p₀ (Pa).
    pub p0: f64,
    /// Molar mass of the gas without the vapour (kg/mol).
    pub m_gas: f64,
    /// Diffusivity of the vapour in the gas (m²/s).
    pub diff: f64,
    /// The share of the volume the gas fills (1: a dilute flow; a dense
    /// flow takes its drag and its transfer from it, `[spray.dense]`).
    pub void: f64,
}

impl GasState {
    /// A gas without temperature: the parcels keep theirs (no heat
    /// exchange).
    pub fn isothermal(u: [f64; 3], rho: f64, mu: f64) -> Self {
        Self {
            u,
            rho,
            mu,
            t: f64::NAN,
            cp: 1006.0,
            k: 0.0,
            tke: 0.0,
            eps: 0.0,
            y_v: f64::NAN,
            p0: 101_325.0,
            m_gas: 0.028_965,
            diff: 0.0,
            void: 1.0,
        }
    }

    /// True when the gas carries the vapour of the liquid (evaporation).
    pub fn has_vapour(&self) -> bool {
        self.y_v.is_finite() && self.diff > 0.0 && self.p0 > 0.0 && self.has_heat()
    }

    /// True when the gas exchanges heat with the parcels.
    pub fn has_heat(&self) -> bool {
        self.t.is_finite() && self.k > 0.0 && self.cp > 0.0
    }
}

/// The vapour of the liquid (SP4, SP5): its molar mass and the NASA-7
/// polynomials of the species data, for the latent heat L(T) = h_v(T) −
/// c_l T + const (Kirchhoff's law with the latent heat of the case at one
/// temperature) and the specific heat of the vapour.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vapour {
    /// The species of the data file.
    pub species: foehncraft_kernels::species::Species,
}

impl Vapour {
    /// Water vapour with the NASA-7 data of GRI-Mech 3.0 (the `H2O` of the
    /// species data of the flow solver), for tests and tools without the
    /// data file.
    pub fn water() -> Self {
        Self {
            species: foehncraft_kernels::species::Species {
                molar_mass: 0.018_015_28,
                t_range: [200.0, 1000.0, 3500.0],
                low: [
                    4.19864056,
                    -0.0020364341,
                    6.52040211e-06,
                    -5.48797062e-09,
                    1.77197817e-12,
                    -30293.7267,
                    -0.849032208,
                ],
                high: [
                    3.03399249,
                    0.00217691804,
                    -1.64072518e-07,
                    -9.7041987e-11,
                    1.68200992e-14,
                    -30004.2971,
                    4.9667701,
                ],
                well_depth: 572.4,
                diameter: 2.605,
                dipole: 1.844,
                geometry: 2,
            },
        }
    }

    /// Enthalpy of the vapour (J/kg, the reference of the species data).
    pub fn h(&self, t: f64) -> f64 {
        foehncraft_kernels::species::R * t * self.species.h_over_rt(t) / self.species.molar_mass
    }

    /// Specific heat of the vapour (J/(kg K)).
    pub fn cp(&self, t: f64) -> f64 {
        self.species.cp(t)
    }
}

/// The eddy a parcel is in (eddy-lifetime dispersion, D243): the
/// fluctuation of the gas velocity it sees, the time left until it enters
/// the next eddy, and the number of eddies it has entered (the event word
/// of its random numbers, stream `SPRAY_DISPERSION`, D121).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Eddy {
    /// Fluctuation of the gas velocity (m/s).
    pub u: [f64; 3],
    /// Time left in the eddy (s); zero or less: a new eddy at the next
    /// sub-step.
    pub left: f64,
    /// Eddies entered so far.
    pub n: u64,
    /// The part of the parcel's velocity its eddy has given it since the
    /// parcel entered it (m/s; D330): it relaxes from zero towards `u`
    /// with the drag of each sub-step, v′ ← u′ + (v′ − u′) e^{−δt/τ}.
    #[serde(default)]
    pub v: [f64; 3],
}

/// The response of a parcel to its eddy over a sub-step of length `dt`
/// with the relaxation time `tau` (D330, [`Eddy::v`]).
fn relax_response(e: &mut Eddy, dt: f64, tau: f64) {
    let f = (-(dt / tau)).exp_of();
    for k in 0..3 {
        e.v[k] = e.u[k] + (e.v[k] - e.u[k]) * f;
    }
}

/// The breakup state of a parcel (SP6, D300 to D305).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BreakupState {
    /// TAB distortion y of the drops (dynamic drag, D303).
    pub y: f64,
    /// Its rate ẏ (1/s).
    pub ydot: f64,
    /// A blob: the radius its Kelvin-Helmholtz stripping has reached, over
    /// its radius (1: nothing stripped since the last child, D302). The
    /// stripped liquid stays in the blob until it leaves as a child parcel,
    /// so the mass of every parcel is exact at all times.
    pub kh: f64,
    /// Time the Rayleigh-Taylor wave has grown on the drops (s).
    pub rt: f64,
    /// Child parcels shed so far.
    pub kids: u32,
    /// Still an injected blob (sheds child parcels).
    pub blob: bool,
    /// Liquid of the parcel when it was injected or shed (kg).
    pub m0: f64,
    /// A blob: its speed from the hole (m/s), which sets the turbulence it
    /// brings out of the nozzle (KH-ACT, D307).
    #[serde(default)]
    pub u0: f64,
}

impl Default for BreakupState {
    fn default() -> Self {
        Self {
            y: 0.0,
            ydot: 0.0,
            kh: 1.0,
            rt: 0.0,
            kids: 0,
            blob: false,
            m0: 0.0,
            u0: 0.0,
        }
    }
}

/// The largest index of a child parcel of one blob (15 bits of the
/// identity, D302).
const MAX_KIDS: u32 = (1 << 15) - 1;
/// The largest injection index of an injector with breakup (32 bits).
const MAX_INJECTED_WITH_BREAKUP: u64 = 1 << 32;

/// The identity of child `j` (from 1) of the parcel `id` (D302): injector in
/// the top 16 bits, bit 47 set, the child index in bits 32 to 46 and the
/// injection index in the low 32.
pub fn child_id(id: u64, j: u32) -> u64 {
    (id & !((1u64 << 48) - 1)) | (1u64 << 47) | ((j as u64) << 32) | (id & 0xFFFF_FFFF)
}

/// The gas field seen by the parcels (one-way coupling in SP1).
pub trait Gas: Sync {
    /// The gas state at `x`, a point of cell `cell`.
    fn at(&self, cell: usize, x: [f64; 3]) -> GasState;
}

/// What a boundary of the mesh does to a parcel (the case's choice, resolved
/// per boundary of the mesh).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoundaryRule {
    /// The mode.
    pub mode: BoundaryMode,
    /// Restitution of the normal velocity.
    pub e_normal: f64,
    /// Restitution of the tangential velocity.
    pub e_tangential: f64,
}

/// The mesh with its geometry and the point locator.
#[derive(Clone, Copy)]
pub struct Env<'a> {
    /// The mesh.
    pub mesh: &'a Mesh,
    /// Its geometry.
    pub geo: &'a Geometry,
    /// Point location and tracking.
    pub loc: &'a Locator<'a>,
}

/// The wet solid of one particle of a `[spray.wet_solid]` parcel (sugar
/// drying, variant A): the masses per particle (kg).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Wet {
    /// Solid core (a crystal).
    pub core: f64,
    /// Film water.
    pub water: f64,
    /// Solid dissolved in the film.
    pub dissolved: f64,
    /// Feed outer diameter (m) of the shrinkage curve.
    #[serde(default)]
    pub d0: f64,
}

impl Wet {
    /// The kernel state at the temperature `t`.
    pub fn state(&self, t: f64) -> foehncraft_kernels::wet_particle::WetState {
        foehncraft_kernels::wet_particle::WetState {
            core: self.core,
            water: self.water,
            dissolved: self.dissolved,
            t,
            d0: self.d0,
        }
    }

    /// From the kernel state.
    pub fn of(s: &foehncraft_kernels::wet_particle::WetState) -> Self {
        Self {
            core: s.core,
            water: s.water,
            dissolved: s.dissolved,
            d0: s.d0,
        }
    }

    /// Mass of one particle (kg).
    pub fn mass(&self) -> f64 {
        self.core + self.water + self.dissolved
    }
}

/// The parcels in structure-of-arrays form (D47). A parcel stands for
/// `count` identical droplets.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Parcels {
    /// Identity: injector index in the top 16 bits, injection index in the
    /// low 48 (independent of any partition, D117).
    pub id: Vec<u64>,
    /// Position (m).
    pub x: Vec<[f64; 3]>,
    /// Velocity (m/s).
    pub v: Vec<[f64; 3]>,
    /// Droplet diameter (m).
    pub d: Vec<f64>,
    /// Number of droplets the parcel stands for.
    pub count: Vec<f64>,
    /// Time of injection (s).
    pub born: Vec<f64>,
    /// Droplet temperature (K); empty in restart files written before
    /// SP2b (filled with the injection temperature on restore).
    #[serde(default)]
    pub temp: Vec<f64>,
    /// The eddy each parcel is in (turbulent dispersion, D243); empty in
    /// restart files written before SP2c (every parcel starts a new eddy).
    #[serde(default)]
    pub eddy: Vec<Eddy>,
    /// The breakup state (SP6); empty in restart files written before SP6
    /// (every parcel then starts undistorted, as a drop).
    #[serde(default)]
    pub brk: Vec<BreakupState>,
    /// The wet solid of each particle (`[spray.wet_solid]`); zero for
    /// droplets, empty in restart files written before it.
    #[serde(default)]
    pub wet: Vec<Wet>,
    /// Cell that holds the parcel (rebuilt from the position on a restart).
    #[serde(skip)]
    pub cell: Vec<u32>,
}

impl Parcels {
    /// Number of parcels.
    pub fn len(&self) -> usize {
        self.id.len()
    }

    /// True without parcels.
    pub fn is_empty(&self) -> bool {
        self.id.is_empty()
    }

    /// Keeps the parcels for which `keep(index)` holds, in their order.
    pub(crate) fn retain(&mut self, keep: impl Fn(usize) -> bool) {
        fn sieve<T: Copy>(v: &mut Vec<T>, keep: &dyn Fn(usize) -> bool) {
            if v.is_empty() {
                return;
            }
            let mut i = 0;
            v.retain(|_| {
                let k = keep(i);
                i += 1;
                k
            });
        }
        sieve(&mut self.id, &keep);
        sieve(&mut self.x, &keep);
        sieve(&mut self.v, &keep);
        sieve(&mut self.d, &keep);
        sieve(&mut self.count, &keep);
        sieve(&mut self.born, &keep);
        sieve(&mut self.temp, &keep);
        sieve(&mut self.eddy, &keep);
        sieve(&mut self.brk, &keep);
        sieve(&mut self.wet, &keep);
        sieve(&mut self.cell, &keep);
    }

    fn push(&mut self, p: &One) {
        self.id.push(p.id);
        self.x.push(p.x);
        self.v.push(p.v);
        self.d.push(p.d);
        self.count.push(p.count);
        self.born.push(p.born);
        self.temp.push(p.temp);
        self.eddy.push(p.eddy);
        self.brk.push(p.brk);
        self.wet.push(p.wet);
        self.cell.push(p.cell as u32);
    }

    fn get(&self, i: usize) -> One {
        One {
            id: self.id[i],
            x: self.x[i],
            v: self.v[i],
            d: self.d[i],
            count: self.count[i],
            born: self.born[i],
            temp: self.temp[i],
            eddy: self.eddy[i],
            brk: self.brk[i],
            wet: self.wet.get(i).copied().unwrap_or_default(),
            cell: self.cell[i] as usize,
            face: None,
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct One {
    id: u64,
    x: [f64; 3],
    v: [f64; 3],
    d: f64,
    count: f64,
    born: f64,
    temp: f64,
    eddy: Eddy,
    brk: BreakupState,
    /// The wet solid per particle (`[spray.wet_solid]`).
    wet: Wet,
    cell: usize,
    /// Where the walk stands when the parcel was stopped on an interior
    /// face (two-way tracking): the tetrahedron of the next cell.
    face: Option<Position>,
}

/// How the tracking of one parcel ended in one time step.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Fate {
    /// Still in the flow.
    Active,
    /// Stuck on a boundary face.
    Stuck(usize),
    /// Left through a boundary face.
    Escaped(usize),
    /// Not tracked any further: the walk failed or needed too many sub-steps.
    Lost,
    /// Evaporated completely (SP5).
    Evaporated,
}

struct Outcome {
    p: One,
    fate: Fate,
    rebounds: u64,
    substeps: u64,
    cross: Vec<Crossing>,
    /// The exchange records (two-way coupling), in sub-step order.
    records: Vec<Record>,
    /// Impulse of the weight over the step (kg m/s).
    weight: [f64; 3],
    /// Impulse of the walls (rebounds, mirrors).
    walls: [f64; 3],
    /// Wet solids: the hits of boundaries in the step (boundary, parcel
    /// mass, sticky at the hit).
    hits: Vec<(u32, f64, bool)>,
    /// Time the parcel was followed (s).
    used: f64,
    /// Liquid the parcel lost to vapour over the step (kg, its own change;
    /// negative: condensation).
    vapour: f64,
    /// The path (steady streams with [`TrackOpts::paths`]): the state at
    /// the start of every sub-step and at the end.
    path: Vec<PathPoint>,
    /// The child parcels the parcel shed in the step (SP6), each tracked
    /// from its birth to the end of the step.
    kids: Vec<Outcome>,
    /// Rayleigh-Taylor breakups of the parcel in the step.
    rt_breakups: u64,
    /// Child parcels the parcel shed in the step.
    kids_shed: u64,
    /// Of them, those the nozzle turbulence or the cavitation stripped
    /// (KH-ACT, D307).
    act_kids: u64,
    /// Eddies held to the end of the step because the parcel had entered
    /// [`MAX_EDDIES_PER_STEP`] in it.
    held_eddies: u64,
    /// Tracked by the single-source kernel (`spray/fast.rs`), not by
    /// [`Spray::track`].
    kernel: bool,
}

/// The most eddies a parcel enters in one time step (transient passes;
/// D243, D330). Beyond it the eddy lasts to the end of the step, as in a
/// code that samples the eddy once per step. Where the gas is turbulent
/// an eddy lasts about a step or longer and the limit is never reached;
/// where k is nearly zero (in a spray that has damped its gas turbulence,
/// D330) the crossing time l_e/|w| tends to zero, and without the limit
/// every eddy would end a sub-step and the parcels would spend
/// `max_substeps` each. Such eddies are negligible: their velocity is of
/// the order √k. Counted in [`Tally::held_eddies`].
pub const MAX_EDDIES_PER_STEP: u64 = 32;

/// Sub-steps the parcels of one two-way pass may spend in parcels that use
/// up `max_substeps`, before the pass gives up ([`Runaway`]).
const RUNAWAY_SUBSTEPS: usize = 10_000_000;

/// The error of a two-way pass in which many parcels used up
/// `max_substeps`: gas and drops drive each other to speeds that no sub-step
/// follows. Without it every parcel spends its sub-steps, and the run seems
/// to hang.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Runaway {
    /// Parcels that used up their sub-steps when the pass gave up.
    pub parcels: usize,
    /// `[spray] max_substeps`.
    pub max_substeps: usize,
}

impl std::fmt::Display for Runaway {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "gas and drops diverge: {} parcels needed more than {} sub-steps ([spray] \
             max_substeps) in one time step; take a shorter time step, a larger \
             [spray.coupling] spreading_radius or a breakup that leaves larger drops",
            self.parcels, self.max_substeps
        )
    }
}

impl std::error::Error for Runaway {}

/// Counts the parcels of a pass that used up their sub-steps.
struct Exhausted {
    seen: std::sync::atomic::AtomicUsize,
    /// Parcels at which the pass gives up; `None`: never (one-way coupling,
    /// where the parcels do not act on the gas).
    most: Option<usize>,
    max_substeps: usize,
}

impl Exhausted {
    fn new(cfg: &SpraySection) -> Self {
        let max_substeps = cfg.max_substeps;
        Self {
            seen: std::sync::atomic::AtomicUsize::new(0),
            most: (cfg.coupling.two_way())
                .then(|| RUNAWAY_SUBSTEPS.div_ceil(max_substeps.max(1)).max(100)),
            max_substeps,
        }
    }

    /// Passes `o` on, or gives up. Whether a pass gives up does not depend
    /// on the order of the parcels.
    fn check(&self, o: Outcome) -> Result<Outcome> {
        if let Some(most) = self.most
            && o.fate == Fate::Lost
            && o.substeps as usize > self.max_substeps
            && self.seen.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1 >= most
        {
            return Err(anyhow::Error::new(Runaway {
                parcels: most,
                max_substeps: self.max_substeps,
            }));
        }
        Ok(o)
    }
}

impl Outcome {
    /// The outcome and those of its children, in order.
    fn flatten(mut self, out: &mut Vec<Outcome>) {
        let kids = std::mem::take(&mut self.kids);
        out.push(self);
        for k in kids {
            k.flatten(out);
        }
    }
}

/// A point of the path of a stream (steady mode, D260).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PathPoint {
    /// Time since the start of the stream (s).
    pub(crate) t: f64,
    pub(crate) x: [f64; 3],
    pub(crate) v: [f64; 3],
    pub(crate) temp: f64,
}

/// The state at the start of a sub-step that the breakup of its end needs.
#[derive(Debug, Clone, Copy)]
struct Pending {
    /// Time left in the step at the start of the sub-step (s).
    left: f64,
    /// Slip speed |u − v| (m/s).
    u: f64,
    /// Gas density (kg/m³).
    rho_g: f64,
    /// Response time of the drag (s).
    tau: f64,
}

/// How [`Spray::track`] follows a parcel.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct TrackOpts {
    /// Keep the path.
    pub(crate) paths: bool,
    /// A steady stream (D260): the slope of a record is the local one of
    /// its visit of the cell, m (1 − Π e) over the sub-steps of the visit
    /// ([`crate::coupling::set_slopes_local`]).
    pub(crate) steady: bool,
}

/// Mass and parcel counts, per boundary and in total (kg, parcels).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Tally {
    /// Parcels released.
    pub injected_parcels: u64,
    /// Liquid mass released (kg).
    pub injected_mass: f64,
    /// Liquid mass stuck on each boundary of the mesh (kg).
    pub deposited_mass: Vec<f64>,
    /// Liquid mass that left through each boundary of the mesh (kg).
    pub escaped_mass: Vec<f64>,
    /// Parcels stuck or escaped per boundary of the mesh.
    pub boundary_parcels: Vec<u64>,
    /// Liquid mass of parcels that were lost (kg).
    pub lost_mass: f64,
    /// Parcels lost.
    pub lost_parcels: u64,
    /// Bounces off boundaries.
    pub rebounds: u64,
    /// Sub-steps of all parcels.
    pub substeps: u64,
    /// Liquid mass that evaporated (kg; net of condensation, SP5).
    #[serde(default)]
    pub evaporated_mass: f64,
    /// Parcels that evaporated completely.
    #[serde(default)]
    pub evaporated_parcels: u64,
    /// Child parcels shed by the blobs (SP6).
    #[serde(default)]
    pub child_parcels: u64,
    /// Breakup events of drops in place: Rayleigh-Taylor breakups (SP6).
    #[serde(default)]
    pub rt_breakups: u64,
    /// Child parcels the nozzle turbulence or the cavitation stripped off
    /// the blobs (KH-ACT, D307); the rest the Kelvin-Helmholtz waves did.
    #[serde(default)]
    pub act_children: u64,
    /// Parcels at or above the critical mixing temperature of their
    /// surface at the end of the last step (Peng-Robinson surface, D314:
    /// no latent heat, diffusive mixing); a health number, not a total.
    #[serde(default)]
    pub critical_parcels: u64,
    /// Eddies held to the end of their step because the parcel had already
    /// entered [`MAX_EDDIES_PER_STEP`] in it (a safety net, counted; zero
    /// in a gas with developed turbulence).
    #[serde(default)]
    pub held_eddies: u64,
    /// Their liquid mass (kg).
    #[serde(default)]
    pub critical_mass: f64,
    /// Accepted colliding parcel pairs (D331).
    #[serde(default)]
    pub collisions: u64,
    /// Of them, coalescences.
    #[serde(default)]
    pub coalescences: u64,
    /// Drop collisions (each pair is the drop count of its collector).
    #[serde(default)]
    pub drop_collisions: f64,
    /// Parcels taken up completely by coalescence.
    #[serde(default)]
    pub merged_parcels: u64,
    /// Cell steps whose candidate pairs were capped (a health number).
    #[serde(default)]
    pub collision_capped_cells: u64,
    /// Parcels handed over by the fog (fog track C3, D400); also the
    /// injection index of the next one.
    #[serde(default)]
    pub fog_parcels: u64,
    /// Liquid mass they carried at the handover (kg).
    #[serde(default)]
    pub fog_mass: f64,
    /// Wet solids (`[spray.wet_solid]`): per boundary of the mesh, what
    /// left or stuck there and the hits of its walls; empty for droplets.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub wet: Vec<WetBook>,
}

/// The book of the wet solids at one boundary (sugar drying, variant A).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct WetBook {
    /// Dry solid (core and dissolved) that left or stuck here (kg).
    pub solids_kg: f64,
    /// Film water that left or stuck with it (kg).
    pub water_kg: f64,
    /// Σ m T of the particles that left or stuck (kg K).
    pub mass_temperature: f64,
    /// Mass of the particles that were sticky when they left or stuck (kg).
    pub sticky_kg: f64,
    /// Mass of all particle hits of the boundary (kg; a parcel that
    /// rebounds counts at every hit).
    pub hits_kg: f64,
    /// Of them, the mass of the hits of sticky particles (kg): the wall
    /// deposit risk (A4).
    pub sticky_hits_kg: f64,
    /// Mass of the particles that stuck here (kg): a `stick` boundary, or
    /// the wall capture of `[spray.wet_solid]` on a `rebound` wall.
    #[serde(default)]
    pub deposited_kg: f64,
}

/// The injector slot of the identities of the parcels the fog hands over
/// (fog track C3, D400): no injector of a case reaches it.
pub const FOG_INJECTOR: u64 = 0xFFFF;

/// The injector slot of the identities of the parcels of `[[spray.fill]]`.
pub const FILL_INJECTOR: u64 = 0xFFFE;

/// The box around the mesh points of cell `c`.
fn cell_box(m: &Mesh, c: usize) -> ([f64; 3], [f64; 3]) {
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for &k in &m.cell_faces[m.cell_ptr[c] as usize..m.cell_ptr[c + 1] as usize] {
        for &q in m.face(foehncraft_kernels::unpack_face(k).0) {
            for i in 0..3 {
                lo[i] = lo[i].min(m.points[q as usize][i]);
                hi[i] = hi[i].max(m.points[q as usize][i]);
            }
        }
    }
    (lo, hi)
}

/// The diameter and the liquid mass of a parcel of `count` droplets that
/// takes over `mass` kg of the fog's liquid at the liquid density `rho_p`
/// (fog track C3, D400): the mass is that of the diameter, to the bit the
/// one the parcel carries.
pub fn fog_parcel(mass: f64, count: f64, rho_p: f64) -> (f64, f64) {
    let d = (6.0 * mass / (std::f64::consts::PI * rho_p * count)).cbrt();
    (d, mass_of(d, count, rho_p))
}

/// Droplets of one quadrature node of the fog in one cell, handed over to
/// a parcel (fog track C3, D400).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FogDrops {
    /// The cell.
    pub cell: u32,
    /// Number of droplets.
    pub count: f64,
    /// Their liquid mass (kg).
    pub mass: f64,
    /// Velocity (m/s): the gas's.
    pub v: [f64; 3],
    /// Temperature (K): the gas's.
    pub temp: f64,
}

/// The books of one handover of the fog (fog track C3, D400).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct FogBooks {
    /// Parcels made.
    pub parcels: u64,
    /// Liquid mass (kg).
    pub mass: f64,
    /// Momentum (kg m/s).
    pub momentum: [f64; 3],
    /// Enthalpy Σ m c_l T (J, the liquid at 0 K).
    pub enthalpy: f64,
}

/// The parcels released in a step, booked when the pass is committed.
#[derive(Default)]
struct Release {
    fresh: Vec<One>,
    masses: Vec<f64>,
    released: Vec<u64>,
}

/// One parcel pass (D247): the parcels at the end of the step and their
/// exchange records, not yet committed ([`Spray::pass`], [`Spray::commit`]).
pub struct Pass {
    release: Release,
    outcomes: Vec<Outcome>,
    /// The sorted per-cell sums of the exchange records (two-way coupling;
    /// empty one way).
    pub sources: CellSources,
    /// The impulse of the parcels on the mirror planes the spreading
    /// reflects at (kg m/s; D316): what they give up and no gas cell
    /// receives. Zero without spreading.
    pub plane_impulse: [f64; 3],
    /// The gas of the cells the parcels met (a dense flow).
    local: Option<crate::spreading::LocalGas>,
    /// End of the step (s).
    pub t1: f64,
    /// Length of the step (s).
    pub dt: f64,
}

impl Pass {
    /// The exchange records of the pass, parcel by parcel.
    pub fn records(&self) -> impl Iterator<Item = &Record> {
        self.outcomes.iter().flat_map(|o| o.records.iter())
    }

    /// Sub-steps of all parcels in the pass.
    pub fn substeps(&self) -> u64 {
        self.outcomes.iter().map(|o| o.substeps).sum()
    }

    /// Parcels of the pass that the single-source tracking kernel followed
    /// (GPU plan G8), and all parcels of the pass.
    pub fn kernel_parcels(&self) -> (u64, u64) {
        (
            self.outcomes.iter().filter(|o| o.kernel).count() as u64,
            self.outcomes.len() as u64,
        )
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct InjectorState {
    name: String,
    released: u64,
}

/// The sprays of a run.
pub struct Spray {
    cfg: SpraySection,
    rules: Vec<BoundaryRule>,
    boundary_names: Vec<String>,
    gravity: [f64; 3],
    injectors: Vec<InjectorState>,
    /// The parcels now in the flow.
    pub parcels: Parcels,
    /// The running totals.
    pub tally: Tally,
    /// Time of the last advance (s).
    pub time: f64,
    /// The datums the parcels report to (D262).
    datums: Vec<Datum>,
    /// Running sums of each datum (aligned with the datums; volumes keep
    /// empty ones).
    pub datum_tally: Vec<DatumTally>,
    /// A two-dimensional case in the x-y plane: the eddies have no z
    /// component (D243).
    planar: bool,
    /// The vapour of the liquid (evaporation, SP5).
    vapour: Option<Vapour>,
    /// The Peng-Robinson surface states over the droplet temperature at
    /// p₀ (`equilibrium = "peng-robinson"`, D311), from
    /// [`Spray::set_surface_pressure`].
    surface: Option<SurfaceTable>,
    /// The Peng-Robinson mixture of the fuel and the ambient gases with the
    /// ambient mole fractions (index 0 unused) for the real-fluid film
    /// (D313), from [`Spray::set_surface_pressure`].
    dense: Option<(
        foehncraft_kernels::realfluid::Mixture,
        [f64; foehncraft_kernels::realfluid::MAX],
    )>,
    /// The carrier gas of the film (the species without the vapour and
    /// their mass fractions, Σ = 1) for `film = "one-third"` (D321); empty:
    /// the far-field properties.
    carrier: Vec<(foehncraft_kernels::species::Species, f64)>,
    /// The vapour and the carrier gases as the kernels take the film
    /// ([`evap::film_properties`]), and the mass fractions of the carrier
    /// gases at their places (the first is not read).
    film_gases: Vec<foehncraft_kernels::species::Species>,
    /// See `film_gases`.
    film_y: Vec<f64>,
    /// The vapour penetration per injector of the last gas the flow gave
    /// (`[spray.ecn]`, D315), from [`Spray::set_vapour_penetration`].
    vapour_penetration: Vec<Option<f64>>,
    /// Per injector the mirror boundaries through its axis, with their
    /// names ([`axis_mirrors`]): the ECN projection adds the mirror images.
    ecn_mirrors: Vec<Vec<(String, MirrorPlane)>>,
    /// The tables of `[spray.wet_solid]` in the kernel's form.
    wet_tables: crate::config::WetTables,
    /// The weights of the spreading of the exchange (D316), kept while the
    /// mesh does not change.
    spreading: std::sync::Mutex<Option<std::sync::Arc<Spreading>>>,
    /// The weights of the solids share of a dense flow, kept while the mesh
    /// does not change.
    deposit: std::sync::Mutex<Option<std::sync::Arc<Deposit>>>,
    /// The mesh arrays of the tracking kernel (`spray/fast.rs`), kept
    /// while the mesh does not change.
    fast: std::sync::Mutex<Option<std::sync::Arc<fast::FastMesh>>>,
    /// Exchange records per parcel for the next pass of the tracking
    /// kernel on a device ([`Begun::records`]).
    fast_records: std::sync::atomic::AtomicUsize,
    /// Eddies per parcel of the first round of the next pass on a device
    /// (turbulent dispersion).
    fast_eddies: std::sync::atomic::AtomicUsize,
}

/// What `state()` writes and `restore()` reads (restart, D42).
#[derive(Serialize, Deserialize)]
struct Saved {
    format: String,
    version: u32,
    time: f64,
    injectors: Vec<InjectorState>,
    parcels: Parcels,
    tally: Tally,
    /// The sums of the datums (SP1b); absent in files of SP1.
    #[serde(default)]
    datums: Vec<DatumTally>,
}

const FORMAT: &str = "foehncraft.spray-state";

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

impl Spray {
    /// The material of the wet solid parcels, `None` for droplets.
    pub fn wet_material(&self) -> Option<foehncraft_kernels::wet_particle::WetMaterial<'_>> {
        self.cfg
            .wet_solid
            .as_ref()
            .map(|w| w.material(&self.cfg.liquid, &self.wet_tables))
    }

    /// True for wet solid parcels.
    pub fn is_wet(&self) -> bool {
        self.cfg.wet_solid.is_some()
    }

    /// Mass of a parcel (kg).
    fn m_one(&self, p: &One) -> f64 {
        if self.is_wet() {
            p.count * p.wet.mass()
        } else {
            mass_of(p.d, p.count, self.cfg.liquid.density)
        }
    }

    /// Heat capacity of a parcel (J/K).
    fn c_one(&self, p: &One) -> f64 {
        match self.wet_material() {
            Some(m) => p.count * p.wet.state(p.temp).heat_capacity(&m),
            None => self.m_one(p) * self.cfg.liquid.specific_heat,
        }
    }

    /// Enthalpy of a parcel (J; the reference of the parcels: liquid and
    /// crystal at 0 K, the dissolved solid with its heat of solution).
    fn h_one(&self, p: &One) -> f64 {
        match self.wet_material() {
            Some(m) => p.count * p.wet.state(p.temp).enthalpy(&m),
            None => self.m_one(p) * self.cfg.liquid.specific_heat * p.temp,
        }
    }

    /// Mean density of a parcel's particles (kg/m³): the drag and the
    /// buoyancy take it.
    fn rho_one(&self, p: &One) -> f64 {
        if self.is_wet() && p.d > 0.0 {
            p.wet.mass() / (std::f64::consts::PI / 6.0 * p.d * p.d * p.d)
        } else {
            self.cfg.liquid.density
        }
    }

    /// The temperature of a parcel with the enthalpy `h` (J) and the state
    /// of `p` otherwise.
    fn temp_of(&self, p: &One, h: f64) -> f64 {
        match self.wet_material() {
            Some(m) => {
                let s = p.wet.state(p.temp);
                (h / p.count - s.dissolved * m.dissolution_heat) / s.heat_capacity(&m)
            }
            None => h / (self.m_one(p) * self.cfg.liquid.specific_heat),
        }
    }

    /// The feed state of one wet particle of core diameter `d` at `t` (of
    /// droplet diameter `d` for `film = "solution"`).
    fn wet_feed(&self, d: f64, t: f64, moisture: Option<f64>) -> Wet {
        let Some(w) = &self.cfg.wet_solid else {
            return Wet::default();
        };
        if w.film == crate::config::FeedFilm::Solution {
            // m ((1 − s)/ρ_w + s/ρ_s) = π d³/6
            let v = std::f64::consts::PI / 6.0 * d * d * d;
            let m =
                v / ((1.0 - w.solids) / self.cfg.liquid.density + w.solids / w.dissolved_density);
            return Wet {
                core: 0.0,
                water: (1.0 - w.solids) * m,
                dissolved: w.solids * m,
                d0: d,
            };
        }
        let core = w.core_density * std::f64::consts::PI / 6.0 * d * d * d;
        let r = match w.film {
            crate::config::FeedFilm::Saturated => {
                let ws = foehncraft_kernels::wet_particle::solubility(t);
                ws / (1.0 - ws)
            }
            crate::config::FeedFilm::Water | crate::config::FeedFilm::Solution => 0.0,
        };
        // film water x and dissolved r x with x/(core + (1 + r) x) = X_wb
        let x_wb = moisture.unwrap_or(w.moisture);
        let x = x_wb * core / (1.0 - x_wb * (1.0 + r));
        let mut f = Wet {
            core,
            water: x,
            dissolved: r * x,
            d0: 0.0,
        };
        f.d0 = self.wet_diameter(&f);
        f
    }

    /// Outer diameter of a wet particle (m).
    fn wet_diameter(&self, w: &Wet) -> f64 {
        match self.wet_material() {
            Some(m) => w.state(0.0).diameter(&m),
            None => 0.0,
        }
    }

    /// The gas of the wet kernel at a parcel of temperature `tp`.
    fn wet_gas(
        &self,
        gs: &GasState,
        tp: f64,
        re: f64,
    ) -> Option<foehncraft_kernels::wet_particle::WetGas> {
        let v = self.vapour.as_ref()?;
        if !gs.has_vapour() {
            return None;
        }
        let psat = self.saturation_pressure(tp);
        let (rho, mu, k, cp, diff, cp_v, re) = if self.film_rule() {
            let ys = evap::surface_fraction(psat, gs.p0, v.species.molar_mass, gs.m_gas);
            let [rho, mu, k, cp, diff, cp_v] = self.film_properties(gs, tp, ys);
            (rho, mu, k, cp, diff, cp_v, re * gs.mu / mu)
        } else {
            let cp_v = v.cp(0.5 * (tp + gs.t));
            (gs.rho, gs.mu, gs.k, gs.cp, gs.diff, cp_v, re)
        };
        Some(foehncraft_kernels::wet_particle::WetGas {
            tg: gs.t,
            yg: gs.y_v.clamp(0.0, 1.0 - 1e-12),
            p0: gs.p0,
            m_gas: gs.m_gas,
            re,
            pr: mu * cp / k,
            sc: mu / (rho * diff),
            rho_g: rho,
            diff,
            k_g: k,
            cp_g: cp,
            cp_v,
            model: self.cfg.evaporation.code(),
            latent: self.latent_heat(tp),
            void: if self.gunn() { gs.void } else { 1.0 },
        })
    }

    /// The wet kernel over `dt` for parcel `p` at the Reynolds number `re`.
    fn wet_of(
        &self,
        gs: &GasState,
        p: &One,
        re: f64,
        dt: f64,
    ) -> Option<foehncraft_kernels::wet_particle::WetStep> {
        let m = self.wet_material()?;
        let g = self.wet_gas(gs, p.temp, re)?;
        Some(foehncraft_kernels::wet_particle::wet_step(
            &m,
            &p.wet.state(p.temp),
            &g,
            dt,
        ))
    }
}

fn mass_of(d: f64, count: f64, rho_p: f64) -> f64 {
    count * rho_p * std::f64::consts::PI / 6.0 * d * d * d
}

/// A standard normal number from two keyed uniforms (Box and Muller 1958).
fn normal(key: [u64; 4]) -> f64 {
    let u1 = rng::uniform_keyed(key);
    let u2 = rng::uniform_keyed([key[0], key[1], key[2], key[3] + 1]);
    // 1 − u1 lies in (0, 1]
    (-2.0 * (1.0 - u1).ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

impl Spray {
    /// Marks a two-dimensional case in the x-y plane: the eddies of the
    /// dispersion get no z component.
    pub fn set_planar(&mut self, planar: bool) {
        self.planar = planar;
    }

    /// Prepares the sprays: `rules` has one entry per boundary of the mesh
    /// (`mesh.boundaries`), `gravity` is the vector of `[gravity]` (zero
    /// without it). Each injector must lie inside the mesh.
    pub fn new(
        cfg: &SpraySection,
        env: &Env,
        rules: Vec<BoundaryRule>,
        gravity: [f64; 3],
    ) -> Result<Self> {
        cfg.validate()?;
        let nb = env.mesh.boundaries.len();
        if rules.len() != nb {
            bail!("{} boundary rules for {nb} boundaries", rules.len());
        }
        for i in &cfg.injectors {
            if env.loc.locate_search(i.position).is_none() {
                bail!(
                    "[[spray.injector]] {}: the position {:?} lies outside the mesh",
                    i.name,
                    i.position
                );
            }
        }
        let ecn_mirrors: Vec<Vec<(String, MirrorPlane)>> = cfg
            .injectors
            .iter()
            .map(|i| axis_mirrors(env, &rules, i))
            .collect();
        if cfg.ecn.is_some() {
            for (i, m) in cfg.injectors.iter().zip(&ecn_mirrors) {
                let planes: Vec<MirrorPlane> = m.iter().map(|x| x.1).collect();
                let names: Vec<&str> = m.iter().map(|x| x.0.as_str()).collect();
                let refuse = || {
                    anyhow::anyhow!(
                        "[[spray.injector]] {}: the mirror boundaries {} through its axis do \
                         not tile the whole spray with their images (a sector between planes \
                         must have 180°/n), so [spray.ecn] cannot project the whole spray; \
                         give the sector sides another boundary type or leave out [spray.ecn]",
                        i.name,
                        names.join(", ")
                    )
                };
                let images = mirror_images(&planes).ok_or_else(refuse)?;
                // the images tile the spray once: no image of a point of the
                // domain (the centre of the nozzle's cell) lies in the domain
                if let Some(c) = env.loc.locate_search(i.position) {
                    let p = env.geo.cell_centroid[c];
                    if images[1..]
                        .iter()
                        .any(|g| env.loc.locate_search(g.apply(p)).is_some())
                    {
                        return Err(refuse());
                    }
                }
            }
        }
        Ok(Self {
            ecn_mirrors,
            wet_tables: cfg
                .wet_solid
                .as_ref()
                .map(|w| w.tables())
                .unwrap_or_default(),
            spreading: std::sync::Mutex::new(None),
            deposit: std::sync::Mutex::new(None),
            fast: std::sync::Mutex::new(None),
            fast_records: std::sync::atomic::AtomicUsize::new(fast::FIRST_RECORDS),
            fast_eddies: std::sync::atomic::AtomicUsize::new(fast::FIRST_EDDIES),
            cfg: cfg.clone(),
            rules,
            boundary_names: env.mesh.boundaries.iter().map(|b| b.name.clone()).collect(),
            gravity,
            injectors: cfg
                .injectors
                .iter()
                .map(|i| InjectorState {
                    name: i.name.clone(),
                    released: 0,
                })
                .collect(),
            parcels: Parcels::default(),
            planar: false,
            vapour: None,
            surface: None,
            dense: None,
            carrier: Vec::new(),
            film_gases: Vec::new(),
            film_y: Vec::new(),
            vapour_penetration: Vec::new(),
            datums: Vec::new(),
            datum_tally: Vec::new(),
            tally: Tally {
                deposited_mass: vec![0.0; nb],
                escaped_mass: vec![0.0; nb],
                boundary_parcels: vec![0; nb],
                wet: if cfg.wet_solid.is_some() {
                    vec![WetBook::default(); nb]
                } else {
                    Vec::new()
                },
                ..Default::default()
            },
            time: 0.0,
        })
    }

    /// Sets the vapour of the liquid (the species data of
    /// `[spray.liquid] vapour`): needed for the evaporation (SP5).
    pub fn set_vapour(&mut self, v: Option<Vapour>) {
        self.vapour = v;
        self.set_film();
    }

    /// The gases of the film as the kernels take them: the vapour, then
    /// the carrier gases with their mass fractions among themselves.
    fn set_film(&mut self) {
        self.film_gases.clear();
        self.film_y.clear();
        if let Some(v) = &self.vapour {
            self.film_gases.push(v.species);
            self.film_y.push(0.0);
            for (s, y) in &self.carrier {
                self.film_gases.push(*s);
                self.film_y.push(*y);
            }
        }
    }

    /// Sets the carrier gas of the film (species and mass fractions; they
    /// are normalised): the 1/3 rule takes its mixture properties from
    /// them (D321). Without a carrier the far-field properties are used.
    pub fn set_carrier(&mut self, c: Vec<(foehncraft_kernels::species::Species, f64)>) {
        let s: f64 = c.iter().map(|x| x.1.max(0.0)).sum();
        self.carrier = if s > 0.0 && c.len() < foehncraft_kernels::species::MAX_SPECIES {
            c.into_iter()
                .filter(|x| x.1 > 0.0)
                .map(|(sp, y)| (sp, y / s))
                .collect()
        } else {
            Vec::new()
        };
        self.set_film();
    }

    /// True when the evaporation takes the film properties of the 1/3
    /// rule (D321): `film = "one-third"` and a carrier gas set.
    pub fn film_rule(&self) -> bool {
        self.cfg.evaporation.film == crate::config::Film::OneThird && !self.carrier.is_empty()
    }

    /// The gas properties of the film at the droplet temperature `tp` and
    /// surface fraction `ys` in the gas `gs` by the 1/3 rule (D321): the
    /// mixture of the vapour and the carrier at T_m, Y_m (Wilke viscosity,
    /// Mathur conductivity, mass-weighted c_p), the density of the ideal
    /// gas at p₀ and the diffusivity of the vapour in the carrier
    /// (Chapman-Enskog, Blanc's law). Returns (ρ, μ, k, c_p, D, c_pv).
    ///
    /// With the Peng-Robinson surface and `film = "real-fluid"` (D313) the
    /// film is the fuel and the ambient gases of `[spray.evaporation.
    /// peng_robinson]` at T_m, p₀ and the fuel fraction Y_m, on the vapour
    /// root: ρ = ρ^ig/Z, c_p = c_p^ig + ∂(h − h^ig)/∂T, μ and k times the
    /// dense-fluid factors η/η° and λ/λ° of Chung et al. (1988) (the
    /// kinetic-theory values stay the low-pressure limit), and D times
    /// Z (ρD/(ρD)°) with the factor of Riazi and Whitson (1993) on η/η°;
    /// the vapour c_p stays that of the ideal gas, as the enthalpy books
    /// take it.
    pub fn film_properties(&self, gs: &GasState, tp: f64, ys: f64) -> [f64; 6] {
        use foehncraft_kernels::species as ks;
        let v = self
            .vapour
            .as_ref()
            .expect("film_properties needs the vapour");
        if self.dense.is_none() {
            // the ideal film: one source with the tracking kernel
            return evap::film_properties(
                &self.film_gases,
                &self.film_y,
                (gs.t, gs.y_v),
                gs.p0,
                tp,
                ys,
            );
        }
        let yg = gs.y_v.clamp(0.0, 1.0);
        let tm = tp + (gs.t - tp) / 3.0;
        let ym = (ys + (yg - ys) / 3.0).clamp(0.0, 1.0);
        let n = self.carrier.len() + 1;
        let mut sp = [v.species; ks::MAX_SPECIES];
        let mut y = [0.0; ks::MAX_SPECIES];
        y[0] = ym;
        // the carrier's mole fractions among themselves for Blanc's law
        let inv_mc: f64 = self.carrier.iter().map(|(s, yc)| yc / s.molar_mass).sum();
        let mut inv_d = 0.0;
        for (j, (s, yc)) in self.carrier.iter().enumerate() {
            sp[j + 1] = *s;
            y[j + 1] = (1.0 - ym) * yc;
            let xc = yc / s.molar_mass / inv_mc;
            inv_d += xc / ks::binary_diffusion(&v.species, s, tm, gs.p0);
        }
        let mix = ks::mixture(&sp[..n], &y[..n], tm);
        let rho = gs.p0 * mix.molar_mass / (ks::R * tm);
        let ideal = [
            rho,
            mix.viscosity,
            mix.conductivity,
            mix.cp,
            1.0 / inv_d,
            v.species.cp(tm),
        ];
        let Some((pr, amb)) = &self.dense else {
            return ideal;
        };
        use foehncraft_kernels::realfluid::{MAX, Root};
        // the fuel mole fraction of the film, the gases in their ambient ratios
        let nf = ym / v.species.molar_mass;
        let xf = nf / (nf + (1.0 - ym) * inv_mc);
        let mut x = [0.0; MAX];
        x[0] = xf;
        for j in 1..pr.n {
            x[j] = (1.0 - xf) * amb[j];
        }
        let ph = pr.phase(&x, tm, gs.p0, Root::Vapour);
        let rho_m = 1.0 / ph.v;
        let fluid = pr.chung(&x);
        let cv = mix.cp * mix.molar_mass - ks::R;
        let f_eta = fluid.viscosity_factor(tm, rho_m);
        let f_lambda = fluid.conductivity_factor(tm, rho_m, cv);
        let f_d = ph.z * pr.riazi_whitson(&x, gs.p0, f_eta);
        let cp_dep = pr.cp_departure(&x, tm, gs.p0, Root::Vapour) / pr.molar_mass(&x);
        [
            rho / ph.z,
            ideal[1] * f_eta,
            ideal[2] * f_lambda,
            ideal[3] + cp_dep,
            ideal[4] * f_d,
            ideal[5],
        ]
    }

    /// True when the droplets evaporate (`[spray.evaporation]` and the
    /// vapour species set).
    pub fn evaporates(&self) -> bool {
        self.cfg.evaporation.on() && self.vapour.is_some()
    }

    /// Latent heat of the liquid at `t` (J/kg):
    /// `low_pressure_latent_heat`; with
    /// the Peng-Robinson surface times L_PR(T, p₀)/L_PR,sat(T) (D312),
    /// 0 at and above the critical mixing state (D314). A parcel gives its
    /// vapour to the gas at c_l T + L.
    pub fn latent_heat(&self, t: f64) -> f64 {
        let low = self.low_pressure_latent_heat(t);
        match &self.surface {
            Some(tab) => low * tab.at(t).latent_ratio,
            None => low,
        }
    }

    /// L(T_ref) + h_v(T) − h_v(T_ref) − c_l (T − T_ref) (J/kg): Kirchhoff's
    /// law with the ideal-gas enthalpy of the vapour (species data) and the
    /// constant c_l of the liquid.
    fn low_pressure_latent_heat(&self, t: f64) -> f64 {
        let l = &self.cfg.liquid;
        match &self.vapour {
            Some(v) => {
                l.latent_heat + v.h(t)
                    - v.h(l.latent_heat_temperature)
                    - l.specific_heat * (t - l.latent_heat_temperature)
            }
            None => l.latent_heat,
        }
    }

    /// The Peng-Robinson surface state at the droplet temperature `t`, or
    /// `None` with Raoult's law.
    pub fn surface_state(&self, t: f64) -> Option<SurfacePoint> {
        self.surface.as_ref().map(|tab| tab.at(t))
    }

    /// The Peng-Robinson surface table, if built.
    pub fn surface_table(&self) -> Option<&SurfaceTable> {
        self.surface.as_ref()
    }

    /// Builds the Peng-Robinson surface table for the thermodynamic
    /// pressure `p0` (Pa) of the run, when `[spray.evaporation]
    /// equilibrium = "peng-robinson"` (D311); nothing with Raoult's law.
    /// p₀ is one number per run here (a closed volume is refused with
    /// evaporation), so the table is a pure function of the case and a
    /// restart rebuilds the same bits.
    pub fn set_surface_pressure(&mut self, p0: f64) -> Result<()> {
        use crate::config::Equilibrium;
        use foehncraft_kernels::realfluid::{self as rf, MAX};
        let ev = &self.cfg.evaporation;
        if ev.equilibrium != Equilibrium::PengRobinson {
            self.surface = None;
            self.dense = None;
            return Ok(());
        }
        let pr = &ev.peng_robinson;
        let key = "[spray.evaporation.peng_robinson]";
        let consts = [
            pr.critical_temperature,
            pr.critical_pressure,
            pr.acentric_factor,
            pr.molar_mass,
        ];
        let (fuel, defaults): (rf::Component, Option<rf::fuels::Fuel>) = match consts {
            [Some(tc), Some(pc), Some(w), Some(m)] => {
                if !(tc > 0.0 && pc > 0.0 && m > 0.0 && w.is_finite()) {
                    bail!(
                        "{key}: critical_temperature {tc} K, critical_pressure {pc} Pa, acentric_factor {w}, molar_mass {m} kg/mol"
                    );
                }
                (rf::Component::new(tc, pc, w, m), None)
            }
            [None, None, None, None] => {
                let name = pr.fuel.as_deref().unwrap_or(&self.cfg.liquid.name);
                let f = rf::fuels::by_name(name).ok_or_else(|| {
                    anyhow::anyhow!(
                        "{key}: no high-pressure data for the liquid \"{name}\"; known: \
                             \"n-dodecane\"; or give critical_temperature, critical_pressure, \
                             acentric_factor and molar_mass"
                    )
                })?;
                (f.component, Some(f))
            }
            _ => bail!(
                "{key}: give all four of critical_temperature, critical_pressure, \
                     acentric_factor and molar_mass, or none (then the data of `fuel`)"
            ),
        };
        let fuel = match pr.critical_volume {
            Some(vc) if !(vc > 0.0 && vc.is_finite()) => {
                bail!("{key}: critical_volume {vc} m³/mol: positive")
            }
            Some(vc) if defaults.is_some() => {
                bail!(
                    "{key}: critical_volume {vc} goes with the four critical keys, not with `fuel`"
                )
            }
            Some(vc) => rf::Component { vc, ..fuel },
            None => fuel,
        };
        if pr.ambient.is_empty() || pr.ambient.len() + 1 > MAX {
            bail!("{key}: ambient needs 1 to {} gases", MAX - 1);
        }
        let mut comps = vec![fuel];
        let mut r = [0.0; MAX];
        let mut sum = 0.0;
        for (j, (name, &x)) in pr.ambient.iter().enumerate() {
            let g = rf::gases::by_name(name).ok_or_else(|| {
                anyhow::anyhow!(
                    "{key}: ambient gas \"{name}\" unknown; known: N2, O2, CO2, H2O, AR"
                )
            })?;
            if !(x > 0.0 && x.is_finite()) {
                bail!("{key}: ambient {name} = {x}: mole fractions are positive");
            }
            comps.push(g);
            r[j + 1] = x;
            sum += x;
        }
        for v in r.iter_mut().skip(1) {
            *v /= sum;
        }
        for name in pr.k_ij.keys() {
            if !pr.ambient.contains_key(name) {
                bail!("{key}: k_ij.{name} names no gas of ambient");
            }
        }
        let mut mix = rf::Mixture::new(&comps);
        for (j, name) in pr.ambient.keys().enumerate() {
            let k = match pr.k_ij.get(name) {
                Some(&k) => k,
                None => defaults.map_or(0.0, |f| f.k_with(name)),
            };
            mix.set_k(0, j + 1, k);
        }
        if !(pr.table_step > 0.0 && pr.table_step <= 10.0) {
            bail!("{key}: table_step {} K: between 0 and 10 K", pr.table_step);
        }
        let t_lo = (self.cfg.liquid.temperature - 60.0).clamp(150.0, 250.0);
        let t_hi = fuel.tc + 50.0;
        let tab = SurfaceTable::build(&mix, &r, p0, t_lo, t_hi, pr.table_step)?;
        self.surface = Some(tab);
        self.dense = (pr.film == crate::config::FilmFluid::RealFluid).then_some((mix, r));
        Ok(())
    }

    /// Enthalpy a parcel at `t` gives its vapour, in the reference of the
    /// parcels (J/kg): c_l T + L(T), so the liquid at 0 K has none.
    pub fn vapour_enthalpy(&self, t: f64) -> f64 {
        self.cfg.liquid.specific_heat * t + self.latent_heat(t)
    }

    /// Enthalpy of the vapour in the gas at `t` in the reference of the
    /// parcels (J/kg): the ideal gas of the gas solver, c_l T + the low-pressure
    /// L(T), which is h_v(T) of the species data and a constant. With the
    /// Peng-Robinson surface a parcel gives its vapour less than this at the
    /// same temperature; the gas makes up the difference from its sensible
    /// heat (D312).
    pub fn gas_vapour_enthalpy(&self, t: f64) -> f64 {
        self.cfg.liquid.specific_heat * t + self.low_pressure_latent_heat(t)
    }

    /// Specific heat of the vapour at `t` (J/(kg K)); 0 without one.
    pub fn vapour_cp(&self, t: f64) -> f64 {
        self.vapour.map_or(0.0, |v| v.cp(t))
    }

    /// Saturation pressure of the liquid at `t` (Pa); with the
    /// Peng-Robinson surface the partial pressure y_f p₀ of the fuel in the
    /// equilibrium vapour at the surface (D311), which the Spalding numbers
    /// then take unchanged.
    pub fn saturation_pressure(&self, t: f64) -> f64 {
        if let Some(tab) = &self.surface {
            return tab.at(t).y_fuel * tab.p0;
        }
        match self.cfg.liquid.saturation {
            crate::config::Saturation::Water => evap::water::saturation_pressure(t),
            crate::config::Saturation::Library => self
                .cfg
                .liquid
                .data()
                .map_or(0.0, |d| d.saturation_pressure(t)),
        }
    }

    /// The evaporation of a droplet of diameter `d` and temperature `tp`
    /// over `dt` in the gas `gs` at the particle Reynolds number `re`, or
    /// `None` when it does not evaporate (no model, no vapour in the gas).
    pub fn evaporation(
        &self,
        gs: &GasState,
        d: f64,
        tp: f64,
        re: f64,
        dt: f64,
    ) -> Option<EvapStep> {
        self.evaporation_of(gs, d, tp, re, dt, 0.0)
    }

    /// As [`Spray::evaporation`] for a drop of TAB distortion `y`: with
    /// `[spray.breakup] drag = "corrected-distortion"` the Sherwood and
    /// Nusselt numbers take the factors of the viscous, distorted drop and
    /// its larger surface (Nguyen et al. 2022, D316); otherwise `y` is not
    /// used.
    pub fn evaporation_of(
        &self,
        gs: &GasState,
        d: f64,
        tp: f64,
        re: f64,
        dt: f64,
        y: f64,
    ) -> Option<EvapStep> {
        let v = self.vapour.as_ref()?;
        if !self.cfg.evaporation.on() || !gs.has_vapour() || d <= 0.0 {
            return None;
        }
        let l = &self.cfg.liquid;
        let psat = self.saturation_pressure(tp);
        // the gas properties: of the film by the 1/3 rule (D321) or of the
        // gas at the droplet; with the film, Re takes the film viscosity
        // and the gas density (Abramzon and Sirignano 1989)
        let (rho, mu, k, cp, diff, cp_v, re) = if self.film_rule() {
            let ys = evap::surface_fraction(psat, gs.p0, v.species.molar_mass, gs.m_gas);
            let [rho, mu, k, cp, diff, cp_v] = self.film_properties(gs, tp, ys);
            (rho, mu, k, cp, diff, cp_v, re * gs.mu / mu)
        } else {
            let cp_v = v.cp(0.5 * (tp + gs.t));
            (gs.rho, gs.mu, gs.k, gs.cp, gs.diff, cp_v, re)
        };
        let (pr, sc) = (mu * cp / k, mu / (rho * diff));
        let (sh_factor, nu_factor) = if self.gunn() && gs.void < 1.0 {
            use foehncraft_kernels::dense_bed::gunn;
            (
                gunn(gs.void, re, sc) / nusselt(re, sc),
                gunn(gs.void, re, pr) / nusselt(re, pr),
            )
        } else if self.cfg.breakup.corrected() {
            let lambda = self.liquid_viscosity(tp) / mu;
            (
                cdm::transfer_factor(re, sc, lambda, y),
                cdm::transfer_factor(re, pr, lambda, y),
            )
        } else {
            (1.0, 1.0)
        };
        Some(evap::evaporation_step(&EvapInput {
            tp,
            tg: gs.t,
            yg: gs.y_v.clamp(0.0, 1.0 - 1e-12),
            p0: gs.p0,
            m_vapour: v.species.molar_mass,
            m_gas: gs.m_gas,
            psat,
            ys_surface: -1.0,
            latent: self.latent_heat(tp),
            re,
            pr,
            sc,
            rho_g: rho,
            diff,
            k_g: k,
            cp_g: cp,
            cp_v,
            d,
            rho_l: l.density,
            cp_l: l.specific_heat,
            dt,
            model: self.cfg.evaporation.code(),
            sh_factor,
            nu_factor,
        }))
    }

    /// Sets the datums the parcels report to; their sums start at the
    /// spray's time.
    pub fn set_datums(&mut self, datums: Vec<Datum>) {
        self.datum_tally = datums
            .iter()
            .map(|d| DatumTally::new(&d.name, &d.hist, self.time))
            .collect();
        self.datums = datums;
    }

    /// The datums.
    pub fn datums(&self) -> &[Datum] {
        &self.datums
    }

    /// The liquid mass of a parcel.
    pub fn parcel_mass(&self, i: usize) -> f64 {
        self.m_one(&self.parcels.get(i))
    }

    /// The moment sums of the parcels in the flow, of all (`None`) or of
    /// those inside volume datum `datum`; summed in the order of the parcel
    /// identities, so the bits do not depend on the storage order.
    /// `zone` is the cell zone of each cell.
    pub fn moments(&self, datum: Option<usize>, zone: &[u32]) -> Moments {
        let spec = datum.map_or_else(crate::datum::HistSpec::default, |i| self.datums[i].hist);
        let mut m = Moments::new(&spec);
        for i in self.by_id() {
            if let Some(di) = datum {
                let Shape::Volume(v) = &self.datums[di].shape else {
                    continue;
                };
                if !v.contains(self.parcels.x[i], self.parcels.cell[i] as usize, zone) {
                    continue;
                }
            }
            m.add(
                &spec,
                self.parcels.d[i],
                self.parcels.count[i],
                self.parcel_mass(i),
                self.parcels.v[i],
            );
        }
        m
    }

    /// Parcel indices in the order of their identities.
    fn by_id(&self) -> Vec<usize> {
        let mut ix: Vec<usize> = (0..self.parcels.len()).collect();
        ix.sort_by_key(|&i| self.parcels.id[i]);
        ix
    }

    /// Per injector the mirror boundaries (symmetry planes, slip walls)
    /// through its axis, by name, with their planes: the liquid lengths of
    /// `[spray.ecn]` count the mirror images of the parcels across them, so
    /// that a half or quarter domain gives the projection of the whole
    /// spray (D315).
    pub fn ecn_mirrors(&self) -> &[Vec<(String, MirrorPlane)>] {
        &self.ecn_mirrors
    }

    fn mirror_planes(&self) -> Vec<Vec<MirrorPlane>> {
        self.ecn_mirrors
            .iter()
            .map(|m| m.iter().map(|x| x.1).collect())
            .collect()
    }

    /// Per injector: parcels and liquid in the flow, the liquid
    /// penetration and the farthest parcel (D265), with the definitions of
    /// `[spray] penetration` and `penetration_fraction`.
    pub fn injector_stats(&self) -> Vec<InjectorStats> {
        let masses: Vec<f64> = (0..self.parcels.len())
            .map(|i| self.parcel_mass(i))
            .collect();
        let released: Vec<u64> = self.injectors.iter().map(|i| i.released).collect();
        let mut st = injector_stats_mirrored(
            &self.cfg,
            &self.parcels.id,
            &self.parcels.x,
            &masses,
            Some(&released),
            &self.mirror_planes(),
        );
        for (s, v) in st.iter_mut().zip(&self.vapour_penetration) {
            s.vapour_penetration = *v;
        }
        st
    }

    /// Sets the vapour penetration of each injector from the fuel mass
    /// fraction `y` of the gas cells with the centroids `centre` (D315,
    /// `[spray.ecn]`): the farthest distance along the injector's axis,
    /// from the nozzle, of a cell centre where y ≥ `vapour_fraction`; 0
    /// when no cell reaches it. With several injectors the vapour of all
    /// of them counts for each. Nothing without `[spray.ecn]`.
    pub fn set_vapour_penetration(&mut self, y: &[f64], centre: &[[f64; 3]]) {
        let Some(e) = &self.cfg.ecn else {
            self.vapour_penetration.clear();
            return;
        };
        self.vapour_penetration = self
            .cfg
            .injectors
            .iter()
            .map(|inj| {
                let a = unit(inj.direction);
                let mut far = 0.0f64;
                for (c, &yc) in y.iter().enumerate().take(centre.len()) {
                    if yc >= e.vapour_fraction {
                        let r = [
                            centre[c][0] - inj.position[0],
                            centre[c][1] - inj.position[1],
                            centre[c][2] - inj.position[2],
                        ];
                        far = far.max(r[0] * a[0] + r[1] * a[1] + r[2] * a[2]);
                    }
                }
                Some(far)
            })
            .collect();
    }

    /// Centre of mass of the liquid in the flow (m); zero without parcels.
    pub fn centre_of_mass(&self) -> [f64; 3] {
        let mut c = [0.0; 3];
        let mut m = 0.0;
        for i in self.by_id() {
            let mi = self.parcel_mass(i);
            m += mi;
            for (k, ck) in c.iter_mut().enumerate() {
                *ck += mi * self.parcels.x[i][k];
            }
        }
        if m > 0.0 {
            for ck in &mut c {
                *ck /= m;
            }
        }
        c
    }

    /// The case's section.
    pub fn config(&self) -> &SpraySection {
        &self.cfg
    }

    /// The names of the boundaries, in the order of the tally.
    pub fn boundary_names(&self) -> &[String] {
        &self.boundary_names
    }

    /// Liquid mass in the flow now (kg).
    pub fn mass_in_flow(&self) -> f64 {
        (0..self.parcels.len()).map(|i| self.parcel_mass(i)).sum()
    }

    /// Advances the sprays from `t0` to `t0 + dt`: releases the parcels that
    /// are due, tracks every parcel through the mesh. The gas field is the
    /// one given (taken as constant over the step). A parcel's path depends
    /// on nothing but itself and the gas, so any number of threads gives
    /// the same bits (D93); the tallies are summed in parcel order.
    pub fn advance(&mut self, env: &Env, gas: &dyn Gas, t0: f64, dt: f64) -> Result<()> {
        let pass = self.pass(env, gas, t0, dt)?;
        self.commit(env, pass, None);
        Ok(())
    }

    /// One parcel pass from `t0` to `t0 + dt` (D247): the parcels of the
    /// old time level and those released in the step, tracked through the
    /// frozen gas `gas`. The spray is not changed: a pass can be repeated
    /// (D252) and gives the same parcels for the same gas, whatever the
    /// order of the parcels or the number of threads. With two-way coupling
    /// the pass carries the exchange records and their sorted per-cell sums
    /// (D249).
    pub fn pass(&self, env: &Env, gas: &dyn Gas, t0: f64, dt: f64) -> Result<Pass> {
        let t1 = t0 + dt;
        let spreading = self.spreading(env)?;
        let spread = spreading.as_deref().map(|s| SpreadGas::new(gas, s));
        let gas = spread.as_ref().map_or(gas, |g| g as &dyn Gas);
        let release = self.release(env, t1)?;
        let n_old = self.parcels.len();
        let fresh = &release.fresh;
        // the parcels the single-source kernel covers take it (GPU plan
        // G8); it gives the bits of `track`, which follows the others
        let kernel = self
            .kernel_tracks()
            .then(|| (self.fast_mesh(env), self.track_config()));
        let exhausted = Exhausted::new(&self.cfg);
        let tracked: Vec<Outcome> = (0..n_old + fresh.len())
            .into_par_iter()
            .map(|i| {
                let (p, time) = if i < n_old {
                    (self.parcels.get(i), dt)
                } else {
                    let p = fresh[i - n_old];
                    (p, t1 - p.born)
                };
                let time = time.max(0.0);
                if let Some((fm, cfg)) = &kernel
                    && let Some(o) = self.track_fast(env, fm, cfg, gas, p, time)
                {
                    return exhausted.check(o);
                }
                exhausted.check(self.track(env, gas, p, time, t1, TrackOpts::default()))
            })
            .collect::<Result<_>>()?;
        let local = self
            .cfg
            .dense
            .is_some()
            .then(|| spread.as_ref().map(|g| g.local()));
        self.pass_of(env, release, tracked, local.flatten(), t1, dt)
    }

    /// The weights of the spreading of the exchange (D316) on the mesh of
    /// `env`; `None` without `[spray.coupling] spreading_radius`.
    pub fn spreading(&self, env: &Env) -> Result<Option<std::sync::Arc<Spreading>>> {
        if let Some(dep) = self.deposit(env) {
            // a dense flow: the weights of the parcels as the step finds
            // them (forgotten when they change)
            let mut kept = self.spreading.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(s) = kept.as_ref() {
                return Ok(Some(s.clone()));
            }
            let p = &self.parcels;
            let v = (0..p.len())
                .map(|i| {
                    let d = p.d[i];
                    let v = p.count[i] * std::f64::consts::PI / 6.0 * d * d * d;
                    (p.cell[i], p.id[i], p.x[i], v)
                })
                .collect();
            let s = std::sync::Arc::new(Spreading::of_rows(env, dep.exchange(env, v)));
            *kept = Some(s.clone());
            return Ok(Some(s));
        }
        let Some(radius) = self.cfg.coupling.spreading_radius else {
            return Ok(None);
        };
        let mut kept = self.spreading.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(s) = kept.as_ref().filter(|s| s.is_for(env)) {
            return Ok(Some(s.clone()));
        }
        let planes = flat_mirrors(env, &self.rules);
        let s = std::sync::Arc::new(Spreading::new(env, planes, radius)?);
        *kept = Some(s.clone());
        Ok(Some(s))
    }

    /// Forgets the weights of the exchange of a dense flow: its parcels
    /// changed.
    fn parcels_changed(&mut self) {
        if self.cfg.dense.is_some() {
            *self.spreading.get_mut().unwrap_or_else(|e| e.into_inner()) = None;
        }
    }

    /// The weights of the solids share of a dense flow on the mesh of `env`;
    /// `None` without `[spray.dense]`.
    pub fn deposit(&self, env: &Env) -> Option<std::sync::Arc<Deposit>> {
        self.cfg.dense.as_ref()?;
        let mut kept = self.deposit.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(d) = kept.as_ref().filter(|d| d.is_for(env)) {
            return Some(d.clone());
        }
        let d = std::sync::Arc::new(Deposit::new(env, &self.rules));
        *kept = Some(d.clone());
        Some(d)
    }

    /// The transfer of the particles is that of a bed (Gunn).
    fn gunn(&self) -> bool {
        self.cfg
            .dense
            .as_ref()
            .is_some_and(|d| d.transfer == crate::config::DenseTransfer::Gunn)
    }

    /// The Nusselt number of a particle without evaporation.
    fn nusselt_of(&self, gs: &GasState, re: f64) -> f64 {
        let pr = gs.mu * gs.cp / gs.k;
        if self.gunn() && gs.void < 1.0 {
            foehncraft_kernels::dense_bed::gunn(gs.void, re, pr)
        } else {
            nusselt(re, pr)
        }
    }

    /// The sums of the records `all` as the gas takes them, spread over
    /// the spheres of D316 when the case asks for it, and the impulse on
    /// the mirror planes.
    fn gas_sources(
        &self,
        env: &Env,
        all: &[Record],
        local: Option<&crate::spreading::LocalGas>,
    ) -> Result<(CellSources, [f64; 3])> {
        let own = CellSources::from_records(all);
        Ok(match self.spreading(env)? {
            Some(s) => {
                let (mut to, plane) = s.spread(&own);
                if let Some(g) = local {
                    s.feel_own_gas(&own, &mut to, g);
                }
                (to, plane)
            }
            None => (own, [0.0; 3]),
        })
    }

    /// The pass of the tracked parcels `tracked` of a step that ends at
    /// `t1`.
    fn pass_of(
        &self,
        env: &Env,
        release: Release,
        tracked: Vec<Outcome>,
        local: Option<crate::spreading::LocalGas>,
        t1: f64,
        dt: f64,
    ) -> Result<Pass> {
        // a parcel's children follow it (SP6): the order depends on the
        // parcels alone, not on the threads
        let mut outcomes = Vec::with_capacity(tracked.len());
        for o in tracked {
            o.flatten(&mut outcomes);
        }
        let (sources, plane_impulse) = if self.cfg.coupling.two_way() {
            let all: Vec<Record> = outcomes
                .iter()
                .flat_map(|o| o.records.iter().copied())
                .collect();
            self.gas_sources(env, &all, local.as_ref())?
        } else {
            (CellSources::default(), [0.0; 3])
        };
        Ok(Pass {
            release,
            outcomes,
            sources,
            plane_impulse,
            local,
            t1,
            dt,
        })
    }

    /// The liquid volume per cell (m³, ascending cells) of the parcels in
    /// the flow at the end of `pass`, before the closing step, spread as
    /// the sources are (D316): what the liquid takes from the gas.
    pub fn liquid_volume(&self, env: &Env, pass: &Pass) -> Result<Vec<(u32, f64)>> {
        let active = pass
            .outcomes
            .iter()
            .filter(|o| o.fate == Fate::Active)
            .map(|o| &o.p);
        self.volume_of(
            env,
            active.map(|p| (p.cell as u32, p.id, p.x, p.count, p.d)),
        )
    }

    /// As [`Spray::liquid_volume`] of the parcels as they are.
    pub fn liquid_volume_now(&self, env: &Env) -> Result<Vec<(u32, f64)>> {
        let p = &self.parcels;
        self.volume_of(
            env,
            (0..p.len()).map(|i| (p.cell[i], p.id[i], p.x[i], p.count[i], p.d[i])),
        )
    }

    fn volume_of(
        &self,
        env: &Env,
        of: impl Iterator<Item = (u32, u64, [f64; 3], f64, f64)>,
    ) -> Result<Vec<(u32, f64)>> {
        let volume = |n: f64, d: f64| n * std::f64::consts::PI / 6.0 * d * d * d;
        // a dense flow: a share that changes smoothly as a parcel moves
        if let Some(dep) = self.deposit(env) {
            let v = of
                .map(|(c, id, x, n, d)| (c, id, x, volume(n, d)))
                .collect();
            return Ok(dep.solids(env, v));
        }
        let mut v: Vec<(u32, u64, f64)> =
            of.map(|(c, id, _, n, d)| (c, id, volume(n, d))).collect();
        v.sort_by_key(|x| (x.0, x.1));
        let mut own: Vec<(u32, f64)> = Vec::new();
        for (c, _, x) in v {
            match own.last_mut() {
                Some(l) if l.0 == c => l.1 += x,
                _ => own.push((c, x)),
            }
        }
        Ok(match self.spreading(env)? {
            Some(s) => s.spread_scalar(&own),
            None => own,
        })
    }

    /// Commits pass `pass` (D250, D252): the closing step, when `du` gives
    /// per cell the change u_new − u* of the gas velocity and T_new − T*
    /// of the gas temperature against the frozen state of the pass (every
    /// record r gives its parcel slope_r (u_new − u*) of momentum and
    /// heat_slope_r (T_new − T*) of enthalpy, the opposite of what the gas
    /// received), then the books, the release and the fates. Returns the
    /// momentum and enthalpy books of the step.
    pub fn commit(
        &mut self,
        env: &Env,
        pass: Pass,
        du: Option<&dyn Fn(u32) -> crate::coupling::Delta>,
    ) -> StepBooks {
        let rho_p = self.cfg.liquid.density;
        let cp_p = self.cfg.liquid.specific_heat;
        let mut books = StepBooks {
            start: self.momentum(),
            ..Default::default()
        };
        books.enthalpy[0] = self.enthalpy();
        books.mass[0] = self.mass_in_flow_by_id();
        let Pass {
            release,
            mut outcomes,
            sources,
            local: _,
            plane_impulse,
            t1,
            dt: pass_dt,
        } = pass;
        // with the spreading a parcel receives the change of the gas it
        // sees, Σ_j g_cj Δφ_j (D316)
        let spreading = match self.spreading(env) {
            Ok(s) => s.filter(|_| du.is_some()),
            // (the pass has made it for this mesh)
            Err(_) => None,
        };
        let seen: BTreeMap<u32, crate::coupling::Delta> = match (&spreading, du) {
            (Some(s), Some(du)) => {
                let cells: std::collections::BTreeSet<u32> = outcomes
                    .iter()
                    .flat_map(|o| o.records.iter().map(|r| r.cell))
                    .collect();
                cells
                    .into_iter()
                    .map(|c| {
                        let mut d = crate::coupling::Delta::default();
                        let row = s.row(c);
                        for (&j, g) in row.cells.iter().zip(&row.g) {
                            let x = du(j);
                            for (a, b) in d.u.iter_mut().zip(x.u) {
                                *a += g * b;
                            }
                            d.t += g * x.t;
                            d.y += g * x.y;
                        }
                        (c, d)
                    })
                    .collect()
            }
            _ => BTreeMap::new(),
        };
        // the release of the step (counters, mass book)
        for (ii, &r) in release.released.iter().enumerate() {
            self.injectors[ii].released = r;
        }
        for (p, &m) in release.fresh.iter().zip(&release.masses) {
            self.tally.injected_parcels += 1;
            self.tally.injected_mass += m;
            let mp = self.m_one(p);
            for k in 0..3 {
                books.injected[k] += mp * p.v[k];
            }
            books.enthalpy[3] += self.h_one(p);
            books.mass[3] += mp;
        }
        // the closing step: the parcel receives what the gas gave up
        // (momentum, heat and, with evaporation, the vapour the gas did not
        // take with the enthalpy it carries, SP5)
        if let Some(du) = du {
            for o in &mut outcomes {
                if o.records.is_empty() {
                    continue;
                }
                let m = self.m_one(&o.p);
                if m <= 0.0 {
                    // evaporated completely: no slopes (D250), nothing to
                    // give back
                    continue;
                }
                let mut dp = [0.0; 3];
                let mut dh = 0.0;
                let mut dm = 0.0;
                for r in &o.records {
                    let d = match seen.get(&r.cell) {
                        Some(d) => *d,
                        None => du(r.cell),
                    };
                    for (p, u) in dp.iter_mut().zip(d.u) {
                        *p += r.slope * u;
                    }
                    dh += r.heat_slope * d.t;
                    if r.vapour_slope != 0.0 {
                        let x = r.vapour_slope * d.y;
                        dm += x;
                        dh += x * r.liquid_h;
                    }
                }
                if dm == 0.0 {
                    for (v, d) in o.p.v.iter_mut().zip(dp) {
                        *v += d / m;
                    }
                    o.p.temp += dh / self.c_one(&o.p);
                } else if self.is_wet() {
                    // a wet solid: the film water takes the vapour back or
                    // gives more (never below none), enthalpy and momentum
                    // kept exactly
                    let h0 = self.h_one(&o.p);
                    let w1 = (o.p.wet.water + dm / o.p.count).max(0.0);
                    let dm = (w1 - o.p.wet.water) * o.p.count;
                    let m1 = m + dm;
                    o.vapour -= dm;
                    for (v, d) in o.p.v.iter_mut().zip(dp) {
                        *v = (m * *v + d) / m1;
                    }
                    o.p.wet.water = w1;
                    o.p.temp = self.temp_of(&o.p, h0 + dh);
                    o.p.d = self.wet_diameter(&o.p.wet);
                } else {
                    // the mass changes: momentum and enthalpy are kept
                    // exactly, the velocity, temperature and diameter follow
                    let m1 = (m + dm).max(0.0);
                    o.vapour -= dm;
                    if m1 > 0.0 {
                        for (v, d) in o.p.v.iter_mut().zip(dp) {
                            *v = (m * *v + d) / m1;
                        }
                        o.p.temp = (m * cp_p * o.p.temp + dh) / (m1 * cp_p);
                        o.p.d = (m1 / (o.p.count * rho_p * std::f64::consts::PI / 6.0)).cbrt();
                    } else {
                        o.p.d = 0.0;
                        o.fate = Fate::Evaporated;
                    }
                }
            }
            for (j, &c) in sources.cells.iter().enumerate() {
                let d = du(c);
                for ((b, i), dk) in books.from_gas.iter_mut().zip(sources.impulse[j]).zip(d.u) {
                    *b -= i - sources.slope[j] * dk;
                }
                books.enthalpy[2] -=
                    sources.heat[j] - sources.heat_slope[j] * d.t - sources.vapour_slope_h[j] * d.y;
                books.mass[2] -= sources.vapour[j] - sources.vapour_slope[j] * d.y;
            }
        } else {
            for (j, imp) in sources.impulse.iter().enumerate() {
                for (b, i) in books.from_gas.iter_mut().zip(imp) {
                    *b -= i;
                }
                books.enthalpy[2] -= sources.heat[j];
                books.mass[2] -= sources.vapour[j];
            }
        }
        let mut kept = Parcels::default();
        let mut cross: Vec<Crossing> = Vec::new();
        for o in &outcomes {
            cross.extend_from_slice(&o.cross);
        }
        // D263: sorted by (datum, parcel, sub-step, order), summed in turn
        cross.sort_by_key(|c| c.key());
        for c in &cross {
            let di = c.datum as usize;
            let m = c.mass;
            let spec = self.datums[di].hist;
            self.datum_tally[di].book(&spec, c, m);
        }
        // what the mirror planes took of the impulse of the parcels (D316)
        for (w, p) in books.walls.iter_mut().zip(plane_impulse) {
            *w -= p;
        }
        // the books in the order of the parcel identities
        let mut order: Vec<usize> = (0..outcomes.len()).collect();
        order.sort_by_key(|&i| outcomes[i].p.id);
        for &i in &order {
            let o = &outcomes[i];
            let m = self.m_one(&o.p);
            for k in 0..3 {
                books.gravity[k] += o.weight[k];
                books.walls[k] += o.walls[k];
                if o.fate == Fate::Active {
                    books.end[k] += m * o.p.v[k];
                } else {
                    books.removed[k] -= m * o.p.v[k];
                }
            }
            if o.fate == Fate::Active {
                books.enthalpy[1] += self.h_one(&o.p);
                books.mass[1] += m;
            } else {
                books.enthalpy[4] -= self.h_one(&o.p);
                books.mass[4] -= m;
            }
        }
        // the liquid that evaporated, in the order of the identities
        for &i in &order {
            self.tally.evaporated_mass += outcomes[i].vapour;
        }
        if !self.cfg.coupling.two_way() {
            // one way the gas books nothing: the vapour is what the parcels
            // lost
            books.mass[2] = books.mass[1] - books.mass[0] - books.mass[3] - books.mass[4];
        }
        self.tally.critical_parcels = 0;
        self.tally.critical_mass = 0.0;
        for o in outcomes {
            self.tally.rebounds += o.rebounds;
            self.tally.substeps += o.substeps;
            self.tally.rt_breakups += o.rt_breakups;
            self.tally.child_parcels += o.kids_shed;
            self.tally.act_children += o.act_kids;
            self.tally.held_eddies += o.held_eddies;
            let m = self.m_one(&o.p);
            let wet_end = self.wet_material().map(|wm| {
                let st = o.p.wet.state(o.p.temp);
                (st, st.stickiness(&wm) > 0.0)
            });
            if let Some((st, sticky_end)) = wet_end {
                for &(b, hm, sticky) in &o.hits {
                    if let Some(w) = self.tally.wet.get_mut(b as usize) {
                        w.hits_kg += hm;
                        if sticky {
                            w.sticky_hits_kg += hm;
                        }
                    }
                }
                let face = match o.fate {
                    Fate::Stuck(f) | Fate::Escaped(f) => Some(f),
                    _ => None,
                };
                if let Some(b) = face.and_then(|f| env.mesh.boundary_of(f))
                    && let Some(w) = self.tally.wet.get_mut(b)
                {
                    let n = o.p.count;
                    w.solids_kg += n * (st.core + st.dissolved);
                    w.water_kg += n * st.water;
                    w.mass_temperature += m * o.p.temp;
                    if sticky_end {
                        w.sticky_kg += m;
                    }
                    if matches!(o.fate, Fate::Stuck(_)) {
                        w.deposited_kg += m;
                    }
                }
            }
            match o.fate {
                Fate::Active => {
                    if self.surface_state(o.p.temp).is_some_and(|s| !s.two_phase) {
                        self.tally.critical_parcels += 1;
                        self.tally.critical_mass += m;
                    }
                    kept.push(&o.p)
                }
                Fate::Stuck(f) => {
                    if let Some(b) = env.mesh.boundary_of(f) {
                        self.tally.deposited_mass[b] += m;
                        self.tally.boundary_parcels[b] += 1;
                    }
                }
                Fate::Escaped(f) => {
                    if let Some(b) = env.mesh.boundary_of(f) {
                        self.tally.escaped_mass[b] += m;
                        self.tally.boundary_parcels[b] += 1;
                    }
                }
                Fate::Lost => {
                    self.tally.lost_mass += m;
                    self.tally.lost_parcels += 1;
                }
                Fate::Evaporated => {
                    self.tally.evaporated_parcels += 1;
                }
            }
        }
        // the collisions of the drops at the end of the step (D331): mass,
        // momentum and liquid enthalpy stay, so the books above hold
        let col = &self.cfg.collision;
        if col.on() && kept.len() > 1 {
            let inp = crate::collision::CollisionInput {
                rho_l: rho_p,
                sigma: self.cfg.liquid.surface_tension.unwrap_or(f64::NAN),
                dt: pass_dt,
                t1,
                coalescence: col.coalescence,
                post: col.outcomes == crate::config::CollisionOutcomes::Post,
                cell: col.cell,
            };
            let brk = kept.brk.clone();
            let t = crate::collision::collide(
                &mut kept,
                &env.geo.cell_volume,
                &|i| brk.get(i).is_some_and(|b| b.blob),
                inp,
            );
            self.tally.collisions += t.events;
            self.tally.coalescences += t.coalescences;
            self.tally.drop_collisions += t.drop_collisions;
            self.tally.merged_parcels += t.merged_parcels;
            self.tally.collision_capped_cells += t.capped_cells;
        }
        // the collisions and the stress of a dense flow: they change the
        // velocities; what the walls give through the stress is booked
        if let (Some(d), Some(dep)) = (&self.cfg.dense, self.deposit(env)) {
            let mass: Vec<f64> = (0..kept.len())
                .into_par_iter()
                .map(|i| self.m_one(&kept.get(i)))
                .collect();
            let s = crate::dense::step(&mut kept, &mass, env, &dep, d, self.planar, pass_dt);
            for k in 0..3 {
                books.end[k] += s.impulse[k];
                books.walls[k] += s.reaction[k];
            }
            books.dense = s;
        }
        self.parcels = kept;
        self.parcels_changed();
        self.time = t1;
        books
    }

    /// The vapour that brings a gas of mass `mass` in the state `gs` to
    /// adiabatic saturation with this liquid (kg; 0 when the gas is
    /// saturated or does not carry the vapour): Δ = M (Y_s − Y*)/(1 − Y_s)
    /// at the temperature T where M c_p (T* − T) = Δ L(T) (D253). A gas at
    /// or above the end of the Peng-Robinson surface (the critical mixing
    /// state, D314) has no latent heat to give: it takes the vapour up to
    /// the surface fraction there without cooling, Δ at T*.
    pub fn saturation_capacity(&self, gs: &GasState, mass: f64) -> f64 {
        let Some(v) = self.vapour else {
            return 0.0;
        };
        if !gs.has_vapour() || mass <= 0.0 {
            return 0.0;
        }
        let ys = |t: f64| {
            foehncraft_kernels::evaporation::surface_fraction(
                self.saturation_pressure(t),
                gs.p0,
                v.species.molar_mass,
                gs.m_gas,
            )
        };
        let delta = |t: f64| {
            let s = ys(t).min(0.999);
            (mass * (s - gs.y_v) / (1.0 - s)).max(0.0)
        };
        let g = |t: f64| mass * gs.cp * (gs.t - t) - delta(t) * self.latent_heat(t);
        let (mut lo, mut hi) = (200.0f64.min(gs.t), gs.t);
        if g(hi) >= 0.0 {
            // no latent heat at T*: T* itself is the root, and Δ is largest
            // there (Y_s does not fall with T)
            return if self.latent_heat(hi) <= 0.0 {
                delta(hi)
            } else {
                0.0
            };
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if g(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        delta(0.5 * (lo + hi))
    }

    /// The saturation limiter of D253 on a pass: the evaporating records of
    /// each cell with a factor `factor(cell)` below 1 keep that share of
    /// their vapour; the rest goes back to its parcel as liquid at the
    /// temperature of the record, with the momentum it carried, before the
    /// gas sees the sources. Returns the
    /// cells limited and the mass held back (kg).
    ///
    /// With the spreading (D316) `factor` belongs to the cells of the gas;
    /// a record takes its mean over the sphere of its cell.
    pub fn limit_vapour(
        &self,
        env: &Env,
        pass: &mut Pass,
        factor: &dyn Fn(u32) -> f64,
    ) -> Result<(u32, f64)> {
        let (mut cells, mut back) = (0u32, 0.0);
        for &c in &pass.sources.cells {
            if factor(c) < 1.0 {
                cells += 1;
            }
        }
        if cells == 0 {
            return Ok((0, 0.0));
        }
        let spreading = self.spreading(env)?;
        let mut of: BTreeMap<u32, f64> = BTreeMap::new();
        if let Some(s) = &spreading {
            for r in pass.records() {
                of.entry(r.cell)
                    .or_insert_with(|| s.mean(r.cell, factor).min(1.0));
            }
        }
        let of_record = |c: u32| of.get(&c).copied().unwrap_or_else(|| factor(c));
        let factor: &dyn Fn(u32) -> f64 = if spreading.is_some() {
            &of_record
        } else {
            factor
        };
        let mut per: Vec<(u64, f64)> = Vec::new();
        for o in &mut pass.outcomes {
            let x = self.hold_back(o, factor, true);
            if x > 0.0 {
                per.push((o.p.id, x));
            }
        }
        per.sort_by_key(|p| p.0);
        for (_, x) in per {
            back += x;
        }
        let all: Vec<Record> = pass.records().copied().collect();
        (pass.sources, pass.plane_impulse) = self.gas_sources(env, &all, pass.local.as_ref())?;
        Ok((cells, back))
    }

    /// One parcel or stream of the limiter of D253: each evaporating record
    /// with a factor below 1 keeps that share of its vapour; the rest goes
    /// back to the parcel as liquid at the temperature of the record (the
    /// enthalpy c_l T_r, so the gas keeps the latent heat it would have
    /// given) with the momentum it carried; `revive` makes a parcel that had
    /// evaporated completely active again (transient). Returns the mass
    /// held back.
    fn hold_back(&self, o: &mut Outcome, factor: &dyn Fn(u32) -> f64, revive: bool) -> f64 {
        let rho_p = self.cfg.liquid.density;
        let cp_p = self.cfg.liquid.specific_heat;
        let (mut x, mut xh) = (0.0, 0.0);
        let v_end = o.p.v;
        for r in &mut o.records {
            let f = factor(r.cell);
            if f >= 1.0 || r.vapour <= 0.0 {
                continue;
            }
            let dx = (1.0 - f) * r.vapour;
            r.latent *= f;
            r.vapour -= dx;
            r.heat -= dx * r.liquid_h;
            r.vapour_slope *= f;
            for (i, v) in r.impulse.iter_mut().zip(v_end) {
                *i -= dx * v;
            }
            x += dx;
            xh += dx * r.liquid_h;
        }
        if x == 0.0 {
            return 0.0;
        }
        if self.is_wet() {
            let h0 = self.h_one(&o.p);
            o.p.wet.water += x / o.p.count;
            o.p.temp = self.temp_of(&o.p, h0 + xh);
            o.p.d = self.wet_diameter(&o.p.wet);
            o.vapour -= x;
            return x;
        }
        let m = mass_of(o.p.d, o.p.count, rho_p);
        let m1 = m + x;
        o.p.temp = (m * cp_p * o.p.temp + xh) / (m1 * cp_p);
        o.p.d = (m1 / (o.p.count * rho_p * std::f64::consts::PI / 6.0)).cbrt();
        o.vapour -= x;
        if revive && o.fate == Fate::Evaporated {
            o.fate = Fate::Active;
        }
        x
    }

    /// Liquid mass of the parcels in the flow (kg), summed in the order of
    /// their identities.
    pub fn mass_in_flow_by_id(&self) -> f64 {
        let mut m = 0.0;
        for i in self.by_id() {
            m += self.parcel_mass(i);
        }
        m
    }

    /// Sensible enthalpy Σ m c_p T of the parcels in the flow (J, from 0 K),
    /// summed in the order of their identities.
    pub fn enthalpy(&self) -> f64 {
        let mut h = 0.0;
        for i in self.by_id() {
            h += self.h_one(&self.parcels.get(i));
        }
        h
    }

    /// Mean temperature of the parcels in the flow by their mass (K).
    pub fn mean_temperature(&self) -> f64 {
        let (mut mt, mut m) = (0.0, 0.0);
        for i in self.by_id() {
            let mi = self.parcel_mass(i);
            m += mi;
            mt += mi * self.parcels.temp[i];
        }
        mt / m
    }

    /// Momentum of the parcels in the flow (kg m/s), summed in the order of
    /// their identities.
    pub fn momentum(&self) -> [f64; 3] {
        let mut p = [0.0; 3];
        for i in self.by_id() {
            let m = self.parcel_mass(i);
            for (k, pk) in p.iter_mut().enumerate() {
                *pk += m * self.parcels.v[i][k];
            }
        }
        p
    }

    /// Lays the beds of `[[spray.fill]]` into the mesh at time `time`: in
    /// every cell with its centre in the box the parcels of the cell, evenly
    /// spread (an additive recurrence of the golden ratio of three
    /// dimensions), at rest. All parcels of a cell hold the same volume. They
    /// count as injected. The identities take the slot [`FILL_INJECTOR`].
    pub fn fill(&mut self, env: &Env, time: f64) -> Result<()> {
        self.parcels_changed();
        let mut k = 0u64;
        for (n, f) in self.cfg.fills.clone().iter().enumerate() {
            let mut any = false;
            let temp = f.temperature.unwrap_or(self.cfg.liquid.temperature);
            for c in 0..env.mesh.n_cells {
                let x = env.geo.cell_centroid[c];
                if (0..3).any(|i| x[i] < f.lower[i] || x[i] > f.upper[i]) {
                    continue;
                }
                any = true;
                let (lo, hi) = cell_box(env.mesh, c);
                let per = f.solid_fraction * env.geo.cell_volume[c] / f64::from(f.parcels_per_cell);
                // every cell starts at another place of the sequence
                let s = rng::uniform_keyed([stream::SPRAY_INJECTION, c as u64, n as u64, 3]);
                let (mut placed, mut tries) = (0, 0u64);
                while placed < f.parcels_per_cell {
                    tries += 1;
                    if tries > 10_000 * u64::from(f.parcels_per_cell) {
                        bail!("[[spray.fill]] {}: cell {c} takes no parcels", n + 1);
                    }
                    // 1/g, 1/g², 1/g³ of the root g of g⁴ = g + 1
                    const A: [f64; 3] = [
                        0.819_172_513_396_164_4,
                        0.671_043_606_703_789_3,
                        0.549_700_477_901_970_5,
                    ];
                    let x: [f64; 3] = std::array::from_fn(|i| {
                        lo[i] + (hi[i] - lo[i]) * (s + tries as f64 * A[i]).fract()
                    });
                    // the points of the sequence that lie in the cell
                    if !env.loc.contains(c, x) {
                        continue;
                    }
                    placed += 1;
                    let id = (FILL_INJECTOR << 48) | k;
                    k += 1;
                    let d = match &f.size {
                        Some(z) => {
                            z.quantile(rng::uniform_keyed([stream::SPRAY_INJECTION, id, 1, 0]))
                        }
                        None => f.diameter,
                    };
                    let (d, wet) = if self.is_wet() {
                        let w = self.wet_feed(d, temp, f.moisture);
                        (self.wet_diameter(&w), w)
                    } else {
                        (d, Wet::default())
                    };
                    let p = One {
                        id,
                        x,
                        v: [0.0; 3],
                        d,
                        count: per / (std::f64::consts::PI / 6.0 * d * d * d),
                        born: time,
                        temp,
                        eddy: Eddy::default(),
                        brk: BreakupState::default(),
                        wet,
                        cell: c,
                        face: None,
                    };
                    self.tally.injected_parcels += 1;
                    self.tally.injected_mass += self.m_one(&p);
                    self.parcels.push(&p);
                }
            }
            if !any {
                bail!(
                    "[[spray.fill]] {}: no cell has its centre in the box",
                    n + 1
                );
            }
        }
        Ok(())
    }

    /// Takes over droplets of the fog (fog track C3, D400): one parcel per
    /// entry, at the centroid of its cell with the given velocity and
    /// temperature, `count` droplets of the radius `r` (the diameter from
    /// the mass and the liquid's density, so the mass is the entry's). The
    /// identities take the reserved injector slot [`FOG_INJECTOR`] and the
    /// running number of the fog's parcels: the same on every run. Returns
    /// per entry the parcel's mass (kg, `mass_of` of its diameter and
    /// count, which the gas must give up) and the books of the handover.
    pub fn adopt(&mut self, env: &Env, time: f64, fog: &[FogDrops]) -> (Vec<f64>, FogBooks) {
        self.parcels_changed();
        let rho_p = self.cfg.liquid.density;
        let cp_p = self.cfg.liquid.specific_heat;
        let mut books = FogBooks::default();
        let mut masses = Vec::with_capacity(fog.len());
        for f in fog {
            if !(f.count > 0.0 && f.mass > 0.0) {
                masses.push(0.0);
                continue;
            }
            // d from the mass: the parcel's liquid is the fog's, whatever
            // the two densities
            let (d, m) = fog_parcel(f.mass, f.count, rho_p);
            let id = (FOG_INJECTOR << 48) | (self.tally.fog_parcels & ((1u64 << 48) - 1));
            self.tally.fog_parcels += 1;
            self.tally.fog_mass += m;
            books.parcels += 1;
            books.mass += m;
            books.enthalpy += m * cp_p * f.temp;
            for k in 0..3 {
                books.momentum[k] += m * f.v[k];
            }
            masses.push(m);
            self.parcels.push(&One {
                id,
                x: env.geo.cell_centroid[f.cell as usize],
                v: f.v,
                d,
                count: f.count,
                born: time,
                temp: f.temp,
                eddy: Eddy::default(),
                brk: BreakupState::default(),
                wet: Wet::default(),
                cell: f.cell as usize,
                face: None,
            });
        }
        (masses, books)
    }

    /// Per cell with parcels: the cell, the number of parcels and the
    /// liquid volume (m³), ascending in the cell (health numbers of D254
    /// (5)); summed in the order of the parcel identities.
    pub fn cell_loading(&self) -> Vec<(u32, u32, f64)> {
        let mut v: Vec<(u32, u64, f64)> = (0..self.parcels.len())
            .map(|i| {
                let d = self.parcels.d[i];
                (
                    self.parcels.cell[i],
                    self.parcels.id[i],
                    self.parcels.count[i] * std::f64::consts::PI / 6.0 * d * d * d,
                )
            })
            .collect();
        v.sort_by_key(|x| (x.0, x.1));
        let mut out: Vec<(u32, u32, f64)> = Vec::new();
        for (c, _, vol) in v {
            match out.last_mut() {
                Some(l) if l.0 == c => {
                    l.1 += 1;
                    l.2 += vol;
                }
                _ => out.push((c, 1, vol)),
            }
        }
        out
    }

    /// The parcels due before `t1`: parcel k of an injector is born at
    /// start + (k + 1/2)/rate, so the mean mass flow is the one asked for.
    /// Nothing is booked here (the pass may be repeated); [`Spray::commit`]
    /// books the release.
    fn release(&self, env: &Env, t1: f64) -> Result<Release> {
        let rho_p = self.cfg.liquid.density;
        let breakup = self.cfg.breakup.on();
        let mut out = Release {
            released: self.injectors.iter().map(|i| i.released).collect(),
            ..Default::default()
        };
        for (ii, inj) in self.cfg.injectors.iter().enumerate() {
            let rate = inj.parcels_per_second;
            let end = inj.end_time();
            let axis = unit(inj.direction);
            let (e1, e2) = frame(axis);
            let cos_a = inj.half_angle.to_radians().cos();
            // blob injection (D306): the parcels of an injector with a hole
            // and without a droplet size start as blobs
            let blob = breakup && inj.is_blob();
            loop {
                let k = out.released[ii];
                let born = inj.start + (k as f64 + 0.5) / rate;
                if born > t1 || born > end {
                    break;
                }
                out.released[ii] += 1;
                if breakup && k >= MAX_INJECTED_WITH_BREAKUP {
                    bail!(
                        "[[spray.injector]] {}: more than 2^32 parcels with [spray.breakup] \
                         (the identities of the child parcels need the bits)",
                        inj.name
                    );
                }
                // the exact share of the rate table (D306)
                let m_whole = inj.mass_between(k as f64 / rate, (k + 1) as f64 / rate);
                let m_parcel = inj.flow_share * m_whole;
                if m_parcel.is_nan() || m_parcel <= 0.0 {
                    // no liquid in this share of the table: no parcel
                    continue;
                }
                let id = ((ii as u64) << 48) | k;
                let (x, v, d, speed) = start(id, inj, (axis, e1, e2, cos_a), rho_p, m_whole * rate);
                let temp = inj.temperature.unwrap_or(self.cfg.liquid.temperature);
                // a wet solid: the drawn diameter is the core's, the film
                // comes on top (`[spray.wet_solid]`; with `film =
                // "solution"` it is the droplet's)
                let (d, count, wet) = if self.is_wet() {
                    let w = self.wet_feed(d, temp, None);
                    (self.wet_diameter(&w), m_parcel / w.mass(), w)
                } else {
                    (
                        d,
                        m_parcel / (rho_p * std::f64::consts::PI / 6.0 * d * d * d),
                        Wet::default(),
                    )
                };
                let Some(cell) = env.loc.locate_search(x) else {
                    bail!(
                        "[[spray.injector]] {}: the position {:?} of a parcel lies outside the \
                         mesh",
                        inj.name,
                        x
                    );
                };
                out.fresh.push(One {
                    id,
                    x,
                    v,
                    d,
                    count,
                    born,
                    temp,
                    eddy: Eddy::default(),
                    brk: BreakupState {
                        blob,
                        m0: m_parcel,
                        u0: if blob { speed } else { 0.0 },
                        ..BreakupState::default()
                    },
                    wet,
                    cell,
                    face: None,
                });
                out.masses.push(m_parcel);
            }
        }
        Ok(out)
    }

    fn rule_of(&self, env: &Env, face: usize) -> BoundaryRule {
        match env.mesh.boundary_of(face) {
            Some(b) => self.rules[b],
            None => BoundaryRule {
                mode: BoundaryMode::Escape,
                e_normal: 1.0,
                e_tangential: 1.0,
            },
        }
    }

    /// The crossings of the datum surfaces by the chord from `x0` (cell
    /// `c0`) to `x1` (cell `c1`) of sub-step `sub` of parcel `p`, which
    /// starts at time `t0` and lasts `dt`; `vel(τ)` is the velocity τ after
    /// the start.
    #[allow(clippy::too_many_arguments)]
    fn crossings(
        &self,
        out: &mut Vec<Crossing>,
        p: &One,
        sub: u64,
        (x0, c0): ([f64; 3], usize),
        (x1, c1): ([f64; 3], usize),
        t0: f64,
        dt: f64,
        vel: &dyn Fn(f64) -> [f64; 3],
    ) {
        let lerp = |f: f64| {
            [
                x0[0] + f * (x1[0] - x0[0]),
                x0[1] + f * (x1[1] - x0[1]),
                x0[2] + f * (x1[2] - x0[2]),
            ]
        };
        let mut push = |datum: usize, f: f64, dir: i8| {
            let k = out.len() as u32;
            out.push(Crossing {
                datum: datum as u32,
                id: p.id,
                sub,
                k,
                dir,
                t: t0 + f * dt,
                x: lerp(f),
                v: vel(f * dt),
                d: p.d,
                count: p.count,
                mass: self.m_one(p),
            });
        };
        for (di, d) in self.datums.iter().enumerate() {
            let Shape::Surface(s) = &d.shape else {
                continue;
            };
            match s {
                Surface::Plane {
                    point,
                    normal,
                    bound,
                } => {
                    if let Some((f, dir)) = plane_crossing(*point, *normal, bound, x0, x1) {
                        push(di, f, dir);
                    }
                }
                Surface::Cells { side, plane, faces } => {
                    let (a, b) = (side[c0], side[c1]);
                    if a == 0 || b == 0 || a == b {
                        continue;
                    }
                    let f = match (plane, faces) {
                        (Some((pt, n, bound)), _) => {
                            let s0 = crate::datum::dot(crate::datum::sub(x0, *pt), *n);
                            let s1 = crate::datum::dot(crate::datum::sub(x1, *pt), *n);
                            let f = if s0 != s1 {
                                (s0 / (s0 - s1)).clamp(0.0, 1.0)
                            } else {
                                0.5
                            };
                            let x = lerp(f);
                            let h = crate::datum::dot(crate::datum::sub(x, *pt), *n);
                            let xp = [x[0] - h * n[0], x[1] - h * n[1], x[2] - h * n[2]];
                            if !bound.contains(*pt, xp) {
                                continue;
                            }
                            f
                        }
                        (None, Some(bvh)) => bvh.first_hit(x0, x1).map_or(0.5, |h| h.t),
                        (None, None) => 0.5,
                    };
                    push(di, f, b);
                }
                Surface::Boundary { .. } => {}
                Surface::Triangles { bvh } => {
                    for h in bvh.all_hits(x0, x1) {
                        push(di, h.t, if h.entering { -1 } else { 1 });
                    }
                }
            }
        }
    }

    /// Books the arrival of parcel `p` at boundary `b` (`dir` +1 into the
    /// boundary, −1 back from it) at time `t`.
    fn boundary_crossing(
        &self,
        out: &mut Vec<Crossing>,
        p: &One,
        sub: u64,
        b: usize,
        dir: i8,
        t: f64,
    ) {
        for (di, d) in self.datums.iter().enumerate() {
            if let Shape::Surface(Surface::Boundary { boundary }) = &d.shape
                && *boundary == b
            {
                let k = out.len() as u32;
                out.push(Crossing {
                    datum: di as u32,
                    id: p.id,
                    sub,
                    k,
                    dir,
                    t,
                    x: p.x,
                    v: p.v,
                    d: p.d,
                    count: p.count,
                    mass: self.m_one(p),
                });
            }
        }
    }

    /// Tracks one parcel for `time` seconds, to the end `t1` of the step.
    ///
    /// One way (SP1): sub-steps end at `max_courant` cell sizes and at
    /// boundary faces. Two way (SP2, D247 (a), D251): they end in addition
    /// at every interior face, so that each sub-step lies in one cell and
    /// sees that cell's frozen gas, and when the particle Reynolds number
    /// would change by more than `max_reynolds_change`; every sub-step
    /// writes its exchange record (D249).
    /// Puts the parcel into a new eddy (eddy-lifetime model, D243): a
    /// Gaussian fluctuation of variance 2k/3 per component, drawn from the
    /// stream `SPRAY_DISPERSION` keyed by the parcel and its eddy count, so
    /// every pass of a step draws the same numbers; the eddy lasts the
    /// interaction time of Gosman and Ioannides (1983).
    fn new_eddy(&self, p: &mut One, gs: &GasState, rho_p: f64) {
        p.eddy.n += 1;
        let sigma = (2.0 / 3.0 * gs.tke).sqrt();
        let mut u = [0.0; 3];
        let comps = if self.planar { 2 } else { 3 };
        for (k, uk) in u.iter_mut().enumerate().take(comps) {
            *uk = sigma * normal([stream::SPRAY_DISPERSION, p.id, p.eddy.n, 2 * k as u64]);
        }
        let ug = [gs.u[0] + u[0], gs.u[1] + u[1], gs.u[2] + u[2]];
        let drag = self.drag_factor(p, &GasState { u: ug, ..*gs });
        let s = parcel_step_drag(
            &ParcelInput {
                v: p.v,
                u: ug,
                rho_g: gs.rho,
                mu_g: gs.mu,
                d: p.d,
                rho_p,
                g: self.gravity,
                dt: 0.0,
            },
            drag,
        );
        let slip = norm([ug[0] - p.v[0], ug[1] - p.v[1], ug[2] - p.v[2]]);
        p.eddy.u = u;
        p.eddy.v = [0.0; 3];
        p.eddy.left = eddy_times(gs.tke, gs.eps, s.tau, slip).interaction;
    }

    /// The exchange of one sub-step of a wet solid parcel (the `book` of
    /// [`Spray::track`] for `[spray.wet_solid]`): the wet kernel over `dt`,
    /// the weight, the record of the two-way coupling. Returns the
    /// temperature, the outer diameter, the water given to the gas and the
    /// wet state at the end.
    #[allow(clippy::too_many_arguments)]
    fn book_wet(
        &self,
        wm: &foehncraft_kernels::wet_particle::WetMaterial,
        gs: &GasState,
        records: &mut Vec<Record>,
        weight: &mut [f64; 3],
        p: &One,
        (dt, v1, tau, re, ge, mass): (f64, [f64; 3], f64, f64, f64, f64),
        (evaporating, two_way, steady, substeps): (bool, bool, bool, u64),
    ) -> (f64, f64, f64, Wet) {
        let n = p.count;
        let s0 = p.wet.state(p.temp);
        // with vapour the kernel; with heat only, the same kernel with a
        // dry gas has no meaning: the particle then only exchanges heat
        let step = if evaporating {
            self.wet_of(gs, p, re, dt)
        } else {
            None
        };
        let (s1, vapour, latent, heat_decay) = match &step {
            Some(e) => {
                let decay = if e.tau > 0.0 {
                    (-(dt / e.tau)).exp_of()
                } else {
                    0.0
                };
                (e.state, n * e.vapour, n * e.latent, decay)
            }
            None if gs.has_heat() => {
                let h = heat_step_nu(
                    &HeatInput {
                        tp: p.temp,
                        tg: gs.t,
                        re,
                        pr: gs.mu * gs.cp / gs.k,
                        k_g: gs.k,
                        d: p.d,
                        rho_p: self.rho_one(p),
                        cp_p: s0.heat_capacity(wm) / s0.mass().max(1e-300),
                        dt,
                    },
                    self.nusselt_of(gs, re),
                );
                (
                    foehncraft_kernels::wet_particle::WetState { t: h.tp, ..s0 },
                    0.0,
                    0.0,
                    h.decay,
                )
            }
            None => (s0, 0.0, 0.0, 1.0),
        };
        let m1 = n * s1.mass();
        let mut imp = [0.0; 3];
        for k in 0..3 {
            // the weight with the mean mass of the sub-step
            let w = self.gravity[k] * ge * 0.5 * (mass + m1) * dt;
            weight[k] += w;
            imp[k] = -(m1 * v1[k] - mass * p.v[k] - w);
        }
        if two_way {
            let cw = self.cfg.liquid.specific_heat;
            let heat = -(n * s1.enthalpy(wm) - n * s0.enthalpy(wm));
            let vapour_slope = match &step {
                Some(e) => {
                    let gap = e.ys - gs.y_v;
                    let b = if s1.water > 0.0 && gap.abs() > 1e-12 {
                        vapour / gap
                    } else {
                        0.0
                    };
                    if b > 0.0 && b.is_finite() { b } else { 0.0 }
                }
                None => 0.0,
            };
            let tp1 = s1.t;
            records.push(Record {
                cell: p.cell as u32,
                id: p.id,
                sub: substeps as u32,
                impulse: imp,
                slope: 0.0,
                dt,
                decay: (-(dt / tau)).exp_of(),
                heat,
                heat_slope: 0.0,
                heat_decay,
                vapour,
                vapour_slope,
                vapour_y: if evaporating { gs.y_v } else { 0.0 },
                liquid_h: if steady || !evaporating {
                    cw * tp1
                } else {
                    let hl = cw * tp1;
                    hl + heat_decay * (self.vapour_enthalpy(tp1) - hl)
                },
                turb: {
                    let e = &p.eddy;
                    let f = 1.0 - (-(dt / tau)).exp_of();
                    -mass
                        * f
                        * (e.u[0] * (e.u[0] - e.v[0])
                            + e.u[1] * (e.u[1] - e.v[1])
                            + e.u[2] * (e.u[2] - e.v[2]))
                },
                latent,
            });
        }
        (s1.t, s1.diameter(wm), vapour, Wet::of(&s1))
    }

    fn track(
        &self,
        env: &Env,
        gas: &dyn Gas,
        mut p: One,
        time: f64,
        t1: f64,
        opts: TrackOpts,
    ) -> Outcome {
        let two_way = self.cfg.coupling.two_way();
        let re_frac = self.cfg.coupling.max_reynolds_change;
        let mut mass;
        let mut vapour_total = 0.0;
        let cp_p = self.cfg.liquid.specific_heat;
        let wet = self.wet_material();
        let mut cross = Vec::new();
        let mut records: Vec<Record> = Vec::new();
        let mut weight = [0.0; 3];
        let mut walls = [0.0; 3];
        let mut hits: Vec<(u32, f64, bool)> = Vec::new();
        let any_datum = !self.datums.is_empty();
        let mut left = time;
        let mut rebounds = 0u64;
        let mut substeps = 0u64;
        let mut fate = Fate::Active;
        let tiny = 1e-14 * time.max(1e-300);
        let dispersion = self.cfg.dispersion == Dispersion::EddyLifetime;
        // the time of the eddy is spent with the sub-steps (D251: a
        // sub-step ends at the end of an eddy)
        let mut last_left = left;
        // eddies entered in this step, and those held to its end
        let (mut eddies, mut held_eddies) = (0u64, 0u64);
        let mut path: Vec<PathPoint> = Vec::new();
        // breakup and distortion (SP6): applied after each sub-step with the
        // gas and the slip of its start
        let bcfg = self.cfg.breakup;
        let mut pending: Option<Pending> = None;
        let mut kids: Vec<(One, f64)> = Vec::new();
        // Rayleigh-Taylor breakups and KH-ACT children
        let mut counts = [0u64; 2];
        while left > tiny {
            if let Some(pre) = pending.take() {
                self.break_up(
                    &mut p,
                    &pre,
                    pre.left - left,
                    t1 - left,
                    left,
                    &mut kids,
                    &mut counts,
                );
            }
            if p.d <= 0.0 {
                // evaporated completely (SP5)
                fate = Fate::Evaporated;
                break;
            }
            mass = self.m_one(&p);
            // the particles' mean density: that of the liquid for droplets,
            // core and film for a wet solid
            let rho_p = self.rho_one(&p);
            let g_eff = |rho_g: f64| 1.0 - rho_g / rho_p;
            p.eddy.left -= last_left - left;
            last_left = left;
            if opts.paths {
                path.push(PathPoint {
                    t: time - left,
                    x: p.x,
                    v: p.v,
                    temp: p.temp,
                });
            }
            substeps += 1;
            if substeps as usize > self.cfg.max_substeps {
                fate = Fate::Lost;
                break;
            }
            let mut gs = gas.at(p.cell, p.x);
            let h = env.geo.cell_volume[p.cell].cbrt();
            if dispersion && gs.tke > 0.0 && gs.eps > 0.0 {
                // an eddy whose rest is below what the step time can
                // resolve is over (else its sub-steps would not advance)
                if p.eddy.left <= tiny {
                    self.new_eddy(&mut p, &gs, rho_p);
                    eddies += 1;
                    if !opts.steady && eddies > MAX_EDDIES_PER_STEP {
                        p.eddy.left = left;
                        held_eddies += 1;
                    }
                }
                for k in 0..3 {
                    gs.u[k] += p.eddy.u[k];
                }
            } else {
                // no turbulence here: the parcel sees the mean gas
                p.eddy.u = [0.0; 3];
                p.eddy.v = [0.0; 3];
                p.eddy.left = 0.0;
            }
            let d_start = p.d;
            // the drag of a distorted drop (D303, D316)
            let drag = self.drag_factor(&p, &gs);
            let input = |dt: f64| ParcelInput {
                v: p.v,
                u: gs.u,
                rho_g: gs.rho,
                mu_g: gs.mu,
                d: d_start,
                rho_p,
                g: self.gravity,
                dt,
            };
            let mut sub = left;
            if dispersion && p.eddy.left > 0.0 && p.eddy.left < sub {
                sub = p.eddy.left;
            }
            let mut s = parcel_step_drag(&input(sub), drag);
            let len = norm(s.dx);
            if len > self.cfg.max_courant * h {
                sub = sub * self.cfg.max_courant * h / len;
                s = parcel_step_drag(&input(sub), drag);
            }
            let slip = norm([gs.u[0] - p.v[0], gs.u[1] - p.v[1], gs.u[2] - p.v[2]]);
            if bcfg.on() && p.brk.blob {
                // a blob strips at most the share shed_fraction of its
                // injected liquid in one sub-step, so its children carry
                // about that share each (D302)
                if let Some(lim) = self.shed_limit(&p, slip, gs.rho, t1 - left - p.born)
                    && sub > lim
                {
                    sub = lim;
                    s = parcel_step_drag(&input(sub), drag);
                }
            }
            if two_way {
                // D251: the coefficients are frozen over the sub-step, so
                // it ends before the Reynolds number moves too far
                let re_end = |v: [f64; 3]| {
                    let w = [gs.u[0] - v[0], gs.u[1] - v[1], gs.u[2] - v[2]];
                    gs.rho * p.d * norm(w) / gs.mu
                };
                let lim = re_frac * s.re.max(1.0);
                let mut halvings = 0;
                while (re_end(s.v) - s.re).abs() > lim && halvings < 40 {
                    sub *= 0.5;
                    s = parcel_step_drag(&input(sub), drag);
                    halvings += 1;
                }
            }
            // D251 with evaporation (SP5): a sub-step ends before d² has
            // fallen by more than max_mass_change and before the droplet
            // temperature moves by more than max_temperature_change; a
            // droplet below min_diameter whose life ends inside the
            // sub-step finishes there (the d² law is exact with frozen
            // coefficients, so the end of the life is found exactly)
            let evaporating = self.evaporates() && gs.has_vapour();
            if evaporating && wet.is_some() {
                // a wet solid: the sub-step ends before the temperature
                // moves by more than max_temperature_change (the kernel
                // integrates the film itself)
                let ev = &self.cfg.evaporation;
                let mut halvings = 0;
                while halvings < 40 {
                    let Some(e) = self.wet_of(&gs, &p, s.re, sub) else {
                        break;
                    };
                    if (e.state.t - p.temp).abs() <= ev.max_temperature_change {
                        break;
                    }
                    sub *= 0.5;
                    s = parcel_step_drag(&input(sub), drag);
                    halvings += 1;
                }
            } else if evaporating
                && let Some(e) = self.evaporation_of(&gs, p.d, p.temp, s.re, sub, p.brk.y)
            {
                let ev = &self.cfg.evaporation;
                let d02 = p.d * p.d;
                let mut finishing = false;
                let cut = if e.k > 0.0 && e.life <= sub && p.d < ev.min_diameter {
                    finishing = true;
                    e.life
                } else if e.k.abs() * sub > ev.max_mass_change * d02 {
                    ev.max_mass_change * d02 / e.k.abs()
                } else {
                    sub
                };
                if cut < sub {
                    sub = cut;
                    s = parcel_step_drag(&input(sub), drag);
                }
                let mut halvings = 0;
                while !finishing && halvings < 40 {
                    let Some(e) = self.evaporation_of(&gs, p.d, p.temp, s.re, sub, p.brk.y) else {
                        break;
                    };
                    if (e.tp - p.temp).abs() <= ev.max_temperature_change {
                        break;
                    }
                    sub *= 0.5;
                    s = parcel_step_drag(&input(sub), drag);
                    halvings += 1;
                }
            }
            if bcfg.needs_properties() {
                pending = Some(Pending {
                    left,
                    u: slip,
                    rho_g: gs.rho,
                    tau: s.tau,
                });
            }
            let target = [p.x[0] + s.dx[0], p.x[1] + s.dx[1], p.x[2] + s.dx[2]];
            // the face the previous sub-step ended on (two-way tracking)
            let on_face = p.face.map(|q| q.face);
            let start = p.face.take().or_else(|| {
                env.loc.position_in(p.cell, p.x).or_else(|| {
                    env.loc
                        .locate_search(p.x)
                        .and_then(|c| env.loc.position_in(c, p.x))
                })
            });
            let Some(start) = start else {
                fate = Fate::Lost;
                break;
            };
            let t_sub = t1 - left;
            let vel = |tau: f64| parcel_step_drag(&input(tau), drag).v;
            // the exchange of a sub-step of length dt that ends with the
            // velocity v1 (D249: the parcel's own change less its weight);
            // returns the parcel temperature and diameter at its end and the
            // liquid it lost to vapour (the exact relaxations of SP2b and
            // the d² law of SP5)
            let book = |records: &mut Vec<Record>,
                        weight: &mut [f64; 3],
                        p: &One,
                        dt: f64,
                        v1: [f64; 3],
                        tau: f64|
             -> (f64, f64, f64, Wet) {
                let ge = g_eff(gs.rho);
                let slip = [gs.u[0] - p.v[0], gs.u[1] - p.v[1], gs.u[2] - p.v[2]];
                let re = gs.rho * p.d * norm(slip) / gs.mu;
                if let Some(wm) = &wet {
                    return self.book_wet(
                        wm,
                        &gs,
                        records,
                        weight,
                        p,
                        (dt, v1, tau, re, ge, mass),
                        (evaporating, two_way, opts.steady, substeps),
                    );
                }
                let ev = if evaporating {
                    self.evaporation_of(&gs, p.d, p.temp, re, dt, p.brk.y)
                } else {
                    None
                };
                let mut imp = [0.0; 3];
                let m1 = match &ev {
                    None => {
                        for k in 0..3 {
                            let w = mass * self.gravity[k] * ge * dt;
                            weight[k] += w;
                            imp[k] = -(mass * (v1[k] - p.v[k]) - w);
                        }
                        mass
                    }
                    Some(e) => {
                        // the weight of the shrinking droplet, ∫ m(t) dt
                        let mi = foehncraft_kernels::parcel_track::mass_integral(
                            mass, p.d, e.d, e.k, dt,
                        );
                        let m1 = mass_of(e.d, p.count, rho_p);
                        for k in 0..3 {
                            let w = self.gravity[k] * ge * mi;
                            weight[k] += w;
                            // the vapour leaves with the droplet's velocity
                            imp[k] = -(m1 * v1[k] - mass * p.v[k] - w);
                        }
                        m1
                    }
                };
                let (tp1, heat_decay) = match &ev {
                    Some(e) => (e.tp, e.decay),
                    None if gs.has_heat() => {
                        let h = heat_step_nu(
                            &HeatInput {
                                tp: p.temp,
                                tg: gs.t,
                                re,
                                pr: gs.mu * gs.cp / gs.k,
                                k_g: gs.k,
                                d: p.d,
                                rho_p,
                                cp_p,
                                dt,
                            },
                            self.nusselt_of(&gs, re),
                        );
                        (h.tp, h.decay)
                    }
                    None => (p.temp, 1.0),
                };
                let vapour = mass - m1;
                if two_way {
                    // the vapour slope: the chord to the saturation state
                    // at the droplet surface (D250), capped so that the
                    // closing step cannot take more than the parcel holds
                    let (vapour_slope, heat) = match &ev {
                        Some(e) => {
                            let gap = e.ys - gs.y_v;
                            let mut b = if e.d > 0.0 && gap.abs() > 1e-12 {
                                vapour / gap
                            } else {
                                0.0
                            };
                            if !(b > 0.0 && b.is_finite()) {
                                b = 0.0;
                            }
                            (b, -(m1 * cp_p * tp1 - mass * cp_p * p.temp))
                        }
                        None => (0.0, -mass * cp_p * (tp1 - p.temp)),
                    };
                    records.push(Record {
                        cell: p.cell as u32,
                        id: p.id,
                        sub: substeps as u32,
                        impulse: imp,
                        slope: 0.0,
                        dt,
                        decay: (-(dt / tau)).exp_of(),
                        heat,
                        heat_slope: 0.0,
                        heat_decay,
                        vapour,
                        vapour_slope,
                        vapour_y: if evaporating { gs.y_v } else { 0.0 },
                        liquid_h: if opts.steady || !evaporating {
                            cp_p * tp1
                        } else {
                            // the droplet's heat follows a change of its
                            // evaporation only as far as it relaxes in the
                            // step: the latent heat with the weight e_h
                            let hl = cp_p * tp1;
                            hl + heat_decay * (self.vapour_enthalpy(tp1) - hl)
                        },
                        // the work of the eddy on the gas (D330, KIVA-II
                        // Eq. C-4: u′ · impulse), the part of it that is
                        // correlated with u′: the impulse of the parcel's
                        // response to its eddy, −m (u′ − v′)(1 − e); the
                        // rest, u′ · (the impulse of the mean slip), has
                        // zero mean; zero outside an eddy
                        turb: {
                            let e = &p.eddy;
                            let f = 1.0 - (-(dt / tau)).exp_of();
                            -mass
                                * f
                                * (e.u[0] * (e.u[0] - e.v[0])
                                    + e.u[1] * (e.u[1] - e.v[1])
                                    + e.u[2] * (e.u[2] - e.v[2]))
                        },
                        latent: if evaporating && vapour != 0.0 {
                            vapour * self.latent_heat(tp1)
                        } else {
                            0.0
                        },
                    });
                }
                (tp1, ev.map_or(p.d, |e| e.d), vapour, p.wet)
            };
            // A parcel that moves along a face, with the gas of the two
            // cells pushing it towards the face from both sides, would end
            // every sub-step at that face after no time and chatter between
            // the cells: a sub-step that starts on a face and goes straight
            // back through it takes its full length instead (booked to the
            // cell it starts in, the path below).
            let ff = if two_way {
                Some(first_face(env, start, target))
            } else {
                None
            };
            let ff = ff.filter(|f| {
                !matches!(f, FirstFace::Interior { lambda, next, .. }
                    if on_face == Some(next.face) && *lambda < 1e-9)
            });
            if let Some(ff) = ff {
                match ff {
                    FirstFace::Reached(cell) => {
                        let bk = book(&mut records, &mut weight, &p, sub, s.v, s.tau);
                        relax_response(&mut p.eddy, sub, s.tau);
                        p.temp = bk.0;
                        p.d = bk.1;
                        p.wet = bk.3;
                        vapour_total += bk.2;
                        if any_datum {
                            self.crossings(
                                &mut cross,
                                &p,
                                substeps,
                                (p.x, p.cell),
                                (target, cell),
                                t_sub,
                                sub,
                                &vel,
                            );
                        }
                        p.x = target;
                        p.v = s.v;
                        p.cell = cell;
                        left -= sub;
                        continue;
                    }
                    FirstFace::Interior { lambda, x, next } => {
                        let tf = time_at_fraction(
                            &|t| parcel_step_drag(&input(t), drag).dx,
                            s.dx,
                            lambda,
                            sub,
                        );
                        let sf = parcel_step_drag(&input(tf), drag);
                        let bk = book(&mut records, &mut weight, &p, tf, sf.v, sf.tau);
                        relax_response(&mut p.eddy, tf, sf.tau);
                        p.temp = bk.0;
                        p.d = bk.1;
                        p.wet = bk.3;
                        vapour_total += bk.2;
                        if any_datum {
                            self.crossings(
                                &mut cross,
                                &p,
                                substeps,
                                (p.x, p.cell),
                                (x, next.cell),
                                t_sub,
                                tf,
                                &vel,
                            );
                        }
                        p.x = x;
                        p.v = sf.v;
                        p.cell = next.cell;
                        p.face = Some(next);
                        left -= tf;
                        continue;
                    }
                    FirstFace::Boundary { face, lambda, x } => {
                        let tf = time_at_fraction(
                            &|t| parcel_step_drag(&input(t), drag).dx,
                            s.dx,
                            lambda,
                            sub,
                        );
                        let sf = parcel_step_drag(&input(tf), drag);
                        let bk = book(&mut records, &mut weight, &p, tf, sf.v, sf.tau);
                        relax_response(&mut p.eddy, tf, sf.tau);
                        p.temp = bk.0;
                        p.d = bk.1;
                        p.wet = bk.3;
                        vapour_total += bk.2;
                        if any_datum {
                            self.crossings(
                                &mut cross,
                                &p,
                                substeps,
                                (p.x, p.cell),
                                (x, p.cell),
                                t_sub,
                                tf,
                                &vel,
                            );
                        }
                        p.x = x;
                        p.v = sf.v;
                        left -= tf;
                        let m_now = self.m_one(&p);
                        match self.hit_boundary(
                            env,
                            &mut p,
                            face,
                            h,
                            &mut cross,
                            substeps,
                            t1 - left,
                            &mut walls,
                            m_now,
                            &mut hits,
                        ) {
                            Some(f) => {
                                fate = f;
                                break;
                            }
                            None => {
                                rebounds += 1;
                                continue;
                            }
                        }
                    }
                    FirstFace::Lost => {
                        fate = Fate::Lost;
                        break;
                    }
                }
            }
            let tr = env.loc.track(start, target);
            match tr.end {
                TrackEnd::Reached => {
                    let bk = book(&mut records, &mut weight, &p, sub, s.v, s.tau);
                    relax_response(&mut p.eddy, sub, s.tau);
                    p.temp = bk.0;
                    p.d = bk.1;
                    p.wet = bk.3;
                    vapour_total += bk.2;
                    if any_datum {
                        self.crossings(
                            &mut cross,
                            &p,
                            substeps,
                            (p.x, p.cell),
                            (target, tr.position.cell),
                            t_sub,
                            sub,
                            &vel,
                        );
                    }
                    p.x = target;
                    p.v = s.v;
                    p.cell = tr.position.cell;
                    left -= sub;
                }
                TrackEnd::Boundary { face } => {
                    // the time to the face: the chord fraction of the
                    // sub-step (the sub-step is a fraction of a cell)
                    let thit = tr.fraction * sub;
                    let sh = parcel_step_drag(&input(thit), drag);
                    let bk = book(&mut records, &mut weight, &p, thit, sh.v, sh.tau);
                    relax_response(&mut p.eddy, thit, sh.tau);
                    p.temp = bk.0;
                    p.d = bk.1;
                    p.wet = bk.3;
                    vapour_total += bk.2;
                    if any_datum {
                        self.crossings(
                            &mut cross,
                            &p,
                            substeps,
                            (p.x, p.cell),
                            (tr.position.x, tr.position.cell),
                            t_sub,
                            thit,
                            &vel,
                        );
                    }
                    p.x = tr.position.x;
                    p.v = sh.v;
                    p.cell = tr.position.cell;
                    left -= thit;
                    let m_now = self.m_one(&p);
                    match self.hit_boundary(
                        env,
                        &mut p,
                        face,
                        h,
                        &mut cross,
                        substeps,
                        t1 - left,
                        &mut walls,
                        m_now,
                        &mut hits,
                    ) {
                        Some(f) => {
                            fate = f;
                            break;
                        }
                        None => rebounds += 1,
                    }
                }
                TrackEnd::Processor { .. } | TrackEnd::Lost => {
                    // the walk failed: one search for the target
                    match env.loc.locate_search(target) {
                        Some(c) => {
                            let bk = book(&mut records, &mut weight, &p, sub, s.v, s.tau);
                            relax_response(&mut p.eddy, sub, s.tau);
                            p.temp = bk.0;
                            p.d = bk.1;
                            p.wet = bk.3;
                            vapour_total += bk.2;
                            if any_datum {
                                self.crossings(
                                    &mut cross,
                                    &p,
                                    substeps,
                                    (p.x, p.cell),
                                    (target, c),
                                    t_sub,
                                    sub,
                                    &vel,
                                );
                            }
                            p.x = target;
                            p.v = s.v;
                            p.cell = c;
                            left -= sub;
                        }
                        None => {
                            fate = Fate::Lost;
                            break;
                        }
                    }
                }
            }
        }
        if fate == Fate::Active
            && let Some(pre) = pending.take()
        {
            let l = left.max(0.0);
            self.break_up(
                &mut p,
                &pre,
                pre.left - l,
                t1 - l,
                l,
                &mut kids,
                &mut counts,
            );
        }
        p.eddy.left -= last_left - left;
        // the children, each from its birth to the end of the step (they
        // shed no children of their own)
        let kids_shed = kids.len() as u64;
        let kids: Vec<Outcome> = kids
            .into_iter()
            .map(|(c, l)| self.track(env, gas, c, l, t1, opts))
            .collect();
        p.face = None;
        if fate == Fate::Active && p.d <= 0.0 {
            fate = Fate::Evaporated;
        }
        // the slopes with the mass at the end (SP5: the parcel may have
        // lost liquid; one that evaporated completely has none, D250)
        let m_end = self.m_one(&p);
        let c_end = self.c_one(&p);
        // a stream has no closing step: its vapour slopes stay the chords
        // to saturation, the stabilising part of the held sources (D260)
        if !opts.steady {
            // a wet solid can give back only its film water
            let held = if wet.is_some() {
                p.count * p.wet.water
            } else {
                m_end
            };
            crate::coupling::cap_vapour_slopes(&mut records, held);
        }
        if opts.steady {
            crate::coupling::set_slopes_local(&mut records, m_end, c_end);
        } else {
            crate::coupling::set_slopes(&mut records, m_end, c_end);
        }
        let used = time - left.max(0.0);
        if opts.paths {
            path.push(PathPoint {
                t: used,
                x: p.x,
                v: p.v,
                temp: p.temp,
            });
        }
        Outcome {
            p,
            fate,
            rebounds,
            substeps,
            cross,
            records,
            weight,
            walls,
            hits,
            used,
            vapour: vapour_total,
            path,
            kids,
            rt_breakups: counts[0],
            kids_shed,
            act_kids: counts[1],
            held_eddies,
            kernel: false,
        }
    }

    /// The longest sub-step in which blob `p` strips no more than the share
    /// `shed_fraction` of its injected liquid (D302), with the slip `u` and
    /// the gas density `rho_g`; `None` when it does not strip.
    fn shed_limit(&self, p: &One, u: f64, rho_g: f64, age: f64) -> Option<f64> {
        let rho_l = self.cfg.liquid.density;
        let (a, dadt) = if self.cfg.breakup.act() {
            let a = 0.5 * p.d * p.brk.kh;
            let s = self.strip(p, u, rho_g, age, age)?;
            let c = match s.by {
                brk::Mechanism::Aerodynamic => 1.0,
                _ => self.cfg.breakup.c_tcav,
            };
            (a, c * s.rate)
        } else {
            let (a, rc, tau) = self.kh_of(p, u, rho_g)?;
            (a, (a - rc) / tau)
        };
        let rate = p.count * rho_l * 4.0 * std::f64::consts::PI * a * a * dadt;
        let lim = self.cfg.breakup.shed_fraction * p.brk.m0 / rate;
        (lim.is_finite() && lim > 0.0).then_some(lim)
    }

    /// The KH-ACT stripping of blob `p` between the ages `t0` and `t1`
    /// (D307): the strongest of the aerodynamic, turbulence and cavitation
    /// mechanisms of its hole.
    fn strip(&self, p: &One, u: f64, rho_g: f64, t0: f64, t1: f64) -> Option<brk::Stripping> {
        let a = 0.5 * p.d * p.brk.kh;
        if a.is_nan() || a <= 0.0 {
            return None;
        }
        let l = &self.cfg.liquid;
        // (a parcel of the fog has no hole: no stripping)
        let inj = self.cfg.injectors.get((p.id >> 48) as usize)?;
        let kh = self.kh_of(p, u, rho_g).map(|(_, rc, tau)| (rc, tau));
        let turb = inj.nozzle_turbulence(p.brk.u0);
        let cav = inj.cavitation(l.density, l.vapour_pressure);
        brk::act_strip(
            a,
            kh,
            turb.as_ref(),
            cav.as_ref(),
            self.cfg.breakup.c_tcav,
            t0.max(0.0),
            t1.max(0.0),
        )
    }

    /// The KH radius a of parcel `p` (the radius of a drop; the stripped
    /// radius of a blob), its child radius r_c = B₀ Λ and breakup time τ,
    /// when r_c < a (D301).
    fn kh_of(&self, p: &One, u: f64, rho_g: f64) -> Option<(f64, f64, f64)> {
        let b = &self.cfg.breakup;
        let a = 0.5 * p.d * p.brk.kh;
        if a.is_nan() || a <= 0.0 {
            return None;
        }
        let w = brk::kh_wave(&self.drop_input(a, u, rho_g));
        let rc = b.b0 * w.lambda;
        if rc.is_nan() || rc >= a {
            return None;
        }
        let tau = brk::kh_time(a, &w, b.b1);
        (tau > 0.0 && tau.is_finite()).then_some((a, rc, tau))
    }

    /// The factor on the sphere drag of parcel `p` in the gas `gs`: that of
    /// the crowd in a dense flow; else 1 for a sphere,
    /// 1 + 2.632 y with the dynamic drag (D303), the Corrected Distortion
    /// factor (viscous drop and spheroid, D316) at the Reynolds number of
    /// the slip at the start of the sub-step.
    fn drag_factor(&self, p: &One, gs: &GasState) -> f64 {
        let (u, rho_g, mu_g) = (gs.u, gs.rho, gs.mu);
        if let Some(d) = &self.cfg.dense {
            let slip = norm([u[0] - p.v[0], u[1] - p.v[1], u[2] - p.v[2]]);
            let re = rho_g * p.d * slip / mu_g;
            return foehncraft_kernels::dense_bed::drag_factor(d.drag.code(), gs.void, re)
                / drag_correction(re);
        }
        match self.cfg.breakup.drag {
            crate::config::DragLaw::Sphere => 1.0,
            crate::config::DragLaw::Dynamic => brk::dynamic_drag(p.brk.y),
            crate::config::DragLaw::CorrectedDistortion => {
                let slip = norm([u[0] - p.v[0], u[1] - p.v[1], u[2] - p.v[2]]);
                let re = rho_g * p.d * slip / mu_g;
                let lambda = self.liquid_viscosity(p.temp) / mu_g;
                cdm::drag_factor(re, lambda, p.brk.y)
            }
        }
    }

    /// The viscosity of the liquid at `t` (Pa s) for the viscosity ratio of
    /// the Corrected Distortion model: of the library liquid at the drop's
    /// temperature, else the constant `[spray.liquid] viscosity`.
    fn liquid_viscosity(&self, t: f64) -> f64 {
        let l = &self.cfg.liquid;
        l.data()
            .map_or(l.viscosity.unwrap_or(f64::NAN), |d| d.viscosity(t))
    }

    fn drop_input(&self, a: f64, u: f64, rho_g: f64) -> brk::DropInput {
        let l = &self.cfg.liquid;
        brk::DropInput {
            a,
            u,
            rho_l: l.density,
            rho_g,
            sigma: l.surface_tension.unwrap_or(f64::NAN),
            mu_l: l.viscosity.unwrap_or(f64::NAN),
        }
    }

    /// The breakup and distortion of parcel `p` over the sub-step `dt` that
    /// started in the state `pre` (SP6, D301 to D303); `now` is the time at
    /// its end, `left` the time left in the step. A blob that has stripped
    /// enough sheds a child parcel into `kids`.
    #[allow(clippy::too_many_arguments)]
    fn break_up(
        &self,
        p: &mut One,
        pre: &Pending,
        dt: f64,
        now: f64,
        left: f64,
        kids: &mut Vec<(One, f64)>,
        counts: &mut [u64; 2],
    ) {
        if !(dt > 0.0 && p.d > 0.0) {
            return;
        }
        let b = self.cfg.breakup;
        let rho_l = self.cfg.liquid.density;
        if b.distortion() {
            // TAB oscillator (O'Rourke and Amsden 1987), exact over the
            // sub-step; a drop distorted to y = 1 stays there
            let t = brk::tab_step(
                &self.drop_input(0.5 * p.d, pre.u, pre.rho_g),
                p.brk.y,
                p.brk.ydot,
                dt,
            );
            p.brk.y = t.y;
            p.brk.ydot = t.ydot;
            if p.brk.y > 1.0 {
                p.brk.y = 1.0;
                p.brk.ydot = 0.0;
            }
        }
        if !b.on() {
            return;
        }
        let sigma = self.cfg.liquid.surface_tension.unwrap_or(f64::NAN);
        // Rayleigh-Taylor beyond the breakup length (D302, Beale and Reitz
        // 1999): the wave grows while it fits on the drop; after C_τ/Ω_RT
        // the drop breaks into drops of the size C_RT Λ_RT (a parcel of the
        // fog has no nozzle and no breakup length: it stays whole)
        let Some(inj) = self.cfg.injectors.get((p.id >> 48) as usize) else {
            return;
        };
        let r = [
            p.x[0] - inj.position[0],
            p.x[1] - inj.position[1],
            p.x[2] - inj.position[2],
        ];
        let d0 = inj.hole_diameter.unwrap_or(inj.diameter);
        let lb = brk::breakup_length(b.c_bl(), rho_l, pre.rho_g, d0);
        if norm(r) >= lb {
            // the deceleration by the drag: the slip over the response time
            let g_t = pre.u / pre.tau;
            match brk::rt_wave(g_t, rho_l, pre.rho_g, sigma) {
                Some(w) if b.c_rt * w.lambda < p.d => {
                    p.brk.rt += dt;
                    if p.brk.rt >= b.c_tau / w.omega {
                        let dn = b.c_rt * w.lambda;
                        let q = p.d / dn;
                        p.count *= q * q * q;
                        p.d = dn;
                        p.brk = BreakupState {
                            m0: p.brk.m0,
                            kids: p.brk.kids,
                            ..BreakupState::default()
                        };
                        counts[0] += 1;
                        return;
                    }
                }
                _ => p.brk.rt = 0.0,
            }
        }
        // Kelvin-Helmholtz (D301); a blob of kh-act also by the nozzle
        // turbulence and the cavitation (D307)
        let (an, rc, act) = if b.act() && p.brk.blob {
            let age = now - p.born;
            let Some(s) = self.strip(p, pre.u, pre.rho_g, age - dt, age) else {
                return;
            };
            (s.a, s.rc, s.by != brk::Mechanism::Aerodynamic)
        } else {
            let Some((a, rc, tau)) = self.kh_of(p, pre.u, pre.rho_g) else {
                return;
            };
            (brk::kh_radius(a, rc, tau, dt), rc, false)
        };
        if !p.brk.blob {
            let a = 0.5 * p.d;
            // a drop strips in place: smaller drops, more of them
            let q = a / an;
            p.count *= q * q * q;
            p.d = 2.0 * an;
            return;
        }
        // a blob keeps its liquid until the stripped share is shed as a
        // child parcel of drops of the radius r_c
        p.brk.kh = an / (0.5 * p.d);
        let k3 = p.brk.kh * p.brk.kh * p.brk.kh;
        let m = mass_of(p.d, p.count, rho_l);
        let shed = m * (1.0 - k3);
        if shed >= b.shed_fraction * p.brk.m0 && p.brk.kids < MAX_KIDS {
            p.brk.kids += 1;
            if act {
                counts[1] += 1;
            }
            let dc = 2.0 * rc;
            kids.push((
                One {
                    id: child_id(p.id, p.brk.kids),
                    x: p.x,
                    v: p.v,
                    d: dc,
                    count: shed / (rho_l * std::f64::consts::PI / 6.0 * dc * dc * dc),
                    born: now,
                    temp: p.temp,
                    eddy: p.eddy,
                    brk: BreakupState {
                        m0: shed,
                        ..BreakupState::default()
                    },
                    wet: Wet::default(),
                    cell: p.cell,
                    face: p.face,
                },
                left,
            ));
            p.d *= p.brk.kh;
            p.brk.kh = 1.0;
        }
        // a blob too small to shed another child strips in place from now
        if mass_of(p.d, p.count, rho_l) < b.shed_fraction * p.brk.m0 || p.brk.kids >= MAX_KIDS {
            let k = p.brk.kh;
            p.count /= k * k * k;
            p.d *= k;
            p.brk.kh = 1.0;
            p.brk.blob = false;
        }
    }

    /// A parcel `p` at boundary face `face`: books the arrival at the
    /// datums, then sticks, escapes, or bounces back (adding the impulse of
    /// the wall to `walls`). Returns the fate when the parcel leaves the
    /// flow, `None` after a bounce.
    #[allow(clippy::too_many_arguments)]
    fn hit_boundary(
        &self,
        env: &Env,
        p: &mut One,
        face: usize,
        h: f64,
        cross: &mut Vec<Crossing>,
        substeps: u64,
        t: f64,
        walls: &mut [f64; 3],
        mass: f64,
        hits: &mut Vec<(u32, f64, bool)>,
    ) -> Option<Fate> {
        let any_datum = !self.datums.is_empty();
        let rule = self.rule_of(env, face);
        let bnd = env.mesh.boundary_of(face);
        let mut captured = false;
        if let (Some(m), Some(b)) = (self.wet_material(), bnd)
            && matches!(rule.mode, BoundaryMode::Rebound | BoundaryMode::Stick)
        {
            // the stickiness at a wall hit (A4): a wall deposit risk
            // (outlets and symmetry planes are not walls)
            let sticky = p.wet.state(p.temp).stickiness(&m) > 0.0;
            hits.push((b as u32, mass, sticky));
            // wall capture: a sticky particle, or one too slow to bounce
            // off, stays on a rebound wall as a deposit
            if let Some(w) = &self.cfg.wet_solid
                && rule.mode == BoundaryMode::Rebound
            {
                let n = unit(env.geo.face_area[face]);
                let vn = (p.v[0] * n[0] + p.v[1] * n[1] + p.v[2] * n[2]).abs();
                captured = (w.capture_sticky && sticky) || vn < w.capture_speed;
            }
        }
        if any_datum && let Some(b) = bnd {
            self.boundary_crossing(cross, p, substeps, b, 1, t);
        }
        if captured {
            return Some(Fate::Stuck(face));
        }
        match rule.mode {
            BoundaryMode::Stick => Some(Fate::Stuck(face)),
            BoundaryMode::Escape => Some(Fate::Escaped(face)),
            BoundaryMode::Rebound | BoundaryMode::Mirror => {
                let a = env.geo.face_area[face];
                let n = unit(a);
                let vn = p.v[0] * n[0] + p.v[1] * n[1] + p.v[2] * n[2];
                let (en, et) = if rule.mode == BoundaryMode::Mirror {
                    (1.0, 1.0)
                } else {
                    (rule.e_normal, rule.e_tangential)
                };
                for ((vk, nk), wk) in p.v.iter_mut().zip(n).zip(walls.iter_mut()) {
                    let vt = *vk - vn * nk;
                    let v1 = et * vt - en * vn * nk;
                    *wk += mass * (v1 - *vk);
                    *vk = v1;
                }
                if rule.mode == BoundaryMode::Mirror {
                    // the parcel goes on in the mirror image of the flow,
                    // and so does its eddy: without it the fluctuation
                    // drives a small drop back into the plane at once, and
                    // it bounces in tiny sub-steps for the eddy's life
                    let un = p.eddy.u[0] * n[0] + p.eddy.u[1] * n[1] + p.eddy.u[2] * n[2];
                    for (uk, nk) in p.eddy.u.iter_mut().zip(n) {
                        *uk -= 2.0 * un * nk;
                    }
                    // and the parcel's response to it (D330)
                    let vn = p.eddy.v[0] * n[0] + p.eddy.v[1] * n[1] + p.eddy.v[2] * n[2];
                    for (vk, nk) in p.eddy.v.iter_mut().zip(n) {
                        *vk -= 2.0 * vn * nk;
                    }
                }
                // a hair inside the cell, so the next track starts in it
                let eps = 1e-6 * h;
                for (xk, nk) in p.x.iter_mut().zip(n) {
                    *xk -= eps * nk;
                }
                p.face = None;
                if any_datum && let Some(b) = bnd {
                    self.boundary_crossing(cross, p, substeps, b, -1, t);
                }
                None
            }
        }
    }

    /// The state for a restart file: the parcels, the counters of the
    /// injectors and the tallies (JSON, `foehncraft.spray-state`).
    pub fn state(&self) -> Result<Vec<u8>> {
        Ok(serde_json::to_vec(&Saved {
            format: FORMAT.into(),
            version: 1,
            time: self.time,
            injectors: self.injectors.clone(),
            parcels: self.parcels.clone(),
            tally: self.tally.clone(),
            datums: self.datum_tally.clone(),
        })?)
    }

    /// Restores the state of [`state`](Self::state); the cells of the
    /// parcels are found again from their positions (the mesh may be
    /// numbered differently).
    pub fn restore(&mut self, env: &Env, bytes: &[u8]) -> Result<()> {
        let s: Saved = serde_json::from_slice(bytes)?;
        if s.format != FORMAT || s.version != 1 {
            bail!(
                "the restart holds a spray state of format {} version {}",
                s.format,
                s.version
            );
        }
        let names: Vec<&str> = s.injectors.iter().map(|i| i.name.as_str()).collect();
        let mine: Vec<&str> = self.injectors.iter().map(|i| i.name.as_str()).collect();
        if names != mine {
            bail!("the restart's injectors {names:?} differ from the case's {mine:?}");
        }
        if s.tally.deposited_mass.len() != self.boundary_names.len() {
            bail!("the restart's spray tally has another number of boundaries");
        }
        let mut parcels = s.parcels;
        if parcels.temp.len() != parcels.len() {
            // a restart written before SP2b: the injection temperature
            parcels.temp = parcels
                .id
                .iter()
                .map(|&id| {
                    self.cfg
                        .injectors
                        .get((id >> 48) as usize)
                        .and_then(|inj| inj.temperature)
                        .unwrap_or(self.cfg.liquid.temperature)
                })
                .collect();
        }
        if parcels.eddy.len() != parcels.len() {
            // a restart written before SP2c: every parcel starts a new eddy
            parcels.eddy = vec![Eddy::default(); parcels.len()];
        }
        if parcels.brk.len() != parcels.len() {
            // a restart written before SP6: undistorted drops
            parcels.brk = vec![BreakupState::default(); parcels.len()];
        }
        if parcels.wet.len() != parcels.len() {
            // a restart written before the wet solids: droplets
            parcels.wet = vec![Wet::default(); parcels.len()];
        }
        parcels.cell = Vec::with_capacity(parcels.len());
        for x in &parcels.x {
            match env.loc.locate_search(*x) {
                Some(c) => parcels.cell.push(c as u32),
                None => bail!("a parcel of the restart lies outside the mesh at {x:?}"),
            }
        }
        self.injectors = s.injectors;
        self.parcels = parcels;
        self.parcels_changed();
        self.tally = s.tally;
        self.time = s.time;
        // the sums of the datums of the same name continue; a new datum
        // starts at the restart time
        for (d, t) in self.datums.iter().zip(self.datum_tally.iter_mut()) {
            *t = s
                .datums
                .iter()
                .find(|x| x.name == d.name && x.total.all.hist_n.len() == d.hist.bins)
                .cloned()
                .unwrap_or_else(|| DatumTally::new(&d.name, &d.hist, s.time));
        }
        Ok(())
    }

    /// Writes the parcels to a VTKHDF `PolyData` file (D75 attributes).
    #[cfg(feature = "hdf5")]
    pub fn write(&self, path: &std::path::Path, case: &str, step: u64) -> Result<()> {
        use foehncraft_mesh::vtkhdf::{Attr, PointField, write_points};
        let n = self.parcels.len();
        let vel: Vec<f64> = self.parcels.v.iter().flatten().copied().collect();
        let id: Vec<f64> = self.parcels.id.iter().map(|&i| i as f64).collect();
        let age: Vec<f64> = self.parcels.born.iter().map(|b| self.time - b).collect();
        let injector: Vec<f64> = self.parcels.id.iter().map(|&i| (i >> 48) as f64).collect();
        // the running number within the injector (the low 48 bits, exact in
        // a double; `parcel_id` of the reserved fog slot 65535 is not)
        let number: Vec<f64> = self
            .parcels
            .id
            .iter()
            .map(|&i| (i & ((1u64 << 48) - 1)) as f64)
            .collect();
        let distortion: Vec<f64> = self.parcels.brk.iter().map(|b| b.y).collect();
        let mut fields = vec![
            PointField {
                name: "velocity",
                values: &vel,
                components: 3,
            },
            PointField {
                name: "diameter",
                values: &self.parcels.d,
                components: 1,
            },
            PointField {
                name: "temperature",
                values: &self.parcels.temp,
                components: 1,
            },
            PointField {
                name: "droplets",
                values: &self.parcels.count,
                components: 1,
            },
            PointField {
                name: "age",
                values: &age,
                components: 1,
            },
            PointField {
                name: "parcel_id",
                values: &id,
                components: 1,
            },
            PointField {
                name: "injector",
                values: &injector,
                components: 1,
            },
            PointField {
                name: "parcel_number",
                values: &number,
                components: 1,
            },
        ];
        if self.cfg.breakup.distortion() {
            fields.push(PointField {
                name: "distortion",
                values: &distortion,
                components: 1,
            });
        }
        // the wet solid (sugar drying, variant A): moisture, film state,
        // glass transition and stickiness of each parcel
        let wet_fields: Vec<(&'static str, Vec<f64>)> = match self.wet_material() {
            Some(m) => {
                let st = |i: usize| self.parcels.wet[i].state(self.parcels.temp[i]);
                let col = |f: &dyn Fn(&foehncraft_kernels::wet_particle::WetState) -> f64| {
                    (0..n).map(|i| f(&st(i))).collect::<Vec<f64>>()
                };
                vec![
                    ("moisture", col(&|s| s.moisture_wet())),
                    ("moisture_dry_basis", col(&|s| s.moisture())),
                    ("film_solids", col(&|s| s.film_solid_fraction())),
                    ("core_mass", col(&|s| s.core)),
                    ("solid_mass", col(&|s| s.core + s.dissolved)),
                    // the outer diameter over the feed's (shrinkage)
                    (
                        "shrinkage",
                        col(&|s| {
                            if s.d0 > 0.0 {
                                s.diameter(&m) / s.d0
                            } else {
                                1.0
                            }
                        }),
                    ),
                    ("glass_transition", col(&|s| s.glass_transition(&m))),
                    (
                        "stickiness",
                        // T − T_g − ΔT_sticky; −1000 K without a film
                        col(&|s| s.stickiness(&m).max(-1000.0)),
                    ),
                    (
                        "sticky",
                        col(&|s| if s.stickiness(&m) > 0.0 { 1.0 } else { 0.0 }),
                    ),
                ]
            }
            None => Vec::new(),
        };
        for (name, values) in &wet_fields {
            fields.push(PointField {
                name,
                values,
                components: 1,
            });
        }
        let mirrors = format_mirrors(&self.mirror_planes());
        let mut attrs = vec![
            ("format", Attr::Str("foehncraft.parcels")),
            ("format_version", Attr::U64(1)),
            ("case", Attr::Str(case)),
            ("step", Attr::U64(step)),
            ("time", Attr::F64(self.time)),
            ("liquid", Attr::Str(&self.cfg.liquid.name)),
            ("liquid_density", Attr::F64(self.cfg.liquid.density)),
            ("units", Attr::Str("m, m/s, K, s, droplets")),
            ("parcels", Attr::U64(n as u64)),
        ];
        // the mirror planes of the ECN projection, for `post.droplets`
        if self.ecn_mirrors.iter().any(|m| !m.is_empty()) {
            attrs.push(("ecn_mirrors", Attr::Str(&mirrors)));
        }
        write_points(path, &self.parcels.x, &fields, &attrs)
    }
}

/// Per injector of `cfg`: parcels and liquid in the flow, the liquid
/// penetration and the farthest parcel (D265), from the identities,
/// positions and masses of parcels (in the flow, or of a parcel file);
/// `released` the counters of the injectors when known.
pub fn injector_stats(
    cfg: &SpraySection,
    id: &[u64],
    x: &[[f64; 3]],
    mass: &[f64],
    released: Option<&[u64]>,
) -> Vec<InjectorStats> {
    injector_stats_mirrored(cfg, id, x, mass, released, &[])
}

/// [`injector_stats`] with the liquid lengths of `[spray.ecn]` from the
/// parcels and their mirror images across `mirrors` (per injector, the
/// planes of [`axis_mirrors`]; a missing entry: none).
pub fn injector_stats_mirrored(
    cfg: &SpraySection,
    id: &[u64],
    x: &[[f64; 3]],
    mass: &[f64],
    released: Option<&[u64]>,
    mirrors: &[Vec<MirrorPlane>],
) -> Vec<InjectorStats> {
    let frac = cfg.penetration_fraction;
    cfg.injectors
        .iter()
        .enumerate()
        .map(|(ii, inj)| {
            let axis = unit(inj.direction);
            let mut pts: Vec<(f64, u64, f64)> = (0..id.len())
                .filter(|&i| (id[i] >> 48) as usize == ii)
                .map(|i| {
                    let r = [
                        x[i][0] - inj.position[0],
                        x[i][1] - inj.position[1],
                        x[i][2] - inj.position[2],
                    ];
                    let dist = match cfg.penetration {
                        Penetration::Axial => r[0] * axis[0] + r[1] * axis[1] + r[2] * axis[2],
                        Penetration::Radial => norm(r),
                    };
                    (dist, id[i], mass[i])
                })
                .collect();
            pts.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let total: f64 = pts.iter().map(|p| p.2).sum();
            let mut cum = 0.0;
            let mut pen = 0.0;
            for p in &pts {
                cum += p.2;
                pen = p.0;
                if cum >= frac * total {
                    break;
                }
            }
            let liquid_length = match &cfg.ecn {
                Some(e) => {
                    let own: Vec<usize> = (0..id.len())
                        .filter(|&i| (id[i] >> 48) as usize == ii)
                        .collect();
                    let m = mirrors.get(ii).map_or(&[][..], |v| &v[..]);
                    plv_lengths_mirrored(e, inj, cfg.liquid.density, &own, id, x, mass, m)
                }
                None => Vec::new(),
            };
            InjectorStats {
                name: inj.name.clone(),
                released: released.and_then(|r| r.get(ii).copied()).unwrap_or(0),
                parcels: pts.len() as u64,
                mass: total,
                penetration: if pts.is_empty() { 0.0 } else { pen },
                farthest: pts.last().map_or(0.0, |p| p.0),
                liquid_length,
                vapour_penetration: None,
            }
        })
        .collect()
}

/// The unit line of sight of `[spray.ecn]` for the unit axis `a`: the
/// given direction, or the coordinate axis most nearly perpendicular to
/// `a` (the first of equals), with its part along `a` removed.
pub fn line_of_sight(e: &crate::config::Ecn, a: [f64; 3]) -> [f64; 3] {
    let l = e.line_of_sight.unwrap_or_else(|| {
        let mut k = 0;
        for j in 1..3 {
            if a[j].abs() < a[k].abs() {
                k = j;
            }
        }
        let mut v = [0.0; 3];
        v[k] = 1.0;
        v
    });
    let d = l[0] * a[0] + l[1] * a[1] + l[2] * a[2];
    unit([l[0] - d * a[0], l[1] - d * a[1], l[2] - d * a[2]])
}

/// A flat boundary where the parcels mirror (a symmetry plane or a slip
/// wall) that contains the axis of an injector: the points x with
/// n·x = `offset`, n the unit `normal`. A half or quarter domain of a
/// round spray is cut by such planes; the ECN projection (D315) adds the
/// mirror images of the parcels across them, so that the projected
/// liquid volume is that of the whole spray, whatever the line of sight.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MirrorPlane {
    /// Unit normal.
    pub normal: [f64; 3],
    /// n·x of the points of the plane (m).
    pub offset: f64,
}

/// The most images of a spray the mirror planes may generate: the whole
/// spray from a sector between two mirror planes at 180°/n has 2n.
pub const MAX_IMAGES: usize = 64;

/// One image x' = m x + c of the spray.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Image {
    m: [[f64; 3]; 3],
    c: [f64; 3],
}

impl Image {
    /// The spray itself.
    pub(crate) fn identity() -> Self {
        Image {
            m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            c: [0.0; 3],
        }
    }

    /// The rotation or reflection m.
    pub(crate) fn rotation(&self) -> &[[f64; 3]; 3] {
        &self.m
    }

    /// The vector v taken back, mᵀ v.
    pub(crate) fn turn_back(&self, v: [f64; 3]) -> [f64; 3] {
        let m = &self.m;
        [
            m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2],
            m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2],
            m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2],
        ]
    }

    /// The point whose image is `x`, mᵀ (x − c).
    pub(crate) fn back(&self, x: [f64; 3]) -> [f64; 3] {
        self.turn_back([x[0] - self.c[0], x[1] - self.c[1], x[2] - self.c[2]])
    }

    fn apply(&self, x: [f64; 3]) -> [f64; 3] {
        let m = &self.m;
        [
            m[0][0] * x[0] + m[0][1] * x[1] + m[0][2] * x[2] + self.c[0],
            m[1][0] * x[0] + m[1][1] * x[1] + m[1][2] * x[2] + self.c[1],
            m[2][0] * x[0] + m[2][1] * x[1] + m[2][2] * x[2] + self.c[2],
        ]
    }
}

/// The images of the spray that the reflections across `planes` generate,
/// the identity first (the group closure, in a fixed order); `None` when
/// they do not close within [`MAX_IMAGES`] (two planes at an angle that is
/// not 180°/n, or parallel planes apart).
fn mirror_images(planes: &[MirrorPlane]) -> Option<Vec<Image>> {
    mirror_images_within(planes, MAX_IMAGES)
}

/// As [`mirror_images`] with at most `most` images.
pub(crate) fn mirror_images_within(planes: &[MirrorPlane], most: usize) -> Option<Vec<Image>> {
    let one = Image::identity();
    let reflections: Vec<Image> = planes
        .iter()
        .map(|p| {
            let n = p.normal;
            let mut m = [[0.0; 3]; 3];
            for (i, row) in m.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v = f64::from(u8::from(i == j)) - 2.0 * n[i] * n[j];
                }
            }
            Image {
                m,
                c: [
                    2.0 * p.offset * n[0],
                    2.0 * p.offset * n[1],
                    2.0 * p.offset * n[2],
                ],
            }
        })
        .collect();
    let scale = 1.0 + planes.iter().map(|p| p.offset.abs()).fold(0.0, f64::max);
    let same = |a: &Image, b: &Image| {
        (0..3).all(|i| {
            (0..3).all(|j| (a.m[i][j] - b.m[i][j]).abs() <= 1e-9)
                && (a.c[i] - b.c[i]).abs() <= 1e-9 * scale
        })
    };
    let mut set = vec![one];
    let mut k = 0;
    while k < set.len() {
        let g = set[k];
        for r in &reflections {
            // r after g
            let mut h = Image {
                m: [[0.0; 3]; 3],
                c: r.apply(g.c),
            };
            for i in 0..3 {
                for j in 0..3 {
                    h.m[i][j] = (0..3).map(|l| r.m[i][l] * g.m[l][j]).sum();
                }
            }
            if !set.iter().any(|s| same(s, &h)) {
                if set.len() == most {
                    return None;
                }
                set.push(h);
            }
        }
        k += 1;
    }
    Some(set)
}

/// The number of images of the spray (with itself) that the reflections
/// across `planes` generate: 1 without planes, 2 for a half domain, 4 for
/// a quarter, 2n for a sector between planes at 180°/n; `None` when they
/// do not close within [`MAX_IMAGES`].
pub fn mirror_image_count(planes: &[MirrorPlane]) -> Option<usize> {
    mirror_images(planes).map(|v| v.len())
}

/// The flat boundaries of `env` where the parcels mirror (by `rules`) that
/// contain the axis of `inj`, with their names: the faces of the boundary
/// lie in one plane, its normal is across the axis, and the nozzle lies on
/// it within half the hole diameter (or `diameter`; at least 10⁻⁴ of the
/// boundary's size). The planes of the ECN projection (D315).
pub fn axis_mirrors(
    env: &Env,
    rules: &[BoundaryRule],
    inj: &Injector,
) -> Vec<(String, MirrorPlane)> {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let axis = unit(inj.direction);
    let mut out = Vec::new();
    for (b, rule) in env.mesh.boundaries.iter().zip(rules) {
        if rule.mode != BoundaryMode::Mirror {
            continue;
        }
        let Some((p, ext, true)) = plane_of(env, b.range()) else {
            continue;
        };
        let tol = (0.5 * inj.hole_diameter.unwrap_or(inj.diameter)).max(1e-4 * ext);
        if dot(p.normal, axis).abs() <= 1e-6
            && (dot(p.normal, inj.position) - p.offset).abs() <= tol
        {
            out.push((b.name.clone(), p));
        }
    }
    out
}

/// The plane through the first face of the faces `range`, the extent of the
/// faces (m), and whether all of them lie in that plane; `None` without
/// faces.
fn plane_of(env: &Env, range: std::ops::Range<usize>) -> Option<(MirrorPlane, f64, bool)> {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let faces: Vec<usize> = range
        .filter(|&f| norm(env.geo.face_area[f]) > 0.0)
        .collect();
    let &f0 = faces.first()?;
    let n = unit(env.geo.face_area[f0]);
    let c0 = env.geo.face_centroid[f0];
    let d = dot(n, c0);
    let ext = faces
        .iter()
        .map(|&f| {
            let c = env.geo.face_centroid[f];
            norm([c[0] - c0[0], c[1] - c0[1], c[2] - c0[2]])
        })
        .fold(0.0, f64::max);
    let flat = faces.iter().all(|&f| {
        1.0 - dot(unit(env.geo.face_area[f]), n) <= 1e-8
            && (dot(n, env.geo.face_centroid[f]) - d).abs() <= 1e-7 * ext
    });
    Some((
        MirrorPlane {
            normal: n,
            offset: d,
        },
        ext,
        flat,
    ))
}

/// The flat boundaries where the parcels mirror (by `rules`): the planes
/// the spreading of the exchange reflects at (SA4 part 2, D316). Planes
/// that coincide count once; a curved slip wall cuts the sphere like a
/// wall.
pub(crate) fn flat_mirrors(env: &Env, rules: &[BoundaryRule]) -> Vec<MirrorPlane> {
    let mut out: Vec<MirrorPlane> = Vec::new();
    for (b, rule) in env.mesh.boundaries.iter().zip(rules) {
        if rule.mode != BoundaryMode::Mirror {
            continue;
        }
        let Some((p, ext, true)) = plane_of(env, b.range()) else {
            continue;
        };
        let same = |q: &MirrorPlane| {
            (0..3).all(|i| (q.normal[i] - p.normal[i]).abs() <= 1e-8)
                && (q.offset - p.offset).abs() <= 1e-7 * ext
        };
        if !out.iter().any(same) {
            out.push(p);
        }
    }
    out
}

/// The mirror planes of [`Spray::ecn_mirrors`] as text for the parcel file
/// (attribute `ecn_mirrors`): per injector, in order, separated by `|`,
/// the planes `nx ny nz d` separated by `;`.
pub fn format_mirrors(m: &[Vec<MirrorPlane>]) -> String {
    m.iter()
        .map(|planes| {
            planes
                .iter()
                .map(|p| {
                    format!(
                        "{} {} {} {}",
                        p.normal[0], p.normal[1], p.normal[2], p.offset
                    )
                })
                .collect::<Vec<_>>()
                .join(";")
        })
        .collect::<Vec<_>>()
        .join("|")
}

/// Reads the text of [`format_mirrors`]; a broken entry is an error.
pub fn parse_mirrors(s: &str) -> Result<Vec<Vec<MirrorPlane>>> {
    s.split('|')
        .map(|inj| {
            inj.split(';')
                .filter(|p| !p.trim().is_empty())
                .map(|p| {
                    let v: Vec<f64> = p
                        .split_whitespace()
                        .map(str::parse)
                        .collect::<std::result::Result<_, _>>()
                        .map_err(|e| anyhow::anyhow!("mirror plane `{p}`: {e}"))?;
                    match v[..] {
                        [a, b, c, d] => Ok(MirrorPlane {
                            normal: [a, b, c],
                            offset: d,
                        }),
                        _ => bail!("mirror plane `{p}`: four numbers expected"),
                    }
                })
                .collect()
        })
        .collect()
}

/// The projected liquid volume of the parcels `own` of injector `inj`
/// (D315): the liquid volume m/ρ_l of each parcel in square bins of size
/// `e.bin` in the plane of the axis and the direction across both the axis
/// and the line of sight (the volume along the line of sight sums into
/// one bin), over the bin area. Returns per axial bin (from the nozzle,
/// index 0 = [0, bin)) the largest PLV across (m), summed in the order of
/// the parcel identities.
pub fn plv_profile(
    e: &crate::config::Ecn,
    inj: &Injector,
    rho_l: f64,
    own: &[usize],
    id: &[u64],
    x: &[[f64; 3]],
    mass: &[f64],
) -> Vec<f64> {
    plv_profile_mirrored(e, inj, rho_l, own, id, x, mass, &[])
}

/// [`plv_profile`] with the mirror images of the parcels across `mirrors`
/// (the planes of [`axis_mirrors`]): each parcel adds its volume at its
/// position and at each image, in a fixed order. Planes whose images do
/// not close are left out ([`Spray::new`] refuses them).
#[allow(clippy::too_many_arguments)]
pub fn plv_profile_mirrored(
    e: &crate::config::Ecn,
    inj: &Injector,
    rho_l: f64,
    own: &[usize],
    id: &[u64],
    x: &[[f64; 3]],
    mass: &[f64],
    mirrors: &[MirrorPlane],
) -> Vec<f64> {
    let a = unit(inj.direction);
    let l = line_of_sight(e, a);
    // across the axis and the line of sight
    let b = unit([
        a[1] * l[2] - a[2] * l[1],
        a[2] * l[0] - a[0] * l[2],
        a[0] * l[1] - a[1] * l[0],
    ]);
    let images = mirror_images(mirrors).unwrap_or_else(|| mirror_images(&[]).unwrap_or_default());
    let mut ix = own.to_vec();
    ix.sort_by_key(|&i| id[i]);
    let mut bins: BTreeMap<(i64, i64), f64> = BTreeMap::new();
    for i in ix {
        for g in &images {
            let p = g.apply(x[i]);
            let r = [
                p[0] - inj.position[0],
                p[1] - inj.position[1],
                p[2] - inj.position[2],
            ];
            let s = r[0] * a[0] + r[1] * a[1] + r[2] * a[2];
            if s < 0.0 {
                continue;
            }
            let t = r[0] * b[0] + r[1] * b[1] + r[2] * b[2];
            let key = ((s / e.bin).floor() as i64, (t / e.bin).floor() as i64);
            *bins.entry(key).or_insert(0.0) += mass[i] / rho_l;
        }
    }
    let n = bins.keys().map(|k| k.0 + 1).max().unwrap_or(0).max(0) as usize;
    let mut prof = vec![0.0f64; n];
    let area = e.bin * e.bin;
    for (&(i, _), &v) in &bins {
        let p = &mut prof[i as usize];
        *p = p.max(v / area);
    }
    prof
}

/// The liquid length per PLV threshold of `e` (m, D315): the farthest
/// axial position where the PLV profile of [`plv_profile`] falls to the
/// threshold, linear between the bin centres of the last bin at or above
/// it and the next one (beyond the last bin the profile is zero, so the
/// length lies at most 1.5 bins past the farthest parcel); 0 when no bin
/// reaches it.
pub fn plv_lengths(
    e: &crate::config::Ecn,
    inj: &Injector,
    rho_l: f64,
    own: &[usize],
    id: &[u64],
    x: &[[f64; 3]],
    mass: &[f64],
) -> Vec<f64> {
    plv_lengths_mirrored(e, inj, rho_l, own, id, x, mass, &[])
}

/// [`plv_lengths`] on the profile of [`plv_profile_mirrored`].
#[allow(clippy::too_many_arguments)]
pub fn plv_lengths_mirrored(
    e: &crate::config::Ecn,
    inj: &Injector,
    rho_l: f64,
    own: &[usize],
    id: &[u64],
    x: &[[f64; 3]],
    mass: &[f64],
    mirrors: &[MirrorPlane],
) -> Vec<f64> {
    let prof = plv_profile_mirrored(e, inj, rho_l, own, id, x, mass, mirrors);
    e.plv
        .iter()
        .map(|&th| match prof.iter().rposition(|&p| p >= th) {
            None => 0.0,
            Some(k) => {
                let centre = (k as f64 + 0.5) * e.bin;
                let next = prof.get(k + 1).copied().unwrap_or(0.0);
                let w = (prof[k] - th) / (prof[k] - next);
                centre + w.clamp(0.0, 1.0) * e.bin
            }
        })
        .collect()
}

/// The moment sums of parcels given as arrays (a parcel file), summed in
/// the order of the identities, as the run sums them.
pub fn moments_of(
    spec: &crate::datum::HistSpec,
    id: &[u64],
    d: &[f64],
    count: &[f64],
    v: &[[f64; 3]],
    rho_p: f64,
) -> Moments {
    let mut ix: Vec<usize> = (0..id.len()).collect();
    ix.sort_by_key(|&i| id[i]);
    let mut m = Moments::new(spec);
    for i in ix {
        m.add(spec, d[i], count[i], mass_of(d[i], count[i], rho_p), v[i]);
    }
    m
}

/// The numbers of one injector (D265).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct InjectorStats {
    /// Name.
    pub name: String,
    /// Parcels released so far.
    pub released: u64,
    /// Parcels in the flow.
    pub parcels: u64,
    /// Liquid in the flow (kg).
    pub mass: f64,
    /// Liquid penetration (m): the distance within which the share
    /// `penetration_fraction` of the injector's liquid in the flow lies.
    pub penetration: f64,
    /// Distance of the farthest parcel (m); outlier-sensitive.
    pub farthest: f64,
    /// Liquid length per PLV threshold of `[spray.ecn]` (m, D315); empty
    /// without the table.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub liquid_length: Vec<f64>,
    /// Vapour penetration of `[spray.ecn]` (m, D315): set by the flow from
    /// the fuel mass fraction of the gas.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vapour_penetration: Option<f64>,
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = norm(a);
    [a[0] / n, a[1] / n, a[2] / n]
}

/// Two unit vectors orthogonal to `a` and to each other.
fn frame(a: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    // the axis least aligned with a
    let t = if a[0].abs() <= a[1].abs() && a[0].abs() <= a[2].abs() {
        [1.0, 0.0, 0.0]
    } else if a[1].abs() <= a[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let c = [
        a[1] * t[2] - a[2] * t[1],
        a[2] * t[0] - a[0] * t[2],
        a[0] * t[1] - a[1] * t[0],
    ];
    let e1 = unit(c);
    let e2 = [
        a[1] * e1[2] - a[2] * e1[1],
        a[2] * e1[0] - a[0] * e1[2],
        a[0] * e1[1] - a[1] * e1[0],
    ];
    (e1, e2)
}

/// Position, velocity and diameter of the parcel or stream `id` of the
/// injector `inj` (cone frame `(axis, e1, e2, cos_a)`) at the mass flow
/// `m_dot`, and the speed: a measured droplet of its sample table (D322), or
/// a direction of the cone and a size of its distribution from the
/// injector's position.
pub(crate) fn start(
    id: u64,
    inj: &crate::config::Injector,
    (axis, e1, e2, cos_a): ([f64; 3], [f64; 3], [f64; 3], f64),
    rho_p: f64,
    m_dot: f64,
) -> ([f64; 3], [f64; 3], f64, f64) {
    if let Some(table) = &inj.sample_data {
        let (x, v, d) = sampled(id, inj, table, axis);
        return (x, v, d, norm(v));
    }
    let dir = direction(id, axis, e1, e2, cos_a);
    let d = match &inj.size {
        Some(sz) => sz.quantile(rng::uniform_keyed([stream::SPRAY_INJECTION, id, 1, 0])),
        None => inj.fixed_diameter(),
    };
    let speed = inj.exit_speed(rho_p, m_dot);
    let v = [dir[0] * speed, dir[1] * speed, dir[2] * speed];
    (inj.position, v, d, speed)
}

/// The start of the parcel `id` drawn from the sample table of `inj`
/// (D322): position, velocity and diameter of one measured droplet, by mass,
/// on a random azimuth of the injector's sector.
fn sampled(
    id: u64,
    inj: &crate::config::Injector,
    table: &crate::config::Samples,
    axis: [f64; 3],
) -> ([f64; 3], [f64; 3], f64) {
    let s = table.pick(rng::uniform_keyed([stream::SPRAY_INJECTION, id, 2, 0]));
    let phi = inj.sector.to_radians() * rng::uniform_keyed([stream::SPRAY_INJECTION, id, 2, 1]);
    let (e1, e2) = sector_frame(axis);
    let (sp, cp) = phi.sin_cos();
    let mut x = inj.position;
    let mut v = [0.0; 3];
    for k in 0..3 {
        let radial = cp * e1[k] + sp * e2[k];
        let tangential = -sp * e1[k] + cp * e2[k];
        x[k] += s.r * radial;
        v[k] = s.u[0] * axis[k] + s.u[1] * radial + s.u[2] * tangential;
    }
    (x, v, s.d)
}

/// The frame of the azimuth of a sector (D322): e1 along the first global
/// axis least aligned with `a` (made normal to it), e2 = a × e1.
fn sector_frame(a: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let mut best = 0;
    for k in 1..3 {
        if a[k].abs() < a[best].abs() {
            best = k;
        }
    }
    let mut t = [0.0; 3];
    t[best] = 1.0;
    let dot = a[best];
    let e1 = unit([t[0] - dot * a[0], t[1] - dot * a[1], t[2] - dot * a[2]]);
    let e2 = [
        a[1] * e1[2] - a[2] * e1[1],
        a[2] * e1[0] - a[0] * e1[2],
        a[0] * e1[1] - a[1] * e1[0],
    ];
    (e1, e2)
}

/// A direction in the cone about `axis`, uniform in solid angle, from the
/// counter-based generator keyed by the parcel identity (D121).
fn direction(id: u64, axis: [f64; 3], e1: [f64; 3], e2: [f64; 3], cos_a: f64) -> [f64; 3] {
    if cos_a >= 1.0 {
        return axis;
    }
    let u1 = rng::uniform_keyed([stream::SPRAY_INJECTION, id, 0, 0]);
    let u2 = rng::uniform_keyed([stream::SPRAY_INJECTION, id, 0, 1]);
    let ct = 1.0 - u1 * (1.0 - cos_a);
    let st = (1.0 - ct * ct).max(0.0).sqrt();
    let phi = 2.0 * std::f64::consts::PI * u2;
    let (sp, cp) = phi.sin_cos();
    let mut d = [0.0; 3];
    for k in 0..3 {
        d[k] = ct * axis[k] + st * (cp * e1[k] + sp * e2[k]);
    }
    d
}

impl Injector {
    /// Droplets per parcel at the injector (at the constant mass flow).
    pub fn droplets_per_parcel(&self, rho_p: f64) -> f64 {
        let m = self.flow_share * self.mass_flow / self.parcels_per_second;
        m / (rho_p * std::f64::consts::PI / 6.0 * self.fixed_diameter().powi(3))
    }

    /// True for blob injection: a hole and no droplet size of its own.
    pub fn is_blob(&self) -> bool {
        self.hole_diameter.is_some() && self.size.is_none() && self.diameter == 0.0
    }

    /// The diameter of the droplets without a size distribution: `diameter`,
    /// or the blob diameter √C_a d_hole.
    pub fn fixed_diameter(&self) -> f64 {
        if self.diameter > 0.0 {
            self.diameter
        } else {
            self.blob_diameter().unwrap_or(0.0)
        }
    }

    /// The speed at the injector for the mass flow `m_dot` (kg/s): `speed`,
    /// or with a hole and without a speed U = ṁ/(ρ_l C_a A_hole) (D306).
    pub fn exit_speed(&self, rho_p: f64, m_dot: f64) -> f64 {
        match self.flow_area() {
            Some(a) if self.speed == 0.0 => m_dot / (rho_p * a),
            _ => self.speed,
        }
    }
}

/// Where a straight segment from a position first leaves its cell.
enum FirstFace {
    /// The target lies in the cell (or on its far side, in that cell).
    Reached(usize),
    /// Through an interior face at the segment fraction `lambda`, at `x`;
    /// `next` is the walk's tetrahedron in the cell behind it.
    Interior {
        lambda: f64,
        x: [f64; 3],
        next: Position,
    },
    /// Through boundary face `face` at `lambda`, at `x`.
    Boundary {
        face: usize,
        lambda: f64,
        x: [f64; 3],
    },
    /// The walk failed.
    Lost,
}

/// The walk of [`Locator::walk`] stopped at the first mesh face the segment
/// from `start` to `target` crosses (two-way tracking, D247 (a)).
fn first_face(env: &Env, start: Position, target: [f64; 3]) -> FirstFace {
    let mut w = env.loc.start_walk(start, target);
    let end = env
        .loc
        .walk(&mut w, step_limit(env.mesh.n_cells), |_, _, l1| l1 >= 1.0);
    match end {
        WalkEnd::Reached => FirstFace::Reached(w.cell as usize),
        WalkEnd::Boundary { face } => FirstFace::Boundary {
            face: face as usize,
            lambda: 1.0,
            x: w.x,
        },
        WalkEnd::Stopped => {
            let f = w.face as usize;
            if env.mesh.boundary_of(f).is_some() || f >= env.mesh.neighbour.len() {
                return FirstFace::Boundary {
                    face: f,
                    lambda: w.lambda,
                    x: w.x,
                };
            }
            let (a, b) = (env.mesh.owner[f], env.mesh.neighbour[f]);
            let other = if a == w.cell { b } else { a } as usize;
            if other >= env.mesh.n_cells {
                return FirstFace::Lost;
            }
            FirstFace::Interior {
                lambda: w.lambda,
                x: w.x,
                next: Position {
                    x: w.x,
                    cell: other,
                    face: f,
                    edge: w.edge as usize,
                },
            }
        }
        WalkEnd::Processor { .. } | WalkEnd::Lost => FirstFace::Lost,
    }
}

/// The time in [0, `sub`] at which the displacement `dx(t)` projected on the
/// chord `chord` (= dx(sub)) reaches the fraction `lambda` of its length:
/// bisection, 50 halvings (pure, the same bits on every thread).
fn time_at_fraction(dx: &dyn Fn(f64) -> [f64; 3], chord: [f64; 3], lambda: f64, sub: f64) -> f64 {
    let l2 = chord[0] * chord[0] + chord[1] * chord[1] + chord[2] * chord[2];
    if l2.is_nan() || l2 <= 0.0 || lambda <= 0.0 {
        return 0.0;
    }
    if lambda >= 1.0 {
        return sub;
    }
    let goal = lambda * l2;
    let (mut lo, mut hi) = (0.0, sub);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        let d = dx(mid);
        let f = d[0] * chord[0] + d[1] * chord[1] + d[2] * chord[2];
        if f < goal {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}
