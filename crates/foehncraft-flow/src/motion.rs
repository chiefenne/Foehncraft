//! The deforming mesh (D91, stage MS0 of the moving solids plan): the
//! nodes of the mesh move in time by a prescribed displacement, the cells
//! change their shape and volume, and the equations are those of a moving
//! control volume (arbitrary Lagrangian–Eulerian form). Case file: the
//! `[mesh_motion]` table.
//!
//! ```toml
//! [constants]
//! stroke = 0.03
//! omega = 6.283185307179586
//!
//! [mesh_motion]   # an evenly compressed cylinder of height 0.04 m (L22)
//! displacement = [0.0, "-y / 0.04 * stroke / 2 * (1 - cos(omega * t))", 0.0]
//! ```
//!
//! # The method
//!
//! - **Geometry per step.** Before every time step the nodes are put at
//!   x₀ + **d**(x₀, tⁿ⁺¹), with x₀ the node in the mesh file, and the face
//!   areas, centroids and cell volumes of the moved mesh are computed. The
//!   solver is built again on the moved mesh (as for the imprinted sliding
//!   mesh, D182 variant B) and takes over the fields and the old time
//!   levels: the cells keep their numbers.
//! - **Swept volumes.** Every face gets the volume δV_f that it sweeps
//!   between the two node positions
//!   ([`foehncraft_mesh::geometry::swept_volume`]), computed from the same
//!   fan of triangles as the cell volumes, so that the swept volumes of a
//!   cell add up to the change of its volume to round-off: the space
//!   conservation law (Demirdžić & Perić 1988) holds exactly, for any face
//!   shape.
//! - **Grid flux.** With the backward-difference coefficients (a₀, −a₁, −a₂)
//!   of the step, the volume rate of a face is Ḟ_f = (a₀ δV_fⁿ⁺¹ +
//!   a₂ δV_fⁿ)/Δt (δVⁿ: the sweep of the step before); then Σ_f ±Ḟ_f =
//!   (a₀ Vⁿ⁺¹ − a₁ Vⁿ − a₂ Vⁿ⁻¹)/Δt in every cell, the discrete dV/dt of the
//!   time terms. The grid mass flux ρ_f Ḟ_f is subtracted from the absolute
//!   face mass flux ṁ_f wherever a flux convects (momentum, scalars,
//!   energy, turbulence): the convecting flux is the relative one,
//!   ṁ_f − ρ_f Ḟ_f, as for the turning zones ([`crate::frame`]).
//! - **Time terms.** Each time level enters with its own volume:
//!   d(ρ V u)/dt = (a₀ ρⁿ⁺¹Vⁿ⁺¹uⁿ⁺¹ − a₁ ρⁿVⁿuⁿ − a₂ ρⁿ⁻¹Vⁿ⁻¹uⁿ⁻¹)/Δt.
//!   The rows keep the volume of the new level and take the old
//!   levels with the densities ρᵏ Vᵏ/Vⁿ⁺¹.
//! - **Continuity.** d(ρV)/dt + Σ_f (ṁ_f − ρ_f Ḟ_f) = 0. With a constant
//!   density the space conservation law makes this Σ_f ṁ_f = 0, the
//!   continuity of a fixed mesh. With the variable density of stage 7c the
//!   continuity rows take the mass source d(ρV)/dt − Σ_f ±ρ_f Ḟ_f, and
//!   p₀(t) of a closed volume follows from its mass with the volumes of the
//!   moved mesh: a gas compressed by a piston heats up with the pressure
//!   work V dp₀/dt (L22).
//! - **Walls.** A wall moves with its nodes: its velocity normal to itself
//!   is the grid velocity Ḟ_f/|S_f| (the given wall velocity keeps its
//!   tangential part), so the relative flux through a wall is zero to
//!   round-off. Every other boundary may move only in its own plane (nodes
//!   that slide along a symmetry plane, a wedge or an inlet): a face of
//!   such a boundary that sweeps a volume stops the run (MOV003).
//!
//! A uniform flow on a deforming mesh stays uniform to round-off
//! (free-stream preservation, check MS0.1), and a gas compressed slowly
//! and adiabatically keeps p₀ V^γ (check MS0.2, the L22 piston).
//!
//! # Restart, ranks and the GPU (MS0 part 2)
//!
//! - **Restart.** The restart file holds the nodes of the current level,
//!   the cell volumes Vⁿ and Vⁿ⁻¹, the swept volumes δVⁿ of the last step
//!   and the range of the volume ratios (the optional geometry datasets of
//!   D91, [`crate::restart::RestartGeometry`]); a run continued from it
//!   starts on the mesh of the restart time and ends bitwise as the run
//!   without the interruption (D42).
//! - **Ranks** (`[run] rank_count`, MPI step W7). Every rank moves the
//!   whole mesh, as with the sliding mesh by imprinting: the partition of
//!   the start stays (the cells keep their numbers), the geometry and the
//!   swept volumes of each rank's part are taken from those of the whole
//!   mesh, so every rank solves bitwise the cells of the one-rank run and
//!   rank 0 writes the files of one rank byte for byte (D93). The check
//!   mode `[run] ranks` still refuses it.
//! - **GPU.** The grid flux, the relative flux and the old-level densities
//!   of the time terms are device operations of the flow device: the CPU
//!   and the GPU run the same kernel bodies (D31).
//!
//! # Motion from a bundle (engine stage EN0, L55)
//!
//! `[mesh_motion] bundle = "DIR"` takes the motion from a motion bundle of
//! the mesher ([`crate::bundle`]) in place of the expressions: the mesh of
//! the case is the epoch mesh of the bundle, every node follows the bodies
//! by its weights, x = x₀ + Σ_b w_b (s_b(θ) − s_b(θ_rest)) a_b, and the
//! cycle parameter is the crank angle θ = `start_angle` + 6 · `speed` · t
//! (degrees, with `[engine] speed` in revolutions per minute). The node
//! positions, the geometry and the swept volumes of every step come from
//! the motion device ([`crate::motion_device`]): the same kernel bodies on
//! the CPU threads and on the GPU of `[run] backend`, with the bits of the
//! host geometry. Everything above holds unchanged; in addition a wall
//! that is a surface of a body has the velocity of the body, ds_b/dt a_b
//! at the end of the step, whatever its nodes do (a valve stem whose nodes
//! slide): the normal part still comes from the swept volumes.
//!
//! ```toml
//! [mesh_motion]
//! bundle = "bundles/cylinder_piston"   # written by the mesher's motion.build
//!
//! [engine]
//! speed = 1200.0       # rev/min
//! start_angle = 0.0    # crank angle at t = 0, degrees
//! ```
//!
//! A bundle with several epochs starts on the mesh of the epoch of its
//! start angle; at the end of an epoch the solution is handed over to the
//! mesh of the next one (stage EN1, [`crate::handover`]). What that
//! hand-over does not carry ends the run before the event (MOV007).
//!
//! # Limits (MS0)
//!
//! No turning zones, conjugate regions, sprays, immersed bodies, porous
//! regions, periodic boundaries or error-controlled time steps; the
//! displacement is prescribed (the mesh motion solver for moving walls is
//! stage MS1). The solver is built again in every step, with its multigrid
//! setup: a deforming case costs about one setup per step more than a
//! fixed one.

use crate::bundle::Bundle;
use crate::case::FlowCase;
use crate::device::Buf;
use crate::diag::{self, Diagnostic};
use crate::expr::{Value, Vars, Vector, vector_value};
use crate::simplec::Flow;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::geometry::swept_volume;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// `[mesh_motion]`: the prescribed motion of the mesh nodes (stage MS0,
/// D91), by expressions (`displacement`) or from a motion bundle
/// (`bundle`, engine stage EN0); give one of the two.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MeshMotionSection {
    /// Displacement of every mesh node from its place in the mesh file (m):
    /// three numbers or expressions of x, y, z (the node's place in the
    /// mesh file, m) and t (s) (D53). The walls move with their nodes;
    /// every other boundary may move only in its own plane.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub displacement: Option<Vector>,
    /// Directory of a motion bundle (format `koflcraft.motion-bundle`
    /// 0.2 to 0.4, written by the mesher's `motion.build`), relative to the
    /// case file. The mesh of the case is then the epoch mesh of the bundle
    /// (give no `[mesh]` source), the nodes follow the moving bodies by
    /// their weights, and `[engine]` turns time into the crank angle.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bundle: Option<PathBuf>,
    /// The `[[structures]]` entry whose surface the mesh follows (stage MS6,
    /// `docs/cases/structures.md`): an elastic structure that the flow
    /// deforms, coupled inside every time step. `morphing`, `rigid` and
    /// `pin` act for it as for `body`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub structure: Option<String>,
    /// The `[[bodies]]` entry whose motion the mesh follows (relief valve
    /// stage RV2, `docs/cases/bodies.md`): the body is moved by the flow, and
    /// the nodes follow it by morphing with a rigid zone.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
    /// With `body`: how the nodes between the body and the fixed
    /// boundaries follow it (`harmonic`, default; `distance`; `idw`; `column`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub morphing: Option<crate::valve::Morphing>,
    /// With `body`: nodes closer than this to the body's faces (and closer
    /// to it than to a fixed boundary) move rigidly with it (m, default 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rigid: Option<f64>,
    /// With `structure` and `harmonic`: how much stiffer the mesh is near the
    /// structure. The stiffness of an edge is 1/length times (d + d₀)^−n
    /// with this exponent n, d₀ the size of the cells at the structure and d
    /// the width of the room at the edge: its distance from the structure
    /// plus that from the nearest boundary that stays (default 3; 0: the
    /// same stiffness everywhere). The cells at a tip move with it, the large
    /// cells further away deform, and the layers of a closing gap share the
    /// squeeze evenly.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stiffness: Option<f64>,
    /// With `body`: the interior faces that are walls while the body rests
    /// on its seat (stage MS3), by boxes in the coordinates of the mesh
    /// file (`[[mesh_motion.seal]]`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub seal: Vec<crate::valve::SealSection>,
    /// With `body`: boxes of nodes that never move (weight 0), in the
    /// coordinates of the mesh file (`[[mesh_motion.pin]]`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pin: Vec<crate::valve::PinSection>,
    /// With `body`: how the nodes follow it: `morph` (default; `morphing`,
    /// `rigid`, `pin`) or `block`: the block grid of `[mesh.block]` with
    /// one topology for the whole run, the TFI every step and the
    /// variational smoother every `smooth_lift` (relief valve block-mesh
    /// stage BV2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grid: Option<crate::valve_block::GridMotion>,
    /// With `grid = "block"`: the lift between two runs of the smoother
    /// (m, default 5e-4; 0: at every change of the lift).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smooth_lift: Option<f64>,
    /// With `grid = "block"`: the nodes of the roof top, the vent's side
    /// walls and the plate's underside slide along them (default true).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slide: Option<bool>,
}

/// `[engine]`: the speed of the engine whose cycle a motion bundle holds
/// (engine stage EN0, L55). The cycle parameter of the bundle is the crank
/// angle θ = `start_angle` + 6 · `speed` · t in degrees. The keys in
/// degrees (stage EN3) stand for those of `[time]` and `[output]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EngineSection {
    /// Engine speed (revolutions per minute), positive.
    pub speed: f64,
    /// Crank angle at t = 0 (degrees).
    #[serde(default)]
    pub start_angle: f64,
    /// The largest relative pressure difference between two regions that an
    /// opening valve joins (engine stage EN2; default 0.1): the low-Mach form
    /// equalises it within the event; above it the run stops (MOV016).
    #[serde(
        default = "max_pressure_jump",
        skip_serializing_if = "is_max_pressure_jump"
    )]
    pub max_pressure_jump: f64,
    /// Length of the cycle (degrees; default 720, a four-stroke engine) that
    /// `cycles` and `fields_angles` count with; it must be that of the
    /// bundle.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cycle: Option<f64>,
    /// End of the run after this many cycles from `start_angle`, whole or
    /// not (instead of `[time] end_time`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cycles: Option<f64>,
    /// End of the run at this crank angle (degrees, counted on through the
    /// cycles; instead of `cycles`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end_angle: Option<f64>,
    /// Time step in degrees of crank angle (instead of `[time] time_step`;
    /// with `adaptive` the first step).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub step_angle: Option<f64>,
    /// Field files at the multiples of this crank angle (degrees).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fields_angle_interval: Option<f64>,
    /// Field files at these crank angles of every cycle (degrees):
    /// `engine.report` averages them over the cycles.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub fields_angles: Vec<f64>,
    /// The cylinder: with it the run writes `engine.csv` (volume, pressure,
    /// trapped mass, swirl and tumble over the crank angle).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cylinder: Option<crate::crank::CylinderSection>,
}

/// The default of `[engine] max_pressure_jump`.
fn max_pressure_jump() -> f64 {
    0.1
}

fn is_max_pressure_jump(x: &f64) -> bool {
    *x == max_pressure_jump()
}

impl EngineSection {
    /// The crank angle at the time `t` (degrees).
    pub fn theta(&self, t: f64) -> f64 {
        self.start_angle + self.rate() * t
    }

    /// dθ/dt (degrees per second).
    pub fn rate(&self) -> f64 {
        6.0 * self.speed
    }

    /// Length of the cycle (degrees) that the keys of the case count with.
    pub fn cycle_length(&self) -> f64 {
        self.cycle.unwrap_or(crate::crank::FOUR_STROKE)
    }

    /// Some key gives the run or its field files in degrees.
    pub(crate) fn has_angles(&self) -> bool {
        self.cycles.is_some()
            || self.end_angle.is_some()
            || self.step_angle.is_some()
            || self.fields_angle_interval.is_some()
            || !self.fields_angles.is_empty()
    }
}

/// The deforming mesh at the end of a run (`result.json`).
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct MotionSummary {
    /// The volume of the mesh at the end (m³).
    pub volume: f64,
    /// The smallest ratio of a cell volume to its volume in the mesh file
    /// during the run.
    pub volume_ratio_min: f64,
    /// The largest one.
    pub volume_ratio_max: f64,
    /// The largest closure |Σ_f ±δV_f − ΔV|/V of a cell in a step (the space
    /// conservation law; round-off).
    pub closure_max: f64,
    /// The wall time (s) of moving the mesh and rebuilding the solver on it
    /// over the run: the body, the morphing or the smoother, the geometry
    /// and the new discretisation, on the host also when the flow runs on
    /// a GPU (relief valve stage RV2g). A timing: in `flow.json`, left out
    /// of `result.json`.
    #[serde(default)]
    pub host_seconds: f64,
    /// With a motion bundle: the crank angle at the end (degrees).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub crank_angle: Option<f64>,
    /// With a motion bundle: the device that moved the mesh (`cpu`, `cuda`,
    /// `hip`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub device: Option<String>,
    /// With a motion bundle of several epochs: the epoch of the mesh at
    /// the end.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub epoch: Option<usize>,
    /// The hand-overs between epoch meshes of the run (engine stage EN1),
    /// one record per event; the rows of `events.csv`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub events: Vec<crate::handover::EventRecord>,
    /// With a body that moves the mesh (relief valve stage RV2): its lift,
    /// force, events and ledger at the end.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub body: Option<crate::valve::DrivenSummary>,
    /// With an elastic structure in the flow (stage MS6): its displacements,
    /// force, energies and the passes of the coupling.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub structure: Option<crate::fsi::StructureSummary>,
}

/// The time-step coefficients and the swept volumes of the step that a
/// deforming mesh gives the flow solver: what the time terms, the
/// continuity and the convecting flux need.
#[derive(Debug, Clone)]
pub struct Grid {
    /// Vⁿ and Vⁿ⁻¹ per cell (Vⁿ⁻¹ empty before the second step).
    vol_old: [Vec<f64>; 2],
    /// δVⁿ⁺¹ and δVⁿ per face (δVⁿ empty before the second step).
    swept: [Vec<f64>; 2],
    /// Wall faces: face, unit normal (out of the domain) and area.
    walls: Vec<(usize, [f64; 3], f64)>,
    /// With a motion bundle, per wall of `walls`: the velocity of the body
    /// whose surface the wall is at the end of the step (zero for a wall
    /// of no body); empty otherwise.
    wall_given: Vec<[f64; 3]>,
    /// Per wall of `walls`: its acceleration along its normal at the end
    /// of the step (m/s²); empty when no wall accelerates. The pressure
    /// gradient of the wall cells takes it
    /// ([`crate::buoyancy::Balanced::set_wall_acceleration`]).
    wall_accel: Vec<f64>,
    /// Some wall of the whole mesh accelerates (on a rank: of the mesh of
    /// all ranks, so that every rank takes the same path).
    accelerating: bool,
    /// Volume rate Ḟ_f per face of the current step (m³/s; zero before
    /// the step starts).
    pub rate: Vec<f64>,
    /// The device buffers of the grid mass flux ρ_f Ḟ_f and of the
    /// relative flux.
    pub(crate) flux: Option<(Buf, Buf)>,
    /// The volume rates Ḟ_f on the device (one rank, uploaded once per
    /// step; GPU plan G3): the grid mass flux ρ_f Ḟ_f of a density refresh
    /// and the relative flux of its Mach test are formed there.
    pub(crate) rate_buf: Option<Buf>,
}

impl Grid {
    /// The grid of a rank's part (MPI step W7): `cells` the position in the
    /// whole mesh of every own and halo cell, `faces` that of every local
    /// face with `true` where the face is stored the other way round (its
    /// swept volume changes sign).
    pub fn restricted(&self, cells: &[usize], faces: &[(usize, bool)]) -> Grid {
        let cv = |v: &Vec<f64>| -> Vec<f64> {
            if v.is_empty() {
                Vec::new()
            } else {
                cells.iter().map(|&c| v[c]).collect()
            }
        };
        let fv = |v: &Vec<f64>| -> Vec<f64> {
            if v.is_empty() {
                Vec::new()
            } else {
                faces
                    .iter()
                    .map(|&(g, flip)| if flip { -v[g] } else { v[g] })
                    .collect()
            }
        };
        let at: std::collections::HashMap<usize, usize> = faces
            .iter()
            .enumerate()
            .map(|(l, &(g, _))| (g, l))
            .collect();
        let kept: Vec<(usize, usize)> = self
            .walls
            .iter()
            .enumerate()
            .filter_map(|(k, &(g, ..))| at.get(&g).map(|&l| (k, l)))
            .collect();
        let walls = kept
            .iter()
            .map(|&(k, l)| (l, self.walls[k].1, self.walls[k].2))
            .collect();
        let wall_given = if self.wall_given.is_empty() {
            Vec::new()
        } else {
            kept.iter().map(|&(k, _)| self.wall_given[k]).collect()
        };
        let wall_accel = if self.wall_accel.is_empty() {
            Vec::new()
        } else {
            kept.iter().map(|&(k, _)| self.wall_accel[k]).collect()
        };
        Grid {
            vol_old: [cv(&self.vol_old[0]), cv(&self.vol_old[1])],
            swept: [fv(&self.swept[0]), fv(&self.swept[1])],
            walls,
            wall_given,
            wall_accel,
            accelerating: self.accelerating,
            rate: Vec::new(),
            flux: None,
            rate_buf: None,
        }
    }

    /// The volume rates Ḟ_f of a step with the coefficients `a` (a₀, −a₁,
    /// −a₂) and the step `dt`.
    pub fn set_step(&mut self, a: [f64; 3], dt: f64) {
        let two = a[2] != 0.0 && !self.swept[1].is_empty();
        self.rate = (0..self.swept[0].len())
            .map(|f| {
                let mut r = a[0] * self.swept[0][f];
                if two {
                    r += a[2] * self.swept[1][f];
                }
                r / dt
            })
            .collect();
    }

    /// The work of a pressure on every face that sweeps a volume (W, into
    /// the domain on a boundary face), with the coefficients `a` (a₀, −a₁,
    /// −a₂), the step `dt` and the pressure `p_old` of the levels n and
    /// n−1: −((a₁ pⁿ + a₂ pⁿ⁻¹) δV_fⁿ⁺¹ + a₂ pⁿ⁻¹ δV_fⁿ)/Δt, the part of
    /// V dp/dt − d(pV)/dt that face f gives
    /// ([`crate::scalar::CompressionWork`]). With a constant p it is
    /// −p Ḟ_f.
    pub fn pressure_work(
        &self,
        a: [f64; 3],
        dt: f64,
        p_old: impl Fn(usize) -> [f64; 2],
    ) -> Vec<f64> {
        let two = a[2] != 0.0 && !self.swept[1].is_empty();
        (0..self.swept[0].len())
            .map(|f| {
                let p_old = p_old(f);
                let now = a[1] * p_old[0] + a[2] * p_old[1];
                let mut w = now * self.swept[0][f];
                if two {
                    w += a[2] * p_old[1] * self.swept[1][f];
                }
                -w / dt
            })
            .collect()
    }

    /// The densities ρᵏ Vᵏ/Vⁿ⁺¹ of the old levels k = n, n−1 that the time
    /// terms of the rows (volume Vⁿ⁺¹ = `vol`) take, from the old cell
    /// densities `rho_old` (level n, n−1).
    pub fn old_densities(&self, vol: &[f64], rho_old: [&[f64]; 2]) -> [Vec<f64>; 2] {
        let lv = |k: usize| -> Vec<f64> {
            let v = if self.vol_old[k].is_empty() {
                &self.vol_old[0]
            } else {
                &self.vol_old[k]
            };
            (0..vol.len())
                .map(|c| rho_old[k][c] * v[c] / vol[c])
                .collect()
        };
        [lv(0), lv(1)]
    }

    /// The volumes the faces sweep in the step, δV_fⁿ⁺¹ (m³), and the wall
    /// faces.
    pub(crate) fn sweep(&self) -> (&[f64], impl Iterator<Item = usize> + '_) {
        (&self.swept[0], self.walls.iter().map(|w| w.0))
    }

    /// The cell volumes Vⁿ and Vⁿ⁻¹ of the old levels (Vⁿ for both before
    /// the second step), as the time terms take them.
    pub fn old_volumes(&self) -> [&[f64]; 2] {
        let second = if self.vol_old[1].is_empty() {
            &self.vol_old[0]
        } else {
            &self.vol_old[1]
        };
        [&self.vol_old[0], second]
    }

    /// The rate of change d(ρV)/dt per cell with the coefficients `a`, the
    /// step `dt`, the new density `rho` and the old ones.
    pub fn mass_rate(
        &self,
        vol: &[f64],
        rho: &[f64],
        rho_old: [&[f64]; 2],
        a: [f64; 3],
        dt: f64,
    ) -> Vec<f64> {
        let [o1, o2] = self.old_densities(vol, rho_old);
        (0..vol.len())
            .map(|c| {
                let mut d = a[0] * rho[c] - a[1] * o1[c];
                if a[2] != 0.0 {
                    d -= a[2] * o2[c];
                }
                d * vol[c] / dt
            })
            .collect()
    }

    /// The grid mass flux ρ_f Ḟ_f per face with the face densities
    /// `rho_face`.
    pub fn mass_flux(&self, rho_face: &[f64]) -> Vec<f64> {
        self.rate
            .iter()
            .zip(rho_face)
            .map(|(r, rho)| r * rho)
            .collect()
    }

    /// Σ_f ±ρ_f Ḟ_f per cell (out of the cell) of the grid mass flux `m`.
    /// Every own cell sums over its faces in their order in the mesh, so
    /// that a rank finds the bits of one rank (a face to a cell of another
    /// rank among them; step 33, stage AS4d).
    pub fn cell_sum(disc: &foehncraft_fv::Discretisation, m: &[f64]) -> Vec<f64> {
        let mut s = vec![0.0; disc.n_cells];
        for (c, s) in s.iter_mut().enumerate() {
            let (lo, hi) = (disc.cell_ptr[c] as usize, disc.cell_ptr[c + 1] as usize);
            for &entry in &disc.cell_faces[lo..hi] {
                let (f, is_nb) = foehncraft_kernels::unpack_face(entry);
                let Some(&mf) = m.get(f) else {
                    continue;
                };
                if is_nb {
                    *s -= mf;
                } else {
                    *s += mf;
                }
            }
        }
        s
    }

    /// The boundary velocities `ub` with the walls moving with the mesh:
    /// the normal part of a wall's velocity is the grid velocity Ḟ_f/|S_f|.
    /// A wall that is a surface of a body of a motion bundle moves with
    /// the body: its velocity is added to the given one first.
    pub fn wall_velocities(&self, n_interior: usize, ub: &[Vec<f64>; 3]) -> [Vec<f64>; 3] {
        let mut out = ub.clone();
        if self.rate.is_empty() {
            return out;
        }
        for (k, &(f, n, area)) in self.walls.iter().enumerate() {
            let fb = f - n_interior;
            let mut u = [ub[0][fb], ub[1][fb], ub[2][fb]];
            if let Some(g) = self.wall_given.get(k) {
                u = [u[0] + g[0], u[1] + g[1], u[2] + g[2]];
            }
            let un = u[0] * n[0] + u[1] * n[1] + u[2] * n[2];
            let w = self.rate[f] / area;
            for i in 0..3 {
                out[i][fb] = u[i] + (w - un) * n[i];
            }
        }
        out
    }
}

/// The deforming mesh of a run: the nodes of the mesh file, the moved
/// mesh of the current time level and the volumes of the levels before.
pub struct Deforming {
    source: Source,
    base: Vec<[f64; 3]>,
    /// The cell volumes of the mesh file.
    base_vol: Vec<f64>,
    /// The mesh at the current time level.
    pub mesh: Mesh,
    /// Its geometry.
    pub geo: Geometry,
    /// Vⁿ⁻¹ (empty before the first step).
    vol_prev: Vec<f64>,
    /// δVⁿ of the last step (empty before the first step).
    swept_prev: Vec<f64>,
    /// Faces of the walls, and of the other boundaries with their names.
    walls: Vec<usize>,
    fixed: Vec<(usize, String)>,
    /// With a constant density, the cells of every connected part of the
    /// mesh without a pressure boundary: its volume must not change
    /// (MOV004).
    closed_constant: Vec<Vec<u32>>,
    /// The time of the current level.
    pub time: f64,
    /// The smallest ratio of a cell volume to its volume in the mesh file
    /// so far, and the largest.
    pub volume_ratio: (f64, f64),
}

/// A time level of a deforming mesh ([`Deforming::mark`]).
pub struct Mark {
    /// The nodes.
    pub points: Vec<[f64; 3]>,
    /// The geometry.
    pub geo: Geometry,
    vol_prev: Vec<f64>,
    swept_prev: Vec<f64>,
    volume_ratio: (f64, f64),
    time: f64,
}

/// Where the node positions of a deforming mesh come from.
enum Source {
    /// The expressions of `[mesh_motion] displacement`.
    Expression([Value; 3]),
    /// A motion bundle (`[mesh_motion] bundle`, engine stage EN0).
    Bundle(Box<BundleSource>),
    /// A body moved by the flow (`[mesh_motion] body`, relief valve stage
    /// RV2).
    Body(Box<crate::valve::Driven>),
    /// An elastic structure deformed by the flow (`[mesh_motion]
    /// structure`, stage MS6).
    Structure(Box<crate::fsi::Fsi>),
}

/// The motion bundle of a run: its epoch on the motion device.
struct BundleSource {
    bundle: Bundle,
    /// The epoch of the run.
    epoch: usize,
    engine: EngineSection,
    /// The crank angle at which the epoch of the run ends (`None`: the
    /// epoch serves the whole cycle).
    limit: Option<f64>,
    device: Box<dyn crate::motion_device::MotionDevice>,
    /// Per face of [`Deforming::walls`]: the body whose surface it is.
    wall_body: Vec<Option<usize>>,
}

/// The bundle of a case with the epoch mesh of its start angle.
pub struct BundleStart {
    /// The bundle.
    pub bundle: Bundle,
    /// The epoch that serves the start angle.
    pub epoch: usize,
    /// The crank angle at the start time (degrees).
    pub theta: f64,
    /// Its mesh at rest with the weights.
    pub mesh: crate::bundle::EpochMesh,
}

fn config_error(msg: String, key: &str) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::MOTION_CONFIG, msg).key(key))
}

fn engine_error(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::ENGINE_CONFIG, msg).key("engine"))
}

/// The engine table of a case with a bundle (ENG001 without one, or with
/// a speed that is no positive number).
fn engine_of(case: &FlowCase) -> Result<EngineSection> {
    let Some(e) = case.engine.clone() else {
        return Err(engine_error(
            "[mesh_motion] bundle needs an [engine] table: `speed` (rev/min) turns the time of \
             the run into the crank angle of the bundle"
                .into(),
        ));
    };
    if e.max_pressure_jump.is_nan() || e.max_pressure_jump < 0.0 {
        return Err(engine_error(format!(
            "[engine] max_pressure_jump = {}: a relative pressure difference, 0 or more",
            e.max_pressure_jump
        )));
    }
    if !(e.speed.is_finite() && e.speed > 0.0) || !e.start_angle.is_finite() {
        return Err(engine_error(format!(
            "[engine] speed = {} rev/min, start_angle = {} degrees: the speed must be a \
             positive number and the angle a number",
            e.speed, e.start_angle
        )));
    }
    crate::crank::check_keys(&e)?;
    Ok(e)
}

/// The motion bundle of `case` (`None` without `[mesh_motion] bundle`):
/// the checked index and the epoch mesh of the start angle, or of the
/// epoch that the restart file of `[run] restart` was written on (engine
/// stage EN1). With `verify` every file is checked against its digest
/// first (MOV006).
pub fn bundle_start(case: &FlowCase, verify: bool) -> Result<Option<BundleStart>> {
    let epoch = match &case.run.restart {
        Some(path) if crate::restart::AVAILABLE && case.mesh_motion.is_some() => {
            crate::restart::epoch(path)?.map(|e| e as usize)
        }
        _ => None,
    };
    bundle_epoch(case, verify, epoch)
}

/// As [`bundle_start`], with the mesh of the epoch `epoch` (`None`: the
/// epoch that serves the start angle).
pub fn bundle_epoch(
    case: &FlowCase,
    verify: bool,
    epoch: Option<usize>,
) -> Result<Option<BundleStart>> {
    let Some(dir) = case.mesh_motion.as_ref().and_then(|m| m.bundle.as_ref()) else {
        return Ok(None);
    };
    let engine = engine_of(case)?;
    let bundle = Bundle::open(dir)?;
    crate::crank::check_bundle(&engine, &bundle)?;
    if verify {
        bundle.verify_files()?;
    }
    // the all-speed form (step 33, stage AS4): one epoch mesh; the
    // hand-over at an event does not carry its time levels yet
    crate::compressible::validate_bundle(case, bundle.index.epochs.len())?;
    crate::seals::validate(case, &bundle)?;
    let theta = engine.theta(case.time.map_or(0.0, |t| t.start_time));
    let epoch = match epoch {
        Some(e) if e < bundle.index.epochs.len() => e,
        Some(e) => {
            return Err(config_error(
                format!(
                    "the restart file was written on epoch {e} of a motion bundle, the bundle \
                     {} has {} epochs: it is another bundle",
                    dir.display(),
                    bundle.index.epochs.len()
                ),
                "run.restart",
            ));
        }
        None => bundle.epoch_at(theta),
    };
    let mesh = bundle.read_epoch(epoch)?;
    Ok(Some(BundleStart {
        bundle,
        epoch,
        theta,
        mesh,
    }))
}

/// The checks of `[mesh_motion]` and `[engine]` that need no mesh (MOV001,
/// ENG001).
pub fn validate(case: &FlowCase) -> Result<()> {
    let bundle = case.mesh_motion.as_ref().and_then(|m| m.bundle.as_ref());
    if case.engine.is_some() && bundle.is_none() {
        return Err(engine_error(
            "[engine] turns the cycle of a motion bundle: the case needs [mesh_motion] bundle"
                .into(),
        ));
    }
    let Some(m) = &case.mesh_motion else {
        // [[bodies]] in a flow case need [mesh_motion] body, [[structures]]
        // [mesh_motion] structure
        crate::fsi::validate(case)?;
        return crate::valve::validate(case);
    };
    let fail = |msg: String| -> Result<()> { Err(config_error(msg, "mesh_motion")) };
    let given = [
        m.displacement.is_some(),
        m.bundle.is_some(),
        m.body.is_some(),
        m.structure.is_some(),
    ]
    .iter()
    .filter(|&&g| g)
    .count();
    if given > 1 {
        return fail(
            "[mesh_motion] has more than one of `displacement`, `bundle`, `body` and `structure`: \
             the nodes move by expressions, by a motion bundle, with a body or with an elastic \
             structure, one of them"
                .into(),
        );
    }
    if given == 0 {
        return fail(
            "[mesh_motion] needs `displacement` (expressions of x, y, z, t), `bundle` (the \
             directory of a motion bundle), `body` (a [[bodies]] entry moved by the flow) or \
             `structure` (a [[structures]] entry deformed by the flow)"
                .into(),
        );
    }
    if case.time.is_none() {
        return fail(
            "[mesh_motion] moves the mesh in time: the case needs a [time] table (a transient \
             run)"
                .into(),
        );
    }
    let what = if !case.mrf.is_empty() || !case.sliding.is_empty() {
        Some("turning zones ([[mrf]], [[sliding]])")
    } else if !case.regions.is_empty() {
        Some("regions (conjugate heat transfer, porous media)")
    } else if crate::spray::parcels(case) {
        Some("sprays")
    } else if !case.immersed.is_empty() {
        Some("immersed bodies")
    } else if case.boundary.values().any(|b| b.is_periodic()) {
        Some("periodic boundaries")
    } else if !case.run.ranks.is_empty() && case.run.ranks.iter().any(|&r| r > 1) {
        Some("the check of [run] ranks (run it on ranks with [run] rank_count)")
    } else if case
        .time
        .is_some_and(|t| t.error_tolerance.is_some() && t.adaptive)
    {
        Some("an error-controlled time step (a rejected step would need the mesh of another time)")
    } else if case.verification.levels.len() > 1 {
        Some("a sweep over levels")
    } else {
        None
    };
    if let Some(w) = what {
        return fail(format!(
            "the deforming mesh (stage MS0) does not work with {w} yet"
        ));
    }
    if let Some(d) = &m.displacement {
        let env = case.env()?;
        vector_value(d, &env, Vars::ALL, "mesh_motion.displacement")?;
    }
    crate::valve::validate(case)?;
    crate::fsi::validate(case)?;
    if m.bundle.is_some() {
        engine_of(case)?;
        let mesh = &case.mesh;
        let source = mesh.file.is_some()
            || mesh.generate.is_some()
            || mesh.cylinder.is_some()
            || mesh.annulus.is_some()
            || mesh.revolved.is_some()
            || mesh.block.is_some();
        if source
            || mesh.polyhedral
            || mesh.scale != 1.0
            || !mesh.boundaries.is_empty()
            || mesh.renumber != foehncraft_mesh::renumber::Ordering::None
        {
            return Err(config_error(
                "[mesh_motion] bundle: the mesh of the case is the epoch mesh of the bundle, with \
                 its nodes, cells and boundary names as the mesher wrote them. Leave the [mesh] \
                 table away (no file or generator, no scale, renaming, renumbering or conversion \
                 to polyhedra)"
                    .into(),
                "mesh",
            ));
        }
    }
    Ok(())
}

/// The cells of every connected part of `mesh` that no pressure boundary of
/// `case` touches.
fn closed_parts(case: &FlowCase, mesh: &Mesh) -> Vec<Vec<u32>> {
    let p = crate::fluids::parts(mesh);
    let mut open = vec![false; p.n];
    for b in &mesh.boundaries {
        if (case.boundary.get(&b.name)).is_some_and(crate::bc::BoundaryCondition::is_pressure) {
            for f in b.range() {
                open[p.part[mesh.owner[f] as usize] as usize] = true;
            }
        }
    }
    let mut cells = vec![Vec::new(); p.n];
    for (c, &k) in p.part.iter().enumerate() {
        if !open[k as usize] {
            cells[k as usize].push(c as u32);
        }
    }
    cells.retain(|c| !c.is_empty());
    cells
}

impl Deforming {
    /// The deforming mesh of `case` on the mesh `mesh` (`None` without
    /// `[mesh_motion]`), with the nodes at the start time `t0`.
    pub fn new(case: &FlowCase, mesh: &Mesh, t0: f64) -> Result<Option<Self>> {
        Self::in_epoch(case, mesh, t0, None)
    }

    /// As [`new`](Self::new), on the mesh of the epoch `epoch` of the
    /// motion bundle (`None`: the epoch [`bundle_start`] finds), with the
    /// nodes at the time `t0`, which lies in the certified range of that
    /// epoch (engine stage EN1).
    pub fn in_epoch(
        case: &FlowCase,
        mesh: &Mesh,
        t0: f64,
        epoch: Option<usize>,
    ) -> Result<Option<Self>> {
        let Some(m) = &case.mesh_motion else {
            return Ok(None);
        };
        validate(case)?;
        let ni = mesh.n_interior_faces();
        let mut walls = Vec::new();
        let mut fixed = Vec::new();
        for p in &mesh.boundaries {
            let wall = matches!(
                case.boundary.get(&p.name),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            );
            for f in p.range() {
                debug_assert!(f >= ni);
                if wall {
                    walls.push(f);
                } else {
                    fixed.push((f, p.name.clone()));
                }
            }
        }
        let source = match (&m.displacement, &m.body) {
            (Some(d), _) => {
                let env = case.env()?;
                Source::Expression(vector_value(
                    d,
                    &env,
                    Vars::ALL,
                    "mesh_motion.displacement",
                )?)
            }
            (None, Some(_)) => {
                let geo = Geometry::compute(mesh);
                Source::Body(Box::new(crate::valve::Driven::build(case, mesh, &geo, t0)?))
            }
            (None, None) if m.structure.is_some() => {
                let geo = Geometry::compute(mesh);
                Source::Structure(Box::new(crate::fsi::Fsi::build(case, mesh, &geo, t0)?))
            }
            (None, None) => {
                Source::Bundle(Box::new(BundleSource::new(case, mesh, &walls, epoch, t0)?))
            }
        };
        let closed_constant = if crate::density::wanted(case) {
            Vec::new()
        } else {
            closed_parts(case, mesh)
        };
        let geo = Geometry::compute(mesh);
        let mut d = Self {
            source,
            base: mesh.points.clone(),
            base_vol: geo.cell_volume.clone(),
            mesh: mesh.clone(),
            geo,
            vol_prev: Vec::new(),
            swept_prev: Vec::new(),
            walls,
            fixed,
            closed_constant,
            time: t0,
            volume_ratio: (1.0, 1.0),
        };
        d.place(t0, false)?;
        d.check_volumes(t0)?;
        Ok(Some(d))
    }

    /// Puts the nodes where they are at the time `t` and computes the
    /// geometry there; with `sweep` returns the volumes the faces swept
    /// from the position before.
    fn place(&mut self, t: f64, sweep: bool) -> Result<Vec<f64>> {
        if let Source::Body(b) = &mut self.source {
            b.follow()?;
        }
        match &mut self.source {
            Source::Expression(_) | Source::Body(_) | Source::Structure(_) => {
                let new: Vec<[f64; 3]> = match &mut self.source {
                    Source::Expression(d) => self
                        .base
                        .iter()
                        .map(|&x| {
                            [
                                x[0] + d[0].at(x, t),
                                x[1] + d[1].at(x, t),
                                x[2] + d[2].at(x, t),
                            ]
                        })
                        .collect(),
                    // the body is at the time `t` already (Deforming::drive);
                    // its block grid followed it above
                    Source::Body(b) => b.points(&self.base),
                    // the walls are where the coupling put them (Fsi::put)
                    Source::Structure(s) => s.points(&self.base)?,
                    Source::Bundle(_) => unreachable!("matched above"),
                };
                let old = std::mem::take(&mut self.mesh.points);
                let swept = if sweep {
                    (0..self.mesh.n_faces())
                        .map(|f| swept_volume(&self.mesh, &old, &new, f))
                        .collect()
                } else {
                    Vec::new()
                };
                self.mesh.points = new;
                self.geo = Geometry::compute(&self.mesh);
                Ok(swept)
            }
            Source::Bundle(b) => {
                let theta = b.engine.theta(t);
                b.check_range(theta, t)?;
                let m = b
                    .device
                    .advance(&b.bundle.displacements(b.epoch, theta), sweep)?;
                self.mesh.points = m.host_points();
                self.geo = m.host_geometry(self.mesh.n_halo);
                Ok(m.swept)
            }
        }
    }

    /// One line for the log: where the node positions come from.
    pub fn describe(&self) -> String {
        match &self.source {
            Source::Expression(_) => "the nodes move by [mesh_motion] displacement".to_string(),
            Source::Structure(s) => s.describe(),
            Source::Body(b) => match &b.block {
                Some(g) => format!(
                    "the nodes follow the body `{}` moved by the flow: {}; {} seal faces; added \
                     mass of the fluid about {:.3e} kg against {:.3e} kg",
                    b.body.name,
                    g.describe(),
                    b.seal_faces().len(),
                    b.added_mass,
                    b.body.inertia
                ),
                None => format!(
                    "the nodes follow the body `{}` moved by the flow (relief valve stage RV2): {} \
                     morphing, {} nodes in its rigid zone, {} seal faces; added mass of the fluid \
                     about {:.3e} kg against {:.3e} kg",
                    b.body.name,
                    b.method.name(),
                    b.weight.iter().filter(|&&w| w == 1.0).count(),
                    b.seal_faces().len(),
                    b.added_mass,
                    b.body.inertia
                ),
            },
            Source::Bundle(b) => {
                let ix = &b.bundle.index;
                let bodies = ix
                    .bodies
                    .iter()
                    .map(|x| x.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ");
                format!(
                    "the nodes follow the motion bundle {} (format {} {}, epoch {} of {}, \
                     moving: {bodies}) at {} rev/min, crank angle {:.6} degrees; node positions, \
                     geometry and swept volumes on the motion device `{}`",
                    b.bundle.dir.display(),
                    ix.format,
                    ix.format_version,
                    b.epoch,
                    ix.epochs.len(),
                    b.engine.speed,
                    b.engine.theta(self.time),
                    b.device.name()
                )
            }
        }
    }

    /// With a motion bundle: the crank angle of the current level
    /// (degrees) and the name of the motion device.
    pub fn crank(&self) -> Option<(f64, String)> {
        match &self.source {
            Source::Expression(_) | Source::Body(_) | Source::Structure(_) => None,
            Source::Bundle(b) => Some((b.engine.theta(self.time), b.device.name().to_string())),
        }
    }

    /// With a motion bundle: the epoch whose mesh this is.
    pub fn epoch(&self) -> Option<usize> {
        match &self.source {
            Source::Expression(_) | Source::Body(_) | Source::Structure(_) => None,
            Source::Bundle(b) => Some(b.epoch),
        }
    }

    /// With a motion bundle: the bundle.
    pub fn bundle(&self) -> Option<&Bundle> {
        match &self.source {
            Source::Expression(_) | Source::Body(_) | Source::Structure(_) => None,
            Source::Bundle(b) => Some(&b.bundle),
        }
    }

    /// The grid mass flux of a state that was loaded on this mesh (a
    /// restart from a file, the hand-over at an event) before its first
    /// step, for the books of that step ([`crate::balance::rates`]): `grid`
    /// if the state has one, and at every wall the flux `mass_flux` that
    /// the state has there. A wall that moves with the mesh is tight; the
    /// flux at it is that of the step that ended, with the weights of its
    /// time scheme, which a loaded state no longer has. (A wall with a mass
    /// flux of its own starts the books without it.)
    pub fn tight_walls(&self, grid: Option<&[f64]>, mass_flux: &[f64]) -> Vec<f64> {
        let mut g = match grid {
            Some(g) => g.to_vec(),
            None => vec![0.0; mass_flux.len()],
        };
        for &f in &self.walls {
            if let (Some(gf), Some(m)) = (g.get_mut(f), mass_flux.get(f)) {
                *gf = *m;
            }
        }
        g
    }

    /// With a motion bundle of several epochs: the time at which the
    /// epoch of this mesh ends, the event of the hand-over to the next
    /// epoch mesh (engine stage EN1).
    pub fn event_time(&self) -> Option<f64> {
        match &self.source {
            Source::Expression(_) | Source::Body(_) | Source::Structure(_) => None,
            Source::Bundle(b) => b
                .limit
                .map(|l| (l - b.engine.start_angle) / b.engine.rate()),
        }
    }

    /// The length of the step before the time `t` over which the mesh of
    /// this epoch can be followed back: `dt` when the crank angle of
    /// `t − dt` lies in the certified range of the epoch, else the part
    /// of it that does (zero when the range starts at the angle of `t`;
    /// `dt` without a bundle).
    pub fn step_back(&self, t: f64, dt: f64) -> f64 {
        match &self.source {
            Source::Expression(_) | Source::Body(_) | Source::Structure(_) => dt,
            Source::Bundle(b) => {
                let e = &b.bundle.index.epochs[b.epoch];
                let theta = b.engine.theta(t);
                let room = b.in_range(theta).map_or(0.0, |c| c - e.valid_from);
                let have = 0.999 * room / b.engine.rate();
                if dt * b.engine.rate() <= room {
                    dt
                } else {
                    have.max(0.0)
                }
            }
        }
    }

    /// Vⁿ⁻¹ of the cells (empty before the first step).
    pub fn volume_before(&self) -> &[f64] {
        &self.vol_prev
    }

    /// Fails when a cell of the current mesh has no positive volume
    /// (MOV002); keeps the range of the volume ratios.
    fn check_volumes(&mut self, t: f64) -> Result<()> {
        let n = self.mesh.n_cells;
        let base = &self.base_vol;
        let mut worst = (f64::INFINITY, 0);
        for (c, (v, b)) in self.geo.cell_volume[..n].iter().zip(base).enumerate() {
            let r = v / b;
            if r < worst.0 {
                worst = (r, c);
            }
            self.volume_ratio.0 = self.volume_ratio.0.min(r);
            self.volume_ratio.1 = self.volume_ratio.1.max(r);
        }
        // (a NaN ratio never becomes the worst, so `worst` stays infinite)
        if worst.0 <= 0.0 || !worst.0.is_finite() {
            let x = self.geo.cell_centroid[worst.1];
            let (why, key) = match &self.source {
                Source::Expression(_) => (
                    "the displacement of [mesh_motion] folds the mesh there".to_string(),
                    "mesh_motion.displacement",
                ),
                Source::Body(b) => (
                    format!(
                        "the body `{}` at the lift {:.6e} m folds the mesh there with {} \
                         morphing: widen the rigid zone, take another method or give the mesh \
                         room along the lift",
                        b.body.name,
                        b.body.state.lift,
                        b.method.name()
                    ),
                    "mesh_motion.body",
                ),
                Source::Structure(s) => (
                    format!(
                        "the structure `{}` folds the mesh there with {} morphing: refine or \
                         widen the mesh around it, take another method or a shorter time step; \
                         a contact of the structural case must leave a gap in the mesh",
                        s.name,
                        s.follower.method().name()
                    ),
                    "mesh_motion.structure",
                ),
                Source::Bundle(b) => (
                    format!(
                        "the motion bundle folds the mesh there at the crank angle {:.6} \
                         degrees, which its certificate rules out: replay the bundle (foehn \
                         motion replay) and build it again",
                        b.engine.theta(t)
                    ),
                    "mesh_motion.bundle",
                ),
            };
            return Err(diag::err(
                Diagnostic::new(
                    diag::MOTION_INVERTED,
                    format!(
                        "the deforming mesh turns cell {} inside out at t = {t:.6e} s (volume \
                         {:.3e} of its volume in the mesh file, near ({:.4e}, {:.4e}, {:.4e}) m): \
                         {why}",
                        worst.1, worst.0, x[0], x[1], x[2]
                    ),
                )
                .key(key),
            ));
        }
        Ok(())
    }

    /// The acceleration along its normal of every wall of `walls` at the
    /// time `t1`, the end of the step that began at the time of the mesh
    /// before (m/s²); empty when no wall accelerates. `swept` holds the
    /// volumes the faces swept in the step, h its length.
    ///
    /// The fluid at a wall has the acceleration of the wall, so the
    /// momentum equation gives ∂p/∂n = −ρ a_w·n there; the pressure
    /// gradient of the wall cells needs it (D154,
    /// [`crate::buoyancy::Balanced::set_wall_acceleration`]). Both sources
    /// take the second difference of the position over t1 − h, t1 and
    /// t1 + h, which is a_w·n at t1 to second order in h:
    ///
    /// - with expressions a wall moves with its faces, and the normal
    ///   distance a face moves is its swept volume over its area:
    ///   a_n = (δV(t1 → t1 + h) − δV(t1 − h → t1)) / (|S| h²). A face whose
    ///   nodes slide in its wall sweeps nothing and gets exactly zero;
    /// - with a bundle a wall moves with its body (the liner with none):
    ///   a_w = (d_b(t1 + h) − 2 d_b(t1) + d_b(t1 − h)) / h² from the
    ///   displacement d_b of the body's law.
    fn wall_acceleration(
        &self,
        t1: f64,
        swept: &[f64],
        walls: &[(usize, [f64; 3], f64)],
    ) -> Vec<f64> {
        let h = t1 - self.time;
        if !h.is_finite() || h <= 0.0 {
            return Vec::new();
        }
        let a: Vec<f64> = match &self.source {
            Source::Expression(d) => {
                let ahead: Vec<[f64; 3]> = self
                    .base
                    .iter()
                    .map(|&x| {
                        [
                            x[0] + d[0].at(x, t1 + h),
                            x[1] + d[1].at(x, t1 + h),
                            x[2] + d[2].at(x, t1 + h),
                        ]
                    })
                    .collect();
                walls
                    .iter()
                    .map(|&(f, _, area)| {
                        let forward = swept_volume(&self.mesh, &self.mesh.points, &ahead, f);
                        let dd = forward - swept[f];
                        // round-off of two swept volumes is no acceleration
                        let v = self.geo.cell_volume[self.mesh.owner[f] as usize];
                        if dd.abs() <= 1e-12 * v {
                            0.0
                        } else {
                            dd / (area * h * h)
                        }
                    })
                    .collect()
            }
            Source::Body(b) => {
                let body: std::collections::HashSet<usize> = b.faces.iter().copied().collect();
                let acc = b.acceleration();
                walls
                    .iter()
                    .map(|&(f, n, _)| {
                        if body.contains(&f) {
                            acc * (n[0] * b.axis[0] + n[1] * b.axis[1] + n[2] * b.axis[2])
                        } else {
                            0.0
                        }
                    })
                    .collect()
            }
            Source::Structure(s) => walls
                .iter()
                .map(|&(f, n, _)| {
                    let a = s.acceleration(f);
                    a[0] * n[0] + a[1] * n[1] + a[2] * n[2]
                })
                .collect(),
            Source::Bundle(b) => {
                let at = |t: f64| b.bundle.displacements(b.epoch, b.engine.theta(t));
                let (d0, d1, d2) = (at(t1 - h), at(t1), at(t1 + h));
                walls
                    .iter()
                    .zip(&b.wall_body)
                    .map(|(&(_, n, _), body)| {
                        let Some(i) = *body else {
                            return 0.0;
                        };
                        let a: [f64; 3] = std::array::from_fn(|k| {
                            (d2[i][k] - 2.0 * d1[i][k] + d0[i][k]) / (h * h)
                        });
                        let an = a[0] * n[0] + a[1] * n[1] + a[2] * n[2];
                        let size = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                        // a wall that slides along the axis of its body
                        if an.abs() <= 1e-9 * size { 0.0 } else { an }
                    })
                    .collect()
            }
        };
        if a.iter().all(|&x| x == 0.0) {
            Vec::new()
        } else {
            a
        }
    }

    /// Moves the mesh to time `t1` (the end of the next step): the new mesh
    /// and geometry, and the [`Grid`] of the step.
    pub fn advance(&mut self, t1: f64) -> Result<Grid> {
        let vol_now = self.geo.cell_volume[..self.mesh.n_cells].to_vec();
        let swept = self.place(t1, true)?;
        self.check_volumes(t1)?;
        // a boundary other than a wall moves in its own plane only
        for (f, name) in &self.fixed {
            let c = self.mesh.owner[*f] as usize;
            let v = self.geo.cell_volume[c];
            if swept[*f].abs() > 1e-9 * v {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::MOTION_BOUNDARY,
                        format!(
                            "the deforming mesh moves boundary `{name}` out of its plane between \
                             t = {:.6e} s and {t1:.6e} s (a face sweeps {:.3e} of the volume of its \
                             cell): only walls move with the mesh; the nodes of other boundaries \
                             may slide along them",
                            self.time,
                            swept[*f].abs() / v
                        ),
                    )
                    .boundary(name),
                ));
            }
        }
        for cells in &self.closed_constant {
            let sum = |v: &[f64]| cells.iter().map(|&c| v[c as usize]).exact_sum();
            let (v0, v1) = (sum(&vol_now), sum(&self.geo.cell_volume));
            if (v1 - v0).abs() > 1e-9 * v0 {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::MOTION_CLOSED,
                        format!(
                            "the deforming mesh changes the volume of a closed domain by {:.3e}                              between t = {:.6e} s and {t1:.6e} s, and the density is constant:                              an incompressible fluid cannot be compressed. Give the domain a                              pressure boundary, or let the density follow the pressure ([energy]                              density = \"variable\" with a closed volume)",
                            (v1 - v0) / v0,
                            self.time
                        ),
                    )
                    .key("mesh_motion"),
                ));
            }
        }
        let walls: Vec<(usize, [f64; 3], f64)> = self
            .walls
            .iter()
            .map(|&f| {
                let (n, a) = self.geo.normal_area(f);
                (f, n, a)
            })
            .collect();
        let wall_accel = self.wall_acceleration(t1, &swept, &walls);
        // the surfaces of the bodies of a bundle move with their body
        let wall_given = match &self.source {
            Source::Expression(_) => Vec::new(),
            // the faces of the body move with it, also those along its axis
            Source::Body(b) => {
                let body: std::collections::HashSet<usize> = b.faces.iter().copied().collect();
                let v = b.velocity();
                walls
                    .iter()
                    .map(|&(f, ..)| if body.contains(&f) { v } else { [0.0; 3] })
                    .collect()
            }
            // the surface of a structure with its nodes
            Source::Structure(s) => walls.iter().map(|&(f, ..)| s.velocity(f)).collect(),
            Source::Bundle(b) => {
                let v = b.velocities(b.engine.theta(t1));
                b.wall_body
                    .iter()
                    .map(|w| w.map_or([0.0; 3], |i| v[i]))
                    .collect()
            }
        };
        let g = Grid {
            vol_old: [vol_now.clone(), std::mem::take(&mut self.vol_prev)],
            swept: [swept.clone(), std::mem::take(&mut self.swept_prev)],
            walls,
            wall_given,
            accelerating: !wall_accel.is_empty(),
            wall_accel,
            rate: Vec::new(),
            flux: None,
            rate_buf: None,
        };
        self.vol_prev = vol_now;
        self.swept_prev = swept;
        self.time = t1;
        Ok(g)
    }

    /// The geometry datasets of a restart file (stage MS0 part 2): the
    /// nodes of the current level, the volumes Vⁿ and Vⁿ⁻¹, the sweep δVⁿ
    /// of the last step and the range of the volume ratios, in the order
    /// of the mesh file.
    pub fn restart_geometry(&self) -> crate::restart::RestartGeometry {
        let p = &self.mesh.points;
        let n = self.mesh.n_cells;
        let mut volumes = vec![self.geo.cell_volume[..n].to_vec()];
        if !self.vol_prev.is_empty() {
            volumes.push(self.vol_prev.clone());
        }
        let swept = if self.swept_prev.is_empty() {
            Vec::new()
        } else {
            vec![self.swept_prev.clone()]
        };
        crate::restart::RestartGeometry {
            point_id: self.mesh.point_id.clone(),
            points: foehncraft_fv::disc::Soa3 {
                x: p.iter().map(|x| x[0]).collect(),
                y: p.iter().map(|x| x[1]).collect(),
                z: p.iter().map(|x| x[2]).collect(),
            },
            volumes,
            swept,
            volume_ratio: Some([self.volume_ratio.0, self.volume_ratio.1]),
            epoch: self.epoch().map(|e| e as u64),
            body: match &self.source {
                Source::Body(b) => Some(b.restart_bytes()),
                Source::Structure(s) => Some(s.restart_bytes()),
                _ => None,
            },
        }
    }

    /// Puts the mesh at the state of the restart file `r` (read from
    /// `path`): the nodes, the volumes of the level before and the sweep of
    /// the last step from its geometry datasets, at the time of its clock.
    /// A transient file without them (written on a fixed mesh) puts the
    /// nodes where the displacement has them at that time, and the next
    /// step starts as a first one; a steady file leaves the mesh at the
    /// start time. Returns a note for the log.
    pub fn restore(
        &mut self,
        r: &crate::restart::Restart,
        path: &std::path::Path,
    ) -> Result<Option<String>> {
        let Some((_, clock, ..)) = &r.transient else {
            return Ok(None);
        };
        let t = clock.time;
        let fail = |msg: String| -> anyhow::Error {
            diag::err(
                Diagnostic::new(diag::MOTION_CONFIG, format!("{}: {msg}", path.display()))
                    .key("run.restart"),
            )
        };
        // the nodes where the motion has them at the restart time
        if let Source::Bundle(b) = &mut self.source {
            b.rebase(t);
        }
        // a body that moves the mesh: its state of the file first
        if let Source::Body(b) = &mut self.source {
            match r.geometry.as_ref().and_then(|g| g.body.as_deref()) {
                Some(bytes) => b.restore(bytes)?,
                None => {
                    return Err(fail(
                        "the restart file holds no state of the body that moves the mesh \
                         ([mesh_motion] body): it was not written by a run with that body"
                            .into(),
                    ));
                }
            }
        }
        if let Source::Structure(s) = &mut self.source {
            match r.geometry.as_ref().and_then(|g| g.body.as_deref()) {
                Some(bytes) => s.restore(bytes)?,
                None => {
                    return Err(fail(
                        "the restart file holds no state of the structure that moves the mesh \
                         ([mesh_motion] structure): it was not written by a run with it"
                            .into(),
                    ));
                }
            }
        }
        self.place(t, false)?;
        let Some(g) = &r.geometry else {
            self.vol_prev.clear();
            self.swept_prev.clear();
            self.time = t;
            self.check_volumes(t)?;
            return Ok(Some(format!(
                "the restart file holds no mesh nodes (written on a fixed mesh): the nodes                  are put where [mesh_motion] displacement has them at t = {t:.6e} s, and the                  next step starts the deforming mesh as a first step"
            )));
        };
        let n = self.mesh.n_cells;
        if g.point_id != self.mesh.point_id
            || r.cell_id[..] != self.mesh.cell_id[..n]
            || r.face_id != self.mesh.face_id
        {
            return Err(fail(
                "the restart file of a deforming mesh has another node, cell or face order than                  the mesh of the case: a deforming mesh continues on the mesh it was written on"
                    .into(),
            ));
        }
        let points: Vec<[f64; 3]> = (0..g.points.x.len())
            .map(|i| [g.points.x[i], g.points.y[i], g.points.z[i]])
            .collect();
        // the nodes must lie where the displacement has them: another
        // displacement would sweep a jump into the next step
        let size = self
            .base
            .iter()
            .flat_map(|x| x.iter())
            .fold(0.0_f64, |m, v| m.max(v.abs()))
            .max(f64::MIN_POSITIVE);
        let off = points
            .iter()
            .zip(&self.mesh.points)
            .map(|(a, b)| {
                ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
            })
            .fold(0.0_f64, f64::max);
        if off > 1e-9 * size {
            return Err(fail(format!(
                "the nodes of the restart file lie up to {off:.3e} m away from where                  [mesh_motion] displacement puts them at t = {t:.6e} s: the displacement changed                  since the file was written"
            )));
        }
        // expressions: the nodes of the file, bit for bit; a bundle keeps
        // the nodes of its device, from which the next step sweeps
        if matches!(
            self.source,
            Source::Expression(_) | Source::Body(_) | Source::Structure(_)
        ) {
            self.mesh.points = points;
            self.geo = Geometry::compute(&self.mesh);
        }
        self.check_volumes(t)?;
        self.vol_prev = g.volumes.get(1).cloned().unwrap_or_default();
        self.swept_prev = g.swept.first().cloned().unwrap_or_default();
        if let Some([lo, hi]) = g.volume_ratio {
            self.volume_ratio.0 = self.volume_ratio.0.min(lo);
            self.volume_ratio.1 = self.volume_ratio.1.max(hi);
        }
        self.time = t;
        Ok(None)
    }

    /// Puts the mesh at the nodes `points` of the time `t` with the state
    /// `body` of the body that moves it: the restart of the explicit path,
    /// which needs no earlier level.
    pub(crate) fn put(&mut self, t: f64, points: Vec<[f64; 3]>, body: Option<&[u8]>) -> Result<()> {
        anyhow::ensure!(
            points.len() == self.mesh.points.len(),
            "the restart file holds {} nodes, the mesh has {}",
            points.len(),
            self.mesh.points.len()
        );
        if let (Source::Body(b), Some(bytes)) = (&mut self.source, body) {
            b.restore(bytes)?;
        }
        self.place(t, false)?;
        self.mesh.points = points;
        self.geo = Geometry::compute(&self.mesh);
        self.vol_prev.clear();
        self.swept_prev.clear();
        self.time = t;
        self.check_volumes(t)
    }

    /// The body that moves the mesh (relief valve stage RV2), if any.
    pub fn driven(&self) -> Option<&crate::valve::Driven> {
        match &self.source {
            Source::Body(b) => Some(b),
            _ => None,
        }
    }

    /// The elastic structure that moves the mesh (stage MS6), if any.
    pub fn structure(&self) -> Option<&crate::fsi::Fsi> {
        match &self.source {
            Source::Structure(s) => Some(s),
            _ => None,
        }
    }

    /// As [`structure`](Self::structure), to couple it.
    pub fn structure_mut(&mut self) -> Option<&mut crate::fsi::Fsi> {
        match &mut self.source {
            Source::Structure(s) => Some(s),
            _ => None,
        }
    }

    /// The nodes of the mesh file.
    pub fn base(&self) -> &[[f64; 3]] {
        &self.base
    }

    /// What the next step changes, to repeat it ([`rewind`](Self::rewind)).
    pub fn mark(&self) -> Mark {
        Mark {
            points: self.mesh.points.clone(),
            geo: self.geo.clone(),
            vol_prev: self.vol_prev.clone(),
            swept_prev: self.swept_prev.clone(),
            volume_ratio: self.volume_ratio,
            time: self.time,
        }
    }

    /// Takes the mesh back to the level of `mark`.
    pub fn rewind(&mut self, mark: &Mark) {
        self.mesh.points.clone_from(&mark.points);
        self.geo.clone_from(&mark.geo);
        self.vol_prev.clone_from(&mark.vol_prev);
        self.swept_prev.clone_from(&mark.swept_prev);
        self.volume_ratio = mark.volume_ratio;
        self.time = mark.time;
    }

    /// Advances the body that moves the mesh to `t1` under the flow force
    /// of the last step (before [`advance`](Self::advance) moves the
    /// nodes there); returns its events. Nothing without a body.
    pub fn drive(&mut self, t1: f64) -> Vec<foehncraft_structure::body::Event> {
        match &mut self.source {
            Source::Body(b) => b.drive(t1),
            _ => Vec::new(),
        }
    }

    /// The total volume of the current mesh (m³).
    pub fn volume(&self) -> f64 {
        self.geo.cell_volume[..self.mesh.n_cells]
            .iter()
            .copied()
            .exact_sum()
    }

    /// The largest |Σ_f ±δV_f − ΔV| / V of the cells for the last step: the
    /// closure of the space conservation law (round-off).
    pub fn closure(&self, grid: &Grid) -> f64 {
        let m = &self.mesh;
        let mut worst = 0.0_f64;
        for c in 0..m.n_cells {
            let mut s = 0.0;
            for (f, is_nb) in m.cell_face_iter(c) {
                s += if is_nb {
                    -grid.swept[0][f]
                } else {
                    grid.swept[0][f]
                };
            }
            let v = self.geo.cell_volume[c];
            let dv = v - grid.vol_old[0][c];
            worst = worst.max((s - dv).abs() / v);
        }
        worst
    }
}

impl BundleSource {
    /// The bundle of `case` on its run mesh `mesh` (the epoch mesh of the
    /// start angle, as [`crate::case::mesh_for`] read it), with the wall
    /// faces `walls` of the case.
    fn new(
        case: &FlowCase,
        mesh: &Mesh,
        walls: &[usize],
        epoch: Option<usize>,
        t0: f64,
    ) -> Result<Self> {
        let start = match epoch {
            Some(e) => bundle_epoch(case, false, Some(e))?,
            None => bundle_start(case, false)?,
        };
        let Some(start) = start else {
            anyhow::bail!("no motion bundle");
        };
        let engine = engine_of(case)?;
        let BundleStart {
            bundle,
            epoch,
            theta: _,
            mesh: em,
        } = start;
        let file_error = |msg: String| {
            diag::err(Diagnostic::new(diag::MOTION_BUNDLE_FILES, msg).key("mesh_motion.bundle"))
        };
        // the run mesh is the epoch mesh, node for node
        let same = mesh.n_cells == em.mesh.n_cells
            && mesh.n_faces() == em.mesh.n_faces()
            && mesh.points.len() == em.mesh.points.len()
            && mesh
                .points
                .iter()
                .zip(&em.mesh.points)
                .all(|(a, b)| (0..3).all(|k| a[k].to_bits() == b[k].to_bits()));
        if !same {
            return Err(file_error(format!(
                "the mesh of the run ({} cells, {} nodes) is not the mesh of epoch {epoch} of the \
                 bundle ({} cells, {} nodes) node for node",
                mesh.n_cells,
                mesh.points.len(),
                em.mesh.n_cells,
                em.mesh.points.len()
            )));
        }
        // the surfaces of the bodies are walls of the case
        let mut patch_body: Vec<Option<usize>> = Vec::with_capacity(mesh.boundaries.len());
        for p in &mesh.boundaries {
            let body = bundle.role(&p.name).and_then(crate::bundle::Role::body);
            let wall = matches!(
                case.boundary.get(&p.name),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            );
            if let (Some(b), false) = (body, wall) {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::MOTION_CONFIG,
                        format!(
                            "the boundary `{}` is a surface of the moving body `{}` of the motion \
                             bundle: it must be a wall of the case (type = \"wall\")",
                            p.name, bundle.index.bodies[b].name
                        ),
                    )
                    .boundary(&p.name),
                ));
            }
            patch_body.push(body);
        }
        let wall_body = walls
            .iter()
            .map(|&f| {
                mesh.boundaries
                    .iter()
                    .position(|p| p.range().contains(&f))
                    .and_then(|i| patch_body[i])
            })
            .collect();
        let layout = crate::motion_device::Layout::of(mesh);
        let rest = crate::motion_device::soa_of(&mesh.points);
        let weights: Vec<f64> = em.weights.iter().flatten().copied().collect();
        let device = crate::motion_device::create(
            &case.run.backend,
            &crate::motion_device::Setup {
                layout: &layout,
                rest: &rest,
                weights: &weights,
                bodies: em.weights.len(),
            },
            &case.run.ptx,
        )?;
        let mut s = Self {
            bundle,
            epoch,
            engine,
            limit: None,
            device,
            wall_body,
        };
        s.rebase(t0);
        Ok(s)
    }

    /// The crank angle `theta` moved by whole periods into the certified
    /// range of the epoch, `valid_from` to `end` (`None` outside it). An
    /// epoch that starts the cycle is certified before its start, and the
    /// last one ends where the cycle starts again.
    fn in_range(&self, theta: f64) -> Option<f64> {
        let e = &self.bundle.index.epochs[self.epoch];
        let p = self.bundle.period();
        let tol = 1e-9 * p;
        let c = self.bundle.in_cycle(theta);
        [c, c - p, c + p]
            .into_iter()
            .find(|x| (e.start - tol..=e.end + tol).contains(x))
            .or_else(|| {
                [c, c - p, c + p]
                    .into_iter()
                    .find(|x| (e.valid_from - tol..=e.end + tol).contains(x))
            })
    }

    /// Sets the crank angle at which the epoch ends for a run that stands
    /// at the time `t` (a bundle with several epochs; the hand-over to the
    /// next epoch mesh happens there, engine stage EN1).
    fn rebase(&mut self, t: f64) {
        self.limit = None;
        if self.bundle.index.epochs.len() <= 1 {
            return;
        }
        let theta = self.engine.theta(t);
        let e = &self.bundle.index.epochs[self.epoch];
        // outside the range of the epoch (the nodes are put there before
        // the state of a restart file is known): the end that follows
        let c = self.in_range(theta).unwrap_or_else(|| {
            let c = self.bundle.in_cycle(theta);
            if c > e.end {
                c - self.bundle.period()
            } else {
                c
            }
        });
        self.limit = Some(theta + (e.end - c));
    }

    /// Fails when the crank angle `theta` of the time `t` lies behind the
    /// end of the epoch of the run (MOV007).
    fn check_range(&self, theta: f64, t: f64) -> Result<()> {
        let Some(limit) = self.limit else {
            return Ok(());
        };
        if theta > limit + 1e-9 * self.bundle.period() {
            let n = self.bundle.index.epochs.len();
            return Err(diag::err(
                Diagnostic::new(
                    diag::MOTION_BUNDLE_RANGE,
                    format!(
                        "the run reaches the crank angle {theta:.6} degrees at t = {t:.6e} s, \
                         behind the end of epoch {} of the motion bundle at {limit:.6} degrees, \
                         without the hand-over of the solution to the mesh of epoch {} (engine \
                         stage EN1): a step must end at the angle of the event, at t = {:.6e} \
                         s",
                        self.epoch,
                        (self.epoch + 1) % n,
                        (limit - self.engine.start_angle) / self.engine.rate()
                    ),
                )
                .key("time.end_time"),
            ));
        }
        Ok(())
    }

    /// The velocity of every body at the crank angle `theta` (m/s).
    fn velocities(&self, theta: f64) -> Vec<[f64; 3]> {
        self.bundle.velocities(theta, self.engine.rate())
    }
}

impl Flow {
    /// Gives the flow solver the grid of a deforming mesh for the next
    /// step (stage MS0).
    pub fn attach_grid(&mut self, mut g: Grid) -> Result<()> {
        let nf = self.disc.n_faces;
        let flux = self.dev.alloc(nf)?;
        let conv = self.dev.alloc(nf)?;
        self.dev.upload(flux, &vec![0.0; nf])?;
        g.flux = Some((flux, conv));
        // (one rank: the volume rates of each step on the device, G3)
        if self.dev.comm().is_none() {
            g.rate_buf = Some(self.dev.alloc(nf)?);
        }
        self.grid = Some(Box::new(g));
        self.wall_rows()
    }

    /// Some wall of the mesh of all ranks accelerates in the step of the
    /// attached grid.
    pub(crate) fn walls_accelerate(&self) -> bool {
        self.grid.as_deref().is_some_and(|g| g.accelerating)
    }

    /// The walls of the grid that accelerate along their normal, into the
    /// pressure gradient of their cells: the zero-gradient rows of the
    /// balanced-force arrays take −ρ a_n (n·r) (D154,
    /// [`crate::buoyancy::Balanced::set_wall_acceleration`]). A flow
    /// without a body force gets the arrays for these rows alone. Nothing
    /// without such a wall. (A volume-of-fluid case, D293, takes a_n in the
    /// reconstruction of its pressure force, [`crate::vof::Vof`]; a
    /// two-fluid case builds it another way, D352, and keeps its rows.)
    fn wall_rows(&mut self) -> Result<()> {
        let Some(g) = self.grid.as_deref() else {
            return Ok(());
        };
        // (on ranks every rank goes on when a wall of some rank accelerates:
        // the refresh below exchanges halo values)
        if !g.accelerating || self.two_fluid.is_some() {
            return Ok(());
        }
        let ni = self.disc.n_interior;
        if let Some(v) = self.vof.as_deref_mut() {
            let mut a = vec![0.0; self.disc.n_faces - ni];
            for (&(f, ..), &an) in g.walls.iter().zip(&g.wall_accel) {
                a[f - ni] = an;
            }
            return v.set_wall_acceleration(self.dev.as_mut(), &a);
        }
        let mut a = vec![[0.0; 3]; self.disc.n_faces - ni];
        for (&(f, n, _), &an) in g.walls.iter().zip(&g.wall_accel) {
            a[f - ni] = [an * n[0], an * n[1], an * n[2]];
        }
        if self.buoyancy.is_none() {
            self.buoyancy = Some(Box::new(crate::buoyancy::Balanced::new(
                crate::buoyancy::Constants::no_force(self.phys.rho),
                &self.disc,
                &self.lsq_p,
                &self.bc.p_zero_gradient,
            )));
        }
        self.buoyancy
            .as_mut()
            .expect("the balanced-force arrays")
            .set_wall_acceleration(&a);
        self.refresh_buoyancy()
    }

    /// The start of a time step on a deforming mesh: the volume rates of
    /// the faces with the coefficients `a` and the step `dt`, the walls
    /// moving with the mesh, the grid mass flux and the old-level
    /// densities of the time terms (a constant density; the variable one
    /// sets them in [`Flow::refresh_density`], and here the grid mass flux
    /// of the densities the step starts from).
    pub(crate) fn grid_step_start(&mut self, a: [f64; 3], dt: f64) -> Result<()> {
        let Some(g) = self.grid.as_deref_mut() else {
            return Ok(());
        };
        g.set_step(a, dt);
        if let Some(r) = g.rate_buf
            && g.rate.len() == self.disc.n_faces
        {
            self.dev.upload(r, &g.rate)?;
        }
        let ub = self.bc.ub.clone();
        self.set_boundary_velocity(&ub)?;
        if self.vof.is_some() {
            // (the densities of the levels follow with the new α of the step)
            self.vof_grid_flux()
        } else if self.density.is_none() {
            let rho = self.phys.rho;
            let g = self.grid.as_deref().expect("grid");
            let nf = self.disc.n_faces;
            let m: Vec<f64> = g.rate.iter().map(|r| rho * r).collect();
            debug_assert_eq!(m.len(), nf);
            let nc = self.disc.n_cells;
            let vol = &self.disc.cell_volume[..nc];
            let r = vec![rho; nc];
            let [o1, o2] = g.old_densities(vol, [&r, &r]);
            let (flux, _) = g.flux.expect("grid buffers");
            self.dev.upload(flux, &m)?;
            self.dev.set_variable_density(None, Some(&o1), Some(&o2))?;
            self.phys.grid_flux = Some(std::sync::Arc::new(m));
            Ok(())
        } else if let (Some(d), Some(g)) = (self.density.as_deref(), self.grid.as_deref()) {
            // a variable density: the grid mass flux with the face densities
            // the step starts from, for the first convecting flux of the
            // step, which is formed before the density refresh of the step
            // start renews it with the levels (without it that flux was
            // the absolute one, and a uniform flow through a moving mesh
            // did not stay uniform within the outer iterations of a step)
            if d.rho_face.len() == g.rate.len()
                && let Some((flux, _)) = g.flux
            {
                let m = g.mass_flux(&d.rho_face);
                self.dev.upload(flux, &m)?;
                self.phys.grid_flux = Some(std::sync::Arc::new(m));
            }
            Ok(())
        } else {
            Ok(())
        }
    }

    /// The grid mass flux ρ_f Ḟ_f of a volume-of-fluid case with the face
    /// densities of its last mixture (nothing on a fixed mesh).
    pub(crate) fn vof_grid_flux(&mut self) -> Result<()> {
        if let (Some(g), Some(v)) = (self.grid.as_deref(), self.vof.as_deref())
            && let Some((flux, _)) = g.flux
            && g.rate.len() == v.rho_face.len()
        {
            let m = g.mass_flux(&v.rho_face);
            self.dev.upload(flux, &m)?;
            self.phys.grid_flux = Some(std::sync::Arc::new(m));
        }
        Ok(())
    }

    /// The relative flux of `m` on a deforming mesh (`m` itself without
    /// one).
    pub(crate) fn grid_relative(&mut self, m: Buf) -> Result<Buf> {
        let Some((flux, conv)) = self.grid.as_deref().and_then(|g| g.flux) else {
            return Ok(m);
        };
        self.dev.lincomb(conv, 1.0, m, -1.0, flux)?;
        Ok(conv)
    }
}
