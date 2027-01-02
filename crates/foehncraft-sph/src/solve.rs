//! The time steps of a stand-alone SPH run on the CPU threads.
//!
//! One step (position Verlet, Zhang, Rezavand & Hu 2020, J. Comput. Phys.
//! 404) goes half a step with position and density, computes the
//! acceleration there, moves the velocity over the whole step and the
//! position over its second half, and computes the density rate with the new
//! velocity: two passes over the neighbour list and one update of the
//! offsets per step.
//!
//! The list holds the neighbours up to the kernel support plus a skin and
//! is kept until a particle has moved half the skin.

use crate::adapt::{Counts, Field, largest_of_bins};
use crate::case::{
    Backend, Case, Precision, StabilisationSpec, TurbulenceSpec, ViscousSpec, Wall, WallSpec,
};
use crate::couple::{Around, Outside};
use crate::fill::{self, Kernel, Quality, Start};
use crate::friction::Friction;
use crate::grid::Grid;
use crate::heat::Heat;
use crate::nozzle::{Fresh, Nozzles, Poured};
use crate::restart::{Checkpoint, Head};
use crate::shape::norm;
use crate::slip::Slip;
use crate::{Error, codes};
use foehncraft_core::Real;
use foehncraft_kernels::sph::{self, PairReal, Params, Share, View};
use foehncraft_kernels::sph_step::{
    ALONE, KIND_SHIFT, Leads, NOZZLE_SHIFT, SHARES, SURFACE, nozzle_of, shares_of,
};
use foehncraft_kernels::turb::sgs;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;

/// Skin of the neighbour list over the smoothing length.
pub(crate) const SKIN: f64 = 0.4;
/// Particles per task.
pub(crate) const GRAIN: usize = 512;

/// Steps from one sample of the loads on the walls to the next.
pub(crate) const SAMPLE: usize = 4;

/// Force and torque of the liquid on a wall.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Load {
    /// Force (N; per metre of depth in 2D).
    pub force: [f64; 3],
    /// Torque about the pivot of the wall (N m).
    pub torque: [f64; 3],
}

impl Load {
    /// Adds another load.
    pub(crate) fn add(&mut self, o: &Self) {
        for d in 0..3 {
            self.force[d] += o.force[d];
            self.torque[d] += o.torque[d];
        }
    }
}

/// The mean loads on the walls since the last row of the monitor, from the
/// forces that moved the liquid. (The forces of the state after a step are
/// not those: the pressure waves between the particles bias them.)
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct MeanLoads {
    sum: Vec<Load>,
    samples: usize,
    last: Vec<Load>,
    /// The sums of the shares of the loads (`crate::detail`), of the same
    /// samples.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    shares: Vec<f64>,
    /// The torque of the liquid on all walls about the point of the budget
    /// times the time step, summed over every step since the last row, and
    /// the time of those steps.
    #[serde(default, skip_serializing_if = "is_zero")]
    impulse: [f64; 4],
}

fn is_zero(v: &[f64; 4]) -> bool {
    *v == [0.0; 4]
}

impl MeanLoads {
    /// Takes a sample.
    pub(crate) fn add(&mut self, l: &[Load]) {
        self.sum.resize(l.len(), Load::default());
        for (s, l) in self.sum.iter_mut().zip(l) {
            s.add(l);
        }
        self.samples += 1;
    }

    /// Adds a part to the last sample.
    pub(crate) fn more(&mut self, l: &[Load]) {
        for (s, l) in self.sum.iter_mut().zip(l) {
            s.add(l);
        }
    }

    /// Adds a part to the torque of the step that [`Self::add_torque`] took.
    pub(crate) fn more_torque(&mut self, t: [f64; 3], dt: f64) {
        for d in 0..3 {
            self.impulse[d] += t[d] * dt;
        }
    }

    /// Takes the shares of the sample that [`Self::add`] takes next.
    pub(crate) fn add_shares(&mut self, l: &[f64]) {
        if self.shares.len() != l.len() {
            // (a restart file of a run with other parts: its sums are lost)
            self.shares = vec![0.0; l.len()];
        }
        for (s, l) in self.shares.iter_mut().zip(l) {
            *s += l;
        }
    }

    /// Takes the torque of a step about the point of the budget.
    pub(crate) fn add_torque(&mut self, t: [f64; 3], dt: f64) {
        for d in 0..3 {
            self.impulse[d] += t[d] * dt;
        }
        self.impulse[3] += dt;
    }

    /// What was gathered since the last row: the mean of the shares of the
    /// samples (empty without a new sample) and the torque of every step.
    /// To call before [`Self::take`].
    pub(crate) fn take_sampled(&mut self) -> crate::detail::Sampled {
        let f = 1.0 / self.samples.max(1) as f64;
        let mut shares = std::mem::take(&mut self.shares);
        if self.samples == 0 {
            shares.clear();
        }
        for v in &mut shares {
            *v *= f;
        }
        let [x, y, z, span] = std::mem::take(&mut self.impulse);
        crate::detail::Sampled {
            shares,
            impulse: [x, y, z],
            span,
        }
    }

    /// Whether there is nothing to report yet.
    pub(crate) fn is_new(&self) -> bool {
        self.samples == 0 && self.last.is_empty()
    }

    /// The mean of the samples, or the last mean without a new one.
    pub(crate) fn take(&mut self) -> Vec<Load> {
        if self.samples > 0 {
            let f = 1.0 / self.samples as f64;
            self.last = std::mem::take(&mut self.sum);
            for l in &mut self.last {
                l.force = l.force.map(|v| f * v);
                l.torque = l.torque.map(|v| f * v);
            }
            self.samples = 0;
        }
        self.last.clone()
    }
}

/// What a run reports at a time.
#[derive(Debug, Clone, Serialize)]
pub struct Monitor {
    /// Step.
    pub step: usize,
    /// Time (s).
    pub time: f64,
    /// Time step (s).
    pub dt: f64,
    /// Liquid particles.
    pub particles: usize,
    /// Kinetic energy (J).
    pub kinetic: f64,
    /// Potential energy of gravity about the origin (J).
    pub potential: f64,
    /// Largest speed (m/s).
    pub max_speed: f64,
    /// Lowest position of a liquid particle, each direction (m).
    pub lower: [f64; 3],
    /// Highest position of a liquid particle, each direction (m).
    pub upper: [f64; 3],
    /// Loads on the walls, in case order: the mean since the row before.
    pub loads: Vec<Load>,
    /// What came out of the nozzles, with nozzles.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub poured: Option<Poured>,
    /// Temperatures and heat flows, with `[energy]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub warmth: Option<crate::heat::Warmth>,
    /// What slides along the walls in the last sample, with `[wall.slip]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub slides: Option<crate::slip::Slides>,
}

/// The particles at a time.
#[derive(Debug, Clone)]
pub struct Frame {
    /// Step.
    pub step: usize,
    /// Time (s).
    pub time: f64,
    /// Positions, the liquid first, then the walls.
    pub x: Vec<[f64; 3]>,
    /// Velocities.
    pub v: Vec<[f64; 3]>,
    /// Pressures (Pa; 0 at walls).
    pub p: Vec<f64>,
    /// Densities (kg/m³; the reference density at walls).
    pub rho: Vec<f64>,
    /// 1 at the free surface.
    pub surface: Vec<bool>,
    /// Number of a particle at the start.
    pub id: Vec<u32>,
    /// Wall index of the wall particles.
    pub wall: Vec<u32>,
    /// Number of liquid particles.
    pub liquid: usize,
    /// Volume at rest of every particle (m³; m² in 2D), when they are of
    /// several sizes, and of the liquid particles of several fluids; else
    /// empty.
    pub volume: Vec<f64>,
    /// The fluid of every particle, a number of [`Case::materials`], with
    /// several fluids; else empty. Walls have that of the fluids.
    pub fluid: Vec<u8>,
    /// The wetted walls, the pressure at the walls and the empty spaces
    /// beside the particles (`crate::detail`), when a run has them.
    pub fields: Option<crate::detail::Fields>,
    /// The nozzle that a particle is still in, from 1 on, or 0, with
    /// nozzles; else empty.
    pub nozzle: Vec<u8>,
    /// The viscosity (Pa s) of every particle and its shear rate (1/s) in the
    /// last step (0 at walls), with a viscosity law; else empty.
    pub viscosity: Vec<f64>,
    /// See `viscosity`.
    pub shear_rate: Vec<f64>,
    /// The temperature (K) of every particle, with `[energy]`; else empty. A
    /// wall has the one behind its surface, or that of `[fluid]`.
    pub temperature: Vec<f64>,
}

impl Frame {
    /// Leaves out the walls.
    pub fn without_walls(&mut self) {
        let n = self.liquid;
        self.x.truncate(n);
        self.v.truncate(n);
        self.p.truncate(n);
        self.rho.truncate(n);
        self.surface.truncate(n);
        self.id.truncate(n);
        self.wall.truncate(n);
        self.volume.truncate(n);
        self.fluid.truncate(n);
        self.nozzle.truncate(n);
        self.viscosity.truncate(n);
        self.shear_rate.truncate(n);
        self.temperature.truncate(n);
        if let Some(f) = &mut self.fields {
            // (fields of the walls)
            f.wetted.clear();
            f.wall_pressure.clear();
            f.region.truncate(n);
        }
    }

    /// The particles of a start, with the walls.
    pub fn of(s: &Start, c: &Case) -> Self {
        let (n, all) = (s.x.len(), s.x.len() + s.walls.len());
        let mut wall = vec![0; n];
        wall.extend(s.walls.iter().map(|w| w.wall));
        let mut v = s.v.clone();
        v.resize(all, [0.0; 3]);
        Self {
            step: 0,
            time: 0.0,
            x: s.x
                .iter()
                .copied()
                .chain(s.walls.iter().map(|w| w.x))
                .collect(),
            v,
            p: vec![0.0; all],
            rho: vec![c.fluid.density; all],
            surface: vec![false; all],
            id: (0..all as u32).collect(),
            wall,
            liquid: n,
            volume: if s.volumes.is_empty() {
                Vec::new()
            } else {
                let of = |w: &fill::WallParticle| w.spacing.powi(c.sph.dimension as i32);
                let walls = s.walls.iter().map(of);
                s.volumes.iter().copied().chain(walls).collect()
            },
            temperature: if s.temperature.is_empty() {
                Vec::new()
            } else {
                let walls = std::iter::repeat_n(c.materials()[0].temperature, s.walls.len());
                s.temperature.iter().copied().chain(walls).collect()
            },
            fluid: if s.fluid.is_empty() {
                Vec::new()
            } else {
                let walls = std::iter::repeat_n(c.fluids.len() as u8 + 1, s.walls.len());
                s.fluid.iter().copied().chain(walls).collect()
            },
            fields: None,
            nozzle: Vec::new(),
            viscosity: Vec::new(),
            shear_rate: Vec::new(),
        }
    }
}

/// Seconds spent in the parts of a run.
#[derive(Debug, Clone, Copy, Default, Serialize)]
pub struct Timings {
    /// The start.
    pub start: f64,
    /// Neighbour lists.
    pub lists: f64,
    /// Pair sums.
    pub pairs: f64,
    /// The rest of the steps.
    pub update: f64,
    /// The rows of the monitor and the particle files, with the numbers of
    /// [`crate::detail`] (`sph_loads.csv`, `sph_gaps.csv`, `sph_budget.csv`
    /// and their fields in the particle files).
    pub outputs: f64,
}

/// Seconds of the passes of the steps and of the parts of the new lists:
/// where [`Timings::pairs`], [`Timings::update`] and [`Timings::lists`] go.
/// On a device a pass has to end before its time can be read, and that wait
/// costs time itself: there the passes are timed in one step of 16 and the
/// times are scaled up, so they are estimates.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
pub struct Passes {
    /// Half steps, the kick and the walls that move.
    pub moves: f64,
    /// Rates of strain: viscous stresses, law of the wall, eddies.
    pub strain: f64,
    /// The implicit viscous step, with the viscosity laws.
    pub friction: f64,
    /// Temperature.
    pub heat: f64,
    /// Surface tension.
    pub films: f64,
    /// Accelerations, and with them the loads on the walls.
    pub forces: f64,
    /// Densities, shifting and the largest values of the step.
    pub density: f64,
    /// Of the new lists: sorting the particles and building the lists.
    pub build: f64,
    /// Of the new lists: splitting and merging particles (`[[refine]]`).
    pub sizes: f64,
}

/// Of how many steps a device times the passes of one ([`Passes`]).
pub(crate) const TIMED: usize = 16;

impl Passes {
    /// The times since `before`.
    fn since(self, before: Self) -> Self {
        Self {
            moves: self.moves - before.moves,
            strain: self.strain - before.strain,
            friction: self.friction - before.friction,
            heat: self.heat - before.heat,
            films: self.films - before.films,
            forces: self.forces - before.forces,
            density: self.density - before.density,
            build: self.build - before.build,
            sizes: self.sizes - before.sizes,
        }
    }
}

/// Adds the time since `$clock` was read to `$slot` and reads it again.
macro_rules! lap {
    ($clock:ident, $slot:expr) => {{
        let now = Instant::now();
        $slot += (now - $clock).as_secs_f64();
        $clock = now;
    }};
}

/// The numbers of a finished run.
#[derive(Debug, Clone, Serialize)]
pub struct Summary {
    /// Steps.
    pub steps: usize,
    /// Time (s).
    pub time: f64,
    /// Liquid particles at the start.
    pub particles: usize,
    /// Wall particles.
    pub wall_particles: usize,
    /// Particles that left the domain.
    pub lost: usize,
    /// What came out of the nozzles, with nozzles.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub poured: Option<Poured>,
    /// Neighbour lists built.
    pub lists: usize,
    /// Particles split and pairs merged (`[[refine]]`).
    pub split: usize,
    /// See `split`.
    pub merged: usize,
    /// Speed of sound (m/s).
    pub sound_speed: f64,
    /// Quality of the start.
    pub quality: Quality,
    /// Mean number of list entries of a particle (the last list).
    pub neighbours: f64,
    /// Mean iterations of a step for the friction (`sph.viscous =
    /// "implicit"`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub friction_iterations: Option<f64>,
    /// Where the pair sums ran.
    pub device: String,
    /// Wall-clock seconds.
    pub seconds: Timings,
    /// Seconds of the passes of the steps and of the parts of the lists.
    pub passes: Passes,
    /// Liquid particles times steps per second of the steps.
    pub particle_steps_per_second: f64,
}

/// Puts `v` into the order `from`.
fn take<T: Copy + Send + Sync>(v: &mut Vec<T>, from: &[usize]) {
    *v = from.par_iter().map(|&i| v[i]).collect();
}

/// The liquid.
#[derive(Default)]
pub(crate) struct Liquid {
    pub(crate) x: Vec<[f64; 3]>,
    pub(crate) v: Vec<[f64; 3]>,
    pub(crate) rho: Vec<f64>,
    pub(crate) rate: Vec<f64>,
    /// Velocity of the shifting.
    pub(crate) drift: Vec<[f64; 3]>,
    pub(crate) surface: Vec<bool>,
    /// Without enough neighbours to be a liquid: a drop on its own.
    pub(crate) alone: Vec<bool>,
    pub(crate) id: Vec<u32>,
    pub(crate) centre: Vec<[f64; 3]>,
    pub(crate) cell: Vec<u32>,
    /// First particle of every bin.
    pub(crate) start: Vec<u32>,
    /// Masses of particles of several sizes or fluids, and smoothing
    /// lengths of particles of several sizes, else empty.
    pub(crate) m: Vec<f64>,
    pub(crate) h: Vec<f64>,
    /// The fluid of every particle, with several fluids, else empty.
    pub(crate) kind: Vec<u8>,
    /// The nozzle that holds every particle, from 1 on, or 0, with nozzles,
    /// else empty.
    pub(crate) nozzle: Vec<u8>,
    /// Temperatures (K), with `[energy]`, else empty.
    pub(crate) t: Vec<f64>,
    /// Several fluids: new particles get a fluid and a mass.
    pub(crate) several: bool,
    /// They get a temperature.
    pub(crate) warm: bool,
}

/// A fluid of a run with several.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Kind {
    /// Reference density.
    pub(crate) rho0: f64,
    /// Dynamic viscosity.
    pub(crate) viscosity: f64,
    /// Density under the largest tension.
    pub(crate) least: f64,
    /// Surface tension against a gas.
    pub(crate) surface: f64,
}

impl Liquid {
    /// The mass of particle `i`, `all` when all are the same.
    #[inline]
    pub(crate) fn mass(&self, i: usize, all: f64) -> f64 {
        if self.m.is_empty() { all } else { self.m[i] }
    }

    /// Sorts the particles into the bins of a grid; those outside are lost.
    /// Returns their number.
    pub(crate) fn sort(&mut self, grid: &Grid) -> usize {
        // the liquid: out of the grid is lost
        let l = self;
        let found: Vec<Option<u32>> =
            l.x.par_iter()
                .map(|x| grid.bin(*x).map(|b| b as u32))
                .collect();
        let keep: Vec<u32> = (0..l.x.len() as u32)
            .filter(|&i| found[i as usize].is_some())
            .collect();
        let lost = l.x.len() - keep.len();
        let cells: Vec<u32> = keep.iter().filter_map(|&i| found[i as usize]).collect();
        let (start, order) = grid.sort(&cells);
        l.start = start;
        let from: Vec<usize> = order.iter().map(|&k| keep[k as usize] as usize).collect();
        take(&mut l.x, &from);
        take(&mut l.v, &from);
        take(&mut l.rho, &from);
        take(&mut l.rate, &from);
        take(&mut l.drift, &from);
        take(&mut l.surface, &from);
        take(&mut l.alone, &from);
        take(&mut l.id, &from);
        if !l.m.is_empty() {
            take(&mut l.m, &from);
        }
        if !l.h.is_empty() {
            take(&mut l.h, &from);
        }
        if !l.kind.is_empty() {
            take(&mut l.kind, &from);
        }
        if !l.nozzle.is_empty() {
            take(&mut l.nozzle, &from);
        }
        if !l.t.is_empty() {
            take(&mut l.t, &from);
        }
        l.cell = order.par_iter().map(|&k| cells[k as usize]).collect();
        l.centre = l
            .cell
            .par_iter()
            .map(|&c| grid.centre(grid.coordinates(c as usize / grid.per())))
            .collect();
        lost
    }

    /// The marks of the particles as the GPU kernels keep them, with the
    /// fluid in the bits from [`KIND_SHIFT`] on.
    pub(crate) fn flags(&self) -> Vec<u32> {
        let of = |(s, a): (&bool, &bool)| (u32::from(*s) * SURFACE) | (u32::from(*a) * ALONE);
        let mut out: Vec<u32> = self.surface.iter().zip(&self.alone).map(of).collect();
        for (f, k) in out.iter_mut().zip(&self.kind) {
            *f |= u32::from(*k) << KIND_SHIFT;
        }
        for (f, k) in out.iter_mut().zip(&self.nozzle) {
            *f |= u32::from(*k) << NOZZLE_SHIFT;
        }
        out
    }

    /// Adds the layers that are missing in the plugs of the nozzles.
    pub(crate) fn join(&mut self, fresh: &[Fresh], next: &mut u32) {
        for p in fresh {
            self.x.push(p.x);
            self.v.push([0.0; 3]);
            self.drift.push([0.0; 3]);
            self.rho.push(p.density);
            self.rate.push(0.0);
            self.surface.push(false);
            self.alone.push(false);
            self.id.push(*next);
            *next = next.wrapping_add(1);
            self.nozzle.push(p.nozzle);
            if self.warm {
                self.t.push(p.temperature);
            }
            if self.several {
                self.kind.push(p.fluid);
                self.m.push(p.mass);
            }
        }
    }
}

/// The walls: the particles at rest and as they stand.
#[derive(Default)]
pub(crate) struct Walls {
    pub(crate) x0: Vec<[f64; 3]>,
    pub(crate) n0: Vec<[f64; 3]>,
    pub(crate) depth: Vec<f64>,
    pub(crate) wall: Vec<u32>,
    pub(crate) x: Vec<[f64; 3]>,
    pub(crate) centre: Vec<[f64; 3]>,
    pub(crate) start: Vec<u32>,
    /// Volumes and smoothing lengths of walls of several sizes, else empty.
    pub(crate) volume: Vec<f64>,
    pub(crate) h: Vec<f64>,
}

impl Walls {
    /// The normal of the wall particle nearest to `x` within `reach`.
    pub(crate) fn beside(
        &self,
        g: &Grid,
        poses: &[foehncraft_kernels::sph_step::Pose],
        x: [f64; 3],
        reach: f64,
    ) -> Option<[f64; 3]> {
        if self.start.is_empty() {
            return None;
        }
        let mut best = (reach, None);
        for (cell, _) in g.around(g.cell(x)?) {
            for j in self.start[cell * g.per()]..self.start[(cell + 1) * g.per()] {
                let j = j as usize;
                let r = norm([0, 1, 2].map(|d| x[d] - self.x[j][d]));
                if r < best.0 {
                    best = (r, Some(j));
                }
            }
        }
        let j = best.1?;
        let m = &poses[crate::detail::wall_of(self.wall[j])];
        Some(turn(self.n0[j], m.axis, (m.sin, m.cos)))
    }
}

/// The arrays of the pair sums in their precision.
#[derive(Default)]
pub(crate) struct Pack<R> {
    pub(crate) x: Vec<[R; 4]>,
    pub(crate) v: Vec<[R; 4]>,
    pub(crate) wx: Vec<[R; 4]>,
    pub(crate) wv: Vec<[R; 4]>,
    pub(crate) wn: Vec<[R; 4]>,
    pub(crate) wa: Vec<[R; 4]>,
    /// Angular velocities of the walls and rates of strain of the liquid,
    /// only with the viscous force from gradients.
    pub(crate) ws: Vec<[R; 4]>,
    pub(crate) strain: Vec<[R; 4]>,
    /// Smoothing lengths, or empty.
    pub(crate) h: Vec<R>,
    pub(crate) wh: Vec<R>,
    /// Reference density and viscosity of the fluid of every particle, or
    /// empty.
    pub(crate) fluid: Vec<[R; 2]>,
    /// The films of the surface tension and the curvatures of the surface,
    /// or empty.
    pub(crate) film: Vec<[R; 4]>,
    pub(crate) curve: Vec<[R; 2]>,
}

/// The rigid motion of a wall.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Motion {
    pub(crate) velocity: [f64; 3],
    pub(crate) omega: [f64; 3],
    pub(crate) pivot: [f64; 3],
    /// Time until it has its speed.
    pub(crate) ramp: f64,
    /// Mean of the cosines of the advancing and the receding contact angle.
    pub(crate) wetting: f64,
    /// Half the difference of the two cosines.
    pub(crate) spread: f64,
}

pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `a` turned about the unit axis `e` by the angle with cosine `c` and sine
/// `s` (Rodrigues).
fn turn(a: [f64; 3], e: [f64; 3], (s, c): (f64, f64)) -> [f64; 3] {
    let k = cross(e, a);
    let d = dot(e, a) * (1.0 - c);
    [
        a[0] * c + k[0] * s + e[0] * d,
        a[1] * c + k[1] * s + e[1] * d,
        a[2] * c + k[2] * s + e[2] * d,
    ]
}

impl Motion {
    /// The motion of a wall.
    pub(crate) fn of(w: &Wall) -> Self {
        Self {
            velocity: w.velocity,
            omega: w.omega,
            pivot: w.pivot,
            ramp: w.ramp,
            // cos(θ − Δ) and cos(θ + Δ): cos θ cos Δ ± sin θ sin Δ (exactly
            // 0 in the middle at 90°)
            wetting: if w.contact_angle == 90.0 {
                0.0
            } else {
                foehncraft_core::math::cos(w.contact_angle.to_radians())
                    * foehncraft_core::math::cos(w.contact_hysteresis.to_radians())
            },
            spread: foehncraft_core::math::sin(w.contact_angle.to_radians())
                * foehncraft_core::math::sin(w.contact_hysteresis.to_radians()),
        }
    }

    /// The time in which the full motion goes as far as this one until `t`,
    /// the share of the speed that it has, and the rate of the share.
    fn share(&self, t: f64) -> (f64, f64, f64) {
        let r = self.ramp;
        if t >= r {
            (t - 0.5 * r, 1.0, 0.0)
        } else {
            (0.5 * t * t / r, t / r, 1.0 / r)
        }
    }

    /// Where a point that moves with the wall was at the start.
    pub(crate) fn at_rest(&self, x: [f64; 3], t: f64) -> [f64; 3] {
        if !self.moves() {
            return x;
        }
        let p = self.pivot_at(t);
        let (axis, (s, c)) = self.angle(t);
        let a = turn([0, 1, 2].map(|d| x[d] - p[d]), axis, (-s, c));
        [0, 1, 2].map(|d| self.pivot[d] + a[d])
    }

    pub(crate) fn moves(&self) -> bool {
        self.velocity != [0.0; 3] || self.omega != [0.0; 3]
    }

    /// A point of the wall, given at the start, at a time.
    pub(crate) fn placed(&self, x: [f64; 3], t: f64) -> [f64; 3] {
        if !self.moves() {
            return x;
        }
        let p = self.pivot_at(t);
        let a = self.turned([0, 1, 2].map(|d| x[d] - self.pivot[d]), t);
        [0, 1, 2].map(|d| p[d] + a[d])
    }

    /// A direction that turns with the wall, given at the start, at a time.
    pub(crate) fn turned(&self, n: [f64; 3], t: f64) -> [f64; 3] {
        let (axis, angle) = self.angle(t);
        turn(n, axis, angle)
    }

    /// The pivot at a time.
    pub(crate) fn pivot_at(&self, t: f64) -> [f64; 3] {
        let mut p = self.pivot;
        for d in 0..3 {
            p[d] += self.velocity[d] * self.share(t).0;
        }
        p
    }

    /// The motion and where the wall stands at a time.
    pub(crate) fn pose(&self, t: f64) -> foehncraft_kernels::sph_step::Pose {
        let (axis, (sin, cos)) = self.angle(t);
        let (_, now, rate) = self.share(t);
        foehncraft_kernels::sph_step::Pose {
            velocity: self.velocity.map(|v| now * v),
            omega: self.omega.map(|v| now * v),
            pull: self.velocity.map(|v| rate * v),
            twist: self.omega.map(|v| rate * v),
            pivot: self.pivot,
            at: self.pivot_at(t),
            axis,
            sin,
            cos,
            wetting: self.wetting,
            spread: self.spread,
            moves: u64::from(self.moves()),
        }
    }

    /// Axis, sine and cosine of the turn at a time.
    fn angle(&self, t: f64) -> ([f64; 3], (f64, f64)) {
        let w = norm(self.omega);
        if w == 0.0 {
            return ([0.0, 0.0, 1.0], (0.0, 1.0));
        }
        let a = w * self.share(t).0;
        let (s, c) = (foehncraft_core::math::sin(a), foehncraft_core::math::cos(a));
        (self.omega.map(|v| v / w), (s, c))
    }
}

/// What limits the time step, and how fast things go.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Limits {
    pub(crate) h: f64,
    pub(crate) c0: f64,
    pub(crate) mu: f64,
    pub(crate) rho0: f64,
    pub(crate) courant: f64,
    pub(crate) spacing: f64,
    pub(crate) max_speed: f64,
    pub(crate) max_accel: f64,
    pub(crate) max_drift: f64,
    pub(crate) wall_speed: f64,
    /// The largest time step that the surface tension allows.
    pub(crate) capillary: f64,
    /// The largest one of the conduction of heat.
    pub(crate) conduction: f64,
}

impl Limits {
    /// The largest speed of liquid and walls.
    fn speed(&self) -> f64 {
        self.max_speed.max(self.wall_speed)
    }

    /// The time step of the next step.
    pub(crate) fn time_step(&self) -> f64 {
        let h = self.h;
        let mut dt = self.courant * h / (self.c0 + self.speed());
        dt = dt.min(0.25 * (h / self.max_accel.max(1e-300)).sqrt());
        if self.mu > 0.0 {
            dt = dt.min(0.125 * h * h * self.rho0 / self.mu);
        }
        dt.min(self.capillary).min(self.conduction)
    }

    /// The largest way of a step, with the change of the speed and the
    /// shifting.
    pub(crate) fn way(&self, dt: f64) -> f64 {
        dt * (self.speed() + dt * self.max_accel) + dt * self.max_drift
    }

    /// Factor and largest value of the velocity of the shifting. Sun et al.
    /// (2017): δr = −CFL Ma (2h)² Σ …, here as a velocity, at most 5 % of
    /// the spacing in a step.
    pub(crate) fn shifting(&self) -> (f64, f64) {
        let (h, speed) = (self.h, self.speed());
        let dt = self.courant * h / (self.c0 + speed);
        let gain = self.courant * speed / self.c0 * 4.0 * h * h / dt;
        (gain, 0.05 * self.spacing / dt)
    }

    /// An error when the liquid is faster than sound.
    pub(crate) fn check(&self, step: usize, time: f64) -> Result<(), Error> {
        if self.max_speed.is_finite() && self.max_speed <= self.c0 {
            return Ok(());
        }
        Err(Error::new(
            codes::DIVERGED,
            format!(
                "step {step}, t = {time:.4e} s: a particle is as fast as {:.3e} m/s, the speed of sound of the run is {:.3e} m/s; give a larger `sph.max_speed` or a smaller `time.courant`",
                self.max_speed, self.c0
            ),
        ))
    }
}

/// A run in the precision `R` of its pair sums.
pub struct Solver<R> {
    pub(crate) liquid: Liquid,
    pub(crate) walls: Walls,
    pub(crate) motions: Vec<Motion>,
    pub(crate) pack: Pack<R>,
    pub(crate) ptr: Vec<u32>,
    pub(crate) list: Vec<u32>,
    /// The lists as the tasks write them.
    pub(crate) parts: Vec<ListPart>,
    pub(crate) shift: [[R; 4]; 27],
    pub(crate) params: Params<R>,
    pub(crate) grid: Grid,
    pub(crate) dim: usize,
    pub(crate) mass: f64,
    pub(crate) volume: f64,
    pub(crate) rho0: f64,
    pub(crate) c0: f64,
    pub(crate) kernel: Kernel,
    pub(crate) gravity: [f64; 3],
    /// Reference density of the pressure and g·x where the pressure of its
    /// weight is zero (`sph.reference_density`).
    pub(crate) reference: [f64; 2],
    pub(crate) shifting: bool,
    pub(crate) riemann: bool,
    /// The viscous force from corrected gradients.
    pub(crate) stress: bool,
    /// Positions at the last list, and the step of its time.
    pub(crate) listed: Vec<[f64; 3]>,
    pub(crate) listed_at: f64,
    pub(crate) limits: Limits,
    pub(crate) stale: bool,
    pub(crate) time: f64,
    pub(crate) step: usize,
    pub(crate) lost: usize,
    pub(crate) built: usize,
    pub(crate) seconds: Timings,
    pub(crate) passes: Passes,
    /// The wanted spacing and the numbers of particles of several sizes.
    pub(crate) field: Option<Field>,
    pub(crate) counts: Counts,
    /// Mean density of a container full of liquid.
    pub(crate) level: Option<f64>,
    /// What brings the mean density back to `level` in the next step.
    pub(crate) lift: f64,
    /// Density under the largest tension.
    pub(crate) least: f64,
    /// The fluids of a run with several, else empty.
    pub(crate) kinds: Vec<Kind>,
    /// Surface tension of the liquid of `[fluid]`, and whether any fluid
    /// has one.
    pub(crate) surface_tension: f64,
    pub(crate) films: bool,
    /// With several fluids: whether nothing is beyond the surface at a
    /// particle (of the last density pass, in its order).
    pub(crate) free: Vec<bool>,
    /// The way out from the walls beside each particle (of the last density
    /// pass, in its order; see `DensitySums::escape`).
    pub(crate) escape: Vec<[f64; 3]>,
    /// The implicit viscous step, if the case has one.
    pub(crate) friction: Option<Friction<R>>,
    /// The same step with slip at the walls, in its place.
    pub(crate) slip: Option<Slip>,
    /// The temperature, if the case has one.
    pub(crate) heat: Option<Heat<R>>,
    /// The loads on the walls.
    pub(crate) loads: MeanLoads,
    /// The named parts of the walls.
    pub(crate) named: crate::detail::Named,
    /// Where the shares of the loads are kept; `None`: not wanted.
    pub(crate) detail: Option<crate::detail::Layout>,
    /// What was gathered for the last row of the monitor.
    pub(crate) sampled: crate::detail::Sampled,
    /// What is around the liquid of a coupled run.
    pub(crate) outside: Option<Outside>,
    /// The nozzles, and the mass of the liquid of the start and of their
    /// layers.
    pub(crate) nozzles: Nozzles,
    pub(crate) given: f64,
}

/// The weight per area that every particle of several fluids bears at the
/// start (Pa): what lies above it in its body, in a column one spacing
/// wide along gravity, and half of itself. `rest` and `volume` are the
/// reference density and the volume of a particle.
fn weights(
    x: &[[f64; 3]],
    bodies: &[usize],
    s: &crate::case::Sph,
    rest: impl Fn(usize) -> f64,
    volume: impl Fn(usize) -> f64,
) -> Vec<f64> {
    let g = norm(s.gravity);
    if g == 0.0 {
        return vec![0.0; x.len()];
    }
    let up = s.gravity.map(|v| -v / g);
    // two directions across gravity (in two dimensions one, in the plane)
    let least = (0..s.dimension)
        .min_by(|a, b| up[*a].abs().total_cmp(&up[*b].abs()))
        .unwrap_or(0);
    let mut e = [0.0; 3];
    e[least] = 1.0;
    let along = dot(e, up);
    let a = [0, 1, 2].map(|d| e[d] - along * up[d]);
    let a = a.map(|v| v / norm(a));
    let b = if s.dimension == 2 {
        [0.0; 3]
    } else {
        cross(up, a)
    };
    let cell = |v: f64| (v / s.spacing).floor() as i64;
    let mut order: Vec<usize> = (0..x.len()).collect();
    let key = |i: usize| (bodies[i], cell(dot(x[i], a)), cell(dot(x[i], b)));
    // every column from its top down
    order.sort_by(|&i, &j| {
        key(i)
            .cmp(&key(j))
            .then(dot(x[j], up).total_cmp(&dot(x[i], up)))
            .then(i.cmp(&j))
    });
    let area = s.spacing.powi(s.dimension as i32 - 1);
    let mut out = vec![0.0; x.len()];
    let (mut column, mut above) = (None, 0.0);
    for i in order {
        if column != Some(key(i)) {
            (column, above) = (Some(key(i)), 0.0);
        }
        let own = rest(i) * volume(i) / area;
        out[i] = g * (above + 0.5 * own);
        above += own;
    }
    out
}

/// A fluid lighter than the heaviest of the run by more than this factor is
/// a gas: without a `tension` of its own in the case it bears none.
pub(crate) const GAS: f64 = 10.0;

/// Neighbour lists from one splitting and merging to the next.
pub(crate) const LOOK: usize = 3;

/// Sum over `n` items in fixed chunks, the same for any thread count.
pub(crate) fn total(n: usize, f: impl Fn(usize) -> f64 + Sync) -> f64 {
    let parts: Vec<f64> = (0..n.div_ceil(4096))
        .into_par_iter()
        .map(|k| (k * 4096..((k + 1) * 4096).min(n)).map(&f).sum())
        .collect();
    parts.iter().sum()
}

/// The bodies that the points make: points in the same or in neighbouring
/// cubes of the side `size` belong together. Returns the body of every point,
/// numbered in the order of the points.
fn bodies(x: &[[f64; 3]], size: f64) -> Vec<usize> {
    let cube = |x: &[f64; 3]| x.map(|v| (v / size).floor() as i64);
    let mut of: std::collections::HashMap<[i64; 3], usize> = std::collections::HashMap::new();
    for x in x {
        of.insert(cube(x), usize::MAX);
    }
    let mut found = 0;
    let mut open = Vec::new();
    x.iter()
        .map(|x| {
            let c = cube(x);
            if of[&c] == usize::MAX {
                of.insert(c, found);
                open.push(c);
                while let Some(c) = open.pop() {
                    for k in 0..27 {
                        let n = [c[0] + k % 3 - 1, c[1] + k / 3 % 3 - 1, c[2] + k / 9 - 1];
                        if let Some(b) = of.get_mut(&n).filter(|b| **b == usize::MAX) {
                            *b = found;
                            open.push(n);
                        }
                    }
                }
                found += 1;
            }
            of[&c]
        })
        .collect()
}

/// Largest of `n` values, at least 0; NaN when one is NaN.
fn largest(n: usize, f: impl Fn(usize) -> f64 + Sync + Send) -> f64 {
    let worst = |a: f64, b: f64| {
        if a.is_nan() || b.is_nan() {
            f64::NAN
        } else {
            a.max(b)
        }
    };
    (0..n)
        .into_par_iter()
        .with_min_len(GRAIN)
        .map(f)
        .reduce(|| 0.0, worst)
}

/// The lists of one task, their ends, and how much of the first is used.
type ListPart = (Vec<u32>, Vec<u32>, usize);

/// Appends the particles `run` of a neighbour cell that lie within the reach
/// of a particle at offset `xi`: written in any case, kept (n moves on) only
/// within the reach, so that there is no branch to guess.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn near<R: PairReal>(
    xi: [R; 4],
    shift: [R; 4],
    x: &[[R; 4]],
    run: std::ops::Range<usize>,
    reach2: R,
    code: u32,
    list: &mut Vec<u32>,
    n: &mut usize,
) {
    if list.len() < *n + run.len() {
        list.resize(2 * (*n + run.len()), 0);
    }
    let at = [xi[0] - shift[0], xi[1] - shift[1], xi[2] - shift[2]];
    let out = &mut list[*n..*n + run.len()];
    let first = run.start as u32;
    let mut m = 0;
    let mut r2 = [R::ZERO; sph::LANES];
    for (k, chunk) in x[run].chunks(sph::LANES).enumerate() {
        for (r, q) in r2.iter_mut().zip(chunk) {
            let d = [at[0] - q[0], at[1] - q[1], at[2] - q[2]];
            *r = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        }
        for (j, r) in r2[..chunk.len()].iter().enumerate() {
            out[m] = sph::pack(first + (k * sph::LANES + j) as u32, code);
            m += usize::from(*r < reach2);
        }
    }
    *n += m;
}

/// How near two particles of a list are, of several sizes: the bins and the
/// particles in them.
struct Near<'a, R> {
    grid: &'a Grid,
    start: &'a [u32],
    x: &'a [[R; 4]],
    h: &'a [R],
    /// Largest smoothing length of every bin.
    most: &'a [f64],
    skin: R,
    /// Largest smoothing length of all particles, liquid and walls.
    widest: R,
}

impl<R: PairReal> Near<'_, R> {
    /// Appends the particles of `cell` whose kernel, with that of a particle
    /// of smoothing length `hi` at the offset `at` from the centre of this
    /// cell, and the skin reach it.
    fn add(&self, cell: usize, code: u32, at: [R; 3], hi: R, list: &mut Vec<u32>, n: &mut usize) {
        let (g, r) = (self.grid, R::from_f64);
        let (k, first) = (g.div, cell * g.per());
        if self.start[first] == self.start[first + g.per()] {
            return;
        }
        let size = r(g.size / k as f64);
        let far = hi + self.skin;
        // how far the particle lies outside of the bins in every direction:
        // a bin farther off in one of them than the largest particle reaches
        // holds no neighbour, and most bins of a cell are such
        let flat = g.cut != 3;
        let off = foehncraft_kernels::sph_step::bin_offsets(at, size, k, flat);
        let all = far + self.widest;
        for cz in 0..if flat { 1 } else { k } {
            if off[2][cz] >= all {
                continue;
            }
            for cy in 0..k {
                if off[1][cy] >= all {
                    continue;
                }
                for cx in 0..k {
                    let e = [off[0][cx], off[1][cy], off[2][cz]];
                    if e[0] >= all {
                        continue;
                    }
                    let b = first + cx + k * (cy + k * cz);
                    let run = self.start[b] as usize..self.start[b + 1] as usize;
                    if run.is_empty() {
                        continue;
                    }
                    let to = far + r(self.most[b]);
                    if e[0] * e[0] + e[1] * e[1] + e[2] * e[2] >= to * to {
                        continue;
                    }
                    if list.len() < *n + run.len() {
                        list.resize(2 * (*n + run.len()), 0);
                    }
                    for j in run {
                        let q = self.x[j];
                        let d = [at[0] - q[0], at[1] - q[1], at[2] - q[2]];
                        let to = far + self.h[j];
                        list[*n] = sph::pack(j as u32, code);
                        *n += usize::from(d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < to * to);
                    }
                }
            }
        }
    }
}

impl<R: PairReal> Solver<R> {
    /// The solver at the start of a case, or where `from` stopped.
    pub fn new(c: &Case, start: Start, from: Option<Checkpoint>) -> Result<Self, Error> {
        let s = &c.sph;
        let kernel = start.kernel;
        let n = start.x.len();
        let motions: Vec<Motion> = c.wall.iter().map(Motion::of).collect();
        let wall_speed = start
            .walls
            .iter()
            .map(|w| {
                let m = &motions[w.wall as usize];
                let r = [0, 1, 2].map(|d| w.x[d] - m.pivot[d]);
                norm(m.velocity) + norm(cross(m.omega, r))
            })
            .fold(0.0, f64::max);
        // the head of the liquid along gravity
        let g = norm(s.gravity);
        let head = |x: &[f64; 3]| -dot(s.gravity, *x);
        let top = start.x.iter().map(head).fold(f64::NEG_INFINITY, f64::max);
        let bottom = start.x.iter().map(head).fold(f64::INFINITY, f64::min);
        let fill_speed = start.v.iter().map(|v| norm(*v)).fold(0.0, f64::max);
        let materials = c.materials();
        // the speed with which a drop of the size of a particle pulls itself
        // round: its pressure γ/Δx is then a hundredth of ρ c₀²
        let pull = (materials.iter())
            .map(|m| (m.surface_tension / (m.density * s.spacing)).sqrt())
            .fold(0.0, f64::max);
        let nozzles = Nozzles::new(c)?;
        let expected = s.max_speed.unwrap_or_else(|| {
            let fall = 2.0 * (top - bottom).max(0.0).sqrt();
            // liquid from a nozzle falls onto the lowest wall, or out of the
            // domain
            let low = start.walls.iter().map(|w| head(&w.x));
            let low = low.fold(f64::INFINITY, f64::min);
            let (lo, hi) = start.domain;
            let edge = [0, 1, 2].map(|d| if s.gravity[d] < 0.0 { lo[d] } else { hi[d] });
            let low = if low.is_finite() { low } else { head(&edge) };
            let falls = nozzles.speed(s.gravity, low);
            fall.max(wall_speed).max(fill_speed).max(pull).max(falls)
        });
        if !(expected.is_finite() && expected > 0.0) {
            return Err(Error::new(
                codes::CASE,
                "nothing moves at the start: give `sph.max_speed`, the largest speed you expect",
            ));
        }
        let c0 = 10.0 * expected;
        let rho0 = c.fluid.density;
        let dim = s.dimension as f64;
        let several = start.field.is_some();
        // hydrostatic pressure below the highest particle of every body of
        // liquid, half a spacing under its surface
        let above = c.fluid.pressure / rho0;
        let bodies = bodies(&start.x, 1.5 * s.spacing);
        let mut tops: Vec<(f64, usize)> = Vec::new();
        for (i, (x, b)) in start.x.iter().zip(&bodies).enumerate() {
            if tops.len() <= *b {
                tops.resize(b + 1, (f64::NEG_INFINITY, 0));
            }
            if head(x) > tops[*b].0 {
                tops[*b] = (head(x), i);
            }
        }
        let several_fluids = !start.fluid.is_empty();
        let kinds: Vec<Kind> = if several_fluids {
            // A gas bears no tension unless the case gives it one: the
            // pressures of the heaviest fluid at `max_speed`, a hundredth
            // of ρ c₀², change the density of a fluid a tenth as heavy by a
            // tenth, and that of air by more than its own. A tension of
            // that size on a particle of so little mass hurls it into the
            // next wall. Stretched, a gas leaves a gap, as a liquid does at
            // its free surface. (No fluid is stretched to more than twice
            // its volume: its density would pass zero at the tension ρ₀ c₀².)
            let heaviest = materials.iter().map(|m| m.density).fold(0.0, f64::max);
            let of = |m: &crate::case::Material| {
                let gas = GAS * m.density < heaviest;
                let tension = (m.tension).unwrap_or(if gas { 0.0 } else { f64::INFINITY });
                Kind {
                    rho0: m.density,
                    viscosity: m.viscosity,
                    least: (m.density - tension / (c0 * c0)).max(0.5 * m.density),
                    surface: m.surface_tension,
                }
            };
            materials.iter().map(of).collect()
        } else {
            Vec::new()
        };
        // over a reference density the pressure leaves out the weight of
        // that density, which is zero half a spacing above the highest
        // particle; every fluid weighs its density less that
        let reference = s.reference_density;
        let heft = 1.0 - reference / rho0;
        let datum = -(top + 0.5 * g * s.spacing);
        let rho: Vec<f64> = if several_fluids {
            let rest = |i: usize| kinds[start.fluid[i] as usize].rho0;
            let volume = |i: usize| start.volumes.get(i).copied().unwrap_or(start.volume);
            let weight = weights(&start.x, &bodies, s, |i| rest(i) - reference, volume);
            (0..n)
                .map(|i| rest(i) + (c.fluid.pressure + weight[i]) / (c0 * c0))
                .collect()
        } else {
            (start.x.iter().zip(&bodies))
                .map(|(x, b)| {
                    let (top, highest) = tops[*b];
                    let first = start.volumes.get(highest);
                    let first = first.map_or(s.spacing, |v| v.powf(1.0 / dim));
                    if reference > 0.0 {
                        let weight = heft * (top - head(x) + 0.5 * g * first);
                        rho0 * (1.0 + (above + weight) / (c0 * c0))
                    } else {
                        rho0 * (1.0 + (above + top - head(x) + 0.5 * g * first) / (c0 * c0))
                    }
                })
                .collect()
        };
        // the fluid that sets the viscous limit of the time step
        let thick = materials
            .iter()
            .max_by(|a, b| (a.viscosity / a.density).total_cmp(&(b.viscosity / b.density)))
            .map_or((c.fluid.viscosity, rho0), |m| (m.viscosity, m.density));
        // an implicit viscous step has no such limit
        let friction = Friction::of(c);
        let slip = Slip::of(c, &start)?;
        // (with slip the pair sums of the forces have no friction)
        let viscosity = if slip.is_some() {
            0.0
        } else {
            materials[0].viscosity
        };
        let thick = match (friction.is_some() || slip.is_some(), several_fluids) {
            (true, _) => (0.0, rho0),
            (_, true) => thick,
            _ => (viscosity, rho0),
        };
        let fine = start.field.as_ref().map_or(s.spacing, |f| f.fine);
        let fine_h = if several {
            s.smoothing() * fine
        } else {
            kernel.h
        };
        let r = R::from_f64;
        let f1 = (1.0 - 0.5 * s.spacing / kernel.h).max(0.0);
        let params = Params {
            inv_support: r(0.5 / kernel.h),
            support2: r(4.0 * kernel.h * kernel.h),
            grad: r(kernel.grad()),
            rho0: r(rho0),
            c0: r(c0),
            shear: r(2.0 * (dim + 2.0) * viscosity),
            g: s.gravity.map(r),
            limiter: r(s.limiter),
            delta: r(2.0 * s.delta * kernel.h),
            alpha: r(s.alpha * kernel.h),
            half_spacing: r(0.5 * s.spacing),
            surface: r(0.75 * dim),
            inv_w_spacing: r(1.0 / (f1.powi(4) * (5.0 - 4.0 * f1))),
            no_slip: u32::from(s.walls != WallSpec::Slip && slip.is_none()),
            rules: s.rules.bits(),
            viscosity2: r(2.0 * viscosity),
            flat: r(if s.dimension == 2 { 1.0 } else { 0.0 }),
            wall_law: r(if s.walls == WallSpec::WallFunction {
                rho0 / viscosity
            } else {
                0.0
            }),
            eddy: r(match s.turbulence {
                TurbulenceSpec::None => 0.0,
                TurbulenceSpec::Sigma => {
                    (sgs::default_constant(sgs::SIGMA) * s.spacing).powi(2) * rho0 / viscosity
                }
            }),
            grad_unit: r(kernel.grad() * (2.0 * kernel.h).powi(s.dimension as i32 + 2)),
            reference: r(reference),
            heft: r(heft),
            datum: r(datum),
        };
        let size = 2.0 * kernel.h + SKIN * fine_h;
        // the walls reach one kernel out of the domain; liquid that enters
        // them stays in the grid until it is out of this box
        let (mut lo, mut hi) = start.domain;
        for w in &start.walls {
            for d in 0..3 {
                lo[d] = lo[d].min(w.x[d]);
                hi[d] = hi[d].max(w.x[d]);
            }
        }
        let grid = Grid::new(
            lo.map(|v| v - 0.01 * size),
            hi.map(|v| v + 0.01 * size),
            size,
        )
        .ok_or_else(|| {
            Error::new(
                codes::FILL,
                "the domain has too many search cells: give a smaller `sph.domain`",
            )
        })?;
        let grid = if several {
            grid.cut((2.0 + SKIN) * fine_h, s.dimension)
        } else {
            grid
        };
        let mut shift = [[R::ZERO; 4]; 27];
        for (k, v) in shift.iter_mut().enumerate() {
            for (d, o) in [k % 3, (k / 3) % 3, k / 9].into_iter().enumerate() {
                v[d] = r((o as f64 - 1.0) * size);
            }
        }
        let level = if several_fluids {
            let over = |i: usize| rho[i] - kinds[start.fluid[i] as usize].rho0;
            (0..n).map(over).sum::<f64>() / n as f64
        } else {
            rho.iter().sum::<f64>() / n as f64
        };
        // with several fluids a particle has the volume of its place at the
        // start, whatever the pressure there
        let m: Vec<f64> = if several_fluids {
            let volume = |i: usize| start.volumes.get(i).copied().unwrap_or(start.volume);
            (0..n).map(|i| rho[i] * volume(i)).collect()
        } else {
            start.volumes.iter().map(|v| rho0 * v).collect()
        };
        let mut out = Self {
            liquid: Liquid {
                rate: vec![0.0; n],
                drift: vec![[0.0; 3]; n],
                surface: vec![false; n],
                alone: vec![false; n],
                id: (0..n as u32).collect(),
                centre: vec![[0.0; 3]; n],
                cell: vec![0; n],
                start: Vec::new(),
                h: match &start.field {
                    Some(f) => start
                        .x
                        .iter()
                        .map(|x| s.smoothing() * f.at(*x, &motions, 0.0))
                        .collect(),
                    None => Vec::new(),
                },
                x: start.x,
                m,
                rho,
                v: start.v,
                kind: start.fluid,
                nozzle: if nozzles.is_empty() {
                    Vec::new()
                } else {
                    vec![0; n]
                },
                several: several_fluids,
                t: start.temperature,
                warm: c.energy.is_some(),
            },
            walls: Walls {
                x0: start.walls.iter().map(|w| w.x).collect(),
                n0: start.walls.iter().map(|w| w.n).collect(),
                depth: start.walls.iter().map(|w| w.depth).collect(),
                wall: start.walls.iter().map(|w| w.wall).collect(),
                x: start.walls.iter().map(|w| w.x).collect(),
                centre: vec![[0.0; 3]; start.walls.len()],
                volume: if several {
                    let of = |w: &fill::WallParticle| w.spacing.powi(s.dimension as i32);
                    start.walls.iter().map(of).collect()
                } else {
                    Vec::new()
                },
                h: match &start.field {
                    Some(f) => start
                        .walls
                        .iter()
                        .map(|w| s.smoothing() * f.at(w.x, &motions, 0.0))
                        .collect(),
                    None => Vec::new(),
                },
                ..Default::default()
            },
            motions,
            pack: Pack::default(),
            ptr: Vec::new(),
            list: Vec::new(),
            parts: Vec::new(),
            shift,
            params,
            grid,
            dim: s.dimension,
            mass: rho0 * start.volume,
            volume: start.volume,
            rho0,
            c0,
            kernel,
            gravity: s.gravity,
            reference: [reference, datum],
            shifting: s.shifting,
            riemann: s.stabilisation == StabilisationSpec::Riemann,
            stress: slip.is_none()
                && c.viscous() != ViscousSpec::Pairs
                && materials.iter().any(|m| m.viscosity > 0.0),
            listed: Vec::new(),
            listed_at: 0.0,
            limits: Limits {
                h: fine_h,
                c0,
                mu: thick.0,
                rho0: thick.1,
                courant: c.time.courant,
                spacing: fine,
                max_speed: fill_speed,
                max_accel: g,
                max_drift: 0.0,
                wall_speed,
                // waves of the length of the kernel pass a particle in more
                // than four steps (Brackbill, Kothe & Zemach 1992, J.
                // Comput. Phys. 100; the factor of Morris 2000, Int. J.
                // Numer. Methods Fluids 33)
                capillary: (materials.iter())
                    .filter(|m| m.surface_tension > 0.0)
                    .map(|m| {
                        0.25 * (m.density * fine_h.powi(3)
                            / (2.0 * std::f64::consts::PI * m.surface_tension))
                            .sqrt()
                    })
                    .fold(f64::INFINITY, f64::min),
                conduction: crate::heat::time_step(c, fine_h),
            },
            stale: true,
            time: 0.0,
            step: 0,
            lost: 0,
            built: 0,
            seconds: Timings::default(),
            passes: Passes::default(),
            field: start.field,
            counts: Counts {
                next: n as u32,
                ..Counts::default()
            },
            level: (c.fluid.pressure > 0.0).then_some(level),
            lift: 0.0,
            least: c.fluid.tension.map_or(0.0, |t| rho0 - t / (c0 * c0)),
            kinds,
            surface_tension: c.fluid.surface_tension,
            films: materials.iter().any(|m| m.surface_tension > 0.0),
            free: Vec::new(),
            escape: Vec::new(),
            loads: MeanLoads::default(),
            named: crate::detail::Named::new(c)?,
            detail: crate::detail::Layout::new(c),
            sampled: crate::detail::Sampled::default(),
            outside: None,
            nozzles,
            friction,
            slip,
            heat: Heat::of(c),
            given: 0.0,
        };
        out.named.mark(&out.walls.x0, &mut out.walls.wall);
        out.given = (0..n).map(|i| out.liquid.mass(i, out.mass)).sum();
        let speed = out.nozzles.plug_speed();
        out.limits.max_speed = out.limits.max_speed.max(speed);
        out.rebuild()?;
        out.offsets();
        out.velocities();
        out.density_pass();
        if reference > 0.0 {
            // at a free surface the pressure of the reference weight would
            // be missing
            let free = if out.kinds.is_empty() {
                &out.liquid.surface
            } else {
                &out.free
            };
            let n = free.iter().filter(|f| **f).count();
            if n > 0 {
                return Err(Error::new(
                    codes::CASE,
                    format!(
                        "`sph.reference_density` is for a container full of fluids: {n} particles lie at a free surface at the start"
                    ),
                ));
            }
        }
        if let Some(k) = from {
            out.resume(k)?;
        }
        Ok(out)
    }

    /// Goes to the state of a restart file: first back to its last lists,
    /// which are built again, then on to its time.
    fn resume(&mut self, k: Checkpoint) -> Result<(), Error> {
        let h = &k.head;
        for (what, a, b) in [
            ("dimension", h.dimension as f64, self.dim as f64),
            ("spacing", h.spacing, self.limits.spacing),
            ("smoothing length", h.smoothing_length, self.limits.h),
            ("density", h.density, self.rho0),
            ("reference density", h.reference, self.reference[0]),
            ("speed of sound", h.sound_speed, self.c0),
            (
                "number of sizes",
                f64::from(u8::from(h.sizes.is_some())),
                f64::from(u8::from(self.field.is_some())),
            ),
            ("number of fluids", h.fluids as f64, self.kinds.len() as f64),
            (
                "number of temperatures",
                f64::from(u8::from(h.heats.is_some())),
                f64::from(u8::from(self.heat.is_some())),
            ),
            (
                "number of walls",
                h.walls.len() as f64,
                self.motions.len() as f64,
            ),
            (
                "number of wall particles",
                h.wall_particles as f64,
                self.walls.x0.len() as f64,
            ),
        ] {
            if a.to_bits() != b.to_bits() {
                return Err(Error::new(
                    codes::RESTART,
                    format!("the restart file has the {what} {a}, the case {b}"),
                ));
            }
        }
        let n = k.x.len();
        if n == 0 {
            return Err(Error::new(
                codes::RESTART,
                "the restart file has no particles, or a wall particle without a wall",
            ));
        }
        crate::detail::check_walls(&k.wall, self.motions.len())?;
        self.nozzles.resume(&h.nozzles, h.listed_at)?;
        let is = |bit: u32| k.flags.iter().map(|f| f & bit != 0).collect();
        let nozzle: Vec<u8> = if self.nozzles.is_empty() {
            Vec::new()
        } else {
            k.flags.iter().map(|f| nozzle_of(*f) as u8).collect()
        };
        let kind: Vec<u8> = if self.kinds.is_empty() {
            Vec::new()
        } else {
            k.flags.iter().map(|f| (f >> KIND_SHIFT) as u8).collect()
        };
        if kind.iter().any(|k| usize::from(*k) >= self.kinds.len()) {
            return Err(Error::new(
                codes::RESTART,
                "the restart file has a particle of a fluid that the case does not have",
            ));
        }
        self.liquid = Liquid {
            x: k.listed,
            v: k.v,
            drift: k.drift,
            rate: k.rate,
            surface: is(SURFACE),
            alone: is(ALONE),
            id: k.id,
            centre: Vec::new(),
            cell: Vec::new(),
            start: Vec::new(),
            rho: k.rho,
            m: k.m,
            h: k.h,
            kind,
            nozzle,
            several: self.liquid.several,
            t: k.t,
            warm: self.liquid.warm,
        };
        self.walls = Walls {
            x: k.wall_x.clone(),
            centre: vec![[0.0; 3]; k.wall_x.len()],
            x0: k.wall_x,
            n0: k.wall_n,
            depth: k.wall_depth,
            wall: k.wall,
            volume: k.wall_volume,
            h: k.wall_h,
            ..Default::default()
        };
        // (the parts of the case, not those of the run before)
        self.named.mark(&self.walls.x0, &mut self.walls.wall);
        self.time = h.listed_at;
        self.stale = true;
        // (not a look at the sizes: the file has them after it)
        self.counts.lists = 0;
        self.rebuild()?;
        if let Some(s) = h.sizes {
            self.counts = s.into();
        }
        if !self.nozzles.is_empty() {
            (self.counts.next, self.given) = (h.next, h.given);
        }
        if self.liquid.x.len() != n {
            return Err(Error::new(
                codes::RESTART,
                "particles of the restart file lie outside of the domain of the case",
            ));
        }
        self.liquid.x = k.x;
        self.time = h.time;
        self.step = h.step;
        self.lost = h.lost;
        self.loads = h.loads.clone();
        if let (Some(q), Some(h)) = (&mut self.heat, &h.heats) {
            q.heats = h.clone();
        }
        self.level = h.level;
        self.level_out();
        self.built = h.lists;
        [
            self.limits.max_speed,
            self.limits.max_accel,
            self.limits.max_drift,
        ] = h.largest;
        if self.motions.iter().any(Motion::moves) {
            self.place_walls();
        }
        self.offsets();
        self.velocities();
        Ok(())
    }

    /// The offsets of the last lists from the cell centres.
    pub(crate) fn listed_offsets(&self) -> Vec<[R; 4]> {
        let c = &self.liquid.centre;
        (0..c.len())
            .map(|i| {
                let d = |m: usize| R::from_f64(self.listed[i][m] - c[i][m]);
                [d(0), d(1), d(2), R::ZERO]
            })
            .collect()
    }

    /// The numbers of a restart file.
    fn head(&self) -> Head {
        let l = &self.limits;
        Head {
            step: self.step,
            time: self.time,
            listed_at: self.listed_at,
            lost: self.lost,
            lists: self.built,
            largest: [l.max_speed, l.max_accel, l.max_drift],
            sound_speed: self.c0,
            density: self.rho0,
            dimension: self.dim,
            spacing: l.spacing,
            smoothing_length: l.h,
            walls: vec![String::new(); self.motions.len()],
            particles: self.liquid.x.len(),
            wall_particles: self.walls.x0.len(),
            sizes: self.field.as_ref().map(|_| self.counts.into()),
            fluids: self.kinds.len(),
            loads: self.loads.clone(),
            level: self.level,
            reference: self.reference[0],
            nozzles: self.nozzles.state(self.listed_at),
            heats: self.heat.as_ref().map(|q| q.heats.clone()),
            next: if self.nozzles.is_empty() {
                0
            } else {
                self.counts.next
            },
            given: if self.nozzles.is_empty() {
                0.0
            } else {
                self.given
            },
        }
    }

    /// Lets the missing layers of the nozzles join.
    fn join(&mut self) {
        if self.nozzles.is_empty() {
            return;
        }
        let fresh = self.nozzles.fresh(self.time);
        self.given += fresh.iter().map(|p| p.mass).sum::<f64>();
        self.liquid.join(&fresh, &mut self.counts.next);
    }

    /// At the start of a step: sets the particles past the openings free and
    /// gives those in the nozzles the velocity of their plug. As
    /// [`foehncraft_kernels::sph_step::Lead`].
    fn lead_plugs(&mut self, leads: &Leads) {
        let l = &mut self.liquid;
        l.v.par_iter_mut()
            .zip(&mut l.drift)
            .zip(&mut l.nozzle)
            .zip(&l.x)
            .with_min_len(GRAIN)
            .for_each(|(((v, drift), nozzle), x)| {
                let k = usize::from(*nozzle);
                if k == 0 {
                } else if leads.passed(k, *x) {
                    *nozzle = 0;
                } else {
                    *v = leads.velocity[k - 1];
                    *drift = [0.0; 3];
                }
            });
    }

    /// What came out of the nozzles and what left the domain.
    fn poured(&self) -> Option<Poured> {
        if self.nozzles.is_empty() {
            return None;
        }
        let here = total(self.liquid.x.len(), |i| self.liquid.mass(i, self.mass));
        Some(self.nozzles.poured(self.time).with_left(
            self.given - here,
            self.lost,
            self.mass,
            self.liquid.several,
        ))
    }

    /// Splits and merges the particles; returns whether there are others.
    fn adapt(&mut self) -> Result<bool, Error> {
        let Some(field) = self.field.take() else {
            return Ok(false);
        };
        let poses: Vec<_> = self.motions.iter().map(|m| m.pose(self.time)).collect();
        let (grid, walls) = (&self.grid, &self.walls);
        let smoothing = self.kernel.h / field.coarse;
        let r = self.liquid.adapt(
            &field,
            &self.motions,
            self.time,
            (smoothing, self.rho0, self.dim),
            &mut self.counts,
            |x, reach| walls.beside(grid, &poses, x, reach),
        );
        self.field = Some(field);
        r
    }

    /// Sorts the particles into their cells, splits and merges them when it
    /// is time for it, and builds the lists.
    pub(crate) fn rebuild(&mut self) -> Result<(), Error> {
        let t0 = Instant::now();
        self.join();
        self.sort();
        self.counts.lists += 1;
        let mut sizes = 0.0;
        if self.field.is_some() && self.counts.lists >= LOOK {
            let t = Instant::now();
            self.counts.lists = 0;
            if self.adapt()? {
                self.sort();
            }
            sizes = t.elapsed().as_secs_f64();
        }
        self.lists();
        let all = t0.elapsed().as_secs_f64();
        self.seconds.lists += all;
        self.passes.sizes += sizes;
        self.passes.build += all - sizes;
        Ok(())
    }

    /// Sorts the particles into their cells.
    pub(crate) fn sort(&mut self) {
        if self.stale {
            self.place_walls();
        }
        let grid = &self.grid;
        self.lost += self.liquid.sort(grid);

        // the walls: sorted again only when they move
        let w = &mut self.walls;
        if self.stale {
            let cells: Vec<u32> =
                w.x.par_iter()
                    .map(|x| {
                        if grid.div > 1
                            && let Some(b) = grid.bin(*x)
                        {
                            return b as u32;
                        }
                        // a wall that moves out of the box stays in its edge cell
                        let mut c = [0; 3];
                        for d in 0..3 {
                            let q = (x[d] - grid.origin[d]) / grid.size;
                            c[d] = (q.max(0.0) as usize).min(grid.dims[d] - 1);
                        }
                        (grid.index(c) * grid.per()) as u32
                    })
                    .collect();
            let (start, order) = grid.sort(&cells);
            let from: Vec<usize> = order.iter().map(|&k| k as usize).collect();
            take(&mut w.x0, &from);
            take(&mut w.n0, &from);
            take(&mut w.depth, &from);
            take(&mut w.wall, &from);
            take(&mut w.x, &from);
            if !w.h.is_empty() {
                take(&mut w.volume, &from);
                take(&mut w.h, &from);
            }
            w.start = start;
            w.centre = from
                .par_iter()
                .map(|&i| grid.centre(grid.coordinates(cells[i] as usize / grid.per())))
                .collect();
            self.stale = false;
        }
    }

    /// The offsets of the sorted particles and their lists.
    fn lists(&mut self) {
        let of = |h: &[f64]| h.iter().map(|h| R::from_f64(*h)).collect::<Vec<R>>();
        self.pack.h = of(&self.liquid.h);
        self.pack.wh = of(&self.walls.h);
        let kinds = &self.kinds;
        let fluid = |k: &u8| {
            let k = &kinds[usize::from(*k)];
            [R::from_f64(k.rho0), R::from_f64(k.viscosity)]
        };
        self.pack.fluid = self.liquid.kind.iter().map(fluid).collect();
        // the offsets from the cell centres, as the pair sums read them
        self.listed.clone_from(&self.liquid.x);
        self.listed_at = self.time;
        self.offsets();
        self.place_walls();

        // the lists, in tasks of consecutive particles
        let grid = &self.grid;
        let (l, w) = (&self.liquid, &self.walls);
        let start = &l.start;
        let (px, pw, shift) = (&self.pack.x, &self.pack.wx, &self.shift);
        let reach2 = R::from_f64(grid.size * grid.size);
        let several = !l.h.is_empty();
        let most = |start: &[u32], h: &[f64]| {
            if several && !start.is_empty() {
                largest_of_bins(start, |k| h[k])
            } else {
                Vec::new()
            }
        };
        let (most, wall_most) = (most(start, &l.h), most(&w.start, &w.h));
        let skin = R::from_f64(SKIN * self.limits.h);
        let widest = (most.par_iter().chain(&wall_most).copied()).reduce(|| 0.0, f64::max);
        let near_liquid = Near {
            grid,
            start,
            x: px,
            h: &self.pack.h,
            most: &most,
            skin,
            widest: R::from_f64(widest),
        };
        let near_wall = Near {
            start: &w.start,
            x: pw,
            h: &self.pack.wh,
            most: &wall_most,
            ..near_liquid
        };
        // the tasks keep their buffers from one rebuild to the next
        let half = R::from_f64(0.5 * grid.size);
        let out = |x: R| {
            let d = x.abs() - half;
            if d > R::ZERO { d } else { R::ZERO }
        };
        // whether a neighbour cell comes within the reach of the offset x
        let far = |x: [R; 4], s: [R; 4]| {
            let d = [out(x[0] - s[0]), out(x[1] - s[1]), out(x[2] - s[2])];
            d[0] * d[0] + d[1] * d[1] + d[2] * d[2] >= reach2
        };
        self.parts
            .resize_with(l.x.len().div_ceil(GRAIN), Default::default);
        self.parts
            .par_iter_mut()
            .enumerate()
            .for_each(|(k, (list, ends, used))| {
                let range = k * GRAIN..((k + 1) * GRAIN).min(l.x.len());
                let mut n = 0;
                ends.clear();
                for i in range {
                    let c = grid.coordinates(l.cell[i] as usize / grid.per());
                    let offset = |code: u32| {
                        let (x, s) = (px[i], shift[code as usize]);
                        [x[0] - s[0], x[1] - s[1], x[2] - s[2]]
                    };
                    for (cell, code) in grid.around(c) {
                        if several {
                            let h = near_liquid.h[i];
                            near_liquid.add(cell, code, offset(code), h, list, &mut n);
                            continue;
                        }
                        if start[cell] == start[cell + 1] || far(px[i], shift[code as usize]) {
                            continue;
                        }
                        let run = start[cell] as usize..start[cell + 1] as usize;
                        near(
                            px[i],
                            shift[code as usize],
                            px,
                            run,
                            reach2,
                            code,
                            list,
                            &mut n,
                        );
                    }
                    // the particle itself is in its own cell
                    let from = if ends.is_empty() {
                        0
                    } else {
                        ends[ends.len() - 1] as usize
                    };
                    if let Some(me) = list[from..n].iter().position(|&e| sph::unpack(e).0 == i) {
                        list.copy_within(from + me + 1..n, from + me);
                        n -= 1;
                    }
                    ends.push(n as u32);
                    for (cell, code) in grid.around(c) {
                        if several {
                            if !w.start.is_empty() {
                                let h = near_liquid.h[i];
                                near_wall.add(cell, code, offset(code), h, list, &mut n);
                            }
                            continue;
                        }
                        if w.start[cell] == w.start[cell + 1] || far(px[i], shift[code as usize]) {
                            continue;
                        }
                        let run = w.start[cell] as usize..w.start[cell + 1] as usize;
                        near(
                            px[i],
                            shift[code as usize],
                            pw,
                            run,
                            reach2,
                            code,
                            list,
                            &mut n,
                        );
                    }
                    ends.push(n as u32);
                }
                *used = n;
            });
        self.ptr.clear();
        self.ptr.push(0);
        let mut base = 0;
        for (_, ends, used) in &self.parts {
            self.ptr.extend(ends.iter().map(|e| base + e));
            base += *used as u32;
        }
        self.list.resize(base as usize, 0);
        let mut rest = self.list.as_mut_slice();
        let mut slots = Vec::with_capacity(self.parts.len());
        for (_, _, used) in &self.parts {
            let (a, b) = rest.split_at_mut(*used);
            slots.push(a);
            rest = b;
        }
        slots
            .into_par_iter()
            .zip(&self.parts)
            .for_each(|(a, (list, _, used))| a.copy_from_slice(&list[..*used]));
        self.built += 1;
    }

    /// Puts the walls where they stand at the time.
    fn place_walls(&mut self) {
        let t = self.time;
        let r = R::from_f64;
        let state: Vec<_> = self
            .motions
            .iter()
            .map(|m| (m.pose(t), m.angle(t), m.pivot_at(t)))
            .collect();
        let w = &mut self.walls;
        let volume = self.volume;
        w.x.par_iter_mut()
            .zip(&w.x0)
            .zip(&w.wall)
            .for_each(|((x, x0), k)| {
                let (m, (axis, angle), p) = &state[crate::detail::wall_of(*k)];
                if m.moves != 0 {
                    let a = turn([0, 1, 2].map(|d| x0[d] - m.pivot[d]), *axis, *angle);
                    *x = [0, 1, 2].map(|d| p[d] + a[d]);
                }
            });
        let n = w.x.len();
        let arm = |i: usize| {
            let (m, _, p) = &state[crate::detail::wall_of(w.wall[i])];
            (m, [0, 1, 2].map(|d| w.x[i][d] - p[d]))
        };
        (0..n)
            .into_par_iter()
            .map(|i| {
                let (x, c) = (w.x[i], w.centre[i]);
                let v = w.volume.get(i).copied().unwrap_or(volume);
                [r(x[0] - c[0]), r(x[1] - c[1]), r(x[2] - c[2]), r(v)]
            })
            .collect_into_vec(&mut self.pack.wx);
        (0..n)
            .into_par_iter()
            .map(|i| {
                let (m, a) = arm(i);
                let u = cross(m.omega, a);
                [
                    r(m.velocity[0] + u[0]),
                    r(m.velocity[1] + u[1]),
                    r(m.velocity[2] + u[2]),
                    r(m.wetting),
                ]
            })
            .collect_into_vec(&mut self.pack.wv);
        (0..n)
            .into_par_iter()
            .map(|i| {
                let (_, (axis, angle), _) = &state[crate::detail::wall_of(w.wall[i])];
                let v = turn(w.n0[i], *axis, *angle);
                [r(v[0]), r(v[1]), r(v[2]), r(w.depth[i])]
            })
            .collect_into_vec(&mut self.pack.wn);
        (0..n)
            .into_par_iter()
            .map(|i| {
                let (m, a) = arm(i);
                let (c1, c2) = (cross(m.omega, cross(m.omega, a)), cross(m.twist, a));
                let u = |d: usize| r(m.pull[d] + c1[d] + c2[d]);
                [u(0), u(1), u(2), r(m.spread)]
            })
            .collect_into_vec(&mut self.pack.wa);
        if self.stress {
            (0..n)
                .into_par_iter()
                .map(|i| {
                    let u = state[crate::detail::wall_of(w.wall[i])].0.omega;
                    [r(u[0]), r(u[1]), r(u[2]), R::ZERO]
                })
                .collect_into_vec(&mut self.pack.ws);
        }
    }

    /// The rates of strain, for the viscous force from corrected gradients.
    /// `fluid`: the densities and viscosities of the particles of several
    /// fluids, else empty.
    /// With `share` the last number of a rate is that of the gradients.
    pub(crate) fn strain_pass(&mut self, fluid: &[[R; 2]], share: bool) {
        // (the view does not read the array that is written)
        let mut out = std::mem::take(&mut self.pack.strain);
        out.resize(2 * self.liquid.x.len(), [R::ZERO; 4]);
        let view = View {
            fluid,
            ..self.view()
        };
        let p = &self.params;
        out.as_chunks_mut::<2>()
            .0
            .par_iter_mut()
            .enumerate()
            .with_min_len(GRAIN)
            .for_each(|(i, s)| {
                *s = if share {
                    sph::strain_share::<R, true>(i, p, &view)
                } else {
                    sph::strain_rate::<R, true>(i, p, &view)
                };
            });
        self.pack.strain = out;
    }

    /// The surface tension of the fluid of a liquid particle against a gas.
    fn tension(&self) -> impl Fn(usize) -> R + Sync + '_ {
        let (kinds, kind) = (&self.kinds, &self.liquid.kind);
        let own = R::from_f64(self.surface_tension);
        move |j: usize| match kind.get(j) {
            Some(k) => R::from_f64(kinds[usize::from(*k)].surface),
            None => own,
        }
    }

    /// The films of the surface tension.
    fn film_pass(&mut self) {
        // (the view does not read the arrays that are written)
        let mut out = std::mem::take(&mut self.pack.film);
        out.resize(self.liquid.x.len(), [R::ZERO; 4]);
        let mut curve = std::mem::take(&mut self.pack.curve);
        curve.resize(out.len(), [R::ZERO; 2]);
        {
            let (view, p, tension) = (self.view(), &self.params, self.tension());
            out.par_iter_mut()
                .enumerate()
                .with_min_len(GRAIN)
                .for_each(|(i, c)| {
                    *c = sph::film_of::<R>(i, p, &view, &tension);
                });
            curve
                .par_iter_mut()
                .enumerate()
                .with_min_len(GRAIN)
                .for_each(|(i, k)| {
                    *k = sph::film_bend::<R>(i, p, &view, &out, &tension);
                });
        }
        self.pack.film = out;
        self.pack.curve = curve;
    }

    /// The offsets and pressures of the liquid. The pressure is never under
    /// the largest tension (`tension`), also with the densities half a step
    /// on, which the pair sums read: a particle that pulls away would else be
    /// pushed on by a tension of its own that grows without end.
    fn offsets(&mut self) {
        let l = &self.liquid;
        let (c2, rho0, kinds) = (self.c0 * self.c0, self.rho0, &self.kinds);
        let least = self.least;
        let r = R::from_f64;
        (0..l.x.len())
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| {
                let (x, c) = (l.x[i], l.centre[i]);
                let (rho0, least) = l.kind.get(i).map_or((rho0, least), |k| {
                    (kinds[usize::from(*k)].rho0, kinds[usize::from(*k)].least)
                });
                [
                    r(x[0] - c[0]),
                    r(x[1] - c[1]),
                    r(x[2] - c[2]),
                    r(c2 * (l.rho[i].max(least) - rho0)),
                ]
            })
            .collect_into_vec(&mut self.pack.x);
    }

    /// The velocities and volumes of the liquid.
    fn velocities(&mut self) {
        let l = &self.liquid;
        let m = self.mass;
        let r = R::from_f64;
        (0..l.x.len())
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| {
                let v = l.v[i];
                [r(v[0]), r(v[1]), r(v[2]), r(l.mass(i, m) / l.rho[i])]
            })
            .collect_into_vec(&mut self.pack.v);
    }

    /// The reference density of particle `i`.
    pub(crate) fn rest(&self, i: usize) -> f64 {
        let k = self.liquid.kind.get(i);
        k.map_or(self.rho0, |k| self.kinds[usize::from(*k)].rho0)
    }

    /// The view of the forces: with an implicit viscous step every particle
    /// has the viscosity of its law.
    pub(crate) fn force_view(&self) -> View<'_, R> {
        match &self.friction {
            Some(f) if f.fluid.len() == self.liquid.x.len() => View {
                fluid: &f.fluid,
                ..self.view()
            },
            _ => self.view(),
        }
    }

    /// The view of the pair sums.
    pub(crate) fn view(&self) -> View<'_, R> {
        let p = &self.pack;
        View {
            x: &p.x,
            v: &p.v,
            wx: &p.wx,
            wv: &p.wv,
            wn: &p.wn,
            wa: &p.wa,
            ws: &p.ws,
            strain: &p.strain,
            ptr: &self.ptr,
            list: &self.list,
            h: &p.h,
            wh: &p.wh,
            fluid: &p.fluid,
            shift: &self.shift,
            size: R::from_f64(self.grid.size),
            stride: 0,
        }
    }

    /// Density rates, free surface and, with shifting, the drift.
    fn density_pass(&mut self) {
        let t0 = Instant::now();
        let view = self.view();
        let p = &self.params;
        let l = &self.liquid;
        let shifting = self.shifting;
        let sums: Vec<sph::DensitySums<R>> = (0..l.x.len())
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| {
                let rho = R::from_f64(l.rho[i]);
                sph::continuity::<R, true>(self.riemann, shifting, i, p, &view, rho)
            })
            .collect();
        self.escape.clear();
        self.escape
            .extend(sums.iter().map(|s| s.escape.map(Real::to_f64)));
        let edge = p.surface;
        let bulk = R::from_f64(0.93 * self.dim as f64);
        let l = &mut self.liquid;
        let few = R::from_f64(0.25 * self.dim as f64);
        l.rate
            .par_iter_mut()
            .zip(&mut l.surface)
            .zip(&mut l.alone)
            .zip(&sums)
            .with_min_len(GRAIN)
            .for_each(|(((rate, surface), alone), s)| {
                *rate = s.rate.to_f64();
                *surface = s.div_r < edge;
                *alone = s.bare < few;
            });
        // under another fluid the surface is not free: it has the pressure of
        // the fluid above
        self.free.clear();
        if !self.kinds.is_empty() {
            self.free.extend(sums.iter().map(|s| s.bare < edge));
        }
        if shifting {
            let (gain, cap) = self.limits.shifting();
            let (sizes, fine) = (&l.h, self.limits.h);
            l.drift
                .par_iter_mut()
                .zip(&sums)
                .enumerate()
                .with_min_len(GRAIN)
                .for_each(|(i, (out, s))| {
                    *out = [0.0; 3];
                    if s.div_r > bulk {
                        // (∇C falls with 1/h: the same velocity for all)
                        let gain = sizes.get(i).map_or(gain, |h| gain * h / fine);
                        let d = s.drift.map(Real::to_f64);
                        let l = gain * norm(d);
                        if l > 0.0 {
                            *out = d.map(|v| -gain * (cap / l).min(1.0) * v);
                        }
                    }
                });
            let l = &self.liquid;
            self.limits.max_drift = largest(l.x.len(), |i| dot(l.drift[i], l.drift[i])).sqrt();
        }
        self.seconds.pairs += t0.elapsed().as_secs_f64();
    }

    /// The largest way of a particle since the last lists.
    pub(crate) fn gone(&self) -> f64 {
        let x = &self.liquid.x;
        largest(x.len(), |i| {
            let (a, b) = (x[i], self.listed[i]);
            let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
            dot(d, d)
        })
        .sqrt()
    }

    /// One time step.
    pub fn advance(&mut self) -> Result<f64, Error> {
        self.advance_within(f64::INFINITY, None)
    }

    /// One time step, not longer than `most`, with what is around the liquid.
    pub(crate) fn advance_within(
        &mut self,
        most: f64,
        around: Option<&dyn Around>,
    ) -> Result<f64, Error> {
        let dt = self.limits.time_step().min(most);
        let leads = (!self.nozzles.is_empty()).then(|| {
            let (leads, speed) = self.nozzles.leads(self.time, dt);
            self.limits.max_speed = self.limits.max_speed.max(speed);
            leads
        });
        let way = self.limits.way(dt);
        let gone = self
            .gone()
            .max(self.limits.wall_speed * (self.time - self.listed_at));
        let full = self.outside.as_ref().is_some_and(Outside::due) || self.nozzles.due(self.time);
        if gone + way > 0.5 * SKIN * self.limits.h || full {
            if let Some(a) = around {
                self.pass_edges(a);
            }
            self.stale = self.motions.iter().any(Motion::moves);
            self.rebuild()?;
        }
        let t0 = Instant::now();
        let mut clock = t0;
        if let Some(leads) = &leads {
            self.lead_plugs(leads);
        }
        let before = self.seconds.pairs;
        let half = 0.5 * dt;
        let l = &mut self.liquid;
        l.x.par_iter_mut()
            .zip(&mut l.rho)
            .zip(&l.v)
            .zip(&l.drift)
            .zip(&l.rate)
            .with_min_len(GRAIN)
            .for_each(|((((x, rho), v), s), rate)| {
                *rho += half * rate;
                for d in 0..3 {
                    x[d] += half * (v[d] + s[d]);
                }
            });
        self.time += half;
        if self.motions.iter().any(Motion::moves) {
            self.place_walls();
        }
        self.offsets();
        self.velocities();
        lap!(clock, self.passes.moves);

        let t1 = Instant::now();
        if self.friction.is_some() {
            self.thicken();
            lap!(clock, self.passes.strain);
        } else if self.stress {
            let fluid = std::mem::take(&mut self.pack.fluid);
            self.strain_pass(&fluid, false);
            self.pack.fluid = fluid;
            lap!(clock, self.passes.strain);
        }
        if self.films {
            self.film_pass();
            lap!(clock, self.passes.films);
        }
        let mut accel = if self.step.is_multiple_of(SAMPLE) {
            // (the loads come from the pair sums of the accelerations)
            let (accel, l, shares) = self.accelerations_and_loads();
            if self.detail.is_some() {
                self.loads.add_torque(crate::detail::about_of(&shares), dt);
                self.loads.add_shares(&shares);
            }
            self.loads.add(&l);
            accel
        } else if self.detail.is_some() {
            // (the torque on the walls of every step, for the angular
            // momentum of the liquid)
            let (accel, torque) = self.accelerations_and_torque();
            self.loads.add_torque(torque, dt);
            accel
        } else {
            self.accelerations()
        };
        lap!(clock, self.passes.forces);
        if let Some(a) = around {
            self.press(a, &mut accel);
        }
        for (a, k) in accel.iter_mut().zip(&self.liquid.nozzle) {
            if *k > 0 {
                *a = [0.0; 3];
            }
        }
        if self.friction.is_some() {
            self.rub(dt, &mut accel)?;
        }
        let sampled = self.step.is_multiple_of(SAMPLE);
        let slid = if self.slip.is_some() {
            self.slide(dt, &mut accel, sampled)?
        } else {
            Default::default()
        };
        if self.friction.is_some() || self.slip.is_some() {
            // (the walls get this friction too: for the loads of the samples,
            // and for the angular momentum in every step)
            if sampled || self.detail.is_some() {
                let (l, shares) = if self.slip.is_some() {
                    slid
                } else {
                    self.friction_loads()
                };
                if !shares.is_empty() {
                    self.loads.more_torque(crate::detail::about_of(&shares), dt);
                }
                if sampled {
                    self.loads.more(&l);
                    if !shares.is_empty() {
                        self.loads.add_shares(&shares);
                    }
                }
            }
            lap!(clock, self.passes.friction);
        }
        if self.heat.is_some() {
            self.warm(dt)?;
            lap!(clock, self.passes.heat);
        }
        self.seconds.pairs += t1.elapsed().as_secs_f64();

        let l = &mut self.liquid;
        l.x.par_iter_mut()
            .zip(&mut l.v)
            .zip(&l.drift)
            .zip(&accel)
            .with_min_len(GRAIN)
            .for_each(|(((x, v), s), a)| {
                for d in 0..3 {
                    v[d] += dt * a[d];
                    x[d] += half * (v[d] + s[d]);
                }
            });
        self.time += half;
        if let Some(a) = around {
            self.lead(a, dt);
        }
        self.velocities();
        lap!(clock, self.passes.moves);
        self.density_pass();
        let l = &mut self.liquid;
        // the free surface carries no tension, and a drop on its own no
        // pressure: what they kept of the liquid they left would burst when
        // they fall back
        let (rho0, lift, least) = (self.rho0, self.lift, self.least);
        let (kinds, kind, free) = (&self.kinds, &l.kind, &self.free);
        let escape = &self.escape;
        let cap = self.limits.shifting().1;
        let caught = AtomicBool::new(false);
        l.rho
            .par_iter_mut()
            .zip(&mut l.rate)
            .zip(&mut l.drift)
            .zip(&l.surface)
            .zip(&l.alone)
            .enumerate()
            .with_min_len(GRAIN)
            .for_each(|(i, ((((rho, rate), drift), surface), alone))| {
                let (rho0, least) = match kind.get(i) {
                    Some(k) => (kinds[usize::from(*k)].rho0, kinds[usize::from(*k)].least),
                    None => (rho0, least),
                };
                *rho = (*rho + half * *rate + lift).max(least);
                // caught by walls (see `DensitySums::escape`)
                if escape[i] != [0.0; 3] && *rho > rho0 * sph::WALL_MOST {
                    (*rho, *rate) = (rho0 * sph::WALL_MOST, 0.0);
                    *drift = escape[i].map(|v| cap * v);
                    caught.store(true, Ordering::Relaxed);
                }
                if *alone {
                    *rho = rho0;
                } else if free.get(i).copied().unwrap_or(*surface) {
                    *rho = rho.max(rho0);
                }
            });
        // (their way counts for the next lists)
        if caught.into_inner() {
            self.limits.max_drift = self.limits.max_drift.max(cap);
        }
        self.level_out();
        if let Some(a) = around {
            self.hold(a, &accel);
        }
        let l = &self.liquid;
        self.limits.max_speed = largest(l.v.len(), |i| dot(l.v[i], l.v[i])).sqrt();
        self.limits.max_accel = largest(accel.len(), |i| dot(accel[i], accel[i])).sqrt();
        self.step += 1;
        lap!(clock, self.passes.density);
        let _ = clock;
        self.seconds.update += t0.elapsed().as_secs_f64() - (self.seconds.pairs - before);
        self.limits.check(self.step, self.time)?;
        Ok(dt)
    }

    /// The way of the mean density from its level.
    fn level_out(&mut self) {
        if let Some(level) = self.level {
            let (rho, kind, kinds) = (&self.liquid.rho, &self.liquid.kind, &self.kinds);
            let over = |i: usize| match kind.get(i) {
                Some(k) => rho[i] - kinds[usize::from(*k)].rho0,
                None => rho[i],
            };
            self.lift = level - total(rho.len(), over) / rho.len() as f64;
        }
    }

    /// The acceleration of particle `i` with gravity; `wall` gets the share
    /// of every wall particle in it.
    fn acceleration(
        &self,
        (view, tension): (&View<'_, R>, &(impl Fn(usize) -> R + Sync)),
        i: usize,
        mut wall: impl FnMut(usize, Share<R>),
    ) -> [f64; 3] {
        let (l, g) = (&self.liquid, self.gravity);
        let rho = R::from_f64(l.rho[i]);
        let (p, at) = (&self.params, l.surface[i]);
        let drift = l.drift[i].map(R::from_f64);
        let lift = sph::reference_pressure(p, g, l.x[i]);
        let a =
            sph::acceleration::<R, true>(self.riemann, i, p, view, rho, at, drift, lift, &mut wall);
        let film = &self.pack.film;
        let b = if film.is_empty() {
            [R::ZERO; 3]
        } else {
            let curve = &self.pack.curve;
            // (two particles with one fluid have the same numbers there,
            // whatever the law of the viscosity makes of them)
            let pull = |j: usize, a: [R; 3]| wall(j, Share::of_film(a, view.wn[j], view.wv[j]));
            sph::film_pull::<R>(i, p, &self.view(), film, curve, rho, tension, pull)
        };
        let heft = sph::heft_of(p, view, i).to_f64();
        [0, 1, 2].map(|d| a[d].to_f64() + b[d].to_f64() + g[d] * heft)
    }

    /// The accelerations with gravity.
    fn accelerations(&self) -> Vec<[f64; 3]> {
        let (view, tension) = (self.force_view(), self.tension());
        (0..self.liquid.x.len())
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| self.acceleration((&view, &tension), i, |_, _| {}))
            .collect()
    }

    /// The accelerations with gravity and the torque of the liquid on all
    /// walls about the point of the budget, from the same pair sums.
    fn accelerations_and_torque(&self) -> (Vec<[f64; 3]>, [f64; 3]) {
        let Some(about) = self.detail.as_ref().map(|d| d.about) else {
            return (self.accelerations(), [0.0; 3]);
        };
        let l = &self.liquid;
        let n = l.x.len();
        let with = (&self.force_view(), &self.tension());
        let parts: Vec<(Vec<[f64; 3]>, [f64; 3])> = (0..n.div_ceil(GRAIN))
            .into_par_iter()
            .map(|k| {
                let mut torque = [0.0; 3];
                let add = |i: usize| {
                    let mut sum = [0.0; 3];
                    let m = l.mass(i, self.mass);
                    let a = self.acceleration(with, i, |_, a| {
                        for d in 0..3 {
                            sum[d] += -m * a.all[d].to_f64();
                        }
                    });
                    let t = cross([0, 1, 2].map(|d| l.x[i][d] - about[d]), sum);
                    for d in 0..3 {
                        torque[d] += t[d];
                    }
                    a
                };
                let accel = (k * GRAIN..((k + 1) * GRAIN).min(n)).map(add).collect();
                (accel, torque)
            })
            .collect();
        let mut torque = [0.0; 3];
        for (_, t) in &parts {
            for d in 0..3 {
                torque[d] += t[d];
            }
        }
        let accel: Vec<_> = parts.into_iter().map(|p| p.0).collect();
        (accel.concat(), torque)
    }

    /// The share of wall particle `j` in the acceleration of particle `i`,
    /// as a load on its wall, and in `shares` by the part and face of the
    /// wall particle and by kinds (`crate::detail`).
    fn load(
        &self,
        (out, shares): (&mut [Load], &mut [f64]),
        pivots: &[[f64; 3]],
        i: usize,
        j: usize,
        a: &Share<R>,
    ) {
        let l = &self.liquid;
        let code = self.walls.wall[j];
        let b = crate::detail::wall_of(code);
        let f = a.all.map(|v| -l.mass(i, self.mass) * v.to_f64());
        let lever = [0, 1, 2].map(|d| l.x[i][d] - pivots[b][d]);
        let t = cross(lever, f);
        for d in 0..3 {
            out[b].force[d] += f[d];
            out[b].torque[d] += t[d];
        }
        if let Some(layout) = &self.detail {
            let at = SHARES * layout.bin(code, a.face);
            let bin = &mut shares[at..at + SHARES];
            shares_of(a, l.mass(i, self.mass), lever, |k, v| bin[k] += v);
            let t = cross([0, 1, 2].map(|d| l.x[i][d] - layout.about[d]), f);
            let n = shares.len();
            for d in 0..3 {
                shares[n - 3 + d] += t[d];
            }
        }
    }

    /// Numbers of a sample of the shares; 0 without them.
    pub(crate) fn share_width(&self) -> usize {
        self.detail.as_ref().map_or(0, crate::detail::Layout::width)
    }

    /// A friction `f` at `x` on the part `code` of a wall, at a face, that
    /// the pair sums do not hold (the implicit viscous steps): a load on its wall, and
    /// in `shares` in the friction of its part and face.
    pub(crate) fn rubbed(
        &self,
        (out, shares): (&mut [Load], &mut [f64]),
        pivots: &[[f64; 3]],
        x: [f64; 3],
        (code, face): (u32, u32),
        f: [f64; 3],
    ) {
        let b = crate::detail::wall_of(code);
        let t = cross([0, 1, 2].map(|d| x[d] - pivots[b][d]), f);
        for d in 0..3 {
            out[b].force[d] += f[d];
            out[b].torque[d] += t[d];
        }
        if let Some(layout) = &self.detail {
            let at = SHARES * layout.bin(code, face);
            // (the third kind of `crate::detail::KINDS`, as in `shares_of`)
            for d in 0..3 {
                shares[at + 12 + d] += f[d];
                shares[at + 15 + d] += t[d];
            }
            let t = cross([0, 1, 2].map(|d| x[d] - layout.about[d]), f);
            let n = shares.len();
            for d in 0..3 {
                shares[n - 3 + d] += t[d];
            }
        }
    }

    /// The sum of the loads of the blocks of particles, in their order, and
    /// of their shares.
    pub(crate) fn sum_of(&self, parts: &[(Vec<Load>, Vec<f64>)]) -> (Vec<Load>, Vec<f64>) {
        let mut sum = vec![Load::default(); self.motions.len()];
        let mut shares = vec![0.0; self.detail.as_ref().map_or(0, crate::detail::Layout::width)];
        for (p, q) in parts {
            for (a, b) in sum.iter_mut().zip(p) {
                a.add(b);
            }
            for (a, b) in shares.iter_mut().zip(q) {
                *a += b;
            }
        }
        (sum, shares)
    }

    /// The accelerations with gravity and the loads on the walls from the
    /// same pair sums: the loads of [`Self::wall_loads`] without a second
    /// pass over the particles at the walls. Last their shares.
    fn accelerations_and_loads(&self) -> (Vec<[f64; 3]>, Vec<Load>, Vec<f64>) {
        let nw = self.motions.len();
        if nw == 0 {
            return (self.accelerations(), Vec::new(), Vec::new());
        }
        let n = self.liquid.x.len();
        let width = self.detail.as_ref().map_or(0, crate::detail::Layout::width);
        let pivots: Vec<[f64; 3]> = self.motions.iter().map(|m| m.pivot_at(self.time)).collect();
        let with = (&self.force_view(), &self.tension());
        type Part = (Vec<[f64; 3]>, (Vec<Load>, Vec<f64>));
        let parts: Vec<Part> = (0..n.div_ceil(GRAIN))
            .into_par_iter()
            .map(|k| {
                let mut out = vec![Load::default(); nw];
                let mut shares = vec![0.0; width];
                let add = |i: usize| {
                    self.acceleration(with, i, |j, a| {
                        self.load((&mut out, &mut shares), &pivots, i, j, &a);
                    })
                };
                let accel = (k * GRAIN..((k + 1) * GRAIN).min(n)).map(add).collect();
                (accel, (out, shares))
            })
            .collect();
        let (accel, loads): (Vec<_>, Vec<_>) = parts.into_iter().unzip();
        let (loads, shares) = self.sum_of(&loads);
        (accel.concat(), loads, shares)
    }

    /// Loads on the walls, from the state of the last pair sums, and their
    /// shares.
    fn wall_loads(&self) -> (Vec<Load>, Vec<f64>) {
        let nw = self.motions.len();
        if nw == 0 {
            return (Vec::new(), Vec::new());
        }
        let n = self.liquid.x.len();
        let width = self.detail.as_ref().map_or(0, crate::detail::Layout::width);
        let pivots: Vec<[f64; 3]> = self.motions.iter().map(|m| m.pivot_at(self.time)).collect();
        let with = (&self.force_view(), &self.tension());
        let parts: Vec<(Vec<Load>, Vec<f64>)> = (0..n.div_ceil(GRAIN))
            .into_par_iter()
            .map(|k| {
                let mut out = vec![Load::default(); nw];
                let mut shares = vec![0.0; width];
                for i in k * GRAIN..((k + 1) * GRAIN).min(n) {
                    if self.ptr[2 * i + 1] == self.ptr[2 * i + 2] {
                        continue;
                    }
                    self.acceleration(with, i, |j, a| {
                        self.load((&mut out, &mut shares), &pivots, i, j, &a);
                    });
                }
                (out, shares)
            })
            .collect();
        self.sum_of(&parts)
    }

    /// The numbers of the present time.
    pub fn monitor(&mut self, dt: f64) -> Monitor {
        let loads = if self.loads.is_new() {
            let (loads, shares) = self.wall_loads();
            self.sampled = crate::detail::Sampled {
                shares,
                ..Default::default()
            };
            loads
        } else {
            self.sampled = self.loads.take_sampled();
            self.loads.take()
        };
        let warmth = self.warmth();
        let l = &self.liquid;
        let n = l.x.len();
        let edge = |d: usize, low: bool| {
            let v = l.x.par_iter().map(|x| if low { -x[d] } else { x[d] });
            let m = v.reduce(|| f64::NEG_INFINITY, f64::max);
            if low { -m } else { m }
        };
        Monitor {
            step: self.step,
            time: self.time,
            dt,
            particles: n,
            kinetic: if l.m.is_empty() {
                0.5 * self.mass * total(n, |i| dot(l.v[i], l.v[i]))
            } else {
                0.5 * total(n, |i| l.m[i] * dot(l.v[i], l.v[i]))
            },
            potential: if l.m.is_empty() {
                -self.mass * total(n, |i| dot(self.gravity, l.x[i]))
            } else {
                -total(n, |i| l.m[i] * dot(self.gravity, l.x[i]))
            },
            max_speed: self.limits.max_speed,
            lower: [0, 1, 2].map(|d| edge(d, true)),
            upper: [0, 1, 2].map(|d| edge(d, false)),
            loads,
            poured: self.poured(),
            warmth,
            slides: self.slip.as_ref().map(|s| s.last.clone()),
        }
    }

    /// The particles of the present time, with the walls if asked for.
    pub fn frame(&self, walls: bool) -> Frame {
        let l = &self.liquid;
        let n = l.x.len();
        let c2 = self.c0 * self.c0;
        let (viscosity, shear_rate) = self.thickness();
        let mut f = Frame {
            step: self.step,
            time: self.time,
            x: l.x.clone(),
            v: l.v.clone(),
            p: (0..n)
                .map(|i| {
                    let p = c2 * (l.rho[i] - self.rest(i));
                    whole_pressure(self.reference, self.gravity, &l.x[i], p)
                })
                .collect(),
            rho: l.rho.clone(),
            surface: l.surface.clone(),
            id: l.id.clone(),
            wall: vec![0; n],
            liquid: n,
            volume: (0..l.m.len()).map(|i| l.m[i] / self.rest(i)).collect(),
            fluid: l.kind.clone(),
            fields: None,
            nozzle: l.nozzle.clone(),
            viscosity,
            shear_rate,
            temperature: self.temperatures(walls),
        };
        if walls {
            let w = &self.walls;
            f.x.extend(&w.x);
            f.v.extend(
                self.pack
                    .wv
                    .iter()
                    .map(|v| [0, 1, 2].map(|d| v[d].to_f64())),
            );
            f.wall
                .extend(w.wall.iter().map(|c| crate::detail::wall_of(*c) as u32));
            let all = f.x.len();
            f.p.resize(all, 0.0);
            f.rho.resize(all, self.rho0);
            f.surface.resize(all, false);
            f.volume.extend(&w.volume);
            if !f.fluid.is_empty() {
                f.fluid.resize(all, self.kinds.len() as u8);
            }
            if !f.nozzle.is_empty() {
                f.nozzle.resize(all, 0);
            }
            if !f.viscosity.is_empty() {
                f.viscosity.resize(all, 0.0);
                f.shear_rate.resize(all, 0.0);
            }
            f.id.extend((0..w.x.len()).map(|i| (n + i) as u32));
        }
        f
    }
}

/// The pressure at `x` (Pa) from that of the densities, `p`: with
/// `sph.reference_density` those leave out the weight of the reference,
/// ρ_ref (g·x − datum), which the particle files have again.
pub(crate) fn whole_pressure(reference: [f64; 2], gravity: [f64; 3], x: &[f64; 3], p: f64) -> f64 {
    if reference[0] > 0.0 {
        p + reference[0] * (dot(gravity, *x) - reference[1])
    } else {
        p
    }
}

/// A solver that [`run`] can drive.
pub trait Stepper {
    /// One time step; its length (s).
    fn advance(&mut self) -> Result<f64, Error>;
    /// The numbers of the present time.
    fn monitor(&mut self, dt: f64) -> Result<Monitor, Error>;
    /// The particles of the present time, with the walls if asked for.
    fn frame(&mut self, walls: bool) -> Result<Frame, Error>;
    /// Liquid particles in the domain.
    fn len(&self) -> usize;
    /// Whether every particle left the domain.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Step and time.
    fn at(&self) -> (usize, f64);
    /// The numbers of the run so far.
    fn numbers(&mut self) -> Result<Numbers, Error>;
    /// The state for a restart file; the names of the walls are left out.
    fn checkpoint(&mut self) -> Result<Checkpoint, Error>;
    /// What was gathered for the last row of the monitor (`crate::detail`),
    /// once.
    fn sampled(&mut self) -> crate::detail::Sampled;
    /// The state for the numbers of `crate::detail`.
    fn probe(&mut self) -> Result<crate::detail::Probe, Error>;
}

/// What a solver knows of its run.
#[derive(Debug, Clone)]
pub struct Numbers {
    /// Particles that left the domain.
    pub lost: usize,
    /// Neighbour lists built.
    pub lists: usize,
    /// Particles split and pairs merged.
    pub changed: [usize; 2],
    /// Speed of sound (m/s).
    pub sound_speed: f64,
    /// Mean number of list entries of a particle (the last list).
    pub neighbours: f64,
    /// Mean iterations of an implicit viscous step.
    pub friction_iterations: Option<f64>,
    /// Wall-clock seconds.
    pub seconds: Timings,
    /// Seconds of the passes.
    pub passes: Passes,
    /// Where the pair sums ran.
    pub device: String,
}

impl<R: PairReal> Stepper for Solver<R> {
    fn advance(&mut self) -> Result<f64, Error> {
        Solver::advance(self)
    }

    fn monitor(&mut self, dt: f64) -> Result<Monitor, Error> {
        Ok(Solver::monitor(self, dt))
    }

    fn frame(&mut self, walls: bool) -> Result<Frame, Error> {
        Ok(Solver::frame(self, walls))
    }

    fn len(&self) -> usize {
        self.liquid.x.len()
    }

    fn at(&self) -> (usize, f64) {
        (self.step, self.time)
    }

    fn numbers(&mut self) -> Result<Numbers, Error> {
        Ok(Numbers {
            lost: self.lost,
            lists: self.built,
            changed: [self.counts.split, self.counts.merged],
            sound_speed: self.c0,
            neighbours: self.list.len() as f64 / self.liquid.x.len().max(1) as f64,
            friction_iterations: (self.friction.as_ref())
                .map(|f| (f.iterations, f.steps))
                .or(self.slip.as_ref().map(|s| (s.iterations, s.steps)))
                .map(|(all, steps)| all as f64 / steps.max(1) as f64),
            seconds: self.seconds,
            passes: self.passes,
            device: "CPU threads".into(),
        })
    }

    fn checkpoint(&mut self) -> Result<Checkpoint, Error> {
        let (l, w) = (&self.liquid, &self.walls);
        Ok(Checkpoint {
            head: self.head(),
            x: l.x.clone(),
            listed: self.listed.clone(),
            v: l.v.clone(),
            drift: l.drift.clone(),
            rho: l.rho.clone(),
            rate: l.rate.clone(),
            flags: l.flags(),
            id: l.id.clone(),
            wall_x: w.x0.clone(),
            wall_n: w.n0.clone(),
            wall_depth: w.depth.clone(),
            wall: w.wall.clone(),
            m: l.m.clone(),
            h: l.h.clone(),
            wall_volume: w.volume.clone(),
            wall_h: w.h.clone(),
            t: l.t.clone(),
        })
    }

    fn sampled(&mut self) -> crate::detail::Sampled {
        std::mem::take(&mut self.sampled)
    }

    fn probe(&mut self) -> Result<crate::detail::Probe, Error> {
        let normal = |v: &[R; 4]| [0, 1, 2].map(|d| v[d].to_f64());
        Ok(crate::detail::Probe {
            frame: Solver::frame(self, true),
            normal: self.pack.wn.iter().map(normal).collect(),
            depth: self.walls.depth.clone(),
            code: self.walls.wall.clone(),
            mass: self.mass,
            m: self.liquid.m.clone(),
            volume: self.volume,
        })
    }
}

/// What a run hands to its caller while it goes on.
pub trait Observer {
    /// A row of the monitor.
    fn monitor(&mut self, m: &Monitor) -> Result<(), Error>;
    /// The particles.
    fn frame(&mut self, f: &Frame) -> Result<(), Error>;
    /// The state for a restart file, every `output.restart_every` and at the
    /// end.
    fn checkpoint(&mut self, _: &Checkpoint) -> Result<(), Error> {
        Ok(())
    }
    /// The shares of the loads, the wetted walls, the empty spaces and the
    /// angular momentum (`crate::detail`), with every row of the monitor.
    fn detail(&mut self, _: &crate::detail::Layout, _: &crate::detail::Row) -> Result<(), Error> {
        Ok(())
    }
    /// Whether to end the run after this step.
    fn stop(&mut self) -> bool {
        false
    }
}

/// Runs a case.
pub fn run(c: &Case, o: &mut dyn Observer) -> Result<Summary, Error> {
    resume(c, None, o)
}

/// Runs a case on from a restart file; the end, the outputs, the backend and
/// the viscosity may be others than before. With the same ones the run has
/// the bits of a run that did not stop.
pub fn resume(c: &Case, from: Option<Checkpoint>, o: &mut dyn Observer) -> Result<Summary, Error> {
    let names: Vec<String> = c.wall.iter().map(|w| w.name.clone()).collect();
    if let Some(k) = &from
        && k.head.walls != names
    {
        return Err(Error::new(
            codes::RESTART,
            format!(
                "the restart file has the walls {}, the case {}",
                k.head.walls.join(", "),
                names.join(", ")
            ),
        ));
    }
    if let Some(k) = &from
        && k.head.time >= c.time.end
    {
        return Err(Error::new(
            codes::RESTART,
            format!(
                "the restart file is at {} s, the case ends at {} s: give a later `time.end`",
                k.head.time, c.time.end
            ),
        ));
    }
    let new = from.is_none();
    let t0 = Instant::now();
    let start = fill::start(c)?;
    let (n, nw, quality) = (start.x.len(), start.walls.len(), start.quality);
    if n == 0 && c.nozzle.is_empty() {
        return Err(Error::new(codes::FILL, "the case has no `[[fill]]`"));
    }
    let mut s: Box<dyn Stepper> = match (c.run.backend, c.sph.precision) {
        (Backend::Cpu, Precision::F64) => Box::new(Solver::<f64>::new(c, start, from)?),
        (Backend::Cpu, Precision::F32) => Box::new(Solver::<f32>::new(c, start, from)?),
        _ => crate::device::create(c, start, from)?,
    };
    let first = t0.elapsed().as_secs_f64();
    let at_start = s.numbers()?;
    let (before, passes) = (at_start.seconds, at_start.passes);
    let end = c.time.end;
    let every = if c.output.monitor_every > 0.0 {
        c.output.monitor_every
    } else {
        end / 100.0
    };
    let files = c.output.particles_every;
    let saves = c.output.restart_every;
    let save = |s: &mut dyn Stepper, o: &mut dyn Observer| {
        let mut k = s.checkpoint()?;
        k.head.walls.clone_from(&names);
        o.checkpoint(&k)
    };
    let mut work = 0.0;
    let (mut step, mut time) = s.at();
    let first_step = step;
    // the next time of an output every `t`
    let next = |time: f64, t: f64| {
        if t > 0.0 {
            (time / t).floor() + 1.0
        } else {
            0.0
        }
    };
    let (mut rows, mut frames, mut files_due) =
        (next(time, every), next(time, files), next(time, saves));
    // the numbers of `crate::detail` with the rows and the particle files:
    // taken from the state, they change nothing of the run
    let mut analyst = crate::detail::Analyst::new(c);
    type Watch = Option<crate::detail::Analyst>;
    let row = |s: &mut dyn Stepper, o: &mut dyn Observer, a: &mut Watch, dt: f64| {
        o.monitor(&s.monitor(dt)?)?;
        if let Some(a) = a {
            let sampled = s.sampled();
            let r = a.row(&sampled, &s.probe()?);
            o.detail(a.layout(), &r)?;
        }
        Ok::<(), Error>(())
    };
    let walls = c.output.walls;
    let frame = |s: &mut dyn Stepper, o: &mut dyn Observer, a: &Watch| {
        let Some(a) = a else {
            return o.frame(&s.frame(walls)?);
        };
        let p = s.probe()?;
        let fields = a.fields(&p);
        let mut f = p.frame;
        f.fields = Some(fields);
        if !walls {
            f.without_walls();
        }
        o.frame(&f)
    };
    let mut shown = 0.0;
    if new {
        let t1 = Instant::now();
        row(&mut *s, o, &mut analyst, 0.0)?;
        frame(&mut *s, o, &analyst)?;
        shown += t1.elapsed().as_secs_f64();
    }
    let mut written = step;
    let mut saved = step;
    while time < end {
        let t1 = Instant::now();
        let dt = s.advance()?;
        work += t1.elapsed().as_secs_f64() / s.len().max(1) as f64;
        (step, time) = s.at();
        // outputs at the first step at or after their time: the steps do
        // not depend on the output
        let t1 = Instant::now();
        if time >= rows * every || time >= end {
            row(&mut *s, o, &mut analyst, dt)?;
            rows = next(time, every);
        }
        if files > 0.0 && time >= frames * files {
            frame(&mut *s, o, &analyst)?;
            written = step;
            frames = next(time, files);
        }
        shown += t1.elapsed().as_secs_f64();
        if saves > 0.0 && time >= files_due * saves {
            save(&mut *s, o)?;
            saved = step;
            files_due = next(time, saves);
        }
        if s.is_empty() {
            return Err(Error::new(
                codes::DIVERGED,
                "every particle left the domain",
            ));
        }
        if o.stop() {
            break;
        }
    }
    if written != step {
        let t1 = Instant::now();
        frame(&mut *s, o, &analyst)?;
        shown += t1.elapsed().as_secs_f64();
    }
    if saved != step {
        save(&mut *s, o)?;
    }
    let k = s.numbers()?;
    let poured = s.monitor(0.0)?.poured;
    Ok(Summary {
        steps: step,
        time,
        particles: n,
        wall_particles: nw,
        lost: k.lost,
        poured,
        lists: k.lists,
        split: k.changed[0],
        merged: k.changed[1],
        sound_speed: k.sound_speed,
        quality,
        neighbours: k.neighbours,
        friction_iterations: k.friction_iterations,
        device: k.device,
        seconds: Timings {
            start: first,
            lists: k.seconds.lists - before.lists,
            pairs: k.seconds.pairs - before.pairs,
            update: k.seconds.update - before.update,
            outputs: shown,
        },
        passes: k.passes.since(passes),
        particle_steps_per_second: (step - first_step) as f64 / work.max(1e-300),
    })
}

#[cfg(test)]
pub(crate) mod tests;

#[cfg(test)]
mod inside;
