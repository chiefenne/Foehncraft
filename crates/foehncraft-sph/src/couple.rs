//! The liquid in a flow that another solver computes (stage S5): the finite
//! volumes carry the gas, and the liquid outside of a box, the zone.
//!
//! From the flow the particles get
//!
//! - the pressure of the gas at their free surface: a pressure p on a
//!   surface is the acceleration 2 p/ρ Σ V ∇W of the particles beside it,
//!   the sum over the pairs that a full neighbourhood would make zero;
//! - at the open sides of the zone a layer, one kernel deep, of particles
//!   that go with the velocity of the flow and have its pressure. New ones
//!   enter through the outer side of the layer by the volume of liquid that
//!   the flow carries through it (Federico et al. 2012, Eur. J. Mech. B 34;
//!   Tafuni et al. 2018, Comput. Methods Appl. Mech. Eng. 342).
//!
//! The flow gets the share of the liquid and its velocity at given points
//! ([`Coupled::onto`]), as in Di Mascio et al. (2021, Appl. Ocean Res. 114).

use crate::case::{Backend, Case, Precision, ViscousSpec};
use crate::fill::{self, Kernel, Quality};
use crate::grid::Grid;
use crate::solve::{Frame, Monitor, Solver};
use crate::{Error, codes};
use foehncraft_core::Real;
use foehncraft_kernels::sph::{self, PairReal};
use rayon::prelude::*;

/// The flow at a point.
#[derive(Debug, Clone, Copy, Default)]
pub struct Sample {
    /// Velocity (m/s).
    pub v: [f64; 3],
    /// Pressure over that of the gas at rest (Pa); `None` while the flow has
    /// none yet.
    pub p: Option<f64>,
    /// Share of the liquid.
    pub liquid: f64,
}

/// The flow around the particles.
pub trait Around: Sync {
    /// The flow at a point of the layer around the zone.
    fn sample(&self, x: [f64; 3]) -> Sample;
    /// The pressure of the gas beside a point at the free surface, over that
    /// of the gas at rest (Pa).
    fn gas_pressure(&self, x: [f64; 3]) -> f64;
}

/// The zone of the particles: a box with the sides through which the liquid
/// goes on into the flow.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Zone {
    /// Lower corner.
    pub lower: [f64; 3],
    /// Upper corner.
    pub upper: [f64; 3],
    /// Open lower and upper sides, each direction.
    pub open: [[bool; 2]; 3],
}

impl Zone {
    /// The box with the layer of the depth `by` at its open sides.
    pub fn grown(&self, by: f64) -> ([f64; 3], [f64; 3]) {
        let (mut lo, mut hi) = (self.lower, self.upper);
        for d in 0..3 {
            if self.open[d][0] {
                lo[d] -= by;
            }
            if self.open[d][1] {
                hi[d] += by;
            }
        }
        (lo, hi)
    }

    /// Distance to the nearest open side, negative outside.
    pub fn inside(&self, x: [f64; 3]) -> f64 {
        let mut least = f64::INFINITY;
        for d in 0..3 {
            if self.open[d][0] {
                least = least.min(x[d] - self.lower[d]);
            }
            if self.open[d][1] {
                least = least.min(self.upper[d] - x[d]);
            }
        }
        least
    }
}

/// Part of the outer side of the layer, as large as a particle.
#[derive(Debug, Clone, Copy)]
struct Gate {
    /// Its centre.
    x: [f64; 3],
    /// The direction and the sign of its inner normal.
    side: (usize, f64),
    /// Particles that have come in and are not placed yet.
    waiting: f64,
}

/// What is around the liquid of a coupled run.
pub(crate) struct Outside {
    zone: Zone,
    outer: ([f64; 3], [f64; 3]),
    gates: Vec<Gate>,
    /// Particles that came in and went out.
    passed: [usize; 2],
}

impl Outside {
    fn new(zone: Zone, dx: f64, support: f64, dim: usize) -> Self {
        let outer = zone.grown(depth(dx, support));
        let mut gates = Vec::new();
        for d in 0..dim {
            for (k, sign) in [(0, 1.0), (1, -1.0)] {
                if !zone.open[d][k] {
                    continue;
                }
                let (e, f) = ((d + 1) % dim, (d + 2) % 3);
                let across = |m: usize| {
                    if m < dim {
                        ((outer.1[m] - outer.0[m]) / dx).round().max(1.0) as usize
                    } else {
                        1
                    }
                };
                for a in 0..across(e) {
                    for b in 0..if dim == 3 { across(f) } else { 1 } {
                        let mut x = [0.0; 3];
                        x[d] = if k == 0 { outer.0[d] } else { outer.1[d] };
                        x[e] = outer.0[e] + (a as f64 + 0.5) * dx;
                        if dim == 3 {
                            x[f] = outer.0[f] + (b as f64 + 0.5) * dx;
                        }
                        gates.push(Gate {
                            x,
                            side: (d, sign),
                            waiting: 0.5,
                        });
                    }
                }
            }
        }
        Self {
            zone,
            outer,
            gates,
            passed: [0; 2],
        }
    }

    /// Whether a particle waits longer than it may.
    pub(crate) fn due(&self) -> bool {
        self.gates.iter().any(|g| g.waiting > 1.25)
    }
}

/// Depth of the layer around the zone.
pub fn depth(dx: f64, support: f64) -> f64 {
    support + 1.5 * dx
}

impl<R: PairReal> Solver<R> {
    /// Takes out the particles that left the layer and places those that
    /// came in.
    pub(crate) fn pass_edges(&mut self, around: &dyn Around) {
        let Some(o) = self.outside.as_mut() else {
            return;
        };
        if o.gates.is_empty() {
            return;
        }
        let (lo, hi) = o.outer;
        let l = &mut self.liquid;
        let zone = o.zone;
        let out = |x: &[f64; 3]| {
            (0..3).any(|d| (zone.open[d][0] && x[d] < lo[d]) || (zone.open[d][1] && x[d] > hi[d]))
        };
        let stay: Vec<bool> = l.x.iter().map(|x| !out(x)).collect();
        o.passed[1] += stay.iter().filter(|s| !**s).count();
        fn keep<T>(v: &mut Vec<T>, stay: &[bool]) {
            let mut k = stay.iter();
            v.retain(|_| k.next().is_some_and(|s| *s));
        }
        if stay.contains(&false) {
            keep(&mut l.x, &stay);
            keep(&mut l.v, &stay);
            keep(&mut l.rho, &stay);
            keep(&mut l.rate, &stay);
            keep(&mut l.drift, &stay);
            keep(&mut l.surface, &stay);
            keep(&mut l.alone, &stay);
            keep(&mut l.id, &stay);
        }
        let dx = (self.volume).powf(1.0 / self.dim as f64);
        let c2 = self.c0 * self.c0;
        for g in &mut o.gates {
            if g.waiting < 1.0 {
                continue;
            }
            g.waiting -= 1.0;
            let mut x = g.x;
            x[g.side.0] += g.side.1 * (g.waiting + 0.01) * dx;
            let s = around.sample(x);
            o.passed[0] += 1;
            l.x.push(x);
            l.v.push(s.v);
            l.rho.push(self.rho0 + s.p.unwrap_or(0.0) / c2);
            l.rate.push(0.0);
            l.drift.push([0.0; 3]);
            l.surface.push(false);
            l.alone.push(false);
            l.id.push(self.counts.next);
            self.counts.next = self.counts.next.wrapping_add(1);
        }
    }

    /// Adds the pressure of the gas at the free surface.
    pub(crate) fn press(&self, around: &dyn Around, accel: &mut [[f64; 3]]) {
        let (view, l, p) = (self.view(), &self.liquid, &self.params);
        // Σ V ∇W of a flat surface is near 0.7/h; inside only the disorder
        // of the particles is left
        let h = self.kernel.h;
        let least = 0.01 / h;
        let zone = self.outside.as_ref().map(|o| o.zone);
        accel.par_iter_mut().enumerate().for_each(|(i, a)| {
            if zone.is_some_and(|z| z.inside(l.x[i]) < 0.0) {
                *a = [0.0; 3];
                return;
            }
            let g = sph::open_side(i, p, &view).map(Real::to_f64);
            // beside the layer the pressures count from that of the particle:
            // the layer does not settle into an even pattern as the liquid
            // does, and its uneven sums times the depth of the liquid would
            // stir it
            if !l.surface[i] && zone.is_some_and(|z| z.inside(l.x[i]) < 2.0 * h) {
                let f = 2.0 * self.c0 * self.c0 * (l.rho[i] - self.rho0) / l.rho[i];
                for d in 0..3 {
                    a[d] += f * g[d];
                }
                return;
            }
            let size = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if size < least {
                return;
            }
            // these accelerations of a flat surface have their centre 0.42 h
            // under it (the mean of |z| over the kernel)
            let x = [0, 1, 2].map(|d| l.x[i][d] - 0.42 * h * g[d] / size);
            let f = 2.0 * around.gas_pressure(x) / l.rho[i];
            for d in 0..3 {
                a[d] += f * g[d];
            }
        });
    }

    /// Gives the particles of the layer the velocity of the flow, and counts
    /// the liquid that comes in.
    pub(crate) fn lead(&mut self, around: &dyn Around, dt: f64) {
        let Some(o) = self.outside.as_mut() else {
            return;
        };
        if o.gates.is_empty() {
            return;
        }
        let (zone, planar) = (o.zone, self.dim == 2);
        let l = &mut self.liquid;
        l.x.par_iter_mut().zip(&mut l.v).for_each(|(x, v)| {
            if zone.inside(*x) < 0.0 {
                let mut u = around.sample(*x).v;
                if planar {
                    u[2] = 0.0;
                }
                // (the second half of the step went with the velocity of
                // the pair sums)
                for d in 0..3 {
                    x[d] += 0.5 * dt * (u[d] - v[d]);
                }
                *v = u;
            }
        });
        let dx = (self.volume).powf(1.0 / self.dim as f64);
        o.gates.par_iter_mut().for_each(|g| {
            let mut x = g.x;
            x[g.side.0] += g.side.1 * 0.5 * dx;
            let s = around.sample(x);
            g.waiting += s.liquid * (g.side.1 * s.v[g.side.0]).max(0.0) * dt / dx;
        });
    }

    /// Gives the particles of the layer the mean of the pressure of the flow
    /// and of that of the liquid in the zone beside them, taken as walls take
    /// it: p_i − ρ (a_i − g)·r. (That of the flow alone feeds back the force
    /// that makes it follow the particles. Without it the two sides have
    /// each other's velocity and no common pressure, and a wave between them
    /// grows.)
    pub(crate) fn hold(&mut self, around: &dyn Around, accel: &[[f64; 3]]) {
        let Some(o) = self.outside.as_ref() else {
            return;
        };
        if o.gates.is_empty() {
            return;
        }
        let (zone, rho0, c2, g) = (o.zone, self.rho0, self.c0 * self.c0, self.gravity);
        let (l, grid) = (&self.liquid, &self.grid);
        let k = &self.kernel;
        let new: Vec<Option<f64>> = (0..l.x.len())
            .into_par_iter()
            .map(|i| {
                let x = l.x[i];
                if zone.inside(x) >= 0.0 {
                    return None;
                }
                let (mut sum, mut all) = (0.0, 0.0);
                let near = grid.cell(x).into_iter().flat_map(|c| grid.around(c));
                for (c, _) in near {
                    for j in l.start[c] as usize..l.start[c + 1] as usize {
                        let y = l.x[j];
                        if zone.inside(y) < 0.0 {
                            continue;
                        }
                        let r = [0, 1, 2].map(|d| x[d] - y[d]);
                        let far = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
                        if far >= 2.0 * k.h {
                            continue;
                        }
                        let w = k.w(far);
                        let push: f64 = (0..3).map(|d| (accel[j][d] - g[d]) * r[d]).sum();
                        sum += w * (c2 * (l.rho[j] - rho0) - rho0 * push);
                        all += w;
                    }
                }
                let own = if all > 0.0 { sum / all } else { 0.0 };
                let p = around.sample(x).p.map_or(own, |p| 0.5 * (own + p)).max(0.0);
                Some(rho0 + p / c2)
            })
            .collect();
        let l = &mut self.liquid;
        for (i, rho) in new.into_iter().enumerate() {
            if let Some(rho) = rho {
                l.rho[i] = rho;
                l.rate[i] = 0.0;
            }
        }
    }
}

/// The liquid at a point, for the flow.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Share {
    /// Share of the liquid, 0 to 1.
    pub liquid: f64,
    /// Its velocity (m/s).
    pub v: [f64; 3],
}

/// What a coupled run has done.
#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct Counts {
    /// Particles now.
    pub particles: usize,
    /// Steps.
    pub steps: usize,
    /// Particles that came in from the flow.
    pub entered: usize,
    /// Particles that went out into it.
    pub left: usize,
    /// Particles lost out of the domain.
    pub lost: usize,
}

/// The particles of a coupled run.
pub struct Coupled {
    solver: Solver<f32>,
    dim: usize,
    spacing: f64,
    walls: bool,
    /// Quality of the start.
    pub quality: Quality,
}

impl Coupled {
    /// The particles of a case in a zone; `None`: all its liquid.
    pub fn new(c: &Case, zone: Option<Zone>) -> Result<Self, Error> {
        let bad = |m: &str| Err(Error::new(codes::COUPLING, m));
        if c.run.backend != Backend::Cpu {
            return bad(
                "the particles of a coupled run compute on the CPU: leave `run.backend` out",
            );
        }
        if !c.nozzle.is_empty() {
            return bad("a coupled run has no nozzles: leave `[[nozzle]]` out");
        }
        if !c.refine.is_empty() {
            return bad("a coupled run has particles of one size: leave `[[refine]]` out");
        }
        if c.viscous() == ViscousSpec::Implicit {
            return bad(
                "the particles of a coupled run have no implicit viscous step: leave `sph.viscous = \"implicit\"` and `rheology` out",
            );
        }
        if c.energy.is_some() {
            return bad("the particles of a coupled run have no temperature: leave `[energy]` out");
        }
        if c.sph.precision != Precision::F32 {
            return bad("a coupled run has `sph.precision = \"f32\"`");
        }
        let dim = c.sph.dimension;
        let support = 2.0 * c.sph.smoothing() * c.sph.spacing;
        let mut start = fill::start(c)?;
        let zone = zone.unwrap_or(Zone {
            lower: start.domain.0,
            upper: start.domain.1,
            open: [[false; 2]; 3],
        });
        let outside = Outside::new(zone, c.sph.spacing, support, dim);
        let (lo, hi) = outside.outer;
        if !outside.gates.is_empty() {
            let within =
                |x: &[f64; 3], by: f64| (0..dim).all(|d| x[d] >= lo[d] - by && x[d] <= hi[d] + by);
            let keep: Vec<bool> = start.x.iter().map(|x| within(x, 0.0)).collect();
            let mut k = keep.iter();
            start.v.retain(|_| k.next().is_some_and(|k| *k));
            start.x.retain(|x| within(x, 0.0));
            start.walls.retain(|w| within(&w.x, support));
            start.domain.0[..dim].copy_from_slice(&lo[..dim]);
            start.domain.1[..dim].copy_from_slice(&hi[..dim]);
        }
        let quality = start.quality;
        let mut solver = Solver::new(c, start, None)?;
        // (the shares of the loads by parts of the walls are for the runs
        // of the particles alone)
        solver.detail = None;
        solver.outside = Some(outside);
        Ok(Self {
            solver,
            dim,
            spacing: c.sph.spacing,
            walls: c.output.walls,
            quality,
        })
    }

    /// Goes on to the time `t` in the flow `around`.
    pub fn advance_to(&mut self, t: f64, around: &dyn Around) -> Result<(), Error> {
        let small = 1e-9 * (t - self.solver.time).abs();
        while t - self.solver.time > small {
            let left = t - self.solver.time;
            // no short last step
            let own = self.solver.limits.time_step();
            let most = if left > own && left < 2.0 * own {
                0.5 * left
            } else {
                left
            };
            self.solver.advance_within(most, Some(around))?;
        }
        self.solver.time = t;
        Ok(())
    }

    /// Time (s).
    pub fn time(&self) -> f64 {
        self.solver.time
    }

    /// Speed of sound of the run (m/s).
    pub fn sound_speed(&self) -> f64 {
        self.solver.c0
    }

    /// The numbers of the run.
    pub fn counts(&self) -> Counts {
        let [entered, left] = self.solver.outside.as_ref().map_or([0; 2], |o| o.passed);
        Counts {
            particles: self.solver.liquid.x.len(),
            steps: self.solver.step,
            entered,
            left,
            lost: self.solver.lost,
        }
    }

    /// Energies, loads and extent of the liquid.
    pub fn monitor(&mut self) -> Monitor {
        self.solver.monitor(0.0)
    }

    /// The particles, for a file.
    pub fn frame(&self) -> Frame {
        self.solver.frame(self.walls)
    }

    /// The share and the velocity of the liquid at points with the cell
    /// sizes `size`. The kernel sum of a flat surface is ½ on it; twice its
    /// slope there makes the surface as sharp as the particles are.
    pub fn onto(&self, points: &[[f64; 3]], size: &[f64]) -> Vec<Share> {
        let largest = size.iter().copied().fold(0.0, f64::max);
        let of = |cell: f64| self.spacing.max(0.75 * cell);
        let reach = 2.0 * of(largest);
        let l = &self.solver.liquid;
        let w = &self.solver.walls;
        let flat = |x: [f64; 3]| {
            if self.dim == 2 { [x[0], x[1], 0.0] } else { x }
        };
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for x in points {
            let x = flat(*x);
            for d in 0..3 {
                lo[d] = lo[d].min(x[d] - reach);
                hi[d] = hi[d].max(x[d] + reach);
            }
        }
        let Some(grid) = Grid::new(lo, hi, reach) else {
            return vec![Share::default(); points.len()];
        };
        // liquid and walls in one list
        let n = l.x.len();
        let ids: Vec<(u32, u32)> =
            l.x.iter()
                .chain(&w.x)
                .enumerate()
                .filter_map(|(k, x)| grid.bin(*x).map(|b| (k as u32, b as u32)))
                .collect();
        let bins: Vec<u32> = ids.iter().map(|i| i.1).collect();
        let (start, order) = grid.sort(&bins);
        points
            .par_iter()
            .zip(size)
            .map(|(x, s)| {
                let x = flat(*x);
                let k = Kernel::new(of(*s), self.dim);
                let (mut liquid, mut wall, mut v) = (0.0, 0.0, [0.0; 3]);
                let Some(cell) = grid.cell(x) else {
                    return Share::default();
                };
                for (c, _) in grid.around(cell) {
                    for q in start[c]..start[c + 1] {
                        let j = ids[order[q as usize] as usize].0 as usize;
                        let at = if j < n { l.x[j] } else { w.x[j - n] };
                        let r = [0, 1, 2].map(|d| x[d] - at[d]);
                        let r = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
                        if r >= 2.0 * k.h {
                            continue;
                        }
                        let f = k.w(r) * self.solver.volume;
                        if j < n {
                            liquid += f;
                            for d in 0..3 {
                                v[d] += f * l.v[j][d];
                            }
                        } else {
                            wall += f;
                        }
                    }
                }
                if liquid <= 0.0 {
                    return Share::default();
                }
                let share = liquid / (1.0 - wall).max(0.25);
                let sharp = (0.5 + 2.0 * (share - 0.5)).clamp(0.0, 1.0);
                Share {
                    liquid: sharp,
                    v: v.map(|v| v / liquid),
                }
            })
            .collect()
    }
}
