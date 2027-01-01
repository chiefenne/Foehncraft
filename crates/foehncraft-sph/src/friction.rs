//! The implicit viscous step (`sph.viscous = "implicit"`; step 42, PO3): the
//! viscosity of every particle from its law, and the velocities after the
//! friction of a time step by conjugate gradients.
//!
//! The forces of the step hold the viscous force of `"stress"` at the
//! velocities before it, with the viscosity of every particle from its law:
//! it is right for the shear at walls whatever the order of the particles.
//! Explicit, it would allow steps of ρ Δx²/μ only. So the change of the
//! velocities is damped by a viscous force of its own,
//!
//! ```text
//! (M/Δt + K(μ)) (v − vₙ) = F(vₙ),
//! ```
//!
//! with the friction along the pairs ([`foehncraft_kernels::sph::friction`])
//! as the matrix K, symmetric and never negative, a little larger than the
//! force it stands for. Where nothing changes any more the friction is that
//! of `"stress"` alone. An implicit viscous step of particles by conjugate
//! gradients is that of Zago et al. (2018, J. Comput. Phys. 375), the
//! friction that damps a change of the velocities the idea of semi-implicit
//! steps (Douglas & Dupont 1971). K is applied pair by pair, never stored;
//! the block of every particle on the diagonal is the preconditioner.

use crate::case::{Case, Material, ViscousSpec};
use crate::solve::{GRAIN, Load, Solver, dot, total};
use crate::{Error, codes};
use foehncraft_core::Real;
use foehncraft_kernels::plastics::ViscosityLaw;
use foehncraft_kernels::sph::{self, PairReal, View};
use rayon::prelude::*;

/// The forces that are left over, as a share of those that change the
/// velocities. What a step leaves over, the next one finds in its forces.
pub(crate) const TOLERANCE: f64 = 1e-2;
/// K over the friction along the pairs. On a square arrangement of particles
/// that gives a shear along the rows 13 % less than the stress; a change
/// that is damped less than by half of the force it causes would grow.
const MORE: f64 = 1.25;
/// The most iterations of a step.
const MOST: usize = 500;
/// The absolute pressure (Pa) at which a law is read: the pressure of the
/// particles is not that of the place, so a law does not follow it.
pub(crate) const PRESSURE: f64 = 101_325.0;

/// The viscosity of one fluid.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Viscosity {
    /// A number (Pa s).
    Fixed(f64),
    /// A law, at a temperature (K).
    Law(ViscosityLaw, f64),
}

impl Viscosity {
    pub(crate) fn of(m: &Material) -> Self {
        match &m.law {
            Some(l) => Self::Law(l.kernel(), m.temperature),
            None => Self::Fixed(m.viscosity),
        }
    }

    /// η (Pa s) at a shear rate (1/s).
    pub(crate) fn at(&self, rate: f64) -> f64 {
        match self {
            Self::Fixed(v) => *v,
            Self::Law(l, t) => l.viscosity(rate, *t, PRESSURE),
        }
    }

    /// The same law at the temperature of a particle, if it has one.
    fn warm(self, own: Option<&f64>) -> Self {
        match (self, own) {
            (Self::Law(l, _), Some(t)) => Self::Law(l, *t),
            _ => self,
        }
    }

    /// η and dτ/dγ̇ (Pa s) at a shear rate (1/s).
    fn both(&self, rate: f64) -> (f64, f64) {
        let eta = self.at(rate);
        let more = 1e-3;
        let next = self.at(rate * (1.0 + more));
        (eta, (next * (1.0 + more) - eta) / more)
    }
}

/// What the implicit step keeps.
#[derive(Debug, Clone)]
pub(crate) struct Friction<R> {
    /// The viscosities of the fluids.
    pub(crate) fluids: Vec<Viscosity>,
    /// Density and viscosity at 1/s of every fluid: with them the gradients
    /// weigh a neighbour of another fluid.
    plain: Vec<[R; 2]>,
    /// Density and viscosity of every particle.
    pub(crate) fluid: Vec<[R; 2]>,
    /// Its shear rate (1/s).
    pub(crate) rate: Vec<R>,
    /// The change of its velocity in the step, and its volume.
    change: Vec<[R; 4]>,
    /// Steps and iterations so far.
    pub(crate) steps: usize,
    pub(crate) iterations: usize,
}

/// `v` with the volumes of the particles as the fourth numbers.
fn packed<R: PairReal>(out: &mut Vec<[R; 4]>, v: &[[f64; 3]], volume: &[[R; 4]]) {
    (v.par_iter().zip(volume))
        .with_min_len(GRAIN)
        .map(|(v, w)| {
            [
                R::from_f64(v[0]),
                R::from_f64(v[1]),
                R::from_f64(v[2]),
                w[3],
            ]
        })
        .collect_into_vec(out);
}

fn rub<R: PairReal>(
    i: usize,
    p: &sph::Params<R>,
    s: &View<'_, R>,
    wall: impl FnMut(usize, [R; 3]),
) -> [f64; 3] {
    let f = if s.h.is_empty() {
        sph::friction::<R, true, false>(i, p, s, wall)
    } else {
        sph::friction::<R, true, true>(i, p, s, wall)
    };
    f.map(Real::to_f64)
}

impl<R: PairReal> Friction<R> {
    /// The implicit step of a case, if it asks for one.
    pub(crate) fn of(c: &Case) -> Option<Self> {
        (c.viscous() == ViscousSpec::Implicit && !crate::slip::slides(c)).then(|| {
            let m = c.materials();
            Self {
                fluids: m.iter().map(Viscosity::of).collect(),
                plain: (m.iter())
                    .map(|m| [R::from_f64(m.density), R::from_f64(m.viscosity)])
                    .collect(),
                fluid: Vec::new(),
                rate: Vec::new(),
                change: Vec::new(),
                steps: 0,
                iterations: 0,
            }
        })
    }

    fn laws(&self) -> bool {
        (self.fluids.iter()).any(|f| matches!(f, Viscosity::Law(..)))
    }
}

impl<R: PairReal> Solver<R> {
    /// The fluid of particle `i`.
    fn fluid_at(&self, i: usize) -> usize {
        self.liquid.kind.get(i).map_or(0, |k| usize::from(*k))
    }

    /// The rates of strain and the viscosity of every particle from the
    /// velocities of the view.
    pub(crate) fn thicken(&mut self) {
        let Some(mut f) = self.friction.take() else {
            return;
        };
        let n = self.liquid.x.len();
        (0..n)
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| f.plain[self.fluid_at(i)])
            .collect_into_vec(&mut f.fluid);
        let laws = f.laws();
        let several = !self.liquid.kind.is_empty();
        self.strain_pass(if several { &f.fluid } else { &[] }, laws);
        if laws {
            let mut strain = std::mem::take(&mut self.pack.strain);
            let (fluids, this) = (&f.fluids, &*self);
            (strain.as_chunks_mut::<2>().0.par_iter_mut())
                .zip(&mut f.fluid)
                .enumerate()
                .with_min_len(GRAIN)
                .map(|(i, (s, q))| {
                    let rate = sph::shear_rate(s);
                    let (eta, tangent) = fluids[this.fluid_at(i)]
                        .warm(this.liquid.t.get(i))
                        .both(rate.to_f64());
                    q[1] = R::from_f64(eta);
                    s[1][2] = sph::excess_force(q[1], R::from_f64(tangent), s[1][3]);
                    s[1][3] = R::ZERO;
                    rate
                })
                .collect_into_vec(&mut f.rate);
            self.pack.strain = strain;
        }
        self.friction = Some(f);
    }

    /// The viscosity (Pa s) and the shear rate (1/s) of every particle in the
    /// last step, for the particle files; empty without a law.
    pub(crate) fn thickness(&self) -> (Vec<f64>, Vec<f64>) {
        if let Some(s) = self.slip.as_ref().filter(|s| s.laws()) {
            return if s.rate.len() == self.liquid.x.len() {
                (s.thick.clone(), s.rate.clone())
            } else {
                let n = self.liquid.x.len();
                (vec![s.still(); n], vec![0.0; n])
            };
        }
        let Some(f) = self.friction.as_ref().filter(|f| f.laws()) else {
            return (Vec::new(), Vec::new());
        };
        let n = self.liquid.x.len();
        if f.rate.len() != n {
            // (before the first step)
            let still = |i| {
                f.fluids[self.fluid_at(i)]
                    .warm(self.liquid.t.get(i))
                    .at(0.0)
            };
            return ((0..n).map(still).collect(), vec![0.0; n]);
        }
        let mu = f.fluid.iter().map(|q| q[1].to_f64()).collect();
        (mu, f.rate.iter().map(|r| r.to_f64()).collect())
    }

    /// The acceleration over a step: that of the forces at vₙ goes in,
    /// (v − vₙ)/Δt comes out.
    pub(crate) fn rub(&mut self, dt: f64, accel: &mut [[f64; 3]]) -> Result<(), Error> {
        let Some(mut f) = self.friction.take() else {
            return Ok(());
        };
        let l = &self.liquid;
        let n = l.x.len();
        let p = &self.params;
        let mass = |i: usize| l.mass(i, self.mass);
        let held = |i: usize| l.nozzle.get(i).is_some_and(|k| *k > 0);
        let base = View {
            fluid: &f.fluid,
            ..self.view()
        };
        let over = |g: &(dyn Fn(usize) -> [f64; 3] + Sync)| -> Vec<[f64; 3]> {
            (0..n).into_par_iter().with_min_len(GRAIN).map(g).collect()
        };
        let mut r = over(&|i| {
            if held(i) {
                [0.0; 3]
            } else {
                accel[i].map(|a| mass(i) * a)
            }
        });
        let block: Vec<[f64; 6]> = (0..n)
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| {
                let b = if base.h.is_empty() {
                    sph::friction_block::<R, true, false>(i, p, &base)
                } else {
                    sph::friction_block::<R, true, true>(i, p, &base)
                };
                b.map(|v| MORE * v.to_f64())
            })
            .collect();
        let g = dot(self.gravity, self.gravity);
        // (a ten thousandth of the weight, and the last digits of the
        // velocities: liquid at rest has no forces to compare with)
        let least = 1e-8 * g + (1e-9 * self.c0 / dt).powi(2);
        let size = total(n, |i| mass(i).powi(2) * (dot(accel[i], accel[i]) + least));
        let goal = TOLERANCE.powi(2) * size;
        let mut change = vec![[0.0; 3]; n];
        let mut left = total(n, |i| dot(r[i], r[i]));
        let mut z = over(&|i| sph::block_solve(mass(i) / dt, &block[i], r[i]));
        let mut q = z.clone();
        let mut rz = total(n, |i| dot(r[i], z[i]));
        let mut trial = Vec::new();
        let mut it = 0;
        while left > goal && it < MOST {
            packed(&mut trial, &q, base.v);
            let view = View { v: &trial, ..base };
            let a = over(&|i| {
                if held(i) {
                    return [0.0; 3];
                }
                let k = rub(i, p, &view, |_, _| {});
                [0, 1, 2].map(|d| mass(i) / dt * q[i][d] + MORE * k[d])
            });
            let alpha = rz / total(n, |i| dot(q[i], a[i]));
            (change.par_iter_mut().zip(&mut r).zip(&mut z).enumerate())
                .with_min_len(GRAIN)
                .for_each(|(i, ((x, r), z))| {
                    for d in 0..3 {
                        x[d] += alpha * q[i][d];
                        r[d] -= alpha * a[i][d];
                    }
                    *z = sph::block_solve(mass(i) / dt, &block[i], *r);
                });
            left = total(n, |i| dot(r[i], r[i]));
            let next = total(n, |i| dot(r[i], z[i]));
            let beta = next / rz;
            rz = next;
            (q.par_iter_mut().zip(&z))
                .with_min_len(GRAIN)
                .for_each(|(q, z)| {
                    for d in 0..3 {
                        q[d] = z[d] + beta * q[d];
                    }
                });
            it += 1;
        }
        if !left.is_finite() {
            return Err(Error::new(
                codes::DIVERGED,
                format!(
                    "step {}, t = {:.4e} s: the implicit viscous step found no velocities",
                    self.step, self.time
                ),
            ));
        }
        packed(&mut f.change, &change, base.v);
        f.steps += 1;
        f.iterations += it;
        (accel.par_iter_mut().zip(&change))
            .with_min_len(GRAIN)
            .for_each(|(a, c)| *a = c.map(|v| v / dt));
        self.friction = Some(f);
        Ok(())
    }

    /// The loads on the walls of the friction that damps the change of the
    /// velocities in the last step: with them the momentum that the liquid
    /// loses is that which the walls get. Last their shares.
    pub(crate) fn friction_loads(&self) -> (Vec<Load>, Vec<f64>) {
        let nw = self.motions.len();
        let Some(f) =
            (self.friction.as_ref()).filter(|f| nw > 0 && f.change.len() == self.liquid.x.len())
        else {
            return (Vec::new(), Vec::new());
        };
        let width = self.share_width();
        let l = &self.liquid;
        let pivots: Vec<[f64; 3]> = self.motions.iter().map(|m| m.pivot_at(self.time)).collect();
        let view = View {
            v: &f.change,
            fluid: &f.fluid,
            ..self.view()
        };
        let n = l.x.len();
        let parts: Vec<(Vec<Load>, Vec<f64>)> = (0..n.div_ceil(GRAIN))
            .into_par_iter()
            .map(|k| {
                let mut out = vec![Load::default(); nw];
                let mut shares = vec![0.0; width];
                for i in k * GRAIN..((k + 1) * GRAIN).min(n) {
                    if self.ptr[2 * i + 1] == self.ptr[2 * i + 2] {
                        continue;
                    }
                    rub(i, &self.params, &view, |j, a| {
                        let f = a.map(|v| MORE * v.to_f64());
                        let face = sph::face_of(self.pack.wn[j], self.pack.wv[j]);
                        let on = (self.walls.wall[j], face);
                        self.rubbed((&mut out, &mut shares), &pivots, l.x[i], on, f);
                    });
                }
                (out, shares)
            })
            .collect();
        self.sum_of(&parts)
    }
}
