//! A structure whose surface moves with a flow (stage MS6 of the moving
//! solids plan, L53): the structural side of the coupling.
//!
//! The structure is a structural case ([`crate::case::Case`]) with its
//! supports, clamp springs, contacts and own loads; the flow adds forces on
//! the points of its wet surface ([`crate::interface`]). One time step is
//! a [`Coupled::pass`] that may be repeated with other forces until the
//! coupling has converged, then [`Coupled::accept`].
//!
//! - **Dynamic** (default): generalised-α ([`crate::dynamics`]) with the
//!   time step of the flow, which may change from step to step.
//! - **Static**: K u = f of every step, without inertia: the end state of a
//!   coupled problem that comes to rest, or a structure much faster than
//!   the flow.
//!
//! **Motion of the points.** The flow needs the displacement, the velocity
//! and the acceleration of the wall. A pass of the coupling starts from a
//! displacement d of the points that is not yet the structure's. Its
//! acceleration is the one the time scheme of the structure would give it,
//! a = (d − H ũ)/(β Δt²) and v = H ṽ + γ Δt a with the Newmark predictors
//! ũ and ṽ, so at convergence, d = H u, flow and structure agree on all
//! three.
//!
//! **Energy.** Every step books the work of the flow and of the case's own
//! loads and contacts on the structure (the α-averaged force times the
//! displacement of the step, the force that enters the balance of
//! generalised-α), the kinetic and strain energy and what the damping
//! takes; the rest is that of the time scheme (its numerical damping and
//! the energy it holds in the acceleration), zero to round-off with ρ∞ = 1
//! after the first step, which is backward Euler.

use crate::added_mass::LowRank;
use crate::analysis::PIVOT_TOL;
use crate::case::{self, Built, Case, LoadGroup};
use crate::contact::{Contacts, StepCache};
use crate::dynamics::{GenAlpha, Rayleigh, State};
use crate::interface::Interface;
use crate::ldlt::Ldlt;
use crate::model::System;
use crate::sparse::dot;
use crate::{Error, codes};
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// The energy of the structure over the run (J).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Energy {
    /// Work of the flow on the structure.
    pub flow: f64,
    /// Work of the loads of the structural case.
    pub loads: f64,
    /// Work of the contact forces (energy stored in the penalty comes
    /// back with a negative sign).
    pub contact: f64,
    /// Kinetic energy now.
    pub kinetic: f64,
    /// Strain energy now (with the springs of clamps and mounts).
    pub strain: f64,
    /// Energy taken by the damping of the case.
    pub damped: f64,
}

impl Energy {
    /// What the work did not leave as energy or give to the damping: the
    /// numerical damping of the time scheme (J).
    pub fn numerical(&self) -> f64 {
        self.flow + self.loads + self.contact - self.kinetic - self.strain - self.damped
    }
}

/// The state that goes into a restart file.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Saved {
    t: f64,
    u: Vec<f64>,
    v: Vec<f64>,
    a: Vec<f64>,
    flow: Vec<f64>,
    contact: Vec<f64>,
    energy: Energy,
    moving: bool,
    first: bool,
}

/// The end of a pass, not accepted yet.
struct Trial {
    state: State,
    flow: Vec<f64>,
    contact: Vec<f64>,
    energy: Energy,
}

/// The structural side of a coupled run.
pub struct Coupled {
    /// The model with its names.
    pub built: Built,
    sys: Arc<System>,
    groups: Vec<LoadGroup>,
    histories: std::collections::BTreeMap<String, case::History>,
    damping: Rayleigh,
    rho_infinity: f64,
    dynamic: bool,
    contacts: Option<Contacts>,
    static_tolerance: f64,
    cache: StepCache,
    /// The integrator, and whether it is that of the first step.
    ga: Option<(GenAlpha<Arc<System>>, bool)>,
    stiffness: Option<Ldlt>,
    /// The points of the flow on the structure.
    pub interface: Interface,
    state: State,
    /// The force of the flow at the last level (free unknowns).
    flow: Vec<f64>,
    contact: Vec<f64>,
    energy: Energy,
    /// The structure has started to move.
    moving: bool,
    /// The next step is its first.
    first: bool,
    trial: Option<Trial>,
}

/// How the structure is marched.
#[derive(Debug, Clone, Copy)]
pub struct March {
    /// With inertia (generalised-α), or static.
    pub dynamic: bool,
    /// Spectral radius ρ∞ of generalised-α.
    pub rho_infinity: f64,
}

impl Coupled {
    /// The structure of `case` with the flow points `points`, at rest and
    /// undeformed at the time `t0`; `reach` as in [`Interface::new`]
    /// (default [`crate::interface::natural_reach`]).
    pub fn new(
        case: &Case,
        points: &[[f64; 3]],
        reach: Option<f64>,
        march: March,
        t0: f64,
    ) -> Result<Self, Error> {
        let bad = |m: &str| Err(Error::new(codes::CASE, m.to_string()));
        if case.solidification.is_some() {
            return bad("a structure in a flow cannot have a `[solidification]` table");
        }
        for (name, h) in &case.histories {
            h.check(name)?;
        }
        let built = case::build(case)?;
        if built.model.prescribed.iter().any(|p| p.1 != 0.0) {
            return bad("a structure in a flow cannot have prescribed displacements");
        }
        let sys = Arc::new(built.model.assemble());
        let groups = case::load_groups(case)?;
        let reach = reach.unwrap_or_else(|| crate::interface::natural_reach(&built.model));
        let interface = Interface::new(&built.model, &sys, points, reach)?;
        let tol = case.contact.tolerance * built.model.size();
        let contacts = if built.contacts.is_empty() {
            None
        } else {
            Some(Contacts::new(
                &built.model,
                &sys,
                built.contacts.clone(),
                case.contact.penalty,
                tol,
            )?)
        };
        let n = sys.free.len();
        let pairs = contacts.as_ref().map_or(0, |c| c.pairs.len());
        Ok(Self {
            damping: case.damping.rayleigh()?,
            histories: case.histories.clone(),
            built,
            sys,
            groups,
            rho_infinity: march.rho_infinity,
            dynamic: march.dynamic,
            contacts,
            static_tolerance: tol,
            cache: StepCache::default(),
            ga: None,
            stiffness: None,
            interface,
            state: State {
                t: t0,
                u: vec![0.0; n],
                v: vec![0.0; n],
                a: vec![0.0; n],
            },
            flow: vec![0.0; n],
            contact: vec![0.0; pairs],
            energy: Energy::default(),
            moving: false,
            first: false,
            trial: None,
        })
    }

    /// The loads of the structural case at the time `t`.
    fn own_loads(&self, t: f64) -> Vec<f64> {
        let mut f = vec![0.0; self.sys.free.len()];
        for (key, g) in &self.groups {
            let s = key.as_ref().map_or(1.0, |k| self.histories[k].at(t));
            for (a, b) in f.iter_mut().zip(g) {
                *a += s * b;
            }
        }
        f
    }

    /// The integrator of the step `dt`; the first step after the release
    /// is backward Euler ([`GenAlpha::first_step`]).
    fn integrator(&mut self, dt: f64) -> Result<(), Error> {
        let first = self.first;
        if self
            .ga
            .as_ref()
            .is_none_or(|(g, f)| g.dt() != dt || *f != first)
        {
            let ga = if first {
                GenAlpha::first_step(self.sys.clone(), self.damping, dt)?
            } else {
                GenAlpha::new(self.sys.clone(), self.damping, dt, self.rho_infinity)?
            };
            self.ga = Some((ga, first));
            // (the factor of the contact step is that of the step before)
            self.cache = StepCache::default();
        }
        Ok(())
    }

    /// Lets the structure go from rest with the next step. The
    /// acceleration of the start is not known: that of the balance without
    /// the fluid would be that of the dry structure, many times too large
    /// in a liquid, and would stay in the scheme as an oscillation from
    /// step to step. The first step does without it.
    pub fn release(&mut self) {
        self.moving = true;
        self.first = true;
        self.state.a.fill(0.0);
    }

    /// The structure moves (it has been released).
    pub fn moving(&self) -> bool {
        self.moving
    }

    /// Starts the step to `t1`: the first guess of the displacement of the
    /// points (constant acceleration; a static structure: where it is).
    pub fn begin(&mut self, t1: f64) -> Result<Vec<f64>, Error> {
        let dt = t1 - self.state.t;
        self.trial = None;
        if !self.dynamic || !self.moving {
            return Ok(self.displacement());
        }
        self.integrator(dt)?;
        let s = &self.state;
        let u: Vec<f64> = (0..s.u.len())
            .map(|i| s.u[i] + dt * s.v[i] + 0.5 * dt * dt * s.a[i])
            .collect();
        Ok(self.interface.displace(&u))
    }

    /// The displacement of the points now.
    pub fn displacement(&self) -> Vec<f64> {
        self.interface.displace(&self.state.u)
    }

    /// The velocity and the acceleration of the points at the end of the
    /// step to `t1` when their displacement there is `d`.
    pub fn kinematics(&self, d: &[f64], t1: f64) -> (Vec<f64>, Vec<f64>) {
        let dt = t1 - self.state.t;
        match &self.ga {
            Some((ga, _)) if self.dynamic && self.moving => {
                let (beta, gamma, _) = ga.coefficients();
                let (ut, vt) = ga.predictors(&self.state);
                let (hu, hv) = (self.interface.displace(&ut), self.interface.displace(&vt));
                let a: Vec<f64> = d
                    .iter()
                    .zip(&hu)
                    .map(|(d, u)| (d - u) / (beta * dt * dt))
                    .collect();
                let v = hv.iter().zip(&a).map(|(v, a)| v + gamma * dt * a).collect();
                (v, a)
            }
            _ => {
                let old = self.displacement();
                let v = d.iter().zip(&old).map(|(a, b)| (a - b) / dt).collect();
                (v, vec![0.0; d.len()])
            }
        }
    }

    /// One pass through the structure: the step to `t1` with the force
    /// `force` of the flow on the points at its end (N); returns the
    /// displacement of the points. Repeating it starts from the same state.
    pub fn pass(&mut self, t1: f64, force: &[f64]) -> Result<Vec<f64>, Error> {
        self.pass_in(t1, force, &[], &LowRank::default())
    }

    /// Whether a pass takes in what the flow answers to the motion
    /// ([`pass_in`](Self::pass_in)): a dynamic structure with contacts.
    pub fn takes_around(&self) -> bool {
        self.dynamic && self.contacts.is_some()
    }

    /// [`pass`](Self::pass) for the force that the flow gave at the wall's
    /// displacement `x`, with the change −A (d − x) of that force on the way
    /// to the new displacement d (`around`: the model of A on the points,
    /// [`crate::added_mass`]). At d = x it is the plain pass.
    pub fn pass_in(
        &mut self,
        t1: f64,
        force: &[f64],
        x: &[f64],
        around: &LowRank,
    ) -> Result<Vec<f64>, Error> {
        let flow = self.interface.collect(force, self.sys.free.len());
        self.solve(t1, flow, x, around)
    }

    /// The structure at `t1` with the force `flow` on its freedoms.
    fn solve(
        &mut self,
        t1: f64,
        flow: Vec<f64>,
        x: &[f64],
        around: &LowRank,
    ) -> Result<Vec<f64>, Error> {
        let n = self.sys.free.len();
        let dt = t1 - self.state.t;
        let (own0, own1) = (self.own_loads(self.state.t), self.own_loads(t1));
        let add =
            |a: &[f64], b: &[f64]| -> Vec<f64> { a.iter().zip(b).map(|(x, y)| x + y).collect() };
        let mut f1 = add(&own1, &flow);
        let on = |c: &[Vec<f64>]| c.iter().map(|b| self.interface.collect(b, n)).collect();
        let on = LowRank {
            u: on(&around.u),
            v: on(&around.v),
        };
        for (u, v) in on.u.iter().zip(&around.v) {
            let c = dot(v, x);
            f1.iter_mut().zip(u).for_each(|(f, u)| *f += c * u);
        }
        let mut contact = Vec::new();
        let (state, af) = if self.dynamic {
            self.integrator(dt)?;
            let (ga, _) = self
                .ga
                .as_ref()
                .ok_or_else(|| Error::new(codes::CASE, "no time step".into()))?;
            let f0 = add(&own0, &self.flow);
            let mut next = match &self.contacts {
                Some(c) => {
                    self.cache.set_last(&self.contact);
                    let (s, cs) = ga.step_contact_in(
                        &self.built.model,
                        c,
                        &mut self.cache,
                        &self.state,
                        (&f0, &f1),
                        &on,
                    )?;
                    contact = cs.force;
                    s
                }
                None => ga.step(&self.state, &f0, &f1),
            };
            next.t = t1;
            (next, ga.coefficients().2)
        } else {
            let u = match &self.contacts {
                Some(c) => {
                    let mut sys = (*self.sys).clone();
                    sys.f = f1;
                    let (u, cs, _) = crate::contact::solve_static(
                        &self.built.model,
                        &sys,
                        c,
                        self.static_tolerance,
                    )?;
                    contact = cs.force;
                    u
                }
                None => {
                    if self.stiffness.is_none() {
                        let k = Ldlt::factor(&self.sys.k, PIVOT_TOL).map_err(|z| {
                            Error::new(
                                codes::SINGULAR,
                                format!(
                                    "the stiffness is singular at {} (pivot {:.3e}): the \
                                     structure is free to move there; add a support or a clamp",
                                    crate::analysis::dof_name(
                                        &self.built.model,
                                        self.sys.free[z.index]
                                    ),
                                    z.pivot
                                ),
                            )
                        })?;
                        self.stiffness = Some(k);
                    }
                    self.stiffness
                        .as_ref()
                        .map(|k| k.solve(&f1))
                        .unwrap_or_default()
                }
            };
            let v = u
                .iter()
                .zip(&self.state.u)
                .map(|(a, b)| (a - b) / dt)
                .collect();
            (
                State {
                    t: t1,
                    u,
                    v,
                    a: vec![0.0; n],
                },
                // (a static path: the trapezoidal rule)
                0.5,
            )
        };
        let energy = self.book(&state, af, [&own0, &own1], &flow, &contact);
        let d = self.interface.displace(&state.u);
        self.trial = Some(Trial {
            state,
            flow,
            contact,
            energy,
        });
        Ok(d)
    }

    fn book(&self, s: &State, af: f64, own: [&[f64]; 2], flow: &[f64], contact: &[f64]) -> Energy {
        let du: Vec<f64> = s.u.iter().zip(&self.state.u).map(|(a, b)| a - b).collect();
        let work = |f0: &[f64], f1: &[f64]| (1.0 - af) * dot(f1, &du) + af * dot(f0, &du);
        let mut e = self.energy;
        e.flow += work(&self.flow, flow);
        e.loads += work(own[0], own[1]);
        if let Some(c) = &self.contacts {
            for (p, pr) in c.pairs.iter().enumerate() {
                let moved: f64 = pr
                    .terms
                    .iter()
                    .filter_map(|&(i, n)| i.map(|i| n * du[i]))
                    .sum();
                let f0 = self.contact.get(p).copied().unwrap_or(0.0);
                let f1 = contact.get(p).copied().unwrap_or(0.0);
                e.contact += ((1.0 - af) * f1 + af * f0) * moved;
            }
        }
        if self.dynamic {
            let (k, v) = s.energies(&self.sys);
            (e.kinetic, e.strain) = (k, v);
            // C v at the α-point times the displacement of the step
            let va: Vec<f64> =
                s.v.iter()
                    .zip(&self.state.v)
                    .map(|(a, b)| (1.0 - af) * a + af * b)
                    .collect();
            if self.damping.alpha != 0.0 {
                e.damped += self.damping.alpha * self.sys.m.form(&va, &du);
            }
            if self.damping.beta != 0.0 {
                e.damped += self.damping.beta * self.sys.k.form(&va, &du);
            }
        } else {
            e.strain = 0.5 * self.sys.k.form(&s.u, &s.u);
        }
        e
    }

    /// Takes the last pass as the end of the step.
    pub fn accept(&mut self) {
        if let Some(t) = self.trial.take() {
            self.state = t.state;
            self.flow = t.flow;
            self.contact = t.contact;
            self.energy = t.energy;
            self.first = false;
        }
    }

    /// Passes over a step to `t1` in which the structure is held.
    pub fn hold(&mut self, t1: f64) {
        self.state.t = t1;
    }

    /// The time of the state (s).
    pub fn time(&self) -> f64 {
        self.state.t
    }

    /// The number of free unknowns of the model.
    pub fn free_unknowns(&self) -> usize {
        self.sys.free.len()
    }

    /// The energies now.
    pub fn energy(&self) -> Energy {
        self.energy
    }

    /// The displacement of the named points of the case, in the order of
    /// `built.points`.
    pub fn named_points(&self) -> Vec<[f64; 3]> {
        let at = |d: usize| self.sys.map[d].map_or(0.0, |i| self.state.u[i]);
        self.built
            .points
            .values()
            .map(|&n| std::array::from_fn(|k| at(crate::model::DOFS * n + k)))
            .collect()
    }

    /// The displacement of every unknown of the model.
    pub fn unknowns(&self) -> Vec<f64> {
        self.sys.expand_zero(&self.state.u)
    }

    /// The contact planes: name, force (N) and nodes that touch.
    pub fn contact_planes(&self) -> Vec<(String, f64, usize)> {
        let Some(c) = &self.contacts else {
            return Vec::new();
        };
        let mut out: Vec<(String, f64, usize)> =
            c.planes.iter().map(|p| (p.name.clone(), 0.0, 0)).collect();
        for (p, f) in c.pairs.iter().zip(&self.contact) {
            if *f > 0.0 {
                out[p.plane].1 += f;
                out[p.plane].2 += 1;
            }
        }
        out
    }

    /// Which pairs touch: a change of it is a change of the coupling.
    pub fn touching(&self) -> Vec<bool> {
        self.contact.iter().map(|f| *f > 0.0).collect()
    }

    /// Which pairs touch in the last pass of a step that is not done yet.
    pub fn touching_in_pass(&self) -> Vec<bool> {
        let contact = self.trial.as_ref().map_or(&self.contact, |t| &t.contact);
        contact.iter().map(|f| *f > 0.0).collect()
    }

    /// The state for a restart file.
    pub fn save(&self) -> Saved {
        Saved {
            t: self.state.t,
            u: self.state.u.clone(),
            v: self.state.v.clone(),
            a: self.state.a.clone(),
            flow: self.flow.clone(),
            contact: self.contact.clone(),
            energy: self.energy,
            moving: self.moving,
            first: self.first,
        }
    }

    /// Takes the state of a restart file; an error when it is that of
    /// another model.
    pub fn restore(&mut self, s: Saved) -> Result<(), Error> {
        let n = self.sys.free.len();
        if [&s.u, &s.v, &s.a, &s.flow].iter().any(|x| x.len() != n)
            || s.contact.len() != self.contact.len()
        {
            return Err(Error::new(
                codes::CASE,
                format!(
                    "the restart file holds a structure of {} free unknowns, the case has {n}",
                    s.u.len()
                ),
            ));
        }
        self.state = State {
            t: s.t,
            u: s.u,
            v: s.v,
            a: s.a,
        };
        self.flow = s.flow;
        self.contact = s.contact;
        self.energy = s.energy;
        self.moving = s.moving;
        self.first = s.first;
        self.trial = None;
        Ok(())
    }
}
