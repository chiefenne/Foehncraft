//! The numerics of a step of the explicit path: primitives, time step,
//! fluxes, update and reaction.

use super::STRONG;
use super::flux::{Cons, FIRST, NV, Prim, Side, THETA, flux, wall_pressure};
use super::gas::{Fractions, Gas};
use super::grid::{Face, Grad, Stencil};
use crate::chemistry::deflagration::{self, Deflagration, M_H2, M_H2O, M_O2};
use crate::chemistry::detonation::{self, Induction};
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_parallel::repro::par_exact_sum;
use rayon::prelude::*;

/// The gas outside an open boundary: at rest, in the state its cells had at
/// the start.
pub(super) type Outside = (Side, Prim);

/// The volumes of the cells while the mesh moves: straight in time from the
/// old position to the new one, as the sweep of every face is.
pub(super) struct Volumes<'a> {
    /// At the old position.
    pub old: &'a [f64],
    /// At the new one (the same slice on a fixed mesh).
    pub new: &'a [f64],
}

impl Volumes<'_> {
    /// The volume of the cell `c` after the share `s` of the way.
    #[inline(always)]
    fn at(&self, c: usize, s: f64) -> f64 {
        self.old[c] + s * (self.new[c] - self.old[c])
    }
}

/// The reaction of a run.
pub(super) struct Reaction {
    pub flame: Deflagration,
    /// The ignition delays and the excitation time.
    pub ignition: Option<(Induction, f64)>,
}

/// The state of one cell from its conserved variables: writes ρ, u, p, Y, θ
/// and returns (T, c); an error names what is not positive.
#[inline(always)]
fn cell_state(gas: &Gas, u: &Cons, q: &mut Prim, guess: f64) -> Result<(f64, f64), &'static str> {
    let r = u[0];
    if r.is_nan() || r <= 0.0 {
        return Err("the density");
    }
    let ri = 1.0 / r;
    q[0] = r;
    for k in 1..4 {
        q[k] = u[k] * ri;
    }
    let mut y: Fractions = std::array::from_fn(|k| (u[FIRST + k] * ri).max(0.0));
    let s = 1.0 / (y[0] + y[1] + y[2] + y[3]);
    for (k, y) in y.iter_mut().enumerate() {
        *y *= s;
        q[FIRST + k] = *y;
    }
    q[THETA] = u[THETA] * ri;
    let e = u[4] * ri - 0.5 * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    let (t, cv) = gas.temperature(&y, e, guess);
    if t.is_nan() || t <= 0.0 {
        return Err("the temperature");
    }
    let rg = gas.rgas(&y);
    q[4] = r * rg * t;
    Ok((t, gas.sound2(rg, cv, t).sqrt()))
}

/// The extent λ of H2 + ½ O2 → H2O at equilibrium of a cell of the density,
/// energy and elements of `u`, whose extent is `now` and temperature `t`:
/// λ = λ_eq(T(λ), p(λ)), by a damped iteration (the extent falls with T and
/// T rises with λ, so half steps close in on it).
#[inline(always)]
fn extent(
    gas: &Gas,
    table: &Induction,
    (u, q): (&Cons, &Prim),
    (mut t, x): (f64, f64),
    (jf, jo, jw): (usize, usize, usize),
    (full, now): (f64, f64),
) -> f64 {
    let e = u[4] / u[0] - 0.5 * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    let fresh: Fractions = std::array::from_fn(|k| q[FIRST + k]);
    let mut l = now;
    for _ in 0..5 {
        let d = (l - now) * full;
        let mut y = fresh;
        y[jf] -= d;
        y[jo] -= d * 0.5 * M_O2 / M_H2;
        y[jw] += d * M_H2O / M_H2;
        t = gas.temperature(&y, e, t).0;
        l = 0.5 * (l + table.extent(t, u[0] * gas.rgas(&y) * t, x));
    }
    l
}

/// The state of the gas and the work arrays of a step.
pub(super) struct Solver {
    pub gas: Gas,
    /// Kind of each boundary face.
    pub kind: Vec<Face>,
    pub outside: Vec<Outside>,
    /// Per interior face: the share that is open (empty: no seal).
    pub open: Vec<f64>,
    /// The interior faces of the seal.
    pub seal: Vec<usize>,
    /// The interior faces that are walls now (empty: no seal).
    pub closed: Vec<bool>,
    pub u: Vec<Cons>,
    pub q: Vec<Prim>,
    pub t: Vec<f64>,
    pub c: Vec<f64>,
    /// The progress of the flame, 0 fresh, 1 burnt (empty: no reaction).
    pub progress: Vec<f64>,
    // work arrays
    grad: Vec<Grad>,
    strong: Vec<bool>,
    pub f: Vec<Cons>,
    /// Per seal face the wall pressures of both sides, times the closed
    /// share.
    pub seal_p: Vec<(f64, f64)>,
}

fn not_positive(c: usize, x: [f64; 3], what: &str, time: f64) -> anyhow::Error {
    diag::err(Diagnostic::new(
        diag::CMP_NOT_POSITIVE,
        format!(
            "{what} of cell {c} at ({:.4}, {:.4}, {:.4}) m is not positive at t = {time:.6e} s \
             (explicit path): lower [compressible] courant, or look for a cell the moving mesh \
             folded",
            x[0], x[1], x[2]
        ),
    ))
}

impl Solver {
    /// The solver of `nc` cells and `nf` faces with the conserved variables
    /// `u`; the temperature search starts at `t`.
    pub fn new(
        gas: Gas,
        (kind, outside): (Vec<Face>, Vec<Outside>),
        u: Vec<Cons>,
        t: Vec<f64>,
        nf: usize,
    ) -> Self {
        let nc = u.len();
        Self {
            gas,
            kind,
            outside,
            open: Vec::new(),
            seal: Vec::new(),
            closed: Vec::new(),
            u,
            q: vec![[0.0; NV]; nc],
            t,
            c: vec![0.0; nc],
            progress: vec![0.0; nc],
            grad: vec![[[0.0; 3]; NV]; nc],
            strong: vec![false; nc],
            f: vec![[0.0; NV]; nf],
            seal_p: Vec::new(),
        }
    }

    /// Sets the share of each seal face that is open.
    pub fn set_seal(&mut self, faces: &[usize], share: f64, interior: usize) {
        if faces.is_empty() {
            return;
        }
        self.open.resize(interior, 1.0);
        self.closed.resize(interior, false);
        self.seal_p.resize(faces.len(), (0.0, 0.0));
        self.seal.clear();
        self.seal.extend_from_slice(faces);
        for &f in faces {
            self.open[f] = share;
            self.closed[f] = share <= 0.0;
        }
    }

    /// ρ, u, p, Y, θ, T and c of every cell from the conserved variables.
    pub fn primitives(&mut self, centroid: &[[f64; 3]], time: f64) -> Result<()> {
        let gas = &self.gas;
        let bad = self
            .u
            .par_iter()
            .zip(self.q.par_iter_mut())
            .zip(self.t.par_iter_mut().zip(self.c.par_iter_mut()))
            .with_min_len(512)
            .enumerate()
            .filter_map(|(i, ((u, q), (t, c)))| match cell_state(gas, u, q, *t) {
                Ok(s) => {
                    (*t, *c) = s;
                    None
                }
                Err(what) => Some((i, what)),
            })
            .min();
        match bad {
            Some((c, what)) => Err(not_positive(c, centroid[c], what, time)),
            None => Ok(()),
        }
    }

    /// The largest stable time step at the Courant number 1:
    /// V/(½ Σ_f (|u_n| + c) S_f) of the worst cell.
    pub fn time_scale(&self, mesh: &Mesh, geo: &Geometry, st: &Stencil) -> f64 {
        let ni = mesh.n_interior_faces();
        (0..mesh.n_cells)
            .into_par_iter()
            .with_min_len(512)
            .map(|c| {
                let q = &self.q[c];
                let mut s = 0.0;
                for (f, _) in mesh.cell_face_iter(c) {
                    if f >= ni && self.kind[f - ni] == Face::Skip {
                        continue;
                    }
                    let (n, a) = st.normal[f];
                    let un = q[1] * n[0] + q[2] * n[1] + q[3] * n[2];
                    s += (un.abs() + self.c[c]) * a;
                }
                2.0 * geo.cell_volume[c] / s
            })
            .reduce(|| f64::INFINITY, f64::min)
    }

    /// The fluxes of all faces through the areas of `st`. `w`: the normal
    /// speed of each face (empty: at rest).
    pub fn fluxes(&mut self, mesh: &Mesh, st: &Stencil, w: &[f64]) {
        let ni = mesh.n_interior_faces();
        let (gas, q, kind, outside) = (&self.gas, &self.q, &self.kind, &self.outside);
        let (closed, open) = (&self.closed, &self.open);
        let speed = |f: usize| if w.is_empty() { 0.0 } else { w[f] };
        let shut = |f: usize| !closed.is_empty() && closed[f];
        self.grad
            .par_iter_mut()
            .zip(self.strong.par_iter_mut())
            .with_min_len(256)
            .enumerate()
            .for_each(|(c, (g, s))| {
                let mut worst = 1.0f64;
                *g = st.gradient(
                    mesh,
                    q,
                    c,
                    |f, is_nb| {
                        if f < ni {
                            if shut(f) {
                                return None;
                            }
                            let o = if is_nb {
                                mesh.owner[f]
                            } else {
                                mesh.neighbour[f]
                            };
                            Some(q[o as usize])
                        } else {
                            match kind[f - ni] {
                                Face::Open(k) => Some(outside[k as usize].1),
                                _ => None,
                            }
                        }
                    },
                    speed,
                );
                for (f, is_nb) in mesh.cell_face_iter(c) {
                    if f < ni && !shut(f) {
                        let o = if is_nb {
                            mesh.owner[f]
                        } else {
                            mesh.neighbour[f]
                        };
                        let r = q[o as usize][4] / q[c][4];
                        worst = worst.max(r).max(1.0 / r);
                    }
                }
                *s = worst > STRONG;
            });
        let (grad, strong) = (&self.grad, &self.strong);
        self.f
            .par_iter_mut()
            .with_min_len(256)
            .enumerate()
            .for_each(|(f, out)| {
                let (n, a) = st.normal[f];
                let v = speed(f);
                let o = mesh.owner[f] as usize;
                let mut x = if f < ni {
                    if shut(f) {
                        [0.0; NV]
                    } else {
                        let b = mesh.neighbour[f] as usize;
                        let (l, r) = st.sides(f, &q[o], &q[b], &grad[o], &grad[b]);
                        flux(
                            &Side::new(gas, l),
                            &Side::new(gas, r),
                            n,
                            v,
                            strong[o] || strong[b],
                        )
                    }
                } else {
                    match kind[f - ni] {
                        Face::Skip | Face::Interior => [0.0; NV],
                        Face::Wall => {
                            let p = wall_pressure(&Side::new(gas, q[o]), n, v);
                            let mut x = [0.0; NV];
                            x[1] = p * n[0];
                            x[2] = p * n[1];
                            x[3] = p * n[2];
                            x[4] = p * v;
                            x
                        }
                        Face::Open(k) => flux(
                            &Side::new(gas, q[o]),
                            &outside[k as usize].0,
                            n,
                            v,
                            strong[o],
                        ),
                    }
                };
                let a = if f < ni && !open.is_empty() {
                    a * open[f]
                } else {
                    a
                };
                for x in &mut x {
                    *x *= a;
                }
                *out = x;
            });
        // the closed share of the seal: a wall on each side
        for (p, &f) in self.seal_p.iter_mut().zip(&self.seal) {
            let s = 1.0 - self.open[f];
            *p = (0.0, 0.0);
            if s > 0.0 {
                let (n, a) = st.normal[f];
                let v = if w.is_empty() { 0.0 } else { w[f] };
                let (l, r) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let m = [-n[0], -n[1], -n[2]];
                p.0 = s * a * wall_pressure(&Side::new(gas, q[l]), n, v);
                p.1 = s * a * wall_pressure(&Side::new(gas, q[r]), m, -v);
            }
        }
    }

    /// U ← (a U₀ V₀ + (1 − a) U V − (1 − a) Δt Σ F)/V₁ with the volumes of
    /// the sub-step: the stages of the Runge–Kutta scheme.
    /// `w`: the normal speed of each face, as in [`fluxes`](Self::fluxes).
    pub fn update(
        &mut self,
        mesh: &Mesh,
        (st, w): (&Stencil, &[f64]),
        base: Option<&[Cons]>,
        (vols, s0, s1): (&Volumes, f64, f64),
        dt: f64,
    ) {
        let f = &self.f;
        // the closed share of the seal, by cell
        let mut extra: std::collections::HashMap<usize, [f64; 4]> = Default::default();
        for (&(pl, pr), &s) in self.seal_p.iter().zip(&self.seal) {
            if pl == 0.0 && pr == 0.0 {
                continue;
            }
            let n = st.normal[s].0;
            let v = if w.is_empty() { 0.0 } else { w[s] };
            for (c, p) in [(mesh.owner[s], pl), (mesh.neighbour[s], -pr)] {
                let e = extra.entry(c as usize).or_default();
                for k in 0..3 {
                    e[k] += p * n[k];
                }
                e[3] += p * v;
            }
        }
        self.u
            .par_iter_mut()
            .with_min_len(512)
            .enumerate()
            .for_each(|(c, u)| {
                let mut r = [0.0; NV];
                for (f_, is_nb) in mesh.cell_face_iter(c) {
                    let x = &f[f_];
                    if is_nb {
                        for (r, x) in r.iter_mut().zip(x) {
                            *r -= x;
                        }
                    } else {
                        for (r, x) in r.iter_mut().zip(x) {
                            *r += x;
                        }
                    }
                }
                if let Some(e) = extra.get(&c) {
                    for k in 0..4 {
                        r[1 + k] += e[k];
                    }
                }
                let (v0, v1) = (vols.at(c, s0), vols.at(c, s1));
                let i = 1.0 / v1;
                match base {
                    // the first stage: from the old volume to the new one
                    None => {
                        for (u, r) in u.iter_mut().zip(&r) {
                            *u = (*u * v0 - dt * r) * i;
                        }
                    }
                    // the second: half the start, half a step from the
                    // first stage on the new volume
                    Some(b) => {
                        for ((u, r), b) in u.iter_mut().zip(&r).zip(&b[c]) {
                            *u = (0.5 * (b * v0 + *u * v1) - 0.5 * dt * r) * i;
                        }
                    }
                }
            });
    }

    /// The reaction over `dt` after the flow: the deflagration burns fuel at
    /// ρ_u S |∇c|, the induction progress θ of compressed fresh gas grows by
    /// dt/t_i, and gas whose induction is over burns within the excitation
    /// time. The mass and the total energy of a cell stay as they are.
    /// Writes the time `time` to `ignited` where a cell ignites by itself;
    /// returns the fuel burnt in gas the flame burns and in gas that has
    /// ignited by itself (kg, less what the equilibrium sets free again), and
    /// the cells that ignited.
    pub fn react(
        &mut self,
        (mesh, geo, st): (&Mesh, &Geometry, &Stencil),
        r: &Reaction,
        (time, dt): (f64, f64),
        ignited: &mut [f64],
    ) -> Result<(f64, f64, Vec<usize>)> {
        let (jf, jo, jw) = (r.flame.fuel, r.flame.oxygen, r.flame.water);
        let gas = &self.gas;
        self.q
            .par_iter()
            .zip(self.progress.par_iter_mut())
            .with_min_len(1024)
            .for_each(|(q, c)| {
                *c = deflagration::progress(q[FIRST + jf], q[FIRST + jo], q[FIRST + jw]);
            });
        let (progress, closed) = (&self.progress, &self.closed);
        let burn = |c: usize, u: &mut Cons, q: &mut Prim, t: &mut f64, a: &mut f64| {
            let (yf, yo, yw) = (q[FIRST + jf], q[FIRST + jo], q[FIRST + jw]);
            let (fu, ou, fb) = deflagration::fresh_and_burnt(yf, yo, yw);
            let room = (yf - fb).max(0.0);
            if fu - fb <= 1e-9 {
                return Ok((0.0, 0.0, false));
            }
            let grad = st.scalar_gradient(mesh, progress, closed, c);
            // the fresh gas of the cell: its elements unburnt, at the
            // pressure and the enthalpy of the cell (a flame burns at
            // constant enthalpy, whatever compressed or heated the gas)
            let mut y: Fractions = std::array::from_fn(|k| q[FIRST + k]);
            let (rho, p) = (q[0], q[4]);
            let mut tu = *t;
            if progress[c] > 0.0 {
                let h = gas.energy(&y, *t) + p / rho;
                (y[jf], y[jo], y[jw]) = (fu, ou, 0.0);
                tu = gas.temperature_of_enthalpy(&y, h, 0.5 * (*t + 300.0));
            }
            let mut flame = 0.0;
            if grad > 0.0 && tu > 0.0 {
                let s = r.flame.leading_speed(p, tu) * r.flame.wrinkling(geo.cell_centroid[c]);
                let rho_u = p / (gas.rgas(&y) * tu);
                flame =
                    (dt * rho_u * s * grad * (fu - fb) / rho).min(deflagration::STEP_SHARE * room);
            }
            let (mut own, mut start, mut by_itself) = (0.0, false, false);
            if let Some((ind, tau)) = &r.ignition {
                let mut theta = q[THETA];
                if theta < 1.0 {
                    theta += dt * ind.rate(tu, p, detonation::hydrogen_in_air(fu));
                    start = theta >= 1.0;
                    theta = theta.min(1.0);
                    u[THETA] = rho * theta;
                    // (as `cell_state` has it: a restart finds the same bits)
                    q[THETA] = u[THETA] * (1.0 / rho);
                }
                // gas that has burnt, by itself (round-off of the transport
                // keeps such a cell just below one) or by the flame, goes
                // to the extent of its equilibrium and follows it as it
                // cools
                by_itself = theta >= 1.0 - 1e-6;
                let full = fu - fb;
                let now = 1.0 - (room - flame) / full;
                if by_itself || now > 0.9 {
                    let x = detonation::hydrogen_in_air(fu);
                    let target = extent(gas, ind, (u, q), (*t, x), (jf, jo, jw), (full, now));
                    // (the front of a flame burns by its speed alone)
                    let target = if by_itself || now > 0.95 * target {
                        target
                    } else {
                        now
                    };
                    own = (target - now) * full * -(-dt / tau).exp_m1();
                }
            }
            let b = rho * (flame + own);
            if b != 0.0 {
                u[FIRST + jf] -= b;
                u[FIRST + jo] -= b * 0.5 * M_O2 / M_H2;
                u[FIRST + jw] += b * M_H2O / M_H2;
                (*t, *a) = cell_state(gas, u, q, *t)?;
            }
            let v = geo.cell_volume[c] * rho;
            let burnt = v * (flame + own);
            Ok(if by_itself {
                (0.0, burnt, start)
            } else {
                (burnt, 0.0, start)
            })
        };
        let out: Vec<Result<(f64, f64, bool), &'static str>> = self
            .u
            .par_iter_mut()
            .zip(self.q.par_iter_mut())
            .zip(self.t.par_iter_mut().zip(self.c.par_iter_mut()))
            .with_min_len(512)
            .enumerate()
            .map(|(c, ((u, q), (t, a)))| burn(c, u, q, t, a))
            .collect();
        let (mut by_flame, mut by_self) = (vec![0.0; out.len()], vec![0.0; out.len()]);
        let mut new = Vec::new();
        for (c, o) in out.into_iter().enumerate() {
            match o {
                Ok((a, b, start)) => {
                    (by_flame[c], by_self[c]) = (a, b);
                    if start && ignited[c] < 0.0 {
                        ignited[c] = time;
                        new.push(c);
                    }
                }
                Err(what) => return Err(not_positive(c, geo.cell_centroid[c], what, time)),
            }
        }
        Ok((par_exact_sum(&by_flame), par_exact_sum(&by_self), new))
    }
}
