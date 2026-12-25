//! The reverse sweep of the residual: λ ↦ (∂R/∂q)ᵀ λ and (∂R/∂x)ᵀ λ.
//!
//! The forward chain of [`Model::evaluate`] is walked backwards. Each face
//! kernel has a small dense Jacobian by its local inputs, made by running
//! the same kernel on dual numbers ([`FaceBlock`], D221 option A), stored
//! or made again in every sweep. The cotangents of a face go to its cells
//! by a **gather** over the faces of each cell, never by a scatter, and a
//! value that a cell reads from a neighbour is gathered over the inverse
//! stencil (`mate`), so every number is summed in one fixed order (D31).
//!
//! The switches (upwind side, limiter selection, closed faces) are frozen
//! at the state, which is the derivative of the branch the residual takes.

use crate::model::{
    Fields, Inputs, Model, Selection, Vector, dot, each, map, reads_gradient,
};
use anyhow::{Result, ensure};
use foehncraft_core::Dual;
use foehncraft_kernels::flow as k;
use foehncraft_kernels::local::{self, PressureSide, Side};

/// Local inputs of the momentum block: ṁ, μ, u and ∇u of both sides, then
/// the limiters of both sides.
const MOMENTUM: usize = 26;
const MOMENTUM_LIMITED: usize = MOMENTUM + 6;
/// Local inputs of the flux block: ρ, u and ∇u of both sides, p, ∇p and D
/// of both sides, then the limiters.
const FLUX: usize = 35;
const FLUX_LIMITED: usize = FLUX + 6;
/// Outputs of the momentum block: F (3), the two parts of the diagonals.
const OUT: usize = 5;

/// The Jacobian blocks of one face by the values of its cells.
#[derive(Debug, Clone, Copy)]
pub struct FaceBlock {
    momentum: [[f64; MOMENTUM]; OUT],
    flux: [f64; FLUX],
}

/// The columns of the limiters, used only with a limiter.
#[derive(Debug, Clone, Copy)]
struct LimiterBlock {
    momentum: [[f64; 6]; OUT],
    flux: [f64; 6],
}

fn add3(a: &mut [f64; 3], b: &[f64; 3]) {
    for (a, b) in a.iter_mut().zip(b) {
        *a += b;
    }
}

/// Reads values and hands out the seeded variables one after another.
struct Seeder {
    next: usize,
}

impl Seeder {
    fn one<const N: usize>(&mut self, v: f64) -> Dual<N> {
        let d = Dual::variable(v, self.next);
        self.next += 1;
        d
    }
    fn three<const N: usize>(&mut self, v: [f64; 3]) -> [Dual<N>; 3] {
        v.map(|x| self.one(x))
    }
    fn nine<const N: usize>(&mut self, v: [[f64; 3]; 3]) -> [[Dual<N>; 3]; 3] {
        v.map(|x| self.three(x))
    }
}

/// `v` as a variable when the limiter columns are wanted (`N` holds them).
fn limiter<const N: usize>(s: &mut Seeder, v: [f64; 3], seeded: bool) -> [Dual<N>; 3] {
    if seeded {
        s.three(v)
    } else {
        v.map(Dual::constant)
    }
}

fn split<const N: usize, const A: usize>(d: &[f64; N]) -> ([f64; A], [f64; 6]) {
    let mut a = [0.0; A];
    let mut b = [0.0; 6];
    a.copy_from_slice(&d[..A]);
    for (x, y) in b.iter_mut().zip(&d[A..]) {
        *x = *y;
    }
    (a, b)
}

/// The cotangents of the local inputs of one face.
#[derive(Clone, Copy)]
struct FaceBar {
    m: f64,
    mu: f64,
    rho: f64,
    u: [[f64; 3]; 2],
    grad: [[[f64; 3]; 3]; 2],
    psi: [[f64; 3]; 2],
    p: [f64; 2],
    grad_p: [[f64; 3]; 2],
}

/// Cotangents of the fields between state and residual, for the direct
/// dependence of an objective on them.
#[derive(Debug, Clone, Default)]
pub struct Seeds {
    /// Of the boundary velocity.
    pub ub: Vec<[f64; 3]>,
    /// Of the boundary pressure.
    pub pb: Vec<f64>,
    /// Of the velocity gradient.
    pub grad_u: Vec<[[f64; 3]; 3]>,
    /// Of the pressure gradient.
    pub grad_p: Vec<[f64; 3]>,
    /// Of the state itself.
    pub q: Vector<f64>,
    /// Of the inputs themselves.
    pub x: Inputs<f64>,
}

impl Seeds {
    /// Zero cotangents for the model.
    pub fn zeros(model: &Model) -> Self {
        let (nc, nf) = (model.cells(), model.faces());
        let nb = nf - model.interior();
        Self {
            ub: vec![[0.0; 3]; nb],
            pb: vec![0.0; nb],
            grad_u: vec![[[0.0; 3]; 3]; nc],
            grad_p: vec![[0.0; 3]; nc],
            q: Vector::zeros(nc, nf),
            x: Inputs {
                rho: vec![0.0; nf],
                mu: vec![0.0; nf],
                ub: vec![[0.0; 3]; nb],
                pset: vec![0.0; nb],
                source: vec![[0.0; 3]; nc],
                sink: vec![0.0; nc],
                reference: 0.0,
            },
        }
    }
}

/// The residual linearised at a state: everything the reverse sweep needs.
pub struct Linearisation<'a> {
    /// The problem.
    pub model: &'a Model<'a>,
    /// The inputs.
    pub x: &'a Inputs<f64>,
    /// The state.
    pub q: &'a Vector<f64>,
    /// The fields at the state.
    pub fields: Fields<f64>,
    /// R at the state.
    pub residual: Vector<f64>,
    /// The entry of the same face in the list of the cell across, per
    /// cell-face entry (its own entry on a boundary face).
    mate: Vec<u32>,
    /// The entry of each boundary face in the list of its cell.
    entry: Vec<u32>,
    /// (I − M)⁻ᵀ of the cells with an extrapolated boundary pressure in
    /// their gradient, by cell.
    feedback: Vec<(u32, [[f64; 3]; 3])>,
    /// The selections of the limiter.
    selection: Vec<[Selection; 3]>,
    /// Per boundary face the derivatives of the boundary velocity by its
    /// prescribed value, ṁ, ρ, u_P and ∇u_P, and those of the boundary
    /// pressure by its prescribed value, ṁ, ρ, p_P and ∇p_P.
    boundary: Vec<([[f64; 17]; 3], [f64; 7])>,
    stored: Option<(Vec<FaceBlock>, Vec<LimiterBlock>)>,
}

impl<'a> Linearisation<'a> {
    /// Linearises R at (x, q); with `store` the face blocks are kept
    /// (about 1.3 kB per face), else made again in every sweep (about eight
    /// times slower, no memory). Both give the same bits.
    pub fn new(
        model: &'a Model<'a>,
        x: &'a Inputs<f64>,
        q: &'a Vector<f64>,
        store: bool,
    ) -> Result<Self> {
        model.check()?;
        let (fields, residual) = model.evaluate(x, q)?;
        ensure!(
            residual.p.iter().chain(&residual.m).all(|v| v.is_finite()),
            "the residual at the state of the adjoint is not finite"
        );
        let d = model.disc;
        let mut mate: Vec<u32> = (0..d.cell_faces.len() as u32).collect();
        let mut first = vec![u32::MAX; d.n_interior];
        let mut entry = vec![0; d.n_faces - d.n_interior];
        for c in 0..d.n_cells {
            for (e, f, _) in model.faces_of(c) {
                if f >= d.n_interior {
                    entry[f - d.n_interior] = e as u32;
                    continue;
                }
                if first[f] == u32::MAX {
                    first[f] = e as u32;
                } else {
                    mate[e] = first[f];
                    mate[first[f] as usize] = e as u32;
                }
            }
        }
        let mut feedback = Vec::new();
        let mut last = u32::MAX;
        let mut boundary_cells: Vec<u32> = d.owner[d.n_interior..].to_vec();
        boundary_cells.sort_unstable();
        for c in boundary_cells {
            if c == last {
                continue;
            }
            last = c;
            if let Some(a) = model.pressure_feedback(c as usize, |f| q.m[f])? {
                feedback.push((c, [0, 1, 2].map(|i| [0, 1, 2].map(|j: usize| a[j][i]))));
            }
        }
        let selection = if model.eps2.is_empty() {
            Vec::new()
        } else {
            map(d.n_cells, |c| {
                [0, 1, 2].map(|i| {
                    let g = fields.grad_u[c][i];
                    model.limiter(c, i, &q.u, &fields.ub, g).1
                })
            })
        };
        let mut lin = Self {
            model,
            x,
            q,
            fields,
            residual,
            mate,
            entry,
            feedback,
            selection,
            boundary: Vec::new(),
            stored: None,
        };
        lin.boundary = map(d.n_faces - d.n_interior, |fb| {
            (lin.velocity_rule(fb), lin.pressure_rule(fb))
        });
        if store {
            let (a, b): (Vec<_>, Vec<_>) =
                map(d.n_faces, |f| lin.block(f)).into_iter().unzip();
            lin.stored = Some((a, b.into_iter().flatten().collect()));
        }
        Ok(lin)
    }

    fn limited(&self) -> bool {
        !self.model.eps2.is_empty()
    }

    /// The blocks of face `f` at the state.
    fn block(&self, f: usize) -> (FaceBlock, Option<LimiterBlock>) {
        if self.limited() {
            let m = self.momentum_block::<MOMENTUM_LIMITED>(f);
            let x = self.flux_block::<FLUX_LIMITED>(f);
            let m = m.map(|r| split::<MOMENTUM_LIMITED, MOMENTUM>(&r));
            let (flux, flux_psi) = split::<FLUX_LIMITED, FLUX>(&x);
            (
                FaceBlock {
                    momentum: m.map(|r| r.0),
                    flux,
                },
                Some(LimiterBlock {
                    momentum: m.map(|r| r.1),
                    flux: flux_psi,
                }),
            )
        } else {
            (
                FaceBlock {
                    momentum: self.momentum_block::<MOMENTUM>(f),
                    flux: self.flux_block::<FLUX>(f),
                },
                None,
            )
        }
    }

    fn momentum_block<const N: usize>(&self, f: usize) -> [[f64; N]; OUT] {
        let (model, seeded) = (self.model, N > MOMENTUM);
        let (near, far) = model.sides(f, &self.q.u, &self.fields);
        let mut s = Seeder { next: 0 };
        let (m, mu) = (s.one::<N>(self.q.m[f]), s.one(self.x.mu[f]));
        let (un, uf) = (s.three(near.u), s.three(far.u));
        let (gn, gf) = (s.nine(near.grad), s.nine(far.grad));
        let near = Side {
            u: un,
            grad: gn,
            psi: limiter(&mut s, near.psi, seeded),
        };
        let far = Side {
            u: uf,
            grad: gf,
            psi: limiter(&mut s, far.psi, seeded),
        };
        let kind = model.kinds(f).1;
        let y = local::momentum(&model.face(f), &model.scheme, kind, m, mu, &near, &far);
        [y.flux[0], y.flux[1], y.flux[2], y.owner, y.neighbour].map(|v| v.d)
    }

    fn flux_block<const N: usize>(&self, f: usize) -> [f64; N] {
        let (model, seeded) = (self.model, N > FLUX);
        let a = &self.fields;
        let (near, far) = model.sides(f, &self.q.u, a);
        let (pn, pf) = model.pressure_sides(f, &self.q.p, &self.x.pset, a);
        let mut s = Seeder { next: 0 };
        let rho = s.one::<N>(self.x.rho[f]);
        let (un, uf) = (s.three(near.u), s.three(far.u));
        let (gn, gf) = (s.nine(near.grad), s.nine(far.grad));
        let (p0, p1) = (s.one(pn.p), s.one(pf.p));
        let (g0, g1) = (s.three(pn.grad), s.three(pf.grad));
        let (d0, d1) = (s.one(pn.d), s.one(pf.d));
        let near = Side {
            u: un,
            grad: gn,
            psi: limiter(&mut s, near.psi, seeded),
        };
        let far = Side {
            u: uf,
            grad: gf,
            psi: limiter(&mut s, far.psi, seeded),
        };
        let kinds = model.kinds(f);
        let m = local::mass_flux(
            &model.face(f),
            &model.scheme,
            kinds,
            rho,
            &near,
            &far,
            &PressureSide {
                p: p0,
                grad: g0,
                d: d0,
            },
            &PressureSide {
                p: p1,
                grad: g1,
                d: d1,
            },
        );
        // a closed face has ṁ* = 0 whatever its inputs
        k::close_backflow(kinds.0, m).0.d
    }

    /// The transposed products of the face with the cotangents of its
    /// momentum block and of ṁ*.
    fn face_bar(&self, f: usize, momentum: [f64; OUT], flux: f64) -> FaceBar {
        let made;
        let (b, l) = match &self.stored {
            Some((b, l)) => (&b[f], l.get(f)),
            None => {
                made = self.block(f);
                (&made.0, made.1.as_ref())
            }
        };
        let mut y = [0.0; MOMENTUM];
        for (row, w) in b.momentum.iter().zip(momentum) {
            for (y, a) in y.iter_mut().zip(row) {
                *y += a * w;
            }
        }
        let z = b.flux.map(|a| a * flux);
        let three = |v: &[f64], i: usize| [v[i], v[i + 1], v[i + 2]];
        let nine = |v: &[f64], i: usize| [three(v, i), three(v, i + 3), three(v, i + 6)];
        let sum3 = |a: [f64; 3], b: [f64; 3]| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
        let add9 = |a: [[f64; 3]; 3], b: [[f64; 3]; 3]| {
            [sum3(a[0], b[0]), sum3(a[1], b[1]), sum3(a[2], b[2])]
        };
        let mut psi = [[0.0; 3]; 2];
        if let Some(l) = l {
            let mut w6 = l.flux.map(|a| a * flux);
            for (row, w) in l.momentum.iter().zip(momentum) {
                for (y, a) in w6.iter_mut().zip(row) {
                    *y += a * w;
                }
            }
            psi = [three(&w6, 0), three(&w6, 3)];
        }
        FaceBar {
            m: y[0],
            mu: y[1],
            rho: z[0],
            u: [
                sum3(three(&y, 2), three(&z, 1)),
                sum3(three(&y, 5), three(&z, 4)),
            ],
            grad: [
                add9(nine(&y, 8), nine(&z, 7)),
                add9(nine(&y, 17), nine(&z, 16)),
            ],
            psi,
            p: [z[25], z[26]],
            grad_p: [three(&z, 27), three(&z, 30)],
        }
    }

    /// The part of the D columns of the flux block on side `side`.
    fn d_column(&self, f: usize, side: usize) -> f64 {
        match &self.stored {
            Some((b, _)) => b[f].flux[33 + side],
            None => self.block(f).0.flux[33 + side],
        }
    }

    /// (∂R/∂q)ᵀ λ and (∂R/∂x)ᵀ λ. With `seeds` the cotangents of the
    /// fields, the state and the inputs in it are added, so that with the
    /// partial derivatives of an objective the result is
    /// (∂L/∂q, ∂L/∂x) of the Lagrangian L = J + λᵀ R.
    pub fn pullback(
        &self,
        lambda: &Vector<f64>,
        seeds: Option<&Seeds>,
    ) -> (Vector<f64>, Inputs<f64>) {
        let (model, d) = (self.model, self.model.disc);
        let (nc, nf, ni) = (d.n_cells, d.n_faces, d.n_interior);
        let owner = |fb: usize| d.owner[ni + fb] as usize;
        let mut out = match seeds {
            Some(s) => s.clone(),
            None => Seeds::zeros(model),
        };
        // R_c of the reference cell is s (p − p₀)
        let row = |c: usize| match model.reference {
            Some((r, _)) if r == c => 0.0,
            _ => lambda.p[c],
        };
        if let Some((r, scale)) = model.reference {
            out.q.p[r] += scale * lambda.p[r];
            out.x.reference -= scale * lambda.p[r];
        }
        // ā_P from the flux block: D = V/a_P
        let diagonal: Vec<f64> = map(nc, |c| {
            let mut s = 0.0;
            for (_, f, nb) in model.faces_of(c) {
                s -= lambda.m[f] * self.d_column(f, usize::from(nb));
            }
            let a = self.fields.diagonal[c];
            -d.cell_volume[c] / (a * a) * s
        });
        let faces: Vec<FaceBar> = map(nf, |f| {
            let p = d.owner[f] as usize;
            let mut w = lambda.u[p].map(|v| -v);
            let mut far = 0.0;
            if f < ni {
                let n = d.neighbour[f] as usize;
                for i in 0..3 {
                    w[i] += lambda.u[n][i];
                }
                far = diagonal[n];
            }
            self.face_bar(f, [w[0], w[1], w[2], diagonal[p], far], -lambda.m[f])
        });
        each(&mut out.q.m, |f, m| {
            let mut a = faces[f].m + lambda.m[f] + row(d.owner[f] as usize);
            if f < ni {
                a -= row(d.neighbour[f] as usize);
            }
            *m += a;
        });
        each(&mut out.x.mu, |f, x| *x += faces[f].mu);
        each(&mut out.x.rho, |f, x| *x += faces[f].rho);
        for (fb, b) in faces[ni..].iter().enumerate() {
            for i in 0..3 {
                out.ub[fb][i] += b.u[1][i];
            }
            if model.flux_kind[fb] == k::FLUX_PRESSURE_NO_BACKFLOW {
                out.x.pset[fb] += b.p[1];
            } else {
                out.pb[fb] += b.p[1];
            }
        }
        struct Cell {
            u: [f64; 3],
            grad: [[f64; 3]; 3],
            psi: [f64; 3],
            p: f64,
            grad_p: [f64; 3],
        }
        let cells: Vec<Cell> = map(nc, |c| {
            let l = lambda.u[c];
            let v = d.cell_volume[c];
            let mut b = Cell {
                u: l.map(|x| -self.x.sink[c] * x),
                grad: [[0.0; 3]; 3],
                psi: [0.0; 3],
                p: 0.0,
                grad_p: l.map(|x| -v * x),
            };
            for (_, f, nb) in model.faces_of(c) {
                let (x, s) = (&faces[f], usize::from(nb));
                b.p += x.p[s];
                for i in 0..3 {
                    b.u[i] += x.u[s][i];
                    b.psi[i] += x.psi[s][i];
                    b.grad_p[i] += x.grad_p[s][i];
                    for j in 0..3 {
                        b.grad[i][j] += x.grad[s][i][j];
                    }
                }
            }
            b
        });
        each(&mut out.q.p, |c, p| *p += cells[c].p);
        each(&mut out.x.sink, |c, s| {
            *s += diagonal[c] - dot(self.q.u[c], lambda.u[c]);
        });
        each(&mut out.q.u, |c, u| add3(u, &cells[c].u));
        each(&mut out.x.source, |c, s| add3(s, &lambda.u[c]));
        each(&mut out.grad_p, |c, g| add3(g, &cells[c].grad_p));
        each(&mut out.grad_u, |c, g| {
            for (g, b) in g.iter_mut().zip(&cells[c].grad) {
                add3(g, b);
            }
        });
        if self.limited() {
            let bars: Vec<[f64; 3]> = cells.iter().map(|b| b.psi).collect();
            self.limiter_reverse(&bars, &mut out);
        }
        // the pressure side: extrapolated boundary values, the gradient,
        // then the values it read
        let nb = nf - ni;
        for fb in 0..nb {
            if model.extrapolates_pressure(fb, self.q.m[ni + fb]) {
                self.boundary_pressure_reverse(fb, &mut out);
            }
        }
        for (c, a) in &self.feedback {
            let g = &mut out.grad_p[*c as usize];
            *g = a.map(|row| dot(row, *g));
        }
        let read = |fb: usize| {
            model.p_mask[fb] == 0.0 && !model.extrapolates_pressure(fb, self.q.m[ni + fb])
        };
        let g = &out.grad_p;
        let p = map(nc, |c| {
            let mut s = 0.0;
            for (e, f, nb) in model.faces_of(c) {
                if f < ni {
                    let w = model.lsq_p.get(self.mate[e] as usize);
                    s += dot(w, g[model.across(f, nb)]);
                } else if !read(f - ni) {
                    continue;
                }
                s -= dot(model.lsq_p.get(e), g[c]);
            }
            s
        });
        each(&mut out.q.p, |c, x| *x += p[c]);
        for fb in (0..nb).filter(|&fb| read(fb)) {
            let w = model.lsq_p.get(self.entry[fb] as usize);
            out.pb[fb] += dot(w, out.grad_p[owner(fb)]);
        }
        for fb in 0..nb {
            if !model.extrapolates_pressure(fb, self.q.m[ni + fb]) {
                self.boundary_pressure_reverse(fb, &mut out);
            }
        }
        // the velocity side: the outlets, the gradient, the other faces
        for fb in 0..nb {
            if reads_gradient(model.ub_rule[fb]) {
                self.boundary_velocity_reverse(fb, &mut out);
            }
        }
        let g = &out.grad_u;
        let u: Vec<[f64; 3]> = map(nc, |c| {
            let mut s = [0.0; 3];
            for (e, f, nb) in model.faces_of(c) {
                if f < ni {
                    let w = d.lsq.get(self.mate[e] as usize);
                    let far = &g[model.across(f, nb)];
                    for i in 0..3 {
                        s[i] += dot(w, far[i]);
                    }
                } else if model.u_mask[f - ni] != 0.0 {
                    continue;
                }
                let w = d.lsq.get(e);
                for i in 0..3 {
                    s[i] -= dot(w, g[c][i]);
                }
            }
            s
        });
        each(&mut out.q.u, |c, x| add3(x, &u[c]));
        for fb in (0..nb).filter(|&fb| model.u_mask[fb] == 0.0) {
            let w = d.lsq.get(self.entry[fb] as usize);
            for i in 0..3 {
                out.ub[fb][i] += dot(w, out.grad_u[owner(fb)][i]);
            }
        }
        for fb in 0..nb {
            if !reads_gradient(model.ub_rule[fb]) {
                self.boundary_velocity_reverse(fb, &mut out);
            }
        }
        (out.q, out.x)
    }

    /// The reverse of the limiters from their cotangents `bar`: to the
    /// velocity of the cell, of the neighbour (or the boundary value) that
    /// sets the bound, and to the gradient.
    fn limiter_reverse(&self, bar: &[[f64; 3]], out: &mut Seeds) {
        let (model, d) = (self.model, self.model.disc);
        let ni = d.n_interior;
        let cells: Vec<([f64; 3], [[f64; 3]; 3])> = map(d.n_cells, |c| {
            let (mut u, mut g) = ([0.0; 3], [[0.0; 3]; 3]);
            let xc = d.cell_centroid.get(c);
            for i in 0..3 {
                let s = &self.selection[c][i];
                if s.bound != u32::MAX {
                    u[i] -= s.plus * bar[c][i];
                }
                if s.minus != 0.0 {
                    let (f, _) = foehncraft_kernels::unpack_face(d.cell_faces[s.face as usize]);
                    let x = d.face_centroid.get(f);
                    for j in 0..3 {
                        g[i][j] = s.minus * bar[c][i] * (x[j] - xc[j]);
                    }
                }
            }
            // the neighbours whose bound is this cell
            for (e, f, nb) in model.faces_of(c) {
                if f >= ni {
                    continue;
                }
                let n = model.across(f, nb);
                for i in 0..3 {
                    let s = &self.selection[n][i];
                    if s.bound == self.mate[e] {
                        u[i] += s.plus * bar[n][i];
                    }
                }
            }
            (u, g)
        });
        for (c, (u, g)) in cells.iter().enumerate() {
            for i in 0..3 {
                out.q.u[c][i] += u[i];
                for j in 0..3 {
                    out.grad_u[c][i][j] += g[i][j];
                }
            }
            for (e, f, _) in model.faces_of(c) {
                if f >= ni {
                    for i in 0..3 {
                        let s = &self.selection[c][i];
                        if s.bound == e as u32 {
                            out.ub[f - ni][i] += s.plus * bar[c][i];
                        }
                    }
                }
            }
        }
    }

    /// The derivatives of the boundary pressure of face `fb`.
    fn pressure_rule(&self, fb: usize) -> [f64; 7] {
        let model = self.model;
        let f = model.interior() + fb;
        let c = model.disc.owner[f] as usize;
        let mut s = Seeder { next: 0 };
        local::boundary_pressure::<Dual<7>>(
            &model.face(f),
            model.pb_rule[fb],
            s.one(self.x.pset[fb]),
            s.one(self.q.m[f]),
            s.one(self.x.rho[f]),
            s.one(self.q.p[c]),
            s.three(self.fields.grad_p[c]),
        )
        .d
    }

    /// The derivatives of the boundary velocity of face `fb`.
    fn velocity_rule(&self, fb: usize) -> [[f64; 17]; 3] {
        let model = self.model;
        let f = model.interior() + fb;
        let c = model.disc.owner[f] as usize;
        let mut s = Seeder { next: 0 };
        let set = s.three::<17>(self.x.ub[fb]);
        let (m, rho) = (s.one(self.q.m[f]), s.one(self.x.rho[f]));
        let side = Side {
            u: s.three(self.q.u[c]),
            grad: s.nine(self.fields.grad_u[c]),
            psi: [Dual::constant(1.0); 3],
        };
        model.boundary_velocity(fb, set, m, rho, &side).map(|y| y.d)
    }

    /// p̄_b of face `fb` to what its rule reads.
    fn boundary_pressure_reverse(&self, fb: usize, out: &mut Seeds) {
        let bar = std::mem::take(&mut out.pb[fb]);
        if bar == 0.0 {
            return;
        }
        let f = self.model.interior() + fb;
        let c = self.model.disc.owner[f] as usize;
        let y = &self.boundary[fb].1;
        out.x.pset[fb] += bar * y[0];
        out.q.m[f] += bar * y[1];
        out.x.rho[f] += bar * y[2];
        out.q.p[c] += bar * y[3];
        for j in 0..3 {
            out.grad_p[c][j] += bar * y[4 + j];
        }
    }

    /// ū_b of face `fb` to what its rule reads.
    fn boundary_velocity_reverse(&self, fb: usize, out: &mut Seeds) {
        let f = self.model.interior() + fb;
        let c = self.model.disc.owner[f] as usize;
        let bar = std::mem::take(&mut out.ub[fb]);
        if self.model.ub_rule[fb] == k::UB_FIXED {
            add3(&mut out.x.ub[fb], &bar);
            return;
        }
        for (y, b) in self.boundary[fb].0.iter().zip(bar) {
            out.q.m[f] += b * y[3];
            out.x.rho[f] += b * y[4];
            for i in 0..3 {
                out.x.ub[fb][i] += b * y[i];
                out.q.u[c][i] += b * y[5 + i];
                for j in 0..3 {
                    out.grad_u[c][i][j] += b * y[8 + 3 * i + j];
                }
            }
        }
    }

    /// (∂R/∂q) q̇ + (∂R/∂x) ẋ by one evaluation of R on dual numbers: the
    /// tangent product, which shares no derivative code with
    /// [`Self::pullback`].
    pub fn push(&self, qdot: &Vector<f64>, xdot: Option<&Inputs<f64>>) -> Result<Vector<f64>> {
        type D = Dual<1>;
        let q = self.q.zip(qdot, |a, b| D::new(a, [b]));
        let x = match xdot {
            Some(t) => self.x.zip(t, |a, b| D::new(a, [b])),
            None => self.x.convert(D::constant),
        };
        let (_, r) = self.model.evaluate(&x, &q)?;
        Ok(r.convert(|v| v.d[0]))
    }

    /// The fields along the direction (q̇, ẋ), for the tangent of an
    /// objective.
    pub fn push_fields(
        &self,
        qdot: &Vector<f64>,
        xdot: &Inputs<f64>,
    ) -> Result<Fields<Dual<1>>> {
        let q = self.q.zip(qdot, |a, b| Dual::new(a, [b]));
        let x = self.x.zip(xdot, |a, b| Dual::new(a, [b]));
        Ok(self.model.evaluate(&x, &q)?.0)
    }
}
