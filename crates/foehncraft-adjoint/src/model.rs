//! The steady residual R(q; x) of laminar flow of constant density as one
//! function, generic over the number type.
//!
//! ```text
//! R_u = (−∇p) V + S − s u − Σ_f ±F_f     momentum, per cell (N)
//! R_c = Σ_f ±ṁ_f                         continuity, per cell (kg/s)
//! R_ṁ = ṁ_f − ṁ*_f(u, p, ṁ)              face flux, per face (kg/s)
//! ```
//!
//! with the momentum flux F of the solver's scheme and ṁ* its Rhie–Chow
//! flux with D = V/a_P (the relaxation cancels at convergence, see
//! `foehncraft_flow::residual`: this R is that function at any α_u).
//!
//! **Boundary values.** The solver updates the boundary values and the
//! gradients in turn, so at convergence they satisfy each other. Written
//! as one function they form a chain: the boundary velocities that do not
//! read ∇u, then ∇u (the outlets, which extrapolate with ∇u, do not enter
//! it), then the outlets. The pressure gradient of a cell reads the
//! boundary pressure p_b = p_P + ∇p_P·r_b of its velocity inlets (and of
//! its walls with the Gauss gradient) and that reads the gradient: with
//! M = Σ_b w_b r_bᵀ over those faces, ∇p = A + M ∇p, which
//! [`Model::evaluate`] solves exactly per cell, ∇p = (I − M)⁻¹ A.

use anyhow::{Result, ensure};
use foehncraft_core::Real;
use foehncraft_fv::Discretisation;
use foehncraft_fv::disc::Soa3;
use foehncraft_kernels::flow as k;
use foehncraft_kernels::fv::venkat_psi;
use foehncraft_kernels::local::{self, Face, MomentumFlux, PressureSide, Scheme, Side};
use foehncraft_kernels::unpack_face;
use rayon::prelude::*;

/// Indices per parallel task.
pub(crate) const GRAIN: usize = 512;

/// `(0..n).map(f)` on the threads of the current pool, in order.
pub(crate) fn map<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
    if n < 2 * GRAIN {
        return (0..n).map(f).collect();
    }
    (0..n).into_par_iter().with_min_len(GRAIN).map(f).collect()
}

/// `f(i, &mut v[i])` for every entry on the threads of the current pool.
pub(crate) fn each<T: Send>(v: &mut [T], f: impl Fn(usize, &mut T) + Sync + Send) {
    if v.len() < 2 * GRAIN {
        v.iter_mut().enumerate().for_each(|(i, x)| f(i, x));
    } else {
        v.par_iter_mut()
            .with_min_len(GRAIN)
            .enumerate()
            .for_each(|(i, x)| f(i, x));
    }
}

/// A state (u, p, ṁ), or anything of its shape: a residual, a direction, a
/// cotangent.
#[derive(Debug, Clone, Default)]
pub struct Vector<T> {
    /// Velocity per cell (momentum rows of a residual).
    pub u: Vec<[T; 3]>,
    /// Pressure per cell (continuity rows).
    pub p: Vec<T>,
    /// Mass flux per face (flux rows).
    pub m: Vec<T>,
}

impl<T: Real> Vector<T> {
    /// Zeros for `cells` cells and `faces` faces.
    pub fn zeros(cells: usize, faces: usize) -> Self {
        Self {
            u: vec![[T::ZERO; 3]; cells],
            p: vec![T::ZERO; cells],
            m: vec![T::ZERO; faces],
        }
    }

    /// The vector with `f` applied to every entry.
    pub fn convert<S>(&self, f: impl Fn(T) -> S) -> Vector<S> {
        Vector {
            u: self.u.iter().map(|v| v.map(&f)).collect(),
            p: self.p.iter().map(|&v| f(v)).collect(),
            m: self.m.iter().map(|&v| f(v)).collect(),
        }
    }

    /// The vector of `f(a, b)` over the entries of `self` and `other`.
    pub fn zip<S: Real, R>(&self, other: &Vector<S>, f: impl Fn(T, S) -> R) -> Vector<R> {
        Vector {
            u: self
                .u
                .iter()
                .zip(&other.u)
                .map(|(a, b)| [f(a[0], b[0]), f(a[1], b[1]), f(a[2], b[2])])
                .collect(),
            p: self
                .p
                .iter()
                .zip(&other.p)
                .map(|(&a, &b)| f(a, b))
                .collect(),
            m: self
                .m
                .iter()
                .zip(&other.m)
                .map(|(&a, &b)| f(a, b))
                .collect(),
        }
    }
}

/// The inputs x of the residual that a derivative can be taken by: every
/// prescribed number of the equations, per face or cell. Of the same shape
/// is their cotangent, dJ/dx.
#[derive(Debug, Clone, Default)]
pub struct Inputs<T> {
    /// Density per face (kg/m³).
    pub rho: Vec<T>,
    /// Dynamic viscosity per face (Pa s).
    pub mu: Vec<T>,
    /// Prescribed velocity per boundary face (m/s).
    pub ub: Vec<[T; 3]>,
    /// Prescribed (static or total) pressure per boundary face (Pa).
    pub pset: Vec<T>,
    /// Momentum source per cell, integrated over the cell (N).
    pub source: Vec<[T; 3]>,
    /// Implicit sink s per cell (kg/s) of the Brinkman term −s u.
    pub sink: Vec<T>,
    /// The pressure of the reference cell (Pa; read only without a pressure
    /// boundary).
    pub reference: T,
}

impl<T: Real> Inputs<T> {
    /// The inputs with `f` applied to every entry.
    pub fn convert<S>(&self, f: impl Fn(T) -> S) -> Inputs<S> {
        Inputs {
            rho: self.rho.iter().map(|&v| f(v)).collect(),
            mu: self.mu.iter().map(|&v| f(v)).collect(),
            ub: self.ub.iter().map(|v| v.map(&f)).collect(),
            pset: self.pset.iter().map(|&v| f(v)).collect(),
            source: self.source.iter().map(|v| v.map(&f)).collect(),
            sink: self.sink.iter().map(|&v| f(v)).collect(),
            reference: f(self.reference),
        }
    }

    /// The inputs of `f(a, b)` over the entries of `self` and `other`.
    pub fn zip<S: Real, R>(&self, o: &Inputs<S>, f: impl Fn(T, S) -> R) -> Inputs<R> {
        let one = |a: &[T], b: &[S]| a.iter().zip(b).map(|(&a, &b)| f(a, b)).collect();
        let three = |a: &[[T; 3]], b: &[[S; 3]]| {
            a.iter()
                .zip(b)
                .map(|(a, b)| [f(a[0], b[0]), f(a[1], b[1]), f(a[2], b[2])])
                .collect()
        };
        Inputs {
            rho: one(&self.rho, &o.rho),
            mu: one(&self.mu, &o.mu),
            ub: three(&self.ub, &o.ub),
            pset: one(&self.pset, &o.pset),
            source: three(&self.source, &o.source),
            sink: one(&self.sink, &o.sink),
            reference: f(self.reference, o.reference),
        }
    }

    /// Σ over all entries of `self` times those of `other`, in stored
    /// order: the derivative along the direction `other` from a cotangent.
    pub fn dot(&self, o: &Inputs<T>) -> T {
        let mut s = self.reference * o.reference;
        for (a, b) in [
            (&self.rho, &o.rho),
            (&self.mu, &o.mu),
            (&self.pset, &o.pset),
            (&self.sink, &o.sink),
        ] {
            for (&x, &y) in a.iter().zip(b) {
                s += x * y;
            }
        }
        for (a, b) in [(&self.ub, &o.ub), (&self.source, &o.source)] {
            for (x, y) in a.iter().zip(b) {
                s += x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
            }
        }
        s
    }
}

/// What the residual computes on the way from the state: the boundary
/// values, the gradients, the limiters and D = V/a_P. Objectives read them.
#[derive(Debug, Clone, Default)]
pub struct Fields<T> {
    /// Velocity per boundary face.
    pub ub: Vec<[T; 3]>,
    /// Pressure per boundary face.
    pub pb: Vec<T>,
    /// Velocity gradient per cell, row i is ∇u_i.
    pub grad_u: Vec<[[T; 3]; 3]>,
    /// Pressure gradient per cell.
    pub grad_p: Vec<[T; 3]>,
    /// Limiter per cell and velocity component; empty: 1 everywhere.
    pub psi: Vec<[T; 3]>,
    /// Momentum diagonal a_P per cell (kg/s).
    pub diagonal: Vec<T>,
    /// The Rhie–Chow flux ṁ* per face.
    pub flux: Vec<T>,
}

/// The discrete problem: mesh, scheme, kinds of the boundary faces. It
/// borrows the arrays of the run.
#[derive(Debug, Clone)]
pub struct Model<'a> {
    /// Mesh, geometry and the least-squares weights of the velocity.
    pub disc: &'a Discretisation,
    /// The gradient weights of the pressure, per cell-face entry.
    pub lsq_p: &'a Soa3,
    /// Momentum kind per boundary face (`MOM_*`).
    pub mom_kind: &'a [u32],
    /// Flux kind per boundary face (`FLUX_*`).
    pub flux_kind: &'a [u32],
    /// Update rule of the boundary velocity (`UB_*`).
    pub ub_rule: &'a [u32],
    /// Update rule of the boundary pressure (`PB_*`).
    pub pb_rule: &'a [u32],
    /// 1 per boundary face that the velocity gradient does not read.
    pub u_mask: &'a [f64],
    /// 1 per boundary face that the pressure gradient does not read.
    pub p_mask: &'a [f64],
    /// The momentum and flux scheme.
    pub scheme: Scheme,
    /// ε² per cell of the Venkatakrishnan limiter; empty: no limiter.
    pub eps2: Vec<f64>,
    /// The cell that fixes the pressure level when no boundary does, and
    /// the scale (kg/s/Pa) of its row s (p − p₀), which takes the place of
    /// its (redundant) continuity row.
    pub reference: Option<(usize, f64)>,
}

/// Inverse of a 3×3 matrix; `None` when it is singular.
pub(crate) fn inverse3(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let c = |i: usize, j: usize| {
        let (a, b) = ((i + 1) % 3, (i + 2) % 3);
        let (d, e) = ((j + 1) % 3, (j + 2) % 3);
        m[a][d] * m[b][e] - m[a][e] * m[b][d]
    };
    let det = m[0][0] * c(0, 0) + m[0][1] * c(0, 1) + m[0][2] * c(0, 2);
    let size = m.iter().flatten().fold(0.0f64, |s, x| s.max(x.abs()));
    if !det.is_finite() || det.abs() <= 1e-10 * size * size * size {
        return None;
    }
    let mut out = [[0.0; 3]; 3];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = c(j, i) / det;
        }
    }
    Some(out)
}

pub(crate) fn dot<T: Real>(a: [T; 3], b: [T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn lift<T: Real>(a: [f64; 3]) -> [T; 3] {
    a.map(T::from_f64)
}

/// The rules of the boundary velocity that read the velocity gradient.
pub(crate) fn reads_gradient(rule: u32) -> bool {
    matches!(rule, k::UB_EXTRAPOLATE | k::UB_OUTLET | k::UB_NO_BACKFLOW)
}

/// The face and the bound that set the limiter of one velocity component
/// of a cell, with the derivatives of ψ by the allowed increment Δ₊ and by
/// the unlimited increment Δ₋.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Selection {
    /// Entry of the cell-face list whose value is the bound (`u32::MAX`:
    /// the cell itself).
    pub bound: u32,
    /// Entry of the face whose ψ is the smallest.
    pub face: u32,
    /// ∂ψ/∂Δ₊.
    pub plus: f64,
    /// ∂ψ/∂Δ₋.
    pub minus: f64,
}

impl Model<'_> {
    /// Cells.
    pub fn cells(&self) -> usize {
        self.disc.n_cells
    }

    /// Faces.
    pub fn faces(&self) -> usize {
        self.disc.n_faces
    }

    /// Interior faces; the boundary faces follow.
    pub fn interior(&self) -> usize {
        self.disc.n_interior
    }

    /// Checks that the arrays fit the mesh and that the problem is one the
    /// residual covers.
    pub fn check(&self) -> Result<()> {
        let d = self.disc;
        let nb = d.n_faces - d.n_interior;
        ensure!(
            d.n_halo == 0 && d.periodic == d.n_interior && d.turn.is_empty(),
            "the adjoint covers one rank and no periodic faces"
        );
        ensure!(
            [self.mom_kind, self.flux_kind, self.ub_rule, self.pb_rule]
                .iter()
                .all(|v| v.len() == nb)
                && self.u_mask.len() == nb
                && self.p_mask.len() == nb
                && self.lsq_p.len() == d.cell_faces.len()
                && (self.eps2.is_empty() || self.eps2.len() == d.n_cells)
                && self.reference.is_none_or(|(c, _)| c < d.n_cells),
            "the arrays of the adjoint model do not fit its mesh"
        );
        for fb in 0..nb {
            ensure!(
                self.ub_rule[fb] != k::UB_CONVECTIVE,
                "the adjoint does not cover convective outlets"
            );
            ensure!(
                !reads_gradient(self.ub_rule[fb]) || self.u_mask[fb] != 0.0,
                "boundary face {fb} extrapolates the velocity and enters its gradient"
            );
        }
        Ok(())
    }

    /// The geometry of face `f`.
    pub(crate) fn face(&self, f: usize) -> Face {
        let d = self.disc;
        let interior = f < d.n_interior;
        Face {
            area: d.face_area.get(f),
            centroid: d.face_centroid.get(f),
            k: d.k.get(f),
            dgeo: d.dgeo[f],
            weight: if interior { d.weight[f] } else { 1.0 },
            owner: d.cell_centroid.get(d.owner[f] as usize),
            neighbour: interior.then(|| d.cell_centroid.get(d.neighbour[f] as usize)),
        }
    }

    /// The faces of cell `c`: (entry of the list, face, seen from the
    /// neighbour side).
    pub(crate) fn faces_of(&self, c: usize) -> impl Iterator<Item = (usize, usize, bool)> + '_ {
        let d = self.disc;
        (d.cell_ptr[c] as usize..d.cell_ptr[c + 1] as usize).map(move |e| {
            let (f, nb) = unpack_face(d.cell_faces[e]);
            (e, f, nb)
        })
    }

    /// The cell on the other side of interior face `f`.
    pub(crate) fn across(&self, f: usize, seen_from_neighbour: bool) -> usize {
        if seen_from_neighbour {
            self.disc.owner[f] as usize
        } else {
            self.disc.neighbour[f] as usize
        }
    }

    /// True when the pressure of boundary face `fb` is extrapolated from
    /// its cell at the face flux `m`.
    pub(crate) fn extrapolates_pressure(&self, fb: usize, m: f64) -> bool {
        let r = self.pb_rule[fb];
        r == k::PB_EXTRAPOLATE
            || ((r == k::PB_NO_BACKFLOW || r == k::PB_TOTAL_NO_BACKFLOW) && m <= 0.0)
    }

    /// (I − M)⁻¹ of cell `c` (see the module documentation); `None` when
    /// no extrapolated boundary pressure enters its gradient. `m` are the
    /// face fluxes.
    pub(crate) fn pressure_feedback(
        &self,
        c: usize,
        m: impl Fn(usize) -> f64,
    ) -> Result<Option<[[f64; 3]; 3]>> {
        let d = self.disc;
        let mut a = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut any = false;
        for (e, f, _) in self.faces_of(c) {
            if f < d.n_interior {
                continue;
            }
            let fb = f - d.n_interior;
            if self.p_mask[fb] != 0.0 || !self.extrapolates_pressure(fb, m(f)) {
                continue;
            }
            any = true;
            let (w, x, y) = (
                self.lsq_p.get(e),
                d.face_centroid.get(f),
                d.cell_centroid.get(c),
            );
            for i in 0..3 {
                for j in 0..3 {
                    a[i][j] -= w[i] * (x[j] - y[j]);
                }
            }
        }
        if !any {
            return Ok(None);
        }
        let inv = inverse3(a);
        ensure!(
            inv.is_some(),
            "the pressure gradient of cell {c} is not determined by its neighbours"
        );
        Ok(inv)
    }

    /// The boundary velocity of face `fb` by its rule.
    pub(crate) fn boundary_velocity<T: Real>(
        &self,
        fb: usize,
        set: [T; 3],
        m: T,
        rho: T,
        owner: &Side<T>,
    ) -> [T; 3] {
        let f = self.disc.n_interior + fb;
        local::boundary_velocity(&self.face(f), self.ub_rule[fb], set, m, rho, owner)
    }

    /// The limiter of component `i` in cell `c` and what sets it
    /// ([`foehncraft_kernels::fv::venkat_limiter`] on this layout).
    pub(crate) fn limiter<T: Real>(
        &self,
        c: usize,
        i: usize,
        u: &[[T; 3]],
        ub: &[[T; 3]],
        grad: [T; 3],
    ) -> (T, Selection) {
        const OWN: u32 = u32::MAX;
        let d = self.disc;
        let uc = u[c][i];
        let (mut lo, mut hi, mut at_lo, mut at_hi) = (uc, uc, OWN, OWN);
        for (e, f, nb) in self.faces_of(c) {
            let v = if f < d.n_interior {
                u[self.across(f, nb)][i]
            } else if self.u_mask[f - d.n_interior] != 0.0 {
                continue;
            } else {
                ub[f - d.n_interior][i]
            };
            if v < lo {
                (lo, at_lo) = (v, e as u32);
            }
            if v > hi {
                (hi, at_hi) = (v, e as u32);
            }
        }
        let e2 = T::from_f64(self.eps2[c]);
        let xc = d.cell_centroid.get(c);
        let mut out = (T::ONE, Selection::default());
        for (e, f, _) in self.faces_of(c) {
            let x = d.face_centroid.get(f);
            let dm = dot(grad, lift([x[0] - xc[0], x[1] - xc[1], x[2] - xc[2]]));
            let (dp, bound) = if dm > T::ZERO {
                (hi - uc, at_hi)
            } else if dm < T::ZERO {
                (lo - uc, at_lo)
            } else {
                continue;
            };
            let psi = venkat_psi(dp, dm, e2);
            if psi < out.0 {
                type D = foehncraft_core::Dual<2>;
                let s = venkat_psi(
                    D::variable(dp.to_f64(), 0),
                    D::variable(dm.to_f64(), 1),
                    D::constant(self.eps2[c]),
                );
                out = (
                    psi,
                    Selection {
                        bound,
                        face: e as u32,
                        plus: s.d[0],
                        minus: s.d[1],
                    },
                );
            }
        }
        out
    }

    /// The velocity side of cell `c`.
    pub(crate) fn side<T: Real>(&self, c: usize, u: &[[T; 3]], a: &Fields<T>) -> Side<T> {
        Side {
            u: u[c],
            grad: a.grad_u[c],
            psi: a.psi.get(c).copied().unwrap_or([T::ONE; 3]),
        }
    }

    /// The two velocity sides of face `f`: on a boundary face the other
    /// side is the boundary velocity.
    pub(crate) fn sides<T: Real>(
        &self,
        f: usize,
        u: &[[T; 3]],
        a: &Fields<T>,
    ) -> (Side<T>, Side<T>) {
        let d = self.disc;
        let near = self.side(d.owner[f] as usize, u, a);
        let far = if f < d.n_interior {
            self.side(d.neighbour[f] as usize, u, a)
        } else {
            Side::velocity(a.ub[f - d.n_interior])
        };
        (near, far)
    }

    /// The two pressure sides of face `f` for the mass flux.
    pub(crate) fn pressure_sides<T: Real>(
        &self,
        f: usize,
        p: &[T],
        pset: &[T],
        a: &Fields<T>,
    ) -> (PressureSide<T>, PressureSide<T>) {
        let d = self.disc;
        let cell = |c: usize| PressureSide {
            p: p[c],
            grad: a.grad_p[c],
            d: T::from_f64(d.cell_volume[c]) / a.diagonal[c],
        };
        let near = cell(d.owner[f] as usize);
        let far = if f < d.n_interior {
            cell(d.neighbour[f] as usize)
        } else {
            let fb = f - d.n_interior;
            PressureSide {
                p: if self.flux_kind[fb] == k::FLUX_PRESSURE_NO_BACKFLOW {
                    pset[fb]
                } else {
                    a.pb[fb]
                },
                grad: [T::ZERO; 3],
                d: T::ZERO,
            }
        };
        (near, far)
    }

    /// Flux and momentum kinds of face `f` (0 on an interior face).
    pub(crate) fn kinds(&self, f: usize) -> (u32, u32) {
        match f.checked_sub(self.disc.n_interior) {
            Some(fb) => (self.flux_kind[fb], self.mom_kind[fb]),
            None => (0, 0),
        }
    }

    /// ∇u of cell `c` from the cell and boundary velocities.
    fn velocity_gradient<T: Real>(&self, c: usize, u: &[[T; 3]], ub: &[[T; 3]]) -> [[T; 3]; 3] {
        let d = self.disc;
        let mut g = [[T::ZERO; 3]; 3];
        for (e, f, nb) in self.faces_of(c) {
            let far = if f < d.n_interior {
                u[self.across(f, nb)]
            } else if self.u_mask[f - d.n_interior] != 0.0 {
                continue;
            } else {
                ub[f - d.n_interior]
            };
            let w = lift::<T>(d.lsq.get(e));
            for i in 0..3 {
                let du = far[i] - u[c][i];
                for j in 0..3 {
                    g[i][j] += w[j] * du;
                }
            }
        }
        g
    }

    /// ∇p of cell `c` from the cell pressures and the prescribed boundary
    /// pressures, with the extrapolated ones solved for.
    fn pressure_gradient<T: Real>(&self, c: usize, q: &Vector<T>, pb: &[T]) -> Result<[T; 3]> {
        let d = self.disc;
        let mut g = [T::ZERO; 3];
        for (e, f, nb) in self.faces_of(c) {
            let far = if f < d.n_interior {
                q.p[self.across(f, nb)]
            } else {
                let fb = f - d.n_interior;
                if self.p_mask[fb] != 0.0 || self.extrapolates_pressure(fb, q.m[f].to_f64()) {
                    continue;
                }
                pb[fb]
            };
            let w = lift::<T>(self.lsq_p.get(e));
            let dp = far - q.p[c];
            for j in 0..3 {
                g[j] += w[j] * dp;
            }
        }
        Ok(match self.pressure_feedback(c, |f| q.m[f].to_f64())? {
            Some(inv) => inv.map(|row| dot(lift(row), g)),
            None => g,
        })
    }

    /// R(q; x) and the fields it computes on the way.
    pub fn evaluate<T: Real>(
        &self,
        x: &Inputs<T>,
        q: &Vector<T>,
    ) -> Result<(Fields<T>, Vector<T>)> {
        let d = self.disc;
        let (nc, nf, ni) = (d.n_cells, d.n_faces, d.n_interior);
        let nb = nf - ni;
        ensure!(
            q.u.len() == nc
                && q.p.len() == nc
                && q.m.len() == nf
                && x.rho.len() == nf
                && x.mu.len() == nf
                && x.ub.len() == nb
                && x.pset.len() == nb
                && x.source.len() == nc
                && x.sink.len() == nc,
            "the state or the inputs do not fit the mesh of the adjoint model"
        );
        let mut a = Fields::<T>::default();
        let ub_of = |fb: usize, grad: [[T; 3]; 3]| {
            let side = Side {
                u: q.u[d.owner[ni + fb] as usize],
                grad,
                psi: [T::ONE; 3],
            };
            self.boundary_velocity(fb, x.ub[fb], q.m[ni + fb], x.rho[ni + fb], &side)
        };
        a.ub = map(nb, |fb| ub_of(fb, [[T::ZERO; 3]; 3]));
        a.grad_u = map(nc, |c| self.velocity_gradient(c, &q.u, &a.ub));
        for fb in (0..nb).filter(|&fb| reads_gradient(self.ub_rule[fb])) {
            a.ub[fb] = ub_of(fb, a.grad_u[d.owner[ni + fb] as usize]);
        }
        let pb_of = |fb: usize, g: [T; 3]| {
            let f = ni + fb;
            let p = q.p[d.owner[f] as usize];
            let rule = self.pb_rule[fb];
            local::boundary_pressure(&self.face(f), rule, x.pset[fb], q.m[f], x.rho[f], p, g)
        };
        // the prescribed ones; an extrapolated one is not read before it is
        // set below
        a.pb = map(nb, |fb| pb_of(fb, [T::ZERO; 3]));
        a.grad_p = map(nc, |c| self.pressure_gradient(c, q, &a.pb))
            .into_iter()
            .collect::<Result<_>>()?;
        a.pb = map(nb, |fb| pb_of(fb, a.grad_p[d.owner[ni + fb] as usize]));
        if !self.eps2.is_empty() {
            a.psi = map(nc, |c| {
                [0, 1, 2].map(|i| self.limiter(c, i, &q.u, &a.ub, a.grad_u[c][i]).0)
            });
        }
        let faces: Vec<MomentumFlux<T>> = map(nf, |f| {
            let (near, far) = self.sides(f, &q.u, &a);
            local::momentum(
                &self.face(f),
                &self.scheme,
                self.kinds(f).1,
                q.m[f],
                x.mu[f],
                &near,
                &far,
            )
        });
        let rows: Vec<([T; 3], T, T)> = map(nc, |c| {
            let v = T::from_f64(d.cell_volume[c]);
            let mut r =
                [0, 1, 2].map(|i| x.source[c][i] - a.grad_p[c][i] * v - x.sink[c] * q.u[c][i]);
            let (mut diagonal, mut net) = (x.sink[c], T::ZERO);
            for (_, f, nb) in self.faces_of(c) {
                let b = &faces[f];
                for i in 0..3 {
                    if nb {
                        r[i] += b.flux[i];
                    } else {
                        r[i] -= b.flux[i];
                    }
                }
                if nb {
                    diagonal += b.neighbour;
                    net -= q.m[f];
                } else {
                    diagonal += b.owner;
                    net += q.m[f];
                }
            }
            if let Some((cell, scale)) = self.reference
                && cell == c
            {
                net = T::from_f64(scale) * (q.p[c] - x.reference);
            }
            (r, diagonal, net)
        });
        a.diagonal = rows.iter().map(|r| r.1).collect();
        a.flux = map(nf, |f| {
            let (near, far) = self.sides(f, &q.u, &a);
            let (pn, pf) = self.pressure_sides(f, &q.p, &x.pset, &a);
            let kinds = self.kinds(f);
            let m = local::mass_flux(
                &self.face(f),
                &self.scheme,
                kinds,
                x.rho[f],
                &near,
                &far,
                &pn,
                &pf,
            );
            k::close_backflow(kinds.0, m).0
        });
        let r = Vector {
            u: rows.iter().map(|r| r.0).collect(),
            p: rows.iter().map(|r| r.2).collect(),
            m: q.m.iter().zip(&a.flux).map(|(&a, &b)| a - b).collect(),
        };
        Ok((a, r))
    }
}
