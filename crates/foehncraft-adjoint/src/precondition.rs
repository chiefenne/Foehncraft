//! The SIMPLE-type preconditioner of the linearised residual and its exact
//! transpose.
//!
//! With the first-order momentum matrix A (from the face coefficients of
//! the state), the flux of the cell velocities H u = ρ ū·S, the net outflow
//! B ṁ and the pressure conductances c_f = ρ D̂_f |S|²/(d·S) the forward
//! preconditioner solves J δ ≈ r by one SIMPLE step (Patankar & Spalding
//! 1972; as a preconditioner Elman, Howle, Shadid, Shuttleworth & Tuminaro
//! 2008):
//!
//! ```text
//! a  = −A⁻¹ r_u            momentum with the old pressure
//! g  = r_ṁ + H a           its face fluxes
//! δp = S⁻¹ (r_c − B g)     S = B c Bᵀ, the pressure Laplacian
//! δu = a − D̂ ∇δp
//! δṁ = g + c Bᵀ δp
//! ```
//!
//! That is a product of simple linear maps, so its transpose is the same
//! maps transposed in reverse order: first the pressure, then the momentum
//! with Aᵀ. The momentum matrix is shifted by a pseudo-time term
//! (1 − α)/α a_P, which bounds D̂ = V/(a_P/α − Σ|a_N|) (Van Doormaal &
//! Raithby 1984) and keeps the multigrid cycles contracting; the shift is
//! in the preconditioner only, the solution does not know it.
//!
//! The inner solves are rough on purpose: one multigrid cycle for the
//! momentum and a pressure residual of 0.3 took as many outer iterations as
//! exact ones on every flow tried (bends at Re 4 to 290 in 2D, one in 3D, a
//! duct of tetrahedra, a cavity of polygons), and α = 0.9 took the fewest or
//! near it, 100 to 280 iterations to 10⁻¹⁰.

use crate::krylov;
use crate::model::{Inputs, Model, Vector, dot, map};
use crate::reverse::Linearisation;
use anyhow::Result;
use foehncraft_fv::amg::reduction::{self, ReductionSettings};
use foehncraft_fv::amg::{AmgSettings, Csr, setup};
use foehncraft_kernels::flow as k;

/// The settings of the preconditioner.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// α of the pseudo-time shift (1: none).
    pub alpha: f64,
    /// Reduction cycles per momentum solve.
    pub momentum_cycles: usize,
    /// Tolerance of the conjugate gradients of the pressure solve.
    pub pressure_tolerance: f64,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            alpha: 0.9,
            momentum_cycles: 1,
            pressure_tolerance: 0.3,
        }
    }
}

/// The preconditioner at a state.
pub struct Simple<'a> {
    model: &'a Model<'a>,
    settings: Settings,
    a: setup::Hierarchy,
    at: setup::Hierarchy,
    s: setup::Hierarchy,
    /// D̂ per cell.
    d: Vec<f64>,
    /// c_f per face.
    c: Vec<f64>,
    rho: Vec<f64>,
    /// Boundary faces whose velocity follows the cell.
    follows: Vec<bool>,
}

impl<'a> Simple<'a> {
    /// The matrices and hierarchies at the state of `lin`.
    pub fn new(lin: &Linearisation<'a>, settings: Settings) -> Result<Self> {
        let model = lin.model;
        let d = model.disc;
        let (nc, ni) = (d.n_cells, d.n_interior);
        let conv = model.scheme.convection;
        let x: &Inputs<f64> = lin.x;
        // the implicit coefficients of `momentum_face`: first-order upwind
        // and the orthogonal diffusion
        let coefficient = |f: usize, nb: bool| {
            let m = conv * lin.q.m[f];
            let dd = x.mu[f] * d.dgeo[f];
            if nb {
                -m.max(0.0) - dd
            } else {
                m.min(0.0) - dd
            }
        };
        let mut dc = vec![0.0; nc];
        let mut rows: Vec<Vec<(u32, f64)>> = Vec::with_capacity(nc);
        for c in 0..nc {
            let diag = lin.fields.diagonal[c] / settings.alpha;
            let mut off = 0.0;
            let mut row = vec![(c as u32, 0.0)];
            for (_, f, nb) in model.faces_of(c) {
                if f < ni {
                    let a = coefficient(f, nb);
                    off += a;
                    row.push((model.across(f, nb) as u32, a));
                }
            }
            row[0].1 = diag;
            dc[c] = d.cell_volume[c] / (diag + off).max(1e-3 * diag);
            rows.push(row);
        }
        let a = Csr::from_rows(nc, rows);
        let at = a.transpose();
        let c: Vec<f64> = (0..d.n_faces)
            .map(|f| {
                let p = d.owner[f] as usize;
                let dh = if f < ni {
                    let w = d.weight[f];
                    w * dc[p] + (1.0 - w) * dc[d.neighbour[f] as usize]
                } else if model.flux_kind[f - ni] == k::FLUX_FIXED {
                    0.0
                } else if model.flux_kind[f - ni] == k::FLUX_PRESSURE_NO_BACKFLOW
                    && lin.fields.flux[f] == 0.0
                {
                    0.0
                } else {
                    dc[p]
                };
                x.rho[f] * dh * d.dgeo[f]
            })
            .collect();
        let rows = (0..nc)
            .map(|i| {
                let mut row = vec![(i as u32, 0.0)];
                let mut diag = 0.0;
                for (_, f, nb) in model.faces_of(i) {
                    diag += c[f];
                    if f < ni {
                        row.push((model.across(f, nb) as u32, -c[f]));
                    }
                }
                if let Some((r, _)) = model.reference
                    && r == i
                {
                    diag *= 2.0;
                }
                row[0].1 = diag;
                row
            })
            .collect();
        let reduction = ReductionSettings::default();
        Ok(Self {
            model,
            settings,
            a: reduction::build(a, &reduction)?,
            at: reduction::build(at, &reduction)?,
            s: setup::build(Csr::from_rows(nc, rows), &AmgSettings::default())?,
            d: dc,
            c,
            rho: x.rho.clone(),
            follows: (0..d.n_faces - ni)
                .map(|fb| model.mom_kind[fb] == k::MOM_OUTFLOW)
                .collect(),
        })
    }

    /// x ≈ A⁻¹ b by a few multigrid cycles.
    fn cycles(h: &setup::Hierarchy, b: &[f64], cycles: usize) -> Vec<f64> {
        let mut x = reduction::host_cycle(h, b);
        for _ in 1..cycles {
            let Some(l) = h.levels.first() else {
                return x;
            };
            let mut r = l.a.spmv(&x);
            for (r, b) in r.iter_mut().zip(b) {
                *r = b - *r;
            }
            let e = reduction::host_cycle(h, &r);
            krylov::axpy(1.0, &e, &mut x);
        }
        x
    }

    fn momentum(&self, h: &setup::Hierarchy, b: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let mut out = vec![[0.0; 3]; b.len()];
        for i in 0..3 {
            let bi: Vec<f64> = b.iter().map(|v| v[i]).collect();
            if bi.iter().all(|&v| v == 0.0) {
                continue;
            }
            let x = Self::cycles(h, &bi, self.settings.momentum_cycles);
            for (o, x) in out.iter_mut().zip(x) {
                o[i] = x;
            }
        }
        out
    }

    /// x ≈ S⁻¹ b by conjugate gradients with one V-cycle.
    fn pressure(&self, b: &[f64]) -> Vec<f64> {
        let s = &self.s;
        let Some(level) = s.levels.first() else {
            return reduction::host_cycle(s, b);
        };
        let size = krylov::norm(b);
        let mut x = vec![0.0; b.len()];
        if size == 0.0 {
            return x;
        }
        let mut r = b.to_vec();
        let mut z = reduction::host_cycle(s, &r);
        let mut p = z.clone();
        let mut rz = krylov::dot(&r, &z);
        for _ in 0..30 {
            let ap = level.a.spmv(&p);
            let a = rz / krylov::dot(&p, &ap);
            if !a.is_finite() {
                break;
            }
            krylov::axpy(a, &p, &mut x);
            krylov::axpy(-a, &ap, &mut r);
            if krylov::norm(&r) <= self.settings.pressure_tolerance * size {
                break;
            }
            z = reduction::host_cycle(s, &r);
            let new = krylov::dot(&r, &z);
            let beta = new / rz;
            rz = new;
            for (p, z) in p.iter_mut().zip(&z) {
                *p = z + beta * *p;
            }
        }
        x
    }

    /// (B g)_c, the net outflow.
    fn outflow(&self, g: &[f64]) -> Vec<f64> {
        map(self.model.cells(), |c| {
            self.model
                .faces_of(c)
                .map(|(_, f, nb)| if nb { -g[f] } else { g[f] })
                .sum()
        })
    }

    /// (Bᵀ p)_f = p_P − p_N.
    fn difference(&self, p: &[f64]) -> Vec<f64> {
        let d = self.model.disc;
        map(d.n_faces, |f| {
            let a = p[d.owner[f] as usize];
            if f < d.n_interior {
                a - p[d.neighbour[f] as usize]
            } else {
                a
            }
        })
    }

    /// The weight of the cell velocity in the flux of face `f` seen from
    /// the owner or the neighbour side.
    fn weight(&self, f: usize, nb: bool) -> f64 {
        let d = self.model.disc;
        if f >= d.n_interior {
            f64::from(self.follows[f - d.n_interior])
        } else if nb {
            1.0 - d.weight[f]
        } else {
            d.weight[f]
        }
    }

    /// (D̂ ∇p) per cell, with the Gauss gradient of the interpolated face
    /// values.
    fn velocity_of(&self, p: &[f64]) -> Vec<[f64; 3]> {
        let d = self.model.disc;
        map(d.n_cells, |c| {
            let mut g = [0.0; 3];
            for (_, f, nb) in self.model.faces_of(c) {
                let far = if f < d.n_interior {
                    p[self.model.across(f, nb)]
                } else if self.c[f] == 0.0 {
                    p[c]
                } else {
                    0.0
                };
                // Σ S = 0: the difference to the cell value
                let w = if f < d.n_interior {
                    1.0 - self.weight(f, nb)
                } else {
                    1.0
                };
                let a = (if nb { -1.0 } else { 1.0 }) * w * (far - p[c]);
                let s = d.face_area.get(f);
                for i in 0..3 {
                    g[i] += a * s[i];
                }
            }
            g.map(|x| x * self.d[c] / d.cell_volume[c])
        })
    }

    /// The transpose of [`Self::velocity_of`].
    fn velocity_transposed(&self, u: &[[f64; 3]]) -> Vec<f64> {
        let d = self.model.disc;
        let scaled =
            |c: usize, f: usize| dot(u[c], d.face_area.get(f)) * self.d[c] / d.cell_volume[c];
        map(d.n_cells, |c| {
            let mut s = 0.0;
            for (_, f, nb) in self.model.faces_of(c) {
                let sign = if nb { -1.0 } else { 1.0 };
                if f < d.n_interior {
                    let n = self.model.across(f, nb);
                    // the cell across reads this cell with its own weight
                    s += -sign * (1.0 - self.weight(f, !nb)) * scaled(n, f);
                    s -= sign * (1.0 - self.weight(f, nb)) * scaled(c, f);
                } else if self.c[f] != 0.0 {
                    s -= sign * scaled(c, f);
                }
            }
            s
        })
    }

    /// δ ≈ J⁻¹ r.
    pub fn apply(&self, r: &Vector<f64>) -> Vector<f64> {
        let d = self.model.disc;
        let b: Vec<[f64; 3]> = r.u.iter().map(|v| v.map(|x| -x)).collect();
        let mut u = self.momentum(&self.a, &b);
        let mut m = map(d.n_faces, |f| {
            let s = d.face_area.get(f);
            let mut q = self.weight(f, false) * dot(u[d.owner[f] as usize], s);
            if f < d.n_interior {
                q += self.weight(f, true) * dot(u[d.neighbour[f] as usize], s);
            }
            r.m[f] + self.rho[f] * q
        });
        let mut rhs = self.outflow(&m);
        for (a, b) in rhs.iter_mut().zip(&r.p) {
            *a = b - *a;
        }
        let p = self.pressure(&rhs);
        for (m, (c, d)) in m.iter_mut().zip(self.c.iter().zip(self.difference(&p))) {
            *m += c * d;
        }
        for (u, g) in u.iter_mut().zip(self.velocity_of(&p)) {
            for i in 0..3 {
                u[i] -= g[i];
            }
        }
        Vector { u, p, m }
    }

    /// λ ≈ J⁻ᵀ r, the transpose of [`Self::apply`].
    pub fn apply_transposed(&self, r: &Vector<f64>) -> Vector<f64> {
        let d = self.model.disc;
        let scaled: Vec<f64> = r.m.iter().zip(&self.c).map(|(a, b)| a * b).collect();
        let mut rhs = self.outflow(&scaled);
        let grad = self.velocity_transposed(&r.u);
        for (c, a) in rhs.iter_mut().enumerate() {
            *a += r.p[c] - grad[c];
        }
        let p = self.pressure(&rhs);
        let mut m = self.difference(&p);
        for (m, r) in m.iter_mut().zip(&r.m) {
            *m = r - *m;
        }
        let b = map(d.n_cells, |c| {
            let mut a = r.u[c];
            for (_, f, nb) in self.model.faces_of(c) {
                let w = self.weight(f, nb) * self.rho[f] * m[f];
                let s = d.face_area.get(f);
                for i in 0..3 {
                    a[i] += w * s[i];
                }
            }
            a.map(|x| -x)
        });
        let u = self.momentum(&self.at, &b);
        Vector { u, p, m }
    }
}
