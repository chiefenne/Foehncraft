//! Swirl in axisymmetric wedges (stage H5, D469).
//!
//! A wedge mesh is the 2D mesh of the (x, r) half plane revolved by a small
//! angle θ about the axis, one cell thick in the angle (D3, D29). Its two
//! side planes are symmetry planes for the velocity in the meridional
//! plane: the mirror of such a velocity across a side plane is the same
//! velocity turned by the angle of the wedge, so the mirror carries the
//! axisymmetric field across the plane. A swirl w = u·e_θ is turned the
//! other way by the mirror: the plane takes it as a velocity through
//! itself and holds it at zero like a wall would, with a sink of the
//! swirl of about μ w/(r θ/2)² per volume.
//!
//! With swirl the side planes take the image of the turned cell, the
//! rotation by the angle between the cell's meridional plane and the image
//! of that plane in the side plane: u_g = M_n(M_P u_P), with M_P the mirror
//! across the cell's own meridional plane (it flips w) and M_n the mirror
//! across the side plane. Without swirl M_P u_P = u_P and u_g is the
//! mirror image of before. Of u_g follow
//!
//! - the face velocity (u_P + u_g)/2 for the gradients: ∂u_y/∂z = −w/r of
//!   the turning frame, the shear ∂w/∂r and the production of turbulence
//!   by it. It has a part w (e_θ·n̂) through the plane, so it goes to the
//!   gradients alone, in boundary values of their own: the boundary values
//!   of the flow keep the mirror value, and the planes carry no mass;
//! - the diffusive flux μ D (u_P − u_g)/2 through each side plane: over the
//!   two planes the hoop terms −μ u_r/r² e_r − μ w/r² e_θ of the vector
//!   Laplacian; with the transposed stress (turbulent or variable-density
//!   flow) the normal stress 2μ u_r/r of before and the tangential stress
//!   μ ∇_t w, which balances the transposed flux −μ w/r of the faces between
//!   the radial cells (a rigid rotation then carries no torque);
//! - the convection: the side planes carry no mass, the swirl that leaves
//!   through one plane comes in through the other turned by θ, and the
//!   difference is the centrifugal and Coriolis term per volume
//!   ρ w/r (w e_r − u_r e_θ); the Coriolis part is implicit where the flow
//!   moves outwards (u_r > 0, where it slows the swirl down).
//!
//! The terms act once the case has swirl: in its start fields, at an inlet
//! or a moving wall (a prescribed velocity with a part along e_θ) or with a
//! turning frame. A wedge case without swirl gives the same numbers as
//! before, bit for bit.

use crate::bc::BoundaryCondition;
use crate::case::FlowCase;
use crate::device::{Buf, Buf3};
use crate::simplec::Flow;
use anyhow::{Result, bail};
use foehncraft_kernels::flow::UB_FIXED;
use foehncraft_mesh::Mesh;
use foehncraft_mesh::geometry::{cross, dot, norm, scale, sub};

/// A face of a wedge side plane.
#[derive(Debug, Clone)]
struct Face {
    /// Boundary face index.
    fb: usize,
    /// Index into [`WedgeSwirl::cells`] of its owner.
    cell: usize,
    /// Unit normal out of the owner.
    n: [f64; 3],
    /// Area.
    area: f64,
    /// The geometric factor D of its diffusive flux (μ D (u_P − u_b)).
    dgeo: f64,
}

/// A cell of the wedge.
#[derive(Debug, Clone)]
struct Cell {
    c: usize,
    /// Radial and azimuthal unit vectors at the centroid, and the radius.
    er: [f64; 3],
    et: [f64; 3],
    r: f64,
}

/// The swirl terms of a wedge case (see the module documentation).
#[derive(Debug, Clone)]
pub struct WedgeSwirl {
    /// The case has swirl: the terms act.
    pub on: bool,
    /// The start fields were looked at.
    started: bool,
    /// Unit direction of the axis.
    axis: [f64; 3],
    /// A point of the axis.
    origin: [f64; 3],
    faces: Vec<Face>,
    cells: Vec<Cell>,
    /// Boundary faces with a prescribed velocity and e_θ at the face.
    fixed: Vec<(usize, [f64; 3])>,
    /// A cell of the wedge with one side plane only (a sector of several
    /// cells in the angle): its swirl would need rotational periodic sides.
    single_sided: bool,
    /// The boundary velocities of the gradients (those of the flow with the
    /// face velocity of the turned image on the wedge planes), once on.
    ub: Option<Buf3>,
}

/// e_r, e_θ and r of the point `x` about the axis.
fn frame(axis: [f64; 3], origin: [f64; 3], x: [f64; 3]) -> Option<([f64; 3], [f64; 3], f64)> {
    let d = sub(x, origin);
    let rv = sub(d, scale(axis, dot(d, axis)));
    let r = norm(rv);
    (r > 0.0).then(|| {
        let er = scale(rv, 1.0 / r);
        (er, cross(axis, er), r)
    })
}

impl WedgeSwirl {
    /// The wedge of `mesh` with the conditions of `case`, or `None` without
    /// two wedge planes (the check of the conditions reports a case with
    /// one or three).
    pub fn new(case: &FlowCase, mesh: &Mesh, fl: &Flow) -> Option<Self> {
        let d = &fl.disc;
        let ni = d.n_interior;
        let wedges: Vec<&foehncraft_mesh::Boundary> = mesh
            .boundaries
            .iter()
            .filter(|p| matches!(case.boundary.get(&p.name), Some(BoundaryCondition::Wedge)))
            .collect();
        if wedges.len() != 2 || wedges.iter().any(|p| p.len == 0) {
            return None;
        }
        // the two planes n·x = d meet in the axis
        let plane = |p: &foehncraft_mesh::Boundary| {
            let s = d.face_area.get(p.start);
            let n = scale(s, 1.0 / norm(s));
            (n, dot(n, d.face_centroid.get(p.start)))
        };
        let ((n1, d1), (n2, d2)) = (plane(wedges[0]), plane(wedges[1]));
        let a = cross(n1, n2);
        let aa = dot(a, a);
        if aa < 1e-18 {
            return None;
        }
        // x₀ = (d₁ (n₂ × a) + d₂ (a × n₁)) / |a|² lies on both planes
        let origin = scale(
            [
                d1 * cross(n2, a)[0] + d2 * cross(a, n1)[0],
                d1 * cross(n2, a)[1] + d2 * cross(a, n1)[1],
                d1 * cross(n2, a)[2] + d2 * cross(a, n1)[2],
            ],
            1.0 / aa,
        );
        let axis = scale(a, 1.0 / aa.sqrt());
        let mut index = std::collections::HashMap::new();
        let mut cells = Vec::new();
        let mut faces = Vec::new();
        let mut sides = std::collections::HashMap::<usize, usize>::new();
        for p in &wedges {
            for f in p.range() {
                let c = d.owner[f] as usize;
                if c >= d.n_cells {
                    continue;
                }
                let k = *index.entry(c).or_insert_with(|| {
                    let (er, et, r) = frame(axis, origin, d.cell_centroid.get(c))
                        .unwrap_or(([0.0; 3], [0.0; 3], 0.0));
                    cells.push(Cell { c, er, et, r });
                    cells.len() - 1
                });
                *sides.entry(c).or_insert(0) += 1;
                let s = d.face_area.get(f);
                let area = norm(s);
                faces.push(Face {
                    fb: f - ni,
                    cell: k,
                    n: scale(s, 1.0 / area),
                    area,
                    dgeo: d.dgeo[f],
                });
            }
        }
        let single_sided = sides.values().any(|&s| s != 2);
        // the faces with a prescribed velocity, for the look for swirl
        let fixed = (0..d.n_faces - ni)
            .filter(|&fb| fl.bc.ub_rule.get(fb) == Some(&UB_FIXED))
            .filter_map(|fb| {
                frame(axis, origin, d.face_centroid.get(ni + fb)).map(|(_, et, _)| (fb, et))
            })
            .collect();
        Some(Self {
            on: false,
            started: false,
            axis,
            origin,
            faces,
            cells,
            fixed,
            single_sided,
            ub: None,
        })
    }

    /// The axis (unit direction, a point of it).
    pub fn axis(&self) -> ([f64; 3], [f64; 3]) {
        (self.axis, self.origin)
    }
}

/// Attaches the swirl terms of the wedge planes of `case` to the flow.
pub fn attach(fl: &mut Flow, case: &FlowCase, mesh: &Mesh) -> Result<()> {
    fl.wedge_swirl = WedgeSwirl::new(case, mesh, fl);
    Ok(())
}

/// Whether any of `v` (three components per entry) has a part along its
/// e_θ above 10⁻⁹ of the largest speed.
fn has_swirl(u: &[Vec<f64>], at: impl Iterator<Item = (usize, [f64; 3])>) -> bool {
    let mut big = 0.0f64;
    let mut w = 0.0f64;
    for (i, et) in at {
        let v = [u[0][i], u[1][i], u[2][i]];
        big = big.max(norm(v));
        w = w.max(dot(v, et).abs());
    }
    w > 1e-9 * big && w > 0.0
}

impl Flow {
    /// The boundary velocities of the velocity gradients: with swirl in a
    /// wedge those of the turned image on the wedge planes, else those of
    /// the flow.
    pub(crate) fn gradient_ub(&self) -> Buf3 {
        self.wedge_swirl
            .as_ref()
            .and_then(|w| w.ub)
            .unwrap_or(self.f.ub)
    }

    /// Switches the swirl terms on when the case has swirl: in the current
    /// velocity (the start fields), at a face with a prescribed velocity or
    /// with a turning frame. Looks at the cells once and at the faces until
    /// they are on.
    fn wedge_swirl_check(&mut self) -> Result<()> {
        let Some(ws) = self.wedge_swirl.as_ref() else {
            return Ok(());
        };
        if ws.on {
            return Ok(());
        }
        let mut on = self.frames.is_some();
        if !on && !ws.fixed.is_empty() {
            // only the faces with a prescribed velocity (GPU plan G1a: the
            // whole boundary velocity crossed to the host every iteration)
            let idx: Vec<u32> = ws.fixed.iter().map(|&(fb, _)| fb as u32).collect();
            let ub: Vec<Vec<f64>> = self
                .f
                .ub_set
                .all()
                .into_iter()
                .map(|b| self.dev.gather(b, &idx))
                .collect::<Result<_>>()?;
            on = has_swirl(
                &ub,
                ws.fixed.iter().enumerate().map(|(k, &(_, et))| (k, et)),
            );
        }
        if !on && !ws.started {
            let u: Vec<Vec<f64>> = self
                .f
                .u
                .all()
                .into_iter()
                .map(|b| self.dev.download(b))
                .collect::<Result<_>>()?;
            on = has_swirl(&u, ws.cells.iter().map(|c| (c.c, c.et)));
        }
        let ws = self.wedge_swirl.as_mut().expect("checked above");
        ws.started = true;
        if on {
            if ws.single_sided {
                bail!(
                    "swirl in a wedge needs a wedge one cell thick in the angle (each cell \
                     between the two wedge planes); for a sector of several cells use \
                     periodic sides"
                );
            }
            if let Some(key) = self.turbulence.as_ref().and_then(|t| t.tensor_gradients()) {
                bail!(
                    "{key} in a wedge with swirl: not yet. It takes the gradient of a \
                     tensor with a zero normal gradient at the wedge planes, but with swirl \
                     the components of the tensor turn with the angle (the rotation term of \
                     the curvature correction would lose the swirl); run k-ω SST without it \
                     or a 3D sector"
                );
            }
            let ws = self.wedge_swirl.as_mut().expect("checked above");
            ws.on = true;
            let nb = self.disc.n_faces - self.disc.n_interior;
            let ub = Buf3 {
                x: self.dev.alloc(nb)?,
                y: self.dev.alloc(nb)?,
                z: self.dev.alloc(nb)?,
            };
            self.wedge_swirl.as_mut().expect("checked above").ub = Some(ub);
        }
        Ok(())
    }

    /// The face velocity of the wedge planes with swirl, for the gradients:
    /// the mean of the cell and its turned image, (u_P + u_g)/2 = u_b +
    /// w (2 (e_θ·n̂) n̂ − e_θ) with u_b the mirror value of the symmetry plane
    /// (called after the boundary values). The flow keeps u_b: its normal
    /// part is zero, so the planes carry no mass (the convection through
    /// them is the centrifugal and Coriolis term of the cells).
    pub(crate) fn wedge_swirl_boundaries(&mut self) -> Result<()> {
        self.wedge_swirl_check()?;
        let Some(ws) = self.wedge_swirl.as_ref().filter(|w| w.on) else {
            return Ok(());
        };
        let u: Vec<Vec<f64>> = self
            .f
            .u
            .all()
            .into_iter()
            .map(|b| self.dev.download(b))
            .collect::<Result<_>>()?;
        let mut ub: Vec<Vec<f64>> = self
            .f
            .ub
            .all()
            .into_iter()
            .map(|b| self.dev.download(b))
            .collect::<Result<_>>()?;
        for fc in &ws.faces {
            let cell = &ws.cells[fc.cell];
            let c = cell.c;
            let up = [u[0][c], u[1][c], u[2][c]];
            let w = dot(up, cell.et);
            let ct = dot(cell.et, fc.n);
            for (i, b) in ub.iter_mut().enumerate() {
                b[fc.fb] += w * (2.0 * ct * fc.n[i] - cell.et[i]);
            }
        }
        let gb = ws.ub.expect("allocated when the terms switch on");
        for (b, x) in gb.all().into_iter().zip(&ub) {
            self.dev.upload(b, x)?;
        }
        Ok(())
    }

    /// Adds to the throughflow Σ_f |ṁ_f| of the wedge cells (the scale of
    /// the continuity residual) the swirl that crosses their two wedge
    /// planes, ρ |w| per plane area: the planes carry no mass in the rows,
    /// but a swirl is a flow through the cell, and a swirl with little or
    /// no flow in the meridional plane (a Taylor–Couette gap) would else
    /// scale the residual by the round-off of its fluxes.
    pub(crate) fn wedge_swirl_throughflow(&mut self, through: Buf) -> Result<()> {
        let Some(ws) = self.wedge_swirl.as_ref().filter(|w| w.on) else {
            return Ok(());
        };
        let u: Vec<Vec<f64>> = self
            .f
            .u
            .all()
            .into_iter()
            .map(|b| self.dev.download(b))
            .collect::<Result<_>>()?;
        let mut t = self.dev.download(through)?;
        for fc in &ws.faces {
            let cell = &ws.cells[fc.cell];
            let c = cell.c;
            let w = dot([u[0][c], u[1][c], u[2][c]], cell.et);
            t[c] += self.phys.rho_at(c) * w.abs() * fc.area;
        }
        self.dev.upload(through, &t)
    }

    /// The swirl terms of the momentum rows just assembled (relaxation
    /// `alpha`, implicit weight `theta` of the face terms): the diffusive
    /// flux of the turned image through the wedge planes in place of that
    /// of the mirror, and the centrifugal and Coriolis terms.
    pub(crate) fn add_wedge_swirl(&mut self, alpha: f64, theta: f64) -> Result<()> {
        let Some(ws) = self.wedge_swirl.as_ref().filter(|w| w.on) else {
            return Ok(());
        };
        let (f, w) = (self.f, self.w);
        let u: Vec<Vec<f64>> =
            f.u.all()
                .into_iter()
                .map(|b| self.dev.download(b))
                .collect::<Result<_>>()?;
        let mut grad: [[Vec<f64>; 3]; 3] = Default::default();
        for (i, g) in f.grad_u.iter().enumerate() {
            for (j, b) in g.all().into_iter().enumerate() {
                grad[i][j] = self.dev.download(b)?;
            }
        }
        let mut diag: Vec<Vec<f64>> = w
            .diag
            .all()
            .into_iter()
            .map(|b| self.dev.download(b))
            .collect::<Result<_>>()?;
        let mut rhs: Vec<Vec<f64>> = w
            .rhs
            .all()
            .into_iter()
            .map(|b| self.dev.download(b))
            .collect::<Result<_>>()?;
        let mu = self.dev.download(self.dev.face_viscosity())?;
        let ni = self.disc.n_interior;
        // the transposed stress as in the momentum faces
        let tr = if self.turbulence.is_some() || self.density.is_some() {
            1.0
        } else {
            0.0
        };
        let th = theta;
        let axis = ws.axis;
        for fc in &ws.faces {
            let cell = &ws.cells[fc.cell];
            let c = cell.c;
            let (n, e) = (fc.n, cell.et);
            let up = [u[0][c], u[1][c], u[2][c]];
            let sw = dot(up, e);
            let ct = dot(e, n);
            let c0 = mu[ni + fc.fb] * fc.dgeo;
            // ∇w = Σ_i e_i ∇u_i at the cell; its parts along e_r and the
            // axis are those of the meridional plane
            let mut gw = [0.0; 3];
            for (i, gi) in grad.iter().enumerate() {
                for (j, gij) in gi.iter().enumerate() {
                    gw[j] += e[i] * gij[c];
                }
            }
            let (dwdr, dwda) = (dot(gw, cell.er), dot(gw, axis));
            let s = if ct >= 0.0 { 1.0 } else { -1.0 };
            let nxa = cross(n, axis);
            for i in 0..3 {
                // the flux of the turned image less that of the mirror
                let df = c0 * sw * (e[i] - (2.0 + tr) * ct * n[i])
                    - tr * mu[ni + fc.fb] * fc.area * (dwdr * nxa[i] + s * dwda * axis[i]);
                // its diagonal: (1 + tr) n_i² + e_i² − (2 + tr) (e·n) n_i e_i
                // in place of (1 + tr) n_i²
                let dw = (c0
                    * ((1.0 + tr) * n[i] * n[i] + e[i] * e[i] - (2.0 + tr) * ct * n[i] * e[i]))
                    .max(0.0);
                let dd = th * (dw - c0 * (1.0 + tr) * n[i] * n[i]);
                diag[i][c] += dd / alpha;
                rhs[i][c] += -th * df + dd * up[i] / alpha;
            }
        }
        if self.phys.convection {
            let vol = &self.disc.cell_volume;
            for cell in &ws.cells {
                let c = cell.c;
                let up = [u[0][c], u[1][c], u[2][c]];
                let (ur, sw) = (dot(up, cell.er), dot(up, cell.et));
                let q = self.phys.rho_at(c) * vol[c] / cell.r;
                // centrifugal ρ w²/r e_r
                for (r, e) in rhs.iter_mut().zip(cell.er) {
                    r[c] += q * sw * sw * e;
                }
                // Coriolis −ρ u_r w/r e_θ: implicit where u_r > 0
                let e = cell.et;
                if ur > 0.0 {
                    let k = q * ur;
                    for i in 0..3 {
                        let (mut lag, mut r) = (0.0, 0.0);
                        for j in 0..3 {
                            if j != i {
                                let aij = k * e[i] * e[j];
                                lag += aij.abs();
                                r -= aij * up[j];
                            }
                        }
                        let aii = k * e[i] * e[i];
                        let a = aii + lag;
                        diag[i][c] += a / alpha;
                        rhs[i][c] += r + (a / alpha - aii) * up[i];
                    }
                } else {
                    for i in 0..3 {
                        rhs[i][c] -= q * ur * sw * e[i];
                    }
                }
            }
        }
        for (b, x) in w.diag.all().into_iter().zip(&diag) {
            self.dev.upload(b, x)?;
        }
        for (b, x) in w.rhs.all().into_iter().zip(&rhs) {
            self.dev.upload(b, x)?;
        }
        Ok(())
    }
}
