//! The face kernels of the flow solver on the values of **one face**, safe
//! and generic over the number type (L17 stage A1, D220–D222).
//!
//! The kernels of [`crate::flow`] read whole arrays through raw indices.
//! The discrete adjoint needs the same bodies in three number types
//! (`f64`, dual numbers for the derivative blocks, complex numbers for the
//! complex-step check) on values that live in arrays of another layout.
//! Each function here copies the values of one face into a problem of at
//! most two cells and calls the *unchanged* kernel on it, so
//!
//! - the residual the adjoint differentiates is the solver's own source
//!   (D59), never a copy of the formula;
//! - the caller needs no `unsafe`: the local arrays have a fixed size that
//!   fits the kernel by construction.
//!
//! [`crate::reverse`] (stage A0) does the same for one kernel and one
//! number type, straight from the global arrays.
//!
//! Periodic faces are not covered: a face has one or two cells, seen
//! without a shift or a turn.

use crate::flow::{
    self, BoundaryInputs, FaceGeometry, FluxInputs, MOM_SYMMETRY, MomentumInputs, VelocityGradient,
};
use crate::fv::{Topology, Vec3};
use foehncraft_core::Real;

/// The geometry of one face and its cells.
#[derive(Debug, Clone, Copy)]
pub struct Face {
    /// Face area vector S, out of the owner.
    pub area: [f64; 3],
    /// Face centroid x_f.
    pub centroid: [f64; 3],
    /// k = S − d |S|²/(d·S).
    pub k: [f64; 3],
    /// |S|²/(d·S).
    pub dgeo: f64,
    /// Owner weight of the face interpolation (not read on a boundary
    /// face).
    pub weight: f64,
    /// Centroid of the owner cell.
    pub owner: [f64; 3],
    /// Centroid of the neighbour cell; `None` on a boundary face.
    pub neighbour: Option<[f64; 3]>,
}

/// The switches of the momentum faces ([`MomentumInputs`]): the scheme of
/// the run, the same on every face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Scheme {
    /// 1 for linear upwind, 0 for first-order upwind.
    pub blend: f64,
    /// Fraction of the bounded central scheme.
    pub central: f64,
    /// β of its bounding.
    pub beta: f64,
    /// 1 with the non-orthogonal diffusion correction.
    pub nonorth: f64,
    /// 1 with convection, 0 for Stokes flow.
    pub convection: f64,
    /// True for the bounded face velocity of the Rhie–Chow flux (D50).
    pub bounded: bool,
}

/// The velocity values on one side of a face: those of the owner, of the
/// neighbour, or on a boundary face the boundary velocity in `u` (its
/// gradient and limiter are not read).
#[derive(Debug, Clone, Copy)]
pub struct Side<T> {
    /// Velocity.
    pub u: [T; 3],
    /// Gradient, row i is ∇u_i.
    pub grad: [[T; 3]; 3],
    /// Limiter per component.
    pub psi: [T; 3],
}

impl<T: Real> Side<T> {
    /// A side with the velocity `u` alone.
    pub fn velocity(u: [T; 3]) -> Self {
        Self {
            u,
            grad: [[T::ZERO; 3]; 3],
            psi: [T::ONE; 3],
        }
    }
}

/// The momentum flux through one face.
#[derive(Debug, Clone, Copy)]
pub struct MomentumFlux<T> {
    /// F_i out of the owner (N): c_P u_P,i + c_N u_N,i + b_i, on a symmetry
    /// plane c_P n̂_i² u_P,i + b_i.
    pub flux: [T; 3],
    /// What the face adds to the momentum diagonal a_P of its owner (0 on a
    /// symmetry plane, whose part is not in the scalar diagonal).
    pub owner: T,
    /// The same for the neighbour, −c_N (0 on a boundary face).
    pub neighbour: T,
}

/// The pressure side of a face, for [`mass_flux`].
#[derive(Debug, Clone, Copy)]
pub struct PressureSide<T> {
    /// Pressure: of the cell, or on a boundary face the face pressure.
    pub p: T,
    /// Cell pressure gradient (not read on the boundary side).
    pub grad: [T; 3],
    /// D = V / a_P (not read on the boundary side).
    pub d: T,
}

/// `[a, b]` per component as the arrays of a [`Vec3`].
fn soa<T: Copy>(a: [T; 3], b: [T; 3]) -> [[T; 2]; 3] {
    [[a[0], b[0]], [a[1], b[1]], [a[2], b[2]]]
}

fn v3<'a, T, const N: usize>(a: &'a [[T; N]; 3]) -> Vec3<'a, T> {
    Vec3 {
        x: &a[0],
        y: &a[1],
        z: &a[2],
    }
}

fn single<T: Real>(a: [f64; 3]) -> [[T; 1]; 3] {
    a.map(|x| [T::from_f64(x)])
}

const OWNER: [u32; 1] = [0];
const NEIGHBOUR: [u32; 1] = [1];

/// The topology of a problem of one face: owner 0, neighbour 1.
fn topology(interior: bool) -> Topology<'static> {
    Topology {
        owner: &OWNER,
        neighbour: if interior { &NEIGHBOUR } else { &[] },
        cell_ptr: &[],
        cell_faces: &[],
        n_interior: usize::from(interior),
        periodic: usize::from(interior),
        turn: &[],
    }
}

/// The geometry arrays of a problem of one face.
struct Geo<T> {
    area: [[T; 1]; 3],
    centroid: [[T; 1]; 3],
    k: [[T; 1]; 3],
    dgeo: [T; 1],
    weight: [T; 1],
    cells: [[T; 2]; 3],
}

impl<T: Real> Geo<T> {
    fn new(f: &Face) -> Self {
        let far = f.neighbour.unwrap_or([0.0; 3]);
        Self {
            area: single(f.area),
            centroid: single(f.centroid),
            k: single(f.k),
            dgeo: [T::from_f64(f.dgeo)],
            weight: [T::from_f64(f.weight)],
            cells: soa(f.owner.map(T::from_f64), far.map(T::from_f64)),
        }
    }

    fn view(&self) -> FaceGeometry<'_, T> {
        FaceGeometry {
            area: v3(&self.area),
            face_centroid: v3(&self.centroid),
            cell_centroid: v3(&self.cells),
            dgeo: &self.dgeo,
            k: v3(&self.k),
            weight: &self.weight,
            shift: none3(),
        }
    }
}

/// Three empty arrays.
fn none3<'a, T>() -> Vec3<'a, T> {
    Vec3 {
        x: &[],
        y: &[],
        z: &[],
    }
}

/// The velocity arrays of a problem of one face.
struct Velocity<T> {
    u: [[T; 2]; 3],
    grad: [[[T; 2]; 3]; 3],
    psi: [[T; 2]; 3],
    ub: [[T; 1]; 3],
}

impl<T: Real> Velocity<T> {
    fn new(owner: &Side<T>, other: &Side<T>) -> Self {
        Self {
            u: soa(owner.u, other.u),
            grad: [0, 1, 2].map(|i| soa(owner.grad[i], other.grad[i])),
            psi: soa(owner.psi, other.psi),
            ub: other.u.map(|x| [x]),
        }
    }

    fn gradient(&self) -> VelocityGradient<'_, T> {
        VelocityGradient {
            x: v3(&self.grad[0]),
            y: v3(&self.grad[1]),
            z: v3(&self.grad[2]),
        }
    }
}

/// [`flow::momentum_face`] on one face: the flux of the three momentum
/// components and what the face adds to the diagonals. `kind` is the
/// momentum kind (`MOM_*`) of a boundary face (not read on an interior
/// one); `other` is the neighbour, or the boundary velocity.
pub fn momentum<T: Real>(
    face: &Face,
    scheme: &Scheme,
    kind: u32,
    mass_flux: T,
    mu: T,
    owner: &Side<T>,
    other: &Side<T>,
) -> MomentumFlux<T> {
    let interior = face.neighbour.is_some();
    let g = Geo::new(face);
    let v = Velocity::new(owner, other);
    let (m, mu, kinds) = ([mass_flux], [mu], [kind]);
    let inp = MomentumInputs {
        topo: topology(interior),
        geo: g.view(),
        mass_flux: &m,
        mu: &mu,
        u: v3(&v.u),
        uc: v3(&v.u),
        grad: v.gradient(),
        psi: v3(&v.psi),
        ub: v3(&v.ub),
        mom_kind: &kinds,
        blend: T::from_f64(scheme.blend),
        central: T::from_f64(scheme.central),
        face_central: &[],
        beta: T::from_f64(scheme.beta),
        nonorth: T::from_f64(scheme.nonorth),
        convection: T::from_f64(scheme.convection),
        // laminar flow of constant density: the transposed stress is zero
        transposed: T::ZERO,
        rho: &[],
        trace_free: T::ZERO,
        // no viscosity law in the differentiated flow
        outflow_stress: T::ZERO,
    };
    // SAFETY: the problem has the one face 0; the face arrays have one
    // entry, the cell arrays two (owner 0, neighbour 1), the boundary
    // arrays one (index 0 − n_interior = 0 on a boundary face); no face is
    // periodic (`periodic` = `n_interior`), so `shift` and `turn` are not
    // read, and `face_central` is empty.
    let (cp, cn, b) = unsafe { flow::momentum_face(0, &inp) };
    let symmetry = !interior && kind == MOM_SYMMETRY;
    let mut flux = [T::ZERO; 3];
    let s = face.area;
    let a2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
    for i in 0..3 {
        flux[i] = if interior {
            cp * owner.u[i] + cn * other.u[i] + b[i]
        } else if symmetry {
            cp * T::from_f64(s[i] * s[i] / a2) * owner.u[i] + b[i]
        } else {
            cp * owner.u[i] + b[i]
        };
    }
    MomentumFlux {
        flux,
        owner: if symmetry { T::ZERO } else { cp },
        neighbour: if interior { -cn } else { T::ZERO },
    }
}

/// [`flow::face_mass_flux`] on one face of a steady flow, without the
/// relaxation term: the Rhie–Chow flux ṁ* (kg/s) out of the owner. `kinds`
/// are the flux and momentum kinds of a boundary face (not read on an
/// interior one). `far.p` is the neighbour pressure, or on a pressure
/// boundary the pressure the flux takes: the face pressure, on a
/// [`flow::FLUX_PRESSURE_NO_BACKFLOW`] face the prescribed pressure.
#[allow(clippy::too_many_arguments)]
pub fn mass_flux<T: Real>(
    face: &Face,
    scheme: &Scheme,
    kinds: (u32, u32),
    rho: T,
    owner: &Side<T>,
    other: &Side<T>,
    near: &PressureSide<T>,
    far: &PressureSide<T>,
) -> T {
    let interior = face.neighbour.is_some();
    let g = Geo::new(face);
    let v = Velocity::new(owner, other);
    let (flux_kind, mom_kind) = ([kinds.0], [kinds.1]);
    let (p, d, grad_p) = ([near.p, far.p], [near.d, far.d], soa(near.grad, far.grad));
    let (rho, pb, zero) = ([rho], [far.p], [T::ZERO]);
    let inp = FluxInputs {
        topo: topology(interior),
        geo: g.view(),
        rho_face: &rho,
        u: v3(&v.u),
        grad: v.gradient(),
        p: &p,
        grad_p: v3(&grad_p),
        pb: &pb,
        pset: &pb,
        ub: v3(&v.ub),
        flux_kind: &flux_kind,
        mom_kind: &mom_kind,
        d: &d,
        relax: &zero,
        transient: false,
        ds: &[],
        time: &[],
        alpha: T::ONE,
        psi: v3(&v.psi),
        bounded: scheme.bounded,
        jump_offset: &[],
        body: none3(),
    };
    // SAFETY: as in `momentum`: one face, two cells, one boundary face;
    // `transient` is false, so the empty `ds` and `time` are not read, and
    // the empty `jump_offset` and `body` switch their terms off.
    unsafe { flow::face_mass_flux(0, &inp) }
}

fn boundary_inputs<'a, T: Real>(
    g: &'a Geo<T>,
    rho: &'a [T; 1],
    m: &'a [T; 1],
) -> BoundaryInputs<'a, T> {
    BoundaryInputs {
        topo: topology(false),
        geo: g.view(),
        rho_face: rho,
        mass_flux: m,
    }
}

/// [`flow::boundary_velocity`] on one boundary face by its rule `UB_*`,
/// from the prescribed velocity `set`, the face flux and the velocity and
/// gradient of the owner. (A convective outlet, whose value needs the
/// outer iteration, keeps `set`.)
pub fn boundary_velocity<T: Real>(
    face: &Face,
    rule: u32,
    set: [T; 3],
    mass_flux: T,
    rho: T,
    owner: &Side<T>,
) -> [T; 3] {
    let g = Geo::new(face);
    let v = Velocity::new(owner, owner);
    let (rho, m) = ([rho], [mass_flux]);
    // SAFETY: one boundary face (index 0, `n_interior` = 0) of owner 0;
    // the cell arrays have two entries, the face arrays one.
    unsafe {
        flow::boundary_velocity(
            0,
            &boundary_inputs(&g, &rho, &m),
            rule,
            set,
            (set, T::ZERO),
            &v3(&v.u),
            &v.gradient(),
        )
    }
}

/// [`flow::boundary_pressure`] on one boundary face by its rule `PB_*`,
/// from the prescribed pressure `set`, the face flux and the pressure and
/// its gradient in the owner.
pub fn boundary_pressure<T: Real>(
    face: &Face,
    rule: u32,
    set: T,
    mass_flux: T,
    rho: T,
    p: T,
    grad_p: [T; 3],
) -> T {
    let g = Geo::new(face);
    let (rho, m, p, grad) = ([rho], [mass_flux], [p], grad_p.map(|x| [x]));
    // SAFETY: as in `boundary_velocity`; the pressure arrays have the one
    // entry of owner 0, and `offset` is empty.
    unsafe {
        flow::boundary_pressure(
            0,
            &boundary_inputs(&g, &rho, &m),
            rule,
            set,
            &p,
            &v3(&grad),
            &[],
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::{FLUX_FIXED, MOM_FIXED, MOM_OUTFLOW, UB_OUTLET};

    fn face(neighbour: Option<[f64; 3]>) -> Face {
        Face {
            area: [2.0, 0.0, 0.0],
            centroid: [0.5, 0.1, 0.0],
            k: [0.0, 0.0, 0.0],
            dgeo: if neighbour.is_some() { 2.0 } else { 4.0 },
            weight: 0.5,
            owner: [0.0; 3],
            neighbour,
        }
    }

    const SCHEME: Scheme = Scheme {
        blend: 1.0,
        central: 0.0,
        beta: 0.0,
        nonorth: 1.0,
        convection: 1.0,
        bounded: false,
    };

    /// A linear velocity: convection takes the exact face value, diffusion
    /// the exact gradient.
    #[test]
    fn a_linear_velocity_gives_the_exact_momentum_flux() {
        // u = 1 + 3x + 2y
        let u = |x: f64, y: f64| 1.0 + 3.0 * x + 2.0 * y;
        let side = |x: f64| {
            let mut s = Side::velocity([u(x, 0.0), 0.0, 0.0]);
            s.grad[0] = [3.0, 2.0, 0.0];
            s
        };
        let f = face(Some([1.0, 0.0, 0.0]));
        let q = momentum(&f, &SCHEME, MOM_FIXED, 0.7, 0.1, &side(0.0), &side(1.0));
        let exact = 0.7 * u(0.5, 0.1) - 0.1 * 3.0 * 2.0;
        assert!((q.flux[0] - exact).abs() < 1e-14, "{} {exact}", q.flux[0]);
        // upwind out of the owner: c_P = ṁ + μD, −c_N = μD
        assert!((q.owner - 0.9).abs() < 1e-15 && (q.neighbour - 0.2).abs() < 1e-15);
    }

    /// The mass flux of a linear velocity and pressure has no Rhie–Chow
    /// part, a fixed boundary velocity gives ρ u_b·S, an outlet with
    /// backflow the normal part of the extrapolated velocity.
    #[test]
    fn the_mass_flux_and_the_boundary_values() {
        let side = |x: f64| {
            let mut s = Side::velocity([1.0 + x, 0.0, 0.0]);
            s.grad[0] = [1.0, 0.0, 0.0];
            s
        };
        let at = |p: f64| PressureSide {
            p,
            grad: [-4.0, 0.0, 0.0],
            d: 0.3,
        };
        let f = face(Some([1.0, 0.0, 0.0]));
        let m = mass_flux(
            &f,
            &SCHEME,
            (FLUX_FIXED, MOM_FIXED),
            1.2,
            &side(0.0),
            &side(1.0),
            &at(0.0),
            &at(-4.0),
        );
        assert!((m - 1.2 * 1.5 * 2.0).abs() < 1e-14);
        let b = face(None);
        let wall = Side::velocity([0.4, 9.0, 0.0]);
        let kinds = (FLUX_FIXED, MOM_OUTFLOW);
        let m = mass_flux(
            &b,
            &SCHEME,
            kinds,
            1.2,
            &side(0.0),
            &wall,
            &at(0.0),
            &at(0.0),
        );
        assert!((m - 1.2 * 0.8).abs() < 1e-15);
        let mut s = side(0.0);
        s.u[1] = 5.0;
        let ub = boundary_velocity(&b, UB_OUTLET, [0.0; 3], -1.0, 1.0, &s);
        // the extrapolation is along the face: no change of u from ∂u/∂x
        assert_eq!(ub, [1.0, 0.0, 0.0]);
        let pb = boundary_pressure(
            &b,
            flow::PB_EXTRAPOLATE,
            0.0,
            1.0,
            1.0,
            2.0,
            [-4.0, 1.0, 0.0],
        );
        assert!((pb - 0.1).abs() < 1e-15);
    }
}
