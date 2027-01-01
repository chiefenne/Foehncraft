//! Partial slip at walls (step 41, wall slip): a wall that pulls at the
//! liquid with a friction stress g(s) along itself, where s is the speed of
//! the liquid against the wall (Navier's law g = β s, and its power-law form
//! g = k sᵐ).
//!
//! The speed of the liquid at the wall is the linear extrapolation from the
//! cell, û = u_P + ∇u_P·(x_f − x_P). The boundary value of the gradient is û
//! itself, so at convergence the gradient is the fit to the neighbouring
//! cells alone, and the wall adds nothing to it: no velocity of the wall, no
//! viscosity and no balance of stresses at the face sets û. The stress of
//! the face is then the law at û, and it goes into the momentum rows as a
//! force, implicit in u_P with the slope of the law.
//!
//! The law belongs to the wall. Two fluids of `[vof]` meet the same law. The
//! friction of a paste is a hundred times and more what a gas can pull with,
//! and the slip of the gas is then a small difference of large numbers that
//! makes the cells at the edge of a paste run away. Where the friction is
//! stiffer than `hold` times μ D, the liquid's own hold on the wall, the fluid
//! sticks: û is the velocity of the wall, and the stress the ordinary one.

use crate::entry::{Entry, Mesh, Raw, Raw3, RawGrad};
use crate::{ld, unpack_face};
use foehncraft_core::math;

/// ∂û/∂u_P of the extrapolation in a row of equal cells, 1 + ½: with it the
/// implicit part has what the gradient of the last iteration left out. It
/// sets the path of the iteration, not its end.
const REACH: f64 = 1.5;

/// h(s) = g(s)/s of the law g = k sᵐ, smoothed below the speed `floor`:
/// h = k (s² + s₀²)^((m−1)/2).
#[inline(always)]
pub fn friction(k: f64, m: f64, floor: f64, s: f64) -> f64 {
    if m == 1.0 {
        k
    } else {
        k * math::pow(s * s + floor * floor, 0.5 * (m - 1.0))
    }
}

/// [`WallSlip`] over the boundary faces: û into `ub`.
pub const SLIP_VELOCITY: u64 = 0;
/// [`WallSlip`] over the cells: the implicit coefficient into `sink`.
pub const SLIP_CELLS: u64 = 1;
/// [`WallSlip`] over the boundary faces: the rest of the force into `bf`.
pub const SLIP_FORCE: u64 = 2;

/// Arguments of [`WallSlip`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct WallSlipArgs {
    /// Mesh.
    pub m: Mesh,
    /// [`SLIP_VELOCITY`], [`SLIP_CELLS`] or [`SLIP_FORCE`].
    pub op: u64,
    /// k of the law per boundary face (Pa (s/m)ᵐ; below 0: no slip law).
    pub k: Raw<f64>,
    /// m of the law per boundary face.
    pub index: Raw<f64>,
    /// The speed s₀ of the smoothing (m/s).
    pub floor: f64,
    /// The wall holds the fluid where the implicit part of the friction is
    /// more than this many times μ D (∞: it always slides).
    pub hold: f64,
    /// 1 where the rows have the Laplacian form ∇·(μ ∇u) of the viscous
    /// stress, 0 with the full stress (force).
    pub laplacian: f64,
    /// Cell velocity.
    pub u: Raw3,
    /// Velocity gradient.
    pub g: RawGrad,
    /// The velocity of the wall per boundary face.
    pub wall: Raw3,
    /// The coefficient μ D of the normal stress per face, updated in place
    /// (force).
    pub cp: Raw<f64>,
    /// Output (velocity): û per boundary face.
    pub ub: Raw3,
    /// Output (cells): kg/s per cell.
    pub sink: Raw<f64>,
    /// In and out (force): the deferred parts per face.
    pub bf: Raw3,
}

/// What a slipping face does.
pub struct SlipFace {
    /// û − V along the wall (m/s).
    pub slip: [f64; 3],
    /// The force of the liquid on the wall along the wall (N).
    pub force: [f64; 3],
    /// The implicit coefficient (kg/s).
    pub slope: f64,
    /// The friction is so stiff that the fluid sticks.
    pub sticks: bool,
}

/// The law g = k sᵐ of a wall face.
#[derive(Clone, Copy, Debug)]
pub struct Law {
    /// k (Pa (s/m)ᵐ).
    pub k: f64,
    /// m.
    pub m: f64,
    /// The speed of the smoothing (m/s).
    pub floor: f64,
    /// The implicit coefficient above which the fluid sticks (kg/s).
    pub hold: f64,
}

impl Law {
    /// The slip, force and coefficient of a face with the area vector `s`,
    /// from the velocity `u` of the liquid at the face (any normal part) and
    /// that of the wall `v`.
    #[inline(always)]
    pub fn face(&self, s: [f64; 3], u: [f64; 3], v: [f64; 3]) -> SlipFace {
        let (a2, slip) = along(s, u, v);
        let speed = math::sqrt(slip[0] * slip[0] + slip[1] * slip[1] + slip[2] * slip[2]);
        let h = math::sqrt(a2) * friction(self.k, self.m, self.floor, speed);
        // between the slope along the slip, m h, and the one across it, h:
        // neither direction is then off by more than |1 − m|/(1 + m)
        let slope = REACH * 0.5 * (1.0 + self.m) * h;
        SlipFace {
            slip,
            force: [h * slip[0], h * slip[1], h * slip[2]],
            slope,
            sticks: slope > self.hold,
        }
    }
}

/// A face where the fluid sticks: the stress of a wall without a slip law,
/// with the coefficient `md` = μ D and the velocity `u` of the cell.
#[inline(always)]
pub fn stick_face(md: f64, s: [f64; 3], u: [f64; 3], v: [f64; 3]) -> SlipFace {
    let d = along(s, u, v).1;
    SlipFace {
        slip: [0.0; 3],
        force: [md * d[0], md * d[1], md * d[2]],
        slope: md,
        sticks: true,
    }
}

/// |S|² and the part of u − v along the face.
#[inline(always)]
fn along(s: [f64; 3], u: [f64; 3], v: [f64; 3]) -> (f64, [f64; 3]) {
    let a2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
    let d = [u[0] - v[0], u[1] - v[1], u[2] - v[2]];
    let dn = (d[0] * s[0] + d[1] * s[1] + d[2] * s[2]) / a2;
    (a2, [d[0] - dn * s[0], d[1] - dn * s[1], d[2] - dn * s[2]])
}

/// The three steps of the wall slip around the momentum rows.
pub struct WallSlip;
impl Entry for WallSlip {
    type Args = WallSlipArgs;
    const NAME: &'static str = "wall_slip";
    #[inline(always)]
    unsafe fn run(i: usize, a: &WallSlipArgs) {
        // SAFETY: guaranteed by the caller: i below the number of boundary
        // faces or cells; the arrays of the mesh, the fields per cell and
        // those per boundary face cover their indices; `ub`, `sink` and the
        // boundary part of `bf` are written by index i only.
        unsafe {
            let ni = a.m.n_interior as usize;
            let three = |v: &Raw3, c: usize| [ld(v.x.get(), c), ld(v.y.get(), c), ld(v.z.get(), c)];
            // û of the boundary face fb and its slip
            let face = |fb: usize, k: f64| {
                let f = ni + fb;
                let c = ld(a.m.owner.get(), f) as usize;
                let (xf, xc) = (three(&a.m.face_centroid, f), three(&a.m.cell_centroid, c));
                let r = [xf[0] - xc[0], xf[1] - xc[1], xf[2] - xc[2]];
                let mut u = three(&a.u, c);
                for (ui, b) in u.iter_mut().zip(&a.g.g) {
                    let g = three(b, c);
                    *ui += g[0] * r[0] + g[1] * r[1] + g[2] * r[2];
                }
                let v = three(&a.wall, fb);
                let m = ld(a.index.get(), fb);
                let s = three(&a.m.area, f);
                let md = ld(a.m.mu_face.get(), f) * ld(a.m.dgeo.get(), f);
                let law = Law {
                    k,
                    m,
                    floor: a.floor,
                    hold: a.hold * md,
                };
                let mut q = law.face(s, u, v);
                if q.sticks {
                    q = stick_face(md, s, three(&a.u, c), v);
                }
                (q, v, s, c)
            };
            if a.op == SLIP_CELLS {
                let (lo, hi) = (
                    ld(a.m.cell_ptr.get(), i) as usize,
                    ld(a.m.cell_ptr.get(), i + 1) as usize,
                );
                let mut sum = 0.0;
                for j in lo..hi {
                    let (f, _) = unpack_face(ld(a.m.cell_faces.get(), j));
                    if f >= ni {
                        let k = ld(a.k.get(), f - ni);
                        if k >= 0.0 {
                            sum += face(f - ni, k).0.slope;
                        }
                    }
                }
                *a.sink.out().add(i) = sum;
                return;
            }
            let k = ld(a.k.get(), i);
            if k < 0.0 {
                return;
            }
            let (q, v, s, c) = face(i, k);
            if a.op == SLIP_VELOCITY {
                // normal to itself the liquid moves with the wall
                *a.ub.x.out().add(i) = v[0] + q.slip[0];
                *a.ub.y.out().add(i) = v[1] + q.slip[1];
                *a.ub.z.out().add(i) = v[2] + q.slip[2];
            } else {
                let f = ni + i;
                let u = three(&a.u, c);
                // the normal stress of the rows is that against a plane at
                // rest: the part with the normal velocity of the wall
                let a2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
                let cp = ld(a.cp.get(), f);
                let n = cp * (v[0] * s[0] + v[1] * s[1] + v[2] * s[2]) / a2;
                // the friction is the full stress at the wall; the Laplacian
                // form has −μ ∇u·S there, which is less by −μ (∇u)ᵀ·S (zero
                // on a flat wall that the liquid slides along)
                let mut t = [0.0; 3];
                if a.laplacian > 0.0 {
                    let mu = a.laplacian * ld(a.m.mu_face.get(), f);
                    for (b, sj) in a.g.g.iter().zip(&s) {
                        for (ti, g) in t.iter_mut().zip(three(b, c)) {
                            *ti += mu * g * sj;
                        }
                    }
                    let tn = (t[0] * s[0] + t[1] * s[1] + t[2] * s[2]) / a2;
                    for (ti, si) in t.iter_mut().zip(&s) {
                        *ti -= tn * si;
                    }
                }
                for (j, b) in [&a.bf.x, &a.bf.y, &a.bf.z].into_iter().enumerate() {
                    let along = q.slope * (1.0 - s[j] * s[j] / a2);
                    let b = b.out().add(f);
                    *b += q.force[j] - along * u[j] - n * s[j] + t[j];
                }
                // the sink holds all three components; the friction holds the
                // two along the wall, so the part of the normal one goes off
                // again (the rows weigh c_P with n̂_i²)
                *a.cp.out().add(f) = cp - q.slope;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn law(k: f64, m: f64, hold: f64) -> Law {
        Law {
            k,
            m,
            floor: 1e-9,
            hold,
        }
    }

    #[test]
    fn the_force_follows_the_law_along_the_wall() {
        let s = [0.0, 2.0, 0.0];
        let q = law(50.0, 1.0, f64::INFINITY).face(s, [0.3, 7.0, 0.4], [0.0, 1.0, 0.0]);
        assert_eq!(q.slip, [0.3, 0.0, 0.4]);
        assert!((q.force[0] - 30.0).abs() < 1e-12 && (q.force[2] - 40.0).abs() < 1e-12);
        assert!(q.force[1] == 0.0 && !q.sticks);
        // 10 (Pa (s/m)^½) √0.25 on 2 m²
        let q = law(10.0, 0.5, f64::INFINITY).face(s, [0.25, 0.0, 0.0], [0.0; 3]);
        assert!((q.force[0] - 10.0).abs() < 1e-9, "{}", q.force[0]);
    }

    #[test]
    fn the_law_stays_finite_at_rest() {
        let q = law(10.0, 0.5, f64::INFINITY).face([1.0, 0.0, 0.0], [0.0; 3], [0.0; 3]);
        assert_eq!(q.force, [0.0; 3]);
        assert!(q.slope.is_finite() && q.slope > 0.0);
    }

    #[test]
    fn a_thin_fluid_sticks_with_its_own_stress() {
        let (s, u) = ([0.0, 2.0, 0.0], [0.5, 3.0, 0.0]);
        assert!(law(50.0, 1.0, 100.0).face(s, u, [0.0; 3]).sticks);
        let q = stick_face(4.0, s, u, [0.0; 3]);
        assert_eq!((q.slip, q.force), ([0.0; 3], [2.0, 0.0, 0.0]));
    }
}
