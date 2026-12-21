//! The add-ons of the scale-resolving simulations (step 37) on the device
//! (GPU plan G6): the shear-layer-adapted length Δ_SLA and the stress blend
//! of the hybrid RANS-LES models (LES3), the fluctuations of the synthetic
//! inflow (LES4) and the columns of the wall model (LES5).
//!
//! Each body does, for its index, the arithmetic of the host loop it
//! replaces (`foehncraft-flow`: `turbulence/hybrid.rs`, `synthetic.rs`,
//! `les_wall.rs`) in the same order, so a run gives the same numbers bit
//! for bit on the CPU as before (D31). Every output is written by one
//! index.

use crate::entry::{Entry, Mesh, Raw, Raw3, RawGrad};
use crate::turb::{hybrid, sgs, wall_model as wm};
use crate::{ld, unpack_face};
use foehncraft_core::Real;

#[inline(always)]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Arguments of [`HybridTilting`], [`HybridLength`] and [`HybridBlend`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct HybridArgs {
    /// Mesh (the faces of a cell, the centroids).
    pub m: Mesh,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// The vortex-tilting measure per cell: the output of
    /// [`HybridTilting`], an input of [`HybridLength`] (own and halo
    /// cells).
    pub vtm: Raw<f64>,
    /// The largest extent per cell (the length where the vorticity
    /// vanishes).
    pub h_max: Raw<f64>,
    /// Δ per cell: the output of [`HybridLength`], an input of
    /// [`HybridBlend`].
    pub delta: Raw<f64>,
    /// The LES-mode indicator f_d per cell ([`HybridBlend`]).
    pub les: Raw<f64>,
    /// The constant of the σ model ([`HybridBlend`]).
    pub constant: f64,
    /// ν_t per cell, blended in place by [`HybridBlend`].
    pub nu_t: Raw<f64>,
}

/// The vortex-tilting measure of a cell
/// ([`crate::turb::hybrid::vortex_tilting`]).
pub struct HybridTilting;
impl Entry for HybridTilting {
    type Args = HybridArgs;
    const NAME: &'static str = "hybrid_tilting";
    #[inline(always)]
    unsafe fn run(c: usize, a: &HybridArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let t = [g.x.at(c), g.y.at(c), g.z.at(c)];
            *a.vtm.out().add(c) = hybrid::vortex_tilting(&t);
        }
    }
}

/// The shear-layer-adapted length Δ_SLA = Δ̃_ω F_KH(⟨VTM⟩) of a cell (Shur,
/// Spalart, Strelets & Travin 2015): Δ̃_ω = (1/√3) max |l_f − l_f'| with
/// l_f = n_ω × (x_f − x_P) over the face centroids of the cell, ⟨VTM⟩ the
/// mean of the measure over the cell and its face neighbours; the largest
/// extent where the vorticity vanishes.
pub struct HybridLength;
impl Entry for HybridLength {
    type Args = HybridArgs;
    const NAME: &'static str = "hybrid_length";
    #[inline(always)]
    unsafe fn run(c: usize, a: &HybridArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let t = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let h_max = ld(a.h_max.get(), c);
            let om = [t[2][1] - t[1][2], t[0][2] - t[2][0], t[1][0] - t[0][1]];
            let on = (om[0] * om[0] + om[1] * om[1] + om[2] * om[2]).sqrt_of();
            if on <= 1e-300 {
                *a.delta.out().add(c) = h_max;
                return;
            }
            let n = [om[0] / on, om[1] / on, om[2] / on];
            let ptr = a.m.cell_ptr.get();
            let faces = a.m.cell_faces.get();
            let (lo, hi) = (ld(ptr, c) as usize, ld(ptr, c + 1) as usize);
            let xc = a.m.cell_centroid.v().at(c);
            let xf = a.m.face_centroid.v();
            let l = |i: usize| {
                let p = xf.at(unpack_face(ld(faces, i)).0);
                let r = [p[0] - xc[0], p[1] - xc[1], p[2] - xc[2]];
                [
                    n[1] * r[2] - n[2] * r[1],
                    n[2] * r[0] - n[0] * r[2],
                    n[0] * r[1] - n[1] * r[0],
                ]
            };
            let mut mx = 0.0f64;
            for i in lo..hi {
                let p = l(i);
                for j in i + 1..hi {
                    let q = l(j);
                    let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
                    mx = mx.max((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt_of());
                }
            }
            // the mean of the measure over the cell and its face neighbours
            // (the sum of the neighbours first, from −0 as the host's sum)
            let vtm = a.vtm.get();
            let ni = a.m.n_interior as usize;
            let (owner, neighbour) = (a.m.owner.get(), a.m.neighbour.get());
            let (mut s, mut count) = (-0.0f64, 1usize);
            for i in lo..hi {
                let f = unpack_face(ld(faces, i)).0;
                if f < ni {
                    let (p, q) = (ld(owner, f) as usize, ld(neighbour, f) as usize);
                    s += ld(vtm, if p == c { q } else { p });
                    count += 1;
                }
            }
            let mean = (ld(vtm, c) + s) / count as f64;
            let d = 1.0 / 3f64.sqrt_of() * mx * hybrid::kelvin_helmholtz(mean);
            *a.delta.out().add(c) = if d > 0.0 { d } else { h_max };
        }
    }
}

/// The stress blend of `shielded-sigma`: ν_t ← (1 − f_d) ν_t + f_d ν_σ
/// with the σ subgrid model on the LES length Δ.
pub struct HybridBlend;
impl Entry for HybridBlend {
    type Args = HybridArgs;
    const NAME: &'static str = "hybrid_blend";
    #[inline(always)]
    unsafe fn run(c: usize, a: &HybridArgs) {
        // SAFETY: guaranteed by the caller; ν_t is read at c before it is
        // written at c.
        unsafe {
            let g = a.grad_u.v();
            let t = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let ns = sgs::eddy_viscosity(sgs::SIGMA, a.constant, ld(a.delta.get(), c), &t);
            let les = ld(a.les.get(), c);
            *a.nu_t.out().add(c) = (1.0 - les) * a.nu_t.read(c) + les * ns;
        }
    }
}

/// [`SyntheticArgs::method`]: the synthetic-eddy method (tent functions).
pub const SYNTHETIC_SEM: u64 = 0;
/// [`SyntheticArgs::method`]: the curl of a vector potential of the eddies.
pub const SYNTHETIC_DIVERGENCE_FREE: u64 = 1;

/// Arguments of [`SyntheticInflow`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SyntheticArgs {
    /// The centroid of each inlet face.
    pub x: Raw3,
    /// The set velocity U of each inlet face.
    pub base: Raw3,
    /// The boundary face (face − interior faces) of each inlet face.
    pub map: Raw<u32>,
    /// The eddies of the time step, six numbers each: centre x, y, z and
    /// the signs ε₁, ε₂, ε₃.
    pub eddies: Raw<f64>,
    /// The number of eddies.
    pub n_eddies: u64,
    /// [`SYNTHETIC_SEM`] or [`SYNTHETIC_DIVERGENCE_FREE`].
    pub method: u64,
    /// The eddy size σ.
    pub sigma: f64,
    /// The norm of u* (⟨u*²⟩ = 1) over √N.
    pub c: f64,
    /// The Cholesky factor of the Reynolds stresses: a₀₀, a₁₀, a₁₁, a₂₀,
    /// a₂₁, a₂₂.
    pub a: [f64; 6],
    /// The set boundary velocity per boundary face: U + u' is written at
    /// the inlet faces.
    pub ub: Raw3,
    /// Output: U + u' per inlet face (for the host's copy of the boundary
    /// values).
    pub out: Raw3,
}

/// The velocity U + u'(t) of inlet face `k` of a synthetic inflow (step
/// 37, LES4): u' = a u* with u* the sum over the eddies, tent functions
/// (Jarrin et al. 2006) or the curl of a vector potential.
pub struct SyntheticInflow;
impl Entry for SyntheticInflow {
    type Args = SyntheticArgs;
    const NAME: &'static str = "synthetic_inflow";
    #[inline(always)]
    unsafe fn run(k: usize, a: &SyntheticArgs) {
        // SAFETY: guaranteed by the caller: k below the number of inlet
        // faces, every mapped face inside `ub`, 6 n_eddies numbers in
        // `eddies`.
        unsafe {
            let sig = a.sigma;
            let x = a.x.v().at(k);
            let eddies = a.eddies.get();
            let tent = |xi: f64| {
                let v = xi.abs();
                if v < 1.0 {
                    1.5f64.sqrt_of() * (1.0 - v)
                } else {
                    0.0
                }
            };
            let mut us = [0.0f64; 3];
            for i in 0..a.n_eddies as usize {
                let o = 6 * i;
                let r = [
                    x[0] - ld(eddies, o),
                    x[1] - ld(eddies, o + 1),
                    x[2] - ld(eddies, o + 2),
                ];
                let e = [ld(eddies, o + 3), ld(eddies, o + 4), ld(eddies, o + 5)];
                if a.method == SYNTHETIC_SEM {
                    let f = tent(r[0] / sig) * tent(r[1] / sig) * tent(r[2] / sig);
                    if f != 0.0 {
                        us[0] += e[0] * f;
                        us[1] += e[1] * f;
                        us[2] += e[2] * f;
                    }
                } else {
                    let rho2 = dot(r, r) / (sig * sig);
                    if rho2 < 1.0 {
                        // ∇φ = −4 (1 − ρ²) r/σ²
                        let g = -4.0 * (1.0 - rho2) / (sig * sig);
                        let c = cross([g * r[0], g * r[1], g * r[2]], e);
                        us[0] += c[0];
                        us[1] += c[1];
                        us[2] += c[2];
                    }
                }
            }
            let us = [us[0] * a.c, us[1] * a.c, us[2] * a.c];
            let m = &a.a;
            let du = [
                m[0] * us[0],
                m[1] * us[0] + m[2] * us[1],
                m[3] * us[0] + m[4] * us[1] + m[5] * us[2],
            ];
            let b = a.base.v().at(k);
            let v = [b[0] + du[0], b[1] + du[1], b[2] + du[2]];
            let fb = ld(a.map.get(), k) as usize;
            *a.ub.x.out().add(fb) = v[0];
            *a.ub.y.out().add(fb) = v[1];
            *a.ub.z.out().add(fb) = v[2];
            *a.out.x.out().add(k) = v[0];
            *a.out.y.out().add(k) = v[1];
            *a.out.z.out().add(k) = v[2];
        }
    }
}

/// [`WallModelArgs::flags`]: the first update of a time step (the time
/// filter and the running averages advance once per step).
pub const WALL_NEW_STEP: u64 = 1;
/// The exchange velocity passes through the time filter.
pub const WALL_FILTER: u64 = 2;
/// The first update of the run: the filter starts from the velocity.
pub const WALL_FILTER_START: u64 = 4;
/// The total-shear-stress-conserved correction of ν_sgs (TSSC).
pub const WALL_TSSC: u64 = 8;
/// The running averages of TSSC are settled: the correction acts.
pub const WALL_SETTLED: u64 = 16;
/// [`WallModelArgs::corrected`] of a cell that keeps its ν_sgs.
pub const WALL_KEEP: f64 = -1.0;
/// The largest number of cells of a column.
pub const WALL_MAX_DEPTH: usize = 24;

/// Arguments of [`WallModelColumns`] and [`WallModelCells`]. A column is
/// the wall face and the cells along the wall normal out to the exchange
/// layer (one more with TSSC); a slot is one cell of one column.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct WallModelArgs {
    /// Cell velocity.
    pub u: Raw3,
    /// Boundary velocity per boundary face.
    pub ub: Raw3,
    /// ν_sgs per cell: read by [`WallModelColumns`] (the averages of
    /// TSSC), corrected by [`WallModelCells`].
    pub nu_sgs: Raw<f64>,
    /// The boundary face (face − interior faces) of each column.
    pub face: Raw<u32>,
    /// The first slot of each column (columns + 1 entries).
    pub ptr: Raw<u32>,
    /// The cell of each slot.
    pub cells: Raw<u32>,
    /// The wall distance of each slot.
    pub dist: Raw<f64>,
    /// The unit normal of each column, into the fluid.
    pub normal: Raw3,
    /// The density of the cell of each slot.
    pub rho: Raw<f64>,
    /// The kinematic laminar viscosity of the cell of each slot.
    pub nu: Raw<f64>,
    /// The cell layer of the exchange point, from 1.
    pub layer: u64,
    /// `WALL_*` bits.
    pub flags: u64,
    /// ε = min(Δt/T, 1) of the time filter.
    pub filter_e: f64,
    /// ε of the running averages of TSSC (1 at their first step).
    pub average_e: f64,
    /// The filtered exchange velocity per column (state).
    pub filtered: Raw3,
    /// Output: u_τ per column.
    pub u_tau: Raw<f64>,
    /// Output: μ_w per boundary face, written at the wall faces of the
    /// columns.
    pub wall: Raw<f64>,
    /// TSSC: the mean velocity relative to the wall per slot (state).
    pub mean: Raw3,
    /// TSSC: the mean products uu, vv, ww, uv, uw, vw per slot (state).
    pub product: [Raw<f64>; 6],
    /// TSSC: the mean ν_sgs per slot (state).
    pub nu_mean: Raw<f64>,
    /// TSSC: the mean wall stress u_τ² per column (state).
    pub tau: Raw<f64>,
    /// TSSC: the mean u_τ per column (state).
    pub u_tau_mean: Raw<f64>,
    /// TSSC: the corrected ν_sgs per slot ([`WALL_KEEP`]: no correction):
    /// the output of [`WallModelColumns`], the input of
    /// [`WallModelCells`].
    pub corrected: Raw<f64>,
}

/// dU/dy at the top cell `top` of a column (slots from `lo`): one-sided
/// from the two cells below.
///
/// # Safety
/// The slots `lo..=lo + top` are inside `dist`, `top` inside `u`.
#[inline(always)]
unsafe fn slope_top(dist: &[f64], lo: usize, u: &[f64; WALL_MAX_DEPTH], top: usize) -> f64 {
    // SAFETY: guaranteed by the caller.
    unsafe {
        if top == 0 {
            let d0 = ld(dist, lo);
            return if d0 > 0.0 { ld(u, 0) / d0 } else { 0.0 };
        }
        let (y0, u0) = if top >= 2 {
            (ld(dist, lo + top - 2), ld(u, top - 2))
        } else {
            (0.0, 0.0)
        };
        let (y1, u1) = (ld(dist, lo + top - 1), ld(u, top - 1));
        let (y2, u2) = (ld(dist, lo + top), ld(u, top));
        // the parabola through the three points, its slope at y2
        let (a, b) = (y1 - y0, y2 - y1);
        let d10 = (u1 - u0) / a;
        let d21 = (u2 - u1) / b;
        d21 + (d21 - d10) * b / (a + b)
    }
}

/// The wall stress of column `k` of the equilibrium wall model (step 37,
/// LES5; [`crate::turb::wall_model`]): u_τ from the tangential velocity at
/// the exchange point (time-filtered on request), the wall-face viscosity
/// μ_w = ρ u_τ² d_n/|u_t,P| of the wall cell; with TSSC the running
/// averages of the column and the corrected ν_sgs of its cells below the
/// exchange point (Liu, Xu & Huang 2024, averaged in time per column).
pub struct WallModelColumns;
impl Entry for WallModelColumns {
    type Args = WallModelArgs;
    const NAME: &'static str = "wall_model_columns";
    #[inline(always)]
    unsafe fn run(k: usize, a: &WallModelArgs) {
        // SAFETY: guaranteed by the caller: k below the number of columns,
        // every column with 1 to WALL_MAX_DEPTH slots, the per-column and
        // per-slot arrays of those lengths, the cells and the face inside
        // the fields. A column writes its own entries only.
        unsafe {
            let ptr = a.ptr.get();
            let (lo, hi) = (ld(ptr, k) as usize, ld(ptr, k + 1) as usize);
            let m = hi - lo;
            let cells = a.cells.get();
            let dist = a.dist.get();
            let fb = ld(a.face.get(), k) as usize;
            let uw = a.ub.v().at(fb);
            let n = a.normal.v().at(k);
            let u = a.u.v();
            let new_step = a.flags & WALL_NEW_STEP != 0;
            let rel = |c: usize| {
                let p = u.at(c);
                let v = [p[0] - uw[0], p[1] - uw[1], p[2] - uw[2]];
                let vn = dot(v, n);
                [v[0] - vn * n[0], v[1] - vn * n[1], v[2] - vn * n[2]]
            };
            let exchange = a.layer as usize;
            let layer = if exchange < m { exchange } else { m };
            let ce = ld(cells, lo + layer - 1) as usize;
            let h = ld(dist, lo + layer - 1);
            let mut ue = rel(ce);
            if a.flags & WALL_FILTER != 0 {
                // once per step, with the velocity at the start of the step
                let mut f = if a.flags & WALL_FILTER_START != 0 {
                    ue
                } else {
                    [
                        a.filtered.x.read(k),
                        a.filtered.y.read(k),
                        a.filtered.z.read(k),
                    ]
                };
                if new_step {
                    let e = a.filter_e;
                    f = [
                        (1.0 - e) * f[0] + e * ue[0],
                        (1.0 - e) * f[1] + e * ue[1],
                        (1.0 - e) * f[2] + e * ue[2],
                    ];
                }
                *a.filtered.x.out().add(k) = f[0];
                *a.filtered.y.out().add(k) = f[1];
                *a.filtered.z.out().add(k) = f[2];
                ue = f;
            }
            let c1 = ld(cells, lo) as usize;
            let nu_w = ld(a.nu.get(), lo);
            let rho_w = ld(a.rho.get(), lo);
            let ut = wm::friction_velocity(dot(ue, ue).sqrt_of(), h, nu_w, wm::KAPPA, wm::A_PLUS);
            *a.u_tau.out().add(k) = ut;
            let u1 = rel(c1);
            let s1 = dot(u1, u1).sqrt_of();
            let dn = ld(dist, lo);
            *a.wall.out().add(fb) = if s1 > 1e-12 {
                rho_w * ut * ut * dn / s1
            } else {
                rho_w * nu_w
            };
            if a.flags & WALL_TSSC == 0 {
                return;
            }
            for s in lo..hi {
                *a.corrected.out().add(s) = WALL_KEEP;
            }
            // the running averages, once per step
            if new_step {
                let e = a.average_e;
                *a.tau.out().add(k) = (1.0 - e) * a.tau.read(k) + e * ut * ut;
                *a.u_tau_mean.out().add(k) = (1.0 - e) * a.u_tau_mean.read(k) + e * ut;
                let nu_sgs = a.nu_sgs.get();
                for s in lo..hi {
                    let c = ld(cells, s) as usize;
                    let p = u.at(c);
                    let v = [p[0] - uw[0], p[1] - uw[1], p[2] - uw[2]];
                    let pr = [
                        v[0] * v[0],
                        v[1] * v[1],
                        v[2] * v[2],
                        v[0] * v[1],
                        v[0] * v[2],
                        v[1] * v[2],
                    ];
                    *a.mean.x.out().add(s) = (1.0 - e) * a.mean.x.read(s) + e * v[0];
                    *a.mean.y.out().add(s) = (1.0 - e) * a.mean.y.read(s) + e * v[1];
                    *a.mean.z.out().add(s) = (1.0 - e) * a.mean.z.read(s) + e * v[2];
                    for (q, x) in a.product.iter().zip(pr) {
                        *q.out().add(s) = (1.0 - e) * q.read(s) + e * x;
                    }
                    *a.nu_mean.out().add(s) = (1.0 - e) * a.nu_mean.read(s) + e * ld(nu_sgs, c);
                }
            }
            // the correction needs the cell above the exchange layer and a
            // settled average
            if m < exchange + 1 || a.flags & WALL_SETTLED == 0 {
                return;
            }
            let mean = |j: usize| {
                [
                    a.mean.x.read(lo + j),
                    a.mean.y.read(lo + j),
                    a.mean.z.read(lo + j),
                ]
            };
            let me = mean(layer - 1);
            let men = dot(me, n);
            let mut et = [me[0] - men * n[0], me[1] - men * n[1], me[2] - men * n[2]];
            let l = dot(et, et).sqrt_of();
            if l <= 1e-12 {
                return;
            }
            et = [et[0] / l, et[1] / l, et[2] / l];
            let mut big_u = [0.0f64; WALL_MAX_DEPTH];
            for j in 0..m {
                *big_u.get_unchecked_mut(j) = dot(mean(j), et);
            }
            let cov = |j: usize| {
                // ⟨u_t' u_n'⟩ = e_tᵀ (⟨u uᵀ⟩ − ⟨u⟩⟨u⟩ᵀ) n
                let p = [
                    a.product[0].read(lo + j),
                    a.product[1].read(lo + j),
                    a.product[2].read(lo + j),
                    a.product[3].read(lo + j),
                    a.product[4].read(lo + j),
                    a.product[5].read(lo + j),
                ];
                let r = [[p[0], p[3], p[4]], [p[3], p[1], p[5]], [p[4], p[5], p[2]]];
                let mu = mean(j);
                let mut s = 0.0;
                for i in 0..3 {
                    for b in 0..3 {
                        s += et[i] * (r[i][b] - mu[i] * mu[b]) * n[b];
                    }
                }
                s
            };
            // dU/dy at cell j: the parabola through j−1, j, j+1 (the wall
            // U = 0 at y = 0 below the wall cell)
            let point = |j: isize| -> (f64, f64) {
                if j < 0 {
                    (0.0, 0.0)
                } else {
                    (ld(dist, lo + j as usize), ld(&big_u, j as usize))
                }
            };
            let slope = |j: usize| {
                let (y0, u0) = point(j as isize - 1);
                let (y1, u1) = point(j as isize);
                let (y2, u2) = point(j as isize + 1);
                let (p, q) = (y1 - y0, y2 - y1);
                (u2 - u1) * p / (q * (p + q)) + (u1 - u0) * q / (p * (p + q))
            };
            let top = layer; // the cell above the exchange layer
            let tau = a.tau.read(k);
            let ut_mean = a.u_tau_mean.read(k);
            let tau_top = (ld(a.nu.get(), lo + top) + a.nu_mean.read(lo + top))
                * slope_top(dist, lo, &big_u, top)
                - cov(top);
            let y_top = ld(dist, lo + top);
            for j in 0..layer {
                let y = ld(dist, lo + j);
                let t = tau + (tau_top - tau) * y / y_top;
                let g = slope(j);
                if g <= 1e-12 {
                    continue;
                }
                let mut v = (t + cov(j)) / g - ld(a.nu.get(), lo + j);
                // (held between 0 and the mixing-length value)
                let top_value = wm::KAPPA * ut_mean * y;
                if v < 0.0 {
                    v = 0.0;
                }
                if v > top_value {
                    v = top_value;
                }
                *a.corrected.out().add(lo + j) = v;
            }
        }
    }
}

/// The corrected ν_sgs of slot `s` into its cell (TSSC); the columns share
/// no cells, so a cell is written by one slot.
pub struct WallModelCells;
impl Entry for WallModelCells {
    type Args = WallModelArgs;
    const NAME: &'static str = "wall_model_cells";
    #[inline(always)]
    unsafe fn run(s: usize, a: &WallModelArgs) {
        // SAFETY: guaranteed by the caller: s below the number of slots,
        // its cell inside ν_sgs, no cell in two slots.
        unsafe {
            let v = ld(a.corrected.get(), s);
            if v != WALL_KEEP {
                *a.nu_sgs.out().add(ld(a.cells.get(), s) as usize) = v;
            }
        }
    }
}

// SAFETY: the argument blocks hold plain addresses and numbers; sharing
// them between threads is what a launch does.
unsafe impl Send for HybridArgs {}
// SAFETY: see above.
unsafe impl Sync for HybridArgs {}
// SAFETY: see above.
unsafe impl Send for SyntheticArgs {}
// SAFETY: see above.
unsafe impl Sync for SyntheticArgs {}
// SAFETY: see above.
unsafe impl Send for WallModelArgs {}
// SAFETY: see above.
unsafe impl Sync for WallModelArgs {}

#[cfg(test)]
mod tests {
    extern crate std;

    use super::*;

    fn r(v: &[f64]) -> Raw<f64> {
        Raw::new(v.as_ptr() as u64, v.len())
    }

    fn ru(v: &[u32]) -> Raw<u32> {
        Raw::new(v.as_ptr() as u64, v.len())
    }

    fn r3(v: &[std::vec::Vec<f64>; 3]) -> Raw3 {
        Raw3 {
            x: r(&v[0]),
            y: r(&v[1]),
            z: r(&v[2]),
        }
    }

    fn zeros(n: usize) -> [std::vec::Vec<f64>; 3] {
        [std::vec![0.0; n], std::vec![0.0; n], std::vec![0.0; n]]
    }

    /// One unit cube with six boundary faces: Δ_SLA of a plane shear layer
    /// is 0.1/√3 (the vorticity along z turns the face centroids ±½ e_x and
    /// ±½ e_y into each other, largest distance 1; F_KH = 0.1 where the
    /// vortex tilting vanishes), the largest extent without vorticity; the
    /// blend takes ν_σ = 0 of the plane shear.
    #[test]
    fn the_hybrid_length_of_a_cube_in_plane_shear() {
        let owner = [0u32; 6];
        let cell_ptr = [0u32, 6];
        let cell_faces = [0u32, 1, 2, 3, 4, 5];
        let fx = [
            std::vec![1.0, 0.0, 0.5, 0.5, 0.5, 0.5],
            std::vec![0.5, 0.5, 1.0, 0.0, 0.5, 0.5],
            std::vec![0.5, 0.5, 0.5, 0.5, 1.0, 0.0],
        ];
        let cx = [std::vec![0.5], std::vec![0.5], std::vec![0.5]];
        let m = Mesh {
            n_cells: 1,
            n_faces: 6,
            n_interior: 0,
            owner: ru(&owner),
            cell_ptr: ru(&cell_ptr),
            cell_faces: ru(&cell_faces),
            face_centroid: r3(&fx),
            cell_centroid: r3(&cx),
            ..Default::default()
        };
        let mut g = [zeros(1), zeros(1), zeros(1)];
        let grad = |g: &[[std::vec::Vec<f64>; 3]; 3]| RawGrad {
            g: [r3(&g[0]), r3(&g[1]), r3(&g[2])],
        };
        let (mut vtm, h_max, mut delta) = ([7.0], [0.9], [0.0]);
        let (les, mut nu_t) = ([0.25], [4.0]);
        let args =
            |g: &[[std::vec::Vec<f64>; 3]; 3], vtm: &mut [f64], d: &mut [f64], nt: &mut [f64]| {
                HybridArgs {
                    m,
                    grad_u: grad(g),
                    vtm: Raw::new(vtm.as_mut_ptr() as u64, 1),
                    h_max: r(&h_max),
                    delta: Raw::new(d.as_mut_ptr() as u64, 1),
                    les: r(&les),
                    constant: sgs::default_constant(sgs::SIGMA),
                    nu_t: Raw::new(nt.as_mut_ptr() as u64, 1),
                }
            };
        // no vorticity: the largest extent
        let a = args(&g, &mut vtm, &mut delta, &mut nu_t);
        // SAFETY: cell 0 of one cell, the arrays above.
        unsafe {
            HybridTilting::run(0, &a);
            HybridLength::run(0, &a);
        }
        assert_eq!((vtm[0], delta[0]), (0.0, 0.9));
        // du_x/dy = 2
        g[0][1][0] = 2.0;
        let a = args(&g, &mut vtm, &mut delta, &mut nu_t);
        // SAFETY: as above.
        unsafe {
            HybridTilting::run(0, &a);
            HybridLength::run(0, &a);
            HybridBlend::run(0, &a);
        }
        assert_eq!(vtm[0], 0.0);
        assert!((delta[0] - 0.1 / 3f64.sqrt()).abs() < 1e-15, "{}", delta[0]);
        // ν_σ = 0 in a plane shear: (1 − f_d) ν_t
        assert!((nu_t[0] - 3.0).abs() < 1e-12, "{}", nu_t[0]);
    }

    /// One eddy on two inlet faces: the tent functions of SEM give
    /// 1.5^{3/2} ε at the eddy centre, the vector potential ∇φ × ε beside
    /// it; U + a u* c goes to the mapped boundary faces and to the output.
    #[test]
    fn the_synthetic_inflow_of_one_eddy() {
        let sig = 0.2;
        let x = [
            std::vec![0.0, 0.0],
            std::vec![0.0, 0.1],
            std::vec![0.0, 0.0],
        ];
        let base = [
            std::vec![1.0, 1.0],
            std::vec![0.0, 0.0],
            std::vec![0.0, 0.0],
        ];
        let map = [3u32, 1];
        let eddies = [0.0, 0.0, 0.0, 1.0, -1.0, 1.0];
        let run = |method: u64| {
            let mut ub = zeros(5);
            let mut out = zeros(2);
            let a = SyntheticArgs {
                x: r3(&x),
                base: r3(&base),
                map: ru(&map),
                eddies: r(&eddies),
                n_eddies: 1,
                method,
                sigma: sig,
                c: 2.0,
                a: [0.1, 0.0, 0.1, 0.0, 0.0, 0.1],
                ub: Raw3 {
                    x: Raw::new(ub[0].as_mut_ptr() as u64, 5),
                    y: Raw::new(ub[1].as_mut_ptr() as u64, 5),
                    z: Raw::new(ub[2].as_mut_ptr() as u64, 5),
                },
                out: Raw3 {
                    x: Raw::new(out[0].as_mut_ptr() as u64, 2),
                    y: Raw::new(out[1].as_mut_ptr() as u64, 2),
                    z: Raw::new(out[2].as_mut_ptr() as u64, 2),
                },
            };
            for k in 0..2 {
                // SAFETY: two inlet faces, five boundary faces, one eddy.
                unsafe { SyntheticInflow::run(k, &a) };
            }
            (ub, out)
        };
        let (ub, out) = run(SYNTHETIC_SEM);
        // face 0 at the eddy centre: f = 1.5^{3/2}
        let f = 1.5f64.powf(1.5);
        let want = [1.0 + 0.1 * 2.0 * f, -0.1 * 2.0 * f, 0.1 * 2.0 * f];
        for d in 0..3 {
            assert!((out[d][0] - want[d]).abs() < 1e-14, "{d}: {}", out[d][0]);
            assert_eq!(ub[d][3], out[d][0]);
            assert_eq!(ub[d][1], out[d][1]);
            // the other boundary faces are not touched
            assert_eq!((ub[d][0], ub[d][2], ub[d][4]), (0.0, 0.0, 0.0));
        }
        // face 1 half an eddy size away in y: f = 1.5 · 0.5 · 1.5^{1/2} … one
        // factor (1 − ½)
        assert!((out[0][1] - (1.0 + 0.1 * 2.0 * f * 0.5)).abs() < 1e-14);
        let (_, out) = run(SYNTHETIC_DIVERGENCE_FREE);
        // at the centre ∇φ = 0
        assert_eq!((out[0][0], out[1][0], out[2][0]), (1.0, 0.0, 0.0));
        // r = (0, σ/2, 0): g = −4 (1 − ¼)/σ², ∇φ = (0, g σ/2, 0), ∇φ × ε
        let gy = -4.0 * 0.75 / (sig * sig) * 0.1;
        let c = [gy * 1.0, 0.0, -gy * 1.0];
        let want = [1.0 + 0.1 * 2.0 * c[0], 0.0, 0.1 * 2.0 * c[2]];
        for d in 0..3 {
            assert!((out[d][1] - want[d]).abs() < 1e-12, "{d}: {}", out[d][1]);
        }
    }

    /// One column of four cells: u_τ and μ_w are those of the equilibrium
    /// model at the exchange point; the time filter starts from the
    /// velocity; TSSC keeps ν_sgs until its averages are settled and then
    /// puts a value between 0 and κ u_τ y into the cells below the exchange
    /// point.
    #[test]
    fn the_wall_model_of_one_column() {
        let (nu, rho) = (1e-4, 1.2);
        let u = [
            std::vec![0.5, 0.8, 0.9, 1.0, 9.0],
            std::vec![0.1, 0.1, 0.1, 0.1, 0.0],
            std::vec![0.0; 5],
        ];
        let ub = zeros(2);
        let (face, ptr, cells) = ([1u32], [0u32, 4], [0u32, 1, 2, 3]);
        let dist = [0.05, 0.15, 0.25, 0.35];
        let normal = [std::vec![0.0], std::vec![1.0], std::vec![0.0]];
        let (rhos, nus) = ([rho; 4], [nu; 4]);
        let mut nu_sgs = [1e-3, 2e-3, 3e-3, 4e-3, 5e-3];
        let mut filtered = zeros(1);
        let (mut u_tau, mut wall) = ([0.0], [0.0, 0.0]);
        let mut mean = zeros(4);
        let mut product = [[0.0; 4]; 6];
        let (mut nu_mean, mut tau, mut ut_mean, mut corrected) = ([0.0; 4], [0.0], [0.0], [0.0; 4]);
        let rw = |v: &mut [f64]| Raw::<f64>::new(v.as_mut_ptr() as u64, v.len());
        let mut args = WallModelArgs {
            u: r3(&u),
            ub: r3(&ub),
            nu_sgs: rw(&mut nu_sgs),
            face: ru(&face),
            ptr: ru(&ptr),
            cells: ru(&cells),
            dist: r(&dist),
            normal: r3(&normal),
            rho: r(&rhos),
            nu: r(&nus),
            layer: 3,
            flags: WALL_NEW_STEP | WALL_FILTER | WALL_FILTER_START,
            filter_e: 0.25,
            average_e: 1.0,
            filtered: Raw3 {
                x: rw(&mut filtered[0]),
                y: rw(&mut filtered[1]),
                z: rw(&mut filtered[2]),
            },
            u_tau: rw(&mut u_tau),
            wall: rw(&mut wall),
            mean: Raw3 {
                x: rw(&mut mean[0]),
                y: rw(&mut mean[1]),
                z: rw(&mut mean[2]),
            },
            product: [
                rw(&mut product[0]),
                rw(&mut product[1]),
                rw(&mut product[2]),
                rw(&mut product[3]),
                rw(&mut product[4]),
                rw(&mut product[5]),
            ],
            nu_mean: rw(&mut nu_mean),
            tau: rw(&mut tau),
            u_tau_mean: rw(&mut ut_mean),
            corrected: rw(&mut corrected),
        };
        // SAFETY: column 0 of one, four slots, the arrays above.
        unsafe { WallModelColumns::run(0, &args) };
        // the tangential velocity at the third cell (the normal part 0.1
        // is taken off), filtered from itself
        let ut = wm::friction_velocity(0.9, 0.25, nu, wm::KAPPA, wm::A_PLUS);
        assert!(
            ut > 0.0 && (u_tau[0] - ut).abs() < 1e-12 * ut,
            "{}",
            u_tau[0]
        );
        assert!((filtered[0][0] - 0.9).abs() < 1e-15 && filtered[1][0].abs() < 1e-15);
        let mu_w = rho * ut * ut * 0.05 / 0.5;
        assert!(
            (wall[1] - mu_w).abs() < 1e-12 * mu_w && wall[0] == 0.0,
            "{wall:?}"
        );
        // TSSC, first step: the averages are the values, no correction yet
        args.flags = WALL_NEW_STEP | WALL_TSSC;
        // SAFETY: as above.
        unsafe { WallModelColumns::run(0, &args) };
        assert_eq!(corrected, [WALL_KEEP; 4]);
        assert_eq!((mean[0][1], mean[1][1], nu_mean[2]), (0.8, 0.1, 3e-3));
        assert_eq!(product[3][1], 0.8 * 0.1);
        let ut3 = u_tau[0];
        assert!((tau[0] - ut3 * ut3).abs() < 1e-18 && ut_mean[0] == ut3);
        // settled: the cells below the exchange point take the corrected
        // value, the cell above keeps its own
        args.flags = WALL_TSSC | WALL_SETTLED;
        // SAFETY: as above; four slots, their cells inside ν_sgs.
        unsafe {
            WallModelColumns::run(0, &args);
            for s in 0..4 {
                WallModelCells::run(s, &args);
            }
        }
        for j in 0..3 {
            let top = wm::KAPPA * ut3 * dist[j];
            assert!(
                corrected[j] >= 0.0 && corrected[j] <= top,
                "{j}: {}",
                corrected[j]
            );
            assert_eq!(nu_sgs[j], corrected[j]);
        }
        assert_eq!(
            (corrected[3], nu_sgs[3], nu_sgs[4]),
            (WALL_KEEP, 4e-3, 5e-3)
        );
    }
}
