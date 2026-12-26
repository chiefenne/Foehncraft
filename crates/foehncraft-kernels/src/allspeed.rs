//! The terms of the all-speed compressible form (step 33) in the pressure
//! correction, on the device (GPU plan G1b): the compressibility terms of
//! the pressure-correction rows, the density part of the flux correction,
//! the faces with a supersonic outflow, the mass part of the shock flux and
//! the momentum of a time step after the density refresh; and (GPU plan
//! G1c) the boundary temperature and the Mach test of the density refresh
//! and the shock-flux parts of the face coefficients.
//!
//! Each body does, for its index, the arithmetic of the host loop it
//! replaces (`foehncraft-flow`, `compressible.rs`) in the same order, so a
//! run gives the same numbers bit for bit on the CPU as before and on the
//! GPU as on the CPU (D31). Every output is written by one index.

use crate::entry::{Entry, Mesh, Raw, Raw3, RawGrad};
use crate::fv::Topology;
use crate::{ld, unpack_face};

/// No storage term in the rows (a steady run without the step per cell).
pub const STORAGE_NONE: u64 = 0;
/// The storage term s ψ V of a time step, s = a₀/Δt.
pub const STORAGE_STEP: u64 = 1;
/// The storage term ψ V/Δτ_P of the step per cell of a steady run (stage
/// AS9a), 1/Δτ_P per cell.
pub const STORAGE_LOCAL: u64 = 2;

/// Arguments of [`AllSpeedRows`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct AllSpeedRowArgs {
    /// Mesh (connectivity, matrix layout, volumes, the cell density ρ).
    pub m: Mesh,
    /// The predicted mass flux per face.
    pub flux: Raw<f64>,
    /// ψ/ρ per cell: 1/(γ p) in a time step, 1/p in a steady run (or the
    /// values of a real gas).
    pub inv_p: Raw<f64>,
    /// Which storage term: [`STORAGE_NONE`], [`STORAGE_STEP`] or
    /// [`STORAGE_LOCAL`].
    pub storage: u64,
    /// s = a₀/Δt of [`STORAGE_STEP`].
    pub s: f64,
    /// 1/Δτ_P per cell of [`STORAGE_LOCAL`].
    pub local: Raw<f64>,
    /// k_f of the shock flux per interior face (empty: no shock flux).
    pub shock_k: Raw<f64>,
    /// 1 on the boundary faces with a supersonic outflow, 0 elsewhere
    /// (empty: none).
    pub open: Raw<f64>,
    /// The pressure-correction matrix (SELL), updated in place.
    pub val: Raw<f64>,
    /// Output: Σ|a_N|/|a_P| per cell (the diagonal dominance of its row,
    /// 0 where it is not a number).
    pub ratio: Raw<f64>,
}

/// The compressibility terms of row `c` of the pressure correction (stage
/// AS1, AS3, AS3b, AS9a): the storage ψ V a₀/Δt (or ψ V/Δτ_P) on the
/// diagonal, the convection Σ ±ṁ (ψ/ρ)_u p′_u upwind, the mass part
/// k (ρ_P − ρ_N) of the shock flux with ρ′ = ψ p′, and the density of a
/// face with a supersonic outflow, which follows the pressure of its cell.
/// The ratio of the row is that of the terms before the outflow faces.
pub struct AllSpeedRows;
impl Entry for AllSpeedRows {
    type Args = AllSpeedRowArgs;
    const NAME: &'static str = "all_speed_rows";
    #[inline(always)]
    unsafe fn run(c: usize, a: &AllSpeedRowArgs) {
        // SAFETY: guaranteed by the caller: c < n_cells; the arrays of the
        // mesh, `flux`, `inv_p`, `local`, `shock_k` and `open` cover their
        // indices; row c's slots of `val` and `ratio[c]` are written by
        // index c only.
        unsafe {
            let topo: Topology = a.m.topo();
            let layout = a.m.layout();
            let (flux, inv_p, rho) = (a.flux.get(), a.inv_p.get(), a.m.rho.get());
            let vol = a.m.volume.get();
            let shock = a.shock_k.get();
            let open = a.open.get();
            let val = a.val.out();
            let ni = topo.n_interior;
            let mut diag = match a.storage {
                STORAGE_STEP => a.s * ld(vol, c) * ld(rho, c) * ld(inv_p, c),
                STORAGE_LOCAL => {
                    let l = if c < a.local.len as usize {
                        ld(a.local.get(), c)
                    } else {
                        0.0
                    };
                    l * ld(vol, c) * ld(rho, c) * ld(inv_p, c)
                }
                _ => 0.0,
            };
            let lo = ld(topo.cell_ptr, c) as usize;
            let hi = ld(topo.cell_ptr, c + 1) as usize;
            let mut j = 1;
            let mut off = 0.0;
            let mut k = lo;
            while k < hi {
                let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
                k += 1;
                if f >= ni {
                    continue;
                }
                let pos = layout.pos(c, j);
                let out = if is_nb { -ld(flux, f) } else { ld(flux, f) };
                let other = if is_nb {
                    ld(topo.owner, f)
                } else {
                    ld(topo.neighbour, f)
                } as usize;
                if out > 0.0 {
                    diag += out * ld(inv_p, c);
                } else {
                    *val.add(pos) += out * ld(inv_p, other);
                }
                if !shock.is_empty() {
                    let kf = ld(shock, f);
                    if kf > 0.0 {
                        diag += kf * ld(rho, c) * ld(inv_p, c);
                        *val.add(pos) -= kf * ld(rho, other) * ld(inv_p, other);
                    }
                }
                off += (*val.add(pos)).abs();
                j += 1;
            }
            let pos = layout.pos(c, 0);
            *val.add(pos) += diag;
            let r = off / (*val.add(pos)).abs().max(f64::MIN_POSITIVE);
            *a.ratio.out().add(c) = if r.is_nan() { 0.0 } else { r };
            if !open.is_empty() {
                let mut k = lo;
                while k < hi {
                    let (f, _) = unpack_face(ld(topo.cell_faces, k));
                    k += 1;
                    if f >= ni && ld(open, f - ni) != 0.0 && ld(flux, f) > 0.0 {
                        *val.add(pos) += ld(flux, f) * ld(inv_p, c);
                    }
                }
            }
        }
    }
}

/// Arguments of [`AllSpeedFluxes`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct AllSpeedFluxArgs {
    /// Mesh (connectivity, the cell density ρ).
    pub m: Mesh,
    /// The predicted mass flux of the rows per face.
    pub flux: Raw<f64>,
    /// ψ/ρ per cell.
    pub inv_p: Raw<f64>,
    /// The pressure correction p′ per cell.
    pub pc: Raw<f64>,
    /// k_f of the shock flux per interior face (empty: no shock flux).
    pub shock_k: Raw<f64>,
    /// 1 on the boundary faces with a supersonic outflow (empty: none).
    pub open: Raw<f64>,
    /// The corrected mass flux per face, updated in place.
    pub mc: Raw<f64>,
    /// The shock flux per interior face, updated in place with its part
    /// k (ρ′_P − ρ′_N) (with `shock_k`).
    pub shock_flux: Raw<f64>,
    /// The flux whose direction picks the upwind cell of an interior face
    /// (GPU plan G3: on a deforming mesh the flux of the rows relative to
    /// the moving faces, as in the host loop); empty: `flux` itself.
    pub carried: Raw<f64>,
}

/// The density part of the flux correction of face `f` (stage AS1): ṁ*
/// (ψ/ρ)_u p′_u from the upwind cell u of ṁ* (of the flux relative to the
/// face on a deforming mesh, stage AS4); the part
/// k (ρ_P ψ_P p′_P − ρ_N ψ_N p′_N) of the shock flux (stage AS3b) on an
/// interior face; ṁ* (ψ/ρ)_P p′_P on a face with a supersonic outflow
/// (stage AS3).
pub struct AllSpeedFluxes;
impl Entry for AllSpeedFluxes {
    type Args = AllSpeedFluxArgs;
    const NAME: &'static str = "all_speed_fluxes";
    #[inline(always)]
    unsafe fn run(f: usize, a: &AllSpeedFluxArgs) {
        // SAFETY: guaranteed by the caller: f < n_faces; `mc[f]` and
        // `shock_flux[f]` are written by index f only.
        unsafe {
            let topo: Topology = a.m.topo();
            let (flux, inv_p, pc) = (a.flux.get(), a.inv_p.get(), a.pc.get());
            let ni = topo.n_interior;
            let m = ld(flux, f);
            let o = ld(topo.owner, f) as usize;
            if f < ni {
                let n = ld(topo.neighbour, f) as usize;
                let carried = a.carried.get();
                let c = if carried.is_empty() {
                    m
                } else {
                    ld(carried, f)
                };
                let u = if c >= 0.0 { o } else { n };
                let mut corrected = a.mc.read(f);
                corrected += m * ld(inv_p, u) * ld(pc, u);
                let shock = a.shock_k.get();
                if !shock.is_empty() {
                    let k = ld(shock, f);
                    if k != 0.0 {
                        let rho = a.m.rho.get();
                        let more = k
                            * (ld(rho, o) * ld(inv_p, o) * ld(pc, o)
                                - ld(rho, n) * ld(inv_p, n) * ld(pc, n));
                        corrected += more;
                        *a.shock_flux.out().add(f) = a.shock_flux.read(f) + more;
                    }
                }
                *a.mc.out().add(f) = corrected;
            } else {
                let open = a.open.get();
                if !open.is_empty() && ld(open, f - ni) != 0.0 && m > 0.0 {
                    *a.mc.out().add(f) = a.mc.read(f) + m * ld(inv_p, o) * ld(pc, o);
                }
            }
        }
    }
}

/// [`AllSpeedFaces`]: zero the pressure-correction coefficient of the faces
/// with a supersonic outflow (`cf`, per face).
pub const FACES_OPEN_COEFFICIENT: u64 = 0;
/// [`AllSpeedFaces`]: the boundary values of the pressure-correction
/// gradient, p′ of the cell on the faces with a supersonic outflow and zero
/// elsewhere (`out`, per boundary face, from `x` = p′).
pub const FACES_OPEN_CORRECTION: u64 = 1;
/// [`AllSpeedFaces`]: the mass part of the shock flux, `out` += `x` on the
/// interior faces whose k (`shock_k`) is not zero.
pub const FACES_SHOCK_ADD: u64 = 2;
/// [`AllSpeedFaces`]: the shock flux taken out of a Rhie–Chow difference,
/// `out` −= `s` `x` on the interior faces.
pub const FACES_SHOCK_MEMORY: u64 = 3;
/// [`AllSpeedFaces`] (G1c): `out` += `x` on the interior faces (on those
/// whose `shock_k` is not zero when `shock_k` is given): the shock-flux
/// parts of the face coefficients.
pub const FACES_ADD: u64 = 4;
/// [`AllSpeedFaces`] (G1c): `out` −= `x` on the interior faces (on those
/// whose `shock_k` is not zero when `shock_k` is given).
pub const FACES_SUBTRACT: u64 = 5;

/// Arguments of [`AllSpeedFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct AllSpeedFaceArgs {
    /// Mesh (connectivity).
    pub m: Mesh,
    /// Which operation (`FACES_*`); the launch runs over the boundary
    /// faces for the first two, over the interior faces for the others.
    pub op: u64,
    /// 1 on the boundary faces with a supersonic outflow.
    pub open: Raw<f64>,
    /// k_f of the shock flux per interior face.
    pub shock_k: Raw<f64>,
    /// Input values.
    pub x: Raw<f64>,
    /// Factor.
    pub s: f64,
    /// Output, updated in place (see the operations).
    pub out: Raw<f64>,
}

/// The face operations of the all-speed form that the host did on whole
/// downloaded arrays: the faces with a supersonic outflow (stage AS3) and
/// the mass part of the shock flux (stage AS3b).
pub struct AllSpeedFaces;
impl Entry for AllSpeedFaces {
    type Args = AllSpeedFaceArgs;
    const NAME: &'static str = "all_speed_faces";
    #[inline(always)]
    unsafe fn run(i: usize, a: &AllSpeedFaceArgs) {
        // SAFETY: guaranteed by the caller: i is a boundary face (the first
        // two operations) or an interior face (the others) of the arrays;
        // the output entry of index i is written by index i only.
        unsafe {
            let ni = a.m.n_interior as usize;
            match a.op {
                FACES_OPEN_COEFFICIENT => {
                    if ld(a.open.get(), i) != 0.0 {
                        *a.out.out().add(ni + i) = 0.0;
                    }
                }
                FACES_OPEN_CORRECTION => {
                    *a.out.out().add(i) = if ld(a.open.get(), i) != 0.0 {
                        ld(a.x.get(), ld(a.m.owner.get(), ni + i) as usize)
                    } else {
                        0.0
                    };
                }
                FACES_SHOCK_ADD => {
                    if ld(a.shock_k.get(), i) != 0.0 {
                        *a.out.out().add(i) = a.out.read(i) + ld(a.x.get(), i);
                    }
                }
                FACES_ADD | FACES_SUBTRACT => {
                    let only = a.shock_k.get();
                    if only.is_empty() || ld(only, i) != 0.0 {
                        let x = ld(a.x.get(), i);
                        *a.out.out().add(i) = if a.op == FACES_ADD {
                            a.out.read(i) + x
                        } else {
                            a.out.read(i) - x
                        };
                    }
                }
                _ => {
                    *a.out.out().add(i) = a.out.read(i) - a.s * ld(a.x.get(), i);
                }
            }
        }
    }
}

/// Arguments of [`AllSpeedMomentum`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct AllSpeedMomentumArgs {
    /// a₀ of the time scheme.
    pub a0: f64,
    /// Δt.
    pub dt: f64,
    /// D^C per cell.
    pub dc: Raw<f64>,
    /// ρ per cell after the density refresh.
    pub rho: Raw<f64>,
    /// ρ per cell before it.
    pub before: Raw<f64>,
    /// The velocity components, scaled in place.
    pub u: [Raw<f64>; 3],
}

/// The velocity of cell `c` after the density refresh of a pressure
/// correction in a time step (stage AS4c): u/(1 + a₀ D^C/Δt (ρ − ρ_before)),
/// unchanged where the factor is not above 0.1 or not finite.
pub struct AllSpeedMomentum;
impl Entry for AllSpeedMomentum {
    type Args = AllSpeedMomentumArgs;
    const NAME: &'static str = "all_speed_momentum";
    #[inline(always)]
    unsafe fn run(c: usize, a: &AllSpeedMomentumArgs) {
        // SAFETY: guaranteed by the caller: c < n_cells of every array;
        // index c only.
        unsafe {
            let f = 1.0
                + a.a0 * ld(a.dc.get(), c) / a.dt * (ld(a.rho.get(), c) - ld(a.before.get(), c));
            let factor = if f > 0.1 && f.is_finite() {
                1.0 / f
            } else {
                1.0
            };
            for u in a.u {
                *u.out().add(c) = u.read(c) * factor;
            }
        }
    }
}

/// [`AllSpeedDensity`]: the temperature of the boundary faces,
/// `out[b] = a[b] x[owner] + b[b]` (one index per boundary face).
pub const DENSITY_BOUNDARY_TEMPERATURE: u64 = 0;
/// [`AllSpeedDensity`]: the Mach test of the face densities, `out[f]` = 1
/// where M = |ṁ|/(ρ_f |S| c̄) of interior face f is above `limit`, 0
/// elsewhere (also where M is not a number), with c̄ the interpolated speed
/// of sound `x` per cell (one index per interior face).
pub const DENSITY_MACH: u64 = 1;

/// Arguments of [`AllSpeedDensity`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct AllSpeedDensityArgs {
    /// Mesh (connectivity, face areas, weights, the face density ρ_f).
    pub m: Mesh,
    /// Which operation (`DENSITY_*`).
    pub op: u64,
    /// a of T_b = a T_P + b per boundary face.
    pub a: Raw<f64>,
    /// b of T_b = a T_P + b per boundary face.
    pub b: Raw<f64>,
    /// The values per cell: T, or the speed of sound.
    pub x: Raw<f64>,
    /// The mass flux per face.
    pub flux: Raw<f64>,
    /// The Mach number of the test.
    pub limit: f64,
    /// Output (see the operations).
    pub out: Raw<f64>,
}

/// The parts of the density refresh of the all-speed form that took whole
/// arrays to the host (GPU plan G1c): the temperature of the boundary
/// faces (the boundary densities) and the test whether a face is fast
/// enough for the upwind-biased face density (stage AS3).
pub struct AllSpeedDensity;
impl Entry for AllSpeedDensity {
    type Args = AllSpeedDensityArgs;
    const NAME: &'static str = "all_speed_density";
    #[inline(always)]
    unsafe fn run(i: usize, a: &AllSpeedDensityArgs) {
        // SAFETY: guaranteed by the caller: i is a boundary face (the first
        // operation) or an interior face (the second) of the arrays; out[i]
        // is written by index i only.
        unsafe {
            let ni = a.m.n_interior as usize;
            let x = a.x.get();
            if a.op == DENSITY_BOUNDARY_TEMPERATURE {
                let o = ld(a.m.owner.get(), ni + i) as usize;
                *a.out.out().add(i) = ld(a.a.get(), i) * ld(x, o) + ld(a.b.get(), i);
                return;
            }
            let (o, n) = (
                ld(a.m.owner.get(), i) as usize,
                ld(a.m.neighbour.get(), i) as usize,
            );
            let w = ld(a.m.weight.get(), i);
            let c = w * ld(x, o) + (1.0 - w) * ld(x, n);
            let s = a.m.area.v().at(i);
            let area = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
            let m = ld(a.flux.get(), i);
            let mach = m.abs() / (ld(a.m.rho_face.get(), i) * area * c);
            *a.out.out().add(i) = if mach > a.limit { 1.0 } else { 0.0 };
        }
    }
}

/// [`AllSpeedEnergy`] (G1d): the kinetic energy K = ½|u|² per cell
/// (`kc`, one index per cell).
pub const ENERGY_KINETIC: u64 = 0;
/// [`AllSpeedEnergy`] (G1d): the limited linear reconstruction of K per
/// cell (`grad`, `phi`, one index per cell): the Green–Gauss gradient with
/// the face values of K (interpolated, the boundary velocity on a boundary
/// face) and the limiter of the neighbourhood bounds with `eps2`.
pub const ENERGY_RECONSTRUCT: u64 = 1;
/// [`AllSpeedEnergy`] (G1d): what face f gives its owner (`out`) and its
/// neighbour (`into`): the viscous work and the kinetic energy carried by
/// the flux; on a boundary face also the parts of the ledger (`parts`:
/// the viscous work, then −ṁ K_f, per boundary face). One index per face.
pub const ENERGY_FACES: u64 = 2;
/// [`AllSpeedEnergy`] (G1d): q of cell c, the parts of its faces added in
/// the order of its faces (`q`, one index per cell).
pub const ENERGY_CELLS: u64 = 3;

/// [`AllSpeedEnergy`]: no limiter (ψ = 1).
pub const LIMIT_NONE: u64 = 0;
/// [`AllSpeedEnergy`]: Venkatakrishnan's function.
pub const LIMIT_VENKATAKRISHNAN: u64 = 1;
/// [`AllSpeedEnergy`]: Barth–Jespersen's function.
pub const LIMIT_BARTH_JESPERSEN: u64 = 2;

/// Arguments of [`AllSpeedEnergy`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct AllSpeedEnergyArgs {
    /// Mesh (connectivity, geometry, periodic shifts).
    pub m: Mesh,
    /// Which operation (`ENERGY_*`).
    pub op: u64,
    /// The velocity per cell.
    pub u: Raw3,
    /// The velocity per boundary face.
    pub ub: Raw3,
    /// The velocity gradient per cell, `g.g[i]` = ∇u_i.
    pub g: RawGrad,
    /// The viscosity per face.
    pub mu: Raw<f64>,
    /// The convecting mass flux per face.
    pub flux: Raw<f64>,
    /// K per cell.
    pub kc: Raw<f64>,
    /// The gradient of K per cell.
    pub grad: Raw3,
    /// The limiter of K per cell.
    pub phi: Raw<f64>,
    /// 1: the reconstruction of the linear-upwind energy scheme; 0: the
    /// value of the upwind cell.
    pub second: u64,
    /// Which limiter (`LIMIT_*`).
    pub limiter: u64,
    /// ε² of Venkatakrishnan's function.
    pub eps2: f64,
    /// What a face gives its owner, per face.
    pub out: Raw<f64>,
    /// What an interior face gives its neighbour.
    pub into: Raw<f64>,
    /// The ledger parts per boundary face: viscous work (first n_b), then
    /// −ṁ K_f (next n_b).
    pub parts: Raw<f64>,
    /// The source per cell (W, before the division by the volume).
    pub q: Raw<f64>,
}

/// K of face `f` seen from cell `c` (the reconstruction of the cell).
///
/// # Safety
/// The arrays of `a` cover `c` and `f`.
#[inline(always)]
unsafe fn k_at(a: &AllSpeedEnergyArgs, c: usize, f: usize) -> f64 {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let kc = ld(a.kc.get(), c);
        if a.second == 0 {
            return kc;
        }
        let (xc, xf, g) = (a.m.cell_centroid.v(), a.m.face_centroid.v(), a.grad.v());
        let gc = g.at(c);
        let (pc, pf) = (xc.at(c), xf.at(f));
        let slope = gc[0] * (pf[0] - pc[0]) + gc[1] * (pf[1] - pc[1]) + gc[2] * (pf[2] - pc[2]);
        kc + ld(a.phi.get(), c) * slope
    }
}

/// The face value of K for the gradient: interpolated on an interior face,
/// that of the boundary velocity on a boundary face.
///
/// # Safety
/// The arrays of `a` cover `f` and its cells.
#[inline(always)]
unsafe fn k_face(a: &AllSpeedEnergyArgs, f: usize) -> f64 {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let ni = a.m.n_interior as usize;
        let kc = a.kc.get();
        if f < ni {
            let w = ld(a.m.weight.get(), f);
            let (o, n) = (
                ld(a.m.owner.get(), f) as usize,
                ld(a.m.neighbour.get(), f) as usize,
            );
            w * ld(kc, o) + (1.0 - w) * ld(kc, n)
        } else {
            let b = f - ni;
            let v = a.ub.v().at(b);
            0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
        }
    }
}

/// The face loop of the source of the total energy of the all-speed form
/// (GPU plan G1d, `compressible.rs`, `total_energy_source`): the kinetic
/// energy, its limited reconstruction, the viscous work and the kinetic
/// energy carried by the flux per face, and their sum per cell in the
/// order of its faces.
pub struct AllSpeedEnergy;
impl Entry for AllSpeedEnergy {
    type Args = AllSpeedEnergyArgs;
    const NAME: &'static str = "all_speed_energy";
    #[inline(always)]
    unsafe fn run(i: usize, a: &AllSpeedEnergyArgs) {
        // SAFETY: guaranteed by the caller: i is a cell (KINETIC,
        // RECONSTRUCT, CELLS) or a face (FACES) of the arrays; every output
        // entry is written by its own index only.
        unsafe {
            let topo: Topology = a.m.topo();
            let ni = topo.n_interior;
            match a.op {
                ENERGY_KINETIC => {
                    let u = a.u.v().at(i);
                    *a.kc.out().add(i) = 0.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
                }
                ENERGY_RECONSTRUCT => {
                    let c = i;
                    let kc = a.kc.get();
                    let area = a.m.area.v();
                    let (lo_k, hi_k) = (
                        ld(topo.cell_ptr, c) as usize,
                        ld(topo.cell_ptr, c + 1) as usize,
                    );
                    let mut grad = [0.0; 3];
                    let own = ld(kc, c);
                    let (mut lo, mut hi) = (own, own);
                    let mut k = lo_k;
                    while k < hi_k {
                        let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
                        k += 1;
                        let vf = k_face(a, f);
                        let s = area.at(f);
                        for (gi, si) in grad.iter_mut().zip(s) {
                            if is_nb {
                                *gi -= vf * si;
                            } else {
                                *gi += vf * si;
                            }
                        }
                        let other = if f >= ni {
                            vf
                        } else if is_nb {
                            ld(kc, ld(topo.owner, f) as usize)
                        } else {
                            ld(kc, ld(topo.neighbour, f) as usize)
                        };
                        lo = lo.min(other);
                        hi = hi.max(other);
                    }
                    let v = ld(a.m.volume.get(), c);
                    for gi in grad.iter_mut() {
                        *gi /= v;
                    }
                    *a.grad.x.out().add(c) = grad[0];
                    *a.grad.y.out().add(c) = grad[1];
                    *a.grad.z.out().add(c) = grad[2];
                    let mut phi = 1.0_f64;
                    if a.limiter != LIMIT_NONE {
                        let (xc, xf) = (a.m.cell_centroid.v(), a.m.face_centroid.v());
                        let pc = xc.at(c);
                        let mut k = lo_k;
                        while k < hi_k {
                            let (f, _) = unpack_face(ld(topo.cell_faces, k));
                            k += 1;
                            let pf = xf.at(f);
                            let dminus = grad[0] * (pf[0] - pc[0])
                                + grad[1] * (pf[1] - pc[1])
                                + grad[2] * (pf[2] - pc[2]);
                            if dminus == 0.0 {
                                continue;
                            }
                            let dplus = if dminus > 0.0 { hi - own } else { lo - own };
                            let psi = if a.limiter == LIMIT_VENKATAKRISHNAN {
                                crate::fv::venkat_psi(dplus, dminus, a.eps2)
                            } else {
                                crate::fv::barth_jespersen_psi(dplus, dminus)
                            };
                            phi = phi.min(psi);
                        }
                    }
                    *a.phi.out().add(c) = phi;
                }
                ENERGY_FACES => {
                    let f = i;
                    let (kc, m, mu) = (a.kc.get(), ld(a.flux.get(), f), ld(a.mu.get(), f));
                    let u = a.u.v();
                    let s = a.m.area.v().at(f);
                    let o = ld(topo.owner, f) as usize;
                    if f < ni {
                        let n = ld(topo.neighbour, f) as usize;
                        let w = ld(a.m.weight.get(), f);
                        let (ko, kn) = (ld(kc, o), ld(kc, n));
                        let kf = if m >= 0.0 {
                            k_at(a, o, f)
                        } else {
                            k_at(a, n, f)
                        };
                        let xc = a.m.cell_centroid.v();
                        let (po, pn) = (xc.at(o), xc.at(n));
                        let mut dx = [pn[0] - po[0], pn[1] - po[1], pn[2] - po[2]];
                        let periodic = a.m.periodic as usize;
                        if f >= periodic {
                            let sh = a.m.shift.v().at(f - periodic);
                            dx[0] += sh[0];
                            dx[1] += sh[1];
                            dx[2] += sh[2];
                        }
                        let d2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
                        let (uo, un) = (u.at(o), u.at(n));
                        let mut gf = [[0.0; 3]; 3];
                        let mut uf = [0.0; 3];
                        for i in 0..3 {
                            let gi = a.g.g[i].v();
                            let (go, gn) = (gi.at(o), gi.at(n));
                            uf[i] = w * uo[i] + (1.0 - w) * un[i];
                            let mut along = 0.0;
                            for j in 0..3 {
                                gf[i][j] = w * go[j] + (1.0 - w) * gn[j];
                                along += gf[i][j] * dx[j];
                            }
                            let corr = (un[i] - uo[i] - along) / d2;
                            for j in 0..3 {
                                gf[i][j] += corr * dx[j];
                            }
                        }
                        let div = gf[0][0] + gf[1][1] + gf[2][2];
                        let mut work = 0.0;
                        for i in 0..3 {
                            let mut traction = -2.0 / 3.0 * div * s[i];
                            for j in 0..3 {
                                traction += (gf[i][j] + gf[j][i]) * s[j];
                            }
                            work += mu * traction * uf[i];
                        }
                        *a.out.out().add(f) = work - m * (kf - ko);
                        *a.into.out().add(f) = -work + m * (kf - kn);
                    } else {
                        let b = f - ni;
                        let nb = a.m.n_faces as usize - ni;
                        let vb = a.ub.v().at(b);
                        let ko = ld(kc, o);
                        let kf = if m >= 0.0 {
                            k_at(a, o, f)
                        } else {
                            0.5 * (vb[0] * vb[0] + vb[1] * vb[1] + vb[2] * vb[2])
                        };
                        // (only where the momentum row has a wall stress: the
                        // boundary velocity is that before the pressure
                        // correction, and on a symmetry or wedge plane next to
                        // the cell centre its lag gave a friction heat
                        // μ Δu |S|/d that kept a jet on a 2° wedge from
                        // settling)
                        let mut work = 0.0;
                        if ld(a.m.mom_kind.get(), b) == crate::flow::MOM_FIXED {
                            let s2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
                            let uo = u.at(o);
                            let du = [vb[0] - uo[0], vb[1] - uo[1], vb[2] - uo[2]];
                            let dn = (du[0] * s[0] + du[1] * s[1] + du[2] * s[2]) / s2;
                            let dgeo = ld(a.m.dgeo.get(), f);
                            for i in 0..3 {
                                work += mu * dgeo * (du[i] - dn * s[i]) * vb[i];
                            }
                        }
                        *a.out.out().add(f) = work - m * (kf - ko);
                        *a.parts.out().add(b) = work;
                        *a.parts.out().add(nb + b) = -m * kf;
                    }
                }
                _ => {
                    let c = i;
                    let (out, into) = (a.out.get(), a.into.get());
                    let (lo_k, hi_k) = (
                        ld(topo.cell_ptr, c) as usize,
                        ld(topo.cell_ptr, c + 1) as usize,
                    );
                    let mut q = 0.0;
                    let mut k = lo_k;
                    while k < hi_k {
                        let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
                        k += 1;
                        q += if is_nb { ld(into, f) } else { ld(out, f) };
                    }
                    *a.q.out().add(c) = q;
                }
            }
        }
    }
}

/// √x on every target (no_std), correctly rounded as the host's.
#[inline(always)]
fn sqrt(x: f64) -> f64 {
    foehncraft_core::math::sqrt(x)
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use std::vec;
    use std::vec::Vec;

    fn r(v: &[f64]) -> Raw<f64> {
        Raw::new(v.as_ptr() as u64, v.len())
    }

    fn w(v: &mut [f64]) -> Raw<f64> {
        Raw::new(v.as_mut_ptr() as u64, v.len())
    }

    #[test]
    fn faces_and_momentum() {
        // the momentum factor: 1 + a0 D/dt (rho - before), its inverse
        let (dc, rho, before) = ([0.5, 1.0], [1.2, 1.0], [1.0, 1.0]);
        let (mut ux, mut uy, mut uz) = ([2.0, 3.0], [4.0, 5.0], [6.0, 7.0]);
        let a = AllSpeedMomentumArgs {
            a0: 1.5,
            dt: 0.1,
            dc: r(&dc),
            rho: r(&rho),
            before: r(&before),
            u: [w(&mut ux), w(&mut uy), w(&mut uz)],
        };
        for c in 0..2 {
            // SAFETY: arrays of two cells.
            unsafe { AllSpeedMomentum::run(c, &a) };
        }
        let f = 1.0 + 1.5 * 0.5 / 0.1 * (1.2 - 1.0);
        assert_eq!(ux, [2.0 * (1.0 / f), 3.0]);
        assert_eq!(uy, [4.0 * (1.0 / f), 5.0]);
        assert_eq!(uz, [6.0 * (1.0 / f), 7.0]);
        // the shock memory: out -= s x
        let x = [1.0, -2.0];
        let mut out: Vec<f64> = vec![10.0, 20.0];
        let a = AllSpeedFaceArgs {
            m: Mesh::default(),
            op: FACES_SHOCK_MEMORY,
            open: Raw::EMPTY,
            shock_k: Raw::EMPTY,
            x: r(&x),
            s: 0.25,
            out: w(&mut out),
        };
        for f in 0..2 {
            // SAFETY: two interior faces.
            unsafe { AllSpeedFaces::run(f, &a) };
        }
        assert_eq!(out, [10.0 - 0.25 * 1.0, 20.0 - 0.25 * -2.0]);
    }

    #[test]
    fn density_refresh_parts() {
        // two cells, one interior face (0) and two boundary faces (1, 2)
        let owner: [u32; 3] = [0, 0, 1];
        let neighbour: [u32; 1] = [1];
        let weight = [0.25];
        let (ax, ay, az) = ([3.0, 1.0, 1.0], [4.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
        let rho_face = [1.5, 1.0, 1.0];
        let m = Mesh {
            n_cells: 2,
            n_faces: 3,
            n_interior: 1,
            owner: Raw::new(owner.as_ptr() as u64, 3),
            neighbour: Raw::new(neighbour.as_ptr() as u64, 1),
            weight: r(&weight),
            area: crate::entry::Raw3 {
                x: r(&ax),
                y: r(&ay),
                z: r(&az),
            },
            rho_face: r(&rho_face),
            ..Mesh::default()
        };
        // the boundary temperature a T_P + b
        let (ca, cb, t) = ([0.5, 1.0], [10.0, 0.0], [300.0, 400.0]);
        let mut out = vec![0.0; 2];
        let mut a = AllSpeedDensityArgs {
            m,
            op: DENSITY_BOUNDARY_TEMPERATURE,
            a: r(&ca),
            b: r(&cb),
            x: r(&t),
            flux: Raw::EMPTY,
            limit: 0.0,
            out: w(&mut out),
        };
        for fb in 0..2 {
            // SAFETY: two boundary faces.
            unsafe { AllSpeedDensity::run(fb, &a) };
        }
        assert_eq!(out, [0.5 * 300.0 + 10.0, 400.0]);
        // the Mach test: |m| / (rho_f |S| c), |S| = 5, c = 0.25 c_o + 0.75 c_n
        let sound = [300.0, 340.0];
        let c = 0.25 * 300.0 + 0.75 * 340.0;
        for (flux, expect) in [(0.85 * 1.5 * 5.0 * c, 0.0), (0.95 * 1.5 * 5.0 * c, 1.0)] {
            let fl = [-flux, 0.0, 0.0];
            let mut out = vec![7.0];
            a.op = DENSITY_MACH;
            a.x = r(&sound);
            a.flux = r(&fl);
            a.limit = 0.9;
            a.out = w(&mut out);
            // SAFETY: one interior face.
            unsafe { AllSpeedDensity::run(0, &a) };
            assert_eq!(out, [expect]);
        }
        // the shock coefficients: out += x, out -= x (only where `shock_k` is
        // not zero when it is given)
        let x = [2.0, 0.0];
        let only = [1.0, 0.0];
        let mut cp: Vec<f64> = vec![1.0, -0.0];
        let mut cn: Vec<f64> = vec![1.0, -0.0];
        for (op, out) in [(FACES_ADD, &mut cp), (FACES_SUBTRACT, &mut cn)] {
            let a = AllSpeedFaceArgs {
                m: Mesh::default(),
                op,
                open: Raw::EMPTY,
                shock_k: r(&only),
                x: r(&x),
                s: 0.0,
                out: w(out),
            };
            for f in 0..2 {
                // SAFETY: two interior faces.
                unsafe { AllSpeedFaces::run(f, &a) };
            }
        }
        assert_eq!(cp[0], 3.0);
        assert_eq!(cn[0], -1.0);
        // (a face left out keeps the sign of its zero)
        assert!(cp[1] == 0.0 && cp[1].is_sign_negative());
        assert!(cn[1] == 0.0 && cn[1].is_sign_negative());
    }

    #[test]
    fn energy_source_faces() {
        // two cells, one interior face (0) and two boundary faces (1, 2);
        // cell 0 lists faces 0 and 1, cell 1 faces 0 (as neighbour) and 2
        let owner: [u32; 3] = [0, 0, 1];
        let neighbour: [u32; 1] = [1];
        let cell_ptr: [u32; 3] = [0, 2, 4];
        let cell_faces: [u32; 4] = [
            crate::pack_face(0, false),
            crate::pack_face(1, false),
            crate::pack_face(0, true),
            crate::pack_face(2, false),
        ];
        let weight = [0.5];
        let (ax, ay, az) = ([1.0, -1.0, 1.0], [0.0; 3], [0.0; 3]);
        let (cx, cy, cz) = ([0.5, 1.5], [0.5, 0.5], [0.5, 0.5]);
        let (fx, fy, fz) = ([1.0, 0.0, 2.0], [0.5; 3], [0.5; 3]);
        let volume = [1.0, 1.0];
        let dgeo = [1.0, 2.0, 2.0];
        let wall = [crate::flow::MOM_FIXED; 2];
        let plane = [crate::flow::MOM_FIXED, crate::flow::MOM_SYMMETRY];
        let m = Mesh {
            mom_kind: Raw::new(wall.as_ptr() as u64, 2),
            n_cells: 2,
            n_faces: 3,
            n_interior: 1,
            periodic: 1,
            owner: Raw::new(owner.as_ptr() as u64, 3),
            neighbour: Raw::new(neighbour.as_ptr() as u64, 1),
            cell_ptr: Raw::new(cell_ptr.as_ptr() as u64, 3),
            cell_faces: Raw::new(cell_faces.as_ptr() as u64, 4),
            weight: r(&weight),
            area: Raw3 {
                x: r(&ax),
                y: r(&ay),
                z: r(&az),
            },
            cell_centroid: Raw3 {
                x: r(&cx),
                y: r(&cy),
                z: r(&cz),
            },
            face_centroid: Raw3 {
                x: r(&fx),
                y: r(&fy),
                z: r(&fz),
            },
            volume: r(&volume),
            dgeo: r(&dgeo),
            ..Mesh::default()
        };
        let (ux, uy, uz) = ([2.0, 4.0], [1.0, 0.0], [0.0, 0.0]);
        let (bx, by, bz) = ([0.0, 0.0], [0.0, 3.0], [0.0, 0.0]);
        let zero = [0.0, 0.0];
        let z3 = Raw3 {
            x: r(&zero),
            y: r(&zero),
            z: r(&zero),
        };
        let (mu, flux) = ([0.0, 0.5, 0.5], [3.0, -1.0, 2.0]);
        let mut kc = vec![0.0; 2];
        let (mut gx, mut gy, mut gz, mut phi) =
            (vec![0.0; 2], vec![0.0; 2], vec![0.0; 2], vec![0.0; 2]);
        let (mut out, mut into, mut parts, mut q) =
            (vec![0.0; 3], vec![0.0; 1], vec![0.0; 4], vec![0.0; 2]);
        let mut a = AllSpeedEnergyArgs {
            m,
            op: ENERGY_KINETIC,
            u: Raw3 {
                x: r(&ux),
                y: r(&uy),
                z: r(&uz),
            },
            ub: Raw3 {
                x: r(&bx),
                y: r(&by),
                z: r(&bz),
            },
            g: RawGrad { g: [z3, z3, z3] },
            mu: r(&mu),
            flux: r(&flux),
            kc: w(&mut kc),
            grad: Raw3 {
                x: w(&mut gx),
                y: w(&mut gy),
                z: w(&mut gz),
            },
            phi: w(&mut phi),
            second: 0,
            limiter: LIMIT_NONE,
            eps2: 0.0,
            out: w(&mut out),
            into: w(&mut into),
            parts: w(&mut parts),
            q: w(&mut q),
        };
        let go = |a: &AllSpeedEnergyArgs, n: usize| {
            for i in 0..n {
                // SAFETY: n cells or faces of the arrays above.
                unsafe { AllSpeedEnergy::run(i, a) };
            }
        };
        go(&a, 2);
        assert_eq!(kc, [2.5, 8.0]);
        // first order: K of the upwind cell, the boundary K of an inflow
        a.op = ENERGY_FACES;
        go(&a, 3);
        // interior: the viscous work is zero (mu 0); out = -m (K_o - K_o)
        assert_eq!(out[0], 0.0);
        assert_eq!(into[0], 3.0 * (2.5 - 8.0));
        // face 1 (inflow, m < 0): K_f = 0; du = (-2, -1, 0), normal x:
        // tangential (0, -1, 0), work = 0.5 * 2 * (-1) * 0 = 0
        assert_eq!(out[1], -(-1.0) * (0.0 - 2.5));
        assert_eq!(parts[2], -(-1.0) * 0.0);
        // face 2 (outflow): K_f = K_1; du = (-4, 3, 0), tangential (0, 3, 0),
        // work = 0.5 * 2 * 3 * 3 = 9
        assert_eq!(parts[1], 9.0);
        assert_eq!(out[2], 9.0 - 2.0 * (8.0 - 8.0));
        assert_eq!(parts[3], -2.0 * 8.0);
        // the same velocities on a symmetry or wedge plane: no friction,
        // whatever the boundary velocity lags behind that of the cell
        a.m.mom_kind = Raw::new(plane.as_ptr() as u64, 2);
        go(&a, 3);
        assert_eq!((parts[0], parts[1], out[2]), (0.0, 0.0, 0.0));
        a.m.mom_kind = Raw::new(wall.as_ptr() as u64, 2);
        go(&a, 3);
        a.op = ENERGY_CELLS;
        go(&a, 2);
        assert_eq!(q, [out[0] + out[1], into[0] + out[2]]);
        // second order: the Green-Gauss gradient of K with its face values
        // ((2.5 + 8)/2 inside, 0 and 4.5 on the boundary faces), unlimited
        a.second = 1;
        a.op = ENERGY_RECONSTRUCT;
        go(&a, 2);
        assert_eq!(gx, [5.25 - 0.0, -5.25 + 4.5]);
        assert_eq!(phi, [1.0, 1.0]);
        // Barth-Jespersen keeps K of the faces inside the neighbours
        a.limiter = LIMIT_BARTH_JESPERSEN;
        go(&a, 2);
        assert!(phi.iter().all(|&p| (0.0..=1.0).contains(&p)));
        a.op = ENERGY_FACES;
        go(&a, 3);
        // the owner's reconstruction at face 0: K_0 + phi_0 g_0 (0.5)
        assert_eq!(out[0], -3.0 * (2.5 + phi[0] * gx[0] * 0.5 - 2.5));
    }
}
