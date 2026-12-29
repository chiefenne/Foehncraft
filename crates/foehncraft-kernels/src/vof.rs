//! Kernel bodies of the volume-of-fluid method (L3, stage MP1): the face
//! value of the volume fraction α by THINC, CICSAM or upwind, the explicit
//! conservative update of α, the smoothing, the Green–Gauss gradient, the
//! interface curvature and the surface-tension face jump of the
//! balanced-force continuum surface force.
//!
//! Like [`crate::flow`], every body computes the outputs of one face or one
//! cell from its inputs (a gather, no atomics), so a CPU loop and one GPU
//! thread per index give bitwise the same results (D31).
//!
//! **Normalised variable.** The face schemes work in the normalised
//! variable of the donor–acceptor pair (Leonard 1991; on unstructured
//! meshes with the virtual far-upwind value of Darwish & Moukalled 2003,
//! α_UU = α_D − 2 ∇α_U·d, d from the donor U to the acceptor D, clipped to
//! [0, 1]): α̃ = (α − α_UU)/(α_D − α_UU). A donor outside the monotone
//! range 0 < α̃_U < 1 takes the upwind value.
//!
//! **THINC** (Xiao, Honma & Kono 2005): the donor cell holds the profile
//! H(x) = ½ (1 + tanh(β (x − x̃))) on its unit length along d, with x̃ from
//! the cell average α̃_U; the face value is the average of H over the part
//! of the cell that crosses the face in the step, (1/Co) ∫_{1−Co}^{1} H dx,
//! so that α̃_f Co ≤ α̃_U and (1 − α̃_f) Co ≤ 1 − α̃_U: bounded for a face
//! Courant number Co ≤ 1 (the explicit update needs the sum of the outflow
//! Courant numbers of a cell below 1, which the sub-steps of the caller
//! keep). The steepness follows the angle between the interface normal and
//! d (Xiao, Ii & Chen 2011): β_f = β |n̂·d̂| + 0.01.
//!
//! **CICSAM** (Ubbink & Issa 1999): the blend of Hyper-C and
//! ULTIMATE-QUICKEST by the angle factor γ_f = min(k_γ (cos θ_f + 1)/2, 1).
//!
//! **Periodic faces** (D29) are seen from their owner: the centroid of the
//! neighbour is moved by the period and, across a turned pair, the
//! gradient of the neighbour is turned into the owner's frame.

use crate::fv::{Topology, Vec3, neighbour_centroid, turn_of, turn_vector};
use crate::{ld, unpack_face};
use foehncraft_core::Real;

/// Face scheme of α: first-order upwind.
pub const SCHEME_UPWIND: u32 = 0;
/// Face scheme of α: THINC with the time-integrated face value.
pub const SCHEME_THINC: u32 = 1;
/// Face scheme of α: CICSAM.
pub const SCHEME_CICSAM: u32 = 2;
/// The linear interpolation of the cell values, whatever the sign of the
/// flux (the volume balance of the two-fluid model with the face-based
/// pressure force, D555); not a scheme for the advection.
pub const SCHEME_LINEAR: u32 = 3;

#[inline(always)]
fn dot<T: Real>(a: [T; 3], b: [T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn sub<T: Real>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline(always)]
fn clamp01<T: Real>(x: T) -> T {
    x.max_of(T::ZERO).min_of(T::ONE)
}

/// ln cosh x without overflow: |x| + ln(1 + e^{−2|x|}) − ln 2.
#[inline(always)]
pub fn ln_cosh<T: Real>(x: T) -> T {
    let a = x.abs();
    a + (T::ONE + (-(a + a)).exp_of()).ln_of() - T::from_f64(core::f64::consts::LN_2)
}

/// The normalised THINC face value for the donor average `c` (0 < c < 1),
/// the face Courant number `co` (0 ≤ co ≤ 1) and the steepness `beta`.
pub fn thinc_normalised<T: Real>(c: T, co: T, beta: T) -> T {
    let half = T::from_f64(0.5);
    // x̃ from the cell average: cosh(β − a)/cosh(a) = Q = e^{β(2c−1)},
    // a = β x̃, so tanh a = (cosh β − Q)/sinh β
    let eb = beta.exp_of();
    let (ch, sh) = (half * (eb + T::ONE / eb), half * (eb - T::ONE / eb));
    let q = (beta * (c + c - T::ONE)).exp_of();
    let lim = T::ONE - T::from_f64(1e-15);
    let y = ((ch - q) / sh).max_of(-lim).min_of(lim);
    let a = half * ((T::ONE + y) / (T::ONE - y)).ln_of();
    if co < T::from_f64(1e-9) {
        // the point value H(1)
        return half * (T::ONE + (beta - a).tanh_of());
    }
    // ½ + (1/(2βCo)) ln(cosh(β − a)/cosh(β(1 − Co) − a))
    let v =
        half + (ln_cosh(beta - a) - ln_cosh(beta * (T::ONE - co) - a)) / (beta * co + beta * co);
    clamp01(v)
}

/// The normalised CICSAM face value for the donor value `c` (0 < c < 1),
/// the face Courant number `co` and cos θ_f of the interface normal and d.
pub fn cicsam_normalised<T: Real>(c: T, co: T, cos_theta: T) -> T {
    let co = co.max_of(T::from_f64(1e-12));
    let hc = (c / co).min_of(T::ONE);
    let e = T::from_f64(8.0);
    let uq =
        ((e * co * c + (T::ONE - co) * (T::from_f64(6.0) * c + T::from_f64(3.0))) / e).min_of(hc);
    let g = (T::from_f64(0.5) * (cos_theta.abs() + T::ONE)).min_of(T::ONE);
    g * hc + (T::ONE - g) * uq
}

/// The face value of α between the donor U (value `au`, gradient `gu`) and
/// the acceptor D (value `ad`), `d` from U to D, face Courant number `co`
/// (|F| Δt / V_U), steepness `beta` of THINC.
pub fn face_value<T: Real>(scheme: u32, au: T, ad: T, gu: [T; 3], d: [T; 3], co: T, beta: T) -> T {
    if scheme == SCHEME_UPWIND {
        return au;
    }
    let auu = clamp01(ad - (dot(gu, d) + dot(gu, d)));
    let den = ad - auu;
    if den.abs() < T::from_f64(1e-12) {
        return au;
    }
    let c = (au - auu) / den;
    let eps = T::from_f64(1e-6);
    if !(c > eps && c < T::ONE - eps) {
        return au;
    }
    let co = co.min_of(T::ONE);
    let gn = dot(gu, gu).sqrt_of();
    let dn = dot(d, d).sqrt_of();
    let cos = if gn > T::ZERO && dn > T::ZERO {
        dot(gu, d) / (gn * dn)
    } else {
        T::ZERO
    };
    let ct = if scheme == SCHEME_THINC {
        thinc_normalised(c, co, beta * cos.abs() + T::from_f64(0.01))
    } else {
        cicsam_normalised(c, co, cos)
    };
    clamp01(auu + ct * den)
}

/// The cell vector `v` of the neighbour `n` across interior face `f`, in
/// the owner's frame: turned on the faces of a turned periodic pair.
///
/// # Safety
/// `f` is an interior face of `topo`, `n` a cell of `v`.
#[inline(always)]
pub(crate) unsafe fn across<T: Real>(
    f: usize,
    n: usize,
    topo: &Topology<'_>,
    v: &Vec3<'_, T>,
) -> [T; 3] {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let x = v.at(n);
        match turn_of::<T>(f, topo) {
            Some(r) => turn_vector(&r, x),
            None => x,
        }
    }
}

/// `alpha_b` of a boundary face without a flow through it (a wall, a
/// symmetry plane, a side plane of a wedge): α_f is that of the owner.
pub const CLOSED: f64 = -1.0;

/// Inputs of [`face_alpha`].
pub struct FaceIn<'a, T> {
    /// Connectivity.
    pub topo: &'a Topology<'a>,
    /// Cell centroids.
    pub cell_centroid: &'a Vec3<'a, T>,
    /// Shift of the neighbour centroid per periodic face.
    pub shift: &'a Vec3<'a, T>,
    /// Cell volumes.
    pub volume: &'a [T],
    /// Volume flux F_f (m³/s) out of the owner.
    pub flux: &'a [T],
    /// α per cell.
    pub alpha: &'a [T],
    /// ∇α per cell.
    pub grad: &'a Vec3<'a, T>,
    /// α of the inflow per boundary face ([`CLOSED`]: no flow).
    pub alpha_b: &'a [T],
    /// The owner's interpolation weight per face (read by
    /// [`SCHEME_LINEAR`]).
    pub weight: &'a [T],
    /// Face scheme.
    pub scheme: u32,
    /// The sub-step Δt.
    pub dt: T,
    /// β of THINC.
    pub beta: T,
    /// The volumes of a deforming mesh (`end` is not read).
    pub moved: Moved<'a, T>,
}

/// The face value α_f of face `f` (interior faces between the donor and
/// the acceptor of the flux; boundary faces: the owner's value for an
/// outflow, `alpha_b` for an inflow; a closed face, [`CLOSED`] in `alpha_b`,
/// always the owner's: the sign of a flux of round-off must not choose).
///
/// # Safety
/// The arrays have the lengths of the mesh; `f` is a face.
#[inline(always)]
pub unsafe fn face_alpha<T: Real>(f: usize, a: &FaceIn<'_, T>) -> T {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let p = ld(a.topo.owner, f) as usize;
        let fl = ld(a.flux, f);
        if f >= a.topo.n_interior {
            let ab = ld(a.alpha_b, f - a.topo.n_interior);
            return if fl >= T::ZERO || ab < T::ZERO {
                ld(a.alpha, p)
            } else {
                ab
            };
        }
        let n = ld(a.topo.neighbour, f) as usize;
        if a.scheme == SCHEME_LINEAR {
            let w = ld(a.weight, f);
            return w * ld(a.alpha, p) + (T::ONE - w) * ld(a.alpha, n);
        }
        let xp = a.cell_centroid.at(p);
        let xn = neighbour_centroid(f, n, a.topo, a.cell_centroid, a.shift);
        let (u, dn, gu, d) = if fl >= T::ZERO {
            (p, n, a.grad.at(p), sub(xn, xp))
        } else {
            (n, p, across(f, n, a.topo, a.grad), sub(xp, xn))
        };
        let mut v = ld(a.volume, u);
        if !a.moved.volume.is_empty() {
            // the volume that holds α now, not that of the end of the step
            let vo = ld(a.moved.volume, u);
            v = vo + (v - vo) * a.moved.start;
        }
        let co = fl.abs() * a.dt / v;
        face_value(a.scheme, ld(a.alpha, u), ld(a.alpha, dn), gu, d, co, a.beta)
    }
}

/// The cell volumes of a deforming mesh during the sub-steps of one time
/// step: V goes linearly from the volume of the start of the step to that
/// of its end (the volume of the mesh), as the faces sweep it at a constant
/// rate.
pub struct Moved<'a, T> {
    /// The volumes of the start of the step (empty: a fixed mesh).
    pub volume: &'a [T],
    /// The part of the step done at the start of the sub-step (0 to 1).
    pub start: T,
    /// The part done at its end.
    pub end: T,
}

/// The explicit update of cell `c`: α* = α − Δt (1/V Σ ±F_f α_f + s_c)
/// with the sink rate s_c of the phase change (1/s, MP2; empty: none);
/// returns (α clipped to [0, 1], the clipped part (α* − α_clipped) V in
/// m³). On a deforming mesh F_f is the flux relative to the face and the
/// volumes of `moved` enter, α* V₁ = α V₀ − Δt (Σ ±F_f α_f + s_c V): with
/// Σ ±F_f = −(V₁ − V₀)/Δt a cell full of one phase stays full.
///
/// # Safety
/// As [`face_alpha`]; `c` is a local cell.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub unsafe fn update<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    volume: &[T],
    flux: &[T],
    alpha_f: &[T],
    alpha: &[T],
    sink: &[T],
    dt: T,
    moved: &Moved<'_, T>,
) -> (T, T) {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let mut s = T::ZERO;
        let mut k = lo;
        while k < hi {
            let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
            let q = ld(flux, f) * ld(alpha_f, f);
            if is_nb {
                s -= q;
            } else {
                s += q;
            }
            k += 1;
        }
        let v = ld(volume, c);
        if !moved.volume.is_empty() {
            // a deforming mesh: α V of the start of the sub-step, less the
            // fluxes, over the volume of its end
            let vo = ld(moved.volume, c);
            let v0 = vo + (v - vo) * moved.start;
            let v1 = vo + (v - vo) * moved.end;
            let mut q = ld(alpha, c) * v0 - dt * s;
            if !sink.is_empty() {
                q -= dt * ld(sink, c) * v;
            }
            let a = q / v1;
            let ac = clamp01(a);
            return (ac, (a - ac) * v1);
        }
        let mut a = ld(alpha, c) - dt * s / v;
        if !sink.is_empty() {
            a -= dt * ld(sink, c);
        }
        let ac = clamp01(a);
        (ac, (a - ac) * v)
    }
}

/// Sum of the outflow Courant numbers Σ_out |F_f| Δt / V of cell `c` for
/// Δt = 1 (the caller scales it).
///
/// # Safety
/// As [`update`].
#[inline(always)]
pub unsafe fn outflow_rate<T: Real>(c: usize, topo: &Topology<'_>, volume: &[T], flux: &[T]) -> T {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let mut s = T::ZERO;
        let mut k = lo;
        while k < hi {
            let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
            let q = ld(flux, f);
            if (is_nb && q < T::ZERO) || (!is_nb && q > T::ZERO) {
                s += q.abs();
            }
            k += 1;
        }
        s / ld(volume, c)
    }
}

/// The smoothed α̃ of cell `c`: ½ α_P + ½ Σ_f |S_f| α_f / Σ_f |S_f| with the
/// linear face value (the owner value on boundary faces).
///
/// # Safety
/// As [`update`]; `area` has an entry per face.
#[inline(always)]
pub unsafe fn smooth<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    area: &Vec3<'_, T>,
    weight: &[T],
    alpha: &[T],
) -> T {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let (mut s, mut w) = (T::ZERO, T::ZERO);
        let mut k = lo;
        while k < hi {
            let (f, _) = unpack_face(ld(topo.cell_faces, k));
            let sf = area.at(f);
            let m = dot(sf, sf).sqrt_of();
            let af = if f < topo.n_interior {
                let p = ld(topo.owner, f) as usize;
                let n = ld(topo.neighbour, f) as usize;
                let wf = ld(weight, f);
                wf * ld(alpha, p) + (T::ONE - wf) * ld(alpha, n)
            } else {
                ld(alpha, c)
            };
            s += m * af;
            w += m;
            k += 1;
        }
        let h = T::from_f64(0.5);
        h * ld(alpha, c) + h * s / w
    }
}

/// The Green–Gauss gradient of cell `c` with the linear face value (the
/// owner value on boundary faces): (1/V) Σ ±φ_f S_f.
///
/// # Safety
/// As [`smooth`].
#[inline(always)]
pub unsafe fn gauss_gradient<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    area: &Vec3<'_, T>,
    weight: &[T],
    volume: &[T],
    phi: &[T],
) -> [T; 3] {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let mut g = [T::ZERO; 3];
        let mut k = lo;
        while k < hi {
            let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
            let sf = area.at(f);
            let pf = if f < topo.n_interior {
                let p = ld(topo.owner, f) as usize;
                let n = ld(topo.neighbour, f) as usize;
                let wf = ld(weight, f);
                wf * ld(phi, p) + (T::ONE - wf) * ld(phi, n)
            } else {
                ld(phi, c)
            };
            let s = if is_nb { -pf } else { pf };
            g[0] += s * sf[0];
            g[1] += s * sf[1];
            g[2] += s * sf[2];
            k += 1;
        }
        let v = ld(volume, c);
        [g[0] / v, g[1] / v, g[2] / v]
    }
}

/// The unit normal n̂ = g/(|g| + δ).
#[inline(always)]
fn unit<T: Real>(g: [T; 3], delta: T) -> [T; 3] {
    let m = dot(g, g).sqrt_of() + delta;
    [g[0] / m, g[1] / m, g[2] / m]
}

/// A value of the cosine of the contact angle that means none: the
/// interface meets the wall under 90°.
pub const NO_CONTACT: f64 = 2.0;

/// The gradient `grad` of the smoothed α of cell `c`, turned so that the
/// interface meets the wall faces of the cell under their contact angle θ
/// (through phase 1): the normal n̂ of the interface (into phase 1) then
/// has n̂·ŝ = cos θ with ŝ the normal of the wall out of the fluid (Brackbill
/// et al. 1992). The length stays. Cells without a wall face with an angle
/// (`cos_b` = [`NO_CONTACT`]) keep their gradient.
///
/// # Safety
/// As [`smooth`]; `cos_b` has an entry per boundary face.
#[inline(always)]
pub unsafe fn contact<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    area: &Vec3<'_, T>,
    grad: &Vec3<'_, T>,
    cos_b: &[T],
) -> [T; 3] {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let g = grad.at(c);
        let (mut n, mut w, mut cw) = ([T::ZERO; 3], T::ZERO, T::ZERO);
        let mut k = lo;
        while k < hi {
            let (f, _) = unpack_face(ld(topo.cell_faces, k));
            if f >= topo.n_interior {
                let cos = ld(cos_b, f - topo.n_interior);
                if cos <= T::ONE {
                    let sf = area.at(f);
                    let m = dot(sf, sf).sqrt_of();
                    n = [n[0] + sf[0], n[1] + sf[1], n[2] + sf[2]];
                    w += m;
                    cw += m * cos;
                }
            }
            k += 1;
        }
        let (nm, m) = (dot(n, n).sqrt_of(), dot(g, g).sqrt_of());
        // no wall, two opposite walls, no interface
        if nm <= T::from_f64(1e-6) * w || m <= T::ZERO {
            return g;
        }
        let s = [n[0] / nm, n[1] / nm, n[2] / nm];
        let gs = dot(g, s);
        let t = [g[0] - gs * s[0], g[1] - gs * s[1], g[2] - gs * s[2]];
        let tm = dot(t, t).sqrt_of();
        // an interface parallel to the wall does not meet it
        if tm <= T::from_f64(1e-6) * m {
            return g;
        }
        let cos = cw / w;
        let sin = (T::ONE - cos * cos).max_of(T::ZERO).sqrt_of();
        let (a, b) = (m * cos, m * sin / tm);
        [
            a * s[0] + b * t[0],
            a * s[1] + b * t[1],
            a * s[2] + b * t[2],
        ]
    }
}

/// The curvature κ = −∇·n̂ of cell `c` from the gradient `grad` of the
/// smoothed α: (−1/V) Σ ±n̂_f·S_f with n̂_f the unit vector of the linearly
/// interpolated gradient; boundary faces of kind 0 (walls, symmetry) add
/// cos θ |S_f| where `cos_b` (empty: none) gives a contact angle θ and
/// nothing otherwise (90°), others take the owner's n̂.
///
/// # Safety
/// As [`smooth`]; `wall` and `cos_b` have an entry per boundary face.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub unsafe fn curvature<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    area: &Vec3<'_, T>,
    weight: &[T],
    volume: &[T],
    grad: &Vec3<'_, T>,
    wall: &[u32],
    cos_b: &[T],
    delta: T,
) -> T {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let mut s = T::ZERO;
        let mut k = lo;
        while k < hi {
            let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
            let sf = area.at(f);
            let nf = if f < topo.n_interior {
                let p = ld(topo.owner, f) as usize;
                let n = ld(topo.neighbour, f) as usize;
                let wf = ld(weight, f);
                let (gp, gn) = (grad.at(p), across(f, n, topo, grad));
                let gf = [
                    wf * gp[0] + (T::ONE - wf) * gn[0],
                    wf * gp[1] + (T::ONE - wf) * gn[1],
                    wf * gp[2] + (T::ONE - wf) * gn[2],
                ];
                dot(unit(gf, delta), sf)
            } else if ld(wall, f - topo.n_interior) != 0 {
                dot(unit(grad.at(c), delta), sf)
            } else if !cos_b.is_empty() && ld(cos_b, f - topo.n_interior) <= T::ONE {
                let n = unit(grad.at(c), delta);
                ld(cos_b, f - topo.n_interior) * dot(n, n).sqrt_of() * dot(sf, sf).sqrt_of()
            } else {
                T::ZERO
            };
            if is_nb {
                s -= nf;
            } else {
                s += nf;
            }
            k += 1;
        }
        -s / ld(volume, c)
    }
}

/// The surface-tension face offset σ κ_f (α_N − α_P) of interior face `f`
/// (0 on boundary faces), κ_f the mean of the two cell curvatures weighted
/// by |∇α̃| (0 when both are 0).
///
/// # Safety
/// As [`smooth`]; `kappa` and `gnorm` have an entry per cell.
#[inline(always)]
pub unsafe fn tension<T: Real>(
    f: usize,
    topo: &Topology<'_>,
    alpha: &[T],
    kappa: &[T],
    gnorm: &[T],
    sigma: T,
) -> T {
    // SAFETY: guaranteed by the caller.
    unsafe {
        if f >= topo.n_interior {
            return T::ZERO;
        }
        let p = ld(topo.owner, f) as usize;
        let n = ld(topo.neighbour, f) as usize;
        let (wp, wn) = (ld(gnorm, p), ld(gnorm, n));
        let w = wp + wn;
        // also NaN
        if w.partial_cmp(&T::ZERO) != Some(core::cmp::Ordering::Greater) {
            return T::ZERO;
        }
        let kf = (wp * ld(kappa, p) + wn * ld(kappa, n)) / w;
        sigma * kf * (ld(alpha, n) - ld(alpha, p))
    }
}

/// The cosine between the area vector of a face and the line between its two
/// centres above which [`reconstruct`] takes the face as right-angled.
const RIGHT_ANGLED: f64 = 0.99;

/// The balanced pressure force of cell `c` for two fluids. A cell whose
/// interior faces all stand square to the line between the centres (a
/// box grid, stretched or not) takes [`reconstruct_normal`], every other
/// cell [`reconstruct_lsq`]: the slope across a face, jump/(d·n̂), has no
/// bound where the face stands almost edge-on to the line d, and in flat
/// cells the slopes of the small side faces and of the large ones do not
/// fit together; the velocity then grows from step to step. The least-squares
/// weights are those of the pressure gradient of one fluid, so both solvers
/// are stable on the same cells.
///
/// # Safety
/// The arrays have the lengths of the mesh (`lsq` one vector per entry of
/// `cell_faces`; `open`, `value_b` one entry per boundary face; `offset`,
/// `value_b`, `add` may be empty).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub unsafe fn reconstruct<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    lsq: &Vec3<'_, T>,
    weight: &[T],
    area: &Vec3<'_, T>,
    face_centroid: &Vec3<'_, T>,
    cell_centroid: &Vec3<'_, T>,
    shift: &Vec3<'_, T>,
    phi: &[T],
    offset: &[T],
    rho_f: &[T],
    rho: &[T],
    open: &[u32],
    value_b: &[T],
    add: &Vec3<'_, T>,
    cap: T,
    wall: &[T],
) -> [T; 3] {
    // SAFETY: guaranteed by the caller.
    unsafe {
        if right_angled(c, topo, area, cell_centroid, shift) {
            reconstruct_normal(
                c,
                topo,
                area,
                face_centroid,
                cell_centroid,
                shift,
                phi,
                offset,
                rho_f,
                rho,
                open,
                value_b,
                add,
                cap,
                wall,
            )
        } else {
            reconstruct_lsq(
                c,
                topo,
                lsq,
                weight,
                area,
                face_centroid,
                cell_centroid,
                phi,
                offset,
                rho_f,
                rho,
                open,
                value_b,
                add,
                cap,
                wall,
            )
        }
    }
}

/// Whether every interior face of cell `c` stands square to the line between
/// its two centres ([`RIGHT_ANGLED`]).
///
/// # Safety
/// The arrays have the lengths of the mesh.
#[inline(always)]
unsafe fn right_angled<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    area: &Vec3<'_, T>,
    cell_centroid: &Vec3<'_, T>,
    shift: &Vec3<'_, T>,
) -> bool {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let mut k = ld(topo.cell_ptr, c) as usize;
        while k < hi {
            let (f, _) = unpack_face(ld(topo.cell_faces, k));
            if f < topo.n_interior {
                let xp = cell_centroid.at(ld(topo.owner, f) as usize);
                let q = ld(topo.neighbour, f) as usize;
                let xq = neighbour_centroid(f, q, topo, cell_centroid, shift);
                let d = [xq[0] - xp[0], xq[1] - xp[1], xq[2] - xp[2]];
                let s = area.at(f);
                if dot(d, s) < T::from_f64(RIGHT_ANGLED) * (dot(d, d) * dot(s, s)).sqrt_of() {
                    return false;
                }
            }
            k += 1;
        }
        true
    }
}

/// The balanced reconstruction of a pressure force for two fluids:
/// ρ_P R_P[g_f/ρ_f] + add_P, with g_f = (φ_N − φ_P − o_f)/(d·n̂) the normal
/// gradient of face f less its offset (o_f: gravity and surface tension;
/// empty: none) and R_P the least-squares vector of the face normal values,
/// (Σ n̂n̂ᵀ|S|)⁻¹ Σ n̂ (g_f/ρ_f)|S| (the reconstruction of Weller's
/// two-fluid solvers). At an open boundary face ρ_f is at least ρ_P, so
/// that light fluid coming in makes no jump. A light cell beside a heavy
/// one then takes the pressure force of its own faces divided by their own
/// density, not the cell gradient of the heavy side. Boundary faces with `open` set take
/// g = (value_b − φ_P − o_f)/(r·n̂) (value_b empty: 0); the others (walls,
/// symmetry) g = 0: no normal force beyond the offset. With `cap` > 0 (a
/// phase change, MP2) a cell heavier than a face divides by its own ρ_P
/// there: the jump is not amplified by ρ_P/ρ_f. `wall` (empty: none) is the
/// acceleration of the boundary faces along their normal (m/s²): the faces
/// without `open` then take g = −ρ_f a_n.
///
/// # Safety
/// The arrays have the lengths of the mesh (`open`, `value_b` one entry
/// per boundary face; `offset`, `value_b`, `add` may be empty).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn reconstruct_normal<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    area: &Vec3<'_, T>,
    face_centroid: &Vec3<'_, T>,
    cell_centroid: &Vec3<'_, T>,
    shift: &Vec3<'_, T>,
    phi: &[T],
    offset: &[T],
    rho_f: &[T],
    rho: &[T],
    open: &[u32],
    value_b: &[T],
    add: &Vec3<'_, T>,
    cap: T,
    wall: &[T],
) -> [T; 3] {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let mut m = [T::ZERO; 6]; // xx yy zz xy xz yz
        let mut b = [T::ZERO; 3];
        let xc = cell_centroid.at(c);
        let mut k = lo;
        while k < hi {
            let (f, _) = unpack_face(ld(topo.cell_faces, k));
            let s = area.at(f);
            let a = dot(s, s).sqrt_of();
            let n = [s[0] / a, s[1] / a, s[2] / a];
            let o = if offset.is_empty() {
                T::ZERO
            } else {
                ld(offset, f)
            };
            let is_open = f >= topo.n_interior && ld(open, f - topo.n_interior) != 0;
            // the owner's view; the neighbour's flips n̂ and g alike
            let g = if f < topo.n_interior {
                let p = ld(topo.owner, f) as usize;
                let q = ld(topo.neighbour, f) as usize;
                let xp = cell_centroid.at(p);
                let xq = neighbour_centroid(f, q, topo, cell_centroid, shift);
                let dn = (xq[0] - xp[0]) * n[0] + (xq[1] - xp[1]) * n[1] + (xq[2] - xp[2]) * n[2];
                (ld(phi, q) - ld(phi, p) - o) / dn
            } else if is_open {
                let xf = face_centroid.at(f);
                let rn = (xf[0] - xc[0]) * n[0] + (xf[1] - xc[1]) * n[1] + (xf[2] - xc[2]) * n[2];
                let vb = if value_b.is_empty() {
                    T::ZERO
                } else {
                    ld(value_b, f - topo.n_interior)
                };
                (vb - ld(phi, c) - o) / rn
            } else if !wall.is_empty() {
                // a wall that accelerates along its normal (a deforming
                // mesh): the fluid beside it has its acceleration a_n, so
                // the normal force per mass is g/ρ = −a_n
                T::ZERO - ld(wall, f - topo.n_interior) * ld(rho_f, f)
            } else {
                T::ZERO
            };
            // with `cap` (a phase change, MP2) ρ_P/max(ρ_f, ρ_P) ≤ 1: a
            // light cell beside a heavy face takes its share ρ_P/ρ_f, a
            // heavy cell beside a light face the plain jump, not amplified
            // by ρ_P/ρ_f (the vapour face of an evaporating interface cell
            // carries the jump that drives the vapour made in it)
            // (the same at an open boundary: where the flow turns, the light
            // fluid from outside makes ρ_f light from one step to the next,
            // but the fluid between the centre and the face, whose weight
            // is in o_f, has ρ_P)
            let rf = if cap > T::ZERO || is_open {
                ld(rho_f, f).max_of(ld(rho, c))
            } else {
                ld(rho_f, f)
            };
            let w = g / rf * a;
            b[0] += n[0] * w;
            b[1] += n[1] * w;
            b[2] += n[2] * w;
            m[0] += n[0] * n[0] * a;
            m[1] += n[1] * n[1] * a;
            m[2] += n[2] * n[2] * a;
            m[3] += n[0] * n[1] * a;
            m[4] += n[0] * n[2] * a;
            m[5] += n[1] * n[2] * a;
            k += 1;
        }
        // the symmetric 3 × 3 solve by the adjugate
        let (xx, yy, zz, xy, xz, yz) = (m[0], m[1], m[2], m[3], m[4], m[5]);
        let c00 = yy * zz - yz * yz;
        let c01 = xz * yz - xy * zz;
        let c02 = xy * yz - xz * yy;
        let c11 = xx * zz - xz * xz;
        let c12 = xy * xz - xx * yz;
        let c22 = xx * yy - xy * xy;
        let det = xx * c00 + xy * c01 + xz * c02;
        let r = ld(rho, c) / det;
        let mut v = [
            r * (c00 * b[0] + c01 * b[1] + c02 * b[2]),
            r * (c01 * b[0] + c11 * b[1] + c12 * b[2]),
            r * (c02 * b[0] + c12 * b[1] + c22 * b[2]),
        ];
        if !add.x.is_empty() {
            let a = add.at(c);
            v[0] += a[0];
            v[1] += a[1];
            v[2] += a[2];
        }
        v
    }
}

/// The balanced pressure force of a cell for two fluids:
/// ρ_P Σ_k w_k (φ_N − φ_P − o_f)/ρ_f + add_P, with w_k the least-squares
/// weights of the pressure gradient (`lsq`, one per cell-face entry,
/// [`crate::fv::lsq_gradient`]). With ρ_f = ρ_P it is the pressure gradient
/// of one fluid. The boundary faces, `offset`, `cap` and `wall` are those of
/// [`reconstruct_normal`].
///
/// # Safety
/// The arrays have the lengths of the mesh (`lsq` one vector per entry of
/// `cell_faces`; `open`, `value_b` one entry per boundary face; `offset`,
/// `value_b`, `add` may be empty).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn reconstruct_lsq<T: Real>(
    c: usize,
    topo: &Topology<'_>,
    lsq: &Vec3<'_, T>,
    weight: &[T],
    area: &Vec3<'_, T>,
    face_centroid: &Vec3<'_, T>,
    cell_centroid: &Vec3<'_, T>,
    phi: &[T],
    offset: &[T],
    rho_f: &[T],
    rho: &[T],
    open: &[u32],
    value_b: &[T],
    add: &Vec3<'_, T>,
    cap: T,
    wall: &[T],
) -> [T; 3] {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(topo.cell_ptr, c) as usize;
        let hi = ld(topo.cell_ptr, c + 1) as usize;
        let (pc, rc) = (ld(phi, c), ld(rho, c));
        let mut v = [T::ZERO; 3];
        let mut k = lo;
        while k < hi {
            let (f, is_nb) = unpack_face(ld(topo.cell_faces, k));
            let o = if offset.is_empty() {
                T::ZERO
            } else {
                ld(offset, f)
            };
            let is_open = f >= topo.n_interior && ld(open, f - topo.n_interior) != 0;
            // the jump from the cell across the face
            let jump = if f < topo.n_interior {
                if is_nb {
                    ld(phi, ld(topo.owner, f) as usize) - pc + o
                } else {
                    ld(phi, ld(topo.neighbour, f) as usize) - pc - o
                }
            } else if is_open {
                let vb = if value_b.is_empty() {
                    T::ZERO
                } else {
                    ld(value_b, f - topo.n_interior)
                };
                vb - pc - o
            } else if !wall.is_empty() {
                // a wall that accelerates along its normal (a deforming
                // mesh): the fluid beside it has its acceleration a_n, so
                // the normal force per mass is g/ρ = −a_n
                let (s, xf, xc) = (area.at(f), face_centroid.at(f), cell_centroid.at(c));
                let r = [xf[0] - xc[0], xf[1] - xc[1], xf[2] - xc[2]];
                let y = dot(r, s) / dot(s, s).sqrt_of();
                T::ZERO - ld(wall, f - topo.n_interior) * ld(rho_f, f) * y
            } else {
                T::ZERO
            };
            // `cap` and open faces: as in `reconstruct_normal`. Between two
            // cells 1/ρ_f is at most the interpolated 1/ρ of the face flux:
            // beside a thin cell, or on a face lighter than both of its
            // cells, the velocity would otherwise answer to the pressure
            // many times as strongly as the flux and grow from step to step
            let share = if cap > T::ZERO || is_open {
                rc / ld(rho_f, f).max_of(rc)
            } else if f < topo.n_interior {
                let w = ld(weight, f);
                let (p, n) = (ld(topo.owner, f) as usize, ld(topo.neighbour, f) as usize);
                let flux = w / ld(rho, p) + (T::ONE - w) / ld(rho, n);
                rc * (T::ONE / ld(rho_f, f)).min_of(flux)
            } else {
                rc / ld(rho_f, f)
            };
            let q = jump * share;
            let w = lsq.at(k);
            v[0] += w[0] * q;
            v[1] += w[1] * q;
            v[2] += w[2] * q;
            k += 1;
        }
        if !add.x.is_empty() {
            let a = add.at(c);
            v[0] += a[0];
            v[1] += a[1];
            v[2] += a[2];
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// ∫_{1−Co}^{1} H dx / Co by the midpoint rule.
    fn thinc_quadrature(c: f64, co: f64, beta: f64) -> f64 {
        // x̃ by bisection on the cell average
        let avg = |xt: f64| {
            let n = 20000;
            (0..n)
                .map(|i| {
                    let x = (i as f64 + 0.5) / n as f64;
                    0.5 * (1.0 + (beta * (x - xt)).tanh())
                })
                .sum::<f64>()
                / n as f64
        };
        let (mut lo, mut hi) = (-10.0, 10.0);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if avg(m) > c { lo = m } else { hi = m }
        }
        let xt = 0.5 * (lo + hi);
        let n = 20000;
        (0..n)
            .map(|i| {
                let x = 1.0 - co + co * (i as f64 + 0.5) / n as f64;
                0.5 * (1.0 + (beta * (x - xt)).tanh())
            })
            .sum::<f64>()
            / n as f64
    }

    #[test]
    fn thinc_matches_quadrature() {
        for &c in &[0.05, 0.3, 0.5, 0.7, 0.97] {
            for &co in &[0.0, 0.1, 0.5, 1.0] {
                for &b in &[1.0, 3.5, 6.0] {
                    let a: f64 = thinc_normalised(c, co, b);
                    let q = if co == 0.0 {
                        thinc_quadrature(c, 1e-6, b)
                    } else {
                        thinc_quadrature(c, co, b)
                    };
                    assert!((a - q).abs() < 2e-6, "c {c} co {co} beta {b}: {a} vs {q}");
                    // boundedness of the explicit update
                    assert!(a * co <= c + 1e-12 && (1.0 - a) * co <= 1.0 - c + 1e-12);
                }
            }
        }
        // a whole cell crossing gives back the cell average
        let a: f64 = thinc_normalised(0.3, 1.0, 3.5);
        assert!((a - 0.3).abs() < 1e-12);
    }

    #[test]
    fn cicsam_is_bounded() {
        for &c in &[0.01, 0.2, 0.5, 0.8, 0.99] {
            for &co in &[0.01, 0.2, 0.5, 1.0] {
                for &ct in &[0.0, 0.5, 1.0] {
                    let a: f64 = cicsam_normalised(c, co, ct);
                    assert!(a >= c - 1e-12 && a <= 1.0 + 1e-12);
                    assert!(a * co <= c + 1e-12, "c {c} co {co} {a}");
                }
            }
        }
    }

    #[test]
    fn face_value_falls_back_to_upwind() {
        // a donor outside the monotone range
        let a: f64 = face_value(SCHEME_THINC, 1.0, 1.0, [0.0; 3], [1.0, 0.0, 0.0], 0.2, 3.5);
        assert_eq!(a, 1.0);
        let b: f64 = face_value(
            SCHEME_UPWIND,
            0.4,
            1.0,
            [0.6, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            0.2,
            3.5,
        );
        assert_eq!(b, 0.4);
        // a sharpening face value for a jump at the face
        let c: f64 = face_value(
            SCHEME_THINC,
            0.5,
            1.0,
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            0.2,
            3.5,
        );
        assert!(c > 0.5 && c <= 1.0, "{c}");
    }
}
