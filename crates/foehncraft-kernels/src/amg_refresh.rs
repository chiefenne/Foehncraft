//! The value refresh of a multigrid hierarchy on a kept structure (stage B
//! of the GPU multigrid setup plan, D498), as launch entries that run on
//! every backend: the host loops of `foehncraft-fv` (`amg::device`), the
//! PTX entries `mgr_*` (`gpu/ptx-kernels/src/amg.rs`) and the AMD code
//! objects built from the same source.
//!
//! The structure (strong connections, aggregates or C/F splitting, every
//! product pattern) comes from the last full setup on the host; a refresh
//! computes the values of the filtered matrix, the prolongator, the
//! restriction and the Galerkin products on those patterns, the inverse
//! diagonals and the λ_max estimates. Every body is a gather: it writes the
//! entries of one row (or one entry) and nothing else, with a fixed order
//! of its terms, no atomics. A sum of several terms into one entry starts
//! from −0.0, the additive identity of IEEE arithmetic (−0.0 + x = x for
//! every x, −0.0 included), so an entry is bitwise the sum of the host's
//! sparse products, whose first term starts the entry. The host computes
//! with the same bodies, so CPU and GPU give the same bits (D31).
//!
//! Matrices are compressed sparse rows with `u32` row starts and columns
//! ascending in each row; values in float64 (the hierarchy is rounded to
//! its precision afterwards, [`crate::amg`] `sell_fill_*`).

use crate::entry::{Entry, Raw};
use crate::ld;
use foehncraft_core::math::sqrt;
use foehncraft_core::repro::BLOCK;

/// Marks a missing entry in an index map.
pub const NONE: u32 = u32::MAX;

/// The pattern of a compressed-sparse-row matrix.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct Pattern {
    /// Start of each row (rows + 1 entries).
    pub ptr: Raw<u32>,
    /// Column of each entry, ascending in a row.
    pub col: Raw<u32>,
}

/// The position of column `j` in `col[lo..hi]` (ascending), or [`NONE`].
///
/// # Safety
/// `lo <= hi <= col.len()`.
#[inline(always)]
unsafe fn find(col: &[u32], lo: usize, hi: usize, j: u32) -> u32 {
    let (mut l, mut h) = (lo, hi);
    while l < h {
        let m = l + (h - l) / 2;
        // SAFETY: lo <= m < hi <= col.len().
        let c = unsafe { ld(col, m) };
        if c < j {
            l = m + 1;
        } else if c > j {
            h = m;
        } else {
            return m as u32;
        }
    }
    NONE
}

/// The first index `l` in `from..hi` with `col[l] >= j` (`hi` when there
/// is none), by a galloping search from `from`: cheap when the columns
/// searched for ascend, as those of a row of the right factor of a product
/// do.
///
/// # Safety
/// `from <= hi <= col.len()`, `col[from..hi]` ascending.
#[inline(always)]
unsafe fn gallop(col: &[u32], from: usize, hi: usize, j: u32) -> usize {
    let mut step = 1;
    let mut l = from;
    // SAFETY: every index read is below hi (guaranteed by the caller).
    unsafe {
        while l + step <= hi && ld(col, l + step - 1) < j {
            l += step;
            step *= 2;
        }
        // col[l - 1] < j (or l == from); col[l + step - 1] >= j or past hi
        let mut h = if l + step - 1 < hi { l + step - 1 } else { hi };
        while l < h {
            let m = l + (h - l) / 2;
            if ld(col, m) < j {
                l = m + 1;
            } else {
                h = m;
            }
        }
    }
    l
}

/// The bounds of row `i` of a pattern.
///
/// # Safety
/// `i + 1 < ptr.len()`.
#[inline(always)]
unsafe fn bounds(ptr: &[u32], i: usize) -> (usize, usize) {
    // SAFETY: guaranteed by the caller.
    unsafe { (ld(ptr, i) as usize, ld(ptr, i + 1) as usize) }
}

/// Arguments of [`Gather`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct GatherArgs {
    /// Source values.
    pub src: Raw<f64>,
    /// Source entry of each output entry.
    pub map: Raw<u32>,
    /// Output values.
    pub out: Raw<f64>,
}

/// `out[k] = src[map[k]]`: a permutation or a selection (the restriction as
/// the transpose of the prolongator, the kept entries of a dropped coarse
/// operator).
pub struct Gather;
impl Entry for Gather {
    type Args = GatherArgs;
    const NAME: &'static str = "gather";
    #[inline(always)]
    unsafe fn run(k: usize, a: &GatherArgs) {
        // SAFETY: guaranteed by the caller: k < out.len() == map.len(),
        // every mapped index inside src.
        unsafe { *a.out.out().add(k) = ld(a.src.get(), ld(a.map.get(), k) as usize) }
    }
}

/// Arguments of [`FineGather`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct FineArgs {
    /// The assembled matrix in its sliced-ELL slots.
    pub src: Raw<f64>,
    /// The slots of each entry of the fine CSR matrix: `slots[ptr[k]..ptr[k + 1]]`.
    pub ptr: Raw<u32>,
    /// Slots.
    pub slots: Raw<u32>,
    /// For the symmetric part ½(A + Aᵀ) (D36): the slots of the mirrored
    /// entry a_ji of each entry ([`Raw::EMPTY`]: the matrix itself).
    pub ptr2: Raw<u32>,
    /// Slots of the mirrored entries.
    pub slots2: Raw<u32>,
    /// Values of the fine CSR matrix.
    pub out: Raw<f64>,
}

/// Entry `k` of the fine CSR matrix from the slots of the assembly: the
/// sum of its slots in their order (the sums of `Csr::from_rows`); with the
/// mirrored slots the symmetric part ½ a_ij + ½ a_ji (½ a where one of the
/// two is missing), as `Csr::symmetric_part`.
pub struct FineGather;
impl Entry for FineGather {
    type Args = FineArgs;
    const NAME: &'static str = "fine_gather";
    #[inline(always)]
    unsafe fn run(k: usize, a: &FineArgs) {
        // SAFETY: guaranteed by the caller: k an entry, the slot lists
        // inside slots and the slots inside src.
        unsafe {
            let src = a.src.get();
            let sum = |ptr: &[u32], slots: &[u32]| -> (bool, f64) {
                let (lo, hi) = bounds(ptr, k);
                let mut s = -0.0;
                let mut q = lo;
                while q < hi {
                    s += ld(src, ld(slots, q) as usize);
                    q += 1;
                }
                (hi > lo, s)
            };
            let (has, v) = sum(a.ptr.get(), a.slots.get());
            let v = if a.ptr2.len == 0 {
                v
            } else {
                let (has2, w) = sum(a.ptr2.get(), a.slots2.get());
                match (has, has2) {
                    (true, true) => 0.5 * v + 0.5 * w,
                    (true, false) => 0.5 * v,
                    (false, true) => 0.5 * w,
                    (false, false) => 0.0,
                }
            };
            *a.out.out().add(k) = v;
        }
    }
}

/// Arguments of [`BlockDiffer`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct DifferArgs {
    /// First array.
    pub x: Raw<f64>,
    /// Second array (as long as `x`).
    pub y: Raw<f64>,
    /// Per block of [`BLOCK`] entries: the entries whose bits differ.
    pub out: Raw<f64>,
}

/// The entries of a block in which two arrays differ bit for bit (whether
/// a matrix is the one of the full setup).
pub struct BlockDiffer;
impl Entry for BlockDiffer {
    type Args = DifferArgs;
    const NAME: &'static str = "block_differ";
    #[inline(always)]
    unsafe fn run(b: usize, a: &DifferArgs) {
        // SAFETY: guaranteed by the caller: b * BLOCK < x.len() == y.len().
        unsafe {
            let (x, y) = (a.x.get(), a.y.get());
            let lo = b * BLOCK;
            let hi = if lo + BLOCK < x.len() {
                lo + BLOCK
            } else {
                x.len()
            };
            let mut n = 0u32;
            let mut i = lo;
            while i < hi {
                if ld(x, i).to_bits() != ld(y, i).to_bits() {
                    n += 1;
                }
                i += 1;
            }
            *a.out.out().add(b) = n as f64;
        }
    }
}

/// Arguments of the row entries of one matrix.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct RowArgs {
    /// The matrix pattern.
    pub a: Pattern,
    /// Its values.
    pub val: Raw<f64>,
    /// The diagonal entry of each row ([`NONE`]: no diagonal entry).
    pub dpos: Raw<u32>,
    /// A vector of the rows (input), see the entry.
    pub x: Raw<f64>,
    /// A second vector of the rows (input), see the entry.
    pub y: Raw<f64>,
    /// Output per row.
    pub out: Raw<f64>,
}

/// `out[i] = a_ii` (0 without a diagonal entry).
pub struct Diagonal;
impl Entry for Diagonal {
    type Args = RowArgs;
    const NAME: &'static str = "diagonal";
    #[inline(always)]
    unsafe fn run(i: usize, a: &RowArgs) {
        // SAFETY: guaranteed by the caller: i is a row, dpos inside val.
        unsafe {
            let p = ld(a.dpos.get(), i);
            let d = if p == NONE {
                0.0
            } else {
                ld(a.val.get(), p as usize)
            };
            *a.out.out().add(i) = d;
        }
    }
}

/// `out[i] = (A x)_i`, the terms in column order.
pub struct Spmv;
impl Entry for Spmv {
    type Args = RowArgs;
    const NAME: &'static str = "spmv";
    #[inline(always)]
    unsafe fn run(i: usize, a: &RowArgs) {
        // SAFETY: guaranteed by the caller: i is a row, the columns lie
        // inside x.
        unsafe {
            let (lo, hi) = bounds(a.a.ptr.get(), i);
            let (col, val, x) = (a.a.col.get(), a.val.get(), a.x.get());
            let mut s = -0.0;
            let mut k = lo;
            while k < hi {
                s += ld(val, k) * ld(x, ld(col, k) as usize);
                k += 1;
            }
            *a.out.out().add(i) = s;
        }
    }
}

/// `out[i] = Σ_j |a_ij| / |x_i|` (the Gershgorin bound of D⁻¹A with x = d).
pub struct Gershgorin;
impl Entry for Gershgorin {
    type Args = RowArgs;
    const NAME: &'static str = "gershgorin";
    #[inline(always)]
    unsafe fn run(i: usize, a: &RowArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (lo, hi) = bounds(a.a.ptr.get(), i);
            let val = a.val.get();
            let mut s = -0.0;
            let mut k = lo;
            while k < hi {
                s += ld(val, k).abs();
                k += 1;
            }
            *a.out.out().add(i) = s / ld(a.x.get(), i).abs();
        }
    }
}

/// Arguments of the element-wise entries.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct VecArgs {
    /// First input.
    pub x: Raw<f64>,
    /// Second input.
    pub y: Raw<f64>,
    /// A scalar.
    pub s: f64,
    /// Output.
    pub out: Raw<f64>,
}

/// `out[i] = x[i] / y[i]`.
pub struct Quotient;
impl Entry for Quotient {
    type Args = VecArgs;
    const NAME: &'static str = "quotient";
    #[inline(always)]
    unsafe fn run(i: usize, a: &VecArgs) {
        // SAFETY: guaranteed by the caller: i inside x, y and out.
        unsafe { *a.out.out().add(i) = ld(a.x.get(), i) / ld(a.y.get(), i) }
    }
}

/// `out[i] = x[i] / s`.
pub struct Divide;
impl Entry for Divide {
    type Args = VecArgs;
    const NAME: &'static str = "divide";
    #[inline(always)]
    unsafe fn run(i: usize, a: &VecArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe { *a.out.out().add(i) = ld(a.x.get(), i) / a.s }
    }
}

/// `out[i] = 1 / x[i]`, or 0 where `y[i] ≠ 0` (y empty: no such rows): the
/// inverse diagonal of a level, zero on the C points of a reduction level.
pub struct Inverse;
impl Entry for Inverse {
    type Args = VecArgs;
    const NAME: &'static str = "inverse";
    #[inline(always)]
    unsafe fn run(i: usize, a: &VecArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let skip = a.y.len != 0 && ld(a.y.get(), i) != 0.0;
            *a.out.out().add(i) = if skip { 0.0 } else { 1.0 / ld(a.x.get(), i) };
        }
    }
}

/// Arguments of the block sums.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SumArgs {
    /// Values.
    pub x: Raw<f64>,
    /// Second factor ([`Raw::EMPTY`]: none).
    pub y: Raw<f64>,
    /// Third factor ([`Raw::EMPTY`]: none).
    pub z: Raw<f64>,
    /// One sum per block of [`BLOCK`] values (the leaves of the fixed tree
    /// of D31, combined by `foehncraft_core::repro::combine_block_sums`).
    pub out: Raw<f64>,
}

/// Σ x (y z) per block, in index order from 0 (as `blas::block_dot`):
/// x alone, x y, or x x z when `y` is `x` (the λ_max quotient (x, D x)
/// with the terms (x_i x_i) d_i).
pub struct BlockSum;
impl Entry for BlockSum {
    type Args = SumArgs;
    const NAME: &'static str = "block_sum";
    #[inline(always)]
    unsafe fn run(b: usize, a: &SumArgs) {
        // SAFETY: guaranteed by the caller: b * BLOCK < x.len(), y and z
        // as long as x when given.
        unsafe {
            let x = a.x.get();
            let lo = b * BLOCK;
            let hi = if lo + BLOCK < x.len() {
                lo + BLOCK
            } else {
                x.len()
            };
            let mut s = 0.0;
            let mut i = lo;
            if a.y.len == 0 {
                while i < hi {
                    s += ld(x, i);
                    i += 1;
                }
            } else if a.z.len == 0 {
                let y = a.y.get();
                while i < hi {
                    s += ld(x, i) * ld(y, i);
                    i += 1;
                }
            } else {
                let (y, z) = (a.y.get(), a.z.get());
                while i < hi {
                    s += ld(x, i) * ld(y, i) * ld(z, i);
                    i += 1;
                }
            }
            *a.out.out().add(b) = s;
        }
    }
}

/// Maximum per block (of values that are not NaN; NaN entries are passed
/// over, as by `f64::max`).
pub struct BlockMax;
impl Entry for BlockMax {
    type Args = SumArgs;
    const NAME: &'static str = "block_max";
    #[inline(always)]
    unsafe fn run(b: usize, a: &SumArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let x = a.x.get();
            let lo = b * BLOCK;
            let hi = if lo + BLOCK < x.len() {
                lo + BLOCK
            } else {
                x.len()
            };
            let mut m = 0.0f64;
            let mut i = lo;
            while i < hi {
                let v = ld(x, i);
                if v > m {
                    m = v;
                }
                i += 1;
            }
            *a.out.out().add(b) = m;
        }
    }
}

/// Arguments of the structure checks of a level.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CheckArgs {
    /// The level matrix.
    pub a: Pattern,
    /// Its values.
    pub val: Raw<f64>,
    /// Its diagonal.
    pub diag: Raw<f64>,
    /// The strong connections of the full setup, one flag per entry of the
    /// matrix (0 or 1).
    pub strong: Raw<u32>,
    /// Reduction: 1 on the C points of the full setup ([`Raw::EMPTY`]:
    /// smoothed aggregation).
    pub coarse: Raw<u32>,
    /// Reduction: the C–F entries of the restriction of the full setup, one
    /// flag per entry of the matrix (rows of C points).
    pub inc: Raw<u32>,
    /// Strength threshold θ.
    pub theta: f64,
    /// Reduction: the threshold of the restriction.
    pub theta_r: f64,
    /// Per row: 1 when its diagonal entry rules out a refresh.
    pub bad: Raw<f64>,
    /// Per row: strong connections now and in the full setup that differ.
    pub drift: Raw<f64>,
    /// Reduction, per row: restriction entries that differ.
    pub drift_r: Raw<f64>,
}

/// The drift of the strong connections of smoothed aggregation, row `i`:
/// j ≠ i with a_ij ≠ 0 and |a_ij| ≥ θ √|a_ii a_jj| now, against the
/// flags of the full setup; `bad` where a_ii is not positive.
pub struct SaCheck;
impl Entry for SaCheck {
    type Args = CheckArgs;
    const NAME: &'static str = "sa_check";
    #[inline(always)]
    unsafe fn run(i: usize, a: &CheckArgs) {
        // SAFETY: guaranteed by the caller: i a row, the columns inside
        // diag, the flags as long as the values.
        unsafe {
            let (lo, hi) = bounds(a.a.ptr.get(), i);
            let (col, val, diag, strong) =
                (a.a.col.get(), a.val.get(), a.diag.get(), a.strong.get());
            let di = ld(diag, i);
            let mut changed = 0u32;
            let mut k = lo;
            while k < hi {
                let j = ld(col, k) as usize;
                let v = ld(val, k);
                let now = j != i && v != 0.0 && v.abs() >= a.theta * sqrt((di * ld(diag, j)).abs());
                if now != (ld(strong, k) != 0) {
                    changed += 1;
                }
                k += 1;
            }
            *a.bad.out().add(i) = if di > 0.0 { 0.0 } else { 1.0 };
            *a.drift.out().add(i) = changed as f64;
        }
    }
}

/// The drift of the reduction multigrid, row `i`: the strong dependencies
/// (j ≠ i with |a_ij| ≥ θ max_{k≠i} |a_ik|) and, on a C point, the C–F
/// entries of the restriction (f ≠ i an F point, a_if ≠ 0,
/// |a_if| ≥ θ_r max_{k≠i} |a_ik|), against the flags of the full setup;
/// `bad` where a_ii is zero or not finite.
pub struct RdCheck;
impl Entry for RdCheck {
    type Args = CheckArgs;
    const NAME: &'static str = "rd_check";
    #[inline(always)]
    unsafe fn run(i: usize, a: &CheckArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (lo, hi) = bounds(a.a.ptr.get(), i);
            let (col, val, strong) = (a.a.col.get(), a.val.get(), a.strong.get());
            let (coarse, inc) = (a.coarse.get(), a.inc.get());
            let mut m = 0.0f64;
            let mut k = lo;
            while k < hi {
                let v = ld(val, k).abs();
                if ld(col, k) as usize != i && v > m {
                    m = v;
                }
                k += 1;
            }
            let c = ld(coarse, i) != 0;
            let (mut ds, mut dr) = (0u32, 0u32);
            k = lo;
            while k < hi {
                let j = ld(col, k) as usize;
                let v = ld(val, k);
                let s_now = m != 0.0 && j != i && v.abs() >= a.theta * m;
                if s_now != (ld(strong, k) != 0) {
                    ds += 1;
                }
                if c {
                    let r_now =
                        j != i && ld(coarse, j) == 0 && v != 0.0 && v.abs() >= a.theta_r * m;
                    if r_now != (ld(inc, k) != 0) {
                        dr += 1;
                    }
                }
                k += 1;
            }
            let d = ld(a.diag.get(), i);
            *a.bad.out().add(i) = if d != 0.0 && d.is_finite() { 0.0 } else { 1.0 };
            *a.drift.out().add(i) = ds as f64;
            *a.drift_r.out().add(i) = dr as f64;
        }
    }
}

/// Arguments of [`Filtered`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct FilterArgs {
    /// The level matrix.
    pub a: Pattern,
    /// Its values.
    pub val: Raw<f64>,
    /// For each entry of the matrix, the entry of the filtered matrix that
    /// takes it ([`NONE`]: lumped onto the diagonal, or the diagonal).
    pub map: Raw<u32>,
    /// The diagonal entry of each row of the filtered matrix.
    pub fdiag: Raw<u32>,
    /// Values of the filtered matrix.
    pub out: Raw<f64>,
}

/// Row `i` of the filtered matrix A_F: the strong off-diagonals of the
/// full setup kept, the weak ones lumped onto the diagonal (the diagonal
/// alone where the lumped one would not be positive).
pub struct Filtered;
impl Entry for Filtered {
    type Args = FilterArgs;
    const NAME: &'static str = "filtered";
    #[inline(always)]
    unsafe fn run(i: usize, a: &FilterArgs) {
        // SAFETY: guaranteed by the caller: the maps inside out.
        unsafe {
            let (lo, hi) = bounds(a.a.ptr.get(), i);
            let (col, val, map) = (a.a.col.get(), a.val.get(), a.map.get());
            let (mut own, mut lumped) = (0.0, 0.0);
            let mut k = lo;
            while k < hi {
                let j = ld(col, k) as usize;
                let v = ld(val, k);
                let m = ld(map, k);
                if j == i {
                    own += v;
                } else if m != NONE {
                    *a.out.out().add(m as usize) = v;
                } else {
                    lumped += v;
                }
                k += 1;
            }
            let d = if own + lumped > 0.0 {
                own + lumped
            } else {
                own
            };
            *a.out.out().add(ld(a.fdiag.get(), i) as usize) = d;
        }
    }
}

/// Arguments of [`Product`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ProductArgs {
    /// Left factor.
    pub a: Pattern,
    /// Its values.
    pub a_val: Raw<f64>,
    /// Right factor.
    pub b: Pattern,
    /// Its values.
    pub b_val: Raw<f64>,
    /// The pattern of the product (that of the full setup).
    pub c: Pattern,
    /// Values of the product.
    pub out: Raw<f64>,
}

/// Row `i` of C = A B on the pattern of C: c_ij = Σ_k a_ik b_kj, the terms
/// in the order of k ascending (Gustavson's order, the host's `matmul`).
/// Products that fall outside the pattern are left out (none, when the
/// pattern is that of the full setup).
pub struct Product;
impl Entry for Product {
    type Args = ProductArgs;
    const NAME: &'static str = "product";
    #[inline(always)]
    unsafe fn run(i: usize, a: &ProductArgs) {
        // SAFETY: guaranteed by the caller: the columns of A are rows of B,
        // the columns of B columns of C.
        unsafe {
            let (lo, hi) = bounds(a.c.ptr.get(), i);
            let ccol = a.c.col.get();
            let out = a.out.out();
            let mut q = lo;
            while q < hi {
                *out.add(q) = -0.0;
                q += 1;
            }
            let (alo, ahi) = bounds(a.a.ptr.get(), i);
            let (acol, aval) = (a.a.col.get(), a.a_val.get());
            let (bptr, bcol, bval) = (a.b.ptr.get(), a.b.col.get(), a.b_val.get());
            let mut k = alo;
            while k < ahi {
                let av = ld(aval, k);
                let (blo, bhi) = bounds(bptr, ld(acol, k) as usize);
                // the columns of a row of B ascend: search on from the last
                let mut from = lo;
                let mut p = blo;
                while p < bhi {
                    let j = ld(bcol, p);
                    let t = gallop(ccol, from, hi, j);
                    if t < hi && ld(ccol, t) == j {
                        *out.add(t) += av * ld(bval, p);
                        from = t + 1;
                    } else {
                        from = t;
                    }
                    p += 1;
                }
                k += 1;
            }
        }
    }
}

/// Row `i` of [`Product`] on a host, the column of each entry of the row
/// of C found in `pos` (the position of every column of C in the row, or
/// [`NONE`]; all [`NONE`] on entry and on return) instead of by a search:
/// the same terms in the same order, so the same bits. `pos` has an entry
/// for every column of B.
///
/// # Safety
/// As [`Product`].
#[inline]
pub unsafe fn product_row_with(i: usize, a: &ProductArgs, pos: &mut [u32]) {
    // SAFETY: guaranteed by the caller, as for `Product`.
    unsafe {
        let (lo, hi) = bounds(a.c.ptr.get(), i);
        let ccol = a.c.col.get();
        let out = a.out.out();
        let mut q = lo;
        while q < hi {
            *out.add(q) = -0.0;
            pos[ld(ccol, q) as usize] = q as u32;
            q += 1;
        }
        let (alo, ahi) = bounds(a.a.ptr.get(), i);
        let (acol, aval) = (a.a.col.get(), a.a_val.get());
        let (bptr, bcol, bval) = (a.b.ptr.get(), a.b.col.get(), a.b_val.get());
        let mut k = alo;
        while k < ahi {
            let av = ld(aval, k);
            let (blo, bhi) = bounds(bptr, ld(acol, k) as usize);
            let mut p = blo;
            while p < bhi {
                let t = pos[ld(bcol, p) as usize];
                if t != NONE {
                    *out.add(t as usize) += av * ld(bval, p);
                }
                p += 1;
            }
            k += 1;
        }
        let mut q = lo;
        while q < hi {
            pos[ld(ccol, q) as usize] = NONE;
            q += 1;
        }
    }
}

/// Arguments of [`SaProlongator`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ProlongArgs {
    /// Pattern of P.
    pub p: Pattern,
    /// For each entry of P, the entry of A_F P_tent ([`NONE`]: none).
    pub ap: Raw<u32>,
    /// Values of A_F P_tent.
    pub ap_val: Raw<f64>,
    /// For each entry of P, the entry of P_tent ([`NONE`]: none).
    pub pt: Raw<u32>,
    /// Values of P_tent.
    pub pt_val: Raw<f64>,
    /// Diagonal of A_F.
    pub d: Raw<f64>,
    /// ω = weight / λ_max(D_F⁻¹ A_F).
    pub omega: f64,
    /// Values of P.
    pub out: Raw<f64>,
}

/// Row `i` of the smoothed prolongator (I − ω D_F⁻¹ A_F) P_tent: the entry
/// of P_tent plus −(ω/d_i) times that of A_F P_tent.
pub struct SaProlongator;
impl Entry for SaProlongator {
    type Args = ProlongArgs;
    const NAME: &'static str = "sa_prolongator";
    #[inline(always)]
    unsafe fn run(i: usize, a: &ProlongArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (lo, hi) = bounds(a.p.ptr.get(), i);
            let s = a.omega / ld(a.d.get(), i);
            let (ap, pt) = (a.ap.get(), a.pt.get());
            let (apv, ptv) = (a.ap_val.get(), a.pt_val.get());
            let mut k = lo;
            while k < hi {
                let (x, t) = (ld(ap, k), ld(pt, k));
                let v = match (x != NONE, t != NONE) {
                    (true, true) => ld(ptv, t as usize) + -s * ld(apv, x as usize),
                    (true, false) => -s * ld(apv, x as usize),
                    (false, true) => ld(ptv, t as usize),
                    (false, false) => 0.0,
                };
                *a.out.out().add(k) = v;
                k += 1;
            }
        }
    }
}

/// Arguments of the reduction entries.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ReductionArgs {
    /// The level matrix.
    pub a: Pattern,
    /// Its values.
    pub val: Raw<f64>,
    /// Its diagonal.
    pub diag: Raw<f64>,
    /// 1 on the C points.
    pub coarse: Raw<u32>,
    /// Flags per entry of the matrix: the strong dependencies
    /// ([`RdInterpolation`]) or the C–F entries of the restriction
    /// ([`RdRestriction`]).
    pub flag: Raw<u32>,
    /// The C point of each row of the restriction ([`RdRestriction`]).
    pub c_points: Raw<u32>,
    /// Pattern of the output (P or R).
    pub out_pat: Pattern,
    /// Values of the output.
    pub out: Raw<f64>,
}

/// Row `i` of the direct interpolation P = [W; I] on the pattern of the
/// full setup: 1 on a C point; on an F point
/// w_ij = −α a_ij / a_ii for a_ij < 0 (β for a_ij ≥ 0) over its strong C
/// neighbours j, with α, β keeping the row sums (couplings of a sign
/// without a strong C neighbour go to the diagonal when they have its sign).
pub struct RdInterpolation;
impl Entry for RdInterpolation {
    type Args = ReductionArgs;
    const NAME: &'static str = "rd_interpolation";
    #[inline(always)]
    unsafe fn run(i: usize, a: &ReductionArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (plo, phi) = bounds(a.out_pat.ptr.get(), i);
            if plo == phi {
                return;
            }
            let out = a.out.out();
            let coarse = a.coarse.get();
            if ld(coarse, i) != 0 {
                *out.add(plo) = 1.0;
                return;
            }
            let (lo, hi) = bounds(a.a.ptr.get(), i);
            let (col, val, strong) = (a.a.col.get(), a.val.get(), a.flag.get());
            let (mut neg_all, mut pos_all, mut neg_c, mut pos_c) = (0.0, 0.0, 0.0, 0.0);
            let mut k = lo;
            while k < hi {
                let j = ld(col, k) as usize;
                if j != i {
                    let v = ld(val, k);
                    if v < 0.0 {
                        neg_all += v;
                    } else {
                        pos_all += v;
                    }
                    if ld(strong, k) != 0 && ld(coarse, j) != 0 {
                        if v < 0.0 {
                            neg_c += v;
                        } else {
                            pos_c += v;
                        }
                    }
                }
                k += 1;
            }
            let mut d = ld(a.diag.get(), i);
            let alpha = if neg_c != 0.0 {
                neg_all / neg_c
            } else {
                if d < 0.0 {
                    d += neg_all;
                }
                0.0
            };
            let beta = if pos_c != 0.0 {
                pos_all / pos_c
            } else {
                if d > 0.0 {
                    d += pos_all;
                }
                0.0
            };
            let mut q = plo;
            k = lo;
            while k < hi && q < phi {
                let j = ld(col, k) as usize;
                if j != i && ld(strong, k) != 0 && ld(coarse, j) != 0 {
                    let v = ld(val, k);
                    *out.add(q) = -(if v < 0.0 { alpha } else { beta }) * v / d;
                    q += 1;
                }
                k += 1;
            }
        }
    }
}

/// Row `r` (C point c) of the restriction R = [Z I] on the pattern of the
/// full setup: 1 at c, and for every C–F entry a_cf of the full setup's
/// selection −2 a_cf / a_ff at f and a_cf a_fg / (a_ff a_gg) at the F
/// points g of row f, summed in that order.
pub struct RdRestriction;
impl Entry for RdRestriction {
    type Args = ReductionArgs;
    const NAME: &'static str = "rd_restriction";
    #[inline(always)]
    unsafe fn run(r: usize, a: &ReductionArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (olo, ohi) = bounds(a.out_pat.ptr.get(), r);
            let ocol = a.out_pat.col.get();
            let out = a.out.out();
            let mut q = olo;
            while q < ohi {
                *out.add(q) = -0.0;
                q += 1;
            }
            let c = ld(a.c_points.get(), r) as usize;
            let at = find(ocol, olo, ohi, c as u32);
            if at != NONE {
                *out.add(at as usize) += 1.0;
            }
            let (ptr, col, val) = (a.a.ptr.get(), a.a.col.get(), a.val.get());
            let (diag, coarse, inc) = (a.diag.get(), a.coarse.get(), a.flag.get());
            let (lo, hi) = bounds(ptr, c);
            let mut k = lo;
            while k < hi {
                if ld(inc, k) != 0 {
                    let f = ld(col, k) as usize;
                    let s = ld(val, k);
                    let df = ld(diag, f);
                    let at = find(ocol, olo, ohi, f as u32);
                    if at != NONE {
                        *out.add(at as usize) += -2.0 * s / df;
                    }
                    let (flo, fhi) = bounds(ptr, f);
                    let mut p = flo;
                    while p < fhi {
                        let g = ld(col, p) as usize;
                        if ld(coarse, g) == 0 {
                            let at = find(ocol, olo, ohi, g as u32);
                            if at != NONE {
                                *out.add(at as usize) += s * ld(val, p) / (df * ld(diag, g));
                            }
                        }
                        p += 1;
                    }
                }
                k += 1;
            }
        }
    }
}

// SAFETY (of the impls below): the argument blocks hold plain addresses and
// numbers; sharing them between threads is what a launch does.
macro_rules! send_sync {
    ($($t:ty),*) => {$(
        // SAFETY: see above.
        unsafe impl Send for $t {}
        // SAFETY: see above.
        unsafe impl Sync for $t {}
    )*};
}

send_sync!(
    GatherArgs,
    FineArgs,
    DifferArgs,
    RowArgs,
    VecArgs,
    SumArgs,
    CheckArgs,
    FilterArgs,
    ProductArgs,
    ProlongArgs,
    ReductionArgs
);

/// Names of all entries (the PTX module has `mgr_<name>` for each).
pub const NAMES: [&str; 18] = [
    Gather::NAME,
    FineGather::NAME,
    BlockDiffer::NAME,
    Diagonal::NAME,
    Spmv::NAME,
    Gershgorin::NAME,
    Quotient::NAME,
    Divide::NAME,
    Inverse::NAME,
    BlockSum::NAME,
    BlockMax::NAME,
    SaCheck::NAME,
    RdCheck::NAME,
    Filtered::NAME,
    Product::NAME,
    SaProlongator::NAME,
    RdInterpolation::NAME,
    RdRestriction::NAME,
];
