//! Sparse matrix-vector product y = A x, the core of every Krylov and
//! multigrid iteration (D35, D36), in two storage formats (D37):
//!
//! - CSR (compressed sparse row), one thread per row;
//! - SELL-C-σ (Kreutzer, Hager, Wellein, Fehske, Bishop, *A unified sparse
//!   matrix data format for efficient general sparse matrix-vector
//!   multiplication on modern processors with wide SIMD units*, SIAM J. Sci.
//!   Comput. 36, C401–C423, 2014): rows sorted by length inside windows of σ
//!   rows, grouped into slices of C rows, each slice stored column-major and
//!   padded to its longest row. With C equal to the GPU warp width, the loads
//!   of one warp are coalesced.

use crate::ld;
use foehncraft_core::Real;

/// Row `r` of y = A x for a CSR matrix.
///
/// # Safety
/// `r + 1 < row_ptr.len()`, `row_ptr` non-decreasing with entries
/// `<= col.len() == val.len()`, every column index `< x.len()`.
#[inline(always)]
pub unsafe fn csr_row<T: Real>(r: usize, row_ptr: &[u32], col: &[u32], val: &[T], x: &[T]) -> T {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let lo = ld(row_ptr, r) as usize;
        let hi = ld(row_ptr, r + 1) as usize;
        let mut s = T::ZERO;
        let mut k = lo;
        while k < hi {
            s += ld(val, k) * ld(x, ld(col, k) as usize);
            k += 1;
        }
        s
    }
}

/// Sorted row `r` of y = A x for a SELL-C-σ matrix with slice height
/// `chunk`. The result belongs to the original row `perm[r]`; the caller
/// writes it there. Padding entries have value zero and a valid column.
///
/// # Safety
/// `r / chunk < slice_ptr.len() == slice_len.len()`, and for every
/// `j < slice_len[s]` the entry `slice_ptr[s] + j * chunk + r % chunk` is
/// `< col.len() == val.len()`; every column index `< x.len()`.
#[inline(always)]
pub unsafe fn sell_row<T: Real>(
    r: usize,
    chunk: usize,
    slice_ptr: &[u32],
    slice_len: &[u32],
    col: &[u32],
    val: &[T],
    x: &[T],
) -> T {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let s_idx = r / chunk;
        let lane = r - s_idx * chunk;
        let base = ld(slice_ptr, s_idx) as usize + lane;
        let len = ld(slice_len, s_idx) as usize;
        let mut s = T::ZERO;
        let mut j = 0;
        while j < len {
            let k = base + j * chunk;
            s += ld(val, k) * ld(x, ld(col, k) as usize);
            j += 1;
        }
        s
    }
}

/// The rows of slice `s_idx` of y = A x at once, for a slice height `C`
/// known when compiling: `out[lane]` is [`sell_row`] of row
/// `s_idx * C + lane`, bit for bit (each row adds the same terms in the same
/// order). A CPU core walks the slice in the order it is stored and works on
/// several rows at the same time, instead of waiting for each addition of
/// one row.
///
/// # Safety
/// As [`sell_row`] for every row of the slice, padding rows included: the
/// slots of a slice are all stored.
#[inline(always)]
pub unsafe fn sell_slice<T: Real, const C: usize>(
    s_idx: usize,
    slice_ptr: &[u32],
    slice_len: &[u32],
    col: &[u32],
    val: &[T],
    x: &[T],
    out: &mut [T; C],
) {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let base = ld(slice_ptr, s_idx) as usize;
        let len = ld(slice_len, s_idx) as usize;
        *out = [T::ZERO; C];
        let mut j = 0;
        while j < len {
            let k = base + j * C;
            let mut lane = 0;
            while lane < C {
                out[lane] += ld(val, k + lane) * ld(x, ld(col, k + lane) as usize);
                lane += 1;
            }
            j += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `sell_slice` gives bitwise `sell_row` in every row, padding rows
    /// (no entries: value 0 at column 0) included.
    #[test]
    fn a_slice_at_once_matches_its_rows() {
        const C: usize = 4;
        let (ptr, len) = ([0u32, 12, 12, 20], [3u32, 0, 2]);
        let val: [f64; 20] = core::array::from_fn(|k| match k {
            17..=19 => 0.0,
            _ => 0.1 + (k * k % 7) as f64 / 3.0,
        });
        let col: [u32; 20] = core::array::from_fn(|k| (k * 5 % 9) as u32);
        let x: [f64; 9] = core::array::from_fn(|i| 1.0 / (i as f64 + 0.7) - 0.6);
        for s in 0..3 {
            let mut out = [f64::NAN; C];
            // SAFETY: the arrays above fit together.
            unsafe { sell_slice::<f64, C>(s, &ptr, &len, &col, &val, &x, &mut out) };
            for (lane, v) in out.iter().enumerate() {
                // SAFETY: as above.
                let row = unsafe { sell_row(s * C + lane, C, &ptr, &len, &col, &val, &x) };
                assert_eq!(v.to_bits(), row.to_bits());
            }
        }
    }
}
