//! Host-side sparse matrices of the multigrid setup: compressed sparse rows
//! in float64 for the setup algebra, and the sliced-ELL form in which the
//! backends store and apply the hierarchy.
//!
//! Every product and transpose works row by row with a fixed order of the
//! entries (columns ascending), so the setup is deterministic and does not
//! depend on the number of threads (D31).
// D202: a named unsafe module (tools/check/unsafe_modules.py);
// every unsafe block has a `// SAFETY:` comment.
#![allow(unsafe_code)]

use crate::disc::CHUNK;
use foehncraft_core::Real;
use rayon::prelude::*;

/// A sparse matrix in compressed-sparse-row form, columns ascending in each
/// row.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Csr {
    /// Rows.
    pub n_rows: usize,
    /// Columns.
    pub n_cols: usize,
    /// Start of each row (length `n_rows + 1`).
    pub row_ptr: Vec<usize>,
    /// Column of each entry.
    pub col: Vec<u32>,
    /// Value of each entry.
    pub val: Vec<f64>,
}

/// Values per task of the copies of whole arrays.
const COPY_GRAIN: usize = 1 << 15;

/// A copy of `v` made by the threads of the current pool.
pub(crate) fn par_clone<T: Copy + Send + Sync>(v: &[T]) -> Vec<T> {
    v.par_iter().with_min_len(COPY_GRAIN).copied().collect()
}

/// The `parts` one after the other, copied by the threads of the current
/// pool.
fn par_concat<T: Copy + Default + Send + Sync>(parts: &[&[T]]) -> Vec<T> {
    let mut out = vec![T::default(); parts.iter().map(|p| p.len()).sum()];
    let mut jobs = Vec::with_capacity(parts.len());
    let mut rest: &mut [T] = &mut out;
    for p in parts {
        let (head, tail) = rest.split_at_mut(p.len());
        jobs.push((head, *p));
        rest = tail;
    }
    jobs.into_par_iter()
        .for_each(|(to, from)| to.copy_from_slice(from));
    out
}

/// The columns of a transpose that one task of [`Csr::transpose_order`]
/// orders.
const COLUMN_BLOCKS: usize = 64;

impl Csr {
    /// Builds a matrix from rows of (column, value) pairs; each row is sorted
    /// by column and duplicate columns are summed in their given order.
    pub fn from_rows(n_cols: usize, mut rows: Vec<Vec<(u32, f64)>>) -> Self {
        let n_rows = rows.len();
        // sort (stable: duplicates keep their order) and merge each row
        rows.par_iter_mut().with_min_len(4096).for_each(|r| {
            r.sort_by_key(|e| e.0);
            let mut w = 0;
            for k in 0..r.len() {
                if w > 0 && r[w - 1].0 == r[k].0 {
                    r[w - 1].1 += r[k].1;
                } else {
                    r[w] = r[k];
                    w += 1;
                }
            }
            r.truncate(w);
        });
        let nnz = rows.iter().map(Vec::len).sum();
        let mut row_ptr = Vec::with_capacity(n_rows + 1);
        row_ptr.push(0);
        let mut col = Vec::with_capacity(nnz);
        let mut val = Vec::with_capacity(nnz);
        for r in rows {
            for (c, v) in r {
                col.push(c);
                val.push(v);
            }
            row_ptr.push(col.len());
        }
        Self {
            n_rows,
            n_cols,
            row_ptr,
            col,
            val,
        }
    }

    /// Number of stored entries.
    pub fn nnz(&self) -> usize {
        self.col.len()
    }

    /// Fewest rows of a task of a loop over the rows: about 32 000 entries
    /// (a coarse level of a stretched mesh has hundreds in a row).
    fn min_rows(&self) -> usize {
        (32_768 / (self.nnz() / self.n_rows.max(1)).max(1)).clamp(16, 4096)
    }

    /// Entries of row `i`.
    pub fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let (lo, hi) = (self.row_ptr[i], self.row_ptr[i + 1]);
        self.col[lo..hi]
            .iter()
            .zip(&self.val[lo..hi])
            .map(|(&c, &v)| (c as usize, v))
    }

    /// Diagonal entries (zero where a row has none).
    pub fn diagonal(&self) -> Vec<f64> {
        (0..self.n_rows)
            .into_par_iter()
            .with_min_len(self.min_rows())
            .map(|i| self.row(i).find(|&(c, _)| c == i).map_or(0.0, |e| e.1))
            .collect()
    }

    /// y = A x (rows in parallel, each in column order).
    pub fn spmv(&self, x: &[f64]) -> Vec<f64> {
        (0..self.n_rows)
            .into_par_iter()
            .with_min_len(self.min_rows())
            .map(|i| self.row(i).map(|(c, v)| v * x[c]).sum())
            .collect()
    }

    /// The symmetric part ½(A + Aᵀ) (the pattern is the union of the two;
    /// every entry is the exact mean, so a symmetric matrix is returned
    /// bitwise unchanged). The multigrid of a non-symmetric transport
    /// matrix (convection) is built from it (stage 6 PR 6d, D36): the
    /// V-cycle then preconditions BiCGStab on the full matrix.
    pub fn symmetric_part(&self) -> Csr {
        let t = self.transpose();
        Csr::build_rows(
            self.n_rows,
            self.n_cols,
            || (),
            |_, i, col, val| {
                let mut push = |c: usize, v: f64| {
                    col.push(c as u32);
                    val.push(v);
                };
                let (mut a, mut b) = (self.row(i).peekable(), t.row(i).peekable());
                loop {
                    match (a.peek().copied(), b.peek().copied()) {
                        (None, None) => break,
                        (Some((ca, va)), Some((cb, vb))) if ca == cb => {
                            push(ca, 0.5 * va + 0.5 * vb);
                            a.next();
                            b.next();
                        }
                        (Some((ca, va)), Some((cb, _))) if ca < cb => {
                            push(ca, 0.5 * va);
                            a.next();
                        }
                        (Some((ca, va)), None) => {
                            push(ca, 0.5 * va);
                            a.next();
                        }
                        (_, Some((cb, vb))) => {
                            push(cb, 0.5 * vb);
                            b.next();
                        }
                    }
                }
            },
        )
    }

    /// The order of the entries in the transpose: its row starts, and for
    /// each of its entries the row and the index of the entry of `self` it
    /// came from. The entries of a column keep the row order.
    ///
    /// In parallel, for any number of threads the same: blocks of rows sort
    /// their entries by blocks of columns, then every block of columns
    /// places the entries of its columns in row order.
    fn transpose_order(&self) -> (Vec<usize>, Vec<u32>, Vec<u32>) {
        assert!(
            self.nnz() < u32::MAX as usize,
            "transpose: {} entries are too many",
            self.nnz()
        );
        let width = self.n_cols.div_ceil(COLUMN_BLOCKS).max(1);
        // (columns, rows, entries) of each block of columns, per block of rows
        type Part = Vec<(u32, u32, u32)>;
        let height = self.min_rows().max(self.n_rows.div_ceil(4 * COLUMN_BLOCKS));
        let parts: Vec<Vec<Part>> = (0..self.n_rows.div_ceil(height))
            .into_par_iter()
            .map(|b| {
                let mut out: Vec<Part> = vec![Vec::new(); COLUMN_BLOCKS];
                for i in b * height..((b + 1) * height).min(self.n_rows) {
                    let r = self.row_ptr[i]..self.row_ptr[i + 1];
                    for (k, &c) in r.clone().zip(&self.col[r]) {
                        out[c as usize / width].push((c, i as u32, k as u32));
                    }
                }
                out
            })
            .collect();
        let blocks: Vec<(Vec<u32>, Vec<u32>, Vec<u32>)> = (0..COLUMN_BLOCKS)
            .into_par_iter()
            .map(|b| {
                let lo = (b * width).min(self.n_cols);
                let n = ((b + 1) * width).min(self.n_cols) - lo;
                let mut count = vec![0u32; n];
                let entries = || parts.iter().flat_map(|p| p[b].iter());
                for e in entries() {
                    count[e.0 as usize - lo] += 1;
                }
                let mut next = Vec::with_capacity(n);
                let mut end = 0u32;
                for &c in &count {
                    next.push(end);
                    end += c;
                }
                let (mut row, mut map) = (vec![0u32; end as usize], vec![0u32; end as usize]);
                for &(c, i, k) in entries() {
                    let at = &mut next[c as usize - lo];
                    row[*at as usize] = i;
                    map[*at as usize] = k;
                    *at += 1;
                }
                (count, row, map)
            })
            .collect();
        drop(parts);
        let mut row_ptr = Vec::with_capacity(self.n_cols + 1);
        row_ptr.push(0);
        let mut end = 0usize;
        for b in &blocks {
            for &c in &b.0 {
                end += c as usize;
                row_ptr.push(end);
            }
        }
        let rows: Vec<&[u32]> = blocks.iter().map(|b| b.1.as_slice()).collect();
        let maps: Vec<&[u32]> = blocks.iter().map(|b| b.2.as_slice()).collect();
        (row_ptr, par_concat(&rows), par_concat(&maps))
    }

    /// The transpose; the entries of a column keep the row order.
    pub fn transpose(&self) -> Csr {
        self.transpose_with_map().0
    }

    /// The product self · b (Gustavson's row-by-row algorithm with a dense
    /// accumulator per row; the entries of a row are summed in the order of
    /// the row of `self`, then of the rows of `b`).
    pub fn matmul(&self, b: &Csr) -> Csr {
        assert_eq!(self.n_cols, b.n_rows, "matmul: inner dimensions");
        Csr::build_rows(
            self.n_rows,
            b.n_cols,
            || RowAccumulator::new(b.n_cols),
            |acc, i, col, val| {
                for (k, a) in self.row(i) {
                    for (j, v) in b.row(k) {
                        acc.add(j as u32, a * v);
                    }
                }
                acc.drain_sorted(col, val);
            },
        )
    }

    /// Builds a matrix row by row: `fill(scratch, i, col, val)` appends the
    /// entries of row `i`, columns ascending and each once, to `col` and
    /// `val`. Blocks of rows are built in parallel into flat arrays (one
    /// scratch per worker, no allocation per row) and joined in row order,
    /// so the result does not depend on the threads (D31).
    pub fn build_rows<S, I, F>(n_rows: usize, n_cols: usize, init: I, fill: F) -> Csr
    where
        I: Fn() -> S + Sync + Send,
        F: Fn(&mut S, usize, &mut Vec<u32>, &mut Vec<f64>) + Sync + Send,
    {
        const BLOCK: usize = 512;
        let blocks: Vec<(Vec<u32>, Vec<u32>, Vec<f64>)> = (0..n_rows.div_ceil(BLOCK))
            .into_par_iter()
            .map_init(init, |scratch, b| {
                let (lo, hi) = (b * BLOCK, ((b + 1) * BLOCK).min(n_rows));
                let mut len = Vec::with_capacity(hi - lo);
                let mut col = Vec::new();
                let mut val = Vec::new();
                for i in lo..hi {
                    let start = col.len();
                    fill(scratch, i, &mut col, &mut val);
                    len.push((col.len() - start) as u32);
                }
                (len, col, val)
            })
            .collect();
        let mut row_ptr = Vec::with_capacity(n_rows + 1);
        row_ptr.push(0);
        let mut end = 0usize;
        for (len, _, _) in &blocks {
            for &l in len {
                end += l as usize;
                row_ptr.push(end);
            }
        }
        let cols: Vec<&[u32]> = blocks.iter().map(|b| b.1.as_slice()).collect();
        let vals: Vec<&[f64]> = blocks.iter().map(|b| b.2.as_slice()).collect();
        Csr {
            n_rows,
            n_cols,
            row_ptr,
            col: par_concat(&cols),
            val: par_concat(&vals),
        }
    }

    /// A copy made by the threads of the current pool.
    pub fn par_copy(&self) -> Csr {
        let mut c = self.pattern();
        c.val = par_clone(&self.val);
        c
    }

    /// The pattern of the matrix (row starts and columns) without its
    /// values, as a refresh of the multigrid keeps it.
    pub fn pattern(&self) -> Csr {
        Csr {
            n_rows: self.n_rows,
            n_cols: self.n_cols,
            row_ptr: par_clone(&self.row_ptr),
            col: par_clone(&self.col),
            val: Vec::new(),
        }
    }

    /// Whether `other` has the same rows, columns and entries (values
    /// aside).
    pub fn same_pattern(&self, other: &Csr) -> bool {
        self.n_rows == other.n_rows
            && self.n_cols == other.n_cols
            && self.row_ptr == other.row_ptr
            && self.col == other.col
    }

    /// The product self · b on a known `pattern`, the one of
    /// `self.matmul(b)` for these patterns: the same terms summed in the
    /// same order as [`Csr::matmul`] (the first term of an entry starts
    /// it), so the result is bitwise that of `matmul`; only the symbolic
    /// part (finding and sorting the columns of each row) is saved.
    pub fn matmul_on(&self, b: &Csr, pattern: &Csr) -> Csr {
        assert_eq!(self.n_cols, b.n_rows, "matmul_on: inner dimensions");
        assert_eq!(
            self.n_rows, pattern.n_rows,
            "matmul_on: rows of the pattern"
        );
        let mut val = vec![0.0; pattern.nnz()];
        const BLOCK: usize = 512;
        // the values of each block of rows, split off in row order
        let mut parts: Vec<(usize, &mut [f64])> = Vec::new();
        let mut rest: &mut [f64] = &mut val;
        let mut lo = 0;
        while lo < self.n_rows {
            let hi = (lo + BLOCK).min(self.n_rows);
            let (head, tail) = rest.split_at_mut(pattern.row_ptr[hi] - pattern.row_ptr[lo]);
            parts.push((lo, head));
            rest = tail;
            lo = hi;
        }
        parts.into_par_iter().for_each_init(
            || (vec![u32::MAX; b.n_cols], Vec::<bool>::new()),
            |(pos, seen), (lo, out)| {
                let hi = (lo + BLOCK).min(self.n_rows);
                let base = pattern.row_ptr[lo];
                for i in lo..hi {
                    let (s, e) = (pattern.row_ptr[i], pattern.row_ptr[i + 1]);
                    for (k, &c) in pattern.col[s..e].iter().enumerate() {
                        pos[c as usize] = k as u32;
                    }
                    seen.clear();
                    seen.resize(e - s, false);
                    let row = &mut out[s - base..e - base];
                    for (k, a) in self.row(i) {
                        for (j, v) in b.row(k) {
                            let p = pos[j] as usize;
                            if seen[p] {
                                row[p] += a * v;
                            } else {
                                row[p] = a * v;
                                seen[p] = true;
                            }
                        }
                    }
                    for &c in &pattern.col[s..e] {
                        pos[c as usize] = u32::MAX;
                    }
                }
            },
        );
        Csr {
            n_rows: pattern.n_rows,
            n_cols: pattern.n_cols,
            row_ptr: par_clone(&pattern.row_ptr),
            col: par_clone(&pattern.col),
            val,
        }
    }

    /// The pattern of `self.matmul(b)` without its values (stage C of the
    /// GPU multigrid setup plan, D498: the device computes the values on
    /// it). The values of `self` and `b` are not read; either may be a
    /// pattern.
    pub fn matmul_pattern(&self, b: &Csr) -> Csr {
        assert_eq!(self.n_cols, b.n_rows, "matmul_pattern: inner dimensions");
        let mut out = Csr::build_rows(
            self.n_rows,
            b.n_cols,
            || (vec![false; b.n_cols], Vec::<u32>::new()),
            |(seen, cols), i, col, _| {
                for &k in &self.col[self.row_ptr[i]..self.row_ptr[i + 1]] {
                    let k = k as usize;
                    for &j in &b.col[b.row_ptr[k]..b.row_ptr[k + 1]] {
                        if !seen[j as usize] {
                            seen[j as usize] = true;
                            cols.push(j);
                        }
                    }
                }
                for &j in cols.iter() {
                    seen[j as usize] = false;
                }
                cols.sort_unstable();
                col.extend_from_slice(cols);
                cols.clear();
            },
        );
        out.val = Vec::new();
        out
    }

    /// The pattern of the transpose and, for each of its entries, the
    /// index of the entry of `self` it came from (as
    /// [`Csr::transpose_with_map`], without values).
    pub fn transpose_pattern_with_map(&self) -> (Csr, Vec<u32>) {
        let (row_ptr, col, map) = self.transpose_order();
        let t = Csr {
            n_rows: self.n_cols,
            n_cols: self.n_rows,
            row_ptr,
            col,
            val: Vec::new(),
        };
        (t, map)
    }

    /// The transpose (as [`Csr::transpose`]) and, for each of its entries,
    /// the index of the entry of `self` it came from.
    pub fn transpose_with_map(&self) -> (Csr, Vec<u32>) {
        let (mut t, map) = self.transpose_pattern_with_map();
        t.val = map
            .par_iter()
            .with_min_len(4096)
            .map(|&k| self.val[k as usize])
            .collect();
        (t, map)
    }

    /// A matrix of the given `pattern` whose entry k is `src[map[k]]` (the
    /// transpose of a matrix of a known pattern by its map, in parallel).
    pub fn gathered(pattern: &Csr, src: &[f64], map: &[u32]) -> Csr {
        Csr {
            n_rows: pattern.n_rows,
            n_cols: pattern.n_cols,
            row_ptr: par_clone(&pattern.row_ptr),
            col: par_clone(&pattern.col),
            val: map
                .par_iter()
                .with_min_len(4096)
                .map(|&k| src[k as usize])
                .collect(),
        }
    }

    /// The entries `keep` (indices into `self`, ascending) as a matrix of
    /// the pattern `pattern` (a frozen drop of small entries).
    pub fn kept(&self, pattern: &Csr, keep: &[u32]) -> Csr {
        Csr::gathered(pattern, &self.val, keep)
    }

    /// Largest |a_ij − a_ji| relative to the largest |a_ij|.
    pub fn asymmetry(&self) -> f64 {
        if self.n_rows != self.n_cols {
            return f64::INFINITY;
        }
        // (maxima do not depend on the order of their terms: rows in
        // parallel give the bits of the sequential loop)
        let scale = self
            .val
            .par_iter()
            .with_min_len(4096)
            .map(|v| v.abs())
            .reduce(|| 0.0f64, f64::max);
        if scale == 0.0 {
            return 0.0;
        }
        // every entry against its mirror (columns ascending); one without a
        // mirror counts whole
        let d = (0..self.n_rows)
            .into_par_iter()
            .with_min_len(self.min_rows())
            .map(|i| {
                self.row(i).fold(0.0f64, |d, (j, v)| {
                    if j == i {
                        return d;
                    }
                    let r = self.row_ptr[j]..self.row_ptr[j + 1];
                    d.max(match self.col[r.clone()].binary_search(&(i as u32)) {
                        Ok(at) => (v - self.val[r.start + at]).abs(),
                        Err(_) => v.abs(),
                    })
                })
            })
            .reduce(|| 0.0f64, f64::max);
        d / scale
    }
}

/// The dense accumulator of one row of a sparse product or sum: entries
/// of the same column are added in the order they arrive (the sums of
/// [`Csr::from_rows`]), and the row leaves sorted by column.
pub struct RowAccumulator {
    pos: Vec<u32>,
    acc: Vec<(u32, f64)>,
}

impl RowAccumulator {
    /// An accumulator for rows of `n_cols` columns.
    pub fn new(n_cols: usize) -> Self {
        Self {
            pos: vec![u32::MAX; n_cols],
            acc: Vec::new(),
        }
    }

    /// Adds `v` to column `j` of the row.
    #[inline]
    pub fn add(&mut self, j: u32, v: f64) {
        let p = &mut self.pos[j as usize];
        if *p == u32::MAX {
            *p = self.acc.len() as u32;
            self.acc.push((j, v));
        } else {
            self.acc[*p as usize].1 += v;
        }
    }

    /// Appends the row, columns ascending, to `col` and `val` and empties
    /// the accumulator.
    pub fn drain_sorted(&mut self, col: &mut Vec<u32>, val: &mut Vec<f64>) {
        for e in &self.acc {
            self.pos[e.0 as usize] = u32::MAX;
        }
        // the columns are distinct: an unstable sort gives the same order
        self.acc.sort_unstable_by_key(|e| e.0);
        for &(j, v) in &self.acc {
            col.push(j);
            val.push(v);
        }
        self.acc.clear();
    }
}

/// A sliced-ELL matrix (SELL-C-σ, C = [`CHUNK`], σ = 1) owned by the host,
/// in the precision `T` of the hierarchy.
#[derive(Debug, Clone, Default)]
pub struct SellMatrix<T> {
    /// Rows.
    pub n_rows: usize,
    /// Columns.
    pub n_cols: usize,
    /// Slice height C.
    pub chunk: usize,
    /// Start of each slice.
    pub slice_ptr: Vec<u32>,
    /// Slots per row of each slice.
    pub slice_len: Vec<u32>,
    /// Column per slot (padding: column 0, value 0).
    pub col: Vec<u32>,
    /// Value per slot.
    pub val: Vec<T>,
    /// Real entries.
    pub nnz: usize,
}

impl<T: Real> SellMatrix<T> {
    /// Converts a CSR matrix (values rounded to `T`).
    pub fn from_csr(a: &Csr) -> Self {
        let n = a.n_rows;
        let n_slices = n.div_ceil(CHUNK).max(1);
        let mut slice_ptr = Vec::with_capacity(n_slices);
        let mut slice_len = Vec::with_capacity(n_slices);
        let mut total = 0usize;
        for s in 0..n_slices {
            let len = (s * CHUNK..((s + 1) * CHUNK).min(n))
                .map(|r| a.row_ptr[r + 1] - a.row_ptr[r])
                .max()
                .unwrap_or(0)
                .max(1);
            slice_ptr.push(total as u32);
            slice_len.push(len as u32);
            total += len * CHUNK;
        }
        let mut col = vec![0u32; total];
        let mut val = vec![T::ZERO; total];
        // one block of CHUNK slots holds entry j of the rows of one slice:
        // the blocks are filled in parallel, each slot by one block
        let mut block_slice = Vec::with_capacity(total / CHUNK);
        for (s, &len) in slice_len.iter().enumerate() {
            block_slice.extend(std::iter::repeat_n(s as u32, len as usize));
        }
        col.par_chunks_mut(CHUNK)
            .zip(val.par_chunks_mut(CHUNK))
            .enumerate()
            .with_min_len(64)
            .for_each(|(b, (cb, vb))| {
                let s = block_slice[b] as usize;
                let j = b - slice_ptr[s] as usize / CHUNK;
                for (o, r) in (s * CHUNK..((s + 1) * CHUNK).min(n)).enumerate() {
                    let k = a.row_ptr[r] + j;
                    if k < a.row_ptr[r + 1] {
                        cb[o] = a.col[k];
                        vb[o] = T::from_f64(a.val[k]);
                    }
                }
            });
        Self {
            n_rows: n,
            n_cols: a.n_cols,
            chunk: CHUNK,
            slice_ptr,
            slice_len,
            col,
            val,
            nnz: a.nnz(),
        }
    }

    /// Borrowed form for the kernel bodies.
    pub fn view(&self) -> foehncraft_kernels::amg::Sell<'_, T> {
        foehncraft_kernels::amg::Sell {
            chunk: self.chunk,
            slice_ptr: &self.slice_ptr,
            slice_len: &self.slice_len,
            col: &self.col,
            val: &self.val,
        }
    }

    /// Stored slots including padding.
    pub fn stored(&self) -> usize {
        self.col.len()
    }

    /// Bytes of the stored matrix (values and columns).
    pub fn bytes(&self) -> usize {
        self.stored() * (T::BYTES + 4) + 8 * self.slice_ptr.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The parallel transpose, `asymmetry` and `symmetric_part` give
    /// bitwise the plain sequential loops, on 1 and 3 threads, for a matrix
    /// with empty rows and columns, more columns than rows and long rows.
    #[test]
    fn transposes_match_the_sequential_loops() {
        let value = |i: usize, k: usize| ((i * 7919 + k * 104_729) % 1000) as f64 / 999.0 - 0.4;
        let matrix = |n: usize, m: usize, per_row: usize| {
            Csr::from_rows(
                m,
                (0..n)
                    .map(|i| {
                        (0..if i % 11 == 0 { 0 } else { 1 + i % per_row })
                            .map(|k| (((i * 31 + k * k * 17) % (m - 1)) as u32, value(i, k)))
                            .collect()
                    })
                    .collect(),
            )
        };
        let pool = |t| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(t)
                .build()
                .unwrap()
        };
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for a in [
            matrix(9000, 9000, 7),
            matrix(700, 1300, 90),
            matrix(40, 7, 5),
            Csr::from_rows(3, vec![]),
        ] {
            let mut columns: Vec<Vec<(u32, f64, u32)>> = vec![Vec::new(); a.n_cols];
            for i in 0..a.n_rows {
                for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                    columns[a.col[k] as usize].push((i as u32, a.val[k], k as u32));
                }
            }
            let flat: Vec<_> = columns.iter().flatten().copied().collect();
            for t in [1, 3] {
                let (b, map) = pool(t).install(|| a.transpose_with_map());
                assert_eq!((b.n_rows, b.n_cols), (a.n_cols, a.n_rows));
                for (j, c) in columns.iter().enumerate() {
                    assert_eq!(b.row_ptr[j + 1] - b.row_ptr[j], c.len());
                }
                assert!(b.col.iter().zip(&flat).all(|(x, y)| *x == y.0));
                assert!(
                    b.val
                        .iter()
                        .zip(&flat)
                        .all(|(x, y)| x.to_bits() == y.1.to_bits())
                );
                assert!(map.iter().zip(&flat).all(|(x, y)| *x == y.2));
                if a.n_rows != a.n_cols {
                    continue;
                }
                let entry = |i: usize, j: usize| a.row(i).find(|e| e.0 == j).map_or(0.0, |e| e.1);
                let (mut scale, mut most) = (0.0f64, 0.0f64);
                for i in 0..a.n_rows {
                    for (j, v) in a.row(i) {
                        scale = scale.max(v.abs());
                        most = most.max((v - entry(j, i)).abs());
                    }
                }
                let (d, s) = pool(t).install(|| (a.asymmetry(), a.symmetric_part()));
                assert_eq!(d.to_bits(), (most / scale).to_bits());
                for i in 0..a.n_rows {
                    for (j, v) in s.row(i) {
                        assert_eq!(v, 0.5 * entry(i, j) + 0.5 * entry(j, i));
                    }
                }
                let again = pool(t).install(|| s.par_copy());
                assert_eq!(bits(&again.val), bits(&s.val));
                assert!(again.same_pattern(&s));
            }
        }
    }

    /// A product on a known pattern (stage A refresh) gives bitwise the
    /// product of `matmul`, on 1 and 3 threads; a transpose with its map
    /// gives bitwise `transpose`, and its map gathers it again.
    #[test]
    fn products_on_known_patterns_match_the_full_products() {
        let n = 3 * 512 + 37;
        let rows = |seed: usize, cols: usize| -> Vec<Vec<(u32, f64)>> {
            (0..n)
                .map(|i| {
                    let mut r: Vec<(u32, f64)> = (0..1 + (i * seed) % 6)
                        .map(|k| {
                            (
                                ((i * 31 + k * 97 * seed) % cols) as u32,
                                0.3 + ((i + k) % 7) as f64 / 7.0,
                            )
                        })
                        .collect();
                    r.sort_by_key(|e| e.0);
                    r.dedup_by_key(|e| e.0);
                    r
                })
                .collect()
        };
        let a = Csr::from_rows(n, rows(3, n));
        let p = Csr::from_rows(n / 3, rows(5, n / 3));
        let want = a.matmul(&p);
        for threads in [1, 3] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let got = pool.install(|| a.matmul_on(&p, &want.pattern()));
            assert_eq!(got.row_ptr, want.row_ptr);
            assert_eq!(got.col, want.col);
            let bits = |m: &Csr| m.val.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&got), bits(&want), "{threads} threads");
        }
        let (r, map) = p.transpose_with_map();
        assert_eq!(r, p.transpose());
        assert_eq!(Csr::gathered(&r.pattern(), &p.val, &map), r);
    }

    /// The sliced-ELL conversion in parallel blocks gives the slots of the
    /// sequential loop of 2.2.0 (rows of different lengths, a partial last
    /// slice, empty rows).
    #[test]
    fn sell_from_csr_matches_the_sequential_fill() {
        let n = 3 * CHUNK + 7;
        let rows: Vec<Vec<(u32, f64)>> = (0..n)
            .map(|i| {
                (0..(i * 7) % 5)
                    .map(|k| (((i + 11 * k) % n) as u32, 0.1 + (i * 3 + k) as f64))
                    .collect()
            })
            .collect();
        let a = Csr::from_rows(n, rows);
        let got = SellMatrix::<f32>::from_csr(&a);
        let mut col = vec![0u32; got.col.len()];
        let mut val = vec![0.0f32; got.val.len()];
        for r in 0..n {
            let s = r / CHUNK;
            for (j, (c, v)) in a.row(r).enumerate() {
                let k = got.slice_ptr[s] as usize + j * CHUNK + r % CHUNK;
                col[k] = c as u32;
                val[k] = v as f32;
            }
        }
        assert_eq!(got.col, col);
        assert_eq!(
            got.val.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            val.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
    }

    fn lap1d(n: usize) -> Csr {
        let rows = (0..n)
            .map(|i| {
                let mut r = vec![(i as u32, 2.0)];
                if i > 0 {
                    r.push((i as u32 - 1, -1.0));
                }
                if i + 1 < n {
                    r.push((i as u32 + 1, -1.0));
                }
                r
            })
            .collect();
        Csr::from_rows(n, rows)
    }

    /// The product of two matrices with scattered, repeated columns equals
    /// the one of the reference (rows of pairs through `from_rows`), bit
    /// for bit, on any number of threads: `build_rows` joins blocks of rows
    /// in row order and `RowAccumulator` sums in arrival order.
    #[test]
    fn flat_products_equal_the_reference_bitwise() {
        let n = 1500; // more than two blocks of rows
        let row = |i: usize, shift: usize| -> Vec<(u32, f64)> {
            (0..1 + (i * 7 + shift) % 5)
                .map(|k| {
                    let c = (i * 31 + k * 97 + shift * 13) % n;
                    (c as u32, 0.1 + ((i + k * 3 + shift) % 11) as f64 * 0.37)
                })
                .collect()
        };
        let a = Csr::from_rows(n, (0..n).map(|i| row(i, 1)).collect());
        let b = Csr::from_rows(n, (0..n).map(|i| row(i, 2)).collect());
        let mut reference: Vec<Vec<(u32, f64)>> = Vec::new();
        for i in 0..n {
            let mut r = Vec::new();
            for (k, x) in a.row(i) {
                for (j, y) in b.row(k) {
                    r.push((j as u32, x * y));
                }
            }
            reference.push(r);
        }
        let reference = Csr::from_rows(n, reference);
        assert_eq!(a.matmul(&b), reference);
        for threads in [1, 3] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            assert_eq!(pool.install(|| a.matmul(&b)), reference);
        }
    }

    #[test]
    fn transpose_matmul_symmetry() {
        let a = lap1d(7);
        assert_eq!(a.transpose(), a);
        assert_eq!(a.asymmetry(), 0.0);
        let a2 = a.matmul(&a);
        assert_eq!(a2.row(3).collect::<Vec<_>>().len(), 5);
        let x: Vec<f64> = (0..7).map(|i| i as f64).collect();
        let y1 = a2.spmv(&x);
        let y2 = a.spmv(&a.spmv(&x));
        assert_eq!(y1, y2);
    }

    /// ½(A + Aᵀ) of a convection–diffusion matrix: upwind rows with an
    /// entry whose transpose is missing (one-sided coupling) keep half of
    /// it on both sides; the result is symmetric with the diagonal of A.
    #[test]
    fn symmetric_part_of_a_convection_matrix() {
        let rows = vec![
            vec![(0, 3.0), (1, -1.0)],
            vec![(0, -2.0), (1, 4.0), (2, -1.5)],
            vec![(2, 2.0)],
        ];
        let a = Csr::from_rows(3, rows);
        assert!(a.asymmetry() > 0.0);
        let s = a.symmetric_part();
        assert_eq!(s.asymmetry(), 0.0);
        assert_eq!(s.diagonal(), a.diagonal());
        let r1: Vec<_> = s.row(1).collect();
        assert_eq!(r1, vec![(0, -1.5), (1, 4.0), (2, -0.75)]);
        let r2: Vec<_> = s.row(2).collect();
        assert_eq!(r2, vec![(1, -0.75), (2, 2.0)]);
        // a symmetric matrix is its own symmetric part
        assert_eq!(lap1d(5).symmetric_part(), lap1d(5));
    }

    #[test]
    fn sell_round_trip() {
        let a = lap1d(70);
        let s = SellMatrix::<f64>::from_csr(&a);
        let x: Vec<f64> = (0..70).map(|i| (i as f64).sin()).collect();
        let y = a.spmv(&x);
        for (i, yi) in y.iter().enumerate() {
            // SAFETY: built by from_csr.
            let v = unsafe { s.view().row(i, &x) };
            assert_eq!(v, *yi);
        }
    }
}
