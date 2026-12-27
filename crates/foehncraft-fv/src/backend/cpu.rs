//! CPU backend: the kernel bodies in multi-threaded loops (rayon).
//!
//! Each output value is computed by one iteration from its index, so the
//! results are bitwise the same for any number of threads (D31).
// D202: a named unsafe module (tools/check/unsafe_modules.py);
// every unsafe block has a `// SAFETY:` comment.
#![allow(unsafe_code)]

use super::{Backend, FaceSettings, Limiter, V};
use crate::amg::cycle::LevelOps;
use crate::amg::dist::{DistHierarchy, LevelPlan, distribute};
use crate::amg::{Hierarchy, Precision, SellMatrix};
use crate::disc::{CHUNK, Discretisation};
use foehncraft_core::Real;
use foehncraft_core::exact::{ExactSum, max_total, min_total};
use foehncraft_kernels::fv::{self, FaceInputs, SellLayout, Vec3};
use foehncraft_kernels::{amg, blas, spmv};
use foehncraft_mesh::decompose::Ranks;
use rayon::prelude::*;

/// Indices per task of the parallel loops.
const GRAIN: usize = 1 << 14;

/// Values per task of the exact reductions.
const EXACT_GRAIN: usize = 1 << 12;

/// Matrix entries a loop over the rows of a matrix must have before it is
/// handed to the pool ([`Workers::grain`]): the entries of [`GRAIN`] rows of
/// a fine matrix.
const POOL_ENTRIES: usize = 7 * GRAIN;

/// Fewest matrix entries of a task of such a loop.
const TASK_ENTRIES: usize = 1 << 14;

/// Exact dot product of `x` and `y` (D31 (1)): the exact sum of the rounded
/// products, rounded once, so the bits depend neither on the thread count
/// nor on the order or the split of the cells between ranks.
pub fn exact_dot(w: &Workers, x: &[f64], y: &[f64]) -> f64 {
    exact_dot_acc(w, x, y).value()
}

/// The accumulator of [`exact_dot`], for a reduction across ranks.
pub fn exact_dot_acc(w: &Workers, x: &[f64], y: &[f64]) -> ExactSum {
    assert_eq!(x.len(), y.len(), "dot product of unequal lengths");
    let chunk = |(a, b): (&[f64], &[f64])| {
        let mut s = ExactSum::new();
        s.add_products(a, b);
        s
    };
    let merge = |mut a: ExactSum, b: ExactSum| {
        a.merge(&b);
        a
    };
    if w.inline(x.len()) {
        chunk((x, y))
    } else {
        w.install(|| {
            x.par_chunks(EXACT_GRAIN)
                .zip(y.par_chunks(EXACT_GRAIN))
                .map(chunk)
                .reduce(ExactSum::new, merge)
        })
    }
}

/// Minimum and maximum of `x`, independent of order and grouping
/// ([`min_total`], [`max_total`]); (+∞, −∞) for no values.
pub fn min_max(w: &Workers, x: &[f64]) -> (f64, f64) {
    let fold = |c: &[f64]| {
        c.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| {
                (min_total(a, v), max_total(b, v))
            })
    };
    if w.inline(x.len()) {
        fold(x)
    } else {
        w.install(|| {
            x.par_chunks(EXACT_GRAIN).map(fold).reduce(
                || (f64::INFINITY, f64::NEG_INFINITY),
                |(a, b), (c, d)| (min_total(a, c), max_total(b, d)),
            )
        })
    }
}

/// The threads of the backend. Handing a loop to the pool costs two thread
/// switches, more than the loop itself on a small mesh or on a coarse level
/// of a multigrid cycle. So a pool of one thread and a loop of one task run
/// on the calling thread. The values do not depend on where a loop runs
/// (D31).
pub struct Workers {
    pool: rayon::ThreadPool,
    serial: bool,
}

impl Workers {
    /// A pool of `threads` threads (`None`: one per core).
    pub fn new(threads: Option<usize>) -> anyhow::Result<Self> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads.unwrap_or(0))
            .build()?;
        let serial = pool.current_num_threads() == 1;
        Ok(Self { pool, serial })
    }

    fn threads(&self) -> usize {
        self.pool.current_num_threads()
    }

    /// A loop over `n` indices runs on the calling thread.
    fn inline(&self, n: usize) -> bool {
        self.serial || n <= GRAIN
    }

    fn install<R: Send>(&self, f: impl FnOnce() -> R + Send) -> R {
        self.pool.install(f)
    }

    /// Rows per task of a loop over the `n` rows of a matrix with `entries`
    /// stored entries; `None`: the loop runs on the calling thread.
    ///
    /// The rows alone say little about the work: on a stretched mesh a
    /// coarse level of smoothed aggregation has a few thousand rows of
    /// hundreds of entries each. Counted by rows such levels ran on one
    /// thread and took a quarter of a run on four.
    fn grain(&self, n: usize, entries: usize) -> Option<usize> {
        if self.serial || n < 2 || (n <= GRAIN && entries <= POOL_ENTRIES) {
            return None;
        }
        // about four tasks per thread, so that uneven rows share out
        let tasks = (entries / TASK_ENTRIES).clamp(1, 4 * self.threads());
        Some(n.div_ceil(tasks).clamp(1, GRAIN))
    }
}

/// `dst` = `src` (of one length) on the threads of the pool.
pub fn par_copy(w: &Workers, src: &[f64], dst: &mut [f64]) {
    assert_eq!(src.len(), dst.len(), "copy between unequal lengths");
    if w.inline(src.len()) {
        dst.copy_from_slice(src);
    } else {
        w.install(|| {
            dst.par_chunks_mut(GRAIN)
                .zip(src.par_chunks(GRAIN))
                .for_each(|(d, s)| d.copy_from_slice(s))
        });
    }
}

/// CPU backend.
pub struct CpuBackend {
    d: Discretisation,
    pool: Workers,
    vecs: Vec<Vec<f64>>,
    scratch: Vec<f64>,
    val: Vec<f64>,
    eps2: Option<(f64, Vec<f64>)>,
    amg: Option<Amg>,
    /// The hierarchies of the inactive slots, and the active slot.
    parked: Vec<Option<Amg>>,
    slot: usize,
    /// The other ranks of a decomposed run (MPI step W3); `None` on one
    /// partition.
    ranks: Option<Ranks>,
}

/// One level of the hierarchy in precision `T`, with its cycle vectors.
struct LevelData<T> {
    a: SellMatrix<T>,
    dinv: Vec<T>,
    p: SellMatrix<T>,
    r: SellMatrix<T>,
    steps: Vec<(f64, f64)>,
}

/// The hierarchy in precision `T`; `x`, `b` have L + 1 entries (the
/// coarsest last), `w`, `d` have L.
struct AmgData<T> {
    levels: Vec<LevelData<T>>,
    coarse_n: usize,
    coarse_inv: Vec<T>,
    x: Vec<Vec<T>>,
    b: Vec<Vec<T>>,
    w: Vec<Vec<T>>,
    d: Vec<Vec<T>>,
    /// Layouts and exchanges of the levels on ranks (MPI step W4); `None`
    /// on one rank.
    plans: Option<Vec<LevelPlan>>,
}

/// Fills the ghost entries of `x` (a vector of a level in `plan`'s layout)
/// from their owners: one message each way per peer.
fn exchange_level<T: Real>(plan: &LevelPlan, ranks: &Ranks, x: &mut [T]) {
    for peer in &plan.peers {
        let send: Vec<f64> = peer.send.iter().map(|&i| x[i as usize].to_f64()).collect();
        let mut recv = vec![0.0; peer.recv.len()];
        ranks
            .comm
            .send_recv_f64(&send, peer.rank, &mut recv, peer.rank);
        for (&i, v) in peer.recv.iter().zip(recv) {
            x[i as usize] = T::from_f64(v);
        }
    }
}

enum Amg {
    F32(AmgData<f32>),
    F64(AmgData<f64>),
}

/// Fills `out[i] = f(i)` in parallel, one value per index.
fn par_fill<T: Real>(pool: &Workers, out: &mut [T], f: impl Fn(usize, T) -> T + Sync) {
    if pool.inline(out.len()) {
        for (i, o) in out.iter_mut().enumerate() {
            *o = f(i, *o);
        }
        return;
    }
    pool.install(|| {
        out.par_chunks_mut(GRAIN).enumerate().for_each(|(c, ch)| {
            for (j, o) in ch.iter_mut().enumerate() {
                *o = f(c * GRAIN + j, *o);
            }
        })
    });
}

/// As [`par_fill`] for the rows of a dense matrix of `entries` entries: the
/// tasks follow the entries ([`Workers::grain`]).
fn par_rows<T: Real>(pool: &Workers, entries: usize, out: &mut [T], f: impl Fn(usize) -> T + Sync) {
    let Some(grain) = pool.grain(out.len(), entries) else {
        for (i, o) in out.iter_mut().enumerate() {
            *o = f(i);
        }
        return;
    };
    pool.install(|| {
        out.par_chunks_mut(grain).enumerate().for_each(|(c, ch)| {
            for (j, o) in ch.iter_mut().enumerate() {
                *o = f(c * grain + j);
            }
        })
    });
}

/// `out[i] = f(i, (A x)ᵢ, out[i])` for the rows of `a`, a slice of the
/// matrix at a time ([`spmv::sell_slice`]: the bits of the row gather), in
/// tasks that follow the stored entries ([`Workers::grain`]).
///
/// # Safety
/// `a` has slices of [`CHUNK`] rows, at least `out.len()` rows, and columns
/// inside `x`.
unsafe fn par_sell<T: Real>(
    pool: &Workers,
    a: &amg::Sell<'_, T>,
    x: &[T],
    out: &mut [T],
    f: impl Fn(usize, T, T) -> T + Sync,
) {
    assert_eq!(a.chunk, CHUNK, "slice height");
    let task = |first: usize, out: &mut [T]| {
        let mut ax = [T::ZERO; CHUNK];
        for (s, o) in out.chunks_mut(CHUNK).enumerate() {
            let row = first + s * CHUNK;
            // SAFETY: the slice of an existing row; guaranteed by the
            // caller of `par_sell`.
            unsafe {
                spmv::sell_slice(
                    row / CHUNK,
                    a.slice_ptr,
                    a.slice_len,
                    a.col,
                    a.val,
                    x,
                    &mut ax,
                )
            };
            for (lane, o) in o.iter_mut().enumerate() {
                *o = f(row + lane, ax[lane], *o);
            }
        }
    };
    match pool.grain(out.len(), a.val.len()) {
        None => task(0, out),
        Some(g) => {
            let g = g.next_multiple_of(CHUNK);
            pool.install(|| {
                out.par_chunks_mut(g)
                    .enumerate()
                    .for_each(|(c, ch)| task(c * g, ch))
            })
        }
    }
}

impl<T: Real> AmgData<T> {
    fn new(h: &Hierarchy) -> Self {
        let cv = |v: &[f64]| {
            v.par_iter()
                .with_min_len(GRAIN)
                .map(|&x| T::from_f64(x))
                .collect::<Vec<T>>()
        };
        let levels: Vec<LevelData<T>> = h
            .levels
            .iter()
            .map(|l| LevelData {
                a: SellMatrix::from_csr(&l.a),
                dinv: cv(&l.dinv),
                p: SellMatrix::from_csr(&l.p),
                r: SellMatrix::from_csr(&l.r),
                steps: l.steps.clone(),
            })
            .collect();
        let mut sizes: Vec<usize> = h.levels.iter().map(|l| l.a.n_rows).collect();
        sizes.push(h.coarse_n);
        let zeros = |n: usize| vec![T::ZERO; n];
        Self {
            coarse_n: h.coarse_n,
            coarse_inv: cv(&h.coarse_inv),
            x: sizes.iter().map(|&n| zeros(n)).collect(),
            b: sizes.iter().map(|&n| zeros(n)).collect(),
            w: sizes[..levels.len()].iter().map(|&n| zeros(n)).collect(),
            d: sizes[..levels.len()].iter().map(|&n| zeros(n)).collect(),
            levels,
            plans: None,
        }
    }

    /// The part of a rank (MPI step W4): own rows with local columns, the
    /// level vectors in the local layouts (own entries, then ghosts).
    fn from_dist(h: &DistHierarchy) -> Self {
        let cv = |v: &[f64]| {
            v.par_iter()
                .with_min_len(GRAIN)
                .map(|&x| T::from_f64(x))
                .collect::<Vec<T>>()
        };
        let levels: Vec<LevelData<T>> = h
            .levels
            .iter()
            .map(|l| LevelData {
                a: SellMatrix::from_csr(&l.a),
                dinv: cv(&l.dinv),
                p: SellMatrix::from_csr(&l.p),
                r: SellMatrix::from_csr(&l.r),
                steps: l.steps.clone(),
            })
            .collect();
        let sizes: Vec<usize> = h.plans.iter().map(|p| p.global.len()).collect();
        let zeros = |n: usize| vec![T::ZERO; n];
        Self {
            coarse_n: h.coarse_n,
            coarse_inv: cv(&h.coarse_inv),
            x: sizes.iter().map(|&n| zeros(n)).collect(),
            b: sizes.iter().map(|&n| zeros(n)).collect(),
            w: sizes[..levels.len()].iter().map(|&n| zeros(n)).collect(),
            d: sizes[..levels.len()].iter().map(|&n| zeros(n)).collect(),
            levels,
            plans: Some(h.plans.clone()),
        }
    }

    /// Own entries of level `l` (all entries on one rank).
    fn own(&self, l: usize) -> usize {
        self.plans.as_ref().map_or(self.b[l].len(), |p| p[l].n_own)
    }

    /// Fills the ghosts of x_l (w_l with `residual`) on ranks.
    fn exchange(&mut self, ranks: Option<&Ranks>, l: usize, residual: bool) {
        if let (Some(p), Some(r)) = (&self.plans, ranks) {
            let v = if residual {
                &mut self.w[l]
            } else {
                &mut self.x[l]
            };
            exchange_level(&p[l], r, v);
        }
    }

    fn load_rhs(&mut self, pool: &Workers, r: &[f64]) {
        let n = self.own(0);
        // SAFETY: the own entries of b_0 are the own cells of r.
        par_fill(pool, &mut self.b[0][..n], |i, _| unsafe {
            amg::convert(i, r)
        });
    }

    fn store(&self, pool: &Workers, z: &mut [f64]) {
        let x = &self.x[0];
        let n = self.own(0);
        // SAFETY: as above.
        par_fill(pool, &mut z[..n], |i, _| unsafe { amg::convert(i, x) });
    }

    fn smooth_first(&mut self, pool: &Workers, l: usize, c2: f64) {
        let c2 = T::from_f64(c2);
        let n = self.own(l);
        let (dinv, b) = (&self.levels[l].dinv, &self.b[l]);
        // SAFETY: the own entries of the level vectors are the rows of A_l.
        par_fill(pool, &mut self.d[l][..n], |i, _| unsafe {
            amg::smooth_first(i, dinv, b, c2)
        });
        let d = &self.d[l];
        par_fill(pool, &mut self.x[l][..n], |i, _| d[i]);
    }

    fn smooth_step(&mut self, pool: &Workers, ranks: Option<&Ranks>, l: usize, c1: f64, c2: f64) {
        self.exchange(ranks, l, false);
        let (c1, c2) = (T::from_f64(c1), T::from_f64(c2));
        let n = self.own(l);
        let lv = &self.levels[l];
        let (a, dinv, b, x) = (lv.a.view(), &lv.dinv, &self.b[l], &self.x[l]);
        // SAFETY: A_l was built by `SellMatrix::from_csr` for these sizes;
        // its columns are inside the layout of x_l.
        unsafe {
            par_sell(pool, &a, x, &mut self.d[l][..n], |i, ax, di| {
                // (`amg::smooth_step` with its product given)
                c1 * di + c2 * (dinv[i] * (b[i] - ax))
            })
        };
        let d = &self.d[l];
        par_fill(pool, &mut self.x[l][..n], |i, xi| amg::add(xi, d[i]));
    }

    fn restrict(&mut self, pool: &Workers, ranks: Option<&Ranks>, l: usize) {
        self.exchange(ranks, l, false);
        let (n, nc) = (self.own(l), self.own(l + 1));
        let lv = &self.levels[l];
        let (a, b, x) = (lv.a.view(), &self.b[l], &self.x[l]);
        // SAFETY: as above.
        unsafe { par_sell(pool, &a, x, &mut self.w[l][..n], |i, ax, _| b[i] - ax) };
        self.exchange(ranks, l, true);
        let lv = &self.levels[l];
        let (r, w) = (lv.r.view(), &self.w[l]);
        // SAFETY: R_l has the own rows of level l + 1 and the columns of
        // level l.
        unsafe { par_sell(pool, &r, w, &mut self.b[l + 1][..nc], |_, rw, _| rw) };
    }

    fn coarse(&mut self, pool: &Workers, ranks: Option<&Ranks>) {
        let nl = self.levels.len();
        let n = self.coarse_n;
        match (&self.plans, ranks) {
            (Some(p), Some(r)) => {
                // gather b_L whole (every entry is own or ghost), solve
                // every row in global order (replicated), keep the layout
                let plan = &p[nl];
                exchange_level(plan, r, &mut self.b[nl]);
                let mut bg = vec![T::ZERO; n];
                for (k, &g) in plan.global.iter().enumerate() {
                    bg[g as usize] = self.b[nl][k];
                }
                let mut xg = vec![T::ZERO; n];
                let m = &self.coarse_inv;
                // SAFETY: the dense inverse is n × n.
                par_rows(pool, n * n, &mut xg, |i| unsafe {
                    amg::dense_row(i, n, m, &bg)
                });
                for (k, &g) in plan.global.iter().enumerate() {
                    self.x[nl][k] = xg[g as usize];
                }
            }
            _ => {
                let (m, b) = (&self.coarse_inv, &self.b[nl]);
                // SAFETY: the dense inverse is n × n.
                par_rows(pool, n * n, &mut self.x[nl], |i| unsafe {
                    amg::dense_row(i, n, m, b)
                });
            }
        }
    }

    fn prolong(&mut self, pool: &Workers, ranks: Option<&Ranks>, l: usize) {
        // the coarsest level is whole after `coarse`
        if l + 1 < self.levels.len() {
            self.exchange(ranks, l + 1, false);
        }
        let n = self.own(l);
        let (lo, hi) = self.x.split_at_mut(l + 1);
        let (p, xc) = (self.levels[l].p.view(), &hi[0]);
        // SAFETY: P_l has the own rows of level l and the columns of level
        // l + 1.
        unsafe { par_sell(pool, &p, xc, &mut lo[l][..n], |_, px, xi| xi + px) };
    }
}

macro_rules! with_amg {
    ($self:ident, $a:ident => $e:expr) => {
        match $self.amg.as_mut() {
            Some(Amg::F32($a)) => $e,
            Some(Amg::F64($a)) => $e,
            None => anyhow::bail!("no multigrid hierarchy loaded"),
        }
    };
}

/// A raw pointer that may be shared by the threads of a gather loop in
/// which every index writes its own, disjoint outputs.
#[derive(Clone, Copy)]
struct Shared(*mut f64);
// SAFETY: used only where each thread writes disjoint entries.
unsafe impl Send for Shared {}
// SAFETY: as above.
unsafe impl Sync for Shared {}

impl CpuBackend {
    /// New backend on `threads` threads (`None`: all cores).
    pub fn new(d: Discretisation, threads: Option<usize>) -> anyhow::Result<Self> {
        Self::build(d, threads, None)
    }

    /// New backend for one rank of a decomposed run (MPI step W3): `d` is
    /// the discretisation of the rank's local mesh, `ranks` its link to the
    /// others. Cell vectors carry the halo cells after the own ones; an
    /// operation that reads a vector across faces first fills its halo
    /// from the owners (φ before the gradient, the gradient and ψ before
    /// the face coefficients, x before a matrix product), dot products and
    /// extrema are exact over all ranks. So every rank computes bitwise the
    /// values of its cells in the one-rank run.
    pub fn on_ranks(
        d: Discretisation,
        threads: Option<usize>,
        ranks: Ranks,
    ) -> anyhow::Result<Self> {
        let halo: usize = ranks.halo.neighbours.iter().map(|n| n.recv.len()).sum();
        anyhow::ensure!(
            halo == d.n_halo,
            "the halo plan has {halo} halo cells, the discretisation {}",
            d.n_halo
        );
        Self::build(d, threads, Some(ranks))
    }

    fn build(
        d: Discretisation,
        threads: Option<usize>,
        ranks: Option<Ranks>,
    ) -> anyhow::Result<Self> {
        let pool = Workers::new(threads)?;
        let mut vecs = vec![Vec::new(); V::COUNT];
        for v in V::CELL {
            vecs[v.index()] = vec![0.0; d.n_cells + d.n_halo];
        }
        for v in V::FACE {
            vecs[v.index()] = vec![0.0; d.n_faces];
        }
        vecs[V::Psi.index()].fill(1.0);
        let val = vec![0.0; d.sell.stored()];
        Ok(Self {
            d,
            pool,
            vecs,
            scratch: Vec::new(),
            val,
            eps2: None,
            amg: None,
            parked: Vec::new(),
            slot: 0,
            ranks,
        })
    }

    fn v(&self, v: V) -> &[f64] {
        &self.vecs[v.index()]
    }

    /// Fills the halo entries of the cell vectors `vs` from the owning
    /// ranks (nothing on one partition).
    fn exchange(&mut self, vs: &[V]) {
        let Some(r) = &self.ranks else { return };
        let mut taken: Vec<Vec<f64>> = vs
            .iter()
            .map(|v| std::mem::take(&mut self.vecs[v.index()]))
            .collect();
        {
            let mut refs: Vec<&mut [f64]> = taken.iter_mut().map(|x| x.as_mut_slice()).collect();
            r.exchange(&mut refs);
        }
        for (v, x) in vs.iter().zip(taken) {
            self.vecs[v.index()] = x;
        }
    }

    /// Computes `out[i] = body(self, i)` for the own cells into the scratch
    /// buffer and swaps it in, so `out` may also be an input; the halo
    /// entries of `out` are kept.
    fn map_into(&mut self, out: V, body: impl Fn(&Self, usize) -> f64 + Sync) {
        let len = self.vecs[out.index()].len();
        let n = self.d.n_cells;
        let mut s = std::mem::take(&mut self.scratch);
        s.resize(len, 0.0);
        s[n..].copy_from_slice(&self.vecs[out.index()][n..]);
        let s_all = &mut s;
        let s = &mut s_all[..n];
        let this = &*self;
        if this.pool.inline(n) {
            for (i, o) in s.iter_mut().enumerate() {
                *o = body(this, i);
            }
        } else {
            this.pool.install(|| {
                s.par_chunks_mut(GRAIN).enumerate().for_each(|(c, ch)| {
                    for (j, o) in ch.iter_mut().enumerate() {
                        *o = body(this, c * GRAIN + j);
                    }
                })
            });
        }
        let mut s = std::mem::take(s_all);
        std::mem::swap(&mut s, &mut self.vecs[out.index()]);
        self.scratch = s;
    }

    /// Computes `out[i] = body(self, i, (A x)ᵢ)` for the own cells, as
    /// [`CpuBackend::map_into`] with the product of the matrix.
    fn product_into(&mut self, x: V, out: V, body: impl Fn(&Self, usize, f64) -> f64 + Sync) {
        let len = self.vecs[out.index()].len();
        let n = self.d.n_cells;
        let mut s = std::mem::take(&mut self.scratch);
        s.resize(len, 0.0);
        s[n..].copy_from_slice(&self.vecs[out.index()][n..]);
        let this = &*self;
        let a = amg::Sell {
            chunk: this.d.sell.chunk,
            slice_ptr: &this.d.sell.slice_ptr,
            slice_len: &this.d.sell.slice_len,
            col: &this.d.sell.col,
            val: &this.val,
        };
        // SAFETY: the structure was built by `sell_structure` for this
        // mesh; every column is a cell index.
        unsafe {
            par_sell(&this.pool, &a, this.v(x), &mut s[..n], |i, ax, _| {
                body(this, i, ax)
            })
        };
        std::mem::swap(&mut s, &mut self.vecs[out.index()]);
        self.scratch = s;
    }

    fn grad_view(&self) -> Vec3<'_, f64> {
        Vec3 {
            x: self.v(V::Gx),
            y: self.v(V::Gy),
            z: self.v(V::Gz),
        }
    }
}

impl Backend for CpuBackend {
    fn release(&mut self) {
        self.d = Discretisation::default();
        self.vecs = Vec::new();
        self.scratch = Vec::new();
        self.val = Vec::new();
        self.eps2 = None;
        self.amg = None;
        self.parked = Vec::new();
    }

    fn name(&self) -> String {
        if self.pool.threads() == 1 {
            "cpu-serial".into()
        } else {
            "cpu".into()
        }
    }

    fn device(&self) -> String {
        format!("CPU, {} threads", self.pool.threads())
    }

    fn n_cells(&self) -> usize {
        self.d.n_cells
    }

    fn upload(&mut self, v: V, data: &[f64]) -> anyhow::Result<()> {
        // a cell vector takes the own cells (the halo is filled by the
        // exchange before it is read) or the own and halo cells
        let own = self.d.n_cells;
        let t = &mut self.vecs[v.index()];
        let is_cell = V::CELL.contains(&v);
        anyhow::ensure!(
            t.len() == data.len() || (is_cell && data.len() == own),
            "upload of {v:?}: wrong length"
        );
        par_copy(&self.pool, data, &mut t[..data.len()]);
        Ok(())
    }

    fn download(&mut self, v: V) -> anyhow::Result<Vec<f64>> {
        // a cell vector without its halo
        let x = &self.vecs[v.index()];
        let x = if V::CELL.contains(&v) {
            &x[..self.d.n_cells]
        } else {
            &x[..]
        };
        let mut out = vec![0.0; x.len()];
        par_copy(&self.pool, x, &mut out);
        Ok(out)
    }

    fn sync(&mut self) -> anyhow::Result<()> {
        Ok(())
    }

    fn gradient(&mut self) -> anyhow::Result<()> {
        self.exchange(&[V::Phi]);
        let nc = self.d.n_cells;
        let mut gx_all = std::mem::take(&mut self.vecs[V::Gx.index()]);
        let mut gy_all = std::mem::take(&mut self.vecs[V::Gy.index()]);
        let mut gz_all = std::mem::take(&mut self.vecs[V::Gz.index()]);
        let (gx, gy, gz) = (&mut gx_all[..nc], &mut gy_all[..nc], &mut gz_all[..nc]);
        let (d, phi) = (&self.d, &self.vecs[V::Phi.index()]);
        let (topo, bc, w) = (d.topology(), d.boundary(), d.lsq.view());
        let fill = |first: usize, x: &mut [f64], y: &mut [f64], z: &mut [f64]| {
            for j in 0..x.len() {
                // SAFETY: the discretisation was built from a validated
                // mesh; first + j is a local cell.
                let g = unsafe { fv::lsq_gradient(first + j, &topo, &w, phi, &bc) };
                x[j] = g[0];
                y[j] = g[1];
                z[j] = g[2];
            }
        };
        if self.pool.inline(gx.len()) {
            fill(0, gx, gy, gz);
        } else {
            self.pool.install(|| {
                gx.par_chunks_mut(GRAIN)
                    .zip(gy.par_chunks_mut(GRAIN))
                    .zip(gz.par_chunks_mut(GRAIN))
                    .enumerate()
                    .for_each(|(ci, ((x, y), z))| fill(ci * GRAIN, x, y, z))
            });
        }
        self.vecs[V::Gx.index()] = gx_all;
        self.vecs[V::Gy.index()] = gy_all;
        self.vecs[V::Gz.index()] = gz_all;
        // the face coefficients read the gradient of both cells of a face
        self.exchange(&[V::Gx, V::Gy, V::Gz]);
        Ok(())
    }

    fn limiter(&mut self, l: Limiter) -> anyhow::Result<()> {
        let eps2: Vec<f64> = match l {
            Limiter::None => {
                self.vecs[V::Psi.index()].fill(1.0);
                return Ok(());
            }
            Limiter::Venkatakrishnan { k } => match &self.eps2 {
                Some((kk, e)) if *kk == k => e.clone(),
                _ => {
                    let e = self.d.venkat_eps2(k);
                    self.eps2 = Some((k, e.clone()));
                    e
                }
            },
            Limiter::VenkatakrishnanWang { k } => {
                let (mn, mx) = self.min_max(V::Phi)?;
                let e = k * (mx - mn);
                vec![e * e]
            }
            // a negative single ε² selects Barth–Jespersen
            Limiter::BarthJespersen => vec![-1.0],
        };
        self.map_into(V::Psi, |s, c| {
            let d = &s.d;
            // SAFETY: as in `gradient`; eps2 has one entry or one per cell.
            unsafe {
                fv::venkat_limiter(
                    c,
                    &d.topology(),
                    s.v(V::Phi),
                    &d.boundary(),
                    &s.grad_view(),
                    &d.cell_centroid.view(),
                    &d.face_centroid.view(),
                    &eps2,
                )
            }
        });
        // the face coefficients read ψ of the upwind cell
        self.exchange(&[V::Psi]);
        Ok(())
    }

    fn faces(&mut self, st: FaceSettings) -> anyhow::Result<()> {
        let mut cp = std::mem::take(&mut self.vecs[V::Cp.index()]);
        let mut cn = std::mem::take(&mut self.vecs[V::Cn.index()]);
        let mut bf = std::mem::take(&mut self.vecs[V::Bf.index()]);
        let d = &self.d;
        let inp = FaceInputs {
            topo: d.topology(),
            bc: d.boundary(),
            mass_flux: &d.mass_flux,
            gamma: &d.gamma,
            dgeo: &d.dgeo,
            k: d.k.view(),
            weight: &d.weight,
            face_centroid: d.face_centroid.view(),
            cell_centroid: d.cell_centroid.view(),
            shift: d.shift.view(),
            phi: self.v(V::Phi),
            grad: self.grad_view(),
            psi: self.v(V::Psi),
            blend: st.blend,
            central: st.central,
            beta: st.beta,
            nonorth: if st.nonorth { 1.0 } else { 0.0 },
            nonorth_limit: st.nonorth_limit,
            bound: 0.0,
        };
        let fill = |first: usize, a: &mut [f64], b: &mut [f64], c: &mut [f64]| {
            for j in 0..a.len() {
                // SAFETY: first + j is a face of the discretisation.
                let (x, y, z) = unsafe { fv::face_coefficients(first + j, &inp) };
                a[j] = x;
                b[j] = y;
                c[j] = z;
            }
        };
        if self.pool.inline(cp.len()) {
            fill(0, &mut cp, &mut cn, &mut bf);
        } else {
            self.pool.install(|| {
                cp.par_chunks_mut(GRAIN)
                    .zip(cn.par_chunks_mut(GRAIN))
                    .zip(bf.par_chunks_mut(GRAIN))
                    .enumerate()
                    .for_each(|(ci, ((a, b), c))| fill(ci * GRAIN, a, b, c))
            });
        }
        self.vecs[V::Cp.index()] = cp;
        self.vecs[V::Cn.index()] = cn;
        self.vecs[V::Bf.index()] = bf;
        Ok(())
    }

    fn assemble(&mut self, alpha: f64) -> anyhow::Result<()> {
        let mut rhs = std::mem::take(&mut self.vecs[V::Rhs.index()]);
        let mut dinv = std::mem::take(&mut self.vecs[V::Dinv.index()]);
        let (pv, pr, pd) = (
            Shared(self.val.as_mut_ptr()),
            Shared(rhs.as_mut_ptr()),
            Shared(dinv.as_mut_ptr()),
        );
        let d = &self.d;
        let topo = d.topology();
        let layout = SellLayout {
            chunk: d.sell.chunk,
            slice_ptr: &d.sell.slice_ptr,
        };
        let (cp, cn, bf, phi) = (self.v(V::Cp), self.v(V::Cn), self.v(V::Bf), self.v(V::Phi));
        let n = d.n_cells;
        let rows = |ci: usize| {
            let (pv, pr, pd) = (pv, pr, pd);
            for c in ci * GRAIN..((ci + 1) * GRAIN).min(n) {
                // SAFETY: row c and rhs[c], dinv[c] are written by this
                // iteration only; the SELL storage has a slot for every
                // interior face of c.
                unsafe {
                    fv::assemble_row(
                        c, &topo, cp, cn, bf, &d.source, phi, alpha, &layout, pv.0, pr.0, pd.0,
                    )
                }
            }
        };
        if self.pool.inline(n) {
            (0..n.div_ceil(GRAIN)).for_each(rows);
        } else {
            self.pool
                .install(|| (0..n.div_ceil(GRAIN)).into_par_iter().for_each(rows));
        }
        self.vecs[V::Rhs.index()] = rhs;
        self.vecs[V::Dinv.index()] = dinv;
        Ok(())
    }

    fn spmv(&mut self, x: V, out: V) -> anyhow::Result<()> {
        self.exchange(&[x]);
        self.product_into(x, out, |_, _, ax| ax);
        Ok(())
    }

    fn residual(&mut self, x: V, b: V, out: V) -> anyhow::Result<()> {
        self.exchange(&[x]);
        self.product_into(x, out, |s, r, ax| s.v(b)[r] - ax);
        Ok(())
    }

    fn dot(&mut self, a: V, b: V) -> anyhow::Result<f64> {
        let n = self.d.n_cells;
        let (x, y) = (&self.v(a)[..n], &self.v(b)[..n]);
        Ok(match &self.ranks {
            None => exact_dot(&self.pool, x, y),
            Some(r) => r.comm.sum_exact(&exact_dot_acc(&self.pool, x, y)),
        })
    }

    fn min_max(&mut self, a: V) -> anyhow::Result<(f64, f64)> {
        let (lo, hi) = min_max(&self.pool, &self.v(a)[..self.d.n_cells]);
        Ok(match &self.ranks {
            None => (lo, hi),
            Some(r) => (r.comm.min(lo), r.comm.max(hi)),
        })
    }

    fn update_p(&mut self, beta: f64, omega: f64) -> anyhow::Result<()> {
        // SAFETY: all cell vectors have the same length.
        self.map_into(V::P, |s, i| unsafe {
            blas::update_p(i, s.v(V::R), s.v(V::P), s.v(V::Vv), beta, omega)
        });
        Ok(())
    }

    fn sub_scaled(&mut self, x: V, z: V, alpha: f64, out: V) -> anyhow::Result<()> {
        // SAFETY: as above.
        self.map_into(out, |s, i| unsafe {
            blas::sub_scaled(i, s.v(x), s.v(z), alpha)
        });
        Ok(())
    }

    fn update_x(&mut self, alpha: f64, omega: f64) -> anyhow::Result<()> {
        // SAFETY: as above.
        self.map_into(V::Phi, |s, i| unsafe {
            blas::update_x(i, s.v(V::Phi), s.v(V::Ph), s.v(V::Sh), alpha, omega)
        });
        Ok(())
    }

    fn precondition(&mut self, x: V, out: V) -> anyhow::Result<()> {
        // SAFETY: as above.
        self.map_into(out, |s, i| unsafe { blas::scale(i, s.v(V::Dinv), s.v(x)) });
        Ok(())
    }

    fn copy(&mut self, src: V, dst: V) -> anyhow::Result<()> {
        if src != dst {
            let mut d = std::mem::take(&mut self.vecs[dst.index()]);
            let s = &self.vecs[src.index()];
            d.resize(s.len(), 0.0);
            par_copy(&self.pool, s, &mut d);
            self.vecs[dst.index()] = d;
        }
        Ok(())
    }

    fn axpy(&mut self, alpha: f64, x: V, y: V) -> anyhow::Result<()> {
        // SAFETY: all cell vectors have the same length.
        self.map_into(y, |s, i| unsafe { blas::axpy(i, alpha, s.v(x), s.v(y)) });
        Ok(())
    }

    fn xpby(&mut self, x: V, beta: f64, y: V) -> anyhow::Result<()> {
        // SAFETY: as above.
        self.map_into(y, |s, i| unsafe { blas::xpby(i, s.v(x), beta, s.v(y)) });
        Ok(())
    }

    fn matrix_values(&mut self) -> anyhow::Result<Vec<f64>> {
        Ok(self.val.clone())
    }

    fn set_matrix(&mut self, val: &[f64]) -> anyhow::Result<()> {
        anyhow::ensure!(val.len() == self.val.len(), "set_matrix: wrong length");
        par_copy(&self.pool, val, &mut self.val);
        let (d, n) = (&self.d, self.d.n_cells);
        par_fill(
            &self.pool,
            &mut self.vecs[V::Dinv.index()][..n],
            |c, _: f64| 1.0 / val[d.sell.pos(c, 0)],
        );
        Ok(())
    }

    fn discretisation(&self) -> Option<&Discretisation> {
        Some(&self.d)
    }

    fn amg_slot(&mut self, slot: usize) -> anyhow::Result<()> {
        if slot != self.slot {
            let n = slot.max(self.slot) + 1;
            if self.parked.len() < n {
                self.parked.resize_with(n, || None);
            }
            self.parked[self.slot] = self.amg.take();
            self.amg = self.parked[slot].take();
            self.slot = slot;
        }
        Ok(())
    }

    fn amg_matrix(&mut self) -> anyhow::Result<crate::amg::Csr> {
        let Some(r) = &self.ranks else {
            return Ok(self.pool.install(|| self.d.matrix_csr(&self.val)));
        };
        // the own rows with global columns, gathered on every rank: the
        // matrix of the one-rank run, rows and columns in global order
        let d = &self.d;
        let mut buf: Vec<f64> = Vec::new();
        for c in 0..d.n_cells {
            let lo = d.cell_ptr[c] as usize;
            let hi = d.cell_ptr[c + 1] as usize;
            let len = 1 + d.cell_faces[lo..hi]
                .iter()
                .filter(|&&e| foehncraft_kernels::unpack_face(e).0 < d.n_interior)
                .count();
            buf.push(r.position[c] as f64);
            buf.push(len as f64);
            for j in 0..len {
                let k = d.sell.pos(c, j);
                buf.push(r.position[d.sell.col[k] as usize] as f64);
                buf.push(self.val[k]);
            }
        }
        let n = r.n_global();
        let mut rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); n];
        for part in r.comm.all_gather_vec_f64(&buf) {
            let mut k = 0;
            while k < part.len() {
                let (row, len) = (part[k] as usize, part[k + 1] as usize);
                k += 2;
                rows[row] = (0..len)
                    .map(|j| (part[k + 2 * j] as u32, part[k + 2 * j + 1]))
                    .collect();
                k += 2 * len;
            }
        }
        Ok(crate::amg::Csr::from_rows(n, rows))
    }

    fn amg_load(&mut self, h: &Hierarchy) -> anyhow::Result<()> {
        if let Some(r) = &self.ranks {
            anyhow::ensure!(
                h.levels.first().map_or(h.coarse_n, |l| l.a.n_rows) == r.n_global(),
                "hierarchy size does not match the global mesh"
            );
            let dist = distribute(
                h,
                &r.owner,
                &r.position[..self.d.n_cells],
                r.comm.rank(),
                r.comm.size(),
            );
            self.amg = Some(match h.precision {
                Precision::Mixed => Amg::F32(AmgData::from_dist(&dist)),
                Precision::Double => Amg::F64(AmgData::from_dist(&dist)),
            });
            return Ok(());
        }
        anyhow::ensure!(
            h.levels.first().map_or(h.coarse_n, |l| l.a.n_rows) == self.d.n_cells,
            "hierarchy size does not match the mesh"
        );
        self.amg = Some(match h.precision {
            Precision::Mixed => Amg::F32(self.pool.install(|| AmgData::new(h))),
            Precision::Double => Amg::F64(self.pool.install(|| AmgData::new(h))),
        });
        Ok(())
    }
}

impl LevelOps for CpuBackend {
    fn amg_levels(&self) -> usize {
        match &self.amg {
            Some(Amg::F32(a)) => a.levels.len(),
            Some(Amg::F64(a)) => a.levels.len(),
            None => 0,
        }
    }

    fn amg_steps(&self, l: usize) -> Vec<(f64, f64)> {
        match &self.amg {
            Some(Amg::F32(a)) => a.levels[l].steps.clone(),
            Some(Amg::F64(a)) => a.levels[l].steps.clone(),
            None => Vec::new(),
        }
    }

    fn amg_load_rhs(&mut self, r: V) -> anyhow::Result<()> {
        let rv = std::mem::take(&mut self.vecs[r.index()]);
        let pool = &self.pool;
        let res = (|| -> anyhow::Result<()> {
            with_amg!(self, a => a.load_rhs(pool, &rv));
            Ok(())
        })();
        self.vecs[r.index()] = rv;
        res
    }

    fn amg_store(&mut self, z: V) -> anyhow::Result<()> {
        let mut zv = std::mem::take(&mut self.vecs[z.index()]);
        let pool = &self.pool;
        let res = (|| -> anyhow::Result<()> {
            with_amg!(self, a => a.store(pool, &mut zv));
            Ok(())
        })();
        self.vecs[z.index()] = zv;
        res
    }

    fn amg_smooth_first(&mut self, l: usize, c2: f64) -> anyhow::Result<()> {
        let pool = &self.pool;
        with_amg!(self, a => a.smooth_first(pool, l, c2));
        Ok(())
    }

    fn amg_smooth_step(&mut self, l: usize, c1: f64, c2: f64) -> anyhow::Result<()> {
        let pool = &self.pool;
        let ranks = self.ranks.as_ref();
        with_amg!(self, a => a.smooth_step(pool, ranks, l, c1, c2));
        Ok(())
    }

    fn amg_restrict(&mut self, l: usize) -> anyhow::Result<()> {
        let pool = &self.pool;
        let ranks = self.ranks.as_ref();
        with_amg!(self, a => a.restrict(pool, ranks, l));
        Ok(())
    }

    fn amg_coarse(&mut self) -> anyhow::Result<()> {
        let pool = &self.pool;
        let ranks = self.ranks.as_ref();
        with_amg!(self, a => a.coarse(pool, ranks));
        Ok(())
    }

    fn amg_prolong(&mut self, l: usize) -> anyhow::Result<()> {
        let pool = &self.pool;
        let ranks = self.ranks.as_ref();
        with_amg!(self, a => a.prolong(pool, ranks, l));
        Ok(())
    }
}

/// 1 / diagonal of a matrix in the sliced-ELL slots of `d` (slot 0).
pub fn diagonal_inverse(d: &Discretisation, val: &[f64]) -> Vec<f64> {
    (0..d.n_cells)
        .map(|c| 1.0 / val[d.sell.pos(c, 0)])
        .collect()
}

/// The host as a device of the multigrid refresh (D498 stage B): arrays in
/// host memory, the entries of `foehncraft_kernels::amg_refresh` run in
/// parallel loops on the current thread pool. Every index is written by
/// one body, so the result does not depend on the threads (D31) and is
/// that of a GPU executor running the same entries.
#[derive(Debug, Default)]
pub struct HostDevice {
    f64s: Vec<Box<[f64]>>,
    u32s: Vec<Box<[u32]>>,
}

impl crate::amg::device::MgDevice for HostDevice {
    fn mg_launch<K: foehncraft_kernels::entry::Entry>(
        &mut self,
        n: usize,
        a: &K::Args,
    ) -> anyhow::Result<()> {
        const CHUNK: usize = 512;
        let task = |ch: usize| {
            for i in ch * CHUNK..((ch + 1) * CHUNK).min(n) {
                // SAFETY: i < n; the refresh driver builds the argument
                // block from arrays of this device sized for the launch,
                // with outputs distinct from inputs.
                unsafe { K::run(i, a) }
            }
        };
        if n <= CHUNK {
            (0..n.div_ceil(CHUNK)).for_each(task);
        } else {
            (0..n.div_ceil(CHUNK)).into_par_iter().for_each(task);
        }
        Ok(())
    }

    fn mg_product(
        &mut self,
        n: usize,
        a: &foehncraft_kernels::amg_refresh::ProductArgs,
    ) -> anyhow::Result<()> {
        use foehncraft_kernels::amg_refresh::{NONE, product_row_with};
        const CHUNK: usize = 512;
        // SAFETY: the column array of B is an array of this device.
        let cols = unsafe { a.b.col.get() };
        let n_cols = cols.iter().max().map_or(0, |&c| c as usize + 1);
        (0..n.div_ceil(CHUNK)).into_par_iter().for_each_init(
            || vec![NONE; n_cols],
            |pos, ch| {
                for i in ch * CHUNK..((ch + 1) * CHUNK).min(n) {
                    // SAFETY: i < n; the arguments as for the entry
                    // `Product`; `pos` has an entry for every column of B.
                    unsafe { product_row_with(i, a, pos) }
                }
            },
        );
        Ok(())
    }

    fn mg_zeros(&mut self, n: usize) -> anyhow::Result<foehncraft_kernels::entry::Raw<f64>> {
        let b = vec![0.0; n].into_boxed_slice();
        let r = foehncraft_kernels::entry::Raw::new(b.as_ptr() as u64, n);
        self.f64s.push(b);
        Ok(r)
    }

    fn mg_f64(&mut self, v: &[f64]) -> anyhow::Result<foehncraft_kernels::entry::Raw<f64>> {
        let b = crate::amg::csr::par_clone(v).into_boxed_slice();
        let r = foehncraft_kernels::entry::Raw::new(b.as_ptr() as u64, v.len());
        self.f64s.push(b);
        Ok(r)
    }

    fn mg_u32(&mut self, v: &[u32]) -> anyhow::Result<foehncraft_kernels::entry::Raw<u32>> {
        let b = crate::amg::csr::par_clone(v).into_boxed_slice();
        let r = foehncraft_kernels::entry::Raw::new(b.as_ptr() as u64, v.len());
        self.u32s.push(b);
        Ok(r)
    }

    fn mg_read(&mut self, r: foehncraft_kernels::entry::Raw<f64>) -> anyhow::Result<Vec<f64>> {
        anyhow::ensure!(
            self.owns(r),
            "multigrid refresh: not an array of this device"
        );
        // SAFETY: `r` lies inside an array of this device (checked above),
        // which no launch writes now.
        Ok(crate::amg::csr::par_clone(unsafe { r.get() }))
    }

    fn mg_write(
        &mut self,
        r: foehncraft_kernels::entry::Raw<f64>,
        v: &[f64],
    ) -> anyhow::Result<()> {
        anyhow::ensure!(
            self.owns(r) && v.len() == r.len as usize,
            "multigrid refresh: not an array of this device"
        );
        if !v.is_empty() {
            // SAFETY: `r` lies inside an array of this device (checked
            // above) and holds v.len() entries; nothing else uses it now.
            let to = unsafe { std::slice::from_raw_parts_mut(r.out(), v.len()) };
            to.par_chunks_mut(GRAIN)
                .zip(v.par_chunks(GRAIN))
                .for_each(|(to, from)| to.copy_from_slice(from));
        }
        Ok(())
    }
}

impl HostDevice {
    /// Whether `r` lies inside one of the float64 arrays of this device.
    fn owns(&self, r: foehncraft_kernels::entry::Raw<f64>) -> bool {
        r.len == 0
            || self.f64s.iter().any(|b| {
                let lo = b.as_ptr() as u64;
                let hi = lo + 8 * b.len() as u64;
                r.ptr >= lo && r.ptr + 8 * r.len <= hi
            })
    }
}
