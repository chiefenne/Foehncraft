//! The value refresh of a multigrid hierarchy written once over a device
//! (stage B of the GPU multigrid setup plan, D498).
//!
//! A `Flat` is what a refresh keeps of the last full setup, in the form
//! the kernel entries read: every pattern in compressed rows with `u32`
//! row starts, the strong connections as flags per matrix entry, the index
//! maps of the prolongator and the restriction, the warm-start vectors of
//! the λ_max estimates. A [`DevicePlan`] holds a flat plan and the value
//! arrays of a refresh on an [`MgDevice`]: the host loops of the CPU
//! backend ([`crate::backend::cpu::HostDevice`]) or a GPU executor, which
//! keeps it from one refresh to the next. `refresh` runs the entries of
//! `foehncraft_kernels::amg_refresh` level by level; only scalars come back
//! (block sums of the checks and of the power iterations) and the coarsest
//! matrix, whose inverse is computed on the host. Host and GPU run the same
//! bodies and combine the block sums on the host in the same fixed tree,
//! so they give the same hierarchy bit for bit (D31).

use super::csr::{Csr, SellMatrix, par_clone};
use super::reduction::{self, RdLevel, ReductionSettings};
use super::setup::{self, Hierarchy, Level, STRUCTURE_DRIFT, SaLevel};
use super::{AmgSettings, Precision};
use anyhow::{Context, Result, ensure};
use foehncraft_core::repro::{BLOCK, combine_block_sums};
use foehncraft_kernels::amg_refresh as k;
use foehncraft_kernels::entry::{Entry, Raw};
use rayon::prelude::*;
use std::time::Instant;

/// Where the entries of a refresh run: storage and launches.
pub trait MgDevice {
    /// Runs the body of `K` for the indices `0..n` (n > 0).
    fn mg_launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<()>;
    /// A new array of `n` zeros.
    fn mg_zeros(&mut self, n: usize) -> Result<Raw<f64>>;
    /// A new array with the values `v`.
    fn mg_f64(&mut self, v: &[f64]) -> Result<Raw<f64>>;
    /// A new index array with the values `v`.
    fn mg_u32(&mut self, v: &[u32]) -> Result<Raw<u32>>;
    /// The values of an array.
    fn mg_read(&mut self, r: Raw<f64>) -> Result<Vec<f64>>;
    /// Writes the values of an array.
    fn mg_write(&mut self, r: Raw<f64>, v: &[f64]) -> Result<()>;
    /// The product entry [`k::Product`] for the rows `0..n`; a host may
    /// find the columns by a position map instead of a search
    /// ([`k::product_row_with`], the same bits).
    fn mg_product(&mut self, n: usize, a: &k::ProductArgs) -> Result<()> {
        self.mg_launch::<k::Product>(n, a)
    }
}

/// A pattern in compressed rows with `u32` row starts.
#[derive(Debug, Clone, Default)]
pub(crate) struct Pat {
    n_cols: usize,
    ptr: Vec<u32>,
    col: Vec<u32>,
}

impl Pat {
    fn of(a: &Csr) -> Result<Pat> {
        ensure!(
            a.nnz() < u32::MAX as usize,
            "multigrid refresh: {} entries in one level are too many",
            a.nnz()
        );
        Ok(Pat {
            n_cols: a.n_cols,
            ptr: a.row_ptr.par_iter().map(|&p| p as u32).collect(),
            col: par_clone(&a.col),
        })
    }

    /// [`Pat::of`] taking the columns of `a`.
    fn own(a: Csr) -> Result<Pat> {
        ensure!(
            a.nnz() < u32::MAX as usize,
            "multigrid refresh: {} entries in one level are too many",
            a.nnz()
        );
        Ok(Pat {
            n_cols: a.n_cols,
            ptr: a.row_ptr.par_iter().map(|&p| p as u32).collect(),
            col: a.col,
        })
    }

    fn rows(&self) -> usize {
        self.ptr.len() - 1
    }

    fn nnz(&self) -> usize {
        self.col.len()
    }

    fn range(&self, i: usize) -> std::ops::Range<usize> {
        self.ptr[i] as usize..self.ptr[i + 1] as usize
    }

    /// The matrix of this pattern with the values `val`.
    fn csr(&self, val: Vec<f64>) -> Csr {
        Csr {
            n_rows: self.rows(),
            n_cols: self.n_cols,
            row_ptr: self
                .ptr
                .par_iter()
                .with_min_len(4096)
                .map(|&p| p as usize)
                .collect(),
            col: par_clone(&self.col),
            val,
        }
    }

    /// The diagonal entry of every row (`NONE`: none).
    fn diagonal(&self) -> Vec<u32> {
        (0..self.rows())
            .into_par_iter()
            .map(|i| {
                self.range(i)
                    .find(|&q| self.col[q] as usize == i)
                    .map_or(k::NONE, |q| q as u32)
            })
            .collect()
    }

    /// Flags per entry: 1 where the column is in row `r(i)` of `sub`
    /// (columns ascending, a subset of the row).
    fn flags<'a>(&self, sub: impl Fn(usize) -> &'a [u32] + Sync) -> Vec<u32> {
        self.per_entry(|i, q, t: &mut usize| {
            let s = sub(i);
            while *t < s.len() && s[*t] < self.col[q] {
                *t += 1;
            }
            u32::from(*t < s.len() && s[*t] == self.col[q])
        })
    }

    /// One value per entry, rows in parallel: `f(row, entry, state)` with
    /// a state that starts at its default in each row.
    fn per_entry<S: Default>(&self, f: impl Fn(usize, usize, &mut S) -> u32 + Sync) -> Vec<u32> {
        (0..self.rows())
            .into_par_iter()
            .flat_map_iter(|i| {
                let mut st = S::default();
                let f = &f;
                self.range(i).map(move |q| f(i, q, &mut st))
            })
            .collect()
    }

    /// The sliced-ELL slot map of this pattern (for each slot of
    /// `SellMatrix::from_csr` the entry it holds, `NONE` for padding).
    pub(crate) fn sell_map(&self) -> Vec<u32> {
        let idx = self.csr((1..=self.nnz()).into_par_iter().map(|q| q as f64).collect());
        SellMatrix::<f64>::from_csr(&idx)
            .val
            .par_iter()
            .map(|&v| if v == 0.0 { k::NONE } else { v as u32 - 1 })
            .collect()
    }
}

/// What a refresh of smoothed aggregation keeps beyond the common part.
#[derive(Debug, Clone)]
struct SaFlat {
    pt: Pat,
    pt_val: Vec<f64>,
    smooth: Option<Smooth>,
    x_a: Vec<f64>,
}

/// The prolongator smoothing of a level.
#[derive(Debug, Clone)]
struct Smooth {
    /// Pattern of the filtered matrix, the entry each matrix entry goes
    /// to (`NONE`: lumped or diagonal), its diagonal entries.
    af: Pat,
    af_map: Vec<u32>,
    af_dpos: Vec<u32>,
    /// Pattern of A_F P_tent.
    apt: Pat,
    /// For each entry of P: the entry of A_F P_tent and of P_tent.
    p_ap: Vec<u32>,
    p_pt: Vec<u32>,
    x_f: Vec<f64>,
}

/// What a refresh of the reduction multigrid keeps beyond the common part.
#[derive(Debug, Clone)]
struct RdFlat {
    coarse: Vec<u32>,
    inc: Vec<u32>,
    n_inc: usize,
    c_points: Vec<u32>,
    kept: Pat,
    keep: Vec<u32>,
}

/// One level of a flat plan.
#[derive(Debug, Clone)]
struct FlatLevel {
    a: Pat,
    dpos: Vec<u32>,
    strong: Vec<u32>,
    n_strong: usize,
    theta: f64,
    p: Pat,
    r: Pat,
    r_map: Vec<u32>,
    ap: Pat,
    rap: Pat,
    sa: Option<SaFlat>,
    rd: Option<RdFlat>,
}

impl FlatLevel {
    /// A level of smoothed aggregation from what the full setup kept, the
    /// patterns of its operator `a` and prolongator `p`, and its strength
    /// threshold.
    fn aggregation(mut pl: SaLevel, a: &Csr, p: &Csr, theta: f64) -> Result<FlatLevel> {
        let a = Pat::of(a)?;
        let strong = a.flags(|i| &pl.strong.col[pl.strong.row_ptr[i]..pl.strong.row_ptr[i + 1]]);
        let p = Pat::of(p)?;
        let smooth = match pl.apt.take() {
            None => None,
            Some(apt) => {
                let apt = Pat::own(apt)?;
                let af = Pat::own(Csr::build_rows(
                    a.rows(),
                    a.n_cols,
                    || (),
                    |_, i, row, _| {
                        for q in a.range(i) {
                            let j = a.col[q];
                            if j as usize == i || strong[q] != 0 {
                                row.push(j);
                            }
                        }
                    },
                ))?;
                // the entries of the filtered matrix in matrix order
                let af_map = a.per_entry(|i, q, t: &mut Option<usize>| {
                    let at = t.get_or_insert(af.ptr[i] as usize);
                    if a.col[q] as usize == i {
                        *at += 1;
                        k::NONE
                    } else if strong[q] != 0 {
                        *at += 1;
                        (*at - 1) as u32
                    } else {
                        k::NONE
                    }
                });
                let af_dpos: Vec<u32> = (0..a.rows())
                    .into_par_iter()
                    .map(|i| {
                        let r = af.range(i);
                        af.col[r.clone()]
                            .binary_search(&(i as u32))
                            .map_or(k::NONE, |t| (r.start + t) as u32)
                    })
                    .collect();
                ensure!(
                    af_dpos.iter().all(|&d| d != k::NONE),
                    "multigrid refresh: a level matrix without a diagonal entry"
                );
                let pt = &pl.pt;
                let find = |r: std::ops::Range<usize>, cols: &[u32], c: u32| {
                    cols[r.clone()]
                        .binary_search(&c)
                        .map_or(k::NONE, |t| (r.start + t) as u32)
                };
                let p_ap = p.per_entry(|i, q, _: &mut ()| find(apt.range(i), &apt.col, p.col[q]));
                let p_pt = p.per_entry(|i, q, _: &mut ()| {
                    find(pt.row_ptr[i]..pt.row_ptr[i + 1], &pt.col, p.col[q])
                });
                Some(Smooth {
                    af,
                    af_map,
                    af_dpos,
                    apt,
                    p_ap,
                    p_pt,
                    x_f: pl.x_f,
                })
            }
        };
        let rap = Pat::own(pl.rap)?;
        let pt_val = std::mem::take(&mut pl.pt.val);
        Ok(FlatLevel {
            dpos: a.diagonal(),
            n_strong: pl.strong.nnz(),
            strong,
            theta,
            p,
            r: Pat::own(pl.r)?,
            r_map: pl.r_map,
            ap: Pat::own(pl.ap)?,
            rap,
            sa: Some(SaFlat {
                pt: Pat::own(pl.pt)?,
                pt_val,
                smooth,
                x_a: pl.x_a,
            }),
            rd: None,
            a,
        })
    }

    /// A level of the reduction multigrid from what the full setup kept and
    /// the patterns of its operator `a`, interpolation `p` and restriction
    /// `r`.
    fn reduction(mut pl: RdLevel, a: &Csr, p: &Csr, r: &Csr, theta: f64) -> Result<FlatLevel> {
        let a = Pat::of(a)?;
        let strong = a.flags(|i| pl.strong.row(i));
        let c_points: Vec<u32> = (0..a.rows())
            .filter(|&i| pl.coarse[i])
            .map(|i| i as u32)
            .collect();
        // the rank of each C point among the C points
        let mut rank = vec![k::NONE; a.rows()];
        for (r, &c) in c_points.iter().enumerate() {
            rank[c as usize] = r as u32;
        }
        let inc = a.per_entry(|i, q, t: &mut usize| {
            if rank[i] == k::NONE {
                return 0;
            }
            let sel = pl.inc.row(rank[i] as usize);
            while *t < sel.len() && sel[*t] < a.col[q] {
                *t += 1;
            }
            u32::from(*t < sel.len() && sel[*t] == a.col[q])
        });
        let kept_pat = Pat::own(std::mem::take(&mut pl.kept))?;
        Ok(FlatLevel {
            dpos: a.diagonal(),
            n_strong: pl.strong.idx.len(),
            strong,
            theta,
            p: Pat::of(p)?,
            r: Pat::of(r)?,
            r_map: Vec::new(),
            ap: Pat::own(pl.ap)?,
            rap: Pat::own(pl.rap)?,
            sa: None,
            rd: Some(RdFlat {
                coarse: pl.coarse.iter().map(|&c| c as u32).collect(),
                n_inc: pl.inc.idx.len(),
                inc,
                c_points,
                kept: kept_pat,
                keep: pl.keep,
            }),
            a,
        })
    }

    /// The pattern of the next operator: R A P, or its kept entries.
    fn next_pat(&self) -> &Pat {
        match &self.rd {
            Some(d) => &d.kept,
            None => &self.rap,
        }
    }
}

/// What a refresh keeps of the last full setup of a slot.
#[derive(Debug, Clone)]
pub(crate) struct Flat {
    fine: Pat,
    levels: Vec<FlatLevel>,
    coarse: Pat,
}

impl Flat {
    /// The plan of a smoothed-aggregation setup: its kept levels and the
    /// hierarchy it built.
    pub(crate) fn aggregation(
        fine: &Csr,
        kept: Vec<SaLevel>,
        h: &Hierarchy,
        s: &AmgSettings,
    ) -> Result<Flat> {
        let mut flat = Flat::empty(fine)?;
        let mut theta = s.strength;
        for (pl, lv) in kept.into_iter().zip(&h.levels) {
            flat.push(FlatLevel::aggregation(pl, &lv.a, &lv.p, theta)?);
            theta *= 0.5;
        }
        Ok(flat)
    }

    /// The plan of a reduction setup: its kept levels and the hierarchy it
    /// built.
    pub(crate) fn reduction(
        fine: &Csr,
        kept: Vec<RdLevel>,
        h: &Hierarchy,
        s: &ReductionSettings,
    ) -> Result<Flat> {
        let mut flat = Flat::empty(fine)?;
        for (pl, lv) in kept.into_iter().zip(&h.levels) {
            flat.push(FlatLevel::reduction(pl, &lv.a, &lv.p, &lv.r, s.strength)?);
        }
        Ok(flat)
    }

    /// A plan without levels for the fine matrix `fine`.
    fn empty(fine: &Csr) -> Result<Flat> {
        let p = Pat::of(fine)?;
        Ok(Flat {
            fine: p.clone(),
            levels: Vec::new(),
            coarse: p,
        })
    }

    /// Adds a level below the others; its next operator is the coarsest.
    fn push(&mut self, l: FlatLevel) {
        self.coarse = l.next_pat().clone();
        self.levels.push(l);
    }

    /// Drops the levels from `l` on.
    fn truncate(&mut self, l: usize) {
        self.levels.truncate(l);
        self.coarse = match self.levels.last() {
            Some(last) => last.next_pat().clone(),
            None => self.fine.clone(),
        };
    }

    /// The sliced-ELL slot maps of the matrices A, P and R of every level
    /// (how a backend stores the refreshed values in its hierarchy).
    pub(crate) fn sell_maps(&self) -> Vec<[Vec<u32>; 3]> {
        self.levels
            .iter()
            .map(|l| [l.a.sell_map(), l.p.sell_map(), l.r.sell_map()])
            .collect()
    }

    /// [`Flat::sell_maps`] of the levels from `l` on.
    pub(crate) fn sell_maps_from(&self, l: usize) -> Vec<[Vec<u32>; 3]> {
        self.levels
            .iter()
            .skip(l)
            .map(|l| [l.a.sell_map(), l.p.sell_map(), l.r.sell_map()])
            .collect()
    }

    /// Whether `fine` is the pattern of the fine matrix of the plan.
    pub(crate) fn fits(&self, ptr: &[u32], col: &[u32]) -> bool {
        self.fine.ptr == ptr && self.fine.col == col
    }

    /// Bytes of the index arrays.
    pub(crate) fn bytes(&self) -> usize {
        let pat = |p: &Pat| 4 * (p.ptr.len() + p.col.len());
        let mut b = pat(&self.fine) + pat(&self.coarse);
        for l in &self.levels {
            b += pat(&l.a) + pat(&l.p) + pat(&l.r) + pat(&l.ap) + pat(&l.rap);
            b += 4 * (l.dpos.len() + l.strong.len() + l.r_map.len());
        }
        b
    }
}

/// The slots of the assembled matrix (sliced ELL of the discretisation)
/// that make up each entry of the fine CSR matrix, in the order
/// `Csr::from_rows` sums them; for the symmetric part also those of the
/// mirrored entry. With the pattern of the fine matrix.
#[derive(Debug, Clone)]
pub struct FineSlots {
    ptr: Vec<u32>,
    col: Vec<u32>,
    sptr: Vec<u32>,
    slots: Vec<u32>,
    sptr2: Vec<u32>,
    slots2: Vec<u32>,
}

impl FineSlots {
    /// The slots of the matrix of `d` (`symmetric`: of ½(A + Aᵀ)).
    pub fn new(d: &crate::disc::Discretisation, symmetric: bool) -> Result<FineSlots> {
        // the CSR matrix of the slot numbers, entries listing their slots
        let n = d.n_cells;
        let mut rows: Vec<Vec<(u32, u32)>> = Vec::with_capacity(n);
        for c in 0..n {
            let lo = d.cell_ptr[c] as usize;
            let hi = d.cell_ptr[c + 1] as usize;
            let len = 1 + d.cell_faces[lo..hi]
                .iter()
                .filter(|&&e| foehncraft_kernels::unpack_face(e).0 < d.n_interior)
                .count();
            let mut r: Vec<(u32, u32)> = (0..len)
                .map(|j| {
                    let q = d.sell.pos(c, j);
                    (d.sell.col[q], q as u32)
                })
                .collect();
            // stable: equal columns keep their order (as `from_rows`)
            r.sort_by_key(|e| e.0);
            rows.push(r);
        }
        let mut ptr = vec![0u32];
        let mut col = Vec::new();
        let mut sptr = vec![0u32];
        let mut slots = Vec::new();
        let mut entry_rows: Vec<Vec<(u32, Vec<u32>)>> = Vec::with_capacity(n);
        for r in &rows {
            let mut e: Vec<(u32, Vec<u32>)> = Vec::new();
            for &(c, q) in r {
                match e.last_mut() {
                    Some(last) if last.0 == c => last.1.push(q),
                    _ => e.push((c, vec![q])),
                }
            }
            entry_rows.push(e);
        }
        if !symmetric {
            for e in &entry_rows {
                for (c, s) in e {
                    col.push(*c);
                    slots.extend(s);
                    sptr.push(slots.len() as u32);
                }
                ptr.push(col.len() as u32);
            }
            return Ok(FineSlots {
                ptr,
                col,
                sptr,
                slots,
                sptr2: Vec::new(),
                slots2: Vec::new(),
            });
        }
        // the transpose: for row i the entries (j, slots of a_ji)
        let mut t: Vec<Vec<(u32, Vec<u32>)>> = vec![Vec::new(); n];
        for (i, e) in entry_rows.iter().enumerate() {
            for (c, s) in e {
                t[*c as usize].push((i as u32, s.clone()));
            }
        }
        let mut sptr2 = vec![0u32];
        let mut slots2 = Vec::new();
        for (a, b) in entry_rows.iter().zip(&t) {
            let (mut x, mut y) = (0, 0);
            while x < a.len() || y < b.len() {
                let ca = a.get(x).map(|e| e.0);
                let cb = b.get(y).map(|e| e.0);
                let (c, sa, sb): (u32, &[u32], &[u32]) = match (ca, cb) {
                    (Some(p), Some(q)) if p == q => {
                        x += 1;
                        y += 1;
                        (p, &a[x - 1].1, &b[y - 1].1)
                    }
                    (Some(p), Some(q)) if p < q => {
                        x += 1;
                        (p, &a[x - 1].1, &[])
                    }
                    (Some(p), None) => {
                        x += 1;
                        (p, &a[x - 1].1, &[])
                    }
                    (_, Some(q)) => {
                        y += 1;
                        (q, &[], &b[y - 1].1)
                    }
                    (None, None) => break,
                };
                col.push(c);
                slots.extend(sa);
                sptr.push(slots.len() as u32);
                slots2.extend(sb);
                sptr2.push(slots2.len() as u32);
            }
            ptr.push(col.len() as u32);
        }
        Ok(FineSlots {
            ptr,
            col,
            sptr,
            slots,
            sptr2,
            slots2,
        })
    }

    /// Row starts of the fine pattern.
    pub fn ptr(&self) -> &[u32] {
        &self.ptr
    }

    /// Columns of the fine pattern.
    pub fn col(&self) -> &[u32] {
        &self.col
    }
}

/// A pattern on a device.
#[derive(Debug, Clone, Copy)]
struct DevPat {
    rows: usize,
    nnz: usize,
    pat: k::Pattern,
}

impl DevPat {
    fn new<D: MgDevice>(dev: &mut D, p: &Pat) -> Result<DevPat> {
        Ok(DevPat {
            rows: p.rows(),
            nnz: p.nnz(),
            pat: k::Pattern {
                ptr: dev.mg_u32(&p.ptr)?,
                col: dev.mg_u32(&p.col)?,
            },
        })
    }
}

/// The work vectors of the λ_max estimates of a level.
#[derive(Debug, Clone, Copy)]
struct Work {
    x: Raw<f64>,
    ax: Raw<f64>,
    y: Raw<f64>,
}

#[derive(Debug, Clone, Copy)]
struct DevSmooth {
    af: DevPat,
    af_val: Raw<f64>,
    af_map: Raw<u32>,
    af_dpos: Raw<u32>,
    d_f: Raw<f64>,
    apt: DevPat,
    apt_val: Raw<f64>,
    p_ap: Raw<u32>,
    p_pt: Raw<u32>,
    x_f: Raw<f64>,
}

#[derive(Debug, Clone, Copy)]
struct DevSa {
    pt: DevPat,
    pt_val: Raw<f64>,
    smooth: Option<DevSmooth>,
    x_a: Raw<f64>,
}

#[derive(Debug, Clone, Copy)]
struct DevRd {
    coarse: Raw<u32>,
    coarse_f: Raw<f64>,
    inc: Raw<u32>,
    n_inc: usize,
    c_points: Raw<u32>,
    keep: Raw<u32>,
    kept_nnz: usize,
}

#[derive(Debug, Clone, Copy)]
struct DevLevel {
    a: DevPat,
    a_val: Raw<f64>,
    dpos: Raw<u32>,
    d: Raw<f64>,
    strong: Raw<u32>,
    n_strong: usize,
    theta: f64,
    bad: Raw<f64>,
    drift: Raw<f64>,
    drift_r: Raw<f64>,
    p: DevPat,
    p_val: Raw<f64>,
    r: DevPat,
    r_val: Raw<f64>,
    r_map: Raw<u32>,
    ap: DevPat,
    ap_val: Raw<f64>,
    rap: DevPat,
    rap_val: Raw<f64>,
    /// The operator of the next level (the coarsest matrix after the last
    /// level): `rap_val`, or its kept entries in the reduction multigrid.
    next: Raw<f64>,
    dinv: Raw<f64>,
    work: Work,
    sa: Option<DevSa>,
    rd: Option<DevRd>,
}

/// The slot lists of the fine matrix on a device: `ptr` and `slots` of the
/// matrix and of its mirror (the symmetric part).
type SlotRaws = (Raw<u32>, Raw<u32>, Raw<u32>, Raw<u32>);

/// The arrays of a refresh on a device: the flat plan and the values.
#[derive(Debug, Clone)]
pub struct DevicePlan {
    levels: Vec<DevLevel>,
    /// Values of the fine matrix (the operator of level 0).
    fine: Raw<f64>,
    fine_nnz: usize,
    /// Values of the coarsest matrix.
    coarse: Raw<f64>,
    coarse_pat: Pat,
    blocks: Raw<f64>,
    /// The slots of the fine matrix in the assembly (GPU executors).
    slots: Option<SlotRaws>,
    /// The fine matrix of the full setup (GPU executors: whether a new
    /// matrix is that one).
    reference: Option<Raw<f64>>,
}

impl DevicePlan {
    /// Uploads `flat` and allocates the values of a refresh; with `slots`
    /// also the slot lists of the fine matrix and the fine matrix of the
    /// full setup `reference`, for a refresh from the assembled matrix.
    pub(crate) fn new<D: MgDevice>(
        dev: &mut D,
        flat: &Flat,
        slots: Option<(&FineSlots, &[f64])>,
    ) -> Result<DevicePlan> {
        let mut most = flat.coarse.rows();
        for l in &flat.levels {
            most = most.max(l.a.rows()).max(l.a.nnz());
        }
        let mut dp = DevicePlan::start(dev, flat, slots, most)?;
        for l in &flat.levels {
            dp.push_level(dev, l)?;
        }
        dp.coarse_pat = flat.coarse.clone();
        Ok(dp)
    }

    /// A plan without levels for the fine matrix of `flat` (its coarsest
    /// matrix is the fine one until levels are pushed), with block arrays
    /// for launches of up to `most` entries; `slots` as for
    /// [`DevicePlan::new`].
    fn start<D: MgDevice>(
        dev: &mut D,
        flat: &Flat,
        slots: Option<(&FineSlots, &[f64])>,
        most: usize,
    ) -> Result<DevicePlan> {
        let fine_nnz = flat.fine.nnz();
        let fine = dev.mg_zeros(fine_nnz)?;
        let most = most.max(flat.fine.rows()).max(fine_nnz);
        let (slots, reference) = match slots {
            None => (None, None),
            Some((s, reference)) => {
                ensure!(
                    flat.fits(&s.ptr, &s.col) && reference.len() == fine_nnz,
                    "multigrid refresh: the plan does not fit the matrix of the device"
                );
                (
                    Some((
                        dev.mg_u32(&s.sptr)?,
                        dev.mg_u32(&s.slots)?,
                        dev.mg_u32(&s.sptr2)?,
                        dev.mg_u32(&s.slots2)?,
                    )),
                    Some(dev.mg_f64(reference)?),
                )
            }
        };
        Ok(DevicePlan {
            levels: Vec::new(),
            fine,
            fine_nnz,
            coarse: fine,
            coarse_pat: flat.fine.clone(),
            blocks: dev.mg_zeros(most.div_ceil(BLOCK).max(1))?,
            slots,
            reference,
        })
    }

    /// Uploads level `l` below the levels already there; its operator is
    /// the coarsest matrix so far, and its next operator becomes it.
    fn push_level<D: MgDevice>(&mut self, dev: &mut D, l: &FlatLevel) -> Result<()> {
        let a_val = self.coarse;
        let n = l.a.rows();
        let a = DevPat::new(dev, &l.a)?;
        let p = DevPat::new(dev, &l.p)?;
        let r = DevPat::new(dev, &l.r)?;
        let ap = DevPat::new(dev, &l.ap)?;
        let rap = DevPat::new(dev, &l.rap)?;
        let rap_val = dev.mg_zeros(rap.nnz)?;
        let sa = match &l.sa {
            None => None,
            Some(s) => {
                let pt = DevPat::new(dev, &s.pt)?;
                let pt_val = dev.mg_f64(&s.pt_val)?;
                let smooth = match &s.smooth {
                    None => None,
                    Some(m) => {
                        let af = DevPat::new(dev, &m.af)?;
                        let apt = DevPat::new(dev, &m.apt)?;
                        Some(DevSmooth {
                            af_val: dev.mg_zeros(af.nnz)?,
                            af_map: dev.mg_u32(&m.af_map)?,
                            af_dpos: dev.mg_u32(&m.af_dpos)?,
                            d_f: dev.mg_zeros(n)?,
                            apt_val: dev.mg_zeros(apt.nnz)?,
                            p_ap: dev.mg_u32(&m.p_ap)?,
                            p_pt: dev.mg_u32(&m.p_pt)?,
                            x_f: dev.mg_f64(&m.x_f)?,
                            af,
                            apt,
                        })
                    }
                };
                Some(DevSa {
                    pt,
                    pt_val,
                    smooth,
                    x_a: dev.mg_f64(&s.x_a)?,
                })
            }
        };
        let rd = match &l.rd {
            None => None,
            Some(d) => Some(DevRd {
                coarse: dev.mg_u32(&d.coarse)?,
                coarse_f: dev.mg_f64(&d.coarse.iter().map(|&c| c as f64).collect::<Vec<_>>())?,
                inc: dev.mg_u32(&d.inc)?,
                n_inc: d.n_inc,
                c_points: dev.mg_u32(&d.c_points)?,
                keep: dev.mg_u32(&d.keep)?,
                kept_nnz: d.kept.nnz(),
            }),
        };
        // plain aggregation: P is the tentative prolongator
        let p_val = match &sa {
            Some(s) if s.smooth.is_none() => s.pt_val,
            _ => dev.mg_zeros(p.nnz)?,
        };
        let next = match &rd {
            Some(d) => dev.mg_zeros(d.kept_nnz)?,
            None => rap_val,
        };
        self.levels.push(DevLevel {
            a,
            a_val,
            dpos: dev.mg_u32(&l.dpos)?,
            d: dev.mg_zeros(n)?,
            strong: dev.mg_u32(&l.strong)?,
            n_strong: l.n_strong,
            theta: l.theta,
            bad: dev.mg_zeros(n)?,
            drift: dev.mg_zeros(n)?,
            drift_r: dev.mg_zeros(n)?,
            p_val,
            r_val: dev.mg_zeros(r.nnz)?,
            r_map: dev.mg_u32(&l.r_map)?,
            ap_val: dev.mg_zeros(ap.nnz)?,
            rap_val,
            next,
            dinv: dev.mg_zeros(n)?,
            work: Work {
                x: dev.mg_zeros(n)?,
                ax: dev.mg_zeros(n)?,
                y: dev.mg_zeros(n)?,
            },
            p,
            r,
            ap,
            rap,
            sa,
            rd,
        });
        self.coarse = next;
        self.coarse_pat = match &l.rd {
            Some(d) => d.kept.clone(),
            None => l.rap.clone(),
        };
        Ok(())
    }

    /// The entries of R A P that the reduction level `li` keeps (decided
    /// from its values, [`full_setup`]): its next operator, gathered now.
    fn set_kept<D: MgDevice>(
        &mut self,
        dev: &mut D,
        li: usize,
        keep: &[u32],
        kept: &Pat,
    ) -> Result<()> {
        let mut l = self.levels[li];
        let mut rd =
            l.rd.context("multigrid: the level is not one of the reduction multigrid")?;
        rd.keep = dev.mg_u32(keep)?;
        rd.kept_nnz = keep.len();
        l.next = dev.mg_zeros(keep.len())?;
        l.rd = Some(rd);
        self.levels[li] = l;
        gather_kept(dev, &l, &rd)?;
        self.coarse = l.next;
        self.coarse_pat = kept.clone();
        Ok(())
    }

    /// Drops the levels from `l` on (their arrays stay with the device):
    /// the operator of level `l` becomes the coarsest matrix.
    fn truncate(&mut self, l: usize, flat: &Flat) {
        if l < self.levels.len() {
            self.coarse = self.levels[l].a_val;
            self.levels.truncate(l);
        }
        self.coarse_pat = match l {
            0 => flat.fine.clone(),
            _ => flat.levels[l - 1].next_pat().clone(),
        };
    }

    /// Levels of the hierarchy (the coarsest excluded).
    pub fn levels(&self) -> usize {
        self.levels.len()
    }

    /// The values of the fine matrix.
    pub(crate) fn fine(&self) -> Raw<f64> {
        self.fine
    }
}

/// A refreshed hierarchy on a device: the float64 values of the matrices
/// of every level (in the arrays of the [`DevicePlan`]), the scalars of the
/// levels and the inverse of the coarsest level.
#[derive(Debug, Clone)]
pub struct DeviceRefresh {
    /// Per level: A, P and R (values on the patterns of the plan) and the
    /// inverse diagonal.
    pub levels: Vec<DeviceLevel>,
    /// The dense inverse of the coarsest level, row-major.
    pub coarse_inv: Vec<f64>,
    /// Size of the coarsest level.
    pub coarse_n: usize,
    /// The coarsest matrix.
    pub(crate) coarse: Csr,
}

/// One refreshed level on a device.
#[derive(Debug, Clone)]
pub struct DeviceLevel {
    /// Values of A_l.
    pub a: Raw<f64>,
    /// Values of P_l.
    pub p: Raw<f64>,
    /// Values of R_l.
    pub r: Raw<f64>,
    /// 1 / diag(A_l) (zero on the C points of a reduction level).
    pub dinv: Raw<f64>,
    /// λ_max(D⁻¹A_l) (1 for the reduction multigrid).
    pub lambda_max: f64,
    /// Smoother steps.
    pub steps: Vec<(f64, f64)>,
}

/// The sum over a launch of a block entry, combined in the fixed tree.
fn total<D: MgDevice>(dev: &mut D, blocks: Raw<f64>, n: usize, a: &k::SumArgs) -> Result<f64> {
    if n == 0 {
        return Ok(0.0);
    }
    let nb = n.div_ceil(BLOCK);
    let out = Raw::new(blocks.ptr, nb);
    dev.mg_launch::<k::BlockSum>(nb, &k::SumArgs { out, ..*a })?;
    Ok(combine_block_sums(&dev.mg_read(out)?))
}

/// The largest entry of `x` (0 for none or NaN only).
fn largest<D: MgDevice>(dev: &mut D, blocks: Raw<f64>, x: Raw<f64>) -> Result<f64> {
    let n = x.len as usize;
    let nb = n.div_ceil(BLOCK);
    let out = Raw::new(blocks.ptr, nb);
    dev.mg_launch::<k::BlockMax>(
        nb,
        &k::SumArgs {
            x,
            y: Raw::EMPTY,
            z: Raw::EMPTY,
            out,
        },
    )?;
    Ok(dev.mg_read(out)?.into_iter().fold(0.0f64, f64::max))
}

fn sum_args(x: Raw<f64>, y: Raw<f64>, z: Raw<f64>) -> k::SumArgs {
    k::SumArgs {
        x,
        y,
        z,
        out: Raw::EMPTY,
    }
}

/// An array of `n` entries at `r`.
fn sized(r: Raw<f64>, n: usize) -> Raw<f64> {
    Raw::new(r.ptr, n)
}

/// λ_max(D⁻¹A) by `iters` power iterations from `x0` (the full setup's
/// vector), the Rayleigh quotient (x, A x) / (x, D x), capped by the
/// Gershgorin bound; the dot products in the fixed block sums.
#[allow(clippy::too_many_arguments)]
fn lambda<D: MgDevice>(
    dev: &mut D,
    blocks: Raw<f64>,
    a: &DevPat,
    val: Raw<f64>,
    d: Raw<f64>,
    iters: usize,
    x0: Raw<f64>,
    w: Work,
) -> Result<f64> {
    let n = a.rows;
    let row = |x: Raw<f64>, out: Raw<f64>| k::RowArgs {
        a: a.pat,
        val,
        dpos: Raw::EMPTY,
        x,
        y: Raw::EMPTY,
        out,
    };
    dev.mg_launch::<k::Gershgorin>(n, &row(d, w.y))?;
    let gersh = largest(dev, blocks, w.y)?;
    let vec = |x: Raw<f64>, y: Raw<f64>, s: f64, out: Raw<f64>| k::VecArgs { x, y, s, out };
    // x = x0 (a copy: x0 / 1 is x0 bit for bit)
    dev.mg_launch::<k::Divide>(n, &vec(x0, Raw::EMPTY, 1.0, w.x))?;
    let mut lam = 0.0;
    for _ in 0..iters {
        dev.mg_launch::<k::Spmv>(n, &row(w.x, w.ax))?;
        let xax = total(dev, blocks, n, &sum_args(w.x, w.ax, Raw::EMPTY))?;
        let xdx = total(dev, blocks, n, &sum_args(w.x, w.x, d))?;
        lam = xax / xdx;
        dev.mg_launch::<k::Quotient>(n, &vec(w.ax, d, 0.0, w.y))?;
        let nrm = total(dev, blocks, n, &sum_args(w.y, w.y, Raw::EMPTY))?.sqrt();
        if nrm == 0.0 {
            break;
        }
        dev.mg_launch::<k::Divide>(n, &vec(w.y, Raw::EMPTY, nrm, w.x))?;
    }
    let lam = if lam > 0.0 && lam.is_finite() {
        lam.min(gersh)
    } else {
        gersh
    };
    Ok(lam.max(f64::MIN_POSITIVE))
}

/// The settings of a refresh.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Settings<'a> {
    Aggregation(&'a AmgSettings),
    Reduction(&'a ReductionSettings),
}

/// The fine matrix on the device from the assembled matrix `src` (its
/// sliced-ELL slots); false when the plan has no slot lists.
pub(crate) fn load_fine<D: MgDevice>(dev: &mut D, dp: &DevicePlan, src: Raw<f64>) -> Result<bool> {
    let Some((sptr, slots, sptr2, slots2)) = dp.slots else {
        return Ok(false);
    };
    if dp.fine_nnz > 0 {
        dev.mg_launch::<k::FineGather>(
            dp.fine_nnz,
            &k::FineArgs {
                src,
                ptr: sptr,
                slots,
                ptr2: sptr2,
                slots2,
                out: sized(dp.fine, dp.fine_nnz),
            },
        )?;
    }
    Ok(true)
}

/// Whether the fine matrix on the device is bitwise that of the full
/// setup (then a full setup is due, not a refresh); `None` without the
/// reference.
pub(crate) fn same_as_full<D: MgDevice>(dev: &mut D, dp: &DevicePlan) -> Result<Option<bool>> {
    let Some(reference) = dp.reference else {
        return Ok(None);
    };
    let n = dp.fine_nnz;
    if n == 0 {
        return Ok(Some(true));
    }
    let nb = n.div_ceil(BLOCK);
    let out = Raw::new(dp.blocks.ptr, nb);
    dev.mg_launch::<k::BlockDiffer>(
        nb,
        &k::DifferArgs {
            x: sized(dp.fine, n),
            y: reference,
            out,
        },
    )?;
    Ok(Some(dev.mg_read(out)?.iter().all(|&c| c == 0.0)))
}

/// How a level is computed: a refresh of a kept structure, or the values
/// of a structure just made (stage C of D498).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mode {
    /// A refresh: the structure checks first, then the power iterations
    /// warm-started from the vectors of the plan.
    Warm,
    /// The values of a full setup on a structure decided from these very
    /// values: no checks, the power iterations of a full setup from the
    /// start vector of the plan (whose last vectors are kept in the plan's
    /// arrays for the refreshes).
    Fresh,
}

/// The outcome of one level.
enum LevelOutcome {
    Done(DeviceLevel),
    /// The level fails a check of the full setup (a diagonal entry rules
    /// it out, or its strong connections drifted by more than
    /// [`STRUCTURE_DRIFT`]).
    Drifted,
}

/// The refresh of the fine matrix in `dp` (written there before) on the
/// structure of the plan: `None` when a full setup is needed instead (a
/// diagonal entry rules it out, the strong connections of a level drifted
/// by more than [`STRUCTURE_DRIFT`], or the coarsest level cannot be
/// inverted).
pub(crate) fn refresh<D: MgDevice>(
    dev: &mut D,
    dp: &DevicePlan,
    s: Settings,
) -> Result<Option<DeviceRefresh>> {
    match refresh_from(dev, dp, s)? {
        Refreshed::All(out) => Ok(Some(out)),
        Refreshed::Upto(..) | Refreshed::Singular => Ok(None),
    }
}

/// What [`refresh_from`] made.
pub(crate) enum Refreshed {
    /// Every level and the coarsest inverse.
    All(DeviceRefresh),
    /// The levels above the one that drifted (its index is their number).
    Upto(Vec<DeviceLevel>),
    /// Every level, but the coarsest matrix cannot be inverted.
    Singular,
}

/// [`refresh`], with the levels above a drifted one.
pub(crate) fn refresh_from<D: MgDevice>(
    dev: &mut D,
    dp: &DevicePlan,
    s: Settings,
) -> Result<Refreshed> {
    let mut out = Vec::with_capacity(dp.levels.len());
    for li in 0..dp.levels.len() {
        match level(dev, dp, li, s, Mode::Warm)? {
            LevelOutcome::Done(l) => out.push(l),
            LevelOutcome::Drifted => return Ok(Refreshed::Upto(out)),
        }
    }
    let cn = dp.coarse_pat.nnz();
    let coarse_val = if cn == 0 {
        Vec::new()
    } else {
        dev.mg_read(sized(dp.coarse, cn))?
    };
    let coarse = dp.coarse_pat.csr(coarse_val);
    Ok(match coarse_inverse(&coarse, s) {
        Some(coarse_inv) => Refreshed::All(DeviceRefresh {
            levels: out,
            coarse_inv,
            coarse_n: coarse.n_rows,
            coarse,
        }),
        None => Refreshed::Singular,
    })
}

/// The dense inverse of the coarsest matrix (`None`: it cannot be
/// inverted).
fn coarse_inverse(coarse: &Csr, s: Settings) -> Option<Vec<f64>> {
    match s {
        Settings::Aggregation(st) => setup::dense_spd_inverse_with(coarse, st.scaled_pivots),
        Settings::Reduction(_) => reduction::dense_inverse(coarse),
    }
    .ok()
}

/// Level `li` of `dp` from its operator (the fine matrix or the next
/// operator of the level above, computed before).
fn level<D: MgDevice>(
    dev: &mut D,
    dp: &DevicePlan,
    li: usize,
    s: Settings,
    mode: Mode,
) -> Result<LevelOutcome> {
    let blocks = dp.blocks;
    let l = &dp.levels[li];
    let n = l.a.rows;
    let a_val = sized(l.a_val, l.a.nnz);
    let row = |x: Raw<f64>, out: Raw<f64>| k::RowArgs {
        a: l.a.pat,
        val: a_val,
        dpos: l.dpos,
        x,
        y: Raw::EMPTY,
        out,
    };
    let d = sized(l.d, n);
    dev.mg_launch::<k::Diagonal>(n, &row(Raw::EMPTY, d))?;
    let (bad, drift, drift_r) = (sized(l.bad, n), sized(l.drift, n), sized(l.drift_r, n));
    let check = k::CheckArgs {
        a: l.a.pat,
        val: a_val,
        diag: d,
        strong: l.strong,
        coarse: l.rd.map_or(Raw::EMPTY, |r| r.coarse),
        inc: l.rd.map_or(Raw::EMPTY, |r| r.inc),
        theta: l.theta,
        theta_r: match s {
            Settings::Reduction(rs) => rs.restriction_strength,
            Settings::Aggregation(_) => 0.0,
        },
        bad,
        drift,
        drift_r,
    };
    let limit = STRUCTURE_DRIFT;
    let one = |x| sum_args(x, Raw::EMPTY, Raw::EMPTY);
    let warm = mode == Mode::Warm;
    // x0 → kept: the last vector of a fresh estimate, for the refreshes
    let keep_vector = |dev: &mut D, x0: Raw<f64>| -> Result<()> {
        if !warm {
            dev.mg_launch::<k::Divide>(
                n,
                &k::VecArgs {
                    x: l.work.x,
                    y: Raw::EMPTY,
                    s: 1.0,
                    out: x0,
                },
            )?;
        }
        Ok(())
    };
    match (s, &l.sa, &l.rd) {
        (Settings::Aggregation(st), Some(sa), None) => {
            if warm {
                dev.mg_launch::<k::SaCheck>(n, &check)?;
                let nbad = total(dev, blocks, n, &one(bad))?;
                let changed = total(dev, blocks, n, &one(drift))?;
                if nbad > 0.0 || changed / l.n_strong.max(1) as f64 > limit {
                    return Ok(LevelOutcome::Drifted);
                }
            }
            let iters = if warm {
                setup::REFRESH_POWER_ITERATIONS.min(st.power_iterations)
            } else {
                st.power_iterations
            };
            let p_val = sized(l.p_val, l.p.nnz);
            if let Some(m) = &sa.smooth {
                let af_val = sized(m.af_val, m.af.nnz);
                dev.mg_launch::<k::Filtered>(
                    n,
                    &k::FilterArgs {
                        a: l.a.pat,
                        val: a_val,
                        map: m.af_map,
                        fdiag: m.af_dpos,
                        out: af_val,
                    },
                )?;
                let d_f = sized(m.d_f, n);
                dev.mg_launch::<k::Diagonal>(
                    n,
                    &k::RowArgs {
                        a: m.af.pat,
                        val: af_val,
                        dpos: m.af_dpos,
                        x: Raw::EMPTY,
                        y: Raw::EMPTY,
                        out: d_f,
                    },
                )?;
                let lam_f = lambda(dev, blocks, &m.af, af_val, d_f, iters, m.x_f, l.work)?;
                keep_vector(dev, m.x_f)?;
                let apt_val = sized(m.apt_val, m.apt.nnz);
                dev.mg_product(
                    n,
                    &k::ProductArgs {
                        a: m.af.pat,
                        a_val: af_val,
                        b: sa.pt.pat,
                        b_val: sa.pt_val,
                        c: m.apt.pat,
                        out: apt_val,
                    },
                )?;
                dev.mg_launch::<k::SaProlongator>(
                    n,
                    &k::ProlongArgs {
                        p: l.p.pat,
                        ap: m.p_ap,
                        ap_val: apt_val,
                        pt: m.p_pt,
                        pt_val: sa.pt_val,
                        d: d_f,
                        omega: st.prolongation_weight / lam_f,
                        out: p_val,
                    },
                )?;
            }
            let r_val = sized(l.r_val, l.r.nnz);
            if l.r.nnz > 0 {
                dev.mg_launch::<k::Gather>(
                    l.r.nnz,
                    &k::GatherArgs {
                        src: p_val,
                        map: l.r_map,
                        out: r_val,
                    },
                )?;
            }
            galerkin(dev, l, a_val, p_val, r_val)?;
            let lam = lambda(dev, blocks, &l.a, a_val, d, iters, sa.x_a, l.work)?;
            keep_vector(dev, sa.x_a)?;
            let dinv = sized(l.dinv, n);
            dev.mg_launch::<k::Inverse>(
                n,
                &k::VecArgs {
                    x: d,
                    y: Raw::EMPTY,
                    s: 0.0,
                    out: dinv,
                },
            )?;
            Ok(LevelOutcome::Done(DeviceLevel {
                a: a_val,
                p: p_val,
                r: r_val,
                dinv,
                lambda_max: lam,
                steps: setup::smoother_steps(st, lam),
            }))
        }
        (Settings::Reduction(_), None, Some(rd)) => {
            if warm {
                dev.mg_launch::<k::RdCheck>(n, &check)?;
                let nbad = total(dev, blocks, n, &one(bad))?;
                let ds = total(dev, blocks, n, &one(drift))?;
                let dr = total(dev, blocks, n, &one(drift_r))?;
                if nbad > 0.0
                    || ds / l.n_strong.max(1) as f64 > limit
                    || dr / rd.n_inc.max(1) as f64 > limit
                {
                    return Ok(LevelOutcome::Drifted);
                }
            }
            let (p_val, r_val) = (sized(l.p_val, l.p.nnz), sized(l.r_val, l.r.nnz));
            let args = |flag, out_pat, out| k::ReductionArgs {
                a: l.a.pat,
                val: a_val,
                diag: d,
                coarse: rd.coarse,
                flag,
                c_points: rd.c_points,
                out_pat,
                out,
            };
            dev.mg_launch::<k::RdInterpolation>(n, &args(l.strong, l.p.pat, p_val))?;
            if l.r.rows > 0 {
                dev.mg_launch::<k::RdRestriction>(l.r.rows, &args(rd.inc, l.r.pat, r_val))?;
            }
            galerkin(dev, l, a_val, p_val, r_val)?;
            gather_kept(dev, l, rd)?;
            let dinv = sized(l.dinv, n);
            dev.mg_launch::<k::Inverse>(
                n,
                &k::VecArgs {
                    x: d,
                    y: rd.coarse_f,
                    s: 0.0,
                    out: dinv,
                },
            )?;
            Ok(LevelOutcome::Done(DeviceLevel {
                a: a_val,
                p: p_val,
                r: r_val,
                dinv,
                lambda_max: 1.0,
                steps: vec![(0.0, 1.0)],
            }))
        }
        _ => anyhow::bail!("multigrid refresh: the plan is of another kind"),
    }
}

/// The kept entries of R A P of a reduction level: its next operator.
fn gather_kept<D: MgDevice>(dev: &mut D, l: &DevLevel, rd: &DevRd) -> Result<()> {
    if rd.kept_nnz > 0 {
        dev.mg_launch::<k::Gather>(
            rd.kept_nnz,
            &k::GatherArgs {
                src: sized(l.rap_val, l.rap.nnz),
                map: rd.keep,
                out: sized(l.next, rd.kept_nnz),
            },
        )?;
    }
    Ok(())
}

/// The full setup of stage C of the GPU multigrid setup plan (D498) on a
/// device: level by level, the structure (strong connections, aggregates
/// or C/F splitting, every pattern) on the host from the values of the
/// level's operator, then its values (filtered matrix, prolongator,
/// restriction, Galerkin product, λ_max) by the entries of the refresh on
/// the device; only the next operator comes back for the structure of the
/// next level. The structure is that of the host's full setup of the same
/// operators; the values sum the λ_max products in blocks as a refresh
/// does. With `slots`, the plan can refresh from the assembled matrix.
/// Returns the plan, its arrays on `dev` and the hierarchy's values.
pub(crate) fn full_setup<D: MgDevice>(
    dev: &mut D,
    a: &Csr,
    s: Settings,
    slots: Option<&FineSlots>,
) -> Result<(Flat, DevicePlan, DeviceRefresh)> {
    match s {
        Settings::Aggregation(st) => setup::check_fine(a, st)?,
        Settings::Reduction(rs) => reduction::check_fine(a, rs)?,
    }
    let mut flat = Flat::empty(a)?;
    let mut dp = DevicePlan::start(
        dev,
        &flat,
        slots.map(|sl| (sl, a.val.as_slice())),
        a.n_rows.max(a.nnz()),
    )?;
    dev.mg_write(dp.fine, &a.val)?;
    let mut out = Vec::new();
    let (coarse, coarse_inv) = grow(dev, &mut flat, &mut dp, a.clone(), s, &mut out)?;
    Ok((
        flat,
        dp,
        DeviceRefresh {
            levels: out,
            coarse_inv,
            coarse_n: coarse.n_rows,
            coarse,
        },
    ))
}

/// A partial rebuild (stage C of D498): the levels of `flat` from `l` on
/// set up anew from `a_l`, the operator of level `l` (l ≥ 1), as
/// [`full_setup`] does; the levels above keep their structure. `upto` are
/// the values of the levels above (from a refresh that stopped at level
/// `l`; empty when only the plan is wanted, as in the replay of a seed).
/// Returns the hierarchy's values.
pub(crate) fn rebuild_from<D: MgDevice>(
    dev: &mut D,
    flat: &mut Flat,
    dp: &mut DevicePlan,
    l: usize,
    a_l: Csr,
    s: Settings,
    upto: Vec<DeviceLevel>,
) -> Result<DeviceRefresh> {
    ensure!(
        l >= 1 && l <= flat.levels.len() && (upto.len() == l || upto.is_empty()),
        "multigrid: a partial rebuild from level {l} of {}",
        flat.levels.len()
    );
    flat.truncate(l);
    dp.truncate(l, flat);
    ensure!(
        a_l.nnz() == flat.coarse.nnz() && a_l.n_rows == flat.coarse.rows(),
        "multigrid: the operator of level {l} does not fit the plan"
    );
    dev.mg_write(sized(dp.coarse, a_l.nnz()), &a_l.val)?;
    let mut out = upto;
    let (coarse, coarse_inv) = grow(dev, flat, dp, a_l, s, &mut out)?;
    Ok(DeviceRefresh {
        levels: out,
        coarse_inv,
        coarse_n: coarse.n_rows,
        coarse,
    })
}

/// The operator of level `l` of `dp` on the host (after a refresh that
/// reached it).
pub(crate) fn operator<D: MgDevice>(
    dev: &mut D,
    flat: &Flat,
    dp: &DevicePlan,
    l: usize,
) -> Result<Csr> {
    let pat = match l {
        0 => &flat.fine,
        _ => flat.levels[l - 1].next_pat(),
    };
    let at = match l {
        0 => dp.fine,
        _ => dp.levels[l - 1].next,
    };
    Ok(pat.csr(dev.mg_read(sized(at, pat.nnz()))?))
}

/// Adds levels below those of `flat` and `dp`, down to the coarsest, from
/// `cur`, the operator of the next level (its values on the device already
/// in `dp`'s coarsest array). Returns the coarsest matrix and its inverse.
fn grow<D: MgDevice>(
    dev: &mut D,
    flat: &mut Flat,
    dp: &mut DevicePlan,
    mut cur: Csr,
    s: Settings,
    out: &mut Vec<DeviceLevel>,
) -> Result<(Csr, Vec<f64>)> {
    let mut theta = match s {
        Settings::Aggregation(st) => {
            let mut t = st.strength;
            for _ in 0..flat.levels.len() {
                t *= 0.5;
            }
            t
        }
        Settings::Reduction(rs) => rs.strength,
    };
    loop {
        let li = flat.levels.len();
        let mut fl = match s {
            Settings::Aggregation(st) => {
                if cur.n_rows <= st.max_coarse || li + 1 >= st.max_levels {
                    break;
                }
                match setup::structure(&cur, st, theta, li)? {
                    None => break,
                    Some((pl, p)) => FlatLevel::aggregation(pl, &cur, &p, theta)?,
                }
            }
            Settings::Reduction(rs) => {
                if cur.n_rows <= rs.max_coarse || li + 1 >= rs.max_levels {
                    break;
                }
                match reduction::structure(&cur, rs, li)? {
                    None => break,
                    Some((pl, p, r)) => FlatLevel::reduction(pl, &cur, &p, &r, rs.strength)?,
                }
            }
        };
        dp.push_level(dev, &fl)?;
        let LevelOutcome::Done(lv) = level(dev, dp, li, s, Mode::Fresh)? else {
            anyhow::bail!("multigrid: a level of a full setup failed its checks");
        };
        let dl = dp.levels[li];
        let rap = fl.rap.csr(dev.mg_read(sized(dl.rap_val, dl.rap.nnz))?);
        let next = match (s, fl.rd.as_mut()) {
            (Settings::Reduction(rs), Some(rd)) => {
                let (kept, keep) = reduction::dropped(&rap, rs);
                rd.kept = Pat::of(&kept)?;
                dp.set_kept(dev, li, &keep, &rd.kept)?;
                rd.keep = keep;
                kept
            }
            _ => rap,
        };
        // the last vectors of the estimates: the refreshes start there
        if let (Some(sa), Some(dsa)) = (fl.sa.as_mut(), dl.sa) {
            if let (Some(m), Some(dm)) = (sa.smooth.as_mut(), dsa.smooth) {
                m.x_f = dev.mg_read(dm.x_f)?;
            }
            sa.x_a = dev.mg_read(dsa.x_a)?;
        }
        out.push(lv);
        flat.push(fl);
        cur = next;
        theta *= 0.5;
    }
    let inv = match s {
        Settings::Aggregation(st) => {
            ensure!(
                cur.n_rows <= 4000,
                "AMG: coarsening stalled at {} unknowns (more than the dense limit of 4000); \
                 lower `strength`",
                cur.n_rows
            );
            setup::dense_spd_inverse_with(&cur, st.scaled_pivots)?
        }
        Settings::Reduction(_) => {
            ensure!(
                cur.n_rows <= 4000,
                "multigrid of a transport matrix: coarsening stalled at {} unknowns (more \
                 than the dense limit of 4000)",
                cur.n_rows
            );
            reduction::dense_inverse(&cur)?
        }
    };
    dp.coarse_pat = flat.coarse.clone();
    Ok((cur, inv))
}

/// A P and R (A P) of a level on their patterns.
fn galerkin<D: MgDevice>(
    dev: &mut D,
    l: &DevLevel,
    a_val: Raw<f64>,
    p_val: Raw<f64>,
    r_val: Raw<f64>,
) -> Result<()> {
    let ap_val = sized(l.ap_val, l.ap.nnz);
    dev.mg_product(
        l.a.rows,
        &k::ProductArgs {
            a: l.a.pat,
            a_val,
            b: l.p.pat,
            b_val: p_val,
            c: l.ap.pat,
            out: ap_val,
        },
    )?;
    if l.r.rows > 0 {
        dev.mg_product(
            l.r.rows,
            &k::ProductArgs {
                a: l.r.pat,
                a_val: r_val,
                b: l.ap.pat,
                b_val: ap_val,
                c: l.rap.pat,
                out: sized(l.rap_val, l.rap.nnz),
            },
        )?;
    }
    Ok(())
}

/// The refreshed hierarchy on the host, from the arrays of `dp`.
pub(crate) fn hierarchy<D: MgDevice>(
    dev: &mut D,
    flat: &Flat,
    out: DeviceRefresh,
    precision: Precision,
    t0: Instant,
) -> Result<Hierarchy> {
    let mut levels = Vec::with_capacity(out.levels.len());
    for (f, l) in flat.levels.iter().zip(out.levels) {
        levels.push(Level {
            a: f.a.csr(dev.mg_read(l.a)?),
            p: f.p.csr(dev.mg_read(l.p)?),
            r: f.r.csr(dev.mg_read(l.r)?),
            dinv: dev.mg_read(l.dinv)?,
            lambda_max: l.lambda_max,
            steps: l.steps,
        });
    }
    Ok(setup::finish(
        levels,
        out.coarse,
        out.coarse_inv,
        precision,
        t0,
    ))
}
