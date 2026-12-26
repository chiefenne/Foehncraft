//! The hand-over of the solution between two epoch meshes of a motion
//! bundle (engine stage EN1, L55, D404): at an **event** the run leaves the
//! mesh of one epoch and enters the mesh of the next one, at the same crank
//! angle and in the same domain ([`crate::bundle`], section 6 of the format
//! page of the mesher).
//!
//! # The transfer
//!
//! The transfer file of the event gives, for every new cell j, the old
//! cells i it overlaps, the overlap volume V_ij and its centroid c_ij; a
//! cell that did not change is an *identity cell* and copies its values
//! bit for bit. A conserved density w (ρ, ρu, ρφ of every scalar and
//! turbulence variable) of a new cell with a row is
//!
//! ```text
//! w_j = Σ_i V_ij · ( w_i + ψ_i ∇w_i · (c_ij − x_i) ) / Σ_i V_ij
//! ```
//!
//! - **Conservative.** The overlaps of an old cell fill it (Σ_j V_ij = V_i)
//!   and their centroids average to its own (Σ_j V_ij (c_ij − x_i) = 0), so
//!   Σ_j V_j w_j = Σ_i V_i w_i to round-off, whatever the gradient and the
//!   limiter are. The offsets are taken from the centroid the overlaps
//!   give, so that this does not rest on the last digits of the file.
//! - **Second order.** ∇w_i is a least-squares gradient over the face
//!   neighbours of the old cell; a linear field arrives exactly.
//! - **Bounded.** ψ_i (0 to 1, Barth & Jespersen 1989) keeps every value at
//!   an overlap centroid inside the range of the old cell and its face
//!   neighbours, so no new extremum appears; a cell at a boundary takes the
//!   range mirrored about its own value, since it has no neighbour there.
//! - **Per unit mass.** With a variable density the quantity per unit mass
//!   is φ_j = (ρφ)_j / ρ_j with (ρφ) at an overlap ρ̃_ij φ_i + ρ_i ψ_i
//!   ∇φ_i·(c_ij − x_i): conservative, and a uniform φ stays uniform to the
//!   last bit of the two sums. The temperature of a variable density goes
//!   by its product ρT without a gradient: for an ideal gas that product
//!   is the thermodynamic pressure, the same in every cell, so the new
//!   temperatures and densities satisfy the equation of state and p₀ does
//!   not jump.
//! - **Not conserved quantities** (the pressure, ν_t, the elliptic f)
//!   take the volume average with the same gradient and limiter.
//!
//! # A gas in the all-speed form
//!
//! With `density = "compressible"` (step 33) the third conserved density is
//! the total energy ρ (e + ½|u|²) ([`IdealGas`]). The pressure takes the
//! volume average: for a constant c_v it is the internal energy per volume,
//! and a uniform pressure stays uniform, so an event makes no sound. The
//! rest goes per unit mass into the temperature: the curvature of e(T) of a
//! variable c_v and the kinetic energy the averaging of ρu takes. Then
//! ρ = p/(R T) holds in every new cell and mass, momentum and total energy
//! are those of the old cells to round-off. A region behind a closed valve
//! needs no pressure of its own, and an opening valve equalises nothing
//! (step 32, section 4e).
//!
//! # The level before
//!
//! A time scheme of second order needs the level n−1 on the new mesh, with
//! the volumes that mesh had then (the epochs of a bundle overlap in crank
//! angle for this: `valid_from`). The transfer file holds the overlaps at
//! the angle of the event only, so the overlaps of the level before are
//! taken as V′_ij = a_i V_ij b_j with the factors that give both meshes
//! their volumes of that level, Σ_j V′_ij = V′_i and Σ_i V′_ij = V′_j
//! (iterative proportional fitting; where the cells of a column stretch
//! evenly, as in a layered zone, the factors are the stretch itself). The
//! level then goes over like the current one: conservative with the old
//! volumes and exact for a uniform field. Where the level before does not
//! exist on the new mesh (a time step longer than the overlap of the
//! epochs) or the two meshes do not enclose the same volume then, the next
//! step is a first step of the time scheme (first order), and the record
//! of the event says so.
//!
//! # The faces
//!
//! Face fluxes cannot be transferred. A face between two identity cells
//! keeps its flux and its Rhie–Chow differences; every other face starts
//! from the flux of the linearly interpolated velocity. One pressure
//! correction on the new mesh then gives every new cell the net outflow
//! Σ_f ±ṁ_f its old cells had ([`RepairTarget`], `Flow::finish_hand_over`):
//! an identity cell the outflow of its old cell, a cell with a row the
//! outflows of its old cells in the shares of the overlap volumes. On a
//! mesh that deforms that outflow is not zero (it balances the change of
//! the cell's mass), so "continuity" alone would be the wrong target; with
//! this one an event between two equal meshes changes no flux at all. The
//! flow through every boundary is scaled to the flow it had on the old
//! mesh. The cell velocities stay as transferred, so the momentum is
//! unchanged. Boundary values, gradients and limiters are computed on the
//! new mesh as for new start fields.
//!
//! # The record
//!
//! Every event gets a row ([`EventRecord`], `events.csv`, `result.json`):
//! mass, momentum and kinetic energy before and after, the closure of the
//! transfer against the two meshes, the cells the limiter touched. The
//! kinetic energy that the averaging takes is a numerical dissipation and
//! is booked as one in the energy ledger of the run (D90).
//!
//! Not handed over (refused before the run, MOV007): field statistics per
//! cell, species, real gases and the explicit method of the all-speed form,
//! sprays, regions and everything else the deforming mesh of stage MS0
//! refuses. Wall quantities per face (`/faces` of the transfer file) are
//! reserved by the format and not built: a wall film belongs to its wall,
//! not to the faces (step 32, section 5).

use crate::bundle::Transfer;
use crate::diag::{self, Diagnostic};
use crate::restart::{Restart, RestartGeometry};
use crate::scalar::ScalarState;
use crate::simplec::{Flow, State};
use crate::transient::{OldLevels, Transient};
use crate::turbulence::{TurbState, ZetaState};
use anyhow::{Context as _, Result};
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_fv::disc::Soa3;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// A new cell without an identity cell.
const ROW: u32 = u32::MAX;

fn transfer_error(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::MOTION_TRANSFER, msg).key("mesh_motion.bundle"))
}

/// How well a transfer closes against the two meshes at the angle of the
/// event (the four measures of section 6 of the format page).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Closure {
    /// Largest |Σ_i V_ij − V_j| / V_j of a new cell with a row.
    pub rows: f64,
    /// Largest |Σ_j V_ij − V_i| / V_i of an old cell.
    pub columns: f64,
    /// Largest |Σ_j V_ij c_ij − V_i x_i| / (V_i · V_i^⅓) of an old cell
    /// with overlaps.
    pub moments: f64,
    /// Largest |V_j − V_i| / V_i of an identity cell.
    pub identity: f64,
}

impl Closure {
    /// The largest of the four.
    pub fn worst(&self) -> f64 {
        self.rows
            .max(self.columns)
            .max(self.moments)
            .max(self.identity)
    }
}

/// The overlaps of an event in the cell order of the two run meshes.
#[derive(Debug, Clone)]
pub struct Overlap {
    n_old: usize,
    n_new: usize,
    /// Per new cell: the old cell it is, or [`ROW`].
    same: Vec<u32>,
    /// Per new cell the range of its pairs (empty for an identity cell).
    start: Vec<usize>,
    /// The old cell, the overlap volume and the overlap centroid of every
    /// pair.
    col: Vec<u32>,
    vol: Vec<f64>,
    cen: Vec<[f64; 3]>,
    /// The pairs of every old cell (positions in `col`).
    old_start: Vec<usize>,
    old_pairs: Vec<u32>,
    /// The face neighbours of every old cell with pairs, and whether it
    /// has a boundary face.
    nb_start: Vec<usize>,
    nb: Vec<u32>,
    at_boundary: Vec<bool>,
    /// The centroids of the old cells.
    x_old: Vec<[f64; 3]>,
    /// The closure against the two meshes.
    pub closure: Closure,
}

/// The position of every cell number of the bundle in a run mesh.
fn positions(mesh: &Mesh, what: &str) -> Result<Vec<u32>> {
    let n = mesh.n_cells;
    let mut at = vec![u32::MAX; n];
    for (c, &id) in mesh.cell_id[..n].iter().enumerate() {
        let i = id as usize;
        if i >= n || at[i] != u32::MAX {
            return Err(transfer_error(format!(
                "the cells of the mesh of epoch `{what}` are not numbered 0 to {} once each \
                 (`CellData/OriginalCellIds`): the transfer file names cells by these numbers",
                n.saturating_sub(1)
            )));
        }
        at[i] = c as u32;
    }
    Ok(at)
}

impl Overlap {
    /// The overlaps of `t` between the mesh `old` and the mesh `new`, both
    /// at the angle of the event, checked against their volumes and
    /// centroids: a measure above `limit` is an error (MOV009).
    pub fn new(
        t: &Transfer,
        old: (&Mesh, &Geometry),
        new: (&Mesh, &Geometry),
        limit: f64,
    ) -> Result<Self> {
        let (n_old, n_new) = (old.0.n_cells, new.0.n_cells);
        if t.from_cells != n_old || t.to_cells != n_new {
            return Err(transfer_error(format!(
                "the transfer file of event {} is for {} old and {} new cells, the meshes have \
                 {n_old} and {n_new}",
                t.event, t.from_cells, t.to_cells
            )));
        }
        t.check()
            .map_err(|m| transfer_error(format!("the transfer file of event {}: {m}", t.event)))?;
        let at_old = positions(old.0, "from")?;
        let at_new = positions(new.0, "to")?;
        let mut same = vec![ROW; n_new];
        for (j, &i) in t.identity.iter().enumerate() {
            if i >= 0 {
                same[at_new[j] as usize] = at_old[i as usize];
            }
        }
        // the pairs in the order of the new run cells
        let mut count = vec![0usize; n_new + 1];
        for (r, &j) in t.rows.iter().enumerate() {
            count[at_new[j as usize] as usize + 1] = (t.offsets[r + 1] - t.offsets[r]) as usize;
        }
        for j in 0..n_new {
            count[j + 1] += count[j];
        }
        let start = count;
        let np = t.columns.len();
        let mut col = vec![0u32; np];
        let mut vol = vec![0.0; np];
        let mut cen = vec![[0.0; 3]; np];
        for (r, &j) in t.rows.iter().enumerate() {
            let (a, b) = (t.offsets[r] as usize, t.offsets[r + 1] as usize);
            let s = start[at_new[j as usize] as usize];
            for (k, p) in (a..b).enumerate() {
                col[s + k] = at_old[t.columns[p] as usize];
                vol[s + k] = t.volumes[p];
                cen[s + k] = t.centroids[p];
            }
        }
        // the pairs of every old cell
        let mut oc = vec![0usize; n_old + 1];
        for &i in &col {
            oc[i as usize + 1] += 1;
        }
        for i in 0..n_old {
            oc[i + 1] += oc[i];
        }
        let old_start = oc.clone();
        let mut fill = oc;
        let mut old_pairs = vec![0u32; np];
        for (k, &i) in col.iter().enumerate() {
            old_pairs[fill[i as usize]] = k as u32;
            fill[i as usize] += 1;
        }
        // face neighbours of the old cells with pairs
        let (mo, go) = old;
        let ni = mo.n_interior_faces();
        let mut nb_start = Vec::with_capacity(n_old + 1);
        let mut nb = Vec::new();
        let mut at_boundary = vec![false; n_old];
        nb_start.push(0);
        for c in 0..n_old {
            if old_start[c + 1] > old_start[c] {
                for (f, is_nb) in mo.cell_face_iter(c) {
                    if f >= ni {
                        at_boundary[c] = true;
                        continue;
                    }
                    let other = if is_nb { mo.owner[f] } else { mo.neighbour[f] };
                    if (other as usize) < n_old {
                        nb.push(other);
                    } else {
                        at_boundary[c] = true;
                    }
                }
            }
            nb_start.push(nb.len());
        }
        let mut o = Self {
            n_old,
            n_new,
            same,
            start,
            col,
            vol,
            cen,
            old_start,
            old_pairs,
            nb_start,
            nb,
            at_boundary,
            x_old: go.cell_centroid[..n_old].to_vec(),
            closure: Closure::default(),
        };
        o.closure = o.measure(go, new.1);
        let worst = o.closure.worst();
        if worst.is_nan() || worst > limit {
            let c = o.closure;
            return Err(transfer_error(format!(
                "the transfer file of event {} does not close against the two epoch meshes at \
                 {} degrees: rows {:.3e}, columns {:.3e}, moments {:.3e}, identity {:.3e} \
                 (limit {limit:.1e}). The two meshes do not fill the same domain there, or the \
                 file belongs to other meshes: check the bundle with the mesher (kofl motion \
                 check) and build it again",
                t.event, t.theta, c.rows, c.columns, c.moments, c.identity
            )));
        }
        Ok(o)
    }

    /// Number of new cells with a row and number of pairs.
    pub fn size(&self) -> (usize, usize) {
        (
            self.same.iter().filter(|&&s| s == ROW).count(),
            self.col.len(),
        )
    }

    /// The four closure measures against the geometry of the two meshes.
    #[allow(clippy::needless_range_loop)]
    fn measure(&self, old: &Geometry, new: &Geometry) -> Closure {
        let mut c = Closure::default();
        let mut covered = vec![0.0; self.n_old];
        for j in 0..self.n_new {
            let vj = new.cell_volume[j];
            if self.same[j] != ROW {
                let i = self.same[j] as usize;
                covered[i] += vj;
                c.identity = c
                    .identity
                    .max((vj - old.cell_volume[i]).abs() / old.cell_volume[i]);
                continue;
            }
            let s: f64 = self.vol[self.start[j]..self.start[j + 1]]
                .iter()
                .copied()
                .exact_sum();
            c.rows = c.rows.max((s - vj).abs() / vj);
        }
        for i in 0..self.n_old {
            let vi = old.cell_volume[i];
            let pairs = &self.old_pairs[self.old_start[i]..self.old_start[i + 1]];
            if pairs.is_empty() {
                c.columns = c.columns.max((covered[i] - vi).abs() / vi);
                continue;
            }
            let s: f64 = pairs.iter().map(|&k| self.vol[k as usize]).exact_sum();
            c.columns = c.columns.max((s + covered[i] - vi).abs() / vi);
            let x = old.cell_centroid[i];
            let mut m = [0.0; 3];
            for (d, md) in m.iter_mut().enumerate() {
                *md = pairs
                    .iter()
                    .map(|&k| self.vol[k as usize] * (self.cen[k as usize][d] - x[d]))
                    .exact_sum();
            }
            let size = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt();
            c.moments = c.moments.max(size / (vi * vi.cbrt()));
        }
        c
    }

    /// The weights of a time level: the overlap volumes at the event
    /// (`volumes` = `None`), or scaled to the cell volumes both meshes had
    /// at the level before (`volumes` = those of the old and of the new
    /// mesh). `None` when the scaling does not exist: the two meshes do
    /// not hold the same volume in every connected group of cells.
    #[allow(clippy::needless_range_loop)]
    pub fn level(&self, volumes: Option<(&[f64], &[f64])>) -> Option<Level<'_>> {
        let mut v = self.vol.clone();
        if let Some((vo, vn)) = volumes {
            // identity cells: the same cell in both meshes
            for j in 0..self.n_new {
                if self.same[j] != ROW {
                    let i = self.same[j] as usize;
                    if (vn[j] - vo[i]).abs() > 1e-10 * vo[i] {
                        return None;
                    }
                }
            }
            // iterative proportional fitting of a_i V_ij b_j to the two
            // sets of volumes
            let mut a = vec![1.0; self.n_old];
            let mut b = vec![1.0; self.n_new];
            let mut worst = f64::INFINITY;
            for _ in 0..500 {
                for i in 0..self.n_old {
                    let pairs = &self.old_pairs[self.old_start[i]..self.old_start[i + 1]];
                    if pairs.is_empty() {
                        continue;
                    }
                    let s: f64 = pairs
                        .iter()
                        .map(|&k| self.vol[k as usize] * b[self.new_of(k as usize)])
                        .sum();
                    a[i] = vo[i] / s;
                }
                worst = 0.0;
                for j in 0..self.n_new {
                    let (s0, s1) = (self.start[j], self.start[j + 1]);
                    if s0 == s1 {
                        continue;
                    }
                    let s: f64 = (s0..s1)
                        .map(|k| a[self.col[k] as usize] * self.vol[k])
                        .sum();
                    let bj = vn[j] / s;
                    worst = f64::max(worst, (bj / b[j] - 1.0).abs());
                    b[j] = bj;
                }
                if worst < 4.0 * f64::EPSILON {
                    break;
                }
            }
            if worst.is_nan() || worst >= 1e-12 {
                return None;
            }
            for j in 0..self.n_new {
                for k in self.start[j]..self.start[j + 1] {
                    v[k] *= a[self.col[k] as usize] * b[j];
                }
            }
        }
        // the offsets of the overlap centroids from the centroid that the
        // weights give their old cell
        let mut off = vec![[0.0; 3]; v.len()];
        for i in 0..self.n_old {
            let pairs = &self.old_pairs[self.old_start[i]..self.old_start[i + 1]];
            if pairs.is_empty() {
                continue;
            }
            let s: f64 = pairs.iter().map(|&k| v[k as usize]).exact_sum();
            let mut x = [0.0; 3];
            for (d, xd) in x.iter_mut().enumerate() {
                *xd = pairs
                    .iter()
                    .map(|&k| v[k as usize] * (self.cen[k as usize][d] - self.x_old[i][d]))
                    .exact_sum()
                    / s;
            }
            for &k in pairs {
                let c = self.cen[k as usize];
                let xo = self.x_old[i];
                off[k as usize] = [
                    c[0] - xo[0] - x[0],
                    c[1] - xo[1] - x[1],
                    c[2] - xo[2] - x[2],
                ];
            }
        }
        Some(Level {
            o: self,
            v,
            off,
            rho: None,
        })
    }

    /// A quantity given per old cell as the integral over the cell (kg/s
    /// of a flow, for example) on the new cells: an identity cell takes
    /// that of its old cell, an old cell with overlaps shares its value by
    /// their volumes. The sum over the cells is kept.
    pub fn extensive(&self, q: &[f64]) -> Vec<f64> {
        let mut tot = vec![0.0; self.n_old];
        for (k, &i) in self.col.iter().enumerate() {
            tot[i as usize] += self.vol[k];
        }
        (0..self.n_new)
            .map(|j| match self.same[j] {
                ROW => (self.start[j]..self.start[j + 1])
                    .map(|k| {
                        let i = self.col[k] as usize;
                        q[i] * (self.vol[k] / tot[i])
                    })
                    .exact_sum(),
                i => q[i as usize],
            })
            .collect()
    }

    /// Calls `f` with every old and new cell that share a volume.
    pub(crate) fn each_pair(&self, mut f: impl FnMut(usize, usize)) {
        for j in 0..self.n_new {
            match self.same[j] {
                ROW => {
                    for &i in &self.col[self.start[j]..self.start[j + 1]] {
                        f(i as usize, j);
                    }
                }
                i => f(i as usize, j),
            }
        }
    }

    /// The new cell of pair `k`.
    fn new_of(&self, k: usize) -> usize {
        // (the pairs are stored in the order of the new cells)
        self.start.partition_point(|&s| s <= k) - 1
    }

    /// The least-squares gradient of `q` in the old cell `i` over its face
    /// neighbours (zero without neighbours; the part along a direction no
    /// neighbour lies in is zero).
    fn gradient(&self, q: &[f64], i: usize) -> [f64; 3] {
        let nbs = &self.nb[self.nb_start[i]..self.nb_start[i + 1]];
        if nbs.is_empty() {
            return [0.0; 3];
        }
        let x = self.x_old[i];
        let mut a = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        for &n in nbs {
            let xn = self.x_old[n as usize];
            let d = [xn[0] - x[0], xn[1] - x[1], xn[2] - x[2]];
            let w = 1.0 / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            let dq = q[n as usize] - q[i];
            for r in 0..3 {
                for c in 0..3 {
                    a[r][c] += w * d[r] * d[c];
                }
                b[r] += w * d[r] * dq;
            }
        }
        // a direction without neighbours keeps a zero gradient: a small
        // shift of the diagonal, taken out again by one refinement step
        // (a linear field keeps its gradient to round-off)
        let lambda = 1e-12 * (a[0][0] + a[1][1] + a[2][2]);
        let mut shifted = a;
        for (r, row) in shifted.iter_mut().enumerate() {
            row[r] += lambda;
        }
        let g = solve3(shifted, b);
        let res: [f64; 3] =
            std::array::from_fn(|r| b[r] - (a[r][0] * g[0] + a[r][1] * g[1] + a[r][2] * g[2]));
        let dg = solve3(shifted, res);
        [g[0] + dg[0], g[1] + dg[1], g[2] + dg[2]]
    }
}

/// x of the symmetric positive definite 3 × 3 system a x = b (zero when a
/// is singular).
fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    let c = [
        [
            a[1][1] * a[2][2] - a[1][2] * a[2][1],
            a[0][2] * a[2][1] - a[0][1] * a[2][2],
            a[0][1] * a[1][2] - a[0][2] * a[1][1],
        ],
        [
            a[1][2] * a[2][0] - a[1][0] * a[2][2],
            a[0][0] * a[2][2] - a[0][2] * a[2][0],
            a[0][2] * a[1][0] - a[0][0] * a[1][2],
        ],
        [
            a[1][0] * a[2][1] - a[1][1] * a[2][0],
            a[0][1] * a[2][0] - a[0][0] * a[2][1],
            a[0][0] * a[1][1] - a[0][1] * a[1][0],
        ],
    ];
    let det = a[0][0] * c[0][0] + a[0][1] * c[1][0] + a[0][2] * c[2][0];
    if !(det.is_finite() && det.abs() > 0.0) {
        return [0.0; 3];
    }
    std::array::from_fn(|r| (c[r][0] * b[0] + c[r][1] * b[1] + c[r][2] * b[2]) / det)
}

/// The density of a time level on both meshes.
#[derive(Debug, Clone)]
struct LevelDensity {
    /// ρ per old cell.
    old: Vec<f64>,
    /// ρ at every overlap (limited reconstruction).
    pair: Vec<f64>,
    /// Σ_i V_ij ρ̃_ij per new cell with a row (its mass).
    mass: Vec<f64>,
    /// ρ per new cell.
    new: Vec<f64>,
}

/// The weights of one time level ([`Overlap::level`]) with, for a variable
/// density, the density of that level.
#[derive(Debug, Clone)]
pub struct Level<'a> {
    o: &'a Overlap,
    v: Vec<f64>,
    off: Vec<[f64; 3]>,
    rho: Option<LevelDensity>,
}

impl Level<'_> {
    /// The limited increments ψ_i ∇q_i · d_ij of `q` at every overlap, with
    /// the increments scaled by `scale` per pair in the bound (the density
    /// ratio of a quantity per unit mass); the second value counts the old
    /// cells whose gradient the limiter cut. `floor` is a size of the
    /// field below which a difference is round-off (for a component of a
    /// vector the size of the vector; 0 for a field of its own).
    fn increments(&self, q: &[f64], scale: Option<&[f64]>, floor: f64) -> (Vec<f64>, usize) {
        let o = self.o;
        let mut inc = vec![0.0; self.v.len()];
        let mut limited = 0;
        for i in 0..o.n_old {
            let pairs = &o.old_pairs[o.old_start[i]..o.old_start[i + 1]];
            if pairs.is_empty() {
                continue;
            }
            let g = o.gradient(q, i);
            if g == [0.0; 3] {
                continue;
            }
            let (mut lo, mut hi) = (q[i], q[i]);
            for &n in &o.nb[o.nb_start[i]..o.nb_start[i + 1]] {
                lo = lo.min(q[n as usize]);
                hi = hi.max(q[n as usize]);
            }
            if o.at_boundary[i] {
                // a side without a neighbour (the boundary): the value of
                // the neighbour opposite, mirrored, so that a linear field
                // is not cut there
                let nbs = &o.nb[o.nb_start[i]..o.nb_start[i + 1]];
                let x = o.x_old[i];
                let to = |n: u32| -> [f64; 3] {
                    let y = o.x_old[n as usize];
                    [y[0] - x[0], y[1] - x[1], y[2] - x[2]]
                };
                for &n in nbs {
                    let d = to(n);
                    let dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                    let faced = nbs.iter().any(|&m| {
                        let e = to(m);
                        let ee = e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
                        let dot = d[0] * e[0] + d[1] * e[1] + d[2] * e[2];
                        dot < -0.5 * (dd * ee).sqrt()
                    });
                    if !faced {
                        let v = 2.0 * q[i] - q[n as usize];
                        lo = lo.min(v);
                        hi = hi.max(v);
                    }
                }
            }
            // (the round-off of a uniform field is no gradient to cut,
            // and neither is that of the zero component of a vector)
            let slack = 1e-12 * lo.abs().max(hi.abs()).max(floor);
            let mut psi = 1.0_f64;
            for &k in pairs {
                let k = k as usize;
                let d = self.off[k];
                let e = g[0] * d[0] + g[1] * d[1] + g[2] * d[2];
                inc[k] = e;
                let e = e * scale.map_or(1.0, |s| s[k]);
                if e > hi - q[i] + slack {
                    psi = psi.min((hi - q[i]).max(0.0) / e);
                } else if e < lo - q[i] - slack {
                    psi = psi.min((lo - q[i]).min(0.0) / e);
                }
            }
            if psi < 1.0 {
                limited += 1;
                let psi = psi.max(0.0);
                for &k in pairs {
                    inc[k as usize] *= psi;
                }
            }
        }
        (inc, limited)
    }

    /// Sets the density of the level from the density `rho` of the old
    /// cells: the new cells get the conservative second-order transfer.
    /// Returns the cells the limiter cut.
    pub fn set_density(&mut self, rho: &[f64]) -> usize {
        let o = self.o;
        let (inc, limited) = self.increments(rho, None, 0.0);
        let pair: Vec<f64> = (0..self.v.len())
            .map(|k| rho[o.col[k] as usize] + inc[k])
            .collect();
        let mut mass = vec![0.0; o.n_new];
        let mut new = vec![0.0; o.n_new];
        for j in 0..o.n_new {
            if o.same[j] != ROW {
                new[j] = rho[o.same[j] as usize];
                continue;
            }
            let r = o.start[j]..o.start[j + 1];
            mass[j] = r.clone().map(|k| self.v[k] * pair[k]).exact_sum();
            let vol: f64 = self.v[r].iter().copied().exact_sum();
            new[j] = mass[j] / vol;
        }
        self.rho = Some(LevelDensity {
            old: rho.to_vec(),
            pair,
            mass,
            new,
        });
        limited
    }

    /// The density of the new cells (after [`set_density`](Self::set_density)).
    pub fn density(&self) -> Option<&[f64]> {
        self.rho.as_ref().map(|r| r.new.as_slice())
    }

    /// A quantity per unit mass (a velocity component, a scalar, k, ε):
    /// its conserved density ρφ is handed over, φ_j = (ρφ)_j / ρ_j. With a
    /// constant density the quantity per unit volume. Returns the new
    /// values and the cells the limiter cut.
    pub fn per_mass(&self, phi: &[f64]) -> (Vec<f64>, usize) {
        self.component(phi, 0.0)
    }

    /// [`per_mass`](Self::per_mass) for a component of a vector whose
    /// largest component is `size`: differences below round-off of that
    /// size are not gradients for the limiter to cut (the cross components
    /// of a uniform stream).
    pub fn component(&self, phi: &[f64], size: f64) -> (Vec<f64>, usize) {
        let o = self.o;
        let scale: Option<Vec<f64>> = self.rho.as_ref().map(|r| {
            (0..self.v.len())
                .map(|k| r.old[o.col[k] as usize] / r.pair[k])
                .collect()
        });
        let (inc, limited) = self.increments(phi, scale.as_deref(), size);
        let new = (0..o.n_new)
            .map(|j| {
                if o.same[j] != ROW {
                    return phi[o.same[j] as usize];
                }
                let r = o.start[j]..o.start[j + 1];
                match &self.rho {
                    Some(d) => {
                        let s: f64 = r
                            .map(|k| {
                                let i = o.col[k] as usize;
                                self.v[k] * (d.pair[k] * phi[i] + d.old[i] * inc[k])
                            })
                            .exact_sum();
                        s / d.mass[j]
                    }
                    None => {
                        let s: f64 = r
                            .clone()
                            .map(|k| self.v[k] * (phi[o.col[k] as usize] + inc[k]))
                            .exact_sum();
                        s / self.v[r].iter().copied().exact_sum()
                    }
                }
            })
            .collect();
        (new, limited)
    }

    /// The temperature of a variable density: the product ρT of the old
    /// cells is averaged without a gradient and divided by the new density
    /// (for an ideal gas ρT is the thermodynamic pressure, the same
    /// everywhere, so the new cells satisfy the equation of state). With a
    /// constant density a quantity per unit volume.
    pub fn temperature(&self, t: &[f64]) -> Vec<f64> {
        let o = self.o;
        let Some(d) = &self.rho else {
            return self.per_mass(t).0;
        };
        (0..o.n_new)
            .map(|j| {
                if o.same[j] != ROW {
                    return t[o.same[j] as usize];
                }
                let s: f64 = (o.start[j]..o.start[j + 1])
                    .map(|k| {
                        let i = o.col[k] as usize;
                        self.v[k] * d.old[i] * t[i]
                    })
                    .exact_sum();
                s / d.mass[j]
            })
            .collect()
    }

    /// A quantity that is not conserved (the pressure, ν_t): the volume
    /// average of its limited linear reconstruction.
    pub fn per_volume(&self, q: &[f64]) -> Vec<f64> {
        let o = self.o;
        let (inc, _) = self.increments(q, None, 0.0);
        (0..o.n_new)
            .map(|j| {
                if o.same[j] != ROW {
                    return q[o.same[j] as usize];
                }
                let r = o.start[j]..o.start[j + 1];
                let s: f64 = r
                    .clone()
                    .map(|k| self.v[k] * (q[o.col[k] as usize] + inc[k]))
                    .exact_sum();
                s / self.v[r].iter().copied().exact_sum()
            })
            .collect()
    }

    /// The plain volume average (a limiter value, 0 to 1).
    pub fn mean(&self, q: &[f64]) -> Vec<f64> {
        let o = self.o;
        (0..o.n_new)
            .map(|j| {
                if o.same[j] != ROW {
                    return q[o.same[j] as usize];
                }
                let r = o.start[j]..o.start[j + 1];
                let s: f64 = r
                    .clone()
                    .map(|k| self.v[k] * q[o.col[k] as usize])
                    .exact_sum();
                s / self.v[r].iter().copied().exact_sum()
            })
            .collect()
    }
}

/// The mesh of epoch `k` of a bundle with its nodes at the angle `theta`,
/// on the host: x = x₀ + Σ_b w_b d_b(θ).
pub fn placed(
    bundle: &crate::bundle::Bundle,
    k: usize,
    em: &crate::bundle::EpochMesh,
    theta: f64,
) -> (Mesh, Geometry) {
    let d = bundle.displacements(k, theta);
    let mut mesh = em.mesh.clone();
    for (i, x) in mesh.points.iter_mut().enumerate() {
        for (w, db) in em.weights.iter().zip(&d) {
            for a in 0..3 {
                x[a] += w[i] * db[a];
            }
        }
    }
    let geo = Geometry::compute(&mesh);
    (mesh, geo)
}

/// The closure of the transfer file of event `ev` of a bundle against its
/// two epoch meshes at the angle of the event, with the number of new
/// cells that have a row and of overlaps (what `foehn motion replay`
/// checks without a flow). `None` when the event names a transfer file
/// that is not in the bundle directory; a file that is there and is no
/// transfer between these two meshes, or closes worse than `limit` (as
/// in a run; infinite: the measures are only reported), is an error
/// (MOV009).
pub fn event_closure(
    bundle: &crate::bundle::Bundle,
    ev: usize,
    limit: f64,
) -> Result<Option<(Closure, usize, usize)>> {
    let event = &bundle.index.events[ev];
    match &event.transfer {
        Some(rel) if bundle.dir.join(rel).is_file() => {}
        _ => return Ok(None),
    }
    let transfer = bundle.read_transfer(ev)?;
    let (from, to) = (bundle.read_epoch(event.from)?, bundle.read_epoch(event.to)?);
    let old = placed(bundle, event.from, &from, event.theta);
    let new = placed(bundle, event.to, &to, event.theta);
    let o = Overlap::new(&transfer, (&old.0, &old.1), (&new.0, &new.1), limit)?;
    let (rows, pairs) = o.size();
    Ok(Some((o.closure, rows, pairs)))
}

/// The faces of the new mesh that are faces of the old one: both cells of
/// an interior face are identity cells that share one face in the old mesh
/// too. Per new face the old face and whether its direction is reversed.
fn kept_faces(o: &Overlap, old: &Mesh, new: &Mesh) -> Vec<Option<(usize, bool)>> {
    let mut between: HashMap<(u32, u32), Option<usize>> = HashMap::new();
    for f in 0..old.n_interior_faces() {
        let (a, b) = (old.owner[f], old.neighbour[f]);
        // two cells with two faces between them: none is kept
        between
            .entry((a.min(b), a.max(b)))
            .and_modify(|e| *e = None)
            .or_insert(Some(f));
    }
    let ni = new.n_interior_faces();
    (0..new.n_faces())
        .map(|f| {
            if f >= ni {
                return None;
            }
            let (p, n) = (new.owner[f] as usize, new.neighbour[f] as usize);
            if p >= o.n_new || n >= o.n_new || o.same[p] == ROW || o.same[n] == ROW {
                return None;
            }
            let (a, b) = (o.same[p], o.same[n]);
            let g = (*between.get(&(a.min(b), a.max(b)))?)?;
            Some((g, old.owner[g] != a))
        })
        .collect()
}

/// The record of one event of a run (`events.csv`, `result.json`).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct EventRecord {
    /// Number of the event in the bundle.
    pub event: usize,
    /// The time step after which it happened and its time (s).
    pub step: usize,
    /// See `step`.
    pub time: f64,
    /// The crank angle of the event (degrees, counted on from the start
    /// angle of the run).
    pub crank_angle: f64,
    /// The epoch the run left and the one it entered.
    pub from: usize,
    /// See `from`.
    pub to: usize,
    /// The cells of the two meshes.
    pub cells_from: usize,
    /// See `cells_from`.
    pub cells_to: usize,
    /// New cells with a row (the others are identity cells) and the
    /// overlaps of these rows.
    pub rows: usize,
    /// See `rows`.
    pub pairs: usize,
    /// The closure of the transfer against the two meshes.
    pub closure: Closure,
    /// The time levels handed over: 2 (the current one and the one
    /// before; the time scheme goes on at second order) or 1 (the next
    /// step is a first step).
    pub levels: usize,
    /// Old cells whose velocity gradient the limiter cut (the largest
    /// count of the three components), and whose density gradient.
    pub limited_velocity: usize,
    /// See `limited_velocity`.
    pub limited_density: usize,
    /// Faces of the new mesh that kept their flux (between identity
    /// cells), and all its interior faces.
    pub faces_kept: usize,
    /// See `faces_kept`.
    pub faces: usize,
    /// The volume of the domain on the two meshes (m³).
    pub volume: [f64; 2],
    /// The mass in the domain before and after (kg).
    pub mass: [f64; 2],
    /// The momentum in the domain before and after (kg m/s).
    pub momentum: [[f64; 3]; 2],
    /// The kinetic energy in the domain before and after (J): what the
    /// averaging of the transfer takes is a numerical dissipation.
    pub kinetic_energy: [f64; 2],
    /// Σ ρ φ V of every scalar before and after, in name order.
    pub scalars: Vec<(String, [f64; 2])>,
    /// The thermodynamic pressure of a closed volume before and after
    /// (Pa).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub p0: Option<[f64; 2]>,
    /// The largest difference of a cell between its net outflow Σ_f ṁ_f
    /// and the one it had on the old mesh, before the pressure correction
    /// of the fluxes and after it (kg/s), and its CG iterations.
    pub continuity: [f64; 2],
    /// See `continuity`.
    pub repair_iterations: usize,
    /// The largest change that this correction made to a flux that was
    /// kept (kg/s), and Σ |ṁ_f| over the boundary faces as the scale of
    /// it and of `continuity`.
    #[serde(default)]
    pub kept_flux_change: f64,
    /// See `kept_flux_change`.
    #[serde(default)]
    pub boundary_flow: f64,
    /// The seals that the event closed and opened (engine stage EN2).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub seals_closed: Vec<String>,
    /// See `seals_closed`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub seals_opened: Vec<String>,
    /// The regions of the domain before and after an event with a seal.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub regions_before: Vec<RegionState>,
    /// See `regions_before`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub regions_after: Vec<RegionState>,
    /// The largest relative pressure difference of the regions that the
    /// event joined, equalised within it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure_jump: Option<f64>,
    /// The total energy ∫ ρ(h_s + ½|u|²) − p dV in the domain before and
    /// after (J; the all-speed form).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub total_energy: Option<[f64; 2]>,
}

/// A connected region of the domain at an event (engine stage EN2).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct RegionState {
    /// Its name ([`crate::seals::Region`]).
    pub name: String,
    /// It has no inlet and no outlet.
    pub closed: bool,
    /// Its volume (m³).
    pub volume: f64,
    /// Its mass (kg).
    pub mass: f64,
    /// Its thermodynamic pressure (Pa; only with a variable density).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub p0: Option<f64>,
}

/// The states of the regions `r` of a mesh with the cell densities `rho`
/// and volumes `vol`.
fn region_states(
    r: &crate::seals::Regions,
    rho: &dyn Fn(usize) -> f64,
    vol: &[f64],
    p0: Option<&[f64]>,
) -> Vec<RegionState> {
    (r.list.iter().enumerate())
        .map(|(k, x)| {
            let sum = |w: &dyn Fn(usize) -> f64| {
                (0..r.of_cell.len())
                    .filter(|&c| r.of_cell[c] as usize == k)
                    .map(|c| w(c) * vol[c])
                    .exact_sum()
            };
            RegionState {
                name: x.name.clone(),
                closed: !x.open,
                volume: sum(&|_| 1.0),
                mass: sum(rho),
                p0: p0.map(|p| p[k]),
            }
        })
        .collect()
}

impl EventRecord {
    /// The header of `events.csv`.
    pub fn csv_header(scalars: &[String]) -> String {
        let mut h = String::from(
            "event,step,time,crank_angle,from,to,cells_from,cells_to,rows,pairs,closure_rows,\
             closure_columns,closure_moments,closure_identity,levels,limited_velocity,\
             limited_density,faces_kept,faces,volume_before,volume_after,mass_before,mass_after,\
             momentum_x_before,momentum_x_after,momentum_y_before,momentum_y_after,\
             momentum_z_before,momentum_z_after,kinetic_before,kinetic_after",
        );
        for s in scalars {
            h.push_str(&format!(",{s}_before,{s}_after"));
        }
        h.push_str(
            ",p0_before,p0_after,continuity_before,continuity_after,repair_iterations,\
             kept_flux_change,boundary_flow,seals_closed,seals_opened,total_energy_before,\
             total_energy_after",
        );
        h
    }

    /// The row of `events.csv`.
    pub fn csv_row(&self) -> String {
        let c = &self.closure;
        let mut r = format!(
            "{},{},{:e},{:.9},{},{},{},{},{},{},{:e},{:e},{:e},{:e},{},{},{},{},{},{:e},{:e},{:e},\
             {:e}",
            self.event,
            self.step,
            self.time,
            self.crank_angle,
            self.from,
            self.to,
            self.cells_from,
            self.cells_to,
            self.rows,
            self.pairs,
            c.rows,
            c.columns,
            c.moments,
            c.identity,
            self.levels,
            self.limited_velocity,
            self.limited_density,
            self.faces_kept,
            self.faces,
            self.volume[0],
            self.volume[1],
            self.mass[0],
            self.mass[1],
        );
        for d in 0..3 {
            r.push_str(&format!(
                ",{:e},{:e}",
                self.momentum[0][d], self.momentum[1][d]
            ));
        }
        r.push_str(&format!(
            ",{:e},{:e}",
            self.kinetic_energy[0], self.kinetic_energy[1]
        ));
        for (_, v) in &self.scalars {
            r.push_str(&format!(",{:e},{:e}", v[0], v[1]));
        }
        match self.p0 {
            Some(p) => r.push_str(&format!(",{:e},{:e}", p[0], p[1])),
            None => r.push_str(",,"),
        }
        r.push_str(&format!(
            ",{:e},{:e},{},{:e},{:e},{},{}",
            self.continuity[0],
            self.continuity[1],
            self.repair_iterations,
            self.kept_flux_change,
            self.boundary_flow,
            self.seals_closed.join(" "),
            self.seals_opened.join(" "),
        ));
        match self.total_energy {
            Some(e) => r.push_str(&format!(",{:e},{:e}", e[0], e[1])),
            None => r.push_str(",,"),
        }
        r
    }

    /// One line for the log.
    pub fn log_line(&self) -> String {
        let rel = |a: f64, b: f64| {
            if a == 0.0 { b - a } else { (b - a) / a.abs() }
        };
        format!(
            "event {} at {:.4} degrees (step {}, t = {:.6e} s): epoch {} with {} cells to epoch \
             {} with {} cells; {} cells with {} overlaps handed over, the others kept; {} time \
             level{}; closure {:.1e}; mass {:+.1e}, kinetic energy {:+.2e} (relative)",
            self.event,
            self.crank_angle,
            self.step,
            self.time,
            self.from,
            self.cells_from,
            self.to,
            self.cells_to,
            self.rows,
            self.pairs,
            self.levels,
            if self.levels == 1 { "" } else { "s" },
            self.closure.worst(),
            rel(self.mass[0], self.mass[1]),
            rel(self.kinetic_energy[0], self.kinetic_energy[1]),
        )
    }

    /// The lines of the seals and the regions for the log (none for an
    /// event without a seal).
    pub fn seal_lines(&self) -> Vec<String> {
        let mut what = Vec::new();
        if !self.seals_closed.is_empty() {
            what.push(format!("{} closed", self.seals_closed.join(", ")));
        }
        if !self.seals_opened.is_empty() {
            what.push(format!("{} opened", self.seals_opened.join(", ")));
        }
        if what.is_empty() {
            return Vec::new();
        }
        let list = |v: &[RegionState]| {
            (v.iter())
                .map(|r| {
                    let p = r.p0.map_or(String::new(), |p| format!(", p0 {p:.1} Pa"));
                    format!(
                        "{} ({}, {:.4e} m3, {:.4e} kg{p})",
                        r.name,
                        if r.closed { "closed" } else { "open" },
                        r.volume,
                        r.mass
                    )
                })
                .collect::<Vec<_>>()
                .join("; ")
        };
        let mut out = vec![
            format!("event {}: {}", self.event, what.join(", ")),
            format!("  before: {}", list(&self.regions_before)),
            format!("  after:  {}", list(&self.regions_after)),
        ];
        if let Some(j) = self.pressure_jump.filter(|j| *j > 0.0) {
            out.push(format!(
                "  pressure difference equalised within the event: {:.3} %",
                100.0 * j
            ));
        }
        out
    }

    /// The line of the flux repair for the log.
    pub fn repair_line(&self) -> String {
        if let Some([a, b]) = self.total_energy {
            return format!(
                "event {}: {} of {} interior faces kept their flux; the others start from the \
                 interpolated velocity; total energy {:+.1e} (relative)",
                self.event,
                self.faces_kept,
                self.faces,
                (b - a) / a.abs().max(f64::MIN_POSITIVE),
            );
        }
        format!(
            "event {}: {} of {} interior faces kept their flux; the others start from the \
             interpolated velocity, and one pressure correction gave every cell the net \
             outflow it had on the old mesh: largest difference from {:.1e} to {:.1e} kg/s ({} \
             CG iterations), largest change of a kept flux {:.1e} kg/s, boundary flow {:.1e} \
             kg/s",
            self.event,
            self.faces_kept,
            self.faces,
            self.continuity[0],
            self.continuity[1],
            self.repair_iterations,
            self.kept_flux_change,
            self.boundary_flow,
        )
    }
}

/// The bound of the closure measures of a transfer when the certificate
/// of the bundle names none (`certificate.limits.closure`).
pub const CLOSURE_LIMIT: f64 = 1e-10;

/// What the hand-over between two epoch meshes does not carry (engine
/// stage EN1), when `case` has it: state per cell that is not in a
/// restart file, or sums over the run that belong to one mesh.
pub fn not_carried(case: &crate::case::FlowCase) -> Option<&'static str> {
    if case.output.statistics.is_some() {
        Some("statistics of the run ([output.statistics])")
    } else if !case.vof.is_empty() {
        Some("a volume-of-fluid interface ([[vof]])")
    } else if !case.two_fluid.is_empty() {
        Some("a two-fluid model ([[two_fluid]])")
    } else if case.chemistry.is_some() {
        Some("chemistry in the cells ([chemistry])")
    } else if case.fog.is_some() {
        Some("fog ([fog])")
    } else if crate::compressible::wanted(case) {
        crate::compressible::not_carried(case)
    } else if case
        .energy
        .as_ref()
        .is_some_and(|e| e.acceleration.is_some() || e.cycle.is_some() || e.frozen_flow.is_some())
    {
        Some("a time-saving loop of the energy equation ([energy])")
    } else {
        None
    }
}

/// Writes `events.csv` in `out`: a row per hand-over of the run (D75: the
/// units of the columns in the comment lines).
pub fn write_events(out: &std::path::Path, events: &[EventRecord]) -> Result<()> {
    let names: Vec<String> = events
        .first()
        .map(|e| e.scalars.iter().map(|(n, _)| n.clone()).collect())
        .unwrap_or_default();
    let head = EventRecord::csv_header(&names);
    // (the case name is not known here: the bundle's events)
    let mut text = crate::csvhead::Header::new("events", "", &head)
        .solve(crate::csvhead::Solve::Transient)
        .value(
            "about",
            crate::csvhead::toml_str(
                "hand-overs between the epoch meshes of a motion bundle (engine stage EN1)",
            ),
        )
        .text();
    for e in events {
        text.push_str(&e.csv_row());
        text.push('\n');
    }
    let path = out.join("events.csv");
    std::fs::write(&path, text).map_err(|e| anyhow::anyhow!("writing {}: {e}", path.display()))
}

/// What [`hand_over`] takes besides the state.
pub struct Event<'a> {
    /// The transfer file of the event.
    pub transfer: &'a Transfer,
    /// The mesh the run leaves, at the angle of the event.
    pub old: (&'a Mesh, &'a Geometry),
    /// The mesh it enters, at the same angle.
    pub new: (&'a Mesh, &'a Geometry),
    /// The cell volumes of the level before on the old mesh.
    pub old_volume_before: Option<&'a [f64]>,
    /// The nodes and the volumes of the new mesh: its second volume level
    /// and its sweep are those of the step back that the flux repair uses.
    pub new_geometry: RestartGeometry,
    /// That step back is the last step of the run: the level before
    /// exists on both meshes and is handed over.
    pub level_before: bool,
    /// The largest closure measure accepted.
    pub closure_limit: f64,
    /// The density of the fluid (kg/m³) when it is constant.
    pub rho: f64,
    /// The name of the scalar that is the temperature of a variable
    /// density.
    pub temperature: Option<&'a str>,
    /// The regions of the two meshes of a bundle whose valves close
    /// (engine stage EN2; `None` without seals).
    pub seals: Option<Seals<'a>>,
    /// The gas of the all-speed form (`None` in the other forms).
    pub gas: Option<IdealGas>,
}

/// The gas of the all-speed form at an event: an ideal gas, or a
/// stiffened gas, which is one at the pressure p + π.
#[derive(Debug, Clone)]
pub struct IdealGas {
    /// The operating pressure, with the π of a stiffened gas (Pa).
    pub p_op: f64,
    /// The specific gas constant (J/(kg K)).
    pub r: f64,
    /// h_s(T) of its specific heat.
    pub enthalpy: crate::energy::Enthalpy,
}

/// Pressure (relative to the operating pressure), temperature and ½|u|² of
/// one time level on the new mesh.
struct GasLevel {
    p: Vec<f64>,
    t: Vec<f64>,
    k: Vec<f64>,
}

/// ½|u|² of the first `n` cells.
fn kinetic(u: [&[f64]; 3], n: usize) -> Vec<f64> {
    (0..n)
        .map(|c| 0.5 * (u[0][c].powi(2) + u[1][c].powi(2) + u[2][c].powi(2)))
        .collect()
}

impl IdealGas {
    /// The gas of `case` (`None` without the all-speed form).
    pub fn of(case: &crate::case::FlowCase) -> Result<Option<Self>> {
        if !crate::compressible::wanted(case) {
            return Ok(None);
        }
        let (curve, _) = crate::density::fluid_curve(case)?;
        let pm_over_r = curve
            .ideal_gas()
            .context("the hand-over of the all-speed form needs an ideal gas")?;
        let p_op = case.fluid.conditions().pressure + curve.stiffness();
        let cp = crate::energy::fluid(case, &case.env()?)?.cp;
        Ok(Some(Self {
            p_op,
            r: p_op / pm_over_r,
            enthalpy: crate::energy::Enthalpy::of(&cp),
        }))
    }

    /// The total energy per volume ρ(h_s + k) − p (J/m³) of a cell with
    /// the pressure `p` relative to the operating pressure.
    fn energy(&self, rho: f64, p: f64, t: f64, k: f64) -> f64 {
        rho * (self.enthalpy.at(t) + k) - (self.p_op + p)
    }

    /// The internal energy e = h_s − R T (J/kg) and c_v at `t`.
    fn internal(&self, t: f64) -> (f64, f64) {
        const D: f64 = 0.5;
        let cp = (self.enthalpy.at(t + D) - self.enthalpy.at(t - D)) / (2.0 * D);
        (self.enthalpy.at(t) - self.r * t, cp - self.r)
    }

    /// The gas of a level on the new mesh from `[p, T, ½|u|²]` of the old
    /// cells, the densities of `lv` and the velocity `u` of the new cells.
    ///
    /// The mass and the total energy ρ(e + ½|u|²) of the level are those of
    /// the old mesh. The pressure is averaged over the volume: with a
    /// constant c_v it is the internal energy per volume, times γ − 1, so a
    /// uniform pressure stays uniform whatever the temperature does. What
    /// is left of e, the curvature of e(T) with a c_p that depends on T, is
    /// averaged per unit mass, and so is ½|u|²: the kinetic energy that the
    /// averaging of the momentum takes becomes heat in its cell. T follows
    /// from the energy and p from the equation of state.
    fn level(&self, lv: &Level<'_>, [p, t, k]: [&[f64]; 3], u: [&[f64]; 3]) -> Result<GasLevel> {
        let o = lv.o;
        let rho = lv.density().context("a level without its density")?;
        let mut out = GasLevel {
            p: lv.per_volume(&p[..o.n_old]),
            t: vec![0.0; o.n_new],
            k: kinetic(u, o.n_new),
        };
        let k_mean = lv.per_mass(&k[..o.n_old]).0;
        // e = e₀ + c_v0 (T − T₀) + δe(T), T₀ the mean temperature
        let t0 = t[..o.n_old].iter().copied().exact_sum() / o.n_old as f64;
        let (e0, cv0) = self.internal(t0);
        let constant = self.enthalpy.is_constant();
        let rest = |t: f64| self.internal(t).0 - e0 - cv0 * (t - t0);
        let rest_mean = if constant {
            None
        } else {
            let of_old: Vec<f64> = t[..o.n_old].iter().map(|&t| rest(t)).collect();
            Some(lv.per_mass(&of_old).0)
        };
        for j in 0..o.n_new {
            if o.same[j] != ROW {
                let i = o.same[j] as usize;
                (out.p[j], out.t[j], out.k[j]) = (p[i], t[i], k[i]);
                continue;
            }
            let heat = k_mean[j] - out.k[j];
            let of_p = |p: f64| (self.p_op + p) / (rho[j] * self.r);
            match &rest_mean {
                None => {
                    out.p[j] += self.r / cv0 * rho[j] * heat;
                    out.t[j] = of_p(out.p[j]);
                }
                Some(d) => {
                    // c_v0 (T − T₀) + δe(T) = the energy without e₀
                    let want = cv0 * (of_p(out.p[j]) - t0) + d[j] + heat;
                    let mut x = of_p(out.p[j]);
                    for _ in 0..50 {
                        let (e, cv) = self.internal(x);
                        let dx = (want - (e - e0)) / cv;
                        x += dx;
                        if dx.abs() <= 1e-13 * x.abs() {
                            break;
                        }
                    }
                    out.t[j] = x;
                    out.p[j] = rho[j] * self.r * x - self.p_op;
                }
            }
            if !(out.t[j] > 0.0 && out.t[j].is_finite()) {
                return Err(transfer_error(format!(
                    "cell {j} of the new mesh gets the temperature {} K from the energy of the \
                     old cells",
                    out.t[j]
                )));
            }
        }
        Ok(out)
    }
}

/// The values `v` per boundary face of the old mesh as area means per
/// patch on the faces of the new mesh; 0 on a patch that the old mesh has
/// not.
fn patch_means(v: &[f64], old: (&Mesh, &Geometry), new: (&Mesh, &Geometry)) -> Vec<f64> {
    let ((mo, go), (mn, _)) = (old, new);
    let mut out = vec![0.0; mn.n_faces() - mn.n_interior_faces()];
    let (no, nn) = (mo.n_interior_faces(), mn.n_interior_faces());
    for b in &mn.boundaries {
        let Some(a) = mo.boundaries.iter().find(|a| a.name == b.name) else {
            continue;
        };
        let area = |f: usize| {
            let s = go.face_area[f];
            (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
        };
        let sum = a.range().map(area).exact_sum();
        if sum > 0.0 {
            let m = a.range().map(|f| area(f) * v[f - no]).exact_sum() / sum;
            for f in b.range() {
                out[f - nn] = m;
            }
        }
    }
    out
}

/// The seals and regions of an event.
pub struct Seals<'a> {
    /// The event of the bundle.
    pub event: &'a crate::bundle::Event,
    /// The regions of the old mesh.
    pub old: crate::seals::Regions,
    /// Those of the new mesh.
    pub new: crate::seals::Regions,
    /// The thermodynamic pressure of an open region (Pa).
    pub operating_pressure: f64,
    /// `[engine] max_pressure_jump`.
    pub max_jump: f64,
}

/// What the fluxes of the new mesh are repaired to
/// (`Flow::finish_hand_over`): the continuity that the fluxes of the old
/// mesh had, cell by cell.
#[derive(Debug, Clone, Default)]
pub struct RepairTarget {
    /// The net outflow Σ_f ±ṁ_f of every cell of the new mesh (kg/s): that
    /// of the old cells through the overlaps. With a constant density it
    /// is the continuity residual the run stopped its last step at; with
    /// a variable density it is −∫ ∂ρ/∂t dV of the last step, which does
    /// not depend on the mesh.
    pub outflow: Vec<f64>,
    /// The mass flow out of the domain through every boundary of the old
    /// mesh (kg/s), by name.
    pub boundaries: Vec<(String, f64)>,
}

/// Sums over the cells of a mesh.
fn total(v: &[f64], w: impl Fn(usize) -> f64) -> f64 {
    v.iter().enumerate().map(|(c, x)| x * w(c)).exact_sum()
}

/// The state `r` of a run on the old mesh of an event (whole mesh, with
/// its geometry levels) on the new one: every cell field and the level
/// before through the overlaps, the faces between identity cells with
/// their fluxes. What only a solver on the new mesh can give is left for
/// `Flow::finish_hand_over`: the fluxes of the other faces (stored as
/// NaN), boundary values, gradients and limiters (stored as zeros).
pub fn hand_over(r: Restart, ev: &Event<'_>) -> Result<(Restart, EventRecord, RepairTarget)> {
    let Restart {
        case,
        cell_id: _,
        face_id: _,
        state,
        iteration,
        amg_setups,
        amg_matrix: _,
        sweep: _,
        transient,
        geometry,
        spray,
        nuclei,
        cht,
        density,
        all_speed,
        two_fluid: _,
        vof: _,
        les_dynamic: _,
        les_k: _,
        multigrid: _,
    } = r;
    let refuse = |what: &str| {
        diag::err(
            Diagnostic::new(
                diag::MOTION_BUNDLE_RANGE,
                format!(
                    "the run reaches event {} of the motion bundle at {} degrees with {what}, \
                     which the hand-over to the next epoch mesh (engine stage EN1) does not \
                     carry yet",
                    ev.transfer.event, ev.transfer.theta
                ),
            )
            .key("mesh_motion.bundle"),
        )
    };
    if spray.is_some() {
        return Err(refuse("a spray"));
    }
    if nuclei.is_some() {
        return Err(refuse("nuclei of cavitation"));
    }
    if cht.is_some() {
        return Err(refuse("solid regions"));
    }
    if !state.periodic_force.is_empty() {
        return Err(refuse("periodic boundaries"));
    }
    let Some((old_levels, mut clock, dt_next, scheme)) = transient else {
        return Err(refuse("a steady state"));
    };
    let (mo, go) = ev.old;
    let (mn, gn) = ev.new;
    let (nc_o, nc_n) = (mo.n_cells, mn.n_cells);
    let o = Overlap::new(ev.transfer, ev.old, ev.new, ev.closure_limit)?;

    // the regions of a bundle whose valves close: the pressure of each
    // (engine stage EN2)
    let seals = ev.seals.as_ref();
    let changed = seals.is_some_and(|s| s.event.changes_seals());
    // the all-speed form: the pressure of every cell is that of its gas, so
    // no region has a level of its own and nothing is equalised: what
    // stands behind a valve that opens flows out in the steps that follow
    let gas = ev.gas.as_ref();
    anyhow::ensure!(
        gas.is_some() == all_speed.is_some(),
        "the state at the event is not that of the density form of the case"
    );
    if let Some(s) = seals {
        let (closes, opens) = (
            !s.event.seals_closed.is_empty(),
            !s.event.seals_opened.is_empty(),
        );
        if crate::seals::leaks(&o, &s.old, &s.new, closes, opens) {
            return Err(transfer_error(format!(
                "the transfer file of event {} joins cells on the two sides of a closed seal: \
                 the valve would leak in the hand-over",
                ev.transfer.event
            )));
        }
    }
    let p_regions: Option<Vec<f64>> = match (seals.filter(|_| gas.is_none()), density.as_ref()) {
        (Some(s), Some(d)) => {
            let mut own = d.parts.iter().map(|p| p[1]);
            Some(
                (s.old.list.iter())
                    .map(|r| {
                        if r.open {
                            Some(s.operating_pressure)
                        } else {
                            own.next()
                        }
                    })
                    .collect::<Option<Vec<f64>>>()
                    .ok_or_else(|| anyhow::anyhow!("a closed region without its pressure"))?,
            )
        }
        _ => None,
    };
    let equal = match (seals, &p_regions) {
        (Some(s), Some(p)) if changed => {
            let e = crate::seals::equalise(
                &o,
                (&s.old, &s.new),
                p,
                s.operating_pressure,
                &go.cell_volume[..nc_o],
            );
            crate::seals::check_jump(ev.transfer.event, ev.transfer.theta, &e, s.max_jump)?;
            Some(e)
        }
        _ => None,
    };

    // the level before: its volumes on both meshes (it belongs to other
    // walls when a seal closes or opens)
    let vol_before = match (
        ev.old_volume_before,
        ev.new_geometry.volumes.get(1),
        clock.levels >= 1
            && ev.level_before
            && !changed
            && all_speed.as_ref().is_none_or(|a| a.old.is_some()),
    ) {
        (Some(a), Some(b), true) => Some((a, b.as_slice())),
        _ => None,
    };
    let now = o.level(None).expect("the overlaps of the event");
    let before = vol_before.and_then(|v| o.level(Some(v)));
    let mut now = now;
    let mut before = before;

    // the density of the two levels
    let variable = density.as_ref();
    let mut limited_density = 0;
    if let Some(d) = variable {
        limited_density = now.set_density(&d.rho[..nc_o]);
        match (&mut before, d.old.first()) {
            (Some(b), Some(r1)) => {
                b.set_density(&r1[..nc_o]);
            }
            (b, _) => *b = None,
        }
    }
    let levels = if before.is_some() { 2 } else { 1 };
    let rho_o = |c: usize| variable.map_or(ev.rho, |d| d.rho[c]);
    let rho_n: Vec<f64> = match now.density() {
        Some(r) => r.to_vec(),
        None => vec![ev.rho; nc_n],
    };

    // the cell fields of the current level
    let mut limited_velocity = 0;
    let mut vel = |lv: &Level<'_>, u: [&[f64]; 3]| -> Soa3 {
        let mut out = [Vec::new(), Vec::new(), Vec::new()];
        let size = u
            .iter()
            .flat_map(|c| c.iter())
            .fold(0.0_f64, |a, x| a.max(x.abs()));
        for (d, c) in u.iter().enumerate() {
            let (v, n) = lv.component(c, size);
            limited_velocity = limited_velocity.max(n);
            out[d] = v;
        }
        let [x, y, z] = out;
        Soa3 { x, y, z }
    };
    let u = vel(&now, [&state.u.x, &state.u.y, &state.u.z]);
    let u_old = match &before {
        Some(b) => {
            let v = vel(
                b,
                [
                    &old_levels.u_old[0],
                    &old_levels.u_old[1],
                    &old_levels.u_old[2],
                ],
            );
            [v.x, v.y, v.z]
        }
        None => [u.x.clone(), u.y.clone(), u.z.clone()],
    };
    let mut p = now.per_volume(&state.p);
    // a valve that closes: from here on the level of the region is its p₀,
    // and the flow through the closing gap must not leave its pressure
    // difference on top of it
    if let (Some(s), true, Some(_), None) = (seals, changed, variable, gas) {
        for (k, _) in (s.new.list.iter().enumerate()).filter(|(_, r)| !r.open) {
            let of = |c: usize| s.new.of_cell[c] == k as u32;
            let cells = || (0..nc_n).filter(|&c| of(c));
            let volume = cells().map(|c| gn.cell_volume[c]).exact_sum();
            let level = cells().map(|c| gn.cell_volume[c] * p[c]).exact_sum() / volume;
            for (c, x) in p.iter_mut().enumerate() {
                if of(c) {
                    *x -= level;
                }
            }
        }
    }
    // the all-speed form: pressure and temperature of the two levels from
    // the mass, the energy and the equation of state
    let of_t = |old: bool| {
        (state.scalars.iter())
            .find(|s| ev.temperature == Some(s.name.as_str()))
            .and_then(|s| if old { s.old.as_ref() } else { Some(&s.phi) })
    };
    let mut gas_now = None;
    let mut gas_before = None;
    if let Some(g) = gas {
        let t = of_t(false).context("the all-speed form without its temperature")?;
        let k = kinetic([&state.u.x, &state.u.y, &state.u.z], nc_o);
        gas_now = Some(g.level(&now, [&state.p, t, &k], [&u.x, &u.y, &u.z])?);
        if let (Some(b), Some([p1, k1])) =
            (&before, all_speed.as_ref().and_then(|a| a.old.as_ref()))
        {
            let t = of_t(true).context("the all-speed form without the temperature before")?;
            gas_before = Some(g.level(b, [p1, t, k1], [&u_old[0], &u_old[1], &u_old[2]])?);
        }
    }
    if let Some(g) = &gas_now {
        p.clone_from(&g.p);
    }
    let zeros_c = || vec![0.0; nc_n];
    let nf_n = mn.n_faces();
    let nb_n = nf_n - mn.n_interior_faces();
    let zeros_b = || vec![0.0; nb_n];
    let zero3 = |n: usize| Soa3 {
        x: vec![0.0; n],
        y: vec![0.0; n],
        z: vec![0.0; n],
    };
    let mut scalar_sums = Vec::new();
    let scalars: Vec<ScalarState> = state
        .scalars
        .iter()
        .map(|s| {
            let is_t = ev.temperature == Some(s.name.as_str());
            let phi = if let (true, Some(g)) = (is_t, &gas_now) {
                g.t.clone()
            } else if let (true, Some(e)) = (is_t, &equal) {
                // (every cell keeps its density when the pressures of two
                // regions equalise)
                let t: Vec<f64> = s.phi.iter().zip(&e.factor).map(|(t, f)| t * f).collect();
                now.temperature(&t)
            } else if is_t {
                now.temperature(&s.phi)
            } else {
                now.per_mass(&s.phi).0
            };
            let old = s.old.as_ref().map(|q| match &before {
                Some(_) if is_t && gas_before.is_some() => {
                    gas_before.as_ref().map_or_else(Vec::new, |g| g.t.clone())
                }
                Some(b) if is_t => b.temperature(q),
                Some(b) => b.per_mass(q).0,
                None => phi.clone(),
            });
            scalar_sums.push((
                s.name.clone(),
                [
                    total(&s.phi[..nc_o], |c| rho_o(c) * go.cell_volume[c]),
                    total(&phi, |c| rho_n[c] * gn.cell_volume[c]),
                ],
            ));
            ScalarState {
                name: s.name.clone(),
                phi,
                old,
                psi: s.psi.as_ref().map(|q| now.mean(q)),
                wall: None,
            }
        })
        .collect();
    let turbulence = state.turbulence.as_ref().map(|t| {
        let level_old = |q: &Option<Vec<f64>>, cur: &Vec<f64>| -> Option<Vec<f64>> {
            q.as_ref().map(|q| match &before {
                Some(b) => b.per_mass(q).0,
                None => cur.clone(),
            })
        };
        let k = now.per_mass(&t.k).0;
        let omega = now.per_mass(&t.omega).0;
        TurbState {
            epsilon: t.epsilon,
            k_old: level_old(&t.k_old, &k),
            omega_old: level_old(&t.omega_old, &omega),
            k,
            omega,
            nu_t: now.per_volume(&t.nu_t),
            mu_eff: vec![f64::NAN; nf_n],
            k_b: zeros_b(),
            omega_b: zeros_b(),
            u_tau: zeros_b(),
            y_plus: zeros_b(),
            wall_blending: t.wall_blending.as_ref().map(|_| zeros_b()),
            p_modified: now.per_volume(&t.p_modified),
            pb_modified: zeros_b(),
            wall_distance: zeros_c(),
            zeta: t.zeta.as_ref().map(|z| {
                let zeta = now.per_mass(&z.zeta).0;
                ZetaState {
                    zeta_old: level_old(&z.zeta_old, &zeta),
                    zeta,
                    f: now.per_volume(&z.f),
                    zeta_b: zeros_b(),
                    f_b: zeros_b(),
                    t: now.per_volume(&z.t),
                }
            }),
            amg: Vec::new(),
            fr1: None,
            hybrid: Vec::new(),
        }
    });

    // the continuity of the fluxes of the old mesh, cell by cell, and the
    // flow through its boundaries: the target of the repair
    let ni_o = mo.n_interior_faces();
    let mut outflow = vec![0.0; nc_o];
    for (f, &m) in state.mass_flux.iter().enumerate() {
        outflow[mo.owner[f] as usize] += m;
        if f < ni_o {
            outflow[mo.neighbour[f] as usize] -= m;
        }
    }
    let target = RepairTarget {
        outflow: o.extensive(&outflow),
        boundaries: mo
            .boundaries
            .iter()
            .map(|b| {
                (
                    b.name.clone(),
                    b.range().map(|f| state.mass_flux[f]).exact_sum(),
                )
            })
            .collect(),
    };

    // the faces that stay: their flux and Rhie–Chow differences
    let kept = kept_faces(&o, mo, mn);
    let face = |v: &[f64]| -> Vec<f64> {
        kept.iter()
            .map(|k| match k {
                Some((g, flip)) => {
                    if *flip {
                        -v[*g]
                    } else {
                        v[*g]
                    }
                }
                None => f64::NAN,
            })
            .collect()
    };
    let faces_kept = kept.iter().filter(|k| k.is_some()).count();
    let new_state = State {
        u,
        p,
        mass_flux: face(&state.mass_flux),
        ub: zero3(nb_n),
        pb: zeros_b(),
        grad_u: [zero3(nc_n), zero3(nc_n), zero3(nc_n)],
        grad_p: zero3(nc_n),
        psi: zero3(nc_n),
        scalars,
        periodic_force: Vec::new(),
        turbulence,
    };
    let new_levels = OldLevels {
        u_old,
        m_old: face(&old_levels.m_old),
        x_cur: face(&old_levels.x_cur),
        x_old: face(&old_levels.x_old),
        // (of an identity cell; NaN elsewhere: the solver on the new mesh
        // starts them from the current level)
        g_old: old_levels
            .g_old
            .iter()
            .map(|g| {
                (0..nc_n)
                    .map(|j| match o.same[j] {
                        ROW => f64::NAN,
                        i => g.get(i as usize).copied().unwrap_or(f64::NAN),
                    })
                    .collect()
            })
            .collect(),
        u_old2: None,
        ub_old: old_levels
            .ub_old
            .as_ref()
            .map(|_| [zeros_b(), zeros_b(), zeros_b()]),
    };
    // the clock: with the level before the scheme goes on at second order
    // without the extrapolation of the first outer iteration (the level
    // before is no solution of the discrete equations on this mesh); else
    // the next step is a first step
    clock.levels = clock.levels.min(levels - 1);
    clock.dt_prev2 = 0.0;
    let new_density = density.as_ref().map(|d| {
        let now_new = now.density().expect("the density of the level").to_vec();
        let older = match (&before, d.old.first()) {
            (Some(b), Some(_)) => b.density().expect("the density of the level").to_vec(),
            // no level before: the next step is a first step and takes
            // the current density as its old level
            _ => now_new.clone(),
        };
        crate::restart::DensityRestart {
            p0: d.p0,
            p0_old: d.p0_old,
            mass: d.mass,
            rho: now_new.clone(),
            old: vec![older.clone(), older],
            parts: match seals.filter(|_| gas.is_none()) {
                Some(s) => {
                    let of_new = |k: usize| {
                        let mut from = None;
                        o.each_pair(|i, j| {
                            if s.new.of_cell[j] as usize == k {
                                from.get_or_insert(s.old.of_cell[i] as usize);
                            }
                        });
                        from
                    };
                    // the parts of the old mesh are its closed regions
                    let slot = |r: usize| s.old.list[..r].iter().filter(|x| !x.open).count();
                    (s.new.list.iter().enumerate())
                        .filter(|(_, x)| !x.open)
                        .map(|(k, _)| match &equal {
                            Some(e) => {
                                let m = (now_new.iter().zip(&gn.cell_volume[..nc_n]))
                                    .zip(&s.new.of_cell)
                                    .filter(|(_, r)| **r as usize == k)
                                    .map(|((r, v), _)| r * v)
                                    .exact_sum();
                                [m, e.p0[k], e.p0[k], e.p0[k]]
                            }
                            None => d.parts[slot(of_new(k).unwrap_or(0))],
                        })
                        .collect()
                }
                None => d.parts.clone(),
            },
            // (the sprays give theirs in the next step)
            gas_fraction: Vec::new(),
        }
    });

    // the sums before and after
    let mom = |u: [&[f64]; 3], rho: &dyn Fn(usize) -> f64, vol: &[f64]| -> [f64; 3] {
        std::array::from_fn(|d| total(&u[d][..vol.len()], |c| rho(c) * vol[c]))
    };
    let kin = |u: [&[f64]; 3], rho: &dyn Fn(usize) -> f64, vol: &[f64]| -> f64 {
        (0..vol.len())
            .map(|c| 0.5 * rho(c) * vol[c] * (u[0][c].powi(2) + u[1][c].powi(2) + u[2][c].powi(2)))
            .exact_sum()
    };
    let (vo, vn) = (&go.cell_volume[..nc_o], &gn.cell_volume[..nc_n]);
    let rn = |c: usize| rho_n[c];
    let un = [
        new_state.u.x.as_slice(),
        new_state.u.y.as_slice(),
        new_state.u.z.as_slice(),
    ];
    let uo = [
        state.u.x.as_slice(),
        state.u.y.as_slice(),
        state.u.z.as_slice(),
    ];
    let (rows, pairs) = o.size();
    let record = EventRecord {
        event: ev.transfer.event,
        step: clock.step,
        time: clock.time,
        crank_angle: ev.transfer.theta,
        from: 0,
        to: 0,
        cells_from: nc_o,
        cells_to: nc_n,
        rows,
        pairs,
        closure: o.closure,
        levels,
        limited_velocity,
        limited_density,
        faces_kept,
        faces: mn.n_interior_faces(),
        volume: [
            vo.iter().copied().exact_sum(),
            vn.iter().copied().exact_sum(),
        ],
        mass: [
            (0..nc_o).map(|c| rho_o(c) * vo[c]).exact_sum(),
            (0..nc_n).map(|c| rho_n[c] * vn[c]).exact_sum(),
        ],
        momentum: [mom(uo, &rho_o, vo), mom(un, &rn, vn)],
        kinetic_energy: [kin(uo, &rho_o, vo), kin(un, &rn, vn)],
        scalars: scalar_sums,
        p0: None,
        continuity: [0.0; 2],
        repair_iterations: 0,
        kept_flux_change: 0.0,
        boundary_flow: 0.0,
        seals_closed: seals.map_or(Vec::new(), |s| s.event.seals_closed.clone()),
        seals_opened: seals.map_or(Vec::new(), |s| s.event.seals_opened.clone()),
        regions_before: match seals.filter(|_| changed) {
            Some(s) => region_states(&s.old, &rho_o, vo, p_regions.as_deref()),
            None => Vec::new(),
        },
        regions_after: match seals.filter(|_| changed) {
            Some(s) => region_states(&s.new, &rn, vn, equal.as_ref().map(|e| e.p0.as_slice())),
            None => Vec::new(),
        },
        pressure_jump: equal.as_ref().map(|e| e.jump),
        total_energy: gas
            .zip(gas_now.as_ref())
            .zip(of_t(false))
            .map(|((g, n), t)| {
                let k = kinetic(uo, nc_o);
                [
                    (0..nc_o)
                        .map(|c| vo[c] * g.energy(rho_o(c), state.p[c], t[c], k[c]))
                        .exact_sum(),
                    (0..nc_n)
                        .map(|c| vn[c] * g.energy(rho_n[c], n.p[c], n.t[c], n.k[c]))
                        .exact_sum(),
                ]
            }),
    };
    let new_all_speed = all_speed.as_ref().zip(gas_now.as_ref()).map(|(a, _)| {
        crate::restart::AllSpeedRestart {
            old: gas_before.map(|g| [g.p, g.k]),
            mass_start: a.mass_start,
            // (the shock part of the flux: that of the kept faces)
            shock_flux: a.shock_flux.as_ref().map(|v| {
                face(v)
                    .into_iter()
                    .map(|x| if x.is_nan() { 0.0 } else { x })
                    .collect()
            }),
            inflow_mach: (a.inflow_mach.as_ref()).map(|v| patch_means(v, (mo, go), (mn, gn))),
            plenum: a.plenum.clone(),
            // (the multigrid of the run is built anew)
            multigrid: -1,
            ..Default::default()
        }
    });
    let mut new_geometry = ev.new_geometry.clone();
    if let (Some(a), Some(g)) = (
        new_geometry.volume_ratio.as_mut(),
        geometry.and_then(|g| g.volume_ratio),
    ) {
        a[0] = a[0].min(g[0]);
        a[1] = a[1].max(g[1]);
    }
    let out = Restart {
        case,
        cell_id: mn.cell_id[..nc_n].to_vec(),
        face_id: mn.face_id.clone(),
        state: new_state,
        iteration,
        amg_setups,
        amg_matrix: None,
        sweep: Default::default(),
        transient: Some((new_levels, clock, dt_next, scheme)),
        geometry: Some(new_geometry),
        spray: None,
        nuclei: None,
        cht: None,
        density: new_density,
        all_speed: new_all_speed,
        two_fluid: None,
        vof: None,
        les_dynamic: None,
        les_k: None,
        multigrid: Default::default(),
    };
    Ok((out, record, target))
}

/// `fresh`, the start state of a solver on the new mesh, with the cell
/// fields of the handed-over state `t`; what `t` holds as placeholders
/// (boundary values, gradients, limiters, the wall distance) stays that of
/// `fresh`.
fn merged(fresh: State, t: &State) -> Result<State> {
    let State {
        u: _,
        p: _,
        mass_flux: _,
        ub,
        pb,
        grad_u,
        grad_p,
        psi,
        scalars,
        periodic_force,
        turbulence,
    } = fresh;
    anyhow::ensure!(
        scalars.len() == t.scalars.len() && turbulence.is_some() == t.turbulence.is_some(),
        "the solver of the next epoch has other scalars or another turbulence model than the \
         state handed over"
    );
    let scalars = scalars
        .into_iter()
        .zip(&t.scalars)
        .map(|(f, s)| ScalarState {
            name: f.name,
            phi: s.phi.clone(),
            old: s.old.clone().or(f.old),
            psi: match (&s.psi, f.psi) {
                (Some(a), Some(_)) => Some(a.clone()),
                (_, b) => b,
            },
            wall: f.wall,
        })
        .collect();
    let turbulence = match (turbulence, &t.turbulence) {
        (Some(f), Some(s)) => Some(TurbState {
            epsilon: f.epsilon,
            k: s.k.clone(),
            omega: s.omega.clone(),
            nu_t: s.nu_t.clone(),
            k_old: s.k_old.clone().or(f.k_old),
            omega_old: s.omega_old.clone().or(f.omega_old),
            mu_eff: f.mu_eff,
            k_b: f.k_b,
            omega_b: f.omega_b,
            u_tau: f.u_tau,
            y_plus: f.y_plus,
            wall_blending: f.wall_blending,
            p_modified: s.p_modified.clone(),
            pb_modified: f.pb_modified,
            wall_distance: f.wall_distance,
            zeta: match (f.zeta, &s.zeta) {
                (Some(fz), Some(sz)) => Some(ZetaState {
                    zeta: sz.zeta.clone(),
                    f: sz.f.clone(),
                    zeta_old: sz.zeta_old.clone().or(fz.zeta_old),
                    zeta_b: fz.zeta_b,
                    f_b: fz.f_b,
                    t: sz.t.clone(),
                }),
                (fz, _) => fz,
            },
            amg: Vec::new(),
            fr1: f.fr1,
            hybrid: f.hybrid,
        }),
        (f, _) => f,
    };
    Ok(State {
        u: t.u.clone(),
        p: t.p.clone(),
        // the kept faces; the others are NaN until the repair
        mass_flux: t.mass_flux.clone(),
        ub,
        pb,
        grad_u,
        grad_p,
        psi,
        scalars,
        periodic_force,
        turbulence,
    })
}

/// What the solver's part of a hand-over found.
#[derive(Debug, Clone, Copy, Default)]
pub struct Repair {
    /// The largest |Σ_f ṁ_f − target| of a cell before and after the
    /// pressure correction of the fluxes (kg/s).
    pub continuity: [f64; 2],
    /// Σ |ṁ_f| over the boundary faces (kg/s): what the two are small
    /// against.
    pub scale: f64,
    /// The largest change of a kept flux by the correction (kg/s).
    pub kept_change: f64,
    /// Its CG iterations.
    pub iterations: usize,
}

impl Flow {
    /// The largest |Σ_f ṁ_f − `outflow`| of an own cell for the fluxes `m`
    /// (kg/s; on ranks of all ranks).
    fn largest_defect(&mut self, m: crate::device::Buf, outflow: &[f64]) -> Result<f64> {
        let w = self.w;
        self.dev.net_outflow(m, w.defect)?;
        let d = self.dev.download(w.defect)?;
        let worst = d
            .iter()
            .zip(outflow)
            .take(self.disc.n_cells)
            .fold(0.0_f64, |a, (x, s)| a.max((x - s).abs()));
        Ok(match self.dev.comm() {
            Some(c) => c.max(worst),
            None => worst,
        })
    }

    /// Spreads, in every connected part of the mesh without a pressure
    /// boundary, the difference between the flow `m` through its boundaries
    /// and the net outflow `target` of its cells over its volume, so that
    /// the pressure correction of the part has a solution.
    fn close_regions(&self, target: &mut [f64], m: &[f64]) {
        let (part, n) = crate::simplec::cell_parts(&self.disc);
        let (ni, nc) = (self.disc.n_interior, self.disc.n_cells);
        let mut open = vec![false; n];
        let mut through = vec![Vec::new(); n];
        for (fb, &k) in self.bc.flux_kind.iter().enumerate() {
            let p = part[self.disc.owner[ni + fb] as usize] as usize;
            open[p] |= k == foehncraft_kernels::flow::FLUX_PRESSURE
                || k == foehncraft_kernels::flow::FLUX_PRESSURE_NO_BACKFLOW;
            through[p].push(m[ni + fb]);
        }
        for p in (0..n).filter(|&p| !open[p]) {
            let cells: Vec<usize> = (0..nc).filter(|&c| part[c] as usize == p).collect();
            let vol = &self.disc.cell_volume;
            let volume = cells.iter().map(|&c| vol[c]).exact_sum();
            let sum = cells.iter().map(|&c| target[c]).exact_sum();
            let rate = (through[p].iter().copied().exact_sum() - sum) / volume;
            for &c in &cells {
                target[c] += rate * vol[c];
            }
        }
    }

    /// A sum over the ranks.
    fn over_ranks(&self, local: f64) -> f64 {
        match self.dev.comm() {
            Some(c) => c.sum_reproducible(local),
            None => local,
        }
    }

    /// The solver's part of a hand-over between two epoch meshes (engine
    /// stage EN1): `self` is a new solver on the mesh of the next epoch at
    /// the angle of the event, `r` this rank's part of the state that
    /// [`hand_over`] made, `grid` the grid of the step that ended at the
    /// event on the new mesh (its swept volumes over the length `dt` of
    /// that step; `None` when the level before does not exist there).
    /// `outflow` is the net outflow per cell of this rank that the fluxes
    /// are repaired to ([`RepairTarget`]), `boundary_flow` the mass flow
    /// through every boundary of this rank's mesh on the old mesh (NaN for
    /// a boundary the old mesh does not have).
    ///
    /// 1. The cell fields of `r` are loaded over the start state of the
    ///    solver; the variable density takes its mass, p₀ and levels.
    /// 2. With `grid` the walls get the velocity of the step that ended
    ///    (their normal part from the swept volumes).
    /// 3. Boundary values and gradients of the new level; the faces that
    ///    are not kept get the flux of the linearly interpolated velocity,
    ///    the boundary faces that of their condition, scaled per boundary
    ///    to the flow it had on the old mesh.
    /// 4. One pressure correction (with unit coefficient, as the
    ///    potential-flow start) gives every cell the net outflow it had on
    ///    the old mesh: the fluxes of an event that changes no cell are
    ///    left as they are. In a closed domain a difference of the
    ///    boundary flows of the two meshes is spread over the volume
    ///    first. The cell velocities and the pressure are not changed.
    /// 5. The Rhie–Chow difference Xⁿ of the level; Xⁿ⁻¹ of a face that
    ///    is not kept starts as Xⁿ.
    pub(crate) fn finish_hand_over(
        &mut self,
        tr: &mut Transient,
        r: &Restart,
        grid: Option<crate::motion::Grid>,
        dt: f64,
        outflow: &[f64],
        boundary_flow: &[f64],
    ) -> Result<Repair> {
        let Some((old, clock, ..)) = &r.transient else {
            anyhow::bail!("a hand-over without time levels");
        };
        let fresh = self.state()?;
        let state = merged(fresh, &r.state)?;
        let kept: Vec<bool> = state.mass_flux.iter().map(|m| !m.is_nan()).collect();
        let mut loaded = state;
        let flux_kept = std::mem::take(&mut loaded.mass_flux);
        loaded.mass_flux = vec![0.0; flux_kept.len()];
        if let Some(t) = loaded.turbulence.as_mut() {
            // the face viscosity of the start state until the model's
            // next update
            for m in t.mu_eff.iter_mut() {
                if m.is_nan() {
                    *m = self.phys.mu;
                }
            }
        }
        self.load(&loaded)?;
        self.compressible_loaded(&loaded)?;
        if let (Some(d), Some(dr)) = (self.density.as_deref_mut(), r.density.as_ref()) {
            d.restore(dr)?;
        }
        self.refresh_density()?;
        let all_speed = r.all_speed.is_some();
        self.compressible_restore(
            r.all_speed.as_ref(),
            0,
            std::path::Path::new("the hand-over"),
            false,
        )?;
        // the step that ended at the event, on this mesh: the velocity of
        // its walls
        if let Some(g) = grid.filter(|_| dt > 0.0) {
            self.attach_grid(g)?;
            self.grid_step_start([1.0, 1.0, 0.0], dt)?;
        }
        self.update_boundaries()?;
        self.gradients()?;
        let (f, w) = (self.f, self.w);
        let a = self.flux_args(None, w.zero_face, None);
        self.dev.mass_flux(&a, w.mc)?;
        let mut m = self.dev.download(w.mc)?;
        for (i, k) in kept.iter().enumerate() {
            if *k {
                m[i] = flux_kept[i];
            }
        }
        // the boundaries: the flow each had on the old mesh
        let (ni, nc) = (self.disc.n_interior, self.disc.n_cells);
        let own = |fb: usize| (self.disc.owner[ni + fb] as usize) < nc;
        let mut through = 0.0;
        let mut size = 0.0;
        for (b, &want) in boundary_flow.iter().enumerate() {
            let faces: Vec<usize> = (0..self.bc.boundary.len())
                .filter(|&fb| self.bc.boundary[fb] as usize == b && own(fb))
                .collect();
            let have = self.over_ranks(faces.iter().map(|&fb| m[ni + fb]).exact_sum());
            let gross = self.over_ranks(faces.iter().map(|&fb| m[ni + fb].abs()).exact_sum());
            size += gross;
            if want.is_finite() && have.abs() > 1e-9 * gross && gross > 0.0 {
                let s = want / have;
                for &fb in &faces {
                    m[ni + fb] *= s;
                }
                through += want;
            } else {
                through += have;
            }
        }
        self.dev.upload(f.mass_flux, &m)?;
        if all_speed {
            // the storage of the gas takes up what the interpolated fluxes
            // do not carry: the pressure equation of the next step gives
            // the fluxes, and a correction by a potential would act at once
            // over the whole domain, where the gas answers at the speed of
            // sound
            self.amg_setups = 0;
            self.set_setup_matrix(None);
            self.sweep = Default::default();
            self.refresh_density()?;
            tr.restore(self, old, *clock)?;
            tr.finish_hand_over(self, &kept, old)?;
            self.dev.sync()?;
            return Ok(Repair {
                scale: size,
                ..Default::default()
            });
        }
        // the net outflow of the cells; in a closed domain the sum of the
        // cells is that of the boundaries
        let mut target = outflow[..nc].to_vec();
        let closed = self.reference_cell.is_some() || self.reference_rank.is_some();
        if self.bc.closed_parts && self.dev.comm().is_none() {
            // (the regions of closed valves, engine stage EN2: the same for
            // every region without a pressure boundary)
            self.close_regions(&mut target, &m);
        } else if closed {
            let sum = self.over_ranks(target.iter().copied().exact_sum());
            let vol = &self.disc.cell_volume[..nc];
            let volume = self.over_ranks(vol.iter().copied().exact_sum());
            let rate = (through - sum) / volume;
            for (t, v) in target.iter_mut().zip(vol) {
                *t += rate * v;
            }
        }
        let mut rep = Repair {
            scale: size,
            ..Default::default()
        };
        rep.continuity[0] = self.largest_defect(f.mass_flux, &target)?;
        // one pressure correction with unit coefficient; its rows hold
        // Σ_f ṁ_f − target
        let source: Vec<f64> = target.iter().map(|t| -t).collect();
        self.dev.set_variable_density(Some(&source), None, None)?;
        let kept_settings = self.settings.clone();
        self.settings.pressure.tolerance = Some(1e-10);
        self.settings.pressure.max_iter = self.settings.pressure.max_iter.max(500);
        self.dev.fill(w.dc, 1.0)?;
        let done = self.pressure_correction(f.mass_flux, true);
        self.settings = kept_settings;
        self.dev.set_variable_density(None, None, None)?;
        rep.iterations = done?;
        self.dev.correct_fluxes(w.cf, f.mass_flux, w.pc, w.mc)?;
        self.dev.copy(w.mc, f.mass_flux)?;
        rep.continuity[1] = self.largest_defect(f.mass_flux, &target)?;
        let after = self.dev.download(f.mass_flux)?;
        let change = kept
            .iter()
            .enumerate()
            .filter(|(_, k)| **k)
            .fold(0.0_f64, |a, (i, _)| a.max((after[i] - flux_kept[i]).abs()));
        rep.kept_change = match self.dev.comm() {
            Some(c) => c.max(change),
            None => change,
        };
        // the multigrid of the run is built anew
        self.amg_setups = 0;
        self.set_setup_matrix(None);
        self.sweep = Default::default();
        // the density of the level on the device again
        self.refresh_density()?;
        // the old levels and Xⁿ; the gradients of the level
        tr.restore(self, old, *clock)?;
        tr.finish_hand_over(self, &kept, old)?;
        self.dev.sync()?;
        Ok(rep)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use foehncraft_mesh::generate::{BoxSpec, Kind};

    /// Two boxes of the same size with `na` and `nb` layers along x and
    /// the exact overlaps of their layers as a transfer; with `keep` the
    /// first `keep` layers are the same in both and are identity cells.
    fn layers(na: usize, nb: usize, keep: usize) -> (Mesh, Geometry, Mesh, Geometry, Transfer) {
        let cross = [3, 2];
        let length = 1.0;
        // the kept layers have the thickness 0.1, the others share the rest
        let nodes = |n: usize| -> Vec<f64> {
            let kept = keep as f64 * 0.1;
            (0..=n)
                .map(|i| {
                    if i <= keep {
                        i as f64 * 0.1
                    } else {
                        kept + (length - kept) * (i - keep) as f64 / (n - keep) as f64
                    }
                })
                .collect()
        };
        let make = |n: usize| -> (Mesh, Geometry) {
            let mut b = BoxSpec::new(Kind::Hex, 3, [n, cross[0], cross[1]]);
            b.upper = [length, 0.3, 0.2];
            let mut m = b.generate().unwrap();
            let x = nodes(n);
            for p in m.points.iter_mut() {
                let i = (p[0] / length * n as f64).round() as usize;
                p[0] = x[i];
            }
            let g = Geometry::compute(&m);
            (m, g)
        };
        let (ma, ga) = make(na);
        let (mb, gb) = make(nb);
        let (xa, xb) = (nodes(na), nodes(nb));
        let layer = |g: &Geometry, x: &[f64], c: usize| -> usize {
            let xc = g.cell_centroid[c][0];
            x.windows(2).position(|w| xc > w[0] && xc < w[1]).unwrap()
        };
        // the cells of a column: same y and z centroid
        let column = |g: &Geometry, c: usize| -> (i64, i64) {
            let x = g.cell_centroid[c];
            ((x[1] * 1e6).round() as i64, (x[2] * 1e6).round() as i64)
        };
        let mut of_a: HashMap<((i64, i64), usize), usize> = HashMap::new();
        #[allow(clippy::needless_range_loop)] // (several arrays share the index)
        for c in 0..ma.n_cells {
            of_a.insert((column(&ga, c), layer(&ga, &xa, c)), ma.cell_id[c] as usize);
        }
        let area = 0.3 / cross[0] as f64 * 0.2 / cross[1] as f64;
        let mut by_id: Vec<usize> = (0..mb.n_cells).collect();
        by_id.sort_by_key(|&c| mb.cell_id[c]);
        let mut t = Transfer {
            event: 0,
            theta: 0.0,
            from_cells: ma.n_cells,
            to_cells: mb.n_cells,
            identity: vec![-1; mb.n_cells],
            rows: Vec::new(),
            offsets: vec![0],
            columns: Vec::new(),
            volumes: Vec::new(),
            centroids: Vec::new(),
        };
        for &c in &by_id {
            let j = mb.cell_id[c] as usize;
            let (col, l) = (column(&gb, c), layer(&gb, &xb, c));
            if l < keep {
                t.identity[j] = of_a[&(col, l)] as i64;
                continue;
            }
            t.rows.push(j as i64);
            let x = gb.cell_centroid[c];
            for la in keep..na {
                let (lo, hi) = (xa[la].max(xb[l]), xa[la + 1].min(xb[l + 1]));
                if hi - lo > 1e-14 {
                    t.columns.push(of_a[&(col, la)] as i64);
                    t.volumes.push(area * (hi - lo));
                    t.centroids.push([0.5 * (lo + hi), x[1], x[2]]);
                }
            }
            t.offsets.push(t.columns.len() as i64);
        }
        (ma, ga, mb, gb, t)
    }

    fn field(g: &Geometry, n: usize, f: impl Fn([f64; 3]) -> f64) -> Vec<f64> {
        (0..n).map(|c| f(g.cell_centroid[c])).collect()
    }

    #[test]
    fn the_transfer_closes_conserves_and_keeps_a_linear_field() {
        for (na, nb, keep) in [(4, 6, 0), (6, 4, 0), (5, 7, 2), (7, 3, 1)] {
            let (ma, ga, mb, gb, t) = layers(na, nb, keep);
            let o = Overlap::new(&t, (&ma, &ga), (&mb, &gb), 1e-10).unwrap();
            assert!(o.closure.worst() < 1e-13, "{:?}", o.closure);
            let lv = o.level(None).unwrap();
            // a linear field arrives exactly, also next to the boundaries
            let lin = |x: [f64; 3]| 2.0 + 3.0 * x[0] - 1.5 * x[1] + 0.5 * x[2];
            let (q, limited) = lv.per_mass(&field(&ga, ma.n_cells, lin));
            assert_eq!(limited, 0, "{na} to {nb}");
            for (c, v) in q.iter().enumerate() {
                let want = lin(gb.cell_centroid[c]);
                assert!(
                    (v - want).abs() < 1e-13,
                    "{na} to {nb}: cell {c}: {v} vs {want}"
                );
            }
            // a uniform field stays uniform
            let (q, _) = lv.per_mass(&vec![1.25; ma.n_cells]);
            assert!(q.iter().all(|v| (v - 1.25).abs() < 4e-16), "{na} to {nb}");
            // a field with a step is conserved and stays inside its range
            let step = |x: [f64; 3]| if x[0] > 0.45 { 1.0 } else { 0.0 } + (7.0 * x[0]).sin();
            let a = field(&ga, ma.n_cells, step);
            let (b, _) = lv.per_mass(&a);
            let sum = |v: &[f64], g: &Geometry| -> f64 {
                v.iter().zip(&g.cell_volume).map(|(q, v)| q * v).exact_sum()
            };
            let (sa, sb) = (sum(&a, &ga), sum(&b, &gb));
            assert!((sa - sb).abs() < 1e-15 * sa.abs().max(1.0), "{sa} vs {sb}");
            // (away from the two ends, where the range of a boundary cell
            // is mirrored)
            let (lo, hi) = a
                .iter()
                .fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
            let end = 1.0 / na as f64 + 1.0 / nb as f64;
            for (c, &v) in b.iter().enumerate() {
                let x = gb.cell_centroid[c][0];
                if x > end && x < 1.0 - end {
                    assert!(
                        v >= lo - 1e-12 && v <= hi + 1e-12,
                        "{na} to {nb}: a new extremum {v} in cell {c} at x = {x} ({lo} to {hi})"
                    );
                }
            }
            // identity cells copy their value bit for bit
            let (rows, _) = o.size();
            assert_eq!(rows, (nb - keep) * 6, "{na} to {nb}");
        }
    }

    /// The gas of the all-speed form: mass and total energy of a level are
    /// kept with a c_p that is constant and one that grows with T, T and p
    /// of every new cell satisfy the equation of state, and a uniform
    /// pressure stays uniform over any density with a constant c_p.
    #[test]
    fn the_total_energy_of_a_gas_is_conserved() {
        use crate::expr::Env;
        use crate::materials::{Conditions, MaterialSection, Property, curve};
        let (ma, ga, mb, gb, t) = layers(8, 5, 1);
        let o = Overlap::new(&t, (&ma, &ga), (&mb, &gb), 1e-10).unwrap();
        let cp = curve(
            &Property::Expr("950 + 0.2 * T".into()),
            "specific_heat",
            "test",
            &MaterialSection::default(),
            &Env::default(),
            Conditions::default(),
        )
        .unwrap();
        for (enthalpy, constant) in [
            (crate::energy::Enthalpy::constant(1005.0), true),
            (crate::energy::Enthalpy::of(&cp), false),
        ] {
            let gas = IdealGas {
                p_op: 1e5,
                r: 287.0,
                enthalpy,
            };
            for wave in [0.0, 3e4] {
                let p = field(&ga, ma.n_cells, |x| wave * (4.0 * x[0]).sin());
                let temp = field(&ga, ma.n_cells, |x| 600.0 + 300.0 * (5.0 * x[0]).cos());
                let rho: Vec<f64> = (p.iter().zip(&temp))
                    .map(|(p, t)| (1e5 + p) / (287.0 * t))
                    .collect();
                let u = field(&ga, ma.n_cells, |x| 200.0 * (6.0 * x[0]).sin());
                let zero = vec![0.0; ma.n_cells];
                let k = kinetic([&u, &zero, &zero], ma.n_cells);
                let mut lv = o.level(None).unwrap();
                lv.set_density(&rho);
                let ub = lv.per_mass(&u).0;
                let zb = vec![0.0; mb.n_cells];
                let new = gas.level(&lv, [&p, &temp, &k], [&ub, &zb, &zb]).unwrap();
                let rb = lv.density().unwrap();
                let sum = |g: &Geometry, r: &[f64], l: [&[f64]; 3]| -> f64 {
                    (0..r.len())
                        .map(|c| g.cell_volume[c] * gas.energy(r[c], l[0][c], l[1][c], l[2][c]))
                        .exact_sum()
                };
                let (e0, e1) = (
                    sum(&ga, &rho, [&p, &temp, &k]),
                    sum(&gb, rb, [&new.p, &new.t, &new.k]),
                );
                assert!(
                    (e0 - e1).abs() < 1e-13 * e0.abs(),
                    "constant c_p {constant}, wave {wave}: {e0} and {e1} J"
                );
                for c in 0..mb.n_cells {
                    let eos = rb[c] * 287.0 * new.t[c];
                    assert!((eos / (1e5 + new.p[c]) - 1.0).abs() < 1e-14, "cell {c}");
                }
            }
            // no wave and no motion: with a constant c_v the pressure stays,
            // with a c_v that rises with T the mixing of warm and cold gas
            // raises it, by no more than the curvature of e(T) (0.1 T² here)
            // gives over the temperatures that meet in a new cell
            let temp = field(&ga, ma.n_cells, |x| 600.0 + 300.0 * (5.0 * x[0]).cos());
            let rho: Vec<f64> = temp.iter().map(|t| 1e5 / (287.0 * t)).collect();
            let (zero, zb) = (vec![0.0; ma.n_cells], vec![0.0; mb.n_cells]);
            let mut lv = o.level(None).unwrap();
            lv.set_density(&rho);
            let new = gas
                .level(&lv, [&zero, &temp, &zero], [&zb, &zb, &zb])
                .unwrap();
            let (low, high) =
                (new.p.iter()).fold((0.0_f64, 0.0_f64), |(a, b), p| (a.min(*p), b.max(*p)));
            let step = (0..ma.n_interior_faces())
                .map(|f| (temp[ma.owner[f] as usize] - temp[ma.neighbour[f] as usize]).abs())
                .fold(0.0, f64::max);
            // R/c_v ρ times the variance 0.1 (2 step)²/4 at the coldest gas
            let bound = if constant {
                1e-10
            } else {
                287.0 / 700.0 * 1e5 / (287.0 * 300.0) * 0.1 * step * step
            };
            assert!(
                low > -1e-10 && high < bound,
                "{low} to {high} Pa, bound {bound} Pa"
            );
        }
    }

    /// Check V2 of stage EN1: a field goes to a mesh with half as many
    /// layers again and back. Both ways keep its integral to round-off;
    /// what comes back differs from what left by an error of second
    /// order; and the sum of its squares (the kinetic energy of a
    /// velocity) is lower by a number that falls as fast.
    #[test]
    fn there_and_back_is_conservative_and_of_second_order() {
        // smooth and monotone along the layers, so that the limiter has
        // nothing to cut
        let f = |x: [f64; 3]| (1.3 * x[0]).exp() + 0.4 * x[1];
        let sum = |v: &[f64], g: &Geometry, p: i32| -> f64 {
            v.iter()
                .zip(&g.cell_volume)
                .map(|(q, v)| q.powi(p) * v)
                .exact_sum()
        };
        let (mut errors, mut losses) = (Vec::new(), Vec::new());
        for n in [8, 16, 32] {
            let (na, nb) = (n, n * 3 / 2);
            let (ma, ga, mb, gb, t) = layers(na, nb, 0);
            let (mb2, gb2, ma2, ga2, back) = layers(nb, na, 0);
            assert_eq!(ma.cell_id, ma2.cell_id);
            let there = Overlap::new(&t, (&ma, &ga), (&mb, &gb), 1e-10).unwrap();
            let home = Overlap::new(&back, (&mb2, &gb2), (&ma2, &ga2), 1e-10).unwrap();
            let a = field(&ga, ma.n_cells, f);
            let (b, cut_there) = there.level(None).unwrap().per_mass(&a);
            let (c, cut_back) = home.level(None).unwrap().per_mass(&b);
            assert_eq!((cut_there, cut_back), (0, 0), "{n} layers: the limiter cut");
            let (sa, sb, sc) = (sum(&a, &ga, 1), sum(&b, &gb, 1), sum(&c, &ga, 1));
            assert!(
                (sb - sa).abs() < 1e-14 * sa,
                "{n} layers there: {sa} to {sb}"
            );
            assert!(
                (sc - sa).abs() < 1e-14 * sa,
                "{n} layers back: {sa} to {sc}"
            );
            let volume: f64 = ga.cell_volume.iter().copied().exact_sum();
            let diff: Vec<f64> = c.iter().zip(&a).map(|(x, y)| x - y).collect();
            errors.push((sum(&diff, &ga, 2) / volume).sqrt());
            losses.push(1.0 - sum(&c, &ga, 2) / sum(&a, &ga, 2));
        }
        println!("there and back: error {errors:?}, loss of the squares {losses:?}");
        for w in errors.windows(2) {
            let order = (w[0] / w[1]).log2();
            assert!(
                order > 1.8,
                "the error falls with order {order}: {errors:?}"
            );
        }
        for w in losses.windows(2) {
            assert!(w[0] > 0.0 && w[1] > 0.0, "the squares grew: {losses:?}");
            let order = (w[0] / w[1]).log2();
            assert!(order > 1.8, "the loss falls with order {order}: {losses:?}");
        }
        assert!(losses[2] < 1e-4, "{losses:?}");
    }

    #[test]
    fn a_quantity_per_mass_is_conserved_with_a_variable_density() {
        let (ma, ga, mb, gb, t) = layers(5, 8, 1);
        let o = Overlap::new(&t, (&ma, &ga), (&mb, &gb), 1e-10).unwrap();
        let mut lv = o.level(None).unwrap();
        let rho = field(&ga, ma.n_cells, |x| {
            1.0 + 0.8 * x[0] + 0.3 * (9.0 * x[0]).cos()
        });
        lv.set_density(&rho);
        let rb = lv.density().unwrap().to_vec();
        let mass = |r: &[f64], g: &Geometry| -> f64 {
            r.iter().zip(&g.cell_volume).map(|(q, v)| q * v).exact_sum()
        };
        let (m0, m1) = (mass(&rho, &ga), mass(&rb, &gb));
        assert!((m0 - m1).abs() < 1e-15 * m0, "mass {m0} vs {m1}");
        // a uniform quantity per mass stays uniform to the bit of a sum
        let (q, _) = lv.per_mass(&vec![3.5; ma.n_cells]);
        assert!(q.iter().all(|v| (v - 3.5).abs() < 2e-15), "{q:?}");
        // ρφ is conserved
        let phi = field(&ga, ma.n_cells, |x| (5.0 * x[0]).sin() + x[1]);
        let (pb, _) = lv.per_mass(&phi);
        let sum = |r: &[f64], q: &[f64], g: &Geometry| -> f64 {
            (0..r.len())
                .map(|c| r[c] * q[c] * g.cell_volume[c])
                .exact_sum()
        };
        let (s0, s1) = (sum(&rho, &phi, &ga), sum(&rb, &pb, &gb));
        assert!((s0 - s1).abs() < 1e-14 * s0.abs().max(1.0), "{s0} vs {s1}");
        // the temperature of an ideal gas: ρT is the same everywhere
        let temp: Vec<f64> = rho.iter().map(|r| 350.0 / r).collect();
        let tb = lv.temperature(&temp);
        for (c, t) in tb.iter().enumerate() {
            assert!(
                (t * rb[c] - 350.0).abs() < 1e-11,
                "cell {c}: ρT = {}",
                t * rb[c]
            );
        }
    }

    #[test]
    fn the_level_before_is_conserved_with_the_volumes_of_that_level() {
        let (ma, ga, mb, gb, t) = layers(4, 6, 1);
        let o = Overlap::new(&t, (&ma, &ga), (&mb, &gb), 1e-10).unwrap();
        // the level before: the layers that changed were 20 % thicker,
        // the kept ones the same
        let scale = |g: &Geometry, n: usize| -> Vec<f64> {
            (0..n)
                .map(|c| {
                    g.cell_volume[c]
                        * if g.cell_centroid[c][0] > 0.1 {
                            1.2
                        } else {
                            1.0
                        }
                })
                .collect()
        };
        let (va, vb) = (scale(&ga, ma.n_cells), scale(&gb, mb.n_cells));
        let lv = o.level(Some((&va, &vb))).expect("the scaling exists");
        let (q, _) = lv.per_mass(&vec![2.0; ma.n_cells]);
        assert!(q.iter().all(|v| (v - 2.0).abs() < 1e-14), "uniform: {q:?}");
        let a = field(&ga, ma.n_cells, |x| (4.0 * x[0]).cos() + x[2]);
        let (b, _) = lv.per_mass(&a);
        let (sa, sb): (f64, f64) = (
            a.iter().zip(&va).map(|(q, v)| q * v).exact_sum(),
            b.iter().zip(&vb).map(|(q, v)| q * v).exact_sum(),
        );
        assert!((sa - sb).abs() < 1e-14 * sa.abs(), "{sa} vs {sb}");
        // two meshes that did not hold the same volume then: no scaling
        let mut wrong = vb.clone();
        for v in wrong.iter_mut() {
            *v *= 1.01;
        }
        assert!(o.level(Some((&va, &wrong))).is_none());
    }

    #[test]
    fn a_transfer_that_does_not_fit_the_meshes_is_refused() {
        let (ma, ga, mb, gb, t) = layers(4, 6, 1);
        let code = |t: &Transfer| -> String {
            let e = Overlap::new(t, (&ma, &ga), (&mb, &gb), 1e-10).unwrap_err();
            diag::of_error(&e).code.to_string()
        };
        let mut bad = t.clone();
        bad.volumes[3] *= 1.001;
        assert_eq!(code(&bad), "MOV009");
        let mut bad = t.clone();
        bad.centroids[5][0] += 1e-3;
        assert_eq!(code(&bad), "MOV009");
        let mut bad = t.clone();
        bad.columns[0] = ma.n_cells as i64;
        assert_eq!(code(&bad), "MOV009");
        let mut bad = t.clone();
        bad.identity[bad.rows[0] as usize] = 0;
        assert_eq!(code(&bad), "MOV009");
        let mut bad = t.clone();
        bad.offsets[1] = bad.offsets[0];
        assert_eq!(code(&bad), "MOV009");
    }
}
