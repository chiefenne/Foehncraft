//! A gas with prescribed temperature and composition fields as a sum of
//! grey gases (RA4): the grey gases of a WSGG set, a k-distribution table
//! (FSCK, SLW) or one grey gas over the cells and boundary faces of a mesh,
//! for [`solve_grey_sum`](crate::wsgg::solve_grey_sum). The benchmark
//! enclosures of the non-grey gas models are solved with it
//! (`radiation.enclosure`).

use crate::kdist_table::KdistTable;
use crate::wsgg::{GreyGas, Mixture, Model};
use anyhow::{Result, ensure};

/// A gas model over the cells of an enclosure.
#[derive(Debug, Clone, Copy)]
pub enum GasModel<'a> {
    /// One grey gas of this absorption coefficient (1/m).
    Grey(f64),
    /// A weighted sum of grey gases, evaluated at the mixture of each cell.
    Wsgg(&'a Model),
    /// An FSCK or SLW look-up table.
    Table {
        /// The table.
        table: &'a KdistTable,
        /// A mixture beyond the largest mole fractions of the table is
        /// looked up diluted by a factor s < 1 at the same ratio of the
        /// species, and the absorption coefficients are divided by s: κ
        /// grows in proportion to the absorbing molecules, and only the
        /// change of the self-broadening is lost. Without it such a state
        /// is clamped to the edge of the table.
        dilute: bool,
    },
}

/// The grey gases of an enclosure.
#[derive(Debug, Clone, PartialEq)]
pub struct EnclosureGases {
    /// The gases, the transparent one first (not for one grey gas).
    pub gases: Vec<GreyGas>,
    /// Look-ups outside the table, clamped to its edge.
    pub clamped: u64,
    /// Cells looked up diluted.
    pub diluted: u64,
}

/// The grey gases of `model` for cells at `t` (K) with the mixtures `mix`,
/// and boundary faces at `face_t` (K) in front of the cells `face_cell`.
/// The weights of the gases sum to one on every face; a cell emits into
/// the transparent gas nothing, whatever its weight there.
pub fn grey_gases(
    model: GasModel<'_>,
    t: &[f64],
    mix: &[Mixture],
    face_t: &[f64],
    face_cell: &[usize],
) -> Result<EnclosureGases> {
    let (nc, nf) = (t.len(), face_t.len());
    ensure!(
        mix.len() == nc && face_cell.len() == nf,
        "enclosure: one mixture per cell and one cell per face"
    );
    ensure!(
        face_cell.iter().all(|&c| c < nc),
        "enclosure: a face names a cell that does not exist"
    );
    match model {
        GasModel::Grey(k) => {
            ensure!(
                k.is_finite() && k >= 0.0,
                "enclosure: a grey absorption coefficient ≥ 0"
            );
            Ok(EnclosureGases {
                gases: vec![GreyGas {
                    kappa: vec![k; nc],
                    cell_weight: vec![1.0; nc],
                    face_weight: vec![1.0; nf],
                }],
                clamped: 0,
                diluted: 0,
            })
        }
        GasModel::Wsgg(m) => {
            let mut gases = empty(m.gases() + 1, nc, nf);
            for c in 0..nc {
                let k = m.absorption(&mix[c]);
                let a = m.weights(&mix[c], t[c]);
                for (j, g) in gases.iter_mut().enumerate() {
                    g.kappa[c] = if j == 0 { 0.0 } else { k[j - 1] };
                    g.cell_weight[c] = a[j];
                }
            }
            for f in 0..nf {
                let a = m.weights(&mix[face_cell[f]], face_t[f]);
                for (g, a) in gases.iter_mut().zip(a) {
                    g.face_weight[f] = a;
                }
            }
            Ok(EnclosureGases {
                gases,
                clamped: 0,
                diluted: 0,
            })
        }
        GasModel::Table { table, dilute } => {
            let n = table.n();
            let mut gases = empty(n + 1, nc, nf);
            let mut look = table.lookup();
            let mut diluted = 0;
            let mut k = vec![0.0; n];
            let mut s = vec![0.0; n];
            for c in 0..nc {
                let mut x = Vec::with_capacity(table.species.len());
                for name in &table.species {
                    x.push(match name.as_str() {
                        "H2O" => mix[c].x_h2o,
                        "CO2" => mix[c].x_co2,
                        // a species the enclosure does not carry
                        _ => 0.0,
                    });
                }
                let mut d = 1.0f64;
                if dilute {
                    for (v, axis) in x.iter().zip(&table.fractions) {
                        let top = axis.last().copied().unwrap_or(0.0);
                        if *v > top {
                            d = d.min(top / v);
                        }
                    }
                    if d < 1.0 {
                        diluted += 1;
                        // hold the largest fraction on the edge itself
                        for (v, axis) in x.iter_mut().zip(&table.fractions) {
                            let top = axis.last().copied().unwrap_or(0.0);
                            *v = (*v * d).min(top);
                        }
                    }
                }
                ensure!(d > 0.0, "enclosure: the table holds none of a species");
                look.kappa(t[c], &x, &mut k);
                look.shares(t[c], &mut s);
                for j in 0..n {
                    gases[j + 1].kappa[c] = k[j] / d;
                    gases[j + 1].cell_weight[c] = s[j];
                }
            }
            for f in 0..nf {
                let mut sum = 0.0;
                if face_t[f] > 0.0 {
                    look.shares(face_t[f], &mut s);
                    for j in 0..n {
                        gases[j + 1].face_weight[f] = s[j];
                        sum += s[j];
                    }
                }
                gases[0].face_weight[f] = (1.0 - sum).max(0.0);
            }
            Ok(EnclosureGases {
                gases,
                clamped: look.clamped,
                diluted,
            })
        }
    }
}

fn empty(n: usize, nc: usize, nf: usize) -> Vec<GreyGas> {
    vec![
        GreyGas {
            kappa: vec![0.0; nc],
            cell_weight: vec![0.0; nc],
            face_weight: vec![0.0; nf],
        };
        n
    ]
}

/// A box of nx × ny × nz equal cells from the origin, for rays: the exact
/// solution along a line of sight through the piecewise constant fields,
/// integrated over the directions with a fixed quadrature. It has no
/// noise and shares nothing with the Monte Carlo walk but the grey gases,
/// so each checks the other. Black walls only (no reflections).
#[derive(Debug, Clone)]
pub struct RayBox<'a> {
    /// Side lengths (m).
    pub size: [f64; 3],
    /// Cells per direction; one cell in z is a two-dimensional enclosure,
    /// endless in z.
    pub cells: [usize; 3],
    /// Grey gases with their values per cell, x fastest, then y, then z.
    pub gases: &'a [GreyGas],
    /// Gas temperature per cell (K), in the same order.
    pub temperature: &'a [f64],
    /// Temperature of the black walls x−, x+, y−, y+, z−, z+ (K).
    pub walls: [f64; 6],
    /// Share of the black emission of each wall per gas, `[wall][gas]`.
    pub wall_weight: Vec<Vec<f64>>,
}

/// Nodes and weights of the Gauss–Legendre rule on [0, 1].
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let d = p1 / dp;
                x -= d;
                if d.abs() < 1e-15 {
                    break;
                }
            }
            (0.5 * (1.0 + x), 1.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

impl RayBox<'_> {
    fn cell(&self, i: [usize; 3]) -> usize {
        i[0] + self.cells[0] * (i[1] + self.cells[1] * i[2])
    }

    fn indices(&self, p: [f64; 3]) -> [usize; 3] {
        std::array::from_fn(|k| {
            let h = self.size[k] / self.cells[k] as f64;
            ((p[k] / h).max(0.0) as usize).min(self.cells[k] - 1)
        })
    }

    /// π times the intensity of every gas that arrives at `p` against the
    /// direction `dir`, added to `out` with the weight `w`.
    fn look(&self, p: [f64; 3], dir: [f64; 3], w: f64, tr: &mut [f64], out: &mut [f64]) {
        let h: [f64; 3] = std::array::from_fn(|k| self.size[k] / self.cells[k] as f64);
        let mut i = self.indices(p);
        let mut next = [f64::INFINITY; 3];
        let axes = if self.cells[2] == 1 { 2 } else { 3 };
        for k in 0..axes {
            if dir[k] > 0.0 {
                next[k] = (((i[k] + 1) as f64 * h[k] - p[k]) / dir[k]).max(0.0);
            } else if dir[k] < 0.0 {
                next[k] = ((i[k] as f64 * h[k] - p[k]) / dir[k]).max(0.0);
            }
        }
        tr.fill(1.0);
        let mut s = 0.0;
        loop {
            let k = (0..3).fold(0, |a, b| if next[b] < next[a] { b } else { a });
            if !next[k].is_finite() {
                return; // along z in two dimensions: a set of measure zero
            }
            let c = self.cell(i);
            let e = crate::SIGMA * self.temperature[c].powi(4);
            for ((g, t), o) in self.gases.iter().zip(tr.iter_mut()).zip(out.iter_mut()) {
                if g.kappa[c] > 0.0 {
                    let a = -(-g.kappa[c] * (next[k] - s)).exp_m1();
                    *o += w * *t * a * g.cell_weight[c] * e;
                    *t *= 1.0 - a;
                }
            }
            s = next[k];
            let up = dir[k] > 0.0;
            if (up && i[k] + 1 == self.cells[k]) || (!up && i[k] == 0) {
                let q = 2 * k + usize::from(up);
                let e = crate::SIGMA * self.walls[q].powi(4);
                for ((a, t), o) in self.wall_weight[q].iter().zip(tr.iter()).zip(out) {
                    *o += w * t * a * e;
                }
                return;
            }
            if up {
                i[k] += 1;
            } else {
                i[k] -= 1;
            }
            next[k] += h[k] / dir[k].abs();
        }
    }

    /// The directions of the hemisphere about the axis `axis` (towards its
    /// positive end with `up`): direction, cosine to the axis and solid
    /// angle over π. `n` cosines, 4 n azimuths.
    fn hemisphere(axis: usize, up: bool, n: usize) -> Vec<([f64; 3], f64, f64)> {
        let na = 4 * n;
        let (a, b) = ((axis + 1) % 3, (axis + 2) % 3);
        let mut v = Vec::with_capacity(n * na);
        for (mu, wm) in gauss(n) {
            for j in 0..na {
                let f = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / na as f64;
                let st = (1.0 - mu * mu).max(0.0).sqrt();
                let mut d = [0.0; 3];
                d[axis] = if up { mu } else { -mu };
                d[a] = st * f.cos();
                d[b] = st * f.sin();
                v.push((d, mu, 2.0 * wm / na as f64));
            }
        }
        v
    }

    /// Incident flux (W/m²) at the point `p` on the wall `side` (0 x−, 1
    /// x+, 2 y−, …), with `n` polar and 4 n azimuthal directions.
    pub fn incident(&self, side: usize, p: [f64; 3], n: usize) -> f64 {
        let (mut tr, mut out) = (vec![0.0; self.gases.len()], vec![0.0; self.gases.len()]);
        for (d, mu, w) in Self::hemisphere(side / 2, side.is_multiple_of(2), n) {
            self.look(p, d, w * mu, &mut tr, &mut out);
        }
        out.iter().sum()
    }

    /// The radiative source (W/m³), absorbed minus emitted, at `p`.
    pub fn source(&self, p: [f64; 3], n: usize) -> f64 {
        let (mut tr, mut out) = (vec![0.0; self.gases.len()], vec![0.0; self.gases.len()]);
        for up in [false, true] {
            for (d, _, w) in Self::hemisphere(0, up, n) {
                self.look(p, d, w, &mut tr, &mut out);
            }
        }
        let c = self.cell(self.indices(p));
        let e = crate::SIGMA * self.temperature[c].powi(4);
        self.gases
            .iter()
            .zip(&out)
            .map(|(g, o)| g.kappa[c] * (o - 4.0 * g.cell_weight[c] * e))
            .sum()
    }

    /// Points and weights of a face of the cell `i` normal to `axis`: two
    /// Gauss points per direction, one along z in two dimensions.
    fn face_points(&self, i: [usize; 3], axis: usize, up: bool) -> Vec<([f64; 3], f64)> {
        let h: [f64; 3] = std::array::from_fn(|k| self.size[k] / self.cells[k] as f64);
        let mut v = vec![(std::array::from_fn(|k| (i[k] as f64 + 0.5) * h[k]), 1.0)];
        for (p, _) in &mut v {
            p[axis] = (i[axis] + usize::from(up)) as f64 * h[axis];
        }
        for k in (0..3).filter(|&k| k != axis && !(k == 2 && self.cells[2] == 1)) {
            v = v
                .iter()
                .flat_map(|&(p, w): &([f64; 3], f64)| {
                    gauss(2).into_iter().map(move |(x, a)| {
                        let mut q = p;
                        q[k] = (i[k] as f64 + x) * h[k];
                        (q, w * a)
                    })
                })
                .collect();
        }
        v
    }

    /// Mean incident flux (W/m²) on the wall face in front of the cell that
    /// holds `p`, on the wall `side`.
    pub fn face_incident(&self, side: usize, p: [f64; 3], n: usize) -> f64 {
        let i = self.indices(p);
        self.face_points(i, side / 2, side % 2 == 1)
            .into_iter()
            .map(|(q, w)| w * self.incident(side, q, n))
            .sum()
    }

    /// Mean radiative source (W/m³) of the cell that holds `p`: the net
    /// flux through its faces over its volume. This stays exact where the
    /// gas absorbs strongly and the source varies within the cell.
    pub fn cell_source(&self, p: [f64; 3], n: usize) -> f64 {
        let i = self.indices(p);
        let axes = if self.cells[2] == 1 { 2 } else { 3 };
        let (mut tr, mut out) = (vec![0.0; self.gases.len()], vec![0.0; self.gases.len()]);
        let mut sum = 0.0;
        for axis in 0..axes {
            let h = self.size[axis] / self.cells[axis] as f64;
            for side in [false, true] {
                // looking away from the cell: what comes in; back: what leaves
                for look_up in [false, true] {
                    let sign = if look_up == side { 1.0 } else { -1.0 };
                    let rays = Self::hemisphere(axis, look_up, n);
                    out.fill(0.0);
                    for (q, a) in self.face_points(i, axis, side) {
                        for (d, mu, w) in &rays {
                            self.look(q, *d, a * w * mu, &mut tr, &mut out);
                        }
                    }
                    sum += sign * out.iter().sum::<f64>() / h;
                }
            }
        }
        sum
    }
}
