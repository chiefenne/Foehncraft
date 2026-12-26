//! The spreading of the exchange over a sphere of fixed radius (Spray A,
//! SA4 part 2, D316; after the spherical volume interaction of Torelli,
//! D'Errico, Lucchini, Ikonomou and McDavid 2014).
//!
//! In the point-source form a parcel sees the gas of its own cell and gives
//! its momentum, heat and vapour to that cell alone, so near a nozzle the
//! gas a drop sees, and with it the drag, follows the cell size. With
//! `[spray.coupling] spreading_radius = R` both go over the cells within R
//! of the parcel's cell, a length of the physics instead of the mesh.
//!
//! **Weights (own form).** For the parcels of cell c, cell j has the weight
//! g_cj = V_j f_cj / Σ_l V_l f_cl, with f_cj the share of cell j inside the
//! sphere of radius R about the centre of c, taken as the linear ramp
//! f = clamp((R − |x_j − x_c|)/h_j + 1/2, 0, 1), h_j = V_j^(1/3), so that a
//! cell enters the sphere smoothly. The weights of a cell add up to one.
//! The sphere has its centre at the cell, not at the parcel: the records of
//! a pass stay one per sub-step and cell (D249) and only the sums per cell
//! are spread.
//!
//! **Gas seen.** φ̄_c = Σ_j g_cj φ_j for every quantity of the gas state,
//! with the gradient of the velocity averaged the same way.
//!
//! **Sources.** Every sum over the records of cell c goes to the cells j
//! with the share g_cj, the slopes as well: cell j holds
//! S_j = E_j − β_j (φ_j − φ_j*), E_j = Σ_c g_cj E_c, β_j = Σ_c g_cj β_c.
//! The slope stays on the diagonal, and the closing step (D250) gives the
//! parcels of c the change of the gas they see, Δφ̄_c = Σ_j g_cj Δφ_j:
//!
//! ```text
//! Σ_j β_j Δφ_j = Σ_j Σ_c g_cj β_c Δφ_j = Σ_c β_c Δφ̄_c,
//! ```
//!
//! so gas and parcels book the same amount (to round-off), whatever the
//! number of passes.
//!
//! **Mirror planes.** Where the sphere crosses a symmetry plane or a slip
//! wall, the whole spray has gas and parcels beyond it. The mirror images
//! of cell j across the planes near c take part with their own weights: a
//! scalar counts with the sum of them, a vector with the sum of the
//! reflected ones, M_cj = Σ_m g_cj^m R_m. The impulse of the parcels goes
//! to the gas with M_cjᵀ; what a mirror pair cancels is the force on the
//! plane ([`Spreading::spread`] returns it for the books). Other
//! boundaries cut the sphere, and the weights inside add up to one.
//!
//! Sums run over the cells in ascending order, so the numbers do not depend
//! on the threads (D247).

use crate::coupling::CellSources;
use crate::spray::{Env, Gas, GasState, Image, MirrorPlane, mirror_images_within};
use anyhow::{Result, bail};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::OnceLock;

/// The most images of the mirror planes near a cell (a wedge of 5° and its
/// images make 72).
const MAX_IMAGES: usize = 720;

/// The weights of one cell.
#[derive(Debug, Clone, Default)]
pub struct Row {
    /// The cells within the sphere, ascending.
    pub cells: Vec<u32>,
    /// g_cj: they add up to one.
    pub g: Vec<f64>,
    /// Where the sphere crosses a mirror plane, the share of every image:
    /// the entry of `cells`, the image and its weight (else empty).
    parts: Vec<(u32, u32, f64)>,
    /// The images of `parts`.
    images: std::sync::Arc<Vec<Image>>,
}

impl Row {
    /// Σ_j g_j φ(j) of a scalar given at the entries of the row.
    fn mean(&self, f: impl Fn(u32) -> f64) -> f64 {
        self.cells.iter().zip(&self.g).map(|(&j, g)| g * f(j)).sum()
    }
}

/// The weights of the spreading on a mesh, made per cell when first asked
/// for and kept.
pub struct Spreading {
    radius: f64,
    /// Where the gas a cell sees is centred: the cell centre, in a dense
    /// flow the mean place of its weights.
    centroid: Vec<[f64; 3]>,
    /// The cell centres where `centroid` holds other places.
    own: Option<Vec<[f64; 3]>>,
    volume: Vec<f64>,
    /// V^(1/3) and its largest value.
    h: Vec<f64>,
    h_max: f64,
    /// The cells by their size: a grid of cubes for every octave of the
    /// cell size above the radius.
    grids: Vec<SizeGrid>,
    planes: Vec<MirrorPlane>,
    /// The images of every set of planes (bit mask) that a cell is near.
    images: std::sync::Mutex<HashMap<u64, std::sync::Arc<Vec<Image>>>>,
    rows: Vec<OnceLock<Row>>,
}

/// The cells of one octave of sizes by the cube their centre is in. The
/// cube is as wide as the farthest such cell can lie from the centre of a
/// sphere it takes part in, so a sphere looks into 3³ cubes.
struct SizeGrid {
    edge: f64,
    cubes: HashMap<[i64; 3], Vec<u32>>,
}

/// The grids of the cells of sizes `h` about `x` for the radius `r`.
fn size_grids(x: &[[f64; 3]], h: &[f64], r: f64) -> Vec<SizeGrid> {
    let mut out: std::collections::BTreeMap<i32, SizeGrid> = std::collections::BTreeMap::new();
    for (c, (x, &h)) in x.iter().zip(h).enumerate() {
        // sizes up to 2^k r
        let k = ((h / r).log2().ceil() as i32).max(0);
        let g = out.entry(k).or_insert_with(|| SizeGrid {
            edge: r * (1.0 + 0.5 * f64::from(k).exp2()) * (1.0 + 1e-12),
            cubes: HashMap::new(),
        });
        g.cubes.entry(cube(*x, g.edge)).or_default().push(c as u32);
    }
    out.into_values().collect()
}

impl Spreading {
    /// The spreading over the radius `radius` (m) on the mesh of `env`,
    /// with the mirror planes `planes` (`spray::flat_mirrors`).
    pub fn new(env: &Env, planes: Vec<MirrorPlane>, radius: f64) -> Result<Self> {
        let n = env.geo.cell_volume.len();
        let h: Vec<f64> = env.geo.cell_volume.iter().map(|v| v.cbrt()).collect();
        let h_max = h.iter().copied().fold(0.0, f64::max);
        if !(radius > 0.0 && radius.is_finite()) {
            bail!("the spreading radius must be positive");
        }
        if planes.len() > 64 {
            bail!("the spreading takes at most 64 mirror planes");
        }
        let grids = size_grids(&env.geo.cell_centroid, &h, radius);
        let s = Self {
            radius,
            centroid: env.geo.cell_centroid.clone(),
            own: None,
            volume: env.geo.cell_volume.clone(),
            h,
            h_max,
            grids,
            planes,
            images: std::sync::Mutex::new(HashMap::new()),
            rows: (0..n).map(|_| OnceLock::new()).collect(),
        };
        // every set of planes a cell is near must close to a finite group
        for c in 0..n {
            if s.images_of(s.near(c)).is_none() {
                bail!(
                    "the symmetry planes and slip walls within the spreading radius of the cell \
                     at {:?} have no finite set of mirror images (parallel planes, or an angle \
                     that is not 180°/n): choose a smaller spreading_radius or a domain that is \
                     not cut there",
                    s.centroid[c]
                );
            }
        }
        Ok(s)
    }

    /// The exchange of a dense flow (`dense::Deposit::exchange`): the cells
    /// `of` with parcels have the weights `rows`, every other cell keeps its
    /// own exchange. The gas a cell sees is linear about the mean place of
    /// its weights.
    pub(crate) fn of_rows(env: &Env, of: Vec<(u32, Vec<u32>, Vec<f64>)>) -> Self {
        let mut centroid = env.geo.cell_centroid.clone();
        let rows: Vec<OnceLock<Row>> = (0..centroid.len()).map(|_| OnceLock::new()).collect();
        for (c, cells, g) in of {
            centroid[c as usize] = std::array::from_fn(|k| {
                cells
                    .iter()
                    .zip(&g)
                    .map(|(&j, g)| g * env.geo.cell_centroid[j as usize][k])
                    .sum()
            });
            let _ = rows[c as usize].set(Row {
                cells,
                g,
                ..Row::default()
            });
        }
        Self {
            radius: 0.0,
            centroid,
            own: Some(env.geo.cell_centroid.clone()),
            volume: env.geo.cell_volume.clone(),
            h: env.geo.cell_volume.iter().map(|v| v.cbrt()).collect(),
            h_max: 0.0,
            grids: Vec::new(),
            planes: Vec::new(),
            images: std::sync::Mutex::new(HashMap::new()),
            rows,
        }
    }

    /// True when the weights belong to the mesh of `env` (its cells did
    /// not move).
    pub fn is_for(&self, env: &Env) -> bool {
        self.volume == env.geo.cell_volume && self.centroid == env.geo.cell_centroid
    }

    /// The centre of cell `c` itself.
    fn place(&self, c: usize) -> [f64; 3] {
        self.own.as_ref().map_or(self.centroid[c], |x| x[c])
    }

    /// The planes within reach of the sphere of cell `c`, as a bit mask.
    fn near(&self, c: usize) -> u64 {
        let x = self.centroid[c];
        let reach = self.radius + 0.5 * self.h_max;
        self.planes.iter().enumerate().fold(0, |m, (k, p)| {
            let d = p.offset - (0..3).map(|i| p.normal[i] * x[i]).sum::<f64>();
            m | (u64::from(d.abs() < reach) << k)
        })
    }

    fn images_of(&self, mask: u64) -> Option<std::sync::Arc<Vec<Image>>> {
        let mut kept = self.images.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(v) = kept.get(&mask) {
            return Some(v.clone());
        }
        let set: Vec<MirrorPlane> = self
            .planes
            .iter()
            .enumerate()
            .filter(|(k, _)| mask >> k & 1 == 1)
            .map(|(_, p)| *p)
            .collect();
        let v = std::sync::Arc::new(mirror_images_within(&set, MAX_IMAGES)?);
        kept.insert(mask, v.clone());
        Some(v)
    }

    /// The weights of cell `c`.
    pub fn row(&self, c: u32) -> &Row {
        self.rows[c as usize].get_or_init(|| self.make(c as usize))
    }

    fn make(&self, c: usize) -> Row {
        if self.grids.is_empty() {
            return Row {
                cells: vec![c as u32],
                g: vec![1.0],
                ..Row::default()
            };
        }
        let mask = self.near(c);
        let one = std::sync::Arc::new(vec![Image::identity()]);
        // (`new` has made every set)
        let images = self.images_of(mask).unwrap_or(one);
        let mut at: Vec<(u32, u32, f64)> = Vec::new();
        for (k, g) in images.iter().enumerate() {
            // the sphere seen from the cells: its centre taken back
            let y = g.back(self.centroid[c]);
            for grid in &self.grids {
                let o = cube(y, grid.edge);
                for n in 0..27i64 {
                    let at_cube = [o[0] + n / 9 - 1, o[1] + n / 3 % 3 - 1, o[2] + n % 3 - 1];
                    for &q in grid.cubes.get(&at_cube).into_iter().flatten() {
                        let x = self.centroid[q as usize];
                        let d =
                            ((x[0] - y[0]).powi(2) + (x[1] - y[1]).powi(2) + (x[2] - y[2]).powi(2))
                                .sqrt();
                        let f = ((self.radius - d) / self.h[q as usize] + 0.5).clamp(0.0, 1.0);
                        if f > 0.0 {
                            at.push((q, k as u32, f * self.volume[q as usize]));
                        }
                    }
                }
            }
        }
        at.sort_unstable_by_key(|a| (a.0, a.1));
        let total: f64 = at.iter().map(|a| a.2).sum();
        let mirrored = at.iter().any(|a| a.1 > 0);
        let mut row = Row::default();
        for (q, k, w) in at {
            let w = w / total;
            if row.cells.last() != Some(&q) {
                row.cells.push(q);
                row.g.push(0.0);
            }
            let last = row.g.len() - 1;
            row.g[last] += w;
            if mirrored {
                row.parts.push((last as u32, k, w));
            }
        }
        if mirrored {
            row.images = images;
        }
        row
    }

    /// The sums `own` of the records, spread over the cells of the spheres;
    /// with the impulse on the mirror planes (kg m/s), Σ own − Σ spread.
    pub fn spread(&self, own: &CellSources) -> (CellSources, [f64; 3]) {
        own.cells.par_iter().for_each(|&c| {
            self.row(c);
        });
        let mut cells: Vec<u32> = own
            .cells
            .iter()
            .flat_map(|&c| self.row(c).cells.iter().copied())
            .collect();
        cells.sort_unstable();
        cells.dedup();
        let mut s = CellSources::zeros(cells);
        let mut plane = [0.0; 3];
        for (k, &c) in own.cells.iter().enumerate() {
            let row = self.row(c);
            let e = own.impulse[k];
            // the impulse of every entry: Mᵀ e at a mirror plane, else g e
            let mut de: Vec<[f64; 3]> = Vec::new();
            if !row.parts.is_empty() {
                de = vec![[0.0; 3]; row.cells.len()];
                for &(l, m, w) in &row.parts {
                    let v = row.images[m as usize].turn_back(e);
                    for (d, v) in de[l as usize].iter_mut().zip(v) {
                        *d += w * v;
                    }
                }
            }
            let mut given = [0.0; 3];
            // (both lists ascend: one walk)
            let mut at = 0usize;
            for (l, (&j, &g)) in row.cells.iter().zip(&row.g).enumerate() {
                at += s.cells[at..].partition_point(|&x| x < j);
                let de = de.get(l).copied().unwrap_or([g * e[0], g * e[1], g * e[2]]);
                for i in 0..3 {
                    s.impulse[at][i] += de[i];
                    given[i] += de[i];
                }
                s.slope[at] += g * own.slope[k];
                s.heat[at] += g * own.heat[k];
                s.heat_slope[at] += g * own.heat_slope[k];
                s.vapour[at] += g * own.vapour[k];
                s.vapour_slope[at] += g * own.vapour_slope[k];
                s.vapour_slope_h[at] += g * own.vapour_slope_h[k];
                s.evaporated[at] += g * own.evaporated[k];
                s.turb[at] += g * own.turb[k];
                s.latent[at] += g * own.latent[k];
                s.vapour_abs[at] += g * own.vapour_abs[k];
                s.latent_abs[at] += g * own.latent_abs[k];
                if j == c {
                    s.records[at] += own.records[k];
                }
            }
            if !row.parts.is_empty() {
                for i in 0..3 {
                    plane[i] += e[i] - given[i];
                }
            }
        }
        (s, plane)
    }

    /// Lets every cell feel its own gas in the sums `s` that [`spread`] made
    /// of `own` (a dense flow): the share of cell c that goes to cell j
    /// meets the gas φ_j of j in place of the mean φ̄_c,
    ///
    /// ```text
    /// S_j ← S_j − Σ_c g_cj β_c (φ_j − φ̄_c),
    /// ```
    ///
    /// which moves momentum, heat and vapour between the cells of a row and
    /// adds nothing (Σ_j g_cj (φ_j − φ̄_c) = 0). The parcels feel the same
    /// sum. Without it a gas velocity that alternates from cell to cell has
    /// no drag in a bed.
    ///
    /// [`spread`]: Self::spread
    pub(crate) fn feel_own_gas(&self, own: &CellSources, s: &mut CellSources, gas: &LocalGas) {
        for (k, &c) in own.cells.iter().enumerate() {
            let row = self.row(c);
            if row.cells.len() < 2 {
                continue;
            }
            let mut mean = [0.0; 5];
            for (&j, g) in row.cells.iter().zip(&row.g) {
                for (m, x) in mean.iter_mut().zip(&gas.0[j as usize]) {
                    *m += g * x;
                }
            }
            let mut at = 0usize;
            for (&j, &g) in row.cells.iter().zip(&row.g) {
                at += s.cells[at..].partition_point(|&x| x < j);
                let x = &gas.0[j as usize];
                for i in 0..3 {
                    s.impulse[at][i] -= g * own.slope[k] * (x[i] - mean[i]);
                }
                let (dt, dy) = (x[3] - mean[3], x[4] - mean[4]);
                // (a gas without temperature or vapour holds NaN there)
                if own.heat_slope[k] != 0.0 {
                    s.heat[at] -= g * own.heat_slope[k] * dt;
                }
                if own.vapour_slope[k] != 0.0 {
                    s.heat[at] -= g * own.vapour_slope_h[k] * dy;
                    s.vapour[at] -= g * own.vapour_slope[k] * dy;
                }
            }
        }
    }

    /// A scalar amount per cell (ascending cells) spread the same way.
    pub fn spread_scalar(&self, own: &[(u32, f64)]) -> Vec<(u32, f64)> {
        let mut out: std::collections::BTreeMap<u32, f64> = std::collections::BTreeMap::new();
        for &(c, v) in own {
            let row = self.row(c);
            for (&j, g) in row.cells.iter().zip(&row.g) {
                *out.entry(j).or_insert(0.0) += g * v;
            }
        }
        out.into_iter().collect()
    }

    /// Σ_j g_cj f(j): a scalar of the gas cells as the parcels of `c` see
    /// it.
    pub fn mean(&self, c: u32, f: impl Fn(u32) -> f64) -> f64 {
        self.row(c).mean(f)
    }
}

fn cube(x: [f64; 3], edge: f64) -> [i64; 3] {
    [
        (x[0] / edge).floor() as i64,
        (x[1] / edge).floor() as i64,
        (x[2] / edge).floor() as i64,
    ]
}

/// The gas at a cell centre with its velocity gradient.
#[derive(Clone, Copy)]
struct CellGas {
    s: GasState,
    grad: [[f64; 3]; 3],
}

/// The gas `inner` averaged over the spheres of a [`Spreading`]: what the
/// parcels see.
pub struct SpreadGas<'a> {
    inner: &'a dyn Gas,
    by: &'a Spreading,
    own: Vec<OnceLock<CellGas>>,
    mean: Vec<OnceLock<CellGas>>,
}

/// The gas of the cells themselves that the parcels of a pass met: the
/// velocity, the temperature and the vapour mass fraction per cell (NaN
/// where none did).
pub struct LocalGas(Vec<[f64; 5]>);

impl<'a> SpreadGas<'a> {
    /// The gas of the cells of all weights made so far.
    pub(crate) fn local(&self) -> LocalGas {
        (self.by.rows.par_iter().filter_map(|r| r.get()))
            .flat_map_iter(|r| r.cells.iter())
            .for_each(|&j| {
                self.own(j);
            });
        LocalGas(
            self.own
                .iter()
                .map(|o| {
                    o.get().map_or([f64::NAN; 5], |g| {
                        let s = &g.s;
                        [s.u[0], s.u[1], s.u[2], s.t, s.y_v]
                    })
                })
                .collect(),
        )
    }

    /// The averaged gas; the cells are averaged when a parcel first needs
    /// them.
    pub fn new(inner: &'a dyn Gas, by: &'a Spreading) -> Self {
        let n = by.volume.len();
        Self {
            inner,
            by,
            own: (0..n).map(|_| OnceLock::new()).collect(),
            mean: (0..n).map(|_| OnceLock::new()).collect(),
        }
    }

    fn own(&self, c: u32) -> &CellGas {
        self.own[c as usize].get_or_init(|| {
            let i = c as usize;
            let x = self.by.place(i);
            let s = self.inner.at(i, x);
            // (the velocity is linear in the cell: its gradient from one
            // step in each direction)
            let h = self.by.h[i];
            let mut grad = [[0.0; 3]; 3];
            for k in 0..3 {
                let mut y = x;
                y[k] += h;
                let v = self.inner.at(i, y).u;
                for (g, (a, b)) in grad.iter_mut().zip(v.iter().zip(s.u)) {
                    g[k] = (a - b) / h;
                }
            }
            CellGas { s, grad }
        })
    }

    fn mean(&self, c: u32) -> &CellGas {
        self.mean[c as usize].get_or_init(|| {
            let row = self.by.row(c);
            let first = self.own(row.cells[0]).s;
            let mut s = GasState {
                u: [0.0; 3],
                rho: 0.0,
                mu: 0.0,
                t: 0.0,
                cp: 0.0,
                k: 0.0,
                tke: 0.0,
                eps: 0.0,
                y_v: 0.0,
                m_gas: 0.0,
                diff: 0.0,
                p0: first.p0,
                void: 0.0,
            };
            let mut grad = [[0.0; 3]; 3];
            for &(l, m, w) in &row.parts {
                // an image: u → R u, ∇u → R ∇u Rᵀ
                let o = self.own(row.cells[l as usize]);
                let r = row.images[m as usize].rotation();
                for i in 0..3 {
                    for a in 0..3 {
                        s.u[i] += w * r[i][a] * o.s.u[a];
                        for k in 0..3 {
                            for b in 0..3 {
                                grad[i][k] += w * r[i][a] * o.grad[a][b] * r[k][b];
                            }
                        }
                    }
                }
            }
            for (&j, &g) in row.cells.iter().zip(&row.g) {
                let o = self.own(j);
                if row.parts.is_empty() {
                    for i in 0..3 {
                        s.u[i] += g * o.s.u[i];
                        for k in 0..3 {
                            grad[i][k] += g * o.grad[i][k];
                        }
                    }
                }
                s.rho += g * o.s.rho;
                s.mu += g * o.s.mu;
                s.t += g * o.s.t;
                s.cp += g * o.s.cp;
                s.k += g * o.s.k;
                s.tke += g * o.s.tke;
                s.eps += g * o.s.eps;
                s.y_v += g * o.s.y_v;
                s.m_gas += g * o.s.m_gas;
                s.diff += g * o.s.diff;
                s.void += g * o.s.void;
            }
            CellGas { s, grad }
        })
    }
}

impl Gas for SpreadGas<'_> {
    fn at(&self, cell: usize, x: [f64; 3]) -> GasState {
        let m = self.mean(cell as u32);
        let c = self.by.centroid[cell];
        let mut s = m.s;
        for (u, g) in s.u.iter_mut().zip(&m.grad) {
            *u += g[0] * (x[0] - c[0]) + g[1] * (x[1] - c[1]) + g[2] * (x[2] - c[2]);
        }
        s
    }
}
