//! A-priori test of the subgrid models of a large-eddy simulation with an
//! interface (step 38, LM3, D490): `post.apriori`.
//!
//! [`run`] reads a fields file of a run with two fluids on a fine mesh,
//! filters it over blocks of n × n × n cells (the box filter of a mesh n
//! times coarser) and compares what the filter takes away with what the
//! models of `[les.interface]` and `[les.k_equation]` make of the filtered
//! fields on the coarse mesh:
//!
//! - the subgrid flux of the volume fraction τ_α = (αu)‾ − ᾱū against scale
//!   similarity, the bimodal model and, for comparison, gradient diffusion
//!   −Δ²|S| ∇ᾱ with a constant to fit;
//! - the subgrid surface tension per σ, (κ∇α)‾ − κ(ᾱ)∇ᾱ, against scale
//!   similarity, and the power it does on the subgrid motion,
//!   (κ∇α·u)‾ − (κ∇α)‾·ū;
//! - the constants C_k and C_ε of the one-equation model, from the energy
//!   that the subgrid stress takes from the resolved motion and, with the
//!   viscosities, from the dissipation below the filter.
//!
//! Each model has its correlation with the exact term over the cells of the
//! interface (Pearson, all components in one sample), the same for the
//! component along the normal alone (the one that moves the interface), the
//! coefficient of the least-squares fit exact = c · model, which is 1 for a
//! model without a constant to fit, and the ratio of the two root mean
//! squares. The method is that of Hasslberger, Ketterl & Klein, Flow Turb.
//! Combust. 105, 1075 (2020); the formulas are the functions of
//! [`foehncraft_kernels::turb::sgs_interface`] that the solver takes too.
//!
//! The mesh is a box of equal hexahedra. Coarse cells beside a boundary that
//! is not periodic are left out: their stencils have no neighbour there.

// without HDF5 there are no fields to read
#![cfg_attr(not(feature = "hdf5"), allow(dead_code))]

use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_kernels::turb::sgs_interface as si;
use serde::Serialize;
use std::path::{Path, PathBuf};

/// How a model agrees with the exact term.
#[derive(Debug, Clone, Copy, Default, Serialize, schemars::JsonSchema)]
pub struct Agreement {
    /// Correlation coefficient over all components.
    pub correlation: f64,
    /// Correlation coefficient of the component along the interface normal.
    pub correlation_normal: f64,
    /// c of the least-squares fit exact = c · model.
    pub coefficient: f64,
    /// Root mean square of the model over that of the exact term.
    pub rms_ratio: f64,
}

/// The subgrid flux of the volume fraction.
#[derive(Debug, Clone, Copy, Default, Serialize, schemars::JsonSchema)]
pub struct FluxTest {
    /// Root mean square of the exact flux (m/s).
    pub exact_rms: f64,
    /// `volume_fraction_flux = "scale-similarity"`.
    pub scale_similarity: Agreement,
    /// `volume_fraction_flux = "bimodal"`.
    pub bimodal: Agreement,
    /// −Δ²|S| ∇ᾱ, not a model of the solver: its coefficient would be
    /// C_s²/Sc_t; below 0 the flux goes up the gradient.
    pub gradient_diffusion: Agreement,
}

/// The subgrid surface tension.
#[derive(Debug, Clone, Copy, Default, Serialize, schemars::JsonSchema)]
pub struct TensionTest {
    /// Root mean square of the exact force per σ (1/m²).
    pub exact_rms: f64,
    /// The same over that of the resolved force κ(ᾱ)∇ᾱ.
    pub exact_over_resolved: f64,
    /// `surface_tension = "scale-similarity"`.
    pub scale_similarity: Agreement,
    /// The power on the subgrid motion of the same model (one component:
    /// `correlation_normal` repeats `correlation`).
    pub power: Agreement,
}

/// The one-equation model of the subgrid kinetic energy.
#[derive(Debug, Clone, Copy, Default, Serialize, schemars::JsonSchema)]
pub struct EnergyTest {
    /// Coarse cells of the sample.
    pub cells: usize,
    /// Mean subgrid kinetic energy (m²/s²).
    pub k_mean: f64,
    /// C_k that takes the same energy from the resolved motion as the exact
    /// stress.
    pub c_k: f64,
    /// Correlation of the stress −2νS of the model with the exact one.
    pub stress_correlation: f64,
    /// C_ε that gives the dissipation below the filter (with the
    /// viscosities).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub c_epsilon: Option<f64>,
}

/// The test with one filter width.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct Width {
    /// Filter width in cells of the fine mesh.
    pub cells_across: usize,
    /// Filter width Δ (m).
    pub delta: f64,
    /// Coarse cells of the box.
    pub coarse_cells: [usize; 3],
    /// Coarse cells of the interface in the sample (0.01 < ᾱ < 0.99).
    pub interface_cells: usize,
    /// Median cells Δ per diameter of a drop of the curvature of ᾱ there,
    /// 4/(|κ|Δ): below about 4 the curvature is not resolved.
    pub cells_per_drop_diameter: f64,
    /// The subgrid flux of the volume fraction.
    pub volume_fraction_flux: FluxTest,
    /// The subgrid surface tension.
    pub surface_tension: TensionTest,
    /// Over the interface cells.
    pub energy_interface: EnergyTest,
    /// Over the cells of one fluid.
    pub energy_bulk: EnergyTest,
}

/// What [`run`] found.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct Report {
    /// The fields file.
    pub source: PathBuf,
    /// Cells of the fine mesh in x, y and z.
    pub cells: [usize; 3],
    /// Their spacing (m).
    pub spacing: [f64; 3],
    /// One test per filter width.
    pub widths: Vec<Width>,
}

/// The choices of [`run`].
#[derive(Debug, Clone)]
pub struct Options {
    /// Filter widths in cells (none: 2, 4 and 8 where they fit).
    pub widths: Vec<usize>,
    /// Periodic directions.
    pub periodic: [bool; 3],
    /// Kinematic viscosities of phase 1 and 2 (m²/s).
    pub viscosity: Option<[f64; 2]>,
    /// Smoothing passes of the curvature on the coarse mesh (`[vof]
    /// smoothing`).
    pub smoothing: usize,
    /// The same on the fine mesh: more, because the curvature of a volume
    /// fraction that jumps within a cell scatters more the finer the mesh.
    pub smoothing_fine: usize,
}

fn err(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::DATA_EXPORT, msg))
}

type V3 = [f64; 3];

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A box of equal cells, x fastest.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Grid {
    pub(crate) n: [usize; 3],
    pub(crate) h: V3,
    pub(crate) periodic: [bool; 3],
}

impl Grid {
    pub(crate) fn len(&self) -> usize {
        self.n.iter().product()
    }

    /// The volume of a cell.
    pub(crate) fn volume(&self) -> f64 {
        self.h.iter().product()
    }

    /// The grid with blocks of `m` x `m` x `m` cells for one, and the block
    /// of each cell.
    pub(crate) fn coarser(&self, m: usize) -> (Self, Vec<usize>) {
        let coarse = Self {
            n: self.n.map(|n| n / m),
            h: self.h.map(|h| h * m as f64),
            periodic: self.periodic,
        };
        let parent = (0..self.len())
            .map(|c| coarse.at(self.index(c).map(|i| i / m)))
            .collect();
        (coarse, parent)
    }

    fn at(&self, i: [usize; 3]) -> usize {
        i[0] + self.n[0] * (i[1] + self.n[1] * i[2])
    }

    pub(crate) fn index(&self, c: usize) -> [usize; 3] {
        [
            c % self.n[0],
            c / self.n[0] % self.n[1],
            c / (self.n[0] * self.n[1]),
        ]
    }

    /// The neighbour of `c` in direction `d` (`up` or down), `c` itself at a
    /// boundary (zero gradient).
    fn next(&self, c: usize, d: usize, up: bool) -> usize {
        let mut i = self.index(c);
        let n = self.n[d];
        i[d] = match (up, i[d]) {
            (true, k) if k + 1 < n => k + 1,
            (true, _) if self.periodic[d] => 0,
            (false, k) if k > 0 => k - 1,
            (false, _) if self.periodic[d] => n - 1,
            (_, k) => k,
        };
        self.at(i)
    }

    /// A cell beside a boundary that is not periodic.
    fn at_boundary(&self, c: usize) -> bool {
        let i = self.index(c);
        (0..3).any(|d| !self.periodic[d] && (i[d] == 0 || i[d] + 1 == self.n[d]))
    }

    /// The cell and its six neighbours.
    pub(crate) fn stencil(&self, c: usize) -> [usize; 7] {
        let f = |d, up| self.next(c, d, up);
        [
            c,
            f(0, false),
            f(0, true),
            f(1, false),
            f(1, true),
            f(2, false),
            f(2, true),
        ]
    }

    pub(crate) fn gradient(&self, a: &[f64], c: usize) -> V3 {
        std::array::from_fn(|d| {
            (a[self.next(c, d, true)] - a[self.next(c, d, false)]) / (2.0 * self.h[d])
        })
    }

    /// One pass of the smoothing of the curvature: the mean of the values
    /// at the faces weighted with their areas.
    fn smooth(&self, a: &[f64]) -> Vec<f64> {
        let v = self.h[0] * self.h[1] * self.h[2];
        let area = self.h.map(|h| v / h);
        let sum = 2.0 * (area[0] + area[1] + area[2]);
        (0..self.len())
            .map(|c| {
                let mut s = 0.0;
                for (d, area) in area.iter().enumerate() {
                    for up in [false, true] {
                        s += area * 0.5 * (a[c] + a[self.next(c, d, up)]);
                    }
                }
                s / sum
            })
            .collect()
    }
}

/// The interface of a field of α on its grid.
struct Interface {
    grad: Vec<V3>,
    norm: Vec<f64>,
    kappa: Vec<f64>,
}

impl Interface {
    fn of(g: &Grid, alpha: &[f64], passes: usize) -> Self {
        let mut s = alpha.to_vec();
        for _ in 0..passes {
            s = g.smooth(&s);
        }
        let grad: Vec<V3> = (0..g.len()).map(|c| g.gradient(&s, c)).collect();
        let norm: Vec<f64> = grad.iter().map(|&v| dot(v, v).sqrt()).collect();
        let tiny = 1e-6 / g.h[0].max(g.h[1]).max(g.h[2]);
        // κ = −∇·(∇α̃/|∇α̃|), the normal of a face from the mean gradient of
        // its cells with the difference across it
        let kappa = (0..g.len())
            .map(|c| {
                if norm[c] <= tiny {
                    return 0.0;
                }
                let mut k = 0.0;
                for d in 0..3 {
                    for up in [false, true] {
                        let n = g.next(c, d, up);
                        let mut m: V3 = std::array::from_fn(|i| 0.5 * (grad[c][i] + grad[n][i]));
                        let sign = if up { 1.0 } else { -1.0 };
                        if n != c {
                            m[d] = sign * (s[n] - s[c]) / g.h[d];
                        }
                        let l = dot(m, m).sqrt();
                        if l > tiny {
                            k -= sign * m[d] / l / g.h[d];
                        }
                    }
                }
                k
            })
            .collect();
        Self { grad, norm, kappa }
    }
}

/// Sums of the pairs (exact, model).
#[derive(Debug, Clone, Copy, Default)]
struct Pairs {
    n: f64,
    e: f64,
    m: f64,
    ee: f64,
    mm: f64,
    em: f64,
}

impl Pairs {
    fn add(&mut self, e: f64, m: f64) {
        self.n += 1.0;
        self.e += e;
        self.m += m;
        self.ee += e * e;
        self.mm += m * m;
        self.em += e * m;
    }

    fn correlation(&self) -> f64 {
        let n = self.n.max(1.0);
        let (ce, cm) = (self.ee - self.e * self.e / n, self.mm - self.m * self.m / n);
        let q = (ce * cm).sqrt();
        if q > 0.0 {
            (self.em - self.e * self.m / n) / q
        } else {
            0.0
        }
    }

    fn exact_rms(&self) -> f64 {
        (self.ee / self.n.max(1.0)).sqrt()
    }

    fn agreement(&self, normal: &Pairs) -> Agreement {
        let over = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
        Agreement {
            correlation: self.correlation(),
            correlation_normal: normal.correlation(),
            coefficient: over(self.em, self.mm),
            rms_ratio: over(self.mm, self.ee).sqrt(),
        }
    }
}

/// The pairs of a vector and of its component along the normal.
#[derive(Debug, Clone, Copy, Default)]
struct VectorPairs {
    all: Pairs,
    normal: Pairs,
}

impl VectorPairs {
    fn add(&mut self, e: V3, m: V3, n: V3) {
        for i in 0..3 {
            self.all.add(e[i], m[i]);
        }
        self.normal.add(dot(e, n), dot(m, n));
    }

    fn agreement(&self) -> Agreement {
        self.all.agreement(&self.normal)
    }
}

/// The sums of the constants of the one-equation model.
#[derive(Debug, Clone, Copy, Default)]
struct EnergySums {
    cells: usize,
    k: f64,
    taken: f64,
    model: f64,
    stress: Pairs,
    dissipation: f64,
    decay: f64,
}

impl EnergySums {
    fn test(&self, viscous: bool) -> EnergyTest {
        let over = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
        EnergyTest {
            cells: self.cells,
            k_mean: over(self.k, self.cells as f64),
            c_k: over(self.taken, self.model),
            stress_correlation: self.stress.correlation(),
            c_epsilon: viscous.then(|| over(self.dissipation, self.decay)),
        }
    }
}

/// The fine fields.
pub(crate) struct Fields {
    pub(crate) grid: Grid,
    pub(crate) alpha: Vec<f64>,
    pub(crate) u: [Vec<f64>; 3],
}

fn strain(g: [V3; 3]) -> [V3; 3] {
    let t = (g[0][0] + g[1][1] + g[2][2]) / 3.0;
    std::array::from_fn(|i| {
        std::array::from_fn(|j| 0.5 * (g[i][j] + g[j][i]) - if i == j { t } else { 0.0 })
    })
}

fn double(a: &[V3; 3], b: &[V3; 3]) -> f64 {
    (0..3).map(|i| dot(a[i], b[i])).sum()
}

/// Scale similarity on the stencil of `c`: s·(⟨ab⟩ − ⟨a⟩⟨b⟩) with the
/// weights `w` of the mean.
fn similarity(
    s: f64,
    cells: &[usize; 7],
    w: impl Fn(usize) -> f64,
    a: impl Fn(usize) -> f64,
    b: impl Fn(usize) -> f64,
) -> f64 {
    let (mut sw, mut sa, mut sb, mut sab) = (0.0, 0.0, 0.0, 0.0);
    let (a0, b0) = (a(cells[0]), b(cells[0]));
    for &c in cells {
        let (w, a, b) = (w(c), a(c) - a0, b(c) - b0);
        sw += w;
        sa += w * a;
        sb += w * b;
        sab += w * a * b;
    }
    if sw > 0.0 {
        s * (sab / sw - sa / sw * (sb / sw))
    } else {
        0.0
    }
}

fn width(f: &Fields, m: usize, o: &Options) -> Result<Width> {
    let g = &f.grid;
    if m < 2 || g.n.iter().any(|&n| n % m != 0 || n / m < 3) {
        return Err(err(format!(
            "a filter of {m} cells does not divide {} x {} x {} cells into at least 3 blocks each way",
            g.n[0], g.n[1], g.n[2]
        )));
    }
    let (coarse, parent) = g.coarser(m);
    let nc = coarse.len();
    let block = 1.0 / (m * m * m) as f64;
    let mean = |v: &dyn Fn(usize) -> f64| -> Vec<f64> {
        let mut s = vec![0.0; nc];
        for (c, &p) in parent.iter().enumerate() {
            s[p] += v(c);
        }
        s.iter_mut().for_each(|s| *s *= block);
        s
    };
    let (a, u) = (&f.alpha, &f.u);
    let fine = Interface::of(g, a, o.smoothing_fine);
    let grad_a: Vec<V3> = (0..g.len()).map(|c| g.gradient(a, c)).collect();
    let force = |c: usize, i: usize| fine.kappa[c] * grad_a[c][i];
    // the filtered fields
    let am = mean(&|c| a[c]);
    let um: [Vec<f64>; 3] = std::array::from_fn(|i| mean(&|c| u[i][c]));
    let aum: [Vec<f64>; 3] = std::array::from_fn(|i| mean(&|c| a[c] * u[i][c]));
    let uum: [[Vec<f64>; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if j < i {
                Vec::new()
            } else {
                mean(&|c| u[i][c] * u[j][c])
            }
        })
    });
    let fm: [Vec<f64>; 3] = std::array::from_fn(|i| mean(&|c| force(c, i)));
    let fum = mean(&|c| (0..3).map(|i| force(c, i) * u[i][c]).sum());
    let coarse_i = Interface::of(&coarse, &am, o.smoothing);
    // 2ν s:s of the fine field
    let phi = o.viscosity.map(|nu| {
        mean(&|c| {
            let s = strain(std::array::from_fn(|i| g.gradient(&u[i], c)));
            2.0 * (a[c] * nu[0] + (1.0 - a[c]) * nu[1]) * double(&s, &s)
        })
    });

    let delta = (coarse.h[0] * coarse.h[1] * coarse.h[2]).cbrt();
    // the second moment of the stencil: 2h² per direction over 7 cells
    let m2 = 2.0 * dot(coarse.h, coarse.h) / 7.0;
    let s = si::similarity_scale(delta, m2);
    let tiny = 1e-6 / delta;
    let (mut fs, mut fb, mut fg) = (
        VectorPairs::default(),
        VectorPairs::default(),
        VectorPairs::default(),
    );
    let (mut ts, mut tp, mut resolved) = (VectorPairs::default(), Pairs::default(), 0.0);
    let mut energy = [EnergySums::default(); 2];
    let mut resolution = Vec::new();
    for c in 0..nc {
        if coarse.at_boundary(c) {
            continue;
        }
        let cells = coarse.stencil(c);
        let gu: [V3; 3] = std::array::from_fn(|i| coarse.gradient(&um[i], c));
        let st = strain(gu);
        let s2 = 2.0 * double(&st, &st);
        let at_interface = am[c] > 0.01 && am[c] < 0.99;
        // the one-equation model
        let tau: [V3; 3] = std::array::from_fn(|i| {
            std::array::from_fn(|j| uum[i.min(j)][i.max(j)][c] - um[i][c] * um[j][c])
        });
        let k = (0.5 * (tau[0][0] + tau[1][1] + tau[2][2])).max(0.0);
        let nu = si::k_viscosity(1.0, delta, k);
        let e = &mut energy[usize::from(!at_interface)];
        e.cells += 1;
        e.k += k;
        e.taken -= double(&tau, &st);
        e.model += nu * s2;
        for i in 0..3 {
            for j in 0..3 {
                let iso = if i == j { 2.0 / 3.0 * k } else { 0.0 };
                e.stress.add(tau[i][j] - iso, -2.0 * nu * st[i][j]);
            }
        }
        if let (Some(p), Some(v)) = (&phi, o.viscosity) {
            let nu = am[c] * v[0] + (1.0 - am[c]) * v[1];
            e.dissipation += p[c] - nu * s2;
            e.decay += k * k.sqrt() / delta;
        }
        if !at_interface {
            continue;
        }
        let gn = coarse_i.norm[c];
        let normal = if gn > tiny {
            coarse_i.grad[c].map(|x| x / gn)
        } else {
            [0.0; 3]
        };
        if coarse_i.kappa[c] != 0.0 {
            resolution.push(4.0 / (coarse_i.kappa[c].abs() * delta));
        }
        // the flux of the volume fraction
        let exact: V3 = std::array::from_fn(|i| aum[i][c] - am[c] * um[i][c]);
        fs.add(
            exact,
            std::array::from_fn(|i| similarity(s, &cells, |_| 1.0, |n| am[n], |n| um[i][n])),
            normal,
        );
        fb.add(
            exact,
            si::bimodal_flux(si::C_BIMODAL, am[c], coarse_i.grad[c], gn, tiny, delta, &gu),
            normal,
        );
        let ga = coarse.gradient(&am, c);
        fg.add(exact, ga.map(|x| -delta * delta * s2.sqrt() * x), normal);
        // the surface tension
        let own: V3 = std::array::from_fn(|i| coarse_i.kappa[c] * ga[i]);
        let exact: V3 = std::array::from_fn(|i| fm[i][c] - own[i]);
        resolved += dot(own, own);
        let ci = &coarse_i;
        let w = cells.iter().map(|&n| ci.norm[n]).sum::<f64>() / 7.0;
        let model: V3 = if w > tiny {
            // ⟨κ∇α̃⟩ − κ̂⟨∇α̃⟩ with κ̂ the mean weighted with |∇α̃|
            std::array::from_fn(|i| {
                w * similarity(
                    s,
                    &cells,
                    |n| ci.norm[n],
                    |n| ci.kappa[n],
                    |n| ci.grad[n][i] / ci.norm[n].max(tiny),
                )
            })
        } else {
            [0.0; 3]
        };
        ts.add(exact, model, normal);
        let power = fum[c] - (0..3).map(|i| fm[i][c] * um[i][c]).sum::<f64>();
        let model = (0..3)
            .map(|i| {
                similarity(
                    s,
                    &cells,
                    |_| 1.0,
                    |n| ci.kappa[n] * ci.grad[n][i],
                    |n| um[i][n],
                )
            })
            .sum();
        tp.add(power, model);
    }
    resolution.sort_by(f64::total_cmp);
    let rms = ts.all.exact_rms();
    // (per component, as `exact_rms`)
    let own = (resolved / (3.0 * ts.normal.n).max(1.0)).sqrt();
    Ok(Width {
        cells_across: m,
        delta,
        coarse_cells: coarse.n,
        interface_cells: energy[0].cells,
        cells_per_drop_diameter: resolution.get(resolution.len() / 2).copied().unwrap_or(0.0),
        volume_fraction_flux: FluxTest {
            exact_rms: fs.all.exact_rms(),
            scale_similarity: fs.agreement(),
            bimodal: fb.agreement(),
            gradient_diffusion: fg.agreement(),
        },
        surface_tension: TensionTest {
            exact_rms: rms,
            exact_over_resolved: if own > 0.0 { rms / own } else { 0.0 },
            scale_similarity: ts.agreement(),
            power: tp.agreement(&tp),
        },
        energy_interface: energy[0].test(phi.is_some()),
        energy_bulk: energy[1].test(phi.is_some()),
    })
}

/// Puts the cells of a mesh of equal hexahedra in order: the grid and, for
/// each of its cells, the cell of the mesh.
fn order(x: &[V3], volume: &[f64], periodic: [bool; 3]) -> Result<(Grid, Vec<usize>)> {
    let refuse = |what: String| {
        err(format!(
            "the a-priori test needs a box of equal hexahedra: {what}"
        ))
    };
    let nc = x.len();
    let typical = volume.iter().sum::<f64>() / nc.max(1) as f64;
    if let Some(v) = volume.iter().find(|v| (*v / typical - 1.0).abs() > 1e-6) {
        return Err(refuse(format!("cells of {v:e} and {typical:e} m³")));
    }
    let (mut n, mut h, mut lo) = ([1; 3], [0.0; 3], [0.0; 3]);
    for d in 0..3 {
        let mut v: Vec<f64> = x.iter().map(|x| x[d]).collect();
        v.sort_by(f64::total_cmp);
        let (a, b) = (v[0], v[nc - 1]);
        let gap = 1e-6 * (b - a);
        n[d] = 1 + v.windows(2).filter(|w| w[1] - w[0] > gap).count();
        if n[d] < 3 {
            return Err(refuse(format!(
                "{} cells in direction {}",
                n[d],
                ["x", "y", "z"][d]
            )));
        }
        (h[d], lo[d]) = ((b - a) / (n[d] - 1) as f64, a);
    }
    let grid = Grid { n, h, periodic };
    if grid.len() != nc {
        return Err(refuse(format!(
            "{nc} cells do not fill {} x {} x {}",
            n[0], n[1], n[2]
        )));
    }
    let mut cell = vec![usize::MAX; nc];
    for (c, x) in x.iter().enumerate() {
        let i: V3 = std::array::from_fn(|d| (x[d] - lo[d]) / h[d]);
        if i.iter().any(|i| (i - i.round()).abs() > 1e-3) {
            return Err(refuse("the spacing changes".into()));
        }
        cell[grid.at(i.map(|i| i.round() as usize))] = c;
    }
    if cell.contains(&usize::MAX) {
        return Err(refuse("two cells at one place".into()));
    }
    Ok((grid, cell))
}

/// Reads the fields file `source` of a box of equal hexahedra: α, the
/// velocity, and the cell fields of `more` that the file has.
#[cfg(feature = "hdf5")]
pub(crate) fn read(
    source: &Path,
    periodic: [bool; 3],
    more: &[&str],
) -> Result<(Fields, Vec<Option<Vec<f64>>>)> {
    use foehncraft_mesh::Geometry;
    use foehncraft_mesh::format::vtkhdf;
    let bad = |e: String| err(format!("{}: {e}", source.display()));
    let mf = vtkhdf::read_file(source, &Default::default()).map_err(|e| bad(e.to_string()))?;
    let geo = Geometry::compute(&mf.mesh);
    let nc = mf.mesh.n_cells;
    let names = ["volume_fraction", "velocity_x", "velocity_y", "velocity_z"];
    let v = vtkhdf::read_cell_fields(source, &names).map_err(|e| bad(e.to_string()))?;
    let (grid, cell) = order(&geo.cell_centroid[..nc], &geo.cell_volume[..nc], periodic)?;
    let sorted = |v: &[f64], name: &str| -> Result<Vec<f64>> {
        if v.len() != nc {
            return Err(bad(format!("field `{name}` does not fit the mesh")));
        }
        Ok(cell.iter().map(|&c| v[c]).collect())
    };
    let mut v = (v.iter().zip(names))
        .map(|(v, n)| sorted(v, n))
        .collect::<Result<Vec<_>>>()?
        .into_iter();
    let mut take = || v.next().unwrap_or_default();
    let f = Fields {
        grid,
        alpha: take(),
        u: [take(), take(), take()],
    };
    let more = more
        .iter()
        .map(|n| {
            let v = vtkhdf::read_cell_fields(source, &[n]).ok()?;
            sorted(v.first()?, n).ok()
        })
        .collect();
    Ok((f, more))
}

/// Reads `source` and tests the models with every filter width of `o`.
#[cfg(feature = "hdf5")]
pub fn run(source: &Path, o: &Options) -> Result<Report> {
    let (f, _) = read(source, o.periodic, &[])?;
    let grid = f.grid;
    let fits = |m: &usize| grid.n.iter().all(|n| n % m == 0 && n / m >= 3);
    let widths = match &o.widths[..] {
        [] => [2, 4, 8].into_iter().filter(fits).collect(),
        w => w.to_vec(),
    };
    Ok(Report {
        source: source.to_path_buf(),
        cells: grid.n,
        spacing: grid.h,
        widths: (widths.iter())
            .map(|&m| width(&f, m, o))
            .collect::<Result<_>>()?,
    })
}

/// Without HDF5 there is no fields file.
#[cfg(not(feature = "hdf5"))]
pub fn run(source: &Path, _o: &Options) -> Result<Report> {
    Err(err(format!(
        "{}: the a-priori test needs the `hdf5` feature",
        source.display()
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn options() -> Options {
        Options {
            widths: vec![4],
            periodic: [true; 3],
            viscosity: Some([1e-3, 1e-3]),
            smoothing: 2,
            smoothing_fine: 4,
        }
    }

    fn fields(n: usize, alpha: impl Fn(V3) -> f64, u: impl Fn(V3) -> V3) -> Fields {
        let h = 1.0 / n as f64;
        let grid = Grid {
            n: [n; 3],
            h: [h; 3],
            periodic: [true; 3],
        };
        let x = |c| grid.index(c).map(|i| (i as f64 + 0.5) * h);
        Fields {
            grid,
            alpha: (0..grid.len()).map(|c| alpha(x(c))).collect(),
            u: std::array::from_fn(|i| (0..grid.len()).map(|c| u(x(c))[i]).collect()),
        }
    }

    const W: f64 = std::f64::consts::TAU;

    /// Smooth fields: the leading order of the filter is exact, so scale
    /// similarity needs no constant.
    #[test]
    fn scale_similarity_is_exact_for_smooth_fields() {
        let f = fields(
            64,
            |x| 0.5 + 0.4 * (W * x[0]).sin() * (W * x[1]).cos(),
            |x| {
                [
                    (W * x[1]).sin() + 0.3 * (W * x[0]).cos(),
                    (W * x[2]).sin(),
                    (W * x[0]).sin(),
                ]
            },
        );
        let w = width(&f, 4, &options()).expect("a filter of four cells");
        let a = w.volume_fraction_flux.scale_similarity;
        assert!(a.correlation > 0.99, "{a:?}");
        assert!((a.coefficient - 1.0).abs() < 0.1, "{a:?}");
        assert_eq!(w.coarse_cells, [16; 3]);
    }

    /// Two fluids at planes in a shear flow: the bimodal model needs no
    /// constant.
    #[test]
    fn the_bimodal_flux_is_exact_at_planes() {
        // the planes cut cells of 1/8 in the middle, the shear is ±1 there
        // and turns two cells away
        let f = fields(
            32,
            |x| f64::from((0.3125..0.8125).contains(&x[0])),
            |x| [0.0, 0.5 - (x[0] - 0.5625).abs(), 0.0],
        );
        let mut o = options();
        o.smoothing = 0;
        let w = width(&f, 4, &o).expect("a filter of four cells");
        assert_eq!(w.interface_cells, 2 * 64);
        let e = w.volume_fraction_flux;
        // τ = ½·¼·Δ·1 in one of the three components
        assert!(
            (e.exact_rms - 0.125 / 8.0 / 3f64.sqrt()).abs() < 1e-12,
            "{e:?}"
        );
        assert!((e.bimodal.coefficient - 1.0).abs() < 1e-9, "{e:?}");
        assert!((e.bimodal.rms_ratio - 1.0).abs() < 1e-9, "{e:?}");
        assert!(e.bimodal.correlation > 0.999, "{e:?}");
    }

    /// A drop: the curvature of the fine mesh is 2/R, and the energies of a
    /// fluid at rest are zero.
    #[test]
    fn a_drop_at_rest_has_its_curvature_and_no_energy() {
        let r = 0.3;
        let n = 48;
        let f = fields(
            n,
            |x| {
                let d = x.iter().map(|x| (x - 0.5).powi(2)).sum::<f64>().sqrt();
                (0.5 + (r - d) * n as f64).clamp(0.0, 1.0)
            },
            |_| [0.0; 3],
        );
        let i = Interface::of(&f.grid, &f.alpha, 4);
        let (mut s, mut w) = (0.0, 0.0);
        for (c, a) in f.alpha.iter().enumerate() {
            if *a > 0.01 && *a < 0.99 {
                s += i.kappa[c];
                w += 1.0;
            }
        }
        assert!(
            (s / w / (2.0 / r) - 1.0).abs() < 0.08,
            "{}",
            s / w * r / 2.0
        );
        let w = width(&f, 2, &options()).expect("two cells");
        assert_eq!(w.energy_interface.k_mean, 0.0);
        assert!(w.cells_per_drop_diameter > 10.0);
    }

    #[test]
    fn a_mesh_that_is_no_box_of_equal_cells_is_refused() {
        let x: Vec<V3> = (0..27)
            .map(|c| [c % 3, c / 3 % 3, c / 9].map(|i| i as f64))
            .collect();
        let v = vec![1.0; 27];
        let (g, cell) = order(&x, &v, [false; 3]).expect("a box");
        assert_eq!((g.n, g.h), ([3; 3], [1.0; 3]));
        assert_eq!(cell, (0..27).collect::<Vec<_>>());
        assert!(order(&x[..26], &v[..26], [false; 3]).is_err());
        let mut w = v.clone();
        w[3] = 2.0;
        assert!(order(&x, &w, [false; 3]).is_err());
        let mut y = x.clone();
        y.iter_mut()
            .filter(|x| x[0] == 2.0)
            .for_each(|x| x[0] = 2.5);
        assert!(order(&y, &v, [false; 3]).is_err());
    }
}
