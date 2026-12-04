//! Full-spectrum k-distributions from line-by-line spectra, and the
//! quantities of the full-spectrum correlated-k method (FSCK; Modest &
//! Zhang, J. Heat Transfer 124 (2002) 30–38; Modest, JQSRT 76 (2003)
//! 69–83; Modest & Mazumder, *Radiative Heat Transfer*, 4th ed., 2021,
//! chapter 20).
//!
//! The k-distribution of a gas state φ weighted with the Planck function
//! at the temperature T_p is
//!
//! g(T_p, φ, k) = (1/E_b(T_p)) ∫ E_bη(T_p) H(k − κ_η(φ)) dη,
//!
//! the Planck-weighted fraction of the spectrum where κ_η < k; k(g) is its
//! inverse, a smooth, monotonic function that replaces the spectrum. On a
//! discrete grid it comes from sorting κ_η and accumulating the Planck
//! weights in that order. For a homogeneous isothermal medium the RTE in g
//! with T_p = T is exact.
//!
//! In a non-homogeneous medium the correlated method takes a reference
//! state φ₀ at T₀: for every g₀ the local absorption coefficient is
//! k(T₀, φ; g₀) (the k-distribution of the local state, Planck-weighted at
//! T₀), and the emission carries the stretching factor
//! a(T, T₀, g₀) = dg(T, φ₀, k)/dg(T₀, φ₀, k) at k = k(T₀, φ₀; g₀). Here a
//! is averaged over each quadrature cell of g₀, so Σ wᵢ aᵢ = 1 exactly.

use super::spectrum::{Grid, planck};

/// Gauss–Legendre nodes and weights on [a, b] (Newton on the Legendre
/// polynomial, to rounding).
pub fn gauss_legendre(n: usize, a: f64, b: f64) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    let m = n.div_ceil(2);
    for i in 0..m {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * z * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            let pn = if n == 0 { 1.0 } else { p1 };
            let pm = if n == 1 { 1.0 } else { p0 };
            dp = n as f64 * (z * pn - pm) / (z * z - 1.0);
            let dz = pn / dp;
            z -= dz;
            if dz.abs() < 1e-16 {
                break;
            }
        }
        let wi = 2.0 / ((1.0 - z * z) * dp * dp);
        let (h, c) = (0.5 * (b - a), 0.5 * (b + a));
        x[i] = c - h * z;
        x[n - 1 - i] = c + h * z;
        w[i] = h * wi;
        w[n - 1 - i] = h * wi;
    }
    (x, w)
}

/// A quadrature in g on [0, 1]: Gauss–Legendre on [0, split] and on
/// [split, 1] with `n/2` points each, which puts half of the points into
/// the steep top of k(g) where the strong line centres are.
#[derive(Debug, Clone, PartialEq)]
pub struct GQuadrature {
    /// Nodes in (0, 1), increasing.
    pub g: Vec<f64>,
    /// Weights, summing to 1.
    pub w: Vec<f64>,
}

impl GQuadrature {
    /// `n` points (even), split at `split` (e.g. 0.9).
    pub fn two_panel(n: usize, split: f64) -> Self {
        let h = (n / 2).max(1);
        let (mut g, mut w) = gauss_legendre(h, 0.0, split);
        let (g2, w2) = gauss_legendre(n - h, split, 1.0);
        g.extend(g2);
        w.extend(w2);
        Self { g, w }
    }

    /// Edges of the cells of the nodes: 0, w₁, w₁ + w₂, …, 1.
    pub fn edges(&self) -> Vec<f64> {
        let mut e = Vec::with_capacity(self.w.len() + 1);
        let mut s = 0.0;
        e.push(0.0);
        for &w in &self.w {
            s += w;
            e.push(s);
        }
        let last = e.len() - 1;
        e[last] = 1.0;
        e
    }
}

/// The spectrum of a state sorted by κ: the grid points in increasing κ
/// (ties by wavenumber).
#[derive(Debug, Clone)]
pub struct Sorted {
    order: Vec<u32>,
}

impl Sorted {
    /// Sort a spectrum.
    pub fn new(kappa: &[f64]) -> Self {
        let mut order: Vec<u32> = (0..kappa.len() as u32).collect();
        order.sort_by(|&a, &b| {
            kappa[a as usize]
                .total_cmp(&kappa[b as usize])
                .then(a.cmp(&b))
        });
        Self { order }
    }

    /// The cumulative Planck weights at T_p in the sorted order, normalised
    /// to 1 (trapezoidal weights of the grid).
    pub fn cumulative(&self, grid: &Grid, t_planck: f64) -> Vec<f64> {
        let mut c = Vec::with_capacity(self.order.len());
        let mut s = 0.0;
        for &i in &self.order {
            let i = i as usize;
            let tw = if i == 0 || i == grid.n - 1 { 0.5 } else { 1.0 };
            s += tw * planck(grid.eta(i), t_planck);
            c.push(s);
        }
        if s > 0.0 {
            for v in &mut c {
                *v /= s;
            }
        }
        c
    }

    /// k(g) at the nodes: the κ of the sorted spectrum where the cumulative
    /// weight reaches g, interpolated linearly between grid points.
    pub fn k_of_g(&self, kappa: &[f64], cum: &[f64], g: &[f64]) -> Vec<f64> {
        g.iter()
            .map(|&gv| {
                let j = cum.partition_point(|&c| c < gv);
                if j == 0 {
                    return kappa[self.order[0] as usize];
                }
                if j >= cum.len() {
                    return kappa[self.order[cum.len() - 1] as usize];
                }
                let (c0, c1) = (cum[j - 1], cum[j]);
                let (k0, k1) = (
                    kappa[self.order[j - 1] as usize],
                    kappa[self.order[j] as usize],
                );
                if c1 > c0 {
                    k0 + (gv - c0) / (c1 - c0) * (k1 - k0)
                } else {
                    k1
                }
            })
            .collect()
    }
}

/// The k-distribution k(T_p, φ; g) of a spectrum at the nodes g.
pub fn k_distribution(kappa: &[f64], grid: &Grid, t_planck: f64, g: &[f64]) -> Vec<f64> {
    let s = Sorted::new(kappa);
    let c = s.cumulative(grid, t_planck);
    s.k_of_g(kappa, &c, g)
}

/// The stretching factors a(T, T₀, g₀) of the reference spectrum κ(φ₀),
/// averaged over the quadrature cells: the Planck weight at T of the grid
/// points whose g₀ (Planck-weighted at T₀) falls in a cell, divided by the
/// cell's width. Σ wᵢ aᵢ = 1.
pub fn stretching(kappa_ref: &[f64], grid: &Grid, t0: f64, t: f64, q: &GQuadrature) -> Vec<f64> {
    let gt = map_g(kappa_ref, grid, t0, t, &q.edges());
    (0..q.w.len())
        .map(|i| (gt[i + 1] - gt[i]) / q.w[i])
        .collect()
}

/// The cumulative g at the Planck temperature `t` of the spectrum where
/// its cumulative g at `t0` is `g0`: g(T, φ; k(T₀, φ; g₀)).
pub fn map_g(kappa: &[f64], grid: &Grid, t0: f64, t: f64, g0: &[f64]) -> Vec<f64> {
    let s = Sorted::new(kappa);
    let c0 = s.cumulative(grid, t0);
    let ct = s.cumulative(grid, t);
    g0.iter()
        .map(|&e| {
            let j = c0.partition_point(|&c| c < e);
            if j == 0 {
                return 0.0;
            }
            if j >= c0.len() {
                return 1.0;
            }
            let (a0, a1) = (c0[j - 1], c0[j]);
            let (b0, b1) = (ct[j - 1], ct[j]);
            if a1 > a0 {
                b0 + (e - a0) / (a1 - a0) * (b1 - b0)
            } else {
                b1
            }
        })
        .collect()
}

/// The FSCK form of a set of layer spectra for the exact slab: per layer the
/// correlated k at the nodes and the stretched emission a·σT⁴ per unit g.
#[derive(Debug, Clone)]
pub struct FsckLayers {
    /// The quadrature.
    pub q: GQuadrature,
    /// k(T₀, φ_j; g₀) per spectrum (1/m), one row per spectrum.
    pub k: Vec<Vec<f64>>,
}

impl FsckLayers {
    /// The correlated k of every spectrum at T₀.
    pub fn new(spectra: &[Vec<f64>], grid: &Grid, t0: f64, q: GQuadrature) -> Self {
        let k = spectra
            .iter()
            .map(|s| k_distribution(s, grid, t0, &q.g))
            .collect();
        Self { q, k }
    }
}

/// The blackbody emission over the grid (W/m²): what a black surface or
/// a black gas at T emits in the band the spectra cover. The k-distribution
/// methods here are normalised to it, so they compare with the
/// line-by-line sums over the same grid.
pub fn band_emission(grid: &Grid, t: f64) -> f64 {
    super::spectrum::integrate(grid, |i| planck(grid.eta(i), t))
}

/// The FSCK quadrature points of a slab between black walls: per g node
/// the correlated k of every layer, k(T₀, φ_j; g₀), and the emission
/// a(T_j, T₀, g₀)·E_b(T_j), with the stretching of the reference spectrum
/// `reference` (the state φ₀) and the walls stretched alike. With one
/// homogeneous isothermal layer and T₀ = T the solution is exact up to the
/// quadrature in g.
pub fn fsck_slab_points(
    slab: &super::slab::Slab,
    spectra: &[Vec<f64>],
    grid: &Grid,
    reference: &[f64],
    t0: f64,
    q: &GQuadrature,
) -> Vec<super::slab::SlabPoint> {
    slab_points(slab, spectra, grid, Scheme::Reference(reference), t0, q)
}

/// The emission-preserving form of [`fsck_slab_points`] (Cai & Modest
/// 2014; FSCK-2 of Wang et al. 2021): the stretching a(T, T₀, g₀) is that
/// of the reference spectrum as before, but the correlated k of a layer is
/// read from its own k-distribution at its own temperature,
/// k* = k(T_j, φ_j; g) at g = g(T_j, φ₀; k(T₀, φ₀; g₀)), so that
/// ∫ k* a dg₀ is the layer's Planck mean at T_j also where the spectra are
/// not correlated.
pub fn local_slab_points(
    slab: &super::slab::Slab,
    spectra: &[Vec<f64>],
    grid: &Grid,
    reference: &[f64],
    t0: f64,
    q: &GQuadrature,
) -> Vec<super::slab::SlabPoint> {
    slab_points(slab, spectra, grid, Scheme::Local(reference), t0, q)
}

/// The rank-correlated form of [`fsck_slab_points`] (Solovjov et al. 2017,
/// method I.2.2; FSCK-3 of Wang et al. 2021): no reference state. The
/// stretching of a layer is that of its own spectrum, a(T_j, T_b, g_b; φ_j)
/// with the fixed blackbody temperature `t_b`, so the layer keeps its
/// Planck mean absorption coefficient at its own temperature
/// (Σ wᵢ kᵢ aᵢ = κ_P(φ_j, T_j)). A wall emits into the spectrum of the
/// layer next to it.
pub fn rank_slab_points(
    slab: &super::slab::Slab,
    spectra: &[Vec<f64>],
    grid: &Grid,
    t_b: f64,
    q: &GQuadrature,
) -> Vec<super::slab::SlabPoint> {
    slab_points(slab, spectra, grid, Scheme::Rank, t_b, q)
}

#[derive(Clone, Copy)]
enum Scheme<'a> {
    /// k at T₀ of the layer, a of the reference spectrum (FSCK-1).
    Reference(&'a [f64]),
    /// k at T of the layer at the mapped g, a of the reference (FSCK-2).
    Local(&'a [f64]),
    /// k at T₀ of the layer, a of the layer's spectrum (FSCK-3).
    Rank,
}

fn slab_points(
    slab: &super::slab::Slab,
    spectra: &[Vec<f64>],
    grid: &Grid,
    scheme: Scheme,
    t0: f64,
    q: &GQuadrature,
) -> Vec<super::slab::SlabPoint> {
    let n = slab.thickness.len();
    let k: Vec<Vec<f64>> = (0..n)
        .map(|j| {
            let own = &spectra[slab.spectrum[j]];
            match scheme {
                Scheme::Local(reference) => {
                    let t = slab.temperature[j];
                    let g = map_g(reference, grid, t0, t, &q.g);
                    k_distribution(own, grid, t, &g)
                }
                _ => k_distribution(own, grid, t0, &q.g),
            }
        })
        .collect();
    let stretched = |spec: &[f64], t: f64| -> Vec<f64> {
        let e = band_emission(grid, t);
        if e == 0.0 {
            return vec![0.0; q.w.len()];
        }
        let of = match scheme {
            Scheme::Reference(r) | Scheme::Local(r) => r,
            Scheme::Rank => spec,
        };
        stretching(of, grid, t0, t, q)
            .into_iter()
            .map(|a| a * e)
            .collect()
    };
    let layer: Vec<Vec<f64>> = (0..n)
        .map(|j| stretched(&spectra[slab.spectrum[j]], slab.temperature[j]))
        .collect();
    let w0 = stretched(&spectra[slab.spectrum[0]], slab.walls[0].temperature);
    let w1 = stretched(&spectra[slab.spectrum[n - 1]], slab.walls[1].temperature);
    (0..q.w.len())
        .map(|i| super::slab::SlabPoint {
            kappa: (0..n).map(|j| k[j][i]).collect(),
            emission: (0..n).map(|j| layer[j][i]).collect(),
            walls: [w0[i], w1[i]],
            weight: q.w[i],
        })
        .collect()
}

/// Spectral groups for the multi-group FSCK (Zhang & Modest 2003): the
/// grid points sorted by how their absorption coefficient changes from a
/// cold to a hot state, u = κ(hot)/κ(cold), and cut into `m` groups of
/// equal blackbody emission at `t_weight`. Every grid point is in exactly
/// one group, so the groups do not overlap; lines that only exist in the
/// hot gas ("hot lines") end up apart from the lines the cold gas absorbs.
pub fn scaling_groups(
    hot: &[f64],
    cold: &[f64],
    grid: &Grid,
    t_weight: f64,
    m: usize,
) -> Vec<Vec<u32>> {
    let n = hot.len().min(cold.len());
    let floor = |v: f64| v.max(1e-300);
    let u: Vec<f64> = (0..n)
        .map(|i| (floor(hot[i]) / floor(cold[i])).ln())
        .collect();
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_by(|&a, &b| u[a as usize].total_cmp(&u[b as usize]).then(a.cmp(&b)));
    let w = |i: u32| planck(grid.eta(i as usize), t_weight);
    let total: f64 = order.iter().map(|&i| w(i)).sum();
    let m = m.max(1);
    let mut groups = vec![Vec::new(); m];
    let mut acc = 0.0;
    for &i in &order {
        let g = if total > 0.0 {
            ((acc / total * m as f64) as usize).min(m - 1)
        } else {
            0
        };
        groups[g].push(i);
        acc += w(i);
    }
    groups.retain(|g| !g.is_empty());
    for g in &mut groups {
        g.sort_unstable();
    }
    groups
}

fn group_cumulative(order: &[u32], grid: &Grid, t: f64) -> (Vec<f64>, f64) {
    let mut c = Vec::with_capacity(order.len());
    let mut sum = 0.0;
    for &i in order {
        let tw = if i == 0 || i as usize == grid.n - 1 {
            0.5
        } else {
            1.0
        };
        sum += tw * planck(grid.eta(i as usize), t);
        c.push(sum);
    }
    if sum > 0.0 {
        for v in &mut c {
            *v /= sum;
        }
    }
    (c, sum * grid.step)
}

fn group_sorted(kappa: &[f64], idx: &[u32]) -> Vec<u32> {
    let mut o = idx.to_vec();
    o.sort_by(|&a, &b| {
        kappa[a as usize]
            .total_cmp(&kappa[b as usize])
            .then(a.cmp(&b))
    });
    o
}

/// The blackbody emission at T over the grid points `idx` of a spectral
/// group (W/m²); the groups of [`scaling_groups`] add up to
/// [`band_emission`].
pub fn group_band(grid: &Grid, idx: &[u32], t: f64) -> f64 {
    group_cumulative(idx, grid, t).1
}

/// [`k_distribution`] of the grid points `idx` of a spectral group: g runs
/// from 0 to 1 inside the group.
pub fn group_k_distribution(
    kappa: &[f64],
    grid: &Grid,
    idx: &[u32],
    t_planck: f64,
    g: &[f64],
) -> Vec<f64> {
    if idx.is_empty() {
        return vec![0.0; g.len()];
    }
    let order = group_sorted(kappa, idx);
    let (c, _) = group_cumulative(&order, grid, t_planck);
    let last = order.len() - 1;
    g.iter()
        .map(|&gv| {
            let j = c.partition_point(|&v| v < gv);
            if j == 0 {
                return kappa[order[0] as usize];
            }
            if j > last {
                return kappa[order[last] as usize];
            }
            let (k0, k1) = (kappa[order[j - 1] as usize], kappa[order[j] as usize]);
            if c[j] > c[j - 1] {
                k0 + (gv - c[j - 1]) / (c[j] - c[j - 1]) * (k1 - k0)
            } else {
                k1
            }
        })
        .collect()
}

/// [`stretching`] of the reference spectrum inside a spectral group:
/// a_m(T, T₀, g₀) averaged over the quadrature cells, Σ wᵢ aᵢ = 1.
pub fn group_stretching(
    kappa_ref: &[f64],
    grid: &Grid,
    idx: &[u32],
    t0: f64,
    t: f64,
    q: &GQuadrature,
) -> Vec<f64> {
    let order = group_sorted(kappa_ref, idx);
    let (c0, _) = group_cumulative(&order, grid, t0);
    let (ct, _) = group_cumulative(&order, grid, t);
    let gt: Vec<f64> = q
        .edges()
        .iter()
        .map(|&e| {
            let j = c0.partition_point(|&c| c < e);
            if j == 0 {
                return 0.0;
            }
            if j >= c0.len() {
                return 1.0;
            }
            if c0[j] > c0[j - 1] {
                ct[j - 1] + (e - c0[j - 1]) / (c0[j] - c0[j - 1]) * (ct[j] - ct[j - 1])
            } else {
                ct[j]
            }
        })
        .collect();
    (0..q.w.len())
        .map(|i| (gt[i + 1] - gt[i]) / q.w[i])
        .collect()
}

/// The multi-group form of the slab points: within each spectral group
/// the scheme of [`fsck_slab_points`] (`local = false`) or of
/// [`local_slab_points`] (`local = true`) with the Planck function
/// restricted to the group, the groups added. One group over the whole
/// grid gives the single-group answer.
#[allow(clippy::too_many_arguments)]
pub fn multigroup_slab_points(
    slab: &super::slab::Slab,
    spectra: &[Vec<f64>],
    grid: &Grid,
    reference: &[f64],
    t0: f64,
    q: &GQuadrature,
    groups: &[Vec<u32>],
    local: bool,
) -> Vec<super::slab::SlabPoint> {
    let n = slab.thickness.len();
    let trap = |i: u32| {
        if i == 0 || i as usize == grid.n - 1 {
            0.5
        } else {
            1.0
        }
    };
    let mut points = Vec::with_capacity(groups.len() * q.w.len());
    for idx in groups {
        // the group's spectrum as one of its own: sorted orders and
        // cumulative Planck weights inside the group
        let sorted = |kappa: &[f64]| -> Vec<u32> {
            let mut o = idx.clone();
            o.sort_by(|&a, &b| {
                kappa[a as usize]
                    .total_cmp(&kappa[b as usize])
                    .then(a.cmp(&b))
            });
            o
        };
        let cumulative = |order: &[u32], t: f64| -> (Vec<f64>, f64) {
            let mut c = Vec::with_capacity(order.len());
            let mut sum = 0.0;
            for &i in order {
                sum += trap(i) * planck(grid.eta(i as usize), t);
                c.push(sum);
            }
            if sum > 0.0 {
                for v in &mut c {
                    *v /= sum;
                }
            }
            (c, sum * grid.step)
        };
        let interp = |x: &[f64], y: &dyn Fn(usize) -> f64, at: f64, lo: f64, hi: f64| -> f64 {
            let j = x.partition_point(|&c| c < at);
            if j == 0 {
                return lo;
            }
            if j >= x.len() {
                return hi;
            }
            if x[j] > x[j - 1] {
                y(j - 1) + (at - x[j - 1]) / (x[j] - x[j - 1]) * (y(j) - y(j - 1))
            } else {
                y(j)
            }
        };
        let ref_order = sorted(reference);
        let (ref_c0, _) = cumulative(&ref_order, t0);
        // g(T) of the reference spectrum where its g(T₀) is g0
        let map = |t: f64, g0: &[f64]| -> (Vec<f64>, f64) {
            let (ct, e) = cumulative(&ref_order, t);
            let g = g0
                .iter()
                .map(|&v| interp(&ref_c0, &|j| ct[j], v, 0.0, 1.0))
                .collect();
            (g, e)
        };
        let edges = q.edges();
        let emission = |t: f64| -> Vec<f64> {
            let (gt, e) = map(t, &edges);
            (0..q.w.len())
                .map(|i| (gt[i + 1] - gt[i]) / q.w[i] * e)
                .collect()
        };
        let k: Vec<Vec<f64>> = (0..n)
            .map(|j| {
                let own = &spectra[slab.spectrum[j]];
                let order = sorted(own);
                let (t_p, g) = if local {
                    let t = slab.temperature[j];
                    (t, map(t, &q.g).0)
                } else {
                    (t0, q.g.clone())
                };
                let (c, _) = cumulative(&order, t_p);
                let last = order.len() - 1;
                g.iter()
                    .map(|&gv| {
                        interp(
                            &c,
                            &|i| own[order[i] as usize],
                            gv,
                            own[order[0] as usize],
                            own[order[last] as usize],
                        )
                    })
                    .collect()
            })
            .collect();
        let layer: Vec<Vec<f64>> = slab.temperature.iter().map(|&t| emission(t)).collect();
        let w0 = emission(slab.walls[0].temperature);
        let w1 = emission(slab.walls[1].temperature);
        for i in 0..q.w.len() {
            points.push(super::slab::SlabPoint {
                kappa: (0..n).map(|j| k[j][i]).collect(),
                emission: (0..n).map(|j| layer[j][i]).collect(),
                walls: [w0[i], w1[i]],
                weight: q.w[i],
            });
        }
    }
    points
}

/// The absorption-line blackbody distribution function (ALBDF) of the SLW
/// model (Denison & Webb 1993): F(C; φ, T_b), the fraction of the
/// blackbody emission at T_b over the grid where the absorption cross
/// section κ_η/N of the state is below C. `molar_density` N is the molar
/// density of the absorbing gas (mol/m³), so C is in m²/mol. F is the
/// k-distribution g(T_b, φ, k) at k = N·C.
pub fn albdf(
    kappa: &[f64],
    grid: &Grid,
    t_b: f64,
    molar_density: f64,
    cross_sections: &[f64],
) -> Vec<f64> {
    let s = Sorted::new(kappa);
    let c = s.cumulative(grid, t_b);
    cross_sections
        .iter()
        .map(|&cs| {
            let k = cs * molar_density;
            // number of sorted points with κ < k
            let j = s.order.partition_point(|&i| kappa[i as usize] < k);
            if j == 0 { 0.0 } else { c[j - 1] }
        })
        .collect()
}

/// The molar density of the absorbing gases of a state (mol/m³): the sum
/// of their mole fractions times p/(R T).
pub fn molar_density(state: &super::spectrum::State) -> f64 {
    let x: f64 = state.mole_fractions.iter().map(|m| m.1).sum();
    x * state.pressure / (super::spectrum::K_B * super::spectrum::N_A * state.temperature)
}

/// The quadrature of the SLW model with `gases` grey gases on the
/// reference state: supplemental cross sections C̃ evenly spaced in the
/// logarithm from `c_min` to `c_max` (m²/mol), the grey gas j between
/// C̃_{j−1} and C̃_j with weight F(C̃_j) − F(C̃_{j−1}) at T_ref and the
/// transparent gas below C̃_0. As g nodes the correlated (rank-correlated
/// SLW, Solovjov et al. 2017) model is the FSCK model of
/// [`fsck_slab_points`] on these cells; the node of grey gas j is the g
/// where the reference cross section is the geometric mean of its edges
/// (Denison & Webb 1993). Cells without weight are left out. Returns the
/// quadrature and the cross sections of the nodes.
pub fn slw_quadrature(
    reference: &[f64],
    grid: &Grid,
    t_ref: f64,
    molar_density: f64,
    gases: usize,
    c_min: f64,
    c_max: f64,
) -> (GQuadrature, Vec<f64>) {
    let n = gases.max(1);
    let edges: Vec<f64> = (0..=n)
        .map(|j| c_min * (c_max / c_min).powf(j as f64 / n as f64))
        .collect();
    let f_edge = albdf(reference, grid, t_ref, molar_density, &edges);
    let mids: Vec<f64> = edges.windows(2).map(|e| (e[0] * e[1]).sqrt()).collect();
    let f_mid = albdf(reference, grid, t_ref, molar_density, &mids);
    let mut g = Vec::new();
    let mut w = Vec::new();
    let mut cs = Vec::new();
    // the transparent gas: [0, F(C̃_0)], node in the middle of the cell
    if f_edge[0] > 0.0 {
        g.push(0.5 * f_edge[0]);
        w.push(f_edge[0]);
        cs.push(0.0);
    }
    for j in 0..n {
        let wj = f_edge[j + 1] - f_edge[j];
        if wj > 0.0 {
            // the node inside its cell, also when F jumps at the mean
            g.push(f_mid[j].clamp(f_edge[j] + 1e-12 * wj, f_edge[j + 1] - 1e-12 * wj));
            w.push(wj);
            cs.push(mids[j]);
        }
    }
    // the strongest lines above C̃_n join the last grey gas
    let rest = 1.0 - f_edge[n];
    if rest > 0.0
        && let Some(last) = w.last_mut()
    {
        *last += rest;
    }
    (GQuadrature { g, w }, cs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_legendre_is_exact_for_polynomials() {
        let (x, w) = gauss_legendre(6, 0.0, 2.0);
        for p in 0..12 {
            let s: f64 = x.iter().zip(&w).map(|(x, w)| w * x.powi(p)).sum();
            let e = 2f64.powi(p + 1) / f64::from(p + 1);
            assert!((s / e - 1.0).abs() < 1e-13, "x^{p}: {s} vs {e}");
        }
        let q = GQuadrature::two_panel(16, 0.9);
        assert!((q.w.iter().sum::<f64>() - 1.0).abs() < 1e-14);
        assert!(q.g.windows(2).all(|p| p[0] < p[1]));
        assert_eq!(q.edges().len(), 17);
    }

    #[test]
    fn flat_and_two_level_spectra() {
        let grid = Grid::new(1000.0, 3000.0, 0.5).unwrap();
        let q = GQuadrature::two_panel(8, 0.9);
        let k = k_distribution(&vec![2.5; grid.n], &grid, 1200.0, &q.g);
        assert!(k.iter().all(|&v| (v - 2.5).abs() < 1e-12));
        // stretching of any spectrum sums to one with the weights
        let kap: Vec<f64> = (0..grid.n).map(|i| 1.0 + (i % 7) as f64).collect();
        let a = stretching(&kap, &grid, 1000.0, 2000.0, &q);
        let s: f64 = a.iter().zip(&q.w).map(|(a, w)| a * w).sum();
        assert!((s - 1.0).abs() < 1e-12, "{s}");
        // at T = T₀ there is no stretching
        let a = stretching(&kap, &grid, 1500.0, 1500.0, &q);
        assert!(a.iter().all(|&v| (v - 1.0).abs() < 1e-9), "{a:?}");
    }

    #[test]
    fn albdf_is_the_k_distribution_in_cross_sections() {
        let grid = Grid::new(1000.0, 3000.0, 0.5).unwrap();
        let kap: Vec<f64> = (0..grid.n)
            .map(|i| if i % 2 == 0 { 0.5 } else { 5.0 })
            .collect();
        let n = 2.0;
        let f = albdf(&kap, &grid, 1200.0, n, &[0.1, 0.3, 1.0, 3.0, 10.0]);
        assert_eq!(f[0], 0.0);
        assert!((f[1] - 0.5).abs() < 0.01, "{f:?}");
        assert!((f[2] - 0.5).abs() < 0.01 && (f[3] - 1.0).abs() < 1e-12 && f[4] == 1.0);
        let (q, cs) = slw_quadrature(&kap, &grid, 1200.0, n, 6, 0.01, 10.0);
        assert!((q.w.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert_eq!(q.w.len(), cs.len());
        assert!(q.g.windows(2).all(|p| p[0] < p[1]));
    }
}
