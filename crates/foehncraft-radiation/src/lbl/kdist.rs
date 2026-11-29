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
    let s = Sorted::new(kappa_ref);
    let c0 = s.cumulative(grid, t0);
    let ct = s.cumulative(grid, t);
    let edges = q.edges();
    // g_T at the cell edges: g_T where g₀ crosses the edge
    let gt_at = |e: f64| -> f64 {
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
    };
    let gt: Vec<f64> = edges.iter().map(|&e| gt_at(e)).collect();
    (0..q.w.len())
        .map(|i| (gt[i + 1] - gt[i]) / q.w[i])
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
    let n = slab.thickness.len();
    let k: Vec<Vec<f64>> = slab
        .spectrum
        .iter()
        .map(|&s| k_distribution(&spectra[s], grid, t0, &q.g))
        .collect();
    let stretched = |t: f64| -> Vec<f64> {
        let e = band_emission(grid, t);
        if e == 0.0 {
            return vec![0.0; q.w.len()];
        }
        stretching(reference, grid, t0, t, q)
            .into_iter()
            .map(|a| a * e)
            .collect()
    };
    let layer: Vec<Vec<f64>> = slab.temperature.iter().map(|&t| stretched(t)).collect();
    let w0 = stretched(slab.walls[0].temperature);
    let w1 = stretched(slab.walls[1].temperature);
    (0..q.w.len())
        .map(|i| super::slab::SlabPoint {
            kappa: (0..n).map(|j| k[j][i]).collect(),
            emission: (0..n).map(|j| layer[j][i]).collect(),
            walls: [w0[i], w1[i]],
            weight: q.w[i],
        })
        .collect()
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
}
