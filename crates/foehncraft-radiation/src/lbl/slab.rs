//! The plane-parallel slab of layers: the exact line-by-line solution
//! between black walls and the spectral Monte Carlo solution with grey
//! walls.
//!
//! The slab has `n` homogeneous layers; layer j has the thickness Δ_j, the
//! temperature T_j and the spectral absorption coefficient κ_j,η of its
//! state. In each wavenumber the transfer is exact with exponential
//! integrals (Modest & Mazumder, *Radiative Heat Transfer*, 4th ed., 2021,
//! the one-dimensional slab): with the optical coordinates τ_b of the layer
//! faces, the flux in +x at face b is
//!
//! q⁺(τ_b) = 2 E_b,w0 E₃(τ_b) + Σ_{k ≤ b} 2 E_b,k [E₃(τ_b − τ_k) − E₃(τ_b − τ_{k−1})]
//!
//! and q⁻ alike from the other wall; the net source of layer j is
//! (q(τ_{j−1}) − q(τ_j))/Δ_j. The sum over the grid by the trapezoidal rule
//! is the line-by-line reference (no band model, no k-distribution).
//!
//! The Monte Carlo solution samples, per bundle, the emitter by its power,
//! the wavenumber from its spectral emission (κ_η E_bη of the layer, E_bη
//! of a wall), and follows the bundle at that one wavenumber with the
//! track-length estimator (Wang & Modest, Int. J. Heat Mass Transfer 50
//! (2007) 3877–3889, the spectral sampling of the line-by-line Monte Carlo).
//! Grey walls absorb ε and reflect diffusely. Batches of bundles give the
//! standard errors; every random number is keyed by the bundle (D121), so
//! the result is bitwise the same on any number of threads.

use super::spectrum::{Grid, SIGMA, planck};
use crate::exact::expint;
use anyhow::{Result, bail};
use foehncraft_core::rng::{stream, uniform_keyed};
use rayon::prelude::*;

/// A wall of the slab.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SlabWall {
    /// Temperature (K).
    pub temperature: f64,
    /// Grey emissivity (1: black).
    pub emissivity: f64,
}

/// A slab of homogeneous layers between two walls.
#[derive(Debug, Clone, PartialEq)]
pub struct Slab {
    /// Thickness of every layer (m).
    pub thickness: Vec<f64>,
    /// Temperature of every layer (K).
    pub temperature: Vec<f64>,
    /// The spectrum (index into the spectra) of every layer.
    pub spectrum: Vec<usize>,
    /// The walls at x = 0 and x = L.
    pub walls: [SlabWall; 2],
}

impl Slab {
    fn check(&self, spectra: &[Vec<f64>], grid: &Grid) -> Result<()> {
        let n = self.thickness.len();
        if n == 0 || self.temperature.len() != n || self.spectrum.len() != n {
            bail!("slab: thickness, temperature and spectrum need one entry per layer");
        }
        if self.thickness.iter().any(|&d| d.is_nan() || d <= 0.0) {
            bail!("slab: every layer thickness must be positive");
        }
        if self.spectrum.iter().any(|&s| s >= spectra.len()) {
            bail!("slab: a layer names a spectrum that does not exist");
        }
        if spectra.iter().any(|s| s.len() != grid.n) {
            bail!("slab: every spectrum needs one value per grid point");
        }
        for w in &self.walls {
            if !(0.0..=1.0).contains(&w.emissivity) || w.temperature < 0.0 {
                bail!("slab: wall emissivity in [0, 1], temperature ≥ 0");
            }
        }
        Ok(())
    }

    /// Total thickness (m).
    pub fn length(&self) -> f64 {
        self.thickness.iter().sum()
    }
}

/// The radiative result of a slab (per unit area of the slab).
#[derive(Debug, Clone, PartialEq)]
pub struct SlabResult {
    /// Radiation absorbed by each wall (W/m²): the incident flux times the
    /// emissivity.
    pub wall_absorbed: [f64; 2],
    /// Net flux into each wall, absorbed minus emitted (W/m²).
    pub wall_net: [f64; 2],
    /// Net radiative source of every layer, absorbed minus emitted (W/m³).
    pub source: Vec<f64>,
    /// Standard errors (Monte Carlo only; zero for the exact solution).
    pub wall_net_error: [f64; 2],
    /// Standard errors of the sources (W/m³).
    pub source_error: Vec<f64>,
    /// Spectral net flux into the walls (W/(m² cm⁻¹)) on the grid points
    /// (exact solution only; empty for Monte Carlo).
    pub spectral_wall_net: [Vec<f64>; 2],
}

/// One quadrature point of the exact slab: a wavenumber of the
/// line-by-line grid, or a g node of a k-distribution method. The point
/// carries per layer its absorption coefficient and its blackbody emission
/// (per unit of the quadrature variable), the emission of the two black
/// walls, and its quadrature weight.
#[derive(Debug, Clone, PartialEq)]
pub struct SlabPoint {
    /// Absorption coefficient of every layer (1/m).
    pub kappa: Vec<f64>,
    /// Blackbody emission of every layer (W/m² per unit of the variable).
    pub emission: Vec<f64>,
    /// Blackbody emission of the walls at x = 0 and x = L.
    pub walls: [f64; 2],
    /// Quadrature weight.
    pub weight: f64,
}

/// Scratch arrays of [`solve_point`].
struct Scratch {
    tau: Vec<f64>,
    e3: Vec<f64>,
    q: Vec<f64>,
}

impl Scratch {
    fn new(n: usize) -> Self {
        Self {
            tau: vec![0.0; n + 1],
            e3: vec![0.0; (n + 1) * (n + 1)],
            q: vec![0.0; n + 1],
        }
    }
}

/// The exact grey transfer of one point between black walls: the net
/// fluxes into the walls, and the net flux at the layer faces in `s.q`.
fn solve_point(thickness: &[f64], p: &SlabPoint, s: &mut Scratch) -> [f64; 2] {
    let n = thickness.len();
    for (k, (kap, d)) in p.kappa.iter().zip(thickness).enumerate() {
        s.tau[k + 1] = s.tau[k] + kap.max(0.0) * d;
    }
    for a in 0..=n {
        for b in a..=n {
            let v = expint(3, s.tau[b] - s.tau[a]);
            s.e3[a * (n + 1) + b] = v;
            s.e3[b * (n + 1) + a] = v;
        }
    }
    let e3 = &s.e3;
    let m = |a: usize, b: usize| e3[a * (n + 1) + b];
    let eb = &p.emission;
    let [e0, e1] = p.walls;
    let mut q_in = [0.0; 2];
    for (b, qb) in s.q.iter_mut().enumerate() {
        let mut up = 2.0 * e0 * m(0, b);
        for k in 1..=b {
            up += 2.0 * eb[k - 1] * (m(b, k) - m(b, k - 1));
        }
        let mut down = 2.0 * e1 * m(b, n);
        for k in b + 1..=n {
            down += 2.0 * eb[k - 1] * (m(k - 1, b) - m(k, b));
        }
        *qb = up - down;
        if b == 0 {
            q_in[0] = down;
        }
        if b == n {
            q_in[1] = up;
        }
    }
    [q_in[0] - e0, q_in[1] - e1]
}

/// The exact slab between black walls over a set of quadrature points,
/// e.g. the g nodes of a k-distribution method: the net wall fluxes and
/// layer sources are the weighted sums over the points. The points are
/// summed in their order, so the result does not depend on the threads.
pub fn exact_points(thickness: &[f64], points: &[SlabPoint]) -> Result<SlabResult> {
    let n = thickness.len();
    if n == 0 || thickness.iter().any(|&d| d.is_nan() || d <= 0.0) {
        bail!("slab: every layer thickness must be positive");
    }
    if points
        .iter()
        .any(|p| p.kappa.len() != n || p.emission.len() != n)
    {
        bail!("slab: every quadrature point needs one κ and one emission per layer");
    }
    let mut s = Scratch::new(n);
    let mut tot = vec![0.0; n + 2];
    let mut spectral = [
        Vec::with_capacity(points.len()),
        Vec::with_capacity(points.len()),
    ];
    for p in points {
        let net = solve_point(thickness, p, &mut s);
        tot[0] += p.weight * net[0];
        tot[1] += p.weight * net[1];
        for j in 0..n {
            tot[2 + j] += p.weight * (s.q[j] - s.q[j + 1]) / thickness[j];
        }
        spectral[0].push(net[0]);
        spectral[1].push(net[1]);
    }
    let emitted = |k: usize| points.iter().map(|p| p.weight * p.walls[k]).sum::<f64>();
    Ok(SlabResult {
        wall_absorbed: [tot[0] + emitted(0), tot[1] + emitted(1)],
        wall_net: [tot[0], tot[1]],
        source: tot[2..].to_vec(),
        wall_net_error: [0.0; 2],
        source_error: vec![0.0; n],
        spectral_wall_net: spectral,
    })
}

/// The exact line-by-line solution between black walls.
pub fn exact(slab: &Slab, spectra: &[Vec<f64>], grid: &Grid) -> Result<SlabResult> {
    slab.check(spectra, grid)?;
    if slab.walls.iter().any(|w| w.emissivity != 1.0) {
        bail!(
            "slab: the exact solution needs black walls (use the Monte Carlo solution for grey walls)"
        );
    }
    let n = slab.thickness.len();
    let ew = [slab.walls[0].temperature, slab.walls[1].temperature];
    // per grid point: [wall0 net, wall1 net, source_1 … source_n] (per cm⁻¹)
    let chunk = 2048;
    let parts: Vec<(Vec<f64>, Vec<[f64; 2]>)> = (0..grid.n)
        .collect::<Vec<_>>()
        .par_chunks(chunk)
        .map(|idx| {
            let mut acc = vec![0.0; n + 2];
            let mut spec = Vec::with_capacity(idx.len());
            let mut s = Scratch::new(n);
            let mut p = SlabPoint {
                kappa: vec![0.0; n],
                emission: vec![0.0; n],
                walls: [0.0; 2],
                weight: 0.0,
            };
            for &i in idx {
                let eta = grid.eta(i);
                for k in 0..n {
                    p.kappa[k] = spectra[slab.spectrum[k]][i];
                    p.emission[k] = planck(eta, slab.temperature[k]);
                }
                p.walls = [planck(eta, ew[0]), planck(eta, ew[1])];
                let net = solve_point(&slab.thickness, &p, &mut s);
                let w = if i == 0 || i == grid.n - 1 { 0.5 } else { 1.0 };
                acc[0] += w * net[0];
                acc[1] += w * net[1];
                for j in 0..n {
                    acc[2 + j] += w * (s.q[j] - s.q[j + 1]) / slab.thickness[j];
                }
                spec.push(net);
            }
            (acc, spec)
        })
        .collect();
    let mut tot = vec![0.0; n + 2];
    let mut spectral = [Vec::with_capacity(grid.n), Vec::with_capacity(grid.n)];
    for (acc, spec) in parts {
        for (t, a) in tot.iter_mut().zip(&acc) {
            *t += a;
        }
        for s in spec {
            spectral[0].push(s[0]);
            spectral[1].push(s[1]);
        }
    }
    let h = grid.step;
    let wall_net = [tot[0] * h, tot[1] * h];
    let emitted = |k: usize| {
        let t = ew[k];
        // the black wall emits over the grid only (the gas sees nothing else)
        super::spectrum::integrate(grid, |i| planck(grid.eta(i), t))
    };
    Ok(SlabResult {
        wall_absorbed: [wall_net[0] + emitted(0), wall_net[1] + emitted(1)],
        wall_net,
        source: tot[2..].iter().map(|v| v * h).collect(),
        wall_net_error: [0.0; 2],
        source_error: vec![0.0; n],
        spectral_wall_net: spectral,
    })
}

/// Settings of a Monte Carlo solution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct McSettings {
    /// Number of bundles.
    pub bundles: u64,
    /// Number of batches for the standard errors (≥ 2).
    pub batches: u32,
    /// Seed of the random numbers.
    pub seed: u64,
}

impl Default for McSettings {
    fn default() -> Self {
        Self {
            bundles: 1_000_000,
            batches: 64,
            seed: 1,
        }
    }
}

/// The cumulative sums of a spectral emission over the grid points
/// (trapezoidal weights), normalised to 1 at the end; the total in `.1`
/// (W per unit of the emitter, per cm⁻¹ × step).
pub(crate) fn cdf(grid: &Grid, f: impl Fn(usize) -> f64) -> (Vec<f64>, f64) {
    let mut c = Vec::with_capacity(grid.n);
    let mut s = 0.0;
    for i in 0..grid.n {
        let w = if i == 0 || i == grid.n - 1 { 0.5 } else { 1.0 };
        s += w * f(i);
        c.push(s);
    }
    if s > 0.0 {
        for v in &mut c {
            *v /= s;
        }
    }
    (c, s * grid.step)
}

/// The grid point of a uniform number on a cumulative distribution.
#[inline]
pub(crate) fn pick(c: &[f64], u: f64) -> usize {
    c.partition_point(|&v| v <= u).min(c.len() - 1)
}

/// Stream key purposes.
pub(crate) const P_EMITTER: u64 = 0;
pub(crate) const P_ETA: u64 = 1;
pub(crate) const P_POS: u64 = 2;
pub(crate) const P_DIR: u64 = 3;
pub(crate) const P_DIR2: u64 = 4;
pub(crate) const P_WALL: u64 = 5;
pub(crate) const P_ROULETTE: u64 = 6;
pub(crate) const P_POS2: u64 = 7;
pub(crate) const P_POS3: u64 = 8;

/// A uniform number of a bundle for an event and a purpose.
#[inline]
pub(crate) fn rand(seed: u64, bundle: u64, event: u64, purpose: u64) -> f64 {
    uniform_keyed([
        stream::SPECTRAL_REFERENCE,
        seed,
        bundle,
        (event << 4) | purpose,
    ])
}

/// Spectral Monte Carlo solution of the slab (grey or black walls).
pub fn monte_carlo(
    slab: &Slab,
    spectra: &[Vec<f64>],
    grid: &Grid,
    mc: &McSettings,
) -> Result<SlabResult> {
    slab.check(spectra, grid)?;
    if mc.batches < 2 || mc.bundles < u64::from(mc.batches) {
        bail!("Monte Carlo: at least 2 batches and one bundle per batch");
    }
    let n = slab.thickness.len();
    // emitters: layers 0 … n−1, then the walls n, n+1
    let mut emit_cdf = Vec::with_capacity(n + 2);
    let mut power = Vec::with_capacity(n + 2);
    for j in 0..n {
        let (t, k) = (slab.temperature[j], &spectra[slab.spectrum[j]]);
        let (c, p) = cdf(grid, |i| k[i] * planck(grid.eta(i), t));
        emit_cdf.push(c);
        power.push(4.0 * slab.thickness[j] * p);
    }
    for w in &slab.walls {
        let (c, p) = cdf(grid, |i| planck(grid.eta(i), w.temperature));
        emit_cdf.push(c);
        power.push(w.emissivity * p);
    }
    let total: f64 = power.iter().sum();
    if total.is_nan() || total <= 0.0 {
        bail!("slab: nothing emits");
    }
    let mut ecum = Vec::with_capacity(power.len());
    let mut s = 0.0;
    for p in &power {
        s += p / total;
        ecum.push(s);
    }
    let w0 = total / mc.bundles as f64;
    // face positions
    let mut face = vec![0.0; n + 1];
    for j in 0..n {
        face[j + 1] = face[j] + slab.thickness[j];
    }
    let nb = u64::from(mc.batches);
    let batches: Vec<Vec<f64>> = (0..nb)
        .into_par_iter()
        .map(|b| {
            // tallies: layers absorbed 0 … n−1, walls absorbed n, n+1
            let mut t = vec![0.0; n + 2];
            let (lo, hi) = (b * mc.bundles / nb, (b + 1) * mc.bundles / nb);
            for id in lo..hi {
                let r = |ev: u64, p: u64| rand(mc.seed, id, ev, p);
                let e = pick(&ecum, r(0, P_EMITTER));
                let i = pick(&emit_cdf[e], r(0, P_ETA));
                let (mut layer, mut x, mut mu);
                if e < n {
                    layer = e;
                    x = face[e] + r(0, P_POS) * slab.thickness[e];
                    mu = 1.0 - 2.0 * r(0, P_DIR);
                } else if e == n {
                    layer = 0;
                    x = 0.0;
                    mu = r(0, P_DIR).sqrt();
                } else {
                    layer = n - 1;
                    x = face[n];
                    mu = -r(0, P_DIR).sqrt();
                }
                let mut w = w0;
                let mut ev = 1u64;
                loop {
                    if mu == 0.0 {
                        mu = 1e-300;
                    }
                    let to = if mu > 0.0 {
                        face[layer + 1]
                    } else {
                        face[layer]
                    };
                    let d = (to - x) / mu;
                    let k = spectra[slab.spectrum[layer]][i];
                    let a = w * crate::lbl::absorbed(k * d);
                    t[layer] += a;
                    w -= a;
                    x = to;
                    let next = if mu > 0.0 {
                        (layer + 1 < n).then_some(layer + 1)
                    } else {
                        layer.checked_sub(1)
                    };
                    match next {
                        Some(l) => layer = l,
                        None => {
                            let side = usize::from(mu > 0.0);
                            let eps = slab.walls[side].emissivity;
                            t[n + side] += eps * w;
                            w *= 1.0 - eps;
                            let c = r(ev, P_DIR).sqrt();
                            mu = if side == 0 { c } else { -c };
                        }
                    }
                    if w < 1e-4 * w0 {
                        if w <= 0.0 {
                            break;
                        }
                        // roulette: survive with probability 1/2 at twice the weight
                        if r(ev, P_ROULETTE) < 0.5 {
                            w *= 2.0;
                        } else {
                            break;
                        }
                    }
                    ev += 1;
                }
            }
            t
        })
        .collect();
    let m = n + 2;
    let mut mean = vec![0.0; m];
    let mut sq = vec![0.0; m];
    for t in &batches {
        for k in 0..m {
            // batch estimate of the full call: tally × nb
            let v = t[k] * nb as f64;
            mean[k] += v / nb as f64;
            sq[k] += v * v / nb as f64;
        }
    }
    let err: Vec<f64> = (0..m)
        .map(|k| ((sq[k] - mean[k] * mean[k]).max(0.0) / (nb as f64 - 1.0)).sqrt())
        .collect();
    let emitted_wall = |k: usize| power[n + k];
    let wall_absorbed = [mean[n], mean[n + 1]];
    Ok(SlabResult {
        wall_absorbed,
        wall_net: [
            wall_absorbed[0] - emitted_wall(0),
            wall_absorbed[1] - emitted_wall(1),
        ],
        source: (0..n)
            .map(|j| (mean[j] - power[j]) / slab.thickness[j])
            .collect(),
        wall_net_error: [err[n], err[n + 1]],
        source_error: (0..n).map(|j| err[j] / slab.thickness[j]).collect(),
        spectral_wall_net: [Vec::new(), Vec::new()],
    })
}

/// SIGMA T⁴ for checks.
pub fn sigma_t4(t: f64) -> f64 {
    SIGMA * t.powi(4)
}
