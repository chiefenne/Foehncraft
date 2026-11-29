//! Our own weighted-sum-of-grey-gases coefficients fitted to line-by-line
//! total emissivities (RA3 part 2; the WSGG model itself is RA2).
//!
//! The total emissivity of a homogeneous isothermal column of pressure path
//! p_a·L is, from the line-by-line spectrum κ_η of the state,
//!
//! ε(T, p_a L) = (1/σT⁴) ∫ E_bη(T) (1 − exp(−κ_η L)) dη,
//!
//! and the WSGG form is
//!
//! ε ≈ Σ_{j=1}^{N} a_j(T) (1 − exp(−k_j p_a L)),  a_j(T) = Σ_m b_{j,m} (T/T_ref)^m
//!
//! with pressure absorption coefficients k_j (1/(m·atm)) and a transparent
//! window a_0 = 1 − Σ a_j. For given k_j the b_{j,m} follow from a linear
//! least-squares fit of the relative error over all temperatures and paths
//! (Householder QR); the k_j are found by Nelder–Mead on log k_j from
//! several starts. This is the procedure of the published fits (e.g.
//! Bordbar, Węcel & Hyppänen, Combust. Flame 161 (2014) 2435–2445), done
//! here on our own line-by-line data, so the coefficients are our own.

use super::spectrum::{ATM, Grid, SIGMA, planck};
use anyhow::{Result, bail};

/// The line-by-line total emissivities of one temperature at the paths.
pub fn emissivities(
    kappa: &[f64],
    grid: &Grid,
    t: f64,
    partial_pressure_atm: f64,
    paths: &[f64],
) -> Vec<f64> {
    let st4 = SIGMA * t.powi(4);
    paths
        .iter()
        .map(|&pl| {
            let l = pl / partial_pressure_atm;
            super::spectrum::integrate(grid, |i| {
                planck(grid.eta(i), t) * -(-kappa[i].max(0.0) * l).exp_m1()
            }) / st4
        })
        .collect()
}

/// The data of a fit: emissivities on a table of temperatures × paths.
#[derive(Debug, Clone, PartialEq)]
pub struct EmissivityTable {
    /// Temperatures (K).
    pub temperatures: Vec<f64>,
    /// Pressure paths p_a·L (m·atm).
    pub paths: Vec<f64>,
    /// `eps[t][l]`: ε at temperature t and path l.
    pub eps: Vec<Vec<f64>>,
}

/// Settings of a fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitSettings {
    /// Number of grey gases N.
    pub gases: usize,
    /// Polynomial order of a_j(T).
    pub order: usize,
    /// Reference temperature of the polynomials (K).
    pub t_ref: f64,
    /// Nelder–Mead iterations per start.
    pub iterations: usize,
}

impl Default for FitSettings {
    fn default() -> Self {
        Self {
            gases: 4,
            order: 4,
            t_ref: 1200.0,
            iterations: 4000,
        }
    }
}

/// A fitted WSGG model.
#[derive(Debug, Clone, PartialEq)]
pub struct WsggFit {
    /// Pressure absorption coefficients k_j (1/(m·atm)), increasing.
    pub k: Vec<f64>,
    /// Polynomial coefficients `b[j][m]` of a_j(T) in (T/T_ref)^m.
    pub b: Vec<Vec<f64>>,
    /// Reference temperature (K).
    pub t_ref: f64,
    /// Root-mean-square relative error over the table.
    pub rms_error: f64,
    /// Largest relative error over the table.
    pub max_error: f64,
    /// Smallest a_j(T) and largest Σ a_j(T) over the table temperatures
    /// (a physical fit has a_j ≥ 0 and Σ a_j ≤ 1).
    pub a_min: f64,
    /// See `a_min`.
    pub a_sum_max: f64,
}

impl WsggFit {
    /// a_j(T).
    pub fn weight(&self, j: usize, t: f64) -> f64 {
        let x = t / self.t_ref;
        self.b[j].iter().rev().fold(0.0, |s, &c| s * x + c)
    }

    /// The WSGG emissivity at T and p_a·L.
    pub fn emissivity(&self, t: f64, path: f64) -> f64 {
        (0..self.k.len())
            .map(|j| self.weight(j, t) * -(-self.k[j] * path).exp_m1())
            .sum()
    }
}

/// Least squares min |A x − y| of a small dense system (rows × cols, row
/// major) by Householder QR; `None` when A is rank deficient.
fn least_squares(a: &mut [f64], y: &mut [f64], rows: usize, cols: usize) -> Option<Vec<f64>> {
    for c in 0..cols {
        let norm = (c..rows)
            .map(|r| a[r * cols + c].powi(2))
            .sum::<f64>()
            .sqrt();
        if norm < 1e-300 {
            return None;
        }
        let alpha = if a[c * cols + c] > 0.0 { -norm } else { norm };
        let mut v: Vec<f64> = (c..rows).map(|r| a[r * cols + c]).collect();
        v[0] -= alpha;
        let vn = v.iter().map(|x| x * x).sum::<f64>();
        if vn < 1e-300 {
            continue;
        }
        for cc in c..cols {
            let d: f64 = (c..rows).map(|r| v[r - c] * a[r * cols + cc]).sum::<f64>() * 2.0 / vn;
            for r in c..rows {
                a[r * cols + cc] -= d * v[r - c];
            }
        }
        let d: f64 = (c..rows).map(|r| v[r - c] * y[r]).sum::<f64>() * 2.0 / vn;
        for r in c..rows {
            y[r] -= d * v[r - c];
        }
    }
    let scale = (0..cols).map(|c| a[c * cols + c].abs()).fold(0.0, f64::max);
    let mut x = vec![0.0; cols];
    for c in (0..cols).rev() {
        let d = a[c * cols + c];
        if d.abs() <= 1e-13 * scale {
            return None;
        }
        let s: f64 = (c + 1..cols).map(|k| a[c * cols + k] * x[k]).sum();
        x[c] = (y[c] - s) / d;
    }
    Some(x)
}

/// The b of given k (relative least squares) and the errors.
fn fit_b(table: &EmissivityTable, k: &[f64], s: &FitSettings) -> Option<WsggFit> {
    let n = k.len();
    let m = s.order + 1;
    let cols = n * m;
    let rows = table.temperatures.len() * table.paths.len();
    let mut a = vec![0.0; rows * cols];
    let mut y = vec![0.0; rows];
    let mut r = 0;
    for (ti, &t) in table.temperatures.iter().enumerate() {
        let x = t / s.t_ref;
        for (li, &pl) in table.paths.iter().enumerate() {
            let e = table.eps[ti][li];
            let w = 1.0 / e.max(1e-12);
            for (j, &kj) in k.iter().enumerate() {
                let g = -(-kj * pl).exp_m1();
                let mut p = 1.0;
                for mm in 0..m {
                    a[r * cols + j * m + mm] = w * g * p;
                    p *= x;
                }
            }
            y[r] = 1.0;
            r += 1;
        }
    }
    let sol = least_squares(&mut a, &mut y, rows, cols)?;
    let b: Vec<Vec<f64>> = (0..n).map(|j| sol[j * m..(j + 1) * m].to_vec()).collect();
    let mut f = WsggFit {
        k: k.to_vec(),
        b,
        t_ref: s.t_ref,
        rms_error: 0.0,
        max_error: 0.0,
        a_min: f64::INFINITY,
        a_sum_max: f64::NEG_INFINITY,
    };
    let mut ss = 0.0;
    for (ti, &t) in table.temperatures.iter().enumerate() {
        let mut sum = 0.0;
        for j in 0..n {
            let aj = f.weight(j, t);
            f.a_min = f.a_min.min(aj);
            sum += aj;
        }
        f.a_sum_max = f.a_sum_max.max(sum);
        for (li, &pl) in table.paths.iter().enumerate() {
            let e = table.eps[ti][li];
            let d = f.emissivity(t, pl) / e - 1.0;
            ss += d * d;
            f.max_error = f.max_error.max(d.abs());
        }
    }
    f.rms_error = (ss / rows as f64).sqrt();
    Some(f)
}

/// Nelder–Mead minimisation of `f` from `x0` with initial step `h`.
fn nelder_mead(
    f: &dyn Fn(&[f64]) -> f64,
    x0: &[f64],
    h: f64,
    iterations: usize,
) -> (Vec<f64>, f64) {
    let n = x0.len();
    let mut pts: Vec<Vec<f64>> = vec![x0.to_vec()];
    for i in 0..n {
        let mut p = x0.to_vec();
        p[i] += h;
        pts.push(p);
    }
    let mut val: Vec<f64> = pts.iter().map(|p| f(p)).collect();
    for _ in 0..iterations {
        let mut idx: Vec<usize> = (0..=n).collect();
        idx.sort_by(|&a, &b| val[a].total_cmp(&val[b]));
        pts = idx.iter().map(|&i| pts[i].clone()).collect();
        val = idx.iter().map(|&i| val[i]).collect();
        if (val[n] - val[0]).abs() <= 1e-12 * val[0].abs().max(1e-30) {
            break;
        }
        let c: Vec<f64> = (0..n)
            .map(|d| pts[..n].iter().map(|p| p[d]).sum::<f64>() / n as f64)
            .collect();
        let at = |t: f64| -> Vec<f64> { (0..n).map(|d| c[d] + t * (pts[n][d] - c[d])).collect() };
        let xr = at(-1.0);
        let fr = f(&xr);
        if fr < val[0] {
            let xe = at(-2.0);
            let fe = f(&xe);
            if fe < fr {
                pts[n] = xe;
                val[n] = fe;
            } else {
                pts[n] = xr;
                val[n] = fr;
            }
        } else if fr < val[n - 1] {
            pts[n] = xr;
            val[n] = fr;
        } else {
            let xc = if fr < val[n] { at(-0.5) } else { at(0.5) };
            let fc = f(&xc);
            if fc < val[n].min(fr) {
                pts[n] = xc;
                val[n] = fc;
            } else {
                let best = pts[0].clone();
                for i in 1..=n {
                    for (p, b) in pts[i].iter_mut().zip(&best) {
                        *p = b + 0.5 * (*p - b);
                    }
                    val[i] = f(&pts[i]);
                }
            }
        }
    }
    let best = (0..=n)
        .min_by(|&a, &b| val[a].total_cmp(&val[b]))
        .unwrap_or(0);
    (pts[best].clone(), val[best])
}

/// Fit a WSGG model to a table of line-by-line emissivities.
pub fn fit(table: &EmissivityTable, s: &FitSettings) -> Result<WsggFit> {
    if s.gases == 0 || s.gases > 8 || s.order > 6 {
        bail!("wsgg fit: 1 to 8 grey gases and a polynomial order up to 6");
    }
    let rows = table.temperatures.len() * table.paths.len();
    if rows < s.gases * (s.order + 1) + s.gases {
        bail!("wsgg fit: the table has fewer points than the fit has unknowns");
    }
    if table.eps.len() != table.temperatures.len()
        || table.eps.iter().any(|r| r.len() != table.paths.len())
        || table
            .eps
            .iter()
            .flatten()
            .any(|&e| e.is_nan() || e <= 0.0 || e >= 1.0)
    {
        bail!("wsgg fit: every emissivity must be in (0, 1), one per temperature and path");
    }
    let cost = |x: &[f64]| -> f64 {
        let mut k: Vec<f64> = x.iter().map(|v| v.exp()).collect();
        k.sort_by(f64::total_cmp);
        if k.windows(2).any(|p| p[1] < 1.0001 * p[0]) {
            return 1e3;
        }
        fit_b(table, &k, s).map_or(1e3, |f| f.rms_error)
    };
    // starts: geometric spreads over the paths' decades
    let lo = table
        .paths
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min)
        .max(1e-6);
    let hi = table
        .paths
        .iter()
        .copied()
        .fold(0.0, f64::max)
        .max(lo * 10.0);
    let span = |a: f64, b: f64| -> Vec<f64> {
        (0..s.gases)
            .map(|j| {
                let f = if s.gases == 1 {
                    0.5
                } else {
                    j as f64 / (s.gases - 1) as f64
                };
                (a + f * (b - a)).ln()
            })
            .collect()
    };
    let starts = [
        span(0.3 / hi, 3.0 / lo),
        span(1.0 / hi, 1.0 / lo),
        span(0.1 / hi, 10.0 / lo),
    ];
    let mut best: Option<(Vec<f64>, f64)> = None;
    for x0 in &starts {
        let mut r = nelder_mead(&cost, x0, 0.7, s.iterations);
        // restart from the best point with a smaller simplex
        r = nelder_mead(&cost, &r.0, 0.2, s.iterations);
        if best.as_ref().is_none_or(|b| r.1 < b.1) {
            best = Some(r);
        }
    }
    let (x, _) = best.unwrap_or_default();
    let mut k: Vec<f64> = x.iter().map(|v| v.exp()).collect();
    k.sort_by(f64::total_cmp);
    match fit_b(table, &k, s) {
        Some(f) => Ok(f),
        None => bail!("wsgg fit: the least-squares system is singular"),
    }
}

/// The total emissivity table of a gas from its line-by-line spectra, one
/// spectrum per temperature, all at the partial pressure p_a (Pa).
pub fn table_from_spectra(
    spectra: &[Vec<f64>],
    grid: &Grid,
    temperatures: &[f64],
    partial_pressure: f64,
    paths: &[f64],
) -> EmissivityTable {
    let pa = partial_pressure / ATM;
    EmissivityTable {
        temperatures: temperatures.to_vec(),
        paths: paths.to_vec(),
        eps: spectra
            .iter()
            .zip(temperatures)
            .map(|(k, &t)| emissivities(k, grid, t, pa, paths))
            .collect(),
    }
}

/// The quadrature points of the fitted WSGG model in a slab between black
/// walls: one point per grey gas (κ_j = k_j·p_a of every layer, emission
/// a_j(T)·σT⁴) and the transparent window (a_0 = 1 − Σ a_j). `pressure_path`
/// holds the partial pressure of the absorbing gases in every layer (atm).
pub fn slab_points(
    f: &WsggFit,
    slab: &super::slab::Slab,
    pressure_path: &[f64],
) -> Vec<super::slab::SlabPoint> {
    let n = slab.thickness.len();
    let e = |t: f64, j: Option<usize>| -> f64 {
        let st4 = SIGMA * t.powi(4);
        match j {
            Some(j) => f.weight(j, t) * st4,
            None => (1.0 - (0..f.k.len()).map(|j| f.weight(j, t)).sum::<f64>()) * st4,
        }
    };
    let gas = |j: Option<usize>| super::slab::SlabPoint {
        kappa: (0..n)
            .map(|l| j.map_or(0.0, |j| f.k[j] * pressure_path[l]))
            .collect(),
        emission: slab.temperature.iter().map(|&t| e(t, j)).collect(),
        walls: [
            e(slab.walls[0].temperature, j),
            e(slab.walls[1].temperature, j),
        ],
        weight: 1.0,
    };
    let mut v: Vec<_> = (0..f.k.len()).map(|j| gas(Some(j))).collect();
    v.push(gas(None));
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn least_squares_solves_an_overdetermined_system() {
        // y = 1 + 2x − x² sampled exactly
        let xs = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0];
        let mut a: Vec<f64> = xs.iter().flat_map(|&x| [1.0, x, x * x]).collect();
        let mut y: Vec<f64> = xs.iter().map(|&x| 1.0 + 2.0 * x - x * x).collect();
        let s = least_squares(&mut a, &mut y, 6, 3).unwrap();
        for (v, e) in s.iter().zip([1.0, 2.0, -1.0]) {
            assert!((v - e).abs() < 1e-12, "{s:?}");
        }
    }

    #[test]
    fn fit_recovers_a_known_wsgg_model() {
        let truth = WsggFit {
            k: vec![0.2, 2.0, 25.0],
            b: vec![vec![0.30, -0.05], vec![0.20, 0.02], vec![0.10, -0.03]],
            t_ref: 1200.0,
            rms_error: 0.0,
            max_error: 0.0,
            a_min: 0.0,
            a_sum_max: 0.0,
        };
        let temperatures: Vec<f64> = (0..8).map(|i| 500.0 + 250.0 * i as f64).collect();
        let paths: Vec<f64> = (0..20).map(|i| 1e-3 * 10f64.powf(i as f64 * 0.2)).collect();
        let eps = temperatures
            .iter()
            .map(|&t| paths.iter().map(|&p| truth.emissivity(t, p)).collect())
            .collect();
        let table = EmissivityTable {
            temperatures,
            paths,
            eps,
        };
        let s = FitSettings {
            gases: 3,
            order: 1,
            ..FitSettings::default()
        };
        let f = fit(&table, &s).unwrap();
        assert!(f.max_error < 1e-5, "{f:?}");
        for (a, b) in f.k.iter().zip(&truth.k) {
            assert!((a / b - 1.0).abs() < 1e-3, "{:?}", f.k);
        }
    }
}
