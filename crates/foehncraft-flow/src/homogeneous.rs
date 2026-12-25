//! Statistics over homogeneous directions (step 37, LES2, D482): the
//! profiles of the time and space means, and the one-dimensional energy
//! spectra and two-point correlations along a homogeneous direction.
//!
//! `[output.statistics] homogeneous = ["x", "z"]` averages the field
//! moments of D71 over the cells that share their coordinates in the other
//! directions (a channel: over the planes y = const). The cells are
//! grouped by their centroid coordinates, equal to 10⁻⁶ of the extent of
//! the mesh. Per group, with the cell volumes V as weights and ⟨·⟩ the
//! volume mean of the group:
//!
//!   mean  ⟨m⟩,
//!   rms   √(⟨M/W + m²⟩ − ⟨m⟩²),
//!   cov   ⟨C/W + m_i m_j⟩ − ⟨m_i⟩⟨m_j⟩,
//!
//! the moments about the mean of the group in time and space: the
//! Reynolds stresses of the resolved field (`statistics_profile.csv`).
//!
//! `spectra = true` adds, for each homogeneous direction, the energy
//! spectra E_ii(k) of the three velocity components and their two-point
//! correlations R_ii(r)/R_ii(0) along the lines of cells in that
//! direction. Each line must hold the same number n of cells, equally
//! spaced over the period L (a structured periodic direction). At every
//! accepted step after `start`, the fluctuation about the line mean,
//! x_j, is transformed, X_m = Σ_j x_j e^{−2πi jm/n}, and the one-sided
//! spectral density E(k_m) = c_m |X_m|²/(n² Δk), k_m = m Δk, Δk = 2π/L,
//! c_m = 2 except at m = 0 and m = n/2, is averaged over the lines and in
//! time (weight Δt); Σ_m E(k_m) Δk is then the mean of x² over the line.
//! The correlation R(r_l) = (1/n) Σ_j x_j x_{j+l} (periodic), r_l = l L/n,
//! is averaged the same way (`statistics_spectra_<axis>.csv`,
//! `statistics_correlation_<axis>.csv`).

use crate::statistics::FieldMoments;
use anyhow::{Result, bail};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// A coordinate direction.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "lowercase")]
pub enum Axis {
    /// x.
    X,
    /// y.
    Y,
    /// z.
    Z,
}

impl Axis {
    /// 0, 1, 2.
    pub fn index(self) -> usize {
        match self {
            Self::X => 0,
            Self::Y => 1,
            Self::Z => 2,
        }
    }

    /// "x", "y", "z".
    pub fn name(self) -> &'static str {
        ["x", "y", "z"][self.index()]
    }
}

/// The cells grouped by their coordinates along `keep` (rounded to
/// 10⁻⁶ of the extent): the group of each cell and the coordinates of
/// each group, in ascending order.
pub fn groups(centroids: &[[f64; 3]], keep: &[usize]) -> (Vec<usize>, Vec<Vec<f64>>) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for c in centroids {
        for d in 0..3 {
            lo[d] = lo[d].min(c[d]);
            hi[d] = hi[d].max(c[d]);
        }
    }
    let ext = (0..3)
        .map(|d| hi[d] - lo[d])
        .fold(0.0f64, f64::max)
        .max(1e-300);
    let tol = 1e-6 * ext;
    let key = |c: &[f64; 3]| -> Vec<i64> {
        keep.iter()
            .map(|&d| ((c[d] - lo[d]) / tol).round() as i64)
            .collect()
    };
    let mut map: BTreeMap<Vec<i64>, usize> = BTreeMap::new();
    for c in centroids {
        let n = map.len();
        map.entry(key(c)).or_insert(n);
    }
    // ascending order of the keys
    let mut order = vec![0usize; map.len()];
    let mut coords = vec![Vec::new(); map.len()];
    for (rank, (k, &first)) in map.iter().enumerate() {
        order[first] = rank;
        coords[rank] = keep
            .iter()
            .zip(k)
            .map(|(&d, &i)| lo[d] + i as f64 * tol)
            .collect();
    }
    let group = centroids.iter().map(|c| order[map[&key(c)]]).collect();
    (group, coords)
}

/// `statistics_profile.csv` without its preamble: the header and the
/// rows of the profile of `f` over the groups of cells.
pub fn profile(
    f: &FieldMoments,
    volume: &[f64],
    group: &[usize],
    coords: &[Vec<f64>],
    axes: &[&str],
) -> (String, Vec<String>) {
    let ng = coords.len();
    let mut vol = vec![0.0; ng];
    let mut cells = vec![0usize; ng];
    for (c, &g) in group.iter().enumerate() {
        vol[g] += volume[c];
        cells[g] += 1;
    }
    let avg = |x: &dyn Fn(usize) -> f64| -> Vec<f64> {
        let mut s = vec![0.0; ng];
        for (c, &g) in group.iter().enumerate() {
            s[g] += volume[c] * x(c);
        }
        s.iter().zip(&vol).map(|(a, v)| a / v.max(1e-300)).collect()
    };
    let nv = f.names.len();
    let means: Vec<Vec<f64>> = (0..nv).map(|v| avg(&|c| f.mean(v)[c])).collect();
    let mut cols: Vec<(String, Vec<f64>)> = Vec::new();
    for (v, n) in f.names.iter().enumerate() {
        cols.push((format!("mean_{n}"), means[v].clone()));
    }
    for (v, n) in f.names.iter().enumerate() {
        let r = f.rms(v);
        let m = f.mean(v);
        let second = avg(&|c| r[c] * r[c] + m[c] * m[c]);
        let rms = second
            .iter()
            .zip(&means[v])
            .map(|(s, a)| (s - a * a).max(0.0).sqrt())
            .collect();
        cols.push((format!("rms_{n}"), rms));
    }
    for (p, (i, j, n)) in f.pairs.iter().enumerate() {
        let cv = f.covariance(p);
        let (mi, mj) = (f.mean(*i), f.mean(*j));
        let second = avg(&|c| cv[c] + mi[c] * mj[c]);
        let out = second
            .iter()
            .zip(means[*i].iter().zip(&means[*j]))
            .map(|(s, (a, b))| s - a * b)
            .collect();
        cols.push((n.clone(), out));
    }
    let mut head: Vec<String> = axes.iter().map(|a| a.to_string()).collect();
    head.push("cells".into());
    head.push("volume".into());
    head.extend(cols.iter().map(|(n, _)| n.clone()));
    let rows = (0..ng)
        .map(|g| {
            let mut r: Vec<String> = coords[g].iter().map(|x| format!("{x:e}")).collect();
            r.push(cells[g].to_string());
            r.push(format!("{:e}", vol[g]));
            r.extend(cols.iter().map(|(_, v)| format!("{:e}", v[g])));
            r.join(",")
        })
        .collect();
    (head.join(","), rows)
}

/// The time-averaged spectra and correlations along one direction.
#[derive(Debug, Clone)]
pub struct Spectra {
    /// The direction.
    pub axis: Axis,
    lines: Vec<Vec<usize>>,
    n: usize,
    length: f64,
    cos: Vec<f64>,
    sin: Vec<f64>,
    /// Σ h E per component and wavenumber m = 0..=n/2.
    energy: [Vec<f64>; 3],
    /// Σ h R per component and separation l = 0..=n/2.
    corr: [Vec<f64>; 3],
    /// Σ h.
    pub weight: f64,
}

impl Spectra {
    /// The lines of cells along `axis`; an error when the lines do not
    /// all hold the same number of equally spaced cells.
    pub fn new(centroids: &[[f64; 3]], axis: Axis) -> Result<Self> {
        let a = axis.index();
        let keep: Vec<usize> = (0..3).filter(|&d| d != a).collect();
        let (group, coords) = groups(centroids, &keep);
        let mut lines = vec![Vec::new(); coords.len()];
        for (c, &g) in group.iter().enumerate() {
            lines[g].push(c);
        }
        for l in &mut lines {
            l.sort_by(|&p, &q| centroids[p][a].total_cmp(&centroids[q][a]));
        }
        let n = lines.first().map_or(0, Vec::len);
        if n < 4 || lines.iter().any(|l| l.len() != n) {
            bail!(
                "[output.statistics] spectra along {}: the lines of cells along {} must all hold \
                 the same number (at least 4) of cells",
                axis.name(),
                axis.name()
            );
        }
        // equal spacing; the period from it
        let l0 = &lines[0];
        let h = (centroids[l0[n - 1]][a] - centroids[l0[0]][a]) / (n - 1) as f64;
        for l in &lines {
            for w in l.windows(2) {
                let d = centroids[w[1]][a] - centroids[w[0]][a];
                if (d - h).abs() > 1e-6 * h.abs().max(1e-300) {
                    bail!(
                        "[output.statistics] spectra along {}: the cells must be equally spaced \
                         along {}",
                        axis.name(),
                        axis.name()
                    );
                }
            }
        }
        let tau = std::f64::consts::TAU;
        let cos = (0..n).map(|j| (tau * j as f64 / n as f64).cos()).collect();
        let sin = (0..n).map(|j| (tau * j as f64 / n as f64).sin()).collect();
        let half = n / 2 + 1;
        Ok(Self {
            axis,
            lines,
            n,
            length: h * n as f64,
            cos,
            sin,
            energy: std::array::from_fn(|_| vec![0.0; half]),
            corr: std::array::from_fn(|_| vec![0.0; half]),
            weight: 0.0,
        })
    }

    /// Adds the velocity `u` (three components per cell) with the weight
    /// `h`.
    pub fn add(&mut self, h: f64, u: [&[f64]; 3]) {
        if h <= 0.0 {
            return;
        }
        let n = self.n;
        let half = n / 2 + 1;
        let dk = std::f64::consts::TAU / self.length;
        let nl = self.lines.len() as f64;
        let mut x = vec![0.0; n];
        for (comp, uc) in u.iter().enumerate() {
            let mut e = vec![0.0; half];
            let mut r = vec![0.0; half];
            for line in &self.lines {
                let mean = line.iter().map(|&c| uc[c]).sum::<f64>() / n as f64;
                for (xj, &c) in x.iter_mut().zip(line) {
                    *xj = uc[c] - mean;
                }
                for (m, em) in e.iter_mut().enumerate() {
                    let (mut re, mut im) = (0.0, 0.0);
                    for (j, xj) in x.iter().enumerate() {
                        let k = (j * m) % n;
                        re += xj * self.cos[k];
                        im -= xj * self.sin[k];
                    }
                    let c = if m == 0 || 2 * m == n { 1.0 } else { 2.0 };
                    *em += c * (re * re + im * im) / (n as f64 * n as f64 * dk);
                }
                for (l, rl) in r.iter_mut().enumerate() {
                    let s: f64 = (0..n).map(|j| x[j] * x[(j + l) % n]).sum();
                    *rl += s / n as f64;
                }
            }
            for m in 0..half {
                self.energy[comp][m] += h * e[m] / nl;
                self.corr[comp][m] += h * r[m] / nl;
            }
        }
        self.weight += h;
    }

    /// E_uu + E_vv + E_ww of the wavenumbers m = 1..=n/2.
    pub fn total(&self) -> Vec<f64> {
        let w = self.weight.max(1e-300);
        (1..self.n / 2 + 1)
            .map(|m| self.energy.iter().map(|e| e[m]).sum::<f64>() / w)
            .collect()
    }

    /// The tables without their preambles: (header, rows) of the spectra
    /// and of the correlations.
    pub fn tables(&self) -> ((String, Vec<String>), (String, Vec<String>)) {
        let w = self.weight.max(1e-300);
        let dk = std::f64::consts::TAU / self.length;
        let half = self.n / 2 + 1;
        let spectra = (1..half)
            .map(|m| {
                format!(
                    "{:e},{:e},{:e},{:e}",
                    m as f64 * dk,
                    self.energy[0][m] / w,
                    self.energy[1][m] / w,
                    self.energy[2][m] / w
                )
            })
            .collect();
        let r0: Vec<f64> = (0..3).map(|c| self.corr[c][0] / w).collect();
        let norm = |c: usize, l: usize| {
            if r0[c] > 0.0 {
                self.corr[c][l] / w / r0[c]
            } else {
                0.0
            }
        };
        let corr = (0..half)
            .map(|l| {
                format!(
                    "{:e},{:e},{:e},{:e}",
                    l as f64 * self.length / self.n as f64,
                    norm(0, l),
                    norm(1, l),
                    norm(2, l)
                )
            })
            .collect();
        (
            ("wavenumber,E_uu,E_vv,E_ww".into(), spectra),
            ("separation,R_uu,R_vv,R_ww".into(), corr),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn box_cells(n: usize) -> Vec<[f64; 3]> {
        let h = 1.0 / n as f64;
        let mut c = Vec::new();
        for k in 0..2 {
            for j in 0..3 {
                for i in 0..n {
                    c.push([(i as f64 + 0.5) * h, (j as f64 + 0.5) * 0.1, k as f64 * 0.2]);
                }
            }
        }
        c
    }

    #[test]
    fn groups_by_the_kept_coordinates() {
        let c = box_cells(8);
        let (g, coords) = groups(&c, &[1]);
        assert_eq!(coords.len(), 3);
        assert_eq!(g.iter().filter(|&&x| x == 1).count(), 16);
        assert!((coords[2][0] - 0.25).abs() < 1e-6);
    }

    #[test]
    fn a_single_mode_has_its_energy_at_its_wavenumber() {
        let n = 16;
        let c = box_cells(n);
        let mut s = Spectra::new(&c, Axis::X).unwrap();
        let tau = std::f64::consts::TAU;
        let u: Vec<f64> = c.iter().map(|p| 0.5 + (3.0 * tau * p[0]).cos()).collect();
        let z = vec![0.0; c.len()];
        s.add(0.1, [&u, &z, &z]);
        s.add(0.3, [&u, &z, &z]);
        let ((_, rows), (_, corr)) = s.tables();
        let e: Vec<f64> = rows
            .iter()
            .map(|r| r.split(',').nth(1).unwrap().parse().unwrap())
            .collect();
        // Σ E Δk = mean of x² = ½ (amplitude 1)
        let dk = tau;
        let total: f64 = e.iter().sum::<f64>() * dk;
        assert!((total - 0.5).abs() < 1e-12, "{total}");
        assert!((e[2] * dk - 0.5).abs() < 1e-12, "{e:?}");
        // R(r) = cos(k r)
        let r2: f64 = corr[2].split(',').nth(1).unwrap().parse().unwrap();
        assert!((r2 - (3.0 * tau * 2.0 / n as f64).cos()).abs() < 1e-12);
    }

    #[test]
    fn uneven_lines_are_refused() {
        let mut c = box_cells(8);
        c.pop();
        assert!(Spectra::new(&c, Axis::X).is_err());
    }

    #[test]
    fn profile_holds_the_spatial_fluctuation() {
        // two cells of one plane with the steady values 1 and 3: mean 2,
        // rms 1 (spatial), no time fluctuation
        let mut f = FieldMoments::new(vec!["a".into()], vec![], 2);
        f.add(1.0, &[&[1.0, 3.0]]);
        f.add(1.0, &[&[1.0, 3.0]]);
        let (head, rows) = profile(&f, &[1.0, 1.0], &[0, 0], &[vec![0.5]], &["y"]);
        assert_eq!(head, "y,cells,volume,mean_a,rms_a");
        let v: Vec<f64> = rows[0].split(',').map(|x| x.parse().unwrap()).collect();
        assert!(
            (v[3] - 2.0).abs() < 1e-12 && (v[4] - 1.0).abs() < 1e-12,
            "{v:?}"
        );
    }
}
