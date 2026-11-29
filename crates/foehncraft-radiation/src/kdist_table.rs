//! Look-up tables of the k-distribution models of gas radiation (RA4):
//! full-spectrum correlated-k (FSCK; Modest & Zhang 2002, Modest 2003) and
//! the rank-correlated SLW model (Denison & Webb 1993; Solovjov et al.
//! 2017), which is FSCK on quadrature cells set by supplemental absorption
//! cross sections.
//!
//! Both turn the spectrum into a few grey gases. Grey gas j of a cell has
//! the absorption coefficient κ_j = k(T₀, φ; g₀ⱼ), the k-distribution of
//! the cell's state φ = (T, x) Planck-weighted at the reference temperature
//! T₀, and emits the share wⱼ·a(T, T₀, g₀ⱼ)·f(T) of σT⁴: wⱼ the weight of
//! the node, a the stretching factor of the reference spectrum and f(T) the
//! fraction of σT⁴ in the band of the spectra the table was made from. A
//! wall at T_w emits the same shares, and the rest 1 − f(T_w) into a
//! transparent gas. The tables are made by the tool `radiation.lbl` from
//! our own line-by-line spectra (RA3, `[lbl.table]`); this module reads
//! them and interpolates in the temperature and the mole fractions.
//!
//! The interpolation is linear in the mole fractions (k grows about in
//! proportion to them) and, between the two temperatures around the state,
//! linear in the logarithm of k when both values are positive (k changes by
//! decades with the temperature), linear otherwise; linear in a and f. States outside the table are clamped to
//! its edge and counted by the caller through [`Lookup::clamped`].

use anyhow::{Result, bail};
use serde::{Deserialize, Serialize};

/// Format of the table files.
pub const FORMAT: &str = "foehncraft-kdist-table-1";

/// A k-distribution table (FSCK or SLW).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct KdistTable {
    /// [`FORMAT`].
    pub format: String,
    /// `fsck` or `slw`.
    pub model: String,
    /// Where the spectra came from (line list, grid, line shape).
    pub provenance: String,
    /// Total pressure of all states (Pa).
    pub pressure: f64,
    /// The reference temperature T₀ (K).
    pub t0: f64,
    /// The reference state: its temperature (K) and mole fractions in the
    /// order of `species`.
    pub reference_temperature: f64,
    /// Mole fractions of the reference state.
    pub reference_fractions: Vec<f64>,
    /// g nodes of the grey gases, increasing in (0, 1).
    pub g: Vec<f64>,
    /// Weights of the nodes; they sum to 1.
    pub w: Vec<f64>,
    /// SLW only: the absorption cross section of each node on the
    /// reference state (m²/mol; 0 for the transparent gas).
    #[serde(default)]
    pub cross_sections: Vec<f64>,
    /// Gas temperatures of the table (K), increasing.
    pub temperatures: Vec<f64>,
    /// Names of the absorbing species (`H2O`, `CO2`).
    pub species: Vec<String>,
    /// Mole fractions of each species in the table, increasing.
    pub fractions: Vec<Vec<f64>>,
    /// k(T₀, φ; g₀ⱼ) (1/m) at every state and node: temperature slowest,
    /// then the species in order, the node fastest.
    pub k: Vec<f64>,
    /// a(T, T₀, g₀ⱼ) at every table temperature and node, node fastest.
    pub a: Vec<f64>,
    /// Fraction of σT⁴ in the band of the spectra at every table
    /// temperature.
    pub band_fraction: Vec<f64>,
}

fn increasing(v: &[f64]) -> bool {
    v.windows(2).all(|p| p[0] < p[1])
}

impl KdistTable {
    /// Number of grey gases (nodes).
    pub fn n(&self) -> usize {
        self.g.len()
    }

    /// Number of states (temperatures times the mole-fraction grid).
    pub fn n_states(&self) -> usize {
        self.fractions
            .iter()
            .fold(self.temperatures.len(), |n, f| n * f.len())
    }

    /// Checks the table: the format, sizes against the declared axes,
    /// increasing axes, weights that sum to 1, finite non-negative values.
    pub fn check(&self) -> Result<()> {
        if self.format != FORMAT {
            bail!(
                "k-distribution table: format `{}`, expected `{FORMAT}`",
                self.format
            );
        }
        if self.model != "fsck" && self.model != "slw" {
            bail!("k-distribution table: model `{}`: fsck or slw", self.model);
        }
        let n = self.n();
        if n == 0 || self.w.len() != n {
            bail!(
                "k-distribution table: {} g nodes and {} weights",
                n,
                self.w.len()
            );
        }
        if !increasing(&self.g) || self.g[0] <= 0.0 || self.g[n - 1] >= 1.0 {
            bail!("k-distribution table: g nodes must increase inside (0, 1)");
        }
        let ws: f64 = self.w.iter().sum();
        if self.w.iter().any(|w| w.is_nan() || *w <= 0.0) || (ws - 1.0).abs() > 1e-9 {
            bail!("k-distribution table: weights > 0 that sum to 1 (sum {ws})");
        }
        if !self.cross_sections.is_empty() && self.cross_sections.len() != n {
            bail!("k-distribution table: one cross section per node");
        }
        let nt = self.temperatures.len();
        if nt == 0 || !increasing(&self.temperatures) || self.temperatures[0] <= 0.0 {
            bail!("k-distribution table: temperatures > 0, increasing");
        }
        if self.species.len() != self.fractions.len()
            || self.reference_fractions.len() != self.species.len()
        {
            bail!(
                "k-distribution table: one mole-fraction axis and reference fraction per species"
            );
        }
        for (s, f) in self.species.iter().zip(&self.fractions) {
            if f.is_empty() || !increasing(f) || f[0] < 0.0 || f[f.len() - 1] > 1.0 {
                bail!("k-distribution table: mole fractions of {s} in [0, 1], increasing");
            }
        }
        let states = self.n_states();
        let need = states.checked_mul(n);
        if need != Some(self.k.len()) {
            bail!(
                "k-distribution table: {} values of k for {states} states × {n} nodes",
                self.k.len()
            );
        }
        if self.a.len() != nt * n || self.band_fraction.len() != nt {
            bail!("k-distribution table: a and band_fraction need one row per temperature");
        }
        let ok = |v: &f64| v.is_finite() && *v >= 0.0;
        if !self.k.iter().all(ok) || !self.a.iter().all(ok) {
            bail!("k-distribution table: k and a must be finite and ≥ 0");
        }
        if !self.band_fraction.iter().all(|f| ok(f) && *f <= 1.0 + 1e-9) {
            bail!("k-distribution table: band fractions in [0, 1]");
        }
        if !(self.pressure > 0.0 && self.t0 > 0.0 && self.reference_temperature > 0.0) {
            bail!("k-distribution table: pressure and temperatures > 0");
        }
        Ok(())
    }

    /// Reads a table from JSON and checks it.
    pub fn from_json(text: &str) -> Result<Self> {
        let t: Self =
            serde_json::from_str(text).map_err(|e| anyhow::anyhow!("k-distribution table: {e}"))?;
        t.check()?;
        Ok(t)
    }

    /// The table as JSON.
    pub fn to_json(&self) -> Result<String> {
        Ok(serde_json::to_string(self)?)
    }

    /// A look-up with its scratch space.
    pub fn lookup(&self) -> Lookup<'_> {
        Lookup {
            t: self,
            clamped: 0,
        }
    }
}

/// Position on one axis: lower index and weight of the upper neighbour;
/// clamped at the ends.
fn locate(axis: &[f64], v: f64) -> (usize, f64, bool) {
    let n = axis.len();
    if n == 1 {
        return (0, 0.0, v != axis[0]);
    }
    if v <= axis[0] {
        return (0, 0.0, v < axis[0]);
    }
    if v >= axis[n - 1] {
        return (n - 2, 1.0, v > axis[n - 1]);
    }
    let i = axis.partition_point(|&a| a <= v) - 1;
    let i = i.min(n - 2);
    (i, (v - axis[i]) / (axis[i + 1] - axis[i]), false)
}

/// Interpolates in a table; counts the states it clamped.
pub struct Lookup<'a> {
    t: &'a KdistTable,
    /// Number of look-ups outside the table (clamped to its edge).
    pub clamped: u64,
}

impl Lookup<'_> {
    /// κⱼ (1/m) of the grey gases at temperature `temp` (K) and the mole
    /// fractions `x` (in the order of the table's species), into `out`.
    pub fn kappa(&mut self, temp: f64, x: &[f64], out: &mut [f64]) {
        let t = self.t;
        let n = t.n();
        assert_eq!(x.len(), t.species.len(), "one mole fraction per species");
        assert_eq!(out.len(), n, "one value per node");
        // axes: temperature, then the species
        let mut pos = Vec::with_capacity(1 + x.len());
        let mut dims = Vec::with_capacity(1 + x.len());
        let mut clamped = false;
        let (i, f, c) = locate(&t.temperatures, temp);
        pos.push((i, f));
        dims.push(t.temperatures.len());
        clamped |= c;
        for (axis, &v) in t.fractions.iter().zip(x) {
            let (i, f, c) = locate(axis, v);
            pos.push((i, f));
            dims.push(axis.len());
            clamped |= c;
        }
        if clamped {
            self.clamped += 1;
        }
        // linear over the mole-fraction corners at the two temperatures,
        // then logarithmic in T between positive values (k changes by
        // decades with T, about in proportion to x)
        let d = pos.len() - 1;
        let n_t = dims[0];
        let (it, ft) = pos[0];
        let rows = [it, (it + 1).min(n_t - 1)];
        let mut corners: Vec<(f64, usize)> = Vec::with_capacity(1 << d);
        let mut at_t = [vec![0.0; n], vec![0.0; n]];
        for (r, &row) in rows.iter().enumerate() {
            corners.clear();
            for m in 0..(1usize << d) {
                let mut wgt = 1.0;
                let mut idx = row;
                for (k, (&(i, f), &nd)) in pos[1..].iter().zip(&dims[1..]).enumerate() {
                    let up = (m >> k) & 1 == 1;
                    let (ii, ww) = if up {
                        ((i + 1).min(nd - 1), f)
                    } else {
                        (i, 1.0 - f)
                    };
                    wgt *= ww;
                    idx = idx * nd + ii;
                }
                if wgt > 0.0 {
                    corners.push((wgt, idx));
                }
            }
            for (j, v) in at_t[r].iter_mut().enumerate() {
                *v = corners.iter().map(|&(w, s)| w * t.k[s * n + j]).sum();
            }
        }
        for (j, o) in out.iter_mut().enumerate() {
            let (lo, hi) = (at_t[0][j], at_t[1][j]);
            *o = if ft == 0.0 {
                lo
            } else if ft == 1.0 {
                hi
            } else if lo > 0.0 && hi > 0.0 {
                (lo.ln() + ft * (hi.ln() - lo.ln())).exp()
            } else {
                lo + ft * (hi - lo)
            };
        }
    }

    /// The emission shares wⱼ·a(T, T₀, g₀ⱼ)·f(T) of σT⁴ of the grey gases at
    /// temperature `temp` (K), into `out`; returns their sum, the share
    /// emitted in the band (the rest belongs to the transparent gas).
    pub fn shares(&mut self, temp: f64, out: &mut [f64]) -> f64 {
        let t = self.t;
        let n = t.n();
        assert_eq!(out.len(), n, "one value per node");
        let (i, f, c) = locate(&t.temperatures, temp);
        if c {
            self.clamped += 1;
        }
        let i1 = (i + 1).min(t.temperatures.len() - 1);
        let band = (1.0 - f) * t.band_fraction[i] + f * t.band_fraction[i1];
        let mut sum = 0.0;
        for (j, o) in out.iter_mut().enumerate() {
            let a = (1.0 - f) * t.a[i * n + j] + f * t.a[i1 * n + j];
            *o = t.w[j] * a * band;
            sum += *o;
        }
        sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn small() -> KdistTable {
        // k = x_H2O·(1 + T/1000)·(j+1) on two nodes, made-up stretching
        let temps = vec![500.0, 1000.0, 2000.0];
        let xs = vec![0.0, 0.1, 0.2];
        let mut k = Vec::new();
        for &t in &temps {
            for &x in &xs {
                for j in 0..2 {
                    k.push(x * (1.0 + t / 1000.0) * (j + 1) as f64);
                }
            }
        }
        KdistTable {
            format: FORMAT.into(),
            model: "fsck".into(),
            provenance: "test".into(),
            pressure: 101_325.0,
            t0: 1000.0,
            reference_temperature: 1000.0,
            reference_fractions: vec![0.1],
            g: vec![0.3, 0.8],
            w: vec![0.6, 0.4],
            cross_sections: vec![],
            temperatures: temps,
            species: vec!["H2O".into()],
            fractions: vec![xs],
            k,
            a: vec![1.2, 0.7, 1.0, 1.0, 0.8, 1.3],
            band_fraction: vec![0.9, 0.95, 0.99],
        }
    }

    #[test]
    fn table_round_trips_and_interpolates() {
        let t = small();
        t.check().unwrap();
        let back = KdistTable::from_json(&t.to_json().unwrap()).unwrap();
        assert_eq!(back, t);
        let mut l = t.lookup();
        let mut k = [0.0; 2];
        // on a table point
        l.kappa(1000.0, &[0.1], &mut k);
        assert!(
            (k[0] - 0.2).abs() < 1e-12 && (k[1] - 0.4).abs() < 1e-12,
            "{k:?}"
        );
        // linear in x where a corner is zero (x = 0)
        l.kappa(1000.0, &[0.05], &mut k);
        assert!((k[0] - 0.1).abs() < 1e-12, "{k:?}");
        // logarithmic in T between positive values
        l.kappa(750.0, &[0.1], &mut k);
        let e = (0.5 * (0.15f64.ln() + 0.2f64.ln())).exp(); // between the rows at 500 and 1000 K
        assert!((k[0] - e).abs() < 1e-12, "{k:?} vs {e}");
        assert_eq!(l.clamped, 0);
        // clamped above the table
        l.kappa(2500.0, &[0.1], &mut k);
        assert!((k[0] - 0.3).abs() < 1e-12 && l.clamped == 1);
        // shares: w·a·f, the reference row sums to f
        let mut s = [0.0; 2];
        let sum = l.shares(1000.0, &mut s);
        assert!((sum - 0.95).abs() < 1e-12, "{sum}");
        let sum = l.shares(500.0, &mut s);
        assert!(
            (s[0] - 0.6 * 1.2 * 0.9).abs() < 1e-12 && (sum - 0.9 * (0.72 + 0.28)).abs() < 1e-12
        );
    }

    #[test]
    fn broken_tables_end_in_errors() {
        let mut t = small();
        t.k.pop();
        assert!(t.check().is_err());
        let mut t = small();
        t.w = vec![0.5, 0.4];
        assert!(t.check().is_err());
        let mut t = small();
        t.temperatures = vec![500.0, 400.0, 2000.0];
        assert!(t.check().is_err());
        let mut t = small();
        t.a[0] = f64::NAN;
        assert!(t.check().is_err());
        assert!(KdistTable::from_json("{").is_err());
        assert!(KdistTable::from_json("{\"format\": 1}").is_err());
    }
}
