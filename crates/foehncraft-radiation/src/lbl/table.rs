//! FSCK and SLW look-up tables from line-by-line spectra (RA4): the
//! k-distribution of every state of a grid of temperatures and mole
//! fractions at the reference temperature, the stretching factors of the
//! reference spectrum and the band fraction of σT⁴, written as a
//! [`KdistTable`].

use anyhow::{Result, bail};

use super::kdist::{
    GQuadrature, band_emission, group_band, group_k_distribution, group_stretching, k_distribution,
    molar_density, scaling_groups, slw_quadrature, stretching,
};
use super::spectrum::{Grid, SIGMA, State};
use crate::kdist_table::{FORMAT, KdistTable};

/// The quadrature of the table.
#[derive(Debug, Clone, PartialEq)]
pub enum TableModel {
    /// FSCK on a two-panel Gauss–Legendre quadrature in g.
    Fsck {
        /// Number of g points (even).
        points: usize,
        /// Split of the two panels.
        split: f64,
    },
    /// Rank-correlated SLW with log-spaced supplemental cross sections.
    Slw {
        /// Grey gases besides the transparent one.
        gases: usize,
        /// Smallest and largest supplemental cross section (m²/mol).
        cross_sections: [f64; 2],
    },
}

/// What a table covers.
#[derive(Debug, Clone, PartialEq)]
pub struct TableSpec {
    /// The quadrature.
    pub model: TableModel,
    /// Reference temperature T₀ (K).
    pub t0: f64,
    /// Reference state φ₀ (its pressure is the table's pressure).
    pub reference: State,
    /// Gas temperatures (K), increasing.
    pub temperatures: Vec<f64>,
    /// The absorbing species: HITRAN number and name.
    pub species: Vec<(u8, String)>,
    /// Mole fractions per species, increasing.
    pub fractions: Vec<Vec<f64>>,
    /// Where the spectra come from.
    pub provenance: String,
    /// FSCK: number of spectral groups (multi-group FSCK of Zhang & Modest
    /// 2003; 1 = one k-distribution over the whole spectrum). The grid
    /// points are grouped by the ratio of the absorption coefficient of
    /// the reference mixture at the highest and the lowest temperature of
    /// the table; every group takes the quadrature of `model`, so the
    /// table has `groups` times as many grey gases.
    pub groups: usize,
}

/// The states of a table in its storage order: temperature slowest, then
/// the species in order.
pub fn states(spec: &TableSpec) -> Vec<State> {
    let mut out = Vec::new();
    let dims: Vec<usize> = spec.fractions.iter().map(Vec::len).collect();
    let combos: usize = dims.iter().product();
    for &t in &spec.temperatures {
        for c in 0..combos {
            let mut rest = c;
            let mut idx = vec![0; dims.len()];
            for (k, &d) in dims.iter().enumerate().rev() {
                idx[k] = rest % d;
                rest /= d;
            }
            let x = spec
                .species
                .iter()
                .zip(&spec.fractions)
                .zip(&idx)
                .map(|(((m, _), f), &i)| (*m, f[i]))
                .collect();
            out.push(State {
                temperature: t,
                pressure: spec.reference.pressure,
                mole_fractions: x,
            });
        }
    }
    out
}

/// Builds the table: `spectrum` gives κ_η of a state on `grid`.
pub fn build(
    spec: &TableSpec,
    grid: &Grid,
    spectrum: impl Fn(&State) -> Result<Vec<f64>>,
) -> Result<KdistTable> {
    if spec.t0.is_nan() || spec.t0 <= 0.0 || spec.temperatures.is_empty() {
        bail!("table: t0 > 0 and at least one temperature");
    }
    if spec.species.len() != spec.fractions.len() || spec.species.is_empty() {
        bail!("table: one mole-fraction axis per species");
    }
    let reference = spectrum(&spec.reference)?;
    let (q, cross_sections, model) = match &spec.model {
        TableModel::Fsck { points, split } => {
            if *points < 2 || points % 2 != 0 || !(*split > 0.0 && *split < 1.0) {
                bail!("table: fsck needs an even number of points ≥ 2 and 0 < split < 1");
            }
            (GQuadrature::two_panel(*points, *split), Vec::new(), "fsck")
        }
        TableModel::Slw {
            gases,
            cross_sections: [c0, c1],
        } => {
            if *gases == 0 || !(*c0 > 0.0 && c1 > c0) {
                bail!("table: slw needs gases ≥ 1 and 0 < cross_sections[0] < [1]");
            }
            let n = molar_density(&spec.reference);
            if n <= 0.0 {
                bail!("table: the reference state has no absorbing gas");
            }
            let (q, cs) = slw_quadrature(&reference, grid, spec.t0, n, *gases, *c0, *c1);
            (q, cs, "slw")
        }
    };
    let all = states(spec);
    let band = |t: f64| band_emission(grid, t);
    let (g, w, k, a) = if spec.groups <= 1 {
        let n = q.g.len();
        let mut k = Vec::with_capacity(all.len() * n);
        for s in &all {
            let kappa = spectrum(s)?;
            k.extend(k_distribution(&kappa, grid, spec.t0, &q.g));
        }
        let mut a = Vec::with_capacity(spec.temperatures.len() * n);
        for &t in &spec.temperatures {
            a.extend(stretching(&reference, grid, spec.t0, t, &q));
        }
        (q.g.clone(), q.w.clone(), k, a)
    } else {
        if model != "fsck" || spec.groups > 64 {
            bail!("table: groups (2 to 64) need the model fsck");
        }
        // the groups: by the change of the reference mixture's spectrum
        // from the coldest to the hottest temperature of the table
        let at = |t: f64| State {
            temperature: t,
            ..spec.reference.clone()
        };
        let (t_lo, t_hi) = (
            spec.temperatures[0],
            spec.temperatures[spec.temperatures.len() - 1],
        );
        let groups = scaling_groups(
            &spectrum(&at(t_hi))?,
            &spectrum(&at(t_lo))?,
            grid,
            spec.t0,
            spec.groups,
        );
        let e0 = band(spec.t0);
        if e0 <= 0.0 {
            bail!("table: no blackbody emission in the band at t0");
        }
        // the nodes of group m sit in its part of [0, 1]: the fraction
        // F_m(T₀) of the band's emission at T₀
        let share: Vec<f64> = groups
            .iter()
            .map(|idx| group_band(grid, idx, spec.t0) / e0)
            .collect();
        let mut g = Vec::new();
        let mut w = Vec::new();
        let mut start = 0.0;
        for &f in &share {
            g.extend(q.g.iter().map(|&v| start + f * v));
            w.extend(q.w.iter().map(|&v| f * v));
            start += f;
        }
        let mut k = Vec::with_capacity(all.len() * g.len());
        for s in &all {
            let kappa = spectrum(s)?;
            for idx in &groups {
                k.extend(group_k_distribution(&kappa, grid, idx, spec.t0, &q.g));
            }
        }
        // w·a is the node's share of the band emission at T:
        // w_i a_m,i(T) E_m(T) / E(T)
        let mut a = Vec::with_capacity(spec.temperatures.len() * g.len());
        for &t in &spec.temperatures {
            let e = band(t);
            for (idx, &f) in groups.iter().zip(&share) {
                let scale = if e > 0.0 && f > 0.0 {
                    group_band(grid, idx, t) / (e * f)
                } else {
                    0.0
                };
                a.extend(
                    group_stretching(&reference, grid, idx, spec.t0, t, &q)
                        .into_iter()
                        .map(|v| v * scale),
                );
            }
        }
        (g, w, k, a)
    };
    let band_fraction: Vec<f64> = spec
        .temperatures
        .iter()
        .map(|&t| (band(t) / (SIGMA * t.powi(4))).min(1.0))
        .collect();
    let reference_fractions = spec
        .species
        .iter()
        .map(|(m, _)| {
            spec.reference
                .mole_fractions
                .iter()
                .find(|p| p.0 == *m)
                .map_or(0.0, |p| p.1)
        })
        .collect();
    let table = KdistTable {
        format: FORMAT.into(),
        model: model.into(),
        provenance: if spec.groups > 1 {
            format!("{}; {} spectral groups", spec.provenance, spec.groups)
        } else {
            spec.provenance.clone()
        },
        pressure: spec.reference.pressure,
        t0: spec.t0,
        reference_temperature: spec.reference.temperature,
        reference_fractions,
        g,
        w,
        cross_sections,
        temperatures: spec.temperatures.clone(),
        species: spec.species.iter().map(|s| s.1.clone()).collect(),
        fractions: spec.fractions.clone(),
        k,
        a,
        band_fraction,
    };
    table.check()?;
    Ok(table)
}

/// The FSCK slab points of a slab from a table: per g node the
/// interpolated κ of every layer and the emission shares times σT⁴ of the
/// layers and black walls. Mole fractions of the layers in the order of the
/// table's species. Returns the points and the number of clamped
/// look-ups. The out-of-band part of the walls' emission is not in the
/// points: compare with [`super::slab::exact`] over the same band.
pub fn slab_points(
    table: &KdistTable,
    thickness: &[f64],
    temperature: &[f64],
    fractions: &[Vec<f64>],
    walls: [f64; 2],
) -> (Vec<super::slab::SlabPoint>, u64) {
    let n = table.n();
    let nl = thickness.len();
    let mut look = table.lookup();
    let mut kap = vec![vec![0.0; n]; nl];
    let mut emis = vec![vec![0.0; n]; nl];
    let mut sh = vec![0.0; n];
    for j in 0..nl {
        look.kappa(temperature[j], &fractions[j], &mut kap[j]);
        look.shares(temperature[j], &mut sh);
        let e = SIGMA * temperature[j].powi(4);
        for i in 0..n {
            emis[j][i] = sh[i] * e / table.w[i];
        }
    }
    let wall = |t: f64, look: &mut crate::kdist_table::Lookup<'_>| -> Vec<f64> {
        let mut s = vec![0.0; n];
        look.shares(t, &mut s);
        let e = SIGMA * t.powi(4);
        s.iter().zip(&table.w).map(|(s, w)| s * e / w).collect()
    };
    let w0 = wall(walls[0], &mut look);
    let w1 = wall(walls[1], &mut look);
    let pts = (0..n)
        .map(|i| super::slab::SlabPoint {
            kappa: (0..nl).map(|j| kap[j][i]).collect(),
            emission: (0..nl).map(|j| emis[j][i]).collect(),
            walls: [w0[i], w1[i]],
            weight: table.w[i],
        })
        .collect();
    (pts, look.clamped)
}
