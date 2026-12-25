//! A-posteriori test of large-eddy simulations with an interface (step 38,
//! LM5, D490): `post.aposteriori`.
//!
//! [`run`] compares runs on coarse meshes with one run on a fine mesh. At
//! each time that both have written, the fine fields are filtered over the
//! blocks of n × n × n cells that make one cell of the coarse run (the box
//! filter, as in [`crate::apriori`]), so that both sides hold the same
//! scales. What a perfect subgrid model would give is then the filtered
//! field, not the fine one. Compared are
//!
//! - the resolved kinetic energy ½ρ̄ū·ū, and the energy that the filter
//!   takes away against the k_sgs of the run;
//! - the interface: its area ∫|∇ᾱ|, the volume of the cells that hold both
//!   fluids 4∫ᾱ(1 − ᾱ), and the thickness of the mixed layer
//!   4∫⟨α⟩(1 − ⟨α⟩)dz of the plane means ⟨·⟩ across `axis`;
//! - the profile ⟨α⟩ and the field ᾱ itself (root mean square of the
//!   difference, and the correlation: how long the run follows the fine one);
//! - the energy spectra along the periodic directions: the energy per
//!   wavenumber of the run over that of the filtered field, as the root mean
//!   square of ln(E/E_fine) and as the ratio in the upper half of the
//!   wavenumbers that the mesh holds;
//! - the drops of each phase: the regions of cells with ᾱ > ½ that hang
//!   together over faces, without the largest one, their number, volume and
//!   Sauter mean diameter.
//!
//! Every quantity is a ratio run/fine, 1 for a perfect model, or a
//! difference, 0. The meshes are boxes of equal hexahedra.

// without HDF5 there are no fields to read
#![cfg_attr(not(feature = "hdf5"), allow(dead_code))]

use crate::apriori::{Fields, Grid};
use crate::diag::{self, Diagnostic};
use crate::homogeneous::{Axis, Spectra};
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// The drops (or bubbles) of one phase.
#[derive(Debug, Clone, Default, Serialize, schemars::JsonSchema)]
pub struct Drops {
    /// Their number, the largest region of the phase not counted.
    pub number: usize,
    /// Their volume together (m³).
    pub volume: f64,
    /// Sauter mean Σd³/Σd² of the diameters of equal volume (m); 0 without
    /// drops.
    pub d32: f64,
    /// The diameters of equal volume (m), largest first.
    pub diameters: Vec<f64>,
}

/// What a field holds, on the mesh of the coarse run.
#[derive(Debug, Clone, Default, Serialize, schemars::JsonSchema)]
pub struct Measures {
    /// Resolved kinetic energy ½∫ρ̄ū·ū (J).
    pub kinetic_energy: f64,
    /// Subgrid kinetic energy (J): of the fine field what the filter takes
    /// away, of the run ∫ρ̄k_sgs with the k equation.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub subgrid_energy: Option<f64>,
    /// Interface area ∫|∇ᾱ| (m²).
    pub interface_area: f64,
    /// 4∫ᾱ(1 − ᾱ) (m³): the cells that hold both fluids.
    pub mixed_volume: f64,
    /// 4∫⟨α⟩(1 − ⟨α⟩) along `axis` (m).
    pub layer_thickness: f64,
    /// Drops of phase 1 in phase 2.
    pub drops_1: Drops,
    /// Drops of phase 2 in phase 1.
    pub drops_2: Drops,
    /// Energy ½(E_uu + E_vv + E_ww) per wavenumber, mean over the periodic
    /// directions (m³/s²).
    pub spectrum: Vec<f64>,
}

/// One coarse run at one time.
#[derive(Debug, Clone, Default, Serialize, schemars::JsonSchema)]
pub struct Moment {
    /// Time (s).
    pub time: f64,
    /// The fine field, filtered.
    pub fine: Measures,
    /// The run.
    pub run: Measures,
    /// Kinetic energy, run over fine.
    pub kinetic_energy_ratio: f64,
    /// Interface area, run over fine.
    pub interface_area_ratio: f64,
    /// Mixed volume, run over fine.
    pub mixed_volume_ratio: f64,
    /// Thickness of the mixed layer, run over fine.
    pub layer_thickness_ratio: f64,
    /// Root mean square difference of the profile ⟨α⟩.
    pub profile_error: f64,
    /// Root mean square difference of ᾱ.
    pub field_error: f64,
    /// Correlation of ᾱ of the two.
    pub field_correlation: f64,
    /// Root mean square of ln(E/E_fine) over the wavenumbers.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spectrum_error: Option<f64>,
    /// Energy in the upper half of the wavenumbers, run over fine.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub small_scales_ratio: Option<f64>,
}

/// One coarse run.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct Comparison {
    /// The name of the run.
    pub name: String,
    /// Its output folder.
    pub directory: PathBuf,
    /// Its cells in x, y and z.
    pub cells: [usize; 3],
    /// Cells of the fine mesh across one of its cells.
    pub mesh_ratio: usize,
    /// The times that both runs have written.
    pub moments: Vec<Moment>,
}

/// What [`run`] found.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct Report {
    /// The output folder of the fine run.
    pub reference: PathBuf,
    /// Its cells in x, y and z.
    pub cells: [usize; 3],
    /// One comparison per run.
    pub runs: Vec<Comparison>,
}

/// A coarse run to compare.
#[derive(Debug, Clone, Deserialize, Serialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Named {
    /// The name in the report.
    pub name: String,
    /// Output folder of the run (with `series.json`).
    pub directory: PathBuf,
}

/// The choices of [`run`].
#[derive(Debug, Clone)]
pub struct Options {
    /// Periodic directions.
    pub periodic: [bool; 3],
    /// Densities of phase 1 and 2 (kg/m³).
    pub density: [f64; 2],
    /// The direction across the mixed layer (0, 1 or 2).
    pub axis: usize,
    /// Only the times nearest to these (s; none: every common time).
    pub times: Vec<f64>,
}

fn err(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::DATA_EXPORT, msg))
}

fn over(a: f64, b: f64) -> f64 {
    if b > 0.0 { a / b } else { 0.0 }
}

/// The means over blocks of `m` × `m` × `m` cells.
fn filter(f: &Fields, m: usize) -> Fields {
    let (coarse, parent) = f.grid.coarser(m);
    let block = 1.0 / (m * m * m) as f64;
    let mean = |v: &[f64]| {
        let mut s = vec![0.0; coarse.len()];
        for (v, &p) in v.iter().zip(&parent) {
            s[p] += v;
        }
        s.iter_mut().for_each(|s| *s *= block);
        s
    };
    Fields {
        grid: coarse,
        alpha: mean(&f.alpha),
        u: std::array::from_fn(|i| mean(&f.u[i])),
    }
}

/// ½∫ρu·u.
fn kinetic(f: &Fields, rho: [f64; 2]) -> f64 {
    let v = f.grid.volume();
    let e: f64 = (0..f.grid.len())
        .map(|c| {
            let r = rho[1] + (rho[0] - rho[1]) * f.alpha[c];
            0.5 * r * f.u.iter().map(|u| u[c] * u[c]).sum::<f64>()
        })
        .sum();
    e * v
}

/// The regions of cells with `inside` that hang together over faces,
/// without the largest one.
fn drops(g: &Grid, inside: impl Fn(usize) -> bool) -> Drops {
    let n = g.len();
    let mut seen = vec![false; n];
    let mut sizes = Vec::new();
    let mut stack = Vec::new();
    for start in 0..n {
        if seen[start] || !inside(start) {
            continue;
        }
        seen[start] = true;
        stack.push(start);
        let mut size = 0usize;
        while let Some(c) = stack.pop() {
            size += 1;
            for b in g.stencil(c) {
                if !seen[b] && inside(b) {
                    seen[b] = true;
                    stack.push(b);
                }
            }
        }
        sizes.push(size);
    }
    sizes.sort_unstable_by(|a, b| b.cmp(a));
    let v = g.volume();
    let diameters: Vec<f64> = (sizes.iter().skip(1))
        .map(|&s| (6.0 * s as f64 * v / std::f64::consts::PI).cbrt())
        .collect();
    let sum = |p: i32| diameters.iter().map(|d| d.powi(p)).sum::<f64>();
    Drops {
        number: diameters.len(),
        volume: sizes.iter().skip(1).map(|&s| s as f64 * v).sum(),
        d32: over(sum(3), sum(2)),
        diameters,
    }
}

/// The plane means of α along `axis`.
fn profile(f: &Fields, axis: usize) -> Vec<f64> {
    let g = &f.grid;
    let mut s = vec![0.0; g.n[axis]];
    for (c, a) in f.alpha.iter().enumerate() {
        s[g.index(c)[axis]] += a;
    }
    let plane = (g.len() / g.n[axis]) as f64;
    s.iter_mut().for_each(|s| *s /= plane);
    s
}

/// ½(E_uu + E_vv + E_ww) for the wavenumbers 1 to n/2, mean over the
/// periodic directions with the most cells.
fn spectrum(f: &Fields) -> Result<Vec<f64>> {
    let g = &f.grid;
    let x: Vec<[f64; 3]> = (0..g.len())
        .map(|c| {
            let i = g.index(c);
            std::array::from_fn(|d| (i[d] as f64 + 0.5) * g.h[d])
        })
        .collect();
    // (directions of one length have one set of wavenumbers)
    let length = |d: usize| g.n[d] as f64 * g.h[d];
    let Some(first) = (0..3).find(|&d| g.periodic[d]) else {
        return Ok(Vec::new());
    };
    let mut sum = vec![0.0; g.n[first] / 2];
    let mut count = 0.0;
    for (d, axis) in [Axis::X, Axis::Y, Axis::Z].into_iter().enumerate() {
        if !g.periodic[d]
            || g.n[d] != g.n[first]
            || (length(d) / length(first) - 1.0).abs() > 1e-6
            || g.n[d] < 4
        {
            continue;
        }
        let mut s = Spectra::new(&x, axis)?;
        s.add(1.0, [&f.u[0], &f.u[1], &f.u[2]]);
        for (sum, e) in sum.iter_mut().zip(s.total()) {
            *sum += 0.5 * e;
        }
        count += 1.0;
    }
    if count == 0.0 {
        return Ok(Vec::new());
    }
    sum.iter_mut().for_each(|s| *s /= count);
    Ok(sum)
}

/// The measures of a field on the mesh of the coarse run.
fn measures(f: &Fields, o: &Options) -> Result<Measures> {
    let (g, a) = (&f.grid, &f.alpha);
    let v = g.volume();
    let area: f64 = (0..g.len())
        .map(|c| g.gradient(a, c).iter().map(|g| g * g).sum::<f64>().sqrt())
        .sum();
    let mixed: f64 = a.iter().map(|a| a * (1.0 - a)).sum();
    let layer: f64 = profile(f, o.axis).iter().map(|a| a * (1.0 - a)).sum();
    Ok(Measures {
        kinetic_energy: kinetic(f, o.density),
        subgrid_energy: None,
        interface_area: area * v,
        mixed_volume: 4.0 * mixed * v,
        layer_thickness: 4.0 * layer * g.h[o.axis],
        drops_1: drops(g, |c| a[c] > 0.5),
        drops_2: drops(g, |c| a[c] <= 0.5),
        spectrum: spectrum(f)?,
    })
}

/// Compares the fields `run` with the fine ones, `m` times finer.
fn compare(
    time: f64,
    fine: &Fields,
    run: &Fields,
    k: Option<&[f64]>,
    m: usize,
    o: &Options,
) -> Result<Moment> {
    let ideal = filter(fine, m);
    let mut e = measures(&ideal, o)?;
    e.subgrid_energy = Some(kinetic(fine, o.density) - e.kinetic_energy);
    let mut r = measures(run, o)?;
    r.subgrid_energy = k.map(|k| {
        let s: f64 = (k.iter().zip(&run.alpha))
            .map(|(k, a)| k * (o.density[1] + (o.density[0] - o.density[1]) * a))
            .sum();
        s * run.grid.volume()
    });
    let rms = |a: &[f64], b: &[f64]| {
        let s: f64 = a.iter().zip(b).map(|(a, b)| (a - b) * (a - b)).sum();
        (s / a.len().max(1) as f64).sqrt()
    };
    let (p, q) = (profile(&ideal, o.axis), profile(run, o.axis));
    let n = e.spectrum.len();
    let (spectrum_error, small_scales_ratio) = if n == 0 {
        (None, None)
    } else {
        let logs: f64 = (e.spectrum.iter().zip(&r.spectrum))
            .map(|(e, r)| (r.max(1e-300) / e.max(1e-300)).ln().powi(2))
            .sum();
        let upper = |s: &[f64]| s.iter().skip(n / 2).sum::<f64>();
        (
            Some((logs / n as f64).sqrt()),
            Some(over(upper(&r.spectrum), upper(&e.spectrum))),
        )
    };
    Ok(Moment {
        time,
        kinetic_energy_ratio: over(r.kinetic_energy, e.kinetic_energy),
        interface_area_ratio: over(r.interface_area, e.interface_area),
        mixed_volume_ratio: over(r.mixed_volume, e.mixed_volume),
        layer_thickness_ratio: over(r.layer_thickness, e.layer_thickness),
        profile_error: rms(&p, &q),
        field_error: rms(&ideal.alpha, &run.alpha),
        field_correlation: correlation(&ideal.alpha, &run.alpha),
        spectrum_error,
        small_scales_ratio,
        fine: e,
        run: r,
    })
}

fn correlation(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().max(1) as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut aa, mut bb, mut ab) = (0.0, 0.0, 0.0);
    for (a, b) in a.iter().zip(b) {
        aa += (a - ma) * (a - ma);
        bb += (b - mb) * (b - mb);
        ab += (a - ma) * (b - mb);
    }
    over(ab, (aa * bb).sqrt())
}

/// How many cells of `fine` lie across one of `coarse`.
fn ratio(fine: &Grid, coarse: &Grid) -> Option<usize> {
    let m = fine.n[0] / coarse.n[0].max(1);
    let fits = m >= 1
        && (0..3).all(|d| {
            coarse.n[d] * m == fine.n[d]
                && (coarse.h[d] / (m as f64 * fine.h[d]) - 1.0).abs() < 1e-6
        });
    fits.then_some(m)
}

/// Compares `runs` with the fine run in the folder `reference`.
#[cfg(feature = "hdf5")]
pub fn run(reference: &Path, runs: &[Named], o: &Options) -> Result<Report> {
    let fine_files = crate::series::fields(reference)?;
    let mut series = Vec::new();
    for r in runs {
        series.push(crate::series::fields(&r.directory)?);
    }
    // a time is common when it agrees to 10⁻⁶ of the last one
    let last = fine_files.last().map_or(0.0, |f| f.0.abs());
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-6 * last;
    let mut out: Vec<Option<Comparison>> = vec![None; runs.len()];
    let mut cells = None;
    let chosen: Vec<&(f64, PathBuf)> = if o.times.is_empty() {
        fine_files.iter().collect()
    } else {
        let mut v: Vec<&(f64, PathBuf)> = (o.times.iter())
            .filter_map(|t| {
                (fine_files.iter()).min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs()))
            })
            .collect();
        v.dedup_by(|a, b| a.0 == b.0);
        v
    };
    for (time, path) in chosen {
        let with: Vec<usize> = (0..runs.len())
            .filter(|&i| series[i].iter().any(|s| near(s.0, *time)))
            .collect();
        if with.is_empty() {
            continue;
        }
        let (fine, _) = crate::apriori::read(path, o.periodic, &[])?;
        cells = Some(fine.grid.n);
        for i in with {
            let Some((_, file)) = series[i].iter().find(|s| near(s.0, *time)) else {
                continue;
            };
            let (f, more) = crate::apriori::read(file, o.periodic, &["k_sgs"])?;
            let m = ratio(&fine.grid, &f.grid).ok_or_else(|| {
                err(format!(
                    "`{}`: {} x {} x {} cells do not make blocks of the {} x {} x {} cells of the reference",
                    runs[i].name,
                    f.grid.n[0], f.grid.n[1], f.grid.n[2],
                    fine.grid.n[0], fine.grid.n[1], fine.grid.n[2],
                ))
            })?;
            let k = more.first().and_then(|k| k.as_deref());
            let moment = compare(*time, &fine, &f, k, m, o)?;
            out[i]
                .get_or_insert_with(|| Comparison {
                    name: runs[i].name.clone(),
                    directory: runs[i].directory.clone(),
                    cells: f.grid.n,
                    mesh_ratio: m,
                    moments: Vec::new(),
                })
                .moments
                .push(moment);
        }
    }
    let mut list = Vec::new();
    for (c, r) in out.into_iter().zip(runs) {
        list.push(c.ok_or_else(|| {
            err(format!(
                "`{}` ({}) has no fields at a time of the reference {}",
                r.name,
                r.directory.display(),
                reference.display()
            ))
        })?);
    }
    Ok(Report {
        reference: reference.to_path_buf(),
        cells: cells.unwrap_or_default(),
        runs: list,
    })
}

/// Without HDF5 there is no fields file.
#[cfg(not(feature = "hdf5"))]
pub fn run(reference: &Path, _runs: &[Named], _o: &Options) -> Result<Report> {
    Err(err(format!(
        "{}: the a-posteriori test needs the `hdf5` feature",
        reference.display()
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    const W: f64 = std::f64::consts::TAU;

    fn grid(n: usize) -> Grid {
        Grid {
            n: [n; 3],
            h: [1.0 / n as f64; 3],
            periodic: [true; 3],
        }
    }

    fn at(g: &Grid, c: usize) -> [f64; 3] {
        let i = g.index(c);
        std::array::from_fn(|d| (i[d] as f64 + 0.5) * g.h[d])
    }

    fn options() -> Options {
        Options {
            periodic: [true; 3],
            density: [3.0, 1.0],
            axis: 2,
            times: Vec::new(),
        }
    }

    fn fields(n: usize) -> Fields {
        let g = grid(n);
        let x = |c| at(&g, c);
        Fields {
            grid: g,
            alpha: (0..g.len())
                .map(|c| f64::from((0.25..0.75).contains(&x(c)[2])))
                .collect(),
            u: std::array::from_fn(|i| {
                (0..g.len())
                    .map(|c| {
                        (W * x(c)[(i + 1) % 3]).sin() + 0.2 * (7.0 * W * x(c)[(i + 2) % 3]).cos()
                    })
                    .collect()
            }),
        }
    }

    /// The filtered field is the perfect run: every ratio 1, every
    /// difference 0.
    #[test]
    fn the_filtered_field_agrees_with_itself() {
        let fine = fields(32);
        let run = filter(&fine, 4);
        let m = compare(0.0, &fine, &run, None, 4, &options()).expect("a comparison");
        for r in [
            m.kinetic_energy_ratio,
            m.interface_area_ratio,
            m.mixed_volume_ratio.max(1.0),
            m.layer_thickness_ratio.max(1.0),
            m.field_correlation,
            m.small_scales_ratio.unwrap_or(0.0),
        ] {
            assert!((r - 1.0).abs() < 1e-12, "{m:?}");
        }
        assert_eq!((m.field_error, m.profile_error), (0.0, 0.0));
        assert_eq!(m.spectrum_error, Some(0.0));
        // two planes of area 1; the filter takes energy away
        assert!((m.fine.interface_area - 2.0).abs() < 1e-12, "{m:?}");
        assert!(m.fine.subgrid_energy.is_some_and(|e| e > 0.0));
    }

    /// The energy of the spectrum is that of the fluctuation, and the
    /// energies of the filtered and of the subgrid part add up.
    #[test]
    fn the_energies_add_up() {
        let mut fine = fields(16);
        fine.alpha.fill(0.0);
        let m = measures(&fine, &options()).expect("measures");
        let total: f64 = m.spectrum.iter().sum::<f64>() * W;
        // ½⟨u²⟩ = ½·3·(½ + 0.02), each wave seen by the lines along one of
        // the three directions
        assert!((total - 0.26).abs() < 1e-9, "{total}");
        assert!((m.kinetic_energy - 0.5 * 3.0 * 0.52).abs() < 1e-9, "{m:?}");
        let k = vec![0.1; 64];
        let run = filter(&fine, 4);
        let c = compare(0.0, &fine, &run, Some(&k), 4, &options()).expect("a comparison");
        assert!((c.run.subgrid_energy.unwrap_or(0.0) - 0.1).abs() < 1e-12);
        let sum = c.fine.kinetic_energy + c.fine.subgrid_energy.unwrap_or(0.0);
        assert!((sum - m.kinetic_energy).abs() < 1e-12);
    }

    /// Three blocks of cells of known size, one of them through a periodic
    /// edge: the largest is the body, the other two are the drops. Blocks
    /// that touch along an edge only do not hang together.
    #[test]
    fn drops_are_found_and_measured() {
        let g = grid(16);
        let inside = |c: usize| {
            let [i, j, k] = g.index(c);
            let body = (4..10).contains(&i) && (4..10).contains(&j) && (4..10).contains(&k);
            let edge = !(2..14).contains(&i) && !(2..14).contains(&j) && k < 4;
            let small = (10..12).contains(&i) && (10..13).contains(&j) && (4..8).contains(&k);
            body || edge || small
        };
        let d = drops(&g, inside);
        assert_eq!(d.number, 2);
        let v = g.volume();
        let size = |cells: f64| (6.0 * cells * v / std::f64::consts::PI).cbrt();
        let (a, b) = (size(64.0), size(24.0));
        assert!((d.diameters[0] / a - 1.0).abs() < 1e-12, "{d:?}");
        assert!((d.diameters[1] / b - 1.0).abs() < 1e-12, "{d:?}");
        assert!((d.volume / (88.0 * v) - 1.0).abs() < 1e-12, "{d:?}");
        let exact = (a.powi(3) + b.powi(3)) / (a * a + b * b);
        assert!((d.d32 / exact - 1.0).abs() < 1e-12, "{d:?}");
        assert_eq!(drops(&g, |_| true).number, 0);
    }

    #[test]
    fn a_mesh_that_is_no_block_of_the_fine_one_is_refused() {
        assert_eq!(ratio(&grid(48), &grid(16)), Some(3));
        assert_eq!(ratio(&grid(48), &grid(48)), Some(1));
        assert_eq!(ratio(&grid(48), &grid(20)), None);
        let mut g = grid(16);
        g.h[2] = 0.1;
        assert_eq!(ratio(&grid(48), &g), None);
    }
}
