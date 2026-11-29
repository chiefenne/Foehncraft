//! Spectral Monte Carlo in a rectangular box of homogeneous cells: the
//! line-by-line reference in three dimensions.
//!
//! The box [0, Lx] × [0, Ly] × [0, Lz] is cut into nx × ny × nz equal
//! cells; every cell has a temperature and a spectrum. Each wall is grey
//! and diffuse (emissivity ε, temperature) or a mirror (specular, no
//! emission), so a box with four mirror sides is the infinite slab. A
//! bundle carries one wavenumber, sampled from the spectral emission of its
//! emitter (Wang & Modest 2007), and walks the cells with the voxel
//! traversal of Amanatides & Woo (*A fast voxel traversal algorithm for ray
//! tracing*, Eurographics 1987), the graphics method for uniform grids,
//! depositing `1 − e^{−κℓ}` of its weight in every cell it crosses
//! (track-length estimator). Batches give the standard errors; the random
//! numbers are keyed by the bundle (D121), so the result is bitwise the
//! same on any number of threads.

use super::slab::{
    McSettings, P_DIR, P_DIR2, P_EMITTER, P_ETA, P_POS, P_POS2, P_POS3, P_ROULETTE, P_WALL, cdf,
    pick, rand,
};
use super::spectrum::{Grid, planck};
use anyhow::{Result, bail};
use foehncraft_kernels::radiation::{cosine_about, isotropic};
use rayon::prelude::*;

/// Cell steps after which a bundle is ended (booked in `roulette`).
const MAX_STEPS: u64 = 50_000_000;

/// A wall of the box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BoxWall {
    /// Grey diffuse wall.
    Grey {
        /// Temperature (K).
        temperature: f64,
        /// Emissivity in [0, 1].
        emissivity: f64,
    },
    /// Specular mirror (a symmetry plane).
    Mirror,
}

/// A box of cells.
#[derive(Debug, Clone, PartialEq)]
pub struct BoxDomain {
    /// Side lengths (m).
    pub size: [f64; 3],
    /// Cells per direction.
    pub cells: [usize; 3],
    /// Temperature of every cell (K), x fastest.
    pub temperature: Vec<f64>,
    /// Spectrum index of every cell, x fastest.
    pub spectrum: Vec<usize>,
    /// Walls x−, x+, y−, y+, z−, z+.
    pub walls: [BoxWall; 6],
}

/// Result of a box solution.
#[derive(Debug, Clone, PartialEq)]
pub struct BoxResult {
    /// Net radiative source of every cell, absorbed minus emitted (W/m³).
    pub source: Vec<f64>,
    /// Standard error of the sources (W/m³).
    pub source_error: Vec<f64>,
    /// Net flux into every wall patch (one per cell face on the wall),
    /// absorbed minus emitted (W/m²), wall by wall in the order of
    /// `walls`, each with the faster of its two in-plane axes first.
    pub wall_net: [Vec<f64>; 6],
    /// Standard errors of the patch fluxes (W/m²).
    pub wall_net_error: [Vec<f64>; 6],
    /// Net power into every wall (W) and its standard error.
    pub wall_power: [[f64; 2]; 6],
    /// Total emitted power (W).
    pub emitted: f64,
    /// Power lost to the roulette, signed (W): emitted = absorbed by cells
    /// + absorbed by walls + roulette, to rounding.
    pub roulette: f64,
}

/// In-plane axes of a wall: (a, b) with a the faster index.
pub fn wall_axes(w: usize) -> (usize, usize) {
    match w / 2 {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    }
}

impl BoxDomain {
    /// Number of cells.
    pub fn n(&self) -> usize {
        self.cells[0] * self.cells[1] * self.cells[2]
    }

    fn check(&self, spectra: &[Vec<f64>], grid: &Grid) -> Result<()> {
        let n = self.n();
        if n == 0 || self.size.iter().any(|&s| s.is_nan() || s <= 0.0) {
            bail!("box: positive size and at least one cell per direction");
        }
        if self.temperature.len() != n || self.spectrum.len() != n {
            bail!("box: one temperature and one spectrum per cell");
        }
        if self.spectrum.iter().any(|&s| s >= spectra.len()) {
            bail!("box: a cell names a spectrum that does not exist");
        }
        if spectra.iter().any(|s| s.len() != grid.n) {
            bail!("box: every spectrum needs one value per grid point");
        }
        for w in &self.walls {
            if let BoxWall::Grey {
                temperature,
                emissivity,
            } = *w
                && (!(0.0..=1.0).contains(&emissivity) || temperature < 0.0)
            {
                bail!("box: wall emissivity in [0, 1], temperature ≥ 0");
            }
        }
        // mirrors opposite each other along one axis with nothing absorbing
        // would trap a bundle forever: the roulette ends it
        Ok(())
    }

    fn patches(&self, w: usize) -> usize {
        let (a, b) = wall_axes(w);
        self.cells[a] * self.cells[b]
    }
}

/// Spectral Monte Carlo solution of the box.
pub fn monte_carlo(
    dom: &BoxDomain,
    spectra: &[Vec<f64>],
    grid: &Grid,
    mc: &McSettings,
) -> Result<BoxResult> {
    dom.check(spectra, grid)?;
    if mc.batches < 2 || mc.bundles < u64::from(mc.batches) {
        bail!("Monte Carlo: at least 2 batches and one bundle per batch");
    }
    let n = dom.n();
    let h = [
        dom.size[0] / dom.cells[0] as f64,
        dom.size[1] / dom.cells[1] as f64,
        dom.size[2] / dom.cells[2] as f64,
    ];
    let vol = h[0] * h[1] * h[2];
    // spectral emission of each distinct (spectrum, temperature) and wall
    let mut kinds: Vec<(usize, u64)> = Vec::new();
    let mut cell_kind = Vec::with_capacity(n);
    for c in 0..n {
        let key = (dom.spectrum[c], dom.temperature[c].to_bits());
        let k = match kinds.iter().position(|k| *k == key) {
            Some(k) => k,
            None => {
                kinds.push(key);
                kinds.len() - 1
            }
        };
        cell_kind.push(k);
    }
    let gas: Vec<(Vec<f64>, f64)> = kinds
        .par_iter()
        .map(|&(s, t)| {
            let t = f64::from_bits(t);
            let k = &spectra[s];
            cdf(grid, |i| k[i] * planck(grid.eta(i), t))
        })
        .collect();
    let walls: Vec<Option<(Vec<f64>, f64)>> = dom
        .walls
        .iter()
        .map(|w| match *w {
            BoxWall::Grey {
                temperature,
                emissivity,
            } if emissivity > 0.0 && temperature > 0.0 => {
                let (c, p) = cdf(grid, |i| planck(grid.eta(i), temperature));
                Some((c, emissivity * p))
            }
            _ => None,
        })
        .collect();
    // emitter powers: cells, then the patches of the walls in order
    let mut power = Vec::with_capacity(n);
    for c in 0..n {
        power.push(4.0 * vol * gas[cell_kind[c]].1);
    }
    let mut wall_first = [0usize; 7];
    for w in 0..6 {
        wall_first[w] = power.len();
        let (a, b) = wall_axes(w);
        let area = h[a] * h[b];
        let p = walls[w].as_ref().map_or(0.0, |x| x.1 * area);
        for _ in 0..dom.patches(w) {
            power.push(p);
        }
    }
    wall_first[6] = power.len();
    let total: f64 = power.iter().sum();
    if total.is_nan() || total <= 0.0 {
        bail!("box: nothing emits");
    }
    let mut ecum = Vec::with_capacity(power.len());
    let mut s = 0.0;
    for p in &power {
        s += p;
        ecum.push(s / total);
    }
    let w0 = total / mc.bundles as f64;
    let nb = u64::from(mc.batches);
    let tallies = power.len();
    let idx = |i: [usize; 3]| i[0] + dom.cells[0] * (i[1] + dom.cells[1] * i[2]);
    let batches: Vec<(Vec<f64>, f64)> = (0..nb)
        .into_par_iter()
        .map(|b| {
            let mut t = vec![0.0; tallies];
            let mut lost = 0.0;
            let (lo, hi) = (b * mc.bundles / nb, (b + 1) * mc.bundles / nb);
            for id in lo..hi {
                let r = |ev: u64, p: u64| rand(mc.seed, id, ev, p);
                let e = pick(&ecum, r(0, P_EMITTER));
                let (mut pos, mut dir, ig);
                let mut cell: [usize; 3];
                if e < n {
                    cell = [
                        e % dom.cells[0],
                        (e / dom.cells[0]) % dom.cells[1],
                        e / (dom.cells[0] * dom.cells[1]),
                    ];
                    let u = [r(0, P_POS), r(0, P_POS2), r(0, P_POS3)];
                    pos = [
                        (cell[0] as f64 + u[0]) * h[0],
                        (cell[1] as f64 + u[1]) * h[1],
                        (cell[2] as f64 + u[2]) * h[2],
                    ];
                    dir = isotropic([r(0, P_DIR), r(0, P_DIR2)]);
                    ig = pick(&gas[cell_kind[e]].0, r(0, P_ETA));
                } else {
                    let w = (0..6).find(|&w| e < wall_first[w + 1]).unwrap_or(5);
                    let p = e - wall_first[w];
                    let (a, bb) = wall_axes(w);
                    let (pa, pb) = (p % dom.cells[a], p / dom.cells[a]);
                    let axis = w / 2;
                    let hi_side = w % 2 == 1;
                    pos = [0.0; 3];
                    pos[a] = (pa as f64 + r(0, P_POS)) * h[a];
                    pos[bb] = (pb as f64 + r(0, P_POS2)) * h[bb];
                    pos[axis] = if hi_side { dom.size[axis] } else { 0.0 };
                    cell = [0; 3];
                    cell[a] = pa;
                    cell[bb] = pb;
                    cell[axis] = if hi_side { dom.cells[axis] - 1 } else { 0 };
                    let mut nrm = [0.0; 3];
                    nrm[axis] = if hi_side { -1.0 } else { 1.0 };
                    dir = cosine_about(nrm, [r(0, P_DIR), r(0, P_DIR2)]);
                    ig = walls[w].as_ref().map_or(0, |x| pick(&x.0, r(0, P_ETA)));
                }
                let mut w = w0;
                let mut ev = 1u64;
                let mut steps = 0u64;
                'walk: loop {
                    // Amanatides–Woo traversal from pos in cell
                    let mut step = [0i64; 3];
                    let mut tmax = [f64::INFINITY; 3];
                    let mut tdel = [f64::INFINITY; 3];
                    for k in 0..3 {
                        if dir[k] > 0.0 {
                            step[k] = 1;
                            tmax[k] = (((cell[k] + 1) as f64) * h[k] - pos[k]) / dir[k];
                            tdel[k] = h[k] / dir[k];
                        } else if dir[k] < 0.0 {
                            step[k] = -1;
                            tmax[k] = ((cell[k] as f64) * h[k] - pos[k]) / dir[k];
                            tdel[k] = -h[k] / dir[k];
                        }
                        tmax[k] = tmax[k].max(0.0);
                    }
                    let mut tcur = 0.0;
                    loop {
                        let k = if tmax[0] <= tmax[1] && tmax[0] <= tmax[2] {
                            0
                        } else if tmax[1] <= tmax[2] {
                            1
                        } else {
                            2
                        };
                        steps += 1;
                        if steps > MAX_STEPS {
                            // a bundle trapped between mirrors in a
                            // transparent gas: its weight is booked as lost
                            lost += w;
                            break 'walk;
                        }
                        let seg = tmax[k] - tcur;
                        let c = idx(cell);
                        let kap = spectra[dom.spectrum[c]][ig];
                        let a = w * crate::lbl::absorbed(kap * seg);
                        t[c] += a;
                        w -= a;
                        tcur = tmax[k];
                        let next = cell[k] as i64 + step[k];
                        if next < 0 || next >= dom.cells[k] as i64 {
                            // a wall
                            let wi = 2 * k + usize::from(step[k] > 0);
                            for q in 0..3 {
                                pos[q] = if q == k {
                                    if step[k] > 0 { dom.size[k] } else { 0.0 }
                                } else {
                                    (pos[q] + dir[q] * tcur).clamp(0.0, dom.size[q])
                                };
                            }
                            match dom.walls[wi] {
                                BoxWall::Mirror => {
                                    dir[k] = -dir[k];
                                }
                                BoxWall::Grey { emissivity, .. } => {
                                    let (a2, b2) = wall_axes(wi);
                                    let pi = cell[a2] + dom.cells[a2] * cell[b2];
                                    t[wall_first[wi] + pi] += emissivity * w;
                                    w *= 1.0 - emissivity;
                                    let mut nrm = [0.0; 3];
                                    nrm[k] = if step[k] > 0 { -1.0 } else { 1.0 };
                                    dir = cosine_about(nrm, [r(ev, P_WALL), r(ev, P_DIR2)]);
                                }
                            }
                            if w < 1e-4 * w0 {
                                if w <= 0.0 || r(ev, P_ROULETTE) >= 0.5 {
                                    lost += w;
                                    break 'walk;
                                }
                                lost -= w;
                                w *= 2.0;
                            }
                            ev += 1;
                            continue 'walk;
                        }
                        cell[k] = next as usize;
                        tmax[k] += tdel[k];
                        if w < 1e-4 * w0 {
                            if w <= 0.0 || r(ev, P_ROULETTE) >= 0.5 {
                                lost += w;
                                break 'walk;
                            }
                            lost -= w;
                            w *= 2.0;
                            ev += 1;
                        }
                    }
                }
            }
            (t, lost)
        })
        .collect();
    let nbf = nb as f64;
    let mut mean = vec![0.0; tallies];
    let mut sq = vec![0.0; tallies];
    let mut wall_tot = [[0.0f64; 2]; 6];
    let mut roulette = 0.0;
    for (t, lost) in &batches {
        roulette += lost;
        for k in 0..tallies {
            let v = t[k] * nbf;
            mean[k] += v / nbf;
            sq[k] += v * v / nbf;
        }
        for w in 0..6 {
            let mut v: f64 = t[wall_first[w]..wall_first[w + 1]].iter().sum();
            let e: f64 = power[wall_first[w]..wall_first[w + 1]].iter().sum();
            v = v * nbf - e;
            wall_tot[w][0] += v / nbf;
            wall_tot[w][1] += v * v / nbf;
        }
    }
    let se = |m: f64, s: f64| ((s - m * m).max(0.0) / (nbf - 1.0)).sqrt();
    let source = (0..n).map(|c| (mean[c] - power[c]) / vol).collect();
    let source_error = (0..n).map(|c| se(mean[c], sq[c]) / vol).collect();
    let mut wall_net: [Vec<f64>; 6] = Default::default();
    let mut wall_net_error: [Vec<f64>; 6] = Default::default();
    let mut wall_power = [[0.0; 2]; 6];
    for w in 0..6 {
        let (a, b) = wall_axes(w);
        let area = h[a] * h[b];
        for k in wall_first[w]..wall_first[w + 1] {
            wall_net[w].push((mean[k] - power[k]) / area);
            wall_net_error[w].push(se(mean[k], sq[k]) / area);
        }
        wall_power[w] = [wall_tot[w][0], se(wall_tot[w][0], wall_tot[w][1])];
    }
    Ok(BoxResult {
        source,
        source_error,
        wall_net,
        wall_net_error,
        wall_power,
        emitted: total,
        roulette,
    })
}
