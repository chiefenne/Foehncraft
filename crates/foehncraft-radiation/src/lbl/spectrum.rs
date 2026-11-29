//! Spectral absorption coefficients on a uniform wavenumber grid, summed
//! line by line with Voigt profiles, and the Planck function.
//!
//! κ_η = Σ_lines N_m S_l(T) f_V(η − η_l − δ p; γ_D, γ_L) with the number
//! density N_m = x_m p/(k T) of the line's molecule, the Lorentz half width
//! γ_L = (296/T)^n (γ_air (p − p_m) + γ_self p_m) (p in atm) and the
//! Doppler half width γ_D = η_l/c √(2 ln 2 k T / m). Every line is cut at
//! `wing` cm⁻¹ from its centre.
//!
//! Two grids (the multi-grid line-by-line idea of Fomin, JQSRT 53 (1995)
//! 663–669): the profile of a line is evaluated on the coarse grid
//! (spacing `coarse × step`) over the whole wing and interpolated linearly
//! to the fine grid; near the centre, within `core` = max(30 (γ_D + γ_L),
//! 10 coarse steps), the fine points get the exact profile minus that
//! interpolant, so the sum is exact there and the interpolation error
//! (about ¾ (H/Δ)² of the far wing, below 1 % at the core edge) acts only
//! in the slowly varying wings. `coarse = 1` evaluates every fine point.
//!
//! The sum at every grid point runs over the lines in order of wavenumber,
//! whatever the number of threads (blocks of the grid per thread), so a
//! spectrum is bitwise the same on any number of threads.

use super::hitran::{self, Line, PartitionSet};
use super::voigt;
use anyhow::{Result, bail};
use rayon::prelude::*;

/// Boltzmann constant (J/K).
pub const K_B: f64 = 1.380_649e-23;
/// Avogadro constant (1/mol).
pub const N_A: f64 = 6.022_140_76e23;
/// Speed of light (m/s).
pub const C_LIGHT: f64 = 299_792_458.0;
/// First radiation constant 2πhc² (W m²).
pub const C1: f64 = 3.741_771_852e-16;
/// Stefan–Boltzmann constant (W/(m² K⁴)).
pub const SIGMA: f64 = 5.670_374_419e-8;
/// One standard atmosphere (Pa).
pub const ATM: f64 = 101_325.0;

/// A uniform wavenumber grid η_i = start + i·step, i = 0 … n−1 (cm⁻¹).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grid {
    /// First wavenumber (cm⁻¹).
    pub start: f64,
    /// Spacing (cm⁻¹).
    pub step: f64,
    /// Number of points.
    pub n: usize,
}

impl Grid {
    /// The grid from `start` to at least `end` with spacing `step`.
    pub fn new(start: f64, end: f64, step: f64) -> Result<Self> {
        if !(start > 0.0 && end > start && step > 0.0) {
            bail!("grid: need 0 < start < end and step > 0");
        }
        let n = ((end - start) / step).ceil() as usize + 1;
        if n > 200_000_000 {
            bail!("grid: {n} points is more than 2·10⁸");
        }
        Ok(Self { start, step, n })
    }

    /// Wavenumber of point i.
    #[inline]
    pub fn eta(&self, i: usize) -> f64 {
        self.start + i as f64 * self.step
    }

    /// Last wavenumber.
    pub fn end(&self) -> f64 {
        self.eta(self.n - 1)
    }
}

/// A thermodynamic state of a gas mixture.
#[derive(Debug, Clone, PartialEq)]
pub struct State {
    /// Temperature (K).
    pub temperature: f64,
    /// Total pressure (Pa).
    pub pressure: f64,
    /// Mole fractions by HITRAN molecule number; the rest of the mixture is
    /// a transparent gas that broadens like air.
    pub mole_fractions: Vec<(u8, f64)>,
}

impl State {
    fn x(&self, m: u8) -> f64 {
        self.mole_fractions
            .iter()
            .find(|(k, _)| *k == m)
            .map_or(0.0, |p| p.1)
    }
}

/// The line profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Profile {
    /// Voigt: Doppler and Lorentz broadening together (the reference).
    #[default]
    Voigt,
    /// Lorentz only (the pressure-broadened limit; for the exact band
    /// checks of [`synthetic`](super::synthetic)).
    Lorentz,
}

/// Settings of the line sum.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineShape {
    /// The line profile.
    pub profile: Profile,
    /// Cut of every line from its centre (cm⁻¹).
    pub wing: f64,
    /// Coarse grid spacing in fine steps (1: every point exact).
    pub coarse: usize,
    /// Lines with S(T) below this (cm⁻¹/(molecule cm⁻²)) are left out
    /// (0: all lines).
    pub min_intensity: f64,
}

impl Default for LineShape {
    fn default() -> Self {
        Self {
            profile: Profile::Voigt,
            wing: 25.0,
            coarse: 10,
            min_intensity: 0.0,
        }
    }
}

/// A line at a state: centre, intensity times number density (1/cm² ·
/// 1/cm³ → cm⁻² per cm⁻¹ of profile), widths.
#[derive(Debug, Clone, Copy)]
struct Prepared {
    centre: f64,
    strength: f64,
    gd: f64,
    gl: f64,
    core: f64,
}

impl Prepared {
    #[inline]
    fn at(&self, eta: f64, profile: Profile) -> f64 {
        let d = eta - self.centre;
        self.strength
            * match profile {
                Profile::Voigt => voigt::profile(d, self.gd, self.gl),
                Profile::Lorentz => voigt::lorentz(d, self.gl),
            }
    }
}

/// The lines of a state, prepared; lines of molecules absent from the
/// state, or below the intensity cut, are left out.
fn prepare(
    lines: &[Line],
    state: &State,
    q: &PartitionSet,
    shape: &LineShape,
    coarse_step: f64,
) -> Result<Vec<Prepared>> {
    let t = state.temperature;
    let p_atm = state.pressure / ATM;
    // number density of the whole gas (1/cm³)
    let n_tot = state.pressure / (K_B * t) * 1e-6;
    let mut ratios: Vec<((u8, u8), f64, f64)> = Vec::new();
    let mut out = Vec::with_capacity(lines.len());
    for l in lines {
        let x = state.x(l.molecule);
        if x <= 0.0 {
            continue;
        }
        let key = (l.molecule, l.isotopologue);
        let (qr, mass) = match ratios.iter().find(|r| r.0 == key) {
            Some(r) => (r.1, r.2),
            None => {
                let Some(p) = q.get(l.molecule, l.isotopologue) else {
                    bail!(
                        "no partition sums for molecule {} ({}), isotopologue {}",
                        l.molecule,
                        hitran::molecule_name(l.molecule),
                        l.isotopologue
                    );
                };
                let Some(m) = hitran::molar_mass(l.molecule, l.isotopologue) else {
                    bail!(
                        "no molar mass for molecule {} isotopologue {}",
                        l.molecule,
                        l.isotopologue
                    );
                };
                let r = p.ratio(t)?;
                ratios.push((key, r, m));
                (r, m)
            }
        };
        let s = hitran::intensity(l, t, qr);
        if s < shape.min_intensity || s <= 0.0 {
            continue;
        }
        let p_self = x * p_atm;
        let gl = (hitran::T_REF / t).powf(l.n_air)
            * (l.gamma_air * (p_atm - p_self) + l.gamma_self * p_self);
        let centre = l.nu + l.delta_air * p_atm;
        let gd = match shape.profile {
            Profile::Voigt => {
                centre / C_LIGHT
                    * (2.0 * std::f64::consts::LN_2 * K_B * t * N_A / (mass * 1e-3)).sqrt()
            }
            Profile::Lorentz => 0.0,
        };
        out.push(Prepared {
            centre,
            strength: s * x * n_tot,
            gd,
            gl,
            core: (30.0 * (gd + gl)).max(10.0 * coarse_step),
        });
    }
    // order of the sum: by centre, ties in file order (stable)
    out.sort_by(|a, b| a.centre.total_cmp(&b.centre));
    Ok(out)
}

/// The absorption coefficient κ_η (1/m) of a state on the grid.
pub fn absorption(
    lines: &[Line],
    state: &State,
    q: &PartitionSet,
    grid: &Grid,
    shape: &LineShape,
) -> Result<Vec<f64>> {
    if shape.coarse == 0 || shape.wing <= 0.0 {
        bail!("line shape: coarse ≥ 1 and wing > 0");
    }
    let m = shape.coarse;
    let h = grid.step;
    let hc = h * m as f64;
    let lines = prepare(lines, state, q, shape, hc)?;
    let wing = shape.wing;
    // blocks of whole coarse intervals
    let per_block = 4096 * m;
    let blocks = grid.n.div_ceil(per_block);
    let mut kappa = vec![0.0; grid.n];
    kappa
        .par_chunks_mut(per_block)
        .enumerate()
        .for_each(|(b, out)| {
            let i0 = b * per_block;
            let i1 = i0 + out.len(); // exclusive
            let (e0, e1) = (grid.eta(i0), grid.eta(i1 - 1));
            // coarse nodes j·m covering [i0, i1): j0 = i0/m … j1
            let j0 = i0 / m;
            let j1 = (i1 - 1).div_ceil(m);
            let mut coarse = vec![0.0; j1 - j0 + 1];
            let lo = lines.partition_point(|l| l.centre < e0 - wing - hc);
            let hi = lines.partition_point(|l| l.centre <= e1 + wing + hc);
            for l in &lines[lo..hi] {
                let f = |eta: f64| l.at(eta, shape.profile);
                // coarse nodes within the wing
                let a = ((l.centre - wing - grid.start) / hc).floor() - 1.0;
                let z = ((l.centre + wing - grid.start) / hc).ceil() + 1.0;
                if z >= j0 as f64 && a <= j1 as f64 {
                    let a = (a.max(j0 as f64)) as usize;
                    let z = (z as usize).min(j1);
                    for j in a..=z {
                        let e = grid.eta(j * m);
                        if (e - l.centre).abs() <= wing {
                            coarse[j - j0] += f(e);
                        }
                    }
                }
                if m == 1 {
                    continue;
                }
                // fine points near the centre, and within one coarse step
                // of the cut: the exact (cut) profile minus the interpolant
                let band = l.core + hc;
                let ranges: [[f64; 2]; 3] = if band + hc >= wing - hc {
                    [[-wing - hc, wing + hc], [1.0, 0.0], [1.0, 0.0]]
                } else {
                    [
                        [-band, band],
                        [-wing - hc, -wing + hc],
                        [wing - hc, wing + hc],
                    ]
                };
                let in_wing = |eta: f64| (eta - l.centre).abs() <= wing;
                for r in ranges {
                    if r[1] < r[0] {
                        continue;
                    }
                    let fa = ((l.centre + r[0] - grid.start) / h).ceil().max(i0 as f64);
                    let fz = ((l.centre + r[1] - grid.start) / h)
                        .floor()
                        .min((i1 - 1) as f64);
                    if fz < fa {
                        continue;
                    }
                    let mut jc = usize::MAX;
                    let (mut va, mut vb) = (0.0, 0.0);
                    for i in fa as usize..=fz as usize {
                        let ja = i / m;
                        if ja != jc {
                            jc = ja;
                            let (ea, eb) = (grid.eta(ja * m), grid.eta((ja + 1) * m));
                            va = if in_wing(ea) { f(ea) } else { 0.0 };
                            vb = if in_wing(eb) { f(eb) } else { 0.0 };
                        }
                        let t = (i - ja * m) as f64 / m as f64;
                        let e = grid.eta(i);
                        let exact = if in_wing(e) { f(e) } else { 0.0 };
                        out[i - i0] += exact - ((1.0 - t) * va + t * vb);
                    }
                }
            }
            // coarse interpolant onto the fine points
            for (k, o) in out.iter_mut().enumerate() {
                let i = i0 + k;
                let ja = i / m;
                let t = (i - ja * m) as f64 / m as f64;
                let va = coarse[ja - j0];
                let vb = if t > 0.0 { coarse[ja + 1 - j0] } else { 0.0 };
                *o += (1.0 - t) * va + t * vb;
                // cm⁻¹ → m⁻¹; the two grids cancel to rounding where no line
                // reaches, which must not leave a negative value
                *o = (*o * 100.0).max(0.0);
            }
        });
    let _ = blocks;
    Ok(kappa)
}

/// Spectral blackbody emissive power E_bη = π I_bη (W/(m² cm⁻¹)) at the
/// wavenumber η (cm⁻¹) and temperature T (K).
#[inline]
pub fn planck(eta: f64, temp: f64) -> f64 {
    let x = hitran::C2 * eta / temp;
    if x > 700.0 {
        return 0.0;
    }
    C1 * 1e8 * eta * eta * eta / x.exp_m1()
}

/// Integral over the grid by the trapezoidal rule.
pub fn integrate(grid: &Grid, f: impl Fn(usize) -> f64) -> f64 {
    let mut s = 0.0;
    for i in 0..grid.n {
        let w = if i == 0 || i == grid.n - 1 { 0.5 } else { 1.0 };
        s += w * f(i);
    }
    s * grid.step
}

/// Planck-mean absorption coefficient (1/m) over the grid at temperature T:
/// ∫ κ_η E_bη dη / σT⁴ (the part of the spectrum outside the grid counts
/// as transparent).
pub fn planck_mean(kappa: &[f64], grid: &Grid, temp: f64) -> f64 {
    integrate(grid, |i| kappa[i] * planck(grid.eta(i), temp)) / (SIGMA * temp.powi(4))
}

#[cfg(test)]
mod tests {
    use super::super::hitran::Partition;
    use super::*;

    #[test]
    fn planck_integrates_to_sigma_t4() {
        let g = Grid::new(1.0, 40_000.0, 0.5).unwrap();
        for &t in &[300.0, 1000.0, 2000.0] {
            let s = integrate(&g, |i| planck(g.eta(i), t));
            assert!(
                (s / (SIGMA * t * t * t * t) - 1.0).abs() < 1e-6,
                "T {t}: {s}"
            );
        }
    }

    fn one_line(nu: f64) -> Line {
        Line {
            molecule: 2,
            isotopologue: 1,
            nu,
            s: 1e-19,
            gamma_air: 0.07,
            gamma_self: 0.09,
            e_lower: 0.0,
            n_air: 0.75,
            delta_air: 0.0,
        }
    }

    fn set() -> PartitionSet {
        let mut q = PartitionSet::default();
        q.by_iso.insert((2, 1), Partition::Power(1.0));
        q.by_iso.insert((1, 1), Partition::Power(1.5));
        q
    }

    #[test]
    fn two_grids_match_the_direct_sum() {
        let lines: Vec<Line> = (0..40)
            .map(|k| one_line(1000.0 + 0.37 * k as f64))
            .collect();
        let st = State {
            temperature: 1200.0,
            pressure: ATM,
            mole_fractions: vec![(2, 0.1)],
        };
        let g = Grid::new(990.0, 1030.0, 0.002).unwrap();
        let exact = absorption(
            &lines,
            &st,
            &set(),
            &g,
            &LineShape {
                coarse: 1,
                ..Default::default()
            },
        )
        .unwrap();
        let fast = absorption(
            &lines,
            &st,
            &set(),
            &g,
            &LineShape {
                coarse: 10,
                ..Default::default()
            },
        )
        .unwrap();
        let mut worst: f64 = 0.0;
        let mut at = 0;
        for i in 0..g.n {
            let r = (fast[i] - exact[i]).abs() / exact[i].max(1e-300);
            if r > worst {
                worst = r;
                at = i;
            }
        }
        assert!(
            worst < 1e-3,
            "largest relative difference {worst} at {} cm⁻¹ ({} against {})",
            g.eta(at),
            fast[at],
            exact[at]
        );
        // the band integral to 1e-5
        let a = integrate(&g, |i| exact[i]);
        let b = integrate(&g, |i| fast[i]);
        assert!((a / b - 1.0).abs() < 1e-5);
    }

    #[test]
    fn line_area_is_its_intensity() {
        let lines = vec![one_line(1500.0)];
        let st = State {
            temperature: 296.0,
            pressure: ATM,
            mole_fractions: vec![(2, 1.0)],
        };
        let g = Grid::new(1400.0, 1600.0, 0.001).unwrap();
        let shape = LineShape {
            wing: 99.0,
            ..Default::default()
        };
        let k = absorption(&lines, &st, &set(), &g, &shape).unwrap();
        let area = integrate(&g, |i| k[i]) / 100.0; // cm⁻²
        let n = ATM / (K_B * 296.0) * 1e-6;
        // the part of the Lorentz profile beyond 99 cm⁻¹ is missing
        let gl = 0.09;
        let cut = 1.0 - 2.0 / std::f64::consts::PI * (gl / 99.0f64).atan();
        assert!((area / (1e-19 * n * cut) - 1.0).abs() < 1e-5, "{area}");
    }

    #[test]
    fn bitwise_on_any_thread_count() {
        let lines: Vec<Line> = (0..300)
            .map(|k| one_line(1000.0 + 0.137 * k as f64))
            .collect();
        let st = State {
            temperature: 900.0,
            pressure: 2.0 * ATM,
            mole_fractions: vec![(2, 0.2)],
        };
        let g = Grid::new(980.0, 1060.0, 0.001).unwrap();
        let run = |t: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(t)
                .build()
                .unwrap()
                .install(|| absorption(&lines, &st, &set(), &g, &LineShape::default()).unwrap())
        };
        let a = run(1);
        let b = run(4);
        assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()));
    }
}
