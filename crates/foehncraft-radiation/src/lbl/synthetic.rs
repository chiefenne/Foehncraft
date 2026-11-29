//! Open synthetic line lists in the HITRAN format, and the exact band
//! results they are checked against.
//!
//! The synthetic lists stand in for the databases where those are not at
//! hand (the tests, the continuous-integration runs, the examples of the
//! repository): they have the format, the numbers of lines and the
//! temperature dependence of real bands, but they are not the spectrum of
//! any molecule. A real result needs HITEMP or HITRAN (see the module
//! [`hitran`](super::hitran)).
//!
//! - the regular (Elsasser) band: equal Lorentz lines at equal spacing d;
//!   its absorption coefficient is the closed sum κ = (S N/d) sinh β /
//!   (cosh β − cos(2π(η − η₀)/d)), β = 2πγ/d (Elsasser 1938; Goody & Yung,
//!   *Atmospheric Radiation*, 2nd ed., 1989, section 4.4);
//! - the equivalent width of one Lorentz line through a path of optical
//!   mass u = S N X/(2πγ): W = 2πγ u e^{−u} (I₀(u) + I₁(u)) (Ladenburg &
//!   Reiche 1913; Goody & Yung, section 4.3);
//! - the statistical band of random lines: centres of a Poisson process,
//!   intensities of the exponential-tailed inverse distribution of Malkmus
//!   (J. Opt. Soc. Am. 57 (1967) 323–329) under a Gaussian band envelope,
//!   lower-state energies uniform, so the band widens with temperature.

use super::hitran::{C2, Line, T_REF};
use foehncraft_core::rng::{stream, uniform_keyed};
use std::f64::consts::PI;

/// A regular band of `count` equal lines centred at `centre` with the
/// spacing `d` (cm⁻¹).
pub fn regular_band(
    molecule: u8,
    centre: f64,
    d: f64,
    count: usize,
    s: f64,
    gamma: f64,
    e_lower: f64,
) -> Vec<Line> {
    let half = (count as f64 - 1.0) / 2.0;
    (0..count)
        .map(|k| Line {
            molecule,
            isotopologue: 1,
            nu: centre + (k as f64 - half) * d,
            s,
            gamma_air: gamma,
            gamma_self: gamma,
            e_lower,
            n_air: 0.0,
            delta_air: 0.0,
        })
        .collect()
}

/// The closed sum of the regular band (any units of κ: `sn` is the line
/// intensity times the number density in the units wanted, per cm⁻¹).
pub fn elsasser_kappa(eta: f64, eta0: f64, sn: f64, d: f64, gamma: f64) -> f64 {
    let beta = 2.0 * PI * gamma / d;
    sn / d * beta.sinh() / (beta.cosh() - (2.0 * PI * (eta - eta0) / d).cos())
}

/// The scaled modified Bessel functions e^{−u} I₀(u) and e^{−u} I₁(u)
/// (power series for u ≤ 20, the asymptotic series beyond; relative error
/// below 1e-12).
pub fn bessel_i01_scaled(u: f64) -> (f64, f64) {
    if u <= 20.0 {
        let q = 0.25 * u * u;
        let (mut t0, mut t1) = (1.0, 0.5 * u);
        let (mut s0, mut s1) = (t0, t1);
        for k in 1..200 {
            let k = k as f64;
            t0 *= q / (k * k);
            t1 *= q / (k * (k + 1.0));
            s0 += t0;
            s1 += t1;
            if t0 < 1e-17 * s0 && t1 < 1e-17 * s1 {
                break;
            }
        }
        let e = (-u).exp();
        (s0 * e, s1 * e)
    } else {
        let asym = |nu: f64| {
            let mu = 4.0 * nu * nu;
            let mut term = 1.0;
            let mut sum = 1.0;
            for k in 1..30 {
                let k = k as f64;
                term *= -(mu - (2.0 * k - 1.0).powi(2)) / (k * 8.0 * u);
                sum += term;
                if term.abs() < 1e-17 {
                    break;
                }
            }
            sum / (2.0 * PI * u).sqrt()
        };
        (asym(0.0), asym(1.0))
    }
}

/// Equivalent width (cm⁻¹) of one Lorentz line of half width γ for the
/// optical mass u = S N X / (2πγ).
pub fn ladenburg_reiche(gamma: f64, u: f64) -> f64 {
    let (i0, i1) = bessel_i01_scaled(u);
    2.0 * PI * gamma * u * (i0 + i1)
}

/// Settings of a synthetic statistical band.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RandomBand {
    /// HITRAN molecule number the lines are filed under (for the widths and
    /// the molar mass; the spectrum is not that of the molecule).
    pub molecule: u8,
    /// Band centre (cm⁻¹).
    pub centre: f64,
    /// Standard deviation of the Gaussian envelope (cm⁻¹).
    pub width: f64,
    /// Mean line spacing at the centre (cm⁻¹).
    pub spacing: f64,
    /// Largest line intensity at the centre at the temperature `t_char`.
    pub s_max: f64,
    /// Temperature at which the intensities are drawn (K); the file holds
    /// them scaled to 296 K with the Boltzmann factor of each line's lower
    /// state and the rigid-rotor partition sum, so lines of high energy are
    /// weak in the cold and strong in the hot gas, as in a real band.
    pub t_char: f64,
    /// Ratio of the smallest to the largest intensity of the Malkmus
    /// distribution (e.g. 1e-6).
    pub s_ratio: f64,
    /// Largest lower-state energy (cm⁻¹).
    pub e_max: f64,
    /// Air and self half widths at 296 K (cm⁻¹/atm).
    pub gamma: [f64; 2],
    /// Temperature exponent of the widths.
    pub n_air: f64,
    /// Seed.
    pub seed: u64,
}

/// The lines of a synthetic statistical band within ±4 envelope widths,
/// sorted by wavenumber. Bitwise the same for the same settings.
pub fn random_band(b: &RandomBand) -> Vec<Line> {
    let r =
        |i: u64, p: u64| uniform_keyed([stream::SPECTRAL_REFERENCE, b.seed ^ 0x5359_4e54, i, p]);
    let lo = b.centre - 4.0 * b.width;
    let hi = b.centre + 4.0 * b.width;
    let mut out = Vec::new();
    let mut eta = lo;
    let mut i = 0u64;
    let ln_ratio = b.s_ratio.ln();
    loop {
        // Poisson process of constant rate 1/spacing
        eta += -b.spacing * (1.0 - r(i, 0)).ln();
        if eta > hi {
            break;
        }
        let env = (-0.5 * ((eta - b.centre) / b.width).powi(2)).exp();
        // Malkmus: density ∝ (1/S)(e^{−S/S_max} − e^{−S/S_min}); sampled
        // as S = S_max exp(u ln ratio) (the 1/S core), accepted with the
        // exponential cut
        let s = loop {
            let u = r(i, 1 + 2 * (out.len() as u64 % 16));
            let s = b.s_max * (u * ln_ratio).exp();
            let a = r(i, 2 + 2 * (out.len() as u64 % 16));
            if a < (-s / b.s_max).exp() {
                break s;
            }
            i += 1 << 32;
        };
        let e_lower = b.e_max * r(i, 40);
        let q_exp = if b.molecule == 1 { 1.5 } else { 1.0 };
        let to_296 =
            (b.t_char / T_REF).powf(q_exp) * (-C2 * e_lower * (1.0 / T_REF - 1.0 / b.t_char)).exp();
        out.push(Line {
            molecule: b.molecule,
            isotopologue: 1,
            nu: eta,
            s: s * env * to_296,
            gamma_air: b.gamma[0],
            gamma_self: b.gamma[1],
            e_lower,
            n_air: b.n_air,
            delta_air: 0.0,
        });
        i += 1;
    }
    out
}

/// Two synthetic bands filed as molecule `molecule`: one strong band and
/// one weaker, wider band, for the examples and the gallery. Not the
/// spectrum of any molecule.
pub fn example_bands(molecule: u8, centres: [f64; 2], seed: u64) -> Vec<Line> {
    let mut v = Vec::new();
    for (k, &c) in centres.iter().enumerate() {
        v.extend(random_band(&RandomBand {
            molecule,
            centre: c,
            width: if k == 0 { 60.0 } else { 120.0 },
            spacing: if k == 0 { 0.25 } else { 0.4 },
            s_max: if k == 0 { 4e-19 } else { 8e-20 },
            t_char: 1500.0,
            s_ratio: 1e-6,
            e_max: 6000.0,
            gamma: [0.07, 0.3],
            n_air: 0.6,
            seed: seed + k as u64,
        }));
    }
    v.sort_by(|a, b| a.nu.total_cmp(&b.nu));
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bessel_values() {
        // I0(1) = 1.2660658777520082, I1(1) = 0.5651591039924851 (A&S table 9.8)
        let (a, b) = bessel_i01_scaled(1.0);
        let e1 = 1f64.exp();
        assert!((a * e1 - 1.266_065_877_752_008_2).abs() < 1e-14);
        assert!((b * e1 - 0.565_159_103_992_485_1).abs() < 1e-14);
        // both forms agree at the switch
        let (c, d) = bessel_i01_scaled(20.0);
        let (e, f) = bessel_i01_scaled(20.000_000_001);
        assert!((c / e - 1.0).abs() < 1e-8 && (d / f - 1.0).abs() < 1e-8);
    }

    #[test]
    fn ladenburg_reiche_limits() {
        // weak line: W = S N X = 2πγu; strong line: W = 2 √(S N X γ)
        let g = 0.1;
        assert!((ladenburg_reiche(g, 1e-6) / (2.0 * PI * g * 1e-6) - 1.0).abs() < 1e-5);
        let u = 1e4;
        let strong = 2.0 * (2.0 * PI * g * u * g).sqrt();
        assert!((ladenburg_reiche(g, u) / strong - 1.0).abs() < 1e-4);
    }

    #[test]
    fn random_band_is_reproducible_and_sorted() {
        let a = example_bands(1, [1600.0, 3700.0], 7);
        let b = example_bands(1, [1600.0, 3700.0], 7);
        assert_eq!(a, b);
        assert!(a.windows(2).all(|w| w[0].nu <= w[1].nu));
        assert!(a.len() > 2000, "{} lines", a.len());
    }
}
