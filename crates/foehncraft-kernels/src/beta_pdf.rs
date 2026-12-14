//! The presumed β-PDF of a mixture fraction and its quadrature (fog track
//! C7, D488: the fog nucleates, activates and grows over the fluctuations
//! of the two-stream mixing in a turbulent cell, not at its mean).
//!
//! A mixture fraction ξ ∈ [0, 1] with the Favre mean ξ̃ and variance ξ''²
//! has the segregation s = ξ''²/(ξ̃ (1 − ξ̃)) ∈ [0, 1]. The presumed PDF is
//! the β-distribution of that mean and variance,
//!
//! P(ξ) = ξ^(a−1) (1 − ξ)^(b−1) / B(a, b),  a = ξ̃ (1/s − 1),
//! b = (1 − ξ̃)(1/s − 1),
//!
//! a delta at ξ̃ for s → 0 and two deltas at 0 and 1 (weights 1 − ξ̃ and
//! ξ̃) for s → 1. Its cumulative distribution is the regularised
//! incomplete β-function I_x(a, b) ([`incomplete_beta`]: the continued
//! fraction of the function, evaluated by the modified Lentz method, with
//! ln Γ after Lanczos), and ∫₀ˣ ξ P dξ = ξ̃ I_x(a + 1, b).
//!
//! [`quadrature`] cuts the range ξ̃ ± 6σ (σ² = ξ''², clipped to [0, 1])
//! into `bins` equal bins; the first and the last bin take the tails
//! outside. Each bin gives one point: its probability (from I_x, so the
//! weights sum to 1 to round-off) at the conditional mean of ξ in the bin
//! (from I_x(a + 1, b), so Σ wᵢ ξᵢ = ξ̃ to round-off). A function f(ξ) that
//! is linear within the bins is integrated exactly; a smooth peak of f
//! (the nucleation rate along the mixing line) is integrated like by the
//! midpoint rule, which converges fast once the bins are narrower than
//! about twice the width of the peak. The quadrature loses the variance
//! within the bins, (h²/12 of a bin of width h: about 1 % of ξ''² with 32
//! bins over ± 6σ).
//!
//! The bodies use the in-house exp and ln (D93 (6)), so the points have
//! the same bits on every target.

// `!(x > 0.0)` is deliberate (a NaN takes the refusing branch).
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use foehncraft_core::Real;

/// Most points of a quadrature.
pub const MAX_POINTS: usize = 128;

/// Below this segregation the PDF is a delta at the mean.
pub const SEGREGATION_MIN: f64 = 1e-5;

/// Above this segregation the PDF is two deltas at 0 and 1.
pub const SEGREGATION_MAX: f64 = 1.0 - 1e-6;

/// ln Γ(x) for x > 0: Lanczos' series with g = 7 and nine terms (relative
/// error near 10⁻¹⁵); below ½ by ln Γ(x) = ln Γ(x + 1) − ln x.
pub fn ln_gamma(x: f64) -> f64 {
    const G: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return ln_gamma(x + 1.0) - x.ln_of();
    }
    let x = x - 1.0;
    let mut a = G[0];
    let t = x + 7.5;
    let mut i = 1;
    while i < 9 {
        a += G[i] / (x + i as f64);
        i += 1;
    }
    // ½ ln(2π)
    0.918_938_533_204_672_8 + (x + 0.5) * t.ln_of() - t + a.ln_of()
}

/// The continued fraction of I_x(a, b) (modified Lentz), for
/// x < (a + 1)/(a + b + 2), where it converges in O(√max(a, b)) terms.
fn beta_cf(a: f64, b: f64, x: f64) -> f64 {
    const TINY: f64 = 1e-300;
    let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < TINY {
        d = TINY;
    }
    d = 1.0 / d;
    let mut h = d;
    let mut m = 1;
    while m < 2000 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-15 {
            break;
        }
        m += 1;
    }
    h
}

/// The regularised incomplete β-function I_x(a, b) (a, b > 0): the
/// cumulative distribution of the β-PDF.
pub fn incomplete_beta(a: f64, b: f64, x: f64) -> f64 {
    if !(x > 0.0) {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let lbt = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln_of() + b * (1.0 - x).ln_of();
    let bt = lbt.exp_of();
    if x < (a + 1.0) / (a + b + 2.0) {
        (bt * beta_cf(a, b, x) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * beta_cf(b, a, 1.0 - x) / b).clamp(0.0, 1.0)
    }
}

/// The points of a quadrature of the β-PDF: probabilities `w` at the
/// mixture fractions `x` (the first `n`).
#[derive(Clone, Copy, Debug)]
pub struct Quadrature {
    /// Number of points.
    pub n: usize,
    /// Mixture fractions of the points.
    pub x: [f64; MAX_POINTS],
    /// Probabilities of the points (Σ = 1).
    pub w: [f64; MAX_POINTS],
}

impl Default for Quadrature {
    fn default() -> Self {
        Self {
            n: 0,
            x: [0.0; MAX_POINTS],
            w: [0.0; MAX_POINTS],
        }
    }
}

impl Quadrature {
    fn push(&mut self, x: f64, w: f64) {
        if self.n < MAX_POINTS {
            self.x[self.n] = x;
            self.w[self.n] = w;
            self.n += 1;
        }
    }
}

/// The β-PDF quadrature of the mean `mean` and segregation `seg` with
/// `bins` bins (1 to [`MAX_POINTS`]; module documentation): one point at
/// the mean for a segregation below [`SEGREGATION_MIN`] or a mean at 0 or
/// 1, two at 0 and 1 above [`SEGREGATION_MAX`]. Bins of no probability
/// give no point.
pub fn quadrature(mean: f64, seg: f64, bins: usize) -> Quadrature {
    let mut q = Quadrature::default();
    let mean = if mean.is_finite() {
        mean.clamp(0.0, 1.0)
    } else {
        0.0
    };
    let bins = bins.clamp(1, MAX_POINTS);
    if !(seg > SEGREGATION_MIN) || mean <= 1e-9 || mean >= 1.0 - 1e-9 || bins == 1 {
        q.push(mean, 1.0);
        return q;
    }
    if seg >= SEGREGATION_MAX {
        q.push(0.0, 1.0 - mean);
        q.push(1.0, mean);
        return q;
    }
    let g = 1.0 / seg - 1.0;
    let (a, b) = (mean * g, (1.0 - mean) * g);
    let sigma = (seg * mean * (1.0 - mean)).sqrt_of();
    let lo = (mean - 6.0 * sigma).max(0.0);
    let hi = (mean + 6.0 * sigma).min(1.0);
    let h = (hi - lo) / bins as f64;
    // the edges: the inner ones uniform over [lo, hi], the outer ones 0 and
    // 1 (the tails go to the first and last bin)
    let edge = |i: usize| -> f64 {
        if i == 0 {
            0.0
        } else if i == bins {
            1.0
        } else {
            lo + h * i as f64
        }
    };
    let mut c0 = 0.0; // I_x(a, b) at the lower edge
    let mut m0 = 0.0; // ∫₀ˣ ξ P dξ at the lower edge
    for i in 0..bins {
        let (xl, xh) = (edge(i), edge(i + 1));
        let (c1, m1) = if i + 1 == bins {
            (1.0, mean)
        } else {
            (
                incomplete_beta(a, b, xh),
                mean * incomplete_beta(a + 1.0, b, xh),
            )
        };
        let w = c1 - c0;
        if w > 0.0 {
            // the conditional mean of ξ in the bin, within the bin
            let x = ((m1 - m0) / w).clamp(xl, xh);
            q.push(x, w);
        }
        c0 = c1;
        m0 = m1;
    }
    q
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ln_gamma_meets_its_table() {
        // Γ(1) = Γ(2) = 1, Γ(½) = √π, Γ(5) = 24, Γ(10.5) = 1133278.3889...
        let pi: f64 = core::f64::consts::PI;
        for (x, g) in [
            (1.0, 1.0),
            (2.0, 1.0),
            (0.5, pi.sqrt()),
            (5.0, 24.0),
            (10.5, 1_133_278.388_948_441),
            (0.1, 9.513_507_698_668_732),
        ] {
            let l = ln_gamma(x);
            assert!(
                (l - g.ln()).abs() < 1e-12,
                "ln Γ({x}) = {l}, not {}",
                g.ln()
            );
        }
    }

    #[test]
    fn incomplete_beta_meets_its_closed_forms() {
        for x in [0.01, 0.2, 0.5, 0.77, 0.999] {
            // I_x(1, 1) = x; I_x(a, 1) = x^a; I_x(1, b) = 1 − (1 − x)^b
            assert!((incomplete_beta(1.0, 1.0, x) - x).abs() < 1e-13);
            assert!((incomplete_beta(3.5, 1.0, x) - x.powf(3.5)).abs() < 1e-13);
            assert!((incomplete_beta(1.0, 0.4, x) - (1.0 - (1.0 - x).powf(0.4))).abs() < 1e-13);
            // the symmetry I_x(a, b) = 1 − I_(1−x)(b, a)
            let s = incomplete_beta(2.3, 7.1, x) + incomplete_beta(7.1, 2.3, 1.0 - x);
            assert!((s - 1.0).abs() < 1e-13, "{x}: {s}");
        }
        // symmetric about ½, also for large parameters (a narrow PDF)
        for a in [0.3, 4.0, 250.0, 2.0e4] {
            assert!((incomplete_beta(a, a, 0.5) - 0.5).abs() < 1e-10, "{a}");
        }
        assert_eq!(incomplete_beta(2.0, 3.0, 0.0), 0.0);
        assert_eq!(incomplete_beta(2.0, 3.0, 1.0), 1.0);
    }

    /// The moments Σ w ξ^k of a quadrature.
    fn moments(q: &Quadrature) -> (f64, f64, f64) {
        let mut m = (0.0, 0.0, 0.0);
        for i in 0..q.n {
            m.0 += q.w[i];
            m.1 += q.w[i] * q.x[i];
            m.2 += q.w[i] * q.x[i] * q.x[i];
        }
        m
    }

    #[test]
    fn the_quadrature_keeps_mass_mean_and_nearly_the_variance() {
        for (mean, seg) in [
            (0.5, 0.3),
            (0.1, 0.05),
            (0.9, 0.6),
            (0.3, 0.001),
            (0.02, 0.2),
            (0.6, 0.95),
        ] {
            let q = quadrature(mean, seg, 32);
            let (m0, m1, m2) = moments(&q);
            let var = seg * mean * (1.0 - mean);
            assert!((m0 - 1.0).abs() < 1e-12, "{mean} {seg}: mass {m0}");
            assert!((m1 - mean).abs() < 1e-10, "{mean} {seg}: mean {m1}");
            // the variance within the bins is lost: at most a few per cent
            let v = m2 - m1 * m1;
            assert!(
                v <= var * (1.0 + 1e-9) && v > 0.95 * var,
                "{mean} {seg}: variance {v} of {var}"
            );
            for i in 0..q.n {
                assert!((0.0..=1.0).contains(&q.x[i]) && q.w[i] > 0.0);
            }
        }
    }

    #[test]
    fn the_quadrature_has_its_limits() {
        let one = quadrature(0.4, 0.0, 32);
        assert_eq!((one.n, one.x[0], one.w[0]), (1, 0.4, 1.0));
        let one = quadrature(0.0, 0.5, 32);
        assert_eq!((one.n, one.x[0], one.w[0]), (1, 0.0, 1.0));
        let two = quadrature(0.3, 1.0, 32);
        assert_eq!(two.n, 2);
        assert_eq!(
            (two.x[0], two.w[0], two.x[1], two.w[1]),
            (0.0, 0.7, 1.0, 0.3)
        );
        assert_eq!(quadrature(0.4, 0.2, 1).n, 1);
        assert!(quadrature(0.4, 0.2, 1000).n <= MAX_POINTS);
    }

    #[test]
    fn a_sharp_peak_is_integrated_like_by_a_fine_quadrature() {
        // the nucleation rate along a mixing line: a peak of width 0.02 at
        // ξ = 0.3 (ln J parabolic); 32 bins against 128 (and a direct
        // integral of the PDF on 20000 intervals)
        let f = |x: f64| (-(x - 0.3) * (x - 0.3) / (2.0 * 0.02 * 0.02)).exp();
        let int = |q: &Quadrature| (0..q.n).map(|i| q.w[i] * f(q.x[i])).sum::<f64>();
        for (mean, seg) in [(0.45, 0.25), (0.2, 0.1), (0.35, 0.02)] {
            let coarse = int(&quadrature(mean, seg, 32));
            let fine = int(&quadrature(mean, seg, 128));
            let g = 1.0 / seg - 1.0;
            let (a, b) = (mean * g, (1.0 - mean) * g);
            let n = 20_000;
            let mut direct = 0.0;
            for i in 0..n {
                let (x0, x1) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
                let p = incomplete_beta(a, b, x1) - incomplete_beta(a, b, x0);
                direct += p * f(0.5 * (x0 + x1));
            }
            assert!(
                (fine / direct - 1.0).abs() < 0.01,
                "{mean} {seg}: {fine} vs {direct}"
            );
            assert!(
                (coarse / direct - 1.0).abs() < 0.05,
                "{mean} {seg}: {coarse} vs {direct}"
            );
        }
    }
}
