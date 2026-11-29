//! The Faddeeva function `w(z) = e^{−z²} erfc(−iz)` in the upper half plane
//! and the Voigt line profile.
//!
//! Near the line centre, `|x| + y < 8`, the rational approximation of
//! Weideman (*Computation of the complex error function*, SIAM J. Numer.
//! Anal. 31 (1994) 1497–1518) with N = 32 terms; its coefficients are the
//! discrete Fourier coefficients of the paper's construction, computed once
//! at first use. Away from the centre the Laplace continued fraction of
//! `erfc` (Abramowitz & Stegun 7.1.4), `w(z) = (i/√π) / (z − ½/(z − 1/(z −
//! 3/2/(z − …))))`, cut after six levels for `|x| + y ≥ 8` and after one
//! level for `|x| + y ≥ 60`. The relative error of the real part is below
//! 1e-6 everywhere the profile is used (checked in the tests against direct
//! quadrature of the convolution and against `e^{y²} erfc(y)`).

use std::f64::consts::PI;
use std::sync::OnceLock;

/// A complex number (re, im).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct C(pub f64, pub f64);

impl C {
    #[inline(always)]
    fn add(self, o: C) -> C {
        C(self.0 + o.0, self.1 + o.1)
    }
    #[inline(always)]
    fn sub(self, o: C) -> C {
        C(self.0 - o.0, self.1 - o.1)
    }
    #[inline(always)]
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    #[inline(always)]
    fn div(self, o: C) -> C {
        let d = o.0 * o.0 + o.1 * o.1;
        C(
            (self.0 * o.0 + self.1 * o.1) / d,
            (self.1 * o.0 - self.0 * o.1) / d,
        )
    }
    #[inline(always)]
    fn scale(self, s: f64) -> C {
        C(self.0 * s, self.1 * s)
    }
}

const N: usize = 32;
const FRAC_1_SQRT_PI: f64 = 0.564_189_583_547_756_3;

/// The constant L and the coefficients a_1 … a_N of Weideman's
/// approximation `w(z) ≈ 2 p(Z) / (L − iz)² + 1/(√π (L − iz))`,
/// `Z = (L + iz)/(L − iz)`, `p(Z) = Σ a_n Z^{n−1}`.
fn weideman() -> &'static (f64, [f64; N]) {
    static W: OnceLock<(f64, [f64; N])> = OnceLock::new();
    W.get_or_init(|| {
        let m = 2 * N;
        let m2 = 2 * m;
        let l = (N as f64 / std::f64::consts::SQRT_2).sqrt();
        // f_k = exp(−t²)(L² + t²), t = L tan(θ/2), θ = kπ/M, k = −M+1 … M−1,
        // with f = 0 at k = −M; shifted so that k = 0 is the first entry
        let f = |k: i64| -> f64 {
            if k == -(m as i64) {
                return 0.0;
            }
            let theta = k as f64 * PI / m as f64;
            let t = l * (0.5 * theta).tan();
            (-t * t).exp() * (l * l + t * t)
        };
        let mut a = [0.0; N];
        for (n, an) in a.iter_mut().enumerate() {
            let n = n + 1;
            // real part of the DFT of the shifted sequence at frequency n
            let mut s = 0.0;
            for i in 0..m2 {
                let k = if i < m {
                    i as i64
                } else {
                    i as i64 - m2 as i64
                };
                s += f(k) * (2.0 * PI * (n * i) as f64 / m2 as f64).cos();
            }
            *an = s / m2 as f64;
        }
        (l, a)
    })
}

/// The Faddeeva function `w(x + iy)` for y ≥ 0.
pub fn faddeeva(x: f64, y: f64) -> C {
    let s = x.abs() + y;
    let z = C(x, y);
    let i_sqrt_pi = C(0.0, FRAC_1_SQRT_PI);
    if s >= 60.0 {
        // (i/√π) z / (z² − ½)
        return i_sqrt_pi.mul(z).div(z.mul(z).sub(C(0.5, 0.0)));
    }
    if s >= 8.0 {
        let mut d = z;
        for k in (1..=6).rev() {
            d = z.sub(C(0.5 * k as f64, 0.0).div(d));
        }
        return i_sqrt_pi.div(d);
    }
    let (l, a) = weideman();
    let iz = C(-y, x);
    let lmiz = C(*l, 0.0).sub(iz);
    let zz = C(*l, 0.0).add(iz).div(lmiz);
    let mut p = C(a[N - 1], 0.0);
    for n in (0..N - 1).rev() {
        p = p.mul(zz).add(C(a[n], 0.0));
    }
    p.scale(2.0)
        .div(lmiz.mul(lmiz))
        .add(C(FRAC_1_SQRT_PI, 0.0).div(lmiz))
}

/// The Voigt function `K(x, y) = Re w(x + iy)`.
#[inline]
pub fn voigt_k(x: f64, y: f64) -> f64 {
    faddeeva(x, y).0
}

const SQRT_LN2: f64 = 0.832_554_611_157_697_8;

/// The area-normalised Voigt profile (1/cm⁻¹) at the distance `d` (cm⁻¹)
/// from the line centre, for the Doppler half width `gd` and the Lorentz
/// half width `gl` (half widths at half maximum, cm⁻¹, gd > 0).
#[inline]
pub fn profile(d: f64, gd: f64, gl: f64) -> f64 {
    let x = SQRT_LN2 * d / gd;
    let y = SQRT_LN2 * gl / gd;
    SQRT_LN2 * FRAC_1_SQRT_PI / gd * voigt_k(x, y)
}

/// The Lorentz profile, for checks.
pub fn lorentz(d: f64, gl: f64) -> f64 {
    gl / (PI * (d * d + gl * gl))
}

/// The Doppler (Gauss) profile, for checks.
pub fn doppler(d: f64, gd: f64) -> f64 {
    SQRT_LN2 * FRAC_1_SQRT_PI / gd * (-(SQRT_LN2 * d / gd).powi(2)).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// e^{y²} erfc(y) by the series of erf for y < 2 (A&S 7.1.6) and the
    /// continued fraction for y ≥ 2, to about 1e-14.
    fn erfcx(y: f64) -> f64 {
        if y < 2.0 {
            // erf(y) = 2/√π e^{−y²} Σ 2^n y^{2n+1} / (1·3·…·(2n+1))
            let mut term = y;
            let mut sum = y;
            for n in 1..200 {
                term *= 2.0 * y * y / (2 * n + 1) as f64;
                sum += term;
                if term < 1e-17 * sum {
                    break;
                }
            }
            let erf = 2.0 * FRAC_1_SQRT_PI * (-y * y).exp() * sum;
            (y * y).exp() * (1.0 - erf)
        } else {
            let mut d = y;
            for k in (1..200).rev() {
                d = y + 0.5 * k as f64 / d;
            }
            FRAC_1_SQRT_PI / d
        }
    }

    #[test]
    fn on_the_imaginary_axis() {
        for &y in &[1e-3, 0.1, 0.5, 1.0, 2.0, 5.0, 7.9, 8.1, 20.0, 70.0] {
            let w = faddeeva(0.0, y);
            let e = erfcx(y);
            assert!((w.0 - e).abs() < 1e-7 * e, "y {y}: {} vs {e}", w.0);
            assert!(w.1.abs() < 1e-12);
        }
    }

    #[test]
    fn against_the_convolution() {
        // K(x, y) = y/π ∫ e^{−t²} / (y² + (x − t)²) dt, by the trapezoidal
        // rule on a fine grid (spectrally accurate for the Gaussian)
        let conv = |x: f64, y: f64| {
            let h = 0.002;
            let mut s = 0.0;
            let mut t: f64 = -9.0;
            while t <= 9.0 {
                s += (-t * t).exp() / (y * y + (x - t) * (x - t));
                t += h;
            }
            s * h * y / PI
        };
        let mut worst: f64 = 0.0;
        for &y in &[0.05, 0.3, 1.0, 3.0, 10.0] {
            for &x in &[
                0.0, 0.5, 1.7, 3.0, 5.5, 7.9, 8.1, 12.0, 30.0, 59.0, 61.0, 150.0,
            ] {
                let k = voigt_k(x, y);
                let r = conv(x, y);
                worst = worst.max(((k - r) / r).abs());
            }
        }
        assert!(worst < 1e-6, "largest relative error {worst}");
    }

    #[test]
    fn profile_area_and_limits() {
        let (gd, gl) = (0.01, 0.03);
        let h = 1e-4;
        let mut s = 0.0;
        let mut d = -200.0;
        while d <= 200.0 {
            s += profile(d, gd, gl) * h;
            d += h;
        }
        // the wings beyond ±200 cm⁻¹ hold 2 gl / (π 200)
        let tail = 2.0 * gl / (PI * 200.0);
        assert!((s + tail - 1.0).abs() < 1e-6, "area {s}");
        // Lorentz and Doppler limits
        let l = profile(0.2, 1e-6, 0.05);
        assert!((l / lorentz(0.2, 0.05) - 1.0).abs() < 1e-6);
        let g = profile(0.004, 0.01, 1e-9);
        assert!((g / doppler(0.004, 0.01) - 1.0).abs() < 1e-6);
    }
}
