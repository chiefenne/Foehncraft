//! Complex numbers for the complex-step derivative (L17 stage A1, step 3
//! of the verification ladder D222; Squire & Trapp 1998; Martins, Sturdza
//! & Alonso 2003).
//!
//! For an analytic f, f(x + i h) = f(x) + i h f'(x) − h² f''(x)/2 − …, so
//! Im f(x + i h)/h is f'(x) with an error of order h² and **without a
//! difference of two nearly equal numbers**: with h = 10⁻³⁰ the derivative
//! is exact to round-off. [`Complex`] implements [`Real`], so every kernel
//! body generic over `Real` runs on it.
//!
//! As for [`crate::Dual`], comparisons and the switches `max`/`min`/`abs`
//! look at the real part and carry the imaginary part of the chosen
//! operand: the code takes the branch of the real computation. This is not
//! complex analysis (|z| is not the modulus) but the continuation of the
//! branch of the real function, which is what the complex step needs.
//!
//! A complex number is not a dual number: it also carries the nonlinear
//! terms, so a complex *solve* is a check of a derivative code that does
//! not use that derivative code.

use crate::Real;
use core::fmt::{Debug, Display, Formatter};
use core::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// re + i im.
#[derive(Clone, Copy, Default)]
pub struct Complex {
    /// Real part.
    pub re: f64,
    /// Imaginary part.
    pub im: f64,
}

impl Complex {
    /// re + i im.
    #[inline(always)]
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
}

impl Debug for Complex {
    fn fmt(&self, f: &mut Formatter<'_>) -> core::fmt::Result {
        write!(f, "{:?} + {:?}i", self.re, self.im)
    }
}

impl Display for Complex {
    fn fmt(&self, f: &mut Formatter<'_>) -> core::fmt::Result {
        write!(f, "{} + {}i", self.re, self.im)
    }
}

/// Equality of the real parts (the imaginary parts do not take part, see
/// the module documentation).
impl PartialEq for Complex {
    fn eq(&self, o: &Self) -> bool {
        self.re == o.re
    }
}

/// Order of the real parts.
impl PartialOrd for Complex {
    fn partial_cmp(&self, o: &Self) -> Option<core::cmp::Ordering> {
        self.re.partial_cmp(&o.re)
    }
}

impl Add for Complex {
    type Output = Self;
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        Self::new(self.re + o.re, self.im + o.im)
    }
}

impl Sub for Complex {
    type Output = Self;
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        Self::new(self.re - o.re, self.im - o.im)
    }
}

impl Mul for Complex {
    type Output = Self;
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        Self::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }
}

impl Div for Complex {
    type Output = Self;
    /// Smith's algorithm (1962): no overflow of |o|², and with im = 0 the
    /// real part is the quotient of the real parts.
    #[inline(always)]
    fn div(self, o: Self) -> Self {
        let mag = |x: f64| if x < 0.0 { -x } else { x };
        if mag(o.re) >= mag(o.im) {
            let r = o.im / o.re;
            let d = o.re + o.im * r;
            Self::new((self.re + self.im * r) / d, (self.im - self.re * r) / d)
        } else {
            let r = o.re / o.im;
            let d = o.re * r + o.im;
            Self::new((self.re * r + self.im) / d, (self.im * r - self.re) / d)
        }
    }
}

impl Neg for Complex {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self::new(-self.re, -self.im)
    }
}

impl AddAssign for Complex {
    #[inline(always)]
    fn add_assign(&mut self, o: Self) {
        *self = *self + o;
    }
}

impl SubAssign for Complex {
    #[inline(always)]
    fn sub_assign(&mut self, o: Self) {
        *self = *self - o;
    }
}

impl MulAssign for Complex {
    #[inline(always)]
    fn mul_assign(&mut self, o: Self) {
        *self = *self * o;
    }
}

/// f(z) of an elementary function to first order in the imaginary part,
/// f(re) + i im f'(re): exact to round-off for the step h ≤ 10⁻²⁰ of a
/// complex-step derivative, where im² is below the last bit of the real
/// part.
#[inline(always)]
fn first_order(v: f64, slope: f64, z: Complex) -> Complex {
    Complex::new(v, slope * z.im)
}

impl Real for Complex {
    const ZERO: Self = Self::new(0.0, 0.0);
    const ONE: Self = Self::new(1.0, 0.0);
    const BYTES: usize = 16;
    const NAME: &'static str = "complex";

    #[inline(always)]
    fn from_f64(x: f64) -> Self {
        Self::new(x, 0.0)
    }

    /// The real part.
    #[inline(always)]
    fn to_f64(self) -> f64 {
        self.re
    }

    /// The operand with the larger real part (IEEE maxNum: a NaN is
    /// ignored); `self` at a tie.
    #[inline(always)]
    fn max_of(self, o: Self) -> Self {
        if o.re > self.re || self.re.is_nan() {
            o
        } else {
            self
        }
    }

    /// As [`Self::max_of`] for the smaller real part.
    #[inline(always)]
    fn min_of(self, o: Self) -> Self {
        if o.re < self.re || self.re.is_nan() {
            o
        } else {
            self
        }
    }

    #[inline(always)]
    fn sqrt_of(self) -> Self {
        let r = crate::math::sqrt(self.re);
        first_order(r, 0.5 / r, self)
    }

    #[inline(always)]
    fn exp_of(self) -> Self {
        let e = crate::math::exp(self.re);
        first_order(e, e, self)
    }

    #[inline(always)]
    fn ln_of(self) -> Self {
        first_order(crate::math::ln(self.re), 1.0 / self.re, self)
    }

    #[inline(always)]
    fn tanh_of(self) -> Self {
        let t = crate::math::tanh(self.re);
        first_order(t, 1.0 - t * t, self)
    }

    #[inline(always)]
    fn cos_acos3_of(self) -> Self {
        first_order(
            crate::math::cos_acos3(self.re),
            crate::math::cos_acos3_derivative(self.re),
            self,
        )
    }

    #[inline(always)]
    fn sin_of(self) -> Self {
        first_order(crate::math::sin(self.re), crate::math::cos(self.re), self)
    }

    #[inline(always)]
    fn atan_of(self) -> Self {
        first_order(
            crate::math::atan(self.re),
            1.0 / (1.0 + self.re * self.re),
            self,
        )
    }
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;

    const H: f64 = 1e-30;

    #[test]
    fn the_complex_step_is_exact() {
        // f = x³/(x² + 1) + x √x, f' = (x⁴ + 3x²)/(x² + 1)² + 3/2 √x
        let x = Complex::new(1.7, H);
        let f = x * x * x / (x * x + Complex::ONE) + x * x.sqrt_of();
        let v = 1.7f64;
        let q = v * v + 1.0;
        let exact = (v.powi(4) + 3.0 * v * v) / (q * q) + 1.5 * crate::math::sqrt(v);
        assert!((f.im / H - exact).abs() < 4e-15 * exact);
        assert!((f.re - (v.powi(3) / q + v * crate::math::sqrt(v))).abs() < 1e-14);
    }

    #[test]
    fn the_product_and_the_quotient_are_those_of_complex_numbers() {
        let (a, b) = (Complex::new(1.0, 2.0), Complex::new(3.0, -4.0));
        let p = a * b;
        assert_eq!((p.re, p.im), (11.0, 2.0));
        for (x, y) in [(a, b), (b, a)] {
            let q = x / y * y;
            assert!((q.re - x.re).abs() < 1e-15 && (q.im - x.im).abs() < 1e-15);
        }
        // a real divisor and a real dividend: the real quotient
        assert_eq!(
            (Complex::from_f64(1.0) / Complex::from_f64(3.0)).re,
            1.0 / 3.0
        );
    }

    #[test]
    fn switches_follow_the_real_part() {
        let (a, b) = (Complex::new(-1.0, 5.0), Complex::new(2.0, 7.0));
        assert_eq!(a.max_of(b).im, 7.0);
        assert_eq!(a.min_of(b).im, 5.0);
        assert_eq!((a.abs().re, a.abs().im), (1.0, -5.0));
        assert_eq!(Complex::new(f64::NAN, 1.0).max_of(b).im, 7.0);
    }
}
