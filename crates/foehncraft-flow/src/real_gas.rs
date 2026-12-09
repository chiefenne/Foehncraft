//! The real gas of the all-speed form (step 33, stage AS4b, D417): the
//! thermodynamics of a gas with a cubic equation of state
//! ([`foehncraft_kernels::cubic`]) that the flow needs beside the density:
//! the enthalpy and the entropy with their departures from the ideal gas,
//! and the static states along an isentrope from a total state, for the
//! inlets with total conditions.
//!
//! **Enthalpy and entropy.** The material's `specific_heat` is the
//! ideal-gas part c_p^ig(T); the gas adds the departure functions of the
//! equation of state:
//!
//! ```text
//! h(p, T) = h_s(T) + (h − h^ig)(p, T)
//! s(p, T) = ∫ c_p^ig/T dT − (R/M) ln(p/p_op) + (s − s^ig)(p, T)
//! ```
//!
//! with h_s and the integral from [`crate::energy::H_REF_T`], as for the
//! ideal gas (so the departures vanish with the pressure and an ideal gas
//! has the same values).
//!
//! **Isentrope.** A total state (p₀, T₀) has the enthalpy h₀ and the
//! entropy s₀. The static state of pressure p on its isentrope has the
//! temperature T(p) of s(p, T) = s₀ (Newton's method, (∂s/∂T)_p = c_p/T),
//! the speed u = √(2 (h₀ − h)), the Mach number u/c and the mass flux
//! density ρ u. Along the isentrope the Mach number rises as the pressure
//! falls, and the mass flux has its largest value at Mach 1 (for a gas
//! with a positive fundamental derivative, as every gas state of a cubic
//! equation away from the critical point). The inlet solves on the
//! logarithm of the pressure by bisection, so it needs no derivative of
//! the departures.

use crate::energy::{Enthalpy, H_REF_T};
use crate::materials::Curve;
use foehncraft_kernels::cubic::{Gas, State};

/// A gas with a cubic equation of state, its ideal-gas heat capacity and
/// sensible enthalpy, and the operating pressure of the entropy.
#[derive(Clone, Copy)]
pub(crate) struct RealGas<'a> {
    pub gas: Gas,
    pub cp: &'a Curve,
    pub h: &'a Enthalpy,
    pub p_op: f64,
}

/// A static state of the gas.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Point {
    /// The absolute pressure (Pa).
    pub p: f64,
    /// The temperature (K).
    pub t: f64,
    /// The density (kg/m³).
    pub rho: f64,
    /// The speed (m/s) on the isentrope of a total state.
    pub speed: f64,
    /// The speed of sound (m/s).
    pub sound: f64,
}

impl Point {
    /// The Mach number.
    pub fn mach(&self) -> f64 {
        self.speed / self.sound
    }

    /// The mass flux density ρ u (kg/(m² s)).
    pub fn flux(&self) -> f64 {
        self.rho * self.speed
    }
}

/// The relative tolerance of the temperature of the isentrope.
const T_TOLERANCE: f64 = 1e-13;

/// The bisection steps on ln p: 2⁻⁵⁶ of the bracket, below the round-off of
/// the pressure.
const BISECTION: usize = 56;

impl RealGas<'_> {
    /// R/M (J/(kg K)).
    pub fn r(&self) -> f64 {
        self.gas.r()
    }

    /// The state of the equation at (p, T).
    pub fn state(&self, p: f64, t: f64) -> Option<State> {
        self.gas.gas_state(p, t)
    }

    /// c_p of the state `s`.
    pub fn cp(&self, s: &State) -> f64 {
        s.cp(self.cp.at(s.t))
    }

    /// γ = c_p/c_v of the state `s`.
    pub fn gamma(&self, s: &State) -> f64 {
        s.gamma(self.cp.at(s.t), self.r())
    }

    /// The speed of sound of the state `s` (m/s).
    pub fn sound(&self, s: &State) -> f64 {
        s.sound_speed(self.cp.at(s.t), self.r())
    }

    /// The enthalpy h_s(T) + (h − h^ig) of the state `s` (J/kg).
    pub fn enthalpy(&self, s: &State) -> f64 {
        self.h.at(s.t) + s.h_dep
    }

    /// ∫ c_p^ig/T dT from [`H_REF_T`] to `t`: exact for a constant c_p,
    /// Simpson's rule on eight intervals otherwise (as the entropy field of
    /// the ideal gas).
    pub fn entropy_t(&self, t: f64) -> f64 {
        entropy_t(self.cp, t)
    }

    /// The entropy of the state `s` at the pressure `p` (J/(kg K)).
    pub fn entropy(&self, p: f64, s: &State) -> f64 {
        self.entropy_t(s.t) - self.r() * (p / self.p_op).ln() + s.s_dep
    }

    /// The temperature on the isentrope of entropy `s0` at the pressure
    /// `p`, by Newton's method from `guess` (`None` where the equation has
    /// no state on the way, or no convergence).
    pub fn isentrope_t(&self, p: f64, s0: f64, guess: f64) -> Option<State> {
        let mut t = guess;
        for _ in 0..50 {
            let s = self.state(p, t)?;
            let f = self.entropy(p, &s) - s0;
            let slope = self.cp(&s) / t;
            if !(slope > 0.0 && slope.is_finite()) {
                return None;
            }
            let step = f / slope;
            // (at most a fifth of the temperature in one step)
            let step = step.clamp(-0.2 * t, 0.2 * t);
            t -= step;
            if step.abs() <= T_TOLERANCE * t {
                return self.state(p, t);
            }
        }
        None
    }
}

/// ∫ c_p/T dT from [`H_REF_T`] to `t` of the curve `cp`: exact for a
/// constant c_p, Simpson's rule on eight intervals otherwise.
pub(crate) fn entropy_t(cp: &Curve, t: f64) -> f64 {
    let t_ref = H_REF_T;
    if cp.is_constant() {
        return cp.at(t) * (t / t_ref).ln();
    }
    let n = 8;
    let step = (t - t_ref) / n as f64;
    let f = |x: f64| cp.at(x) / x;
    let mut sum = f(t_ref) + f(t);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(t_ref + i as f64 * step);
    }
    sum * step / 3.0
}

/// A total state (p₀, T₀) of the gas and its isentrope.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Total {
    pub p0: f64,
    pub t0: f64,
    /// h(p₀, T₀) (J/kg).
    pub h0: f64,
    /// s(p₀, T₀) (J/(kg K)).
    pub s0: f64,
    /// γ of the total state (the first guess of the isentrope).
    gamma0: f64,
}

impl Total {
    /// The total state (p₀, T₀) of `gas` (`None` where the equation has no
    /// state).
    pub fn of(gas: &RealGas, p0: f64, t0: f64) -> Option<Self> {
        let s = gas.state(p0, t0)?;
        Some(Self {
            p0,
            t0,
            h0: gas.enthalpy(&s),
            s0: gas.entropy(p0, &s),
            gamma0: gas.gamma(&s),
        })
    }

    /// The static state of pressure `p` on the isentrope (`None` where the
    /// equation has no state, or above the total enthalpy).
    pub fn at(&self, gas: &RealGas, p: f64) -> Option<Point> {
        // the first guess: the isentrope of an ideal gas with γ₀
        let g = if self.gamma0 > 1.0 && self.gamma0.is_finite() {
            self.gamma0
        } else {
            1.4
        };
        let guess = self.t0 * (p / self.p0).powf((g - 1.0) / g);
        let s = gas.isentrope_t(p, self.s0, guess)?;
        let dh = self.h0 - gas.enthalpy(&s);
        Some(Point {
            p,
            t: s.t,
            rho: s.rho,
            speed: (2.0 * dh.max(0.0)).sqrt(),
            sound: gas.sound(&s),
        })
    }

    /// The point of Mach number `mach` (0 ≤ M ≤ 1) on the isentrope, by
    /// bisection on ln p between the total pressure and `low`, a point at
    /// or beyond Mach 1.
    fn at_mach(&self, gas: &RealGas, mach: f64, low: Point) -> Option<Point> {
        if mach <= 0.0 {
            return self.at(gas, self.p0);
        }
        let (mut a, mut b) = (low.p.ln(), self.p0.ln());
        let mut best = low;
        for _ in 0..BISECTION {
            let x = 0.5 * (a + b);
            let pt = self.at(gas, x.exp())?;
            if pt.mach() > mach {
                a = x;
            } else {
                b = x;
            }
            best = pt;
        }
        Some(best)
    }

    /// The sonic point (Mach 1) of the isentrope.
    pub fn sonic(&self, gas: &RealGas) -> Option<Point> {
        // a pressure beyond Mach 1: an ideal gas has p*/p₀ ≈ 0.53, a real
        // gas near it; halve until the Mach number is above 1
        let mut low = self.at(gas, 0.25 * self.p0)?;
        let mut k = 0;
        while low.mach() < 1.0 {
            k += 1;
            if k > 20 {
                return None;
            }
            low = self.at(gas, 0.5 * low.p)?;
        }
        self.at_mach(gas, 1.0, low)
    }

    /// The static state of the inflow that carries the mass flux density
    /// `g` (kg/(m² s)) at a Mach number of at most 1: the subsonic branch,
    /// between the total pressure and the sonic point; a larger `g` gives
    /// the sonic point and `true` (a choked inflow).
    pub fn inflow(&self, gas: &RealGas, g: f64, sonic: &Point) -> Option<(Point, bool)> {
        if g.is_nan() || g <= 0.0 {
            return Some((self.at(gas, self.p0)?, false));
        }
        if g >= sonic.flux() {
            return Some((*sonic, true));
        }
        let (mut a, mut b) = (sonic.p.ln(), self.p0.ln());
        let mut best = *sonic;
        for _ in 0..BISECTION {
            let x = 0.5 * (a + b);
            let pt = self.at(gas, x.exp())?;
            if pt.flux() > g {
                a = x;
            } else {
                b = x;
            }
            best = pt;
        }
        Some((best, false))
    }

    /// The static state at the Mach number `mach` ≤ 1 (an under-relaxed
    /// inflow of a steady run).
    pub fn subsonic(&self, gas: &RealGas, mach: f64, sonic: &Point) -> Option<Point> {
        if mach >= 1.0 {
            return Some(*sonic);
        }
        self.at_mach(gas, mach, *sonic)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use foehncraft_kernels::cubic::Equation;

    fn nitrogen() -> Gas {
        Gas {
            equation: Equation::PengRobinson,
            tc: 126.2,
            pc: 3.398e6,
            omega: 0.037,
            molar_mass: 0.028_013_4,
        }
    }

    #[test]
    fn a_dilute_gas_has_the_isentrope_of_the_ideal_gas() {
        // at 1 kPa the departures are 10⁻⁴ of the ideal values: the sonic
        // point and an inflow follow the ideal relations to about that
        let cp = Curve::constant(1040.0);
        let h = Enthalpy::constant(1040.0);
        let gas = RealGas {
            gas: nitrogen(),
            cp: &cp,
            h: &h,
            p_op: 1e3,
        };
        let r = gas.r();
        let gamma = 1040.0 / (1040.0 - r);
        let total = Total::of(&gas, 1e3, 300.0).unwrap();
        let sonic = total.sonic(&gas).unwrap();
        let ratio = (2.0 / (gamma + 1.0)).powf(gamma / (gamma - 1.0));
        assert!((sonic.p / 1e3 - ratio).abs() < 1e-4, "{}", sonic.p / 1e3);
        assert!((sonic.mach() - 1.0).abs() < 1e-12);
        assert!((sonic.t / 300.0 - 2.0 / (gamma + 1.0)).abs() < 1e-4);
        // an inflow at half the choked flux against the ideal Mach number
        let g = 0.5 * sonic.flux();
        let (pt, choked) = total.inflow(&gas, g, &sonic).unwrap();
        assert!(!choked);
        let (m_ideal, _) = crate::compressible::inflow_mach(g, 1e3, 300.0, gamma, r);
        assert!(
            (pt.mach() - m_ideal).abs() < 1e-3,
            "{} {}",
            pt.mach(),
            m_ideal
        );
        assert!((pt.flux() / g - 1.0).abs() < 1e-12);
        let back = total.subsonic(&gas, pt.mach(), &sonic).unwrap();
        assert!((back.p / pt.p - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_isentrope_keeps_entropy_and_total_enthalpy() {
        // nitrogen at 20 MPa and 300 K: Z ≈ 1.03
        let cp = Curve::constant(1040.0);
        let h = Enthalpy::constant(1040.0);
        let gas = RealGas {
            gas: nitrogen(),
            cp: &cp,
            h: &h,
            p_op: 1e5,
        };
        let total = Total::of(&gas, 2e7, 300.0).unwrap();
        let sonic = total.sonic(&gas).unwrap();
        assert!((sonic.mach() - 1.0).abs() < 1e-12);
        for p in [1.9e7, 1.5e7, 1.2e7] {
            let pt = total.at(&gas, p).unwrap();
            let s = gas.state(p, pt.t).unwrap();
            assert!((gas.entropy(p, &s) - total.s0).abs() < 1e-9 * gas.r());
            let h0 = gas.enthalpy(&s) + 0.5 * pt.speed * pt.speed;
            assert!((h0 - total.h0).abs() < 1e-9 * 1040.0 * 300.0);
        }
        // the mass flux is largest at the sonic point
        for f in [0.98, 1.02] {
            let pt = total.at(&gas, sonic.p * f).unwrap();
            assert!(pt.flux() < sonic.flux());
        }
    }
}
