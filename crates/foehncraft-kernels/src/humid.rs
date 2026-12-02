//! Humid gas: the state of water vapour in a carrier gas from the cell
//! values a solver holds (vapour mass fraction, temperature, absolute
//! pressure), for the derived fields and reports of condensing sprays, fog
//! and dryers: partial pressure, saturation ratio, relative humidity,
//! humidity ratio and dew point.
//!
//! Ideal mixture: the vapour mole fraction X_v = (Y/M_v)/(Y/M_v + (1 −
//! Y)/M_g) with M_g the molar mass of the gas without the vapour, p_v = X_v
//! p. Saturation over liquid water by the IAPWS-95 auxiliary equation
//! ([`crate::evaporation::water::saturation_pressure`]; below 273.16 K the
//! supercooled liquid). No enhancement factor (it is 1.004 at 1 atm, below
//! the accuracy asked of these outputs).
//!
//! One body per cell, no state: usable in a derived-field pass on the CPU or
//! as a kernel.

// `!(x > 0.0)` is deliberate: a NaN must take the refusing branch.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use crate::evaporation::water;

/// The humid state of one cell.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Humid {
    /// Partial pressure of the vapour (Pa).
    pub p_v: f64,
    /// Saturation pressure at the gas temperature (Pa).
    pub p_sat: f64,
    /// Saturation ratio S = p_v/p_sat (−; above 1: supersaturated, fog can
    /// form).
    pub s: f64,
    /// Relative humidity (−, the saturation ratio; 1 = 100 %; not capped).
    pub rh: f64,
    /// Humidity ratio x: kg of water vapour per kg of the gas without it.
    pub x: f64,
    /// Dew point (K): the temperature at which p_v saturates; NaN without
    /// vapour.
    pub dew_point: f64,
}

/// Vapour partial pressure (Pa) of a gas with the vapour mass fraction `y`
/// at the absolute pressure `p`; `m_v`, `m_g` the molar masses of the
/// vapour and of the gas without it (kg/mol).
#[inline]
pub fn partial_pressure(y: f64, p: f64, m_v: f64, m_g: f64) -> f64 {
    let y = y.clamp(0.0, 1.0);
    let nv = y / m_v;
    let ng = (1.0 - y) / m_g;
    if nv + ng <= 0.0 {
        return 0.0;
    }
    p * nv / (nv + ng)
}

/// Humidity ratio x = Y/(1 − Y) (kg vapour per kg of the gas without it).
#[inline]
pub fn humidity_ratio(y: f64) -> f64 {
    let y = y.clamp(0.0, 1.0 - 1e-12);
    y / (1.0 - y)
}

/// The dew point of water vapour at the partial pressure `p_v` (Pa): the
/// root of p_sat(T) = p_v by bisection between 200 K and the critical
/// point, a fixed number of halvings (to 1e-9 K; the same bits on every
/// target). NaN for p_v ≤ 0; the critical temperature above p_c.
#[inline]
pub fn water_dew_point(p_v: f64) -> f64 {
    if !(p_v > 0.0) {
        return f64::NAN;
    }
    if p_v >= water::P_CRITICAL {
        return water::T_CRITICAL;
    }
    let (mut lo, mut hi) = (150.0f64, water::T_CRITICAL);
    let mut k = 0;
    while k < 60 {
        let mid = 0.5 * (lo + hi);
        if water::saturation_pressure(mid) < p_v {
            lo = mid;
        } else {
            hi = mid;
        }
        k += 1;
    }
    0.5 * (lo + hi)
}

/// The humid state of a cell of water vapour in a gas: vapour mass
/// fraction `y`, temperature `t` (K), absolute pressure `p` (Pa), molar
/// mass of the gas without the vapour `m_g` (kg/mol; dry air 0.028 965).
#[inline]
pub fn water_in_gas(y: f64, t: f64, p: f64, m_g: f64) -> Humid {
    let p_v = partial_pressure(y, p, water::MOLAR_MASS, m_g);
    let p_sat = water::saturation_pressure(t);
    let s = if p_sat > 0.0 { p_v / p_sat } else { 0.0 };
    Humid {
        p_v,
        p_sat,
        s,
        rh: s,
        x: humidity_ratio(y),
        dew_point: water_dew_point(p_v),
    }
}

/// The thermodynamic wet-bulb (adiabatic saturation) temperature (K) of a
/// gas with the vapour mass fraction `y` at `t` (K) and `p` (Pa): the
/// temperature T* at which liquid water, evaporating into the gas until
/// it saturates, cools it with no heat from outside,
///
/// (c_p,g + x c_p,v)(T − T*) = (x_s(T*) − x) L(T*),
///
/// x the humidity ratio, x_s(T*) = (M_v/M_g) p_sat/(p − p_sat) the one of
/// saturation, L(T) = 2.4417·10⁶ + (c_p,v − c_w)(T − 298.15) with c_p,v =
/// 1864 and c_w = 4186 J/(kg K). `m_g`, `cp_g` the molar mass (kg/mol) and
/// c_p (J/(kg K)) of the gas without the vapour (dry air 0.028 965 and
/// 1006). Bisection between 150 K and `t` (to 10⁻⁹ K); `t` itself where the
/// gas is saturated or above, NaN where `p_sat(T*)` reaches `p`.
#[inline]
pub fn water_wet_bulb(y: f64, t: f64, p: f64, m_g: f64, cp_g: f64) -> f64 {
    const CPV: f64 = 1864.0;
    const CW: f64 = 4186.0;
    let x = humidity_ratio(y);
    let f = |ts: f64| {
        let ps = water::saturation_pressure(ts);
        if ps >= p {
            return f64::NAN;
        }
        let xs = water::MOLAR_MASS / m_g * ps / (p - ps);
        let l = 2.4417e6 + (CPV - CW) * (ts - 298.15);
        (cp_g + x * CPV) * (t - ts) - (xs - x) * l
    };
    let ft = f(t);
    if ft.is_nan() {
        return f64::NAN;
    }
    if ft >= 0.0 {
        return t;
    }
    // f falls with T*: positive at 150 K (x_s ≈ 0), negative at t
    let (mut lo, mut hi) = (150.0f64, t);
    let mut k = 0;
    while k < 60 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
        k += 1;
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use super::*;

    const AIR: f64 = 0.028_965;

    #[test]
    fn saturated_air_has_unit_humidity_and_its_own_dew_point() {
        for t in [280.0, 300.0, 330.0] {
            let p = 101_325.0;
            let ps = water::saturation_pressure(t);
            // the mass fraction of saturation
            let xv = ps / p;
            let y = xv * water::MOLAR_MASS / (xv * water::MOLAR_MASS + (1.0 - xv) * AIR);
            let h = water_in_gas(y, t, p, AIR);
            assert!((h.rh - 1.0).abs() < 1e-12, "{t}: {}", h.rh);
            assert!((h.dew_point - t).abs() < 1e-6, "{t}: {}", h.dew_point);
            assert!((h.x - y / (1.0 - y)).abs() < 1e-15);
        }
    }

    #[test]
    fn a_textbook_state() {
        // air at 25 °C, 1 atm, x = 10 g/kg: p_v = x p/(0.622 + x) ≈ 1.603
        // kPa, RH ≈ 50.6 %, dew point ≈ 14.0 °C (psychrometric chart)
        let x = 0.010;
        let y = x / (1.0 + x);
        let h = water_in_gas(y, 298.15, 101_325.0, AIR);
        assert!((h.p_v - 1603.0).abs() < 5.0, "{}", h.p_v);
        assert!((h.rh - 0.506).abs() < 0.003, "{}", h.rh);
        assert!((h.dew_point - 287.15).abs() < 0.2, "{}", h.dew_point);
        assert!((h.x - x).abs() < 1e-15);
    }

    #[test]
    fn wet_bulb_of_textbook_states() {
        // saturated air: the wet bulb is the dry bulb
        let p = 101_325.0;
        let ps = water::saturation_pressure(300.0);
        let xs = water::MOLAR_MASS / AIR * ps / (p - ps);
        let t = water_wet_bulb(xs / (1.0 + xs), 300.0, p, AIR, 1006.0);
        assert!((t - 300.0).abs() < 1e-6, "{t}");
        // 25 °C, x = 10 g/kg (50.6 % RH): about 17.9 °C (psychrometric
        // chart, ASHRAE)
        let t = water_wet_bulb(0.010 / 1.010, 298.15, p, AIR, 1006.0);
        assert!((t - 291.05).abs() < 0.3, "{t}");
        // dry air at 80 °C: about 26.5 °C (by hand: x_s(26.5 °C) = 0.0220,
        // 0.0220 · 2.44 MJ/kg = 1006 J/(kg K) · 53.5 K)
        let t = water_wet_bulb(0.0, 353.15, p, AIR, 1006.0);
        assert!((t - 299.65).abs() < 0.3, "{t}");
        // between the dew point and the dry bulb
        let y = 0.005 / 1.005;
        let h = water_in_gas(y, 310.0, p, AIR);
        let t = water_wet_bulb(y, 310.0, p, AIR, 1006.0);
        assert!(h.dew_point < t && t < 310.0, "{} {t}", h.dew_point);
    }

    #[test]
    fn dry_gas_has_no_dew_point() {
        let h = water_in_gas(0.0, 300.0, 101_325.0, AIR);
        assert_eq!(h.p_v, 0.0);
        assert_eq!(h.rh, 0.0);
        assert!(h.dew_point.is_nan());
    }
}
