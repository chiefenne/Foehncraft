//! Properties of the spray liquids (D320): pure single-component liquids on
//! their saturation line, as plain functions of the temperature (no
//! allocation, `f64` in and out) for the parcel kernels on CPU and GPU.
//!
//! The coefficients are our own fits (written by
//! `tools/data/liquid_properties.py`) to the saturation tables of the NIST
//! Chemistry WebBook (NIST Standard Reference Database 69, "Thermophysical
//! Properties of Fluid Systems", E. W. Lemmon, M. O. McLinden and D. G.
//! Friend); the tables themselves are not in the repository. With
//! t = 1 − T/T_c and T_r = T/T_c:
//!
//! - vapour pressure (Wagner form): ln(p/p_c) = (a t + b t^1.5 + c t^2.5 + d t^5)/T_r;
//! - density: ρ = ρ_c (1 + Σ a_k t^e_k), e = 0.35, 2/3, 1, 4/3, 5/3, 16/3;
//! - specific heat: c_l = a + b/t + c t + d t²;
//! - latent heat (Watson form): L = t^0.38 (a + b t + c t² + d t³);
//! - surface tension: σ = t^e (a + b t + c t² + d t³), e = 1.26 (1.06 for
//!   parahydrogen, 1.2 for methanol and ammonia);
//! - viscosity: ln μ = Σ a_k T_r^e_k, e = 0, −1, −2, −3, −4, 1.
//!
//! The largest relative error of each fit is written with each liquid.
//! Below `t_min` the functions are evaluated at `t_min`; the specific heat
//! and the viscosity are fitted up to 0.95 T_c, density, latent heat and
//! surface tension up to 0.98 T_c, the vapour pressure to T_c, and every
//! function is evaluated at 0.999 T_c at most. The `supercooled_*`
//! functions continue the vapour pressure and the surface tension below
//! `t_min` for the droplets of a fog (fog track C11).
//!
//! These are properties of the pure liquid at its own vapour pressure:
//! with Raoult's law (an ideal gas over the droplet) they hold at low
//! pressure. At engine pressures the dissolved gas and the real-gas phase
//! equilibrium matter (the high-pressure layer of the ECN Spray A work,
//! D310 to D319), which replaces the surface vapour fraction, not these
//! pure-liquid functions.

use foehncraft_core::Real;

/// The data of one liquid: critical constants and fit coefficients.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LiquidData {
    /// Name of the liquid (`[spray.liquid] library`).
    pub name: &'static str,
    /// Molar mass (kg/mol).
    pub molar_mass: f64,
    /// Critical temperature (K), of the NIST table.
    pub tc: f64,
    /// Critical pressure (Pa), of the NIST table.
    pub pc: f64,
    /// Critical density (kg/m³), of the NIST table.
    pub rho_c: f64,
    /// Critical molar volume (m³/mol), M/ρ_c.
    pub vc: f64,
    /// Critical compressibility p_c V_c/(R T_c).
    pub zc: f64,
    /// Acentric factor −log₁₀(p_sat(0.7 T_c)/p_c) − 1 of the vapour-pressure fit.
    pub omega: f64,
    /// Normal boiling point (K) of the vapour-pressure fit.
    pub tb: f64,
    /// Lowest temperature of the fits (K, the triple point of the table).
    pub t_min: f64,
    /// Vapour pressure a, b, c, d.
    pub psat: [f64; 4],
    /// Density a₁ … a₆.
    pub density: [f64; 6],
    /// Specific heat a, b, c, d (J/(kg K)).
    pub cp: [f64; 4],
    /// Latent heat a, b, c, d (J/kg).
    pub latent: [f64; 4],
    /// Surface tension a, b, c, d (N/m).
    pub sigma: [f64; 4],
    /// The exponent e of the surface tension (1.26; 1.06 for parahydrogen,
    /// 1.2 for methanol and ammonia).
    pub sigma_exp: f64,
    /// Viscosity a₁ … a₆ (ln of Pa s).
    pub viscosity: [f64; 6],
}

const DENSITY_EXP: [f64; 6] = [0.35, 2.0 / 3.0, 1.0, 4.0 / 3.0, 5.0 / 3.0, 16.0 / 3.0];
const VISCOSITY_EXP: [f64; 6] = [0.0, -1.0, -2.0, -3.0, -4.0, 1.0];

#[inline(always)]
fn powf(x: f64, e: f64) -> f64 {
    (e * x.ln_of()).exp_of()
}

impl LiquidData {
    /// t = 1 − T/T_c and T_r at `t`, the temperature kept inside the fits.
    #[inline(always)]
    fn reduced(&self, t: f64) -> (f64, f64) {
        let t = t.max_of(self.t_min).min_of(0.999 * self.tc);
        let tr = t / self.tc;
        (1.0 - tr, tr)
    }

    /// Saturation (vapour) pressure (Pa) at `t` (K); p_c at and above T_c.
    #[inline]
    pub fn saturation_pressure(&self, t: f64) -> f64 {
        if t >= self.tc {
            return self.pc;
        }
        let (th, tr) = self.reduced(t);
        let a = &self.psat;
        let s = th.sqrt_of();
        let th2 = th * th;
        let sum = a[0] * th + a[1] * th * s + a[2] * th2 * s + a[3] * th2 * th2 * th;
        self.pc * (sum / tr).exp_of()
    }

    /// Density of the saturated liquid (kg/m³) at `t` (K).
    #[inline]
    pub fn density(&self, t: f64) -> f64 {
        let (th, _) = self.reduced(t);
        let mut s = 1.0;
        for (a, e) in self.density.iter().zip(DENSITY_EXP) {
            s += a * powf(th, e);
        }
        self.rho_c * s
    }

    /// Specific heat of the saturated liquid (J/(kg K)) at `t` (K).
    #[inline]
    pub fn specific_heat(&self, t: f64) -> f64 {
        let (th, _) = self.reduced(t);
        let th = th.max_of(0.05);
        let a = &self.cp;
        a[0] + a[1] / th + a[2] * th + a[3] * th * th
    }

    /// Latent heat of vaporisation (J/kg) at `t` (K); 0 at and above T_c.
    #[inline]
    pub fn latent_heat(&self, t: f64) -> f64 {
        if t >= self.tc {
            return 0.0;
        }
        let (th, _) = self.reduced(t);
        let a = &self.latent;
        powf(th, 0.38) * (a[0] + th * (a[1] + th * (a[2] + th * a[3])))
    }

    /// Surface tension (N/m) at `t` (K); 0 at and above T_c.
    #[inline]
    pub fn surface_tension(&self, t: f64) -> f64 {
        if t >= self.tc {
            return 0.0;
        }
        let (th, _) = self.reduced(t);
        let a = &self.sigma;
        powf(th, self.sigma_exp) * (a[0] + th * (a[1] + th * (a[2] + th * a[3])))
    }

    /// Dynamic viscosity of the saturated liquid (Pa s) at `t` (K).
    #[inline]
    pub fn viscosity(&self, t: f64) -> f64 {
        let (_, tr) = self.reduced(t);
        let tr = tr.min_of(0.95);
        let mut s = 0.0;
        for (a, e) in self.viscosity.iter().zip(VISCOSITY_EXP) {
            s += a * powf(tr, e);
        }
        s.exp_of()
    }

    /// dp_sat/dT (Pa/K) of the vapour-pressure fit at `t` (K), below T_c.
    #[inline]
    pub fn saturation_slope(&self, t: f64) -> f64 {
        let (th, tr) = self.reduced(t);
        let a = &self.psat;
        let s = th.sqrt_of();
        let th2 = th * th;
        let sum = a[0] * th + a[1] * th * s + a[2] * th2 * s + a[3] * th2 * th2 * th;
        // d(sum)/dθ, dθ/dT = −1/T_c
        let dsum = a[0] + 1.5 * a[1] * s + 2.5 * a[2] * th * s + 5.0 * a[3] * th2 * th2;
        let p = self.pc * (sum / tr).exp_of();
        // ln(p/p_c) = sum/T_r: d/dT = (−dsum/T_c T_r − sum/T_c)/T_r²
        p * (-dsum * tr - sum) / (self.tc * tr * tr)
    }

    /// Density of the saturated vapour (kg/m³) at `t` (K), of the
    /// Clausius–Clapeyron equation with the fits of the vapour pressure,
    /// the liquid density and the latent heat:
    /// 1/ρ'' = 1/ρ' + L/(T dp_sat/dT) (CV2b; within 0.8 % of the NIST
    /// tables of water, nitrogen and parahydrogen up to 0.95 T_c).
    #[inline]
    pub fn vapour_density(&self, t: f64) -> f64 {
        let t = t.max_of(self.t_min).min_of(0.95 * self.tc);
        let v = 1.0 / self.density(t) + self.latent_heat(t) / (t * self.saturation_slope(t));
        1.0 / v
    }

    /// Saturation temperature (K) at the pressure `p` (Pa): the inverse of
    /// [`Self::saturation_pressure`] by Newton's method in ln p, kept within
    /// the fits (t_min to 0.999 T_c).
    #[inline]
    pub fn saturation_temperature(&self, p: f64) -> f64 {
        let lo = self.t_min;
        let hi = 0.999 * self.tc;
        let lp = p.max_of(1e-300).ln_of();
        let mut t = self.tb.max_of(lo).min_of(hi);
        for _ in 0..30 {
            let ps = self.saturation_pressure(t);
            // d ln p/dT
            let g = self.saturation_slope(t) / ps;
            let dt = (lp - ps.ln_of()) / g;
            t = (t + dt).max_of(lo).min_of(hi);
            if dt.abs() < 1e-10 * t {
                break;
            }
        }
        t
    }

    /// The lowest temperature of the supercooled liquid functions (K):
    /// half of [`Self::t_min`].
    #[inline(always)]
    pub fn t_supercooled(&self) -> f64 {
        0.5 * self.t_min
    }

    /// θ = 1 − T/T_c and T_r of the supercooled liquid at `t`.
    #[inline(always)]
    fn reduced_supercooled(&self, t: f64) -> (f64, f64) {
        let t = t.max_of(self.t_supercooled()).min_of(0.999 * self.tc);
        let tr = t / self.tc;
        (1.0 - tr, tr)
    }

    /// ln(p_sat/p_c) and its slope d/dT (1/K) of the supercooled liquid.
    #[inline]
    fn ln_pressure_supercooled(&self, t: f64) -> (f64, f64) {
        let (th, tr) = self.reduced_supercooled(t);
        let a = &self.psat;
        let s = th.sqrt_of();
        let th2 = th * th;
        let sum = a[0] * th + a[1] * th * s + a[2] * th2 * s + a[3] * th2 * th2 * th;
        let dsum = a[0] + 1.5 * a[1] * s + 2.5 * a[2] * th * s + 5.0 * a[3] * th2 * th2;
        (sum / tr, (-dsum * tr - sum) / (self.tc * tr * tr))
    }

    /// Vapour pressure (Pa) of the liquid at `t` (K), below the triple
    /// point that of the supercooled liquid: the Wagner form of the fit
    /// continued to [`Self::t_supercooled`] (the droplets of a fog stay
    /// liquid far below the triple point; fog track C11). For n-heptane
    /// it stays within 10 % of the vapour pressure that Ogunronbi et al.
    /// (2018) use at 145 to 168 K. [`Self::saturation_pressure`] holds the
    /// value of `t_min` there.
    #[inline]
    pub fn supercooled_pressure(&self, t: f64) -> f64 {
        if t >= self.tc {
            return self.pc;
        }
        self.pc * self.ln_pressure_supercooled(t).0.exp_of()
    }

    /// The temperature (K) at which [`Self::supercooled_pressure`] is `p`
    /// (Newton's method in ln p over 1/T); T_c at and above p_c, 0 at
    /// p ≤ 0.
    #[inline]
    pub fn supercooled_saturation_temperature(&self, p: f64) -> f64 {
        if p.is_nan() || p <= 0.0 {
            return 0.0;
        }
        if p >= self.pc {
            return self.tc;
        }
        let lo = self.t_supercooled();
        let hi = 0.999 * self.tc;
        let lp = (p / self.pc).ln_of();
        let mut t = self.tb;
        let mut i = 0;
        while i < 40 {
            let (l, g) = self.ln_pressure_supercooled(t);
            // ln p is nearly linear in x = 1/T: dx = (lp − l)/(dl/dx)
            let x = 1.0 / t - (lp - l) / (g * t * t);
            let new = if x > 0.0 { 1.0 / x } else { hi };
            let new = new.max_of(lo).min_of(hi);
            let step = (new - t).abs();
            t = new;
            if step < 1e-11 * t {
                break;
            }
            i += 1;
        }
        t
    }

    /// Surface tension (N/m) at `t` (K) with the fit continued below the
    /// triple point to [`Self::t_supercooled`]; 0 at and above T_c.
    #[inline]
    pub fn supercooled_surface_tension(&self, t: f64) -> f64 {
        if t >= self.tc {
            return 0.0;
        }
        let (th, _) = self.reduced_supercooled(t);
        let a = &self.sigma;
        powf(th, self.sigma_exp) * (a[0] + th * (a[1] + th * (a[2] + th * a[3])))
    }
}

/// The liquids of the library, by the name of `[spray.liquid] library`.
pub fn by_name(name: &str) -> Option<&'static LiquidData> {
    ALL.iter().copied().find(|l| l.name == name)
}

/// The liquid of index `i` in [`ALL`] (water for an index outside it): the
/// form the kernels take, whose constants carry the index.
#[inline(always)]
pub fn by_index(i: u32) -> &'static LiquidData {
    match i {
        1 => &N_HEPTANE,
        2 => &N_DODECANE,
        3 => &ISO_OCTANE,
        4 => &NITROGEN,
        5 => &PARAHYDROGEN,
        6 => &METHANOL,
        7 => &AMMONIA,
        _ => &WATER,
    }
}

/// The index of the liquid `name` in [`ALL`].
pub fn index_of(name: &str) -> Option<u32> {
    ALL.iter().position(|l| l.name == name).map(|i| i as u32)
}

/// Every liquid of the library.
pub const ALL: [&LiquidData; 8] = [
    &WATER,
    &N_HEPTANE,
    &N_DODECANE,
    &ISO_OCTANE,
    &NITROGEN,
    &PARAHYDROGEN,
    &METHANOL,
    &AMMONIA,
];

// Written by tools/data/liquid_properties.py from the NIST WebBook
// saturation tables (SRD 69) and, for iso-octane, isooctane_table.py;
// do not edit by hand.
/// water: largest relative errors of the fits against the NIST table:
/// vapour pressure 6.9e-04 to 0.9 Tc, 6.9e-04 to 647 K.
/// density 9.4e-04 to 0.9 Tc, 9.4e-04 to 634 K.
/// specific heat (Tr < 0.95) 1.7e-03 to 0.9 Tc, 1.7e-03 to 615 K.
/// latent heat 9.6e-03 to 0.9 Tc, 9.6e-03 to 634 K.
/// surface tension 2.0e-03 to 0.9 Tc, 2.0e-03 to 634 K.
/// viscosity (Tr < 0.95) 3.4e-03 to 0.9 Tc, 9.9e-03 to 614 K, from the table with 1 K steps.
#[allow(clippy::excessive_precision)]
pub const WATER: LiquidData = LiquidData {
    name: "water",
    molar_mass: 0.01801528,
    tc: 647.096,
    pc: 22064000.0,
    rho_c: 322.000000,
    vc: 5.594807e-05,
    zc: 0.229439,
    omega: 0.344305,
    tb: 373.1228,
    t_min: 273.179,
    psat: [
        -7.8563650847e+00,
        1.8606030329e+00,
        -2.2386050055e+00,
        -2.1524913600e+00,
    ],
    density: [
        2.2128392741e+00,
        9.5908058297e-01,
        -1.0301346641e+00,
        1.9980404191e+00,
        -1.5983718763e+00,
        -2.0730607339e+00,
    ],
    cp: [
        3.8612249115e+03,
        2.3210357941e+02,
        -1.5419314736e+03,
        2.5603785651e+03,
    ],
    latent: [
        3.0641516310e+06,
        1.9278376845e+06,
        -7.1821202092e+06,
        6.8931853632e+06,
    ],
    sigma: [
        2.3958691563e-01,
        -1.6954867782e-01,
        5.8638378155e-02,
        -5.4583644193e-02,
    ],
    sigma_exp: 1.26,
    viscosity: [
        7.4005020839e+01,
        -1.0046249083e+02,
        6.0439701509e+01,
        -1.7756350638e+01,
        2.1079587984e+00,
        -2.8066954116e+01,
    ],
};
/// n-heptane: largest relative errors of the fits against the NIST table:
/// vapour pressure 2.6e-03 to 0.9 Tc, 2.6e-03 to 540 K.
/// density 2.0e-04 to 0.9 Tc, 2.0e-04 to 529 K.
/// specific heat (Tr < 0.95) 1.5e-02 to 0.9 Tc, 1.5e-02 to 513 K.
/// latent heat 9.1e-03 to 0.9 Tc, 9.1e-03 to 529 K.
/// surface tension 9.5e-03 to 0.9 Tc, 9.5e-03 to 529 K.
/// viscosity (Tr < 0.95) 6.9e-03 to 0.9 Tc, 2.1e-02 to 513 K, from the table with 1 K steps.
#[allow(clippy::excessive_precision)]
pub const N_HEPTANE: LiquidData = LiquidData {
    name: "n-heptane",
    molar_mass: 0.100202,
    tc: 540.2,
    pc: 2735760.0,
    rho_c: 233.471000,
    vc: 4.291839e-04,
    zc: 0.261416,
    omega: 0.349216,
    tb: 371.5638,
    t_min: 182.55,
    psat: [
        -7.7839490985e+00,
        1.8822945254e+00,
        -2.8459050921e+00,
        -3.4972770672e+00,
    ],
    density: [
        2.1167244226e+00,
        -2.4056596457e-02,
        1.6222523127e+00,
        -2.3295453632e+00,
        1.5103409153e+00,
        1.7522719171e-01,
    ],
    cp: [
        3.1550972887e+03,
        4.0842088455e+01,
        -2.7249691818e+03,
        1.2553109560e+03,
    ],
    latent: [
        4.6943733505e+05,
        2.5522413925e+05,
        -8.6203069664e+05,
        8.9925318973e+05,
    ],
    sigma: [
        5.5046170197e-02,
        1.3375121376e-02,
        -6.2222953589e-02,
        5.8826107660e-02,
    ],
    sigma_exp: 1.26,
    viscosity: [
        2.9742631759e+01,
        -3.8703088101e+01,
        2.0367163607e+01,
        -5.1936118194e+00,
        5.3632133023e-01,
        -1.6707766008e+01,
    ],
};
/// n-dodecane: largest relative errors of the fits against the NIST table:
/// vapour pressure 2.7e-03 to 0.9 Tc, 2.7e-03 to 658 K.
/// density 3.5e-04 to 0.9 Tc, 3.5e-04 to 645 K.
/// specific heat (Tr < 0.95) 5.8e-03 to 0.9 Tc, 5.8e-03 to 625 K.
/// latent heat 3.3e-03 to 0.9 Tc, 4.6e-03 to 645 K.
/// surface tension 3.6e-02 to 0.9 Tc, 3.6e-02 to 645 K.
/// viscosity (Tr < 0.95) 1.2e-02 to 0.9 Tc, 2.4e-02 to 625 K, from the table with 1 K steps.
#[allow(clippy::excessive_precision)]
pub const N_DODECANE: LiquidData = LiquidData {
    name: "n-dodecane",
    molar_mass: 0.170335,
    tc: 657.957,
    pc: 1813970.0,
    rho_c: 230.423000,
    vc: 7.392274e-04,
    zc: 0.245119,
    omega: 0.574880,
    tb: 489.4521,
    t_min: 263.6,
    psat: [
        -8.9969852229e+00,
        2.4854924713e+00,
        -4.7738684248e+00,
        -5.0992392466e+00,
    ],
    density: [
        3.1079944383e+00,
        -7.2231182966e+00,
        2.2232448651e+01,
        -2.7195526377e+01,
        1.2496513338e+01,
        -3.4089484162e-01,
    ],
    cp: [
        3.5069960956e+03,
        2.3266841502e+01,
        -2.5386476771e+03,
        2.2036152784e+02,
    ],
    latent: [
        3.8973673142e+05,
        3.2541121968e+05,
        -8.9420165030e+05,
        9.3639435675e+05,
    ],
    sigma: [
        6.9395132876e-02,
        -1.3364163449e-01,
        3.8265751460e-01,
        -3.4829386370e-01,
    ],
    sigma_exp: 1.26,
    viscosity: [
        1.0963775139e+02,
        -1.2853035333e+02,
        7.0701882979e+01,
        -1.9185128781e+01,
        2.0915078763e+00,
        -4.4879909973e+01,
    ],
};
/// iso-octane: largest relative errors of the fits against the table of isooctane_table.py:
/// vapour pressure 7.7e-04 to 0.9 Tc, 7.7e-04 to 543 K.
/// density 1.8e-05 to 0.9 Tc, 6.2e-05 to 532 K.
/// specific heat (Tr < 0.95) 3.3e-03 to 0.9 Tc, 3.9e-03 to 516 K.
/// latent heat 4.7e-05 to 0.9 Tc, 1.7e-04 to 532 K.
/// surface tension 5.3e-03 to 0.9 Tc, 2.1e-02 to 532 K.
/// viscosity (Tr < 0.95) 6.2e-03 to 0.9 Tc, 8.0e-03 to 516 K.
#[allow(clippy::excessive_precision)]
pub const ISO_OCTANE: LiquidData = LiquidData {
    name: "iso-octane",
    molar_mass: 0.11423,
    tc: 543.8,
    pc: 2556000.0,
    rho_c: 246.000000,
    vc: 4.643496e-04,
    zc: 0.262502,
    omega: 0.302069,
    tb: 372.3411,
    t_min: 265.0,
    psat: [
        -7.4552384517e+00,
        1.6041496245e+00,
        -2.3922398006e+00,
        -3.2010273284e+00,
    ],
    density: [
        2.2991649102e+00,
        -1.7177671303e+00,
        4.5092432604e+00,
        -3.9636297146e+00,
        1.5595244431e+00,
        -9.4344797953e-02,
    ],
    cp: [
        3.5085828583e+03,
        5.3279786678e+00,
        -4.2849807295e+03,
        2.4444756432e+03,
    ],
    latent: [
        4.1850421156e+05,
        -4.1422925340e+03,
        1.0204716580e+04,
        -9.3858909121e+03,
    ],
    sigma: [
        5.8615669652e-02,
        -5.6590415465e-02,
        1.4264966506e-01,
        -1.3174600878e-01,
    ],
    sigma_exp: 1.26,
    viscosity: [
        2.4082341241e+02,
        -3.0719165470e+02,
        1.8915302305e+02,
        -5.7679395885e+01,
        7.0079251358e+00,
        -8.2096363620e+01,
    ],
};

/// nitrogen: largest relative errors of the fits against the NIST table:
/// vapour pressure 6.6e-05 to 0.9 Tc, 6.6e-05 to 126 K.
/// density 1.6e-05 to 0.9 Tc, 6.7e-05 to 124 K.
/// specific heat (Tr < 0.95) 5.8e-03 to 0.9 Tc, 5.8e-03 to 120 K.
/// latent heat 4.6e-03 to 0.9 Tc, 4.6e-03 to 124 K.
/// surface tension 5.1e-03 to 0.9 Tc, 5.1e-03 to 124 K.
/// viscosity (Tr < 0.95) 1.0e-02 to 0.9 Tc, 1.0e-02 to 120 K.
#[allow(clippy::excessive_precision)]
pub const NITROGEN: LiquidData = LiquidData {
    name: "nitrogen",
    molar_mass: 0.0280134,
    tc: 126.192,
    pc: 3395800.0,
    rho_c: 313.300000,
    vc: 8.941398e-05,
    zc: 0.289389,
    omega: 0.037230,
    tb: 77.3553,
    t_min: 63.151,
    psat: [
        -6.1242479372e+00,
        1.2627526410e+00,
        -7.6492728572e-01,
        -1.7809436865e+00,
    ],
    density: [
        1.8458496512e+00,
        -5.4980282812e-01,
        3.3473550455e+00,
        -4.3225845172e+00,
        2.2665102149e+00,
        -2.1474647862e-01,
    ],
    cp: [
        1.6973023490e+03,
        1.3939067729e+02,
        -4.5357445843e+02,
        1.0501828237e+03,
    ],
    latent: [
        2.8438468882e+05,
        1.2443684627e+05,
        -5.0693241757e+05,
        4.9582001490e+05,
    ],
    sigma: [
        3.0674732556e-02,
        -9.8763804002e-03,
        2.9126721302e-02,
        -3.1249048368e-02,
    ],
    sigma_exp: 1.26,
    viscosity: [
        2.4635867688e+02,
        -3.3290406712e+02,
        2.1665818825e+02,
        -6.9820596553e+01,
        8.9477616465e+00,
        -7.9685833070e+01,
    ],
};
/// parahydrogen: largest relative errors of the fits against the NIST table:
/// vapour pressure 1.0e-03 to 0.9 Tc, 1.0e-03 to 33 K.
/// density 6.5e-05 to 0.9 Tc, 2.1e-04 to 32 K.
/// specific heat (Tr < 0.95) 1.2e-02 to 0.9 Tc, 1.2e-02 to 31 K.
/// latent heat 6.9e-03 to 0.9 Tc, 8.4e-03 to 32 K.
/// surface tension 1.5e-05 to 0.9 Tc, 6.9e-05 to 32 K.
/// viscosity (Tr < 0.95) 1.2e-02 to 0.9 Tc, 1.2e-02 to 31 K.
#[allow(clippy::excessive_precision)]
pub const PARAHYDROGEN: LiquidData = LiquidData {
    name: "parahydrogen",
    molar_mass: 0.00201588,
    tc: 32.938,
    pc: 1285800.0,
    rho_c: 31.322700,
    vc: 6.435844e-05,
    zc: 0.302167,
    omega: -0.218642,
    tb: 20.2712,
    t_min: 13.8033,
    psat: [
        -4.8675583867e+00,
        9.7805013023e-01,
        8.1161412930e-01,
        6.1336589353e-02,
    ],
    density: [
        1.1786374787e+00,
        2.4749296968e+00,
        -5.3205866003e+00,
        6.3059392319e+00,
        -2.9952851021e+00,
        1.0184541918e-01,
    ],
    cp: [
        9.2001424423e+03,
        1.6455884453e+03,
        -1.1257795238e+04,
        3.9846109227e+03,
    ],
    latent: [
        7.2733174118e+05,
        1.2410228169e+05,
        -1.2868093888e+06,
        9.7867070336e+05,
    ],
    sigma: [
        5.3140018080e-03,
        -5.5044893252e-08,
        2.5608551362e-07,
        -2.9432435410e-07,
    ],
    sigma_exp: 1.06,
    viscosity: [
        7.1649638208e+01,
        -9.7993513049e+01,
        5.8004161910e+01,
        -1.6894317514e+01,
        1.9450066867e+00,
        -2.9022637493e+01,
    ],
};

/// methanol: largest relative errors of the fits against the NIST table:
/// vapour pressure 1.8e-03 to 0.9 Tc, 2.7e-03 to 512 K.
/// density 1.1e-03 to 0.9 Tc, 1.9e-03 to 502 K.
/// specific heat (Tr < 0.95) 5.1e-03 to 0.9 Tc, 1.7e-02 to 487 K.
/// latent heat 9.8e-03 to 0.9 Tc, 1.3e-02 to 502 K.
/// surface tension 3.0e-03 to 0.9 Tc, 1.5e-02 to 502 K.
/// viscosity (Tr < 0.95) 3.9e-02 to 0.9 Tc, 3.9e-02 to 487 K.
#[allow(clippy::excessive_precision)]
pub const METHANOL: LiquidData = LiquidData {
    name: "methanol",
    molar_mass: 0.03204216,
    tc: 512.61,
    pc: 8105390.0,
    rho_c: 273.315500,
    vc: 1.172351e-04,
    zc: 0.222951,
    omega: 0.564438,
    tb: 337.6276,
    t_min: 175.61,
    psat: [
        -8.7306617434e+00,
        1.4568412086e+00,
        -2.8505330112e+00,
        -5.1166133372e-01,
    ],
    density: [
        2.1138994278e+00,
        6.5555289284e-01,
        2.3569908404e+00,
        -6.3873463269e+00,
        4.1048313889e+00,
        5.0434581674e-01,
    ],
    cp: [
        4.1904810532e+03,
        1.2322302340e+02,
        -6.9946940149e+03,
        5.6035327218e+03,
    ],
    latent: [
        1.5873429140e+06,
        8.7568632278e+05,
        -2.5630168838e+06,
        1.7095877958e+06,
    ],
    sigma: [
        1.0891553537e-01,
        -1.5519475769e-01,
        9.2196499630e-02,
        3.9072374434e-02,
    ],
    sigma_exp: 1.2,
    viscosity: [
        4.3698481853e+01,
        -5.5213896591e+01,
        2.9921760688e+01,
        -7.7380741264e+00,
        7.9828262965e-01,
        -2.1297323526e+01,
    ],
};

/// ammonia: largest relative errors of the fits against the NIST table:
/// vapour pressure 1.1e-03 to 0.9 Tc, 1.1e-03 to 404 K.
/// density 1.3e-04 to 0.9 Tc, 1.9e-04 to 396 K.
/// specific heat (Tr < 0.95) 2.3e-03 to 0.9 Tc, 2.9e-03 to 384 K.
/// latent heat 3.0e-03 to 0.9 Tc, 7.0e-03 to 396 K.
/// surface tension 1.5e-03 to 0.9 Tc, 1.8e-03 to 396 K.
/// viscosity (Tr < 0.95) 3.2e-03 to 0.9 Tc, 7.8e-03 to 384 K.
#[allow(clippy::excessive_precision)]
pub const AMMONIA: LiquidData = LiquidData {
    name: "ammonia",
    molar_mass: 0.01703052,
    tc: 405.5,
    pc: 11351300.0,
    rho_c: 233.317500,
    vc: 7.299290e-05,
    zc: 0.245754,
    omega: 0.255918,
    tb: 239.8338,
    t_min: 195.5,
    psat: [
        -7.2650600715e+00,
        1.5255387157e+00,
        -1.8190411144e+00,
        -2.3807172400e+00,
    ],
    density: [
        1.7310109015e+00,
        2.1717111376e+00,
        -3.4608624438e+00,
        4.1433204137e+00,
        -1.7091342928e+00,
        3.1366026027e-01,
    ],
    cp: [
        3.7505700656e+03,
        2.5622480763e+02,
        3.9999046610e+02,
        -5.1162813528e+02,
    ],
    latent: [
        1.7766643443e+06,
        1.4290999260e+06,
        -4.0989152727e+06,
        3.6010587597e+06,
    ],
    sigma: [
        9.9318561370e-02,
        9.8995623671e-03,
        6.0313168435e-03,
        -6.5684654165e-02,
    ],
    sigma_exp: 1.2,
    viscosity: [
        1.3394241997e+02,
        -1.6993788040e+02,
        1.0105589949e+02,
        -2.9580710702e+01,
        3.4555325976e+00,
        -4.9125655383e+01,
    ],
};

#[cfg(test)]
mod tests {
    use super::*;

    /// Iso-octane against the primary data behind its table: the Antoine
    /// law of Willingham et al. (1945, 298-373 K), the calorimetric latent
    /// heats of Majer and Svoboda (NIST WebBook, ±0.1 kJ/mol), the surface
    /// tension of Mulero et al. (2012) and the normal boiling point
    /// 372.4 ± 0.2 K (NIST WebBook).
    #[test]
    fn iso_octane_meets_the_primary_data() {
        let l = &ISO_OCTANE;
        for t in [300.0, 325.0, 350.0, 370.0] {
            let p = 1e5 * 10f64.powf(3.93679 - 1257.84 / (t - 52.415));
            let e = l.saturation_pressure(t) / p - 1.0;
            assert!(e.abs() < 3e-3, "psat at {t} K: {e:+.2e}");
        }
        for (t, h) in [(313.0, 34.4), (333.0, 33.2), (353.0, 32.0), (368.0, 31.0)] {
            let e = l.latent_heat(t) * l.molar_mass / (1e3 * h) - 1.0;
            assert!(e.abs() < 6e-3, "latent heat at {t} K: {e:+.2e}");
        }
        let s = 0.04794 * (1.0 - 298.15 / 543.87f64).powf(1.209);
        assert!((l.surface_tension(298.15) / s - 1.0).abs() < 6e-3);
        assert!((l.tb - 372.4).abs() < 0.5, "tb {}", l.tb);
        assert!((l.density(298.15) - 690.3).abs() < 0.5);
    }

    /// (T K, p Pa, ρ kg/m³, c_l J/(kg K), L J/kg, σ N/m, μ Pa s): points of
    /// the NIST WebBook saturation tables (SRD 69).
    const NIST: [(&LiquidData, [f64; 7]); 10] = [
        (
            &WATER,
            [
                347.39,
                37384.8,
                975.267,
                4192.84,
                2322477.0,
                0.0637203,
                0.000381182,
            ],
        ),
        (
            &WATER,
            [
                449.433,
                919920.0,
                890.938,
                4390.58,
                2027225.0,
                0.0430174,
                0.000153739,
            ],
        ),
        (
            &N_HEPTANE,
            [
                306.491,
                9119.27,
                672.387,
                2278.86,
                359792.0,
                0.0189135,
                0.000356591,
            ],
        ),
        (
            &N_HEPTANE,
            [
                449.87,
                642897.0,
                527.145,
                2979.67,
                249115.0,
                0.00585302,
                0.000105924,
            ],
        ),
        (
            &N_DODECANE,
            [
                381.888,
                3028.96,
                683.244,
                2521.56,
                315942.7,
                0.0177905,
                0.000466005,
            ],
        ),
        (
            &N_DODECANE,
            [
                450.57,
                36340.6,
                628.401,
                2801.09,
                279149.0,
                0.0125638,
                0.000261062,
            ],
        ),
        (
            &METHANOL,
            [
                229.61, 145.732, 851.132, 2257.0, 1258607.0, 0.0283505, 0.00192899,
            ],
        ),
        (
            &METHANOL,
            [
                399.61,
                765626.0,
                679.098,
                3485.98,
                945807.0,
                0.0129683,
                0.000172073,
            ],
        ),
        (
            &AMMONIA,
            [
                219.5,
                32711.3,
                706.046,
                4387.89,
                1427208.0,
                0.038794,
                0.000350396,
            ],
        ),
        (
            &AMMONIA,
            [
                329.5,
                2389460.0,
                551.902,
                5173.71,
                1017769.0,
                0.0135349,
                9.42268e-05,
            ],
        ),
    ];

    #[test]
    fn the_fits_meet_the_nist_tables() {
        for (l, [t, p, rho, cp, lat, sig, mu]) in NIST {
            let e = |f: f64, r: f64| (f / r - 1.0).abs();
            assert!(e(l.saturation_pressure(t), p) < 3e-3, "{} p {t}", l.name);
            assert!(e(l.density(t), rho) < 2e-3, "{} rho {t}", l.name);
            assert!(e(l.specific_heat(t), cp) < 1.5e-2, "{} cp {t}", l.name);
            assert!(e(l.latent_heat(t), lat) < 1e-2, "{} L {t}", l.name);
            assert!(e(l.surface_tension(t), sig) < 4e-2, "{} sigma {t}", l.name);
            assert!(e(l.viscosity(t), mu) < 1.5e-2, "{} mu {t}", l.name);
        }
    }

    #[test]
    fn the_viscosity_of_cold_liquids_meets_the_nist_tables() {
        for (l, t, mu) in [
            (&WATER, 274.16, 0.00173064),
            (&WATER, 296.16, 0.000931927),
            (&N_HEPTANE, 205.6, 0.00175754),
            (&N_HEPTANE, 250.6, 0.00071601),
            (&N_DODECANE, 270.6, 0.00241097),
            (&N_DODECANE, 290.6, 0.00156033),
        ] {
            let e = (l.viscosity(t) / mu - 1.0).abs();
            assert!(e < 1.5e-2, "{} mu {t}: {e}", l.name);
        }
    }

    #[test]
    fn the_normal_boiling_points_and_critical_ends() {
        // NIST WebBook: T_b 373.12 K (water), 371.5 K (n-heptane), 489.4 K (n-dodecane)
        for (l, tb) in [(&WATER, 373.12), (&N_HEPTANE, 371.5), (&N_DODECANE, 489.4)] {
            assert!((l.tb - tb).abs() < 0.5, "{} {}", l.name, l.tb);
            assert!((l.saturation_pressure(l.tb) / 101_325.0 - 1.0).abs() < 1e-4);
            assert_eq!(l.saturation_pressure(l.tc), l.pc);
            assert_eq!(l.latent_heat(l.tc + 1.0), 0.0);
            assert!(l.latent_heat(0.99 * l.tc) > 0.0 && l.surface_tension(0.99 * l.tc) > 0.0);
        }
        // the water fit agrees with the IAPWS-95 auxiliary equation of the evaporation
        for t in [280.0, 320.0, 373.124, 450.0, 600.0] {
            let r =
                WATER.saturation_pressure(t) / crate::evaporation::water::saturation_pressure(t);
            assert!((r - 1.0).abs() < 2e-3, "{t} {r}");
        }
        assert!(by_name("n-heptane").is_some() && by_name("benzene").is_none());
        for (i, l) in ALL.iter().enumerate() {
            assert_eq!(by_index(i as u32).name, l.name);
            assert_eq!(index_of(l.name), Some(i as u32));
        }
    }

    #[test]
    fn the_supercooled_liquid_continues_the_fits() {
        for l in ALL {
            // the same function above the triple point …
            for t in [1.01 * l.t_min, l.tb, 0.9 * l.tc] {
                let r = l.supercooled_pressure(t) / l.saturation_pressure(t);
                assert!((r - 1.0).abs() < 1e-12, "{} {t} {r}", l.name);
                let r = l.supercooled_surface_tension(t) / l.surface_tension(t);
                assert!((r - 1.0).abs() < 1e-12, "{} {t} {r}", l.name);
            }
            // … a falling pressure and a rising surface tension below it,
            // and the inverse of the pressure
            for f in [0.99, 0.9, 0.8] {
                let t = f * l.t_min;
                assert!(l.supercooled_pressure(t) < 0.95 * l.saturation_pressure(t));
                assert!(l.supercooled_surface_tension(t) > l.surface_tension(t));
                let back = l.supercooled_saturation_temperature(l.supercooled_pressure(t));
                assert!((back - t).abs() < 1e-7 * t, "{} {t} {back}", l.name);
            }
            for t in [l.tb, 0.98 * l.tc] {
                let back = l.supercooled_saturation_temperature(l.supercooled_pressure(t));
                assert!((back - t).abs() < 1e-7 * t, "{} {t} {back}", l.name);
            }
        }
        // supercooled water against the IAPWS form of the evaporation
        for t in [240.0, 255.0, 270.0] {
            let r =
                WATER.supercooled_pressure(t) / crate::evaporation::water::saturation_pressure(t);
            assert!((r - 1.0).abs() < 0.02, "{t} {r}");
        }
    }

    #[test]
    fn cryogens_on_their_saturation_line() {
        // NIST WebBook (SRD 69): T, p_sat, rho', rho''
        let nist = [
            (&NITROGEN, 82.0, 169_468.0, 784.556, 7.42370),
            (&NITROGEN, 88.0, 302_509.0, 755.244, 12.7703),
            (&PARAHYDROGEN, 20.0, 93_414.4, 71.1353, 1.24398),
            (&PARAHYDROGEN, 25.0, 329_169.0, 64.4848, 4.01777),
        ];
        for (l, t, p, rl, rv) in nist {
            assert!(
                (l.saturation_pressure(t) / p - 1.0).abs() < 1.5e-3,
                "{} p {t}",
                l.name
            );
            assert!(
                (l.density(t) / rl - 1.0).abs() < 3e-4,
                "{} rho' {t}",
                l.name
            );
            assert!(
                (l.vapour_density(t) / rv - 1.0).abs() < 8e-3,
                "{} rho'' {t}",
                l.name
            );
            // the inverse
            let ts = l.saturation_temperature(l.saturation_pressure(t));
            assert!((ts - t).abs() < 1e-8, "{} T_sat {t} {ts}", l.name);
            // the slope against a difference quotient
            let h = 1e-4;
            let d = (l.saturation_pressure(t + h) - l.saturation_pressure(t - h)) / (2.0 * h);
            assert!(
                (l.saturation_slope(t) / d - 1.0).abs() < 1e-7,
                "{} slope {t}",
                l.name
            );
        }
        // nitrogen boils at 77.355 K, parahydrogen at 20.271 K
        assert!((NITROGEN.saturation_temperature(101_325.0) - 77.355).abs() < 0.01);
        assert!((PARAHYDROGEN.saturation_temperature(101_325.0) - 20.271).abs() < 0.01);
    }

    #[test]
    fn the_functions_are_smooth_and_monotone_where_they_must_be() {
        for l in ALL {
            let mut prev = (0.0, f64::INFINITY, f64::INFINITY);
            let n = 400;
            for i in 0..=n {
                let t = l.t_min + (0.97 * l.tc - l.t_min) * i as f64 / n as f64;
                let now = (l.saturation_pressure(t), l.density(t), l.surface_tension(t));
                assert!(now.0 > prev.0, "{} p at {t}", l.name);
                assert!(now.1 < prev.1, "{} rho at {t}", l.name);
                assert!(now.2 < prev.2, "{} sigma at {t}", l.name);
                prev = now;
            }
        }
    }
}
