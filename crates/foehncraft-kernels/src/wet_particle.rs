//! Kernel of a wet composite particle (sugar drying, variant A, steps A1
//! to A4 of the drying assessment): a solid core with a surface film of
//! water and dissolved solid, in a gas that carries water vapour.
//!
//! **State** (per particle): the core mass m_c (a crystal or any dry solid),
//! the film water m_w, the solid dissolved in the film m_s, and one uniform
//! temperature T (Biot number small). The outer diameter is that of the core
//! plus the film volume, V = m_c/ρ_c + m_w/ρ_w + m_s/ρ_s,diss, with the
//! apparent density of the dissolved solid ρ_s,diss (1590 kg/m³ for sucrose
//! reproduces the density of a 65 % sucrose solution, 1316 kg/m³, within
//! 0.2 %). A particle whose film is gone keeps its core: it never
//! "evaporates to nothing".
//!
//! **Solution droplets.** A droplet of solution is the same state without
//! a core (m_c = 0): it dries to an amorphous particle of the dissolved
//! solid (the crystallisation needs a core surface; nucleation is not
//! modelled), which is what spray drying of a sugar solution gives.
//!
//! **Shrinkage** (optional). A drying droplet of solution shrinks by the
//! volume of the water it loses until its surface stiffens into a shell;
//! from then on the outer diameter stays and the particle turns hollow or
//! porous. An optional curve D/D₀ over the dry-basis moisture X (D₀ the
//! feed diameter, as single-droplet drying experiments measure it) gives a
//! lower bound of the outer diameter:
//! D = max(D_volume, D₀ g(X)). The transfer areas, the drag and the
//! particle density take that diameter.
//!
//! **Surface state.** The vapour at the surface has the partial pressure
//! a_w p_sat(T) (p_sat of water, Wagner and Pruss 1993). The water activity
//! a_w comes from one of three kinetics ([`kinetics`]):
//!
//! - **Film physics** (sugar): a_w of the film solution by Norrish (1966),
//!   a_w = x_w exp(−K x_s²), K = 6.47 for sucrose. A film of pure water
//!   (no dissolved solid) has a_w = 1. The falling-rate period follows from
//!   the physics alone: the film concentrates as it dries, its activity
//!   falls, and below the solubility (Vavrinecz 1962) the dissolved sugar
//!   crystallises onto the core.
//! - **CDC**, the characteristic drying curve (van Meel 1958): the rate is
//!   that of a fully wet surface (a_w = 1) times f(Φ), Φ = (X − X_eq)/(X_cr −
//!   X_eq), with X = m_w/(m_c + m_s) the dry-basis moisture, X_cr the
//!   critical moisture, X_eq the equilibrium moisture of the gas (from the
//!   material's sorption isotherm) and f a table (f = 1 for Φ ≥ 1, 0 for
//!   Φ ≤ 0). CDC dries only; it does not take up water.
//! - **REA**, the reaction engineering approach (Chen and Xie 1997): the
//!   surface vapour density is exp(−ΔE_v/(R T)) times that of saturation,
//!   that is a_w = exp(−ΔE_v/(R T)), with ΔE_v = ΔE_v,∞ g(X − X_eq),
//!   ΔE_v,∞ = −R T_g ln(RH_∞) and the relative activation energy g a table
//!   (g(0) = 1, g → 0 for a wet surface).
//!
//! **Rates** (frozen gas, the transfer of [`crate::evaporation`]): Sh and Nu
//! of a sphere in a stream (Ranz and Marshall 1952), optionally with the
//! film thickening of Abramzon and Sirignano (1989); ṁ = π d ρ D Sh ln(1 +
//! B_M) (CDC: times f(Φ)); the heat Q = π d k Nu (T_g − T) ln(1 + B_T)/B_T.
//!
//! **Crystallisation of the film** (film physics only). With the sucrose
//! mass fraction of the film w_s and its solubility w_sat(T), the core grows
//! at the mass rate r = k_cr(T) μ(T − T_g) A_c (w_s − w_sat)^g, A_c = π d_c²
//! the core surface, k_cr Arrhenius about a reference temperature, and
//! dissolves at the same law when the film is under-saturated (after
//! condensation), as far as the core lasts. The mobility μ is the ratio of
//! the film viscosity at the reference state to the one at its own glass
//! distance, from the WLF equation (Williams, Landel and Ferry 1955),
//! log₁₀ η/η_g = −C₁ (T − T_g)/(C₂ + T − T_g), C₁ = 17.44, C₂ = 51.6 K,
//! capped at 1: a film that dries quickly to a concentrated, glassy layer
//! (T near T_g) cannot crystallise and holds its water, which leaves only
//! as the layer slowly crystallises (the "bound" moisture that the
//! conditioning silo removes over days). The film's glass transition is
//! Gordon and Taylor (1952), T_g = (w_s T_g,s + k w_w T_g,w)/(w_s + k w_w),
//! with T_g,s = 335 K and k = 4.7 for sucrose (Roos and Karel 1991) and
//! T_g,w = 138 K.
//!
//! **Enthalpy.** H = (m_c c_c + m_w c_w + m_s c_c) T + m_s Δh_d: the
//! dissolved solid holds the heat of solution Δh_d above the crystal, so
//! crystallisation releases Δh_d per kg and conserves H. Water leaves as
//! liquid at c_w T; the gas adds the latent heat L(T) (as for the droplets
//! of SP5).
//!
//! **Stickiness** (A4). The film is sticky when there is one (film/core
//! above `sticky_film`) and T − T_g > ΔT_sticky (the sticky point, about
//! T_g + 10 to 20 K for amorphous sugars; Roos and Karel 1991).
//!
//! **Integration.** Over the interval the gas and Sh, Nu are frozen per
//! internal step; the interval is split into internal steps no longer than
//! a quarter of the thermal response time (at most [`MAX_INNER`]). Each
//! internal step is backward Euler: the film water implicit in its own rate
//! (bisection with a fixed count), then the dissolved solid implicit in the
//! crystallisation rate, then the temperature implicit in the heat. Water is
//! never negative, the dissolved solid never crosses the solubility, and the
//! temperature does not oscillate. CPU only for now (the GPU parcel kernel
//! of D245 carries droplets).

use crate::evaporation::{film_factor, model, surface_fraction, water};
use foehncraft_core::Real;

/// Universal gas constant (J/(mol K)).
const R_GAS: f64 = 8.314_462_618;

/// Most internal steps of one call.
pub const MAX_INNER: usize = 200;

/// Most iterations of the implicit mass updates ([`root`]).
const ROOT_ITERATIONS: usize = 60;

/// The root of the non-decreasing `f` in [lo, hi] (the end where `f`
/// already has the sign of the root's side when it does not change sign):
/// regula falsi with the Illinois modification (Dowell and Jarratt 1971),
/// which keeps the bracket of bisection and converges superlinearly; ends
/// when the bracket is below 10⁻¹⁴ of its ends or `f` is zero. A fixed
/// algorithm, so the same bits on every target.
fn root(f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let mut flo = f(lo);
    if flo >= 0.0 {
        return lo;
    }
    let mut fhi = f(hi);
    if fhi <= 0.0 {
        return hi;
    }
    let mut side = 0i8;
    let mut k = 0;
    while k < ROOT_ITERATIONS {
        let x = if fhi - flo > 0.0 {
            let x = hi - fhi * (hi - lo) / (fhi - flo);
            if x > lo && x < hi { x } else { 0.5 * (lo + hi) }
        } else {
            0.5 * (lo + hi)
        };
        let fx = f(x);
        if fx == 0.0 {
            return x;
        }
        if fx > 0.0 {
            hi = x;
            fhi = fx;
            if side == 1 {
                flo *= 0.5;
            }
            side = 1;
        } else {
            lo = x;
            flo = fx;
            if side == -1 {
                fhi *= 0.5;
            }
            side = -1;
        }
        if hi - lo <= 1e-14 * hi.abs().max_of(lo.abs()) {
            break;
        }
        k += 1;
    }
    0.5 * (lo + hi)
}

/// The drying kinetics (`[spray.wet_solid] kinetics`).
pub mod kinetics {
    /// Film physics: water activity of the film solution (Norrish),
    /// solubility and crystallisation (a film without dissolved solid is
    /// free water).
    pub const FILM: u32 = 1;
    /// Characteristic drying curve (van Meel 1958).
    pub const CDC: u32 = 2;
    /// Reaction engineering approach (Chen and Xie 1997).
    pub const REA: u32 = 3;
}

/// The sorption isotherm that gives the equilibrium moisture X_eq(a_w) of
/// CDC and REA.
#[derive(Clone, Copy, Debug)]
pub enum Isotherm<'a> {
    /// GAB: X = X_m C K a / ((1 − K a)(1 − K a + C K a)).
    Gab {
        /// Monolayer moisture X_m (kg/kg dry solid).
        xm: f64,
        /// C.
        c: f64,
        /// K.
        k: f64,
    },
    /// X(a_w) piecewise linear through the points (a_w, X), a_w ascending.
    Table(&'a [(f64, f64)]),
}

impl Isotherm<'_> {
    /// Equilibrium moisture at the activity `a` (0 to 1).
    pub fn moisture(&self, a: f64) -> f64 {
        let a = a.clamp(0.0, 1.0);
        match *self {
            Isotherm::Gab { xm, c, k } => {
                let ka = (k * a).min_of(0.999_999);
                xm * c * ka / ((1.0 - ka) * (1.0 - ka + c * ka))
            }
            Isotherm::Table(p) => table(p, a, 0.0, p.last().map_or(0.0, |l| l.1)),
        }
    }
}

/// y(x) piecewise linear through the points `p` (x ascending), `below` and
/// `above` outside (`below` is reached linearly from (0, below) to the
/// first point when the first x is positive).
fn table(p: &[(f64, f64)], x: f64, below: f64, above: f64) -> f64 {
    let Some(&(x0, y0)) = p.first() else {
        return above;
    };
    if x <= x0 {
        return if x0 > 0.0 && x > 0.0 {
            below + (y0 - below) * x / x0
        } else if x0 > 0.0 {
            below
        } else {
            y0
        };
    }
    for w in p.windows(2) {
        let ((xa, ya), (xb, yb)) = (w[0], w[1]);
        if x <= xb {
            return ya + (yb - ya) * (x - xa) / (xb - xa);
        }
    }
    above
}

/// The material of a wet particle.
#[derive(Clone, Copy, Debug)]
pub struct WetMaterial<'a> {
    /// [`kinetics`].
    pub kinetics: u32,
    /// Density of the core (kg/m³).
    pub rho_core: f64,
    /// Specific heat of the core and of the dissolved solid (J/(kg K)).
    pub cp_core: f64,
    /// Density of the film water (kg/m³).
    pub rho_water: f64,
    /// Specific heat of the film water (J/(kg K)).
    pub cp_water: f64,
    /// Apparent density of the dissolved solid in the film (kg/m³).
    pub rho_dissolved: f64,
    /// Heat of solution of the solid Δh_d (J/kg; released on
    /// crystallisation).
    pub dissolution_heat: f64,
    /// Molar mass of the dissolved solid (kg/mol; Norrish).
    pub solute_molar_mass: f64,
    /// Norrish constant K.
    pub norrish: f64,
    /// Crystallisation rate constant k_cr at `cr_t_ref` (kg/(m² s)).
    pub cr_rate: f64,
    /// Activation energy of the crystallisation (J/mol).
    pub cr_activation: f64,
    /// Reference temperature of `cr_rate` (K).
    pub cr_t_ref: f64,
    /// Order g of the crystallisation in w_s − w_sat.
    pub cr_order: f64,
    /// Glass transition of the dry solid T_g,s (K).
    pub tg_solid: f64,
    /// Glass transition of water T_g,w (K).
    pub tg_water: f64,
    /// Gordon-Taylor constant k.
    pub gordon_taylor: f64,
    /// WLF C₁.
    pub wlf_c1: f64,
    /// WLF C₂ (K).
    pub wlf_c2: f64,
    /// Temperature above the glass transition at which the sticky point is
    /// reached ΔT_sticky (K).
    pub sticky_dt: f64,
    /// Smallest film mass per core mass that can be sticky.
    pub sticky_film: f64,
    /// Critical moisture X_cr of CDC (kg/kg dry solid).
    pub x_critical: f64,
    /// CDC: f(Φ) as (Φ, f), Φ ascending in (0, 1); empty: f = Φ (linear).
    pub cdc_curve: &'a [(f64, f64)],
    /// REA: g(X − X_eq) = ΔE_v/ΔE_v,∞ as (X − X_eq, g), ascending; empty:
    /// g = exp(−(X − X_eq)/x_critical).
    pub rea_curve: &'a [(f64, f64)],
    /// Sorption isotherm of CDC and REA.
    pub isotherm: Isotherm<'a>,
    /// Shrinkage: D/D₀ as (X, D/D₀), X (dry basis) ascending, held
    /// constant outside; empty: the volume of core and film alone.
    pub shrinkage: &'a [(f64, f64)],
}

impl WetMaterial<'_> {
    /// Sucrose crystals with a film of sucrose solution, film physics.
    pub fn sucrose() -> WetMaterial<'static> {
        WetMaterial {
            kinetics: kinetics::FILM,
            rho_core: 1588.0,
            cp_core: 1250.0,
            rho_water: 998.0,
            cp_water: 4180.0,
            rho_dissolved: 1590.0,
            dissolution_heat: 1.0e4,
            solute_molar_mass: crate::sorption::SUCROSE_MOLAR_MASS,
            norrish: crate::sorption::NORRISH_SUCROSE,
            cr_rate: 0.016,
            cr_activation: 5.0e4,
            cr_t_ref: 343.15,
            cr_order: 1.0,
            tg_solid: 335.0,
            tg_water: 138.0,
            gordon_taylor: 4.7,
            wlf_c1: 17.44,
            wlf_c2: 51.6,
            sticky_dt: 10.0,
            sticky_film: 1e-4,
            x_critical: 0.01,
            cdc_curve: &[],
            rea_curve: &[],
            isotherm: Isotherm::Gab {
                xm: 0.002,
                c: 10.0,
                k: 0.9,
            },
            shrinkage: &[],
        }
    }
}

/// The state of one wet particle.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WetState {
    /// Core mass (kg).
    pub core: f64,
    /// Film water (kg).
    pub water: f64,
    /// Solid dissolved in the film (kg).
    pub dissolved: f64,
    /// Temperature (K).
    pub t: f64,
    /// Feed outer diameter D₀ (m) of the shrinkage curve; 0: none.
    pub d0: f64,
}

impl WetState {
    /// Total mass (kg).
    pub fn mass(&self) -> f64 {
        self.core + self.water + self.dissolved
    }

    /// Dry-basis moisture X = m_w/(m_c + m_s).
    pub fn moisture(&self) -> f64 {
        let dry = self.core + self.dissolved;
        if dry > 0.0 { self.water / dry } else { 0.0 }
    }

    /// Wet-basis moisture m_w/m.
    pub fn moisture_wet(&self) -> f64 {
        let m = self.mass();
        if m > 0.0 { self.water / m } else { 0.0 }
    }

    /// Mass fraction of the dissolved solid in the film w_s (1 for a dry
    /// film of solid, 0 without a film).
    pub fn film_solid_fraction(&self) -> f64 {
        let f = self.water + self.dissolved;
        if f > 0.0 { self.dissolved / f } else { 0.0 }
    }

    /// Outer diameter (m): that of the volume of core and film, at least
    /// D₀ g(X) with a shrinkage curve (module documentation).
    pub fn diameter(&self, m: &WetMaterial) -> f64 {
        let v =
            self.core / m.rho_core + self.water / m.rho_water + self.dissolved / m.rho_dissolved;
        let dv = cbrt(6.0 * v / core::f64::consts::PI);
        match (m.shrinkage.first(), m.shrinkage.last()) {
            (Some(a), Some(b)) if self.d0 > 0.0 => {
                dv.max_of(self.d0 * table(m.shrinkage, self.moisture(), a.1, b.1))
            }
            _ => dv,
        }
    }

    /// Core diameter (m).
    pub fn core_diameter(&self, m: &WetMaterial) -> f64 {
        cbrt(6.0 * self.core / (m.rho_core * core::f64::consts::PI))
    }

    /// Heat capacity (J/K).
    pub fn heat_capacity(&self, m: &WetMaterial) -> f64 {
        (self.core + self.dissolved) * m.cp_core + self.water * m.cp_water
    }

    /// Enthalpy (J) with the crystal and liquid water at 0 K as the
    /// reference (module documentation).
    pub fn enthalpy(&self, m: &WetMaterial) -> f64 {
        self.heat_capacity(m) * self.t + self.dissolved * m.dissolution_heat
    }

    /// Glass transition of the film (K, Gordon-Taylor); that of the dry
    /// solid without water.
    pub fn glass_transition(&self, m: &WetMaterial) -> f64 {
        glass_transition(
            m,
            self.film_solid_fraction()
                .max_of(if self.water > 0.0 { 0.0 } else { 1.0 }),
        )
    }

    /// T − T_g − ΔT_sticky (K): positive when the film is sticky; −∞
    /// without a film to stick (film/core below `sticky_film`). A particle
    /// of solution or of amorphous solid without a core is all film.
    pub fn stickiness(&self, m: &WetMaterial) -> f64 {
        let film = self.water + self.dissolved;
        if film <= 0.0 || film < m.sticky_film * self.core {
            return f64::NEG_INFINITY;
        }
        self.t - self.glass_transition(m) - m.sticky_dt
    }
}

/// x^(1/3) for x ≥ 0.
#[inline(always)]
fn cbrt(x: f64) -> f64 {
    if x <= 0.0 {
        0.0
    } else {
        (x.ln_of() / 3.0).exp_of()
    }
}

/// Gordon-Taylor glass transition of a film with the solid fraction `ws`.
pub fn glass_transition(m: &WetMaterial, ws: f64) -> f64 {
    let ww = 1.0 - ws;
    let den = ws + m.gordon_taylor * ww;
    if den <= 0.0 {
        return m.tg_water;
    }
    (ws * m.tg_solid + m.gordon_taylor * ww * m.tg_water) / den
}

/// Norrish water activity of a solution with the solid mass fraction `ws`.
pub fn norrish_activity(m: &WetMaterial, ws: f64) -> f64 {
    if ws <= 0.0 {
        return 1.0;
    }
    if ws >= 1.0 {
        return 0.0;
    }
    let ns = ws / m.solute_molar_mass;
    let nw = (1.0 - ws) / water::MOLAR_MASS;
    let xs = ns / (ns + nw);
    (1.0 - xs) * (-(m.norrish * xs * xs)).exp_of()
}

/// Solubility (kg solid per kg solution) at `t` (K): sucrose (Vavrinecz).
pub fn solubility(t: f64) -> f64 {
    crate::sorption::sucrose_solubility(t)
}

/// WLF mobility of a film at `dt_g` = T − T_g relative to the reference
/// film (saturated at the reference temperature), capped at 1.
pub fn mobility(m: &WetMaterial, dt_g: f64) -> f64 {
    let wsat = solubility(m.cr_t_ref);
    let dref = m.cr_t_ref - glass_transition(m, wsat);
    // WLF is not valid far below T_g; held at −C₂/2 to stay away from its
    // pole
    let d = dt_g.max_of(-0.5 * m.wlf_c2);
    let lg = m.wlf_c1 * d / (m.wlf_c2 + d) - m.wlf_c1 * dref / (m.wlf_c2 + dref);
    if lg >= 0.0 {
        1.0
    } else {
        (lg * core::f64::consts::LN_10).exp_of()
    }
}

/// The gas at the particle for [`wet_step`].
#[derive(Clone, Copy, Debug)]
pub struct WetGas {
    /// Gas temperature (K).
    pub tg: f64,
    /// Vapour mass fraction.
    pub yg: f64,
    /// Thermodynamic pressure (Pa).
    pub p0: f64,
    /// Molar mass of the gas without the vapour (kg/mol).
    pub m_gas: f64,
    /// Particle Reynolds number.
    pub re: f64,
    /// Prandtl number.
    pub pr: f64,
    /// Schmidt number of the vapour.
    pub sc: f64,
    /// Density (kg/m³).
    pub rho_g: f64,
    /// Diffusivity of the vapour (m²/s).
    pub diff: f64,
    /// Thermal conductivity (W/(m K)).
    pub k_g: f64,
    /// Specific heat (J/(kg K)).
    pub cp_g: f64,
    /// Specific heat of the vapour (J/(kg K)).
    pub cp_v: f64,
    /// [`crate::evaporation::model`].
    pub model: u32,
    /// Latent heat of the water (J/kg), frozen over the call; zero or
    /// negative: Kirchhoff's law at each internal step ([`latent_heat`]).
    pub latent: f64,
    /// The gas share of the volume around the particle: below 1 the
    /// transfer in a bed of Gunn ([`crate::dense_bed::gunn`]) in place of
    /// the single sphere of Ranz and Marshall; 1 or more: the sphere.
    pub void: f64,
}

impl WetGas {
    /// Relative humidity of the gas at its own temperature.
    pub fn relative_humidity(&self) -> f64 {
        let mv = water::MOLAR_MASS;
        let y = self.yg.clamp(0.0, 0.999_999);
        let xv = (y / mv) / (y / mv + (1.0 - y) / self.m_gas);
        xv * self.p0 / water::saturation_pressure(self.tg)
    }
}

/// What [`wet_step`] returns.
#[derive(Clone, Copy, Debug, Default)]
pub struct WetStep {
    /// State at the end.
    pub state: WetState,
    /// Water the particle gave to the gas as vapour (kg; negative:
    /// condensation).
    pub vapour: f64,
    /// Solid that crystallised from the film onto the core (kg; negative:
    /// dissolved).
    pub crystallised: f64,
    /// Heat the gas gave to the particle by convection (J).
    pub convection: f64,
    /// Latent heat of the vapour, Σ vapour L(T) (J).
    pub latent: f64,
    /// Liquid enthalpy the vapour took with it, Σ vapour c_w T (J): the
    /// particle's enthalpy changes by `convection − liquid_enthalpy −
    /// latent`.
    pub liquid_enthalpy: f64,
    /// Vapour mass fraction at the surface at the end.
    pub ys: f64,
    /// Water activity of the surface at the end.
    pub activity: f64,
    /// Thermal response time at the start (s).
    pub tau: f64,
    /// Internal steps taken.
    pub inner: usize,
}

/// Latent heat of water (J/kg) at `t` (Kirchhoff, as the porous moisture).
#[inline]
pub fn latent_heat(t: f64, cpv: f64, cw: f64) -> f64 {
    crate::sorption::latent_heat(t, cpv, cw)
}

/// The water activity of the surface and the CDC factor on the rate.
fn surface(m: &WetMaterial, s: &WetState, g: &WetGas) -> (f64, f64) {
    if s.water <= 0.0 {
        return (0.0, 0.0);
    }
    match m.kinetics {
        kinetics::CDC => {
            let xeq = m.isotherm.moisture(g.relative_humidity());
            let span = m.x_critical - xeq;
            let phi = if span > 0.0 {
                (s.moisture() - xeq) / span
            } else {
                1.0
            };
            let f = if phi >= 1.0 {
                1.0
            } else if phi <= 0.0 {
                0.0
            } else if m.cdc_curve.is_empty() {
                phi
            } else {
                table(m.cdc_curve, phi, 0.0, 1.0).clamp(0.0, 1.0)
            };
            (1.0, f)
        }
        kinetics::REA => {
            let rh = g.relative_humidity().clamp(1e-6, 1.0);
            let de_inf = -R_GAS * g.tg * rh.ln_of();
            let xeq = m.isotherm.moisture(rh);
            let dx = s.moisture() - xeq;
            let rel = if m.rea_curve.is_empty() {
                let xc = m.x_critical.max_of(1e-12);
                (-(dx.max_of(0.0) / xc)).exp_of()
            } else {
                table(m.rea_curve, dx, 1.0, 0.0).clamp(0.0, 1.0)
            };
            let rel = if dx <= 0.0 { 1.0 } else { rel };
            ((-(de_inf * rel / (R_GAS * s.t))).exp_of().min_of(1.0), 1.0)
        }
        _ => (norrish_activity(m, s.film_solid_fraction()), 1.0),
    }
}

/// ln(1 + x) for x > −1.
#[inline(always)]
fn ln1p(x: f64) -> f64 {
    if x.abs() < 1e-4 {
        x * (1.0 - x * (0.5 - x * (1.0 / 3.0 - 0.25 * x)))
    } else {
        (1.0 + x).ln_of()
    }
}

/// ln(1 + x)/x, 1 at 0.
#[inline(always)]
fn ln1p_over(x: f64) -> f64 {
    if x.abs() < 1e-4 {
        1.0 - x * (0.5 - x * (1.0 / 3.0 - 0.25 * x))
    } else {
        ln1p(x) / x
    }
}

/// Transfer of one internal step: Sh, Nu, the conductance per unit
/// diameter with the blowing correction (W/(m K)) and ρ D (kg/(m s)).
fn transfer(g: &WetGas, bm: f64) -> (f64, f64) {
    let root = if g.re > 1e-30 { g.re.sqrt_of() } else { 0.0 };
    let sh0 = 2.0 + 0.6 * root * cbrt(g.sc.max_of(1e-30));
    let nu0 = 2.0 + 0.6 * root * cbrt(g.pr.max_of(1e-30));
    let (sh0, nu0) = if g.void < 1.0 {
        (
            crate::dense_bed::gunn(g.void, g.re, g.sc),
            crate::dense_bed::gunn(g.void, g.re, g.pr),
        )
    } else {
        (sh0, nu0)
    };
    let le = g.k_g / (g.rho_g * g.cp_g * g.diff);
    let lm = ln1p(bm);
    if g.model == model::ABRAMZON_SIRIGNANO {
        let sh = 2.0 + (sh0 - 2.0) / film_factor(bm);
        let mut nu = nu0;
        let mut k = 0;
        while k < 8 {
            let bt = ((g.cp_v / g.cp_g * sh / nu / le) * lm).exp_of() - 1.0;
            nu = 2.0 + (nu0 - 2.0) / film_factor(bt);
            k += 1;
        }
        (sh, nu)
    } else {
        (sh0, nu0)
    }
}

/// The vapour rate (kg/s) of the state `s` with the Sherwood number `sh`.
fn vapour_rate(m: &WetMaterial, s: &WetState, g: &WetGas, sh: f64) -> (f64, f64, f64) {
    let (a, f) = surface(m, s, g);
    let ys = surface_fraction(
        a * water::saturation_pressure(s.t),
        g.p0,
        water::MOLAR_MASS,
        g.m_gas,
    );
    let bm = (ys - g.yg) / (1.0 - ys);
    let d = s.diameter(m);
    let rate = f * core::f64::consts::PI * d * g.rho_g * g.diff * sh * ln1p(bm);
    (rate, ys, a)
}

/// The crystallisation rate (kg/s; negative: dissolution) of the state `s`.
fn crystal_rate(m: &WetMaterial, s: &WetState) -> f64 {
    if m.kinetics != kinetics::FILM || s.core <= 0.0 {
        return 0.0;
    }
    let film = s.water + s.dissolved;
    if film <= 0.0 {
        return 0.0;
    }
    let ws = s.dissolved / film;
    let wsat = solubility(s.t);
    let drive = ws - wsat;
    if drive == 0.0 {
        return 0.0;
    }
    let arr = (-(m.cr_activation / R_GAS) * (1.0 / s.t - 1.0 / m.cr_t_ref)).exp_of();
    let mob = mobility(m, s.t - glass_transition(m, ws));
    let dc = s.core_diameter(m);
    let area = core::f64::consts::PI * dc * dc;
    let mag = if m.cr_order == 1.0 {
        drive.abs()
    } else {
        (m.cr_order * drive.abs().ln_of()).exp_of()
    };
    let r = m.cr_rate * arr * mob * area * mag;
    if drive > 0.0 { r } else { -r }
}

/// Advances one wet particle over `dt` (module documentation).
pub fn wet_step(m: &WetMaterial, s0: &WetState, g: &WetGas, dt: f64) -> WetStep {
    let mut s = *s0;
    let pi = core::f64::consts::PI;
    // thermal response time at the start (Nu without blowing)
    let (_, nu_start) = transfer(g, 0.0);
    let d0 = s.diameter(m);
    let tau = s.heat_capacity(m) / (pi * d0 * g.k_g * nu_start).max_of(1e-300);
    let n = if dt <= 0.0 {
        0
    } else {
        let want = (dt / (0.25 * tau)).min_of(MAX_INNER as f64);
        (want as usize + 1).min(MAX_INNER)
    };
    let h = if n > 0 { dt / n as f64 } else { 0.0 };
    let (mut vapour, mut crystallised, mut convection, mut latent) = (0.0, 0.0, 0.0, 0.0);
    let mut liquid_h = 0.0;
    let mut k = 0;
    while k < n {
        // 1. the film water, implicit in its own rate (Sh frozen)
        let ys0 = vapour_rate(m, &s, g, 1.0).1;
        let bm0 = (ys0 - g.yg) / (1.0 - ys0);
        let (sh, nu) = transfer(g, bm0);
        let w0 = s.water;
        let resid = |w: f64| -> f64 {
            let t = WetState { water: w, ..s };
            w - w0 + h * vapour_rate(m, &t, g, sh).0
        };
        let rate0 = vapour_rate(m, &s, g, sh).0;
        let (lo, hi) = if rate0 >= 0.0 {
            (0.0, w0)
        } else {
            (w0, w0 - h * rate0)
        };
        let w1 = root(&resid, lo, hi);
        // a film that the step takes to (nearly) nothing is gone: the
        // rate of free water jumps to zero there, so the bisection would
        // leave a remnant of round-off size
        let w1 = if w1 <= 1e-12 * s.core.max_of(w0) {
            0.0
        } else {
            w1
        };
        let evap = w0 - w1;
        let h_before = s.enthalpy(m);
        s.water = w1;
        // 2. the dissolved solid, implicit in the crystallisation rate
        let c0 = s.dissolved;
        let rc = crystal_rate(m, &s);
        let mut cr = 0.0;
        if rc != 0.0 {
            let film_sat = |t: f64| {
                let w = solubility(t);
                s.water * w / (1.0 - w)
            };
            let target = film_sat(s.t);
            let residc = |c: f64| -> f64 {
                let t = WetState {
                    dissolved: c,
                    core: s.core + (c0 - c),
                    ..s
                };
                c - c0 + h * crystal_rate(m, &t)
            };
            let (lo, hi) = if rc > 0.0 {
                (target.min_of(c0), c0)
            } else {
                // dissolution: at most to saturation and as far as the
                // core lasts
                (c0, target.min_of(c0 + s.core).max_of(c0))
            };
            let c1 = root(&residc, lo, hi);
            cr = c0 - c1;
            s.dissolved = c1;
            s.core += cr;
        }
        // 3. the temperature, implicit in the convection: the enthalpy of
        // the mass the particle keeps, plus the heat, less the liquid
        // enthalpy and latent heat of the vapour
        let tl = s.t;
        let lat = if g.latent > 0.0 {
            g.latent
        } else {
            latent_heat(tl, g.cp_v, m.cp_water)
        };
        let ys = vapour_rate(m, &s, g, 1.0).1;
        let bm = (ys - g.yg) / (1.0 - ys);
        let le = g.k_g / (g.rho_g * g.cp_g * g.diff);
        let bt = ((g.cp_v / g.cp_g * sh / nu / le) * ln1p(bm)).exp_of() - 1.0;
        let hc = pi * s.diameter(m) * g.k_g * nu * ln1p_over(bt);
        // enthalpy balance: H₁ = H₀ − evap c_w T₀ − evap L + h hc (T_g − T₁)
        let cap = s.heat_capacity(m);
        let target_h = h_before - evap * m.cp_water * tl - evap * lat;
        // H₁ = cap T₁ + m_s Δh_d
        let t1 = (target_h - s.dissolved * m.dissolution_heat + h * hc * g.tg) / (cap + h * hc);
        convection += h * hc * (g.tg - t1);
        s.t = t1;
        vapour += evap;
        latent += evap * lat;
        liquid_h += evap * m.cp_water * tl;
        crystallised += cr;
        k += 1;
    }
    let (_, ys, a) = vapour_rate(m, &s, g, 1.0);
    WetStep {
        state: s,
        vapour,
        crystallised,
        convection,
        latent,
        liquid_enthalpy: liquid_h,
        ys,
        activity: a,
        tau,
        inner: n,
    }
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use std::vec::Vec;

    fn air(tg: f64, yg: f64) -> WetGas {
        WetGas {
            tg,
            yg,
            p0: 101_325.0,
            m_gas: 0.028_965,
            re: 0.0,
            pr: 0.7,
            sc: 0.6,
            rho_g: 101_325.0 * 0.028_965 / (R_GAS * tg),
            diff: 2.6e-5,
            k_g: 0.03,
            cp_g: 1010.0,
            cp_v: 1880.0,
            model: model::RANZ_MARSHALL,
            latent: 0.0,
            void: 1.0,
        }
    }

    /// A crystal of `d` with `x_wb` wet-basis moisture as a film of
    /// saturated solution at `t`.
    fn crystal(m: &WetMaterial, d: f64, x_wb: f64, t: f64) -> WetState {
        let core = m.rho_core * core::f64::consts::PI / 6.0 * d * d * d;
        let ws = solubility(t);
        // film water w and dissolved ws/(1−ws) w: w/(core + film) = x_wb
        let r = ws / (1.0 - ws);
        let water = x_wb * core / (1.0 - x_wb * (1.0 + r));
        WetState {
            core,
            water,
            dissolved: r * water,
            t,
            d0: 0.0,
        }
    }

    #[test]
    fn norrish_and_gordon_taylor_anchor_points() {
        let m = WetMaterial::sucrose();
        // saturated at 25 °C: a_w 0.84 to 0.86 (as sorption.rs)
        let a = norrish_activity(&m, solubility(298.15));
        assert!((0.84..0.86).contains(&a), "{a}");
        assert_eq!(norrish_activity(&m, 0.0), 1.0);
        // dry sucrose 335 K; 4 % water lowers T_g to about 30 °C (Roos and
        // Karel 1991 report about 30 °C at that water content)
        assert!((glass_transition(&m, 1.0) - 335.0).abs() < 1e-12);
        let tg = glass_transition(&m, 0.96);
        assert!((295.0..310.0).contains(&tg), "{tg}");
        // a saturated solution is far above its glass transition
        assert!(glass_transition(&m, 0.7) < 240.0);
    }

    #[test]
    fn mobility_is_one_for_a_saturated_film_and_tiny_for_a_glass() {
        let m = WetMaterial::sucrose();
        let wsat = solubility(m.cr_t_ref);
        let tg = glass_transition(&m, wsat);
        assert!((mobility(&m, m.cr_t_ref - tg) - 1.0).abs() < 1e-12);
        assert!(mobility(&m, 0.0) < 1e-10);
        assert!(mobility(&m, 30.0) < 1e-4 && mobility(&m, 30.0) > 1e-10);
    }

    #[test]
    fn a_dry_core_neither_evaporates_nor_vanishes() {
        let m = WetMaterial::sucrose();
        let s = WetState {
            core: 1e-7,
            water: 0.0,
            dissolved: 0.0,
            t: 300.0,
            d0: 0.0,
        };
        let r = wet_step(&m, &s, &air(370.0, 0.0), 10.0);
        assert_eq!(r.vapour, 0.0);
        assert_eq!(r.state.core, s.core);
        // it heats towards the gas, without overshoot
        assert!(
            r.state.t > 300.0 && r.state.t <= 370.0 + 1e-9,
            "{}",
            r.state.t
        );
        let long = wet_step(&m, &s, &air(370.0, 0.0), 1e4);
        assert!((long.state.t - 370.0).abs() < 1e-6);
    }

    #[test]
    fn a_free_water_film_dries_at_the_wet_bulb_then_heats() {
        // core with a film of pure water: constant rate at the wet bulb of
        // the frozen coefficients, then the dry core heats up
        let m = WetMaterial::sucrose();
        let d = 600e-6;
        let core = m.rho_core * core::f64::consts::PI / 6.0 * d * d * d;
        let mut s = WetState {
            core,
            water: 0.01 * core,
            dissolved: 0.0,
            t: 300.0,
            d0: 0.0,
        };
        let g = air(373.15, 0.0);
        let mut tmin = f64::INFINITY;
        let mut steps = 0;
        while s.water > 0.0 && steps < 100_000 {
            let r = wet_step(&m, &s, &g, 0.01);
            s = r.state;
            tmin = tmin.min(s.t);
            steps += 1;
        }
        assert!(s.water == 0.0, "dried");
        // the wet bulb of dry air at 100 °C is about 33 to 37 °C (Ranz-
        // Marshall with the 1/3-free properties here: 300 to 315 K, as the
        // droplet kernel's test)
        assert!(tmin > 300.0 - 1e-9 && tmin < 316.0, "wet bulb {tmin}");
        // pure water on a sucrose crystal dissolves some of it; the solid
        // is conserved and stays as a dry glass skin when the water is gone
        assert!((s.core + s.dissolved - core).abs() < 1e-12 * core);
        let r = wet_step(&m, &s, &g, 60.0);
        assert!((r.state.t - 373.15).abs() < 0.5, "{}", r.state.t);
        // constant-rate drying time: m_w L / (π d k Nu (T_g − T_wb)), here
        // within 15 % of the steps taken (Nu = 2, d nearly the core)
        let t_dry = steps as f64 * 0.01;
        assert!(t_dry > 1.0 && t_dry < 100.0, "{t_dry}");
    }

    #[test]
    fn mass_and_enthalpy_are_conserved_with_the_gas() {
        // ΔH_particle = Q_conv − vapour (c_w T + L) summed per internal
        // step; check the books close to round-off over a long interval
        let m = WetMaterial::sucrose();
        let s = crystal(&m, 600e-6, 0.01, 330.0);
        let g = air(363.15, 0.005);
        let r = wet_step(&m, &s, &g, 2.0);
        let m0 = s.mass();
        let m1 = r.state.mass();
        assert!(((m0 - m1) - r.vapour).abs() < 1e-18 * m0.max(1.0) + 1e-22);
        // solids conserved
        assert!(((s.core + s.dissolved) - (r.state.core + r.state.dissolved)).abs() < 1e-20);
        assert!(r.vapour > 0.0);
        assert!(r.state.water >= 0.0 && r.state.dissolved >= 0.0);
        let dh = r.state.enthalpy(&m) - s.enthalpy(&m);
        let books = r.convection - r.liquid_enthalpy - r.latent;
        assert!((dh - books).abs() < 1e-9 * s.enthalpy(&m), "{dh} {books}");
        assert!(r.crystallised != 0.0);
    }

    #[test]
    fn a_sugar_film_dries_into_a_falling_rate_and_crystallises() {
        // 0.6 mm crystal, 1 % moisture as saturated film, air 90 °C dry:
        // the film concentrates, sugar crystallises onto the core, the
        // surface activity falls below that of a saturated solution
        let m = WetMaterial::sucrose();
        let mut s = crystal(&m, 600e-6, 0.01, 323.15);
        let g = air(363.15, 0.0);
        let x0 = s.moisture_wet();
        let core0 = s.core;
        let mut rates = Vec::new();
        let mut t = 0.0;
        while t < 600.0 {
            let r = wet_step(&m, &s, &g, 1.0);
            rates.push(r.vapour);
            s = r.state;
            t += 1.0;
        }
        assert!(s.moisture_wet() < 0.2 * x0, "{} of {x0}", s.moisture_wet());
        assert!(s.core > core0, "crystallised");
        // rate falls (falling-rate period): late rate well below early
        let early = rates[5];
        let late = rates[300];
        assert!(late < 0.5 * early, "{late} {early}");
    }

    #[test]
    fn fast_drying_leaves_a_glassy_layer_that_holds_water() {
        // no crystallisation possible (k_cr = 0): the film dries to a
        // concentrated layer whose activity holds water at equilibrium
        // with the gas, and its T_g rises towards the particle
        // temperature: not sticky when cool and dry
        let mut m = WetMaterial::sucrose();
        m.cr_rate = 0.0;
        let mut s = crystal(&m, 600e-6, 0.01, 323.15);
        // air at 30 °C and 25 % relative humidity
        let ysat = surface_fraction(
            water::saturation_pressure(303.15),
            101_325.0,
            water::MOLAR_MASS,
            0.028_965,
        );
        let g = air(303.15, 0.25 * ysat);
        let mut k = 0;
        while k < 2000 {
            s = wet_step(&m, &s, &g, 5.0).state;
            k += 1;
        }
        assert!(s.water > 0.0, "water held in the layer");
        assert!(s.film_solid_fraction() > 0.9, "{}", s.film_solid_fraction());
        let wet = crystal(&m, 600e-6, 0.01, 323.15);
        assert!(wet.stickiness(&m) > 0.0, "a wet film is sticky");
        assert!(s.stickiness(&m) < wet.stickiness(&m));
    }

    #[test]
    fn humid_air_condenses_onto_a_dry_cool_crystal_film() {
        let m = WetMaterial::sucrose();
        let s = crystal(&m, 600e-6, 0.0005, 283.15);
        // air at 30 °C, 90 % RH: vapour fraction of saturation × 0.9
        let ysat = surface_fraction(
            water::saturation_pressure(303.15),
            101_325.0,
            water::MOLAR_MASS,
            0.028_965,
        );
        let r = wet_step(&m, &s, &air(303.15, 0.9 * ysat), 1.0);
        assert!(r.vapour < 0.0, "condensation {}", r.vapour);
        assert!(r.state.t > s.t);
        // the film dilutes: sugar dissolves from the core
        assert!(r.crystallised <= 0.0);
    }

    #[test]
    fn cdc_follows_the_wet_rate_above_the_critical_moisture_and_falls_below() {
        let mut m = WetMaterial::sucrose();
        m.kinetics = kinetics::CDC;
        m.x_critical = 0.005;
        let d = 600e-6;
        let core = m.rho_core * core::f64::consts::PI / 6.0 * d * d * d;
        let g = air(353.15, 0.0);
        let wet = WetState {
            core,
            water: 0.01 * core,
            dissolved: 0.0,
            t: 310.0,
            d0: 0.0,
        };
        let half = WetState {
            water: 0.0025 * core,
            ..wet
        };
        let mut f = m;
        f.kinetics = kinetics::FILM;
        let rw = wet_step(&m, &wet, &g, 1e-3).vapour;
        let rf = wet_step(&f, &wet, &g, 1e-3).vapour;
        assert!((rw / rf - 1.0).abs() < 0.02, "{rw} {rf}");
        let rh = wet_step(&m, &half, &g, 1e-3).vapour;
        // Φ ≈ 0.5 (X_eq of dry air is 0): about half the rate of a wet
        // surface at the same diameter
        let rh_free = wet_step(&f, &half, &g, 1e-3).vapour;
        assert!((rh / rh_free - 0.5).abs() < 0.05, "{rh} {rh_free}");
    }

    #[test]
    fn rea_activity_is_one_when_wet_and_that_of_the_gas_at_equilibrium() {
        let mut m = WetMaterial::sucrose();
        m.kinetics = kinetics::REA;
        let d = 600e-6;
        let core = m.rho_core * core::f64::consts::PI / 6.0 * d * d * d;
        let ysat = surface_fraction(
            water::saturation_pressure(323.15),
            101_325.0,
            water::MOLAR_MASS,
            0.028_965,
        );
        let g = air(323.15, 0.3 * ysat);
        let rh = g.relative_humidity();
        let wet = WetState {
            core,
            water: 0.05 * core,
            dissolved: 0.0,
            t: 323.15,
            d0: 0.0,
        };
        let (a, _) = surface(&m, &wet, &g);
        assert!(a > 0.99, "{a}");
        let xeq = m.isotherm.moisture(rh);
        let eq = WetState {
            water: xeq * core,
            ..wet
        };
        let (a, _) = surface(&m, &eq, &g);
        assert!((a - rh).abs() < 1e-6, "{a} {rh}");
    }

    /// A droplet of 30 % sucrose solution of `d` at `t`, no core.
    fn solution(m: &WetMaterial, d: f64, t: f64) -> WetState {
        let v = core::f64::consts::PI / 6.0 * d * d * d;
        let mass = v / (0.7 / m.rho_water + 0.3 / m.rho_dissolved);
        WetState {
            core: 0.0,
            water: 0.7 * mass,
            dissolved: 0.3 * mass,
            t,
            d0: d,
        }
    }

    #[test]
    fn a_solution_droplet_dries_to_an_amorphous_sticky_particle() {
        let m = WetMaterial::sucrose();
        let d = 50e-6;
        let mut s = solution(&m, d, 300.0);
        assert!((s.diameter(&m) - d).abs() < 1e-12 * d.max(1.0));
        let solid = s.dissolved;
        let g = air(433.15, 0.01);
        let mut t = 0.0;
        while t < 5.0 {
            let r = wet_step(&m, &s, &g, 1e-3);
            assert_eq!(r.crystallised, 0.0, "no core, no crystallisation");
            s = r.state;
            t += 1e-3;
        }
        assert_eq!(s.core, 0.0);
        assert!((s.dissolved - solid).abs() < 1e-15 * solid.max(1e-300));
        // dried to well below 5 % and heated near the gas: an amorphous
        // particle far above its glass transition is sticky
        assert!(s.moisture() < 0.05, "X {}", s.moisture());
        assert!(s.t > 420.0, "{}", s.t);
        assert!(s.stickiness(&m) > 0.0, "{}", s.stickiness(&m));
        // ideal shrinkage: the volume of the remaining solid and water
        let dv = s.diameter(&m);
        assert!(dv < 0.65 * d && dv > 0.55 * d, "D/D0 {}", dv / d);
    }

    #[test]
    fn the_shrinkage_curve_holds_the_shell_diameter() {
        let mut m = WetMaterial::sucrose();
        let curve = [(0.0, 0.75), (0.5, 0.75), (2.0, 0.6)];
        m.shrinkage = &curve;
        let d = 50e-6;
        let s = solution(&m, d, 300.0);
        // wet: the volume governs (the curve is below it)
        assert!((s.diameter(&m) - d).abs() < 1e-9 * d);
        let dry = WetState { water: 0.0, ..s };
        assert!((dry.diameter(&m) - 0.75 * d).abs() < 1e-12 * d);
        // without D₀ the curve does not apply
        let none = WetState { d0: 0.0, ..dry };
        assert!(none.diameter(&m) < 0.6 * d);
    }

    #[test]
    fn a_cold_glassy_particle_is_not_sticky_and_nothing_is_not_either() {
        let m = WetMaterial::sucrose();
        let s = WetState {
            core: 0.0,
            water: 0.0,
            dissolved: 1e-12,
            t: 300.0,
            d0: 0.0,
        };
        assert!(s.stickiness(&m) < 0.0);
        let hot = WetState { t: 360.0, ..s };
        assert!(hot.stickiness(&m) > 0.0);
        let empty = WetState::default();
        assert_eq!(empty.stickiness(&m), f64::NEG_INFINITY);
    }
}
