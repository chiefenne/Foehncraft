//! Kernel of a converting solid fuel particle (step 35, BFB-5, D462): one
//! body that the single-particle tool (`foehn fuel particle`), the bed model
//! (BFB-6) and the fuel parcels (BFB-7) share. `no_std`, allocation-free,
//! fixed loop bounds and fixed summation orders, so a GPU thread computes
//! the same bits as the CPU (D93, D467).
//!
//! **State** (per particle, [`ParticleState`]): the masses of moisture
//! (liquid water), of up to [`MAX_FRACTIONS`] volatile fractions, of char
//! and of ash, the carbon burnt so far, one uniform temperature (Biot number
//! small; thick particles are BFB-8b) and three reference values: the
//! diameter, the volatiles and the total mass at the start.
//!
//! **Fuel** ([`FuelSpec`], shared by all particles of a fuel): the gas
//! species the particle exchanges (NASA-7 data; the first five slots are
//! H₂O, O₂, CO, CO₂ and H₂, see [`slot`]), the formation enthalpies and
//! specific heats of the constituents, and the rate laws.
//!
//! # Processes
//!
//! - **Drying** ([`drying`]): `thermal`, the heat-transfer limit: no water
//!   leaves below the evaporation temperature T_e; at T_e the temperature
//!   holds and the net heat evaporates the water. `kinetic`: a first-order
//!   Arrhenius rate k_w(T) m_w. `diffusion`: below T_e the wet surface
//!   evaporates by mass transfer as a droplet does (the vapour pressure of
//!   water at the particle temperature, Spalding's B_M and Ranz and
//!   Marshall's Sherwood number, [`crate::evaporation`]), at T_e it boils
//!   as in `thermal`. No condensation onto the particle.
//! - **Devolatilisation**: each fraction decomposes by one route (a single
//!   first-order step) or two competing routes (Kobayashi, Howard & Sarofim
//!   1977), r = 1, 2: dm/dt = −(k₁ + k₂) m, k_r = A_r exp(−E_r/(R T)).
//!   Route r turns its share of the decomposed mass into the gas species
//!   of its yields and into char (its char yield); several fractions with
//!   their own rates are parallel independent reactions (a discrete
//!   distribution of activation energies).
//! - **Char** (pure carbon): oxidation, and optionally gasification by CO₂
//!   and H₂O, each with the external diffusion of its reactant and the
//!   apparent surface kinetics in series (Baum & Street 1971; Field 1969):
//!   the molar flux of the reactant per external surface is
//!   N = X_∞ / (1/g_d + 1/g_k), g_d = Sh D c_f/d (c_f = p/(R T_f), T_f the
//!   film temperature) and g_k = ν k_c(T) p/M_C, with k_c = A exp(−E/(R T))
//!   the carbon mass flux per surface and partial pressure (kg/(m² s Pa))
//!   and ν the moles of reactant per mole of carbon. Oxidation gives CO and
//!   CO₂ in the molar ratio CO/CO₂ = A_r exp(−E_r/(R T)) (Arthur 1951),
//!   C + (1 − f/2) O₂ → f CO + (1 − f) CO₂ with f = r/(1 + r);
//!   gasification C + CO₂ → 2 CO and C + H₂O → CO + H₂. The reactions do
//!   not share the film (each sees the free-stream mole fraction of its
//!   own reactant); no Stefan flow.
//! - **Size**: d³ = d₀³ [1 + (S³ − 1) X_v] (m_s/(m_s + B))^α, with X_v the
//!   share of the volatiles released, S the swelling factor (the diameter
//!   ratio after full devolatilisation), m_s the solids (volatiles, char,
//!   ash), B the carbon burnt and α the burning mode: 0 constant size (the
//!   density falls, kinetic regime), 1 constant density (a shrinking
//!   sphere, diffusion regime). Moisture leaves the pores: no change.
//!
//! # Energy
//!
//! The particle's enthalpy is absolute: H = Σ_i m_i (h_f,i + c_i (T − T₀)),
//! T₀ = 298.15 K, with the formation enthalpies of the constituents (liquid
//! water, each volatile fraction, char, ash) that the caller derives from
//! the heating value and the ultimate analysis of the fuel (`foehn fuel
//! particle` does). The exchanged gas carries the NASA-7 enthalpy of its
//! species at the particle temperature; the latent heat of the moisture and
//! every reaction heat follow from these enthalpies and are not given
//! separately (D92: booked once, as enthalpy flows). The balance of the
//! particle is
//!
//! C dT/dt = h A (T_g − T) + ε π d² (G/4 − σ T⁴) − Σ_p r_p Δh_p(T),
//!
//! with h A = π d k_g Nu (Ranz and Marshall), G the incident radiation
//! (4σT_r⁴ in black surroundings at T_r) and Δh_p the enthalpy of the
//! products of process p less that of its solid (and gaseous) reactants at
//! T, per kilogram.
//!
//! # Integration
//!
//! Over a call the gas state is frozen. The interval is split into internal
//! steps (at most `max_inner`) so that each process changes by at most
//! `tol` of the particle's reference mass and the temperature by at most
//! `tol` of itself. Each internal step is a predictor and a corrector:
//!
//! - devolatilisation and kinetic drying: m₁ = m₀ exp(−∫k dt) with the
//!   integral by three-point Gauss–Legendre along the temperature path of
//!   the step (exact for an isothermal particle; a prescribed temperature
//!   ramp is followed exactly);
//! - char: Heun's method in q = m_c^γ, γ = 1 − 2α/3, the variable that
//!   falls linearly at the end of the burnout (kinetic limit), so the
//!   burnout time is found exactly once the predictor crosses zero;
//! - temperature: the exact solution of the balance linearised about the
//!   mid-point of the step (exponential relaxation, exact for an inert
//!   particle), with the evaporation plateau located exactly (`thermal`,
//!   `diffusion`).
//!
//! Every internal step closes mass and energy to rounding: the heat the
//! particle takes from the gas is the change of its absolute enthalpy plus
//! the enthalpy its exchanged gas carries, less the radiation it absorbs
//! (the linearised integral). The result carries the exchanged masses per
//! gas slot and the three energy flows, so that the caller books the same
//! amounts on the gas and on the radiation (D88, D119).

use crate::evaporation::{surface_fraction, water};
use crate::particle::nusselt;
use crate::species::{R, Species};
use foehncraft_core::Real;

/// Most gas species a fuel exchanges.
pub const MAX_GAS: usize = 12;
/// Most volatile fractions of a fuel.
pub const MAX_FRACTIONS: usize = 6;
/// Most routes of one fraction (competing reactions).
pub const MAX_ROUTES: usize = 2;
/// The reference temperature of the formation enthalpies (K).
pub const T_REF: f64 = 298.15;
/// The Stefan–Boltzmann constant (W/(m² K⁴)), CODATA 2018.
pub const SIGMA: f64 = 5.670_374_419e-8;

/// The fixed gas slots of [`FuelSpec::gas`]: the species of the moisture
/// and of the char reactions. Further slots hold the volatile species.
pub mod slot {
    /// Water vapour (moisture, gasification by steam).
    pub const H2O: usize = 0;
    /// Oxygen.
    pub const O2: usize = 1;
    /// Carbon monoxide.
    pub const CO: usize = 2;
    /// Carbon dioxide.
    pub const CO2: usize = 3;
    /// Hydrogen (gasification by steam).
    pub const H2: usize = 4;
    /// The number of fixed slots.
    pub const FIXED: usize = 5;
}

/// The drying models.
pub mod drying {
    /// Heat-transfer limit at the evaporation temperature.
    pub const THERMAL: u32 = 1;
    /// First-order Arrhenius rate.
    pub const KINETIC: u32 = 2;
    /// Mass transfer from a wet surface below the evaporation
    /// temperature, heat-transfer limit at it.
    pub const DIFFUSION: u32 = 3;
}

/// The char reactions of [`StepResult::char_burnt`].
pub mod reaction {
    /// C + (1 − f/2) O₂ → f CO + (1 − f) CO₂.
    pub const OXIDATION: usize = 0;
    /// C + CO₂ → 2 CO.
    pub const CO2: usize = 1;
    /// C + H₂O → CO + H₂.
    pub const H2O: usize = 2;
}

/// An Arrhenius law k = A exp(−E/(R T)); A = 0 switches it off.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Arrhenius {
    /// Pre-exponential factor A (unit of k).
    pub a: f64,
    /// Activation energy E (J/mol).
    pub e: f64,
}

impl Arrhenius {
    /// k at `t` (K).
    #[inline(always)]
    pub fn at(&self, t: f64) -> f64 {
        if self.a == 0.0 {
            0.0
        } else {
            self.a * (-self.e / (R * t)).exp_of()
        }
    }
}

/// One route of a volatile fraction.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Route {
    /// Its rate (1/s).
    pub rate: Arrhenius,
    /// Char formed per kilogram decomposed (kg/kg).
    pub char_yield: f64,
    /// Gas formed per kilogram decomposed, by slot (kg/kg); with the char
    /// yield it sums to 1.
    pub gas: [f64; MAX_GAS],
}

/// One volatile fraction.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Fraction {
    /// Its routes; `n_routes` are used.
    pub routes: [Route; MAX_ROUTES],
    /// 1 (single step) or 2 (competing).
    pub n_routes: u32,
    /// Formation enthalpy of the fraction at 298.15 K (J/kg).
    pub formation: f64,
}

/// The fuel: what every particle of it shares.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FuelSpec {
    /// The gas species, by slot ([`slot`]); `n_gas` are used.
    pub gas: [Species; MAX_GAS],
    /// The number of gas slots used (at least [`slot::FIXED`]).
    pub n_gas: u32,
    /// The molar mass of carbon (kg/mol), that of the caller's element
    /// table, so that the carbon closes exactly.
    pub carbon_molar_mass: f64,
    /// The volatile fractions; `n_fractions` are used.
    pub fractions: [Fraction; MAX_FRACTIONS],
    /// The number of volatile fractions.
    pub n_fractions: u32,
    /// Formation enthalpy of the moisture (liquid water) at 298.15 K
    /// (J/kg).
    pub water_formation: f64,
    /// Formation enthalpy of the char at 298.15 K (J/kg; 0 for graphite).
    pub char_formation: f64,
    /// Formation enthalpy of the ash at 298.15 K (J/kg).
    pub ash_formation: f64,
    /// Specific heat of the moisture (J/(kg K)).
    pub cp_water: f64,
    /// Specific heat of the volatile fractions (J/(kg K)).
    pub cp_volatiles: f64,
    /// Specific heat of the char (J/(kg K)).
    pub cp_char: f64,
    /// Specific heat of the ash (J/(kg K)).
    pub cp_ash: f64,
    /// The drying model ([`drying`]).
    pub drying_model: u32,
    /// The evaporation temperature of `thermal` and `diffusion` (K).
    pub evaporation_temperature: f64,
    /// The rate of `kinetic` drying (1/s).
    pub drying_rate: Arrhenius,
    /// Apparent oxidation kinetics, carbon per external surface and O₂
    /// partial pressure (kg/(m² s Pa)).
    pub oxidation: Arrhenius,
    /// The molar ratio CO/CO₂ of the oxidation (A dimensionless).
    pub co_co2: Arrhenius,
    /// Gasification by CO₂ (kg/(m² s Pa)); A = 0: off.
    pub gasification_co2: Arrhenius,
    /// Gasification by H₂O (kg/(m² s Pa)); A = 0: off.
    pub gasification_h2o: Arrhenius,
    /// Emissivity of the particle surface.
    pub emissivity: f64,
    /// The swelling factor S: diameter after full devolatilisation over
    /// that before.
    pub swelling: f64,
    /// The burning mode α (0 constant size … 1 constant density).
    pub burning_mode: f64,
}

/// The state of one particle.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ParticleState {
    /// Moisture (kg).
    pub water: f64,
    /// Volatile fractions (kg).
    pub volatiles: [f64; MAX_FRACTIONS],
    /// Char (kg).
    pub char: f64,
    /// Ash (kg).
    pub ash: f64,
    /// Carbon burnt so far by the char reactions (kg).
    pub burnt: f64,
    /// Temperature (K).
    pub t: f64,
    /// Diameter at the start (m).
    pub d_ref: f64,
    /// Volatiles at the start (kg).
    pub v_ref: f64,
    /// Total mass at the start (kg).
    pub m_ref: f64,
}

impl ParticleState {
    /// A fresh particle: `t` (K), diameter `d` (m), the masses (kg).
    pub fn new(
        t: f64,
        d: f64,
        water: f64,
        volatiles: [f64; MAX_FRACTIONS],
        char: f64,
        ash: f64,
    ) -> Self {
        let mut v = 0.0;
        let mut k = 0;
        while k < MAX_FRACTIONS {
            v += volatiles[k];
            k += 1;
        }
        ParticleState {
            water,
            volatiles,
            char,
            ash,
            burnt: 0.0,
            t,
            d_ref: d,
            v_ref: v,
            m_ref: water + v + char + ash,
        }
    }

    /// The volatiles left (kg).
    #[inline]
    pub fn volatiles_left(&self) -> f64 {
        let mut v = 0.0;
        let mut k = 0;
        while k < MAX_FRACTIONS {
            v += self.volatiles[k];
            k += 1;
        }
        v
    }

    /// The total mass (kg).
    #[inline]
    pub fn mass(&self) -> f64 {
        self.water + self.volatiles_left() + self.char + self.ash
    }
}

/// The gas at the particle, frozen over a call.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct GasState {
    /// Temperature (K).
    pub t: f64,
    /// Absolute pressure (Pa).
    pub p: f64,
    /// Density (kg/m³).
    pub rho: f64,
    /// Dynamic viscosity (Pa s).
    pub mu: f64,
    /// Thermal conductivity (W/(m K)).
    pub k: f64,
    /// Specific heat (J/(kg K)).
    pub cp: f64,
    /// Mean molar mass (kg/mol).
    pub molar_mass: f64,
    /// Mole fractions of O₂, CO₂ and H₂O.
    pub x: [f64; 3],
    /// Diffusion coefficients of O₂, CO₂ and H₂O in the gas (m²/s).
    pub diffusivity: [f64; 3],
    /// The speed of the gas relative to the particle (m/s).
    pub slip: f64,
    /// Incident radiation G = ∫ I dΩ (W/m²); 4σT_r⁴ in black surroundings
    /// at T_r.
    pub incident: f64,
}

/// The options of a call.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepOptions {
    /// The interval (s).
    pub dt: f64,
    /// The largest change per internal step: of a process, as a share of
    /// the reference mass; of the temperature, as a share of itself.
    pub tol: f64,
    /// Most internal steps; the last one takes the rest of the interval.
    pub max_inner: u32,
    /// Prescribed temperature: the particle follows a straight line from
    /// its temperature to `t_end` over the interval instead of its heat
    /// balance (a thermogravimetric ramp, a bed at a preset temperature);
    /// [`StepResult::heat`] is then the heat it needs.
    pub prescribed: bool,
    /// The temperature at the end of the interval when `prescribed` (K).
    pub t_end: f64,
}

/// The result of [`step`].
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct StepResult {
    /// The state at the end of the interval.
    pub state: ParticleState,
    /// Gas given to the gas phase over the interval, by slot (kg;
    /// negative: taken from it).
    pub gas: [f64; MAX_GAS],
    /// Heat from the gas into the particle by convection (J); the heat
    /// needed when the temperature is prescribed.
    pub heat: f64,
    /// Radiation absorbed less radiation emitted (J); 0 when the
    /// temperature is prescribed.
    pub radiation: f64,
    /// The enthalpy the exchanged gas carries into the gas phase (J),
    /// Σ_j m_j h_j(T) at the particle temperature.
    pub enthalpy: f64,
    /// Water evaporated (kg).
    pub evaporated: f64,
    /// Volatile matter decomposed (kg).
    pub devolatilised: f64,
    /// Char formed by the competing routes (kg).
    pub char_formed: f64,
    /// Carbon taken by each char reaction ([`reaction`]) (kg).
    pub char_burnt: [f64; 3],
    /// Internal steps taken.
    pub inner: u32,
    /// 1 when `max_inner` cut the interval short of the tolerance.
    pub capped: u32,
}

/// The diameter of the particle (m).
#[inline]
pub fn diameter(f: &FuelSpec, s: &ParticleState) -> f64 {
    let v = s.volatiles_left();
    let xv = if s.v_ref > 0.0 {
        (1.0 - v / s.v_ref).max_of(0.0).min_of(1.0)
    } else {
        0.0
    };
    let sw = f.swelling;
    let sv = 1.0 + (sw * sw * sw - 1.0) * xv;
    let solid = v + s.char + s.ash;
    let sc = if f.burning_mode > 0.0 && s.burnt > 0.0 {
        if solid > 0.0 {
            (f.burning_mode * (solid / (solid + s.burnt)).ln_of()).exp_of()
        } else {
            0.0
        }
    } else {
        1.0
    };
    let x = sv * sc;
    if x > 0.0 {
        s.d_ref * (x.ln_of() / 3.0).exp_of()
    } else {
        0.0
    }
}

/// The absolute enthalpy of the particle at `t` (J).
#[inline]
pub fn enthalpy(f: &FuelSpec, s: &ParticleState, t: f64) -> f64 {
    let dt = t - T_REF;
    let mut h = s.water * (f.water_formation + f.cp_water * dt);
    let mut k = 0;
    while k < f.n_fractions as usize {
        h += s.volatiles[k] * (f.fractions[k].formation + f.cp_volatiles * dt);
        k += 1;
    }
    h + s.char * (f.char_formation + f.cp_char * dt) + s.ash * (f.ash_formation + f.cp_ash * dt)
}

/// The heat capacity of the particle (J/K).
#[inline]
pub fn heat_capacity(f: &FuelSpec, s: &ParticleState) -> f64 {
    s.water * f.cp_water
        + s.volatiles_left() * f.cp_volatiles
        + s.char * f.cp_char
        + s.ash * f.cp_ash
}

/// The specific enthalpy of gas slot `j` at `t` (J/kg).
#[inline(always)]
pub fn gas_enthalpy(f: &FuelSpec, j: usize, t: f64) -> f64 {
    let s = &f.gas[j];
    R * t * s.h_over_rt(t) / s.molar_mass
}

/// The CO share f of the carbon the oxidation takes at `t`.
#[inline]
pub fn co_share(f: &FuelSpec, t: f64) -> f64 {
    let r = f.co_co2.at(t);
    r / (1.0 + r)
}

/// The enthalpies of the gas slots at one temperature.
#[derive(Clone, Copy)]
struct GasH {
    h: [f64; MAX_GAS],
}

impl GasH {
    #[inline]
    fn at(f: &FuelSpec, t: f64) -> Self {
        let mut h = [0.0; MAX_GAS];
        let mut j = 0;
        while j < f.n_gas as usize {
            h[j] = gas_enthalpy(f, j, t);
            j += 1;
        }
        GasH { h }
    }
}

/// The reaction enthalpy of each process at `t` (J per kg of the solid
/// that reacts; > 0 endothermic).
#[derive(Clone, Copy)]
struct ProcessHeats {
    water: f64,
    route: [[f64; MAX_ROUTES]; MAX_FRACTIONS],
    char: [f64; 3],
}

#[inline]
fn process_heats(f: &FuelSpec, t: f64, g: &GasH) -> ProcessHeats {
    let dt = t - T_REF;
    let h_c = f.char_formation + f.cp_char * dt;
    let mut route = [[0.0; MAX_ROUTES]; MAX_FRACTIONS];
    let mut k = 0;
    while k < f.n_fractions as usize {
        let fr = &f.fractions[k];
        let h_v = fr.formation + f.cp_volatiles * dt;
        let mut r = 0;
        while r < fr.n_routes as usize {
            let ro = &fr.routes[r];
            let mut hp = ro.char_yield * h_c;
            let mut j = 0;
            while j < f.n_gas as usize {
                hp += ro.gas[j] * g.h[j];
                j += 1;
            }
            route[k][r] = hp - h_v;
            r += 1;
        }
        k += 1;
    }
    // per mole of carbon, then per kg
    let mc = f.carbon_molar_mass;
    let hm = |j: usize| g.h[j] * f.gas[j].molar_mass;
    let fco = co_share(f, t);
    let ox = (fco * hm(slot::CO) + (1.0 - fco) * hm(slot::CO2) - (1.0 - 0.5 * fco) * hm(slot::O2))
        / mc
        - h_c;
    let co2 = (2.0 * hm(slot::CO) - hm(slot::CO2)) / mc - h_c;
    let h2o = (hm(slot::CO) + hm(slot::H2) - hm(slot::H2O)) / mc - h_c;
    ProcessHeats {
        water: g.h[slot::H2O] - (f.water_formation + f.cp_water * dt),
        route,
        char: [ox, co2, h2o],
    }
}

/// The heat and mass transfer of the particle at `t` with diameter `d`.
#[derive(Clone, Copy)]
struct Transfer {
    /// h A (W/K).
    ha: f64,
    /// ε π d² (m²).
    ea: f64,
    /// Sherwood numbers of O₂, CO₂ and H₂O.
    sh: [f64; 3],
}

#[inline]
fn transfer(f: &FuelSpec, g: &GasState, d: f64) -> Transfer {
    let re = if g.mu > 0.0 {
        g.rho * g.slip.abs() * d / g.mu
    } else {
        0.0
    };
    let pr = g.mu * g.cp / g.k;
    let nu = nusselt(re, pr);
    let mut sh = [2.0; 3];
    let mut i = 0;
    while i < 3 {
        let dd = g.diffusivity[i];
        if dd > 0.0 && g.rho > 0.0 {
            sh[i] = nusselt(re, g.mu / (g.rho * dd));
        }
        i += 1;
    }
    Transfer {
        ha: core::f64::consts::PI * d * g.k * nu,
        ea: f.emissivity * core::f64::consts::PI * d * d,
        sh,
    }
}

/// The rates of the processes in one state at one temperature.
#[derive(Clone, Copy)]
struct Rates {
    /// Σ_r k_r of each fraction (1/s).
    k: [f64; MAX_FRACTIONS],
    /// k_r of each route (1/s).
    kr: [[f64; MAX_ROUTES]; MAX_FRACTIONS],
    /// Water evaporating by `kinetic` or `diffusion` (kg/s).
    water: f64,
    /// Carbon taken by each char reaction (kg/s).
    char: [f64; 3],
    /// dq/dt of the char variable q = m_c^γ.
    dq: f64,
    /// Convection + radiation into the particle (W).
    heat: f64,
    /// −d(heat)/dT (W/K).
    b: f64,
    /// The radiation part of `heat` (W) and its −d/dT (W/K).
    rad: f64,
    rad_b: f64,
}

#[inline]
fn gamma(f: &FuelSpec) -> f64 {
    1.0 - 2.0 * f.burning_mode.max_of(0.0).min_of(1.0) / 3.0
}

#[inline]
fn pow(x: f64, e: f64) -> f64 {
    if x > 0.0 {
        (e * x.ln_of()).exp_of()
    } else {
        0.0
    }
}

fn rates(f: &FuelSpec, g: &GasState, s: &ParticleState, t: f64) -> Rates {
    let d = diameter(f, s);
    let tr = transfer(f, g, d);
    let mut k = [0.0; MAX_FRACTIONS];
    let mut kr = [[0.0; MAX_ROUTES]; MAX_FRACTIONS];
    let mut i = 0;
    while i < f.n_fractions as usize {
        let fr = &f.fractions[i];
        let mut r = 0;
        while r < fr.n_routes as usize {
            kr[i][r] = fr.routes[r].rate.at(t);
            k[i] += kr[i][r];
            r += 1;
        }
        i += 1;
    }
    // drying below the plateau
    let water = if s.water > 0.0 {
        match f.drying_model {
            drying::KINETIC => f.drying_rate.at(t) * s.water,
            drying::DIFFUSION if t < f.evaporation_temperature => {
                let xw = g.x[2].max_of(0.0).min_of(0.999_999);
                let m_dry = ((g.molar_mass - xw * water::MOLAR_MASS) / (1.0 - xw)).max_of(1e-3);
                let ys =
                    surface_fraction(water::saturation_pressure(t), g.p, water::MOLAR_MASS, m_dry)
                        .min_of(1.0 - 1e-9);
                let yg = xw * water::MOLAR_MASS / (xw * water::MOLAR_MASS + (1.0 - xw) * m_dry);
                let bm = (ys - yg) / (1.0 - ys);
                if bm > 0.0 {
                    core::f64::consts::PI
                        * d
                        * g.rho
                        * g.diffusivity[2]
                        * tr.sh[2]
                        * (1.0 + bm).ln_of()
                } else {
                    0.0
                }
            }
            _ => 0.0,
        }
    } else {
        0.0
    };
    // char: reactant flux per surface in series, then carbon
    let mut char = [0.0; 3];
    if s.char > 0.0 && d > 0.0 {
        let mc = f.carbon_molar_mass;
        let tf = 0.5 * (t + g.t);
        let cf = g.p / (R * tf);
        let area = core::f64::consts::PI * d * d;
        let fco = co_share(f, t);
        let laws = [f.oxidation, f.gasification_co2, f.gasification_h2o];
        let nus = [1.0 - 0.5 * fco, 1.0, 1.0];
        let xs = [g.x[0], g.x[1], g.x[2]];
        let mut j = 0;
        while j < 3 {
            let kc = laws[j].at(t);
            if kc > 0.0 && xs[j] > 0.0 {
                let gk = nus[j] * kc * g.p / mc;
                let inv_gd = if g.diffusivity[j] > 0.0 {
                    d / (tr.sh[j] * g.diffusivity[j] * cf)
                } else {
                    0.0
                };
                let n = xs[j] / (inv_gd + 1.0 / gk);
                char[j] = area * mc * n / nus[j];
            }
            j += 1;
        }
    }
    let ctot = char[0] + char[1] + char[2];
    let gm = gamma(f);
    let dq = if s.char > 0.0 {
        -gm * pow(s.char, gm - 1.0) * ctot
    } else {
        0.0
    };
    // heat
    let rad = tr.ea * (0.25 * g.incident - SIGMA * t * t * t * t);
    let rad_b = 4.0 * tr.ea * SIGMA * t * t * t;
    Rates {
        k,
        kr,
        water,
        char,
        dq,
        heat: tr.ha * (g.t - t) + rad,
        b: tr.ha + rad_b,
        rad,
        rad_b,
    }
}

/// Three-point Gauss–Legendre nodes and weights on [0, 1].
const GAUSS_X: [f64; 3] = [
    0.112_701_665_379_258_3, // (1 − √0.6)/2
    0.5,
    0.887_298_334_620_741_7, // (1 + √0.6)/2
];
const GAUSS_W: [f64; 3] = [5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0];

/// The decomposition of the fractions over a step of length `h` along the
/// straight temperature path t0 → t1: the mass of each route (kg).
fn devolatilise(
    f: &FuelSpec,
    s: &ParticleState,
    t0: f64,
    t1: f64,
    h: f64,
) -> [[f64; MAX_ROUTES]; MAX_FRACTIONS] {
    let mut out = [[0.0; MAX_ROUTES]; MAX_FRACTIONS];
    let mut kn = [[[0.0; MAX_ROUTES]; 3]; MAX_FRACTIONS];
    let mut ksum0 = [0.0; MAX_FRACTIONS];
    let mut i = 0;
    while i < f.n_fractions as usize {
        let fr = &f.fractions[i];
        let mut r = 0;
        while r < fr.n_routes as usize {
            ksum0[i] += fr.routes[r].rate.at(t0);
            let mut q = 0;
            while q < 3 {
                kn[i][q][r] = fr.routes[r].rate.at(t0 + (t1 - t0) * GAUSS_X[q]);
                q += 1;
            }
            r += 1;
        }
        i += 1;
    }
    let mut i = 0;
    while i < f.n_fractions as usize {
        let m0 = s.volatiles[i];
        let nr = f.fractions[i].n_routes as usize;
        if m0 > 0.0 {
            let mut integral = 0.0;
            let mut ks = [0.0; 3];
            let mut q = 0;
            while q < 3 {
                let mut r = 0;
                while r < nr {
                    ks[q] += kn[i][q][r];
                    r += 1;
                }
                integral += GAUSS_W[q] * ks[q] * h;
                q += 1;
            }
            let dm = m0 * (1.0 - (-integral).exp_of());
            if nr == 1 {
                out[i][0] = dm;
            } else {
                // the route shares ∫k_r m dt / ∫Σk m dt, with m(t) from
                // the trapezoid of Σk up to each node (exact when
                // isothermal)
                let mut num = [0.0; MAX_ROUTES];
                let mut den = 0.0;
                let i0 = GAUSS_X[0] * h * 0.5 * (ksum0[i] + ks[0]);
                let mut q = 0;
                while q < 3 {
                    let iq = GAUSS_X[q] * h * 0.5 * (ksum0[i] + ks[q]);
                    let e = GAUSS_W[q] * (-(iq - i0)).exp_of();
                    let mut r = 0;
                    while r < nr {
                        num[r] += e * kn[i][q][r];
                        r += 1;
                    }
                    den += e * ks[q];
                    q += 1;
                }
                let mut r = 0;
                while r < nr {
                    out[i][r] = if den > 0.0 {
                        dm * num[r] / den
                    } else {
                        dm / nr as f64
                    };
                    r += 1;
                }
            }
        }
        i += 1;
    }
    out
}

/// ∫ k_w dt of kinetic drying along t0 → t1 over `h`.
#[inline]
fn drying_integral(f: &FuelSpec, t0: f64, t1: f64, h: f64) -> f64 {
    let mut s = 0.0;
    let mut q = 0;
    while q < 3 {
        s += GAUSS_W[q] * f.drying_rate.at(t0 + (t1 - t0) * GAUSS_X[q]);
        q += 1;
    }
    s * h
}

/// The char over a step: Heun in q = m_c^γ from the slopes `dq0` (and
/// `dq1` at the predicted end, `None` for the predictor); returns the
/// carbon taken and the char left (kg). The char left is kept as it is
/// computed, not as m_c,0 minus the carbon taken: near the burnout that
/// difference would round a small rest to zero.
#[inline]
fn burn(f: &FuelSpec, m0: f64, dq0: f64, dq1: Option<f64>, h: f64) -> (f64, f64) {
    let burning = m0 > 0.0 && dq0 < 0.0;
    if !burning {
        return (0.0, m0.max_of(0.0));
    }
    let gm = gamma(f);
    let q0 = pow(m0, gm);
    let qp = q0 + h * dq0;
    if qp <= 1e-12 * q0 {
        // burnt out inside the step (the tail is linear in q); a predictor
        // that ends at zero within rounding is a burnout too
        return (m0, 0.0);
    }
    let q1 = match dq1 {
        Some(d1) => q0 + 0.5 * h * (dq0 + d1),
        None => qp,
    };
    if q1 <= 0.0 {
        return (m0, 0.0);
    }
    let m1 = pow(q1, 1.0 / gm).min_of(m0);
    (m0 - m1, m1)
}

/// The temperature over a step from the balance linearised about `tm`:
/// C dT/dt = q_m − b (T − t_m) − s, with the evaporation plateau when
/// `plateau` holds (T_e, Δh_w, water available). Returns T at the end, the
/// water the plateau evaporates and ∫T dt.
#[allow(clippy::too_many_arguments)]
fn temperature(
    t0: f64,
    h: f64,
    c: f64,
    qm: f64,
    b: f64,
    tm: f64,
    s: f64,
    plateau: Option<(f64, f64, f64)>,
) -> (f64, f64, f64) {
    // one exponential piece from ta over the time τ: (T_end, ∫T dt)
    let piece = |ta: f64, tau: f64| -> (f64, f64) {
        if tau <= 0.0 {
            return (ta, 0.0);
        }
        if b > 0.0 && c > 0.0 {
            let teq = tm + (qm - s) / b;
            let x = b * tau / c;
            let e = (-x).exp_of();
            // 1 − e^(−x) accurately for small x
            let om = if x < 1e-5 {
                x * (1.0 - 0.5 * x)
            } else {
                1.0 - e
            };
            (teq + (ta - teq) * e, teq * tau + (ta - teq) * c / b * om)
        } else if c > 0.0 {
            let r = (qm - b * (ta - tm) - s) / c;
            (ta + r * tau, ta * tau + 0.5 * r * tau * tau)
        } else {
            (ta, ta * tau)
        }
    };
    let Some((te, dhw, mw)) = plateau else {
        let (t1, ti) = piece(t0, h);
        return (t1, 0.0, ti);
    };
    let mut evap = 0.0;
    let mut ta = t0;
    // a particle above T_e with water flashes to T_e
    if ta > te && c > 0.0 && dhw > 0.0 {
        let e = (c * (ta - te) / dhw).min_of(mw);
        evap += e;
        ta -= e * dhw / c;
        if ta < te {
            ta = te;
        }
    }
    let net = |t: f64| qm - b * (t - tm) - s;
    let mut time = 0.0;
    let mut tint = 0.0;
    if ta < te {
        // heat up to T_e?
        let reach = if net(te) <= 0.0 {
            None
        } else if b > 0.0 {
            let teq = tm + (qm - s) / b;
            Some(c / b * ((teq - ta) / (teq - te)).ln_of())
        } else {
            Some(c * (te - ta) / net(ta))
        };
        match reach {
            Some(tr) if tr < h => {
                let (_, ti) = piece(ta, tr);
                tint += ti;
                time = tr;
                ta = te;
            }
            _ => {
                let (t1, ti) = piece(ta, h);
                return (t1, evap, ti);
            }
        }
    }
    // at the plateau
    let left = h - time;
    let q = net(te);
    if q <= 0.0 || mw - evap <= 0.0 || dhw <= 0.0 {
        let (t1, ti) = piece(ta, left);
        return (t1, evap, tint + ti);
    }
    let rate = q / dhw;
    let tw = (mw - evap) / rate;
    if tw >= left {
        evap += rate * left;
        (te, evap, tint + te * left)
    } else {
        evap = mw;
        let (t1, ti) = piece(te, left - tw);
        (t1, evap, tint + te * tw + ti)
    }
}

/// The mass changes of one internal step.
#[derive(Clone, Copy, Default)]
struct Changes {
    water: f64,
    route: [[f64; MAX_ROUTES]; MAX_FRACTIONS],
    char: [f64; 3],
    /// The start char left after its reactions (`burn`); `None`: start
    /// char less the carbon taken.
    char_left: Option<f64>,
}

/// Applies `c` to `s` (temperature unchanged).
#[inline]
fn apply(f: &FuelSpec, s: &ParticleState, c: &Changes) -> ParticleState {
    let mut n = *s;
    n.water = (s.water - c.water).max_of(0.0);
    let mut formed = 0.0;
    let mut i = 0;
    while i < f.n_fractions as usize {
        let mut r = 0;
        while r < f.fractions[i].n_routes as usize {
            n.volatiles[i] -= c.route[i][r];
            formed += c.route[i][r] * f.fractions[i].routes[r].char_yield;
            r += 1;
        }
        if n.volatiles[i] < 0.0 {
            n.volatiles[i] = 0.0;
        }
        i += 1;
    }
    let burnt = c.char[0] + c.char[1] + c.char[2];
    n.char = match c.char_left {
        Some(left) => left + formed,
        None => (s.char - burnt).max_of(0.0) + formed,
    };
    n.burnt = s.burnt + burnt;
    n
}

/// The source term Σ_p r_p Δh_p over a step of length `h` (W): the mass
/// changes of `c` at the reaction enthalpies `ph`.
#[inline]
fn source(f: &FuelSpec, c: &Changes, ph: &ProcessHeats, h: f64, with_water: bool) -> f64 {
    let mut s = if with_water { c.water * ph.water } else { 0.0 };
    let mut i = 0;
    while i < f.n_fractions as usize {
        let mut r = 0;
        while r < f.fractions[i].n_routes as usize {
            s += c.route[i][r] * ph.route[i][r];
            r += 1;
        }
        i += 1;
    }
    s += c.char[0] * ph.char[0] + c.char[1] * ph.char[1] + c.char[2] * ph.char[2];
    s / h
}

/// Splits the carbon `total` over the reactions by the mean of their
/// rates.
#[inline]
fn split_char(total: f64, a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    let w = [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let sum = w[0] + w[1] + w[2];
    if sum > 0.0 {
        [total * w[0] / sum, total * w[1] / sum, total * w[2] / sum]
    } else {
        [0.0; 3]
    }
}

/// Whether the plateau of the evaporation applies.
#[inline]
fn plateau_model(f: &FuelSpec) -> bool {
    f.drying_model == drying::THERMAL || f.drying_model == drying::DIFFUSION
}

/// One internal step of length `h` from `s` (temperature `s.t`); `t_path`
/// is the prescribed temperature at its end. Returns the new state and the
/// mass changes.
fn inner(
    f: &FuelSpec,
    g: &GasState,
    s: &ParticleState,
    h: f64,
    t_path: Option<f64>,
    r0: &Rates,
) -> (ParticleState, Changes, f64, f64) {
    let t0 = s.t;
    let te = f.evaporation_temperature;
    let plateau = plateau_model(f) && s.water > 0.0;
    // ----- predictor: rates at the start
    let mut c = Changes::default();
    let mut k = 0;
    while k < f.n_fractions as usize {
        let m0 = s.volatiles[k];
        if m0 > 0.0 && r0.k[k] > 0.0 {
            let dm = m0 * (1.0 - (-r0.k[k] * h).exp_of());
            let mut r = 0;
            while r < f.fractions[k].n_routes as usize {
                c.route[k][r] = dm * r0.kr[k][r] / r0.k[k];
                r += 1;
            }
        }
        k += 1;
    }
    if f.drying_model == drying::KINETIC {
        c.water = s.water * (1.0 - (-f.drying_rate.at(t0) * h).exp_of());
    } else if f.drying_model == drying::DIFFUSION && t0 < te {
        c.water = (r0.water * h).min_of(s.water);
    }
    let (cb, left) = burn(f, s.char, r0.dq, None, h);
    c.char = split_char(cb, &r0.char, &r0.char);
    c.char_left = Some(left);
    let gh0 = GasH::at(f, t0);
    let ph0 = process_heats(f, t0, &gh0);
    let t1p = match t_path {
        Some(t1) => t1,
        None => {
            let cap = heat_capacity(f, s);
            let src = source(f, &c, &ph0, h, true);
            let pl = if plateau {
                Some((te, ph0.water, s.water - c.water))
            } else {
                None
            };
            temperature(t0, h, cap, r0.heat, r0.b, t0, src, pl).0
        }
    };
    let sp = {
        let mut n = apply(f, s, &c);
        n.t = t1p;
        n
    };
    let r1 = rates(f, g, &sp, t1p);
    // ----- corrector
    let mut c = Changes {
        route: devolatilise(f, s, t0, t1p, h),
        ..Changes::default()
    };
    if f.drying_model == drying::KINETIC {
        c.water = s.water * (1.0 - (-drying_integral(f, t0, t1p, h)).exp_of());
    } else if f.drying_model == drying::DIFFUSION && t0 < te && t1p < te {
        c.water = (0.5 * h * (r0.water + r1.water)).min_of(s.water);
    }
    let (cb, left) = burn(f, s.char, r0.dq, Some(r1.dq), h);
    c.char = split_char(cb, &r0.char, &r1.char);
    c.char_left = Some(left);
    let (t1, tint) = match t_path {
        Some(t1) => {
            // the prescribed thermal drying flashes at T_e
            if plateau && f.drying_model != drying::KINETIC && t1 >= te {
                c.water = s.water;
            }
            (t1, 0.5 * (t0 + t1) * h)
        }
        None => {
            // the balance linearised about the mid-point of the step
            let tm = 0.5 * (t0 + t1p);
            let mut sm = apply(f, s, &c);
            sm.water = 0.5 * (s.water + sm.water);
            let mut k = 0;
            while k < MAX_FRACTIONS {
                sm.volatiles[k] = 0.5 * (s.volatiles[k] + sm.volatiles[k]);
                k += 1;
            }
            sm.char = 0.5 * (s.char + sm.char);
            sm.burnt = 0.5 * (s.burnt + sm.burnt);
            let rm = rates(f, g, &sm, tm);
            let ghm = GasH::at(f, tm);
            let phm = process_heats(f, tm, &ghm);
            let cap = heat_capacity(f, &sm);
            let src = source(f, &c, &phm, h, true);
            let pl = if plateau {
                Some((
                    te,
                    process_heats(f, te, &GasH::at(f, te)).water,
                    s.water - c.water,
                ))
            } else {
                None
            };
            let (t1, ev, ti) = temperature(t0, h, cap, rm.heat, rm.b, tm, src, pl);
            c.water += ev;
            (t1, ti)
        }
    };
    if c.water > s.water {
        c.water = s.water;
    }
    let mut n = apply(f, s, &c);
    n.t = t1;
    (n, c, tint, 0.5 * (t0 + t1))
}

/// Advances one particle over `o.dt` in the frozen gas `g`.
pub fn step(f: &FuelSpec, g: &GasState, s0: &ParticleState, o: &StepOptions) -> StepResult {
    let mut res = StepResult {
        state: *s0,
        ..StepResult::default()
    };
    let mut s = *s0;
    let mut time = 0.0;
    let tol = o.tol.max_of(1e-6);
    let mref = s0.m_ref.max_of(1e-300);
    let gm = gamma(f);
    let qref = pow(mref, gm);
    let mut count: u32 = 0;
    while time < o.dt && count < o.max_inner.max(1) {
        let left = o.dt - time;
        let r0 = rates(f, g, &s, s.t);
        // the internal step
        let mut h = left;
        let mut k = 0;
        while k < f.n_fractions as usize {
            let rate = r0.k[k] * s.volatiles[k];
            if rate * h > tol * mref {
                h = tol * mref / rate;
            }
            k += 1;
        }
        if s.water > 0.0 {
            let rate = match f.drying_model {
                drying::KINETIC => f.drying_rate.at(s.t) * s.water,
                _ => r0.water,
            };
            if rate * h > tol * mref {
                h = tol * mref / rate;
            }
        }
        if s.char > 0.0 && -r0.dq * h > tol * qref {
            h = tol * qref / (-r0.dq);
        }
        let dtdt = if o.prescribed {
            (o.t_end - s0.t) / o.dt
        } else {
            let at_plateau =
                plateau_model(f) && s.water > 0.0 && s.t >= f.evaporation_temperature - 1e-9;
            if at_plateau {
                // the plateau evaporates at the net heat over Δh_w
                let te = f.evaporation_temperature;
                let dhw = process_heats(f, te, &GasH::at(f, te)).water;
                if dhw > 0.0 && r0.heat > 0.0 && (r0.heat / dhw) * h > tol * mref {
                    h = tol * mref * dhw / r0.heat;
                }
                0.0
            } else {
                let c = heat_capacity(f, &s);
                if c > 0.0 { r0.heat / c } else { 0.0 }
            }
        };
        if dtdt != 0.0 && dtdt.abs() * h > tol * s.t {
            h = tol * s.t / dtdt.abs();
        }
        if count + 1 >= o.max_inner.max(1) && h < left {
            h = left;
            res.capped = 1;
        }
        if h > left || left - h < 1e-12 * o.dt {
            h = left;
        }
        let t_path = if o.prescribed {
            Some(s0.t + (o.t_end - s0.t) * ((time + h) / o.dt).min_of(1.0))
        } else {
            None
        };
        let (n, c, tint, tx) = inner(f, g, &s, h, t_path, &r0);
        // ----- the exchange with the gas and its energy
        let gx = GasH::at(f, tx);
        let mut dg = [0.0; MAX_GAS];
        dg[slot::H2O] += c.water;
        let mut i = 0;
        while i < f.n_fractions as usize {
            let mut r = 0;
            while r < f.fractions[i].n_routes as usize {
                let ro = &f.fractions[i].routes[r];
                let mut j = 0;
                while j < f.n_gas as usize {
                    dg[j] += c.route[i][r] * ro.gas[j];
                    j += 1;
                }
                res.devolatilised += c.route[i][r];
                res.char_formed += c.route[i][r] * ro.char_yield;
                r += 1;
            }
            i += 1;
        }
        let mc = f.carbon_molar_mass;
        let w = |j: usize| f.gas[j].molar_mass;
        let fco = co_share(f, tx);
        let n_ox = c.char[reaction::OXIDATION] / mc;
        dg[slot::CO] += n_ox * fco * w(slot::CO);
        dg[slot::CO2] += n_ox * (1.0 - fco) * w(slot::CO2);
        dg[slot::O2] -= n_ox * (1.0 - 0.5 * fco) * w(slot::O2);
        let n_co2 = c.char[reaction::CO2] / mc;
        dg[slot::CO2] -= n_co2 * w(slot::CO2);
        dg[slot::CO] += 2.0 * n_co2 * w(slot::CO);
        let n_h2o = c.char[reaction::H2O] / mc;
        dg[slot::H2O] -= n_h2o * w(slot::H2O);
        dg[slot::CO] += n_h2o * w(slot::CO);
        dg[slot::H2] += n_h2o * w(slot::H2);
        let mut ent = 0.0;
        let mut j = 0;
        while j < f.n_gas as usize {
            ent += dg[j] * gx.h[j];
            res.gas[j] += dg[j];
            j += 1;
        }
        let dh = enthalpy(f, &n, n.t) - enthalpy(f, &s, s.t);
        let rad = if o.prescribed {
            0.0
        } else {
            // the linearised radiation integral about the mid-point
            let mut sm = n;
            sm.water = 0.5 * (s.water + n.water);
            let mut k = 0;
            while k < MAX_FRACTIONS {
                sm.volatiles[k] = 0.5 * (s.volatiles[k] + n.volatiles[k]);
                k += 1;
            }
            sm.char = 0.5 * (s.char + n.char);
            sm.burnt = 0.5 * (s.burnt + n.burnt);
            let rm = rates(f, g, &sm, tx);
            rm.rad * h - rm.rad_b * (tint - tx * h)
        };
        res.radiation += rad;
        res.heat += dh + ent - rad;
        res.enthalpy += ent;
        res.evaporated += c.water;
        res.char_burnt[0] += c.char[0];
        res.char_burnt[1] += c.char[1];
        res.char_burnt[2] += c.char[2];
        s = n;
        time += h;
        count += 1;
    }
    res.state = s;
    res.inner = count;
    res
}

#[cfg(test)]
mod tests {
    extern crate std;
    use super::*;
    use std::vec::Vec;

    /// A gas of constant c_p (J/(mol K)) with the formation enthalpy
    /// `hf` (J/mol): h/(R T) = a₁ + a₆/T.
    fn constant_cp(molar_mass: f64, cp: f64, hf: f64) -> Species {
        let a1 = cp / R;
        let a6 = hf / R - a1 * T_REF;
        let c = [a1, 0.0, 0.0, 0.0, 0.0, a6, 0.0];
        Species {
            molar_mass,
            t_range: [200.0, 1000.0, 6000.0],
            low: c,
            high: c,
            well_depth: 100.0,
            diameter: 3.5,
            dipole: 0.0,
            geometry: 2,
        }
    }

    const M_C: f64 = 12.0107e-3;
    const M_H: f64 = 1.00794e-3;
    const M_O: f64 = 15.9994e-3;
    /// Atoms (C, H, O) of the slots of [`spec`].
    const ATOMS: [[f64; 3]; 6] = [
        [0.0, 2.0, 1.0],
        [0.0, 0.0, 2.0],
        [1.0, 0.0, 1.0],
        [1.0, 0.0, 2.0],
        [0.0, 2.0, 0.0],
        [1.0, 4.0, 0.0],
    ];

    fn spec() -> FuelSpec {
        let mut gas = [constant_cp(0.028, 30.0, 0.0); MAX_GAS];
        let w = |a: &[f64; 3]| a[0] * M_C + a[1] * M_H + a[2] * M_O;
        gas[slot::H2O] = constant_cp(w(&ATOMS[0]), 36.0, -241_826.0);
        gas[slot::O2] = constant_cp(w(&ATOMS[1]), 33.0, 0.0);
        gas[slot::CO] = constant_cp(w(&ATOMS[2]), 31.0, -110_530.0);
        gas[slot::CO2] = constant_cp(w(&ATOMS[3]), 50.0, -393_510.0);
        gas[slot::H2] = constant_cp(w(&ATOMS[4]), 29.5, 0.0);
        gas[5] = constant_cp(w(&ATOMS[5]), 50.0, -74_870.0);
        FuelSpec {
            gas,
            n_gas: 6,
            carbon_molar_mass: M_C,
            fractions: [Fraction::default(); MAX_FRACTIONS],
            n_fractions: 0,
            water_formation: -285_830.0 / w(&ATOMS[0]),
            char_formation: 0.0,
            ash_formation: 0.0,
            cp_water: 4186.0,
            cp_volatiles: 1500.0,
            cp_char: 1000.0,
            cp_ash: 1000.0,
            drying_model: drying::THERMAL,
            evaporation_temperature: 373.15,
            drying_rate: Arrhenius::default(),
            oxidation: Arrhenius::default(),
            co_co2: Arrhenius {
                a: 2500.0,
                e: 51_800.0,
            },
            gasification_co2: Arrhenius::default(),
            gasification_h2o: Arrhenius::default(),
            emissivity: 0.0,
            swelling: 1.0,
            burning_mode: 1.0,
        }
    }

    fn hot_air(t: f64) -> GasState {
        GasState {
            t,
            p: 101_325.0,
            rho: 101_325.0 * 0.028_97 / (R * t),
            mu: 4.0e-5,
            k: 0.065,
            cp: 1140.0,
            molar_mass: 0.028_97,
            x: [0.21, 0.0, 0.0],
            diffusivity: [1.6e-4, 1.3e-4, 2.0e-4],
            slip: 0.0,
            incident: 0.0,
        }
    }

    fn opts(dt: f64) -> StepOptions {
        StepOptions {
            dt,
            tol: 0.02,
            max_inner: 10_000,
            prescribed: false,
            t_end: 0.0,
        }
    }

    fn sphere(d: f64, rho: f64) -> f64 {
        rho * core::f64::consts::PI * d * d * d / 6.0
    }

    #[test]
    fn an_inert_particle_heats_up_exactly() {
        let f = spec();
        let g = hot_air(1000.0);
        let d = 1e-3;
        let m = sphere(d, 600.0);
        let mut s = ParticleState::new(300.0, d, 0.0, [0.0; MAX_FRACTIONS], 0.0, m);
        let tau = m * f.cp_ash / (core::f64::consts::PI * d * g.k * 2.0);
        let mut worst: f64 = 0.0;
        for n in 1..=40 {
            s = step(&f, &g, &s, &opts(0.1 * tau)).state;
            let exact = 1000.0 - 700.0 * (-0.1 * n as f64).exp_of();
            worst = worst.max((s.t / exact - 1.0).abs());
        }
        assert!(worst < 1e-12, "{worst}");
    }

    #[test]
    fn thermal_drying_ends_at_the_heat_transfer_limit() {
        let f = spec();
        let g = hot_air(600.0);
        let d = 2e-3;
        let (mw, ma) = (0.3 * sphere(d, 800.0), 0.7 * sphere(d, 800.0));
        let mut s = ParticleState::new(300.0, d, mw, [0.0; MAX_FRACTIONS], 0.0, ma);
        let ha = core::f64::consts::PI * d * g.k * 2.0;
        let c = mw * f.cp_water + ma * f.cp_ash;
        let te = f.evaporation_temperature;
        let t_heat = c / ha * ((600.0 - 300.0) / (600.0 - te)).ln_of();
        let l = gas_enthalpy(&f, slot::H2O, te) - (f.water_formation + f.cp_water * (te - T_REF));
        let t_dry = t_heat + mw * l / (ha * (600.0 - te));
        let dt = t_dry / 400.0;
        let mut hist: Vec<(f64, f64, f64)> = Vec::new();
        let mut time = 0.0;
        while s.water > 0.0 {
            s = step(&f, &g, &s, &opts(dt)).state;
            time += dt;
            hist.push((time, s.water, s.t));
        }
        let n = hist.len();
        let (t1, w1, _) = hist[n - 2];
        let (_, w0, _) = hist[n - 3];
        let end = t1 + w1 / ((w0 - w1) / dt);
        assert!((end / t_dry - 1.0).abs() < 1e-6, "{end} {t_dry}");
        // the temperature holds at T_e on the plateau
        let (_, _, tp) = hist[n / 2];
        assert!((tp - te).abs() < 1e-9, "{tp}");
        // latent heat from the enthalpies: 2.27 MJ/kg at 373 K (2.257 measured)
        assert!((l / 2.257e6 - 1.0).abs() < 0.01, "{l}");
    }

    fn one_fraction(f: &mut FuelSpec, routes: &[(f64, f64, f64)]) {
        let mut fr = Fraction::default();
        for (r, (a, e, chi)) in routes.iter().enumerate() {
            let mut gas = [0.0; MAX_GAS];
            // CH4 0.3, CO 0.4, CO2 0.2, H2 0.1 of the gas
            let gy = 1.0 - chi;
            gas[5] = 0.3 * gy;
            gas[slot::CO] = 0.4 * gy;
            gas[slot::CO2] = 0.2 * gy;
            gas[slot::H2] = 0.1 * gy;
            fr.routes[r] = Route {
                rate: Arrhenius { a: *a, e: *e },
                char_yield: *chi,
                gas,
            };
        }
        fr.n_routes = routes.len() as u32;
        fr.formation = -2.0e6;
        f.fractions[f.n_fractions as usize] = fr;
        f.n_fractions += 1;
    }

    fn prescribed(dt: f64, t_end: f64) -> StepOptions {
        StepOptions {
            dt,
            tol: 0.02,
            max_inner: 10_000,
            prescribed: true,
            t_end,
        }
    }

    #[test]
    fn isothermal_devolatilisation_is_exponential() {
        let mut f = spec();
        one_fraction(&mut f, &[(1e5, 80e3, 0.0)]);
        let g = hot_air(800.0);
        let m0 = 1e-6;
        let mut v = [0.0; MAX_FRACTIONS];
        v[0] = m0;
        let mut s = ParticleState::new(800.0, 1e-3, 0.0, v, 0.0, 0.0);
        let k = 1e5 * (-80e3 / (R * 800.0)).exp_of();
        let mut worst: f64 = 0.0;
        for n in 1..=50 {
            s = step(&f, &g, &s, &prescribed(0.1 / k, 800.0)).state;
            let exact = m0 * (-0.1 * n as f64).exp_of();
            worst = worst.max((s.volatiles[0] / exact - 1.0).abs());
        }
        assert!(worst < 1e-8, "{worst}");
    }

    #[test]
    fn devolatilisation_follows_a_temperature_ramp() {
        let mut f = spec();
        let (a, e) = (1e8, 120e3);
        one_fraction(&mut f, &[(a, e, 0.0)]);
        let g = hot_air(800.0);
        let beta = 20.0;
        let mut v = [0.0; MAX_FRACTIONS];
        v[0] = 1.0;
        let mut s = ParticleState::new(400.0, 1e-3, 0.0, v, 0.0, 0.0);
        let dt = 0.5;
        // reference: ∫k dt by Simpson's rule on 20 000 intervals per step
        let k = |t: f64| a * (-e / (R * t)).exp_of();
        let mut integral = 0.0;
        let mut worst: f64 = 0.0;
        for n in 0..60 {
            let t0 = 400.0 + beta * dt * n as f64;
            s = step(&f, &g, &s, &prescribed(dt, t0 + beta * dt)).state;
            let m = 20_000;
            let hh = beta * dt / m as f64;
            let mut sum = k(t0) + k(t0 + beta * dt);
            for i in 1..m {
                sum += if i % 2 == 1 { 4.0 } else { 2.0 } * k(t0 + hh * i as f64);
            }
            integral += sum * hh / 3.0 / beta;
            let exact = (-integral).exp_of();
            worst = worst.max((s.volatiles[0] - exact).abs());
        }
        assert!(worst < 1e-5, "{worst}");
        assert!(s.volatiles[0] < 1e-3);
    }

    #[test]
    fn competing_routes_split_by_their_rates() {
        let mut f = spec();
        let (a1, e1, a2, e2) = (2e5, 104.6e3, 1.3e7, 167e3);
        one_fraction(&mut f, &[(a1, e1, 0.7), (a2, e2, 0.2)]);
        let g = hot_air(1100.0);
        let mut v = [0.0; MAX_FRACTIONS];
        v[0] = 1.0;
        let mut s = ParticleState::new(1100.0, 1e-3, 0.0, v, 0.0, 0.0);
        let (k1, k2) = (
            a1 * (-e1 / (R * 1100.0)).exp_of(),
            a2 * (-e2 / (R * 1100.0)).exp_of(),
        );
        let mut char = 0.0;
        for _ in 0..200 {
            let r = step(&f, &g, &s, &prescribed(0.5 / (k1 + k2), 1100.0));
            char += r.char_formed;
            s = r.state;
        }
        let exact = (0.7 * k1 + 0.2 * k2) / (k1 + k2);
        assert!((char - exact).abs() < 1e-12, "{char} {exact}");
        assert!((s.char - char).abs() < 1e-14);
    }

    fn char_particle(d: f64, rho: f64, t: f64) -> ParticleState {
        ParticleState::new(t, d, 0.0, [0.0; MAX_FRACTIONS], sphere(d, rho), 0.0)
    }

    fn burnout(
        f: &FuelSpec,
        g: &GasState,
        s0: ParticleState,
        dt: f64,
        tol: f64,
    ) -> (f64, Vec<(f64, f64, f64)>) {
        let mut s = s0;
        let mut time = 0.0;
        let mut hist = Vec::new();
        let mut o = prescribed(dt, s0.t);
        o.tol = tol;
        while s.char > 0.0 && time < 1e6 {
            let prev = s;
            s = step(f, g, &s, &o).state;
            time += dt;
            hist.push((time, s.char, diameter(f, &s)));
            if s.char == 0.0 {
                // locate the end inside the last interval
                return (time - dt + end_inside(f, g, &prev, dt), hist);
            }
        }
        (time, hist)
    }

    /// The time the char of `s` needs to burn out, found inside one
    /// interval of length `dt` by bisection on the kernel itself.
    fn end_inside(f: &FuelSpec, g: &GasState, s: &ParticleState, dt: f64) -> f64 {
        let (mut lo, mut hi) = (0.0, dt);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let mut o = prescribed(mid, s.t);
            o.tol = 1e-3;
            if step(f, g, s, &o).state.char > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    #[test]
    fn char_in_the_kinetic_limit_burns_out_on_time() {
        let mut f = spec();
        f.oxidation = Arrhenius { a: 1e-3, e: 80e3 };
        let mut g = hot_air(1000.0);
        g.x = [0.1, 0.0, 0.0];
        g.diffusivity = [0.0; 3]; // no film resistance: kinetics only
        let (d, rho) = (1e-3, 500.0);
        let kc = f.oxidation.at(1000.0) * 0.1 * g.p; // kg/(m² s)
        // constant size: m falls linearly
        f.burning_mode = 0.0;
        let s0 = char_particle(d, rho, 1000.0);
        let exact = s0.char / (core::f64::consts::PI * d * d * kc);
        let (tb, _) = burnout(&f, &g, s0, exact / 50.0, 0.02);
        assert!((tb / exact - 1.0).abs() < 1e-9, "{tb} {exact}");
        // constant density: d falls linearly
        f.burning_mode = 1.0;
        let exact = rho * d / (2.0 * kc);
        let (tb, hist) = burnout(&f, &g, s0, exact / 50.0, 0.02);
        assert!((tb / exact - 1.0).abs() < 1e-9, "{tb} {exact}");
        let (t, _, dd) = hist[24];
        assert!((dd / (d * (1.0 - t / exact)) - 1.0).abs() < 1e-9, "{dd}");
    }

    #[test]
    fn char_in_the_diffusion_limit_follows_the_d2_law() {
        let mut f = spec();
        f.oxidation = Arrhenius { a: 1e3, e: 0.0 };
        let t = 1500.0;
        let mut g = hot_air(t);
        g.x = [0.1, 0.0, 0.0];
        g.diffusivity = [2e-4, 0.0, 0.0];
        let (d, rho) = (1e-4, 300.0);
        let s0 = char_particle(d, rho, t);
        let fco = co_share(&f, t);
        let nu = 1.0 - 0.5 * fco;
        let cf = g.p / (R * t);
        let gk = nu * f.oxidation.at(t) * g.p / M_C;
        // the series resistances integrate exactly at Re = 0, Sh = 2
        let exact = nu * rho / (2.0 * M_C * 0.1) * (d / gk + d * d / (4.0 * 2e-4 * cf));
        let d2 = nu * rho / (2.0 * M_C * 0.1) * d * d / (4.0 * 2e-4 * cf);
        assert!((exact / d2 - 1.0) < 1e-3); // the kinetics add < 0.1 %
        let (tb, hist) = burnout(&f, &g, s0, exact / 40.0, 0.005);
        assert!((tb / exact - 1.0).abs() < 1e-3, "{tb} {exact}");
        // d² falls linearly
        let (tt, _, dd) = hist[19];
        let lin = d * d * (1.0 - tt / exact);
        assert!((dd * dd / lin - 1.0).abs() < 2e-3, "{} {lin}", dd * dd);
    }

    #[test]
    fn convection_and_radiation_reach_their_balance() {
        let mut f = spec();
        f.emissivity = 0.8;
        let mut g = hot_air(600.0);
        g.incident = 4.0 * SIGMA * 1200f64.powi(4);
        let d = 5e-4;
        let m = sphere(d, 1500.0);
        let mut s = ParticleState::new(300.0, d, 0.0, [0.0; MAX_FRACTIONS], 0.0, m);
        for _ in 0..400 {
            s = step(&f, &g, &s, &opts(0.05)).state;
        }
        let ha = core::f64::consts::PI * d * g.k * 2.0;
        let ea = 0.8 * core::f64::consts::PI * d * d;
        let bal = |t: f64| ha * (600.0 - t) + ea * SIGMA * (1200f64.powi(4) - t.powi(4));
        let (mut lo, mut hi) = (600.0, 1200.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if bal(mid) > 0.0 { lo = mid } else { hi = mid }
        }
        assert!((s.t / lo - 1.0).abs() < 1e-6, "{} {lo}", s.t);
    }

    #[test]
    fn wet_surface_evaporates_by_mass_transfer() {
        let mut f = spec();
        f.drying_model = drying::DIFFUSION;
        let mut g = hot_air(330.0);
        g.x = [0.21, 0.0, 0.0];
        let d = 1e-3;
        let s0 = ParticleState::new(330.0, d, 1e-7, [0.0; MAX_FRACTIONS], 0.0, 4e-7);
        let r = step(&f, &g, &s0, &prescribed(0.5, 330.0));
        let ys = surface_fraction(
            water::saturation_pressure(330.0),
            g.p,
            water::MOLAR_MASS,
            g.molar_mass,
        );
        let bm = ys / (1.0 - ys);
        let sh = nusselt(0.0, 1.0);
        let rate = core::f64::consts::PI * d * g.rho * g.diffusivity[2] * sh * (1.0 + bm).ln_of();
        assert!(
            (r.evaporated / (rate * 0.5) - 1.0).abs() < 1e-12,
            "{}",
            r.evaporated
        );
    }

    #[test]
    fn char_reactions_close_the_elements() {
        let mut f = spec();
        f.oxidation = Arrhenius { a: 5e-3, e: 70e3 };
        f.gasification_co2 = Arrhenius { a: 1e-4, e: 150e3 };
        f.gasification_h2o = Arrhenius { a: 2e-4, e: 140e3 };
        let mut g = hot_air(1300.0);
        g.x = [0.05, 0.15, 0.2];
        let s0 = char_particle(5e-4, 400.0, 1300.0);
        let r = step(&f, &g, &s0, &prescribed(2.0, 1300.0));
        let mut el = [0.0; 3];
        for (j, a) in ATOMS.iter().enumerate() {
            let n = r.gas[j] / f.gas[j].molar_mass;
            for e in 0..3 {
                el[e] += n * a[e];
            }
        }
        let burnt = r.char_burnt[0] + r.char_burnt[1] + r.char_burnt[2];
        assert!(burnt > 0.0 && r.char_burnt[1] > 0.0 && r.char_burnt[2] > 0.0);
        let nc = burnt / M_C;
        assert!((el[0] / nc - 1.0).abs() < 1e-12, "{el:?} {nc}");
        assert!(
            el[1].abs() < 1e-12 * nc && el[2].abs() < 1e-12 * nc,
            "{el:?}"
        );
        let dm = s0.mass() - r.state.mass();
        let gm: f64 = r.gas.iter().sum();
        assert!((gm - dm).abs() < 1e-12 * s0.m_ref, "{gm} {dm}");
    }

    #[test]
    fn a_whole_particle_closes_mass_and_energy() {
        let mut f = spec();
        one_fraction(&mut f, &[(5e6, 110e3, 0.0)]);
        one_fraction(&mut f, &[(2e5, 104.6e3, 0.5), (1.3e7, 167e3, 0.1)]);
        f.oxidation = Arrhenius { a: 5e-3, e: 70e3 };
        f.gasification_co2 = Arrhenius { a: 1e-4, e: 150e3 };
        f.gasification_h2o = Arrhenius { a: 2e-4, e: 140e3 };
        f.emissivity = 0.9;
        f.swelling = 0.9;
        f.burning_mode = 0.5;
        for model in [drying::THERMAL, drying::KINETIC, drying::DIFFUSION] {
            f.drying_model = model;
            f.drying_rate = Arrhenius {
                a: 5.13e10,
                e: 88e3,
            };
            let mut g = hot_air(1150.0);
            g.x = [0.06, 0.12, 0.15];
            g.slip = 0.5;
            g.incident = 4.0 * SIGMA * 1200f64.powi(4);
            let d = 2e-3;
            let m = sphere(d, 700.0);
            let mut v = [0.0; MAX_FRACTIONS];
            v[0] = 0.4 * m;
            v[1] = 0.25 * m;
            let mut s = ParticleState::new(300.0, d, 0.2 * m, v, 0.1 * m, 0.05 * m);
            let h0 = enthalpy(&f, &s, s.t);
            let (mut heat, mut rad, mut ent) = (0.0, 0.0, 0.0);
            let mut gas = 0.0;
            for _ in 0..600 {
                let r = step(&f, &g, &s, &opts(0.05));
                heat += r.heat;
                rad += r.radiation;
                ent += r.enthalpy;
                gas += r.gas.iter().sum::<f64>();
                s = r.state;
            }
            let h1 = enthalpy(&f, &s, s.t);
            let scale = h0.abs().max(heat.abs()).max(ent.abs());
            assert!(
                ((h1 - h0) - (heat + rad - ent)).abs() < 1e-10 * scale,
                "model {model}: {} vs {}",
                h1 - h0,
                heat + rad - ent
            );
            assert!((gas - (s.m_ref - s.mass())).abs() < 1e-12 * s.m_ref);
            // everything but the ash has left
            assert!(s.water == 0.0 && s.volatiles_left() < 1e-12 * m, "{s:?}");
            assert!(s.char < 1e-3 * m, "model {model}: char {}", s.char / m);
        }
    }
}
