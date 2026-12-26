//! Crystallisation of a melt by its cooling rate (step 41, stage P4): how
//! much of a semi-crystalline polymer has crystallised, the heat that
//! sets free and what it does to the viscosity.
//!
//! The model is that of Nakamura, Watanabe, Katayama & Amano (Journal of
//! Applied Polymer Science 16 (1972) 1077; 17 (1973) 1031): the Avrami
//! equation carried over to a temperature that changes,
//!
//! ```text
//! χ(t) = 1 − exp(−θⁿ),   θ(t) = ∫ K(T(t')) dt'
//! ```
//!
//! with the relative crystallinity χ (0 the melt, 1 as crystalline as the
//! polymer gets), the Avrami exponent n and the rate K(T) (1/s). At a
//! constant temperature it is the Avrami curve χ = 1 − exp(−(K t)ⁿ), and
//! the half time is t½ = (ln 2)^(1/n) / K.
//!
//! The run carries θ, not χ: θ is a scalar per unit mass that moves with
//! the melt and grows by K(T) per second, a source that does not depend on
//! θ itself. (The rate form ∂χ/∂t = n K (1 − χ) (−ln(1 − χ))^((n−1)/n) of
//! the same model is 0 at χ = 0 and needs a start value; θ needs none.)
//! The scalar is `nakamura` in the output, in the probes and in the
//! restart; the module puts it into `[scalars]` itself.
//!
//! Two rates:
//!
//! | `model` | K(T) |
//! |---|---|
//! | `hoffman_lauritzen` | K₀ exp(c (T_m − T)) exp(−U/(R (T − T∞))) exp(−K_g/(f T (T_m − T))) between T∞ = T_g − 30 K and T_m, 0 outside (Hoffman, Davis & Lauritzen 1976). f = 2T/(T + T_m) is their correction factor (`correction = false`: f = 1); c (`undercooling_factor`, default 0) lets the number of nuclei grow with the undercooling, as in the measurements of Koscher & Fulchiron (Polymer 43 (2002) 6931), where K = (4π N/3)^(1/3) G with N = exp(a ΔT + b) |
//! | `gaussian` | K_max exp(−4 ln 2 (T − T_max)²/D²) (Ziabicki 1976): the largest rate K_max at T_max, half of it D/2 away |
//!
//! The heat: a kilogram of the phase that goes from χ to χ + dχ sets free
//! X∞ ΔH dχ, with the ultimate crystallinity X∞ (`ultimate`) and the heat
//! of fusion ΔH of the crystal (`heat`, J/kg). It enters the energy
//! equation per cell as the heat of the step that θ just made,
//! ρ α V X∞ ΔH (χ(θ) − χ(θ − K Δt))/Δt, so that the heat of a run sums to
//! the crystallinity it made.
//!
//! The viscosity: the law of the phase times 1 + f exp(−h/χᵐ) (Titomanlio,
//! Speranza & Brucato, International Polymer Processing 12 (1997) 45):
//! nothing for a melt, 1 + f exp(−h) for χ = 1.
//!
//! Not in this stage: the rate does not follow the pressure or the shear
//! (flow-induced crystallisation), and the specific volume of
//! [`crate::pvt`] does not follow χ (its Tait equation switches at its own
//! transition temperature).

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::case::FlowCase;
use crate::device::{Buf, PlasticsOp};
use crate::simplec::Flow;
use foehncraft_kernels::plastics as kernels;

/// The name of the transported scalar θ = ∫ K dt.
pub const SCALAR: &str = "nakamura";

/// The diffusivity (m²/s) of the scalar θ: a scalar needs one above 0; this
/// one moves nothing (less than a micrometre in the age of the universe).
const DIFFUSIVITY: f64 = 1.0e-30;

/// The gas constant (J/(mol K)).
const R: f64 = 8.314_462_618;

/// The rate of `[vof.phase.crystallisation]`.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum Model {
    /// The growth rate of Hoffman and Lauritzen.
    #[default]
    HoffmanLauritzen,
    /// A bell curve around the temperature of the largest rate (Ziabicki).
    Gaussian,
}

impl Model {
    fn as_str(self) -> &'static str {
        match self {
            Self::HoffmanLauritzen => "hoffman_lauritzen",
            Self::Gaussian => "gaussian",
        }
    }
}

/// `[vof.phase.crystallisation]`: the crystallisation of a phase by its
/// cooling rate (a semi-crystalline polymer in a mould; step 41, P4). The
/// run then carries the scalar `nakamura` (θ = ∫ K(T) dt) with the phase,
/// the relative crystallinity is χ = 1 − exp(−θⁿ).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct CrystallisationSection {
    /// The rate K(T): `"hoffman_lauritzen"` (default) or `"gaussian"`.
    pub model: Model,
    /// The Avrami exponent n ≥ 1 (3: spherulites from nuclei that are
    /// there from the start).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exponent: Option<f64>,
    /// The rate constant (1/s): K₀ of `hoffman_lauritzen`, the largest
    /// rate K_max of `gaussian`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rate: Option<f64>,
    /// `hoffman_lauritzen`: the activation energy U (J/mol) of the
    /// transport of chain segments; default 6270.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub activation_energy: Option<f64>,
    /// `hoffman_lauritzen`: the glass transition temperature T_g (K);
    /// nothing moves below T∞ = T_g − 30 K.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub glass_temperature: Option<f64>,
    /// `hoffman_lauritzen`: the equilibrium melting temperature T_m (K);
    /// nothing crystallises above it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub melting_temperature: Option<f64>,
    /// `hoffman_lauritzen`: the nucleation constant K_g (K²).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nucleation: Option<f64>,
    /// `hoffman_lauritzen`: c (1/K) of the factor exp(c (T_m − T)), the
    /// nuclei that the undercooling adds; default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub undercooling_factor: Option<f64>,
    /// `hoffman_lauritzen`: with the correction factor f = 2T/(T + T_m) in
    /// the nucleation term (default true); false: f = 1.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub correction: Option<bool>,
    /// `gaussian`: the temperature T_max (K) of the largest rate.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub peak_temperature: Option<f64>,
    /// `gaussian`: the width D (K) of the bell at half of its height.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub half_width: Option<f64>,
    /// The ultimate crystallinity X∞ (mass share of crystal at χ = 1), in
    /// (0, 1]; default 1.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ultimate: Option<f64>,
    /// The heat of fusion ΔH (J/kg) of the crystal: a kilogram of the phase
    /// sets free X∞ ΔH in all; default 0 (no heat).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub heat: Option<f64>,
    /// The factor f of the viscosity 1 + f exp(−h/χᵐ); default none (the
    /// viscosity does not follow the crystallinity).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub viscosity_factor: Option<f64>,
    /// h of the viscosity factor; needed with `viscosity_factor`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub viscosity_h: Option<f64>,
    /// m of the viscosity factor; needed with `viscosity_factor`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub viscosity_m: Option<f64>,
    /// Where the numbers come from (a paper, a data sheet); free text.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// K(T) of a checked table.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Rate {
    HoffmanLauritzen {
        k0: f64,
        /// U/R (K).
        u: f64,
        t_inf: f64,
        t_m: f64,
        kg: f64,
        /// c (1/K).
        more: f64,
        /// f = 2T/(T + T_m) in the nucleation term.
        corrected: bool,
    },
    Gaussian {
        k_max: f64,
        t_max: f64,
        width: f64,
    },
}

/// The checked law of a `[vof.phase.crystallisation]` table.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Law {
    rate: Rate,
    n: f64,
    ultimate: f64,
    heat: f64,
    /// f, h, m of the viscosity factor.
    viscosity: Option<[f64; 3]>,
}

impl Law {
    /// The law of `s` (the phase `name`), checked (CRY001).
    pub fn new(s: &CrystallisationSection, name: &str) -> Result<Self> {
        let at = format!("[[vof.phase]] `{name}` crystallisation:");
        let model = s.model.as_str();
        let positive = |key: &str, v: Option<f64>| -> Result<f64> {
            let x = v.unwrap_or(f64::NAN);
            crate::need!(
                x > 0.0 && x.is_finite(),
                CRYSTALLISATION,
                "{at} model = \"{model}\" needs `{key}` > 0"
            );
            Ok(x)
        };
        let other = |keys: &[(&str, Option<f64>)], of: &str| -> Result<()> {
            for (key, v) in keys {
                crate::need!(
                    v.is_none(),
                    CRYSTALLISATION,
                    "{at} `{key}` belongs to model = \"{of}\", not to \"{model}\""
                );
            }
            Ok(())
        };
        let hl = [
            ("activation_energy", s.activation_energy),
            ("glass_temperature", s.glass_temperature),
            ("melting_temperature", s.melting_temperature),
            ("nucleation", s.nucleation),
            ("undercooling_factor", s.undercooling_factor),
        ];
        let gauss = [
            ("peak_temperature", s.peak_temperature),
            ("half_width", s.half_width),
        ];
        let k = positive("rate", s.rate)?;
        let rate = match s.model {
            Model::HoffmanLauritzen => {
                other(&gauss, "gaussian")?;
                let u = positive("activation_energy", s.activation_energy.or(Some(6270.0)))?;
                let t_g = positive("glass_temperature", s.glass_temperature)?;
                let t_m = positive("melting_temperature", s.melting_temperature)?;
                let kg = positive("nucleation", s.nucleation)?;
                let t_inf = t_g - 30.0;
                crate::need!(
                    t_inf > 0.0 && t_m > t_inf,
                    CRYSTALLISATION,
                    "{at} needs glass_temperature − 30 K > 0 and below melting_temperature"
                );
                let more = s.undercooling_factor.unwrap_or(0.0);
                crate::need!(
                    more >= 0.0 && more.is_finite(),
                    CRYSTALLISATION,
                    "{at} needs `undercooling_factor` ≥ 0"
                );
                Rate::HoffmanLauritzen {
                    k0: k,
                    u: u / R,
                    t_inf,
                    t_m,
                    kg,
                    more,
                    corrected: s.correction.unwrap_or(true),
                }
            }
            Model::Gaussian => {
                other(&hl, "hoffman_lauritzen")?;
                crate::need!(
                    s.correction.is_none(),
                    CRYSTALLISATION,
                    "{at} `correction` belongs to model = \"hoffman_lauritzen\", not to \"{model}\""
                );
                Rate::Gaussian {
                    k_max: k,
                    t_max: positive("peak_temperature", s.peak_temperature)?,
                    width: positive("half_width", s.half_width)?,
                }
            }
        };
        let n = positive("exponent", s.exponent)?;
        crate::need!(
            n >= 1.0,
            CRYSTALLISATION,
            "{at} needs `exponent` ≥ 1 (the Avrami exponent)"
        );
        let ultimate = s.ultimate.unwrap_or(1.0);
        crate::need!(
            ultimate > 0.0 && ultimate <= 1.0,
            CRYSTALLISATION,
            "{at} needs 0 < `ultimate` ≤ 1"
        );
        let heat = s.heat.unwrap_or(0.0);
        crate::need!(
            heat >= 0.0 && heat.is_finite(),
            CRYSTALLISATION,
            "{at} needs `heat` ≥ 0"
        );
        let parts = [s.viscosity_factor, s.viscosity_h, s.viscosity_m];
        crate::need!(
            parts.iter().all(Option::is_some) || parts.iter().all(Option::is_none),
            CRYSTALLISATION,
            "{at} `viscosity_factor`, `viscosity_h` and `viscosity_m` come together"
        );
        let viscosity = match parts {
            [Some(f), Some(h), Some(m)] => {
                crate::need!(
                    f >= 0.0 && f.is_finite() && h > 0.0 && h.is_finite() && m > 0.0,
                    CRYSTALLISATION,
                    "{at} needs `viscosity_factor` ≥ 0, `viscosity_h` > 0 and `viscosity_m` > 0"
                );
                Some([f, h, m])
            }
            _ => None,
        };
        Ok(Self {
            rate,
            n,
            ultimate,
            heat,
            viscosity,
        })
    }

    /// The law as the kernels take it.
    fn kernel(&self) -> kernels::CrystalLaw {
        let (kind, k) = match self.rate {
            Rate::HoffmanLauritzen {
                k0,
                u,
                t_inf,
                t_m,
                kg,
                more,
                corrected,
            } => {
                let corrected = f64::from(u8::from(corrected));
                (
                    kernels::CRYSTAL_HOFFMAN,
                    [k0, u, t_inf, t_m, kg, more, corrected],
                )
            }
            Rate::Gaussian {
                k_max,
                t_max,
                width,
            } => (
                kernels::CRYSTAL_GAUSSIAN,
                [k_max, t_max, width, 0.0, 0.0, 0.0, 0.0],
            ),
        };
        kernels::CrystalLaw {
            kind,
            k,
            n: self.n,
            thickens: u64::from(self.viscosity.is_some()),
            viscosity: self.viscosity.unwrap_or_default(),
        }
    }

    /// K (1/s) at the temperature `t` (K).
    pub fn rate(&self, t: f64) -> f64 {
        self.kernel().rate(t)
    }

    /// K(T) as an expression of `T` for the source of the scalar θ.
    fn expression(&self) -> String {
        match self.rate {
            Rate::HoffmanLauritzen {
                k0,
                u,
                t_inf,
                t_m,
                kg,
                more,
                corrected,
            } => {
                let f = if corrected {
                    format!("(2 * T / (T + {t_m:e}))")
                } else {
                    "1".into()
                };
                format!(
                    "if(T > {t_inf:e} && T < {t_m:e}, {k0:e} * exp({more:e} * ({t_m:e} - T) - \
                     {u:e} / max(T - {t_inf:e}, 1e-9) - {kg:e} / ({f} * T * max({t_m:e} - T, \
                     1e-9))), 0)"
                )
            }
            Rate::Gaussian {
                k_max,
                t_max,
                width,
            } => format!(
                "{k_max:e} * exp(-{c:e} * ((T - {t_max:e}) / {width:e})^2)",
                c = 4.0 * std::f64::consts::LN_2
            ),
        }
    }

    /// The relative crystallinity χ = 1 − exp(−θⁿ) of θ = ∫ K dt.
    pub fn relative(&self, theta: f64) -> f64 {
        self.kernel().relative(theta)
    }

    /// The ultimate crystallinity X∞.
    pub fn ultimate(&self) -> f64 {
        self.ultimate
    }

    /// The heat (J/kg of the phase) of a full crystallisation, X∞ ΔH.
    pub fn heat(&self) -> f64 {
        self.ultimate * self.heat
    }

    /// The factor of the viscosity at the relative crystallinity `chi`.
    pub fn viscosity_factor(&self, chi: f64) -> f64 {
        self.kernel().viscosity_factor(chi)
    }
}

/// The phase of `[vof]` that crystallises and its checked law (CRY001,
/// CRY002).
pub fn phase(case: &FlowCase) -> Result<Option<(usize, Law)>> {
    let v = &case.vof;
    let with: Vec<usize> = (0..v.phase.len())
        .filter(|&i| v.phase[i].crystallisation.is_some())
        .collect();
    let Some(&i) = with.first() else {
        return Ok(None);
    };
    crate::need!(
        with.len() == 1,
        CRYSTALLISATION_UNSUPPORTED,
        "[vof] both phases have a `crystallisation` table: one phase can crystallise"
    );
    let p = &v.phase[i];
    let Some(table) = p.crystallisation.as_ref() else {
        return Ok(None);
    };
    let law = Law::new(table, &p.name)?;
    crate::need!(
        case.energy.is_some(),
        CRYSTALLISATION_UNSUPPORTED,
        "[[vof.phase]] `{}` crystallisation: the rate follows the temperature, which needs \
         `[energy]`",
        p.name
    );
    crate::need!(
        case.time.is_some(),
        CRYSTALLISATION_UNSUPPORTED,
        "[[vof.phase]] `{}` crystallisation: a crystallisation takes its time, which needs \
         `[time]`",
        p.name
    );
    crate::need!(
        law.viscosity.is_none() || p.rheology.is_some(),
        CRYSTALLISATION_UNSUPPORTED,
        "[[vof.phase]] `{}` crystallisation: a `viscosity_factor` needs the `rheology` table \
         of the phase it multiplies",
        p.name
    );
    crate::need!(
        case.vof.phase_change.is_none() && case.energy.as_ref().is_none_or(|e| e.cycle.is_none()),
        CRYSTALLISATION_UNSUPPORTED,
        "[[vof.phase]] `{}` crystallisation does not work yet with: [vof.phase_change], [energy.cycle]",
        p.name
    );
    Ok(Some((i, law)))
}

/// Puts the scalar θ of a phase that crystallises into `[scalars]`: no
/// diffusion to speak of, 0 at the start and at the inlets, the source K(T). A table
/// with a mistake is left to [`phase`], which the check of the case calls.
pub(crate) fn declare(case: &mut FlowCase) {
    // without `[energy]` there is no `T` for the source: [`phase`] says so
    if case.energy.is_none() {
        return;
    }
    let Some(law) =
        (case.vof.phase.iter()).find_map(|p| Law::new(p.crystallisation.as_ref()?, &p.name).ok())
    else {
        return;
    };
    let text = format!(
        "diffusivity = {DIFFUSIVITY:e}\ninitial = 0.0\nsource = \"{}\"\n",
        law.expression()
    );
    if let Ok(s) = toml::from_str::<crate::scalar::ScalarSection>(&text) {
        case.scalars.insert(SCALAR.into(), s);
    }
}

/// The crystallisation of a run.
pub struct Crystallisation {
    law: Law,
    phase: usize,
    /// The density of the phase (kg/m³).
    rho: f64,
    /// The relative crystallinity χ per cell of the last update (device).
    chi: Buf,
    /// The viscosity factor per cell, if the law has one (device; 1 before
    /// the first update).
    factor: Option<Buf>,
    /// The heat set free per cell (W; device).
    heat: Buf,
    /// χ of the last [`refresh_fields`] (empty before the first).
    chi_host: Vec<f64>,
    /// The device has a newer χ than the host.
    newer: bool,
}

impl Crystallisation {
    /// The heat (J/m³ of the phase) that cell `c` has not set free yet.
    pub(crate) fn latent_left(&self, c: usize) -> f64 {
        self.rho * self.law.heat() * (1.0 - self.chi_host.get(c).copied().unwrap_or(0.0))
    }

    /// The factor of the viscosity per cell, if the law has one.
    pub(crate) fn viscosity_factors(&self) -> Option<Buf> {
        self.factor
    }
}

/// Gives `fl` the crystallisation of the case's phase (nothing without
/// one).
pub fn attach(fl: &mut Flow, case: &FlowCase) -> Result<()> {
    let Some((phase, law)) = phase(case)? else {
        return Ok(());
    };
    crate::need!(
        fl.dev.comm().is_none(),
        CRYSTALLISATION_UNSUPPORTED,
        "a crystallisation ([vof.phase.crystallisation]) does not work yet with: several ranks"
    );
    let nc = fl.disc.n_cells;
    let factor = match law.viscosity {
        Some(_) => {
            let b = fl.dev.alloc(nc)?;
            fl.dev.fill(b, 1.0)?;
            Some(b)
        }
        None => None,
    };
    let (chi, heat) = (fl.dev.alloc(nc)?, fl.dev.alloc(nc)?);
    fl.crystallisation = Some(Box::new(Crystallisation {
        law,
        phase,
        rho: case.vof.phase[phase].density,
        chi,
        factor,
        heat,
        chi_host: Vec::new(),
        newer: false,
    }));
    Ok(())
}

/// Renews the crystallinity of the cells from θ and the temperature of the
/// iterate, and the heat it sets free in the step `dt` (s).
pub fn update(fl: &mut Flow, dt: f64) -> Result<()> {
    let Some(mut c) = fl.crystallisation.take() else {
        return Ok(());
    };
    let out = refresh(fl, &mut c, dt);
    fl.crystallisation = Some(c);
    out
}

fn refresh(fl: &mut Flow, c: &mut Crystallisation, dt: f64) -> Result<()> {
    let (Some(sc), Some(v)) = (fl.scalars.as_mut(), fl.vof.as_deref()) else {
        return Ok(());
    };
    let Some(t) = sc.energy_phi() else {
        return Ok(());
    };
    let heat = c.law.heat();
    let gives = heat > 0.0 && dt > 0.0;
    fl.dev.plastics(&PlasticsOp::Crystals {
        law: c.law.kernel(),
        dt,
        latent: c.rho * heat,
        phase: c.phase,
        alpha: v.alpha,
        t,
        theta: sc.field_buffer(SCALAR)?,
        chi: c.chi,
        heat: gives.then_some(c.heat),
        factor: c.factor,
    })?;
    c.newer = true;
    if gives {
        // (the rows of the energy equation of two fluids are made on the
        // host)
        let q = fl.dev.download(c.heat)?;
        sc.set_energy_extra_heat(Some(q));
    }
    Ok(())
}

/// The host copy of the crystallinity (the output and the account of the
/// mould), if the device has a newer one.
pub(crate) fn refresh_fields(fl: &mut Flow) -> Result<()> {
    let (Some(c), Some(v)) = (fl.crystallisation.as_deref_mut(), fl.vof.as_deref()) else {
        return Ok(());
    };
    if !std::mem::take(&mut c.newer) {
        return Ok(());
    }
    c.chi_host = fl.dev.download(c.chi)?;
    // the output: the mass share of crystal where the phase is
    let x = c.law.ultimate();
    let field: Vec<f64> = (c.chi_host.iter().zip(&v.alpha_host))
        .map(|(chi, &a)| {
            let share = if c.phase == 0 { a } else { 1.0 - a };
            if share >= 0.5 { x * chi } else { 0.0 }
        })
        .collect();
    fl.phys.crystallinity = Some(std::sync::Arc::new(field));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hl() -> CrystallisationSection {
        CrystallisationSection {
            exponent: Some(3.0),
            rate: Some(1.0e6),
            glass_temperature: Some(263.15),
            melting_temperature: Some(483.15),
            nucleation: Some(5.0e5),
            ..Default::default()
        }
    }

    #[test]
    fn the_rate_of_hoffman_and_lauritzen_is_a_bell_between_its_two_ends() {
        let l = Law::new(&hl(), "melt").unwrap();
        assert_eq!(l.rate(233.15), 0.0);
        assert_eq!(l.rate(483.15), 0.0);
        assert_eq!(l.rate(500.0), 0.0);
        // by hand at 400 K: U/R/(T − T∞) and K_g (T + T_m)/(2 T² ΔT)
        let u = 6270.0 / R / (400.0 - 233.15);
        let g = 5.0e5 * (400.0 + 483.15) / (2.0 * 400.0 * 400.0 * 83.15);
        let k = 1.0e6 * (-u - g).exp();
        assert!((l.rate(400.0) / k - 1.0).abs() < 1e-13, "{}", l.rate(400.0));
        // one maximum in between
        let ks: Vec<f64> = (0..250).map(|i| l.rate(233.15 + f64::from(i))).collect();
        let top = ks.iter().copied().fold(0.0, f64::max);
        let at = ks.iter().position(|&k| k == top).unwrap();
        assert!(ks[..=at].windows(2).all(|w| w[0] <= w[1]));
        assert!(ks[at..].windows(2).all(|w| w[0] >= w[1]));
        assert!(top > 0.0 && at > 20 && at < 230);
    }

    #[test]
    fn the_gaussian_rate_has_its_half_at_half_the_width() {
        let s = CrystallisationSection {
            model: Model::Gaussian,
            exponent: Some(2.0),
            rate: Some(0.5),
            peak_temperature: Some(350.0),
            half_width: Some(60.0),
            ..Default::default()
        };
        let l = Law::new(&s, "melt").unwrap();
        assert!((l.rate(350.0) - 0.5).abs() < 1e-15);
        assert!((l.rate(380.0) - 0.25).abs() < 1e-15);
        assert!((l.rate(320.0) - 0.25).abs() < 1e-15);
    }

    #[test]
    fn the_crystallinity_is_avramis_curve_and_the_factor_titomanlios() {
        let s = CrystallisationSection {
            ultimate: Some(0.6),
            heat: Some(2.0e5),
            viscosity_factor: Some(1000.0),
            viscosity_h: Some(0.2),
            viscosity_m: Some(2.0),
            ..hl()
        };
        let l = Law::new(&s, "melt").unwrap();
        assert_eq!(l.relative(0.0), 0.0);
        assert_eq!(l.relative(-1.0), 0.0);
        // half at θ = (ln 2)^(1/n)
        let half = std::f64::consts::LN_2.powf(1.0 / 3.0);
        assert!((l.relative(half) - 0.5).abs() < 1e-15);
        assert!((l.relative(10.0) - 1.0).abs() < 1e-15);
        assert!((l.heat() - 1.2e5).abs() < 1e-9);
        assert_eq!(l.viscosity_factor(0.0), 1.0);
        let f = 1.0 + 1000.0 * (-0.2f64 / 0.25).exp();
        assert!((l.viscosity_factor(0.5) - f).abs() < 1e-12);
    }

    #[test]
    fn the_source_of_the_scalar_is_the_rate() {
        for s in [
            hl(),
            CrystallisationSection {
                undercooling_factor: Some(0.052),
                correction: Some(false),
                ..hl()
            },
            CrystallisationSection {
                model: Model::Gaussian,
                exponent: Some(2.0),
                rate: Some(0.5),
                peak_temperature: Some(350.0),
                half_width: Some(60.0),
                ..Default::default()
            },
        ] {
            let l = Law::new(&s, "melt").unwrap();
            let env = crate::expr::Env::default().with_fields(vec!["T".into()]);
            let e =
                crate::expr::compile(&l.expression(), &env, crate::expr::Vars(u32::MAX), "source")
                    .unwrap();
            for t in [200.0, 233.15, 300.0, 350.0, 420.0, 483.15, 520.0] {
                let (a, b) = (e.eval_vars(&[0.0, 0.0, 0.0, 0.0, t]), l.rate(t));
                assert!((a - b).abs() <= 1e-10 * b.abs(), "{t}: {a} vs {b}");
            }
        }
    }

    #[test]
    fn a_table_with_a_mistake_is_refused() {
        let bad = [
            CrystallisationSection {
                exponent: None,
                ..hl()
            },
            CrystallisationSection {
                exponent: Some(0.5),
                ..hl()
            },
            CrystallisationSection {
                peak_temperature: Some(300.0),
                ..hl()
            },
            CrystallisationSection {
                melting_temperature: Some(200.0),
                ..hl()
            },
            CrystallisationSection {
                ultimate: Some(1.5),
                ..hl()
            },
            CrystallisationSection {
                viscosity_factor: Some(10.0),
                ..hl()
            },
        ];
        for s in bad {
            let e = Law::new(&s, "melt").unwrap_err();
            assert_eq!(crate::diag::of_error(&e).code, "CRY001", "{e:#}");
        }
    }
}
