//! The viscosity of a melt, a paste or a solution by shear rate, temperature
//! and pressure (step 41, stage P1; L24, D550):
//! `[materials.<name>.rheology]`.
//!
//! The fluid stays a generalised Newtonian one: the stress is
//! τ = η(γ̇, T, p) (∇u + ∇uᵀ) with the shear rate γ̇ = √(2 D:D),
//! D = ½ (∇u + ∇uᵀ). The laws:
//!
//! - `power_law`: η = K γ̇ⁿ⁻¹ (Ostwald and de Waele);
//! - `cross`: η = η₀ / (1 + (η₀ γ̇/τ*)¹⁻ⁿ) (Cross 1965);
//! - `carreau_yasuda`: η = η∞ + (η₀ − η∞) (1 + (λ γ̇)ᵃ)^((n−1)/a) (Carreau
//!   1972, Yasuda 1981; a = 2 is Carreau's law);
//! - `herschel_bulkley`: η = τ_y (1 − e^(−m γ̇))/γ̇ + K γ̇ⁿ⁻¹, the yield stress
//!   made smooth after Papanastasiou (1987); n = 1 is a Bingham fluid;
//! - `cross_wlf`: the Cross law with η₀(T, p) = D₁ exp(−A₁ (T − T*)/(A₂ + T −
//!   T*)), T* = D₂ + D₃ p, A₂ = Ã₂ + D₃ p (Williams, Landel and Ferry 1955),
//!   the form in which the viscosity of thermoplastic melts is usually
//!   published.
//!
//! The first four take the temperature and the pressure by a shift of the
//! whole curve along the line of constant stress (time–temperature
//! superposition): η(γ̇, T, p) = a η_ref(a γ̇) with a = a_T(T) e^(β (p − p_ref)),
//! a_T after Arrhenius, exp(E/R (1/T − 1/T_ref)), or after Williams, Landel
//! and Ferry, 10^(−C₁ (T − T_ref)/(C₂ + T − T_ref)).
//!
//! The viscosity is evaluated per face from the velocity gradients of the
//! outer iteration (and the temperature and pressure of the last one) and
//! replaces the face viscosity of the momentum equations; shear heating
//! (`[energy] viscous_heating`) reads the same values. The cell values are
//! the fields of the output.

use crate::case::FlowCase;
use crate::device::{Buf, PlasticsOp};
use crate::materials::RegionKind;
use crate::simplec::Flow;
use anyhow::Result;
use foehncraft_kernels::plastics as kernels;
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// The largest viscosity a law returns when the case sets no `max` (Pa s):
/// far above any melt, and still a number the matrices take.
const CEILING: f64 = 1e12;

/// The law of `[materials.<name>.rheology]`.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum Model {
    /// η = K γ̇ⁿ⁻¹.
    #[default]
    PowerLaw,
    /// η = η₀ / (1 + (η₀ γ̇/τ*)¹⁻ⁿ).
    Cross,
    /// η = η∞ + (η₀ − η∞) (1 + (λ γ̇)ᵃ)^((n−1)/a).
    CarreauYasuda,
    /// η = τ_y (1 − e^(−m γ̇))/γ̇ + K γ̇ⁿ⁻¹.
    HerschelBulkley,
    /// The Cross law with the zero-shear viscosity after Williams, Landel
    /// and Ferry, with pressure.
    CrossWlf,
}

impl Model {
    fn as_str(self) -> &'static str {
        match self {
            Self::PowerLaw => "power_law",
            Self::Cross => "cross",
            Self::CarreauYasuda => "carreau_yasuda",
            Self::HerschelBulkley => "herschel_bulkley",
            Self::CrossWlf => "cross_wlf",
        }
    }
}

/// How the curve of a law moves with the temperature.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum Shift {
    /// Not at all.
    #[default]
    None,
    /// a_T = exp(E/R (1/T − 1/T_ref)).
    Arrhenius,
    /// log₁₀ a_T = −C₁ (T − T_ref)/(C₂ + T − T_ref).
    Wlf,
}

/// `[materials.<name>.rheology]`: the viscosity by shear rate, temperature
/// and pressure (generalised Newtonian fluid). The material's `viscosity` is
/// then not used.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct RheologySection {
    /// The law: `"power_law"`, `"cross"`, `"carreau_yasuda"`,
    /// `"herschel_bulkley"` or `"cross_wlf"`.
    pub model: Model,
    /// Consistency K (Pa sⁿ) of `power_law` and `herschel_bulkley`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub consistency: Option<f64>,
    /// The index n of the law (1: Newtonian; below 1 the fluid thins with
    /// shear, above it thickens).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub index: Option<f64>,
    /// Viscosity at rest η₀ (Pa s) of `cross` and `carreau_yasuda`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub zero_shear: Option<f64>,
    /// Viscosity at very high shear rates η∞ (Pa s) of `carreau_yasuda`;
    /// default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub infinite_shear: Option<f64>,
    /// The time λ (s) of `carreau_yasuda`: thinning starts near γ̇ = 1/λ.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time: Option<f64>,
    /// The exponent a of `carreau_yasuda` (default 2, Carreau's law).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub transition: Option<f64>,
    /// The stress τ* (Pa) of `cross` and `cross_wlf` at which thinning
    /// starts.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub critical_stress: Option<f64>,
    /// Yield stress τ_y (Pa) of `herschel_bulkley`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yield_stress: Option<f64>,
    /// The time m (s) that makes the yield stress of `herschel_bulkley`
    /// smooth (default 1000 s): below γ̇ ≈ 1/m the fluid creeps with the
    /// viscosity τ_y m.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub regularisation: Option<f64>,
    /// D₁ (Pa s) of `cross_wlf`: the viscosity at rest at T = T*.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub d1: Option<f64>,
    /// D₂ (K) of `cross_wlf`: T* at zero pressure.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub d2: Option<f64>,
    /// D₃ (K/Pa) of `cross_wlf`: the rise of T* with the pressure; default
    /// 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub d3: Option<f64>,
    /// A₁ (-) of `cross_wlf`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub a1: Option<f64>,
    /// Ã₂ (K) of `cross_wlf`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub a2: Option<f64>,
    /// How the curve moves with the temperature: `"none"` (default),
    /// `"arrhenius"` or `"wlf"` (not with `cross_wlf`, which has its own).
    pub shift: Shift,
    /// The temperature T_ref (K) at which the values of the law hold.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_temperature: Option<f64>,
    /// Activation energy E (J/mol) of `shift = "arrhenius"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub activation_energy: Option<f64>,
    /// C₁ (-) of `shift = "wlf"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub c1: Option<f64>,
    /// C₂ (K) of `shift = "wlf"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub c2: Option<f64>,
    /// β (1/Pa) of the factor e^(β (p − p_ref)) of the pressure (Barus);
    /// default 0. Not with `cross_wlf` (its D₃).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pressure_coefficient: Option<f64>,
    /// The absolute pressure p_ref (Pa) at which the values of the law
    /// hold; default 101 325 Pa.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_pressure: Option<f64>,
    /// Shear rates below this (1/s) count as this (default 1e-6): a law
    /// without a viscosity at rest stays finite where nothing shears.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_shear_rate: Option<f64>,
    /// The smallest viscosity (Pa s) the law returns; default none.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min: Option<f64>,
    /// The largest viscosity (Pa s) the law returns; default 1e12.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max: Option<f64>,
    /// The no-flow temperature (K): below it the law returns its `max`,
    /// whatever the shear rate (the melt has set; step 41, P4). Default
    /// none.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub no_flow_temperature: Option<f64>,
    /// Under-relaxation of the viscosity between outer iterations, 0 < ω ≤
    /// 1 (default 1: the viscosity of the current velocity).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub relaxation: Option<f64>,
    /// Where the values come from.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// The curve at the reference temperature and pressure.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Curve {
    Power {
        k: f64,
        n: f64,
    },
    Cross {
        eta0: f64,
        tau: f64,
        n: f64,
    },
    Carreau {
        eta0: f64,
        inf: f64,
        time: f64,
        a: f64,
        n: f64,
    },
    Herschel {
        yield_stress: f64,
        m: f64,
        k: f64,
        n: f64,
    },
    CrossWlf {
        d1: f64,
        d2: f64,
        d3: f64,
        a1: f64,
        a2: f64,
        tau: f64,
        n: f64,
    },
}

/// The shift with the temperature.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Thermal {
    None,
    Arrhenius { e: f64, t_ref: f64 },
    Wlf { c1: f64, c2: f64, t_ref: f64 },
}

/// A checked law: η(γ̇, T, p).
#[derive(Debug, Clone, PartialEq)]
pub struct Law {
    curve: Curve,
    thermal: Thermal,
    beta: f64,
    p_ref: f64,
    rate_floor: f64,
    min: f64,
    max: f64,
    /// Below this temperature (K) the law returns `max`.
    no_flow: f64,
    /// Under-relaxation between outer iterations.
    pub relaxation: f64,
}

impl Law {
    /// The law of `s` (the material `name`), checked (RHE001).
    pub fn new(s: &RheologySection, name: &str) -> Result<Self> {
        let at = format!("[materials.{name}.rheology]");
        let model = s.model.as_str();
        // every key belongs to some laws: one of another law is a mistake
        // the run must not pass over
        let given: [(&str, Option<f64>, &[Model]); 14] = [
            (
                "consistency",
                s.consistency,
                &[Model::PowerLaw, Model::HerschelBulkley],
            ),
            (
                "zero_shear",
                s.zero_shear,
                &[Model::Cross, Model::CarreauYasuda],
            ),
            ("infinite_shear", s.infinite_shear, &[Model::CarreauYasuda]),
            ("time", s.time, &[Model::CarreauYasuda]),
            ("transition", s.transition, &[Model::CarreauYasuda]),
            (
                "critical_stress",
                s.critical_stress,
                &[Model::Cross, Model::CrossWlf],
            ),
            ("yield_stress", s.yield_stress, &[Model::HerschelBulkley]),
            (
                "regularisation",
                s.regularisation,
                &[Model::HerschelBulkley],
            ),
            ("d1", s.d1, &[Model::CrossWlf]),
            ("d2", s.d2, &[Model::CrossWlf]),
            ("d3", s.d3, &[Model::CrossWlf]),
            ("a1", s.a1, &[Model::CrossWlf]),
            ("a2", s.a2, &[Model::CrossWlf]),
            (
                "pressure_coefficient",
                s.pressure_coefficient,
                &[
                    Model::PowerLaw,
                    Model::Cross,
                    Model::CarreauYasuda,
                    Model::HerschelBulkley,
                ],
            ),
        ];
        for (key, value, of) in given {
            crate::need!(
                value.is_none() || of.contains(&s.model),
                RHEOLOGY,
                "{at} `{key}` is not a key of model = \"{model}\""
            );
        }
        let positive = |key: &str, v: Option<f64>| -> Result<f64> {
            crate::need!(
                v.is_some_and(|v| v > 0.0 && v.is_finite()),
                RHEOLOGY,
                "{at} model = \"{model}\" needs `{key}` > 0"
            );
            Ok(v.unwrap_or(1.0))
        };
        let index = |v: Option<f64>| positive("index", v);
        let curve = match s.model {
            Model::PowerLaw => Curve::Power {
                k: positive("consistency", s.consistency)?,
                n: index(s.index)?,
            },
            Model::Cross => Curve::Cross {
                eta0: positive("zero_shear", s.zero_shear)?,
                tau: positive("critical_stress", s.critical_stress)?,
                n: index(s.index)?,
            },
            Model::CarreauYasuda => {
                let eta0 = positive("zero_shear", s.zero_shear)?;
                let inf = s.infinite_shear.unwrap_or(0.0);
                crate::need!(
                    (0.0..eta0).contains(&inf),
                    RHEOLOGY,
                    "{at} needs 0 ≤ infinite_shear < zero_shear"
                );
                Curve::Carreau {
                    eta0,
                    inf,
                    time: positive("time", s.time)?,
                    a: positive("transition", s.transition.or(Some(2.0)))?,
                    n: index(s.index)?,
                }
            }
            Model::HerschelBulkley => {
                let y = s.yield_stress.unwrap_or(-1.0);
                crate::need!(
                    y >= 0.0 && y.is_finite(),
                    RHEOLOGY,
                    "{at} model = \"{model}\" needs `yield_stress` ≥ 0"
                );
                Curve::Herschel {
                    yield_stress: y,
                    m: positive("regularisation", s.regularisation.or(Some(1000.0)))?,
                    k: positive("consistency", s.consistency)?,
                    n: index(s.index.or(Some(1.0)))?,
                }
            }
            Model::CrossWlf => {
                let d3 = s.d3.unwrap_or(0.0);
                crate::need!(d3 >= 0.0 && d3.is_finite(), RHEOLOGY, "{at} needs `d3` ≥ 0");
                crate::need!(
                    s.shift == Shift::None,
                    RHEOLOGY,
                    "{at} model = \"cross_wlf\" has its own change with the temperature: leave \
                     `shift` out"
                );
                Curve::CrossWlf {
                    d1: positive("d1", s.d1)?,
                    d2: positive("d2", s.d2)?,
                    d3,
                    a1: positive("a1", s.a1)?,
                    a2: positive("a2", s.a2)?,
                    tau: positive("critical_stress", s.critical_stress)?,
                    n: index(s.index)?,
                }
            }
        };
        if matches!(curve, Curve::Cross { n, .. } | Curve::CrossWlf { n, .. } if n >= 1.0) {
            crate::need!(
                false,
                RHEOLOGY,
                "{at} model = \"{model}\" needs 0 < index < 1"
            );
        }
        let shift_keys = [
            ("activation_energy", s.activation_energy, Shift::Arrhenius),
            ("c1", s.c1, Shift::Wlf),
            ("c2", s.c2, Shift::Wlf),
        ];
        for (key, value, of) in shift_keys {
            crate::need!(
                value.is_none() || s.shift == of,
                RHEOLOGY,
                "{at} `{key}` needs the matching `shift`"
            );
        }
        let reference = |what: &str| -> Result<f64> {
            crate::need!(
                s.reference_temperature
                    .is_some_and(|t| t > 0.0 && t.is_finite()),
                RHEOLOGY,
                "{at} shift = \"{what}\" needs `reference_temperature` > 0 (K)"
            );
            Ok(s.reference_temperature.unwrap_or(1.0))
        };
        let thermal = match s.shift {
            Shift::None => {
                crate::need!(
                    s.reference_temperature.is_none(),
                    RHEOLOGY,
                    "{at} `reference_temperature` without a `shift`"
                );
                Thermal::None
            }
            Shift::Arrhenius => {
                let t_ref = reference("arrhenius")?;
                crate::need!(
                    s.activation_energy
                        .is_some_and(|e| e >= 0.0 && e.is_finite()),
                    RHEOLOGY,
                    "{at} shift = \"arrhenius\" needs `activation_energy` ≥ 0 (J/mol)"
                );
                Thermal::Arrhenius {
                    e: s.activation_energy.unwrap_or(0.0),
                    t_ref,
                }
            }
            Shift::Wlf => Thermal::Wlf {
                t_ref: reference("wlf")?,
                c1: positive("c1", s.c1)?,
                c2: positive("c2", s.c2)?,
            },
        };
        let beta = s.pressure_coefficient.unwrap_or(0.0);
        crate::need!(
            beta >= 0.0 && beta.is_finite(),
            RHEOLOGY,
            "{at} needs `pressure_coefficient` ≥ 0"
        );
        let min = s.min.unwrap_or(0.0);
        let max = s.max.unwrap_or(CEILING);
        crate::need!(
            min >= 0.0 && max > min && max.is_finite(),
            RHEOLOGY,
            "{at} needs 0 ≤ min < max"
        );
        let relaxation = s.relaxation.unwrap_or(1.0);
        crate::need!(
            relaxation > 0.0 && relaxation <= 1.0,
            RHEOLOGY,
            "{at} needs 0 < relaxation ≤ 1"
        );
        Ok(Self {
            curve,
            thermal,
            beta,
            p_ref: s
                .reference_pressure
                .unwrap_or(crate::materials::DEFAULT_PRESSURE),
            rate_floor: positive("min_shear_rate", s.min_shear_rate.or(Some(1e-6)))?,
            min,
            max,
            no_flow: match s.no_flow_temperature {
                Some(_) => positive("no_flow_temperature", s.no_flow_temperature)?,
                None => 0.0,
            },
            relaxation,
        })
    }

    /// True when the viscosity follows the temperature.
    pub fn thermal(&self) -> bool {
        self.thermal != Thermal::None
            || matches!(self.curve, Curve::CrossWlf { .. })
            || self.no_flow > 0.0
    }

    /// True when the viscosity follows the pressure.
    pub fn piezo(&self) -> bool {
        self.beta > 0.0 || matches!(self.curve, Curve::CrossWlf { d3, .. } if d3 > 0.0)
    }

    /// The law as the kernels take it.
    fn kernel(&self) -> kernels::ViscosityLaw {
        let (curve, c) = match self.curve {
            Curve::Power { k, n } => (kernels::CURVE_POWER, [k, n, 0.0, 0.0, 0.0, 0.0, 0.0]),
            Curve::Cross { eta0, tau, n } => {
                (kernels::CURVE_CROSS, [eta0, tau, n, 0.0, 0.0, 0.0, 0.0])
            }
            Curve::Carreau {
                eta0,
                inf,
                time,
                a,
                n,
            } => (kernels::CURVE_CARREAU, [eta0, inf, time, a, n, 0.0, 0.0]),
            Curve::Herschel {
                yield_stress,
                m,
                k,
                n,
            } => (
                kernels::CURVE_HERSCHEL,
                [yield_stress, m, k, n, 0.0, 0.0, 0.0],
            ),
            Curve::CrossWlf {
                d1,
                d2,
                d3,
                a1,
                a2,
                tau,
                n,
            } => (kernels::CURVE_CROSS_WLF, [d1, d2, d3, a1, a2, tau, n]),
        };
        let (shift, s) = match self.thermal {
            Thermal::None => (kernels::SHIFT_NONE, [0.0; 3]),
            Thermal::Arrhenius { e, t_ref } => (kernels::SHIFT_ARRHENIUS, [e, t_ref, 0.0]),
            Thermal::Wlf { c1, c2, t_ref } => (kernels::SHIFT_WLF, [c1, c2, t_ref]),
        };
        kernels::ViscosityLaw {
            curve,
            c,
            shift,
            s,
            beta: self.beta,
            p_ref: self.p_ref,
            rate_floor: self.rate_floor,
            min: self.min,
            max: self.max,
            no_flow: self.no_flow,
        }
    }

    /// The largest viscosity (Pa s) the law returns.
    pub fn cap(&self) -> f64 {
        self.max
    }

    /// η (Pa s) at the shear rate `rate` (1/s), the temperature `t` (K) and
    /// the absolute pressure `p` (Pa).
    pub fn viscosity(&self, rate: f64, t: f64, p: f64) -> f64 {
        self.kernel().viscosity(rate, t, p)
    }
}

/// The phase of `[vof]` with a viscosity law: its number and the table.
pub(crate) fn phase(case: &FlowCase) -> Option<(usize, &RheologySection)> {
    (case.vof.phase.iter().enumerate()).find_map(|(i, p)| Some((i, p.rheology.as_ref()?)))
}

/// The law of the `[fluid]` material or of a phase of `[vof]`, if one has
/// one.
pub fn law(case: &FlowCase) -> Result<Option<Law>> {
    if let Some((i, s)) = phase(case) {
        return Law::new(s, &case.vof.phase[i].name).map(Some);
    }
    let Some(name) = case.fluid.material.as_deref() else {
        return Ok(None);
    };
    let m = crate::materials::lookup(name, &case.materials)?;
    m.rheology.as_ref().map(|s| Law::new(s, name)).transpose()
}

/// The viscosity of the law at the shear rate 1/s and the conditions of
/// `[fluid]`: the start value of a run and the reference of its Reynolds
/// numbers (`None`: the fluid has no law).
pub fn reference_viscosity(case: &FlowCase) -> Result<Option<f64>> {
    let (t, p) = conditions(case);
    Ok(law(case)?.map(|l| l.viscosity(1.0, t, p)))
}

/// The temperature (K) and the absolute pressure (Pa) at which a run
/// starts: the start temperature of `[energy]` when it is one number, else
/// the temperature of `[fluid]`; the operating pressure.
pub(crate) fn conditions(case: &FlowCase) -> (f64, f64) {
    let cond = case.fluid.conditions();
    let t = match case.energy.as_ref().map(|e| &e.initial) {
        Some(crate::expr::Scalar::Number(t)) => *t,
        _ => cond.temperature,
    };
    (t, cond.pressure)
}

/// Checks a case whose fluid has a viscosity law (RHE001, RHE002).
pub fn validate(case: &FlowCase) -> Result<()> {
    // a law on the material of a region: this stage knows one fluid
    for (name, r) in &case.regions {
        let Some(m) = r.material.as_deref() else {
            continue;
        };
        let has = crate::materials::lookup(m, &case.materials)
            .ok()
            .is_some_and(|m| m.rheology.is_some());
        crate::need!(
            !has || r.kind == RegionKind::Solid,
            RHEOLOGY_UNSUPPORTED,
            "[regions.{name}] the material `{m}` has a viscosity law ([materials.{m}.rheology]): \
             this version takes it for the fluid of [fluid] only"
        );
    }
    // the laws of the phases of [vof] (step 41, P2)
    let laws = case.vof.phase.iter().filter(|p| p.rheology.is_some());
    if laws.clone().count() == 2 {
        // two melts (step 41, P8)
        let one = |p: &crate::vof::PhaseSection| {
            (p.rheology.as_ref()).is_none_or(|r| r.relaxation.is_none_or(|w| w == 1.0))
        };
        crate::need!(
            case.vof.phase.iter().all(|p| p.cure.is_none()
                && p.crystallisation.is_none()
                && p.pvt.is_none()
                && one(p))
                && case.vof.venting.is_none(),
            RHEOLOGY_UNSUPPORTED,
            "[[vof.phase]] rheology in both phases does not work yet with: `cure`, \
             `crystallisation`, `pvt`, [vof.venting], a `relaxation` below 1"
        );
    }
    for p in laws {
        crate::need!(
            p.viscosity == 0.0,
            RHEOLOGY,
            "[[vof.phase]] `{}`: viscosity beside rheology: the law gives the viscosity, leave \
             `viscosity` out",
            p.name
        );
        crate::need!(
            p.melting.is_none(),
            RHEOLOGY_UNSUPPORTED,
            "[[vof.phase]] `{}`: a viscosity law does not work yet with: a phase that melts",
            p.name
        );
    }
    let fluid_law = case
        .fluid
        .material
        .as_deref()
        .and_then(|m| crate::materials::lookup(m, &case.materials).ok())
        .is_some_and(|m| m.rheology.is_some());
    if law(case)?.is_none() {
        return Ok(());
    }
    crate::need!(
        case.fluid.viscosity.is_none() || !fluid_law,
        RHEOLOGY,
        "[fluid] viscosity beside a material with a viscosity law: the law gives the viscosity, \
         leave `viscosity` out"
    );
    let mut no: Vec<&str> = Vec::new();
    let mut add = |on: bool, what: &'static str| {
        if on {
            no.push(what);
        }
    };
    add(
        case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar,
        "a turbulence model",
    );
    add(case.les.is_some(), "[les]");
    add(
        !case.vof.is_empty() && fluid_law,
        "[vof] (there a phase has the law: [[vof.phase]] rheology)",
    );
    add(
        phase(case).is_some() && case.time.is_none(),
        "a steady run with [vof]",
    );
    add(!case.two_fluid.is_empty(), "[two_fluid]");
    add(case.species.is_some(), "[species]");
    add(!case.regions.is_empty(), "[regions]");
    add(
        !crate::melting::regions(case).is_empty(),
        "a material that melts ([materials.<name>.melting])",
    );
    add(
        case.time
            .as_ref()
            .is_some_and(|t| t.scheme.is_runge_kutta()),
        "a Runge–Kutta scheme",
    );
    add(
        case.solver.algorithm(case.time.is_some()) == crate::simplec::Algorithm::Coupled,
        "the coupled algorithm ([solver] algorithm = \"coupled\")",
    );
    add(crate::density::wanted(case), "a variable density");
    crate::need!(
        no.is_empty(),
        RHEOLOGY_UNSUPPORTED,
        "a viscosity law ([materials.<name>.rheology]) does not work yet with: {}",
        no.join("; ")
    );
    Ok(())
}

/// The cell fields of the output.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RheologyFields {
    /// η per cell (Pa s).
    pub viscosity: Vec<f64>,
    /// γ̇ per cell (1/s).
    pub shear_rate: Vec<f64>,
}

impl RheologyFields {
    /// The cell fields of the output.
    pub fn output(&self) -> [(&'static str, &[f64]); 2] {
        [
            ("viscosity", self.viscosity.as_slice()),
            ("shear_rate", self.shear_rate.as_slice()),
        ]
    }
}

/// The viscosity law of a flow.
#[derive(Debug, Clone)]
pub struct Rheology {
    law: Law,
    /// The temperature of a run without an energy equation (K).
    temperature: f64,
    /// What turns the solver's pressure into the absolute one (Pa).
    operating_pressure: f64,
    /// η of the law of the last update per face (the under-relaxation),
    /// η and γ̇ per cell (device).
    bufs: Option<[Buf; 3]>,
    /// The device has newer fields than the host.
    newer: bool,
    /// With `[vof]`: the phase that has the law, and the viscosity of the
    /// other one (Pa s).
    phase: Option<(usize, f64)>,
    /// Two melts: the law of the other phase (step 41, P8).
    other: Option<Law>,
}

/// The law of the second phase of `[vof]`, if both have one.
fn second(case: &FlowCase) -> Result<Option<Law>> {
    let [first, p] = case.vof.phase.as_slice() else {
        return Ok(None);
    };
    match (&first.rheology, &p.rheology) {
        (Some(_), Some(s)) => Law::new(s, &p.name).map(Some),
        _ => Ok(None),
    }
}

/// The viscosity at 1/s of the second of two melts ([`reference_viscosity`]
/// has that of the first).
pub(crate) fn second_viscosity(case: &FlowCase) -> Result<Option<f64>> {
    let (t, p) = conditions(case);
    Ok(second(case)?.map(|l| l.viscosity(1.0, t, p)))
}

/// Gives `fl` the viscosity law of the case's fluid (nothing without one).
pub fn attach(fl: &mut Flow, case: &FlowCase) -> Result<()> {
    let Some(law) = law(case)? else {
        return Ok(());
    };
    crate::need!(
        fl.dev.comm().is_none(),
        RHEOLOGY_UNSUPPORTED,
        "a viscosity law ([materials.<name>.rheology]) does not work yet with: several ranks"
    );
    let (temperature, operating_pressure) = conditions(case);
    fl.rheology = Some(Box::new(Rheology {
        law,
        temperature,
        operating_pressure,
        bufs: None,
        newer: false,
        phase: phase(case).map(|(i, _)| (i, case.vof.phase[1 - i].viscosity)),
        other: second(case)?,
    }));
    Ok(())
}

/// The viscosity of the current velocity gradients, temperature and
/// pressure into the face viscosity of the momentum equations, before a
/// momentum solve (nothing in a flow without a law).
pub fn update(fl: &mut Flow) -> Result<()> {
    let Some(mut r) = fl.rheology.take() else {
        return Ok(());
    };
    let out = refresh(fl, &mut r);
    fl.rheology = Some(r);
    out
}

/// The largest factor by which the viscosity of a face changes in one outer
/// iteration of a steady run: a run that starts from a uniform velocity has
/// no shear inside and all of it at the walls, a jump of the viscosity that
/// the deferred part of the stress does not take in one step.
const STEADY_STEP: f64 = 2.0;

fn refresh(fl: &mut Flow, r: &mut Rheology) -> Result<()> {
    let (t0, p0) = (r.temperature, r.operating_pressure);
    let [last, cells, rate] = match r.bufs {
        Some(b) => b,
        None => {
            let (nc, nf) = (fl.disc.n_cells, fl.disc.n_faces);
            let b = [fl.dev.alloc(nf)?, fl.dev.alloc(nc)?, fl.dev.alloc(nc)?];
            // the first update starts from the value the run started with
            fl.dev.fill(b[0], r.law.viscosity(1.0, t0, p0))?;
            r.bufs = Some(b);
            b
        }
    };
    let laws = || std::iter::once(&r.law).chain(&r.other);
    let t = (fl.scalars.as_ref().filter(|_| laws().any(Law::thermal))).and_then(|s| s.energy_phi());
    fl.dev.plastics(&PlasticsOp::Viscosity {
        law: r.law.kernel(),
        grad_u: fl.f.grad_u,
        u: fl.f.u,
        ub: fl.f.ub,
        t: (t, t0),
        p: (laws().any(Law::piezo).then_some(fl.f.p), p0),
        // the factors of a phase that crystallises (step 41, P4) or cures
        // (P7)
        grown: (fl.crystallisation.as_deref()).and_then(|c| c.viscosity_factors()),
        cured: (fl.cure.as_deref()).and_then(|c| c.viscosity_factors()),
        relax: r.law.relaxation,
        limit: if fl.transient { 0.0 } else { STEADY_STEP },
        mixed: match (r.phase, fl.vof.as_deref()) {
            (Some((i, other)), Some(v)) => Some((v.alpha_face_buffer(), i, other)),
            _ => None,
        },
        both: match (&r.other, fl.vof.as_deref()) {
            (Some(l), Some(v)) => Some((l.kernel(), v.alpha)),
            _ => None,
        },
        last,
        cells,
        rate,
    })?;
    r.newer = true;
    Ok(())
}

/// The friction heat of a melt beside a gas, per cell (W/m³): what the
/// viscous stresses of the momentum rows take from the motion, face by face,
/// μ_f (u_N − u_P)² S/d. `None` without a melt in `[vof]`.
///
/// The dissipation of the cell gradients, μ ∇u:∇u, fails here: a frozen cell
/// beside flowing melt has a gradient (from its outer face) and the viscosity
/// cap, and so a heat that no stress does. The face form has the stress that
/// the rows hold. A face at the cap of the law makes no heat: what moves
/// there is the creep of the cap, not a flow of the melt, and a residual of
/// the solver of a millimetre per second would heat the frozen layer by
/// hundreds of kelvin. The heat of a face goes to its two cells by the melt they
/// hold, so that the gas, which has no heat capacity to speak of, takes none.
pub(crate) fn friction_heat(fl: &mut Flow) -> Result<Option<Vec<f64>>> {
    let Some(r) = fl.rheology.as_deref() else {
        return Ok(None);
    };
    let Some((phase, _)) = r.phase else {
        return Ok(None);
    };
    let cap = 0.5 * (r.other.as_ref()).map_or(r.law.cap(), |o| o.cap().min(r.law.cap()));
    let two = r.other.is_some();
    let mut down = |b: crate::device::Buf3| -> Result<[Vec<f64>; 3]> {
        Ok([
            fl.dev.download(b.x)?,
            fl.dev.download(b.y)?,
            fl.dev.download(b.z)?,
        ])
    };
    let (u, ub) = (down(fl.f.u)?, down(fl.f.ub)?);
    let face = fl.dev.face_viscosity();
    let mu = fl.dev.download(face)?;
    let Some(v) = fl.vof.as_deref() else {
        return Ok(None);
    };
    let d = &fl.disc;
    let nc = d.n_cells;
    let ni = d.n_faces - ub[0].len();
    let melt = |c: usize| {
        let a = v.alpha_host[c].clamp(0.0, 1.0);
        if two {
            return 1.0;
        }
        if phase == 0 { a } else { 1.0 - a }
    };
    let mut heat = vec![0.0; nc];
    for f in 0..d.n_faces {
        if mu[f] >= cap {
            continue;
        }
        let o = d.owner[f] as usize;
        if f >= ni {
            let b = f - ni;
            if fl.bc.mom_kind[b] == foehncraft_kernels::flow::MOM_FIXED {
                let sq: f64 = (0..3).map(|i| (ub[i][b] - u[i][o]).powi(2)).sum();
                heat[o] += mu[f] * d.dgeo[f] * sq;
            }
            continue;
        }
        let n = d.neighbour[f] as usize;
        let sq: f64 = (0..3).map(|i| (u[i][n] - u[i][o]).powi(2)).sum();
        let e = mu[f] * d.dgeo[f] * sq;
        let (a, b) = (melt(o), melt(n));
        let share = if a + b > 1e-6 { a / (a + b) } else { 0.5 };
        heat[o] += share * e;
        // (a periodic face stands once on each side, a face to another
        // rank once on each rank)
        if f < d.periodic && n < nc {
            heat[n] += (1.0 - share) * e;
        }
    }
    for (h, v) in heat.iter_mut().zip(&d.cell_volume) {
        *h /= v;
    }
    Ok(Some(heat))
}

/// The host copies of the viscosity for the output, if the device has
/// newer ones: per face what the forces and y⁺ read, per cell the fields.
pub(crate) fn refresh_fields(fl: &mut Flow) -> Result<()> {
    let Some(r) = fl.rheology.as_deref_mut() else {
        return Ok(());
    };
    let Some([_, cells, rate]) = r.bufs.filter(|_| r.newer) else {
        return Ok(());
    };
    r.newer = false;
    let face = fl.dev.face_viscosity();
    fl.phys.mu_face = Some(Arc::new(fl.dev.download(face)?));
    fl.phys.rheology = Some(Arc::new(RheologyFields {
        viscosity: fl.dev.download(cells)?,
        shear_rate: fl.dev.download(rate)?,
    }));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Gas constant, J/(mol K).
    const R: f64 = 8.314_462_618;

    fn section(model: Model) -> RheologySection {
        RheologySection {
            model,
            ..Default::default()
        }
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12 * b.abs().max(1e-300), "{a} vs {b}");
    }

    #[test]
    fn power_law_follows_its_slope() {
        let s = RheologySection {
            consistency: Some(2.0),
            index: Some(0.5),
            ..section(Model::PowerLaw)
        };
        let l = Law::new(&s, "m").unwrap();
        close(l.viscosity(4.0, 300.0, 1e5), 1.0);
        close(l.viscosity(100.0, 500.0, 9e7), 0.2);
        assert!(!l.thermal() && !l.piezo());
        // nothing shears: the floor of the shear rate keeps it finite
        close(l.viscosity(0.0, 300.0, 1e5), 2.0 * 1e3);
    }

    #[test]
    fn below_the_no_flow_temperature_the_law_returns_its_cap() {
        let s = RheologySection {
            consistency: Some(2.0),
            index: Some(0.5),
            max: Some(1.0e6),
            no_flow_temperature: Some(400.0),
            ..section(Model::PowerLaw)
        };
        let l = Law::new(&s, "m").unwrap();
        assert!(l.thermal());
        close(l.viscosity(4.0, 400.0, 1e5), 1.0);
        close(l.viscosity(4.0, 399.9, 1e5), 1.0e6);
        close(l.cap(), 1.0e6);
        let bad = RheologySection {
            no_flow_temperature: Some(-1.0),
            ..s
        };
        assert!(Law::new(&bad, "m").is_err());
    }

    #[test]
    fn cross_has_a_plateau_and_a_power_law_end() {
        let s = RheologySection {
            zero_shear: Some(1000.0),
            critical_stress: Some(1e4),
            index: Some(0.3),
            ..section(Model::Cross)
        };
        let l = Law::new(&s, "m").unwrap();
        assert!((l.viscosity(1e-6, 300.0, 1e5) / 1000.0 - 1.0).abs() < 1e-4);
        // η₀ γ̇ = τ*: half of the plateau
        close(l.viscosity(10.0, 300.0, 1e5), 500.0);
        // far above: η → τ*¹⁻ⁿ η₀ⁿ γ̇ⁿ⁻¹
        let (a, b) = (l.viscosity(1e7, 300.0, 1e5), l.viscosity(1e8, 300.0, 1e5));
        assert!(((a / b).log10() - 0.7).abs() < 1e-3);
    }

    #[test]
    fn carreau_is_the_yasuda_law_with_two() {
        let s = RheologySection {
            zero_shear: Some(50.0),
            infinite_shear: Some(0.5),
            time: Some(2.0),
            index: Some(0.4),
            ..section(Model::CarreauYasuda)
        };
        let l = Law::new(&s, "m").unwrap();
        let exact = 0.5 + 49.5 * (1.0f64 + 36.0).powf(-0.3);
        close(l.viscosity(3.0, 300.0, 1e5), exact);
        assert!(l.viscosity(1e12, 300.0, 1e5) < 0.5001);
    }

    #[test]
    fn herschel_bulkley_carries_the_yield_stress() {
        let s = RheologySection {
            yield_stress: Some(10.0),
            consistency: Some(2.0),
            ..section(Model::HerschelBulkley)
        };
        let l = Law::new(&s, "m").unwrap();
        // a Bingham fluid well above the smoothing: τ = τ_y + K γ̇
        close(l.viscosity(5.0, 300.0, 1e5) * 5.0, 20.0);
        // at rest it creeps with τ_y m + K
        assert!((l.viscosity(1e-9, 300.0, 1e5) / (10.0 * 1000.0 + 2.0) - 1.0).abs() < 1e-3);
    }

    #[test]
    fn the_shift_keeps_the_stress() {
        let base = RheologySection {
            zero_shear: Some(1000.0),
            critical_stress: Some(1e4),
            index: Some(0.3),
            shift: Shift::Arrhenius,
            activation_energy: Some(5e4),
            reference_temperature: Some(500.0),
            pressure_coefficient: Some(2e-8),
            ..section(Model::Cross)
        };
        let l = Law::new(&base, "m").unwrap();
        assert!(l.thermal() && l.piezo());
        let p0 = crate::materials::DEFAULT_PRESSURE;
        close(l.viscosity(10.0, 500.0, p0), 500.0);
        let a = (5e4 / R * (1.0 / 480.0 - 1.0 / 500.0)).exp() * (2e-8f64 * 5e7).exp();
        // the same stress at γ̇/a: the viscosity is a times as large
        close(l.viscosity(10.0 / a, 480.0, p0 + 5e7), 500.0 * a);
        let w = RheologySection {
            shift: Shift::Wlf,
            activation_energy: None,
            pressure_coefficient: None,
            c1: Some(8.86),
            c2: Some(101.6),
            ..base
        };
        let l = Law::new(&w, "m").unwrap();
        let a = 10f64.powf(-8.86 * 20.0 / 121.6);
        // on the plateau, which the Cross law reaches to 1e-5 at this rate
        let ratio = l.viscosity(1e-6, 520.0, p0) / l.viscosity(1e-6, 500.0, p0);
        assert!((ratio / a - 1.0).abs() < 1e-4, "{ratio} vs {a}");
        // glass: the ceiling
        close(l.viscosity(1.0, 390.0, p0), CEILING);
    }

    #[test]
    fn cross_wlf_moves_with_temperature_and_pressure() {
        let s = RheologySection {
            d1: Some(1e12),
            d2: Some(373.0),
            d3: Some(2e-7),
            a1: Some(25.0),
            a2: Some(51.6),
            critical_stress: Some(3e4),
            index: Some(0.25),
            ..section(Model::CrossWlf)
        };
        let l = Law::new(&s, "m").unwrap();
        assert!(l.thermal() && l.piezo());
        let eta0 = |t: f64, p: f64| {
            let ts = 373.0 + 2e-7 * p;
            1e12 * (-25.0 * (t - ts) / (51.6 + 2e-7 * p + t - ts)).exp()
        };
        let e = eta0(500.0, 5e7);
        close(
            l.viscosity(100.0, 500.0, 5e7),
            e / (1.0 + (e * 100.0 / 3e4).powf(0.75)),
        );
        // hotter is thinner, more pressure is thicker
        assert!(l.viscosity(1.0, 520.0, 1e5) < l.viscosity(1.0, 500.0, 1e5));
        assert!(l.viscosity(1.0, 500.0, 1e8) > l.viscosity(1.0, 500.0, 1e5));
        // below T*: the ceiling
        close(l.viscosity(1.0, 360.0, 1e5), CEILING);
    }

    #[test]
    fn two_melts_have_two_laws() {
        let dir = std::env::temp_dir();
        let read = |t: &str| FlowCase::from_toml(t, &dir).unwrap();
        let text = include_str!("../../../examples/cases/flow/two_melts_layers.toml");
        let case = read(text);
        // the start values at 1/s: K1 and K2
        validate(&case).unwrap();
        close(reference_viscosity(&case).unwrap().unwrap(), 5000.0);
        close(second_viscosity(&case).unwrap().unwrap(), 2000.0);
        // one law: the other phase keeps its constant
        let (head, tail) = text.split_once("[vof.phase.rheology]").unwrap();
        let rest = tail.split_once("[[vof.phase]]").unwrap().1;
        let one = format!("{head}viscosity = 10.0\n[[vof.phase]]{rest}");
        let case = read(&one);
        assert!(second(&case).unwrap().is_none());
        // two melts with an under-relaxation are refused
        let bad = text.replacen("index = 0.4", "index = 0.4\nrelaxation = 0.5", 1);
        let e = FlowCase::from_toml(&bad, &dir)
            .and_then(|c| validate(&c))
            .unwrap_err();
        assert_eq!(crate::diag::of_error(&e).code, "RHE002");
    }

    #[test]
    fn wrong_keys_are_refused() {
        let code = |s: &RheologySection| crate::diag::of_error(&Law::new(s, "m").unwrap_err()).code;
        // nothing given
        assert_eq!(code(&section(Model::PowerLaw)), "RHE001");
        // a key of another law
        let s = RheologySection {
            consistency: Some(1.0),
            index: Some(0.5),
            d1: Some(1.0),
            ..section(Model::PowerLaw)
        };
        assert_eq!(code(&s), "RHE001");
        // a shift without its reference
        let s = RheologySection {
            consistency: Some(1.0),
            index: Some(0.5),
            shift: Shift::Arrhenius,
            activation_energy: Some(1e4),
            ..section(Model::PowerLaw)
        };
        assert_eq!(code(&s), "RHE001");
        // the Cross law thins
        let s = RheologySection {
            zero_shear: Some(1.0),
            critical_stress: Some(1.0),
            index: Some(1.2),
            ..section(Model::Cross)
        };
        assert_eq!(code(&s), "RHE001");
    }

    /// `[vof] full_stress` picks the solver settings of a thick melt by its
    /// law; without one it is refused.
    #[test]
    fn the_whole_stress_needs_a_thick_melt() {
        let dir =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
        let text = std::fs::read_to_string(dir.join("gas_assist_slit.toml")).unwrap();
        assert!(FlowCase::from_toml(&text, &dir).is_ok());
        let (head, rest) = text.split_once("[vof.phase.rheology]").unwrap();
        let rest = rest.split_once("[[vof.phase]]").unwrap().1;
        let thin = format!("{head}viscosity = 1000.0\n[[vof.phase]]{rest}");
        let case = FlowCase::from_toml(&thin, &dir);
        let e = case
            .and_then(|c| crate::vof::validate(&c))
            .expect_err("full_stress without a law");
        assert_eq!(crate::diag::of_error(&e).code, "VOF001");
    }

    #[test]
    fn the_shear_rate_of_simple_shear_and_of_stretching() {
        // u = γ̇ y; u = ε x, v = −ε y
        close(
            kernels::shear_rate(&[[0.0, 3.0, 0.0], [0.0; 3], [0.0; 3]]),
            3.0,
        );
        close(
            kernels::shear_rate(&[[2.0, 0.0, 0.0], [0.0, -2.0, 0.0], [0.0; 3]]),
            4.0,
        );
    }
}
