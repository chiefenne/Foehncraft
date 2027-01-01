//! The viscosity of a melt, a paste or a solution by shear rate, temperature
//! and pressure, as a case gives it (step 41, stage P1; L24, D550): the
//! `rheology` table of a material and the checked law. The particles and the
//! finite volumes read the same table.
//!
//! The fluid stays a generalised Newtonian one: the stress is
//! τ = η(γ̇, T, p) (∇u + ∇uᵀ) with the shear rate γ̇ = √(2 D:D),
//! D = ½ (∇u + ∇uᵀ). The laws:
//!
//! - `power_law`: η = K γ̇ⁿ⁻¹ (Ostwald and de Waele);
//! - `cross`: η = η∞ + (η₀ − η∞) / (1 + (η₀ γ̇/τ*)¹⁻ⁿ) (Cross 1965);
//! - `carreau_yasuda`: η = η∞ + (η₀ − η∞) (1 + (λ γ̇)ᵃ)^((n−1)/a) (Carreau
//!   1972, Yasuda 1981; a = 2 is Carreau's law);
//! - `herschel_bulkley`: η = τ_y (1 − e^(−m γ̇))/γ̇ + K γ̇ⁿ⁻¹, the yield stress
//!   made smooth after Papanastasiou (1987); n = 1 is a Bingham fluid;
//! - `casson`: √η = √η_p + √(τ_y (1 − e^(−m γ̇))/γ̇) (Casson 1959), smooth in
//!   the same way;
//! - `cross_wlf`: the Cross law with η₀(T, p) = D₁ exp(−A₁ (T − T*)/(A₂ + T −
//!   T*)), T* = D₂ + D₃ p, A₂ = Ã₂ + D₃ p (Williams, Landel and Ferry 1955),
//!   the form in which the viscosity of thermoplastic melts is usually
//!   published.
//!
//! All but the last take the temperature and the pressure by a shift of the
//! whole curve along the line of constant stress (time–temperature
//! superposition): η(γ̇, T, p) = a η_ref(a γ̇) with a = a_T(T) e^(β (p − p_ref)),
//! a_T after Arrhenius, exp(E/R (1/T − 1/T_ref)), or after Williams, Landel
//! and Ferry, 10^(−C₁ (T − T_ref)/(C₂ + T − T_ref)).

use crate::{Error, codes};
use foehncraft_kernels::plastics as kernels;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// The pressure (Pa) at which the values of a law hold unless it says so.
const PRESSURE: f64 = 101_325.0;

/// Ends the function with an error of the table unless the condition holds.
macro_rules! need {
    ($cond:expr, $($fmt:tt)+) => {
        if !$cond {
            return Err(Error::new(codes::RHEOLOGY, format!($($fmt)+)));
        }
    };
}

/// The largest viscosity a law returns when the case sets no `max` (Pa s):
/// far above any melt, and still a number the matrices take.
const CEILING: f64 = 1e12;

/// The law of `[materials.<name>.rheology]`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Model {
    /// η = K γ̇ⁿ⁻¹.
    #[default]
    PowerLaw,
    /// η = η∞ + (η₀ − η∞) / (1 + (η₀ γ̇/τ*)¹⁻ⁿ).
    Cross,
    /// η = η∞ + (η₀ − η∞) (1 + (λ γ̇)ᵃ)^((n−1)/a).
    CarreauYasuda,
    /// η = τ_y (1 − e^(−m γ̇))/γ̇ + K γ̇ⁿ⁻¹.
    HerschelBulkley,
    /// √η = √η_p + √(τ_y (1 − e^(−m γ̇))/γ̇).
    Casson,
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
            Self::Casson => "casson",
            Self::CrossWlf => "cross_wlf",
        }
    }
}

/// How the curve of a law moves with the temperature.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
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
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct RheologySection {
    /// The law: `"power_law"`, `"cross"`, `"carreau_yasuda"`,
    /// `"herschel_bulkley"`, `"casson"` or `"cross_wlf"`.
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
    /// Viscosity at very high shear rates η∞ (Pa s) of `cross` and
    /// `carreau_yasuda`; default 0.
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
    /// Yield stress τ_y (Pa) of `herschel_bulkley` and `casson`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yield_stress: Option<f64>,
    /// Plastic viscosity η_p (Pa s) of `casson`: what remains at high shear
    /// rates.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub plastic_viscosity: Option<f64>,
    /// The time m (s) that makes the yield stress of `herschel_bulkley` and
    /// `casson` smooth (default 1000 s): below γ̇ ≈ 1/m the fluid creeps with
    /// the viscosity τ_y m.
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
        inf: f64,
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
    Casson {
        yield_stress: f64,
        m: f64,
        plastic: f64,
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
    pub fn new(s: &RheologySection, name: &str) -> Result<Self, Error> {
        let at = format!("[materials.{name}.rheology]");
        let model = s.model.as_str();
        // every key belongs to some laws: one of another law is a mistake
        // the run must not pass over
        let given: [(&str, Option<f64>, &[Model]); 16] = [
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
            (
                "infinite_shear",
                s.infinite_shear,
                &[Model::Cross, Model::CarreauYasuda],
            ),
            ("time", s.time, &[Model::CarreauYasuda]),
            ("transition", s.transition, &[Model::CarreauYasuda]),
            (
                "critical_stress",
                s.critical_stress,
                &[Model::Cross, Model::CrossWlf],
            ),
            (
                "yield_stress",
                s.yield_stress,
                &[Model::HerschelBulkley, Model::Casson],
            ),
            ("plastic_viscosity", s.plastic_viscosity, &[Model::Casson]),
            (
                "index",
                s.index,
                &[
                    Model::PowerLaw,
                    Model::Cross,
                    Model::CarreauYasuda,
                    Model::HerschelBulkley,
                    Model::CrossWlf,
                ],
            ),
            (
                "regularisation",
                s.regularisation,
                &[Model::HerschelBulkley, Model::Casson],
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
                    Model::Casson,
                ],
            ),
        ];
        for (key, value, of) in given {
            need!(
                value.is_none() || of.contains(&s.model),
                "{at} `{key}` is not a key of model = \"{model}\""
            );
        }
        let positive = |key: &str, v: Option<f64>| -> Result<f64, Error> {
            need!(
                v.is_some_and(|v| v > 0.0 && v.is_finite()),
                "{at} model = \"{model}\" needs `{key}` > 0"
            );
            Ok(v.unwrap_or(1.0))
        };
        let index = |v: Option<f64>| positive("index", v);
        let infinite = || -> Result<f64, Error> {
            let inf = s.infinite_shear.unwrap_or(0.0);
            need!(
                inf >= 0.0 && s.zero_shear.is_some_and(|eta0| inf < eta0),
                "{at} needs 0 ≤ infinite_shear < zero_shear"
            );
            Ok(inf)
        };
        let yielding = || -> Result<f64, Error> {
            let y = s.yield_stress.unwrap_or(-1.0);
            need!(
                y >= 0.0 && y.is_finite(),
                "{at} model = \"{model}\" needs `yield_stress` ≥ 0"
            );
            Ok(y)
        };
        let smooth = || positive("regularisation", s.regularisation.or(Some(1000.0)));
        let curve = match s.model {
            Model::PowerLaw => Curve::Power {
                k: positive("consistency", s.consistency)?,
                n: index(s.index)?,
            },
            Model::Cross => Curve::Cross {
                eta0: positive("zero_shear", s.zero_shear)?,
                inf: infinite()?,
                tau: positive("critical_stress", s.critical_stress)?,
                n: index(s.index)?,
            },
            Model::CarreauYasuda => {
                let eta0 = positive("zero_shear", s.zero_shear)?;
                Curve::Carreau {
                    eta0,
                    inf: infinite()?,
                    time: positive("time", s.time)?,
                    a: positive("transition", s.transition.or(Some(2.0)))?,
                    n: index(s.index)?,
                }
            }
            Model::HerschelBulkley => Curve::Herschel {
                yield_stress: yielding()?,
                m: smooth()?,
                k: positive("consistency", s.consistency)?,
                n: index(s.index.or(Some(1.0)))?,
            },
            Model::Casson => Curve::Casson {
                yield_stress: yielding()?,
                m: smooth()?,
                plastic: positive("plastic_viscosity", s.plastic_viscosity)?,
            },
            Model::CrossWlf => {
                let d3 = s.d3.unwrap_or(0.0);
                need!(d3 >= 0.0 && d3.is_finite(), "{at} needs `d3` ≥ 0");
                need!(
                    s.shift == Shift::None,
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
            need!(false, "{at} model = \"{model}\" needs 0 < index < 1");
        }
        let shift_keys = [
            ("activation_energy", s.activation_energy, Shift::Arrhenius),
            ("c1", s.c1, Shift::Wlf),
            ("c2", s.c2, Shift::Wlf),
        ];
        for (key, value, of) in shift_keys {
            need!(
                value.is_none() || s.shift == of,
                "{at} `{key}` needs the matching `shift`"
            );
        }
        let reference = |what: &str| -> Result<f64, Error> {
            need!(
                s.reference_temperature
                    .is_some_and(|t| t > 0.0 && t.is_finite()),
                "{at} shift = \"{what}\" needs `reference_temperature` > 0 (K)"
            );
            Ok(s.reference_temperature.unwrap_or(1.0))
        };
        let thermal = match s.shift {
            Shift::None => {
                need!(
                    s.reference_temperature.is_none(),
                    "{at} `reference_temperature` without a `shift`"
                );
                Thermal::None
            }
            Shift::Arrhenius => {
                let t_ref = reference("arrhenius")?;
                need!(
                    s.activation_energy
                        .is_some_and(|e| e >= 0.0 && e.is_finite()),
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
        need!(
            beta >= 0.0 && beta.is_finite(),
            "{at} needs `pressure_coefficient` ≥ 0"
        );
        let min = s.min.unwrap_or(0.0);
        let max = s.max.unwrap_or(CEILING);
        need!(
            min >= 0.0 && max > min && max.is_finite(),
            "{at} needs 0 ≤ min < max"
        );
        let relaxation = s.relaxation.unwrap_or(1.0);
        need!(
            relaxation > 0.0 && relaxation <= 1.0,
            "{at} needs 0 < relaxation ≤ 1"
        );
        Ok(Self {
            curve,
            thermal,
            beta,
            p_ref: s.reference_pressure.unwrap_or(PRESSURE),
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
    pub fn kernel(&self) -> kernels::ViscosityLaw {
        let (curve, c) = match self.curve {
            Curve::Power { k, n } => (kernels::CURVE_POWER, [k, n, 0.0, 0.0, 0.0, 0.0, 0.0]),
            Curve::Cross { eta0, inf, tau, n } => {
                (kernels::CURVE_CROSS, [eta0, tau, n, inf, 0.0, 0.0, 0.0])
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
            Curve::Casson {
                yield_stress,
                m,
                plastic,
            } => (
                kernels::CURVE_CASSON,
                [yield_stress, m, plastic, 0.0, 0.0, 0.0, 0.0],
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
