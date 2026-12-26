//! The specific volume of a melt by pressure and temperature (step 41,
//! stage P3): what a melt gives way to the packing pressure and how it
//! shrinks as it cools.
//!
//! Two laws:
//!
//! | `model` | v(T, p) |
//! |---|---|
//! | `constant` | v_ref exp(β (T − T_ref) − κ (p − p_ref)): a constant compressibility κ and a constant expansion β |
//! | `tait` | v₀(T) (1 − C ln(1 + p/B(T))) + v_t(T, p), C = 0.0894: the two-domain Tait equation |
//!
//! The two domains of the Tait equation are the melt and the solid, parted
//! by the transition temperature T_t(p) = b5 + b6 p (the glass transition
//! of an amorphous polymer, the crystallisation temperature of a
//! semi-crystalline one):
//!
//! - above it v₀ = b1m + b2m (T − b5), B = b3m exp(−b4m (T − b5)), v_t = 0;
//! - below it v₀ = b1s + b2s (T − b5), B = b3s exp(−b4s (T − b5)) and
//!   v_t = b7 exp(b8 (T − b5) − b9 p), the volume that the crystals take
//!   away (0 for an amorphous polymer).
//!
//! p is the pressure above the reference pressure (the air outside), as the
//! measurements of the specific volume are fitted. The form is that of the
//! textbooks (Chiang, Hieber & Wang, Polymer Engineering and Science 31
//! (1991) 116; Zoller's fits of the Tait equation to the melt and the
//! solid).
//!
//! The mould is not rigid: `mould_compliance` (1/Pa) is the share by which
//! the gap of the cavity widens per pascal of melt pressure (the compliance
//! C_m of a mould, in metres per pascal, over the gap height). The mesh
//! keeps the shape at rest; a kilogram of melt then takes the room
//! v(T, p)/(1 + C p) of it, so a mould that gives stores melt under
//! pressure and hands it back as the pressure falls.
//!
//! The law is evaluated per cell in every pressure solve.

use anyhow::Result;
use foehncraft_kernels::plastics as kernels;
use serde::{Deserialize, Serialize};

/// The law of `[[vof.phase]] pvt`.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum Model {
    /// A constant compressibility and a constant thermal expansion.
    #[default]
    Constant,
    /// The two-domain Tait equation.
    Tait,
}

impl Model {
    fn as_str(self) -> &'static str {
        match self {
            Self::Constant => "constant",
            Self::Tait => "tait",
        }
    }
}

/// `[vof.phase.pvt]`: the specific volume of a phase by pressure and
/// temperature (a melt in the packing stage of a moulding; step 41, P3).
/// The phase then gives way to the pressure and shrinks as it cools; its
/// `density` stays the density of its inertia and of its heat capacity.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct PvtSection {
    /// The law: `"constant"` (default) or `"tait"`.
    pub model: Model,
    /// Compressibility κ (1/Pa) of `constant`: the volume falls by κ per
    /// pascal.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub compressibility: Option<f64>,
    /// Thermal expansion β (1/K) of `constant`: the volume grows by β per
    /// kelvin; default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub expansion: Option<f64>,
    /// The temperature T_ref (K) at which the phase has its `density` at
    /// the reference pressure (`constant` with an expansion).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_temperature: Option<f64>,
    /// The absolute pressure (Pa) from which the law counts its pressure;
    /// default 101 325 Pa.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_pressure: Option<f64>,
    /// b1m (m³/kg) of `tait`: the specific volume of the melt at the
    /// transition temperature and the reference pressure.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b1m: Option<f64>,
    /// b2m (m³/(kg K)) of `tait`: its rise with the temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b2m: Option<f64>,
    /// b3m (Pa) of `tait`: the pressure B of the melt at the transition
    /// temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b3m: Option<f64>,
    /// b4m (1/K) of `tait`: the fall of B of the melt with the
    /// temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b4m: Option<f64>,
    /// b1s (m³/kg) of `tait`: the specific volume of the solid at the
    /// transition temperature and the reference pressure.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b1s: Option<f64>,
    /// b2s (m³/(kg K)) of `tait`: its rise with the temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b2s: Option<f64>,
    /// b3s (Pa) of `tait`: the pressure B of the solid at the transition
    /// temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b3s: Option<f64>,
    /// b4s (1/K) of `tait`: the fall of B of the solid with the
    /// temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b4s: Option<f64>,
    /// b5 (K) of `tait`: the transition temperature at the reference
    /// pressure.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b5: Option<f64>,
    /// b6 (K/Pa) of `tait`: the rise of the transition temperature with
    /// the pressure; default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b6: Option<f64>,
    /// b7 (m³/kg) of `tait`: the volume the crystals of a semi-crystalline
    /// polymer take away at the transition; default 0 (amorphous).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b7: Option<f64>,
    /// b8 (1/K) of `tait`, with b7; default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b8: Option<f64>,
    /// b9 (1/Pa) of `tait`, with b7; default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b9: Option<f64>,
    /// The temperature (K) to which the field `volumetric_shrinkage`
    /// counts the shrinkage that is still to come, at the reference
    /// pressure; default 293.15 K.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ambient_temperature: Option<f64>,
    /// The share by which the gap of the cavity widens per pascal of melt
    /// pressure (1/Pa): the compliance of the mould (m/Pa) over the height
    /// of the gap; default 0, a rigid mould.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mould_compliance: Option<f64>,
    /// Where the values come from.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// One domain of the Tait equation.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Domain {
    b1: f64,
    b2: f64,
    b3: f64,
    b4: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Law {
    Constant {
        v_ref: f64,
        kappa: f64,
        beta: f64,
        t_ref: f64,
    },
    Tait {
        melt: Domain,
        solid: Domain,
        b5: f64,
        b6: f64,
        crystals: [f64; 3],
    },
}

/// A checked law of the specific volume.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pvt {
    law: Law,
    /// The absolute pressure from which the law counts (Pa).
    p_ref: f64,
    /// The temperature to which the shrinkage counts (K).
    ambient: f64,
    /// The share by which the cavity widens per pascal (1/Pa).
    give: f64,
}

impl Pvt {
    /// Checks the table `s` of the phase `name` with the density `density`
    /// (kg/m³) (PVT001).
    pub fn new(s: &PvtSection, name: &str, density: f64) -> Result<Self> {
        let at = format!("[[vof.phase]] `{name}` pvt:");
        let model = s.model.as_str();
        let given = |v: Option<f64>| v.is_some();
        let positive = |key: &str, v: Option<f64>| -> Result<f64> {
            let x = v.unwrap_or(f64::NAN);
            crate::need!(
                x > 0.0 && x.is_finite(),
                PVT,
                "{at} model = \"{model}\" needs `{key}` > 0"
            );
            Ok(x)
        };
        let not_negative = |key: &str, v: Option<f64>| -> Result<f64> {
            let x = v.unwrap_or(0.0);
            crate::need!(x >= 0.0 && x.is_finite(), PVT, "{at} needs `{key}` ≥ 0");
            Ok(x)
        };
        let p_ref = positive(
            "reference_pressure",
            s.reference_pressure.or(Some(101_325.0)),
        )?;
        let ambient = positive(
            "ambient_temperature",
            s.ambient_temperature.or(Some(293.15)),
        )?;
        let give = not_negative("mould_compliance", s.mould_compliance)?;
        let tait = [
            ("b1m", s.b1m),
            ("b2m", s.b2m),
            ("b3m", s.b3m),
            ("b4m", s.b4m),
            ("b1s", s.b1s),
            ("b2s", s.b2s),
            ("b3s", s.b3s),
            ("b4s", s.b4s),
            ("b5", s.b5),
            ("b6", s.b6),
            ("b7", s.b7),
            ("b8", s.b8),
            ("b9", s.b9),
        ];
        let constant = [
            ("compressibility", s.compressibility),
            ("expansion", s.expansion),
            ("reference_temperature", s.reference_temperature),
        ];
        let law = match s.model {
            Model::Constant => {
                for (key, v) in tait {
                    crate::need!(
                        !given(v),
                        PVT,
                        "{at} `{key}` belongs to model = \"tait\", not to \"constant\""
                    );
                }
                let beta = s.expansion.unwrap_or(0.0);
                crate::need!(beta.is_finite(), PVT, "{at} `expansion` is not a number");
                crate::need!(
                    beta == 0.0 || given(s.reference_temperature),
                    PVT,
                    "{at} an `expansion` needs `reference_temperature` (K), at which the phase \
                     has its `density`"
                );
                let t_ref = match s.reference_temperature {
                    Some(_) => positive("reference_temperature", s.reference_temperature)?,
                    None => 0.0,
                };
                Law::Constant {
                    v_ref: 1.0 / density,
                    kappa: positive("compressibility", s.compressibility)?,
                    beta,
                    t_ref,
                }
            }
            Model::Tait => {
                for (key, v) in constant {
                    crate::need!(
                        !given(v),
                        PVT,
                        "{at} `{key}` belongs to model = \"constant\", not to \"tait\""
                    );
                }
                let melt = Domain {
                    b1: positive("b1m", s.b1m)?,
                    b2: not_negative("b2m", s.b2m)?,
                    b3: positive("b3m", s.b3m)?,
                    b4: not_negative("b4m", s.b4m)?,
                };
                let solid = Domain {
                    b1: positive("b1s", s.b1s)?,
                    b2: not_negative("b2s", s.b2s)?,
                    b3: positive("b3s", s.b3s)?,
                    b4: not_negative("b4s", s.b4s)?,
                };
                let crystals = [
                    not_negative("b7", s.b7)?,
                    not_negative("b8", s.b8)?,
                    not_negative("b9", s.b9)?,
                ];
                crate::need!(
                    crystals[0] > 0.0 || (crystals[1] == 0.0 && crystals[2] == 0.0),
                    PVT,
                    "{at} `b8` and `b9` need `b7` > 0"
                );
                // (the melt must not be denser than the solid at the
                // transition, or the volume would jump up on freezing)
                crate::need!(
                    melt.b1 >= solid.b1 + crystals[0] - 1e-12 * melt.b1,
                    PVT,
                    "{at} at the transition the melt ({} m³/kg) must not be denser than the \
                     solid (b1s + b7 = {} m³/kg)",
                    melt.b1,
                    solid.b1 + crystals[0]
                );
                Law::Tait {
                    melt,
                    solid,
                    b5: positive("b5", s.b5)?,
                    b6: not_negative("b6", s.b6)?,
                    crystals,
                }
            }
        };
        Ok(Self {
            law,
            p_ref,
            ambient,
            give,
        })
    }

    /// The law as the kernels take it.
    pub(crate) fn kernel(&self) -> kernels::PvtLaw {
        let (kind, c) = match self.law {
            Law::Constant {
                v_ref,
                kappa,
                beta,
                t_ref,
            } => {
                let mut c = [0.0; 13];
                c[..4].copy_from_slice(&[v_ref, kappa, beta, t_ref]);
                (kernels::PVT_CONSTANT, c)
            }
            Law::Tait {
                melt: m,
                solid: s,
                b5,
                b6,
                crystals: [b7, b8, b9],
            } => (
                kernels::PVT_TAIT,
                [
                    m.b1, m.b2, m.b3, m.b4, s.b1, s.b2, s.b3, s.b4, b5, b6, b7, b8, b9,
                ],
            ),
        };
        kernels::PvtLaw {
            kind,
            c,
            p_ref: self.p_ref,
            give: self.give,
        }
    }

    /// The volume of the cavity at rest that a kilogram of the phase takes
    /// at `t` (K) and the absolute pressure `p` (Pa): v(T, p) over the
    /// widening of the cavity (m³/kg).
    pub fn room(&self, t: f64, p: f64) -> f64 {
        self.kernel().room(t, p)
    }

    /// The specific volume (m³/kg) at the temperature `t` (K) and the
    /// absolute pressure `p` (Pa). Pressures below the reference pressure
    /// count as the reference pressure in the Tait equation (a melt under
    /// tension has no measured volume).
    pub fn volume(&self, t: f64, p: f64) -> f64 {
        self.kernel().volume(t, p)
    }

    /// The share by which the cavity is wider at the absolute pressure `p`
    /// (Pa) than at rest.
    pub fn widening(&self, p: f64) -> f64 {
        self.kernel().widening(p)
    }

    /// The compressibility κ = −(1/v) ∂v/∂p (1/Pa) at `t` (K) and the
    /// absolute pressure `p` (Pa).
    pub fn compressibility(&self, t: f64, p: f64) -> f64 {
        self.kernel().compressibility(t, p)
    }

    /// The share of its volume that the phase at `t` (K) and the absolute
    /// pressure `p` (Pa) still loses until it has the ambient temperature
    /// at the reference pressure, 1 − v_ambient/v: the volumetric
    /// shrinkage of a moulded part (negative where the part is packed
    /// beyond its volume at rest).
    pub fn shrinkage(&self, t: f64, p: f64) -> f64 {
        1.0 - self.volume(self.ambient, self.p_ref) / self.volume(t, p)
    }

    /// The absolute pressure from which the law counts (Pa).
    pub fn reference_pressure(&self) -> f64 {
        self.p_ref
    }

    /// True when the volume follows the temperature.
    pub fn thermal(&self) -> bool {
        match self.law {
            Law::Constant { beta, .. } => beta != 0.0,
            Law::Tait { .. } => true,
        }
    }
}

/// The phase of `[vof]` that has a `pvt` table and its checked law
/// (PVT001, PVT002).
pub fn phase(case: &crate::case::FlowCase) -> Result<Option<(usize, Pvt)>> {
    let v = &case.vof;
    let with: Vec<usize> = (0..v.phase.len())
        .filter(|&i| v.phase[i].pvt.is_some())
        .collect();
    let Some(&i) = with.first() else {
        return Ok(None);
    };
    crate::need!(
        with.len() == 1,
        PVT_UNSUPPORTED,
        "[vof] both phases have a `pvt` table: one phase can be compressed, the other is the \
         gas that the vents take"
    );
    let p = &v.phase[i];
    let Some(table) = p.pvt.as_ref() else {
        return Ok(None);
    };
    let law = Pvt::new(table, &p.name, p.density)?;
    crate::need!(
        p.rheology.is_some(),
        PVT_UNSUPPORTED,
        "[[vof.phase]] `{}` has a `pvt` table and no `rheology` table: the pressure step of a \
         phase that can be compressed is that of a melt (step 41, P3)",
        p.name
    );
    crate::need!(
        !law.thermal() || case.energy.is_some(),
        PVT_UNSUPPORTED,
        "[[vof.phase]] `{}` pvt: a volume that follows the temperature needs `[energy]`",
        p.name
    );
    crate::need!(
        v.phase_change.is_none(),
        PVT_UNSUPPORTED,
        "[[vof.phase]] `{}` pvt does not work with `[vof.phase_change]`",
        p.name
    );
    Ok(Some((i, law)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tait() -> Pvt {
        let s = PvtSection {
            model: Model::Tait,
            b1m: Some(1.0e-3),
            b2m: Some(6.0e-7),
            b3m: Some(1.5e8),
            b4m: Some(4.0e-3),
            b1s: Some(1.0e-3),
            b2s: Some(2.0e-7),
            b3s: Some(2.5e8),
            b4s: Some(3.0e-3),
            b5: Some(373.15),
            b6: Some(3.0e-7),
            ..Default::default()
        };
        Pvt::new(&s, "melt", 1000.0).unwrap()
    }

    #[test]
    fn tait_volume_of_melt_and_solid() {
        let l = tait();
        let atm = 101_325.0;
        // at the transition and the reference pressure: b1
        assert!((l.volume(373.15, atm) - 1.0e-3).abs() < 1e-15);
        // the melt at 500 K: v0 = 1e-3 + 6e-7 · 126.85, B = 1.5e8 e^(−0.5074)
        let v0 = 1.0e-3 + 6.0e-7 * 126.85;
        assert!((l.volume(500.0, atm) - v0).abs() < 1e-15);
        let b = 1.5e8 * (-4.0e-3 * 126.85_f64).exp();
        let v = v0 * (1.0 - 0.0894 * (1.0 + 5.0e7 / b).ln());
        assert!((l.volume(500.0, atm + 5.0e7) - v).abs() < 1e-15);
        // the solid at room temperature
        let v0 = 1.0e-3 - 2.0e-7 * 80.0;
        assert!((l.volume(293.15, atm) - v0).abs() < 1e-15);
        // an amorphous polymer has no jump at the transition at the
        // reference pressure; under pressure the two fits need not meet
        // (0.2 % at 200 bar, 0.7 % at 1000 bar with these numbers)
        for (p, most) in [(0.0, 1e-9), (2.0e7, 3e-3), (1.0e8, 1e-2)] {
            let tt = 373.15 + 3.0e-7 * p;
            let (a, b) = (l.volume(tt + 1e-9, atm + p), l.volume(tt - 1e-9, atm + p));
            assert!((a - b).abs() < most * a, "jump at {p} Pa: {a} against {b}");
        }
    }

    #[test]
    fn compressibility_is_the_slope_of_the_volume() {
        let l = tait();
        for (t, p) in [
            (500.0, 101_325.0),
            (500.0, 5.0e7),
            (330.0, 2.0e7),
            (420.0, 1.0e8),
        ] {
            let h = 100.0;
            let slope = (l.volume(t, p + h) - l.volume(t, p - h)) / (2.0 * h);
            let kappa = -slope / l.volume(t, p);
            assert!(
                (l.compressibility(t, p) / kappa - 1.0).abs() < 1e-6,
                "{t} K, {p} Pa: {} against {kappa}",
                l.compressibility(t, p)
            );
        }
        // the melt gives way more than the solid
        assert!(l.compressibility(500.0, 1.0e6) > 2.0 * l.compressibility(330.0, 1.0e6));
    }

    #[test]
    fn a_mould_that_gives_holds_more_melt() {
        let s = PvtSection {
            compressibility: Some(1.0e-9),
            mould_compliance: Some(2.4e-10),
            ..Default::default()
        };
        let l = Pvt::new(&s, "melt", 1000.0).unwrap();
        let (t, atm, p) = (500.0, 101_325.0, 5.0e7);
        // the melt itself does not know the mould
        assert!((l.volume(t, atm + p) - 1.0e-3 * (-0.05_f64).exp()).abs() < 1e-15);
        // the cavity is 1.2 % wider at 500 bar
        assert!((l.volume(t, atm + p) / l.room(t, atm + p) - 1.012).abs() < 1e-12);
        assert_eq!(l.room(t, 0.5 * atm), l.volume(t, 0.5 * atm));
        let h = 100.0;
        let slope = (l.room(t, p + h) - l.room(t, p - h)) / (2.0 * h);
        let kappa = l.kernel().room_compressibility(t, p);
        assert!((kappa + slope / l.room(t, p)).abs() < 1e-6 * kappa);
        let bad = PvtSection {
            mould_compliance: Some(-1.0e-10),
            ..s
        };
        let e = Pvt::new(&bad, "melt", 1000.0).unwrap_err();
        assert_eq!(crate::diag::of_error(&e).code, "PVT001");
    }

    #[test]
    fn shrinkage_counts_to_the_ambient_state() {
        let l = tait();
        let atm = 101_325.0;
        assert!(l.shrinkage(293.15, atm).abs() < 1e-15);
        // a melt at 500 K and 1 bar: 1 − v(293)/v(500)
        let s = 1.0 - (1.0e-3 - 1.6e-5) / (1.0e-3 + 6.0e-7 * 126.85);
        assert!((l.shrinkage(500.0, atm) - s).abs() < 1e-12);
        // packing takes shrinkage away
        assert!(l.shrinkage(500.0, 8.0e7) < l.shrinkage(500.0, atm));
    }

    #[test]
    fn constant_law_and_its_checks() {
        let s = PvtSection {
            compressibility: Some(1.0e-9),
            expansion: Some(5.0e-4),
            reference_temperature: Some(500.0),
            ..Default::default()
        };
        let l = Pvt::new(&s, "melt", 800.0).unwrap();
        assert!((l.volume(500.0, 101_325.0) - 1.25e-3).abs() < 1e-18);
        let v = 1.25e-3 * (5.0e-4 * 20.0 - 1.0e-9 * 1.0e7_f64).exp();
        assert!((l.volume(520.0, 101_325.0 + 1.0e7) - v).abs() < 1e-15);
        assert_eq!(l.compressibility(480.0, 3.0e7), 1.0e-9);
        assert!(l.thermal());
        // what does not fit
        let code =
            |s: &PvtSection| crate::diag::of_error(&Pvt::new(s, "melt", 800.0).unwrap_err()).code;
        assert_eq!(code(&PvtSection::default()), "PVT001");
        let mut bad = s.clone();
        bad.b5 = Some(373.0);
        assert_eq!(code(&bad), "PVT001");
        let mut bad = s.clone();
        bad.reference_temperature = None;
        assert_eq!(code(&bad), "PVT001");
        let bad = PvtSection {
            model: Model::Tait,
            ..Default::default()
        };
        assert_eq!(code(&bad), "PVT001");
    }
}
