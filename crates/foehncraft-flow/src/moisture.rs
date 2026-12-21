//! Moisture of the matrix of a porous region (sugar drying baseline,
//! variant 0 of the drying assessment): a moist solid bed (a silo of
//! sugar, a tray, a packed layer of grain, salt or pellets) dried or wetted
//! by the humid gas that flows through it.
//!
//! Each matrix cell of a porous region with two temperatures (D271) carries
//! the moisture X (kg liquid per kg dry solid). The liquid evaporates into
//! the gas, or the vapour of the gas condenses, at the rate
//!
//!   ṁ = G (Y_s(X, T_s) − Y_g),   G = β a V ρ_g,
//!
//! with Y_s the vapour mass fraction in equilibrium with the surface:
//! p_v = a_w(X, T_s) p_sat(T_s), a_w from the sorption isotherm of the
//! region ([`foehncraft_kernels::sorption`]). The mass transfer coefficient
//! is β given, or by the analogy of heat and mass transfer (Chilton and
//! Colburn 1934), β = h/(ρ_g c_p,g Le^{2/3}), from the coefficient h of the
//! gas–matrix exchange. The three balances:
//!
//! - **moisture**: (1 − ε) ρ_s V dX/dt = −ṁ (backward Euler; X ≥ 0);
//! - **matrix energy**: the matrix row of D271 with the heat capacity
//!   (1 − ε) ρ_s (c_s + X c_l) and the latent heat −ṁ L(T_s), linearised in
//!   T_s through dY_s/dT_s with the gas vapour of the iterate, so the
//!   evaporative cooling is implicit; condensing vapour brings its sensible
//!   heat c_p,v (T_g − T_s) as well;
//! - **gas**: the vapour species receives ṁ = G (Y_s − Y) (implicit in Y),
//!   the continuity the mass, and the energy equation the sensible heat of
//!   the vapour that enters at T_s, ṁ c_p,v (T_s − T_g), on the channels of
//!   an evaporating spray ([`crate::scalar::SpraySpecies`], origin
//!   [`crate::scalar::VapourOrigin::BedMoisture`]).
//!
//! The moisture is advanced in transient runs. A steady run keeps X at its
//! start value and gives the drying rate of that state (a screening of the
//! air side). The vapour leaves the bed with h_l(T_s) + L(T_s), the sum the
//! matrix gives up, so the heat balance of the run closes with the latent
//! heat and the vapour heat as volume terms.
//!
//! Case file:
//!
//! ```toml
//! [regions.silo.porous.moisture]
//! initial = 0.0005                     # kg/kg dry solid, or an expression
//! isotherm = { model = "sucrose-film", critical_moisture = 2e-4 }
//! # isotherm = { model = "gab", monolayer = 0.06, c = 10.0, k = 0.9 }
//! # isotherm = { model = "table", moisture = [..], activity = [..] }
//! vapour = "H2O"                       # the transported species
//! liquid = "water"                     # or a liquid of the library
//! ```

use foehncraft_kernels::sorption;
use serde::{Deserialize, Serialize};

/// The name of the moisture in the outputs and the restart file.
pub const FIELD: &str = "matrix_moisture";
/// The water activity of the matrix in the outputs.
pub const ACTIVITY_FIELD: &str = "matrix_water_activity";
/// The drying rate per volume (kg/(m³ s)) in the outputs.
pub const RATE_FIELD: &str = "matrix_drying_rate";
/// The stickiness of a sucrose film, T − T_g − ΔT_sticky (K; positive:
/// sticky), in the outputs (sugar drying A4).
pub const STICKY_FIELD: &str = "matrix_stickiness";
/// Default sticky point above the glass transition (K).
pub const STICKY_DT: f64 = 10.0;

/// Default Lewis number of the vapour (water in air: α/D ≈ 0.85).
pub const DEFAULT_LEWIS: f64 = 0.85;
/// Default molar mass of the gas without the vapour: dry air (kg/mol).
pub const DRY_AIR_MOLAR_MASS: f64 = 0.028_965;
/// c_p of water vapour near 300 to 400 K (J/(kg K)).
pub const WATER_VAPOUR_CP: f64 = 1864.0;
/// c_p of liquid water (J/(kg K)).
pub const WATER_CP: f64 = 4186.0;

/// `[regions.<name>.porous.moisture]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MoistureSection {
    /// Start moisture X (kg liquid per kg dry solid): a number or an
    /// expression of x, y, z (default 0).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub initial: Option<crate::expr::Scalar>,
    /// The sorption isotherm a_w(X, T) (required).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub isotherm: Option<IsothermSection>,
    /// The species the liquid evaporates into (default `H2O`); a
    /// transported species of `[species]`, not the closure species.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vapour: Option<String>,
    /// The liquid: `water` (default; Wagner-Pruss saturation) or a liquid
    /// of the library (D320).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub liquid: Option<String>,
    /// Mass transfer coefficient β (m/s); default from h by the analogy of
    /// heat and mass transfer.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mass_transfer_coefficient: Option<f64>,
    /// Lewis number of the vapour in the analogy (default 0.85).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lewis: Option<f64>,
    /// c_p of the liquid held by the solid (J/(kg K); default water 4186,
    /// the library value at 298.15 K for another liquid).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub liquid_specific_heat: Option<f64>,
    /// c_p of the vapour (J/(kg K); default water vapour 1864, required
    /// for another liquid).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vapour_specific_heat: Option<f64>,
    /// Molar mass of the gas without the vapour (kg/mol; default dry air).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dry_molar_mass: Option<f64>,
}

/// The sorption isotherm of a moist matrix.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(tag = "model", rename_all = "kebab-case", deny_unknown_fields)]
pub enum IsothermSection {
    /// GAB: X = X_m C K a / ((1 − K a)(1 − K a + C K a)).
    Gab {
        /// X_m (kg/kg).
        monolayer: f64,
        /// C.
        c: f64,
        /// K (< 1: free liquid above X(a = 1)).
        k: f64,
    },
    /// a_w(X) through the points, X ascending.
    Table {
        /// X (kg/kg).
        moisture: Vec<f64>,
        /// a_w at each X.
        activity: Vec<f64>,
    },
    /// Crystalline sugar with a saturated sucrose film (Vavrinecz
    /// solubility, Norrish activity), a_w falling linearly below the
    /// critical moisture.
    SucroseFilm {
        /// X_c (kg/kg, default 2·10⁻⁴).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        critical_moisture: Option<f64>,
        /// The sticky point above the glass transition of the film (K,
        /// default 10): the field `matrix_stickiness` is T − T_g − this.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        sticky_temperature_difference: Option<f64>,
    },
}

/// Default critical moisture of the sucrose film (kg/kg): the end of the
/// free film of centrifuged white sugar, about 0.02 %.
pub const SUCROSE_CRITICAL_MOISTURE: f64 = 2e-4;

/// A resolved isotherm.
#[derive(Debug, Clone, PartialEq)]
pub enum Isotherm {
    /// GAB (X_m, C, K).
    Gab(f64, f64, f64),
    /// (X, a_w) points.
    Table(Vec<(f64, f64)>),
    /// The sucrose film with X_c and ΔT_sticky.
    SucroseFilm(f64, f64),
}

impl Isotherm {
    /// a_w at the moisture `x` and the temperature `t` (K), in [0, 1].
    pub fn activity(&self, x: f64, t: f64) -> f64 {
        if x <= 0.0 {
            return 0.0;
        }
        let a = match self {
            Self::Gab(xm, c, k) => sorption::gab_activity(x, *xm, *c, *k),
            Self::Table(p) => sorption::table_activity(p, x),
            Self::SucroseFilm(xc, _) => {
                let s = sorption::sucrose_saturated_activity(t);
                if x >= *xc { s } else { s * x / xc }
            }
        };
        a.clamp(0.0, 1.0)
    }

    /// The stickiness T − T_g − ΔT_sticky of the film at the moisture `x`
    /// and the temperature `t` (K; sugar drying A4), for the sucrose film
    /// only. The film is a saturated solution down to X_c; below it the
    /// sugar of that film stays dissolved in the water left (an amorphous
    /// layer), so its glass transition (Gordon and Taylor 1952, sucrose
    /// 335 K, k = 4.7, Roos and Karel 1991) rises as it dries. A dry matrix
    /// (X = 0) is not sticky (−1000 K).
    pub fn stickiness(&self, x: f64, t: f64) -> Option<f64> {
        let Self::SucroseFilm(xc, dt) = self else {
            return None;
        };
        if x <= 0.0 {
            return Some(-1000.0);
        }
        use foehncraft_kernels::wet_particle as wp;
        let m = wp::WetMaterial::sucrose();
        let wsat = wp::solubility(t);
        let ws = if x >= *xc {
            wsat
        } else {
            let d = xc * wsat / (1.0 - wsat);
            d / (d + x)
        };
        Some(t - wp::glass_transition(&m, ws) - dt)
    }
}

/// The resolved moisture model of one porous region.
#[derive(Debug, Clone, PartialEq)]
pub struct Model {
    /// The isotherm.
    pub isotherm: Isotherm,
    /// The liquid of the library, `None` for water.
    pub liquid: Option<&'static foehncraft_kernels::liquids::LiquidData>,
    /// c_p of the held liquid (J/(kg K)).
    pub cl: f64,
    /// c_p of the vapour (J/(kg K)).
    pub cpv: f64,
    /// Molar mass of the vapour (kg/mol).
    pub mv: f64,
    /// Molar mass of the dry gas (kg/mol).
    pub m_dry: f64,
    /// β (m/s) if given.
    pub beta: Option<f64>,
    /// Le^{2/3} of the analogy.
    pub le23: f64,
}

impl Model {
    /// p_sat of the liquid at `t` (Pa).
    pub fn saturation_pressure(&self, t: f64) -> f64 {
        match self.liquid {
            None => foehncraft_kernels::evaporation::water::saturation_pressure(t),
            Some(l) => l.saturation_pressure(t),
        }
    }

    /// L(T) of the liquid (J/kg): for water the Kirchhoff form with the
    /// model's c_p,v and c_l, so that the books of the matrix and the gas
    /// meet; the library correlation otherwise.
    pub fn latent_heat(&self, t: f64) -> f64 {
        match self.liquid {
            None => sorption::latent_heat(t, self.cpv, self.cl),
            Some(l) => l.latent_heat(t),
        }
    }

    /// The vapour mass fraction in equilibrium with the moisture `x` at
    /// `t` and the pressure `p`.
    pub fn surface_fraction(&self, x: f64, t: f64, p: f64) -> f64 {
        let a = self.isotherm.activity(x, t);
        foehncraft_kernels::evaporation::surface_fraction(
            a * self.saturation_pressure(t),
            p,
            self.mv,
            self.m_dry,
        )
    }
}

impl MoistureSection {
    /// The model; `Err` with the reason for missing or invalid values.
    pub fn resolve(&self) -> std::result::Result<Model, String> {
        let pos = |v: f64, what: &str| {
            if v > 0.0 && v.is_finite() {
                Ok(v)
            } else {
                Err(format!("moisture: {what} must be > 0, not {v}"))
            }
        };
        let isotherm = match &self.isotherm {
            None => {
                return Err(
                    "moisture needs `isotherm = { model = \"gab\" | \"table\" | \
                            \"sucrose-film\", .. }`"
                        .into(),
                );
            }
            Some(IsothermSection::Gab { monolayer, c, k }) => {
                pos(*monolayer, "the GAB monolayer")?;
                pos(*c, "the GAB constant c")?;
                pos(*k, "the GAB constant k")?;
                if *k > 1.0 {
                    return Err(format!("moisture: the GAB constant k = {k} must be ≤ 1"));
                }
                Isotherm::Gab(*monolayer, *c, *k)
            }
            Some(IsothermSection::Table { moisture, activity }) => {
                if moisture.is_empty() || moisture.len() != activity.len() {
                    return Err("moisture: the isotherm table needs as many activities as \
                                moisture values (at least one)"
                        .into());
                }
                if moisture.windows(2).any(|w| w[1] <= w[0]) || moisture[0] <= 0.0 {
                    return Err("moisture: the table's moisture values must be > 0 and \
                                ascending"
                        .into());
                }
                if activity.iter().any(|a| !(0.0..=1.0).contains(a))
                    || activity.windows(2).any(|w| w[1] < w[0])
                {
                    return Err("moisture: the table's activities must lie in [0, 1] and \
                                not fall"
                        .into());
                }
                Isotherm::Table(
                    moisture
                        .iter()
                        .copied()
                        .zip(activity.iter().copied())
                        .collect(),
                )
            }
            Some(IsothermSection::SucroseFilm {
                critical_moisture,
                sticky_temperature_difference,
            }) => {
                let xc = critical_moisture.unwrap_or(SUCROSE_CRITICAL_MOISTURE);
                pos(xc, "the critical moisture")?;
                let dt = sticky_temperature_difference.unwrap_or(STICKY_DT);
                if !(dt.is_finite() && dt >= 0.0) {
                    return Err(
                        "moisture: the sticky_temperature_difference of the sucrose \
                                film must be finite and not negative"
                            .into(),
                    );
                }
                Isotherm::SucroseFilm(xc, dt)
            }
        };
        let name = self.liquid.as_deref().unwrap_or("water");
        let (liquid, mv, cl, cpv) = if name == "water" {
            (
                None,
                foehncraft_kernels::evaporation::water::MOLAR_MASS,
                self.liquid_specific_heat.unwrap_or(WATER_CP),
                self.vapour_specific_heat.unwrap_or(WATER_VAPOUR_CP),
            )
        } else {
            let l = foehncraft_kernels::liquids::by_name(name).ok_or_else(|| {
                format!("moisture: liquid `{name}` is neither `water` nor in the library")
            })?;
            let cpv = self
                .vapour_specific_heat
                .ok_or_else(|| format!("moisture: liquid `{name}` needs `vapour_specific_heat`"))?;
            (
                Some(l),
                l.molar_mass,
                self.liquid_specific_heat
                    .unwrap_or_else(|| l.specific_heat(298.15)),
                cpv,
            )
        };
        pos(cl, "liquid_specific_heat")?;
        pos(cpv, "vapour_specific_heat")?;
        let m_dry = pos(
            self.dry_molar_mass.unwrap_or(DRY_AIR_MOLAR_MASS),
            "dry_molar_mass",
        )?;
        if let Some(b) = self.mass_transfer_coefficient {
            pos(b, "mass_transfer_coefficient")?;
        }
        let le = pos(self.lewis.unwrap_or(DEFAULT_LEWIS), "lewis")?;
        Ok(Model {
            isotherm,
            liquid,
            cl,
            cpv,
            mv,
            m_dry,
            beta: self.mass_transfer_coefficient,
            le23: le.powf(2.0 / 3.0),
        })
    }

    /// The vapour species (default `H2O`).
    pub fn vapour_name(&self) -> &str {
        self.vapour.as_deref().unwrap_or("H2O")
    }
}

/// The checks of the moist porous regions (POR003).
pub fn validate(case: &crate::case::FlowCase) -> anyhow::Result<()> {
    use crate::diag::{self, Diagnostic};
    let err = |key: &str, msg: String| {
        Err(diag::err(
            Diagnostic::new(diag::POROUS_MOISTURE, msg).key(key.to_string()),
        ))
    };
    let mut vapour: Option<String> = None;
    for (name, r) in &case.regions {
        let Some(m) = r.porous.as_ref().and_then(|p| p.moisture.as_ref()) else {
            continue;
        };
        let key = format!("regions.{name}.porous.moisture");
        if let Err(e) = m.resolve() {
            return err(&key, format!("[{key}] {e}"));
        }
        if case.energy.is_none() || r.porous.as_ref().is_some_and(|p| p.solid.is_none()) {
            return err(
                &key,
                format!(
                    "[{key}] needs the energy equation and the matrix material \
                     ([regions.{name}.porous] solid): the moisture lives on the matrix of \
                     two temperatures"
                ),
            );
        }
        let v = m.vapour_name().to_string();
        let Some(sp) = case.species.as_ref() else {
            return err(
                &key,
                format!("[{key}] needs [species] with the vapour `{v}` transported"),
            );
        };
        let transported = sp.names.iter().position(|n| *n == v);
        if transported.is_none_or(|i| i + 1 == sp.names.len()) {
            return err(
                &key,
                format!(
                    "[{key}] vapour `{v}` must be a transported species of [species] names \
                     (not the last, the closure species)"
                ),
            );
        }
        if let Some(o) = &vapour
            && *o != v
        {
            return err(
                &key,
                format!("[{key}] all moist regions need the same vapour (`{o}` and `{v}`)"),
            );
        }
        vapour = Some(v);
        if case
            .regions
            .values()
            .any(|x| x.kind == crate::materials::RegionKind::Solid)
        {
            return err(
                &key,
                format!("[{key}] together with solid regions is not supported yet"),
            );
        }
        if !case.spray.is_empty() {
            return err(
                &key,
                format!("[{key}] together with [spray] is not supported yet"),
            );
        }
    }
    Ok(())
}

/// The moist porous regions of a case: (region, model) with the vapour
/// field name, `None` without any.
pub fn of(case: &crate::case::FlowCase) -> Option<(String, Vec<(String, Model)>)> {
    let mut v = None;
    let mut out = Vec::new();
    for (name, r) in &case.regions {
        if let Some(m) = r.porous.as_ref().and_then(|p| p.moisture.as_ref())
            && let Ok(model) = m.resolve()
        {
            v.get_or_insert_with(|| crate::species::field_name(m.vapour_name()));
            out.push((name.clone(), model));
        }
    }
    v.map(|v| (v, out))
}

/// Before the scalar solves of an outer iteration: the rates of the moist
/// matrices at the iterate, as the sources of the vapour, the continuity,
/// the gas energy and the latent heat of the matrix rows.
pub(crate) fn prepare(
    fl: &mut crate::simplec::Flow,
    step: Option<crate::scalar::StepTime>,
) -> anyhow::Result<()> {
    let p0 = fl.density.as_deref().map(|d| d.p0);
    let rho: Vec<f64> = {
        let phys = fl.physics();
        (0..fl.disc.n_cells).map(|c| phys.rho_at(c)).collect()
    };
    let Some(sc) = fl.scalars.as_mut() else {
        return Ok(());
    };
    let Some(field) = sc
        .porous_matrix()
        .and_then(|pm| pm.moisture.as_ref())
        .map(|m| m.vapour_field.clone())
    else {
        return Ok(());
    };
    let Some((t, cp, _)) = sc.energy_gas(fl.dev.as_mut())? else {
        return Ok(());
    };
    let pm = sc.porous_matrix_mut().expect("matrix");
    let rows = pm.moisture_rows(&t, &cp, &rho, p0, step.map(|s| s.dt));
    let Some(rows) = rows else {
        return Ok(());
    };
    sc.set_spray_species(
        fl.dev.as_mut(),
        Some(crate::scalar::SpraySpecies {
            vapour: field,
            rows: rows.species,
            origin: crate::scalar::VapourOrigin::BedMoisture,
        }),
    )?;
    sc.set_energy_spray(fl.dev.as_mut(), Some(rows.heat))?;
    fl.set_spray_mass(Some(rows.mass))
}

/// The mass the moist matrices give the gas, as the `bed moisture` source
/// of the mass account of the step: the rows of the continuity of the last
/// outer iteration (kg/s, condensation negative). Without it the vapour of
/// a drying bed stood in the mass ledger as an imbalance (BAL001, BAL002).
pub(crate) fn book_mass(r: &mut crate::balance::Rates, fl: &crate::simplec::Flow) {
    use crate::balance::{Account, StepRule, Term, TermKind, names};
    use foehncraft_core::exact::ExactSumIter as _;
    let moist = fl
        .scalars
        .as_ref()
        .and_then(|sc| sc.porous_matrix())
        .is_some_and(|pm| pm.moisture.is_some());
    if !moist {
        return;
    }
    // (booked from the first state on, zero before the first rows, so the
    // accounts of the run keep one shape)
    let rate = fl
        .spray_mass
        .as_ref()
        .map_or(0.0, |rows| rows.iter().map(|r| r.1).exact_sum());
    let mut m = Account::new(names::MASS, "kg");
    m.terms
        .push(Term::volume("bed moisture", TermKind::Source, rate).rule(StepRule::End));
    r.book(m);
}

/// After the scalar solves of an outer iteration: the vapour the gas
/// received with the new mass fraction, and in a time step the moisture
/// that follows from it.
pub(crate) fn finish(
    fl: &mut crate::simplec::Flow,
    step: Option<crate::scalar::StepTime>,
) -> anyhow::Result<()> {
    let Some(sc) = fl.scalars.as_mut() else {
        return Ok(());
    };
    let Some(field) = sc
        .porous_matrix()
        .and_then(|pm| pm.moisture.as_ref())
        .map(|m| m.vapour_field.clone())
    else {
        return Ok(());
    };
    let Some(y) = sc.field_values(fl.dev.as_mut(), &field)? else {
        return Ok(());
    };
    let pm = sc.porous_matrix_mut().expect("matrix");
    pm.moisture_update(&y, step.map(|s| s.dt));
    Ok(())
}

/// The air that leaves a dryer: for a case with moist matrices, the outlet
/// with the largest mixed-mean outflow of the summaries `scalars` (an
/// outlet condition of the case whose temperature and vapour have a mixed
/// mean), its humid state set on the `dryer` figures of the energy
/// balance. The gas without the vapour is the other species (the closure
/// species takes the rest of the mass), its c_p that of `[fluid]` or of
/// dry air, at the operating pressure.
pub(crate) fn outlet_air(
    case: &crate::case::FlowCase,
    scalars: &mut [crate::scalar::ScalarSummary],
) {
    let Some((field, _)) = of(case) else {
        return;
    };
    let Some(sec) = case.species.as_ref() else {
        return;
    };
    let db = crate::species::database();
    let mixed = |name: &str, b: &str| {
        scalars
            .iter()
            .find(|s| s.name == name)
            .and_then(|s| s.boundaries.iter().find(|x| x.boundary == b))
            .and_then(|x| x.mixed_mean)
    };
    let vapour = field.trim_start_matches("Y_").to_string();
    let p0 = case.fluid.operating_pressure.unwrap_or(101_325.0);
    let cp_g = case
        .fluid
        .specific_heat
        .as_ref()
        .and_then(|s| s.number())
        .unwrap_or(1006.0);
    let mut best: Option<crate::scalar::OutletAir> = None;
    for (b, bc) in &case.boundary {
        if !bc.type_name().ends_with("outlet") {
            continue;
        }
        let (Some(t), Some(yv)) = (mixed(crate::energy::FIELD, b), mixed(&field, b)) else {
            continue;
        };
        let yv = yv.clamp(0.0, 1.0);
        let (mut moles, mut mass, mut closure) = (0.0, 0.0, None);
        for n in sec.names.iter().filter(|n| **n != vapour) {
            let Some(m) = db.get(n.as_str()).map(|r| r.molar_mass) else {
                continue;
            };
            match mixed(&crate::species::field_name(n), b) {
                Some(y) => {
                    moles += y.max(0.0) / m;
                    mass += y.max(0.0);
                }
                None => closure = Some(m),
            }
        }
        if let Some(m) = closure {
            let rest = (1.0 - yv - mass).max(0.0);
            moles += rest / m;
            mass += rest;
        }
        let m_g = if moles > 0.0 {
            mass / moles
        } else {
            DRY_AIR_MOLAR_MASS
        };
        let h = foehncraft_kernels::humid::water_in_gas(yv, t, p0, m_g);
        let air = crate::scalar::OutletAir {
            boundary: b.clone(),
            temperature: t,
            vapour_fraction: yv,
            relative_humidity: h.rh,
            dew_point: h.dew_point,
            wet_bulb: foehncraft_kernels::humid::water_wet_bulb(yv, t, p0, m_g, cp_g),
            humidity_ratio: h.x,
        };
        // the first outlet in name order; a dryer has one
        if best.is_none() {
            best = Some(air);
        }
    }
    for s in scalars.iter_mut() {
        if let Some(d) = s.energy.as_mut().and_then(|e| e.dryer.as_mut()) {
            d.outlet = best.clone();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A saturated sucrose film is far above its glass transition (sticky);
    /// the thin amorphous layer of a nearly dry silo is below it at room
    /// temperature and becomes sticky again when warm and moist.
    #[test]
    fn sucrose_film_stickiness() {
        let iso = Isotherm::SucroseFilm(SUCROSE_CRITICAL_MOISTURE, STICKY_DT);
        let wet = iso.stickiness(1e-3, 300.0).unwrap();
        assert!(wet > 50.0, "{wet}");
        let dry = iso.stickiness(1e-6, 300.0).unwrap();
        assert!(dry < 0.0, "{dry}");
        assert!(iso.stickiness(1e-6, 330.0).unwrap() > dry);
        assert_eq!(iso.stickiness(0.0, 300.0), Some(-1000.0));
        assert_eq!(Isotherm::Gab(0.06, 10.0, 0.9).stickiness(0.01, 300.0), None);
    }
}
