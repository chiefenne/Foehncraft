//! Gravity, the Boussinesq buoyancy and the balanced-force interpolation
//! (stage 7, PR 7b1; D153, D154 of the stage 7 specification).
//!
//! The solved pressure is the reduced pressure p′ = p − ρ_ref g·(x − x_ref),
//! so that a fluid at rest at the reference density needs no pressure
//! gradient at all; the body force is b = (ρ − ρ_ref) g, for the Boussinesq
//! model
//!
//! b_P = [(ρ₀ − ρ_ref) − ρ₀ β (T_P − T_ref)] g.
//!
//! **Balanced force (D154).** The spec writes the momentum force of a cell
//! as −G̃_P, the least-squares operator of D24 applied to the reduced face
//! jumps J_f = (p′_N − p′_P) − o_f with the face offsets o_f = b̄_f·d. The
//! least-squares gradient is linear in the differences, so
//! G̃_P = ∇p′_P − B_P with B_P the same operator applied to the offsets
//! alone. The flow solver therefore keeps its pressure gradient and gets
//!
//! - the cell source B_P V in the momentum rows,
//! - the offset q_f = o_f − B̄_f·d subtracted from the Rhie–Chow jump
//!   (B̄_f interpolated with the weight of ∇p̄_f), so the face flux reads
//!   (J_f − G̃_f·d),
//! - the term e_b = (b_P − B_P)·r in the extrapolated boundary pressure,
//!   p_b = p_P + ∇p_P·r + e_b = p_P + (G̃_P + b_P)·r (a zero normal
//!   gradient of the reduced jump at walls and symmetry planes),
//!
//! all three computed here from the fluid temperature once per outer
//! iteration (and corrector) and uploaded to the device: the CPU and GPU
//! paths share them with no kernel of their own. If the discrete pressure
//! satisfies J_f = 0 on every face (discrete hydrostatics), the cell force
//! and the face flux are zero exactly, on every mesh.
//!
//! **Walls that accelerate (a deforming mesh, stage MS0).** A zero-gradient
//! row of the least-squares operator says that the reduced pressure does
//! not change from the cell centre to the wall. At a wall that accelerates
//! along its normal n with a_n = a_w·n the momentum equation gives
//! ∂p′/∂n = −ρ a_n instead (the fluid at the wall has the acceleration of
//! the wall), so the row takes the jump J_b = −ρ_P a_n (n·r). The pressure
//! gradient of the kernels keeps its zero row and B_P takes ρ_P a_n (n·r)
//! in that row ([`Balanced::set_wall_acceleration`]): G̃_P = ∇p′_P − B_P has
//! the row J_b, and the source, q_f and e_b follow from B_P as before. This
//! part of B_P is pressure force, not body force; it is kept apart for the
//! energy book ([`Balanced::wall_part`]). Without it the gradient of the
//! cells at a piston is about half of the true one. The pressure on the
//! wall face itself, for the forces and the energy book, takes the mean of
//! the normal gradient of the cell and of −ρ a_n at the wall over the
//! normal distance ([`Balanced::wall_jumps`],
//! `crate::case::wall_face_values`).
//!
//! **Face force.** The offset takes b̄_f = ½ (b_P + b_N), not the
//! interpolation weight: for a temperature that is linear along g (a
//! stable stratification at rest) the mean of the two centre values is the
//! value at the midpoint of the line P–N projected on g, so the offsets are
//! the exact differences of the quadratic hydrostatic pressure and a
//! discrete hydrostatic state exists on any mesh (with the weight w it
//! would exist only where w = ½).
//!
//! Case file:
//!
//! ```toml
//! [gravity]
//! vector = [0.0, -9.81, 0.0]        # m/s²
//! reference_point = [0.0, 0.0, 0.0] # x_ref of the reduced pressure
//!
//! [buoyancy]
//! model = "boussinesq"              # "none" (default) | "boussinesq"
//! reference_temperature = 300.0     # T_ref (K); default [fluid] temperature
//! expansion_coefficient = 3.3e-3    # β (1/K); default from the material
//! # reference_density = 1.16        # ρ_ref (kg/m³); default ρ₀
//! # expansion = "curve"             # ρ(T) of the fluid in the force (water)
//!
//! [boundary.outlet]
//! type = "static-pressure-outlet"
//! pressure = 0.0
//! pressure_kind = "reduced"         # (default) the value is p′; "static": p
//! ```

use crate::diag::{self, Diagnostic};
use crate::hostloop::each;
use anyhow::Result;
use serde::{Deserialize, Serialize};

/// `[gravity]`: the gravitational acceleration, seen by every module.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GravitySection {
    /// The acceleration g (m/s²), for example `[0.0, 0.0, -9.81]`.
    pub vector: [f64; 3],
    /// The reference point x_ref of the reduced pressure
    /// p′ = p − ρ_ref g·(x − x_ref) (m); default the origin.
    #[serde(default)]
    pub reference_point: [f64; 3],
}

/// The buoyancy model (D153).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Model {
    /// No buoyancy force: with a constant density gravity is then only the
    /// hydrostatic part of the static pressure.
    #[default]
    None,
    /// ρ = ρ₀ everywhere except in the body force
    /// −ρ₀ β (T − T_ref) g.
    Boussinesq,
    /// ρ(T, p₀) everywhere (stage 7c, D151): the body force (ρ − ρ_ref) g
    /// with the variable density of `[energy] density = "variable"`, which
    /// this model switches on.
    VariableDensity,
}

/// How the body force of the Boussinesq model depends on the temperature
/// (`[buoyancy] expansion`, D548).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Expansion {
    /// −ρ₀ β (T − T_ref) g with one β.
    #[default]
    Linear,
    /// (ρ(T) − ρ_ref) g with the density form of the fluid: water, which is
    /// densest at 4 °C.
    Curve,
}

impl Expansion {
    /// True for the default.
    pub fn is_default(&self) -> bool {
        *self == Self::Linear
    }
}

/// `[buoyancy]`: the buoyancy model and its constants.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BuoyancySection {
    /// `none` (default), `boussinesq` or `variable-density` (the body force
    /// (ρ − ρ_ref) g with ρ(T, p₀) in every cell, stage 7c).
    #[serde(default)]
    pub model: Model,
    /// T_ref (K) of the body force; default the `[fluid] temperature`, at
    /// which ρ₀ is evaluated.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_temperature: Option<f64>,
    /// β (1/K); default from the fluid's density form at T_ref
    /// (−(1/ρ) dρ/dT; 1/T_ref for an ideal gas).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expansion_coefficient: Option<f64>,
    /// `linear` (default): the density of the body force falls with one β;
    /// `curve`: it is the density form of the fluid, ρ(T), so that water
    /// near 4 °C rises when it is warmed and when it is cooled. The flow
    /// keeps the one density ρ₀ in every other term (`boussinesq` only).
    #[serde(default, skip_serializing_if = "Expansion::is_default")]
    pub expansion: Expansion,
    /// ρ_ref (kg/m³) of the reduced pressure; default ρ₀, the density of
    /// the flow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_density: Option<f64>,
}

impl BuoyancySection {
    /// True for the default table (nothing written).
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// `[regions.<name>.buoyancy]`: the buoyancy of one fluid region (D194,
/// MF1); what is left out follows from `[buoyancy]` and the material of the
/// region.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct RegionBuoyancy {
    /// `none` for a fluid without a buoyancy force beside others with one;
    /// default the model of `[buoyancy]`, the only other one a region takes.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub model: Option<Model>,
    /// T_ref (K) of the body force; default the temperature of the region.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_temperature: Option<f64>,
    /// β (1/K); default from the density form of the region's material at
    /// T_ref.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub expansion_coefficient: Option<f64>,
    /// ρ_ref (kg/m³) of the reduced pressure of this fluid; default its
    /// density at the temperature of the region.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_density: Option<f64>,
}

/// The buoyancy law of one fluid of a case of several fluids.
#[derive(Debug, Clone)]
pub struct Law {
    /// The region (empty: the `[fluid]`).
    pub region: String,
    /// Its constants; g = 0 where the region has no buoyancy.
    pub constants: Constants,
    /// ρ(T) of the force (`[buoyancy] expansion = "curve"`).
    pub density: Option<crate::materials::Curve>,
}

impl Law {
    /// The body force per unit volume at the temperature `t`, or at the
    /// density `rho` of a variable density (N/m³).
    fn force(&self, t: f64, rho: Option<f64>) -> [f64; 3] {
        match (rho, &self.density) {
            (Some(r), _) => self.constants.force_of_density(r),
            (None, Some(d)) => self.constants.force_of_density(d.at(t)),
            (None, None) => self.constants.force(t),
        }
    }
}

/// The buoyancy law of every fluid of a case of several fluids, and the law
/// of every cell zone of `mesh` (D194, MF1): 0 is the `[fluid]`, then each
/// fluid region with a material, a temperature or a buoyancy of its own.
/// Empty without a buoyancy model or with one fluid.
pub fn laws(case: &crate::case::FlowCase, zones: &[String]) -> Result<(Vec<Law>, Vec<u32>)> {
    let Some(first) = constants_of(case, None)? else {
        return Ok((Vec::new(), Vec::new()));
    };
    let mut out = vec![first];
    let mut of = vec![0u32; zones.len()];
    for (name, r) in &case.regions {
        if !own_law(case, name, r) {
            continue;
        }
        let law = constants_of(case, Some(name))?.expect("the case has a model");
        let i = out.len() as u32;
        out.push(law);
        for (k, z) in zones.iter().enumerate() {
            if r.zones.contains(z) {
                of[k] = i;
            }
        }
    }
    if out.len() == 1 {
        return Ok((Vec::new(), Vec::new()));
    }
    Ok((out, of))
}

/// True for a fluid region with a buoyancy law of its own.
pub(crate) fn own_law(
    case: &crate::case::FlowCase,
    name: &str,
    r: &crate::materials::RegionSection,
) -> bool {
    r.kind == crate::materials::RegionKind::Fluid
        && (crate::energy::own_fluid(case, name) || r.temperature.is_some() || r.buoyancy.is_some())
}

/// What the value of a pressure boundary means when gravity is set
/// (`[boundary.<name>] pressure_kind`).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum PressureKind {
    /// The reduced pressure p′ = p − ρ_ref g·(x − x_ref) (default): a value
    /// of 0 is an opening to an ambient at rest at ρ_ref.
    #[default]
    Reduced,
    /// The static pressure p, converted per face to
    /// p′_b = p_b − ρ_ref g·(x_f − x_ref).
    Static,
}

impl PressureKind {
    /// True for the default.
    pub fn is_default(&self) -> bool {
        *self == Self::Reduced
    }
}

/// The hydrostatic part of the reference state: p = p′ + ρ_ref g·(x − x_ref).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hydrostatic {
    /// g (m/s²).
    pub g: [f64; 3],
    /// x_ref (m).
    pub x_ref: [f64; 3],
    /// ρ_ref (kg/m³).
    pub rho_ref: f64,
}

impl Hydrostatic {
    /// ρ_ref g·(x − x_ref): static minus reduced pressure at `x`.
    pub fn head(&self, x: [f64; 3]) -> f64 {
        self.rho_ref
            * (self.g[0] * (x[0] - self.x_ref[0])
                + self.g[1] * (x[1] - self.x_ref[1])
                + self.g[2] * (x[2] - self.x_ref[2]))
    }
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The resolved constants of the Boussinesq model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Constants {
    /// g (m/s²).
    pub g: [f64; 3],
    /// ρ₀ (kg/m³), the density of the flow.
    pub rho0: f64,
    /// ρ_ref (kg/m³).
    pub rho_ref: f64,
    /// β (1/K).
    pub beta: f64,
    /// T_ref (K).
    pub t_ref: f64,
    /// Where β comes from (for the log).
    pub beta_source: &'static str,
    /// The variable-density model (stage 7c): the force per cell is
    /// (ρ_P − ρ_ref) g from the cell density; β only sets the buoyancy
    /// velocity of the pseudo-time step.
    pub variable: bool,
}

impl Constants {
    /// The constants of a flow without a body force, at the density `rho`:
    /// for the wall rows alone ([`Balanced::set_wall_acceleration`]).
    pub fn no_force(rho: f64) -> Self {
        Self {
            g: [0.0; 3],
            rho0: rho,
            rho_ref: rho,
            beta: 0.0,
            t_ref: 0.0,
            beta_source: "none",
            variable: true,
        }
    }

    /// The body force per unit volume of a cell of density `rho` (N/m³),
    /// variable density.
    pub fn force_of_density(&self, rho: f64) -> [f64; 3] {
        let c = rho - self.rho_ref;
        [c * self.g[0], c * self.g[1], c * self.g[2]]
    }

    /// The body force per unit volume at temperature `t` (N/m³), Boussinesq.
    pub fn force(&self, t: f64) -> [f64; 3] {
        let c = (self.rho0 - self.rho_ref) - self.rho0 * self.beta * (t - self.t_ref);
        [c * self.g[0], c * self.g[1], c * self.g[2]]
    }
}

/// The hydrostatic reference of a case: `Some` when `[gravity]` is set.
pub fn hydrostatic(case: &crate::case::FlowCase) -> Option<Hydrostatic> {
    let g = case.gravity.as_ref()?;
    let rho0 = case.rho();
    Some(Hydrostatic {
        g: g.vector,
        x_ref: g.reference_point,
        rho_ref: case.buoyancy.reference_density.unwrap_or(rho0),
    })
}

/// The resolved Boussinesq constants of a case (`None` without the model).
pub fn constants(case: &crate::case::FlowCase) -> Result<Option<Constants>> {
    Ok(constants_of(case, None)?.map(|l| l.constants))
}

/// The buoyancy law of the `[fluid]` (`region` = `None`) or of the fluid of
/// a region (`None` without a buoyancy model).
fn constants_of(case: &crate::case::FlowCase, region: Option<&str>) -> Result<Option<Law>> {
    let b = &case.buoyancy;
    if b.model == Model::None {
        return Ok(None);
    }
    let r = region.and_then(|n| case.regions.get(n));
    let own = r.and_then(|r| r.buoyancy.clone()).unwrap_or_default();
    // the values of `[buoyancy]` are those of the `[fluid]`
    let of_case = region.is_none_or(|n| !crate::energy::own_fluid(case, n));
    let curve = density_curve(case, region)?;
    let t_fluid = r
        .and_then(|r| r.temperature)
        .unwrap_or_else(|| case.fluid.conditions().temperature);
    let rho0 = match region {
        None => case.rho(),
        Some(_) => curve.0.at(t_fluid),
    };
    let t_ref = own
        .reference_temperature
        .or(b.reference_temperature.filter(|_| of_case))
        .unwrap_or(t_fluid);
    let none = own.model == Some(Model::None);
    let (beta, beta_source) = match own
        .expansion_coefficient
        .or(b.expansion_coefficient.filter(|_| of_case))
    {
        _ if none => (0.0, "none"),
        // a liquid of one density beside a gas of variable density
        None if curve.0.is_constant()
            && b.model == Model::VariableDensity
            && crate::fluids::several(case) =>
        {
            (0.0, "constant density")
        }
        Some(b) => (b, "case"),
        None if b.expansion == Expansion::Curve => (
            curve_beta(&curve.0, t_ref),
            "largest secant of the density curve",
        ),
        None => (material_beta(&curve, t_ref)?, "material"),
    };
    let g = case.gravity.as_ref().map(|g| g.vector).unwrap_or([0.0; 3]);
    let by_curve = b.expansion == Expansion::Curve && own.expansion_coefficient.is_none();
    Ok(Some(Law {
        region: region.unwrap_or_default().to_string(),
        constants: Constants {
            g: if none { [0.0; 3] } else { g },
            rho0,
            rho_ref: own
                .reference_density
                .or(b.reference_density.filter(|_| of_case))
                .unwrap_or(rho0),
            beta,
            t_ref,
            beta_source,
            variable: b.model == Model::VariableDensity,
        },
        density: (by_curve && !none).then_some(curve.0),
    }))
}

/// β = −(1/ρ) dρ/dT of the density form of a fluid (with its owner) at `t`
/// (a central difference over ±0.05 K of the material curve; exactly 1/T
/// for an ideal gas up to the difference); BUO003 for a constant density
/// form.
fn material_beta((c, owner): &(crate::materials::Curve, String), t: f64) -> Result<f64> {
    let h = 0.05;
    let (lo, mid, hi) = (c.at(t - h), c.at(t), c.at(t + h));
    let beta = -(hi - lo) / (2.0 * h * mid);
    if c.is_constant() || !beta.is_finite() || beta == 0.0 {
        return Err(diag::err(
            Diagnostic::new(
                diag::BUO_NO_EXPANSION,
                format!(
                    "the Boussinesq model needs the expansion coefficient β, but the density of \
                     {owner} does not depend on the temperature; give [buoyancy] \
                     expansion_coefficient (1/K) (for a fluid region its own \
                     [regions.<name>.buoyancy]) or a density form of T for the fluid"
                ),
            )
            .key("buoyancy.expansion_coefficient"),
        ));
    }
    Ok(beta)
}

/// The size of β for the buoyancy velocity with a density curve, whose
/// slope may vanish at `t` (water at 4 °C): the largest
/// |ρ(T) − ρ(T_ref)| / (ρ(T_ref) |T − T_ref|) within 10 K.
fn curve_beta(c: &crate::materials::Curve, t: f64) -> f64 {
    let r = c.at(t);
    (1..=10)
        .flat_map(|k| [f64::from(k), -f64::from(k)])
        .map(|d| ((c.at(t + d) - r) / (r * d)).abs())
        .fold(0.0, f64::max)
}

/// The density form of the `[fluid]` or of the fluid of a region, and who
/// gives it.
fn density_curve(
    case: &crate::case::FlowCase,
    region: Option<&str>,
) -> Result<(crate::materials::Curve, String)> {
    use crate::materials::{MaterialSection, Property, curve, lookup};
    let env = case.env()?;
    let mut cond = case.fluid.conditions();
    let r = region.and_then(|n| case.regions.get(n));
    if let Some(t) = r.and_then(|r| r.temperature) {
        cond.temperature = t;
    }
    if let Some(p) = r.and_then(|r| r.operating_pressure) {
        cond.pressure = p;
    }
    let own = region.is_some_and(|n| crate::energy::own_fluid(case, n));
    let (material, given) = match r {
        Some(r) if own => (r.material.clone(), None),
        _ => (case.fluid.material.clone(), case.fluid.density.clone()),
    };
    let (m, owner) = match &material {
        Some(n) => (lookup(n, &case.materials)?, format!("materials.{n}")),
        None => (MaterialSection::default(), "fluid".to_string()),
    };
    let p = match (&given, &m.density) {
        (Some(s), _) => Property::from(s.clone()),
        (None, Some(p)) => p.clone(),
        (None, None) => Property::Number(f64::NAN),
    };
    Ok((curve(&p, "density", &owner, &m, &env, cond)?, owner))
}

/// The checks of `[gravity]` and `[buoyancy]` (BUO001, BUO003, ENE006).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    if let Some(g) = &case.gravity {
        let n = norm(g.vector);
        if !(n.is_finite() && n > 0.0) || g.reference_point.iter().any(|x| !x.is_finite()) {
            return Err(diag::err(
                Diagnostic::new(
                    diag::BUO_NO_GRAVITY,
                    format!(
                        "[gravity] vector {:?} has no length (or a value is not finite); give \
                         the acceleration in m/s², for example [0.0, 0.0, -9.81], or remove \
                         the table",
                        g.vector
                    ),
                )
                .key("gravity.vector"),
            ));
        }
    }
    if case.buoyancy.expansion == Expansion::Curve {
        let refuse = |text: String| {
            Err(diag::err(
                Diagnostic::new(diag::BUO_NO_EXPANSION, text).key("buoyancy.expansion"),
            ))
        };
        if case.buoyancy.model != Model::Boussinesq {
            return refuse(
                "[buoyancy] expansion = \"curve\" is an option of model = \"boussinesq\" (the \
                 variable density takes ρ(T) in every term)"
                    .into(),
            );
        }
        if case.buoyancy.expansion_coefficient.is_some() {
            return refuse(
                "[buoyancy] expansion = \"curve\" takes the density form of the fluid: leave \
                 expansion_coefficient out"
                    .into(),
            );
        }
        let (c, owner) = density_curve(case, None)?;
        let t_ref = case.fluid.conditions().temperature;
        if c.is_constant() || curve_beta(&c, t_ref) == 0.0 {
            return refuse(format!(
                "[buoyancy] expansion = \"curve\" needs a density form of T, but the density of \
                 {owner} does not depend on the temperature"
            ));
        }
    }
    match case.buoyancy.model {
        Model::None => Ok(()),
        // the checks of the variable density are those of crate::density
        // (called after this one)
        Model::VariableDensity => Ok(()),
        Model::Boussinesq => {
            if case.gravity.is_none() {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::BUO_NO_GRAVITY,
                        "[buoyancy] model = \"boussinesq\" without [gravity]: add the table \
                         [gravity] with `vector` (m/s²)",
                    )
                    .key("buoyancy.model"),
                ));
            }
            if case.energy.is_none() {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::BUO_NO_EXPANSION,
                        "the Boussinesq model needs the temperature: add the table [energy] \
                         (the energy equation)",
                    )
                    .key("buoyancy.model"),
                ));
            }
            if let Some(r) = case.buoyancy.reference_density
                && !(r.is_finite() && r > 0.0)
            {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::BUO_NO_EXPANSION,
                        format!("[buoyancy] reference_density must be > 0 (kg/m³), is {r}"),
                    )
                    .key("buoyancy.reference_density"),
                ));
            }
            let c = constants(case)?.expect("Boussinesq");
            if !(c.t_ref.is_finite() && c.t_ref > 0.0) {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::BUO_NO_EXPANSION,
                        format!(
                            "[buoyancy] reference_temperature must be > 0 K, is {}",
                            c.t_ref
                        ),
                    )
                    .key("buoyancy.reference_temperature"),
                ));
            }
            if !c.beta.is_finite() {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::BUO_NO_EXPANSION,
                        format!(
                            "[buoyancy] expansion_coefficient must be finite, is {}",
                            c.beta
                        ),
                    )
                    .key("buoyancy.expansion_coefficient"),
                ));
            }
            Ok(())
        }
    }
}

/// The set-up findings of buoyancy: BUO002 (β ΔT above 0.1, the
/// Boussinesq model outside its range), BUO004 (gravity and the energy
/// equation without a buoyancy model), BUO006 (a static-pressure value over
/// a tall opening), and the note that the turbulence models have no
/// buoyancy production yet (7e1).
pub fn setup_findings(
    case: &crate::case::FlowCase,
    mesh: &foehncraft_mesh::Mesh,
    geo: &foehncraft_mesh::Geometry,
) -> Vec<crate::bc::Finding> {
    use crate::bc::{Finding, Level};
    let mut out = Vec::new();
    let Some(gs) = &case.gravity else {
        return out;
    };
    let finding = |level, code: &'static str, boundary: &str, message: String| Finding {
        level,
        code,
        boundary: (!boundary.is_empty()).then(|| boundary.to_string()),
        message,
    };
    let all = match laws(case, &mesh.zones) {
        Ok((l, _)) if !l.is_empty() => l,
        _ => constants_of(case, None)
            .ok()
            .flatten()
            .into_iter()
            .collect(),
    };
    for l in &all {
        let c = &l.constants;
        let Some((lo, hi)) = crate::energy::temperature_range(case).filter(|_| !c.variable) else {
            continue;
        };
        let d = c.beta.abs()
            * (hi - lo)
                .max((hi - c.t_ref).abs())
                .max((lo - c.t_ref).abs());
        if d > 0.1 {
            let of = if l.region.is_empty() {
                String::new()
            } else {
                format!("region {}: ", l.region)
            };
            out.push(finding(
                Level::Warning,
                diag::BUO_RANGE,
                "",
                format!(
                    "{of}β ΔT = {d:.3} above 0.1 (β = {:.4e} 1/K, temperatures {lo} K to {hi} K, \
                     T_ref = {} K): the density changes by more than 10 %, outside the range of \
                     the Boussinesq model (Gray & Giorgini 1976); `[buoyancy] model = \
                     \"variable-density\"` (stage 7c) takes ρ(T, p₀) in every cell",
                    c.beta, c.t_ref
                ),
            ));
        }
    }
    if case.buoyancy.model == Model::None && case.energy.is_some() {
        out.push(finding(
            Level::Warning,
            diag::BUO_NONE,
            "",
            "[gravity] and the energy equation without a buoyancy model: the temperature \
             drives no flow (set [buoyancy] model = \"boussinesq\" for natural or mixed \
             convection)"
                .into(),
        ));
    }
    if case.buoyancy.model != Model::None && !case.turbulence.is_laminar() {
        out.push(finding(
            Level::Note,
            diag::BUO_NONE,
            "",
            "the turbulence model has no buoyancy production of k (G_b) yet (stage 7e1): the \
             mean buoyancy force is in the momentum equations, its effect on the turbulence \
             is not"
                .into(),
        ));
    }
    // BUO006: a static-pressure value over an opening with a height span
    let g = gs.vector;
    let gn = norm(g);
    let rho_ref = case.buoyancy.reference_density.unwrap_or(case.rho());
    for p in &mesh.boundaries {
        let Some(bc) = case.boundary.get(&p.name) else {
            continue;
        };
        if bc.pressure_kind() != Some(PressureKind::Static) || !static_number(bc) {
            continue;
        }
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for f in p.range() {
            let h = dot(geo.face_centroid[f], g) / gn;
            lo = lo.min(h);
            hi = hi.max(h);
        }
        let dp = rho_ref * gn * (hi - lo);
        let u = inlet_speed(case);
        let q = 0.5 * case.rho() * u * u;
        if dp > q && dp > 0.0 {
            out.push(finding(
                Level::Warning,
                diag::BUO_TALL_OPENING,
                &p.name,
                format!(
                    "static pressure over a height span of {:.3e} m: the hydrostatic \
                     difference ρ_ref g Δz = {dp:.3e} Pa is above the dynamic pressure \
                     {q:.3e} Pa, so a uniform static value drives a flow through the opening; \
                     a uniform value of the reduced pressure (pressure_kind = \"reduced\", \
                     the default) is an ambient at rest",
                    hi - lo
                ),
            ));
        }
    }
    out
}

/// True for a pressure boundary whose value is one number.
fn static_number(bc: &crate::bc::BoundaryCondition) -> bool {
    use crate::bc::BoundaryCondition as B;
    match bc {
        B::StaticPressureInlet { pressure, .. } | B::StaticPressureOutlet { pressure, .. } => {
            pressure.number().is_some()
        }
        B::TotalPressureInlet { total_pressure, .. }
        | B::TotalPressureOutlet { total_pressure, .. } => total_pressure.number().is_some(),
        _ => false,
    }
}

/// The largest inlet speed given as numbers (m/s; 0 without one).
fn inlet_speed(case: &crate::case::FlowCase) -> f64 {
    use crate::bc::BoundaryCondition as B;
    case.boundary
        .values()
        .filter_map(|bc| match bc {
            B::VelocityInlet { velocity, .. } => {
                velocity.as_ref().and_then(crate::expr::numbers).map(norm)
            }
            _ => None,
        })
        .fold(0.0, f64::max)
}

/// The balanced-force arrays of one flow (host side, D154).
#[derive(Debug, Clone)]
pub struct Balanced {
    /// The model constants.
    pub constants: Constants,
    n_interior: usize,
    owner: Vec<u32>,
    neighbour: Vec<u32>,
    weight: Vec<f64>,
    cell_ptr: Vec<u32>,
    cell_faces: Vec<u32>,
    /// x_N − x_P per interior face (with the periodic shift).
    d: Vec<[f64; 3]>,
    /// x_f − x_P per boundary face.
    r: Vec<[f64; 3]>,
    /// The least-squares weights of the pressure per cell-face entry.
    w: Vec<[f64; 3]>,
    /// 1 on boundary faces that do not enter the pressure gradient with
    /// their value (walls, symmetry planes of the least-squares gradient).
    zero_gradient: Vec<f64>,
    /// a_n (n·r) per boundary face (m²/s²) for the walls that accelerate
    /// along their normal with a_n; empty without one.
    wall: Vec<f64>,
    volume: Vec<f64>,
    /// The cell forces of the last refresh (N/m³), for the output.
    pub force: Vec<[f64; 3]>,
    /// The part of B_P of the last refresh that comes from the walls that
    /// accelerate (N/m³ per cell; empty without one): pressure force.
    pub wall_part: Vec<[f64; 3]>,
    /// The temperature difference of the case (K): the larger of the range
    /// of its prescribed temperatures and of the last cell temperatures.
    pub delta_t: f64,
    /// The reference density of every cell with several fluids (stage
    /// HP6: one per fluid, `crate::fluids::part_reference_densities`);
    /// empty: `constants.rho_ref` everywhere.
    pub reference: Vec<f64>,
    /// ρ(T) of the body force (`[buoyancy] expansion = "curve"`); `None`:
    /// the linear law of `constants`.
    pub density: Option<crate::materials::Curve>,
    /// Several fluids (D194, MF1): the law of each fluid and the law of
    /// every cell; empty with one fluid.
    pub laws: Vec<Law>,
    /// See `laws`.
    pub law_of: Vec<u32>,
}

/// Fills the halo cells of B_P on a rank's part of the mesh
/// ([`Balanced::arrays_on_rank`]): it gets B_P per cell with the own cells
/// filled.
pub type HaloFill<'a> = &'a mut dyn FnMut(&mut [[f64; 3]]) -> Result<()>;

/// The arrays of one refresh: B_P V per cell and component, q_f per face,
/// e_b per boundary face.
pub struct Arrays {
    /// B_P V (N) per component.
    pub source: [Vec<f64>; 3],
    /// q_f per face.
    pub jump: Vec<f64>,
    /// e_b per boundary face.
    pub pb: Vec<f64>,
    /// The plain face offsets o_f (the D-weighted Rhie–Chow form of a
    /// volume-of-fluid case takes them in place of q_f).
    pub offset: Vec<f64>,
}

impl Balanced {
    /// The arrays of the discretisation `d` with the pressure weights `w`
    /// and the zero-gradient mask of the pressure gradient.
    pub fn new(
        constants: Constants,
        disc: &foehncraft_fv::disc::Discretisation,
        w: &foehncraft_fv::disc::Soa3,
        zero_gradient: &[f64],
    ) -> Self {
        let ni = disc.n_interior;
        let nf = disc.n_faces;
        let c3 = |s: &foehncraft_fv::disc::Soa3, i: usize| [s.x[i], s.y[i], s.z[i]];
        let d = (0..ni)
            .map(|f| {
                let p = c3(&disc.cell_centroid, disc.owner[f] as usize);
                let mut n = c3(&disc.cell_centroid, disc.neighbour[f] as usize);
                if f >= disc.periodic {
                    let s = c3(&disc.shift, f - disc.periodic);
                    n = [n[0] + s[0], n[1] + s[1], n[2] + s[2]];
                }
                [n[0] - p[0], n[1] - p[1], n[2] - p[2]]
            })
            .collect();
        let r = (ni..nf)
            .map(|f| {
                let p = c3(&disc.cell_centroid, disc.owner[f] as usize);
                let x = c3(&disc.face_centroid, f);
                [x[0] - p[0], x[1] - p[1], x[2] - p[2]]
            })
            .collect();
        let w = (0..w.x.len()).map(|k| c3(w, k)).collect();
        Self {
            constants,
            n_interior: ni,
            owner: disc.owner.clone(),
            neighbour: disc.neighbour.clone(),
            weight: disc.weight.clone(),
            cell_ptr: disc.cell_ptr.clone(),
            cell_faces: disc.cell_faces.clone(),
            d,
            r,
            w,
            zero_gradient: zero_gradient.to_vec(),
            wall: Vec::new(),
            volume: disc.cell_volume.clone(),
            force: Vec::new(),
            wall_part: Vec::new(),
            delta_t: 0.0,
            reference: Vec::new(),
            density: None,
            laws: Vec::new(),
            law_of: Vec::new(),
        }
    }

    /// The reference density of cell `c` (kg/m³).
    pub fn reference_of(&self, c: usize) -> f64 {
        match (self.reference.get(c), self.law_of.get(c)) {
            (Some(&r), _) => r,
            (None, Some(&i)) => self.laws[i as usize].constants.rho_ref,
            (None, None) => self.constants.rho_ref,
        }
    }

    /// Sets the walls that accelerate along their normal: `a` holds the
    /// acceleration a_n n per boundary face (m/s², zero for every other
    /// face). The rows of these faces then take the jump −ρ_P a_n (n·r)
    /// (module documentation). Faces whose pressure enters the gradient
    /// with its value keep it.
    pub fn set_wall_acceleration(&mut self, a: &[[f64; 3]]) {
        debug_assert_eq!(a.len(), self.r.len());
        let rows: Vec<f64> = a
            .iter()
            .zip(&self.r)
            .zip(&self.zero_gradient)
            .map(|((&a, &r), &z)| if z != 0.0 { dot(a, r) } else { 0.0 })
            .collect();
        self.wall = if rows.iter().all(|&x| x == 0.0) {
            Vec::new()
        } else {
            rows
        };
    }

    /// True when a wall row is set.
    pub fn has_wall_rows(&self) -> bool {
        !self.wall.is_empty()
    }

    /// The pressure difference from the cell centre to the face along the
    /// normal, −ρ_P a_n (n·r) (Pa), per boundary face for the walls that
    /// accelerate (zero for the others; empty without one), at the cell
    /// densities `rho` (the density of the flow without them).
    pub fn wall_jumps(&self, rho: Option<&[f64]>) -> Vec<f64> {
        let ni = self.n_interior;
        self.wall
            .iter()
            .enumerate()
            .map(|(fb, &w)| {
                if w == 0.0 {
                    0.0
                } else {
                    let p = self.owner[ni + fb] as usize;
                    -rho.map_or(self.constants.rho0, |r| r[p]) * w
                }
            })
            .collect()
    }

    /// The buoyancy velocity √(|g| |β| ΔT L) over the length `l` (m/s; 0
    /// for an isothermal fluid): the speed scale of a flow driven only by
    /// buoyancy, which bounds the automatic pseudo-time step of the coupled
    /// algorithm (an explicit buoyancy force with steps much longer than
    /// the buoyancy time scale does not settle).
    pub fn speed(&self, l: f64) -> f64 {
        let c = &self.constants;
        (norm(c.g) * c.beta.abs() * self.delta_t * l).sqrt()
    }

    /// The arrays for the cell temperatures `t` (Boussinesq) or the cell
    /// densities `rho` (variable density).
    pub fn arrays(&mut self, t: &[f64], rho: Option<&[f64]>) -> Arrays {
        self.arrays_with(t, rho, None)
    }

    /// [`Balanced::arrays`] with an extra offset per face added to the
    /// face offsets o_f (the surface tension σ κ_f (α_N − α_P) of a
    /// volume-of-fluid case, L3; zero on boundary faces).
    pub fn arrays_with(&mut self, t: &[f64], rho: Option<&[f64]>, extra: Option<&[f64]>) -> Arrays {
        self.build(t, rho, extra, None)
            .expect("no step of the arrays can fail without halo cells")
    }

    /// [`Balanced::arrays_with`] on a rank's part of the mesh (MPI step W5):
    /// the cells have rows for the own cells only, so B_P of the halo
    /// cells, which the offsets q_f of the processor faces need, comes
    /// from the ranks that own them. `halo` gets B_P per cell with the own
    /// cells filled and fills the halo cells (a halo exchange, so that
    /// every rank has bitwise the values of the one-rank run).
    pub fn arrays_on_rank(
        &mut self,
        t: &[f64],
        rho: Option<&[f64]>,
        extra: Option<&[f64]>,
        halo: HaloFill<'_>,
    ) -> Result<Arrays> {
        self.build(t, rho, extra, Some(halo))
    }

    fn build(
        &mut self,
        t: &[f64],
        rho: Option<&[f64]>,
        extra: Option<&[f64]>,
        halo: Option<HaloFill<'_>>,
    ) -> Result<Arrays> {
        // all cells, and the cells with rows (the own cells of a rank)
        let nc = self.volume.len();
        let rows = self.cell_ptr.len() - 1;
        let ni = self.n_interior;
        let nf = self.owner.len();
        let b: Vec<[f64; 3]> = match rho {
            Some(r) if !self.reference.is_empty() => {
                let g = self.constants.g;
                each(r.len().min(self.reference.len()), |c| {
                    g.map(|g| (r[c] - self.reference[c]) * g)
                })
            }
            // several fluids: the law of the fluid of each cell
            _ if !self.laws.is_empty() && !t.is_empty() => {
                each(t.len().min(self.law_of.len()), |c| {
                    self.laws[self.law_of[c] as usize].force(t[c], rho.map(|r| r[c]))
                })
            }
            Some(r) => each(r.len(), |c| self.constants.force_of_density(r[c])),
            // no temperature and one density: the wall rows alone
            None if t.is_empty() => vec![[0.0; 3]; nc],
            None => match &self.density {
                Some(d) => each(t.len(), |c| self.constants.force_of_density(d.at(t[c]))),
                None => t.iter().map(|&x| self.constants.force(x)).collect(),
            },
        };
        // face offsets o_f = ½ (b_P + b_N)·d, o_b = b_P·r
        let o: Vec<f64> = each(nf, |f| {
            let p = self.owner[f] as usize;
            let o = if f < ni {
                let n = self.neighbour[f] as usize;
                let bf = [
                    0.5 * (b[p][0] + b[n][0]),
                    0.5 * (b[p][1] + b[n][1]),
                    0.5 * (b[p][2] + b[n][2]),
                ];
                dot(bf, self.d[f])
            } else {
                dot(b[p], self.r[f - ni])
            };
            extra.map_or(o, |e| o + e[f])
        });
        // B_P: the least-squares operator on the offsets, the faces in the
        // order of the gradient kernel
        // (a wall that accelerates along its normal: ρ_P a_n (n·r) in its
        // zero-gradient row, kept apart as the wall part of B_P)
        let walls = !self.wall.is_empty();
        let row = |c: usize| {
            let mut wall_part = [0.0; 3];
            let (lo, hi) = (self.cell_ptr[c] as usize, self.cell_ptr[c + 1] as usize);
            let mut g = [0.0; 3];
            for k in lo..hi {
                let (f, is_nb) = foehncraft_kernels::unpack_face(self.cell_faces[k]);
                let wk = self.w[k];
                let dk = if f < ni {
                    if is_nb { -o[f] } else { o[f] }
                } else if self.zero_gradient[f - ni] != 0.0 {
                    if walls && self.wall[f - ni] != 0.0 {
                        let rho_p = rho.map_or(self.constants.rho0, |r| r[c]);
                        let dw = rho_p * self.wall[f - ni];
                        let gw = &mut wall_part;
                        gw[0] += wk[0] * dw;
                        gw[1] += wk[1] * dw;
                        gw[2] += wk[2] * dw;
                        dw
                    } else {
                        0.0
                    }
                } else {
                    o[f]
                };
                g[0] += wk[0] * dk;
                g[1] += wk[1] * dk;
                g[2] += wk[2] * dk;
            }
            (g, wall_part)
        };
        let (mut bc, mut wall_part) = if walls {
            each(rows, row).into_iter().unzip()
        } else {
            (each(rows, |c| row(c).0), Vec::new())
        };
        bc.resize(nc, [0.0; 3]);
        if walls {
            wall_part.resize(nc, [0.0; 3]);
        }
        self.wall_part = wall_part;
        if let Some(fill) = halo {
            fill(&mut bc)?;
        }
        let jump: Vec<f64> = each(nf, |f| {
            let p = self.owner[f] as usize;
            if f < ni {
                let n = self.neighbour[f] as usize;
                let (w, wn) = (self.weight[f], 1.0 - self.weight[f]);
                let bf = [
                    w * bc[p][0] + wn * bc[n][0],
                    w * bc[p][1] + wn * bc[n][1],
                    w * bc[p][2] + wn * bc[n][2],
                ];
                o[f] - dot(bf, self.d[f])
            } else {
                o[f] - dot(bc[p], self.r[f - ni])
            }
        });
        let pb: Vec<f64> = (ni..nf)
            .map(|f| {
                let p = self.owner[f] as usize;
                let e = [b[p][0] - bc[p][0], b[p][1] - bc[p][1], b[p][2] - bc[p][2]];
                dot(e, self.r[f - ni])
            })
            .collect();
        let source = std::array::from_fn(|i| each(nc, |c| bc[c][i] * self.volume[c]));
        let lo = t.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = t.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if !t.is_empty() && hi >= lo {
            self.delta_t = self.delta_t.max(hi - lo);
        }
        self.force = b;
        Ok(Arrays {
            source,
            jump,
            pb,
            offset: o,
        })
    }
}

/// Attaches the Boussinesq buoyancy of `case` to the flow (after the energy
/// equation, so that the start temperature gives the first force).
pub fn attach(fl: &mut crate::simplec::Flow, case: &crate::case::FlowCase) -> Result<()> {
    match constants(case)? {
        Some(c) => {
            fl.attach_buoyancy(c)?;
            if let (Some(b), Some((lo, hi))) =
                (fl.buoyancy.as_mut(), crate::energy::temperature_range(case))
            {
                b.delta_t = b.delta_t.max(hi - lo);
            }
            if case.buoyancy.expansion == Expansion::Curve
                && let Some(b) = fl.buoyancy.as_mut()
            {
                b.density = Some(density_curve(case, None)?.0);
                fl.refresh_buoyancy()?;
            }
            // several fluids (D194, MF1): each with its own law; in a heat
            // pipe (stage HP6) only its own reference density, the mean of
            // the start
            if !crate::phase::any(case) {
                attach_laws(fl, case)?;
            } else if let Some(r) = crate::fluids::part_reference_densities(fl)
                && let Some(b) = fl.buoyancy.as_mut()
            {
                b.reference = r;
                fl.refresh_buoyancy()?;
            }
            Ok(())
        }
        None => Ok(()),
    }
}

/// The law of every fluid of a case of several fluids, set on the flow.
fn attach_laws(fl: &mut crate::simplec::Flow, case: &crate::case::FlowCase) -> Result<()> {
    let Some(view) = fl.cht.as_deref().map(|c| c.view.clone()) else {
        return Ok(());
    };
    let (laws, of_zone) = laws(case, &view.mesh.zones)?;
    let Some(b) = fl.buoyancy.as_mut().filter(|_| !laws.is_empty()) else {
        return Ok(());
    };
    b.law_of = (view.cell.iter())
        .map(|&c| of_zone[view.mesh.cell_zone[c as usize] as usize])
        .collect();
    // the buoyancy velocity of the pseudo-time step: the fluid that
    // expands most
    let g = case.gravity.as_ref().map_or([0.0; 3], |g| g.vector);
    b.constants.g = g;
    b.constants.beta = (laws.iter())
        .filter(|l| norm(l.constants.g) > 0.0)
        .map(|l| l.constants.beta.abs())
        .fold(0.0, f64::max);
    b.density = None;
    b.laws = laws;
    fl.refresh_buoyancy()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two cells on a line, cell 0 at x = −h and cell 1 at x = 0, a wall at
    /// x = h/2 that accelerates along x with `a`. A column of fluid that
    /// accelerates with the wall has ∂p/∂x = −ρ a everywhere.
    fn column(h: f64) -> Balanced {
        // the least-squares weights of the pressure with ω = 1/|d|²: cell
        // 0 has the row of the inner face, cell 1 that row and the wall row
        let w = vec![
            [1.0 / h, 0.0, 0.0],
            [-0.5 / h, 0.0, 0.0],
            [1.0 / h, 0.0, 0.0],
        ];
        Balanced {
            constants: Constants::no_force(1.2),
            n_interior: 1,
            owner: vec![0, 1],
            neighbour: vec![1],
            weight: vec![0.5],
            cell_ptr: vec![0, 1, 3],
            cell_faces: vec![
                foehncraft_kernels::pack_face(0, false),
                foehncraft_kernels::pack_face(0, true),
                foehncraft_kernels::pack_face(1, false),
            ],
            d: vec![[h, 0.0, 0.0]],
            r: vec![[0.5 * h, 0.0, 0.0]],
            w,
            zero_gradient: vec![1.0],
            wall: Vec::new(),
            volume: vec![h, h],
            force: Vec::new(),
            wall_part: Vec::new(),
            delta_t: 0.0,
            reference: Vec::new(),
            density: None,
            laws: Vec::new(),
            law_of: Vec::new(),
        }
    }

    /// The row of a wall that accelerates gives the cell at the wall the
    /// full pressure gradient (half without it), leaves the face flux of
    /// the momentum interpolation at zero and gives the wall face its
    /// pressure; a wall at rest changes nothing.
    #[test]
    fn a_wall_that_accelerates_gives_its_row_the_jump() {
        let (h, rho, a) = (0.01, 1.2, 680.0);
        let mut b = column(h);
        // without a wall row: nothing
        let none = b.arrays(&[], None);
        assert!(!b.has_wall_rows() && b.wall_part.is_empty());
        assert!(none.source.iter().flatten().all(|&x| x == 0.0));
        assert!(none.jump.iter().chain(&none.pb).all(|&x| x == 0.0));
        // a wall at rest sets no row
        b.set_wall_acceleration(&[[0.0; 3]]);
        assert!(!b.has_wall_rows());
        b.set_wall_acceleration(&[[a, 0.0, 0.0]]);
        assert!(b.has_wall_rows());
        let arr = b.arrays(&[], None);
        // the pressure of the column and the gradient of the kernels,
        // whose wall row is zero
        let p = [rho * a * h, 0.0];
        let grad = [(p[1] - p[0]) / h, -0.5 / h * (p[0] - p[1])];
        assert!(
            (grad[1] / (-0.5 * rho * a) - 1.0).abs() < 1e-14,
            "the half gradient"
        );
        // G̃ = ∇p − B is the gradient of the column in both cells
        for (c, gc) in grad.iter().enumerate() {
            let g = gc - arr.source[0][c] / h;
            assert!((g / (-rho * a) - 1.0).abs() < 1e-14, "cell {c}: {g}");
        }
        assert_eq!(b.wall_part[0], [0.0; 3]);
        assert!((b.wall_part[1][0] / (0.5 * rho * a) - 1.0).abs() < 1e-14);
        // the momentum interpolation: (p_N − p_P) − ∇p̄·d − q_f = 0
        let rc = (p[1] - p[0]) - 0.5 * (grad[0] + grad[1]) * h - arr.jump[0];
        assert!(rc.abs() < 1e-12 * rho * a * h, "face flux term {rc}");
        // the wall face: p_b = p_P + ∇p_P·r + e_b, and the difference of
        // the reports
        let pb = p[1] + grad[1] * 0.5 * h + arr.pb[0];
        assert!((pb / (-0.5 * rho * a * h) - 1.0).abs() < 1e-14, "p_b {pb}");
        let j = b.wall_jumps(None);
        assert!((j[0] / (-0.5 * rho * a * h) - 1.0).abs() < 1e-14);
        // with cell densities the row takes the density of its cell
        let arr2 = b.arrays(&[], Some(&[5.0, 2.4]));
        assert!((arr2.source[0][1] / arr.source[0][1] - 2.0).abs() < 1e-14);
        assert!((b.wall_jumps(Some(&[5.0, 2.4]))[0] / j[0] - 2.0).abs() < 1e-14);
        // a face whose pressure enters with its value keeps it
        b.zero_gradient[0] = 0.0;
        b.set_wall_acceleration(&[[a, 0.0, 0.0]]);
        assert!(!b.has_wall_rows());
    }
}
