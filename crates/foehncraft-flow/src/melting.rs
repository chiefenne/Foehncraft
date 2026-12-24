//! Melting and solidification (step 41, stage C1): the latent heat of a
//! material that changes between solid and liquid, on the fixed mesh.
//!
//! The enthalpy method (Voller & Prakash, Int. J. Heat Mass Transfer 30
//! (1987) 1709; Voller & Swaminathan, Numer. Heat Transfer B 19 (1991) 175):
//! every cell of a melting material carries its liquid fraction f (0 solid,
//! 1 liquid) and the energy equation stores ρ (h_s(T) + L f). The front is
//! where f lies between 0 and 1; it is not tracked, and no mesh moves.
//!
//! Two kinds of materials:
//!
//! - a pure substance changes at one temperature T_m (`temperature`): while
//!   a cell changes it stays at T_m and f follows from the heat balance;
//! - a mixture or an alloy changes between `solidus` and `liquidus`: f runs
//!   linearly from 0 to 1 between them.
//!
//! The latent term ρ V L (a₀ f + a₁ fⁿ + a₂ fⁿ⁻¹)/Δt (the coefficients of
//! the time scheme) is a source of the energy rows. In a changing cell it is
//! linearised about the temperature T* that belongs to f, S = Q − G (T − T*)
//! with G > 0 on the diagonal, and the solved T gives the new f = f* +
//! (T − T*) G Δt/(a₀ ρ V L). A pure substance takes a stiff G, so that the
//! cell stays at T_m; a mixture the true slope. Cells that start or stop
//! changing are found by repeating the energy solve within the outer
//! iteration until no f moves more than `tolerance`. What the rows store is
//! what the liquid fraction holds, so the heat balance closes at the
//! tolerance of the linear solver in every step.
//!
//! c_p and k of a cell are those of its phases, weighted with f; between
//! two cells k is the mean over the temperatures between them, ∫k dT/ΔT
//! (Kirchhoff's transform), so a cell at T_m conducts to a colder one as
//! solid and to a warmer one as liquid. The density is one value
//! (that of the liquid) in both phases: the change of volume is stage C3.
//! A melting solid region takes the same model.
//!
//! **The melt flows (stage C2).** The solid stands still and holds the
//! velocity with the drag −C (1 − f)²/(f³ + ε) **u** per volume, implicit in
//! the momentum rows (the sink of [`crate::immersed`], on the CPU and the
//! GPU); **u** is the velocity of the mixture, that of the liquid times f.
//! What flows is liquid and carries h_l = h_s + L; the solid carries
//! nothing. So the latent heat is not convected apart: ∇·(ρ**u** L) = 0 for
//! one density. In the melting range of an alloy the drag is that of a
//! porous solid, C = 180 μ/λ² with the spacing λ of its dendrites; for a
//! pure substance C only stops the front cells and the result must not
//! depend on it on a fine mesh. The flow of a step sees the f of the energy
//! equation before it (the last outer iteration, or the last step).
//!
//! Case file:
//!
//! ```toml
//! [materials.wax]
//! density = 800.0
//! specific_heat = 2200.0               # of the liquid
//! conductivity = 0.15
//! [materials.wax.melting]
//! temperature = 301.0                  # or solidus = .. and liquidus = ..
//! latent_heat = 2.4e5                  # J/kg
//! solid = { specific_heat = 1900.0, conductivity = 0.35 }
//!
//! [energy.melting]                     # optional: the solution settings
//! iterations = 50
//! tolerance = 1e-8
//! ```

use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use serde::{Deserialize, Serialize};

use crate::diag::{self, Diagnostic};
use crate::materials::{Curve, Property, RegionKind};
use crate::melting_front::{Front, Geometry};

/// The name of the liquid fraction in the outputs and the restart file.
pub const FIELD: &str = "liquid_fraction";

/// How much stiffer than the row the latent term of a pure substance is: a
/// repeat of the solve reduces the distance from T_m about by this factor.
const STIFF: f64 = 1e3;

/// The drag of the solid on the melt, where nothing else is given
/// (kg/(m³ s)).
const DRAG: f64 = 1e6;

/// ε of the drag C (1 − f)²/(f³ + ε): the solid holds the velocity with
/// C/ε, a finite number.
const DRAG_EPS: f64 = 1e-3;

/// The largest drag of the solid in units of the inertia ρ/Δt.
pub(crate) const DRAG_LIMIT: f64 = 1e4;

/// The solve within a call from which neighbours at the front take turns in
/// starting and ending their change.
const SINGLE: usize = 6;

/// A cell that has started and ended its change this often in one call has
/// no solution in either state (the conductance and the heat capacity jump
/// with the phase): it stays in its change, and the little heat beyond the
/// end stays with it for the next step.
const TURNS: u8 = 6;

/// The tolerance of one linear solve relative to its first residual, at
/// least: the energy equation is solved again from the result until f
/// stands still, so the residual keeps falling from solve to solve.
pub(crate) const PASS_TOLERANCE: f64 = 1e-6;

/// `[materials.<name>.melting]`: the change between solid and liquid. The
/// other keys of the material are those of the liquid.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MeltingSection {
    /// Melting temperature of a pure substance (K); or `solidus` and
    /// `liquidus`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// The temperature below which a mixture or an alloy is solid (K).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub solidus: Option<f64>,
    /// The temperature above which it is liquid (K).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub liquidus: Option<f64>,
    /// Latent heat of melting L (J/kg).
    pub latent_heat: f64,
    /// The properties of the solid; what is left out is that of the liquid.
    #[serde(skip_serializing_if = "SolidPhase::is_empty")]
    pub solid: SolidPhase,
    /// C of the drag C (1 − f)²/(f³ + 0.001) of the solid on the melt that
    /// flows (kg/(m³ s), default 1e6); or `dendrite_spacing`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub drag: Option<f64>,
    /// The spacing λ of the dendrites between solidus and liquidus (m): the
    /// drag of a packed solid after Kozeny and Carman, C = 180 μ/λ².
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dendrite_spacing: Option<f64>,
    /// Where the values come from.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// `solid` of `[materials.<name>.melting]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct SolidPhase {
    /// Specific heat of the solid c_p (J/(kg K)).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<Property>,
    /// Thermal conductivity of the solid k (W/(m K)).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<Property>,
    /// Density of the solid ρ (kg/m³): with a free surface (`[vof]`) the
    /// change of volume lifts or lowers it (stage C3); without one a run
    /// keeps the density of the liquid for both.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub density: Option<f64>,
}

impl SolidPhase {
    fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// How the front of a pure substance is found (`front` of `[energy.melting]`).
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "lowercase")]
pub enum FrontMethod {
    /// The enthalpy method: the cell that changes conducts from its centre.
    #[default]
    Enthalpy,
    /// The front as a plane inside the cell that changes
    /// ([`crate::melting_front`]; stage C4).
    Sharp,
}

/// `[energy.melting]`: how the liquid fraction is solved.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MeltingSettings {
    /// The energy solves within one outer iteration, at most (default 50).
    pub iterations: usize,
    /// The largest change of the liquid fraction between two of them at
    /// which they stop (default 1e-8).
    pub tolerance: f64,
    /// The start value of the liquid fraction in cells that start exactly at
    /// the melting temperature of a pure substance, where the temperature
    /// alone does not say it (default 1: liquid).
    pub initial_liquid_fraction: f64,
    /// `enthalpy` (the default) or `sharp`: the front of pure substances as
    /// a plane inside the cell that changes, for the heat and the friction
    /// beside it; about second order in the cell size.
    pub front: FrontMethod,
}

impl Default for MeltingSettings {
    fn default() -> Self {
        Self {
            iterations: 50,
            tolerance: 1e-8,
            initial_liquid_fraction: 1.0,
            front: FrontMethod::default(),
        }
    }
}

/// The melting model of one material of the energy equation.
#[derive(Debug, Clone)]
pub struct Model {
    /// Solidus (K); T_m of a pure substance.
    pub solidus: f64,
    /// Liquidus (K); T_m of a pure substance.
    pub liquidus: f64,
    /// L (J/kg).
    pub latent: f64,
    /// c_p(T) of the solid.
    pub cp: Curve,
    /// k(T) of the solid.
    pub k: Curve,
    /// C of the drag of the solid (kg/(m³ s)).
    pub drag: f64,
    /// ρ of the solid (kg/m³), where given.
    pub rho: Option<f64>,
}

/// The substance that melts below a free surface (stage C3): it fills the
/// volume fraction α of a cell, the gas above it the rest.
///
/// The solid does not move, so its volume is what a cell keeps: f stands
/// here for 1 − σ with the volume fraction σ of the solid in the cell, and
/// lies between 1 − α (all of the substance solid) and 1. A solid that
/// grows by dσ takes ρ_s dσ of the liquid, which filled ρ_s/ρ_l dσ: the
/// difference (1 − ρ_s/ρ_l) dσ is new volume, a source of the continuity
/// and of α. The latent heat is that of the mass of the solid, ρ_s L dσ.
#[derive(Debug, Clone)]
pub struct Free {
    /// α per cell.
    pub alpha: Vec<f64>,
    /// α per cell at the start of the step.
    pub before: Vec<f64>,
    /// ρ of the liquid and of the solid (kg/m³).
    pub rho: [f64; 2],
    /// ρ c_p of the gas (J/(m³ K)).
    pub gas_capacity: f64,
    /// k of the gas (W/(m K)).
    pub gas_k: f64,
}

impl Free {
    /// ρ c_p of a cell (J/(m³ K)) with the volume fractions `a` of the
    /// substance and `1 − f` of its solid, `cp` those of solid and liquid.
    pub fn capacity(&self, a: f64, f: f64, cp: [f64; 2]) -> f64 {
        let s = (1.0 - f).clamp(0.0, 1.0);
        let a = a.max(s);
        (a - s) * self.rho[0] * cp[1] + s * self.rho[1] * cp[0] + (1.0 - a) * self.gas_capacity
    }

    /// The heat above the melting range per volume of the substance that
    /// stays in place (J/m³) at the temperature `t`: ∫ρ c_p dT with the
    /// densities of the phases; `h` its enthalpy without the latent heat.
    pub fn heat(&self, h: &crate::energy::Enthalpy, m: &Model, t: f64) -> f64 {
        let [l, s] = self.rho;
        let (a, b) = (h.at(m.solidus), h.at(m.liquidus));
        s * (h.at(t.min(m.solidus)) - a)
            + 0.5 * (s + l) * (h.at(t.clamp(m.solidus, m.liquidus)) - a)
            + l * (h.at(t.max(m.liquidus)) - b)
    }
}

/// The least α of a cell in which the substance changes phase.
const LEAST: f64 = 0.01;

impl Model {
    /// The model of `[materials.<owner>.melting]`, `cp` and `k` the curves of
    /// the liquid; MEL001 for values that do not fit.
    pub fn resolve(
        s: &MeltingSection,
        owner: &str,
        m: &crate::materials::MaterialSection,
        env: &crate::expr::Env,
        cond: crate::materials::Conditions,
        cp: &Curve,
        k: &Curve,
    ) -> Result<Self> {
        let key = format!("{owner}.melting");
        let (ts, tl) = s.range().map_err(|e| {
            diag::err(Diagnostic::new(diag::MELTING, format!("[{key}] {e}")).key(key.clone()))
        })?;
        let of = |p: &Option<Property>, what: &str, liquid: &Curve| match p {
            Some(p) => crate::materials::curve(p, what, &format!("{key}.solid"), m, env, cond),
            None => Ok(liquid.clone()),
        };
        Ok(Self {
            solidus: ts,
            liquidus: tl,
            latent: s.latent_heat,
            cp: of(&s.solid.specific_heat, "specific_heat", cp)?,
            k: of(&s.solid.conductivity, "conductivity", k)?,
            rho: s.solid.density,
            drag: match (s.drag, s.dendrite_spacing) {
                (Some(c), None) => c,
                (None, Some(l)) => {
                    let mu = m.viscosity.as_ref().ok_or_else(|| {
                        diag::err(
                            Diagnostic::new(
                                diag::MELTING,
                                format!(
                                    "[{key}] dendrite_spacing needs the viscosity of the material"
                                ),
                            )
                            .key(format!("{key}.dendrite_spacing")),
                        )
                    })?;
                    let mu = crate::materials::curve(mu, "viscosity", owner, m, env, cond)?;
                    180.0 * mu.at(tl) / (l * l)
                }
                _ => DRAG,
            },
        })
    }

    /// The drag of the solid on the melt per volume and velocity,
    /// C (1 − f)²/(f³ + ε) (kg/(m³ s); Voller & Prakash 1987, the form of
    /// Kozeny and Carman): nothing in the liquid, C/ε in the solid.
    pub fn resistance(&self, f: f64) -> f64 {
        let f = f.clamp(0.0, 1.0);
        self.drag * (1.0 - f) * (1.0 - f) / (f * f * f + DRAG_EPS)
    }

    /// The liquid fraction at the temperature `t` of a cell in equilibrium;
    /// `at` where the temperature does not say it (a pure substance exactly
    /// at T_m).
    pub fn fraction(&self, t: f64, at: f64) -> f64 {
        let r = self.liquidus - self.solidus;
        if r > 0.0 {
            ((t - self.solidus) / r).clamp(0.0, 1.0)
        } else if t < self.solidus {
            0.0
        } else if t > self.solidus {
            1.0
        } else {
            at
        }
    }
}

impl MeltingSection {
    /// The solidus and liquidus (K), equal for a pure substance.
    fn range(&self) -> std::result::Result<(f64, f64), String> {
        let ok = |t: f64| t > 0.0 && t.is_finite();
        if !(self.latent_heat > 0.0 && self.latent_heat.is_finite()) {
            return Err(format!(
                "latent_heat must be > 0 (J/kg), is {}",
                self.latent_heat
            ));
        }
        for (k, v) in [
            ("drag", self.drag),
            ("dendrite_spacing", self.dendrite_spacing),
        ] {
            if let Some(v) = v.filter(|v| !(*v > 0.0 && v.is_finite())) {
                return Err(format!("{k} must be > 0, is {v}"));
            }
        }
        if self.drag.is_some() && self.dendrite_spacing.is_some() {
            return Err("takes either `drag` or `dendrite_spacing`".to_string());
        }
        match (self.temperature, self.solidus, self.liquidus) {
            (Some(t), None, None) if ok(t) => Ok((t, t)),
            (None, Some(a), Some(b)) if ok(a) && ok(b) && a < b => Ok((a, b)),
            (None, Some(a), Some(b)) => Err(format!(
                "needs 0 < solidus < liquidus (K), has {a} and {b}; a substance that melts at \
                 one temperature takes `temperature`"
            )),
            (Some(t), None, None) => Err(format!("temperature must be > 0 K, is {t}")),
            _ => Err(
                "needs either `temperature` (a pure substance) or both `solidus` and \
                      `liquidus` (a mixture or an alloy)"
                    .to_string(),
            ),
        }
    }
}

/// The liquid fraction of the cells of the energy equation with its time
/// levels.
#[derive(Debug, Clone)]
pub struct Melt {
    settings: MeltingSettings,
    /// The cells of melting materials.
    pub cells: Vec<u32>,
    /// f per cell of the mesh (1 in a fluid and 0 in a solid that does not
    /// melt, for the output).
    pub f: Vec<f64>,
    /// fⁿ, fⁿ⁻¹ and the one before (for a step taken back).
    old: [Vec<f64>; 3],
    valid: Option<Vec<f64>>,
    /// True once a restart file gave f.
    loaded: bool,
    /// Σ |S|/d over the faces of each cell (m).
    shape: Vec<f64>,
    /// The latent rows (cell, Q + G T*, G) of the last refresh.
    pub rows: Vec<(u32, f64, f64)>,
    /// f per row at which it was linearised, T* and ∂f/∂T (0: a cell of one
    /// phase).
    at: Vec<[f64; 3]>,
    /// The cells of the mesh that change in the present solve.
    changing: Vec<bool>,
    /// how often each cell started or ended its change in this call
    turns: Vec<u8>,
    /// Scratch: how far each cell is past the end or the start of its change
    /// (in units of f).
    past: Vec<f64>,
    /// The temperatures of the last pass, per row.
    before: Vec<f64>,
    /// The cells that ended their change in this call (sharp front): each
    /// does so once. As a front cell and as a cell of one phase it conducts
    /// over different distances, so that neither may fit; the front cell
    /// with f beyond 0..1 holds its heat and is the state that remains.
    ended: Vec<bool>,
    /// The free surface above the substance (stage C3).
    pub free: Option<Free>,
    /// The sharp front of the pure substances (`front = "sharp"`).
    front: Option<Box<Front>>,
    /// Energy solves of the last call, and the last change of f.
    pub passes: usize,
    /// The largest change of f in the last pass.
    pub change: f64,
    /// Calls that ended at `iterations` with f still moving.
    pub unconverged: usize,
}

/// What a refresh of the latent rows reads of the energy equation.
pub struct RowInput<'a> {
    /// The material models by cell.
    pub model: &'a dyn Fn(usize) -> Option<&'a Model>,
    /// ρ c_p per cell.
    pub cap: &'a [f64],
    /// ρ per cell.
    pub rho: &'a [f64],
    /// The larger k of the two phases per cell.
    pub k: &'a dyn Fn(usize) -> f64,
    /// Cell volumes.
    pub volume: &'a [f64],
    /// The coefficients of the time scheme.
    pub a: [f64; 3],
    /// Δt.
    pub dt: f64,
}

impl Melt {
    /// The start state at the temperatures `t`; `rest` is f of the cells
    /// that do not melt.
    pub fn new<'a>(
        settings: MeltingSettings,
        t: &[f64],
        model: &dyn Fn(usize) -> Option<&'a Model>,
        rest: &dyn Fn(usize) -> f64,
        shape: Vec<f64>,
    ) -> Self {
        let mut cells = Vec::new();
        let f: Vec<f64> = t
            .iter()
            .enumerate()
            .map(|(c, &t)| match model(c) {
                Some(m) => {
                    cells.push(c as u32);
                    m.fraction(t, settings.initial_liquid_fraction)
                }
                None => rest(c),
            })
            .collect();
        Self {
            settings,
            cells,
            old: [f.clone(), f.clone(), f.clone()],
            f,
            valid: None,
            loaded: false,
            shape,
            rows: Vec::new(),
            at: Vec::new(),
            changing: vec![false; t.len()],
            turns: vec![0; t.len()],
            past: vec![0.0; t.len()],
            before: Vec::new(),
            ended: vec![false; t.len()],
            free: None,
            front: None,
            passes: 0,
            change: 0.0,
            unconverged: 0,
        }
    }

    /// f of cell `c` when all of its substance is solid.
    fn low(&self, c: usize) -> f64 {
        self.free
            .as_ref()
            .map_or(0.0, |w| 1.0 - w.alpha[c].max(1.0 - self.f[c]))
    }

    /// The liquid part of the substance in cell `c`, 0 to 1.
    pub fn liquid(&self, c: usize) -> f64 {
        let f = self.f[c].clamp(0.0, 1.0);
        match &self.free {
            Some(w) if f < 1.0 => (1.0 - (1.0 - f) / w.alpha[c].max(1.0 - f)).max(0.0),
            _ => f,
        }
    }

    /// Takes α of the free surface; the first call turns the liquid part
    /// of the start state into 1 − σ (a restart file holds that already).
    pub fn set_free(&mut self, free: Free) {
        if self.free.is_none() && !self.loaded {
            for (f, a) in self.f.iter_mut().zip(&free.alpha) {
                *f = 1.0 - a * (1.0 - *f);
            }
            self.old = [self.f.clone(), self.f.clone(), self.f.clone()];
        }
        self.free = Some(free);
    }

    /// The volume that the solid of the last step made, over the cell
    /// volume (after [`Melt::step_start`]).
    pub fn expansion(&self) -> Option<Vec<f64>> {
        let [l, s] = self.free.as_ref()?.rho;
        let made = 1.0 - s / l;
        let new = self.old[1].iter().zip(&self.old[0]);
        Some(new.map(|(a, b)| made * (a - b)).collect())
    }

    /// Whether the case wants the sharp front.
    pub fn wants_front(&self) -> bool {
        self.settings.front == FrontMethod::Sharp
    }

    /// The sharp front with the geometry it needs.
    pub fn set_front(&mut self, geo: Geometry) {
        self.front = Some(Box::new(Front::new(geo, &self.f)));
    }

    /// The factors of the sharp front on the conductance of the faces, seen
    /// from the owner and the neighbour, at the temperatures `t` of the
    /// cells and `tf` of the faces; `k` is the conductivity of a cell in a
    /// phase, `face` the temperature of a boundary face or of a face
    /// between two materials; `first` in the first solve of a call.
    pub fn conductance<'a>(
        &mut self,
        t: &[f64],
        tf: &[f64],
        model: &(dyn Fn(usize) -> Option<&'a Model> + Sync),
        k: &dyn Fn(usize, f64) -> f64,
        face: &dyn Fn(usize) -> f64,
        first: bool,
    ) -> Option<&[[f64; 2]]> {
        let front = self.front.as_deref_mut()?;
        if first {
            for (a, &f) in self.changing.iter_mut().zip(&self.f) {
                *a = f != 0.0 && f != 1.0;
            }
            front.restart(&self.f);
            self.ended.fill(false);
            // a solid beside a liquid without a front between them (the
            // start of a run): the front starts in the cell that the
            // stronger heat flow changes
            let (owner, neighbour, split) = front.pairs();
            let mut on = Vec::new();
            for (f, (&o, &n)) in owner.iter().zip(neighbour).enumerate() {
                let (o, n) = (o as usize, n as usize);
                if split[f] || self.changing[o] || self.changing[n] || self.f[o] == self.f[n] {
                    continue;
                }
                let Some(m) = model(o) else { continue };
                let (s, l) = if self.f[o] == 0.0 { (o, n) } else { (n, o) };
                let melts = k(l, 1.0) * (t[l] - m.solidus) > k(s, 0.0) * (m.solidus - t[s]);
                on.push(if melts { s } else { l });
            }
            // a wall or another material beyond T_m beside a cell of one
            // phase: the front starts at that face, not when the centre of
            // the cell has passed T_m
            for (f, &split) in split.iter().enumerate() {
                if !split {
                    continue;
                }
                for c in [Some(&owner[f]), neighbour.get(f)].into_iter().flatten() {
                    let c = *c as usize;
                    let Some(m) = model(c) else { continue };
                    let d = face(f) - m.solidus;
                    if !self.changing[c]
                        && (self.f[c] == 1.0 && d < 0.0 || self.f[c] == 0.0 && d > 0.0)
                    {
                        on.push(c);
                    }
                }
            }
            for c in on {
                self.changing[c] = true;
            }
        }
        let melting = |c: usize| model(c).map(|m| m.solidus);
        front.update(t, tf, &self.changing, &melting);
        Some(&front.factor)
    }

    /// The factor of the sharp front on the friction of every interior face
    /// and whether each cell holds the front, from the state alone.
    pub fn friction<'a>(
        &mut self,
        t: &[f64],
        model: &(dyn Fn(usize) -> Option<&'a Model> + Sync),
    ) -> Option<(&[f64], Vec<bool>)> {
        let front = self.front.as_deref_mut()?;
        let holds: Vec<bool> = self.f.iter().map(|&f| f != 0.0 && f != 1.0).collect();
        front.restart(&self.f);
        let melting = |c: usize| model(c).map(|m| m.solidus);
        front.update(t, &[], &holds, &melting);
        Some((&front.friction, holds))
    }

    /// The latent rows at the current f; `first` in the first solve of a
    /// call.
    pub fn refresh(&mut self, i: &RowInput<'_>, first: bool) {
        if first && self.front.is_none() {
            for c in 0..self.f.len() {
                self.changing[c] = self.f[c] > self.low(c) && self.f[c] < 1.0;
            }
        }
        self.rows.clear();
        self.at.clear();
        let [a0, a1, a2] = i.a;
        for &c in &self.cells {
            let j = c as usize;
            let Some(m) = (i.model)(j) else { continue };
            let f = self.f[j];
            if f >= 1.0 && self.low(j) > 1.0 - LEAST {
                continue;
            }
            let store = i.rho[j] * i.volume[j] * m.latent / i.dt;
            let q = -store * (a0 * f + a1 * self.old[0][j] + a2 * self.old[1][j]);
            let range = m.liquidus - m.solidus;
            let (ts, g) = if self.changing[j] {
                let stiff = STIFF * (a0 * i.cap[j] * i.volume[j] / i.dt + (i.k)(j) * self.shape[j]);
                let g = if range > 0.0 {
                    stiff.min(store * a0 / range)
                } else {
                    stiff
                };
                (m.solidus + f * range, g)
            } else {
                (0.0, 0.0)
            };
            self.rows.push((c, q + g * ts, g));
            self.at.push([f, ts, g / (store * a0)]);
        }
    }

    /// Takes the solved temperatures `t`: the new f, and the cells that start
    /// or end their change; true when the energy equation has to be solved
    /// again. `t_old` are those at the start of the step (read by the sharp
    /// front only), `faces` the two cells of every interior face.
    pub fn update<'a>(
        &mut self,
        t: &[f64],
        t_old: &[f64],
        cp: &[f64],
        model: &dyn Fn(usize) -> Option<&'a Model>,
        faces: (&[u32], &[u32]),
        pass: usize,
    ) -> bool {
        let mut change = 0.0f64;
        let first = self.before.len() != self.rows.len() || pass == 0;
        if first {
            self.before = vec![f64::NAN; self.rows.len()];
            self.turns.fill(0);
        }
        self.past.fill(0.0);
        let sharp = self.front.is_some();
        // the cells of the sharp front that end their change, and their f
        let mut done: Vec<(usize, f64)> = Vec::new();
        for (r, (&(c, _, _), &[f, ts, slope])) in self.rows.iter().zip(&self.at).enumerate() {
            let j = c as usize;
            let Some(m) = model(j) else { continue };
            let heat = cp[j] / m.latent;
            if self.changing[j] {
                let x = f + slope * (t[j] - ts);
                // (a cell that ended its change in this call and took it up
                // again goes on as in the enthalpy method: two neighbours
                // that end and wake each other would store heat without end)
                if sharp && !self.ended[j] {
                    // what the cell held at the start of the step, in units
                    // of the latent heat: beyond it, it gained or lost heat
                    let held = self.old[0][j] + heat * (t_old[j] - m.solidus);
                    change = change.max((x - f).abs());
                    let moved = heat * (t[j] - self.before[r]).abs();
                    change = change.max(if first { f64::INFINITY } else { moved });
                    self.before[r] = t[j];
                    self.f[j] = x;
                    let place = self.front.as_deref().map_or(x, |f| f.place(j));
                    if x <= 0.0 && x <= held && place <= 0.0 {
                        done.push((j, 0.0));
                    } else if x >= 1.0 && x >= held && place >= 1.0 {
                        done.push((j, 1.0));
                    }
                    continue;
                }
                self.f[j] = if self.turns[j] >= TURNS && !sharp && self.free.is_none() {
                    x
                } else {
                    x.clamp(self.low(j), 1.0)
                };
                self.past[j] = (x - self.f[j]).abs();
                change = change.max((x - f).abs());
            } else {
                // a cell of one phase past the start of its change
                self.past[j] = heat
                    * if f <= self.low(j) {
                        (t[j] - m.solidus).max(0.0)
                    } else {
                        (m.liquidus - t[j]).max(0.0)
                    };
                change = change.max(self.past[j]);
            }
            // the properties follow T: their heat in units of the latent heat
            let moved = heat * (t[j] - self.before[r]).abs();
            change = change.max(if first { f64::INFINITY } else { moved });
            self.before[r] = t[j];
        }
        // all cells past an end take the other state at once; if that does
        // not settle (neighbours at the front that change places), only the
        // one of each group that is furthest past it
        let mut hold = Vec::new();
        if pass >= SINGLE {
            hold = vec![false; self.past.len()];
            for (&o, &n) in faces.0.iter().zip(faces.1) {
                let (o, n) = (o as usize, n as usize);
                if o < hold.len() && n < hold.len() && self.past[o] > 0.0 && self.past[n] > 0.0 {
                    let o_first = (self.past[o], n) > (self.past[n], o);
                    hold[if o_first { n } else { o }] = true;
                }
            }
        }
        for &c in &self.cells {
            let j = c as usize;
            if self.past[j] > 0.0 && !hold.get(j).is_some_and(|h| *h) {
                self.changing[j] = !self.changing[j];
                self.turns[j] = self.turns[j].saturating_add(1);
            }
        }
        if let Some(front) = self.front.as_deref_mut() {
            for &(j, f) in &done {
                self.f[j] = f;
                self.changing[j] = false;
                self.ended[j] = true;
                change = f64::INFINITY;
            }
            // the front goes on into the neighbours of the other phase
            if pass < SINGLE && !done.is_empty() {
                let (owner, neighbour, split) = front.pairs();
                let mut on = Vec::new();
                for &(j, f) in &done {
                    for k in front.faces_of(j) {
                        if k >= neighbour.len() || split[k] {
                            continue;
                        }
                        let (o, n) = (owner[k] as usize, neighbour[k] as usize);
                        let other = if o == j { n } else { o };
                        if !self.changing[other] && self.f[other] == 1.0 - f {
                            on.push(other);
                        }
                    }
                }
                for c in on {
                    self.changing[c] = true;
                }
            }
            // (the heat flow of the step follows the place: ten times tighter)
            let far = front.settle(&self.f, &self.changing);
            change = change.max(10.0 * far);
        }
        self.passes = pass + 1;
        self.change = change;
        let again = change > self.settings.tolerance;
        if again && self.passes >= self.settings.iterations {
            self.unconverged += 1;
            return false;
        }
        again
    }

    /// Start of a time step.
    pub fn step_start(&mut self, has_old: bool) {
        self.old[2] = self.old[1].clone();
        if has_old {
            self.old[1] = self.old[0].clone();
        }
        self.old[0] = self.f.clone();
        // (what a cell holds beyond the end of its change is in the old
        // level and leaves it as heat in this step)
        if self.front.is_none() && self.free.is_none() {
            for &c in &self.cells {
                let f = &mut self.f[c as usize];
                *f = f.clamp(0.0, 1.0);
            }
        }
    }

    /// Takes the last step back.
    pub fn step_back(&mut self) {
        self.f = self.old[0].clone();
        self.old[0] = self.old[1].clone();
        self.old[1] = self.old[2].clone();
    }

    /// Keeps the state as the last valid one.
    pub fn keep_valid(&mut self) {
        self.valid = Some(self.f.clone());
    }

    /// The last valid state back.
    pub fn rewind(&mut self) {
        if let Some(v) = &self.valid {
            self.f = v.clone();
        }
    }

    /// After a rewind of a step: the level n−1 back into n.
    pub fn rewind_levels(&mut self) {
        self.old[0] = self.old[1].clone();
    }

    /// f and its level before, for the restart file and the fields.
    pub fn state(&self) -> (Vec<f64>, Vec<f64>) {
        (self.f.clone(), self.old[0].clone())
    }

    /// The state of a restart file.
    pub fn load(&mut self, f: &[f64], old: Option<&[f64]>) {
        self.loaded = true;
        self.f = f.to_vec();
        self.old[0] = old.unwrap_or(f).to_vec();
    }

    /// a₀ f + a₁ fⁿ + a₂ fⁿ⁻¹ of cell `c`.
    pub fn rate(&self, c: usize, a: [f64; 3]) -> f64 {
        a[0] * self.f[c] + a[1] * self.old[0][c] + a[2] * self.old[1][c]
    }
}

/// The solid and the liquid of one region (report and `melting.csv`).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct RegionMelt {
    /// The region.
    pub region: String,
    /// The mean liquid fraction by volume.
    pub liquid_fraction: f64,
    /// The volume of the liquid (m³).
    pub liquid_volume: f64,
    /// The volume of the solid (m³).
    pub solid_volume: f64,
    /// The latent heat held by the liquid, Σ ρ V L f (J).
    pub latent_heat: f64,
}

/// [`region`] of a substance with a free surface, from the cells
/// `(f, α, V)`: the volumes are those of the substance, the latent heat
/// that of its liquid, ρ_l L.
pub(crate) fn region_free(name: &str, cells: &[(f64, f64, f64)], heat: f64) -> RegionMelt {
    let solid = cells.iter().map(|x| (1.0 - x.0) * x.2).exact_sum();
    let liquid = cells
        .iter()
        .map(|x| (x.1 - (1.0 - x.0)).max(0.0) * x.2)
        .exact_sum();
    let volume = solid + liquid;
    RegionMelt {
        region: name.to_string(),
        liquid_fraction: if volume > 0.0 { liquid / volume } else { 0.0 },
        liquid_volume: liquid,
        solid_volume: solid,
        latent_heat: liquid * heat,
    }
}

/// The sums of [`RegionMelt`] over the cells `(f, V, ρ L)` of a region.
pub(crate) fn region(name: &str, cells: &[(f64, f64, f64)]) -> RegionMelt {
    let sum = |g: &dyn Fn(&(f64, f64, f64)) -> f64| cells.iter().map(g).exact_sum();
    let volume = sum(&|x| x.1);
    let liquid = sum(&|x| x.0.clamp(0.0, 1.0) * x.1);
    RegionMelt {
        region: name.to_string(),
        liquid_fraction: if volume > 0.0 { liquid / volume } else { 0.0 },
        liquid_volume: liquid,
        solid_volume: sum(&|x| (1.0 - x.0.clamp(0.0, 1.0)) * x.1),
        latent_heat: sum(&|x| x.0 * x.1 * x.2),
    }
}

/// The regions of `case` whose material melts (`fluid` for the `[fluid]`).
pub fn regions(case: &crate::case::FlowCase) -> Vec<String> {
    let melts = |n: &Option<String>| {
        n.as_ref()
            .and_then(|n| crate::materials::lookup(n, &case.materials).ok())
            .is_some_and(|m| m.melting.is_some())
    };
    let mut out = Vec::new();
    if melts(&case.fluid.material) || case.vof.melts().is_some() {
        out.push("fluid".to_string());
    }
    for (n, r) in &case.regions {
        if melts(&r.material)
            && !(r.kind == RegionKind::Fluid && !crate::energy::own_fluid(case, n))
        {
            out.push(n.clone());
        }
    }
    out
}

/// Checks a case with a melting material (MEL001, MEL002).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let found = regions(case);
    let given = case.energy.as_ref().and_then(|e| e.melting.as_ref());
    if let Some(s) = given {
        crate::need!(
            s.iterations > 0
                && s.tolerance > 0.0
                && s.tolerance < 1.0
                && (0.0..=1.0).contains(&s.initial_liquid_fraction),
            MELTING,
            "[energy.melting] needs iterations ≥ 1, 0 < tolerance < 1 and 0 ≤ \
             initial_liquid_fraction ≤ 1"
        );
        crate::need!(
            !found.is_empty(),
            MELTING,
            "[energy.melting] without a material that melts: give the material of [fluid] or of a \
             region a [materials.<name>.melting] table"
        );
    }
    if given.is_some_and(|s| s.front == FrontMethod::Sharp) {
        let names = std::iter::once(&case.fluid.material)
            .chain(case.regions.values().map(|r| &r.material))
            .flatten();
        let range = names.into_iter().find(|n| {
            crate::materials::lookup(n, &case.materials)
                .ok()
                .and_then(|m| m.melting.as_ref().map(|m| m.temperature.is_none()))
                .unwrap_or(false)
        });
        crate::need!(
            range.is_none(),
            MELTING,
            "[energy.melting] front = \"sharp\" is for pure substances; `{}` melts between a \
             solidus and a liquidus and has no front: use front = \"enthalpy\"",
            range.map_or("", |n| n.as_str())
        );
    }
    if !case.vof.is_empty() && !found.is_empty() {
        validate_free(case)?;
    }
    // a material that melts in a run without an energy equation is a fluid
    // of one temperature
    let Some(energy) = case.energy.as_ref().filter(|_| !found.is_empty()) else {
        return Ok(());
    };
    for (name, r) in &case.regions {
        let porous = r.kind == RegionKind::Porous
            && (found.contains(name) || found.iter().any(|f| f == "fluid"));
        crate::need!(
            !porous,
            MELTING_UNSUPPORTED,
            "[regions.{name}] a porous region with a melting material is not built yet"
        );
    }
    let mut no: Vec<&str> = Vec::new();
    let mut add = |on: bool, what: &'static str| {
        if on {
            no.push(what);
        }
    };
    add(
        case.time.is_none(),
        "a steady run (add [time]: the liquid fraction follows from the heat stored)",
    );
    add(energy.acceleration.is_some(), "[energy.acceleration]");
    add(energy.cycle.is_some(), "[energy.cycle]");
    add(energy.frozen_flow.is_some(), "[energy.frozen_flow]");
    add(crate::density::wanted(case), "a variable density");
    add(case.species.is_some(), "[species]");
    add(!case.scalars.is_empty(), "[scalars]");
    add(!case.spray.is_empty(), "[spray]");
    add(
        case.vof.phase_change.is_some(),
        "[vof.phase_change] (evaporation and melting in one run)",
    );
    add(!case.two_fluid.is_empty(), "[two_fluid]");
    add(case.radiation.is_some(), "[radiation]");
    add(case.les.is_some(), "[les]");
    add(
        case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar,
        "a turbulence model",
    );
    add(!case.sources.is_empty(), "[[sources]]");
    add(case.mesh_motion.is_some(), "[mesh_motion]");
    add(
        case.time
            .as_ref()
            .is_some_and(|t| t.scheme.is_runge_kutta()),
        "a Runge–Kutta scheme (the drag of the solid is implicit)",
    );
    add(
        !case.mrf.is_empty() || !case.sliding.is_empty(),
        "rotating zones",
    );
    if no.is_empty() {
        return Ok(());
    }
    Err(diag::err(
        Diagnostic::new(
            diag::MELTING_UNSUPPORTED,
            format!(
                "melting and solidification (of {}) does not work yet with: {}",
                found.join(", "),
                no.join("; ")
            ),
        )
        .key("materials"),
    ))
}

/// A substance that melts below a free surface (stage C3).
fn validate_free(case: &crate::case::FlowCase) -> Result<()> {
    let Some((i, s)) = case.vof.melts() else {
        return Err(diag::err(
            Diagnostic::new(
                diag::MELTING,
                "with [vof] the phase that melts gives the melting: move the table to \
                 `melting` of its [[vof.phase]] (the material of [fluid] is not the one of a \
                 phase)",
            )
            .key("vof.phase"),
        ));
    };
    let p = &case.vof.phase[i];
    crate::need!(
        case.vof.phase.iter().all(|p| p.melting.is_none()) || {
            let n = case.vof.phase.iter().filter(|p| p.melting.is_some());
            n.count() == 1
        },
        MELTING_UNSUPPORTED,
        "[[vof.phase]]: only one of the two phases can melt"
    );
    crate::need!(
        case.energy.is_some(),
        MELTING,
        "[[vof.phase]] `{}` melts: that needs the energy equation ([energy])",
        p.name
    );
    if let Some(r) = s.solid.density {
        crate::need!(
            r > 0.0 && r.is_finite() && r > 0.5 * p.density && r < 2.0 * p.density,
            MELTING,
            "[[vof.phase]] `{}`: the density {r} of the solid must lie between half and twice \
             that of the liquid ({})",
            p.name,
            p.density
        );
    }
    crate::need!(
        case.energy
            .as_ref()
            .and_then(|e| e.melting.as_ref())
            .is_none_or(|m| m.front == FrontMethod::Enthalpy),
        MELTING_UNSUPPORTED,
        "[energy.melting] front = \"sharp\" does not work with [vof] yet: use front = \
         \"enthalpy\""
    );
    Ok(())
}
