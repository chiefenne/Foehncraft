//! Low-Mach variable density (stage 7c, D151).
//!
//! The density follows the temperature and the thermodynamic pressure p₀
//! through the fluid's equation of state, ρ = ρ(T, p₀): an ideal gas
//! ρ = p₀ M/(R T), a liquid by its density form of T (independent of p₀).
//! It does not depend on the dynamic pressure, so the pressure-correction
//! equation keeps its form (Rehm & Baum 1978; Paolucci 1982). After every
//! energy solve the cell and face densities are refreshed and uploaded; in
//! a closed volume p₀ follows from the fixed total mass, an exact reduction
//! (D31). In a time step the continuity rows take the mass source
//! V ∂ρ/∂t of the BDF formula and the momentum time term the density of
//! each time level.
//!
//! Switched on by `[energy] density = "variable"` or by
//! `[buoyancy] model = "variable-density"`; without it the density stays
//! one number and every path is bit for bit as before.
//!
//! **Liquid in the cells** (Spray A, SA4 part 2, D316). With `[spray.coupling]
//! liquid_volume = "displaces-gas"` the gas fills the share ε = 1 − α_l of
//! a cell, and every equation takes ε ρ, the gas mass per unit volume of
//! the cell, in place of ρ ([`Variable::set_gas_fraction`]): the
//! continuity ∂(ερ)/∂t + ∇·(ερu) = S_m and with it the storage and the
//! convection of momentum, energy, species and turbulence. The momentum
//! equation keeps the whole ∇p, because the drag law of the parcels holds
//! no force of the pressure gradient; gas and parcels together then feel
//! ∇p once.
//!
//! `[energy] density = "compressible"` (step 33, stage AS1) uses the same
//! cell and face densities, time levels and mass source with the local
//! absolute pressure in place of p₀: ρ = ρ(T, p_op) (p_op + p)/p_op of an
//! ideal gas ([`Variable::set_pressure_factor`]); the terms of the pressure
//! equation are in [`crate::compressible`].

use crate::diag::{self, Diagnostic};
use crate::materials::Curve;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use serde::{Deserialize, Serialize};

/// `[energy] density`: whether the density follows the temperature.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum DensityModel {
    /// One density, that of `[fluid] temperature` (default).
    #[default]
    Constant,
    /// ρ(T, p₀) from the fluid's density form in every cell and face
    /// (stage 7c, D151).
    Variable,
    /// ρ(p, T) with the local pressure: the all-speed compressible form
    /// (step 33, D414 to D420; an ideal gas, opt-in, D418).
    Compressible,
}

impl DensityModel {
    /// True for the default.
    pub fn is_default(&self) -> bool {
        *self == Self::Constant
    }
}

/// `[energy] thermodynamic_pressure`: how p₀ is found.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum ThermodynamicPressure {
    /// p₀ = `[fluid] operating_pressure`, constant (a domain open to an
    /// ambient through a pressure boundary).
    #[default]
    Constant,
    /// p₀(t) from the fixed mass of a closed volume (no inlet, no outlet).
    ClosedVolume,
}

impl ThermodynamicPressure {
    /// True for the default.
    pub fn is_default(&self) -> bool {
        *self == Self::Constant
    }
}

/// `[energy] pressure_work`: the work of the pressure in the energy
/// equation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum PressureWork {
    /// None.
    None,
    /// dp₀/dt per unit volume (W/m³): the heating by compression of a closed
    /// volume. The default with `thermodynamic_pressure = "closed-volume"`,
    /// where leaving it out would heat a gas with c_p instead of c_v.
    Thermodynamic,
    /// The work of the hydrostatic pressure, ρ g·u: gas that rises expands
    /// and cools by g/c_p (9.8 K per km in dry air), gas that sinks warms,
    /// and h_s − g·x is conserved. For flows as tall as the plume of a stack
    /// or a cooling tower (D570); needs `[gravity]` and an open domain.
    Hydrostatic,
}

/// The variable density of a flow: the equation of state, p₀, the cell and
/// face densities and their time levels.
#[derive(Debug, Clone)]
pub struct Variable {
    /// ρ(T) at the operating pressure.
    curve: Curve,
    /// p M/R of an ideal gas at the operating pressure (`None`: a liquid).
    pm_over_r: Option<f64>,
    /// The operating pressure (Pa) the curve was built for.
    p_op: f64,
    /// The pressure π (Pa) of a stiffened gas in `p_op`, `p0` and the
    /// pressure factor; 0 for a gas.
    stiffness: f64,
    /// The thermodynamic pressure p₀ (Pa) of the last refresh.
    pub p0: f64,
    /// p₀ at the old time levels n and n − 1.
    p0_old: [f64; 2],
    /// A closed volume: p₀ from the mass `mass`.
    closed: bool,
    /// The mass of the closed volume (kg).
    pub mass: f64,
    /// Its mass before the step, when fog that deposits changes it
    /// ([`lose_mass`](Self::lose_mass)).
    mass_before: Option<f64>,
    /// The exact sum of the start mass of the own cells (a run on ranks
    /// adds those of all ranks, MPI step W7).
    mass_start: foehncraft_core::exact::ExactSum,
    /// The start mass of all ranks from a restart file (step 33, stage
    /// AS4c): a steady closed domain of the all-speed form keeps the mass
    /// of the run that wrote the file, not that of the restored state.
    start_given: Option<f64>,
    /// The pressure work dp₀/dt enters the energy equation.
    pub pressure_work: bool,
    /// The mass-flow inlets of the low-Mach form: the boundary faces of
    /// each and their mass flux density G (kg/(m² s)), so that every
    /// refresh sets the inlet velocity to G/ρ_b of the inlet's own
    /// temperature and composition (BFB-2c; the all-speed form keeps its
    /// own in [`crate::compressible`]).
    pub(crate) mass_inlets: Vec<(std::ops::Range<usize>, Vec<f64>)>,
    /// The specific heat c_p(T) of the fluid (the speed of sound).
    cp: Curve,
    /// The share ε of every cell the gas fills (`None`: 1; D316), and the
    /// one before the last `start_step` (taking a step back).
    gas_fraction: Option<Vec<f64>>,
    gas_fraction_saved: Option<Vec<f64>>,
    /// The boundary faces the gas enters through: pure gas comes in there,
    /// whatever lies in the cell behind (empty: none).
    inlet: Vec<bool>,
    /// ρ per cell of the last refresh (ε ρ with a gas fraction).
    pub rho: Vec<f64>,
    /// ρ per face of the last refresh.
    pub rho_face: Vec<f64>,
    /// ρ per cell at the old time levels n and n − 1 (in a transient run).
    pub old: Option<[Vec<f64>; 2]>,
    /// The levels before the last `start_step` (taking a step back).
    saved: Option<([Vec<f64>; 2], [f64; 2])>,
    /// A species mixture in a time step (stage AS8c): the mass flux per
    /// face at the step start, whose direction gives the upwind cell of
    /// the face composition in the face density
    /// ([`crate::scalar::Scalars::species_face_molar`]). With the direction
    /// of the current flux the contact face of the hydrogen tube changed
    /// its upwind cell from one outer iteration to the next in the first
    /// step and the iterations cycled (the mass account of the step open
    /// at 10⁻³ after 120 iterations).
    pub(crate) step_flux: Option<Vec<f64>>,
    /// ρ and p₀ of the current level before the mesh moved (a deforming
    /// mesh, stage MS0): level n of the next step.
    moved: Option<(Vec<f64>, f64)>,
    owner: Vec<u32>,
    neighbour: Vec<u32>,
    weight: Vec<f64>,
    volume: Vec<f64>,
    /// The factor M/M_fluid of a species mixture (stage SF1) per cell and
    /// per boundary face: ρ = p₀ M/(R T) with the mixture's molar mass.
    molar: Option<(Vec<f64>, Vec<f64>)>,
    /// The label of the `[fluid]` (the report of several fluids).
    label0: String,
    /// Several fluids (D194, stage MF-B): the equation of state of every
    /// further fluid (`others[i − 1]` of fluid `i`; 0 is the `[fluid]`).
    others: Vec<Eos>,
    /// The fluid of each cell and of each boundary face (empty with one
    /// fluid: every path is then bit for bit that of stage 7c).
    of_cell: Vec<u32>,
    of_bface: Vec<u32>,
    /// The closed parts of a case of several fluids (D194), or of an epoch
    /// mesh whose valves close (engine stage EN2), that hold an ideal gas:
    /// each has its own mass and p₀.
    parts: Vec<ClosedPart>,
    /// The regions that a motion bundle names (`cylinder`), each with the
    /// closed part it is in, plus one (0: an open region).
    named_regions: Vec<(String, u32)>,
    /// The closed part of each cell and boundary face, plus one (0: none);
    /// empty without closed parts.
    part_of_cell: Vec<u32>,
    part_of_bface: Vec<u32>,
    /// The all-speed form (step 33): the density follows the local
    /// pressure through `pressure`.
    compressible: bool,
    /// The factor p_abs/p_op of the all-speed form per cell and per
    /// boundary face (`None` in the low-Mach form: p₀ for all cells).
    pressure: Option<(Vec<f64>, Vec<f64>)>,
    /// The gas of a cubic equation of state (step 33, stage AS4b): in the
    /// all-speed form ρ(p, T) of the local pressure from it (`None` for
    /// any other density; the low-Mach form takes ρ(T) at the operating
    /// pressure from the curve).
    cubic: Option<foehncraft_kernels::cubic::Gas>,
}

/// A closed fluid part of an ideal gas (D194, D151): its thermodynamic
/// pressure follows from its mass, p₀ = m p_op / Σ ρ(T, p_op) V.
#[derive(Debug, Clone)]
struct ClosedPart {
    /// Its regions, for the report.
    regions: String,
    cells: Vec<u32>,
    p_op: f64,
    /// Its mass (kg).
    mass: f64,
    p0: f64,
    /// p₀ at the old time levels n and n − 1, and before the last
    /// `start_step`.
    p0_old: [f64; 2],
    saved: [f64; 2],
    /// p₀ of the current level before the mesh moved (a deforming mesh):
    /// level n of the next step.
    moved: Option<f64>,
}

/// One closed fluid part in the report.
#[derive(Debug, Clone, serde::Serialize)]
pub struct ClosedPartSummary {
    /// The regions of the part.
    pub regions: String,
    /// Its thermodynamic pressure p₀ (Pa) and that of the fill (its
    /// operating pressure).
    pub p0: f64,
    /// See `p0`.
    pub p0_fill: f64,
    /// Its mass (kg), constant.
    pub mass: f64,
}

/// The equation of state of one further fluid of a case of several fluids
/// (stage MF-B): its ρ(T) at its own operating pressure; the thermodynamic
/// pressure of its part is that operating pressure.
#[derive(Debug, Clone)]
struct Eos {
    region: String,
    curve: Curve,
    ideal: bool,
    p_op: f64,
    /// The thermodynamic pressure of the fluid (Pa): its operating
    /// pressure, or the saturation pressure of a phase-change interface.
    p0: f64,
    cp: Curve,
    label: String,
}

impl Eos {
    /// ρ(T) at the fluid's thermodynamic pressure.
    fn at(&self, t: f64) -> f64 {
        let r = self.curve.at(t);
        if self.ideal {
            r * (self.p0 / self.p_op)
        } else {
            r
        }
    }
}

impl Variable {
    /// The density of cell `c` at temperature `t` (the fluid of the cell).
    fn at_cell(&self, c: usize, t: f64) -> f64 {
        self.fill_at_cell(c, t) * self.part_factor(self.part_of_cell.get(c))
    }

    /// [`at_cell`](Self::at_cell) without the p₀ of a closed part: at the
    /// pressure of its fill.
    fn fill_at_cell(&self, c: usize, t: f64) -> f64 {
        match self.of_cell.get(c) {
            Some(&i) if i > 0 => self.others[i as usize - 1].at(t),
            _ => self.at(t),
        }
    }

    /// p₀/p_op of the closed part `i` (plus one; 1 outside).
    fn part_factor(&self, i: Option<&u32>) -> f64 {
        match i {
            Some(&i) if i > 0 => {
                let p = &self.parts[i as usize - 1];
                p.p0 / p.p_op
            }
            _ => 1.0,
        }
    }

    /// The density of boundary face `fb` at temperature `t`.
    fn at_bface(&self, fb: usize, t: f64) -> f64 {
        let r = match self.of_bface.get(fb) {
            Some(&i) if i > 0 => self.others[i as usize - 1].at(t),
            _ => self.at(t),
        };
        r * self.part_factor(self.part_of_bface.get(fb))
    }

    /// The closed parts with their own p₀ (several fluids), for the report.
    pub fn closed_parts(&self) -> Vec<ClosedPartSummary> {
        (self.parts.iter())
            .map(|p| ClosedPartSummary {
                regions: p.regions.clone(),
                p0: p.p0,
                p0_fill: p.p_op,
                mass: p.mass,
            })
            .collect()
    }

    /// The names of the regions of a motion bundle whose valves close, for
    /// the columns `p0_<region>` of the history.
    pub fn region_names(&self) -> impl Iterator<Item = &str> {
        self.named_regions.iter().map(|(n, _)| n.as_str())
    }

    /// p₀ of each of these regions (Pa): that of its closed part, or the
    /// operating pressure while it is open.
    pub fn region_values(&self) -> impl Iterator<Item = f64> + '_ {
        self.named_regions.iter().map(|&(_, i)| match i {
            0 => self.p0,
            i => self.parts[i as usize - 1].p0,
        })
    }

    /// p₀ of the level n + 1 and of the old levels n, n − 1 for the closed
    /// part of cell `c` (`None` in an open one, and without parts).
    pub(crate) fn part_levels(&self, c: usize) -> Option<[f64; 3]> {
        match self.part_of_cell.get(c) {
            Some(&i) if i > 0 => {
                let p = &self.parts[i as usize - 1];
                Some([p.p0, p.p0_old[0], p.p0_old[1]])
            }
            _ => None,
        }
    }

    /// Whether some closed part has a p₀ of its own.
    pub(crate) fn has_parts(&self) -> bool {
        !self.parts.is_empty()
    }

    /// Sets the thermodynamic pressure of the fluid of region `region`
    /// (Pa): the saturation pressure of a phase-change interface
    /// ([`crate::phase`]). It acts from the next refresh.
    pub fn set_region_pressure(&mut self, region: &str, p: f64) {
        for e in &mut self.others {
            if e.region == region {
                e.p0 = p;
            }
        }
    }

    /// The thermodynamic pressure of the fluid of region `region` (Pa).
    pub fn region_pressure(&self, region: &str) -> Option<f64> {
        self.others
            .iter()
            .find(|e| e.region == region)
            .map(|e| e.p0)
    }

    /// True with several fluids (stage MF-B).
    pub fn several(&self) -> bool {
        !self.others.is_empty()
    }

    /// The speed of sound of cell `c` at temperature `t` (`None` in a
    /// liquid).
    pub fn speed_of_sound_cell(&self, c: usize, t: f64) -> Option<f64> {
        match self.of_cell.get(c) {
            Some(&i) if i > 0 => {
                let e = &self.others[i as usize - 1];
                if !e.ideal {
                    return None;
                }
                let r_spec = e.p_op / (e.curve.at(t) * t);
                let cp = e.cp.at(t);
                let gamma = cp / (cp - r_spec);
                (gamma.is_finite() && gamma > 1.0).then(|| (gamma * r_spec * t).sqrt())
            }
            _ => self.speed_of_sound(t),
        }
    }

    /// The fluids of a case of several fluids with their density ranges
    /// (label, smallest and largest cell density), for the report.
    pub fn fluid_ranges(&self) -> Vec<(String, f64, f64)> {
        if self.others.is_empty() {
            return Vec::new();
        }
        let mut out: Vec<(String, f64, f64)> = std::iter::once(self.label0.clone())
            .chain(self.others.iter().map(|e| e.label.clone()))
            .map(|l| (l, f64::INFINITY, f64::NEG_INFINITY))
            .collect();
        for (c, &r) in self.rho.iter().enumerate().take(self.volume.len()) {
            let i = self.of_cell.get(c).copied().unwrap_or(0) as usize;
            out[i].1 = out[i].1.min(r);
            out[i].2 = out[i].2.max(r);
        }
        out.retain(|x| x.1.is_finite());
        out
    }

    /// The density at temperature `t` and the current p₀.
    pub fn at(&self, t: f64) -> f64 {
        let r = self.curve.at(t);
        match self.pm_over_r {
            Some(_) => r * (self.p0 / self.p_op),
            None => r,
        }
    }

    /// True for an ideal gas (ρ ∝ p₀/T).
    pub fn is_ideal_gas(&self) -> bool {
        self.pm_over_r.is_some()
    }

    /// True in a closed volume (p₀ from the mass).
    pub fn is_closed(&self) -> bool {
        self.closed
    }

    /// The speed of sound √(γ R T / M) of an ideal gas at temperature `t`
    /// (m/s), γ = c_p/(c_p − R/M); `None` for a liquid.
    pub fn speed_of_sound(&self, t: f64) -> Option<f64> {
        let pmr = self.pm_over_r?;
        let r_spec = self.p_op / pmr; // R/M (J/(kg K))
        let cp = self.cp.at(t);
        let gamma = cp / (cp - r_spec);
        (gamma.is_finite() && gamma > 1.0).then(|| (gamma * r_spec * t).sqrt())
    }

    /// The ratio γ = c_p/c_v = c_p/(c_p − R/M) of the specific heats of an
    /// ideal gas at temperature `t` (1 for a liquid): the isothermal
    /// compressibility of a fluid is γ times its isentropic one.
    pub(crate) fn gamma(&self, t: f64) -> f64 {
        let Some(pmr) = self.pm_over_r else {
            return 1.0;
        };
        let cp = self.cp.at(t);
        let gamma = cp / (cp - self.p_op / pmr);
        if gamma.is_finite() && gamma > 1.0 {
            gamma
        } else {
            1.0
        }
    }

    /// c_p(T) of the `[fluid]`.
    pub(crate) fn specific_heat(&self) -> &Curve {
        &self.cp
    }

    /// The specific gas constant R/M (J/(kg K)) of an ideal gas (`None`
    /// for a liquid).
    pub(crate) fn gas_constant(&self) -> Option<f64> {
        self.pm_over_r.map(|pmr| self.p_op / pmr)
    }

    /// The gas of a cubic equation of state (step 33, stage AS4b; `None`
    /// for any other density).
    pub(crate) fn cubic(&self) -> Option<foehncraft_kernels::cubic::Gas> {
        self.cubic
    }

    /// The state of the real gas at the absolute pressure `p` (Pa) and the
    /// temperature `t` (K): density, its derivatives and the departure
    /// functions (`None` without a cubic equation of state, or where it has
    /// no state there).
    pub(crate) fn real_state(&self, p: f64, t: f64) -> Option<foehncraft_kernels::cubic::State> {
        self.cubic?.gas_state(p, t)
    }

    /// Sets the factor M/M_fluid of a species mixture per cell and per
    /// boundary face (stage SF1), for the next refresh.
    pub fn set_molar(&mut self, f: Option<(Vec<f64>, Vec<f64>)>) {
        self.molar = f;
    }

    /// True for the all-speed form (`[energy] density = "compressible"`).
    pub fn is_compressible(&self) -> bool {
        self.compressible
    }

    /// The pressure π (Pa) of a stiffened gas (a liquid with a speed of
    /// sound, stage AS10b), 0 for a gas: every absolute pressure of the
    /// all-speed form is p + π ([`Self::operating_pressure`]).
    pub fn stiffness(&self) -> f64 {
        self.stiffness
    }

    /// The operating pressure p_op (Pa) of the density curve, with the π of
    /// a stiffened gas.
    pub fn operating_pressure(&self) -> f64 {
        self.p_op
    }

    /// Sets the factor p_abs/p_op of the all-speed form per cell and per
    /// boundary face (step 33, stage AS1), for the next refresh.
    pub fn set_pressure_factor(&mut self, f: Option<(Vec<f64>, Vec<f64>)>) {
        self.pressure = f;
    }

    /// Takes the mass of the current state as the start mass: the
    /// all-speed form after the start pressure is set (the setup knows the
    /// operating pressure only).
    ///
    /// On several ranks (`comm`) the stored mass is that of all ranks, as a
    /// restart file holds it (step 33, stage AS4d). Collective on ranks.
    pub(crate) fn start_mass_from_state(
        &mut self,
        comm: Option<&foehncraft_mesh::decompose::SharedComm>,
    ) {
        self.mass_start = self.mass_sum();
        self.mass = match comm {
            Some(c) => c.sum_exact(&self.mass_start),
            None => self.mass_start.value(),
        };
        self.start_given = None;
    }

    /// Takes `mass` (kg, of all ranks) as the mass of the start state: a
    /// restart of the all-speed form (stage AS4c).
    pub(crate) fn set_start_mass(&mut self, mass: f64) {
        self.start_given = Some(mass);
    }

    /// The cell volumes of the own cells (m³).
    pub(crate) fn volumes(&self) -> &[f64] {
        &self.volume
    }

    /// The pressure factor of cell `c` (1 in the low-Mach form).
    fn pc(&self, c: usize) -> f64 {
        self.pressure
            .as_ref()
            .map_or(1.0, |(p, _)| p.get(c).copied().unwrap_or(1.0))
    }

    /// The pressure factor of boundary face `fb` (1 in the low-Mach form).
    fn pb(&self, fb: usize) -> f64 {
        self.pressure
            .as_ref()
            .map_or(1.0, |(_, p)| p.get(fb).copied().unwrap_or(1.0))
    }

    /// Sets the share ε of every cell that the gas fills (`None`: all of
    /// it), for the next refresh (D316).
    pub fn set_gas_fraction(&mut self, e: Option<Vec<f64>>) {
        self.gas_fraction = e;
    }

    /// The share of every cell that the gas fills (`None`: all of it).
    pub fn gas_fraction(&self) -> Option<&[f64]> {
        self.gas_fraction.as_deref()
    }

    /// The share ε of cell `c`.
    fn ec(&self, c: usize) -> f64 {
        self.gas_fraction
            .as_ref()
            .map_or(1.0, |e| e.get(c).copied().unwrap_or(1.0))
    }

    /// The density of the gas itself in cell `c` (kg/m³), without the share
    /// of the cell the liquid takes.
    pub fn gas_density(&self, c: usize) -> f64 {
        self.rho[c] / self.ec(c)
    }

    /// The molar factor of cell `c` (1 without species), times the share of
    /// the cell the gas fills (D316).
    fn fc(&self, c: usize) -> f64 {
        self.ec(c)
            * self
                .molar
                .as_ref()
                .map_or(1.0, |(m, _)| m.get(c).copied().unwrap_or(1.0))
    }

    /// The molar factor of boundary face `fb` (1 without species), times the
    /// gas share of the cell at the face (1 at an inlet: its velocity is
    /// that of the gas before the bed, the superficial one).
    fn fb(&self, fb: usize) -> f64 {
        let e = match &self.gas_fraction {
            Some(_) if self.inlet.get(fb) == Some(&true) => 1.0,
            Some(_) => self.ec(self.owner[self.neighbour.len() + fb] as usize),
            None => 1.0,
        };
        e * self
            .molar
            .as_ref()
            .map_or(1.0, |(_, m)| m.get(fb).copied().unwrap_or(1.0))
    }

    /// Recomputes p₀ (closed volume), the cell and the face densities from
    /// the cell temperatures `t` and the boundary-face temperatures `tb`.
    pub fn refresh(&mut self, t: &[f64], tb: &[f64]) {
        if self.closed && self.pm_over_r.is_some() {
            // M = Σ ρ V = (p₀/p_op) Σ ρ_op(T) V, exact
            let s: f64 = t
                .iter()
                .zip(&self.volume)
                .enumerate()
                .map(|(c, (&tc, v))| self.curve.at(tc) * self.fc(c) * v)
                .exact_sum();
            self.p0 = self.mass * self.p_op / s;
        }
        for i in 0..self.parts.len() {
            // the same for a closed part of several fluids
            let s = self.fill_mass(&self.parts[i].cells, t);
            let p = &mut self.parts[i];
            p.p0 = p.mass * p.p_op / s;
        }
        self.rho = match (self.pressure.is_some(), self.cubic) {
            // the all-speed form with a real gas (stage AS4b): ρ(p, T) of
            // the cubic equation at the local pressure (NaN where it has no
            // state: the pressure factor has stopped the run before, CMP009)
            (true, Some(gas)) => t
                .iter()
                .enumerate()
                .map(|(c, &tc)| {
                    gas.gas_state(self.p_op * self.pc(c), tc)
                        .map_or(f64::NAN, |s| s.rho)
                        * self.fc(c)
                })
                .collect(),
            // the all-speed form: the local pressure (step 33)
            (true, None) => t
                .iter()
                .enumerate()
                .map(|(c, &tc)| self.at_cell(c, tc) * self.fc(c) * self.pc(c))
                .collect(),
            (false, _) => t
                .iter()
                .enumerate()
                .map(|(c, &tc)| self.at_cell(c, tc) * self.fc(c))
                .collect(),
        };
        let ni = self.neighbour.len();
        let nf = self.owner.len();
        self.rho_face = (0..nf)
            .map(|f| {
                if f < ni {
                    let w = self.weight[f];
                    w * self.rho[self.owner[f] as usize]
                        + (1.0 - w) * self.rho[self.neighbour[f] as usize]
                } else if let (true, Some(gas)) = (self.pressure.is_some(), self.cubic) {
                    let fb = f - ni;
                    gas.gas_state(self.p_op * self.pb(fb), tb[fb])
                        .map_or(f64::NAN, |s| s.rho)
                        * self.fb(fb)
                } else if self.pressure.is_some() {
                    self.at_bface(f - ni, tb[f - ni]) * self.fb(f - ni) * self.pb(f - ni)
                } else {
                    self.at_bface(f - ni, tb[f - ni]) * self.fb(f - ni)
                }
            })
            .collect();
    }

    /// Σ ρ V of `cells` at the pressure of the fill (kg).
    fn fill_mass(&self, cells: &[u32], t: &[f64]) -> f64 {
        (cells.iter())
            .map(|&c| c as usize)
            .map(|c| self.fill_at_cell(c, t[c]) * self.fc(c) * self.volume[c])
            .exact_sum()
    }

    /// A new time step: the current density and p₀ become level n, level n
    /// becomes n − 1 (the first step starts both from the start state).
    pub fn start_step(&mut self) {
        self.gas_fraction_saved = self.gas_fraction.clone();
        self.mass_before = None;
        let prev = self.old.take();
        self.saved = prev.clone().map(|o| (o, self.p0_old));
        let (rho_n, p_n) = self
            .moved
            .take()
            .unwrap_or_else(|| (self.rho.clone(), self.p0));
        let n1 = match prev {
            Some([n, _]) => n,
            None => rho_n.clone(),
        };
        let p1 = if self.saved.is_some() {
            self.p0_old[0]
        } else {
            p_n
        };
        for p in &mut self.parts {
            p.saved = p.p0_old;
            let first = self.saved.is_none();
            let now = p.moved.take().unwrap_or(p.p0);
            p.p0_old = [now, if first { now } else { p.saved[0] }];
        }
        self.old = Some([rho_n, n1]);
        self.p0_old = [p_n, p1];
    }

    /// A closed volume that loses `loss` kg/s in the step just started
    /// (fog that deposits on its walls, fog track C8): its mass at the end
    /// of the step after the backward difference of the coefficients `a`
    /// and Δt, a₀ M = a₁ Mⁿ + a₂ Mⁿ⁻¹ − loss Δt, so that Σ V ∂ρ/∂t is the
    /// loss to round-off and the continuity has a solution.
    pub(crate) fn lose_mass(&mut self, loss: f64, a: [f64; 3], dt: f64) {
        let Some([n, n1]) = self.old.as_ref().filter(|_| self.closed) else {
            return;
        };
        let sum = |r: &[f64]| r.iter().zip(&self.volume).map(|(r, v)| r * v).exact_sum();
        let mut m = a[1] * sum(n) - loss * dt;
        if a[2] != 0.0 {
            m += a[2] * sum(n1);
        }
        self.mass_before = Some(self.mass);
        self.mass = m / a[0];
    }

    /// Takes the last `start_step` back (a rejected step).
    pub fn step_back(&mut self) {
        if let Some(m) = self.mass_before.take() {
            self.mass = m;
        }
        self.step_flux = None;
        self.gas_fraction = self.gas_fraction_saved.clone();
        if let Some(o) = self.old.as_ref() {
            self.rho = o[0].clone();
            self.p0 = self.p0_old[0];
            for p in &mut self.parts {
                p.p0 = p.p0_old[0];
                p.p0_old = p.saved;
            }
        }
        match self.saved.take() {
            Some((o, p)) => {
                self.old = Some(o);
                self.p0_old = p;
            }
            None => self.old = None,
        }
    }

    /// The mass source V ∂ρ/∂t per cell with the backward-difference
    /// coefficients `a` (a₀, −a₁, −a₂ as the momentum time terms) and Δt.
    pub fn mass_source(&self, a: [f64; 3], dt: f64) -> Option<Vec<f64>> {
        let [n, n1] = self.old.as_ref()?;
        // the own cells (on ranks `rho` has the halo too)
        Some(
            (0..self.volume.len())
                .map(|c| {
                    let mut d = a[0] * self.rho[c] - a[1] * n[c];
                    if a[2] != 0.0 {
                        d -= a[2] * n1[c];
                    }
                    d * self.volume[c] / dt
                })
                .collect(),
        )
    }

    /// dp₀/dt (Pa/s) with the coefficients `a` and Δt (0 outside a time
    /// step or with a constant p₀).
    pub fn dp0_dt(&self, a: [f64; 3], dt: f64) -> f64 {
        if !self.closed || self.old.is_none() {
            return 0.0;
        }
        let mut d = a[0] * self.p0 - a[1] * self.p0_old[0];
        if a[2] != 0.0 {
            d -= a[2] * self.p0_old[1];
        }
        d / dt
    }

    /// dp₀/dt (Pa/s) per cell with closed parts of several fluids (`None`
    /// without them or outside a time step).
    pub fn dp0_dt_cells(&self, a: [f64; 3], dt: f64) -> Option<Vec<f64>> {
        if self.parts.is_empty() || self.old.is_none() {
            return None;
        }
        let rate: Vec<f64> = (self.parts.iter())
            .map(|p| (a[0] * p.p0 - a[1] * p.p0_old[0] - a[2] * p.p0_old[1]) / dt)
            .collect();
        Some(
            (self.part_of_cell.iter())
                .map(|&i| if i > 0 { rate[i as usize - 1] } else { 0.0 })
                .collect(),
        )
    }

    /// p₀ of the old time levels n and n − 1 (Pa).
    pub fn p0_old(&self) -> [f64; 2] {
        self.p0_old
    }

    /// Takes the cell volumes and face weights of a moved mesh (a
    /// deforming mesh, stage MS0: same cells and faces) and recomputes the
    /// densities from the temperatures `t` and `tb`; the mass of a closed
    /// volume stays, so p₀ follows the new volume.
    pub fn set_geometry(&mut self, d: &foehncraft_fv::disc::Discretisation, t: &[f64], tb: &[f64]) {
        // level n of the next step is the density before the move
        self.moved = Some((self.rho.clone(), self.p0));
        for p in &mut self.parts {
            p.moved = Some(p.p0);
        }
        self.weight = d.weight.clone();
        self.volume = d.cell_volume[..d.n_cells].to_vec();
        self.refresh(t, tb);
    }

    /// What a restart file keeps of the density (engine stage EN1): the
    /// mass of the closed volume, p₀ and the densities of the levels.
    pub fn restart_part(&self) -> crate::restart::DensityRestart {
        crate::restart::DensityRestart {
            p0: self.p0,
            p0_old: self.p0_old,
            mass: self.mass,
            rho: self.rho.clone(),
            old: self.old.as_ref().map(|o| o.to_vec()).unwrap_or_default(),
            parts: (self.parts.iter())
                .map(|p| [p.mass, p.p0, p.p0_old[0], p.p0_old[1]])
                .collect(),
            gas_fraction: self.gas_fraction.clone().unwrap_or_default(),
        }
    }

    /// Takes the mass of the closed volume, p₀ and the densities of the
    /// levels from `r` (a restart file, or the hand-over between two
    /// epoch meshes), given for the own cells at least; a halo cell keeps
    /// the density of the last refresh in every level. The next
    /// [`refresh`](Self::refresh) finds p₀ from this mass.
    pub fn restore(&mut self, r: &crate::restart::DensityRestart) -> Result<()> {
        let n = self.volume.len();
        anyhow::ensure!(
            r.rho.len() >= n && r.old.iter().all(|o| o.len() >= n) && self.rho.len() >= n,
            "the density levels of the restart belong to another mesh ({} cells, the mesh has \
             {n})",
            r.rho.len()
        );
        anyhow::ensure!(
            r.mass.is_finite() && r.p0.is_finite() && r.p0 > 0.0,
            "the restart holds no valid thermodynamic pressure or mass"
        );
        let fit = |v: &[f64]| {
            let mut out = self.rho.clone();
            out[..n].copy_from_slice(&v[..n]);
            out
        };
        let old = match r.old.as_slice() {
            [] => None,
            [a] => Some([fit(a), fit(a)]),
            [a, b, ..] => Some([fit(a), fit(b)]),
        };
        self.rho = fit(&r.rho);
        self.gas_fraction = (r.gas_fraction.len() >= n).then(|| {
            let mut e = vec![1.0; self.rho.len()];
            e[..n].copy_from_slice(&r.gas_fraction[..n]);
            e
        });
        self.gas_fraction_saved = None;
        self.old = old;
        // (the all-speed form keeps the mass of its start state there)
        if self.closed || self.compressible {
            self.mass = r.mass;
        }
        self.p0 = r.p0;
        self.p0_old = r.p0_old;
        anyhow::ensure!(
            r.parts.len() == self.parts.len(),
            "the restart holds {} closed fluid parts with their own pressure, the case has {}",
            r.parts.len(),
            self.parts.len()
        );
        for (p, r) in self.parts.iter_mut().zip(&r.parts) {
            p.mass = r[0];
            p.p0 = r[1];
            p.p0_old = [r[2], r[3]];
            p.moved = None;
        }
        self.saved = None;
        self.moved = None;
        // the mass this solver starts with is that of the restored state
        self.mass_start = self.mass_sum();
        self.start_given = None;
        Ok(())
    }

    /// The mass in the domain when the solver started (kg; on ranks of
    /// all ranks).
    pub(crate) fn start_mass(&self, on: Option<&crate::ranks::OnRanks>) -> f64 {
        if let Some(m) = self.start_given {
            return m;
        }
        match on {
            Some(o) => o.comm.sum_exact(&self.mass_start),
            None => self.mass_start.value(),
        }
    }

    /// [`start_mass`](Self::start_mass) over the ranks of `comm` (`None`:
    /// one rank). Collective on ranks.
    pub(crate) fn start_mass_over(
        &self,
        comm: Option<&foehncraft_mesh::decompose::SharedComm>,
    ) -> f64 {
        match (self.start_given, comm) {
            (Some(m), _) => m,
            (None, Some(c)) => c.sum_exact(&self.mass_start),
            (None, None) => self.mass_start.value(),
        }
    }

    /// The mass in the domain, Σ ρ V (kg).
    pub fn total_mass(&self) -> f64 {
        self.mass_sum().value()
    }

    /// p₀, the mass in the domain and the smallest and the largest cell
    /// density, for the history: on ranks (`on`) over the own cells of all
    /// ranks, the values of one rank (MPI step W7). Collective on ranks.
    pub(crate) fn history_values(&self, on: Option<&crate::ranks::OnRanks>) -> [f64; 4] {
        let n = self.volume.len();
        let (lo, hi) = self.rho[..n]
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &r| {
                (a.min(r), b.max(r))
            });
        match on {
            Some(o) => [
                self.p0,
                o.comm.sum_exact(&self.mass_sum()),
                o.comm.min(lo),
                o.comm.max(hi),
            ],
            None => [self.p0, self.total_mass(), lo, hi],
        }
    }

    /// The exact sum Σ ρ V of the own cells.
    pub(crate) fn mass_sum(&self) -> foehncraft_core::exact::ExactSum {
        let mut s = foehncraft_core::exact::ExactSum::new();
        for (r, v) in self.rho.iter().zip(&self.volume) {
            s.add(r * v);
        }
        s
    }
}

/// True when the case asks for the variable density.
pub fn wanted(case: &crate::case::FlowCase) -> bool {
    case.energy
        .as_ref()
        .is_some_and(|e| e.density != DensityModel::Constant)
        || case.buoyancy.model == crate::buoyancy::Model::VariableDensity
}

/// The density curve ρ(T) of the fluid at the operating pressure and its
/// owner label.
pub fn fluid_curve(case: &crate::case::FlowCase) -> Result<(Curve, String)> {
    use crate::materials::{MaterialSection, Property, curve, lookup};
    let env = case.env()?;
    let cond = case.fluid.conditions();
    let (m, owner) = match &case.fluid.material {
        Some(n) => (lookup(n, &case.materials)?, format!("materials.{n}")),
        None => (MaterialSection::default(), "fluid".to_string()),
    };
    let (p, owner) = match (&case.fluid.density, &m.density) {
        (Some(s), _) => (Property::from(s.clone()), "fluid".to_string()),
        (None, Some(p)) => (p.clone(), owner),
        (None, None) => (Property::Number(f64::NAN), owner),
    };
    Ok((curve(&p, "density", &owner, &m, &env, cond)?, owner))
}

/// The density curves of the further fluids of a case of several fluids
/// (D194, stage MF-B), in the order of [`crate::fluids::zone_fluids`]: each
/// fluid region with a material or a temperature of its own, its ρ(T) at
/// its own operating pressure, and its owner label.
pub fn region_curves(case: &crate::case::FlowCase) -> Result<Vec<(String, Curve, f64, String)>> {
    use crate::materials::{MaterialSection, Property, RegionKind, curve, lookup};
    let env = case.env()?;
    let mut out = Vec::new();
    for (name, r) in &case.regions {
        if r.kind != RegionKind::Fluid || !crate::fluids::a_fluid_of_its_own(case, name) {
            continue;
        }
        let mut cond = case.fluid.conditions();
        if let Some(t) = r.temperature {
            cond.temperature = t;
        }
        if let Some(p) = r.operating_pressure {
            cond.pressure = p;
        }
        let own = crate::energy::own_fluid(case, name);
        let material = if own {
            r.material.clone()
        } else {
            case.fluid.material.clone()
        };
        let (m, owner) = match &material {
            Some(n) => (lookup(n, &case.materials)?, format!("materials.{n}")),
            None => (MaterialSection::default(), "fluid".to_string()),
        };
        let given = if own {
            None
        } else {
            case.fluid.density.clone()
        };
        let (p, owner) = match (&given, &m.density) {
            (Some(s), _) => (Property::from(s.clone()), "fluid".to_string()),
            (None, Some(p)) => (p.clone(), owner),
            (None, None) => (Property::Number(f64::NAN), owner),
        };
        let c = curve(&p, "density", &owner, &m, &env, cond)?;
        out.push((name.clone(), c, cond.pressure, owner));
    }
    Ok(out)
}

/// The refusal of a compressible liquid outside the all-speed form (stage
/// AS10b).
fn liquid_without_sound(owner: &str) -> anyhow::Error {
    diag::err(
        Diagnostic::new(
            diag::VD_SETTINGS,
            format!(
                "the density of {owner} is a `compressible-liquid`: it belongs to the all-speed \
                 form ([energy] density = \"compressible\"); for a liquid at low speed give the \
                 density as a number, a table or a polynomial of T"
            ),
        )
        .key("fluid.density"),
    )
}

/// The checks of the variable density (ENE009, BUO005, ENE006).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    // the keys of the all-speed form (step 33): ranges, and none of them
    // without it
    crate::compressible::validate_keys(case)?;
    let closed_asked = case
        .energy
        .as_ref()
        .is_some_and(|e| e.thermodynamic_pressure == ThermodynamicPressure::ClosedVolume);
    if !wanted(case) {
        if closed_asked {
            return Err(diag::err(
                Diagnostic::new(
                    diag::VD_SETTINGS,
                    "[energy] thermodynamic_pressure = \"closed-volume\" needs the variable \
                     density: add [energy] density = \"variable\"",
                )
                .key("energy.thermodynamic_pressure"),
            ));
        }
        // (a liquid with a speed of sound at a constant density would run
        // without its sound and without a word)
        if let Some(n) = &case.fluid.material {
            use crate::materials::{Form, Property, lookup};
            let m = lookup(n, &case.materials)?;
            if matches!(
                m.density,
                Some(Property::Form(Form::CompressibleLiquid { .. }))
            ) {
                return Err(liquid_without_sound(&format!("materials.{n}")));
            }
        }
        return Ok(());
    }
    // the all-speed form (step 33): its own checks first (CMP001, CMP002)
    let compressible = crate::compressible::wanted(case);
    if compressible {
        crate::compressible::validate(case)?;
    }
    let Some(e) = case.energy.as_ref() else {
        return Err(diag::err(
            Diagnostic::new(
                diag::BUO_NO_EXPANSION,
                "the variable density follows the temperature: add the table [energy] (the \
                 energy equation)",
            )
            .key("buoyancy.model"),
        ));
    };
    if case.buoyancy.model == crate::buoyancy::Model::Boussinesq {
        return Err(diag::err(
            Diagnostic::new(
                diag::VD_SETTINGS,
                "[energy] density = \"variable\" with [buoyancy] model = \"boussinesq\": the \
                 Boussinesq model keeps the density constant; use model = \
                 \"variable-density\" for the buoyancy of a variable density",
            )
            .key("buoyancy.model"),
        ));
    }
    if case.buoyancy.model == crate::buoyancy::Model::VariableDensity && case.gravity.is_none() {
        return Err(diag::err(
            Diagnostic::new(
                diag::BUO_NO_GRAVITY,
                "[buoyancy] model = \"variable-density\" without [gravity]: add the table \
                 [gravity] with `vector` (m/s²), or use [energy] density = \"variable\" for a \
                 variable density without gravity",
            )
            .key("buoyancy.model"),
        ));
    }
    let (c, owner) = fluid_curve(case)?;
    // several fluids (stage MF-B): one density that follows T is enough,
    // the others may be one number (a liquid beside a gas)
    let others_vary =
        crate::fluids::several(case) && region_curves(case)?.iter().any(|r| !r.1.is_constant());
    if c.is_constant() && !others_vary {
        return Err(diag::err(
            Diagnostic::new(
                diag::VD_SETTINGS,
                format!(
                    "the variable density needs a density that depends on the temperature, but \
                     the density of {owner} is one number; give the fluid a density form of T \
                     (for a gas `{{ form = \"ideal-gas\" }}`), or a material that has one"
                ),
            )
            .key("fluid.density"),
        ));
    }
    if c.stiffness() > 0.0 && !compressible {
        return Err(liquid_without_sound(&owner));
    }
    let closed = e.thermodynamic_pressure == ThermodynamicPressure::ClosedVolume;
    let open = case.boundary.values().any(|b| b.is_open());
    // several fluids: closed or open is a matter of each fluid part of the
    // mesh ([`closed_parts`])
    // (and of each region of an epoch mesh whose valves close, engine stage
    // EN2)
    let seals = crate::seals::bundle(case)?.is_some();
    let per_part = (crate::fluids::several(case) && !crate::phase::any(case)) || seals;
    if closed && open && !per_part {
        return Err(diag::err(
            Diagnostic::new(
                diag::VD_SETTINGS,
                "[energy] thermodynamic_pressure = \"closed-volume\" in a domain with an inlet or \
                 an outlet: p₀ of an open domain is the operating pressure; remove the key, or \
                 close the domain",
            )
            .key("energy.thermodynamic_pressure"),
        ));
    }
    // (in the all-speed form the pressure of a closed domain follows its
    // mass by itself)
    if !closed && !open && !per_part && !crate::phase::any(case) && !compressible {
        return Err(diag::err(
            Diagnostic::new(
                diag::BUO_CLOSED,
                "a variable density in a closed domain (no inlet, no outlet) with a constant \
                 thermodynamic pressure: heating would change the mass in the domain; set \
                 [energy] thermodynamic_pressure = \"closed-volume\"",
            )
            .key("energy.thermodynamic_pressure"),
        ));
    }
    if closed && (!per_part || seals) && c.ideal_gas().is_none() {
        return Err(diag::err(
            Diagnostic::new(
                diag::VD_SETTINGS,
                format!(
                    "a closed volume of a liquid ({owner}): its density does not depend on p₀, \
                     so a heated liquid in a rigid closed volume has no low-Mach solution; open \
                     the domain to an ambient (a pressure boundary)"
                ),
            )
            .key("energy.thermodynamic_pressure"),
        ));
    }
    // the mixture fraction and the progress variable of a flamelet table
    // (stage H2c) and the scalars of its slow species (stage H4) store ρφ
    // as the species do
    let table_scalars = case.chemistry.as_ref().is_some_and(|ch| {
        let (z, c) = ch.table_scalars();
        ch.interaction == crate::chemistry::edc::Interaction::Table
            && case.scalars.keys().all(|k| {
                *k == z
                    || *k == c
                    || ch.transported.values().any(|s| s == k)
                    || ch.enthalpy_deficit.as_deref() == Some(k.as_str())
            })
    });
    // other passive scalars (mean age, exposure; step 35, BFB-1a) run with
    // the low-Mach form of one fluid region; not yet with solid regions
    // (the energy view of CHT) or the all-speed form
    let unsupported =
        if !case.scalars.is_empty() && !table_scalars && (compressible || !case.regions.is_empty())
        {
            Some("passive scalars with solid regions or the all-speed form")
        } else if case.run.restart.is_some() && case.time.is_none() && !compressible {
            // (a transient restart file holds p₀, the mass and the density
            // of the time levels, engine stage EN1; the all-speed form
            // continues a steady run as well, step 33 stage AS4c)
            Some("a restart of a steady run")
        } else if compressible && case.boundary.values().any(|b| b.is_periodic()) {
            Some("a periodic mesh")
        } else if case.boundary.values().any(|b| {
            matches!(
                b,
                crate::bc::BoundaryCondition::Periodic {
                    mass_flow,
                    pressure_gradient,
                    ..
                } if mass_flow.is_some() || pressure_gradient.is_some()
            )
        }) {
            // (a periodic pair without a driving, such as the sides of a
            // channel, runs: the host loops count a periodic face once)
            Some("a periodic pair with a driving (`mass_flow` or `pressure_gradient`)")
        } else if case
            .boundary_energy
            .values()
            .any(|t| t.periodic == Some(crate::scalar::PeriodicMode::HeatFlux))
        {
            Some("a periodic pair in the heat-flux mode (`periodic = \"heat-flux\"`)")
        } else if case.boundary.values().any(|b| b.is_convective_outlet()) {
            Some("a convective outlet")
        } else if case.boundary.values().any(|b| b.has_wall_mass_flux()) {
            Some("a wall with a mass flux")
        } else if !case.mrf.is_empty() || !case.sliding.is_empty() {
            Some("a rotating zone")
        } else {
            None
        };
    if let Some(what) = unsupported {
        return Err(diag::err(
            Diagnostic::new(
                diag::ENE_UNSUPPORTED,
                format!(
                    "the variable density (stage 7c) does not yet work with {what}; use a \
                     constant density, or leave {what} out"
                ),
            )
            .key("energy.density"),
        ));
    }
    Ok(())
}

/// The closed fluid parts of a case of several fluids: those that hold an
/// ideal gas get a p₀ of their own from their mass (D194, D151). Refused: a
/// closed part of a gas without `thermodynamic_pressure = "closed-volume"`
/// (BUO005: heating would change its mass), and one of a liquid whose
/// density follows T (ENE009: in a rigid volume it has no low-Mach
/// solution).
fn closed_parts(
    case: &crate::case::FlowCase,
    mesh: &foehncraft_mesh::Mesh,
    v: &Variable,
) -> Result<Vec<ClosedPart>> {
    if v.others.is_empty() || crate::phase::any(case) {
        return Ok(match crate::seals::bundle(case)? {
            // (the all-speed form solves the pressure of every cell)
            _ if v.compressible => Vec::new(),
            Some(b) => closed_regions(&crate::seals::regions(Some(case), &b, mesh)?, v),
            None => Vec::new(),
        });
    }
    let info = crate::fluids::check(case, mesh)?;
    let asked = (case.energy.as_ref())
        .is_some_and(|e| e.thermodynamic_pressure == ThermodynamicPressure::ClosedVolume);
    let of = crate::fluids::parts(mesh);
    let mut out = Vec::new();
    for (k, i) in info.iter().enumerate().filter(|(_, i)| i.closed) {
        let cells: Vec<u32> = (0..mesh.n_cells as u32)
            .filter(|&c| of.part[c as usize] as usize == k)
            .collect();
        let fluid = v.of_cell[cells[0] as usize] as usize;
        let (curve, p_op) = match fluid {
            0 => (&v.curve, v.p_op),
            n => (&v.others[n - 1].curve, v.others[n - 1].p_op),
        };
        let regions = i.regions.join(", ");
        if curve.is_constant() {
            continue;
        }
        if curve.ideal_gas().is_none() {
            return Err(diag::err(
                Diagnostic::new(
                    diag::VD_SETTINGS,
                    format!(
                        "the closed fluid part {} ({regions}) holds a liquid whose density \
                         follows the temperature: in a rigid closed volume it has no low-Mach \
                         solution; give it one density, or open the part to an ambient",
                        k + 1
                    ),
                )
                .key("energy.density"),
            ));
        }
        if !asked {
            return Err(diag::err(
                Diagnostic::new(
                    diag::BUO_CLOSED,
                    format!(
                        "the fluid part {} ({regions}) is closed and holds a gas of variable \
                         density: at a constant thermodynamic pressure heating would change its \
                         mass; set [energy] thermodynamic_pressure = \"closed-volume\" (every \
                         closed part then takes p₀ from its own mass, the open ones keep their \
                         operating pressure)",
                        k + 1
                    ),
                )
                .key("energy.thermodynamic_pressure"),
            ));
        }
        out.push(ClosedPart {
            regions,
            cells,
            p_op,
            mass: 0.0,
            p0: p_op,
            p0_old: [p_op; 2],
            saved: [p_op; 2],
            moved: None,
        });
    }
    if asked && out.is_empty() {
        return Err(diag::err(
            Diagnostic::new(
                diag::VD_SETTINGS,
                "[energy] thermodynamic_pressure = \"closed-volume\", but no closed fluid part \
                 holds an ideal gas: p₀ of an open part is its operating pressure; remove the \
                 key, or close the part",
            )
            .key("energy.thermodynamic_pressure"),
        ));
    }
    Ok(out)
}

/// The closed regions of an epoch mesh whose valves close (engine stage
/// EN2): each gets a p₀ of its own from its mass.
fn closed_regions(r: &crate::seals::Regions, v: &Variable) -> Vec<ClosedPart> {
    let mut out = Vec::new();
    for (k, x) in r.list.iter().enumerate().filter(|(_, x)| !x.open) {
        out.push(ClosedPart {
            regions: x.name.clone(),
            cells: (0..r.of_cell.len() as u32)
                .filter(|&c| r.of_cell[c as usize] as usize == k)
                .collect(),
            p_op: v.p_op,
            mass: 0.0,
            p0: v.p_op,
            p0_old: [v.p_op; 2],
            saved: [v.p_op; 2],
            moved: None,
        });
    }
    out
}

/// The variable density of `case` on the discretisation `d` (`None`
/// without it), at the start temperatures `t` (cells) and `tb` (boundary
/// faces).
pub fn setup(
    case: &crate::case::FlowCase,
    d: &foehncraft_fv::disc::Discretisation,
    t: &[f64],
    tb: &[f64],
    molar: Option<(Vec<f64>, Vec<f64>)>,
    mesh: Option<&foehncraft_mesh::Mesh>,
) -> Result<Option<Variable>> {
    if !wanted(case) {
        return Ok(None);
    }
    // several fluids (D194, stage MF-B): the fluid of every cell and
    // boundary face of the flow mesh and the curve of each fluid
    let (others, of_cell, of_bface, label0) = match mesh {
        Some(mesh) if crate::fluids::several(case) => {
            let (of_zone, labels) = crate::fluids::zone_fluids(case, mesh);
            let env = case.env()?;
            let mut others = Vec::new();
            for ((name, curve, p_op, _), label) in
                region_curves(case)?.into_iter().zip(labels.iter().skip(1))
            {
                others.push(Eos {
                    region: name.clone(),
                    ideal: curve.ideal_gas().is_some(),
                    curve,
                    p_op,
                    p0: p_op,
                    cp: crate::energy::fluid_of(case, &env, Some(&name))?.cp,
                    label: label.clone(),
                });
            }
            let of_cell: Vec<u32> = (0..d.n_cells.min(mesh.cell_zone.len()))
                .map(|c| of_zone[mesh.cell_zone[c] as usize])
                .collect();
            let ni = d.n_interior;
            let of_bface: Vec<u32> = d.owner[ni..]
                .iter()
                .map(|&o| of_cell.get(o as usize).copied().unwrap_or(0))
                .collect();
            (others, of_cell, of_bface, labels[0].clone())
        }
        _ => (Vec::new(), Vec::new(), Vec::new(), String::new()),
    };
    let e = case.energy.as_ref().expect("checked by validate");
    let (curve, _) = fluid_curve(case)?;
    let env = case.env()?;
    let fl = crate::energy::fluid(case, &env)?;
    let cond = case.fluid.conditions();
    let asked = e.thermodynamic_pressure == ThermodynamicPressure::ClosedVolume;
    // (several fluids: the closed parts have their own mass and p₀)
    // (so do the regions of a motion bundle whose valves close)
    let bundle = crate::seals::bundle(case)?;
    let closed = asked && (others.is_empty() || crate::phase::any(case)) && bundle.is_none();
    let pressure_work = match e.pressure_work {
        Some(PressureWork::Thermodynamic) => true,
        Some(PressureWork::None | PressureWork::Hydrostatic) => false,
        None => asked,
    };
    let ni = d.n_interior;
    let mut v = Variable {
        pm_over_r: curve.ideal_gas(),
        cubic: curve.cubic(),
        // (a stiffened gas, stage AS10b, is an ideal gas at p + π)
        p_op: cond.pressure + curve.stiffness(),
        p0: cond.pressure + curve.stiffness(),
        p0_old: [cond.pressure + curve.stiffness(); 2],
        stiffness: curve.stiffness(),
        curve,
        closed,
        mass: 0.0,
        mass_before: None,
        mass_start: foehncraft_core::exact::ExactSum::new(),
        start_given: None,
        pressure_work,
        cp: fl.cp,
        gas_fraction: None,
        gas_fraction_saved: None,
        inlet: Vec::new(),
        rho: Vec::new(),
        rho_face: Vec::new(),
        old: None,
        saved: None,
        step_flux: None,
        moved: None,
        owner: d.owner.clone(),
        neighbour: d.neighbour[..ni].to_vec(),
        weight: d.weight.clone(),
        volume: d.cell_volume[..d.n_cells].to_vec(),
        molar,
        label0,
        others,
        of_cell,
        of_bface,
        parts: Vec::new(),
        named_regions: Vec::new(),
        part_of_cell: Vec::new(),
        part_of_bface: Vec::new(),
        compressible: e.density == DensityModel::Compressible,
        pressure: None,
        mass_inlets: Vec::new(),
    };
    // the closed parts of several fluids: the mass of each is that of its
    // start state at the operating pressure
    if let Some(mesh) = mesh {
        let mut parts = closed_parts(case, mesh, &v)?;
        if !parts.is_empty() {
            v.part_of_cell = vec![0; d.n_cells];
            for (i, p) in parts.iter_mut().enumerate() {
                p.mass = v.fill_mass(&p.cells, t);
                for &c in &p.cells {
                    v.part_of_cell[c as usize] = i as u32 + 1;
                }
            }
            v.part_of_bface = (d.owner[ni..].iter())
                .map(|&o| v.part_of_cell[o as usize])
                .collect();
            v.parts = parts;
        }
        if let Some(b) = bundle.as_ref().filter(|_| !v.compressible) {
            let r = crate::seals::regions(Some(case), b, mesh)?;
            v.named_regions = (r.named.iter())
                .map(|(n, k)| {
                    // (the region's first cell says which closed part it is)
                    let c = r.of_cell.iter().position(|&x| x as usize == *k);
                    let i = c.and_then(|c| v.part_of_cell.get(c)).copied();
                    (n.clone(), i.unwrap_or(0))
                })
                .collect();
        }
    }
    // the start state at the operating pressure: its mass is that of the
    // closed volume
    v.closed = false;
    v.refresh(t, tb);
    v.closed = closed;
    v.mass_start = v.mass_sum();
    v.mass = v.mass_start.value();
    Ok(Some(v))
}

/// Attaches the variable density of `case` to the flow (after the energy
/// equation, before the buoyancy, so that the start temperature gives the
/// first density and force).
pub fn attach(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &foehncraft_mesh::Mesh,
) -> Result<()> {
    if !wanted(case) {
        return Ok(());
    }
    // on ranks with the halo cells (MPI step W7)
    let Some(t) = fl.fluid_temperature_with_halo()? else {
        anyhow::bail!("the variable density needs the temperature of the energy equation");
    };
    let tb = fl.fluid_boundary_temperature(&t)?;
    let molar = fl.scalars().and_then(|s| s.species_molar_factor());
    if let Some(mut v) = setup(case, &fl.disc, &t, &tb, molar, Some(mesh))? {
        // on ranks the mass of the start state is that of all ranks, as a
        // restart file holds it (setup summed the own cells only;
        // collective)
        if let Some(c) = fl.dev.comm() {
            v.mass = c.sum_exact(&v.mass_start);
        }
        v.mass_inlets = mass_inlets(fl, case, mesh);
        v.inlet = inlet_faces(fl, case, mesh);
        fl.density = Some(Box::new(v));
    }
    // the all-speed form (step 33): its state, before the first density
    crate::compressible::attach(fl, case, mesh)?;
    fl.refresh_density()
}

/// Per boundary face whether it is one of an inlet of `case`.
fn inlet_faces(
    fl: &crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &foehncraft_mesh::Mesh,
) -> Vec<bool> {
    use crate::bc::BoundaryCondition as B;
    let (ni, nf) = (fl.disc.n_interior, fl.disc.n_faces);
    let mut v = vec![false; nf - ni];
    for p in &mesh.boundaries {
        if matches!(
            case.boundary.get(&p.name),
            Some(
                B::VelocityInlet { .. }
                    | B::MassFlowInlet { .. }
                    | B::StaticPressureInlet { .. }
                    | B::TotalPressureInlet { .. }
            )
        ) && p.start >= ni
            && p.start + p.len <= nf
        {
            v[p.start - ni..p.start + p.len - ni].fill(true);
        }
    }
    v
}

/// The faces of the mass-flow inlets of `case` and their mass flux density
/// G: the start velocity of each face was set with the density of the
/// physics before the first refresh, so G = ρ u_b·(−n̂) of that density.
fn mass_inlets(
    fl: &crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &foehncraft_mesh::Mesh,
) -> Vec<(std::ops::Range<usize>, Vec<f64>)> {
    let (ni, nf) = (fl.disc.n_interior, fl.disc.n_faces);
    let rho_of = crate::bc::Density::from(&fl.phys);
    mesh.boundaries
        .iter()
        .filter(|p| {
            matches!(
                case.boundary.get(&p.name),
                Some(crate::bc::BoundaryCondition::MassFlowInlet { .. })
            ) && p.start >= ni
                && p.start + p.len <= nf
        })
        .map(|p| {
            let faces = p.start - ni..p.start + p.len - ni;
            let g = faces
                .clone()
                .map(|fb| {
                    crate::compressible::inlet_flux(&fl.disc, &fl.bc.ub, fb, rho_of.at(ni + fb))
                })
                .collect();
            (faces, g)
        })
        .collect()
}

impl Summary {
    /// The log lines: the pressure of every closed fluid part.
    pub fn lines(&self) -> Vec<String> {
        self.closed_parts
            .iter()
            .map(|c| {
                format!(
                    "closed part {}: thermodynamic pressure {:.6e} Pa (filled at {:.6e} Pa, \
                     {:+.2} mbar), mass {:.6e} kg",
                    c.regions,
                    c.p0,
                    c.p0_fill,
                    (c.p0 - c.p0_fill) / 100.0,
                    c.mass
                )
            })
            .collect()
    }
}

/// The variable density at the end of a solve (stage 7c), for the report.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Summary {
    /// The thermodynamic pressure p₀ (Pa).
    pub p0: f64,
    /// p₀ is that of a closed volume (from its mass).
    pub closed_volume: bool,
    /// The mass in the domain, Σ ρ V (kg), and at the start.
    pub mass: f64,
    /// See `mass`.
    pub mass_start: f64,
    /// The smallest and the largest cell density (kg/m³).
    pub rho_min: f64,
    /// See `rho_min`.
    pub rho_max: f64,
    /// The largest Mach number |u|/a of the cells (an ideal gas; `None` for
    /// a liquid).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mach_max: Option<f64>,
    /// Several fluids (stage MF-B): each fluid with the smallest and the
    /// largest density of its cells (kg/m³).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub fluids: Vec<FluidRange>,
    /// The closed fluid parts of several fluids (D194), each with its own
    /// thermodynamic pressure.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub closed_parts: Vec<ClosedPartSummary>,
    /// The all-speed form (step 33): the pressure range, the acoustic
    /// Courant number and the pressure solves (`None` in the low-Mach
    /// form).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub compressible: Option<crate::compressible::Summary>,
}

/// The density range of one fluid of a case of several fluids.
#[derive(Debug, Clone, serde::Serialize)]
pub struct FluidRange {
    /// The fluid (material at its temperature).
    pub fluid: String,
    /// The smallest and the largest cell density (kg/m³).
    pub rho_min: f64,
    /// See `rho_min`.
    pub rho_max: f64,
}

/// The summary of the variable density of `fl` (`None` without it), with
/// ENE004 into `warnings` above Mach 0.3.
pub fn summary(
    fl: &mut crate::simplec::Flow,
    warnings: &mut Vec<Diagnostic>,
) -> Result<Option<Summary>> {
    summary_on(fl, warnings, None)
}

/// [`summary`] of a run on ranks (MPI step W7): the masses are exact sums
/// over the own cells of all ranks, the extremes the extremes of all
/// ranks, so the summary is bitwise that of one rank. Collective on ranks.
pub(crate) fn summary_on(
    fl: &mut crate::simplec::Flow,
    warnings: &mut Vec<Diagnostic>,
    on: Option<&crate::ranks::OnRanks>,
) -> Result<Option<Summary>> {
    if fl.density.is_none() {
        return Ok(None);
    }
    let t = fl.fluid_temperature()?;
    // the all-speed form (step 33)
    let compressible = crate::compressible::summary(fl)?;
    let u = fl.f.u;
    let ux = fl.dev.download(u.x)?;
    let uy = fl.dev.download(u.y)?;
    let uz = fl.dev.download(u.z)?;
    let d = fl.density.as_deref().expect("density");
    // the own cells (on ranks without the halo)
    let n = d.volume.len();
    let (lo, hi) = d.rho[..n]
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &r| {
            (a.min(r), b.max(r))
        });
    let mach_max = match (&t, d.is_ideal_gas() || d.others.iter().any(|e| e.ideal)) {
        (Some(t), true) => Some(
            (0..t.len().min(n))
                .filter_map(|c| {
                    let s = (ux[c] * ux[c] + uy[c] * uy[c] + uz[c] * uz[c]).sqrt();
                    d.speed_of_sound_cell(c, t[c]).map(|a| s / a)
                })
                .fold(0.0, f64::max),
        ),
        _ => None,
    };
    let (mut mass, mass_start) = (d.total_mass(), d.start_mass(on));
    let (mut lo, mut hi, mut mach_max) = (lo, hi, mach_max);
    if let Some(o) = on {
        mass = o.comm.sum_exact(&d.mass_sum());
        lo = o.comm.min(lo);
        hi = o.comm.max(hi);
        mach_max = mach_max.map(|m| o.comm.max(m));
    }
    if let Some(m) = mach_max.filter(|&m| m > 0.3 && !d.compressible) {
        warnings.push(Diagnostic::new(
            diag::VD_MACH,
            format!(
                "the largest Mach number of the variable-density run is {m:.2} (above 0.3): the \
                 low-Mach form, in which the density follows only the temperature and p₀, loses \
                 its validity; a compressible solver is needed for this flow"
            ),
        ));
    }
    Ok(Some(Summary {
        p0: d.p0,
        closed_volume: d.is_closed(),
        mass,
        mass_start,
        rho_min: lo,
        rho_max: hi,
        mach_max,
        fluids: d
            .fluid_ranges()
            .into_iter()
            .map(|(fluid, rho_min, rho_max)| FluidRange {
                fluid,
                rho_min,
                rho_max,
            })
            .collect(),
        closed_parts: d.closed_parts(),
        compressible,
    }))
}
