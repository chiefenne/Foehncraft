//! Fog: droplets that nucleate in a supersaturated gas and grow or shrink
//! there (the fog track, part C2; assessment
//! `foehncraft/assessments/spray-fog-nucleation-assessment.md`).
//!
//! The fog is part of the gas mixture: its liquid is the condensed species
//! `H2O(L)` of `[species]` (a dusty gas: mass, c_p and enthalpy, no moles,
//! no transport properties; `data/species-condensed.toml`), and its size
//! spread is carried by the moments μ_k = ∫ r^k n(r) dr (k = 0 … 2N − 1)
//! of the number density n(r) per radius, transported as scalars of the gas
//! (no slip: fog droplets below about 1 µm follow the gas). The moments are
//! closed by an N-node quadrature (QMOM, Wheeler's algorithm;
//! [`foehncraft_kernels::nucleation::quadrature`]).
//!
//! Each time step, before the flow, every cell takes a fog step: classical
//! nucleation (with the Girshick-Chiu correction by default and a factor on
//! the rate) at the critical radius and the growth of each node (Kelvin
//! effect, Fuchs-Sutugin transition regime), integrated over the step with
//! sub-steps that move the vapour by at most a fifth of its distance to
//! saturation. The changes over the step are the sources of the step: the
//! vapour goes to the liquid species as a reaction H2O → H2O(L), so the
//! gas mass is unchanged, the energy equation gets its heat like that of a
//! reaction (−Σ h_i(T) ω_i, the latent heat; with the mixture's h-form the
//! standard heat of the "reaction", D150 for mixtures), and the first law
//! lists it in the row `reaction heat release` (a case with `[fog]` has
//! no `[chemistry]`, so the row is the standard heat of condensation of
//! the fog alone; `fog.csv` has the latent heat at the cell temperature).
//!
//! The vapour is shared with a spray: the fog takes at most the
//! supersaturated excess ρ (Y_v − Y_v,sat(T)) of the start of the step
//! (and gives back at most its own liquid), so the vapour stays ≥ 0; the
//! spray keeps its own limiter (D253).
//!
//! The transported scalars are scaled so that their values are of order 1
//! for a dense fog: φ_k = μ_k/ρ × 10⁻¹² × (10⁶)^k (numbers in 10¹² per kg,
//! radii in µm).

// `!(x > 0.0)` is deliberate (a NaN is refused); the moment loops index
// several arrays by the same counter.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use anyhow::{Context, Result};
use foehncraft_kernels::evaporation::water;
use foehncraft_kernels::nucleation as nk;
use foehncraft_kernels::species as ks;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::diag::{self, Diagnostic};

/// Scale of the numbers of the transported moments (per kg).
pub const NUMBER_SCALE: f64 = 1e-12;
/// Scale of the radii of the transported moments (1/m: µm).
pub const RADIUS_SCALE: f64 = 1e6;

/// The nucleation model of `[fog] nucleation`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Nucleation {
    /// Classical theory with the self-consistent correction of Girshick and
    /// Chiu (1990), J_SCC = J_CNT exp(θ)/S (the default).
    #[default]
    SelfConsistent,
    /// Classical theory (Volmer-Weber, Becker-Döring, Zeldovich form).
    Classical,
    /// No nucleation: only fog that enters or starts in the domain grows
    /// or evaporates.
    None,
}

/// `[fog]`: droplets that nucleate and grow in the supersaturated gas.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FogSection {
    /// The vapour species (default `H2O`, the only one so far).
    #[serde(default = "default_vapour")]
    pub vapour: String,
    /// The condensed species that holds the fog liquid (default `H2O(L)`;
    /// it must be in `[species] names`, not as the closure species).
    #[serde(default = "default_liquid")]
    pub liquid: String,
    /// Nodes of the quadrature (1 to 3; 2N moments are transported,
    /// default 2).
    #[serde(default = "default_nodes")]
    pub nodes: usize,
    /// `self-consistent` (default), `classical` or `none`.
    #[serde(default)]
    pub nucleation: Nucleation,
    /// Factor on the nucleation rate (default 1; the theory is uncertain by
    /// orders of magnitude, so this is the knob of a calibration).
    #[serde(default = "one")]
    pub factor: f64,
    /// Density of the fog liquid (kg/m³, default 998).
    #[serde(default = "default_rho_l")]
    pub liquid_density: f64,
    /// Molecular diffusivity of the moments (m²/s, default 1e-9: Brownian
    /// diffusion is negligible against the turbulent one).
    #[serde(default = "default_diffusivity")]
    pub diffusivity: f64,
    /// Sub-steps of the fog step of a cell at most (default 400).
    #[serde(default = "default_sub_steps")]
    pub max_sub_steps: usize,
    /// Radius above which the droplets of a quadrature node are handed over
    /// to Lagrangian parcels (m; fog track C3, D400). Off by default: all
    /// the fog stays in the gas. Each time step, after the fog step, every
    /// node whose radius exceeds it leaves the fog whole: its moments, and
    /// its liquid as a mass sink of the gas at the gas's own state, go to
    /// one new parcel per cell and node (needs `[spray]` with water, its
    /// vapour `H2O` and `[spray.coupling] mode = "two-way"`; injectors are
    /// not needed).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub handover_radius: Option<f64>,
}

fn default_vapour() -> String {
    "H2O".into()
}
fn default_liquid() -> String {
    "H2O(L)".into()
}
fn default_nodes() -> usize {
    2
}
fn one() -> f64 {
    1.0
}
fn default_rho_l() -> f64 {
    998.0
}
fn default_diffusivity() -> f64 {
    1e-9
}
fn default_sub_steps() -> usize {
    400
}

impl Default for FogSection {
    fn default() -> Self {
        Self {
            vapour: default_vapour(),
            liquid: default_liquid(),
            nodes: default_nodes(),
            nucleation: Nucleation::default(),
            factor: 1.0,
            liquid_density: default_rho_l(),
            diffusivity: default_diffusivity(),
            max_sub_steps: default_sub_steps(),
            handover_radius: None,
        }
    }
}

impl FogSection {
    /// Number of transported moments, 2N.
    pub fn moments(&self) -> usize {
        2 * self.nodes
    }
}

/// Smallest radius of a fog node (m): about a water molecule.
pub const NODE_RADIUS_MIN: f64 = 1e-10;
/// Largest radius of a fog node (m): fog droplets stay well below it
/// (larger drops are for the parcels, C3).
pub const NODE_RADIUS_MAX: f64 = 50e-6;

/// The realisable moment set nearest to `mu` (the first `nm`): no fog
/// without droplets (μ₀ ≤ 0) or, with μ₃ carried, without liquid; else the
/// moments of its quadrature when the set needed fewer nodes or a node
/// lies outside [`NODE_RADIUS_MIN`], [`NODE_RADIUS_MAX`] (the radius
/// clamped, the weight kept). A node far outside comes from a cell whose
/// moments were limited apart by the transport, such as μ₀ near zero with
/// μ₁ not; its μ₂ = μ₁²/μ₀ would be without bound. μ₃ is kept where it is
/// carried (the liquid), unless a node was clamped.
pub fn realisable(
    mu: [f64; 2 * nk::MAX_NODES],
    nm: usize,
    nodes: usize,
) -> [f64; 2 * nk::MAX_NODES] {
    let zero = [0.0; 2 * nk::MAX_NODES];
    if !(mu[0] > 0.0) || (nm > 3 && !(mu[3] > 0.0)) {
        return zero;
    }
    let mut q = nk::quadrature(&mu[..nm], nodes);
    if q.n == 0 {
        return zero;
    }
    let mut clamped = false;
    for i in 0..q.n {
        let r = q.r[i].clamp(NODE_RADIUS_MIN, NODE_RADIUS_MAX);
        if r != q.r[i] {
            clamped = true;
            q.r[i] = r;
        }
    }
    if !q.reduced && !clamped {
        return mu;
    }
    let mut m = zero;
    nk::moments_of(&q, &mut m[..nm]);
    if nm > 3 && !clamped {
        m[3] = mu[3];
    }
    m
}

/// The scalar field of moment `k`.
pub fn moment_field(k: usize) -> String {
    format!("fog_m{k}")
}

fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::FOG, msg).key(key))
}

/// The checks of `[fog]` (FOG001).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let Some(f) = &case.fog else {
        return Ok(());
    };
    if case.energy.is_none() {
        return Err(bad("fog", "[fog] needs the energy equation ([energy])"));
    }
    if case.time.is_none() {
        return Err(bad("fog", "[fog] needs a transient case ([time])"));
    }
    if case.solver.outer_iterations < 2 {
        return Err(bad(
            "solver.outer_iterations",
            "[fog] needs [solver] outer_iterations ≥ 2: the mixture's h-form correction of the \
             energy equation is deferred in the temperature, with one outer iteration per step \
             the first law of a fog box stays about 10⁻³ open (2 close it to 10⁻¹⁰)",
        ));
    }
    if case.chemistry.is_some() {
        return Err(bad("fog", "[fog] does not yet work with [chemistry]"));
    }
    let Some(s) = &case.species else {
        return Err(bad(
            "fog",
            "[fog] needs [species] with its vapour and liquid",
        ));
    };
    if s.properties != crate::species::PropertyModel::Mixture {
        return Err(bad(
            "species.properties",
            "[fog] needs [species] properties = \"mixture\" (the fog liquid is a species of the mixture)",
        ));
    }
    if f.vapour != "H2O" {
        return Err(bad("fog.vapour", "[fog] vapour: only H2O so far"));
    }
    let r = crate::species::Resolved::of(s)?;
    let pos = |n: &str| r.names.iter().position(|x| x == n);
    if pos(&f.vapour).is_none() {
        return Err(bad(
            "fog.vapour",
            format!("[fog] vapour `{}` is not in [species] names", f.vapour),
        ));
    }
    match pos(&f.liquid) {
        None => {
            return Err(bad(
                "fog.liquid",
                format!("[fog] liquid `{}` is not in [species] names", f.liquid),
            ));
        }
        Some(i) if i + 1 == r.names.len() => {
            return Err(bad(
                "fog.liquid",
                "[fog] the liquid cannot be the closure species",
            ));
        }
        Some(i) if !r.data[i].is_condensed() => {
            return Err(bad(
                "fog.liquid",
                format!("[fog] liquid `{}` is not a condensed species", f.liquid),
            ));
        }
        _ => {}
    }
    if !(1..=nk::MAX_NODES).contains(&f.nodes) {
        return Err(bad(
            "fog.nodes",
            format!("[fog] nodes must be 1 to {}", nk::MAX_NODES),
        ));
    }
    if !(f.factor > 0.0 && f.factor.is_finite()) {
        return Err(bad("fog.factor", "[fog] factor must be > 0"));
    }
    if !(f.liquid_density > 0.0) || !(f.diffusivity >= 0.0) || f.max_sub_steps == 0 {
        return Err(bad(
            "fog",
            "[fog] liquid_density must be > 0, diffusivity ≥ 0 and max_sub_steps ≥ 1",
        ));
    }
    if let Some(r) = f.handover_radius {
        validate_handover(case, r)?;
    }
    Ok(())
}

/// The checks of `[fog] handover_radius` (FOG001): the parcels that take
/// the fog over are those of a two-way spray of water that evaporates into
/// the fog's vapour, so that the books of mass and energy close.
fn validate_handover(case: &crate::case::FlowCase, r: f64) -> Result<()> {
    const KEY: &str = "fog.handover_radius";
    if !(r > 0.0 && r.is_finite()) {
        return Err(bad(KEY, "[fog] handover_radius must be > 0 (m)"));
    }
    if r > 1e-3 {
        return Err(bad(
            KEY,
            format!(
                "[fog] handover_radius = {r} m: fog droplets are far below a millimetre; \
                 give the radius in metres (e.g. 5e-6)"
            ),
        ));
    }
    let s = &case.spray;
    let need = |what: &str| {
        bad(
            KEY,
            format!("[fog] handover_radius hands the fog over to spray parcels: it needs {what}"),
        )
    };
    if s.liquid.vapour.as_deref() != Some(case.fog.as_ref().map_or("H2O", |f| f.vapour.as_str())) {
        return Err(need("[spray.liquid] vapour = \"H2O\" (the fog's vapour)"));
    }
    if !s.evaporation.on() {
        return Err(need(
            "[spray.evaporation] on (the handed-over droplets evaporate and grow as parcels)",
        ));
    }
    if !s.coupling.two_way() {
        return Err(need("[spray.coupling] mode = \"two-way\""));
    }
    if s.steady.is_some() {
        return Err(need("a transient spray (no [spray.steady])"));
    }
    if case.energy.as_ref().is_some_and(|e| !e.mixture_enthalpy) {
        return Err(need(
            "[energy] mixture_enthalpy on (the liquid leaves the gas at its own enthalpy h_s,l)",
        ));
    }
    Ok(())
}

/// True when the fog of `case` hands droplets over to parcels (C3, D400).
pub fn hands_over(case: &crate::case::FlowCase) -> bool {
    case.fog
        .as_ref()
        .is_some_and(|f| f.handover_radius.is_some())
}

/// One row of `fog.csv`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
pub struct Row {
    /// Time at the end of the step (s).
    pub time: f64,
    /// Vapour condensed into fog in the step per second (kg/s; negative:
    /// fog evaporated).
    pub condensed_kg_s: f64,
    /// Latent heat the fog gave the gas per second (W).
    pub latent_w: f64,
    /// Droplets nucleated per second (1/s).
    pub nucleated_s: f64,
    /// Fog liquid in the domain at the start of the step (kg).
    pub liquid_kg: f64,
    /// Fog droplets in the domain at the start of the step.
    pub number: f64,
    /// Largest saturation ratio of a cell at the start of the step.
    pub max_saturation: f64,
    /// Cells whose fog step used all its sub-steps.
    pub capped_cells: usize,
    /// Sub-steps of all cells in the step.
    pub sub_steps: u64,
    /// Liquid handed over to parcels in the step per second (kg/s; C3).
    pub handover_kg_s: f64,
    /// Parcels made by the handover in the step.
    pub handover_parcels: usize,
    /// Water in the gas at the start of the step, vapour plus fog liquid
    /// (kg).
    pub water_kg: f64,
}

/// The fog of a case.
pub struct Fog {
    cfg: FogSection,
    /// The species data, the closure last.
    species: Vec<ks::Species>,
    /// Field names of the transported species (the closure has none).
    fields: Vec<String>,
    iv: usize,
    il: usize,
    volume: Vec<f64>,
    p0: f64,
    /// Rows of the steps.
    pub rows: Vec<Row>,
    capped: usize,
    /// The field of the liquid species (`Y_H2O(L)`).
    liquid_field: String,
    /// Density of the parcels' liquid (`[spray.liquid] density`), with a
    /// handover (C3, D400).
    rho_p: f64,
    /// The droplets of the step to hand over to parcels once the step is
    /// taken.
    pending: Vec<foehncraft_particles::FogDrops>,
}

/// The state of a cell during its fog step.
#[derive(Clone, Copy)]
struct CellState {
    t: f64,
    yv: f64,
    yl: f64,
    mu: [f64; 2 * nk::MAX_NODES],
}

/// The outcome of the fog step of one cell.
#[derive(Clone, Copy, Default)]
struct CellStep {
    dyv: f64,
    dmu: [f64; 2 * nk::MAX_NODES],
    nucleated: f64,
    s0: f64,
    steps: u32,
    capped: bool,
    /// Nodes handed over to parcels: (weight, radius, liquid mass) per m³.
    hand: [(f64, f64, f64); nk::MAX_NODES],
    nhand: usize,
    /// Temperature at the end of the fog step.
    t_end: f64,
}

impl Fog {
    /// The fog of `case` on cells of volume `volume`, `None` without
    /// `[fog]`.
    pub fn of(case: &crate::case::FlowCase, volume: &[f64]) -> Result<Option<Self>> {
        let Some(cfg) = case.fog.clone() else {
            return Ok(None);
        };
        let s = case.species.as_ref().context("[species]")?;
        let r = crate::species::Resolved::of(s)?;
        let iv = r
            .names
            .iter()
            .position(|n| *n == cfg.vapour)
            .context("fog vapour")?;
        let il = r
            .names
            .iter()
            .position(|n| *n == cfg.liquid)
            .context("fog liquid")?;
        let fields = r
            .transported()
            .iter()
            .map(|n| crate::species::field_name(n))
            .collect();
        Ok(Some(Self {
            cfg,
            species: r.data.clone(),
            fields,
            iv,
            il,
            volume: volume.to_vec(),
            p0: case.fluid.operating_pressure.unwrap_or(101_325.0),
            rows: Vec::new(),
            capped: 0,
            liquid_field: crate::species::field_name(&r.names[il]),
            rho_p: case.spray.liquid.density,
            pending: Vec::new(),
        }))
    }

    /// The settings.
    pub fn config(&self) -> &FogSection {
        &self.cfg
    }

    /// Cells whose fog step was capped by `max_sub_steps` over the run.
    pub fn capped(&self) -> usize {
        self.capped
    }

    /// FOG002 when cells were capped.
    pub fn finding(&self) -> Option<Diagnostic> {
        (self.capped > 0).then(|| {
            Diagnostic::new(
                diag::FOG_SUBSTEPS,
                format!(
                    "the fog step used all {} sub-steps in {} cell steps of the run",
                    self.cfg.max_sub_steps, self.capped
                ),
            )
        })
    }

    /// h_i(T) (J/kg, the enthalpy of formation included) of species `i`.
    fn h(&self, i: usize, t: f64) -> f64 {
        let s = &self.species[i];
        s.h_over_rt(t) * ks::R * t / s.molar_mass
    }

    /// The fog step of the time step of size `dt` that ends at `time`: the
    /// sources of the species, the moments and the energy for the step.
    pub fn react(&mut self, fl: &mut crate::simplec::Flow, dt: f64, time: f64) -> Result<()> {
        let sc = fl.scalars.as_ref().context("scalars")?;
        let n = self.species.len();
        let nc = self.volume.len();
        let dev = fl.dev.as_mut();
        let t = sc.energy_temperature(dev)?;
        let mut y: Vec<Vec<f64>> = Vec::with_capacity(n);
        for f in &self.fields {
            y.push(sc.field_values(dev, f)?.context("a species field")?);
        }
        let nm = self.cfg.moments();
        let mut phi: Vec<Vec<f64>> = Vec::with_capacity(nm);
        for k in 0..nm {
            phi.push(
                sc.field_values(dev, &moment_field(k))?
                    .context("a fog moment field")?,
            );
        }
        let phys = fl.physics();
        let rho: Vec<f64> = (0..nc).map(|c| phys.rho_at(c)).collect();
        let scale = |k: usize| NUMBER_SCALE * RADIUS_SCALE.powi(k as i32);
        use rayon::prelude::*;
        let out: Vec<CellStep> = (0..nc)
            .into_par_iter()
            .map(|c| {
                let mut yc = [0.0; ks::MAX_SPECIES];
                let mut sum = 0.0;
                for j in 0..n - 1 {
                    yc[j] = y[j][c].max(0.0);
                    sum += yc[j];
                }
                yc[n - 1] = (1.0 - sum).max(0.0);
                let mut mu = [0.0; 2 * nk::MAX_NODES];
                for k in 0..nm {
                    mu[k] = (phi[k][c] * rho[c] / scale(k)).max(0.0);
                }
                self.cell_step(&yc[..n], t[c], rho[c], mu, dt)
            })
            .collect();
        // the sources of the step
        let mut src = vec![vec![0.0; nc]; n - 1];
        let mut heat = vec![0.0; nc];
        let mut msrc = vec![vec![0.0; nc]; nm];
        let mut msp = vec![vec![0.0; nc]; nm];
        let mut row = Row {
            time,
            ..Default::default()
        };
        let (mut cond, mut lat, mut nuc) = (Vec::new(), Vec::new(), Vec::new());
        let (mut liq, mut num, mut water) = (Vec::new(), Vec::new(), Vec::new());
        // the handover to parcels (C3, D400): the droplets and per cell the
        // mass the gas gives up (kg/s)
        self.pending.clear();
        let mut sink: Vec<(u32, f64)> = Vec::new();
        let u = if self.cfg.handover_radius.is_some() {
            Some(fl.state()?.u)
        } else {
            None
        };
        for (c, o) in out.iter().enumerate() {
            if o.nhand > 0 {
                let v = self.volume[c];
                let uc = u.as_ref().map_or([0.0; 3], |u| u.get(c));
                let mut m = Vec::with_capacity(o.nhand);
                for &(w, _, ml) in &o.hand[..o.nhand] {
                    let d = foehncraft_particles::FogDrops {
                        cell: c as u32,
                        count: w * v,
                        mass: ml * v,
                        v: uc,
                        temp: o.t_end,
                    };
                    m.push(foehncraft_particles::fog_parcel(d.mass, d.count, self.rho_p).1);
                    self.pending.push(d);
                }
                sink.push((c as u32, exact(&m) / dt));
            }
            let dyv = o.dyv;
            // H2O → H2O(L): ΔY_l = −ΔY_v
            if self.iv < n - 1 {
                src[self.iv][c] = dyv / dt;
            }
            src[self.il][c] = -dyv / dt;
            let dh = -(self.h(self.iv, t[c]) * dyv - self.h(self.il, t[c]) * dyv);
            heat[c] = rho[c] * dh / dt;
            for k in 0..nm {
                let dphi = o.dmu[k] * scale(k) / rho[c];
                if dphi < 0.0 && phi[k][c] > 0.0 {
                    // a sink: on the diagonal, as the part of φ it takes
                    msp[k][c] = (dphi / phi[k][c]).max(-1.0) / dt;
                } else {
                    msrc[k][c] = dphi / dt;
                }
            }
            let v = self.volume[c];
            cond.push(-rho[c] * v * dyv / dt);
            lat.push(heat[c] * v);
            nuc.push(o.nucleated * v / dt);
            liq.push(rho[c] * v * y[self.il][c].max(0.0));
            water.push(rho[c] * v * (y[self.il][c].max(0.0) + yv_of(&y, self.iv, n, c)));
            num.push(phi[0][c].max(0.0) * rho[c] * v / NUMBER_SCALE);
            row.max_saturation = row.max_saturation.max(o.s0);
            row.sub_steps += u64::from(o.steps);
            if o.capped {
                row.capped_cells += 1;
            }
        }
        row.condensed_kg_s = exact(&cond);
        row.latent_w = exact(&lat);
        row.nucleated_s = exact(&nuc);
        row.liquid_kg = exact(&liq);
        row.number = exact(&num);
        row.water_kg = exact(&water);
        row.handover_parcels = self.pending.len();
        row.handover_kg_s = exact(&sink.iter().map(|r| r.1).collect::<Vec<_>>());
        self.capped += row.capped_cells;
        // a step taken back and repeated replaces its row
        while self.rows.last().is_some_and(|r| r.time > time - 1e-9 * dt) {
            self.rows.pop();
        }
        self.rows.push(row);
        let sc = fl.scalars.as_mut().context("scalars")?;
        sc.set_reaction(fl.dev.as_mut(), src, heat)?;
        for (k, (s, p)) in msrc.into_iter().zip(msp).enumerate() {
            sc.set_field_reaction(fl.dev.as_mut(), &moment_field(k), s, Some(p))?;
        }
        if self.cfg.handover_radius.is_some() {
            let on = !sink.is_empty();
            sc.set_fog_sink(
                fl.dev.as_mut(),
                on.then(|| crate::scalar::FogSink {
                    field: self.liquid_field.clone(),
                    rows: sink.clone(),
                }),
            )?;
            fl.set_fog_mass(on.then(|| sink.iter().map(|&(c, m)| (c, -m)).collect()))?;
        }
        Ok(())
    }

    /// True with `[fog] handover_radius` (C3, D400).
    pub fn hands_over(&self) -> bool {
        self.cfg.handover_radius.is_some()
    }

    /// Hands the droplets of the step just taken over to the parcels of
    /// `sp` (C3, D400), born at `time`: the books of the handover and the
    /// enthalpy (W) the gas gave up with their liquid as its energy
    /// equation sees it.
    pub fn hand_over(
        &mut self,
        sp: &mut foehncraft_particles::Spray,
        env: &foehncraft_particles::Env,
        time: f64,
        fl: &mut crate::simplec::Flow,
    ) -> Result<(foehncraft_particles::FogBooks, f64)> {
        let (_, books) = sp.adopt(env, time, &self.pending);
        self.pending.clear();
        let energy = match fl.scalars.as_ref() {
            Some(sc) if sc.fog_sink().is_some() => {
                let t = sc.energy_temperature(fl.dev.as_mut())?;
                sc.energy_fog_total(&t).unwrap_or(0.0)
            }
            _ => 0.0,
        };
        Ok((books, energy))
    }

    /// The mass (kg/s, ≤ 0) the gas gave up to the handover of the step.
    pub fn handover_mass(fl: &crate::simplec::Flow) -> f64 {
        fl.fog_mass
            .as_ref()
            .map_or(0.0, |r| exact(&r.iter().map(|x| x.1).collect::<Vec<_>>()))
    }

    /// The fog step of one cell over `dt` from the mass fractions `y`
    /// (closed, all species), temperature `t`, density `rho` and moments
    /// `mu` (per m³).
    fn cell_step(
        &self,
        y: &[f64],
        t: f64,
        rho: f64,
        mu: [f64; 2 * nk::MAX_NODES],
        dt: f64,
    ) -> CellStep {
        let nm = self.cfg.moments();
        // the transported moments of a cell need not be a realisable set
        // (each is limited on its own); the step starts from the nearest
        // one, and the difference is part of the step's source
        let mut st = CellState {
            t,
            yv: y[self.iv],
            yl: y[self.il],
            mu: realisable(mu, nm, self.cfg.nodes),
        };
        let mut yy = [0.0; ks::MAX_SPECIES];
        yy[..y.len()].copy_from_slice(y);
        let mix = ks::mixture(&self.species, &yy[..y.len()], t);
        let cp = mix.cp;
        let sp_v = &self.species[self.iv];
        // the moles of the rest of the gas per kg (no liquid)
        let rest: f64 = (0..y.len())
            .filter(|&i| i != self.iv && !self.species[i].is_condensed())
            .map(|i| y[i] / self.species[i].molar_mass)
            .sum();
        let pv = |yv: f64| {
            let nv = yv.max(0.0) / sp_v.molar_mass;
            if nv + rest > 0.0 {
                self.p0 * nv / (nv + rest)
            } else {
                0.0
            }
        };
        // the vapour fraction of saturation at T (same rest of the gas)
        let ysat = |t: f64| {
            let x = (water::saturation_pressure(t) / self.p0).min(0.999);
            // X_v = n_v/(n_v + rest) → n_v = X rest/(1 − X)
            x * rest / (1.0 - x) * sp_v.molar_mass
        };
        let latent = |t: f64| self.h(self.iv, t) - self.h(self.il, t);
        // the gas: conductivity, vapour diffusivity, mean free path
        let k_g = mix.conductivity;
        let air = self
            .species
            .iter()
            .enumerate()
            .filter(|(i, s)| *i != self.iv && !s.is_condensed())
            .max_by(|a, b| {
                (y[a.0] / a.1.molar_mass)
                    .partial_cmp(&(y[b.0] / b.1.molar_mass))
                    .unwrap_or(core::cmp::Ordering::Equal)
            })
            .map(|(_, s)| *s);
        let diff = match air {
            Some(a) => ks::binary_diffusion(sp_v, &a, t, self.p0),
            None => 2.5e-5,
        };
        let lambda = mix.viscosity / (self.p0)
            * (core::f64::consts::PI * ks::R * t / (2.0 * mix.molar_mass)).sqrt();
        let model = match self.cfg.nucleation {
            Nucleation::SelfConsistent => nk::model::SELF_CONSISTENT,
            Nucleation::Classical => nk::model::CLASSICAL,
            Nucleation::None => 0,
        };
        let rho_l = self.cfg.liquid_density;
        let vol = 4.0 / 3.0 * core::f64::consts::PI * rho_l;
        let mut out = CellStep {
            s0: pv(st.yv) / water::saturation_pressure(t),
            ..Default::default()
        };
        let mut left = dt;
        let mut steps = 0u32;
        while left > 1e-14 * dt {
            if steps as usize >= self.cfg.max_sub_steps {
                out.capped = true;
                break;
            }
            steps += 1;
            let p_sat = water::saturation_pressure(st.t);
            let inp = nk::FogInput {
                t: st.t,
                p_v: pv(st.yv),
                p_sat,
                sigma: nk::water_surface_tension(st.t),
                rho_l,
                m_v: sp_v.molar_mass,
                latent: latent(st.t),
                k_g,
                diff,
                lambda,
                model: if model == 0 {
                    nk::model::CLASSICAL
                } else {
                    model
                },
                factor: if model == 0 { 0.0 } else { self.cfg.factor },
            };
            let q = nk::quadrature(&st.mu[..nm], self.cfg.nodes);
            let mut ds = [0.0; 2 * nk::MAX_NODES];
            let nuc = nk::moment_sources(&inp, &q, &mut ds[..nm]);
            let nrate = if model == 0 { 0.0 } else { nuc.j };
            if model == 0 && nuc.j > 0.0 {
                // (the factor 0 switched nucleation off)
                for (k, d) in ds.iter_mut().enumerate().take(nm) {
                    *d -= nuc.j * nk_pow(nk::BIRTH_RADIUS * nuc.r_crit, k);
                }
            }
            // the vapour rate (kg/(m³ s), + condensing): the liquid of the
            // fog, ρ_l 4π/3 dμ₃/dt (one node: μ₃ is not transported, so
            // from its nodes: Σ w 3 r² G plus J r*³)
            let m3 = if nm > 3 {
                ds[3]
            } else {
                let mut s = nrate * nk_pow(nk::BIRTH_RADIUS * nuc.r_crit, 3);
                for i in 0..q.n {
                    s += 3.0 * q.w[i] * q.r[i] * q.r[i] * nk::growth(&inp, q.r[i]);
                }
                s
            };
            let mdot = vol * m3;
            if mdot == 0.0 && ds[..nm].iter().all(|d| *d == 0.0) {
                break;
            }
            // the sub-step: the vapour moves by at most a fifth of its
            // distance to saturation; the liquid falls by at most half
            let gap = rho * (st.yv - ysat(st.t)).abs();
            let mut h = left;
            if mdot > 0.0 {
                h = h.min(0.2 * gap.max(1e-30) / mdot);
            } else if mdot < 0.0 {
                h = h.min(0.2 * gap.max(1e-30) / -mdot);
                h = h.min(0.5 * rho * st.yl.max(0.0) / -mdot);
            }
            // the number density moves by at most a factor of 2 (a burst of
            // nucleation)
            if ds[0] > 0.0 && st.mu[0] > 0.0 {
                h = h.min(st.mu[0] / ds[0]);
            }
            if h <= 0.0 {
                break;
            }
            // the fog takes at most the supersaturated excess, gives back
            // at most its liquid
            let mut dm = mdot * h;
            if dm > 0.0 {
                dm = dm.min((rho * (st.yv - ysat(st.t))).max(0.0));
            } else {
                dm = dm.max(-rho * st.yl.max(0.0));
            }
            let f = if mdot * h != 0.0 {
                dm / (mdot * h)
            } else {
                1.0
            };
            // all of the liquid evaporated in this sub-step: the droplets
            // are gone (their number with them; QMOM has no sink at r = 0)
            let gone = mdot < 0.0 && f < 1.0;
            for k in 0..nm {
                st.mu[k] = if gone {
                    0.0
                } else {
                    (st.mu[k] + f * ds[k] * h).max(0.0)
                };
            }
            st.yv -= dm / rho;
            st.yl += dm / rho;
            if gone {
                st.yl = 0.0;
            }
            st.t += dm * latent(st.t) / (rho * cp);
            out.dyv -= dm / rho;
            if !gone {
                out.nucleated += f * nrate * h;
            }
            // a realisable set: the moments of the quadrature of the new set
            st.mu = realisable(st.mu, nm, self.cfg.nodes);
            left -= h;
        }
        // the handover to parcels (C3, D400): every node above the radius
        // leaves the fog whole, at most with the liquid the cell holds
        if let Some(rh) = self.cfg.handover_radius {
            let (hand, n) = handover_nodes(&mut st.mu, nm, self.cfg.nodes, rh, vol, rho, st.yl);
            out.hand = hand;
            out.nhand = n;
        }
        out.t_end = st.t;
        for k in 0..nm {
            out.dmu[k] = st.mu[k] - mu[k];
        }
        out.steps = steps;
        out
    }

    /// The header of `fog.csv`.
    pub fn csv_head() -> &'static str {
        "time,condensed_kg_s,latent_w,nucleated_s,liquid_kg,number,max_saturation,capped_cells,sub_steps,handover_kg_s,handover_parcels,water_kg"
    }

    /// The units row of `fog.csv`.
    pub const CSV_UNITS: &'static str = "s,kg/s,W,1/s,kg,-,-,-,-,kg/s,-,kg";

    /// The row of the last step.
    pub fn csv_row(&self) -> Option<String> {
        self.rows.last().map(|r| {
            format!(
                "{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{},{},{:.9e},{},{:.9e}",
                r.time,
                r.condensed_kg_s,
                r.latent_w,
                r.nucleated_s,
                r.liquid_kg,
                r.number,
                r.max_saturation,
                r.capped_cells,
                r.sub_steps,
                r.handover_kg_s,
                r.handover_parcels,
                r.water_kg
            )
        })
    }
}

/// The vapour mass fraction of cell `c` (the closure species, last, is the
/// rest).
fn yv_of(y: &[Vec<f64>], iv: usize, n: usize, c: usize) -> f64 {
    if iv < n - 1 {
        y[iv][c].max(0.0)
    } else {
        (1.0 - (0..n - 1).map(|j| y[j][c].max(0.0)).sum::<f64>()).max(0.0)
    }
}

/// The handover of one cell (C3, D400): the quadrature nodes of the set
/// `mu` (`nm` moments, `nodes` nodes) above the radius `rh` leave the fog
/// whole, at most with the liquid `rho yl` the cell holds; `vol` is
/// 4/3 π ρ_l. Returns (droplets per m³, radius, liquid kg per m³) of each
/// node handed over and their number, and takes them out of `mu`.
///
/// A node of a nearly empty set can lie far outside the radii of the fog
/// (μ₀ of 10⁻⁵⁰ with a node at 10⁸ m): its radius is clamped as in
/// [`realisable`], and a node with less liquid than 10⁻¹² of the gas mass
/// makes no parcel (numerical dust, not droplets; it stays in the fog).
fn handover_nodes(
    mu: &mut [f64; 2 * nk::MAX_NODES],
    nm: usize,
    nodes: usize,
    rh: f64,
    vol: f64,
    rho: f64,
    yl: f64,
) -> ([(f64, f64, f64); nk::MAX_NODES], usize) {
    let q = nk::quadrature(&mu[..nm], nodes);
    let mut hand = [(0.0, 0.0, 0.0); nk::MAX_NODES];
    let mut nh = 0;
    let mut ml = 0.0;
    let dust = 1e-12 * rho;
    for i in 0..q.n {
        let r = q.r[i].clamp(NODE_RADIUS_MIN, NODE_RADIUS_MAX);
        if r > rh && q.w[i] > 0.0 && vol * q.w[i] * r * r * r >= dust {
            let m = vol * q.w[i] * r * r * r;
            hand[nh] = (q.w[i], r, m);
            ml += m;
            nh += 1;
        }
    }
    let have = rho * yl.max(0.0);
    let f = if ml > have && ml > 0.0 {
        have / ml
    } else {
        1.0
    };
    for h in hand.iter_mut().take(nh) {
        h.0 *= f;
        h.2 *= f;
        for k in 0..nm {
            mu[k] = (mu[k] - h.0 * nk_pow(h.1, k)).max(0.0);
        }
    }
    // (a node with no liquid left makes no parcel)
    let mut j = 0;
    for i in 0..nh {
        if hand[i].0 > 0.0 && hand[i].2 > 0.0 {
            hand[j] = hand[i];
            j += 1;
        }
    }
    (hand, j)
}

fn nk_pow(x: f64, k: usize) -> f64 {
    let mut p = 1.0;
    for _ in 0..k {
        p *= x;
    }
    p
}

fn exact(v: &[f64]) -> f64 {
    use foehncraft_core::exact::ExactSumIter as _;
    v.iter().exact_sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(m: &[f64]) -> [f64; 2 * nk::MAX_NODES] {
        let mut a = [0.0; 2 * nk::MAX_NODES];
        a[..m.len()].copy_from_slice(m);
        a
    }

    #[test]
    fn a_realisable_set_is_kept_bit_for_bit() {
        // two nodes: 1e12 droplets/m³ at 0.1 µm and 1e11 at 1 µm
        let (w, r): ([f64; 2], [f64; 2]) = ([1e12, 1e11], [1e-7, 1e-6]);
        let m: Vec<f64> = (0..4)
            .map(|k| w[0] * r[0].powi(k) + w[1] * r[1].powi(k))
            .collect();
        assert_eq!(realisable(set(&m), 4, 2), set(&m));
    }

    #[test]
    fn moments_limited_apart_give_a_bounded_set() {
        // μ₀ near zero with μ₁ not (as the transport leaves a cell at the
        // edge of a fog): one node at μ₁/μ₀ = 1 m, whose μ₂ = μ₁²/μ₀ was
        // without bound; the node is clamped to the largest fog radius
        let m = set(&[1e-6, 1e-6, -5.0, 1e-20]);
        let out = realisable(m, 4, 2);
        assert!(out[2] > 0.0 && out[2] <= 1e-6 * NODE_RADIUS_MAX * NODE_RADIUS_MAX * 1.000_001);
        // no droplets or no liquid: no fog
        assert_eq!(realisable(set(&[-1.0, 1e-6, 1e-12, 1e-18]), 4, 2), [0.0; 6]);
        assert_eq!(realisable(set(&[1e9, 1e3, 1e-3, -1e-9]), 4, 2), [0.0; 6]);
    }

    /// One node of `w` droplets per m³ at radius `r`: its four moments.
    fn mono(w: f64, r: f64) -> [f64; 2 * nk::MAX_NODES] {
        set(&[w, w * r, w * r * r, w * r * r * r])
    }

    #[test]
    fn a_nearly_empty_cell_hands_over_no_giant_parcel() {
        // the crash of the pulsed humid jet: a cell at the edge of the fog
        // with μ₀ = 10⁻⁵⁰ and its node at 10⁸ m became a parcel 10⁸ m
        // across, and the flow solve broke within a few steps
        let vol = 4.0 / 3.0 * core::f64::consts::PI * 998.0;
        let (rho, rh) = (1.2, 5e-6);
        let mut mu = mono(1e-50, 1e8);
        let before = mu;
        let (_, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1e-3);
        assert_eq!(n, 0, "numerical dust makes no parcel");
        assert_eq!(mu, before, "the dust stays in the fog");
        // a node beyond the largest fog radius with real liquid in it is
        // handed over at that radius, never beyond
        let mut mu = mono(1e3, 1e-3);
        let (hand, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1.0);
        assert_eq!(n, 1);
        assert!(hand[0].1 <= NODE_RADIUS_MAX, "{:e}", hand[0].1);
        assert!(
            hand.iter()
                .all(|h| h.0.is_finite() && h.1.is_finite() && h.2.is_finite())
        );
    }

    #[test]
    fn a_fog_node_above_the_radius_is_handed_over_whole() {
        let vol = 4.0 / 3.0 * core::f64::consts::PI * 998.0;
        let (rho, rh) = (1.2, 5e-6);
        // 10⁸ droplets per m³ at 10 µm: 4.2e-4 kg/m³ of liquid, the cell
        // holds 1.2e-3 kg/m³
        let (w, r) = (1e8, 10e-6);
        let mut mu = mono(w, r);
        let (hand, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1e-3);
        assert_eq!(n, 1);
        assert!((hand[0].0 / w - 1.0).abs() < 1e-9);
        assert!((hand[0].1 / r - 1.0).abs() < 1e-9);
        assert!((hand[0].2 / (vol * w * r * r * r) - 1.0).abs() < 1e-9);
        assert!(mu[0] < 1e-6 * w && mu[3] < 1e-6 * w * r * r * r, "{mu:?}");
        // at most the liquid the cell holds: a tenth of the node's liquid
        let mut mu = mono(w, r);
        let have = 0.1 * vol * w * r * r * r;
        let (hand, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, have / rho);
        assert_eq!(n, 1);
        assert!((hand[0].2 / have - 1.0).abs() < 1e-9);
        // a node below the radius stays
        let mut mu = mono(w, 1e-6);
        assert_eq!(handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1e-3).1, 0);
    }
}
