//! The reduced bed coupled to the freeboard of a steady flow (step 35,
//! Level 3A, BFB-6a, D463): `[bed]` of a flow case.
//!
//! The bed is the 0D model of [`crate::fuel::bed`] at its preset
//! temperature T_b. Its gas enters the freeboard through one mass-flow
//! inlet, the bed surface, at T_b: the mass flow and the temperature of
//! that inlet are fixed (burning more or less of the volatiles in the bed
//! moves no mass between the gas and the solids, so the bed stream's mass
//! flow does not depend on the share burnt), its composition is the bed's.
//!
//! **Loop.** At the start the bed is solved with the incident radiation of
//! `[bed.heat]` in its file (the start value), and the inlet takes its
//! composition. Every `every` outer iterations the bed reads what the
//! radiation of the freeboard computes on the bed boundary (the power the
//! black opening at T_b emits and the running mean of the power it
//! absorbs; with `conserve` at the scale the ledger books), solves again,
//! and the inlet takes the composition at the relaxed share
//! f ← f + α (f* − f). A case without `[radiation]` has a bed that does not
//! depend on the flow: one solve at the start.
//!
//! **Convergence.** The run converges when the flow does and the coupling
//! residual |f*(now) − f| · dQ_bed/df / (ṁ_f LHV), the heat the bed would
//! be out of balance by with the radiation of the freeboard now over the
//! heat input of the fuel, is below `[bed] tolerance`; when the flow
//! converges first the bed is solved at once and the iterations go on.
//!
//! **Ledger.** The bed books its own thermal account (region `bed`, full
//! enthalpies with formation, 298.15 K): fuel, fluidising gas, the gas it
//! sends into the freeboard, the solid residue, tubes, walls, the declared
//! rest, and the radiation it exchanges with the freeboard, one side of the
//! exchange pair [`PAIR_BED`] whose other side is the `thermal radiation`
//! row of the bed boundary in the thermal account of the freeboard. Its
//! storage is zero, so its closure is the coupling residual in watts.

use crate::balance::{Account, Term, TermKind, names};
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::expr::Scalar;
use crate::fuel::bed::{BedModel, BedReport, Limit, Radiation};
use anyhow::Result;
use foehncraft_mesh::Mesh;
use foehncraft_mesh::geometry::Geometry;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// The exchange pair between the bed and the radiation of the freeboard.
pub const PAIR_BED: u32 = 2902;

fn default_every() -> usize {
    20
}

fn default_tolerance() -> f64 {
    1e-4
}

fn default_relaxation() -> f64 {
    1.0
}

/// `[bed]`: the reduced bed under the freeboard (BFB-6a).
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BedCoupling {
    /// The bed case file (the format of `fuel.surrogate` and `fuel.bed`:
    /// `[fuel]`, `[bed]`, `[bed.heat]`), relative to the flow case.
    pub file: PathBuf,
    /// The boundary of the bed surface: a mass-flow inlet with
    /// `[boundary.<name>.energy] temperature` and `[boundary.<name>.species]`
    /// (the fragment the tool writes; the composition is replaced).
    pub boundary: String,
    /// Outer iterations between two bed solves (default 20).
    #[serde(default = "default_every")]
    pub every: usize,
    /// The coupling residual (the heat the bed is out of balance by over
    /// the heat input of its fuel) at which the bed counts as converged
    /// (default 1e-4).
    #[serde(default = "default_tolerance")]
    pub tolerance: f64,
    /// Relaxation α of the share burnt in the bed (default 1).
    #[serde(default = "default_relaxation")]
    pub relaxation: f64,
}

impl BedCoupling {
    /// Makes `file` relative to the folder of the flow case.
    pub fn resolve_paths(&mut self, dir: &Path) {
        if self.file.is_relative() {
            self.file = dir.join(&self.file);
        }
    }
}

fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::FUEL_BED, msg).key(key))
}

/// What the coupled bed refuses (FUE003), if anything.
fn refused(case: &FlowCase) -> Option<&'static str> {
    if case.time.is_some() {
        return Some("a transient case (the bed is steady; its inventory dynamics come later)");
    }
    if !case.regions.is_empty() {
        return Some("regions (conjugate heat transfer, several fluids, porous regions)");
    }
    if case.run.ranks.iter().any(|&r| r > 1) {
        return Some("several ranks ([run] ranks)");
    }
    if !case.vof.is_empty() || !case.two_fluid.is_empty() {
        return Some("a multiphase model");
    }
    if crate::compressible::wanted(case) {
        return Some("the all-speed form");
    }
    None
}

/// Checks `[bed]` of a flow case without its mesh.
pub fn validate(case: &FlowCase) -> Result<()> {
    let Some(c) = &case.bed else {
        return Ok(());
    };
    if let Some(what) = refused(case) {
        return Err(bad("bed", format!("[bed] does not work with {what} yet")));
    }
    if case.species.is_none() || case.energy.is_none() {
        return Err(bad(
            "bed",
            "[bed] needs [species] and [energy]: the bed sends its gas at its temperature",
        ));
    }
    if c.every == 0 {
        return Err(bad("bed.every", "must be ≥ 1"));
    }
    if !(c.tolerance > 0.0 && c.tolerance.is_finite()) {
        return Err(bad("bed.tolerance", "must be a number > 0"));
    }
    if !(c.relaxation > 0.0 && c.relaxation <= 1.0) {
        return Err(bad("bed.relaxation", "must lie in (0, 1]"));
    }
    let model = crate::fuel::bed::read(&c.file)
        .map_err(|e| bad("bed.file", format!("{}: {e:#}", c.file.display())))?;
    let r = model.solve(Radiation::Declared)?;
    let key = format!("boundary.{}", c.boundary);
    let Some(b) = case.boundary.get(&c.boundary) else {
        return Err(bad(
            "bed.boundary",
            format!("there is no boundary `{}`", c.boundary),
        ));
    };
    let crate::bc::BoundaryCondition::MassFlowInlet { mass_flow, .. } = b else {
        return Err(bad(
            "bed.boundary",
            format!(
                "`{}` must be a mass-flow inlet (the bed surface)",
                c.boundary
            ),
        ));
    };
    let Scalar::Number(m) = mass_flow else {
        return Err(bad(
            &format!("{key}.mass_flow"),
            "the mass flow of the bed surface must be a number",
        ));
    };
    let m_bed = r.stream.mass_flow;
    if (m - m_bed).abs() > 1e-6 * m_bed {
        return Err(bad(
            &format!("{key}.mass_flow"),
            format!(
                "{m} kg/s, but the bed sends {m_bed:.9} kg/s of gas (`foehn fuel bed` writes the \
                 fragment)"
            ),
        ));
    }
    let tb = model.temperature();
    match case
        .boundary_energy
        .get(&c.boundary)
        .and_then(|e| e.temperature.as_ref())
    {
        Some(Scalar::Number(t)) if (t - tb).abs() <= 1e-9 * tb => {}
        _ => {
            return Err(bad(
                &format!("{key}.energy.temperature"),
                format!("the bed surface must take the preset bed temperature {tb} K"),
            ));
        }
    }
    if !case.boundary_species.contains_key(&c.boundary) {
        return Err(bad(
            &format!("{key}.species"),
            "the bed surface needs [boundary.<name>.species] (its start composition)",
        ));
    }
    let names = case
        .species
        .as_ref()
        .map(|s| s.names.clone())
        .unwrap_or_default();
    for (s, y) in &r.stream.mass_fractions {
        if *y > 0.0 && !names.contains(s) {
            return Err(bad(
                "species.names",
                format!("the bed gas carries {s} (Y = {y:.4e}): add it to [species] names"),
            ));
        }
    }
    // the bed surface_area is checked against the mesh when the run starts
    Ok(())
}

/// One bed solve of a run.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct BedUpdate {
    /// The outer iteration after which it was made.
    pub iteration: usize,
    /// The coupling residual before it.
    pub residual: f64,
    /// The radiation of the bed surface to the freeboard, emitted −
    /// absorbed (W).
    pub radiation_out: f64,
    /// The share burnt that closes the balance with it.
    pub target: f64,
    /// The share applied (relaxed).
    pub applied: f64,
}

/// `bed` of `result.json`: the coupled bed at the end of the run.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct BedSummary {
    /// The bed case file.
    pub file: String,
    /// The bed boundary.
    pub boundary: String,
    /// Its area in the mesh (m²).
    pub area: f64,
    /// Bed solves made.
    pub solves: usize,
    /// The coupling residual at the end.
    pub residual: f64,
    /// Below `[bed] tolerance`.
    pub converged: bool,
    /// The share of the volatiles burnt in the bed the inlet carries.
    pub volatiles_burnt: f64,
    /// The bed at the end: solved with the radiation of the freeboard now
    /// (its `volatiles_burnt` the target), its balance at the applied share.
    pub report: BedReport,
    /// The solves.
    pub updates: Vec<BedUpdate>,
}

/// The coupled bed of a run.
pub struct Bed {
    sec: BedCoupling,
    model: BedModel,
    /// The boundary faces of the bed (indices among the boundary faces).
    faces: Vec<usize>,
    area: f64,
    /// The species fields of the case (transported, not the closure) with
    /// their names.
    fields: Vec<(String, String)>,
    /// The last solve.
    last: Option<BedReport>,
    /// The share the inlet carries.
    applied: f64,
    updates: Vec<BedUpdate>,
    first: usize,
    residual: f64,
    notes: Vec<String>,
}

impl Bed {
    /// The bed of `case`, if it has `[bed]`.
    pub fn create(
        case: &FlowCase,
        mesh: &Mesh,
        geo: &Geometry,
        first: usize,
    ) -> Result<Option<Self>> {
        let Some(sec) = case.bed.clone() else {
            return Ok(None);
        };
        let model = crate::fuel::bed::read(&sec.file)
            .map_err(|e| bad("bed.file", format!("{}: {e:#}", sec.file.display())))?;
        let ni = mesh.n_interior_faces();
        let p = mesh
            .boundaries
            .iter()
            .find(|b| b.name == sec.boundary)
            .ok_or_else(|| {
                bad(
                    "bed.boundary",
                    format!("no boundary `{}` in the mesh", sec.boundary),
                )
            })?;
        let faces: Vec<usize> = p.range().map(|f| f - ni).collect();
        let areas: Vec<f64> = p.range().map(|f| geo.normal_area(f).1).collect();
        let area = foehncraft_core::exact::exact_sum(&areas);
        if let Some(a) = model.heat().surface_area
            && (a - area).abs() > 1e-6 * area
        {
            return Err(bad(
                "bed.file",
                format!(
                    "[bed.heat] surface_area = {a} m², but the boundary `{}` has {area:.9} m²",
                    sec.boundary
                ),
            ));
        }
        let s = case
            .species
            .as_ref()
            .ok_or_else(|| bad("bed", "[bed] needs [species]"))?;
        let r = crate::species::Resolved::of(s)?;
        let fields = r
            .transported()
            .iter()
            .map(|n| (n.clone(), crate::species::field_name(n)))
            .collect();
        Ok(Some(Self {
            sec,
            model,
            faces,
            area,
            fields,
            last: None,
            applied: 0.0,
            updates: Vec::new(),
            first,
            residual: f64::NAN,
            notes: Vec::new(),
        }))
    }

    /// The radiation of the bed boundary from the freeboard, if the case
    /// radiates and has made a call.
    fn radiation(&self, fl: &crate::simplec::Flow) -> Radiation {
        match crate::cht::radiation_of(fl).and_then(|r| r.group_powers(&self.sec.boundary)) {
            Some((emitted, absorbed, area)) => Radiation::Coupled {
                emitted,
                absorbed,
                area,
            },
            None => Radiation::Declared,
        }
    }

    /// Puts the bed stream of the share `f` into the inlet.
    fn apply(&mut self, fl: &mut crate::simplec::Flow, f: f64) -> Result<()> {
        let s = self.model.at(f)?;
        let st = s
            .bed
            .ok_or_else(|| anyhow::anyhow!("[bed]: no bed stream"))?;
        let Some(sc) = fl.scalars.as_mut() else {
            return Err(anyhow::anyhow!("[bed]: the case has no species fields"));
        };
        for (n, field) in &self.fields {
            let y = st.mass_fractions.get(n).copied().unwrap_or(0.0);
            if !sc.set_boundary_values(fl.dev.as_mut(), field, &self.faces, y)? {
                return Err(anyhow::anyhow!("[bed]: no field {field}"));
            }
        }
        self.applied = f;
        Ok(())
    }

    /// The first bed solve, with the incident radiation of its file, and
    /// its composition on the inlet.
    pub fn start(&mut self, fl: &mut crate::simplec::Flow) -> Result<()> {
        let r = self.model.solve(Radiation::Declared)?;
        self.updates.push(BedUpdate {
            iteration: self.first,
            residual: f64::NAN,
            radiation_out: r.radiation.net_out,
            target: r.volatiles_burnt,
            applied: r.volatiles_burnt,
        });
        let f = r.volatiles_burnt;
        self.note_limit(&r);
        self.last = Some(r);
        self.apply(fl, f)
    }

    fn note_limit(&mut self, r: &BedReport) {
        if r.limit != Limit::None && self.last.as_ref().is_none_or(|l| l.limit != r.limit) {
            self.notes.push(format!(
                "{}: {}",
                diag::FUEL_BED_LIMIT,
                r.notes.first().cloned().unwrap_or_default()
            ));
        }
    }

    /// The share that closes the bed balance with the radiation now.
    fn target(&self, fl: &crate::simplec::Flow) -> Option<(f64, f64)> {
        let l = self.last.as_ref()?;
        let rad = self.model.radiation(self.radiation(fl), &mut Vec::new());
        let (a, b, c) = self.model.routes();
        let out = rad.net_out + a + b + c;
        let f = if l.heat_per_share > 0.0 {
            ((out - l.heat_at_none_burnt) / l.heat_per_share).clamp(0.0, l.volatiles_burnt_max)
        } else {
            0.0
        };
        Some((f, rad.net_out))
    }

    /// The coupling residual now.
    fn residual_now(&self, fl: &crate::simplec::Flow) -> f64 {
        match (self.target(fl), self.last.as_ref()) {
            (Some((f, _)), Some(l)) => {
                (f - self.applied).abs() * l.heat_per_share / l.stream.fuel_heat_input
            }
            _ => f64::NAN,
        }
    }

    /// A bed solve with the radiation now, relaxed onto the inlet.
    fn update(&mut self, fl: &mut crate::simplec::Flow, it: usize) -> Result<()> {
        let residual = self.residual_now(fl);
        let r = self.model.solve(self.radiation(fl))?;
        let f = self.applied + self.sec.relaxation * (r.volatiles_burnt - self.applied);
        self.updates.push(BedUpdate {
            iteration: it,
            residual,
            radiation_out: r.radiation.net_out,
            target: r.volatiles_burnt,
            applied: f,
        });
        self.note_limit(&r);
        self.last = Some(r);
        self.apply(fl, f)
    }

    /// Before outer iteration `next`: a bed solve when one is due.
    pub fn before_iteration(&mut self, fl: &mut crate::simplec::Flow, next: usize) -> Result<()> {
        let n = next.saturating_sub(self.first + 1);
        if n > 0 && n.is_multiple_of(self.sec.every) {
            self.update(fl, next - 1)?;
        }
        Ok(())
    }

    /// After outer iteration `it`: whether the bed is converged with the
    /// flow; when the flow is (`done`) and the bed not, a solve at once.
    pub fn settled(
        &mut self,
        fl: &mut crate::simplec::Flow,
        it: usize,
        done: bool,
    ) -> Result<bool> {
        self.residual = self.residual_now(fl);
        let ok = self.residual <= self.sec.tolerance;
        if done && !ok {
            self.update(fl, it)?;
        }
        Ok(ok)
    }

    /// Notes for the log (FUE004 when the bed reaches a bound).
    pub fn take_notes(&mut self) -> Vec<String> {
        std::mem::take(&mut self.notes)
    }

    /// The bed at the end of the run and its thermal account.
    pub fn finish(&mut self, fl: &crate::simplec::Flow) -> Result<(BedSummary, Account)> {
        self.residual = self.residual_now(fl);
        let rad = self.radiation(fl);
        let mut report = self.model.solve(rad)?;
        // the balance at the applied share with the radiation now: its
        // closure is the coupling residual in watts
        let applied = self.model.at(self.applied)?;
        let st = applied
            .bed
            .ok_or_else(|| anyhow::anyhow!("[bed]: no bed stream"))?;
        let (rows, imbalance) = self.model.balance(&st, &report.radiation);
        let mut a = Account::new(names::THERMAL, "J");
        a.region = "bed".into();
        a.terms = rows
            .iter()
            .map(|r| {
                let kind = if r.name.starts_with("radiation") {
                    TermKind::Exchange
                } else {
                    TermKind::Source
                };
                let t = Term::volume(&r.name, kind, r.value);
                if kind == TermKind::Exchange {
                    t.paired(PAIR_BED)
                } else {
                    t
                }
            })
            .collect();
        a.storage = Some(0.0);
        report.balance = rows;
        report.imbalance = imbalance;
        report.imbalance_share = imbalance.abs() / st.fuel_heat_input;
        report.stream = st;
        let summary = BedSummary {
            file: self.sec.file.display().to_string(),
            boundary: self.sec.boundary.clone(),
            area: self.area,
            solves: self.updates.len(),
            residual: self.residual,
            converged: self.residual <= self.sec.tolerance,
            volatiles_burnt: self.applied,
            report,
            updates: self.updates.clone(),
        };
        Ok((summary, a))
    }

    /// Marks the `thermal radiation` row of the bed boundary in the thermal
    /// account of the freeboard as the other side of [`PAIR_BED`].
    pub fn pair_domain(case: &FlowCase, a: &mut Account) {
        let Some(b) = case.bed.as_ref().map(|b| b.boundary.as_str()) else {
            return;
        };
        for t in &mut a.terms {
            if t.name == crate::balance::names::RADIATION && t.boundary.as_deref() == Some(b) {
                t.pair = Some(PAIR_BED);
            }
        }
    }

    /// `bed.csv`: one row per bed solve.
    pub fn csv(&self, name: &str) -> String {
        let head = "iteration,residual,radiation_out,target,applied";
        let mut s = crate::csvhead::Header::new("bed", name, head)
            .solve(crate::csvhead::Solve::Steady)
            .value(
                "about",
                crate::csvhead::toml_str(
                    "the solves of the reduced bed under the freeboard (BFB-6a)",
                ),
            )
            .block();
        s.push_str(head);
        s.push('\n');
        for u in &self.updates {
            s.push_str(&format!(
                "{},{:e},{:e},{:e},{:e}\n",
                u.iteration, u.residual, u.radiation_out, u.target, u.applied
            ));
        }
        s
    }
}

/// The frame of the log at the end of a run.
pub fn lines(s: &BedSummary, tolerance: f64) -> Vec<String> {
    let r = &s.report;
    let mut v = vec![format!(
        "reduced bed at {:.2} K ({}): {} solves, coupling residual {:.3e} (tolerance {:.1e}), \
         volatiles burnt in the bed {:.4} (max {:.4}), {:.1} % of the heating value released in it",
        r.temperature,
        s.boundary,
        s.solves,
        s.residual,
        tolerance,
        s.volatiles_burnt,
        r.volatiles_burnt_max,
        100.0 * r.released_in_bed
    )];
    let parts: Vec<String> = r
        .balance
        .iter()
        .filter(|x| x.value != 0.0)
        .map(|x| format!("{} {:.4}", x.name, x.value / 1e6))
        .collect();
    v.push(format!(
        "  bed balance (MW, into the bed +): {}; closure {:.3e} MW",
        parts.join(", "),
        r.imbalance / 1e6
    ));
    v.push(format!(
        "  radiation of the bed surface: emitted {:.4} MW, absorbed {:.4} MW ({:.1} kW/m² \
         incident)",
        r.radiation.emitted / 1e6,
        r.radiation.absorbed / 1e6,
        r.radiation.incident / 1e3
    ));
    v
}
