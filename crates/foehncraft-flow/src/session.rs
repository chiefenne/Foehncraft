//! The stepping API (D105): a flow solver kept in memory between calls.
//!
//! A [`Session`] builds the solver of a case once (mesh, discretisation,
//! boundary arrays, the models, the multigrid) and then lets a caller
//! advance it by `n` outer iterations (steady) or `n` time steps
//! (transient), read the cell fields as plain arrays, set them from arrays,
//! and keep snapshots of the whole state in memory and go back to them.
//! Nothing is written to files. It is the doorway for the learning methods
//! of the physics-based learning assessment (2026-11-16, 2026-11-29): a
//! solver restarted from a surrogate's state ("solver as teacher"), online
//! training data, reinforcement-learning environments and warm starts.
//!
//! Models never run inside the solver: what comes from outside enters as
//! field values (this module) or as correction fields and expressions of
//! the case (D104).
//!
//! A snapshot holds what a restart file holds (D42): the fields, the
//! iteration, the pressure matrix of the last multigrid setup, the
//! hierarchies of the momentum sweeps and the old time levels with the
//! clock. Going back to a snapshot and advancing again therefore gives
//! bit-identical fields (D31), the contract the tests check.
//!
//! Scope of this first version: one mesh on one process (CPU or GPU
//! backend), steady or transient with a fixed time step, laminar or
//! turbulent, passive scalars and the energy equation, body forces,
//! porous regions, rotating frames and immersed bodies. A case with a
//! level or time-step sweep, MPI ranks, conjugate heat transfer, sprays,
//! chemistry, radiation, water walls, two-phase models, sliding or moving
//! meshes, a schedule, an analytic solution or a restart file is refused
//! with SES001 and the reason; those run through `flow.run`.

use crate::bc;
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::simplec::{Flow, Residuals, State, Target};
use crate::transient::{Clock, OldLevels, StepReport, TimeScheme, Transient};
use anyhow::Result;
use foehncraft_mesh::locate::Locator;
use foehncraft_mesh::{Geometry, Mesh};
use serde::Serialize;
use std::collections::BTreeMap;

/// The error of a case the session cannot hold (SES001).
fn unsupported(what: &str) -> anyhow::Error {
    diag::err(Diagnostic::new(
        diag::SES_UNSUPPORTED,
        format!("the stepping API (D105) does not hold {what} yet; run the case with `flow.run`"),
    ))
}

/// The error of a field that cannot be read or set (SES003).
fn field_error(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::SES_FIELD, msg))
}

/// Refuses what the session does not hold (SES001).
pub fn supported(case: &FlowCase) -> Result<()> {
    let refuse = |cond: bool, what: &str| if cond { Err(unsupported(what)) } else { Ok(()) };
    refuse(
        case.verification.levels.len() > 1,
        "a sweep over mesh levels",
    )?;
    refuse(
        !case.verification.time_steps.is_empty(),
        "a sweep over time steps",
    )?;
    refuse(
        !case.run.ranks.is_empty() || case.run.rank_count > 1,
        "a run on MPI ranks",
    )?;
    refuse(
        case.fluid_view.is_some(),
        "conjugate heat transfer (solid regions)",
    )?;
    refuse(crate::spray::parcels(case), "a spray")?;
    refuse(case.chemistry.is_some(), "chemistry")?;
    refuse(case.circuits.is_some(), "water and steam circuits")?;
    refuse(case.radiation.is_some(), "radiation")?;
    refuse(!case.vof.is_empty(), "the volume-of-fluid model")?;
    refuse(!case.two_fluid.is_empty(), "the two-fluid model")?;
    refuse(!case.sliding.is_empty(), "a sliding mesh")?;
    refuse(case.mesh_motion.is_some(), "a moving mesh")?;
    refuse(!case.schedule.is_empty(), "a schedule of settings")?;
    refuse(case.analytic.is_some(), "an analytic solution")?;
    refuse(case.run.restart.is_some(), "a start from a restart file")?;
    refuse(
        case.time.is_some_and(|t| t.adaptive),
        "an adaptive time step (give a fixed `time_step`)",
    )?;
    Ok(())
}

/// One field a session reads or sets.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct FieldInfo {
    /// Name, as `get` and `set` take it.
    pub name: String,
    /// Unit (SI).
    pub unit: &'static str,
    /// Values: one per cell.
    pub size: usize,
    /// The field can be set (cell geometry and ν_t cannot).
    pub settable: bool,
}

/// What one call of [`Session::advance`] did, per outer iteration or time
/// step.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct AdvanceRow {
    /// Outer iteration (steady) or time step (transient), counted over the
    /// whole session.
    pub n: usize,
    /// Time at the end of the step (transient).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time: Option<f64>,
    /// Momentum residuals of u, v, w (scaled, before the solve).
    pub momentum: [f64; 3],
    /// Continuity residual of the predicted fluxes.
    pub continuity: f64,
    /// The residuals of the turbulence equations, in model order.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub turbulence: Vec<f64>,
    /// The residuals of the scalars and the energy equation, in name order.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub scalars: Vec<f64>,
    /// CG iterations of the pressure solves.
    pub pressure_iterations: usize,
    /// Largest Courant number of the new level (transient).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cfl: Option<f64>,
}

impl AdvanceRow {
    fn of(r: &Residuals, n: usize, step: Option<&StepReport>) -> Self {
        Self {
            n,
            time: step.map(|s| s.time),
            momentum: r.momentum,
            continuity: r.continuity,
            turbulence: r.turbulence.residual.clone(),
            scalars: r.scalars.residual.clone(),
            pressure_iterations: r.pressure_iterations,
            cfl: step.map(|s| s.cfl),
        }
    }
}

/// A copy of the whole solver state in memory (what a restart file holds).
struct Snapshot {
    state: State,
    iteration: usize,
    amg_setups: usize,
    amg_matrix: Option<Vec<f64>>,
    multigrid: crate::restart::MultigridSeeds,
    sweep: crate::coupled::SweepState,
    transient: Option<(OldLevels, Clock)>,
    bytes: usize,
}

/// The time stepping of a transient session.
struct Stepping {
    tr: Transient,
    dt: f64,
    values: crate::unsteady::TimeValues,
}

/// A flow solver held in memory between calls (D105).
pub struct Session {
    case: FlowCase,
    pub(crate) mesh: Mesh,
    pub(crate) geo: Geometry,
    pub(crate) fl: Flow,
    stepping: Option<Stepping>,
    snapshots: BTreeMap<String, Snapshot>,
    /// Iterations or steps done since the session was opened.
    done: usize,
    /// The momentum correction of D104 set through the session (N/m³).
    momentum_correction: Option<[Vec<f64>; 3]>,
}

impl Session {
    /// Builds the solver of `case` with its start fields (SES001 for a case
    /// it does not hold). The notes of the setup go to `log`.
    pub fn open(case: &FlowCase, log: &mut dyn FnMut(&str)) -> Result<Self> {
        supported(case)?;
        let case = case.clone();
        let level = case.verification.levels.first().copied();
        let (mesh, geo, desc) = crate::case::mesh_for(&case, level)?;
        log(&format!("session mesh: {desc}"));
        Self::on_mesh(case, mesh, geo, log)
    }

    /// As [`open`](Self::open) on a mesh that was made already.
    pub(crate) fn on_mesh(
        case: FlowCase,
        mesh: Mesh,
        geo: Geometry,
        log: &mut dyn FnMut(&str),
    ) -> Result<Self> {
        crate::fluids::check(&case, &mesh)?;
        let phys = crate::case::physics(&case)?;
        let phys = crate::case::physics_on(&case, &phys, &mesh, &geo)?;
        let start_time = case.time.map_or(0.0, |t| t.start_time);
        let values = case.compiled_boundaries()?;
        let at = bc::At {
            analytic: None,
            values: &values,
            t: start_time,
            turning: &case.turning(),
            hydrostatic: crate::buoyancy::hydrostatic(&case),
        };
        let findings = bc::check(&mesh, &geo, &case.boundary, &phys, at, case.check_context());
        if let Some(f) = findings.iter().find(|f| f.level == bc::Level::Error) {
            anyhow::bail!("the boundary conditions cannot be run: {f}");
        }
        let arrays = bc::arrays(&mesh, &geo, &case.boundary, &phys, at)?;
        let mut disc = crate::simplec::discretisation(&mesh, &geo, &arrays)?;
        crate::immersed::wall_function_faces(&case, &mesh, &geo, &mut disc.0)?;
        let loc = Locator::new(&mesh, &geo);
        let reference_cell = if arrays.has_pressure() {
            None
        } else {
            let x = case.pressure.reference_point.unwrap_or_else(|| {
                let (lo, hi) = mesh.bounding_box();
                std::array::from_fn(|i| lo[i] + 1e-6 * (hi[i] - lo[i]))
            });
            Some(crate::case::locate(&loc, &geo, x))
        };
        let p0 = if reference_cell.is_some() {
            case.pressure.reference_value
        } else {
            case.initial.uniform_pressure()
        };
        let target = Target {
            device: case.run.backend.clone(),
            threads: case.run.threads,
            ptx: case.run.ptx.clone(),
            ranks: None,
        };
        let transient = case.time.is_some();
        let mut fl = if transient {
            Flow::on(
                disc,
                arrays,
                phys,
                case.solver.clone(),
                true,
                reference_cell,
                &target,
            )?
        } else {
            Flow::new(
                disc,
                arrays,
                phys,
                case.solver.clone(),
                case.initial.uniform_velocity(),
                p0,
                reference_cell,
                &target,
            )?
        };
        if let Some(src) = crate::case::momentum_source(&case, &geo, mesh.n_cells, start_time)? {
            fl.set_momentum_source(src)?;
        }
        crate::scalar::attach(&mut fl, &case, &mesh, &geo)?;
        crate::density::attach(&mut fl, &case, &mesh)?;
        crate::buoyancy::attach(&mut fl, &case)?;
        crate::porous::attach(&mut fl, &case, &mesh)?;
        crate::wedge_swirl::attach(&mut fl, &case, &mesh)?;
        crate::sources::attach(&mut fl, &case, &mesh, &geo)?;
        for d in crate::immersed::attach(&mut fl, &case, &mesh, &geo)?.0 {
            log(&format!("{}: {}", d.code, d.message));
        }
        crate::turbulence::attach(&mut fl, &case, &mesh, &geo)?;
        crate::corrections::attach(&mut fl, &case, &geo, mesh.n_cells)?;
        if let Some(notes) = crate::frame::attach(&mut fl, &case, &mesh, &geo)? {
            for l in &notes.lines {
                log(l);
            }
        }
        let start = crate::start::initial_flow(
            &case,
            &mesh,
            &geo,
            case.initial.uniform_velocity(),
            p0,
            reference_cell.is_some(),
        )?;
        match start {
            Some((u, p, _)) => fl.initialise(&u, &p)?,
            None if transient => {
                let nc = mesh.n_cells;
                let u0 = case.initial.uniform_velocity();
                let u = foehncraft_fv::disc::Soa3 {
                    x: vec![u0[0]; nc],
                    y: vec![u0[1]; nc],
                    z: vec![u0[2]; nc],
                };
                fl.initialise(&u, &vec![p0; nc])?;
            }
            None => {}
        }
        if case.initial.potential_flow {
            let it = fl.potential_flow(&mesh, &geo)?;
            log(&format!(
                "start from potential flow (D52): {it} CG iterations"
            ));
        }
        let stepping = match case.time {
            Some(t) => {
                let mut tr = Transient::new(&mut fl, t.scheme, t.start_time)?;
                let values = crate::unsteady::TimeValues::new(&case)?;
                values.update(&case, &mesh, &geo, &mut fl, t.start_time)?;
                tr.start(&mut fl)?;
                Some(Stepping {
                    tr,
                    dt: t.time_step,
                    values,
                })
            }
            None => None,
        };
        log(&format!(
            "session open: {} cells, {}, {} backend",
            mesh.n_cells,
            if transient { "transient" } else { "steady" },
            fl.device()
        ));
        Ok(Self {
            case,
            mesh,
            geo,
            fl,
            stepping,
            snapshots: BTreeMap::new(),
            done: 0,
            momentum_correction: None,
        })
    }

    /// The case the session was opened with (defaults filled in).
    pub fn case(&self) -> &FlowCase {
        &self.case
    }

    /// Number of cells.
    pub fn cells(&self) -> usize {
        self.mesh.n_cells
    }

    /// True for a transient case (`advance` takes time steps).
    pub fn transient(&self) -> bool {
        self.stepping.is_some()
    }

    /// The outer iteration (steady) or time step (transient) of the solver.
    pub fn position(&self) -> usize {
        match &self.stepping {
            Some(s) => s.tr.clock.step,
            None => self.fl.iteration(),
        }
    }

    /// The time of the current level (transient).
    pub fn time(&self) -> Option<f64> {
        self.stepping.as_ref().map(|s| s.tr.clock.time)
    }

    /// The time step of `advance` (transient).
    pub fn time_step(&self) -> Option<f64> {
        self.stepping.as_ref().map(|s| s.dt)
    }

    /// Iterations or steps done since the session was opened.
    pub fn done(&self) -> usize {
        self.done
    }

    /// Advances by `n` outer iterations (steady) or `n` time steps of size
    /// `dt` (transient; the case's `time_step` without it). Stops early
    /// with an error when the solution diverges (RUN codes); the state of
    /// the last good iteration is then back in place.
    pub fn advance(&mut self, n: usize, dt: Option<f64>) -> Result<Vec<AdvanceRow>> {
        let mut rows = Vec::with_capacity(n);
        for _ in 0..n {
            self.fl.keep_valid()?;
            let row = match self.stepping.as_mut() {
                None => match self.fl.iterate() {
                    Ok(r) => AdvanceRow::of(&r, self.fl.iteration(), None),
                    Err(e) => {
                        self.fl.rewind()?;
                        return Err(e);
                    }
                },
                Some(s) => {
                    let h = dt.unwrap_or(s.dt);
                    if !(h > 0.0 && h.is_finite()) {
                        return Err(field_error(format!("time step {h} must be > 0")));
                    }
                    let t1 = s.tr.clock.time + h;
                    s.values
                        .update(&self.case, &self.mesh, &self.geo, &mut self.fl, t1)?;
                    match s.tr.step(&mut self.fl, h) {
                        Ok(r) => AdvanceRow::of(&r.residuals, r.step, Some(&r)),
                        Err(e) => {
                            s.tr.rewind(&mut self.fl)?;
                            return Err(e);
                        }
                    }
                }
            };
            if let Some(t) = self.fl.turbulence.as_ref() {
                let _ = t.take_note();
            }
            self.done += 1;
            rows.push(row);
        }
        Ok(rows)
    }

    /// The names of the turbulence fields of the model (`k` and `omega` or
    /// `epsilon`), empty in laminar flow.
    fn turbulence_names(&self) -> Option<(&'static str, &'static str)> {
        let t = self.fl.turbulence.as_ref()?;
        let _ = t;
        let eqs = crate::turbulence::equations(self.case.turbulence.model);
        Some((
            "k",
            if eqs.get(1) == Some(&"omega") {
                "omega"
            } else {
                "epsilon"
            },
        ))
    }

    /// The fields that `get` reads and `set` sets.
    pub fn fields(&mut self) -> Result<Vec<FieldInfo>> {
        let nc = self.mesh.n_cells;
        let f = |name: &str, unit, settable| FieldInfo {
            name: name.into(),
            unit,
            size: nc,
            settable,
        };
        let mut v = vec![
            f("velocity_x", "m/s", true),
            f("velocity_y", "m/s", true),
            f("velocity_z", "m/s", true),
            f("pressure", "Pa", true),
        ];
        if let Some((k, w)) = self.turbulence_names() {
            v.push(f(k, "m²/s²", true));
            v.push(f(w, if w == "omega" { "1/s" } else { "m²/s³" }, true));
            v.push(f("nu_t", "m²/s", false));
        }
        for s in self.fl.state()?.scalars {
            v.push(f(&s.name, "-", true));
        }
        // the model-correction fields of D104
        if let Some((_, w)) = self.turbulence_names() {
            v.push(f("beta", "-", true));
            v.push(f("source_k", "m²/s³", true));
            v.push(f(
                &format!("source_{w}"),
                if w == "omega" { "1/s²" } else { "m²/s⁴" },
                true,
            ));
        }
        for c in ["x", "y", "z"] {
            v.push(f(&format!("source_momentum_{c}"), "N/m³", true));
        }
        for (g, unit) in [("x", "m"), ("y", "m"), ("z", "m"), ("volume", "m³")] {
            v.push(f(g, unit, false));
        }
        Ok(v)
    }

    /// The cell values of the fields `names` (all fields without names).
    pub fn get(&mut self, names: &[String]) -> Result<BTreeMap<String, Vec<f64>>> {
        let s = self.fl.state()?;
        let nc = self.mesh.n_cells;
        let names: Vec<String> = if names.is_empty() {
            self.fields()?.into_iter().map(|f| f.name).collect()
        } else {
            names.to_vec()
        };
        let turb = self.turbulence_names();
        let mut out = BTreeMap::new();
        for name in names {
            let v: Vec<f64> = match name.as_str() {
                "velocity_x" => s.u.x.clone(),
                "velocity_y" => s.u.y.clone(),
                "velocity_z" => s.u.z.clone(),
                "pressure" => s.p.clone(),
                "x" | "y" | "z" => {
                    let i = usize::from(name == "y") + 2 * usize::from(name == "z");
                    self.geo.cell_centroid[..nc].iter().map(|c| c[i]).collect()
                }
                "volume" => self.geo.cell_volume[..nc].to_vec(),
                n if n.starts_with("source_") || n == "beta" => self.correction(n)?,
                n => match (&s.turbulence, turb) {
                    (Some(t), Some((k, _))) if n == k => t.k.clone(),
                    (Some(t), Some((_, w))) if n == w => t.omega.clone(),
                    (Some(t), Some(_)) if n == "nu_t" => t.nu_t.clone(),
                    _ => match s.scalars.iter().find(|sc| sc.name == n) {
                        Some(sc) => sc.phi.clone(),
                        None => return Err(self.unknown(n)),
                    },
                },
            };
            out.insert(name, v);
        }
        Ok(out)
    }

    fn unknown(&mut self, name: &str) -> anyhow::Error {
        let have: Vec<String> = self
            .fields()
            .map(|v| v.into_iter().map(|f| f.name).collect())
            .unwrap_or_default();
        field_error(format!(
            "the session has no field `{name}` (it has: {})",
            have.join(", ")
        ))
    }

    /// Sets the cell values of fields (one value per cell each). A new
    /// velocity gets the face fluxes of its interpolation, as a start field
    /// does; the old time levels of a transient case stay (the set state is
    /// the new current level). Returns the names set.
    pub fn set(&mut self, fields: &BTreeMap<String, Vec<f64>>) -> Result<Vec<String>> {
        let nc = self.mesh.n_cells;
        let mut s = self.fl.state()?;
        let turb = self.turbulence_names();
        let mut velocity = false;
        let mut pressure = false;
        let mut k_set = false;
        let mut beta = None;
        let mut sk = None;
        let mut sw = None;
        let mut momentum: Option<[Vec<f64>; 3]> = None;
        for (name, v) in fields {
            if v.len() != nc {
                return Err(field_error(format!(
                    "field `{name}` has {} values; the mesh has {nc} cells",
                    v.len()
                )));
            }
            if let Some(i) = v.iter().position(|x| !x.is_finite()) {
                return Err(field_error(format!(
                    "field `{name}` has a value that is not finite in cell {i}"
                )));
            }
            match name.as_str() {
                "velocity_x" => (s.u.x.clone_from(v), velocity = true).1,
                "velocity_y" => (s.u.y.clone_from(v), velocity = true).1,
                "velocity_z" => (s.u.z.clone_from(v), velocity = true).1,
                "pressure" => (s.p.clone_from(v), pressure = true).1,
                "nu_t" | "x" | "y" | "z" | "volume" => {
                    return Err(field_error(format!("field `{name}` cannot be set")));
                }
                "beta" if turb.is_some() => {
                    if v.iter().any(|&x| x < 0.0) {
                        return Err(field_error("beta must be >= 0".into()));
                    }
                    beta = Some(v.as_slice());
                }
                "source_k" if turb.is_some() => sk = Some(v.as_slice()),
                n if turb.is_some_and(|(_, w)| n == format!("source_{w}")) => {
                    sw = Some(v.as_slice());
                }
                n if n.starts_with("source_momentum_") => {
                    let i = match &n["source_momentum_".len()..] {
                        "x" => 0,
                        "y" => 1,
                        "z" => 2,
                        _ => return Err(self.unknown(n)),
                    };
                    let m = momentum.get_or_insert_with(|| {
                        self.momentum_correction
                            .clone()
                            .unwrap_or_else(|| std::array::from_fn(|_| vec![0.0; nc]))
                    });
                    m[i].clone_from(v);
                }
                n => match (s.turbulence.as_mut(), turb) {
                    (Some(t), Some((k, _))) if n == k => {
                        if v.iter().any(|&x| x < 0.0) {
                            return Err(field_error("k must be >= 0".into()));
                        }
                        t.k.clone_from(v);
                        k_set = true;
                    }
                    (Some(t), Some((_, w))) if n == w => {
                        if v.iter().any(|&x| x <= 0.0) {
                            return Err(field_error(format!("{w} must be > 0")));
                        }
                        t.omega.clone_from(v);
                    }
                    _ => match s.scalars.iter_mut().find(|sc| sc.name == n) {
                        Some(sc) => sc.phi.clone_from(v),
                        None => return Err(self.unknown(n)),
                    },
                },
            }
        }
        // the solver's modified pressure p̂ = p + ⅔ρk of a turbulence model
        // (the static pressure in the all-speed form, stage AS8)
        let c23 = self
            .fl
            .turbulence
            .as_ref()
            .map_or(2.0 / 3.0, |t| t.modified_pressure_factor());
        if let Some(t) = s.turbulence.as_mut()
            && (pressure || k_set)
        {
            for c in 0..nc {
                t.p_modified[c] = s.p[c] + c23 * self.fl.phys.rho_at(c) * t.k[c];
            }
        }
        self.fl.load(&s)?;
        if velocity {
            self.fl.fluxes_from_velocity()?;
        }
        crate::corrections::apply(&mut self.fl, beta, sk, sw)?;
        if let Some(m) = momentum {
            // the body force of the case per cell, without its own momentum
            // correction, plus the one set here
            let mut plain = self.case.clone();
            plain.corrections.momentum = None;
            plain.corrections.file = None;
            let t = self.time().unwrap_or(0.0);
            let base = crate::case::momentum_source(&plain, &self.geo, nc, t)?;
            let total: [Vec<f64>; 3] = std::array::from_fn(|i| {
                m[i].iter()
                    .enumerate()
                    .map(|(c, x)| x + base.as_ref().map_or(0.0, |b| b[i][c]))
                    .collect()
            });
            self.fl.set_momentum_source(total)?;
            self.momentum_correction = Some(m);
        }
        Ok(fields.keys().cloned().collect())
    }

    /// The correction field `name` of D104 per cell (β = 1 and sources 0
    /// where none is set).
    fn correction(&mut self, name: &str) -> Result<Vec<f64>> {
        let nc = self.mesh.n_cells;
        if let Some(c) = name.strip_prefix("source_momentum_") {
            let i = match c {
                "x" => 0,
                "y" => 1,
                "z" => 2,
                _ => return Err(self.unknown(name)),
            };
            if let Some(m) = &self.momentum_correction {
                return Ok(m[i].clone());
            }
            return Ok(crate::corrections::fields(&self.case, &self.geo, nc)?
                .momentum
                .map_or_else(|| vec![0.0; nc], |m| m[i].clone()));
        }
        let Some((_, w)) = self.turbulence_names() else {
            return Err(self.unknown(name));
        };
        let (dev, t) = self.fl.device_and_turbulence();
        let Some(t) = t else {
            return Err(field_error(format!("the session has no field `{name}`")));
        };
        let v = if name == "beta" {
            t.production_multiplier(dev)?
        } else if name == "source_k" {
            t.added_sources(dev)?.0
        } else if name == format!("source_{w}") {
            t.added_sources(dev)?.1
        } else {
            return Err(self.unknown(name));
        };
        Ok(v.unwrap_or_else(|| vec![if name == "beta" { 1.0 } else { 0.0 }; nc]))
    }

    /// Keeps a copy of the whole state in memory as `name` (replacing one
    /// of that name). Returns its size in bytes.
    pub fn snapshot(&mut self, name: &str) -> Result<usize> {
        let state = self.fl.state()?;
        let transient = match &self.stepping {
            Some(s) => Some((s.tr.old_levels(&mut self.fl)?, s.tr.clock)),
            None => None,
        };
        let nc = self.mesh.n_cells;
        let nf = self.fl.disc.n_faces;
        let bytes = 8 * (nc * 4 + nf * 2 + 9 * nc + 4 * nc)
            + transient.as_ref().map_or(0, |(o, _)| o.bytes())
            + 8 * self.fl.setup_matrix()?.map_or(0, Vec::len);
        let multigrid = self.fl.multigrid_seeds();
        let bytes = bytes + multigrid.bytes();
        self.snapshots.insert(
            name.to_string(),
            Snapshot {
                state,
                iteration: self.fl.iteration(),
                amg_setups: self.fl.amg_setups,
                amg_matrix: self.fl.setup_matrix()?.cloned(),
                multigrid,
                sweep: self.fl.sweep.clone(),
                transient,
                bytes,
            },
        );
        Ok(bytes)
    }

    /// Puts the state of snapshot `name` back (SES004 when there is none);
    /// advancing from it again gives bit-identical fields.
    pub fn restore(&mut self, name: &str) -> Result<()> {
        let Some(s) = self.snapshots.get(name) else {
            let have: Vec<&str> = self.snapshots.keys().map(String::as_str).collect();
            return Err(diag::err(Diagnostic::new(
                diag::SES_SNAPSHOT,
                format!(
                    "the session has no snapshot `{name}` (it has: {})",
                    if have.is_empty() {
                        "none".to_string()
                    } else {
                        have.join(", ")
                    }
                ),
            )));
        };
        // the refresh plans before any hierarchy is replayed (D498)
        self.fl.restore_multigrid_seeds(&s.multigrid)?;
        self.fl.load(&s.state)?;
        self.fl.iteration = s.iteration;
        match &s.amg_matrix {
            Some(m) => self.fl.restore_amg(m, s.amg_setups)?,
            None => {
                self.fl.set_setup_matrix(None);
                self.fl.amg_setups = s.amg_setups;
            }
        }
        if self.case.solver.algorithm(self.transient()) == crate::simplec::Algorithm::Coupled
            && self.case.solver.coupled.momentum_sweep == crate::coupled::MomentumSweep::Multigrid
        {
            self.fl.restore_sweep(&s.sweep)?;
        }
        if let (Some(st), Some((levels, clock))) = (self.stepping.as_mut(), &s.transient) {
            st.tr.restore(&mut self.fl, levels, *clock)?;
            st.values
                .update(&self.case, &self.mesh, &self.geo, &mut self.fl, clock.time)?;
        }
        Ok(())
    }

    /// Drops snapshot `name`; true when it existed.
    pub fn drop_snapshot(&mut self, name: &str) -> bool {
        self.snapshots.remove(name).is_some()
    }

    /// The snapshots: name, position (iteration or step) and bytes.
    pub fn snapshots(&self) -> Vec<(String, usize, usize)> {
        self.snapshots
            .iter()
            .map(|(n, s)| {
                let pos = s.transient.as_ref().map_or(s.iteration, |(_, c)| c.step);
                (n.clone(), pos, s.bytes)
            })
            .collect()
    }

    /// The time scheme of a transient session.
    pub fn scheme(&self) -> Option<TimeScheme> {
        self.stepping.as_ref().map(|s| s.tr.scheme)
    }
}
