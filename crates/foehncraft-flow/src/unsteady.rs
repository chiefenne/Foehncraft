//! The transient `foehn flow` case (a case file with a `[time]` table):
//! the time loop with PISO ([`crate::transient`]), the adaptive time step,
//! restart files (D42), control files and re-reading the case file (D40),
//! probes, force histories and field series (D43), and the transient
//! verification: order sweeps in space (levels) and time (time steps)
//! against the Taylor–Green vortex, and the cylinder benchmark of Schäfer &
//! Turek (1996).
//!
//! Output in addition to the steady one: `history.csv` (per step: time, Δt,
//! Courant number, residuals, outer and CG iterations), `forces.csv` (force
//! per wall and the coefficients), `probes.csv`, `fields_<step>.vtkhdf`,
//! `restart.h5`.

use crate::analytic::Benchmark;
use crate::balance::{self, BalanceAction, BalanceSummary, Ledger};
use crate::bc::{self, BoundaryCondition, InletProfile, Level, boundary_extent, inlet_velocity};
use crate::case::{
    ErrorNorms, FlowCase, FlowReport, Log, Solve, boundary_summaries, dimension, error_norms,
    locate, mesh_for, write_fields, write_outputs,
};
use crate::control::Control;
use crate::engine::Steer;
use crate::monitor::{self, History, Probes};
use crate::plot::{self, Series};
use crate::restart::{self, Restart};
use crate::simplec::{self, Flow, Solution, Target};
use crate::transient::{ErrorControl, StepReport, TimeScheme, Transient};
use foehncraft_core::exact::ExactSumIter as _;

/// Times of an output schedule in simulated time (D66): the multiples of
/// `interval` and the listed `times`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Schedule<'a> {
    pub interval: Option<f64>,
    pub times: &'a [f64],
}

impl Schedule<'_> {
    /// The first scheduled time later than t + tol.
    pub fn next(&self, t: f64, tol: f64) -> Option<f64> {
        let a = self.interval.map(|i| (((t + tol) / i).floor() + 1.0) * i);
        self.times
            .iter()
            .copied()
            .filter(|&x| x > t + tol)
            .chain(a)
            .reduce(f64::min)
    }

    /// Whether a scheduled time lies in (t0, t1], to within tol.
    pub fn fired(&self, t0: f64, t1: f64, tol: f64) -> bool {
        self.next(t0, tol).is_some_and(|x| x <= t1 + tol)
    }

    /// Scheduled times in (t0, t1] (for the estimate of the output).
    pub fn count(&self, t0: f64, t1: f64) -> usize {
        let a = self.interval.map_or(0, |i| {
            ((t1 / i).floor() - (t0 / i).floor()).max(0.0) as usize
        });
        a + self.times.iter().filter(|&&x| x > t0 && x <= t1).count()
    }
}

/// The schedules of fields, monitors and restart files in simulated time.
pub(crate) fn schedules(case: &FlowCase) -> [Schedule<'_>; 3] {
    let (o, r) = (&case.output, &case.run);
    [
        Schedule {
            interval: o.fields_interval,
            times: &o.fields_times,
        },
        Schedule {
            interval: o.monitor_interval,
            times: &[],
        },
        Schedule {
            interval: r.restart_interval,
            times: &r.restart_times,
        },
    ]
}

/// Numbered field files and restart files that the schedules in simulated
/// time ask for over a run of `steps` steps of `dt` (the estimate, D81).
pub(crate) fn scheduled_outputs(case: &FlowCase, steps: usize, dt: f64) -> (usize, usize) {
    let Some(t) = case.time else {
        return (0, 0);
    };
    let (t0, t1) = (
        t.start_time,
        t.end_time.unwrap_or(t.start_time + steps as f64 * dt),
    );
    let numbered = Schedule {
        interval: None,
        times: &case.run.restart_times,
    };
    (schedules(case)[0].count(t0, t1), numbered.count(t0, t1))
}

/// Repetitions of one step at most when its error estimate exceeds the
/// tolerance (D65); the last try is kept.
const MAX_REJECTIONS: usize = 8;
use anyhow::{Context, Result, bail};
use foehncraft_fv::disc::Soa3;
use foehncraft_mesh::geometry::norm;
use foehncraft_mesh::locate::Locator;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

/// Summary of a transient run.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct TransientSummary {
    /// Time integration.
    pub scheme: String,
    /// Time steps done in this run.
    pub steps: usize,
    /// Step number at the end (with a restart: counted from the start of
    /// the first run).
    pub last_step: usize,
    /// Time at the end (s).
    pub time: f64,
    /// Smallest and largest time step (s).
    pub dt_min: f64,
    /// See `dt_min`.
    pub dt_max: f64,
    /// Largest Courant number.
    pub cfl_max: f64,
    /// Mean outer iterations per step.
    pub outer_mean: f64,
    /// Mean CG iterations per step.
    pub cg_mean: f64,
    /// Steps repeated with a shorter Δt because their time-integration
    /// error exceeded the tolerance (D65).
    #[serde(default)]
    pub rejected: usize,
    /// Restart file the run continued from.
    pub restart_from: Option<String>,
    /// Ended by `.stop`.
    pub stopped: bool,
    /// Nanoseconds per cell and time step.
    pub ns_per_cell_step: f64,
    /// The energy equation (stage 7d6): the largest relative heat
    /// imbalance of a step (|imbalance| over the largest heat flow, the
    /// `relative` column of `heat.csv`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat_relative_max: Option<f64>,
    /// The thermal acceleration of the solids (D213).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub acceleration: Option<crate::acceleration::AccelerationSummary>,
    /// The cycle-averaged coupling loop of a periodic conjugate case
    /// (D204).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cycle_coupling: Option<crate::cycle::CycleSummary>,
    /// The frozen-flow march of a transient conjugate case (D118).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub frozen_flow: Option<crate::frozen::FrozenSummary>,
    /// The deforming mesh (D91, stage MS0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_motion: Option<crate::motion::MotionSummary>,
}

/// The heat balance of one time step (stage 7d6): the balance of the
/// energy equation and the heat flow through each interface and each
/// heated or cooled wall of a conjugate case (W, into the fluid or the
/// solid, the order of `heat.csv`).
#[derive(Debug, Clone, Serialize)]
struct StepHeat {
    #[serde(flatten)]
    balance: crate::scalar::EnergyBalance,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    interfaces: Vec<f64>,
}

/// The absolute pressure (Pa) that the pressure of the state counts from,
/// per cell: p₀ of the low-Mach form (of the closed region the cell lies
/// in), else the operating pressure.
fn pressure_base<'a>(case: &FlowCase, fl: &'a Flow) -> impl Fn(usize) -> f64 + 'a {
    let whole = match fl.density.as_deref() {
        Some(d) if d.is_compressible() => d.operating_pressure() - d.stiffness(),
        Some(d) => d.p0,
        None => case.fluid.conditions().pressure,
    };
    move |c| {
        (fl.density.as_deref())
            .and_then(|d| d.part_levels(c))
            .map_or(whole, |p| p[0])
    }
}

/// Whether the density follows the temperature at a thermodynamic pressure
/// per closed region (the low-Mach form).
fn low_mach(fl: &Flow) -> bool {
    (fl.density.as_deref()).is_some_and(|d| !d.is_compressible())
}

/// Time-dependent boundary faces: boundary index and the face.
struct AnalyticFaces {
    faces: Vec<(usize, usize)>,
    ub: [Vec<f64>; 3],
}

impl AnalyticFaces {
    fn new(case: &FlowCase, mesh: &foehncraft_mesh::Mesh, ub: &[Vec<f64>; 3]) -> Self {
        let ni = mesh.n_interior_faces();
        let mut faces = Vec::new();
        for p in &mesh.boundaries {
            if let Some(BoundaryCondition::VelocityInlet {
                profile: Some(InletProfile::Analytic),
                ..
            }) = case.boundary.get(&p.name)
            {
                faces.extend(p.range().map(|f| (f - ni, f)));
            }
        }
        Self {
            faces,
            ub: ub.clone(),
        }
    }

    /// Sets the analytic velocity of time `t` on the faces.
    fn update(
        &mut self,
        case: &FlowCase,
        mesh: &foehncraft_mesh::Mesh,
        geo: &foehncraft_mesh::Geometry,
        fl: &mut Flow,
        t: f64,
    ) -> Result<()> {
        let Some(a) = case.analytic_at(t) else {
            return Ok(());
        };
        if self.faces.is_empty() || !a.is_transient() {
            return Ok(());
        }
        for p in &mesh.boundaries {
            let Some(b) = case.boundary.get(&p.name) else {
                continue;
            };
            let ext = boundary_extent(mesh, p);
            for f in p.range() {
                if let Some((fb, _)) = self.faces.iter().find(|x| x.1 == f) {
                    let at = bc::At::numbers(Some(&a));
                    let v = inlet_velocity(b, None, geo, f, at, &ext).unwrap_or([0.0; 3]);
                    for (ub, vi) in self.ub.iter_mut().zip(v) {
                        ub[*fb] = vi;
                    }
                }
            }
        }
        fl.set_boundary_velocity(&self.ub)
    }
}

/// Boundary values and the body force that depend on t (D53): evaluated
/// on the host at the new time level before each step and uploaded.
pub(crate) struct TimeValues {
    values: bc::Compiled,
    boundary: bool,
    source: bool,
}

impl TimeValues {
    pub(crate) fn new(case: &FlowCase) -> Result<Self> {
        let values = case.compiled_boundaries()?;
        let (source, boundary) = crate::case::time_dependent(case, &values)?;
        Ok(Self {
            values,
            boundary,
            source,
        })
    }

    /// The values of time `t` on the faces and in the cells.
    pub(crate) fn update(
        &self,
        case: &FlowCase,
        mesh: &foehncraft_mesh::Mesh,
        geo: &foehncraft_mesh::Geometry,
        fl: &mut Flow,
        t: f64,
    ) -> Result<()> {
        if self.boundary {
            let a = case.analytic_at(t);
            let arr = bc::arrays(
                mesh,
                geo,
                &case.boundary,
                &fl.phys,
                bc::At {
                    analytic: a.as_ref(),
                    values: &self.values,
                    t,
                    turning: &case.turning(),
                    hydrostatic: crate::buoyancy::hydrostatic(case),
                },
            )?;
            fl.set_boundary_velocity(&arr.ub)?;
            fl.set_boundary_pressure(&arr.pset)?;
        }
        if self.source
            && let Some(src) = crate::case::momentum_source(case, geo, mesh.n_cells, t)?
        {
            fl.set_momentum_source(src)?;
        }
        // the volume sources whose values depend on t (BFB-4a)
        crate::sources::set_time(fl, t)?;
        Ok(())
    }
}

/// A run of the transient sweep: a refinement level and a time step.
#[derive(Debug, Clone, Copy)]
struct RunSpec {
    level: Option<u32>,
    dt: f64,
}

/// The result of one run that the sweeps need.
struct RunOut {
    solve: Solve,
    /// The start values of the regions and parts (D238).
    start_values: Vec<crate::start::StartValue>,
    u: Soa3,
    /// Final scalar fields, in the order of the case's scalar sections
    /// (on the full mesh in a conjugate case).
    scalars: Vec<Vec<f64>>,
    /// The cell volumes of `scalars`.
    scalar_volume: Vec<f64>,
    volume: Vec<f64>,
    stopped: bool,
}

/// What a run carries from the mesh of one epoch of a motion bundle to
/// the mesh of the next (engine stage EN1). The run is a chain of
/// segments, one per epoch mesh: a segment ends when a step lands on the
/// event that ends its epoch and leaves its state here ([`Left`]); the
/// hand-over puts the state onto the next mesh ([`Resume`]) and the next
/// segment starts from it as from a restart file, with the files, sums
/// and ledgers of the run going on.
#[derive(Default)]
struct Carry {
    /// The state at an event, on the mesh the run leaves.
    left: Option<Left>,
    /// The state on the mesh of the next epoch.
    resume: Option<Resume>,
    /// The sums of the run so far.
    acc: Option<Acc>,
    /// The hand-overs of the run.
    events: Vec<crate::handover::EventRecord>,
}

/// A segment at its event: the state of the run in the order of the
/// whole mesh, and the mesh it is on.
struct Left {
    restart: Restart,
    deform: crate::motion::Deforming,
    /// The thermodynamic pressure of a closed volume (Pa).
    p0: Option<f64>,
}

/// The state of a run on the mesh of the epoch it enters.
struct Resume {
    /// The state from [`crate::handover::hand_over`].
    restart: Restart,
    /// The epoch of the mesh.
    epoch: usize,
    /// The grid of the step that ended at the event on this mesh (for the
    /// flux repair), and the length of that step.
    grid: Option<crate::motion::Grid>,
    repair_dt: f64,
    /// What the fluxes are repaired to, in the order of the whole mesh.
    target: crate::handover::RepairTarget,
    record: crate::handover::EventRecord,
}

/// The sums of a run over the segments before.
struct Acc {
    case: FlowCase,
    sched: crate::schedule::Runner,
    dt: f64,
    setups_past: (usize, usize),
    setup: f64,
    secs: f64,
    dt_range: (f64, f64),
    cfl_max: f64,
    sums: (usize, usize, usize),
    rejected: usize,
    gcl_worst: f64,
    motion_secs: f64,
    first_cfl: Option<f64>,
    heat_run: balance::AccountSum,
    heat_t_prev: f64,
    heat_relative_max: Option<f64>,
    ledger: Ledger,
    last_balance: Option<balance::Balance>,
    balance_warned: bool,
    start_values: Vec<crate::start::StartValue>,
    restart_from: Option<String>,
    volume_ratio: (f64, f64),
    last_rep: StepReport,
    /// The mass of a variable density at the start of the run (kg).
    mass_start: Option<f64>,
}

/// Runs a transient case; `log` receives progress lines, `steer` carries
/// the requests, limits and run record (crate::engine).
pub fn run(
    case: &FlowCase,
    name: &str,
    out: &Path,
    steer: &mut Steer,
    log: impl FnMut(&str),
) -> Result<FlowReport> {
    let t0 = Instant::now();
    std::fs::create_dir_all(out)?;
    let control = Control::new(out)?;
    let mut log = log;
    let mut lg = Log::new(&mut log, case.log.style);
    let time = case.time.context("a transient case needs a [time] table")?;
    let v = &case.verification;
    let specs: Vec<RunSpec> = if !v.time_steps.is_empty() {
        let level = v.levels.first().copied();
        v.time_steps
            .iter()
            .map(|&dt| RunSpec { level, dt })
            .collect()
    } else if v.levels.is_empty() {
        vec![RunSpec {
            level: None,
            dt: time.time_step,
        }]
    } else {
        v.levels
            .iter()
            .map(|&l| RunSpec {
                level: Some(l),
                dt: time.time_step,
            })
            .collect()
    };
    if specs.len() > 1 && case.run.restart.is_some() {
        bail!("[run] restart continues a single run, not a sweep over levels or time steps");
    }
    let analytic = case.analytic_at(time.start_time);
    let reynolds = case.reynolds();
    let mut rep = FlowReport {
        name: name.into(),
        reynolds,
        findings: Vec::new(),
        solves: Vec::new(),
        orders: Vec::new(),
        time_orders: Vec::new(),
        scalar_orders: Vec::new(),
        uncertainty: Vec::new(),
        uncertainty_of: "",
        stopped: false,
        stop: None,
        warnings: Vec::new(),
        failures: Vec::new(),
        seconds: 0.0,
        pressure_values: case.pressure_frame.as_ref().map(|f| f.json()),
        start_values: Vec::new(),
        layer_height: None,
    };
    std::fs::write(out.join("case.resolved.toml"), case.resolved_toml()?)?;
    if !case.run.ranks.is_empty() {
        crate::ranks::supported(case)?;
    }
    if steer.ranks.is_some() {
        crate::ranks::supported_run(case)?;
        anyhow::ensure!(
            specs.len() == 1,
            "a sweep over time steps does not run on ranks yet (MPI step W7)"
        );
    }
    let mut outs: Vec<RunOut> = Vec::new();
    let last = specs.len() - 1;
    for (ri, spec) in specs.iter().enumerate() {
        let (mesh, geo, desc) = mesh_for(case, spec.level)?;
        // conjugate heat transfer (stage 7d6): the flow runs on the fluid
        // view, the energy equation on the full mesh
        let (view_case, mesh, geo) = crate::cht::view(case, mesh, geo)?;
        let case = &view_case;
        let parts = crate::fluids::check(case, &mesh)?;
        let values = case.compiled_boundaries()?;
        let phys_on = crate::case::physics_on(case, &crate::case::physics(case)?, &mesh, &geo)?;
        let mut findings = bc::check(
            &mesh,
            &geo,
            &case.boundary,
            &phys_on,
            bc::At {
                analytic: analytic.as_ref(),
                values: &values,
                t: case.time.map_or(0.0, |t| t.start_time),
                turning: &case.turning(),
                hydrostatic: crate::buoyancy::hydrostatic(case),
            },
            case.check_context(),
        );
        findings.extend(crate::turbulence::setup_findings(case));
        findings.extend(crate::energy::setup_findings(case));
        findings.extend(crate::pressure_values::setup_findings(case));
        findings.extend(crate::buoyancy::setup_findings(case, &mesh, &geo));
        steer.set_cells(mesh.n_cells, usize::from(case.run.backend != "cpu"));
        if ri == 0 {
            rep.findings = findings.clone();
            lg.frame(&crate::logblocks::banner(steer.build.as_ref(), case));
            lg.line(&crate::logcols::layout_line());
            for n in std::mem::take(&mut steer.notes) {
                lg.note(&n);
            }
        }
        if findings.iter().any(|f| f.level == Level::Error) {
            let msg: Vec<String> = findings
                .iter()
                .filter(|f| f.level == Level::Error)
                .map(|f| f.to_string())
                .collect();
            lg.line("");
            for f in &findings {
                lg.line(&crate::case::finding_line(f));
            }
            std::fs::write(out.join("flow.log"), &lg.text)?;
            bail!(
                "the boundary conditions cannot be run:\n  {}",
                msg.join("\n  ")
            );
        }
        let (quality, _) = foehncraft_mesh::quality::QualityReport::compute(&mesh, &geo);
        if ri == 0 {
            let t = case.time.unwrap_or_default();
            let steps = t.steps.unwrap_or_else(|| {
                t.end_time
                    .map_or(0, |e| ((e - t.start_time) / spec.dt).ceil() as usize)
            });
            if specs.len() == 1 {
                lg.frame(&files_frame(case, &mesh, &desc, out, spec.dt));
            }
            lg.frame(&crate::logblocks::control_transient(case, spec.dt, steps));
        }
        lg.frame(&crate::logblocks::mesh(&quality, &desc));
        if ri == 0 {
            lg.frame(&crate::logblocks::fluid(case));
            lg.frame(&crate::logblocks::solution(case, true));
            lg.frame(&crate::logblocks::boundaries(case, &quality));
            if let Some(f) = crate::logblocks::limitations(case) {
                lg.frame(&f);
            }
            let mut any = false;
            for n in crate::logblocks::notes(case)
                .into_iter()
                .chain(crate::fluids::notes(&parts))
                .chain(
                    crate::seals::bundle(case)?
                        .iter()
                        .flat_map(crate::seals::describe),
                )
            {
                if !any {
                    lg.line("");
                    any = true;
                }
                lg.line(&n);
            }
            for f in &findings {
                if !any {
                    lg.line("");
                    any = true;
                }
                lg.line(&crate::case::finding_line(f));
            }
        }
        if specs.len() > 1 && ri == last {
            lg.frame(&files_frame(case, &mesh, &desc, out, spec.dt));
        }
        let label = if specs.len() > 1 {
            format!("{desc}, Δt = {:e} s", spec.dt)
        } else {
            desc.clone()
        };
        // one segment per epoch mesh of a motion bundle (engine stage
        // EN1): a single one without events
        let mut carry = Carry::default();
        let mut epoch_mesh: Option<(foehncraft_mesh::Mesh, foehncraft_mesh::Geometry)> = None;
        let r = loop {
            let (m, g) = match &epoch_mesh {
                Some((m, g)) => (m, g),
                None => (&mesh, &geo),
            };
            let done = run_one(
                case,
                name,
                out,
                &mut lg,
                &control,
                steer,
                &mut rep.warnings,
                m,
                g,
                &label,
                spec.dt,
                ri == last,
                specs.len() == 1,
                &mut carry,
            )?;
            match done {
                Some(r) => break r,
                None => epoch_mesh = Some(next_epoch(case, &mut carry, &mut lg)?),
            }
        };
        rep.stopped |= r.stopped;
        if rep.start_values.is_empty() {
            rep.start_values = r.start_values.clone();
        }
        outs.push(r);
        if rep.stopped {
            rep.stop = steer.stop.clone();
            break;
        }
    }
    // sweeps
    let v = &case.verification;
    if !v.time_steps.is_empty() && outs.len() == specs.len() {
        // differences of successive solutions on one mesh
        let diffs: Vec<f64> = outs
            .windows(2)
            .map(|w| {
                let (a, b) = (&w[0], &w[1]);
                let (mut e2, mut vol) = (0.0, 0.0);
                for c in 0..a.volume.len() {
                    let d = [
                        a.u.x[c] - b.u.x[c],
                        a.u.y[c] - b.u.y[c],
                        a.u.z[c] - b.u.z[c],
                    ];
                    e2 += (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) * a.volume[c];
                    vol += a.volume[c];
                }
                (e2 / vol).sqrt()
            })
            .collect();
        let dts = &v.time_steps;
        // the scalars: the same differences of successive solutions
        for (k, sm) in outs[0].solve.scalars.iter().enumerate() {
            let d: Vec<f64> = outs
                .windows(2)
                .map(|w| {
                    let (a, b) = (&w[0], &w[1]);
                    let (mut e2, mut vol) = (0.0, 0.0);
                    for c in 0..a.scalar_volume.len() {
                        let x = a.scalars[k][c] - b.scalars[k][c];
                        e2 += x * x * a.scalar_volume[c];
                        vol += a.scalar_volume[c];
                    }
                    (e2 / vol).sqrt()
                })
                .collect();
            let o: Vec<f64> = d
                .windows(2)
                .enumerate()
                .map(|(i, d)| (d[0] / d[1]).ln() / (dts[i] / dts[i + 1]).ln())
                .collect();
            lg.note(&format!(
                "time sweep: scalar {}: observed time orders {o:.3?}",
                sm.name
            ));
            if let (Some([lo, hi]), Some(&last)) = (v.scalar_order, o.last())
                && !(lo..=hi).contains(&last)
            {
                rep.failures.push(format!(
                    "scalar {}: observed time order {last:.3} on the smallest steps, outside [{lo}, {hi}]",
                    sm.name
                ));
            }
            rep.scalar_orders.push((format!("{} (time)", sm.name), o));
        }
        // a fluid at rest (the conduction of a conjugate case) gives no
        // velocity differences and no order of them
        if diffs.iter().any(|&d| d > 0.0) {
            rep.time_orders = diffs
                .windows(2)
                .enumerate()
                .map(|(i, d)| (d[0] / d[1]).ln() / (dts[i] / dts[i + 1]).ln())
                .collect();
            lg.note(&format!(
                "time sweep: differences of successive solutions [{}], observed time orders {:.3?}",
                diffs
                    .iter()
                    .map(|d| format!("{d:.3e}"))
                    .collect::<Vec<_>>()
                    .join(", "),
                rep.time_orders
            ));
            if let (Some([lo, hi]), Some(&o)) = (v.expected_time_order, rep.time_orders.last())
                && !(lo..=hi).contains(&o)
            {
                rep.failures.push(format!(
                    "observed time order {o:.3} on the smallest steps, outside [{lo}, {hi}]"
                ));
            }
            let pts: Vec<(f64, f64)> = dts[1..]
                .iter()
                .copied()
                .zip(diffs.iter().copied())
                .collect();
            let slope: Vec<(f64, f64)> = match (pts.first(), pts.last()) {
                (Some(&a), Some(&b)) => vec![(a.0, b.1 * (a.0 / b.0).powi(2)), b],
                _ => Vec::new(),
            };
            std::fs::write(
                out.join("time_convergence.svg"),
                plot::chart(
                    &format!("{name}: change of the solution over the time step"),
                    "Δt (s)",
                    "‖u(Δt) − u(2Δt)‖ (m/s)",
                    &[
                        Series {
                            label: "Foehncraft",
                            points: &pts,
                            markers: true,
                        },
                        Series {
                            label: "slope 2",
                            points: &slope,
                            markers: false,
                        },
                    ],
                    true,
                    true,
                ),
            )?;
        }
    }
    if specs.len() >= 3 && outs.len() == specs.len() {
        let js: Vec<serde_json::Value> = outs
            .iter()
            .map(|o| serde_json::to_value(&o.solve).unwrap_or_default())
            .collect();
        let (sizes, of): (Vec<f64>, &'static str) = if v.time_steps.is_empty() {
            let d = f64::from(dimension(case));
            (
                outs.iter()
                    .map(|o| (o.solve.cells as f64).powf(-1.0 / d))
                    .collect(),
                "meshes",
            )
        } else {
            (specs.iter().map(|s| s.dt).collect(), "time steps")
        };
        rep.uncertainty = crate::uncertainty::sweep(&js, &sizes);
        rep.uncertainty_of = of;
    }
    // the velocity against [analytic] (the scalars are checked below)
    if v.levels.len() >= 2
        && v.time_steps.is_empty()
        && outs.len() == specs.len()
        && outs.iter().all(|o| o.solve.errors.is_some())
    {
        let e: Vec<&ErrorNorms> = outs
            .iter()
            .filter_map(|s| s.solve.errors.as_ref())
            .collect();
        rep.orders = e
            .windows(2)
            .map(|w| (w[0].l2 / w[1].l2).ln() / (w[0].h / w[1].h).ln())
            .collect();
        lg.note(&format!("observed orders in space {:.3?}", rep.orders));
        if let (Some([lo, hi]), Some(&o)) = (v.expected_order, rep.orders.last())
            && !(lo..=hi).contains(&o)
        {
            rep.failures.push(format!(
                "observed order {o:.3} on the finest pair, outside [{lo}, {hi}]"
            ));
        }
        let pts: Vec<(f64, f64)> = e.iter().map(|e| (e.h, e.l2)).collect();
        let slope: Vec<(f64, f64)> = match (pts.first(), pts.last()) {
            (Some(&a), Some(&b)) => vec![(a.0, b.1 * (a.0 / b.0).powi(2)), b],
            _ => Vec::new(),
        };
        std::fs::write(
            out.join("convergence.svg"),
            plot::chart(
                &format!("{name}: velocity error over mesh size"),
                "h (m)",
                "L2 error / U",
                &[
                    Series {
                        label: "Foehncraft",
                        points: &pts,
                        markers: true,
                    },
                    Series {
                        label: "slope 2",
                        points: &slope,
                        markers: false,
                    },
                ],
                true,
                true,
            ),
        )?;
    }
    for o in &outs {
        let s = &o.solve;
        if let (Some(max), Some(e)) = (v.max_error, &s.errors)
            && e.l2 > max
        {
            rep.failures.push(format!(
                "{}: relative L2 velocity error {:.3e} above {max:e}",
                s.mesh, e.l2
            ));
        }
        if s.mass_imbalance.abs() > 1e-6 {
            rep.failures.push(format!(
                "{}: net mass flow out of the domain {:.2e} of the largest boundary flow",
                s.mesh, s.mass_imbalance
            ));
        }
        if let Some(f) = s.chemistry.as_ref().and_then(|c| c.failure()) {
            rep.failures.push(format!("{}: {f}", s.mesh));
        }
        if let (Some(tol), Some(r)) = (v.reference_tolerance, &s.reference)
            && r.u_max_dev.max(r.v_max_dev) > tol
        {
            rep.failures.push(format!(
                "{}: deviation from {} of {:.4} above {tol}",
                s.mesh,
                r.reference,
                r.u_max_dev.max(r.v_max_dev)
            ));
        }
        if let (Some(tol), Some(b)) = (v.benchmark_tolerance, &s.benchmark)
            && b.max_deviation() > tol
        {
            rep.failures.push(format!(
                "{}: largest distance from the {} ranges {:.4} above {tol}",
                s.mesh,
                b.benchmark,
                b.max_deviation()
            ));
        }
        if v.benchmark == Some(Benchmark::SchaferTurek2d2) && s.benchmark.is_none() && !o.stopped {
            rep.failures.push(format!(
                "{}: fewer than two full periods of the lift in the evaluation window",
                s.mesh
            ));
        }
    }
    rep.solves = outs.into_iter().map(|o| o.solve).collect();
    // the scalars with an exact solution: the largest error, the orders
    // of a sweep over levels (those of a time sweep are above)
    let levels = if v.time_steps.is_empty() {
        v.levels.len()
    } else {
        0
    };
    crate::scalar::check_sweep(&mut rep, v, levels, &mut |l| lg.line(l));
    if !case.run.ranks.is_empty() {
        lg.line("");
        let failures = crate::ranks::report(case, out, &mut |l| lg.line(l))?;
        rep.failures.extend(failures);
    }
    rep.seconds = t0.elapsed().as_secs_f64();
    crate::case::end_frames(&mut lg, &rep);
    lg.sync(&mut steer.record);
    steer.record.flush();
    std::fs::write(out.join("flow.log"), &lg.text)?;
    std::fs::write(out.join("flow.json"), serde_json::to_string_pretty(&rep)?)?;
    std::fs::write(out.join("flow.md"), rep.to_markdown())?;
    Ok(rep)
}

/// The files of a transient run: the inputs, the output directory and what
/// will be written there with its estimated size.
fn files_frame(
    case: &FlowCase,
    mesh: &foehncraft_mesh::Mesh,
    desc: &str,
    out: &std::path::Path,
    dt: f64,
) -> crate::console::Frame {
    use crate::console::size;
    let t = case.time.unwrap_or_default();
    let steps = t.steps.unwrap_or_else(|| {
        t.end_time
            .map_or(0, |e| ((e - t.start_time) / dt).ceil() as usize)
    });
    let nc = mesh.n_cells;
    let o = &case.output;
    let mut f = crate::logblocks::files(case, desc, out);
    f.push_rule();
    f.push_kv(
        "history.csv",
        format!(
            "{} rows, about {}",
            steps / o.history_every + 1,
            size(steps / o.history_every * 120)
        ),
    );
    let walls = case
        .boundary
        .values()
        .filter(|b| matches!(b, BoundaryCondition::Wall { .. }))
        .count();
    if walls > 0 || o.coefficients.is_some() {
        f.push_kv(
            "forces.csv",
            format!(
                "{} rows (every {} steps), forces on {walls} wall(s){}",
                steps / o.monitor_every + 1,
                o.monitor_every,
                if o.coefficients.is_some() {
                    " and the force coefficients"
                } else {
                    ""
                }
            ),
        );
    }
    if let Some(l) = crate::monitors::output_line(case, steps) {
        f.push_kv("monitors.csv", l);
    }
    if !o.probes.is_empty() {
        f.push_kv(
            "probes.csv",
            format!(
                "{} probe(s), {} rows",
                o.probes.len(),
                steps / o.monitor_every + 1
            ),
        );
    }
    let bytes = nc * (8 * 6) + mesh.face_nodes.len() * 8 + mesh.points.len() * 24;
    if o.vtkhdf {
        let series = steps.checked_div(o.fields_every).unwrap_or(0)
            + o.fields_at.len()
            + scheduled_outputs(case, steps, dt).0;
        f.push_kv(
            "fields.vtkhdf (final)",
            format!(
                "about {} each{}",
                size(bytes),
                if series > 0 {
                    format!(", and {series} fields_<step>.vtkhdf")
                } else {
                    String::new()
                }
            ),
        );
    }
    let r = &case.run;
    if r.restart_final
        || r.restart_every > 0
        || !r.restart_at.is_empty()
        || r.restart_interval.is_some()
        || !r.restart_times.is_empty()
    {
        f.push_kv(
            "restart.h5",
            format!(
                "about {}{}",
                size(nc * 8 * 22 + mesh.n_faces() * 8 * 4),
                if r.restart_at.is_empty() {
                    String::new()
                } else {
                    format!(", and restart_<step>.h5 at {:?}", r.restart_at)
                }
            ),
        );
    }
    f.push_kv("flow.md, flow.json", "report and its data");
    f.push_kv("result.json", "summary for programs (exit code, checks)");
    f.push_kv("balance.csv, balance.svg", "mass and energy ledger");
    f.push_kv(
        "boundaries.csv",
        "area, mass flow, pressure and force per boundary",
    );
    f
}

/// The restart content of the current state.
#[allow(clippy::too_many_arguments)]
fn restart_of(
    fl: &mut Flow,
    tr: &Transient,
    mesh: &foehncraft_mesh::Mesh,
    name: &str,
    dt_next: f64,
    cycle: Option<&crate::cycle::Controller>,
    frozen: Option<&crate::frozen::Controller>,
    on: Option<&crate::ranks::OnRanks>,
) -> Result<Restart> {
    let r = restart_part(fl, tr, mesh, name, dt_next, cycle, frozen)?;
    match on {
        // on ranks gathered into the global order (the bytes of the
        // one-rank file, W6; collective)
        Some(o) => o.restart(r),
        None => Ok(r),
    }
}

/// The restart of this rank's part (`mesh`: the mesh of its solver).
fn restart_part(
    fl: &mut Flow,
    tr: &Transient,
    mesh: &foehncraft_mesh::Mesh,
    name: &str,
    dt_next: f64,
    cycle: Option<&crate::cycle::Controller>,
    frozen: Option<&crate::frozen::Controller>,
) -> Result<Restart> {
    let cycle = match cycle {
        Some(c) => Some(c.save()?),
        None => None,
    };
    let frozen = match frozen {
        Some(c) => Some(c.save()?),
        None => None,
    };
    Ok(Restart {
        cht: crate::cht::restart_part(fl, cycle, frozen)?,
        spray: None,
        nuclei: None,
        case: name.into(),
        cell_id: mesh.cell_id[..mesh.n_cells].to_vec(),
        face_id: mesh.face_id.clone(),
        state: fl.state()?,
        iteration: fl.iteration(),
        amg_setups: fl.amg_setups,
        amg_matrix: fl.setup_matrix()?.cloned(),
        sweep: Default::default(),
        transient: Some((tr.old_levels(fl)?, tr.clock, dt_next, tr.scheme)),
        geometry: None,
        density: fl
            .density
            .as_deref()
            .map(crate::density::Variable::restart_part),
        all_speed: fl.compressible_restart(),
        two_fluid: crate::twofluid::restart_part(fl)?,
        vof: crate::vof::restart_part(fl)?,
        les_dynamic: crate::les::restart_part(fl)?,
        les_k: crate::les_interface::restart_part(fl)?,
        multigrid: fl.multigrid_seeds(),
    })
}

/// The mesh and the geometry of the run at this moment: those of the
/// rotor angle with a sliding mesh by imprinting, the base mesh otherwise.
fn current<'a>(
    work: &'a Option<crate::sliding::Working>,
    deform: &'a Option<crate::motion::Deforming>,
    mesh: &'a foehncraft_mesh::Mesh,
    geo: &'a foehncraft_mesh::Geometry,
) -> (&'a foehncraft_mesh::Mesh, &'a foehncraft_mesh::Geometry) {
    match (work, deform) {
        (Some(w), _) => (&w.mesh, &w.geo),
        (None, Some(d)) => (&d.mesh, &d.geo),
        (None, None) => (mesh, geo),
    }
}

/// A new flow solver on `mesh` built as at the start of the run, with the
/// settings of `fl` (its fields not yet loaded) and the density of the
/// fluid.
#[allow(clippy::too_many_arguments)]
fn new_flow(
    case: &FlowCase,
    tv: &TimeValues,
    target: &Target,
    reference_cell: Option<usize>,
    (mesh, geo): (&foehncraft_mesh::Mesh, &foehncraft_mesh::Geometry),
    t: f64,
    fl: &Flow,
    tr: &Transient,
    wall_distance: Option<Vec<f64>>,
    sealed: &[usize],
) -> Result<(Flow, Transient, f64)> {
    let phys = crate::case::physics(case)?;
    let phys = crate::case::physics_on(case, &phys, mesh, geo)?;
    let rho = phys.rho;
    let analytic = case.analytic_at(t);
    let mut arrays = bc::arrays(
        mesh,
        geo,
        &case.boundary,
        &phys,
        bc::At {
            analytic: analytic.as_ref(),
            values: &tv.values,
            t,
            turning: &case.turning(),
            hydrostatic: crate::buoyancy::hydrostatic(case),
        },
    )?;
    // (the regions of closed valves take reference cells of their own,
    // engine stage EN2)
    arrays.closed_parts |= crate::seals::bundle(case)?.is_some();
    let mut disc = simplec::discretisation(mesh, geo, &arrays)?;
    crate::immersed::wall_function_faces(case, mesh, geo, &mut disc.0)?;
    crate::valve::seal_discretisation(&mut disc, sealed)?;
    let mut nfl = Flow::on(
        disc,
        arrays,
        phys,
        fl.settings.clone(),
        true,
        reference_cell,
        target,
    )?;
    nfl.sealed = sealed.to_vec();
    if let Some(src) = crate::case::momentum_source(case, geo, mesh.n_cells, t)? {
        nfl.set_momentum_source(src)?;
    }
    crate::scalar::attach(&mut nfl, case, mesh, geo)?;
    crate::density::attach(&mut nfl, case, mesh)?;
    crate::buoyancy::attach(&mut nfl, case)?;
    crate::vof::attach_moved(&mut nfl, case, mesh, fl)?;
    crate::turbulence::attach_with(&mut nfl, case, mesh, geo, wall_distance)?;
    crate::corrections::attach(&mut nfl, case, geo, mesh.n_cells)?;
    crate::frame::attach(&mut nfl, case, mesh, geo)?;
    let scheme = case.time.context("[time]")?.scheme;
    let ntr = Transient::new(&mut nfl, scheme, tr.clock.time)?;
    Ok((nfl, ntr, rho))
}

/// The flow solver on the mesh of the next rotor angle (sliding mesh by
/// imprinting, D182 variant B), or on the deformed mesh (no `map`): built
/// again on `next` as at the start of the run, with the cell fields, the
/// old time levels and the fluxes of the faces that stay taken over from
/// `fl` and `tr` (the faces that the imprint made new start from the
/// interpolated flux). `t` is the time of the end of the step.
///
/// A deforming mesh (stage MS0) passes no `map`: the faces are the same,
/// and the variable density goes along with its mass and old levels.
#[allow(clippy::too_many_arguments)]
fn rebuild_flow(
    case: &FlowCase,
    tv: &TimeValues,
    target: &Target,
    reference_cell: Option<usize>,
    (mesh, geo): (&foehncraft_mesh::Mesh, &foehncraft_mesh::Geometry),
    map: Option<&crate::sliding::FaceMap>,
    t: f64,
    fl: &mut Flow,
    tr: &Transient,
    wall_distance: Option<Vec<f64>>,
    sealed: &[usize],
    release: bool,
) -> Result<(Flow, Transient)> {
    let state = fl.state()?;
    let old = tr.old_levels(fl)?;
    let mut vof = crate::vof::restart_part(fl)?;
    if release {
        // the old solver goes before the new one is built, else a step
        // needs the memory of two solvers
        fl.release();
    }
    let (mut nfl, mut ntr, rho) = new_flow(
        case,
        tv,
        target,
        reference_cell,
        (mesh, geo),
        t,
        fl,
        tr,
        wall_distance,
        sealed,
    )?;
    let (state, old) = match map {
        Some(map) => crate::sliding::carry(state, old, map, &nfl.disc, rho, nfl.phys.mu),
        None => (state, old),
    };
    let mut state = state;
    if let (Some(map), Some(v)) = (map, vof.as_mut()) {
        crate::vof::carry(v, &mut state, map, &nfl.disc, rho, fl.vof.as_deref())?;
    }
    take_over(
        fl,
        tr,
        &mut nfl,
        &mut ntr,
        (&state, vof),
        &old,
        map.is_none(),
    )?;
    nfl.vof_new_faces = map.is_some();
    Ok((nfl, ntr))
}

/// The sliding mesh by imprinting on ranks (MPI step W7): the solver of
/// this rank on its part of `next`, the mesh of the next rotor angle, and
/// the part itself. The partition stays that of the start (the cells keep
/// their numbers); the state and the old levels are gathered into the
/// global order, carried onto the faces of `next` there by the code of
/// one rank (bitwise its result) and handed back to the ranks. Collective.
#[allow(clippy::too_many_arguments)]
fn rebuild_on_ranks(
    case: &FlowCase,
    tv: &TimeValues,
    target: &Target,
    reference_cell: Option<usize>,
    next: &crate::sliding::Working,
    map: &crate::sliding::FaceMap,
    t: f64,
    fl: &mut Flow,
    tr: &Transient,
    wall_distance: Option<Vec<f64>>,
    o: &crate::ranks::OnRanks,
) -> Result<(crate::ranks::OnRanks, Flow, Transient)> {
    let (mesh, geo) = (&next.mesh, &next.geo);
    // the boundary arrays of the whole mesh, for the output and the carry
    let phys = crate::case::physics(case)?;
    let gphys = crate::case::physics_on(case, &phys, mesh, geo)?;
    let analytic = case.analytic_at(t);
    let at = bc::At {
        analytic: analytic.as_ref(),
        values: &tv.values,
        t,
        turning: &case.turning(),
        hydrostatic: crate::buoyancy::hydrostatic(case),
    };
    let garrays = bc::arrays(mesh, geo, &case.boundary, &gphys, at)?;
    let no =
        crate::ranks::OnRanks::imprinted(o.comm.clone(), mesh, geo, garrays, Some(o.part.clone()))?;
    let (mut nfl, mut ntr, rho) = new_flow(
        case,
        tv,
        &no.target(target),
        reference_cell,
        (&no.local.mesh, &no.geo),
        t,
        fl,
        tr,
        wall_distance.map(|d| no.own(&d)),
        &[],
    )?;
    // the state and the old levels of the whole mesh (collective)
    let mut r = restart_part(fl, tr, &o.local.mesh, "", 0.0, None, None)?;
    r.amg_matrix = None;
    let mut r = o.restart(r)?;
    let (old, clock, dt_next, scheme) = r.transient.take().context("the old levels")?;
    let (state, old) = crate::sliding::carry(r.state.clone(), old, map, &no.disc, rho, nfl.phys.mu);
    r.state = state;
    if let Some(v) = r.vof.as_mut() {
        crate::vof::carry(v, &mut r.state, map, &no.disc, rho, fl.vof.as_deref())?;
    }
    r.transient = Some((old, clock, dt_next, scheme));
    r.cell_id = mesh.cell_id[..mesh.n_cells].to_vec();
    r.face_id = mesh.face_id.clone();
    // this rank's part of them
    let mut r = no.scatter(r)?;
    let (old, ..) = r.transient.take().context("the old levels")?;
    let vof = r.vof.take();
    take_over(fl, tr, &mut nfl, &mut ntr, (&r.state, vof), &old, false)?;
    nfl.vof_new_faces = true;
    Ok((no, nfl, ntr))
}

/// The deforming mesh on ranks (stage MS0 part 2): the solver of this
/// rank on its part of the moved whole mesh `(mesh, geo)`, the part itself
/// and the rank's part of the grid `grid` of the step. The partition stays
/// that of the start (the cells keep their numbers) and the faces are the
/// same, so the state and the old levels stay on their rank; the geometry
/// and the swept volumes of the part are those of the whole mesh, so every
/// rank solves bitwise the cells of the one-rank run. Collective.
#[allow(clippy::too_many_arguments)]
fn rebuild_deformed_on_ranks(
    case: &FlowCase,
    tv: &TimeValues,
    target: &Target,
    reference_cell: Option<usize>,
    (mesh, geo): (&foehncraft_mesh::Mesh, &foehncraft_mesh::Geometry),
    grid: &crate::motion::Grid,
    t: f64,
    fl: &mut Flow,
    tr: &Transient,
    o: &crate::ranks::OnRanks,
) -> Result<(crate::ranks::OnRanks, Flow, Transient, crate::motion::Grid)> {
    // the boundary arrays of the whole mesh, for the output
    let phys = crate::case::physics(case)?;
    let gphys = crate::case::physics_on(case, &phys, mesh, geo)?;
    let analytic = case.analytic_at(t);
    let at = bc::At {
        analytic: analytic.as_ref(),
        values: &tv.values,
        t,
        turning: &case.turning(),
        hydrostatic: crate::buoyancy::hydrostatic(case),
    };
    let garrays = bc::arrays(mesh, geo, &case.boundary, &gphys, at)?;
    let no =
        crate::ranks::OnRanks::imprinted(o.comm.clone(), mesh, geo, garrays, Some(o.part.clone()))?;
    // the wall distance of the whole moved mesh, each rank its cells
    let wall_distance = if case.turbulence.is_laminar() {
        None
    } else {
        Some(no.own(&crate::derived::wall_distance(case, mesh, geo)?))
    };
    let (mut nfl, mut ntr, _) = new_flow(
        case,
        tv,
        &no.target(target),
        reference_cell,
        (&no.local.mesh, &no.geo),
        t,
        fl,
        tr,
        wall_distance,
        &[],
    )?;
    let state = fl.state()?;
    let old = tr.old_levels(fl)?;
    let vof = crate::vof::restart_part(fl)?;
    take_over(fl, tr, &mut nfl, &mut ntr, (&state, vof), &old, true)?;
    let (cells, faces) = no.grid_map(mesh);
    let grid = grid.restricted(&cells, &faces);
    Ok((no, nfl, ntr, grid))
}

/// The step from the time of `d` to `t1` with an elastic structure in the
/// flow (stage MS6, [`crate::fsi`]): passes through flow and structure from
/// the state `fl`, `tr` at tⁿ until the wall of the flow is where the
/// structure goes. Returns the solver of the last pass on the mesh at the
/// end of the step, the closure of its swept volumes and the report of its
/// step; an error of the step itself comes with the solver, so that the run
/// can report the last valid state.
#[allow(clippy::too_many_arguments)]
fn couple_step(
    case: &FlowCase,
    tv: &TimeValues,
    af: &mut AnalyticFaces,
    target: &Target,
    reference_cell: Option<usize>,
    d: &mut crate::motion::Deforming,
    t1: f64,
    fl: &mut Flow,
    tr: &Transient,
    setups: &mut (usize, usize),
) -> Result<(Flow, Transient, f64, Result<crate::transient::StepReport>)> {
    let h = t1 - tr.clock.time;
    let ni = d.mesh.n_interior_faces();
    let mark = d.mark();
    let none = || anyhow::anyhow!("no structure");
    let base = d.base().to_vec();
    let mut x = d
        .structure_mut()
        .ok_or_else(none)?
        .begin(t1, &base, &mark.points)?;
    // the last displacement the mesh could follow
    let mut good = d.structure().ok_or_else(none)?.start().to_vec();
    let mut pass = 1;
    loop {
        // a guess on the way may fold the mesh: go back towards the last
        // one that did not
        let mut tries = 0;
        let (mut nfl, mut ntr, grid, closure) = loop {
            d.rewind(&mark);
            d.structure_mut().ok_or_else(none)?.put(&x, t1);
            let moved = d.advance(t1).and_then(|grid| {
                let closure = d.closure(&grid);
                let (nfl, ntr) = rebuild_flow(
                    case,
                    tv,
                    target,
                    reference_cell,
                    (&d.mesh, &d.geo),
                    None,
                    t1,
                    fl,
                    tr,
                    None,
                    &[],
                    false,
                )?;
                Ok((nfl, ntr, grid, closure))
            });
            match moved {
                Ok(m) => break m,
                Err(e) if tries == 6 => return Err(e),
                Err(_) => {
                    tries += 1;
                    for (a, b) in x.iter_mut().zip(&good) {
                        *a = 0.5 * (*a + b);
                    }
                }
            }
        };
        d.structure_mut().ok_or_else(none)?.folded = tries > 0;
        good.clone_from(&x);
        nfl.attach_grid(grid)?;
        af.update(case, &d.mesh, &d.geo, &mut nfl, t1)?;
        tv.update(case, &d.mesh, &d.geo, &mut nfl, t1)?;
        nfl.keep_valid()?;
        let report = ntr.step(&mut nfl, h);
        if report.is_err() {
            return Ok((nfl, ntr, closure, report));
        }
        let sol = Solution {
            state: nfl.state()?,
            disc: &nfl.disc,
            phys: nfl.physics(),
        };
        let geo = d.geo.clone();
        let next = d
            .structure_mut()
            .ok_or_else(none)?
            .pass(pass, t1, (&sol, &geo, ni))?;
        match next {
            None => return Ok((nfl, ntr, closure, report)),
            Some(n) => x = n,
        }
        // (the work of the pass counts, its solver goes)
        nfl.book_transfers();
        fl.timings = nfl.timings.clone();
        setups.0 += nfl.amg_setups;
        setups.1 += nfl.sweep_setups;
        pass += 1;
    }
}

/// The volume of the first `n` cells (m³).
fn total_volume(geo: &foehncraft_mesh::Geometry, n: usize) -> f64 {
    geo.cell_volume[..n].iter().copied().exact_sum()
}

/// Loads the carried `state` and old levels `old` into the new solver and
/// takes over what goes on from the old one (`density`: the variable
/// density goes along, a deforming mesh).
fn take_over(
    fl: &mut Flow,
    tr: &Transient,
    nfl: &mut Flow,
    ntr: &mut Transient,
    (state, vof): (&crate::simplec::State, Option<crate::restart::VofRestart>),
    old: &crate::transient::OldLevels,
    density: bool,
) -> Result<()> {
    nfl.load(state)?;
    if density && let Some(mut d) = fl.density.take() {
        // the all-speed form (step 33, stage AS4): its time levels, the
        // memory of its boundaries and of the shock flux and its counts go
        // along (same cells and faces); the pressure matrix is a new one
        if let (Some(mut st), Some(fresh)) = (fl.compressible.take(), nfl.compressible.as_deref()) {
            st.moved(fresh);
            nfl.compressible = Some(st);
        }
        // (with the halo: the face densities between two ranks)
        let tc = nfl
            .fluid_temperature_with_halo()?
            .context("the temperature")?;
        let tb = nfl.fluid_boundary_temperature(&tc)?;
        d.set_geometry(&nfl.disc, &tc, &tb);
        nfl.density = Some(d);
        nfl.refresh_density()?;
    }
    if let Some(v) = vof {
        nfl.restore_vof(Some(&v), std::path::Path::new("(moved mesh)"))?;
    }
    // (the floor and cap counts of the turbulence model go on, D69)
    if let (Some(a), Some(b)) = (fl.turbulence.as_ref(), nfl.turbulence.as_mut()) {
        b.health = a.health.clone();
    }
    ntr.restore(nfl, old, tr.clock)?;
    nfl.iteration = fl.iteration;
    // (the multigrid setups restart with the new matrix: run_one adds up the
    // setups of the solvers it replaces)
    // (the host transfers of the replaced device go on, GPU plan G0)
    fl.book_transfers();
    nfl.timings = fl.timings.clone();
    Ok(())
}

#[allow(clippy::too_many_arguments)]
/// The hand-over at the event that ended a segment (engine stage EN1):
/// reads the mesh of the next epoch and the transfer file, puts the mesh
/// at the angle of the event and at the level before, and maps the state
/// that the segment left onto it ([`crate::handover::hand_over`]). Returns
/// the mesh of the next segment at rest; the state waits in `carry`.
/// Every rank does the same on the whole mesh.
fn next_epoch<F: FnMut(&str)>(
    case0: &FlowCase,
    carry: &mut Carry,
    lg: &mut Log<F>,
) -> Result<(foehncraft_mesh::Mesh, foehncraft_mesh::Geometry)> {
    let Left {
        restart,
        deform: old,
        p0,
    } = carry.left.take().context("no state at the event")?;
    let case = carry.acc.as_ref().map_or(case0, |a| &a.case);
    let (bundle, from) = match (old.bundle(), old.epoch()) {
        (Some(b), Some(e)) => (b, e),
        _ => bail!("an event without a motion bundle"),
    };
    let ev = bundle
        .event_from(from)
        .with_context(|| format!("epoch {from} of the motion bundle ends without an event"))?;
    let (index, to) = (ev.index, ev.to);
    let transfer = bundle.read_transfer(index)?;
    let em = bundle.read_epoch(to)?;
    let geo = foehncraft_mesh::Geometry::compute(&em.mesh);
    let Some((_, clock, ..)) = &restart.transient else {
        bail!("an event without time levels");
    };
    let (t, dt_prev, levels) = (clock.time, clock.dt_prev, clock.levels);
    // the mesh of the next epoch at the level before and at the event:
    // the grid of the step that ended, on this mesh
    let probe = crate::motion::Deforming::in_epoch(case, &em.mesh, t, Some(to))?
        .context("the deforming mesh of the next epoch")?;
    let wanted = if levels >= 1 && dt_prev > 0.0 {
        dt_prev
    } else {
        carry.acc.as_ref().map_or(0.0, |a| a.dt)
    };
    let back = probe.step_back(t, wanted);
    drop(probe);
    let (new, grid) = if back > 0.0 {
        let mut d = crate::motion::Deforming::in_epoch(case, &em.mesh, t - back, Some(to))?
            .context("the deforming mesh of the next epoch")?;
        let g = d.advance(t)?;
        (d, Some(g))
    } else {
        let d = crate::motion::Deforming::in_epoch(case, &em.mesh, t, Some(to))?
            .context("the deforming mesh of the next epoch")?;
        (d, None)
    };
    // the level before exists on both meshes when the step back is the
    // step of the run
    let level_before = levels >= 1 && back == dt_prev && !old.volume_before().is_empty();
    let limit = bundle
        .index
        .certificate
        .as_ref()
        .and_then(|c| c.limits.closure)
        .unwrap_or(crate::handover::CLOSURE_LIMIT);
    let rho = crate::case::physics(case)?.rho;
    let temperature = crate::density::wanted(case).then_some(crate::energy::FIELD);
    let event = crate::handover::Event {
        transfer: &transfer,
        old: (&old.mesh, &old.geo),
        new: (&new.mesh, &new.geo),
        old_volume_before: level_before.then(|| old.volume_before()),
        new_geometry: new.restart_geometry(),
        level_before,
        closure_limit: limit,
        rho,
        temperature,
        seals: if bundle.has_seals() {
            Some(crate::handover::Seals {
                event: ev,
                old: crate::seals::regions(Some(case), bundle, &old.mesh)?,
                new: crate::seals::regions(Some(case), bundle, &new.mesh)?,
                operating_pressure: case.fluid.conditions().pressure,
                max_jump: case.engine.as_ref().map_or(0.0, |e| e.max_pressure_jump),
            })
        } else {
            None
        },
        gas: crate::handover::IdealGas::of(case)?,
    };
    let (restart, mut record, target) = crate::handover::hand_over(restart, &event)?;
    record.from = from;
    record.to = to;
    record.p0 = p0.map(|p| [p, p]);
    lg.line("");
    lg.line(&record.log_line());
    for l in record.seal_lines() {
        lg.line(&l);
    }
    if grid.is_none() {
        lg.warn(&format!(
            "{}: epoch {to} of the motion bundle is not certified before the angle of the \
             event ({} degrees): the fluxes of the new faces are interpolated and not made \
             continuous, and the next step is a first step",
            crate::diag::MOTION_BUNDLE_RANGE,
            record.crank_angle
        ));
    } else if record.levels == 1 && levels >= 1 && !ev.changes_seals() {
        lg.note(&format!(
            "event {index}: the level before lies outside the certified range of epoch {to} \
             (the last step covered more of the crank angle than the overlap of the epochs): \
             the next step is a first-order step"
        ));
    }
    carry.resume = Some(Resume {
        restart,
        epoch: to,
        grid,
        repair_dt: back,
        target,
        record,
    });
    Ok((em.mesh, geo))
}

#[allow(clippy::too_many_arguments)]
fn run_one<F: FnMut(&str)>(
    case0: &FlowCase,
    name: &str,
    out: &Path,
    lg: &mut Log<F>,
    control: &Control,
    steer: &mut Steer,
    warnings: &mut Vec<crate::diag::Diagnostic>,
    mesh: &foehncraft_mesh::Mesh,
    geo: &foehncraft_mesh::Geometry,
    desc: &str,
    dt0: f64,
    last: bool,
    single: bool,
    carry: &mut Carry,
) -> Result<Option<RunOut>> {
    // a segment after an event (engine stage EN1): the state on this
    // mesh and the sums of the run so far
    let mut handed = carry.resume.take();
    let mut acc = carry.acc.take();
    let mut case = match &acc {
        Some(a) => a.case.clone(),
        None => case0.clone(),
    };
    let t_setup = Instant::now();
    let (mesh0, geo0) = (mesh, geo);
    let time0 = case.time.context("[time]")?;
    // the sliding mesh by imprinting (D182 variant B): the mesh of the rotor
    // angle of this step replaces the base mesh in every step
    let imprint = crate::sliding::attach_imprint(&case, mesh0)?;
    // multigrid setups of the solvers that the imprint replaced (amg, sweep)
    let mut setups_past = acc.as_ref().map_or((0usize, 0usize), |a| a.setups_past);
    let mut work: Option<crate::sliding::Working> = match &imprint {
        Some((imp, notes)) => {
            // a continued run starts on the mesh of the rotor angle at the
            // time of its restart file, which is the mesh of that file
            let at = match case.run.restart.as_ref().filter(|_| single) {
                Some(path) if restart::AVAILABLE => {
                    let r = restart::read(path)?;
                    let Some((_, clock, ..)) = r.transient else {
                        return Err(crate::diag::err(
                            crate::diag::Diagnostic::new(
                                crate::diag::SLIDING_INTERFACE,
                                format!(
                                    "[[sliding]]: {} is the restart file of a steady run; a \
                                     sliding mesh by imprinting continues only from a file of a \
                                     run with the same sliding mesh",
                                    path.display()
                                ),
                            )
                            .key("run.restart"),
                        ));
                    };
                    clock.time
                }
                _ => time0.start_time,
            };
            let w = imp.working(mesh0, geo0, at)?;
            for l in &notes.lines {
                lg.line(l);
            }
            let defect = imp.closure(&w);
            if defect > 1e-8 {
                let m = format!(
                    "the cells of the imprinted interface close to {defect:.1e} only (|sum of S| / \
                     sum of |S|): the faces of the interface are not those of a mesh extruded \
                     along the axis, the mesh flux of the rigid turn leaves a mass source of \
                     this size"
                );
                lg.warn(&format!("{}: {m}", crate::diag::SLIDING_CLOSURE));
                warnings.push(crate::diag::Diagnostic::new(
                    crate::diag::SLIDING_CLOSURE,
                    m,
                ));
            }
            Some(w)
        }
        None => None,
    };
    // the deforming mesh (D91, stage MS0): the nodes at the start time; the
    // mesh of the end of each step replaces it before the step
    let mut deform = match &handed {
        // the mesh of the epoch the run entered, at the event
        Some(h) => {
            let t = h
                .restart
                .transient
                .as_ref()
                .map_or(time0.start_time, |(_, c, ..)| c.time);
            let mut d = crate::motion::Deforming::in_epoch(&case, mesh0, t, Some(h.epoch))?;
            if let Some(d) = d.as_mut() {
                d.restore(&h.restart, Path::new("the hand-over"))?;
                if let Some(a) = &acc {
                    d.volume_ratio.0 = d.volume_ratio.0.min(a.volume_ratio.0);
                    d.volume_ratio.1 = d.volume_ratio.1.max(a.volume_ratio.1);
                }
            }
            d
        }
        // a continued run starts on the mesh of the restart time (MS0
        // part 2), which is that of the epoch the file was written on
        None if single
            && restart::AVAILABLE
            && case.mesh_motion.is_some()
            && case.run.restart.is_some() =>
        {
            let path = case.run.restart.as_ref().context("[run] restart")?;
            let r = restart::read(path)?;
            let t = r
                .transient
                .as_ref()
                .map_or(time0.start_time, |(_, c, ..)| c.time);
            let epoch = r
                .geometry
                .as_ref()
                .and_then(|g| g.epoch)
                .map(|e| e as usize);
            let mut d = crate::motion::Deforming::in_epoch(&case, mesh0, t, epoch)?;
            if let Some(d) = d.as_mut()
                && let Some(note) = d.restore(&r, path)?
            {
                lg.note(&note);
            }
            d
        }
        None => crate::motion::Deforming::new(&case, mesh0, time0.start_time)?,
    };
    let moving = imprint.is_some() || deform.is_some();
    // the hand-over between epoch meshes carries the fields of one fluid
    // (MOV007 before the run, when its end lies behind the event)
    let planned_end = time0
        .end_time
        .or_else(|| time0.steps.map(|n| time0.start_time + n as f64 * dt0));
    if let Some(te) = deform.as_ref().and_then(|d| d.event_time())
        && planned_end.is_none_or(|e| e > te + 1e-9 * dt0)
        && let Some(what) = crate::handover::not_carried(&case)
    {
        return Err(crate::diag::err(
            crate::diag::Diagnostic::new(
                crate::diag::MOTION_BUNDLE_RANGE,
                format!(
                    "the run reaches the event that ends the epoch of its mesh at t = {te:.6e} \
                     s, and the case has {what}, which the hand-over to the mesh of the next \
                     epoch (engine stage EN1) does not carry yet: end the run at the event, or \
                     run without it"
                ),
            )
            .key("mesh_motion.bundle"),
        ));
    }
    if let Some(d) = deform.as_ref().filter(|_| handed.is_none()) {
        lg.line(&format!(
            "deforming mesh (D91, stage MS0): {}; volume {:.6e} m³ at t = {:.6e} s; the solver is \
             built again on the moved mesh in every step",
            d.describe(),
            d.volume(),
            d.time
        ));
    }
    let (mesh, geo) = current(&work, &deform, mesh0, geo0);
    let phys = crate::case::physics(&case)?;
    let phys = crate::case::physics_on(&case, &phys, mesh, geo)?;
    let analytic0 = case.analytic_at(time0.start_time);
    let tv = TimeValues::new(&case)?;
    let mut arrays = bc::arrays(
        mesh,
        geo,
        &case.boundary,
        &phys,
        bc::At {
            analytic: analytic0.as_ref(),
            values: &tv.values,
            t: time0.start_time,
            turning: &case.turning(),
            hydrostatic: crate::buoyancy::hydrostatic(&case),
        },
    )?;
    // (the regions of closed valves, engine stage EN2)
    arrays.closed_parts |= crate::seals::bundle(&case)?.is_some();
    // a run on ranks (MPI step W7): this rank's part, its own arrays and
    // physics; the global ones stay for the output
    let mut on = match steer.ranks.clone() {
        Some(c) => {
            crate::ranks::supported_mesh(&case, mesh)?;
            bc::global_profile_extents(&mut case.boundary, mesh);
            Some(if work.is_some() || deform.is_some() {
                // the geometry of the rotor angle (rigid turn of the base
                // mesh) or of the deformed mesh (every rank moves the whole
                // mesh), the partition kept for the whole run
                crate::ranks::OnRanks::imprinted(c, mesh, geo, arrays.clone(), None)?
            } else {
                crate::ranks::OnRanks::new(c, mesh, geo, arrays.clone())?
            })
        }
        None => None,
    };
    let lead = on.as_ref().is_none_or(crate::ranks::OnRanks::lead);
    if let Some(o) = &on {
        o.write_partition(out, mesh)?;
        let own = o.local.mesh.n_cells;
        let fewest = o.comm.min(own as f64) as usize;
        let most = o.comm.max(own as f64) as usize;
        lg.note(&format!(
            "solved on {} ranks ({} communicator), {fewest} to {most} cells each; rank 0 \
             writes the output, computed on the fields of all ranks in the order of the \
             whole mesh (MPI step W7)",
            o.comm.size(),
            o.comm.name()
        ));
    }
    let (arrays, phys) = match &on {
        Some(o) => {
            let lp = crate::case::physics(&case)?;
            let lp = crate::case::physics_on(&case, &lp, &o.local.mesh, &o.geo)?;
            let la = bc::arrays(
                &o.local.mesh,
                &o.geo,
                &case.boundary,
                &lp,
                bc::At {
                    analytic: analytic0.as_ref(),
                    values: &tv.values,
                    t: time0.start_time,
                    turning: &case.turning(),
                    hydrostatic: crate::buoyancy::hydrostatic(&case),
                },
            )?;
            (la, lp)
        }
        None => (arrays, phys),
    };
    // the mesh and geometry of this rank's solver
    let (smesh, sgeo) = match &on {
        Some(o) => (&o.local.mesh, &o.geo),
        None => (mesh, geo),
    };
    // the boundary kinds of the whole mesh, for the ledger
    let mom_kind = on
        .as_ref()
        .map_or_else(|| arrays.mom_kind.clone(), |o| o.arrays.mom_kind.clone());
    let ub0 = arrays.ub.clone();
    let mut disc = simplec::discretisation(smesh, sgeo, &arrays)?;
    crate::immersed::wall_function_faces(&case, smesh, sgeo, &mut disc.0)?;
    // a closed valve (relief valve stage RV2): its seal faces are walls
    let sealed0: Vec<usize> = deform
        .as_ref()
        .and_then(|d| d.driven())
        .map(|b| b.sealed_faces().to_vec())
        .unwrap_or_default();
    crate::valve::seal_discretisation(&mut disc, &sealed0)?;
    let operators = crate::operators::report(
        &case,
        mesh,
        geo,
        on.as_ref().map_or(&arrays.u_points, |o| &o.arrays.u_points),
        out,
        lg,
        warnings,
    );
    // (on the base mesh: a probe or the reference cell is found there, a
    // point inside a sliding rotor is a limit of variant B)
    let loc = Locator::new(mesh0, geo0);
    let mut spray = crate::spray::create(&case, mesh0, geo0, &loc)?;
    crate::spray::device_warnings(&case, lg, warnings);
    // the state of the nuclei of cavitation (CV7) from the restart file
    let mut nuclei_state: Option<Vec<u8>> = None;
    // chemistry in the cells (SF2b): the reaction step of each time step
    let mut chem = crate::chemistry::flow::Chemistry::of(&case, &geo0.cell_volume)?;
    // fog nucleation and growth in the cells (fog track C2): its step
    // before the flow of each time step
    let mut fog = crate::fog::Fog::of(&case, &geo0.cell_volume)?;
    if let Some(f) = fog.as_mut() {
        f.attach_drift(&case, mesh0, geo0);
    }
    // the liquid as particles (step 40, S5)
    let mut sph = match crate::sph::Particles::of(&case, mesh0, geo0, &loc)? {
        Some((p, lines)) => {
            for l in &lines {
                lg.line(l);
            }
            Some(p)
        }
        None => None,
    };
    // the nozzles inside the mesh (step 42, PO5)
    let pour = crate::pour_nozzles::Nozzles::of(&case, mesh0, geo0)?;
    // the datums of the reports (SP1b, D262): the parcels see the same ones
    let datum_built = crate::datum::build(&case, mesh0, geo0)?;
    if let Some(sp) = spray.as_mut() {
        sp.set_datums(datum_built.iter().map(|b| b.parcels.clone()).collect());
    }
    let reference_cell = if on
        .as_ref()
        .map_or(arrays.has_pressure(), |o| o.arrays.has_pressure())
    {
        None
    } else {
        let x = case.pressure.reference_point.unwrap_or_else(|| {
            let (lo, hi) = mesh.bounding_box();
            std::array::from_fn(|i| lo[i] + 1e-6 * (hi[i] - lo[i]))
        });
        Some(locate(&loc, geo0, x))
    };
    let target = Target {
        device: case.run.backend.clone(),
        threads: case.run.threads,
        ptx: case.run.ptx.clone(),
        ranks: on.as_ref().and_then(|o| o.target(&Target::default()).ranks),
    };
    let mut fl = Flow::on(
        disc,
        arrays,
        phys,
        case.solver.clone(),
        true,
        reference_cell,
        &target,
    )?;
    fl.sealed = sealed0;
    if let Some(o) = &on {
        // the numbers of the whole mesh, not of this rank's part
        let skew = simplec::face_skewness(&o.disc);
        let lim = fl.remediation.skewness_limit;
        (fl.remediation.skewed_faces, fl.remediation.poor_cells) =
            simplec::skew_counts(&o.disc, &skew, lim);
    }
    let remediation = crate::case::report_remediation(&fl, lg, warnings);
    // the numbers of the whole mesh where there are ranks
    let whole = on.as_ref().map_or(&fl.disc, |o| &o.disc);
    if let Some(text) = simplec::blend_report(whole, &fl.settings.momentum) {
        lg.note(&text);
    }
    let nc = mesh.n_cells;
    if let Some(src) = crate::case::momentum_source(&case, sgeo, smesh.n_cells, time0.start_time)? {
        fl.set_momentum_source(src)?;
    }
    crate::scalar::attach(&mut fl, &case, smesh, sgeo)?;
    crate::density::attach(&mut fl, &case, smesh)?;
    crate::buoyancy::attach(&mut fl, &case)?;
    crate::porous::attach(&mut fl, &case, smesh)?;
    crate::wedge_swirl::attach(&mut fl, &case, smesh)?;
    crate::sources::attach(&mut fl, &case, smesh, sgeo)?;
    crate::vof::attach(&mut fl, &case, smesh, sgeo)?;
    for d in crate::immersed::attach(&mut fl, &case, smesh, sgeo)?.0 {
        if d.severity == crate::diag::Severity::Warning {
            lg.warn(&format!("{}: {}", d.code, d.message));
            warnings.push(d);
        } else {
            lg.note(&d.message);
        }
    }
    // the wall distance of the sliding mesh by imprinting: kept per part and
    // updated for the rotor angle of every step (D182, D48)
    let mut turning_distance = match (&imprint, &work) {
        (Some((imp, _)), Some(w)) => match imp.wall_distance(&case, mesh0, geo0) {
            Some(mut twd) => {
                lg.line(&format!(
                    "wall distance (D48) of the turning rotor: kept per part, {} of {} cells \
                     nearer to the edge of their part than to its walls search the other part \
                     in every step",
                    twd.candidates(),
                    mesh0.n_cells
                ));
                let d = twd.at_angles(&w.angles, &w.geo.cell_centroid[..w.mesh.n_cells]);
                Some((twd, d))
            }
            None => None,
        },
        _ => None,
    };
    match &on {
        // the wall distance of the whole mesh, each rank its cells (W5)
        Some(o) if !case.turbulence.is_laminar() => {
            let d = match turning_distance.as_mut() {
                Some((_, d)) => std::mem::take(d),
                None => crate::derived::wall_distance(&case, mesh, geo)?,
            };
            crate::turbulence::attach_with(&mut fl, &case, smesh, sgeo, Some(o.own(&d)))?;
        }
        _ => crate::turbulence::attach_with(
            &mut fl,
            &case,
            smesh,
            sgeo,
            turning_distance.as_mut().map(|(_, d)| std::mem::take(d)),
        )?,
    }
    // the LES wall model on ranks: the columns of the whole mesh (LES6)
    if let Some(o) = &on {
        crate::les::wall_on_ranks(
            &mut fl,
            &case,
            mesh,
            &o.disc,
            &o.local.cell_position,
            &o.boundary_faces(),
        )?;
    }
    // the model-correction fields (D104)
    crate::corrections::attach(&mut fl, &case, sgeo, smesh.n_cells)?;
    // gas bubbles by the two-fluid model (MP3), after the turbulence model
    crate::twofluid::attach(&mut fl, &case, smesh, sgeo)?;
    // the sliding mesh (D182): the rotating zone and the shift of its data
    // (on ranks the plan of the whole mesh)
    let slide =
        crate::sliding::attach(&case, mesh, on.as_ref().map_or(&fl.disc, |o| &o.disc), dt0)?;
    // the rotating zones: the frames of `[[mrf]]` (a transient frozen rotor,
    // D185), the grid flux of the sliding rotors (D182) and the rotating
    // frame of the whole domain (`flow.frame_rotation`)
    if (slide.is_some() || !case.mrf.is_empty() || case.flow.frame_rotation != [0.0; 3])
        && let Some(notes) = crate::frame::attach(&mut fl, &case, smesh, sgeo)?
    {
        for l in &notes.lines {
            lg.line(l);
        }
        warnings.extend(notes.diagnostics);
    }
    let slide = slide.map(|(slide, notes)| {
        for l in &notes.lines {
            lg.line(l);
        }
        slide
    });
    let mut tr = Transient::new(&mut fl, time0.scheme, time0.start_time)?;
    if let Some(sl) = &slide {
        sl.install(&mut fl, &mut tr, on.as_ref())?;
    }
    let mut af = AnalyticFaces::new(&case, smesh, &ub0);
    // synthetic turbulence at velocity inlets (step 37, LES4)
    let analytic_moves = !af.faces.is_empty()
        && case
            .analytic_at(time0.start_time)
            .is_some_and(|a| a.is_transient());
    let tdep = tv.boundary || analytic_moves;
    let mut sy = match &on {
        // on ranks (LES6): the eddies of the whole inlet, the faces of the
        // part
        Some(o) => crate::synthetic::Faces::on_ranks(
            &case,
            mesh,
            geo,
            &o.arrays.ub,
            &ub0,
            &o.boundary_faces(),
            tdep,
        )?,
        None => crate::synthetic::Faces::new(&case, smesh, sgeo, &ub0, tdep)?,
    };
    if let Some(sy) = &sy {
        for (b, n) in sy.eddies() {
            lg.line(&format!("synthetic inflow `{b}`: {n} eddies"));
        }
    }
    let mut dt = acc.as_ref().map_or(dt0, |a| a.dt);
    let mut restart_from = acc.as_mut().and_then(|a| a.restart_from.take());
    let mut start_values = acc
        .as_mut()
        .map(|a| std::mem::take(&mut a.start_values))
        .unwrap_or_default();
    let mut event_record = None;
    let mut cycle_state: Option<Vec<u8>> = None;
    let mut frozen_state: Option<Vec<u8>> = None;
    let restart_file = if single {
        case.run.restart.clone()
    } else {
        None
    };
    if let Some(h) = handed.take() {
        // the state on this mesh from the hand-over (engine stage EN1):
        // loaded as from a restart file, the fluxes of the new faces made
        // continuous on this mesh
        let Resume {
            restart: mut r,
            grid,
            repair_dt,
            target,
            mut record,
            ..
        } = h;
        r.geometry = None;
        let (r, grid, outflow) = match &on {
            Some(o) => {
                let (cells, faces) = o.grid_map(mesh);
                (
                    o.scatter(r)?,
                    grid.map(|g| g.restricted(&cells, &faces)),
                    cells.iter().map(|&c| target.outflow[c]).collect(),
                )
            }
            None => (r, grid, target.outflow),
        };
        // the flow through the boundaries of this mesh on the old one
        let boundary_flow: Vec<f64> = smesh
            .boundaries
            .iter()
            .map(|b| {
                target
                    .boundaries
                    .iter()
                    .find(|(n, _)| *n == b.name)
                    .map_or(f64::NAN, |(_, m)| *m)
            })
            .collect();
        let Some((_, clock, dt_next, _)) = r.transient.clone() else {
            bail!("a hand-over without time levels");
        };
        af.update(&case, smesh, sgeo, &mut fl, clock.time)?;
        tv.update(&case, smesh, sgeo, &mut fl, clock.time)?;
        if let Some(sy) = sy.as_mut() {
            sy.update(&mut fl, clock.time)?;
        }
        let repair = fl.finish_hand_over(&mut tr, &r, grid, repair_dt, &outflow, &boundary_flow)?;
        fl.iteration = r.iteration;
        if time0.adaptive {
            dt = dt_next;
        }
        record.continuity = repair.continuity;
        record.repair_iterations = repair.iterations;
        record.kept_flux_change = repair.kept_change;
        record.boundary_flow = repair.scale;
        if let (Some(p), Some(d)) = (record.p0.as_mut(), fl.density.as_deref()) {
            p[1] = d.p0;
        }
        lg.line(&record.repair_line());
        event_record = Some(record);
    } else if let Some(path) = &restart_file {
        let mut r = restart::read(path)?;
        // the deforming mesh took its geometry at the start (MS0 part 2)
        if deform.is_some() {
            r.geometry = None;
        }
        let (r, same) = match &on {
            // every rank its part, by global identity (W6)
            Some(o) => (o.scatter(r)?, true),
            None => r.to_local(&mesh.cell_id[..nc], &mesh.face_id, mesh.n_interior_faces())?,
        };
        nuclei_state.clone_from(&r.nuclei);
        if let Some(sp) = spray.as_mut() {
            match &r.spray {
                Some(b) => {
                    let env = foehncraft_particles::Env {
                        mesh: mesh0,
                        geo: geo0,
                        loc: &loc,
                    };
                    sp.restore(&env, b).map_err(|e| {
                        crate::diag::err(crate::diag::Diagnostic::new(
                            crate::diag::SPRAY_CONFIG,
                            format!(
                                "{}: the spray state of the restart file: {e:#}",
                                path.display()
                            ),
                        ))
                    })?;
                }
                None => {
                    lg.note("the restart file holds no spray state: the run starts without parcels")
                }
            }
        }
        if let Some((old, clock, dt_next, scheme)) = r.transient.clone() {
            if scheme != time0.scheme {
                lg.note(&format!(
                    "the restart file was written with {}, the case runs {}",
                    scheme.label(),
                    time0.scheme.label()
                ));
            }
            // the refresh plans before any hierarchy is replayed (D498;
            // the turbulence state replays its own in `load`)
            fl.restore_multigrid_seeds(&r.multigrid)?;
            fl.load(&r.state)?;
            fl.compressible_loaded(&r.state)?;
            // the dispersed phases of the two-fluid model (MP5a)
            crate::twofluid::restore(&mut fl, r.two_fluid.as_ref(), path)?;
            // α, the densities of the levels and the phase change (L3)
            fl.restore_vof(r.vof.as_ref(), path)?;
            // the Lagrangian averages of the dynamic subgrid procedure
            crate::les::restore(&mut fl, r.les_dynamic.as_ref());
            crate::les_interface::restore(&mut fl, r.les_k.as_ref())?;
            // the mass of a closed volume, p₀ and the densities of the
            // levels (engine stage EN1; a file without them continues
            // from the density of its temperature)
            match (fl.density.as_deref_mut(), r.density.as_ref()) {
                (Some(d), Some(dr)) => {
                    d.restore(dr)?;
                    fl.refresh_density()?;
                }
                (Some(_), None) => {
                    return Err(crate::diag::err(
                        crate::diag::Diagnostic::new(
                            crate::diag::ENE_UNSUPPORTED,
                            format!(
                                "the restart file {} holds no state of a variable density (p₀, \
                                 the mass in the domain, the density of the time levels): a run \
                                 with a constant density wrote it",
                                path.display()
                            ),
                        )
                        .key("run.restart"),
                    ));
                }
                _ => {}
            }
            // the all-speed form (step 33, stage AS4c): its levels, the
            // shock flux and the multigrid of its pressure matrix
            fl.compressible_restore(r.all_speed.as_ref(), r.amg_setups, path, false)?;
            tr.restore(&mut fl, &old, clock)?;
            crate::cht::load_restart(&mut fl, r.cht.as_ref(), path)?;
            // the body force of the loaded temperature: the next step reads
            // it before the energy equation refreshes it
            fl.refresh_buoyancy()?;
            cycle_state = r.cht.as_ref().and_then(|c| c.cycle.clone());
            frozen_state = r.cht.as_ref().and_then(|c| c.frozen.clone());
            if (cycle_state.is_some() || frozen_state.is_some()) && !same {
                bail!(
                    "{}: the restart file holds the state of the {}, which follows the cell \
                     and face order of the run that wrote it; the case has another cell or face \
                     order",
                    path.display(),
                    if cycle_state.is_some() {
                        "cycle-averaged loop"
                    } else {
                        "frozen-flow march"
                    }
                );
            }
            fl.iteration = r.iteration;
            if let Some(m) = &r.amg_matrix {
                fl.restore_amg(m, r.amg_setups)?;
            }
            if !same {
                let m = "note: the restart file has another cell or face order; the fields were mapped \
                     by identity and the multigrid rebuilt (the continuation is not bit-identical)";
                lg.note(m.trim_start_matches("note: "));
                warnings.push(crate::diag::Diagnostic::new(
                    crate::diag::RUN_RESTART_MAPPED,
                    m,
                ));
            }
            if !time0.adaptive {
                dt = dt0;
            } else {
                dt = dt_next;
            }
            lg.note(&format!(
                "restart from {} at step {}, t = {:.6e} s",
                path.display(),
                clock.step,
                clock.time
            ));
            restart_from = Some(path.display().to_string());
        } else {
            // a steady restart file: its fields (velocity, pressure,
            // turbulence) are the start fields of the run at `start_time`,
            // with no older time levels, as after an initial condition
            fl.load(&r.state)?;
            fl.compressible_loaded(&r.state)?;
            // (refused: a steady file holds no volume fraction)
            fl.restore_vof(r.vof.as_ref(), path)?;
            crate::cht::load_restart(&mut fl, r.cht.as_ref(), path)?;
            fl.refresh_buoyancy()?;
            // the all-speed form (stage AS4c): the density of the loaded
            // pressure, and the shock flux that the face memory leaves out
            fl.compressible_restore(r.all_speed.as_ref(), r.amg_setups, path, true)?;
            // the dispersed phases, of which a steady file knows nothing,
            // start with the liquid (as after an initial condition)
            crate::twofluid::start_with_liquid(&mut fl)?;
            af.update(&case, smesh, sgeo, &mut fl, time0.start_time)?;
            tv.update(&case, smesh, sgeo, &mut fl, time0.start_time)?;
            if let Some(sy) = sy.as_mut() {
                sy.update(&mut fl, time0.start_time)?;
            }
            if let Some(sp) = spray.as_ref() {
                crate::spray::start_room(
                    &mut fl,
                    sp,
                    &foehncraft_particles::Env {
                        mesh: mesh0,
                        geo: geo0,
                        loc: &loc,
                    },
                )?;
            }
            tr.start(&mut fl)?;
            lg.note(&format!(
                "start from the steady solution of {} (iteration {}) at t = {:.6e} s",
                path.display(),
                r.iteration,
                time0.start_time
            ));
        }
    } else {
        // a bed in the start state leaves the gas its pores
        if let Some(sp) = spray.as_ref() {
            crate::spray::start_room(
                &mut fl,
                sp,
                &foehncraft_particles::Env {
                    mesh: mesh0,
                    geo: geo0,
                    loc: &loc,
                },
            )?;
        }
        let (u, p) = match analytic0.filter(|a| a.is_transient() || case.initial.from_analytic) {
            Some(a) => {
                let mut u = Soa3::zeros(nc);
                let mut p = vec![0.0; nc];
                for (c, pc) in p.iter_mut().enumerate() {
                    let x = geo.cell_centroid[c];
                    u.set(c, a.velocity(x));
                    *pc = a.pressure(x);
                }
                (u, p)
            }
            None => {
                let u0 = case.initial.uniform_velocity();
                (
                    Soa3 {
                        x: vec![u0[0]; nc],
                        y: vec![u0[1]; nc],
                        z: vec![u0[2]; nc],
                    },
                    vec![
                        // (a closed domain of the all-speed form has no
                        // reference cell, BC015: its pressure level is that
                        // of its mass, so the start pressure gives the mass;
                        // stage AS7, the closed vessel V12)
                        if reference_cell.is_some() && !crate::compressible::wanted(&case) {
                            case.pressure.reference_value
                        } else {
                            case.initial.uniform_pressure()
                        };
                        nc
                    ],
                )
            }
        };
        // the start values of the regions and parts (D238)
        let analytic_start = analytic0
            .filter(|a| a.is_transient() || case.initial.from_analytic)
            .is_some();
        let (u, p) = match (!analytic_start)
            .then(|| {
                crate::start::initial_flow(
                    &case,
                    mesh,
                    geo,
                    case.initial.uniform_velocity(),
                    p[0],
                    // the all-speed form takes its start pressure as given
                    // (a closed volume keeps the mass of that field); a
                    // start pressure expression was dropped there before
                    // (stage RV4)
                    reference_cell.is_some() && !crate::compressible::wanted(&case),
                )
            })
            .transpose()?
            .flatten()
        {
            Some((u, p, lines)) => {
                start_values = lines;
                (u, p)
            }
            None => (u, p),
        };
        start_values.extend(crate::start::temperature_report(&case, mesh, geo)?);
        start_values.extend(crate::start::turbulence_report(&case));
        if !start_values.is_empty() {
            for n in crate::start::notes(&start_values) {
                lg.note(n.as_str());
            }
        }
        af.update(&case, smesh, sgeo, &mut fl, time0.start_time)?;
        tv.update(&case, smesh, sgeo, &mut fl, time0.start_time)?;
        if let Some(sy) = sy.as_mut() {
            sy.update(&mut fl, time0.start_time)?;
        }
        match &on {
            // computed on the whole mesh, each rank its cells (W5)
            Some(o) => {
                let u = Soa3 {
                    x: o.own(&u.x),
                    y: o.own(&u.y),
                    z: o.own(&u.z),
                };
                fl.initialise(&u, &o.own(&p))?;
            }
            None => fl.initialise(&u, &p)?,
        }
        crate::twofluid::start_with_liquid(&mut fl)?;
        if case.initial.potential_flow {
            let it = fl.potential_flow(smesh, sgeo)?;
            lg.note(&format!(
                "start from potential flow (D52): {it} CG iterations"
            ));
        }
        tr.start(&mut fl)?;
    }
    let setup = t_setup.elapsed().as_secs_f64() + acc.as_ref().map_or(0.0, |a| a.setup);
    // the fields of the output: on ranks gathered into the global order
    // (collective), with the global discretisation
    macro_rules! out_sol {
        () => {
            match &on {
                Some(o) => o.solution(&mut fl)?,
                None => Solution {
                    state: fl.state()?,
                    disc: &fl.disc,
                    phys: fl.physics(),
                },
            }
        };
    }
    let first_step = tr.clock.step;

    // monitors
    let bench = case.verification.benchmark;
    let extra = benchmark_points(&case, mesh);
    let probes = Probes::new(&case, &extra, &loc, geo0);
    // conjugate heat transfer (stage 7d6): the probes of the output on the
    // full mesh, with the temperature in the solids (velocity and pressure
    // zero there, as in the fields)
    let full_probes = fl.cht.as_deref().map(|c| {
        let v = c.view.clone();
        let loc = Locator::new(&v.mesh, &v.geo);
        (Probes::new(&case, &extra, &loc, &v.geo), v)
    });
    let probe_temperature = case.energy.is_some();
    // the mass share of crystal of a phase that crystallises (step 41, P4)
    let probe_crystal = crate::crystallisation::phase(&case)?.map(|(_, law)| law);
    // the degree of cure of a phase that cures (step 41, P7)
    let probe_cure = crate::cure::phase(&case)?.is_some();
    let resumed = acc.is_some();
    let cont = (restart_from.is_some() || resumed).then_some(first_step);
    // (the files of the step of an event were written on the mesh before)
    let series_cont = cont.map(|c| if resumed { c + 1 } else { c });
    let hist_dir = out;
    let mut hhead =
        String::from("step,time,dt,cfl,momentum_x,momentum_y,momentum_z,continuity,outer,cg");
    if !case.turbulence.is_laminar() {
        for s in crate::turbulence::equations(case.turbulence.model) {
            let _ = write!(hhead, ",{s}");
        }
    }
    // a pair of columns per scalar equation in the order of the residuals
    // of a step (the species of a mixture too: their columns had no names,
    // so every name after `cg` stood over the wrong column)
    match fl.scalars() {
        Some(sc) => {
            for (residual, first_order) in sc.history_columns() {
                let _ = write!(hhead, ",{residual},{first_order}");
            }
        }
        None => {
            for s in case.scalars.keys() {
                let _ = write!(hhead, ",scalar_{s},first_order_{s}");
            }
            if case.energy.is_some() {
                hhead.push_str(",energy,first_order_energy");
            }
        }
    }
    let vd_csv = crate::density::wanted(&case);
    if vd_csv {
        hhead.push_str(",p0,mass,rho_min,rho_max");
        // the regions of a bundle whose valves close (engine stage EN2)
        for n in (fl.density.as_deref().into_iter()).flat_map(|d| d.region_names()) {
            let _ = write!(hhead, ",p0_{n}");
        }
    }
    if deform.is_some() {
        hhead.push_str(",volume");
    }
    // the crank angle of an engine run, a column of every table (EN3)
    let axis = crate::crank::Axis::of(&case);
    let mut history = History::with_axis(
        axis,
        hist_dir,
        &suffix_name("history", desc, last),
        &crate::case::csv_preamble(
            "history",
            name,
            crate::csvhead::Solve::Transient,
            None,
            &hhead,
        ),
        &hhead,
        cont,
    )?;
    let mut clock = crate::run_timing::RunTiming::new(
        hist_dir,
        if last { "" } else { "_run" },
        name,
        crate::run_timing::Facts {
            unit: "step",
            cells: mesh.n_cells,
            spread: crate::run_timing::spread(mesh),
            ..Default::default()
        },
        &fl.dev.device(),
        cont,
    )?;
    // the heat balance of every step (stage 7d6): what the boundaries and
    // the sources bring in, what each region stores, what goes through
    // the interfaces and the heated or cooled walls of a conjugate case
    let heat_regions: Vec<String> = match fl.cht.as_deref() {
        Some(c) => c.fe.scalars.as_ref().map(|s| s.energy_storage_names()),
        None => fl.scalars.as_ref().map(|s| s.energy_storage_names()),
    }
    .unwrap_or_default();
    let heat_interfaces: Vec<String> = fl
        .cht
        .as_deref()
        .map(|c| {
            let full = &c.view.full_case;
            let walls = c.view.mesh.boundaries.iter().filter(|p| {
                full.boundary_energy.contains_key(&p.name)
                    && matches!(
                        full.boundary.get(&p.name),
                        Some(BoundaryCondition::Wall { .. })
                    )
            });
            // the fluid–solid interfaces and the thin walls between fluids,
            // by their names in the energy equation (a fluid region of its
            // own is `interface-<region>-<solid>`)
            let solid = |r: &String| {
                (full.regions.get(r)).is_some_and(|x| x.kind == crate::materials::RegionKind::Solid)
            };
            let pairs: Vec<String> = (c.fe.scalars.as_ref())
                .map(|s| {
                    (s.energy_interfaces().into_iter())
                        .zip(s.energy_interface_regions())
                        .filter(|(_, r)| !r.iter().all(solid))
                        .map(|(p, _)| p.0)
                        .collect()
                })
                .unwrap_or_default();
            let mut names = c.view.interfaces.clone();
            names.retain(|n| pairs.contains(n));
            for p in pairs {
                if !names.contains(&p) {
                    names.push(p);
                }
            }
            names.extend(walls.map(|p| p.name.clone()));
            names
        })
        .unwrap_or_default();
    let mut heat_relative_max: Option<f64> = acc.as_ref().and_then(|a| a.heat_relative_max);
    let accel_csv = case
        .energy
        .as_ref()
        .is_some_and(|e| e.acceleration.is_some());
    // the moist porous matrices (crate::moisture): the drying curve
    let moist_regions: Vec<String> = crate::moisture::of(&case)
        .map(|(_, m)| m.into_iter().map(|(n, _)| n).collect())
        .unwrap_or_default();
    let mut moisture_csv = if last && !moist_regions.is_empty() {
        let mut head = String::from("step,time");
        for r in &moist_regions {
            let _ = write!(
                head,
                ",{r}_moisture,{r}_moisture_min,{r}_moisture_max,{r}_liquid,{r}_vapour,{r}_latent,\
                 {r}_matrix_temperature,{r}_gas_temperature"
            );
        }
        Some(History::with_axis(
            axis,
            out,
            "moisture.csv",
            &crate::case::csv_preamble(
                "moisture",
                name,
                crate::csvhead::Solve::Transient,
                None,
                &head,
            ),
            &head,
            cont,
        )?)
    } else {
        None
    };
    // melting materials (step 41): the solid and the liquid per region
    let melting_regions: Vec<String> = if last && case.energy.is_some() {
        crate::cht::energy_fields_any(&mut fl)
            .map(|(sc, _)| sc.melting_report().into_iter().map(|r| r.region).collect())
            .unwrap_or_default()
    } else {
        Vec::new()
    };
    let mut melting_csv = if melting_regions.is_empty() {
        None
    } else {
        let mut head = String::from("step,time,energy_solves");
        for r in &melting_regions {
            let _ = write!(
                head,
                ",{r}_liquid_fraction,{r}_liquid_volume,{r}_solid_volume,{r}_latent_heat"
            );
        }
        Some(History::with_axis(
            axis,
            out,
            "melting.csv",
            &crate::case::csv_preamble(
                "melting",
                name,
                crate::csvhead::Solve::Transient,
                None,
                &head,
            ),
            &head,
            cont,
        )?)
    };
    // the pools of melt of a casting (stage M1)
    let casts = case
        .energy
        .as_ref()
        .and_then(|e| e.melting.as_ref())
        .is_some_and(|m| m.casting.is_some());
    let mut casting_csv = if melting_regions.is_empty() || !casts {
        None
    } else {
        let mut head = String::from("step,time");
        for r in &melting_regions {
            let _ = write!(head, ",{r}_pools,{r}_largest_pool");
        }
        Some(History::new(
            out,
            "casting.csv",
            &crate::case::csv_preamble(
                "casting",
                name,
                crate::csvhead::Solve::Transient,
                None,
                &head,
            ),
            &head,
            cont,
        )?)
    };
    // the solute of an alloy (stage M2)
    let solutes = crate::cht::energy_fields_any(&mut fl)
        .and_then(|(sc, _)| sc.solute_report())
        .map_or(0, |r| r.len());
    let mut segregation_csv = if solutes == 0 || solutes != melting_regions.len() {
        None
    } else {
        let mut head = String::from("step,time");
        for r in &melting_regions {
            let _ = write!(head, ",{r}_mean,{r}_min,{r}_max,{r}_deviation");
        }
        Some(History::new(
            out,
            "segregation.csv",
            &crate::case::csv_preamble(
                "segregation",
                name,
                crate::csvhead::Solve::Transient,
                None,
                &head,
            ),
            &head,
            cont,
        )?)
    };
    // the thermal stores (D275, porous plan PM3): stored heat, utilisation,
    // thermocline, and the heat transfer of the channels
    let store_regions: Vec<String> = case
        .regions
        .iter()
        .filter(|(_, r)| r.porous.as_ref().is_some_and(|p| p.storage.is_some()))
        .map(|(n, _)| n.clone())
        .collect();
    let mut storage_csv = if last && case.energy.is_some() && !store_regions.is_empty() {
        let mut head = String::from("step,time");
        for r in &store_regions {
            let _ = write!(
                head,
                ",{r}_stored_heat,{r}_utilisation,{r}_front,{r}_thickness,{r}_matrix_temperature,\
                 {r}_gas_temperature,{r}_exchange,{r}_nusselt,{r}_reynolds"
            );
        }
        Some(History::with_axis(
            axis,
            out,
            "storage.csv",
            &crate::case::csv_preamble(
                "storage",
                name,
                crate::csvhead::Solve::Transient,
                None,
                &head,
            ),
            &head,
            cont,
        )?)
    } else {
        None
    };
    // two fluids: what crystals and curing set free, and what leaves with
    // the volume that a phase gives up
    let heat_released = fl.crystallisation.is_some() || fl.cure.is_some();
    let heat_volume = fl.vof.as_deref().is_some_and(|v| v.keeps_heat());
    let mut heat_csv = if last && !heat_regions.is_empty() {
        let mut head = String::from("step,time,conduction,convection,source,storage");
        if heat_released {
            head.push_str(",released");
        }
        if heat_volume {
            head.push_str(",volume_heat");
        }
        for r in &heat_regions {
            let _ = write!(head, ",{r}_storage");
        }
        for i in &heat_interfaces {
            let _ = write!(head, ",{i}_heat");
        }
        if accel_csv {
            head.push_str(",inertia_scaling");
        }
        head.push_str(",imbalance,relative");
        Some(History::with_axis(
            axis,
            out,
            "heat.csv",
            &crate::case::csv_preamble("heat", name, crate::csvhead::Solve::Transient, None, &head),
            &head,
            cont,
        )?)
    } else {
        None
    };
    // (the sides of a closed seal are walls of some epochs only: the columns
    // stay the same over the events, engine stage EN2)
    let sometimes = crate::seals::patches(&case);
    let walls: Vec<String> = mesh
        .boundaries
        .iter()
        .filter(|p| !sometimes.contains(&p.name))
        .filter(|p| {
            matches!(
                case.boundary.get(&p.name),
                Some(BoundaryCondition::Wall { .. })
            )
        })
        .map(|p| p.name.clone())
        .collect();
    let mut fh = String::from("step,time");
    // rotating machinery (D184): torque per wall and per rotor, shaft power,
    // the machines
    let rotor_names: Vec<String> = crate::rotor::rotors(&case, mesh)
        .into_iter()
        .map(|r| r.name)
        .collect();
    for w in &walls {
        let _ = write!(fh, ",{w}_fx,{w}_fy,{w}_fz");
        if !rotor_names.is_empty() {
            let _ = write!(fh, ",{w}_torque");
        }
    }
    for r in &rotor_names {
        let _ = write!(fh, ",{r}_torque,{r}_power");
        if case
            .sliding
            .iter()
            .any(|m| &crate::rotor::rotor_name(&m.zone) == r)
        {
            let _ = write!(fh, ",{r}_angle");
        }
    }
    for m in &case.output.machines {
        let n = &m.name;
        let _ = write!(fh, ",{n}_flow,{n}_dpt,{n}_head,{n}_power,{n}_efficiency");
    }
    if case.output.coefficients.is_some() {
        fh.push_str(",cd,cl");
    }
    let monitors = last && (!walls.is_empty() || !probes.names.is_empty());
    let mut forces = if monitors {
        Some(History::with_axis(
            axis,
            out,
            "forces.csv",
            &crate::case::csv_preamble("forces", name, crate::csvhead::Solve::Transient, None, &fh),
            &fh,
            cont,
        )?)
    } else {
        None
    };
    // the user monitors (D425 part 3): `monitors.csv` as the run goes, on
    // the schedule of `[monitors] every` or of the other monitors
    let user_mons = if last {
        crate::monitors::Monitors::build(&case, mesh)?
    } else {
        None
    };
    let mut mon_csv = match &user_mons {
        Some(m) => Some(History::with_axis(
            axis,
            out,
            "monitors.csv",
            &m.preamble(name, true),
            &m.csv_head(true),
            cont,
        )?),
        None => None,
    };
    let mut mon_last: Vec<f64> = Vec::new();
    // rotating machinery (D183): the velocity relative to the turning zone
    let frames = crate::derived::Frames::new(&case);
    let mut ph = String::from("step,time");
    for n in &probes.names {
        let _ = write!(ph, ",{n}_u,{n}_v,{n}_w,{n}_p");
        if frames.is_some() {
            let _ = write!(ph, ",{n}_u_rel,{n}_v_rel,{n}_w_rel");
        }
        if probe_temperature {
            let _ = write!(ph, ",{n}_T");
        }
        if probe_crystal.is_some() {
            let _ = write!(ph, ",{n}_crystallinity");
        }
        if probe_cure {
            let _ = write!(ph, ",{n}_cure");
        }
    }
    let mut probe_csv = if monitors && !probes.names.is_empty() {
        Some(History::with_axis(
            axis,
            out,
            "probes.csv",
            &crate::case::csv_preamble("probes", name, crate::csvhead::Solve::Transient, None, &ph),
            &ph,
            cont,
        )?)
    } else {
        None
    };
    // a body that moves the mesh (relief valve stage RV2): its row per step
    let mut body_csv = match deform.as_ref().and_then(|d| d.driven()) {
        Some(b) => {
            if let Some(d) = b.mass_note() {
                lg.warn(&format!("{}: {}", d.code, d.message));
                warnings.push(d);
            }
            // the first step moves the body with the force of the start
            // state (a restart brings back the force it stopped with)
            if b.force.get() == 0.0 {
                let sol = out_sol!();
                b.force
                    .set(b.flow_force(&sol, geo, mesh.n_interior_faces()));
            }
            let head = crate::valve::Driven::csv_head();
            Some(History::with_axis(
                axis,
                out,
                &format!("body_{}.csv", b.body.name),
                &crate::case::csv_preamble(
                    "body",
                    name,
                    crate::csvhead::Solve::Transient,
                    None,
                    head,
                ),
                head,
                cont,
            )?)
        }
        None => None,
    };
    // an elastic structure in the flow (stage MS6): its row per step
    let mut structure_csv = match deform.as_ref().and_then(|d| d.structure()) {
        Some(s) => {
            let head = s.csv_head();
            Some(History::with_axis(
                axis,
                out,
                &format!("structure_{}.csv", s.name),
                &crate::case::csv_preamble(
                    "structure",
                    name,
                    crate::csvhead::Solve::Transient,
                    None,
                    &head,
                ),
                &head,
                cont,
            )?)
        }
        None => None,
    };
    // benchmark histories
    let (mut bt, mut bcd, mut bcl, mut bdp) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    // the conservation ledger (D88, D89, D90 part 4), booked every step
    // from the state at the start or the restart
    let nonorth = case.solver.nonorth_correction;
    let mut bhead = balance::csv_head(
        true,
        !case.turning().is_empty(),
        case.les.is_some(),
        case.les.is_some() && !case.vof.is_empty(),
    );
    // the first-law summary of the domain on every row with a heat balance
    // (with the energy equation)
    let first_law_cols = case.energy.is_some();
    if first_law_cols {
        bhead.push(',');
        bhead.push_str(crate::first_law::CSV_HEAD);
    }
    // the total energy of the all-speed form (step 33, stage AS2) returns
    // the dissipation as heat whatever `viscous_heating` says
    let viscous_heating = case.energy.as_ref().is_some_and(|e| e.viscous_heating)
        || crate::compressible::wanted(&case);
    let mut balance_csv = History::with_axis(
        axis,
        out,
        &suffix_name("balance", desc, last),
        &crate::case::csv_preamble(
            "balance",
            name,
            crate::csvhead::Solve::Transient,
            None,
            &bhead,
        ),
        &bhead,
        cont,
    )?;
    let spray_head = match spray.as_ref() {
        Some(sp) => crate::spray::csv_head(sp),
        None => String::new(),
    };
    let mut spray_csv = if spray.is_some() {
        Some(History::with_axis(
            axis,
            out,
            &suffix_name("spray", desc, last),
            &crate::case::csv_preamble(
                "spray",
                name,
                crate::csvhead::Solve::Transient,
                None,
                &spray_head,
            ),
            &spray_head,
            cont,
        )?)
    } else {
        None
    };
    // a large-eddy simulation of them (step 38, LM3): `les_interface.csv`
    let mut les_csv = if case.vof.is_empty() || case.les.is_none() {
        None
    } else {
        Some(History::with_axis(
            axis,
            out,
            &suffix_name("les_interface", desc, last),
            &crate::case::csv_preamble(
                "les_interface",
                name,
                crate::csvhead::Solve::Transient,
                None,
                crate::les_interface::CSV_HEAD,
            ),
            crate::les_interface::CSV_HEAD,
            cont,
        )?)
    };
    // two fluids by the volume of fluid (L3): `vof.csv`
    let mut vof_csv = if case.vof.is_empty() {
        None
    } else {
        let head = crate::vof::csv_head(&case.vof);
        Some(History::with_axis(
            axis,
            out,
            &suffix_name("vof", desc, last),
            &crate::case::csv_preamble("vof", name, crate::csvhead::Solve::Transient, None, &head),
            &head,
            cont,
        )?)
    };
    let mut mould_csv = match fl.mould.as_deref() {
        Some(m) => {
            let head = m.csv_head();
            Some(History::new(
                out,
                &suffix_name("mould", desc, last),
                &crate::case::csv_preamble(
                    "mould",
                    name,
                    crate::csvhead::Solve::Transient,
                    None,
                    &head,
                ),
                &head,
                cont,
            )?)
        }
        None => None,
    };
    let mut sph_csv = match &sph {
        Some(p) => {
            let head = p.csv_head();
            Some(History::with_axis(
                axis,
                out,
                &suffix_name("sph", desc, last),
                &crate::case::csv_preamble(
                    "sph",
                    name,
                    crate::csvhead::Solve::Transient,
                    None,
                    &head,
                ),
                &head,
                cont,
            )?)
        }
        None => None,
    };
    let mut two_fluid_csv = if case.two_fluid.is_empty() {
        None
    } else {
        let head = crate::twofluid::csv_head(
            case.two_fluid.boiling.is_some(),
            &case
                .two_fluid
                .dispersed()
                .into_iter()
                .map(|g| g.name)
                .collect::<Vec<_>>(),
            case.two_fluid.blending.is_some(),
            case.two_fluid.energy.is_some(),
        );
        Some(History::with_axis(
            axis,
            out,
            &suffix_name("two_fluid", desc, last),
            &crate::case::csv_preamble(
                "two_fluid",
                name,
                crate::csvhead::Solve::Transient,
                None,
                &head,
            ),
            &head,
            cont,
        )?)
    };
    // the nuclei of cavitation (step 36, CV7): their state of the restart
    // file, or the liquid filled with them
    let mut nuclei = crate::nuclei::Run::of(&case, mesh0, geo0, &fl)?;
    let mut nuclei_warned = false;
    if let Some(run) = nuclei.as_mut() {
        let d = foehncraft_particles::nuclei::Domain {
            mesh: mesh0,
            geo: geo0,
            loc: &loc,
        };
        match &nuclei_state {
            Some(b) => run.nuclei.restore(&d, b)?,
            None => {
                if !run.fill(&mut fl, mesh0, geo0, &loc, tr.clock.time)? {
                    nuclei_warned = true;
                    lg.warn(&format!(
                        "{}: [nuclei] max_parcels is reached while the liquid is filled with \
                         nuclei: raise nuclei_per_parcel or max_parcels",
                        crate::diag::NUCLEI_FULL
                    ));
                }
                lg.note(&format!(
                    "{} parcels of nuclei in the liquid at the start (step 36, CV7)",
                    run.nuclei.parcels.len()
                ));
            }
        }
    }
    let mut nuclei_csv = match &nuclei {
        None => None,
        Some(_) => {
            let head = crate::nuclei::CSV_HEAD;
            Some(History::with_axis(
                axis,
                out,
                &suffix_name("nuclei", desc, last),
                &crate::case::csv_preamble(
                    "nuclei",
                    name,
                    crate::csvhead::Solve::Transient,
                    None,
                    head,
                ),
                head,
                cont,
            )?)
        }
    };
    let mut nuclei_paths = match &case.nuclei {
        Some(n) if n.paths > 0 => {
            use std::io::Write as _;
            let mut f =
                std::io::BufWriter::new(std::fs::File::create(out.join("nuclei_paths.csv"))?);
            writeln!(f, "time,id,x,y,z,diameter,pressure,wall_speed")?;
            Some(f)
        }
        _ => None,
    };
    let mut cavitation_csv = if case.two_fluid.cavitation.is_none() {
        None
    } else {
        let head = crate::twofluid::CAVITATION_CSV_HEAD;
        Some(History::with_axis(
            axis,
            out,
            &suffix_name("cavitation", desc, last),
            &crate::case::csv_preamble(
                "cavitation",
                name,
                crate::csvhead::Solve::Transient,
                None,
                head,
            ),
            head,
            cont,
        )?)
    };
    let mut erosion_csv = if case
        .two_fluid
        .cavitation
        .as_ref()
        .is_none_or(|c| c.erosion.is_none())
    {
        None
    } else {
        let head = crate::twofluid::EROSION_CSV_HEAD;
        Some(History::with_axis(
            axis,
            out,
            &suffix_name("erosion", desc, last),
            &crate::case::csv_preamble(
                "erosion",
                name,
                crate::csvhead::Solve::Transient,
                None,
                head,
            ),
            head,
            cont,
        )?)
    };
    // a flamelet table (stage H2c): the start fields take the table's
    // temperature and species at their Z and C
    if let Some(ch) = chem.as_mut()
        && case.run.restart.is_none()
    {
        ch.start(&mut fl)?;
    }
    let mut chem_csv = match (&chem, &case.species) {
        (Some(_), Some(sp)) => {
            let names = crate::species::Resolved::of(sp)?.names;
            let head = crate::chemistry::flow::Chemistry::csv_head(&names);
            Some(History::with_axis(
                axis,
                out,
                &suffix_name("chemistry", desc, last),
                &crate::case::csv_preamble(
                    "chemistry",
                    name,
                    crate::csvhead::Solve::Transient,
                    None,
                    &head,
                ),
                &head,
                cont,
            )?)
        }
        _ => None,
    };
    let mut fog_csv = match &fog {
        Some(_) => Some(History::with_axis(
            axis,
            out,
            &suffix_name("fog", desc, last),
            &crate::case::csv_preamble(
                "fog",
                name,
                crate::csvhead::Solve::Transient,
                None,
                crate::fog::Fog::csv_head(),
            ),
            crate::fog::Fog::csv_head(),
            cont,
        )?),
        None => None,
    };
    // the cylinder of an engine (engine stage EN3): `engine.csv`
    let cylinder = if last {
        crate::crank::Cylinder::new(&case, deform.as_ref().and_then(|d| d.bundle()), mesh0, geo0)?
    } else {
        None
    };
    let mut engine_csv = match &cylinder {
        Some(c) => {
            lg.line(&format!(
                "the cylinder ([engine.cylinder]): {} of {} cells{}, engine.csv",
                c.n_cells(),
                mesh0.n_cells,
                if c.closed { ", closed" } else { "" }
            ));
            Some(History::with_axis(
                axis,
                out,
                "engine.csv",
                &c.preamble(name),
                crate::crank::HEADER,
                cont,
            )?)
        }
        None => None,
    };
    let mut spray_lost_warned = false;
    // the two-way coupling over the run and of the last step (SP2)
    let mut spray_coupling: Option<crate::spray::CouplingSummary> = None;
    let mut spray_step: Option<crate::spray::StepCoupling> = None;
    let mut coupling_warned = false;
    let mut limiter_warned = false;
    let mut reports = (last && !datum_built.is_empty())
        .then(|| crate::datum::Reports::new(datum_built, out, name, cont));
    let mut nozzles = if last {
        crate::nozzle::Nozzles::new(
            &case,
            mesh,
            geo,
            &fl,
            tr.clock.time,
            Some((out, name, cont)),
        )?
    } else {
        None
    };
    let mut series = last.then(|| crate::series::Series::new(out, name, series_cont));
    // the injector devices (D345): written once, listed as static
    if last && let Some(p) = crate::spray::write_devices(&case.spray, out)? {
        lg.note(&format!("injector devices: {}", p.display()));
        if let Some(s) = series.as_mut() {
            s.set_static("devices", &p)?;
        }
    }
    // the statistics of D71 (the final solve of a sweep only)
    let stat_cfg = case.output.statistics.clone().filter(|_| last);
    let stat_start = stat_cfg
        .as_ref()
        .map(|c| c.start.unwrap_or(time0.start_time).max(tr.clock.time));
    if let (Some(c), Some(s0)) = (&stat_cfg, stat_start)
        && restart_from.is_some()
        && c.start.unwrap_or(time0.start_time) < s0
    {
        lg.note(&format!(
            "statistics (D71) start at the restart time {s0:.6e} s: the averages \
             of the earlier run are not continued"
        ));
    }
    let mut stat_series = stat_cfg.as_ref().map(|_| {
        let mut names = Vec::new();
        for n in &probes.names {
            for c in ["u", "v", "w", "p"] {
                names.push(format!("probes.{n}.{c}"));
            }
        }
        if case.output.coefficients.is_some() {
            names.push("coefficients.cd".into());
            names.push("coefficients.cl".into());
        }
        crate::statistics::Series::new(names)
    });
    // the transported fields of the statistics: the scalars, the species
    // and the temperature, as the solver names them
    let stat_scalars: Vec<String> = fl.scalars().map(|s| s.names()).unwrap_or_default();
    let mut stat_fields = stat_cfg.as_ref().filter(|c| c.fields).map(|_| {
        let mut names: Vec<String> = ["velocity_x", "velocity_y", "velocity_z", "pressure"]
            .map(String::from)
            .into();
        let mut pairs = vec![
            (0, 1, "covariance_velocity_xy".to_string()),
            (1, 2, "covariance_velocity_yz".to_string()),
            (0, 2, "covariance_velocity_xz".to_string()),
        ];
        if !case.turbulence.is_laminar() {
            names.push("k".into());
        }
        for sname in &stat_scalars {
            let i = names.len();
            names.push(sname.clone());
            for (j, c) in ["x", "y", "z"].into_iter().enumerate() {
                pairs.push((j, i, format!("covariance_velocity_{c}_{sname}")));
            }
        }
        crate::statistics::FieldMoments::new(names, pairs, mesh.n_cells)
    });
    // the spectra along the homogeneous directions (step 37, LES2)
    let mut stat_spectra: Vec<crate::homogeneous::Spectra> = match stat_cfg.as_ref() {
        Some(c) if c.spectra => c
            .homogeneous
            .iter()
            .map(|&a| crate::homogeneous::Spectra::new(&geo.cell_centroid[..mesh.n_cells], a))
            .collect::<Result<_>>()?,
        _ => Vec::new(),
    };
    let mut ledger = {
        let mut sol = out_sol!();
        // a state loaded on a deforming mesh (a restart from a file, the
        // hand-over at an event) has the flux of its moving walls and not
        // the grid flux of the step that ended: the books start from
        // walls that are tight
        if let Some(d) = deform.as_ref() {
            let g = d.tight_walls(
                sol.phys.grid_flux.as_deref().map(Vec::as_slice),
                &sol.state.mass_flux,
            );
            sol.phys.grid_flux = Some(std::sync::Arc::new(g));
        }
        let mut r = balance::rates(&sol, mesh, geo, &case, &mom_kind, &geo.cell_volume, nonorth);
        crate::moisture::book_mass(&mut r, &fl);
        if let Some(f) = fog.as_ref() {
            f.book(&mut r, &fl, 0.0);
        }
        if let Some(sp) = spray.as_ref().filter(|s| s.config().coupling.two_way()) {
            let gm = crate::spray::gas_momentum(&sol, &geo.cell_volume);
            crate::spray::book(
                &mut r,
                sp,
                None,
                dt,
                gm,
                case.energy.is_some(),
                crate::fog::hands_over(&case),
            );
        }
        match acc.as_mut() {
            // after an event: the next step is booked from the state on
            // this mesh; what the transfer took of the kinetic energy
            // stays in the storage of the run (numerical dissipation, D90)
            Some(a) => {
                let mut l = std::mem::take(&mut a.ledger);
                l.hand_over(r);
                l
            }
            None => Ledger::start(r, tr.clock.time, first_step, case.balance.tolerance_energy),
        }
    };
    let mut last_balance = acc.as_mut().and_then(|a| a.last_balance.take());
    // the thermal accounts summed over the run (the first-law summary of
    // the run) and the time of their last sample
    let mut heat_run = acc
        .as_mut()
        .map(|a| std::mem::take(&mut a.heat_run))
        .unwrap_or_default();
    let mut heat_t_prev = acc.as_ref().map_or(tr.clock.time, |a| a.heat_t_prev);
    let mut first_cfl = acc.as_ref().and_then(|a| a.first_cfl);
    let mut balance_warned = acc.as_ref().is_some_and(|a| a.balance_warned);

    let ts = Instant::now();
    let mut cols = crate::logcols::Columns::build(&case, mesh, geo, &loc, true)?;
    let exchangers = crate::exchanger::Exchangers::new(&mut fl, &case, mesh)?;
    let mut table = cols.table("Step", case.log.style, case.log.header_every);
    if steer.record.on() {
        steer.record.row(&cols.record_header("step", "Step"));
    }
    if !resumed {
        lg.frame(&crate::console::Frame::new(format!(
            "Time steps ({}, {})",
            crate::logblocks::spelled(&case.solver.algorithm(true)).to_uppercase(),
            case.time.unwrap_or_default().scheme.label()
        )));
        lg.line("");
        if !case.log.detail.rows() {
            lg.note(
                "the table is not shown ([log] detail = \"summary\"); run.jsonl holds every row",
            );
        }
    }
    lg.sync(&mut steer.record);
    let mut stopped = false;
    let (mut dt_min, mut dt_max) = acc.as_ref().map_or((f64::INFINITY, 0.0f64), |a| a.dt_range);
    let mut cfl_max = acc.as_ref().map_or(0.0f64, |a| a.cfl_max);
    let (mut outer_sum, mut cg_sum, mut nsteps) =
        acc.as_ref().map_or((0usize, 0usize, 0usize), |a| a.sums);
    let mut rejected = acc.as_ref().map_or(0usize, |a| a.rejected);
    let mass_start_before = acc.as_ref().and_then(|a| a.mass_start);
    // the largest closure of the space conservation law of a step (MS0)
    let mut gcl_worst = acc.as_ref().map_or(0.0_f64, |a| a.gcl_worst);
    // the wall time of the mesh motion and the rebuild of the solver on the
    // moved mesh (on a GPU the host part of a step, relief valve stage RV2g)
    let mut motion_secs = acc.as_ref().map_or(0.0_f64, |a| a.motion_secs);
    let mut last_rep = acc
        .as_mut()
        .map(|a| std::mem::take(&mut a.last_rep))
        .unwrap_or_default();
    let mut sched = acc
        .as_mut()
        .map(|a| std::mem::take(&mut a.sched))
        .unwrap_or_default();
    let secs_before = acc.as_ref().map_or(0.0, |a| a.secs);
    // the events of the run (engine stage EN1): `events.csv`, a row per
    // hand-over
    if let Some(rec) = event_record.take() {
        carry.events.push(rec);
        if lead && last {
            crate::handover::write_events(out, &carry.events)?;
        }
    }
    drop(acc);
    // the thermal acceleration of the solids (D213)
    let mut accel = match case.energy.as_ref().and_then(|e| e.acceleration.clone()) {
        Some(a) => crate::acceleration::Controller::new(&mut fl, &a, tr.clock.time)?,
        None => None,
    };
    // the cycle-averaged coupling of a periodic flow with its solids (D204)
    let mut cycle = match case.energy.as_ref().and_then(|e| e.cycle.clone()) {
        Some(c) => Some(crate::cycle::Controller::new(
            &mut fl,
            &c,
            tr.clock.time,
            dt,
            crate::case::dimension(&case),
            case.time.as_ref().and_then(|t| t.end_time),
        )?),
        None => None,
    };
    match (&mut cycle, &cycle_state) {
        (Some(c), Some(b)) => c.restore(&mut fl, b, tr.clock.time + dt)?,
        (None, Some(_)) => lg.note(
            "the restart file holds the state of a cycle-averaged loop; the case runs without \
             [energy.cycle], so the run continues fully coupled",
        ),
        _ => {}
    }
    // the frozen-flow march of a transient conjugate run (D118)
    let mut frozen = match case.energy.as_ref().and_then(|e| e.frozen_flow.clone()) {
        Some(f) => {
            let c = crate::frozen::Controller::new(
                &mut fl,
                &f,
                case.buoyancy.model != crate::buoyancy::Model::None,
                tv.boundary || tv.source || !af.faces.is_empty(),
                tr.clock.time,
            )?;
            for l in c.start_lines() {
                lg.line(&l);
            }
            Some(c)
        }
        None => None,
    };
    match (&mut frozen, &frozen_state) {
        (Some(c), Some(b)) => c.restore(b)?,
        (None, Some(_)) => lg.note(
            "the restart file holds the state of a frozen-flow march; the case runs without \
             [energy.frozen_flow], so the run continues fully coupled",
        ),
        _ => {}
    }
    // the state at the start (at an event and in a continued run its row is
    // there already)
    if let (None, Some(c), Some(f)) = (cont, &cylinder, engine_csv.as_mut()) {
        let sol = out_sol!();
        let geo = current(&work, &deform, mesh0, geo0).1;
        let s = c.sample(&sol, geo, &pressure_base(&case, &fl), low_mach(&fl));
        f.row(&c.row(first_step, tr.clock.time, &s));
    }
    loop {
        // [[schedule]] (D128): the entries due before this step
        if !case.schedule.is_empty() {
            let restarted = case.run.restart.is_some();
            let p = crate::schedule::Position {
                n: tr.clock.step + 1,
                time: tr.clock.time,
                tol: 1e-6 * dt,
            };
            if let Some(old) =
                crate::case::schedule_step(&mut case, &mut fl, lg, steer, &mut sched, p, restarted)?
                && let (Some(a), Some(b)) = (old.time, case.time)
                && a.time_step != b.time_step
                && !b.adaptive
            {
                dt = b.time_step;
            }
        }
        let t = case.time.context("[time]")?;
        let step = tr.clock.step;
        if t.steps.is_some_and(|n| step >= n) {
            break;
        }
        // the frozen-flow march (D118): an energy-only step of its own size
        let frozen_step = frozen.as_ref().is_some_and(|f| f.frozen());
        let mut h = match &frozen {
            Some(f) if frozen_step => f.time_step(),
            _ => dt,
        };
        // D66: land on the next scheduled output time; when it lies within
        // two steps, in two equal steps, so that no step gets shorter than
        // half the planned one (not with a sliding mesh, whose step is the
        // time that the rotor needs for its sectors: the outputs of a
        // schedule in time come with the step that reaches them)
        let t0 = tr.clock.time;
        let tol = 1e-6 * h;
        if slide.is_none()
            && let Some(te) = schedules(&case)
                .iter()
                .filter_map(|s| s.next(t0, tol))
                .reduce(f64::min)
        {
            let rest = te - t0;
            if rest <= h + tol {
                h = rest;
            } else if rest < 2.0 * h {
                h = 0.5 * rest;
            }
        }
        // D128: land on the time of the next scheduled change as well
        if slide.is_none()
            && let Some(te) = sched.next_time(&case, t0, tol)
        {
            let rest = te - t0;
            if rest <= h + tol {
                h = rest;
            } else if rest < 2.0 * h {
                h = 0.5 * rest;
            }
        }
        if let Some(end) = t.end_time {
            let rest = end - tr.clock.time;
            if slide.is_some() {
                // whole steps (checked when the sliding mesh was set up)
                if rest < 0.5 * dt {
                    break;
                }
            } else {
                if rest <= 1e-9 * dt {
                    break;
                }
                if h > rest || rest - h < 1e-6 * h {
                    h = rest;
                }
            }
        }
        // engine stage EN1: a step lands on the event that ends the epoch
        // of this mesh (as on an output time); at the event the segment
        // ends and leaves its state for the hand-over
        if let Some(te) = deform.as_ref().and_then(|d| d.event_time()) {
            let rest = te - t0;
            if rest <= 1e-9 * dt {
                history.flush()?;
                balance_csv.flush()?;
                for f in [
                    &mut heat_csv,
                    &mut moisture_csv,
                    &mut storage_csv,
                    &mut forces,
                    &mut probe_csv,
                    &mut engine_csv,
                    &mut mon_csv,
                ]
                .into_iter()
                .flatten()
                {
                    f.flush()?;
                }
                let mut rs = restart_of(
                    &mut fl,
                    &tr,
                    smesh_of(&on, &work, &deform, mesh0, geo0).0,
                    name,
                    dt,
                    None,
                    None,
                    on.as_ref(),
                )?;
                rs.geometry = deform
                    .as_ref()
                    .map(crate::motion::Deforming::restart_geometry);
                let p0 = fl
                    .density
                    .as_deref()
                    .filter(|d| d.is_closed())
                    .map(|d| d.p0);
                let d = deform.take().context("the deforming mesh")?;
                carry.acc = Some(Acc {
                    case: case.clone(),
                    sched: std::mem::take(&mut sched),
                    dt,
                    setups_past: (
                        setups_past.0 + fl.amg_setups,
                        setups_past.1 + fl.sweep_setups,
                    ),
                    setup,
                    secs: secs_before + ts.elapsed().as_secs_f64(),
                    dt_range: (dt_min, dt_max),
                    cfl_max,
                    sums: (outer_sum, cg_sum, nsteps),
                    rejected,
                    gcl_worst,
                    motion_secs,
                    first_cfl,
                    heat_run: std::mem::take(&mut heat_run),
                    heat_t_prev,
                    heat_relative_max,
                    ledger: std::mem::take(&mut ledger),
                    last_balance: last_balance.take(),
                    balance_warned,
                    start_values: std::mem::take(&mut start_values),
                    restart_from: restart_from.take(),
                    volume_ratio: d.volume_ratio,
                    last_rep: std::mem::take(&mut last_rep),
                    mass_start: mass_start_before
                        .or_else(|| fl.density.as_deref().map(|d| d.start_mass(on.as_ref()))),
                });
                carry.left = Some(Left {
                    restart: rs,
                    deform: d,
                    p0,
                });
                return Ok(None);
            }
            if rest <= h + tol {
                h = rest;
            } else if rest < 2.0 * h {
                h = 0.5 * rest;
            }
        }
        // D182 variant B: the mesh of the end of the step, the solver built
        // on it
        if let Some((imp, _)) = &imprint {
            let next = imp.working(mesh0, geo0, t0 + h)?;
            let prev = work.as_ref().context("the mesh of the rotor angle")?;
            let map = crate::sliding::face_map(prev, &next);
            // the mesh of the old angle has done its part
            drop(work.take());
            let d = turning_distance.as_mut().map(|(twd, _)| {
                twd.at_angles(&next.angles, &next.geo.cell_centroid[..next.mesh.n_cells])
            });
            let (nfl, ntr) = match on.as_ref() {
                None => rebuild_flow(
                    &case,
                    &tv,
                    &target,
                    reference_cell,
                    (&next.mesh, &next.geo),
                    Some(&map),
                    t0 + h,
                    &mut fl,
                    &tr,
                    d,
                    &[],
                    true,
                )?,
                Some(o) => {
                    let (no, nfl, ntr) = rebuild_on_ranks(
                        &case,
                        &tv,
                        &target,
                        reference_cell,
                        &next,
                        &map,
                        t0 + h,
                        &mut fl,
                        &tr,
                        d,
                        o,
                    )?;
                    on = Some(no);
                    (nfl, ntr)
                }
            };
            setups_past.0 += fl.amg_setups;
            setups_past.1 += fl.sweep_setups;
            fl = nfl;
            tr = ntr;
            work = Some(next);
        }
        // D91 (stage MS0): the deforming mesh at the end of the step, the
        // solver built on it, the grid of the step attached
        let mut coupled_step = None;
        if let Some(d) = deform.as_mut().filter(|d| d.structure().is_some()) {
            // stage MS6: the whole step, repeated until flow and structure
            // agree
            let (nfl, ntr, closure, report) = couple_step(
                &case,
                &tv,
                &mut af,
                &target,
                reference_cell,
                d,
                t0 + h,
                &mut fl,
                &tr,
                &mut setups_past,
            )?;
            gcl_worst = gcl_worst.max(closure);
            setups_past.0 += fl.amg_setups;
            setups_past.1 += fl.sweep_setups;
            fl = nfl;
            tr = ntr;
            if report.is_ok()
                && let Some(s) = d.structure_mut()
            {
                s.book();
                if !s.last.converged && s.unconverged() == 1 {
                    let m = format!(
                        "structure {}: the coupling of the step to t = {:.6e} s did not reach its \
                         tolerance in {} passes (residual {:.2e} of the displacement of the step){}; \
                         later steps are only counted",
                        s.name,
                        t0 + h,
                        s.last.passes,
                        s.last.residual,
                        if s.folded {
                            ", because the mesh folds on the way there"
                        } else {
                            ""
                        }
                    );
                    lg.warn(&format!("{}: {m}", crate::diag::FSI_UNCONVERGED));
                    warnings.push(crate::diag::Diagnostic::new(
                        crate::diag::FSI_UNCONVERGED,
                        m,
                    ));
                }
            }
            coupled_step = Some(report);
        } else if let Some(d) = deform.as_mut() {
            let motion_clock = Instant::now();
            // relief valve stage RV2: the body first, under the force of
            // the flow of the step before; the nodes follow it
            for e in d.drive(t0 + h) {
                lg.note(&format!(
                    "body {}: {} at t = {:.6e} s, lift {:.4e} m, velocity {:.4e} m/s",
                    d.driven().map_or("", |b| b.body.name.as_str()),
                    e.kind,
                    e.time,
                    e.lift,
                    e.velocity
                ));
            }
            let sealed: Vec<usize> = d
                .driven()
                .map(|b| b.sealed_faces().to_vec())
                .unwrap_or_default();
            let grid = d.advance(t0 + h)?;
            gcl_worst = gcl_worst.max(d.closure(&grid));
            let (nfl, ntr, grid) = match on.as_ref() {
                None => {
                    let (nfl, ntr) = rebuild_flow(
                        &case,
                        &tv,
                        &target,
                        reference_cell,
                        (&d.mesh, &d.geo),
                        None,
                        t0 + h,
                        &mut fl,
                        &tr,
                        None,
                        &sealed,
                        true,
                    )?;
                    (nfl, ntr, grid)
                }
                Some(o) => {
                    let (no, nfl, ntr, grid) = rebuild_deformed_on_ranks(
                        &case,
                        &tv,
                        &target,
                        reference_cell,
                        (&d.mesh, &d.geo),
                        &grid,
                        t0 + h,
                        &mut fl,
                        &tr,
                        o,
                    )?;
                    on = Some(no);
                    (nfl, ntr, grid)
                }
            };
            setups_past.0 += fl.amg_setups;
            setups_past.1 += fl.sweep_setups;
            fl = nfl;
            tr = ntr;
            fl.attach_grid(grid)?;
            motion_secs += motion_clock.elapsed().as_secs_f64();
        }
        let (mesh, geo) = current(&work, &deform, mesh0, geo0);
        let (smesh, sgeo) = match &on {
            Some(o) => (&o.local.mesh, &o.geo),
            None => (mesh, geo),
        };
        // D65: the error estimate, with the tolerances of now (re-read)
        tr.error_control = t
            .error_tolerance
            .filter(|_| t.adaptive)
            .map(|r| ErrorControl {
                relative: r,
                absolute: t.error_absolute,
            });
        let min_dt = t.min_time_step;
        let mut tries = 0;
        let mut spray_passes = None;
        let stepped = loop {
            // (an elastic structure: the step is done)
            if let Some(r) = coupled_step.take() {
                break r;
            }
            af.update(&case, smesh, sgeo, &mut fl, t0 + h)?;
            tv.update(&case, smesh, sgeo, &mut fl, t0 + h)?;
            if let Some(sy) = sy.as_mut() {
                sy.update(&mut fl, t0 + h)?;
            }
            fl.keep_valid()?;
            if let Some(fg) = fog.as_mut() {
                fg.react(&mut fl, h, t0 + h)?;
            }
            if let Some(p) = sph.as_mut() {
                p.before_step(&mut fl, t0, h)?;
            }
            if let Some(p) = &pour {
                p.before_step(&mut fl, t0, h)?;
            }
            let two_way = spray.as_ref().filter(|s| s.config().coupling.two_way());
            let r = match &frozen {
                Some(f) if frozen_step => {
                    tr.energy_step(&mut fl, h, f.restart_levels(), f.iterations())
                }
                // the parcel passes inside the step (SP2, D252)
                _ if two_way.is_some() => {
                    let sp = two_way.context("spray")?;
                    let env = foehncraft_particles::Env {
                        mesh,
                        geo,
                        loc: &loc,
                    };
                    let mut hk = crate::spray::TwoWay::new(
                        sp,
                        env,
                        geo,
                        t0,
                        h,
                        crate::spray::VapourLink::of(&case),
                    );
                    let r = tr.step_with(&mut fl, h, Some(&mut hk));
                    fl.spray_momentum = None;
                    spray_passes = Some(hk.finish());
                    r
                }
                // the reaction step of the cells (SF2b)
                _ if chem.is_some() => {
                    let ch = chem.as_mut().context("chemistry")?;
                    let mut hk = crate::chemistry::flow::Step::new(ch, h, t0 + h);
                    tr.step_with(&mut fl, h, Some(&mut hk))
                }
                _ => tr.step(&mut fl, h),
            };
            // a step whose error exceeds the tolerance is taken back and
            // repeated with a shorter one (at most MAX_REJECTIONS times, and
            // not below min_time_step); with the exponent ½ rather than ⅓,
            // since the estimate falls only as Δt² when Δt gets small
            // against the step before (the error constant of variable-step
            // BDF2 grows as 1/ω)
            if let Ok(rp) = &r
                && let Some(e) = rp.error
                && e > 1.0
                && tries < MAX_REJECTIONS
                && h > min_dt
            {
                tries += 1;
                rejected += 1;
                let hn = (h * (0.9 * e.powf(-0.5)).max(0.2)).max(min_dt);
                lg.note(&format!(
                    "step {} rejected: error {e:.2} of the tolerance at Δt {h:.3e} s, \
                     repeated with Δt {hn:.3e} s",
                    rp.step
                ));
                af.update(&case, smesh, sgeo, &mut fl, t0)?;
                tv.update(&case, smesh, sgeo, &mut fl, t0)?;
                if let Some(sy) = sy.as_mut() {
                    sy.update(&mut fl, t0)?;
                }
                tr.reject(&mut fl)?;
                h = hn;
                continue;
            }
            break r;
        };
        let rp = match stepped {
            Ok(r) => r,
            Err(e) if crate::divergence::is_divergence(&e, &mut fl) => {
                // D63: the last valid state, the snapshot and the report
                lg.line(&crate::console::tagged("error", &format!("{e:#}")));
                let first_error = crate::diag::of_error(&e);
                let spray_runaway = crate::divergence::spray_runaway(&e).copied();
                let ctx = crate::divergence::Context {
                    name,
                    case: &case,
                    at: tr.clock.step + 1,
                    done: nsteps,
                    time: Some(tr.clock.time),
                    dt: Some(h),
                    residuals: fl.diverged.clone().unwrap_or_default(),
                    last_residuals: (nsteps > 0).then_some(last_rep.residuals.clone()),
                    first_courant: first_cfl,
                };
                let prepared = (|| -> Result<(crate::simplec::State, Vec<&'static str>)> {
                    let failed = out_sol!().state;
                    anyhow::ensure!(tr.rewind(&mut fl)?, "no valid state was kept");
                    let mut files = Vec::new();
                    if last && cfg!(feature = "hdf5") && case.output.vtkhdf {
                        let path = out.join("fields_last_valid.vtkhdf");
                        let at = Some((tr.clock.step, Some(tr.clock.time)));
                        if case.fluid_view.is_some() {
                            let st = fl.state()?;
                            let full = crate::cht::full_state(&mut fl, &st)?;
                            write_full_fields(&fl, &full, &path, at)?;
                        } else {
                            let sol = out_sol!();
                            if lead {
                                write_fields(
                                    &case,
                                    &path,
                                    mesh,
                                    geo,
                                    &sol,
                                    case.analytic_at(tr.clock.time).as_ref(),
                                    at,
                                )?;
                            }
                        }
                        files.push("fields_last_valid.vtkhdf");
                    }
                    if last && restart::AVAILABLE && imprint.is_none() {
                        let mut rs = restart_of(
                            &mut fl,
                            &tr,
                            smesh,
                            name,
                            h,
                            cycle.as_ref(),
                            frozen.as_ref(),
                            on.as_ref(),
                        )?;
                        rs.spray = crate::spray::state(spray.as_ref())?;
                        rs.nuclei = nuclei.as_ref().map(|n| n.nuclei.state()).transpose()?;
                        rs.geometry = deform
                            .as_ref()
                            .map(crate::motion::Deforming::restart_geometry);
                        rs.geometry = deform
                            .as_ref()
                            .map(crate::motion::Deforming::restart_geometry);
                        if lead {
                            restart::write(&out.join(crate::divergence::RESTART), &rs)?;
                        }
                        files.push(crate::divergence::RESTART);
                    }
                    Ok((failed, files))
                })();
                let e = match &on {
                    None => crate::divergence::finish(
                        &mut fl,
                        &ctx,
                        mesh,
                        geo,
                        out,
                        prepared,
                        case.log.style,
                        &mut |l| lg.line(l),
                    ),
                    // on ranks the last valid state gathered (W7)
                    Some(o) => {
                        let valid = match &prepared {
                            Ok(_) => o.solution(&mut fl).ok(),
                            Err(_) => None,
                        };
                        crate::divergence::finish_from(
                            valid.as_ref(),
                            &mom_kind,
                            &ctx,
                            mesh,
                            geo,
                            out,
                            prepared,
                            case.log.style,
                            &mut |l| lg.line(l),
                        )
                    }
                };
                let mut hint = fl.unfinished_solves();
                if let Some(r) = spray_runaway {
                    hint = format!("; {r}{hint}");
                }
                let e = crate::divergence::keep_code(&first_error, e, &hint);
                clock.flush()?;
                history.flush()?;
                balance_csv.flush()?;
                if let Some(f) = heat_csv.as_mut() {
                    f.flush()?;
                }
                if let Some(f) = moisture_csv.as_mut() {
                    f.flush()?;
                }
                if let Some(f) = storage_csv.as_mut() {
                    f.flush()?;
                }
                if let Some(f) = two_fluid_csv.as_mut() {
                    f.flush()?;
                }
                if let Some(f) = cavitation_csv.as_mut() {
                    f.flush()?;
                }
                if let Some(f) = erosion_csv.as_mut() {
                    f.flush()?;
                }
                if let Some(z) = nozzles.as_mut() {
                    z.flush()?;
                }
                lg.sync(&mut steer.record);
                steer.record.flush();
                std::fs::write(out.join("flow.log"), &lg.text)?;
                return Err(e);
            }
            Err(e) => return Err(e),
        };
        last_rep = rp.clone();
        if nsteps == 0 {
            first_cfl = Some(rp.cfl);
        }
        nsteps += 1;
        outer_sum += rp.outer;
        cg_sum += rp.residuals.pressure_iterations;
        dt_min = dt_min.min(h);
        dt_max = dt_max.max(h);
        cfl_max = cfl_max.max(rp.cfl);
        let n = rp.step;
        let r = &rp.residuals;
        // the heat balance of the step (stage 7d6)
        // the thermal accounts of the step (domain and regions), for the
        // first-law summary
        let mut step_heat: Vec<balance::Account> = Vec::new();
        let heat_due =
            (heat_csv.is_some() || first_law_cols) && n.is_multiple_of(case.output.history_every);
        let heat = if heat_due {
            let s = crate::scalar::summaries_on(
                &mut fl,
                &case,
                mesh,
                geo,
                crate::case::dimension(&case),
                rp.time,
                on.as_ref(),
            )?;
            let t = s.into_iter().find(|s| s.name == crate::energy::FIELD);
            if let Some(t) = &t
                && let Some(e) = &t.energy
            {
                step_heat.push(balance::thermal_account(e, &t.boundaries));
                step_heat.extend(balance::region_accounts(e, &t.boundaries));
                heat_run.add(&step_heat, rp.time - heat_t_prev);
                heat_t_prev = rp.time;
            }
            let hb = t.as_ref().and_then(|t| t.energy.clone()).map(|e| StepHeat {
                interfaces: heat_interfaces
                    .iter()
                    .map(|i| {
                        t.iter()
                            .flat_map(|t| &t.boundaries)
                            .find(|b| &b.boundary == i)
                            .and_then(|b| b.heat_flow)
                            .unwrap_or(f64::NAN)
                    })
                    .collect(),
                balance: e,
            });
            if let (Some(h), Some(hc)) = (&hb, heat_csv.as_mut()) {
                let e = &h.balance;
                let mut row = format!(
                    "{n},{:e},{:e},{:e},{:e},{:e}",
                    rp.time,
                    e.conduction,
                    e.convection,
                    e.source,
                    e.storage.unwrap_or(0.0)
                );
                for (on, x) in [(heat_released, e.released), (heat_volume, e.volume_heat)] {
                    if on {
                        let _ = write!(row, ",{:e}", x.unwrap_or(0.0));
                    }
                }
                for r in &heat_regions {
                    let v = e
                        .storage_regions
                        .iter()
                        .find(|x| &x.region == r)
                        .map_or(0.0, |x| x.storage);
                    let _ = write!(row, ",{v:e}");
                }
                for q in &h.interfaces {
                    let _ = write!(row, ",{q:e}");
                }
                if accel_csv {
                    let _ = write!(row, ",{:e}", e.inertia_scaling.unwrap_or(0.0));
                }
                let _ = write!(row, ",{:e},{:e}", e.imbalance, e.relative);
                hc.row(&row);
                heat_relative_max = Some(heat_relative_max.unwrap_or(0.0).max(e.relative));
            }
            hb
        } else {
            None
        };
        if let Some(mc) = melting_csv.as_mut()
            && n.is_multiple_of(case.output.history_every)
            && let Some((sc, _)) = crate::cht::energy_fields_any(&mut fl)
        {
            let mut row = format!("{n},{:e},{}", rp.time, sc.melt().map_or(0, |m| m.passes));
            for r in sc.melting_report() {
                let _ = write!(
                    row,
                    ",{:e},{:e},{:e},{:e}",
                    r.liquid_fraction, r.liquid_volume, r.solid_volume, r.latent_heat
                );
            }
            mc.row(&row);
        }
        if let Some(mc) = segregation_csv.as_mut()
            && n.is_multiple_of(case.output.history_every)
            && let Some((sc, _)) = crate::cht::energy_fields_any(&mut fl)
            && let Some(regions) = sc.solute_report()
        {
            let mut row = format!("{n},{:e}", rp.time);
            for r in &regions {
                let [lo, hi] = r.range;
                let _ = write!(row, ",{:e},{lo:e},{hi:e},{:e}", r.mean, r.deviation);
            }
            mc.row(&row);
        }
        if let Some(mc) = casting_csv.as_mut()
            && n.is_multiple_of(case.output.history_every)
            && let Some((sc, _)) = crate::cht::energy_fields_any(&mut fl)
            && let Some((pools, _)) = sc.casting_report()
        {
            let mut row = format!("{n},{:e}", rp.time);
            for p in &pools {
                let _ = write!(row, ",{},{:e}", p.count, p.largest);
            }
            mc.row(&row);
        }
        if let Some(mc) = moisture_csv.as_mut()
            && n.is_multiple_of(case.output.history_every)
            && let Some(sc) = fl.scalars.as_ref()
        {
            let tg = sc.energy_temperature(fl.dev.as_mut())?;
            if let Some(pm) = sc.porous_matrix() {
                let rep = pm.report(&tg);
                let mut row = format!("{n},{:e}", rp.time);
                for r in &moist_regions {
                    if let Some(p) = rep.iter().find(|p| &p.region == r) {
                        let _ = write!(
                            row,
                            ",{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
                            p.moisture_mean.unwrap_or(0.0),
                            p.moisture_min.unwrap_or(0.0),
                            p.moisture_max.unwrap_or(0.0),
                            p.liquid.unwrap_or(0.0),
                            p.vapour.unwrap_or(0.0),
                            p.latent.unwrap_or(0.0),
                            p.matrix_mean,
                            p.gas_mean
                        );
                    }
                }
                mc.row(&row);
            }
        }
        if let Some(sc_csv) = storage_csv.as_mut()
            && n.is_multiple_of(case.output.history_every)
            && let Some((sc, dev)) = crate::cht::energy_fields_any(&mut fl)
        {
            let tg = sc.energy_temperature(dev)?;
            if let Some(pm) = sc.porous_matrix() {
                let rep = pm.report(&tg);
                let mut row = format!("{n},{:e}", rp.time);
                for r in &store_regions {
                    if let Some(p) = rep.iter().find(|p| &p.region == r) {
                        let st = p.storage.unwrap_or_default();
                        let _ = write!(
                            row,
                            ",{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
                            st.stored_heat,
                            st.utilisation,
                            st.front,
                            st.thickness,
                            p.matrix_mean,
                            p.gas_mean,
                            p.exchange,
                            p.nusselt_mean.unwrap_or(f64::NAN),
                            p.reynolds_mean.unwrap_or(f64::NAN)
                        );
                    }
                }
                sc_csv.row(&row);
            }
        }
        if let Some(acc) = accel.as_mut() {
            for l in acc.after_step(&mut fl, rp.time, rp.time - t0)? {
                lg.line(&l);
                steer.event(crate::diag::ACC_PHASE, n, &l);
            }
        }
        if let Some(fz) = frozen.as_mut() {
            for l in fz.after_step(&mut fl, &rp, frozen_step)? {
                lg.line(&l);
                steer.event(crate::diag::FRZ_PHASE, n, &l);
            }
        }
        let mut cycle_done = false;
        if let Some(cy) = cycle.as_mut() {
            for l in cy.after_step(&mut fl, rp.time, rp.time - t0)? {
                lg.line(&l);
                steer.event(crate::diag::CYC_PHASE, n, &l);
            }
            // a transient solid phase: the solids have marched past the
            // end of the fluid phase, the clock follows (whole periods)
            if let Some(j) = cy.take_jump() {
                tr.clock.time += j;
            }
            cycle_done = cy.done();
        }
        if n.is_multiple_of(case.output.history_every) {
            let mut sc = String::new();
            for x in &r.turbulence.residual {
                let _ = write!(sc, ",{x:e}");
            }
            for (x, k) in r.scalars.residual.iter().zip(&r.scalars.first_order) {
                let _ = write!(sc, ",{x:e},{k}");
            }
            if let (true, Some(d)) = (vd_csv, fl.density.as_deref()) {
                let [p0, mass, lo, hi] = d.history_values(on.as_ref());
                let _ = write!(sc, ",{p0:e},{mass:e},{lo:e},{hi:e}");
                for p in d.region_values() {
                    let _ = write!(sc, ",{p:e}");
                }
            }
            if let Some(d) = &deform {
                let _ = write!(sc, ",{:e}", d.volume());
            }
            history.row(&format!(
                "{n},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{},{}{sc}",
                rp.time,
                h,
                rp.cfl,
                r.momentum[0],
                r.momentum[1],
                r.momentum[2],
                r.continuity,
                rp.outer,
                r.pressure_iterations
            ));
            if steer.record.on() {
                let mut row = serde_json::json!({
                    "type": "step",
                    "step": n,
                    "time": rp.time,
                    "dt": h,
                    "cfl": rp.cfl,
                    "momentum": r.momentum,
                    "continuity": r.continuity,
                    "outer": rp.outer,
                    "cg": r.pressure_iterations,
                    "scalars": r.scalars.residual,
                    "turbulence": r.turbulence.residual,
                    "turbulence_floors": r.turbulence.floors,
                });
                if let Some(e) = rp.error {
                    row["error"] = e.into();
                }
                if let Some(a) = &axis {
                    row["crank_angle"] = a.angle(rp.time).into();
                }
                if let Some(hb) = &heat {
                    row["heat"] = serde_json::to_value(hb)?;
                }
                steer.record.row(&row);
            }
        }
        if let (Some(v), Some(csv)) = (fl.vof.as_deref(), vof_csv.as_mut()) {
            csv.row(&v.csv_row(n, tr.clock.time, &fl.disc.cell_centroid));
        }
        // the fibres turn in the flow of the step (step 41, P6)
        crate::fibres::advance(&mut fl, tr.clock.dt_prev)?;
        // the resin cures for the step (step 41, P7)
        crate::cure::advance(&mut fl, tr.clock.dt_prev)?;
        // the bubbles of a foam grow (step 41, P8)
        crate::foam::advance(&mut fl)?;
        // the mould takes the heat of the step (step 41, P5)
        if fl.mould.is_some() {
            crate::mould::advance(&mut fl, tr.clock.dt_prev, tr.clock.time)?;
            if let (Some(m), Some(csv)) = (fl.mould.as_deref(), mould_csv.as_mut()) {
                csv.row(&m.csv_row(n, tr.clock.time));
            }
        }
        if let Some(csv) = les_csv.as_mut()
            && let Some(i) = crate::les_interface::integrals(&mut fl)?
        {
            csv.row(&i.row(n, tr.clock.time));
        }
        if let (Some(p), Some(csv)) = (sph.as_mut(), sph_csv.as_mut())
            && let Some(row) = p.csv_row()
        {
            csv.row(&row);
        }
        if let (Some(t), Some(csv)) = (fl.two_fluid.as_deref(), two_fluid_csv.as_mut()) {
            // flushed with every row: a failed step (an error, not only a
            // divergence) leaves the rows up to the step before it
            csv.row(&t.csv_row(n, tr.clock.time));
            csv.flush()?;
            if let (Some(row), Some(c)) =
                (t.cavitation_row(n, tr.clock.time), cavitation_csv.as_mut())
            {
                c.row(&row);
                c.flush()?;
            }
            if let (Some(row), Some(c)) = (t.erosion_row(n, tr.clock.time), erosion_csv.as_mut()) {
                c.row(&row);
                c.flush()?;
            }
        }
        if let (Some(run), Some(csv)) = (nuclei.as_mut(), nuclei_csv.as_mut()) {
            run.step(&mut fl, mesh0, geo0, &loc, tr.clock.dt_prev)?;
            csv.row(&run.csv_row(n));
            csv.flush()?;
            if let Some(f) = nuclei_paths.as_mut() {
                use std::io::Write as _;
                f.write_all(run.path_rows().as_bytes())?;
            }
            let every = run.nuclei.config().write_every;
            if every > 0
                && n.is_multiple_of(every)
                && let (Some(f), Some(se)) = (run.write(out, name, n)?, series.as_mut())
            {
                se.add(n, tr.clock.time, "nuclei", &f)?;
            }
            if run.nuclei.totals.lost > 0.0 && !nuclei_warned {
                nuclei_warned = true;
                lg.warn(&format!(
                    "{}: step {n}: nuclei lost (a failed walk or bubble equation); `nuclei.csv` \
                     counts them",
                    crate::diag::NUCLEI_FULL
                ));
            }
        }
        if let (Some(ch), Some(csv)) = (chem.as_ref(), chem_csv.as_mut())
            && let Some(row) = ch.csv_row(n)
        {
            csv.row(&row);
        }
        if let (Some(fg), Some(csv)) = (fog.as_ref(), fog_csv.as_mut())
            && let Some(row) = fg.csv_row()
        {
            csv.row(&row);
        }
        if let (Some(sp), Some(csv)) = (spray.as_mut(), spray_csv.as_mut()) {
            let spray_clock = std::time::Instant::now();
            let (lost, file) = match spray_passes.take() {
                // (the closing step reads the gas at the spray cells from
                // the device, GPU plan G8: no host state)
                Some(done) => {
                    let (lost, file, c) = crate::spray::step_coupled(
                        &case, sp, &mut fl, done, mesh, geo, &loc, n, out, name, csv,
                    )?;
                    fl.timings.spray.closing += spray_clock.elapsed().as_secs_f64();
                    spray_coupling
                        .get_or_insert_with(Default::default)
                        .add(&c, h);
                    if c.unconverged && !coupling_warned {
                        coupling_warned = true;
                        let m = format!(
                            "step {n}: the spray passes ended at [spray.coupling] max_passes with \
                             the coupling lag {:.2e} above the tolerance (more passes or a smaller \
                             step; `spray.csv` counts such steps)",
                            c.lag
                        );
                        lg.warn(&format!("{}: {m}", crate::diag::SPRAY_COUPLING));
                        steer.event(crate::diag::SPRAY_COUPLING, n, &m);
                    }
                    if c.limiter_cells > 0 && !limiter_warned {
                        limiter_warned = true;
                        let m = format!(
                            "step {n}: the saturation limiter (D253) held back {:.3e} kg/s of \
                             vapour in {} spray cells (more passes or a smaller step; \
                             `spray.csv` counts every step)",
                            c.limiter_mass, c.limiter_cells
                        );
                        lg.warn(&format!("{}: {m}", crate::diag::SPRAY_LIMITER));
                        steer.event(crate::diag::SPRAY_LIMITER, n, &m);
                    }
                    spray_step = Some(c);
                    (lost, file)
                }
                None => {
                    // the vapour the parcels evaporate into (SP4)
                    let link = crate::spray::VapourLink::of(&case);
                    let on_device = on.is_none();
                    let mut heat =
                        crate::spray::PassHeat::of(&mut fl, sp, on_device && link.is_none())?;
                    // drops that evaporate on the device read the vapour
                    // of the gas there
                    let vapour_first = match &link {
                        Some(l) if on_device => {
                            crate::spray::GasVapour::of(&mut fl, l, heat.host())?
                        }
                        _ => None,
                    };
                    let mut seconds = crate::simplec::SprayTimings {
                        gas: spray_clock.elapsed().as_secs_f64(),
                        ..Default::default()
                    };
                    // the parcels the tracking kernel covers move on the
                    // device of the flow, where the gas is: a step whose
                    // parcels all do needs no host state (GPU plan G8)
                    let pass_clock = std::time::Instant::now();
                    let env = foehncraft_particles::Env {
                        mesh,
                        geo,
                        loc: &loc,
                    };
                    let begun = sp.pass_begin(&env, rp.time - h, h)?;
                    let tracked = if on_device && (link.is_none() || vapour_first.is_some()) {
                        let vapour = match (&vapour_first, &link) {
                            (Some(v), Some(l)) => v.job(&fl, l),
                            _ => None,
                        };
                        if link.is_none() || vapour.is_some() {
                            crate::spray::device_pass(
                                &mut fl,
                                sp,
                                &env,
                                heat.job(),
                                vapour,
                                &begun,
                            )?
                        } else {
                            None
                        }
                    } else {
                        None
                    };
                    seconds.parcels += pass_clock.elapsed().as_secs_f64();
                    let gas_clock = std::time::Instant::now();
                    let sol = if tracked.as_ref().is_none_or(|o| o.given_back() > 0) {
                        heat.fetch(&mut fl)?;
                        Some(out_sol!())
                    } else {
                        None
                    };
                    let vapour = match (link, fl.scalars.as_ref(), sol.as_ref()) {
                        _ if vapour_first.is_some() => vapour_first,
                        (Some(l), Some(sc), Some(sol)) => crate::spray::GasVapour::from_parts(
                            sc,
                            fl.dev.as_mut(),
                            &sol.phys,
                            fl.density.as_deref(),
                            &l,
                            heat.host(),
                        )?,
                        _ => None,
                    };
                    seconds.gas += gas_clock.elapsed().as_secs_f64();
                    let r = crate::spray::step(
                        &case,
                        sp,
                        begun,
                        tracked.as_ref(),
                        sol.as_ref(),
                        mesh,
                        geo,
                        &loc,
                        n,
                        out,
                        name,
                        csv,
                        heat.host(),
                        vapour.as_ref(),
                        &mut seconds,
                    )?;
                    drop(sol);
                    fl.timings.spray.gas += seconds.gas;
                    fl.timings.spray.parcels += seconds.parcels;
                    fl.timings.spray.closing += seconds.closing;
                    fl.timings.spray.tracks += seconds.tracks;
                    fl.timings.spray.kernel_tracks += seconds.kernel_tracks;
                    fl.timings.spray.device_tracks += seconds.device_tracks;
                    r
                }
            };
            if let (Some(f), Some(se)) = (file, series.as_mut()) {
                se.add(n, rp.time, "parcels", &f)?;
            }
            if lost > 0 && !spray_lost_warned {
                spray_lost_warned = true;
                lg.warn(&format!(
                    "{}: step {n}: {lost} parcel(s) lost (the walk failed or [spray] max_substeps \
                     was exceeded); `spray.csv` counts them",
                    crate::diag::SPRAY_LOST
                ));
            }
        }
        // the fog's droplets of the step to parcels (C3, D400)
        if let (Some(fg), Some(sp)) = (fog.as_mut(), spray.as_mut())
            && fg.hands_over()
        {
            let env = foehncraft_particles::Env {
                mesh,
                geo,
                loc: &loc,
            };
            let gas_mass = crate::fog::Fog::handover_mass(&fl);
            let (books, gas_energy) = fg.hand_over(sp, &env, rp.time, &mut fl)?;
            if let Some(c) = spray_step.as_mut() {
                c.fog = crate::spray::FogStep {
                    on: true,
                    books,
                    gas_mass,
                    gas_energy,
                };
            }
        }
        // the host copy of the fields taken for the balance serves the
        // monitors and the field output of the same step too: nothing between
        // them changes the flow (GPU plan G1a: one copy per step, not two)
        let mut kept_state: Option<crate::simplec::State> = None;
        // the enthalpy of the fog that deposited on the walls (C8, D513)
        let fog_heat = match fog.as_ref() {
            Some(f) => f.deposition_enthalpy(&mut fl)?,
            None => 0.0,
        };
        let bal = {
            let sol = out_sol!();
            let mut r = crate::hostloop::run(fl.dev.as_ref(), fl.disc.n_faces, || {
                balance::rates(&sol, mesh, geo, &case, &mom_kind, &geo.cell_volume, nonorth)
            });
            crate::moisture::book_mass(&mut r, &fl);
            if let Some(f) = fog.as_ref() {
                f.book(&mut r, &fl, fog_heat);
            }
            if let Some(sp) = spray.as_ref().filter(|s| s.config().coupling.two_way()) {
                let gm = crate::spray::gas_momentum(&sol, &geo.cell_volume);
                crate::spray::book(
                    &mut r,
                    sp,
                    spray_step.as_ref(),
                    h,
                    gm,
                    case.energy.is_some(),
                    crate::fog::hands_over(&case),
                );
            }
            // the walls of a deforming mesh change the volume, and with a
            // constant density the mass in it: ρ dV/dt with the volumes the
            // boundary faces sweep, as the continuity equation takes it
            if deform.is_some()
                && fl.density.is_none()
                && fl.vof.is_none()
                && case.two_fluid.is_empty()
                && let Some(g) = fl.grid.as_deref()
            {
                // (on ranks the grid is that of the rank's part)
                let swept = match on.as_ref() {
                    None => g.rate[mesh.n_interior_faces()..]
                        .iter()
                        .copied()
                        .exact_sum(),
                    Some(o) => {
                        let first = o.local.mesh.n_interior_faces();
                        let mut part = foehncraft_core::exact::ExactSum::new();
                        for (f, _) in o.boundary_faces() {
                            part.add(g.rate[first + f]);
                        }
                        o.comm.sum_exact(&part)
                    }
                };
                r.mass = Some(case.rho() * total_volume(geo, mesh.n_cells));
                r.mass_rate = Some(case.rho() * swept);
            }
            // the tolerance may change during the run (D40)
            ledger.tolerance = case.balance.tolerance_energy;
            let step = ledger.step(r, n, rp.time);
            if on.is_none() {
                kept_state = Some(sol.state);
            }
            step
        };
        if let Some(s0) = stat_start
            && rp.time - 0.5 * h >= s0
        {
            let sol = out_sol!();
            if let Some(m) = stat_fields.as_mut() {
                let mut x: Vec<&[f64]> = vec![&sol.u.x, &sol.u.y, &sol.u.z, &sol.p];
                if let Some(t) = &sol.state.turbulence {
                    x.push(&t.k);
                }
                for n in &stat_scalars {
                    if let Some(st) = sol.state.scalars.iter().find(|st| &st.name == n) {
                        x.push(&st.phi);
                    }
                }
                m.add(h, &x);
            }
            for sp in stat_spectra.iter_mut() {
                sp.add(h, [&sol.u.x, &sol.u.y, &sol.u.z]);
            }
            if let Some(ser) = stat_series.as_mut() {
                let here = moving.then(|| probes.relocated(mesh, geo));
                let pr = here.as_ref().unwrap_or(&probes);
                let mut row = Vec::with_capacity(ser.names.len());
                for (u, p) in pr.values(&sol, geo) {
                    row.extend([u[0], u[1], u[2], p]);
                }
                if case.output.coefficients.is_some() {
                    let b = boundary_summaries(&sol, mesh, geo, &case);
                    let [cd, cl] = monitor::coefficients(&case, &b).unwrap_or([f64::NAN; 2]);
                    row.extend([cd, cl]);
                }
                ser.add(rp.time, h, row);
            }
        }
        if n.is_multiple_of(case.output.history_every) {
            let mut row = balance::csv_row(&bal);
            if first_law_cols {
                let f = (!step_heat.is_empty()).then(|| {
                    let mut b = bal.clone();
                    for a in &step_heat {
                        b.book(a.clone());
                    }
                    crate::first_law::domain(&b, "W", viscous_heating)
                });
                row.push_str(&crate::first_law::csv_fields(f.as_ref()));
            }
            balance_csv.row(&row);
            if steer.record.on() {
                steer.record.row(&balance::record_row(&bal));
            }
        }
        if bal.mass.relative.abs() > case.balance.tolerance_step && !balance_warned {
            balance_warned = true;
            let m = format!(
                "step {n}: the relative mass imbalance {:.2e} is above [balance] tolerance_step {:.1e}",
                bal.mass.relative, case.balance.tolerance_step
            );
            lg.warn(&format!("{}: {m}", crate::diag::BAL_MASS_STEP));
            steer.event(crate::diag::BAL_MASS_STEP, n, &m);
            if case.balance.action == BalanceAction::Stop {
                steer.stop_for(crate::diag::BAL_MASS_STEP, format!("stopped: {m}"));
            }
        }
        // relief valve stage RV2: the force of this step's flow on the body
        // drives the next step
        if deform.as_ref().is_some_and(|d| d.driven().is_some()) {
            let sol = out_sol!();
            if let Some(b) = deform.as_ref().and_then(|d| d.driven()) {
                b.force
                    .set(b.flow_force(&sol, geo, mesh.n_interior_faces()));
                if let Some(c) = body_csv.as_mut() {
                    c.row(&b.csv_row(n));
                }
            }
        }
        if let Some(s) = deform.as_ref().and_then(|d| d.structure())
            && let Some(c) = structure_csv.as_mut()
        {
            c.row(&s.csv_row(n));
        }
        if let Some(m) = &user_mons {
            let every = case.monitors_cadence.every;
            let [_, sm, _] = schedules(&case);
            let now = if every > 0 {
                n.is_multiple_of(every)
            } else if sm.interval.is_some() {
                sm.fired(t0, rp.time, 1e-6 * h)
            } else {
                n.is_multiple_of(case.output.monitor_every)
            };
            if now {
                let sol = out_sol!();
                mon_last = m.evaluate(&case, &sol, mesh, geo)?;
                if let Some(f) = mon_csv.as_mut() {
                    f.row(&crate::monitors::Monitors::csv_row(
                        &format!("{n},{:e}", rp.time),
                        &mon_last,
                    ));
                }
            }
        }
        if let (Some(c), Some(f)) = (&cylinder, engine_csv.as_mut()) {
            let sm = &schedules(&case)[1];
            if if sm.interval.is_some() {
                sm.fired(t0, rp.time, 1e-6 * h)
            } else {
                n.is_multiple_of(case.output.monitor_every)
            } {
                let sol = out_sol!();
                let s = c.sample(&sol, geo, &pressure_base(&case, &fl), low_mach(&fl));
                f.row(&c.row(n, rp.time, &s));
            }
        }
        clock.settings(&case.solver);
        if let Some(m) = clock.finished(n, &fl.timings, &fl.multigrid_slots(), r) {
            if clock.prints_slow() {
                lg.note(&format!("{}: {m}", crate::run_timing::SLOW));
            }
            steer.event(crate::run_timing::SLOW, n, &m);
        }
        for l in clock.early()? {
            lg.note(&l);
        }
        // a slow run shows a row at least every half minute; on ranks the
        // clock of rank 0 decides for all
        let due = clock.log_due();
        let due = on.as_ref().map_or(due, |o| o.agree(u32::from(due)) != 0);
        let log_now = n == first_step + 1 || n.is_multiple_of(case.solver.log_every) || due;
        if log_now {
            clock.flush()?;
            lg.sync(&mut steer.record);
            steer.record.flush();
            // `log.columns` changed during the run (D214): new columns, the
            // header row again
            crate::logcols::refresh(
                &mut cols,
                &mut table,
                &mut crate::logcols::Refresh {
                    case: &case,
                    mesh,
                    geo,
                    loc: &loc,
                    transient: true,
                    table_name: "step",
                    first: "Step",
                    at: n,
                },
                &mut |m| lg.warn(m),
                steer,
            );
            let exchanger_row = match exchangers.as_ref().filter(|_| cols.needs_exchangers()) {
                Some(x) => {
                    let (d, on) = (crate::case::dimension(&case), on.as_ref());
                    x.values(&crate::scalar::summaries_on(
                        &mut fl, &case, mesh, geo, d, rp.time, on,
                    )?)
                }
                None => Vec::new(),
            };
            let sol = if cols.needs_state() {
                Some(out_sol!())
            } else {
                None
            };
            let rotors = (cols.needs_rotors() && sol.is_some())
                .then(|| crate::rotor::evaluate(sol.as_ref().unwrap(), mesh, geo, &case));
            let entries = cols.eval(
                &crate::logcols::RowCtx {
                    phase_change: None,
                    monitors: user_mons
                        .as_ref()
                        .filter(|_| !mon_last.is_empty())
                        .map(|m| (m, mon_last.as_slice())),
                    index: n,
                    res: r,
                    time: Some(crate::logcols::TimeInfo {
                        time: rp.time,
                        dt: h,
                        courant: rp.cfl,
                        outer: rp.outer,
                        error: rp.error,
                    }),
                    sol: sol.as_ref(),
                    rotors: rotors.as_ref(),
                    exchangers: &exchanger_row,
                },
                geo,
            );
            let cells: Vec<String> = entries.iter().map(|e| e.text.clone()).collect();
            let detail = case.log.detail;
            // the box of the time step, then the table row
            if detail.rows() {
                lg.line("");
                let tb = crate::console::Frame::new(format!(
                    "{n:>7}. TIME STEP     TIME = {}     DT = {}",
                    crate::console::sci(rp.time, 5),
                    crate::console::sci(h, 5)
                ))
                .plain()
                .text(format!(
                    "{}COURANT NUMBER = {:.3}     OUTER ITERATIONS = {}",
                    " ".repeat(9),
                    rp.cfl,
                    rp.outer
                ));
                for l in tb.render(case.log.style) {
                    lg.line(&l);
                }
                lg.line("");
            }
            // the residuals of every outer iteration of this step
            if detail.outer() {
                let mut outer_table = crate::console::Table::new(
                    crate::console::Col::int("Outer", 6),
                    vec![
                        crate::console::Group::new(
                            "scaled residuals",
                            ["ResU", "ResV", "ResW", "ResM"]
                                .map(crate::console::Col::num)
                                .into(),
                        ),
                        crate::console::Group::new(
                            "linear iterations",
                            vec![
                                crate::console::Col::int("U", 4),
                                crate::console::Col::int("V", 4),
                                crate::console::Col::int("W", 4),
                                crate::console::Col::int("P", 4),
                            ],
                        ),
                    ],
                    case.log.style,
                    0,
                );
                for (k, o) in tr.outer_log.iter().enumerate() {
                    let cells: Vec<String> = o
                        .momentum
                        .iter()
                        .chain([&o.continuity])
                        .map(|v| crate::console::sci3(*v))
                        .chain(o.momentum_iterations.iter().map(ToString::to_string))
                        .chain([o.pressure_iterations.to_string()])
                        .collect();
                    for l in outer_table.row(k + 1, &cells) {
                        lg.line(&l);
                    }
                }
                lg.line("");
            }
            if detail.rows() {
                for l in table.row(n, &cells) {
                    lg.line(&l);
                }
            }
            if steer.record.on() {
                steer.record.row(&cols.record_row("step", n, &entries));
            }
            if detail.rows() {
                lg.line(&balance::compact(&bal));
            }
            if detail.rows() && case.balance.every > 0 && n.is_multiple_of(case.balance.every) {
                lg.frame(&crate::logblocks::balance_block(
                    &format!("Balance of the run up to step {n}"),
                    &ledger.run(),
                    true,
                ));
            }
            // the histories reach the disk with every log line, so a run
            // that is killed keeps them up to there
            history.flush()?;
            balance_csv.flush()?;
            if let Some(f) = heat_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = moisture_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = melting_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = segregation_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = casting_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = storage_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = two_fluid_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = cavitation_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = erosion_csv.as_mut() {
                f.flush()?;
            }
            if let Some(z) = nozzles.as_mut() {
                z.flush()?;
            }
            if let Some(f) = forces.as_mut() {
                f.flush()?;
            }
            if let Some(f) = probe_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = body_csv.as_mut() {
                f.flush()?;
            }
            if let Some(f) = structure_csv.as_mut() {
                f.flush()?;
            }
            if let Some(r) = reports.as_mut() {
                r.flush()?;
            }
            // (D425: every table that grows during the run)
            for f in [
                spray_csv.as_mut(),
                nuclei_csv.as_mut(),
                vof_csv.as_mut(),
                mould_csv.as_mut(),
                les_csv.as_mut(),
                chem_csv.as_mut(),
                fog_csv.as_mut(),
                sph_csv.as_mut(),
                mon_csv.as_mut(),
                engine_csv.as_mut(),
            ]
            .into_iter()
            .flatten()
            {
                f.flush()?;
            }
        }
        last_balance = Some(bal);
        let mut req = control.check(n, case.run.reread_every);
        // on ranks rank 0 reads the requests and decides for all
        let asked = steer.restart_requested();
        let asked = if let Some(o) = &on {
            let flags = o.agree(
                u32::from(req.result)
                    | u32::from(req.reread) << 1
                    | u32::from(req.stop) << 2
                    | u32::from(asked) << 3,
            );
            req.result = flags & 1 != 0;
            req.reread = flags & 2 != 0;
            req.stop = flags & 4 != 0;
            flags & 8 != 0
        } else {
            asked
        };
        let [sf, sm, sr] = schedules(&case);
        let tol = 1e-6 * h;
        let at_monitor = monitors
            && if sm.interval.is_some() {
                sm.fired(t0, rp.time, tol)
            } else {
                n.is_multiple_of(case.output.monitor_every)
            };
        // the datum reports on the schedule of the monitors (D262)
        let datum_now = if sm.interval.is_some() {
            sm.fired(t0, rp.time, tol)
        } else {
            n.is_multiple_of(case.output.monitor_every)
        };
        if datum_now && let Some(r) = reports.as_mut() {
            let sol = out_sol!();
            r.row(n, rp.time, &case, &sol, mesh, geo, spray.as_mut())?;
        }
        // the exits of an injector's holes (step 36, CV4)
        if datum_now && let Some(z) = nozzles.as_mut() {
            let phases = z.phases(&mut fl)?;
            let sol = out_sol!();
            z.sample(n, rp.time, &sol, geo, &phases);
        }
        let o = &case.output;
        let fields_now = last
            && ((o.fields_every > 0 && n.is_multiple_of(o.fields_every))
                || o.fields_at.contains(&n)
                || sf.fired(t0, rp.time, tol)
                || req.result);
        let r = &case.run;
        let restart_numbered = r.restart_at.contains(&n)
            || Schedule {
                interval: None,
                times: &r.restart_times,
            }
            .fired(t0, rp.time, tol);
        let restart_now = last
            && ((r.restart_every > 0 && n.is_multiple_of(r.restart_every))
                || restart_numbered
                || sr.fired(t0, rp.time, tol)
                || asked);
        // the fields of a conjugate case are written on the whole mesh, the
        // probes are found there
        let full_fields = match (fields_now || at_monitor, &case.fluid_view) {
            (true, Some(_)) => {
                let st = fl.state()?;
                Some(crate::cht::full_state(&mut fl, &st)?)
            }
            _ => None,
        };
        if at_monitor || fields_now {
            let sol = match kept_state.take() {
                Some(state) => Solution {
                    state,
                    disc: &fl.disc,
                    phys: fl.physics(),
                },
                None => out_sol!(),
            };
            if at_monitor {
                let boundaries = boundary_summaries(&sol, mesh, geo, &case);
                let mut row = format!("{n},{:e}", rp.time);
                for w in &walls {
                    if let Some(p) = boundaries.iter().find(|p| &p.name == w) {
                        let _ = write!(row, ",{:e},{:e},{:e}", p.force[0], p.force[1], p.force[2]);
                        if !rotor_names.is_empty() {
                            let _ = write!(row, ",{:e}", p.torque.unwrap_or(0.0));
                        }
                    }
                }
                if !rotor_names.is_empty() {
                    let rv = crate::rotor::evaluate(&sol, mesh, geo, &case);
                    for r in &rotor_names {
                        let v = rv.rotor(r);
                        let _ = write!(
                            row,
                            ",{:e},{:e}",
                            v.map_or(f64::NAN, |v| v.torque),
                            v.map_or(f64::NAN, |v| v.power)
                        );
                        if case
                            .sliding
                            .iter()
                            .any(|m| &crate::rotor::rotor_name(&m.zone) == r)
                        {
                            let _ = write!(
                                row,
                                ",{:e}",
                                v.map_or(f64::NAN, |v| (v.omega * rp.time).to_degrees())
                            );
                        }
                    }
                    for m in &case.output.machines {
                        match rv.machine(&m.name) {
                            Some(x) => {
                                let _ = write!(
                                    row,
                                    ",{:e},{:e},{:e},{:e},{:e}",
                                    x.volume_flow,
                                    x.total_pressure_rise,
                                    x.head,
                                    x.shaft_power,
                                    x.efficiency
                                );
                            }
                            None => row.push_str(",nan,nan,nan,nan,nan"),
                        }
                    }
                }
                let cc = monitor::coefficients(&case, &boundaries);
                if let Some([cd, cl]) = cc {
                    let _ = write!(row, ",{cd:e},{cl:e}");
                }
                if let Some(fh) = forces.as_mut() {
                    fh.row(&row);
                }
                let here = moving.then(|| probes.relocated(mesh, geo));
                let pr = here.as_ref().unwrap_or(&probes);
                let (vals, temps) = match (&full_probes, &full_fields) {
                    (Some((fp, v)), Some(st)) => (fp.values(st, &v.geo), fp.temperatures(st)),
                    _ => (pr.values(&sol, geo), pr.temperatures(&sol)),
                };
                let grown = probe_crystal.as_ref().map(|law| {
                    let name = crate::crystallisation::SCALAR;
                    let theta = match (&full_probes, &full_fields) {
                        (Some((fp, _)), Some(st)) => fp.scalar(st, name),
                        _ => pr.scalar(&sol, name),
                    };
                    let x = law.ultimate();
                    theta
                        .iter()
                        .map(|&t| x * law.relative(t))
                        .collect::<Vec<f64>>()
                });
                let cured = probe_cure.then(|| match (&full_probes, &full_fields) {
                    (Some((fp, _)), Some(st)) => fp.scalar(st, crate::cure::SCALAR),
                    _ => pr.scalar(&sol, crate::cure::SCALAR),
                });
                if let Some(pc) = probe_csv.as_mut() {
                    let rel = frames.as_ref().map(|f| pr.relative(f, mesh, &vals));
                    let mut row = format!("{n},{:e}", rp.time);
                    for (k, (u, p)) in vals.iter().enumerate() {
                        let _ = write!(row, ",{:e},{:e},{:e},{p:e}", u[0], u[1], u[2]);
                        if let Some(r) = &rel {
                            let _ = write!(row, ",{:e},{:e},{:e}", r[k][0], r[k][1], r[k][2]);
                        }
                        if probe_temperature {
                            let _ = write!(row, ",{:e}", temps[k]);
                        }
                        if let Some(x) = &grown {
                            let _ = write!(row, ",{:e}", x[k]);
                        }
                        if let Some(x) = &cured {
                            let _ = write!(row, ",{:e}", x[k]);
                        }
                    }
                    pc.row(&row);
                }
                if let (Some(_), Some([cd, cl])) =
                    (bench, benchmark_coefficients(&case, &boundaries, &[], mesh))
                {
                    let (i, j) = (
                        probes.index("benchmark_front").unwrap_or(0),
                        probes.index("benchmark_back").unwrap_or(0),
                    );
                    bt.push(rp.time);
                    bcd.push(cd);
                    bcl.push(cl);
                    bdp.push(vals[i].1 - vals[j].1);
                }
            }
            if fields_now {
                // (the walls so far: a run that stops later leaves them)
                if let Some(t) = fl.two_fluid.as_deref() {
                    t.write_erosion(out, name, (n, Some(rp.time)))?;
                }
                let path = out.join(format!("fields_{n:06}.vtkhdf"));
                match &full_fields {
                    Some(st) => write_full_fields(&fl, st, &path, Some((n, Some(rp.time))))?,
                    None if !lead => {}
                    None => write_fields(
                        &case,
                        &path,
                        mesh,
                        geo,
                        &sol,
                        case.analytic_at(rp.time).as_ref(),
                        Some((n, Some(rp.time))),
                    )?,
                }
                lg.note(&format!(
                    "fields of step {n} written (fields_{n:06}.vtkhdf)"
                ));
                if let Some(se) = series.as_mut() {
                    se.add(n, rp.time, "fields", &path)?;
                }
                #[cfg(feature = "hdf5")]
                if let Some(p) = &sph
                    && let Some(file) = p.write(out, name, n)?
                    && let Some(se) = series.as_mut()
                {
                    se.add(n, rp.time, "particles", &file)?;
                }
            }
        }
        // next time step, from the step just taken (h, which is shorter
        // than dt when it was cut to end at end_time): the Courant number
        // scales with the step, and the growth limit holds for the ratio
        // of two successive steps
        let tnow = case.time.context("[time]")?;
        if tnow.adaptive {
            dt = h;
            let mut grow = if rp.cfl > 0.0 {
                (tnow.max_cfl / rp.cfl).min(tnow.max_growth)
            } else {
                tnow.max_growth
            };
            // the all-speed form (step 33, stage AS3): the acoustic
            // Courant number (|u| + c) Δt/Δx of the step just taken
            if let (Some(limit), Some(c)) = (tnow.max_acoustic_cfl, fl.acoustic_courant()?)
                && c > 0.0
            {
                grow = grow.min(limit / c);
            }
            // D65: the step of the error estimate, Δt (0.9/E)^⅓ for an
            // error of third order in Δt, inside the Courant and growth
            // bounds
            if let Some(e) = rp.error.filter(|_| tnow.error_tolerance.is_some()) {
                let f = if e > 0.0 {
                    0.9 * e.powf(-1.0 / 3.0)
                } else {
                    tnow.max_growth
                };
                grow = grow.min(f.max(0.2));
            }
            dt = (dt * grow).max(tnow.min_time_step);
            if let Some(m) = tnow.max_time_step {
                dt = dt.min(m);
            }
        }
        if restart_now && restart::AVAILABLE {
            let mut rs = restart_of(
                &mut fl,
                &tr,
                smesh,
                name,
                dt,
                cycle.as_ref(),
                frozen.as_ref(),
                on.as_ref(),
            )?;
            rs.spray = crate::spray::state(spray.as_ref())?;
            rs.nuclei = nuclei.as_ref().map(|n| n.nuclei.state()).transpose()?;
            rs.geometry = deform
                .as_ref()
                .map(crate::motion::Deforming::restart_geometry);
            if lead {
                restart::write(&out.join("restart.h5"), &rs)?;
            }
            if lead && restart_numbered {
                restart::write(&out.join(format!("restart_{n:06}.h5")), &rs)?;
            }
            if asked {
                lg.note(&format!("step {n}: restart.h5 written (SIGUSR1)"));
            }
        }
        if req.reread
            && let Some(old) = crate::case::reread_case(
                &mut case,
                &mut fl,
                lg,
                steer,
                warnings,
                n,
                out,
                sched.fired,
            )?
            && let (Some(a), Some(b)) = (old.time, case.time)
            && a.time_step != b.time_step
            && !b.adaptive
        {
            dt = b.time_step;
        }
        if let Some(old) =
            crate::case::apply_live_settings(&mut case, &mut fl, lg, steer, warnings, n)?
            && let (Some(a), Some(b)) = (old.time, case.time)
            && a.time_step != b.time_step
            && !b.adaptive
        {
            dt = b.time_step;
        }
        let stop_now = steer.poll(&case.run.limits, nsteps, true, req.stop);
        if let Some(s) = crate::ranks::agree_stop(on.as_ref(), stop_now) {
            lg.note(&format!("step {n}: {}", s.message));
            stopped = true;
            break;
        }
        if cycle_done {
            lg.note(&format!(
                "step {n}: the cycle-averaged loop ended ([energy.cycle]); the run stops"
            ));
            break;
        }
    }
    // the mesh of the last rotor angle (D182 variant B)
    let (mesh, geo) = current(&work, &deform, mesh0, geo0);
    history.flush()?;
    balance_csv.flush()?;
    for f in [mon_csv.as_mut(), engine_csv.as_mut()]
        .into_iter()
        .flatten()
    {
        f.flush()?;
    }
    if let Some(f) = spray_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = nuclei_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = nuclei_paths.as_mut() {
        use std::io::Write as _;
        f.flush()?;
    }
    if let Some(f) = vof_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = mould_csv.as_mut() {
        f.flush()?;
    }
    if let Some(m) = fl.mould.as_deref() {
        m.save(out)?;
        lg.note(&m.summary());
    }
    if let Some(f) = les_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = two_fluid_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = cavitation_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = erosion_csv.as_mut() {
        f.flush()?;
    }
    if let Some(z) = nozzles.as_mut() {
        z.flush()?;
    }
    if let Some(t) = fl.two_fluid.as_deref() {
        lg.line(&t.timing.line(&t.names()));
        if last {
            t.write_erosion(out, name, (tr.clock.step, Some(tr.clock.time)))?;
        }
    }
    if let Some(t) = fl.vof.as_deref().map(|v| &v.totals)
        && t.clipped_volume.abs() > 1e-6 * t.volume_start.abs()
    {
        lg.warn(&format!(
            "{}: {:.3e} m³ of phase 1 clipped over the run ({:.2e} of its volume); \
             `vof.csv` counts it per step",
            crate::diag::VOF_CLIPPED,
            t.clipped_volume,
            t.clipped_volume / t.volume_start
        ));
    }
    if let Some(f) = chem_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = fog_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = sph_csv.as_mut() {
        f.flush()?;
    }
    if let Some(l) = sph.as_ref().and_then(crate::sph::Particles::summary) {
        lg.line(&l);
    }
    if let Some(fg) = fog.as_ref() {
        if let Some(r) = fg.rows.last() {
            lg.line(&format!(
                "fog: {:.4e} kg liquid, {:.4e} droplets, condensation {:.4e} kg/s, latent heat \
                 {:.4e} W, largest saturation ratio {:.4} (last step)",
                r.liquid_kg, r.number, r.condensed_kg_s, r.latent_w, r.max_saturation
            ));
        }
        if let Some(w) = fg.deposits() {
            let mut f = String::from("boundary,area_m2,liquid_kg,droplets,rate_kg_s\n");
            for d in &w {
                f.push_str(&format!(
                    "{},{:.9e},{:.9e},{:.9e},{:.9e}\n",
                    d.boundary, d.area, d.liquid_kg, d.droplets, d.rate_kg_s
                ));
                lg.line(&format!(
                    "fog on wall `{}`: {:.4e} kg liquid and {:.4e} droplets since the start of \
                     the run, {:.4e} kg/s in the last step",
                    d.boundary, d.liquid_kg, d.droplets, d.rate_kg_s
                ));
            }
            std::fs::write(out.join("fog_deposition.csv"), f)?;
        }
        for d in [fg.finding(), fg.drift_finding()].into_iter().flatten() {
            lg.warn(&format!("{}: {}", d.code, d.message));
            warnings.push(d);
        }
    }
    let nuclei_summary = match nuclei.as_ref() {
        Some(run) => {
            let f = run.write(out, name, tr.clock.step)?;
            if let (Some(f), Some(se)) = (f, series.as_mut()) {
                se.add(tr.clock.step, tr.clock.time, "nuclei", &f)?;
            }
            Some(run.finish()?)
        }
        None => None,
    };
    if let Some(sp) = spray.as_ref() {
        let f = crate::spray::write_parcels(sp, out, name, tr.clock.step)?;
        if let (Some(f), Some(se)) = (f, series.as_mut()) {
            se.add(tr.clock.step, tr.clock.time, "parcels", &f)?;
        }
        crate::spray::finish(sp)?;
    }
    if let Some(r) = reports.as_mut() {
        r.flush()?;
    }
    let datum_summary = reports
        .as_ref()
        .map(|r| r.summary(spray.as_ref(), &mesh.cell_zone));
    let devices = crate::spray::device_summary(&case.spray)?;
    let spray_summary = spray.as_ref().map(|sp| crate::spray::SpraySummary {
        coupling: spray_coupling.clone(),
        devices: devices.clone(),
        ..crate::spray::summary(sp, &mesh.cell_zone)
    });
    if let Some(f) = heat_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = moisture_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = melting_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = segregation_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = casting_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = storage_csv.as_mut() {
        f.flush()?;
    }
    // the places of a casting that froze last (stage M1)
    let spots = crate::cht::energy_fields_any(&mut fl)
        .and_then(|(sc, _)| sc.casting_report())
        .map(|x| x.1)
        .unwrap_or_default();
    if !spots.is_empty() {
        lg.line("");
        lg.line(&format!(
            "Hot spots of the casting: {} place(s) froze later than all around them",
            spots.len()
        ));
        for s in spots.iter().take(5) {
            let [x, y, z] = s.place;
            lg.line(&format!(
                "    at ({x:.4e}, {y:.4e}, {z:.4e}) m after {:.4e} s",
                s.time
            ));
        }
    }
    // energy solves that ended with the liquid fraction still moving
    let melt = crate::cht::energy_fields_any(&mut fl)
        .and_then(|(sc, _)| sc.melt().map(|m| (m.unconverged, m.change)));
    if let Some((n, change)) = melt.filter(|m| m.0 > 0) {
        let d = crate::diag::Diagnostic::new(
            crate::diag::MELTING_UNCONVERGED,
            format!(
                "melting: {n} energy solves ended at [energy.melting] iterations with the liquid \
                 fraction still moving (by {change:.1e} in the last solve of the run)"
            ),
        );
        lg.warn(&format!("{}: {}", d.code, d.message));
        warnings.push(d);
    }
    // a porous Nusselt table held at the end of its range (POR004)
    if let Some(pm) = fl
        .scalars
        .as_ref()
        .and_then(|s| s.porous_matrix())
        .or_else(|| {
            fl.cht
                .as_deref()
                .and_then(|c| c.fe.scalars.as_ref())
                .and_then(|s| s.porous_matrix())
        })
        && pm.table_outside.0 > 0
    {
        let (o, a, lo, hi) = pm.table_outside;
        let d = crate::diag::Diagnostic::new(
            crate::diag::POROUS_TABLE_RANGE,
            format!(
                "porous Nusselt table: {o} of {a} cells outside its range at the end of the run \
                 (channel Re met {lo:.3e} to {hi:.3e}); they took the value at the end of the \
                 range"
            ),
        );
        lg.warn(&format!("{}: {}", d.code, d.message));
        warnings.push(d);
    }
    if let Some(f) = forces.as_mut() {
        f.flush()?;
    }
    if let Some(f) = probe_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = body_csv.as_mut() {
        f.flush()?;
    }
    if let Some(f) = structure_csv.as_mut() {
        f.flush()?;
    }
    let secs = secs_before + ts.elapsed().as_secs_f64();
    let steps_total = tr.clock.step;
    {
        let mut f = crate::console::Frame::new("Time stepping").summary().kv(
            "Status",
            format!(
                "{} {nsteps} steps to t = {} s",
                if stopped { "STOPPED after" } else { "DONE:" },
                crate::console::sci(tr.clock.time, 5)
            ),
        );
        f.push_kv(
            "Time step",
            format!(
                "{} to {} s",
                crate::console::sci(if nsteps > 0 { dt_min } else { 0.0 }, 3),
                crate::console::sci(dt_max, 3)
            ),
        );
        f.push_kv("Largest Courant number", format!("{cfl_max:.3}"));
        f.push_kv(
            "Solve time",
            format!(
                "{secs:.2} s  (setup {setup:.2} s, {:.0} ns per cell and step)",
                1e9 * secs / (nc as f64 * nsteps.max(1) as f64)
            ),
        );
        if rejected > 0 {
            f.push_kv(
                "Repeated steps",
                format!("{rejected}  (time-integration error above the tolerance)"),
            );
        }
        lg.frame(&f);
    }
    if last && (case.run.restart_final || stopped) && restart::AVAILABLE {
        let (smesh, _) = match &on {
            Some(o) => (&o.local.mesh, &o.geo),
            None => (mesh, geo),
        };
        let mut rs = restart_of(
            &mut fl,
            &tr,
            smesh,
            name,
            dt,
            cycle.as_ref(),
            frozen.as_ref(),
            on.as_ref(),
        )?;
        rs.spray = crate::spray::state(spray.as_ref())?;
        rs.nuclei = nuclei.as_ref().map(|n| n.nuclei.state()).transpose()?;
        // (the nodes and the epoch of a deforming mesh, as in the files
        // of the steps)
        rs.geometry = deform
            .as_ref()
            .map(crate::motion::Deforming::restart_geometry);
        if lead {
            restart::write(&out.join("restart.h5"), &rs)?;
        }
    }
    let mut scalars = crate::scalar::summaries_on(
        &mut fl,
        &case,
        mesh,
        geo,
        crate::case::dimension(&case),
        tr.clock.time,
        on.as_ref(),
    )?;
    // the air that leaves a dryer (moist porous matrices)
    crate::moisture::outlet_air(&case, &mut scalars);
    let exchanger_final = (exchangers.as_ref()).map_or_else(Vec::new, |x| x.values(&scalars));
    if !exchanger_final.is_empty() {
        lg.frame(&crate::exchanger::frame(&exchanger_final));
    }
    // the volume sources (BFB-4a)
    let source_reports = crate::sources::reports(&mut fl)?;
    let periodic = crate::case::periodic_summaries(&mut fl, mesh, lg)?;
    let turbulence = crate::case::turbulence_summary(
        &mut fl,
        mesh,
        on.as_ref().map(|o| (o, geo, &case)),
        lg,
        warnings,
    )?;
    // the thermal acceleration (D213): not restored (ACC002), a skin
    // through the wall while accelerated (ACC003)
    let accel_summary = match accel.as_mut() {
        Some(acc) => {
            let thick = acc.skin_check(&mut fl)?;
            if !thick.is_empty() {
                let d = crate::diag::Diagnostic::new(
                    crate::diag::ACC_SKIN,
                    format!(
                        "[energy.acceleration]: while accelerated the skin depth of the period was \
                         larger than the thickness V/A of {}; the swing reached through the wall \
                         until the restore",
                        thick.join(", ")
                    ),
                );
                lg.line(&format!("{}: {}", d.code, d.message));
                steer.event(d.code, steps_total, &d.message);
                warnings.push(d);
            }
            if !acc.restored() {
                let d = crate::diag::Diagnostic::new(
                    crate::diag::ACC_UNRESTORED,
                    "[energy.acceleration]: the run ended before the true ρ c_p of the solids was \
                     restored; the final state is that of the accelerated solids and the history \
                     is not physical (run longer, or set `restore` to a time)"
                        .to_string(),
                );
                lg.warn(&format!("{}: {}", d.code, d.message));
                steer.event(d.code, steps_total, &d.message);
                warnings.push(d);
            }
            Some(acc.summary(tr.clock.time))
        }
        None => None,
    };
    // the frozen-flow march (D118): its phases, a flow that did not settle
    // (FRZ002), time-dependent flow values (FRZ004)
    let frozen_summary = match frozen.as_mut() {
        Some(fz) => {
            let sm = fz.summary();
            for d in fz.diagnostics.drain(..) {
                lg.warn(&format!("{}: {}", d.code, d.message));
                steer.event(d.code, steps_total, &d.message);
                warnings.push(d);
            }
            lg.line(&format!(
                "frozen flow: {} frozen steps over {:.6e} s, {} coupled steps over {:.6e} s, {} \
                 refreshes, {:.2} energy solves per frozen step",
                sm.frozen_steps,
                sm.frozen_time,
                sm.coupled_steps,
                sm.coupled_time,
                sm.refreshes,
                sm.solves_mean
            ));
            Some(sm)
        }
        None => None,
    };
    // the cycle-averaged loop (D204): its updates and the faces of the
    // last update, the warnings of the loop (CYC002, CYC004)
    let cycle_summary = match cycle.as_mut() {
        Some(cy) => {
            let sm = cy.summary();
            for d in cy.diagnostics.drain(..) {
                lg.warn(&format!("{}: {}", d.code, d.message));
                steer.event(d.code, steps_total, &d.message);
                warnings.push(d);
            }
            if last {
                let (head, rows) = cy.csv();
                let mut f = History::new(
                    out,
                    "cycle_coupling.csv",
                    &crate::case::csv_preamble(
                        "cycle_coupling",
                        name,
                        crate::csvhead::Solve::Transient,
                        None,
                        &head,
                    ),
                    &head,
                    None,
                )?;
                for r in rows {
                    f.row(&r);
                }
                f.flush()?;
                let centroids = fl
                    .cht
                    .as_deref()
                    .map(|c| c.view.geo.face_centroid.clone())
                    .unwrap_or_default();
                let (head, rows) = cy.faces_csv(&centroids);
                let mut f = History::new(
                    out,
                    "cycle_faces.csv",
                    &crate::case::csv_preamble(
                        "cycle_faces",
                        name,
                        crate::csvhead::Solve::Transient,
                        None,
                        &head,
                    ),
                    &head,
                    None,
                )?;
                for r in rows {
                    f.row(&r);
                }
                f.flush()?;
            }
            Some(sm)
        }
        None => None,
    };
    // conjugate heat transfer: the fields of the output on the full mesh
    let full_out = if case.fluid_view.is_some() {
        let st = fl.state()?;
        Some(crate::cht::full_state(&mut fl, &st)?)
    } else {
        None
    };
    let mut density = crate::density::summary_on(&mut fl, warnings, on.as_ref())?;
    if let (Some(d), Some(m)) = (density.as_mut(), mass_start_before) {
        // (the solver of this epoch mesh started at an event)
        d.mass_start = m;
    }
    let species_sum = crate::species::summary_on(&mut fl, mesh, geo, true, on.as_ref())?;
    let species_res = fl
        .scalars()
        .and_then(|s| s.species())
        .map(|l| l.res.clone());
    let sol = out_sol!();
    let analytic_end = case.analytic_at(tr.clock.time);
    let errors = analytic_end.map(|a| error_norms(&sol, mesh, geo, &a, dimension(&case)));
    let mut verification = crate::console::Frame::new("Verification").summary();
    if let Some(e) = &errors {
        verification.push_kv(
            &format!("Error at t = {} s", crate::console::sci(tr.clock.time, 4)),
            format!(
                "velocity L2 {}, Linf {} (relative), pressure Linf {}",
                crate::console::sci3(e.l2),
                crate::console::sci3(e.linf),
                crate::console::sci3(e.pressure_linf)
            ),
        );
    }
    // the imprinted sliding mesh (D182): the cells of the rotor have moved,
    // points are found on the mesh of the end of the run
    let loc_end = moving.then(|| Locator::new(mesh, geo));
    let loc_end = loc_end.as_ref().unwrap_or(&loc);
    let reference = case
        .verification
        .reference
        .map(|r| crate::case::compare_reference(&sol, mesh, geo, loc_end, r, &case));
    if let Some(r) = &reference {
        verification.push_kv(
            &format!("Reference {}", r.reference),
            format!(
                "largest deviation u {:.4}, v {:.4}  (lid speeds)",
                r.u_max_dev, r.v_max_dev
            ),
        );
        if last {
            crate::case::write_reference_svg(out, name, r)?;
        }
    }
    let boundaries = boundary_summaries(&sol, mesh, geo, &case);
    let rotor_values = crate::case::rotor_report(&sol, mesh, geo, &case, lg, warnings);
    let nozzle_values = match &nozzles {
        Some(z) => crate::nozzle::report(z, Some(out), name, lg, warnings)?,
        None => Vec::new(),
    };
    let wall_probe_values = crate::case::wall_probes(&case, mesh, geo, &sol);
    let wall_crossing_values = crate::case::wall_crossings(&case, mesh, geo, &sol);
    let total: f64 = boundaries.iter().map(|p| p.mass_flow).exact_sum()
        // less the mass an evaporating spray gives the gas (SP4) and the
        // mass the fog hands over to parcels (C3, D400) and the volume
        // sources (BFB-4a)
        - [&fl.spray_mass, &fl.fog_mass, &fl.volume_mass]
            .into_iter()
            .flatten()
            .flat_map(|r| r.iter().map(|x| x.1))
            .exact_sum();
    let umax = (0..nc).map(|c| norm(sol.u.get(c))).fold(0.0f64, f64::max);
    let big = boundaries
        .iter()
        .map(|p| p.mass_flow.abs().max(case.rho() * umax * p.area))
        .fold(0.0f64, f64::max);
    // in a reacting flow the mass in the domain keeps changing (a flame
    // turns dense fresh gas into light burnt gas): the check is then the
    // mass account of the last step, outflow plus storage (D119); other
    // variable-density cases keep the net outflow (a closed box has no
    // flow to scale the account by); fog (C2) is checked like a reacting
    // flow: its latent heat and the mixing of warm humid gas with cold air
    // change the density in the domain all the time
    // the volume of fluid: water may enter while air leaves, and a phase
    // change (MP2) turns dense liquid into light vapour, so the mass in the
    // domain changes: the check is the volume account of the continuity
    // rows, net boundary volume flow (a moving wall with the volume it
    // sweeps) against the volume made
    let vof_volume = sol
        .phys
        .vof_alpha
        .as_ref()
        .and(sol.phys.rho_var.as_ref())
        .map(|r| {
            // (less the gas that open venting walls took, step 41)
            let made = sol.phys.vof_volume_made.unwrap_or(0.0) - sol.phys.vof_vented.unwrap_or(0.0);
            let ni = mesh.n_interior_faces();
            let q: Vec<f64> = (ni..mesh.n_faces())
                .map(|f| sol.mass_flux[f] / r.1[f])
                .collect();
            let scale = boundaries.iter().map(|p| umax * p.area).fold(0.0, f64::max);
            // liquids at rest in a closed cavity leave a velocity of rounding
            // size only, no scale for the rounding of the account: a flow
            // that moves less than the rounding of the domain volume in a
            // step counts as none
            let rest = f64::EPSILON * total_volume(geo, nc) / tr.clock.dt_prev;
            let big = q
                .iter()
                .map(|x| x.abs())
                .exact_sum()
                .max(made.abs())
                .max(scale)
                .max(if rest.is_finite() { rest } else { 0.0 });
            if big > 0.0 {
                (q.iter().copied().exact_sum() - made) / big
            } else {
                0.0
            }
        });
    // reactions, a fog and a species mixture of variable density (whose
    // mass in the domain changes as the gases move, stage AS8c), a spray that
    // takes room from the gas: the mass account of the ledger
    let mass_imbalance = match (
        &last_balance,
        // a deforming mesh moves walls and the mass in the domain with
        // them: the outflow alone does not vanish
        deform.is_some()
            || case.chemistry.is_some()
            || case.fog.is_some()
            || (density.is_some() && (case.species.is_some() || case.spray.displaces_gas())),
    ) {
        _ if vof_volume.is_some() => vof_volume.unwrap_or(0.0),
        // two phases (MP3): the volume account of both
        _ if sol.phys.two_fluid_volume.is_some() => sol.phys.two_fluid_volume.unwrap_or(0.0),
        // the all-speed form (step 33): the gas stores mass, the check is
        // the continuity of the last step with the weights of its time
        // scheme (also with reactions, stage AS7: the mass account of the
        // ledger has no scale in a closed vessel at rest)
        _ if density.as_ref().is_some_and(|d| d.compressible.is_some()) => density
            .as_ref()
            .and_then(|d| d.compressible.as_ref()?.continuity)
            .unwrap_or(0.0),
        // a closed volume (fog in a box, C8) has no boundary flow to scale
        // the account by either: what the last step missed over the mass
        // in the box
        (Some(b), true) if density.as_ref().is_some_and(|d| d.closed_volume) => {
            let m = density.as_ref().map_or(0.0, |d| d.mass);
            if m > 0.0 {
                b.mass.imbalance * tr.clock.dt_prev / m
            } else {
                0.0
            }
        }
        (Some(b), true) => b.mass.relative,
        _ if big > 0.0 => total / big,
        _ => 0.0,
    };
    let coefficients = monitor::coefficients(&case, &boundaries);
    if let Some([cd, cl]) = coefficients {
        verification.push_kv("Force coefficients", format!("C_D {cd:.5}, C_L {cl:.5}"));
    }
    // the chart of the coefficients shows the evaluation window of a periodic
    // benchmark (the impulsive start is orders of magnitude larger)
    let mut chart_start = f64::NEG_INFINITY;
    let benchmark = match bench {
        Some(b @ Benchmark::SchaferTurek2d1) => {
            benchmark_coefficients(&case, &boundaries, &[], mesh).map(|[cd, cl]| {
                let vals = if moving {
                    probes.relocated(mesh, geo).values(&sol, geo)
                } else {
                    probes.values(&sol, geo)
                };
                let (i, j) = (
                    probes.index("benchmark_front").unwrap_or(0),
                    probes.index("benchmark_back").unwrap_or(0),
                );
                monitor::steady_benchmark(b, cd, cl, vals[i].1 - vals[j].1)
            })
        }
        Some(b @ Benchmark::SchaferTurek2d2) => {
            let start = case
                .verification
                .evaluation_start
                .unwrap_or(0.5 * (time0.start_time + tr.clock.time));
            chart_start = start;
            monitor::periodic_benchmark(b, &bt, &bcd, &bcl, &bdp, start)
        }
        None => None,
    };
    if let Some(b) = &benchmark {
        log_benchmark(b, |l| verification.push_text(l.trim_start().to_string()));
    }
    if !verification.is_empty() {
        lg.frame(&verification);
    }
    lg.frame(&crate::logblocks::results(&boundaries));
    let run_balance = ledger.run();
    lg.frame(&crate::logblocks::balance_block(
        &format!(
            "Balance of the run, t = {} to {} s ({} steps, {} with negative numerical dissipation)",
            crate::console::sci(
                run_balance.time.unwrap_or(0.0) - run_balance.duration.unwrap_or(0.0),
                4
            ),
            crate::console::sci(run_balance.time.unwrap_or(0.0), 4),
            ledger.steps,
            ledger.negative_steps
        ),
        &run_balance,
        true,
    ));
    crate::simplec::book_transfers(fl.dev.as_mut(), fl.cht.as_deref_mut(), &mut fl.timings);
    fl.timings.multigrid_counts = fl.multigrid_counts();
    fl.timings.multigrid_slots = fl.multigrid_slots();
    lg.frame(&crate::logblocks::run_time(
        &fl.timings,
        nc,
        nsteps,
        "steps",
    ));
    for l in clock.analysis()?.lines() {
        lg.note(&l);
    }
    if steer.record.on() {
        let mut row = balance::record_row(&run_balance);
        if let Some(m) = row.as_object_mut() {
            m.insert("type".into(), "balance_run".into());
        }
        steer.record.row(&row);
    }
    let mut last_balance = last_balance.unwrap_or_else(|| run_balance.clone());
    // the thermal account of the last step (D119, D161), from the heat
    // balance of the energy equation
    if let Some(sm) = scalars.iter().find(|s| s.energy.is_some())
        && let Some(e) = &sm.energy
    {
        last_balance.book(balance::thermal_account(e, &sm.boundaries));
        // the regions of a conjugate case
        for ra in balance::region_accounts(e, &sm.boundaries) {
            last_balance.book(ra);
        }
    }
    // the first-law summaries (with the energy equation): of the last step
    // (W) and of the run (J, from the sampled heat balances)
    let mut first_law = Vec::new();
    let mut first_law_run = Vec::new();
    if case.energy.is_some() {
        let regions: Vec<String> = scalars
            .iter()
            .filter_map(|s| s.energy.as_ref())
            .flat_map(|e| e.regions.iter().map(|r| r.region.clone()))
            .collect();
        first_law = crate::first_law::of(&last_balance, "W", viscous_heating, &regions);
        if heat_run.samples > 0 {
            let mut rb = run_balance.clone();
            for a in heat_run.accounts() {
                rb.book(a.clone());
            }
            first_law_run = crate::first_law::of(&rb, "J", viscous_heating, &regions);
        }
        let rows = case.log.detail.rows();
        for f in &first_law {
            lg.frame(&crate::first_law::frame(
                &format!("Energy balance, first law, last step {steps_total}"),
                f,
                rows,
            ));
        }
        for f in &first_law_run {
            lg.frame(&crate::first_law::frame(
                &format!(
                    "Energy balance, first law, run of {} s",
                    crate::console::sci(heat_run.duration, 4)
                ),
                f,
                rows,
            ));
        }
        // (the all-speed form, step 33: its summary is that of the total
        // energy, with the storage of pV and of the kinetic energy and the
        // work on moving walls as rows, since stage AS4)
        for (fs, what) in [(&first_law, "last step"), (&first_law_run, "run")] {
            for d in crate::first_law::findings(fs, case.balance.tolerance_energy, what) {
                lg.warn(&format!("{}: {}", d.code, d.message));
                steer.event(d.code, steps_total, &d.message);
                warnings.push(d);
            }
        }
    }
    // the species and element accounts of the last step (SF1, D119)
    let species_sum_flows = species_sum.as_ref().map(|s| s.flows.clone());
    if let Some(sp) = species_sum {
        for l in crate::species::summary_lines(&sp) {
            lg.line(&l);
        }
        if let Some(d) = crate::species::closure_finding(&sp) {
            lg.warn(&format!("{}: {}", d.code, d.message));
            warnings.push(d);
        }
        if let Some(r) = &species_res {
            for a in crate::species::accounts(&sp.flows, r) {
                last_balance.book(a);
            }
        }
    }
    let balance_summary = BalanceSummary {
        last: last_balance,
        largest_mass_relative: ledger.largest_mass_relative,
        steps: Some(ledger.steps),
        negative_steps: Some(ledger.negative_steps),
        run: Some(run_balance),
        first_law,
        first_law_run,
    };
    for d in balance::check(&balance_summary, &case.balance) {
        if d.code == crate::diag::BAL_MASS_STEP && balance_warned {
            warnings.push(d);
            continue;
        }
        // the all-speed form (step 33): kinetic energy that the momentum
        // equation loses or gains by its scheme is heat of the same cell in
        // the total energy, whose first law is checked instead (BAL004,
        // stage AS4); a gas that expands is not a scheme that adds energy
        if d.code == crate::diag::BAL_NEGATIVE_DISSIPATION && crate::compressible::wanted(&case) {
            continue;
        }
        lg.warn(&format!("{}: {}", d.code, d.message));
        steer.event(d.code, steps_total, &d.message);
        warnings.push(d);
    }
    if last || stopped {
        if let Some(rb) = &balance_summary.run {
            std::fs::write(out.join("balance.svg"), balance::chart(name, rb, true))?;
        }
        match (&full_out, fl.cht.as_deref()) {
            (Some(st), Some(c)) => {
                let v = &c.view;
                let full = Solution {
                    state: st.clone(),
                    disc: &c.fe.disc,
                    phys: c.fe.physics(),
                };
                write_outputs(
                    &v.full_case,
                    out,
                    &v.mesh,
                    &v.geo,
                    &full,
                    None,
                    &boundaries,
                    &Locator::new(&v.mesh, &v.geo),
                    Some((tr.clock.step, Some(tr.clock.time))),
                )?;
            }
            _ if !lead => {}
            _ => write_outputs(
                &case,
                out,
                mesh,
                geo,
                &sol,
                analytic_end.as_ref(),
                &boundaries,
                loc_end,
                Some((tr.clock.step, Some(tr.clock.time))),
            )?,
        }
        if lead {
            crate::case::write_radiation_walls(
                &case,
                out,
                &fl,
                Some((tr.clock.step, Some(tr.clock.time))),
            )?;
        }
        let ff = out.join("fields.vtkhdf");
        if let Some(se) = series.as_mut()
            && ff.exists()
        {
            se.add(tr.clock.step, tr.clock.time, "fields", &ff)?;
        }
        if !bt.is_empty() {
            let window = |c: &[f64]| -> Vec<(f64, f64)> {
                bt.iter()
                    .copied()
                    .zip(c.iter().copied())
                    .filter(|&(t, _)| t >= chart_start)
                    .collect()
            };
            let (cd, cl) = (window(&bcd), window(&bcl));
            let title = if chart_start.is_finite() {
                format!("{name}: force coefficients from t = {chart_start} s")
            } else {
                format!("{name}: force coefficients")
            };
            std::fs::write(
                out.join("coefficients.svg"),
                plot::chart(
                    &title,
                    "t (s)",
                    "C",
                    &[
                        Series {
                            label: "C_D",
                            points: &cd,
                            markers: false,
                        },
                        Series {
                            label: "C_L",
                            points: &cl,
                            markers: false,
                        },
                    ],
                    false,
                    false,
                ),
            )?;
        }
    }
    for l in crate::sources::report_lines(&source_reports) {
        lg.line(&l);
    }
    for sm in &scalars {
        lg.line(&crate::scalar::summary_line(sm));
    }
    for (w, c) in wall_crossing_values.iter().zip(&case.output.wall_crossings) {
        lg.line(&crate::case::wall_crossing_line(w, c));
    }
    let statistics = match (&stat_cfg, stat_start, &stat_series) {
        (Some(c), Some(s0), Some(ser)) => Some(crate::statistics::finish(
            &case,
            c,
            s0,
            ser,
            stat_fields.as_ref(),
            &stat_spectra,
            out,
            name,
            mesh,
            geo,
            (tr.clock.step, tr.clock.time),
            lg,
            warnings,
        )?),
        _ => None,
    };
    // the scalars of the sweeps: those of the full mesh in a conjugate case
    let (scalar_fields, scalar_volume): (Vec<Vec<f64>>, Vec<f64>) =
        match (&full_out, fl.cht.as_deref()) {
            (Some(st), Some(c)) => (
                st.scalars.iter().map(|x| x.phi.clone()).collect(),
                c.view.geo.cell_volume[..c.view.mesh.n_cells].to_vec(),
            ),
            _ => (
                sol.state.scalars.iter().map(|x| x.phi.clone()).collect(),
                geo.cell_volume.clone(),
            ),
        };
    let immersed = crate::immersed::forces(&case, mesh, geo, &sol.u, &sol.phys)?;
    let chemistry = match chem.as_ref() {
        Some(ch) => {
            // the fuel left in the burnt gas (stage H0)
            let burnt = match (
                species_sum_flows.as_ref(),
                case.chemistry.as_ref().and_then(|c| c.flame_speed.as_ref()),
            ) {
                (Some(fl), Some(f)) => crate::species::outflow_fraction(fl, &f.fuel, &boundaries),
                _ => None,
            };
            let s = ch.summary(&case, &boundaries, burnt)?;
            match s.flame_speed {
                Some(v) => {
                    let w = s.flame_speed_window.unwrap_or_default();
                    lg.line(&format!(
                        "chemistry {}: flame speed {v:.5} m/s (fuel consumption, mean over \
                         {:.4e} … {:.4e} s), heat release {:.4e} W",
                        s.mechanism, w[0], w[1], s.heat_release
                    ));
                    verification.push_kv("Flame speed", format!("{v:.5} m/s"));
                }
                None => lg.line(&format!(
                    "chemistry {} ({}): heat release {:.4e} W",
                    s.mechanism, s.interaction, s.heat_release
                )),
            }
            if let Some(line) = s.fine_structure_line() {
                lg.line(&line);
            }
            if let Some(line) = s.premixed_line() {
                lg.line(&line);
            }
            if let Some(n) = ch.fallback_note() {
                lg.note(&n);
            }
            if let Some(d) = ch.finding() {
                lg.warn(&format!("{}: {}", d.code, d.message));
                warnings.push(d);
            }
            Some(s)
        }
        None => None,
    };
    // the last monitor values (D425 part 3)
    if let Some(m) = &user_mons {
        for l in m.summary_lines(&mon_last) {
            lg.line(&l);
        }
    }
    let solve = Solve {
        explicit: None,
        monitors: user_mons
            .as_ref()
            .map_or_else(Vec::new, |m| m.values(&mon_last)),
        chemistry,
        immersed,
        topology: None,
        density,
        scalars,
        periodic,
        wall_probes: wall_probe_values,
        wall_crossings: wall_crossing_values,
        turbulence,
        statistics,
        remediation,
        operators,
        balance: Some(balance_summary),
        mesh: desc.into(),
        mesh_hash: crate::engine::mesh_hash(mesh),
        device: fl.device(),
        cells: nc,
        iterations: nsteps,
        converged: !stopped,
        residuals: last_rep.residuals,
        ns_per_cell_iteration: 1e9 * secs / (nc as f64 * nsteps.max(1) as f64),
        timings: fl.timings.clone(),
        amg_setups: fl.amg_setups + setups_past.0,
        sweep_setups: fl.sweep_setups + setups_past.1,
        turbulence_setups: fl.turbulence.as_ref().map_or(0, |t| t.reduction_setups()),
        errors,
        reference,
        boundaries,
        mass_imbalance,
        coefficients,
        rotors: rotor_values,
        exchangers: exchanger_final,
        nozzles: nozzle_values,
        transient: Some(TransientSummary {
            scheme: time0.scheme.label().into(),
            steps: nsteps,
            last_step: steps_total,
            time: tr.clock.time,
            dt_min: if nsteps > 0 { dt_min } else { 0.0 },
            dt_max,
            cfl_max,
            outer_mean: outer_sum as f64 / nsteps.max(1) as f64,
            cg_mean: cg_sum as f64 / nsteps.max(1) as f64,
            rejected,
            restart_from,
            stopped,
            ns_per_cell_step: 1e9 * secs / (nc as f64 * nsteps.max(1) as f64),
            heat_relative_max,
            acceleration: accel_summary,
            cycle_coupling: cycle_summary,
            frozen_flow: frozen_summary,
            mesh_motion: deform.as_ref().map(|d| crate::motion::MotionSummary {
                volume: d.volume(),
                volume_ratio_min: d.volume_ratio.0,
                volume_ratio_max: d.volume_ratio.1,
                closure_max: gcl_worst,
                host_seconds: motion_secs,
                crank_angle: d.crank().map(|c| c.0),
                device: d.crank().map(|c| c.1),
                epoch: d.event_time().and_then(|_| d.epoch()),
                events: std::mem::take(&mut carry.events),
                body: d.driven().map(crate::valve::Driven::summary),
                structure: d.structure().map(crate::fsi::Fsi::summary),
            }),
        }),
        datums: datum_summary,
        spray: spray_summary,
        nuclei: nuclei_summary,
        spray_steady: None,
        circuits: None,
        bed: None,
        phase_change: Vec::new(),
        heat_pipe: Vec::new(),
        radiation: crate::cht::radiation_summary(&fl),
        sources: source_reports,
        benchmark,
    };
    let volume = geo.cell_volume.clone();
    Ok(Some(RunOut {
        u: sol.state.u.clone(),
        scalars: scalar_fields,
        scalar_volume,
        solve,
        volume,
        stopped,
        start_values,
    }))
}

/// The mesh of this rank's solver at this moment.
fn smesh_of<'a>(
    on: &'a Option<crate::ranks::OnRanks>,
    work: &'a Option<crate::sliding::Working>,
    deform: &'a Option<crate::motion::Deforming>,
    mesh0: &'a foehncraft_mesh::Mesh,
    geo0: &'a foehncraft_mesh::Geometry,
) -> (&'a foehncraft_mesh::Mesh, &'a foehncraft_mesh::Geometry) {
    match on {
        Some(o) => (&o.local.mesh, &o.geo),
        None => current(work, deform, mesh0, geo0),
    }
}

/// C_D and C_L of the benchmark cylinder: 2 F / (ρ Ū² D H) with H the depth
/// of the slab.
/// The fields of a conjugate case on the whole mesh (stage 7d6): the state
/// `st` of [`crate::cht::full_state`] with the full case, mesh and the
/// energy view's discretisation.
fn write_full_fields(
    fl: &Flow,
    st: &crate::simplec::State,
    path: &Path,
    at: Option<(usize, Option<f64>)>,
) -> Result<()> {
    let c = fl
        .cht
        .as_deref()
        .context("the fields of a conjugate case without its energy view")?;
    let v = &c.view;
    let sol = Solution {
        state: st.clone(),
        disc: &c.fe.disc,
        phys: c.fe.physics(),
    };
    write_fields(&v.full_case, path, &v.mesh, &v.geo, &sol, None, at)
}

/// The front and back points of the benchmark (Δp), as extra probes.
pub(crate) fn benchmark_points(
    case: &FlowCase,
    mesh: &foehncraft_mesh::Mesh,
) -> Vec<(String, [f64; 3])> {
    let (lo, hi) = mesh.bounding_box();
    let zc = 0.5 * (lo[2] + hi[2]);
    match case.verification.benchmark {
        Some(_) => vec![
            (
                "benchmark_front".into(),
                [Benchmark::FRONT[0], Benchmark::FRONT[1], zc],
            ),
            (
                "benchmark_back".into(),
                [Benchmark::BACK[0], Benchmark::BACK[1], zc],
            ),
        ],
        None => Vec::new(),
    }
}

/// The steady benchmark (2D-1) of a converged solution.
pub(crate) fn steady_benchmark_of(
    case: &FlowCase,
    sol: &Solution,
    mesh: &foehncraft_mesh::Mesh,
    geo: &foehncraft_mesh::Geometry,
    loc: &Locator,
    boundaries: &[crate::case::BoundarySummary],
    immersed: &[crate::immersed::BodyForce],
) -> Option<monitor::BenchmarkResult> {
    let b = case.verification.benchmark?;
    let [cd, cl] = benchmark_coefficients(case, boundaries, immersed, mesh)?;
    let probes = Probes::new(case, &benchmark_points(case, mesh), loc, geo);
    let vals = probes.values(sol, geo);
    let (i, j) = (
        probes.index("benchmark_front")?,
        probes.index("benchmark_back")?,
    );
    Some(monitor::steady_benchmark(b, cd, cl, vals[i].1 - vals[j].1))
}

/// Log lines of a benchmark result.
pub(crate) fn log_benchmark(b: &monitor::BenchmarkResult, mut line: impl FnMut(&str)) {
    line(&format!("      {}:", b.benchmark));
    for v in &b.values {
        line(&format!(
            "        {:10} {:.5}  reference [{}, {}]  distance {:.4}",
            v.range.name, v.value, v.range.lower, v.range.upper, v.deviation
        ));
    }
}

/// The drag and lift coefficients of the benchmark body: the boundary
/// `benchmark_boundary` (default `cylinder`), or else the immersed body of
/// that name (L13 stage 1).
fn benchmark_coefficients(
    case: &FlowCase,
    boundaries: &[crate::case::BoundarySummary],
    immersed: &[crate::immersed::BodyForce],
    mesh: &foehncraft_mesh::Mesh,
) -> Option<[f64; 2]> {
    let b = case.verification.benchmark?;
    let name = case
        .verification
        .benchmark_boundary
        .clone()
        .unwrap_or_else(|| "cylinder".into());
    let force = match boundaries.iter().find(|p| p.name == name) {
        Some(p) => p.force,
        None => immersed.iter().find(|b| b.name == name)?.force,
    };
    let (lo, hi) = mesh.bounding_box();
    let depth = hi[2] - lo[2];
    let u = b.mean_velocity();
    let q = 0.5 * case.rho() * u * u * Benchmark::DIAMETER * depth;
    Some([force[0] / q, force[1] / q])
}

fn suffix_name(base: &str, _desc: &str, last: bool) -> String {
    if last {
        format!("{base}.csv")
    } else {
        format!("{base}_run.csv")
    }
}

/// The time scheme label (for reports).
pub fn scheme_label(s: TimeScheme) -> &'static str {
    s.label()
}
