//! `adjoint.solve` and `gradient.check`: from a case file to derivatives.
//!
//! The flow is solved with the solver and settings of the case, then
//! Newton's method takes the state to round-off of the same discrete
//! equations: the derivative is that of the discrete solution, so what the
//! iteration left over would be an error of the derivative. The number of
//! Newton steps and the residual before and after are in the report.

use super::objective::Objectives;
use super::parameters::{self, Base, Parameter, Rate, Reader};
use super::{AdjointSection, inputs_of, model, point};
use crate::diag::{self, Diagnostic};
use crate::session::Session;
use anyhow::Result;
use foehncraft_adjoint::krylov::Limits;
use foehncraft_adjoint::model::{Inputs, Model, Vector};
use foehncraft_adjoint::precondition::{Settings, Simple};
use foehncraft_adjoint::reverse::{Linearisation, Seeds};
use foehncraft_adjoint::solve::{self, Scales};
use foehncraft_core::{Complex, Real};
use schemars::JsonSchema;
use serde::Serialize;
use std::path::Path;
use std::time::Instant;

/// Format of the reports.
pub const FORMAT: &str = "foehn.adjoint";

/// Scaled residual that Newton's method aims at.
const NEWTON: f64 = 1e-13;
/// The largest scaled residual the adjoint is taken at.
const SOLVED: f64 = 1e-9;
/// Reduction of the linear systems inside Newton's method.
const INNER: f64 = 1e-4;
/// Above this number of cells the blocks of the linearised faces are made
/// again in every product instead of stored (about 1.3 kB per face).
const STORE: usize = 1_000_000;

/// What a call of [`solve()`] or [`check`] asks for; empty lists take those
/// of `[adjoint]`.
#[derive(Debug, Clone, Default)]
pub struct Request {
    /// Objectives.
    pub objectives: Vec<String>,
    /// Parameters.
    pub parameters: Vec<String>,
}

/// The surroundings of a call.
pub struct Host<'a> {
    /// Reads the case with overrides.
    pub read: &'a Reader<'a>,
    /// The case as text with its overrides applied.
    pub table: &'a toml::Table,
    /// Log lines.
    pub log: &'a mut (dyn FnMut(&str) + Send),
    /// Asked between iterations: a reason to stop.
    pub stop: &'a (dyn Fn() -> Option<String> + Sync),
}

/// The flow under the adjoint.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Primal {
    /// Outer iterations of the flow solver.
    pub iterations: usize,
    /// Its largest residual at the end.
    pub residual: f64,
    /// Largest scaled residual of the equations before Newton's method and
    /// after each of its steps.
    pub newton: Vec<f64>,
    /// Iterations of the linear solves in Newton's method.
    pub newton_linear_iterations: usize,
    /// Seconds.
    pub seconds: f64,
}

/// One derivative.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Derivative {
    /// The parameter: its path in the case.
    pub parameter: String,
    /// Its value.
    pub value: f64,
    /// dJ/dp.
    pub derivative: f64,
    /// (p/J) dJ/dp: per cent of J per per cent of the parameter; absent
    /// where J or p is zero.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub relative: Option<f64>,
}

/// One objective with its derivatives.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Gradient {
    /// The monitor.
    pub objective: String,
    /// Its unit.
    pub unit: String,
    /// Its value.
    pub value: f64,
    /// The derivatives, in the order of the parameters.
    pub gradient: Vec<Derivative>,
    /// The adjoint solve reached its tolerance.
    pub converged: bool,
    /// Iterations of the adjoint solve.
    pub iterations: usize,
    /// Relative residual of the adjoint equations, before the first
    /// iteration and after every one.
    pub residuals: Vec<f64>,
    /// Seconds of the adjoint solve.
    pub seconds: f64,
}

/// The output of `adjoint.solve`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Report {
    /// `foehn.adjoint`.
    pub format: &'static str,
    /// Version of the format.
    pub format_version: u32,
    /// Cells of the mesh.
    pub cells: usize,
    /// The flow under the adjoint.
    pub primal: Primal,
    /// One entry per objective.
    pub objectives: Vec<Gradient>,
    /// What the derivatives do not hold.
    pub limitations: Vec<String>,
    /// Seconds in all.
    pub seconds: f64,
    /// The fields file, when one was written.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fields: Option<String>,
}

impl Report {
    /// Every adjoint solve reached its tolerance.
    pub fn converged(&self) -> bool {
        self.objectives.iter().all(|o| o.converged)
    }
}

/// One derivative computed in the ways of the check.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Comparison {
    /// The objective.
    pub objective: String,
    /// The parameter.
    pub parameter: String,
    /// The adjoint: one linear solve per objective.
    pub adjoint: f64,
    /// The tangent: the same linear system solved forward for the
    /// parameter, with products that share no code with the adjoint.
    pub tangent: f64,
    /// The complex step (Squire & Trapp 1998): the nonlinear equations
    /// solved in complex numbers at p + i 10⁻³⁰, exact to round-off.
    pub complex_step: f64,
    /// The central difference of two full solves at p ± h.
    pub finite_difference: f64,
    /// h.
    pub step: f64,
    /// Its distance from the central difference at p ± 4h.
    pub finite_difference_error: f64,
    /// Largest difference of the tangent and the complex step from the
    /// adjoint, relative (a derivative below 1 % of J/p is measured in
    /// that).
    pub error: f64,
    /// Relative difference of the finite difference from the adjoint.
    pub finite_difference_distance: f64,
    /// Both are inside the tolerances of the check.
    pub passed: bool,
}

/// The output of `gradient.check`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct CheckReport {
    /// `foehn.adjoint-check`.
    pub format: &'static str,
    /// Cells of the mesh.
    pub cells: usize,
    /// The flow under the adjoint.
    pub primal: Primal,
    /// One entry per objective and parameter.
    pub comparisons: Vec<Comparison>,
    /// The largest `error` of them.
    pub max_error: f64,
    /// The tolerance of `error`.
    pub tolerance: f64,
    /// The tolerance of `finite_difference_distance`, on top of
    /// `finite_difference_error`.
    pub finite_difference_tolerance: f64,
    /// Every comparison passed.
    pub passed: bool,
    /// Seconds in all.
    pub seconds: f64,
}

/// Fields of a solved adjoint on the mesh of the case, one set per
/// objective.
pub struct Sensitivity {
    /// The objective.
    pub objective: String,
    /// ∂J/∂F per cell: by a force on the fluid of the cell (N). This is
    /// the adjoint velocity.
    pub force: Vec<[f64; 3]>,
    /// The multiplier of the continuity equation of each cell, the adjoint
    /// pressure: ∂J by a mass source of the cell (kg/s).
    pub mass: Vec<f64>,
    /// ∂J/∂(σV) per cell: by a resistance −σu in the cell, σ in
    /// kg/(m³ s), per cell volume.
    pub resistance: Vec<f64>,
    /// ∂J/∂u_b per boundary face and face area: by the velocity prescribed
    /// there (zero where the boundary prescribes none).
    pub velocity: Vec<[f64; 3]>,
    /// ∂J/∂p_b per boundary face and face area: by the prescribed pressure.
    pub pressure: Vec<f64>,
}

/// The threads of `[run] threads` for the adjoint, those of the process
/// without them.
struct Threads(Option<rayon::ThreadPool>);

impl Threads {
    fn new(n: Option<usize>) -> Result<Self> {
        Ok(Self(match n {
            Some(n) => Some(rayon::ThreadPoolBuilder::new().num_threads(n).build()?),
            None => None,
        }))
    }

    fn run<R: Send>(&self, f: impl FnOnce() -> R + Send) -> R {
        match &self.0 {
            Some(p) => p.install(f),
            None => f(),
        }
    }
}

/// The flow with its equations, ready for derivatives.
struct Ready {
    threads: Threads,
    session: Session,
    section: AdjointSection,
    names: Vec<String>,
    parameters: Vec<Parameter>,
    x: Inputs<f64>,
    q: Vector<f64>,
    primal: Primal,
}

fn state_error(message: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::ADJ_STATE, message))
}

fn halt(host: &Host) -> Result<()> {
    match (host.stop)() {
        Some(reason) => anyhow::bail!("stopped: {reason}"),
        None => Ok(()),
    }
}

impl AdjointSection {
    fn limits(&self, tolerance: f64) -> Limits {
        Limits {
            tolerance,
            max_iterations: self.max_iterations,
            restart: self.restart,
        }
    }
}

/// Solves the flow of the case and polishes it with Newton's method.
fn prepare(request: &Request, host: &mut Host) -> Result<Ready> {
    let case = (host.read)(&[])?;
    let section = case.adjoint.clone();
    let choose =
        |given: &[String], own: &[String]| if given.is_empty() { own } else { given }.to_vec();
    let names = choose(&request.objectives, &section.objectives);
    let paths = choose(&request.parameters, &section.parameters);
    if names.is_empty() {
        return Err(diag::err(
            Diagnostic::new(
                diag::ADJ_OBJECTIVE,
                "the adjoint needs an objective: `[adjoint] objectives = [\"<monitor>\"]`",
            )
            .key("adjoint.objectives"),
        ));
    }
    let mut parameters = Vec::new();
    for p in &paths {
        parameters.extend(parameters::find(host.table, p)?);
    }
    let start = Instant::now();
    let threads = Threads::new(case.run.threads)?;
    let mut session = Session::open(&case, &mut *host.log)?;
    super::supported(&session.fl)?;
    // the names are wrong before the flow is solved, not after
    let objectives = Objectives::new(session.case(), &session.mesh)?;
    for n in &names {
        objectives.find(n)?;
    }
    let (tolerance, limit) = (
        session.case().solver.tolerance,
        session.case().solver.max_iterations,
    );
    let mut residual = f64::INFINITY;
    let mut iterations = 0;
    while iterations < limit && residual > tolerance {
        halt(host)?;
        session.fl.keep_valid()?;
        let r = match session.fl.iterate() {
            Ok(r) => r,
            Err(e) => {
                session.fl.rewind()?;
                return Err(e);
            }
        };
        residual = r.max();
        iterations += 1;
        if iterations % 200 == 0 {
            (host.log)(&format!(
                "flow: iteration {iterations}, residual {residual:.2e}"
            ));
        }
    }
    let x = inputs_of(&session)?;
    let (_, q) = point(&mut session.fl)?;
    let (q, newton) = {
        let model = model(&session.fl)?;
        threads.run(|| {
            solve::newton(
                &model,
                &x,
                &q,
                Settings::default(),
                section.limits(INNER),
                NEWTON,
                20,
            )
        })?
    };
    let last = newton.residuals.last().copied().unwrap_or(f64::NAN);
    let primal = Primal {
        iterations,
        residual,
        newton: newton.residuals,
        newton_linear_iterations: newton.linear_iterations,
        seconds: start.elapsed().as_secs_f64(),
    };
    (host.log)(&format!(
        "flow: {iterations} iterations to {residual:.2e}, Newton {} steps to {last:.2e} \
         ({:.1} s)",
        primal.newton.len().saturating_sub(1),
        primal.seconds
    ));
    if last.is_nan() || last > SOLVED {
        return Err(state_error(format!(
            "the flow is no solution of the steady equations: the solver stopped at a residual \
             of {residual:.2e} after {iterations} iterations and Newton's method at {last:.2e}. \
             Raise `solver.max_iterations`; if the residual does not fall, the flow is not \
             steady and has no steady derivative"
        )));
    }
    Ok(Ready {
        threads,
        session,
        section,
        names,
        parameters,
        x,
        q,
        primal,
    })
}

impl Ready {
    fn base<'a>(&'a self, model: &'a Model<'a>, read: &'a Reader<'a>) -> Base<'a> {
        Base {
            read,
            mesh: &self.session.mesh,
            geo: &self.session.geo,
            model,
            mesh_section: toml::Value::try_from(&self.session.case().mesh).ok(),
        }
    }
}

/// The sums of `o` at a state.
fn sums<T: Real>(
    o: &Objectives,
    model: &Model,
    x: &Inputs<T>,
    q: &Vector<T>,
    fields: &foehncraft_adjoint::model::Fields<T>,
) -> Vec<T> {
    o.parts
        .iter()
        .map(|p| p.value(model, x, q, fields))
        .collect()
}

/// The adjoint of one objective.
struct Solved {
    column: usize,
    /// ∂L/∂x: the total derivative of J by every input of the equations.
    inputs: Inputs<f64>,
    lambda: Vector<f64>,
    gradient: Gradient,
}

fn adjoint_of(
    ready: &Ready,
    lin: &Linearisation,
    prec: &Simple,
    scales: &Scales,
    objectives: &Objectives,
    name: &str,
    host: &mut Host,
) -> Result<Solved> {
    let start = Instant::now();
    let column = objectives.find(name)?;
    let v = sums(objectives, lin.model, lin.x, lin.q, &lin.fields);
    let value = objectives.columns(&v, &vec![0.0; v.len()])[column].0;
    let mut seeds = Seeds::zeros(lin.model);
    for (part, w) in objectives.parts.iter().zip(objectives.weights(column, &v)) {
        part.seed(w, lin, &mut seeds);
    }
    let zero = Vector::zeros(lin.model.cells(), lin.model.faces());
    let b = lin.pullback(&zero, Some(&seeds)).0.convert(|v| -v);
    let mut stopped = None;
    let limits = ready.section.limits(ready.section.tolerance);
    let (lambda, history) = ready.threads.run(|| {
        solve::adjoint(lin, prec, scales, &b, limits, |i, r| {
            if i > 0 && i % 50 == 0 {
                (host.log)(&format!(
                    "adjoint of {name}: iteration {i}, residual {r:.2e}"
                ));
            }
            stopped = (host.stop)();
            stopped.is_none()
        })
    });
    if let Some(reason) = stopped {
        anyhow::bail!("stopped: {reason}");
    }
    let (_, inputs) = lin.pullback(&lambda, Some(&seeds));
    let seconds = start.elapsed().as_secs_f64();
    (host.log)(&format!(
        "adjoint of {name} = {value:.6e} {}: {} iterations to {:.2e} ({seconds:.1} s)",
        objectives.unit(column),
        history.iterations(),
        history.last()
    ));
    if !history.converged {
        (host.log)(&format!(
            "{}: the adjoint of `{name}` stopped at {:.2e}, above its tolerance {:.1e}",
            diag::ADJ_LINEAR,
            history.last(),
            ready.section.tolerance
        ));
    }
    Ok(Solved {
        column,
        inputs,
        lambda,
        gradient: Gradient {
            objective: name.into(),
            unit: objectives.unit(column).into(),
            value,
            gradient: Vec::new(),
            converged: history.converged,
            iterations: history.iterations(),
            residuals: history.residuals,
            seconds,
        },
    })
}

/// Solves the flow and one adjoint system per objective; the derivatives by
/// the parameters and the sensitivity fields.
pub fn solve(request: &Request, host: &mut Host) -> Result<(Report, Session, Vec<Sensitivity>)> {
    let start = Instant::now();
    let ready = prepare(request, host)?;
    let mut fields = Vec::new();
    let mut gradients = Vec::new();
    {
        let model = model(&ready.session.fl)?;
        let objectives = Objectives::new(ready.session.case(), &ready.session.mesh)?;
        let store = model.cells() <= STORE;
        let run = &ready.threads;
        let lin = run.run(|| Linearisation::new(&model, &ready.x, &ready.q, store))?;
        let prec = run.run(|| Simple::new(&lin, Settings::default()))?;
        let scales = Scales::of(&lin);
        let mut solved = Vec::new();
        for n in &ready.names {
            solved.push(adjoint_of(
                &ready,
                &lin,
                &prec,
                &scales,
                &objectives,
                n,
                host,
            )?);
        }
        let base = ready.base(&model, host.read);
        for p in &ready.parameters {
            halt(host)?;
            let rate = Rate::new(p, &base)?;
            let direct = rate.explicit(|o| sums(o, &model, &ready.x, &ready.q, &lin.fields));
            for s in &mut solved {
                let d = s.inputs.dot(&rate.inputs) + direct[s.column];
                let j = s.gradient.value;
                (host.log)(&format!(
                    "d {} / d {} = {d:.9e}",
                    s.gradient.objective, p.name
                ));
                s.gradient.gradient.push(Derivative {
                    parameter: p.name.clone(),
                    value: p.value,
                    derivative: d,
                    relative: (j != 0.0 && p.value != 0.0).then_some(p.value / j * d),
                });
            }
        }
        for s in solved {
            fields.push(sensitivity(&model, &s));
            gradients.push(s.gradient);
        }
    }
    let mut session = ready.session;
    put_back(&mut session, &ready.q)?;
    Ok((
        Report {
            format: FORMAT,
            format_version: 1,
            cells: session.cells(),
            primal: ready.primal,
            objectives: gradients,
            limitations: vec![
                "derivatives of the discrete solution on this mesh: the discretisation error \
                 of the objective and of its derivatives needs a second mesh"
                    .into(),
                "steady laminar flow of constant density; the derivative by the shape of the \
                 geometry is not covered yet"
                    .into(),
            ],
            seconds: start.elapsed().as_secs_f64(),
            fields: None,
        },
        session,
        fields,
    ))
}

/// The state of Newton's method back in the flow solver, for the outputs.
fn put_back(s: &mut Session, q: &Vector<f64>) -> Result<()> {
    let f = s.fl.f;
    for (i, b) in f.u.all().into_iter().enumerate() {
        let u: Vec<f64> = q.u.iter().map(|u| u[i]).collect();
        s.fl.dev.upload(b, &u)?;
    }
    s.fl.dev.upload(f.p, &q.p)?;
    s.fl.dev.upload(f.mass_flux, &q.m)
}

fn sensitivity(model: &Model, s: &Solved) -> Sensitivity {
    let d = model.disc;
    let area = |fb: usize| {
        let a = d.face_area.get(d.n_interior + fb);
        (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
    };
    Sensitivity {
        objective: s.gradient.objective.clone(),
        force: s.inputs.source.clone(),
        // R_c = Σ ṁ − (mass source): ∂J/∂(source) = −λ_c
        mass: s.lambda.p.iter().map(|l| -l).collect(),
        resistance: s.inputs.sink.clone(),
        velocity: s
            .inputs
            .ub
            .iter()
            .enumerate()
            .map(|(fb, v)| v.map(|v| v / area(fb)))
            .collect(),
        pressure: s
            .inputs
            .pset
            .iter()
            .enumerate()
            .map(|(fb, v)| v / area(fb))
            .collect(),
    }
}

/// Relative size of the step of the finite differences. It is small on
/// purpose: a face whose flux changes sign inside the step switches its
/// upwind cell, which puts a kink into J, and the error of a difference
/// across kinks falls with the first power of the step only. The states are
/// solved to round-off, so a small step loses little.
const DIFFERENCE: f64 = 1e-5;
/// The imaginary step.
const TINY: f64 = 1e-30;

/// The derivatives by every parameter four ways: the adjoint, the tangent,
/// the complex step and finite differences of full solves (the ladder of
/// D222 on a case of the user).
pub fn check(request: &Request, host: &mut Host) -> Result<CheckReport> {
    let start = Instant::now();
    let ready = prepare(request, host)?;
    if ready.parameters.is_empty() {
        return Err(diag::err(
            Diagnostic::new(
                diag::ADJ_PARAMETER,
                "the check needs a parameter: `[adjoint] parameters = [\"<key>\"]`",
            )
            .key("adjoint.parameters"),
        ));
    }
    let section = &ready.section;
    let settings = Settings::default();
    let model = model(&ready.session.fl)?;
    let objectives = Objectives::new(ready.session.case(), &ready.session.mesh)?;
    let run = &ready.threads;
    let store = model.cells() <= STORE;
    let lin = run.run(|| Linearisation::new(&model, &ready.x, &ready.q, store))?;
    let prec = run.run(|| Simple::new(&lin, settings))?;
    let scales = Scales::of(&lin);
    let mut solved = Vec::new();
    for n in &ready.names {
        solved.push(adjoint_of(
            &ready,
            &lin,
            &prec,
            &scales,
            &objectives,
            n,
            host,
        )?);
    }
    let zero = Vector::zeros(model.cells(), model.faces());
    let v = sums(&objectives, &model, &ready.x, &ready.q, &lin.fields);
    // the adjoint and the tangent carry the tolerance of their systems
    let tolerance = (100.0 * section.tolerance).max(1e-10);
    let fd_tolerance = 1e-5_f64.max(tolerance);
    let mut comparisons = Vec::new();
    let base = ready.base(&model, host.read);
    for p in &ready.parameters {
        halt(host)?;
        let rate = Rate::new(p, &base)?;
        let direct = rate.explicit(|o| sums(o, &model, &ready.x, &ready.q, &lin.fields));
        // the tangent
        let b = lin.push(&zero, Some(&rate.inputs))?.convert(|v| -v);
        let limits = section.limits(section.tolerance);
        let (qdot, _) =
            run.run(|| solve::tangent(&lin, &prec, &scales, &b, limits, |_, _| true))?;
        let moved = lin.push_fields(&qdot, &rate.inputs)?;
        let dual = foehncraft_core::Dual::<1>::new;
        let xd = ready.x.zip(&rate.inputs, |a, b| dual(a, [b]));
        let qd = ready.q.zip(&qdot, |a, b| dual(a, [b]));
        let rates: Vec<f64> = sums(&objectives, &model, &xd, &qd, &moved)
            .iter()
            .map(|v| v.d[0])
            .collect();
        let tangent = objectives.columns(&v, &rates);
        // the complex step
        halt(host)?;
        let xc = ready.x.zip(&rate.inputs, |a, b| Complex::new(a, TINY * b));
        let limits = section.limits(1e-6);
        let (qc, _) =
            run.run(|| solve::complex(&model, &xc, &ready.q, settings, limits, TINY, 8))?;
        let (fc, _) = model.evaluate(&xc, &qc)?;
        let rates: Vec<f64> = sums(&objectives, &model, &xc, &qc, &fc)
            .iter()
            .map(|v| v.im / TINY)
            .collect();
        let complex = objectives.columns(&v, &rates);
        // full solves on both sides of the parameter
        let step = DIFFERENCE * p.size;
        let at = |k: f64| -> Result<Vec<f64>> {
            halt(host)?;
            let (x, o) = p.at(p.value + k * step, &base)?;
            let limits = section.limits(INNER);
            let (q, r) =
                run.run(|| solve::newton(&model, &x, &ready.q, settings, limits, NEWTON, 20))?;
            let last = r.residuals.last().copied().unwrap_or(f64::NAN);
            if last.is_nan() || last > SOLVED {
                return Err(state_error(format!(
                    "no solution of the flow with `{}` = {:e} (residual {last:.2e})",
                    p.name,
                    p.value + k * step
                )));
            }
            let (f, _) = model.evaluate(&x, &q)?;
            let s = sums(&o, &model, &x, &q, &f);
            Ok(o.columns(&s, &vec![0.0; s.len()])
                .into_iter()
                .map(|c| c.0)
                .collect())
        };
        let (a, b, c, d) = (at(-4.0)?, at(4.0)?, at(-1.0)?, at(1.0)?);
        for s in &solved {
            let i = s.column;
            let adjoint = s.inputs.dot(&rate.inputs) + direct[i];
            let tangent = tangent[i].1 + direct[i];
            let complex_step = complex[i].1 + direct[i];
            let finite_difference = (d[i] - c[i]) / (2.0 * step);
            let wide = (b[i] - a[i]) / (8.0 * step);
            // a derivative that is zero by symmetry has no size of its own
            let floor = 1e-2 * (s.gradient.value / p.size).abs();
            let size = [adjoint, complex_step, floor]
                .iter()
                .fold(f64::MIN_POSITIVE, |m, v| m.max(v.abs()));
            let error = (tangent - adjoint)
                .abs()
                .max((complex_step - adjoint).abs())
                / size;
            let spread = (finite_difference - wide).abs();
            let distance = (finite_difference - adjoint).abs() / size;
            let passed = error <= tolerance && distance <= fd_tolerance + spread / size;
            (host.log)(&format!(
                "{}  d {} / d {}: adjoint {adjoint:.12e}, tangent {tangent:.12e}, complex step \
                 {complex_step:.12e}, finite difference {finite_difference:.8e}",
                if passed { "PASS" } else { "FAIL" },
                s.gradient.objective,
                p.name
            ));
            comparisons.push(Comparison {
                objective: s.gradient.objective.clone(),
                parameter: p.name.clone(),
                adjoint,
                tangent,
                complex_step,
                finite_difference,
                step,
                finite_difference_error: spread,
                error,
                finite_difference_distance: distance,
                passed,
            });
        }
    }
    Ok(CheckReport {
        format: "foehn.adjoint-check",
        cells: model.cells(),
        primal: ready.primal.clone(),
        max_error: comparisons.iter().fold(0.0, |m, c| m.max(c.error)),
        passed: comparisons.iter().all(|c| c.passed),
        comparisons,
        tolerance,
        finite_difference_tolerance: fd_tolerance,
        seconds: start.elapsed().as_secs_f64(),
    })
}

/// Writes the flow and the sensitivity fields to a VTKHDF file; one name
/// set per objective, with its name in front when there are several.
#[cfg(feature = "hdf5")]
pub fn write_fields(path: &Path, session: &mut Session, all: &[Sensitivity]) -> Result<bool> {
    use foehncraft_mesh::vtkhdf::{Attr, CellField, FaceField, write_all};
    let offsets = {
        let c = session.case();
        c.pressure_frame
            .as_ref()
            .and_then(|f| f.cell_offsets(c, &session.mesh))
    };
    let s = session.fl.state()?;
    let mut p = s.p;
    if let Some(o) = offsets {
        for (p, o) in p.iter_mut().zip(&o) {
            *p += o;
        }
    }
    let speed = (0..p.len())
        .map(|c| foehncraft_mesh::geometry::norm(s.u.get(c)))
        .collect();
    let mut cells: Vec<(String, Vec<f64>)> = vec![
        ("velocity_x".into(), s.u.x),
        ("velocity_y".into(), s.u.y),
        ("velocity_z".into(), s.u.z),
        ("speed".into(), speed),
        ("pressure".into(), p),
    ];
    let mut faces: Vec<(String, Vec<f64>)> = Vec::new();
    let axis = ["x", "y", "z"];
    for a in all {
        let name = |n: &str| {
            if all.len() == 1 {
                n.to_string()
            } else {
                format!("{}_{n}", a.objective.replace('.', "_"))
            }
        };
        let part = |v: &[[f64; 3]], i: usize| v.iter().map(|v| v[i]).collect::<Vec<f64>>();
        for (i, x) in axis.iter().enumerate() {
            cells.push((name(&format!("adjoint_velocity_{x}")), part(&a.force, i)));
        }
        cells.push((
            name("adjoint_speed"),
            a.force
                .iter()
                .map(|v| foehncraft_mesh::geometry::norm(*v))
                .collect(),
        ));
        cells.push((name("adjoint_pressure"), a.mass.clone()));
        cells.push((name("resistance_sensitivity"), a.resistance.clone()));
        for (i, x) in axis.iter().enumerate() {
            faces.push((
                name(&format!("boundary_velocity_sensitivity_{x}")),
                part(&a.velocity, i),
            ));
        }
        faces.push((name("boundary_pressure_sensitivity"), a.pressure.clone()));
    }
    let cells: Vec<CellField> = cells
        .iter()
        .map(|(name, values)| CellField { name, values })
        .collect();
    let faces: Vec<FaceField> = faces
        .iter()
        .map(|(name, values)| FaceField { name, values })
        .collect();
    write_all(
        path,
        &session.mesh,
        &cells,
        &faces,
        &[
            ("foehncraft_format", Attr::Str("foehncraft-adjoint-fields")),
            ("foehncraft_format_version", Attr::U64(1)),
            ("foehncraft_version", Attr::Str(foehncraft_core::VERSION)),
        ],
    )?;
    Ok(true)
}

/// Without the `hdf5` feature no fields are written.
#[cfg(not(feature = "hdf5"))]
pub fn write_fields(_: &Path, _: &mut Session, _: &[Sensitivity]) -> Result<bool> {
    Ok(false)
}

/// Memory (bytes) the adjoint adds to the flow run: the stored face blocks,
/// the directions of the linear solver, the matrices of the
/// preconditioner.
pub fn memory(cells: usize, faces: usize, restart: usize) -> f64 {
    let (nc, nf) = (cells as f64, faces as f64);
    let blocks = if cells <= STORE { 1300.0 * nf } else { 0.0 };
    let krylov = 2.0 * (restart as f64 + 1.0) * 8.0 * (4.0 * nc + nf);
    blocks + krylov + 600.0 * nc
}
