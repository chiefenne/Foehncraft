//! The height of the first boundary-fitted layer from the y⁺ asked for
//! (L13 stage 3g, D231).
//!
//! `[immersed.layers] y_plus` stands in place of `first_height`: the y⁺ of
//! the first cell centre that 95 % of the area of every wall with layers
//! stays at or below. The height that gives it depends on the wall shear,
//! which is a result of the run, so a steady run finds it before it starts:
//!
//! 1. A first guess from the turbulent flat plate: c_f = 0.026 / Re_L^(1/7)
//!    (White, *Fluid Mechanics*), u_τ = U √(c_f / 2) and, since the centre
//!    of the first cell lies at half its height, h = 2 y⁺ ν / u_τ. U is the
//!    largest speed given at a boundary or as a start value, L the largest
//!    extent of the bodies inside the mesh.
//! 2. The case runs a few iterations on the mesh with this height
//!    (`CHUNK` at a time) and its y⁺ is measured. y⁺ is proportional to
//!    the height as long as the wall shear does not depend on it, so the
//!    next height is h · asked / measured. A height more than twice off is
//!    corrected at once; a closer one is judged when y⁺ stands still
//!    (`SETTLED`).
//! 3. The height is accepted within `BAND` of the y⁺ asked for. The run
//!    goes on from the fields of the last trial, which has the same mesh:
//!    the iterations spent on it are not lost.
//!
//! The trials write into the folder `first_height` of the output. The
//! height found is in `case.resolved.toml`, in the log and in the report,
//! so that the case can be run again with `first_height`.

use crate::case::{FlowCase, FlowReport};
use crate::diag::{self, Diagnostic};
use crate::engine::Steer;
use crate::immersed::Body;
use anyhow::{Context, Result};
use serde::Serialize;
use std::path::{Path, PathBuf};

/// Iterations between two looks at y⁺.
const CHUNK: usize = 100;
/// The most looks per height.
const LOOKS: usize = 6;
/// The most heights tried.
const TRIES: usize = 4;
/// y⁺ stands still: it changes by less than this from one look to the next.
const SETTLED: f64 = 0.05;
/// A height is accepted when y⁺ is this close to the one asked for.
const BAND: f64 = 0.15;

/// The first guess of the height.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, schemars::JsonSchema)]
pub struct Guess {
    /// Height of the first cell (m).
    pub height: f64,
    /// The speed U it was made with (m/s; 0: none is given, and the height
    /// is L/1000).
    pub speed: f64,
    /// The length L (m).
    pub length: f64,
    /// U L / ν.
    pub reynolds: f64,
}

/// One look at y⁺.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct Look {
    /// Height of the first cell (m).
    pub first_height: f64,
    /// Iterations on this mesh.
    pub iterations: usize,
    /// The largest area-weighted mean y⁺ of the walls with layers.
    pub mean: f64,
    /// The y⁺ that 95 % of the area stays at or below (the largest of the
    /// walls with layers).
    pub p95: f64,
    /// The largest y⁺.
    pub max: f64,
}

/// The search for the first height, in the report of the run.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct Search {
    /// The y⁺ asked for.
    pub y_plus: f64,
    /// The first guess.
    pub guess: Guess,
    /// The looks at y⁺, in order.
    pub looks: Vec<Look>,
    /// The height the run uses (m).
    pub first_height: f64,
}

/// How a search ended.
pub(crate) enum End {
    /// A height, and the restart file of the last trial when it has the mesh
    /// of the run.
    Found(Search, Option<PathBuf>),
    /// The run was asked to stop during a trial.
    Stopped(Box<FlowReport>),
}

/// The y⁺ asked for in place of a height.
pub fn wanted(case: &FlowCase) -> Option<f64> {
    if !case.immersed.is_layered() {
        return None;
    }
    case.immersed.layers.as_ref()?.y_plus
}

fn bad(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::IMM_CONFIG, msg).key("immersed.layers.y_plus"))
}

/// The settings that do not go with `y_plus`.
pub fn check(case: &FlowCase) -> Result<()> {
    let Some(y) = wanted(case) else {
        return Ok(());
    };
    if !(y > 0.0 && y.is_finite()) {
        return Err(bad(format!(
            "[immersed.layers] y_plus = {y}: give a value > 0"
        )));
    }
    let l = case.immersed.layers.as_ref();
    if l.is_some_and(|l| l.first_height.is_some()) {
        return Err(bad(
            "[immersed.layers]: give `first_height` or `y_plus`, not both".into(),
        ));
    }
    let what = if case.turbulence.is_laminar() {
        "a laminar case, whose layers follow from the boundary layer thickness"
    } else if case.time.is_some() || crate::explicit::wanted(case) {
        "a transient case; run it steady first"
    } else if case.run.restart.is_some() {
        "`[run] restart`, which needs the mesh of the run it continues; its log and its \
         case.resolved.toml name the height"
    } else if !case.run.ranks.is_empty() {
        "`[run] ranks`"
    } else {
        return Ok(());
    };
    Err(bad(format!(
        "[immersed.layers] y_plus does not go with {what}; give `first_height`"
    )))
}

/// The largest speed the case gives as a number: at an inlet, at a moving
/// wall or as the start value.
fn speed(case: &FlowCase) -> f64 {
    use crate::bc::BoundaryCondition as Bc;
    let norm = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let of = |v: &crate::expr::Vector| crate::expr::numbers(v).map_or(0.0, norm);
    case.boundary
        .values()
        .map(|b| match b {
            Bc::Wall { velocity, .. } => of(velocity),
            Bc::VelocityInlet {
                velocity,
                normal_velocity,
                max_velocity,
                ..
            } => velocity
                .as_ref()
                .map_or(0.0, of)
                .max(
                    normal_velocity
                        .as_ref()
                        .and_then(|s| s.number())
                        .map_or(0.0, f64::abs),
                )
                .max(max_velocity.map_or(0.0, f64::abs)),
            _ => 0.0,
        })
        .fold(norm(case.initial.uniform_velocity()), f64::max)
}

/// The flat-plate guess for the height that gives `y_plus`, with the bodies
/// `bs` in a mesh that fills `lo`–`hi`.
pub(crate) fn guess(
    case: &FlowCase,
    y_plus: f64,
    bs: &[Body],
    lo: [f64; 3],
    hi: [f64; 3],
) -> Guess {
    let length = bs.iter().map(|b| b.extent(lo, hi)).fold(0.0, f64::max);
    flat_plate(y_plus, speed(case), length, case.mu() / case.rho())
}

fn flat_plate(y_plus: f64, speed: f64, length: f64, nu: f64) -> Guess {
    let reynolds = speed * length / nu;
    let height = if reynolds > 0.0 && reynolds.is_finite() {
        let cf = 0.026 / reynolds.powf(1.0 / 7.0);
        2.0 * y_plus * nu / (speed * (0.5 * cf).sqrt())
    } else {
        1e-3 * length
    };
    Guess {
        height,
        speed,
        length,
        reynolds,
    }
}

/// The y⁺ of the walls with layers in the last solve of `rep`.
fn look(case: &FlowCase, rep: &FlowReport, h: f64, bodies: &[String]) -> Option<Look> {
    let s = rep.solves.last()?;
    let t = s.turbulence.as_ref()?;
    let mut l = Look {
        first_height: h,
        iterations: s.iterations.min(case.solver.max_iterations),
        mean: 0.0,
        p95: 0.0,
        max: 0.0,
    };
    for w in t.walls.iter().filter(|w| is_of(&w.boundary, bodies)) {
        l.mean = l.mean.max(w.mean);
        l.p95 = l.p95.max(w.p95);
        l.max = l.max.max(w.max);
    }
    (l.p95 > 0.0 && l.p95.is_finite()).then_some(l)
}

/// The name of the wall of a body: that of the body, or `interface-<region>`
/// when it is kept as a solid region.
fn wall_of(case: &FlowCase, body: &str) -> String {
    match crate::immersed::solid_region_of(case, body) {
        Some(region) => format!("{}{region}", crate::cht::INTERFACE),
        None => body.to_string(),
    }
}

/// True if the wall `boundary` belongs to one of the bodies: it has a name of
/// [`wall_of`], or that of one of the patches of a body, `<body>-<patch>`.
fn is_of(boundary: &str, bodies: &[String]) -> bool {
    bodies.iter().any(|b| {
        boundary
            .strip_prefix(b.as_str())
            .is_some_and(|r| r.is_empty() || r.starts_with('-'))
    })
}

/// What to do after a look.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Next {
    /// Go on with this height.
    Continue,
    /// This height is right.
    Accept,
    /// Try this height.
    Try(f64),
}

/// The decision after a look: `before` is the p95 of the look before on the
/// same mesh, `done` says that no further look is possible.
fn decide(l: &Look, before: Option<f64>, target: f64, done: bool) -> Next {
    let ratio = l.p95 / target;
    let better = Next::Try(l.first_height / ratio);
    if !(0.5..=2.0).contains(&ratio) {
        return better;
    }
    let settled = done || before.is_some_and(|b| (l.p95 / b - 1.0).abs() < SETTLED);
    if !settled {
        Next::Continue
    } else if (ratio - 1.0).abs() <= BAND {
        Next::Accept
    } else {
        better
    }
}

/// The case of a trial: the height `h`, `n` iterations in all, no fields.
fn trial(case: &FlowCase, h: f64, n: usize, restart: Option<PathBuf>) -> FlowCase {
    let mut c = case.clone();
    if let Some(l) = c.immersed.layers.as_mut() {
        l.first_height = Some(h);
        l.y_plus = None;
    }
    c.solver.max_iterations = n.min(case.solver.max_iterations);
    c.verification.levels.truncate(1);
    c.verification.require_convergence = Some(false);
    // (no fields; the monitors and what they read stay, so that their
    // tables go on in the run)
    let o = &mut c.output;
    o.vtkhdf = false;
    o.wall_csv = false;
    o.lines.clear();
    o.derived.clear();
    o.fields_every = 0;
    o.fields_at.clear();
    o.fields_interval = None;
    o.fields_times.clear();
    c.run.restart = restart;
    c.run.restart_final = true;
    c.run.restart_every = 0;
    c.run.restart_at.clear();
    c.run.reread_every = 0;
    c
}

/// No log on the console: that of a trial is in its folder.
fn silent(_: &str) {}

/// Finds the first height of `case`, which has `y_plus`.
/// (Not generic over the log: `run_steered` is, and calls this function,
/// which calls it again. One copy of the solver for the trials, not one per
/// log.)
pub(crate) fn search(
    case: &FlowCase,
    name: &str,
    out: &Path,
    steer: &Steer,
    line: &mut dyn FnMut(&str),
) -> Result<End> {
    let mut note = |msg: &str| line(&crate::console::tagged("note", msg));
    let Some(target) = wanted(case) else {
        anyhow::bail!("[immersed.layers] y_plus is not given");
    };
    let bs = crate::immersed::bodies_of(case)?;
    let names: Vec<String> = bs.iter().map(|b| wall_of(case, &b.name)).collect();
    let (base, _, _) = foehncraft_mesh::case::build_mesh(&case.mesh)?;
    let (lo, hi) = base.bounding_box();
    drop(base);
    let g = guess(case, target, &bs, lo, hi);
    note(&if g.speed > 0.0 {
        format!(
            "first layer height for y⁺ ≤ {target} on 95 % of the wall: flat plate at Re_L = {:.3e} \
             (U = {:.4} m/s, L = {:.4} m) gives {:.3e} m",
            g.reynolds, g.speed, g.length, g.height
        )
    } else {
        format!(
            "first layer height for y⁺ ≤ {target} on 95 % of the wall: the case gives no speed as \
             a number, start with {:.3e} m (a thousandth of the body)",
            g.height
        )
    });
    let dir = out.join("first_height");
    std::fs::create_dir_all(&dir)?;
    let restarts = crate::restart::AVAILABLE;
    let mut s = Search {
        y_plus: target,
        guess: g,
        looks: Vec::new(),
        first_height: g.height,
    };
    'heights: for attempt in 1..=TRIES {
        let h = s.first_height;
        let mut before = None;
        // without restart files every look starts from the beginning: one
        // long look
        let looks = if restarts { LOOKS } else { 1 };
        for k in 1..=looks {
            let n = if restarts { k * CHUNK } else { LOOKS * CHUNK };
            let file = (k > 1).then(|| dir.join("restart.h5"));
            let c = trial(case, h, n, file);
            let rep = crate::case::run_steered(
                &c,
                name,
                &dir,
                &mut steer.trial(&dir),
                silent as fn(&str),
            )
            .with_context(|| {
                format!(
                    "the search of the first layer height ([immersed.layers] y_plus = \
                             {target}) failed with {h:.3e} m; its log is {}; give `first_height`",
                    dir.join("flow.log").display()
                )
            })?;
            if rep.stopped {
                return Ok(End::Stopped(Box::new(rep)));
            }
            let converged = rep.solves.last().is_some_and(|s| s.converged);
            let Some(l) = look(&c, &rep, h, &names) else {
                return Err(bad(format!(
                    "[immersed.layers] y_plus = {target}: no wall with layers has a y⁺ after {n} \
                     iterations; give `first_height`"
                )));
            };
            let done = converged || k == looks || c.solver.max_iterations < n;
            let next = decide(&l, before, target, done);
            note(&format!(
                "first layer height {h:.3e} m, {} iterations: y⁺ mean {:.3}, 95 % below {:.3}, \
                 max {:.3}{}",
                l.iterations,
                l.mean,
                l.p95,
                l.max,
                match next {
                    Next::Continue => "",
                    Next::Accept => "; accepted",
                    Next::Try(_) if attempt == TRIES => "; corrected a last time",
                    Next::Try(_) => "; corrected",
                }
            ));
            before = Some(l.p95);
            s.looks.push(l);
            match next {
                Next::Continue => {}
                Next::Accept => {
                    let file = dir.join("restart.h5");
                    // a sweep starts every level afresh, a schedule at its
                    // first entry
                    let go_on = restarts
                        && file.exists()
                        && case.verification.levels.len() <= 1
                        && case.schedule.is_empty();
                    return Ok(End::Found(s, go_on.then_some(file)));
                }
                Next::Try(h) => {
                    s.first_height = h;
                    continue 'heights;
                }
            }
        }
    }
    Ok(End::Found(s, None))
}

/// The tables of the last trial become those of the run that continues it.
pub(crate) fn keep_tables(out: &Path) -> Result<()> {
    for e in std::fs::read_dir(out.join("first_height"))? {
        let p = e?.path();
        if let (Some("csv"), Some(n)) = (p.extension().and_then(|x| x.to_str()), p.file_name()) {
            std::fs::copy(&p, out.join(n))?;
        }
    }
    Ok(())
}

impl Search {
    /// The line of the log and the notes of the case.
    pub fn line(&self) -> String {
        format!(
            "immersed.layers.first_height = {:.4e} m, found for y_plus = {} in {} looks at the \
             wall (first guess {:.3e} m)",
            self.first_height,
            self.y_plus,
            self.looks.len(),
            self.guess.height
        )
    }

    /// The finding when the finished run missed the y⁺ asked for (IMM209).
    pub fn finding(&self, case: &FlowCase, rep: &FlowReport) -> Option<Diagnostic> {
        let names: Vec<String> = case.immersed.body.iter().map(|b| b.name.clone()).collect();
        let l = look(case, rep, self.first_height, &names)?;
        let ratio = l.p95 / self.y_plus;
        if (1.0 / 1.4..=1.4).contains(&ratio) {
            return None;
        }
        Some(
            Diagnostic::new(
                diag::IMM_LAYERS_QUALITY,
                format!(
                    "boundary-fitted layers: 95 % of the wall lies below y⁺ {:.3} at the end of \
                     the run, and {} was asked for: the wall shear changed after the first \
                     iterations; run again with [immersed.layers] first_height = {:.3e} in place \
                     of y_plus",
                    l.p95,
                    self.y_plus,
                    self.first_height / ratio
                ),
            )
            .key("immersed.layers.y_plus"),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(h: f64, p95: f64) -> Look {
        Look {
            first_height: h,
            iterations: 100,
            mean: 0.5 * p95,
            p95,
            max: 2.0 * p95,
        }
    }

    /// The guess is the flat-plate formula: for the plate of the turbulence
    /// models (U = 1 m/s, L = 2 m, ν = 2e-7 m²/s) c_f = 0.00260.
    #[test]
    fn guess_is_the_flat_plate() {
        let g = flat_plate(1.0, 1.0, 2.0, 2e-7);
        assert!((g.reynolds - 1e7).abs() < 1.0);
        let cf = 0.026 / 10f64.powi(7).powf(1.0 / 7.0);
        assert!((cf - 0.0026).abs() < 1e-12);
        let u_tau = (0.5 * cf).sqrt();
        assert!((0.5 * g.height * u_tau / 2e-7 - 1.0).abs() < 1e-12);
        // no speed: a thousandth of the body
        assert_eq!(flat_plate(1.0, 0.0, 2.0, 2e-7).height, 2e-3);
    }

    /// Far off: corrected at once. Near: judged when y⁺ stands still.
    #[test]
    fn decisions() {
        assert_eq!(decide(&at(1.0, 4.0), None, 1.0, false), Next::Try(0.25));
        assert_eq!(decide(&at(1.0, 0.25), None, 1.0, false), Next::Try(4.0));
        assert_eq!(decide(&at(1.0, 1.1), None, 1.0, false), Next::Continue);
        assert_eq!(decide(&at(1.0, 1.1), Some(1.4), 1.0, false), Next::Continue);
        assert_eq!(decide(&at(1.0, 1.1), Some(1.12), 1.0, false), Next::Accept);
        assert_eq!(decide(&at(1.0, 1.1), None, 1.0, true), Next::Accept);
        assert_eq!(
            decide(&at(1.0, 1.6), Some(1.6), 1.0, false),
            Next::Try(1.0 / 1.6)
        );
    }

    /// 95 % of the area, not of the faces.
    #[test]
    fn area_quantiles() {
        use crate::turbulence::area_quantile;
        let v = || vec![(3.0, 1.0), (1.0, 90.0), (2.0, 5.0), (4.0, 4.0)];
        assert_eq!(area_quantile(v(), 0.95), 2.0);
        assert_eq!(area_quantile(v(), 0.96), 3.0);
        assert_eq!(area_quantile(v(), 0.5), 1.0);
        assert_eq!(area_quantile(v(), 1.0), 4.0);
        assert!(area_quantile(Vec::new(), 0.95).is_nan());
    }

    #[test]
    fn walls_of_a_body() {
        let b = ["wing".to_string()];
        assert!(is_of("wing", &b) && is_of("wing-flap", &b));
        assert!(!is_of("wings", &b) && !is_of("ymin", &b));
    }

    /// A body kept as a solid region has the interface as its wall.
    #[test]
    fn wall_of_a_solid_body() {
        let dir = Path::new("../../examples/cases/flow");
        let text = std::fs::read_to_string(dir.join("immersed_layered_cylinder_cht.toml")).unwrap();
        let case = FlowCase::from_toml(&text, dir).unwrap();
        assert_eq!(wall_of(&case, "core"), "interface-core");
        assert_eq!(wall_of(&case, "wing"), "wing");
    }
}
