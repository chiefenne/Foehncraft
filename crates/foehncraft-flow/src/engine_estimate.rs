//! `engine.estimate` (engine stage EN3): what a run on a motion bundle
//! costs, over all its epoch meshes, and whether the low-Mach form can
//! carry the flow through its valves.
//!
//! - **Cost.** The run goes through the epochs of the bundle; each has its
//!   own number of cells, so steps, memory and time are summed per epoch
//!   (`foehn flow --check` knows the mesh of the start angle only).
//! - **Flow through the valves.** The piston sweeps V̇ = Σ A_b |ds_b/dt|; the
//!   gas goes through the curtain between valve and seat. The seal of the
//!   bundle is that curtain at the lift at which the valve closes, so its
//!   area at the lift s is A_seal s/s_closed (a straight curtain, normal to
//!   the seat line). The mean speed of an incompressible flow is
//!   w = V̇/Σ A, the Mach number w/a with a of the gas at the temperature of
//!   the case. A steady flow through a gap cannot pass Mach 1, and the
//!   density of a low-Mach flow does not follow the pressure drop: above 0.3
//!   the estimate warns (ENG002), at 1 it refuses.

use crate::bundle::Bundle;
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic, Severity};
use anyhow::Result;
use foehncraft_mesh::geometry::{dot, norm};
use foehncraft_mesh::{Geometry, Mesh};
use serde::Serialize;

/// The Mach number in the curtain above which the estimate warns.
pub const MACH_WARN: f64 = 0.3;

/// The cost on the mesh of one epoch.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct EpochCost {
    /// Number of the epoch.
    pub epoch: usize,
    /// The range of the crank angle in the cycle that it serves (degrees).
    pub from: f64,
    /// See `from`.
    pub to: f64,
    /// Cells of its mesh.
    pub cells: usize,
    /// Time steps of the run on it.
    pub steps: usize,
    /// Host memory of a run on it (bytes).
    pub host_memory: f64,
}

/// The flow through the valves in the quasi-steady picture of the module.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ValveFlow {
    /// The speed of sound the Mach number is made with (m/s).
    pub speed_of_sound: f64,
    /// The largest mean Mach number in the curtain.
    pub peak_mach: f64,
    /// Its crank angle in the cycle (degrees).
    pub peak_angle: f64,
    /// The mean speed there (m/s).
    pub peak_speed: f64,
    /// The ranges of the crank angle with a Mach number above
    /// [`MACH_WARN`].
    pub above: Vec<[f64; 2]>,
}

/// The estimate of an engine run.
#[derive(Debug, Clone, Serialize)]
pub struct EngineEstimate {
    /// Crank angles at the start and the end of the run (degrees).
    pub from: f64,
    /// See `from`.
    pub to: f64,
    /// Length of the cycle (degrees).
    pub cycle_angle: f64,
    /// Cycles of the run.
    pub cycles: f64,
    /// The time step in degrees of crank angle (the first, with an adaptive
    /// step).
    pub step_angle: f64,
    /// Time steps of the run.
    pub steps: usize,
    /// The step is adaptive: the numbers of steps are guesses.
    pub steps_approximate: bool,
    /// Events the run passes.
    pub events: usize,
    /// The epochs of the bundle.
    pub epochs: Vec<EpochCost>,
    /// The largest host memory (bytes).
    pub host_memory: f64,
    /// Bytes of the files of the bundle.
    pub bundle_bytes: u64,
    /// Wall time of the run (s), when this hardware has a measured speed.
    pub wall_time: Option<f64>,
    /// Wall time of one cycle (s).
    pub wall_time_per_cycle: Option<f64>,
    /// Where the wall time comes from, or why there is none.
    pub wall_time_basis: String,
    /// The flow through the valves (`None`: no valve of the bundle closes,
    /// or the fluid is no ideal gas).
    pub valve_flow: Option<ValveFlow>,
    /// ENG002, when the low-Mach form does not fit.
    pub diagnostics: Vec<Diagnostic>,
}

impl EngineEstimate {
    /// No diagnostic is an error.
    pub fn passed(&self) -> bool {
        self.diagnostics
            .iter()
            .all(|d| d.severity != Severity::Error)
    }

    /// The estimate in lines for people.
    pub fn lines(&self) -> Vec<String> {
        let mut v = vec![format!(
            "crank angle {} to {} degrees: {:.4} cycles of {} degrees, {}{} steps of {:.4} \
             degrees, {} events",
            self.from,
            self.to,
            self.cycles,
            self.cycle_angle,
            if self.steps_approximate { "about " } else { "" },
            self.steps,
            self.step_angle,
            self.events
        )];
        for e in &self.epochs {
            v.push(format!(
                "epoch {}: {} to {} degrees, {} cells, {} steps, {:.0} MB",
                e.epoch,
                e.from,
                e.to,
                e.cells,
                e.steps,
                1e-6 * e.host_memory
            ));
        }
        v.push(match (self.wall_time, self.wall_time_per_cycle) {
            (Some(t), Some(c)) => format!(
                "wall time about {t:.0} s, {c:.0} s per cycle ({})",
                self.wall_time_basis
            ),
            _ => format!("wall time not known: {}", self.wall_time_basis),
        });
        if let Some(f) = &self.valve_flow {
            v.push(format!(
                "flow through the valves: at most {:.1} m/s, Mach {:.3}, at {} degrees",
                f.peak_speed, f.peak_mach, f.peak_angle
            ));
        }
        v.extend((self.diagnostics.iter()).map(|d| format!("{}: {}", d.code, d.message)));
        v
    }
}

/// Area of the patches `names` of `mesh` and its projection on `axis`.
fn areas(mesh: &Mesh, geo: &Geometry, names: &[String], axis: [f64; 3]) -> (f64, f64) {
    let (mut a, mut p) = (0.0, 0.0);
    for b in mesh.boundaries.iter().filter(|b| names.contains(&b.name)) {
        for f in b.range() {
            a += norm(geo.face_area[f]);
            p += dot(geo.face_area[f], axis);
        }
    }
    (a, p.abs())
}

/// The speed of sound of the fluid of `case` at its temperature (`None`: no
/// ideal gas).
fn speed_of_sound(case: &FlowCase) -> Result<Option<f64>> {
    if !crate::density::wanted(case) {
        return Ok(None);
    }
    let cond = case.fluid.conditions();
    let (curve, _) = crate::density::fluid_curve(case)?;
    let Some(pmr) = curve.ideal_gas() else {
        return Ok(None);
    };
    let r = cond.pressure / pmr;
    let cp = crate::energy::fluid(case, &case.env()?)?
        .cp
        .at(cond.temperature);
    let gamma = cp / (cp - r);
    Ok((gamma.is_finite() && gamma > 1.0).then(|| (gamma * r * cond.temperature).sqrt()))
}

/// The flow through the valves over the angles `from` to `to`, at every
/// degree.
fn valve_flow(
    bundle: &Bundle,
    meshes: &[(Mesh, Geometry)],
    rate: f64,
    sound: f64,
    (from, to): (f64, f64),
) -> Option<ValveFlow> {
    let ix = &bundle.index;
    let closes = |name: &str| ix.seals.iter().any(|s| s.body.as_deref() == Some(name));
    // the areas of the bodies that sweep the volume
    let swept: Vec<f64> = (ix.bodies.iter())
        .map(|b| {
            if closes(&b.name) {
                0.0
            } else {
                areas(&meshes[0].0, &meshes[0].1, &b.patches, b.axis).1
            }
        })
        .collect();
    // per seal: its body, the area per lift, the law's value when closed
    let mut seals = Vec::new();
    for s in &ix.seals {
        let b = (ix.bodies.iter()).position(|b| s.body.as_deref() == Some(b.name.as_str()))?;
        let e = (ix.epochs.iter()).find(|e| e.closed_seals.contains(&s.name))?;
        let lift = bundle.lift(b, e.rest);
        let one = s.patches.first()?.clone();
        let (mesh, geo) = meshes.get(e.index)?;
        let a = areas(mesh, geo, &[one], [0.0; 3]).0;
        if lift <= 0.0 || a <= 0.0 {
            return None;
        }
        seals.push((s.name.clone(), b, a / lift));
    }
    if seals.is_empty() {
        return None;
    }
    let mut out = ValveFlow {
        speed_of_sound: sound,
        peak_mach: 0.0,
        peak_angle: bundle.in_cycle(from),
        peak_speed: 0.0,
        above: Vec::new(),
    };
    let n = (to - from).min(bundle.period()).ceil().max(1.0) as usize;
    for i in 0..=n {
        let theta = bundle.in_cycle((from + i as f64).min(to));
        let e = &ix.epochs[bundle.epoch_at(theta)];
        let curtain: f64 = (seals.iter())
            .filter(|(name, ..)| !e.closed_seals.contains(name))
            .map(|&(_, b, w)| w * bundle.lift(b, theta))
            .sum();
        let volume: f64 = (bundle.velocities(theta, rate).iter())
            .zip(&swept)
            .zip(&ix.bodies)
            .map(|((v, a), b)| a * dot(*v, b.axis))
            .sum();
        if curtain <= 0.0 {
            continue;
        }
        let w = volume.abs() / curtain;
        let ma = w / sound;
        if ma > out.peak_mach {
            (out.peak_mach, out.peak_angle, out.peak_speed) = (ma, theta, w);
        }
        if ma > MACH_WARN {
            match out.above.last_mut() {
                Some(r) if (theta - r[1]).abs() < 1.5 => r[1] = theta,
                _ => out.above.push([theta, theta]),
            }
        }
    }
    Some(out)
}

/// The estimate of `case`; `dir` is the folder of an earlier run, whose
/// measured speed the wall time is taken from.
pub fn estimate(
    case: &FlowCase,
    dir: &std::path::Path,
    build: &crate::engine::BuildInfo,
) -> Result<EngineEstimate> {
    let Some(start) = crate::motion::bundle_start(case, true)? else {
        return Err(diag::err(
            Diagnostic::new(
                diag::ENGINE_CONFIG,
                "engine.estimate needs a case with a motion bundle ([mesh_motion] bundle)",
            )
            .key("mesh_motion.bundle"),
        ));
    };
    let b = &start.bundle;
    let (Some(engine), Some(time)) = (&case.engine, case.time) else {
        return Err(diag::err(Diagnostic::new(
            diag::ENGINE_CONFIG,
            "engine.estimate needs the tables [engine] and [time]",
        )));
    };
    let base = crate::engine::estimate(case, dir, build)?;
    let mut meshes = Vec::with_capacity(b.index.epochs.len());
    for k in 0..b.index.epochs.len() {
        let m = b.read_epoch(k)?.mesh;
        let g = Geometry::compute(&m);
        meshes.push((m, g));
    }
    let steps = base.steps.first().copied().unwrap_or(0);
    let step_angle = time.time_step * engine.rate();
    let from = engine.theta(time.start_time);
    let to = (time.end_time.map(|t| engine.theta(t)))
        .unwrap_or(f64::INFINITY)
        .min(from + steps as f64 * step_angle)
        .max(from);
    // the epochs that the run goes through, one after the other
    let mut count = vec![0usize; meshes.len()];
    let mut events = 0;
    let mut a = from;
    let tol = 1e-9 * b.period();
    while a < to - tol && events <= steps + 1 {
        let k = b.epoch_at(a + tol);
        let room = if b.index.epochs.len() == 1 {
            to - a
        } else {
            b.index.epochs[k].end - b.in_cycle(a + tol) + tol
        };
        let part = room.min(to - a);
        count[k] += (part / step_angle - 1e-9).ceil().max(1.0) as usize;
        a += part;
        events += usize::from(a < to - tol);
    }
    let epochs: Vec<EpochCost> = (b.index.epochs.iter().zip(&meshes).zip(&count))
        .map(|((e, (m, _)), &n)| EpochCost {
            epoch: e.index,
            from: e.start,
            to: e.end,
            cells: m.n_cells,
            steps: n,
            host_memory: crate::engine::host_memory(m),
        })
        .collect();
    let total: usize = count.iter().sum();
    let work: f64 = epochs.iter().map(|e| e.cells as f64 * e.steps as f64).sum();
    let base_work = base.cells as f64 * steps as f64;
    let wall_time = (base.wall_time)
        .filter(|_| base_work > 0.0)
        .map(|w| w / base_work * work);
    let cycles = (to - from) / b.period();
    let sound = speed_of_sound(case)?;
    let valve_flow = sound.and_then(|c| valve_flow(b, &meshes, engine.rate(), c, (from, to)));
    let mut diagnostics = Vec::new();
    let low_mach = !crate::compressible::wanted(case);
    if let Some(f) = valve_flow
        .as_ref()
        .filter(|f| low_mach && f.peak_mach > MACH_WARN)
    {
        let ranges: Vec<String> = (f.above.iter())
            .map(|r| format!("{:.0} to {:.0}", r[0], r[1]))
            .collect();
        let msg = format!(
            "the piston drives the gas through the open valves at up to {:.0} m/s (Mach {:.2} at \
             {:.0} degrees), above Mach {MACH_WARN} at {} degrees: the low-Mach form ([energy] \
             density = \"variable\") has no effect of that speed on the density and the \
             pressure{}. A lower [engine] speed or an earlier opening and a later closing lower \
             it",
            f.peak_speed,
            f.peak_mach,
            f.peak_angle,
            ranges.join(", "),
            if f.peak_mach >= 1.0 {
                ", and the real flow would choke"
            } else {
                ""
            }
        );
        let mut d = Diagnostic::new(diag::ENGINE_VALVE_FLOW, msg).key("engine.speed");
        if f.peak_mach >= 1.0 {
            d.severity = Severity::Error;
        }
        diagnostics.push(d);
    }
    let bundle_bytes = (b.index.files.iter())
        .filter_map(|f| std::fs::metadata(b.dir.join(&f.path)).ok())
        .map(|m| m.len())
        .sum();
    Ok(EngineEstimate {
        from,
        to,
        cycle_angle: b.period(),
        cycles,
        step_angle,
        steps: total,
        steps_approximate: time.adaptive,
        events,
        host_memory: epochs.iter().map(|e| e.host_memory).fold(0.0, f64::max),
        epochs,
        bundle_bytes,
        wall_time,
        wall_time_per_cycle: wall_time.filter(|_| cycles > 0.0).map(|w| w / cycles),
        wall_time_basis: base.wall_time_basis,
        valve_flow,
        diagnostics,
    })
}
