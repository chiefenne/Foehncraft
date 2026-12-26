//! The engine frame (engine stage EN3, L55): the crank angle as the time
//! axis of a run on a motion bundle.
//!
//! - **Run control in degrees.** `[engine] cycles` or `end_angle` give the
//!   end of the run, `step_angle` the time step, `fields_angle_interval` and
//!   `fields_angles` the field files. [`resolve`] turns them into the keys
//!   of `[time]` and `[output]` when the case is read, so the solver knows
//!   one way to say each of them; a case that gives both ways with different
//!   values is refused (ENG001).
//! - **Crank angle in the outputs.** Every table of a transient run whose
//!   rows start with `step,time` gets the column `crank_angle` after the
//!   time ([`Axis`]), and the field files the attribute `crank_angle`.
//! - **The cylinder.** With `[engine.cylinder]` the run writes `engine.csv`
//!   ([`Cylinder`]): volume, pressure, mass, temperature, kinetic energy,
//!   and swirl and tumble of the gas in the cylinder. `engine.report`
//!   ([`crate::engine_report`]) turns it into the numbers of a cycle.
//!
//! **Which cells are the cylinder.** While the valves of a region of the
//! bundle (`region`, by default `cylinder`) are closed, the cylinder is that
//! connected region of the mesh, exactly. While a valve is open the cylinder
//! and the port are one connected mesh; then the cylinder is the cells whose
//! centre lies beyond the head plane (through `origin`, normal to `axis`)
//! and, with `bore`, within half the bore of the axis. The cells are chosen
//! once per epoch mesh on its nodes at rest, so the set does not change
//! while the mesh moves, and a run that continues from a restart file has
//! the same set.
//!
//! **Swirl and tumble ratio.** The angular velocity of the solid body that
//! has the angular momentum of the gas, over that of the crank
//! (Heywood 1988, section 8.3): about the direction e through the point c,
//!
//! ```text
//! L_e = Σ m e·((x − c) × u),   I_e = Σ m |(x − c) − ((x − c)·e) e|²,
//! ratio = L_e / (I_e ω_crank),  ω_crank = 2π speed/60
//! ```
//!
//! with the sums over the cells of the cylinder. Swirl is about the cylinder
//! axis. Tumble is about `tumble_axis` through the centre of mass of the
//! gas, where the mean velocity of the gas (which the piston drives) does
//! not count; cross tumble is about the direction normal to both. The sign
//! is that of the right-hand rule about the axis given.

use crate::bundle::Bundle;
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::motion::EngineSection;
use crate::simplec::Solution;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::geometry::{cross, dot, norm, sub};
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;

/// The cycle of a four-stroke engine (degrees), the default of `[engine]
/// cycle`.
pub const FOUR_STROKE: f64 = 720.0;

/// Field files `[engine]` may ask for at most.
const MAX_FIELD_FILES: usize = 100_000;

/// `[engine.cylinder]`: which gas is in the cylinder, and the axes of swirl
/// and tumble (engine stage EN3). With it a run writes `engine.csv`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CylinderSection {
    /// A point on the cylinder axis in the head plane (m). While a valve is
    /// open, the cells on the piston side of this plane are the cylinder.
    pub origin: [f64; 3],
    /// The direction of the cylinder axis from the head to the piston (any
    /// length); swirl is positive by the right-hand rule about it.
    pub axis: [f64; 3],
    /// The bore (m): with it, cells further than half the bore from the axis
    /// do not count while a valve is open.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bore: Option<f64>,
    /// The axis of tumble (any length; its part along `axis` is taken off).
    /// Default: the coordinate direction most nearly normal to `axis`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tumble_axis: Option<[f64; 3]>,
    /// The region of the motion bundle that is the cylinder while its
    /// valves are closed (default `cylinder`, when the bundle has it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub region: Option<String>,
}

fn unit(v: [f64; 3]) -> Option<[f64; 3]> {
    let l = norm(v);
    (l.is_finite() && l > 0.0).then(|| v.map(|x| x / l))
}

/// `v` without its part along the unit vector `a`, as a unit vector.
fn across(v: [f64; 3], a: [f64; 3]) -> Option<[f64; 3]> {
    let v = unit(v)?;
    let k = dot(v, a);
    let w = [v[0] - k * a[0], v[1] - k * a[1], v[2] - k * a[2]];
    if norm(w) < 1e-6 { None } else { unit(w) }
}

impl CylinderSection {
    /// The unit vectors of the cylinder axis, of tumble and of cross tumble
    /// (`None`: an axis without a direction, or a tumble axis along the
    /// cylinder axis).
    pub fn axes(&self) -> Option<[[f64; 3]; 3]> {
        let a = unit(self.axis)?;
        let t = match self.tumble_axis {
            Some(t) => across(t, a)?,
            None => {
                // (the last of equal ones: y for a cylinder along z)
                let k = (0..3).fold(0, |k, i| if a[i].abs() <= a[k].abs() { i } else { k });
                let mut e = [0.0; 3];
                e[k] = 1.0;
                across(e, a)?
            }
        };
        Some([a, t, cross(a, t)])
    }
}

fn config(msg: String, key: &str) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::ENGINE_CONFIG, msg).key(key))
}

/// Which of the keys that `[engine]` can stand for the case file gives
/// itself.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Given {
    time_step: bool,
    end_time: bool,
}

impl Given {
    pub(crate) fn of(v: &toml::Table) -> Self {
        let has = |k: &str| {
            v.get("time")
                .and_then(toml::Value::as_table)
                .is_some_and(|t| t.contains_key(k))
        };
        Self {
            time_step: has("time_step"),
            end_time: has("end_time"),
        }
    }
}

fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
}

/// Turns the keys of `[engine]` in degrees into the time step, the end time
/// and the times of the field files. Applying it twice changes nothing.
pub(crate) fn resolve(case: &mut FlowCase, given: Given) -> Result<()> {
    let Some(e) = case.engine.clone() else {
        return Ok(());
    };
    check_keys(&e)?;
    if !e.has_angles() {
        return Ok(());
    }
    let rate = e.rate();
    let t = case.time.get_or_insert_with(Default::default);
    if let Some(a) = e.step_angle {
        let dt = a / rate;
        if given.time_step && !same(t.time_step, dt) {
            return Err(config(
                format!(
                    "[engine] step_angle = {a} degrees is a time step of {dt:e} s at {} rev/min, \
                     [time] time_step says {:e} s: give one of the two",
                    e.speed, t.time_step
                ),
                "engine.step_angle",
            ));
        }
        t.time_step = dt;
    }
    let end = match (e.cycles, e.end_angle) {
        (Some(_), Some(_)) => {
            return Err(config(
                "[engine] cycles and end_angle both give the end of the run: give one of the two"
                    .into(),
                "engine.end_angle",
            ));
        }
        (Some(n), None) => Some(e.start_angle + n * e.cycle_length()),
        (None, a) => a,
    };
    if let Some(end) = end {
        let te = (end - e.start_angle) / rate;
        if given.end_time && !t.end_time.is_some_and(|x| same(x, te)) {
            return Err(config(
                format!(
                    "[engine] ends the run at {end} degrees, which is the time {te:e} s, and \
                     [time] end_time says {:e} s: give one of the two",
                    t.end_time.unwrap_or(0.0)
                ),
                "engine",
            ));
        }
        if te <= t.start_time {
            return Err(config(
                format!(
                    "[engine] ends the run at {end} degrees, the run starts at {}",
                    e.theta(t.start_time)
                ),
                "engine",
            ));
        }
        t.end_time = Some(te);
    }
    if e.fields_angle_interval.is_none() && e.fields_angles.is_empty() {
        return Ok(());
    }
    let (t0, dt) = (t.start_time, t.time_step);
    let Some(t1) = t.end_time.or(t.steps.map(|n| t0 + n as f64 * dt)) else {
        return Err(config(
            "[engine] fields_angle_interval and fields_angles need the end of the run: give \
             `cycles` or `end_angle`"
                .into(),
            "engine",
        ));
    };
    let mut angles = Vec::new();
    let (a0, a1) = (e.theta(t0), e.theta(t1));
    // the angles first + k·every in (a0, a1]
    let mut add = |first: f64, every: f64| -> Result<()> {
        let tol = 1e-9 * every;
        let k0 = ((a0 + tol - first) / every).floor() + 1.0;
        let k1 = ((a1 + tol - first) / every).floor();
        if k1 - k0 > MAX_FIELD_FILES as f64 {
            return Err(config(
                format!(
                    "[engine] asks for field files at {:.0} crank angles (at most \
                     {MAX_FIELD_FILES})",
                    k1 - k0 + 1.0
                ),
                "engine.fields_angle_interval",
            ));
        }
        let mut k = k0;
        while k <= k1 {
            angles.push(first + k * every);
            k += 1.0;
        }
        Ok(())
    };
    if let Some(i) = e.fields_angle_interval {
        add(0.0, i)?;
    }
    for &a in &e.fields_angles {
        add(a, e.cycle_length())?;
    }
    let times = &mut case.output.fields_times;
    times.extend(angles.iter().map(|a| (a - e.start_angle) / rate));
    times.sort_by(f64::total_cmp);
    times.dedup_by(|b, a| (*b - *a).abs() * rate < 1e-6);
    Ok(())
}

/// The ranges of the keys of `[engine]` in degrees and of
/// `[engine.cylinder]` (ENG001).
pub(crate) fn check_keys(e: &EngineSection) -> Result<()> {
    if e.has_angles() && !(e.speed.is_finite() && e.speed > 0.0 && e.start_angle.is_finite()) {
        return Err(config(
            format!(
                "[engine] speed = {} rev/min, start_angle = {} degrees: the speed must be a \
                 positive number and the angle a number",
                e.speed, e.start_angle
            ),
            "engine",
        ));
    }
    for (key, v) in [
        ("cycle", e.cycle),
        ("cycles", e.cycles),
        ("step_angle", e.step_angle),
        ("fields_angle_interval", e.fields_angle_interval),
        ("cylinder.bore", e.cylinder.as_ref().and_then(|c| c.bore)),
    ] {
        if let Some(v) = v
            && !(v.is_finite() && v > 0.0)
        {
            return Err(config(
                format!("[engine] {key} = {v}: a positive number"),
                &format!("engine.{key}"),
            ));
        }
    }
    if (e.fields_angles.iter())
        .chain(&e.end_angle)
        .any(|a| !a.is_finite())
    {
        return Err(config(
            "[engine] end_angle and fields_angles are crank angles in degrees".into(),
            "engine",
        ));
    }
    if let Some(c) = &e.cylinder
        && (c.axes().is_none() || c.origin.iter().any(|x| !x.is_finite()))
    {
        return Err(config(
            "[engine.cylinder]: `origin` is a point, `axis` a direction from the head to the \
             piston and `tumble_axis` a direction that is not along it"
                .into(),
            "engine.cylinder",
        ));
    }
    Ok(())
}

/// The keys of `[engine]` that speak of the bundle: the cycle that `cycles`
/// and `fields_angles` count with, and the region of the cylinder (ENG001).
pub(crate) fn check_bundle(e: &EngineSection, bundle: &Bundle) -> Result<()> {
    let counts = e.cycle.is_some() || e.cycles.is_some() || !e.fields_angles.is_empty();
    if counts && !same(e.cycle_length(), bundle.period()) {
        return Err(config(
            format!(
                "[engine] counts cycles of {} degrees, the motion bundle has a cycle of {}: set \
                 `cycle = {}`",
                e.cycle_length(),
                bundle.period(),
                bundle.period()
            ),
            "engine.cycle",
        ));
    }
    if let Some(r) = e.cylinder.as_ref().and_then(|c| c.region.as_ref())
        && !bundle.index.regions.iter().any(|x| x.name == *r)
    {
        let names: Vec<&str> = (bundle.index.regions.iter())
            .map(|x| x.name.as_str())
            .collect();
        return Err(config(
            format!(
                "[engine.cylinder] region = \"{r}\": the motion bundle has {}",
                if names.is_empty() {
                    "no regions (no valve of it closes)".into()
                } else {
                    format!("the regions {}", names.join(", "))
                }
            ),
            "engine.cylinder.region",
        ));
    }
    Ok(())
}

/// The crank angle of the rows of a table.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Axis {
    start: f64,
    rate: f64,
}

impl Axis {
    /// The axis of `case` (`None` without `[engine]`).
    pub fn of(case: &FlowCase) -> Option<Self> {
        case.engine.as_ref().map(|e| Self {
            start: e.start_angle,
            rate: e.rate(),
        })
    }

    /// The crank angle at the time `t` (degrees), to 10⁻⁹ degrees.
    pub fn angle(&self, t: f64) -> f64 {
        ((self.start + self.rate * t) * 1e9).round() / 1e9
    }

    /// The header with the column `crank_angle` after the time (`None`: the
    /// table does not start with `step,time`).
    pub(crate) fn header(header: &str) -> Option<String> {
        let rest = header.strip_prefix("step,time")?;
        (rest.is_empty() || rest.starts_with(',')).then(|| format!("step,time,crank_angle{rest}"))
    }

    /// The comment lines with the description of the column after that of
    /// the time.
    pub(crate) fn preamble(text: &str) -> String {
        let mut out = String::with_capacity(text.len() + 96);
        let mut done = false;
        for l in text.lines() {
            out.push_str(l);
            out.push('\n');
            if !done
                && let Some(r) = l
                    .strip_prefix("# time ")
                    .or_else(|| l.strip_prefix("# time="))
                && let Some(i) = r.find('=')
            {
                let width = 5 + i;
                let _ = writeln!(
                    out,
                    "# {:<width$}= {{ unit = \"deg\", label = \"Crank angle\", group = \"time\" }}",
                    "crank_angle "
                );
                done = true;
            }
        }
        out
    }

    /// A row with the angle of its time as the third value.
    pub(crate) fn row(&self, r: &str) -> String {
        let mut it = r.splitn(3, ',');
        let (Some(n), Some(t)) = (it.next(), it.next()) else {
            return r.into();
        };
        let a = t.parse::<f64>().map_or(f64::NAN, |t| self.angle(t));
        match it.next() {
            Some(rest) => format!("{n},{t},{a},{rest}"),
            None => format!("{n},{t},{a}"),
        }
    }
}

/// The columns of `engine.csv` before the crank angle is put in.
pub const HEADER: &str = "step,time,volume,pressure,mass,temperature,kinetic_energy,\
     turbulent_energy,swirl_ratio,tumble_ratio,cross_tumble_ratio,swirl_momentum,tumble_momentum,\
     cross_tumble_momentum,swirl_inertia,tumble_inertia,cross_tumble_inertia,closed";

/// The gas in the cylinder at one time.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Sample {
    /// Volume (m³).
    pub volume: f64,
    /// Absolute pressure, mean over the volume (Pa).
    pub pressure: f64,
    /// Mass (kg).
    pub mass: f64,
    /// Temperature, mean over the mass (K; NaN without an energy equation).
    pub temperature: f64,
    /// Kinetic energy of the solved velocity (J).
    pub kinetic: f64,
    /// Kinetic energy of the turbulence model, Σ m k (J; 0 without one).
    pub turbulent: f64,
    /// Angular momentum about the axes of swirl, tumble and cross tumble
    /// (kg m²/s).
    pub momentum: [f64; 3],
    /// Moments of inertia about them (kg m²).
    pub inertia: [f64; 3],
}

/// The cylinder of a run on the mesh of one epoch.
pub struct Cylinder {
    cells: Vec<u32>,
    axes: [[f64; 3]; 3],
    origin: [f64; 3],
    engine: EngineSection,
    /// Length of the cycle (degrees), that of the bundle.
    cycle: f64,
    /// The cylinder is a region of its own, cut off by closed valves.
    pub closed: bool,
}

impl Cylinder {
    /// The cylinder of `case` on the epoch mesh `mesh` with the geometry
    /// `geo` at rest (`None` without `[engine.cylinder]`).
    pub fn new(
        case: &FlowCase,
        bundle: Option<&Bundle>,
        mesh: &Mesh,
        geo: &Geometry,
    ) -> Result<Option<Self>> {
        let Some(e) = &case.engine else {
            return Ok(None);
        };
        let Some(c) = &e.cylinder else {
            return Ok(None);
        };
        check_keys(e)?;
        let Some(axes) = c.axes() else {
            return Ok(None);
        };
        let name = c.region.as_deref().unwrap_or("cylinder");
        // the region of the bundle, when nothing else is in it
        let own = match bundle.filter(|b| !b.index.regions.is_empty()) {
            Some(b) => {
                let r = crate::seals::regions(Some(case), b, mesh)?;
                (r.named.iter())
                    .find(|(n, _)| n == name)
                    .map(|&(_, k)| k)
                    .filter(|k| r.named.iter().filter(|(_, i)| i == k).count() == 1)
                    .filter(|&k| !r.list[k].open)
                    .map(|k| (r.of_cell, k as u32))
            }
            None => None,
        };
        let closed = own.is_some();
        let cells: Vec<u32> = match own {
            Some((of_cell, k)) => (0..mesh.n_cells as u32)
                .filter(|&i| of_cell[i as usize] == k)
                .collect(),
            None => (0..mesh.n_cells as u32)
                .filter(|&i| {
                    let r = sub(geo.cell_centroid[i as usize], c.origin);
                    let h = dot(r, axes[0]);
                    let q = [
                        r[0] - h * axes[0][0],
                        r[1] - h * axes[0][1],
                        r[2] - h * axes[0][2],
                    ];
                    h > 0.0 && c.bore.is_none_or(|b| norm(q) <= 0.5 * b)
                })
                .collect(),
        };
        if cells.is_empty() {
            return Err(config(
                "[engine.cylinder]: no cell lies beyond the head plane (through `origin`, on the \
                 side `axis` points to) and within the bore"
                    .into(),
                "engine.cylinder",
            ));
        }
        // a mesh whose every boundary is a wall is closed without a seal
        let closed = closed
            || (cells.len() == mesh.n_cells
                && !(mesh.boundaries.iter())
                    .filter_map(|b| case.boundary.get(&b.name))
                    .any(crate::bc::BoundaryCondition::is_open));
        Ok(Some(Self {
            cells,
            axes,
            origin: c.origin,
            engine: e.clone(),
            cycle: bundle.map_or_else(|| e.cycle_length(), Bundle::period),
            closed,
        }))
    }

    /// Number of cells.
    pub fn n_cells(&self) -> usize {
        self.cells.len()
    }

    /// The sums over the cylinder; `base` is the thermodynamic pressure of a
    /// cell, to which the pressure of the state is added. In the low-Mach
    /// form (`low_mach`) the pressure of a closed cylinder is that of `base`
    /// alone: the level of the pressure of the state means nothing there.
    pub fn sample(
        &self,
        sol: &Solution,
        geo: &Geometry,
        base: &dyn Fn(usize) -> f64,
        low_mach: bool,
    ) -> Sample {
        let part = if low_mach && self.closed { 0.0 } else { 1.0 };
        let sum = |f: &dyn Fn(usize) -> f64| -> f64 {
            self.cells.iter().map(|&c| f(c as usize)).exact_sum()
        };
        let m = |c: usize| sol.phys.rho_at(c) * geo.cell_volume[c];
        let volume = sum(&|c| geo.cell_volume[c]);
        let mass = sum(&m);
        let mean = |f: &dyn Fn(usize) -> f64| sum(&|c| m(c) * f(c)) / mass;
        let x = |c: usize| geo.cell_centroid[c];
        let centre = [0, 1, 2].map(|k| mean(&|c| x(c)[k]));
        let temperature = (sol.scalars.iter())
            .find(|s| s.name == "temperature")
            .map_or(f64::NAN, |s| mean(&|c| s.phi[c]));
        let mut out = Sample {
            volume,
            pressure: sum(&|c| geo.cell_volume[c] * (base(c) + part * sol.p[c])) / volume,
            mass,
            temperature,
            kinetic: sum(&|c| {
                let u = sol.u.get(c);
                0.5 * m(c) * dot(u, u)
            }),
            turbulent: match &sol.state.turbulence {
                Some(t) => sum(&|c| m(c) * t.k[c]),
                None => 0.0,
            },
            ..Default::default()
        };
        for (i, &e) in self.axes.iter().enumerate() {
            let about = if i == 0 { self.origin } else { centre };
            out.momentum[i] = sum(&|c| m(c) * dot(e, cross(sub(x(c), about), sol.u.get(c))));
            out.inertia[i] = sum(&|c| {
                let r = sub(x(c), about);
                let h = dot(r, e);
                m(c) * (dot(r, r) - h * h)
            });
        }
        out
    }

    /// The comment lines of `engine.csv` of the case `name`: with the speed
    /// and the cycle, so that the table can be read without the case.
    pub fn preamble(&self, name: &str) -> String {
        let num = crate::csvhead::toml_float;
        crate::csvhead::Header::new("engine", name, HEADER)
            .solve(crate::csvhead::Solve::Transient)
            .value("engine_speed", num(self.engine.speed))
            .value("start_angle", num(self.engine.start_angle))
            .value("cycle_angle", num(self.cycle))
            .block()
    }

    /// The row of `engine.csv` of step `n` at the time `t`, without the
    /// crank angle.
    pub fn row(&self, n: usize, t: f64, s: &Sample) -> String {
        let mut r = format!(
            "{n},{t:e},{:e},{:e},{:e},{:e},{:e},{:e}",
            s.volume, s.pressure, s.mass, s.temperature, s.kinetic, s.turbulent
        );
        let omega = self.engine.speed * std::f64::consts::PI / 30.0;
        for (l, i) in s.momentum.iter().zip(&s.inertia) {
            let _ = write!(r, ",{:e}", l / (i * omega));
        }
        for v in s.momentum.iter().chain(&s.inertia) {
            let _ = write!(r, ",{v:e}");
        }
        let _ = write!(r, ",{}", u8::from(self.closed));
        r
    }
}
