//! The run of the explicit path: the start state, the time loop, the
//! moving body and the files.

use super::flux::{Cons, FIRST, NV, Prim, Side, wall_pressure};
use super::gas::{Fractions, Gas, MAX_SPECIES};
use super::grid::{Face, Stencil};
use super::solver::{Outside, Reaction, Solver, Volumes};
use super::{BODY_STEPS, COURANT, restart};
use crate::bc::BoundaryCondition;
use crate::case::{BoundarySummary, FlowCase, FlowReport, Log, Solve};
use crate::chemistry::detonation::{self, Induction};
use crate::control::Control;
use crate::diag::{self, Diagnostic};
use crate::engine::Steer;
use crate::expr::{Vars, value};
use crate::motion::Deforming;
use anyhow::{Context, Result, ensure};
use foehncraft_mesh::locate::Locator;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_parallel::repro::par_exact_sum;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;
use std::time::Instant;

/// The totals of a run, for the ledger.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct Ledger {
    /// Mass at the start (kg).
    pub mass_start: f64,
    /// Total energy at the start, formation included (J).
    pub energy_start: f64,
    /// The mass that left through the open boundaries (kg).
    pub mass_out: f64,
    /// The energy that left through them (J).
    pub energy_out: f64,
    /// The work of the gas on moving walls (J).
    pub wall_work: f64,
    /// The hydrogen that burnt by the flame speed (kg).
    pub burnt_by_flame: f64,
    /// The hydrogen that burnt by self-ignition (kg).
    pub burnt_by_ignition: f64,
}

/// An event of the run: the time (s) and the place (m).
type Event = (f64, [f64; 3]);

/// What a restart file keeps beside the fields: the totals and the events
/// that a run names once.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
struct Account {
    ledger: Ledger,
    /// The highest pressure (Pa) with its time and place.
    peak: (f64, f64, [f64; 3]),
    first_ignition: Option<Event>,
    detonation: Option<Event>,
}

/// The distance of a shock tube from the exact Riemann solution: the mean
/// over the volume of |value − exact| over the largest exact value.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, schemars::JsonSchema)]
pub struct Exact {
    /// Of the density.
    pub density: f64,
    /// Of the velocity.
    pub velocity: f64,
    /// Of the pressure.
    pub pressure: f64,
}

/// What `result.json` reports of the explicit path.
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct Summary {
    /// The ledger.
    pub ledger: Ledger,
    /// |mass at the end + outflow − start| / start.
    pub mass_defect: f64,
    /// The same of the total energy, over the sensible energy of the gas.
    pub energy_defect: f64,
    /// The highest pressure of the run (Pa), its time (s) and place (m).
    pub peak_pressure: (f64, f64, [f64; 3]),
    /// The first self-ignition of a cell: time (s) and place (m).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first_ignition: Option<(f64, [f64; 3])>,
    /// The first detonation: the time (s) at which self-ignited gas
    /// stood above the pressure of the Chapman–Jouguet state.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detonation: Option<(f64, [f64; 3])>,
    /// The Chapman–Jouguet detonation of the richest fresh gas of the
    /// start, for the comparison.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chapman_jouguet: Option<detonation::ChapmanJouguet>,
    /// With `[analytic] type = "shock-tube"`: the errors at the end.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exact: Option<Exact>,
}

/// The errors of a shock tube at the time `t`.
fn exact_errors(case: &FlowCase, geo: &Geometry, q: &[Prim], t: f64) -> Option<Exact> {
    let a = case.analytic()?.at_time(t);
    let (mut sum, mut top) = ([0.0; 3], [f64::MIN_POSITIVE; 3]);
    for (c, q) in q.iter().enumerate() {
        let g = a.gas(geo.cell_centroid[c])?;
        for (k, (v, e)) in [(q[0], g.density), (q[1], g.velocity), (q[4], g.pressure)]
            .into_iter()
            .enumerate()
        {
            sum[k] += (v - e).abs() * geo.cell_volume[c];
            top[k] = f64::max(top[k], e.abs());
        }
    }
    let v: f64 = geo.cell_volume[..q.len()].iter().sum();
    let [density, velocity, pressure] = std::array::from_fn(|k| sum[k] / (v * top[k]));
    Some(Exact {
        density,
        velocity,
        pressure,
    })
}

/// The gas of the case and its start state per cell: (gas, ρ u p Y θ, T).
fn start_state(case: &FlowCase, mesh: &Mesh, geo: &Geometry) -> Result<(Gas, Vec<Prim>, Vec<f64>)> {
    let env = case.env()?;
    let nc = mesh.n_cells;
    let t0 = case.time.map_or(0.0, |t| t.start_time);
    let p_op = case.fluid.conditions().pressure;
    let x = |c: usize| geo.cell_centroid[c];
    // the mixture
    let mut y = vec![[0.0; MAX_SPECIES]; nc];
    let gas = match &case.species {
        Some(s) => {
            let r = crate::species::Resolved::of(s)?;
            let ini = r.mass_fractions(&s.initial, "species.initial")?;
            let n = r.data.len();
            let vals = ini
                .iter()
                .map(|v| value(v, &env, Vars::SPACE, "species.initial"))
                .collect::<Result<Vec<_>>>()?;
            for (c, y) in y.iter_mut().enumerate() {
                let mut rest = 1.0;
                for (k, v) in vals.iter().take(n - 1).enumerate() {
                    y[k] = v.at(x(c), t0);
                    rest -= y[k];
                    ensure!(
                        y[k] >= 0.0 && rest >= -1e-9,
                        "[species] initial: the mass fraction of {} is {} at {:?}, and the rest \
                         {rest}",
                        r.names[k],
                        y[k],
                        x(c)
                    );
                }
                y[n - 1] = rest.max(0.0);
            }
            Gas::new(&r.data)
        }
        None => {
            y.fill([1.0, 0.0, 0.0, 0.0]);
            let name = &case.fluid.material;
            let name = name.as_deref().context("[fluid] material")?;
            let m = crate::materials::lookup(name, &case.materials)?;
            let cond = case.fluid.conditions();
            let cp = m
                .specific_heat
                .as_ref()
                .context("the gas needs a specific_heat")?;
            let cp = crate::materials::curve(cp, "specific_heat", name, &m, &env, cond)?;
            let v = cp.at(300.0);
            if (cp.at(1500.0) - v).abs() > 1e-9 * v {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::CMP_UNSUPPORTED,
                        "[compressible] method = \"explicit\" with one gas takes a constant \
                         specific_heat; give the gas as [species] for heat capacities that \
                         depend on the temperature"
                            .to_string(),
                    )
                    .key("materials.specific_heat"),
                ));
            }
            let mm = m.molar_mass.context("the gas needs a molar_mass")?;
            Gas::constant(v, foehncraft_kernels::species::R / mm)
        }
    };
    // velocity, pressure and temperature
    let energy = case.energy.as_ref().context("[energy]")?;
    let ini = value(&energy.initial, &env, Vars::SPACE, "energy.initial")?;
    let mut t: Vec<f64> = (0..nc).map(|c| ini.at(x(c), t0)).collect();
    crate::start::temperature(case, mesh, geo, &env, &mut t)?;
    let u0 = case.initial.uniform_velocity();
    let p0 = case.initial.uniform_pressure();
    let mut u = vec![u0; nc];
    let mut p = vec![p0; nc];
    if let Some((us, ps, _)) = crate::start::initial_flow(case, mesh, geo, u0, p0, false)? {
        for (c, u) in u.iter_mut().enumerate() {
            *u = us.get(c);
        }
        p = ps;
    }
    if case.initial.from_analytic
        && let Some(a) = case.analytic()
    {
        let a = a.at_time(t0);
        for c in 0..nc {
            u[c] = a.velocity(x(c));
            p[c] = a.pressure(x(c));
            t[c] = a.temperature(x(c)).unwrap_or(t[c]);
        }
    }
    let q = (0..nc)
        .map(|c| {
            let pa = p_op + p[c];
            ensure!(
                pa > 0.0 && t[c] > 0.0,
                "the start state of cell {c} at {:?} has the absolute pressure {pa} Pa and the \
                 temperature {} K; both must be positive",
                x(c),
                t[c]
            );
            let mut q = [0.0; NV];
            q[0] = pa / (gas.rgas(&y[c]) * t[c]);
            q[1..4].copy_from_slice(&u[c]);
            q[4] = pa;
            q[FIRST..FIRST + MAX_SPECIES].copy_from_slice(&y[c]);
            Ok(q)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((gas, q, t))
}

/// The kind of every boundary face and the gas outside the open ones.
fn boundaries(
    case: &FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    gas: &Gas,
    start: &[Prim],
    t: &[f64],
) -> Result<(Vec<Face>, Vec<Outside>)> {
    let env = case.env()?;
    let ni = mesh.n_interior_faces();
    let p_op = case.fluid.conditions().pressure;
    let flat = crate::case::dimension(case) == 2;
    let mut kind = vec![Face::Wall; mesh.n_faces() - ni];
    let mut outside = Vec::new();
    for b in &mesh.boundaries {
        let bc = case
            .boundary
            .get(&b.name)
            .with_context(|| format!("boundary `{}` has no condition", b.name))?;
        let key = format!("boundary.{}.pressure", b.name);
        let given = match bc {
            BoundaryCondition::StaticPressureOutlet { pressure, .. } => {
                Some(value(pressure, &env, Vars::SPACE, &key)?)
            }
            _ => None,
        };
        for f in b.range() {
            if let Some(v) = &given {
                let c = mesh.owner[f] as usize;
                let mut q = start[c];
                q[1..4].fill(0.0);
                q[4] = p_op + v.at(geo.face_centroid[f], 0.0);
                ensure!(q[4] > 0.0, "{key}: {} Pa absolute", q[4]);
                let y: Fractions = std::array::from_fn(|k| q[FIRST + k]);
                q[0] = q[4] / (gas.rgas(&y) * t[c]);
                kind[f - ni] = Face::Open(outside.len() as u32);
                outside.push((Side::new(gas, q), q));
            } else if flat && geo.normal_area(f).0[2].abs() > 0.99 {
                kind[f - ni] = Face::Skip;
            }
        }
    }
    Ok((kind, outside))
}

/// The conserved variables of the primitive state `q`.
fn conserved(gas: &Gas, q: &Prim, t: f64) -> Cons {
    let y: Fractions = std::array::from_fn(|k| q[FIRST + k]);
    let mut u = [0.0; NV];
    u[0] = q[0];
    for k in 1..NV {
        u[k] = q[0] * q[k];
    }
    u[4] = q[0] * (gas.energy(&y, t) + 0.5 * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]));
    u
}

/// Σ of a conserved variable over the cells, exact in its rounding.
fn total(u: &[Cons], vol: &[f64], k: usize) -> f64 {
    let v: Vec<f64> = u.par_iter().zip(vol).map(|(u, v)| u[k] * v).collect();
    par_exact_sum(&v)
}

/// The sums over boundary faces a stage of the time step adds to: the
/// ledger, the mass flow of every boundary and the force on the body.
struct Faces {
    /// Open faces and moving walls with the place of their boundary.
    open: Vec<(usize, usize)>,
    walls: Vec<usize>,
    flow: Vec<f64>,
}

impl Faces {
    fn add(&mut self, s: &Solver, w: &[f64], dt: f64, led: &mut Ledger) {
        for &(f, b) in &self.open {
            let x = &s.f[f];
            self.flow[b] += dt * x[0];
            led.mass_out += dt * x[0];
            led.energy_out += dt * x[4];
        }
        if !w.is_empty() {
            for &f in &self.walls {
                led.wall_work += dt * s.f[f][4];
            }
            for (&(l, r), &f) in s.seal_p.iter().zip(&s.seal) {
                led.wall_work += dt * w[f] * (l - r);
            }
        }
    }
}

/// The files of the run that grow with the time.
struct Tables {
    history: std::io::BufWriter<std::fs::File>,
    probes: Option<std::io::BufWriter<std::fs::File>>,
    body: Option<std::io::BufWriter<std::fs::File>>,
}

fn table(path: &Path, head: &str, append: bool) -> Result<std::io::BufWriter<std::fs::File>> {
    let old = append && path.exists();
    let f = std::fs::OpenOptions::new()
        .create(true)
        .write(true)
        .append(old)
        .truncate(!old)
        .open(path)
        .with_context(|| format!("opening {}", path.display()))?;
    let mut f = std::io::BufWriter::new(f);
    if !old {
        writeln!(f, "{head}")?;
    }
    Ok(f)
}

/// The largest and the smallest of a field.
fn range(v: impl IndexedParallelIterator<Item = f64>) -> (f64, f64) {
    v.with_min_len(4096)
        .fold(
            || (f64::INFINITY, f64::NEG_INFINITY),
            |a, x| (a.0.min(x), a.1.max(x)),
        )
        .reduce(
            || (f64::INFINITY, f64::NEG_INFINITY),
            |a, b| (a.0.min(b.0), a.1.max(b.1)),
        )
}

/// The fields of the run at one time.
#[cfg(feature = "hdf5")]
fn write_fields(
    path: &Path,
    mesh: &Mesh,
    s: &Solver,
    names: &[String],
    (peak, ignited): (&[f64], &[f64]),
    reacting: bool,
    (step, time): (usize, f64),
) -> Result<()> {
    use foehncraft_mesh::vtkhdf::{Attr, CellField, write_all};
    let of = |g: &(dyn Fn(usize) -> f64 + Sync)| -> Vec<f64> {
        (0..mesh.n_cells).into_par_iter().map(g).collect()
    };
    let speed = |c: usize| {
        let q = &s.q[c];
        (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt()
    };
    let mut fields: Vec<(String, Vec<f64>)> = vec![
        ("velocity_x".into(), of(&|c| s.q[c][1])),
        ("velocity_y".into(), of(&|c| s.q[c][2])),
        ("velocity_z".into(), of(&|c| s.q[c][3])),
        ("speed".into(), of(&speed)),
        ("pressure".into(), of(&|c| s.q[c][4])),
        ("temperature".into(), s.t.clone()),
        ("density".into(), of(&|c| s.q[c][0])),
        ("mach".into(), of(&|c| speed(c) / s.c[c])),
        ("peak_pressure".into(), peak.to_vec()),
    ];
    for (k, n) in names.iter().enumerate() {
        fields.push((n.clone(), of(&|c| s.q[c][FIRST + k])));
    }
    if reacting {
        fields.push(("reaction_progress".into(), s.progress.clone()));
        fields.push((
            "induction_progress".into(),
            of(&|c| s.q[c][super::flux::THETA]),
        ));
        fields.push(("ignition_time".into(), ignited.to_vec()));
    }
    let cells: Vec<CellField> = fields
        .iter()
        .map(|(name, values)| CellField { name, values })
        .collect();
    write_all(
        path,
        mesh,
        &cells,
        &[],
        &[("step", Attr::U64(step as u64)), ("time", Attr::F64(time))],
    )
}

/// Runs a case of the explicit path (the counterpart of
/// [`crate::unsteady::run`]).
#[allow(clippy::too_many_lines)]
pub fn run(
    case: &FlowCase,
    name: &str,
    out: &Path,
    steer: &mut Steer,
    log: impl FnMut(&str),
) -> Result<FlowReport> {
    let clock = Instant::now();
    super::validate(case)?;
    std::fs::create_dir_all(out)?;
    let control = Control::new(out)?;
    let mut log = log;
    let mut lg = Log::new(&mut log, case.log.style);
    let tsec = case.time.context("a transient case needs a [time] table")?;
    let mut rep = FlowReport {
        name: name.into(),
        reynolds: None,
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
    let (mesh0, geo0, desc) = crate::case::mesh_for(case, None)?;
    let mesh_hash = crate::engine::mesh_hash(&mesh0);
    let (nc, ni) = (mesh0.n_cells, mesh0.n_interior_faces());
    steer.set_cells(nc, 0);
    lg.frame(&crate::logblocks::banner(steer.build.as_ref(), case));
    for n in std::mem::take(&mut steer.notes) {
        lg.note(&n);
    }
    let (gas, q0, t_start) = start_state(case, &mesh0, &geo0)?;
    let (kind, outside) = boundaries(case, &mesh0, &geo0, &gas, &q0, &t_start)?;
    let reaction = reaction(case)?;
    // the Chapman–Jouguet state of the richest fresh gas
    let cj = match (
        &reaction,
        case.chemistry.as_ref().and_then(|c| c.detonation.as_ref()),
    ) {
        (
            Some(Reaction {
                flame: fl,
                ignition: Some((table, _)),
            }),
            Some(d),
        ) => q0
            .iter()
            .zip(&t_start)
            .filter(|(q, _)| q[FIRST + fl.water] < 1e-6)
            .map(|(q, t)| (q[FIRST + fl.fuel], *t, q[4]))
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(y, t, p)| {
                let x = detonation::hydrogen_in_air(y);
                detonation::hydrogen_air((&d.mechanism, table), None, x, t, p).map(|c| c.0)
            })
            .transpose()?,
        _ => None,
    };

    let mut s = Solver::new(
        gas.clone(),
        (kind, outside),
        q0.iter()
            .zip(&t_start)
            .map(|(q, t)| conserved(&gas, q, *t))
            .collect(),
        t_start,
        mesh0.n_faces(),
    );
    let mut deform = Deforming::new(case, &mesh0, tsec.start_time)?;
    let (mut step, mut time, mut led) = (0usize, tsec.start_time, Ledger::default());
    let mut peak: Vec<f64> = q0.iter().map(|q| q[4]).collect();
    let mut ignited = vec![-1.0; nc];
    let mut last_dt = 0.0;
    let continued = case.run.restart.is_some();
    let mut before = Account::default();
    if let Some(path) = &case.run.restart {
        let r = restart::read(path, nc)?;
        ensure!(
            r.mesh_hash == mesh_hash,
            "{} was written on another mesh",
            path.display()
        );
        (step, time, last_dt) = (r.step, r.time, r.dt);
        before = serde_json::from_str(&r.ledger).context("restart file: the ledger")?;
        led = before.ledger;
        (s.u, peak, ignited) = (r.u, r.peak, r.ignited);
        if let Some(d) = &mut deform {
            d.put(time, r.points, r.body.as_deref())?;
        }
        lg.note(&format!(
            "continued from {} at step {step}, t = {time:.6e} s",
            path.display()
        ));
    } else {
        led.mass_start = total(&s.u, &geo0.cell_volume, 0);
        led.energy_start = total(&s.u, &geo0.cell_volume, 4);
    }
    let first = step;

    // what the boundaries report
    let mut faces = Faces {
        open: Vec::new(),
        walls: Vec::new(),
        flow: vec![0.0; mesh0.boundaries.len()],
    };
    for (b, p) in mesh0.boundaries.iter().enumerate() {
        for f in p.range() {
            match s.kind[f - ni] {
                Face::Open(_) => faces.open.push((f, b)),
                Face::Wall => faces.walls.push(f),
                _ => {}
            }
        }
    }
    let open_names: Vec<(usize, &str)> = mesh0
        .boundaries
        .iter()
        .enumerate()
        .filter(|(_, b)| faces.open.iter().any(|&(f, _)| b.range().contains(&f)))
        .map(|(i, b)| (i, b.name.as_str()))
        .collect();
    let probes: Vec<(String, usize)> = {
        let loc = Locator::new(&mesh0, &geo0);
        case.output
            .probes
            .iter()
            .map(|p| {
                loc.locate_search(p.point)
                    .map(|c| (p.name.clone(), c))
                    .with_context(|| format!("probe `{}` lies outside the mesh", p.name))
            })
            .collect::<Result<_>>()?
    };
    let names = case
        .species
        .as_ref()
        .map(crate::species::Resolved::of)
        .transpose()?
        .map_or_else(Vec::new, |r| r.names);

    let head = {
        let mut h = String::from(
            "step,time,dt,pressure_min,pressure_max,temperature_max,mach_max,mass,energy,\
             burnt_by_flame,burnt_by_ignition",
        );
        for (_, n) in &open_names {
            let _ = write!(h, ",mass_flow_{n}");
        }
        h
    };
    let mut files = Tables {
        history: table(&out.join("history.csv"), &head, continued)?,
        probes: if probes.is_empty() {
            None
        } else {
            let mut h = String::from("step,time");
            for (n, _) in &probes {
                let _ = write!(h, ",{n}_u,{n}_v,{n}_w,{n}_p,{n}_T");
            }
            Some(table(&out.join("probes.csv"), &h, continued)?)
        },
        body: match deform.as_ref().and_then(Deforming::driven) {
            Some(b) => Some(table(
                &out.join(format!("body_{}.csv", b.body.name)),
                crate::valve::Driven::csv_head(),
                continued,
            )?),
            None => None,
        },
    };
    let mut series = crate::series::Series::new(out, name, continued.then_some(step + 1));
    // (field files need the `hdf5` feature)
    #[cfg(not(feature = "hdf5"))]
    let _ = (&names, &mut series);
    lg.line(&format!(
        "explicit compressible path: {nc} cells ({desc}), HLLC fluxes, two-stage Runge-Kutta, \
         acoustic Courant number {}",
        case.compressible.and_then(|c| c.courant).unwrap_or(COURANT)
    ));
    if let Some(c) = &cj {
        lg.line(&format!(
            "Chapman-Jouguet detonation of the fresh gas: {:.0} m/s, {:.2} bar, {:.0} K",
            c.speed,
            c.pressure / 1e5,
            c.temperature
        ));
    }

    let (seal_faces, seal_area) = match deform.as_ref().and_then(Deforming::driven) {
        Some(b) => {
            let f = b.seal_faces().to_vec();
            let a: f64 = f.iter().map(|&f| geo0.normal_area(f).1).sum();
            (f, a)
        }
        None => (Vec::new(), 0.0),
    };
    // the share of the seal that is open on the mesh at `geo`: the gap of
    // the seated plate is there for the mesh only
    let share = |d: &Deforming| -> f64 {
        if d.driven().is_none_or(crate::valve::Driven::sealed) {
            return 0.0;
        }
        let a: f64 = seal_faces.iter().map(|&f| d.geo.normal_area(f).1).sum();
        (1.0 - seal_area / a).clamp(0.0, 1.0)
    };
    if let Some(d) = &deform {
        s.set_seal(&seal_faces, share(d), ni);
    }
    fn at<'a>(d: &'a Option<Deforming>, m: (&'a Mesh, &'a Geometry)) -> (&'a Mesh, &'a Geometry) {
        d.as_ref().map_or(m, |d| (&d.mesh, &d.geo))
    }
    let fixed = (&mesh0, &geo0);
    let mut st = {
        let (m, g) = at(&deform, fixed);
        Stencil::build(m, g, &s.kind, &s.closed)
    };
    s.primitives(&at(&deform, fixed).1.cell_centroid, time)?;
    // the first force on the body
    let body_force = |s: &Solver, st: &Stencil, d: &Option<Deforming>, w: &[f64]| -> f64 {
        d.as_ref().and_then(Deforming::driven).map_or(0.0, |b| {
            b.faces
                .iter()
                .map(|&f| {
                    let (n, a) = st.normal[f];
                    let v = if w.is_empty() { 0.0 } else { w[f] };
                    let p = wall_pressure(&Side::new(&s.gas, s.q[mesh0.owner[f] as usize]), n, v);
                    p * a * (n[0] * b.axis[0] + n[1] * b.axis[1] + n[2] * b.axis[2])
                })
                .sum::<f64>()
                * b.per_depth
        })
    };
    if !continued && let Some(b) = deform.as_ref().and_then(Deforming::driven) {
        b.force.set(body_force(&s, &st, &deform, &[]));
    }

    let courant = case.compressible.and_then(|c| c.courant).unwrap_or(COURANT);
    let end = tsec.end_time.unwrap_or(f64::INFINITY);
    let max_steps = tsec.steps.map_or(usize::MAX, |n| first + n);
    let tol = 1e-12 * end.min(1.0);
    let [sched_fields, _, sched_restart] = crate::unsteady::schedules(case);
    let mut summary = Summary {
        chapman_jouguet: cj,
        peak_pressure: before.peak,
        first_ignition: before.first_ignition,
        detonation: before.detonation,
        ..Summary::default()
    };
    let (mut dt_min, mut dt_max) = (f64::INFINITY, 0.0f64);
    let mut stopped = false;
    let mut u0: Vec<Cons> = Vec::new();

    let write_restart = |file: &str,
                         s: &Solver,
                         d: &Option<Deforming>,
                         (step, time, dt): (usize, f64, f64),
                         (peak, ignited): (&[f64], &[f64]),
                         (led, events): (&Ledger, &Summary)|
     -> Result<()> {
        restart::write(
            &out.join(file),
            &restart::State {
                step,
                time,
                dt,
                u: s.u.clone(),
                peak: peak.to_vec(),
                ignited: ignited.to_vec(),
                points: d.as_ref().map_or_else(Vec::new, |d| d.mesh.points.clone()),
                body: d
                    .as_ref()
                    .and_then(Deforming::driven)
                    .map(crate::valve::Driven::restart_bytes),
                ledger: serde_json::to_string(&Account {
                    ledger: led.clone(),
                    peak: events.peak_pressure,
                    first_ignition: events.first_ignition,
                    detonation: events.detonation,
                })?,
                mesh_hash: mesh_hash.clone(),
            },
        )
    };
    let reacting = reaction.is_some();
    macro_rules! fields {
        () => {
            if case.output.vtkhdf {
                #[cfg(feature = "hdf5")]
                {
                    let path = out.join(format!("fields_{step:06}.vtkhdf"));
                    write_fields(
                        &path,
                        at(&deform, fixed).0,
                        &s,
                        &names,
                        (&peak, &ignited),
                        reacting,
                        (step, time),
                    )?;
                    series.add(step, time, "fields", &path)?;
                }
            }
        };
    }
    if !continued && (case.output.fields_interval.is_some() || case.output.fields_every > 0) {
        fields!();
    }

    let run_start = Instant::now();
    'run: while time < end - tol && step < max_steps {
        // one position of the body: at most BODY_STEPS steps, ending on the
        // times the case asks for
        let (_, geo) = at(&deform, fixed);
        let stable = |s: &Solver, g: &Geometry, st: &Stencil| courant * s.time_scale(&mesh0, g, st);
        let mut dt = stable(&s, geo, &st);
        dt = if last_dt > 0.0 {
            dt.min(tsec.max_growth * last_dt)
        } else {
            dt.min(tsec.time_step)
        };
        dt = dt.min(tsec.max_time_step.unwrap_or(f64::INFINITY));
        ensure!(
            dt > tsec.min_time_step.max(1e-15),
            "the time step of the explicit path fell to {dt:.3e} s at t = {time:.6e} s"
        );
        let mut t1 = time + BODY_STEPS.min(max_steps - step) as f64 * dt;
        for x in [
            Some(end),
            sched_fields.next(time, tol),
            sched_restart.next(time, tol),
        ]
        .into_iter()
        .flatten()
        {
            if t1 > x - 0.01 * dt {
                t1 = x;
            }
        }
        let t0 = time;
        let span = t1 - t0;
        // the body and the mesh go to t1 first
        let mut w: Vec<f64> = Vec::new();
        let mut old = Vec::new();
        if let Some(d) = &mut deform {
            let before = d.driven().map(crate::valve::Driven::shift);
            for e in d.drive(t1) {
                lg.note(&format!(
                    "t = {:.6e} s: body {} at lift {:.3} mm",
                    e.time,
                    e.kind,
                    1e3 * e.lift
                ));
            }
            if before.is_none() || before != d.driven().map(crate::valve::Driven::shift) {
                let grid = d.advance(t1)?;
                let (swept, walls) = grid.sweep();
                let _ = walls;
                old = grid.old_volumes()[0].to_vec();
                let open = share(d);
                let swept = swept.to_vec();
                s.set_seal(&seal_faces, open, ni);
                st = Stencil::build(&d.mesh, &d.geo, &s.kind, &s.closed);
                w = swept
                    .iter()
                    .zip(&st.normal)
                    .map(|(v, (_, a))| v / (a * span))
                    .collect();
            } else {
                d.time = t1;
            }
        }
        let geo = at(&deform, fixed).1;
        let vols = Volumes {
            old: if old.is_empty() {
                &geo.cell_volume
            } else {
                &old
            },
            new: &geo.cell_volume,
        };
        let mut force = 0.0;
        while time < t1 - tol.min(0.01 * dt) {
            let left = t1 - time;
            let mut h = stable(&s, geo, &st)
                .min(tsec.max_time_step.unwrap_or(f64::INFINITY))
                .min(if last_dt > 0.0 {
                    tsec.max_growth * last_dt
                } else {
                    tsec.time_step
                });
            if h >= left {
                h = left;
            } else if h > 0.5 * left {
                h = 0.5 * left;
            }
            let (a, b) = ((time - t0) / span, (time + h - t0) / span);
            // stage 1
            u0.clone_from(&s.u);
            s.fluxes(&mesh0, &st, &w);
            faces.add(&s, &w, 0.5 * h, &mut led);
            force += 0.5 * h * body_force(&s, &st, &deform, &w);
            s.update(&mesh0, (&st, &w), None, (&vols, a, b), h);
            s.primitives(&geo.cell_centroid, time)?;
            // stage 2
            s.fluxes(&mesh0, &st, &w);
            faces.add(&s, &w, 0.5 * h, &mut led);
            force += 0.5 * h * body_force(&s, &st, &deform, &w);
            s.update(&mesh0, (&st, &w), Some(&u0), (&vols, a, b), h);
            s.primitives(&geo.cell_centroid, time)?;
            time = if h == left { t1 } else { time + h };
            step += 1;
            last_dt = h;
            (dt_min, dt_max) = (dt_min.min(h), dt_max.max(h));
            if let Some(r) = &reaction {
                let (by_flame, by_self, new) =
                    s.react((&mesh0, geo, &st), r, (time, h), &mut ignited)?;
                led.burnt_by_flame += by_flame;
                led.burnt_by_ignition += by_self;
                if summary.first_ignition.is_none()
                    && let Some(&c) = new.first()
                {
                    summary.first_ignition = Some((time, geo.cell_centroid[c]));
                    lg.note(&format!(
                        "t = {time:.6e} s: the first self-ignition, at {:.3?} m",
                        geo.cell_centroid[c]
                    ));
                }
                if let (None, Some(cj)) = (summary.detonation, &cj)
                    && let Some(&c) = new.iter().find(|&&c| s.q[c][4] > cj.pressure)
                {
                    summary.detonation = Some((time, geo.cell_centroid[c]));
                    lg.note(&format!(
                        "t = {time:.6e} s: gas ignites above the Chapman-Jouguet pressure, at \
                         {:.3?} m: a detonation",
                        geo.cell_centroid[c]
                    ));
                }
            }
            peak.par_iter_mut()
                .zip(&s.q)
                .with_min_len(4096)
                .for_each(|(p, q)| *p = p.max(q[4]));

            // the tables
            let every = case.output.history_every.max(1);
            let log_now = step == first + 1 || step.is_multiple_of(case.solver.log_every.max(1));
            if step.is_multiple_of(every) || log_now {
                let (p_lo, p_hi) = range(s.q.par_iter().map(|q| q[4]));
                let (_, t_hi) = range(s.t.par_iter().copied());
                let (_, m_hi) = range(
                    s.q.par_iter()
                        .zip(&s.c)
                        .map(|(q, c)| (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt() / c),
                );
                if step.is_multiple_of(every) {
                    let vol: Vec<f64> = (0..nc)
                        .map(|c| vols.old[c] + b * (vols.new[c] - vols.old[c]))
                        .collect();
                    let mut row = format!(
                        "{step},{time:e},{h:e},{p_lo:e},{p_hi:e},{t_hi:e},{m_hi:e},{:e},{:e},{:e},{:e}",
                        total(&s.u, &vol, 0),
                        total(&s.u, &vol, 4),
                        led.burnt_by_flame,
                        led.burnt_by_ignition
                    );
                    for (b, _) in &open_names {
                        let m: f64 = faces
                            .open
                            .iter()
                            .filter(|(_, x)| x == b)
                            .map(|(f, _)| s.f[*f][0])
                            .sum();
                        let _ = write!(row, ",{m:e}");
                    }
                    writeln!(files.history, "{row}")?;
                }
                if log_now {
                    let lift = deform
                        .as_ref()
                        .and_then(Deforming::driven)
                        .map_or_else(String::new, |b| {
                            format!("  lift {:7.3} mm", 1e3 * b.body.state.lift)
                        });
                    lg.line(&format!(
                        "step {step:7}  t {time:.5e} s  dt {h:.2e} s  p {:8.3} .. {:8.3} bar  \
                         T {t_hi:6.0} K  Mach {m_hi:5.2}{lift}",
                        p_lo / 1e5,
                        p_hi / 1e5
                    ));
                }
            }
            if step.is_multiple_of(case.output.monitor_every.max(1))
                && let Some(f) = &mut files.probes
            {
                let mut row = format!("{step},{time:e}");
                for (_, c) in &probes {
                    let q = &s.q[*c];
                    let _ = write!(
                        row,
                        ",{:e},{:e},{:e},{:e},{:e}",
                        q[1], q[2], q[3], q[4], s.t[*c]
                    );
                }
                writeln!(f, "{row}")?;
            }
        }
        // the highest pressure, where and when
        for (c, q) in s.q.iter().enumerate() {
            if q[4] > summary.peak_pressure.0 {
                summary.peak_pressure = (q[4], time, geo.cell_centroid[c]);
            }
        }
        if let Some(b) = deform.as_ref().and_then(Deforming::driven) {
            b.force.set(force / span);
            if let Some(f) = &mut files.body {
                writeln!(f, "{}", b.csv_row(step))?;
            }
        }
        let every = case.output.fields_every;
        let crossed = |n: usize| n > 0 && step / n > (step - 1) / n;
        if sched_fields.fired(t0, time, tol) || crossed(every) {
            fields!();
        }
        let asked = steer.restart_requested();
        let timed = sched_restart.fired(t0, time, tol);
        if restart::AVAILABLE && (timed || asked || crossed(case.run.restart_every)) {
            let at = (step, time, last_dt);
            write_restart(
                "restart.h5",
                &s,
                &deform,
                at,
                (&peak, &ignited),
                (&led, &summary),
            )?;
            if timed {
                let file = format!("restart_{step:06}.h5");
                write_restart(&file, &s, &deform, at, (&peak, &ignited), (&led, &summary))?;
            }
        }
        let req = control.check(step, 0);
        if req.result {
            fields!();
        }
        if let Some(stop) = steer.poll(&case.run.limits, step, true, req.stop) {
            lg.note(&stop.message);
            rep.stop = Some(stop);
            stopped = true;
            break 'run;
        }
    }
    let seconds = run_start.elapsed().as_secs_f64();
    files.history.flush()?;
    if let Some(f) = &mut files.probes {
        f.flush()?;
    }
    if let Some(f) = &mut files.body {
        f.flush()?;
    }
    // the last state
    #[cfg(feature = "hdf5")]
    if case.output.vtkhdf {
        write_fields(
            &out.join("fields.vtkhdf"),
            at(&deform, fixed).0,
            &s,
            &names,
            (&peak, &ignited),
            reacting,
            (step, time),
        )?;
    }
    if restart::AVAILABLE && (case.run.restart_final || stopped) {
        let at = (step, time, last_dt);
        write_restart(
            "restart.h5",
            &s,
            &deform,
            at,
            (&peak, &ignited),
            (&led, &summary),
        )?;
    }

    // the ledger
    let geo = at(&deform, fixed).1;
    let mass = total(&s.u, &geo.cell_volume, 0);
    let energy = total(&s.u, &geo.cell_volume, 4);
    let scale: Vec<f64> = (0..nc)
        .map(|c| s.q[c][4] * geo.cell_volume[c] * 2.5)
        .collect();
    summary.mass_defect = (mass + led.mass_out - led.mass_start) / led.mass_start;
    summary.energy_defect =
        (energy + led.energy_out + led.wall_work - led.energy_start) / par_exact_sum(&scale);
    summary.exact = exact_errors(case, geo, &s.q, time);
    let steps = step - first;
    lg.line("");
    lg.line(&format!(
        "ledger: mass defect {:.2e}, energy defect {:.2e}; highest pressure {:.2} bar at t = \
         {:.4e} s, {:.3?} m",
        summary.mass_defect,
        summary.energy_defect,
        summary.peak_pressure.0 / 1e5,
        summary.peak_pressure.1,
        summary.peak_pressure.2
    ));
    if let Some(e) = &summary.exact {
        lg.line(&format!(
            "mean distance from the exact Riemann solution: density {:.2} %, velocity {:.2} %, \
             pressure {:.2} %",
            1e2 * e.density,
            1e2 * e.velocity,
            1e2 * e.pressure
        ));
    }
    if reacting {
        lg.line(&format!(
            "hydrogen burnt by the flame {:.4e} kg, by self-ignition {:.4e} kg",
            led.burnt_by_flame, led.burnt_by_ignition
        ));
    }
    for (n, d) in [
        ("mass", summary.mass_defect),
        ("energy", summary.energy_defect),
    ] {
        if d.abs() > 1e-9 {
            rep.failures.push(format!(
                "the {n} ledger of the explicit path is open by {d:.2e}"
            ));
        }
    }
    summary.ledger = led;
    if let Some(b) = deform.as_ref().and_then(Deforming::driven) {
        lg.line(&format!(
            "body {}: lift {:.3} mm at the end, largest {:.3} mm",
            b.body.name,
            1e3 * b.body.state.lift,
            1e3 * b.lift_max
        ));
    }
    let total_time = time - tsec.start_time;
    let boundary_rows = boundary_rows(case, &mesh0, geo, &s, &faces.flow, total_time);
    let per_step = 1e9 * seconds / (nc as f64 * steps.max(1) as f64);
    lg.line(&format!(
        "{steps} steps in {seconds:.1} s, {per_step:.0} ns per cell and step"
    ));
    rep.stopped = stopped;
    let mut solve = Solve::empty(desc, mesh_hash, nc);
    solve.device = format!("CPU, {} threads", rayon::current_num_threads());
    solve.iterations = steps;
    solve.converged = !stopped;
    solve.ns_per_cell_iteration = per_step;
    solve.boundaries = boundary_rows;
    solve.mass_imbalance = summary.mass_defect;
    solve.transient = Some(crate::unsteady::TransientSummary {
        scheme: "ssp-rk2 (explicit)".into(),
        steps,
        last_step: step,
        time,
        dt_min: if steps > 0 { dt_min } else { 0.0 },
        dt_max,
        cfl_max: courant,
        outer_mean: 1.0,
        restart_from: case.run.restart.as_ref().map(|p| p.display().to_string()),
        stopped,
        ns_per_cell_step: per_step,
        mesh_motion: deform.as_ref().map(|d| crate::motion::MotionSummary {
            volume: d.volume(),
            volume_ratio_min: d.volume_ratio.0,
            volume_ratio_max: d.volume_ratio.1,
            body: d.driven().map(crate::valve::Driven::summary),
            ..Default::default()
        }),
        ..Default::default()
    });
    solve.explicit = Some(summary);
    rep.solves.push(solve);
    rep.seconds = clock.elapsed().as_secs_f64();
    crate::case::end_frames(&mut lg, &rep);
    lg.sync(&mut steer.record);
    steer.record.flush();
    std::fs::write(out.join("flow.log"), &lg.text)?;
    std::fs::write(out.join("flow.json"), serde_json::to_string_pretty(&rep)?)?;
    std::fs::write(out.join("flow.md"), rep.to_markdown())?;
    Ok(rep)
}

/// The reaction of the case with its ignition-delay table.
fn reaction(case: &FlowCase) -> Result<Option<Reaction>> {
    let Some(ch) = &case.chemistry else {
        return Ok(None);
    };
    let flame = crate::chemistry::flow::deflagration_of(case)?
        .context("the explicit path burns with [chemistry.deflagration]")?;
    let ignition = match &ch.detonation {
        Some(d) => {
            let table = Induction::of(&d.mechanism, None)?;
            Some((table, d.excitation_time))
        }
        None => None,
    };
    Ok(Some(Reaction { flame, ignition }))
}

/// The report rows of the boundaries: the mean mass flow of the run, the
/// pressure and the force at its end.
fn boundary_rows(
    case: &FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    s: &Solver,
    flow: &[f64],
    duration: f64,
) -> Vec<BoundarySummary> {
    mesh.boundaries
        .iter()
        .zip(flow)
        .map(|(b, m)| {
            let (mut area, mut pa, mut force) = (0.0, 0.0, [0.0; 3]);
            for f in b.range() {
                let (n, a) = geo.normal_area(f);
                let p = s.q[mesh.owner[f] as usize][4];
                area += a;
                pa += p * a;
                for (x, n) in force.iter_mut().zip(n) {
                    *x += p * a * n;
                }
            }
            BoundarySummary {
                name: b.name.clone(),
                kind: case
                    .boundary
                    .get(&b.name)
                    .map_or_else(String::new, |b| b.type_name().into()),
                area,
                mass_flow: m / duration.max(f64::MIN_POSITIVE),
                mean_pressure: pa / area,
                force,
                torque: None,
            }
        })
        .collect()
}
