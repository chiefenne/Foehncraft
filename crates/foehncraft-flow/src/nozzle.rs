//! The exit of a nozzle (`[[output.nozzle]]`, step 36 stage CV4, D475): the
//! flow coefficients of a hole and the file `nozzle.json` that an injector
//! of a spray case reads (`nozzle_file`). The coupling is one way.
//!
//! **Fluxes.** Over the faces of the exit, with **n** out of the hole, the
//! volume flow of phase k through a face is q_k = α_k **u**_k·**S** and
//!
//! - mass flow ṁ = Σ_f Σ_k ρ_k q_k,
//! - momentum flux M = Σ_f Σ_k ρ_k q_k (**u**_k·**n**),
//!
//! with the face values of α and the fluxes of the solver, and with the
//! density of the vapour in the cell upstream. The coefficients C_d, C_v,
//! C_a come from the time means of ṁ, M and the two pressures (never from
//! means of the coefficients), see [`foehncraft_particles::nozzle`]; the
//! pressure upstream is the total pressure of `inlet` weighted with the
//! mass flow, the one downstream the static pressure of `outlet` weighted
//! with the area.
//!
//! A slice of a round hole (a wedge) or the half of a symmetric channel
//! gives the values of the whole hole by `flow_share`.

use crate::bc::BoundaryCondition;
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::simplec::{Flow, Solution};
use crate::twofluid::PhaseFaces;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_particles::nozzle::{NozzleFile, NozzleRecord};
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::Path;

/// The file name.
pub const FILE: &str = "nozzle.json";

/// Where the hole ends.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(untagged)]
pub enum Exit {
    /// A boundary.
    Boundary(String),
    /// The interior faces in a plane.
    Plane(ExitPlane),
}

/// The plane of an exit inside the mesh: its faces lie in the plane.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExitPlane {
    /// A point of the plane (m).
    pub point: [f64; 3],
    /// Its normal, out of the hole.
    pub normal: [f64; 3],
    /// Take only faces within this distance of the point (m; default: all).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius: Option<f64>,
}

/// `[[output.nozzle]]`: the flow through the exit of a hole, written into
/// `nozzle.json` for the injector of a spray (D475).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct NozzleSection {
    /// Name of the hole.
    pub name: String,
    /// The exit: a boundary, or `{ point, normal, radius }` for the
    /// interior faces in a plane.
    pub exit: Exit,
    /// The boundary upstream: its total pressure.
    pub inlet: String,
    /// The boundary downstream: its static pressure.
    pub outlet: String,
    /// Transient: the averaging starts at this time (s; default: half of
    /// the run).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub from: Option<f64>,
    /// The share of the hole's area in the mesh (default: the angle of
    /// `[mesh] wedge` over 360°, else 1; 0.5 for the half of a symmetric
    /// channel).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flow_share: Option<f64>,
}

fn bad(code: &'static str, key: String, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(code, msg).key(key))
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Checks the tables (NOZ001, NOZ002).
pub fn validate(case: &FlowCase) -> Result<()> {
    let list = &case.output.nozzle;
    if list.is_empty() {
        return Ok(());
    }
    let mut no = Vec::new();
    if !case.sliding.is_empty() {
        no.push("a sliding mesh");
    }
    if case.mesh_motion.is_some() {
        no.push("a moving mesh");
    }
    if !case.regions.is_empty() {
        no.push("[regions]");
    }
    if !case.vof.is_empty() {
        no.push("[vof]");
    }
    if crate::density::wanted(case) {
        no.push("a variable density of [energy]");
    }
    if !no.is_empty() {
        return Err(bad(
            diag::NOZZLE_UNSUPPORTED,
            "output.nozzle".into(),
            format!(
                "[[output.nozzle]] does not work with {} in this version",
                no.join(", ")
            ),
        ));
    }
    for (i, n) in list.iter().enumerate() {
        let key = |k: &str| format!("output.nozzle[{i}].{k}");
        let err = |k: &str, m: String| {
            Err(bad(
                diag::NOZZLE_CONFIG,
                key(k),
                format!("[[output.nozzle]] `{}`: {m}", n.name),
            ))
        };
        if n.name.is_empty()
            || !n
                .name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
        {
            return err("name", "use letters, digits, `_` and `-`".into());
        }
        if list[..i].iter().any(|o| o.name == n.name) {
            return err("name", "the name is used twice".into());
        }
        let open = |b: &str| {
            case.boundary.get(b).is_some_and(|c| {
                !matches!(
                    c,
                    BoundaryCondition::Wall { .. }
                        | BoundaryCondition::Symmetry
                        | BoundaryCondition::Periodic { .. }
                )
            })
        };
        for (k, b) in [("inlet", &n.inlet), ("outlet", &n.outlet)] {
            if !open(b) {
                return err(k, format!("`{b}` is not an inlet or outlet of the case"));
            }
        }
        if n.inlet == n.outlet {
            return err("outlet", "inlet and outlet are the same boundary".into());
        }
        match &n.exit {
            Exit::Boundary(b) => {
                if !open(b) {
                    return err(
                        "exit",
                        format!("`{b}` is not an inlet or outlet of the case"),
                    );
                }
            }
            Exit::Plane(p) => {
                let l = norm(p.normal);
                if !(l.is_finite() && l > 0.0 && p.point.iter().all(|x| x.is_finite())) {
                    return err("exit", "a plane needs a finite point and a normal".into());
                }
                if p.radius.is_some_and(|r| !(r.is_finite() && r > 0.0)) {
                    return err("exit", "radius must be > 0".into());
                }
            }
        }
        if n.from.is_some_and(|t| !t.is_finite()) {
            return err("from", "from must be a finite time".into());
        }
        if n.flow_share
            .is_some_and(|s| !(s.is_finite() && s > 0.0 && s <= 1.0))
        {
            return err("flow_share", "flow_share must be in (0, 1]".into());
        }
    }
    Ok(())
}

/// The means of one sample or of the averaging so far.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
struct Sample {
    mass_flow: f64,
    momentum: f64,
    upstream: f64,
    downstream: f64,
    vapour: f64,
    k: f64,
    epsilon: f64,
}

impl Sample {
    fn add(&mut self, w: f64, s: &Sample) {
        for (a, b) in [
            (&mut self.mass_flow, s.mass_flow),
            (&mut self.momentum, s.momentum),
            (&mut self.upstream, s.upstream),
            (&mut self.downstream, s.downstream),
            (&mut self.vapour, s.vapour),
            (&mut self.k, s.k),
            (&mut self.epsilon, s.epsilon),
        ] {
            *a += w * b;
        }
    }

    fn scaled(&self, f: f64) -> Sample {
        let mut o = Sample::default();
        o.add(f, self);
        o
    }
}

/// One hole on the mesh with its averaging.
#[derive(Debug)]
struct Hole {
    section: NozzleSection,
    /// The faces, the sign of their flux out of the hole, and the cell on
    /// the side of the hole.
    faces: Vec<u32>,
    sign: Vec<f64>,
    cells: Vec<u32>,
    face_area: Vec<f64>,
    inlet: std::ops::Range<usize>,
    outlet: std::ops::Range<usize>,
    share: f64,
    from: f64,
    /// Σ w s, Σ w ṁ², Σ w and the number of samples.
    sum: Sample,
    sum_sq: f64,
    weight: f64,
    samples: usize,
    start: f64,
    last: Sample,
}

/// The holes of a run.
pub struct Nozzles {
    holes: Vec<Hole>,
    liquid_density: f64,
    operating_pressure: f64,
    turbulent: bool,
    vapour_pressure: Option<f64>,
    csv: Option<crate::monitor::History>,
    time: f64,
}

/// The quantities of a hole in `nozzle.csv`.
const COLUMNS: [&str; 7] = [
    "mass_flow",
    "momentum_flux",
    "upstream_pressure",
    "downstream_pressure",
    "discharge_coefficient",
    "area_contraction",
    "vapour_fraction",
];

impl Nozzles {
    /// The holes of the case on its mesh; `None` without `[[output.nozzle]]`.
    /// The run starts at `time`; `csv`: the directory of `nozzle.csv` of a
    /// transient run, the name of the case and the step it continues.
    pub fn new(
        case: &FlowCase,
        mesh: &Mesh,
        geo: &Geometry,
        fl: &Flow,
        time: f64,
        csv: Option<(&Path, &str, Option<usize>)>,
    ) -> Result<Option<Self>> {
        if case.output.nozzle.is_empty() {
            return Ok(None);
        }
        let ni = mesh.n_interior_faces();
        let range = |name: &str| {
            mesh.boundaries
                .iter()
                .find(|p| p.name == name)
                .map(|p| p.range())
        };
        let end = case.time.as_ref().map(|t| {
            let by_steps = t.steps.map(|n| t.start_time + n as f64 * t.time_step);
            match (t.end_time, by_steps) {
                (Some(a), Some(b)) => a.min(b),
                (a, b) => a.or(b).unwrap_or(t.start_time),
            }
        });
        let start = case.time.as_ref().map_or(0.0, |t| t.start_time);
        let mut holes = Vec::new();
        for (i, n) in case.output.nozzle.iter().enumerate() {
            let missing = |k: &str, what: String| {
                bad(
                    diag::NOZZLE_CONFIG,
                    format!("output.nozzle[{i}].{k}"),
                    format!("[[output.nozzle]] `{}`: {what}", n.name),
                )
            };
            let side = |k: &str, b: &str| {
                range(b)
                    .filter(|r| !r.is_empty())
                    .ok_or_else(|| missing(k, format!("`{b}` has no faces in the mesh")))
            };
            let mut faces = Vec::new();
            let mut sign = Vec::new();
            let mut cells = Vec::new();
            match &n.exit {
                Exit::Boundary(b) => {
                    for f in side("exit", b)? {
                        faces.push(f as u32);
                        sign.push(1.0);
                        cells.push(mesh.owner[f]);
                    }
                }
                Exit::Plane(p) => {
                    let l = norm(p.normal);
                    let u = p.normal.map(|x| x / l);
                    for f in 0..ni {
                        let (s, x) = (geo.face_area[f], geo.face_centroid[f]);
                        let a = norm(s);
                        let r = [x[0] - p.point[0], x[1] - p.point[1], x[2] - p.point[2]];
                        let c = dot(s, u) / a;
                        // in the plane: the normals agree and the centroid is
                        // within 1 % of the distance of the two cells
                        let (o, nb) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                        let (xo, xn) = (geo.cell_centroid[o], geo.cell_centroid[nb]);
                        let d = norm([xn[0] - xo[0], xn[1] - xo[1], xn[2] - xo[2]]);
                        if c.abs() < 0.999
                            || dot(r, u).abs() > 0.01 * d
                            || p.radius.is_some_and(|m| norm(r) > m)
                        {
                            continue;
                        }
                        faces.push(f as u32);
                        sign.push(c.signum());
                        cells.push(if c > 0.0 { o } else { nb } as u32);
                    }
                    if faces.is_empty() {
                        return Err(missing(
                            "exit",
                            "no interior face of the mesh lies in the plane (the mesh needs a \
                             layer of faces at the exit)"
                                .into(),
                        ));
                    }
                }
            }
            let wedge = case
                .mesh
                .wedge
                .or(case.mesh.generate.as_ref().and_then(|g| g.wedge));
            holes.push(Hole {
                face_area: faces
                    .iter()
                    .map(|&f| norm(geo.face_area[f as usize]))
                    .collect(),
                faces,
                sign,
                cells,
                inlet: side("inlet", &n.inlet)?,
                outlet: side("outlet", &n.outlet)?,
                share: n.flow_share.or(wedge.map(|w| w / 360.0)).unwrap_or(1.0),
                from: n
                    .from
                    .unwrap_or_else(|| end.map_or(0.0, |e| start + 0.5 * (e - start))),
                section: n.clone(),
                sum: Sample::default(),
                sum_sq: 0.0,
                weight: 0.0,
                samples: 0,
                start: time,
                last: Sample::default(),
            });
        }
        let csv = match csv {
            Some((out, name, cont)) => {
                let mut head = String::from("step,time");
                for h in &holes {
                    for q in COLUMNS {
                        let _ = write!(head, ",{}.{q}", h.section.name);
                    }
                }
                Some(crate::monitor::History::new(
                    out,
                    "nozzle.csv",
                    &crate::case::csv_preamble(
                        "nozzle",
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
        Ok(Some(Self {
            holes,
            liquid_density: fl.physics().rho,
            operating_pressure: case.fluid.conditions().pressure,
            turbulent: false,
            vapour_pressure: case.two_fluid.energy.as_ref().and_then(|e| {
                fl.two_fluid
                    .as_ref()
                    .and_then(|t| t.vapour_pressure(e.initial_temperature))
            }),
            csv,
            time,
        }))
    }

    /// The state `sol` of `fl` at step `n` and time `t`: a row of
    /// `nozzle.csv`, and a sample of the means after `from`, weighted with
    /// the time since the sample before.
    pub fn sample(
        &mut self,
        n: usize,
        t: f64,
        sol: &Solution,
        geo: &Geometry,
        phases: &[Vec<PhaseFaces>],
    ) {
        let ni = sol.mass_flux.len() - sol.pb.len();
        let rho = self.liquid_density;
        let mut row = format!("{n},{t:e}");
        let dt = t - self.time;
        self.time = t;
        for (i, h) in self.holes.iter_mut().enumerate() {
            let nf = h.faces.len();
            let own;
            let ph = match phases.get(i) {
                Some(p) => p,
                None => {
                    own = [PhaseFaces {
                        fraction: vec![1.0; nf],
                        volume_flow: h
                            .faces
                            .iter()
                            .map(|&f| sol.mass_flux[f as usize] / rho)
                            .collect(),
                        density: vec![rho; nf],
                    }];
                    &own[..]
                }
            };
            let sum = |g: &dyn Fn(&PhaseFaces, usize) -> f64| {
                ph.iter()
                    .flat_map(|p| (0..nf).map(move |j| (p, j)))
                    .map(|(p, j)| g(p, j))
                    .exact_sum()
            };
            let mass_flow = sum(&|p, j| h.sign[j] * p.density[j] * p.volume_flow[j]);
            // ρ q (u·n) = ρ q²/(α A), 0 where the phase is absent
            let momentum = sum(&|p, j| {
                let a = p.fraction[j] * h.face_area[j];
                if a > 0.0 {
                    p.density[j] * p.volume_flow[j] * p.volume_flow[j] / a
                } else {
                    0.0
                }
            });
            let area = h.face_area.iter().copied().exact_sum();
            let vapour = ph.iter().skip(1).fold(0.0, |s, p| {
                s + (0..nf).map(|j| p.fraction[j] * h.face_area[j]).exact_sum() / area
            });
            // the turbulence of the liquid (phase 0) that leaves
            let turb = |g: &dyn Fn(usize) -> f64| {
                let w = |j: usize| (h.sign[j] * ph[0].volume_flow[j]).max(0.0);
                let s = (0..nf).map(w).exact_sum();
                if s > 0.0 {
                    (0..nf).map(|j| w(j) * g(h.cells[j] as usize)).exact_sum() / s
                } else {
                    0.0
                }
            };
            let (k, epsilon) = match &sol.turbulence {
                Some(s) => {
                    self.turbulent = true;
                    (
                        turb(&|c| s.k[c]),
                        turb(&|c| {
                            if s.epsilon {
                                s.omega[c]
                            } else {
                                // ε = β* k ω of the k-ω models
                                0.09 * s.k[c] * s.omega[c]
                            }
                        }),
                    )
                }
                None => (0.0, 0.0),
            };
            let mean =
                |r: &std::ops::Range<usize>, w: &dyn Fn(usize) -> f64, p: &dyn Fn(usize) -> f64| {
                    let s = r.clone().map(w).exact_sum();
                    (s > 0.0).then(|| r.clone().map(|f| w(f) * p(f)).exact_sum() / s)
                };
            let a = |f: usize| norm(geo.face_area[f]);
            let p_s = |f: usize| sol.pb[f - ni] + self.operating_pressure;
            let p_t = |f: usize| {
                let u = sol.ub.get(f - ni);
                p_s(f) + 0.5 * rho * dot(u, u)
            };
            let s = Sample {
                mass_flow: mass_flow / h.share,
                momentum: momentum / h.share,
                upstream: mean(&h.inlet, &|f| (-sol.mass_flux[f]).max(0.0), &p_t)
                    .or_else(|| mean(&h.inlet, &a, &p_t))
                    .unwrap_or(f64::NAN),
                downstream: mean(&h.outlet, &a, &p_s).unwrap_or(f64::NAN),
                vapour,
                k,
                epsilon,
            };
            h.last = s;
            // (a first sample at the start of the run has no time before it)
            if t >= h.from && dt > 0.0 {
                if h.samples == 0 {
                    h.start = t - dt;
                }
                h.sum.add(dt, &s);
                h.sum_sq += dt * s.mass_flow * s.mass_flow;
                h.weight += dt;
                h.samples += 1;
            }
            if self.csv.is_some() {
                let r = record(h, &s, rho, self.vapour_pressure, false);
                for v in [
                    r.mass_flow,
                    r.momentum_flux,
                    r.upstream_pressure,
                    r.downstream_pressure,
                    r.discharge_coefficient,
                    r.area_contraction,
                    r.vapour_fraction,
                ] {
                    let _ = write!(row, ",{v:e}");
                }
            }
        }
        if let Some(c) = self.csv.as_mut() {
            c.row(&row);
        }
    }

    /// The phases of a two-fluid run at every exit; empty for one fluid.
    pub fn phases(&self, fl: &mut Flow) -> Result<Vec<Vec<PhaseFaces>>> {
        if fl.two_fluid.is_none() {
            return Ok(Vec::new());
        }
        self.holes
            .iter()
            .map(|h| crate::twofluid::phase_faces(fl, &h.faces, &h.cells))
            .collect()
    }

    /// Appends the buffered rows to the file.
    pub fn flush(&mut self) -> Result<()> {
        match self.csv.as_mut() {
            Some(c) => c.flush(),
            None => Ok(()),
        }
    }

    /// The means of the holes and the warnings (NOZ003): a hole without a
    /// sample after `from` gives its last state.
    pub fn records(&self) -> (Vec<NozzleRecord>, Vec<Diagnostic>) {
        let mut notes = Vec::new();
        let list = self
            .holes
            .iter()
            .map(|h| {
                let mut s = h.last;
                if h.samples > 0 {
                    s = h.sum.scaled(1.0 / h.weight);
                }
                let mut r = record(
                    h,
                    &s,
                    self.liquid_density,
                    self.vapour_pressure,
                    self.turbulent,
                );
                r.averaged = [self.time, self.time];
                r.samples = 1;
                if h.samples > 0 {
                    r.averaged = [h.start, self.time];
                    r.samples = h.samples;
                    r.mass_flow_deviation = (h.sum_sq / h.weight - s.mass_flow * s.mass_flow)
                        .max(0.0)
                        .sqrt();
                } else if self.csv.is_some() {
                    notes.push(Diagnostic::new(
                        diag::NOZZLE_RESULT,
                        format!(
                            "nozzle `{}`: the run ended before the averaging starts ({:.4e} s): \
                             its values are those of the last state",
                            r.name, h.from
                        ),
                    ));
                }
                if !(r.mass_flow > 0.0 && r.discharge_coefficient.is_finite()) {
                    notes.push(Diagnostic::new(
                        diag::NOZZLE_RESULT,
                        format!(
                            "nozzle `{}`: no net flow out of the hole or no pressure drop (mass \
                             flow {:.4e} kg/s): an injector refuses its values; check `exit`, its \
                             normal, `inlet` and `outlet`",
                            r.name, r.mass_flow
                        ),
                    ));
                }
                r
            })
            .collect();
        (list, notes)
    }
}

/// The values of a hole from the means `s`.
fn record(h: &Hole, s: &Sample, rho: f64, p_v: Option<f64>, turbulent: bool) -> NozzleRecord {
    let mut r = NozzleRecord {
        name: h.section.name.clone(),
        area: h.face_area.iter().copied().exact_sum() / h.share,
        liquid_density: rho,
        mass_flow: s.mass_flow,
        momentum_flux: s.momentum,
        upstream_pressure: s.upstream,
        downstream_pressure: s.downstream,
        vapour_fraction: s.vapour,
        k: turbulent.then_some(s.k),
        epsilon: turbulent.then_some(s.epsilon),
        vapour_pressure: p_v,
        ..Default::default()
    };
    r.complete();
    r
}

/// The end of a run: the log block, the warnings and, with a directory,
/// `nozzle.json`.
pub(crate) fn report<F: FnMut(&str)>(
    z: &Nozzles,
    out: Option<&Path>,
    case: &str,
    lg: &mut crate::case::Log<'_, F>,
    warnings: &mut Vec<Diagnostic>,
) -> Result<Vec<NozzleRecord>> {
    let (records, notes) = z.records();
    lg.frame(&crate::logblocks::nozzles(&records));
    for d in notes {
        lg.warn(&format!("{}: {}", d.code, d.message));
        warnings.push(d);
    }
    if let Some(dir) = out {
        let f = NozzleFile::new(case, records.clone());
        std::fs::write(dir.join(FILE), serde_json::to_string_pretty(&f)? + "\n")?;
    }
    Ok(records)
}

/// The table of the report (`flow.md`).
pub fn markdown(v: &[NozzleRecord]) -> String {
    let mut s = String::from(
        "\n| Nozzle | ṁ (kg/s) | M (N) | p₁ (Pa) | p₂ (Pa) | C_d | C_v | C_a | U (m/s) | Vapour at the exit | K |\n|---|---|---|---|---|---|---|---|---|---|---|\n",
    );
    for r in v {
        let _ = writeln!(
            s,
            "| {} | {:.5e} | {:.5e} | {:.5e} | {:.5e} | {:.4} | {:.4} | {:.4} | {:.2} | {:.4} | {} |",
            r.name,
            r.mass_flow,
            r.momentum_flux,
            r.upstream_pressure,
            r.downstream_pressure,
            r.discharge_coefficient,
            r.velocity_coefficient,
            r.area_contraction,
            r.exit_velocity,
            r.vapour_fraction,
            r.cavitation_number
                .map_or("–".into(), |k| format!("{k:.4}"))
        );
    }
    s
}
