//! Erosion indicators of cavitation (step 36, stage CV6, D477): the energy
//! of the collapsing vapour and the share of it that reaches each wall
//! face. They only observe the run: the flow is bit for bit the same.
//!
//! **Energy.** A vapour volume V at the driving pressure p_d holds the
//! potential energy E = (p_d − p_v) V (Vogel & Lauterborn 1988, J. Acoust.
//! Soc. Am. 84, 719–731); its collapse turns it into motion of the liquid
//! and then into pressure waves (Fortes-Patella et al. 2013, J. Fluids Eng.
//! 135, 011303). Per volume of mixture, the condensation of a step gives
//! (p_d − p_v) Δα⁻ with the vapour Δα⁻ of the Rayleigh–Plesset rate.
//!
//! **Release** ([`Release`]): `rate` sends the energy off in the step and
//! the cell where the vapour condenses (Schenke & van Terwisga 2018,
//! doi:10.1115/1.861851_ch69). `collapse-end` keeps it with the bubbles
//! as the energy of the liquid around them, e (J/m³), which moves with the
//! vapour as their number density does and is sent off when they have
//! shrunk to nuclei, where a bubble emits its pressure wave. Vapour that
//! grows again takes the energy back, (p_d − p_v) Δα⁺ ≤ e.
//!
//! **Walls.** The waves leave in all directions, so a face takes the share
//! Ω/4π, Ω the solid angle it covers as seen from the cell's centre
//! (exact per face: Van Oosterom & Strackee 1983 for the triangles of a 3D
//! face; the plane angle over 2π in 2D; in a wedge the solid angle of the
//! whole ring, from complete elliptic integrals). A convex closed wall
//! takes the whole energy, an endless flat one half. Symmetry planes
//! mirror the sources. Faces seen from behind take nothing; shadows of
//! other walls and the losses on the way are not modelled, so the numbers
//! compare places and designs, they are not a depth of erosion.
//!
//! **Indicators per wall face**, with ė (W/m²) the power that arrives:
//! the energy ∫ė dt (J/m²), the aggressiveness ∫ė² dt/∫ė dt (the mean
//! power weighted with the energy, no threshold), the largest ė, and the
//! largest wall pressure of the flow.

use super::CavitationSection;
use crate::bc::BoundaryCondition;
use crate::case::FlowCase;
use crate::device::{Buf, FlowDevice};
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter;
use foehncraft_mesh::{Geometry, Mesh};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::path::Path;

/// The pressure that drives the collapse.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(untagged)]
pub enum DrivingPressure {
    /// A number (Pa, absolute): the pressure far from the cavity.
    Value(f64),
    /// From the flow.
    Field(DrivingField),
}

/// The driving pressure of a cell from the flow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum DrivingField {
    /// The time mean of the pressure in the cell since `from`.
    Mean,
    /// The pressure of the cell in the step (within a cavity close to the
    /// vapour pressure: a lower bound).
    Local,
}

/// When the energy of a collapse leaves the bubbles.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Release {
    /// At the rate of the condensation, where it takes place.
    #[default]
    Rate,
    /// At the end of the collapse: carried with the bubbles until they
    /// have shrunk to nuclei.
    CollapseEnd,
}

/// `[two_fluid.cavitation.erosion]`: erosion indicators (step 36, CV6).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ErosionSection {
    /// The pressure that drives the collapse: a number (Pa, the pressure
    /// where the cavity closes, often the outlet's), `"mean"` (the time
    /// mean of each cell) or `"local"`.
    pub driving_pressure: DrivingPressure,
    /// `"rate"` (default) or `"collapse-end"`.
    #[serde(default)]
    pub release: Release,
    /// The walls that take the energy (default: every wall).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub walls: Vec<String>,
    /// The indicators start this long after the first step they run in (s;
    /// default 0): after the start of the flow. A restart without them
    /// before counts from the restart.
    #[serde(default)]
    pub from: f64,
}

/// The energies of a run (J) and powers of its last step (W).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct ErosionTotals {
    /// Time since the run started (s).
    #[serde(default)]
    pub clock: f64,
    /// Time of the indicators so far (s).
    pub time: f64,
    /// Potential energy lost by condensing vapour in the step, and sent
    /// off in it (W).
    pub collapse_power: f64,
    /// See `collapse_power`.
    pub released_power: f64,
    /// The share that reached the walls (W).
    pub wall_power: f64,
    /// The largest power on a wall face (W/m²).
    pub wall_power_max: f64,
    /// Sums over the run (J): of `collapse_power`, sent off, taken back by
    /// growing vapour, carried out of the domain, on the walls.
    pub collapse_energy: f64,
    /// See `collapse_energy`.
    pub released_energy: f64,
    /// See `collapse_energy`.
    pub returned_energy: f64,
    /// See `collapse_energy`.
    pub outflow_energy: f64,
    /// See `collapse_energy`.
    pub wall_energy: f64,
    /// Held by the bubbles now (J).
    pub held_energy: f64,
    /// The largest wall pressure so far (Pa).
    pub wall_pressure_max: f64,
}

/// The head of `erosion.csv`.
pub const CSV_HEAD: &str = "step,time,collapse_power,released_power,wall_power,wall_power_max,\
    collapse_energy,released_energy,returned_energy,outflow_energy,held_energy,wall_energy,\
    wall_pressure_max";

/// The head of `erosion_<wall>.csv`.
pub const WALL_HEAD: &str =
    "x,y,z,area,energy,power_mean,aggressiveness,power_max,wall_pressure_max";

impl ErosionTotals {
    /// One row of `erosion.csv`.
    pub fn csv_row(&self, n: usize, time: f64) -> String {
        format!(
            "{n},{time:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
            self.collapse_power,
            self.released_power,
            self.wall_power,
            self.wall_power_max,
            self.collapse_energy,
            self.released_energy,
            self.returned_energy,
            self.outflow_energy,
            self.held_energy,
            self.wall_energy,
            self.wall_pressure_max
        )
    }
}

/// The ranges of `[two_fluid.cavitation.erosion]` (CAV001).
pub(crate) fn validate(case: &FlowCase, c: &CavitationSection) -> Result<()> {
    let Some(e) = &c.erosion else {
        return Ok(());
    };
    let cfg = |key: &str, msg: String| {
        Err(diag::err(
            Diagnostic::new(
                diag::CAVITATION_CONFIG,
                format!("[two_fluid.cavitation.erosion] {msg}"),
            )
            .key(format!("two_fluid.cavitation.erosion.{key}")),
        ))
    };
    if let DrivingPressure::Value(p) = e.driving_pressure
        && !(p > 0.0 && p.is_finite())
    {
        return cfg(
            "driving_pressure",
            format!("driving_pressure {p} Pa must be > 0"),
        );
    }
    if !(e.from >= 0.0 && e.from.is_finite()) {
        return cfg("from", format!("from {} s must be >= 0", e.from));
    }
    for w in &e.walls {
        if !matches!(case.boundary.get(w), Some(BoundaryCondition::Wall { .. })) {
            return cfg("walls", format!("walls: `{w}` is no wall of the case"));
        }
    }
    Ok(())
}

/// The complete elliptic integral of Bulirsch (1965, Numer. Math. 7,
/// 78–90), ∫₀^{π/2} (a cos²φ + b sin²φ)/((cos²φ + p sin²φ)
/// √(cos²φ + k_c² sin²φ)) dφ, for p > 0 and k_c > 0.
fn cel(kc: f64, p: f64, a: f64, b: f64) -> f64 {
    let (mut kc, mut p, mut a, mut b) = (kc.abs().max(1e-150), p.sqrt(), a, b);
    let mut e = kc;
    let mut em = 1.0;
    b /= p;
    for _ in 0..60 {
        let f = a;
        a += b / p;
        let g = e / p;
        b = 2.0 * (b + f * g);
        p += g;
        let g = em;
        em += kc;
        if (g - kc).abs() <= g * 1e-9 {
            break;
        }
        kc = 2.0 * e.sqrt();
        e = kc * em;
    }
    0.5 * PI * (b + a * em) / (em * (em + p))
}

/// The solid angle of a disk of radius `big` seen from a point at the
/// distance `h` ≥ 0 from its plane and `r` from its axis (Paxton 1959, Rev.
/// Sci. Instrum. 30, 254).
fn disk(big: f64, r: f64, h: f64) -> f64 {
    let base = if r < big { 2.0 * PI } else { 0.0 };
    if h <= 0.0 || big <= 0.0 {
        return if big <= 0.0 { 0.0 } else { base };
    }
    let far = (h * h + (big + r) * (big + r)).sqrt();
    let kc = (h * h + (big - r) * (big - r)).sqrt() / far;
    let k = cel(kc, 1.0, 1.0, 1.0);
    let s = (big - r) / (big + r);
    if s.abs() < 1e-12 {
        return PI - 2.0 * h / far * k;
    }
    base - 2.0 * h / far * (k + s * cel(kc, s * s, 1.0, 1.0))
}

/// The shape of a wall face for its share of a source.
#[derive(Debug, Clone)]
enum Facet {
    /// 2D: the ends of its edge, and its normal out of the fluid.
    Edge([[f64; 2]; 2], [f64; 2]),
    /// A wedge: the ring of its edge, ends (x, r) with x₀ ≤ x₁, normal.
    Ring([[f64; 2]; 2], [f64; 2]),
    /// 3D: triangles about its centroid, oriented out of the fluid.
    Triangles(Vec<[[f64; 3]; 3]>),
}

impl Facet {
    /// The share of a source at `s` (for a ring: x, r) that the face takes.
    fn share(&self, s: [f64; 3]) -> f64 {
        match self {
            Self::Edge([a, b], n) => {
                let (u, v) = ([a[0] - s[0], a[1] - s[1]], [b[0] - s[0], b[1] - s[1]]);
                let facing = u[0] * n[0] + u[1] * n[1];
                if facing <= 0.0 {
                    return 0.0;
                }
                let cross = (u[0] * v[1] - u[1] * v[0]).abs();
                cross.atan2(u[0] * v[0] + u[1] * v[1]) / (2.0 * PI)
            }
            Self::Ring([a, b], n) => {
                let (x, r) = (s[0], s[1]);
                // a body in the fluid shows part of its ring only
                if n[1] < 0.0 {
                    let edge = ((n[0] * (a[0] - x) + n[1] * a[1]) / (n[1] * r.max(1e-300)))
                        .clamp(-1.0, 1.0);
                    return seen_ring(*a, *b, [x, r], edge.acos()) / (4.0 * PI);
                }
                let (oa, ob) = (
                    disk(a[1], r, (x - a[0]).abs()),
                    disk(b[1], r, (x - b[0]).abs()),
                );
                let flux = if a[0] == b[0] {
                    (oa - ob).abs() * ((a[0] - x) * n[0]).signum()
                } else {
                    let within = x >= a[0]
                        && x <= b[0]
                        && r < a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]);
                    let left = if x >= a[0] { oa } else { -oa };
                    let right = if x <= b[0] { ob } else { -ob };
                    let out = if within { 4.0 * PI } else { 0.0 } - left - right;
                    // (out of the axis for x₀ < x₁; the fluid may be outside)
                    if n[1] >= 0.0 { out } else { -out }
                };
                (flux / (4.0 * PI)).max(0.0)
            }
            Self::Triangles(t) => {
                let sum: f64 = t.iter().map(|t| triangle(t, s)).sum();
                (sum / (4.0 * PI)).max(0.0)
            }
        }
    }
}

/// The solid angle of the part of a ring that faces the source `s`
/// (x, r) outside it, the azimuths up to `edge` to both sides of it: flat
/// strips, narrow where the ring is near the source.
fn seen_ring(a: [f64; 2], b: [f64; 2], s: [f64; 2], edge: f64) -> f64 {
    const STRIPS: usize = 64;
    let r = a[1].max(b[1]);
    if edge <= 0.0 || r <= 0.0 {
        return 0.0;
    }
    // the distance of the source over the radius sets the narrowest strip
    let near = ((s[1] - r).hypot((s[0] - 0.5 * (a[0] + b[0])).abs().max(0.0)) / r).max(1e-6);
    let top = (edge / near).asinh();
    let at = |k: usize| near * (top * k as f64 / STRIPS as f64).sinh();
    let node = |p: [f64; 2], phi: f64| [p[0], p[1] * phi.cos(), p[1] * phi.sin()];
    let from = [s[0], s[1], 0.0];
    let half: f64 = (0..STRIPS)
        .map(|k| {
            let (u, v) = (at(k), at(k + 1));
            let q = [node(a, u), node(b, u), node(b, v), node(a, v)];
            triangle(&[q[0], q[1], q[2]], from) + triangle(&[q[0], q[2], q[3]], from)
        })
        .sum();
    2.0 * half.abs()
}

/// The signed solid angle of a triangle seen from `s` (Van Oosterom &
/// Strackee 1983, IEEE Trans. Biomed. Eng. 30, 125–126), positive where
/// its normal points away from `s`.
fn triangle(t: &[[f64; 3]; 3], s: [f64; 3]) -> f64 {
    use foehncraft_mesh::geometry::{cross, dot, norm, sub};
    let [a, b, c] = [sub(t[0], s), sub(t[1], s), sub(t[2], s)];
    let (la, lb, lc) = (norm(a), norm(b), norm(c));
    let num = dot(a, cross(b, c));
    let den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
    2.0 * num.atan2(den)
}

/// One wall face: its global number, cell, boundary, area and shape.
#[derive(Debug)]
struct WallFace {
    id: u64,
    cell: usize,
    /// Which wall face of its cell (for the restart file).
    slot: usize,
    boundary: usize,
    area: f64,
    x: [f64; 3],
    shape: Facet,
}

/// The sums of a wall face.
#[derive(Debug, Clone, Copy, Default)]
struct Sums {
    energy: f64,
    square: f64,
    power_max: f64,
    pressure_max: f64,
}

/// The shares are kept per cell once computed when all of them fit here
/// (bytes); a larger case computes them in every step.
const KEEP_BYTES: usize = 256 << 20;

/// The state of the indicators.
#[derive(Debug)]
pub(crate) struct Erosion {
    set: ErosionSection,
    names: Vec<String>,
    faces: Vec<WallFace>,
    sums: Vec<Sums>,
    slots: usize,
    /// The places of a cell's energy: the cell and its mirror images.
    sources: Vec<Vec<[f64; 3]>>,
    /// The shares of each cell, once needed (empty: not yet).
    shares: Vec<Vec<f64>>,
    keep: bool,
    /// e (J/m³) of the bubbles, for `collapse-end`.
    pub(crate) held: Buf,
    pub(crate) held_new: Buf,
    pub(crate) none_in: Buf,
    /// ∫p dt per cell, for the mean driving pressure.
    mean: Vec<f64>,
    /// The energy sent off per cell so far (J/m³).
    sent: Vec<f64>,
    pub(crate) totals: ErosionTotals,
}

/// True for an axisymmetric wedge (its side planes).
fn is_wedge(case: &FlowCase) -> bool {
    case.boundary
        .values()
        .any(|b| matches!(b, BoundaryCondition::Wedge))
}

/// The planes that mirror the domain: symmetry boundaries (point, normal),
/// without the side planes of a 2D mesh or a wedge.
fn mirrors(case: &FlowCase, mesh: &Mesh, geo: &Geometry, flat: bool) -> Vec<[[f64; 3]; 2]> {
    let mut v: Vec<[[f64; 3]; 2]> = Vec::new();
    for p in &mesh.boundaries {
        if p.len == 0
            || !matches!(
                case.boundary.get(&p.name),
                Some(BoundaryCondition::Symmetry)
            )
        {
            continue;
        }
        let (n, _) = geo.normal_area(p.start);
        if flat && n[2].abs() > 0.5 {
            continue;
        }
        if is_wedge(case) && n[0].abs() < 0.999 {
            continue;
        }
        v.push([geo.face_centroid[p.start], n]);
    }
    v
}

/// `s` and its images in the planes (of two planes also the image of the
/// image: the four corners of planes at a right angle).
fn images(s: [f64; 3], planes: &[[[f64; 3]; 2]]) -> Vec<[f64; 3]> {
    use foehncraft_mesh::geometry::{dot, scale, sub};
    let mut v = vec![s];
    for [x, n] in planes.iter().take(3) {
        for i in 0..v.len() {
            v.push(sub(v[i], scale(*n, 2.0 * dot(sub(v[i], *x), *n))));
        }
    }
    v
}

/// Attaches the indicators.
pub(crate) fn attach(
    dev: &mut dyn FlowDevice,
    case: &FlowCase,
    set: &ErosionSection,
    mesh: &Mesh,
    n_cells: usize,
    n_boundary: usize,
) -> Result<Erosion> {
    let geo = Geometry::compute(mesh);
    let wedge = is_wedge(case);
    let (lo, hi) = mesh
        .points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
            (a.min(p[2]), b.max(p[2]))
        });
    // a 2D mesh: one layer of cells between two symmetry planes in z
    let flat = !wedge
        && mesh.points.iter().all(|p| p[2] == lo || p[2] == hi)
        && !mesh.boundaries.iter().any(|b| {
            b.len > 0
                && geo.normal_area(b.start).0[2].abs() > 0.5
                && matches!(
                    case.boundary.get(&b.name),
                    Some(BoundaryCondition::Wall { .. })
                )
        });
    let mut names = Vec::new();
    let mut faces = Vec::new();
    let mut used = vec![0usize; n_cells];
    for b in &mesh.boundaries {
        let wall = matches!(
            case.boundary.get(&b.name),
            Some(BoundaryCondition::Wall { .. })
        );
        if !wall || !(set.walls.is_empty() || set.walls.contains(&b.name)) {
            continue;
        }
        for f in b.range() {
            let (n, area) = geo.normal_area(f);
            let nodes: Vec<[f64; 3]> = mesh
                .face(f)
                .iter()
                .map(|&p| mesh.points[p as usize])
                .collect();
            let shape = if wedge || flat {
                let mut ends: Vec<[f64; 2]> = Vec::new();
                for p in &nodes {
                    let q = [p[0], if wedge { p[1].hypot(p[2]) } else { p[1] }];
                    if !ends
                        .iter()
                        .any(|e| (e[0] - q[0]).hypot(e[1] - q[1]) < 1e-6 * area.sqrt())
                    {
                        ends.push(q);
                    }
                }
                let Ok(mut e) = <[[f64; 2]; 2]>::try_from(ends) else {
                    continue;
                };
                if wedge {
                    if e[0][0] > e[1][0] {
                        e.swap(0, 1);
                    }
                    if n[0].abs() > 1.0 - 1e-12 {
                        e[1][0] = e[0][0];
                    }
                    Facet::Ring(e, [n[0], n[1]])
                } else {
                    Facet::Edge(e, [n[0], n[1]])
                }
            } else {
                let c = geo.face_centroid[f];
                let mut t: Vec<[[f64; 3]; 3]> = (0..nodes.len())
                    .map(|i| [c, nodes[i], nodes[(i + 1) % nodes.len()]])
                    .collect();
                use foehncraft_mesh::geometry::{cross, dot, sub};
                let turn: f64 = t
                    .iter()
                    .map(|t| dot(cross(sub(t[1], t[0]), sub(t[2], t[0])), n))
                    .sum();
                if turn < 0.0 {
                    for t in &mut t {
                        t.swap(1, 2);
                    }
                }
                Facet::Triangles(t)
            };
            let cell = mesh.owner[f] as usize;
            faces.push(WallFace {
                id: mesh.face_id[f],
                cell,
                slot: used[cell],
                boundary: names.len(),
                area,
                x: geo.face_centroid[f],
                shape,
            });
            used[cell] += 1;
        }
        names.push(b.name.clone());
    }
    let planes = mirrors(case, mesh, &geo, flat);
    let sources = (0..n_cells)
        .map(|c| {
            let x = geo.cell_centroid[c];
            let s = if wedge {
                [x[0], x[1].hypot(x[2]), 0.0]
            } else {
                x
            };
            images(s, &planes)
        })
        .collect();
    let held = dev.alloc(n_cells)?;
    let held_new = dev.alloc(n_cells)?;
    let none_in = dev.alloc(n_boundary)?;
    dev.fill(held, 0.0)?;
    dev.fill(held_new, 0.0)?;
    dev.fill(none_in, 0.0)?;
    let keep = faces.len().saturating_mul(n_cells).saturating_mul(8) <= KEEP_BYTES;
    Ok(Erosion {
        set: set.clone(),
        names,
        sums: vec![Sums::default(); faces.len()],
        slots: used.iter().copied().max().unwrap_or(0),
        faces,
        sources,
        shares: vec![Vec::new(); if keep { n_cells } else { 0 }],
        keep,
        held,
        held_new,
        none_in,
        mean: vec![0.0; n_cells],
        sent: vec![0.0; n_cells],
        totals: ErosionTotals::default(),
    })
}

/// The state of the cells after the growth of a step.
pub(crate) struct Cells<'a> {
    /// The volumes (m³).
    pub vol: &'a [f64],
    /// The absolute pressure (Pa).
    pub p: &'a [f64],
    /// The vapour pressure (Pa).
    pub p_v: &'a [f64],
    /// The vapour fraction, and its change by the rate in this step.
    pub alpha: &'a [f64],
    /// See `alpha`.
    pub dalpha: &'a [f64],
    /// The vapour fraction of the nuclei, n π d₀³/6.
    pub nuclei: &'a [f64],
}

/// The balance of a cell in a step (J/m³): collapse energy, sent off,
/// taken back, held after it.
fn cell_step(release: Release, over: f64, da: f64, end: bool, held: f64) -> [f64; 4] {
    let made = over * (-da).max(0.0);
    match release {
        Release::Rate => [made, made, 0.0, 0.0],
        Release::CollapseEnd => {
            let e = held + made;
            let back = (over * da.max(0.0)).min(e);
            let e = e - back;
            if end {
                [made, e, back, 0.0]
            } else {
                [made, 0.0, back, e]
            }
        }
    }
}

impl Erosion {
    /// True when the bubbles carry the energy.
    pub(crate) fn carries(&self) -> bool {
        self.set.release == Release::CollapseEnd
    }

    /// The energy of the collapses of a step `dt` and the walls' share.
    pub(crate) fn step(&mut self, dev: &mut dyn FlowDevice, c: &Cells, dt: f64) -> Result<()> {
        self.totals.clock += dt;
        if self.totals.clock <= self.set.from * (1.0 + 1e-12) {
            return Ok(());
        }
        self.totals.time += dt;
        let n = c.vol.len();
        for (m, p) in self.mean.iter_mut().zip(c.p) {
            *m += p * dt;
        }
        let held = if self.carries() {
            dev.download(self.held)?
        } else {
            vec![0.0; n]
        };
        let time = self.totals.time;
        let cells: Vec<[f64; 4]> = (0..n)
            .map(|i| {
                let driving = match self.set.driving_pressure {
                    DrivingPressure::Value(p) => p,
                    DrivingPressure::Field(DrivingField::Mean) => self.mean[i] / time,
                    DrivingPressure::Field(DrivingField::Local) => c.p[i],
                };
                let over = (driving - c.p_v[i]).max(0.0);
                let end = c.alpha[i] <= c.nuclei[i] * (1.0 + 1e-9);
                cell_step(self.set.release, over, c.dalpha[i], end, held[i])
            })
            .collect();
        if self.carries() {
            let e: Vec<f64> = cells.iter().map(|x| x[3]).collect();
            dev.upload(self.held, &e)?;
        }
        let total = |k: usize| cells.iter().zip(c.vol).map(|(x, v)| x[k] * v).exact_sum();
        let [made, sent, back, held] = std::array::from_fn(total);
        for (s, x) in self.sent.iter_mut().zip(&cells) {
            *s += x[1];
        }
        let active: Vec<(usize, f64)> = (0..n)
            .filter(|&i| cells[i][1] > 0.0)
            .map(|i| (i, cells[i][1] * c.vol[i]))
            .collect();
        let got = self.arrive(dev, &active);
        let mut most = 0.0f64;
        for ((f, s), e) in self.faces.iter().zip(&mut self.sums).zip(&got) {
            let power = e / (f.area * dt);
            s.energy += e / f.area;
            s.square += power * power * dt;
            s.power_max = s.power_max.max(power);
            s.pressure_max = s.pressure_max.max(c.p[f.cell]);
            most = most.max(power);
        }
        let wall = got.iter().copied().exact_sum();
        let t = &mut self.totals;
        t.collapse_power = made / dt;
        t.released_power = sent / dt;
        t.wall_power = wall / dt;
        t.wall_power_max = most;
        t.collapse_energy += made;
        t.released_energy += sent;
        t.returned_energy += back;
        t.held_energy = held;
        t.wall_energy += wall;
        t.wall_pressure_max = self.sums.iter().map(|s| s.pressure_max).fold(0.0, f64::max);
        Ok(())
    }

    /// The energy (J) that reaches each wall face from the `active` cells.
    fn arrive(&mut self, dev: &dyn FlowDevice, active: &[(usize, f64)]) -> Vec<f64> {
        let (faces, sources) = (&self.faces, &self.sources);
        let share =
            |f: &WallFace, c: usize| -> f64 { sources[c].iter().map(|s| f.shape.share(*s)).sum() };
        let mut got = vec![0.0; faces.len()];
        if self.keep {
            let new: Vec<usize> = active
                .iter()
                .map(|a| a.0)
                .filter(|&c| self.shares[c].is_empty())
                .collect();
            let mut rows: Vec<Vec<f64>> = Vec::new();
            dev.on_host(&mut || {
                rows = new
                    .par_iter()
                    .map(|&c| faces.iter().map(|f| share(f, c)).collect())
                    .collect();
            });
            for (c, r) in new.into_iter().zip(rows) {
                self.shares[c] = r;
            }
            for &(c, e) in active {
                for (g, w) in got.iter_mut().zip(&self.shares[c]) {
                    *g += w * e;
                }
            }
        } else {
            dev.on_host(&mut || {
                got = faces
                    .par_iter()
                    .map(|f| active.iter().map(|&(c, e)| share(f, c) * e).sum())
                    .collect();
            });
        }
        got
    }

    /// After the energy moved with the bubbles: what left the domain.
    pub(crate) fn moved(&mut self, dev: &mut dyn FlowDevice, vol: &[f64]) -> Result<()> {
        let e = dev.download(self.held)?;
        let held = e.iter().zip(vol).map(|(e, v)| e * v).exact_sum();
        self.totals.outflow_energy += self.totals.held_energy - held;
        self.totals.held_energy = held;
        Ok(())
    }

    /// The output fields: the energy sent off per volume, and in the cells
    /// at the walls the energy per area and the aggressiveness of the wall.
    pub(crate) fn fields(&self, out: &mut Vec<(String, Vec<f64>)>) {
        let mut energy = vec![0.0f64; self.sent.len()];
        let mut aggr = vec![0.0f64; self.sent.len()];
        for (f, s) in self.faces.iter().zip(&self.sums) {
            energy[f.cell] = energy[f.cell].max(s.energy);
            aggr[f.cell] = aggr[f.cell].max(ratio(s.square, s.energy));
        }
        out.push(("collapse_energy".to_string(), self.sent.clone()));
        out.push(("wall_collapse_energy".to_string(), energy));
        out.push(("wall_aggressiveness".to_string(), aggr));
    }

    /// Writes `erosion_<wall>.csv` for every wall.
    pub(crate) fn write(&self, out: &Path, case: &str, at: (usize, Option<f64>)) -> Result<()> {
        for (b, name) in self.names.iter().enumerate() {
            let mut rows: Vec<(u64, String)> = self
                .faces
                .iter()
                .zip(&self.sums)
                .filter(|(f, _)| f.boundary == b)
                .map(|(f, s)| {
                    (
                        f.id,
                        format!(
                            "{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
                            f.x[0],
                            f.x[1],
                            f.x[2],
                            f.area,
                            s.energy,
                            ratio(s.energy, self.totals.time),
                            ratio(s.square, s.energy),
                            s.power_max,
                            s.pressure_max
                        ),
                    )
                })
                .collect();
            rows.sort_by_key(|r| r.0);
            let mut csv = crate::case::csv_preamble(
                "erosion_wall",
                case,
                crate::csvhead::Solve::Transient,
                Some(at),
                WALL_HEAD,
            );
            let _ = writeln!(csv, "{WALL_HEAD}");
            for (_, r) in rows {
                let _ = writeln!(csv, "{r}");
            }
            std::fs::write(out.join(format!("erosion_{name}.csv")), csv)?;
        }
        Ok(())
    }

    /// The cell arrays of a restart file.
    pub(crate) fn restart_cells(
        &self,
        dev: &mut dyn FlowDevice,
    ) -> Result<Vec<(String, Vec<f64>)>> {
        let mut v = vec![
            ("erosion_held".to_string(), dev.download(self.held)?),
            ("erosion_mean".to_string(), self.mean.clone()),
            ("erosion_sent".to_string(), self.sent.clone()),
        ];
        for slot in 0..self.slots {
            let mut a: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.0; self.sent.len()]);
            for (f, s) in self.faces.iter().zip(&self.sums) {
                if f.slot == slot {
                    a[0][f.cell] = s.energy;
                    a[1][f.cell] = s.square;
                    a[2][f.cell] = s.power_max;
                    a[3][f.cell] = s.pressure_max;
                }
            }
            for (k, x) in a.into_iter().enumerate() {
                v.push((format!("erosion_wall_{slot}_{k}"), x));
            }
        }
        Ok(v)
    }

    /// Takes the arrays of [`Self::restart_cells`] by name from `get`, and
    /// the totals; a file without them (a run that had no indicators) starts
    /// them at zero.
    pub(crate) fn restore(
        &mut self,
        dev: &mut dyn FlowDevice,
        get: &mut dyn FnMut(&str) -> Result<Vec<f64>>,
        totals: Option<&ErosionTotals>,
    ) -> Result<()> {
        let Some(t) = totals else {
            return Ok(());
        };
        self.totals = t.clone();
        dev.upload(self.held, &get("erosion_held")?)?;
        self.mean = get("erosion_mean")?;
        self.sent = get("erosion_sent")?;
        for slot in 0..self.slots {
            let mut a: [Vec<f64>; 4] = Default::default();
            for (k, x) in a.iter_mut().enumerate() {
                *x = get(&format!("erosion_wall_{slot}_{k}"))?;
            }
            for (f, s) in self.faces.iter().zip(&mut self.sums) {
                if f.slot == slot {
                    s.energy = a[0][f.cell];
                    s.square = a[1][f.cell];
                    s.power_max = a[2][f.cell];
                    s.pressure_max = a[3][f.cell];
                }
            }
        }
        Ok(())
    }
}

fn ratio(a: f64, b: f64) -> f64 {
    if b > 0.0 { a / b } else { 0.0 }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The solid angle of a disk: on the axis 2π (1 − h/√(h² + R²)), and
    /// off it against the sum over rings of the point source's flux.
    #[test]
    fn disk_against_integration() {
        for (big, h) in [(1.0, 0.3), (2.0, 5.0), (0.5, 0.01)] {
            let exact = 2.0 * PI * (1.0 - h / f64::hypot(h, big));
            assert!((disk(big, 0.0, h) - exact).abs() < 1e-12, "axis {big} {h}");
        }
        for (r, h) in [(0.5, 0.4), (0.99, 0.5), (1.0, 0.7), (1.7, 0.6), (6.0, 2.0)] {
            // midpoint rule over the disk of radius 1
            let (m, k) = (800, 800);
            let mut sum = 0.0;
            for i in 0..m {
                let q = (i as f64 + 0.5) / m as f64;
                for j in 0..k {
                    let a = 2.0 * PI * (j as f64 + 0.5) / k as f64;
                    let d2 = (q * a.cos() - r).powi(2) + (q * a.sin()).powi(2) + h * h;
                    sum += h / (d2 * d2.sqrt()) * q;
                }
            }
            sum *= 2.0 * PI / (m * k) as f64;
            let got = disk(1.0, r, h);
            assert!(
                (got / sum - 1.0).abs() < 1e-5,
                "r {r}, h {h}: {got} against {sum}"
            );
        }
    }

    /// Closed walls take the whole energy of a source inside them, and
    /// none of it is lost at the joints (2D, a ring in a closed can with a
    /// cone, 3D).
    #[test]
    fn closed_walls_take_everything() {
        let square = [
            Facet::Edge([[0.0, 0.0], [1.0, 0.0]], [0.0, -1.0]),
            Facet::Edge([[1.0, 0.0], [1.0, 1.0]], [1.0, 0.0]),
            Facet::Edge([[0.0, 1.0], [1.0, 1.0]], [0.0, 1.0]),
            Facet::Edge([[0.0, 0.0], [0.0, 1.0]], [-1.0, 0.0]),
        ];
        let can = [
            Facet::Ring([[0.0, 0.0], [0.0, 1.0]], [-1.0, 0.0]),
            Facet::Ring([[0.0, 1.0], [1.0, 1.0]], [0.0, 1.0]),
            Facet::Ring([[1.0, 1.0], [2.0, 0.5]], [0.447, 0.894]),
            Facet::Ring([[2.0, 0.2], [2.0, 0.5]], [1.0, 0.0]),
            Facet::Ring([[2.0, 0.0], [2.0, 0.2]], [1.0, 0.0]),
        ];
        for s in [
            [0.3, 0.2, 0.0],
            [0.9, 0.05, 0.0],
            [0.5, 0.7, 0.0],
            [0.999, 0.999, 0.0],
        ] {
            let a: f64 = square.iter().map(|f| f.share(s)).sum();
            assert!((a - 1.0).abs() < 1e-12, "square {s:?}: {a}");
            let b: f64 = can.iter().map(|f| f.share(s)).sum();
            assert!((b - 1.0).abs() < 1e-10, "can {s:?}: {b}");
        }
        // a tetrahedron, its faces turned outwards
        let p = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let f = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
        let sum: f64 = f
            .iter()
            .map(|t| Facet::Triangles(vec![t.map(|i| p[i])]).share([0.1, 0.2, 0.3]))
            .sum();
        assert!((sum - 1.0).abs() < 1e-12, "tetrahedron {sum}");
    }

    /// The ring about an endless bar (fluid outside) shows the source the
    /// plane angle 2 asin(1/r) of the 2π about it.
    #[test]
    fn ring_about_a_bar() {
        let bar = Facet::Ring([[-1e4, 1.0], [1e4, 1.0]], [0.0, -1.0]);
        // an endless cylinder of radius 1 seen from r: asin(1/r)/π
        for r in [1.001, 1.5, 4.0] {
            let got = bar.share([0.0, r, 0.0]);
            let exact = (1.0 / r).asin() / PI;
            assert!((got - exact).abs() < 2e-3, "r {r}: {got} against {exact}");
        }
        // cut into short rings the bar takes the same
        let cut: f64 = (-4000..4000)
            .map(|i| f64::from(i) * 0.05)
            .map(|x| Facet::Ring([[x, 1.0], [x + 0.05, 1.0]], [0.0, -1.0]).share([0.0, 1.5, 0.0]))
            .sum();
        assert!((cut - (1.0f64 / 1.5).asin() / PI).abs() < 5e-3, "cut {cut}");
    }

    /// The books of a cell: collapse energy = sent off + taken back + held.
    #[test]
    fn cell_books_close() {
        let mut held = 0.0;
        let (mut made, mut sent, mut back) = (0.0, 0.0, 0.0);
        for (k, da) in [-0.1, -0.2, 0.05, -0.1, 0.0, -0.05].into_iter().enumerate() {
            let x = cell_step(Release::CollapseEnd, 1e5, da, k == 5, held);
            made += x[0];
            sent += x[1];
            back += x[2];
            held = x[3];
        }
        assert!((made - 0.45e5).abs() < 1e-9 && held == 0.0);
        assert!((back - 0.05e5).abs() < 1e-9);
        assert!((made - sent - back).abs() < 1e-9);
        assert_eq!(
            cell_step(Release::Rate, 1e5, -0.1, false, 7.0),
            [1e4, 1e4, 0.0, 0.0]
        );
    }
}
