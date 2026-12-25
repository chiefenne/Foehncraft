//! Two-way coupling of the flow with an elastic structure (stage MS6 of
//! the moving solids plan, L53): reed valves, flaps, flexible walls.
//!
//! ```toml
//! [mesh_motion]
//! structure = "reed"      # the nodes follow the [[structures]] entry
//! morphing = "harmonic"   # or "distance", "idw"
//!
//! [[structures]]
//! name = "reed"
//! case = "reed.toml"      # the structural case file (docs/cases/structure.md)
//! boundaries = ["reed"]   # the walls of the flow mesh that are its surface
//! width = 0.012           # 2D: the width the structural case models (m)
//!
//! [structures.coupling]
//! method = "iqn-ils"      # or "aitken", "constant"
//! tolerance = 1e-4
//! max_iterations = 30
//! ```
//!
//! # The coupled step
//!
//! The unknown of the coupling is the displacement x of the nodes of the
//! wet walls at the end of the time step. One pass F puts them at x, lets
//! the mesh follow, repeats the *whole* time step of the flow from the
//! state at tⁿ on that mesh, takes the force on the walls to the structure
//! ([`foehncraft_structure::interface`]: the transpose of the map that
//! moves the nodes, so no work is lost) and returns the displacement of the
//! structure's surface at tⁿ⁺¹. The step is the fixed point x = F(x),
//! found with the interface quasi-Newton method of Degroote, Bathe &
//! Vierendeels 2009 ([`foehncraft_structure::iqn`]). Every pass starts from
//! the same state, so F is a function of x alone and the coupling converges
//! as far as asked. An explicit coupling (`max_iterations = 1`) uses the
//! force of a wall that is not where the structure goes; with a liquid,
//! whose added mass is not small against a thin reed, it is unstable for
//! any time step (Causin, Gerbeau & Nobile 2005, *Comput. Methods Appl.
//! Mech. Eng.* 194; Förster, Wall & Ramm 2007, ibid. 196).
//!
//! The wall's velocity and acceleration of a pass are those the time scheme
//! of the structure gives the displacement x
//! ([`foehncraft_structure::coupling`]); the normal velocity is that of the
//! swept volumes, so the space conservation law holds in every pass.
//!
//! # The mesh
//!
//! The nodes of the wet walls move with the structure, the nodes of other
//! boundaries hold still, those of symmetry planes and slip walls slide in
//! their plane, and the nodes between follow by one of the methods of the
//! relief valve ([`crate::valve::Morphing`]), here for each component of
//! the displacement: the discrete Laplace equation on the mesh edges with
//! the stiffness 1/length · (d + d₀)^−`stiffness` (`harmonic`), the
//! displacement of the nearest wall node blended with the distances (`distance`), or inverse distance
//! weighting (`idw`). Nodes closer than `rigid` to the structure move as
//! the nearest node of its wall. A node that the structure shares with
//! another wall or an opening (the clamped end) holds still and passes no
//! force.
//!
//! The usual d is the distance from the moving wall (Jasak & Tuković 2006,
//! *Trans. FAMENA* 30(2)): the cells at it move nearly rigidly, the far,
//! large ones deform. In the gap under a closing reed that leaves the whole
//! squeeze to the layer at the seat, which folds when a third of the gap is
//! gone. Here d is the width of the room: the distance from the structure
//! plus that from the nearest boundary that stays. It is the same all over
//! a gap, whose layers then share the squeeze evenly, and grows away from
//! the structure as the usual one.
//!
//! # Contact
//!
//! Where the structure touches a plane, or does so in a pass, the pass
//! solves the structure and its contact with what the passes have shown of
//! the flow's answer to the motion ([`foehncraft_structure::added_mass`]);
//! the light structure alone would hit nodes that it never reaches in the
//! liquid, others in every pass. The next displacement is then the end of
//! that pass. The fixed point is the same.
//!
//! # Limits
//!
//! One structure of small displacements and rotations (the structural
//! solver is linear; large rotations are stage MS9), one rank, a density
//! that does not follow the pressure or the temperature, and none of the
//! models that keep a state of their own over a step (sprays, fog, free
//! surfaces, chemistry): a repeated step would need it back.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::valve::Morphing;
use anyhow::Result;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_structure::added_mass::{Learnt, LowRank};
use foehncraft_structure::coupling::{Coupled, Energy, March, Saved};
use foehncraft_structure::iqn::{Accelerator, Method};
use foehncraft_structure::ldlt::{Ldlt, rcm};
use foehncraft_structure::sparse::Assembly;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::PathBuf;

/// `[[structures]]`: an elastic structure whose surface is a wall of the
/// flow (stage MS6).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StructureSection {
    /// Name, for `[mesh_motion] structure` and the outputs.
    pub name: String,
    /// The structural case file (`docs/cases/structure.md`), relative to
    /// the flow case: its geometry, material, supports, clamps, contacts,
    /// own loads and named points. Its `[analysis]` and `[transient]`
    /// tables are not used: the flow sets the time.
    pub case: PathBuf,
    /// The wall boundaries of the flow mesh that are the surface of the
    /// structure.
    pub boundaries: Vec<String>,
    /// 2D flow: the width of the structure that the structural case models
    /// (m). The force of the flow on the depth of the mesh is scaled to it.
    /// Default: the extent of the shells or solids across the plane of the
    /// flow; beams need it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub width: Option<f64>,
    /// The largest distance of a wall node from the structure's axis,
    /// mid-surface or face (m). Default: the thickness of beams and shells,
    /// a hundredth of the size of a solid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reach: Option<f64>,
    /// The structure is held until this time (s; default: from the start
    /// it moves): the flow develops first.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub release: Option<f64>,
    /// `dynamic` (default): with the inertia of the structure; `static`:
    /// the static deflection under the force of every step.
    #[serde(default)]
    pub mode: Mode,
    /// Spectral radius ρ∞ of the generalised-α scheme of the structure
    /// (0 to 1, default 0.8; 1: no numerical damping).
    #[serde(default = "default_rho")]
    pub rho_infinity: f64,
    /// The iteration of the coupling (`[structures.coupling]`).
    #[serde(default)]
    pub coupling: CouplingSection,
}

fn default_rho() -> f64 {
    0.8
}

/// `[[structures]] mode`.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Mode {
    /// With inertia.
    #[default]
    Dynamic,
    /// K u = f in every step.
    Static,
}

/// `[structures.coupling] method`.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum CouplingMethod {
    /// Interface quasi-Newton with a least-squares model.
    #[default]
    IqnIls,
    /// Dynamic relaxation (Aitken).
    Aitken,
    /// One relaxation factor.
    Constant,
}

/// `[structures.coupling]`: the iteration between flow and structure
/// inside a time step.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct CouplingSection {
    /// How the passes are accelerated: `iqn-ils`, `aitken` or `constant`.
    pub method: CouplingMethod,
    /// The step has converged when the displacement that a pass returns
    /// differs from the one it was given by less than this part of the
    /// displacement of the step (root mean square over the wall nodes).
    pub tolerance: f64,
    /// Or by less than this length (m). Default 10⁻⁹ of the size of the wet
    /// surface.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tolerance_absolute: Option<f64>,
    /// The largest number of passes; 1 couples explicitly.
    pub max_iterations: usize,
    /// The relaxation factor of the first correction (and of every one with
    /// `constant`).
    pub relaxation: f64,
    /// `iqn-ils`: the number of time steps before whose passes are still
    /// used.
    pub reuse: usize,
    /// `iqn-ils`: a pass that says this little new (relative) is left out.
    pub filter: f64,
}

impl Default for CouplingSection {
    fn default() -> Self {
        Self {
            method: CouplingMethod::default(),
            tolerance: 1e-4,
            tolerance_absolute: None,
            max_iterations: 30,
            relaxation: 0.5,
            reuse: 4,
            filter: 1e-2,
        }
    }
}

fn config(msg: impl Into<String>, key: &str) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::FSI_CONFIG, msg.into()).key(key))
}

fn structure_error(name: &str, e: foehncraft_structure::Error) -> anyhow::Error {
    let code = diag::info(e.code).map_or(diag::GENERAL, |c| c.code);
    diag::err(
        Diagnostic::new(code, format!("[[structures]] {name}: {}", e.message))
            .key("structures.case"),
    )
}

/// The section that `[mesh_motion] structure` names.
fn section<'a>(case: &'a FlowCase, name: &str) -> Result<&'a StructureSection> {
    case.structures
        .iter()
        .find(|b| b.name == name)
        .ok_or_else(|| {
            let have: Vec<&str> = case.structures.iter().map(|b| b.name.as_str()).collect();
            config(
                format!(
                    "[mesh_motion] structure = \"{name}\": the case has no [[structures]] entry \
                     of that name (it has {have:?})"
                ),
                "mesh_motion.structure",
            )
        })
}

/// What a repeated time step cannot take back yet.
fn not_repeatable(case: &FlowCase) -> Option<&'static str> {
    let e = case.energy.as_ref();
    if case.run.rank_count > 1 {
        Some("several ranks ([run] rank_count)")
    } else if crate::density::wanted(case) {
        Some("a density that follows the temperature or the pressure ([energy] density)")
    } else if !case.vof.is_empty() {
        Some("a free surface ([vof])")
    } else if !case.two_fluid.is_empty() {
        Some("the two-fluid model ([two_fluid])")
    } else if !case.spray.is_empty() {
        Some("sprays")
    } else if case.fog.is_some() {
        Some("fog")
    } else if !case.sph.is_empty() {
        Some("smoothed particles ([sph])")
    } else if case.chemistry.is_some() {
        Some("chemistry")
    } else if case.circuits.is_some() || case.bed.is_some() {
        Some("circuits or a bed")
    } else if !case.synthetic_inflow.is_empty() {
        Some("a synthetic turbulent inflow")
    } else if e
        .is_some_and(|e| e.acceleration.is_some() || e.cycle.is_some() || e.frozen_flow.is_some())
    {
        Some("[energy.acceleration], [energy.cycle] or [energy.frozen_flow]")
    } else {
        None
    }
}

/// Checks the structures of a flow case that need no mesh (MOV012).
pub fn validate(case: &FlowCase) -> Result<()> {
    let motion = case.mesh_motion.as_ref();
    let Some(name) = motion.and_then(|m| m.structure.as_deref()) else {
        if !case.structures.is_empty() {
            return Err(config(
                "[[structures]] move the mesh: name the structure in [mesh_motion] structure \
                 (`foehn call structure.run` runs a structure without a flow)",
                "structures",
            ));
        }
        return Ok(());
    };
    if case.structures.len() != 1 {
        return Err(config(
            format!(
                "[[structures]]: a flow case has one structure in this version, it has {}",
                case.structures.len()
            ),
            "structures",
        ));
    }
    let s = section(case, name)?;
    if s.boundaries.is_empty() {
        return Err(config(
            format!("[[structures]] {name}: `boundaries` names no wall"),
            "structures.boundaries",
        ));
    }
    for b in &s.boundaries {
        if !matches!(
            case.boundary.get(b),
            Some(crate::bc::BoundaryCondition::Wall { .. })
        ) {
            return Err(config(
                format!("[[structures]] {name}: boundary `{b}` must be a wall of the case"),
                "structures.boundaries",
            ));
        }
    }
    if motion.and_then(|m| m.morphing) == Some(Morphing::Column) {
        return Err(config(
            "[mesh_motion] morphing = \"column\" lifts a rigid plate along one axis and cannot \
             follow a structure that bends: use `harmonic`, `distance` or `idw`",
            "mesh_motion.morphing",
        ));
    }
    let positive = |v: f64| v.is_finite() && v > 0.0;
    let c = &s.coupling;
    let wrong = if s.width.is_some_and(|v| !positive(v)) {
        Some(("width", "a positive length (m)"))
    } else if s.reach.is_some_and(|v| !positive(v)) {
        Some(("reach", "a positive length (m)"))
    } else if !(0.0..=1.0).contains(&s.rho_infinity) {
        Some(("rho_infinity", "a number from 0 to 1"))
    } else if motion
        .and_then(|m| m.stiffness)
        .is_some_and(|v| !(0.0..=10.0).contains(&v))
    {
        return Err(config(
            "[mesh_motion] stiffness must be a number from 0 to 10",
            "mesh_motion.stiffness",
        ));
    } else if !positive(c.tolerance) || c.tolerance >= 1.0 {
        Some(("coupling.tolerance", "a number between 0 and 1"))
    } else if c.tolerance_absolute.is_some_and(|v| !positive(v)) {
        Some(("coupling.tolerance_absolute", "a positive length (m)"))
    } else if c.max_iterations == 0 {
        Some(("coupling.max_iterations", "1 or more"))
    } else if !positive(c.relaxation) || c.relaxation > 1.0 {
        Some(("coupling.relaxation", "a number above 0, at most 1"))
    } else if !(0.0..1.0).contains(&c.filter) {
        Some(("coupling.filter", "a number from 0 to below 1"))
    } else {
        None
    };
    if let Some((key, what)) = wrong {
        return Err(config(
            format!("[[structures]] {name}: `{key}` must be {what}"),
            &format!("structures.{key}"),
        ));
    }
    if let Some(w) = not_repeatable(case) {
        return Err(config(
            format!(
                "[[structures]] {name}: the coupling repeats the time step until flow and \
                 structure agree, which does not work with {w} yet"
            ),
            "structures",
        ));
    }
    if case
        .boundary
        .values()
        .any(|b| matches!(b, crate::bc::BoundaryCondition::Wedge))
    {
        return Err(config(
            format!(
                "[[structures]] {name}: an axisymmetric wedge has no elastic structure yet (its \
                 planes are not planes of the coordinates)"
            ),
            "structures",
        ));
    }
    Ok(())
}

/// How the nodes of the mesh follow the nodes of the wet walls.
pub struct Follower {
    method: Morphing,
    /// The mesh edges by node: starts, neighbours, stiffness and the sum of
    /// it.
    ptr: Vec<usize>,
    near: Vec<(u32, f64)>,
    sum: Vec<f64>,
    /// Per node the components that hold still.
    held: Vec<[bool; 3]>,
    /// The wall node (its index in the wet nodes) a node moves with: itself,
    /// or in the rigid zone the nearest.
    tie: Vec<Option<u32>>,
    /// `distance`: the nearest wall node and the weight of its
    /// displacement.
    blend: Vec<(u32, f64)>,
    /// `idw`: the wet nodes and the nodes that hold still.
    sources: Vec<(u32, Option<u32>)>,
    points: Vec<[f64; 3]>,
    /// `harmonic`: the factorised equations, and which of them each
    /// component takes (`None`: by iteration, the factor would be too large).
    factors: Vec<Factor>,
    factor_of: [Option<usize>; 3],
}

/// The discrete Laplace equation of the nodes that are free, factorised.
struct Factor {
    free: Vec<bool>,
    nodes: Vec<usize>,
    l: Ldlt,
}

/// `[mesh_motion] stiffness` where the case gives none.
const STIFFNESS: f64 = 3.0;

/// The largest profile of a factor (entries): above it the equation is
/// solved by iteration.
const MAX_FACTOR: usize = 40_000_000;

fn dist2(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
}

/// The nearest of the points `to` (index into `to`) and its distance.
fn nearest(x: [f64; 3], points: &[[f64; 3]], to: &[usize]) -> (u32, f64) {
    let mut best = (0, f64::INFINITY);
    for (i, &n) in to.iter().enumerate() {
        let d = dist2(x, points[n]);
        if d < best.1 {
            best = (i as u32, d);
        }
    }
    (best.0, best.1.sqrt())
}

impl Follower {
    /// The follower of the wet nodes `wet` on the mesh file `mesh`; `held`
    /// as [`held_components`] gives it, `stiffness` the exponent of the
    /// distance.
    pub fn new(
        mesh: &Mesh,
        wet: &[usize],
        held: Vec<[bool; 3]>,
        (rigid, stiffness): (f64, f64),
        pins: &[crate::valve::PinSection],
        method: Morphing,
    ) -> Self {
        let np = mesh.points.len();
        let pts = &mesh.points;
        let mut held = held;
        let mut tie: Vec<Option<u32>> = vec![None; np];
        for (i, &n) in wet.iter().enumerate() {
            tie[n] = Some(i as u32);
        }
        for (i, x) in pts.iter().enumerate() {
            if tie[i].is_none()
                && pins
                    .iter()
                    .any(|p| (0..3).all(|k| x[k] >= p.lower[k] && x[k] <= p.upper[k]))
            {
                held[i] = [true; 3];
            }
        }
        // (the nodes that hold in one direction only slide along a plane)
        let fixed: Vec<usize> = (0..np)
            .filter(|&i| tie[i].is_none() && held[i] == [true; 3])
            .collect();
        let near_wet: Vec<(u32, f64)> = if rigid > 0.0
            || method == Morphing::Distance
            || (method == Morphing::Harmonic && stiffness != 0.0)
        {
            pts.par_iter().map(|&x| nearest(x, pts, wet)).collect()
        } else {
            Vec::new()
        };
        let near_fixed: Vec<f64> = if near_wet.is_empty() {
            Vec::new()
        } else {
            pts.par_iter().map(|&x| nearest(x, pts, &fixed).1).collect()
        };
        if rigid > 0.0 {
            for i in 0..np {
                let (w, d) = near_wet[i];
                if tie[i].is_none() && held[i] != [true; 3] && d <= rigid && d < near_fixed[i] {
                    tie[i] = Some(w);
                }
            }
        }
        let blend = if method == Morphing::Distance {
            near_wet
                .iter()
                .zip(&near_fixed)
                .map(|(&(w, d), &df)| {
                    let db = (d - rigid).max(0.0);
                    let s = if df.is_infinite() {
                        1.0
                    } else {
                        crate::valve::smoothstep(df / (df + db).max(f64::MIN_POSITIVE))
                    };
                    (w, s)
                })
                .collect()
        } else {
            Vec::new()
        };
        let sources = if method == Morphing::Idw {
            wet.iter()
                .enumerate()
                .map(|(i, &n)| (n as u32, Some(i as u32)))
                .chain(fixed.iter().map(|&n| (n as u32, None)))
                .collect()
        } else {
            Vec::new()
        };
        let (mut ptr, mut near, mut sum) = (Vec::new(), Vec::new(), Vec::new());
        if method == Morphing::Harmonic {
            let e = crate::valve::edges(mesh);
            ptr = vec![0usize; np + 1];
            for &(a, b) in &e {
                ptr[a + 1] += 1;
                ptr[b + 1] += 1;
            }
            for i in 0..np {
                ptr[i + 1] += ptr[i];
            }
            let mut at = ptr.clone();
            near = vec![(0u32, 0.0); 2 * e.len()];
            sum = vec![0.0; np];
            let length = |a: usize, b: usize| dist2(pts[a], pts[b]).sqrt().max(f64::MIN_POSITIVE);
            // the size of the cells at the structure: the median over its
            // nodes of the shortest edge
            let mut shortest = vec![f64::INFINITY; np];
            for &(a, b) in &e {
                let l = length(a, b);
                shortest[a] = shortest[a].min(l);
                shortest[b] = shortest[b].min(l);
            }
            let mut at_wall: Vec<f64> = wet.iter().map(|&n| shortest[n]).collect();
            at_wall.sort_by(f64::total_cmp);
            let near_size = at_wall.get(at_wall.len() / 2).copied().unwrap_or(1.0);
            // the width of the room around a node: its distance from the
            // structure and that from the nodes that stay. In a gap it is
            // the same everywhere, so the layers of the gap share a squeeze
            // evenly; the distance from the structure alone would leave it
            // to the layer at the seat.
            let room = |i: usize| {
                let (d, fixed) = (near_wet[i].1, near_fixed[i]);
                if fixed.is_finite() { d + fixed } else { d }
            };
            for &(a, b) in &e {
                let mut k = 1.0 / length(a, b);
                if stiffness != 0.0 {
                    let d = 0.5 * (room(a) + room(b));
                    k *= (1.0 + d / near_size).powf(-stiffness);
                }
                near[at[a]] = (b as u32, k);
                near[at[b]] = (a as u32, k);
                at[a] += 1;
                at[b] += 1;
                sum[a] += k;
                sum[b] += k;
            }
        }
        let mut out = Self {
            method,
            ptr,
            near,
            sum,
            held,
            tie,
            blend,
            sources,
            points: pts.clone(),
            factors: Vec::new(),
            factor_of: [None; 3],
        };
        if method == Morphing::Harmonic {
            for k in 0..3 {
                let free = out.free(k);
                let same = out.factors.iter().position(|f| f.free == free);
                out.factor_of[k] = same.or_else(|| {
                    out.factor(free).map(|f| {
                        out.factors.push(f);
                        out.factors.len() - 1
                    })
                });
            }
        }
        out
    }

    /// The nodes whose component `k` the method gives.
    fn free(&self, k: usize) -> Vec<bool> {
        (0..self.held.len())
            .map(|i| self.tie[i].is_none() && !self.held[i][k])
            .collect()
    }

    /// The factor of the equations of the nodes `free` (`None`: no node is
    /// free, or the factor would be too large).
    fn factor(&self, free: Vec<bool>) -> Option<Factor> {
        let nodes: Vec<usize> = (0..free.len()).filter(|&i| free[i]).collect();
        if nodes.is_empty() {
            return None;
        }
        let mut at = vec![usize::MAX; free.len()];
        for (i, &n) in nodes.iter().enumerate() {
            at[n] = i;
        }
        let mut a = Assembly::new(nodes.len());
        for (i, &n) in nodes.iter().enumerate() {
            a.add(i, i, self.sum[n]);
            for &(j, k) in &self.near[self.ptr[n]..self.ptr[n + 1]] {
                let j = at[j as usize];
                if j != usize::MAX && j > i {
                    a.add(i, j, -k);
                }
            }
        }
        let a = a.finish();
        let adjacency = a.adjacency();
        let order = rcm(&adjacency);
        let mut place = vec![0usize; order.len()];
        for (k, &i) in order.iter().enumerate() {
            place[i] = k;
        }
        let profile: usize = adjacency
            .iter()
            .enumerate()
            .map(|(i, near)| {
                let first = near.iter().map(|&j| place[j]).min().unwrap_or(place[i]);
                place[i].saturating_sub(first)
            })
            .sum();
        if profile > MAX_FACTOR {
            return None;
        }
        // (a part of the mesh without a given node has no factor)
        let l = Ldlt::factor_with(&a, order, 1e-12).ok()?;
        Some(Factor { free, nodes, l })
    }

    /// The method.
    pub fn method(&self) -> Morphing {
        self.method
    }

    /// The number of nodes that move with a wall node without being one.
    pub fn rigid_nodes(&self) -> usize {
        let ties = self.tie.iter().flatten().count();
        let mut wet: Vec<u32> = self.tie.iter().flatten().copied().collect();
        wet.sort_unstable();
        wet.dedup();
        ties - wet.len()
    }

    /// The displacement of every node for the displacement `d` of the wet
    /// nodes (three components per node); `start` the first guess of the
    /// iteration of `harmonic`.
    pub fn follow(&self, d: &[f64], start: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
        let of = |w: u32, k: usize| d[3 * w as usize + k];
        if self.method != Morphing::Harmonic {
            return Ok((0..self.held.len())
                .into_par_iter()
                .map(|i| {
                    let mut u = [0.0; 3];
                    if let Some(w) = self.tie[i] {
                        u = std::array::from_fn(|k| of(w, k));
                    } else if self.held[i] == [true; 3] {
                        // it stays
                    } else if self.method == Morphing::Distance {
                        let (w, s) = self.blend[i];
                        u = std::array::from_fn(|k| s * of(w, k));
                    } else {
                        let mut den = 0.0;
                        for &(n, w) in &self.sources {
                            let r2 = dist2(self.points[i], self.points[n as usize])
                                .max(f64::MIN_POSITIVE);
                            let phi = 1.0 / (r2 * r2.sqrt());
                            den += phi;
                            if let Some(w) = w {
                                for (k, u) in u.iter_mut().enumerate() {
                                    *u += phi * of(w, k);
                                }
                            }
                        }
                        for u in &mut u {
                            *u /= den;
                        }
                    }
                    for (k, u) in u.iter_mut().enumerate() {
                        if self.held[i][k] {
                            *u = 0.0;
                        }
                    }
                    u
                })
                .collect());
        }
        let parts: Vec<Vec<f64>> = (0..3)
            .into_par_iter()
            .map(|k| self.harmonic(d, start, k))
            .collect::<Result<_>>()?;
        Ok((0..self.held.len())
            .map(|i| std::array::from_fn(|k| parts[k][i]))
            .collect())
    }

    /// Component `k` of the discrete Laplace equation on the edges: with its
    /// factor, or by a conjugate gradient method with the diagonal.
    fn harmonic(&self, d: &[f64], start: &[[f64; 3]], k: usize) -> Result<Vec<f64>> {
        let np = self.held.len();
        let free = self.free(k);
        let mut w: Vec<f64> = (0..np)
            .map(|i| match self.tie[i] {
                _ if self.held[i][k] => 0.0,
                Some(t) => d[3 * t as usize + k],
                None => start[i][k],
            })
            .collect();
        // the size of the given displacement; nothing to do for a component
        // that is round-off of the others
        let size = d.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let own = d
            .iter()
            .skip(k)
            .step_by(3)
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        if own <= 1e-14 * size {
            return Ok(vec![0.0; np]);
        }
        if let Some(f) = self.factor_of[k].map(|i| &self.factors[i]) {
            let given: Vec<f64> = f
                .nodes
                .iter()
                .map(|&n| {
                    self.near[self.ptr[n]..self.ptr[n + 1]]
                        .iter()
                        .filter(|e| !free[e.0 as usize])
                        .map(|&(j, k)| k * w[j as usize])
                        .sum()
                })
                .collect();
            for (&n, v) in f.nodes.iter().zip(f.l.solve(&given)) {
                w[n] = v;
            }
            return Ok(w);
        }
        let row = |x: &[f64], i: usize| -> f64 {
            self.near[self.ptr[i]..self.ptr[i + 1]]
                .iter()
                .map(|&(j, kij)| kij * (x[i] - x[j as usize]))
                .sum()
        };
        // the residual of the whole equation, the held values among it
        let mut r: Vec<f64> = (0..np)
            .into_par_iter()
            .with_min_len(4096)
            .map(|i| if free[i] { -row(&w, i) } else { 0.0 })
            .collect();
        let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
        let scaled = |r: &[f64]| -> Vec<f64> {
            (0..np)
                .map(|i| if free[i] { r[i] / self.sum[i] } else { 0.0 })
                .collect()
        };
        let mut z = scaled(&r);
        let mut p = z.clone();
        let mut rz = dot(&r, &z);
        for _ in 0..10 * np.max(100) {
            // the largest correction the diagonal still asks for
            if z.iter().fold(0.0_f64, |m, v| m.max(v.abs())) <= 1e-12 * size {
                return Ok(w);
            }
            let ap: Vec<f64> = (0..np)
                .into_par_iter()
                .with_min_len(4096)
                .map(|i| if free[i] { row(&p, i) } else { 0.0 })
                .collect();
            let pap = dot(&p, &ap);
            if pap.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                break;
            }
            let alpha = rz / pap;
            for i in 0..np {
                w[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            z = scaled(&r);
            let new = dot(&r, &z);
            let beta = new / rz;
            rz = new;
            for i in 0..np {
                p[i] = z[i] + beta * p[i];
            }
        }
        anyhow::ensure!(
            w.iter().all(|v| v.is_finite()),
            "[mesh_motion] morphing: the displacement of the mesh nodes is no number"
        );
        Ok(w)
    }
}

/// The components of every node that hold still: all of a node on a
/// boundary that is not in `wet`, the normal one on a symmetry plane or a
/// slip wall that is a plane of the coordinates.
pub fn held_components(
    case: &FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    wet: &[String],
) -> Vec<[bool; 3]> {
    let mut held = vec![[false; 3]; mesh.points.len()];
    for p in &mesh.boundaries {
        if wet.contains(&p.name) {
            continue;
        }
        let slides = case
            .boundary
            .get(&p.name)
            .is_some_and(crate::bc::BoundaryCondition::is_symmetry_like);
        for f in p.range() {
            let (n, _) = geo.normal_area(f);
            let axis = (0..3).find(|&k| n[k].abs() > 1.0 - 1e-9);
            for &q in mesh.face(f) {
                match axis {
                    Some(k) if slides => held[q as usize][k] = true,
                    _ => held[q as usize] = [true; 3],
                }
            }
        }
    }
    held
}

/// One converged (or given up) coupling of a time step.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct StepCoupling {
    /// Passes through flow and structure.
    pub passes: usize,
    /// ‖F(x) − x‖ over the displacement of the step (rms).
    pub residual: f64,
    /// ‖F(x) − x‖ (m, rms).
    pub distance: f64,
    /// The tolerance was met.
    pub converged: bool,
}

/// What `result.json` reports of a structure in the flow.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct StructureSummary {
    /// Its name.
    pub name: String,
    /// How the mesh follows it.
    pub morphing: String,
    /// The coupling method.
    pub coupling: String,
    /// Free unknowns of the structural model.
    pub unknowns: usize,
    /// Nodes of the wet walls.
    pub wall_nodes: usize,
    /// Passes per time step: mean and largest.
    pub passes_mean: f64,
    /// Largest number of passes.
    pub passes_max: usize,
    /// Time steps whose coupling did not reach the tolerance.
    pub unconverged_steps: usize,
    /// The displacement of the named points at the end (m).
    pub points: std::collections::BTreeMap<String, [f64; 3]>,
    /// The largest |displacement| of the named points during the run (m).
    pub points_max: std::collections::BTreeMap<String, f64>,
    /// The force of the flow on the structure at the end (N; on its modelled
    /// width in 2D).
    pub force: [f64; 3],
    /// The energies at the end (J).
    pub energy: Energy,
    /// Work given minus energy kept or damped: the numerical damping of the
    /// time scheme (J).
    pub energy_numerical: f64,
}

/// The counts of a run, kept in the restart file.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
struct Counts {
    steps: usize,
    passes: usize,
    passes_max: usize,
    unconverged: usize,
    points_max: Vec<f64>,
}

/// The state of a structure in a restart file.
#[derive(Serialize, Deserialize)]
struct Restart {
    name: String,
    saved: Saved,
    d: Vec<f64>,
    force: [f64; 3],
    columns: foehncraft_structure::iqn::Kept,
    /// `d` one step earlier.
    #[serde(default)]
    before: Vec<f64>,
    #[serde(default)]
    learnt: foehncraft_structure::iqn::Kept,
    counts: Counts,
}

/// The structure of a run (`Source::Structure` of the deforming mesh).
pub struct Fsi {
    /// Name.
    pub name: String,
    /// The structural side.
    pub coupled: Coupled,
    /// The mesh side.
    pub follower: Follower,
    coupling: CouplingSection,
    accelerator: Accelerator,
    /// What the passes show about the flow's answer to the motion, for a
    /// structure with contacts.
    learnt: Option<Learnt>,
    /// The structure touches a plane at the start or in a pass of this step.
    touched: bool,
    /// The mesh could not follow the displacement of the last pass all the
    /// way.
    pub folded: bool,
    /// The best pass of this step of a structure that touches: x, the force
    /// there and the residual.
    best: Option<(Vec<f64>, Vec<f64>, f64)>,
    /// Wet faces with the indices of their nodes in the wet nodes.
    faces: Vec<(usize, Vec<u32>)>,
    /// Per boundary face (from the first one): its place in `faces`.
    place: std::collections::HashMap<usize, usize>,
    /// Wet nodes.
    wet: Vec<usize>,
    /// Force on the structure per force on the mesh (2D: width over depth).
    pub scale: f64,
    release: f64,
    /// The size of the wet surface (m).
    size: f64,
    /// Displacement, velocity and acceleration of the wet nodes the mesh is
    /// put at.
    d: Vec<f64>,
    v: Vec<f64>,
    a: Vec<f64>,
    /// The displacement of the wet nodes at the start of the step.
    d_old: Vec<f64>,
    /// The displacement of all nodes at the start of the step and now.
    field_old: Vec<[f64; 3]>,
    field: Vec<[f64; 3]>,
    /// Total force of the flow (N).
    pub force: [f64; 3],
    /// The coupling of the last step.
    pub last: StepCoupling,
    counts: Counts,
    /// `[solver] outer_iterations` of the case.
    outer: usize,
}

impl Fsi {
    /// The structure of `case` on the mesh file `mesh`.
    pub fn build(case: &FlowCase, mesh: &Mesh, geo: &Geometry, t0: f64) -> Result<Self> {
        validate(case)?;
        let m = case.mesh_motion.clone().unwrap_or_default();
        let name = m.structure.clone().unwrap_or_default();
        let sec = section(case, &name)?;
        let structural = foehncraft_structure::case::Case::from_file(&sec.case)
            .map_err(|e| structure_error(&name, e))?;
        let mut faces = Vec::new();
        for b in &sec.boundaries {
            let Some(p) = mesh.boundary(b) else {
                return Err(config(
                    format!("[[structures]] {name}: the mesh has no boundary `{b}`"),
                    "structures.boundaries",
                ));
            };
            faces.extend(p.range());
        }
        let mut wet: Vec<usize> = faces
            .iter()
            .flat_map(|&f| mesh.face(f).iter().map(|&n| n as usize))
            .collect();
        wet.sort_unstable();
        wet.dedup();
        if wet.is_empty() {
            return Err(config(
                format!("[[structures]] {name}: its boundaries have no faces"),
                "structures.boundaries",
            ));
        }
        let index: std::collections::HashMap<usize, u32> = wet
            .iter()
            .enumerate()
            .map(|(i, &n)| (n, i as u32))
            .collect();
        let faces: Vec<(usize, Vec<u32>)> = faces
            .iter()
            .map(|&f| {
                (
                    f,
                    mesh.face(f).iter().map(|&n| index[&(n as usize)]).collect(),
                )
            })
            .collect();
        let place = faces.iter().enumerate().map(|(i, f)| (f.0, i)).collect();
        // the wall nodes where the structural case has them
        let mut points: Vec<[f64; 3]> = wet.iter().map(|&n| mesh.points[n]).collect();
        let size = foehncraft_structure::interface::extent(&points);
        let mut scale = 1.0;
        if crate::case::dimension(case) == 2 || sec.width.is_some() {
            let built = foehncraft_structure::case::build(&structural)
                .map_err(|e| structure_error(&name, e))?;
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for n in &built.model.nodes {
                lo = lo.min(n[2]);
                hi = hi.max(n[2]);
            }
            let across = hi - lo;
            let width = match sec.width {
                Some(w) => w,
                None if across > 0.0 => across,
                None => {
                    return Err(config(
                        format!(
                            "[[structures]] {name}: a 2D flow needs `width`, the width of the \
                             structure that the structural case models (m)"
                        ),
                        "structures.width",
                    ));
                }
            };
            let (a, b) = mesh.bounding_box();
            let depth = b[2] - a[2];
            scale = width / depth;
            // the two sides of the slice at the two Gauss points of the
            // width: a uniform load is then the consistent one of elements
            // up to quadratic shape functions
            let mid = 0.5 * (a[2] + b[2]);
            for p in &mut points {
                let side = if p[2] < mid { -1.0 } else { 1.0 };
                p[2] = 0.5 * (lo + hi) + side * across / 12f64.sqrt();
            }
        }
        let mut coupled = Coupled::new(
            &structural,
            &points,
            sec.reach,
            March {
                dynamic: sec.mode == Mode::Dynamic,
                rho_infinity: sec.rho_infinity,
            },
            t0,
        )
        .map_err(|e| structure_error(&name, e))?;
        let held = held_components(case, mesh, geo, &sec.boundaries);
        for (i, &n) in wet.iter().enumerate() {
            for (k, h) in held[n].iter().enumerate() {
                if *h {
                    coupled.interface.hold(i, k);
                }
            }
        }
        let rigid = m.rigid.unwrap_or(0.0);
        let follower = Follower::new(
            mesh,
            &wet,
            held,
            (rigid, m.stiffness.unwrap_or(STIFFNESS)),
            &m.pin,
            m.morphing.unwrap_or_default(),
        );
        let c = sec.coupling;
        let method = match c.method {
            CouplingMethod::IqnIls => Method::IqnIls,
            CouplingMethod::Aitken => Method::Aitken,
            CouplingMethod::Constant => Method::Constant,
        };
        let coupled_takes = coupled.takes_around() && method == Method::IqnIls;
        let n = 3 * wet.len();
        let np = mesh.points.len();
        let counts = Counts {
            points_max: vec![0.0; coupled.built.points.len()],
            ..Counts::default()
        };
        Ok(Self {
            name,
            coupled,
            follower,
            coupling: c,
            accelerator: Accelerator::new(method, c.relaxation, c.reuse, c.filter),
            learnt: coupled_takes.then(|| Learnt::new(c.reuse.max(1))),
            touched: false,
            folded: false,
            best: None,
            faces,
            place,
            wet,
            scale,
            release: sec.release.unwrap_or(f64::NEG_INFINITY),
            size,
            d: vec![0.0; n],
            v: vec![0.0; n],
            a: vec![0.0; n],
            d_old: vec![0.0; n],
            field_old: vec![[0.0; 3]; np],
            field: vec![[0.0; 3]; np],
            force: [0.0; 3],
            last: StepCoupling::default(),
            counts,
            outer: case.solver.outer_iterations,
        })
    }

    /// One line for the log.
    pub fn describe(&self) -> String {
        format!(
            "the nodes follow the structure `{}` moved by the flow (stage MS6): {} morphing, {} \
             wall nodes, {} nodes in the rigid zone; structure with {} free unknowns; {} \
             coupling, tolerance {:.0e}, at most {} passes per time step{}",
            self.name,
            self.follower.method().name(),
            self.wet.len(),
            self.follower.rigid_nodes(),
            self.coupled.free_unknowns(),
            self.accelerator.method.name(),
            self.coupling.tolerance,
            self.coupling.max_iterations,
            if self.outer == 1 {
                "; note: with [solver] outer_iterations = 1 the pressure on the moving walls \
                 lags the motion within the step, 2 or 3 give the added mass of the fluid more \
                 exactly"
            } else {
                ""
            }
        )
    }

    /// The largest number of passes of a step.
    pub fn max_passes(&self) -> usize {
        self.coupling.max_iterations
    }

    /// The nodes of the mesh file `base` moved with the structure.
    pub fn points(&mut self, base: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
        self.field = self.follower.follow(&self.d, &self.field_old)?;
        Ok(base
            .iter()
            .zip(&self.field)
            .map(|(x, u)| [x[0] + u[0], x[1] + u[1], x[2] + u[2]])
            .collect())
    }

    /// The mean of the node values `x` over the wet face `f`; `None` for a
    /// face that is not the structure's.
    fn face_mean(&self, f: usize, x: &[f64]) -> Option<[f64; 3]> {
        let (_, nodes) = &self.faces[*self.place.get(&f)?];
        let mut m = [0.0; 3];
        for &n in nodes {
            for (k, m) in m.iter_mut().enumerate() {
                *m += x[3 * n as usize + k] / nodes.len() as f64;
            }
        }
        Some(m)
    }

    /// The velocity of the wall face `f` (zero off the structure).
    pub fn velocity(&self, f: usize) -> [f64; 3] {
        self.face_mean(f, &self.v).unwrap_or([0.0; 3])
    }

    /// The acceleration of the wall face `f` (zero off the structure).
    pub fn acceleration(&self, f: usize) -> [f64; 3] {
        self.face_mean(f, &self.a).unwrap_or([0.0; 3])
    }

    /// The force of the flow `sol` on the wet nodes (N, three components
    /// per node, on the modelled width in 2D).
    fn node_forces(&self, sol: &crate::simplec::Solution, geo: &Geometry, ni: usize) -> Vec<f64> {
        let mut out = vec![0.0; 3 * self.wet.len()];
        for (f, nodes) in &self.faces {
            let (p, fv, _) = crate::case::wall_face_values(sol, geo, *f, ni);
            let s = geo.face_area[*f];
            for k in 0..3 {
                let share = self.scale * (p * s[k] + fv[k]) / nodes.len() as f64;
                for &n in nodes {
                    out[3 * n as usize + k] += share;
                }
            }
        }
        out
    }

    /// Starts the coupling of the step to `t1` (the mesh nodes are `points`
    /// now, `base` in the mesh file): the first guess of the wall's
    /// displacement. Lets the structure go when its time has come.
    pub fn begin(&mut self, t1: f64, base: &[[f64; 3]], points: &[[f64; 3]]) -> Result<Vec<f64>> {
        // (from the nodes, as a restart finds them: bit for bit the same)
        self.field_old = points
            .iter()
            .zip(base)
            .map(|(p, b)| [p[0] - b[0], p[1] - b[1], p[2] - b[2]])
            .collect();
        let before = std::mem::replace(&mut self.d_old, self.d.clone());
        self.touched = self.coupled.touching().contains(&true);
        self.best = None;
        let t0 = self.coupled.time();
        // (the release may lie anywhere in the step before)
        if !self.coupled.moving() && t0 >= self.release - 1e-9 * (t1 - t0) {
            self.coupled.release();
        }
        if !self.coupled.moving() {
            return Ok(self.d.clone());
        }
        let mut x = self.coupled.begin(t1);
        if self.touched && self.learnt.is_some() {
            // near a contact the acceleration of the last step says little
            // about this one: go on as in the last step
            x = Ok(self
                .d
                .iter()
                .zip(&before)
                .map(|(a, b)| 2.0 * a - b)
                .collect());
        }
        x.map_err(|e| structure_error(&self.name, e))
    }

    /// Puts the wall at the displacement `x` for the end of the step to
    /// `t1`; the mesh follows with the next move.
    pub fn put(&mut self, x: &[f64], t1: f64) {
        self.d = x.to_vec();
        if self.coupled.moving() {
            (self.v, self.a) = self.coupled.kinematics(x, t1);
        } else {
            self.v.fill(0.0);
            self.a.fill(0.0);
        }
    }

    /// The displacement of the wall at the start of the step.
    pub fn start(&self) -> &[f64] {
        &self.d_old
    }

    /// The structural half of pass number `pass` with the flow `sol` on the
    /// wall [`put`](Self::put) in place: `None` when the step is done, else
    /// the next displacement to try.
    pub fn pass(
        &mut self,
        pass: usize,
        t1: f64,
        flow: (&crate::simplec::Solution, &Geometry, usize),
    ) -> Result<Option<Vec<f64>>> {
        let f = self.node_forces(flow.0, flow.1, flow.2);
        self.force = [0.0; 3];
        for n in f.as_chunks::<3>().0 {
            for k in 0..3 {
                self.force[k] += n[k];
            }
        }
        if !self.coupled.moving() {
            self.coupled.hold(t1);
            self.last = StepCoupling {
                passes: 1,
                converged: true,
                ..StepCoupling::default()
            };
            return Ok(None);
        }
        let mut g = self
            .coupled
            .pass(t1, &f)
            .map_err(|e| structure_error(&self.name, e))?;
        // Where the structure touches a plane, its contact is solved with
        // what the flow is known to answer to the motion: a light structure
        // alone would hit nodes that it never reaches in the liquid.
        let mut around = LowRank::default();
        if let Some(l) = &mut self.learnt {
            l.see(&self.d, &f);
            self.touched |= self.coupled.touching_in_pass().contains(&true);
            if self.touched {
                around = l.model();
            }
        }
        if !around.is_empty() {
            g = self
                .coupled
                .pass_in(t1, &f, &self.d, &around)
                .map_err(|e| structure_error(&self.name, e))?;
        }
        let rms = |a: &[f64], b: &[f64]| -> f64 {
            let s: f64 = a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum();
            (s / self.wet.len() as f64).sqrt()
        };
        let r = rms(&g, &self.d);
        let step = rms(&g, &self.d_old);
        let floor = self.coupling.tolerance_absolute.unwrap_or(1e-9 * self.size);
        // (one pass: the explicit coupling has no tolerance to meet)
        let converged =
            r <= self.coupling.tolerance * step || r <= floor || self.coupling.max_iterations == 1;
        self.last = StepCoupling {
            passes: pass,
            residual: if step > 0.0 { r / step } else { 0.0 },
            distance: r,
            converged,
        };
        if !r.is_finite() || r > 1e3 * self.size {
            return Err(diag::err(
                Diagnostic::new(
                    diag::FSI_DIVERGED,
                    format!(
                        "[[structures]] {}: the coupling of flow and structure diverges in the \
                         step to t = {t1:.6e} s (pass {pass}: the wall is off by {r:.3e} m): \
                         take a smaller `relaxation` or a shorter time step",
                        self.name
                    ),
                )
                .key("structures.coupling"),
            ));
        }
        if converged || pass >= self.coupling.max_iterations {
            let touched = self.coupled.touching();
            self.coupled.accept();
            self.accelerator.finish();
            if let Some(l) = &mut self.learnt {
                l.finish();
            }
            if self.touched || self.coupled.touching() != touched {
                // another set of contacts: another structure
                self.accelerator.forget();
            }
            return Ok(None);
        }
        if around.is_empty() {
            return Ok(Some(self.accelerator.next(&self.d, &g)));
        }
        // the pass knows the flow's answer: its end is the next place to
        // try; after a worse pass, the best one again with what the worse
        // one taught
        match &self.best {
            Some((x, f, least)) if r >= *least => {
                let (x, f) = (x.clone(), f.clone());
                g = self
                    .coupled
                    .pass_in(t1, &f, &x, &around)
                    .map_err(|e| structure_error(&self.name, e))?;
            }
            _ => self.best = Some((self.d.clone(), f, r)),
        }
        Ok(Some(g))
    }

    /// Books the step that ended.
    pub fn book(&mut self) {
        self.counts.steps += 1;
        self.counts.passes += self.last.passes;
        self.counts.passes_max = self.counts.passes_max.max(self.last.passes);
        self.counts.unconverged += usize::from(!self.last.converged);
        for (m, p) in self
            .counts
            .points_max
            .iter_mut()
            .zip(self.coupled.named_points())
        {
            *m = m.max((p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt());
        }
    }

    /// Steps whose coupling did not reach the tolerance so far.
    pub fn unconverged(&self) -> usize {
        self.counts.unconverged
    }

    /// The CSV head of `structure_<name>.csv`.
    pub fn csv_head(&self) -> String {
        let mut h = String::from("step,time,passes,residual,force_x,force_y,force_z");
        for p in self.coupled.built.points.keys() {
            let _ = write!(h, ",ux_{p},uy_{p},uz_{p}");
        }
        for (c, ..) in self.coupled.contact_planes() {
            let _ = write!(h, ",contact_{c}");
        }
        h.push_str(",work_flow,work_loads,work_contact,kinetic,strain,damped,numerical");
        h
    }

    /// A row of `structure_<name>.csv`.
    pub fn csv_row(&self, step: usize) -> String {
        let f = self.force;
        let mut r = format!(
            "{step},{:e},{},{:e},{:e},{:e},{:e}",
            self.coupled.time(),
            self.last.passes,
            self.last.residual,
            f[0],
            f[1],
            f[2]
        );
        for u in self.coupled.named_points() {
            let _ = write!(r, ",{:e},{:e},{:e}", u[0], u[1], u[2]);
        }
        for (_, n, _) in self.coupled.contact_planes() {
            let _ = write!(r, ",{n:e}");
        }
        let e = self.coupled.energy();
        let _ = write!(
            r,
            ",{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
            e.flow,
            e.loads,
            e.contact,
            e.kinetic,
            e.strain,
            e.damped,
            e.numerical()
        );
        r
    }

    /// The summary of the run.
    pub fn summary(&self) -> StructureSummary {
        let names = || self.coupled.built.points.keys().cloned();
        let e = self.coupled.energy();
        StructureSummary {
            name: self.name.clone(),
            morphing: self.follower.method().name().into(),
            coupling: self.accelerator.method.name().into(),
            unknowns: self.coupled.free_unknowns(),
            wall_nodes: self.wet.len(),
            passes_mean: self.counts.passes as f64 / self.counts.steps.max(1) as f64,
            passes_max: self.counts.passes_max,
            unconverged_steps: self.counts.unconverged,
            points: names().zip(self.coupled.named_points()).collect(),
            points_max: names()
                .zip(self.counts.points_max.iter().copied())
                .collect(),
            force: self.force,
            energy: e,
            energy_numerical: e.numerical(),
        }
    }

    /// The state for a restart file.
    pub fn restart_bytes(&self) -> Vec<u8> {
        serde_json::to_vec(&Restart {
            name: self.name.clone(),
            saved: self.coupled.save(),
            d: self.d.clone(),
            before: self.d_old.clone(),
            force: self.force,
            columns: self.accelerator.kept().clone(),
            learnt: self
                .learnt
                .as_ref()
                .map(|l| l.kept().clone())
                .unwrap_or_default(),
            counts: self.counts.clone(),
        })
        .unwrap_or_default()
    }

    /// Takes the state of a restart file.
    pub fn restore(&mut self, bytes: &[u8]) -> Result<()> {
        let bad = |m: String| config(format!("restart file: {m}"), "run.restart");
        let r: Restart = serde_json::from_slice(bytes)
            .map_err(|e| bad(format!("it holds no state of a [[structures]] entry: {e}")))?;
        if r.name != self.name || r.d.len() != self.d.len() {
            return Err(bad(format!(
                "it holds the structure `{}` with {} wall nodes, the case has `{}` with {}",
                r.name,
                r.d.len() / 3,
                self.name,
                self.wet.len()
            )));
        }
        self.coupled
            .restore(r.saved)
            .map_err(|e| structure_error(&self.name, e))?;
        self.d_old = if r.before.len() == r.d.len() {
            r.before
        } else {
            r.d.clone()
        };
        self.d = r.d;
        self.force = r.force;
        self.accelerator.restore(r.columns);
        if let Some(l) = &mut self.learnt {
            l.restore(r.learnt);
        }
        self.counts = r.counts;
        self.field_old = vec![[0.0; 3]; self.field.len()];
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The benchmark of the mesh motion around a bending structure (graphics
    /// rule of the project): the reed of `fsi_reed_valve.toml`, 0.2 mm over
    /// its seat plate, bent as a cantilever under a tip load. Prints one
    /// `BENCH` line per method with the quality at 1 mm lift of the tip, the
    /// lift (in steps of 0.1 mm, up to 2 mm) at which a face folds, and the
    /// part of its height that is left to the flattest cell when the reed
    /// lies 0.1 mm lower, on its seat. With one stiffness everywhere the
    /// cells at the tip fold below 1 mm; the default keeps them past the
    /// 1 mm that the stop of the case allows, and in the closed gap it leaves
    /// every layer about its share, a half.
    #[test]
    fn mesh_motion_benchmark_of_a_bending_reed() {
        let dir =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
        let text = std::fs::read_to_string(dir.join("fsi_reed_valve.toml")).unwrap();
        let case = FlowCase::from_toml(&text, &dir).unwrap();
        let (mesh, geo, _) = crate::case::mesh_for(&case, None).unwrap();
        let walls = ["reed".to_string()];
        let held = held_components(&case, &mesh, &geo, &walls);
        let mut on = vec![false; mesh.points.len()];
        for p in mesh.boundaries.iter().filter(|p| p.name == "reed") {
            for f in p.range() {
                for &q in mesh.face(f) {
                    on[q as usize] = true;
                }
            }
        }
        let wet: Vec<usize> = (0..on.len()).filter(|&i| on[i]).collect();
        // the cantilever of length l: w = tip (3 s² − s³)/2, turned sections
        let (l, middle) = (0.03, 0.3e-3);
        let bent = |tip: f64| -> Vec<f64> {
            wet.iter()
                .flat_map(|&n| {
                    let x = mesh.points[n];
                    let s = x[0] / l;
                    let slope = tip * (6.0 * s - 3.0 * s * s) / (2.0 * l);
                    let w = tip * (3.0 * s * s - s * s * s) / 2.0;
                    [-(x[1] - middle) * slope, w, 0.0]
                })
                .collect()
        };
        // shut: the clamp holds, the rest lies flat on the seat
        let shut: Vec<f64> = wet
            .iter()
            .flat_map(|&n| {
                let s = (mesh.points[n][0] / l / 0.6).min(1.0);
                [0.0, -0.1e-3 * s * s * (3.0 - 2.0 * s), 0.0]
            })
            .collect();
        let none = vec![[0.0; 3]; on.len()];
        let mut folds = std::collections::BTreeMap::new();
        let mut left = 0.0;
        for (name, method, stiffness) in [
            ("harmonic-even", Morphing::Harmonic, 0.0),
            ("harmonic", Morphing::Harmonic, STIFFNESS),
            ("distance", Morphing::Distance, 0.0),
            ("idw", Morphing::Idw, 0.0),
        ] {
            let f = Follower::new(&mesh, &wet, held.clone(), (0.0, stiffness), &[], method);
            let t = std::time::Instant::now();
            let u = f.follow(&bent(1e-3), &none).unwrap();
            let seconds = t.elapsed().as_secs_f64();
            let q = crate::valve::displaced_quality(&mesh, &u);
            // (linear in the displacement of the wall)
            let at = (1..=20).map(|i| 0.1 * f64::from(i)).find(|&s| {
                let v: Vec<[f64; 3]> = u.iter().map(|u| u.map(|c| s * c)).collect();
                crate::valve::displaced_quality(&mesh, &v).folded_faces > 0
            });
            let u = f.follow(&shut, &none).unwrap();
            let closed = crate::valve::displaced_quality(&mesh, &u).volume_ratio;
            if name == "harmonic" {
                left = closed;
            }
            println!(
                "BENCH {name} ratio {:.4} nonorth {:.2} folded {} folds-at {} closed {closed:.3} \
                 seconds {seconds:.4}",
                q.volume_ratio,
                q.non_orthogonality,
                q.folded_faces,
                at.map_or("none".to_string(), |s| format!("{s:.1}mm"))
            );
            folds.insert(name, at.unwrap_or(f64::INFINITY));
        }
        assert!(folds["harmonic"] > 1.5, "{folds:?}");
        assert!(folds["harmonic-even"] < 1.0, "{folds:?}");
        assert!(left > 0.35, "{left}");
    }
}
