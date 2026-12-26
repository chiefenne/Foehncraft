//! Bodies that move the mesh (relief valve stage RV2): a body of
//! `[[bodies]]` (stage RV1, [`foehncraft_structure::body`]) moved by the
//! force of the flow, the mesh that follows it by morphing with a rigid
//! zone (stage MS1 of the moving solids plan, D286) and the sealing faces
//! of a closed valve (stage MS3, D287).
//!
//! ```toml
//! [[bodies]]
//! name = "relief_plate"
//! boundary = "plate"             # the wall faces that move with the body
//! axis = [0.0, 1.0, 0.0]
//! mass = 4.0                     # kg (per metre depth in 2D)
//! lift = [0.0, 0.05]             # seat, stop (m)
//! restitution = 0.3
//!
//! [[bodies.springs]]
//! name = "main"
//! type = "linear"
//! k = 2.0e5
//! preload = 1.5e4
//!
//! [mesh_motion]
//! body = "relief_plate"          # the body that moves the mesh
//! morphing = "harmonic"          # "harmonic" (default), "distance" or "idw"
//! rigid = 0.01                   # m: nodes this close to the body move with it
//!
//! [[mesh_motion.seal]]           # interior faces that are walls while the body is seated
//! lower = [1.2499, 1.250, -1.0]
//! upper = [1.2501, 1.251, 1.0]
//! ```
//!
//! # The body in the flow
//!
//! The body is the one of stage RV1, with its spring law, seat, stop,
//! impacts, latch and work ledger; the load of the flow is the force of
//! the fluid on the faces of its `boundary`,
//! F = Σ_f (p_f S_f + F_visc,f)·a, the pressure relative to the operating
//! pressure (a body whose surface is not closed in the mesh sees the
//! operating pressure on the side the mesh does not hold) plus the
//! viscous force of the wall faces, as the `force` monitor sums it. In a
//! 2D case the mass, the springs and the case loads of the body are per
//! metre of depth: the force on the one cell layer of the mesh is divided
//! by its depth.
//!
//! **Coupling.** Explicit and staggered: a time step first advances the
//! body from tⁿ to tⁿ⁺¹ under the force of the converged flow of tⁿ (with
//! the sub-steps and the event location of RV1), then moves the mesh to
//! the lift of tⁿ⁺¹ and solves the flow on it; the force of that flow
//! drives the next step. A body much heavier than the fluid it moves (a
//! plate in a gas) is stable that way; the added mass of the fluid is
//! estimated before the run (ρ π r² per depth for a plate of half-width
//! r in 2D, (8/3) ρ r³ for a disc in 3D) and a body lighter than it is
//! refused (MOV010), one lighter than three times it is warned about
//! (MOV011).
//!
//! # Morphing with a rigid zone (MS1)
//!
//! A body that translates along its axis a moves every node by
//! (x − x_mesh) w_n a, with x its lift, x_mesh the lift of the mesh file
//! (the seat) and w_n ∈ [0, 1] the weight of the node, computed once
//! before the run. Nodes of the body's faces and nodes within `rigid` of
//! them (and closer to the body than to a fixed boundary) take w = 1 and
//! move rigidly; nodes of the other boundaries take w = 0, but those of
//! symmetry planes, slip walls and wedges along a (the side planes of a
//! 2D case), which slide along them. A wall along a holds its nodes too:
//! sliding, the nodes of a short wall (the side of the vent under a plate)
//! would pass its fixed end and fold its faces. The other nodes take the
//! weight of the method:
//!
//! - `harmonic` (default): the discrete Laplace equation on the edges of the faces,
//!   Σ_j k_ij (w_i − w_j) = 0 with k_ij = 1/|x_i − x_j|, solved with a
//!   conjugate gradient method; short edges are stiff, so small cells keep
//!   their shape and the large ones take the stretch (harmonic coordinates
//!   of computer graphics, Joshi et al. 2007, on the mesh graph);
//! - `distance`: w = s(d_f / (d_f + d_b)) with d_b the distance to the
//!   rigid zone, d_f that to the fixed nodes and s the smoothstep 3s² −
//!   2s³ (explicit blending of the classical morphing tools);
//! - `idw`: inverse distance weighting of the body's and the fixed
//!   boundary nodes, w = Σ φ_i w_i / Σ φ_i with φ = 1/d³ (Witteveen & Bijl
//!   2009, there with the displacement itself);
//! - `column` (stage RV8), for a plate that lifts off a flat seat: every
//!   column of cells along a takes the lift evenly. With s the coordinate
//!   along a, s_0 the seat (the highest boundary under the body that faces
//!   it), s_1 the first boundary above it and b_0, b_1 the ends of the body,
//!   w = g(s) (1 − σ(r/R)): g rises linearly from 0 at s_0 to 1 at b_0 and
//!   falls to 0 from b_1 to s_1, r is the distance from the body across a,
//!   R the smallest r of a fixed node between s_0 and s_1, σ the smoothstep.
//!   All nodes move along a only, so a hexahedron with edges along a turns
//!   inside out only if such an edge vanishes; their length changes by the
//!   factor 1 + x dw/ds, at worst 1 − x/(s_1 − b_1): the lift can be nearly
//!   as large as the space above the body. The other methods give the cells
//!   at the body's edge most of the stretch and fold them much earlier.
//!
//! The space conservation law of stage MS0 holds for every method (the
//! swept volumes come from the node positions), and a cell that turns
//! inside out stops the run (MOV002). `foehn flow` writes the weights as
//! the node field of the start, and the gallery entry compares the first
//! three on the relief valve mesh at full lift.
//!
//! # Sealing faces (MS3)
//!
//! The mesh keeps a minimum gap between the body and its seat (the mesh of
//! the closed valve is made with it); the interior faces inside the box of
//! `[mesh_motion.seal]` (in the coordinates of the mesh file) are walls
//! while the body rests on its seat: their mass flux and their
//! pressure-correction coefficient are zero, so no mass passes them, to
//! round-off; the shock flux of the hybrid form leaves them out; the
//! least-squares gradients of the cells on both sides leave out the cell
//! across them (as at a wall, where the pressure has a zero normal
//! gradient), so the pressure difference across the seal drives no
//! velocity in the gap. When the body lifts off the faces are interior
//! faces again. Heat still conducts across them (a film of the gas). The
//! pressure on the body's seat area is the one of its side of the seal,
//! so the opening force is right.
//!
//! # Limits (RV2)
//!
//! One body that translates (a hinged body moves the mesh later), on one
//! rank; morphing only (cell layering for long lifts is stage MS1b); the
//! restart file holds the body's state.
//!
//! # On a GPU (stage RV2g, hybrid)
//!
//! With `[run] backend = "cuda"` or `"hip"` the flow of every step runs on
//! the device; the body, the morphing or the smoother of the block grid,
//! the geometry of the moved mesh and the discretisation built on it stay
//! on the host and go up once a step with the solver rebuilt on the moved
//! mesh (as for every deforming mesh, stage MS0). The seal is the same on
//! both: the least-squares and Gauss weights of the closed faces are part
//! of the discretisation that goes up, and the pressure-correction
//! coefficients and predicted fluxes of those faces are zeroed in the
//! device buffers each outer iteration. The force on the body comes from
//! the solution of the step brought back to the host. The CPU sums
//! exactly and the GPU keeps its block sums, so the two runs agree to
//! rounding; `tools/check/motion_gpu.py` compares them. The time of the
//! host part is `transient.mesh_motion.host_seconds` in `flow.json`.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::expr::{self, Env, Vars};
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_fv::disc::{Discretisation, Soa3};
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_structure::body::spring::ForceFn;
use foehncraft_structure::body::{Body, BodySection, Event, Mode};
use serde::{Deserialize, Serialize};
use std::cell::Cell;
use std::sync::Arc;

/// `[mesh_motion] morphing`: how the nodes between a body and the fixed
/// boundaries follow the body (RV2, MS1).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Morphing {
    /// The discrete Laplace equation on the edges, edge weights 1/length.
    #[default]
    Harmonic,
    /// Smoothstep of the ratio of the distances to the fixed nodes and to
    /// the body.
    Distance,
    /// Inverse distance weighting of the boundary nodes (exponent 3).
    Idw,
    /// Every column of cells along the axis takes the lift evenly, for a
    /// plate that lifts off a flat seat far enough to fold the others.
    Column,
}

impl Morphing {
    /// The name in case files.
    pub fn name(self) -> &'static str {
        match self {
            Self::Harmonic => "harmonic",
            Self::Distance => "distance",
            Self::Idw => "idw",
            Self::Column => "column",
        }
    }

    /// All methods, for the benchmark.
    pub const ALL: [Morphing; 4] = [Self::Harmonic, Self::Distance, Self::Idw, Self::Column];
}

/// `[mesh_motion.seal]`: the interior faces that are walls while the body
/// rests on its seat (stage MS3): those whose centroid in the mesh file
/// lies in the box `lower`..`upper` (m).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SealSection {
    /// Lower corner of the box (m).
    pub lower: [f64; 3],
    /// Upper corner of the box (m).
    pub upper: [f64; 3],
}

/// `[[mesh_motion.pin]]`: the nodes whose coordinates in the mesh file lie
/// in the box `lower`..`upper` (m) never move: their morphing weight is 0
/// and they count as fixed for the rigid zone. A box across the vent plane
/// makes the thin layers of a gap stretch evenly over the vent as well.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PinSection {
    /// Lower corner of the box (m).
    pub lower: [f64; 3],
    /// Upper corner of the box (m).
    pub upper: [f64; 3],
}

fn config(msg: impl Into<String>, key: &str) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::MOTION_BODY, msg.into()).key(key))
}

/// The expressions of a body in a flow case: `x` is the lift, `v` the
/// velocity, `t` the time, with the case's constants and tables (as in
/// `body.run`).
fn compiler(env: &Env) -> impl Fn(&str, &str) -> Result<ForceFn, foehncraft_structure::Error> + '_ {
    let env = env.with_fields(vec!["v".into()]);
    move |key: &str, src: &str| {
        let p = expr::compile(src, &env, Vars::X.with(Vars::T).with(Vars::FIELDS), key).map_err(
            |e| {
                foehncraft_structure::Error::new(
                    foehncraft_structure::codes::BODY,
                    format!("{key}: {e:#}"),
                )
            },
        )?;
        let p = Arc::new(p);
        let f: ForceFn = Arc::new(move |x, v, t| p.eval_vars(&[x, 0.0, 0.0, t, v]));
        Ok(f)
    }
}

/// The body section of `case` that `[mesh_motion] body` names.
fn section<'a>(case: &'a FlowCase, name: &str) -> Result<&'a BodySection> {
    case.bodies.iter().find(|b| b.name == name).ok_or_else(|| {
        let have: Vec<&str> = case.bodies.iter().map(|b| b.name.as_str()).collect();
        config(
            format!(
                "[mesh_motion] body = \"{name}\": the case has no [[bodies]] entry of that name \
                 (it has {have:?})"
            ),
            "mesh_motion.body",
        )
    })
}

/// Checks the bodies of a flow case before the run (MOV010).
pub fn validate(case: &FlowCase) -> Result<()> {
    let body = case.mesh_motion.as_ref().and_then(|m| m.body.as_deref());
    let Some(name) = body else {
        if !case.bodies.is_empty() {
            return Err(config(
                "[[bodies]] in a flow case move the mesh: name the body in [mesh_motion] body \
                 (relief valve stage RV2; `foehn body run` runs bodies without flow)",
                "bodies",
            ));
        }
        if case.mesh_motion.as_ref().is_some_and(|m| {
            !m.seal.is_empty()
                || (m.structure.is_none()
                    && (m.morphing.is_some() || m.rigid.is_some() || !m.pin.is_empty()))
                || (m.structure.is_none() && m.stiffness.is_some())
                || m.grid.is_some()
                || m.smooth_lift.is_some()
                || m.slide.is_some()
        }) {
            return Err(config(
                "[mesh_motion]: `morphing`, `rigid` and `pin` go with `body` or `structure`, \
                 `stiffness` with `structure`, `seal`, `grid`, `smooth_lift` and `slide` with \
                 `body`",
                "mesh_motion",
            ));
        }
        return Ok(());
    };
    if case
        .mesh_motion
        .as_ref()
        .is_some_and(|m| m.stiffness.is_some())
    {
        return Err(config(
            "[mesh_motion]: `stiffness` goes with `structure`",
            "mesh_motion.stiffness",
        ));
    }
    if case.bodies.len() != 1 {
        return Err(config(
            format!(
                "[[bodies]]: a flow case has one body that moves the mesh in this version (stage \
                 RV2), it has {}",
                case.bodies.len()
            ),
            "bodies",
        ));
    }
    let sec = section(case, name)?;
    if sec.motion.as_deref().is_some_and(|m| m != "translation") {
        return Err(config(
            format!(
                "[[bodies]] {name}: a hinged body (motion = \"rotation\") does not move the mesh \
                 yet; a body that translates does (stage RV2)"
            ),
            "bodies.motion",
        ));
    }
    if sec.load.is_some() && sec.boundary.is_none() {
        return Err(config(
            format!("[[bodies]] {name}: a body in the flow needs `boundary`"),
            "bodies.boundary",
        ));
    }
    let Some(b) = &sec.boundary else {
        return Err(config(
            format!("[[bodies]] {name}: a body that moves the mesh needs `boundary`, its wall"),
            "bodies.boundary",
        ));
    };
    if !matches!(
        case.boundary.get(b),
        Some(crate::bc::BoundaryCondition::Wall { .. })
    ) {
        return Err(config(
            format!("[[bodies]] {name}: boundary `{b}` must be a wall of the case"),
            "bodies.boundary",
        ));
    }
    if let Some(r) = case.mesh_motion.as_ref().and_then(|m| m.rigid)
        && !(r.is_finite() && r >= 0.0)
    {
        return Err(config(
            format!("[mesh_motion] rigid = {r}: a distance of zero or more (m)"),
            "mesh_motion.rigid",
        ));
    }
    if case.mesh_motion.as_ref().is_some_and(|m| {
        m.seal.iter().any(|s| {
            (0..3).any(|k| {
                !matches!(
                    s.lower[k].partial_cmp(&s.upper[k]),
                    Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
                )
            })
        })
    }) {
        return Err(config(
            "[mesh_motion.seal]: `lower` must not lie above `upper` in any direction",
            "mesh_motion.seal",
        ));
    }
    if case.mesh_motion.as_ref().is_some_and(|m| {
        m.pin.iter().any(|s| {
            (0..3).any(|k| {
                !matches!(
                    s.lower[k].partial_cmp(&s.upper[k]),
                    Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
                )
            })
        })
    }) {
        return Err(config(
            "[mesh_motion.pin]: `lower` must not lie above `upper` in any direction",
            "mesh_motion.pin",
        ));
    }
    if let Some(m) = &case.mesh_motion {
        let block = m.grid == Some(crate::valve_block::GridMotion::Block);
        if block {
            if case.mesh.block.is_none() {
                return Err(config(
                    "[mesh_motion] grid = \"block\" moves the block grid of [mesh.block]: the \
                     case needs a [mesh.block] table",
                    "mesh_motion.grid",
                ));
            }
            if m.morphing.is_some() || m.rigid.is_some() || !m.pin.is_empty() {
                return Err(config(
                    "[mesh_motion] grid = \"block\": `morphing`, `rigid` and `pin` belong to the \
                     morphing grid; the block grid follows the plate by its topology",
                    "mesh_motion.grid",
                ));
            }
            if let Some(l) = m.smooth_lift
                && !(l.is_finite() && l >= 0.0)
            {
                return Err(config(
                    format!("[mesh_motion] smooth_lift = {l}: a lift of zero or more (m)"),
                    "mesh_motion.smooth_lift",
                ));
            }
        } else if m.smooth_lift.is_some() || m.slide.is_some() {
            return Err(config(
                "[mesh_motion]: `smooth_lift` and `slide` go with grid = \"block\"",
                "mesh_motion.grid",
            ));
        }
    }
    if case.run.rank_count > 1 {
        return Err(config(
            "[mesh_motion] body: a body that moves the mesh runs on one rank in this version \
             (stage RV2)",
            "run.rank_count",
        ));
    }
    // the Gauss pressure gradient leaves the faces of a closed seal out as
    // the least squares do (`simplec::gauss_weights_sealed`)
    // the expressions of the body compile
    let env = case.env()?;
    let comp = compiler(&env);
    Body::build(sec, &comp).map_err(body_error)?;
    Ok(())
}

fn body_error(e: foehncraft_structure::Error) -> anyhow::Error {
    let code = diag::info(e.code).map_or(diag::GENERAL, |c| c.code);
    diag::err(Diagnostic::new(code, e.message))
}

/// The role of a node in the morphing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    /// Moves with the body (its faces and the rigid zone).
    Body,
    /// Stays (a boundary that would sweep a volume).
    Fixed,
    /// Takes the weight of the method.
    Free,
}

/// What the morphing weights are made of: the roles of the nodes and the
/// distances to the body and to the fixed nodes.
struct Roles {
    role: Vec<Role>,
    /// Distance to the nearest node of the body's faces.
    d_body: Vec<f64>,
    /// Distance to the nearest fixed node.
    d_fixed: Vec<f64>,
    /// The nodes of the body's faces and the fixed nodes.
    body_nodes: Vec<usize>,
    fixed_nodes: Vec<usize>,
}

/// The faces of the boundary `name` of `mesh`.
fn boundary_faces(mesh: &Mesh, name: &str) -> Option<Vec<usize>> {
    mesh.boundary(name).map(|b| b.range().collect())
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// The smallest distance of every node to the nodes `to` (∞ without any).
fn distances(points: &[[f64; 3]], to: &[usize]) -> Vec<f64> {
    use rayon::prelude::*;
    points
        .par_iter()
        .map(|&x| {
            to.iter()
                .map(|&j| dist(x, points[j]))
                .fold(f64::INFINITY, f64::min)
        })
        .collect()
}

fn roles(
    mesh: &Mesh,
    geo: &Geometry,
    body_faces: &[usize],
    axis: [f64; 3],
    rigid: f64,
    slide: &[String],
    pins: &[PinSection],
) -> Roles {
    let np = mesh.points.len();
    let mut on_body = vec![false; np];
    for &f in body_faces {
        for &n in mesh.face(f) {
            on_body[n as usize] = true;
        }
    }
    let is_body: std::collections::HashSet<usize> = body_faces.iter().copied().collect();
    // the nodes of every boundary other than the body hold still, but
    // those of the symmetry-like planes along the axis (the side planes of
    // a 2D case): they slide. A wall along the axis holds its nodes too:
    // sliding, the nodes of a short wall (the side of a vent) would pass
    // its fixed end and fold its faces.
    let mut fixed = vec![false; np];
    for p in &mesh.boundaries {
        let slides = slide.contains(&p.name);
        for f in p.range() {
            if is_body.contains(&f) {
                continue;
            }
            if slides {
                let (n, _) = geo.normal_area(f);
                let along = (n[0] * axis[0] + n[1] * axis[1] + n[2] * axis[2]).abs();
                if along <= 1e-6 {
                    continue;
                }
            }
            for &q in mesh.face(f) {
                fixed[q as usize] = true;
            }
        }
    }
    for (i, x) in mesh.points.iter().enumerate() {
        if !on_body[i]
            && pins
                .iter()
                .any(|p| (0..3).all(|k| x[k] >= p.lower[k] && x[k] <= p.upper[k]))
        {
            fixed[i] = true;
        }
    }
    let body_nodes: Vec<usize> = (0..np).filter(|&i| on_body[i]).collect();
    let fixed_nodes: Vec<usize> = (0..np).filter(|&i| fixed[i] && !on_body[i]).collect();
    let d_body = distances(&mesh.points, &body_nodes);
    let d_fixed = distances(&mesh.points, &fixed_nodes);
    let role = (0..np)
        .map(|i| {
            if on_body[i] {
                Role::Body
            } else if fixed[i] {
                Role::Fixed
            } else if d_body[i] <= rigid && d_body[i] < d_fixed[i] {
                Role::Body
            } else {
                Role::Free
            }
        })
        .collect();
    Roles {
        role,
        d_body,
        d_fixed,
        body_nodes,
        fixed_nodes,
    }
}

pub(crate) fn smoothstep(s: f64) -> f64 {
    let s = s.clamp(0.0, 1.0);
    s * s * (3.0 - 2.0 * s)
}

/// The edges of the faces of `mesh` (each once, i < j).
pub(crate) fn edges(mesh: &Mesh) -> Vec<(usize, usize)> {
    let mut e: Vec<(usize, usize)> = Vec::new();
    for f in 0..mesh.n_faces() {
        let nodes = mesh.face(f);
        let k = nodes.len();
        for i in 0..k {
            let (a, b) = (nodes[i] as usize, nodes[(i + 1) % k] as usize);
            e.push((a.min(b), a.max(b)));
        }
    }
    e.sort_unstable();
    e.dedup();
    e
}

/// The harmonic weights: Σ_j k_ij (w_i − w_j) = 0 at the free nodes, with
/// k_ij = 1/|x_i − x_j|, by a Jacobi-preconditioned conjugate gradient
/// method (the matrix of the free nodes is symmetric positive definite
/// when every free node is connected to a body or a fixed node).
fn harmonic(mesh: &Mesh, role: &[Role], start: &[f64]) -> Result<Vec<f64>> {
    let np = mesh.points.len();
    let e = edges(mesh);
    let k: Vec<f64> = e
        .iter()
        .map(|&(a, b)| 1.0 / dist(mesh.points[a], mesh.points[b]).max(f64::MIN_POSITIVE))
        .collect();
    let free: Vec<bool> = role.iter().map(|r| *r == Role::Free).collect();
    let mut w: Vec<f64> = start.to_vec();
    let mut diag = vec![0.0; np];
    for (&(a, b), &kk) in e.iter().zip(&k) {
        diag[a] += kk;
        diag[b] += kk;
    }
    // A x on the free nodes (the others held)
    let apply = |x: &[f64], out: &mut [f64]| {
        for (i, o) in out.iter_mut().enumerate() {
            *o = if free[i] { diag[i] * x[i] } else { 0.0 };
        }
        for (&(a, b), &kk) in e.iter().zip(&k) {
            if free[a] && free[b] {
                out[a] -= kk * x[b];
                out[b] -= kk * x[a];
            }
        }
    };
    // b = Σ k_ij w_j over the held neighbours
    let mut rhs = vec![0.0; np];
    for (&(a, b), &kk) in e.iter().zip(&k) {
        if free[a] && !free[b] {
            rhs[a] += kk * w[b];
        }
        if free[b] && !free[a] {
            rhs[b] += kk * w[a];
        }
    }
    let mut ax = vec![0.0; np];
    apply(&w, &mut ax);
    let mut r: Vec<f64> = (0..np)
        .map(|i| if free[i] { rhs[i] - ax[i] } else { 0.0 })
        .collect();
    let norm0 = rhs
        .iter()
        .zip(&free)
        .filter(|(_, f)| **f)
        .map(|(v, _)| v * v)
        .exact_sum()
        .sqrt()
        .max(f64::MIN_POSITIVE);
    let precond = |r: &[f64]| -> Vec<f64> {
        r.iter()
            .zip(&diag)
            .zip(&free)
            .map(|((v, d), f)| if *f && *d > 0.0 { v / d } else { 0.0 })
            .collect()
    };
    let mut z = precond(&r);
    let mut p = z.clone();
    let mut rz: f64 = r.iter().zip(&z).map(|(a, b)| a * b).exact_sum();
    let mut ap = vec![0.0; np];
    for _ in 0..20 * np.max(100) {
        let rn = r.iter().map(|v| v * v).exact_sum().sqrt();
        if rn <= 1e-12 * norm0 {
            break;
        }
        apply(&p, &mut ap);
        let pap: f64 = p.iter().zip(&ap).map(|(a, b)| a * b).exact_sum();
        if pap.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
            anyhow::bail!(
                "[mesh_motion] morphing: a part of the mesh touches neither the \
                 body nor a fixed boundary"
            );
        }
        let alpha = rz / pap;
        for i in 0..np {
            w[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        z = precond(&r);
        let rz_new: f64 = r.iter().zip(&z).map(|(a, b)| a * b).exact_sum();
        let beta = rz_new / rz;
        rz = rz_new;
        for i in 0..np {
            p[i] = z[i] + beta * p[i];
        }
    }
    Ok(w.into_iter().map(|v| v.clamp(0.0, 1.0)).collect())
}

/// The weights of `column`: see the module's header.
fn column(
    mesh: &Mesh,
    geo: &Geometry,
    body_faces: &[usize],
    axis: [f64; 3],
    r: &Roles,
) -> Result<Vec<f64>> {
    use rayon::prelude::*;
    let along = |x: [f64; 3]| x[0] * axis[0] + x[1] * axis[1] + x[2] * axis[2];
    let (mut b0, mut b1) = (f64::INFINITY, f64::NEG_INFINITY);
    for &i in &r.body_nodes {
        let s = along(mesh.points[i]);
        (b0, b1) = (b0.min(s), b1.max(s));
    }
    // the seat and the ceiling: the boundary faces across the axis next to
    // the body
    let is_body: std::collections::HashSet<usize> = body_faces.iter().copied().collect();
    let tol = 1e-9 * (b1 - b0).max(f64::MIN_POSITIVE);
    let (mut s0, mut s1) = (f64::NEG_INFINITY, f64::INFINITY);
    for f in mesh.n_interior_faces()..mesh.n_faces() {
        if is_body.contains(&f) || along(geo.normal_area(f).0).abs() < 0.9 {
            continue;
        }
        let s = along(geo.face_centroid[f]);
        if s < b0 - tol {
            s0 = s0.max(s);
        } else if s > b1 + tol {
            s1 = s1.min(s);
        }
    }
    if s0.is_infinite() || s1.is_infinite() {
        anyhow::bail!(
            "[mesh_motion] morphing = \"column\" needs a boundary across the axis on both sides \
             of the body: the seat below it and the end of the domain above it"
        );
    }
    // the distance from the body across the axis
    let across = |x: [f64; 3]| {
        let s = along(x);
        [x[0] - s * axis[0], x[1] - s * axis[1], x[2] - s * axis[2]]
    };
    let foot: Vec<[f64; 3]> = r
        .body_nodes
        .iter()
        .map(|&i| across(mesh.points[i]))
        .collect();
    let far: Vec<f64> = mesh
        .points
        .par_iter()
        .map(|&x| {
            let s = along(x);
            if s <= s0 || s >= s1 {
                return f64::INFINITY; // stays whatever its distance
            }
            let x = across(x);
            foot.iter()
                .map(|&y| dist(x, y))
                .fold(f64::INFINITY, f64::min)
        })
        .collect();
    let reach = r
        .fixed_nodes
        .iter()
        .map(|&i| far[i])
        .fold(f64::INFINITY, f64::min);
    if reach <= tol {
        anyhow::bail!(
            "[mesh_motion] morphing = \"column\": a boundary or a pin that holds its nodes stands \
             between the seat and the end of the domain within the outline of the body"
        );
    }
    Ok((0..mesh.points.len())
        .map(|i| match r.role[i] {
            Role::Body => 1.0,
            Role::Fixed => 0.0,
            Role::Free if far[i].is_infinite() => 0.0,
            Role::Free => {
                let s = along(mesh.points[i]);
                let g = if s < b0 {
                    (s - s0) / (b0 - s0)
                } else if s > b1 {
                    (s1 - s) / (s1 - b1)
                } else {
                    1.0
                };
                g * (1.0 - smoothstep(far[i] / reach))
            }
        })
        .collect())
}

/// The morphing weight of every node of `mesh` (stage MS1): 1 on the body
/// and in its rigid zone, 0 on the boundaries that must not move along
/// `axis`, the method's weight elsewhere.
#[allow(clippy::too_many_arguments)]
pub fn weights(
    mesh: &Mesh,
    geo: &Geometry,
    body_faces: &[usize],
    axis: [f64; 3],
    rigid: f64,
    slide: &[String],
    pins: &[PinSection],
    method: Morphing,
) -> Result<Vec<f64>> {
    let r = roles(mesh, geo, body_faces, axis, rigid, slide, pins);
    let np = mesh.points.len();
    let start: Vec<f64> = r
        .role
        .iter()
        .map(|x| if *x == Role::Body { 1.0 } else { 0.0 })
        .collect();
    let w = match method {
        Morphing::Harmonic => harmonic(mesh, &r.role, &start)?,
        Morphing::Column => column(mesh, geo, body_faces, axis, &r)?,
        Morphing::Distance => (0..np)
            .map(|i| match r.role[i] {
                Role::Body => 1.0,
                Role::Fixed => 0.0,
                Role::Free => {
                    let db = (r.d_body[i] - rigid).max(0.0);
                    let df = r.d_fixed[i];
                    if df.is_infinite() {
                        1.0
                    } else {
                        smoothstep(df / (df + db).max(f64::MIN_POSITIVE))
                    }
                }
            })
            .collect(),
        Morphing::Idw => {
            use rayon::prelude::*;
            let pts = &mesh.points;
            let src: Vec<(usize, f64)> = r
                .body_nodes
                .iter()
                .map(|&i| (i, 1.0))
                .chain(r.fixed_nodes.iter().map(|&i| (i, 0.0)))
                .collect();
            (0..np)
                .into_par_iter()
                .map(|i| match r.role[i] {
                    Role::Body => 1.0,
                    Role::Fixed => 0.0,
                    Role::Free => {
                        let (mut num, mut den) = (0.0, 0.0);
                        for &(j, wj) in &src {
                            let d = dist(pts[i], pts[j]).max(f64::MIN_POSITIVE);
                            let phi = 1.0 / (d * d * d);
                            num += phi * wj;
                            den += phi;
                        }
                        if den > 0.0 { num / den } else { 0.0 }
                    }
                })
                .collect()
        }
    };
    Ok(w)
}

/// Drops the entries of the faces `faces` from the least-squares weights
/// `lsq` of their two cells and corrects the other entries of those cells
/// to the least-squares fit without them (Sherman–Morrison): with W_j the
/// weight of the dropped entry and d_j its stencil vector, every other
/// entry becomes W_i + W_j (d_j·W_i)/(1 − d_j·W_j). The cell across a
/// sealed face then enters neither gradient, as at a wall.
pub fn drop_from_least_squares(
    disc: &Discretisation,
    lsq: &mut Soa3,
    faces: &[usize],
) -> Result<()> {
    let xc = &disc.cell_centroid;
    let at = |c: usize| [xc.x[c], xc.y[c], xc.z[c]];
    for &f in faces {
        let (o, n) = (disc.owner[f] as usize, disc.neighbour[f] as usize);
        for (c, other) in [(o, n), (n, o)] {
            if c >= disc.n_cells {
                continue;
            }
            let (lo, hi) = (disc.cell_ptr[c] as usize, disc.cell_ptr[c + 1] as usize);
            let Some(j) =
                (lo..hi).find(|&e| foehncraft_kernels::unpack_face(disc.cell_faces[e]).0 == f)
            else {
                anyhow::bail!("seal face {f} is not a face of cell {c}");
            };
            let wj = [lsq.x[j], lsq.y[j], lsq.z[j]];
            let (a, b) = (at(other), at(c));
            let dj = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
            let beta = dj[0] * wj[0] + dj[1] * wj[1] + dj[2] * wj[2];
            if (1.0 - beta).abs() < 1e-9 {
                return Err(config(
                    format!(
                        "[mesh_motion.seal]: cell {c} has no gradient without the cell across \
                         seal face {f} (its other faces span no space): give the gap more cells \
                         along the seal"
                    ),
                    "mesh_motion.seal",
                ));
            }
            for e in lo..hi {
                if e == j {
                    continue;
                }
                let wi = [lsq.x[e], lsq.y[e], lsq.z[e]];
                let s = (dj[0] * wi[0] + dj[1] * wi[1] + dj[2] * wi[2]) / (1.0 - beta);
                lsq.x[e] = wi[0] + wj[0] * s;
                lsq.y[e] = wi[1] + wj[1] * s;
                lsq.z[e] = wi[2] + wj[2] * s;
            }
            lsq.x[j] = 0.0;
            lsq.y[j] = 0.0;
            lsq.z[j] = 0.0;
        }
    }
    Ok(())
}

/// The boundaries of `case` whose nodes slide along the body's axis:
/// the symmetry-like planes (symmetry, slip walls, wedges).
pub fn slide_boundaries(case: &FlowCase) -> Vec<String> {
    case.boundary
        .iter()
        .filter(|(_, b)| b.is_symmetry_like())
        .map(|(n, _)| n.clone())
        .collect()
}

/// A body that moves the mesh (stage RV2).
pub struct Driven {
    /// The body (stage RV1).
    pub body: Body,
    /// Its axis (unit).
    pub axis: [f64; 3],
    /// The lift of the mesh file (the seat).
    lift0: f64,
    /// The morphing weight per node.
    pub weight: Vec<f64>,
    /// The method.
    pub method: Morphing,
    /// The boundary faces of the body.
    pub faces: Vec<usize>,
    /// The interior faces of the seal (empty without one).
    seal: Vec<usize>,
    /// The factor from the force on the mesh to the force on the body: 1
    /// in 3D, 1/depth in 2D (the body is per metre of depth).
    pub per_depth: f64,
    /// The force of the flow on the body that drives the next step (N, per
    /// metre of depth in 2D).
    pub force: Cell<f64>,
    /// The body's events of the run.
    pub events: Vec<Event>,
    /// The largest lift of the run.
    pub lift_max: f64,
    /// The estimated added mass of the fluid (kg, per metre in 2D).
    pub added_mass: f64,
    /// The block grid that follows the body (`[mesh_motion] grid =
    /// "block"`); without it the nodes follow by `weight`.
    pub block: Option<crate::valve_block::BlockMotion>,
}

/// What `result.json` reports of a body that moved the mesh.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct DrivenSummary {
    /// The body's name.
    pub name: String,
    /// Morphing method.
    pub morphing: String,
    /// Lift at the end (m).
    pub lift: f64,
    /// Largest lift (m).
    pub lift_max: f64,
    /// Velocity at the end (m/s).
    pub velocity: f64,
    /// Flow force at the end (N; per metre in 2D).
    pub force: f64,
    /// How the body is held at the end.
    pub mode: String,
    /// Impacts on seat and stop.
    pub impacts: u64,
    /// The events (lift-off, impacts, ...): time, kind, lift.
    pub events: Vec<(f64, String, f64)>,
    /// The closure of the body's work ledger at the end (J).
    pub ledger_defect: f64,
    /// Interior faces of the seal.
    pub seal_faces: usize,
    /// The block grid (`[mesh_motion] grid = "block"`): its smoothings and
    /// quality.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub block: Option<crate::valve_block::BlockSummary>,
}

impl Driven {
    /// The body of `case` on the mesh file `mesh` with its walls.
    pub fn build(case: &FlowCase, mesh: &Mesh, geo: &Geometry, t0: f64) -> Result<Self> {
        validate(case)?;
        let m = case.mesh_motion.as_ref().expect("validated");
        let name = m.body.as_deref().expect("validated");
        let sec = section(case, name)?;
        let env = case.env()?;
        let comp = compiler(&env);
        let mut body = Body::build(sec, &comp).map_err(body_error)?;
        body.state.time = t0;
        let bname = sec.boundary.as_deref().expect("validated");
        let faces = boundary_faces(mesh, bname).ok_or_else(|| {
            config(
                format!("[[bodies]] {name}: the mesh has no boundary `{bname}`"),
                "bodies.boundary",
            )
        })?;
        if faces.is_empty() {
            return Err(config(
                format!("[[bodies]] {name}: boundary `{bname}` has no faces"),
                "bodies.boundary",
            ));
        }
        let axis = body.axis;
        let method = m.morphing.unwrap_or_default();
        let rigid = m.rigid.unwrap_or(0.0);
        let block = if m.grid == Some(crate::valve_block::GridMotion::Block) {
            Some(crate::valve_block::BlockMotion::build(case, mesh)?)
        } else {
            None
        };
        let weight = if block.is_some() {
            // the nodes of the body move with it, the block grid moves the rest
            let mut w = vec![0.0; mesh.points.len()];
            for &f in &faces {
                for &n in mesh.face(f) {
                    w[n as usize] = 1.0;
                }
            }
            w
        } else {
            weights(
                mesh,
                geo,
                &faces,
                axis,
                rigid,
                &slide_boundaries(case),
                &m.pin,
                method,
            )?
        };
        let ni = mesh.n_interior_faces();
        let mut seal = Vec::new();
        for (i, s) in m.seal.iter().enumerate() {
            let inside = |x: [f64; 3]| (0..3).all(|k| x[k] >= s.lower[k] && x[k] <= s.upper[k]);
            let before = seal.len();
            seal.extend((0..ni).filter(|&f| inside(geo.face_centroid[f])));
            if seal.len() == before {
                return Err(config(
                    format!(
                        "[[mesh_motion.seal]] {i}: no interior face has its centroid in the box"
                    ),
                    "mesh_motion.seal",
                ));
            }
        }
        seal.sort_unstable();
        seal.dedup();
        let (lo, hi) = mesh.bounding_box();
        let per_depth = if crate::case::dimension(case) == 2 {
            1.0 / (hi[2] - lo[2])
        } else {
            1.0
        };
        // the added mass of the fluid: the area of the body seen along its
        // axis (both sides) and the reference density
        let projected: f64 = faces
            .iter()
            .map(|&f| {
                let s = geo.face_area[f];
                (s[0] * axis[0] + s[1] * axis[1] + s[2] * axis[2]).abs()
            })
            .exact_sum()
            * 0.5;
        let rho = crate::case::physics(case)?.rho;
        let added_mass = if crate::case::dimension(case) == 2 {
            let r = 0.5 * projected * per_depth;
            rho * std::f64::consts::PI * r * r
        } else {
            let r = (projected / std::f64::consts::PI).sqrt();
            8.0 / 3.0 * rho * r * r * r
        };
        if added_mass > body.inertia {
            return Err(diag::err(
                Diagnostic::new(
                    diag::MOTION_BODY,
                    format!(
                        "[[bodies]] {name}: the fluid it moves weighs about {added_mass:.3e} kg \
                         (added mass), more than the body ({:.3e} kg): the explicit coupling of \
                         this version would be unstable; a coupling inside the time step comes \
                         with stage MS2",
                        body.inertia
                    ),
                )
                .key("bodies.mass"),
            ));
        }
        let lift0 = body.seat;
        Ok(Self {
            lift_max: body.state.lift,
            body,
            axis,
            lift0,
            weight,
            method,
            faces,
            seal,
            per_depth,
            force: Cell::new(0.0),
            events: Vec::new(),
            added_mass,
            block,
        })
    }

    /// A warning (MOV011) when the added mass is not small against the
    /// body.
    pub fn mass_note(&self) -> Option<Diagnostic> {
        (3.0 * self.added_mass > self.body.inertia).then(|| {
            Diagnostic::new(
                diag::MOTION_BODY_MASS,
                format!(
                    "the fluid the body `{}` moves weighs about {:.3e} kg (added mass), more \
                     than a third of the body ({:.3e} kg): the explicit coupling may oscillate; \
                     check the lift for a swing from step to step",
                    self.body.name, self.added_mass, self.body.inertia
                ),
            )
        })
    }

    /// The displacement of the body from the mesh file (m).
    pub fn shift(&self) -> f64 {
        self.body.state.lift - self.lift0
    }

    /// Moves the block grid (if any) to the body's lift now.
    pub fn follow(&mut self) -> Result<()> {
        let shift = self.shift();
        match &mut self.block {
            Some(b) => b.follow(shift),
            None => Ok(()),
        }
    }

    /// The nodes of the mesh file `base` moved with the body.
    pub fn points(&self, base: &[[f64; 3]]) -> Vec<[f64; 3]> {
        if let Some(b) = &self.block {
            return b.points(base);
        }
        let s = self.shift();
        base.iter()
            .zip(&self.weight)
            .map(|(x, w)| {
                let d = s * w;
                [
                    x[0] + d * self.axis[0],
                    x[1] + d * self.axis[1],
                    x[2] + d * self.axis[2],
                ]
            })
            .collect()
    }

    /// The body rests on its seat: the seal is closed.
    pub fn sealed(&self) -> bool {
        !self.seal.is_empty()
            && self.body.state.mode == Mode::Seated
            && !self.body.state.latched
            && self.body.state.lift <= self.body.seat
    }

    /// The faces that are walls now (empty when the seal is open).
    pub fn sealed_faces(&self) -> &[usize] {
        if self.sealed() { &self.seal } else { &[] }
    }

    /// The interior faces of the seal.
    pub fn seal_faces(&self) -> &[usize] {
        &self.seal
    }

    /// Advances the body to `t1` under the flow force of the last step;
    /// returns the events of the step.
    pub fn drive(&mut self, t1: f64) -> Vec<Event> {
        let f = self.force.get();
        let ext = move |_: f64, _: f64, _: f64| f;
        let mut ev = Vec::new();
        let dt = t1 - self.body.state.time;
        self.body.advance(dt, &ext, &mut ev);
        self.body.state.time = t1;
        self.lift_max = self.lift_max.max(self.body.state.lift);
        self.events.extend(ev.iter().cloned());
        ev
    }

    /// The acceleration of the body now (m/s²).
    pub fn acceleration(&self) -> f64 {
        let f = self.force.get();
        self.body.forces(&move |_, _, _| f).acceleration
    }

    /// The velocity of the body now (m/s along its axis).
    pub fn velocity(&self) -> [f64; 3] {
        let v = self.body.state.velocity;
        [v * self.axis[0], v * self.axis[1], v * self.axis[2]]
    }

    /// The force of the flow `sol` on the body along its axis (N, per metre
    /// of depth in 2D).
    pub fn flow_force(&self, sol: &crate::simplec::Solution, geo: &Geometry, ni: usize) -> f64 {
        let a = self.axis;
        let f: f64 = self
            .faces
            .iter()
            .map(|&f| {
                let (pf, fv, _) = crate::case::wall_face_values(sol, geo, f, ni);
                let s = geo.face_area[f];
                (0..3).map(|k| (pf * s[k] + fv[k]) * a[k]).sum::<f64>()
            })
            .exact_sum();
        f * self.per_depth
    }

    /// The CSV head of `body_<name>.csv`.
    pub fn csv_head() -> &'static str {
        "step,time,lift,velocity,acceleration,flow_force,spring_force,mode,sealed"
    }

    /// A row of `body_<name>.csv`.
    pub fn csv_row(&self, step: usize) -> String {
        let s = &self.body.state;
        let f = self.force.get();
        let forces = self.body.forces(&move |_, _, _| f);
        format!(
            "{step},{:e},{:e},{:e},{:e},{:e},{:e},{},{}",
            s.time,
            s.lift,
            s.velocity,
            forces.acceleration,
            f,
            forces.spring,
            mode_name(s.mode),
            u8::from(self.sealed())
        )
    }

    /// The summary of the run.
    pub fn summary(&self) -> DrivenSummary {
        let s = &self.body.state;
        DrivenSummary {
            name: self.body.name.clone(),
            morphing: if self.block.is_some() {
                "block".into()
            } else {
                self.method.name().into()
            },
            lift: s.lift,
            lift_max: self.lift_max,
            velocity: s.velocity,
            force: self.force.get(),
            mode: mode_name(s.mode).into(),
            impacts: s.impacts,
            events: self
                .events
                .iter()
                .map(|e| (e.time, e.kind.to_string(), e.lift))
                .collect(),
            ledger_defect: s.ledger.defect(self.body.kinetic()),
            seal_faces: self.seal.len(),
            block: self.block.as_ref().map(|b| b.summary().clone()),
        }
    }

    /// The body's state and the force of the next step, for a restart file.
    pub fn restart_bytes(&self) -> Vec<u8> {
        serde_json::to_vec(&serde_json::json!({
            "name": self.body.name,
            "state": self.body.state,
            "force": self.force.get(),
            "lift_max": self.lift_max,
            "block": self.block.as_ref().map(|b| b.restart_value()),
        }))
        .unwrap_or_default()
    }

    /// Takes the body's state from a restart file.
    pub fn restore(&mut self, bytes: &[u8]) -> Result<()> {
        let v: serde_json::Value = serde_json::from_slice(bytes).map_err(|e| {
            config(
                format!("restart file: the body state is no JSON: {e}"),
                "run.restart",
            )
        })?;
        if v.get("name").and_then(|n| n.as_str()) != Some(self.body.name.as_str()) {
            return Err(config(
                format!(
                    "restart file: the body state is not that of body `{}`",
                    self.body.name
                ),
                "run.restart",
            ));
        }
        self.body.state = serde_json::from_value(v["state"].clone())
            .map_err(|e| config(format!("restart file: body state: {e}"), "run.restart"))?;
        self.force.set(v["force"].as_f64().unwrap_or(0.0));
        self.lift_max = v["lift_max"].as_f64().unwrap_or(self.body.state.lift);
        if let Some(b) = &mut self.block {
            if v["block"].is_null() {
                return Err(config(
                    "restart file: no state of the block grid ([mesh_motion] grid = \"block\"): \
                     it was written by a run with the morphing grid",
                    "run.restart",
                ));
            }
            b.restore(&v["block"])?;
        }
        Ok(())
    }
}

/// The name of a mode in the outputs.
pub fn mode_name(m: Mode) -> &'static str {
    match m {
        Mode::Free => "free",
        Mode::Seated => "seated",
        Mode::AtStop => "at-stop",
        Mode::Stuck => "stuck",
    }
}

/// The quality of a mesh moved by the morphing (the benchmark of stage
/// MS1).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct MovedQuality {
    /// Smallest ratio of a cell volume to its volume in the mesh file.
    pub volume_ratio: f64,
    /// Largest non-orthogonality (degrees).
    pub non_orthogonality: f64,
    /// Largest aspect ratio.
    pub aspect_ratio: f64,
    /// Faces whose cell centres no longer lie on the two sides of the face
    /// (a boundary face: its cell centre not behind it); the solver refuses
    /// such a mesh.
    pub folded_faces: usize,
}

/// The quality of `mesh` moved by `weight` along `axis` by `shift`.
pub fn moved_quality(mesh: &Mesh, weight: &[f64], axis: [f64; 3], shift: f64) -> MovedQuality {
    let moved: Vec<[f64; 3]> = weight.iter().map(|w| axis.map(|a| shift * w * a)).collect();
    displaced_quality(mesh, &moved)
}

/// The quality of `mesh` with its nodes displaced by `moved`.
pub fn displaced_quality(mesh: &Mesh, moved: &[[f64; 3]]) -> MovedQuality {
    let geo0 = Geometry::compute(mesh);
    let mut m = mesh.clone();
    for (x, u) in m.points.iter_mut().zip(moved) {
        for k in 0..3 {
            x[k] += u[k];
        }
    }
    let geo = Geometry::compute(&m);
    let volume_ratio = (0..m.n_cells)
        .map(|c| geo.cell_volume[c] / geo0.cell_volume[c])
        .fold(f64::INFINITY, f64::min);
    let ni = m.n_interior_faces();
    let folded_faces = (0..m.n_faces())
        .filter(|&f| {
            let p = geo.cell_centroid[m.owner[f] as usize];
            let x = if f < ni {
                geo.cell_centroid[m.neighbour[f] as usize]
            } else {
                geo.face_centroid[f]
            };
            let s = geo.face_area[f];
            (x[0] - p[0]) * s[0] + (x[1] - p[1]) * s[1] + (x[2] - p[2]) * s[2] <= 0.0
        })
        .count();
    let (q, _) = foehncraft_mesh::quality::QualityReport::compute(&m, &geo);
    MovedQuality {
        volume_ratio,
        non_orthogonality: q.non_orthogonality.max,
        aspect_ratio: q.aspect_ratio.max,
        folded_faces,
    }
}

/// Takes the faces `faces` of a closed seal out of the least-squares
/// weights of the velocity and the pressure of a discretisation (see
/// [`drop_from_least_squares`]).
pub fn seal_discretisation(disc: &mut (Discretisation, Soa3), faces: &[usize]) -> Result<()> {
    if faces.is_empty() {
        return Ok(());
    }
    let mut lsq = std::mem::take(&mut disc.0.lsq);
    drop_from_least_squares(&disc.0, &mut lsq, faces)?;
    disc.0.lsq = lsq;
    drop_from_least_squares(&disc.0, &mut disc.1, faces)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn blowdown() -> FlowCase {
        let dir =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
        let text = std::fs::read_to_string(dir.join("relief_valve_cold_blowdown.toml")).unwrap();
        FlowCase::from_toml(&text, &dir).unwrap()
    }

    /// Every morphing method gives 1 on the body, 0 on the walls that the
    /// body's axis crosses, a weight in [0, 1] elsewhere, and cells that
    /// keep a positive volume with the plate at its stop.
    #[test]
    fn morphing_weights_are_bounded_and_keep_cells_positive() {
        let case = blowdown();
        let (mesh, geo, _) = crate::case::mesh_for(&case, None).unwrap();
        let faces = boundary_faces(&mesh, "plate").unwrap();
        let axis = [0.0, 1.0, 0.0];
        let slide = slide_boundaries(&case);
        let r = roles(&mesh, &geo, &faces, axis, 0.005, &slide, &[]);
        assert!(!r.body_nodes.is_empty() && !r.fixed_nodes.is_empty());
        for m in Morphing::ALL {
            let w = weights(
                &mesh,
                &geo,
                &faces,
                axis,
                0.005,
                &slide_boundaries(&case),
                &[],
                m,
            )
            .unwrap();
            for &i in &r.body_nodes {
                assert_eq!(w[i], 1.0, "{}: body node {i}", m.name());
            }
            for &i in &r.fixed_nodes {
                assert_eq!(w[i], 0.0, "{}: fixed node {i}", m.name());
            }
            assert!(
                w.iter().all(|x| (0.0..=1.0).contains(x)),
                "{}: a weight outside [0, 1]",
                m.name()
            );
            let q = moved_quality(&mesh, &w, axis, 0.04);
            assert!(
                q.volume_ratio > 0.0 && q.folded_faces == 0,
                "{}: a cell turned over at the stop ({q:?})",
                m.name()
            );
        }
    }

    /// The benchmark of the morphing methods (graphics rule of the
    /// project): the mesh of the blowdown case with the plate at its stop,
    /// 40 mm up from a 1 mm gap, and the first lift (in steps of 10 mm, up
    /// to 100 mm) at which a face folds. Prints one `BENCH` line per method
    /// (the check script reads them); the default method keeps every face
    /// and a tenth of every cell volume at the stop.
    #[test]
    fn morphing_benchmark_at_full_lift() {
        let case = blowdown();
        let (mesh, geo, _) = crate::case::mesh_for(&case, None).unwrap();
        let faces = boundary_faces(&mesh, "plate").unwrap();
        let axis = [0.0, 1.0, 0.0];
        let slide = slide_boundaries(&case);
        let q0 = moved_quality(&mesh, &vec![0.0; mesh.points.len()], axis, 0.0);
        println!(
            "BENCH mesh-file ratio 1.0000 nonorth {:.2} aspect {:.1} folds-at none seconds 0.000",
            q0.non_orthogonality, q0.aspect_ratio
        );
        for m in Morphing::ALL {
            let t = std::time::Instant::now();
            let w = weights(&mesh, &geo, &faces, axis, 0.005, &slide, &[], m).unwrap();
            let secs = t.elapsed().as_secs_f64();
            let q = moved_quality(&mesh, &w, axis, 0.04);
            let folds = (1..=10)
                .map(|i| 0.01 * f64::from(i))
                .find(|&s| moved_quality(&mesh, &w, axis, s).folded_faces > 0)
                .map_or("none".to_string(), |s| format!("{:.0}mm", s * 1e3));
            println!(
                "BENCH {} ratio {:.4} nonorth {:.2} aspect {:.1} folds-at {folds} seconds {secs:.3}",
                m.name(),
                q.volume_ratio,
                q.non_orthogonality,
                q.aspect_ratio
            );
            if m == Morphing::default() {
                assert_eq!(q.folded_faces, 0, "{}: folded faces at the stop", m.name());
                assert!(q.volume_ratio > 0.1, "{}: {q:?}", m.name());
            }
        }
    }

    /// `column` spreads the lift over the space above the plate: its cells
    /// shrink by the factor 1 − x/(s_1 − b_1) and no more, so the mesh of the
    /// blowdown case keeps its cells up to a lift of nine tenths of that
    /// space, where the other methods have folded long before.
    #[test]
    fn column_morphing_takes_a_lift_of_nine_tenths_of_the_space() {
        let case = blowdown();
        let (mesh, geo, _) = crate::case::mesh_for(&case, None).unwrap();
        let faces = boundary_faces(&mesh, "plate").unwrap();
        let axis = [0.0, 1.0, 0.0];
        let slide = slide_boundaries(&case);
        let w = weights(
            &mesh,
            &geo,
            &faces,
            axis,
            0.0,
            &slide,
            &[],
            Morphing::Column,
        )
        .unwrap();
        let space = 1.6 - 0.871;
        for part in [0.1, 0.5, 0.9] {
            let q = moved_quality(&mesh, &w, axis, part * space);
            assert_eq!(q.folded_faces, 0, "{part}: {q:?}");
            assert!(
                (q.volume_ratio - (1.0 - part)).abs() < 1e-6,
                "{part}: {q:?}"
            );
        }
        let w = weights(
            &mesh,
            &geo,
            &faces,
            axis,
            0.0,
            &slide,
            &[],
            Morphing::Harmonic,
        )
        .unwrap();
        assert!(moved_quality(&mesh, &w, axis, 0.3 * space).folded_faces > 0);
    }

    /// The least-squares weights without the cells across the seal still
    /// give the exact gradient of a linear field, and no longer read the
    /// cell across the seal.
    #[test]
    fn sealed_gradients_stay_exact_for_linear_fields() {
        let case = blowdown();
        let (mesh, geo, _) = crate::case::mesh_for(&case, None).unwrap();
        let driven = Driven::build(&case, &mesh, &geo, 0.0).unwrap();
        let seal = driven.seal_faces().to_vec();
        assert!(!seal.is_empty());
        let mut disc = crate::simplec::disc_with(&mesh, &geo, &Default::default()).unwrap();
        let mut lsq = std::mem::take(&mut disc.lsq);
        drop_from_least_squares(&disc, &mut lsq, &seal).unwrap();
        let ni = mesh.n_interior_faces();
        let phi = |x: [f64; 3]| 2.0 * x[0] - 3.0 * x[1] + 0.5 * x[2];
        let xc = &geo.cell_centroid;
        let mut touched = 0;
        for c in 0..mesh.n_cells {
            let (lo, hi) = (disc.cell_ptr[c] as usize, disc.cell_ptr[c + 1] as usize);
            let mut g = [0.0; 3];
            let mut near = false;
            for e in lo..hi {
                let (f, _) = foehncraft_kernels::unpack_face(disc.cell_faces[e]);
                if seal.contains(&f) {
                    near = true;
                    assert_eq!([lsq.x[e], lsq.y[e], lsq.z[e]], [0.0; 3]);
                }
                let p = if f < ni {
                    let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                    xc[if o == c { n } else { o }]
                } else {
                    geo.face_centroid[f]
                };
                let d = phi(p) - phi(xc[c]);
                g[0] += lsq.x[e] * d;
                g[1] += lsq.y[e] * d;
                g[2] += lsq.z[e] * d;
            }
            touched += usize::from(near);
            for (k, exact) in [2.0, -3.0, 0.5].into_iter().enumerate() {
                assert!((g[k] - exact).abs() < 1e-8, "cell {c}: {g:?}");
            }
        }
        assert_eq!(touched, 2 * seal.len(), "both cells of every seal face");
    }

    /// Invariant: the Gauss pressure gradient (the cell-quality
    /// remediation's) drops exactly the closed seal faces, as the least
    /// squares do, and keeps every other face; a seal face that stayed in
    /// it pushed a Mach 1.2 jet along a closed seal.
    #[test]
    fn gauss_gradient_drops_the_closed_seal() {
        let case = blowdown();
        let (mesh, geo, _) = crate::case::mesh_for(&case, None).unwrap();
        let driven = Driven::build(&case, &mesh, &geo, 0.0).unwrap();
        let seal = driven.seal_faces().to_vec();
        let disc = crate::simplec::disc_with(&mesh, &geo, &Default::default()).unwrap();
        let mut lsq = disc.lsq.clone();
        drop_from_least_squares(&disc, &mut lsq, &seal).unwrap();
        let full = crate::simplec::gauss_weights(&disc);
        let sealed = crate::simplec::gauss_weights_sealed(&disc, &lsq);
        let mut dropped = 0;
        for e in 0..disc.cell_faces.len() {
            let (f, _) = foehncraft_kernels::unpack_face(disc.cell_faces[e]);
            let w = [sealed.x[e], sealed.y[e], sealed.z[e]];
            if seal.contains(&f) {
                assert_eq!(w, [0.0; 3]);
                dropped += 1;
            } else {
                assert_eq!(w, [full.x[e], full.y[e], full.z[e]], "face {f}");
            }
        }
        assert_eq!(dropped, 2 * seal.len());
        let none = crate::simplec::gauss_weights_sealed(&disc, &disc.lsq);
        assert_eq!(none.x, full.x);
    }

    /// A body that moves the mesh runs on a GPU backend (stage RV2g): the
    /// checks before the run accept it, also with the flame-speed closure
    /// of the all-speed form, which runs on the CPU threads, and with a
    /// stiff reactor at the pressure of each cell on the GPU (G7).
    #[test]
    fn a_moving_body_runs_on_a_gpu_backend() {
        let mut cold = blowdown();
        cold.run.backend = "cuda".into();
        validate(&cold).unwrap();
        crate::compressible::validate(&cold).unwrap();

        let dir =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
        let text = std::fs::read_to_string(dir.join("hydrogen_container_relief_valve_block.toml"))
            .unwrap();
        let mut hero = FlowCase::from_toml(&text, &dir).unwrap();
        hero.run.backend = "cuda".into();
        validate(&hero).unwrap();
        crate::compressible::validate(&hero).unwrap();

        let ch = hero.chemistry.as_mut().unwrap();
        ch.interaction = crate::chemistry::edc::Interaction::Laminar;
        crate::compressible::validate(&hero).unwrap();
    }
}
