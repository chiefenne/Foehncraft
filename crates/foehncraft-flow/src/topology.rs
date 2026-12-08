//! Density-field topology search with the Brinkman penalisation (L13
//! stage 1, D226).
//!
//! The cells of a design region carry a fluid fraction γ ∈ [γ_min, 1]
//! (1 fluid, 0 solid), the design variable of Borrvall & Petersson (2003).
//! Its solid fraction in the momentum rows is their interpolation
//!
//! χ(γ) = q (1 − γ) / (q + γ),
//!
//! so the Brinkman sink is μ χ(γ̃) V / K with the permeability K of
//! `[immersed]` (the sink of a fully solid cell); q sets how convex the
//! interpolation is (small q: grey cells are penalised hard). The physical
//! density in the momentum rows is γ̄ = P(W γ): the design γ goes through a
//! density filter W and then, if `projection_beta` is given, a smoothed
//! Heaviside projection P (three-field scheme, Wang, Lazarov & Sigmund 2011).
//!
//! **Filter** (`filter`, `filter_radius`, D384): the linear hat of Bruns &
//! Tortorelli (2001) and Bourdin (2001) (`"hat"`, the default; no filter with
//! radius 0) or the Helmholtz PDE filter of Lazarov & Sigmund (2011)
//! (`"helmholtz"`): γ̃ solves −r² ∇²γ̃ + γ̃ = γ on the design cells, in the
//! finite-volume form (M + r² K) γ̃ = M γ with the volume matrix M and the
//! face-conductance matrix K of the Laplacian, by conjugate gradients on the
//! host in a fixed order (the same bits on any thread count). The matrix is
//! symmetric, so the transpose of the filter is M (M + r² K)⁻¹: one more
//! solve, as the chain rule needs. A face to a cell outside the design
//! region carries zero flux (`filter_outside = "free"`, the default) or the
//! value 1 (`"fluid"`: no solid is glued to the edge of the region, as at the
//! in- and outflow boundaries of the paper). A hat of radius R and a
//! Helmholtz filter of length r have the same reach for R = 2√3 r.
//!
//! **Projection** (`projection_beta`, `projection_threshold`, D385):
//! P(x) = (tanh βη + tanh β(x − η)) / (tanh βη + tanh β(1 − η)), threshold η
//! (default ½); β → ∞ is a step. The gradient carries P′.
//!
//! **Continuation** (`[[immersed.topology.stage]]`, D385): a table of stages,
//! each with its own `beta` and `interpolation` (q) and at most `designs`
//! updates (default 30); a stage ends when no γ changes by more than
//! `change` or its updates are used, and the next one starts from the same
//! design. Keys a stage leaves out keep the value of the section. The
//! search ends when the last stage is done or after `designs` updates in all.
//!
//! **Objective.** The power the flow takes from its boundaries,
//!
//! Φ = −Σ_b (p_b / ρ + ½ |u_b|²) ṁ_b,
//!
//! the total-pressure flux into the domain; at the steady state it is the
//! dissipation (viscous and Brinkman). The search minimises Φ with the fluid
//! volume Σ γ̃ V of the design region held at `fluid_fraction` of the
//! region's volume.
//!
//! **Gradient.** For Stokes flow the minimum-dissipation principle makes
//! the problem self-adjoint: the velocity minimises ½ a_γ(v, v) over the
//! divergence-free fields with the boundary values, Φ = a_γ(u, u), and the
//! derivative is that of the bilinear form at the solution (Borrvall &
//! Petersson 2003, §4):
//!
//! ∂Φ/∂γ̃_c = (μ / K) χ'(γ̃_c) |u_c|² V_c ≤ 0.
//!
//! No adjoint solve is needed (the adjoint solver L17 is not built). With
//! convection the formula is an approximation that is exact as Re → 0; the
//! gradient check (`tests/immersed.rs`) measures both against central
//! differences of converged runs.
//!
//! **Update.** Optimality criteria (Bendsøe & Sigmund 2003, §1.2): γ ←
//! clamp(γ (−∂Φ/∂γ / (λ ∂V/∂γ))^½) within the move limit, λ by bisection so
//! that the fluid volume is met. The design is updated during the flow
//! iterations ("one-shot", D206): every `every` iterations or when the flow
//! has converged for the current design; after the last update (the largest
//! change of γ below `change`, or `designs` updates) the flow converges on
//! the final design.
//!
//! The run writes `topology.csv` (one row per design update) and
//! `topology.stl`, the surface γ̃ = ½ extracted with marching tetrahedra
//! (`foehncraft_mesh::isosurface`).
//!
//! ```toml
//! [immersed]
//! permeability = 1e-5          # K of a fully solid cell (m²)
//!
//! [immersed.topology]
//! lower = [0.0, 0.0, -1.0]     # the design region (a box)
//! upper = [1.0, 1.0, 1.0]
//! fluid_fraction = 0.25        # the fluid volume allowed in it
//! # interpolation = 0.1        # q
//! # filter = "hat"            # or "helmholtz"
//! # filter_radius = 0.0        # m (0: no filter)
//! # filter_outside = "free"    # Helmholtz: "free" (zero flux) or "fluid" (γ̃ = 1)
//! # projection_beta = 8.0      # smoothed Heaviside steepness (absent: no projection)
//! # projection_threshold = 0.5
//! # move_limit = 0.2
//! # every = 20                 # flow iterations between design updates
//! # designs = 100              # most design updates
//! # change = 0.01              # stop when no γ changes by more
//!
//! # [[immersed.topology.stage]]  # continuation: one table per stage
//! # beta = 1.0
//! # interpolation = 1.0
//! # designs = 30
//! ```

use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;

/// The lower bound of the fluid fraction (the multiplicative update cannot
/// leave 0).
pub const GAMMA_MIN: f64 = 1e-3;

/// `[immersed.topology]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TopologySection {
    /// Lower corner of the design region (m): cells whose centroid lies in
    /// the box are design cells, the others stay fluid (or the primitive
    /// bodies they are in).
    pub lower: [f64; 3],
    /// Upper corner of the design region (m).
    pub upper: [f64; 3],
    /// The fluid volume allowed, as a fraction of the design region's
    /// volume (0 to 1).
    pub fluid_fraction: f64,
    /// q of the interpolation χ(γ) = q (1 − γ)/(q + γ) (default 0.1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interpolation: Option<f64>,
    /// Radius of the density filter (m); 0 or absent: no filter. For the
    /// Helmholtz filter the length r of −r²∇²γ̃ + γ̃ = γ.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub filter_radius: Option<f64>,
    /// The filter: `"hat"` (linear hat, default) or `"helmholtz"` (PDE
    /// filter, D384).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub filter: Option<String>,
    /// Helmholtz filter at the edge of the design region: `"free"` (zero
    /// flux, default) or `"fluid"` (γ̃ = 1 on the faces to cells outside).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub filter_outside: Option<String>,
    /// Steepness β of the smoothed Heaviside projection; absent: no
    /// projection (D385).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub projection_beta: Option<f64>,
    /// Threshold η of the projection, 0 < η < 1 (default 0.5).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub projection_threshold: Option<f64>,
    /// Continuation stages (D385); empty: one stage with the keys above.
    #[serde(default, skip_serializing_if = "Vec::is_empty", rename = "stage")]
    pub stages: Vec<StageSection>,
    /// The part is an extrusion along this axis (`"x"`, `"y"` or `"z"`): one
    /// design variable per column of cells along the axis, so the design is
    /// constant along it, exactly (D392).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extrusion_axis: Option<String>,
    /// The optimiser: `"oc"` (optimality criteria, default; one volume
    /// constraint) or `"mma"` (the method of moving asymptotes, D386).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub optimiser: Option<String>,
    /// With `optimiser = "mma"`: `"power"` (minimise the power Φ at a fluid
    /// volume of `fluid_fraction`, default) or `"volume"` (minimise the
    /// fluid volume with Φ ≤ `power_limit`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub objective: Option<String>,
    /// The power limit Φ (W) of `objective = "volume"`: for Stokes flow at a
    /// fixed flow rate the same as a limit on the pressure drop.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power_limit: Option<f64>,
    /// Largest change of γ per update (default 0.2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub move_limit: Option<f64>,
    /// Flow iterations between two design updates (default 20).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub every: Option<usize>,
    /// The most design updates (default 100).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub designs: Option<usize>,
    /// The search stops when no γ changes by more than this (default 0.01).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub change: Option<f64>,
    /// The start value of γ in the design region (default
    /// `fluid_fraction`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start: Option<f64>,
}

/// `[[immersed.topology.stage]]`: one step of the continuation (D385).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StageSection {
    /// Projection steepness β of this stage (default: the section's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beta: Option<f64>,
    /// q of the interpolation in this stage (default: the section's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interpolation: Option<f64>,
    /// Most design updates in this stage (default 30).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub designs: Option<usize>,
}

fn bad(key: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::IMM_CONFIG, msg).key(format!("immersed.topology.{key}")))
}

impl TopologySection {
    /// q of the section.
    pub fn q(&self) -> f64 {
        self.interpolation.unwrap_or(0.1)
    }
    fn eta(&self) -> f64 {
        self.projection_threshold.unwrap_or(0.5)
    }
    /// q of stage `k`.
    fn stage_q(&self, k: usize) -> f64 {
        self.stages
            .get(k)
            .and_then(|s| s.interpolation)
            .unwrap_or_else(|| self.q())
    }
    /// β of stage `k` (None: no projection).
    fn stage_beta(&self, k: usize) -> Option<f64> {
        self.stages
            .get(k)
            .and_then(|s| s.beta)
            .or(self.projection_beta)
    }
    /// Updates allowed in stage `k`.
    fn stage_designs(&self, k: usize) -> usize {
        match self.stages.get(k) {
            Some(s) => s.designs.unwrap_or(30),
            None => usize::MAX,
        }
    }
    fn n_stages(&self) -> usize {
        self.stages.len().max(1)
    }
    fn move_limit(&self) -> f64 {
        self.move_limit.unwrap_or(0.2)
    }
    fn every(&self) -> usize {
        self.every.unwrap_or(20)
    }
    fn designs(&self) -> usize {
        self.designs.unwrap_or(100)
    }
    fn change(&self) -> f64 {
        self.change.unwrap_or(0.01)
    }

    /// Checks the keys (IMM101).
    pub fn check(&self) -> Result<()> {
        if (0..3).any(|i| self.upper[i] <= self.lower[i]) {
            return Err(bad("upper", "`upper` must exceed `lower`".into()));
        }
        let unit = |v: f64| v > 0.0 && v <= 1.0;
        if !unit(self.fluid_fraction) {
            return Err(bad(
                "fluid_fraction",
                format!("fluid_fraction = {}: give 0 < f ≤ 1", self.fluid_fraction),
            ));
        }
        if let Some(s) = self.start
            && !(GAMMA_MIN..=1.0).contains(&s)
        {
            return Err(bad("start", format!("start = {s}: give {GAMMA_MIN} to 1")));
        }
        if !(self.q() > 0.0 && self.q().is_finite()) {
            return Err(bad("interpolation", "interpolation (q) must be > 0".into()));
        }
        if let Some(r) = self.filter_radius
            && !(r >= 0.0 && r.is_finite())
        {
            return Err(bad("filter_radius", "filter_radius must be ≥ 0".into()));
        }
        if !unit(self.move_limit()) {
            return Err(bad("move_limit", "move_limit: give 0 < m ≤ 1".into()));
        }
        match self.extrusion_axis.as_deref() {
            None | Some("x") | Some("y") | Some("z") => {}
            Some(o) => {
                return Err(bad(
                    "extrusion_axis",
                    format!("extrusion_axis = \"{o}\": give \"x\", \"y\" or \"z\""),
                ));
            }
        }
        match self.optimiser.as_deref() {
            None | Some("oc") | Some("mma") => {}
            Some(o) => {
                return Err(bad(
                    "optimiser",
                    format!("optimiser = \"{o}\": give \"oc\" or \"mma\""),
                ));
            }
        }
        match self.objective.as_deref() {
            None | Some("power") => {
                if self.power_limit.is_some() {
                    return Err(bad(
                        "power_limit",
                        "power_limit belongs to objective = \"volume\"".into(),
                    ));
                }
            }
            Some("volume") => {
                if self.optimiser.as_deref() != Some("mma") {
                    return Err(bad(
                        "objective",
                        "objective = \"volume\" needs optimiser = \"mma\" (OC has one constraint, the volume)"
                            .into(),
                    ));
                }
                if !self.power_limit.is_some_and(|l| l > 0.0 && l.is_finite()) {
                    return Err(bad(
                        "power_limit",
                        "objective = \"volume\" needs power_limit > 0 (W)".into(),
                    ));
                }
            }
            Some(o) => {
                return Err(bad(
                    "objective",
                    format!("objective = \"{o}\": give \"power\" or \"volume\""),
                ));
            }
        }
        match self.filter.as_deref() {
            None | Some("hat") => {}
            Some("helmholtz") => {
                if !self.filter_radius.is_some_and(|r| r > 0.0) {
                    return Err(bad(
                        "filter_radius",
                        "filter = \"helmholtz\" needs filter_radius > 0".into(),
                    ));
                }
            }
            Some(o) => {
                return Err(bad(
                    "filter",
                    format!("filter = \"{o}\": give \"hat\" or \"helmholtz\""),
                ));
            }
        }
        match self.filter_outside.as_deref() {
            None | Some("free") | Some("fluid") => {}
            Some(o) => {
                return Err(bad(
                    "filter_outside",
                    format!("filter_outside = \"{o}\": give \"free\" or \"fluid\""),
                ));
            }
        }
        let beta_ok = |b: f64| b > 0.0 && b.is_finite();
        if let Some(b) = self.projection_beta
            && !beta_ok(b)
        {
            return Err(bad("projection_beta", "projection_beta must be > 0".into()));
        }
        if !(self.eta() > 0.0 && self.eta() < 1.0) {
            return Err(bad(
                "projection_threshold",
                "projection_threshold: give 0 < η < 1".into(),
            ));
        }
        for (k, st) in self.stages.iter().enumerate() {
            if let Some(b) = st.beta
                && !beta_ok(b)
            {
                return Err(bad("stage", format!("stage {}: beta must be > 0", k + 1)));
            }
            if let Some(q) = st.interpolation
                && !(q > 0.0 && q.is_finite())
            {
                return Err(bad(
                    "stage",
                    format!("stage {}: interpolation (q) must be > 0", k + 1),
                ));
            }
            if st.designs == Some(0) {
                return Err(bad(
                    "stage",
                    format!("stage {}: designs must be ≥ 1", k + 1),
                ));
            }
        }
        if self.every() == 0 || self.designs() == 0 {
            return Err(bad("every", "every and designs must be ≥ 1".into()));
        }
        if self.change().is_nan() || self.change() <= 0.0 {
            return Err(bad("change", "change must be > 0".into()));
        }
        Ok(())
    }
}

/// χ(γ) = q (1 − γ)/(q + γ).
#[inline]
pub fn chi(q: f64, g: f64) -> f64 {
    q * (1.0 - g) / (q + g)
}

/// dχ/dγ = −q (1 + q)/(q + γ)².
#[inline]
pub fn chi_prime(q: f64, g: f64) -> f64 {
    -q * (1.0 + q) / ((q + g) * (q + g))
}

/// The smoothed Heaviside projection of Wang, Lazarov & Sigmund (2011),
/// P(x) = (tanh βη + tanh β(x − η)) / (tanh βη + tanh β(1 − η)).
#[inline]
pub fn project(beta: f64, eta: f64, x: f64) -> f64 {
    let d = (beta * eta).tanh() + (beta * (1.0 - eta)).tanh();
    ((beta * eta).tanh() + (beta * (x - eta)).tanh()) / d
}

/// dP/dx.
#[inline]
pub fn project_prime(beta: f64, eta: f64, x: f64) -> f64 {
    let d = (beta * eta).tanh() + (beta * (1.0 - eta)).tanh();
    let t = (beta * (x - eta)).tanh();
    beta * (1.0 - t * t) / d
}

/// The objective Φ = −Σ_b (p_b/ρ + ½|u_b|²) ṁ_b (W) of a state.
pub fn power(st: &crate::simplec::State, mesh: &Mesh, rho: f64) -> f64 {
    let ni = mesh.n_interior_faces();
    let mut s = 0.0;
    for (j, &pb) in st.pb.iter().enumerate() {
        let m = st.mass_flux[ni + j];
        if m == 0.0 {
            continue;
        }
        let u = st.ub.get(j);
        s -= (pb / rho + 0.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2])) * m;
    }
    s
}

/// The density filter W: γ̃ = W γ (D384).
#[derive(Debug, Clone)]
enum Filter {
    /// Rows of weights: the identity and the hat filter, for each design cell
    /// its neighbours within the radius and their weights (r − d) V,
    /// normalised.
    Weights {
        start: Vec<usize>,
        index: Vec<usize>,
        weight: Vec<f64>,
    },
    /// The Helmholtz PDE filter (M + r² K) γ̃ = M γ + b.
    Pde(Box<Helmholtz>),
}

/// The finite-volume Helmholtz filter on the design cells: `diag` and the
/// off-diagonal rows of M + r² K (symmetric positive definite), the cell
/// volumes M and the right-hand side `b` of the faces held at γ̃ = 1.
#[derive(Debug, Clone)]
struct Helmholtz {
    diag: Vec<f64>,
    rows: Vec<Vec<(usize, f64)>>,
    vol: Vec<f64>,
    b: Vec<f64>,
}

impl Helmholtz {
    /// Builds the matrix of the design `cells` (local indices) with the
    /// length `r`. A face between two design cells gives the conductance
    /// S·S/(S·d) (S the area vector, d the vector between the centroids);
    /// a face to a cell outside the region gives S·S/|S·d_f| towards the
    /// face centroid and the value 1 when `fluid_outside`, else nothing
    /// (zero flux); boundary faces of the mesh carry zero flux.
    fn build(
        cells: &[usize],
        mesh: &Mesh,
        geo: &Geometry,
        vol: &[f64],
        r: f64,
        fluid_outside: bool,
    ) -> Self {
        let n = cells.len();
        let mut local = vec![usize::MAX; mesh.n_cells + mesh.n_halo];
        for (i, &c) in cells.iter().enumerate() {
            local[c] = i;
        }
        let r2 = r * r;
        let mut diag = vol.to_vec();
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        let mut b = vec![0.0; n];
        let dot = |a: [f64; 3], c: [f64; 3]| a[0] * c[0] + a[1] * c[1] + a[2] * c[2];
        for f in 0..mesh.n_inner_faces {
            let o = mesh.owner[f] as usize;
            let nb = mesh.neighbour[f] as usize;
            let (io, inb) = (local[o], local[nb]);
            if io == usize::MAX && inb == usize::MAX {
                continue;
            }
            let s = geo.face_area[f];
            if io != usize::MAX && inb != usize::MAX {
                let d = std::array::from_fn(|k| geo.cell_centroid[nb][k] - geo.cell_centroid[o][k]);
                let sd = dot(s, d);
                if sd <= 0.0 {
                    continue;
                }
                let a = r2 * dot(s, s) / sd;
                diag[io] += a;
                diag[inb] += a;
                rows[io].push((inb, -a));
                rows[inb].push((io, -a));
            } else if fluid_outside {
                let (i, c) = if io != usize::MAX { (io, o) } else { (inb, nb) };
                let d = std::array::from_fn(|k| geo.face_centroid[f][k] - geo.cell_centroid[c][k]);
                let sd = dot(s, d).abs();
                if sd > 0.0 {
                    let a = r2 * dot(s, s) / sd;
                    diag[i] += a;
                    b[i] += a;
                }
            }
        }
        Self {
            diag,
            rows,
            vol: vol.to_vec(),
            b,
        }
    }

    /// y = A x.
    fn mul(&self, x: &[f64]) -> Vec<f64> {
        (0..x.len())
            .map(|i| {
                self.rows[i]
                    .iter()
                    .fold(self.diag[i] * x[i], |s, &(j, a)| s + a * x[j])
            })
            .collect()
    }

    /// A⁻¹ rhs by conjugate gradients with the diagonal as preconditioner,
    /// stopped at 1e-13 of the right-hand side; serial, a fixed order.
    fn solve(&self, rhs: &[f64]) -> Vec<f64> {
        let n = rhs.len();
        let norm = |v: &[f64]| v.iter().map(|a| a * a).sum::<f64>().sqrt();
        let target = 1e-13 * norm(rhs);
        let mut x = vec![0.0; n];
        if target == 0.0 {
            return x;
        }
        let mut r = rhs.to_vec();
        let mut z: Vec<f64> = r.iter().zip(&self.diag).map(|(a, d)| a / d).collect();
        let mut p = z.clone();
        let mut rz: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
        for _ in 0..(10 * n).max(1000) {
            let q = self.mul(&p);
            let pq: f64 = p.iter().zip(&q).map(|(a, b)| a * b).sum();
            let alpha = rz / pq;
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * q[i];
            }
            if norm(&r) <= target {
                break;
            }
            for i in 0..n {
                z[i] = r[i] / self.diag[i];
            }
            let rz1: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
            let beta = rz1 / rz;
            rz = rz1;
            for i in 0..n {
                p[i] = z[i] + beta * p[i];
            }
        }
        x
    }
}

impl Filter {
    fn identity(n: usize) -> Self {
        Self::Weights {
            start: (0..=n).collect(),
            index: (0..n).collect(),
            weight: vec![1.0; n],
        }
    }

    /// The hat filter over the design cells `x` (centroids) with volumes
    /// `v`: neighbours found on a bucket grid of width r, in a fixed order.
    fn hat(x: &[[f64; 3]], v: &[f64], r: f64) -> Self {
        use std::collections::BTreeMap;
        let key = |p: [f64; 3]| -> [i64; 3] { std::array::from_fn(|i| (p[i] / r).floor() as i64) };
        let mut grid: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
        for (i, &p) in x.iter().enumerate() {
            grid.entry(key(p)).or_default().push(i);
        }
        let mut start = vec![0];
        let mut index = Vec::new();
        let mut weight = Vec::new();
        for &p in x {
            let k = key(p);
            let first = index.len();
            let mut sum = 0.0;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(list) = grid.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) {
                            for &j in list {
                                let d =
                                    (0..3).map(|i| (x[j][i] - p[i]).powi(2)).sum::<f64>().sqrt();
                                if d < r {
                                    let w = (r - d) * v[j];
                                    index.push(j);
                                    weight.push(w);
                                    sum += w;
                                }
                            }
                        }
                    }
                }
            }
            for w in &mut weight[first..] {
                *w /= sum;
            }
            start.push(index.len());
        }
        Self::Weights {
            start,
            index,
            weight,
        }
    }

    /// γ̃ = W γ.
    fn apply(&self, g: &[f64]) -> Vec<f64> {
        match self {
            Self::Weights {
                start,
                index,
                weight,
            } => (0..start.len() - 1)
                .map(|c| {
                    (start[c]..start[c + 1])
                        .map(|k| weight[k] * g[index[k]])
                        .sum()
                })
                .collect(),
            Self::Pde(h) => {
                let rhs: Vec<f64> = (0..g.len()).map(|i| h.vol[i] * g[i] + h.b[i]).collect();
                h.solve(&rhs)
            }
        }
    }

    /// Wᵀ y (the chain rule of the filter), deterministic order. For the
    /// Helmholtz filter W = A⁻¹ M with A symmetric, so Wᵀ = M A⁻¹.
    fn transpose(&self, y: &[f64]) -> Vec<f64> {
        match self {
            Self::Weights {
                start,
                index,
                weight,
            } => {
                let mut out = vec![0.0; y.len()];
                for (c, &yc) in y.iter().enumerate() {
                    for k in start[c]..start[c + 1] {
                        out[index[k]] += weight[k] * yc;
                    }
                }
                out
            }
            Self::Pde(h) => h.solve(y).iter().zip(&h.vol).map(|(z, v)| z * v).collect(),
        }
    }
}

/// One row of `topology.csv`.
#[derive(Debug, Clone, Serialize)]
pub struct DesignRow {
    /// Design update (1, 2, …).
    pub design: usize,
    /// Flow iteration of the update.
    pub iteration: usize,
    /// Φ at the update (W).
    pub objective: f64,
    /// Fluid volume of the design region over its volume (after the
    /// update).
    pub fluid_fraction: f64,
    /// Largest change of γ.
    pub change: f64,
    /// Grey level 4 γ̄ (1 − γ̄) averaged over the design volume (0: black
    /// and white).
    pub grey: f64,
    /// Continuation stage of the update (1, 2, …; 1 without stages).
    pub stage: usize,
}

/// The summary in `result.json`.
#[derive(Debug, Clone, Serialize)]
pub struct TopologyReport {
    /// Design updates done.
    pub designs: usize,
    /// The search stopped on `change` (not on `designs`).
    pub converged: bool,
    /// Φ of the final state (W).
    pub objective: f64,
    /// Φ at the first update (W).
    pub first_objective: f64,
    /// Fluid volume fraction of the design region.
    pub fluid_fraction: f64,
    /// Grey level of the final design.
    pub grey: f64,
    /// Σ_c ∂Φ/∂γ_c at the first update (W): the derivative of Φ when every
    /// γ of the design region moves together (the gradient check).
    pub first_gradient: f64,
    /// Design cells.
    pub cells: usize,
    /// Triangles of `topology.stl`.
    pub triangles: usize,
    /// Area of `topology.stl` (m²).
    pub surface_area: f64,
}

/// The columns of an extrusion (D392): the design variable of every design
/// cell and the volume of every column.
#[derive(Debug, Clone)]
struct Columns {
    var: Vec<usize>,
    volume: Vec<f64>,
}

impl Columns {
    /// The columns of the design cells at the centroids `x` along `axis`
    /// ("x", "y" or "z"): cells with the same two other coordinates (to
    /// 1e-6 of the box) share a variable.
    fn new(x: &[[f64; 3]], vol: &[f64], axis: &str, sec: &TopologySection) -> Self {
        let axis = ["x", "y", "z"].iter().position(|n| *n == axis).unwrap_or(2);
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        let (tb, tc) = (
            1e-6 * (sec.upper[b] - sec.lower[b]),
            1e-6 * (sec.upper[c] - sec.lower[c]),
        );
        let mut index = std::collections::BTreeMap::new();
        let mut volume: Vec<f64> = Vec::new();
        let var: Vec<usize> = x
            .iter()
            .zip(vol)
            .map(|(p, v)| {
                let key = ((p[b] / tb).round() as i64, (p[c] / tc).round() as i64);
                let k = *index.entry(key).or_insert_with(|| {
                    volume.push(0.0);
                    volume.len() - 1
                });
                volume[k] += v;
                k
            })
            .collect();
        Columns { var, volume }
    }

    /// γ̃ = A W E γ: the variables on the cells (E), the filter (W), the
    /// volume-weighted average over every column (A), which keeps the field
    /// constant along the axis even where the filter would not.
    fn smooth(&self, filter: &Filter, vol: &[f64], g: &[f64]) -> Vec<f64> {
        let e: Vec<f64> = self.var.iter().map(|&k| g[k]).collect();
        let w = filter.apply(&e);
        let mut sum = vec![0.0; self.volume.len()];
        for ((&k, &v), &y) in self.var.iter().zip(vol).zip(&w) {
            sum[k] += v * y;
        }
        self.var.iter().map(|&k| sum[k] / self.volume[k]).collect()
    }

    /// The transpose Eᵀ Wᵀ Aᵀ of `smooth` applied to a per-cell field.
    fn pull(&self, filter: &Filter, vol: &[f64], dt: &[f64]) -> Vec<f64> {
        let mut sum = vec![0.0; self.volume.len()];
        for (&k, &z) in self.var.iter().zip(dt) {
            sum[k] += z;
        }
        // Aᵀ: every cell gets vol_k / V of the column sum
        let z: Vec<f64> = self
            .var
            .iter()
            .zip(vol)
            .map(|(&k, &v)| v / self.volume[k] * sum[k])
            .collect();
        let w = filter.transpose(&z);
        let mut out = vec![0.0; self.volume.len()];
        for (&k, &y) in self.var.iter().zip(&w) {
            out[k] += y;
        }
        out
    }
}

/// A running search.
#[derive(Debug, Clone)]
pub struct Search {
    sec: TopologySection,
    /// The design cells (local indices).
    pub cells: Vec<usize>,
    /// The design variables: one per design cell, or one per column of an
    /// extrusion.
    gamma: Vec<f64>,
    columns: Option<Columns>,
    filter: Filter,
    vol: Vec<f64>,
    region: f64,
    /// χ of the primitive bodies per cell.
    base: Vec<f64>,
    mu_k: f64,
    rho: f64,
    last: usize,
    /// The continuation stage (0-based) and the updates done in it.
    stage: usize,
    in_stage: usize,
    /// Design updates done.
    pub done: usize,
    /// No more updates.
    pub finished: bool,
    converged: bool,
    first_gradient: f64,
    /// The MMA state (T1b), created at the first update of every stage, and
    /// the scale of the objective in the current stage (Φ at its first update).
    mma: Option<foehncraft_opt::Mma>,
    phi_ref: f64,
    /// The rows of `topology.csv`.
    pub history: Vec<DesignRow>,
}

impl Search {
    /// The search of `case` on the mesh; `base` is χ of the primitive
    /// bodies per cell. None without `[immersed.topology]`.
    pub fn new(
        case: &crate::case::FlowCase,
        mesh: &Mesh,
        geo: &Geometry,
        base: Vec<f64>,
    ) -> Result<Option<Self>> {
        let Some(sec) = case.immersed.topology.clone() else {
            return Ok(None);
        };
        sec.check()?;
        let inside = |x: [f64; 3]| (0..3).all(|i| x[i] >= sec.lower[i] && x[i] <= sec.upper[i]);
        let cells: Vec<usize> = (0..mesh.n_cells)
            .filter(|&c| inside(geo.cell_centroid[c]) && base[c] < 1.0)
            .collect();
        if cells.is_empty() {
            return Err(bad(
                "lower",
                "the design region holds no cell centroid (outside the mesh?)".into(),
            ));
        }
        let vol: Vec<f64> = cells.iter().map(|&c| geo.cell_volume[c]).collect();
        let region: f64 = vol.iter().sum();
        let x: Vec<[f64; 3]> = cells.iter().map(|&c| geo.cell_centroid[c]).collect();
        let filter = match sec.filter_radius {
            Some(r) if r > 0.0 && sec.filter.as_deref() == Some("helmholtz") => {
                Filter::Pde(Box::new(Helmholtz::build(
                    &cells,
                    mesh,
                    geo,
                    &vol,
                    r,
                    sec.filter_outside.as_deref() == Some("fluid"),
                )))
            }
            Some(r) if r > 0.0 => Filter::hat(&x, &vol, r),
            _ => Filter::identity(cells.len()),
        };
        let columns = sec
            .extrusion_axis
            .as_deref()
            .map(|a| Columns::new(&x, &vol, a, &sec));
        let nvar = columns.as_ref().map_or(cells.len(), |c| c.volume.len());
        let g0 = sec.start.unwrap_or(sec.fluid_fraction);
        let k = case.immersed.permeability.unwrap_or(f64::INFINITY);
        Ok(Some(Self {
            gamma: vec![g0; nvar],
            columns,
            cells,
            filter,
            vol,
            region,
            base,
            mu_k: case.mu() / k,
            rho: case.rho(),
            last: 0,
            stage: 0,
            in_stage: 0,
            done: 0,
            finished: false,
            converged: false,
            first_gradient: 0.0,
            mma: None,
            phi_ref: 1.0,
            history: Vec::new(),
            sec,
        }))
    }

    /// q of the current continuation stage.
    fn q(&self) -> f64 {
        self.sec.stage_q(self.stage)
    }

    /// γ̃ = A W E γ of the design variables `g` (A and E only for an
    /// extrusion).
    fn smooth_of(&self, g: &[f64]) -> Vec<f64> {
        match &self.columns {
            None => self.filter.apply(g),
            Some(c) => c.smooth(&self.filter, &self.vol, g),
        }
    }

    /// The transpose of `smooth_of` applied to a per-cell field: the
    /// derivative with respect to the design variables.
    fn pull(&self, dt: &[f64]) -> Vec<f64> {
        match &self.columns {
            None => self.filter.transpose(dt),
            Some(c) => c.pull(&self.filter, &self.vol, dt),
        }
    }

    /// γ̃ = W γ of the design cells (after the filter, before the
    /// projection).
    fn smooth(&self) -> Vec<f64> {
        self.smooth_of(&self.gamma)
    }

    /// The projection of the current stage applied to γ̃ (the identity
    /// without `projection_beta`).
    fn project_all(&self, gt: &[f64]) -> Vec<f64> {
        match self.sec.stage_beta(self.stage) {
            None => gt.to_vec(),
            Some(b) => gt.iter().map(|&x| project(b, self.sec.eta(), x)).collect(),
        }
    }

    /// dP/dγ̃ of the current stage (1 without a projection).
    fn project_slope(&self, gt: &[f64]) -> Vec<f64> {
        match self.sec.stage_beta(self.stage) {
            None => vec![1.0; gt.len()],
            Some(b) => gt
                .iter()
                .map(|&x| project_prime(b, self.sec.eta(), x))
                .collect(),
        }
    }

    /// The physical density γ̄ = P(W γ) of the design cells.
    pub fn physical(&self) -> Vec<f64> {
        self.project_all(&self.smooth())
    }

    /// χ per cell in the momentum rows: the bodies plus χ(γ̃) in the
    /// design region (capped at 1).
    pub fn chi(&self) -> Vec<f64> {
        let mut out = self.base.clone();
        let q = self.q();
        for (&c, &g) in self.cells.iter().zip(&self.physical()) {
            out[c] = (out[c] + chi(q, g)).min(1.0);
        }
        out
    }

    /// The solid fraction for the output: the bodies plus 1 − γ̃.
    pub fn solid(&self) -> Vec<f64> {
        let mut out = self.base.clone();
        for (&c, &g) in self.cells.iter().zip(&self.physical()) {
            out[c] = (out[c] + 1.0 - g).min(1.0);
        }
        out
    }

    /// The sink μ χ V / K per cell.
    pub fn sink(&self, geo: &Geometry) -> Vec<f64> {
        self.chi()
            .iter()
            .zip(&geo.cell_volume)
            .map(|(x, v)| self.mu_k * x * v)
            .collect()
    }

    /// The design part of χ per cell (0 outside the design region), for
    /// the force on the design.
    pub fn design_chi(&self, nc: usize) -> Vec<f64> {
        let mut out = vec![0.0; nc];
        let q = self.q();
        for (&c, &g) in self.cells.iter().zip(&self.physical()) {
            out[c] = chi(q, g);
        }
        out
    }

    /// True when a design update is due at flow iteration `it` (`flow_done`:
    /// the flow has converged for the current design).
    pub fn due(&self, it: usize, flow_done: bool) -> bool {
        !self.finished && (flow_done || it >= self.last + self.sec.every())
    }

    /// ∂Φ/∂γ of the design variables at the velocity `u` (self-adjoint
    /// form, exact for Stokes flow), through the filter.
    pub fn gradient(&self, u: &foehncraft_fv::disc::Soa3) -> Vec<f64> {
        let q = self.q();
        let gt = self.smooth();
        let gp = self.project_all(&gt);
        let slope = self.project_slope(&gt);
        let dt: Vec<f64> = self
            .cells
            .iter()
            .zip(&gp)
            .zip(&self.vol)
            .zip(&slope)
            .map(|(((&c, &g), &v), &sl)| {
                let w = u.get(c);
                self.mu_k * chi_prime(q, g) * (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]) * v * sl
            })
            .collect();
        self.pull(&dt)
    }

    /// Fluid volume of the design region over its volume.
    pub fn fluid_fraction(&self) -> f64 {
        self.physical()
            .iter()
            .zip(&self.vol)
            .map(|(g, v)| g * v)
            .sum::<f64>()
            / self.region
    }

    fn grey(&self) -> f64 {
        self.physical()
            .iter()
            .zip(&self.vol)
            .map(|(g, v)| 4.0 * g * (1.0 - g) * v)
            .sum::<f64>()
            / self.region
    }

    /// One MMA iteration (T1b, D386) from the power `phi` and its gradient
    /// `df`, and the gradient `dv` of the fluid volume: the power at a volume
    /// of `fluid_fraction`, or the volume at a power of `power_limit`.
    /// Functions are scaled to order one (Φ by its value at the first update
    /// of the stage; the constraints by their limits).
    fn mma_update(&mut self, phi: f64, df: &[f64], dv: &[f64]) -> Vec<f64> {
        let n = self.gamma.len();
        if self.mma.is_none() || self.in_stage == 0 {
            let opt = foehncraft_opt::Options {
                move_limit: self.sec.move_limit(),
                ..foehncraft_opt::Options::default()
            };
            self.mma = Some(foehncraft_opt::Mma::new(
                vec![GAMMA_MIN; n],
                vec![1.0; n],
                1,
                &opt,
            ));
            self.phi_ref = phi.max(f64::MIN_POSITIVE);
        }
        let volume = self.fluid_fraction() * self.region;
        let scale = |v: &[f64], k: f64| v.iter().map(|x| x * k).collect::<Vec<f64>>();
        let (f0, df0, g, dg) = if self.sec.objective.as_deref() == Some("volume") {
            let limit = self.sec.power_limit.unwrap_or(1.0);
            (
                volume / self.region,
                scale(dv, 1.0 / self.region),
                phi / limit - 1.0,
                scale(df, 1.0 / limit),
            )
        } else {
            let target = self.sec.fluid_fraction * self.region;
            (
                phi / self.phi_ref,
                scale(df, 1.0 / self.phi_ref),
                volume / target - 1.0,
                scale(dv, 1.0 / target),
            )
        };
        let mut mma = self.mma.take().expect("the MMA state was just made");
        let new = mma.step(&self.gamma, f0, &df0, &[g], &[dg]);
        self.mma = Some(mma);
        new
    }

    /// The design update at flow iteration `it` from the state `st`;
    /// returns the log line.
    pub fn update(&mut self, st: &crate::simplec::State, mesh: &Mesh, it: usize) -> String {
        let phi = power(st, mesh, self.rho);
        let df = self.gradient(&st.u);
        if self.done == 0 {
            self.first_gradient = df.iter().sum();
        }
        // ∂V/∂γ through the projection and the filter
        let slope = self.project_slope(&self.smooth());
        let dv = self.pull(
            &self
                .vol
                .iter()
                .zip(&slope)
                .map(|(v, sl)| v * sl)
                .collect::<Vec<_>>(),
        );
        let new: Vec<f64> = if self.sec.optimiser.as_deref() == Some("mma") {
            self.mma_update(phi, &df, &dv)
        } else {
            let m = self.sec.move_limit();
            let target = self.sec.fluid_fraction * self.region;
            let step = |lambda: f64| -> Vec<f64> {
                self.gamma
                    .iter()
                    .zip(&df)
                    .zip(&dv)
                    .map(|((&g, &d), &v)| {
                        let b = (-d).max(0.0) / (lambda * v);
                        let g1 = g * b.sqrt();
                        g1.clamp((g - m).max(GAMMA_MIN), (g + m).min(1.0))
                    })
                    .collect()
            };
            let volume = |g: &[f64]| -> f64 {
                self.project_all(&self.smooth_of(g))
                    .iter()
                    .zip(&self.vol)
                    .map(|(a, v)| a * v)
                    .sum()
            };
            // bisection on λ in log space: the volume falls as λ grows
            let scale = df
                .iter()
                .map(|d| d.abs())
                .fold(0.0f64, f64::max)
                .max(f64::MIN_POSITIVE);
            let (mut lo, mut hi) = (scale * 1e-12, scale * 1e12);
            for _ in 0..200 {
                let mid = (lo * hi).sqrt();
                if volume(&step(mid)) > target {
                    lo = mid;
                } else {
                    hi = mid;
                }
                if hi / lo < 1.0 + 1e-12 {
                    break;
                }
            }
            step((lo * hi).sqrt())
        };
        let change = new
            .iter()
            .zip(&self.gamma)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        self.gamma = new;
        let (fluid_fraction, grey, stage) = (self.fluid_fraction(), self.grey(), self.stage + 1);
        self.done += 1;
        self.in_stage += 1;
        self.last = it;
        let settled = change < self.sec.change();
        let stage_done = settled || self.in_stage >= self.sec.stage_designs(self.stage);
        let last_stage = self.stage + 1 >= self.sec.n_stages();
        let mut advanced = None;
        if stage_done && !last_stage && self.done < self.sec.designs() {
            self.stage += 1;
            self.in_stage = 0;
            advanced = Some(self.stage + 1);
        }
        self.converged = settled && last_stage;
        self.finished = (stage_done && last_stage) || self.done >= self.sec.designs();
        let row = DesignRow {
            design: self.done,
            iteration: it,
            objective: phi,
            fluid_fraction,
            change,
            grey,
            stage,
        };
        let line = format!(
            "topology design {}: Φ = {:.6e} W, fluid {:.4}, change {:.3e}, grey {:.3}{}",
            row.design,
            row.objective,
            row.fluid_fraction,
            row.change,
            row.grey,
            if let Some(k) = advanced {
                format!(" (stage {k} of {} next)", self.sec.n_stages())
            } else if self.finished {
                if self.converged {
                    " (converged; the flow now converges on this design)".to_string()
                } else {
                    " (the most design updates; the flow now converges on this design)".to_string()
                }
            } else {
                String::new()
            }
        );
        self.history.push(row);
        line
    }

    /// `topology.csv`.
    pub fn csv(&self, case: &str) -> String {
        let mut s = crate::csvhead::Header::new(
            "topology",
            case,
            "design,iteration,objective,fluid_fraction,change,grey,stage",
        )
        .solve(crate::csvhead::Solve::Steady)
        .value(
            "about",
            crate::csvhead::toml_str(
                "topology search (L13 stage 1, D226): one row per design update",
            ),
        )
        .text();
        for r in &self.history {
            let _ = writeln!(
                s,
                "{},{},{:e},{:e},{:e},{:e},{}",
                r.design, r.iteration, r.objective, r.fluid_fraction, r.change, r.grey, r.stage
            );
        }
        s
    }

    /// The summary, with Φ of the final state and the surface.
    pub fn report(
        &self,
        objective: f64,
        surface: &foehncraft_mesh::isosurface::Surface,
    ) -> TopologyReport {
        TopologyReport {
            designs: self.done,
            converged: self.converged,
            objective,
            first_objective: self.history.first().map_or(objective, |r| r.objective),
            fluid_fraction: self.fluid_fraction(),
            grey: self.grey(),
            first_gradient: self.first_gradient,
            cells: self.cells.len(),
            triangles: surface.triangles.len(),
            surface_area: surface.area(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolation_and_its_derivative() {
        let q = 0.1;
        assert!((chi(q, 1.0)).abs() < 1e-15);
        assert!((chi(q, 0.0) - 1.0).abs() < 1e-15);
        for g in [0.01, 0.3, 0.7, 0.99] {
            let h = 1e-6;
            let fd = (chi(q, g + h) - chi(q, g - h)) / (2.0 * h);
            assert!((fd - chi_prime(q, g)).abs() < 1e-6 * fd.abs(), "{g}");
        }
    }

    #[test]
    fn filter_keeps_constants_and_its_transpose_is_exact() {
        let x: Vec<[f64; 3]> = (0..30)
            .map(|i| [(i % 6) as f64 * 0.1, (i / 6) as f64 * 0.1, 0.0])
            .collect();
        let v: Vec<f64> = (0..30).map(|i| 1.0 + 0.01 * i as f64).collect();
        let f = Filter::hat(&x, &v, 0.25);
        let one = f.apply(&vec![0.7; 30]);
        assert!(one.iter().all(|a| (a - 0.7).abs() < 1e-14));
        // ⟨W a, b⟩ = ⟨a, Wᵀ b⟩
        let a: Vec<f64> = (0..30).map(|i| ((i * 7) % 11) as f64).collect();
        let b: Vec<f64> = (0..30).map(|i| ((i * 5) % 13) as f64).collect();
        let l: f64 = f.apply(&a).iter().zip(&b).map(|(p, q)| p * q).sum();
        let r: f64 = a.iter().zip(&f.transpose(&b)).map(|(p, q)| p * q).sum();
        assert!((l - r).abs() < 1e-12 * l.abs());
    }

    /// A 2D box mesh of n × n cells (one layer thick) and its geometry.
    fn box_mesh(n: usize) -> (Mesh, Geometry) {
        use foehncraft_mesh::generate::{BoxSpec, Kind};
        let mut spec = BoxSpec::new(Kind::Hex, 2, [n, n, 1]);
        spec.upper = [1.0, 1.0, 0.1];
        let mesh = spec.generate().unwrap();
        let geo = Geometry::compute(&mesh);
        (mesh, geo)
    }

    fn helmholtz(mesh: &Mesh, geo: &Geometry, cells: &[usize], r: f64, fluid: bool) -> Filter {
        let vol: Vec<f64> = cells.iter().map(|&c| geo.cell_volume[c]).collect();
        Filter::Pde(Box::new(Helmholtz::build(cells, mesh, geo, &vol, r, fluid)))
    }

    #[test]
    fn helmholtz_filter_keeps_constants_conserves_volume_and_its_transpose_is_exact() {
        let (mesh, geo) = box_mesh(12);
        let cells: Vec<usize> = (0..mesh.n_cells).collect();
        let f = helmholtz(&mesh, &geo, &cells, 0.1, false);
        let n = cells.len();
        let one = f.apply(&vec![0.7; n]);
        assert!(one.iter().all(|a| (a - 0.7).abs() < 1e-10), "constant");
        let a: Vec<f64> = (0..n).map(|i| ((i * 7) % 11) as f64).collect();
        let b: Vec<f64> = (0..n).map(|i| ((i * 5) % 13) as f64).collect();
        let wa = f.apply(&a);
        // zero flux: the volume integral is kept
        let vol: Vec<f64> = cells.iter().map(|&c| geo.cell_volume[c]).collect();
        let (v0, v1): (f64, f64) = (
            a.iter().zip(&vol).map(|(x, v)| x * v).sum(),
            wa.iter().zip(&vol).map(|(x, v)| x * v).sum(),
        );
        assert!((v0 - v1).abs() < 1e-10 * v0.abs(), "{v0} {v1}");
        // ⟨W a, b⟩ = ⟨a, Wᵀ b⟩
        let l: f64 = wa.iter().zip(&b).map(|(p, q)| p * q).sum();
        let r: f64 = a.iter().zip(&f.transpose(&b)).map(|(p, q)| p * q).sum();
        assert!((l - r).abs() < 1e-9 * l.abs(), "{l} {r}");
    }

    #[test]
    fn helmholtz_filter_spreads_a_spike_and_holds_the_fluid_edge() {
        let (mesh, geo) = box_mesh(20);
        let cells: Vec<usize> = (0..mesh.n_cells).collect();
        let n = cells.len();
        let h = 0.05;
        let mut spike = vec![0.0; n];
        let mid = (0..n)
            .min_by(|&i, &j| {
                let d = |k: usize| {
                    (geo.cell_centroid[k][0] - 0.5).powi(2)
                        + (geo.cell_centroid[k][1] - 0.5).powi(2)
                };
                d(i).total_cmp(&d(j))
            })
            .unwrap();
        spike[mid] = 1.0;
        let w = helmholtz(&mesh, &geo, &cells, 2.0 * h, false).apply(&spike);
        assert!(w[mid] < 0.5 && w[mid] > 0.0, "{}", w[mid]);
        let wide = w.iter().filter(|&&a| a > 1e-3).count();
        assert!(
            wide > 9,
            "the spike must reach beyond its neighbours: {wide}"
        );
        assert!(w.iter().all(|&a| a >= -1e-12), "positive filter");
        // a design box in the middle, fluid held outside: the constant 1
        // stays 1 and solid is not glued to the edge
        let inner: Vec<usize> = (0..n)
            .filter(|&k| {
                let x = geo.cell_centroid[k];
                x[0] > 0.3 && x[0] < 0.7 && x[1] > 0.3 && x[1] < 0.7
            })
            .collect();
        let f = helmholtz(&mesh, &geo, &inner, 2.0 * h, true);
        let one = f.apply(&vec![1.0; inner.len()]);
        assert!(one.iter().all(|a| (a - 1.0).abs() < 1e-10));
        let zero = f.apply(&vec![0.0; inner.len()]);
        let edge = zero.iter().cloned().fold(0.0f64, f64::max);
        assert!(edge > 0.05, "fluid reaches into the region: {edge}");
        assert!(zero.iter().all(|&a| (0.0..1.0).contains(&a)));
    }

    #[test]
    fn extrusion_columns_are_constant_and_the_transpose_is_exact() {
        use foehncraft_mesh::generate::{BoxSpec, Kind};
        let mut spec = BoxSpec::new(Kind::Hex, 3, [4, 3, 5]);
        spec.upper = [1.0, 0.75, 1.25];
        let mesh = spec.generate().unwrap();
        let geo = Geometry::compute(&mesh);
        let cells: Vec<usize> = (0..mesh.n_cells).collect();
        let vol: Vec<f64> = cells.iter().map(|&c| geo.cell_volume[c]).collect();
        let x: Vec<[f64; 3]> = cells.iter().map(|&c| geo.cell_centroid[c]).collect();
        let sec = TopologySection {
            lower: [0.0, 0.0, 0.0],
            upper: [1.0, 0.75, 1.25],
            ..TopologySection::default()
        };
        let cols = Columns::new(&x, &vol, "z", &sec);
        assert_eq!(cols.volume.len(), 12, "4 × 3 columns of 5 cells");
        let f = helmholtz(&mesh, &geo, &cells, 0.3, true);
        let g: Vec<f64> = (0..12).map(|i| ((i * 7) % 11) as f64 / 11.0).collect();
        let s = cols.smooth(&f, &vol, &g);
        // constant along every column, whatever the filter does at the faces
        for (i, &k) in cols.var.iter().enumerate() {
            let first = cols.var.iter().position(|&j| j == k).unwrap();
            assert!((s[i] - s[first]).abs() < 1e-14, "cell {i}");
        }
        // ⟨S g, y⟩ = ⟨g, Sᵀ y⟩
        let y: Vec<f64> = (0..cells.len()).map(|i| ((i * 5) % 13) as f64).collect();
        let l: f64 = s.iter().zip(&y).map(|(a, b)| a * b).sum();
        let r: f64 = g
            .iter()
            .zip(&cols.pull(&f, &vol, &y))
            .map(|(a, b)| a * b)
            .sum();
        assert!((l - r).abs() < 1e-9 * l.abs().max(1.0), "{l} {r}");
    }

    #[test]
    fn projection_and_its_derivative() {
        for (beta, eta) in [(1.0, 0.5), (8.0, 0.5), (4.0, 0.3)] {
            assert!(project(beta, eta, 0.0).abs() < 1e-14);
            assert!((project(beta, eta, 1.0) - 1.0).abs() < 1e-14);
            for x in [0.05, 0.3, 0.5, 0.8] {
                let h = 1e-6;
                let fd = (project(beta, eta, x + h) - project(beta, eta, x - h)) / (2.0 * h);
                assert!((fd - project_prime(beta, eta, x)).abs() < 1e-6 * fd.abs().max(1e-3));
            }
        }
        assert!((project(8.0, 0.5, 0.5) - 0.5).abs() < 1e-14);
        // steeper: closer to a step
        assert!(project(40.0, 0.5, 0.6) > project(4.0, 0.5, 0.6));
        assert!(project(40.0, 0.5, 0.4) < project(4.0, 0.5, 0.4));
    }
}
