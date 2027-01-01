//! The incompressible flow solver state and the steady algorithm: SIMPLEC
//! (Van Doormaal & Raithby 1984), or SIMPLE (Patankar & Spalding 1972), on
//! the collocated, cell-centred grid with the Rhie–Chow face mass flux (D19,
//! D27). The transient PISO algorithm on the same state is in
//! [`crate::transient`].
//!
//! One outer iteration:
//!
//! 1. boundary values of velocity and pressure (extrapolated, symmetry,
//!    from the face flux or the total pressure) from the current fields;
//! 2. least-squares gradients of u, v, w and p (D24), limiters (D25);
//! 3. the relaxation term of the Rhie–Chow flux from the current fields,
//!    (1 − α_u)(ṁ_f − ρ ū_f·S);
//! 4. momentum: face coefficients, one matrix for the three components
//!    (relaxed with α_u), BiCGStab with Jacobi (D36) per component;
//! 5. predicted mass flux ṁ*_f by Rhie–Chow (relaxation independent: the
//!    converged result does not depend on α_u, Majumdar 1988);
//! 6. pressure correction: Σ c_f (p'_P − p'_N) = −Σ ±ṁ*_f with
//!    c_f = ρ D̄^C_f |S|²/(d·S), D^C = V / (a_P/α_u − Σ|a_N|) (SIMPLEC) or
//!    V / (a_P/α_u) (SIMPLE); CG with the smoothed-aggregation multigrid of
//!    stage 3 (D35), the hierarchy rebuilt every `amg_rebuild` iterations;
//! 7. corrections: ṁ_f −= c_f (p'_N − p'_P) (so the face fluxes satisfy
//!    continuity to the tolerance of the pressure solve), u −= D^C ∇p',
//!    p += α_p p'.
//!
//! The algorithm is a sequence of operations of a [`FlowDevice`]: the CPU
//! device runs the single-source bodies of `foehncraft_kernels::flow` in
//! threaded loops, the CUDA device the same bodies on the GPU. Each output
//! is written by one index, so the result does not depend on the number of
//! threads (D31).
//!
//! Residuals (dimensionless, per outer iteration, before the solves):
//! momentum ‖b − A u_i‖₂ / ‖a_P u‖₂ per component with ‖a_P u‖ over all
//! three components, continuity ‖Σ_f ±ṁ*_f‖₂ / ‖Σ_f |ṁ_f|‖₂ (net outflow
//! of the predicted fluxes over the cell throughflow).

use crate::bc::BoundaryArrays;
use crate::device::{
    self, BlendFaceArgs, BoundaryArgs, Buf, Buf3, Eps2, FlowDevice, FluxArgs, Lsq, Mask,
    MomentumFaceArgs, MomentumRowArgs, Setup, TimeTerms,
};
use crate::hostloop;
use crate::scalar::MeltDrag;
use anyhow::{Context as _, Result};
use foehncraft_fv::amg::AmgSettings;
use foehncraft_fv::disc::{Discretisation, Soa3};
use foehncraft_fv::problem::{Boundary, BoundaryKind, Problem};
use foehncraft_fv::solver::{self, LimiterKind, Preconditioner, Scheme};
use foehncraft_kernels::flow as k;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::time::Instant;

pub use crate::device::cpu::SERIAL_BELOW;

/// Pressure–velocity algorithm.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Algorithm {
    /// SIMPLEC (Van Doormaal & Raithby 1984), steady.
    #[default]
    Simplec,
    /// SIMPLE (Patankar & Spalding 1972), steady.
    Simple,
    /// PISO (Issa 1986), transient: per time step a momentum predictor and
    /// `correctors` pressure corrections, optionally repeated in
    /// `outer_iterations` (a PIMPLE-type loop).
    Piso,
    /// Coupled (L11), steady: the momentum and continuity equations of an
    /// outer iteration are solved as one linear system for the increments
    /// of the velocity and the pressure ([`crate::coupled`]).
    Coupled,
}

/// Gradient of the pressure (D24, D50), used in the momentum source
/// −∇p V, the Rhie–Chow flux, the extrapolated boundary pressures and the
/// velocity correction.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum PressureGradient {
    /// Weighted least squares (D24), the stencil points of walls and
    /// symmetry planes projected onto the face normal (zero normal
    /// gradient there).
    #[default]
    LeastSquares,
    /// Gauss: the face sum (1/V) Σ_f p_f S_f, p_f = w p_P + (1 − w) p_N on
    /// interior faces and the boundary pressure on boundary faces. Robust on
    /// tetrahedra with skewed faces, where least squares can make the steady
    /// iteration diverge; exact for a linear pressure only where faces are
    /// not skewed. The wall and inlet pressure, extrapolated with the
    /// gradient of the last iteration, is the cell value in the cells where
    /// that extrapolation would feed back on the gradient by
    /// [`WALL_FEEDBACK_LIMIT`] or more ([`wall_feedback`], D478).
    Gauss,
}

impl PressureGradient {
    /// Name used in case files.
    pub fn name(self) -> &'static str {
        match self {
            Self::LeastSquares => "least-squares",
            Self::Gauss => "gauss",
        }
    }
}

/// Face velocity of the Rhie–Chow mass flux (D50).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum FaceVelocity {
    /// Linear interpolation to the point of the line P–N nearest the face
    /// plane, moved to the face centroid with the interpolated cell
    /// gradient: w u_P + (1 − w) u_N + ∇ū_f·(x_f − x_w).
    #[default]
    Interpolated,
    /// The mean of the two limited extrapolations to the face centroid,
    /// w (u_P + ψ_P ∇u_P·r_P) + (1 − w)(u_N + ψ_N ∇u_N·r_N), with the
    /// limiter ψ of the velocity (Venkatakrishnan when none is set). Exact
    /// for a linear velocity like the interpolated form, but the face value
    /// stays between the values the two cells see: on a skewed face
    /// (‖x_f − x_w‖ as long as the centroid distance) the shift with the
    /// unlimited gradient feeds a velocity mode back into continuity with a
    /// gain above one.
    Bounded,
}

impl FaceVelocity {
    /// Name used in case files.
    pub fn name(self) -> &'static str {
        match self {
            Self::Interpolated => "interpolated",
            Self::Bounded => "bounded",
        }
    }
}

/// Time-step term of the Rhie–Chow mass flux (D27, step 37 LES0).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum RhieChow {
    /// The form whose converged result does not depend on Δt or on the
    /// relaxation (D27): the old-level term γ_f Y_f keeps the pressure
    /// smoothing at its steady size. Right for RANS; in LES its numerical
    /// dissipation does not fall with Δt.
    #[default]
    StepIndependent,
    /// The plain transient form: D includes the time term and the old-level
    /// term is dropped, so the pressure smoothing, and the kinetic energy
    /// it dissipates, scales with Δt (LES; transient runs only; results
    /// then depend on Δt at a steady state).
    Transient,
}

/// The transposed part ∇·[μ_eff (∇u)ᵀ] of the viscous stress in turbulent
/// flow (stage 6 specification 2.4), explicit (D50).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum TransposedStress {
    /// −Σ_f μ_f (∇u)ᵀ_f·S_f with the interpolated cell gradients.
    #[default]
    Full,
    /// Without the trace: −Σ_f μ_f ((∇u)ᵀ_f − (∇·u)_f I)·S_f. The same term
    /// where ∇·u = 0; discretely it drops the grad-div part μ ∇(∇·u),
    /// which the cell gradients of tetrahedra do not make zero and which,
    /// explicit and as large as the implicit Laplacian where the eddy
    /// viscosity is large, amplifies a velocity mode and with it k.
    TraceFree,
}

impl TransposedStress {
    /// Name used in case files.
    pub fn name(self) -> &'static str {
        match self {
            Self::Full => "full",
            Self::TraceFree => "trace-free",
        }
    }
}

/// Cell-quality remediation (D50).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Remediation {
    /// On a mesh with faces whose skewness exceeds `skewness_limit`: the
    /// Gauss pressure gradient, for a second-order convection scheme
    /// without a limiter the Venkatakrishnan limiter, and the bounded face
    /// velocity of the mass flux; reported in the log,
    /// `flow.md` and `result.json`. A mesh without such faces runs the
    /// schemes as set.
    #[default]
    Auto,
    /// Run the schemes as set on every mesh.
    Off,
}

/// The pressure corrector of PISO (`solver.corrector`).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum PisoCorrector {
    /// `simplec` with outer iterations (`outer_iterations` > 1), `issa` for
    /// plain PISO and in cases where something melts.
    #[default]
    Auto,
    /// Issa's corrector: D = V/(a_P/α) and the neighbour correction
    /// H(u')/a_P between two correctors. It damps more in plain PISO
    /// (Crank–Nicolson at Courant number 4 settles with it), but where a_P
    /// is almost all neighbour coupling (thin wedge cells about an axis at
    /// high viscosity) the pressure can grow from one outer iteration to the
    /// next.
    Issa,
    /// The SIMPLEC form: D^C = V/(a_P/α − Σ|a_N|) and the neighbour
    /// correction Σ_N |a_N| (u'_N − u'_P)/a_P; stable on such cells with
    /// outer iterations.
    Simplec,
}

/// The change of `remedied` for the kinetic-energy-preserving convection
/// (D174): the Gauss pressure gradient in place of least squares.
pub const KEP_GAUSS: &str =
    "solver.pressure_gradient: \"least-squares\" -> \"gauss\" (kinetic_energy_preserving)";

/// The largest face skewness up to which the kinetic-energy-preserving
/// convection keeps the least-squares pressure gradient (D174): meshes of
/// hexahedra, uniform or stretched, have none.
pub const KEP_SKEWNESS: f64 = 0.01;

/// The cell-quality remediation of a run (D50): what the mesh check found
/// and what was changed.
#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct RemediationReport {
    /// The skewness limit of the check.
    pub skewness_limit: f64,
    /// Interior faces whose skewness exceeds the limit.
    pub skewed_faces: usize,
    /// Cells with such a face.
    pub poor_cells: usize,
    /// Largest face skewness of the mesh.
    pub max_skewness: f64,
    /// Changes of the schemes, `key: old -> new`; empty with
    /// `remediation = "off"` or when the case already uses them.
    pub changes: Vec<String>,
    /// Boundary cells whose wall and inlet pressure the Gauss pressure
    /// gradient takes as the cell value (D478): the feedback of the
    /// extrapolated pressure, [`wall_feedback`], is at least
    /// [`WALL_FEEDBACK_LIMIT`] there. Zero with the least-squares gradient.
    pub wall_cells: usize,
    /// Cells whose velocities the limiter and the bounded face velocity of
    /// `changes` act on (D609, [`limited_cells`]); in all others both are
    /// the linear reconstruction. All cells where the case sets one of the
    /// two itself, zero without a limiter in `changes`.
    pub limited_cells: usize,
}

impl RemediationReport {
    /// Where the limiter of the changes acts, for the end of their list.
    pub(crate) fn limited(&self) -> String {
        match self.limited_cells {
            0 => String::new(),
            n => format!("; the velocities are limited in {n} cells"),
        }
    }
}

/// The per-face convection blend of the momentum equations (D174): the
/// device buffers of its mesh-quality field and of the wiggle sensor's
/// output.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FaceBlend {
    /// The settings the buffers were made for.
    key: FaceBlendKey,
    /// The central fraction per face from the mesh quality (all faces).
    quality: Option<Buf>,
    /// The central fraction per face with the wiggle sensor.
    field: Option<Buf>,
}

/// The settings a [`FaceBlend`] depends on (the schedule may change them).
#[derive(Debug, Clone, Copy, PartialEq)]
struct FaceBlendKey {
    blending: Blending,
    numbers: [u64; 6],
}

impl FaceBlendKey {
    fn of(m: &MomentumSettings) -> Self {
        Self {
            blending: m.blending,
            numbers: [
                m.central_blending.to_bits(),
                m.blending_upwind.to_bits(),
                m.blending_skewness[0].to_bits(),
                m.blending_skewness[1].to_bits(),
                m.blending_non_orthogonality[0].to_bits(),
                m.blending_non_orthogonality[1].to_bits(),
            ],
        }
    }
}

/// Face non-orthogonality (degrees): the angle between the face area
/// vector and the line from the owner centroid to the neighbour centroid;
/// per interior face.
pub fn face_non_orthogonality(d: &Discretisation) -> Vec<f64> {
    let c = &d.cell_centroid;
    let a = &d.face_area;
    (0..d.n_interior)
        .map(|f| {
            let p = d.owner[f] as usize;
            let xn = d.neighbour_centroid(f);
            let dd = [xn[0] - c.x[p], xn[1] - c.y[p], xn[2] - c.z[p]];
            let s = [a.x[f], a.y[f], a.z[f]];
            let ds = dd[0] * s[0] + dd[1] * s[1] + dd[2] * s[2];
            let nd = (dd[0] * dd[0] + dd[1] * dd[1] + dd[2] * dd[2]).sqrt();
            let ns = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if nd * ns > 0.0 {
                (ds / (nd * ns)).clamp(-1.0, 1.0).acos().to_degrees()
            } else {
                0.0
            }
        })
        .collect()
}

/// The central fraction per face (all faces; boundary faces
/// `central_blending`) of `blending = "mesh-quality"` (D174): the share
/// `blending_upwind` r of `central_blending` becomes linear upwind, r the
/// larger of the two ramps from 0 at the start to 1 at the full value of
/// the face skewness and of the non-orthogonality.
pub fn quality_central(d: &Discretisation, m: &MomentumSettings) -> Vec<f64> {
    let ramp = |q: f64, [a, b]: [f64; 2]| ((q - a) / (b - a)).clamp(0.0, 1.0);
    let skew = face_skewness(d);
    let angle = face_non_orthogonality(d);
    let mut v = vec![m.central_blending; d.n_faces];
    for f in 0..d.n_interior {
        let r =
            ramp(skew[f], m.blending_skewness).max(ramp(angle[f], m.blending_non_orthogonality));
        v[f] = m.central_blending * (1.0 - m.blending_upwind * r);
    }
    v
}

/// The log line of the per-face convection blend (D174): the faces with
/// an upwind share, the mean and smallest central fraction, and the
/// quality percentiles (50, 90, 99 %) that the ramps read; `None` with
/// `blending = "constant"` or another scheme than `central`.
pub fn blend_report(d: &Discretisation, m: &MomentumSettings) -> Option<String> {
    if m.scheme != Scheme::Central || m.blending == Blending::Constant {
        return None;
    }
    let pct = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        let at = |q: f64| {
            v.get(((v.len() as f64 - 1.0) * q).round() as usize)
                .copied()
        };
        format!(
            "{:.3}/{:.3}/{:.3}",
            at(0.5).unwrap_or(0.0),
            at(0.9).unwrap_or(0.0),
            at(0.99).unwrap_or(0.0)
        )
    };
    let mut text = format!(
        "Convection blend (D174): blending = \"{}\", central_blending {}, blending_upwind {}",
        m.blending.name(),
        m.central_blending,
        m.blending_upwind
    );
    if m.blending.quality() {
        let c = quality_central(d, m);
        let c = &c[..d.n_interior];
        let upwind = c.iter().filter(|&&x| x < m.central_blending).count();
        let mean = c.iter().sum::<f64>() / c.len().max(1) as f64;
        let least = c.iter().copied().fold(f64::INFINITY, f64::min);
        text += &format!(
            "; mesh-quality: {upwind} of {} interior faces with an upwind share, central \
             fraction mean {mean:.4} and smallest {least:.4}; face skewness 50/90/99 % {} \
             (ramp {:?}), non-orthogonality {} deg (ramp {:?})",
            d.n_interior,
            pct(face_skewness(d)),
            m.blending_skewness,
            pct(face_non_orthogonality(d)),
            m.blending_non_orthogonality
        );
    }
    if m.blending.wiggle() {
        text += &format!(
            "; wiggle sensor in every momentum assembly (threshold {})",
            m.wiggle_threshold
        );
    }
    Some(text)
}

/// Face skewness (D50, as the mesh quality report): the distance between
/// the face centroid and the point where the line through the two cell
/// centroids crosses the face plane, over that distance; per interior
/// face.
pub fn face_skewness(d: &Discretisation) -> Vec<f64> {
    let c = &d.cell_centroid;
    let fc = &d.face_centroid;
    let a = &d.face_area;
    // two cells that share several faces (merged cut cells, L13 D228): the
    // flux sees one face, the pieces' summed area vector at their area
    // centroid (`Discretisation::new`); a small piece nearly parallel to
    // the centroid distance alone would count as badly skewed
    let same = |f: usize, g: usize| {
        g < d.periodic
            && f < d.periodic
            && d.owner[f] == d.owner[g]
            && d.neighbour[f] == d.neighbour[g]
    };
    (0..d.n_interior)
        .map(|f| {
            let p = d.owner[f] as usize;
            let xp = [c.x[p], c.y[p], c.z[p]];
            let xn = d.neighbour_centroid(f);
            let dd = [xn[0] - xp[0], xn[1] - xp[1], xn[2] - xp[2]];
            let (mut lo, mut hi) = (f, f + 1);
            while lo > 0 && same(f, lo - 1) {
                lo -= 1;
            }
            while hi < d.n_interior && same(f, hi) {
                hi += 1;
            }
            let mut s = [0.0; 3];
            for g in lo..hi {
                s[0] += a.x[g];
                s[1] += a.y[g];
                s[2] += a.z[g];
            }
            // the centroid of the pieces projected onto the pair's plane
            // (`foehncraft_fv::disc::pair_centroid`)
            let (mut xm, mut w) = ([fc.x[f], fc.y[f], fc.z[f]], 0.0);
            if hi - lo > 1 {
                let sn = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                let mut x = [0.0; 3];
                for g in lo..hi {
                    let ag = ((a.x[g] * s[0] + a.y[g] * s[1] + a.z[g] * s[2]) / sn).max(0.0);
                    x[0] += ag * fc.x[g];
                    x[1] += ag * fc.y[g];
                    x[2] += ag * fc.z[g];
                    w += ag;
                }
                if w > 0.0 {
                    xm = [x[0] / w, x[1] / w, x[2] / w];
                }
            }
            let r = [xm[0] - xp[0], xm[1] - xp[1], xm[2] - xp[2]];
            let t = (r[0] * s[0] + r[1] * s[1] + r[2] * s[2])
                / (dd[0] * s[0] + dd[1] * s[1] + dd[2] * s[2]);
            let e = [t * dd[0] - r[0], t * dd[1] - r[1], t * dd[2] - r[2]];
            ((e[0] * e[0] + e[1] * e[1] + e[2] * e[2])
                / (dd[0] * dd[0] + dd[1] * dd[1] + dd[2] * dd[2]))
                .sqrt()
        })
        .collect()
}

/// The faces with a skewness above `lim` and the cells next to them (the
/// numbers of the remediation report, D50).
pub(crate) fn skew_counts(disc: &Discretisation, skew: &[f64], lim: f64) -> (usize, usize) {
    let mut poor = vec![false; disc.n_cells];
    let mut skewed_faces = 0;
    for (f, &v) in skew.iter().enumerate() {
        if v > lim {
            skewed_faces += 1;
            // (on ranks the owner of a processor face may be a halo cell)
            for c in [disc.owner[f] as usize, disc.neighbour[f] as usize] {
                if c < disc.n_cells {
                    poor[c] = true;
                }
            }
        }
    }
    (skewed_faces, poor.iter().filter(|&&p| p).count())
}

/// Skewness of a face from which its cells are limited once the remediation
/// (D50) switches the limiter on ([`limited_cells`]).
pub const LIMITED_SKEWNESS: f64 = 0.5;

/// ε² of the Venkatakrishnan limiter that leaves a slope as it is (ψ = 1 to
/// the last digit for any velocity).
const UNLIMITED: f64 = 1e30;

/// The cells that the limiter of the remediation acts on (D609): the
/// cells with five faces or fewer (tetrahedra, pyramids, prisms), those
/// beside a face with a skewness above `lim`, and the neighbours of both.
///
/// Limited in all cells, a handful of poor faces changed the whole flow: on
/// the polyhedra of a pipe junction the pressure drop fell by 8 to 10 % on
/// 87 000 and on 178 000 cells alike. Limited in the poor cells alone, the run
/// diverges, and on raw tetrahedra also with their neighbours; hexahedra
/// and polyhedra away from the poor faces do not need it.
pub fn limited_cells(
    d: &Discretisation,
    skew: &[f64],
    lim: f64,
    ranks: Option<&foehncraft_mesh::decompose::Ranks>,
) -> Vec<bool> {
    let n = d.cell_centroid.x.len();
    // (one number per own and halo cell, for the exchange between ranks)
    let mut mark = vec![0.0f64; n];
    for c in 0..d.n_cells {
        if d.cell_ptr[c + 1] - d.cell_ptr[c] <= 5 {
            mark[c] = 1.0;
        }
    }
    let pair = |f: usize| [d.owner[f] as usize, d.neighbour[f] as usize];
    for (f, &v) in skew.iter().enumerate() {
        if v > lim {
            for c in pair(f) {
                mark[c] = 1.0;
            }
        }
    }
    let share = |mark: &mut Vec<f64>| {
        if let Some(r) = ranks {
            r.exchange(&mut [mark]);
        }
    };
    share(&mut mark);
    let first = mark.clone();
    for f in 0..d.n_interior {
        let [a, b] = pair(f);
        if first[a] + first[b] > 0.0 {
            (mark[a], mark[b]) = (1.0, 1.0);
        }
    }
    share(&mut mark);
    mark.iter().map(|&m| m > 0.0).collect()
}

/// The weights of the Gauss gradient in the form of the least-squares
/// weights (D24), so the same gradient body computes it:
/// ∇φ_c = Σ_k w_k (φ_k − φ_c) with w_k = (1 − w_f) S_f / V_c for the owner
/// of an interior face, w_f (−S_f) / V_c for its neighbour and S_f / V_c on
/// a boundary face (φ_k the boundary value). With Σ_f S_f = 0 this is
/// (1/V) Σ_f φ_f S_f, φ_f = w_f φ_P + (1 − w_f) φ_N.
pub fn gauss_weights(d: &Discretisation) -> Soa3 {
    let ni = d.n_interior;
    let mut out = Soa3::zeros(d.cell_faces.len());
    for c in 0..d.n_cells {
        let v = d.cell_volume[c];
        for k in d.cell_ptr[c] as usize..d.cell_ptr[c + 1] as usize {
            let (f, is_nb) = foehncraft_kernels::unpack_face(d.cell_faces[k]);
            let g = if f >= ni {
                1.0 / v
            } else if is_nb {
                -d.weight[f] / v
            } else {
                (1.0 - d.weight[f]) / v
            };
            out.set(
                k,
                [
                    g * d.face_area.x[f],
                    g * d.face_area.y[f],
                    g * d.face_area.z[f],
                ],
            );
        }
    }
    out
}

/// The Gauss weights of `d` ([`gauss_weights`]) without the interior faces
/// that a closed seal took out of the least-squares weights `lsq_p`
/// ([`crate::valve::drop_from_least_squares`] leaves their entries exactly
/// zero; an interior face that the fit keeps never has a zero weight): the
/// face value there is the cell's own, as at a wall, so the pressure
/// across a closed relief valve seal does not push the cells beside it.
/// Without this the Gauss gradient that the cell-quality remediation
/// (D50) switches to saw the pressure across the seal and drove a jet of
/// Mach 1.2 along a closed seal (relief valve block grid, BV3).
pub fn gauss_weights_sealed(d: &Discretisation, lsq_p: &Soa3) -> Soa3 {
    let mut out = gauss_weights(d);
    let ni = d.n_interior;
    for k in 0..d.cell_faces.len() {
        let (f, _) = foehncraft_kernels::unpack_face(d.cell_faces[k]);
        if f < ni && lsq_p.x[k] == 0.0 && lsq_p.y[k] == 0.0 && lsq_p.z[k] == 0.0 {
            out.set(k, [0.0; 3]);
        }
    }
    out
}

/// The feedback of the extrapolated boundary pressure on the Gauss pressure
/// gradient (D478), per cell. With the boundary value
/// p_b = p_P + ∇p_P·r_b of the last iteration (`PB_EXTRAPOLATE`: walls,
/// velocity inlets, symmetry planes), the Gauss gradient of the next one is
/// g' = A + M g with
///
/// M = Σ_b S_b r_bᵀ / V_P
///
/// over those faces of the cell (r_b from the cell centroid to the face
/// centroid). The value is the spectral radius ρ(M): 1/2 for a hexahedron
/// or prism with one or more faces on a wall, 3/4 for a tetrahedron or
/// pyramid with one (the largest of a convex cell with one wall face), 1
/// for a cell with fewer than three faces inside the domain (M = I −
/// Σ_inside S rᵀ / V has the eigenvalue 1 there: one component of the
/// gradient is never set by the neighbours), and above 1 on some
/// non-convex polyhedra of dual meshes (folded or merged cells). From 1 on
/// the gradient feeds on itself; on an industrial polyhedral mesh the velocity
/// grew by 12 % per outer iteration in a thin cell of 0.88 until SIMPLEC
/// diverged. Zero for a cell without such faces.
///
/// ρ is taken as ‖M^(2⁸)‖^(1/2⁸) by repeated squaring (Gelfand's formula;
/// exact for M of rank one up to the factor (‖M‖/ρ)^(1/256)).
pub fn wall_feedback(d: &Discretisation, pb_rule: &[u32]) -> Vec<f64> {
    let ni = d.n_interior;
    let mut out = vec![0.0; d.n_cells];
    for (c, rho) in out.iter_mut().enumerate() {
        let v = d.cell_volume[c];
        let mut m = [[0.0f64; 3]; 3];
        let mut any = false;
        for k in d.cell_ptr[c] as usize..d.cell_ptr[c + 1] as usize {
            let (f, _) = foehncraft_kernels::unpack_face(d.cell_faces[k]);
            if f < ni || pb_rule[f - ni] != k::PB_EXTRAPOLATE {
                continue;
            }
            any = true;
            let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
            let r = [
                d.face_centroid.x[f] - d.cell_centroid.x[c],
                d.face_centroid.y[f] - d.cell_centroid.y[c],
                d.face_centroid.z[f] - d.cell_centroid.z[c],
            ];
            for (mi, si) in m.iter_mut().zip(s) {
                for (mij, rj) in mi.iter_mut().zip(r) {
                    *mij += si * rj / v;
                }
            }
        }
        if any && v > 0.0 {
            *rho = spectral_radius(m);
        }
    }
    out
}

/// ρ(M) ≈ ‖M^(2⁸)‖_F^(1/2⁸), squared eight times with the norm taken out
/// at each step (no overflow).
fn spectral_radius(m: [[f64; 3]; 3]) -> f64 {
    const SQUARINGS: i32 = 8;
    let norm = |a: &[[f64; 3]; 3]| a.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
    let n0 = norm(&m);
    if n0 == 0.0 || !n0.is_finite() {
        return 0.0;
    }
    let mut a = m.map(|r| r.map(|x| x / n0));
    let mut log = n0.ln();
    for _ in 0..SQUARINGS {
        let mut b = [[0.0f64; 3]; 3];
        for (i, bi) in b.iter_mut().enumerate() {
            for (j, bij) in bi.iter_mut().enumerate() {
                *bij = (0..3).map(|l| a[i][l] * a[l][j]).sum();
            }
        }
        let n = norm(&b);
        if n == 0.0 {
            return 0.0;
        }
        a = b.map(|r| r.map(|x| x / n));
        log = 2.0 * log + n.ln();
    }
    (log / f64::from(1 << SQUARINGS)).exp()
}

/// Feedback of the extrapolated wall pressure ([`wall_feedback`]) from
/// which the Gauss pressure gradient takes the wall and inlet pressure of a
/// cell as the cell value, p_b = p_P (the zero normal gradient that the
/// least-squares gradient takes at walls), in place of p_P + ∇p_P·r_b
/// (D478): above the 3/4 of a convex cell with one wall face, below the
/// 0.88 of the thin cell that made an industrial polyhedral mesh diverge.
pub const WALL_FEEDBACK_LIMIT: f64 = 0.8;

/// Default α_u of the coupled algorithm: a local Courant number of at most
/// α/(1 − α) = 49. (A larger cap saves outer iterations, but the momentum
/// sweeps of the preconditioner, BiCGStab with a diagonal preconditioner,
/// then need more than they save.)
pub const COUPLED_RELAXATION: f64 = 0.98;

/// The same default for the k-ε family when its transport equations take
/// the reduction multigrid (D180): a local Courant number of at most 199.
/// On the backward-facing step the run settles in 65 instead of 90
/// iterations on 32 800 cells (with the turbulence relaxation 0.995 in
/// both); the laminar cavity does not gain (449 iterations at 0.98, 493
/// at 0.995), so it keeps 0.98.
pub const COUPLED_RELAXATION_REDUCTION: f64 = 0.995;

/// The least limit of the iterations of a momentum solve with a thick
/// phase ([`Settings::thick`]).
pub const THICK_MOMENTUM_ITERATIONS: usize = 500;

/// `[solver]` settings of a flow case.
#[derive(Debug, Clone, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Settings {
    /// Pressure–velocity algorithm (default SIMPLEC, PISO with `[time]`).
    pub algorithm: Option<Algorithm>,
    /// The momentum equations (`[solver.momentum]`): convection scheme,
    /// relaxation and linear solver.
    pub momentum: MomentumSettings,
    /// The pressure (correction) equation (`[solver.pressure]`).
    pub pressure: PressureSettings,
    /// The linear solve of the coupled algorithm (`[solver.coupled]`).
    pub coupled: crate::coupled::CoupledSettings,
    /// The pseudo-time steps of a steady run (`[solver.pseudo_time]`).
    pub pseudo_time: crate::coupled::PseudoTimeSettings,
    /// The positivity of a steady all-speed run (`[solver.limits]`, step 33,
    /// stage AS9a, D451).
    pub limits: crate::local_step::LimitSettings,
    /// The passive scalars (`[solver.scalar]`, D51).
    pub scalar: crate::scalar::ScalarSettings,
    /// The energy equation (`[solver.energy]`, stage 7a1): the settings of
    /// a scalar.
    pub energy: crate::scalar::ScalarSettings,
    /// The turbulence equations (`[solver.turbulence]`, stage 6).
    pub turbulence: crate::turbulence::TurbulenceSettings,
    /// The elliptic equations of the turbulence models (`[solver.elliptic]`:
    /// f of k-ε-ζ-f, stage 6 PR 6d).
    pub elliptic: crate::turbulence::EllipticSettings,
    /// Gradient of the pressure (D24, D50): `least-squares`, or `gauss`,
    /// the face sum of the face pressures (robust on tetrahedra with skewed
    /// faces).
    pub pressure_gradient: PressureGradient,
    /// Face velocity of the Rhie–Chow mass flux (D50): `interpolated`, or
    /// `bounded`, the mean of the two limited extrapolations to the face
    /// centroid (robust on skewed faces).
    pub face_velocity: FaceVelocity,
    /// Time-step term of the Rhie–Chow mass flux (D27): `step-independent`
    /// (default), or `transient`, the form for LES whose pressure smoothing
    /// scales with the time step (transient runs only).
    pub rhie_chow: RhieChow,
    /// Transposed part of the viscous stress in turbulent flow (D50):
    /// `full`, or `trace-free` (the same term where ∇·u = 0, without the
    /// grad-div part that cell gradients on tetrahedra leave in it; a
    /// further safety net, not switched by the remediation).
    pub transposed_stress: TransposedStress,
    /// Cell-quality remediation (D50): `auto` switches to the Gauss pressure
    /// gradient, the Venkatakrishnan limiter and the bounded face velocity
    /// on a mesh with faces whose skewness exceeds `skewness_limit`, and
    /// reports it; `off` keeps the schemes as set.
    pub remediation: Remediation,
    /// Faces with a larger skewness (distance of the face centroid from the
    /// line through the two cell centroids, over the centroid distance) are
    /// poor (D50).
    pub skewness_limit: f64,
    /// The operator check (D236): a cell whose velocity gradient (relative
    /// to h |H|) or velocity Hessian (relative to |H|) has a larger error
    /// for a quadratic field is flagged.
    pub operator_tolerance: f64,
    /// Non-orthogonal correction of the viscous term (D26).
    pub nonorth_correction: bool,
    /// Largest number of outer iterations (steady).
    pub max_iterations: usize,
    /// Convergence: every residual below this value (steady).
    pub tolerance: f64,
    /// Rebuild the multigrid hierarchy every N outer iterations (steady) or
    /// N time steps (transient).
    pub amg_rebuild: usize,
    /// What a setup of a multigrid hierarchy does when its matrix keeps its
    /// pattern (D498): `values` (default) keeps the structure of the last
    /// full setup (strong connections, aggregates or C/F splitting,
    /// patterns) and refreshes its values, which costs a fraction of a full
    /// setup; `full` builds every hierarchy anew from its matrix (the
    /// results of runs before 2.3). A full setup still follows a change of
    /// the pattern or of more than 5 % of the strong connections. The two
    /// agree to the solver tolerance, not bit for bit. A restart file keeps
    /// the matrix of each slot's last full setup, so a restart continues
    /// bit for bit, on one rank or on ranks; a restart mapped to another
    /// cell order rebuilds the structure. A pressure solve that breaks
    /// down with a refreshed hierarchy is repeated with a full setup.
    pub multigrid_refresh: MultigridRefresh,
    /// Log a line every N outer iterations or time steps.
    pub log_every: usize,
    /// PISO: pressure corrections per outer iteration.
    pub correctors: usize,
    /// PISO: outer iterations per time step (1: plain PISO).
    pub outer_iterations: usize,
    /// PISO: the pressure corrector (`auto`: `simplec` with outer
    /// iterations or a viscosity law, `issa` for plain PISO).
    pub corrector: PisoCorrector,
    /// PISO: an outer iteration ends the time step when the momentum and
    /// continuity residuals of its start are below this value.
    pub outer_tolerance: f64,
    /// PISO: in the first outer iteration of a second-order step the
    /// explicit quantities are extrapolated from the two old levels to the
    /// new time: the convecting mass flux and the velocity gradients and
    /// limiters of the deferred corrections. Without it the lag of these
    /// terms makes plain PISO (one outer iteration) first order in time.
    pub extrapolation: bool,
    /// Set from the whole case, not read: the k-ε family runs the coupled
    /// algorithm with the reduction multigrid in its transport equations,
    /// so the default α_u is [`COUPLED_RELAXATION_REDUCTION`] (D180).
    #[serde(skip)]
    #[schemars(skip)]
    pub reduction_defaults: bool,
    /// Set from the whole case, not read: something melts, and the default
    /// `corrector` is `issa` with outer iterations too. The SIMPLEC form
    /// takes the velocity correction of the neighbours for that of the cell;
    /// beside a solid that the drag holds at rest it overshoots, and the
    /// flow grows from step to step (step 41, stage C4).
    #[serde(skip)]
    #[schemars(skip)]
    pub melting: bool,
    /// Set by the case: a fluid with a viscosity law (step 41, P1). In a
    /// thick fluid the viscous part of the momentum rows outweighs the time
    /// term by orders of magnitude, and Issa's corrector, which leaves the
    /// velocity correction of the neighbours to the next pass, diverges
    /// within some tens of steps; `auto` is the SIMPLEC form there.
    #[serde(skip)]
    #[schemars(skip)]
    pub law: bool,
    /// The law is that of a phase of `[vof]` (step 41, P2: a thick melt
    /// under a gas, set by the case). A time step then takes one pressure
    /// correction per outer iteration: the second one, which hands the
    /// velocity correction of the neighbours on, has no measure across a
    /// front where the mobility jumps by the ratio of the viscosities and
    /// leaves wiggles there. And the momentum solves may take at least
    /// [`THICK_MOMENTUM_ITERATIONS`] iterations: the rows of the melt are
    /// those of a diffusion with coefficients 10⁷ times those of the gas,
    /// and a solve that stops at the usual limit leaves the gas wrong.
    #[serde(skip)]
    #[schemars(skip)]
    pub thick: bool,
}

/// `[solver] multigrid_refresh` (D498).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum MultigridRefresh {
    /// Every setup builds the hierarchy anew (results as before D498).
    Full,
    /// A setup on a matrix of the same pattern keeps the structure of the
    /// last full setup and refreshes the values (the default).
    #[default]
    Values,
}

/// How the fraction of the central scheme is spread over the faces
/// (`[solver.momentum] blending`, D174, step 37).
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Blending {
    /// `central_blending` on every face (results bitwise as before D174).
    #[default]
    Constant,
    /// A linear-upwind share on faces of poor quality, fixed for the run:
    /// `blending_upwind` times a ramp in the face skewness
    /// (`blending_skewness`) or the non-orthogonality
    /// (`blending_non_orthogonality`), whichever is larger.
    MeshQuality,
    /// A linear-upwind share only where the velocity shows an odd–even
    /// (sawtooth) pattern along the cell pair of a face, found anew in
    /// every momentum assembly (the wiggle sensor, kernels `blend_face`).
    Wiggle,
    /// Both: the wiggle sensor on top of the mesh-quality field.
    MeshQualityWiggle,
}

impl Blending {
    /// The mesh-quality field is part of the blend.
    pub fn quality(self) -> bool {
        matches!(self, Self::MeshQuality | Self::MeshQualityWiggle)
    }

    /// The wiggle sensor is part of the blend.
    pub fn wiggle(self) -> bool {
        matches!(self, Self::Wiggle | Self::MeshQualityWiggle)
    }

    /// The name of the case file.
    pub fn name(self) -> &'static str {
        match self {
            Self::Constant => "constant",
            Self::MeshQuality => "mesh-quality",
            Self::Wiggle => "wiggle",
            Self::MeshQualityWiggle => "mesh-quality-wiggle",
        }
    }
}

/// `[solver.momentum]`: the momentum equations (the velocity column of the
/// "solution flags" of the log).
#[derive(Debug, Clone, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MomentumSettings {
    /// Convection scheme of the momentum equations (during a run only
    /// between `upwind` and `linear-upwind`: a first-order start, then
    /// second order, with `[[schedule]]`).
    pub scheme: Scheme,
    /// `scheme = "central"`: fraction of the bounded central scheme on the
    /// interior faces, the rest linear upwind (0 to 1).
    pub central_blending: f64,
    /// `scheme = "central"`: β of the normalised-variable bounding; the
    /// scheme moves to upwind where the normalised upwind value leaves
    /// [β, 1) (0: plain central, unbounded).
    pub central_bounding: f64,
    /// `scheme = "central"`: the kinetic-energy-preserving form for LES
    /// (step 37, LES0, D487): the face value is the arithmetic mean
    /// ½ (u_P + u_N) with no gradient correction, no limiter and no
    /// bounding, so the convective term is skew-symmetric on any mesh when
    /// the face mass fluxes are divergence-free. `central_blending` must be
    /// 1 or less (the rest linear upwind) and `central_bounding` is not
    /// read.
    pub kinetic_energy_preserving: bool,
    /// `scheme = "central"`: how the central fraction is spread over the
    /// interior faces (D174): `constant`, `mesh-quality`, `wiggle` or
    /// `mesh-quality-wiggle`.
    pub blending: Blending,
    /// The share of the central fraction that a face of the worst quality
    /// or a full wiggle turns into linear upwind (0 to 1).
    pub blending_upwind: f64,
    /// `mesh-quality`: the face skewness (D50) at which the upwind share
    /// starts and at which it is full.
    pub blending_skewness: [f64; 2],
    /// `mesh-quality`: the non-orthogonality (degrees, the angle between
    /// the face normal and the line through the two cell centroids) at
    /// which the upwind share starts and at which it is full.
    pub blending_non_orthogonality: [f64; 2],
    /// `wiggle`: velocity differences across a face below this fraction of
    /// the larger speed of its two cells are noise, not a wiggle.
    pub wiggle_threshold: f64,
    /// Limiter of the velocity gradients.
    pub limiter: LimiterKind,
    /// Constant K of the limiter.
    pub limiter_k: f64,
    /// Under-relaxation of the momentum equations α_u (default 0.7 steady,
    /// 1 transient; with the coupled algorithm a cap on the local step:
    /// 0.98, or 0.995 for the k-ε family with the reduction multigrid in
    /// its transport equations, D180).
    pub relaxation: Option<f64>,
    /// Relative tolerance of each momentum solve (default 1e-2 steady, 1e-8
    /// transient).
    pub tolerance: Option<f64>,
    /// Largest number of BiCGStab iterations per momentum solve.
    pub max_iter: usize,
}

impl Default for MomentumSettings {
    fn default() -> Self {
        Self {
            scheme: Scheme::LinearUpwind,
            central_blending: 1.0,
            central_bounding: 0.1,
            kinetic_energy_preserving: false,
            blending: Blending::Constant,
            blending_upwind: 0.2,
            blending_skewness: [0.2, 0.5],
            blending_non_orthogonality: [30.0, 60.0],
            wiggle_threshold: 1e-3,
            limiter: LimiterKind::None,
            limiter_k: 5.0,
            relaxation: None,
            tolerance: None,
            max_iter: 50,
        }
    }
}

/// `[solver.pressure]`: the pressure (correction) equation.
#[derive(Debug, Clone, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct PressureSettings {
    /// Relaxation of the pressure correction α_p (default 1 for SIMPLEC and
    /// PISO, 0.3 for SIMPLE).
    pub relaxation: Option<f64>,
    /// Relative tolerance of each pressure-correction solve (default 1e-2
    /// steady, 1e-8 transient).
    pub tolerance: Option<f64>,
    /// Largest number of CG iterations per pressure solve. In the all-speed
    /// form (`[energy] density = "compressible"`) a solve that reaches it
    /// goes on from where it stopped, up to ten times this number, and the
    /// run stops (CMP003) only when a solve has not converged then.
    pub max_iter: usize,
    /// Preconditioner of the pressure solve. In the all-speed form `"amg"`
    /// lets the solver choose: it tries Jacobi first at each rebuild of the
    /// multigrid and keeps it where Jacobi is cheaper; `"jacobi"` fixes
    /// Jacobi.
    pub preconditioner: Preconditioner,
    /// Multigrid settings.
    pub amg: AmgSettings,
}

impl Default for PressureSettings {
    fn default() -> Self {
        Self {
            relaxation: None,
            tolerance: None,
            max_iter: 100,
            preconditioner: Preconditioner::Amg,
            amg: AmgSettings::default(),
        }
    }
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            algorithm: None,
            momentum: MomentumSettings::default(),
            pressure: PressureSettings::default(),
            coupled: crate::coupled::CoupledSettings::default(),
            pseudo_time: crate::coupled::PseudoTimeSettings::default(),
            limits: crate::local_step::LimitSettings::default(),
            scalar: crate::scalar::ScalarSettings::default(),
            energy: crate::scalar::ScalarSettings::default(),
            turbulence: crate::turbulence::TurbulenceSettings::default(),
            elliptic: crate::turbulence::EllipticSettings::default(),
            pressure_gradient: PressureGradient::LeastSquares,
            face_velocity: FaceVelocity::Interpolated,
            rhie_chow: RhieChow::StepIndependent,
            transposed_stress: TransposedStress::Full,
            remediation: Remediation::Auto,
            skewness_limit: 0.9,
            operator_tolerance: 0.01,
            nonorth_correction: true,
            max_iterations: 2000,
            tolerance: 1e-8,
            amg_rebuild: 10,
            multigrid_refresh: MultigridRefresh::Values,
            log_every: 10,
            correctors: 2,
            corrector: PisoCorrector::Auto,
            outer_iterations: 1,
            outer_tolerance: 1e-6,
            extrapolation: true,
            reduction_defaults: false,
            melting: false,
            law: false,
            thick: false,
        }
    }
}

impl Settings {
    /// The algorithm in force: the one given, else PISO in a transient case
    /// and SIMPLEC in a steady one.
    pub fn algorithm(&self, transient: bool) -> Algorithm {
        self.algorithm.unwrap_or(if transient {
            Algorithm::Piso
        } else {
            Algorithm::Simplec
        })
    }

    /// Relative tolerance of the momentum solves. A time step needs
    /// accurate solves (their error is not iterated away), a steady outer
    /// iteration does not.
    pub fn momentum_tol(&self, transient: bool) -> f64 {
        self.momentum
            .tolerance
            .unwrap_or(if transient { 1e-8 } else { 1e-2 })
    }

    /// Relative tolerance of the pressure solves (see
    /// [`momentum_tol`](Self::momentum_tol)).
    pub fn pressure_tol(&self, transient: bool) -> f64 {
        self.pressure
            .tolerance
            .unwrap_or(if transient { 1e-8 } else { 1e-2 })
    }

    /// The pressure corrections of an outer iteration of a time step
    /// (`correctors`; one with a thick phase, see [`Self::thick`]).
    pub fn piso_correctors(&self) -> usize {
        if self.thick { 1 } else { self.correctors }
    }

    /// The limit of the iterations of a momentum solve
    /// (`[solver.momentum] max_iter`; with a thick phase at least
    /// [`THICK_MOMENTUM_ITERATIONS`]).
    pub fn momentum_max_iter(&self) -> usize {
        if self.thick {
            self.momentum.max_iter.max(THICK_MOMENTUM_ITERATIONS)
        } else {
            self.momentum.max_iter
        }
    }

    /// PISO with the SIMPLEC-type corrector ([`PisoCorrector`]).
    pub fn simplec_corrector(&self) -> bool {
        match self.corrector {
            PisoCorrector::Auto => self.law || (self.outer_iterations > 1 && !self.melting),
            PisoCorrector::Issa => false,
            PisoCorrector::Simplec => true,
        }
    }

    /// α_u. With the coupled algorithm it only caps the local Courant
    /// number of the pseudo-time step at α/(1 − α).
    pub fn alpha_u(&self, transient: bool) -> f64 {
        self.momentum.relaxation.unwrap_or(if transient {
            1.0
        } else if self.algorithm(false) == Algorithm::Coupled {
            if self.reduction_defaults {
                COUPLED_RELAXATION_REDUCTION
            } else {
                COUPLED_RELAXATION
            }
        } else {
            0.7
        })
    }

    /// α_p.
    pub fn alpha_p(&self, transient: bool) -> f64 {
        self.pressure
            .relaxation
            .unwrap_or(match self.algorithm(transient) {
                Algorithm::Simplec | Algorithm::Piso | Algorithm::Coupled => 1.0,
                Algorithm::Simple => 0.3,
            })
    }

    /// The settings with the cell-quality remediation (D50) applied to a
    /// mesh whose largest face skewness is `max_skewness`, and the changes
    /// made (`key: old -> new`; none with `remediation = "off"`, on a mesh
    /// without poor faces or where the case already sets them).
    pub fn remedied(&self, max_skewness: f64) -> (Self, Vec<String>) {
        let mut s = self.clone();
        let mut changes = Vec::new();
        if self.remediation == Remediation::Off {
            return (s, changes);
        }
        // the kinetic-energy-preserving convection (D174, D487) needs the
        // Gauss pressure gradient on meshes with skewed faces (above
        // KEP_SKEWNESS; hexahedral meshes, also stretched ones, keep least
        // squares and their results): with ½-weights it is exactly the negative
        // transpose of the face divergence (with the distance weights
        // nearly), so the pressure does almost no spurious work on the
        // cell velocities; the least-squares gradient is not, and on
        // polyhedra from tetrahedra its pressure work fed the kinetic
        // energy until the run diverged (LES8 T-junction, 2026-12-13)
        if s.momentum.kinetic_energy_preserving
            && s.momentum.scheme == Scheme::Central
            && s.pressure_gradient == PressureGradient::LeastSquares
            && max_skewness > KEP_SKEWNESS
        {
            s.pressure_gradient = PressureGradient::Gauss;
            changes.push(KEP_GAUSS.into());
        }
        if max_skewness <= self.skewness_limit {
            return (s, changes);
        }
        if s.pressure_gradient == PressureGradient::LeastSquares {
            s.pressure_gradient = PressureGradient::Gauss;
            changes.push("solver.pressure_gradient: \"least-squares\" -> \"gauss\"".into());
        }
        if s.momentum.scheme != Scheme::Upwind && s.momentum.limiter == LimiterKind::None {
            s.momentum.limiter = LimiterKind::Venkatakrishnan;
            changes.push("solver.momentum.limiter: \"none\" -> \"venkatakrishnan\"".into());
        }
        if s.face_velocity == FaceVelocity::Interpolated {
            s.face_velocity = FaceVelocity::Bounded;
            changes.push("solver.face_velocity: \"interpolated\" -> \"bounded\"".into());
        }
        (s, changes)
    }

    /// Checks the ranges; `transient` when the case has a `[time]` table.
    pub fn validate(&self, transient: bool) -> Result<()> {
        let alg = self.algorithm(transient);
        let au = self.alpha_u(transient);
        crate::need!(
            au > 0.0 && au <= 1.0,
            CASE_RANGE,
            "[solver.momentum] relaxation must lie in (0, 1]"
        );
        let ap = self.alpha_p(transient);
        crate::need!(
            ap > 0.0 && ap <= 1.0,
            CASE_RANGE,
            "[solver.pressure] relaxation must lie in (0, 1]"
        );
        if transient {
            crate::need!(
                alg == Algorithm::Piso,
                CASE_INCONSISTENT,
                "[solver] algorithm = \"{}\" is a steady algorithm; a case with a [time] table \
                 runs PISO (remove `algorithm` or set it to \"piso\")",
                match alg {
                    Algorithm::Simple => "simple",
                    Algorithm::Coupled => "coupled",
                    _ => "simplec",
                }
            );
            crate::need!(
                self.correctors >= 1,
                CASE_RANGE,
                "[solver] correctors must be >= 1"
            );
            crate::need!(
                self.outer_iterations >= 1,
                CASE_RANGE,
                "[solver] outer_iterations must be >= 1"
            );
            crate::need!(
                self.outer_tolerance > 0.0,
                CASE_RANGE,
                "[solver] outer_tolerance must be > 0"
            );
            crate::need!(
                !(self.outer_iterations == 1 && au < 1.0),
                CASE_INCONSISTENT,
                "[solver.momentum] relaxation < 1 needs outer_iterations > 1 in a transient case \
                 (with one outer iteration the relaxation would lag the solution)"
            );
        } else {
            crate::need!(
                alg != Algorithm::Piso,
                CASE_INCONSISTENT,
                "[solver] algorithm = \"piso\" is transient and needs a [time] table"
            );
            self.pseudo_time.validate()?;
            self.limits.validate()?;
            if alg == Algorithm::Coupled {
                self.coupled.validate()?;
                crate::need!(
                    au < 1.0,
                    CASE_RANGE,
                    "[solver.momentum] the coupled algorithm needs relaxation < 1 \
                     (it caps the local Courant number of the pseudo-time step at \
                     α/(1 − α)); try 0.98"
                );
            }
            crate::diag::check_fix(
                !(alg == Algorithm::Simplec && au >= 1.0),
                crate::diag::CASE_INCONSISTENT,
                &["solver.momentum.relaxation=0.7"],
                || {
                    String::from(
                        "[solver.momentum] SIMPLEC needs relaxation < 1 for a steady case \
                 (D^C = V/(a_P/α − Σ|a_N|) is singular at α = 1); try 0.7",
                    )
                },
            )?;
        }
        crate::need!(
            self.tolerance > 0.0,
            CASE_RANGE,
            "[solver] tolerance must be > 0"
        );
        crate::need!(
            self.momentum.limiter_k >= 0.0,
            CASE_RANGE,
            "[solver.momentum] limiter_k must be >= 0"
        );
        crate::need!(
            self.skewness_limit > 0.0,
            CASE_RANGE,
            "[solver] skewness_limit must be > 0"
        );
        crate::need!(
            self.operator_tolerance > 0.0,
            CASE_RANGE,
            "[solver] operator_tolerance must be > 0"
        );
        crate::need!(
            (0.0..=1.0).contains(&self.momentum.central_blending),
            CASE_RANGE,
            "[solver.momentum] central_blending must lie in [0, 1]"
        );
        crate::need!(
            (0.0..1.0).contains(&self.momentum.central_bounding),
            CASE_RANGE,
            "[solver.momentum] central_bounding must lie in [0, 1)"
        );
        crate::need!(
            transient || self.rhie_chow == RhieChow::StepIndependent,
            CASE_RANGE,
            "[solver] rhie_chow = \"transient\" is for transient runs only"
        );
        crate::need!(
            !self.momentum.kinetic_energy_preserving || self.momentum.scheme == Scheme::Central,
            CASE_RANGE,
            "[solver.momentum] kinetic_energy_preserving needs scheme = \"central\""
        );
        let m = &self.momentum;
        crate::need!(
            m.blending == Blending::Constant || m.scheme == Scheme::Central,
            CASE_RANGE,
            "[solver.momentum] blending = \"{}\" needs scheme = \"central\"",
            m.blending.name()
        );
        crate::need!(
            (0.0..=1.0).contains(&m.blending_upwind),
            CASE_RANGE,
            "[solver.momentum] blending_upwind must lie in [0, 1]"
        );
        crate::need!(
            0.0 <= m.blending_skewness[0] && m.blending_skewness[0] < m.blending_skewness[1],
            CASE_RANGE,
            "[solver.momentum] blending_skewness = [start, full] needs 0 <= start < full"
        );
        crate::need!(
            0.0 <= m.blending_non_orthogonality[0]
                && m.blending_non_orthogonality[0] < m.blending_non_orthogonality[1]
                && m.blending_non_orthogonality[1] <= 90.0,
            CASE_RANGE,
            "[solver.momentum] blending_non_orthogonality = [start, full] (degrees) needs \
             0 <= start < full <= 90"
        );
        crate::need!(
            m.wiggle_threshold >= 0.0,
            CASE_RANGE,
            "[solver.momentum] wiggle_threshold must be >= 0"
        );
        crate::need!(
            self.momentum.limiter != LimiterKind::Mlp,
            CASE_RANGE,
            "[solver.momentum] limiter = \"mlp\" is not built for the velocity yet (scalars and \
             energy only)"
        );
        for (name, t) in [
            ("[solver.momentum] tolerance", self.momentum_tol(transient)),
            ("[solver.pressure] tolerance", self.pressure_tol(transient)),
        ] {
            crate::need!(t > 0.0 && t < 1.0, CASE_RANGE, "{name} must lie in (0, 1)");
        }
        crate::need!(
            self.amg_rebuild >= 1,
            CASE_RANGE,
            "[solver] amg_rebuild must be >= 1"
        );
        crate::need!(
            self.log_every >= 1,
            CASE_RANGE,
            "[solver] log_every must be >= 1"
        );
        self.pressure.amg.validate().map_err(|e| {
            let m = e.to_string();
            let mut d = crate::diag::Diagnostic::new(crate::diag::CASE_RANGE, m.clone());
            d.key = crate::diag::key_of(&m).map(|k| format!("solver.{k}"));
            crate::diag::err(d)
        })
    }
}

/// The fields of a reacting flow written with the results (SF3): name and
/// value per cell.
pub type ReactionFields = std::sync::Arc<Vec<(String, Vec<f64>)>>;

/// Physical inputs.
#[derive(Debug, Clone)]
pub struct Physics {
    /// Density ρ (kg/m³).
    pub rho: f64,
    /// Dynamic viscosity μ (Pa s); the reference value when it varies.
    pub mu: f64,
    /// Uniform body force per unit volume (N/m³); a body force given by
    /// expressions (D53) is a momentum source of the [`Flow`] instead
    /// ([`Flow::set_momentum_source`]) and this is zero.
    pub body_force: [f64; 3],
    /// Convection on (false: Stokes flow).
    pub convection: bool,
    /// Viscosity per face (D94; `None`: `mu` on every face, the constant
    /// path of the kernels bit for bit).
    pub mu_face: Option<std::sync::Arc<Vec<f64>>>,
    /// The momentum source per unit volume (N/m³) per cell of a body force
    /// given by expressions (D53), as last set ([`Flow::set_momentum_source`]).
    pub source: Option<std::sync::Arc<[Vec<f64>; 3]>>,
    /// The balanced buoyancy force B_P per unit volume (N/m³) per cell of
    /// the momentum rows (stage 7b1, D154), as last refreshed.
    pub buoyancy: Option<std::sync::Arc<[Vec<f64>; 3]>>,
    /// The part of it that comes from the walls that accelerate along
    /// their normal (a deforming mesh, stage MS0; `None` without one):
    /// pressure force, not body force
    /// ([`crate::buoyancy::Balanced::wall_part`]).
    pub wall_gradient: Option<std::sync::Arc<[Vec<f64>; 3]>>,
    /// With it, per face: the pressure difference from the cell centre to
    /// the face of such a wall along its normal, −ρ_P a_n (n·r) (Pa; zero
    /// on every other face).
    pub wall_jump: Option<std::sync::Arc<Vec<f64>>>,
    /// Two fluids by the volume of fluid: ρ_P **g**·(**x**_f − **x**_P) per
    /// boundary face, the weight of the fluid between the cell centre and
    /// the face, with −ρ_P a_n (n·r) of a wall that accelerates (Pa; zero on
    /// the interior faces). The pressure at a wall is p_P plus this and the
    /// tangential part of the gradient without the body force.
    pub wall_weight: Option<std::sync::Arc<Vec<f64>>>,
    /// `[vof] full_stress`: the momentum rows hold the whole viscous stress,
    /// so the force on a wall has its normal part 2μ ∂u_n/∂n. It counts
    /// where gas leaves through the wall (`[vof.venting]`) and the liquid
    /// moves into its place.
    pub full_stress: bool,
    /// The Brinkman sink s_P = μ χ_P V_P / K (kg/s) per cell of immersed
    /// bodies (L13 stage 1, D226); its force −s_P u_P is in the momentum
    /// rows.
    pub sink: Option<std::sync::Arc<Vec<f64>>>,
    /// The solid fraction per cell for the output (the bodies, with a
    /// topology search 1 − γ̃ of its design) and χ of the design alone
    /// (for its force), as last set ([`Flow::set_immersed_fields`]).
    pub immersed_fields: Option<std::sync::Arc<(Vec<f64>, Vec<f64>)>>,
    /// The variable density per cell and per face (stage 7c), as last
    /// refreshed (`None`: `rho` everywhere).
    pub rho_var: Option<std::sync::Arc<(Vec<f64>, Vec<f64>)>>,
    /// The share ε of every cell the gas fills beside the liquid of a
    /// spray (D316), as last refreshed: `rho_var` then holds ε ρ (`None`:
    /// 1 everywhere).
    pub gas_fraction: Option<std::sync::Arc<Vec<f64>>>,
    /// The density differs between the zones of several fluids (D194): the
    /// coupled solver takes the pseudo-time term and the scale of the
    /// continuity row per cell (false: `rho`, as before).
    pub zones: bool,
    /// The grid mass flux ρ_f Ḟ_f per face of a deforming mesh in the
    /// current step (D91, stage MS0), as last set: the flow through a face
    /// is the relative flux ṁ_f − ρ_f Ḟ_f (`None`: a fixed mesh).
    pub grid_flux: Option<std::sync::Arc<Vec<f64>>>,
    /// The volume fraction α of phase 1 per cell of a volume-of-fluid case
    /// (L3, MP1), as last advanced.
    pub vof_alpha: Option<std::sync::Arc<Vec<f64>>>,
    /// The phase-change rate per cell of a volume-of-fluid case (MP2,
    /// kg/(m³ s), evaporation positive), for the field output.
    pub vof_phase_change: Option<std::sync::Arc<Vec<f64>>>,
    /// The fill time per cell of a filling by the volume-of-fluid method
    /// (step 41, P2; s, −1 where the melt has not come), for the output.
    pub fill_time: Option<std::sync::Arc<Vec<f64>>>,
    /// The volume the phase change adds per second in the continuity rows
    /// of the current step (m³/s, MP2): the volume account of the run
    /// checks the net boundary volume flow against it.
    pub vof_volume_made: Option<f64>,
    /// The volume that leaves through open venting walls per second at
    /// the last pressure solve (m³/s; step 41, P2): the other part of that
    /// account in a cavity without an outlet.
    pub vof_vented: Option<f64>,
    /// The fields of a phase with a `pvt` table after the last pressure
    /// solve (step 41, P3): its density (kg/m³) and the shrinkage still to
    /// come (-), for the output.
    pub packing: Option<std::sync::Arc<(Vec<f64>, Vec<f64>)>>,
    /// The mass share of crystal of a phase that crystallises (step 41,
    /// P4) of the last update ([`crate::crystallisation::update`]).
    pub crystallinity: Option<std::sync::Arc<Vec<f64>>>,
    /// The net boundary volume flow of both phases of a two-fluid case
    /// (MP3) relative to half the boundary throughflow, as last stepped:
    /// the mass check of the run (the mass of each phase in the domain
    /// changes while the gas spreads, their volume does not).
    pub two_fluid_volume: Option<f64>,
    /// The gas velocity per cell of a two-fluid case (MP3), as last
    /// stepped, for the field output (`vof_alpha` holds α_g).
    pub gas_velocity: Option<std::sync::Arc<[Vec<f64>; 3]>>,
    /// The cell fields of the reactions (SF3: the heat release, the
    /// fine-structure fraction and residence time of the eddy dissipation
    /// concept), as last set, for the output.
    pub reaction_fields: Option<ReactionFields>,
    /// The cell fields of the wall boiling of a two-fluid case (MP4: both
    /// temperatures, the bubble diameter, the vapour generation), as last
    /// stepped, for the output.
    pub boiling_fields: Option<ReactionFields>,
    /// The cell fields of the fog's turbulence–nucleation interaction
    /// (fog track C7: the segregation of the mixture fraction, the
    /// saturation ratio and the nucleation rate over its β-PDF and the
    /// rate at the cell mean), as last set by the fog step, for the output.
    pub fog_fields: Option<ReactionFields>,
    /// The fraction and velocity of each dispersed phase of a two-fluid
    /// case with several phases (MP5), named `alpha_<phase>` and
    /// `<phase>_velocity_x`.
    pub phase_fields: Option<ReactionFields>,
    /// The storage of mass Σ V ∂ρ/∂t (kg/s) of a variable density in the
    /// current time step, with the weights of its backward differences
    /// (as last refreshed; `None` in a steady run, with a constant density
    /// and on a deforming mesh): the mass account of the step takes it, so
    /// that it closes with the continuity the scheme solves (the change
    /// of the mass over the step differs from it by the time error of
    /// BDF2).
    pub mass_rate: Option<f64>,
    /// The cell fields of the all-speed compressible form (step 33, stage
    /// AS3: the Mach number, the speed of sound, the compressibility, the
    /// total energy, the total enthalpy and the entropy), as computed for
    /// the last host copy of the fields ([`Flow::state`]).
    pub all_speed_fields: Option<ReactionFields>,
    /// The subgrid fields of a large-eddy simulation (step 37, LES1) of
    /// the last update ([`crate::les::update`]).
    pub les: Option<std::sync::Arc<crate::les::LesFields>>,
    /// The viscosity and the shear rate per cell of a viscosity law (step
    /// 41, P1) of the last update ([`crate::rheology::update`]).
    pub rheology: Option<std::sync::Arc<crate::rheology::RheologyFields>>,
    /// The walls where the liquid slips ([`crate::slip`]).
    pub wall_slip: Option<std::sync::Arc<crate::slip::SlipWalls>>,
    /// The driving force per unit volume (N/m³) per cell of the periodic
    /// pairs that act on their own fluid part (several parts, D29), for the
    /// balances: it is not in `body_force`, which holds the driving that
    /// acts on every cell. Set by [`Flow::physics`].
    pub part_drive: Option<std::sync::Arc<[Vec<f64>; 3]>>,
    /// The mass and momentum per cell of the volume sources (step 35,
    /// BFB-4a), as last set, for the balances.
    pub volume: Option<std::sync::Arc<crate::sources::CellRows>>,
}

impl Physics {
    /// Constant properties (the face viscosity `mu` everywhere).
    pub fn constant(rho: f64, mu: f64, body_force: [f64; 3], convection: bool) -> Self {
        Self {
            rho,
            mu,
            body_force,
            convection,
            mu_face: None,
            source: None,
            buoyancy: None,
            wall_gradient: None,
            wall_jump: None,
            wall_weight: None,
            full_stress: false,
            sink: None,
            immersed_fields: None,
            rho_var: None,
            gas_fraction: None,
            zones: false,
            grid_flux: None,
            vof_alpha: None,
            vof_phase_change: None,
            fill_time: None,
            vof_volume_made: None,
            vof_vented: None,
            packing: None,
            crystallinity: None,
            two_fluid_volume: None,
            gas_velocity: None,
            reaction_fields: None,
            boiling_fields: None,
            fog_fields: None,
            phase_fields: None,
            all_speed_fields: None,
            les: None,
            rheology: None,
            wall_slip: None,
            mass_rate: None,
            part_drive: None,
            volume: None,
        }
    }

    /// The pressure gradient of cell `c` without the rows of the walls
    /// that accelerate (`grad_p` is the gradient of the kernels, whose
    /// rows of these walls are zero).
    #[inline]
    pub fn pressure_gradient(&self, c: usize, grad_p: [f64; 3]) -> [f64; 3] {
        match &self.wall_gradient {
            Some(w) => [
                grad_p[0] - w[0][c],
                grad_p[1] - w[1][c],
                grad_p[2] - w[2][c],
            ],
            None => grad_p,
        }
    }

    /// The grid mass flux of face `f` (0 on a fixed mesh).
    #[inline]
    pub fn grid_flux_at(&self, f: usize) -> f64 {
        self.grid_flux.as_ref().map_or(0.0, |g| g[f])
    }

    /// The density of cell `c`.
    #[inline]
    pub fn rho_at(&self, c: usize) -> f64 {
        self.rho_var.as_ref().map_or(self.rho, |r| r.0[c])
    }

    /// The density of the gas itself in cell `c`, without the share of the
    /// cell the liquid of a spray takes (D316).
    #[inline]
    pub fn gas_density_at(&self, c: usize) -> f64 {
        let r = self.rho_at(c);
        match &self.gas_fraction {
            Some(e) => r / e[c],
            None => r,
        }
    }

    /// The density of face `f`.
    #[inline]
    pub fn rho_face_at(&self, f: usize) -> f64 {
        self.rho_var.as_ref().map_or(self.rho, |r| r.1[f])
    }

    /// The viscosity of face `f`.
    #[inline]
    pub fn mu_at(&self, f: usize) -> f64 {
        self.mu_face.as_ref().map_or(self.mu, |m| m[f])
    }
}

/// Residuals of one outer iteration.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct Residuals {
    /// Outer iteration (from 1).
    pub iteration: usize,
    /// Momentum residuals of u, v, w.
    pub momentum: [f64; 3],
    /// Continuity residual of the predicted fluxes.
    pub continuity: f64,
    /// BiCGStab iterations of the three momentum solves.
    pub momentum_iterations: [usize; 3],
    /// CG iterations of the pressure solve (all correctors).
    pub pressure_iterations: usize,
    /// Krylov iterations of the coupled solve (0 with a segregated
    /// algorithm).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub coupled_iterations: usize,
    /// The pseudo-time step Δτ of the momentum equations in s (coupled
    /// algorithm, D177); none where only the relaxation acts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pseudo_step: Option<f64>,
    /// The passive scalars (D51): residuals and iterations per scalar, in
    /// name order.
    #[serde(
        default,
        skip_serializing_if = "crate::scalar::ScalarResiduals::is_empty"
    )]
    pub scalars: crate::scalar::ScalarResiduals,
    /// The turbulence model (stage 6): residuals of k and ω.
    #[serde(
        default,
        skip_serializing_if = "crate::turbulence::TurbResiduals::is_empty"
    )]
    pub turbulence: crate::turbulence::TurbResiduals,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// A velocity component (m/s) that no flow has, the speed of light: above it
/// a run has diverged, also when all its values are still finite.
const RUNAWAY_SPEED: f64 = 299_792_458.0;

impl Residuals {
    /// Every residual is finite (a NaN does not hide behind
    /// [`max`](Self::max), which skips it).
    pub fn finite(&self) -> bool {
        self.continuity.is_finite()
            && self.momentum.iter().all(|r| r.is_finite())
            && self.scalars.residual.iter().all(|r| r.is_finite())
            && self.turbulence.residual.iter().all(|r| r.is_finite())
    }

    /// The largest residual.
    pub fn max(&self) -> f64 {
        self.momentum
            .iter()
            .chain(&self.scalars.residual)
            .chain(&self.turbulence.residual)
            .copied()
            .fold(self.continuity, f64::max)
    }
}

/// Moves the host transfers of `dev` (and of the energy device of `cht`)
/// into `timings` (GPU plan G0); field by field, for callers that hold
/// other parts of the flow borrowed.
pub(crate) fn book_transfers(
    dev: &mut dyn crate::device::FlowDevice,
    cht: Option<&mut crate::cht::Cht>,
    timings: &mut Timings,
) {
    let t = dev.take_transfers();
    crate::device::merge_transfers(&mut timings.host_transfers, &t);
    if let Some(c) = cht {
        let t = c.fe.dev.take_transfers();
        crate::device::merge_transfers(&mut timings.host_transfers, &t);
    }
}

/// Wall-clock seconds per phase (R6).
#[derive(Debug, Clone, Default, Serialize)]
pub struct Timings {
    /// Boundary values, gradients, limiters.
    pub gradients: f64,
    /// Momentum faces and rows.
    pub momentum_assembly: f64,
    /// Momentum solves.
    pub momentum_solve: f64,
    /// Rhie–Chow fluxes, pressure rows, corrections.
    pub pressure_assembly: f64,
    /// Pressure solves.
    pub pressure_solve: f64,
    /// Multigrid setups.
    pub amg_setup: f64,
    /// Passive scalars (all their phases).
    pub scalars: f64,
    /// Turbulence model (all its phases).
    pub turbulence: f64,
    /// Full multigrid setups, refreshes and refreshes on the GPU without a
    /// matrix download (D498), for the run report.
    #[serde(skip)]
    pub multigrid_counts: (usize, usize, usize),
    /// The setups of each multigrid slot, on the flow device and on the
    /// energy device of a conjugate case (D498 stage C).
    pub multigrid_slots: Vec<crate::device::MultigridSlot>,
    /// Copies between the device and the host by the source file that
    /// asked for them (GPU plan G0): the same counts and bytes on the CPU
    /// and on a GPU, the seconds of the copies on the device that ran.
    pub host_transfers: crate::device::TransferBook,
    /// The sprays (GPU plan G8): the parts of a run with Lagrangian
    /// parcels; absent without parcels.
    #[serde(skip_serializing_if = "SprayTimings::is_zero")]
    pub spray: SprayTimings,
}

/// Wall-clock seconds of the sprays per part (GPU plan G8). The parcels
/// are tracked on the host, also in a GPU run: these rows are the host
/// share of a spray run.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
pub struct SprayTimings {
    /// The gas the parcels see: the fields copied from the device and the
    /// properties per cell.
    pub gas: f64,
    /// The parcel passes: release, tracking, breakup, evaporation, the
    /// sorted per-cell sums.
    pub parcels: f64,
    /// The sources of a two-way coupled spray into the rows of the gas,
    /// and the coupling lag after the solves.
    pub sources: f64,
    /// The closing step and the commit of the pass (collisions, tallies),
    /// the row of `spray.csv` and the parcel files.
    pub closing: f64,
    /// Parcel tracks of all passes (a parcel in a pass, children counted).
    pub tracks: u64,
    /// Of them, those the single-source tracking kernel followed (the
    /// path of a GPU; the others take the general tracker of the host).
    pub kernel_tracks: u64,
    /// Of those, the tracks that ran as an entry of the flow device, with
    /// the gas where the flow keeps it (no gas field copied to the host).
    pub device_tracks: u64,
}

impl SprayTimings {
    /// Total seconds.
    pub fn total(&self) -> f64 {
        self.gas + self.parcels + self.sources + self.closing
    }

    fn is_zero(&self) -> bool {
        self.total() == 0.0
    }
}

impl Timings {
    /// Total seconds.
    pub fn total(&self) -> f64 {
        self.gradients
            + self.momentum_assembly
            + self.momentum_solve
            + self.pressure_assembly
            + self.pressure_solve
            + self.amg_setup
            + self.scalars
            + self.turbulence
            + self.spray.total()
    }
}

/// Host copy of the solution fields.
#[derive(Debug, Clone)]
pub struct State {
    /// Cell velocity.
    pub u: Soa3,
    /// Cell pressure.
    pub p: Vec<f64>,
    /// Face mass flux (kg/s) out of the owner.
    pub mass_flux: Vec<f64>,
    /// Boundary face velocity.
    pub ub: Soa3,
    /// Boundary face pressure.
    pub pb: Vec<f64>,
    /// Velocity gradients.
    pub grad_u: [Soa3; 3],
    /// Pressure gradient.
    pub grad_p: Soa3,
    /// Limiters of the velocity components.
    pub psi: Soa3,
    /// The passive scalars (D51), in name order.
    pub scalars: Vec<crate::scalar::ScalarState>,
    /// The driving force β (N/m³) of each periodic pair (D29), along its
    /// translation; empty without periodic pairs.
    pub periodic_force: Vec<f64>,
    /// The turbulence model's fields (stage 6); `None` in laminar flow.
    /// With a model, `p` and `pb` are the static pressure and the solver's
    /// modified pressure p̂ = p + ⅔ρk is kept here.
    pub turbulence: Option<crate::turbulence::TurbState>,
}

/// Host copies of the boundary values, gradients and limiters: what an
/// outer iteration takes over from the previous one besides the cell
/// values and the face fluxes ([`Flow::lagged`]).
pub struct Lagged {
    ub: Soa3,
    pb: Vec<f64>,
    grad_u: [Soa3; 3],
    grad_p: Soa3,
    psi: Soa3,
}

/// A host copy of the fields with the discretisation and the physics, for
/// the output.
pub struct Solution<'a> {
    /// The fields.
    pub state: State,
    /// Discretisation.
    pub disc: &'a Discretisation,
    /// Physics.
    pub phys: Physics,
}

impl Solution<'_> {
    /// The face viscosity of the momentum equation: μ + ρν_t with a
    /// turbulence model (μ_w of the wall treatment on the walls), else μ.
    pub fn mu_eff_at(&self, f: usize) -> f64 {
        match &self.state.turbulence {
            Some(t) => t.mu_eff[f],
            // (large-eddy simulation: μ + ρ ν_sgs)
            None => self.phys.mu_at(f) + self.phys.les.as_ref().map_or(0.0, |l| l.mu_sgs_face[f]),
        }
    }
}

impl std::ops::Deref for Solution<'_> {
    type Target = State;
    fn deref(&self) -> &State {
        &self.state
    }
}

/// The field buffers that carry the solution from one iteration (or time
/// step) to the next.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Fields {
    pub u: Buf3,
    pub p: Buf,
    pub mass_flux: Buf,
    pub ub: Buf3,
    pub ub_set: Buf3,
    pub pb: Buf,
    pub grad_u: [Buf3; 3],
    pub grad_p: Buf3,
    pub psi: Buf3,
}

/// Work buffers of one iteration.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Work {
    pub zero_face: Buf,
    pub relax: Buf,
    pub cp: Buf,
    pub cn: Buf,
    pub bf: Buf3,
    pub val: Buf,
    pub rhs: Buf3,
    pub diag: Buf3,
    pub d: Buf,
    pub ds: Buf,
    pub dc: Buf,
    pub m: Buf,
    pub defect: Buf,
    pub through: Buf,
    pub cf: Buf,
    pub pval: Buf,
    pub prhs: Buf,
    pub pc: Buf,
    pub mc: Buf,
    pub gpc: Buf3,
    pub zero_boundary: Buf,
}

/// The flow solver state on one partition.
pub struct Flow {
    /// The communicator when this solver is one rank of several (MPI step
    /// W5): what the ranks must decide alike is reduced over it.
    pub(crate) comm: Option<foehncraft_mesh::decompose::SharedComm>,
    /// Number of cells of all ranks (the own cells on one rank).
    pub(crate) global_cells: usize,
    /// Host copy of the discretisation (geometry for the output).
    pub disc: Discretisation,
    /// Boundary arrays.
    pub bc: BoundaryArrays,
    /// Physics.
    pub phys: Physics,
    /// Settings.
    pub settings: Settings,
    /// Reference cell of the pressure (no pressure boundary): its local
    /// index on the rank that owns it (on ranks, `None` on the others).
    pub reference_cell: Option<usize>,
    /// On ranks: the rank that owns the reference cell (every rank knows
    /// it; its value there is handed to all, MPI).
    pub reference_rank: Option<usize>,
    /// One cell of each closed fluid part driven through a periodic pair
    /// in a case whose pressure level a boundary fixes elsewhere (the
    /// water of a pipe beside an air stream with an outlet): its pressure
    /// correction is pinned like that of the reference cell.
    pub(crate) part_references: Vec<usize>,
    /// Phase timings.
    pub timings: Timings,
    /// Multigrid setups done.
    pub amg_setups: usize,
    /// Net fluxes below this (kg/s) count as rest in a fluid that melts (0
    /// in any other case; [`Self::refresh_melt_drag`]).
    pub(crate) melt_rest: f64,
    /// The last pressure solve ran into its iteration limit on a hierarchy
    /// of an iteration before: the next one gets a new hierarchy. (At a
    /// start from rest the coefficients change by orders of magnitude from
    /// the first iteration to the second.) Not when a solve on a new
    /// hierarchy ran into the limit as well: a setup per iteration would
    /// then cost much and help nothing.
    hierarchy_behind: bool,
    /// The last solve on a new hierarchy stayed below its limit.
    hierarchy_helps: bool,
    /// The pressure matrix of the last multigrid setup on the host, once
    /// [`Flow::setup_matrix`] has fetched it.
    pub(crate) amg_matrix: Option<Vec<f64>>,
    /// The same matrix on the device, and whether it holds one that the
    /// host does not have yet.
    pub(crate) amg_kept: (Option<Buf>, bool),
    pub(crate) dev: Box<dyn FlowDevice>,
    pub(crate) f: Fields,
    pub(crate) w: Work,
    pub(crate) transient: bool,
    pub(crate) iteration: usize,
    /// Device copies of the last valid u, p and ṁ and its iteration, for
    /// the divergence report (D63).
    valid: Option<(Buf3, Buf, Buf, usize)>,
    /// The residuals of the outer iteration or corrector that diverged.
    pub(crate) diverged: Option<Residuals>,
    /// The velocity of the central correction when it is not the current
    /// one (the extrapolated velocity of a time step, set by
    /// [`crate::transient`]).
    pub(crate) central_u: Option<Buf3>,
    /// Some boundary face suppresses backflow (D29).
    no_backflow: bool,
    /// The convective outlets (D29), if any.
    pub(crate) conv: Option<Convective>,
    /// The momentum source S·V per cell (N) of a body force given by
    /// expressions (D53), added to the right-hand side of the momentum
    /// rows; `None` for a uniform body force (inside the rows).
    pub(crate) source: Option<Buf3>,
    /// The cell-quality remediation (D50): the mesh check and the changes.
    pub remediation: RemediationReport,
    /// ε² per cell of the Venkatakrishnan limiter of the velocities, as the
    /// device holds it (empty without one), for the adjoint.
    pub(crate) limiter_eps2: Vec<f64>,
    /// The passive scalars (D51), solved after the pressure correction of
    /// every outer iteration ([`Flow::add_scalars`]).
    pub(crate) scalars: Option<crate::scalar::Scalars>,
    /// The energy equation on the full mesh of a conjugate heat transfer
    /// case (stage 7d1): this flow runs on the fluid view.
    pub(crate) cht: Option<Box<crate::cht::Cht>>,
    /// Thermal radiation of a case without solid regions (BFB-3a, D460):
    /// the Monte Carlo transport on the flow's own mesh.
    pub(crate) radiation: Option<Box<crate::radiation::OwnMesh>>,
    /// The turbulence model (stage 6), solved before the scalars.
    pub(crate) turbulence: Option<crate::turbulence::Turbulence>,
    /// The subgrid model of a large-eddy simulation (step 37, LES1).
    pub(crate) les: Option<crate::les::Les>,
    /// The viscosity law of the fluid (step 41, P1).
    pub(crate) rheology: Option<Box<crate::rheology::Rheology>>,
    /// The partial slip at walls ([`crate::slip`]).
    pub(crate) slip: Option<crate::slip::Slip>,
    /// The crystallisation of a phase (step 41, P4).
    pub(crate) crystallisation: Option<Box<crate::crystallisation::Crystallisation>>,
    /// The mould behind the cavity walls (step 41, P5).
    pub(crate) mould: Option<Box<crate::mould::Mould>>,
    /// The fibres whose orientation the flow turns (step 41, P6).
    pub(crate) fibres: Option<Box<crate::fibres::Fibres>>,
    /// The cure of a phase (step 41, P7).
    pub(crate) cure: Option<Box<crate::cure::Cure>>,
    /// The number of uploads of the whole set boundary velocity
    /// ([`Flow::set_boundary_velocity`]).
    pub(crate) ub_uploads: u64,
    /// The inlets of the synthetic inflow on the device (GPU plan G6):
    /// their slots, and `ub_uploads` when the device last held the host's
    /// set boundary velocity with their fluctuations.
    pub(crate) synthetic: Option<(Vec<usize>, u64)>,
    /// The driving of the periodic pairs (D29), one per pair.
    pub(crate) periodic: Vec<PeriodicDriving>,
    /// Host copies of the cell masks of the periodic drivings that act on
    /// their own fluid part (index into `periodic`), for the balances.
    pub(crate) part_masks: Vec<(usize, std::sync::Arc<Vec<f64>>)>,
    /// Work face buffer of the mass-flow driving (the flux of a unit
    /// increment of the driving force).
    unit_flux: Option<Buf>,
    /// A boundary face of the module stands across the driving (a rib, a
    /// tube, a fin): a uniform force then raises a pressure of its own.
    drive_blocked: bool,
    blocked: Option<BlockedDrive>,
    /// Buffers of the coupled algorithm (allocated at its first iteration).
    pub(crate) coupled: Option<crate::coupled::CoupledWork>,
    /// Outer iterations of the coupled algorithm in which the multigrid
    /// setup of the momentum sweep failed and BiCGStab did the sweeps.
    pub sweep_fallbacks: usize,
    /// The message of the first such failure, until the run loop reports
    /// it.
    pub sweep_note: Option<String>,
    /// Multigrid setups of the momentum sweeps of the coupled algorithm.
    pub sweep_setups: usize,
    /// The hierarchies of the momentum sweeps kept between outer
    /// iterations (the content of a restart file).
    pub sweep: crate::coupled::SweepState,
    /// The length of the automatic pseudo-time step (computed at its first
    /// use).
    pub(crate) pseudo_length: Option<f64>,
    /// The per-face convection blend of the momentum equations (D174),
    /// made at the first assembly that needs it.
    pub(crate) face_blend: Option<FaceBlend>,
    /// The largest prescribed boundary speed for that step (computed at
    /// its first use, again after new boundary velocities).
    pub(crate) pseudo_speed: Option<f64>,
    /// The rotating zones of the moving reference frame (D55), if any.
    pub(crate) frames: Option<crate::frame::Frames>,
    /// The porous regions (D270), if any.
    pub(crate) porous: Option<crate::porous::Porous>,
    /// The swirl terms of an axisymmetric wedge (D469), if the case has
    /// wedge planes.
    pub(crate) wedge_swirl: Option<crate::wedge_swirl::WedgeSwirl>,
    /// The momentum sources of a two-way coupled spray in the current
    /// outer iteration (SP2, D250), if any.
    pub(crate) spray_momentum: Option<crate::spray::MomentumSource>,
    /// The mass an evaporating spray gives the gas (SP4, SP5): per spray
    /// cell (cell, kg/s), a source of the continuity.
    pub(crate) spray_mass: Option<Vec<(u32, f64)>>,
    /// The mass the fog hands over to parcels in the step (fog track C3,
    /// D400): per cell (cell, kg/s, ≤ 0), a sink of the continuity.
    pub(crate) fog_mass: Option<Vec<(u32, f64)>>,
    /// The volume sources of `[[sources]]` (step 35, BFB-4a), if any.
    pub(crate) volume_sources: Option<Box<crate::sources::Sources>>,
    /// Their net mass per cell (cell, kg/s), a source of the continuity.
    pub(crate) volume_mass: Option<Vec<(u32, f64)>>,
    /// Their momentum rows, S = E − β u.
    pub(crate) volume_momentum: Option<crate::spray::MomentumSource>,
    /// The host copy of the least-squares weights of the pressure (the
    /// balanced force of gravity applies the same operator, D154).
    pub(crate) lsq_p: foehncraft_fv::disc::Soa3,
    /// The interior faces that are walls now: the seal of a body that
    /// rests on its seat (relief valve stage RV2, [`crate::valve`]). Their
    /// mass flux and pressure-correction coefficient are zero.
    pub(crate) sealed: Vec<usize>,
    /// The balanced-force arrays of the Boussinesq buoyancy (stage 7b1).
    pub buoyancy: Option<Box<crate::buoyancy::Balanced>>,
    /// The Brinkman penalisation of immersed bodies (L13 stage 1, D226).
    pub immersed: Option<crate::immersed::Attached>,
    /// The device buffer of the buoyancy source B_P V of the momentum rows.
    buoyancy_source: Option<Buf3>,
    /// The pull of the surface tension on a melt pool per cell (N; step 41,
    /// stage M4).
    surface_pull: Option<Buf3>,
    /// The push of the solid of a strand on the melt per cell, its drag
    /// times its velocity (N; step 41, stage M5).
    strand_push: Option<Buf3>,
    /// The variable density ρ(T, p₀) of stage 7c.
    pub density: Option<Box<crate::density::Variable>>,
    /// Two fluids by the volume-of-fluid method (L3, MP1).
    pub vof: Option<Box<crate::vof::Vof>>,
    /// Gas bubbles in a liquid by the two-fluid model (L3, MP3).
    pub two_fluid: Option<Box<crate::twofluid::TwoFluid>>,
    /// The backward-difference coefficients (a₀, −a₁, −a₂, as the
    /// momentum time terms) and Δt of the current time step (`None` in a
    /// steady run): the mass source V ∂ρ/∂t of the continuity.
    pub(crate) density_time: Option<([f64; 3], f64)>,
    /// The step per cell and the positivity of a steady all-speed run
    /// (step 33, stage AS9a).
    pub(crate) local: Option<Box<crate::local_step::LocalStep>>,
    /// The mass source V ∂ρ/∂t per cell on the device (the continuity
    /// residual adds it).
    density_source: Option<Buf>,
    /// The continuity rows hold the volume of a phase change (MP2).
    vof_mass_source: bool,
    /// Two fluids on a mesh with faces that the last step did not have (a
    /// sliding interface): their fluxes are interpolated and need a
    /// projection before α moves with them.
    pub(crate) vof_new_faces: bool,
    /// The grid of a deforming mesh in the current step (D91, stage MS0).
    pub(crate) grid: Option<Box<crate::motion::Grid>>,
    /// The all-speed compressible form (step 33): ρ(p, T) with the local
    /// pressure and the density terms of the pressure equation.
    pub compressible: Option<Box<crate::compressible::State>>,
}

/// The driving of one periodic pair: a uniform body force β t̂ along the
/// translation, fixed (`pressure_gradient`) or adjusted after every
/// pressure correction so that the mass flow through side `b` is the
/// prescribed one (`mass_flow`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct PeriodicDriving {
    pub drive: crate::bc::Drive,
    pub direction: [f64; 3],
    /// 1 on the faces of side `b`, 0 elsewhere (a face field).
    pub plane: Buf,
    /// β (N/m³).
    pub beta: f64,
    /// The cells the force acts on when they are not all cells (the fluid
    /// part that the pair belongs to, in a case of several parts): 1 or 0
    /// per cell, and the same times the cell volume.
    pub cells: Option<(Buf, Buf)>,
}

/// Work buffers of the driving of a periodic module with something in the
/// way of the flow ([`Flow::blocked_unit_response`]).
pub(crate) struct BlockedDrive {
    /// The pressure φ that a unit driving force raises, one per pair; kept
    /// from call to call as the start value of the next solve.
    phi: Vec<Buf>,
    /// The continuity defect of the uniform response and the residual of φ.
    rhs: Buf,
    residual: Buf,
    /// The flux of the unit response that keeps continuity.
    flux: Buf,
    /// ∇φ.
    grad: Buf3,
}

/// The connected parts of the cells of `disc` (joined by interior and
/// periodic faces): the part of every cell and the number of parts.
pub(crate) fn cell_parts(disc: &Discretisation) -> (Vec<u32>, usize) {
    let nc = disc.n_cells;
    let mut up: Vec<u32> = (0..nc as u32).collect();
    fn root(up: &mut [u32], mut c: u32) -> u32 {
        while up[c as usize] != c {
            let g = up[up[c as usize] as usize];
            up[c as usize] = g;
            c = g;
        }
        c
    }
    for f in 0..disc.n_interior {
        let (o, n) = (disc.owner[f], disc.neighbour[f]);
        if (o as usize) >= nc || (n as usize) >= nc {
            continue;
        }
        let (a, b) = (root(&mut up, o), root(&mut up, n));
        if a != b {
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            up[hi as usize] = lo;
        }
    }
    let mut id = vec![u32::MAX; nc];
    let mut part = vec![0u32; nc];
    let mut n = 0u32;
    for (c, pc) in part.iter_mut().enumerate() {
        let r = root(&mut up, c as u32) as usize;
        if id[r] == u32::MAX {
            id[r] = n;
            n += 1;
        }
        *pc = id[r];
    }
    (part, n as usize)
}

/// The convective outlets of a transient run (D29): the device buffers of
/// the outlet equation and of the global mass balance.
///
/// Per time step [`crate::transient`] sets the old-level part c and β of
/// [`foehncraft_kernels::flow::UB_CONVECTIVE`]. When no boundary fixes the
/// pressure, the outlet velocities are shifted along the face normals after
/// every boundary update, by one common speed, so that the outflow through
/// the convective outlets equals the prescribed inflow exactly (the
/// pressure-correction equation is then compatible; its level is fixed in
/// the reference cell). Between time steps the outlets *hold*: β = 0 and
/// c = u_b, so a boundary update reproduces the boundary values of the last
/// step bitwise (a restart, a rejected step, a rewind).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Convective {
    /// c (per boundary face; the device buffer the boundary values read).
    pub c: Buf3,
    /// β (per boundary face).
    pub beta: Buf,
    /// U_c/Δn on the faces of outlets with a given convection velocity.
    given_dn: Buf,
    /// 1/Δn on the faces of outlets with the default convection velocity.
    default_dn: Buf,
    /// Area vectors of the convective faces (0 elsewhere).
    area: Buf3,
    /// Unit normals of the convective faces (0 elsewhere).
    normal: Buf3,
    /// Total area of the convective faces (m²).
    area_total: f64,
    /// Mass flux out of the domain through the other boundaries that fix
    /// the flux (kg/s; negative for a net inflow).
    pub q_other: f64,
    /// Shift the outlet velocities to the mass balance (no pressure
    /// boundary).
    balance: bool,
    /// Between time steps: β = 0, c = u_b, no balance shift.
    pub hold: bool,
}

impl Convective {
    /// The default convection velocity: the mean outflow speed through the
    /// convective outlets that carries the prescribed net inflow, ≥ 0.
    pub fn default_velocity(&self, rho: f64) -> f64 {
        if self.area_total > 0.0 {
            (-self.q_other / (rho * self.area_total)).max(0.0)
        } else {
            0.0
        }
    }
}

pub(crate) fn disc_with(
    mesh: &Mesh,
    geo: &Geometry,
    points: &std::collections::BTreeMap<String, BoundaryKind>,
) -> Result<Discretisation> {
    Discretisation::new(mesh, geo, &stencil_problem(mesh, points))
}

/// The least-squares weights of [`disc_with`] alone.
pub(crate) fn lsq_with(
    mesh: &Mesh,
    geo: &Geometry,
    points: &std::collections::BTreeMap<String, BoundaryKind>,
) -> Result<Soa3> {
    Discretisation::least_squares(mesh, geo, &stencil_problem(mesh, points))
}

/// The boundary stencil points as a problem: a fixed value where the point
/// is the face centroid, a zero gradient where it is projected.
fn stencil_problem(
    mesh: &Mesh,
    points: &std::collections::BTreeMap<String, BoundaryKind>,
) -> Problem {
    let mut prob = Problem::default();
    for p in &mesh.boundaries {
        let kind = points
            .get(&p.name)
            .copied()
            .unwrap_or(BoundaryKind::FixedValue);
        let b = match kind {
            BoundaryKind::FixedValue => Boundary::value(0.0),
            _ => Boundary::zero_gradient(),
        };
        prob.boundary.insert(p.name.clone(), b);
    }
    prob
}

/// The discretisations of the flow solver: the geometry, the matrix
/// structure and the least-squares weights of the velocity (boundary
/// stencil points at the face centroids, projected onto the face normal at
/// outlets and symmetry planes), and the least-squares weights of the
/// pressure (projected at walls and symmetry planes, where the pressure has
/// a zero normal gradient).
pub fn discretisation(
    mesh: &Mesh,
    geo: &Geometry,
    bc: &BoundaryArrays,
) -> Result<(Discretisation, Soa3)> {
    let d = disc_with(mesh, geo, &bc.u_points)?;
    let lsq_p = lsq_with(mesh, geo, &bc.p_points)?;
    Ok((d, lsq_p))
}

/// Where a flow runs.
#[derive(Debug, Clone)]
pub struct Target {
    /// Device name: `cpu` or `cuda`.
    pub device: String,
    /// CPU threads.
    pub threads: Option<usize>,
    /// PTX module of the CUDA device.
    pub ptx: std::path::PathBuf,
    /// The other ranks, when this solver is one rank of several (MPI step
    /// W5): the discretisation is then that of the rank's local mesh with
    /// its halo cells.
    pub ranks: Option<foehncraft_mesh::decompose::Ranks>,
}

impl Default for Target {
    fn default() -> Self {
        Self {
            device: "cpu".into(),
            threads: None,
            ptx: std::path::PathBuf::new(),
            ranks: None,
        }
    }
}

/// Fills the halo cells of the balanced force `bc` per cell (the own cells
/// `..nc` given) by the exchange of the cell buffers `b`.
fn halo_of_force(dev: &mut dyn FlowDevice, b: Buf3, nc: usize, bc: &mut [[f64; 3]]) -> Result<()> {
    for (i, bi) in b.all().into_iter().enumerate() {
        let own: Vec<f64> = bc[..nc].iter().map(|g| g[i]).collect();
        dev.upload(bi, &own)?;
        for (g, x) in bc.iter_mut().zip(dev.download_with_halo(bi)?) {
            g[i] = x;
        }
    }
    Ok(())
}

impl Flow {
    /// A solver with the fields at `u0`, `p0` and the fluxes of `u0`;
    /// `reference_cell` fixes the pressure level when no boundary does.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        disc: (Discretisation, Soa3),
        bc: BoundaryArrays,
        phys: Physics,
        settings: Settings,
        u0: [f64; 3],
        p0: f64,
        reference_cell: Option<usize>,
        target: &Target,
    ) -> Result<Self> {
        Self::on(disc, bc, phys, settings, false, reference_cell, target).and_then(|mut s| {
            let nc = s.disc.n_cells;
            s.initialise(
                &Soa3 {
                    x: vec![u0[0]; nc],
                    y: vec![u0[1]; nc],
                    z: vec![u0[2]; nc],
                },
                &vec![p0; nc],
            )?;
            Ok(s)
        })
    }

    /// A solver on `target` with zero fields; set them with
    /// [`initialise`](Self::initialise) or [`load`](Self::load).
    pub fn on(
        (disc, lsq_p): (Discretisation, Soa3),
        mut bc: BoundaryArrays,
        phys: Physics,
        settings: Settings,
        transient: bool,
        reference_cell: Option<usize>,
        target: &Target,
    ) -> Result<Self> {
        settings.validate(transient)?;
        // cell-quality remediation (D50); with several ranks (stage 7) the
        // largest skewness is to be reduced over the ranks, so that all of
        // them take the same schemes
        let skew = face_skewness(&disc);
        let max_skewness = skew.iter().copied().fold(0.0, f64::max);
        let max_skewness = match &target.ranks {
            Some(r) => r.comm.max(max_skewness),
            None => max_skewness,
        };
        // the limiter acts near poor cells only (D609) where the
        // remediation brought it and the case sets nothing like it
        let near_only = settings.momentum.limiter == LimiterKind::None
            && settings.face_velocity == FaceVelocity::Interpolated;
        let (settings, changes) = settings.remedied(max_skewness);
        let mut remediation = {
            let lim = settings.skewness_limit;
            let (skewed_faces, poor_cells) = skew_counts(&disc, &skew, lim);
            RemediationReport {
                skewness_limit: lim,
                skewed_faces,
                poor_cells,
                max_skewness,
                changes,
                wall_cells: 0,
                limited_cells: 0,
            }
        };
        // the Gauss pressure gradient: its weights, every boundary pressure
        // enters, extrapolated with the last gradient; where that feeds back
        // on the gradient too strongly (D478) the wall and inlet pressure
        // is the cell value
        let lsq_p = if settings.pressure_gradient == PressureGradient::Gauss {
            let rho = wall_feedback(&disc, &bc.pb_rule);
            let ni = disc.n_interior;
            for (fb, a) in bc.p_zero_gradient.iter_mut().enumerate() {
                let c = disc.owner[ni + fb] as usize;
                let strong = bc.pb_rule[fb] == k::PB_EXTRAPOLATE && rho[c] >= WALL_FEEDBACK_LIMIT;
                *a = if strong { 1.0 } else { 0.0 };
            }
            remediation.wall_cells = rho.iter().filter(|&&r| r >= WALL_FEEDBACK_LIMIT).count();
            gauss_weights_sealed(&disc, &lsq_p)
        } else {
            lsq_p
        };
        let nc = disc.n_cells;
        let nf = disc.n_faces;
        let nb = nf - disc.n_interior;
        // the per-cell ε² of the Venkatakrishnan limiter, also when only the
        // bounded face velocity (D50) takes it (`gradients` uses that limiter
        // when the convection scheme has none)
        let venkat = match settings.momentum.limiter {
            LimiterKind::Venkatakrishnan => true,
            LimiterKind::None => settings.face_velocity == FaceVelocity::Bounded,
            LimiterKind::VenkatakrishnanWang | LimiterKind::BarthJespersen | LimiterKind::Mlp => {
                false
            }
        };
        let mut eps2 = if venkat {
            disc.venkat_eps2(settings.momentum.limiter_k)
        } else {
            Vec::new()
        };
        if settings.face_velocity == FaceVelocity::Bounded && !remediation.changes.is_empty() {
            let mut limited = disc.n_cells;
            if near_only {
                let lim = LIMITED_SKEWNESS.min(settings.skewness_limit);
                let near = limited_cells(&disc, &skew, lim, target.ranks.as_ref());
                limited = near[..disc.n_cells].iter().filter(|&&l| l).count();
                for (e, near) in eps2.iter_mut().zip(near) {
                    if !near {
                        *e = UNLIMITED;
                    }
                }
            }
            let mut all = [limited as i64];
            if let Some(r) = &target.ranks {
                r.comm.all_sum_i64(&mut all);
            }
            remediation.limited_cells = all[0] as usize;
        }
        let mut dev = device::create(
            &target.device,
            &Setup {
                disc: &disc,
                lsq_p: &lsq_p,
                bc: &bc,
                rho: phys.rho,
                mu: phys.mu,
                mu_face: phys.mu_face.as_deref().map(|v| v.as_slice()),
                eps2: &eps2,
                threads: target.threads,
                ranks: target.ranks.clone(),
            },
            &target.ptx,
        )?;
        dev.set_multigrid_refresh(settings.multigrid_refresh == MultigridRefresh::Values);
        // a density per cell and face (D194: several fluids; 7c sets its
        // own after the energy equation)
        if let Some(r) = &phys.rho_var {
            dev.set_density(&r.0, &r.1)?;
        }
        let stored = disc.sell.stored();
        let cell3 = |dev: &mut Box<dyn FlowDevice>| -> Result<Buf3> {
            Ok(Buf3 {
                x: dev.alloc(nc)?,
                y: dev.alloc(nc)?,
                z: dev.alloc(nc)?,
            })
        };
        let u = cell3(&mut dev)?;
        let grad_u = [cell3(&mut dev)?, cell3(&mut dev)?, cell3(&mut dev)?];
        let grad_p = cell3(&mut dev)?;
        let psi = cell3(&mut dev)?;
        for b in psi.all() {
            dev.fill(b, 1.0)?;
        }
        let ub_set = Buf3 {
            x: dev.alloc(nb)?,
            y: dev.alloc(nb)?,
            z: dev.alloc(nb)?,
        };
        dev.upload(ub_set.x, &bc.ub[0])?;
        dev.upload(ub_set.y, &bc.ub[1])?;
        dev.upload(ub_set.z, &bc.ub[2])?;
        let ub = Buf3 {
            x: dev.alloc(nb)?,
            y: dev.alloc(nb)?,
            z: dev.alloc(nb)?,
        };
        let f = Fields {
            u,
            p: dev.alloc(nc)?,
            mass_flux: dev.alloc(nf)?,
            ub,
            ub_set,
            pb: dev.alloc(nb)?,
            grad_u,
            grad_p,
            psi,
        };
        let w = Work {
            zero_face: dev.alloc(nf)?,
            relax: dev.alloc(nf)?,
            cp: dev.alloc(nf)?,
            cn: dev.alloc(nf)?,
            bf: Buf3 {
                x: dev.alloc(nf)?,
                y: dev.alloc(nf)?,
                z: dev.alloc(nf)?,
            },
            val: dev.alloc(stored)?,
            rhs: cell3(&mut dev)?,
            diag: cell3(&mut dev)?,
            d: dev.alloc(nc)?,
            ds: dev.alloc(nc)?,
            dc: dev.alloc(nc)?,
            m: dev.alloc(nf)?,
            defect: dev.alloc(nc)?,
            through: dev.alloc(nc)?,
            cf: dev.alloc(nf)?,
            pval: dev.alloc(stored)?,
            prhs: dev.alloc(nc)?,
            pc: dev.alloc(nc)?,
            mc: dev.alloc(nf)?,
            gpc: cell3(&mut dev)?,
            zero_boundary: dev.alloc(nb)?,
        };
        // on ranks a pressure boundary anywhere fixes the level everywhere
        let any = |local: bool| match &target.ranks {
            Some(r) => r.comm.max(if local { 1.0 } else { 0.0 }) > 0.0,
            None => local,
        };
        let has_pressure = any(bc.has_pressure());
        let reference_cell = if has_pressure {
            None
        } else {
            Some(reference_cell.unwrap_or(0))
        };
        // on ranks `reference_cell` is a cell of the whole mesh: the rank
        // that owns it keeps its local index, the others only the rank
        let (reference_cell, reference_rank) = match (&target.ranks, reference_cell) {
            (Some(r), Some(g)) => {
                let owner = *r
                    .owner
                    .get(g)
                    .context("the reference cell is not in the mesh")?
                    as usize;
                let local = (owner == r.comm.rank())
                    .then(|| {
                        r.position[..disc.n_cells]
                            .iter()
                            .position(|&p| p as usize == g)
                    })
                    .flatten();
                (local, Some(owner))
            }
            (_, c) => (c, None),
        };
        // the driving of periodic pairs runs on ranks (MPI step W10): its
        // fluxes through side `b` are dot products over the faces of own
        // cells, summed exactly over the ranks, and every rank holds every
        // pair (with the faces of its part, possibly none)
        if target.ranks.is_some() {
            anyhow::ensure!(
                !any(bc.ub_rule.contains(&k::UB_CONVECTIVE)),
                "convective outlets do not run on ranks yet (MPI step W5)"
            );
        }
        let no_backflow = bc.flux_kind.contains(&k::FLUX_PRESSURE_NO_BACKFLOW);
        let conv = if bc.ub_rule.contains(&k::UB_CONVECTIVE) {
            let (c, beta) = dev.convective_buffers();
            let ni = disc.n_interior;
            let mut given = vec![0.0; nb];
            let mut default = vec![0.0; nb];
            let mut area = [vec![0.0; nb], vec![0.0; nb], vec![0.0; nb]];
            let mut normal = [vec![0.0; nb], vec![0.0; nb], vec![0.0; nb]];
            let mut area_total = 0.0;
            for fb in 0..nb {
                if bc.ub_rule[fb] != k::UB_CONVECTIVE {
                    continue;
                }
                let f = fb + ni;
                let sv = [
                    disc.face_area.x[f],
                    disc.face_area.y[f],
                    disc.face_area.z[f],
                ];
                let a = (sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2]).sqrt();
                let o = disc.owner[f] as usize;
                // the distance from the owner centroid to the face plane
                let dn = (0..3)
                    .map(|i| {
                        let xf = [
                            disc.face_centroid.x[f],
                            disc.face_centroid.y[f],
                            disc.face_centroid.z[f],
                        ];
                        let xc = [
                            disc.cell_centroid.x[o],
                            disc.cell_centroid.y[o],
                            disc.cell_centroid.z[o],
                        ];
                        (xf[i] - xc[i]) * sv[i] / a
                    })
                    .sum::<f64>();
                anyhow::ensure!(
                    dn > 0.0,
                    "a convective-outlet face lies behind the centroid of its cell"
                );
                if bc.convection[fb] > 0.0 {
                    given[fb] = bc.convection[fb] / dn;
                } else {
                    default[fb] = 1.0 / dn;
                }
                for i in 0..3 {
                    area[i][fb] = sv[i];
                    normal[i][fb] = sv[i] / a;
                }
                area_total += a;
            }
            let mut put = |v: &[f64]| -> Result<Buf> {
                let b = dev.alloc(nb)?;
                dev.upload(b, v)?;
                Ok(b)
            };
            let given_dn = put(&given)?;
            let default_dn = put(&default)?;
            let area = Buf3 {
                x: put(&area[0])?,
                y: put(&area[1])?,
                z: put(&area[2])?,
            };
            let normal = Buf3 {
                x: put(&normal[0])?,
                y: put(&normal[1])?,
                z: put(&normal[2])?,
            };
            Some(Convective {
                c,
                beta,
                given_dn,
                default_dn,
                area,
                normal,
                area_total,
                q_other: fixed_outflow(&disc, &bc, &bc.ub, &phys),
                balance: !bc.has_pressure(),
                hold: true,
            })
        } else {
            None
        };
        // several fluid parts (one rank): the closed parts get reference
        // cells, the driving of a periodic pair acts on its own part
        let closed_parts = bc.closed_parts;
        let (part, n_parts) = if (bc.drives.is_empty() && !closed_parts) || target.ranks.is_some() {
            (Vec::new(), 1)
        } else {
            cell_parts(&disc)
        };
        let mut part_references = Vec::new();
        if n_parts > 1 {
            let ni = disc.n_interior;
            let mut pinned = vec![false; n_parts];
            for (fb, &k) in bc.flux_kind.iter().enumerate() {
                if k == foehncraft_kernels::flow::FLUX_PRESSURE
                    || k == foehncraft_kernels::flow::FLUX_PRESSURE_NO_BACKFLOW
                {
                    pinned[part[disc.owner[ni + fb] as usize] as usize] = true;
                }
            }
            if let Some(r) = reference_cell {
                pinned[part[r] as usize] = true;
            }
            let mut closed_periodic = vec![false; n_parts];
            for f in disc.periodic..ni {
                closed_periodic[part[disc.owner[f] as usize] as usize] = true;
            }
            for k in 0..n_parts {
                if (closed_periodic[k] || closed_parts)
                    && !pinned[k]
                    && let Some(c) = part.iter().position(|&p| p as usize == k)
                {
                    part_references.push(c);
                }
            }
        }
        let mut periodic = Vec::new();
        let mut part_masks = Vec::new();
        for d in &bc.drives {
            let mut v = vec![0.0; nf];
            v[d.b_faces.clone()].iter_mut().for_each(|x| *x = 1.0);
            let plane = dev.alloc(nf)?;
            dev.upload(plane, &v)?;
            let cells = if n_parts > 1 && d.drive != crate::bc::Drive::None {
                let mut on = vec![false; n_parts];
                for f in d.b_faces.clone() {
                    on[part[disc.owner[f] as usize] as usize] = true;
                }
                let mask: Vec<f64> = part
                    .iter()
                    .map(|&p| if on[p as usize] { 1.0 } else { 0.0 })
                    .collect();
                if mask.iter().all(|&m| m == 1.0) {
                    None
                } else {
                    let mv: Vec<f64> = mask
                        .iter()
                        .zip(&disc.cell_volume)
                        .map(|(m, v)| m * v)
                        .collect();
                    let (b0, b1) = (dev.alloc(nc)?, dev.alloc(nc)?);
                    dev.upload(b0, &mask)?;
                    dev.upload(b1, &mv)?;
                    part_masks.push((periodic.len(), std::sync::Arc::new(mask)));
                    Some((b0, b1))
                }
            } else {
                None
            };
            periodic.push(PeriodicDriving {
                drive: d.drive,
                direction: d.direction,
                plane,
                beta: match d.drive {
                    crate::bc::Drive::PressureGradient(g) => g,
                    _ => 0.0,
                },
                cells,
            });
        }
        let unit_flux = if periodic
            .iter()
            .any(|d| matches!(d.drive, crate::bc::Drive::MassFlow(_)))
        {
            Some(dev.alloc(nf)?)
        } else {
            None
        };
        let comm = target.ranks.as_ref().map(|r| r.comm.clone());
        let drive_blocked = {
            let [sx, sy, sz] = [&disc.face_area.x, &disc.face_area.y, &disc.face_area.z];
            let across = periodic.iter().any(|d| {
                let t = d.direction;
                matches!(d.drive, crate::bc::Drive::MassFlow(_))
                    && (disc.n_interior..nf).any(|f| {
                        let s = [sx[f], sy[f], sz[f]];
                        let along = s[0] * t[0] + s[1] * t[1] + s[2] * t[2];
                        let size = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                        along.abs() > 1e-6 * size
                    })
            });
            match &comm {
                Some(c) => {
                    let mut n = [i64::from(across)];
                    c.all_sum_i64(&mut n);
                    n[0] > 0
                }
                None => across,
            }
        };
        let global_cells = match &comm {
            Some(c) => {
                let mut n = [disc.n_cells as i64];
                c.all_sum_i64(&mut n);
                n[0] as usize
            }
            None => disc.n_cells,
        };
        Ok(Self {
            comm,
            global_cells,
            disc,
            bc,
            phys,
            settings,
            reference_cell,
            reference_rank,
            part_references,
            timings: Timings::default(),
            amg_setups: 0,
            melt_rest: 0.0,
            hierarchy_behind: false,
            hierarchy_helps: false,
            amg_matrix: None,
            amg_kept: (None, false),
            dev,
            f,
            w,
            transient,
            iteration: 0,
            valid: None,
            diverged: None,
            central_u: None,
            no_backflow,
            conv,
            source: None,
            remediation,
            limiter_eps2: eps2,
            scalars: None,
            cht: None,
            radiation: None,
            turbulence: None,
            les: None,
            rheology: None,
            slip: None,
            crystallisation: None,
            mould: None,
            fibres: None,
            cure: None,
            ub_uploads: 0,
            synthetic: None,
            periodic,
            part_masks,
            unit_flux,
            drive_blocked,
            blocked: None,
            coupled: None,
            sweep_fallbacks: 0,
            sweep_note: None,
            sweep_setups: 0,
            sweep: Default::default(),
            pseudo_length: None,
            face_blend: None,
            pseudo_speed: None,
            frames: None,
            porous: None,
            wedge_swirl: None,
            spray_momentum: None,
            spray_mass: None,
            fog_mass: None,
            volume_sources: None,
            volume_mass: None,
            volume_momentum: None,
            lsq_p,
            sealed: Vec::new(),
            buoyancy: None,
            immersed: None,
            buoyancy_source: None,
            surface_pull: None,
            strand_push: None,
            density: None,
            vof: None,
            two_fluid: None,
            density_time: None,
            local: None,
            grid: None,
            density_source: None,
            vof_mass_source: false,
            vof_new_faces: false,
            compressible: None,
        })
    }

    /// The uniform body force (N/m³): the one of the case plus the driving
    /// of the periodic pairs (D29).
    pub fn body_force(&self) -> [f64; 3] {
        let mut b = self.phys.body_force;
        for d in self.periodic.iter().filter(|d| d.cells.is_none()) {
            for (bi, ti) in b.iter_mut().zip(d.direction) {
                *bi += d.beta * ti;
            }
        }
        b
    }

    /// The physics with the driving of the periodic pairs in the body
    /// force (for the output and the balances).
    pub fn physics(&self) -> Physics {
        let part_drive = (!self.part_masks.is_empty()).then(|| {
            let nc = self.disc.n_cells;
            let mut f = [vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]];
            for (i, mask) in &self.part_masks {
                let d = &self.periodic[*i];
                for (fi, ti) in f.iter_mut().zip(d.direction) {
                    for (v, m) in fi.iter_mut().zip(mask.iter()) {
                        *v += d.beta * ti * m;
                    }
                }
            }
            std::sync::Arc::new(f)
        });
        Physics {
            body_force: self.body_force(),
            part_drive,
            ..self.phys.clone()
        }
    }

    /// The driving force β (N/m³) of each periodic pair, along its
    /// translation.
    pub fn periodic_force(&self) -> Vec<f64> {
        self.periodic.iter().map(|d| d.beta).collect()
    }

    /// The mass flow (kg/s) through side `b` of each periodic pair, from
    /// the current fluxes.
    pub fn periodic_mass_flow(&mut self) -> Result<Vec<f64>> {
        let m = self.f.mass_flux;
        let planes: Vec<Buf> = self.periodic.iter().map(|d| d.plane).collect();
        planes.into_iter().map(|p| self.dev.dot(m, p)).collect()
    }

    /// The mass-flow driving of the periodic pairs (D29), after the
    /// corrections of the fluxes `w.mc` and the velocity: β changes by δβ
    /// so that the flux through side `b` is the prescribed one. The
    /// velocity follows a uniform force increment by δβ D^C t̂ (the
    /// response of the SIMPLEC rows), the fluxes by the flux of that
    /// increment.
    pub(crate) fn drive_mass_flow(&mut self) -> Result<()> {
        let Some(unit) = self.unit_flux else {
            return Ok(());
        };
        let (f, w) = (self.f, self.w);
        for i in 0..self.periodic.len() {
            let d = self.periodic[i];
            let crate::bc::Drive::MassFlow(target) = d.drive else {
                continue;
            };
            for (g, t) in w.gpc.all().into_iter().zip(d.direction) {
                match d.cells {
                    Some((mask, _)) => self.dev.product(g, t, w.dc, mask)?,
                    None => self.dev.lincomb(g, t, w.dc, 0.0, w.dc)?,
                }
            }
            self.dev.delta_flux(w.gpc, unit)?;
            let response = self.blocked_unit_response(i, unit)?;
            let unit = response.map_or(unit, |(flux, _)| flux);
            let k = self.dev.dot(unit, d.plane)?;
            let q = self.dev.dot(w.mc, d.plane)?;
            anyhow::ensure!(
                k > 0.0,
                "the periodic pair cannot be driven: no flux follows a force along its translation"
            );
            let db = (target - q) / k;
            self.dev.lincomb(w.mc, 1.0, w.mc, db, unit)?;
            for (u, g) in f.u.all().into_iter().zip(w.gpc.all()) {
                self.dev.lincomb(u, 1.0, u, db, g)?;
            }
            if let Some((_, phi)) = response {
                self.dev.lincomb(f.p, 1.0, f.p, db, phi)?;
            }
            self.periodic[i].beta += db;
        }
        Ok(())
    }

    /// The response of a module with something in the way (a rib, a tube, a
    /// fin, an immersed body) to a unit driving force: the uniform force
    /// alone would push the flow through the walls, D^C t̂ breaks
    /// continuity, and the mass-flow driving would add that defect in every
    /// outer iteration. So the pressure φ of the unit force is solved
    /// with the matrix of the pressure correction, ∇·(D^C (t̂ − ∇φ)) = 0,
    /// and the velocity (`w.gpc`), the flux and the pressure follow the
    /// force together. Returns the flux and φ; `None` for a straight
    /// module, whose uniform response keeps continuity by itself.
    fn blocked_unit_response(&mut self, i: usize, unit: Buf) -> Result<Option<(Buf, Buf)>> {
        let other_rows = self.compressible.is_some()
            || self.vof.is_some()
            || self.two_fluid.is_some()
            || self.spray_mass.is_some()
            || self.fog_mass.is_some()
            || self.volume_mass.is_some();
        if other_rows || !(self.drive_blocked || self.immersed.is_some()) {
            return Ok(None);
        }
        let w = self.w;
        if self.blocked.is_none() {
            let (nc, nf) = (self.disc.n_cells, self.disc.n_faces);
            let mut phi = Vec::with_capacity(self.periodic.len());
            for _ in 0..self.periodic.len() {
                let b = self.dev.alloc(nc)?;
                self.dev.fill(b, 0.0)?;
                phi.push(b);
            }
            self.blocked = Some(BlockedDrive {
                phi,
                rhs: self.dev.alloc(nc)?,
                residual: self.dev.alloc(nc)?,
                flux: self.dev.alloc(nf)?,
                grad: Buf3 {
                    x: self.dev.alloc(nc)?,
                    y: self.dev.alloc(nc)?,
                    z: self.dev.alloc(nc)?,
                },
            });
        }
        let Some(b) = self.blocked.as_ref() else {
            return Ok(None);
        };
        let (phi, rhs, residual, flux, grad) = (b.phi[i], b.rhs, b.residual, b.flux, b.grad);
        // the matrix of the pressure correction again, with the pinned cells
        self.dev.pressure_rows(w.cf, unit, w.pval, rhs)?;
        for c in self.reference_cell.iter().chain(&self.part_references) {
            let pos = self.disc.sell.pos(*c, 0);
            self.dev.scale_entry(w.pval, pos, 2.0)?;
        }
        // φ changes little from one iteration to the next: solve only for
        // what the last one leaves
        self.dev.matrix_product(w.pval, phi, residual)?;
        self.dev.lincomb(residual, 1.0, rhs, -1.0, residual)?;
        let (left, all) = (self.dev.sum_sq(residual)?, self.dev.sum_sq(rhs)?);
        if left > 1e-4 * all {
            let (pc, cg) = self.pressure_krylov();
            let s = &self.settings.pressure;
            let limit = s.max_iter;
            let tol = (1e-2 * (all / left).sqrt()).min(0.1);
            self.dev.solve(w.pval, rhs, phi, pc, cg, tol, limit)?;
            if let Some(shift) = self.reference_value(phi)? {
                self.dev.subtract(phi, shift)?;
            }
        }
        self.dev.correct_fluxes(w.cf, unit, phi, flux)?;
        self.dev.gradient(
            Lsq::Pressure,
            phi,
            Mask::PressureCorrection,
            w.zero_boundary,
            grad,
        )?;
        self.dev.correct_velocity(w.dc, grad, w.gpc)?;
        Ok(Some((flux, phi)))
    }

    /// Sets the momentum source of a body force given by expressions
    /// (D53): `s` per unit volume (N/m³) per cell; uploaded as S·V.
    pub fn set_momentum_source(&mut self, s: [Vec<f64>; 3]) -> Result<()> {
        let nc = self.disc.n_cells;
        let b = match self.source {
            Some(b) => b,
            None => {
                let b = Buf3 {
                    x: self.dev.alloc(nc)?,
                    y: self.dev.alloc(nc)?,
                    z: self.dev.alloc(nc)?,
                };
                self.source = Some(b);
                b
            }
        };
        for (i, bi) in b.all().into_iter().enumerate() {
            let sv: Vec<f64> = s[i]
                .iter()
                .zip(&self.disc.cell_volume)
                .map(|(a, v)| a * v)
                .collect();
            self.dev.upload(bi, &sv)?;
        }
        self.phys.source = Some(std::sync::Arc::new(s));
        Ok(())
    }

    /// The device and the turbulence model, borrowed together (the
    /// correction fields of D104 upload into the model's buffers).
    pub fn device_and_turbulence(
        &mut self,
    ) -> (
        &mut dyn crate::device::FlowDevice,
        Option<&mut crate::turbulence::Turbulence>,
    ) {
        (self.dev.as_mut(), self.turbulence.as_mut())
    }

    /// Sets the Brinkman sink s_P (kg/s) per local cell of immersed bodies
    /// (L13 stage 1, D226; [`crate::immersed`]).
    pub fn set_immersed(&mut self, sink: &[f64]) -> Result<()> {
        let nc = self.disc.n_cells;
        anyhow::ensure!(
            sink.len() == nc,
            "immersed sink: {} values for {nc} cells",
            sink.len()
        );
        let b = match &self.immersed {
            Some(a) => a.sink,
            None => {
                let b = self.dev.alloc(nc)?;
                self.immersed = Some(crate::immersed::Attached { sink: b });
                b
            }
        };
        self.dev.upload(b, sink)?;
        self.phys.sink = Some(std::sync::Arc::new(sink.to_vec()));
        Ok(())
    }

    /// Sets the solid fraction of the output and χ of a topology design
    /// (L13 stage 1, D226); both per local cell.
    pub fn set_immersed_fields(&mut self, solid: Vec<f64>, design: Vec<f64>) {
        self.phys.immersed_fields = Some(std::sync::Arc::new((solid, design)));
    }

    /// Keeps a device copy of the current u, p and ṁ as the last valid
    /// state (D63): three cell fields and one face field, copied on the
    /// device, against the dozens of passes of an iteration.
    pub fn keep_valid(&mut self) -> Result<()> {
        let (nc, nf) = (self.disc.n_cells, self.disc.n_faces);
        let v = match self.valid {
            Some(v) => v,
            None => {
                let u = Buf3 {
                    x: self.dev.alloc(nc)?,
                    y: self.dev.alloc(nc)?,
                    z: self.dev.alloc(nc)?,
                };
                (u, self.dev.alloc(nc)?, self.dev.alloc(nf)?, 0)
            }
        };
        for (a, b) in self.f.u.all().into_iter().zip(v.0.all()) {
            self.dev.copy(a, b)?;
        }
        self.dev.copy(self.f.p, v.1)?;
        self.dev.copy(self.f.mass_flux, v.2)?;
        self.valid = Some((v.0, v.1, v.2, self.iteration));
        if let Some(sc) = self.scalars.as_mut() {
            sc.keep_valid(self.dev.as_mut())?;
        }
        // the temperature of a conjugate case lives in the energy view
        if let Some((sc, dev)) = crate::cht::energy_fields(self) {
            sc.keep_valid(dev)?;
        }
        if let Some(t) = self.turbulence.as_mut() {
            t.keep_valid(self.dev.as_mut())?;
        }
        crate::les_interface::keep_valid(self)
    }

    /// Puts the last valid state of [`keep_valid`](Self::keep_valid) back
    /// with its boundary values and gradients; false when none was kept.
    pub fn rewind(&mut self) -> Result<bool> {
        let Some((u, p, m, it)) = self.valid else {
            return Ok(false);
        };
        for (a, b) in u.all().into_iter().zip(self.f.u.all()) {
            self.dev.copy(a, b)?;
        }
        self.dev.copy(p, self.f.p)?;
        self.dev.copy(m, self.f.mass_flux)?;
        if let Some(sc) = self.scalars.as_mut() {
            sc.rewind(self.dev.as_mut())?;
        }
        if let Some((sc, dev)) = crate::cht::energy_fields(self) {
            sc.rewind(dev)?;
        }
        if let Some(t) = self.turbulence.as_mut() {
            t.rewind(self.dev.as_mut())?;
        }
        crate::les_interface::rewind(self)?;
        self.iteration = it;
        // the kept hierarchies of the momentum sweeps belong to later
        // matrices
        self.sweep = Default::default();
        // a steady run of the all-speed form (stage AS9a): the density of
        // the state put back (a time step takes its own back,
        // `density_step_back`)
        if self.compressible.is_some() && self.density_time.is_none() {
            self.local_step_rewind();
            self.refresh_density()?;
        }
        self.refresh_buoyancy()?;
        self.update_boundaries()?;
        self.gradients()?;
        Ok(true)
    }

    /// Sets velocity and pressure and starts from the fluxes of the
    /// interpolated velocity (no pressure terms).
    pub fn initialise(&mut self, u: &Soa3, p: &[f64]) -> Result<()> {
        let started;
        let u = if self
            .periodic
            .iter()
            .any(|d| matches!(d.drive, crate::bc::Drive::MassFlow(_)))
        {
            started = self.with_mass_flow(u)?;
            &started
        } else {
            u
        };
        self.dev.upload(self.f.u.x, &u.x)?;
        self.dev.upload(self.f.u.y, &u.y)?;
        self.dev.upload(self.f.u.z, &u.z)?;
        self.dev.upload(self.f.p, p)?;
        if let Some(cv) = self.conv {
            // the convective outlets start from the owner velocity
            let (ni, nb) = (
                self.disc.n_interior,
                self.disc.n_faces - self.disc.n_interior,
            );
            let mut c = [vec![0.0; nb], vec![0.0; nb], vec![0.0; nb]];
            for (fb, &rule) in self.bc.ub_rule.iter().enumerate().take(nb) {
                if rule == k::UB_CONVECTIVE {
                    let o = self.disc.owner[fb + ni] as usize;
                    c[0][fb] = u.x[o];
                    c[1][fb] = u.y[o];
                    c[2][fb] = u.z[o];
                }
            }
            for (b, v) in cv.c.all().into_iter().zip(&c) {
                self.dev.upload(b, v)?;
            }
            self.dev.fill(cv.beta, 0.0)?;
            self.conv = Some(Convective { hold: true, ..cv });
        }
        self.update_boundaries()?;
        if self.compressible.is_some() {
            // the all-speed form (step 33): the density and the mass of
            // the start pressure
            self.refresh_density()?;
            let comm = self.dev.comm();
            if let Some(d) = self.density.as_deref_mut() {
                d.start_mass_from_state(comm.as_ref());
            }
        }
        self.gradients()?;
        let a = self.flux_args(None, self.w.zero_face, None);
        self.dev.mass_flux(&a, self.f.mass_flux)
    }

    /// The face fluxes of the interpolated cell velocity as it is now (no
    /// pressure terms), with the boundary values and gradients brought up
    /// to date: what [`initialise`](Self::initialise) does after it has set
    /// the fields. For a velocity set from outside the solver (the stepping
    /// API, D105), so that the next iteration starts from fluxes of that
    /// velocity and not from those of the field it replaced.
    pub fn fluxes_from_velocity(&mut self) -> Result<()> {
        self.update_boundaries()?;
        self.gradients()?;
        let a = self.flux_args(None, self.w.zero_face, None);
        self.dev.mass_flux(&a, self.f.mass_flux)
    }

    /// The start velocity `u` with a uniform velocity along the
    /// translation of each periodic pair driven by its mass flow (D29)
    /// added, so that the flow through side `b` (from the owner
    /// velocities) is the prescribed one.
    fn with_mass_flow(&mut self, u: &Soa3) -> Result<Soa3> {
        let mut masks = Vec::with_capacity(self.periodic.len());
        for i in 0..self.periodic.len() {
            masks.push(match self.periodic[i].cells {
                Some((m, _)) => Some(self.dev.download(m)?),
                None => None,
            });
        }
        let mut u = u.clone();
        let d = &self.disc;
        for ((pd, bd), mask) in self.periodic.iter().zip(&self.bc.drives).zip(&masks) {
            let crate::bc::Drive::MassFlow(target) = pd.drive else {
                continue;
            };
            // exact sums, over all ranks (side `b` of a rank holds the faces
            // of its own cells; MPI step W10)
            use foehncraft_core::exact::ExactSum;
            let (mut q, mut q_unit) = (ExactSum::new(), ExactSum::new());
            for f in bd.b_faces.clone() {
                let o = d.owner[f] as usize;
                let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
                let rho = self.phys.rho_at(o);
                q.add(rho * (u.x[o] * s[0] + u.y[o] * s[1] + u.z[o] * s[2]));
                q_unit.add(
                    rho * (pd.direction[0] * s[0]
                        + pd.direction[1] * s[1]
                        + pd.direction[2] * s[2]),
                );
            }
            let (q, q_unit) = match &self.comm {
                Some(c) => {
                    let v = c.sum_exact_many(&[q, q_unit]);
                    (v[0], v[1])
                }
                None => (q.value(), q_unit.value()),
            };
            if q_unit > 0.0 {
                let du = (target - q) / q_unit;
                // every cell of `u`, the halo cells of a rank included
                for c in 0..u.x.len() {
                    if mask.as_ref().is_some_and(|m| m.get(c) == Some(&0.0)) {
                        continue;
                    }
                    u.x[c] += du * pd.direction[0];
                    u.y[c] += du * pd.direction[1];
                    u.z[c] += du * pd.direction[2];
                }
            }
        }
        Ok(u)
    }

    /// Potential-flow start (D52): the velocity of the potential φ that
    /// carries the prescribed boundary fluxes through the domain, ∇²φ = 0
    /// with ∂φ/∂n from the velocity inlets, ∂φ/∂n = 0 on walls and symmetry
    /// planes and φ = 0 on pressure boundaries. It is one pressure-correction
    /// solve from zero cell velocities with D = 1, so the AMG of the
    /// pressure solves it with the same boundary conditions; the face fluxes
    /// are continuous to the solver tolerance. The cell velocity comes from
    /// the face fluxes, u_P = Σ_f ±ṁ_f (x_f − x_P)/(ρ V_P), which is exact
    /// for a uniform flow and, unlike the gradient of φ, also holds next to
    /// the inlets (where the correction gradient assumes ∂φ/∂n = 0). The
    /// pressure stays at its start value, the multigrid of the run is built
    /// anew. Returns the CG iterations.
    pub fn potential_flow(&mut self, mesh: &Mesh, geo: &Geometry) -> Result<usize> {
        let (f, w) = (self.f, self.w);
        for b in f.u.all() {
            self.dev.fill(b, 0.0)?;
        }
        let kept = self.settings.clone();
        self.settings.pressure.tolerance = Some(1e-10);
        self.settings.pressure.max_iter = self.settings.pressure.max_iter.max(500);
        self.update_boundaries()?;
        let a = self.flux_args(None, w.zero_face, None);
        self.dev.mass_flux(&a, f.mass_flux)?;
        self.dev.fill(w.dc, 1.0)?;
        // the boundary fluxes, and per pass the non-orthogonal part of the
        // face flux −ρ (∇φ)_f·k_f of the potential of the pass before
        // (deferred, Jasak 1996), so that the potential is that of the full
        // Laplacian on non-orthogonal meshes
        let m0 = self.dev.download(f.mass_flux)?;
        let phys = self.phys.clone();
        let mut it = 0;
        let mut r = Ok(());
        for pass in 0..=POTENTIAL_NONORTH_PASSES {
            if pass > 0 {
                self.dev.gradient(
                    Lsq::Pressure,
                    w.pc,
                    Mask::PressureCorrection,
                    w.zero_boundary,
                    w.gpc,
                )?;
                // with the halo: a processor face reads both of its cells
                let g = [
                    self.dev.download_with_halo(w.gpc.x)?,
                    self.dev.download_with_halo(w.gpc.y)?,
                    self.dev.download_with_halo(w.gpc.z)?,
                ];
                let d = &self.disc;
                let mut ms = m0.clone();
                for (fi, m) in ms.iter_mut().enumerate().take(d.n_interior) {
                    let (p, n, wt) = (d.owner[fi] as usize, d.neighbour[fi] as usize, d.weight[fi]);
                    let k = [d.k.x[fi], d.k.y[fi], d.k.z[fi]];
                    let gk: f64 = (0..3)
                        .map(|i| (wt * g[i][p] + (1.0 - wt) * g[i][n]) * k[i])
                        .sum();
                    *m -= phys.rho_face_at(fi) * gk;
                }
                self.dev.upload(f.mass_flux, &ms)?;
            }
            match self.pressure_correction(f.mass_flux, pass == 0) {
                Ok(n) => it += n,
                Err(e) => {
                    r = Err(e);
                    break;
                }
            }
        }
        self.settings = kept;
        r?;
        self.dev.correct_fluxes(w.cf, f.mass_flux, w.pc, w.mc)?;
        self.dev.copy(w.mc, f.mass_flux)?;
        let m = self.dev.download(f.mass_flux)?;
        let u = velocity_of_fluxes(mesh, geo, &m, &self.phys, self.disc.n_cells);
        self.dev.upload(f.u.x, &u.x)?;
        self.dev.upload(f.u.y, &u.y)?;
        self.dev.upload(f.u.z, &u.z)?;
        self.amg_setups = 0;
        self.set_setup_matrix(None);
        self.sweep = Default::default();
        self.update_boundaries()?;
        self.gradients()?;
        self.dev.sync()?;
        Ok(it)
    }

    /// Outer iterations done.
    pub fn iteration(&self) -> usize {
        self.iteration
    }

    /// Device name and description.
    pub fn device(&self) -> String {
        self.dev.device()
    }

    /// Host copy of the fields.
    pub fn state(&mut self) -> Result<State> {
        // the fields of the all-speed form for the output (step 33)
        self.compressible_fields()?;
        // the subgrid fields of a large-eddy simulation (step 37)
        crate::les::refresh_fields(self)?;
        // the viscosity of a law and the crystallinity (step 41, P1, P4)
        crate::rheology::refresh_fields(self)?;
        crate::slip::refresh_fields(self)?;
        crate::crystallisation::refresh_fields(self)?;
        let f = self.f;
        let mut p = self.dev.download(f.p)?;
        let mut pb = self.dev.download(f.pb)?;
        let turbulence = match &self.turbulence {
            Some(t) => {
                let ts = t.state(self.dev.as_mut(), &p, &pb)?;
                // the static pressure p = p̂ − ⅔ρk (the all-speed form
                // solves for the static pressure, stage AS8)
                let c23 = t.modified_pressure_factor();
                if c23 != 0.0 {
                    for (c, (pi, ki)) in p.iter_mut().zip(&ts.k).enumerate() {
                        *pi -= c23 * self.phys.rho_at(c) * ki;
                    }
                    let kf = t.k_face(&ts.k, &ts.k_b, &self.disc.owner);
                    let ni = self.disc.n_interior;
                    for (fb, (pi, ki)) in pb.iter_mut().zip(&kf).enumerate() {
                        *pi -= c23 * self.phys.rho_face_at(ni + fb) * ki;
                    }
                }
                Some(ts)
            }
            None => None,
        };
        let mut v3 = |b: Buf3| -> Result<Soa3> {
            Ok(Soa3 {
                x: self.dev.download(b.x)?,
                y: self.dev.download(b.y)?,
                z: self.dev.download(b.z)?,
            })
        };
        Ok(State {
            u: v3(f.u)?,
            ub: v3(f.ub)?,
            grad_u: [v3(f.grad_u[0])?, v3(f.grad_u[1])?, v3(f.grad_u[2])?],
            grad_p: v3(f.grad_p)?,
            psi: v3(f.psi)?,
            p,
            mass_flux: self.dev.download(f.mass_flux)?,
            pb,
            scalars: match &self.scalars {
                Some(sc) => sc.states(self.dev.as_mut())?,
                None => Vec::new(),
            },
            periodic_force: self.periodic_force(),
            turbulence,
        })
    }

    /// Replaces the fields by `s` (a restart).
    pub fn load(&mut self, s: &State) -> Result<()> {
        let f = self.f;
        let mut put = |b: Buf3, v: &Soa3| -> Result<()> {
            self.dev.upload(b.x, &v.x)?;
            self.dev.upload(b.y, &v.y)?;
            self.dev.upload(b.z, &v.z)
        };
        put(f.u, &s.u)?;
        put(f.ub, &s.ub)?;
        for i in 0..3 {
            put(f.grad_u[i], &s.grad_u[i])?;
        }
        put(f.grad_p, &s.grad_p)?;
        put(f.psi, &s.psi)?;
        self.dev.upload(f.mass_flux, &s.mass_flux)?;
        match (&s.turbulence, self.turbulence.as_mut()) {
            (Some(ts), Some(t)) => {
                let (p, pb) = crate::turbulence::Turbulence::pressure_of(ts);
                self.dev.upload(f.p, p)?;
                self.dev.upload(f.pb, pb)?;
                t.load(self.dev.as_mut(), ts)?;
                // p̂ of the pressure boundaries from the loaded k (the
                // start set them from the start fields)
                t.modified_pressure(self.dev.as_mut(), &self.bc)?;
            }
            _ => {
                self.dev.upload(f.p, &s.p)?;
                self.dev.upload(f.pb, &s.pb)?;
            }
        }
        if let Some(sc) = self.scalars.as_mut() {
            sc.load(self.dev.as_mut(), &s.scalars)?;
        }
        self.upload_species_viscosity()?;
        if s.periodic_force.len() == self.periodic.len() {
            for (d, &b) in self.periodic.iter_mut().zip(&s.periodic_force) {
                d.beta = b;
            }
        }
        self.hold_convective(f.ub)
    }

    /// The boundary values, gradients and limiters as they are.
    pub fn lagged(&mut self) -> Result<Lagged> {
        let f = self.f;
        let mut v3 = |b: Buf3| -> Result<Soa3> {
            Ok(Soa3 {
                x: self.dev.download(b.x)?,
                y: self.dev.download(b.y)?,
                z: self.dev.download(b.z)?,
            })
        };
        Ok(Lagged {
            ub: v3(f.ub)?,
            grad_u: [v3(f.grad_u[0])?, v3(f.grad_u[1])?, v3(f.grad_u[2])?],
            grad_p: v3(f.grad_p)?,
            psi: v3(f.psi)?,
            pb: self.dev.download(f.pb)?,
        })
    }

    /// Puts the boundary values, gradients and limiters back. An observer
    /// between two outer iterations (an intermediate result, a balance
    /// table) brings them up to date for its output
    /// ([`update_boundaries`](Self::update_boundaries),
    /// [`gradients`](Self::gradients)). Without this the next iteration
    /// would start from values that have seen one more update, and the run
    /// would depend on its output schedule (D31).
    pub fn set_lagged(&mut self, l: &Lagged) -> Result<()> {
        let f = self.f;
        let mut put = |b: Buf3, v: &Soa3| -> Result<()> {
            self.dev.upload(b.x, &v.x)?;
            self.dev.upload(b.y, &v.y)?;
            self.dev.upload(b.z, &v.z)
        };
        put(f.ub, &l.ub)?;
        for (g, v) in f.grad_u.into_iter().zip(&l.grad_u) {
            put(g, v)?;
        }
        put(f.grad_p, &l.grad_p)?;
        put(f.psi, &l.psi)?;
        self.dev.upload(f.pb, &l.pb)
    }

    /// The convective outlets hold the boundary velocity `ub` (β = 0,
    /// c = `ub`), so that boundary updates reproduce it bitwise.
    pub(crate) fn hold_convective(&mut self, ub: Buf3) -> Result<()> {
        let Some(cv) = self.conv else { return Ok(()) };
        for (a, b) in ub.all().into_iter().zip(cv.c.all()) {
            self.dev.copy(a, b)?;
        }
        self.dev.fill(cv.beta, 0.0)?;
        self.conv = Some(Convective { hold: true, ..cv });
        Ok(())
    }

    /// The convective outlets of a time step from the old boundary levels:
    /// c = (−a₁ u_bⁿ − a₂ u_bⁿ⁻¹)/a₀ and β = U_c Δt/(a₀ Δn).
    pub(crate) fn step_convective(
        &mut self,
        ub_old: Buf3,
        ub_old2: Buf3,
        [a0, a1, a2]: [f64; 3],
        dt: f64,
    ) -> Result<()> {
        let Some(cv) = self.conv else { return Ok(()) };
        for ((c, a), b) in cv.c.all().into_iter().zip(ub_old.all()).zip(ub_old2.all()) {
            self.dev.lincomb(c, -a1 / a0, a, -a2 / a0, b)?;
        }
        let uc = cv.default_velocity(self.phys.rho);
        let s = dt / a0;
        self.dev
            .lincomb(cv.beta, s, cv.given_dn, s * uc, cv.default_dn)?;
        self.conv = Some(Convective { hold: false, ..cv });
        Ok(())
    }

    /// New prescribed boundary pressures (time-dependent conditions, D53);
    /// faces that do not fix the pressure ignore them.
    pub fn set_boundary_pressure(&mut self, pset: &[f64]) -> Result<()> {
        self.bc.pset.copy_from_slice(pset);
        self.dev.set_pressure_values(pset)
    }

    /// Backflow suppression after the predicted fluxes `m` (D29).
    pub(crate) fn close_backflow(&mut self, m: Buf) -> Result<()> {
        if self.no_backflow {
            self.dev.close_backflow(m)?;
        }
        Ok(())
    }

    /// New prescribed boundary velocity (time-dependent conditions); faces
    /// with another update rule ignore it.
    pub fn set_boundary_velocity(&mut self, ub: &[Vec<f64>; 3]) -> Result<()> {
        self.boundary_velocity(ub, true)
    }

    /// As [`Self::set_boundary_velocity`] for values that the device holds
    /// already (the kernel of the synthetic inflow wrote its inlet faces,
    /// GPU plan G6): the host's side of it, without the upload.
    pub(crate) fn boundary_velocity_on_device(&mut self, ub: &[Vec<f64>; 3]) -> Result<()> {
        self.boundary_velocity(ub, false)
    }

    fn boundary_velocity(&mut self, ub: &[Vec<f64>; 3], upload: bool) -> Result<()> {
        // the all-speed form (step 33, stage AS3): the mass flux density
        // of its mass-flow inlets
        self.compressible_inlet_values(ub);
        for (own, new) in self.bc.ub.iter_mut().zip(ub) {
            own.copy_from_slice(new);
        }
        self.pseudo_speed = None;
        // the walls of a deforming mesh move with it (stage MS0): the normal
        // part of their velocity is the grid velocity of the step (the host
        // copy keeps the given values)
        let moved = self
            .grid
            .as_deref()
            .map(|g| g.wall_velocities(self.disc.n_interior, ub));
        let ub = moved.as_ref().unwrap_or(ub);
        if upload {
            let s = self.f.ub_set;
            self.dev.upload(s.x, &ub[0])?;
            self.dev.upload(s.y, &ub[1])?;
            self.dev.upload(s.z, &ub[2])?;
            self.ub_uploads += 1;
        }
        if let Some(cv) = self.conv {
            let q = fixed_outflow(&self.disc, &self.bc, ub, &self.phys);
            self.conv = Some(Convective { q_other: q, ..cv });
        }
        self.compressible_mass_inlets()
    }

    pub(crate) fn flux_args(
        &self,
        d: Option<Buf>,
        relax: Buf,
        time: Option<(Buf, Buf, f64)>,
    ) -> FluxArgs {
        let f = &self.f;
        FluxArgs {
            u: f.u,
            grad_u: f.grad_u,
            p: f.p,
            grad_p: f.grad_p,
            pb: f.pb,
            ub: f.ub,
            d,
            relax,
            time: if self.settings.rhie_chow == RhieChow::Transient {
                None
            } else {
                time
            },
            bounded: (self.settings.face_velocity == FaceVelocity::Bounded).then_some(f.psi),
        }
    }

    /// Step 1: boundary values from the current fields.
    pub fn update_boundaries(&mut self) -> Result<()> {
        let f = &self.f;
        self.dev.boundary_values(&BoundaryArgs {
            u: f.u,
            grad_u: f.grad_u,
            p: f.p,
            grad_p: f.grad_p,
            mass_flux: f.mass_flux,
            ub_set: f.ub_set,
            ub: f.ub,
            pb: f.pb,
        })?;
        // the speed of the liquid at walls where it slips
        crate::slip::velocity(self)?;
        // the mass balance of the convective outlets: one normal speed δ on
        // all of them, ρ Σ (u_b + δ n̂)·S = −(the other fixed fluxes)
        if let Some(cv) = self.conv
            && cv.balance
            && !cv.hold
            && cv.area_total > 0.0
        {
            let rho = self.phys.rho;
            let ub = self.f.ub;
            let mut q = 0.0;
            for (u, a) in ub.all().into_iter().zip(cv.area.all()) {
                q += self.dev.dot(u, a)?;
            }
            let delta = -(rho * q + cv.q_other) / (rho * cv.area_total);
            for (u, n) in ub.all().into_iter().zip(cv.normal.all()) {
                self.dev.lincomb(u, 1.0, u, delta, n)?;
            }
        }
        // the all-speed form (step 33, stage AS3): total conditions,
        // supersonic outflow, non-reflecting boundaries
        self.compressible_boundaries()?;
        // swirl through the planes of a wedge (D469)
        self.wedge_swirl_boundaries()
    }

    /// Step 2: gradients and limiters.
    pub fn gradients(&mut self) -> Result<()> {
        let f = self.f;
        // (swirl in a wedge: the turned image on the wedge planes, D469)
        let gub = self.gradient_ub();
        self.dev.velocity_gradient(f.u, gub, f.grad_u)?;
        self.dev
            .gradient(Lsq::Pressure, f.p, Mask::Pressure, f.pb, f.grad_p)?;
        if let Some(v) = self.vof.as_deref() {
            // two fluids (L3): ∇p − B of a cell is the reconstruction of
            // its faces' (Δp − o_f)/ρ_f, times ρ_P; ∇p of the rows is that
            // plus B_P
            self.dev.vof(
                crate::device::VofOp::Reconstruct,
                &crate::device::VofBufs {
                    alpha: Some(f.p),
                    alpha_f: Some(v.offset),
                    flux: Some(v.drive_f),
                    kappa: Some(v.rho_c),
                    alpha_b: Some(f.pb),
                    gnorm: v.wall_acceleration(),
                    grad: Some(v.body),
                    out3: Some(f.grad_p),
                    s: v.reconstruct_cap(),
                    ..Default::default()
                },
            )?;
        }
        let s = &self.settings;
        let bounded = s.face_velocity == FaceVelocity::Bounded;
        if !bounded
            && (s.momentum.scheme == Scheme::Upwind || s.momentum.limiter == LimiterKind::None)
        {
            return Ok(());
        }
        // the bounded face velocity (D50) takes the limiter also where the
        // convection scheme has none
        let lim = match s.momentum.limiter {
            LimiterKind::None => LimiterKind::Venkatakrishnan,
            l => l,
        };
        let kk = s.momentum.limiter_k;
        for i in 0..3 {
            let (u, ub, psi) = (f.u.all()[i], gub.all()[i], f.psi.all()[i]);
            let eps2 = match lim {
                LimiterKind::VenkatakrishnanWang => {
                    let (mn, mx) = self.dev.min_max(u)?;
                    let e = kk * (mx - mn);
                    Eps2::Single(e * e)
                }
                // a negative single ε² selects Barth–Jespersen
                LimiterKind::BarthJespersen => Eps2::Single(-1.0),
                _ => Eps2::PerCell,
            };
            self.dev.limiter(f.u, i, ub, f.grad_u[i], eps2, psi)?;
        }
        Ok(())
    }

    /// Step 3: the relaxation term (1 − α)(ṁ − ρ ū·S) of the current fields
    /// into `w.relax` (and returns nothing else).
    pub(crate) fn relaxation_term(&mut self, alpha: f64) -> Result<()> {
        let a = self.flux_args(None, self.w.zero_face, None);
        self.dev.mass_flux(&a, self.w.relax)?;
        self.dev
            .scaled_difference(self.w.relax, 1.0 - alpha, self.f.mass_flux, self.w.relax)?;
        // (the shock flux of the all-speed form is no part of it)
        self.compressible_shock_memory(self.w.relax, 1.0 - alpha)
    }

    /// Step 4 (assembly): momentum faces with the convecting flux `conv`
    /// and the rows; returns the residual scale.
    pub(crate) fn momentum_assembly(
        &mut self,
        conv: Buf,
        alpha: f64,
        theta: f64,
        time: Option<TimeTerms>,
    ) -> Result<f64> {
        self.momentum_assembly_faces(conv)?;
        self.momentum_assembly_rows(alpha, theta, time)
    }

    /// The momentum rows and their sources from the face coefficients in
    /// `w.cp`, `w.cn`, `w.bf` (the second half of
    /// [`Self::momentum_assembly`]); returns the residual scale.
    pub(crate) fn momentum_assembly_rows(
        &mut self,
        alpha: f64,
        theta: f64,
        time: Option<TimeTerms>,
    ) -> Result<f64> {
        let (f, w) = (self.f, self.w);
        let step = time.as_ref().map(|t| (t.a[0], t.dt));
        self.dev.momentum_rows(&MomentumRowArgs {
            cp: w.cp,
            cn: w.cn,
            bf: w.bf,
            grad_p: f.grad_p,
            body_force: self.body_force(),
            u: f.u,
            alpha,
            theta,
            time,
            sink: match &self.slip {
                Some(s) => s.sink(),
                None => self.immersed.as_ref().map(|i| i.sink),
            },
            val: w.val,
            rhs: w.rhs,
            d: w.d,
            ds: w.ds,
            dc: w.dc,
            diag: w.diag,
        })?;
        // a thick melt under a gas (step 41, P2): the mobility of the
        // corrector with the density of the new time
        if let (Some(v), Some((a0, dt))) = (self.vof.as_deref(), step)
            && v.thick()
            && self.settings.simplec_corrector()
        {
            v.bound_mobility(self.dev.as_mut(), w.dc, a0, dt)?;
        }
        if let Some(src) = self.source {
            for (r, q) in w.rhs.all().into_iter().zip(src.all()) {
                self.dev.lincomb(r, 1.0, r, 1.0, q)?;
            }
        }
        // the driving of a periodic pair that acts on its own fluid part
        for i in 0..self.periodic.len() {
            let d = self.periodic[i];
            if let Some((_, mv)) = d.cells {
                for (r, t) in w.rhs.all().into_iter().zip(d.direction) {
                    self.dev.lincomb(r, 1.0, r, d.beta * t, mv)?;
                }
            }
        }
        for src in [self.surface_pull, self.strand_push].into_iter().flatten() {
            for (r, q) in w.rhs.all().into_iter().zip(src.all()) {
                self.dev.lincomb(r, 1.0, r, 1.0, q)?;
            }
        }
        if let Some(src) = self.buoyancy_source {
            for (r, q) in w.rhs.all().into_iter().zip(src.all()) {
                self.dev.lincomb(r, 1.0, r, 1.0, q)?;
            }
        }
        self.add_coriolis()?;
        self.add_porous(alpha, theta)?;
        self.add_wedge_swirl(alpha, theta)?;
        self.add_spray_momentum(alpha, theta)?;
        let alg = self.settings.algorithm(self.transient);
        if alg == Algorithm::Simple
            || (alg == Algorithm::Piso && !self.settings.simplec_corrector())
        {
            self.dev.copy(w.d, w.dc)?;
        }
        // residual scale ‖a_P u‖ + ‖b‖ over the three components (unrelaxed
        // a_P and b), so that it is finite also from a fluid at rest
        self.dev.residual_scale(f.u, w.rhs, w.diag, alpha)
    }

    /// The per-face central fraction of the momentum convection (D174):
    /// `None` for `blending = "constant"` (the single `central_blending`);
    /// else the mesh-quality field, made once (again when its settings
    /// change), and the wiggle sensor of the current velocity on top.
    fn face_central(&mut self) -> Result<Option<Buf>> {
        let base = self.face_central_base()?;
        // (at most the fraction of `[les.interface]` at an interface)
        let central = self.settings.momentum.central_blending;
        match self.vof.as_deref() {
            Some(v) => match &v.subgrid {
                Some(s) => s.blend(self.dev.as_mut(), v.alpha, base, central),
                None => Ok(base),
            },
            None => Ok(base),
        }
    }

    /// [`Flow::face_central`] without the interface of two fluids.
    fn face_central_base(&mut self) -> Result<Option<Buf>> {
        let m = &self.settings.momentum;
        if m.scheme != Scheme::Central || m.blending == Blending::Constant {
            return Ok(None);
        }
        let key = FaceBlendKey::of(m);
        if self.face_blend.as_ref().is_none_or(|b| b.key != key) {
            let old = self.face_blend.take();
            let nf = self.disc.n_faces;
            let reuse = |b: Option<Buf>, dev: &mut Box<dyn FlowDevice>| match b {
                Some(b) => Ok(b),
                None => dev.alloc(nf),
            };
            let (q_old, f_old) = old.map_or((None, None), |o| (o.quality, o.field));
            let quality = if m.blending.quality() {
                let values = quality_central(&self.disc, m);
                let b = reuse(q_old, &mut self.dev)?;
                self.dev.upload(b, &values)?;
                Some(b)
            } else {
                None
            };
            let field = if m.blending.wiggle() {
                Some(reuse(f_old, &mut self.dev)?)
            } else {
                None
            };
            self.face_blend = Some(FaceBlend {
                key,
                quality,
                field,
            });
        }
        let b = self.face_blend.as_ref().expect("made above");
        match b.field {
            Some(out) => {
                let f = self.f;
                self.dev.blend_faces(&BlendFaceArgs {
                    u: f.u,
                    grad_u: f.grad_u,
                    base: b.quality,
                    central: m.central_blending,
                    upwind: m.blending_upwind,
                    threshold: m.wiggle_threshold,
                    out,
                })?;
                Ok(Some(out))
            }
            None => Ok(b.quality),
        }
    }

    /// The per-face central fraction of the momentum convection now in use
    /// (D174), on the host: `None` with `blending = "constant"` or before
    /// the first assembly.
    pub fn face_central_values(&mut self) -> Result<Option<Vec<f64>>> {
        let Some(b) = &self.face_blend else {
            return Ok(None);
        };
        match b.field.or(b.quality) {
            Some(buf) => {
                let mut v = self.dev.download(buf)?;
                v.truncate(self.disc.n_interior);
                Ok(Some(v))
            }
            None => Ok(None),
        }
    }

    /// The momentum face coefficients of the compact diffusion alone into
    /// `w.cp`, `w.cn`, `w.bf`: the two-point difference of the viscous and
    /// subgrid stress with the boundary values, without convection, the
    /// gradient corrections (non-orthogonal and skewness parts) and the
    /// transposed stress. This is the implicit part of the IMEX step (step
    /// 37, [`crate::rk`]); everything else of the operator stays explicit,
    /// so that no term made of the gradients of the stage's start carries
    /// an implicit weight (that would make the step first order on graded
    /// meshes).
    pub(crate) fn momentum_assembly_faces_diffusion(&mut self, conv: Buf) -> Result<()> {
        self.momentum_faces(conv, true)
    }

    /// The momentum face coefficients of the current fields convected by
    /// `conv` into `w.cp`, `w.cn`, `w.bf`.
    pub(crate) fn momentum_assembly_faces(&mut self, conv: Buf) -> Result<()> {
        self.momentum_faces(conv, false)
    }

    /// The face coefficients of [`Self::momentum_assembly_faces`], or with
    /// `compact` those of [`Self::momentum_assembly_faces_diffusion`].
    fn momentum_faces(&mut self, conv: Buf, compact: bool) -> Result<()> {
        let face_central = self.face_central()?;
        let s = &self.settings;
        let (f, w) = (self.f, self.w);
        let uc = self.central_u.unwrap_or(f.u);
        let full = if !compact
            && (self.turbulence.is_some()
                || self.density.is_some()
                || self.les.is_some()
                || (self.rheology.is_some() && self.vof.is_none()))
        {
            1.0
        } else if !compact && self.vof.as_ref().is_some_and(|v| v.section.full_stress) {
            2.0
        } else {
            0.0
        };
        self.dev.momentum_faces(&MomentumFaceArgs {
            mass_flux: conv,
            u: f.u,
            uc,
            grad_u: f.grad_u,
            psi: f.psi,
            ub: f.ub,
            blend: if s.momentum.scheme == Scheme::Upwind {
                0.0
            } else {
                1.0
            },
            central: if s.momentum.scheme == Scheme::Central {
                s.momentum.central_blending
            } else {
                0.0
            },
            face_central,
            // a negative β is the kinetic-energy-preserving face value
            // (the arithmetic mean, kernels `momentum_face`)
            beta: if s.momentum.kinetic_energy_preserving {
                -1.0
            } else {
                s.momentum.central_bounding
            },
            nonorth: if s.nonorth_correction && !compact {
                1.0
            } else {
                0.0
            },
            convection: if self.phys.convection && !compact {
                1.0
            } else {
                0.0
            },
            // the variable density (stage 7c): the full stress μ (∇u +
            // ∇uᵀ − ⅔ (∇·u) I), the transposed part with ⅔ of the trace
            transposed: full,
            trace_free: if self.density.is_some() {
                2.0 / 3.0
            } else if s.transposed_stress == TransposedStress::TraceFree {
                1.0
            } else {
                0.0
            },
            // a viscosity law (step 41, P1): slow, thick flows, where the
            // stress on the outlet counts
            outflow_stress: if !compact && self.rheology.is_some() && self.vof.is_none() {
                1.0
            } else {
                0.0
            },
            cp: w.cp,
            cn: w.cn,
            bf: w.bf,
        })?;
        if compact {
            return Ok(());
        }
        if let Some(t) = self.turbulence.as_ref() {
            t.add_explicit_stress(&mut *self.dev, f.grad_u, f.u, f.ub, w.bf)?;
        }
        // the friction of walls where the liquid slips
        crate::slip::friction(self, full == 0.0)?;
        // the shock flux of the all-speed form (step 33, stage AS3b)
        self.compressible_shock_faces()
    }

    /// Step 4 (solve): the three momentum components; residuals over
    /// `scale` and iterations into `res`.
    pub(crate) fn momentum_solve(&mut self, scale: f64, res: &mut Residuals) -> Result<()> {
        if !self.disc.turn.is_empty() {
            return self.momentum_solve_turned(scale, res);
        }
        let (f, w) = (self.f, self.w);
        let sym = self.per_component_diagonal();
        let s = &self.settings;
        let (tol, max) = (s.momentum_tol(self.transient), s.momentum_max_iter());
        for i in 0..3 {
            if sym {
                // the diagonal of this component (symmetry planes)
                self.dev.set_diagonal(w.val, w.diag.all()[i])?;
            }
            let (it, r0) = self.dev.solve(
                w.val,
                w.rhs.all()[i],
                f.u.all()[i],
                Preconditioner::Jacobi,
                false,
                tol,
                max,
            )?;
            res.momentum[i] = r0 / scale;
            res.momentum_iterations[i] = it;
        }
        // a thick melt (step 41, P3): the mobility of the corrector from the
        // momentum rows, which know the walls and the friction between cells
        if self.settings.simplec_corrector()
            && let Some(v) = self
                .vof
                .as_deref_mut()
                .filter(|v| v.thick() || v.squeezes())
        {
            let diag = sym.then(|| w.diag.all());
            let friction = self.slip.as_ref().and_then(|s| s.sink());
            v.wall_mobility(self.dev.as_mut(), w.val, diag, friction, w.dc, max)?;
            if sym {
                self.dev.set_diagonal(w.val, w.diag.all()[2])?;
            }
        }
        Ok(())
    }

    /// The momentum solve of a mesh with turned periodic pairs (D29): the
    /// three components in one system, so that the turn across a pair is
    /// implicit. The rows of [`k::momentum_row`] couple u_N per component
    /// and defer the turned rest c_N (R u_N − u_N); here the slot of a turned
    /// face couples c_N R_ij u_N,j and the deferred rest goes back into the
    /// right-hand side. Taken explicitly, the turn makes the iteration
    /// unstable where the coefficients across the angle outweigh those
    /// along the radius (near the axis of a sector), and a cell that is its
    /// own turned neighbour (the wedge cell at the axis) would see its own
    /// turn wholly explicit. One rank, on the host; on a GPU backend the
    /// rows come from the device and the velocity goes back to it (GPU
    /// plan G9: per outer iteration the matrix values and three diagonals,
    /// right-hand sides and velocity components down, the velocity up).
    fn momentum_solve_turned(&mut self, scale: f64, res: &mut Residuals) -> Result<()> {
        let (f, w) = (self.f, self.w);
        let s = &self.settings;
        let (tol, max) = (s.momentum_tol(self.transient), s.momentum_max_iter());
        let d = &self.disc;
        let n = d.n_cells;
        let val = self.dev.download(w.val)?;
        let mut diag = Vec::with_capacity(3);
        let mut rhs = Vec::with_capacity(3);
        let mut u = Vec::with_capacity(3);
        for i in 0..3 {
            diag.push(self.dev.download(w.diag.all()[i])?);
            rhs.push(self.dev.download(w.rhs.all()[i])?);
            u.push(self.dev.download(f.u.all()[i])?);
        }
        let mut b = vec![0.0; 3 * n];
        let mut rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); 3 * n];
        for c in 0..n {
            for i in 0..3 {
                b[i * n + c] = rhs[i][c];
                rows[i * n + c].push(((i * n + c) as u32, diag[i][c]));
            }
            let mut j = 1;
            for k in d.cell_ptr[c] as usize..d.cell_ptr[c + 1] as usize {
                let (fc, is_nb) = foehncraft_kernels::unpack_face(d.cell_faces[k]);
                if fc >= d.n_interior {
                    continue;
                }
                let pos = d.sell.pos(c, j);
                j += 1;
                let (a, col) = (val[pos], d.sell.col[pos] as usize);
                if !is_nb && fc >= d.periodic {
                    let o = 9 * (fc - d.periodic);
                    let r = |i: usize, jj: usize| d.turn[o + 3 * i + jj];
                    for i in 0..3 {
                        let mut ru = 0.0;
                        for (jj, uj) in u.iter().enumerate() {
                            rows[i * n + c].push(((jj * n + col) as u32, a * r(i, jj)));
                            ru += r(i, jj) * uj[col];
                        }
                        // the deferred c_N (R u_N − u_N) of the row back
                        b[i * n + c] += a * (ru - u[i][col]);
                    }
                } else {
                    for i in 0..3 {
                        rows[i * n + c].push(((i * n + col) as u32, a));
                    }
                }
            }
        }
        let a = foehncraft_fv::amg::Csr::from_rows(3 * n, rows);
        let mut x = Vec::with_capacity(3 * n);
        for ui in &u {
            x.extend_from_slice(&ui[..n]);
        }
        // the initial residual of each component, as the separate solves
        // report it
        let ax = a.spmv(&x);
        for (i, m) in res.momentum.iter_mut().enumerate() {
            let r0: f64 = (i * n..(i + 1) * n)
                .map(|q| (b[q] - ax[q]).powi(2))
                .sum::<f64>()
                .sqrt();
            *m = r0 / scale;
        }
        let dg = a.diagonal();
        let (it, _) = crate::porous_energy::bicgstab(&a, &dg, &b, &mut x, tol, 3 * max);
        for i in 0..3 {
            res.momentum_iterations[i] = it;
            let mut ui = u[i].clone();
            ui[..n].copy_from_slice(&x[i * n..(i + 1) * n]);
            self.dev.upload(f.u.all()[i], &ui)?;
        }
        Ok(())
    }

    /// Zeroes the pressure-correction coefficients `cf` and the predicted
    /// fluxes `m` on the faces of a closed seal (relief valve stage RV2):
    /// the corrected flux there is then zero to round-off.
    pub(crate) fn seal_faces(&mut self, cf: Buf, m: Buf) -> Result<()> {
        if self.sealed.is_empty() {
            return Ok(());
        }
        for b in [cf, m] {
            let mut v = self.dev.download(b)?;
            for &f in &self.sealed {
                v[f] = 0.0;
            }
            self.dev.upload(b, &v)?;
        }
        Ok(())
    }

    /// Continuity residual of the fluxes `m`.
    pub(crate) fn continuity(&mut self, m: Buf) -> Result<f64> {
        let w = self.w;
        // the volume fluxes of a volume-of-fluid case (L3)
        let m = match self.vof.as_deref() {
            Some(v) => {
                let (mv, rf) = (v.m_vol, v.rho_f);
                self.dev.quotient(mv, 1.0, m, rf)?;
                mv
            }
            None => m,
        };
        self.dev.net_outflow(m, w.defect)?;
        if let (Some(src), true) = (
            self.density_source,
            self.density_time.is_some()
                || self.spray_mass.is_some()
                || self.fog_mass.is_some()
                || self.volume_mass.is_some()
                || self.vof_mass_source,
        ) {
            // the mass source V ∂ρ/∂t of a variable density (stage 7c)
            self.dev.lincomb(w.defect, 1.0, w.defect, 1.0, src)?;
        }
        self.dev.throughflow(m, w.through)?;
        // the swirl through the wedge planes (D469)
        self.wedge_swirl_throughflow(w.through)?;
        let d = self.dev.sum_sq(w.defect)?.sqrt();
        let t = self.dev.sum_sq(w.through)?.sqrt();
        let r = d / t.max(f64::MIN_POSITIVE);
        // a mass source in a gas at rest (the first step of a spray): no
        // flow to compare with, but no divergence either
        Ok(if r.is_infinite() && d.is_finite() {
            f64::MAX
        } else {
            r
        })
    }

    /// The pressure matrix of the last multigrid setup (for a restart that
    /// continues bit-identically); `None` before the first one.
    pub fn setup_matrix(&mut self) -> Result<Option<&Vec<f64>>> {
        if let (Some(b), true) = self.amg_kept {
            self.amg_matrix = Some(self.dev.download(b)?);
            self.amg_kept.1 = false;
        }
        Ok(self.amg_matrix.as_ref())
    }

    /// Sets the matrix of [`Flow::setup_matrix`].
    pub(crate) fn set_setup_matrix(&mut self, m: Option<Vec<f64>>) {
        self.amg_matrix = m;
        self.amg_kept.1 = false;
    }

    /// The multigrid setup on the pressure matrix `w.pval` (the first one,
    /// and again when `rebuild`).
    pub(crate) fn pressure_amg(&mut self, rebuild: bool) -> Result<()> {
        let t = Instant::now();
        let w = self.w;
        let s = self.settings.clone();
        if s.pressure.preconditioner == Preconditioner::Amg && (self.amg_setups == 0 || rebuild) {
            if let Err(e) = self.dev.amg_setup(w.pval, &s.pressure.amg) {
                if self.amg_setups == 0 {
                    return Err(e);
                }
                // the matrix was symmetric positive definite at the earlier
                // setups: the fields that build it (the momentum diagonal
                // of SIMPLEC) have run away, a divergence (D63), not a
                // missing pressure level
                return Err(crate::diag::err(crate::diag::Diagnostic::new(
                    crate::diag::RUN_DIVERGED,
                    format!(
                        "the solution diverged in outer iteration {}: the pressure-correction \
                         matrix is no longer positive definite (the multigrid setup failed, \
                         after {} successful setups)",
                        self.iteration, self.amg_setups
                    ),
                )));
            }
            // (a copy on the device: the host needs it only for a restart, a
            // snapshot or the coupled algorithm)
            let kept = match self.amg_kept.0 {
                Some(b) => b,
                None => self.dev.alloc(self.disc.sell.stored())?,
            };
            self.dev.copy(w.pval, kept)?;
            self.amg_kept = (Some(kept), true);
            self.amg_matrix = None;
            self.amg_setups += 1;
            self.timings.amg_setup += t.elapsed().as_secs_f64();
        }
        Ok(())
    }

    /// Step 6: the pressure correction of the fluxes `m` into `w.pc`
    /// (shifted to zero in the reference cell); `rebuild` sets the
    /// multigrid up first, as does a solve before that ran into its limit
    /// on an old hierarchy. Returns the CG iterations.
    pub(crate) fn pressure_correction(&mut self, m: Buf, rebuild: bool) -> Result<usize> {
        let t = Instant::now();
        let rebuild = rebuild || self.hierarchy_behind;
        let w = self.w;
        self.dev.pressure_faces(w.dc, w.cf)?;
        // the all-speed form (step 33, stage AS3): no coefficient on the
        // faces with a supersonic outflow
        self.compressible_open_faces(w.cf)?;
        // a closed valve (stage RV2): no coefficient and no flux on the
        // faces of its seal
        self.seal_faces(w.cf, m)?;
        match self.vof.as_deref() {
            // two incompressible phases (L3): the continuity of the volume,
            // Σ ṁ_f/ρ_f = 0, with the coefficients c_f/ρ_f
            Some(v) => {
                let (cv, mv, rf) = (v.cf_vol, v.m_vol, v.rho_f);
                self.dev.quotient(cv, 1.0, w.cf, rf)?;
                self.dev.quotient(mv, 1.0, m, rf)?;
                self.dev.pressure_rows(cv, mv, w.pval, w.prhs)?;
            }
            None => self.dev.pressure_rows(w.cf, m, w.pval, w.prhs)?,
        }
        self.vent_rows()?;
        if let Some(r) = self.reference_cell {
            let pos = self.disc.sell.pos(r, 0);
            self.dev.scale_entry(w.pval, pos, 2.0)?;
        }
        for i in 0..self.part_references.len() {
            let pos = self.disc.sell.pos(self.part_references[i], 0);
            self.dev.scale_entry(w.pval, pos, 2.0)?;
        }
        // A fluid that is all solid, or has melt that nothing moves yet:
        // the drag damps the speeds step by step to 1e-30 m/s and below. A
        // system of nothing but round-off has no solution in a closed
        // domain, and the CG breaks down; it stands still.
        if self.melt_rest > 0.0 && self.vof.is_none() {
            let (lo, hi) = self.dev.min_max(w.prhs)?;
            if lo.abs().max(hi.abs()) < self.melt_rest {
                self.dev.fill(w.prhs, 0.0)?;
            }
        }
        // the all-speed form (step 33): the storage and the convection of
        // the density; the matrix is then not symmetric (BiCGStab)
        let compressible = self.compressible_rows(m)?;
        self.dev.sync()?;
        self.timings.pressure_assembly += t.elapsed().as_secs_f64();
        let s = self.settings.clone();
        let (tol, limit) = (s.pressure_tol(self.transient), s.pressure.max_iter);
        let it = if compressible {
            // the all-speed form (stage AS5): the solver chooses the
            // preconditioner and lets the solve converge; a multigrid
            // setup on the way is counted under the setup
            let t = Instant::now();
            let setup = self.timings.amg_setup;
            self.dev.fill(w.pc, 0.0)?;
            let it = self.compressible_solve(tol, limit, rebuild)?;
            self.dev.sync()?;
            self.timings.pressure_solve +=
                t.elapsed().as_secs_f64() - (self.timings.amg_setup - setup);
            it
        } else {
            self.pressure_amg(rebuild)?;
            let t = Instant::now();
            self.dev.fill(w.pc, 0.0)?;
            let pc = s.pressure.preconditioner;
            let mut solved = self.dev.solve(w.pval, w.prhs, w.pc, pc, true, tol, limit);
            let mut setup = 0.0;
            // A refreshed hierarchy (D498) estimates λ_max from the vector
            // of its last full setup. Where the coefficients have changed a
            // thousandfold (water in the place of air) the estimate can be
            // too low and the smoother no longer positive definite: the
            // same solve with a full setup.
            if solved.as_ref().is_err_and(solver::is_breakdown) && self.dev.forget_multigrid_plan()
            {
                let before = self.timings.amg_setup;
                self.pressure_amg(true)?;
                setup = self.timings.amg_setup - before;
                self.dev.fill(w.pc, 0.0)?;
                solved = self.dev.solve(w.pval, w.prhs, w.pc, pc, true, tol, limit);
            }
            let (it, _) = solved?;
            self.dev.sync()?;
            self.timings.pressure_solve += t.elapsed().as_secs_f64() - setup;
            it
        };
        if rebuild {
            self.hierarchy_helps = it < limit;
        }
        self.hierarchy_behind = !rebuild && it >= limit && self.hierarchy_helps;
        let t = Instant::now();
        if let Some(shift) = self.reference_value(w.pc)? {
            self.dev.subtract(w.pc, shift)?;
        }
        if let Some(v) = self.vof.as_deref_mut().filter(|v| v.vent_open()) {
            v.vent_correct(self.dev.as_mut(), w.pc)?;
        }
        self.dev.sync()?;
        self.timings.pressure_solve += t.elapsed().as_secs_f64();
        Ok(it)
    }

    /// Venting walls that are open to the gas (step 41, P2,
    /// [`crate::vof::VentingSection::open`]): the gas leaves a cell at
    /// the rate r (p − p_vent), so the row of the cell gets r V on its
    /// diagonal and the volume that leaves at the pressure of now on its
    /// right-hand side. With the term in the rows a cavity without an
    /// outlet has a solution, and the pressure of its gas follows from
    /// the melt that comes in.
    fn vent_rows(&mut self) -> Result<()> {
        let w = self.w;
        let Some(v) = self.vof.as_deref_mut().filter(|v| v.vent_open()) else {
            return Ok(());
        };
        let t = self.scalars.as_ref().and_then(|s| s.energy_phi());
        v.vent_rows(self.dev.as_mut(), self.f.p, t, (w.pval, w.prhs))
    }

    /// The end of a time step of a volume-of-fluid run: the rates of the
    /// vents and of a phase with a `pvt` table come to the host.
    pub(crate) fn vof_step_end(&mut self) -> Result<()> {
        if let Some(v) = self.vof.as_deref_mut()
            && v.sync_rates(self.dev.as_mut())?
        {
            self.phys.vof_vented = Some(v.vented());
            self.phys.packing = v.packing_fields().map(std::sync::Arc::new);
        }
        Ok(())
    }

    /// The value of the cell field `b` in the reference cell of the
    /// pressure, on every rank (`None` without a reference cell).
    pub(crate) fn reference_value(&mut self, b: Buf) -> Result<Option<f64>> {
        let Some(owner) = self.reference_rank else {
            return self
                .reference_cell
                .map(|r| self.dev.value(b, r))
                .transpose();
        };
        let mine = match self.reference_cell {
            Some(r) => self.dev.value(b, r)?,
            None => 0.0,
        };
        let comm = self
            .dev
            .comm()
            .context("a reference rank without a communicator")?;
        Ok(Some(comm.all_gather_f64(mine)[owner]))
    }

    /// Step 7: corrected fluxes `m` → `w.mc`, u −= D^C ∇p', p += α_p p'.
    pub(crate) fn corrections(&mut self, m: Buf, alpha_p: f64) -> Result<()> {
        let (f, w) = (self.f, self.w);
        self.dev.correct_fluxes(w.cf, m, w.pc, w.mc)?;
        // the all-speed form (step 33): the density part of the correction
        self.compressible_fluxes()?;
        // gradient of p': zero on pressure boundaries, zero normal gradient
        // elsewhere (the value of the cell on the faces with a supersonic
        // outflow of the all-speed form)
        self.compressible_open_correction(true)?;
        self.dev.gradient(
            Lsq::Pressure,
            w.pc,
            Mask::PressureCorrection,
            w.zero_boundary,
            w.gpc,
        )?;
        self.compressible_open_correction(false)?;
        if let Some(v) = self.vof.as_deref() {
            // two fluids (L3): the balanced reconstruction of p'
            self.dev.vof(
                crate::device::VofOp::Reconstruct,
                &crate::device::VofBufs {
                    alpha: Some(w.pc),
                    flux: Some(v.drive_f),
                    kappa: Some(v.rho_c),
                    out3: Some(w.gpc),
                    s: v.reconstruct_cap(),
                    ..Default::default()
                },
            )?;
        }
        self.dev.correct_velocity(w.dc, w.gpc, f.u)?;
        self.drive_mass_flow()?;
        self.dev.lincomb(f.p, 1.0, f.p, alpha_p, w.pc)?;
        if self.compressible.is_some() {
            // the density of the new pressure (in a time step with the
            // temperature of the isentrope); a steady closed domain keeps
            // its mass
            let before = self.compressible_momentum_density()?;
            self.compressible_temperature(alpha_p)?;
            self.refresh_density()?;
            self.compressible_closed_level()?;
            self.compressible_momentum(before)?;
        }
        Ok(())
    }

    /// Rebuilds the AMG hierarchy of a restart from the stored pressure
    /// matrix, so that the run continues bit-identically.
    pub fn restore_amg(&mut self, m: &[f64], setups: usize) -> Result<()> {
        let w = self.w;
        self.dev.upload(w.pval, m)?;
        let amg = self.settings.pressure.amg.clone();
        self.dev.amg_setup(w.pval, &amg)?;
        self.amg_setups = setups;
        self.set_setup_matrix(Some(m.to_vec()));
        Ok(())
    }

    /// Re-validated settings that may change during a run (D40).
    pub fn set_settings(&mut self, s: Settings) -> Result<()> {
        s.validate(self.transient)?;
        if s.coupled.multigrid != self.settings.coupled.multigrid {
            // hierarchies of other settings are not kept
            self.sweep = Default::default();
        }
        // the remediation of the start stays in force (D50)
        self.settings = s.remedied(self.remediation.max_skewness).0;
        Ok(())
    }

    /// One steady outer iteration; returns the residuals before the solves.
    pub fn iterate(&mut self) -> Result<Residuals> {
        if self.settings.algorithm(false) == Algorithm::Coupled {
            return self.iterate_coupled();
        }
        self.iteration += 1;
        let mut res = Residuals {
            iteration: self.iteration,
            ..Default::default()
        };
        let s = self.settings.clone();
        let alpha = s.alpha_u(false);
        let t = Instant::now();
        self.update_boundaries()?;
        self.gradients()?;
        // the viscosity of a law at these gradients (step 41, P1)
        crate::rheology::update(self)?;
        self.dev.sync()?;
        self.timings.gradients += t.elapsed().as_secs_f64();

        // step 3: relaxation term of the Rhie–Chow flux; with buoyancy also
        // the pseudo-time term of the buoyancy step (stage 7b1), with the
        // current iterate as the old level: Y = ṁ − ρ ū·S into the scratch
        // `w.mc` (free until the corrections)
        let t = Instant::now();
        // the step per cell of a steady all-speed run (step 33, stage AS9a,
        // D450, D452) in place of the buoyancy step
        let local = self.local_step_prepare()?;
        let step = if local.is_some() {
            Some(1.0)
        } else {
            self.buoyancy_step()
        };
        res.pseudo_step = step.filter(|_| local.is_none());
        let w = self.w;
        let time = match step {
            Some(dt) => {
                let a = self.flux_args(None, w.zero_face, None);
                self.dev.mass_flux(&a, w.mc)?;
                self.dev
                    .scaled_difference(w.mc, 1.0, self.f.mass_flux, w.mc)?;
                // (the shock flux of the all-speed form is no part of it)
                if local.is_some() {
                    self.compressible_shock_memory(w.mc, 1.0)?;
                }
                self.dev.lincomb(w.relax, 1.0 - alpha, w.mc, 0.0, w.mc)?;
                Some(TimeTerms {
                    a: [1.0, 1.0, 0.0],
                    dt,
                    inv_dt: local,
                    u_old: self.f.u,
                    u_old2: self.f.u,
                    explicit: (0.0, self.f.u),
                })
            }
            None => {
                self.relaxation_term(alpha)?;
                None
            }
        };
        // step 4: momentum
        let conv = self.convecting_flux()?;
        let scale = self.momentum_assembly(conv, alpha, 1.0, time)?;
        self.dev.sync()?;
        self.timings.momentum_assembly += t.elapsed().as_secs_f64();
        let t = Instant::now();
        self.momentum_solve(scale, &mut res)?;
        self.dev.sync()?;
        self.timings.momentum_solve += t.elapsed().as_secs_f64();

        // step 5: predicted fluxes
        let t = Instant::now();
        let a = self.flux_args(Some(w.d), w.relax, step.map(|_| (w.ds, w.mc, alpha)));
        self.dev.mass_flux(&a, self.w.m)?;
        self.close_backflow(self.w.m)?;
        self.compressible_shock_flux(self.w.m)?;
        res.continuity = self.continuity(self.w.m)?;
        self.dev.sync()?;
        self.timings.pressure_assembly += t.elapsed().as_secs_f64();

        // step 6: pressure correction
        let rebuild = (self.iteration - 1).is_multiple_of(s.amg_rebuild);
        res.pressure_iterations = self.pressure_correction(self.w.m, rebuild)?;

        // step 7: corrections
        let t = Instant::now();
        self.corrections(self.w.m, s.alpha_p(false))?;
        self.dev.sync()?;
        self.timings.pressure_assembly += t.elapsed().as_secs_f64();
        self.stop_a_runaway(&res)?;
        if !res.finite() {
            self.diverged = Some(res.clone());
            return Err(crate::diag::err(crate::diag::Diagnostic::new(
                crate::diag::RUN_DIVERGED,
                format!(
                    "the solution diverged in outer iteration {} (residuals {:?}, continuity {:.3e})",
                    self.iteration, res.momentum, res.continuity
                ),
            )));
        }
        std::mem::swap(&mut self.f.mass_flux, &mut self.w.mc);
        if let Some(t) = self.turbulence.as_mut() {
            t.amg_rebuild = rebuild;
        }
        self.turbulence_step(None)?;
        self.solve_scalars(None, &mut res)?;
        self.compressible_residual(res.max(), self.iteration);
        self.local_step_finish(res.max());
        Ok(res)
    }

    /// Stops a run whose velocity is still finite but above
    /// [`RUNAWAY_SPEED`]: the bounded momentum diagonal keeps a flow that has
    /// blown up finite, so that its residuals alone never show the
    /// divergence (D63).
    pub(crate) fn stop_a_runaway(&mut self, res: &Residuals) -> Result<()> {
        if !res.finite() {
            // the caller reports the residuals
            return Ok(());
        }
        let mut top = 0.0f64;
        for u in self.f.u.all() {
            let (lo, hi) = self.dev.min_max(u)?;
            top = top.max(hi).max(-lo);
        }
        if top <= RUNAWAY_SPEED {
            return Ok(());
        }
        self.diverged = Some(res.clone());
        Err(crate::diag::err(crate::diag::Diagnostic::new(
            crate::diag::RUN_DIVERGED,
            format!(
                "the solution diverged in outer iteration {}: a velocity of {top:.3e} m/s, \
                 faster than light",
                self.iteration
            ),
        )))
    }

    /// Adds the turbulence model (stage 6): its start viscosity enters the
    /// next momentum assembly, its equations are solved after every
    /// pressure correction.
    pub fn add_turbulence(&mut self, mut t: crate::turbulence::Turbulence) -> Result<()> {
        let f = self.f;
        let gub = self.gradient_ub();
        if let Some(v) = self.vof.as_deref() {
            let mu = v.mu_face(self.dev.as_ref(), &v.face_alpha());
            v.turbulence_mixture(self.dev.as_mut(), &self.disc, &mut t, &mu)?;
        }
        t.start(self.dev.as_mut(), f.u, gub, &self.bc)?;
        self.turbulence = Some(t);
        Ok(())
    }

    /// The turbulence model, if the case has one.
    pub fn turbulence(&self) -> Option<&crate::turbulence::Turbulence> {
        self.turbulence.as_ref()
    }

    /// The turbulence model, mutable (verification set-ups).
    pub fn turbulence_mut(
        &mut self,
    ) -> Option<(&mut crate::turbulence::Turbulence, &mut dyn FlowDevice)> {
        match self.turbulence.as_mut() {
            Some(t) => Some((t, self.dev.as_mut())),
            None => None,
        }
    }

    /// The force per unit volume of the explicit stress of the QCR
    /// (`turbulence.qcr`) on every cell, from the velocity gradient and
    /// the eddy viscosity as they are: the face sums that the momentum
    /// equations take (verification: manufactured stress, stage 6
    /// specification 9.2). Zero without the QCR.
    pub fn explicit_stress_force(&mut self) -> Result<Vec<[f64; 3]>> {
        let nf = self.disc.n_faces;
        let mut bf = Vec::new();
        for _ in 0..3 {
            let b = self.dev.alloc(nf)?;
            self.dev.fill(b, 0.0)?;
            bf.push(b);
        }
        let bf = Buf3 {
            x: bf[0],
            y: bf[1],
            z: bf[2],
        };
        if let Some(t) = self.turbulence.as_ref() {
            t.add_explicit_stress(&mut *self.dev, self.f.grad_u, self.f.u, self.f.ub, bf)?;
        }
        let mut v = Vec::new();
        for b in bf.all() {
            v.push(self.dev.download(b)?);
        }
        let d = &self.disc;
        let mut force = vec![[0.0; 3]; d.n_cells];
        for f in 0..nf {
            // b_f is subtracted from the owner row and added to the
            // neighbour row of the momentum equations: the force on the
            // owner is the flux through the face, ∮ τ·dS = −b_f
            for c in 0..3 {
                force[d.owner[f] as usize][c] -= v[c][f];
                if f < d.n_interior {
                    force[d.neighbour[f] as usize][c] += v[c][f];
                }
            }
        }
        for (c, fc) in force.iter_mut().enumerate() {
            for x in fc.iter_mut() {
                *x /= d.cell_volume[c];
            }
        }
        Ok(force)
    }

    /// One steady outer iteration of the turbulence equations alone, with
    /// the velocity and the fluxes as they are (verification: manufactured
    /// solutions with a prescribed velocity, stage 6 specification 9.2).
    pub fn turbulence_iteration(&mut self) -> Result<crate::turbulence::TurbResiduals> {
        let mut res = Residuals::default();
        self.solve_turbulence(None, &mut res)?;
        self.iteration += 1;
        Ok(res.turbulence)
    }

    /// The turbulence solves of an outer iteration (after the pressure
    /// correction), into `res`.
    pub(crate) fn solve_turbulence(
        &mut self,
        step: Option<crate::scalar::StepTime>,
        res: &mut Residuals,
    ) -> Result<()> {
        if self.turbulence.is_none() {
            return Ok(());
        }
        let conv = self.convecting_flux()?;
        let gub = self.gradient_ub();
        let Some(t) = self.turbulence.as_mut() else {
            return Ok(());
        };
        let (tm, setups) = (Instant::now(), self.dev.multigrid_setup_seconds());
        let f = self.f;
        res.turbulence = t.solve(self.dev.as_mut(), f.u, gub, conv, f.grad_p, &self.bc, step)?;
        self.dev.sync()?;
        self.timings.turbulence += self.setups_since(setups, tm);
        if !res.finite() {
            self.diverged = Some(res.clone());
            return Err(crate::diag::err(crate::diag::Diagnostic::new(
                crate::diag::RUN_DIVERGED,
                format!(
                    "the solution diverged in outer iteration {}: turbulence residuals {:?}",
                    self.iteration, res.turbulence.residual
                ),
            )));
        }
        Ok(())
    }

    /// Adds the passive scalars (D51); they are solved from the next outer
    /// iteration on.
    pub fn add_scalars(&mut self, s: crate::scalar::Scalars) {
        self.scalars = Some(s);
    }

    /// Seconds of multigrid setup so far, on this flow's device and on the
    /// device of the energy view of a conjugate case.
    pub(crate) fn multigrid_seconds(&self) -> f64 {
        self.dev.multigrid_setup_seconds()
            + self
                .cht
                .as_ref()
                .map_or(0.0, |c| c.fe.dev.multigrid_setup_seconds())
    }

    /// (full setups, refreshes, refreshes on the GPU) of the multigrid
    /// hierarchies so far, on both devices as [`Flow::multigrid_seconds`].
    /// Moves the host transfers booked by the flow device (and the energy
    /// device of a conjugate case) into the timings (GPU plan G0).
    /// Frees the large arrays of a solver that is about to be replaced: the
    /// device buffers, the linear solvers, the discretisation and the
    /// boundary arrays. The settings, the VOF, density, compressible and
    /// turbulence states that the hand-over reads stay; the fields must
    /// have been read before, and nothing may be solved afterwards.
    pub(crate) fn release(&mut self) {
        self.book_transfers();
        self.dev.release();
        self.disc = Discretisation::default();
        self.bc = BoundaryArrays::default();
        self.amg_matrix = None;
        self.amg_kept = (None, false);
        self.valid = None;
    }

    pub(crate) fn book_transfers(&mut self) {
        book_transfers(
            self.dev.as_mut(),
            self.cht.as_deref_mut(),
            &mut self.timings,
        );
    }

    pub(crate) fn multigrid_counts(&self) -> (usize, usize, usize) {
        let (f, r, g) = self.dev.multigrid_setup_counts();
        let (cf, cr, cg) = self
            .cht
            .as_ref()
            .map_or((0, 0, 0), |c| c.fe.dev.multigrid_setup_counts());
        (f + cf, r + cr, g + cg)
    }

    /// The setups of each multigrid slot on both devices
    /// ([`Flow::multigrid_counts`]), the energy device's marked.
    pub(crate) fn multigrid_slots(&self) -> Vec<crate::device::MultigridSlot> {
        let mut v = self.dev.multigrid_slots();
        if let Some(c) = self.cht.as_ref() {
            v.extend(c.fe.dev.multigrid_slots().into_iter().map(|mut b| {
                b.energy = true;
                b
            }));
        }
        v
    }

    /// The refresh plans of the multigrid slots on both devices (empty
    /// without `[solver] multigrid_refresh = "values"`): what a restart
    /// file and a snapshot keep, so that a run continues bit for bit.
    pub fn multigrid_seeds(&self) -> crate::restart::MultigridSeeds {
        crate::restart::MultigridSeeds {
            flow: self.dev.multigrid_seeds(),
            energy: self
                .cht
                .as_ref()
                .map_or_else(Vec::new, |c| c.fe.dev.multigrid_seeds()),
        }
    }

    /// Puts back the refresh plans of [`Flow::multigrid_seeds`], before the
    /// hierarchies are replayed from their matrices.
    pub fn restore_multigrid_seeds(&mut self, s: &crate::restart::MultigridSeeds) -> Result<()> {
        self.dev.restore_multigrid_seeds(&s.flow)?;
        if let Some(c) = self.cht.as_mut() {
            c.fe.dev.restore_multigrid_seeds(&s.energy)?;
        }
        Ok(())
    }

    /// The seconds since `t` without the multigrid setups made since the
    /// device counted `before` seconds of them; those go to the row
    /// "Multigrid setup" of the run report (the energy, scalar and
    /// turbulence hierarchies, D498).
    pub(crate) fn setups_since(&mut self, before: f64, t: Instant) -> f64 {
        let setups = self.multigrid_seconds() - before;
        self.timings.amg_setup += setups;
        t.elapsed().as_secs_f64() - setups
    }

    /// The passive scalars, if the case has any.
    pub fn scalars(&self) -> Option<&crate::scalar::Scalars> {
        self.scalars.as_ref()
    }

    /// The scalar solves of an outer iteration, with the current fluxes
    /// (after the pressure correction), into `res`; then the buoyancy of
    /// the new temperature.
    pub(crate) fn solve_scalars(
        &mut self,
        step: Option<crate::scalar::StepTime>,
        res: &mut Residuals,
    ) -> Result<()> {
        self.solve_turbulence(step, res)?;
        if crate::les_interface::has_k(self) {
            let t = Instant::now();
            crate::les_interface::solve(self, step)?;
            self.dev.sync()?;
            self.timings.turbulence += t.elapsed().as_secs_f64();
        }
        if self.cht.is_some() {
            let (t, setups) = (Instant::now(), self.multigrid_seconds());
            crate::cht::solve(self, step, res)?;
            self.timings.scalars += self.setups_since(setups, t);
        } else {
            let coupling = self
                .turbulence
                .as_ref()
                .map(|t| t.scalar_coupling(self.dev.as_ref()))
                // (large-eddy simulation: the subgrid flux, step 37)
                .or_else(|| {
                    self.les
                        .as_ref()
                        .and_then(|l| l.scalar_coupling(self.dev.as_ref()))
                });
            // thermal radiation without solid regions (BFB-3a): the sources
            // of the running mean into the energy rows before the solve
            if let Some(mut r) = self.radiation.take() {
                let u = r.update(self);
                self.radiation = Some(r);
                u?;
            }
            self.solve_scalar_fields(step, res, coupling)?;
        }
        self.refresh_density()?;
        self.refresh_buoyancy()
    }

    /// The fluid temperature per boundary face of the flow (`t` per cell):
    /// T_b of the energy equation, the face of the full mesh in a
    /// conjugate case (the fluid cell's temperature at an interface).
    pub(crate) fn fluid_boundary_temperature(&mut self, t: &[f64]) -> Result<Vec<f64>> {
        // (one rank, a mesh at rest, no conjugate regions: T_b computed on
        // the device, GPU plan G1c)
        if let Some(tb) = self.all_speed_boundary_temperature()? {
            return Ok(tb);
        }
        let ni = self.disc.n_interior;
        let nb = self.disc.n_faces - ni;
        let owner = |fb: usize| self.disc.owner[ni + fb] as usize;
        if let Some(c) = self.cht.as_deref_mut() {
            let full = match c.fe.scalars.as_ref() {
                Some(s) => s.energy_boundary_temperature(c.fe.dev.as_mut())?,
                None => None,
            };
            let nif = c.fe.disc.n_interior;
            return Ok((0..nb)
                .map(|fb| {
                    let g = c.view.face[ni + fb] as usize;
                    match &full {
                        Some(tb) if g >= nif => tb[g - nif],
                        _ => t[owner(fb)],
                    }
                })
                .collect());
        }
        let tb = match self.scalars.as_ref() {
            Some(s) => s.energy_boundary_temperature(self.dev.as_mut())?,
            None => None,
        };
        Ok(tb.unwrap_or_else(|| (0..nb).map(|fb| t[owner(fb)]).collect()))
    }

    /// Recomputes the variable density (stage 7c) from the current
    /// temperature: p₀ of a closed volume, ρ per cell and face on the
    /// device, the mass source and the old levels of a time step, and ρ,
    /// ∂ρ/∂t and the pressure work of the energy equation (nothing with a
    /// constant density).
    pub fn refresh_density(&mut self) -> Result<()> {
        if self.density.is_none() {
            return self.upload_spray_mass();
        }
        let Some(t) = self.fluid_temperature_with_halo()? else {
            return Ok(());
        };
        self.keep_refresh_pressure(None);
        // the positivity of a steady all-speed run (step 33, stage AS9a,
        // D451): falls of p and T cut to `[solver.limits]`
        let t = self.positivity_fields(t)?;
        let tb = self.fluid_boundary_temperature(&t)?;
        // the molar mass of a species mixture (SF1)
        let molar = self.scalars.as_ref().and_then(|s| s.species_molar_factor());
        // the local pressure of the all-speed form (step 33)
        let factor = self.compressible_pressure_factor(&t)?;
        // the molar mass of the species' face composition (stage AS8c),
        // in a time step with the directions of the fluxes at the step
        // start
        let ratios = match (
            self.density.as_deref(),
            self.grid.is_none() && self.frames.is_none(),
            self.scalars.as_mut(),
        ) {
            (Some(d), true, Some(sc)) => {
                sc.species_face_molar(self.dev.as_mut(), self.f.mass_flux, d.step_flux.as_deref())?
            }
            _ => None,
        };
        {
            let d = self.density.as_deref_mut().expect("density");
            if molar.is_some() {
                d.set_molar(molar);
            }
            if factor.is_some() {
                d.set_pressure_factor(factor);
            }
            d.refresh(&t, &tb);
        }
        // a species mixture (stage AS8c): the density of an interior face
        // is the molar concentration p/(R T) of its cells, interpolated,
        // times the molar mass of the composition the species convect
        // through it, so that the mass the continuity moves and the mass
        // of the species agree (an interpolated density made a hydrogen–air
        // contact at one pressure and temperature wiggle by ±1.7 % in
        // pressure and ±15 % in velocity in the all-speed form, and the
        // cells of a contact carried at 10 m/s in the low-Mach form
        // between 9.1 and 13.1 m/s). The same as before where the
        // composition is uniform; a deforming mesh and rotating frames keep
        // the interpolated one
        if let Some(r) = ratios {
            let d = self.density.as_deref_mut().expect("density");
            let disc = &self.disc;
            for (f, r) in r.iter().enumerate().take(disc.n_interior) {
                if *r == [1.0, 1.0] {
                    continue;
                }
                let (o, n) = (disc.owner[f] as usize, disc.neighbour[f] as usize);
                let w = disc.weight[f];
                d.rho_face[f] = w * d.rho[o] * r[0] + (1.0 - w) * d.rho[n] * r[1];
            }
        }
        // the all-speed form above Mach 0.9 (step 33, stage AS3): the
        // density of those faces is upwind-biased (on one rank and a mesh
        // at rest the densities go to the device first and the Mach numbers
        // are tested there, GPU plan G1c)
        let early = self.face_density_test_on_device();
        if early {
            let d = self.density.as_deref().expect("density");
            self.dev.set_density(&d.rho, &d.rho_face)?;
        }
        let upwind = self.compressible_face_density(early)?;
        self.compressible_mass_inlets()?;
        self.density_mass_inlets()?;
        let d = self.density.as_deref_mut().expect("density");
        let upload = !early || upwind.is_some();
        if let Some(rf) = upwind {
            d.rho_face = rf;
        }
        if upload {
            self.dev.set_density(&d.rho, &d.rho_face)?;
        }
        self.phys.rho_var = Some(std::sync::Arc::new((d.rho.clone(), d.rho_face.clone())));
        self.phys.gas_fraction = d.gas_fraction().map(|e| std::sync::Arc::new(e.to_vec()));
        let (mut src, dp, dp_cells) = match self.density_time {
            Some((a, dt)) if d.pressure_work => (
                d.mass_source(a, dt),
                d.dp0_dt(a, dt),
                d.dp0_dt_cells(a, dt).unwrap_or_default(),
            ),
            Some((a, dt)) => (d.mass_source(a, dt), 0.0, Vec::new()),
            None => (None, 0.0, Vec::new()),
        };
        // the storage of mass of the step for the ledger (a fixed mesh;
        // on several ranks that of all ranks, step 33 stage AS4d)
        self.phys.mass_rate = match (&src, self.grid.as_deref()) {
            (Some(s), None) => {
                let mut sum = foehncraft_core::exact::ExactSum::new();
                for &x in s {
                    sum.add(x);
                }
                Some(match self.dev.comm() {
                    Some(comm) => comm.sum_exact(&sum),
                    None => sum.value(),
                })
            }
            _ => None,
        };
        let old = d.old.as_ref().filter(|_| self.density_time.is_some());
        // a deforming mesh (stage MS0): the old levels with their volumes,
        // the mass source d(ρV)/dt − Σ ±ρ_f Ḟ_f and the grid mass flux of
        // the new face densities; ∂ρ/∂t of the energy ledger is d(ρV)/dt / V
        let mut ledger_rate = None;
        let grid_old = match (self.grid.as_deref(), old, self.density_time) {
            (Some(g), Some(o), Some((a, dt))) if !g.rate.is_empty() => {
                let nc = self.disc.n_cells;
                let vol = &self.disc.cell_volume[..nc];
                let rate = g.mass_rate(vol, &d.rho, [&o[0], &o[1]], a, dt);
                let m = g.mass_flux(&d.rho_face);
                let net = crate::motion::Grid::cell_sum(&self.disc, &m);
                src = Some(rate.iter().zip(&net).map(|(r, n)| r - n).collect());
                // (the storage of mass of the step for the ledger, with the
                // weights of the time scheme as on a fixed mesh)
                let mut sum = foehncraft_core::exact::ExactSum::new();
                for &x in &rate {
                    sum.add(x);
                }
                self.phys.mass_rate = Some(match self.dev.comm() {
                    Some(comm) => comm.sum_exact(&sum),
                    None => sum.value(),
                });
                ledger_rate = Some(rate);
                match (g.flux, g.rate_buf) {
                    // (one rank: Ḟ_f ρ_f on the device, the bits of `m`, with
                    // the face densities the device holds since this
                    // refresh, GPU plan G3)
                    (Some((flux, _)), Some(r)) if g.rate.len() == self.disc.n_faces => {
                        let rho_face = self.dev.material_bufs().rho_face;
                        self.dev.product(flux, 1.0, r, rho_face)?;
                    }
                    (Some((flux, _)), _) => self.dev.upload(flux, &m)?,
                    _ => {}
                }
                self.phys.grid_flux = Some(std::sync::Arc::new(m));
                Some(g.old_densities(vol, [&o[0], &o[1]]))
            }
            _ => None,
        };
        let old: Option<[&[f64]; 2]> = match &grid_old {
            Some(g) => Some([&g[0], &g[1]]),
            None => old.map(|o| [o[0].as_slice(), o[1].as_slice()]),
        };
        // the vapour of an evaporating spray (SP4): the continuity rows
        // hold V ∂ρ/∂t − S_m
        for rows in [&self.spray_mass, &self.fog_mass, &self.volume_mass]
            .into_iter()
            .flatten()
        {
            let v = src.get_or_insert_with(|| vec![0.0; d.rho.len()]);
            for &(c, m) in rows {
                v[c as usize] -= m;
            }
        }
        self.dev
            .set_variable_density(src.as_deref(), old.map(|o| o[0]), old.map(|o| o[1]))?;
        if let Some(s) = &src {
            let b = match self.density_source {
                Some(b) => b,
                None => {
                    let b = self.dev.alloc(self.disc.n_cells)?;
                    self.density_source = Some(b);
                    b
                }
            };
            self.dev.upload(b, s)?;
        }
        let vol = &self.disc.cell_volume;
        let drho_dt: Vec<f64> = ledger_rate
            .or_else(|| {
                src.filter(|_| self.density_time.is_some()).map(|mut s| {
                    for rows in [&self.spray_mass, &self.fog_mass, &self.volume_mass]
                        .into_iter()
                        .flatten()
                    {
                        for &(c, m) in rows {
                            s[c as usize] += m;
                        }
                    }
                    s
                })
            })
            .map(|s| s.iter().zip(vol).map(|(m, v)| m / v).collect())
            .unwrap_or_default();
        let rho = d.rho.clone();
        if let Some(c) = self.cht.as_deref_mut() {
            let n = c.fe.disc.n_cells;
            let mut r = vec![f64::NAN; n];
            let mut dr = if drho_dt.is_empty() {
                Vec::new()
            } else {
                vec![0.0; n]
            };
            let mut dps = vec![0.0; if dp_cells.is_empty() { 0 } else { n }];
            for (i, &g) in c.view.cell.iter().enumerate() {
                if let Some(x) = dp_cells.get(i) {
                    dps[g as usize] = *x;
                }
                r[g as usize] = rho[i];
                if !drho_dt.is_empty() {
                    dr[g as usize] = drho_dt[i];
                }
            }
            if let Some(s) = c.fe.scalars.as_mut() {
                s.set_energy_density(Some(crate::scalar::VarRho {
                    rho: r,
                    drho_dt: dr,
                    pressure_work: dp,
                    pressure_work_cells: dps,
                }));
            }
        } else if let Some(s) = self.scalars.as_mut() {
            // the passive scalars diffuse with ρ_f Γ (step 35, BFB-1a)
            if let Some(rv) = self.phys.rho_var.as_deref() {
                s.set_passive_density(self.dev.as_mut(), &rv.1)?;
            }
            s.set_energy_density(Some(crate::scalar::VarRho {
                rho,
                drho_dt,
                pressure_work: dp,
                pressure_work_cells: dp_cells,
            }));
        }
        Ok(())
    }

    /// Sets or clears the mass an evaporating spray gives the gas (SP4):
    /// per spray cell (cell, kg/s), and uploads the continuity source.
    pub(crate) fn set_spray_mass(&mut self, rows: Option<Vec<(u32, f64)>>) -> Result<()> {
        let had = self.spray_mass.is_some();
        self.spray_mass = rows;
        if self.density.is_some() {
            self.refresh_density()
        } else if self.spray_mass.is_some() || had {
            self.upload_spray_mass()
        } else {
            Ok(())
        }
    }

    /// Sets or clears the mass the fog hands over to parcels in the step
    /// (fog track C3, D400): per cell (cell, kg/s, ≤ 0), a sink of the
    /// continuity; the species and the energy take theirs from
    /// [`crate::scalar::Scalars::set_fog_sink`].
    pub(crate) fn set_fog_mass(&mut self, rows: Option<Vec<(u32, f64)>>) -> Result<()> {
        let had = self.fog_mass.is_some();
        self.fog_mass = rows;
        if self.density.is_some() {
            self.refresh_density()
        } else if self.fog_mass.is_some() || had {
            self.upload_spray_mass()
        } else {
            Ok(())
        }
    }

    /// Sets or clears the net mass of the volume sources (step 35, BFB-4a):
    /// per cell (cell, kg/s), a source of the continuity.
    pub(crate) fn set_volume_mass(&mut self, rows: Option<Vec<(u32, f64)>>) -> Result<()> {
        let had = self.volume_mass.is_some();
        self.volume_mass = rows;
        if self.density.is_some() {
            self.refresh_density()
        } else if self.volume_mass.is_some() || had {
            self.upload_spray_mass()
        } else {
            Ok(())
        }
    }

    /// The continuity source −S_m of a spray with a constant density.
    fn upload_spray_mass(&mut self) -> Result<()> {
        // (a volume-of-fluid case keeps the continuity source of its phase
        // change, MP2; it has no spray)
        if self.vof.is_some() {
            return Ok(());
        }
        if self.spray_mass.is_none() && self.fog_mass.is_none() && self.volume_mass.is_none() {
            if self.density_source.is_some() && self.density.is_none() {
                self.dev.set_variable_density(None, None, None)?;
                self.density_source = None;
            }
            return Ok(());
        }
        let mut v = vec![0.0; self.disc.n_cells];
        for rows in [&self.spray_mass, &self.fog_mass, &self.volume_mass]
            .into_iter()
            .flatten()
        {
            for &(c, m) in rows {
                v[c as usize] -= m;
            }
        }
        self.dev.set_variable_density(Some(&v), None, None)?;
        let b = match self.density_source {
            Some(b) => b,
            None => {
                let b = self.dev.alloc(self.disc.n_cells)?;
                self.density_source = Some(b);
                b
            }
        };
        self.dev.upload(b, &v)?;
        Ok(())
    }

    /// Attaches the two fluids of a volume-of-fluid case (L3, MP1) with the
    /// start field `alpha`: the densities and viscosities of the mixture,
    /// the mass flux rescaled to the face densities, gravity and surface
    /// tension in the balanced-force arrays.
    pub fn attach_vof(
        &mut self,
        section: crate::vof::VofSection,
        alpha: &[f64],
        open: &[u32],
        [alpha_b, cos_b]: [&[f64]; 2],
        gravity: Option<([f64; 3], f64)>,
    ) -> Result<()> {
        let v = crate::vof::Vof::new(
            section,
            self.dev.as_mut(),
            &self.disc,
            alpha,
            open,
            alpha_b,
            cos_b,
        )?;
        self.phys.full_stress = v.section.full_stress;
        self.vof = Some(Box::new(v));
        // the volume flux of the start velocity: ṁ / ρ (one density so far)
        let rho = self.phys.rho;
        let m = self.f.mass_flux;
        let flux = self.vof.as_deref().map(|v| v.flux_buf()).expect("vof");
        self.dev.lincomb(flux, 1.0 / rho, m, 0.0, m)?;
        let (g, rho_ref) = gravity.unwrap_or(([0.0; 3], rho));
        let c = crate::buoyancy::Constants {
            g,
            rho0: rho_ref,
            rho_ref,
            beta: 0.0,
            t_ref: 0.0,
            beta_source: "vof",
            variable: true,
        };
        self.buoyancy = Some(Box::new(crate::buoyancy::Balanced::new(
            c,
            &self.disc,
            &self.lsq_p,
            &self.bc.p_zero_gradient,
        )));
        self.apply_vof(true, None)
    }

    /// A second set of the velocity fields and the work buffers of one
    /// outer iteration (the gas of a two-fluid case, MP3): its own
    /// velocity, mass flux, boundary values, gradients and limiters, the
    /// pressure, its boundary values and gradient shared with this flow's.
    pub(crate) fn phase_slot(&mut self) -> Result<(Fields, Work)> {
        let (nc, nf) = (self.disc.n_cells, self.disc.n_faces);
        let nb = nf - self.disc.n_interior;
        let stored = self.disc.sell.stored();
        let dev = self.dev.as_mut();
        let mut cell3 = || -> Result<Buf3> {
            Ok(Buf3 {
                x: dev.alloc(nc)?,
                y: dev.alloc(nc)?,
                z: dev.alloc(nc)?,
            })
        };
        let u = cell3()?;
        let grad_u = [cell3()?, cell3()?, cell3()?];
        let psi = cell3()?;
        let rhs = cell3()?;
        let diag = cell3()?;
        let gpc = cell3()?;
        for (a, b) in self.f.u.all().into_iter().zip(u.all()) {
            dev.copy(a, b)?;
        }
        for b in psi.all() {
            dev.fill(b, 1.0)?;
        }
        let bnd3 = |dev: &mut dyn FlowDevice| -> Result<Buf3> {
            Ok(Buf3 {
                x: dev.alloc(nb)?,
                y: dev.alloc(nb)?,
                z: dev.alloc(nb)?,
            })
        };
        let ub = bnd3(dev)?;
        let ub_set = bnd3(dev)?;
        let f = Fields {
            u,
            p: self.f.p,
            mass_flux: dev.alloc(nf)?,
            ub,
            ub_set,
            pb: self.f.pb,
            grad_u,
            grad_p: self.f.grad_p,
            psi,
        };
        let zero_face = dev.alloc(nf)?;
        dev.fill(zero_face, 0.0)?;
        let zero_boundary = dev.alloc(nb)?;
        dev.fill(zero_boundary, 0.0)?;
        let w = Work {
            zero_face,
            relax: dev.alloc(nf)?,
            cp: dev.alloc(nf)?,
            cn: dev.alloc(nf)?,
            bf: Buf3 {
                x: dev.alloc(nf)?,
                y: dev.alloc(nf)?,
                z: dev.alloc(nf)?,
            },
            val: dev.alloc(stored)?,
            rhs,
            diag,
            d: dev.alloc(nc)?,
            ds: dev.alloc(nc)?,
            dc: dev.alloc(nc)?,
            m: dev.alloc(nf)?,
            defect: dev.alloc(nc)?,
            through: dev.alloc(nc)?,
            cf: dev.alloc(nf)?,
            pval: self.w.pval,
            prhs: self.w.prhs,
            pc: self.w.pc,
            mc: dev.alloc(nf)?,
            gpc,
            zero_boundary,
        };
        Ok((f, w))
    }

    /// Uploads the mixture of the last advection: ρ per cell and face, the
    /// old density levels of a time step, μ per face, the rescaled mass
    /// flux (`rescale`), and the forces. `in_step`: within a time step with
    /// the coefficient a₀ of the new level, the momentum rows take the old
    /// densities that the mass fluxes of the advection balance. Those move
    /// ρⁿ⁺¹ − ρⁿ in every scheme, so the old levels of the time term
    /// (a₀ρⁿ⁺¹uⁿ⁺¹ + ρ*(a₁uⁿ + a₂uⁿ⁻¹))/Δt have
    ///
    ///   ρ* = ρⁿ⁺¹ − (ρⁿ⁺¹ − ρⁿ)/a₀,
    ///
    /// which is ρⁿ with first-order differences (the conservative form) and
    /// keeps a uniform stream uniform with second-order ones too: with ρⁿ
    /// and ρⁿ⁻¹ there the time term asks for ½ of the mass of the last step
    /// that no flux of this one brings (at a density ratio of 10 a stream
    /// of 0.8 m/s became 0.787 to 0.811 m/s in ten steps). Without old
    /// densities a cell that fills with the heavy phase gains the factor
    /// ρⁿ⁺¹/ρⁿ in its velocity each step.
    fn apply_vof(&mut self, rescale: bool, in_step: Option<f64>) -> Result<()> {
        let m = self.f.mass_flux;
        let v = self.vof.as_deref_mut().expect("vof");
        self.dev.set_density(&v.rho_cell, &v.rho_face)?;
        v.upload_faces(self.dev.as_mut(), rescale.then_some(m))?;
        self.phys.rho_var = Some(std::sync::Arc::new((
            v.rho_cell.clone(),
            v.rho_face.clone(),
        )));
        // (on a deforming mesh each level with its own volume, ρ* Vᵏ/Vⁿ⁺¹)
        let nc = self.disc.n_cells;
        let old: Option<[Vec<f64>; 2]> = match (v.old_levels(), in_step) {
            (Some(o), Some(a0)) => {
                let (now, before) = (&v.rho_cell, &o[0]);
                let level: Vec<f64> = if a0 == 1.0 {
                    before[..nc].to_vec()
                } else {
                    hostloop::map_light(self.dev.as_ref(), nc, |c| {
                        now[c] - (now[c] - before[c]) / a0
                    })
                };
                Some(match self.grid.as_deref() {
                    Some(g) => g.old_densities(&self.disc.cell_volume[..nc], [&level, &level]),
                    None => [level.clone(), level],
                })
            }
            _ => None,
        };
        // the volume the phase change adds (MP2) in the continuity rows
        let src = v.volume_source();
        self.dev.set_variable_density(
            src.as_deref(),
            old.as_ref().map(|o| o[0].as_slice()),
            old.as_ref().map(|o| o[1].as_slice()),
        )?;
        let af = v.face_alpha();
        let mu = v.mu_face(self.dev.as_ref(), &af);
        self.phys.vof_alpha = Some(std::sync::Arc::new(v.alpha_host.clone()));
        self.phys.vof_phase_change = v.phase_rate_density().map(std::sync::Arc::new);
        self.phys.fill_time = v.fill_time().map(|t| std::sync::Arc::new(t.to_vec()));
        if self.phys.packing.is_none() {
            self.phys.packing = v.packing_fields().map(std::sync::Arc::new);
        }
        self.phys.vof_volume_made = src.as_ref().map(|x| -v.sum(x));
        self.phys.mass_rate = v.mass_rate;
        let mix = v.thermal_mixture();
        let rows = v.energy_rows();
        let melting = v.melting_state();
        match self.turbulence.as_mut() {
            // (the effective viscosity from ν_t and the new mixture)
            Some(t) => v.turbulence_mixture(self.dev.as_mut(), &self.disc, t, &mu)?,
            None => {
                let target = self.dev.face_viscosity();
                self.dev.upload(target, &mu)?;
            }
        }
        self.phys.mu_face = Some(std::sync::Arc::new(mu));
        match &src {
            Some(x) => {
                let b = match self.density_source {
                    Some(b) => b,
                    None => {
                        let b = self.dev.alloc(self.disc.n_cells)?;
                        self.density_source = Some(b);
                        b
                    }
                };
                self.dev.upload(b, x)?;
                self.vof_mass_source = true;
            }
            None => self.vof_mass_source = false,
        }
        // the energy equation of the two fluids (MP2): the mixture and the
        // latent heat of the interface cells
        if let Some(sc) = self.scalars.as_mut() {
            if let Some((rho, m)) = mix {
                sc.set_energy_vof(rho, m);
            }
            sc.set_energy_phase(self.dev.as_mut(), rows)?;
            if let Some(w) = melting {
                sc.set_melt_free(w);
            }
            // the passive scalars per unit mass of the mixture
            let v = self.vof.as_deref().expect("vof");
            sc.set_passive_density(self.dev.as_mut(), &v.rho_face)?;
            for name in v.section.scalar_diffusivity.keys() {
                if let Some(g) = v.scalar_conductivity(name) {
                    sc.set_conductivity(self.dev.as_mut(), name, &g)?;
                }
            }
        }
        self.vof_grid_flux()?;
        self.refresh_frame_density()?;
        self.refresh_vof_forces()
    }

    /// The mass fluxes of the flow made continuous by one projection with a
    /// uniform coefficient, into `w.mc`.
    fn vof_projection(&mut self) -> Result<()> {
        let (m, w) = (self.f.mass_flux, self.w);
        let kept = self.settings.pressure.clone();
        self.settings.pressure.tolerance = Some(1e-8);
        self.settings.pressure.max_iter = kept.max_iter.max(500);
        self.dev.fill(w.dc, 1.0)?;
        let r = self.pressure_correction(m, true);
        self.settings.pressure = kept;
        r?;
        self.dev.correct_fluxes(w.cf, m, w.pc, w.mc)
    }

    /// The fluxes of the start velocity made continuous before the first
    /// step advects α with them: an inflow into fluid at rest would fill
    /// cells that are full already, and the rest would be clipped.
    fn vof_first_flux(&mut self) -> Result<()> {
        let m = self.f.mass_flux;
        let rho = &self.vof.as_deref().expect("vof").rho_face;
        let f: Vec<f64> = self
            .dev
            .download(m)?
            .iter()
            .zip(rho)
            .map(|(m, r)| m / r)
            .collect();
        let mut net = vec![0.0_f64; self.disc.n_cells];
        let mut size = 0.0_f64;
        for (i, f) in f.iter().enumerate() {
            size = size.max(f.abs());
            let ends = [Some((self.disc.owner[i], 1.0)), {
                (i < self.disc.n_interior).then(|| (self.disc.neighbour[i], -1.0))
            }];
            for (c, sign) in ends.into_iter().flatten() {
                if let Some(n) = net.get_mut(c as usize) {
                    *n += sign * f;
                }
            }
        }
        let mut worst = net.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
        if let Some(c) = self.dev.comm() {
            (worst, size) = (c.max(worst), c.max(size));
        }
        if worst > 1e-9 * size {
            self.vof_projection()?;
            self.dev.copy(self.w.mc, m)?;
        }
        Ok(())
    }

    /// The volume fluxes F_f of the step before on a deforming mesh, as the
    /// advection of α takes them: a wall face carries the volume it sweeps
    /// in this step, δV_f/Δt, and where that changed the fluxes (a wall
    /// that speeds up) one projection with a uniform coefficient makes them
    /// continuous again, so that a cell full of one phase stays full.
    /// Returns F_f and δV_f/Δt.
    fn vof_moved_flux(&mut self, dt: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        let (m, w) = (self.f.mass_flux, self.w);
        let v = self.vof.as_deref().expect("vof");
        let (flux, rho_f, rho) = (v.flux_buf(), v.rho_f, v.rho_face.clone());
        self.dev.quotient(flux, 1.0, m, rho_f)?;
        let mut f = self.dev.download(flux)?;
        let (swept, walls) = self.grid.as_deref().expect("grid").sweep();
        let sweep: Vec<f64> = swept.iter().map(|s| s / dt).collect();
        let (mut change, mut size) = (0.0_f64, 0.0_f64);
        for i in walls {
            change = change.max((sweep[i] - f[i]).abs());
            f[i] = sweep[i];
        }
        for x in f.iter().chain(&sweep) {
            size = size.max(x.abs());
        }
        if let Some(c) = self.dev.comm() {
            (change, size) = (c.max(change), c.max(size));
        }
        if change > 1e-12 * size {
            let mass: Vec<f64> = f.iter().zip(&rho).map(|(f, r)| f * r).collect();
            self.dev.upload(m, &mass)?;
            self.vof_projection()?;
            self.dev.quotient(flux, 1.0, w.mc, rho_f)?;
            f = self.dev.download(flux)?;
            let (_, walls) = self.grid.as_deref().expect("grid").sweep();
            for i in walls {
                f[i] = sweep[i];
            }
        }
        Ok((f, sweep))
    }

    /// The balanced-force arrays of gravity and surface tension of a
    /// volume-of-fluid case.
    pub(crate) fn refresh_vof_forces(&mut self) -> Result<()> {
        let nc = self.disc.n_cells;
        let v = self.vof.as_deref_mut().expect("vof");
        v.refresh_tension(self.dev.as_mut())?;
        let rho = v.rho_cell.clone();
        let extra = v.tension_offset.clone();
        let b = match self.buoyancy_source {
            Some(b) => b,
            None => {
                let b = Buf3 {
                    x: self.dev.alloc(nc)?,
                    y: self.dev.alloc(nc)?,
                    z: self.dev.alloc(nc)?,
                };
                self.buoyancy_source = Some(b);
                b
            }
        };
        let force = self
            .buoyancy
            .as_mut()
            .expect("the balanced force of the vof");
        let a = if self.disc.n_halo > 0 {
            let dev = self.dev.as_mut();
            force.arrays_on_rank(&[], Some(&rho), Some(&extra), &mut |bc| {
                halo_of_force(dev, b, nc, bc)
            })?
        } else {
            hostloop::run(self.dev.as_ref(), self.disc.n_faces, || {
                force.arrays_with(&[], Some(&rho), Some(&extra))
            })
        };
        for (bi, v) in b.all().into_iter().zip(&a.source) {
            self.dev.upload(bi, &v[..nc])?;
        }
        // (the halo cells of a run on ranks: by the exchange of the uploads)
        let vol = &self.disc.cell_volume[..nc];
        let dev = self.dev.as_ref();
        let body: [Vec<f64>; 3] =
            std::array::from_fn(|i| hostloop::map_light(dev, nc, |c| a.source[i][c] / vol[c]));
        // the D-weighted Rhie–Chow flux: the plain offsets with B_P
        self.dev.set_body_force(&body)?;
        self.dev.set_balanced_force(&a.offset, &a.pb)?;
        // the balanced reconstruction of the pressure force, from the same
        // arrays (on ranks by an upload, which fills the halo cells)
        let v = self.vof.as_deref().expect("vof");
        let (vo, vr, vb) = (v.offset, v.rho_c, v.body);
        let on = self.dev.material_bufs();
        match (on.jump, on.body) {
            (Some(jump), Some(b)) if self.disc.n_halo == 0 => {
                self.dev.copy(jump, vo)?;
                self.dev.copy(on.rho, vr)?;
                for (from, to) in b.all().into_iter().zip(vb.all()) {
                    self.dev.copy(from, to)?;
                }
            }
            _ => {
                self.dev.upload(vo, &a.offset)?;
                self.dev.upload(vr, &rho)?;
                for (bi, x) in vb.all().into_iter().zip(&body) {
                    self.dev.upload(bi, x)?;
                }
            }
        }
        self.phys.buoyancy = Some(std::sync::Arc::new(body));
        // the pressure at a wall (forces, `wall_*.csv`): the fluid between
        // the cell centre and the face weighs ρ_P g·n (n·r), and a wall
        // that accelerates adds its part
        let force = self.buoyancy.as_ref().expect("checked above");
        let g = force.constants.g;
        let ni = self.disc.n_interior;
        let mut jump = vec![0.0; self.disc.owner.len()];
        let moving = force.wall_jumps(Some(&rho));
        for (f, j) in jump.iter_mut().enumerate().skip(ni) {
            let c = self.disc.owner[f] as usize;
            let (x, xc) = (
                self.disc.face_centroid.get(f),
                self.disc.cell_centroid.get(c),
            );
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let r = [x[0] - xc[0], x[1] - xc[1], x[2] - xc[2]];
            *j = rho[c] * dot(g, r) + moving.get(f - ni).copied().unwrap_or(0.0);
        }
        self.phys.wall_weight = Some(std::sync::Arc::new(jump));
        Ok(())
    }

    /// Starts a time step of a volume-of-fluid case: α advances over `dt`
    /// with the fluxes of the step before, the mixture of the new α enters
    /// the momentum rows (level n + 1), the density before the advection
    /// is level n. `a0`: the first coefficient of the time term.
    pub(crate) fn vof_step_start(&mut self, dt: f64, a0: f64) -> Result<Option<Buf>> {
        let ni = self.disc.n_interior;
        let m = self.f.mass_flux;
        if self.vof.is_none() {
            return Ok(None);
        }
        // the temperature of the end of the last step (phase change, MP2;
        // on ranks with the halo cells)
        let t = match self.vof.as_deref().and_then(|v| v.pc.as_ref()) {
            Some(_) => self.fluid_temperature_with_halo()?,
            None => None,
        };
        let moved = match self.grid {
            Some(_) => Some(self.vof_moved_flux(dt)?),
            None => {
                if self
                    .vof
                    .as_deref()
                    .is_some_and(|v| v.old_levels().is_none())
                    || self.vof_new_faces
                {
                    self.vof_new_faces = false;
                    self.vof_first_flux()?;
                }
                None
            }
        };
        let Some(v) = self.vof.as_deref_mut() else {
            return Ok(None);
        };
        let made = self
            .scalars
            .as_ref()
            .and_then(|s| s.melt())
            .and_then(crate::melting::Melt::expansion);
        v.start_step();
        // (the front runs through the pores: u/φ; `crate::infusion`)
        let dt_front = v.preform.as_ref().map_or(dt, |p| dt / p.porosity);
        if let Some(s) = &v.subgrid {
            s.step_start(self.dev.as_mut())?;
        }
        let next = t.as_ref().and_then(|t| v.phase_convert(t, dt));
        let before = v.rho_face.clone();
        match (moved, self.grid.as_deref()) {
            (Some((f, sweep)), Some(g)) => {
                v.advance_moved(self.dev.as_mut(), &f, &sweep, g.old_volumes()[0], dt, ni)?;
            }
            _ => {
                // (in rotating zones with the flux relative to their faces)
                let frames = self.frames.as_ref().and_then(|f| f.unit.as_ref());
                v.advance(self.dev.as_mut(), m, frames.map(|u| u.device), dt_front, ni)?;
            }
        }
        if let (Some(t), Some(n)) = (&t, next) {
            v.phase_rows(self.dev.as_mut(), t, n, dt)?;
        }
        if let Some(m) = made {
            v.melt_expands(&m, dt);
        }
        if v.vents() {
            let t = self.scalars.as_ref().and_then(|s| s.energy_phi());
            v.vent_rates(self.dev.as_mut(), self.f.p, t, dt)?;
            if let (Some(f), Some(s)) = (&mut v.foam, &self.scalars) {
                let state = [
                    s.field_buffer(crate::foam::SCALAR)?,
                    s.field_buffer(crate::foam::GAS)?,
                ];
                f.begin(self.dev.as_mut(), state, dt)?;
            }
        }
        let after = &v.rho_face;
        let ratio = hostloop::map_light(self.dev.as_ref(), after.len(), |f| before[f] / after[f]);
        let r = v.ratio_buf();
        self.dev.upload(r, &ratio)?;
        self.apply_vof(true, Some(a0))?;
        if let Some(d) = self.vof.as_deref().and_then(|v| v.preform_drag()) {
            self.set_immersed(&d)?;
        }
        if self.vof_carries_scalars() {
            let conv = self.convecting_flux()?;
            let v = self.vof.as_deref_mut().expect("vof");
            let b = match v.m_moved {
                Some(b) => b,
                None => self.dev.alloc(self.disc.n_faces)?,
            };
            v.m_moved = Some(b);
            self.dev.copy(conv, b)?;
            let v = self.vof.as_deref().expect("vof");
            let nc = self.disc.n_cells;
            let old = v.old_levels().map(|o| match self.grid.as_deref() {
                Some(g) => {
                    let vol = &self.disc.cell_volume[..nc];
                    g.old_densities(vol, [&o[0][..nc], &o[1][..nc]])[0].clone()
                }
                None => o[0].clone(),
            });
            // ρ c_p of level n, the storage of the energy equation
            let cap = (v.keeps_heat().then(|| v.capacity_before()).flatten()).map(|x| {
                match self.grid.as_deref() {
                    Some(g) => {
                        let vol = &self.disc.cell_volume[..nc];
                        g.old_densities(vol, [&x[..nc], &x[..nc]])[0].clone()
                    }
                    None => x,
                }
            });
            if let (Some(rho), Some(sc)) = (old, self.scalars.as_mut()) {
                sc.set_storage(self.dev.as_mut(), &rho)?;
                sc.set_energy_capacity_before(cap);
            }
        }
        Ok(Some(r))
    }

    /// Continues a volume-of-fluid case from a restart file (after
    /// [`Flow::load`]): α, the density levels and the phase change of the
    /// file, then the arrays that follow from them, as the last step of the
    /// run that wrote it left them.
    pub(crate) fn restore_vof(
        &mut self,
        r: Option<&crate::restart::VofRestart>,
        path: &std::path::Path,
    ) -> Result<()> {
        let Some(v) = self.vof.as_deref_mut() else {
            return Ok(());
        };
        v.restore(self.dev.as_mut(), r, path)?;
        self.apply_vof(false, Some(1.0))
    }

    /// Takes the last step of a volume-of-fluid case back.
    pub(crate) fn vof_step_back(&mut self) -> Result<()> {
        let Some(v) = self.vof.as_deref_mut() else {
            return Ok(());
        };
        v.step_back(self.dev.as_mut())?;
        self.apply_vof(false, None)
    }

    /// Starts a time step of a variable density (stage 7c) with the
    /// backward-difference coefficients `a` (a₀, −a₁, −a₂) and Δt: the
    /// current density becomes level n.
    pub(crate) fn density_step_start(&mut self, a: [f64; 3], dt: f64) -> Result<()> {
        let Some(d) = self.density.as_deref_mut() else {
            return Ok(());
        };
        d.start_step();
        // a species mixture (stage AS8c): the direction of the face
        // composition for the step
        d.step_flux = if self.scalars.as_ref().and_then(|s| s.species()).is_some() {
            Some(self.dev.download(self.f.mass_flux)?)
        } else {
            None
        };
        // the fog that leaves a closed volume (its walls, fog track C8)
        if let Some(rows) = &self.fog_mass {
            use foehncraft_core::exact::ExactSumIter as _;
            d.lose_mass(-rows.iter().map(|r| r.1).exact_sum(), a, dt);
        }
        self.density_time = Some((a, dt));
        self.compressible_step_start()?;
        self.refresh_density()
    }

    /// Takes the last time step of a variable density back (after the
    /// temperature was restored).
    pub(crate) fn density_step_back(&mut self) -> Result<()> {
        let Some(d) = self.density.as_deref_mut() else {
            return Ok(());
        };
        d.step_back();
        self.density_time = None;
        self.compressible_step_back()?;
        self.refresh_density()
    }

    /// Sets up the Boussinesq buoyancy with the constants `c` (stage 7b1)
    /// and computes its arrays from the current temperature.
    pub fn attach_buoyancy(&mut self, c: crate::buoyancy::Constants) -> Result<()> {
        // the force of a solute is taken as that of a temperature
        let solute = match self.cht.as_deref() {
            Some(c) => c.fe.scalars.as_ref(),
            None => self.scalars.as_ref(),
        }
        .and_then(|s| s.solute_expansion())
        .is_some();
        crate::need!(
            !solute || c.beta != 0.0,
            MELTING,
            "[materials.<name>.melting.solute] with buoyancy needs an expansion coefficient of \
             the melt that is not 0: give [buoyancy] expansion_coefficient (a small one where \
             only the solute counts)"
        );
        let b =
            crate::buoyancy::Balanced::new(c, &self.disc, &self.lsq_p, &self.bc.p_zero_gradient);
        self.buoyancy = Some(Box::new(b));
        self.refresh_buoyancy()
    }

    /// [`Self::fluid_temperature`] with the halo cells of a run on ranks
    /// (MPI step W7), whose densities the processor faces read.
    pub(crate) fn fluid_temperature_with_halo(&mut self) -> Result<Option<Vec<f64>>> {
        match self.scalars.as_ref().and_then(|s| s.energy_phi()) {
            Some(phi) if self.cht.is_none() => Ok(Some(self.dev.download_with_halo(phi)?)),
            _ => self.fluid_temperature(),
        }
    }

    /// [`Flow::fluid_temperature`] of the cells `cells` alone, in their
    /// order: only these values cross to the host (GPU plan G1b).
    pub(crate) fn fluid_temperature_at(&mut self, cells: &[u32]) -> Result<Option<Vec<f64>>> {
        if let Some(c) = self.cht.as_deref_mut() {
            let Some(phi) = c.fe.scalars.as_ref().and_then(|s| s.energy_phi()) else {
                return Ok(None);
            };
            let idx: Vec<u32> = cells.iter().map(|&i| c.view.cell[i as usize]).collect();
            return Ok(Some(c.fe.dev.gather(phi, &idx)?));
        }
        match self.scalars.as_ref().and_then(|s| s.energy_phi()) {
            Some(phi) => Ok(Some(self.dev.gather(phi, cells)?)),
            None => Ok(None),
        }
    }

    /// The pull of the surface tension on a melt pool at the temperature of
    /// now (step 41, stage M4).
    fn refresh_surface_pull(&mut self) -> Result<()> {
        if !self.scalars.as_ref().is_some_and(|s| s.pool_pulls()) {
            return Ok(());
        }
        let Some(t) = self.fluid_temperature()? else {
            return Ok(());
        };
        let pull = self.scalars.as_ref().map(|s| s.pool_pull(&t));
        let nc = self.disc.n_cells;
        let src = match self.surface_pull {
            Some(b) => b,
            None => *self.surface_pull.insert(Buf3 {
                x: self.dev.alloc(nc)?,
                y: self.dev.alloc(nc)?,
                z: self.dev.alloc(nc)?,
            }),
        };
        let mut x = [vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]];
        for (c, p) in pull.unwrap_or_default() {
            for (x, p) in x.iter_mut().zip(p) {
                x[c as usize] += p;
            }
        }
        for (b, x) in src.all().into_iter().zip(&x) {
            self.dev.upload(b, x)?;
        }
        Ok(())
    }

    /// The fluid temperature per cell of the flow's cells: that of its own
    /// energy equation, or in a conjugate case of the energy view's.
    pub fn fluid_temperature(&mut self) -> Result<Option<Vec<f64>>> {
        if let Some(c) = self.cht.as_deref_mut() {
            let Some(phi) = c.fe.scalars.as_ref().and_then(|s| s.energy_phi()) else {
                return Ok(None);
            };
            let full = c.fe.dev.download(phi)?;
            return Ok(Some(
                c.view.cell.iter().map(|&i| full[i as usize]).collect(),
            ));
        }
        match self.scalars.as_ref().and_then(|s| s.energy_phi()) {
            Some(phi) => Ok(Some(self.dev.download(phi)?)),
            None => Ok(None),
        }
    }

    /// The pseudo-time step of the momentum equations of a steady SIMPLEC
    /// or SIMPLE run with buoyancy (stage 7b1): `factor` × L / U_b, with
    /// U_b = √(|g| |β| ΔT L) the buoyancy velocity, which is `factor` / N
    /// with N = √(|g| |β| ΔT / L) the buoyancy frequency. The relaxation
    /// alone takes much longer steps on coarse meshes (α/(1 − α) ρ h²/μ in
    /// a fluid at rest), and the explicit buoyancy force then overshoots
    /// the internal waves of a stable stratification instead of letting
    /// them settle. None without buoyancy or with an isothermal fluid.
    pub(crate) fn buoyancy_step(&mut self) -> Option<f64> {
        let l = self.pseudo_length();
        let speed = self.buoyancy.as_ref()?.speed(l);
        (speed > 0.0 && speed.is_finite()).then_some(self.settings.pseudo_time.factor * l / speed)
    }

    /// The drag of the solid of a melting fluid (step 41, stage C2) from the
    /// current liquid fraction into the sink of the momentum rows, before a
    /// momentum solve with the time step `dt`; nothing in a case that does
    /// not melt. The drag is at most `DRAG_LIMIT`
    /// times the inertia ρ/Δt: the solid stands still with it, and the
    /// coefficients of the pressure equation stay within what multigrid
    /// takes.
    pub fn refresh_melt_drag(&mut self, dt: f64) -> Result<()> {
        let melt = match self.cht.as_deref_mut() {
            Some(c) => match c.fe.scalars.as_mut() {
                Some(s) => s.melt_drag(c.fe.dev.as_mut())?.map(|m| {
                    let ni = self.disc.n_interior;
                    MeltDrag {
                        drag: c.view.cell.iter().map(|&i| m.drag[i as usize]).collect(),
                        friction: m.friction.map(|x| {
                            let faces = &c.view.face[..ni];
                            faces.iter().map(|&i| x[i as usize]).collect()
                        }),
                    }
                }),
                None => None,
            },
            None => match self.scalars.as_mut() {
                Some(s) => s.melt_drag(self.dev.as_mut())?,
                None => None,
            },
        };
        let Some(MeltDrag { mut drag, friction }) = melt else {
            return Ok(());
        };
        if let Some(x) = friction {
            let mut mu = match &self.phys.mu_face {
                Some(m) => m.to_vec(),
                None => vec![self.phys.mu; self.disc.n_faces],
            };
            mu.iter_mut().zip(&x).for_each(|(m, x)| *m *= x);
            let target = self.dev.face_viscosity();
            self.dev.upload(target, &mu)?;
        }
        for (c, (d, v)) in drag.iter_mut().zip(&self.disc.cell_volume).enumerate() {
            let most = crate::melting::DRAG_LIMIT * self.phys.rho_at(c) / dt;
            *d = d.min(most) * v;
        }
        // The pressure in held solid is whatever closes the fluxes of its
        // cells, and D is nearly zero there. The plain Rhie–Chow flux takes
        // the mean pressure gradient of the two cells times the mean D and
        // so moves melt by the gradient inside the solid; single cells at
        // its edge then speed up without end. The D-weighted form does not
        // (with buoyancy `refresh_buoyancy` gives it the force).
        if self.buoyancy.is_none() && self.vof.is_none() && self.dev.material_bufs().body.is_none()
        {
            let nc = self.disc.n_cells;
            self.dev
                .set_body_force(&std::array::from_fn(|_| vec![0.0; nc]))?;
        }
        self.melt_rest = (0..drag.len())
            .map(|c| self.phys.rho_at(c) * self.disc.cell_volume[c].powf(2.0 / 3.0))
            .fold(f64::INFINITY, f64::min)
            * 1e-18;
        let strand = match self.cht.as_deref() {
            Some(c) => c.fe.scalars.as_ref(),
            None => self.scalars.as_ref(),
        }
        .and_then(|s| s.strand_velocity());
        if let Some(v) = strand {
            let to = match self.strand_push {
                Some(b) => b,
                None => *self.strand_push.insert(Buf3 {
                    x: self.dev.alloc(drag.len())?,
                    y: self.dev.alloc(drag.len())?,
                    z: self.dev.alloc(drag.len())?,
                }),
            };
            for (b, v) in to.all().into_iter().zip(v) {
                let push: Vec<f64> = drag.iter().map(|d| d * v).collect();
                self.dev.upload(b, &push)?;
            }
        }
        self.set_immersed(&drag)
    }

    /// Recomputes the balanced-force arrays of the buoyancy from the
    /// current temperature and uploads them (nothing without buoyancy).
    pub fn refresh_buoyancy(&mut self) -> Result<()> {
        self.refresh_surface_pull()?;
        if self.buoyancy.is_none() {
            return Ok(());
        }
        if self.vof.is_some() {
            return self.refresh_vof_forces();
        }
        // (a rank's part: the halo cells too, for the processor faces)
        let on_rank = self.disc.n_halo > 0;
        let t = if on_rank {
            self.fluid_temperature_with_halo()?
        } else {
            self.fluid_temperature()?
        };
        let mut melts = false;
        let t = match t {
            Some(mut t) => {
                // the force is that of the melt, which is never colder than
                // its solidus: cold solid is held by its drag, but its force
                // would enter the face values of the melt beside it
                let from = match self.cht.as_deref() {
                    Some(c) => (c.fe.scalars.as_ref())
                        .and_then(|s| s.melt_from())
                        .map(|d| c.view.cell.iter().map(|&i| d[i as usize]).collect()),
                    None => self.scalars.as_ref().and_then(|s| s.melt_from()),
                };
                melts = from.is_some();
                let from: Vec<f64> = from.unwrap_or_default();
                for (t, from) in t.iter_mut().zip(from) {
                    *t = t.max(from);
                }
                // the solute of the melt (stage M2) as the temperature that
                // makes the same force
                let more = match self.cht.as_deref() {
                    Some(c) => (c.fe.scalars.as_ref())
                        .and_then(|s| s.solute_expansion())
                        .map(|d| c.view.cell.iter().map(|&i| d[i as usize]).collect()),
                    None => self.scalars.as_ref().and_then(|s| s.solute_expansion()),
                };
                let more: Vec<[f64; 3]> = more.unwrap_or_default();
                let beta = self.buoyancy.as_ref().map_or(0.0, |b| b.constants.beta);
                if beta != 0.0 {
                    for (t, [a, b, from]) in t.iter_mut().zip(more) {
                        *t += (a + b * (from - *t)) / beta;
                    }
                }
                t
            }
            // no temperature: the wall rows of a deforming mesh alone
            // (on ranks also where the walls of this rank do not accelerate
            // but those of another rank do: the uploads below are collective)
            None if self.buoyancy.as_ref().is_some_and(|b| b.has_wall_rows())
                || self.walls_accelerate() =>
            {
                Vec::new()
            }
            None => return Ok(()),
        };
        let nc = self.disc.n_cells;
        let rho = self.density.as_ref().map(|d| d.rho.clone());
        let src = match self.buoyancy_source {
            Some(b) => b,
            None => {
                let b = Buf3 {
                    x: self.dev.alloc(nc)?,
                    y: self.dev.alloc(nc)?,
                    z: self.dev.alloc(nc)?,
                };
                self.buoyancy_source = Some(b);
                b
            }
        };
        // (on ranks the arrays of the wall rows exist on every rank when a
        // wall of some rank accelerates: they are gathered for the output)
        let wall_rows = self.walls_accelerate();
        let (n_all, n_faces) = (nc + self.disc.n_halo, self.disc.n_faces);
        let b = self.buoyancy.as_mut().expect("buoyancy");
        let a = if on_rank {
            // B_P of the halo cells from the ranks that own them: the own
            // values go up, the halo exchange of the upload fills the rest
            let dev = self.dev.as_mut();
            b.arrays_on_rank(&t, rho.as_deref(), None, &mut |bc| {
                halo_of_force(dev, src, nc, bc)
            })?
        } else {
            b.arrays(&t, rho.as_deref())
        };
        // the part of B_P of the walls that accelerate: pressure force,
        // with the pressure difference to the wall face
        self.phys.wall_gradient = (!b.wall_part.is_empty() || wall_rows).then(|| {
            std::sync::Arc::new(std::array::from_fn(|i| {
                if b.wall_part.is_empty() {
                    vec![0.0; n_all]
                } else {
                    b.wall_part.iter().map(|g| g[i]).collect()
                }
            }))
        });
        self.phys.wall_jump = (b.has_wall_rows() || wall_rows).then(|| {
            let mut j = vec![0.0; self.disc.n_interior];
            j.extend(b.wall_jumps(rho.as_deref()));
            j.resize(n_faces, 0.0);
            std::sync::Arc::new(j)
        });
        for (bi, v) in src.all().into_iter().zip(&a.source) {
            self.dev.upload(bi, v)?;
        }
        let vol = &self.disc.cell_volume;
        self.phys.buoyancy = Some(std::sync::Arc::new(std::array::from_fn(|i| {
            a.source[i].iter().zip(vol).map(|(s, v)| s / v).collect()
        })));
        // beside held solid the Rhie–Chow flux takes its D-weighted form
        // ([`Self::refresh_melt_drag`]), with the plain offsets
        if let (true, Some(body)) = (melts, self.phys.buoyancy.clone()) {
            self.dev.set_body_force(&body)?;
            return self.dev.set_balanced_force(&a.offset, &a.pb);
        }
        self.dev.set_balanced_force(&a.jump, &a.pb)
    }

    /// The viscosity of the mixture after the last species refresh (SF1)
    /// into the momentum equations' laminar viscosity, so that the next
    /// momentum solve depends on the solved fields only (as after a
    /// restart).
    fn upload_species_viscosity(&mut self) -> Result<()> {
        let Some(mu) = self.scalars.as_ref().and_then(|s| s.species_viscosity()) else {
            return Ok(());
        };
        let target = match self.turbulence.as_ref() {
            Some(t) => t.scalar_coupling(self.dev.as_ref()).mu,
            None => self.dev.face_viscosity(),
        };
        self.dev.upload(target, &mu)?;
        self.phys.mu_face = Some(std::sync::Arc::new(mu));
        Ok(())
    }

    /// The scalars of two fluids move with the fluxes that moved α
    /// ([`crate::vof::Vof::m_moved`]), the temperature among them unless a
    /// phase boils or freezes ([`crate::vof::Vof::keeps_heat`]).
    pub(crate) fn vof_carries_scalars(&self) -> bool {
        self.vof.as_deref().is_some_and(|v| {
            (self.scalars.as_ref()).is_some_and(|s| !s.has_energy() || v.keeps_heat())
        })
    }

    /// The scalar solves with the turbulent coupling `coupling` (that of
    /// the flow's own turbulence model, or, in the energy view of a
    /// conjugate case, the fluid view's mapped onto the full mesh).
    pub(crate) fn solve_scalar_fields(
        &mut self,
        step: Option<crate::scalar::StepTime>,
        res: &mut Residuals,
        coupling: Option<crate::scalar::TurbCoupling>,
    ) -> Result<()> {
        if self.scalars.is_none() {
            return Ok(());
        }
        let (t, setups) = (Instant::now(), self.multigrid_seconds());
        let cells = &self.disc.cell_centroid;
        let xs: Vec<[f64; 3]> = if step.is_some() {
            (0..self.disc.n_cells)
                .map(|c| [cells.x[c], cells.y[c], cells.z[c]])
                .collect()
        } else {
            Vec::new()
        };
        let flows = self.periodic_mass_flow()?;
        let moved = match (self.vof.as_deref(), step) {
            (Some(v), Some(_)) if self.vof_carries_scalars() => v.m_moved,
            _ => None,
        };
        let conv = match moved {
            Some(b) => b,
            None => self.convecting_flux()?,
        };
        // the all-speed form (step 33): the source of the total energy
        if let Some((q, shock, capacity)) = self.total_energy_source(conv)?
            && let Some(sc) = self.scalars.as_mut()
        {
            sc.set_total_energy(Some(q));
            sc.set_shock_faces(shock);
            sc.set_capacity_ratio(capacity);
        }
        // the species rows store ρY conservatively with a variable
        // density (stage AS7, the low-Mach forms since stage AS8c)
        if self.density.is_some() {
            let r = self.species_storage_rates();
            if let Some(sc) = self.scalars.as_mut() {
                sc.set_species_storage(r);
            }
        }
        // the mass fractions' part of the shock flux (stage AS7)
        if self.compressible.is_some() {
            let k = self.compressible_shock_mass();
            if let Some(sc) = self.scalars.as_mut() {
                sc.set_shock_mass(k);
            }
        }
        // the moist porous matrices: their rates at the iterate
        crate::moisture::prepare(self, step)?;
        // the species and scalars the volume sources put in (BFB-4a)
        crate::sources::prepare(self)?;
        // the friction heat of a melt beside a gas (step 41)
        if (self.scalars.as_ref()).is_some_and(|s| s.energy_heats_viscously()) {
            let heat = crate::rheology::friction_heat(self)?;
            if let Some(sc) = self.scalars.as_mut() {
                sc.set_friction(heat);
            }
            let heat = crate::slip::friction_heat(self)?;
            if let Some(sc) = self.scalars.as_mut() {
                sc.set_slip_heat(heat);
            }
        }
        let les_wall = self
            .les
            .as_ref()
            .map(|l| l.wall_heat_faces())
            .unwrap_or_default();
        let Some(sc) = self.scalars.as_mut() else {
            return Ok(());
        };
        // the thermal wall model of wall-modelled LES (step 37)
        sc.set_les_wall(les_wall);
        let link = crate::scalar::EnergyLink {
            grad_u: self.f.grad_u,
            mu_face: self.dev.face_viscosity(),
            law: self.rheology.is_some(),
        };
        res.scalars = sc.solve(
            self.dev.as_mut(),
            conv,
            &flows,
            step,
            &xs,
            coupling,
            Some(link),
        )?;
        // μ(T) of the energy equation: the host copy of the output (forces,
        // y⁺) follows the device's
        if let Some(mu) = sc.energy_viscosity() {
            self.phys.mu_face = Some(std::sync::Arc::new(mu.to_vec()));
        }
        self.upload_species_viscosity()?;
        crate::moisture::finish(self, step)?;
        self.dev.sync()?;
        self.timings.scalars += self.setups_since(setups, t);
        if !res.finite() {
            self.diverged = Some(res.clone());
            return Err(crate::diag::err(crate::diag::Diagnostic::new(
                crate::diag::RUN_DIVERGED,
                format!(
                    "the solution diverged in outer iteration {}: scalar residuals {:?}",
                    self.iteration, res.scalars.residual
                ),
            )));
        }
        Ok(())
    }
}

/// Mass flux (kg/s) out of the domain through the boundary faces that fix
/// the flux with the prescribed velocity `ub`, without the convective
/// outlets (in face order).
fn fixed_outflow(
    disc: &Discretisation,
    bc: &BoundaryArrays,
    ub: &[Vec<f64>; 3],
    phys: &Physics,
) -> f64 {
    let ni = disc.n_interior;
    let mut q = 0.0;
    for (fb, (&kind, &rule)) in bc.flux_kind.iter().zip(&bc.ub_rule).enumerate() {
        if kind == k::FLUX_FIXED && rule == k::UB_FIXED {
            let f = fb + ni;
            q += phys.rho_face_at(f)
                * (ub[0][fb] * disc.face_area.x[f]
                    + ub[1][fb] * disc.face_area.y[f]
                    + ub[2][fb] * disc.face_area.z[f]);
        }
    }
    q
}

/// Cell velocities from face mass fluxes, u_P = Σ_f ±ṁ_f (x_f − x_P)/(ρ V_P):
/// exact for a uniform velocity, since Σ_f (x_f − x_P) S_fᵀ = V_P I for a
/// closed cell (the start of D52).
fn velocity_of_fluxes(mesh: &Mesh, geo: &Geometry, m: &[f64], phys: &Physics, nc: usize) -> Soa3 {
    // per cell over its face list, which is in global face order (a
    // periodic face is listed by its owner only: its partner closes the
    // cell across, D29), so that the sums are those of one rank on a
    // rank's part (MPI step W5)
    let mut u = Soa3::zeros(nc);
    for c in 0..nc {
        let xp = geo.cell_centroid[c];
        let (lo, hi) = (mesh.cell_ptr[c] as usize, mesh.cell_ptr[c + 1] as usize);
        for &e in &mesh.cell_faces[lo..hi] {
            let (fi, is_nb) = foehncraft_kernels::unpack_face(e);
            let s = if is_nb { -1.0 } else { 1.0 };
            let (xf, mf) = (geo.face_centroid[fi], m[fi]);
            u.x[c] += s * mf * (xf[0] - xp[0]);
            u.y[c] += s * mf * (xf[1] - xp[1]);
            u.z[c] += s * mf * (xf[2] - xp[2]);
        }
    }
    for c in 0..nc {
        let r = 1.0 / (phys.rho_at(c) * geo.cell_volume[c]);
        u.x[c] *= r;
        u.y[c] *= r;
        u.z[c] *= r;
    }
    u
}

/// Passes of the non-orthogonal correction of the potential-flow start
/// (D52) after the first solve.
const POTENTIAL_NONORTH_PASSES: usize = 4;

#[cfg(test)]
mod convection_blend {
    //! The mesh-quality field of the per-face convection blend (D174).
    use super::*;
    use foehncraft_fv::problem::{Boundary, Problem};
    use foehncraft_mesh::generate::{BoxSpec, Kind};

    /// A box of perturbed tetrahedra (faces of every quality).
    fn tets() -> Discretisation {
        let spec = BoxSpec {
            kind: Kind::Tet,
            upper: [1.0, 1.0, 1.0],
            cells: [5, 5, 5],
            perturb: 0.25,
            seed: 7,
            ..Default::default()
        };
        let m = spec.generate().unwrap();
        let g = Geometry::compute(&m);
        let mut prob = Problem::default();
        for p in &m.boundaries {
            prob.boundary
                .insert(p.name.clone(), Boundary::zero_gradient());
        }
        Discretisation::new(&m, &g, &prob).unwrap()
    }

    fn central(blending: Blending) -> MomentumSettings {
        MomentumSettings {
            scheme: Scheme::Central,
            central_blending: 0.8,
            blending,
            blending_upwind: 0.5,
            blending_skewness: [0.1, 0.3],
            blending_non_orthogonality: [15.0, 40.0],
            ..Default::default()
        }
    }

    #[test]
    fn the_mesh_quality_field_follows_the_two_ramps() {
        let d = tets();
        let m = central(Blending::MeshQuality);
        let c = quality_central(&d, &m);
        let skew = face_skewness(&d);
        let angle = face_non_orthogonality(&d);
        assert_eq!(c.len(), d.n_faces);
        let ramp = |q: f64, [a, b]: [f64; 2]| ((q - a) / (b - a)).clamp(0.0, 1.0);
        let (mut good, mut full, mut part) = (0, 0, 0);
        for f in 0..d.n_interior {
            let r = ramp(skew[f], m.blending_skewness)
                .max(ramp(angle[f], m.blending_non_orthogonality));
            assert!((c[f] - 0.8 * (1.0 - 0.5 * r)).abs() < 1e-15);
            assert!((0.4..=0.8).contains(&c[f]));
            match r {
                0.0 => good += 1,
                1.0 => full += 1,
                _ => part += 1,
            }
        }
        // the perturbed tetrahedra have faces of all three kinds
        assert!(good > 0 && full > 0 && part > 0, "{good} {full} {part}");
        // boundary faces keep the single fraction
        assert!(c[d.n_interior..].iter().all(|&x| x == 0.8));
    }

    #[test]
    fn hexahedra_keep_the_full_central_fraction() {
        let spec = BoxSpec {
            cells: [4, 3, 2],
            ..Default::default()
        };
        let m = spec.generate().unwrap();
        let g = Geometry::compute(&m);
        let mut prob = Problem::default();
        for p in &m.boundaries {
            prob.boundary
                .insert(p.name.clone(), Boundary::zero_gradient());
        }
        let d = Discretisation::new(&m, &g, &prob).unwrap();
        let c = quality_central(&d, &central(Blending::MeshQuality));
        assert!(c.iter().all(|&x| x == 0.8));
        assert!(face_non_orthogonality(&d).iter().all(|&a| a < 1e-6));
    }

    #[test]
    fn the_report_names_the_mode_and_counts_the_faces() {
        let d = tets();
        assert!(blend_report(&d, &central(Blending::Constant)).is_none());
        let text = blend_report(&d, &central(Blending::MeshQualityWiggle)).unwrap();
        assert!(
            text.contains("mesh-quality-wiggle") && text.contains("interior faces"),
            "{text}"
        );
        assert!(text.contains("wiggle sensor"), "{text}");
        let text = blend_report(&d, &central(Blending::Wiggle)).unwrap();
        assert!(!text.contains("interior faces"), "{text}");
    }

    #[test]
    fn the_settings_refuse_blends_without_the_central_scheme() {
        let mut s = Settings::default();
        s.momentum.blending = Blending::Wiggle;
        assert!(s.validate(true).is_err());
        s.momentum.scheme = Scheme::Central;
        assert!(s.validate(true).is_ok());
        s.momentum.blending_skewness = [0.5, 0.2];
        assert!(s.validate(true).is_err());
        s.momentum.blending_skewness = [0.2, 0.5];
        s.momentum.blending_upwind = 1.5;
        assert!(s.validate(true).is_err());
        // the remediation gives the kinetic-energy-preserving convection the
        // Gauss pressure gradient on any mesh, unless it is off
        // with skewed faces; hexahedra (no skewness) keep least squares
        s.momentum.kinetic_energy_preserving = true;
        let (r, changes) = s.remedied(0.2);
        assert_eq!(r.pressure_gradient, PressureGradient::Gauss);
        assert_eq!(changes, [KEP_GAUSS]);
        assert!(s.remedied(0.0).1.is_empty());
        s.remediation = Remediation::Off;
        assert_eq!(
            s.remedied(0.2).0.pressure_gradient,
            PressureGradient::LeastSquares
        );
        s.remediation = Remediation::Auto;
        s.momentum.kinetic_energy_preserving = false;
        assert!(s.remedied(0.2).1.is_empty());
        // kinetic-energy-preserving with a constant blend below 1 is allowed
        s.momentum.blending_upwind = 0.2;
        s.momentum.kinetic_energy_preserving = true;
        s.momentum.central_blending = 0.9;
        assert!(s.validate(true).is_ok());
    }
}
