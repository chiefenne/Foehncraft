//! The motion bundle of a moving mesh (engine stage EN0, L55): the reader
//! of the format `koflcraft.motion-bundle`, versions 0.2 to 0.4.
//!
//! All motion in an engine is prescribed and periodic, so the mesher
//! (KoflCraft) makes the whole mesh history of a cycle before the run and
//! hands it over as a directory of files; the solver replays it. No source
//! is shared between the two programs: this reader is written from the
//! format description alone.
//!
//! ```text
//! <bundle>/
//!   motion.json          the index: parameter, bodies with their motion
//!                        laws, epochs, events, certificate, expected values,
//!                        digests
//!   epoch_000.vtkhdf     one mesh per epoch (blocked VTKHDF, layout 1) with
//!                        one weight per node and body under PointData
//!   transfer_000.h5      one hand-over per event (read from stage EN1 on)
//!   mesh-evidence.json   the mesher's evidence (not read by the solver)
//! ```
//!
//! # The motion rule
//!
//! A node with the rest position x₀ (its place in the epoch file) and the
//! weights w_b stands at
//!
//! ```text
//! x(θ) = x₀ + Σ_b w_b · (s_b(θ) − s_b(θ_rest)) · a_b
//! ```
//!
//! with s_b the scalar displacement of body b along its unit axis a_b from
//! its motion law, θ the cycle parameter (the crank angle in degrees) and
//! θ_rest the angle at which the epoch mesh is stored. The solver forms
//! d_b = (s_b(θ) − s_b(θ_rest)) · a_b once per step ([`Bundle::displacements`])
//! and the device adds w_b · d_b body by body, in the order of `bodies`
//! (`foehncraft_kernels::motion::move_node`), so the CPU and the GPU give
//! the same bits (D31). The laws are evaluated with the elementary
//! functions of `foehncraft_core::math`, the same on every platform
//! (D93 (6)).
//!
//! # The kinds of patches
//!
//! Every boundary of an epoch mesh is in exactly one of these lists, and the
//! weights of its nodes are checked against it when the mesh is read
//! ([`Bundle::check_weights`]):
//!
//! | Listed in | Nodes | Wall velocity |
//! |---|---|---|
//! | `bodies[b].patches` | move with body b: w_b = 1 exactly, every other weight 0 | of body b |
//! | `bodies[b].sliding_patches` | slide inside the surface (a valve stem) | of body b |
//! | `sliding_patches` | slide inside a surface at rest (a liner) | zero |
//! | `fixed_patches` | stay: every weight 0 exactly | zero, or the boundary condition |
//! | `seals[s].patches` | any weights: they move with the gap they close | zero |
//!
//! The patches of a seal are on the meshes of the epochs in which the seal
//! is closed, and only there; every other patch is on every mesh.
//!
//! # Seals and regions (0.4, engine stage EN2)
//!
//! A closed valve is an epoch whose mesh has no face between the two sides
//! of the seat: the cells in the last gap are cut from each other along the
//! seat line, and the cut faces are the wall patches of a *seal*
//! (`seals[]`). `epochs[].closed_seals` names the seals that are closed in
//! an epoch, `events[].seals_closed` and `seals_opened` those an event
//! changes. A *region* (`regions[]`) is the connected part of the mesh that
//! holds a named patch (the cylinder: the one with the piston); an event
//! that parts or joins two of them names the pair in `regions_split` or
//! `regions_joined`. What follows for the solution is in [`crate::seals`].
//!
//! # What this reader takes, and what it refuses
//!
//! The epochs with node motion by weights, the quality certificate and the
//! expected values for the replay ([`crate::replay`]). The events are read
//! and checked against the epochs, and their transfer files
//! ([`Transfer`], format `koflcraft.motion-transfer`) carry the solution
//! from the mesh of one epoch to the next ([`crate::handover`]); the replay
//! moves every epoch on its own and holds the transfer files against the
//! meshes. The versions differ in little: from 0.3 on a pair volume of a
//! transfer can be negative (a tangled cell of a moved mesh), from 0.4 on
//! there are seals and regions. A bundle with `knots`, with seals under an
//! older version, with another version or without a certificate is refused
//! (MOV005), never read in part. Every file is checked against its BLAKE3
//! digest before it is used (MOV006).

// `!(x > 0.0)` is deliberate: a number that is none is refused too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_core::math;
use foehncraft_mesh::Mesh;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// The format name of `motion.json`.
pub const FORMAT: &str = "koflcraft.motion-bundle";
/// The major version this reader reads.
pub const MAJOR: u32 = 0;
/// The minor versions of [`MAJOR`] this reader knows. Major 0 promises
/// nothing between minor versions, so every other one is refused.
pub const MINORS: [u32; 3] = [2, 3, 4];
/// The first minor version with seals and regions.
pub const SEALS_FROM: u32 = 4;
/// The format version of the transfer files in a bundle of `bundle`'s
/// version. They have a version of their own (`koflcraft.motion-transfer`),
/// which 0.4 of the bundle did not change: its transfer files say 0.3.
pub fn transfer_version(bundle: &str) -> &str {
    if bundle == "0.2" { bundle } else { "0.3" }
}
/// The name of the index file in a bundle directory.
pub const INDEX: &str = "motion.json";

/// Relative tolerance of the `check` values of a motion law (of the
/// largest |s|): two programs need not agree bitwise on a cosine.
pub const CHECK_TOLERANCE: f64 = 1e-12;

/// Tolerance of the angles of the index against each other (degrees): the
/// start of an epoch against the end of the one before, an event against
/// the end of its epoch (section 7 of the format).
pub const ANGLE_TOLERANCE: f64 = 1e-9;

/// `parameter` of the index: the cycle parameter θ.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Parameter {
    /// Name (`crank_angle`).
    pub name: String,
    /// Unit: `deg`.
    pub unit: String,
    /// Period of the motion in the unit (720 for a four-stroke cycle).
    pub period: f64,
}

/// How a `table` law is interpolated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Interpolation {
    /// Periodic piecewise linear.
    #[default]
    Linear,
    /// The periodic cubic spline with two continuous derivatives through
    /// the knots.
    CubicPeriodic,
    /// A cubic Hermite curve per interval with the slopes of Fritsch and
    /// Butland (1984): one continuous derivative, never outside the range
    /// of two neighbouring values, so a lift table with a flat part stays
    /// flat.
    MonotoneCubic,
}

/// A motion law: the scalar displacement s(θ) of a body along its axis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Law {
    /// The piston of a crank and connecting rod. With r = stroke/2, the rod
    /// length L, the pin offset e and φ = θ − tdc:
    /// s = −[r + √(L² − e²) − r cos φ − √(L² − (r sin φ − e)²)]: 0 at top
    /// dead centre and −stroke at bottom dead centre for e = 0 (the axis
    /// points from the piston to the head).
    CrankSlider {
        /// Stroke (m).
        stroke: f64,
        /// Length of the connecting rod (m).
        rod: f64,
        /// Offset of the piston pin (m).
        #[serde(default)]
        pin_offset: f64,
        /// θ of top dead centre.
        #[serde(default)]
        tdc: f64,
    },
    /// A table of s over θ (a valve lift curve), periodic.
    Table {
        /// θ of the knots, rising, inside one period.
        theta: Vec<f64>,
        /// s at the knots (m).
        s: Vec<f64>,
        /// Interpolation between the knots.
        #[serde(default)]
        interpolation: Interpolation,
    },
    /// s = −amplitude/2 · (1 − cos(2π (θ − phase)/period)), for tests.
    Harmonic {
        /// Peak-to-peak amplitude (m).
        amplitude: f64,
        /// θ of s = 0.
        #[serde(default)]
        phase: f64,
    },
}

/// Values of s the mesher wrote for the reader to check its own law
/// against.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct LawCheck {
    /// θ.
    pub theta: Vec<f64>,
    /// s(θ) of the mesher (m).
    pub s: Vec<f64>,
}

/// A moving body: its wall patches, its axis and its motion law.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Body {
    /// Name.
    pub name: String,
    /// The boundaries of the body whose nodes move with it.
    #[serde(default)]
    pub patches: Vec<String>,
    /// The boundaries of the body whose nodes slide inside the surface (a
    /// valve stem): the wall has the velocity of the body, whatever its
    /// nodes do.
    #[serde(default)]
    pub sliding_patches: Vec<String>,
    /// Unit vector of the motion.
    pub axis: [f64; 3],
    /// The motion law.
    pub motion: Law,
    /// Check values of the law.
    #[serde(default)]
    pub check: LawCheck,
    /// Keys this reader does not know (kept for the notes).
    #[serde(flatten)]
    pub extra: BTreeMap<String, serde_json::Value>,
}

/// An epoch: one mesh topology and the range of θ it serves.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Epoch {
    /// Number of the epoch.
    pub index: usize,
    /// Mesh file, relative to the bundle directory.
    pub mesh: PathBuf,
    /// θ at which the mesh is stored.
    pub rest: f64,
    /// The solver uses the epoch for `start` ≤ θ < `end`.
    pub start: f64,
    /// End of the range.
    pub end: f64,
    /// Start of the range the mesh is certified for: before `start`, so
    /// that the mesh also exists at the old time levels after an event.
    pub valid_from: f64,
    /// End of the certified range (not before `end`).
    pub valid_to: f64,
    /// Number of cells of the mesh, when the mesher wrote it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells: Option<u64>,
    /// Number of points of the mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points: Option<u64>,
    /// Body name → name of its weight array under `PointData`.
    pub weights: BTreeMap<String, String>,
    /// The seals that are closed in this epoch, by name (0.4).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub closed_seals: Vec<String>,
    /// Keys this reader does not know (`knots` is refused).
    #[serde(flatten)]
    pub extra: BTreeMap<String, serde_json::Value>,
}

/// The limits of the quality certificate.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Limits {
    /// Smallest allowed ratio of a cell volume to its volume at rest.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_volume_ratio: Option<f64>,
    /// Largest allowed non-orthogonality (degrees).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_non_orthogonality_deg: Option<f64>,
    /// Largest allowed aspect ratio.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_aspect_ratio: Option<f64>,
    /// Largest allowed distance of a boundary node from its boundary (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_boundary_deviation: Option<f64>,
    /// Bound of the closure measures of the transfer files (stage EN1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub closure: Option<f64>,
}

/// The certificate rows of one epoch: one number per checked angle.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct EpochCertificate {
    /// Number of the epoch.
    pub index: usize,
    /// The checked angles.
    pub theta: Vec<f64>,
    /// The sum of the cell volumes (m³).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub domain_volume: Vec<f64>,
    /// Smallest cell volume over the volume of the same cell at rest.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub min_volume_ratio: Vec<f64>,
    /// Largest angle between the area vector of an interior face and the
    /// line between the centroids of its two cells (degrees).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub max_non_orthogonality_deg: Vec<f64>,
    /// Largest ratio, over the cells, of the longest to the shortest
    /// distance from the cell centroid to the centroids of its faces.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub max_aspect_ratio: Vec<f64>,
    /// Smallest distance between a node that moves with a body and a node
    /// of a fixed patch or of another body (m); `None` (`null` in the
    /// file) at an angle where the mesh has no such pair of nodes.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub min_clearance: Vec<Option<f64>>,
    /// Largest distance of a boundary node from its boundary (m).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub max_boundary_deviation: Vec<f64>,
}

/// The quality certificate of the mesher: what it measured when it moved
/// every epoch through its range without flow.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Certificate {
    /// The limits the bundle was built to.
    #[serde(default)]
    pub limits: Limits,
    /// One entry per epoch.
    pub epochs: Vec<EpochCertificate>,
}

/// Values over θ that the replay of the solver must reproduce.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct ExpectedSeries {
    /// θ.
    pub theta: Vec<f64>,
    /// The epoch each value was taken on.
    pub epoch: Vec<usize>,
    /// The value at each θ.
    pub value: Vec<f64>,
    /// Relative tolerance (default 1e-12).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerance: Option<f64>,
}

/// `expected` of the index.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Expected {
    /// The volume of the whole mesh (m³), from the moved nodes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub domain_volume: Option<ExpectedSeries>,
    /// Sets this reader does not know.
    #[serde(flatten)]
    pub extra: BTreeMap<String, serde_json::Value>,
}

/// An event: the change from one epoch mesh to the next at an angle.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Event {
    /// Number of the event.
    pub index: usize,
    /// The angle of the change.
    pub theta: f64,
    /// The epoch the solver leaves.
    pub from: usize,
    /// The epoch it enters.
    pub to: usize,
    /// How the overlaps were found (`layers`).
    #[serde(default)]
    pub kind: String,
    /// The transfer file, relative to the bundle directory.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub transfer: Option<PathBuf>,
    /// The seals the event opens: closed in `from`, not in `to` (0.4).
    #[serde(default)]
    pub seals_opened: Vec<String>,
    /// The seals it closes: closed in `to`, not in `from` (0.4).
    #[serde(default)]
    pub seals_closed: Vec<String>,
    /// The pairs of regions that are apart before the event and one region
    /// after it (0.4).
    #[serde(default)]
    pub regions_joined: Vec<[String; 2]>,
    /// The pairs of regions that are one region before the event and apart
    /// after it (0.4).
    #[serde(default)]
    pub regions_split: Vec<[String; 2]>,
    /// The other keys (`cells`, `closure`): kept, read from stage EN1 on.
    #[serde(flatten)]
    pub extra: BTreeMap<String, serde_json::Value>,
}

impl Event {
    /// Whether the event closes or opens a seal.
    pub fn changes_seals(&self) -> bool {
        !self.seals_closed.is_empty() || !self.seals_opened.is_empty()
    }
}

/// A seal (0.4): the two sides of a cut through the last gap of a valve.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Seal {
    /// Name.
    pub name: String,
    /// The body that seats (for people; its law is that of `bodies`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
    /// The wall patches of the cut, on the meshes of the epochs in which
    /// the seal is closed.
    pub patches: Vec<String>,
}

/// A region (0.4): the connected part of a mesh that holds a patch.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Region {
    /// Name (`cylinder`).
    pub name: String,
    /// A patch that is on every epoch mesh and lies in this region.
    pub patch: String,
}

/// A file of the bundle with its digest.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FileEntry {
    /// Path relative to the bundle directory.
    pub path: PathBuf,
    /// BLAKE3 of the whole file (lower-case hex).
    pub blake3: String,
}

/// `motion.json`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Index {
    /// [`FORMAT`].
    pub format: String,
    /// `major.minor`.
    pub format_version: String,
    /// The program that wrote the bundle.
    #[serde(default)]
    pub generator: serde_json::Value,
    /// The cycle parameter.
    pub parameter: Parameter,
    /// The moving bodies; their order is the order of the sum of the
    /// motion rule.
    pub bodies: Vec<Body>,
    /// Walls whose nodes move inside the wall surface (a cylinder liner).
    #[serde(default)]
    pub sliding_patches: Vec<String>,
    /// Walls whose nodes do not move.
    #[serde(default)]
    pub fixed_patches: Vec<String>,
    /// The seals (0.4); empty without a valve that closes.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub seals: Vec<Seal>,
    /// The regions the seals part (0.4).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub regions: Vec<Region>,
    /// The epochs.
    pub epochs: Vec<Epoch>,
    /// The events between the epochs, in the order of the cycle; empty
    /// with one epoch.
    #[serde(default)]
    pub events: Vec<Event>,
    /// The quality certificate; a bundle without it is refused.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub certificate: Option<Certificate>,
    /// Values the replay must reproduce.
    #[serde(default)]
    pub expected: Expected,
    /// The files with their digests.
    #[serde(default)]
    pub files: Vec<FileEntry>,
    /// What the bundle does not hold, in the mesher's words.
    #[serde(default)]
    pub limitations: Vec<String>,
    /// Keys this reader does not know (`knots` is refused).
    #[serde(flatten)]
    pub extra: BTreeMap<String, serde_json::Value>,
}

fn format_error(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::MOTION_BUNDLE_FORMAT, msg).key("mesh_motion.bundle"))
}

fn file_error(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::MOTION_BUNDLE_FILES, msg).key("mesh_motion.bundle"))
}

/// A motion law prepared for evaluation.
#[derive(Debug, Clone)]
pub struct Motion {
    law: Law,
    period: f64,
    /// Per knot of a table: the second derivatives of the periodic spline,
    /// or the slopes of the monotone cubic.
    knot: Vec<f64>,
}

impl Motion {
    /// Checks the numbers of `law` for the period `period` (in degrees)
    /// and prepares it; `body` names it in messages.
    pub fn new(law: &Law, period: f64, body: &str) -> Result<Self> {
        let bad = |msg: String| format_error(format!("body `{body}`: {msg}"));
        let mut knot = Vec::new();
        let mut law = law.clone();
        match &mut law {
            Law::CrankSlider {
                stroke,
                rod,
                pin_offset,
                tdc,
            } => {
                if !(stroke.is_finite() && *stroke > 0.0) {
                    return Err(bad(format!(
                        "crank_slider: stroke = {stroke} is not a positive length"
                    )));
                }
                if !(pin_offset.is_finite() && tdc.is_finite() && rod.is_finite()) {
                    return Err(bad(
                        "crank_slider: rod, pin_offset and tdc must be numbers".into()
                    ));
                }
                if *rod <= 0.5 * *stroke + pin_offset.abs() {
                    return Err(bad(format!(
                        "crank_slider: the rod of {rod} m is not longer than the crank radius \
                         {} m plus the pin offset {} m, so the piston cannot turn over",
                        0.5 * *stroke,
                        pin_offset.abs()
                    )));
                }
                let turns = period / 360.0;
                if (turns - math::round(turns)).abs() > 1e-12 || turns < 0.5 {
                    return Err(bad(format!(
                        "crank_slider: the period of {period} degrees is not a whole number of \
                         crank turns"
                    )));
                }
            }
            Law::Harmonic { amplitude, phase } => {
                if !(amplitude.is_finite() && phase.is_finite()) {
                    return Err(bad("harmonic: amplitude and phase must be numbers".into()));
                }
            }
            Law::Table {
                theta,
                s,
                interpolation,
            } => {
                if theta.len() != s.len() {
                    return Err(bad(format!(
                        "table: {} angles and {} values",
                        theta.len(),
                        s.len()
                    )));
                }
                if theta.iter().chain(s.iter()).any(|v| !v.is_finite()) {
                    return Err(bad("table: an angle or a value is not a number".into()));
                }
                if let Some(i) = (1..theta.len()).find(|&i| theta[i] <= theta[i - 1]) {
                    return Err(bad(format!(
                        "table: the angles do not rise at entry {i} ({} after {})",
                        theta[i],
                        theta[i - 1]
                    )));
                }
                // a table that repeats its first point one period later
                if theta.len() >= 2 {
                    let n = theta.len();
                    let span = theta[n - 1] - theta[0];
                    if span > period * (1.0 + 1e-12) {
                        return Err(bad(format!(
                            "table: the angles span {span}, more than the period {period}"
                        )));
                    }
                    if (span - period).abs() <= 1e-12 * period {
                        let tol = 1e-12 * s.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                        if (s[n - 1] - s[0]).abs() > tol {
                            return Err(bad(format!(
                                "table: the last point repeats the first one period later but \
                                 has another value ({} against {}): the law is not periodic",
                                s[n - 1],
                                s[0]
                            )));
                        }
                        theta.pop();
                        s.pop();
                    }
                }
                let need = match interpolation {
                    Interpolation::Linear => 2,
                    Interpolation::CubicPeriodic | Interpolation::MonotoneCubic => 3,
                };
                if theta.len() < need {
                    return Err(bad(format!(
                        "table: {} knots, the interpolation needs at least {need}",
                        theta.len()
                    )));
                }
                match interpolation {
                    Interpolation::Linear => {}
                    Interpolation::CubicPeriodic => knot = periodic_spline(theta, s, period),
                    Interpolation::MonotoneCubic => knot = monotone_slopes(theta, s, period),
                }
            }
        }
        Ok(Self { law, period, knot })
    }

    /// The displacement s(θ) (m).
    pub fn s(&self, theta: f64) -> f64 {
        match &self.law {
            Law::CrankSlider {
                stroke,
                rod,
                pin_offset,
                tdc,
            } => {
                // one turn of the crank holds the law: reduce θ first, so
                // that many cycles lose no digits in the cosine
                let phi = wrap(theta - tdc, 0.0, 360.0) * (core::f64::consts::PI / 180.0);
                let r = 0.5 * stroke;
                let (l, e) = (*rod, *pin_offset);
                let x = r * math::sin(phi) - e;
                // Grouped so that both terms vanish exactly at top dead centre
                // of a crank without pin offset: the bundle's start position
                // is then the rest mesh to the last bit.
                0.0 - (r * (1.0 - math::cos(phi))
                    + (math::sqrt(l * l - e * e) - math::sqrt(l * l - x * x)))
            }
            Law::Harmonic { amplitude, phase } => {
                let x = wrap(theta - phase, 0.0, self.period) / self.period;
                -0.5 * amplitude * (1.0 - math::cos(2.0 * core::f64::consts::PI * x))
            }
            Law::Table {
                theta: knots,
                s,
                interpolation,
            } => {
                let n = knots.len();
                let t = wrap(theta, knots[0], self.period);
                // the interval [knot i, knot i + 1) that holds t; the last
                // one ends at the first knot of the next period
                let i = match knots.binary_search_by(|k| k.total_cmp(&t)) {
                    Ok(i) => i,
                    Err(0) => 0,
                    Err(i) => i - 1,
                };
                let j = if i + 1 == n { 0 } else { i + 1 };
                let t1 = if j == 0 {
                    knots[0] + self.period
                } else {
                    knots[j]
                };
                let h = t1 - knots[i];
                let (a, b) = ((t1 - t) / h, (t - knots[i]) / h);
                match interpolation {
                    Interpolation::Linear => a * s[i] + b * s[j],
                    Interpolation::CubicPeriodic => {
                        let m = &self.knot;
                        a * s[i]
                            + b * s[j]
                            + ((a * a * a - a) * m[i] + (b * b * b - b) * m[j]) * (h * h) / 6.0
                    }
                    Interpolation::MonotoneCubic => {
                        // The Hermite cubic from the nearer knot, as the
                        // mesher evaluates it (format page, section 5,
                        // "Rounding"): a flat part of the table is flat to
                        // the last bit, so a lift of exactly 0 stays
                        // exactly 0, and the start of an interval is its
                        // knot value. The sum of the four basis functions
                        // times the values misses a flat value by a
                        // rounding step here and there.
                        let m = &self.knot;
                        let bump = |x: f64| x * x * (3.0 - 2.0 * x);
                        let (t, u) = (b, 1.0 - b);
                        let d = s[j] - s[i];
                        let value = if t <= 0.5 {
                            s[i] + d * bump(t)
                        } else {
                            s[j] - d * bump(u)
                        };
                        value + h * t * u * (m[i] * u - m[j] * t)
                    }
                }
            }
        }
    }

    /// The derivative ds/dθ of the law at `theta` (m per degree): the
    /// velocity of the body is this times dθ/dt. At a kink of a linear
    /// table it is the slope of the interval that starts there.
    pub fn rate(&self, theta: f64) -> f64 {
        match &self.law {
            Law::CrankSlider {
                stroke,
                rod,
                pin_offset,
                tdc,
            } => {
                let k = core::f64::consts::PI / 180.0;
                let phi = wrap(theta - tdc, 0.0, 360.0) * k;
                let r = 0.5 * stroke;
                let (l, e) = (*rod, *pin_offset);
                let (sin, cos) = (math::sin(phi), math::cos(phi));
                let x = r * sin - e;
                -(r * sin + x * r * cos / math::sqrt(l * l - x * x)) * k
            }
            Law::Harmonic { amplitude, phase } => {
                let w = 2.0 * core::f64::consts::PI / self.period;
                let x = wrap(theta - phase, 0.0, self.period);
                -0.5 * amplitude * math::sin(w * x) * w
            }
            Law::Table {
                theta: knots,
                s,
                interpolation,
            } => {
                let n = knots.len();
                let t = wrap(theta, knots[0], self.period);
                let i = match knots.binary_search_by(|k| k.total_cmp(&t)) {
                    Ok(i) => i,
                    Err(0) => 0,
                    Err(i) => i - 1,
                };
                let j = if i + 1 == n { 0 } else { i + 1 };
                let t1 = if j == 0 {
                    knots[0] + self.period
                } else {
                    knots[j]
                };
                let h = t1 - knots[i];
                let (a, b) = ((t1 - t) / h, (t - knots[i]) / h);
                let secant = (s[j] - s[i]) / h;
                match interpolation {
                    Interpolation::Linear => secant,
                    Interpolation::CubicPeriodic => {
                        let m = &self.knot;
                        secant + ((3.0 * b * b - 1.0) * m[j] - (3.0 * a * a - 1.0) * m[i]) * h / 6.0
                    }
                    Interpolation::MonotoneCubic => {
                        let m = &self.knot;
                        let t2 = b * b;
                        6.0 * (b - t2) * secant
                            + (3.0 * t2 - 4.0 * b + 1.0) * m[i]
                            + (3.0 * t2 - 2.0 * b) * m[j]
                    }
                }
            }
        }
    }

    /// A length that says how large the law's displacements are, for the
    /// tolerance of its check values (m).
    fn scale(&self) -> f64 {
        match &self.law {
            Law::CrankSlider { stroke, .. } => stroke.abs(),
            Law::Harmonic { amplitude, .. } => amplitude.abs(),
            Law::Table { s, .. } => s.iter().fold(0.0_f64, |m, v| m.max(v.abs())),
        }
    }
}

/// `x` moved by whole periods into [`from`, `from + period`).
fn wrap(x: f64, from: f64, period: f64) -> f64 {
    let y = x - period * math::floor((x - from) / period);
    // the rounding of the product can leave y one ulp outside
    if y < from {
        y + period
    } else if y >= from + period {
        y - period
    } else {
        y
    }
}

/// The second derivatives at the knots of the periodic cubic spline
/// through (`theta`, `s`) with the period `period` (the value at
/// `theta[0] + period` is `s[0]`): the cyclic tridiagonal system
///
/// ```text
/// h_{i−1} M_{i−1} + 2 (h_{i−1} + h_i) M_i + h_i M_{i+1}
///     = 6 [(s_{i+1} − s_i)/h_i − (s_i − s_{i−1})/h_{i−1}]
/// ```
///
/// solved by elimination with the Sherman–Morrison correction of the two
/// corner entries. Three knots or more.
fn periodic_spline(theta: &[f64], s: &[f64], period: f64) -> Vec<f64> {
    let n = theta.len();
    let h = |i: usize| -> f64 {
        if i + 1 == n {
            theta[0] + period - theta[i]
        } else {
            theta[i + 1] - theta[i]
        }
    };
    let prev = |i: usize| if i == 0 { n - 1 } else { i - 1 };
    let next = |i: usize| if i + 1 == n { 0 } else { i + 1 };
    let mut lower = vec![0.0; n];
    let mut diag = vec![0.0; n];
    let mut upper = vec![0.0; n];
    let mut rhs = vec![0.0; n];
    for i in 0..n {
        let (hm, hp) = (h(prev(i)), h(i));
        lower[i] = hm;
        diag[i] = 2.0 * (hm + hp);
        upper[i] = hp;
        rhs[i] = 6.0 * ((s[next(i)] - s[i]) / hp - (s[i] - s[prev(i)]) / hm);
    }
    // A = T + u vᵀ with u = (γ, 0, …, 0, upper[n−1]), v = (1, 0, …, 0,
    // lower[0]/γ): T is tridiagonal
    let gamma = -diag[0];
    let corner_low = lower[0];
    let corner_up = upper[n - 1];
    diag[0] -= gamma;
    diag[n - 1] -= corner_up * corner_low / gamma;
    let mut u = vec![0.0; n];
    u[0] = gamma;
    u[n - 1] = corner_up;
    let solve = |b: &[f64]| -> Vec<f64> {
        let mut c = vec![0.0; n];
        let mut d = vec![0.0; n];
        c[0] = upper[0] / diag[0];
        d[0] = b[0] / diag[0];
        for i in 1..n {
            let m = diag[i] - lower[i] * c[i - 1];
            c[i] = if i + 1 < n { upper[i] / m } else { 0.0 };
            d[i] = (b[i] - lower[i] * d[i - 1]) / m;
        }
        let mut x = vec![0.0; n];
        x[n - 1] = d[n - 1];
        for i in (0..n - 1).rev() {
            x[i] = d[i] - c[i] * x[i + 1];
        }
        x
    };
    let y = solve(&rhs);
    let z = solve(&u);
    let vy = y[0] + corner_low / gamma * y[n - 1];
    let vz = z[0] + corner_low / gamma * z[n - 1];
    let f = vy / (1.0 + vz);
    (0..n).map(|i| y[i] - f * z[i]).collect()
}

/// The slopes at the knots of the periodic monotone cubic through
/// (`theta`, `s`) (Fritsch & Butland 1984): with the secants d_i =
/// (s_{i+1} − s_i)/h_i, the slope at knot i is 0 where d_{i−1} d_i ≤ 0 (a
/// local extremum or a flat part) and else the weighted harmonic mean
/// (w₁ + w₂)/(w₁/d_{i−1} + w₂/d_i) with w₁ = 2 h_i + h_{i−1} and w₂ =
/// h_i + 2 h_{i−1}. Three knots or more.
fn monotone_slopes(theta: &[f64], s: &[f64], period: f64) -> Vec<f64> {
    let n = theta.len();
    let h = |i: usize| -> f64 {
        if i + 1 == n {
            theta[0] + period - theta[i]
        } else {
            theta[i + 1] - theta[i]
        }
    };
    let next = |i: usize| if i + 1 == n { 0 } else { i + 1 };
    let d = |i: usize| (s[next(i)] - s[i]) / h(i);
    (0..n)
        .map(|i| {
            let p = if i == 0 { n - 1 } else { i - 1 };
            let (dm, dp) = (d(p), d(i));
            if dm * dp <= 0.0 {
                0.0
            } else {
                let (hm, hp) = (h(p), h(i));
                let (w1, w2) = (2.0 * hp + hm, hp + 2.0 * hm);
                (w1 + w2) / (w1 / dm + w2 / dp)
            }
        })
        .collect()
}

/// An opened bundle: the checked index and the prepared motion laws.
#[derive(Debug, Clone)]
pub struct Bundle {
    /// The bundle directory.
    pub dir: PathBuf,
    /// `motion.json`.
    pub index: Index,
    /// The laws of the bodies, in their order.
    pub motions: Vec<Motion>,
    /// What the reader noticed and did not refuse (unknown keys).
    pub notes: Vec<String>,
}

/// An epoch mesh as read: the mesh at rest and the weights of the bodies.
#[derive(Debug, Clone)]
pub struct EpochMesh {
    /// The mesh with the nodes at the rest angle of the epoch.
    pub mesh: Mesh,
    /// The weights of every body (in the order of `bodies`), one per node.
    pub weights: Vec<Vec<f64>>,
    /// What the mesh reader says about the file.
    pub format: String,
    /// Warnings of the mesh reader.
    pub warnings: Vec<String>,
}

/// The name of the format of a transfer file.
pub const TRANSFER_FORMAT: &str = "koflcraft.motion-transfer";

/// The transfer file of an event as read (section 6 of the format page):
/// the overlaps between the cells of the epoch the run leaves (the old
/// cells) and of the epoch it enters (the new cells) at the angle of the
/// event. Cell numbers are those of the bundle
/// (`CellData/OriginalCellIds` of the epoch files).
#[derive(Debug, Clone, PartialEq)]
pub struct Transfer {
    /// Number of the event.
    pub event: usize,
    /// The angle of the event.
    pub theta: f64,
    /// Number of old cells.
    pub from_cells: usize,
    /// Number of new cells.
    pub to_cells: usize,
    /// Per new cell: the old cell that is the same cell, or −1 when the
    /// new cell has a row.
    pub identity: Vec<i64>,
    /// The new cells that have a row, rising.
    pub rows: Vec<i64>,
    /// Row r owns the pairs `offsets[r]` to `offsets[r + 1]` − 1.
    pub offsets: Vec<i64>,
    /// The old cell of every pair.
    pub columns: Vec<i64>,
    /// The overlap volume of every pair (m³).
    pub volumes: Vec<f64>,
    /// The centroid of every overlap (m).
    pub centroids: Vec<[f64; 3]>,
}

/// What a transfer file must agree with: the event of a bundle, or
/// nothing beyond the format for a file of its own (`[initial.from]`,
/// step 33, stage AS9b).
#[derive(Debug, Clone, Copy, Default)]
pub struct TransferWanted<'a> {
    /// The number the transfer takes (the event of a bundle).
    pub event: usize,
    /// The format version of the bundle.
    pub version: Option<&'a str>,
    /// The epochs the file must lead from and to.
    pub epochs: Option<(usize, usize)>,
    /// The cells of the two meshes, where known.
    pub cells: Option<(Option<u64>, Option<u64>)>,
    /// The angle of the event.
    pub theta: Option<f64>,
}

/// Reads a transfer file (`koflcraft.motion-transfer`, MOVE section 6):
/// the overlap volumes and centroids between the cells of two meshes, in
/// the cell numbers of their files (`CellData/OriginalCellIds`), checked
/// against `want`; every error goes through `fail`.
#[cfg(feature = "hdf5")]
pub fn read_transfer_file(
    path: &Path,
    want: &TransferWanted<'_>,
    fail: &dyn Fn(String) -> anyhow::Error,
) -> Result<Transfer> {
    use hdf5_metno as h5;
    let at = |msg: String| fail(format!("{}: {msg}", path.display()));
    let len = std::fs::metadata(path)
        .map_err(|x| at(format!("{x}")))?
        .len() as usize;
    let file = foehncraft_mesh::vtkhdf::hdf5_file()
        .open(path)
        .map_err(|x| at(format!("no HDF5 file ({x})")))?;
    let text = |name: &str| -> Result<String> {
        use h5::types::{FixedAscii, FixedUnicode, TypeDescriptor as T};
        use h5::types::{VarLenAscii, VarLenUnicode};
        let a = file
            .attr(name)
            .map_err(|_| at(format!("no attribute `{name}`")))?;
        let d = a
            .dtype()
            .and_then(|t| t.to_descriptor())
            .map_err(|x| at(format!("attribute `{name}`: {x}")))?;
        let bad = |x: h5::Error| at(format!("attribute `{name}`: {x}"));
        let v = match d {
            T::FixedAscii(n) if n <= 256 => a
                .read_raw::<FixedAscii<256>>()
                .map_err(bad)?
                .first()
                .map(|s| s.as_str().to_string()),
            T::FixedUnicode(n) if n <= 256 => a
                .read_raw::<FixedUnicode<256>>()
                .map_err(bad)?
                .first()
                .map(|s| s.as_str().to_string()),
            T::VarLenAscii => a
                .read_raw::<VarLenAscii>()
                .map_err(bad)?
                .first()
                .map(|s| s.as_str().to_string()),
            T::VarLenUnicode => a
                .read_raw::<VarLenUnicode>()
                .map_err(bad)?
                .first()
                .map(|s| s.as_str().to_string()),
            _ => None,
        };
        v.map(|s| s.trim_end_matches('\0').to_string())
            .ok_or_else(|| at(format!("attribute `{name}` is no text")))
    };
    let int = |name: &str| -> Result<i64> {
        file.attr(name)
            .and_then(|a| a.read_raw::<i64>())
            .ok()
            .and_then(|v| v.first().copied())
            .ok_or_else(|| at(format!("no whole-number attribute `{name}`")))
    };
    let format = text("format")?;
    if format != TRANSFER_FORMAT {
        return Err(at(format!(
            "format `{format}`: this solver reads `{TRANSFER_FORMAT}`"
        )));
    }
    let version = text("format_version")?;
    if let Some(bundle) = want.version
        && transfer_version(bundle) != version
    {
        return Err(at(format!(
            "format version {version}, a bundle of version {bundle} has transfer files of \
             version {}",
            transfer_version(bundle)
        )));
    }
    let (from, to) = (int("from_epoch")?, int("to_epoch")?);
    if let Some((ef, et)) = want.epochs
        && (from != ef as i64 || to != et as i64)
    {
        return Err(at(format!(
            "the file leads from epoch {from} to epoch {to}, the event from {ef} to {et}"
        )));
    }
    let count = |name: &str, epoch: i64, cells: Option<u64>| -> Result<usize> {
        let n = int(name)?;
        if n <= 0 || cells.is_some_and(|w| w != n as u64) {
            return Err(at(format!(
                "`{name}` = {n}, epoch {epoch} has {} cells",
                cells.map_or("an unknown number of".to_string(), |w| w.to_string())
            )));
        }
        Ok(n as usize)
    };
    let (fc, tc) = want.cells.unwrap_or((None, None));
    let from_cells = count("from_cells", from, fc)?;
    let to_cells = count("to_cells", to, tc)?;
    // a data set with the number of entries it must have, checked
    // against the size of the file before it is read
    let open = |name: &str, entries: Option<usize>, width: usize| -> Result<h5::Dataset> {
        let d = file
            .dataset(name)
            .map_err(|_| at(format!("no data set `{name}`")))?;
        let shape = d.shape();
        let n = d.size();
        let ok = match width {
            1 => shape.len() == 1,
            w => shape.len() == 2 && shape[1] == w,
        };
        if !ok
            || n.checked_mul(8).is_none_or(|b| b > len)
            || entries.is_some_and(|e| e.checked_mul(width) != Some(n))
        {
            return Err(at(format!(
                "data set `{name}` has the shape {shape:?}{}",
                entries.map_or(String::new(), |e| format!(", expected {e} entries"))
            )));
        }
        Ok(d)
    };
    let ints = |name: &str, entries: Option<usize>| -> Result<Vec<i64>> {
        open(name, entries, 1)?
            .read_raw::<i64>()
            .map_err(|x| at(format!("data set `{name}`: {x}")))
    };
    let floats = |name: &str, entries: Option<usize>, width: usize| -> Result<Vec<f64>> {
        open(name, entries, width)?
            .read_raw::<f64>()
            .map_err(|x| at(format!("data set `{name}`: {x}")))
    };
    let theta = floats("theta", Some(1), 1)?[0];
    if let Some(et) = want.theta
        && !((theta - et).abs() <= ANGLE_TOLERANCE)
    {
        return Err(at(format!(
            "the file is for the angle {theta} degrees, the event is at {et}"
        )));
    }
    let identity = ints("cells/identity", Some(to_cells))?;
    let rows = ints("cells/rows", None)?;
    let offsets = ints("cells/offsets", Some(rows.len() + 1))?;
    let columns = ints("cells/columns", None)?;
    let pairs = columns.len();
    let volumes = floats("cells/volumes", Some(pairs), 1)?;
    let flat = floats("cells/centroids", Some(pairs), 3)?;
    let centroids: Vec<[f64; 3]> = flat.as_chunks::<3>().0.to_vec();
    let t = Transfer {
        event: want.event,
        theta,
        from_cells,
        to_cells,
        identity,
        rows,
        offsets,
        columns,
        volumes,
        centroids,
    };
    t.check().map_err(at)?;
    // (format 0.2 has positive volumes only)
    if version == "0.2"
        && let Some(k) = t.volumes.iter().position(|v| *v <= 0.0)
    {
        return Err(at(format!(
            "pair {k} has the overlap volume {} m³: format version 0.2 has positive volumes only",
            t.volumes[k]
        )));
    }
    Ok(t)
}

impl Transfer {
    /// The rules of the format that need no mesh: every new cell is an
    /// identity cell or has a row, never both; the rows rise; every row
    /// owns at least one pair; the cell numbers are those of the two
    /// meshes; an old cell is handed over as a whole or in pairs, not
    /// both; no volume is zero and every number finite (a negative volume
    /// belongs to a tangled cell, from format 0.3 on).
    pub fn check(&self) -> std::result::Result<(), String> {
        let (no, nn) = (self.from_cells as i64, self.to_cells as i64);
        if self.identity.len() != self.to_cells {
            return Err(format!(
                "`cells/identity` has {} entries for {} new cells",
                self.identity.len(),
                self.to_cells
            ));
        }
        if self.offsets.len() != self.rows.len() + 1
            || self.volumes.len() != self.columns.len()
            || self.centroids.len() != self.columns.len()
        {
            return Err("the data sets of the rows do not have the lengths of one table".into());
        }
        let mut whole = vec![false; self.from_cells];
        for (j, &i) in self.identity.iter().enumerate() {
            if i < -1 || i >= no {
                return Err(format!(
                    "new cell {j} is the same cell as old cell {i}, which epoch `from` does not \
                     have"
                ));
            }
            if i >= 0 && std::mem::replace(&mut whole[i as usize], true) {
                return Err(format!("old cell {i} is the same cell as two new cells"));
            }
        }
        let mut last = -1;
        for &j in &self.rows {
            if j <= last || j >= nn {
                return Err(format!(
                    "`cells/rows` does not rise inside 0 to {} (entry {j} after {last})",
                    nn - 1
                ));
            }
            if self.identity[j as usize] != -1 {
                return Err(format!("new cell {j} has a row and is an identity cell"));
            }
            last = j;
        }
        let without = self.identity.iter().filter(|&&i| i == -1).count();
        if without != self.rows.len() {
            return Err(format!(
                "{without} new cells are no identity cells, but {} have a row",
                self.rows.len()
            ));
        }
        if self.offsets.first() != Some(&0)
            || self.offsets.last() != Some(&(self.columns.len() as i64))
            || self.offsets.windows(2).any(|w| w[1] <= w[0])
        {
            return Err(
                "`cells/offsets` does not rise from 0 to the number of pairs with at least one \
                 pair per row"
                    .into(),
            );
        }
        for (k, &i) in self.columns.iter().enumerate() {
            if i < 0 || i >= no {
                return Err(format!(
                    "pair {k} names old cell {i}, which epoch `from` does not have"
                ));
            }
            if whole[i as usize] {
                return Err(format!(
                    "old cell {i} is an identity cell and has an overlap in pair {k}"
                ));
            }
            let v = self.volumes[k];
            if !(v.is_finite() && v != 0.0) || self.centroids[k].iter().any(|x| !x.is_finite()) {
                return Err(format!(
                    "pair {k} has the overlap volume {v} m³ or a centroid that is no number"
                ));
            }
        }
        Ok(())
    }
}

/// Whether a relative path of the index stays inside the bundle directory.
fn inside(path: &Path) -> bool {
    !path.as_os_str().is_empty()
        && path
            .components()
            .all(|c| matches!(c, std::path::Component::Normal(_)))
}

impl Bundle {
    /// Reads and checks `motion.json` of the bundle directory `dir`
    /// (MOV005). No mesh is read and no digest is checked yet
    /// ([`Bundle::verify_files`], [`Bundle::read_epoch`]).
    pub fn open(dir: &Path) -> Result<Self> {
        let path = dir.join(INDEX);
        let text = std::fs::read_to_string(&path).map_err(|e| {
            format_error(format!(
                "the motion bundle `{}` cannot be read: {}: {e} (a bundle is a directory \
                 with a {INDEX}, written by the mesher's motion.build)",
                dir.display(),
                path.display()
            ))
        })?;
        Self::from_json(&text, dir)
    }

    /// As [`Bundle::open`], from the text of the index.
    pub fn from_json(text: &str, dir: &Path) -> Result<Self> {
        // the format and its version first, so that a file of another kind
        // or of another version gets a message of its own
        let raw: serde_json::Value = serde_json::from_str(text)
            .map_err(|e| format_error(format!("{INDEX} is not valid JSON: {e}")))?;
        let format = raw.get("format").and_then(|v| v.as_str()).unwrap_or("");
        if format != FORMAT {
            return Err(format_error(format!(
                "{INDEX} has the format `{format}`, not `{FORMAT}`"
            )));
        }
        let version = raw
            .get("format_version")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        let known = MINORS
            .iter()
            .map(|m| format!("{MAJOR}.{m}"))
            .collect::<Vec<_>>()
            .join(", ");
        let (major, minor) = version
            .split_once('.')
            .and_then(|(a, b)| Some((a.parse::<u32>().ok()?, b.parse::<u32>().ok()?)))
            .ok_or_else(|| {
                format_error(format!(
                    "{INDEX}: format_version `{version}` is not of the form major.minor"
                ))
            })?;
        if major != MAJOR || !MINORS.contains(&minor) {
            return Err(format_error(format!(
                "{INDEX} has the format version {version}; this solver reads {known}. Build \
                 the bundle with a mesher that writes this version, or update the solver"
            )));
        }
        let index: Index = serde_json::from_value(raw)
            .map_err(|e| format_error(format!("{INDEX} does not fit the format {version}: {e}")))?;
        let mut notes = Vec::new();

        // fields this stage must not ignore
        let knots = index.extra.contains_key("knots")
            || index.epochs.iter().any(|e| e.extra.contains_key("knots"))
            || index.bodies.iter().any(|b| b.extra.contains_key("knots"));
        if knots {
            return Err(format_error(
                "the bundle holds `knots` (node positions between the weighted ones): this \
                 solver stage reads node motion by weights only",
            ));
        }
        for k in index.extra.keys() {
            notes.push(format!(
                "{INDEX}: the key `{k}` is not known to this reader and ignored"
            ));
        }
        for k in index.expected.extra.keys() {
            notes.push(format!(
                "{INDEX}: the expected set `{k}` is not known to this reader and not checked"
            ));
        }

        // the parameter
        let p = &index.parameter;
        if p.unit != "deg" {
            return Err(format_error(format!(
                "parameter.unit = `{}`: this solver stage reads bundles over an angle in \
                 degrees (`deg`)",
                p.unit
            )));
        }
        if !(p.period.is_finite() && p.period > 0.0) {
            return Err(format_error(format!(
                "parameter.period = {} is not a positive angle",
                p.period
            )));
        }
        let period = p.period;

        // the bodies and their laws
        if index.bodies.is_empty() {
            return Err(format_error("the bundle has no bodies: nothing moves"));
        }
        let mut motions = Vec::with_capacity(index.bodies.len());
        for (i, b) in index.bodies.iter().enumerate() {
            if b.name.is_empty() {
                return Err(format_error(format!("body {i} has no name")));
            }
            if index.bodies[..i].iter().any(|o| o.name == b.name) {
                return Err(format_error(format!("two bodies are called `{}`", b.name)));
            }
            let len = math::sqrt(b.axis.iter().map(|a| a * a).sum::<f64>());
            if !((len - 1.0).abs() <= 1e-12) {
                return Err(format_error(format!(
                    "body `{}`: the axis ({}, {}, {}) has the length {len}, not 1",
                    b.name, b.axis[0], b.axis[1], b.axis[2]
                )));
            }
            if b.patches.is_empty() && b.sliding_patches.is_empty() {
                return Err(format_error(format!(
                    "body `{}` has no patches: no wall moves with it",
                    b.name
                )));
            }
            let m = Motion::new(&b.motion, period, &b.name)?;
            if b.check.theta.len() != b.check.s.len() {
                return Err(format_error(format!(
                    "body `{}`: check has {} angles and {} values",
                    b.name,
                    b.check.theta.len(),
                    b.check.s.len()
                )));
            }
            let scale = b
                .check
                .s
                .iter()
                .fold(m.scale(), |a, v| a.max(v.abs()))
                .max(f64::MIN_POSITIVE);
            for (&theta, &want) in b.check.theta.iter().zip(&b.check.s) {
                let have = m.s(theta);
                if !((have - want).abs() <= CHECK_TOLERANCE * scale) {
                    return Err(format_error(format!(
                        "body `{}`: the motion law gives s({theta}) = {have:.15e} m, the \
                         mesher wrote {want:.15e} m (difference {:.3e} of the largest \
                         displacement, allowed {CHECK_TOLERANCE:e}): mesher and solver do not \
                         mean the same law",
                        b.name,
                        (have - want).abs() / scale
                    )));
                }
            }
            for k in b.extra.keys() {
                notes.push(format!(
                    "{INDEX}: body `{}`: the key `{k}` is not known to this reader and ignored",
                    b.name
                ));
            }
            motions.push(m);
        }

        // a patch is in exactly one of the lists
        let mut owner: BTreeMap<&str, String> = BTreeMap::new();
        for (patch, role) in Self::roles(&index) {
            let role = role.describe(&index);
            if let Some(first) = owner.insert(patch, role.clone()) {
                return Err(format_error(format!(
                    "the patch `{patch}` is listed twice: in {first} and in {role}"
                )));
            }
        }

        Self::check_seals(&index, minor, &owner)?;

        // the epochs: numbered in order, one after the other without a gap
        // over one period, each with its certified range around it
        if index.epochs.is_empty() {
            return Err(format_error("the bundle has no epochs: no mesh"));
        }
        let tol = ANGLE_TOLERANCE;
        for (i, e) in index.epochs.iter().enumerate() {
            if e.index != i {
                return Err(format_error(format!(
                    "epoch {i} of the list has the index {}: the epochs are numbered in order \
                     from 0",
                    e.index
                )));
            }
            let finite = [e.rest, e.start, e.end, e.valid_from, e.valid_to]
                .iter()
                .all(|v| v.is_finite());
            if !finite || e.end <= e.start {
                return Err(format_error(format!(
                    "epoch {i}: rest = {}, start = {}, end = {} is not a range",
                    e.rest, e.start, e.end
                )));
            }
            if e.valid_from > e.start || e.valid_to < e.end {
                return Err(format_error(format!(
                    "epoch {i}: the certified range {} to {} does not hold the range {} to {} \
                     the solver uses the mesh for",
                    e.valid_from, e.valid_to, e.start, e.end
                )));
            }
            // the cycle repeats after one period, so a certified range
            // cannot reach further than that beyond the epoch (and a range
            // without an end would make a replay without an end)
            if e.valid_from < e.start - period || e.valid_to > e.end + period {
                return Err(format_error(format!(
                    "epoch {i}: the certified range {} to {} reaches more than one period \
                     ({period} degrees) beyond the range {} to {} of the epoch",
                    e.valid_from, e.valid_to, e.start, e.end
                )));
            }
            // the stored mesh is one of the certified meshes (format page,
            // section 3)
            if e.rest < e.valid_from - tol || e.rest > e.valid_to + tol {
                return Err(format_error(format!(
                    "epoch {i}: rest = {} lies outside the certified range {} to {} of the \
                     epoch: the stored mesh must be one of the certified meshes",
                    e.rest, e.valid_from, e.valid_to
                )));
            }
            if i > 0 && (e.start - index.epochs[i - 1].end).abs() > tol {
                return Err(format_error(format!(
                    "epoch {i} starts at {}, epoch {} ends at {}: the epochs must follow each \
                     other without a gap",
                    e.start,
                    i - 1,
                    index.epochs[i - 1].end
                )));
            }
            if !inside(&e.mesh) {
                return Err(format_error(format!(
                    "epoch {i}: the mesh `{}` does not lie inside the bundle directory",
                    e.mesh.display()
                )));
            }
            for b in &index.bodies {
                if !e.weights.contains_key(&b.name) {
                    return Err(format_error(format!(
                        "epoch {i} names no weight array for body `{}`",
                        b.name
                    )));
                }
            }
            for name in e.weights.keys() {
                if !index.bodies.iter().any(|b| &b.name == name) {
                    return Err(format_error(format!(
                        "epoch {i} names a weight array for `{name}`, which is no body"
                    )));
                }
            }
            for k in e.extra.keys() {
                notes.push(format!(
                    "{INDEX}: epoch {i}: the key `{k}` is not known to this reader and ignored"
                ));
            }
        }
        let n_epochs = index.epochs.len();
        let (first, last) = (&index.epochs[0], &index.epochs[n_epochs - 1]);
        if (last.end - first.start - period).abs() > tol {
            return Err(format_error(format!(
                "the epochs cover {} to {}, not one period of {}",
                first.start, last.end, period
            )));
        }

        // the events: none with one epoch; else one per change of mesh, the
        // last one back to epoch 0 at the end of the period
        let want_events = if n_epochs == 1 { 0 } else { n_epochs };
        if index.events.len() != want_events {
            return Err(format_error(format!(
                "the bundle has {n_epochs} epochs and {} events; it needs {want_events} (one \
                 per change of mesh, the last one back to epoch 0)",
                index.events.len()
            )));
        }
        for (i, ev) in index.events.iter().enumerate() {
            let to = (i + 1) % n_epochs;
            if ev.index != i
                || ev.from != i
                || ev.to != to
                || (ev.theta - index.epochs[i].end).abs() > tol
            {
                return Err(format_error(format!(
                    "event {i} leads from epoch {} to epoch {} at {}; the epochs need the \
                     change from {i} to {to} at {}",
                    ev.from, ev.to, ev.theta, index.epochs[i].end
                )));
            }
            Self::check_seals_of_event(&index, ev)?;
            if ev.transfer.as_deref().is_some_and(|t| !inside(t)) {
                return Err(format_error(format!(
                    "event {i}: the transfer file does not lie inside the bundle directory"
                )));
            }
        }
        // the certificate: every epoch has rows, and the rows keep the limits
        let Some(cert) = &index.certificate else {
            return Err(format_error(
                "the bundle has no certificate: the mesher did not move the meshes through \
                 the cycle and check them (motion.check); a bundle without it is not run",
            ));
        };
        if cert.epochs.len() > n_epochs {
            return Err(format_error(format!(
                "the certificate has rows for {} epochs; the bundle has {n_epochs} (one entry \
                 of certificate.epochs per epoch)",
                cert.epochs.len()
            )));
        }
        // (the tolerance of [`Bundle::valid`]: a row the reader accepts is
        // a row the replay compares)
        let inside_tol = 1e-12 * period;
        for (i, e) in index.epochs.iter().enumerate() {
            let Some(c) = cert.epochs.iter().find(|c| c.index == i) else {
                return Err(format_error(format!(
                    "the certificate has no rows for epoch {i}"
                )));
            };
            if let Some(t) = c
                .theta
                .iter()
                .find(|&&t| !(t >= e.valid_from - inside_tol && t <= e.valid_to + inside_tol))
            {
                return Err(format_error(format!(
                    "the certificate of epoch {i} has a row at {t} degrees, outside the \
                     certified range {} to {} of the epoch",
                    e.valid_from, e.valid_to
                )));
            }
            if c.theta.is_empty() {
                return Err(format_error(format!(
                    "the certificate of epoch {i} has no checked angle"
                )));
            }
            for (name, n) in [
                ("domain_volume", c.domain_volume.len()),
                ("min_volume_ratio", c.min_volume_ratio.len()),
                (
                    "max_non_orthogonality_deg",
                    c.max_non_orthogonality_deg.len(),
                ),
                ("max_aspect_ratio", c.max_aspect_ratio.len()),
                ("min_clearance", c.min_clearance.len()),
                ("max_boundary_deviation", c.max_boundary_deviation.len()),
            ] {
                if n != 0 && n != c.theta.len() {
                    return Err(format_error(format!(
                        "the certificate of epoch {i}: {name} has {n} values for {} angles",
                        c.theta.len()
                    )));
                }
            }
            if c.min_volume_ratio.is_empty() {
                return Err(format_error(format!(
                    "the certificate of epoch {i} has no min_volume_ratio"
                )));
            }
            let broken = |name: &str, theta: f64, have: f64, limit: f64| {
                format_error(format!(
                    "the certificate of epoch {i} breaks its own limit at {theta} degrees: \
                     {name} = {have}, limit {limit}; the mesher must end the epoch earlier"
                ))
            };
            for (k, &theta) in c.theta.iter().enumerate() {
                let v = c.min_volume_ratio[k];
                if !(v > 0.0) {
                    return Err(broken("min_volume_ratio", theta, v, 0.0));
                }
                if let Some(l) = cert.limits.min_volume_ratio
                    && !(v >= l)
                {
                    return Err(broken("min_volume_ratio", theta, v, l));
                }
                if let (Some(l), Some(&v)) = (
                    cert.limits.max_non_orthogonality_deg,
                    c.max_non_orthogonality_deg.get(k),
                ) && !(v <= l)
                {
                    return Err(broken("max_non_orthogonality_deg", theta, v, l));
                }
                if let (Some(l), Some(&v)) =
                    (cert.limits.max_aspect_ratio, c.max_aspect_ratio.get(k))
                    && !(v <= l)
                {
                    return Err(broken("max_aspect_ratio", theta, v, l));
                }
                if let (Some(l), Some(&v)) = (
                    cert.limits.max_boundary_deviation,
                    c.max_boundary_deviation.get(k),
                ) && !(v <= l)
                {
                    return Err(broken("max_boundary_deviation", theta, v, l));
                }
                // two bodies, or a body and a fixed wall, that touch
                if let Some(&Some(v)) = c.min_clearance.get(k)
                    && !(v > 0.0)
                {
                    return Err(broken("min_clearance", theta, v, 0.0));
                }
            }
        }
        if let Some(v) = &index.expected.domain_volume {
            if v.theta.len() != v.value.len() || v.theta.len() != v.epoch.len() {
                return Err(format_error(format!(
                    "expected.domain_volume has {} angles, {} epochs and {} values",
                    v.theta.len(),
                    v.epoch.len(),
                    v.value.len()
                )));
            }
            if let Some(k) = v.epoch.iter().find(|&&k| k >= n_epochs) {
                return Err(format_error(format!(
                    "expected.domain_volume names epoch {k}; the bundle has {n_epochs}"
                )));
            }
            for (&t, &k) in v.theta.iter().zip(&v.epoch) {
                let e = &index.epochs[k];
                if !(t >= e.valid_from - inside_tol && t <= e.valid_to + inside_tol) {
                    return Err(format_error(format!(
                        "expected.domain_volume has a value at {t} degrees for epoch {k}, \
                         outside the certified range {} to {} of that epoch",
                        e.valid_from, e.valid_to
                    )));
                }
            }
            if v.tolerance.is_some_and(|t| !(t.is_finite() && t >= 0.0)) {
                return Err(format_error(
                    "expected.domain_volume.tolerance is not a non-negative number",
                ));
            }
        }

        // every epoch mesh has a digest, and every listed file lies inside
        for e in &index.epochs {
            if !index.files.iter().any(|f| f.path == e.mesh) {
                return Err(format_error(format!(
                    "files lists no digest for the mesh `{}` of epoch {}",
                    e.mesh.display(),
                    e.index
                )));
            }
        }
        for f in &index.files {
            if !inside(&f.path) {
                return Err(format_error(format!(
                    "files: `{}` does not lie inside the bundle directory",
                    f.path.display()
                )));
            }
        }
        Ok(Self {
            dir: dir.to_path_buf(),
            index,
            motions,
            notes,
        })
    }

    /// The checks of the seals, the regions and `closed_seals` of the epochs
    /// (`owner`: the list every patch is in).
    fn check_seals(index: &Index, minor: u32, owner: &BTreeMap<&str, String>) -> Result<()> {
        let used = !index.seals.is_empty()
            || !index.regions.is_empty()
            || index.epochs.iter().any(|e| !e.closed_seals.is_empty())
            || index.events.iter().any(|e| {
                e.changes_seals() || !e.regions_joined.is_empty() || !e.regions_split.is_empty()
            });
        if used && minor < SEALS_FROM {
            return Err(format_error(format!(
                "the bundle holds seals or regions (valves that close), which belong to the \
                 format from version {MAJOR}.{SEALS_FROM} on; {INDEX} says {MAJOR}.{minor}"
            )));
        }
        for (i, s) in index.seals.iter().enumerate() {
            if s.name.is_empty() || index.seals[..i].iter().any(|o| o.name == s.name) {
                return Err(format_error(format!(
                    "seal {i}: the name `{}` is empty or taken by another seal",
                    s.name
                )));
            }
            if s.patches.is_empty() {
                return Err(format_error(format!("seal `{}` has no patches", s.name)));
            }
            if let Some(b) = &s.body
                && !index.bodies.iter().any(|x| x.name == *b)
            {
                return Err(format_error(format!(
                    "seal `{}` belongs to `{b}`, which is no body",
                    s.name
                )));
            }
        }
        let sealing = |p: &str| index.seals.iter().any(|s| s.patches.iter().any(|q| q == p));
        for (i, r) in index.regions.iter().enumerate() {
            if r.name.is_empty() || index.regions[..i].iter().any(|o| o.name == r.name) {
                return Err(format_error(format!(
                    "region {i}: the name `{}` is empty or taken by another region",
                    r.name
                )));
            }
            if !owner.contains_key(r.patch.as_str()) || sealing(&r.patch) {
                return Err(format_error(format!(
                    "region `{}` is named by the patch `{}`, which is not on every epoch mesh",
                    r.name, r.patch
                )));
            }
        }
        for e in &index.epochs {
            for (i, n) in e.closed_seals.iter().enumerate() {
                if !index.seals.iter().any(|s| s.name == *n) || e.closed_seals[..i].contains(n) {
                    return Err(format_error(format!(
                        "epoch {}: closed_seals names `{n}` twice, or it is no seal",
                        e.index
                    )));
                }
            }
        }
        Ok(())
    }

    /// The seals and regions of an event against those of its two epochs.
    fn check_seals_of_event(index: &Index, ev: &Event) -> Result<()> {
        let (a, b) = (
            &index.epochs[ev.from].closed_seals,
            &index.epochs[ev.to].closed_seals,
        );
        let less = |x: &[String], y: &[String]| -> Vec<String> {
            let mut v: Vec<String> = x.iter().filter(|n| !y.contains(n)).cloned().collect();
            v.sort();
            v
        };
        for (name, have, want) in [
            ("seals_closed", &ev.seals_closed, less(b, a)),
            ("seals_opened", &ev.seals_opened, less(a, b)),
        ] {
            let mut have = have.clone();
            have.sort();
            if have != want {
                return Err(format_error(format!(
                    "event {}: {name} = {have:?}, the closed_seals of epoch {} and epoch {} give \
                     {want:?}",
                    ev.index, ev.from, ev.to
                )));
            }
        }
        for (name, pairs, seals) in [
            ("regions_split", &ev.regions_split, &ev.seals_closed),
            ("regions_joined", &ev.regions_joined, &ev.seals_opened),
        ] {
            for p in pairs {
                if p[0] == p[1]
                    || p.iter()
                        .any(|n| !index.regions.iter().any(|r| r.name == *n))
                {
                    return Err(format_error(format!(
                        "event {}: {name} names the pair {p:?}, which are not two regions of the \
                         bundle",
                        ev.index
                    )));
                }
            }
            if !pairs.is_empty() && seals.is_empty() {
                return Err(format_error(format!(
                    "event {}: {name} without a seal that changes",
                    ev.index
                )));
            }
        }
        Ok(())
    }

    /// Whether a seal of the bundle closes in some epoch.
    pub fn has_seals(&self) -> bool {
        self.index.epochs.iter().any(|e| !e.closed_seals.is_empty())
    }

    /// The seal a patch belongs to.
    pub fn seal_of(&self, patch: &str) -> Option<&Seal> {
        self.index
            .seals
            .iter()
            .find(|s| s.patches.iter().any(|p| p == patch))
    }

    /// Whether the patch `patch` is on the mesh of epoch `k`: always,
    /// unless it belongs to a seal that is open there.
    pub fn on_epoch(&self, patch: &str, k: usize) -> bool {
        self.seal_of(patch)
            .is_none_or(|s| self.index.epochs[k].closed_seals.contains(&s.name))
    }

    /// Every patch the index names, with the list it is in.
    fn roles(index: &Index) -> impl Iterator<Item = (&str, Role)> {
        let bodies = index.bodies.iter().enumerate().flat_map(|(i, b)| {
            b.patches
                .iter()
                .map(move |p| (p.as_str(), Role::Body(i)))
                .chain(
                    b.sliding_patches
                        .iter()
                        .map(move |p| (p.as_str(), Role::BodySliding(i))),
                )
        });
        bodies
            .chain(
                index
                    .sliding_patches
                    .iter()
                    .map(|p| (p.as_str(), Role::Sliding)),
            )
            .chain(
                index
                    .fixed_patches
                    .iter()
                    .map(|p| (p.as_str(), Role::Fixed)),
            )
            .chain(
                index
                    .seals
                    .iter()
                    .enumerate()
                    .flat_map(|(i, s)| s.patches.iter().map(move |p| (p.as_str(), Role::Seal(i)))),
            )
    }

    /// The list the boundary `patch` is in (`None`: in none).
    pub fn role(&self, patch: &str) -> Option<Role> {
        Self::roles(&self.index)
            .find(|(p, _)| *p == patch)
            .map(|(_, r)| r)
    }

    /// Checks every file of `files` against its BLAKE3 digest (MOV006). A
    /// build without the feature `blake3` cannot check them and says so in
    /// the returned note.
    pub fn verify_files(&self) -> Result<Option<String>> {
        #[cfg(feature = "blake3")]
        {
            for f in &self.index.files {
                let path = self.dir.join(&f.path);
                let (_, have, _) = crate::engine::file_hash(&path)
                    .map_err(|e| file_error(format!("the bundle file {e:#}")))?;
                let have = have.unwrap_or_default();
                if !have.eq_ignore_ascii_case(f.blake3.trim()) {
                    return Err(file_error(format!(
                        "{} is not the file the bundle was written with: its BLAKE3 digest is \
                         {have}, {INDEX} says {} (a file was changed or replaced after \
                         motion.build; build the bundle again)",
                        path.display(),
                        f.blake3
                    )));
                }
            }
            Ok(None)
        }
        #[cfg(not(feature = "blake3"))]
        {
            Ok(Some(
                "this build has no BLAKE3 (feature `blake3`): the digests of the bundle files \
                 are not checked"
                    .to_string(),
            ))
        }
    }

    /// The period of the cycle parameter (degrees).
    pub fn period(&self) -> f64 {
        self.index.parameter.period
    }

    /// `theta` moved by whole periods into the cycle of the epoch list
    /// (from the start of the first epoch).
    pub fn in_cycle(&self, theta: f64) -> f64 {
        wrap(theta, self.index.epochs[0].start, self.period())
    }

    /// The epoch that serves the angle `theta`: the one with `start` ≤ θ <
    /// `end`, θ moved by whole periods.
    pub fn epoch_at(&self, theta: f64) -> usize {
        let t = self.in_cycle(theta);
        self.index
            .epochs
            .iter()
            .position(|e| t < e.end)
            .unwrap_or(self.index.epochs.len() - 1)
    }

    /// Whether the mesh of epoch `k` is certified at the angle `theta`
    /// (moved by whole periods): inside `valid_from` to `valid_to`.
    pub fn valid(&self, k: usize, theta: f64) -> bool {
        let e = &self.index.epochs[k];
        let tol = 1e-12 * self.period();
        wrap(theta, e.valid_from - tol, self.period()) <= e.valid_to + tol
    }

    /// The displacement vectors d_b = (s_b(θ) − s_b(θ_rest)) a_b of the
    /// bodies for epoch `k` at the angle `theta` (m), in the order of
    /// `bodies`.
    pub fn displacements(&self, k: usize, theta: f64) -> Vec<[f64; 3]> {
        let rest = self.index.epochs[k].rest;
        self.index
            .bodies
            .iter()
            .zip(&self.motions)
            .map(|(b, m)| {
                let d = m.s(theta) - m.s(rest);
                [d * b.axis[0], d * b.axis[1], d * b.axis[2]]
            })
            .collect()
    }

    /// The value s_b of the motion law of body `b` at the angle `theta` (m):
    /// the lift of a valve.
    pub fn lift(&self, b: usize, theta: f64) -> f64 {
        self.motions[b].s(theta)
    }

    /// The velocity ds_b/dt a_b of every body at the angle `theta` when the
    /// cycle parameter runs at `rate` degrees per second (m/s).
    pub fn velocities(&self, theta: f64, rate: f64) -> Vec<[f64; 3]> {
        self.index
            .bodies
            .iter()
            .zip(&self.motions)
            .map(|(b, m)| {
                let v = m.rate(theta) * rate;
                [v * b.axis[0], v * b.axis[1], v * b.axis[2]]
            })
            .collect()
    }

    /// Reads the mesh of epoch `k` with the weights of the bodies and
    /// checks them (MOV006, [`Bundle::check_weights`]).
    #[cfg(feature = "hdf5")]
    pub fn read_epoch(&self, k: usize) -> Result<EpochMesh> {
        let e = &self.index.epochs[k];
        let path = self.dir.join(&e.mesh);
        let names: Vec<&str> = self
            .index
            .bodies
            .iter()
            .map(|b| e.weights[&b.name].as_str())
            .collect();
        let (file, weights) = foehncraft_mesh::format::vtkhdf::read_with_point_fields(
            &path,
            &foehncraft_mesh::format::ReadOptions::default(),
            &names,
        )
        .map_err(|m| file_error(format!("the mesh of epoch {k}, {}: {m}", path.display())))?;
        let mesh = file.mesh;
        self.check_weights(k, &mesh, &weights)?;
        Ok(EpochMesh {
            mesh,
            weights,
            format: file.format,
            warnings: file.warnings,
        })
    }

    /// Without HDF5 no epoch mesh can be read.
    #[cfg(not(feature = "hdf5"))]
    pub fn read_epoch(&self, k: usize) -> Result<EpochMesh> {
        let _ = k;
        Err(file_error(
            "this build has no HDF5 (feature `hdf5`): the meshes of a motion bundle are \
             VTKHDF files and cannot be read",
        ))
    }

    /// The event that ends epoch `k`: the change to the mesh of the next
    /// epoch (`None` with one epoch).
    pub fn event_from(&self, k: usize) -> Option<&Event> {
        self.index.events.iter().find(|e| e.from == k)
    }

    /// Reads and checks the transfer file of event `ev` (format
    /// `koflcraft.motion-transfer` 0.2, section 6 of the format page;
    /// MOV009): the overlap volumes and centroids between the cells of the
    /// two epoch meshes at the angle of the event, in the cell numbers of
    /// the bundle (`CellData/OriginalCellIds` of the epoch files).
    #[cfg(feature = "hdf5")]
    pub fn read_transfer(&self, ev: usize) -> Result<Transfer> {
        let event = &self.index.events[ev];
        let fail = |msg: String| -> anyhow::Error {
            diag::err(
                Diagnostic::new(
                    diag::MOTION_TRANSFER,
                    format!("event {ev} of the motion bundle: {msg}"),
                )
                .key("mesh_motion.bundle"),
            )
        };
        let Some(rel) = &event.transfer else {
            return Err(fail(format!(
                "the event at {} degrees names no transfer file, so the solution cannot go from \
                 epoch {} to epoch {}",
                event.theta, event.from, event.to
            )));
        };
        let wanted = TransferWanted {
            event: ev,
            version: Some(&self.index.format_version),
            epochs: Some((event.from, event.to)),
            cells: Some((
                self.index.epochs[event.from].cells,
                self.index.epochs[event.to].cells,
            )),
            theta: Some(event.theta),
        };
        read_transfer_file(&self.dir.join(rel), &wanted, &fail)
    }

    /// Without HDF5 no transfer file can be read.
    #[cfg(not(feature = "hdf5"))]
    pub fn read_transfer(&self, ev: usize) -> Result<Transfer> {
        let _ = ev;
        Err(file_error(
            "this build has no HDF5 (feature `hdf5`): the transfer files of a motion bundle \
             cannot be read",
        ))
    }

    /// The checks of an epoch mesh and its weights (MOV006): the mesh has
    /// the cells and points the index says; every boundary is in exactly
    /// one of the lists and every listed patch exists (that of a seal where
    /// it is closed); every weight is
    /// a number from 0 to 1; on a patch of `bodies[b].patches` the weight
    /// of b is exactly 1 and every other weight 0; on a fixed patch every
    /// weight is exactly 0.
    pub fn check_weights(&self, k: usize, mesh: &Mesh, weights: &[Vec<f64>]) -> Result<()> {
        let e = &self.index.epochs[k];
        if e.cells.is_some_and(|n| n != mesh.n_cells as u64)
            || e.points.is_some_and(|n| n != mesh.n_points() as u64)
        {
            return Err(file_error(format!(
                "epoch {k}: the mesh has {} cells and {} points, {INDEX} says {} and {}",
                mesh.n_cells,
                mesh.n_points(),
                e.cells.map_or("-".to_string(), |n| n.to_string()),
                e.points.map_or("-".to_string(), |n| n.to_string()),
            )));
        }
        let names = || {
            mesh.boundaries
                .iter()
                .map(|b| format!("`{}`", b.name))
                .collect::<Vec<_>>()
                .join(", ")
        };
        for (patch, role) in Self::roles(&self.index) {
            let there = mesh.boundaries.iter().any(|b| b.name == patch);
            if let Role::Seal(s) = role {
                let name = &self.index.seals[s].name;
                let closed = e.closed_seals.contains(name);
                if closed != there {
                    return Err(file_error(format!(
                        "epoch {k}: the seal `{name}` is {} there, but the mesh has {} boundary \
                         `{patch}`",
                        if closed { "closed" } else { "open" },
                        if there { "a" } else { "no" },
                    )));
                }
                continue;
            }
            if !there {
                return Err(file_error(format!(
                    "the mesh of epoch {k} has no boundary `{patch}` (listed in {}); it has {}",
                    role.describe(&self.index),
                    names()
                )));
            }
        }
        for b in &mesh.boundaries {
            if self.role(&b.name).is_none() {
                return Err(file_error(format!(
                    "the boundary `{}` of the mesh of epoch {k} is in none of the patch \
                     lists of {INDEX} (patches or sliding_patches of a body, sliding_patches, \
                     fixed_patches, patches of a seal): the solver cannot tell how it moves",
                    b.name
                )));
            }
        }
        if weights.len() != self.index.bodies.len() {
            return Err(file_error(format!(
                "epoch {k}: {} weight arrays for {} bodies",
                weights.len(),
                self.index.bodies.len()
            )));
        }
        for (b, w) in self.index.bodies.iter().zip(weights) {
            if w.len() != mesh.n_points() {
                return Err(file_error(format!(
                    "epoch {k}: {} weights of body `{}` for {} nodes",
                    w.len(),
                    b.name,
                    mesh.n_points()
                )));
            }
            if let Some(i) = w.iter().position(|v| !(*v >= 0.0 && *v <= 1.0)) {
                let x = mesh.points[i];
                return Err(file_error(format!(
                    "epoch {k}: the weight of body `{}` at node {i} ({:.6e}, {:.6e}, {:.6e}) m \
                     is {}, not a number from 0 to 1",
                    b.name, x[0], x[1], x[2], w[i]
                )));
            }
        }
        // the nodes of the rigid patches, then those of the fixed ones
        let mut rigid: Vec<Option<usize>> = vec![None; mesh.n_points()];
        for p in &mesh.boundaries {
            let Some(Role::Body(ib)) = self.role(&p.name) else {
                continue;
            };
            let body = &self.index.bodies[ib].name;
            for f in p.range() {
                for &n in mesh.face(f) {
                    let n = n as usize;
                    let x = mesh.points[n];
                    for (jb, w) in weights.iter().enumerate() {
                        let want = if jb == ib { 1.0 } else { 0.0 };
                        if w[n] != want {
                            return Err(file_error(format!(
                                "epoch {k}: node {n} ({:.6e}, {:.6e}, {:.6e}) m lies on the \
                                 patch `{}` of body `{body}` but has the weight {} for body \
                                 `{}`, not exactly {want}: the wall would not move as a rigid \
                                 body",
                                x[0], x[1], x[2], p.name, w[n], self.index.bodies[jb].name
                            )));
                        }
                    }
                    rigid[n] = Some(ib);
                }
            }
        }
        for p in &mesh.boundaries {
            if self.role(&p.name) != Some(Role::Fixed) {
                continue;
            }
            for f in p.range() {
                for &n in mesh.face(f) {
                    let n = n as usize;
                    let x = mesh.points[n];
                    if let Some(ib) = rigid[n] {
                        return Err(file_error(format!(
                            "epoch {k}: node {n} ({:.6e}, {:.6e}, {:.6e}) m lies on the fixed \
                             patch `{}` and on a patch of body `{}`: it cannot both stay and \
                             move",
                            x[0], x[1], x[2], p.name, self.index.bodies[ib].name
                        )));
                    }
                    for (b, w) in self.index.bodies.iter().zip(weights) {
                        if w[n] != 0.0 {
                            return Err(file_error(format!(
                                "epoch {k}: node {n} ({:.6e}, {:.6e}, {:.6e}) m lies on the \
                                 fixed patch `{}` but has the weight {} for body `{}`, not \
                                 exactly 0: the wall would move",
                                x[0], x[1], x[2], p.name, w[n], b.name
                            )));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// The certificate rows of epoch `k`.
    pub fn certificate(&self, k: usize) -> Option<&EpochCertificate> {
        self.index
            .certificate
            .as_ref()?
            .epochs
            .iter()
            .find(|c| c.index == k)
    }
}

/// The list of the index a patch is in: how its nodes move and which
/// velocity the wall has.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Role {
    /// `bodies[b].patches`: the nodes move with body b.
    Body(usize),
    /// `bodies[b].sliding_patches`: the nodes slide, the wall has the
    /// velocity of body b.
    BodySliding(usize),
    /// `sliding_patches`: the nodes slide inside a surface at rest.
    Sliding,
    /// `fixed_patches`: the nodes stay.
    Fixed,
    /// `seals[s].patches`: a side of the closed seal s, a wall without a
    /// velocity of its own.
    Seal(usize),
}

impl Role {
    /// The body whose velocity the wall has.
    pub fn body(self) -> Option<usize> {
        match self {
            Role::Body(b) | Role::BodySliding(b) => Some(b),
            Role::Sliding | Role::Fixed | Role::Seal(_) => None,
        }
    }

    fn describe(self, index: &Index) -> String {
        match self {
            Role::Body(b) => format!("patches of body `{}`", index.bodies[b].name),
            Role::BodySliding(b) => {
                format!("sliding_patches of body `{}`", index.bodies[b].name)
            }
            Role::Sliding => "sliding_patches".to_string(),
            Role::Fixed => "fixed_patches".to_string(),
            Role::Seal(s) => format!("patches of seal `{}`", index.seals[s].name),
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A minimal index with one body and one epoch.
    pub(crate) fn index(law: &str, extra: &str) -> String {
        format!(
            r#"{{
  "format": "koflcraft.motion-bundle",
  "format_version": "0.2",
  "generator": {{"program": "test"}},
  "parameter": {{"name": "crank_angle", "unit": "deg", "period": 720.0}},
  "bodies": [
    {{"name": "piston", "patches": ["piston"], "sliding_patches": [],
     "axis": [0.0, 0.0, 1.0],
     "motion": {law}}}
  ],
  "sliding_patches": ["liner"],
  "fixed_patches": ["head"],
  "epochs": [
    {{"index": 0, "mesh": "epoch_000.vtkhdf", "rest": 0.0, "start": 0.0, "end": 720.0,
     "valid_from": 0.0, "valid_to": 720.0, "weights": {{"piston": "weight_piston"}}}}
  ],
  "events": [],
  "certificate": {{
    "limits": {{"min_volume_ratio": 0.1}},
    "epochs": [{{"index": 0, "theta": [0.0, 180.0], "min_volume_ratio": [1.0, 0.5]}}]
  }},
  "files": [{{"path": "epoch_000.vtkhdf", "blake3": "00"}}]{extra}
}}"#
        )
    }

    pub(crate) const CRANK: &str =
        r#"{"kind": "crank_slider", "stroke": 0.086, "rod": 0.148, "pin_offset": 0.0, "tdc": 0.0}"#;

    fn code(e: &anyhow::Error) -> &'static str {
        diag::of_error(e).code
    }

    #[test]
    fn the_crank_slider_law_has_its_dead_centres_and_the_draft_value() {
        let b = Bundle::from_json(&index(CRANK, ""), Path::new(".")).unwrap();
        let m = &b.motions[0];
        assert_eq!(m.s(0.0), 0.0);
        assert!((m.s(180.0) + 0.086).abs() < 1e-17);
        // the value of the format description at 90 degrees
        assert!((m.s(90.0) + 0.049_384_322_9).abs() < 1e-10, "{}", m.s(90.0));
        // one turn of the crank repeats the law, over many cycles too
        for theta in [0.0, 37.5, 90.0, 200.0, 359.0] {
            assert_eq!(m.s(theta), m.s(theta + 360.0), "{theta}");
            assert_eq!(m.s(theta), m.s(theta + 72_000.0), "{theta}");
            assert_eq!(m.s(theta), m.s(theta - 720.0), "{theta}");
        }
        // against the closed form with the platform's functions
        let (r, l) = (0.043_f64, 0.148_f64);
        for k in 0..72 {
            let theta = 5.0 * k as f64;
            let phi = theta.to_radians();
            let want = -(r + l - r * phi.cos() - (l * l - (r * phi.sin()).powi(2)).sqrt());
            assert!((m.s(theta) - want).abs() < 5e-16, "{theta}");
        }
    }

    #[test]
    fn check_values_guard_the_law() {
        let good = r#"{"kind": "crank_slider", "stroke": 0.086, "rod": 0.148}, "check": {"theta": [0.0, 90.0, 180.0], "s": [0.0, -0.0493843229017352, -0.086]}"#;
        let b = Bundle::from_json(&index(good, ""), Path::new("."));
        assert!(b.is_ok(), "{:?}", b.err());
        // a mesher that means another rod length
        let bad = r#"{"kind": "crank_slider", "stroke": 0.086, "rod": 0.148}, "check": {"theta": [90.0], "s": [-0.0494]}"#;
        let e = Bundle::from_json(&index(bad, ""), Path::new(".")).unwrap_err();
        assert_eq!(code(&e), diag::MOTION_BUNDLE_FORMAT);
        assert!(format!("{e}").contains("do not mean the same law"), "{e}");
    }

    #[test]
    fn a_harmonic_law_and_tables_are_periodic() {
        let h = r#"{"kind": "harmonic", "amplitude": 0.02, "phase": 0.0}"#;
        let b = Bundle::from_json(&index(h, ""), Path::new(".")).unwrap();
        let m = &b.motions[0];
        assert_eq!(m.s(0.0), 0.0);
        assert!((m.s(360.0) + 0.02).abs() < 1e-17);
        assert_eq!(m.s(100.0), m.s(820.0));

        // a linear table: values at the knots, the middle of an interval,
        // and across the end of the period
        let t = r#"{"kind": "table", "theta": [0.0, 180.0, 360.0, 540.0], "s": [0.0, 0.004, 0.008, 0.002], "interpolation": "linear"}"#;
        let b = Bundle::from_json(&index(t, ""), Path::new(".")).unwrap();
        let m = &b.motions[0];
        assert_eq!(m.s(180.0), 0.004);
        assert!((m.s(90.0) - 0.002).abs() < 1e-18);
        assert!((m.s(630.0) - 0.001).abs() < 1e-18);
        assert_eq!(m.s(-90.0), m.s(630.0));
        assert_eq!(m.s(720.0), 0.0);

        // the first point repeated one period later is dropped
        let t2 = r#"{"kind": "table", "theta": [0.0, 180.0, 360.0, 540.0, 720.0], "s": [0.0, 0.004, 0.008, 0.002, 0.0]}"#;
        let b2 = Bundle::from_json(&index(t2, ""), Path::new(".")).unwrap();
        for theta in [0.0, 45.0, 400.0, 700.0] {
            assert_eq!(b2.motions[0].s(theta), m.s(theta));
        }
    }

    #[test]
    fn the_periodic_spline_reproduces_a_cosine_and_is_smooth() {
        // a cosine sampled at 24 knots: the spline follows it to the fourth
        // order of the knot spacing
        let n = 24;
        let period = 720.0;
        let f = |t: f64| 0.005 * (1.0 - (2.0 * std::f64::consts::PI * t / period).cos());
        let theta: Vec<f64> = (0..n).map(|i| period * i as f64 / n as f64).collect();
        let s: Vec<f64> = theta.iter().map(|&t| f(t)).collect();
        let law = Law::Table {
            theta: theta.clone(),
            s: s.clone(),
            interpolation: Interpolation::CubicPeriodic,
        };
        let m = Motion::new(&law, period, "valve").unwrap();
        for (t, v) in theta.iter().zip(&s) {
            assert!((m.s(*t) - v).abs() < 1e-17, "knot {t}");
        }
        let mut worst = 0.0_f64;
        for k in 0..1440 {
            let t = 0.5 * k as f64 - 100.0;
            worst = worst.max((m.s(t) - f(t)).abs());
        }
        assert!(worst < 5e-7, "{worst}");
        // the slope is continuous across a knot and across the end of the
        // period
        for t0 in [30.0, 0.0, 720.0] {
            let e = 1e-3;
            let d1 = (m.s(t0 + e) - m.s(t0)) / e;
            let d0 = (m.s(t0) - m.s(t0 - e)) / e;
            assert!((d1 - d0).abs() < 2e-9, "slope at {t0}: {d0} {d1}");
        }
        // the form of the format description gives the same curve: on
        // interval i with u = θ − θ_i,
        // s = s_i + u ((s_{i+1} − s_i)/h − h (2 M_i + M_{i+1})/6) + u² M_i/2
        //     + u³ (M_{i+1} − M_i)/(6 h)
        let (i, h) = (5, period / n as f64);
        let (mi, mj) = (m.knot[i], m.knot[i + 1]);
        for u in [0.0, 7.0, 15.0, 29.0] {
            let want = s[i]
                + u * ((s[i + 1] - s[i]) / h - h * (2.0 * mi + mj) / 6.0)
                + u * u * mi / 2.0
                + u * u * u * (mj - mi) / (6.0 * h);
            assert!((m.s(theta[i] + u) - want).abs() < 1e-15, "{u}");
        }
    }

    #[test]
    fn the_monotone_cubic_keeps_a_flat_part_flat() {
        // a valve lift: closed (0) for half of the cycle, then a hump
        let theta = vec![0.0, 180.0, 360.0, 420.0, 480.0, 540.0, 600.0];
        let s = vec![0.0, 0.0, 0.0, 0.004, 0.009, 0.004, 0.0];
        let period = 720.0;
        let table = |interpolation| Law::Table {
            theta: theta.clone(),
            s: s.clone(),
            interpolation,
        };
        let m = Motion::new(&table(Interpolation::MonotoneCubic), period, "valve").unwrap();
        // exactly flat where the table is flat, also across the period end
        for t in [
            0.0, 50.0, 180.0, 359.0, 360.0, 600.0, 650.0, 719.0, 720.0, -10.0,
        ] {
            assert_eq!(m.s(t), 0.0, "{t}");
        }
        // a flat part that is not zero is flat to the last bit too (the
        // value from the nearer knot; the sum of the basis functions
        // times the values is not)
        let lifted: Vec<f64> = s.iter().map(|v| v + 0.0013).collect();
        let l = Motion::new(
            &Law::Table {
                theta: theta.clone(),
                s: lifted.clone(),
                interpolation: Interpolation::MonotoneCubic,
            },
            period,
            "valve",
        )
        .unwrap();
        for t in [
            0.0, 7.0, 50.3, 180.0, 299.9, 359.0, 360.0, 600.0, 650.1, 719.0, 733.7,
        ] {
            assert_eq!(l.s(t), lifted[0], "{t}");
        }
        // through the knots, never outside the range of its two neighbours
        for (t, v) in theta.iter().zip(&s) {
            assert_eq!(m.s(*t), *v, "knot {t}");
        }
        for k in 0..=240 {
            let t = 360.0 + k as f64;
            let v = m.s(t);
            let i = ((t - 360.0) / 60.0).floor().min(3.0) as usize + 2;
            let j = if i + 1 == theta.len() { 0 } else { i + 1 };
            let (lo, hi) = (s[i].min(s[j]), s[i].max(s[j]));
            assert!(
                v >= lo - 1e-15 && v <= hi + 1e-15,
                "{t}: {v} outside {lo} to {hi}"
            );
        }
        // the slope at the top knot is zero (a local extremum), and the
        // slopes of Fritsch and Butland at a knot between two rising secants
        assert_eq!(m.knot[4], 0.0);
        let (d0, d1) = (0.004 / 60.0, 0.005 / 60.0);
        let want = (180.0 + 180.0) / (180.0 / d0 + 180.0 / d1);
        assert!((m.knot[3] - want).abs() < 1e-18, "{} {want}", m.knot[3]);
        // the periodic spline through the same table overshoots below zero
        let c = Motion::new(&table(Interpolation::CubicPeriodic), period, "valve").unwrap();
        let low = (0..720).map(|k| c.s(k as f64)).fold(0.0_f64, f64::min);
        assert!(low < -1e-5, "{low}");
    }

    #[test]
    fn the_rate_of_every_law_is_its_derivative() {
        let period = 720.0;
        let theta = vec![0.0, 180.0, 360.0, 420.0, 480.0, 540.0, 600.0];
        let s = vec![0.0, 0.0, 0.0, 0.004, 0.009, 0.004, 0.0];
        let table = |interpolation| Law::Table {
            theta: theta.clone(),
            s: s.clone(),
            interpolation,
        };
        let laws = [
            Law::CrankSlider {
                stroke: 0.086,
                rod: 0.148,
                pin_offset: 0.004,
                tdc: 12.0,
            },
            Law::Harmonic {
                amplitude: 0.02,
                phase: 30.0,
            },
            table(Interpolation::Linear),
            table(Interpolation::CubicPeriodic),
            table(Interpolation::MonotoneCubic),
        ];
        for law in &laws {
            let m = Motion::new(law, period, "body").unwrap();
            // away from the knots, where the linear table has kinks
            for t in [7.0, 100.0, 371.0, 433.0, 500.0, 599.0, 700.0, 1100.0] {
                let e = 1e-4;
                let fd = (m.s(t + e) - m.s(t - e)) / (2.0 * e);
                assert!(
                    (m.rate(t) - fd).abs() < 1e-9 * 0.02 + 1e-7 * fd.abs(),
                    "{law:?} at {t}: {} against {fd}",
                    m.rate(t)
                );
            }
        }
        // the piston stands at the dead centres of a crank without offset
        let m = Motion::new(
            &Law::CrankSlider {
                stroke: 0.086,
                rod: 0.148,
                pin_offset: 0.0,
                tdc: 0.0,
            },
            period,
            "piston",
        )
        .unwrap();
        assert_eq!(m.rate(0.0), 0.0);
        assert!(m.rate(180.0).abs() < 1e-18);
        assert!(m.rate(90.0) < 0.0 && m.rate(270.0) > 0.0);
    }

    #[test]
    fn what_this_stage_must_not_ignore_is_refused() {
        let base = index(CRANK, "");
        let refused = |text: &str, what: &str| {
            let e = Bundle::from_json(text, Path::new(".")).unwrap_err();
            assert_eq!(code(&e), diag::MOTION_BUNDLE_FORMAT, "{e}");
            assert!(format!("{e}").contains(what), "`{what}` not in: {e}");
        };
        refused(&index(CRANK, r#", "knots": {"a": 1}"#), "knots");
        // another version (0.1 too: major 0 promises nothing), another format
        for v in ["1.0", "0.1", "0.7", "two"] {
            let text = base.replace(
                r#""format_version": "0.2""#,
                &format!(r#""format_version": "{v}""#),
            );
            refused(&text, "format");
        }
        refused(
            &base.replace("koflcraft.motion-bundle", "something.else"),
            "something.else",
        );
        // no certificate
        let cut = base.find(r#""certificate""#).unwrap();
        let end = base.find(r#""files""#).unwrap();
        refused(
            &format!("{}{}", &base[..cut], &base[end..]),
            "no certificate",
        );
        // an event without a second epoch; seals in an event
        refused(
            &base.replace(
                r#""events": []"#,
                r#""events": [{"index": 0, "theta": 720.0, "from": 0, "to": 0}]"#,
            ),
            "events",
        );
        // broken JSON, an unknown law, a law that cannot turn over, ...
        refused("{", "JSON");
        refused(&index(r#"{"kind": "cam"}"#, ""), "cam");
        refused(
            &index(
                r#"{"kind": "crank_slider", "stroke": 0.2, "rod": 0.05}"#,
                "",
            ),
            "rod",
        );
        refused(
            &index(
                r#"{"kind": "table", "theta": [0.0, 10.0, 5.0], "s": [0.0, 1.0, 2.0]}"#,
                "",
            ),
            "do not rise",
        );
        refused(&base.replace(r#""unit": "deg""#, r#""unit": "s""#), "deg");
        refused(
            &base.replace("[0.0, 0.0, 1.0]", "[0.0, 0.0, 2.0]"),
            "length",
        );
        refused(
            &base.replace(r#""mesh": "epoch_000.vtkhdf""#, r#""mesh": "../x.vtkhdf""#),
            "inside the bundle",
        );
        refused(
            &base.replace(
                r#""min_volume_ratio": [1.0, 0.5]"#,
                r#""min_volume_ratio": [1.0, 0.05]"#,
            ),
            "breaks its own limit",
        );
        // a patch in two lists, an epoch that does not cover the period,
        // a certified range that is too short
        refused(
            &base.replace(
                r#""fixed_patches": ["head"]"#,
                r#""fixed_patches": ["head", "liner"]"#,
            ),
            "listed twice",
        );
        refused(
            &base.replace(r#""end": 720.0"#, r#""end": 200.0"#),
            "one period",
        );
        refused(
            &base.replace(r#""valid_to": 720.0"#, r#""valid_to": 700.0"#),
            "certified range",
        );
        // a certified range without an end would be a replay without an end
        refused(
            &base.replace(r#""valid_to": 720.0"#, r#""valid_to": 1e300"#),
            "more than one period",
        );
        refused(
            &base.replace(r#""valid_from": 0.0"#, r#""valid_from": -721.0"#),
            "more than one period",
        );
        // the stored mesh is not one of the certified meshes
        refused(
            &base.replace(r#""rest": 0.0"#, r#""rest": 730.0"#),
            "lies outside the certified range",
        );
        // numbers the replay could not compare: a certificate row or an
        // expected volume outside the certified range, rows for an epoch
        // the bundle does not have
        refused(
            &base.replace(r#""theta": [0.0, 180.0]"#, r#""theta": [0.0, 800.0]"#),
            "outside the certified range",
        );
        refused(
            &base.replace(
                r#""min_volume_ratio": [1.0, 0.5]}]"#,
                r#""min_volume_ratio": [1.0, 0.5]}, {"index": 0, "theta": [0.0], "min_volume_ratio": [1.0]}]"#,
            ),
            "one entry of certificate.epochs per epoch",
        );
        refused(
            &index(
                CRANK,
                r#", "expected": {"domain_volume": {"theta": [900.0], "epoch": [0], "value": [1.0]}}"#,
            ),
            "outside the certified range",
        );
        // an unknown key is a note
        let b = Bundle::from_json(&index(CRANK, r#", "colour": "blue""#), Path::new(".")).unwrap();
        assert_eq!(b.notes.len(), 1, "{:?}", b.notes);
    }

    /// An index with two epochs and their two events.
    pub(crate) fn two_epochs() -> String {
        index(CRANK, "")
            .replace(
                r#"    {"index": 0, "mesh": "epoch_000.vtkhdf", "rest": 0.0, "start": 0.0, "end": 720.0,
     "valid_from": 0.0, "valid_to": 720.0, "weights": {"piston": "weight_piston"}}"#,
                r#"    {"index": 0, "mesh": "epoch_000.vtkhdf", "rest": 0.0, "start": 0.0, "end": 200.0,
     "valid_from": -5.0, "valid_to": 200.0, "weights": {"piston": "weight_piston"}},
    {"index": 1, "mesh": "epoch_001.vtkhdf", "rest": 200.0, "start": 200.0, "end": 720.0,
     "valid_from": 195.0, "valid_to": 720.0, "weights": {"piston": "weight_piston"}}"#,
            )
            .replace(
                r#""events": []"#,
                r#""events": [
    {"index": 0, "theta": 200.0, "from": 0, "to": 1, "kind": "layers", "transfer": "transfer_000.h5",
     "seals_opened": [], "seals_closed": [], "regions_joined": [], "regions_split": []},
    {"index": 1, "theta": 720.0, "from": 1, "to": 0, "kind": "layers", "transfer": "transfer_001.h5"}
  ]"#,
            )
            .replace(
                r#""epochs": [{"index": 0, "theta": [0.0, 180.0], "min_volume_ratio": [1.0, 0.5]}]"#,
                r#""epochs": [{"index": 0, "theta": [0.0, 180.0], "min_volume_ratio": [1.0, 0.5]},
               {"index": 1, "theta": [200.0, 720.0], "min_volume_ratio": [1.0, 0.5]}]"#,
            )
            .replace(
                r#""files": [{"path": "epoch_000.vtkhdf", "blake3": "00"}]"#,
                r#""files": [{"path": "epoch_000.vtkhdf", "blake3": "00"},
            {"path": "epoch_001.vtkhdf", "blake3": "00"}]"#,
            )
    }

    #[test]
    fn epochs_serve_their_ranges_modulo_the_period() {
        let text = two_epochs();
        let b = Bundle::from_json(&text, Path::new(".")).unwrap();
        assert_eq!(b.index.epochs.len(), 2);
        assert_eq!(b.epoch_at(100.0), 0);
        assert_eq!(b.epoch_at(820.0), 0);
        // the end of an epoch belongs to the next one
        assert_eq!(b.epoch_at(200.0), 1);
        assert_eq!(b.epoch_at(719.0), 1);
        assert_eq!(b.epoch_at(720.0), 0);
        assert_eq!(b.epoch_at(-1.0), 1);
        // the certified range reaches before the start
        assert!(b.valid(1, 196.0) && !b.valid(1, 190.0));
        assert!(b.valid(0, 716.0) && b.valid(0, 200.0) && !b.valid(0, 201.0));
        assert!(b.notes.is_empty(), "{:?}", b.notes);
        // events that do not fit the epochs, and seals in a format without
        let e = Bundle::from_json(
            &text.replace(
                r#""theta": 200.0, "from": 0"#,
                r#""theta": 210.0, "from": 0"#,
            ),
            Path::new("."),
        )
        .unwrap_err();
        assert!(format!("{e}").contains("event 0"), "{e}");
        let e = Bundle::from_json(
            &text.replace(r#""seals_closed": []"#, r#""seals_closed": ["intake"]"#),
            Path::new("."),
        )
        .unwrap_err();
        assert!(format!("{e}").contains("version 0.4 on"), "{e}");

        let whole = Bundle::from_json(&index(CRANK, ""), Path::new(".")).unwrap();
        assert_eq!(whole.epoch_at(12_345.0), 0);
        assert!(whole.valid(0, 12_345.0));
        // the displacement vector: along the axis, zero at the rest angle
        assert_eq!(whole.displacements(0, 0.0), vec![[0.0, 0.0, 0.0]]);
        let d = whole.displacements(0, 180.0);
        assert_eq!(d[0][0], 0.0);
        assert!((d[0][2] + 0.086).abs() < 1e-17);
        // the four lists
        assert_eq!(whole.role("piston"), Some(Role::Body(0)));
        assert_eq!(whole.role("liner"), Some(Role::Sliding));
        assert_eq!(whole.role("head"), Some(Role::Fixed));
        assert_eq!(whole.role("port"), None);
    }

    /// The two epochs with a valve that is closed in the second one.
    fn with_a_seal() -> String {
        two_epochs()
            .replace(r#""format_version": "0.2""#, r#""format_version": "0.4""#)
            .replace(
                r#""events": ["#,
                r#""seals": [{"name": "intake", "patches": ["seat_port", "seat_cylinder"]}],
  "regions": [{"name": "port", "patch": "head"}, {"name": "cylinder", "patch": "piston"}],
  "events": ["#,
            )
            .replace(
                r#""end": 720.0,
     "valid_from": 195.0"#,
                r#""end": 720.0, "closed_seals": ["intake"],
     "valid_from": 195.0"#,
            )
            .replace(
                r#""seals_closed": [], "regions_joined": [], "regions_split": []"#,
                r#""seals_closed": ["intake"], "regions_split": [["port", "cylinder"]]"#,
            )
            .replace(
                r#""transfer": "transfer_001.h5""#,
                r#""transfer": "transfer_001.h5",
     "seals_opened": ["intake"], "regions_joined": [["port", "cylinder"]]"#,
            )
    }

    /// The transfer files have a format version of their own: KoflCraft
    /// writes 0.3 into a bundle of 0.4 (found with its first bundle of a
    /// closing valve, which this reader refused).
    #[test]
    fn a_transfer_file_has_a_version_of_its_own() {
        for (bundle, transfer) in [("0.2", "0.2"), ("0.3", "0.3"), ("0.4", "0.3")] {
            assert_eq!(transfer_version(bundle), transfer);
        }
    }

    /// Format 0.4 (engine stage EN2): the seal patches are on the epochs
    /// in which the seal is closed only, and what an event says about seals
    /// and regions must be what its two epochs say.
    #[test]
    fn a_seal_belongs_to_the_epochs_that_name_it() {
        let text = with_a_seal();
        let b = Bundle::from_json(&text, Path::new(".")).unwrap();
        assert!(b.notes.is_empty(), "{:?}", b.notes);
        assert!(b.has_seals());
        assert_eq!(b.role("seat_port"), Some(Role::Seal(0)));
        assert_eq!(b.seal_of("seat_cylinder").unwrap().name, "intake");
        assert!(!b.on_epoch("seat_port", 0) && b.on_epoch("seat_port", 1));
        assert!(b.on_epoch("head", 0) && b.on_epoch("head", 1));
        assert!(b.index.events.iter().all(Event::changes_seals));
        // a bundle without seals has none
        let plain = Bundle::from_json(&two_epochs(), Path::new(".")).unwrap();
        assert!(!plain.has_seals() && plain.on_epoch("head", 1));

        for (old, new, words) in [
            // the seals belong to format 0.4
            (
                r#""format_version": "0.4""#,
                r#""format_version": "0.3""#,
                "version 0.4 on",
            ),
            // events against the epochs
            (
                r#""seals_closed": ["intake"]"#,
                r#""seals_closed": []"#,
                "event 0: seals_closed",
            ),
            (
                r#""seals_opened": ["intake"]"#,
                r#""seals_opened": ["exhaust"]"#,
                "event 1: seals_opened",
            ),
            (
                r#""closed_seals": ["intake"]"#,
                r#""closed_seals": []"#,
                "seals_closed",
            ),
            (
                r#""closed_seals": ["intake"]"#,
                r#""closed_seals": ["intake", "intake"]"#,
                "names `intake` twice",
            ),
            // the seal
            (
                r#"[{"name": "intake", "#,
                r#"[{"name": "", "#,
                "is empty or taken",
            ),
            (
                r#"[{"name": "intake", "#,
                r#"[{"name": "intake", "body": "poppet", "#,
                "which is no body",
            ),
            (r#"["seat_port", "seat_cylinder"]"#, "[]", "has no patches"),
            (r#"["seat_port", "seat_cylinder"]"#, r#"["head"]"#, "head"),
            // the regions
            (
                r#""regions_split": [["port", "cylinder"]]"#,
                r#""regions_split": [["port", "crankcase"]]"#,
                "not two regions",
            ),
            (
                r#""patch": "head"}"#,
                r#""patch": "seat_port"}"#,
                "not on every epoch mesh",
            ),
            (
                r#"{"name": "cylinder", "#,
                r#"{"name": "port", "#,
                "is empty or taken",
            ),
        ] {
            let changed = text.replace(old, new);
            assert_ne!(changed, text, "{old} is not in the index");
            let e = Bundle::from_json(&changed, Path::new(".")).unwrap_err();
            assert_eq!(code(&e), "MOV005", "{new}: {e}");
            assert!(format!("{e}").contains(words), "{new}: {e}");
        }
    }
}
