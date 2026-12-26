//! The replay of a motion bundle without flow (engine stage EN0, L55; tool
//! `motion.replay`): the solver moves every epoch mesh of a bundle through
//! its certified range on the motion device, exactly as a run would, and
//! checks what a run relies on.
//!
//! For every epoch the nodes go from the rest position to `valid_from` and
//! then angle by angle to `valid_to`: every multiple of the step, the start
//! and the end of the epoch and every angle of the certificate and of the
//! expected values. At each angle the device gives the node positions, the
//! geometry and the volumes the faces swept since the angle before
//! ([`crate::motion_device`]). The checks:
//!
//! | Check | What must hold |
//! |---|---|
//! | `positive_volumes` | every cell has a positive volume |
//! | `space_conservation` | the swept volumes of the faces of a cell add up to the change of its volume: \|Σ_f ±δV_f − ΔV\| / V ≤ 1e-12 (round-off; the geometric conservation law of a run) |
//! | `min_volume_ratio`, `max_non_orthogonality_deg`, `max_aspect_ratio` | the solver's own numbers keep the limits of the certificate at every replayed angle (more angles than the certificate holds) |
//! | `expected_domain_volume` | the volume of the mesh agrees with `expected.domain_volume` of the bundle to 1e-12 (or its `tolerance`) |
//! | `certificate_*` | at the angles of the certificate the solver finds the numbers the mesher wrote, within the tolerances of section 7 of the format: the domain volume to 1e-12 relative, the volume ratio to 1e-10, the aspect ratio to 1e-9 relative, the non-orthogonality to 1e-4 degrees plus 1e-6 relative |
//! | `event_domain_volume` | at an event both epoch meshes fill the same volume (to 1e-10 for exact cell layers; reported for other kinds) |
//! | `transfer_closure` | the transfer file of an event closes against its two epoch meshes at the angle of the event: the overlaps of a new cell add up to its volume, those of an old cell to its volume and to its centroid, an identity cell has the same volume in both (to `certificate.limits.closure`, 1e-10 without it; engine stage EN1, [`crate::handover`]); an event without its transfer file is a note |
//! | `seal_regions` | in a bundle whose valves close (engine stage EN2): the two epoch meshes of every event part and join the regions that the event names, and its transfer file carries nothing across a closed seal ([`crate::seals`]) |
//! | `device_against_host` | with `check_host`: at every angle the device's positions, face areas and centroids, cell volumes and centroids and swept volumes have the bits of the host's reference geometry ([`foehncraft_mesh::geometry`]); the number of values that differ must be 0 (D31) |
//!
//! The numbers are those of section 7 of the format: the volume ratio of a
//! cell is V(θ)/V(rest); the non-orthogonality of an interior face is the
//! angle between its area vector and the line from the owner's centroid to
//! the neighbour's; the aspect ratio of a cell is the longest over the
//! shortest distance from its centroid to the centroids of its faces.
//!
//! Outputs, all structured (D77): `replay.json` (this report, every row and
//! every check), `replay.csv` (one row per epoch and angle) and, when asked
//! for, VTKHDF frames of the moved mesh with the volume ratio of the cells
//! and the weights of the nodes. Each row carries a BLAKE3 digest of the
//! positions, the geometry and the swept volumes, so the replays of two
//! devices (CPU and GPU) can be compared bit for bit (D31).

// The cell loops index several arrays by the same counter.
#![allow(clippy::needless_range_loop)]

use crate::bundle::Bundle;
use crate::diag::{self, Diagnostic};
use crate::motion_device::{self, Layout, Moved, Setup};
use anyhow::{Context, Result};
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::Mesh;
use foehncraft_mesh::geometry::{Geometry, swept_volume};
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Bound of the closure of the space conservation law (relative to the
/// cell volume).
pub const CLOSURE_LIMIT: f64 = 1e-12;
/// Relative tolerance of a domain volume against the bundle.
pub const VOLUME_TOLERANCE: f64 = 1e-12;
/// Tolerance of the smallest volume ratio against the certificate.
pub const VOLUME_RATIO_TOLERANCE: f64 = 1e-10;
/// Relative tolerance of the aspect ratio against the certificate.
pub const RATIO_TOLERANCE: f64 = 1e-9;
/// Tolerance of the non-orthogonality against the certificate (degrees;
/// an arc cosine near zero loses half of the digits), to which
/// [`ANGLE_RELATIVE`] times the angle is added.
pub const ANGLE_TOLERANCE: f64 = 1e-4;
/// The relative part of the tolerance of the non-orthogonality.
pub const ANGLE_RELATIVE: f64 = 1e-6;
/// Relative tolerance of the volumes of the two meshes of an event with
/// exact cell layers.
pub const EVENT_TOLERANCE: f64 = 1e-10;

/// What to replay and where the files go.
#[derive(Debug, Clone)]
pub struct Options {
    /// The bundle directory.
    pub bundle: PathBuf,
    /// Output directory (`None`: no files).
    pub output: Option<PathBuf>,
    /// Step between the replayed angles (degrees).
    pub step: f64,
    /// The device: `cpu`, `cuda` or `hip`.
    pub backend: String,
    /// Kernel module of a GPU backend.
    pub ptx: PathBuf,
    /// VTKHDF frames per epoch, spread over its angles (0: none).
    pub frames: usize,
    /// Compute the reference geometry on the host at every angle too and
    /// compare the device's values with it bit for bit (check
    /// `device_against_host`). Costs about one host geometry per angle.
    pub check_host: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            bundle: PathBuf::new(),
            output: None,
            step: 5.0,
            backend: "cpu".into(),
            ptx: PathBuf::new(),
            frames: 0,
            check_host: false,
        }
    }
}

/// One replayed angle of one epoch.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Row {
    /// The epoch.
    pub epoch: usize,
    /// The crank angle (degrees).
    pub theta: f64,
    /// The scalar displacement s_b(θ) of every body (m).
    pub s: Vec<f64>,
    /// The sum of the cell volumes (m³).
    pub domain_volume: f64,
    /// The smallest V(θ)/V(rest) of a cell.
    pub min_volume_ratio: f64,
    /// The largest one.
    pub max_volume_ratio: f64,
    /// The largest non-orthogonality of an interior face (degrees).
    pub max_non_orthogonality_deg: f64,
    /// The largest aspect ratio of a cell.
    pub max_aspect_ratio: f64,
    /// The largest |Σ_f ±δV_f − ΔV| / V of a cell for the move from the
    /// angle before (from the rest position at the first angle).
    pub closure: f64,
    /// BLAKE3 of the node positions, the geometry and the swept volumes
    /// (`None` in a build without BLAKE3).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub digest: Option<String>,
}

/// One check of the replay with its worst case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Check {
    /// Name (the table of the module docs).
    pub name: String,
    /// Whether it holds.
    pub passed: bool,
    /// How many values were checked (0: the bundle gives nothing to check
    /// against).
    pub count: usize,
    /// The worst value found (a difference for the comparisons).
    pub worst: f64,
    /// The bound it must keep (`None`: reported only).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub limit: Option<f64>,
    /// The epoch of the worst value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub epoch: Option<usize>,
    /// Its angle (degrees).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub theta: Option<f64>,
    /// In words.
    pub detail: String,
}

/// An epoch of the replay.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EpochSummary {
    /// Number of the epoch.
    pub index: usize,
    /// The mesh file.
    pub mesh: PathBuf,
    /// Cells, faces and nodes of the mesh.
    pub cells: usize,
    /// Faces.
    pub faces: usize,
    /// Nodes.
    pub points: usize,
    /// Replayed angles.
    pub angles: usize,
    /// The replayed range (degrees).
    pub from: f64,
    /// Its end.
    pub to: f64,
}

/// A frame written for the viewer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Frame {
    /// The epoch.
    pub epoch: usize,
    /// The crank angle (degrees).
    pub theta: f64,
    /// The file, relative to the output directory.
    pub file: PathBuf,
}

/// The report of a replay (`replay.json`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Report {
    /// `foehncraft.motion-replay`.
    pub format: String,
    /// Version of this report.
    pub format_version: u32,
    /// The bundle directory.
    pub bundle: PathBuf,
    /// Format version of the bundle.
    pub bundle_format_version: String,
    /// The device that moved the meshes.
    pub device: String,
    /// The step between the replayed angles (degrees).
    pub step: f64,
    /// The period of the cycle (degrees).
    pub period: f64,
    /// The names of the bodies, in the order of the `s` columns.
    pub bodies: Vec<String>,
    /// Every check passed.
    pub passed: bool,
    /// The checks.
    pub checks: Vec<Check>,
    /// The epochs.
    pub epochs: Vec<EpochSummary>,
    /// One row per epoch and angle.
    pub rows: Vec<Row>,
    /// The frames written.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub frames: Vec<Frame>,
    /// What the reader and the replay noticed.
    pub notes: Vec<String>,
    /// Seconds of the replay.
    pub seconds: f64,
}

/// A running check.
struct Tally {
    name: &'static str,
    limit: Option<f64>,
    /// Larger is worse (`false`: smaller is worse).
    upper: bool,
    count: usize,
    worst: Option<(f64, usize, f64)>,
    failed: bool,
    detail: String,
}

impl Tally {
    fn new(name: &'static str, limit: Option<f64>, upper: bool, detail: &str) -> Self {
        Self {
            name,
            limit,
            upper,
            count: 0,
            worst: None,
            failed: false,
            detail: detail.to_string(),
        }
    }

    /// Takes the value `v` of epoch `epoch` at `theta`; `ok` says whether
    /// it keeps the bound.
    fn take(&mut self, v: f64, ok: bool, epoch: usize, theta: f64) {
        self.count += 1;
        let worse = match self.worst {
            None => true,
            // a value that is no number is the worst of all
            Some((w, ..)) => v.is_nan() || if self.upper { v > w } else { v < w },
        };
        if worse && !self.worst.is_some_and(|(w, ..)| w.is_nan()) {
            self.worst = Some((v, epoch, theta));
        }
        if !ok {
            self.failed = true;
        }
    }

    fn done(self) -> Check {
        Check {
            name: self.name.to_string(),
            passed: !self.failed,
            count: self.count,
            worst: self.worst.map_or(0.0, |w| w.0),
            limit: self.limit,
            epoch: self.worst.map(|w| w.1),
            theta: self.worst.map(|w| w.2),
            detail: self.detail,
        }
    }
}

/// The angles of epoch `k` to replay, rising: its certified range in steps
/// of `step` (the multiples of the step), with the start and the end of
/// the epoch and every angle the bundle gives numbers for.
fn angles(bundle: &Bundle, k: usize, step: f64) -> Vec<f64> {
    let e = &bundle.index.epochs[k];
    let (from, to) = (e.valid_from, e.valid_to);
    let mut v = vec![from, to, e.start, e.end];
    let mut i = (from / step).ceil();
    while i * step < to {
        v.push(i * step);
        i += 1.0;
    }
    if let Some(c) = bundle.certificate(k) {
        v.extend(c.theta.iter().copied());
    }
    if let Some(x) = &bundle.index.expected.domain_volume {
        v.extend(
            x.theta
                .iter()
                .zip(&x.epoch)
                .filter(|(_, e)| **e == k)
                .map(|(t, _)| *t),
        );
    }
    let tol = 1e-12 * bundle.period();
    v.retain(|t| *t >= from - tol && *t <= to + tol);
    // (a zero with a sign from the multiples of the step reads badly)
    for t in &mut v {
        *t += 0.0;
    }
    v.sort_by(f64::total_cmp);
    v.dedup_by(|a, b| (*a - *b).abs() <= tol);
    v
}

/// The largest non-orthogonality of the interior faces (degrees) and the
/// largest aspect ratio of the cells of `mesh` with the geometry `m`.
pub fn quality(mesh: &Mesh, m: &Moved) -> (f64, f64) {
    let at = |s: &foehncraft_fv::disc::Soa3, i: usize| [s.x[i], s.y[i], s.z[i]];
    let norm = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let mut angle = 0.0_f64;
    for f in 0..mesh.n_interior_faces() {
        let (p, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
        if n >= mesh.n_cells {
            continue;
        }
        let s = at(&m.face_area, f);
        let (a, b) = (at(&m.cell_centroid, p), at(&m.cell_centroid, n));
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let cos = (s[0] * d[0] + s[1] * d[1] + s[2] * d[2]) / (norm(s) * norm(d));
        // a NaN (a face without area, two cells on one point) stays a NaN
        let deg = cos.clamp(-1.0, 1.0).acos().to_degrees();
        if deg > angle || deg.is_nan() {
            angle = deg;
        }
    }
    let mut aspect = 0.0_f64;
    for c in 0..mesh.n_cells {
        let x = at(&m.cell_centroid, c);
        let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
        for (f, _) in mesh.cell_face_iter(c) {
            let y = at(&m.face_centroid, f);
            let d = norm([y[0] - x[0], y[1] - x[1], y[2] - x[2]]);
            lo = lo.min(d);
            hi = hi.max(d);
        }
        let r = hi / lo;
        if r > aspect || r.is_nan() {
            aspect = r;
        }
    }
    (angle, aspect)
}

/// The largest |Σ_f ±δV_f − ΔV| / V of the cells of `mesh` for the move
/// from the volumes `before` to `m`.
fn closure(mesh: &Mesh, before: &[f64], m: &Moved) -> f64 {
    let mut worst = 0.0_f64;
    for c in 0..mesh.n_cells {
        let mut s = 0.0;
        for (f, is_nb) in mesh.cell_face_iter(c) {
            s += if is_nb { -m.swept[f] } else { m.swept[f] };
        }
        let v = m.cell_volume[c];
        let e = (s - (v - before[c])).abs() / v.abs();
        if e > worst || e.is_nan() {
            worst = e;
        }
    }
    worst
}

/// How many values of `a` and `b` differ in their bits (a length that
/// differs counts as one more).
fn differing(a: &[f64], b: &[f64]) -> usize {
    a.iter()
        .zip(b)
        .filter(|(x, y)| x.to_bits() != y.to_bits())
        .count()
        + usize::from(a.len() != b.len())
}

/// As [`differing`], for vectors.
fn differing3(a: &[[f64; 3]], b: &[[f64; 3]]) -> usize {
    differing(a.as_flattened(), b.as_flattened())
}

/// The host's reference for one angle: moves the nodes of `host` (at the
/// positions of the angle before) by the rule of the format with the plain
/// host loop, computes the reference geometry and the swept volumes
/// ([`foehncraft_mesh::geometry`]) and counts the values of the device's
/// `m` whose bits differ.
fn against_host(
    rest: &Mesh,
    host: &mut Mesh,
    weights: &[f64],
    disp: &[[f64; 3]],
    m: &Moved,
) -> usize {
    let n = rest.n_points();
    let new: Vec<[f64; 3]> = rest
        .points
        .iter()
        .enumerate()
        .map(|(i, x)| {
            let mut y = *x;
            for (b, d) in disp.iter().enumerate() {
                for a in 0..3 {
                    y[a] += weights[b * n + i] * d[a];
                }
            }
            y
        })
        .collect();
    let old = std::mem::replace(&mut host.points, new);
    let geo = Geometry::compute(host);
    let g = m.host_geometry(rest.n_halo);
    let swept: Vec<f64> = (0..rest.n_faces())
        .map(|f| swept_volume(host, &old, &host.points, f))
        .collect();
    differing3(&m.host_points(), &host.points)
        + differing3(&g.face_area, &geo.face_area)
        + differing3(&g.face_centroid, &geo.face_centroid)
        + differing(&g.cell_volume, &geo.cell_volume)
        + differing3(&g.cell_centroid, &geo.cell_centroid)
        + differing(&m.swept, &swept)
}

/// BLAKE3 of everything a device computed for one angle.
#[cfg(feature = "blake3")]
fn digest(m: &Moved) -> Option<String> {
    let mut h = blake3::Hasher::new();
    let mut put = |v: &[f64]| {
        for x in v {
            h.update(&x.to_le_bytes());
        }
    };
    for s in [&m.points, &m.face_area, &m.face_centroid, &m.cell_centroid] {
        put(&s.x);
        put(&s.y);
        put(&s.z);
    }
    put(&m.cell_volume);
    put(&m.swept);
    Some(h.finalize().to_hex().to_string())
}

#[cfg(not(feature = "blake3"))]
fn digest(_: &Moved) -> Option<String> {
    None
}

/// Writes the moved mesh of one angle for the viewer.
#[cfg(feature = "hdf5")]
#[allow(clippy::too_many_arguments)]
fn write_frame(
    path: &Path,
    bundle: &Bundle,
    mesh: &Mesh,
    weights: &[Vec<f64>],
    m: &Moved,
    ratio: &[f64],
    epoch: usize,
    theta: f64,
) -> Result<()> {
    use foehncraft_mesh::vtkhdf::{Attr, CellField, NodeField, write_blocks_with_nodes};
    let mut moved = mesh.clone();
    moved.points = m.host_points();
    let names: Vec<String> = bundle
        .index
        .bodies
        .iter()
        .map(|b| format!("weight_{}", b.name))
        .collect();
    let nodes: Vec<NodeField> = names
        .iter()
        .zip(weights)
        .map(|(n, w)| NodeField { name: n, values: w })
        .collect();
    write_blocks_with_nodes(
        path,
        &moved,
        &[
            CellField {
                name: "volume_ratio",
                values: ratio,
            },
            CellField {
                name: "volume",
                values: &m.cell_volume,
            },
        ],
        &[],
        &nodes,
        &[
            (
                "foehncraft_format",
                Attr::Str("foehncraft.motion-replay-frame"),
            ),
            ("crank_angle_deg", Attr::F64(theta)),
            ("epoch", Attr::U64(epoch as u64)),
        ],
        foehncraft_mesh::vtkhdf::BLOCK_CELLS,
    )
}

#[cfg(not(feature = "hdf5"))]
#[allow(clippy::too_many_arguments)]
fn write_frame(
    _: &Path,
    _: &Bundle,
    _: &Mesh,
    _: &[Vec<f64>],
    _: &Moved,
    _: &[f64],
    _: usize,
    _: f64,
) -> Result<()> {
    anyhow::bail!("this build has no HDF5 (feature `hdf5`): no frames")
}

/// Replays the bundle of `o` and writes the files; `line` gets the
/// progress. The report says whether every check passed
/// ([`Report::passed`]); an error is a bundle that cannot be read at all
/// (MOV005, MOV006) or a device that cannot be created.
pub fn run(o: &Options, line: &mut dyn FnMut(&str)) -> Result<Report> {
    let clock = std::time::Instant::now();
    if !(o.step.is_finite() && o.step > 0.0) {
        return Err(diag::err(Diagnostic::new(
            diag::MOTION_REPLAY,
            format!(
                "the step of the replay is {} degrees, not a positive angle",
                o.step
            ),
        )));
    }
    let bundle = Bundle::open(&o.bundle)?;
    let period = bundle.period();
    if period / o.step > 1.0e6 {
        return Err(diag::err(Diagnostic::new(
            diag::MOTION_REPLAY,
            format!(
                "a step of {} degrees gives more than a million angles per period of {period} \
                 degrees",
                o.step
            ),
        )));
    }
    let mut notes = bundle.notes.clone();
    if let Some(n) = bundle.verify_files()? {
        notes.push(n);
    }
    let ix = &bundle.index;
    let cert = ix.certificate.as_ref().context("certificate")?;
    line(&format!(
        "motion bundle {} (format {} {}): {} bodies, {} epochs, period {period} degrees",
        o.bundle.display(),
        ix.format,
        ix.format_version,
        ix.bodies.len(),
        ix.epochs.len()
    ));
    if let Some(dir) = &o.output {
        std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
    }

    let lim = &cert.limits;
    let mut positive = Tally::new(
        "positive_volumes",
        Some(0.0),
        false,
        "the smallest V(θ)/V(rest) of a cell; a cell without positive volume fails",
    );
    let mut gcl = Tally::new(
        "space_conservation",
        Some(CLOSURE_LIMIT),
        true,
        "the largest |Σ_f ±δV_f − ΔV| / V of a cell between two angles",
    );
    let mut ratio_limit = Tally::new(
        "min_volume_ratio",
        lim.min_volume_ratio,
        false,
        "the smallest V(θ)/V(rest) against the limit of the certificate",
    );
    let mut angle_limit = Tally::new(
        "max_non_orthogonality_deg",
        lim.max_non_orthogonality_deg,
        true,
        "the largest non-orthogonality of an interior face against the limit of the certificate",
    );
    let mut aspect_limit = Tally::new(
        "max_aspect_ratio",
        lim.max_aspect_ratio,
        true,
        "the largest aspect ratio of a cell against the limit of the certificate",
    );
    let expected_tol = ix
        .expected
        .domain_volume
        .as_ref()
        .and_then(|x| x.tolerance)
        .unwrap_or(VOLUME_TOLERANCE);
    let mut expected = Tally::new(
        "expected_domain_volume",
        Some(expected_tol),
        true,
        "the relative difference of the domain volume to expected.domain_volume of the bundle",
    );
    let mut c_volume = Tally::new(
        "certificate_domain_volume",
        Some(VOLUME_TOLERANCE),
        true,
        "the relative difference of the domain volume to the certificate",
    );
    let mut c_ratio = Tally::new(
        "certificate_min_volume_ratio",
        Some(VOLUME_RATIO_TOLERANCE),
        true,
        "the difference of the smallest volume ratio to the certificate",
    );
    let mut c_angle = Tally::new(
        "certificate_max_non_orthogonality_deg",
        Some(ANGLE_TOLERANCE),
        true,
        "the difference of the largest non-orthogonality to the certificate (degrees; the bound \
         grows by 1e-6 of the angle)",
    );
    let mut c_aspect = Tally::new(
        "certificate_max_aspect_ratio",
        Some(RATIO_TOLERANCE),
        true,
        "the relative difference of the largest aspect ratio to the certificate",
    );
    let mut host_check = Tally::new(
        "device_against_host",
        Some(0.0),
        true,
        "the number of values of the device (positions, face areas and centroids, cell volumes \
         and centroids, swept volumes) at one angle whose bits differ from the host's reference \
         geometry; computed with `check_host` only",
    );

    let tol = 1e-12 * period;
    let same = |a: f64, b: f64| (a - b).abs() <= tol;
    let mut rows: Vec<Row> = Vec::new();
    let mut epochs = Vec::new();
    let mut frames = Vec::new();
    let mut device_name = o.backend.clone();
    for (k, e) in ix.epochs.iter().enumerate() {
        let em = bundle.read_epoch(k)?;
        notes.extend(em.warnings.iter().map(|w| format!("epoch {k}: {w}")));
        let mesh = &em.mesh;
        let layout = Layout::of(mesh);
        let rest = motion_device::soa_of(&mesh.points);
        let weights: Vec<f64> = em.weights.iter().flatten().copied().collect();
        let mut dev = motion_device::create(
            &o.backend,
            &Setup {
                layout: &layout,
                rest: &rest,
                weights: &weights,
                bodies: em.weights.len(),
            },
            &o.ptx,
        )?;
        device_name = dev.name().to_string();
        // the rest position: the reference volumes of the volume ratio
        let zero = vec![[0.0; 3]; ix.bodies.len()];
        let at_rest = dev.advance(&zero, false)?;
        let v_rest = at_rest.cell_volume.clone();
        let list = angles(&bundle, k, o.step);
        line(&format!(
            "epoch {k}: {} ({} cells, {} faces, {} nodes), {} angles from {} to {} degrees on \
             `{device_name}`",
            e.mesh.display(),
            mesh.n_cells,
            mesh.n_faces(),
            mesh.n_points(),
            list.len(),
            e.valid_from,
            e.valid_to
        ));
        let c = bundle.certificate(k);
        let every = if o.frames == 0 {
            usize::MAX
        } else {
            (list.len().saturating_sub(1) / o.frames.max(1)).max(1)
        };
        let mut before = v_rest.clone();
        let mut host = o.check_host.then(|| mesh.clone());
        for (i, &theta) in list.iter().enumerate() {
            let disp = bundle.displacements(k, theta);
            let m = dev.advance(&disp, true)?;
            if let Some(host) = &mut host {
                let n = against_host(mesh, host, &weights, &disp, &m);
                host_check.take(n as f64, n == 0, k, theta);
            }
            let ratio: Vec<f64> = m
                .cell_volume
                .iter()
                .zip(&v_rest)
                .map(|(v, r)| v / r)
                .collect();
            // (a NaN is neither below nor above: take it as the smallest)
            let lo =
                ratio.iter().copied().fold(
                    f64::INFINITY,
                    |a, r| if r < a || r.is_nan() { r } else { a },
                );
            let hi = ratio.iter().copied().fold(0.0_f64, f64::max);
            let volume = m.cell_volume.iter().copied().exact_sum();
            let (deg, aspect) = quality(mesh, &m);
            let cl = closure(mesh, &before, &m);
            positive.take(lo, lo > 0.0, k, theta);
            gcl.take(cl, cl <= CLOSURE_LIMIT, k, theta);
            ratio_limit.take(lo, lim.min_volume_ratio.is_none_or(|l| lo >= l), k, theta);
            angle_limit.take(
                deg,
                lim.max_non_orthogonality_deg.is_none_or(|l| deg <= l),
                k,
                theta,
            );
            aspect_limit.take(
                aspect,
                lim.max_aspect_ratio.is_none_or(|l| aspect <= l),
                k,
                theta,
            );
            if let Some(x) = &ix.expected.domain_volume {
                for j in 0..x.theta.len() {
                    if x.epoch[j] == k && same(x.theta[j], theta) {
                        let d = (volume - x.value[j]).abs() / x.value[j].abs();
                        expected.take(d, d <= expected_tol, k, theta);
                    }
                }
            }
            if let Some(c) = c {
                for j in 0..c.theta.len() {
                    if !same(c.theta[j], theta) {
                        continue;
                    }
                    if let Some(&want) = c.domain_volume.get(j) {
                        let d = (volume - want).abs() / want.abs();
                        c_volume.take(d, d <= VOLUME_TOLERANCE, k, theta);
                    }
                    if let Some(&want) = c.min_volume_ratio.get(j) {
                        let d = (lo - want).abs();
                        c_ratio.take(d, d <= VOLUME_RATIO_TOLERANCE, k, theta);
                    }
                    if let Some(&want) = c.max_non_orthogonality_deg.get(j) {
                        let d = (deg - want).abs();
                        c_angle.take(
                            d,
                            d <= ANGLE_TOLERANCE + ANGLE_RELATIVE * want.abs(),
                            k,
                            theta,
                        );
                    }
                    if let Some(&want) = c.max_aspect_ratio.get(j) {
                        let d = (aspect - want).abs() / want.abs();
                        c_aspect.take(d, d <= RATIO_TOLERANCE, k, theta);
                    }
                }
            }
            if let Some(dir) = &o.output
                && (i % every == 0 || i + 1 == list.len())
                && o.frames > 0
            {
                let file = PathBuf::from(format!("frame_e{k:03}_{i:05}.vtkhdf"));
                write_frame(
                    &dir.join(&file),
                    &bundle,
                    mesh,
                    &em.weights,
                    &m,
                    &ratio,
                    k,
                    theta,
                )?;
                frames.push(Frame {
                    epoch: k,
                    theta,
                    file,
                });
            }
            rows.push(Row {
                epoch: k,
                theta,
                s: bundle.motions.iter().map(|law| law.s(theta)).collect(),
                domain_volume: volume,
                min_volume_ratio: lo,
                max_volume_ratio: hi,
                max_non_orthogonality_deg: deg,
                max_aspect_ratio: aspect,
                closure: cl,
                digest: digest(&m),
            });
            before = m.cell_volume;
        }
        epochs.push(EpochSummary {
            index: k,
            mesh: e.mesh.clone(),
            cells: mesh.n_cells,
            faces: mesh.n_faces(),
            points: mesh.n_points(),
            angles: list.len(),
            from: e.valid_from,
            to: e.valid_to,
        });
    }

    // at an event both meshes fill the same domain
    let mut event = Tally::new(
        "event_domain_volume",
        Some(EVENT_TOLERANCE),
        true,
        "the relative difference of the domain volumes of the two meshes of an event (a bound \
         for exact cell layers, kind `layers`; reported for other kinds)",
    );
    let volume_at = |k: usize, theta: f64| {
        rows.iter()
            .find(|r| r.epoch == k && same(r.theta, theta))
            .map(|r| r.domain_volume)
    };
    for ev in &ix.events {
        let to = &ix.epochs[ev.to];
        if let (Some(a), Some(b)) = (volume_at(ev.from, ev.theta), volume_at(ev.to, to.start)) {
            let d = (a - b).abs() / a.abs();
            event.take(
                d,
                ev.kind != "layers" || d <= EVENT_TOLERANCE,
                ev.from,
                ev.theta,
            );
        }
    }

    // the transfer file of an event closes against its two meshes (engine
    // stage EN1): what a run needs to pass the event
    let closure_limit = cert
        .limits
        .closure
        .unwrap_or(crate::handover::CLOSURE_LIMIT);
    let mut transfer = Tally::new(
        "transfer_closure",
        Some(closure_limit),
        true,
        "the largest closure measure of the transfer file of an event against the two epoch \
         meshes at the angle of the event (rows, columns, first moments, identity cells; \
         relative; the bound is `certificate.limits.closure`, 1e-10 without it)",
    );
    for ev in &ix.events {
        match crate::handover::event_closure(&bundle, ev.index, f64::INFINITY)? {
            Some((c, ..)) => {
                let w = c.worst();
                transfer.take(w, w <= closure_limit, ev.from, ev.theta);
            }
            None => {
                if let Some(t) = &ev.transfer {
                    notes.push(format!(
                        "event {} names the transfer file {}, which is not in the bundle: a run \
                         cannot pass this event ({})",
                        ev.index,
                        t.display(),
                        diag::MOTION_TRANSFER
                    ));
                }
            }
        }
    }

    // the closed valves (engine stage EN2): the meshes part and join the
    // regions that the events name, and no transfer crosses a closed seal
    let mut seals = Tally::new(
        "seal_regions",
        Some(0.0),
        true,
        "events whose epoch meshes do not part or join the regions that the event names, or \
         whose transfer carries gas across a closed seal (their number must be 0)",
    );
    if bundle.has_seals() {
        for l in crate::seals::describe(&bundle) {
            line(&format!("  {l}"));
        }
        for ev in &ix.events {
            let bad = match crate::seals::replay_event(&bundle, ev.index) {
                Ok(()) => 0.0,
                Err(e) => {
                    notes.push(format!("{e:#}"));
                    1.0
                }
            };
            seals.take(bad, bad == 0.0, ev.from, ev.theta);
        }
    }

    let checks: Vec<Check> = [
        positive,
        gcl,
        ratio_limit,
        angle_limit,
        aspect_limit,
        expected,
        c_volume,
        c_ratio,
        c_angle,
        c_aspect,
        event,
        transfer,
        seals,
        host_check,
    ]
    .into_iter()
    .map(Tally::done)
    .collect();
    for c in &checks {
        let what = if c.count == 0 {
            "nothing to check".to_string()
        } else {
            format!(
                "worst {:.3e}{} at epoch {}, {} degrees ({} values)",
                c.worst,
                c.limit
                    .map_or(String::new(), |l| format!(" (bound {l:.3e})")),
                c.epoch.unwrap_or(0),
                c.theta.unwrap_or(0.0),
                c.count
            )
        };
        line(&format!(
            "  {} {}: {what}",
            if c.passed { "ok    " } else { "FAILED" },
            c.name
        ));
    }
    if ix
        .certificate
        .as_ref()
        .is_some_and(|c| c.epochs.iter().any(|e| !e.min_clearance.is_empty()))
    {
        notes.push(
            "min_clearance and max_boundary_deviation of the certificate are the mesher's \
             numbers; the replay does not compute them again"
                .to_string(),
        );
    }
    let report = Report {
        format: "foehncraft.motion-replay".into(),
        format_version: 1,
        bundle: o.bundle.clone(),
        bundle_format_version: ix.format_version.clone(),
        device: device_name,
        step: o.step,
        period,
        bodies: ix.bodies.iter().map(|b| b.name.clone()).collect(),
        passed: checks.iter().all(|c| c.passed),
        checks,
        epochs,
        rows,
        frames,
        notes,
        seconds: clock.elapsed().as_secs_f64(),
    };
    if let Some(dir) = &o.output {
        let json = dir.join("replay.json");
        std::fs::write(&json, serde_json::to_string_pretty(&report)? + "\n")
            .with_context(|| format!("writing {}", json.display()))?;
        let csv = dir.join("replay.csv");
        std::fs::write(&csv, report.csv()).with_context(|| format!("writing {}", csv.display()))?;
    }
    Ok(report)
}

impl Report {
    /// The rows as CSV: one line per epoch and angle.
    pub fn csv(&self) -> String {
        let mut t = String::from("epoch,theta_deg");
        for b in &self.bodies {
            let _ = write!(t, ",s_{b}_m");
        }
        t.push_str(
            ",domain_volume_m3,min_volume_ratio,max_volume_ratio,max_non_orthogonality_deg,\
             max_aspect_ratio,closure,digest\n",
        );
        for r in &self.rows {
            let _ = write!(t, "{},{:e}", r.epoch, r.theta);
            for s in &r.s {
                let _ = write!(t, ",{s:e}");
            }
            let _ = writeln!(
                t,
                ",{:e},{:e},{:e},{:e},{:e},{:e},{}",
                r.domain_volume,
                r.min_volume_ratio,
                r.max_volume_ratio,
                r.max_non_orthogonality_deg,
                r.max_aspect_ratio,
                r.closure,
                r.digest.as_deref().unwrap_or("")
            );
        }
        t
    }

    /// The failed checks as one diagnostic (MOV008), `None` when all
    /// passed.
    pub fn failure(&self) -> Option<Diagnostic> {
        let failed: Vec<String> = self
            .checks
            .iter()
            .filter(|c| !c.passed)
            .map(|c| {
                format!(
                    "{} (worst {:.3e}{} at epoch {}, {} degrees)",
                    c.name,
                    c.worst,
                    c.limit
                        .map_or(String::new(), |l| format!(", bound {l:.3e}")),
                    c.epoch.unwrap_or(0),
                    c.theta.unwrap_or(0.0)
                )
            })
            .collect();
        (!failed.is_empty()).then(|| {
            Diagnostic::new(
                diag::MOTION_REPLAY,
                format!(
                    "the replay of the motion bundle {} failed {} of {} checks: {}",
                    self.bundle.display(),
                    failed.len(),
                    self.checks.len(),
                    failed.join("; ")
                ),
            )
        })
    }
}
