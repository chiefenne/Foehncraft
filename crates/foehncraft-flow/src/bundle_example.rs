//! An example motion bundle written by the solver (tool `motion.example`,
//! engine stage EN0): a box-shaped chamber between a fixed head and a
//! piston on a crank, as one epoch of format `koflcraft.motion-bundle` 0.2
//! or, with `layers`, as several epochs with layer events and their
//! transfer files (stage EN1).
//!
//! The mesher (KoflCraft, `motion.build`) is the program that writes
//! bundles; this one is a fixture for the reader, the motion device and
//! the replay, and the mesh of the gallery example. It needs no input
//! file:
//!
//! - **Geometry.** A chamber of square section `bore` × `bore` from the
//!   head at x = 0 to the piston. The piston follows the crank and rod law
//!   with `stroke` and `rod` along the axis (−1, 0, 0), which points from
//!   the piston to the head; the clearance at top dead centre gives the
//!   `compression_ratio`. The mesh is stored at bottom dead centre (the
//!   rest angle 180°), where the cells are largest.
//! - **Weights.** A node at the rest position x₀ has the weight x₀/H (H the
//!   height at rest), exactly 1 on the piston and exactly 0 on the head:
//!   the chamber is compressed evenly, the nodes of the four side walls
//!   slide in their planes.
//! - **Patches.** `piston` (the body), `head` (fixed) and the four side
//!   walls `ymin`, `ymax`, `zmin`, `zmax` (sliding).
//! - **Expected values.** The volume of the chamber, bore² (h_c − s(θ)),
//!   in closed form: the replay must find it from the moved nodes to
//!   1e-12.
//! - **Certificate.** The numbers of section 7 of the format at every
//!   multiple of 15°, computed with the kernel bodies of the solver from
//!   the mesh file as it was written. The real evidence that two programs
//!   mean the same numbers comes with the bundles of the mesher.
//!
//! Not written: `mesh-evidence.json`, `min_clearance` and
//! `max_boundary_deviation` (the mesher's own numbers).
//!
//! # Layer events (engine stage EN1)
//!
//! With `layers` the cycle is cut into epochs whose meshes have other
//! numbers of cell layers along the axis, with an event and a transfer
//! file (`koflcraft.motion-transfer`) between them, as the mesher writes
//! them for a cylinder (`kind = "layers"`): the fixture of the hand-over
//! between epoch meshes.
//!
//! - `layers = [3, 6, 12]` gives three bands of the chamber height from
//!   the top dead centre to the bottom one with 3, 6 and 12 layers in the
//!   part that is compressed. The band changes where the layer thickness
//!   of the two neighbours is as far above the thickness at rest as below
//!   it (the height t √(n_a n_b) with t the thickness at the bottom dead
//!   centre), at an angle rounded to 0.001°.
//! - `keep` layers next to the head stay as they are in every epoch (half
//!   the clearance thick together, weight 0): their cells are the identity
//!   cells of the transfers.
//! - Every epoch stores its mesh at its start angle and is certified from
//!   `overlap` degrees before it (the level before of a time scheme after
//!   an event). The last epoch hands over to the first one where the cycle
//!   starts again; the two have the same mesh there, so that transfer has
//!   identity cells only.
//! - The overlap of a new cell with an old one is the common part of two
//!   layers of one column: its volume and centroid in closed form.

use anyhow::Result;
use foehncraft_mesh::generate::Kind;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

fn bore() -> f64 {
    0.086
}
fn rod() -> f64 {
    0.148
}
fn ratio() -> f64 {
    10.0
}
fn cells() -> [usize; 3] {
    [12, 10, 10]
}
fn period() -> f64 {
    720.0
}

/// The example: an engine-like chamber with generic dimensions.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExampleSpec {
    /// Side of the square section (m).
    #[serde(default = "bore")]
    pub bore: f64,
    /// Stroke of the piston (m).
    #[serde(default = "bore")]
    pub stroke: f64,
    /// Length of the connecting rod (m).
    #[serde(default = "rod")]
    pub rod: f64,
    /// Largest over smallest volume of the chamber.
    #[serde(default = "ratio")]
    pub compression_ratio: f64,
    /// Cell type: `hex`, `tet`, `poly` or `mixed`.
    #[serde(default)]
    pub kind: Kind,
    /// Intervals along the axis and across (for `hex`; the other types
    /// are made from this grid).
    #[serde(default = "cells")]
    pub cells: [usize; 3],
    /// Node perturbation as a fraction of the local interval (0 to 0.3).
    #[serde(default)]
    pub perturb: f64,
    /// Period of the cycle (degrees): 720 for four strokes, 360 for two.
    #[serde(default = "period")]
    pub period: f64,
    /// Layer events (engine stage EN1): the number of cell layers along
    /// the axis in each band of the chamber height, from the top dead
    /// centre to the bottom one (`cells[0]` is not used then). Empty: one
    /// epoch, no events. Needs `kind = "hex"` without perturbation.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub layers: Vec<usize>,
    /// With `layers`: layers next to the head that every epoch keeps (the
    /// identity cells of the transfers).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub keep: usize,
    /// With `layers`: the range before its start an epoch is certified
    /// for (degrees; default 2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub overlap: Option<f64>,
    /// The piston moves at constant speed between the dead centres (a
    /// table with linear interpolation, `rod` is not used) instead of on
    /// a crank: a fluid it pushes out through the head stays a uniform
    /// stream (the plug-flow check of the hand-over).
    #[serde(default, skip_serializing_if = "is_false")]
    pub ramp: bool,
    /// A flat chamber with one plate valve that closes (engine stage EN2,
    /// [`crate::valve_example`]): two epochs with a seal; `bore`, `stroke`
    /// and `rod` hold, `compression_ratio` and `cells` are not used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub valve: Option<crate::valve_example::ValveSpec>,
    /// A square chamber filled through a flat channel with a gate (engine
    /// stage EN4, [`crate::gate_example`]): `bore`, `stroke`, `rod`,
    /// `compression_ratio`, `layers`, `keep` and `overlap` hold, and
    /// `cells[0]` without `layers`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gate: Option<crate::gate_example::GateSpec>,
    /// A round cylinder with a fixed open valve (engine stage EN4,
    /// [`crate::fixed_valve_example`]): `bore`, `stroke`, `rod`,
    /// `compression_ratio` (the largest by the smallest distance of the
    /// piston from the head), `period`, `layers`, `keep`, `overlap` and,
    /// without `layers`, `cells[0]` hold for it too.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fixed_valve: Option<crate::fixed_valve_example::FixedValveSpec>,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

fn is_false(b: &bool) -> bool {
    !*b
}

impl Default for ExampleSpec {
    fn default() -> Self {
        Self {
            bore: bore(),
            stroke: bore(),
            rod: rod(),
            compression_ratio: ratio(),
            kind: Kind::Hex,
            cells: cells(),
            perturb: 0.0,
            period: period(),
            layers: Vec::new(),
            keep: 0,
            overlap: None,
            ramp: false,
            valve: None,
            gate: None,
            fixed_valve: None,
        }
    }
}

/// The format version of the fixtures without seals: the oldest one that
/// holds all they need.
#[cfg(feature = "hdf5")]
const VERSION: &str = "0.2";

/// Step of the certificate rows (degrees).
#[cfg(feature = "hdf5")]
pub(crate) const CERTIFICATE_STEP: f64 = 15.0;

/// Writes the example bundle of `spec` into the directory `dir` (made if
/// missing) and returns the files.
#[cfg(feature = "hdf5")]
pub fn write(dir: &Path, spec: &ExampleSpec) -> Result<Vec<PathBuf>> {
    use crate::bundle::{
        Body, Certificate, Epoch, EpochCertificate, Expected, ExpectedSeries, FORMAT, FileEntry,
        INDEX, Index, Law, LawCheck, Limits, Motion, Parameter,
    };
    use crate::motion_device::{self, Layout, Setup};
    use anyhow::Context as _;
    use foehncraft_core::exact::ExactSumIter as _;
    use foehncraft_mesh::generate::BoxSpec;
    use foehncraft_mesh::vtkhdf::{Attr, NodeField, write_blocks_with_nodes};
    use std::collections::BTreeMap;

    let fail = |msg: String| {
        crate::diag::err(crate::diag::Diagnostic::new(
            crate::diag::MOTION_BUNDLE_FORMAT,
            format!("motion.example: {msg}"),
        ))
    };
    let s = spec;
    for (name, v) in [("bore", s.bore), ("stroke", s.stroke), ("rod", s.rod)] {
        if !(v.is_finite() && v > 0.0) {
            return Err(fail(format!("{name} = {v} is not a positive length")));
        }
    }
    if !(s.compression_ratio.is_finite() && s.compression_ratio > 1.0) {
        return Err(fail(format!(
            "compression_ratio = {} must be above 1",
            s.compression_ratio
        )));
    }
    let law = if s.ramp {
        // top dead centre at 0, 360, ..., bottom dead centre between
        let half = (s.period / 180.0).round() as usize;
        Law::Table {
            theta: (0..half).map(|k| 180.0 * k as f64).collect(),
            s: (0..half)
                .map(|k| if k % 2 == 0 { 0.0 } else { -s.stroke })
                .collect(),
            interpolation: crate::bundle::Interpolation::Linear,
        }
    } else {
        Law::CrankSlider {
            stroke: s.stroke,
            rod: s.rod,
            pin_offset: 0.0,
            tdc: 0.0,
        }
    };
    let chambers = [s.valve.is_some(), s.gate.is_some(), s.fixed_valve.is_some()];
    if chambers.iter().filter(|c| **c).count() > 1 {
        return Err(fail(
            "`valve`, `gate` and `fixed_valve` are different chambers: give one of them".into(),
        ));
    }
    if let Some(v) = &s.valve {
        return crate::valve_example::write(dir, s, v, law);
    }
    if let Some(g) = &s.gate {
        return crate::gate_example::write(dir, s, g, law);
    }
    if let Some(v) = &s.fixed_valve {
        return crate::fixed_valve_example::write(dir, s, v, law);
    }
    let motion = Motion::new(&law, s.period, "piston")?;
    if !s.layers.is_empty() {
        return layers::write(dir, s, law, &motion);
    }
    if s.keep != 0 || s.overlap.is_some() {
        return Err(fail(
            "`keep` and `overlap` belong to `layers` (the epochs of layer events)".into(),
        ));
    }
    // heights of the chamber at top dead centre and at rest (bottom)
    let clearance = s.stroke / (s.compression_ratio - 1.0);
    let rest = 180.0;
    let height = clearance - motion.s(rest);

    let mut bx = BoxSpec::new(s.kind, 3, s.cells);
    bx.upper = [height, s.bore, s.bore];
    bx.perturb = s.perturb;
    let mut mesh = bx.generate().map_err(fail)?;
    mesh.rename_boundary("xmin", "head").map_err(fail)?;
    mesh.rename_boundary("xmax", "piston").map_err(fail)?;
    let mut weight: Vec<f64> = mesh
        .points
        .iter()
        .map(|x| (x[0] / height).clamp(0.0, 1.0))
        .collect();
    for (name, w) in [("head", 0.0), ("piston", 1.0)] {
        let p = mesh.boundary(name).context("boundary of the box")?;
        for f in p.range() {
            for &n in mesh.face(f) {
                weight[n as usize] = w;
            }
        }
    }

    std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
    let version = VERSION.to_string();
    let mesh_name = "epoch_000.vtkhdf";
    let mesh_path = dir.join(mesh_name);
    write_blocks_with_nodes(
        &mesh_path,
        &mesh,
        &[],
        &[],
        &[NodeField {
            name: "weight_piston",
            values: &weight,
        }],
        &[
            ("koflcraft_motion_format", Attr::Str(FORMAT)),
            ("koflcraft_motion_format_version", Attr::Str(&version)),
            ("koflcraft_motion_epoch", Attr::Str("0")),
        ],
        foehncraft_mesh::vtkhdf::BLOCK_CELLS,
    )?;

    // the certificate from the file as it was written: the mesh and the
    // weights as a reader gets them
    let (file, w) = foehncraft_mesh::format::vtkhdf::read_with_point_fields(
        &mesh_path,
        &foehncraft_mesh::format::ReadOptions::default(),
        &["weight_piston"],
    )
    .map_err(fail)?;
    let read = file.mesh;
    let layout = Layout::of(&read);
    let rest_points = motion_device::soa_of(&read.points);
    let mut dev = motion_device::create(
        "cpu",
        &Setup {
            layout: &layout,
            rest: &rest_points,
            weights: &w[0],
            bodies: 1,
        },
        Path::new(""),
    )?;
    let axis = [-1.0, 0.0, 0.0];
    let disp = |theta: f64| {
        let d = motion.s(theta) - motion.s(rest);
        [[d * axis[0], d * axis[1], d * axis[2]]]
    };
    let v_rest = dev.advance(&disp(rest), false)?.cell_volume;
    let n = (s.period / CERTIFICATE_STEP).round() as usize;
    let mut cert = EpochCertificate {
        index: 0,
        ..Default::default()
    };
    for i in 0..=n {
        let theta = (i as f64 * CERTIFICATE_STEP).min(s.period);
        let m = dev.advance(&disp(theta), false)?;
        let (deg, aspect) = crate::replay::quality(&read, &m);
        cert.theta.push(theta);
        cert.domain_volume
            .push(m.cell_volume.iter().copied().exact_sum());
        cert.min_volume_ratio.push(
            m.cell_volume
                .iter()
                .zip(&v_rest)
                .map(|(v, r)| v / r)
                .fold(f64::INFINITY, f64::min),
        );
        cert.max_non_orthogonality_deg.push(deg);
        cert.max_aspect_ratio.push(aspect);
    }
    let limits = Limits {
        min_volume_ratio: Some(0.5 / s.compression_ratio),
        max_non_orthogonality_deg: Some(80.0),
        max_aspect_ratio: Some(200.0),
        ..Default::default()
    };

    // the volume of the chamber in closed form, away from the angles of
    // the certificate too
    let expected: Vec<f64> = (0..=24).map(|i| i as f64 * s.period / 24.0 + 7.0).collect();
    let expected: Vec<f64> = expected.into_iter().filter(|t| *t <= s.period).collect();
    let volume = |theta: f64| s.bore * s.bore * (clearance - motion.s(theta));
    let check: Vec<f64> = (0..13).map(|i| i as f64 * s.period / 13.0).collect();

    let (_, blake3, sha256) = crate::engine::file_hash(&mesh_path)?;
    let Some(blake3) = blake3 else {
        let _ = sha256;
        return Err(fail(
            "this build has no BLAKE3 (feature `blake3`): the digests of a bundle cannot be \
             written"
                .into(),
        ));
    };
    let index = Index {
        format: FORMAT.into(),
        format_version: version,
        generator: serde_json::json!({
            "program": "foehncraft",
            "version": env!("CARGO_PKG_VERSION"),
            "tool": "motion.example",
            "case": "piston_box",
            "config": spec,
        }),
        parameter: Parameter {
            name: "crank_angle".into(),
            unit: "deg".into(),
            period: s.period,
        },
        bodies: vec![Body {
            name: "piston".into(),
            patches: vec!["piston".into()],
            sliding_patches: Vec::new(),
            axis,
            motion: law,
            check: LawCheck {
                s: check.iter().map(|&t| motion.s(t)).collect(),
                theta: check,
            },
            extra: BTreeMap::new(),
        }],
        sliding_patches: ["ymin", "ymax", "zmin", "zmax"]
            .iter()
            .map(|p| p.to_string())
            .collect(),
        fixed_patches: vec!["head".into()],
        seals: Vec::new(),
        regions: Vec::new(),
        epochs: vec![Epoch {
            index: 0,
            mesh: mesh_name.into(),
            rest,
            start: 0.0,
            end: s.period,
            valid_from: 0.0,
            valid_to: s.period,
            cells: Some(read.n_cells as u64),
            points: Some(read.n_points() as u64),
            weights: BTreeMap::from([("piston".to_string(), "weight_piston".to_string())]),
            closed_seals: Vec::new(),
            extra: BTreeMap::new(),
        }],
        events: Vec::new(),
        certificate: Some(Certificate {
            limits,
            epochs: vec![cert],
        }),
        expected: Expected {
            domain_volume: Some(ExpectedSeries {
                epoch: vec![0; expected.len()],
                value: expected.iter().map(|&t| volume(t)).collect(),
                theta: expected,
                tolerance: None,
            }),
            extra: BTreeMap::new(),
        },
        files: vec![FileEntry {
            path: mesh_name.into(),
            blake3,
        }],
        limitations: vec![
            "A fixture written by the solver's motion.example, not by the mesher: no \
             mesh-evidence.json, no min_clearance and no max_boundary_deviation."
                .into(),
            "One epoch: no events and no transfer files.".into(),
        ],
        extra: BTreeMap::new(),
    };
    let index_path = dir.join(INDEX);
    std::fs::write(&index_path, serde_json::to_string_pretty(&index)? + "\n")
        .with_context(|| format!("writing {}", index_path.display()))?;
    // what was written must read back
    crate::bundle::Bundle::open(dir).with_context(|| {
        format!(
            "the example chamber in {} does not keep its own limits (a strongly perturbed mesh \
             at a high compression ratio): lower `perturb` or `compression_ratio`",
            dir.display()
        )
    })?;
    Ok(vec![index_path, mesh_path])
}

/// Without HDF5 no epoch mesh can be written.
#[cfg(not(feature = "hdf5"))]
pub fn write(_: &Path, _: &ExampleSpec) -> Result<Vec<PathBuf>> {
    Err(crate::diag::err(crate::diag::Diagnostic::new(
        crate::diag::MOTION_BUNDLE_FILES,
        "motion.example: this build has no HDF5 (feature `hdf5`): the mesh of a motion bundle \
         is a VTKHDF file and cannot be written",
    )))
}

/// The example with layer events: several epochs and their transfer files
/// (engine stage EN1; see the module documentation).
#[cfg(feature = "hdf5")]
pub(crate) mod layers {
    use super::{CERTIFICATE_STEP, ExampleSpec, VERSION};
    use crate::bundle::{
        Body, Certificate, Epoch, EpochCertificate, Event, Expected, ExpectedSeries, FORMAT,
        FileEntry, INDEX, Index, Law, LawCheck, Limits, Motion, Parameter, TRANSFER_FORMAT,
    };
    use crate::motion_device::{self, Layout, Setup};
    use anyhow::{Context as _, Result};
    use foehncraft_core::exact::ExactSumIter as _;
    use foehncraft_mesh::Mesh;
    use foehncraft_mesh::generate::{BoxSpec, Kind};
    use foehncraft_mesh::vtkhdf::{Attr, NodeField, write_blocks_with_nodes};
    use std::collections::{BTreeMap, HashMap};
    use std::path::{Path, PathBuf};

    fn fail(msg: String) -> anyhow::Error {
        crate::diag::err(crate::diag::Diagnostic::new(
            crate::diag::MOTION_BUNDLE_FORMAT,
            format!("motion.example: {msg}"),
        ))
    }

    /// An epoch of the example: its band and its range.
    struct Part {
        band: usize,
        start: f64,
        end: f64,
    }

    /// The mesh of an epoch as a reader gets it, with the place of every
    /// cell: its layer from the head and its column.
    struct Stored {
        mesh: Mesh,
        weights: Vec<f64>,
        /// Layer and column of every cell.
        place: Vec<(usize, (usize, usize))>,
        /// The layers of the part that is compressed.
        moving: usize,
    }

    /// The angle between the top dead centre (0°) and the bottom one
    /// (180°) at which the chamber has the height `h`.
    fn angle_of(motion: &Motion, clearance: f64, h: f64) -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 180.0_f64);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if clearance - motion.s(mid) < h {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (0.5e3 * (lo + hi)).round() / 1e3
    }

    /// The angles between the bands of `layers`, from the top dead centre:
    /// the chamber has the height `clearance` there, and `kept` of it does
    /// not move.
    pub(crate) fn band_edges(
        motion: &Motion,
        clearance: f64,
        kept: f64,
        layers: &[usize],
        overlap: f64,
    ) -> Result<Vec<f64>> {
        let bands = layers.len();
        if bands < 2 || layers.contains(&0) || layers.windows(2).any(|w| w[0] >= w[1]) {
            return Err(fail(format!(
                "layers = {layers:?}: at least two numbers of layers, each above the one before \
                 (from the top dead centre to the bottom one)"
            )));
        }
        let bottom = clearance - motion.s(180.0);
        let thickness = (bottom - kept) / layers[bands - 1] as f64;
        let mut edges = Vec::new();
        for w in layers.windows(2) {
            let h = kept + thickness * ((w[0] * w[1]) as f64).sqrt();
            let a = angle_of(motion, clearance, h);
            let last = edges.last().copied().unwrap_or(0.0);
            if !(a > last + 2.0 * overlap && a < 180.0 - 2.0 * overlap) {
                return Err(fail(format!(
                    "layers = {layers:?}: the band of {} layers would end at {a} degrees, less \
                     than {} degrees from the band before or from the bottom dead centre; choose \
                     numbers of layers further apart",
                    w[0],
                    2.0 * overlap
                )));
            }
            edges.push(a);
        }
        if !(overlap > 0.0 && overlap.is_finite() && edges[0] > 2.0 * overlap) {
            return Err(fail(format!(
                "overlap = {overlap} degrees does not fit into the first band, which ends at {} \
                 degrees",
                edges[0]
            )));
        }
        Ok(edges)
    }

    pub(super) fn write(
        dir: &Path,
        s: &ExampleSpec,
        law: Law,
        motion: &Motion,
    ) -> Result<Vec<PathBuf>> {
        if s.kind != Kind::Hex || s.perturb != 0.0 {
            return Err(fail(
                "`layers` needs kind = \"hex\" without perturbation: the overlaps of the layers \
                 of two epochs are written in closed form"
                    .into(),
            ));
        }
        let overlap = s.overlap.unwrap_or(2.0);
        let revolutions = (s.period / 360.0).round() as usize;
        if (s.period - 360.0 * revolutions as f64).abs() > 1e-9 || revolutions == 0 {
            return Err(fail(format!(
                "period = {}: `layers` needs whole revolutions (360 or 720 degrees)",
                s.period
            )));
        }
        let clearance = s.stroke / (s.compression_ratio - 1.0);
        let height = |theta: f64| clearance - motion.s(theta);
        let kept = if s.keep > 0 { 0.5 * clearance } else { 0.0 };
        let edges = band_edges(motion, clearance, kept, &s.layers, overlap)?;
        // the epochs of the cycle: up the bands to the bottom dead centre
        // and down again, once per revolution; the band around a top dead
        // centre inside the cycle is one epoch
        let mut cuts: Vec<(f64, usize)> = Vec::new();
        for r in 0..revolutions {
            let base = 360.0 * r as f64;
            let milli = |x: f64| (1e3 * x).round() / 1e3;
            for (b, &a) in edges.iter().enumerate() {
                cuts.push((milli(base + a), b + 1));
            }
            for (b, &a) in edges.iter().enumerate().rev() {
                cuts.push((milli(base + 360.0 - a), b));
            }
        }
        let mut parts = vec![Part {
            band: 0,
            start: 0.0,
            end: cuts[0].0,
        }];
        for (i, &(a, band)) in cuts.iter().enumerate() {
            parts.push(Part {
                band,
                start: a,
                end: cuts.get(i + 1).map_or(s.period, |c| c.0),
            });
        }
        let axis = [-1.0, 0.0, 0.0];
        let (ny, nz) = (s.cells[1], s.cells[2]);
        std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
        let version = VERSION.to_string();

        // the mesh files
        let mut stored = Vec::new();
        let mut files = Vec::new();
        let mut paths = Vec::new();
        for (k, part) in parts.iter().enumerate() {
            let moving = s.layers[part.band];
            let n = s.keep + moving;
            let h = height(part.start);
            let mut bx = BoxSpec::new(Kind::Hex, 3, [n, ny, nz]);
            bx.upper = [h, s.bore, s.bore];
            let mut mesh = bx.generate().map_err(fail)?;
            mesh.rename_boundary("xmin", "head").map_err(fail)?;
            mesh.rename_boundary("xmax", "piston").map_err(fail)?;
            // the kept layers share `kept`, the others the rest
            let node = |i: usize| -> f64 {
                if i <= s.keep && s.keep > 0 {
                    kept * i as f64 / s.keep as f64
                } else {
                    kept + (h - kept) * (i - s.keep) as f64 / moving as f64
                }
            };
            let mut weight = Vec::with_capacity(mesh.points.len());
            for p in mesh.points.iter_mut() {
                let i = (p[0] / h * n as f64).round() as usize;
                p[0] = node(i);
                weight.push(if i <= s.keep {
                    0.0
                } else if i == n {
                    1.0
                } else {
                    (i - s.keep) as f64 / moving as f64
                });
            }
            let name = format!("epoch_{k:03}.vtkhdf");
            let path = dir.join(&name);
            write_blocks_with_nodes(
                &path,
                &mesh,
                &[],
                &[],
                &[NodeField {
                    name: "weight_piston",
                    values: &weight,
                }],
                &[
                    ("koflcraft_motion_format", Attr::Str(FORMAT)),
                    ("koflcraft_motion_format_version", Attr::Str(&version)),
                    ("koflcraft_motion_epoch", Attr::Str(&k.to_string())),
                ],
                foehncraft_mesh::vtkhdf::BLOCK_CELLS,
            )?;
            let (file, w) = foehncraft_mesh::format::vtkhdf::read_with_point_fields(
                &path,
                &foehncraft_mesh::format::ReadOptions::default(),
                &["weight_piston"],
            )
            .map_err(fail)?;
            let read = file.mesh;
            // the place of every cell, from its nodes at rest
            let place = (0..read.n_cells)
                .map(|c| {
                    let nodes = read.cell_nodes(c);
                    let mut x = [0.0; 3];
                    for &p in &nodes {
                        for (d, v) in x.iter_mut().enumerate() {
                            *v += read.points[p as usize][d] / nodes.len() as f64;
                        }
                    }
                    let layer = (0..n)
                        .find(|&i| x[0] < node(i + 1))
                        .context("a cell outside the chamber")?;
                    let col = (
                        ((x[1] / s.bore * ny as f64) as usize).min(ny - 1),
                        ((x[2] / s.bore * nz as f64) as usize).min(nz - 1),
                    );
                    Ok((layer, col))
                })
                .collect::<Result<Vec<_>>>()?;
            stored.push(Stored {
                mesh: read,
                weights: w.into_iter().next().context("the weights")?,
                place,
                moving,
            });
            files.push(name);
            paths.push(path);
        }

        // the certificates: every epoch from its certified start to its end
        let mut certs = Vec::new();
        for (k, (part, st)) in parts.iter().zip(&stored).enumerate() {
            let layout = Layout::of(&st.mesh);
            let rest_points = motion_device::soa_of(&st.mesh.points);
            let mut dev = motion_device::create(
                "cpu",
                &Setup {
                    layout: &layout,
                    rest: &rest_points,
                    weights: &st.weights,
                    bodies: 1,
                },
                Path::new(""),
            )?;
            let disp = |theta: f64| {
                let d = motion.s(theta) - motion.s(part.start);
                [[d * axis[0], d * axis[1], d * axis[2]]]
            };
            let v_rest = dev.advance(&disp(part.start), false)?.cell_volume;
            let mut angles = vec![part.start - overlap, part.start];
            let mut a =
                (part.start / CERTIFICATE_STEP).floor() * CERTIFICATE_STEP + CERTIFICATE_STEP;
            while a < part.end - 1e-9 {
                angles.push(a);
                a += CERTIFICATE_STEP;
            }
            angles.push(part.end);
            let mut cert = EpochCertificate {
                index: k,
                ..Default::default()
            };
            for theta in angles {
                let m = dev.advance(&disp(theta), false)?;
                let (deg, aspect) = crate::replay::quality(&st.mesh, &m);
                cert.theta.push(theta);
                cert.domain_volume
                    .push(m.cell_volume.iter().copied().exact_sum());
                cert.min_volume_ratio.push(
                    m.cell_volume
                        .iter()
                        .zip(&v_rest)
                        .map(|(v, r)| v / r)
                        .fold(f64::INFINITY, f64::min),
                );
                cert.max_non_orthogonality_deg.push(deg);
                cert.max_aspect_ratio.push(aspect);
            }
            certs.push(cert);
        }

        // the transfer files: the common parts of the layers of a column
        let mut events = Vec::new();
        let area = s.bore / ny as f64 * s.bore / nz as f64;
        for (k, part) in parts.iter().enumerate() {
            let to = (k + 1) % parts.len();
            let theta = part.end;
            let (a, b) = (&stored[k], &stored[to]);
            let h = height(theta);
            let edge = |moving: usize, i: usize| -> f64 {
                if i <= s.keep && s.keep > 0 {
                    kept * i as f64 / s.keep as f64
                } else {
                    kept + (h - kept) * (i - s.keep) as f64 / moving as f64
                }
            };
            let of_a: HashMap<(usize, (usize, usize)), u64> = a
                .place
                .iter()
                .enumerate()
                .map(|(c, &p)| (p, a.mesh.cell_id[c]))
                .collect();
            let same = a.moving == b.moving;
            let mut by_id: Vec<usize> = (0..b.mesh.n_cells).collect();
            by_id.sort_by_key(|&c| b.mesh.cell_id[c]);
            let mut identity = vec![-1_i64; b.mesh.n_cells];
            let (mut rows, mut offsets, mut columns) = (Vec::new(), vec![0_i64], Vec::new());
            let (mut volumes, mut centroids) = (Vec::new(), Vec::new());
            for &c in &by_id {
                let j = b.mesh.cell_id[c] as usize;
                let (layer, col) = b.place[c];
                if layer < s.keep || same {
                    identity[j] = of_a[&(layer, col)] as i64;
                    continue;
                }
                rows.push(j as i64);
                let (lo, hi) = (edge(b.moving, layer), edge(b.moving, layer + 1));
                for la in s.keep..s.keep + a.moving {
                    let (x0, x1) = (edge(a.moving, la).max(lo), edge(a.moving, la + 1).min(hi));
                    if x1 - x0 > 1e-12 * (hi - lo) {
                        columns.push(of_a[&(la, col)] as i64);
                        volumes.push(area * (x1 - x0));
                        centroids.push([
                            0.5 * (x0 + x1),
                            (col.0 as f64 + 0.5) * s.bore / ny as f64,
                            (col.1 as f64 + 0.5) * s.bore / nz as f64,
                        ]);
                    }
                }
                offsets.push(columns.len() as i64);
            }
            let name = format!("transfer_{k:03}.h5");
            let path = dir.join(&name);
            write_transfer(
                &path,
                &version,
                (k, to),
                (a.mesh.n_cells, b.mesh.n_cells),
                theta,
                &identity,
                &rows,
                &offsets,
                &columns,
                &volumes,
                &centroids,
            )?;
            events.push(Event {
                index: k,
                theta,
                from: k,
                to,
                kind: "layers".into(),
                transfer: Some(name.clone().into()),
                seals_opened: Vec::new(),
                seals_closed: Vec::new(),
                regions_joined: Vec::new(),
                regions_split: Vec::new(),
                extra: BTreeMap::from([(
                    "cells".to_string(),
                    serde_json::json!({
                        "identity": b.mesh.n_cells - rows.len(),
                        "rows": rows.len(),
                        "pairs": columns.len(),
                    }),
                )]),
            });
            files.push(name);
            paths.push(path);
        }

        // the volume of the chamber in closed form
        let expected: Vec<f64> = (0..=24)
            .map(|i| i as f64 * s.period / 24.0 + 7.0)
            .filter(|t| *t < s.period)
            .collect();
        let epoch_of = |theta: f64| {
            parts
                .iter()
                .position(|p| theta < p.end)
                .unwrap_or(parts.len() - 1)
        };
        let volume = |theta: f64| s.bore * s.bore * height(theta);
        let check: Vec<f64> = (0..13).map(|i| i as f64 * s.period / 13.0).collect();
        let mut entries = Vec::new();
        for name in &files {
            let (_, blake3, _) = crate::engine::file_hash(&dir.join(name))?;
            let Some(blake3) = blake3 else {
                return Err(fail(
                    "this build has no BLAKE3 (feature `blake3`): the digests of a bundle \
                     cannot be written"
                        .into(),
                ));
            };
            entries.push(FileEntry {
                path: name.into(),
                blake3,
            });
        }
        let index = Index {
            format: FORMAT.into(),
            format_version: version,
            generator: serde_json::json!({
                "program": "foehncraft",
                "version": env!("CARGO_PKG_VERSION"),
                "tool": "motion.example",
                "case": "piston_box_layers",
                "config": s,
            }),
            parameter: Parameter {
                name: "crank_angle".into(),
                unit: "deg".into(),
                period: s.period,
            },
            bodies: vec![Body {
                name: "piston".into(),
                patches: vec!["piston".into()],
                sliding_patches: Vec::new(),
                axis,
                motion: law,
                check: LawCheck {
                    s: check.iter().map(|&t| motion.s(t)).collect(),
                    theta: check,
                },
                extra: BTreeMap::new(),
            }],
            sliding_patches: ["ymin", "ymax", "zmin", "zmax"]
                .iter()
                .map(|p| p.to_string())
                .collect(),
            fixed_patches: vec!["head".into()],
            seals: Vec::new(),
            regions: Vec::new(),
            epochs: parts
                .iter()
                .zip(&stored)
                .enumerate()
                .map(|(k, (p, st))| Epoch {
                    index: k,
                    mesh: format!("epoch_{k:03}.vtkhdf").into(),
                    rest: p.start,
                    start: p.start,
                    end: p.end,
                    valid_from: p.start - overlap,
                    valid_to: p.end,
                    cells: Some(st.mesh.n_cells as u64),
                    points: Some(st.mesh.n_points() as u64),
                    weights: BTreeMap::from([("piston".to_string(), "weight_piston".to_string())]),
                    closed_seals: Vec::new(),
                    extra: BTreeMap::new(),
                })
                .collect(),
            events,
            certificate: Some(Certificate {
                limits: Limits {
                    min_volume_ratio: Some(0.5 / s.compression_ratio),
                    max_non_orthogonality_deg: Some(80.0),
                    max_aspect_ratio: Some(200.0),
                    closure: Some(crate::handover::CLOSURE_LIMIT),
                    ..Default::default()
                },
                epochs: certs,
            }),
            expected: Expected {
                domain_volume: Some(ExpectedSeries {
                    epoch: expected.iter().map(|&t| epoch_of(t)).collect(),
                    value: expected.iter().map(|&t| volume(t)).collect(),
                    theta: expected,
                    tolerance: None,
                }),
                extra: BTreeMap::new(),
            },
            files: entries,
            limitations: vec![
                "A fixture written by the solver's motion.example, not by the mesher: no \
                 mesh-evidence.json, no min_clearance and no max_boundary_deviation."
                    .into(),
                "The events change the number of cell layers of a box-shaped chamber; boundary \
                 faces have no transfer (/faces is reserved)."
                    .into(),
            ],
            extra: BTreeMap::new(),
        };
        let index_path = dir.join(INDEX);
        std::fs::write(&index_path, serde_json::to_string_pretty(&index)? + "\n")
            .with_context(|| format!("writing {}", index_path.display()))?;
        // what was written must read back, the transfers with it
        let bundle = crate::bundle::Bundle::open(dir).with_context(|| {
            format!(
                "the example chamber in {} does not keep its own limits",
                dir.display()
            )
        })?;
        for e in 0..bundle.index.events.len() {
            bundle.read_transfer(e)?;
        }
        let mut out = vec![index_path];
        out.extend(paths);
        Ok(out)
    }

    /// Writes a transfer file of format `koflcraft.motion-transfer`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn write_transfer(
        path: &Path,
        version: &str,
        (from, to): (usize, usize),
        (from_cells, to_cells): (usize, usize),
        theta: f64,
        identity: &[i64],
        rows: &[i64],
        offsets: &[i64],
        columns: &[i64],
        volumes: &[f64],
        centroids: &[[f64; 3]],
    ) -> Result<()> {
        use hdf5_metno as h5;
        let f = foehncraft_mesh::vtkhdf::hdf5_file()
            .with_fcpl(|p| p.obj_track_times(false))
            .create(path)
            .with_context(|| format!("creating {}", path.display()))?;
        let text = |name: &str, v: &str| -> Result<()> {
            let s: h5::types::VarLenUnicode = v.parse().map_err(|e| anyhow::anyhow!("{e:?}"))?;
            f.new_attr::<h5::types::VarLenUnicode>()
                .create(name)?
                .write_scalar(&s)?;
            Ok(())
        };
        let int = |name: &str, v: usize| -> Result<()> {
            f.new_attr::<i64>()
                .create(name)?
                .write_scalar(&(v as i64))?;
            Ok(())
        };
        text("format", TRANSFER_FORMAT)?;
        text("format_version", version)?;
        int("from_epoch", from)?;
        int("to_epoch", to)?;
        int("from_cells", from_cells)?;
        int("to_cells", to_cells)?;
        f.new_dataset::<f64>()
            .shape([1])
            .create("theta")?
            .write_raw(&[theta])?;
        let g = f.create_group("cells")?;
        let ints = |name: &str, v: &[i64]| -> Result<()> {
            g.new_dataset::<i64>()
                .shape([v.len()])
                .create(name)?
                .write_raw(v)?;
            Ok(())
        };
        ints("identity", identity)?;
        ints("rows", rows)?;
        ints("offsets", offsets)?;
        ints("columns", columns)?;
        g.new_dataset::<f64>()
            .shape([volumes.len()])
            .create("volumes")?
            .write_raw(volumes)?;
        let flat: Vec<f64> = centroids.iter().flatten().copied().collect();
        g.new_dataset::<f64>()
            .shape([centroids.len(), 3])
            .create("centroids")?
            .write_raw(&flat)?;
        Ok(())
    }
}
