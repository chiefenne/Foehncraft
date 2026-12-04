//! An example motion bundle written by the solver (tool `motion.example`,
//! engine stage EN0): a box-shaped chamber between a fixed head and a
//! piston on a crank, as one epoch of format `koflcraft.motion-bundle` 0.2.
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
        }
    }
}

/// Step of the certificate rows (degrees).
#[cfg(feature = "hdf5")]
const CERTIFICATE_STEP: f64 = 15.0;

/// Writes the example bundle of `spec` into the directory `dir` (made if
/// missing) and returns the files.
#[cfg(feature = "hdf5")]
pub fn write(dir: &Path, spec: &ExampleSpec) -> Result<Vec<PathBuf>> {
    use crate::bundle::{
        Body, Certificate, Epoch, EpochCertificate, Expected, ExpectedSeries, FORMAT, FileEntry,
        INDEX, Index, Law, LawCheck, Limits, MAJOR, MINORS, Motion, Parameter,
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
    let law = Law::CrankSlider {
        stroke: s.stroke,
        rod: s.rod,
        pin_offset: 0.0,
        tdc: 0.0,
    };
    let motion = Motion::new(&law, s.period, "piston")?;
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
    let version = format!("{MAJOR}.{}", MINORS[MINORS.len() - 1]);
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
