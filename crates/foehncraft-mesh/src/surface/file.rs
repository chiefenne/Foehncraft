//! The surface of a body from a file (D589): an STL, MurmelCraft's surface
//! file or a STEP file, told apart by their content.
//!
//! | File | Unit | Patches |
//! |---|---|---|
//! | STL, ASCII or binary | none in the file: millimetres unless `scale` says otherwise | the solids of an ASCII file; the attributes of a binary one |
//! | surface file of MurmelCraft (`.vtkhdf`, PolyData) | the one the file states (`length_unit`), else metres when it was made from a STEP file, else millimetres; `scale` is taken instead | its patches |
//! | STEP (`.step`, `.stp`) | in the file; `scale` is a factor on top (default 1) | the named faces, other faces after their part |
//!
//! The STEP reader and its triangles are the crate `mesh-step`, shared with
//! KoflCraft and MurmelCraft: the same file at the same resolution gives the
//! same triangles in all three programs.

use super::Surface;
use crate::format::stl::{self, Tagged};
use mesh_step::resolution::{Preset, Resolution as StepResolution, model_size};
use mesh_step::step::{is_step, read_step};
use mesh_step::tessellate::tessellate;
use std::path::Path;

/// How finely the faces of a STEP file are cut into triangles, by the
/// diagonal of its box.
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    Hash,
    serde::Serialize,
    serde::Deserialize,
    schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Resolution {
    /// Within 1/500 of the diagonal, 15° from triangle to triangle, edges up
    /// to 1/10 of it.
    Coarse,
    /// Within 1/2000 of the diagonal, 15°, edges up to 1/20 of it.
    Normal,
    /// Within 1/10000 of the diagonal, 5°, edges up to 1/40 of it (default).
    #[default]
    Fine,
}

/// What a surface came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Source {
    /// An STL file.
    Stl,
    /// A surface file of MurmelCraft.
    SurfaceFile,
    /// A STEP file.
    Step,
}

/// The factor to metres of a file that states no unit: millimetres.
const MILLIMETRES: f64 = 1e-3;

impl Source {
    /// In words.
    pub fn words(self) -> &'static str {
        match self {
            Source::Stl => "STL",
            Source::SurfaceFile => "surface file",
            Source::Step => "STEP",
        }
    }
}

/// The triangles of a file.
#[derive(Debug, Clone)]
pub struct Loaded {
    /// What the file is.
    pub source: Source,
    /// The factor from its coordinates to metres.
    pub scale: f64,
    /// The triangles in the unit of the file (STEP: in metres) with the patch
    /// of each; the patch names are empty for a binary STL, whose tags are
    /// its attributes.
    pub tagged: Tagged,
    /// What was left out of a STEP file.
    pub notes: Vec<String>,
}

impl Loaded {
    /// What was read, in words, for the log.
    pub fn words(&self) -> String {
        let mut w = format!(
            "{} with {} triangles",
            self.source.words(),
            self.tagged.triangles.len()
        );
        match self.source {
            Source::Step if self.scale == 1.0 => w += ", unit from the file",
            _ if self.scale == 1e-3 => w += ", in millimetres",
            _ if self.scale == 1.0 => w += ", in metres",
            _ if self.scale == 1e-2 => w += ", in centimetres",
            _ if self.scale == 0.0254 => w += ", in inches",
            s => {
                w += &format!(
                    ", {} times {}",
                    if s == Source::Step {
                        "metres"
                    } else {
                        "its numbers"
                    },
                    self.scale
                )
            }
        }
        for n in &self.notes {
            w += &format!("; {n}");
        }
        w
    }

    /// The triangles in metres, the patch of each and the patch names.
    pub fn into_metres(self) -> Tagged {
        let mut t = self.tagged;
        if self.scale != 1.0 {
            for x in t.triangles.iter_mut().flatten().flatten() {
                *x *= self.scale;
            }
        }
        t
    }

    /// The surface in metres.
    pub fn into_surface(self) -> Surface {
        Surface::new(&self.into_metres().triangles)
    }
}

/// Reads the surface in `path`. `scale` is the factor from its coordinates
/// to metres (default as in the table of the module), `resolution` the
/// fineness of a STEP file.
pub fn read(path: &Path, scale: Option<f64>, resolution: Resolution) -> Result<Loaded, String> {
    if let Some(s) = scale
        && !(s.is_finite() && s > 0.0)
    {
        return Err(format!("the scale must be a positive number, not {s}"));
    }
    let named = |e: String| format!("{}: {e}", path.display());
    let bytes = std::fs::read(path).map_err(|e| named(e.to_string()))?;
    let mut notes = Vec::new();
    let mut unit = MILLIMETRES;
    let (source, tagged) = if bytes.starts_with(b"\x89HDF\r\n\x1a\n") {
        drop(bytes);
        let (tagged, stated) = surface_file(path).map_err(named)?;
        unit = stated.unwrap_or(unit);
        (Source::SurfaceFile, tagged)
    } else if is_step(&bytes) {
        unit = 1.0; // read in metres
        (
            Source::Step,
            step(&bytes, resolution, &mut notes).map_err(named)?,
        )
    } else {
        (Source::Stl, stl::parse_tagged(&bytes).map_err(named)?)
    };
    if tagged.triangles.is_empty() {
        return Err(named("the file holds no triangle".into()));
    }
    Ok(Loaded {
        source,
        scale: scale.unwrap_or(unit),
        tagged,
        notes,
    })
}

#[cfg(feature = "hdf5")]
fn surface_file(path: &Path) -> Result<(Tagged, Option<f64>), String> {
    crate::format::vtkhdf::read_surface(path)
}

#[cfg(not(feature = "hdf5"))]
fn surface_file(_: &Path) -> Result<(Tagged, Option<f64>), String> {
    Err("a surface file needs a foehn built with HDF5 (feature `hdf5`)".into())
}

/// The triangles of the solids of a STEP file, in metres (of all its faces
/// when it holds no solid).
fn step(bytes: &[u8], resolution: Resolution, notes: &mut Vec<String>) -> Result<Tagged, String> {
    let model = read_step(bytes)?;
    notes.extend(model.skipped.iter().cloned());
    let sheets = model.bodies.iter().filter(|b| !b.solid).count();
    let faces: Vec<usize> = if sheets == model.bodies.len() {
        Vec::new() // all
    } else {
        if sheets > 0 {
            notes.push(format!(
                "{sheets} surface bodies that are no solids are left out"
            ));
        }
        (model.bodies.iter().filter(|b| b.solid))
            .flat_map(|b| b.faces.iter().copied())
            .collect()
    };
    let size = model_size(&model);
    let preset = match resolution {
        Resolution::Coarse => Preset::Coarse,
        Resolution::Normal => Preset::Normal,
        Resolution::Fine => Preset::Fine,
    };
    let mesh = tessellate(&model, &faces, &StepResolution::from(preset).options(size)?);
    if let Some((face, why)) = mesh.refused.first() {
        return Err(format!(
            "{} faces cannot be cut into triangles, the first is face {}: {why}; save the \
             part as an STL in the CAD program",
            mesh.refused.len(),
            face + 1,
        ));
    }
    // one patch per name, in the order of the faces
    let mut solids: Vec<String> = Vec::new();
    let mut of_name = std::collections::HashMap::new();
    let mut tag_of_face = Vec::with_capacity(model.faces.len());
    for f in &model.faces {
        let part = model.bodies.get(f.body).map_or("", |b| b.name.trim());
        let own = f.name.trim();
        // letters a boundary name can have
        let name: String = (if own.is_empty() || own == "NONE" {
            part
        } else {
            own
        })
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || "_-".contains(c) {
                c
            } else {
                '_'
            }
        })
        .collect();
        let next = solids.len() as u32;
        tag_of_face.push(*of_name.entry(name.clone()).or_insert_with(|| {
            solids.push(name);
            next
        }));
    }
    let corner = |i: usize| {
        let p = mesh.points[i];
        [p.x, p.y, p.z]
    };
    Ok(Tagged {
        triangles: mesh.triangles.iter().map(|t| t.map(corner)).collect(),
        tags: mesh.face_of.iter().map(|&f| tag_of_face[f]).collect(),
        solids,
    })
}
