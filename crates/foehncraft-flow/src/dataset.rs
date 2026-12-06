//! Training-data export (D106): one run as a learning sample.
//!
//! [`export`] reads a fields file of a run (VTKHDF: the `fields*.vtkhdf`
//! of a run, or the `derived*.vtkhdf` of `post.derive`, which also holds
//! the invariant features of D166) and writes one HDF5 file in the format
//! `foehncraft.dataset` that a learning code reads without knowing the
//! solver:
//!
//! - `/cells`: `x`, `y`, `z` (centroids, m) and `volume` (m³), one value
//!   per cell;
//! - `/fields/<name>`: every cell field of the file (or the ones asked
//!   for), vectors as `<name>` with shape (cells, 3);
//! - `/graph`: the face graph, `owner` and `neighbour` of the interior
//!   faces (cell indices from 0, so a graph network reads it as its edge
//!   list), `face_area` (cells, 3; the area vector out of the owner,
//!   m²), `face_centre`, `distance` (owner to neighbour centroid, m);
//! - `/boundary`: per boundary face its `owner`, `face_area`,
//!   `face_centre` and `patch` (index into the attribute `patches`);
//! - attributes: `format`, `format_version`, `cells`, `interior_faces`,
//!   `boundary_faces`, `fields`, `source` (the fields file) and, when the
//!   run has a `result.json` beside it, its `case`, `status`, case and
//!   properties hashes, version and commit (provenance, D85), and `fidelity` (the mesh
//!   level, D67) when given.
//!
//! The Python side (`foehncraft.dataset`) writes the manifest of a study:
//! one row per run with its parameters, fidelity and this file (D62).

use crate::diag::{self, Diagnostic};
use anyhow::Result;
use serde::Serialize;
use std::path::{Path, PathBuf};

/// Format of the dataset files.
pub const FORMAT: &str = "foehncraft.dataset";
/// Its version.
pub const FORMAT_VERSION: u32 = 1;

/// What [`export`] wrote.
#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct Exported {
    /// `foehncraft.dataset`.
    pub format: &'static str,
    /// Format version.
    pub format_version: u32,
    /// The dataset file.
    pub file: PathBuf,
    /// The fields file it was made from.
    pub source: PathBuf,
    /// Cells.
    pub cells: usize,
    /// Interior faces (edges of the graph).
    pub interior_faces: usize,
    /// Boundary faces.
    pub boundary_faces: usize,
    /// The boundary patches, in the order of `/boundary/patch`.
    pub patches: Vec<String>,
    /// The fields written: name and components.
    pub fields: Vec<(String, usize)>,
    /// The mesh level (D67), when given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fidelity: Option<u32>,
    /// From the `result.json` of the run, when there is one: case, status,
    /// case and properties hashes, version, commit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub provenance: Option<serde_json::Value>,
}

fn err(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::DATA_EXPORT, msg))
}

/// The provenance of the run whose fields `source` holds (from the
/// `result.json` beside it).
#[cfg(feature = "hdf5")]
fn provenance(source: &Path) -> Option<serde_json::Value> {
    let dir = source.parent()?;
    let text = std::fs::read_to_string(dir.join("result.json")).ok()?;
    let r: serde_json::Value = serde_json::from_str(&text).ok()?;
    let p = &r["provenance"];
    Some(serde_json::json!({
        "case": r["case"],
        "status": r["status"],
        "case_hash": p["case_hash"],
        "properties_hash": p["properties_hash"],
        "version": p["version"],
        "commit": p["commit"],
        "result": dir.join("result.json"),
    }))
}

/// Groups the cell arrays of a file into fields: `<name>_x`, `_y`, `_z`
/// (or `<name>_0` … `_2`) become one vector, the rest are scalars.
#[cfg(feature = "hdf5")]
fn group(names: &[String]) -> Vec<(String, Vec<String>)> {
    let mut out: Vec<(String, Vec<String>)> = Vec::new();
    let mut used = vec![false; names.len()];
    for (i, n) in names.iter().enumerate() {
        if used[i] {
            continue;
        }
        for sfx in [["_x", "_y", "_z"], ["_0", "_1", "_2"]] {
            if let Some(stem) = n.strip_suffix(sfx[0]) {
                let parts: Vec<String> = sfx.iter().map(|s| format!("{stem}{s}")).collect();
                let idx: Vec<Option<usize>> = parts
                    .iter()
                    .map(|p| names.iter().position(|m| m == p))
                    .collect();
                if idx.iter().all(Option::is_some) {
                    for j in idx.into_iter().flatten() {
                        used[j] = true;
                    }
                    out.push((stem.to_string(), parts));
                    break;
                }
            }
        }
        if !used[i] {
            used[i] = true;
            out.push((n.clone(), vec![n.clone()]));
        }
    }
    out
}

/// Writes the dataset of the fields file `source` to `file`; `fields`
/// picks cell arrays (all without), `fidelity` is the mesh level.
#[cfg(feature = "hdf5")]
pub fn export(
    source: &Path,
    file: &Path,
    fields: &[String],
    fidelity: Option<u32>,
) -> Result<Exported> {
    use foehncraft_mesh::Geometry;
    use foehncraft_mesh::format::vtkhdf;
    use hdf5_metno as h5;
    let mf = vtkhdf::read_file(source, &Default::default())
        .map_err(|e| err(format!("{}: {e}", source.display())))?;
    let mesh = mf.mesh;
    let geo = Geometry::compute(&mesh);
    let nc = mesh.n_cells;
    let have =
        vtkhdf::cell_field_names(source).map_err(|e| err(format!("{}: {e}", source.display())))?;
    let wanted: Vec<String> = if fields.is_empty() {
        have.clone()
    } else {
        // a vector field may be asked for by its stem
        let mut w = Vec::new();
        for f in fields {
            let parts: Vec<String> = ["_x", "_y", "_z"]
                .iter()
                .map(|s| format!("{f}{s}"))
                .collect();
            if have.iter().any(|h| h == f) {
                w.push(f.clone());
            } else if parts.iter().all(|p| have.contains(p)) {
                w.extend(parts);
            } else {
                return Err(err(format!(
                    "{} has no cell field `{f}` (it has: {})",
                    source.display(),
                    have.join(", ")
                )));
            }
        }
        w
    };
    let refs: Vec<&str> = wanted.iter().map(String::as_str).collect();
    let values = if refs.is_empty() {
        Vec::new()
    } else {
        vtkhdf::read_cell_fields(source, &refs)
            .map_err(|e| err(format!("{}: {e}", source.display())))?
    };
    for (n, v) in wanted.iter().zip(&values) {
        if v.len() != nc {
            return Err(err(format!(
                "{}: field `{n}` has {} values, the mesh {nc} cells",
                source.display(),
                v.len()
            )));
        }
    }
    if let Some(d) = file.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d)?;
    }
    let h = foehncraft_mesh::vtkhdf::hdf5_file().create(file)?;
    let f64s = |g: &h5::Group, name: &str, data: &[f64], width: usize| -> Result<()> {
        if width == 1 {
            g.new_dataset::<f64>()
                .shape([data.len()])
                .create(name)?
                .write_raw(data)?;
        } else {
            g.new_dataset::<f64>()
                .shape([data.len() / width, width])
                .create(name)?
                .write_raw(data)?;
        }
        Ok(())
    };
    let u32s = |g: &h5::Group, name: &str, data: &[u32]| -> Result<()> {
        g.new_dataset::<u32>()
            .shape([data.len()])
            .create(name)?
            .write_raw(data)?;
        Ok(())
    };
    let flat = |v: &[[f64; 3]]| -> Vec<f64> { v.iter().flat_map(|a| *a).collect() };
    // cells
    let g = h.create_group("cells")?;
    for (i, n) in ["x", "y", "z"].iter().enumerate() {
        let v: Vec<f64> = geo.cell_centroid[..nc].iter().map(|c| c[i]).collect();
        f64s(&g, n, &v, 1)?;
    }
    f64s(&g, "volume", &geo.cell_volume[..nc], 1)?;
    // fields
    let g = h.create_group("fields")?;
    let mut written = Vec::new();
    for (name, parts) in group(&wanted) {
        let cols: Vec<&Vec<f64>> = parts
            .iter()
            .filter_map(|p| wanted.iter().position(|w| w == p).map(|i| &values[i]))
            .collect();
        let width = cols.len();
        let data: Vec<f64> = (0..nc)
            .flat_map(|c| cols.iter().map(move |v| v[c]))
            .collect();
        f64s(&g, &name, &data, width)?;
        written.push((name, width));
    }
    // the face graph
    let ni = mesh.n_inner_faces;
    let g = h.create_group("graph")?;
    u32s(&g, "owner", &mesh.owner[..ni])?;
    u32s(&g, "neighbour", &mesh.neighbour[..ni])?;
    f64s(&g, "face_area", &flat(&geo.face_area[..ni]), 3)?;
    f64s(&g, "face_centre", &flat(&geo.face_centroid[..ni]), 3)?;
    let dist: Vec<f64> = (0..ni)
        .map(|f| {
            let (a, b) = (
                geo.cell_centroid[mesh.owner[f] as usize],
                geo.cell_centroid[mesh.neighbour[f] as usize],
            );
            ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
        })
        .collect();
    f64s(&g, "distance", &dist, 1)?;
    // boundary faces
    let nf = mesh.owner.len();
    let g = h.create_group("boundary")?;
    let mut patch = vec![u32::MAX; nf - ni];
    let mut patches = Vec::new();
    for (pi, b) in mesh.boundaries.iter().enumerate() {
        patches.push(b.name.clone());
        for f in b.range() {
            if f >= ni && f < nf {
                patch[f - ni] = pi as u32;
            }
        }
    }
    u32s(&g, "owner", &mesh.owner[ni..nf])?;
    u32s(&g, "patch", &patch)?;
    f64s(&g, "face_area", &flat(&geo.face_area[ni..nf]), 3)?;
    f64s(&g, "face_centre", &flat(&geo.face_centroid[ni..nf]), 3)?;
    // attributes
    let sattr = |name: &str, v: &str| -> Result<()> {
        let s: h5::types::VarLenUnicode = v.parse().map_err(|e| anyhow::anyhow!("{e:?}"))?;
        h.new_attr::<h5::types::VarLenUnicode>()
            .create(name)?
            .write_scalar(&s)?;
        Ok(())
    };
    let uattr = |name: &str, v: u64| -> Result<()> {
        h.new_attr::<u64>().create(name)?.write_scalar(&v)?;
        Ok(())
    };
    sattr("format", FORMAT)?;
    uattr("format_version", u64::from(FORMAT_VERSION))?;
    uattr("cells", nc as u64)?;
    uattr("interior_faces", ni as u64)?;
    uattr("boundary_faces", (nf - ni) as u64)?;
    sattr("patches", &patches.join("\n"))?;
    sattr(
        "fields",
        &written
            .iter()
            .map(|(n, _)| n.as_str())
            .collect::<Vec<_>>()
            .join("\n"),
    )?;
    sattr("source", &source.display().to_string())?;
    if let Some(l) = fidelity {
        uattr("fidelity", u64::from(l))?;
    }
    let prov = provenance(source);
    if let Some(p) = &prov {
        sattr("provenance", &p.to_string())?;
    }
    Ok(Exported {
        format: FORMAT,
        format_version: FORMAT_VERSION,
        file: file.to_path_buf(),
        source: source.to_path_buf(),
        cells: nc,
        interior_faces: ni,
        boundary_faces: nf - ni,
        patches,
        fields: written,
        fidelity,
        provenance: prov,
    })
}

/// Without HDF5 there is no dataset file.
#[cfg(not(feature = "hdf5"))]
pub fn export(
    source: &Path,
    _file: &Path,
    _fields: &[String],
    _fidelity: Option<u32>,
) -> Result<Exported> {
    Err(err(format!(
        "{}: the dataset export needs the `hdf5` feature",
        source.display()
    )))
}

#[cfg(all(test, feature = "hdf5"))]
mod tests {
    use super::*;

    #[test]
    fn vector_components_are_grouped() {
        let names: Vec<String> = ["pressure", "velocity_x", "velocity_y", "velocity_z", "k"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let g = group(&names);
        assert_eq!(g.len(), 3);
        assert_eq!(g[1].0, "velocity");
        assert_eq!(g[1].1.len(), 3);
    }
}
