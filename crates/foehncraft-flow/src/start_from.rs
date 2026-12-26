//! The start from the converged fields of a run on another mesh,
//! `[initial.from]` (step 33, stage AS9b item C, D456).
//!
//! A steady case on a fine mesh starts from the solution of the same case
//! on a coarser mesh instead of from start values: the fields of the old
//! run (its `fields.vtkhdf`) are handed to the new mesh by the conservative
//! overlap transfer of the engine hand-over (stage EN1,
//! [`crate::handover::Overlap`]). The exact overlap volumes and centroids
//! of the two meshes come from the mesher (`kofl motion transfer OLD NEW
//! OUT`, exact-predicate cell clipping); the solver checks them against
//! its own cell volumes and centroids before it uses them.
//!
//! What is handed over, as in the hand-over of a moving mesh:
//!
//! 1. the density by its limited second-order reconstruction, so that the
//!    mass of every covered part of the domain is kept;
//! 2. the velocity, k and ω (or ε) per unit mass: their conserved densities
//!    ρφ are kept;
//! 3. the temperature from ρT averaged without a gradient and divided by
//!    the new density, and the absolute pressure as the plain volume
//!    average: for an ideal gas ρT is p/R, so the new cells satisfy the
//!    equation of state exactly (a pressure with its own gradient would
//!    break it, and the solver would see a jump of density at the start).
//!
//! Two meshes of one domain whose curved walls are cut with different
//! chords (the cosine contour of a nozzle with 34 and 68 chords) do not
//! fill the same volume: the part of a cell that the other mesh does not
//! cover is left out of its averages, and `closure` bounds that part (the
//! largest closure measure of the overlaps, default 0.05). A new cell that
//! the old mesh does not cover at all has no value to take and is refused
//! (its rows measure is 1).
//!
//! The start is computed once on the whole mesh. Ranks, a transient case,
//! a restart and the start from potential flow are refused (RUN027): a
//! restart continues the run it belongs to, and the transient and rank
//! paths come with the stage that needs them.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_fv::disc::Soa3;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// The default largest closure measure of the overlaps.
pub const DEFAULT_CLOSURE: f64 = 0.05;

fn default_closure() -> f64 {
    DEFAULT_CLOSURE
}

/// `[initial.from]`: start from the fields of a run on another mesh.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StartFrom {
    /// The mesh file of the old run, read with this case's `[mesh]`
    /// settings (format, thickness of a 2D file, scale, boundary names).
    pub mesh: PathBuf,
    /// The fields of the old run (its `fields.vtkhdf`).
    pub fields: PathBuf,
    /// The overlaps of the two meshes, from `kofl motion transfer OLD NEW
    /// OUT` (old mesh first).
    pub transfer: PathBuf,
    /// Largest closure measure of the overlaps accepted: the share of a
    /// cell's volume that the other mesh does not cover, and the moment
    /// measure of the same size (default 0.05).
    #[serde(default = "default_closure")]
    pub closure: f64,
}

impl StartFrom {
    /// Resolves the three paths against the folder of the case file.
    pub fn resolve_paths(&mut self, dir: &Path) {
        for p in [&mut self.mesh, &mut self.fields, &mut self.transfer] {
            *p = dir.join(&*p);
        }
    }
}

fn fail(msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::RUN_START_FROM, msg).key("initial.from"))
}

/// The settings `[initial.from]` does not go with (RUN027).
pub fn validate(case: &FlowCase) -> Result<()> {
    let Some(f) = &case.initial.from else {
        return Ok(());
    };
    let other = if case.time.is_some() {
        Some("a transient case (the start from another run is for steady cases so far)")
    } else if case.run.restart.is_some() {
        Some("`[run] restart` (a restart continues its own run)")
    } else if case.initial.potential_flow {
        Some("`[initial] potential_flow`")
    } else if !case.run.ranks.is_empty() {
        Some("`[run] ranks` (the start is mapped on one rank so far)")
    } else if case.mesh_motion.is_some() {
        Some("`[mesh_motion]`")
    } else {
        None
    };
    if let Some(o) = other {
        return Err(fail(format!("[initial.from] does not go with {o}")));
    }
    if !(f.closure > 0.0 && f.closure < 1.0) {
        return Err(fail(format!(
            "[initial.from] closure = {}: a share between 0 and 1 (default {DEFAULT_CLOSURE})",
            f.closure
        )));
    }
    Ok(())
}

/// The start fields on the new mesh, in its cell order.
#[derive(Debug, Clone)]
pub struct Mapped {
    /// Velocity.
    pub u: Soa3,
    /// Pressure of the solver (gauge against the operating pressure of the
    /// cell's fluid part).
    pub p: Vec<f64>,
    /// Temperature, when the case has an energy equation.
    pub t: Option<Vec<f64>>,
    /// k and ω (or ε), when the case has a two-equation model.
    pub turbulence: Option<(Vec<f64>, Vec<f64>)>,
    /// The closure of the overlaps (the worst of its four measures).
    pub closure: f64,
    /// Old cells whose gradient the limiter cut (density, velocity).
    pub limited: usize,
    /// Cells of the old and of the new mesh.
    pub cells: (usize, usize),
}

impl Mapped {
    /// The entry of the run report's start values.
    pub fn start_value(&self, from: &StartFrom) -> crate::start::StartValue {
        crate::start::StartValue {
            scope: "case".into(),
            quantity: "all fields".into(),
            value: format!(
                "the run {} on {} cells (closure {:.2e}, {} old cells with a limited gradient)",
                from.fields.display(),
                self.cells.0,
                self.closure,
                self.limited
            ),
            source: format!("initial.from, transfer {}", from.transfer.display()),
        }
    }

    /// The log line (RUN028).
    pub fn line(&self, from: &StartFrom) -> String {
        format!(
            "start from {} ({} cells) on {} cells by the conservative overlap transfer: \
             closure {:.2e} (limit {:.2e}), {} old cells with a limited gradient",
            from.fields.display(),
            self.cells.0,
            self.cells.1,
            self.closure,
            from.closure,
            self.limited
        )
    }
}

/// The text attribute and the number attribute of a fields file
/// (`pressure_values`, `operating_pressure`), when it has them.
#[cfg(feature = "hdf5")]
fn pressure_convention(path: &Path) -> Result<(Option<String>, Option<f64>)> {
    use hdf5_metno as h5;
    let file = foehncraft_mesh::vtkhdf::hdf5_file()
        .open(path)
        .map_err(|x| fail(format!("{}: no HDF5 file ({x})", path.display())))?;
    let text = file
        .attr("pressure_values")
        .ok()
        .and_then(|a| a.read_scalar::<h5::types::VarLenUnicode>().ok())
        .map(|s| s.as_str().to_string());
    let op = file
        .attr("operating_pressure")
        .ok()
        .and_then(|a| a.read_scalar::<f64>().ok());
    Ok((text, op))
}

/// The mesh of the old run, built as this case builds its own (with the
/// file of `[initial.from]`).
#[cfg(feature = "hdf5")]
fn old_mesh_of(case: &FlowCase, from: &StartFrom) -> Result<(Mesh, Geometry)> {
    let mut old = case.clone();
    old.mesh.file = Some(from.mesh.clone());
    old.mesh.generate = None;
    old.mesh.cylinder = None;
    old.mesh.annulus = None;
    old.mesh.revolved = None;
    old.mesh.block = None;
    old.mesh.refine = None;
    old.initial.from = None;
    let (m, g, _) = crate::case::mesh_for(&old, None)
        .map_err(|e| fail(format!("the old mesh {}: {e:#}", from.mesh.display())))?;
    Ok((m, g))
}

/// The fields of `[initial.from]` on the mesh of the case.
#[cfg(feature = "hdf5")]
pub fn map(case: &FlowCase, mesh: &Mesh, geo: &Geometry) -> Result<Option<Mapped>> {
    let Some(from) = &case.initial.from else {
        return Ok(None);
    };
    validate(case)?;
    let (om, og) = old_mesh_of(case, from)?;
    let t = crate::bundle::read_transfer_file(
        &from.transfer,
        &crate::bundle::TransferWanted::default(),
        &fail,
    )?;
    let o =
        crate::handover::Overlap::new(&t, (&om, &og), (mesh, geo), from.closure).map_err(|e| {
            fail(format!(
                "{e:#} (the transfer file {} is for the old mesh {} first and this case's mesh \
                 second; `[initial.from] closure` sets the limit)",
                from.transfer.display(),
                from.mesh.display()
            ))
        })?;
    // the fields of the old run, in the cell order of its mesh file
    let has = foehncraft_mesh::format::vtkhdf::cell_field_names(&from.fields)
        .map_err(|e| fail(format!("{}: {e}", from.fields.display())))?;
    let energy = case.energy.is_some();
    let turb = !case.turbulence.is_laminar();
    let second = if case.turbulence.model.is_epsilon() {
        "epsilon"
    } else {
        "omega"
    };
    let density = has.iter().any(|n| n == "density");
    let mut names = vec!["velocity_x", "velocity_y", "velocity_z", "pressure"];
    if density {
        names.push("density");
    }
    if energy {
        names.push("temperature");
    }
    if turb {
        names.extend(["k", second]);
    }
    let read = foehncraft_mesh::format::vtkhdf::read_cell_fields(&from.fields, &names)
        .map_err(|e| fail(format!("{}: {e}", from.fields.display())))?;
    let n_old = om.n_cells;
    if read.iter().any(|v| v.len() != n_old) {
        return Err(fail(format!(
            "{} has {} cells, the old mesh {} has {n_old}",
            from.fields.display(),
            read.first().map_or(0, Vec::len),
            from.mesh.display()
        )));
    }
    // to the cell order of the old run mesh (renumbered as this case
    // renumbers its own)
    let field = |k: usize| -> Vec<f64> {
        om.cell_id[..n_old]
            .iter()
            .map(|&id| read[k][id as usize])
            .collect()
    };
    let mut next = 0;
    let mut take = || {
        let v = field(next);
        next += 1;
        v
    };
    let (ux, uy, uz, p_file) = (take(), take(), take(), take());
    let rho = density.then(&mut take);
    let temp = energy.then(&mut take);
    let kw = turb.then(|| (take(), take()));
    if let Some(bad) = [&ux, &uy, &uz, &p_file]
        .into_iter()
        .chain(rho.iter())
        .chain(temp.iter())
        .find(|v| v.iter().any(|x| !x.is_finite()))
    {
        let _ = bad;
        return Err(fail(format!(
            "{} has values that are not finite: the old run did not end in a solution",
            from.fields.display()
        )));
    }
    // the absolute pressure of the old run
    let (values, op_file) = pressure_convention(&from.fields)?;
    let gauge_file = values.as_deref() != Some("absolute");
    let p_abs: Vec<f64> = p_file
        .iter()
        .map(|&p| {
            if gauge_file {
                p + op_file.unwrap_or(0.0)
            } else {
                p
            }
        })
        .collect();
    let mut level = o
        .level(None)
        .ok_or_else(|| fail("the overlaps give no weights".into()))?;
    let mut limited = 0;
    if let Some(r) = &rho {
        limited += level.set_density(r);
    }
    let size = ux
        .iter()
        .zip(&uy)
        .zip(&uz)
        .map(|((a, b), c)| a.abs().max(b.abs()).max(c.abs()))
        .fold(0.0, f64::max);
    let mut comp = |v: &[f64]| {
        let (n, l) = level.component(v, size);
        limited += l;
        n
    };
    let u = Soa3 {
        x: comp(&ux),
        y: comp(&uy),
        z: comp(&uz),
    };
    let t_new = temp.as_deref().map(|t| level.temperature(t));
    let turbulence = kw.map(|(k, w)| (level.per_mass(&k).0, level.per_mass(&w).0));
    // the plain volume average of the absolute pressure (with ρT: the
    // equation of state holds in the new cells), back to the solver's
    // gauge against the operating pressure of each part
    let p_new = level.mean(&p_abs);
    let op_new: Vec<f64> = match case.pressure_frame.as_deref() {
        Some(f) => {
            let mut a = f.clone();
            a.pressure_values = crate::pressure_values::PressureValues::Absolute;
            a.cell_offsets(case, mesh)
                .unwrap_or_else(|| vec![0.0; mesh.n_cells])
        }
        None => vec![
            if gauge_file {
                op_file.unwrap_or(0.0)
            } else {
                0.0
            };
            mesh.n_cells
        ],
    };
    let p: Vec<f64> = p_new.iter().zip(&op_new).map(|(a, b)| a - b).collect();
    let all = [&u.x, &u.y, &u.z, &p]
        .into_iter()
        .chain(t_new.iter())
        .chain(turbulence.iter().flat_map(|(a, b)| [a, b]));
    if all.into_iter().any(|v| v.iter().any(|x| !x.is_finite())) {
        return Err(fail(
            "the mapped start has values that are not finite: a new cell has no overlap".into(),
        ));
    }
    Ok(Some(Mapped {
        u,
        p,
        t: t_new,
        turbulence,
        closure: o.closure.worst(),
        limited,
        cells: (n_old, mesh.n_cells),
    }))
}

/// The fields of `[initial.from]` on the mesh of the case: without HDF5
/// there is no file to read, so a case that names one is refused.
#[cfg(not(feature = "hdf5"))]
pub fn map(case: &FlowCase, _: &Mesh, _: &Geometry) -> Result<Option<Mapped>> {
    if case.initial.from.is_some() {
        return Err(fail("[initial.from] needs a build with HDF5".into()));
    }
    Ok(None)
}

/// A transfer file between two meshes that nest (every new cell lies in
/// one old cell, as a generated box and the same box refined): the
/// overlap of a new cell is the whole cell. A fixture for tests and the
/// check script, as the example bundle of the engine stages is; the
/// transfer of two meshes that do not nest is the mesher's (`kofl motion
/// transfer`). Refuses meshes that do not nest (the new cells of an old
/// cell do not fill it to 10⁻¹⁰).
///
/// `case` is the new case; `old_mesh` the mesh file of the old run, read
/// with the case's `[mesh]` settings as `[initial.from]` reads it.
#[cfg(feature = "hdf5")]
#[doc(hidden)]
pub fn write_nested_transfer(case: &FlowCase, old_mesh: &Path, path: &Path) -> Result<()> {
    let from = StartFrom {
        mesh: old_mesh.to_path_buf(),
        fields: old_mesh.to_path_buf(),
        transfer: path.to_path_buf(),
        closure: DEFAULT_CLOSURE,
    };
    let (om, og) = old_mesh_of(case, &from)?;
    let (nm, ng, _) = crate::case::mesh_for(case, None)?;
    let (om, og, nm, ng) = (&om, &og, &nm, &ng);
    let loc = foehncraft_mesh::locate::Locator::new(om, og);
    let mut at_new = vec![0usize; nm.n_cells];
    for (j, &id) in nm.cell_id[..nm.n_cells].iter().enumerate() {
        at_new[id as usize] = j;
    }
    let mut filled = vec![0.0; om.n_cells];
    let (mut rows, mut offsets, mut columns, mut volumes, mut centroids) =
        (Vec::new(), vec![0i64], Vec::new(), Vec::new(), Vec::new());
    for (id, &j) in at_new.iter().enumerate() {
        let x = ng.cell_centroid[j];
        let i = crate::case::locate(&loc, og, x);
        filled[i] += ng.cell_volume[j];
        rows.push(id as i64);
        columns.push(om.cell_id[i] as i64);
        volumes.push(ng.cell_volume[j]);
        centroids.push(x);
        offsets.push(columns.len() as i64);
    }
    if let Some(i) = (0..om.n_cells).find(|&i| (filled[i] / og.cell_volume[i] - 1.0).abs() > 1e-10)
    {
        anyhow::bail!(
            "the meshes do not nest: the new cells in old cell {i} fill {:.6} of it",
            filled[i] / og.cell_volume[i]
        );
    }
    crate::bundle_example::layers::write_transfer(
        path,
        "0.3",
        (0, 1),
        (om.n_cells, nm.n_cells),
        0.0,
        &vec![-1; nm.n_cells],
        &rows,
        &offsets,
        &columns,
        &volumes,
        &centroids,
    )
}

impl crate::simplec::Flow {
    /// Sets the start temperature of the energy equation and the start k
    /// and ω (or ε) of the turbulence model (before
    /// [`initialise`](Self::initialise), which brings the density of the
    /// compressible form to the start state).
    pub fn set_start_fields(&mut self, m: &Mapped) -> Result<()> {
        if let Some(t) = &m.t {
            let Some(b) = self.scalars.as_ref().and_then(|s| s.energy_phi()) else {
                anyhow::bail!("start temperature without an energy equation");
            };
            self.dev.upload(b, t)?;
        }
        if let (Some((k, w)), Some(tb)) = (&m.turbulence, self.turbulence.as_mut()) {
            tb.set_fields(self.dev.as_mut(), k, w)?;
        }
        Ok(())
    }
}

#[cfg(all(test, feature = "hdf5"))]
mod tests {
    use super::*;
    use crate::case::{FlowCase, mesh_for};

    /// A compressible k-ω SST case on a box of `cells`, starting from
    /// `from` (the text of `[initial.from]`, or nothing).
    fn case(cells: [usize; 2], from: &str) -> FlowCase {
        FlowCase::from_toml(&case_text(cells, from), Path::new(".")).unwrap()
    }

    fn case_text(cells: [usize; 2], from: &str) -> String {
        format!(
            r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 0.5, 0.05]
cells = [{}, {}, 1]
[materials.gas]
kind = "gas"
molar_mass = 0.0289647
density = {{ form = "ideal-gas" }}
specific_heat = 1005.0
conductivity = 0.0263
viscosity = 1.8e-5
[fluid]
material = "gas"
temperature = 300.0
operating_pressure = 101325.0
[energy]
initial = 300.0
density = "compressible"
[turbulence]
model = "k-omega-sst"
[initial]
velocity = [100.0, 0.0, 0.0]
{from}
[boundary.xmin]
type = "velocity-inlet"
velocity = [100.0, 0.0, 0.0]
[boundary.xmin.energy]
temperature = 300.0
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.ymin]
type = "symmetry"
[boundary.ymax]
type = "symmetry"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
"#,
            cells[0], cells[1]
        )
    }

    const R: f64 = 8.314462618 / 0.0289647;

    /// The old run: a 4 × 2 box with linear fields of an ideal gas
    /// (p = ρ R T in every cell), written as one file (mesh and fields)
    /// and the overlaps with an 8 × 4 box, whose cells each lie in one old
    /// cell.
    fn old_run(dir: &Path) -> (PathBuf, PathBuf) {
        let c = case([4, 2], "");
        let (m, g, _) = mesh_for(&c, None).unwrap();
        let n = m.n_cells;
        let x = |i: usize| g.cell_centroid[i];
        let rho: Vec<f64> = (0..n)
            .map(|i| 1.0 + 0.4 * x(i)[0] - 0.2 * x(i)[1])
            .collect();
        let t: Vec<f64> = (0..n).map(|i| 300.0 + 200.0 * x(i)[1]).collect();
        let p: Vec<f64> = (0..n).map(|i| rho[i] * R * t[i]).collect();
        let ux: Vec<f64> = vec![80.0; n];
        let uy: Vec<f64> = (0..n).map(|i| 5.0 * x(i)[0]).collect();
        let uz = vec![0.0; n];
        let k: Vec<f64> = (0..n).map(|i| 1.0 + x(i)[0]).collect();
        let w: Vec<f64> = vec![500.0; n];
        let fields = dir.join("old.vtkhdf");
        let f = |name, values| foehncraft_mesh::vtkhdf::CellField { name, values };
        foehncraft_mesh::vtkhdf::write_with(
            &fields,
            &m,
            &[
                f("velocity_x", &ux),
                f("velocity_y", &uy),
                f("velocity_z", &uz),
                f("pressure", &p),
                f("density", &rho),
                f("temperature", &t),
                f("k", &k),
                f("omega", &w),
            ],
            &[(
                "pressure_values",
                foehncraft_mesh::vtkhdf::Attr::Str("absolute"),
            )],
        )
        .unwrap();
        // the overlaps, in the cell numbers of the two files
        let from = StartFrom {
            mesh: fields.clone(),
            fields: fields.clone(),
            transfer: dir.join("transfer.h5"),
            closure: DEFAULT_CLOSURE,
        };
        let new = case([8, 4], "");
        let (om, og) = old_mesh_of(&new, &from).unwrap();
        let (nm, ng, _) = mesh_for(&new, None).unwrap();
        let mut by_id = vec![0usize; nm.n_cells];
        for (j, &id) in nm.cell_id[..nm.n_cells].iter().enumerate() {
            by_id[id as usize] = j;
        }
        let (mut rows, mut offsets, mut columns, mut volumes, mut centroids) =
            (Vec::new(), vec![0i64], Vec::new(), Vec::new(), Vec::new());
        for (id, &j) in by_id.iter().enumerate() {
            let c = ng.cell_centroid[j];
            let i = (0..om.n_cells)
                .min_by(|&a, &b| {
                    let d = |q: usize| {
                        let o = og.cell_centroid[q];
                        (o[0] - c[0]).abs().max((o[1] - c[1]).abs())
                    };
                    d(a).total_cmp(&d(b))
                })
                .unwrap();
            rows.push(id as i64);
            columns.push(om.cell_id[i] as i64);
            volumes.push(ng.cell_volume[j]);
            centroids.push(c);
            offsets.push(columns.len() as i64);
        }
        crate::bundle_example::layers::write_transfer(
            &from.transfer,
            "0.2",
            (0, 1),
            (om.n_cells, nm.n_cells),
            0.0,
            &vec![-1; nm.n_cells],
            &rows,
            &offsets,
            &columns,
            &volumes,
            &centroids,
        )
        .unwrap();
        (fields, from.transfer)
    }

    #[test]
    fn a_coarse_run_starts_a_fine_mesh_conservatively() {
        let dir = std::env::temp_dir().join(format!("foehn_start_from_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (fields, transfer) = old_run(&dir);
        let from = format!(
            "[initial.from]\nmesh = {:?}\nfields = {:?}\ntransfer = {:?}",
            fields.display().to_string(),
            fields.display().to_string(),
            transfer.display().to_string()
        );
        let c = case([8, 4], &from);
        let (m, g, _) = mesh_for(&c, None).unwrap();
        let s = map(&c, &m, &g).unwrap().unwrap();
        assert_eq!(s.cells, (8, 32));
        assert!(s.closure < 1e-12, "{}", s.closure);
        let n = m.n_cells;
        let x = |i: usize| g.cell_centroid[i];
        let t = s.t.as_ref().unwrap();
        let (k, w) = s.turbulence.as_ref().unwrap();
        let op = 101_325.0;
        // the old cell of every new cell
        let old = case([4, 2], "");
        let (om, og, _) = mesh_for(&old, None).unwrap();
        let mut mass = (0.0, 0.0);
        for i in 0..om.n_cells {
            let o = og.cell_centroid[i];
            mass.0 += og.cell_volume[i] * (1.0 + 0.4 * o[0] - 0.2 * o[1]);
        }
        for j in 0..n {
            let c = x(j);
            // a uniform component stays exact
            assert!((s.u.x[j] - 80.0).abs() < 1e-9, "{}", s.u.x[j]);
            assert_eq!(s.u.z[j], 0.0);
            assert!((w[j] - 500.0).abs() < 1e-9);
            // the equation of state holds in every new cell
            let p_abs = s.p[j] + op;
            let rho = p_abs / (R * t[j]);
            mass.1 += g.cell_volume[j] * rho;
            // the linear density is reconstructed exactly
            assert!(
                (rho - (1.0 + 0.4 * c[0] - 0.2 * c[1])).abs() < 1e-9,
                "cell {j}: {rho}"
            );
            assert!(k[j] > 1.0 && k[j] < 2.0);
        }
        // the mass of the domain is kept
        assert!((mass.1 / mass.0 - 1.0).abs() < 1e-12, "{mass:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn broken_starts_end_in_run027() {
        let dir = std::env::temp_dir().join(format!("foehn_start_bad_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (fields, transfer) = old_run(&dir);
        let code = |r: Result<Option<Mapped>>| match r {
            Err(e) => diag::of_error(&e).code,
            Ok(_) => "no error",
        };
        let text = |mesh: &Path, fields: &Path, transfer: &Path, more: &str| {
            format!(
                "[initial.from]\nmesh = {:?}\nfields = {:?}\ntransfer = {:?}\n{more}",
                mesh.display().to_string(),
                fields.display().to_string(),
                transfer.display().to_string()
            )
        };
        // a transfer file for other meshes: this case has 4 × 4 cells
        let c = case([4, 4], &text(&fields, &fields, &transfer, ""));
        let (m, g, _) = mesh_for(&c, None).unwrap();
        assert_eq!(code(map(&c, &m, &g)), diag::RUN_START_FROM);
        // a missing fields file
        let c = case(
            [8, 4],
            &text(&fields, &dir.join("none.vtkhdf"), &transfer, ""),
        );
        let (m, g, _) = mesh_for(&c, None).unwrap();
        assert_eq!(code(map(&c, &m, &g)), diag::RUN_START_FROM);
        // a transfer file that is no HDF5 file
        let junk = dir.join("junk.h5");
        std::fs::write(&junk, b"not hdf5").unwrap();
        let c = case([8, 4], &text(&fields, &fields, &junk, ""));
        let (m, g, _) = mesh_for(&c, None).unwrap();
        assert_eq!(code(map(&c, &m, &g)), diag::RUN_START_FROM);
        // a closure outside 0 to 1
        let t = case_text([8, 4], &text(&fields, &fields, &transfer, "closure = 2.0"));
        let e = FlowCase::from_toml(&t, Path::new(".")).unwrap_err();
        assert_eq!(diag::of_error(&e).code, diag::RUN_START_FROM);
        // the settings the start does not go with are refused when the case is read
        let from = text(&fields, &fields, &transfer, "");
        for (before, after) in [
            ("", "[time]\ntime_step = 1e-5\nend_time = 1e-4\n"),
            ("", "[run]\nrestart = \"restart.h5\"\n"),
            ("", "[run]\nranks = [2]\n"),
            ("potential_flow = true\n", ""),
        ] {
            let t = case_text([8, 4], &format!("{before}{from}\n{after}"));
            let e = FlowCase::from_toml(&t, Path::new(".")).unwrap_err();
            assert_eq!(
                diag::of_error(&e).code,
                diag::RUN_START_FROM,
                "{before}{after}: {e:#}"
            );
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
