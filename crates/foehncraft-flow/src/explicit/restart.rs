//! The restart files of the explicit path: the conserved variables of
//! every cell with the nodes of the mesh and the state of the body, in a
//! file of the format of [`crate::restart`] with the attribute
//! `explicit` = 1.

use super::flux::Cons;
#[cfg(feature = "hdf5")]
use super::flux::NV;
use anyhow::Result;
use std::path::Path;

/// Restart files are built in.
pub(super) const AVAILABLE: bool = cfg!(feature = "hdf5");

/// What a run continues from.
pub(super) struct State {
    pub step: usize,
    pub time: f64,
    pub dt: f64,
    pub u: Vec<Cons>,
    /// Highest pressure of each cell so far (Pa).
    pub peak: Vec<f64>,
    /// Time at which each cell ignited by itself (s; negative: not).
    pub ignited: Vec<f64>,
    /// The nodes of a moving mesh (empty on a fixed one).
    pub points: Vec<[f64; 3]>,
    pub body: Option<Vec<u8>>,
    /// The ledger of the run (JSON).
    pub ledger: String,
    pub mesh_hash: String,
}

#[cfg(feature = "hdf5")]
mod io {
    use super::*;
    use anyhow::{Context, ensure};
    use foehncraft_mesh::vtkhdf::hdf5_file;
    use hdf5_metno as h5;

    fn put<T: h5::H5Type>(g: &h5::File, name: &str, v: &[T]) -> Result<()> {
        g.new_dataset::<T>()
            .shape([v.len()])
            .create(name)?
            .write_raw(v)?;
        Ok(())
    }

    fn attr<T: h5::H5Type>(g: &h5::File, name: &str, v: &T) -> Result<()> {
        g.new_attr::<T>().create(name)?.write_scalar(v)?;
        Ok(())
    }

    fn text(g: &h5::File, name: &str, v: &str) -> Result<()> {
        let s: h5::types::VarLenUnicode = v.parse().map_err(|e| anyhow::anyhow!("{e:?}"))?;
        attr(g, name, &s)
    }

    fn get<T: h5::H5Type>(g: &h5::File, name: &str) -> Result<Vec<T>> {
        Ok(g.dataset(name)
            .with_context(|| format!("restart file: dataset `{name}`"))?
            .read_raw::<T>()?)
    }

    fn scalar<T: h5::H5Type>(g: &h5::File, name: &str) -> Result<T> {
        Ok(g.attr(name)
            .with_context(|| format!("restart file: attribute `{name}`"))?
            .read_scalar::<T>()?)
    }

    pub fn write(path: &Path, s: &State) -> Result<()> {
        // through a temporary file: a run stopped while it writes keeps
        // the file before
        let tmp = path.with_extension("h5.tmp");
        {
            let g = hdf5_file().create(&tmp)?;
            text(&g, "format", "foehncraft-restart")?;
            attr(&g, "explicit", &1u8)?;
            attr(&g, "transient", &1u8)?;
            attr(&g, "step", &(s.step as u64))?;
            attr(&g, "time", &s.time)?;
            attr(&g, "time_step", &s.dt)?;
            text(&g, "ledger", &s.ledger)?;
            text(&g, "mesh_hash", &s.mesh_hash)?;
            put(&g, "conserved", s.u.as_flattened())?;
            put(&g, "peak_pressure", &s.peak)?;
            put(&g, "ignition_time", &s.ignited)?;
            put(&g, "points", s.points.as_flattened())?;
            put(&g, "body", s.body.as_deref().unwrap_or(&[]))?;
        }
        std::fs::rename(&tmp, path)?;
        Ok(())
    }

    pub fn read(path: &Path, cells: usize) -> Result<State> {
        let g = hdf5_file()
            .open(path)
            .with_context(|| format!("opening {}", path.display()))?;
        ensure!(
            g.attr("explicit").is_ok(),
            "{} was not written by a run with [compressible] method = \"explicit\"",
            path.display()
        );
        let str_of = |n: &str| -> Result<String> {
            Ok(scalar::<h5::types::VarLenUnicode>(&g, n)?.as_str().into())
        };
        let u: Vec<f64> = get(&g, "conserved")?;
        ensure!(
            u.len() == cells * NV,
            "{} holds {} cells, the mesh has {cells}",
            path.display(),
            u.len() / NV
        );
        let p: Vec<f64> = get(&g, "points")?;
        let body: Vec<u8> = get(&g, "body")?;
        Ok(State {
            step: scalar::<u64>(&g, "step")? as usize,
            time: scalar(&g, "time")?,
            dt: scalar(&g, "time_step")?,
            u: u.as_chunks::<NV>().0.to_vec(),
            peak: get(&g, "peak_pressure")?,
            ignited: get(&g, "ignition_time")?,
            points: p.as_chunks::<3>().0.to_vec(),
            body: (!body.is_empty()).then_some(body),
            ledger: str_of("ledger")?,
            mesh_hash: str_of("mesh_hash")?,
        })
    }
}

#[cfg(feature = "hdf5")]
pub(super) use io::{read, write};

#[cfg(not(feature = "hdf5"))]
pub(super) fn write(_: &Path, _: &State) -> Result<()> {
    anyhow::bail!("restart files need the `hdf5` feature")
}

#[cfg(not(feature = "hdf5"))]
pub(super) fn read(_: &Path, _: usize) -> Result<State> {
    anyhow::bail!("restart files need the `hdf5` feature")
}
