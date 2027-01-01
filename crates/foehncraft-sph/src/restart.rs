//! The restart file of a particle run (step 40, stage S3): the particles in
//! the order of the solver and all that its next step reads, so that a
//! continued run has the bits of a run that never stopped.
//!
//! The file is a line of text ([`MAGIC`]), a line of JSON (the numbers of
//! [`Head`]) and the arrays as little-endian numbers, in the order of the
//! fields of [`Checkpoint`].

use crate::{Error, codes};
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::Path;

/// First line of the file.
pub const MAGIC: &str = "foehncraft.sph-restart 1";

/// The numbers of a restart file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Head {
    /// Steps done.
    pub step: usize,
    /// Time (s).
    pub time: f64,
    /// Time of the last neighbour lists.
    pub listed_at: f64,
    /// Particles that left the domain so far.
    pub lost: usize,
    /// Neighbour lists built so far.
    pub lists: usize,
    /// Largest speed, acceleration and shifting speed of the last step.
    pub largest: [f64; 3],
    /// Speed of sound of the run.
    pub sound_speed: f64,
    /// Density of the liquid.
    pub density: f64,
    /// Dimensions.
    pub dimension: usize,
    /// Spacing of the particles.
    pub spacing: f64,
    /// Smoothing length.
    pub smoothing_length: f64,
    /// Names of the walls.
    pub walls: Vec<String>,
    /// Liquid particles.
    pub particles: usize,
    /// Wall particles.
    pub wall_particles: usize,
    /// Particles of several sizes: the masses and smoothing lengths follow
    /// the other arrays.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sizes: Option<Sizes>,
    /// The number of fluids of a run with several (0: one): the masses
    /// follow the other arrays then, and the flags hold the fluid of every
    /// particle from bit 8 on.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub fluids: usize,
    /// The loads since the last row of the monitor.
    #[serde(default)]
    pub loads: crate::solve::MeanLoads,
    /// Mean density of a container full of liquid (kg/m³).
    #[serde(default)]
    pub level: Option<f64>,
    /// Reference density of the pressure (kg/m³; 0: none): the densities of
    /// the file hold the pressure less the weight of that density.
    #[serde(default, skip_serializing_if = "is_nought")]
    pub reference: f64,
    /// The layers of the nozzles.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub nozzles: Vec<crate::nozzle::Layers>,
    /// The heat since the last row of the monitor, with `[energy]`: the
    /// temperatures follow all other arrays then.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heats: Option<crate::heat::Heats>,
    /// Number of the next new particle, with nozzles.
    #[serde(default, skip_serializing_if = "is_zero32")]
    pub next: u32,
    /// Mass of the liquid of the start and of all layers of the nozzles,
    /// with nozzles.
    #[serde(default, skip_serializing_if = "is_nought")]
    pub given: f64,
}

fn is_zero32(n: &u32) -> bool {
    *n == 0
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

fn is_nought(v: &f64) -> bool {
    *v == 0.0
}

/// The numbers of a run with particles of several sizes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Sizes {
    /// Particles split so far.
    pub split: usize,
    /// Pairs merged so far.
    pub merged: usize,
    /// Number of the next new particle.
    pub next: u32,
    /// Neighbour lists since the last splitting and merging.
    pub lists: usize,
}

/// The state of a run between two steps.
#[derive(Debug, Clone, PartialEq)]
pub struct Checkpoint {
    /// The numbers.
    pub head: Head,
    /// Positions.
    pub x: Vec<[f64; 3]>,
    /// Positions at the last neighbour lists.
    pub listed: Vec<[f64; 3]>,
    /// Velocities.
    pub v: Vec<[f64; 3]>,
    /// Velocities of the shifting.
    pub drift: Vec<[f64; 3]>,
    /// Densities.
    pub rho: Vec<f64>,
    /// Their rates.
    pub rate: Vec<f64>,
    /// 1: at the free surface, 2: on its own.
    pub flags: Vec<u32>,
    /// Numbers of the particles at the start.
    pub id: Vec<u32>,
    /// Wall particles at the start of the run, in the order of the solver.
    pub wall_x: Vec<[f64; 3]>,
    /// Their normals.
    pub wall_n: Vec<[f64; 3]>,
    /// Their depths.
    pub wall_depth: Vec<f64>,
    /// The walls they belong to.
    pub wall: Vec<u32>,
    /// Masses, with [`Head::sizes`] only.
    pub m: Vec<f64>,
    /// Smoothing lengths.
    pub h: Vec<f64>,
    /// Volumes of the wall particles.
    pub wall_volume: Vec<f64>,
    /// Their smoothing lengths.
    pub wall_h: Vec<f64>,
    /// Temperatures, with [`Head::heats`] only.
    pub t: Vec<f64>,
}

fn broken(path: &Path, what: impl std::fmt::Display) -> Error {
    Error::new(codes::RESTART, format!("{}: {what}", path.display()))
}

impl Checkpoint {
    /// Writes the file; an older one stays until the new one is complete.
    pub fn write(&self, path: &Path) -> Result<(), Error> {
        let part = path.with_extension("part");
        let all = || -> std::io::Result<()> {
            let mut f = std::io::BufWriter::new(std::fs::File::create(&part)?);
            writeln!(f, "{MAGIC}")?;
            writeln!(f, "{}", serde_json::to_string(&self.head)?)?;
            for a in [&self.x, &self.listed, &self.v, &self.drift] {
                numbers(&mut f, a.as_flattened())?;
            }
            numbers(&mut f, &self.rho)?;
            numbers(&mut f, &self.rate)?;
            integers(&mut f, &self.flags)?;
            integers(&mut f, &self.id)?;
            numbers(&mut f, self.wall_x.as_flattened())?;
            numbers(&mut f, self.wall_n.as_flattened())?;
            numbers(&mut f, &self.wall_depth)?;
            integers(&mut f, &self.wall)?;
            for a in [&self.m, &self.h, &self.wall_volume, &self.wall_h, &self.t] {
                numbers(&mut f, a)?;
            }
            f.flush()?;
            drop(f);
            std::fs::rename(&part, path)
        };
        all().map_err(|e| broken(path, format!("the restart file cannot be written: {e}")))
    }

    /// Reads a file.
    pub fn read(path: &Path) -> Result<Self, Error> {
        let bytes = std::fs::read(path).map_err(|e| broken(path, e))?;
        let none = || broken(path, format!("not a restart file of `sph.run` (`{MAGIC}`)"));
        let line = |from: usize| {
            let n = bytes.get(from..)?.iter().position(|b| *b == b'\n')?;
            Some((
                std::str::from_utf8(&bytes[from..from + n]).ok()?,
                from + n + 1,
            ))
        };
        let (magic, at) = line(0).ok_or_else(none)?;
        if magic != MAGIC {
            return Err(none());
        }
        let (head, at) = line(at).ok_or_else(none)?;
        let head: Head = serde_json::from_str(head).map_err(|e| broken(path, e))?;
        let (n, w) = (head.particles, head.wall_particles);
        // 4 vectors, 2 numbers and 2 integers; 2 vectors, a number, an
        // integer; two numbers more of each for particles of several sizes
        let more = if head.sizes.is_some() { 1 } else { 0 };
        // (the masses alone with several fluids of one size)
        let masses = if head.fluids > 0 { 1 } else { more };
        let warm = usize::from(head.heats.is_some());
        let size = n
            .checked_mul(4 * 24 + 2 * 8 + 2 * 4 + 8 * (more + masses + warm))
            .and_then(|a| a.checked_add(w.checked_mul(2 * 24 + 8 + 4 + 16 * more)?));
        if size != Some(bytes.len() - at) {
            return Err(broken(path, "the file is cut off or has bytes too many"));
        }
        let mut r = Reader(&bytes[at..]);
        Ok(Self {
            x: r.vectors(n),
            listed: r.vectors(n),
            v: r.vectors(n),
            drift: r.vectors(n),
            rho: r.numbers(n),
            rate: r.numbers(n),
            flags: r.integers(n),
            id: r.integers(n),
            wall_x: r.vectors(w),
            wall_n: r.vectors(w),
            wall_depth: r.numbers(w),
            wall: r.integers(w),
            m: r.numbers(n * masses),
            h: r.numbers(n * more),
            wall_volume: r.numbers(w * more),
            wall_h: r.numbers(w * more),
            t: r.numbers(n * warm),
            head,
        })
    }
}

fn numbers(f: &mut impl Write, v: &[f64]) -> std::io::Result<()> {
    v.iter().try_for_each(|v| f.write_all(&v.to_le_bytes()))
}

fn integers(f: &mut impl Write, v: &[u32]) -> std::io::Result<()> {
    v.iter().try_for_each(|v| f.write_all(&v.to_le_bytes()))
}

/// The arrays, whose lengths are checked before.
struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn numbers(&mut self, n: usize) -> Vec<f64> {
        let (a, b) = self.0.split_at(8 * n);
        self.0 = b;
        a.as_chunks::<8>()
            .0
            .iter()
            .map(|b| f64::from_le_bytes(*b))
            .collect()
    }

    fn integers(&mut self, n: usize) -> Vec<u32> {
        let (a, b) = self.0.split_at(4 * n);
        self.0 = b;
        a.as_chunks::<4>()
            .0
            .iter()
            .map(|b| u32::from_le_bytes(*b))
            .collect()
    }

    fn vectors(&mut self, n: usize) -> Vec<[f64; 3]> {
        self.numbers(3 * n).as_chunks::<3>().0.to_vec()
    }
}
