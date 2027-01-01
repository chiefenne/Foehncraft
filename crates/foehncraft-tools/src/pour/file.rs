//! The pour file: what is poured, out of which nozzles, onto what.

use super::{Result, bad};
use foehncraft_sph::nozzle::{Mouths, Nozzle, Opening, Rate, Way};
use foehncraft_sph::rheology::{Law, RheologySection};
use foehncraft_sph::shape::{Shape, ShapeSpec};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// The format of the files this foehn reads.
pub const FORMAT: &str = "pour-0.1";

/// A way to solve a pour.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Solver {
    /// Particles without a mesh (`sph.run`).
    Particles,
    /// The volume of fluid on a mesh (`flow.run`).
    Vof,
}

impl Solver {
    /// The name, also that of the folder of its run.
    pub fn name(self) -> &'static str {
        match self {
            Self::Particles => "particles",
            Self::Vof => "vof",
        }
    }
}

/// A pour file.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PourFile {
    /// `pour-0.1`.
    pub pour_format: String,
    /// The pour as a whole.
    pub pour: Pour,
    /// The liquids by name.
    pub materials: BTreeMap<String, Material>,
    /// The nozzles: the keys of a particle case, `fluid` the name of a
    /// material (not needed with one material).
    pub nozzle: Vec<Nozzle>,
    /// What the liquid lands on.
    pub target: Target,
    /// The gas around the liquid (volume of fluid only).
    #[serde(default)]
    pub air: Air,
    /// Keys of the case of one solver, laid over the case that this file
    /// gives: `[native.particles.run] backend = "cuda"`.
    #[serde(default)]
    pub native: Native,
}

/// `[pour]`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Pour {
    /// 2 or 3; in 2D y points up, and masses and forces are per metre.
    #[serde(default = "three")]
    pub dimension: usize,
    /// Spacing of the particles and width of the cells (m).
    pub resolution: f64,
    /// The space of the run, lower and upper corner (m). Liquid that leaves
    /// it is gone and counted.
    pub region: [[f64; 3]; 2],
    /// Gravity (m/s²; default 9.81 down z, in 2D down y).
    #[serde(default)]
    pub gravity: Option<[f64; 3]>,
    /// End of the run (s).
    pub end: f64,
    /// Time between two rows of the report (s; default a twentieth of `end`).
    #[serde(default)]
    pub report_every: Option<f64>,
    /// What solves it where the call does not say: one or both.
    #[serde(default = "particles")]
    pub solvers: Vec<Solver>,
}

fn three() -> usize {
    3
}

fn particles() -> Vec<Solver> {
    vec![Solver::Particles]
}

/// `[materials.<name>]`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Material {
    /// Density (kg/m³).
    pub density: f64,
    /// Viscosity (Pa s), or a `rheology` in its place.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub viscosity: f64,
    /// A flow law: the keys of `[materials.<name>.rheology]` of a flow case.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rheology: Option<RheologySection>,
    /// Surface tension against the gas (N/m).
    #[serde(default)]
    pub surface_tension: f64,
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "the form that serde asks for"
)]
fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

/// `[target]`: a shape of a particle case.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
pub struct Target {
    /// A plate (`box`), a `sphere`, a `cylinder` or a closed surface from a
    /// file (`surface`).
    #[serde(flatten)]
    pub shape: ShapeSpec,
}

/// `[air]`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct Air {
    /// Density (kg/m³).
    pub density: f64,
    /// Viscosity (Pa s).
    pub viscosity: f64,
}

impl Default for Air {
    fn default() -> Self {
        Self {
            density: 1.2,
            viscosity: 1.8e-5,
        }
    }
}

/// `[native]`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct Native {
    /// Keys of the particle case.
    #[schemars(with = "serde_json::Map<String, serde_json::Value>")]
    pub particles: toml::Table,
    /// Keys of the flow case.
    #[schemars(with = "serde_json::Map<String, serde_json::Value>")]
    pub vof: toml::Table,
}

/// A nozzle ready to be asked where it is and what it gives.
#[derive(Debug, Clone)]
pub struct Mouth {
    /// As in the file.
    pub nozzle: Nozzle,
    /// Its openings.
    pub mouths: Mouths,
    /// The flow of every opening (kg/s).
    pub rate: Rate,
    /// Where its centre is.
    pub way: Way,
    /// The name and the number of its material.
    pub material: String,
}

/// A pour file read and checked.
#[derive(Debug)]
pub struct Plan {
    /// The file.
    pub file: PourFile,
    /// The name, that of the file.
    pub name: String,
    /// The folder of the file, from which its paths count.
    pub base: PathBuf,
    /// The nozzles.
    pub mouths: Vec<Mouth>,
    /// The target.
    pub target: Shape,
    /// The direction that points up: 1 (y) in 2D, 2 (z) in 3D.
    pub up: usize,
    /// Gravity (m/s²).
    pub gravity: [f64; 3],
}

impl Plan {
    /// Whether a point lies behind an opening, in the tube of its nozzle.
    pub fn in_a_tube(&self, x: [f64; 3], t: f64) -> bool {
        let (h, planar) = (self.file.pour.resolution, self.file.pour.dimension == 2);
        self.mouths.iter().any(|m| {
            let (at, e) = (m.way.at(t), m.mouths.direction);
            let behind: f64 = (0..3).map(|d| -(x[d] - at[d]) * e[d]).sum();
            behind > 0.0 && behind < 7.0 * h && m.inside(at, x, planar) > -1.5 * h
        })
    }

    /// Reads a pour file.
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| super::error(format!("{}: {e}", path.display())))?;
        let base = path.parent().map_or_else(PathBuf::new, Path::to_path_buf);
        let name = (path.file_stem()).map_or("pour".into(), |s| s.to_string_lossy().into_owned());
        Self::from_toml(&text, name, base)
    }

    /// The same from its text.
    pub fn from_toml(text: &str, name: String, base: PathBuf) -> Result<Self> {
        let file: PourFile = toml::from_str(text).map_err(|e| super::error(e.to_string()))?;
        if file.pour_format != FORMAT {
            return bad(format!(
                "`pour_format = \"{}\"`: this foehn reads \"{FORMAT}\"",
                file.pour_format
            ));
        }
        let p = &file.pour;
        let pos = |v: f64| v.is_finite() && v > 0.0;
        if p.dimension != 2 && p.dimension != 3 {
            return bad("`pour.dimension` is 2 or 3");
        }
        if !pos(p.resolution) || !pos(p.end) || p.report_every.is_some_and(|v| !pos(v)) {
            return bad("`pour.resolution`, `end` and `report_every` must be above 0");
        }
        let up = p.dimension - 1;
        let [lo, hi] = p.region;
        if (0..p.dimension).any(|d| !pos(hi[d] - lo[d])) {
            return bad("the upper corner of `pour.region` must lie above the lower one");
        }
        let mut gravity = [0.0; 3];
        gravity[up] = -9.81;
        let gravity = p.gravity.unwrap_or(gravity);
        if (0..3).any(|d| d != up && gravity[d] != 0.0)
            || gravity[up].is_nan()
            || gravity[up] >= 0.0
        {
            return bad(format!(
                "`pour.gravity` points down {}",
                ["x", "y", "z"][up]
            ));
        }
        if p.solvers.is_empty() {
            return bad("`pour.solvers` names no solver");
        }
        for (name, m) in &file.materials {
            if !pos(m.density) || m.surface_tension < 0.0 {
                return bad(format!(
                    "material `{name}`: the density must be above 0, the surface tension not below"
                ));
            }
            if m.rheology.is_some() == (m.viscosity != 0.0)
                || !(m.viscosity >= 0.0 && m.viscosity.is_finite())
            {
                return bad(format!(
                    "material `{name}`: give a `viscosity` above 0 or a `rheology`, one of the two"
                ));
            }
            if let Some(law) = &m.rheology {
                Law::new(law, name).map_err(|e| super::error(e.message))?;
            }
        }
        if file.nozzle.is_empty() {
            return bad("a pour needs a `[[nozzle]]`");
        }
        let sph = |e: foehncraft_sph::Error| super::error(e.message);
        let mut mouths = Vec::new();
        for n in &file.nozzle {
            let material = match (&n.fluid, file.materials.len()) {
                (Some(f), _) if file.materials.contains_key(f) => f.clone(),
                (None, 1) => file.materials.keys().next().cloned().unwrap_or_default(),
                (None, _) => {
                    return bad(format!(
                        "nozzle `{}`: say with `fluid` which of the materials it pours",
                        n.name
                    ));
                }
                (Some(f), _) => {
                    return bad(format!("nozzle `{}`: no material `{f}`", n.name));
                }
            };
            mouths.push(Mouth {
                mouths: Mouths::new(n, p.dimension, gravity).map_err(sph)?,
                rate: Rate::new(&n.name, &n.flow).map_err(sph)?,
                way: Way::new(n, &base).map_err(sph)?,
                nozzle: n.clone(),
                material,
            });
        }
        let target = Shape::new(&file.target.shape, p.dimension == 2, &base).map_err(sph)?;
        Ok(Self {
            target,
            name,
            base,
            mouths,
            up,
            gravity,
            file,
        })
    }

    /// The files that the pour file names.
    pub fn files(&self) -> Vec<PathBuf> {
        let mut out = Vec::new();
        if let ShapeSpec::Surface { file, .. } = &self.file.target.shape {
            out.push(self.base.join(file));
        }
        for n in &self.file.nozzle {
            if let Some(foehncraft_sph::nozzle::Track::File(f)) = &n.path {
                out.push(self.base.join(f));
            }
        }
        out
    }

    /// Seconds between two rows of the report.
    pub fn every(&self) -> f64 {
        self.file
            .pour
            .report_every
            .unwrap_or(self.file.pour.end / 20.0)
    }

    /// What the flows of all nozzles have given until a time (kg).
    pub fn asked(&self, t: f64) -> f64 {
        let of = |m: &Mouth| m.rate.sum(t) * m.mouths.centres.len() as f64;
        self.mouths.iter().map(of).sum()
    }
}

impl Mouth {
    /// How far inside the nearest opening a point lies (m; below 0
    /// outside), seen along the nozzle, with the centre of the pattern at
    /// `at`.
    pub fn inside(&self, at: [f64; 3], x: [f64; 3], planar: bool) -> f64 {
        let m = &self.mouths;
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let of = |c: &[f64; 3]| {
            let r = [0, 1, 2].map(|d| x[d] - at[d] - c[d]);
            let (a, b) = (dot(r, m.along), dot(r, m.across));
            let (half, wide) = self.half(planar);
            match self.nozzle.shape {
                _ if planar => half - a.abs(),
                Opening::Round => half - a.hypot(b),
                Opening::Slot => (half - a.abs()).min(wide - b.abs()),
            }
        };
        m.centres.iter().map(of).fold(f64::NEG_INFINITY, f64::max)
    }

    /// Half the size of an opening along and across.
    pub fn half(&self, planar: bool) -> (f64, f64) {
        let n = &self.nozzle;
        let h = |v: Option<f64>| 0.5 * v.unwrap_or(0.0);
        match n.shape {
            Opening::Round => (h(n.diameter), h(n.diameter)),
            Opening::Slot if planar => (h(n.width), h(n.width)),
            Opening::Slot => (h(n.length), h(n.width)),
        }
    }
}
