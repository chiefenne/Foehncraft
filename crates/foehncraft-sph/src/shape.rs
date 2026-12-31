//! Shapes as signed distances: negative inside.

use crate::{Error, codes};
use foehncraft_mesh::surface::{Surface, file};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// A shape of a case file.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(tag = "shape", rename_all = "lowercase")]
pub enum ShapeSpec {
    /// A box between two corners.
    Box {
        /// Lower corner (m).
        lower: [f64; 3],
        /// Upper corner (m).
        upper: [f64; 3],
    },
    /// A sphere (in 2D a circle).
    Sphere {
        /// Centre (m).
        center: [f64; 3],
        /// Radius (m).
        radius: f64,
    },
    /// A cylinder about an axis, endless without a length.
    Cylinder {
        /// Middle of the cylinder, on its axis (m).
        center: [f64; 3],
        /// Direction of the axis (default z).
        #[serde(default = "z_axis")]
        axis: [f64; 3],
        /// Radius (m).
        radius: f64,
        /// Length (m).
        #[serde(default)]
        length: Option<f64>,
    },
    /// A closed surface from a file (`stl` is the older name).
    #[serde(alias = "stl")]
    Surface {
        /// The file, relative to the case file: STL, a surface file of
        /// MurmelCraft or STEP, told apart by the content.
        file: PathBuf,
        /// Factor from the unit of the file to metres (default 1e-3, a file
        /// in millimetres; STEP states its unit, the factor comes on top,
        /// default 1).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scale: Option<f64>,
    },
}

fn z_axis() -> [f64; 3] {
    [0.0, 0.0, 1.0]
}

/// A shape ready for distances.
#[derive(Debug)]
pub struct Shape {
    kind: Kind,
    planar: bool,
}

#[derive(Debug)]
enum Kind {
    Box([f64; 3], [f64; 3]),
    Sphere([f64; 3], f64),
    Cylinder([f64; 3], [f64; 3], f64, f64),
    Stl(Box<Surface>),
}

pub(crate) fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn bad(m: impl Into<String>) -> Error {
    Error::new(codes::CASE, m)
}

impl Shape {
    /// Builds the shape; `planar` for a 2D case (z is ignored), `base` the
    /// folder of the case file.
    pub fn new(spec: &ShapeSpec, planar: bool, base: &Path) -> Result<Self, Error> {
        let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
        let kind = match spec {
            ShapeSpec::Box { lower, upper } => {
                let n = if planar { 2 } else { 3 };
                if !finite(lower) || !finite(upper) || (0..n).any(|d| lower[d] >= upper[d]) {
                    return Err(bad("a box needs `lower` below `upper` in every direction"));
                }
                Kind::Box(*lower, *upper)
            }
            ShapeSpec::Sphere { center, radius } => {
                if !finite(center) || !(radius.is_finite() && *radius > 0.0) {
                    return Err(bad("a sphere needs a positive `radius`"));
                }
                Kind::Sphere(*center, *radius)
            }
            ShapeSpec::Cylinder {
                center,
                axis,
                radius,
                length,
            } => {
                let l = norm(*axis);
                if !finite(center) || !(radius.is_finite() && *radius > 0.0) {
                    return Err(bad("a cylinder needs a positive `radius`"));
                }
                if !(l.is_finite() && l > 0.0) || length.is_some_and(|x| x.is_nan() || x <= 0.0) {
                    return Err(bad("a cylinder needs an `axis` and a positive `length`"));
                }
                if planar && (axis[0] != 0.0 || axis[1] != 0.0) {
                    return Err(bad("in 2D the axis of a cylinder is z"));
                }
                Kind::Cylinder(
                    *center,
                    [axis[0] / l, axis[1] / l, axis[2] / l],
                    *radius,
                    length.filter(|_| !planar).unwrap_or(f64::INFINITY) * 0.5,
                )
            }
            ShapeSpec::Surface { file, scale } => {
                if planar {
                    return Err(bad("a surface from a file needs a 3D case"));
                }
                let s = file::read(&base.join(file), *scale, Default::default())
                    .map_err(bad)?
                    .into_surface();
                if s.is_empty() {
                    return Err(bad(format!("{}: no triangles", file.display())));
                }
                Kind::Stl(Box::new(s))
            }
        };
        Ok(Self { kind, planar })
    }

    /// The signed distance of `x` (m), negative inside.
    pub fn distance(&self, x: [f64; 3]) -> f64 {
        match &self.kind {
            Kind::Box(lo, hi) => {
                let n = if self.planar { 2 } else { 3 };
                let (mut out, mut inside) = (0.0, f64::NEG_INFINITY);
                for d in 0..n {
                    let q = (lo[d] - x[d]).max(x[d] - hi[d]);
                    out += q.max(0.0).powi(2);
                    inside = inside.max(q);
                }
                if inside > 0.0 { out.sqrt() } else { inside }
            }
            Kind::Sphere(c, r) => {
                let z = if self.planar { 0.0 } else { x[2] - c[2] };
                norm([x[0] - c[0], x[1] - c[1], z]) - r
            }
            Kind::Cylinder(c, a, r, half) => {
                let d = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
                let s = d[0] * a[0] + d[1] * a[1] + d[2] * a[2];
                let radial = norm([d[0] - s * a[0], d[1] - s * a[1], d[2] - s * a[2]]) - r;
                let end = s.abs() - half;
                if radial > 0.0 && end > 0.0 {
                    (radial * radial + end * end).sqrt()
                } else {
                    radial.max(end)
                }
            }
            Kind::Stl(s) => s.signed_distance_clean(x),
        }
    }

    /// The gradient of the distance at a point beside a triangle surface,
    /// where one search gives it; `None` for the other shapes and on the
    /// surface. `inside` tells the side of the point.
    pub(crate) fn slope(&self, x: [f64; 3], inside: bool) -> Option<[f64; 3]> {
        let Kind::Stl(s) = &self.kind else {
            return None;
        };
        let (c, d) = s.nearest(x)?;
        let sign = if inside { -1.0 } else { 1.0 };
        (d > 0.0).then(|| [0, 1, 2].map(|m| sign * (x[m] - c[m]) / d))
    }

    /// The bounding box; an endless direction is infinite.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        let (mut lo, mut hi) = match &self.kind {
            Kind::Box(lo, hi) => (*lo, *hi),
            Kind::Sphere(c, r) => (c.map(|v| v - r), c.map(|v| v + r)),
            Kind::Cylinder(c, a, r, half) => {
                let mut e = [0.0; 3];
                for d in 0..3 {
                    let along = if a[d] == 0.0 { 0.0 } else { a[d].abs() * half };
                    e[d] = along + r * (1.0 - a[d] * a[d]).max(0.0).sqrt();
                }
                (
                    [c[0] - e[0], c[1] - e[1], c[2] - e[2]],
                    [c[0] + e[0], c[1] + e[1], c[2] + e[2]],
                )
            }
            Kind::Stl(s) => s.bounding_box(),
        };
        if self.planar {
            (lo[2], hi[2]) = (0.0, 0.0);
        }
        (lo, hi)
    }

    /// The gradient of the signed distance at `x` (a unit vector out of the
    /// shape), by central differences over `step`.
    pub fn normal(&self, x: [f64; 3], step: f64) -> [f64; 3] {
        let mut g = [0.0; 3];
        for (d, v) in g
            .iter_mut()
            .enumerate()
            .take(if self.planar { 2 } else { 3 })
        {
            let (mut a, mut b) = (x, x);
            a[d] -= step;
            b[d] += step;
            *v = self.distance(b) - self.distance(a);
        }
        let l = norm(g);
        if l > 0.0 { g.map(|v| v / l) } else { [0.0; 3] }
    }
}
