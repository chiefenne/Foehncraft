//! Triangle surfaces of immersed bodies (L13 stage 0, D225): the surface
//! check, its repairs, generalised winding numbers, inside/outside, signed
//! distance and the crossings of a segment with the surface.
//!
//! A [`Surface`] is a triangle soup, typically an STL file: the corners are
//! welded where their coordinates are **bitwise equal** (no tolerance, so
//! nothing is silently merged), which gives the edge structure the
//! [`check()`] needs. The queries (exact closest point, exact
//! segment–triangle test, hierarchical winding number) were written here
//! first and are the crate `mesh-query` since 2026-12-26, which KoflCraft
//! and MurmelCraft use too, so all three see the same body.
//!
//! Orientation: an outward surface (corners counter-clockwise seen from
//! outside, the STL convention) has the winding number 1 inside and 0
//! outside. The signed distance is negative inside (φ < 0 in the body), the
//! convention of the cut-cell stage (D227). Dirty input (holes,
//! self-intersections, duplicate or flipped triangles) is tolerated: the
//! winding number degrades gracefully (Jacobson et al. 2013) and the check
//! reports. Nothing is repaired on the way (owner decision Q2, 2026-11-22);
//! [`heal`] repairs when asked, into a new file.

pub mod body;
pub mod check;
pub mod heal;
pub mod moments;

pub use body::SurfaceBody;
pub use check::{SurfaceReport, check};
pub use mesh_query::Crossing;
pub use mesh_query::winding::{Winding, solid_angle};
pub use moments::{CutMoments, WallPiece};

use crate::format::stl::Triangle;
use rayon::prelude::*;

/// A triangle surface with welded corners and its hierarchies. The queries
/// are those of [`mesh_query::Surface`], which it holds.
#[derive(Debug, Clone)]
pub struct Surface(mesh_query::Surface);

impl std::ops::Deref for Surface {
    type Target = mesh_query::Surface;

    fn deref(&self) -> &mesh_query::Surface {
        &self.0
    }
}

impl Surface {
    /// The surface of the triangles `tris` (in metres), built on the
    /// threads of the current pool.
    pub fn new(tris: &[Triangle]) -> Self {
        Surface(mesh_query::Surface::new_on(
            tris,
            rayon::current_num_threads(),
        ))
    }

    /// Reads an STL file (ASCII or binary) and scales its coordinates by
    /// `scale` (for example 1e-3 for a file in millimetres).
    pub fn read_stl(path: &std::path::Path, scale: f64) -> Result<Self, String> {
        let mut tris = crate::format::stl::read(path)?;
        if scale != 1.0 {
            for t in &mut tris {
                for p in t.iter_mut() {
                    *p = p.map(|x| x * scale);
                }
            }
        }
        Ok(Surface::new(&tris))
    }

    /// Reads an STL file as [`Self::read_stl`] and returns the tags of its
    /// triangles too (the solids of an ASCII file, the attributes of a
    /// binary one: [`crate::format::stl::Tagged`]).
    pub fn read_stl_tagged(
        path: &std::path::Path,
        scale: f64,
    ) -> Result<(Self, Vec<u32>, Vec<String>), String> {
        let mut t = crate::format::stl::read_tagged(path)?;
        if scale != 1.0 {
            for tri in &mut t.triangles {
                for p in tri.iter_mut() {
                    *p = p.map(|x| x * scale);
                }
            }
        }
        Ok((Surface::new(&t.triangles), t.tags, t.solids))
    }

    /// The winding numbers of many points (parallel, deterministic).
    pub fn winding_numbers(&self, points: &[[f64; 3]]) -> Vec<f64> {
        points.par_iter().map(|&q| self.winding_number(q)).collect()
    }

    /// The signed distances of many points (parallel, deterministic); with
    /// `band = Some(b)` limited to the band.
    pub fn signed_distances(&self, points: &[[f64; 3]], band: Option<f64>) -> Vec<f64> {
        points
            .par_iter()
            .map(|&q| match band {
                Some(b) => self.signed_distance_band(q, b),
                None => self.signed_distance(q),
            })
            .collect()
    }

    /// Lower and upper corner of the bounding box (infinite for an empty
    /// surface).
    pub fn bounding_box(&self) -> ([f64; 3], [f64; 3]) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for v in &self.vertices {
            for k in 0..3 {
                lo[k] = lo[k].min(v[k]);
                hi[k] = hi[k].max(v[k]);
            }
        }
        (lo, hi)
    }
}
