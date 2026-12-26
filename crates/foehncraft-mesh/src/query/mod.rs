//! The geometry-query layer (D108): searches on surfaces and cells written
//! once, deterministic (fixed traversal rules, ties broken by global id,
//! D93).
//!
//! Part 1 (stage 6): a bounding volume hierarchy over the wall faces and the
//! closest-point query, for the exact wall distance of D48
//! ([`wall_distance`]), and the same distance for a mesh with a rigidly
//! turning part at any angle without a rebuild ([`TurningWallDistance`],
//! the sliding mesh of D182).
//!
//! Part 2: the hierarchy over cell boxes ([`CellTree`]), the point search
//! of [`crate::locate`] and the donor-candidate search; ray casting on the
//! surface hierarchy with an exact, watertight segment–triangle test
//! ([`Bvh::first_hit`], [`Bvh::ray_first_hit`], [`Bvh::occluded`]).
//! Part 3, the winding numbers, is in [`crate::surface`]. The hierarchy, the
//! rays, the exact orientation tests ([`predicates`], D225) and the winding
//! numbers are the crate `mesh-query`, shared with KoflCraft and MurmelCraft.

pub mod bvh;
pub mod cells;
pub mod turning;

pub use bvh::{Bvh, Closest, MeshFaces, SurfaceFaces, wall_distance};
pub use cells::CellTree;
pub use mesh_query::predicates;
pub use mesh_query::ray::{End, Hit, SegmentHit, segment_triangle};
pub use turning::TurningWallDistance;
