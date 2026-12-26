//! Exact orientation predicates (D225): the signs of the orientation
//! determinants of binary64 points, always right (Shewchuk 1997). Written
//! here first; the code lives in the crate `mesh-query` that FoehnCraft,
//! KoflCraft and MurmelCraft share since 2026-12-26.

pub use mesh_query::predicates::{orient2d, orient2d_exact, orient3d, orient3d_exact};
