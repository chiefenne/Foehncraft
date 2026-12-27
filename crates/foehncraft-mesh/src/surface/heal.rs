//! Repairs of a broken triangle surface, on request (owner decision of
//! 2026-12-26: into a new file, never on the way to a run).
//!
//! The list of what is wrong and the repairs are those of the crate
//! `mesh-features`, the ones of KoflCraft's `kofl heal` and MurmelCraft's
//! Heal step: near points joined, duplicates and triangles without area
//! out, every shell wound for where it lies, fins and small loose pieces
//! removed, holes filled, crossings cut. The coordinates and sizes here
//! are those of the file, without a scale.

use crate::format::stl::{Tagged, Triangle};
use mesh_features::{HealItem, HealKind, HealOptions, Healing, HealingError};
use std::fmt::Write;

pub use mesh_features::{HealLogEntry, HealReport, Repair};

/// The numbers a surface is judged with, in the unit of the file.
#[derive(Debug, Clone, Copy, Default)]
pub struct Sizes {
    /// The cell size of the mesh around the body (default: the box
    /// diagonal over 50).
    pub cell_size: Option<f64>,
    /// Points closer than this are one point (default: a millionth of the
    /// box diagonal).
    pub weld_tol: Option<f64>,
}

impl Sizes {
    fn options(&self) -> HealOptions<'static> {
        HealOptions {
            cell_size: self.cell_size,
            weld_tol: self.weld_tol,
            ..HealOptions::default()
        }
    }
}

/// A surface under repair.
#[derive(Debug, Clone)]
pub struct Broken {
    healing: Healing,
    /// The patch of every triangle of the input.
    patch: Vec<u32>,
    /// The names of the patches.
    names: Vec<String>,
}

impl Broken {
    /// Starts on the triangles of an STL file. Its solids are the patches;
    /// in a binary file, the triangles of one attribute (`tag_<n>`).
    pub fn new(stl: &Tagged) -> Result<Self, String> {
        let mut points = Vec::with_capacity(3 * stl.triangles.len());
        let mut triangles = Vec::with_capacity(stl.triangles.len());
        for t in &stl.triangles {
            let first = u32::try_from(points.len()).map_err(|_| "too many triangles")?;
            points.extend(t);
            triangles.push([first, first + 1, first + 2]);
        }
        let (patch, names) = if stl.solids.is_empty() {
            let mut tags = stl.tags.clone();
            tags.sort_unstable();
            tags.dedup();
            let patch = (stl.tags.iter())
                .map(|t| tags.partition_point(|x| x < t) as u32)
                .collect();
            let names = match tags.len() {
                1 => vec!["body".into()],
                _ => tags.iter().map(|t| format!("tag_{t}")).collect(),
            };
            (patch, names)
        } else {
            (stl.tags.clone(), stl.solids.clone())
        };
        Ok(Broken {
            healing: Healing::new(&points, &triangles).map_err(|e| e.to_string())?,
            patch,
            names,
        })
    }

    /// What is wrong with the surface as it is now.
    pub fn check(&self, sizes: &Sizes) -> Result<HealReport, HealingError> {
        // one patch over a whole surface is no opening
        if self.names.len() < 2 {
            return self.healing.check(&sizes.options());
        }
        let patches: Vec<i32> = self.patches().into_iter().map(|p| p as i32).collect();
        self.healing.check_with(&patches, &sizes.options())
    }

    /// The repairs that keep the shape ([`Healing::safe`]).
    pub fn safe(&mut self, sizes: &Sizes) -> Result<(), HealingError> {
        self.healing.safe(&sizes.options()).map(|_| ())
    }

    /// Every default repair ([`Healing::all`]).
    pub fn all(&mut self, sizes: &Sizes) -> Result<(), HealingError> {
        self.healing.all(&sizes.options()).map(|_| ())
    }

    /// One repair on items of [`Self::check`], by their numbers; `None`
    /// takes the default of each item.
    pub fn apply(
        &mut self,
        items: &[u32],
        repair: Option<Repair>,
        sizes: &Sizes,
    ) -> Result<(), HealingError> {
        let report = self.check(sizes)?;
        self.healing
            .apply_to(&report, items, repair, true, &sizes.options())
    }

    /// The repairs done, in order.
    pub fn log(&self) -> &[HealLogEntry] {
        &self.healing.log.entries
    }

    fn patches(&self) -> Vec<u32> {
        self.healing.patches(&self.patch, self.names.len() as u32)
    }

    /// The triangles now, each with its patch, and the names of the
    /// patches: those of the input, then one per hole closed with a flat
    /// cap (`opening`, `opening_2`, …).
    pub fn surface(&self) -> Tagged {
        let mut solids = self.names.clone();
        for _ in 0..self.healing.openings() {
            let name = (1..)
                .map(|n| match n {
                    1 => "opening".to_string(),
                    n => format!("opening_{n}"),
                })
                .find(|n| !solids.contains(n))
                .unwrap_or_default();
            solids.push(name);
        }
        let corners = |t: &[u32; 3]| t.map(|v| self.healing.points[v as usize]);
        Tagged {
            triangles: self.healing.triangles.iter().map(corners).collect(),
            tags: self.patches(),
            solids,
        }
    }
}

/// The ASCII STL text of a surface, a solid per patch, with the
/// coordinates in full, so that equal points stay equal when it is read.
pub fn to_stl(surface: &Tagged) -> String {
    let mut of: Vec<Vec<&Triangle>> = vec![Vec::new(); surface.solids.len()];
    for (t, &tag) in surface.triangles.iter().zip(&surface.tags) {
        of[tag as usize].push(t);
    }
    let mut out = String::with_capacity(260 * surface.triangles.len());
    for (name, triangles) in surface.solids.iter().zip(of) {
        if triangles.is_empty() {
            continue;
        }
        let _ = writeln!(out, "solid {name}");
        for t in triangles {
            out.push_str("facet normal 0 0 0\nouter loop\n");
            for [x, y, z] in t {
                let _ = writeln!(out, "vertex {x:?} {y:?} {z:?}");
            }
            out.push_str("endloop\nendfacet\n");
        }
        let _ = writeln!(out, "endsolid {name}");
    }
    out
}

/// The items of `report`, those that keep a surface from being a solid
/// first, then by number.
pub fn items(report: &HealReport) -> Vec<&HealItem> {
    let mut items: Vec<&HealItem> = report.items().collect();
    items.sort_by_key(|i| (!i.stops_mesh, i.number));
    items
}

/// What an item is, in words (without the mesher's note on it).
pub fn words(item: &HealItem) -> String {
    let words = item.words();
    match words.split_once(" The mesh cannot be made") {
        Some((what, _)) => what.into(),
        None => words,
    }
}

/// The kind of an item as its name in files (`self_intersection`).
pub fn kind_name(kind: HealKind) -> String {
    match serde_json::to_value(kind) {
        Ok(serde_json::Value::String(s)) => s,
        _ => kind.code().into(),
    }
}
