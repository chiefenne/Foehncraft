//! The built-in block grid of a plane section (`[mesh.block]`, relief
//! valve block-mesh stage BV2): a block topology of KoflCraft's shared
//! crate `block-smoother`, gridded with its spacing laws, smoothed by its
//! variational smoother and extruded into one layer of hexahedra in z
//! (a 2D case: the boundaries `zmin` and `zmax`).
//!
//! The one template is `valve-section`: a container with a roof, a vent
//! in the roof, a plate resting on the roof over the vent with a thin gap,
//! sealed on the seat lands, and open air above
//! ([`block_smoother::valve`]). Its boundaries are `ymin`, `xmin`, `xmax`
//! (the container), `roof`, `plate`, `open_left`, `open_right`, `ymax`.
//! The cells are small at the four corners of the gap (the roof's corners
//! at the vent, the plate's lower corners) and the thin rows of the gap
//! fan out away from the valve. Every key is optional; the defaults are
//! the 20 ft container of the relief valve case.
//!
//! ```toml
//! [mesh.block]
//! template = "valve-section"
//! depth = 0.02          # thickness of the one cell layer in z (m)
//! corner = 5e-4         # cell length at the four gap corners (m)
//! ```
//!
//! The nodes of the mesh are the nodes of the plane grid at z = 0 (node i)
//! and at z = `depth` (node i + n), in the order of the crate's grid, so
//! that a moving mesh (`[mesh_motion] grid = "block"`) can take them from
//! the same topology at every step.

use crate::builder::MeshBuilder;
use crate::mesh::Mesh;
use block_smoother::plane::{Options, min_corner_sine, smooth};
use block_smoother::topology::{Grid, P2};
use block_smoother::valve::{ValveSection, ValveTopology};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// `[mesh.block]`: a block grid of a plane section from a template of
/// KoflCraft's `block-smoother` (the keys of [`ValveSection`]; omitted ones
/// take its defaults).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct BlockSpec {
    /// The topology: `valve-section` (the only one).
    pub template: String,
    /// Thickness of the cell layer in z (m).
    pub depth: f64,
    /// Smooth the grid with the variational smoother (off: the TFI grid).
    pub smooth: bool,
    /// Width of the container and of the section (m), default 6.0.
    pub width: Option<f64>,
    /// Inside height of the container (m), default 2.4.
    pub height: Option<f64>,
    /// Thickness of the roof (m), default 0.1.
    pub roof: Option<f64>,
    /// Width of the vent in the roof (m), default 1.0.
    pub vent: Option<f64>,
    /// Width of the plate (m), default 1.4.
    pub plate_width: Option<f64>,
    /// Thickness of the plate (m), default 0.03.
    pub plate_thickness: Option<f64>,
    /// Gap between roof and plate at rest (m), default 0.003.
    pub gap: Option<f64>,
    /// Distance between the two seal lines (m), default 1.2.
    pub seal: Option<f64>,
    /// Height of the top of the section (m), default 5.5.
    pub top: Option<f64>,
    /// Height above the roof at the far boundary where the gap's rows end (m), default 0.3.
    pub fan_gap: Option<f64>,
    /// Height of the plate side's rows at the far boundary (m), default 0.5.
    pub fan_side: Option<f64>,
    /// How far the vent's columns spread out at the floor (m), default 0.8.
    pub fan_floor: Option<f64>,
    /// How far the plate edge's columns spread out at the top (m), default 0.6.
    pub fan_top: Option<f64>,
    /// Cell length at the four gap corners (m), default 5e-4.
    pub corner: Option<f64>,
    /// Cell height across the gap at its two walls (m), default 2.5e-4.
    pub gap_cell: Option<f64>,
    /// Cell length at the roof's lower corners at the vent (m), default 3e-3.
    pub neck_corner: Option<f64>,
    /// Cell length at the plate's upper corners (m), default 2e-3.
    pub plate_corner: Option<f64>,
    /// Cells of the container left of the vent, default 30.
    pub cells_container: Option<usize>,
    /// Cells across half the vent, default 20.
    pub cells_half_vent: Option<usize>,
    /// Cells over the container height, default 30.
    pub cells_height: Option<usize>,
    /// Cells over the thickness of the roof in the vent, default 16.
    pub cells_neck: Option<usize>,
    /// Cells across the gap, default 8.
    pub cells_gap: Option<usize>,
    /// Cells along one seat land piece (seal to vent, seal to plate edge), default 16.
    pub cells_land: Option<usize>,
    /// Cells along the roof outside the plate, default 40.
    pub cells_outside: Option<usize>,
    /// Cells along the plate's side, default 12.
    pub cells_plate_side: Option<usize>,
    /// Cells above the plate, default 30.
    pub cells_above: Option<usize>,
    /// Cells along half the plate's top, default 20.
    pub cells_half_plate: Option<usize>,
}

impl Default for BlockSpec {
    fn default() -> Self {
        Self {
            template: "valve-section".into(),
            depth: 0.02,
            smooth: true,
            width: None,
            height: None,
            roof: None,
            vent: None,
            plate_width: None,
            plate_thickness: None,
            gap: None,
            seal: None,
            top: None,
            fan_gap: None,
            fan_side: None,
            fan_floor: None,
            fan_top: None,
            corner: None,
            gap_cell: None,
            neck_corner: None,
            plate_corner: None,
            cells_container: None,
            cells_half_vent: None,
            cells_height: None,
            cells_neck: None,
            cells_gap: None,
            cells_land: None,
            cells_outside: None,
            cells_plate_side: None,
            cells_above: None,
            cells_half_plate: None,
        }
    }
}

/// The plane grid of a block spec with its nodes at rest.
pub struct PlaneGrid {
    /// The topology with the plate's vertices.
    pub valve: ValveTopology,
    /// Its grid.
    pub grid: Grid,
    /// The nodes at rest (smoothed, or the TFI).
    pub rest: Vec<P2>,
    /// Smallest sine of a cell corner of the TFI and of the grid at rest.
    pub sine_tfi: f64,
    /// (at rest)
    pub sine_rest: f64,
}

impl BlockSpec {
    /// The section of the template with the given keys.
    pub fn section(&self) -> Result<ValveSection, String> {
        if self.template != "valve-section" {
            return Err(format!(
                "[mesh.block] template = \"{}\": the only template is \"valve-section\"",
                self.template
            ));
        }
        if !(self.depth > 0.0 && self.depth.is_finite()) {
            return Err(format!(
                "[mesh.block] depth must be positive, got {}",
                self.depth
            ));
        }
        let mut s = ValveSection::default();
        macro_rules! take {
            ($($k:ident),*) => {$( if let Some(v) = self.$k { s.$k = v; } )*};
        }
        take!(
            width,
            height,
            roof,
            vent,
            plate_width,
            plate_thickness,
            gap,
            seal,
            top,
            fan_gap,
            fan_side,
            fan_floor,
            fan_top,
            corner,
            gap_cell,
            neck_corner,
            plate_corner,
            cells_container,
            cells_half_vent,
            cells_height,
            cells_neck,
            cells_gap,
            cells_land,
            cells_outside,
            cells_plate_side,
            cells_above,
            cells_half_plate
        );
        s.validate().map_err(|e| format!("[mesh.block]: {e}"))?;
        Ok(s)
    }

    /// The plane grid at rest.
    pub fn plane(&self) -> Result<PlaneGrid, String> {
        let valve = self
            .section()?
            .topology()
            .map_err(|e| format!("[mesh.block]: {e}"))?;
        let grid = Grid::build(&valve.topology).map_err(|e| format!("[mesh.block]: {e}"))?;
        let tfi = grid.reference();
        let sine_tfi = min_corner_sine(&grid, &tfi);
        let rest = if self.smooth {
            smooth(&grid, &tfi, &tfi, &Options::default())
                .map_err(|e| format!("[mesh.block]: the smoother: {e}"))?
                .0
        } else {
            tfi
        };
        let sine_rest = min_corner_sine(&grid, &rest);
        if sine_rest <= 0.0 {
            return Err(format!(
                "[mesh.block]: the grid at rest has a folded cell corner (smallest sine {sine_rest:.3})"
            ));
        }
        Ok(PlaneGrid {
            valve,
            grid,
            rest,
            sine_tfi,
            sine_rest,
        })
    }

    /// The mesh: the plane grid at rest extruded by `depth`.
    pub fn generate(&self) -> Result<Mesh, String> {
        let p = self.plane()?;
        extrude(&p.grid, &p.rest, self.depth)
    }

    /// One line for the log.
    pub fn describe(&self) -> String {
        format!(
            "block grid `{}` of KoflCraft's block-smoother, one layer of {} m{}",
            self.template,
            self.depth,
            if self.smooth {
                ", variational smoother"
            } else {
                ", TFI"
            }
        )
    }
}

/// The 3D nodes of a plane grid at `x`: z = 0 first, then z = `depth`.
pub fn points_3d(x: &[P2], depth: f64) -> Vec<[f64; 3]> {
    x.iter()
        .map(|p| [p[0], p[1], 0.0])
        .chain(x.iter().map(|p| [p[0], p[1], depth]))
        .collect()
}

/// One layer of hexahedra over the cells of `grid` at the nodes `x`.
pub fn extrude(grid: &Grid, x: &[P2], depth: f64) -> Result<Mesh, String> {
    let n = grid.nodes;
    let up = |a: usize| (a + n) as u32;
    let lo = |a: usize| a as u32;
    let mut b = MeshBuilder::new(points_3d(x, depth), grid.quads.len());
    let mut owner: HashMap<(usize, usize), usize> = HashMap::new();
    for (c, q) in grid.quads.iter().enumerate() {
        for k in 0..4 {
            owner.insert((q[k], q[(k + 1) % 4]), c);
        }
    }
    for (c, q) in grid.quads.iter().enumerate() {
        for k in 0..4 {
            let (a, d) = (q[k], q[(k + 1) % 4]);
            if let Some(&o) = owner.get(&(d, a))
                && c < o
            {
                b.add_interior(&[lo(a), lo(d), up(d), up(a)], c as u32, o as u32);
            }
        }
    }
    for name in &grid.patch_names {
        b.declare_boundary(name);
    }
    for f in &grid.boundary {
        let [a, d] = f.nodes;
        b.add_boundary(
            &[lo(a), lo(d), up(d), up(a)],
            f.quad as u32,
            &grid.patch_names[f.patch],
        );
    }
    for (c, q) in grid.quads.iter().enumerate() {
        b.add_boundary(&[lo(q[0]), lo(q[3]), lo(q[2]), lo(q[1])], c as u32, "zmin");
    }
    for (c, q) in grid.quads.iter().enumerate() {
        b.add_boundary(&[up(q[0]), up(q[1]), up(q[2]), up(q[3])], c as u32, "zmax");
    }
    b.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Geometry;

    /// Invariant: the valve section extrudes into a closed mesh whose
    /// volume is the plane area times the depth and whose boundaries are
    /// the template's patches plus zmin and zmax. A face given the wrong
    /// way round or a lost boundary face breaks the mesh check.
    #[test]
    fn valve_section_extrudes_into_a_valid_mesh() {
        let spec = BlockSpec {
            smooth: false,
            ..BlockSpec::default()
        };
        let mesh = spec.generate().unwrap();
        mesh.validate().unwrap();
        let geo = Geometry::compute(&mesh);
        let v: f64 = geo.cell_volume[..mesh.n_cells].iter().sum();
        let s = spec.section().unwrap();
        let area =
            s.width * s.top - (s.width - s.vent) * s.roof - s.plate_width * s.plate_thickness;
        assert!(
            (v - area * spec.depth).abs() < 1e-9 * v,
            "{v} {}",
            area * spec.depth
        );
        assert!(geo.cell_volume[..mesh.n_cells].iter().all(|&x| x > 0.0));
        let names: Vec<&str> = mesh.boundaries.iter().map(|b| b.name.as_str()).collect();
        for n in [
            "ymin",
            "xmin",
            "xmax",
            "roof",
            "plate",
            "open_left",
            "open_right",
            "ymax",
            "zmin",
            "zmax",
        ] {
            assert!(names.contains(&n), "{n} in {names:?}");
        }
    }
}
