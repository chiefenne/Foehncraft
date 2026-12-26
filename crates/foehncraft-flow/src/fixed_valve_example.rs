//! The example motion bundle of a round cylinder with a fixed open valve
//! (tool `motion.example`, key `fixed_valve`; engine stage EN4). It is the
//! assembly in which Morse, Whitelaw & Yianneskis (1979) measured the flow
//! that a piston draws in through the annular gap around a valve; the
//! dimensions are those of the sketch in Verzicco, Mohd-Yusof, Orlandi &
//! Haworth (Center for Turbulence Research, Proc. Summer Program 1998,
//! p. 173).
//!
//! ```text
//!   \     | |     /    z
//!    \    | |    /     |   cone
//!     |   | |   |      |   port
//!     |  _| |_  |      |
//!  ___/ /_____\ \___   0   gap, along the seat angle
//!  |               |
//!  |   cylinder    |
//!  |_______________|       piston
//! ```
//!
//! - **Cells.** A square core and rings around it, the same in every layer
//!   of the cylinder. The gap, the port and the cone are rings with the
//!   same cells around the axis.
//! - **The valve** never moves, so its gap is always open and nothing is
//!   compressed. Its back is flat: the fillet to the stem is left out.
//! - **Layer events.** The keys `layers`, `keep` and `overlap` of the
//!   example mean what they mean for the box-shaped chamber
//!   ([`crate::bundle_example`]).

use serde::{Deserialize, Serialize};

/// `fixed_valve` of the example: the valve, its port and the cells (lengths
/// in m).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct FixedValveSpec {
    /// Radius of the valve on the plane of the head.
    pub valve_radius: f64,
    /// Radius of the opening in the head.
    pub port_radius: f64,
    /// Angle between the seat and the plane of the head (degrees).
    pub seat_angle: f64,
    /// Height of the gap between valve and seat.
    pub seat_height: f64,
    /// Length of the straight port behind it.
    pub port_length: f64,
    /// Length of the cone behind the port.
    pub cone_length: f64,
    /// Radius of its open end.
    pub cone_radius: f64,
    /// Radius of the valve stem.
    pub stem_radius: f64,
    /// Cells around the axis (a multiple of 4).
    pub around: usize,
    /// Cells across the gap.
    pub gap_cells: usize,
    /// Largest size of the cells in the radius.
    pub cell: f64,
    /// Largest ratio of two neighbouring cells in the radius and along the
    /// port.
    pub growth: f64,
}

impl Default for FixedValveSpec {
    fn default() -> Self {
        Self {
            valve_radius: 0.0168,
            port_radius: 0.0208,
            seat_angle: 60.0,
            seat_height: 0.0065,
            port_length: 0.0165,
            cone_length: 0.04,
            cone_radius: 0.033,
            stem_radius: 0.003,
            around: 48,
            gap_cells: 5,
            cell: 0.002,
            growth: 1.15,
        }
    }
}

#[cfg(feature = "hdf5")]
pub(crate) use writer::write;

#[cfg(feature = "hdf5")]
mod writer {
    use super::FixedValveSpec;
    use crate::bundle::Law;
    use crate::bundle_example::ExampleSpec;
    use crate::chamber_example::{Chamber, Gate, Layers, Place, even, fail, graded};
    use anyhow::Result;
    use foehncraft_mesh::Mesh;
    use foehncraft_mesh::format::{CellKind, ElementMesh};
    use std::f64::consts::{PI, TAU};
    use std::path::{Path, PathBuf};

    /// A plane of the port: its height above the head and the radii of its
    /// rings of nodes, from the stem outwards.
    struct Level {
        z: f64,
        radii: Vec<f64>,
    }

    /// What does not change between the epochs.
    struct Grid {
        around: usize,
        /// The nodes and cells of a plane of the cylinder: first the square
        /// core, then the rings of `around` nodes.
        nodes: Vec<[f64; 2]>,
        quads: Vec<[usize; 4]>,
        /// Cross-section and centre of the cells.
        columns: Vec<(f64, [f64; 2])>,
        core: usize,
        /// The rings of nodes at the radius of the valve and of the opening.
        gap: [usize; 2],
        rings: usize,
        /// The planes of the port from the head upwards. Up to plane `back`
        /// (the back of the valve) only the rings from `inner` on exist.
        levels: Vec<Level>,
        back: usize,
        inner: usize,
        layers: Layers,
    }

    /// Cross-section and centre of a plane cell.
    fn section(p: [[f64; 2]; 4]) -> (f64, [f64; 2]) {
        let (mut a, mut c) = (0.0, [0.0; 2]);
        for i in 0..4 {
            let (q, r) = (p[i], p[(i + 1) % 4]);
            let w = q[0] * r[1] - r[0] * q[1];
            a += 0.5 * w;
            for d in 0..2 {
                c[d] += (q[d] + r[d]) * w / 6.0;
            }
        }
        (a, c.map(|x| x / a))
    }

    impl Grid {
        fn new(s: &ExampleSpec, v: &FixedValveSpec, clearance: f64) -> Self {
            let n = v.around / 4;
            let at = |r: f64, k: usize| {
                // (the first node is a corner of the core)
                let a = -0.75 * PI + TAU * k as f64 / v.around as f64;
                [r * a.cos(), r * a.sin()]
            };
            // the core: a square with round sides
            let rc = 0.55 * v.valve_radius;
            let mut nodes = Vec::new();
            for j in 0..=n {
                for i in 0..=n {
                    let (a, b) = (
                        2.0 * i as f64 / n as f64 - 1.0,
                        2.0 * j as f64 / n as f64 - 1.0,
                    );
                    let disc = [
                        a * (1.0 - 0.5 * b * b).sqrt(),
                        b * (1.0 - 0.5 * a * a).sqrt(),
                    ];
                    nodes.push([
                        rc * (0.35 * a + 0.5 * disc[0]),
                        rc * (0.35 * b + 0.5 * disc[1]),
                    ]);
                }
            }
            let core = nodes.len();
            let across = |h: f64| (h / v.cell).ceil().max(1.0) as usize;
            let step = (v.port_radius - v.valve_radius) / v.gap_cells as f64;
            let mut radii = even(rc, v.valve_radius, across(v.valve_radius - rc));
            let valve = radii.len();
            radii.extend(even(v.valve_radius, v.port_radius, v.gap_cells));
            let port = radii.len();
            radii.extend(graded(
                v.port_radius,
                0.5 * s.bore - v.port_radius,
                step,
                v.cell,
                v.growth,
            ));
            let rings = radii.len();
            for r in &radii {
                for k in 0..v.around {
                    let t = ((r - rc) / (v.valve_radius - rc)).min(1.0);
                    let (p, q) = (nodes[edge_of_core(n, k)], at(r.max(v.valve_radius), k));
                    nodes.push([0, 1].map(|d| p[d] + t * (q[d] - p[d])));
                }
            }
            let mut quads = Vec::new();
            for j in 0..n {
                for i in 0..n {
                    let a = j * (n + 1) + i;
                    quads.push([a, a + 1, a + n + 2, a + n + 1]);
                }
            }
            let mut g = Self {
                around: v.around,
                nodes,
                quads,
                columns: Vec::new(),
                core,
                gap: [valve, port],
                rings,
                levels: Vec::new(),
                back: 0,
                inner: 0,
                layers: Layers::new(s, clearance),
            };
            for m in 0..rings {
                for k in 0..v.around {
                    let e = (k + 1) % v.around;
                    g.quads.push([
                        g.ring(m, k),
                        g.ring(m + 1, k),
                        g.ring(m + 1, e),
                        g.ring(m, e),
                    ]);
                }
            }
            g.columns = (g.quads.iter())
                .map(|q| section(q.map(|p| g.nodes[p])))
                .collect();

            // the port: the gap along the seat, a straight part, the cone
            let lean = 1.0 / v.seat_angle.to_radians().tan();
            let back = v.valve_radius - v.seat_height * lean;
            let wall = v.port_radius - v.seat_height * lean;
            let gap = |z: f64| {
                let mut r = vec![v.valve_radius - z * lean];
                r.extend(even(r[0], v.port_radius - z * lean, v.gap_cells));
                r
            };
            let passage = ((v.seat_height / (1.5 * step)).ceil() as usize).max(1);
            g.levels.push(Level {
                z: 0.0,
                radii: gap(0.0),
            });
            for z in even(0.0, v.seat_height, passage) {
                g.levels.push(Level { z, radii: gap(z) });
            }
            g.back = passage;
            let mut full = vec![v.stem_radius];
            full.extend(even(v.stem_radius, back, across(back - v.stem_radius)));
            g.inner = full.len() - 1;
            full.extend(even(back, wall, v.gap_cells));
            g.levels[passage].radii = full.clone();
            let end = v.seat_height + v.port_length;
            let first = 1.5 * step;
            for z in graded(v.seat_height, v.port_length, first, 2.0 * v.cell, v.growth) {
                g.levels.push(Level {
                    z,
                    radii: full.clone(),
                });
            }
            for z in graded(end, v.cone_length, 2.0 * v.cell, 4.0 * v.cell, v.growth) {
                let wide = (v.cone_radius - v.stem_radius) * (z - end) / v.cone_length
                    + (wall - v.stem_radius) * (end + v.cone_length - z) / v.cone_length;
                let scale = wide / (wall - v.stem_radius);
                g.levels.push(Level {
                    z,
                    radii: (full.iter())
                        .map(|r| v.stem_radius + (r - v.stem_radius) * scale)
                        .collect(),
                });
            }
            g
        }

        /// Node `k` of ring `m` in the plane of the cylinder; ring 0 is the
        /// edge of the core.
        fn ring(&self, m: usize, k: usize) -> usize {
            if m == 0 {
                edge_of_core(self.around / 4, k)
            } else {
                self.core + (m - 1) * self.around + k
            }
        }

        /// The number of layers of the port.
        fn port(&self) -> usize {
            self.levels.len() - 1
        }

        /// The first ring of the cells of layer `l` of the port.
        fn from(&self, l: usize) -> usize {
            if l < self.back { self.inner } else { 0 }
        }

        /// The radius of ring `m` on plane `l` of the port.
        fn radius(&self, l: usize, m: usize) -> f64 {
            self.levels[l].radii[if l < self.back { m - self.inner } else { m }]
        }
    }

    /// Node `k` around the edge of a core of `n` × `n` cells.
    fn edge_of_core(n: usize, k: usize) -> usize {
        let (side, i) = (k / n, k % n);
        let (a, b) = match side {
            0 => (i, 0),
            1 => (n, i),
            2 => (n - i, n),
            _ => (0, n - i),
        };
        b * (n + 1) + a
    }

    impl Chamber for Grid {
        const CASE: &'static str = "cylinder_fixed_valve";
        const AXIS: [f64; 3] = [0.0, 0.0, 1.0];
        const SLIDING: &'static [&'static str] = &["liner"];
        const FIXED: &'static [&'static str] = &["manifold", "port", "valve", "head"];
        const NOTE: &'static str = "The valve does not move and its gap is always open; its back \
                                    is flat, without the fillet to the stem.";

        fn mesh(&self, h: f64, moving: usize, _: bool) -> Result<Mesh> {
            let mut em = ElementMesh {
                face_word: "boundary faces",
                group_word: "patch",
                ..Default::default()
            };
            let layers = self.layers.keep + moving;
            for i in 0..=layers {
                let z = -self.layers.node(h, moving, i).0;
                em.points.extend(self.nodes.iter().map(|p| [p[0], p[1], z]));
            }
            let plane = |i: usize, p: usize| (i * self.nodes.len() + p) as u32;
            // the planes of the port above the head; its first plane are the
            // nodes of the cylinder in the opening
            let mut start = vec![0; self.levels.len()];
            for (l, level) in self.levels.iter().enumerate().skip(1) {
                start[l] = em.points.len();
                for r in &level.radii {
                    for k in 0..self.around {
                        let a = -0.75 * PI + TAU * k as f64 / self.around as f64;
                        em.points.push([r * a.cos(), r * a.sin(), level.z]);
                    }
                }
            }
            let up = |l: usize, m: usize, k: usize| -> u32 {
                let k = k % self.around;
                if l == 0 {
                    plane(0, self.ring(self.gap[0] + m - self.inner, k))
                } else {
                    let m = if l < self.back { m - self.inner } else { m };
                    (start[l] + m * self.around + k) as u32
                }
            };
            let zone = em.zone("fluid");
            let [manifold, port, valve, head, liner, piston] =
                ["manifold", "port", "valve", "head", "liner", "piston"].map(|n| em.boundary(n));
            let core = self.quads.len() - self.rings * self.around;
            for i in 0..layers {
                for (c, q) in self.quads.iter().enumerate() {
                    let (low, high) = (q.map(|p| plane(i + 1, p)), q.map(|p| plane(i, p)));
                    em.add_cell(
                        CellKind::Hexahedron,
                        &[
                            low[0], low[1], low[2], low[3], high[0], high[1], high[2], high[3],
                        ],
                        zone,
                    );
                    let ring = c.checked_sub(core).map(|c| c / self.around);
                    if i == 0 {
                        match ring {
                            Some(m) if (self.gap[0]..self.gap[1]).contains(&m) => {}
                            Some(m) if m >= self.gap[1] => em.add_face(&high, head),
                            _ => em.add_face(&high, valve),
                        }
                    }
                    if i + 1 == layers {
                        em.add_face(&[low[3], low[2], low[1], low[0]], piston);
                    }
                    if ring == Some(self.rings - 1) {
                        em.add_face(&[low[1], low[2], high[2], high[1]], liner);
                    }
                }
            }
            let last = self.levels[self.port()].radii.len() - 1;
            for l in 0..self.port() {
                for m in self.from(l)..last {
                    for k in 0..self.around {
                        let quad = |l: usize| {
                            [
                                up(l, m, k),
                                up(l, m + 1, k),
                                up(l, m + 1, k + 1),
                                up(l, m, k + 1),
                            ]
                        };
                        let (low, high) = (quad(l), quad(l + 1));
                        em.add_cell(
                            CellKind::Hexahedron,
                            &[
                                low[0], low[1], low[2], low[3], high[0], high[1], high[2], high[3],
                            ],
                            zone,
                        );
                        if m == self.from(l) {
                            em.add_face(&[low[0], high[0], high[3], low[3]], valve);
                        }
                        if m + 1 == last {
                            em.add_face(&[low[1], low[2], high[2], high[1]], port);
                        }
                        if l == self.back && m < self.inner {
                            em.add_face(&[low[3], low[2], low[1], low[0]], valve);
                        }
                        if l + 1 == self.port() {
                            em.add_face(&high, manifold);
                        }
                    }
                }
            }
            let built = em.into_mesh().map_err(fail)?;
            anyhow::ensure!(
                built.warnings.is_empty(),
                "the example mesh: {}",
                built.warnings.join("; ")
            );
            Ok(built.mesh)
        }

        fn weight(&self, h: f64, moving: usize, p: [f64; 3]) -> Option<f64> {
            if p[2] >= 0.0 {
                return Some(0.0);
            }
            (0..=self.layers.keep + moving)
                .map(|i| self.layers.node(h, moving, i))
                .find(|(x, _)| -x == p[2])
                .map(|(_, w)| w)
        }

        fn place(&self, h: f64, moving: usize, c: [f64; 3]) -> Option<Place> {
            if c[2] < 0.0 {
                let layer = (0..self.layers.keep + moving)
                    .find(|&i| -c[2] < self.layers.node(h, moving, i + 1).0)?;
                let off = |q: &[f64; 2]| (q[0] - c[0]).powi(2) + (q[1] - c[1]).powi(2);
                let near = (0..self.columns.len())
                    .min_by(|&a, &b| off(&self.columns[a].1).total_cmp(&off(&self.columns[b].1)))?;
                return Some((self.port() + layer, near, 0));
            }
            let l = (self.levels.partition_point(|v| v.z <= c[2])).checked_sub(1)?;
            let step = TAU / self.around as f64;
            let turn = (c[1].atan2(c[0]) + 0.75 * PI).rem_euclid(TAU);
            // (the centre of a cell is nearer to the axis than its arc)
            let r = c[0].hypot(c[1]) / (0.5 * step).cos();
            let last = self.levels[self.port()].radii.len() - 1;
            let m = (self.from(l)..last)
                .find(|&m| r < 0.5 * (self.radius(l, m + 1) + self.radius(l + 1, m + 1)))?;
            Some((l, m, (turn / step) as usize))
        }

        fn first(&self) -> usize {
            self.port() + self.layers.keep
        }

        fn edge(&self, h: f64, moving: usize, layer: usize) -> f64 {
            self.layers.node(h, moving, layer - self.port()).0
        }

        fn column(&self, a: usize, _: usize) -> (f64, [f64; 3]) {
            let (area, c) = self.columns[a];
            (area, [c[0], c[1], 0.0])
        }

        fn volume(&self, h: f64) -> f64 {
            let around = 0.5 * self.around as f64 * (TAU / self.around as f64).sin();
            let last = self.levels[self.port()].radii.len() - 1;
            let port: f64 = (0..self.port())
                .map(|l| {
                    let cone = |m: usize| {
                        let (a, b) = (self.radius(l, m), self.radius(l + 1, m));
                        (a * a + a * b + b * b) / 3.0
                    };
                    (self.levels[l + 1].z - self.levels[l].z) * (cone(last) - cone(self.from(l)))
                })
                .sum();
            around * port + h * self.columns.iter().map(|c| c.0).sum::<f64>()
        }

        fn gate(&self) -> Option<Gate> {
            None
        }
    }

    fn check(s: &ExampleSpec, v: &FixedValveSpec) -> Result<()> {
        for (name, x) in [
            ("valve_radius", v.valve_radius),
            ("port_radius", v.port_radius),
            ("seat_height", v.seat_height),
            ("port_length", v.port_length),
            ("cone_length", v.cone_length),
            ("cone_radius", v.cone_radius),
            ("stem_radius", v.stem_radius),
            ("cell", v.cell),
        ] {
            if !(x.is_finite() && x > 0.0) {
                return Err(fail(format!(
                    "fixed_valve.{name} = {x} is not a positive length"
                )));
            }
        }
        if !(20.0..=90.0).contains(&v.seat_angle) {
            return Err(fail(format!(
                "fixed_valve.seat_angle = {} must lie between 20 and 90 degrees",
                v.seat_angle
            )));
        }
        let lean = v.seat_height / v.seat_angle.to_radians().tan();
        if !(v.stem_radius < v.valve_radius - lean
            && v.valve_radius < v.port_radius
            && v.port_radius < 0.5 * s.bore
            && v.cone_radius > v.stem_radius)
        {
            return Err(fail(format!(
                "the radii of the stem ({}), the back of the valve ({}), the valve ({}), the \
                 opening ({}) and the cylinder ({}) must grow in this order, and the cone end \
                 outside the stem",
                v.stem_radius,
                v.valve_radius - lean,
                v.valve_radius,
                v.port_radius,
                0.5 * s.bore
            )));
        }
        if !v.around.is_multiple_of(4)
            || !(8..=720).contains(&v.around)
            || !(1..=100).contains(&v.gap_cells)
            || !(v.growth.is_finite() && v.growth >= 1.0)
        {
            return Err(fail(
                "fixed_valve.around must be a multiple of 4 from 8 to 720, gap_cells 1 to 100 and \
                 growth at least 1"
                    .into(),
            ));
        }
        if s.bore / v.cell > 1e3 || (v.port_length + v.cone_length) / v.cell > 1e4 {
            return Err(fail(format!(
                "fixed_valve.cell = {} is too small for this fixture",
                v.cell
            )));
        }
        let plain = ExampleSpec::default();
        if ![360.0, 720.0].contains(&s.period) || s.kind != plain.kind || s.perturb != 0.0 || s.ramp
        {
            return Err(fail(
                "`fixed_valve` needs a period of 360 or 720 degrees and hexahedra on a crank: \
                 leave kind, perturb and ramp away"
                    .into(),
            ));
        }
        Ok(())
    }

    /// Writes the bundle; `law` is the law of the piston.
    pub(crate) fn write(
        dir: &Path,
        s: &ExampleSpec,
        v: &FixedValveSpec,
        law: Law,
    ) -> Result<Vec<PathBuf>> {
        check(s, v)?;
        let grid = Grid::new(s, v, s.stroke / (s.compression_ratio - 1.0));
        let kept = grid.layers.kept;
        crate::chamber_example::write(dir, s, &grid, law, kept)
    }
}
