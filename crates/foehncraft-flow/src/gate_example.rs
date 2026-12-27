//! The example motion bundle of a chamber with a gate (tool
//! `motion.example`, key `gate`; engine stage EN4): a square chamber with a
//! piston, filled through a flat channel that a gate closes for the
//! compression. It is the shape of the compression machine of Borée, Maurel
//! & Bazile (2002), in which the jet of the channel rolls up into one large
//! tumbling vortex that the piston then compresses.
//!
//! ```text
//!     y          head (x = 0)
//!     |          +------------------+-+
//!     |          |                  |p|
//!     |          |     cylinder     |i|
//!     |          |                  |s|
//!     | manifold |                  |t|
//!     | =========:=                 |o|
//!     | channel  : (gate)           |n|
//!     | =========:=                 | |
//!     +----------+------------------+-+--- x
//! ```
//!
//! - **Blocks.** A grid of layers (x), rows (y) and slices (z). The channel
//!   ends in the head, `floor` above the lower wall and in the middle of the
//!   depth; the rows get coarser away from it.
//! - **The gate** has no body: it is the plane x = −`stub`, on which the
//!   mesh is cut between `closes` and `opens` (the seal `gate`, format 0.4).
//!   A real gate slides across within some tens of degrees around the
//!   bottom dead centre, where the piston hardly moves; here it is there or
//!   not there.
//! - **Layer events.** The keys `layers`, `keep` and `overlap` of the
//!   example mean what they mean for the box-shaped chamber
//!   ([`crate::bundle_example`]). Without `layers` the chamber keeps its
//!   `cells[0]` layers and the only events are those of the gate.

use serde::{Deserialize, Serialize};

/// `gate` of the example: the channel and its gate (lengths in m, angles in
/// degrees).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct GateSpec {
    /// Height of the channel.
    pub channel_height: f64,
    /// Width of the channel, in the middle of the depth of the chamber.
    pub channel_width: f64,
    /// Length of the channel, from the inlet to the head.
    pub channel_length: f64,
    /// Distance of the channel from the lower wall of the chamber.
    pub floor: f64,
    /// Distance of the gate from the head.
    pub stub: f64,
    /// The angle at which the gate closes.
    pub closes: f64,
    /// The angle at which it opens.
    pub opens: f64,
    /// Rows of cells over the height of the channel.
    pub channel_rows: usize,
    /// Largest size of the cells across the axis.
    pub cell: f64,
    /// Largest ratio of the heights of two neighbouring rows of cells.
    pub growth: f64,
}

impl Default for GateSpec {
    fn default() -> Self {
        Self {
            channel_height: 0.01,
            channel_width: 0.096,
            channel_length: 0.3,
            floor: 0.004,
            stub: 0.0035,
            closes: 180.0,
            opens: 540.0,
            channel_rows: 3,
            cell: 0.005,
            growth: 1.2,
        }
    }
}

#[cfg(feature = "hdf5")]
pub(crate) use writer::write;

#[cfg(feature = "hdf5")]
mod writer {
    use super::GateSpec;
    use crate::bundle::Law;
    use crate::bundle_example::ExampleSpec;
    use crate::chamber_example::{Chamber, Gate, Layers, Place, even, fail, graded};
    use anyhow::Result;
    use foehncraft_mesh::Mesh;
    use foehncraft_mesh::format::{CellKind, ElementMesh};
    use std::collections::{BTreeMap, HashMap};
    use std::path::{Path, PathBuf};

    /// What does not change between the epochs.
    struct Grid {
        /// The nodes of the channel up to the head, the gate among them.
        channel: Vec<f64>,
        gate: usize,
        y: Vec<f64>,
        z: Vec<f64>,
        /// First and last node of the channel's rows and slices.
        rows: [usize; 2],
        slices: [usize; 2],
        layers: Layers,
        gate_angles: [f64; 2],
    }

    impl Grid {
        fn new(s: &ExampleSpec, g: &GateSpec, clearance: f64) -> Self {
            let across = |h: f64| (h / g.cell).ceil().max(1.0) as usize;
            // the channel from the inlet: long cells that get shorter
            // towards the gate, then the stub
            let mut channel: Vec<f64> = graded(
                g.stub,
                g.channel_length - g.stub,
                g.stub.min(g.cell),
                2.0 * g.cell,
                g.growth,
            )
            .iter()
            .rev()
            .map(|x| -x)
            .collect();
            channel.push(-g.stub);
            let gate = channel.len() - 1;
            channel.extend(even(-g.stub, 0.0, 1));
            let row = g.channel_height / g.channel_rows as f64;
            let mut y = vec![0.0];
            y.extend(even(
                0.0,
                g.floor,
                (g.floor / row).round().max(1.0) as usize,
            ));
            let r0 = y.len() - 1;
            let top = g.floor + g.channel_height;
            y.extend(even(g.floor, top, g.channel_rows));
            let r1 = y.len() - 1;
            y.extend(graded(top, s.bore - top, row, g.cell, g.growth));
            let side = 0.5 * (s.bore - g.channel_width);
            let mut z = vec![0.0];
            if side > 0.0 {
                z.extend(even(0.0, side, across(side)));
            }
            let s0 = z.len() - 1;
            z.extend(even(side, s.bore - side, across(g.channel_width)));
            let s1 = z.len() - 1;
            if side > 0.0 {
                z.extend(even(s.bore - side, s.bore, across(side)));
            }
            Self {
                channel,
                gate,
                y,
                z,
                rows: [r0, r1],
                slices: [s0, s1],
                layers: Layers::new(s, clearance),
                gate_angles: [g.closes, g.opens],
            }
        }

        /// All nodes along the axis with their weights.
        fn x(&self, h: f64, moving: usize) -> (Vec<f64>, Vec<f64>) {
            let mut x = self.channel.clone();
            let mut w = vec![0.0; x.len()];
            for i in 1..=self.layers.keep + moving {
                let (a, b) = self.layers.node(h, moving, i);
                x.push(a);
                w.push(b);
            }
            (x, w)
        }

        /// The number of cell layers of the channel.
        fn head(&self) -> usize {
            self.channel.len() - 1
        }

        fn gas(&self, (i, j, k): Place) -> bool {
            i >= self.head()
                || ((self.rows[0]..self.rows[1]).contains(&j)
                    && (self.slices[0]..self.slices[1]).contains(&k))
        }

        fn cut_mesh(&self, x: &[f64], closed: bool) -> Result<Mesh> {
            let (nx, ny, nz) = (x.len(), self.y.len(), self.z.len());
            let mut em = ElementMesh {
                face_word: "boundary faces",
                group_word: "patch",
                ..Default::default()
            };
            for &a in x {
                for &b in &self.y {
                    for &c in &self.z {
                        em.points.push([a, b, c]);
                    }
                }
            }
            let id = |i: usize, j: usize, k: usize| i * ny * nz + j * nz + k;
            // the second nodes of the cut, for the cells of the stub
            let mut twin = HashMap::new();
            if closed {
                for j in self.rows[0]..=self.rows[1] {
                    for k in self.slices[0]..=self.slices[1] {
                        twin.insert((j, k), em.points.len());
                        em.points.push([x[self.gate], self.y[j], self.z[k]]);
                    }
                }
            }
            let zone = em.zone("fluid");
            let patch: BTreeMap<&str, u32> = [
                "manifold",
                "channel_wall",
                "head",
                "liner",
                "piston",
                "gate_channel",
                "gate_cylinder",
            ]
            .into_iter()
            .map(|n| (n, em.boundary(n)))
            .collect();
            // the corners (x, y, z) of the six sides of a cell
            const SIDES: [[[usize; 3]; 4]; 6] = [
                [[0, 0, 0], [0, 0, 1], [0, 1, 1], [0, 1, 0]],
                [[1, 0, 0], [1, 1, 0], [1, 1, 1], [1, 0, 1]],
                [[0, 0, 0], [1, 0, 0], [1, 0, 1], [0, 0, 1]],
                [[0, 1, 0], [0, 1, 1], [1, 1, 1], [1, 1, 0]],
                [[0, 0, 0], [0, 1, 0], [1, 1, 0], [1, 0, 0]],
                [[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
            ];
            for i in 0..nx - 1 {
                for j in 0..ny - 1 {
                    for k in (0..nz - 1).filter(|&k| self.gas((i, j, k))) {
                        let n = |[a, b, c]: [usize; 3]| -> u32 {
                            let (i1, j1, k1) = (i + a, j + b, k + c);
                            let own = (i1 == self.gate && i == self.gate)
                                .then(|| twin.get(&(j1, k1)))
                                .flatten();
                            own.map_or(id(i1, j1, k1), |t| *t) as u32
                        };
                        em.add_cell(
                            CellKind::Hexahedron,
                            &[
                                n([0, 0, 0]),
                                n([1, 0, 0]),
                                n([1, 1, 0]),
                                n([0, 1, 0]),
                                n([0, 0, 1]),
                                n([1, 0, 1]),
                                n([1, 1, 1]),
                                n([0, 1, 1]),
                            ],
                            zone,
                        );
                        for (side, corners) in SIDES.iter().enumerate() {
                            let (d, up) = (side / 2, side % 2 == 1);
                            let mut q = [i, j, k];
                            let last = [nx - 2, ny - 2, nz - 2][d];
                            let there = if up {
                                q[d] += 1;
                                q[d] <= last
                            } else {
                                let inner = q[d] > 0;
                                q[d] = q[d].saturating_sub(1);
                                inner
                            } && self.gas((q[0], q[1], q[2]));
                            let cut = closed && d == 0 && i + usize::from(up) == self.gate;
                            if there && !cut {
                                continue;
                            }
                            let name = match (cut, d) {
                                (true, _) if up => "gate_channel",
                                (true, _) => "gate_cylinder",
                                (_, 0) if up => "piston",
                                (_, 0) if i == 0 => "manifold",
                                (_, 0) => "head",
                                _ if i < self.head() => "channel_wall",
                                _ => "liner",
                            };
                            em.add_face(&corners.map(&n), patch[name]);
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
    }

    impl Chamber for Grid {
        const CASE: &'static str = "square_chamber_gate";
        const AXIS: [f64; 3] = [-1.0, 0.0, 0.0];
        const SLIDING: &'static [&'static str] = &["liner"];
        const FIXED: &'static [&'static str] = &["manifold", "channel_wall", "head"];
        const NOTE: &'static str = "The gate has no thickness and no motion: it is there from \
                                    the closing to the opening angle.";

        fn mesh(&self, h: f64, moving: usize, closed: bool) -> Result<Mesh> {
            self.cut_mesh(&self.x(h, moving).0, closed)
        }

        fn weight(&self, h: f64, moving: usize, p: [f64; 3]) -> Option<f64> {
            let (x, w) = self.x(h, moving);
            x.iter().position(|&a| a == p[0]).map(|i| w[i])
        }

        fn place(&self, h: f64, moving: usize, c: [f64; 3]) -> Option<Place> {
            let of = |v: &[f64], a: f64| v.partition_point(|&b| b <= a).checked_sub(1);
            let x = self.x(h, moving).0;
            Some((of(&x, c[0])?, of(&self.y, c[1])?, of(&self.z, c[2])?))
        }

        fn first(&self) -> usize {
            self.head() + self.layers.keep
        }

        fn edge(&self, h: f64, moving: usize, layer: usize) -> f64 {
            self.layers.node(h, moving, layer - self.head()).0
        }

        fn column(&self, j: usize, k: usize) -> (f64, [f64; 3]) {
            let (y, z) = (&self.y, &self.z);
            (
                (y[j + 1] - y[j]) * (z[k + 1] - z[k]),
                [0.0, 0.5 * (y[j] + y[j + 1]), 0.5 * (z[k] + z[k + 1])],
            )
        }

        fn volume(&self, h: f64) -> f64 {
            let of = |v: &[f64], [a, b]: [usize; 2]| v[b] - v[a];
            let (y, z) = (&self.y, &self.z);
            y[y.len() - 1] * z[z.len() - 1] * h
                - of(y, self.rows) * of(z, self.slices) * self.channel[0]
        }

        fn gate(&self) -> Option<Gate> {
            Some(Gate {
                name: "gate",
                patches: ["gate_channel", "gate_cylinder"],
                regions: [("channel", "manifold"), ("cylinder", "piston")],
                closes: self.gate_angles[0],
                opens: self.gate_angles[1],
            })
        }
    }

    fn check(s: &ExampleSpec, g: &GateSpec) -> Result<()> {
        for (name, x) in [
            ("channel_height", g.channel_height),
            ("channel_width", g.channel_width),
            ("channel_length", g.channel_length),
            ("floor", g.floor),
            ("stub", g.stub),
            ("cell", g.cell),
        ] {
            if !(x.is_finite() && x > 0.0) {
                return Err(fail(format!("gate.{name} = {x} is not a positive length")));
            }
        }
        if g.floor + g.channel_height + g.cell > s.bore || g.channel_width > s.bore {
            return Err(fail(format!(
                "the channel ({} m high, {} m above the lower wall, {} m wide) does not fit into \
                 the head of a chamber of {} m × {} m",
                g.channel_height, g.floor, g.channel_width, s.bore, s.bore
            )));
        }
        if g.stub + g.cell > g.channel_length {
            return Err(fail(format!(
                "gate.stub = {} leaves no channel of the length {} m in front of the gate",
                g.stub, g.channel_length
            )));
        }
        if g.channel_rows == 0 || !(g.growth.is_finite() && g.growth >= 1.0) {
            return Err(fail(
                "gate.channel_rows must be 1 or more and gate.growth at least 1".into(),
            ));
        }
        if s.bore / g.cell > 1e3 || g.channel_length / g.cell > 1e4 {
            return Err(fail(format!(
                "gate.cell = {} is too small for this fixture",
                g.cell
            )));
        }
        let plain = ExampleSpec::default();
        if s.period != 720.0 || s.kind != plain.kind || s.perturb != 0.0 || s.ramp {
            return Err(fail(
                "`gate` needs the period of 720 degrees and hexahedra on a crank: leave kind, \
                 perturb and ramp away"
                    .into(),
            ));
        }
        Ok(())
    }

    /// Writes the bundle; `law` is the law of the piston.
    pub(crate) fn write(
        dir: &Path,
        s: &ExampleSpec,
        g: &GateSpec,
        law: Law,
    ) -> Result<Vec<PathBuf>> {
        check(s, g)?;
        let grid = Grid::new(s, g, s.stroke / (s.compression_ratio - 1.0));
        let kept = grid.layers.kept;
        crate::chamber_example::write(dir, s, &grid, law, kept)
    }
}
