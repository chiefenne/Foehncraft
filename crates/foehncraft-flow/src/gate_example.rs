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
    use crate::bundle::{
        Body, Certificate, Epoch, EpochCertificate, Event, Expected, ExpectedSeries, FORMAT,
        FileEntry, INDEX, Index, Law, LawCheck, Limits, Motion, Parameter, Region, Seal,
    };
    use crate::bundle_example::{CERTIFICATE_STEP, ExampleSpec, layers::write_transfer};
    use crate::motion_device::{self, Layout, Setup};
    use anyhow::{Context as _, Result};
    use foehncraft_core::exact::ExactSumIter as _;
    use foehncraft_mesh::Mesh;
    use foehncraft_mesh::format::{CellKind, ElementMesh};
    use foehncraft_mesh::vtkhdf::{Attr, NodeField, write_blocks_with_nodes};
    use std::collections::{BTreeMap, HashMap};
    use std::path::{Path, PathBuf};

    /// The format version with seals and regions.
    const VERSION: &str = "0.4";
    const AXIS: [f64; 3] = [-1.0, 0.0, 0.0];

    fn fail(msg: String) -> anyhow::Error {
        crate::diag::err(crate::diag::Diagnostic::new(
            crate::diag::MOTION_BUNDLE_FORMAT,
            format!("motion.example: {msg}"),
        ))
    }

    /// An epoch: its number of moving layers, its range and its gate.
    struct Part {
        moving: usize,
        start: f64,
        end: f64,
        closed: bool,
    }

    /// Layer, row and slice of a cell.
    type Place = (usize, usize, usize);

    /// The mesh of an epoch as a reader gets it.
    struct Stored {
        mesh: Mesh,
        weights: Vec<f64>,
        place: Vec<Place>,
        moving: usize,
    }

    /// The rows from `from` over the length `h`, starting with the size
    /// `first` and growing to at most `cell`.
    fn graded(from: f64, h: f64, first: f64, cell: f64, growth: f64) -> Vec<f64> {
        let (mut sizes, mut sum, mut d) = (Vec::new(), 0.0, first);
        while sum < h - 0.5 * d {
            sizes.push(d);
            sum += d;
            d = (d * growth).min(cell);
        }
        let n = sizes.len();
        let mut x = from;
        (sizes.iter().enumerate())
            .map(|(i, d)| {
                x += d * h / sum;
                if i + 1 == n { from + h } else { x }
            })
            .collect()
    }

    fn even(from: f64, to: f64, n: usize) -> Vec<f64> {
        (1..=n)
            .map(|k| {
                if k == n {
                    to
                } else {
                    from + (to - from) * k as f64 / n as f64
                }
            })
            .collect()
    }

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
        /// The layers next to the head that stay, and their length.
        keep: usize,
        kept: f64,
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
                keep: s.keep,
                kept: if s.keep > 0 { 0.5 * clearance } else { 0.0 },
            }
        }

        /// The place of node `i` of the chamber's layers and its weight, at
        /// the height `h` with `moving` layers below the kept ones.
        fn node(&self, h: f64, moving: usize, i: usize) -> (f64, f64) {
            if i <= self.keep && self.keep > 0 {
                (self.kept * i as f64 / self.keep as f64, 0.0)
            } else {
                let t = (i - self.keep) as f64 / moving as f64;
                (
                    if i == self.keep + moving {
                        h
                    } else {
                        self.kept + (h - self.kept) * t
                    },
                    t,
                )
            }
        }

        /// All nodes along the axis with their weights.
        fn x(&self, h: f64, moving: usize) -> (Vec<f64>, Vec<f64>) {
            let mut x = self.channel.clone();
            let mut w = vec![0.0; x.len()];
            for i in 1..=self.keep + moving {
                let (a, b) = self.node(h, moving, i);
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

        fn mesh(&self, x: &[f64], closed: bool) -> Result<Mesh> {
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

        /// The place of the cell with the centre `c`.
        fn place(&self, x: &[f64], c: [f64; 3]) -> Place {
            let of = |v: &[f64], a: f64| v.partition_point(|&b| b <= a).saturating_sub(1);
            (of(x, c[0]), of(&self.y, c[1]), of(&self.z, c[2]))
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

    /// The epochs over the cycle: the bands of the layers and the gate.
    fn parts(
        s: &ExampleSpec,
        g: &GateSpec,
        edges: &[f64],
        bands: &[usize],
        overlap: f64,
    ) -> Result<Vec<Part>> {
        let milli = |x: f64| (1e3 * x).round() / 1e3;
        let mut cuts = vec![0.0, g.closes, g.opens, s.period];
        for base in [0.0, 360.0] {
            for a in edges {
                cuts.push(milli(base + a));
                cuts.push(milli(base + 360.0 - a));
            }
        }
        cuts.sort_by(f64::total_cmp);
        if !(g.closes >= 0.0 && g.closes < g.opens && g.opens <= s.period)
            || cuts.windows(2).any(|w| w[1] - w[0] < 2.0 * overlap)
        {
            return Err(fail(format!(
                "the gate closes at {} and opens at {} degrees, the layers change at {:?}: every \
                 two changes need {} degrees between them, in the order of the cycle",
                g.closes,
                g.opens,
                edges,
                2.0 * overlap
            )));
        }
        Ok(cuts
            .windows(2)
            .map(|w| {
                let mid = (0.5 * (w[0] + w[1])).rem_euclid(360.0);
                let from_top = mid.min(360.0 - mid);
                Part {
                    moving: bands[edges.iter().filter(|a| **a < from_top).count()],
                    start: w[0],
                    end: w[1],
                    closed: w[0] >= g.closes && w[1] <= g.opens,
                }
            })
            .collect())
    }

    /// Writes the bundle; `law` is the law of the piston.
    pub(crate) fn write(
        dir: &Path,
        s: &ExampleSpec,
        g: &GateSpec,
        law: Law,
    ) -> Result<Vec<PathBuf>> {
        check(s, g)?;
        let motion = Motion::new(&law, s.period, "piston")?;
        let clearance = s.stroke / (s.compression_ratio - 1.0);
        let height = |theta: f64| clearance - motion.s(theta);
        let grid = Grid::new(s, g, clearance);
        let overlap = s.overlap.unwrap_or(2.0);
        let bands = if s.layers.is_empty() {
            vec![s.cells[0]]
        } else {
            s.layers.clone()
        };
        let edges = if bands.len() > 1 {
            crate::bundle_example::layers::band_edges(
                &motion, clearance, grid.kept, &bands, overlap,
            )?
        } else {
            Vec::new()
        };
        if bands.contains(&0) || !(overlap > 0.0 && overlap.is_finite()) {
            return Err(fail(
                "the chamber needs one moving layer or more, and `overlap` a positive angle".into(),
            ));
        }
        let parts = parts(s, g, &edges, &bands, overlap)?;
        std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
        let (mut files, mut paths) = (Vec::new(), Vec::new());
        let mut stored: Vec<Stored> = Vec::new();
        let mut certs = Vec::new();
        for (k, part) in parts.iter().enumerate() {
            let (x, w) = grid.x(height(part.start), part.moving);
            let mesh = grid.mesh(&x, part.closed)?;
            let weight = (mesh.points.iter())
                .map(|p| {
                    (x.iter().position(|&a| a == p[0]))
                        .map(|i| w[i])
                        .context("a node of the example between its layers")
                })
                .collect::<Result<Vec<_>>>()?;
            let name = format!("epoch_{k:03}.vtkhdf");
            let path = dir.join(&name);
            write_blocks_with_nodes(
                &path,
                &mesh,
                &[],
                &[],
                &[NodeField {
                    name: "weight_piston",
                    values: &weight,
                }],
                &[
                    ("koflcraft_motion_format", Attr::Str(FORMAT)),
                    ("koflcraft_motion_format_version", Attr::Str(VERSION)),
                    ("koflcraft_motion_epoch", Attr::Str(&k.to_string())),
                ],
                foehncraft_mesh::vtkhdf::BLOCK_CELLS,
            )?;
            // the mesh as a reader gets it
            let (file, w) = foehncraft_mesh::format::vtkhdf::read_with_point_fields(
                &path,
                &foehncraft_mesh::format::ReadOptions::default(),
                &["weight_piston"],
            )
            .map_err(fail)?;
            let read = file.mesh;
            let place = (0..read.n_cells)
                .map(|c| {
                    let nodes = read.cell_nodes(c);
                    let mut m = [0.0; 3];
                    for &p in &nodes {
                        for (d, v) in m.iter_mut().enumerate() {
                            *v += read.points[p as usize][d] / nodes.len() as f64;
                        }
                    }
                    grid.place(&x, m)
                })
                .collect();
            let st = Stored {
                mesh: read,
                weights: w.into_iter().next().context("the weights")?,
                place,
                moving: part.moving,
            };
            certs.push(certify(k, part, &st, &motion, overlap)?);
            stored.push(st);
            files.push(name);
            paths.push(path);
        }

        let mut events = Vec::new();
        for (k, part) in parts.iter().enumerate() {
            let to = (k + 1) % parts.len();
            let name = format!("transfer_{k:03}.h5");
            let path = dir.join(&name);
            let h = height(part.end);
            let counts = transfer(
                &path,
                &grid,
                (k, to),
                (&stored[k], &stored[to]),
                h,
                part.end,
            )?;
            let (shut, open) = (
                !part.closed && parts[to].closed,
                part.closed && !parts[to].closed,
            );
            let seal = |yes: bool| {
                if yes {
                    vec!["gate".to_string()]
                } else {
                    Vec::new()
                }
            };
            let pair = |yes: bool| {
                if yes {
                    vec![["channel".to_string(), "cylinder".to_string()]]
                } else {
                    Vec::new()
                }
            };
            events.push(Event {
                index: k,
                theta: part.end,
                from: k,
                to,
                kind: "layers".into(),
                transfer: Some(name.clone().into()),
                seals_opened: seal(open),
                seals_closed: seal(shut),
                regions_joined: pair(open),
                regions_split: pair(shut),
                extra: BTreeMap::from([("cells".to_string(), counts)]),
            });
            files.push(name);
            paths.push(path);
        }

        let channel = g.channel_height * g.channel_width * g.channel_length;
        let volume = |theta: f64| s.bore * s.bore * height(theta) + channel;
        let expected: Vec<f64> = (0..24)
            .map(|i| 7.0 + i as f64 * s.period / 24.0)
            .filter(|t| *t < s.period)
            .collect();
        let epoch_of = |t: f64| (parts.iter().position(|p| t < p.end)).unwrap_or(parts.len() - 1);
        let angles: Vec<f64> = (0..13).map(|i| i as f64 * s.period / 13.0).collect();
        let names = |v: &[&str]| v.iter().map(|p| p.to_string()).collect::<Vec<_>>();
        let mut entries = Vec::new();
        for name in &files {
            let (_, blake3, _) = crate::engine::file_hash(&dir.join(name))?;
            entries.push(FileEntry {
                path: name.into(),
                blake3: blake3.ok_or_else(|| {
                    fail(
                        "this build has no BLAKE3 (feature `blake3`): the digests of a bundle \
                         cannot be written"
                            .into(),
                    )
                })?,
            });
        }
        let index = Index {
            format: FORMAT.into(),
            format_version: VERSION.into(),
            generator: serde_json::json!({
                "program": "foehncraft",
                "version": env!("CARGO_PKG_VERSION"),
                "tool": "motion.example",
                "case": "square_chamber_gate",
                "config": s,
            }),
            parameter: Parameter {
                name: "crank_angle".into(),
                unit: "deg".into(),
                period: s.period,
            },
            bodies: vec![Body {
                name: "piston".into(),
                patches: vec!["piston".into()],
                sliding_patches: Vec::new(),
                axis: AXIS,
                motion: law,
                check: LawCheck {
                    s: angles.iter().map(|&t| motion.s(t)).collect(),
                    theta: angles,
                },
                extra: BTreeMap::new(),
            }],
            sliding_patches: names(&["liner"]),
            fixed_patches: names(&["manifold", "channel_wall", "head"]),
            seals: vec![Seal {
                name: "gate".into(),
                body: None,
                patches: names(&["gate_channel", "gate_cylinder"]),
            }],
            regions: [("channel", "manifold"), ("cylinder", "piston")]
                .map(|(name, patch)| Region {
                    name: name.into(),
                    patch: patch.into(),
                })
                .into(),
            epochs: (parts.iter().zip(&stored).enumerate())
                .map(|(k, (p, st))| Epoch {
                    index: k,
                    mesh: format!("epoch_{k:03}.vtkhdf").into(),
                    rest: p.start,
                    start: p.start,
                    end: p.end,
                    valid_from: p.start - overlap,
                    valid_to: p.end,
                    cells: Some(st.mesh.n_cells as u64),
                    points: Some(st.mesh.n_points() as u64),
                    weights: BTreeMap::from([("piston".to_string(), "weight_piston".to_string())]),
                    closed_seals: if p.closed {
                        vec!["gate".into()]
                    } else {
                        Vec::new()
                    },
                    extra: BTreeMap::new(),
                })
                .collect(),
            events,
            certificate: Some(Certificate {
                limits: Limits {
                    min_volume_ratio: Some(0.5 / s.compression_ratio),
                    max_non_orthogonality_deg: Some(80.0),
                    max_aspect_ratio: Some(1000.0),
                    closure: Some(crate::handover::CLOSURE_LIMIT),
                    ..Default::default()
                },
                epochs: certs,
            }),
            expected: Expected {
                domain_volume: Some(ExpectedSeries {
                    epoch: expected.iter().map(|&t| epoch_of(t)).collect(),
                    value: expected.iter().map(|&t| volume(t)).collect(),
                    theta: expected,
                    tolerance: None,
                }),
                extra: BTreeMap::new(),
            },
            files: entries,
            limitations: vec![
                "A fixture written by the solver's motion.example, not by the mesher: no \
                 mesh-evidence.json, no min_clearance and no max_boundary_deviation."
                    .into(),
                "The gate has no thickness and no motion: it is there from the closing to the \
                 opening angle."
                    .into(),
            ],
            extra: BTreeMap::new(),
        };
        let index_path = dir.join(INDEX);
        std::fs::write(&index_path, serde_json::to_string_pretty(&index)? + "\n")
            .with_context(|| format!("writing {}", index_path.display()))?;
        let bundle = crate::bundle::Bundle::open(dir).with_context(|| {
            format!("the example in {} does not keep its limits", dir.display())
        })?;
        for e in 0..bundle.index.events.len() {
            bundle.read_transfer(e)?;
        }
        let mut out = vec![index_path];
        out.extend(paths);
        Ok(out)
    }

    /// The certificate rows of an epoch from the mesh as it was written.
    fn certify(
        k: usize,
        part: &Part,
        st: &Stored,
        motion: &Motion,
        overlap: f64,
    ) -> Result<EpochCertificate> {
        let layout = Layout::of(&st.mesh);
        let rest_points = motion_device::soa_of(&st.mesh.points);
        let mut dev = motion_device::create(
            "cpu",
            &Setup {
                layout: &layout,
                rest: &rest_points,
                weights: &st.weights,
                bodies: 1,
            },
            Path::new(""),
        )?;
        let disp = |theta: f64| {
            let d = motion.s(theta) - motion.s(part.start);
            [AXIS.map(|a| a * d)]
        };
        let v_rest = dev.advance(&disp(part.start), false)?.cell_volume;
        let mut angles = vec![part.start - overlap, part.start];
        let mut a = (part.start / CERTIFICATE_STEP).floor() * CERTIFICATE_STEP + CERTIFICATE_STEP;
        while a < part.end - 1e-9 {
            angles.push(a);
            a += CERTIFICATE_STEP;
        }
        angles.push(part.end);
        let mut cert = EpochCertificate {
            index: k,
            ..Default::default()
        };
        for theta in angles {
            let m = dev.advance(&disp(theta), false)?;
            let (deg, aspect) = crate::replay::quality(&st.mesh, &m);
            cert.theta.push(theta);
            cert.domain_volume
                .push(m.cell_volume.iter().copied().exact_sum());
            cert.min_volume_ratio.push(
                (m.cell_volume.iter().zip(&v_rest))
                    .map(|(v, r)| v / r)
                    .fold(f64::INFINITY, f64::min),
            );
            cert.max_non_orthogonality_deg.push(deg);
            cert.max_aspect_ratio.push(aspect);
        }
        Ok(cert)
    }

    /// Writes the transfer file of an event at the chamber height `h`: the
    /// common parts of the layers of a column.
    fn transfer(
        path: &Path,
        grid: &Grid,
        (from, to): (usize, usize),
        (a, b): (&Stored, &Stored),
        h: f64,
        theta: f64,
    ) -> Result<serde_json::Value> {
        let of_a: HashMap<Place, u64> = (a.place.iter().enumerate())
            .map(|(c, &p)| (p, a.mesh.cell_id[c]))
            .collect();
        let first = grid.head() + grid.keep;
        let same = a.moving == b.moving;
        let mut by_id: Vec<usize> = (0..b.mesh.n_cells).collect();
        by_id.sort_by_key(|&c| b.mesh.cell_id[c]);
        let mut identity = vec![-1_i64; b.mesh.n_cells];
        let (mut rows, mut offsets, mut columns) = (Vec::new(), vec![0_i64], Vec::new());
        let (mut volumes, mut centroids) = (Vec::new(), Vec::new());
        let edge = |moving: usize, layer: usize| grid.node(h, moving, layer - grid.head()).0;
        for &c in &by_id {
            let id = b.mesh.cell_id[c] as usize;
            let (i, j, k) = b.place[c];
            let old = |i: usize| {
                (of_a.get(&(i, j, k)).map(|&c| c as i64)).context("a cell without its old one")
            };
            if i < first || same {
                identity[id] = old(i)?;
                continue;
            }
            rows.push(id as i64);
            let area = (grid.y[j + 1] - grid.y[j]) * (grid.z[k + 1] - grid.z[k]);
            let (lo, hi) = (edge(b.moving, i), edge(b.moving, i + 1));
            for l in first..first + a.moving {
                let (x0, x1) = (edge(a.moving, l).max(lo), edge(a.moving, l + 1).min(hi));
                if x1 - x0 > 1e-12 * (hi - lo) {
                    columns.push(old(l)?);
                    volumes.push(area * (x1 - x0));
                    centroids.push([
                        0.5 * (x0 + x1),
                        0.5 * (grid.y[j] + grid.y[j + 1]),
                        0.5 * (grid.z[k] + grid.z[k + 1]),
                    ]);
                }
            }
            offsets.push(columns.len() as i64);
        }
        write_transfer(
            path,
            crate::bundle::transfer_version(VERSION),
            (from, to),
            (a.mesh.n_cells, b.mesh.n_cells),
            theta,
            &identity,
            &rows,
            &offsets,
            &columns,
            &volumes,
            &centroids,
        )?;
        Ok(serde_json::json!({
            "identity": b.mesh.n_cells - rows.len(),
            "rows": rows.len(),
            "pairs": columns.len(),
        }))
    }
}
