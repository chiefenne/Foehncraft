//! The example motion bundle with a valve that closes (tool
//! `motion.example`, key `valve`; engine stage EN2): the fixture of the
//! seals and regions of format 0.4 and the mesh of the gallery example.
//!
//! A flat engine, one slab of cells deep: a chamber of width `bore`
//! between the side walls, a piston on a crank below it and a head above
//! it. A port ends in the head beside the middle; a plate valve below the
//! head covers the opening and moves up and down.
//!
//! ```text
//!              |manifold|
//!              |  port  |                 z = 0: the head and the seat
//!   ---head----+        +----head------
//!   |        s ..gap.... s            |   the gap: height = lift
//!   |        [== valve ==]            |
//!   |                                 |   s: the seal lines, half way
//!   |           cylinder              |      along the seat
//!   |============ piston =============|
//! ```
//!
//! - **Blocks.** The mesh is a grid of columns (x) and layers (z) with the
//!   plate left out: the port, the gap layers, the layers beside the plate
//!   and the layers between the plate and the piston. The nodes of a layer
//!   have one weight each: 0 at the head, 1 for the valve from the top to
//!   the bottom of the plate, then linear to the piston.
//! - **Two epochs.** The valve is open from `opens` to `closes` and rests
//!   at the lift `lift_min` between them. In the closed epoch the faces of
//!   the gap layers on the two seal lines are cut: the nodes there are
//!   doubled, and the two sides are the wall patches `seat_port` and
//!   `seat_cylinder` of the seal `seat`. Every cell is the same cell in
//!   both epochs, so the transfer files hold identity cells only.
//! - **One valve for everything.** The valve is open around the top dead
//!   centre of the gas exchange and closed for the compression and the
//!   expansion: the chamber breathes in and out through the same port,
//!   and its pressure is back near the ambient when the valve opens.
//! - **A channel** (`channel`). The same mesh without a piston: the lower
//!   end is an outlet, and the valve stops and starts a through-flow.

use serde::{Deserialize, Serialize};

/// `valve` of the example: the plate valve and its port (lengths in m,
/// angles in degrees).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct ValveSpec {
    /// Width of the port opening.
    pub opening: f64,
    /// Place of the middle of the opening from the middle of the chamber.
    pub offset: f64,
    /// Width of the seat on each side of the opening; the plate covers the
    /// opening and both seats.
    pub seat: f64,
    /// Thickness of the plate.
    pub thickness: f64,
    /// Length of the port above the head.
    pub port: f64,
    /// Largest lift.
    pub lift: f64,
    /// The lift at which the closed valve rests: the height of the gap that
    /// stays in the mesh.
    pub lift_min: f64,
    /// Distance between the plate at its largest lift and the piston at top
    /// dead centre.
    pub squish: f64,
    /// Depth of the slab.
    pub depth: f64,
    /// The angle at which the valve closes.
    pub closes: f64,
    /// The angle at which it opens.
    pub opens: f64,
    /// Target size of the cells.
    pub cell: f64,
    /// Cell layers in the gap.
    pub gap_cells: usize,
    /// Cell layers between the plate and the piston.
    pub chamber_cells: usize,
    /// A channel in place of the engine: no piston, the lower end (one
    /// stroke below the piston's place at top dead centre) is the fixed
    /// patch `outlet`, and the volume of the domain does not change. The
    /// valve then stops a flow from `manifold` to `outlet`.
    pub channel: bool,
    /// The seal closes: without it the valve only rests at `lift_min` and
    /// the gap leaks (one epoch; the comparison case).
    pub seals: bool,
}

impl Default for ValveSpec {
    fn default() -> Self {
        Self {
            opening: 0.03,
            offset: -0.012,
            seat: 0.004,
            thickness: 0.004,
            port: 0.04,
            lift: 0.008,
            lift_min: 0.0005,
            squish: 0.004,
            depth: 0.01,
            closes: 200.0,
            opens: 540.0,
            cell: 0.002,
            gap_cells: 3,
            chamber_cells: 24,
            channel: false,
            seals: true,
        }
    }
}

#[cfg(feature = "hdf5")]
pub(crate) use writer::write;

#[cfg(feature = "hdf5")]
mod writer {
    use super::ValveSpec;
    use crate::bundle::{
        Body, Certificate, Epoch, EpochCertificate, Event, Expected, ExpectedSeries, FORMAT,
        FileEntry, INDEX, Index, Interpolation, Law, LawCheck, Limits, Motion, Parameter, Region,
        Seal,
    };
    use crate::bundle_example::{CERTIFICATE_STEP, ExampleSpec, layers::write_transfer};
    use crate::motion_device::{self, Layout, Setup};
    use anyhow::{Context as _, Result};
    use foehncraft_core::exact::ExactSumIter as _;
    use foehncraft_mesh::Mesh;
    use foehncraft_mesh::format::{CellKind, ElementMesh};
    use foehncraft_mesh::vtkhdf::{Attr, NodeField, write_blocks_with_nodes};
    use std::collections::BTreeMap;
    use std::path::{Path, PathBuf};

    /// The format version with seals and regions.
    const VERSION: &str = "0.4";
    /// The range before its start an epoch is certified for (degrees).
    const OVERLAP: f64 = 2.0;
    /// Knots of the lift between opening and closing.
    const KNOTS: usize = 19;

    fn fail(msg: String) -> anyhow::Error {
        crate::diag::err(crate::diag::Diagnostic::new(
            crate::diag::MOTION_BUNDLE_FORMAT,
            format!("motion.example: {msg}"),
        ))
    }

    /// The grid of the slab at the angle an epoch is stored at.
    struct Grid {
        /// The nodes of the columns and, per column, whether it lies below
        /// the opening and above the plate.
        x: Vec<f64>,
        opening: Vec<bool>,
        plate: Vec<bool>,
        /// The two node columns of the seal lines.
        seal: [usize; 2],
        /// The nodes of the layers from the top of the port to the piston,
        /// with the kind of every layer.
        z: Vec<f64>,
        kind: Vec<Zone>,
        /// The valve and the piston weight of every node layer.
        weight: Vec<[f64; 2]>,
    }

    #[derive(Debug, Clone, Copy, PartialEq)]
    enum Zone {
        Port,
        Gap,
        Beside,
        Below,
    }

    impl Grid {
        fn new(bore: f64, v: &ValveSpec, lift: f64, piston: f64) -> Self {
            let (a, b) = (v.offset - 0.5 * v.opening, v.offset + 0.5 * v.opening);
            // the blocks of columns and whether they lie under the opening
            // and over the plate
            let ends = [
                (-0.5 * bore, false, false),
                (a - v.seat, false, true),
                (a - 0.5 * v.seat, false, true),
                (a, true, true),
                (b, false, true),
                (b + 0.5 * v.seat, false, true),
                (b + v.seat, false, false),
                (0.5 * bore, false, false),
            ];
            let mut g = Self {
                x: vec![ends[0].0],
                opening: Vec::new(),
                plate: Vec::new(),
                seal: [0; 2],
                z: vec![v.port],
                kind: Vec::new(),
                weight: vec![[0.0; 2]],
            };
            for (i, w) in ends.windows(2).enumerate() {
                let (from, to) = (w[0].0, w[1].0);
                let n = ((to - from) / v.cell).round().max(2.0) as usize;
                for k in 1..=n {
                    g.x.push(if k == n {
                        to
                    } else {
                        from + (to - from) * k as f64 / n as f64
                    });
                    g.opening.push(w[0].1);
                    g.plate.push(w[0].2);
                }
                match i {
                    1 => g.seal[0] = g.x.len() - 1,
                    4 => g.seal[1] = g.x.len() - 1,
                    _ => {}
                }
            }
            let mut block = |to: f64, n: usize, zone: Zone, w0: [f64; 2], w1: [f64; 2]| {
                let from = *g.z.last().expect("the first node");
                for k in 1..=n {
                    let t = k as f64 / n as f64;
                    let mix = |p: f64, q: f64| if k == n { q } else { p + (q - p) * t };
                    g.z.push(mix(from, to));
                    g.weight.push([mix(w0[0], w1[0]), mix(w0[1], w1[1])]);
                    g.kind.push(zone);
                }
            };
            let count = |h: f64| (h / v.cell).round().max(2.0) as usize;
            let (rest, valve, below) = ([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]);
            block(0.0, count(v.port), Zone::Port, rest, rest);
            block(-lift, v.gap_cells, Zone::Gap, rest, valve);
            let plate = -lift - v.thickness;
            block(plate, count(v.thickness), Zone::Beside, valve, valve);
            block(piston, v.chamber_cells, Zone::Below, valve, below);
            g
        }

        /// Whether the cell in column `i` of layer `k` is a cell of the gas.
        fn gas(&self, i: usize, k: usize) -> bool {
            match self.kind[k] {
                Zone::Port => self.opening[i],
                Zone::Beside => !self.plate[i],
                Zone::Gap | Zone::Below => true,
            }
        }

        /// The mesh, with the gap cut along the seal lines (`closed`) and
        /// the patch `end` at the lower end, and the node layer of every
        /// node.
        fn mesh(&self, depth: f64, end: &str, closed: bool) -> Result<(Mesh, Vec<usize>)> {
            let (nx, nz) = (self.x.len(), self.z.len());
            let mut em = ElementMesh {
                face_word: "boundary faces",
                group_word: "patch",
                ..Default::default()
            };
            for &z in &self.z {
                for &x in &self.x {
                    for y in [0.0, depth] {
                        em.points.push([x, y, z]);
                    }
                }
            }
            // the second nodes of the cut, for the cells outside the seal
            // lines
            let gap: Vec<usize> = (0..self.kind.len())
                .filter(|&k| self.kind[k] == Zone::Gap)
                .collect();
            let (g0, g1) = (gap[0], gap[gap.len() - 1] + 1);
            let mut twin = BTreeMap::new();
            if closed {
                for k in g0..=g1 {
                    for i in self.seal {
                        twin.insert((i, k), em.points.len() as u32);
                        for y in [0.0, depth] {
                            em.points.push([self.x[i], y, self.z[k]]);
                        }
                    }
                }
            }
            // node (i, k) of the front or the back of a cell in column c;
            // the cells of the gap outside the seal lines take the twins
            let outside = |c: usize| c < self.seal[0] || c >= self.seal[1];
            let node = |i: usize, k: usize, back: usize, c: usize, layer: usize| -> u32 {
                let own = twin
                    .get(&(i, k))
                    .filter(|_| self.kind[layer] == Zone::Gap && outside(c));
                own.map_or((2 * (k * nx + i)) as u32, |t| *t) + back as u32
            };
            let zone = em.zone("fluid");
            let id: BTreeMap<&str, u32> = [
                "manifold",
                "port_wall",
                "head",
                "valve",
                "liner",
                end,
                "front",
                "back",
                "seat_port",
                "seat_cylinder",
            ]
            .into_iter()
            .map(|n| (n, em.boundary(n)))
            .collect();
            for k in 0..nz - 1 {
                for i in (0..nx - 1).filter(|&i| self.gas(i, k)) {
                    let n = |di: usize, dk: usize, back: usize| node(i + di, k + dk, back, i, k);
                    // (the layers go down: k + 1 is the lower node)
                    em.add_cell(
                        CellKind::Hexahedron,
                        &[
                            n(0, 1, 0),
                            n(1, 1, 0),
                            n(1, 1, 1),
                            n(0, 1, 1),
                            n(0, 0, 0),
                            n(1, 0, 0),
                            n(1, 0, 1),
                            n(0, 0, 1),
                        ],
                        zone,
                    );
                    em.add_face(
                        &[n(0, 0, 0), n(1, 0, 0), n(1, 1, 0), n(0, 1, 0)],
                        id["front"],
                    );
                    em.add_face(
                        &[n(0, 0, 1), n(1, 0, 1), n(1, 1, 1), n(0, 1, 1)],
                        id["back"],
                    );
                    let kind = self.kind[k];
                    // the sides
                    for (di, there) in [
                        (0, i > 0 && self.gas(i - 1, k)),
                        (1, i + 2 < nx && self.gas(i + 1, k)),
                    ] {
                        let cut = closed && kind == Zone::Gap && self.seal.contains(&(i + di));
                        if there && !cut {
                            continue;
                        }
                        let name = if cut {
                            if outside(i) {
                                "seat_cylinder"
                            } else {
                                "seat_port"
                            }
                        } else {
                            match kind {
                                Zone::Port => "port_wall",
                                _ if i + di == 0 || i + di == nx - 1 => "liner",
                                _ => "valve",
                            }
                        };
                        em.add_face(
                            &[n(di, 0, 0), n(di, 0, 1), n(di, 1, 1), n(di, 1, 0)],
                            id[name],
                        );
                    }
                    // above and below
                    for (dk, there) in [
                        (0, k > 0 && self.gas(i, k - 1)),
                        (1, k + 2 < nz && self.gas(i, k + 1)),
                    ] {
                        if there {
                            continue;
                        }
                        let name = match (k + dk, kind) {
                            (0, _) => "manifold",
                            (q, _) if q == nz - 1 => end,
                            (_, Zone::Gap) if dk == 0 => "head",
                            _ => "valve",
                        };
                        em.add_face(
                            &[n(0, dk, 0), n(1, dk, 0), n(1, dk, 1), n(0, dk, 1)],
                            id[name],
                        );
                    }
                }
            }
            let built = em.into_mesh().map_err(fail)?;
            let mesh = built.mesh;
            anyhow::ensure!(
                built.warnings.is_empty(),
                "the example mesh: {}",
                built.warnings.join("; ")
            );
            // (the builder numbers the nodes anew; every layer has a height
            // of its own)
            let of = (mesh.points.iter())
                .map(|p| {
                    (self.z.iter().position(|&z| z == p[2]))
                        .context("a node of the example between its layers")
                })
                .collect::<Result<Vec<_>>>()?;
            Ok((mesh, of))
        }
    }

    fn check(s: &ExampleSpec, v: &ValveSpec) -> Result<()> {
        for (name, x) in [
            ("opening", v.opening),
            ("seat", v.seat),
            ("thickness", v.thickness),
            ("port", v.port),
            ("lift_min", v.lift_min),
            ("squish", v.squish),
            ("depth", v.depth),
            ("cell", v.cell),
        ] {
            if !(x.is_finite() && x > 0.0) {
                return Err(fail(format!("valve.{name} = {x} is not a positive length")));
            }
        }
        if !(v.lift.is_finite() && v.lift > v.lift_min) {
            return Err(fail(format!(
                "valve.lift = {} must be above valve.lift_min = {}",
                v.lift, v.lift_min
            )));
        }
        let half = 0.5 * v.opening + v.seat;
        if !(v.offset.is_finite() && v.offset.abs() + half + v.cell < 0.5 * s.bore) {
            return Err(fail(format!(
                "the plate (half width {half} m at {} m from the middle) does not fit between \
                 the walls of a chamber of the width {} m",
                v.offset, s.bore
            )));
        }
        if v.gap_cells == 0 || v.chamber_cells == 0 {
            return Err(fail(
                "valve.gap_cells and valve.chamber_cells must be 1 or more".into(),
            ));
        }
        let cells = (s.bore + v.port) / v.cell;
        if cells > 1e4 {
            return Err(fail(format!(
                "valve.cell = {} is too small for this fixture",
                v.cell
            )));
        }
        if s.period != 720.0 {
            return Err(fail(
                "`valve` needs the period of 720 degrees (four strokes)".into(),
            ));
        }
        // (the engine's valve is closed around the compression; a channel
        // may close its valve anywhere in the cycle)
        let (from, to) = if v.channel {
            (0.0, 720.0)
        } else {
            (180.0, 540.0)
        };
        if !(v.closes >= from && v.opens <= to && v.opens - v.closes > 4.0 * OVERLAP) {
            return Err(fail(format!(
                "the valve closes at {} and opens at {}: both between {from} and {to} degrees, \
                 in this order",
                v.closes, v.opens
            )));
        }
        let plain = ExampleSpec::default();
        if s.kind != plain.kind
            || s.perturb != 0.0
            || !s.layers.is_empty()
            || s.keep != 0
            || s.overlap.is_some()
            || s.ramp
        {
            return Err(fail(
                "`valve` has a mesh and epochs of its own: leave kind, perturb, layers, keep, \
                 overlap and ramp away"
                    .into(),
            ));
        }
        Ok(())
    }

    /// The lift over the crank angle: a sine squared between opening and
    /// closing, the smallest lift between closing and opening.
    fn lift_law(v: &ValveSpec) -> Law {
        let open = v.closes + 720.0 - v.opens;
        let mut knots: Vec<(f64, f64)> = (0..=KNOTS)
            .map(|i| {
                let t = i as f64 / KNOTS as f64;
                let w = foehncraft_core::math::sin(std::f64::consts::PI * t);
                let s = if i == 0 || i == KNOTS { 0.0 } else { w * w };
                (
                    v.opens - 720.0 + open * t,
                    v.lift_min + (v.lift - v.lift_min) * s,
                )
            })
            .collect();
        // (the end exactly at the closing angle)
        knots[KNOTS].0 = v.closes;
        Law::Table {
            theta: knots.iter().map(|k| k.0).collect(),
            s: knots.iter().map(|k| k.1).collect(),
            interpolation: Interpolation::MonotoneCubic,
        }
    }

    /// Writes the bundle; `crank` is the law of the piston.
    pub(crate) fn write(
        dir: &Path,
        s: &ExampleSpec,
        v: &ValveSpec,
        crank: Law,
    ) -> Result<Vec<PathBuf>> {
        check(s, v)?;
        let piston = Motion::new(&crank, s.period, "piston")?;
        let law = lift_law(v);
        let valve = Motion::new(&law, s.period, "valve")?;
        // the piston at top dead centre below the plate at its largest lift
        let deck = v.lift + v.thickness + v.squish;
        let place = |theta: f64| -deck + piston.s(if v.channel { 180.0 } else { theta });
        // the bodies: the valve and, in an engine, the piston
        let mut moving = vec![("valve", [0.0, 0.0, -1.0], &valve, law.clone())];
        if !v.channel {
            moving.push(("piston", [0.0, 0.0, 1.0], &piston, crank));
        }
        let end_patch = if v.channel { "outlet" } else { "piston" };
        let fields: Vec<String> = (moving.iter().map(|b| format!("weight_{}", b.0))).collect();

        let ranges = if v.seals {
            vec![
                (v.opens - 720.0, v.closes, false),
                (v.closes, v.opens, true),
            ]
        } else {
            vec![(v.opens - 720.0, v.opens, false)]
        };
        std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
        let mut files = Vec::new();
        let mut paths = Vec::new();
        let mut epochs = Vec::new();
        let mut certs = Vec::new();
        for (k, &(start, end, closed)) in ranges.iter().enumerate() {
            // (stored at a bottom dead centre or as near to it as the epoch
            // reaches, where the cells are largest)
            let rest = if closed { start } else { 180.0 };
            let g = Grid::new(s.bore, v, valve.s(rest), place(rest));
            let (mesh, layer) = g.mesh(v.depth, end_patch, closed)?;
            let weights: Vec<Vec<f64>> = (0..moving.len())
                .map(|b| layer.iter().map(|&l| g.weight[l][b]).collect())
                .collect();
            let nodes: Vec<NodeField> = (fields.iter().zip(&weights))
                .map(|(name, values)| NodeField { name, values })
                .collect();
            let name = format!("epoch_{k:03}.vtkhdf");
            let path = dir.join(&name);
            write_blocks_with_nodes(
                &path,
                &mesh,
                &[],
                &[],
                &nodes,
                &[
                    ("koflcraft_motion_format", Attr::Str(FORMAT)),
                    ("koflcraft_motion_format_version", Attr::Str(VERSION)),
                    ("koflcraft_motion_epoch", Attr::Str(&k.to_string())),
                ],
                foehncraft_mesh::vtkhdf::BLOCK_CELLS,
            )?;
            // the certificate from the file as it was written
            let (file, w) = foehncraft_mesh::format::vtkhdf::read_with_point_fields(
                &path,
                &foehncraft_mesh::format::ReadOptions::default(),
                &fields.iter().map(String::as_str).collect::<Vec<_>>(),
            )
            .map_err(fail)?;
            let read = file.mesh;
            let layout = Layout::of(&read);
            let rest_points = motion_device::soa_of(&read.points);
            let mut dev = motion_device::create(
                "cpu",
                &Setup {
                    layout: &layout,
                    rest: &rest_points,
                    weights: &w.concat(),
                    bodies: moving.len(),
                },
                Path::new(""),
            )?;
            let disp = |theta: f64| -> Vec<[f64; 3]> {
                (moving.iter())
                    .map(|(_, a, m, _)| a.map(|a| a * (m.s(theta) - m.s(rest))))
                    .collect()
            };
            let v_rest = dev.advance(&disp(rest), false)?.cell_volume;
            let mut angles = vec![start - OVERLAP, start];
            let mut a = (start / CERTIFICATE_STEP).floor() * CERTIFICATE_STEP + CERTIFICATE_STEP;
            while a < end - 1e-9 {
                angles.push(a);
                a += CERTIFICATE_STEP;
            }
            angles.push(end);
            let mut cert = EpochCertificate {
                index: k,
                ..Default::default()
            };
            for theta in angles {
                let m = dev.advance(&disp(theta), false)?;
                let (deg, aspect) = crate::replay::quality(&read, &m);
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
            certs.push(cert);
            epochs.push(Epoch {
                index: k,
                mesh: name.clone().into(),
                rest,
                start,
                end,
                valid_from: start - OVERLAP,
                valid_to: end,
                cells: Some(read.n_cells as u64),
                points: Some(read.n_points() as u64),
                weights: (moving.iter().zip(&fields))
                    .map(|(b, f)| (b.0.to_string(), f.clone()))
                    .collect(),
                closed_seals: if closed {
                    vec!["seat".into()]
                } else {
                    Vec::new()
                },
                extra: BTreeMap::new(),
            });
            files.push(name);
            paths.push(path);
        }

        // the events: every cell is the same cell in both epochs
        let mut events = Vec::new();
        let below = if v.channel { "channel" } else { "cylinder" };
        let pair = || vec![["port".to_string(), below.to_string()]];
        for (k, &(_, end, closed)) in ranges.iter().enumerate().filter(|_| v.seals) {
            let to = 1 - k;
            let n = epochs[k].cells.unwrap_or(0) as usize;
            let name = format!("transfer_{k:03}.h5");
            let path = dir.join(&name);
            write_transfer(
                &path,
                crate::bundle::transfer_version(VERSION),
                (k, to),
                (n, n),
                end,
                &(0..n as i64).collect::<Vec<_>>(),
                &[],
                &[0],
                &[],
                &[],
                &[],
            )?;
            let seat = || vec!["seat".to_string()];
            events.push(Event {
                index: k,
                theta: end,
                from: k,
                to,
                kind: "layers".into(),
                transfer: Some(name.clone().into()),
                seals_opened: if closed { seat() } else { Vec::new() },
                seals_closed: if closed { Vec::new() } else { seat() },
                regions_joined: if closed { pair() } else { Vec::new() },
                regions_split: if closed { Vec::new() } else { pair() },
                extra: BTreeMap::from([(
                    "cells".to_string(),
                    serde_json::json!({"identity": n, "rows": 0, "pairs": 0}),
                )]),
            });
            files.push(name);
            paths.push(path);
        }

        // the volume of the domain in closed form: the plate takes its own
        // volume away wherever it is
        let volume = |theta: f64| {
            v.depth
                * (s.bore * -place(theta) + v.opening * v.port
                    - (v.opening + 2.0 * v.seat) * v.thickness)
        };
        let first = v.opens - 720.0;
        let expected: Vec<f64> = (0..24)
            .map(|i| first + 7.0 + i as f64 * s.period / 24.0)
            .filter(|t| *t < v.opens)
            .collect();
        let epoch_of = |t: f64| ranges.iter().position(|r| t < r.1).unwrap_or(0);
        let angles: Vec<f64> = (0..13).map(|i| i as f64 * s.period / 13.0).collect();
        let body = |name: &str, axis: [f64; 3], m: &Motion, motion: Law| Body {
            name: name.into(),
            patches: vec![name.into()],
            sliding_patches: Vec::new(),
            axis,
            motion,
            check: LawCheck {
                s: angles.iter().map(|&t| m.s(t)).collect(),
                theta: angles.clone(),
            },
            extra: BTreeMap::new(),
        };
        let names = |v: &[&str]| v.iter().map(|p| p.to_string()).collect::<Vec<_>>();
        let mut entries = Vec::new();
        for name in &files {
            let (_, blake3, _) = crate::engine::file_hash(&dir.join(name))?;
            let blake3 = blake3.ok_or_else(|| {
                fail(
                    "this build has no BLAKE3 (feature `blake3`): the digests of a bundle \
                     cannot be written"
                        .into(),
                )
            })?;
            entries.push(FileEntry {
                path: name.into(),
                blake3,
            });
        }
        let index = Index {
            format: FORMAT.into(),
            format_version: VERSION.into(),
            generator: serde_json::json!({
                "program": "foehncraft",
                "version": env!("CARGO_PKG_VERSION"),
                "tool": "motion.example",
                "case": if v.channel { "channel_valve" } else { "piston_valve" },
                "config": s,
            }),
            parameter: Parameter {
                name: "crank_angle".into(),
                unit: "deg".into(),
                period: s.period,
            },
            bodies: (moving.iter())
                .map(|(name, axis, m, law)| body(name, *axis, m, law.clone()))
                .collect(),
            sliding_patches: names(&["liner", "front", "back"]),
            fixed_patches: names(if v.channel {
                &["manifold", "port_wall", "head", "outlet"]
            } else {
                &["manifold", "port_wall", "head"]
            }),
            seals: if v.seals {
                vec![Seal {
                    name: "seat".into(),
                    body: Some("valve".into()),
                    patches: names(&["seat_port", "seat_cylinder"]),
                }]
            } else {
                Vec::new()
            },
            regions: [("port", "manifold"), (below, end_patch)]
                .map(|(name, patch)| Region {
                    name: name.into(),
                    patch: patch.into(),
                })
                .into(),
            epochs,
            events,
            certificate: Some(Certificate {
                limits: Limits {
                    min_volume_ratio: Some(1e-3),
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
                format!(
                    "The closed valve rests at the lift {} m: the volume of the gap stays in \
                     the domain.",
                    v.lift_min
                ),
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
}
