//! What the example bundles of a chamber have in common whose mesh is
//! columns of cells along the axis of the piston (the square chamber with a
//! gate, [`crate::gate_example`], and the cylinder with a fixed valve,
//! [`crate::fixed_valve_example`]; engine stage EN4): the epochs of the layer
//! events and of a seal, the certificate, the transfer files and the index.
//! A chamber says where its nodes are and names its patches
//! ([`Chamber`]).

use crate::bundle::{
    Body, Certificate, Epoch, EpochCertificate, Event, Expected, ExpectedSeries, FORMAT, FileEntry,
    INDEX, Index, Law, LawCheck, Limits, Motion, Parameter, Region, Seal,
};
use crate::bundle_example::{CERTIFICATE_STEP, ExampleSpec, layers};
use crate::motion_device::{self, Layout, Setup};
use anyhow::{Context as _, Result};
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::Mesh;
use foehncraft_mesh::vtkhdf::{Attr, NodeField, write_blocks_with_nodes};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

/// The format version with seals and regions.
const VERSION: &str = "0.4";

/// The layer of a cell and the two numbers of its column.
pub(crate) type Place = (usize, usize, usize);

pub(crate) fn fail(msg: String) -> anyhow::Error {
    crate::diag::err(crate::diag::Diagnostic::new(
        crate::diag::MOTION_BUNDLE_FORMAT,
        format!("motion.example: {msg}"),
    ))
}

/// A seal of a chamber, open at the start of the cycle.
pub(crate) struct Gate {
    pub name: &'static str,
    /// Its two patches.
    pub patches: [&'static str; 2],
    /// The regions on its two sides, each with a patch that names it.
    pub regions: [(&'static str, &'static str); 2],
    /// The angles at which it closes and opens (degrees).
    pub closes: f64,
    pub opens: f64,
}

/// A chamber between a head and a piston. `h` is the distance of the piston
/// from the head, `moving` the number of layers that follow the piston.
pub(crate) trait Chamber {
    /// The name of the case in the index.
    const CASE: &'static str;
    /// The direction from the piston to the head.
    const AXIS: [f64; 3];
    /// The patches that slide along themselves and those that stay.
    const SLIDING: &'static [&'static str];
    const FIXED: &'static [&'static str];
    /// What the index says about the limits of the fixture.
    const NOTE: &'static str;

    fn mesh(&self, h: f64, moving: usize, closed: bool) -> Result<Mesh>;
    /// The weight of a node of that mesh.
    fn weight(&self, h: f64, moving: usize, p: [f64; 3]) -> Option<f64>;
    /// The place of the cell with the centre `c`.
    fn place(&self, h: f64, moving: usize, c: [f64; 3]) -> Option<Place>;
    /// The first layer that moves.
    fn first(&self) -> usize;
    /// The distance of the start of a layer from the head.
    fn edge(&self, h: f64, moving: usize, layer: usize) -> f64;
    /// The cross-section of a column and its centre, on the plane of the
    /// head.
    fn column(&self, a: usize, b: usize) -> (f64, [f64; 3]);
    fn volume(&self, h: f64) -> f64;
    fn gate(&self) -> Option<Gate>;
}

/// `n` equal steps from `from` to `to`, without the start.
pub(crate) fn even(from: f64, to: f64, n: usize) -> Vec<f64> {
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

/// Steps from `from` over the length `h`, starting with the size `first`
/// and growing to at most `cell`.
pub(crate) fn graded(from: f64, h: f64, first: f64, cell: f64, growth: f64) -> Vec<f64> {
    let (mut sizes, mut sum, mut d) = (Vec::new(), 0.0, first);
    while sizes.is_empty() || sum < h - 0.5 * d {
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

/// The layers of a chamber: `keep` of them over the length `kept` beside
/// the head stay, the others share the rest.
#[derive(Clone, Copy)]
pub(crate) struct Layers {
    pub keep: usize,
    pub kept: f64,
}

impl Layers {
    pub fn new(s: &ExampleSpec, clearance: f64) -> Self {
        Self {
            keep: s.keep,
            kept: if s.keep > 0 { 0.5 * clearance } else { 0.0 },
        }
    }

    /// The distance of node `i` from the head and its weight.
    pub fn node(&self, h: f64, moving: usize, i: usize) -> (f64, f64) {
        if i <= self.keep && self.keep > 0 {
            (self.kept * i as f64 / self.keep as f64, 0.0)
        } else {
            let t = (i - self.keep) as f64 / moving as f64;
            let x = if i == self.keep + moving {
                h
            } else {
                self.kept + (h - self.kept) * t
            };
            (x, t)
        }
    }
}

/// An epoch: its number of moving layers, its range and its gate.
struct Part {
    moving: usize,
    start: f64,
    end: f64,
    closed: bool,
}

/// The mesh of an epoch as a reader gets it.
struct Stored {
    mesh: Mesh,
    weights: Vec<f64>,
    place: Vec<Place>,
    moving: usize,
}

/// The epochs over the cycle: the bands of the layers and the gate.
fn parts(
    s: &ExampleSpec,
    gate: Option<&Gate>,
    edges: &[f64],
    bands: &[usize],
    overlap: f64,
) -> Result<Vec<Part>> {
    let milli = |x: f64| (1e3 * x).round() / 1e3;
    let mut cuts = vec![0.0, s.period];
    cuts.extend(gate.iter().flat_map(|g| [g.closes, g.opens]));
    let revolutions = (s.period / 360.0).round() as usize;
    for base in (0..revolutions).map(|k| 360.0 * k as f64) {
        for a in edges {
            cuts.push(milli(base + a));
            cuts.push(milli(base + 360.0 - a));
        }
    }
    cuts.sort_by(f64::total_cmp);
    let ordered = gate.is_none_or(|g| g.closes >= 0.0 && g.closes < g.opens && g.opens <= s.period);
    if !ordered || cuts.windows(2).any(|w| w[1] - w[0] < 2.0 * overlap) {
        let of_gate = gate.map_or(String::new(), |g| {
            format!(
                "the gate closes at {} and opens at {} degrees, ",
                g.closes, g.opens
            )
        });
        return Err(fail(format!(
            "{of_gate}the layers change at {edges:?}: every two changes need {} degrees between \
             them, in the order of the cycle",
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
                closed: gate.is_some_and(|g| w[0] >= g.closes && w[1] <= g.opens),
            }
        })
        .collect())
}

/// Writes the bundle; `law` is the law of the piston.
pub(crate) fn write<C: Chamber>(
    dir: &Path,
    s: &ExampleSpec,
    grid: &C,
    law: Law,
    kept: f64,
) -> Result<Vec<PathBuf>> {
    let motion = Motion::new(&law, s.period, "piston")?;
    let clearance = s.stroke / (s.compression_ratio - 1.0);
    let height = |theta: f64| clearance - motion.s(theta);
    let gate = grid.gate();
    let overlap = s.overlap.unwrap_or(2.0);
    let bands = if s.layers.is_empty() {
        vec![s.cells[0]]
    } else {
        s.layers.clone()
    };
    let edges = if bands.len() > 1 {
        layers::band_edges(&motion, clearance, kept, &bands, overlap)?
    } else {
        Vec::new()
    };
    if bands.contains(&0) || !(overlap > 0.0 && overlap.is_finite()) {
        return Err(fail(
            "the chamber needs one moving layer or more, and `overlap` a positive angle".into(),
        ));
    }
    let parts = parts(s, gate.as_ref(), &edges, &bands, overlap)?;
    std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
    let (mut files, mut paths) = (Vec::new(), Vec::new());
    let mut stored: Vec<Stored> = Vec::new();
    let mut certs = Vec::new();
    for (k, part) in parts.iter().enumerate() {
        let h = height(part.start);
        let mesh = grid.mesh(h, part.moving, part.closed)?;
        let weight = (mesh.points.iter())
            .map(|p| {
                (grid.weight(h, part.moving, *p))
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
                (grid.place(h, part.moving, m)).context("a cell of the example outside its layers")
            })
            .collect::<Result<Vec<_>>>()?;
        let st = Stored {
            mesh: read,
            weights: w.into_iter().next().context("the weights")?,
            place,
            moving: part.moving,
        };
        certs.push(certify::<C>(k, part, &st, &motion, overlap)?);
        stored.push(st);
        files.push(name);
        paths.push(path);
    }

    // (one mesh for the whole period has no change of mesh)
    let mut events = Vec::new();
    let changing = if parts.len() > 1 { &parts[..] } else { &[] };
    for (k, part) in changing.iter().enumerate() {
        let to = (k + 1) % parts.len();
        let name = format!("transfer_{k:03}.h5");
        let path = dir.join(&name);
        let h = height(part.end);
        let counts = transfer(&path, grid, (k, to), (&stored[k], &stored[to]), h, part.end)?;
        let (shut, open) = (
            !part.closed && parts[to].closed,
            part.closed && !parts[to].closed,
        );
        let seal = |yes: bool| {
            if yes {
                gate.iter().map(|g| g.name.to_string()).collect()
            } else {
                Vec::new()
            }
        };
        let pair = |yes: bool| {
            if yes {
                (gate.iter())
                    .map(|g| g.regions.map(|(name, _)| name.to_string()))
                    .collect()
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

    let volume = |theta: f64| grid.volume(height(theta));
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
            "case": C::CASE,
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
            axis: C::AXIS,
            motion: law,
            check: LawCheck {
                s: angles.iter().map(|&t| motion.s(t)).collect(),
                theta: angles,
            },
            extra: BTreeMap::new(),
        }],
        sliding_patches: names(C::SLIDING),
        fixed_patches: names(C::FIXED),
        seals: (gate.iter())
            .map(|g| Seal {
                name: g.name.into(),
                body: None,
                patches: names(&g.patches),
            })
            .collect(),
        regions: (gate.iter().flat_map(|g| g.regions))
            .map(|(name, patch)| Region {
                name: name.into(),
                patch: patch.into(),
            })
            .collect(),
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
                closed_seals: (gate.iter().filter(|_| p.closed))
                    .map(|g| g.name.into())
                    .collect(),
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
            C::NOTE.into(),
        ],
        extra: BTreeMap::new(),
    };
    let index_path = dir.join(INDEX);
    std::fs::write(&index_path, serde_json::to_string_pretty(&index)? + "\n")
        .with_context(|| format!("writing {}", index_path.display()))?;
    let bundle = crate::bundle::Bundle::open(dir)
        .with_context(|| format!("the example in {} does not keep its limits", dir.display()))?;
    for e in 0..bundle.index.events.len() {
        bundle.read_transfer(e)?;
    }
    let mut out = vec![index_path];
    out.extend(paths);
    Ok(out)
}

/// The certificate rows of an epoch from the mesh as it was written.
fn certify<C: Chamber>(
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
        [C::AXIS.map(|a| a * d)]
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
fn transfer<C: Chamber>(
    path: &Path,
    grid: &C,
    (from, to): (usize, usize),
    (a, b): (&Stored, &Stored),
    h: f64,
    theta: f64,
) -> Result<serde_json::Value> {
    let of_a: HashMap<Place, u64> = (a.place.iter().enumerate())
        .map(|(c, &p)| (p, a.mesh.cell_id[c]))
        .collect();
    let first = grid.first();
    let same = a.moving == b.moving;
    let mut by_id: Vec<usize> = (0..b.mesh.n_cells).collect();
    by_id.sort_by_key(|&c| b.mesh.cell_id[c]);
    let mut identity = vec![-1_i64; b.mesh.n_cells];
    let (mut rows, mut offsets, mut columns) = (Vec::new(), vec![0_i64], Vec::new());
    let (mut volumes, mut centroids) = (Vec::new(), Vec::new());
    let edge = |moving: usize, layer: usize| grid.edge(h, moving, layer);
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
        let (area, centre) = grid.column(j, k);
        let (lo, hi) = (edge(b.moving, i), edge(b.moving, i + 1));
        for l in first..first + a.moving {
            let (x0, x1) = (edge(a.moving, l).max(lo), edge(a.moving, l + 1).min(hi));
            if x1 - x0 > 1e-12 * (hi - lo) {
                columns.push(old(l)?);
                volumes.push(area * (x1 - x0));
                let depth = 0.5 * (x0 + x1);
                centroids.push([0, 1, 2].map(|d| centre[d] - C::AXIS[d] * depth));
            }
        }
        offsets.push(columns.len() as i64);
    }
    layers::write_transfer(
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
