//! Closed valves (engine stage EN2, L55): the regions of an epoch mesh
//! whose seals are closed, and what an event that closes or opens a seal
//! does to their thermodynamic pressure.
//!
//! # The method
//!
//! A valve seats at the smallest lift of its motion law. The mesh of the
//! epoch in which it is closed is cut along the seat line: the faces that
//! joined the cells of the last gap across the line are the wall patches
//! of a seal ([`crate::bundle::Seal`]). Nothing can flow through a face
//! that is not there, so a closed valve does not leak: not by a small
//! number, by construction. The gas in the last gap stays with the side it
//! is on, so the event itself moves no mass.
//!
//! # Regions
//!
//! The cut parts the mesh into connected *regions* ([`regions`]). Each one
//! is open (it has an inlet or an outlet) or closed. In the low-Mach form
//! an open region stands at the operating pressure and a closed one has a
//! thermodynamic pressure p₀ of its own from its mass
//! ([`crate::density::Variable`]):
//!
//! ```text
//! p₀ᵣ(t) = mᵣ p_op / Σ_{c in r} ρ(T_c, p_op) V_c
//! ```
//!
//! With a constant density a closed region has no such freedom: its volume
//! must not change (MOV004), and a reference cell fixes its pressure level.
//!
//! # The two events
//!
//! - **Closing.** The regions start with the p₀ of the region they were:
//!   nothing changes but the walls. The mass of a new closed region is the
//!   mass of its cells.
//! - **Opening.** Regions of different p₀ become one, and the low-Mach form
//!   has one p₀ per region: the pressures equalise within the event. Every
//!   cell keeps its mass and its composition (its density does not change)
//!   and takes the temperature T p₀ⁿᵉʷ/p₀ᵣ. Two closed regions keep their
//!   internal energy together, p₀ⁿᵉʷ = Σ p₀ᵣ Vᵣ / Σ Vᵣ (exact for a constant
//!   heat capacity); a region that opens to an ambient takes the operating
//!   pressure. A real opening is a flow, choked above a pressure ratio of
//!   about two, which the low-Mach form cannot compute: a pressure
//!   difference above `[engine] max_pressure_jump` stops the run (MOV016).
//!
//! The step after such an event is a first-order one: the level before
//! belongs to other walls.

use crate::bundle::Bundle;
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::handover::Overlap;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::Mesh;
use serde::{Deserialize, Serialize};

/// A connected region of a mesh.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Region {
    /// The names of the regions of the bundle in it, joined by `+`
    /// (`port+cylinder` with the valve open); `region 2` without a name.
    pub name: String,
    /// Number of cells.
    pub cells: usize,
    /// Its boundaries.
    pub boundaries: Vec<String>,
    /// It has an inlet or an outlet.
    pub open: bool,
    /// A boundary of it fixes the pressure.
    pub pressure: bool,
}

/// The regions of the mesh of an epoch.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Regions {
    /// The region of every cell.
    pub of_cell: Vec<u32>,
    /// The regions, in the order of their first cell.
    pub list: Vec<Region>,
    /// Per region of the bundle: its name and the region of the mesh that
    /// holds its patch.
    pub named: Vec<(String, usize)>,
}

fn seal_error(msg: String, key: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::MOTION_SEAL, msg).key(key))
}

/// The bundle of `case` when one of its valves closes (`None` else).
pub fn bundle(case: &FlowCase) -> Result<Option<Bundle>> {
    let Some(dir) = case.mesh_motion.as_ref().and_then(|m| m.bundle.as_ref()) else {
        return Ok(None);
    };
    Ok(Some(Bundle::open(dir)?).filter(Bundle::has_seals))
}

/// The patches of the seals of `case`, which are not on every epoch mesh
/// (none when the bundle cannot be read: its own check says why).
pub fn patches(case: &FlowCase) -> Vec<String> {
    match bundle(case) {
        Ok(Some(b)) => (b.index.seals.iter())
            .flat_map(|s| s.patches.iter().cloned())
            .collect(),
        _ => Vec::new(),
    }
}

/// The regions of `mesh` with the names of `bundle`; `case` says which of
/// their boundaries are open (`None`: not asked, as in the replay).
pub fn regions(case: Option<&FlowCase>, bundle: &Bundle, mesh: &Mesh) -> Result<Regions> {
    let p = crate::fluids::parts(mesh);
    let mut list = vec![Region::default(); p.n];
    for &k in &p.part {
        list[k as usize].cells += 1;
    }
    let mut named = Vec::new();
    for b in &mesh.boundaries {
        let mut touched = vec![false; p.n];
        for f in b.range() {
            touched[p.part[mesh.owner[f] as usize] as usize] = true;
        }
        let bc = case.and_then(|c| c.boundary.get(&b.name));
        let names: Vec<&String> = (bundle.index.regions.iter())
            .filter(|r| r.patch == b.name)
            .map(|r| &r.name)
            .collect();
        if !names.is_empty() && touched.iter().filter(|t| **t).count() != 1 {
            return Err(seal_error(
                format!(
                    "the patch `{}` names the region `{}`, but it touches {} separate parts of \
                     an epoch mesh: a region is named by a patch that lies in it alone",
                    b.name,
                    names[0],
                    touched.iter().filter(|t| **t).count()
                ),
                "mesh_motion.bundle".into(),
            ));
        }
        for (k, r) in list.iter_mut().enumerate().filter(|(k, _)| touched[*k]) {
            r.boundaries.push(b.name.clone());
            r.open |= bc.is_some_and(crate::bc::BoundaryCondition::is_open);
            r.pressure |= bc.is_some_and(crate::bc::BoundaryCondition::is_pressure);
            named.extend(names.iter().map(|n| (n.to_string(), k)));
        }
    }
    // the names in the order of the bundle
    named.sort_by_key(|(n, _)| bundle.index.regions.iter().position(|r| r.name == *n));
    for (k, r) in list.iter_mut().enumerate() {
        let names: Vec<&str> = (named.iter())
            .filter(|(_, i)| *i == k)
            .map(|(n, _)| n.as_str())
            .collect();
        r.name = if names.is_empty() {
            format!("region {}", k + 1)
        } else {
            names.join("+")
        };
    }
    Ok(Regions {
        of_cell: p.part,
        list,
        named,
    })
}

impl Regions {
    /// Whether the regions `a` and `b` of the bundle are one region here
    /// (`None`: one of them has no name in the bundle).
    pub fn together(&self, a: &str, b: &str) -> Option<bool> {
        let at = |n: &str| self.named.iter().find(|(m, _)| m == n).map(|(_, k)| *k);
        Some(at(a)? == at(b)?)
    }

    /// One line for the log.
    pub fn describe(&self) -> String {
        (self.list.iter())
            .map(|r| {
                format!(
                    "{} ({} cells, {})",
                    r.name,
                    r.cells,
                    if r.open { "open" } else { "closed" }
                )
            })
            .collect::<Vec<_>>()
            .join(", ")
    }
}

/// The regions an event names against the meshes of its two epochs: a pair
/// of `regions_split` is one region before and two after it, a pair of
/// `regions_joined` the other way round.
pub fn check_event(ev: &crate::bundle::Event, from: &Regions, to: &Regions) -> Result<()> {
    for (pairs, one, two, what) in [
        (&ev.regions_split, from, to, "regions_split"),
        (&ev.regions_joined, to, from, "regions_joined"),
    ] {
        for [a, b] in pairs {
            if one.together(a, b) != Some(true) || two.together(a, b) != Some(false) {
                return Err(seal_error(
                    format!(
                        "event {} names `{a}` and `{b}` in {what}, but the epoch meshes say \
                         otherwise: they are {} before the event and {} after it",
                        ev.index,
                        joined(from.together(a, b)),
                        joined(to.together(a, b)),
                    ),
                    "mesh_motion.bundle".into(),
                ));
            }
        }
    }
    Ok(())
}

fn joined(t: Option<bool>) -> &'static str {
    match t {
        Some(true) => "one region",
        Some(false) => "two regions",
        None => "not both on the mesh",
    }
}

/// The checks of a case whose valves close that need no mesh (MOV015):
/// every seal patch is a wall of the case, and nothing the closed epochs
/// do not work with yet.
pub fn validate(case: &FlowCase, bundle: &Bundle) -> Result<()> {
    if !bundle.has_seals() {
        return Ok(());
    }
    for s in &bundle.index.seals {
        for p in &s.patches {
            if !matches!(
                case.boundary.get(p),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            ) {
                return Err(seal_error(
                    format!(
                        "the patch `{p}` of the seal `{}` needs a wall condition: it is a wall \
                         of the mesh while the valve is closed. Add [boundary.{p}] with type = \
                         \"wall\"",
                        s.name
                    ),
                    format!("boundary.{p}"),
                ));
            }
        }
    }
    if case.run.rank_count > 1 {
        return Err(seal_error(
            "a motion bundle whose valves close runs on one rank so far (the pressure of each \
             closed region is not solved across ranks yet); the solver's worker threads \
             (`--threads`) still run in parallel"
                .into(),
            "run.rank_count".into(),
        ));
    }
    Ok(())
}

/// The regions of the epoch mesh `mesh` of `case`, checked for a run
/// (MOV015): a region with an inlet needs a pressure boundary, or its flow
/// has nowhere to go while the valve is closed.
pub fn regions_of_run(case: &FlowCase, bundle: &Bundle, mesh: &Mesh) -> Result<Regions> {
    let r = regions(Some(case), bundle, mesh)?;
    if r.list.len() > 1
        && let Some(x) = r.list.iter().find(|x| x.open && !x.pressure)
    {
        return Err(seal_error(
            format!(
                "while the valve is closed the region `{}` (boundaries {}) has an inlet or an \
                 outlet that sets the flow, but no pressure boundary: the flow has no way out. \
                 Give it a pressure inlet or outlet",
                x.name,
                x.boundaries.join(", ")
            ),
            "boundary".into(),
        ));
    }
    Ok(r)
}

/// The checks of [`regions_of_run`] and [`check_event`] on the mesh of
/// every epoch that an event with a seal leaves or enters, before the run:
/// it must not end hours later at the first event.
pub fn preflight(case: &FlowCase, bundle: &Bundle) -> Result<()> {
    for ev in bundle.index.events.iter().filter(|e| e.changes_seals()) {
        let a = regions_of_run(case, bundle, &bundle.read_epoch(ev.from)?.mesh)?;
        let b = regions_of_run(case, bundle, &bundle.read_epoch(ev.to)?.mesh)?;
        check_event(ev, &a, &b)?;
    }
    Ok(())
}

/// The checks of event `ev` that need no flow (`foehn motion replay`): the
/// regions of its two epoch meshes ([`check_event`]) and, with its transfer
/// file, that nothing crosses a closed seal ([`leaks`]).
pub fn replay_event(bundle: &Bundle, ev: usize) -> Result<()> {
    let e = &bundle.index.events[ev];
    let (from, to) = (bundle.read_epoch(e.from)?, bundle.read_epoch(e.to)?);
    let (a, b) = (
        regions(None, bundle, &from.mesh)?,
        regions(None, bundle, &to.mesh)?,
    );
    check_event(e, &a, &b)?;
    if !(e.transfer.as_ref()).is_some_and(|t| bundle.dir.join(t).is_file()) {
        return Ok(());
    }
    let old = crate::handover::placed(bundle, e.from, &from, e.theta);
    let new = crate::handover::placed(bundle, e.to, &to, e.theta);
    // (the closure of the transfer is a check of its own)
    let o = Overlap::new(
        &bundle.read_transfer(ev)?,
        (&old.0, &old.1),
        (&new.0, &new.1),
        f64::INFINITY,
    )?;
    let (closes, opens) = (!e.seals_closed.is_empty(), !e.seals_opened.is_empty());
    if leaks(&o, &a, &b, closes, opens) {
        return Err(diag::err(
            Diagnostic::new(
                diag::MOTION_TRANSFER,
                format!(
                    "the transfer file of event {ev} joins cells on the two sides of a closed \
                     seal"
                ),
            )
            .key("mesh_motion.bundle"),
        ));
    }
    Ok(())
}

/// The lines for the log: when each seal of the bundle is closed.
pub fn describe(bundle: &Bundle) -> Vec<String> {
    let period = bundle.period();
    (bundle.index.seals.iter())
        .map(|s| {
            // (epochs that follow each other are one range)
            let mut ranges: Vec<(f64, f64)> = Vec::new();
            for e in &bundle.index.epochs {
                if !e.closed_seals.contains(&s.name) {
                    continue;
                }
                match ranges.last_mut() {
                    Some(r) if r.1 == e.start => r.1 = e.end,
                    _ => ranges.push((e.start, e.end)),
                }
            }
            let list: Vec<String> = (ranges.iter())
                .map(|(a, b)| format!("{a} to {b} degrees"))
                .collect();
            format!(
                "seal `{}`: closed {} of the {period} degree cycle",
                s.name,
                if list.is_empty() {
                    "never".to_string()
                } else {
                    list.join(", ")
                }
            )
        })
        .collect()
}

/// The thermodynamic pressure of the regions of the two meshes of an event
/// and what follows for the cells.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Equalised {
    /// p₀ of every region of the new mesh (Pa).
    pub p0: Vec<f64>,
    /// Per old cell the factor p₀ⁿᵉʷ/p₀ of its temperature (1 where the
    /// pressure does not change).
    pub factor: Vec<f64>,
    /// The largest |p₀ⁿᵉʷ − p₀|/p₀ᵣ of a region that was joined, against
    /// the smaller of the two.
    pub jump: f64,
}

/// p₀ after an event: `p_old` is that of every region of the old mesh, `op`
/// the operating pressure of the open regions, `vol` the volumes of the old
/// cells.
pub fn equalise(
    o: &Overlap,
    (old, new): (&Regions, &Regions),
    p_old: &[f64],
    op: f64,
    vol: &[f64],
) -> Equalised {
    let n = new.list.len();
    let pv: Vec<f64> = (old.of_cell.iter().zip(vol))
        .map(|(&k, v)| p_old[k as usize] * v)
        .collect();
    let share = |q: &[f64]| -> Vec<f64> {
        let x = o.extensive(q);
        (0..n)
            .map(|k| {
                (x.iter().zip(&new.of_cell))
                    .filter(|(_, r)| **r as usize == k)
                    .map(|(x, _)| *x)
                    .exact_sum()
            })
            .collect()
    };
    let (energy, volume) = (share(&pv), share(&vol[..pv.len()]));
    // the old regions that lie in each new one
    let mut from = vec![Vec::<usize>::new(); n];
    let mut into = vec![u32::MAX; old.of_cell.len()];
    o.each_pair(|i, j| {
        let k = new.of_cell[j] as usize;
        let r = old.of_cell[i] as usize;
        if !from[k].contains(&r) {
            from[k].push(r);
        }
        into[i] = k as u32;
    });
    let p0: Vec<f64> = (0..n)
        .map(|k| {
            let one = from[k].first().map_or(op, |&r| p_old[r]);
            if new.list[k].open {
                op
            } else if from[k].iter().all(|&r| p_old[r] == one) {
                // (one region, or several at one pressure: its bits)
                one
            } else {
                energy[k] / volume[k]
            }
        })
        .collect();
    let mut jump = 0.0_f64;
    let factor = (0..old.of_cell.len())
        .map(|i| {
            let p = p_old[old.of_cell[i] as usize];
            let q = match into[i] {
                u32::MAX => p,
                k => p0[k as usize],
            };
            jump = jump.max((q - p).abs() / q.min(p));
            q / p
        })
        .collect();
    Equalised { p0, factor, jump }
}

/// The refusal of a pressure difference at an opening valve that the
/// low-Mach form must not equalise (MOV016).
pub fn check_jump(ev: usize, theta: f64, e: &Equalised, limit: f64) -> Result<()> {
    if e.jump <= limit {
        return Ok(());
    }
    Err(diag::err(
        Diagnostic::new(
            diag::MOTION_SEAL_JUMP,
            format!(
                "event {ev} at {theta} degrees opens a valve between regions whose pressures \
                 differ by {:.1} % (limit {:.1} %, [engine] max_pressure_jump). The low-Mach \
                 form has one pressure per region and would equalise them within the event; the \
                 blow-down through the gap is a compressible flow. Open the valve where the \
                 pressures are closer, or raise the limit if the error is acceptable",
                100.0 * e.jump,
                100.0 * limit
            ),
        )
        .key("engine.max_pressure_jump"),
    ))
}

/// Whether the transfer of an event carries gas across a closed seal: one
/// old region that ends in several new ones although no seal `closes`, or
/// several old ones in one new region although none `opens`.
pub fn leaks(o: &Overlap, old: &Regions, new: &Regions, closes: bool, opens: bool) -> bool {
    let mut into = vec![None; old.list.len()];
    let mut from = vec![None; new.list.len()];
    let mut leak = false;
    o.each_pair(|i, j| {
        let (r, k) = (old.of_cell[i], new.of_cell[j]);
        leak |= !closes && *into[r as usize].get_or_insert(k) != k;
        leak |= !opens && *from[k as usize].get_or_insert(r) != r;
    });
    leak
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bundle::Transfer;
    use foehncraft_mesh::Geometry;
    use foehncraft_mesh::generate::{BoxSpec, Kind};

    fn row(n: usize) -> (Mesh, Geometry) {
        let m = BoxSpec::new(Kind::Hex, 3, [n, 1, 1]).generate().unwrap();
        let g = Geometry::compute(&m);
        (m, g)
    }

    fn all_same(n: usize) -> Transfer {
        Transfer {
            event: 0,
            theta: 0.0,
            from_cells: n,
            to_cells: n,
            identity: (0..n as i64).collect(),
            rows: Vec::new(),
            offsets: vec![0],
            columns: Vec::new(),
            volumes: Vec::new(),
            centroids: Vec::new(),
        }
    }

    fn split_at(n: usize, k: usize, open: [bool; 2]) -> Regions {
        Regions {
            of_cell: (0..n).map(|c| u32::from(c >= k)).collect(),
            list: (0..2)
                .map(|i| Region {
                    name: format!("r{i}"),
                    open: open[i],
                    ..Default::default()
                })
                .collect(),
            named: vec![("a".into(), 0), ("b".into(), 1)],
        }
    }

    fn whole(n: usize, open: bool) -> Regions {
        Regions {
            of_cell: vec![0; n],
            list: vec![Region {
                open,
                ..Default::default()
            }],
            named: vec![("a".into(), 0), ("b".into(), 0)],
        }
    }

    #[test]
    fn a_closing_valve_leaves_the_pressure_as_it_was() {
        let (m, g) = row(4);
        let o = Overlap::new(&all_same(4), (&m, &g), (&m, &g), 1e-10).unwrap();
        let (one, two) = (whole(4, false), split_at(4, 1, [false; 2]));
        let e = equalise(&o, (&one, &two), &[1.7e5], 1e5, &g.cell_volume);
        assert_eq!(e.p0, vec![1.7e5; 2]);
        assert_eq!(e.factor, vec![1.0; 4]);
        assert_eq!(e.jump, 0.0);
        // without a seal that closes the parted region is a leak
        assert!(!leaks(&o, &one, &two, true, false));
        assert!(leaks(&o, &one, &two, false, false));
        assert!(leaks(&o, &two, &one, false, false));
        assert!(!leaks(&o, &two, &two, false, false));
    }

    #[test]
    fn two_closed_regions_that_join_keep_their_energy() {
        let (m, g) = row(4);
        let o = Overlap::new(&all_same(4), (&m, &g), (&m, &g), 1e-10).unwrap();
        let (one, two) = (whole(4, false), split_at(4, 1, [false; 2]));
        let e = equalise(&o, (&two, &one), &[2e5, 1e5], 9e4, &g.cell_volume);
        // a quarter of the volume at 2 bar, three quarters at 1 bar
        assert!((e.p0[0] - 1.25e5).abs() < 1e-9, "{:?}", e.p0);
        assert!((e.factor[0] - 0.625).abs() < 1e-15 && (e.factor[1] - 1.25).abs() < 1e-15);
        assert!((e.jump - 0.6).abs() < 1e-14, "{}", e.jump);
        assert!(check_jump(1, 540.0, &e, 0.5).is_err());
        assert!(check_jump(1, 540.0, &e, 0.7).is_ok());
    }

    #[test]
    fn a_region_that_opens_takes_the_operating_pressure() {
        let (m, g) = row(4);
        let o = Overlap::new(&all_same(4), (&m, &g), (&m, &g), 1e-10).unwrap();
        let (one, two) = (whole(4, true), split_at(4, 1, [true, false]));
        let e = equalise(&o, (&two, &one), &[1e5, 1.05e5], 1e5, &g.cell_volume);
        assert_eq!(e.p0, vec![1e5]);
        assert_eq!(e.factor[0], 1.0);
        assert!((e.factor[2] - 1.0 / 1.05).abs() < 1e-15);
        assert!((e.jump - 0.05).abs() < 1e-12);
    }

    #[test]
    fn an_event_that_names_the_wrong_regions_is_refused() {
        let mut ev: crate::bundle::Event = serde_json::from_value(serde_json::json!({
            "index": 0, "theta": 1.0, "from": 0, "to": 1,
            "regions_split": [["a", "b"]]
        }))
        .unwrap();
        let (one, two) = (whole(4, true), split_at(4, 1, [true, false]));
        assert!(check_event(&ev, &one, &two).is_ok());
        let e = check_event(&ev, &two, &one).unwrap_err();
        assert!(format!("{e}").contains("two regions before"), "{e}");
        ev.regions_split.clear();
        ev.regions_joined = vec![["a".into(), "b".into()]];
        assert!(check_event(&ev, &two, &one).is_ok());
    }
}
