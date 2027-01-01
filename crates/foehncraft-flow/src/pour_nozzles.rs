//! Nozzles inside the mesh (step 42, PO5, `[[vof.nozzle]]`): liquid that
//! comes out of short tubes in any place and direction, also moving, into a
//! volume-of-fluid flow.
//!
//! A nozzle has no faces of the mesh. Its tube is a set of cells, each with
//! its share χ of the tube:
//!
//! 1. the liquid comes from a volume source in the closed end of the tube,
//!    as the injection of Xia, Lu, Dabiri & Tryggvason (2018, Rapid
//!    Prototyp. J. 24, arXiv 1711.05940). The source is in the continuity of
//!    the volume and in the equation of α, which stay conservative: the
//!    volume of the liquid grows by the integral of the source to rounding;
//! 2. in the tube and its wall the velocity is given, as the penalised
//!    bodies of Angot, Bruneau & Fabrie (1999, Numer. Math. 81): the force
//!    K χ ρ V/Δt (u_t − u), implicit. In the wall u_t is the velocity of the
//!    nozzle, inside that of the nozzle and of the flow, which rises from 0
//!    at the closed end over the cells of the source. So the liquid has one
//!    way out, the opening, and takes the speed and the direction of the
//!    nozzle with it.
//!
//! ```text
//!        __________      closed end, 1.5 cells
//!       |  |    |  |
//!       |  | S  |  |     source, 3 cells: the flow starts
//!       |  |    |  |
//!       |  | |  |  |     plug, 2 cells: the speed of the opening
//!       |__| v  |__|
//!    wall, 1.5 cells
//! ```
//!
//! The keys are those of `[[nozzle]]` of a particle case
//! ([`foehncraft_sph::nozzle::Nozzle`]), with the same meaning.

use crate::diag::{self, Diagnostic};
use crate::simplec::Flow;
use crate::spray::MomentumSource;
use anyhow::{Context, Result};
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_sph::nozzle::{Mouths, Nozzle, Opening, Rate, Track, Way};
use rayon::prelude::*;
use std::path::Path;

/// Thickness of the wall and of the closed end, depth of the plug and of the
/// source (cells).
const WALL: f64 = 1.5;
const PLUG: f64 = 2.0;
const SOURCE: f64 = 3.0;
/// Strength of the force that gives the velocity, over ρ V/Δt. Ten times as
/// much gives a wavy layer below a nozzle that moves (17 % between its
/// highest and its lowest place).
const FORCING: f64 = 20.0;
/// The same while the nozzle is shut, and always behind the plug (source and
/// closed end), for a nozzle that stands. A pool or a thread that hangs on
/// the opening pulls at the liquid in the tube as hard as gravity does: with
/// `FORCING` a shut tube ran empty over a slow pool, and a tube that pours
/// let air in through its closed end (9 % of the honey of a pool).
const HELD: f64 = 1e4;
/// The same for a nozzle on its way. 1e3 and 1e4 spread the coefficients of
/// the pressure equation so far that its multigrid (single precision) lost
/// its positive sign below a nozzle that moves.
const HELD_MOVING: f64 = 100.0;
/// Share of the liquid in the wall of a tube that goes back to the source in
/// a step. A tube that moves through the cells leaves some of its liquid in
/// them (up to a tenth of a pour), which a wall does not hold. The step that
/// takes it out is the one after next, so more than a third would swing.
const SOAKED: f64 = 0.25;
/// Fewest cells across an opening.
const ACROSS: f64 = 4.0;
/// Share of what the flow is behind (or ahead of) its integral that a step
/// makes up for.
const CATCH_UP: f64 = 0.1;

fn bad(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::VOF_CONFIG, msg.into()).key("vof.nozzle".to_string()))
}

fn wrong(e: foehncraft_sph::Error) -> anyhow::Error {
    bad(format!("[[vof.nozzle]] {}", e.message))
}

/// The path files relative to the folder of the case.
pub fn resolve_paths(list: &mut [Nozzle], dir: &Path) {
    for n in list {
        if let Some(Track::File(f)) = &mut n.path {
            *f = dir.join(&*f);
        }
    }
}

/// What `[[vof.nozzle]]` does not go with (VOF001).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    if case.vof.nozzle.is_empty() {
        return Ok(());
    }
    let refuse = |c: bool, m: &str| {
        if c {
            Err(bad(format!("[[vof.nozzle]] {m}")))
        } else {
            Ok(())
        }
    };
    refuse(case.time.is_none(), "needs a transient case, `[time]`")?;
    refuse(
        !case.run.ranks.is_empty() || case.run.rank_count > 1,
        "does not run on MPI ranks yet",
    )?;
    refuse(
        case.mesh_motion.is_some() || !case.sliding.is_empty() || case.engine.is_some(),
        "needs a mesh at rest: the nozzles move by their `path`",
    )?;
    refuse(
        !case.sph.is_empty() || crate::spray::parcels(case) || !case.two_fluid.is_empty(),
        "does not go with [sph], a spray or the two-fluid model",
    )?;
    refuse(
        case.vof.phase_change.is_some(),
        "does not go with a phase change",
    )?;
    let liquid = &case.vof.phase[0];
    refuse(
        liquid.density < case.vof.phase[1].density,
        "pours the first phase: put the liquid first",
    )?;
    for (k, n) in case.vof.nozzle.iter().enumerate() {
        refuse(
            case.vof.nozzle[..k].iter().any(|o| o.name == n.name),
            &format!("two nozzles are named `{}`", n.name),
        )?;
        refuse(
            n.fluid.as_ref().is_some_and(|f| *f != liquid.name),
            &format!(
                "`{}`: `fluid` is the first phase, `{}`",
                n.name, liquid.name
            ),
        )?;
        Rate::new(&n.name, &n.flow).map_err(wrong)?;
    }
    Ok(())
}

/// The shape of an opening, as half widths (m).
#[derive(Debug, Clone, Copy)]
enum Hole {
    Gap(f64),
    Disc(f64),
    Slot(f64, f64),
}

impl Hole {
    fn of(n: &Nozzle, planar: bool) -> Result<Self> {
        let need = |what: &str, v: Option<f64>| match v {
            Some(v) if v.is_finite() && v > 0.0 => Ok(0.5 * v),
            _ => Err(bad(format!(
                "[[vof.nozzle]] `{}`: the opening needs a positive `{what}`",
                n.name
            ))),
        };
        let (hole, unused) = match n.shape {
            Opening::Round => {
                let r = need("diameter", n.diameter)?;
                let h = if planar { Self::Gap(r) } else { Self::Disc(r) };
                (h, n.length.is_some() || n.width.is_some())
            }
            Opening::Slot => {
                let w = need("width", n.width)?;
                let h = if planar {
                    Self::Gap(w)
                } else {
                    Self::Slot(need("length", n.length)?, w)
                };
                (h, n.diameter.is_some())
            }
        };
        if unused {
            return Err(bad(format!(
                "[[vof.nozzle]] `{}`: a round opening has a `diameter`, a slot a `length` and a `width`",
                n.name
            )));
        }
        Ok(hole)
    }

    /// Area (m²; of a gap its width).
    fn area(self) -> f64 {
        match self {
            Self::Gap(a) => 2.0 * a,
            Self::Disc(r) => std::f64::consts::PI * r * r,
            Self::Slot(a, b) => 4.0 * a * b,
        }
    }

    /// The smallest width.
    fn width(self) -> f64 {
        match self {
            Self::Gap(a) | Self::Disc(a) => 2.0 * a,
            Self::Slot(a, b) => 2.0 * a.min(b),
        }
    }

    /// The largest distance of a point of it from the centre.
    fn reach(self) -> f64 {
        match self {
            Self::Gap(a) | Self::Disc(a) => a,
            Self::Slot(a, b) => a.hypot(b),
        }
    }

    /// The share of a cell of the size `d` at (a, b) inside of it, made
    /// wider by `more`.
    fn share(self, a: f64, b: f64, more: f64, d: f64) -> f64 {
        let in_ = |q: f64| ((q + more) / d + 0.5).clamp(0.0, 1.0);
        match self {
            Self::Gap(w) => in_(w - a.abs()),
            Self::Disc(r) => in_(r - a.hypot(b)),
            Self::Slot(l, w) => in_(l - a.abs()) * in_(w - b.abs()),
        }
    }
}

struct One {
    name: String,
    rate: Rate,
    way: Way,
    mouths: Mouths,
    hole: Hole,
}

/// A cell of a tube.
#[derive(Debug, Clone, Copy)]
struct Share {
    cell: u32,
    /// The part of the cell in the tube with its wall, and in the liquid of
    /// the tube.
    tube: f64,
    liquid: f64,
    /// The speed of the liquid over that of the opening, times its part.
    speed: f64,
    /// The weight of the source (m²: the sum is the area of the opening).
    source: f64,
    /// Behind the plug: the source and the closed end.
    deep: bool,
}

/// The nozzles of a run.
pub struct Nozzles {
    list: Vec<One>,
    centres: Vec<[f64; 3]>,
    volume: Vec<f64>,
    size: Vec<f64>,
    density: f64,
    gravity: [f64; 3],
    /// Depth of a run in two dimensions (m), 1 in three.
    depth: f64,
}

/// What the nozzles do in the fluxes of a step.
#[derive(Debug, Clone, Default)]
pub(crate) struct Flows {
    /// Liquid that the sources give, per cell volume and time (1/s).
    pub(crate) rate: Vec<f64>,
    /// Liquid that leaves the wall of a tube for its source; air takes its
    /// place (1/s).
    pub(crate) soaked: Vec<f64>,
    /// Flow of each nozzle, and what its wall gives back (m³/s).
    pub(crate) now: Vec<f64>,
    pub(crate) back: Vec<f64>,
}

/// The source of the nozzles in the volume of fluid ([`crate::vof::Vof`]).
#[derive(Debug, Clone, Default)]
pub struct Pour {
    /// In the fluxes of now, and in those of the step that follows.
    pub(crate) flows: Flows,
    pub(crate) next: Option<Flows>,
    /// What each has poured (m³).
    pub(crate) poured: Vec<f64>,
    /// The parts of the cells in the liquid of the tubes.
    pub(crate) inside: Vec<(u32, f64)>,
    /// The parts of the cells in the walls of the tubes.
    walls: Vec<(u32, f64)>,
    /// The cells that a nozzle holds (tube with its wall).
    held: Vec<bool>,
}

impl Pour {
    /// Nozzles that have poured nothing yet.
    pub(crate) fn new(nozzles: usize, cells: usize) -> Self {
        Self {
            flows: Flows {
                rate: vec![0.0; cells],
                soaked: vec![0.0; cells],
                now: vec![0.0; nozzles],
                back: vec![0.0; nozzles],
            },
            next: None,
            poured: vec![0.0; nozzles],
            inside: Vec::new(),
            walls: Vec::new(),
            held: vec![false; cells],
        }
    }

    /// True for a cell that a nozzle holds.
    pub(crate) fn holds(&self, cell: usize) -> bool {
        self.held[cell]
    }

    /// Before α moves over `dt`: a wall gives no more than half of what it
    /// still has. The source has counted on the rest, so the nozzle has
    /// poured that much more and the next steps pour less.
    pub(crate) fn limit(&mut self, alpha: &[f64], volume: &[f64], dt: f64) {
        let Flows { soaked, back, .. } = &mut self.flows;
        let mut missing = 0.0;
        for ((w, a), v) in soaked.iter_mut().zip(alpha).zip(volume) {
            let most = 0.5 * a.max(0.0) / dt;
            if *w > most {
                missing += (*w - most) * v * dt;
                *w = most;
            }
        }
        let all: f64 = back.iter().sum();
        if missing > 0.0 && all > 0.0 {
            for (p, b) in self.poured.iter_mut().zip(back.iter()) {
                *p += missing * b / all;
            }
        }
    }

    /// After α has moved over `dt` with the fluxes of now.
    pub(crate) fn moved(&mut self, dt: f64) {
        for (p, q) in self.poured.iter_mut().zip(&self.flows.now) {
            *p += q * dt;
        }
        if let Some(next) = self.next.take() {
            self.flows = next;
        }
    }

    /// The volume of the liquid that stands in the walls of the tubes.
    pub(crate) fn soaked(&self, alpha: &[f64], volume: &[f64]) -> f64 {
        (self.walls.iter())
            .map(|&(c, w)| in_wall(alpha[c as usize], w) * volume[c as usize])
            .sum()
    }

    /// The volume of the liquid in the tubes.
    pub(crate) fn held(&self, alpha: &[f64], volume: &[f64]) -> f64 {
        (self.inside.iter())
            .map(|&(c, s)| s * alpha[c as usize] * volume[c as usize])
            .sum()
    }
}

/// The share of a cell that is liquid in the wall of a tube, when the wall
/// takes the share `wall`: what does not fit beside it.
fn in_wall(alpha: f64, wall: f64) -> f64 {
    (alpha - (1.0 - wall)).max(0.0)
}

impl Nozzles {
    /// The nozzles of a case, if it has some.
    pub fn of(case: &crate::case::FlowCase, mesh: &Mesh, geo: &Geometry) -> Result<Option<Self>> {
        if case.vof.nozzle.is_empty() {
            return Ok(None);
        }
        let (lo, hi) = mesh.bounding_box();
        let planar = crate::case::dimension(case) == 2;
        let depth = if planar { hi[2] - lo[2] } else { 1.0 };
        let gravity = case.gravity.as_ref().map_or([0.0; 3], |g| g.vector);
        let list: Vec<One> = (case.vof.nozzle.iter())
            .map(|n| {
                Ok(One {
                    name: n.name.clone(),
                    rate: Rate::new(&n.name, &n.flow).map_err(wrong)?,
                    way: Way::new(n, Path::new("")).map_err(wrong)?,
                    mouths: Mouths::new(n, if planar { 2 } else { 3 }, gravity).map_err(wrong)?,
                    hole: Hole::of(n, planar)?,
                })
            })
            .collect::<Result<_>>()?;
        let nc = mesh.n_cells;
        let volume = geo.cell_volume[..nc].to_vec();
        let size = (volume.iter())
            .map(|v| if planar { (v / depth).sqrt() } else { v.cbrt() })
            .collect();
        Ok(Some(Self {
            list,
            centres: geo.cell_centroid[..nc].to_vec(),
            volume,
            size,
            density: case.vof.phase[0].density,
            gravity,
            depth,
        }))
    }

    /// Number of the nozzles.
    pub fn len(&self) -> usize {
        self.list.len()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.list.is_empty()
    }

    /// The tube of an opening of the nozzle `n` about `at`.
    fn tube(&self, n: &One, at: [f64; 3]) -> Result<Vec<Share>> {
        let from = |x: &[f64; 3]| [0, 1, 2].map(|d| x[d] - at[d]);
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let m = &n.mouths;
        // the cells at the opening give the thickness of the tube
        let near = |c: &usize| {
            let r = from(&self.centres[*c]);
            // (in a plane the distance along z is the same for all)
            dot(r, r)
        };
        let c = (0..self.centres.len())
            .into_par_iter()
            .min_by(|a, b| near(a).total_cmp(&near(b)).then(a.cmp(b)))
            .context("a mesh without cells")?;
        let d = self.size[c];
        if n.hole.width() < ACROSS * d {
            return Err(bad(format!(
                "[[vof.nozzle]] `{}`: the opening is {:.3e} m wide, its cells {d:.3e} m: it needs at least {ACROSS} cells across",
                n.name,
                n.hole.width()
            )));
        }
        let length = (PLUG + SOURCE) * d;
        let reach = (n.hole.reach() + 2.0 * WALL * d).hypot(length + 2.0 * WALL * d);
        let part = |x: f64| (x / d + 0.5).clamp(0.0, 1.0);
        let out: Vec<Share> = (self.centres.par_iter().enumerate())
            .filter_map(|(c, x)| {
                let r = from(x);
                if r[0].abs() > reach || r[1].abs() > reach {
                    return None;
                }
                let (s, a, b) = (-dot(r, m.direction), dot(r, m.along), dot(r, m.across));
                let out = part(s);
                let tube = n.hole.share(a, b, WALL * d, d) * out * part(length + WALL * d - s);
                if tube <= 0.0 {
                    return None;
                }
                let inner = n.hole.share(a, b, 0.0, d);
                // the speed falls from that of the opening to 0 over the
                // cells of the source; its fall is the source
                let (from_, to) = (PLUG * d, length);
                let fall = ((s + 0.5 * d).min(to) - (s - 0.5 * d).max(from_)).max(0.0) / d;
                let speed = ((to - s) / (to - from_)).clamp(0.0, 1.0);
                Some(Share {
                    cell: c as u32,
                    tube,
                    liquid: inner * out * part(length - s),
                    speed: inner * speed,
                    source: self.volume[c] * inner * fall / (to - from_) / self.depth,
                    deep: s > from_,
                })
            })
            .collect();
        let area: f64 = out.iter().map(|s| s.source).sum();
        if (area / n.hole.area() - 1.0).abs() > 0.2 {
            return Err(bad(format!(
                "[[vof.nozzle]] `{}`: its tube at ({:.4}, {:.4}, {:.4}) is not in the mesh: the mesh must go on {:.3e} m behind the opening, with cells as wide as high",
                n.name,
                at[0],
                at[1],
                at[2],
                length + WALL * d
            )));
        }
        Ok(out)
    }

    /// The centres of the openings of a nozzle at a time.
    fn openings<'a>(&self, n: &'a One, t: f64) -> impl Iterator<Item = [f64; 3]> + 'a {
        let at = n.way.at(t);
        (n.mouths.centres.iter()).map(move |c| [0, 1, 2].map(|d| at[d] + c[d]))
    }

    /// Fills the tubes at the start: α per cell.
    pub fn fill(&self, alpha: &mut [f64]) -> Result<()> {
        for n in &self.list {
            for at in self.openings(n, 0.0) {
                for s in self.tube(n, at)? {
                    let a = &mut alpha[s.cell as usize];
                    *a = a.max(s.liquid);
                }
            }
        }
        Ok(())
    }

    /// Before a step of the flow from `t0` over `dt`: the source and the
    /// velocity of the tubes at its end.
    pub fn before_step(&self, fl: &mut Flow, t0: f64, dt: f64) -> Result<()> {
        if fl.reference_cell.is_some() {
            return Err(bad(
                "[[vof.nozzle]] needs a boundary that lets the air out (a pressure outlet)",
            ));
        }
        let t1 = t0 + dt;
        let nc = self.centres.len();
        let alpha = (fl.vof.as_deref()).map_or_else(Vec::new, |v| v.alpha_host.clone());
        let pour = (fl.vof.as_deref_mut())
            .and_then(|v| v.pour.as_mut())
            .context("nozzles without [vof]")?;
        let (mut rate, mut soaked) = (vec![0.0; nc], vec![0.0; nc]);
        let mut given: Vec<(f64, [f64; 3], f64)> = vec![(0.0, [0.0; 3], FORCING); nc];
        let mut now = Vec::with_capacity(self.list.len());
        let mut given_back = vec![0.0; self.list.len()];
        pour.inside.clear();
        pour.walls.clear();
        let mut tubes: Vec<Vec<Vec<Share>>> = Vec::with_capacity(self.list.len());
        // the part of a cell that is liquid of any tube: where tubes touch,
        // the wall of one holds no liquid of the other back
        let mut bore = vec![0.0f64; nc];
        for n in &self.list {
            let of = (self.openings(n, t1))
                .map(|at| self.tube(n, at))
                .collect::<Result<Vec<_>>>()?;
            for s in of.iter().flatten() {
                bore[s.cell as usize] = bore[s.cell as usize].max(s.liquid);
            }
            tubes.push(of);
        }
        for (k, n) in self.list.iter().enumerate() {
            let openings = n.mouths.centres.len() as f64;
            // what comes out over the next step: the flow, and a part of
            // what is missing to its integral
            let of_case = |t: f64| n.rate.sum(t) / self.density * self.depth * openings;
            let done = pour.poured[k] + pour.flows.now[k] * dt;
            let q = (of_case(t1 + dt) - of_case(t1) + CATCH_UP * (of_case(t1) - done)) / dt;
            let q = q.max(0.0);
            let shut = of_case(t1 + dt) <= of_case(t1);
            now.push(q);
            let speed = q / openings / (n.hole.area() * self.depth);
            let (a, b) = (n.way.at(t0), n.way.at(t1));
            let moves = [0, 1, 2].map(|d| (b[d] - a[d]) / dt);
            let held = if moves == [0.0; 3] { HELD } else { HELD_MOVING };
            for tube in &tubes[k] {
                let whole: f64 = tube.iter().map(|s| s.source).sum();
                // liquid in the wall of the tube goes back to its source
                let mut back = 0.0;
                for s in tube {
                    let c = s.cell as usize;
                    let wall = (s.tube - bore[c]).max(0.0);
                    let r = SOAKED * in_wall(alpha[c], wall) / dt;
                    pour.walls.push((s.cell, wall));
                    if r > soaked[c] {
                        back += (r - soaked[c]) * self.volume[c];
                        soaked[c] = r;
                    }
                }
                given_back[k] += back;
                for s in tube {
                    let c = s.cell as usize;
                    rate[c] += (q / openings + back) * s.source / whole / self.volume[c];
                    if s.tube > given[c].0 {
                        let forcing = if shut || s.deep { held } else { FORCING };
                        let u =
                            [0, 1, 2].map(|d| moves[d] + speed * s.speed * n.mouths.direction[d]);
                        given[c] = (s.tube, u, forcing);
                    }
                    if s.liquid > 0.0 {
                        pour.inside.push((s.cell, s.liquid));
                    }
                }
            }
        }
        pour.next = Some(Flows {
            rate,
            soaked,
            now,
            back: given_back,
        });
        for (h, g) in pour.held.iter_mut().zip(&given) {
            *h = g.0 > 0.0;
        }
        let mut force = MomentumSource::default();
        for (c, (tube, u, forcing)) in given.iter().enumerate().filter(|(_, g)| g.0 > 0.0) {
            force.cells.push(c as u32);
            force.e.push([0.0; 3]);
            let beta = forcing * tube * self.density * self.volume[c] / dt;
            force.beta.push(beta);
            // the force also bears the weight of what is in the cell:
            // without it the liquid sinks out of a nozzle that is shut
            let weight = alpha[c] * self.density * self.volume[c];
            force
                .ustar
                .push([0, 1, 2].map(|d| u[d] - weight * self.gravity[d] / beta));
        }
        fl.spray_momentum = Some(force);
        Ok(())
    }
}
