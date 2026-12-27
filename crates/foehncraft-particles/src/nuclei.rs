//! The nuclei of cavitation as Lagrangian bubble parcels (step 36, stage
//! CV7): the micrometre bubbles that a real liquid carries, moved through
//! the mesh with added mass, pressure gradient, drag, buoyancy and lift,
//! while the radius of each follows the equation of Keller and Miksis in the
//! pressure it meets ([`foehncraft_kernels::nucleus`]).
//!
//! A parcel stands for `weight` equal nuclei. The nuclei act one way: the
//! liquid does not feel them while they are small. A bubble that outgrows a
//! share of its cell can be taken out ([`Nuclei::take_large`]) and handed to
//! the vapour phase of the two-fluid model, and vapour that has condensed to
//! small bubbles can come back as parcels ([`Nuclei::add`]); the flow solver
//! keeps the books of both ways.
//!
//! The parcels move in parallel; each depends on the liquid and on its own
//! state only, and its random numbers are keyed by its identity, so the
//! result does not depend on the number of threads.

use anyhow::{Result, bail};
use foehncraft_core::exact::ExactSumIter;
use foehncraft_core::rng::{self, stream};
use foehncraft_kernels::nucleus as kn;
use foehncraft_mesh::geometry::Geometry;
use foehncraft_mesh::locate::{Locator, Position, TrackEnd};
use foehncraft_mesh::mesh::Mesh;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

const PI: f64 = std::f64::consts::PI;

fn kappa() -> f64 {
    1.4
}
fn sound() -> f64 {
    1500.0
}
fn reference() -> f64 {
    101_325.0
}
fn per_parcel() -> f64 {
    1.0
}
fn tolerance() -> f64 {
    1e-4
}
fn event() -> f64 {
    1e-4
}
fn max_parcels() -> usize {
    2_000_000
}
fn yes() -> bool {
    true
}

/// `[nuclei]`: the nuclei of cavitation as bubble parcels (step 36, CV7).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct NucleiSection {
    /// Nuclei per m³ of liquid, at the start and at the inlets.
    pub concentration: f64,
    /// The diameters of the nuclei (m) at rest at `reference_pressure`: one
    /// or several.
    pub diameters: Vec<f64>,
    /// The share of each diameter in the number of nuclei (default: equal);
    /// they are scaled to the sum 1.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub shares: Vec<f64>,
    /// Nuclei that one parcel stands for (default 1).
    #[serde(default = "per_parcel")]
    pub nuclei_per_parcel: f64,
    /// The pressure (Pa, absolute) at which the nuclei have their diameter
    /// (default 101325): it sets the mass of gas in each.
    #[serde(default = "reference")]
    pub reference_pressure: f64,
    /// Surface tension of the liquid (N/m).
    pub surface_tension: f64,
    /// Vapour pressure (Pa, absolute); default: that of
    /// `[two_fluid.cavitation]` at the start.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_pressure: Option<f64>,
    /// Speed of sound of the liquid (m/s, default 1500): the sound a
    /// collapse radiates damps the rebound.
    #[serde(default = "sound")]
    pub sound_speed: f64,
    /// Polytropic exponent of the gas in the bubble (default 1.4,
    /// adiabatic; 1 for a slow, isothermal growth).
    #[serde(default = "kappa")]
    pub polytropic_exponent: f64,
    /// Lift coefficient C_L of (u − u_b) × ω (default 0: no lift).
    #[serde(default)]
    pub lift: f64,
    /// Fill the domain with nuclei at the start (default true).
    #[serde(default = "yes")]
    pub fill: bool,
    /// The diameter (m, default 1e-4) beyond which a nucleus counts as a
    /// cavitation event: a bubble one can see.
    #[serde(default = "event")]
    pub event_diameter: f64,
    /// A bubble larger than this diameter (m) leaves the run and counts as
    /// a cavity (default: none). Without `[nuclei.hybrid]` the liquid does
    /// not feel the bubbles, and one that stays in a low pressure grows
    /// larger than the channel.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cavity_diameter: Option<f64>,
    /// Relative tolerance of a step of the bubble equation (default 1e-4).
    #[serde(default = "tolerance")]
    pub tolerance: f64,
    /// The most parcels in the domain (default 2 000 000).
    #[serde(default = "max_parcels")]
    pub max_parcels: usize,
    /// Write the paths of about so many parcels to `nuclei_paths.csv`
    /// (default 0), evenly picked from those that fill the domain; of those
    /// that enter later the same share.
    #[serde(default)]
    pub paths: u64,
    /// Write the parcels every so many steps (default 0: at the end only).
    #[serde(default)]
    pub write_every: usize,
    /// Hand large bubbles to the vapour phase of `[two_fluid.cavitation]`
    /// and take small ones back (default: the nuclei stay parcels).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hybrid: Option<HybridSection>,
}

fn to_vapour() -> f64 {
    0.1
}
fn from_vapour() -> f64 {
    0.05
}
fn smoothing() -> f64 {
    10.0
}

/// `[nuclei.hybrid]`: the exchange with the vapour phase.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HybridSection {
    /// A bubble that has cavitated (grown beyond the critical radius of
    /// its gas) goes to the vapour phase when its diameter exceeds this
    /// share of the size V^⅓ of its cell (default 0.1).
    #[serde(default = "to_vapour")]
    pub to_vapour: f64,
    /// The condensing vapour of a cell comes back as a parcel when the
    /// diameter of its bubbles falls below this share of V^⅓ (default 0.05),
    /// or below the mean diameter of the nuclei, whose gas then holds them
    /// up; 0: never.
    #[serde(default = "from_vapour")]
    pub from_vapour: f64,
    /// The time steps (default 10, at least 1) over which the liquid makes
    /// room for a bubble that goes to the vapour phase and fills the room of
    /// one that comes back: the parcels take no room, and their volume given
    /// to the continuity in one step makes a pulse of pressure.
    #[serde(default = "smoothing")]
    pub smoothing_steps: f64,
}

impl NucleiSection {
    /// The ranges of the values.
    pub fn validate(&self) -> Result<()> {
        let pos = |x: f64| x > 0.0 && x.is_finite();
        for (key, v) in [
            ("concentration", self.concentration),
            ("nuclei_per_parcel", self.nuclei_per_parcel),
            ("reference_pressure", self.reference_pressure),
            ("surface_tension", self.surface_tension),
            ("sound_speed", self.sound_speed),
            ("polytropic_exponent", self.polytropic_exponent),
            ("event_diameter", self.event_diameter),
            ("tolerance", self.tolerance),
            ("vapour_pressure", self.vapour_pressure.unwrap_or(1.0)),
            ("cavity_diameter", self.cavity_diameter.unwrap_or(1.0)),
        ] {
            if !pos(v) {
                bail!("[nuclei] {key} {v} must be > 0");
            }
        }
        if self.diameters.is_empty() || !self.diameters.iter().all(|d| pos(*d)) {
            bail!("[nuclei] diameters needs one or more diameters > 0 (m)");
        }
        if !self.shares.is_empty()
            && (self.shares.len() != self.diameters.len()
                || self.shares.iter().any(|s| !(*s >= 0.0 && s.is_finite()))
                || self.shares.iter().sum::<f64>() <= 0.0)
        {
            bail!(
                "[nuclei] shares needs one number >= 0 for each of the {} diameters, not all 0",
                self.diameters.len()
            );
        }
        if self.polytropic_exponent < 1.0 {
            bail!(
                "[nuclei] polytropic_exponent {} must be at least 1 (isothermal)",
                self.polytropic_exponent
            );
        }
        if !self.lift.is_finite() {
            bail!("[nuclei] lift {} must be finite", self.lift);
        }
        if self.hybrid.is_some() && self.cavity_diameter.is_some() {
            bail!(
                "[nuclei] cavity_diameter does not go with [nuclei.hybrid]: large bubbles become vapour there"
            );
        }
        if let Some(h) = &self.hybrid {
            if !(h.smoothing_steps >= 1.0 && h.smoothing_steps.is_finite()) {
                bail!(
                    "[nuclei.hybrid] smoothing_steps {} must be at least 1",
                    h.smoothing_steps
                );
            }
            if !(pos(h.to_vapour) && h.to_vapour <= 1.0) {
                bail!(
                    "[nuclei.hybrid] to_vapour {} must be in (0, 1]",
                    h.to_vapour
                );
            }
            if !(h.from_vapour >= 0.0 && h.from_vapour < h.to_vapour) {
                bail!(
                    "[nuclei.hybrid] from_vapour {} must be in [0, to_vapour = {}), so that a \
                     bubble does not go back and forth",
                    h.from_vapour,
                    h.to_vapour
                );
            }
        }
        Ok(())
    }

    fn radius(&self, u: f64) -> f64 {
        let total: f64 = if self.shares.is_empty() {
            self.diameters.len() as f64
        } else {
            self.shares.iter().sum()
        };
        let mut left = u * total;
        for (i, d) in self.diameters.iter().enumerate() {
            left -= self.shares.get(i).copied().unwrap_or(1.0);
            if left < 0.0 {
                return 0.5 * d;
            }
        }
        0.5 * self.diameters[self.diameters.len() - 1]
    }

    /// The number-averaged radius of a nucleus (m).
    pub fn mean_radius(&self) -> f64 {
        let (mut s, mut n) = (0.0, 0.0);
        for (i, d) in self.diameters.iter().enumerate() {
            let w = self.shares.get(i).copied().unwrap_or(1.0);
            s += 0.5 * d * w;
            n += w;
        }
        s / n
    }
}

/// The liquid that carries the nuclei, per cell.
pub struct Liquid<'a> {
    /// Velocity (m/s).
    pub u: &'a [[f64; 3]],
    /// Its gradient ∂u_i/∂x_j as `[i][j]` (1/s).
    pub grad_u: &'a [[[f64; 3]; 3]],
    /// Absolute static pressure (Pa); with gravity it holds the weight of
    /// the liquid.
    pub p: &'a [f64],
    /// Its gradient (Pa/m).
    pub grad_p: &'a [[f64; 3]],
    /// The share of the cell that is liquid; empty: all of it.
    pub fraction: &'a [f64],
    /// The volume flow through each boundary face out of the domain (m³/s).
    pub outflow: &'a [f64],
}

/// What a boundary does with a nucleus.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NucleusRule {
    /// The nuclei enter with the liquid here.
    Inlet,
    /// They leave.
    Escape,
    /// They slide along it.
    Slide,
}

/// The mesh as the nuclei need it.
pub struct Domain<'a> {
    /// Mesh.
    pub mesh: &'a Mesh,
    /// Geometry.
    pub geo: &'a Geometry,
    /// Walk through the cells.
    pub loc: &'a Locator<'a>,
}

/// A parcel of `weight` equal nuclei.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Nucleus {
    /// Identity.
    pub id: u64,
    /// Position (m).
    pub x: [f64; 3],
    /// Cell.
    pub cell: usize,
    /// Velocity (m/s).
    pub v: [f64; 3],
    /// Reference radius R₀ (m).
    pub r0: f64,
    /// ln(R/R₀).
    pub y: f64,
    /// Ṙ (m/s).
    pub w: f64,
    /// The pressure (Pa) it saw last.
    pub p: f64,
    /// The step (s) of the bubble equation.
    pub h: f64,
    /// Nuclei in the parcel.
    pub weight: f64,
    /// The largest radius so far (m).
    pub r_max: f64,
    /// The time of its release (s).
    pub born: f64,
}

impl Nucleus {
    /// The radius (m).
    pub fn radius(&self) -> f64 {
        self.r0 * self.y.exp()
    }

    /// The volume (m³) of the nuclei of the parcel.
    pub fn volume(&self) -> f64 {
        self.weight * 4.0 / 3.0 * PI * self.radius().powi(3)
    }
}

/// The sums over a run (nuclei, not parcels).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct NucleiTotals {
    /// Nuclei released, at the start and at the inlets.
    pub released: f64,
    /// Nuclei that came back from the vapour phase.
    pub returned: f64,
    /// Nuclei that left through the boundaries.
    pub escaped: f64,
    /// Nuclei handed to the vapour phase.
    pub handed: f64,
    /// Nuclei that outgrew `cavity_diameter`.
    pub cavities: f64,
    /// Nuclei whose track or bubble equation failed.
    pub lost: f64,
    /// Nuclei that grew beyond `event_diameter`.
    pub events: f64,
    /// The largest radius of a nucleus over the run (m).
    pub radius_max: f64,
    /// Volume (m³) handed to the vapour phase and taken back.
    pub handed_volume: f64,
    /// See `handed_volume`.
    pub returned_volume: f64,
    /// Steps of the bubble equation.
    pub bubble_steps: u64,
    /// The sizes of `diameters`, one entry each.
    pub sizes: Vec<SizeTotals>,
}

/// The nuclei of one size over a run.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct SizeTotals {
    /// Diameter at `reference_pressure` (m).
    pub diameter: f64,
    /// The pressure (Pa) below which a bubble of this size has no radius at
    /// rest and grows without limit (Blake).
    pub critical_pressure: f64,
    /// Its diameter there (m).
    pub critical_diameter: f64,
    /// Nuclei released.
    pub released: f64,
    /// Nuclei that grew beyond `critical_diameter`: they cavitate.
    pub activated: f64,
}

/// A bubble that left the parcels for the vapour phase.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Handed {
    /// Cell.
    pub cell: usize,
    /// Bubbles.
    pub number: f64,
    /// Their volume (m³).
    pub volume: f64,
}

#[derive(Serialize, Deserialize)]
struct Saved {
    parcels: Vec<Nucleus>,
    totals: NucleiTotals,
    time: f64,
    next_id: u64,
    carry: f64,
}

enum Fate {
    Flies(u32),
    Escaped(u32),
    Lost(u32),
}

/// The nuclei of a run.
#[derive(Debug)]
pub struct Nuclei {
    cfg: NucleiSection,
    medium: kn::Medium,
    gravity: [f64; 3],
    rules: Vec<NucleusRule>,
    /// Parcels, in the order of their identities.
    pub parcels: Vec<Nucleus>,
    /// Sums over the run.
    pub totals: NucleiTotals,
    /// Time (s).
    pub time: f64,
    next_id: u64,
    /// The part of a parcel the inlets still owe.
    carry: f64,
}

fn add_scaled(a: [f64; 3], s: f64, b: [f64; 3]) -> [f64; 3] {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    add_scaled(a, -1.0, b)
}

impl Nuclei {
    /// The nuclei of `cfg` in the liquid `medium` (its vapour pressure
    /// included), with a rule per boundary of the mesh.
    pub fn new(
        cfg: &NucleiSection,
        medium: kn::Medium,
        gravity: [f64; 3],
        rules: Vec<NucleusRule>,
    ) -> Result<Self> {
        cfg.validate()?;
        for d in &cfg.diameters {
            if kn::gas_pressure(&medium, 0.5 * d, cfg.reference_pressure) <= 0.0 {
                bail!(
                    "[nuclei] a nucleus of {d} m has no gas at reference_pressure {} Pa: the \
                     pressure must exceed the vapour pressure {} Pa less 4 sigma/d",
                    cfg.reference_pressure,
                    medium.p_v
                );
            }
        }
        let sizes = cfg
            .diameters
            .iter()
            .map(|&diameter| {
                let r0 = 0.5 * diameter;
                let pg0 = kn::gas_pressure(&medium, r0, cfg.reference_pressure);
                let (r, critical_pressure) = kn::critical(&medium, r0, pg0);
                SizeTotals {
                    diameter,
                    critical_pressure,
                    critical_diameter: 2.0 * r,
                    ..SizeTotals::default()
                }
            })
            .collect();
        Ok(Self {
            cfg: cfg.clone(),
            medium,
            gravity,
            rules,
            parcels: Vec::new(),
            totals: NucleiTotals {
                sizes,
                ..NucleiTotals::default()
            },
            time: 0.0,
            next_id: 0,
            carry: 0.0,
        })
    }

    /// The configuration.
    pub fn config(&self) -> &NucleiSection {
        &self.cfg
    }

    /// The liquid.
    pub fn medium(&self) -> &kn::Medium {
        &self.medium
    }

    fn uniform(id: u64, what: u64, n: u64) -> f64 {
        rng::uniform_keyed([stream::NUCLEI, id, what, n])
    }

    /// The entry of `diameters` with the radius `r0`.
    fn size_of(&self, r0: f64) -> Option<usize> {
        self.cfg.diameters.iter().position(|d| 0.5 * d == r0)
    }

    /// Puts a parcel of nuclei into the liquid, at rest in its pressure.
    fn release(&mut self, d: &Domain, l: &Liquid, pos: Position, born: f64) -> bool {
        if self.parcels.len() >= self.cfg.max_parcels {
            return false;
        }
        let id = self.next_id;
        self.next_id += 1;
        let r0 = self.cfg.radius(Self::uniform(id, 0, 0));
        let p = pressure(d, l, pos.cell, pos.x);
        let pg0 = kn::gas_pressure(&self.medium, r0, self.cfg.reference_pressure);
        let y = kn::equilibrium(&self.medium, r0, pg0, p);
        self.parcels.push(Nucleus {
            id,
            x: pos.x,
            cell: pos.cell,
            v: velocity(d, l, pos.cell, pos.x),
            r0,
            y,
            w: 0.0,
            p,
            h: 0.0,
            weight: self.cfg.nuclei_per_parcel,
            r_max: r0 * y.exp(),
            born,
        });
        self.totals.released += self.cfg.nuclei_per_parcel;
        if let Some(s) = self.size_of(r0) {
            let size = &mut self.totals.sizes[s];
            size.released += self.cfg.nuclei_per_parcel;
            // it starts at its critical radius and grows on from there
            if p <= size.critical_pressure {
                size.activated += self.cfg.nuclei_per_parcel;
            }
        }
        true
    }

    /// Fills the liquid with nuclei (`fill`), evenly by volume. Returns
    /// `false` when `max_parcels` cut the filling short.
    pub fn fill(&mut self, d: &Domain, l: &Liquid) -> bool {
        if !self.cfg.fill {
            return true;
        }
        let per = self.cfg.concentration / self.cfg.nuclei_per_parcel;
        // the parcels due up to and with each cell, shifted by a random
        // part of one so that the mean is right in a small domain
        let mut due = Self::uniform(u64::MAX, 1, 0);
        let mut whole = true;
        for c in 0..d.mesh.n_cells {
            let share = l.fraction.get(c).copied().unwrap_or(1.0).clamp(0.0, 1.0);
            due += per * d.geo.cell_volume[c] * share;
            while due >= 1.0 {
                due -= 1.0;
                let pos = Self::random_point(d, c, self.next_id);
                whole &= self.release(d, l, pos, self.time);
                if !whole {
                    return false;
                }
            }
        }
        whole
    }

    /// A random point of cell `c`: from the box of its nodes by rejection.
    fn random_point(d: &Domain, c: usize, id: u64) -> Position {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for n in d.mesh.cell_nodes(c) {
            let x = d.mesh.points[n as usize];
            for k in 0..3 {
                lo[k] = lo[k].min(x[k]);
                hi[k] = hi[k].max(x[k]);
            }
        }
        for n in 0..200 {
            let x = std::array::from_fn(|k| {
                lo[k] + (hi[k] - lo[k]) * Self::uniform(id, 2, 3 * n + k as u64)
            });
            if let Some(p) = d.loc.position_in(c, x) {
                return p;
            }
        }
        d.loc.start(c)
    }

    /// Releases the nuclei that enter with the liquid during `dt`; each
    /// moves for the rest of the step from its moment of release. Returns
    /// the moments left (s) of the new parcels.
    fn enter(&mut self, d: &Domain, l: &Liquid, dt: f64) -> Vec<f64> {
        let mut faces = Vec::new();
        let mut sum = 0.0;
        for (b, rule) in d.mesh.boundaries.iter().zip(&self.rules) {
            if *rule != NucleusRule::Inlet {
                continue;
            }
            for f in b.range() {
                let q = -l.outflow[f - d.mesh.n_interior_faces()];
                if q > 0.0 {
                    sum += q;
                    faces.push((f, sum));
                }
            }
        }
        let mut left = Vec::new();
        if faces.is_empty() {
            return left;
        }
        self.carry += self.cfg.concentration * sum * dt / self.cfg.nuclei_per_parcel;
        while self.carry >= 1.0 {
            self.carry -= 1.0;
            let id = self.next_id;
            let u = Self::uniform(id, 3, 0) * sum;
            let i = faces.partition_point(|x| x.1 <= u).min(faces.len() - 1);
            let f = faces[i].0;
            let c = d.mesh.owner[f] as usize;
            // a point of the face: a triangle of its fan by area
            let xf = d.geo.face_centroid[f];
            let nodes = d.mesh.face(f);
            let pt = |k: usize| d.mesh.points[nodes[k % nodes.len()] as usize];
            let area = |k: usize| {
                let (a, b) = (sub(pt(k), xf), sub(pt(k + 1), xf));
                let x = [
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ];
                dot(x, x).sqrt()
            };
            let mut pick = Self::uniform(id, 3, 1) * (0..nodes.len()).map(&area).sum::<f64>();
            let mut k = 0;
            while k + 1 < nodes.len() && pick > area(k) {
                pick -= area(k);
                k += 1;
            }
            let (s, t) = (Self::uniform(id, 3, 2).sqrt(), Self::uniform(id, 3, 3));
            let x = add_scaled(
                add_scaled(xf, s * (1.0 - t), sub(pt(k), xf)),
                s * t,
                sub(pt(k + 1), xf),
            );
            let pos = inside(d, c, x);
            let rest = dt * Self::uniform(id, 3, 4);
            if !self.release(d, l, pos, self.time + dt - rest) {
                self.carry = 0.0;
                break;
            }
            left.push(rest);
        }
        left
    }

    /// Moves all nuclei over `dt` in the liquid `l`; new ones enter at the
    /// inlets.
    pub fn advance(&mut self, d: &Domain, l: &Liquid, dt: f64) {
        let old = self.parcels.len();
        let entered = self.enter(d, l, dt);
        let ev = 0.5 * self.cfg.event_diameter;
        let cavity = self.cfg.cavity_diameter.unwrap_or(f64::INFINITY);
        let mut parcels = std::mem::take(&mut self.parcels);
        let this = &*self;
        let fates: Vec<(Fate, bool, Option<usize>)> = parcels
            .par_iter_mut()
            .enumerate()
            .with_min_len(64)
            .map(|(i, p)| {
                let time = if i < old { dt } else { entered[i - old] };
                let size = this.size_of(p.r0);
                let r_c = size.map_or(f64::INFINITY, |s| {
                    0.5 * this.totals.sizes[s].critical_diameter
                });
                let before = p.r_max;
                let f = this.fly(d, l, p, time);
                (
                    f,
                    before < ev && p.r_max >= ev,
                    size.filter(|_| before < r_c && p.r_max >= r_c),
                )
            })
            .collect();
        let t = &mut self.totals;
        let mut keep = Vec::with_capacity(parcels.len());
        for (p, (fate, event, active)) in parcels.into_iter().zip(fates) {
            if let Some(s) = active {
                t.sizes[s].activated += p.weight;
            }
            if event {
                t.events += p.weight;
            }
            t.radius_max = t.radius_max.max(p.r_max);
            match fate {
                Fate::Flies(n) => {
                    t.bubble_steps += u64::from(n);
                    if 2.0 * p.radius() > cavity {
                        t.cavities += p.weight;
                    } else {
                        keep.push(p);
                    }
                }
                Fate::Escaped(n) => {
                    t.bubble_steps += u64::from(n);
                    t.escaped += p.weight;
                }
                Fate::Lost(n) => {
                    t.bubble_steps += u64::from(n);
                    t.lost += p.weight;
                }
            }
        }
        self.parcels = keep;
        self.time += dt;
    }

    /// One parcel over `dt`.
    fn fly(&self, d: &Domain, l: &Liquid, p: &mut Nucleus, dt: f64) -> Fate {
        let m = &self.medium;
        let pg0 = kn::gas_pressure(m, p.r0, self.cfg.reference_pressure);
        let mut left = dt;
        let mut steps = 0;
        let mut substeps = 0;
        while left > 0.0 {
            substeps += 1;
            if substeps > 10_000 {
                return Fate::Lost(steps);
            }
            let c = p.cell;
            let Some(from) = d.loc.position_in(c, p.x) else {
                return Fate::Lost(steps);
            };
            let g = &l.grad_u[c];
            // the liquid at a point of the cell; its acceleration is that
            // of the pressure, −∇p/ρ + g
            let at = |x: [f64; 3]| kn::Carrier {
                u: velocity(d, l, c, x),
                a: add_scaled(self.gravity, -1.0 / m.rho, l.grad_p[c]),
                curl: [g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]],
                g: self.gravity,
            };
            let here = at(p.x);
            let u = here.u;
            let r = p.radius();
            // half the time to flow through the cell with the faster of
            // the bubble and the liquid
            let through: f64 = d
                .mesh
                .cell_face_iter(c)
                .map(|(f, _)| {
                    let s = d.geo.face_area[f];
                    dot(s, u).abs().max(dot(s, p.v).abs())
                })
                .sum();
            let h = if through > 0.0 {
                left.min(d.geo.cell_volume[c] / through)
            } else {
                left
            };
            let slip = sub(u, p.v);
            // the midpoint rule: the liquid at half the way (a path through
            // a vortex with the velocity of its start would spiral out)
            let half = kn::motion(m, &here, p.v, r, p.w, self.cfg.lift, 0.5 * h).1;
            let mid = at(add_scaled(p.x, 0.5 * h, half));
            let (v, mean) = kn::motion(m, &mid, p.v, r, p.w, self.cfg.lift, h);
            p.v = v;
            let mut way = [mean[0] * h, mean[1] * h, mean[2] * h];
            let mut from = from;
            let mut gone = false;
            // the path, sliding along walls
            for bounce in 0..4 {
                let to = add_scaled(from.x, 1.0, way);
                let tr = d.loc.track(from, to);
                p.x = tr.position.x;
                p.cell = tr.position.cell;
                match tr.end {
                    TrackEnd::Reached => break,
                    TrackEnd::Boundary { face } => {
                        let rule = d
                            .mesh
                            .boundary_of(face)
                            .map_or(NucleusRule::Escape, |b| self.rules[b]);
                        let s = d.geo.face_area[face];
                        let s2 = dot(s, s);
                        if rule != NucleusRule::Slide {
                            gone = true;
                            break;
                        }
                        let cut = |x: [f64; 3]| add_scaled(x, -dot(x, s).max(0.0) / s2, s);
                        p.v = cut(p.v);
                        way = cut(std::array::from_fn(|k| way[k] * (1.0 - tr.fraction)));
                        from = inside(d, p.cell, p.x);
                        p.x = from.x;
                        if bounce == 3 {
                            break;
                        }
                    }
                    TrackEnd::Processor { .. } | TrackEnd::Lost => return Fate::Lost(steps),
                }
            }
            let pn = pressure(d, l, p.cell, p.x);
            let b = kn::advance(
                m,
                p.r0,
                pg0,
                kn::Bubble { y: p.y, w: p.w },
                h,
                [p.p, pn],
                dot(slip, slip),
                self.cfg.tolerance,
                p.h,
                200_000,
            );
            steps += b.steps;
            p.y = b.bubble.y;
            p.w = b.bubble.w;
            p.h = b.h;
            p.p = pn;
            p.r_max = p.r_max.max(p.r0 * b.y_max.exp());
            if !b.done || !p.y.is_finite() {
                return Fate::Lost(steps);
            }
            if gone {
                return Fate::Escaped(steps);
            }
            left -= h;
        }
        Fate::Flies(steps)
    }

    /// Takes the parcels out whose diameter exceeds `limit(cell)` and that
    /// have cavitated: grown beyond the critical radius of their gas
    /// ([`kn::critical`]). A nucleus at rest stays a parcel however fine
    /// the mesh is.
    pub fn take_large(&mut self, limit: impl Fn(usize) -> f64) -> Vec<Handed> {
        let mut out = Vec::new();
        let (m, p_ref) = (self.medium, self.cfg.reference_pressure);
        let t = &mut self.totals;
        self.parcels.retain(|p| {
            let r = p.radius();
            if 2.0 * r <= limit(p.cell)
                || r <= kn::critical(&m, p.r0, kn::gas_pressure(&m, p.r0, p_ref)).0
            {
                return true;
            }
            let volume = p.volume();
            t.handed += p.weight;
            t.handed_volume += volume;
            out.push(Handed {
                cell: p.cell,
                number: p.weight,
                volume,
            });
            false
        });
        out
    }

    /// Puts `number` bubbles of the volume `volume` (m³, all of them) that
    /// the vapour phase of cell `cell` gives back into the centre of the
    /// cell, with the velocity `v`, the wall speed `w` and the pressure `p`
    /// around them; their gas is that of the mean nucleus.
    pub fn add(
        &mut self,
        d: &Domain,
        cell: usize,
        number: f64,
        volume: f64,
        v: [f64; 3],
        [w, p]: [f64; 2],
    ) {
        let pos = d
            .loc
            .position_in(cell, d.geo.cell_centroid[cell])
            .unwrap_or_else(|| d.loc.start(cell));
        let r = (volume / number * 0.75 / PI).cbrt();
        let r0 = self.cfg.mean_radius();
        let id = self.next_id;
        self.next_id += 1;
        self.parcels.push(Nucleus {
            id,
            x: pos.x,
            cell,
            v,
            r0,
            y: (r / r0).ln(),
            w,
            p,
            h: 0.0,
            weight: number,
            r_max: r,
            born: self.time,
        });
        self.totals.returned += number;
        self.totals.returned_volume += volume;
    }

    /// The nuclei in the domain.
    pub fn number(&self) -> f64 {
        self.parcels.iter().map(|p| p.weight).exact_sum()
    }

    /// Their volume (m³).
    pub fn volume(&self) -> f64 {
        self.parcels.iter().map(Nucleus::volume).exact_sum()
    }

    /// The nuclei now larger than `event_diameter`.
    pub fn visible(&self) -> f64 {
        let r = 0.5 * self.cfg.event_diameter;
        self.parcels
            .iter()
            .filter(|p| p.radius() > r)
            .map(|p| p.weight)
            .exact_sum()
    }

    /// The largest radius now (m).
    pub fn radius_max(&self) -> f64 {
        self.parcels.iter().map(Nucleus::radius).fold(0.0, f64::max)
    }

    /// Released + returned − (in the domain + escaped + cavities + handed +
    /// lost): 0
    /// to round-off.
    pub fn imbalance(&self) -> f64 {
        let t = &self.totals;
        t.released + t.returned - (self.number() + t.escaped + t.cavities + t.handed + t.lost)
    }

    /// The state for a restart file.
    pub fn state(&self) -> Result<Vec<u8>> {
        Ok(serde_json::to_vec(&Saved {
            parcels: self.parcels.clone(),
            totals: self.totals.clone(),
            time: self.time,
            next_id: self.next_id,
            carry: self.carry,
        })?)
    }

    /// Takes the state of [`Self::state`]; the cells are found again.
    pub fn restore(&mut self, d: &Domain, bytes: &[u8]) -> Result<()> {
        let s: Saved = serde_json::from_slice(bytes)?;
        self.parcels = s.parcels;
        for p in &mut self.parcels {
            if p.cell < d.mesh.n_cells && d.loc.contains(p.cell, p.x) {
                continue;
            }
            match d.loc.locate_search(p.x) {
                Some(c) => p.cell = c,
                None => bail!("nucleus {} at {:?} lies outside the mesh", p.id, p.x),
            }
        }
        self.totals = s.totals;
        self.time = s.time;
        self.next_id = s.next_id;
        self.carry = s.carry;
        Ok(())
    }

    /// Writes the parcels to a VTKHDF `PolyData` file.
    #[cfg(feature = "hdf5")]
    pub fn write(&self, path: &std::path::Path, case: &str, step: u64) -> Result<()> {
        use foehncraft_mesh::vtkhdf::{Attr, PointField, write_points};
        let col = |f: &dyn Fn(&Nucleus) -> f64| self.parcels.iter().map(f).collect::<Vec<f64>>();
        let x: Vec<[f64; 3]> = self.parcels.iter().map(|p| p.x).collect();
        let v: Vec<f64> = self.parcels.iter().flat_map(|p| p.v).collect();
        let scalars: [(&'static str, Vec<f64>); 8] = [
            ("diameter", col(&|p| 2.0 * p.radius())),
            ("reference_diameter", col(&|p| 2.0 * p.r0)),
            ("diameter_max", col(&|p| 2.0 * p.r_max)),
            ("wall_speed", col(&|p| p.w)),
            ("pressure", col(&|p| p.p)),
            ("nuclei", col(&|p| p.weight)),
            ("age", col(&|p| self.time - p.born)),
            ("parcel_id", col(&|p| p.id as f64)),
        ];
        let mut fields = vec![PointField {
            name: "velocity",
            values: &v,
            components: 3,
        }];
        fields.extend(scalars.iter().map(|(name, values)| PointField {
            name,
            values,
            components: 1,
        }));
        let attrs = [
            ("format", Attr::Str("foehncraft.nuclei")),
            ("format_version", Attr::U64(1)),
            ("case", Attr::Str(case)),
            ("step", Attr::U64(step)),
            ("time", Attr::F64(self.time)),
        ];
        write_points(path, &x, &fields, &attrs)
    }
}

/// The liquid's pressure at `x` in cell `c`.
fn pressure(d: &Domain, l: &Liquid, c: usize, x: [f64; 3]) -> f64 {
    l.p[c] + dot(l.grad_p[c], sub(x, d.geo.cell_centroid[c]))
}

/// The liquid's velocity at `x` in cell `c`.
fn velocity(d: &Domain, l: &Liquid, c: usize, x: [f64; 3]) -> [f64; 3] {
    let dx = sub(x, d.geo.cell_centroid[c]);
    std::array::from_fn(|i| l.u[c][i] + dot(l.grad_u[c][i], dx))
}

/// A position in cell `c` at `x`, a point on one of its faces, drawn a
/// little towards the middle of the cell until it lies inside.
fn inside(d: &Domain, c: usize, x: [f64; 3]) -> Position {
    let m = d.loc.start(c).x;
    let mut s = 1e-6;
    while s < 1.0 {
        if let Some(p) = d.loc.position_in(c, add_scaled(x, s, sub(m, x))) {
            return p;
        }
        s *= 10.0;
    }
    d.loc.start(c)
}
