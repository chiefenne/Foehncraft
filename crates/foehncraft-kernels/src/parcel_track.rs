//! The tracking of one parcel of a spray through one pass (GPU plan G8):
//! the sub-steps of `foehncraft_particles::Spray::track` for the parcels
//! this body covers, one source for the CPU and the GPU.
//!
//! A parcel pass is a pure function of the parcel at the old time level and
//! the frozen gas (D247), so it can be split by parcel: this body tracks a
//! parcel from the start of the pass to its end and reports
//! [`status::DONE`], or stops at the first event it does not cover and
//! reports [`status::REDO`]; the host then tracks that parcel again from
//! its start with the general tracker. The results of the parcels it
//! finishes are bit for bit those of the general tracker: the same
//! operations on the same numbers in the same order (the exact drag and
//! heat relaxations of [`crate::particle`], the walk of [`crate::walk`]).
//!
//! Covered (stage 1): drag, gravity and buoyancy with the sphere drag law,
//! the sensible heat exchange (SP2b), the sub-step limits of D251 (cell
//! Courant number, Reynolds number change), tracking to the first face
//! (two-way coupling) or to the target (one-way), stick, escape, rebound
//! and mirror boundaries, and the exchange records of the two-way coupling
//! (D249) up to the capacity the caller gives. Stage 2: the turbulent
//! dispersion by eddies with a lifetime (D243, D330); the standard normal
//! numbers of the eddies a parcel may enter come from the caller, which
//! draws them as the general tracker does, so no random number, logarithm
//! or cosine is formed here. Not covered, decided by the caller for the
//! whole pass: evaporation, breakup and distortion, wet solids, datums,
//! steady streams. Not covered,
//! reported per parcel as `REDO`: a start point that no tetrahedron of the
//! parcel's cell holds, a walk that ends at a processor face or fails on a
//! one-way track (the host searches the mesh for the target); as `FULL`
//! more records than the capacity, as `EDDIES` more eddies than normal
//! numbers.

use crate::entry::{Entry, Raw, Raw3, RawGrad};
use crate::particle::{HeatInput, ParcelInput, eddy_times, heat_step, parcel_step_drag};
use crate::walk::{Walk, WalkEnd, WalkMesh, position_in, walk};
use foehncraft_core::Real;

/// How the body ended for a parcel.
pub mod status {
    /// Tracked to the end of the pass (or to its fate).
    pub const DONE: u32 = 0;
    /// Not covered: the host tracks the parcel from its start.
    pub const REDO: u32 = 1;
    /// The parcel needs more exchange records than it was given: a pass
    /// with more records follows it, or the host as after [`REDO`].
    pub const FULL: u32 = 2;
    /// The parcel entered more eddies than it was given normal numbers
    /// for: a pass with more of them follows it, or the host as after
    /// [`REDO`].
    pub const EDDIES: u32 = 3;
}

/// The fate of a parcel at the end of a pass.
pub mod fate {
    /// Still in the flow.
    pub const ACTIVE: u32 = 0;
    /// Stuck on the boundary face [`super::Tracked::face`].
    pub const STUCK: u32 = 1;
    /// Left through the boundary face [`super::Tracked::face`].
    pub const ESCAPED: u32 = 2;
    /// The walk failed or the parcel needed too many sub-steps.
    pub const LOST: u32 = 3;
    /// No liquid left.
    pub const EVAPORATED: u32 = 4;
}

/// What a boundary face does to a parcel.
pub mod rule {
    /// The parcel stays on the face.
    pub const STICK: u8 = 0;
    /// The parcel leaves the domain.
    pub const ESCAPE: u8 = 1;
    /// The parcel bounces with the restitution coefficients of the face.
    pub const REBOUND: u8 = 2;
    /// The parcel goes on in the mirror image of the flow.
    pub const MIRROR: u8 = 3;
    /// Not a face of a boundary.
    pub const INTERIOR: u8 = 255;
}

/// The mesh of the tracker: the walk arrays and what the sub-steps read.
#[derive(Clone, Copy)]
pub struct TrackMesh<'a> {
    /// The mesh of the walk.
    pub walk: WalkMesh<'a>,
    /// Size of each cell, the cube root of its volume (m), computed by the
    /// host.
    pub cell_h: &'a [f64],
    /// Area vector of each face (m²).
    pub face_area: &'a [[f64; 3]],
    /// Rule of each face ([`rule`]).
    pub face_rule: &'a [u8],
    /// Restitution of the normal and of the tangential velocity at each
    /// face (rebound).
    pub face_restitution: &'a [[f64; 2]],
    /// Step limit of a walk.
    pub step_limit: u32,
}

/// The gas at a parcel.
#[derive(Clone, Copy, Debug)]
pub struct GasPoint {
    /// Velocity (m/s).
    pub u: [f64; 3],
    /// Density (kg/m³).
    pub rho: f64,
    /// Dynamic viscosity (Pa s).
    pub mu: f64,
    /// Temperature (K); NaN without heat exchange.
    pub t: f64,
    /// Specific heat (J/(kg K)).
    pub cp: f64,
    /// Thermal conductivity (W/(m K)); zero: no heat exchange.
    pub k: f64,
    /// Turbulent kinetic energy (m²/s²); zero: no turbulence here.
    pub tke: f64,
    /// Its dissipation rate (m²/s³).
    pub eps: f64,
}

impl GasPoint {
    /// True when the gas exchanges heat with the parcels.
    #[inline(always)]
    pub fn has_heat(&self) -> bool {
        self.t.is_finite() && self.k > 0.0 && self.cp > 0.0
    }
}

/// The constants of a pass.
#[derive(Clone, Copy, Debug)]
pub struct TrackConfig {
    /// Gravity (m/s²).
    pub gravity: [f64; 3],
    /// Density of the liquid (kg/m³).
    pub rho_l: f64,
    /// Specific heat of the liquid (J/(kg K)).
    pub cp_l: f64,
    /// Two-way coupling: sub-steps end at the first face and leave records.
    pub two_way: bool,
    /// Largest relative change of the Reynolds number in a sub-step (D251).
    pub max_reynolds_change: f64,
    /// Largest displacement of a sub-step over the cell size.
    pub max_courant: f64,
    /// Most sub-steps of a parcel in a pass.
    pub max_substeps: u64,
    /// Turbulent dispersion by eddies with a lifetime (D243): the parcel
    /// sees the gas velocity of its cell plus the fluctuation of its eddy.
    pub dispersion: bool,
    /// Most eddies a parcel enters in a pass; the next one lasts to the
    /// end of the pass.
    pub max_eddies: u64,
}

/// A parcel: what the pass reads and changes.
#[derive(Clone, Copy, Debug)]
pub struct Parcel {
    /// Position (m).
    pub x: [f64; 3],
    /// Velocity (m/s).
    pub v: [f64; 3],
    /// Droplet diameter (m).
    pub d: f64,
    /// Droplets of the parcel.
    pub count: f64,
    /// Droplet temperature (K).
    pub temp: f64,
    /// Cell.
    pub cell: u32,
    /// The parcel's eddy: the fluctuation of the gas velocity (m/s), the
    /// part of the parcel's velocity it has given the parcel, and the time
    /// left in it (s). A pass without dispersion clears the first two and
    /// keeps the bookkeeping of the general tracker for the third (minus
    /// the last sub-step).
    pub eddy_u: [f64; 3],
    /// See [`Parcel::eddy_u`].
    pub eddy_v: [f64; 3],
    /// See [`Parcel::eddy_u`].
    pub eddy_left: f64,
}

/// The exchange of one sub-step (the fields of the record of D249 that a
/// covered parcel sets; the others are zero).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Exchange {
    /// Cell of the sub-step.
    pub cell: u32,
    /// Sub-step number (from 1).
    pub sub: u32,
    /// Momentum the gas receives (kg m/s).
    pub impulse: [f64; 3],
    /// Length of the sub-step (s).
    pub dt: f64,
    /// exp(−δt/τ).
    pub decay: f64,
    /// Heat the gas receives (J).
    pub heat: f64,
    /// exp(−δt/τ_h); 1 without heat exchange.
    pub heat_decay: f64,
    /// Enthalpy of the liquid at the end of the sub-step (J/kg).
    pub liquid_h: f64,
    /// Work of the parcel's eddy on the gas (J): zero with its sign.
    pub turb: f64,
}

/// The result of a pass for one parcel.
#[derive(Clone, Copy, Debug)]
pub struct Tracked {
    /// [`status`].
    pub status: u32,
    /// [`fate`].
    pub fate: u32,
    /// The boundary face of the fate (stuck, escaped).
    pub face: u32,
    /// Rebounds and mirror reflections.
    pub rebounds: u64,
    /// Sub-steps.
    pub substeps: u64,
    /// Impulse of the weight (kg m/s).
    pub weight: [f64; 3],
    /// Impulse of the walls (kg m/s).
    pub walls: [f64; 3],
    /// Time the parcel was followed (s).
    pub used: f64,
    /// Records written.
    pub records: u32,
    /// Eddies the parcel entered.
    pub eddies: u32,
    /// Eddies held to the end of the pass ([`TrackConfig::max_eddies`]).
    pub held_eddies: u32,
}

#[inline(always)]
fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt_of()
}

/// Mass of a parcel of `count` droplets of diameter `d` (kg).
#[inline(always)]
pub fn mass_of(d: f64, count: f64, rho_p: f64) -> f64 {
    count * rho_p * core::f64::consts::PI / 6.0 * d * d * d
}

/// The time in [0, `sub`] at which the displacement of `input` projected on
/// the chord `chord` (its displacement over `sub`) reaches the fraction
/// `lambda` of its length: bisection, 50 halvings.
#[inline]
fn time_at_fraction(input: &ParcelInput<f64>, chord: [f64; 3], lambda: f64, sub: f64) -> f64 {
    let l2 = chord[0] * chord[0] + chord[1] * chord[1] + chord[2] * chord[2];
    if l2.is_nan() || l2 <= 0.0 || lambda <= 0.0 {
        return 0.0;
    }
    if lambda >= 1.0 {
        return sub;
    }
    let goal = lambda * l2;
    let (mut lo, mut hi) = (0.0, sub);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        let d = parcel_step_drag(&ParcelInput { dt: mid, ..*input }, 1.0).dx;
        let f = d[0] * chord[0] + d[1] * chord[1] + d[2] * chord[2];
        if f < goal {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Where a segment first leaves its cell.
enum First {
    Reached(u32),
    Interior {
        lambda: f64,
        x: [f64; 3],
        cell: u32,
        face: u32,
        edge: u32,
    },
    Boundary {
        face: u32,
        lambda: f64,
        x: [f64; 3],
    },
    Lost,
}

#[inline]
fn first_face(m: &TrackMesh<'_>, start: (u32, u32, u32), x: [f64; 3], target: [f64; 3]) -> First {
    let wm = &m.walk;
    let mut w = Walk::new(x, start.0, start.1, start.2, target);
    match walk(wm, &mut w, m.step_limit, |_, _, l1| l1 >= 1.0) {
        WalkEnd::Reached => First::Reached(w.cell),
        WalkEnd::Boundary { face } => First::Boundary {
            face,
            lambda: 1.0,
            x: w.x,
        },
        WalkEnd::Stopped => {
            let f = w.face as usize;
            if m.face_rule[f] != rule::INTERIOR || f >= wm.neighbour.len() {
                return First::Boundary {
                    face: w.face,
                    lambda: w.lambda,
                    x: w.x,
                };
            }
            let (a, b) = (wm.owner[f], wm.neighbour[f]);
            let other = if a == w.cell { b } else { a };
            if other as usize >= wm.n_cells {
                return First::Lost;
            }
            First::Interior {
                lambda: w.lambda,
                x: w.x,
                cell: other,
                face: w.face,
                edge: w.edge,
            }
        }
        WalkEnd::Processor { .. } | WalkEnd::Lost => First::Lost,
    }
}

/// Where the exchange records of a parcel go: an array of the host, or
/// the stretch of the parcel in the packed result of a device.
pub trait Records {
    /// Records that fit.
    fn room(&self) -> usize;
    /// Sets record `n` (below [`room`](Records::room)).
    fn put(&mut self, n: usize, e: Exchange);
}

impl Records for [Exchange] {
    #[inline(always)]
    fn room(&self) -> usize {
        self.len()
    }
    #[inline(always)]
    fn put(&mut self, n: usize, e: Exchange) {
        self[n] = e;
    }
}

/// Records as [`EX`] numbers each ([`unpack_record`] reads them from the
/// numbers of a parcel, where they follow the first [`OUT`]).
pub struct Packed<'a>(pub &'a mut [f64]);

impl Records for Packed<'_> {
    #[inline(always)]
    fn room(&self) -> usize {
        self.0.len() / EX
    }
    #[inline(always)]
    fn put(&mut self, n: usize, e: Exchange) {
        pack_record(&e, &mut self.0[n * EX..(n + 1) * EX]);
    }
}

/// Tracks parcel `p` for the time `time` of a pass through the frozen gas
/// `gas(cell, x)` (module documentation). `records` takes the exchanges of
/// the sub-steps with two-way coupling; a parcel that needs more of them
/// than it holds is reported as [`status::FULL`]. On `FULL` and
/// [`status::REDO`] the contents of `p` and `records` are not meaningful.
pub fn track<G, Z, R>(
    m: &TrackMesh<'_>,
    gas: G,
    normals: Z,
    c: &TrackConfig,
    p: &mut Parcel,
    time: f64,
    records: &mut R,
) -> Tracked
where
    G: Fn(u32, [f64; 3]) -> GasPoint,
    Z: Fn(u32) -> Option<[f64; 3]>,
    R: Records + ?Sized,
{
    let mut out = Tracked {
        status: status::DONE,
        fate: fate::ACTIVE,
        face: u32::MAX,
        rebounds: 0,
        substeps: 0,
        weight: [0.0; 3],
        walls: [0.0; 3],
        used: 0.0,
        records: 0,
        eddies: 0,
        held_eddies: 0,
    };
    let redo = |mut out: Tracked| {
        out.status = status::REDO;
        out
    };
    let full = |mut out: Tracked| {
        out.status = status::FULL;
        out
    };
    let mut left = time;
    let tiny = 1e-14 * time.max(1e-300);
    let mut last_left = left;
    // the walk's tetrahedron when the last sub-step ended on an interior
    // face: (cell, face, edge)
    let mut on: Option<(u32, u32, u32)> = None;
    while left > tiny {
        if p.d <= 0.0 {
            out.fate = fate::EVAPORATED;
            break;
        }
        let mass = mass_of(p.d, p.count, c.rho_l);
        let rho_p = c.rho_l;
        p.eddy_left -= last_left - left;
        last_left = left;
        out.substeps += 1;
        if out.substeps > c.max_substeps {
            out.fate = fate::LOST;
            break;
        }
        let mut gs = gas(p.cell, p.x);
        let h = m.cell_h[p.cell as usize];
        if c.dispersion && gs.tke > 0.0 && gs.eps > 0.0 {
            // an eddy whose rest is below what the step time can resolve
            // is over (else its sub-steps would not advance)
            if p.eddy_left <= tiny {
                let Some(z) = normals(out.eddies) else {
                    out.status = status::EDDIES;
                    return out;
                };
                new_eddy(c, p, &gs, rho_p, z);
                out.eddies += 1;
                if u64::from(out.eddies) > c.max_eddies {
                    p.eddy_left = left;
                    out.held_eddies += 1;
                }
            }
            for k in 0..3 {
                gs.u[k] += p.eddy_u[k];
            }
        } else {
            // no turbulence here: the parcel sees the mean gas
            p.eddy_u = [0.0; 3];
            p.eddy_v = [0.0; 3];
            p.eddy_left = 0.0;
        }
        let input = ParcelInput {
            v: p.v,
            u: gs.u,
            rho_g: gs.rho,
            mu_g: gs.mu,
            d: p.d,
            rho_p,
            g: c.gravity,
            dt: left,
        };
        let step = |dt: f64| parcel_step_drag(&ParcelInput { dt, ..input }, 1.0);
        let mut sub = left;
        // a sub-step ends at the end of the eddy (D251)
        if c.dispersion && p.eddy_left > 0.0 && p.eddy_left < sub {
            sub = p.eddy_left;
        }
        let mut s = step(sub);
        let len = norm(s.dx);
        if len > c.max_courant * h {
            sub = sub * c.max_courant * h / len;
            s = step(sub);
        }
        if c.two_way {
            let re_end = |v: [f64; 3]| {
                let w = [gs.u[0] - v[0], gs.u[1] - v[1], gs.u[2] - v[2]];
                gs.rho * p.d * norm(w) / gs.mu
            };
            let lim = c.max_reynolds_change * s.re.max(1.0);
            let mut halvings = 0;
            while (re_end(s.v) - s.re).abs() > lim && halvings < 40 {
                sub *= 0.5;
                s = step(sub);
                halvings += 1;
            }
        }
        let target = [p.x[0] + s.dx[0], p.x[1] + s.dx[1], p.x[2] + s.dx[2]];
        let on_face = on.map(|q| q.1);
        let start = match on.take() {
            Some(q) => q,
            None => match position_in(&m.walk, p.cell as usize, p.x) {
                Some((f, e)) => (p.cell, f, e),
                None => return redo(out),
            },
        };
        // the exchange of a sub-step of length dt that ends with the
        // velocity v1 and the response time tau: the weight, the record,
        // the parcel temperature at its end; false when the records are full
        let ge = 1.0 - gs.rho / rho_p;
        let slip = [gs.u[0] - p.v[0], gs.u[1] - p.v[1], gs.u[2] - p.v[2]];
        let re = gs.rho * p.d * norm(slip) / gs.mu;
        let (v0, temp0, cell0, substeps) = (p.v, p.temp, p.cell, out.substeps);
        let d0 = p.d;
        let (eu, ev) = (p.eddy_u, p.eddy_v);
        let book = |out: &mut Tracked, records: &mut R, dt: f64, v1: [f64; 3], tau: f64| {
            let mut imp = [0.0; 3];
            for k in 0..3 {
                let w = mass * c.gravity[k] * ge * dt;
                out.weight[k] += w;
                imp[k] = -(mass * (v1[k] - v0[k]) - w);
            }
            let (tp1, heat_decay) = if gs.has_heat() {
                let hs = heat_step(&HeatInput {
                    tp: temp0,
                    tg: gs.t,
                    re,
                    pr: gs.mu * gs.cp / gs.k,
                    k_g: gs.k,
                    d: d0,
                    rho_p,
                    cp_p: c.cp_l,
                    dt,
                });
                (hs.tp, hs.decay)
            } else {
                (temp0, 1.0)
            };
            if c.two_way {
                let n = out.records as usize;
                if n >= records.room() {
                    return None;
                }
                let decay = (-(dt / tau)).exp_of();
                let f = 1.0 - (-(dt / tau)).exp_of();
                records.put(
                    n,
                    Exchange {
                        cell: cell0,
                        sub: substeps as u32,
                        impulse: imp,
                        dt,
                        decay,
                        heat: -mass * c.cp_l * (tp1 - temp0),
                        heat_decay,
                        liquid_h: c.cp_l * tp1,
                        turb: -mass
                            * f
                            * (eu[0] * (eu[0] - ev[0])
                                + eu[1] * (eu[1] - ev[1])
                                + eu[2] * (eu[2] - ev[2])),
                    },
                );
                out.records += 1;
            }
            Some(tp1)
        };
        let first = if c.two_way {
            match first_face(m, start, p.x, target) {
                First::Interior { lambda, face, .. } if on_face == Some(face) && lambda < 1e-9 => {
                    None
                }
                f => Some(f),
            }
        } else {
            None
        };
        if let Some(ff) = first {
            match ff {
                First::Reached(cell) => {
                    let Some(tp1) = book(&mut out, records, sub, s.v, s.tau) else {
                        return full(out);
                    };
                    p.temp = tp1;
                    relax(p, sub, s.tau);
                    p.x = target;
                    p.v = s.v;
                    p.cell = cell;
                    left -= sub;
                    continue;
                }
                First::Interior {
                    lambda,
                    x,
                    cell,
                    face,
                    edge,
                } => {
                    let tf = time_at_fraction(&input, s.dx, lambda, sub);
                    let sf = step(tf);
                    let Some(tp1) = book(&mut out, records, tf, sf.v, sf.tau) else {
                        return full(out);
                    };
                    p.temp = tp1;
                    relax(p, tf, sf.tau);
                    p.x = x;
                    p.v = sf.v;
                    p.cell = cell;
                    on = Some((cell, face, edge));
                    left -= tf;
                    continue;
                }
                First::Boundary { face, lambda, x } => {
                    let tf = time_at_fraction(&input, s.dx, lambda, sub);
                    let sf = step(tf);
                    let Some(tp1) = book(&mut out, records, tf, sf.v, sf.tau) else {
                        return full(out);
                    };
                    p.temp = tp1;
                    relax(p, tf, sf.tau);
                    p.x = x;
                    p.v = sf.v;
                    left -= tf;
                    if hit_boundary(m, c, p, face, h, &mut out) {
                        break;
                    }
                    out.rebounds += 1;
                    continue;
                }
                First::Lost => {
                    out.fate = fate::LOST;
                    break;
                }
            }
        }
        let mut w = Walk::new(p.x, start.0, start.1, start.2, target);
        match walk(&m.walk, &mut w, m.step_limit, |_, _, _| true) {
            WalkEnd::Reached => {
                let Some(tp1) = book(&mut out, records, sub, s.v, s.tau) else {
                    return full(out);
                };
                p.temp = tp1;
                relax(p, sub, s.tau);
                p.x = target;
                p.v = s.v;
                p.cell = w.cell;
                left -= sub;
            }
            WalkEnd::Boundary { face } => {
                // the time to the face: the chord fraction of the sub-step
                let thit = w.lambda * sub;
                let sh = step(thit);
                let Some(tp1) = book(&mut out, records, thit, sh.v, sh.tau) else {
                    return full(out);
                };
                p.temp = tp1;
                relax(p, thit, sh.tau);
                p.x = w.x;
                p.v = sh.v;
                p.cell = w.cell;
                left -= thit;
                if hit_boundary(m, c, p, face, h, &mut out) {
                    break;
                }
                out.rebounds += 1;
            }
            // the general tracker searches the mesh for the target
            WalkEnd::Processor { .. } | WalkEnd::Lost | WalkEnd::Stopped => return redo(out),
        }
    }
    p.eddy_left -= last_left - left;
    if out.fate == fate::ACTIVE && p.d <= 0.0 {
        out.fate = fate::EVAPORATED;
    }
    out.used = time - left.max(0.0);
    out
}

/// Puts the parcel into a new eddy (eddy-lifetime model, D243): the
/// fluctuation σ z with σ² = 2k/3 and the standard normal numbers `z` of
/// the eddy, for the interaction time of Gosman and Ioannides (1983).
#[inline(always)]
fn new_eddy(c: &TrackConfig, p: &mut Parcel, gs: &GasPoint, rho_p: f64, z: [f64; 3]) {
    let sigma = (2.0 / 3.0 * gs.tke).sqrt_of();
    let u = [sigma * z[0], sigma * z[1], sigma * z[2]];
    let ug = [gs.u[0] + u[0], gs.u[1] + u[1], gs.u[2] + u[2]];
    let s = parcel_step_drag(
        &ParcelInput {
            v: p.v,
            u: ug,
            rho_g: gs.rho,
            mu_g: gs.mu,
            d: p.d,
            rho_p,
            g: c.gravity,
            dt: 0.0,
        },
        1.0,
    );
    let slip = norm([ug[0] - p.v[0], ug[1] - p.v[1], ug[2] - p.v[2]]);
    p.eddy_u = u;
    p.eddy_v = [0.0; 3];
    p.eddy_left = eddy_times(gs.tke, gs.eps, s.tau, slip).interaction;
}

/// The response of a parcel to its eddy over a sub-step of length `dt`
/// with the relaxation time `tau` (D330).
#[inline(always)]
fn relax(p: &mut Parcel, dt: f64, tau: f64) {
    let f = (-(dt / tau)).exp_of();
    for k in 0..3 {
        p.eddy_v[k] = p.eddy_u[k] + (p.eddy_v[k] - p.eddy_u[k]) * f;
    }
}

/// A parcel on boundary face `face`: its fate (true: the pass ends), or the
/// rebound or the mirror reflection (false).
#[inline]
fn hit_boundary(
    m: &TrackMesh<'_>,
    c: &TrackConfig,
    p: &mut Parcel,
    face: u32,
    h: f64,
    out: &mut Tracked,
) -> bool {
    let f = face as usize;
    // a face of no boundary lets the parcel out
    let mode = match m.face_rule[f] {
        rule::INTERIOR => rule::ESCAPE,
        r => r,
    };
    match mode {
        rule::STICK => {
            out.fate = fate::STUCK;
            out.face = face;
            true
        }
        rule::ESCAPE => {
            out.fate = fate::ESCAPED;
            out.face = face;
            true
        }
        _ => {
            let mass = mass_of(p.d, p.count, c.rho_l);
            let a = m.face_area[f];
            let na = norm(a);
            let n = [a[0] / na, a[1] / na, a[2] / na];
            let vn = p.v[0] * n[0] + p.v[1] * n[1] + p.v[2] * n[2];
            let (en, et) = if mode == rule::MIRROR {
                (1.0, 1.0)
            } else {
                let e = m.face_restitution[f];
                (e[0], e[1])
            };
            for ((vk, nk), wk) in p.v.iter_mut().zip(n).zip(out.walls.iter_mut()) {
                let vt = *vk - vn * nk;
                let v1 = et * vt - en * vn * nk;
                *wk += mass * (v1 - *vk);
                *vk = v1;
            }
            if mode == rule::MIRROR {
                // the eddy and the parcel's response to it are mirrored too
                let un = p.eddy_u[0] * n[0] + p.eddy_u[1] * n[1] + p.eddy_u[2] * n[2];
                for (uk, nk) in p.eddy_u.iter_mut().zip(n) {
                    *uk -= 2.0 * un * nk;
                }
                let vn = p.eddy_v[0] * n[0] + p.eddy_v[1] * n[1] + p.eddy_v[2] * n[2];
                for (vk, nk) in p.eddy_v.iter_mut().zip(n) {
                    *vk -= 2.0 * vn * nk;
                }
            }
            // a hair inside the cell, so the next track starts in it
            let eps = 1e-6 * h;
            for (xk, nk) in p.x.iter_mut().zip(n) {
                *xk -= eps * nk;
            }
            false
        }
    }
}

/// Numbers of one parcel that go to a device for a pass ([`pack_in`]).
pub const IN: usize = 18;
/// Numbers of one parcel that come back, before its records
/// ([`pack_out`]).
pub const OUT: usize = 28;
/// Numbers of one exchange record.
pub const EX: usize = 11;
/// Most exchange records per parcel a device entry is asked for.
pub const MAX_RECORDS: usize = 1 << 12;
/// Numbers that follow the [`OUT`] numbers of a parcel with dispersion:
/// the eddies it entered and those held to the end of the pass.
pub const OUT_EDDIES: usize = 2;

/// The layout of the packed numbers of one launch: the exchange records
/// per parcel in the result and the eddies each parcel brings its normal
/// numbers for (zero: no dispersion).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Shape {
    /// Exchange records per parcel.
    pub records: usize,
    /// Eddies per parcel with their three standard normal numbers.
    pub eddies: usize,
}

impl Shape {
    /// Numbers of one parcel that go in: [`IN`] and three per eddy.
    #[inline(always)]
    pub fn input(&self) -> usize {
        IN + 3 * self.eddies
    }

    /// Numbers of one parcel that come back before its records.
    #[inline(always)]
    pub fn head(&self) -> usize {
        if self.eddies > 0 {
            OUT + OUT_EDDIES
        } else {
            OUT
        }
    }

    /// Numbers of one parcel that come back.
    #[inline(always)]
    pub fn output(&self) -> usize {
        self.head() + self.records * EX
    }
}

/// Parcel `p` and the time of its pass as [`IN`] numbers.
#[inline]
pub fn pack_in(p: &Parcel, time: f64, a: &mut [f64]) {
    a[0..3].copy_from_slice(&p.x);
    a[3..6].copy_from_slice(&p.v);
    a[6] = p.d;
    a[7] = p.count;
    a[8] = p.temp;
    a[9] = f64::from(p.cell);
    a[10..13].copy_from_slice(&p.eddy_u);
    a[13..16].copy_from_slice(&p.eddy_v);
    a[16] = p.eddy_left;
    a[17] = time;
}

/// The reverse of [`pack_in`].
#[inline]
pub fn unpack_in(a: &[f64]) -> (Parcel, f64) {
    (
        Parcel {
            x: [a[0], a[1], a[2]],
            v: [a[3], a[4], a[5]],
            d: a[6],
            count: a[7],
            temp: a[8],
            cell: a[9] as u32,
            eddy_u: [a[10], a[11], a[12]],
            eddy_v: [a[13], a[14], a[15]],
            eddy_left: a[16],
        },
        a[17],
    )
}

/// The result `t` of a pass for a parcel and its state `p` at the end as
/// the [`Shape::head`] numbers `a` (the records follow them,
/// [`pack_record`]).
#[inline]
pub fn pack_out(t: &Tracked, p: &Parcel, a: &mut [f64]) {
    a[0] = f64::from(t.status);
    a[1] = f64::from(t.fate);
    a[2] = f64::from(t.face);
    a[3] = t.rebounds as f64;
    a[4] = t.substeps as f64;
    a[5..8].copy_from_slice(&t.weight);
    a[8..11].copy_from_slice(&t.walls);
    a[11] = t.used;
    a[12] = f64::from(t.records);
    a[13..16].copy_from_slice(&p.x);
    a[16..19].copy_from_slice(&p.v);
    a[19] = p.temp;
    a[20] = f64::from(p.cell);
    a[21..24].copy_from_slice(&p.eddy_u);
    a[24..27].copy_from_slice(&p.eddy_v);
    a[27] = p.eddy_left;
    if a.len() >= OUT + OUT_EDDIES {
        a[OUT] = f64::from(t.eddies);
        a[OUT + 1] = f64::from(t.held_eddies);
    }
}

/// Exchange record `e` as [`EX`] numbers.
#[inline(always)]
pub fn pack_record(e: &Exchange, r: &mut [f64]) {
    r[0] = f64::from(e.cell);
    r[1] = f64::from(e.sub);
    r[2..5].copy_from_slice(&e.impulse);
    r[5] = e.dt;
    r[6] = e.decay;
    r[7] = e.heat;
    r[8] = e.heat_decay;
    r[9] = e.liquid_h;
    r[10] = e.turb;
}

/// The reverse of [`pack_out`] for a parcel that went in with the diameter
/// `d` and the droplet count `count`, from the numbers `a` of the parcel
/// with the layout `shape`: the result, the parcel at the end; record `k`
/// of the parcel is [`unpack_record`] of the same numbers.
#[inline]
pub fn unpack_out(a: &[f64], shape: Shape, d: f64, count: f64) -> (Tracked, Parcel) {
    let (eddies, held_eddies) = if shape.eddies > 0 {
        (a[OUT] as u32, a[OUT + 1] as u32)
    } else {
        (0, 0)
    };
    (
        Tracked {
            status: a[0] as u32,
            fate: a[1] as u32,
            face: a[2] as u32,
            rebounds: a[3] as u64,
            substeps: a[4] as u64,
            weight: [a[5], a[6], a[7]],
            walls: [a[8], a[9], a[10]],
            used: a[11],
            records: a[12] as u32,
            eddies,
            held_eddies,
        },
        Parcel {
            x: [a[13], a[14], a[15]],
            v: [a[16], a[17], a[18]],
            d,
            count,
            temp: a[19],
            cell: a[20] as u32,
            eddy_u: [a[21], a[22], a[23]],
            eddy_v: [a[24], a[25], a[26]],
            eddy_left: a[27],
        },
    )
}

/// Record `k` of the numbers `a` of a parcel with the layout `shape`.
#[inline]
pub fn unpack_record(a: &[f64], shape: Shape, k: usize) -> Exchange {
    let h = shape.head();
    let r = &a[h + k * EX..h + (k + 1) * EX];
    Exchange {
        cell: r[0] as u32,
        sub: r[1] as u32,
        impulse: [r[2], r[3], r[4]],
        dt: r[5],
        decay: r[6],
        heat: r[7],
        heat_decay: r[8],
        liquid_h: r[9],
        turb: r[10],
    }
}

/// The gas of a flow at a parcel in cell `cell` at `x`: the velocity of
/// the cell with its gradient, the other values of the cell (the sampling
/// of the flow solver, `FlowGas::at`).
#[derive(Clone, Copy)]
pub struct CellGas<'a> {
    /// Cell centroids.
    pub centroid: &'a [[f64; 3]],
    /// Velocity per component.
    pub u: [&'a [f64]; 3],
    /// Gradient of each velocity component, per direction.
    pub grad_u: [[&'a [f64]; 3]; 3],
    /// Density per cell; empty: `rho0` everywhere.
    pub rho: &'a [f64],
    /// The constant density.
    pub rho0: f64,
    /// Viscosity (Pa s).
    pub mu: f64,
    /// Temperature per cell; empty: no heat exchange.
    pub t: &'a [f64],
    /// Specific heat per cell (with `t`).
    pub cp: &'a [f64],
    /// Thermal conductivity per cell (with `t`).
    pub k: &'a [f64],
    /// Turbulent kinetic energy per cell; empty: no turbulence.
    pub tke: &'a [f64],
    /// ε or ω per cell (with `tke`).
    pub second: &'a [f64],
    /// True when `second` is ε (the k-ε family); else ε = 0.09 k ω.
    pub epsilon: bool,
}

impl CellGas<'_> {
    /// The gas at `x` in cell `cell`.
    #[inline]
    pub fn at(&self, cell: u32, x: [f64; 3]) -> GasPoint {
        let c = cell as usize;
        let xc = self.centroid[c];
        let d = [x[0] - xc[0], x[1] - xc[1], x[2] - xc[2]];
        let mut u = [self.u[0][c], self.u[1][c], self.u[2][c]];
        for (i, ui) in u.iter_mut().enumerate() {
            let g = [
                self.grad_u[i][0][c],
                self.grad_u[i][1][c],
                self.grad_u[i][2][c],
            ];
            *ui += g[0] * d[0] + g[1] * d[1] + g[2] * d[2];
        }
        let heat = !self.t.is_empty();
        // the turbulence of the cell for the dispersion (D243)
        let (tke, eps) = if self.tke.is_empty() {
            (0.0, 0.0)
        } else {
            let tke = self.tke[c].max(0.0);
            let eps = if self.epsilon {
                self.second[c]
            } else {
                0.09 * tke * self.second[c]
            }
            .max(0.0);
            (tke, eps)
        };
        GasPoint {
            u,
            rho: if self.rho.is_empty() {
                self.rho0
            } else {
                self.rho[c]
            },
            mu: self.mu,
            t: if heat { self.t[c] } else { f64::NAN },
            cp: if heat { self.cp[c] } else { 1006.0 },
            k: if heat { self.k[c] } else { 0.0 },
            tke,
            eps,
        }
    }
}

/// Arguments of [`ParcelTrack`]: the mesh of the walk, the gas of the
/// flow, the constants of the pass and the packed parcels.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ParcelTrackArgs {
    /// Node coordinates, three per node.
    pub points: Raw<f64>,
    /// Apex of each cell, three per cell.
    pub apex: Raw<f64>,
    /// Fan point of each face, three per face.
    pub fan: Raw<f64>,
    /// Plane of each face, four per face; empty: no plane walk.
    pub plane: Raw<f64>,
    /// Cell centroids, three per cell.
    pub centroid: Raw<f64>,
    /// Size of each cell.
    pub cell_h: Raw<f64>,
    /// Area vector of each face, three per face.
    pub face_area: Raw<f64>,
    /// Restitution of each face, two per face.
    pub face_restitution: Raw<f64>,
    /// Start of the node list of each face.
    pub face_ptr: Raw<u32>,
    /// Nodes of the faces.
    pub face_nodes: Raw<u32>,
    /// Owner of each face.
    pub owner: Raw<u32>,
    /// Neighbour of each interior face.
    pub neighbour: Raw<u32>,
    /// Start of the face list of each cell.
    pub cell_ptr: Raw<u32>,
    /// Faces of the cells, packed with their orientation.
    pub cell_faces: Raw<u32>,
    /// One byte per cell, four to a word in memory order: 1 where the walk
    /// crosses the cell by planes; empty: no plane walk.
    pub convex: Raw<u32>,
    /// One byte per face, four to a word in memory order: its rule.
    pub face_rule: Raw<u32>,
    /// Gas velocity.
    pub u: Raw3,
    /// Its gradient.
    pub grad_u: RawGrad,
    /// Gas density per cell; empty: `rho0`.
    pub rho: Raw<f64>,
    /// Gas temperature per cell; empty: no heat exchange.
    pub t: Raw<f64>,
    /// Specific heat of the gas per cell (with `t`).
    pub cp: Raw<f64>,
    /// Conductivity of the gas per cell (with `t`).
    pub k: Raw<f64>,
    /// Turbulent kinetic energy per cell; empty: no turbulence.
    pub tke: Raw<f64>,
    /// ε or ω per cell (with `tke`).
    pub second: Raw<f64>,
    /// The parcels, [`Shape::input`] numbers each.
    pub input: Raw<f64>,
    /// The results, [`Shape::output`] numbers each.
    pub output: Raw<f64>,
    /// The constant gas density.
    pub rho0: f64,
    /// Gas viscosity.
    pub mu: f64,
    /// Gravity.
    pub gravity: [f64; 3],
    /// Liquid density.
    pub rho_l: f64,
    /// Liquid specific heat.
    pub cp_l: f64,
    /// Largest relative change of the Reynolds number in a sub-step.
    pub max_reynolds_change: f64,
    /// Largest displacement of a sub-step over the cell size.
    pub max_courant: f64,
    /// Most sub-steps of a parcel.
    pub max_substeps: u64,
    /// Most eddies a parcel enters in a pass.
    pub max_eddies: u64,
    /// Number of cells.
    pub n_cells: u64,
    /// Number of faces.
    pub n_faces: u64,
    /// First periodic face.
    pub periodic_start: u64,
    /// Step limit of a walk.
    pub step_limit: u32,
    /// Records per parcel, at most [`MAX_RECORDS`].
    pub records: u32,
    /// 1: two-way coupling.
    pub two_way: u32,
    /// Eddies each parcel brings its normal numbers for; zero: no
    /// turbulent dispersion.
    pub eddies: u32,
    /// 1: `second` is ε.
    pub epsilon: u32,
}

// SAFETY: the block holds plain addresses and numbers; sharing it between
// threads is what a launch does.
unsafe impl Send for ParcelTrackArgs {}
// SAFETY: see above.
unsafe impl Sync for ParcelTrackArgs {}

/// The pass of parcel `i` ([`track`]): reads its [`IN`] numbers, writes its
/// [`OUT`] numbers and its records. One thread per parcel; each writes its
/// own stretch of the output.
pub struct ParcelTrack;
impl Entry for ParcelTrack {
    type Args = ParcelTrackArgs;
    const NAME: &'static str = "parcel_track";
    #[inline(always)]
    unsafe fn run(i: usize, a: &ParcelTrackArgs) {
        /// `n` arrays of `N` numbers at `r`.
        ///
        /// # Safety
        /// `r` holds at least `n * N` numbers.
        #[inline(always)]
        unsafe fn rows<'a, const N: usize>(r: Raw<f64>, n: usize) -> &'a [[f64; N]] {
            if r.len == 0 {
                &[]
            } else {
                // SAFETY: guaranteed by the caller; an array of N numbers
                // has the layout of N numbers.
                unsafe { core::slice::from_raw_parts(r.ptr as usize as *const [f64; N], n) }
            }
        }
        /// `n` bytes at `r`.
        ///
        /// # Safety
        /// `r` holds at least `n` bytes.
        #[inline(always)]
        unsafe fn bytes<'a>(r: Raw<u32>, n: usize) -> &'a [u8] {
            if r.len == 0 {
                &[]
            } else {
                // SAFETY: guaranteed by the caller; bytes need no alignment.
                unsafe { core::slice::from_raw_parts(r.ptr as usize as *const u8, n) }
            }
        }
        let (nc, nf) = (a.n_cells as usize, a.n_faces as usize);
        let shape = Shape {
            records: (a.records as usize).min(MAX_RECORDS),
            eddies: a.eddies as usize,
        };
        let (stride_in, stride, head) = (shape.input(), shape.output(), shape.head());
        // SAFETY: guaranteed by the caller: the arrays have the lengths
        // their fields name (per node, face or cell), i is below the
        // number of parcels of `input` and `output`, and no other thread
        // writes the stretch of parcel i.
        unsafe {
            let mesh = TrackMesh {
                walk: WalkMesh {
                    points: rows::<3>(a.points, a.points.len as usize / 3),
                    face_ptr: a.face_ptr.get(),
                    face_nodes: a.face_nodes.get(),
                    owner: a.owner.get(),
                    neighbour: a.neighbour.get(),
                    cell_ptr: a.cell_ptr.get(),
                    cell_faces: a.cell_faces.get(),
                    apex: rows::<3>(a.apex, nc),
                    fan: rows::<3>(a.fan, nf),
                    n_cells: nc,
                    periodic_start: a.periodic_start as usize,
                    plane: rows::<4>(a.plane, nf),
                    convex: bytes(a.convex, nc),
                },
                cell_h: a.cell_h.get(),
                face_area: rows::<3>(a.face_area, nf),
                face_rule: bytes(a.face_rule, nf),
                face_restitution: rows::<2>(a.face_restitution, nf),
                step_limit: a.step_limit,
            };
            let gas = CellGas {
                centroid: rows::<3>(a.centroid, nc),
                u: [a.u.x.get(), a.u.y.get(), a.u.z.get()],
                grad_u: [
                    [
                        a.grad_u.g[0].x.get(),
                        a.grad_u.g[0].y.get(),
                        a.grad_u.g[0].z.get(),
                    ],
                    [
                        a.grad_u.g[1].x.get(),
                        a.grad_u.g[1].y.get(),
                        a.grad_u.g[1].z.get(),
                    ],
                    [
                        a.grad_u.g[2].x.get(),
                        a.grad_u.g[2].y.get(),
                        a.grad_u.g[2].z.get(),
                    ],
                ],
                rho: a.rho.get(),
                rho0: a.rho0,
                mu: a.mu,
                t: a.t.get(),
                cp: a.cp.get(),
                k: a.k.get(),
                tke: a.tke.get(),
                second: a.second.get(),
                epsilon: a.epsilon != 0,
            };
            let cfg = TrackConfig {
                gravity: a.gravity,
                rho_l: a.rho_l,
                cp_l: a.cp_l,
                two_way: a.two_way != 0,
                max_reynolds_change: a.max_reynolds_change,
                max_courant: a.max_courant,
                max_substeps: a.max_substeps,
                dispersion: shape.eddies > 0,
                max_eddies: a.max_eddies,
            };
            let input = core::slice::from_raw_parts(
                (a.input.ptr as usize as *const f64).add(i * stride_in),
                stride_in,
            );
            let (input, z) = input.split_at(IN);
            let (mut p, time) = unpack_in(input);
            let out = core::slice::from_raw_parts_mut(a.output.out().add(i * stride), stride);
            // the records go straight to their place behind the head
            let (head, tail) = out.split_at_mut(head);
            let t = track(
                &mesh,
                |c, x| gas.at(c, x),
                // the normal numbers of eddy j of the pass, drawn by the host
                |j| {
                    let j = 3 * j as usize;
                    (j + 3 <= z.len()).then(|| [z[j], z[j + 1], z[j + 2]])
                },
                &cfg,
                &mut p,
                time,
                &mut Packed(tail),
            );
            pack_out(&t, &p, head);
        }
    }
}
