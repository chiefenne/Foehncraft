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
//! (D249) up to the capacity the caller gives. Not covered, decided by the
//! caller for the whole pass: turbulent dispersion, evaporation, breakup
//! and distortion, wet solids, datums, steady streams. Not covered,
//! reported per parcel as `REDO`: a start point that no tetrahedron of the
//! parcel's cell holds, a walk that ends at a processor face or fails on a
//! one-way track (the host searches the mesh for the target), and more
//! records than the capacity.

use crate::particle::{HeatInput, ParcelInput, heat_step, parcel_step_drag};
use crate::walk::{Walk, WalkEnd, WalkMesh, position_in, walk};
use foehncraft_core::Real;

/// How the body ended for a parcel.
pub mod status {
    /// Tracked to the end of the pass (or to its fate).
    pub const DONE: u32 = 0;
    /// Not covered: the host tracks the parcel from its start.
    pub const REDO: u32 = 1;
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

/// Tracks parcel `p` for the time `time` of a pass through the frozen gas
/// `gas(cell, x)` (module documentation). `records` takes the exchanges of
/// the sub-steps with two-way coupling; a parcel that needs more of them
/// than it holds is reported as [`status::REDO`]. On `REDO` the contents of
/// `p` and `records` are not meaningful.
pub fn track<G: Fn(u32, [f64; 3]) -> GasPoint>(
    m: &TrackMesh<'_>,
    gas: G,
    c: &TrackConfig,
    p: &mut Parcel,
    time: f64,
    records: &mut [Exchange],
) -> Tracked {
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
    };
    let redo = |mut out: Tracked| {
        out.status = status::REDO;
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
        let gs = gas(p.cell, p.x);
        let h = m.cell_h[p.cell as usize];
        // no turbulence for the parcel: it sees the mean gas
        p.eddy_u = [0.0; 3];
        p.eddy_v = [0.0; 3];
        p.eddy_left = 0.0;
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
        let book =
            |out: &mut Tracked, records: &mut [Exchange], dt: f64, v1: [f64; 3], tau: f64| {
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
                    if n >= records.len() {
                        return None;
                    }
                    let decay = (-(dt / tau)).exp_of();
                    let f = 1.0 - (-(dt / tau)).exp_of();
                    records[n] = Exchange {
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
                    };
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
                        return redo(out);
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
                        return redo(out);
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
                        return redo(out);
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
                    return redo(out);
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
                    return redo(out);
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
