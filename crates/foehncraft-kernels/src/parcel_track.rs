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
//! or cosine is formed here. Stage 3: drops that evaporate or take up
//! vapour ([`Evaporation`]: the d² law of SP5 with the vapour pressure of
//! water or a library liquid and the film properties of the 1/3 rule).
//! Not covered, decided by the caller for the whole pass: the
//! Peng-Robinson surface, breakup and distortion, wet solids, datums,
//! steady streams. Not covered, reported per parcel as `REDO`: a start
//! point that no tetrahedron of the parcel's cell holds, a walk that ends
//! at a processor face or fails on a one-way track (the host searches the
//! mesh for the target).
//!
//! A parcel that needs more records than the caller gave room for
//! (`FULL`) or more eddies than normal numbers (`EDDIES`) stops at the
//! start of the sub-step that ran out: a next launch goes on from there
//! with new room ([`pack_resume`]), so no sub-step is computed twice and
//! the bits stay those of a parcel followed in one go.

use crate::entry::{Entry, Raw, Raw3, RawGrad};
use crate::evaporation::{self as evap, EvapInput, EvapStep};
use crate::particle::{HeatInput, ParcelInput, eddy_times, heat_step, parcel_step_drag};
use crate::species::Species;
use crate::walk::{Walk, WalkEnd, WalkMesh, position_in, walk};
use foehncraft_core::Real;

/// How the body ended for a parcel.
pub mod status {
    /// Tracked to the end of the pass (or to its fate).
    pub const DONE: u32 = 0;
    /// Not covered: the host tracks the parcel from its start.
    pub const REDO: u32 = 1;
    /// The parcel needs more exchange records than it was given: it
    /// stands at the start of the sub-step that found no room, and a
    /// launch with new room goes on from there ([`super::track`] with `from`),
    /// or the host tracks it as after [`REDO`].
    pub const FULL: u32 = 2;
    /// The parcel entered more eddies than it was given normal numbers
    /// for: as [`FULL`], with the numbers of its next eddies.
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
    /// Mass fraction of the vapour of the liquid; NaN without the vapour.
    pub y_v: f64,
    /// The thermodynamic pressure p₀ (Pa).
    pub p0: f64,
    /// Molar mass of the gas without the vapour (kg/mol).
    pub m_gas: f64,
    /// Diffusivity of the vapour (m²/s); zero: no evaporation.
    pub diff: f64,
}

impl GasPoint {
    /// True when the gas exchanges heat with the parcels.
    #[inline(always)]
    pub fn has_heat(&self) -> bool {
        self.t.is_finite() && self.k > 0.0 && self.cp > 0.0
    }

    /// True when the gas carries the vapour of the liquid (evaporation).
    #[inline(always)]
    pub fn has_vapour(&self) -> bool {
        self.y_v.is_finite() && self.diff > 0.0 && self.p0 > 0.0 && self.has_heat()
    }
}

/// The evaporation of the drops of a pass (SP5): the model, the limits of
/// its sub-steps (D251), the liquid, its vapour and the carrier gases of
/// the film. The gas properties are those of the film by the 1/3 rule
/// (D321) or of the gas at the drop, the surface follows Raoult's law
/// with the vapour pressure of the liquid.
#[derive(Clone, Copy, Debug)]
pub struct Evaporation {
    /// The model ([`crate::evaporation::model`]).
    pub model: u32,
    /// Largest relative change of d² in a sub-step.
    pub max_mass_change: f64,
    /// Largest change of the drop temperature in a sub-step (K).
    pub max_temperature_change: f64,
    /// A drop below this diameter whose life ends inside a sub-step
    /// finishes there (m).
    pub min_diameter: f64,
    /// Latent heat of the liquid at `latent_t` (J/kg).
    pub latent: f64,
    /// Temperature of `latent` (K).
    pub latent_t: f64,
    /// The liquid of the vapour pressure law: its index in
    /// [`crate::liquids::ALL`], or [`WATER_LAW`] for the equation of
    /// Wagner and Pruss ([`crate::evaporation::water`]).
    pub liquid: u32,
    /// The vapour (the first) and the carrier gases of the film.
    pub gases: [Species; FILM_GASES],
    /// The mass fractions of the carrier gases among themselves, at their
    /// places in `gases` (the first is not read).
    pub carrier: [f64; FILM_GASES],
    /// Gases of the film by the 1/3 rule, with the vapour; below two: the
    /// properties of the gas at the drop.
    pub film: u32,
}

/// Most gases of a film a pass carries: the vapour and the carrier gases.
pub const FILM_GASES: usize = 7;

/// [`Evaporation::liquid`] of the vapour pressure equation of water.
pub const WATER_LAW: u32 = u32::MAX;

impl Evaporation {
    /// No evaporation: what the argument block of a pass carries then
    /// (model zero).
    pub const NONE: Self = {
        let gas = Species {
            molar_mass: 0.0,
            t_range: [0.0; 3],
            low: [0.0; 7],
            high: [0.0; 7],
            well_depth: 0.0,
            diameter: 0.0,
            dipole: 0.0,
            geometry: 0,
        };
        Self {
            model: 0,
            max_mass_change: 0.0,
            max_temperature_change: 0.0,
            min_diameter: 0.0,
            latent: 0.0,
            latent_t: 0.0,
            liquid: WATER_LAW,
            gases: [gas; FILM_GASES],
            carrier: [0.0; FILM_GASES],
            film: 0,
        }
    };

    /// Saturation pressure of the liquid at `t` (Pa).
    #[inline(always)]
    pub fn saturation_pressure(&self, t: f64) -> f64 {
        if self.liquid == WATER_LAW {
            evap::water::saturation_pressure(t)
        } else {
            crate::liquids::by_index(self.liquid).saturation_pressure(t)
        }
    }

    /// Enthalpy of the vapour at `t` (J/kg, the reference of the species
    /// data).
    #[inline(always)]
    fn h(&self, t: f64) -> f64 {
        let v = &self.gases[0];
        crate::species::R * t * v.h_over_rt(t) / v.molar_mass
    }

    /// Latent heat of the liquid of specific heat `cp_l` at `t` (J/kg):
    /// Kirchhoff's law from the latent heat at [`Evaporation::latent_t`].
    #[inline(always)]
    pub fn latent_heat(&self, cp_l: f64, t: f64) -> f64 {
        self.latent + self.h(t) - self.h(self.latent_t) - cp_l * (t - self.latent_t)
    }

    /// Enthalpy of the vapour at `t` in the reference of the parcels
    /// (J/kg): c_l T + L(T).
    #[inline(always)]
    pub fn vapour_enthalpy(&self, cp_l: f64, t: f64) -> f64 {
        cp_l * t + self.latent_heat(cp_l, t)
    }

    /// The evaporation of a drop of diameter `d` and temperature `tp` over
    /// `dt` in the gas `gs` at the particle Reynolds number `re`; `None`
    /// when it does not evaporate.
    #[inline(always)]
    pub fn step(
        &self,
        gs: &GasPoint,
        (rho_l, cp_l): (f64, f64),
        d: f64,
        tp: f64,
        re: f64,
        dt: f64,
    ) -> Option<EvapStep> {
        if !gs.has_vapour() || d <= 0.0 {
            return None;
        }
        let v = &self.gases[0];
        let psat = self.saturation_pressure(tp);
        // the gas properties: of the film by the 1/3 rule (D321) or of the
        // gas at the drop; with the film, Re takes the film viscosity and
        // the gas density (Abramzon and Sirignano 1989)
        let n = self.film as usize;
        let (rho, mu, k, cp, diff, cp_v, re) = if n >= 2 {
            let ys = evap::surface_fraction(psat, gs.p0, v.molar_mass, gs.m_gas);
            let [rho, mu, k, cp, diff, cp_v] = evap::film_properties(
                &self.gases[..n],
                &self.carrier[..n],
                (gs.t, gs.y_v),
                gs.p0,
                tp,
                ys,
            );
            (rho, mu, k, cp, diff, cp_v, re * gs.mu / mu)
        } else {
            let cp_v = v.cp(0.5 * (tp + gs.t));
            (gs.rho, gs.mu, gs.k, gs.cp, gs.diff, cp_v, re)
        };
        let (pr, sc) = (mu * cp / k, mu / (rho * diff));
        Some(evap::evaporation_step(&EvapInput {
            tp,
            tg: gs.t,
            yg: gs.y_v.clamp(0.0, 1.0 - 1e-12),
            p0: gs.p0,
            m_vapour: v.molar_mass,
            m_gas: gs.m_gas,
            psat,
            ys_surface: -1.0,
            latent: self.latent_heat(cp_l, tp),
            re,
            pr,
            sc,
            rho_g: rho,
            diff,
            k_g: k,
            cp_g: cp,
            cp_v,
            d,
            rho_l,
            cp_l,
            dt,
            model: self.model,
            sh_factor: 1.0,
            nu_factor: 1.0,
        }))
    }
}

/// ∫ m(t) dt over a sub-step of length `dt` of a drop of mass `m0` and
/// diameter `d0` that follows the d² law d² = d₀² − K t to `d1`:
/// m₀ (d₀²/K) (2/5) (1 − (d₁/d₀)⁵).
#[inline(always)]
pub fn mass_integral(m0: f64, d0: f64, d1: f64, k: f64, dt: f64) -> f64 {
    let s = k * dt / (d0 * d0);
    if s.abs() < 1e-8 || d0 <= 0.0 {
        return m0 * dt;
    }
    let r = d1 / d0;
    let r5 = r * r * r * r * r;
    m0 * d0 * d0 / k * 0.4 * (1.0 - r5)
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
    /// The evaporation of the drops, if they evaporate.
    pub evaporation: Option<Evaporation>,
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
    /// Liquid that became vapour (kg; negative: condensed).
    pub vapour: f64,
    /// Its slope to the vapour fraction of the gas: the chord to the
    /// saturation state at the drop surface (D250).
    pub vapour_slope: f64,
    /// Vapour fraction of the gas the sub-step saw.
    pub vapour_y: f64,
    /// Latent heat of the vapour (J).
    pub latent: f64,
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
    /// Liquid of the parcel that became vapour (kg).
    pub vapour: f64,
    /// Time of the pass still ahead of the parcel (s); with
    /// [`status::FULL`] and [`status::EDDIES`] at the start of the
    /// sub-step that goes on.
    pub left: f64,
    /// The time ahead at the start of the sub-step before (the time of
    /// the eddy is spent with it).
    pub last_left: f64,
    /// The cell, face and edge of the walk's tetrahedron when the last
    /// sub-step ended on an interior face; `u32::MAX`: none.
    pub on: [u32; 3],
}

/// The parcel `p` and its result back at the start `snap` of the sub-step
/// that ran out of room, with `status`.
#[inline(always)]
fn paused(p: &mut Parcel, snap: &(Parcel, Tracked), status: u32) -> Tracked {
    *p = snap.0;
    Tracked { status, ..snap.1 }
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

/// Records as [`Shape::record`] numbers each (the second field;
/// [`unpack_record`] reads them from the numbers of a parcel, where they
/// follow its [`Shape::head`]).
pub struct Packed<'a>(pub &'a mut [f64], pub usize);

impl Records for Packed<'_> {
    #[inline(always)]
    fn room(&self) -> usize {
        self.0.len() / self.1
    }
    #[inline(always)]
    fn put(&mut self, n: usize, e: Exchange) {
        pack_record(&e, &mut self.0[n * self.1..(n + 1) * self.1]);
    }
}

/// Tracks parcel `p` for the time `time` of a pass through the frozen gas
/// `gas(cell, x)` (module documentation). `records` takes the exchanges of
/// the sub-steps with two-way coupling; a parcel that needs more of them
/// than it holds is reported as [`status::FULL`], one that enters more
/// eddies than `normals` has numbers for as [`status::EDDIES`]: `p` and
/// the result then stand at the start of the sub-step that ran out, with
/// the records of the sub-steps before it, and a call with that result as
/// `from`, that `p`, the same `time`, new room for records and the
/// numbers of the next eddies (`normals(0)` for eddy [`Tracked::eddies`])
/// goes on as if the room had never ended. On [`status::REDO`] the
/// contents of `p` and `records` are not meaningful.
#[allow(clippy::too_many_arguments)]
pub fn track<G, Z, R>(
    m: &TrackMesh<'_>,
    gas: G,
    normals: Z,
    c: &TrackConfig,
    p: &mut Parcel,
    time: f64,
    records: &mut R,
    from: Option<&Tracked>,
) -> Tracked
where
    G: Fn(u32, [f64; 3]) -> GasPoint,
    Z: Fn(u32) -> Option<[f64; 3]>,
    R: Records + ?Sized,
{
    let mut out = match from {
        // the sums of the launches before go on; the records are those of
        // this launch
        Some(t) => Tracked {
            status: status::DONE,
            records: 0,
            ..*t
        },
        None => Tracked {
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
            vapour: 0.0,
            left: time,
            last_left: time,
            on: [u32::MAX; 3],
        },
    };
    let redo = |mut out: Tracked| {
        out.status = status::REDO;
        out
    };
    // the eddies the parcel had entered before this launch: `normals`
    // counts from there
    let first_eddy = out.eddies;
    let mut left = out.left;
    let tiny = 1e-14 * time.max(1e-300);
    let mut last_left = out.last_left;
    // the walk's tetrahedron when the last sub-step ended on an interior
    // face: (cell, face, edge)
    let mut on: Option<(u32, u32, u32)> =
        (out.on[0] != u32::MAX).then_some((out.on[0], out.on[1], out.on[2]));
    while left > tiny {
        // where a launch with more room goes on, if this one runs out
        out.left = left;
        out.last_left = last_left;
        out.on = match on {
            Some((cell, face, edge)) => [cell, face, edge],
            None => [u32::MAX; 3],
        };
        let snap = (*p, out);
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
                let Some(z) = normals(out.eddies - first_eddy) else {
                    return paused(p, &snap, status::EDDIES);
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
        // D251 with evaporation (SP5): a sub-step ends before d² has
        // fallen by more than max_mass_change and before the drop
        // temperature moves by more than max_temperature_change; a drop
        // below min_diameter whose life ends inside the sub-step finishes
        // there (the d² law is exact with frozen coefficients)
        let evaporating = c.evaporation.as_ref().filter(|_| gs.has_vapour());
        let liquid = (rho_p, c.cp_l);
        if let Some(ev) = evaporating
            && let Some(e) = ev.step(&gs, liquid, p.d, p.temp, s.re, sub)
        {
            let d02 = p.d * p.d;
            let mut finishing = false;
            let cut = if e.k > 0.0 && e.life <= sub && p.d < ev.min_diameter {
                finishing = true;
                e.life
            } else if e.k.abs() * sub > ev.max_mass_change * d02 {
                ev.max_mass_change * d02 / e.k.abs()
            } else {
                sub
            };
            if cut < sub {
                sub = cut;
                s = step(sub);
            }
            let mut halvings = 0;
            while !finishing && halvings < 40 {
                let Some(e) = ev.step(&gs, liquid, p.d, p.temp, s.re, sub) else {
                    break;
                };
                if (e.tp - p.temp).abs() <= ev.max_temperature_change {
                    break;
                }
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
        // the parcel temperature and the drop diameter at its end (the
        // exact relaxations of SP2b and the d² law of SP5); `None` when
        // the records are full
        let ge = 1.0 - gs.rho / rho_p;
        let slip = [gs.u[0] - p.v[0], gs.u[1] - p.v[1], gs.u[2] - p.v[2]];
        let re = gs.rho * p.d * norm(slip) / gs.mu;
        let (v0, temp0, cell0, substeps) = (p.v, p.temp, p.cell, out.substeps);
        let (d0, count) = (p.d, p.count);
        let (eu, ev) = (p.eddy_u, p.eddy_v);
        let book = |out: &mut Tracked, records: &mut R, dt: f64, v1: [f64; 3], tau: f64| {
            let es = match &evaporating {
                Some(ev) => ev.step(&gs, liquid, d0, temp0, re, dt),
                None => None,
            };
            let mut imp = [0.0; 3];
            let m1 = match &es {
                None => {
                    for k in 0..3 {
                        let w = mass * c.gravity[k] * ge * dt;
                        out.weight[k] += w;
                        imp[k] = -(mass * (v1[k] - v0[k]) - w);
                    }
                    mass
                }
                Some(e) => {
                    // the weight of the shrinking drop, ∫ m(t) dt
                    let mi = mass_integral(mass, d0, e.d, e.k, dt);
                    let m1 = mass_of(e.d, count, rho_p);
                    for k in 0..3 {
                        let w = c.gravity[k] * ge * mi;
                        out.weight[k] += w;
                        // the vapour leaves with the velocity of the drop
                        imp[k] = -(m1 * v1[k] - mass * v0[k] - w);
                    }
                    m1
                }
            };
            let (tp1, heat_decay) = match &es {
                Some(e) => (e.tp, e.decay),
                None if gs.has_heat() => {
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
                }
                None => (temp0, 1.0),
            };
            let vapour = mass - m1;
            if c.two_way {
                // the vapour slope: the chord to the saturation state at
                // the drop surface (D250)
                let (vapour_slope, heat) = match &es {
                    Some(e) => {
                        let gap = e.ys - gs.y_v;
                        let mut b = if e.d > 0.0 && gap.abs() > 1e-12 {
                            vapour / gap
                        } else {
                            0.0
                        };
                        if !(b > 0.0 && b.is_finite()) {
                            b = 0.0;
                        }
                        (b, -(m1 * c.cp_l * tp1 - mass * c.cp_l * temp0))
                    }
                    None => (0.0, -mass * c.cp_l * (tp1 - temp0)),
                };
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
                        heat,
                        heat_decay,
                        liquid_h: match &evaporating {
                            None => c.cp_l * tp1,
                            // the heat of the drop follows a change of its
                            // evaporation only as far as it relaxes in the
                            // step: the latent heat with the weight e_h
                            Some(ev) => {
                                let hl = c.cp_l * tp1;
                                hl + heat_decay * (ev.vapour_enthalpy(c.cp_l, tp1) - hl)
                            }
                        },
                        turb: -mass
                            * f
                            * (eu[0] * (eu[0] - ev[0])
                                + eu[1] * (eu[1] - ev[1])
                                + eu[2] * (eu[2] - ev[2])),
                        vapour,
                        vapour_slope,
                        vapour_y: if evaporating.is_some() { gs.y_v } else { 0.0 },
                        latent: match &evaporating {
                            Some(ev) if vapour != 0.0 => vapour * ev.latent_heat(c.cp_l, tp1),
                            _ => 0.0,
                        },
                    },
                );
                out.records += 1;
            }
            out.vapour += vapour;
            Some((tp1, es.map_or(d0, |e| e.d)))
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
                    let Some((tp1, d1)) = book(&mut out, records, sub, s.v, s.tau) else {
                        return paused(p, &snap, status::FULL);
                    };
                    p.temp = tp1;
                    p.d = d1;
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
                    let Some((tp1, d1)) = book(&mut out, records, tf, sf.v, sf.tau) else {
                        return paused(p, &snap, status::FULL);
                    };
                    p.temp = tp1;
                    p.d = d1;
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
                    let Some((tp1, d1)) = book(&mut out, records, tf, sf.v, sf.tau) else {
                        return paused(p, &snap, status::FULL);
                    };
                    p.temp = tp1;
                    p.d = d1;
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
                let Some((tp1, d1)) = book(&mut out, records, sub, s.v, s.tau) else {
                    return paused(p, &snap, status::FULL);
                };
                p.temp = tp1;
                p.d = d1;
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
                let Some((tp1, d1)) = book(&mut out, records, thit, sh.v, sh.tau) else {
                    return paused(p, &snap, status::FULL);
                };
                p.temp = tp1;
                p.d = d1;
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
    out.left = left;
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
pub const OUT: usize = 33;
/// Numbers that follow the [`IN`] numbers of a parcel that goes on where
/// a launch before ran out of room ([`pack_resume`]).
pub const RESUME: usize = 16;
/// Numbers of one exchange record.
pub const EX: usize = 11;
/// Numbers that follow the [`EX`] numbers of a record of a spray that
/// evaporates: the vapour, its slope, the vapour fraction of the gas and
/// the latent heat.
pub const EX_VAPOUR: usize = 4;
/// Most exchange records per parcel a device entry is asked for.
pub const MAX_RECORDS: usize = 1 << 12;
/// Numbers that follow the [`OUT`] numbers of a parcel with dispersion:
/// the eddies it entered and those held to the end of the pass.
pub const OUT_EDDIES: usize = 2;
/// Numbers that follow those of a parcel of a spray that evaporates: the
/// drop diameter at the end and the liquid that became vapour.
pub const OUT_VAPOUR: usize = 2;

/// The layout of the packed numbers of one launch: the exchange records
/// per parcel in the result, the eddies each parcel brings its normal
/// numbers for (zero: no dispersion), whether the drops evaporate and
/// whether the parcels go on from a launch before.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Shape {
    /// Exchange records per parcel.
    pub records: usize,
    /// Eddies per parcel with their three standard normal numbers.
    pub eddies: usize,
    /// The drops evaporate: the diameter and the vapour come back.
    pub vapour: bool,
    /// The parcels go on where a launch before ran out of room: their
    /// [`RESUME`] numbers follow the [`IN`] numbers.
    pub resume: bool,
}

impl Shape {
    /// Numbers of one parcel that go in: [`IN`], [`RESUME`] for parcels
    /// that go on, and three per eddy.
    #[inline(always)]
    pub fn input(&self) -> usize {
        self.normals_at() + 3 * self.eddies
    }

    /// Where the normal numbers of the eddies of a parcel start.
    #[inline(always)]
    pub fn normals_at(&self) -> usize {
        IN + if self.resume { RESUME } else { 0 }
    }

    /// Numbers of one parcel that come back before its records.
    #[inline(always)]
    pub fn head(&self) -> usize {
        self.vapour_at() + if self.vapour { OUT_VAPOUR } else { 0 }
    }

    /// Where the [`OUT_VAPOUR`] numbers of a parcel start.
    #[inline(always)]
    fn vapour_at(&self) -> usize {
        if self.eddies > 0 {
            OUT + OUT_EDDIES
        } else {
            OUT
        }
    }

    /// Numbers of one exchange record.
    #[inline(always)]
    pub fn record(&self) -> usize {
        if self.vapour { EX + EX_VAPOUR } else { EX }
    }

    /// Numbers of one parcel that come back.
    #[inline(always)]
    pub fn output(&self) -> usize {
        self.head() + self.records * self.record()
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
/// the [`Shape::head`] numbers `a` of the layout `shape` (the records
/// follow them, [`pack_record`]).
#[inline]
pub fn pack_out(t: &Tracked, p: &Parcel, shape: Shape, a: &mut [f64]) {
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
    a[28] = t.left;
    a[29] = t.last_left;
    for k in 0..3 {
        a[30 + k] = f64::from(t.on[k]);
    }
    if shape.eddies > 0 {
        a[OUT] = f64::from(t.eddies);
        a[OUT + 1] = f64::from(t.held_eddies);
    }
    if shape.vapour {
        let v = shape.vapour_at();
        a[v] = p.d;
        a[v + 1] = t.vapour;
    }
}

/// What a parcel that ran out of room ([`status::FULL`],
/// [`status::EDDIES`]) brings to the launch that goes on, from its result
/// `t`, as [`RESUME`] numbers: the time ahead, the tetrahedron of the
/// walk and the sums so far.
#[inline]
pub fn pack_resume(t: &Tracked, a: &mut [f64]) {
    a[0] = t.left;
    a[1] = t.last_left;
    for k in 0..3 {
        a[2 + k] = f64::from(t.on[k]);
    }
    a[5] = t.rebounds as f64;
    a[6] = t.substeps as f64;
    a[7..10].copy_from_slice(&t.weight);
    a[10..13].copy_from_slice(&t.walls);
    a[13] = f64::from(t.eddies);
    a[14] = f64::from(t.held_eddies);
    a[15] = t.vapour;
}

/// The reverse of [`pack_resume`]: the `from` of [`track`].
#[inline]
pub fn unpack_resume(a: &[f64]) -> Tracked {
    Tracked {
        status: status::DONE,
        fate: fate::ACTIVE,
        face: u32::MAX,
        rebounds: a[5] as u64,
        substeps: a[6] as u64,
        weight: [a[7], a[8], a[9]],
        walls: [a[10], a[11], a[12]],
        used: 0.0,
        records: 0,
        eddies: a[13] as u32,
        held_eddies: a[14] as u32,
        vapour: a[15],
        left: a[0],
        last_left: a[1],
        on: [a[2] as u32, a[3] as u32, a[4] as u32],
    }
}

/// The pass of one parcel from its packed numbers `input`
/// ([`Shape::input`] of `shape`) to its packed result `out`
/// ([`Shape::output`]): [`track`] with the records straight at their place
/// behind the head. What a device runs per parcel.
#[inline(always)]
pub fn track_packed<G>(
    m: &TrackMesh<'_>,
    gas: G,
    c: &TrackConfig,
    shape: Shape,
    input: &[f64],
    out: &mut [f64],
) where
    G: Fn(u32, [f64; 3]) -> GasPoint,
{
    let (a, z) = input.split_at(shape.normals_at());
    let (mut p, time) = unpack_in(a);
    let from = shape.resume.then(|| unpack_resume(&a[IN..]));
    let (head, tail) = out.split_at_mut(shape.head());
    let t = track(
        m,
        gas,
        // the normal numbers of the next eddies, drawn by the host
        |j| {
            let j = 3 * j as usize;
            (j + 3 <= z.len()).then(|| [z[j], z[j + 1], z[j + 2]])
        },
        c,
        &mut p,
        time,
        &mut Packed(tail, shape.record()),
        from.as_ref(),
    );
    pack_out(&t, &p, shape, head);
}

/// Exchange record `e` as the [`Shape::record`] numbers `r`: [`EX`], or
/// with the vapour [`EX`] and [`EX_VAPOUR`].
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
    if r.len() >= EX + EX_VAPOUR {
        r[11] = e.vapour;
        r[12] = e.vapour_slope;
        r[13] = e.vapour_y;
        r[14] = e.latent;
    }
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
    // the drop of a spray that evaporates comes back with its diameter
    let (d, vapour) = if shape.vapour {
        let v = shape.vapour_at();
        (a[v], a[v + 1])
    } else {
        (d, 0.0)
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
            vapour,
            left: a[28],
            last_left: a[29],
            on: [a[30] as u32, a[31] as u32, a[32] as u32],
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
    let (h, n) = (shape.head(), shape.record());
    let r = &a[h + k * n..h + (k + 1) * n];
    let v = |j: usize| if shape.vapour { r[EX + j] } else { 0.0 };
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
        vapour: v(0),
        vapour_slope: v(1),
        vapour_y: v(2),
        latent: v(3),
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
    /// Mass fraction of the vapour per cell; empty: no vapour.
    pub y: &'a [f64],
    /// Molar mass of the gas without the vapour per cell (with `y`).
    pub m_gas: &'a [f64],
    /// Diffusivity of the vapour per cell (with `y`).
    pub diff: &'a [f64],
    /// The thermodynamic pressure p₀ (Pa).
    pub p0: f64,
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
            y_v: if self.y.is_empty() {
                f64::NAN
            } else {
                self.y[c]
            },
            p0: self.p0,
            m_gas: if self.y.is_empty() {
                0.028_965
            } else {
                self.m_gas[c]
            },
            diff: if self.y.is_empty() { 0.0 } else { self.diff[c] },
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
    /// Mass fraction of the vapour per cell; empty: no vapour.
    pub y: Raw<f64>,
    /// Molar mass of the gas without the vapour per cell (with `y`).
    pub m_gas: Raw<f64>,
    /// Diffusivity of the vapour per cell (with `y`).
    pub diff: Raw<f64>,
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
    /// The thermodynamic pressure p₀ (Pa).
    pub p0: f64,
    /// The evaporation ([`Evaporation`]): largest relative change of d²
    /// in a sub-step.
    pub max_mass_change: f64,
    /// Largest change of the drop temperature in a sub-step (K).
    pub max_temperature_change: f64,
    /// Diameter below which a drop finishes inside a sub-step (m).
    pub min_diameter: f64,
    /// Latent heat of the liquid at `latent_t` (J/kg).
    pub latent: f64,
    /// Temperature of `latent` (K).
    pub latent_t: f64,
    /// The vapour of the liquid and the carrier gases of the film.
    pub gases: [Species; FILM_GASES],
    /// The mass fractions of the carrier gases among themselves.
    pub carrier: [f64; FILM_GASES],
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
    /// The evaporation model ([`crate::evaporation::model`]); zero: the
    /// drops do not evaporate.
    pub evaporation: u32,
    /// The liquid of the vapour pressure law ([`Evaporation::liquid`]).
    pub liquid: u32,
    /// Gases of the film ([`Evaporation::film`]).
    pub film: u32,
    /// 1: the parcels go on from a launch before ([`Shape::resume`]).
    pub resume: u32,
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
            vapour: a.evaporation != 0,
            resume: a.resume != 0,
        };
        let (stride_in, stride) = (shape.input(), shape.output());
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
                y: a.y.get(),
                m_gas: a.m_gas.get(),
                diff: a.diff.get(),
                p0: a.p0,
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
                evaporation: (a.evaporation != 0).then_some(Evaporation {
                    model: a.evaporation,
                    max_mass_change: a.max_mass_change,
                    max_temperature_change: a.max_temperature_change,
                    min_diameter: a.min_diameter,
                    latent: a.latent,
                    latent_t: a.latent_t,
                    liquid: a.liquid,
                    gases: a.gases,
                    carrier: a.carrier,
                    film: a.film,
                }),
            };
            let input = core::slice::from_raw_parts(
                (a.input.ptr as usize as *const f64).add(i * stride_in),
                stride_in,
            );
            let out = core::slice::from_raw_parts_mut(a.output.out().add(i * stride), stride);
            track_packed(&mesh, |c, x| gas.at(c, x), &cfg, shape, input, out);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_argument_block_fits_a_kernel_launch() {
        // CUDA passes the block by value: at most 4096 bytes of arguments
        // with the count before it
        assert!(
            core::mem::size_of::<ParcelTrackArgs>() + 8 <= 4096,
            "{} bytes",
            core::mem::size_of::<ParcelTrackArgs>()
        );
    }

    #[test]
    fn the_packed_numbers_of_a_drop_that_evaporates_come_back() {
        for (eddies, vapour) in [(0, false), (3, false), (0, true), (2, true)] {
            let shape = Shape {
                records: 2,
                eddies,
                vapour,
                resume: false,
            };
            let p = Parcel {
                x: [0.1, 0.2, 0.3],
                v: [1.0, 2.0, 3.0],
                d: 2e-5,
                count: 40.0,
                temp: 321.0,
                cell: 7,
                eddy_u: [0.4, 0.5, 0.6],
                eddy_v: [0.04, 0.05, 0.06],
                eddy_left: 1e-3,
            };
            let t = Tracked {
                status: status::DONE,
                fate: fate::ACTIVE,
                face: u32::MAX,
                rebounds: 1,
                substeps: 5,
                weight: [0.0, 0.0, -1e-9],
                walls: [1e-9, 0.0, 0.0],
                used: 0.01,
                records: 2,
                eddies: if eddies > 0 { 3 } else { 0 },
                held_eddies: u32::from(eddies > 0),
                vapour: if vapour { 3e-12 } else { 0.0 },
                left: 0.004,
                last_left: 0.006,
                on: [7, 31, 2],
            };
            let e = Exchange {
                cell: 7,
                sub: 2,
                impulse: [1e-9, 2e-9, 3e-9],
                dt: 1e-3,
                decay: 0.5,
                heat: -1e-6,
                heat_decay: 0.25,
                liquid_h: 1.3e6,
                turb: 1e-12,
                vapour: if vapour { 1e-12 } else { 0.0 },
                vapour_slope: if vapour { 1e-10 } else { 0.0 },
                vapour_y: if vapour { 0.02 } else { 0.0 },
                latent: if vapour { 2e-6 } else { 0.0 },
            };
            let mut a = [0.0; 80];
            let a = &mut a[..shape.output()];
            let (head, tail) = a.split_at_mut(shape.head());
            pack_out(&t, &p, shape, head);
            let mut r = Packed(tail, shape.record());
            assert_eq!(r.room(), 2);
            r.put(1, e);
            // a drop that does not evaporate comes back with the diameter
            // it went in with
            let (t1, p1) = unpack_out(a, shape, p.d, p.count);
            assert_eq!(
                (t1.records, t1.eddies, t1.held_eddies),
                (2, t.eddies, t.held_eddies)
            );
            assert_eq!(t1.vapour, t.vapour);
            assert_eq!(
                (p1.d, p1.temp, p1.cell, p1.eddy_left),
                (p.d, 321.0, 7, 1e-3)
            );
            assert_eq!(unpack_record(a, shape, 1), e);
            assert_eq!(unpack_record(a, shape, 0), Exchange::default());
            // what the launch that goes on reads of the result
            assert_eq!((t1.left, t1.last_left, t1.on), (0.004, 0.006, [7, 31, 2]));
            let mut r = [0.0; RESUME];
            pack_resume(&t1, &mut r);
            let t2 = unpack_resume(&r);
            assert_eq!(
                (t2.left, t2.last_left, t2.on, t2.rebounds, t2.substeps),
                (0.004, 0.006, [7, 31, 2], 1, 5)
            );
            assert_eq!((t2.weight, t2.walls), (t.weight, t.walls));
            assert_eq!(
                (t2.eddies, t2.held_eddies, t2.vapour, t2.records),
                (t.eddies, t.held_eddies, t.vapour, 0)
            );
        }
    }
}
