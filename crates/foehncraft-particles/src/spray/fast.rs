//! The parcels of a pass that the single-source tracking kernel covers
//! (GPU plan G8): `foehncraft_kernels::parcel_track` follows a parcel
//! through its sub-steps and gives the bits of [`Spray::track`]; a parcel
//! it does not cover is tracked by [`Spray::track`] from its start. The
//! kernel is the body a GPU runs with one thread per parcel; here the CPU
//! threads run it, so a CPU run takes the path of a GPU run.

use super::{Eddy, Env, Exhausted, Fate, Gas, One, Outcome, Pass, Release, Spray, TrackOpts};
use crate::config::{BoundaryMode, DragLaw, Tracker};
use crate::coupling::Record;
use crate::spreading::SpreadGas;
use anyhow::{Result, bail};
use foehncraft_core::rng::stream;
use foehncraft_kernels::parcel_track::{
    self as pt, Exchange, GasPoint, Parcel, Shape, TrackConfig, TrackMesh, Tracked, fate, rule,
    status,
};
use foehncraft_mesh::locate::step_limit;
use rayon::prelude::*;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

/// Records per parcel of the first pass on a device.
pub(super) const FIRST_RECORDS: usize = 4;

/// Eddies per parcel of the first pass on a device (turbulent dispersion).
pub(super) const FIRST_EDDIES: usize = 2;

/// The standard normal numbers of eddy `n` of parcel `id`: those
/// `Spray::new_eddy` draws (stream `SPRAY_DISPERSION`, keyed by the parcel
/// and its eddy count), zero for the z component of a planar case.
fn eddy_normals(planar: bool, id: u64, n: u64) -> [f64; 3] {
    let mut z = [0.0; 3];
    let comps = if planar { 2 } else { 3 };
    for (k, zk) in z.iter_mut().enumerate().take(comps) {
        *zk = super::normal([stream::SPRAY_DISPERSION, id, n, 2 * k as u64]);
    }
    z
}

/// Exchange records of one parcel in a pass that the kernel holds on the
/// host; a parcel with more sub-steps goes to the general tracker.
pub const RECORDS: usize = 64;

/// The share of the parcels of a pass (a fraction) whose records and
/// eddies the first round of the next pass has room for.
const FIRST_SHARE: (usize, usize) = (3, 4);

/// The room for records and eddies of a round over that of the round
/// before, for the parcels that go on.
const MORE_ROOM: usize = 2;

/// Most rounds of a pass on a device; the general tracker follows the
/// parcels that are not at their end then.
const MOST_ROUNDS: usize = 24;

/// What the kernel reads of the mesh beside the walk arrays, kept between
/// passes while the mesh does not change.
pub struct FastMesh {
    /// The cell volumes the sizes were computed from.
    volumes: Vec<f64>,
    /// A sum over the bits of the mesh points.
    points: u64,
    cell_h: Vec<f64>,
    face_rule: Vec<u8>,
    face_restitution: Vec<[f64; 2]>,
    stamp: u64,
}

/// The stamps given out so far ([`FastMesh::stamp`]).
static STAMPS: AtomicU64 = AtomicU64::new(0);

/// A sum over the bits of `points` that a moved point changes.
fn point_sum(points: &[[f64; 3]]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for p in points {
        for x in p {
            h = (h ^ x.to_bits()).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

impl FastMesh {
    /// The arrays of the kernel on the mesh of `env` (the mesh these
    /// arrays were built for).
    pub fn mesh<'a>(&'a self, env: &Env<'a>) -> TrackMesh<'a> {
        TrackMesh {
            walk: env.loc.walk_mesh(),
            cell_h: &self.cell_h,
            face_area: &env.geo.face_area,
            face_rule: &self.face_rule,
            face_restitution: &self.face_restitution,
            step_limit: step_limit(env.mesh.n_cells),
        }
    }

    /// A number no other set of arrays of this process has: a device keeps
    /// its copy of the mesh while the stamp stays.
    pub fn stamp(&self) -> u64 {
        self.stamp
    }
}

/// A pass that has begun ([`Spray::pass_begin`]): the parcels released in
/// the step and the parcels of the pass packed for the tracking kernel.
pub struct Begun {
    release: Release,
    t1: f64,
    dt: f64,
    /// The numbers of the first round per parcel (`Shape::input` of
    /// `first`); empty when the kernel does not cover the spray.
    input: Vec<f64>,
    /// Records and eddies per parcel of the first round on a device.
    first: Shape,
    /// Most records a parcel can leave (one per sub-step).
    most_records: usize,
    /// Most eddies a parcel is given normal numbers for.
    most_eddies: usize,
    /// The identity of each parcel and the eddies it had entered before
    /// the pass (the keys of its normal numbers).
    keys: Vec<[u64; 2]>,
    /// A planar case: the eddies have no z component.
    planar: bool,
}

impl Begun {
    /// The parcels of the pass packed for the kernel (the numbers of the
    /// first round), when the kernel covers the spray and the pass has
    /// parcels.
    pub fn input(&self) -> Option<&[f64]> {
        (!self.input.is_empty()).then_some(&self.input[..])
    }

    /// The next round of the pass for a device, given the results
    /// `tracks` of the rounds before: first all parcels with the records
    /// (none one way) and the eddies (none without dispersion) most
    /// parcels of the last pass needed; then the parcels that ran out of
    /// room ([`status::FULL`], [`status::EDDIES`]) go on from where they
    /// stand with more room, until none is left. `None`: nothing more to
    /// run.
    pub fn round(&self, tracks: &Tracks) -> Option<Round<'_>> {
        if self.input.is_empty() {
            return None;
        }
        let Some(last) = tracks.parts.last() else {
            return Some(Round {
                input: std::borrow::Cow::Borrowed(&self.input),
                shape: self.first,
                parcels: None,
            });
        };
        if tracks.parts.len() >= MOST_ROUNDS {
            // (the general tracker follows what is left)
            return None;
        }
        let was = last.shape;
        let (mut any_full, mut any_eddies) = (false, false);
        let again: Vec<u32> = (0..tracks.at.len())
            .filter(|&i| match tracks.of(i).0[0] as u32 {
                status::FULL => {
                    any_full = true;
                    true
                }
                status::EDDIES => {
                    any_eddies = true;
                    true
                }
                _ => false,
            })
            .map(|i| i as u32)
            .collect();
        if again.is_empty() {
            return None;
        }
        let shape = Shape {
            records: if any_full {
                (was.records * MORE_ROOM).min(self.most_records)
            } else {
                was.records
            },
            eddies: if any_eddies {
                (was.eddies * MORE_ROOM).min(self.most_eddies)
            } else {
                was.eddies
            },
            vapour: was.vapour,
            resume: true,
        };
        let from = self.first.input();
        let stride = shape.input();
        let mut input = vec![0.0; again.len() * stride];
        input
            .par_chunks_exact_mut(stride)
            .zip(&again)
            .for_each(|(a, &i)| {
                let i = i as usize;
                // the parcel as it went in: its diameter, its droplets and
                // the time of its pass
                let first = &self.input[i * from..i * from + pt::IN];
                let (out, sh) = tracks.of(i);
                let (t, q) = pt::unpack_out(out, sh, first[6], first[7]);
                let (head, z) = a.split_at_mut(shape.normals_at());
                pt::pack_in(&q, first[17], &mut head[..pt::IN]);
                pt::pack_resume(&t, &mut head[pt::IN..]);
                let [id, n] = self.keys[i];
                for (j, zj) in z.as_chunks_mut::<3>().0.iter_mut().enumerate() {
                    let eddy = n + u64::from(t.eddies) + 1 + j as u64;
                    zj.copy_from_slice(&eddy_normals(self.planar, id, eddy));
                }
            });
        Some(Round {
            input: std::borrow::Cow::Owned(input),
            shape,
            parcels: Some(again),
        })
    }
}

/// One launch of the tracking kernel on a device ([`Begun::round`]).
pub struct Round<'a> {
    /// The packed parcels, `Shape::input` numbers of `shape` each.
    pub input: std::borrow::Cow<'a, [f64]>,
    /// Exchange records per parcel in the result, and eddies per parcel
    /// with their normal numbers in `input`.
    pub shape: Shape,
    /// The parcels of the round in the pass; `None`: all.
    parcels: Option<Vec<u32>>,
}

/// The packed results of a device for the parcels of a pass, round by
/// round: `Shape::output` numbers per parcel of a round.
#[derive(Default)]
pub struct Tracks {
    parts: Vec<Part>,
    /// Round and place in it of the last result of each parcel.
    at: Vec<(u32, u32)>,
}

struct Part {
    out: Vec<f64>,
    shape: Shape,
    /// Round and place in it of the result each parcel of this round
    /// went on from; empty for the first round.
    before: Vec<(u32, u32)>,
}

impl Tracks {
    /// Takes the result `out` of `round`.
    pub fn add(&mut self, round: &Round, out: Vec<f64>) -> Result<()> {
        let n = round.input.len() / round.shape.input();
        let stride = round.shape.output();
        if out.len() != n * stride {
            bail!(
                "{} numbers of the device for {n} parcels, {} expected",
                out.len(),
                n * stride
            );
        }
        let part = self.parts.len() as u32;
        let mut before = Vec::new();
        match &round.parcels {
            None => self.at = (0..n as u32).map(|k| (part, k)).collect(),
            Some(list) => {
                before.reserve(list.len());
                for (k, &i) in list.iter().enumerate() {
                    before.push(self.at[i as usize]);
                    self.at[i as usize] = (part, k as u32);
                }
            }
        }
        self.parts.push(Part {
            out,
            shape: round.shape,
            before,
        });
        Ok(())
    }

    /// True before the first round.
    pub fn is_empty(&self) -> bool {
        self.parts.is_empty()
    }

    /// Rounds run.
    pub fn rounds(&self) -> usize {
        self.parts.len()
    }

    /// The numbers of parcel `i` (its last result) and their layout.
    fn of(&self, i: usize) -> (&[f64], Shape) {
        self.result(self.at[i])
    }

    /// The numbers of the result at `at` (round, place) and their layout.
    fn result(&self, at: (u32, u32)) -> (&[f64], Shape) {
        let p = &self.parts[at.0 as usize];
        let stride = p.shape.output();
        let k = at.1 as usize;
        (&p.out[k * stride..(k + 1) * stride], p.shape)
    }

    /// The results of parcel `i`, round by round (one, or the stretches
    /// of a parcel that went on with more room).
    fn stretches(&self, i: usize) -> Vec<(u32, u32)> {
        let mut at = self.at[i];
        let mut all = vec![at];
        while let Some(&b) = self.parts[at.0 as usize].before.get(at.1 as usize) {
            all.push(b);
            at = b;
        }
        all.reverse();
        all
    }

    /// The exchange records of parcel `i` over all its rounds, in the
    /// order of its sub-steps.
    fn exchanges(&self, i: usize) -> Vec<Exchange> {
        let mut ex = Vec::new();
        for at in self.stretches(i) {
            let (a, shape) = self.result(at);
            ex.extend((0..a[12] as usize).map(|k| pt::unpack_record(a, shape, k)));
        }
        ex
    }

    /// The exchange records parcel `i` left over all its rounds.
    fn records(&self, i: usize) -> u32 {
        let mut at = self.at[i];
        let mut n = self.result(at).0[12] as u32;
        while let Some(&b) = self.parts[at.0 as usize].before.get(at.1 as usize) {
            n += self.result(b).0[12] as u32;
            at = b;
        }
        n
    }

    /// Parcels the kernel followed to the end of the pass.
    pub fn done(&self) -> usize {
        (0..self.at.len())
            .filter(|&i| self.of(i).0[0] as u32 == status::DONE)
            .count()
    }

    /// Parcels the kernel did not finish: the general tracker follows
    /// them and needs the gas on the host.
    pub fn given_back(&self) -> usize {
        self.at.len() - self.done()
    }
}

impl Spray {
    /// True when the case asks for the kernel (`[spray] tracker =
    /// "kernel"`) and it covers the parcels of this spray (the models of
    /// stages 1 to 3): the sphere drag law, with or without turbulent
    /// dispersion and evaporation ([`Spray::kernel_evaporation`]), no
    /// breakup, distortion, wet solids or datums.
    pub fn kernel_tracks(&self) -> bool {
        self.cfg.tracker == Tracker::Kernel
            && !self.is_wet()
            && self.cfg.dense.is_none()
            && self.datums.is_empty()
            && !self.cfg.breakup.needs_properties()
            && self.cfg.breakup.drag == DragLaw::Sphere
            && (!self.evaporates() || self.kernel_evaporation().is_some())
    }

    /// The evaporation of the drops as the kernel takes it (stage 3):
    /// Raoult's law at the surface with the vapour pressure of water or of
    /// a library liquid, the gas properties of the film by the 1/3 rule
    /// with at most `FILM_GASES` gases or those of the gas at the drop.
    /// `None` without evaporation, with the Peng-Robinson surface, a film
    /// of more gases or a library liquid the kernels do not know.
    pub fn kernel_evaporation(&self) -> Option<pt::Evaporation> {
        use crate::config::Saturation;
        if !self.evaporates() || self.surface.is_some() || self.dense.is_some() {
            return None;
        }
        let v = self.vapour.as_ref()?;
        let (ev, l) = (&self.cfg.evaporation, &self.cfg.liquid);
        let liquid = match l.saturation {
            Saturation::Water => pt::WATER_LAW,
            Saturation::Library => foehncraft_kernels::liquids::index_of(l.library.as_deref()?)?,
        };
        let film = if self.film_rule() {
            self.film_gases.len()
        } else {
            0
        };
        if film > pt::FILM_GASES {
            return None;
        }
        let mut gases = [v.species; pt::FILM_GASES];
        let mut carrier = [0.0; pt::FILM_GASES];
        gases[..film].copy_from_slice(&self.film_gases[..film]);
        carrier[..film].copy_from_slice(&self.film_y[..film]);
        Some(pt::Evaporation {
            model: ev.code(),
            max_mass_change: ev.max_mass_change,
            max_temperature_change: ev.max_temperature_change,
            min_diameter: ev.min_diameter,
            latent: l.latent_heat,
            latent_t: l.latent_heat_temperature,
            liquid,
            gases,
            carrier,
            film: film as u32,
        })
    }

    /// The mesh arrays of the kernel for `env`, rebuilt when the cell
    /// volumes or the number of faces changed.
    pub fn fast_mesh(&self, env: &Env) -> Arc<FastMesh> {
        let mut kept = self.fast.lock().unwrap_or_else(|e| e.into_inner());
        let points = point_sum(env.loc.walk_mesh().points);
        if let Some(f) = kept.as_ref()
            && f.face_rule.len() == env.mesh.n_faces()
            && f.points == points
            && f.volumes == env.geo.cell_volume
        {
            return f.clone();
        }
        let n_faces = env.mesh.n_faces();
        let mut face_rule = vec![rule::INTERIOR; n_faces];
        let mut face_restitution = vec![[1.0; 2]; n_faces];
        for (b, patch) in env.mesh.boundaries.iter().enumerate() {
            let r = self.rules[b];
            let code = match r.mode {
                BoundaryMode::Stick => rule::STICK,
                BoundaryMode::Escape => rule::ESCAPE,
                BoundaryMode::Rebound => rule::REBOUND,
                BoundaryMode::Mirror => rule::MIRROR,
            };
            for f in patch.range() {
                // the first boundary that holds a face rules it
                if f < n_faces && face_rule[f] == rule::INTERIOR {
                    face_rule[f] = code;
                    face_restitution[f] = [r.e_normal, r.e_tangential];
                }
            }
        }
        let f = Arc::new(FastMesh {
            volumes: env.geo.cell_volume.clone(),
            points,
            cell_h: env.geo.cell_volume.iter().map(|v| v.cbrt()).collect(),
            face_rule,
            face_restitution,
            stamp: STAMPS.fetch_add(1, Ordering::Relaxed) + 1,
        });
        *kept = Some(f.clone());
        f
    }

    /// The constants of a pass for the kernel.
    pub fn track_config(&self) -> TrackConfig {
        TrackConfig {
            gravity: self.gravity,
            rho_l: self.cfg.liquid.density,
            cp_l: self.cfg.liquid.specific_heat,
            two_way: self.cfg.coupling.two_way(),
            max_reynolds_change: self.cfg.coupling.max_reynolds_change,
            max_courant: self.cfg.max_courant,
            max_substeps: self.cfg.max_substeps as u64,
            dispersion: self.disperses(),
            max_eddies: super::MAX_EDDIES_PER_STEP,
            evaporation: self.kernel_evaporation(),
        }
    }

    /// True with the eddy-lifetime dispersion (D243).
    fn disperses(&self) -> bool {
        self.cfg.dispersion == crate::config::Dispersion::EddyLifetime
    }

    /// Parcel `p` over `time` of a pass with the kernel: its outcome, or
    /// `None` when the kernel does not cover it.
    pub(super) fn track_fast(
        &self,
        env: &Env,
        fm: &FastMesh,
        cfg: &TrackConfig,
        gas: &dyn Gas,
        p: One,
        time: f64,
    ) -> Option<Outcome> {
        let mesh = fm.mesh(env);
        let mut q = kernel_parcel(&p);
        let mut ex = [Exchange::default(); RECORDS];
        let at = |cell: u32, x: [f64; 3]| gas_point(gas, cell, x);
        // the normal numbers of the eddies, as `Spray::new_eddy` draws them
        let z = |j: u32| Some(eddy_normals(self.planar, p.id, p.eddy.n + 1 + u64::from(j)));
        let t = pt::track(&mesh, at, z, cfg, &mut q, time, &mut ex[..], None);
        if t.status != status::DONE {
            return None;
        }
        Some(self.outcome_of(p, &t, &q, ex[..t.records as usize].iter().copied()))
    }

    /// The outcome of parcel `p` that the kernel followed to the state `q`
    /// with the result `t` and the exchange records `ex`.
    fn outcome_of(
        &self,
        mut p: One,
        t: &Tracked,
        q: &Parcel,
        ex: impl Iterator<Item = Exchange>,
    ) -> Outcome {
        p.x = q.x;
        p.v = q.v;
        p.d = q.d;
        p.temp = q.temp;
        p.cell = q.cell as usize;
        p.eddy = Eddy {
            u: q.eddy_u,
            v: q.eddy_v,
            left: q.eddy_left,
            n: p.eddy.n + u64::from(t.eddies),
        };
        p.face = None;
        let mut records: Vec<Record> = ex
            .map(|e| Record {
                cell: e.cell,
                id: p.id,
                sub: e.sub,
                impulse: e.impulse,
                slope: 0.0,
                dt: e.dt,
                decay: e.decay,
                heat: e.heat,
                heat_slope: 0.0,
                heat_decay: e.heat_decay,
                vapour: e.vapour,
                vapour_slope: e.vapour_slope,
                vapour_y: e.vapour_y,
                liquid_h: e.liquid_h,
                turb: e.turb,
                latent: e.latent,
            })
            .collect();
        let m_end = self.m_one(&p);
        let c_end = self.c_one(&p);
        crate::coupling::cap_vapour_slopes(&mut records, m_end);
        crate::coupling::set_slopes(&mut records, m_end, c_end);
        Outcome {
            p,
            fate: match t.fate {
                fate::STUCK => Fate::Stuck(t.face as usize),
                fate::ESCAPED => Fate::Escaped(t.face as usize),
                fate::LOST => Fate::Lost,
                fate::EVAPORATED => Fate::Evaporated,
                _ => Fate::Active,
            },
            rebounds: t.rebounds,
            substeps: t.substeps,
            cross: Vec::new(),
            records,
            weight: t.weight,
            walls: t.walls,
            hits: Vec::new(),
            used: t.used,
            vapour: t.vapour,
            path: Vec::new(),
            kids: Vec::new(),
            rt_breakups: 0,
            kids_shed: 0,
            act_kids: 0,
            held_eddies: u64::from(t.held_eddies),
            kernel: true,
        }
    }

    /// Begins a pass from `t0` over `dt` for a device that runs the
    /// tracking kernel (GPU plan G8): the release of the step and, when
    /// the kernel covers the spray ([`Spray::kernel_tracks`]), the parcels
    /// packed for it. [`Spray::pass_end`] makes the pass of the result.
    pub fn pass_begin(&self, env: &Env, t0: f64, dt: f64) -> Result<Begun> {
        let t1 = t0 + dt;
        let release = self.release(env, t1)?;
        let n_old = self.parcels.len();
        let n = n_old + release.fresh.len();
        let most_records = (self.cfg.max_substeps + 1).min(pt::MAX_RECORDS);
        let records = if self.cfg.coupling.two_way() {
            self.fast_records
                .load(Ordering::Relaxed)
                .clamp(2, most_records.max(2))
        } else {
            0
        };
        // one eddy more than the limit of a pass: the one held to its end
        let most_eddies = super::MAX_EDDIES_PER_STEP as usize + 1;
        let first = Shape {
            records,
            eddies: if self.disperses() {
                self.fast_eddies
                    .load(Ordering::Relaxed)
                    .clamp(1, most_eddies)
            } else {
                0
            },
            vapour: self.evaporates(),
            resume: false,
        };
        let (mut input, mut keys) = (Vec::new(), Vec::new());
        if self.kernel_tracks() {
            let stride = first.input();
            input = vec![0.0; n * stride];
            keys = vec![[0; 2]; n];
            let planar = self.planar;
            input
                .par_chunks_exact_mut(stride)
                .zip(keys.par_iter_mut())
                .enumerate()
                .for_each(|(i, (a, key))| {
                    let (p, time) = self.parcel_of(&release, i, t1, dt);
                    let (head, z) = a.split_at_mut(pt::IN);
                    pt::pack_in(&kernel_parcel(&p), time, head);
                    for (j, zj) in z.as_chunks_mut::<3>().0.iter_mut().enumerate() {
                        zj.copy_from_slice(&eddy_normals(planar, p.id, p.eddy.n + 1 + j as u64));
                    }
                    *key = [p.id, p.eddy.n];
                });
        }
        Ok(Begun {
            release,
            t1,
            dt,
            input,
            first,
            most_records: if records == 0 { 0 } else { most_records },
            most_eddies,
            keys,
            planar: self.planar,
        })
    }

    /// Parcel `i` of a pass that ends at `t1` (the parcels in the flow,
    /// then those of `release`) and the time it moves.
    fn parcel_of(&self, release: &Release, i: usize, t1: f64, dt: f64) -> (One, f64) {
        let n_old = self.parcels.len();
        let (p, time) = if i < n_old {
            (self.parcels.get(i), dt)
        } else {
            let p = release.fresh[i - n_old];
            (p, t1 - p.born)
        };
        (p, time.max(0.0))
    }

    /// The outcome of parcel `i` of a pass, which went in as `p`, from the
    /// results `o` of a device; `None` when the kernel did not follow it
    /// to its end.
    fn device_outcome(&self, o: &Tracks, i: usize, p: One) -> Option<Outcome> {
        let (a, shape) = o.of(i);
        let (t, q) = pt::unpack_out(a, shape, p.d, p.count);
        if t.status != status::DONE {
            return None;
        }
        Some(if shape.resume {
            // the records of the rounds before come first
            self.outcome_of(p, &t, &q, o.exchanges(i).into_iter())
        } else {
            let ex = (0..t.records as usize).map(|k| pt::unpack_record(a, shape, k));
            self.outcome_of(p, &t, &q, ex)
        })
    }

    /// Ends the pass `begun`. `out` is the packed result of a device for
    /// [`Begun::input`]; without it the pass runs here as [`Spray::pass`]
    /// does. `gas` follows the parcels the kernel did not finish: it may
    /// be left out only when [`Tracks::given_back`] of `out` is zero.
    pub fn pass_end(
        &self,
        env: &Env,
        begun: Begun,
        out: Option<&Tracks>,
        gas: Option<&dyn Gas>,
    ) -> Result<Pass> {
        let Begun {
            release,
            t1,
            dt,
            input,
            ..
        } = begun;
        let n = self.parcels.len() + release.fresh.len();
        if let Some(o) = out {
            if o.at.len() != n {
                bail!(
                    "pass_end: results of the device for {} parcels, {n} expected",
                    o.at.len()
                );
            }
            // the records and the eddies of the first round of the next
            // pass: what three of four parcels of this pass needed, and
            // one more (the others go on in a second round; room for
            // every parcel would be several times what the pass fills)
            let most = |mut used: Vec<u32>| {
                let k =
                    (used.len() * FIRST_SHARE.0 / FIRST_SHARE.1).min(used.len().saturating_sub(1));
                (!used.is_empty()).then(|| *used.select_nth_unstable(k).1 as usize + 1)
            };
            if let Some(v) = most((0..n).map(|i| o.records(i)).collect()) {
                self.fast_records.store(v, Ordering::Relaxed);
            }
            if self.disperses()
                && let Some(v) = most(
                    (0..n)
                        .filter(|&i| o.of(i).1.eddies > 0)
                        .map(|i| o.of(i).0[pt::OUT] as u32)
                        .collect(),
                )
            {
                self.fast_eddies.store(v, Ordering::Relaxed);
            }
        }
        let spreading = self.spreading(env)?;
        let spread = gas
            .zip(spreading.as_deref())
            .map(|(g, s)| SpreadGas::new(g, s));
        let gas = match &spread {
            Some(g) => Some(g as &dyn Gas),
            None => gas,
        };
        let kernel = (out.is_none() && !input.is_empty())
            .then(|| (self.fast_mesh(env), self.track_config()));
        let exhausted = Exhausted::new(&self.cfg);
        let tracked: Vec<Outcome> = (0..n)
            .into_par_iter()
            .map(|i| {
                let (p, time) = self.parcel_of(&release, i, t1, dt);
                if let Some(o) = out
                    && let Some(k) = self.device_outcome(o, i, p)
                {
                    return exhausted.check(k);
                }
                let Some(gas) = gas else {
                    bail!("pass_end: a parcel for the general tracker, but no gas on the host");
                };
                if let Some((fm, cfg)) = &kernel
                    && let Some(o) = self.track_fast(env, fm, cfg, gas, p, time)
                {
                    return exhausted.check(o);
                }
                exhausted.check(self.track(env, gas, p, time, t1, TrackOpts::default()))
            })
            .collect::<Result<_>>()?;
        let local = (self.cfg.dense.is_some())
            .then(|| spread.as_ref().map(|g| g.local()))
            .flatten();
        self.pass_of(env, release, tracked, local, t1, dt)
    }

    /// For tests: tracks every parcel of a pass from `t0` over `dt` with
    /// the kernel and with the general tracker, and returns the parcels the
    /// kernel finished, those it gave back, and those whose two outcomes
    /// differ in any bit (must be none).
    #[doc(hidden)]
    pub fn kernel_tracker_check(
        &self,
        env: &Env,
        gas: &dyn Gas,
        t0: f64,
        dt: f64,
    ) -> Result<[usize; 3]> {
        let t1 = t0 + dt;
        let release = self.release(env, t1)?;
        let fm = self.fast_mesh(env);
        let cfg = self.track_config();
        let n_old = self.parcels.len();
        let mut counts = [0; 3];
        for i in 0..n_old + release.fresh.len() {
            let (p, time) = if i < n_old {
                (self.parcels.get(i), dt)
            } else {
                let p = release.fresh[i - n_old];
                (p, t1 - p.born)
            };
            let time = time.max(0.0);
            let host = self.track(env, gas, p, time, t1, TrackOpts::default());
            match self.track_fast(env, &fm, &cfg, gas, p, time) {
                Some(k) => {
                    counts[0] += 1;
                    if !same_bits(&k, &host) {
                        counts[2] += 1;
                    }
                }
                None => counts[1] += 1,
            }
        }
        Ok(counts)
    }

    /// For tests: the pass from `t0` over `dt` as a device runs it, in
    /// rounds of packed parcels ([`Begun::round`]) that start with room
    /// for `room` records and eddies per parcel, with the gas of the host;
    /// every parcel also with the general tracker. Returns the parcels the
    /// rounds finished, those given back, those whose two outcomes differ
    /// in any bit (must be none), and the rounds.
    #[doc(hidden)]
    pub fn kernel_rounds_check(
        &self,
        env: &Env,
        gas: &dyn Gas,
        (t0, dt): (f64, f64),
        room: [usize; 2],
    ) -> Result<[usize; 4]> {
        self.fast_records.store(room[0], Ordering::Relaxed);
        self.fast_eddies.store(room[1], Ordering::Relaxed);
        let begun = self.pass_begin(env, t0, dt)?;
        let fm = self.fast_mesh(env);
        let mesh = fm.mesh(env);
        let cfg = self.track_config();
        let at = |cell: u32, x: [f64; 3]| gas_point(gas, cell, x);
        let mut tracks = Tracks::default();
        while let Some(round) = begun.round(&tracks) {
            let (si, so) = (round.shape.input(), round.shape.output());
            let mut out = vec![0.0; round.input.len() / si * so];
            for (a, o) in round.input.chunks_exact(si).zip(out.chunks_exact_mut(so)) {
                pt::track_packed(&mesh, at, &cfg, round.shape, a, o);
            }
            tracks.add(&round, out)?;
        }
        let mut counts = [0, 0, 0, tracks.rounds()];
        let t1 = t0 + dt;
        for i in 0..self.parcels.len() + begun.release.fresh.len() {
            let (p, time) = self.parcel_of(&begun.release, i, t1, dt);
            let host = self.track(env, gas, p, time, t1, TrackOpts::default());
            match (!tracks.is_empty())
                .then(|| self.device_outcome(&tracks, i, p))
                .flatten()
            {
                Some(k) => {
                    counts[0] += 1;
                    if !same_bits(&k, &host) {
                        counts[2] += 1;
                    }
                }
                None => counts[1] += 1,
            }
        }
        Ok(counts)
    }
}

/// The gas of the host at a parcel as the kernel takes it.
fn gas_point(gas: &dyn Gas, cell: u32, x: [f64; 3]) -> GasPoint {
    let g = gas.at(cell as usize, x);
    GasPoint {
        u: g.u,
        rho: g.rho,
        mu: g.mu,
        t: g.t,
        cp: g.cp,
        k: g.k,
        tke: g.tke,
        eps: g.eps,
        y_v: g.y_v,
        p0: g.p0,
        m_gas: g.m_gas,
        diff: g.diff,
    }
}

fn bits3(a: [f64; 3]) -> [u64; 3] {
    [a[0].to_bits(), a[1].to_bits(), a[2].to_bits()]
}

/// True when the two outcomes of a parcel without children, datums, wet
/// solid or path agree in every bit.
fn same_bits(a: &Outcome, b: &Outcome) -> bool {
    let one = |p: &One| {
        (
            p.id,
            bits3(p.x),
            bits3(p.v),
            [p.d.to_bits(), p.count.to_bits(), p.born.to_bits()],
            p.temp.to_bits(),
            (bits3(p.eddy.u), bits3(p.eddy.v), p.eddy.left.to_bits()),
            p.eddy.n,
            p.cell,
            p.face.is_none(),
        )
    };
    let rec = |r: &Record| {
        (
            (r.cell, r.id, r.sub),
            bits3(r.impulse),
            [r.slope.to_bits(), r.dt.to_bits(), r.decay.to_bits()],
            [
                r.heat.to_bits(),
                r.heat_slope.to_bits(),
                r.heat_decay.to_bits(),
            ],
            [
                r.vapour.to_bits(),
                r.vapour_slope.to_bits(),
                r.vapour_y.to_bits(),
            ],
            [r.liquid_h.to_bits(), r.turb.to_bits(), r.latent.to_bits()],
        )
    };
    one(&a.p) == one(&b.p)
        && a.p.brk == b.p.brk
        && a.fate == b.fate
        && (a.rebounds, a.substeps) == (b.rebounds, b.substeps)
        && a.records.len() == b.records.len()
        && a.records
            .iter()
            .zip(&b.records)
            .all(|(x, y)| rec(x) == rec(y))
        && bits3(a.weight) == bits3(b.weight)
        && bits3(a.walls) == bits3(b.walls)
        && a.used.to_bits() == b.used.to_bits()
        && a.vapour.to_bits() == b.vapour.to_bits()
        && b.cross.is_empty()
        && b.hits.is_empty()
        && b.kids.is_empty()
        && (b.rt_breakups, b.kids_shed, b.act_kids) == (0, 0, 0)
        && a.held_eddies == b.held_eddies
}

/// Parcel `p` as the kernel carries it.
fn kernel_parcel(p: &One) -> Parcel {
    Parcel {
        x: p.x,
        v: p.v,
        d: p.d,
        count: p.count,
        temp: p.temp,
        cell: p.cell as u32,
        eddy_u: p.eddy.u,
        eddy_v: p.eddy.v,
        eddy_left: p.eddy.left,
    }
}
