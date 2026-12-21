//! The parcels of a pass that the single-source tracking kernel covers
//! (GPU plan G8): `foehncraft_kernels::parcel_track` follows a parcel
//! through its sub-steps and gives the bits of [`Spray::track`]; a parcel
//! it does not cover is tracked by [`Spray::track`] from its start. The
//! kernel is the body a GPU runs with one thread per parcel; here the CPU
//! threads run it, so a CPU run takes the path of a GPU run.

use super::{Eddy, Env, Fate, Gas, One, Outcome, Pass, Release, Spray, TrackOpts};
use crate::config::{BoundaryMode, DragLaw};
use crate::coupling::Record;
use anyhow::{Result, bail};
use foehncraft_kernels::parcel_track::{
    self as pt, Exchange, GasPoint, Parcel, TrackConfig, TrackMesh, Tracked, fate, rule, status,
};
use foehncraft_mesh::locate::step_limit;
use rayon::prelude::*;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

/// Records per parcel of the first pass on a device.
pub(super) const FIRST_RECORDS: usize = 4;

/// Exchange records of one parcel in a pass that the kernel holds; a
/// parcel with more sub-steps goes to the general tracker.
pub const RECORDS: usize = 16;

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
    /// `parcel_track::IN` numbers per parcel; empty when the kernel does
    /// not cover the spray.
    input: Vec<f64>,
    /// Records per parcel of the first round on a device.
    records: usize,
    /// Most records a parcel can leave (one per sub-step).
    most_records: usize,
}

impl Begun {
    /// The parcels of the pass packed for the kernel (`parcel_track::IN`
    /// numbers each), when the kernel covers the spray and the pass has
    /// parcels.
    pub fn input(&self) -> Option<&[f64]> {
        (!self.input.is_empty()).then_some(&self.input[..])
    }

    /// The next round of the pass for a device, given the results
    /// `tracks` of the rounds before: first all parcels with the records
    /// most parcels of the last pass needed (none one way), then the
    /// parcels that needed more ([`status::FULL`]) with four times the
    /// records, until none is left. `None`: nothing more to run.
    pub fn round(&self, tracks: &Tracks) -> Option<Round<'_>> {
        if self.input.is_empty() {
            return None;
        }
        let Some(last) = tracks.parts.last() else {
            return Some(Round {
                input: std::borrow::Cow::Borrowed(&self.input),
                records: self.records,
                parcels: None,
            });
        };
        if last.records >= self.most_records {
            return None;
        }
        let full: Vec<u32> = (0..tracks.at.len())
            .filter(|&i| tracks.of(i).0[0] as u32 == status::FULL)
            .map(|i| i as u32)
            .collect();
        if full.is_empty() {
            return None;
        }
        let mut input = Vec::with_capacity(full.len() * pt::IN);
        for &i in &full {
            let i = i as usize;
            input.extend_from_slice(&self.input[i * pt::IN..(i + 1) * pt::IN]);
        }
        Some(Round {
            input: std::borrow::Cow::Owned(input),
            records: (last.records * 4).min(self.most_records),
            parcels: Some(full),
        })
    }
}

/// One launch of the tracking kernel on a device ([`Begun::round`]).
pub struct Round<'a> {
    /// The packed parcels, `parcel_track::IN` numbers each.
    pub input: std::borrow::Cow<'a, [f64]>,
    /// Exchange records per parcel in the result.
    pub records: usize,
    /// The parcels of the round in the pass; `None`: all.
    parcels: Option<Vec<u32>>,
}

/// The packed results of a device for the parcels of a pass, round by
/// round: `parcel_track::OUT` + records × `parcel_track::EX` numbers per
/// parcel of a round.
#[derive(Default)]
pub struct Tracks {
    parts: Vec<Part>,
    /// Round and place in it of the last result of each parcel.
    at: Vec<(u32, u32)>,
}

struct Part {
    out: Vec<f64>,
    records: usize,
}

impl Tracks {
    /// Takes the result `out` of `round`.
    pub fn add(&mut self, round: &Round, out: Vec<f64>) -> Result<()> {
        let n = round.input.len() / pt::IN;
        let stride = pt::OUT + round.records * pt::EX;
        if out.len() != n * stride {
            bail!(
                "{} numbers of the device for {n} parcels, {} expected",
                out.len(),
                n * stride
            );
        }
        let part = self.parts.len() as u32;
        match &round.parcels {
            None => self.at = (0..n as u32).map(|k| (part, k)).collect(),
            Some(list) => {
                for (k, &i) in list.iter().enumerate() {
                    self.at[i as usize] = (part, k as u32);
                }
            }
        }
        self.parts.push(Part {
            out,
            records: round.records,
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

    /// The numbers of parcel `i` (its last result).
    fn of(&self, i: usize) -> (&[f64], usize) {
        let (part, k) = self.at[i];
        let p = &self.parts[part as usize];
        let stride = pt::OUT + p.records * pt::EX;
        let k = k as usize;
        (&p.out[k * stride..(k + 1) * stride], p.records)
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
    /// True when the kernel covers the parcels of this spray (the models
    /// of stage 1): the sphere drag law, no dispersion, evaporation,
    /// breakup, distortion, wet solids or datums. `FOEHN_HOST_PARCELS` in
    /// the environment switches the kernel off (the general tracker for
    /// every parcel, for comparisons).
    pub fn kernel_tracks(&self) -> bool {
        !self.is_wet()
            && self.datums.is_empty()
            && !self.cfg.breakup.needs_properties()
            && self.cfg.breakup.drag == DragLaw::Sphere
            && self.cfg.dispersion != crate::config::Dispersion::EddyLifetime
            && !self.evaporates()
            && std::env::var_os("FOEHN_HOST_PARCELS").is_none()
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
        }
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
        let at = |cell: u32, x: [f64; 3]| {
            let g = gas.at(cell as usize, x);
            GasPoint {
                u: g.u,
                rho: g.rho,
                mu: g.mu,
                t: g.t,
                cp: g.cp,
                k: g.k,
            }
        };
        let t = pt::track(&mesh, at, cfg, &mut q, time, &mut ex[..]);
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
        p.temp = q.temp;
        p.cell = q.cell as usize;
        p.eddy = Eddy {
            u: q.eddy_u,
            v: q.eddy_v,
            left: q.eddy_left,
            n: p.eddy.n,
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
                vapour: 0.0,
                vapour_slope: 0.0,
                vapour_y: 0.0,
                liquid_h: e.liquid_h,
                turb: e.turb,
                latent: 0.0,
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
            vapour: 0.0,
            path: Vec::new(),
            kids: Vec::new(),
            rt_breakups: 0,
            kids_shed: 0,
            act_kids: 0,
            held_eddies: 0,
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
        let mut input = Vec::new();
        if self.kernel_tracks() {
            input = vec![0.0; n * pt::IN];
            input
                .par_chunks_exact_mut(pt::IN)
                .enumerate()
                .for_each(|(i, a)| {
                    let (p, time) = self.parcel_of(&release, i, t1, dt);
                    pt::pack_in(&kernel_parcel(&p), time, a);
                });
        }
        let most_records = (self.cfg.max_substeps + 1).min(pt::MAX_RECORDS);
        let records = if self.cfg.coupling.two_way() {
            self.fast_records
                .load(Ordering::Relaxed)
                .clamp(2, most_records.max(2))
        } else {
            0
        };
        Ok(Begun {
            release,
            t1,
            dt,
            input,
            records,
            most_records: if records == 0 { 0 } else { most_records },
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
            // the records of the first round of the next pass: what 19 of
            // 20 parcels of this pass needed, and one more
            let mut used: Vec<u32> = (0..n).map(|i| o.of(i).0[12] as u32).collect();
            if !used.is_empty() {
                let k = (used.len() * 19 / 20).min(used.len() - 1);
                let (_, v, _) = used.select_nth_unstable(k);
                self.fast_records.store(*v as usize + 1, Ordering::Relaxed);
            }
        }
        let kernel = (out.is_none() && !input.is_empty())
            .then(|| (self.fast_mesh(env), self.track_config()));
        let tracked: Vec<Outcome> = (0..n)
            .into_par_iter()
            .map(|i| {
                let (p, time) = self.parcel_of(&release, i, t1, dt);
                if let Some(o) = out {
                    let (a, _) = o.of(i);
                    let (t, q) = pt::unpack_out(a, p.d, p.count);
                    if t.status == status::DONE {
                        let ex = (0..t.records as usize).map(|k| pt::unpack_record(a, k));
                        return Ok(self.outcome_of(p, &t, &q, ex));
                    }
                }
                let Some(gas) = gas else {
                    bail!("pass_end: a parcel for the general tracker, but no gas on the host");
                };
                if let Some((fm, cfg)) = &kernel
                    && let Some(o) = self.track_fast(env, fm, cfg, gas, p, time)
                {
                    return Ok(o);
                }
                Ok(self.track(env, gas, p, time, t1, TrackOpts::default()))
            })
            .collect::<Result<_>>()?;
        Ok(self.pass_of(release, tracked, t1, dt))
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
        && (b.rt_breakups, b.kids_shed, b.act_kids, b.held_eddies) == (0, 0, 0, 0)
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
