//! The parcels of a pass that the single-source tracking kernel covers
//! (GPU plan G8): `foehncraft_kernels::parcel_track` follows a parcel
//! through its sub-steps and gives the bits of [`Spray::track`]; a parcel
//! it does not cover is tracked by [`Spray::track`] from its start. The
//! kernel is the body a GPU runs with one thread per parcel; here the CPU
//! threads run it, so a CPU run takes the path of a GPU run.

use super::{Eddy, Env, Fate, Gas, One, Outcome, Spray};
use crate::config::{BoundaryMode, DragLaw};
use crate::coupling::Record;
use foehncraft_kernels::parcel_track::{
    self as pt, Exchange, GasPoint, Parcel, TrackConfig, TrackMesh, fate, rule, status,
};
use foehncraft_mesh::locate::step_limit;
use std::sync::Arc;

/// Exchange records of one parcel in a pass that the kernel holds; a
/// parcel with more sub-steps goes to the general tracker.
pub const RECORDS: usize = 16;

/// What the kernel reads of the mesh beside the walk arrays, kept between
/// passes while the mesh does not change.
pub(super) struct FastMesh {
    /// The cell volumes the sizes were computed from.
    volumes: Vec<f64>,
    cell_h: Vec<f64>,
    face_rule: Vec<u8>,
    face_restitution: Vec<[f64; 2]>,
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
    pub(super) fn fast_mesh(&self, env: &Env) -> Arc<FastMesh> {
        let mut kept = self.fast.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(f) = kept.as_ref()
            && f.face_rule.len() == env.mesh.n_faces()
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
            cell_h: env.geo.cell_volume.iter().map(|v| v.cbrt()).collect(),
            face_rule,
            face_restitution,
        });
        *kept = Some(f.clone());
        f
    }

    /// The constants of a pass for the kernel.
    pub(super) fn track_config(&self) -> TrackConfig {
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
        mut p: One,
        time: f64,
    ) -> Option<Outcome> {
        let mesh = TrackMesh {
            walk: env.loc.walk_mesh(),
            cell_h: &fm.cell_h,
            face_area: &env.geo.face_area,
            face_rule: &fm.face_rule,
            face_restitution: &fm.face_restitution,
            step_limit: step_limit(env.mesh.n_cells),
        };
        let mut q = Parcel {
            x: p.x,
            v: p.v,
            d: p.d,
            count: p.count,
            temp: p.temp,
            cell: p.cell as u32,
            eddy_u: p.eddy.u,
            eddy_v: p.eddy.v,
            eddy_left: p.eddy.left,
        };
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
        let t = pt::track(&mesh, at, cfg, &mut q, time, &mut ex);
        if t.status != status::DONE {
            return None;
        }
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
        let mut records: Vec<Record> = ex[..t.records as usize]
            .iter()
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
        Some(Outcome {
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
        })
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
    ) -> anyhow::Result<[usize; 3]> {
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
            let host = self.track(env, gas, p, time, t1, super::TrackOpts::default());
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
