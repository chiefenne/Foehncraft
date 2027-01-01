//! Particles in the flow (step 40, stage S5, D511): the liquid of a
//! volume-of-fluid case as smoothed particles, in all of the domain or in a
//! box of it, the zone.
//!
//! The finite volumes carry the gas everywhere and the liquid outside of the
//! zone. In a time step
//!
//! 1. the particles go on over Δt in their own small steps
//!    (`foehncraft_sph::couple`), under the pressure of the gas at their
//!    surface and, in a layer around the zone, with the velocity of the flow
//!    of level n and the mean of the pressures of both;
//! 2. their share of every cell of the zone becomes the volume fraction of
//!    level n + 1 there, and their velocity u_p enters the momentum rows as
//!    the force χ K α ρ V/Δt (u_p − u), K = `forcing` (1; Di Mascio et al.
//!    2021, Appl. Ocean Res. 114): implicit, so it holds the velocity
//!    without a limit on the step;
//! 3. the flow takes its step: the gas makes way for the liquid and gives
//!    back its pressure.
//!
//! χ goes from 0 at the open sides of the zone to 1 `blend` spacings inside.
//! Where α is set, its fluxes do not balance ∂ρ/∂t; the density of level n
//! is there the one that they balance, so that the time term is ρ Du/Dt and
//! the change of α pushes nothing.
//!
//! Case file: a volume-of-fluid case with the liquid as phase 1 and
//!
//! ```toml
//! [sph]
//! case = "water.toml"          # the particles: a case of `sph.run`
//! lower = [0.0, 0.0, 0.0]      # the zone; without it all of the liquid
//! upper = [0.4, 0.3, 0.1]
//! forcing = 1.0
//! blend = 3.0
//! ```
//!
//! Density, viscosity and gravity of the particle case are those of phase 1
//! and of the flow; its `[[fill]]` is the liquid at the start in the zone and
//! the layer around it, its `[[wall]]` are the walls of the flow there.

use crate::device::Buf;
use crate::diag::{self, Diagnostic};
use crate::simplec::Flow;
use crate::spray::MomentumSource;
use crate::vof::Given;
use anyhow::{Context, Result};
use foehncraft_mesh::locate::Locator;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_sph::case::Case;
use foehncraft_sph::couple::{Around, Coupled, Sample, Zone, depth};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// `[sph]`: the liquid as particles.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct SphSection {
    /// The case file of the particles (`sph.run`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub case: Option<PathBuf>,
    /// Lower corner of the zone of the particles (m); default: the domain.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lower: Option<[f64; 3]>,
    /// Upper corner of the zone (m).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub upper: Option<[f64; 3]>,
    /// K of the force that gives the flow the velocity of the particles
    /// (default 1).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub forcing: Option<f64>,
    /// Spacings from the open sides of the zone to where the flow follows
    /// the particles alone (default 3).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub blend: Option<f64>,
}

impl SphSection {
    /// Whether the case has no particles.
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }

    /// The file relative to the folder of the case.
    pub fn resolve_paths(&mut self, dir: &Path) {
        if let Some(c) = &mut self.case {
            *c = dir.join(&*c);
        }
    }
}

fn bad(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::SPH_COUPLING, msg.into()).key("sph".to_string()))
}

fn sph_error(e: foehncraft_sph::Error) -> anyhow::Error {
    diag::err(Diagnostic::new(e.code, e.message))
}

/// Ranges of `[sph]` and what it does not go with (SPH007).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let s = &case.sph;
    if s.is_empty() {
        return Ok(());
    }
    let refuse = |c: bool, m: &str| if c { Err(bad(m)) } else { Ok(()) };
    refuse(
        s.case.is_none(),
        "[sph] needs `case`, the case file of the particles",
    )?;
    refuse(
        case.vof.is_empty(),
        "[sph] needs a volume-of-fluid case, `[vof]` with the liquid as the first phase",
    )?;
    let Some(t) = &case.time else {
        return Err(bad("[sph] needs a transient case, `[time]`"));
    };
    refuse(
        t.scheme != crate::transient::TimeScheme::Bdf1,
        "[sph] needs `time.scheme = \"bdf1\"`",
    )?;
    refuse(
        t.adaptive && t.error_tolerance.is_some(),
        "[sph] cannot repeat a step: leave `time.error_tolerance` out",
    )?;
    refuse(
        s.lower.is_some() != s.upper.is_some(),
        "[sph] needs both corners of the zone, `lower` and `upper`, or none",
    )?;
    if let (Some(a), Some(b)) = (s.lower, s.upper) {
        refuse(
            (0..3).any(|d| a[d].partial_cmp(&b[d]) != Some(std::cmp::Ordering::Less)),
            "[sph] `lower` must be below `upper`",
        )?;
    }
    for (v, name) in [(s.forcing, "forcing"), (s.blend, "blend")] {
        if v.is_some_and(|v| !(v > 0.0 && v.is_finite())) {
            return Err(bad(format!("[sph] `{name}` must be > 0")));
        }
    }
    refuse(
        !case.run.ranks.is_empty() || case.run.rank_count > 1,
        "[sph] does not run on MPI ranks yet",
    )?;
    refuse(
        case.mesh_motion.is_some() || !case.sliding.is_empty(),
        "[sph] needs a mesh at rest",
    )?;
    refuse(
        case.run.restart.is_some() || case.run.restart_every > 0 || !case.run.restart_at.is_empty(),
        "[sph] has no restart files yet: leave `run.restart`, `run.restart_every` and `run.restart_at` out",
    )?;
    refuse(
        case.vof.phase_change.is_some() || case.energy.is_some(),
        "[sph] has no energy equation and no phase change",
    )?;
    refuse(
        crate::spray::parcels(case) || !case.two_fluid.is_empty(),
        "[sph] does not go with a spray or the two-fluid model",
    )
}

/// The flow of a time level for the particles.
struct Fields<'a> {
    at: &'a Particles<'a>,
    u: [Vec<f64>; 3],
    grad_u: [Vec<f64>; 9],
    p: Vec<f64>,
    grad_p: [Vec<f64>; 3],
    alpha: Vec<f64>,
    /// Pressure of the gas, carried on into the liquid cells near it.
    gas: Vec<f64>,
    /// Pressure of the gas at rest.
    base: f64,
    /// Whether the flow has a pressure yet.
    solved: bool,
}

impl Fields<'_> {
    fn cell(&self, x: [f64; 3]) -> Option<(usize, [f64; 3])> {
        let mut x = x;
        if let Some(z) = self.at.plane {
            x[2] = z;
        }
        let c = self.at.loc.locate_search(x)?;
        let o = self.at.geo.cell_centroid[c];
        Some((c, [x[0] - o[0], x[1] - o[1], x[2] - o[2]]))
    }
}

impl Around for Fields<'_> {
    fn sample(&self, x: [f64; 3]) -> Sample {
        let Some((c, d)) = self.cell(x) else {
            return Sample::default();
        };
        let along = |g: &[Vec<f64>]| g[0][c] * d[0] + g[1][c] * d[1] + g[2][c] * d[2];
        Sample {
            v: [0, 1, 2].map(|i| self.u[i][c] + along(&self.grad_u[3 * i..3 * i + 3])),
            p: self
                .solved
                .then(|| self.p[c] + along(&self.grad_p) - self.base),
            liquid: self.alpha[c],
        }
    }

    fn gas_pressure(&self, x: [f64; 3]) -> f64 {
        let Some((c, d)) = self.cell(x) else {
            return 0.0;
        };
        let geo = self.at.geo;
        let o = geo.cell_centroid[c];
        let small = 0.01 * self.at.size[c] * self.at.size[c];
        let (mut sum, mut w) = (0.0, 0.0);
        let mut add = |n: usize| {
            if self.gas[n].is_nan() {
                return;
            }
            let q = geo.cell_centroid[n];
            let r = [0, 1, 2].map(|i| d[i] + o[i] - q[i]);
            let f = 1.0 / (r[0] * r[0] + r[1] * r[1] + r[2] * r[2] + small);
            sum += f * self.gas[n];
            w += f;
        };
        add(c);
        for &n in self.at.around(c) {
            add(n as usize);
        }
        if w > 0.0 { sum / w } else { 0.0 }
    }
}

/// The particles of a run.
pub struct Particles<'a> {
    loc: &'a Locator<'a>,
    geo: &'a Geometry,
    coupled: Option<Coupled>,
    forcing: f64,
    /// The cells of the zone, their centres, sizes and χ.
    cells: Vec<u32>,
    centres: Vec<[f64; 3]>,
    sizes: Vec<f64>,
    weight: Vec<f64>,
    /// Size of every cell.
    size: Vec<f64>,
    /// Neighbours of every cell.
    ptr: Vec<u32>,
    next: Vec<u32>,
    /// Layers of cells over which the pressure of the gas goes on.
    layers: usize,
    /// z of the plane of a run in two dimensions.
    plane: Option<f64>,
    /// Names of the walls.
    walls: Vec<String>,
    #[cfg(feature = "hdf5")]
    spacing: f64,
    #[cfg(feature = "hdf5")]
    smoothing_length: f64,
    #[cfg(feature = "hdf5")]
    volume: f64,
    density: f64,
    fresh: bool,
    /// Whether the zone has open sides.
    open: bool,
    /// Seconds in the particles.
    pub seconds: f64,
}

impl<'a> Particles<'a> {
    /// The particles of a case, if it has some, and lines for the log.
    pub fn of(
        case: &crate::case::FlowCase,
        mesh: &Mesh,
        geo: &'a Geometry,
        loc: &'a Locator<'a>,
    ) -> Result<Option<(Self, Vec<String>)>> {
        let s = &case.sph;
        let Some(file) = &s.case else {
            return Ok(None);
        };
        let text = std::fs::read_to_string(file)
            .with_context(|| format!("[sph] case {}", file.display()))
            .map_err(|e| bad(format!("{e:#}")))?;
        let c =
            Case::from_toml(&text, file.parent().unwrap_or(Path::new("."))).map_err(sph_error)?;
        if !c.fluids.is_empty() {
            // (the flow gives the particles the pressure of one gas at their
            // free surface, and takes one liquid from them)
            return Err(bad(format!(
                "{} has several fluids as particles (`[fluids]`): with the finite volumes around them the particles are the first phase of the flow alone; run the case with `foehn call sph.run`, or leave the other fluids to the flow",
                file.display()
            )));
        }
        if c.fluid.surface_tension > 0.0 {
            // (the surface of the particles is that of the flow, which has
            // its own surface tension; the two are not joined yet)
            return Err(bad(format!(
                "{} has a `surface_tension` of the particles: with the finite volumes around them it is not built yet (step 40, findings of S9); run the case with `foehn call sph.run`, or leave it out",
                file.display()
            )));
        }
        if c.sph.reference_density > 0.0 {
            // (the particles take the pressure of the flow at their open
            // sides and at their free surface as it is)
            return Err(bad(format!(
                "{} has a `sph.reference_density`: that is for a container full of particles, not for particles inside a finite-volume flow; leave it out",
                file.display()
            )));
        }
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-6 * a.abs().max(b.abs());
        let phase = &case.vof.phase[0];
        if !near(c.fluid.density, phase.density) || !near(c.fluid.viscosity, phase.viscosity) {
            return Err(bad(format!(
                "the liquid of {} has density {} and viscosity {}, the first phase of the flow {} and {}",
                file.display(),
                c.fluid.density,
                c.fluid.viscosity,
                phase.density,
                phase.viscosity
            )));
        }
        let g = case.gravity.as_ref().map_or([0.0; 3], |g| g.vector);
        if (0..3).any(|d| (g[d] - c.sph.gravity[d]).abs() > 1e-9) {
            return Err(bad(format!(
                "gravity is {:?} in {} and {g:?} in the flow",
                c.sph.gravity,
                file.display()
            )));
        }
        let (lo, hi) = mesh.bounding_box();
        let dim = c.sph.dimension;
        let dx = c.sph.spacing;
        let mut zone = Zone {
            lower: s.lower.unwrap_or(lo),
            upper: s.upper.unwrap_or(hi),
            open: [[false; 2]; 3],
        };
        let layer = depth(dx, 2.0 * c.sph.smoothing() * dx);
        for d in 0..dim {
            let edge = 1e-6 * (hi[d] - lo[d]);
            for (k, room) in [(0, zone.lower[d] - lo[d]), (1, hi[d] - zone.upper[d])] {
                if room > edge {
                    if room < layer {
                        return Err(bad(format!(
                            "a side of the zone is {room:.3e} m from the edge of the mesh: put it on the edge, or at least {layer:.3e} m inside for the layer around the zone"
                        )));
                    }
                    zone.open[d][k] = true;
                }
            }
        }
        let open = zone.open.iter().flatten().any(|o| *o);
        let coupled = Coupled::new(&c, open.then_some(zone)).map_err(sph_error)?;
        let planar = dim == 2;
        let nc = mesh.n_cells;
        let size: Vec<f64> = (0..nc)
            .map(|k| {
                if planar {
                    (geo.cell_volume[k] / (hi[2] - lo[2])).sqrt()
                } else {
                    geo.cell_volume[k].cbrt()
                }
            })
            .collect();
        let blend = s.blend.unwrap_or(3.0) * dx;
        let mut cells = Vec::new();
        let mut weight = Vec::new();
        for (k, x) in geo.cell_centroid[..nc].iter().enumerate() {
            let q = zone.inside(*x);
            if q > 0.0 {
                cells.push(k as u32);
                // smooth at both ends
                let t = (q / blend).min(1.0);
                weight.push(t * t * (3.0 - 2.0 * t));
            }
        }
        if cells.is_empty() {
            return Err(bad("no cell of the mesh lies in the zone"));
        }
        let mut near = vec![Vec::new(); nc];
        for (f, n) in mesh.neighbour.iter().enumerate() {
            let (a, b) = (mesh.owner[f], *n);
            near[a as usize].push(b);
            near[b as usize].push(a);
        }
        let mut ptr = vec![0u32];
        let mut next = Vec::new();
        for n in &near {
            next.extend(n);
            ptr.push(next.len() as u32);
        }
        let smallest = cells
            .iter()
            .map(|c| size[*c as usize])
            .fold(f64::INFINITY, f64::min);
        let n = coupled.counts();
        let lines = vec![format!(
            "particles: {} of {dx:.3e} m in {} cells, speed of sound {:.3} m/s{}",
            n.particles,
            cells.len(),
            coupled.sound_speed(),
            if open { ", with open sides" } else { "" }
        )];
        Ok(Some((
            Self {
                loc,
                geo,
                coupled: Some(coupled),
                forcing: s.forcing.unwrap_or(1.0),
                centres: cells
                    .iter()
                    .map(|c| geo.cell_centroid[*c as usize])
                    .collect(),
                sizes: cells.iter().map(|c| size[*c as usize]).collect(),
                cells,
                weight,
                size,
                ptr,
                next,
                layers: (3.0 * dx / smallest).ceil() as usize + 2,
                plane: planar.then(|| 0.5 * (lo[2] + hi[2])),
                walls: c.wall.iter().map(|w| w.name.clone()).collect(),
                #[cfg(feature = "hdf5")]
                spacing: dx,
                #[cfg(feature = "hdf5")]
                smoothing_length: c.sph.smoothing() * dx,
                #[cfg(feature = "hdf5")]
                volume: dx.powi(dim as i32),
                density: c.fluid.density,
                fresh: true,
                open,
                seconds: 0.0,
            },
            lines,
        )))
    }

    fn around(&self, c: usize) -> &[u32] {
        &self.next[self.ptr[c] as usize..self.ptr[c + 1] as usize]
    }

    /// The flow of now.
    fn fields(&self, fl: &mut Flow) -> Result<Fields<'_>> {
        let nc = self.size.len();
        let f = fl.f;
        let mut get = |b: Buf| -> Result<Vec<f64>> {
            let mut v = fl.dev.download(b)?;
            v.truncate(nc);
            Ok(v)
        };
        let u = [get(f.u.x)?, get(f.u.y)?, get(f.u.z)?];
        let mut grad_u: [Vec<f64>; 9] = Default::default();
        for (i, g) in f.grad_u.iter().enumerate() {
            for (j, b) in g.all().into_iter().enumerate() {
                grad_u[3 * i + j] = get(b)?;
            }
        }
        let mut p = get(f.p)?;
        let mut grad_p = [get(f.grad_p.x)?, get(f.grad_p.y)?, get(f.grad_p.z)?];
        // the solver has the pressure less the weight of a liquid at rest
        if let Some(b) = fl.buoyancy.as_deref() {
            let w = b.constants.g.map(|g| b.constants.rho_ref * g);
            for (p, x) in p.iter_mut().zip(&self.geo.cell_centroid) {
                *p += w[0] * x[0] + w[1] * x[1] + w[2] * x[2];
            }
            for (g, w) in grad_p.iter_mut().zip(w) {
                for v in g {
                    *v += w;
                }
            }
        }
        let mut alpha = fl
            .vof
            .as_deref()
            .context("[sph] without [vof]")?
            .alpha_host
            .clone();
        alpha.truncate(nc);
        // the gas: its mean pressure, and its pressure carried on into the
        // liquid cells beside it
        let is_gas = |c: usize| alpha[c] < 0.3;
        let (mut sum, mut all) = (0.0, 0.0);
        for c in (0..nc).filter(|c| is_gas(*c)) {
            sum += self.geo.cell_volume[c] * p[c];
            all += self.geo.cell_volume[c];
        }
        let base = if all > 0.0 {
            sum / all
        } else {
            p.iter().copied().fold(f64::INFINITY, f64::min)
        };
        let mut gas: Vec<f64> = (0..nc)
            .map(|c| match is_gas(c) {
                // (at the start the flow has no pressure yet)
                true if self.fresh => 0.0,
                true => p[c] - base,
                false => f64::NAN,
            })
            .collect();
        for _ in 0..self.layers {
            let old = &gas;
            gas = (0..nc)
                .into_par_iter()
                .map(|c| {
                    if !old[c].is_nan() {
                        return old[c];
                    }
                    let (mut s, mut n) = (0.0, 0);
                    for &k in self.around(c) {
                        if !old[k as usize].is_nan() {
                            s += old[k as usize];
                            n += 1;
                        }
                    }
                    if n > 0 { s / f64::from(n) } else { f64::NAN }
                })
                .collect();
        }
        Ok(Fields {
            at: self,
            u,
            grad_u,
            p,
            grad_p,
            alpha,
            gas,
            base,
            solved: !self.fresh,
        })
    }

    /// Before a step of the flow from `t0` over `dt`: moves the particles
    /// and gives their liquid to the flow.
    pub fn before_step(&mut self, fl: &mut Flow, t0: f64, dt: f64) -> Result<()> {
        let clock = std::time::Instant::now();
        let mut coupled = self.coupled.take().context("the particles are lost")?;
        let around = self.fields(fl)?;
        coupled.advance_to(t0 + dt, &around).map_err(sph_error)?;
        let volume = |k: usize| self.geo.cell_volume[self.cells[k] as usize];
        let of_flow: f64 = (0..self.cells.len())
            .map(|k| around.alpha[self.cells[k] as usize] * volume(k))
            .sum();
        drop(around);
        let shares = coupled.onto(&self.centres, &self.sizes);
        self.coupled = Some(coupled);
        if self.fresh && self.open && shares.iter().all(|s| s.liquid > 0.5) {
            return Err(bad(
                "the zone of the particles is full of liquid: with open sides it needs a free surface, which sets the pressure",
            ));
        }
        if self.fresh {
            let own: f64 = (0..shares.len())
                .map(|k| shares[k].liquid * volume(k))
                .sum();
            if (own - of_flow).abs() > 0.1 * own.max(of_flow) {
                return Err(bad(format!(
                    "at the start the particles have {own:.4e} m³ of liquid in the zone and the flow {of_flow:.4e} m³: the `[[fill]]` of the particles must be the `[[vof.region]]` of the flow there"
                )));
            }
        }
        self.fresh = false;
        let vof = fl.vof.as_deref_mut().context("[sph] without [vof]")?;
        let mut force = MomentumSource::default();
        for (k, s) in shares.iter().enumerate() {
            // (cells with a trace of liquid stay with the gas)
            if s.liquid < 0.05 {
                continue;
            }
            let c = self.cells[k];
            force.cells.push(c);
            force.e.push([0.0; 3]);
            force.beta.push(
                self.weight[k]
                    * self.forcing
                    * s.liquid
                    * self.density
                    * self.geo.cell_volume[c as usize]
                    / dt,
            );
            force.ustar.push(s.v);
        }
        vof.given = Some(Given {
            cells: self.cells.clone(),
            alpha: shares.iter().map(|s| s.liquid).collect(),
            weight: self.weight.clone(),
        });
        fl.spray_momentum = Some(force);
        self.seconds += clock.elapsed().as_secs_f64();
        Ok(())
    }

    /// The header of `sph.csv`.
    pub fn csv_head(&self) -> String {
        format!(
            "{},entered,left,lost",
            foehncraft_sph::output::csv_header(&self.walls, false, false, false)
        )
    }

    /// A row of `sph.csv` at the end of a step.
    pub fn csv_row(&mut self) -> Option<String> {
        let c = self.coupled.as_mut()?;
        let n = c.counts();
        Some(format!(
            "{},{},{},{}",
            foehncraft_sph::output::csv_row(&c.monitor()),
            n.entered,
            n.left,
            n.lost
        ))
    }

    /// Writes the particles (`sph/particles_<step>.vtkhdf`).
    #[cfg(feature = "hdf5")]
    pub fn write(&self, out: &Path, name: &str, step: usize) -> Result<Option<PathBuf>> {
        let Some(c) = &self.coupled else {
            return Ok(None);
        };
        let dir = out.join("sph");
        std::fs::create_dir_all(&dir)?;
        let path = dir.join(format!("particles_{step:06}.vtkhdf"));
        let mut f = c.frame();
        f.step = step;
        foehncraft_sph::output::write_particles(
            &path,
            name,
            &f,
            self.spacing,
            self.smoothing_length,
            self.volume,
            &[self.density],
        )
        .map_err(|e| anyhow::anyhow!(e))?;
        Ok(Some(path))
    }

    /// The line of the log at the end.
    pub fn summary(&self) -> Option<String> {
        let n = self.coupled.as_ref()?.counts();
        Some(format!(
            "particles: {} at the end, {} steps, {} came in, {} went out, {} lost, {:.1} s",
            n.particles, n.steps, n.entered, n.left, n.lost, self.seconds
        ))
    }
}
