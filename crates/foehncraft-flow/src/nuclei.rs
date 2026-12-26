//! The nuclei of cavitation in a flow run (step 36, stage CV7): `[nuclei]`.
//!
//! After every time step the bubble parcels of
//! [`foehncraft_particles::nuclei`] move through the liquid of that step.
//! They work in a transient run of one liquid (`[fluid]`, laminar or with a
//! turbulence model) and in the liquid of `[two_fluid]`.
//!
//! With `[nuclei.hybrid]` they are the source of the vapour phase of
//! `[two_fluid.cavitation]`: the phase starts without nuclei of its own, a
//! bubble that outgrows a share of its cell goes to the vapour fraction and
//! the bubble number of the cell, and the condensing vapour of a cell comes
//! back as a parcel once its bubbles are small (after Hsiao, Ma and Chahine
//! 2017 and Ghahramani, Ström and Bensow 2021). The parcels take no room in
//! the liquid, so the volume that changes hands enters the volume continuity
//! of the steps that follow, a part 1/`smoothing_steps` of what is left in
//! each. (Given at once, the volume of a single bubble in a cell of 50 µm
//! made pulses of 10 kPa and the run broke. A source from the growth of the
//! parcels themselves, one step behind, is unstable: in an incompressible
//! liquid the pressure answers thousands of times stronger than the
//! compressibility of 0.4 % of nuclei allows.)

use crate::bc::BoundaryCondition as B;
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::simplec::Flow;
use anyhow::Result;
use foehncraft_kernels::nucleus::Medium;
use foehncraft_mesh::geometry::Geometry;
use foehncraft_mesh::locate::Locator;
use foehncraft_mesh::mesh::Mesh;
use foehncraft_particles::nuclei::{Domain, Liquid, Nuclei, NucleiTotals, NucleusRule};

fn bad(code: &'static str, key: &str, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(code, msg).key(key.to_string()))
}

/// The checks of `[nuclei]` (NUC001, NUC002).
pub fn validate(case: &FlowCase) -> Result<()> {
    let Some(n) = &case.nuclei else {
        return Ok(());
    };
    n.validate()
        .map_err(|e| bad(diag::NUCLEI_CONFIG, "nuclei", format!("{e:#}")))?;
    let refuse = |what: &str| {
        Err(bad(
            diag::NUCLEI_UNSUPPORTED,
            "nuclei",
            format!("[nuclei] {what} in this version (CV7)"),
        ))
    };
    if case.time.is_none() {
        return refuse(
            "needs a transient run ([time]): the radius of a bubble follows the pressure in time; \
             start it from the restart file of a steady run",
        );
    }
    if !case.mrf.is_empty() || !case.sliding.is_empty() {
        return refuse("does not work with [[mrf]] or [[sliding]]");
    }
    if case
        .boundary
        .values()
        .any(|b| matches!(b, B::Periodic { .. }))
    {
        return refuse("does not work with periodic boundaries");
    }
    if case.mesh_motion.is_some() {
        return refuse("does not work with a moving mesh ([mesh_motion])");
    }
    if !case.vof.is_empty() || !case.regions.is_empty() || case.energy.is_some() {
        return refuse("does not work with [vof], solid regions or [energy]");
    }
    let cav = case.two_fluid.cavitation.as_ref();
    if n.hybrid.is_some() && cav.is_none() {
        return Err(bad(
            diag::NUCLEI_CONFIG,
            "nuclei.hybrid",
            "[nuclei.hybrid] needs [two_fluid.cavitation]: its vapour phase takes the large \
             bubbles"
                .into(),
        ));
    }
    if n.vapour_pressure.is_none() && cav.is_none() {
        return Err(bad(
            diag::NUCLEI_CONFIG,
            "nuclei.vapour_pressure",
            "[nuclei] vapour_pressure (Pa) is missing: without [two_fluid.cavitation] there is no \
             other place it could come from"
                .into(),
        ));
    }
    Ok(())
}

/// What a boundary does with the nuclei.
fn rule(b: Option<&B>) -> NucleusRule {
    match b {
        Some(
            B::VelocityInlet { .. }
            | B::MassFlowInlet { .. }
            | B::StaticPressureInlet { .. }
            | B::TotalPressureInlet { .. },
        ) => NucleusRule::Inlet,
        Some(B::Wall { .. } | B::SlipWall | B::Symmetry | B::Wedge) | None => NucleusRule::Slide,
        Some(_) => NucleusRule::Escape,
    }
}

/// The head of `nuclei.csv`.
pub const CSV_HEAD: &str = "step,time,parcels,nuclei,visible,diameter_max,volume,events,\
     released,escaped,cavities,lost,handed,returned,handed_volume,returned_volume,bubble_steps";

/// The nuclei at the end of a run, in `result.json`.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct NucleiSummary {
    /// The sums over the run.
    #[serde(flatten)]
    pub totals: NucleiTotals,
    /// Parcels and nuclei in the domain.
    pub parcels: usize,
    /// See `parcels`.
    pub nuclei: f64,
    /// The volume that did not fit into its cell (m³): a cell takes vapour
    /// up to `vapour_max` of `[two_fluid.cavitation]`.
    pub clipped_volume: f64,
}

/// The nuclei of a flow run.
pub struct Run {
    /// The parcels.
    pub nuclei: Nuclei,
    /// The pressure of the reference of the solver (Pa), without
    /// `[two_fluid.energy]`.
    p_ref: f64,
    /// ρ g and the reference point of the reduced pressure.
    weight: [f64; 3],
    x_ref: [f64; 3],
    clipped: f64,
    /// `nuclei_paths.csv` holds every so many-th parcel.
    stride: u64,
}

/// The fields of the liquid on the host.
struct Host {
    u: Vec<[f64; 3]>,
    grad_u: Vec<[[f64; 3]; 3]>,
    p: Vec<f64>,
    grad_p: Vec<[f64; 3]>,
    fraction: Vec<f64>,
    outflow: Vec<f64>,
}

impl Host {
    fn liquid(&self) -> Liquid<'_> {
        Liquid {
            u: &self.u,
            grad_u: &self.grad_u,
            p: &self.p,
            grad_p: &self.grad_p,
            fraction: &self.fraction,
            outflow: &self.outflow,
        }
    }
}

impl Run {
    /// The nuclei of `case`, or `None` without `[nuclei]`.
    pub fn of(case: &FlowCase, mesh: &Mesh, geo: &Geometry, fl: &Flow) -> Result<Option<Self>> {
        let Some(n) = &case.nuclei else {
            return Ok(None);
        };
        let phys = fl.physics();
        let p_v = match n.vapour_pressure {
            Some(p) => p,
            None => crate::twofluid::start_vapour_pressure(case)?,
        };
        let medium = Medium {
            rho: phys.rho,
            mu: phys.mu,
            sigma: n.surface_tension,
            c: n.sound_speed,
            p_v,
            kappa: n.polytropic_exponent,
        };
        let g = crate::spray::gravity(case);
        let rules = mesh
            .boundaries
            .iter()
            .map(|b| rule(case.boundary.get(&b.name)))
            .collect();
        let nuclei = Nuclei::new(n, medium, g, rules)
            .map_err(|e| bad(diag::NUCLEI_CONFIG, "nuclei", format!("{e:#}")))?;
        // the parcels that fill the domain, over the paths asked for
        let volume: f64 = geo.cell_volume[..mesh.n_cells].iter().sum();
        let parcels = n.concentration * volume / n.nuclei_per_parcel;
        Ok(Some(Self {
            nuclei,
            p_ref: case.fluid.conditions().pressure,
            weight: [phys.rho * g[0], phys.rho * g[1], phys.rho * g[2]],
            x_ref: case
                .gravity
                .as_ref()
                .map_or([0.0; 3], |g| g.reference_point),
            clipped: 0.0,
            stride: (parcels / n.paths.max(1) as f64).round().max(1.0) as u64,
        }))
    }

    /// The liquid of the current state of `fl`.
    fn host(&self, fl: &mut Flow, geo: &Geometry) -> Result<Host> {
        let f = fl.f;
        let nc = fl.disc.n_cells;
        let mut v3 = |b: crate::device::Buf3| -> Result<Vec<[f64; 3]>> {
            let (x, y, z) = (
                fl.dev.download(b.x)?,
                fl.dev.download(b.y)?,
                fl.dev.download(b.z)?,
            );
            Ok((0..nc).map(|c| [x[c], y[c], z[c]]).collect())
        };
        let u = v3(f.u)?;
        let g = [v3(f.grad_u[0])?, v3(f.grad_u[1])?, v3(f.grad_u[2])?];
        let mut grad_p = v3(f.grad_p)?;
        let mut p = fl.dev.download(f.p)?;
        p.truncate(nc);
        let two = crate::twofluid::nuclei_view(fl)?;
        let (fraction, base) = match two {
            Some((a, b)) => (a, b),
            None => (Vec::new(), None),
        };
        // (the solver's pressure holds ⅔ρk with a turbulence model of one
        // fluid; cavitation of the two-fluid model takes it as it is)
        let k = match fl.turbulence.as_ref() {
            Some(t) if base.is_none() => Some(t.k_and_second(fl.dev.as_mut())?.0),
            _ => None,
        };
        let w = self.weight;
        for c in 0..nc {
            p[c] += base.as_ref().map_or(self.p_ref, |b| b[c]);
            if let Some(k) = &k {
                p[c] -= 2.0 / 3.0 * self.nuclei.medium().rho * k[c];
            }
            for d in 0..3 {
                // (the base of the two-fluid model holds the head)
                if base.is_none() {
                    p[c] += w[d] * (geo.cell_centroid[c][d] - self.x_ref[d]);
                }
                grad_p[c][d] += w[d];
            }
        }
        let ni = fl.disc.n_interior;
        let rho = self.nuclei.medium().rho;
        let outflow = fl.dev.download(f.mass_flux)?[ni..]
            .iter()
            .map(|m| m / rho)
            .collect();
        Ok(Host {
            u,
            grad_u: (0..nc).map(|c| [g[0][c], g[1][c], g[2][c]]).collect(),
            p,
            grad_p,
            fraction,
            outflow,
        })
    }

    /// Fills the liquid with nuclei at the start of the run; `false` when
    /// `max_parcels` cut it short.
    pub fn fill(
        &mut self,
        fl: &mut Flow,
        mesh: &Mesh,
        geo: &Geometry,
        loc: &Locator,
        time: f64,
    ) -> Result<bool> {
        let h = self.host(fl, geo)?;
        self.nuclei.time = time;
        Ok(self.nuclei.fill(&Domain { mesh, geo, loc }, &h.liquid()))
    }

    /// Moves the nuclei over the step `dt` just done and exchanges with the
    /// vapour phase (`[nuclei.hybrid]`).
    pub fn step(
        &mut self,
        fl: &mut Flow,
        mesh: &Mesh,
        geo: &Geometry,
        loc: &Locator,
        dt: f64,
    ) -> Result<()> {
        let h = self.host(fl, geo)?;
        let d = Domain { mesh, geo, loc };
        self.nuclei.advance(&d, &h.liquid(), dt);
        let Some(hy) = self.nuclei.config().hybrid.clone() else {
            return Ok(());
        };
        let size: Vec<f64> = geo.cell_volume[..mesh.n_cells]
            .iter()
            .map(|v| v.cbrt())
            .collect();
        let handed = self.nuclei.take_large(|c| hy.to_vapour * size[c]);
        let given: Vec<(usize, f64, f64)> = handed
            .iter()
            .map(|x| (x.cell, x.volume, x.number))
            .collect();
        // a cell returns its bubbles when they are small, condense and make
        // at least half a parcel
        let least = 0.5 * self.nuclei.config().nuclei_per_parcel;
        let nucleus = 2.0 * self.nuclei.config().mean_radius();
        let m = *self.nuclei.medium();
        let (back, clipped) = crate::twofluid::nuclei_exchange(fl, &given, |c, alpha, n| {
            let v = geo.cell_volume[c];
            let diameter = (6.0 * alpha / (std::f64::consts::PI * n)).cbrt();
            hy.from_vapour > 0.0
                && n * v >= least
                && diameter < nucleus.max(hy.from_vapour * size[c])
                && h.p[c] > m.p_v
        })?;
        self.clipped += clipped;
        for (c, volume, number) in back {
            // it collapses at the speed the vapour phase has there
            let w = -(2.0 / 3.0 * (h.p[c] - m.p_v) / m.rho).sqrt();
            self.nuclei.add(&d, c, number, volume, h.u[c], [w, h.p[c]]);
        }
        Ok(())
    }

    /// One row of `nuclei.csv`.
    pub fn csv_row(&self, n: usize) -> String {
        let (p, t) = (&self.nuclei, &self.nuclei.totals);
        let mut r = format!("{n},{:e},{}", p.time, p.parcels.len());
        for v in [
            p.number(),
            p.visible(),
            2.0 * p.radius_max(),
            p.volume(),
            t.events,
            t.released,
            t.escaped,
            t.cavities,
            t.lost,
            t.handed,
            t.returned,
            t.handed_volume,
            t.returned_volume,
        ] {
            r.push_str(&format!(",{v:e}"));
        }
        r.push_str(&format!(",{}", t.bubble_steps));
        r
    }

    /// The rows of `nuclei_paths.csv`: every `stride`-th parcel, now.
    pub fn path_rows(&self) -> String {
        let mut s = String::new();
        for p in self
            .nuclei
            .parcels
            .iter()
            .filter(|p| p.id % self.stride == 0)
        {
            s.push_str(&format!(
                "{:e},{},{:e},{:e},{:e},{:e},{:e},{:e}\n",
                self.nuclei.time,
                p.id,
                p.x[0],
                p.x[1],
                p.x[2],
                2.0 * p.radius(),
                p.p,
                p.w
            ));
        }
        s
    }

    /// Writes `nuclei/parcels_<step>.vtkhdf` (`None` in a build without
    /// HDF5).
    pub fn write(
        &self,
        out: &std::path::Path,
        name: &str,
        n: usize,
    ) -> Result<Option<std::path::PathBuf>> {
        #[cfg(feature = "hdf5")]
        {
            let dir = out.join("nuclei");
            std::fs::create_dir_all(&dir)?;
            let path = dir.join(format!("parcels_{n:06}.vtkhdf"));
            self.nuclei.write(&path, name, n as u64)?;
            Ok(Some(path))
        }
        #[cfg(not(feature = "hdf5"))]
        {
            let _ = (out, name, n);
            Ok(None)
        }
    }

    /// The summary for `result.json`; an error when the book of the nuclei
    /// does not close (NUC003).
    pub fn finish(&self) -> Result<NucleiSummary> {
        let t = &self.nuclei.totals;
        let all = (t.released + t.returned).max(1.0);
        let off = self.nuclei.imbalance();
        if off.abs() > 1e-9 * all {
            return Err(bad(
                diag::NUCLEI_BOOK,
                "nuclei",
                format!("the book of the nuclei does not close: {off:e} of {all:e} nuclei"),
            ));
        }
        Ok(NucleiSummary {
            totals: t.clone(),
            parcels: self.nuclei.parcels.len(),
            nuclei: self.nuclei.number(),
            clipped_volume: self.clipped,
        })
    }
}
