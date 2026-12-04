//! All-speed compressible flow (step 33, D414 to D420): stage AS1, the
//! density of the local pressure and the compressible pressure equation,
//! and stage AS1b, the same terms in the coupled algorithm.
//!
//! Switched on by `[energy] density = "compressible"`; without it nothing
//! here runs and every case is bit for bit as before (D418).
//!
//! **Density.** ρ = ρ(p, T) with the local absolute pressure p_op + p (the
//! solver keeps the pressure relative to the operating pressure, D239). For
//! an ideal gas ρ = ρ(T, p_op) (p_op + p)/p_op and the compressibility is
//! ψ = (∂ρ/∂p)_T = ρ/(p_op + p). The cell and face densities, their time
//! levels and the mass source V ∂ρ/∂t are those of the variable density of
//! stage 7c ([`crate::density::Variable`]) with the pressure factor
//! (p_op + p)/p_op per cell and boundary face in place of p₀.
//!
//! **Pressure correction** (Karki & Patankar 1989; Demirdžić, Lilek & Perić
//! 1993). With ρ′ = ψ p′ the corrected mass flux of a face is
//! ṁ = ṁ* − c_f (p′_N − p′_P) + ṁ* (ψ/ρ)_u p′_u, with u the upwind cell of
//! the predicted flux ṁ*, and the continuity of cell P becomes
//!
//! ```text
//! ψ_P V a₀/Δt p′_P + Σ_f ±ṁ*_f (ψ/ρ)_u p′_u + Σ_f c_f (p′_P − p′_N) = −(V ∂ρ*/∂t + Σ_f ±ṁ*_f)
//! ```
//!
//! The third sum and the right-hand side are the rows of the device
//! ([`crate::device::FlowDevice::pressure_rows`]); [`Flow::compressible_rows`]
//! adds the storage term to the diagonal and the convection term to the
//! diagonal (outflow) and the off-diagonal entries (inflow). The matrix is
//! no longer symmetric: BiCGStab with the aggregation multigrid of the
//! symmetric part, or with the Jacobi preconditioner when that setup fails.
//! With ψ = 0 both terms vanish and the equation is that of the
//! incompressible flow. After the solve [`Flow::compressible_fluxes`] adds
//! the density part to the corrected fluxes, the pressure is updated and
//! the density is recomputed from it. For an ideal gas at a given
//! temperature ρ is linear in p, so the new density is exactly ρ* + ψ p′
//! and the corrected fluxes close the continuity of the new density to the
//! tolerance of the linear solve; what the linearisation drops (ρ′u′ and
//! the difference between the upwind and the interpolated face density)
//! the next corrector or outer iteration removes.
//!
//! Boundary faces carry no implicit density term: at a fixed pressure
//! p′ = 0, and the density of an inflow follows the pressure in the next
//! corrector. A closed domain needs no reference cell in a time step: the
//! storage term fixes the level of the pressure through the mass, and an
//! inflow without an outlet is stored. A steady closed domain keeps the
//! mass of its start state ([`Flow::compressible_closed_level`]): the
//! reference cell fixes the pressure correction only, and the pressure
//! level is a result, as p₀ of a closed volume in the low-Mach form.
//!
//! **Linear solve.** The matrix is not symmetric, so BiCGStab. With a
//! small acoustic Courant number the storage term rules the matrix
//! (Σ|a_ij| ≤ ½ a_ii): the Jacobi preconditioner then needs about ten
//! iterations, and the aggregation would find no strong connections.
//! Otherwise the aggregation multigrid of the symmetric part
//! preconditions the solve.
//!
//! **Coupled algorithm (stage AS1b, D416).** The continuity row of the
//! coupled system of [`crate::coupled`] becomes D δu + (L + C) δp with C
//! the convection term above for the Rhie–Chow fluxes of the current
//! fields (a steady algorithm: no storage term), the pressure block Ŝ of
//! its SIMPLE-type preconditioner becomes Ŝ + C, solved with BiCGStab, the
//! fluxes take ṁ* (ψ/ρ)_u δp_u with the increment, and the pressure
//! correction that closes the continuity at the end of the outer iteration
//! is the one of SIMPLEC with its terms. With ψ = 0 nothing is added. The
//! residuals are those of the segregated algorithm, so a converged result
//! is the one of SIMPLEC.
//!
//! **Not yet.** The energy equation is still the temperature
//! form of stage 7 without the work of the pressure, so a uniform
//! temperature stays uniform and sound travels at the isothermal speed
//! √(p/ρ); the conservative total energy is stage AS2. The compressible
//! terms are assembled on the host from device buffers; the kernels come
//! with the GPU stage AS5. [`validate`] refuses what the form does not run
//! with yet (CMP001).

use crate::case::FlowCase;
use crate::density::{DensityModel, ThermodynamicPressure};
use crate::device::Buf;
use crate::diag::{self, Diagnostic};
use crate::simplec::{Algorithm, Flow};
use anyhow::Result;
use foehncraft_fv::solver::Preconditioner;
use foehncraft_kernels::unpack_face;

/// The state of the all-speed form of a flow.
#[derive(Debug, Clone, Default)]
pub struct State {
    /// The operating pressure p_op (Pa): the absolute pressure of a cell is
    /// p_op + p.
    pub p_op: f64,
    /// 1/(p_op + p) per cell at the last density refresh: ψ/ρ of an ideal
    /// gas.
    inv_p: Vec<f64>,
    /// The predicted fluxes of the last [`Flow::compressible_rows`], for
    /// the flux correction of the same corrector.
    flux: Vec<f64>,
    /// The multigrid hierarchy of the pressure matrix: set up (`true`),
    /// failed at the last setup (`false`: Jacobi until the next rebuild) or
    /// not tried yet.
    multigrid: Option<bool>,
    /// The preconditioner of the last [`Flow::compressible_preconditioner`]
    /// was the multigrid (the coupled algorithm keeps the choice for the
    /// solves of one outer iteration).
    amg: bool,
    /// The matrix of the last multigrid setup: the pressure block of the
    /// coupled algorithm changes in every outer iteration, and a hierarchy
    /// of an older matrix needs many more iterations.
    setup_matrix: Option<Vec<f64>>,
    /// The largest ratio Σ|a_ij|/a_ii (j ≠ i) of the rows of the last
    /// pressure matrix: below [`JACOBI_DOMINANCE`] the storage term rules
    /// (a small acoustic Courant number) and the Jacobi preconditioner
    /// takes the solve.
    dominance: f64,
    /// Pressure solves with BiCGStab.
    pub solves: usize,
    /// Their iterations.
    pub iterations: usize,
    /// Solves with the Jacobi preconditioner because the storage term
    /// ruled the matrix.
    pub jacobi_solves: usize,
    /// Multigrid setups on the non-symmetric matrix that failed (the solve
    /// then took the Jacobi preconditioner).
    pub fallbacks: usize,
    /// The smallest and the largest absolute pressure of the cells at the
    /// last density refresh (Pa).
    pub pressure_range: (f64, f64),
}

/// The diagonal dominance Σ|a_ij|/a_ii below which the pressure solve
/// takes the Jacobi preconditioner: the condition number of the scaled
/// matrix is then at most 3 and BiCGStab needs about ten iterations for six
/// decades, while the aggregation finds no strong connections to coarsen.
const JACOBI_DOMINANCE: f64 = 0.5;

/// True when the case asks for the all-speed form.
pub fn wanted(case: &FlowCase) -> bool {
    case.energy
        .as_ref()
        .is_some_and(|e| e.density == DensityModel::Compressible)
}

/// The checks of the all-speed form: what it does not run with yet
/// (CMP001) and a density without a pressure dependence (CMP002).
pub fn validate(case: &FlowCase) -> Result<()> {
    let Some(e) = case.energy.as_ref() else {
        return Ok(());
    };
    if e.density != DensityModel::Compressible {
        return Ok(());
    }
    let refuse = |what: &str, key: &str| -> Result<()> {
        Err(diag::err(
            Diagnostic::new(
                diag::CMP_UNSUPPORTED,
                format!(
                    "[energy] density = \"compressible\" (the all-speed form, stage AS1) does \
                     not run with {what}"
                ),
            )
            .key(key),
        ))
    };
    if e.thermodynamic_pressure != ThermodynamicPressure::Constant {
        return refuse(
            "[energy] thermodynamic_pressure: the density follows the local pressure, also in a \
             closed domain; remove the key",
            "energy.thermodynamic_pressure",
        );
    }
    if e.pressure_work.is_some() {
        return refuse(
            "[energy] pressure_work: the work of the pressure is an exact term of the total \
             energy of stage AS2; remove the key",
            "energy.pressure_work",
        );
    }
    let what: Option<(&str, &str)> =
        if case.gravity.is_some() || case.buoyancy.model != crate::buoyancy::Model::None {
            Some(("gravity and buoyancy yet", "gravity"))
        } else if case
            .time
            .is_some_and(|t| t.scheme == crate::transient::TimeScheme::CrankNicolson)
        {
            Some((
                "the Crank–Nicolson scheme yet; use bdf2 or bdf1",
                "time.scheme",
            ))
        } else if case.turbulence.model != crate::turbulence::TurbulenceModel::Laminar {
            Some((
                "a turbulence model yet (stage AS3); use model = \"laminar\"",
                "turbulence.model",
            ))
        } else if !case.regions.is_empty() {
            Some((
                "regions (conjugate heat transfer, porous media, several fluids) yet",
                "regions",
            ))
        } else if case.species.is_some() || case.chemistry.is_some() {
            Some(("species and reacting flows yet (stage AS7)", "species"))
        } else if crate::spray::parcels(case) || case.fog.is_some() {
            Some(("sprays and fog yet (stage AS7)", "spray"))
        } else if !case.vof.is_empty() || !case.two_fluid.is_empty() {
            Some((
                "the volume of fluid or the two-fluid model (they stay on the incompressible form)",
                "vof",
            ))
        } else if !case.immersed.is_empty() {
            Some(("immersed bodies yet", "immersed"))
        } else if case.radiation.is_some() || case.circuits.is_some() {
            Some(("radiation or circuits yet", "radiation"))
        } else if case.mesh_motion.is_some() {
            Some(("a deforming mesh yet (stage AS4)", "mesh_motion"))
        } else if e.acceleration.is_some() || e.cycle.is_some() || e.frozen_flow.is_some() {
            Some((
                "[energy.acceleration], [energy.cycle] or [energy.frozen_flow]",
                "energy",
            ))
        } else if case.run.backend != "cpu" {
            Some((
                "a GPU backend yet (stage AS5); use [run] backend = \"cpu\"",
                "run.backend",
            ))
        } else if case.run.ranks.iter().any(|&r| r > 1) {
            Some(("several ranks yet (stage AS4)", "run.ranks"))
        } else {
            None
        };
    if let Some((w, key)) = what {
        return refuse(w, key);
    }
    // the density must follow the pressure: an ideal gas so far
    let (curve, owner) = crate::density::fluid_curve(case)?;
    if curve.ideal_gas().is_none() {
        return Err(diag::err(
            Diagnostic::new(
                diag::CMP_NO_PRESSURE,
                format!(
                    "[energy] density = \"compressible\" needs a density that follows the \
                     pressure, but the density of {owner} does not: give the fluid the form \
                     `{{ form = \"ideal-gas\" }}` with a `molar_mass` (real gases come with \
                     stage AS4b)"
                ),
            )
            .key("fluid.density"),
        ));
    }
    Ok(())
}

/// Attaches the all-speed form to the flow, whose variable density is set
/// up (nothing without `density = "compressible"`).
pub fn attach(fl: &mut Flow, case: &FlowCase) -> Result<()> {
    if !wanted(case) {
        return Ok(());
    }
    let Some(d) = fl.density.as_deref() else {
        anyhow::bail!("the all-speed form needs the variable density of the flow");
    };
    let p_op = d.operating_pressure();
    // a closed domain: in a time step the storage term of the pressure
    // equation fixes the pressure level through the mass, so the reference
    // cell goes; a steady run keeps it (its level is the operating
    // pressure at the reference point)
    if fl.transient {
        fl.reference_cell = None;
        fl.reference_rank = None;
    }
    fl.compressible = Some(Box::new(State {
        p_op,
        pressure_range: (p_op, p_op),
        ..Default::default()
    }));
    Ok(())
}

impl Flow {
    /// The factor (p_op + p)/p_op of the all-speed form per cell (with the
    /// halo) and per boundary face, from the current pressure (`None` in
    /// the incompressible and low-Mach forms). A pressure that is not
    /// positive stops the run (CMP003).
    pub(crate) fn compressible_pressure_factor(&mut self) -> Result<Option<(Vec<f64>, Vec<f64>)>> {
        let Some(p_op) = self.compressible.as_deref().map(|s| s.p_op) else {
            return Ok(None);
        };
        let p = self.dev.download_with_halo(self.f.p)?;
        let pb = self.dev.download(self.f.pb)?;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut bad = None;
        for (c, &g) in p.iter().enumerate() {
            let a = p_op + g;
            if a.is_nan() || a <= 0.0 {
                bad.get_or_insert((c, a));
            }
            lo = lo.min(a);
            hi = hi.max(a);
        }
        if let Some((c, a)) = bad {
            let x = &self.disc.cell_centroid;
            let at = if c < x.x.len() {
                format!(" at ({:.4e}, {:.4e}, {:.4e}) m", x.x[c], x.y[c], x.z[c])
            } else {
                String::new()
            };
            return Err(diag::err(Diagnostic::new(
                diag::CMP_NOT_POSITIVE,
                format!(
                    "the absolute pressure of cell {c}{at} is {a:.6e} Pa in outer iteration {} \
                     (operating pressure {p_op:.6e} Pa): the all-speed form needs a positive \
                     pressure; try a smaller time step or a start field closer to the boundary \
                     values",
                    self.iteration
                ),
            )));
        }
        let cells: Vec<f64> = p.iter().map(|&g| (p_op + g) / p_op).collect();
        // a boundary pressure that is not positive (an extrapolated value of
        // a first iteration) takes the pressure of its cell
        let ni = self.disc.n_interior;
        let faces: Vec<f64> = pb
            .iter()
            .enumerate()
            .map(|(fb, &g)| {
                let a = p_op + g;
                if a > 0.0 {
                    a / p_op
                } else {
                    cells[self.disc.owner[ni + fb] as usize]
                }
            })
            .collect();
        if let Some(st) = self.compressible.as_deref_mut() {
            st.inv_p = p.iter().map(|&g| 1.0 / (p_op + g)).collect();
            st.pressure_range = (lo, hi);
        }
        Ok(Some((cells, faces)))
    }

    /// Adds the compressibility terms to the pressure-correction rows in
    /// `w.pval` for the predicted fluxes `m`: the storage term
    /// ψ V a₀/Δt on the diagonal (in a time step) and the convection term
    /// Σ ±ṁ (ψ/ρ)_u p′_u, upwind. Returns whether the all-speed form is
    /// on (the matrix is then not symmetric).
    pub(crate) fn compressible_rows(&mut self, m: Buf) -> Result<bool> {
        self.compressible_rows_in(self.w.pval, m)
    }

    /// [`Flow::compressible_rows`] for the pressure matrix `pval` (the
    /// coupled algorithm has two: the continuity row and the pressure
    /// block of its preconditioner).
    pub(crate) fn compressible_rows_in(&mut self, pval: Buf, m: Buf) -> Result<bool> {
        // the all-speed form always has the variable density of stage 7c
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(false);
        };
        let mut val = self.dev.download(pval)?;
        let flux = self.dev.download(m)?;
        let d = &self.disc;
        let (nc, ni) = (d.n_cells, d.n_interior);
        let rho = &den.rho;
        let storage = self.density_time.map(|(a, dt)| a[0] / dt);
        let inv_p = &st.inv_p;
        let mut dominance: f64 = 0.0;
        for c in 0..nc {
            let mut diag = match storage {
                // ψ V a₀/Δt with ψ = ρ/(p_op + p)
                Some(s) => s * d.cell_volume[c] * rho[c] * inv_p[c],
                None => 0.0,
            };
            let (lo, hi) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
            // the slots of the row follow its interior faces (the kernel
            // `pressure_row`)
            let mut j = 1;
            let mut off = 0.0;
            for &entry in &d.cell_faces[lo..hi] {
                let (f, is_nb) = unpack_face(entry);
                if f >= ni {
                    continue;
                }
                let pos = d.sell.pos(c, j);
                let out = if is_nb { -flux[f] } else { flux[f] };
                if out > 0.0 {
                    diag += out * inv_p[c];
                } else {
                    let other = if is_nb { d.owner[f] } else { d.neighbour[f] } as usize;
                    val[pos] += out * inv_p[other];
                }
                off += val[pos].abs();
                j += 1;
            }
            let pos = d.sell.pos(c, 0);
            val[pos] += diag;
            dominance = dominance.max(off / val[pos].abs().max(f64::MIN_POSITIVE));
        }
        self.dev.upload(pval, &val)?;
        if let Some(st) = self.compressible.as_deref_mut() {
            st.flux = flux;
            st.dominance = dominance;
        }
        Ok(true)
    }

    /// The preconditioner of the non-symmetric pressure solve: the
    /// aggregation multigrid of the symmetric part of `w.pval` (set up at
    /// the first solve and when `rebuild`), or the Jacobi preconditioner
    /// when `[solver.pressure] preconditioner` asks for it, when the
    /// storage term rules the matrix ([`JACOBI_DOMINANCE`]: a small
    /// acoustic Courant number) or when the setup fails.
    pub(crate) fn compressible_preconditioner(&mut self, rebuild: bool) -> Result<Preconditioner> {
        let chosen = self.compressible_choice(rebuild)?;
        if let Some(st) = self.compressible.as_deref_mut() {
            st.amg = chosen == Preconditioner::Amg;
        }
        Ok(chosen)
    }

    /// The preconditioner and whether conjugate gradients apply, for a
    /// solve with the pressure matrix outside [`Flow::pressure_correction`]
    /// (the coupled algorithm): the one of `[solver.pressure]` and CG, or
    /// with the all-speed form the choice of the last
    /// [`Flow::compressible_preconditioner`] and BiCGStab.
    pub(crate) fn pressure_krylov(&self) -> (Preconditioner, bool) {
        match self.compressible.as_deref() {
            Some(st) if st.amg => (Preconditioner::Amg, false),
            Some(_) => (Preconditioner::Jacobi, false),
            None => (self.settings.pressure.preconditioner, true),
        }
    }

    /// The pressure matrix `w.pval` of the all-speed form differs from the
    /// one of its last multigrid setup by more than `reuse` (Σ|a − b|/Σ|a|;
    /// the coupled algorithm, whose pressure block changes with D̂ in every
    /// outer iteration). `false` without a kept matrix.
    pub(crate) fn compressible_matrix_changed(&mut self, reuse: f64) -> Result<bool> {
        let Some(old) = self
            .compressible
            .as_deref()
            .and_then(|st| st.setup_matrix.as_deref())
        else {
            return Ok(false);
        };
        if reuse >= 1.0 {
            return Ok(false);
        }
        let cur = self.dev.download(self.w.pval)?;
        Ok(old.len() != cur.len()
            || crate::coupled::matrix_change(&cur, old, None, &[], None) > reuse)
    }

    fn compressible_choice(&mut self, rebuild: bool) -> Result<Preconditioner> {
        if self.settings.pressure.preconditioner != Preconditioner::Amg {
            return Ok(Preconditioner::Jacobi);
        }
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(Preconditioner::Jacobi);
        };
        if st.dominance <= JACOBI_DOMINANCE {
            // a hierarchy of an earlier matrix is not kept
            st.multigrid = None;
            st.jacobi_solves += 1;
            return Ok(Preconditioner::Jacobi);
        }
        match st.multigrid {
            Some(true) if !rebuild => return Ok(Preconditioner::Amg),
            Some(false) if !rebuild => return Ok(Preconditioner::Jacobi),
            _ => {}
        }
        let t = std::time::Instant::now();
        let amg = self.settings.pressure.amg.clone();
        let ok = self.dev.amg_setup_slot(0, self.w.pval, &amg, true).is_ok();
        // the coupled algorithm compares later matrices with this one
        let kept = if ok && !self.transient && self.settings.algorithm(false) == Algorithm::Coupled
        {
            Some(self.dev.download(self.w.pval)?)
        } else {
            None
        };
        self.timings.amg_setup += t.elapsed().as_secs_f64();
        if let Some(st) = self.compressible.as_deref_mut() {
            st.multigrid = Some(ok);
            st.fallbacks += usize::from(!ok);
            st.setup_matrix = kept;
        }
        if ok {
            self.amg_setups += 1;
            Ok(Preconditioner::Amg)
        } else {
            self.dev.amg_select(0)?;
            Ok(Preconditioner::Jacobi)
        }
    }

    /// A steady closed domain keeps the mass of its start state: the
    /// pressure correction is fixed in the reference cell, so after the
    /// update the pressure is shifted by one value for all cells until the
    /// mass Σ ρ V is that of the start (for an ideal gas the mass is linear
    /// in the shift, ∂M/∂p = Σ V ρ/(p_op + p)), and the density follows.
    /// The pressure level is then a result, as p₀ of a closed volume in the
    /// low-Mach form. Nothing in a time step (the storage term keeps the
    /// mass) and with a pressure boundary.
    pub(crate) fn compressible_closed_level(&mut self) -> Result<()> {
        if self.transient || self.reference_cell.is_none() {
            return Ok(());
        }
        let (Some(d), Some(st)) = (self.density.as_deref(), self.compressible.as_deref()) else {
            return Ok(());
        };
        let mut slope = foehncraft_core::exact::ExactSum::new();
        for (c, v) in d.volumes().iter().enumerate() {
            slope.add(v * d.rho[c] * st.inv_p[c]);
        }
        let slope = slope.value();
        if slope <= 0.0 {
            return Ok(());
        }
        let shift = (d.start_mass() - d.total_mass()) / slope;
        if shift == 0.0 || !shift.is_finite() {
            return Ok(());
        }
        // p ← p + shift, in the cells and on the boundary faces
        self.dev.subtract(self.f.p, -shift)?;
        self.dev.subtract(self.f.pb, -shift)?;
        self.refresh_density()
    }

    /// Books a pressure solve of the all-speed form.
    pub(crate) fn compressible_solved(&mut self, iterations: usize) {
        if let Some(st) = self.compressible.as_deref_mut() {
            st.solves += 1;
            st.iterations += iterations;
        }
    }

    /// Adds the density part ṁ* (ψ/ρ)_u p′_u of the flux correction to
    /// the corrected fluxes `w.mc` of the interior faces (the predicted
    /// fluxes are those of the last [`Flow::compressible_rows`]).
    pub(crate) fn compressible_fluxes(&mut self) -> Result<()> {
        self.compressible_fluxes_of(self.w.pc)
    }

    /// [`Flow::compressible_fluxes`] with the pressure increment `dp` (the
    /// increment δp of the coupled system).
    pub(crate) fn compressible_fluxes_of(&mut self, dp: Buf) -> Result<()> {
        let Some(st) = self.compressible.as_deref() else {
            return Ok(());
        };
        let w = self.w;
        let pc = self.dev.download_with_halo(dp)?;
        let mut mc = self.dev.download(w.mc)?;
        let d = &self.disc;
        let faces = mc.iter_mut().zip(&st.flux).take(d.n_interior);
        for (f, (corrected, &m)) in faces.enumerate() {
            let u = if m >= 0.0 { d.owner[f] } else { d.neighbour[f] } as usize;
            *corrected += m * st.inv_p[u] * pc[u];
        }
        self.dev.upload(w.mc, &mc)
    }
}

/// The all-speed form at the end of a solve, for the report.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Summary {
    /// The operating pressure (Pa).
    pub operating_pressure: f64,
    /// The smallest and the largest absolute pressure of the cells (Pa).
    pub pressure_min: f64,
    /// See `pressure_min`.
    pub pressure_max: f64,
    /// The largest acoustic Courant number of the last time step,
    /// (|u| + a) Δt/Δx with Δx = V/A_max, the extent of the cell normal to
    /// its largest face, and a the speed at which this stage carries sound
    /// (stage AS1: the isothermal speed √(p/ρ)); `None` in a steady run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub acoustic_courant: Option<f64>,
    /// The continuity of the domain in the last time step, with the
    /// weights of its backward differences: the storage Σ V ∂ρ/∂t plus the
    /// net flow out through the boundaries, over the larger of the boundary
    /// flows Σ|ṁ| and the storage Σ|V ∂ρ/∂t| (`None` in a steady run).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub continuity: Option<f64>,
    /// Pressure solves with BiCGStab and their iterations.
    pub pressure_solves: usize,
    /// See `pressure_solves`.
    pub pressure_iterations: usize,
    /// Of the solves, those with the Jacobi preconditioner because the
    /// storage term ruled the matrix (a small acoustic Courant number); the
    /// others took the multigrid.
    pub jacobi_solves: usize,
    /// Multigrid setups that failed (those solves took the Jacobi
    /// preconditioner).
    #[serde(skip_serializing_if = "is_zero")]
    pub multigrid_fallbacks: usize,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// The summary of the all-speed form of `fl` (`None` without it). An
/// acoustic Courant number above one becomes a limitation of the run
/// (CMP010, [`crate::limitations`]).
pub(crate) fn summary(fl: &mut Flow) -> Result<Option<Summary>> {
    // the all-speed form always has the variable density of stage 7c
    if fl.compressible.is_none() || fl.density.is_none() {
        return Ok(None);
    }
    let acoustic_courant = match fl.density_time {
        Some((_, dt)) => {
            let u = fl.f.u;
            let ux = fl.dev.download(u.x)?;
            let uy = fl.dev.download(u.y)?;
            let uz = fl.dev.download(u.z)?;
            let d = &fl.disc;
            let (Some(den), Some(st)) = (fl.density.as_deref(), fl.compressible.as_deref()) else {
                return Ok(None);
            };
            let mut cfl: f64 = 0.0;
            for c in 0..d.n_cells.min(st.inv_p.len()) {
                // the isothermal speed of sound √(p/ρ) (stage AS1)
                let a = (1.0 / (st.inv_p[c] * den.rho[c])).sqrt();
                let speed = (ux[c] * ux[c] + uy[c] * uy[c] + uz[c] * uz[c]).sqrt();
                let (lo, hi) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
                let mut area: f64 = 0.0;
                for &entry in &d.cell_faces[lo..hi] {
                    let (f, _) = unpack_face(entry);
                    area = area.max(
                        (d.face_area.x[f] * d.face_area.x[f]
                            + d.face_area.y[f] * d.face_area.y[f]
                            + d.face_area.z[f] * d.face_area.z[f])
                            .sqrt(),
                    );
                }
                cfl = cfl.max(dt * (speed + a) * area / d.cell_volume[c]);
            }
            Some(cfl)
        }
        None => None,
    };
    let continuity = match fl.density_time {
        Some((a, dt)) => {
            let flux = fl.dev.download(fl.f.mass_flux)?;
            let boundary = &flux[fl.disc.n_interior.min(flux.len())..];
            let Some(den) = fl.density.as_deref() else {
                return Ok(None);
            };
            let storage = den.mass_source(a, dt).unwrap_or_default();
            let (mut net, mut flows, mut stored) = (
                foehncraft_core::exact::ExactSum::new(),
                foehncraft_core::exact::ExactSum::new(),
                foehncraft_core::exact::ExactSum::new(),
            );
            for &m in boundary {
                net.add(m);
                flows.add(m.abs());
            }
            for &s in &storage {
                net.add(s);
                stored.add(s.abs());
            }
            let scale = flows.value().max(stored.value());
            Some(if scale > 0.0 {
                net.value() / scale
            } else {
                0.0
            })
        }
        None => None,
    };
    let Some(st) = fl.compressible.as_deref() else {
        return Ok(None);
    };
    Ok(Some(Summary {
        operating_pressure: st.p_op,
        pressure_min: st.pressure_range.0,
        pressure_max: st.pressure_range.1,
        acoustic_courant,
        continuity,
        pressure_solves: st.solves,
        pressure_iterations: st.iterations,
        jacobi_solves: st.jacobi_solves,
        multigrid_fallbacks: st.fallbacks,
    }))
}
