//! All-speed compressible flow (step 33, D414 to D420): stage AS1, the
//! density of the local pressure and the compressible pressure equation,
//! stage AS1b, the same terms in the coupled algorithm, and stage AS2, the
//! conservative total energy.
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
//! **Total energy (stage AS2, D415).** The energy equation of the solver
//! is solved for the temperature (D150): ρ c_p on the diagonal, the
//! conduction implicit, and its residual at convergence is that of the
//! sensible enthalpy in the form ρ ∂h/∂t + Σ ṁ (h_f − h_P). The residual
//! of the specific total energy E = h − p/ρ + ½|u|² in conservative form,
//!
//! ```text
//! V ∂(ρE)/∂t + Σ_f ṁ_f (h + ½|u|²)_f = Σ_f λ ∇T·S + Σ_f (τ·u)_f·S ,
//! ```
//!
//! differs from it by terms that [`Flow::total_energy_source`] puts on the
//! right-hand side as a source per cell: the change of the pressure
//! V ∂p/∂t, the storage and the upwind convection of the kinetic energy
//! K = ½|u|², −(ρ V ∂K/∂t + Σ ṁ (K_f − K_P)), the work of the viscous
//! stress on the faces (with the work of a moving wall), and the products
//! of the density change and the change of h + K over the time levels,
//! which make the storage that of ρ(h + K) when the continuity holds. What
//! is conserved is the sum over the cells of the left-hand side; the
//! kinetic energy that the discrete momentum equation loses is heat inside
//! this total. All terms are explicit in the outer iteration, so the
//! balance of a time step holds to the tolerance of its outer iterations.
//!
//! **Isentropic compressibility.** The pressure equation is solved before
//! the energy equation, which then raises the temperature with the
//! pressure: T′ = p′/(ρ c_p) without heat conduction. The density that
//! follows is ρ* + ψ p′/γ, not ρ* + ψ p′: in a time step the pressure
//! correction therefore takes the isentropic compressibility ψ/γ = 1/c²
//! (γ = c_p/c_v), and one outer iteration carries sound at the isentropic
//! speed. With ψ instead, the mass defect left by the temperature change
//! would fall by only (γ − 1)/γ per outer iteration (compare the analysis
//! of segregated and coupled forms by Nerinckx, Vierendeels & Dick 2005).
//! The converged step does not depend on the choice: the density is always
//! that of the equation of state. A steady run keeps ψ.
//!
//! **Not yet.** The compressible terms are assembled on the host from
//! device buffers; the kernels come with the GPU stage AS5. [`validate`]
//! refuses what the form does not run with yet (CMP001). A restart does
//! not hold pⁿ⁻¹ and Kⁿ⁻¹ (nor ρⁿ⁻¹, as in stage 7c): the first step of a
//! restarted BDF2 run takes them from the fields of the restart, so the
//! total energy is kept over a restart to the error of one first-order
//! step, not to round-off. The first-law frame of a run still has the rows
//! of the low-Mach form, and its check (BAL004) is off in a time step; the
//! rows of the total energy come with the ledger of stage AS4.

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
    /// ψ/ρ of the pressure equation per cell at the last density refresh:
    /// 1/(p_op + p) of an ideal gas in a steady run, the isentropic
    /// 1/(γ (p_op + p)) = 1/(ρ c²) in a time step.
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
    /// h_s(T) of the gas, for the total energy (stage AS2).
    enthalpy: Option<crate::energy::Enthalpy>,
    /// The fields of the last two time levels that the total energy needs.
    levels: Option<Levels>,
    /// The levels before the last step start (taking a step back).
    saved: Option<Option<Levels>>,
    /// The total energy of the domain at the first step start (J).
    energy_start: Option<f64>,
}

/// The pressure (relative to the operating pressure) and the kinetic
/// energy ½|u|² per cell at tⁿ and tⁿ⁻¹ (the temperatures of these levels
/// are those of the energy equation).
#[derive(Debug, Clone, Default)]
struct Levels {
    p: [Vec<f64>; 2],
    k: [Vec<f64>; 2],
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
                    "[energy] density = \"compressible\" (the all-speed form, step 33) does \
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
             energy; remove the key",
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
    let enthalpy = crate::energy::Enthalpy::of(d.specific_heat());
    fl.compressible = Some(Box::new(State {
        p_op,
        pressure_range: (p_op, p_op),
        enthalpy: Some(enthalpy),
        ..Default::default()
    }));
    Ok(())
}

impl Flow {
    /// The factor (p_op + p)/p_op of the all-speed form per cell (with the
    /// halo) and per boundary face, from the current pressure (`None` in
    /// the incompressible and low-Mach forms). A pressure that is not
    /// positive stops the run (CMP003). `t` is the temperature per cell:
    /// in a time step the pressure equation takes the isentropic
    /// compressibility ψ/γ(T) (stage AS2).
    pub(crate) fn compressible_pressure_factor(
        &mut self,
        t: &[f64],
    ) -> Result<Option<(Vec<f64>, Vec<f64>)>> {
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
        let isentropic = self.density_time.is_some();
        let den = self.density.as_deref();
        let inv_p: Vec<f64> = p
            .iter()
            .enumerate()
            .map(|(c, &g)| {
                let gamma = match (isentropic, den, t.get(c)) {
                    (true, Some(d), Some(&t)) => d.gamma(t),
                    _ => 1.0,
                };
                1.0 / (gamma * (p_op + g))
            })
            .collect();
        if let Some(st) = self.compressible.as_deref_mut() {
            st.inv_p = inv_p;
            st.pressure_range = (lo, hi);
        }
        Ok(Some((cells, faces)))
    }

    /// ½|u|² per own cell.
    fn kinetic_energy(&mut self) -> Result<Vec<f64>> {
        let u = self.f.u;
        let (ux, uy, uz) = (
            self.dev.download(u.x)?,
            self.dev.download(u.y)?,
            self.dev.download(u.z)?,
        );
        Ok((0..self.disc.n_cells)
            .map(|c| 0.5 * (ux[c] * ux[c] + uy[c] * uy[c] + uz[c] * uz[c]))
            .collect())
    }

    /// The start of a time step (stage AS2): the pressure and the kinetic
    /// energy of the current fields become level n of the total energy,
    /// level n becomes n − 1.
    pub(crate) fn compressible_step_start(&mut self) -> Result<()> {
        if self.compressible.is_none() {
            return Ok(());
        }
        let nc = self.disc.n_cells;
        let mut p = self.dev.download(self.f.p)?;
        p.truncate(nc);
        let k = self.kinetic_energy()?;
        let first = self
            .compressible
            .as_deref()
            .is_some_and(|st| st.energy_start.is_none());
        let energy = if first {
            Some(self.total_energy()?)
        } else {
            None
        };
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(());
        };
        if let Some(e) = energy {
            st.energy_start = e;
        }
        let prev = st.levels.take();
        st.saved = Some(prev.clone());
        let (p1, k1) = match prev {
            Some(l) => {
                let [p, _] = l.p;
                let [k, _] = l.k;
                (p, k)
            }
            None => (p.clone(), k.clone()),
        };
        st.levels = Some(Levels {
            p: [p, p1],
            k: [k, k1],
        });
        Ok(())
    }

    /// Takes the last [`Flow::compressible_step_start`] back (a rejected
    /// step).
    pub(crate) fn compressible_step_back(&mut self) {
        if let Some(st) = self.compressible.as_deref_mut()
            && let Some(saved) = st.saved.take()
        {
            st.levels = saved;
        }
    }

    /// The total energy of the domain Σ V (ρ (h_s + ½|u|²) − p) with the
    /// absolute pressure and h_s from [`crate::energy::H_REF_T`] (J);
    /// `None` without the all-speed form.
    pub(crate) fn total_energy(&mut self) -> Result<Option<f64>> {
        if self.compressible.is_none() {
            return Ok(None);
        }
        let nc = self.disc.n_cells;
        let p = self.dev.download(self.f.p)?;
        let k = self.kinetic_energy()?;
        let Some(t) = self.fluid_temperature()? else {
            return Ok(None);
        };
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(None);
        };
        let Some(h) = st.enthalpy.as_ref() else {
            return Ok(None);
        };
        let mut sum = foehncraft_core::exact::ExactSum::new();
        for c in 0..nc {
            sum.add(
                self.disc.cell_volume[c] * (den.rho[c] * (h.at(t[c]) + k[c]) - (st.p_op + p[c])),
            );
        }
        Ok(Some(sum.value()))
    }

    /// The source of the energy equation per cell (W/m³) that makes its
    /// residual the one of the conservative total energy (stage AS2, the
    /// module text), with the fields of this outer iteration: the
    /// convecting mass fluxes `conv`, the pressure and the velocity after
    /// the pressure correction, the velocity gradients of its start.
    /// `None` without the all-speed form or without an energy equation.
    pub(crate) fn total_energy_source(&mut self, conv: Buf) -> Result<Option<Vec<f64>>> {
        if self.compressible.is_none() || self.density.is_none() {
            return Ok(None);
        }
        let Some(mut t) = self.fluid_temperature()? else {
            return Ok(None);
        };
        let (nc, ni, nf) = (self.disc.n_cells, self.disc.n_interior, self.disc.n_faces);
        t.truncate(nc);
        let m = self.dev.download(conv)?;
        let p = self.dev.download(self.f.p)?;
        let mu = self.dev.download(self.dev.face_viscosity())?;
        let (fu, fb, fg) = (self.f.u, self.f.ub, self.f.grad_u);
        let mut u = Vec::with_capacity(3);
        let mut ub = Vec::with_capacity(3);
        for (c, b) in fu.all().into_iter().zip(fb.all()) {
            u.push(self.dev.download_with_halo(c)?);
            ub.push(self.dev.download(b)?);
        }
        // g[i][j] = ∂u_i/∂x_j
        let mut g = Vec::with_capacity(3);
        for b in fg {
            g.push([
                self.dev.download_with_halo(b.x)?,
                self.dev.download_with_halo(b.y)?,
                self.dev.download_with_halo(b.z)?,
            ]);
        }
        // Tⁿ and Tⁿ⁻¹ of the energy equation (its current field starts a
        // step from an extrapolated value)
        let t_old = match (
            self.density_time,
            self.scalars.as_ref().and_then(|s| s.energy_old()),
        ) {
            (Some((a, _)), Some((o1, o2))) => Some([
                self.dev.download(o1)?,
                if a[2] != 0.0 {
                    self.dev.download(o2)?
                } else {
                    Vec::new()
                },
            ]),
            _ => None,
        };
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(None);
        };
        let d = &self.disc;
        let kin = |c: usize| 0.5 * (u[0][c] * u[0][c] + u[1][c] * u[1][c] + u[2][c] * u[2][c]);
        let mut q = vec![0.0; nc];
        let (xc, sf) = (&d.cell_centroid, &d.face_area);
        for f in 0..nf {
            let o = d.owner[f] as usize;
            let s = [sf.x[f], sf.y[f], sf.z[f]];
            if f < ni {
                let n = d.neighbour[f] as usize;
                let w = d.weight[f];
                // the kinetic energy carried by the flux, upwind, in the
                // form Σ ṁ (K_f − K_P)
                let (ko, kn) = (kin(o), kin(n));
                let kf = if m[f] >= 0.0 { ko } else { kn };
                // the work of the viscous stress τ = μ (∇u + ∇uᵀ − ⅔ ∇·u I)
                // on the face: the interpolated gradient with the compact
                // difference along the line of the centroids
                let mut dx = [xc.x[n] - xc.x[o], xc.y[n] - xc.y[o], xc.z[n] - xc.z[o]];
                if f >= d.periodic {
                    let k = f - d.periodic;
                    dx[0] += d.shift.x[k];
                    dx[1] += d.shift.y[k];
                    dx[2] += d.shift.z[k];
                }
                let d2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
                let mut gf = [[0.0; 3]; 3];
                let mut uf = [0.0; 3];
                for i in 0..3 {
                    uf[i] = w * u[i][o] + (1.0 - w) * u[i][n];
                    let mut along = 0.0;
                    for j in 0..3 {
                        gf[i][j] = w * g[i][j][o] + (1.0 - w) * g[i][j][n];
                        along += gf[i][j] * dx[j];
                    }
                    let corr = (u[i][n] - u[i][o] - along) / d2;
                    for j in 0..3 {
                        gf[i][j] += corr * dx[j];
                    }
                }
                let div = gf[0][0] + gf[1][1] + gf[2][2];
                let mut work = 0.0;
                for i in 0..3 {
                    let mut traction = -2.0 / 3.0 * div * s[i];
                    for j in 0..3 {
                        traction += (gf[i][j] + gf[j][i]) * s[j];
                    }
                    work += mu[f] * traction * uf[i];
                }
                if o < nc {
                    q[o] += work - m[f] * (kf - ko);
                }
                if n < nc {
                    q[n] += -work + m[f] * (kf - kn);
                }
            } else {
                // a boundary face: the kinetic energy of an inflow is that
                // of the boundary velocity; the viscous work is that of the
                // shear stress μ Δu_t |S|²/(d·S) on the boundary velocity
                // (the work of a moving wall on the gas)
                let b = f - ni;
                let vb = [ub[0][b], ub[1][b], ub[2][b]];
                let ko = kin(o);
                let kf = if m[f] >= 0.0 {
                    ko
                } else {
                    0.5 * (vb[0] * vb[0] + vb[1] * vb[1] + vb[2] * vb[2])
                };
                let s2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
                let du = [vb[0] - u[0][o], vb[1] - u[1][o], vb[2] - u[2][o]];
                let dn = (du[0] * s[0] + du[1] * s[1] + du[2] * s[2]) / s2;
                let mut work = 0.0;
                for i in 0..3 {
                    work += mu[f] * d.dgeo[f] * (du[i] - dn * s[i]) * vb[i];
                }
                q[o] += work - m[f] * (kf - ko);
            }
        }
        // the time terms: V ∂p/∂t − ρ V ∂K/∂t and the products of the
        // changes of ρ and of h + K over the levels
        if let (Some((a, dt)), Some(l), Some(old), Some(h), Some(t_old)) = (
            self.density_time,
            st.levels.as_ref(),
            den.old.as_ref(),
            st.enthalpy.as_ref(),
            t_old.as_ref(),
        ) {
            // the coefficients of the levels n and n − 1 (a holds −a₁, −a₂)
            let b = [-a[1], -a[2]];
            for c in 0..nc {
                let k0 = kin(c);
                let h0 = h.at(t[c]);
                let mut dp = a[0] * p[c];
                let mut dk = a[0] * k0;
                let mut cross = 0.0;
                for (i, &bi) in b.iter().enumerate() {
                    if bi == 0.0 {
                        continue;
                    }
                    dp += bi * l.p[i][c];
                    dk += bi * l.k[i][c];
                    cross +=
                        bi * (den.rho[c] - old[i][c]) * (h.at(t_old[i][c]) - h0 + l.k[i][c] - k0);
                }
                q[c] += d.cell_volume[c] * (dp - den.rho[c] * dk + cross) / dt;
            }
        }
        for (x, v) in q.iter_mut().zip(&d.cell_volume) {
            *x /= v;
        }
        Ok(Some(q))
    }

    /// In a time step (stage AS2): after a pressure correction `w.pc`
    /// (taken with the factor `alpha_p`) the temperature follows the
    /// pressure along the isentrope, T (p_new/p_old)^((γ − 1)/γ), so that
    /// the density of the new pressure is the one the pressure equation
    /// assumed, ρ* + ψ p′/γ. The energy equation of the outer iteration
    /// then replaces this prediction by its solution.
    pub(crate) fn compressible_temperature(&mut self, alpha_p: f64) -> Result<()> {
        let Some(p_op) = self.compressible.as_deref().map(|s| s.p_op) else {
            return Ok(());
        };
        if self.density_time.is_none() || self.cht.is_some() {
            return Ok(());
        }
        let Some(phi) = self.scalars.as_ref().and_then(|s| s.energy_phi()) else {
            return Ok(());
        };
        let Some(den) = self.density.as_deref() else {
            return Ok(());
        };
        let mut t = self.dev.download(phi)?;
        let p = self.dev.download(self.f.p)?;
        let pc = self.dev.download(self.w.pc)?;
        for c in 0..self.disc.n_cells {
            let new = p_op + p[c];
            let old = new - alpha_p * pc[c];
            if old > 0.0 && new > 0.0 {
                let gamma = den.gamma(t[c]);
                t[c] *= (new / old).powf((gamma - 1.0) / gamma);
            }
        }
        self.dev.upload(phi, &t)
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
                // ψ V a₀/Δt with the isentropic ψ = ρ/(γ (p_op + p))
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
    /// its largest face, and a the speed of sound √(γ p/ρ); `None` in a
    /// steady run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub acoustic_courant: Option<f64>,
    /// The total energy of the domain Σ V (ρ (h_s + ½|u|²) − p) at the end
    /// of the run (J; stage AS2), with the absolute pressure and the
    /// sensible enthalpy h_s counted from 298.15 K as everywhere in the
    /// solver (so the value can be negative; its change is what the
    /// boundaries add); `None` in a steady run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub total_energy: Option<f64>,
    /// The same at the start of the first time step (J).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub total_energy_start: Option<f64>,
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
                // the speed of sound √(γ p/ρ)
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
    let total_energy = match fl.density_time {
        Some(_) => fl.total_energy()?,
        None => None,
    };
    let Some(st) = fl.compressible.as_deref() else {
        return Ok(None);
    };
    Ok(Some(Summary {
        total_energy,
        total_energy_start: st.energy_start.filter(|_| total_energy.is_some()),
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
