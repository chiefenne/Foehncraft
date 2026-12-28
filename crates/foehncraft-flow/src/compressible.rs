//! All-speed compressible flow (step 33, D414 to D420): stage AS1, the
//! density of the local pressure and the compressible pressure equation,
//! stage AS1b, the same terms in the coupled algorithm, stage AS2, the
//! conservative total energy, stage AS3, the upwind-biased face density
//! and the boundaries of a high-speed flow, and stage AS4, the deforming
//! mesh and the ledger of the total energy.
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
//! ([`crate::device::FlowDevice::pressure_rows`]); `Flow::compressible_rows`
//! adds the storage term to the diagonal and the convection term to the
//! diagonal (outflow) and the off-diagonal entries (inflow). The matrix is
//! no longer symmetric: BiCGStab with the aggregation multigrid of the
//! symmetric part, or with the Jacobi preconditioner when that setup fails.
//! With ψ = 0 both terms vanish and the equation is that of the
//! incompressible flow. After the solve `Flow::compressible_fluxes` adds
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
//! mass of its start state (`Flow::compressible_closed_level`): the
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
//! **The solver's own choice (stage AS5).** At each rebuild point of the
//! hierarchy (`[solver] amg_rebuild`) the solve first tries the Jacobi
//! preconditioner with the budget of `MULTIGRID_COST` times the
//! iterations per solve that the multigrid took since the last rebuild
//! point (`TRIAL_ITERATIONS` before the first measurement): when it
//! converges within it, Jacobi is cheaper and takes the solves until the
//! next rebuild point, without a setup; otherwise the multigrid is set up
//! and the solve goes on from the iterate. A solve that stops at
//! `[solver.pressure] max_iter` goes on from its iterate, up to
//! [`SOLVE_ROUNDS`] times that limit in all: a Jacobi solve with the
//! multigrid once (the matrix may have changed since the rebuild point),
//! and a round of the multigrid that leaves more than `STALL` of the
//! residual hands the solve to Jacobi until the next rebuild point. Only
//! a solve that has not converged then counts as stopped at its limit.
//! The decisions follow from iteration counts and the residuals of all
//! cells, never from timings, so a run is reproducible and the ranks of a
//! run decide alike.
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
//! differs from it by terms that `Flow::total_energy_source` puts on the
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
//! **Face density (stage AS3).** Above a face Mach number of
//! [`UPWIND_MACH`] the density of an interior face moves from the central
//! value to the upwind one with the share 1 − (0.9/M)² (the retarded
//! density of the pressure-based methods), reconstructed linearly from the
//! upwind cell and limited ([`Limiter`], `[compressible] limiter`). Below
//! it the densities are those of stage 7c bit for bit. The kinetic energy
//! of a face in the total-energy source is reconstructed the same way when
//! the energy scheme is of second order, so that h + ½|u|² of a face is
//! one reconstruction.
//!
//! **Boundaries (stage AS3, D419).** On the host, after the boundary
//! values of the device (`Flow::compressible_boundaries`). A
//! total-pressure inlet with `total_temperature`: the Mach number of a
//! face from its mass flux ([`inflow_mach`], Mach 1 when choked), the
//! static temperature and pressure from the isentropic relations, the
//! static temperature per face for the energy equation (the total
//! enthalpy that enters is c_p T₀). A mass-flow inlet holds the mass flux
//! of its faces and takes the density of the local pressure
//! (`Flow::compressible_mass_inlets`). An outlet face whose cell flows
//! out at or above the speed of sound is "open": its pressure is
//! extrapolated from the cell and the pressure correction treats it as an
//! upwind outflow (`Flow::compressible_open_faces`, CMP006).
//! `non_reflecting` (time steps): the pressure of a face follows the
//! outgoing characteristic and relaxes to the given value (Poinsot & Lele
//! 1992; Rudy & Strikwerda 1980),
//! p_b = [p_bⁿ + ρ c (u_n − u_nⁿ) + Δt K p_∞]/(1 + Δt K) with
//! K = [`NON_REFLECTING_SIGMA`] c (1 − M²)/L and L the relaxation length.
//!
//! **Deforming mesh (stage AS4).** On a mesh that moves (stage MS0,
//! [`crate::motion`]) a face sweeps the volume Ḟ_f per time and the
//! continuity of a cell is d(ρV)/dt + Σ_f ±(ṁ_f − ρ_f Ḟ_f) = 0, with the
//! volume of every time level and Σ_f ±Ḟ_f = dV/dt exactly (the space
//! conservation law). The pressure correction keeps its form with the
//! volume of the new level in the storage term and the relative flux
//! ṁ* − ρ*_f Ḟ_f in the convection term and its upwind direction; the
//! Mach number of a face (upwind-biased density, shock flux) is that of
//! the flow relative to it. The conservative total energy of a moving
//! cell,
//!
//! ```text
//! d(ρEV)/dt + Σ_f (ṁ_f − ρ_f Ḟ_f)(h + ½|u|²)_f + Σ_f p_f Ḟ_f = Σ_f λ ∇T·S + Σ_f (τ·u)_f·S ,
//! ```
//!
//! has the work of the pressure on the moving faces as its new term (on a
//! wall that moves with the mesh the relative flux is zero and p Ḟ_f is
//! the work of the wall). In the source of the temperature equation
//! V ∂p/∂t becomes d(pV)/dt − Σ_f p_f Ḟ_f, which the space conservation
//! law turns into Σ_i b_i V^i (p^i − p)/Δt − Σ_f (p_f − p) Ḟ_f with the
//! weights b_i and the volumes V^i of the old levels (the operating
//! pressure drops out, and a uniform state gives zero to round-off); the
//! masses of the levels are ρ^i V^i and the convecting flux is the
//! relative one. The state of the form goes along when the solver is
//! built again on the moved mesh (`State::moved`).
//!
//! **Ledger (stage AS4).** `Flow::total_energy_source` also sums what the
//! source is made of ([`EnergyParts`]): the storage of pV and of the
//! kinetic energy, the kinetic energy the flow carries through each
//! boundary, the work of the pressure on each moving wall and the viscous
//! work on each boundary. The heat balance books them as parts of its
//! heat sources, and the first-law summary of the domain
//! ([`crate::first_law`]) then is that of the total energy
//! Σ V (ρ (h_s + ½|u|²) − p): its change against conduction, the enthalpy
//! and kinetic energy the flow carries and the work on the walls, closed
//! to the tolerance of the outer iterations in every time step (BAL004).
//!
//! **Restart** (stage AS4c). A restart file holds what the fields and the
//! density levels (engine stage EN1) do not give back
//! ([`crate::restart::AllSpeedRestart`], `Flow::compressible_restart`,
//! `Flow::compressible_restore`): the pressure and the kinetic energy of
//! the level before, the shock flux in the mass flux, in a steady run the
//! blending factor with its hold and the under-relaxed Mach numbers of
//! the inflows, the start mass (the pressure level of a steady closed
//! domain) and the pressure matrix of the last multigrid setup. A run
//! continued from it ends bit for bit as the run without the
//! interruption; a file that the all-speed form did not write is refused
//! (CMP001).
//!
//! **Several ranks** (stage AS4d). Every rank computes the bits of its
//! cells in the run on one rank (D93): the sums over the faces of a cell
//! (reconstruction, energy source, shock sensor) run per cell in the order
//! of the faces of the whole mesh, values of the cells of other ranks come
//! through the halo (`State::scratch`), sums over the domain are exact
//! sums over all ranks, and every decision that changes the run or comes
//! before a collective call is taken on the values of all ranks. The
//! restart section is gathered into the order of the whole mesh, so a run
//! continues on any number of ranks.
//!
//! **GPU backends** (stage AS5). The form runs on `cuda` and `hip` as on
//! the CPU, on one rank: the device solves the momentum, the pressure
//! and the energy, and the compressible terms are assembled on the host
//! from device buffers (a download and an upload per pressure matrix).
//! The block sums of a GPU make the results equal to those of the CPU to
//! rounding, not bit for bit (`python3 tools/check/all_speed.py --gpu`
//! compares both, on a Colab T4 with `tools/notebooks/all_speed_colab.ipynb`).
//!
//! **Not yet.** Kernels for the compressible terms on the device; GPUs
//! on several ranks.
//! [`validate`] refuses what the form does not run with yet (CMP001); a
//! motion bundle with events (several epoch meshes) comes with the engine
//! track.

use crate::case::FlowCase;
use crate::density::{DensityModel, ThermodynamicPressure};
use crate::device::Buf;
use crate::diag::{self, Diagnostic};
use crate::mixture_gas::Gas;
use crate::simplec::{Algorithm, Flow};
use anyhow::Result;
use foehncraft_fv::disc::Discretisation;

#[path = "compressible_device.rs"]
mod device;
use foehncraft_fv::solver::{Preconditioner, Scheme};
use foehncraft_kernels::flow::{MOM_FIXED, PB_OUTLET, PB_TOTAL};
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
    /// On a deforming mesh (stage AS4): those fluxes relative to the
    /// moving faces, ṁ − ρ_f Ḟ_f, which carry the density of the pressure
    /// equation (`None` on a mesh at rest).
    relative: Option<Vec<f64>>,
    /// The multigrid hierarchy of the pressure matrix until the next
    /// rebuild point.
    multigrid: Hierarchy,
    /// The iterations per solve of the multigrid between the last two
    /// rebuild points at which it took the solves (0: not measured yet),
    /// from which the budget of the trial of the Jacobi preconditioner
    /// follows (stage AS5).
    measured: f64,
    /// The solves with the multigrid since the last rebuild point and
    /// their iterations with it (stage AS5).
    interval: (usize, usize),
    /// The preconditioner of the last [`Flow::compressible_preconditioner`]
    /// was the multigrid (the coupled algorithm keeps the choice for the
    /// solves of one outer iteration).
    amg: bool,
    /// The matrix of the last multigrid setup: the pressure block of the
    /// steady coupled algorithm changes in every outer iteration, and a
    /// hierarchy of an older matrix needs many more iterations; a restart
    /// file holds it, so that the hierarchy is rebuilt as it was (stage
    /// AS4c).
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
    /// Solves that took the multigrid, in whole or in part (stage AS5).
    pub multigrid_solves: usize,
    /// Rebuild points at which the Jacobi preconditioner was tried first,
    /// and of them those at which it converged within its budget and took
    /// the solves until the next one (stage AS5).
    pub trials: usize,
    /// See `trials`.
    pub jacobi_cheaper: usize,
    /// Solves in which a round of the multigrid stalled and Jacobi took
    /// over (stage AS5).
    pub stalls: usize,
    /// Solves that went on past `[solver.pressure] max_iter` (stage AS5).
    pub continued: usize,
    /// Solves that had not converged after [`SOLVE_ROUNDS`] times
    /// `[solver.pressure] max_iter` iterations (before stage AS5: at
    /// `max_iter`).
    pub solves_at_limit: usize,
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
    /// The parts of the last total-energy source, for the ledger (stage
    /// AS4).
    parts: Option<EnergyParts>,
    /// γ = c_p/c_v and the absolute pressure per cell (with the halo) at
    /// the last density refresh: the speed of sound √(γ p/ρ) (stage AS3).
    pub(crate) gamma: Vec<f64>,
    pub(crate) p_abs: Vec<f64>,
    /// The limiter of the upwind-biased face density.
    limiter: Limiter,
    /// The faces whose density was upwind-biased at the last density
    /// refresh (a Mach number above [`UPWIND_MACH`]), and those of them
    /// whose upwind cell was limited (first order there, CMP004).
    pub upwind_faces: usize,
    /// See `upwind_faces`.
    pub limited_faces: usize,
    /// The boundaries that the all-speed form treats (stage AS3).
    edges: Vec<Edge>,
    /// The boundary faces of the outlets whose outflow was supersonic at
    /// the last [`Flow::compressible_boundaries`] (sorted): their pressure
    /// is extrapolated, so the pressure correction does not vanish there.
    open: Vec<usize>,
    /// The fixed-pressure boundaries of a transient run that are not
    /// `non_reflecting`: they reflect pressure waves (CMP007).
    reflecting: Vec<String>,
    /// The shock flux of `[compressible] flux = "hybrid"` (stage AS3b).
    pub shock: Option<Shock>,
    /// No boundary fixes the pressure (walls, and inlets with a given
    /// velocity at most), and the largest extent of the domain along an
    /// axis (m): the scale of the continuity of a closed domain
    /// ([`Summary::continuity`]).
    closed: bool,
    /// See `closed`.
    extent: f64,
    /// On several ranks (stage AS4d): a cell buffer through which values
    /// of the own cells reach the halo cells of the other ranks
    /// ([`with_halo`]); `None` on one rank.
    scratch: Option<Buf>,
    /// The iterate with the smallest residual of a pressure solve that
    /// goes on past its limit (stage AS5: a restarted BiCGStab may end a
    /// round with a larger residual); allocated at the first such solve.
    best: Option<Buf>,
    /// The device copies of the all-speed terms on one rank (GPU plan
    /// G1b).
    device: device::DeviceSync,
}

/// What the source of the total energy of one outer iteration
/// (`Flow::total_energy_source`) is made of, summed over
/// the cells (W): the terms that turn the heat balance of the temperature
/// equation into the first law of the total energy
/// Σ V (ρ (h_s + ½|u|²) − p) (stage AS4). With the continuity closed in
/// every cell,
///
/// ```text
/// source = pressure_storage + Σ wall_work − kinetic_storage
///          + Σ kinetic_flow + Σ viscous_work + enthalpy_levels .
/// ```
#[derive(Debug, Clone, Default, PartialEq)]
pub struct EnergyParts {
    /// The whole source Σ q V.
    pub source: f64,
    /// Σ |q V|: what the cells exchange between the enthalpy, the kinetic
    /// energy and pV. In a sound wave the cells that are compressed and
    /// those that expand cancel in every sum over the domain; this is the
    /// size of what cancels, the scale the closure of the first law is
    /// measured against.
    pub exchange: f64,
    /// d(pV)/dt with the absolute pressure and the weights of the time
    /// scheme (zero in a steady run).
    pub pressure_storage: f64,
    /// d(ρ V ½|u|²)/dt with the weights of the time scheme.
    pub kinetic_storage: f64,
    /// Σ_i b_i (M − M^i)(h^i − h)/Δt: what the storage of the heat
    /// balance, M dh/dt + h dM/dt, is above d(M h)/dt with the weights of
    /// the time scheme.
    pub enthalpy_levels: f64,
    /// Per boundary face: the work of the pressure on the moving face,
    /// −p Ḟ_f (into the gas; zero on a face at rest).
    pub wall_work: Vec<f64>,
    /// Per boundary face: the kinetic energy the flow carries in, −ṁ K_f.
    pub kinetic_flow: Vec<f64>,
    /// Per boundary face: the work of the viscous stress on the boundary
    /// velocity.
    pub viscous_work: Vec<f64>,
    /// A real gas (stage AS4b): d(M (h − h^ig))/dt, the storage of the
    /// departure of the enthalpy from the ideal gas with the weights of the
    /// time scheme (zero in a steady run and for an ideal gas).
    pub departure_storage: f64,
    /// Per boundary face: the departure of the enthalpy the flow carries
    /// in, −ṁ (h − h^ig)_f (empty for an ideal gas).
    pub departure_flow: Vec<f64>,
}

impl State {
    /// The parts of the last total-energy source (`None` before the first
    /// one).
    pub fn energy_parts(&self) -> Option<&EnergyParts> {
        self.parts.as_ref()
    }

    /// The state goes on with the solver of a moved mesh (a deforming
    /// mesh, stage AS4: the same cells and faces): the multigrid hierarchy
    /// and the fluxes of the last pressure matrix belong to the old one,
    /// and so does its buffer for the halo on several ranks (stage AS4d:
    /// the one of `fresh`, the state the new solver was built with, takes
    /// its place).
    pub(crate) fn moved(&mut self, fresh: &State) {
        self.multigrid = Hierarchy::None;
        self.amg = false;
        self.setup_matrix = None;
        self.flux.clear();
        self.relative = None;
        self.scratch = fresh.scratch;
        self.best = None;
        // (the device arrays belong to the solver of the old mesh)
        self.device = device::DeviceSync::default();
    }
}

/// What [`crate::simplec::Flow::total_energy_source`] returns: the source
/// of the energy equation per cell (W/m³), with the shock flux its
/// implicit coefficient per interior face (W/K), and with a real gas
/// (stage AS4b) the ratio c_p/c_p^ig per cell (with the halo) for the
/// heat capacity of the energy matrix.
pub(crate) type EnergySource = (Vec<f64>, Option<Vec<f64>>, Option<Vec<f64>>);

/// The cell density before the density refresh of a pressure correction
/// ([`crate::simplec::Flow::compressible_momentum_density`]): on the host,
/// or on the device (GPU plan G1b).
#[derive(Debug)]
pub(crate) enum DensityBefore {
    /// A host copy.
    Host(Vec<f64>),
    /// A device copy.
    Device(Buf),
}

/// The shock flux of the hybrid form (stage AS3b, D414): the dissipative
/// part of the central scheme of Kurganov & Tadmor (2000) on the faces of
/// a shock, see `Flow::compressible_shock_faces`.
#[derive(Debug, Clone, Default)]
pub struct Shock {
    /// `[compressible] blending_threshold`: the pressure switch ν of a
    /// face below which the flux is the pressure-based one, exactly.
    pub threshold: f64,
    /// κ_f ½ a_f |S_f| per interior face (m³/s) of the outer iteration.
    k: Vec<f64>,
    /// ρ_P − ρ_N per interior face at the evaluation of `k`.
    jump_rho: Vec<f64>,
    /// The blending factor κ_f per interior face.
    pub kappa: Vec<f64>,
    /// The part of the face mass flux `f.mass_flux` that is this flux
    /// (kg/s, out of the owner): not a part of the momentum of the face,
    /// so the relaxation term and the time-step term of the Rhie–Chow
    /// flux leave it out.
    flux: Vec<f64>,
    /// `flux` at the last step start (taking a step back).
    saved: Option<Vec<f64>>,
    /// A time step has started and κ has not been evaluated in it yet.
    fresh: bool,
    /// A steady run: κ is held from this outer iteration on
    /// ([`HOLD_AFTER`]).
    pub held: Option<usize>,
    /// A steady run: the lowest largest residual of the stretch that is
    /// watched (0 before the first iteration), the outer iterations since
    /// it last fell by [`HOLD_GAIN`], and κ at the start of the stretch.
    lowest: f64,
    /// See `lowest`.
    stalled: usize,
    /// See `lowest`.
    watched: Vec<f64>,
    /// The times a held κ was released in the run.
    pub releases: usize,
    /// The faces with κ > 0 at the last evaluation.
    pub faces: usize,
    /// The largest number of such faces of one evaluation in the run.
    pub faces_max: usize,
}

/// `[compressible]`: the settings of the all-speed form (step 33; read
/// with `[energy] density = "compressible"`).
#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Default,
    serde::Serialize,
    serde::Deserialize,
    schemars::JsonSchema,
)]
#[serde(default, deny_unknown_fields)]
pub struct Section {
    /// The limiter of the density gradient in the upwind-biased face
    /// density, which acts on the faces above Mach 0.9 (stage AS3):
    /// `"venkatakrishnan"` (the default), `"barth-jespersen"` or `"none"`.
    /// The share of the limited faces is reported (CMP004).
    pub limiter: Limiter,
    /// The face flux (stage AS3b, D414): `"pressure-based"` (the default)
    /// or `"hybrid"`, which adds the dissipative part of a central scheme
    /// (Kurganov & Tadmor 2000) for mass, momentum and total energy on
    /// the faces of a shock: shocks without ringing. A face is one of a
    /// shock where the pressure switch of Jameson, Schmidt & Turkel (1981)
    /// is above `blending_threshold` and the gas is compressed across it;
    /// everywhere else the flux is the pressure-based one exactly. The
    /// share of the faces it acted on is reported (CMP008, field
    /// `flux_blending`).
    pub flux: FluxForm,
    /// With `flux = "hybrid"`: the pressure switch of a cell,
    /// |Σ (p_N − p_P)/d| / Σ (p_N + p_P)/d over its faces (the second
    /// difference of the pressure over four times the pressure on a line
    /// of equal cells), at which the shock flux sets in; it acts fully at
    /// twice the value. Default 0.005. A larger value keeps the flux to
    /// stronger shocks and leaves more ringing behind them.
    pub blending_threshold: Option<f64>,
    /// How the form advances in time (relief valve plan, stage RV6):
    /// `"pressure-based"` (the default), implicit in the sound, for flow
    /// from Mach 0 to about 3; or `"explicit"`, the density-based Godunov
    /// scheme of [`crate::explicit`] for detonations and blast waves, whose
    /// step follows the sound.
    pub method: crate::explicit::Method,
    /// With `method = "explicit"`: the acoustic Courant number of the time
    /// step, Δt = `courant` · 2V/Σ_f (|u_n| + c) S_f of the worst cell, in
    /// (0, 1] (default 0.5).
    pub courant: Option<f64>,
}

/// The face flux of the all-speed form (`[compressible] flux`; stage
/// AS3b).
#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Default,
    serde::Serialize,
    serde::Deserialize,
    schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum FluxForm {
    /// The flux of the pressure-based method (Rhie–Chow interpolation,
    /// the upwind-biased face density above Mach 0.9).
    #[default]
    PressureBased,
    /// The pressure-based flux and, on the faces of a shock, the
    /// dissipative part of the central scheme.
    Hybrid,
}

/// The default of `[compressible] blending_threshold`: the pressure switch
/// at which the shock flux sets in (the flux study of stage AS3b: with
/// 0.02 a shock of Mach 1.4 keeps an overshoot of 10 % of its jump, with
/// 0.005 one of 1 %; a smooth flow resolved by ten cells or more per
/// change of the pressure by its own size stays below 0.001).
pub const BLENDING_THRESHOLD: f64 = 0.005;

/// The compression of a cell, the largest fall of the normal velocity
/// across one of its faces over the speed of sound, at which the shock
/// flux sets in; it acts fully at twice the value. With it the flux leaves
/// the kinks of a rarefaction alone, which the pressure switch sees as
/// well.
pub const COMPRESSION_THRESHOLD: f64 = 0.02;

/// The speed of the shock flux is this factor times |c − |u_n||, the
/// speed of the slowest sound wave through the face: an upwind flux for
/// that wave would take the factor 1.
pub const SHOCK_SPEED_FACTOR: f64 = 2.0;

/// The least speed of the shock flux over the speed of sound: at Mach 1
/// the slowest sound wave stands still.
pub const SHOCK_SPEED_FLOOR: f64 = 0.25;

/// The weight of the new blending factor κ in an iteration of a steady
/// run (the old one keeps the rest): without it the shock flux and the
/// position of a shock can drive each other in a cycle of two iterations.
pub const BLENDING_RELAXATION: f64 = 0.5;

/// A steady run holds κ when its largest residual has not fallen below
/// [`HOLD_GAIN`] times its lowest value for this many outer iterations
/// while the shock faces stayed where they were ([`HOLD_OVERLAP`]): the
/// run has stopped converging, and a weak shock whose pressure switch lies
/// on the ramp of the blending function is the usual cause (the shock flux
/// widens the shock, the switch falls, the flux goes, the shock steepens: a
/// cycle of some twenty iterations that no relaxation of κ ends; stage
/// AS3c). A held κ that does not help either (the residual stands still
/// for as many iterations again) is released. With 100 iterations the
/// plane nozzle of stage AS3 was held at iteration 278, in a slow stretch
/// of a run that converges (10 % in 110 iterations), and then stood still
/// at 10⁻⁶.
pub const HOLD_AFTER: usize = 200;

/// See [`HOLD_AFTER`].
pub const HOLD_GAIN: f64 = 0.9;

/// κ is held only where the shock faces have not moved while the residual
/// stood still: the overlap Σ min(κ, κ₀) / Σ max(κ, κ₀) of κ with its
/// values κ₀ at the start of that stretch must be at least this (1: the
/// same faces with the same values, 0: no face in common). A shock that is
/// still on its way (the start of a nozzle flow, where the residual stands
/// still as well: overlap 0) keeps a free κ; the faces of a shock in a
/// cycle go on and off and overlap by about a half.
pub const HOLD_OVERLAP: f64 = 0.3;

/// A boundary that the all-speed form treats (stage AS3).
#[derive(Debug, Clone)]
struct Edge {
    /// The boundary.
    name: String,
    /// Its faces, as indices of the boundary-face arrays.
    faces: std::ops::Range<usize>,
    /// What it is.
    kind: EdgeKind,
    /// `non_reflecting`: the relaxation length L (m).
    relax: Option<f64>,
    /// The boundary pressure and the outward normal velocity of the cell
    /// of each face at the start of the time step (`non_reflecting`).
    old: Vec<(f64, f64)>,
    /// `old` before the last step start (taking a step back).
    saved: Option<Vec<(f64, f64)>>,
    /// The mass flux density G (kg/(m² s)) into the domain per face of a
    /// mass-flow inlet.
    g: Vec<f64>,
    /// The Mach number of the inflow per face at the last update (total
    /// conditions): a steady run under-relaxes it ([`INFLOW_RELAXATION`]).
    /// Of a velocity inlet: the Mach number normal to the face of the
    /// given velocity and temperature.
    mach: Vec<f64>,
    /// The faces with a supersonic outflow (of a velocity inlet: with a
    /// supersonic inflow), and those with a choked inflow, at the last
    /// update.
    supersonic: usize,
    /// See `supersonic`.
    choked: usize,
    /// The vessel behind a static-pressure outlet (stage AS10b).
    plenum: Option<crate::plenum::Plenum>,
}

/// The kinds of [`Edge`].
#[derive(Debug, Clone, Copy, PartialEq)]
enum EdgeKind {
    /// A total-pressure inlet with the total temperature T₀ (K).
    TotalInlet { t0: f64 },
    /// A static-pressure inlet (only its non-reflecting form acts here).
    StaticInlet,
    /// A static-pressure outlet, or a total-pressure outlet (`total`),
    /// with the total temperature of its backflow.
    Outlet { total: bool, t0: Option<f64> },
    /// A mass-flow inlet: the mass flow is that of the case with the
    /// density of the local pressure.
    MassInlet,
    /// A velocity inlet; `fixed`: with `pressure`, the supersonic inflow
    /// that gives the whole state (stage AS3c).
    VelocityInlet { fixed: bool },
    /// The far field (stage AS10a) with the static temperature (K) of the
    /// stream; its pressure and velocity are the prescribed values of the
    /// faces.
    FarField { t: f64 },
}

/// The state of a far-field face ([`far_field`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FarFace {
    /// Pressure (Pa, absolute).
    pub p: f64,
    /// Velocity along the outward normal (m/s).
    pub un: f64,
    /// The gas of the face is that of the stream (it enters); otherwise
    /// that of the cell.
    pub enters: bool,
    /// The flow leaves the domain above the speed of sound: no wave comes
    /// back, the face takes the state of the cell.
    pub open: bool,
}

/// The state between a cell and the stream outside a far-field face (stage
/// AS10a). `cell` and `stream` are the pressure (absolute), the speed of
/// sound and the velocity along the outward normal of either side, `gamma`
/// the ratio of the specific heats.
///
/// The wave of the cell and the wave of the stream meet at the face with
/// one pressure p* and one velocity u*. Taking both as isentropic (the
/// two-rarefaction solution of the Riemann problem, Toro 2009, section
/// 9.4.1), with z = (γ − 1)/(2γ):
///
/// ```text
/// p*^z = [c_i + c_∞ − (γ − 1)/2 (u_∞ − u_i)] / (c_i/p_i^z + c_∞/p_∞^z)
/// u*   = u_i + 2/(γ − 1) c_i (1 − (p*/p_i)^z)
/// ```
///
/// For one entropy on both sides these are the Riemann invariants
/// u_i + 2c_i/(γ − 1) and u_∞ − 2c_∞/(γ − 1) of the usual far-field
/// condition; with a hot or cold gas at the face (a contact surface) they
/// keep the pressure and the velocity of the stream, which the invariants
/// of the raw speeds of sound do not.
pub fn far_field(cell: [f64; 3], stream: [f64; 3], gamma: f64) -> FarFace {
    let ([pi, ci, ui], [ps, cs, us]) = (cell, stream);
    let g = 0.5 * (gamma - 1.0);
    let z = g / gamma;
    let top = ci + cs - g * (us - ui);
    // (the two sides move apart into a vacuum: the pressure of neither)
    let ratio = (top / (ci + cs * (pi / ps).powf(z))).max(1e-3);
    let p = pi * ratio.powf(1.0 / z);
    let un = ui + ci * (1.0 - ratio) / g;
    if un >= 0.0 {
        // the tail or head of the wave that runs into the domain from the
        // cell has left it when the gas leaves above the speed of sound
        if ui >= ci {
            return FarFace {
                p: pi,
                un: ui,
                enters: false,
                open: true,
            };
        }
        FarFace {
            p,
            un,
            enters: false,
            open: false,
        }
    } else {
        let (p, un) = if us <= -cs { (ps, us) } else { (p, un) };
        FarFace {
            p,
            un,
            enters: true,
            open: false,
        }
    }
}

/// The limiter of the density gradient in the upwind-biased face density
/// (`[compressible] limiter`; stage AS3).
#[derive(
    Debug,
    Clone,
    Copy,
    PartialEq,
    Eq,
    Default,
    serde::Serialize,
    serde::Deserialize,
    schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Limiter {
    /// Venkatakrishnan's function with the domain scale of Wang (2000),
    /// ε = [`LIMITER_K`] (ρ_max − ρ_min): smooth, second order away from
    /// shocks.
    #[default]
    Venkatakrishnan,
    /// Barth–Jespersen: strictly inside the bounds of the neighbours, not
    /// differentiable (a steady residual can stall).
    BarthJespersen,
    /// No limiter: the unlimited linear reconstruction (wiggles at
    /// shocks; for smooth supersonic flow and for studies).
    None,
}

/// The Mach number of a face, |ṁ|/(ρ |S| c), above which its density is
/// upwind-biased: the share 1 − ([`UPWIND_MACH`]/M)² of the second-order
/// upwind value, the retarded density of the transonic potential methods
/// (Hafez, South & Murman 1979) with a limited linear reconstruction in
/// place of the first-order value. Below it the face density is the
/// interpolated one of stage 7c, bit for bit.
pub const UPWIND_MACH: f64 = 0.9;

/// K′ of the Venkatakrishnan limiter of the density with the domain scale
/// (Wang 2000): ε = K′ (ρ_max − ρ_min).
pub const LIMITER_K: f64 = 0.05;

/// The under-relaxation of the Mach number of an inflow with total
/// conditions between the outer iterations of a steady run: the first
/// iterations from a fluid at rest predict mass fluxes far above the
/// choked one, and the unrelaxed static pressure of the boundary would
/// jump to the sonic value at once. A time step takes the Mach number of
/// its mass flux unrelaxed; the converged values are the same.
pub const INFLOW_RELAXATION: f64 = 0.2;

/// σ of the relaxation K = σ c (1 − M²)/L of a non-reflecting boundary
/// (Rudy & Strikwerda 1980; Poinsot & Lele 1992).
pub const NON_REFLECTING_SIGMA: f64 = 0.25;

/// The Mach number M ≤ 1 at which a gas of the total state (p₀, T₀)
/// carries the mass flux density `g` (kg/(m² s)) through a face,
///
/// ```text
/// g = p₀ √(γ/(R T₀)) M (1 + ½(γ − 1) M²)^(−(γ + 1)/(2(γ − 1))) ,
/// ```
///
/// with `r` = R/M of the gas. The flux has its largest value at M = 1: a
/// larger `g` gives M = 1 and `true` (a choked inflow). The function is
/// concave and rising on [0, 1], so Newton's method from below (M = the
/// low-Mach value) converges from the left without a safeguard.
pub fn inflow_mach(g: f64, p0: f64, t0: f64, gamma: f64, r: f64) -> (f64, bool) {
    let q = g / (p0 * (gamma / (r * t0)).sqrt());
    if q.is_nan() || q <= 0.0 || gamma <= 1.0 {
        return (0.0, false);
    }
    let a = 0.5 * (gamma - 1.0);
    let b = (gamma + 1.0) / (2.0 * (gamma - 1.0));
    if q >= (1.0 + a).powf(-b) {
        return (1.0, true);
    }
    let mut m = q;
    for _ in 0..60 {
        let x = 1.0 + a * m * m;
        let slope = (1.0 - m * m) * x.powf(-b - 1.0);
        if slope <= 0.0 {
            break;
        }
        let step = (m * x.powf(-b) - q) / slope;
        m -= step;
        if step.abs() <= 1e-15 * m {
            break;
        }
    }
    (m.clamp(0.0, 1.0), false)
}

/// The departure of the enthalpy of a real gas from the ideal gas (stage
/// AS4b), for the total-energy source.
#[derive(Debug, Clone)]
pub(crate) struct Departure {
    /// h − h^ig per cell, with the halo (J/kg).
    cell: Vec<f64>,
    /// Per face: the interpolated value of an interior face, the value of
    /// the state of a boundary face.
    face: Vec<f64>,
    /// c_p/c_p^ig per cell, with the halo.
    capacity: Vec<f64>,
}

/// The departure of the enthalpy of `gas` with the ideal-gas heat capacity
/// `cp` on the faces and cells of `d`, at the pressures (relative to
/// `p_op`; cells with the halo, boundary faces) and temperatures `x`.
fn departure(
    gas: foehncraft_kernels::cubic::Gas,
    cp: &crate::materials::Curve,
    d: &Discretisation,
    p_op: f64,
    (p, pb): (&[f64], &[f64]),
    (t, tb): (&[f64], &[f64]),
) -> Result<Departure> {
    let n = p.len().min(t.len());
    let (mut cell, mut capacity) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for c in 0..n {
        let pa = p_op + p[c];
        let Some(s) = gas.gas_state(pa, t[c]) else {
            return Err(no_state(Some(gas), pa, t[c], &format!("cell {c}")));
        };
        cell.push(s.h_dep);
        let ig = cp.at(t[c]);
        capacity.push(s.cp(ig) / ig);
    }
    let (ni, nf) = (d.n_interior, d.n_faces);
    let mut face = Vec::with_capacity(nf);
    for f in 0..nf {
        if f < ni {
            let (o, nb) = (d.owner[f] as usize, d.neighbour[f] as usize);
            let w = d.weight[f];
            face.push(w * cell[o] + (1.0 - w) * cell[nb]);
        } else {
            let fb = f - ni;
            let pa = p_op + pb[fb];
            let Some(s) = gas.gas_state(pa, tb[fb]) else {
                return Err(no_state(
                    Some(gas),
                    pa,
                    tb[fb],
                    &format!("boundary face {fb}"),
                ));
            };
            face.push(s.h_dep);
        }
    }
    Ok(Departure {
        cell,
        face,
        capacity,
    })
}

/// The departure of the enthalpy of `gas` per own cell at the old time
/// levels with a weight `b` that is not zero (the pressures `lp` relative
/// to `p_op`, the temperatures `lt`).
fn departure_levels(
    gas: foehncraft_kernels::cubic::Gas,
    p_op: f64,
    lp: &[Vec<f64>; 2],
    lt: &[Vec<f64>; 2],
    b: &[f64; 2],
    nc: usize,
) -> Result<[Vec<f64>; 2]> {
    let mut out = [Vec::new(), Vec::new()];
    for i in 0..2 {
        if b[i] == 0.0 {
            continue;
        }
        let mut v = Vec::with_capacity(nc);
        for c in 0..nc {
            let pa = p_op + lp[i][c];
            let Some(s) = gas.gas_state(pa, lt[i][c]) else {
                return Err(no_state(
                    Some(gas),
                    pa,
                    lt[i][c],
                    &format!("cell {c} at the time level n − {i}"),
                ));
            };
            v.push(s.h_dep);
        }
        out[i] = v;
    }
    Ok(out)
}

/// CMP009 (stage AS4b): the cubic equation of state `gas` has no gas state
/// at the absolute pressure `p` and the temperature `t` of `place`.
fn no_state(
    gas: Option<foehncraft_kernels::cubic::Gas>,
    p: f64,
    t: f64,
    place: &str,
) -> anyhow::Error {
    let (name, tc, pc) = gas.map_or(("cubic", f64::NAN, f64::NAN), |g| {
        (g.equation.name(), g.tc, g.pc)
    });
    // the liquid root is the stable one: the gas condenses
    let why = if gas.and_then(|g| g.state(p, t)).is_some_and(|s| s.liquid) {
        "the liquid is the stable phase of the equation there: the gas would condense, which \
         the all-speed form does not model"
    } else {
        "the gas would condense there, or the run has left the range of the equation"
    };
    diag::err(
        Diagnostic::new(
            diag::CMP_REAL_STATE,
            format!(
                "the {name} equation of state has no gas state at p = {p:.6e} Pa and T = {t:.6e} \
                 K ({place}; critical point T_c = {tc} K, p_c = {pc:.6e} Pa): {why}; try a \
                 smaller time step, a start field closer to the boundary values, or states \
                 further from the two-phase region"
            ),
        )
        .key("fluid.density"),
    )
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

/// A pressure solve of the all-speed form takes at most this many times
/// `[solver.pressure] max_iter` iterations in all: one that stops at the
/// limit goes on from its iterate (stage AS5; the supersonic part of a
/// plane nozzle needed up to 274 iterations, the default limit is 100).
pub const SOLVE_ROUNDS: usize = 10;

/// The budget of the trial of the Jacobi preconditioner at a rebuild
/// point before the multigrid has been measured (stage AS5): a storage
/// term that nearly rules the matrix needs fewer, a supersonic flow about
/// as many as there are cells along it.
const TRIAL_ITERATIONS: usize = 20;

/// The cost of an iteration with the multigrid preconditioner counted in
/// iterations with the Jacobi one (stage AS5): one V-cycle smooths twice
/// on each level and moves the residual down and the correction up, about
/// four products with the matrix of the level against one. A trial of the
/// Jacobi preconditioner that converges within this many times the
/// iterations of the multigrid is the cheaper choice.
const MULTIGRID_COST: f64 = 4.0;

/// A round of `max_iter` iterations of the multigrid that leaves more than
/// this fraction of the residual has stalled (stage AS5): on cells several
/// hundred times longer than high the hierarchy of the symmetric part
/// does not carry the non-symmetric solve (section 9.2 of the step page).
const STALL: f64 = 0.5;

/// The multigrid of the pressure matrix of the all-speed form until the
/// next rebuild point (stage AS5; a restart file holds it as
/// `all_speed_multigrid`, see [`Hierarchy::code`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum Hierarchy {
    /// Not set up since the last rebuild point (or the storage term
    /// ruled the matrix).
    #[default]
    None,
    /// Set up: the solves take it.
    Ready,
    /// The setup failed: Jacobi until the next rebuild point.
    Failed,
    /// The trial of the Jacobi preconditioner converged within its
    /// budget: Jacobi until the next rebuild point.
    Cheaper,
    /// A round of the multigrid stalled: Jacobi until the next rebuild
    /// point.
    Stalled,
}

impl Hierarchy {
    /// The number of a restart file: −1 none, 0 failed, 1 set up (the
    /// numbers of stage AS4c), 2 Jacobi cheaper, 3 stalled.
    pub(crate) fn code(self) -> i64 {
        match self {
            Hierarchy::None => -1,
            Hierarchy::Failed => 0,
            Hierarchy::Ready => 1,
            Hierarchy::Cheaper => 2,
            Hierarchy::Stalled => 3,
        }
    }

    /// The state of the number `code` of a restart file.
    pub(crate) fn of_code(code: i64) -> Self {
        match code {
            0 => Hierarchy::Failed,
            1 => Hierarchy::Ready,
            2 => Hierarchy::Cheaper,
            3 => Hierarchy::Stalled,
            _ => Hierarchy::None,
        }
    }

    /// Jacobi takes the solves until the next rebuild point.
    fn jacobi(self) -> bool {
        matches!(
            self,
            Hierarchy::Failed | Hierarchy::Cheaper | Hierarchy::Stalled
        )
    }
}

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
        } else if !case.regions.is_empty() {
            Some((
                "regions (conjugate heat transfer, porous media, several fluids) yet",
                "regions",
            ))
        } else if case
            .species
            .as_ref()
            .is_some_and(|s| s.properties != crate::species::PropertyModel::Mixture)
        {
            // (stage AS7: γ, c_p and the enthalpy follow the composition)
            Some((
                "[species] properties = \"fluid\": the ratio of the specific heats and the \
                 enthalpy of the gas follow its composition; use properties = \"mixture\"",
                "species.properties",
            ))
        } else if case.species.is_some() && !e.mixture_enthalpy {
            Some((
                "[energy] mixture_enthalpy = false: the total energy of a mixture is that of \
                 h_s(T, Y); remove the key",
                "energy.mixture_enthalpy",
            ))
        } else if crate::spray::parcels(case) {
            Some(("sprays yet (a later stage)", "spray"))
        } else if case
            .fog
            .as_ref()
            .is_some_and(|f| f.handover_radius.is_some())
        {
            // the fog itself runs in the all-speed form (fog track C10)
            Some((
                "the handover of fog droplets to parcels ([fog] handover_radius) yet: the \
                 parcels do not run in the all-speed form",
                "fog.handover_radius",
            ))
        } else if !case.vof.is_empty() || !case.two_fluid.is_empty() {
            Some((
                "the volume of fluid or the two-fluid model (they stay on the incompressible form)",
                "vof",
            ))
        } else if !case.immersed.is_empty() {
            Some(("immersed bodies yet", "immersed"))
        } else if case.radiation.is_some() || case.circuits.is_some() {
            Some(("radiation or circuits yet", "radiation"))
        } else if e.acceleration.is_some() || e.cycle.is_some() || e.frozen_flow.is_some() {
            Some((
                "[energy.acceleration], [energy.cycle] or [energy.frozen_flow]",
                "energy",
            ))
        } else {
            None
        };
    if let Some((w, key)) = what {
        return refuse(w, key);
    }
    // the density must follow the pressure: an ideal gas, or a real gas
    // with a cubic equation of state (stage AS4b)
    let (curve, owner) = crate::density::fluid_curve(case)?;
    if curve.ideal_gas().is_none() && curve.cubic().is_none() {
        return Err(diag::err(
            Diagnostic::new(
                diag::CMP_NO_PRESSURE,
                format!(
                    "[energy] density = \"compressible\" needs a density that follows the \
                     pressure, but the density of {owner} does not: give the fluid the form \
                     `{{ form = \"ideal-gas\" }}` with a `molar_mass`, or for a real gas \
                     `{{ form = \"peng-robinson\" }}` or `{{ form = \"soave-redlich-kwong\" }}` \
                     with `critical_temperature`, `critical_pressure` and `acentric_factor`, or \
                     for a liquid `{{ form = \"compressible-liquid\" }}` with `density` and \
                     `sound_speed`"
                ),
            )
            .key("fluid.density"),
        ));
    }
    // a species mixture is an ideal gas (stage AS7): mixtures of a real
    // gas need mixing rules of the cubic equations, a later stage
    if curve.cubic().is_some() && case.species.is_some() {
        return refuse(
            "[species] with a cubic equation of state yet: a mixture is an ideal gas (the \
             mixing rules of the cubic equations come with a later stage)",
            "species",
        );
    }
    if curve.stiffness() > 0.0 && case.species.is_some() {
        return refuse(
            "[species] with a compressible liquid: a mixture is an ideal gas",
            "species",
        );
    }
    // the boundaries (stage AS3)
    for (name, bc) in &case.boundary {
        if matches!(bc, crate::bc::BoundaryCondition::TotalPressureInlet { .. }) {
            if bc.total_temperature().is_none() {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::CMP_TOTAL_TEMPERATURE,
                        format!(
                            "[boundary.{name}] is a total-pressure inlet: with [energy] density = \
                             \"compressible\" it needs `total_temperature` (K), the total \
                             temperature of the gas that enters; the static pressure and \
                             temperature of its faces follow from the isentropic relations"
                        ),
                    )
                    .key(format!("boundary.{name}.total_temperature")),
                ));
            }
            crate::need!(
                case.boundary_energy
                    .get(name)
                    .is_none_or(|t| t.temperature.is_none()),
                CASE_INCONSISTENT,
                "[boundary.{name}] has `total_temperature`: remove `[boundary.{name}.energy] \
                 temperature` (the static temperature of the inlet follows from the total one)"
            );
        }
        if bc.is_far_field() {
            if curve.cubic().is_some() {
                return refuse(
                    "a far-field boundary with a cubic equation of state yet (its waves are those \
                     of an ideal gas)",
                    &format!("boundary.{name}.type"),
                );
            }
            crate::need!(
                case.turbulence.is_laminar() || crate::turbulence::inlet::has_backflow_values(bc),
                CASE_INCONSISTENT,
                "[boundary.{name}] is a far field: with [turbulence] it needs the turbulence of \
                 the gas that enters (`turbulence_intensity` with `viscosity_ratio` or \
                 `turbulence_length_scale`, or `k` with `omega` or `epsilon`)"
            );
            crate::need!(
                case.species.is_none() || case.boundary_species.contains_key(name),
                CASE_INCONSISTENT,
                "[boundary.{name}] is a far field: with [species] it needs the composition of the \
                 gas that enters ([boundary.{name}.species])"
            );
            crate::need!(
                case.boundary_energy
                    .get(name)
                    .is_none_or(|t| t.temperature.is_none()),
                CASE_INCONSISTENT,
                "[boundary.{name}] is a far field with its own `temperature`: remove \
                 `[boundary.{name}.energy] temperature`"
            );
        }
        if let Some(v) = bc.plenum() {
            let key = format!("boundary.{name}.plenum");
            if case.time.is_none() {
                return refuse(
                    "a `plenum` in a steady run: the vessel fills and empties in time; remove the \
                     key or add [time]",
                    &key,
                );
            }
            if curve.cubic().is_some() || curve.stiffness() > 0.0 || case.species.is_some() {
                return refuse(
                    "a `plenum` with a real gas, a liquid or [species] yet: the vessel holds one \
                     ideal gas",
                    &key,
                );
            }
            crate::need!(
                bc.non_reflecting().is_none() && bc.total_temperature().is_none(),
                CASE_INCONSISTENT,
                "[boundary.{name}] has a `plenum`: remove `non_reflecting` and `total_temperature` \
                 (the vessel gives the pressure and the temperature of what flows back)"
            );
            let positive = |x: Option<f64>| x.is_none_or(|x| x > 0.0 && x.is_finite());
            crate::need!(
                [
                    Some(v.volume),
                    Some(v.temperature),
                    v.discharge_area,
                    v.discharge_pressure
                ]
                .into_iter()
                .all(positive),
                CASE_RANGE,
                "[boundary.{name}] plenum: volume, temperature, discharge_area and \
                 discharge_pressure must be > 0"
            );
            crate::need!(
                v.discharge_area.is_some() == v.discharge_pressure.is_some(),
                CASE_INCONSISTENT,
                "[boundary.{name}] plenum: a nozzle needs both discharge_area and \
                 discharge_pressure"
            );
        }
        if bc.non_reflecting().is_some() && case.time.is_none() {
            return refuse(
                "`non_reflecting` in a steady run: the characteristic form is that of a time \
                 step; remove the key or add [time]",
                &format!("boundary.{name}.non_reflecting"),
            );
        }
    }
    Ok(())
}

/// What the hand-over between two epoch meshes of a motion bundle does not
/// carry of the all-speed form, when `case` has it: a gas whose energy is
/// not a function of the temperature alone, and the explicit method.
pub fn not_carried(case: &FlowCase) -> Option<&'static str> {
    if crate::explicit::wanted(case) {
        Some("the explicit method of the all-speed form ([compressible])")
    } else if case.species.is_some() {
        Some("the all-speed form with species ([species])")
    } else if crate::density::fluid_curve(case).is_ok_and(|(c, _)| c.cubic().is_some()) {
        Some("a real gas in the all-speed form (a cubic equation of state)")
    } else {
        None
    }
}

/// The checks of the keys of the all-speed form that hold for every case:
/// their ranges, and that they are not given without the form (they would
/// be ignored without a word).
pub fn validate_keys(case: &FlowCase) -> Result<()> {
    let on = wanted(case);
    crate::need!(
        on || case.compressible.is_none(),
        CASE_INCONSISTENT,
        "[compressible] belongs to the all-speed form: add [energy] density = \"compressible\" \
         or remove the table"
    );
    crate::need!(
        on || case.time.is_none_or(|t| t.max_acoustic_cfl.is_none()),
        CASE_INCONSISTENT,
        "[time] max_acoustic_cfl belongs to the all-speed form: add [energy] density = \
         \"compressible\" or remove the key"
    );
    if let Some(t) = case.time
        && let Some(c) = t.max_acoustic_cfl
    {
        crate::need!(c > 0.0, CASE_RANGE, "[time] max_acoustic_cfl must be > 0");
        crate::need!(
            t.adaptive,
            CASE_INCONSISTENT,
            "[time] max_acoustic_cfl limits the adaptive time step: add adaptive = true or \
             remove the key"
        );
    }
    crate::need!(
        crate::explicit::wanted(case) || case.compressible.is_none_or(|c| c.courant.is_none()),
        CASE_INCONSISTENT,
        "[compressible] courant is read with method = \"explicit\""
    );
    crate::explicit::validate(case)?;
    if let Some(c) = case.compressible
        && let Some(t) = c.blending_threshold
    {
        crate::need!(
            c.flux == FluxForm::Hybrid,
            CASE_INCONSISTENT,
            "[compressible] blending_threshold is read with flux = \"hybrid\""
        );
        crate::need!(
            t > 0.0 && t.is_finite(),
            CASE_RANGE,
            "[compressible] blending_threshold must be > 0"
        );
    }
    if let Some(a) = case.analytic
        && let crate::analytic::Analytic::ShockTube {
            left_pressure,
            left_temperature,
            right_pressure,
            right_temperature,
            gas_constant,
            heat_capacity_ratio,
            right_gas_constant,
            right_heat_capacity_ratio,
            ..
        } = a
    {
        crate::need!(
            on,
            CASE_INCONSISTENT,
            "[analytic] type = \"shock-tube\" belongs to the all-speed form: add [energy] \
             density = \"compressible\""
        );
        for (key, v) in [
            ("left_pressure", left_pressure),
            ("left_temperature", left_temperature),
            ("right_pressure", right_pressure),
            ("right_temperature", right_temperature),
            ("gas_constant", gas_constant),
            (
                "right_gas_constant",
                right_gas_constant.unwrap_or(gas_constant),
            ),
        ] {
            crate::need!(
                v > 0.0 && v.is_finite(),
                CASE_RANGE,
                "[analytic] {key} must be > 0"
            );
        }
        for (key, g) in [
            ("heat_capacity_ratio", heat_capacity_ratio),
            (
                "right_heat_capacity_ratio",
                right_heat_capacity_ratio.unwrap_or(heat_capacity_ratio),
            ),
        ] {
            crate::need!(
                g > 1.0 && g.is_finite(),
                CASE_RANGE,
                "[analytic] {key} must be > 1"
            );
        }
        crate::need!(
            a.star_velocity().is_some(),
            CASE_RANGE,
            "[analytic] type = \"shock-tube\": the two states move apart so fast that a vacuum \
             opens between them; the solution holds for u_R − u_L < 2 (a_L + a_R)/(γ − 1)"
        );
    }
    for (name, bc) in &case.boundary {
        if let crate::bc::BoundaryCondition::FarField { temperature, .. } = bc {
            crate::need!(
                *temperature > 0.0 && temperature.is_finite(),
                CASE_RANGE,
                "[boundary.{name}] temperature must be > 0 (K)"
            );
        }
        let given = if bc.is_far_field() {
            Some("type = \"far-field\"")
        } else if bc.total_temperature().is_some() {
            Some("total_temperature")
        } else if bc.is_supersonic_inlet() {
            // the static pressure of a supersonic inflow (stage AS3c)
            Some("pressure (of a velocity inlet: a supersonic inflow)")
        } else if bc.non_reflecting().is_some() {
            Some("non_reflecting")
        } else if bc.plenum().is_some() {
            Some("plenum")
        } else if bc.has_relaxation_length() {
            Some("relaxation_length")
        } else {
            None
        };
        if let Some(key) = given {
            crate::need!(
                on,
                CASE_INCONSISTENT,
                "[boundary.{name}] {key} belongs to the all-speed form: add [energy] density = \
                 \"compressible\" or remove the key"
            );
        }
        if let Some(t0) = bc.total_temperature() {
            crate::need!(
                t0 > 0.0 && t0.is_finite(),
                CASE_RANGE,
                "[boundary.{name}] total_temperature must be > 0 (K)"
            );
        }
        if bc.has_relaxation_length() {
            crate::need!(
                bc.non_reflecting().is_some(),
                CASE_INCONSISTENT,
                "[boundary.{name}] relaxation_length is read with non_reflecting = true"
            );
            crate::need!(
                bc.non_reflecting()
                    .flatten()
                    .is_some_and(|l| l > 0.0 && l.is_finite()),
                CASE_RANGE,
                "[boundary.{name}] relaxation_length must be > 0 (m)"
            );
        }
    }
    Ok(())
}

/// Attaches the all-speed form to the flow, whose variable density is set
/// up (nothing without `density = "compressible"`).
pub fn attach(fl: &mut Flow, case: &FlowCase, mesh: &foehncraft_mesh::Mesh) -> Result<()> {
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
    let closed = fl.reference_cell.is_some() || fl.reference_rank.is_some();
    if fl.transient {
        fl.reference_cell = None;
        fl.reference_rank = None;
        // (nor has a region behind closed valves, engine stage EN2)
        fl.part_references.clear();
    }
    let enthalpy = crate::energy::Enthalpy::of(d.specific_heat());
    // the boundaries of stage AS3
    let disc = &fl.disc;
    let (ni, nf) = (disc.n_interior, disc.n_faces);
    let x = &disc.face_centroid;
    // (of the whole domain: on several ranks the extremes of all, stage
    // AS4d)
    let comm = fl.dev.comm();
    let mut extent: f64 = 0.0;
    for v in [&x.x, &x.y, &x.z] {
        let (mut lo, mut hi) = v[..nf]
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &a| {
                (lo.min(a), hi.max(a))
            });
        if let Some(comm) = &comm {
            lo = comm.min(lo);
            hi = comm.max(hi);
        }
        extent = extent.max(hi - lo);
    }
    let rho_of = crate::bc::Density::from(&fl.phys);
    let mut edges = Vec::new();
    let mut reflecting = Vec::new();
    for p in &mesh.boundaries {
        use crate::bc::BoundaryCondition as B;
        let Some(bc) = case.boundary.get(&p.name) else {
            continue;
        };
        if p.start < ni || p.start + p.len > nf {
            continue;
        }
        let kind = match bc {
            B::TotalPressureInlet {
                total_temperature: Some(t0),
                ..
            } => EdgeKind::TotalInlet { t0: *t0 },
            B::StaticPressureInlet { .. } => EdgeKind::StaticInlet,
            B::StaticPressureOutlet {
                total_temperature, ..
            } => EdgeKind::Outlet {
                total: false,
                t0: *total_temperature,
            },
            B::TotalPressureOutlet {
                total_temperature, ..
            } => EdgeKind::Outlet {
                total: true,
                t0: *total_temperature,
            },
            B::FarField { temperature, .. } => EdgeKind::FarField { t: *temperature },
            B::MassFlowInlet { .. } => EdgeKind::MassInlet,
            B::VelocityInlet { pressure, .. } => EdgeKind::VelocityInlet {
                fixed: pressure.is_some(),
            },
            _ => continue,
        };
        let relax = bc.non_reflecting().map(|l| l.unwrap_or(extent));
        let fixes_pressure = !matches!(
            kind,
            EdgeKind::MassInlet | EdgeKind::VelocityInlet { .. } | EdgeKind::FarField { .. }
        );
        if fl.transient && relax.is_none() && fixes_pressure && bc.plenum().is_none() {
            reflecting.push(p.name.clone());
        }
        if kind == EdgeKind::StaticInlet && relax.is_none() {
            continue;
        }
        let faces = p.start - ni..p.start + p.len - ni;
        // the vessel behind the outlet (stage AS10b), at the pressure of
        // the outlet and with the gas of the case at its temperature
        let plenum = match (bc, bc.plenum()) {
            (B::StaticPressureOutlet { pressure, .. }, Some(v)) => {
                let p0 = crate::expr::value(
                    pressure,
                    &case.env()?,
                    crate::expr::Vars::NONE,
                    &format!("boundary.{}.pressure", p.name),
                )?
                .constant()
                .unwrap_or(0.0);
                let r = d.gas_constant().unwrap_or(f64::NAN);
                let gamma = d.gamma(v.temperature);
                Some(crate::plenum::Plenum::new(v, p_op + p0, gamma, r))
            }
            _ => None,
        };
        // the mass flux density of a mass-flow inlet: its start velocity
        // was set with the density `rho_of`
        let g = match kind {
            EdgeKind::MassInlet => faces
                .clone()
                .map(|fb| inlet_flux(disc, &fl.bc.ub, fb, rho_of.at(ni + fb)))
                .collect(),
            _ => Vec::new(),
        };
        edges.push(Edge {
            name: p.name.clone(),
            mach: vec![0.0; faces.len()],
            faces,
            kind,
            relax,
            old: Vec::new(),
            saved: None,
            g,
            supersonic: 0,
            choked: 0,
            plenum,
        });
    }
    let section = case.compressible.unwrap_or_default();
    let shock = (section.flux == FluxForm::Hybrid).then(|| Shock {
        threshold: section.blending_threshold.unwrap_or(BLENDING_THRESHOLD),
        ..Default::default()
    });
    let scratch = match comm {
        Some(_) => Some(fl.dev.alloc(fl.disc.n_cells)?),
        None => None,
    };
    fl.compressible = Some(Box::new(State {
        scratch,
        p_op,
        pressure_range: (p_op, p_op),
        enthalpy: Some(enthalpy),
        limiter: section.limiter,
        edges,
        reflecting,
        shock,
        closed,
        extent,
        ..Default::default()
    }));
    Ok(())
}

/// The fluxes `m` relative to the moving faces of `grid`, ṁ − ρ_f Ḟ_f with
/// the face densities `rho_face` (`None` on a mesh at rest, and before the
/// volume rates of a step are set).
fn relative_flux(
    grid: Option<&crate::motion::Grid>,
    m: &[f64],
    rho_face: &[f64],
) -> Option<Vec<f64>> {
    let rate = &grid?.rate;
    if rate.len() != m.len() || rho_face.len() < m.len() {
        return None;
    }
    Some(
        m.iter()
            .zip(rate)
            .zip(rho_face)
            .map(|((m, r), rho)| m - rho * r)
            .collect(),
    )
}

/// The mass flux density −ρ u_b·n̂ (kg/(m² s), into the domain) of boundary
/// face `fb` with the boundary velocity `ub` and the density `rho`.
pub(crate) fn inlet_flux(disc: &Discretisation, ub: &[Vec<f64>; 3], fb: usize, rho: f64) -> f64 {
    let f = disc.n_interior + fb;
    let s = [
        disc.face_area.x[f],
        disc.face_area.y[f],
        disc.face_area.z[f],
    ];
    let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
    -rho * (ub[0][fb] * s[0] + ub[1][fb] * s[1] + ub[2][fb] * s[2]) / area
}

/// The limited linear reconstruction of a cell field (stage AS3): the
/// Green–Gauss gradient of `cell` (with the halo) from the face values
/// `face` (interpolated on the interior faces, the boundary values on the
/// others) per own cell, and the limiter φ of each own cell, with which
/// the reconstruction at its face centroids stays inside the bounds of its
/// face neighbours: Venkatakrishnan's function with the domain scale
/// ε = [`LIMITER_K`] (max − min) of Wang (2000), Barth–Jespersen, or 1.
///
/// Every sum of a cell runs over its faces in their order in the mesh, and
/// the domain scale is that of all ranks (`comm`, collective), so that a
/// rank finds the bits of the run on one rank (stage AS4d). A periodic
/// face belongs to its owner alone.
fn reconstruction(
    d: &Discretisation,
    cell: &[f64],
    face: &[f64],
    limiter: Limiter,
    comm: Option<&foehncraft_mesh::decompose::SharedComm>,
) -> (Vec<[f64; 3]>, Vec<f64>) {
    let (nc, ni) = (d.n_cells, d.n_interior);
    let mut grad = vec![[0.0; 3]; nc];
    let mut lo = cell[..nc].to_vec();
    let mut hi = cell[..nc].to_vec();
    for c in 0..nc {
        let (a, b) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
        for &entry in &d.cell_faces[a..b] {
            let (f, is_nb) = unpack_face(entry);
            let vf = face[f];
            let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
            for i in 0..3 {
                if is_nb {
                    grad[c][i] -= vf * s[i];
                } else {
                    grad[c][i] += vf * s[i];
                }
            }
            let other = if f >= ni {
                vf
            } else if is_nb {
                cell[d.owner[f] as usize]
            } else {
                cell[d.neighbour[f] as usize]
            };
            lo[c] = lo[c].min(other);
            hi[c] = hi[c].max(other);
        }
    }
    for (g, v) in grad.iter_mut().zip(&d.cell_volume) {
        for x in g.iter_mut() {
            *x /= v;
        }
    }
    let mut phi = vec![1.0_f64; nc];
    if limiter == Limiter::None {
        return (grad, phi);
    }
    let (mut all_lo, mut all_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &r in &cell[..nc] {
        all_lo = all_lo.min(r);
        all_hi = all_hi.max(r);
    }
    if let Some(comm) = comm {
        all_lo = comm.min(all_lo);
        all_hi = comm.max(all_hi);
    }
    let eps2 = (LIMITER_K * (all_hi - all_lo)).powi(2);
    for c in 0..nc {
        let (a, b) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
        for &entry in &d.cell_faces[a..b] {
            let (f, _) = unpack_face(entry);
            let dminus = slope(d, &grad, c, f);
            if dminus == 0.0 {
                continue;
            }
            let dplus = if dminus > 0.0 {
                hi[c] - cell[c]
            } else {
                lo[c] - cell[c]
            };
            let psi = match limiter {
                Limiter::Venkatakrishnan => foehncraft_kernels::fv::venkat_psi(dplus, dminus, eps2),
                _ => foehncraft_kernels::fv::barth_jespersen_psi(dplus, dminus),
            };
            phi[c] = phi[c].min(psi);
        }
    }
    (grad, phi)
}

/// The values `own` of the own cells with those of the halo cells behind
/// them, which their ranks send (stage AS4d): through the cell buffer
/// `scratch` of a rank. On one rank (`None`) `own` as it is. Collective on
/// ranks.
fn with_halo(
    dev: &mut dyn crate::device::FlowDevice,
    scratch: Option<Buf>,
    own: Vec<f64>,
) -> Result<Vec<f64>> {
    match scratch {
        Some(b) => {
            dev.upload(b, &own)?;
            dev.download_with_halo(b)
        }
        None => Ok(own),
    }
}

/// [`reconstruction`] with the gradients and the limiters of the halo
/// cells: every rank computes those of its own cells and sends them
/// (stage AS4d), so a face between two ranks takes the reconstruction of
/// its upwind cell on either side. Collective on ranks.
fn reconstruction_with_halo(
    dev: &mut dyn crate::device::FlowDevice,
    scratch: Option<Buf>,
    d: &Discretisation,
    cell: &[f64],
    face: &[f64],
    limiter: Limiter,
) -> Result<(Vec<[f64; 3]>, Vec<f64>)> {
    let comm = dev.comm();
    let (grad, phi) = reconstruction(d, cell, face, limiter, comm.as_ref());
    if scratch.is_none() {
        return Ok((grad, phi));
    }
    let mut parts = Vec::with_capacity(3);
    for i in 0..3 {
        parts.push(with_halo(
            dev,
            scratch,
            grad.iter().map(|g| g[i]).collect(),
        )?);
    }
    let phi = with_halo(dev, scratch, phi)?;
    let grad = (0..parts[0].len())
        .map(|c| [parts[0][c], parts[1][c], parts[2][c]])
        .collect();
    Ok((grad, phi))
}

/// Adds to `q` of every own cell the parts of its faces, `out[f]` for the
/// owner of face `f` and `into[f]` for its neighbour, in the order of the
/// faces of the cell in the mesh: the bits of a sum then do not depend on
/// the number of ranks (stage AS4d). A periodic face belongs to its owner
/// alone.
pub(crate) fn add_by_cell(d: &Discretisation, q: &mut [f64], out: &[f64], into: &[f64]) {
    for (c, q) in q.iter_mut().enumerate().take(d.n_cells) {
        let (a, b) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
        for &entry in &d.cell_faces[a..b] {
            let (f, is_nb) = unpack_face(entry);
            *q += if is_nb { into[f] } else { out[f] };
        }
    }
}

/// ∇φ_c·(x_f − x_c): the change of a reconstruction with the gradients
/// `grad` from the centroid of cell `c` to that of face `f`.
fn slope(d: &Discretisation, grad: &[[f64; 3]], c: usize, f: usize) -> f64 {
    let (xc, xf) = (&d.cell_centroid, &d.face_centroid);
    grad[c][0] * (xf.x[f] - xc.x[c])
        + grad[c][1] * (xf.y[f] - xc.y[c])
        + grad[c][2] * (xf.z[f] - xc.z[c])
}

impl Flow {
    /// The hint of a run that fails after pressure solves of the all-speed
    /// form which had not converged at their cap; empty without them.
    pub(crate) fn unfinished_solves(&self) -> String {
        let limit = self.settings.pressure.max_iter;
        let stopped = self
            .compressible
            .as_deref()
            .map_or(0, |st| st.solves_at_limit);
        if stopped > 0 {
            format!(
                ". {stopped} pressure solve{} of the run had not converged after {} \
                 iterations ({SOLVE_ROUNDS} times [solver.pressure] max_iter = {limit}): \
                 where the flow is supersonic a solve needs about as many iterations as \
                 there are cells along the flow; raise max_iter",
                if stopped == 1 { "" } else { "s" },
                SOLVE_ROUNDS * limit.max(1),
            )
        } else {
            String::new()
        }
    }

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
        // (the pressure the positivity of this refresh downloaded, one
        // rank, GPU plan G1c)
        let p = match self.kept_refresh_pressure() {
            Some(p) => p,
            None => self.dev.download_with_halo(self.f.p)?,
        };
        let pb = self.dev.download(self.f.pb)?;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        // the cells out of range (stage AS9a): the lowest pressure that is
        // not positive names the cell, a field of NaN its first cell
        let x = &self.disc.cell_centroid;
        let at = |c: usize| {
            if c < x.x.len() {
                format!(" at ({:.4e}, {:.4e}, {:.4e}) m", x.x[c], x.y[c], x.z[c])
            } else {
                String::new()
            }
        };
        let mut bad: Option<(usize, f64)> = None;
        let (mut n_bad, mut n_nan) = (0usize, 0usize);
        for (c, &g) in p.iter().enumerate() {
            let a = p_op + g;
            if a.is_nan() {
                n_nan += 1;
                if bad.is_none() {
                    bad = Some((c, a));
                }
            } else if a <= 0.0 {
                n_bad += 1;
                if bad.is_none_or(|(_, b)| b.is_nan() || a < b) {
                    bad = Some((c, a));
                }
            }
            lo = lo.min(a);
            hi = hi.max(a);
        }
        // the temperature (stage AS9a): not finite or not positive
        let mut t_bad: Option<(usize, f64)> = None;
        let mut n_t = 0usize;
        for (c, &v) in t.iter().enumerate() {
            if !(v > 0.0 && v.is_finite()) {
                n_t += 1;
                if t_bad.is_none_or(|(_, b)| !b.is_nan() && (v.is_nan() || v < b)) {
                    t_bad = Some((c, v));
                }
            }
        }
        // pressure solves that had not converged at their cap are a
        // likelier cause than the settings the message names otherwise
        let solve = self.unfinished_solves();
        if bad.is_none()
            && let Some((c, v)) = t_bad
        {
            return Err(diag::err(Diagnostic::new(
                diag::CMP_NOT_POSITIVE,
                format!(
                    "the temperature of cell {c}{} is {v:.6e} K in outer iteration {} ({n_t} \
                     cell{} out of range): the all-speed form needs a positive temperature; try \
                     a start field closer to the boundary values or `[solver.limits]` \
                     temperature_min{solve}",
                    at(c),
                    self.iteration,
                    if n_t == 1 { "" } else { "s" },
                ),
            )));
        }
        if let Some((c, a)) = bad {
            let at = at(c);
            let count = format!(
                " ({} cell{} with a pressure that is not positive, {n_nan} not finite)",
                n_bad + n_nan,
                if n_bad + n_nan == 1 { "" } else { "s" }
            );
            return Err(diag::err(Diagnostic::new(
                diag::CMP_NOT_POSITIVE,
                format!(
                    "the absolute pressure of cell {c}{at} is {a:.6e} Pa in outer iteration \
                     {}{count} (operating pressure {p_op:.6e} Pa): the all-speed form needs a positive \
                     pressure; try a smaller time step, a start field closer to the boundary \
                     values, or with shocks under-relaxed outer iterations ([solver.momentum] \
                     relaxation = 0.7){solve}",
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
        // a real gas (stage AS4b): ψ/ρ = (∂ρ/∂p)_T/ρ, in a time step the
        // isentropic 1/(ρ c²), and in place of γ the isentropic exponent
        // ρ c²/p, so that √(γ p/ρ) is the speed of sound everywhere
        let real = self.density.as_deref().is_some_and(|d| d.cubic().is_some());
        let tb = if real {
            self.fluid_boundary_temperature(t)?
        } else {
            Vec::new()
        };
        let den = self.density.as_deref();
        if let Some(d) = den.filter(|_| real) {
            let r = d.cubic().map_or(f64::NAN, |g| g.r());
            let cp = d.specific_heat();
            let (mut gamma, mut inv_p) = (Vec::with_capacity(p.len()), Vec::with_capacity(p.len()));
            for (c, &g) in p.iter().enumerate() {
                let a = p_op + g;
                let tc = t.get(c).copied().unwrap_or(f64::NAN);
                let Some(s) = d.real_state(a, tc) else {
                    return Err(self.no_real_state(c, a, tc));
                };
                let sound = s.sound_speed(cp.at(tc), r);
                if !(sound > 0.0 && sound.is_finite()) {
                    return Err(self.no_real_state(c, a, tc));
                }
                gamma.push(s.rho * sound * sound / a);
                inv_p.push(if isentropic {
                    1.0 / (s.rho * sound * sound)
                } else {
                    s.drho_dp / s.rho
                });
            }
            // (a boundary face whose state has no root: CMP009 as well)
            let ni = self.disc.n_interior;
            for (fb, &x) in faces.iter().enumerate() {
                let (a, tf) = (p_op * x, tb.get(fb).copied().unwrap_or(f64::NAN));
                if d.real_state(a, tf).is_none() {
                    return Err(self.no_real_state(self.disc.owner[ni + fb] as usize, a, tf));
                }
            }
            if let Some(st) = self.compressible.as_deref_mut() {
                st.inv_p = inv_p;
                st.inv_p_changed();
                st.pressure_range = (lo, hi);
                st.gamma = gamma;
                st.p_abs = p.iter().map(|&g| p_op + g).collect();
            }
            return Ok(Some((cells, faces)));
        }
        // (a species mixture, stage AS7: γ of the composition of each cell)
        let link = self.scalars.as_ref().and_then(|s| s.species());
        let h = self
            .compressible
            .as_deref()
            .and_then(|st| st.enthalpy.as_ref());
        let gamma: Vec<f64> = (0..p.len())
            .map(|c| match (den, h, t.get(c)) {
                (Some(d), Some(h), Some(&t)) => Gas::new(d, h, link, None).gamma(c, t),
                (Some(d), None, Some(&t)) => d.gamma(t),
                _ => 1.0,
            })
            .collect();
        let inv_p: Vec<f64> = p
            .iter()
            .zip(&gamma)
            .map(|(&g, &gamma)| 1.0 / (if isentropic { gamma } else { 1.0 } * (p_op + g)))
            .collect();
        if let Some(st) = self.compressible.as_deref_mut() {
            st.inv_p = inv_p;
            st.inv_p_changed();
            st.pressure_range = (lo, hi);
            st.gamma = gamma;
            st.p_abs = p.iter().map(|&g| p_op + g).collect();
        }
        Ok(Some((cells, faces)))
    }

    /// CMP009: the cubic equation of state of the gas has no state (no
    /// root of the gas, or a state on the spinodal) at the absolute
    /// pressure `p` and the temperature `t` of cell `c` (stage AS4b).
    fn no_real_state(&self, c: usize, p: f64, t: f64) -> anyhow::Error {
        let x = &self.disc.cell_centroid;
        let at = if c < x.x.len() {
            format!(" at ({:.4e}, {:.4e}, {:.4e}) m", x.x[c], x.y[c], x.z[c])
        } else {
            String::new()
        };
        no_state(
            self.density.as_deref().and_then(|d| d.cubic()),
            p,
            t,
            &format!("cell {c}{at}, outer iteration {}", self.iteration),
        )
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
        // (on a deforming mesh the fields of level n are on the mesh of
        // level n + 1 already: their energy takes the volumes of level n)
        let energy = if first {
            let old = self
                .grid
                .as_deref()
                .map(|g| g.old_volumes()[0].to_vec())
                .filter(|v| v.len() >= nc);
            Some(self.total_energy_in(old.as_deref())?)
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
        if let Some(sh) = st.shock.as_mut() {
            sh.saved = Some(sh.flux.clone());
            sh.fresh = true;
        }
        for v in st.edges.iter_mut().filter_map(|e| e.plenum.as_mut()) {
            v.step_start();
        }
        // the non-reflecting boundaries (stage AS3): the boundary pressure
        // and the normal velocity of the cells at the step start
        if st.edges.iter().any(|e| e.relax.is_some()) {
            let pb = self.dev.download(self.f.pb)?;
            let un = self.boundary_normal_velocity()?;
            if let Some(st) = self.compressible.as_deref_mut() {
                for e in st.edges.iter_mut().filter(|e| e.relax.is_some()) {
                    let now = e.faces.clone().map(|fb| (pb[fb], un[fb])).collect();
                    e.saved = Some(std::mem::replace(&mut e.old, now));
                }
            }
        }
        Ok(())
    }

    /// The velocity of the owner cell of each boundary face along the
    /// outward normal of the face (m/s).
    fn boundary_normal_velocity(&mut self) -> Result<Vec<f64>> {
        let u = self.f.u;
        let (ux, uy, uz) = (
            self.dev.download(u.x)?,
            self.dev.download(u.y)?,
            self.dev.download(u.z)?,
        );
        let d = &self.disc;
        Ok((d.n_interior..d.n_faces)
            .map(|f| {
                let o = d.owner[f] as usize;
                let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
                let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                (ux[o] * s[0] + uy[o] * s[1] + uz[o] * s[2]) / area
            })
            .collect())
    }

    /// Takes the last [`Flow::compressible_step_start`] back (a rejected
    /// step): the levels of the total energy, and the pressure of the
    /// non-reflecting boundaries, which is a state of the time step.
    pub(crate) fn compressible_step_back(&mut self) -> Result<()> {
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(());
        };
        if let Some(saved) = st.saved.take() {
            st.levels = saved;
        }
        if let Some(sh) = st.shock.as_mut()
            && let Some(saved) = sh.saved.take()
        {
            sh.flux = saved;
            st.device.shock_flux = false;
        }
        for v in st.edges.iter_mut().filter_map(|e| e.plenum.as_mut()) {
            v.step_back();
        }
        if st.edges.iter().any(|e| e.saved.is_some()) {
            let mut pb = self.dev.download(self.f.pb)?;
            for e in &mut st.edges {
                let Some(saved) = e.saved.take() else {
                    continue;
                };
                for (fb, old) in e.faces.clone().zip(&e.old) {
                    pb[fb] = old.0;
                }
                e.old = saved;
            }
            self.dev.upload(self.f.pb, &pb)?;
        }
        Ok(())
    }

    /// What a restart file keeps of the all-speed form (stage AS4c;
    /// [`crate::restart::AllSpeedRestart`]): the state that the fields and
    /// the density levels of the file do not give back. `None` without
    /// the all-speed form. Collective on ranks (the start mass is that of
    /// all ranks).
    pub(crate) fn compressible_restart(&self) -> Option<crate::restart::AllSpeedRestart> {
        let st = self.compressible.as_deref()?;
        let den = self.density.as_deref()?;
        let d = &self.disc;
        let (ni, nf) = (d.n_interior, d.n_faces);
        let steady = !self.transient;
        // an array of the interior faces as one of all faces
        let faces = |v: &[f64]| {
            let mut out = v.to_vec();
            out.resize(nf, 0.0);
            out
        };
        let sh = st.shock.as_ref();
        // (a hierarchy without its matrix cannot be rebuilt as it was)
        let multigrid = match st.multigrid {
            Hierarchy::Ready if st.setup_matrix.is_none() => Hierarchy::None,
            m => m,
        };
        let comm = self.dev.comm();
        // (a shock flux on any rank: every rank writes its part, stage
        // AS4d)
        let mut flux = sh.is_some_and(|sh| sh.flux.iter().any(|&x| x != 0.0));
        if let (Some(comm), Some(_)) = (&comm, sh) {
            flux = comm.max(if flux { 1.0 } else { 0.0 }) > 0.0;
        }
        Some(crate::restart::AllSpeedRestart {
            old: st.levels.as_ref().map(|l| [l.p[0].clone(), l.k[0].clone()]),
            mass_start: den.start_mass_over(comm.as_ref()),
            shock_flux: sh
                .filter(|sh| sh.flux.len() == ni && flux)
                .map(|sh| faces(&sh.flux)),
            shock_kappa: sh
                .filter(|sh| steady && sh.kappa.len() == ni)
                .map(|sh| faces(&sh.kappa)),
            shock_watched: sh
                .filter(|sh| steady && sh.watched.len() == ni)
                .map(|sh| faces(&sh.watched)),
            shock_hold: sh.filter(|_| steady).map(|sh| {
                [
                    sh.held.map_or(-1.0, |i| i as f64),
                    sh.lowest,
                    sh.stalled as f64,
                ]
            }),
            inflow_mach: (!st.edges.is_empty()).then(|| {
                let mut out = vec![0.0; nf - ni];
                for e in &st.edges {
                    for (fb, &m) in e.faces.clone().zip(&e.mach) {
                        out[fb] = m;
                    }
                }
                out
            }),
            plenum: st.edges.iter().any(|e| e.plenum.is_some()).then(|| {
                st.edges
                    .iter()
                    .filter_map(|e| e.plenum.as_ref())
                    .flat_map(|v| v.state())
                    .collect()
            }),
            multigrid: multigrid.code(),
            amg_matrix: match multigrid {
                Hierarchy::Ready => st.setup_matrix.clone(),
                _ => None,
            },
            multigrid_record: (st.measured > 0.0 || st.interval != (0, 0)).then_some([
                st.measured,
                st.interval.0 as f64,
                st.interval.1 as f64,
            ]),
            // the step per cell and the positivity (stage AS9a)
            local_step: self.local.as_deref().filter(|_| steady).map(|ls| {
                [
                    ls.courant,
                    ls.r0.unwrap_or(-1.0),
                    ls.iterations_limited as f64,
                ]
            }),
            local_damp: self
                .local
                .as_deref()
                .filter(|ls| steady && ls.damp.iter().any(|&x| x < 1.0))
                .map(|ls| ls.damp.clone()),
        })
    }

    /// After [`Flow::load`] of the fields of a restart file (stage AS4c):
    /// the boundary coefficients of the energy equation as its last solve
    /// left them, which the next density refresh reads
    /// ([`crate::scalar::Scalars::load_boundary`]). Without the all-speed
    /// form only those of the convection walls, whose conductivity is that
    /// at the wall temperature of the last solve.
    pub(crate) fn compressible_loaded(&mut self, s: &crate::simplec::State) -> Result<()> {
        let all = self.compressible.is_some();
        match self.scalars.as_mut() {
            Some(sc) => sc.load_boundary(self.dev.as_mut(), &s.scalars, all),
            None => Ok(()),
        }
    }

    /// Takes the state of the all-speed form from the restart file `path`
    /// (stage AS4c), after [`Flow::load`] and, in a run that continues a
    /// transient one, after the density levels
    /// ([`crate::density::Variable::restore`]). `setups` are the multigrid
    /// setups of the run that wrote the file.
    ///
    /// - A run that continues (`start` false: a steady run from a steady
    ///   file, a transient run from a transient file) takes the pressure
    ///   and the kinetic energy of the level before, the shock flux in
    ///   the mass flux, the blending factor and its hold and the Mach
    ///   numbers of the inflows of a steady run, and the multigrid
    ///   hierarchy, rebuilt from the matrix of its last setup, and keeps
    ///   the start mass of the file: the pressure level of a steady
    ///   closed domain follows from it.
    /// - A transient run that starts from a steady file (`start` true)
    ///   takes the shock flux alone (the face memory of the first step
    ///   leaves it out) and the mass of the loaded state as its start
    ///   mass.
    ///
    /// The density then follows the loaded pressure and temperature. A
    /// file that the all-speed form did not write is refused (CMP001):
    /// its pressure is not the local pressure of the gas. Nothing without
    /// the all-speed form.
    pub(crate) fn compressible_restore(
        &mut self,
        r: Option<&crate::restart::AllSpeedRestart>,
        setups: usize,
        path: &std::path::Path,
        start: bool,
    ) -> Result<()> {
        if self.compressible.is_none() {
            return Ok(());
        }
        let Some(r) = r else {
            return Err(diag::err(
                Diagnostic::new(
                    diag::CMP_UNSUPPORTED,
                    format!(
                        "[energy] density = \"compressible\" (the all-speed form, step 33) does \
                         not run with the restart file {}: the all-speed form did not write it \
                         (no attribute `all_speed`), so its pressure is not the local pressure \
                         of the gas and it holds no level of the total energy",
                        path.display()
                    ),
                )
                .key("run.restart"),
            ));
        };
        let d = &self.disc;
        let (nc, ni, nf) = (d.n_cells, d.n_interior, d.n_faces);
        let per_face = [&r.shock_flux, &r.shock_kappa, &r.shock_watched];
        anyhow::ensure!(
            r.old
                .as_ref()
                .is_none_or(|[p, k]| p.len() >= nc && k.len() >= nc)
                && per_face
                    .iter()
                    .all(|v| v.as_ref().is_none_or(|v| v.len() == nf))
                && r.inflow_mach.as_ref().is_none_or(|v| v.len() == nf - ni),
            "{}: the state of the all-speed form belongs to another mesh ({nc} cells, {nf} \
             faces here)",
            path.display()
        );
        let steady = !self.transient;
        let amg = self.settings.pressure.preconditioner == Preconditioner::Amg;
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(());
        };
        let interior = |v: &Vec<f64>| v[..ni].to_vec();
        if let Some(sh) = st.shock.as_mut() {
            if let Some(v) = &r.shock_flux {
                sh.flux = interior(v);
                st.device.shock_flux = false;
            }
            if steady && !start {
                if let Some(v) = &r.shock_kappa {
                    sh.kappa = interior(v);
                }
                if let Some(v) = &r.shock_watched {
                    sh.watched = interior(v);
                }
                if let Some([held, lowest, stalled]) = r.shock_hold {
                    sh.held = (held >= 0.0).then_some(held as usize);
                    sh.lowest = lowest;
                    sh.stalled = stalled as usize;
                }
            }
        }
        // the Mach numbers of the inflow faces belong to the boundary
        // values of the loaded fields (time steps that start from a steady
        // file would otherwise begin with the inflow of the start fields:
        // the nozzle then takes 59 % more mass through its inlet in the
        // first step, a pressure wave that needs 200 steps to die)
        if let Some(v) = &r.inflow_mach {
            for e in &mut st.edges {
                for (fb, m) in e.faces.clone().zip(e.mach.iter_mut()) {
                    *m = v[fb];
                }
            }
        }
        if let (Some(v), false) = (&r.plenum, start) {
            let vessels = st.edges.iter_mut().filter_map(|e| e.plenum.as_mut());
            for (e, s) in vessels.zip(v.as_chunks::<4>().0) {
                e.restore(*s);
            }
        }
        if start {
            // new start fields: the density of the loaded pressure and
            // temperature, and its mass
            self.refresh_density()?;
            let comm = self.dev.comm();
            if let Some(den) = self.density.as_deref_mut() {
                den.start_mass_from_state(comm.as_ref());
            }
            return Ok(());
        }
        if !steady {
            st.levels = r.old.as_ref().map(|[p, k]| {
                let (p, k) = (p[..nc].to_vec(), k[..nc].to_vec());
                Levels {
                    p: [p.clone(), p],
                    k: [k.clone(), k],
                }
            });
            st.saved = None;
        }
        // the hierarchy of the pressure matrix as the run had it, and the
        // measurement of the multigrid behind the next trial of Jacobi
        // (stage AS5)
        st.multigrid = Hierarchy::None;
        st.setup_matrix = None;
        if let Some([measured, solves, iterations]) = r.multigrid_record {
            st.measured = measured;
            st.interval = (solves as usize, iterations as usize);
        }

        match (Hierarchy::of_code(r.multigrid), &r.amg_matrix) {
            (Hierarchy::Ready, Some(m)) if amg => {
                self.dev.upload(self.w.pval, m)?;
                let settings = self.settings.pressure.amg.clone();
                let ok = self
                    .dev
                    .amg_setup_slot(0, self.w.pval, &settings, true)
                    .is_ok();
                if let Some(st) = self.compressible.as_deref_mut() {
                    st.multigrid = if ok {
                        Hierarchy::Ready
                    } else {
                        Hierarchy::Failed
                    };
                    st.setup_matrix = ok.then(|| m.clone());
                }
            }
            (m, _) if amg && m.jacobi() => st.multigrid = m,
            _ => {}
        }
        self.amg_setups = setups;
        // the start mass is that of the run that wrote the file: the
        // pressure level of a steady closed domain follows from it, and
        // the mass account of the run is measured against it
        if let Some(den) = self.density.as_deref_mut() {
            den.set_start_mass(r.mass_start);
        }
        // the step per cell where the run left it (stage AS9a)
        if steady && let Some([co, r0, limited]) = r.local_step {
            self.local_step_restore(co, r0, limited, r.local_damp.as_deref());
        }
        if steady {
            self.refresh_density()?;
        }
        Ok(())
    }

    /// The boundary values of the all-speed form (stage AS3), after those
    /// of the kernels ([`Flow::update_boundaries`]), which are the ones of
    /// an incompressible fluid:
    ///
    /// - a total-pressure inlet with the total temperature T₀: the Mach
    ///   number M of the face follows from its mass flux
    ///   ([`inflow_mach`]; at most 1, a choked inflow), then
    ///   T = T₀/(1 + ½(γ − 1) M²), p = p₀ (T/T₀)^(γ/(γ − 1)) and the speed
    ///   M √(γ R T) normal to the face; the energy equation takes T on the
    ///   face. The total enthalpy that enters is then h(T) + ½|u|² = c_p T₀
    ///   (γ and c_p at T₀: exact for a constant specific heat);
    /// - an outlet: where the outflow of the cell is supersonic the
    ///   pressure is extrapolated from the cell (nothing can be given
    ///   there, CMP006) and the face is listed for the pressure correction
    ///   ([`Flow::compressible_open_faces`]); a total-pressure outlet takes
    ///   the isentropic static pressure of its total pressure; a backflow
    ///   with a total temperature enters as through a total-pressure inlet
    ///   whose total pressure is the given pressure;
    /// - `non_reflecting` in a time step (Poinsot & Lele 1992): the wave
    ///   that leaves fixes the pressure of the face,
    ///   ∂p/∂t = ρ c ∂u_n/∂t − K (p − p_∞) with the relaxation
    ///   K = σ c (1 − M²)/L (Rudy & Strikwerda 1980) to the given pressure
    ///   p_∞, as a backward difference over the step with ρ, c and u_n of
    ///   the cell.
    ///
    /// The mass-flow inlets follow the density at every density refresh
    /// ([`Flow::compressible_mass_inlets`]).
    pub(crate) fn compressible_boundaries(&mut self) -> Result<()> {
        // a supersonic inflow must be one (stage AS3c)
        self.compressible_inflows(true)?;
        let Some(st) = self.compressible.as_deref() else {
            return Ok(());
        };
        if st
            .edges
            .iter()
            .all(|e| matches!(e.kind, EdgeKind::MassInlet | EdgeKind::VelocityInlet { .. }))
        {
            return Ok(());
        }
        // the loop below reads the cells and faces of these boundaries
        // alone: only their values cross to the host (GPU plan G1b; the
        // whole fields before), in place in arrays of the full length
        let (cells, faces) = {
            let d = &self.disc;
            let ni = d.n_interior;
            let mut cells = Vec::new();
            let mut faces = Vec::new();
            for e in &st.edges {
                if matches!(e.kind, EdgeKind::VelocityInlet { .. }) {
                    continue;
                }
                for fb in e.faces.clone() {
                    cells.push(d.owner[ni + fb]);
                    faces.push((ni + fb) as u32);
                }
            }
            (cells, faces)
        };
        let Some(t_at) = self.fluid_temperature_at(&cells)? else {
            return Ok(());
        };
        let (nc, nf) = (self.disc.n_cells, self.disc.n_faces);
        let spread = |n: usize, idx: &[u32], v: Vec<f64>| {
            let mut full = vec![f64::NAN; n];
            for (&i, x) in idx.iter().zip(v) {
                full[i as usize] = x;
            }
            full
        };
        let t = spread(nc, &cells, t_at);
        let f = self.f;
        let mut pb = self.dev.download(f.pb)?;
        let p = spread(nc, &cells, self.dev.gather(f.p, &cells)?);
        let m = spread(nf, &faces, self.dev.gather(f.mass_flux, &faces)?);
        let mut at_cells = |b: crate::device::Buf3| -> Result<[Vec<f64>; 3]> {
            Ok([
                spread(nc, &cells, self.dev.gather(b.x, &cells)?),
                spread(nc, &cells, self.dev.gather(b.y, &cells)?),
                spread(nc, &cells, self.dev.gather(b.z, &cells)?),
            ])
        };
        let (u, gp) = (at_cells(f.u)?, at_cells(f.grad_p)?);
        let mut ub = [
            self.dev.download(f.ub.x)?,
            self.dev.download(f.ub.y)?,
            self.dev.download(f.ub.z)?,
        ];
        let dt = self.density_time.map(|(_, dt)| dt);
        let comm = self.dev.comm();
        let (Some(st), Some(den)) = (self.compressible.as_deref_mut(), self.density.as_deref())
        else {
            return Ok(());
        };
        // (a real gas, stage AS4b: its own isentropes)
        let cubic = den.cubic();
        let Some(r_gas) = den.gas_constant().or(cubic.map(|g| g.r())) else {
            return Ok(());
        };
        let (d, bc) = (&self.disc, &self.bc);
        let ni = d.n_interior;
        let p_op = st.p_op;
        let cp = den.specific_heat();
        let enthalpy = st.enthalpy.clone();
        let real = match (cubic, enthalpy.as_ref()) {
            (Some(gas), Some(h)) => Some(crate::real_gas::RealGas { gas, cp, h, p_op }),
            _ => None,
        };
        // (a species mixture, stage AS7: γ, R/M and c_p of the composition
        // of each face and cell)
        let link = self.scalars.as_ref().and_then(|s| s.species());
        let ideal = enthalpy.as_ref().map(|h| Gas::new(den, h, link, None));
        let gamma_r = |fb: usize, t0: f64| match &ideal {
            Some(g) => (g.gamma_face(fb, t0), g.r_face(fb)),
            None => (den.gamma(t0), r_gas),
        };
        // the total states of a real gas with their sonic points (one per
        // boundary value)
        let mut totals: Vec<(f64, f64, crate::real_gas::Total, crate::real_gas::Point)> =
            Vec::new();
        let mut face_t: Vec<(usize, f64)> = Vec::new();
        let mut open: Vec<usize> = Vec::new();
        let mut ub_changed = false;
        // the static values of an inflow with the total state (p0, t0)
        // through face `fa`: (T, p relative to p_op, speed, choked); `last`
        // is the Mach number of the face, under-relaxed in a steady run
        let weight = if dt.is_some() { 1.0 } else { INFLOW_RELAXATION };
        let mut inflow = |fa: usize, area: f64, p0: f64, t0: f64, last: &mut f64, name: &str| {
            if let Some(gas) = &real {
                // a real gas: the isentrope of its equation of state
                let lost = || {
                    no_state(
                        cubic,
                        p0,
                        t0,
                        &format!("the total state of [boundary.{name}] or its isentrope"),
                    )
                };
                let (total, sonic) = match totals.iter().find(|x| x.0 == p0 && x.1 == t0) {
                    Some(x) => (x.2, x.3),
                    None => {
                        let total = crate::real_gas::Total::of(gas, p0, t0).ok_or_else(lost)?;
                        let sonic = total.sonic(gas).ok_or_else(lost)?;
                        totals.push((p0, t0, total, sonic));
                        (total, sonic)
                    }
                };
                let (pt, choked) = total.inflow(gas, -m[fa] / area, &sonic).ok_or_else(lost)?;
                *last += weight * (pt.mach() - *last);
                let pt = if weight == 1.0 {
                    pt
                } else {
                    total.subsonic(gas, *last, &sonic).ok_or_else(lost)?
                };
                return Ok::<_, anyhow::Error>((pt.t, pt.p - p_op, pt.speed, choked));
            }
            let (gamma, r_face) = gamma_r(fa - ni, t0);
            let (mach, choked) = inflow_mach(-m[fa] / area, p0, t0, gamma, r_face);
            *last += weight * (mach - *last);
            let mach = *last;
            let x = 1.0 + 0.5 * (gamma - 1.0) * mach * mach;
            let tb = t0 / x;
            let speed = mach * (gamma * r_face * tb).sqrt();
            Ok((
                tb,
                p0 * x.powf(-gamma / (gamma - 1.0)) - p_op,
                speed,
                choked,
            ))
        };
        for e in &mut st.edges {
            if matches!(e.kind, EdgeKind::VelocityInlet { .. }) {
                continue;
            }
            (e.supersonic, e.choked) = (0, 0);
            // the vessel behind the outlet (stage AS10b): the step to the
            // end of the time step with the fluxes of this iteration
            let vessel = match (e.plenum.as_mut(), dt) {
                (Some(v), Some(dt)) => {
                    let back = cp.at(v.temperature()) * v.temperature();
                    let mut flow = [0.0; 2];
                    for fb in e.faces.clone() {
                        let o = d.owner[ni + fb] as usize;
                        let q = m[ni + fb];
                        let k: f64 = u.iter().map(|u| 0.5 * u[o] * u[o]).sum();
                        flow[0] += q;
                        flow[1] += q * if q > 0.0 {
                            cp.at(t[o]) * t[o] + k
                        } else {
                            back
                        };
                    }
                    if let Some(c) = &comm {
                        flow = flow.map(|x| c.sum_reproducible(x));
                    }
                    v.advance(dt, flow);
                    Some((v.pressure() - p_op, v.temperature()))
                }
                _ => None,
            };
            for (k, fb) in e.faces.clone().enumerate() {
                let fa = ni + fb;
                let o = d.owner[fa] as usize;
                let s = [d.face_area.x[fa], d.face_area.y[fa], d.face_area.z[fa]];
                let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                // the cell: its speed of sound and its outward normal speed
                let gamma_o = st.gamma.get(o).copied().unwrap_or(1.0);
                let c_o = (gamma_o * (p_op + p[o]) / den.rho[o]).sqrt();
                let un_o = (u[0][o] * s[0] + u[1][o] * s[1] + u[2][o] * s[2]) / area;
                // the static pressure of the total pressure `p0` at the
                // outflow of the face (the temperature of the cell)
                // (a real gas: with its isentropic exponent ρ c²/p in place
                // of γ, Kouremenos & Antonopoulos 1987)
                let outflow = |p0: f64| {
                    let un = m[fa] / (den.rho_face[fa] * area);
                    let x = if real.is_some() {
                        1.0 + 0.5 * (gamma_o - 1.0) * un * un / (c_o * c_o)
                    } else {
                        let cp_o = match &ideal {
                            Some(g) => g.cp(o, t[o]),
                            None => cp.at(t[o]),
                        };
                        1.0 + un * un / (2.0 * cp_o * t[o])
                    };
                    p0 * x.powf(-gamma_o / (gamma_o - 1.0)) - p_op
                };
                match e.kind {
                    EdgeKind::TotalInlet { t0 } => {
                        let p0 = p_op + bc.pset[fb];
                        if m[fa] < 0.0 {
                            let (tb, p_b, speed, choked) =
                                inflow(fa, area, p0, t0, &mut e.mach[k], &e.name)?;
                            pb[fb] = p_b;
                            for (ub, s) in ub.iter_mut().zip(s) {
                                ub[fb] = -speed * s / area;
                            }
                            ub_changed = true;
                            face_t.push((fb, tb));
                            e.choked += usize::from(choked);
                        } else {
                            e.mach[k] = 0.0;
                            pb[fb] = outflow(p0);
                            face_t.push((fb, t0));
                        }
                    }
                    EdgeKind::Outlet { total, t0 } => {
                        let rule = bc.pb_rule[fb];
                        let (given, t0) = match vessel {
                            Some((p, t)) => (p, Some(t)),
                            None => (bc.pset[fb], t0),
                        };
                        if m[fa] >= 0.0 {
                            e.mach[k] = 0.0;
                            if un_o >= c_o {
                                let r = [
                                    d.face_centroid.x[fa] - d.cell_centroid.x[o],
                                    d.face_centroid.y[fa] - d.cell_centroid.y[o],
                                    d.face_centroid.z[fa] - d.cell_centroid.z[o],
                                ];
                                pb[fb] = p[o] + gp[0][o] * r[0] + gp[1][o] * r[1] + gp[2][o] * r[2];
                                open.push(fb);
                                e.supersonic += 1;
                                continue;
                            }
                            if vessel.is_some() {
                                pb[fb] = given;
                            }
                            if total && m[fa] > 0.0 {
                                pb[fb] = outflow(p_op + bc.pset[fb]);
                            }
                        } else if let Some(t0) = t0
                            && (rule == PB_OUTLET || rule == PB_TOTAL)
                        {
                            let (tb, p_b, _, choked) =
                                inflow(fa, area, p_op + given, t0, &mut e.mach[k], &e.name)?;
                            pb[fb] = p_b;
                            face_t.push((fb, tb));
                            e.choked += usize::from(choked);
                        }
                    }
                    EdgeKind::FarField { t: t_s } => {
                        let n = s.map(|s| s / area);
                        let us: [f64; 3] = std::array::from_fn(|i| bc.ub[i][fb]);
                        let ui: [f64; 3] = std::array::from_fn(|i| u[i][o]);
                        let un_s = us[0] * n[0] + us[1] * n[1] + us[2] * n[2];
                        let p_s = p_op + bc.pset[fb];
                        let (gamma_s, r_s) = gamma_r(fb, t_s);
                        let c_s = (gamma_s * r_s * t_s).sqrt();
                        let gamma = 0.5 * (gamma_o + gamma_s);
                        let b = far_field([p_op + p[o], c_o, un_o], [p_s, c_s, un_s], gamma);
                        // the velocity along the face goes with the gas
                        let (from, un) = if b.enters { (us, un_s) } else { (ui, un_o) };
                        for i in 0..3 {
                            ub[i][fb] = from[i] + (b.un - un) * n[i];
                        }
                        ub_changed = true;
                        if m[fa] < 0.0 {
                            let z = (gamma_s - 1.0) / gamma_s;
                            face_t.push((fb, t_s * (b.p / p_s).powf(z)));
                        }
                        if b.open && m[fa] >= 0.0 {
                            pb[fb] = p[o];
                            open.push(fb);
                            e.supersonic += 1;
                        } else {
                            pb[fb] = b.p - p_op;
                        }
                    }
                    EdgeKind::StaticInlet
                    | EdgeKind::MassInlet
                    | EdgeKind::VelocityInlet { .. } => {}
                }
                if let (Some(l), Some(dt), Some(&(p_old, un_old))) = (e.relax, dt, e.old.get(k)) {
                    let mach = un_o / c_o;
                    if mach.abs() < 1.0 {
                        let relax = dt * NON_REFLECTING_SIGMA * c_o * (1.0 - mach * mach) / l;
                        pb[fb] = (p_old + den.rho[o] * c_o * (un_o - un_old) + relax * bc.pset[fb])
                            / (1.0 + relax);
                    }
                }
            }
        }
        open.sort_unstable();
        st.open = open;
        self.dev.upload(f.pb, &pb)?;
        if ub_changed {
            self.dev.upload(f.ub.x, &ub[0])?;
            self.dev.upload(f.ub.y, &ub[1])?;
            self.dev.upload(f.ub.z, &ub[2])?;
        }
        if let Some(s) = self.scalars.as_mut() {
            s.set_energy_face_temperatures(face_t);
        }
        Ok(())
    }

    /// The velocity inlets of the all-speed form (stage AS3c): the Mach
    /// number of the inflow normal to each face, M = −u_b·n̂/√(γ R T_b),
    /// which the given velocity and the temperature of the boundary fix
    /// alone, and the number of faces with M ≥ 1.
    ///
    /// Where the inflow normal to a face is supersonic all three waves run
    /// into the domain, so the boundary must give the whole state: the
    /// velocity, the temperature and the pressure (`pressure` of the
    /// velocity inlet, a fixed boundary pressure on its faces). Where it is
    /// subsonic one wave runs out and brings the pressure from the cells.
    /// So a velocity inlet with `pressure` whose inflow is subsonic on a
    /// face is an error (CMP011: the given pressure would contradict the
    /// one that arrives), and one without `pressure` whose inflow is
    /// supersonic is reported (CMP012: nothing fixes its pressure).
    /// `given_only` looks at the inlets with `pressure` alone (every update
    /// of the boundary values); the summary of the run looks at all.
    pub(crate) fn compressible_inflows(&mut self, given_only: bool) -> Result<()> {
        fn wanted(e: &Edge, given_only: bool) -> bool {
            match e.kind {
                EdgeKind::VelocityInlet { fixed } => fixed || !given_only,
                _ => false,
            }
        }
        let Some(st) = self.compressible.as_deref() else {
            return Ok(());
        };
        if !st.edges.iter().any(|e| wanted(e, given_only)) {
            return Ok(());
        }
        let Some(t) = self.fluid_temperature()? else {
            return Ok(());
        };
        let tb = self.fluid_boundary_temperature(&t)?;
        // (the pressure of the faces: the speed of sound of a real gas)
        let pb = match self.density.as_deref().and_then(|d| d.cubic()) {
            Some(_) => self.dev.download(self.f.pb)?,
            None => Vec::new(),
        };
        let (Some(st), Some(den)) = (self.compressible.as_deref_mut(), self.density.as_deref())
        else {
            return Ok(());
        };
        let cubic = den.cubic();
        let Some(r_gas) = den.gas_constant().or(cubic.map(|g| g.r())) else {
            return Ok(());
        };
        let p_op = st.p_op;
        let enthalpy = st.enthalpy.clone();
        let link = self.scalars.as_ref().and_then(|s| s.species());
        let ideal = enthalpy.as_ref().map(|h| Gas::new(den, h, link, None));
        let (d, ub) = (&self.disc, &self.bc.ub);
        let ni = d.n_interior;
        let comm = self.dev.comm();
        for e in st.edges.iter_mut().filter(|e| wanted(e, given_only)) {
            e.supersonic = 0;
            let mut lowest = f64::INFINITY;
            let mut broken = false;
            for (k, fb) in e.faces.clone().enumerate() {
                let fa = ni + fb;
                let s = [d.face_area.x[fa], d.face_area.y[fa], d.face_area.z[fa]];
                let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                let un = -(ub[0][fb] * s[0] + ub[1][fb] * s[1] + ub[2][fb] * s[2]) / area;
                let mach = match cubic {
                    // a real gas (stage AS4b): c of the state of the face
                    Some(gas) => {
                        let pa = p_op + pb[fb];
                        let Some(s) = gas.gas_state(pa, tb[fb]) else {
                            return Err(no_state(
                                cubic,
                                pa,
                                tb[fb],
                                &format!("a face of [boundary.{}]", e.name),
                            ));
                        };
                        un / s.sound_speed(den.specific_heat().at(tb[fb]), r_gas)
                    }
                    // (a species mixture, stage AS7: γ and R/M of the
                    // composition of the face)
                    None => match &ideal {
                        Some(g) => un / (g.gamma_face(fb, tb[fb]) * g.r_face(fb) * tb[fb]).sqrt(),
                        None => un / (den.gamma(tb[fb]) * r_gas * tb[fb]).sqrt(),
                    },
                };
                e.mach[k] = mach;
                if mach >= 1.0 {
                    e.supersonic += 1;
                } else if mach.is_finite() {
                    lowest = lowest.min(mach);
                } else {
                    // a temperature that is not a number: the run has
                    // diverged, and says so itself
                    broken = true;
                }
            }
            if e.kind != (EdgeKind::VelocityInlet { fixed: true }) {
                continue;
            }
            // (the faces of the boundary on all ranks, so that every rank
            // stops with the same message: stage AS4d)
            let (mut of, mut subsonic) = (e.faces.len(), e.faces.len() - e.supersonic);
            if let Some(comm) = &comm {
                of = comm.sum_reproducible(of as f64) as usize;
                subsonic = comm.sum_reproducible(subsonic as f64) as usize;
                lowest = comm.min(lowest);
                broken = comm.max(if broken { 1.0 } else { 0.0 }) > 0.0;
            }
            if subsonic > 0 && !broken {
                return Err(diag::err(
                    Diagnostic::new(
                        diag::CMP_SUBSONIC_INFLOW,
                        format!(
                            "[boundary.{name}] is a velocity inlet with `pressure` (a supersonic \
                             inflow: velocity, pressure and temperature given), but the inflow \
                             normal to {subsonic} of its {of} faces is subsonic (lowest Mach \
                             number {lowest:.4}): a subsonic inflow takes its pressure from the \
                             domain; remove `pressure`, or use a total-pressure or a mass-flow \
                             inlet",
                            name = e.name,
                        ),
                    )
                    .key(format!("boundary.{}.pressure", e.name)),
                ));
            }
        }
        Ok(())
    }

    /// The velocity of the mass-flow inlets of the all-speed form (stage
    /// AS3) for the face densities of the last refresh: u_b = −n̂ G/ρ_b,
    /// so that the mass flow is the given one whatever the pressure and
    /// with it the density of the boundary become.
    pub(crate) fn compressible_mass_inlets(&mut self) -> Result<()> {
        let Some(st) = self.compressible.as_deref() else {
            return Ok(());
        };
        if !st.edges.iter().any(|e| e.kind == EdgeKind::MassInlet) {
            return Ok(());
        }
        let Some(den) = self.density.as_deref() else {
            return Ok(());
        };
        let d = &self.disc;
        let ni = d.n_interior;
        // the prescribed values and the current ones (the rule of these
        // faces copies the first into the second)
        for b in [self.f.ub_set, self.f.ub] {
            let mut v = [
                self.dev.download(b.x)?,
                self.dev.download(b.y)?,
                self.dev.download(b.z)?,
            ];
            for e in st.edges.iter().filter(|e| e.kind == EdgeKind::MassInlet) {
                for (fb, g) in e.faces.clone().zip(&e.g) {
                    let fa = ni + fb;
                    let s = [d.face_area.x[fa], d.face_area.y[fa], d.face_area.z[fa]];
                    let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                    let un = g / den.rho_face[fa];
                    for (v, s) in v.iter_mut().zip(s) {
                        v[fb] = -un * s / area;
                    }
                }
            }
            self.dev.upload(b.x, &v[0])?;
            self.dev.upload(b.y, &v[1])?;
            self.dev.upload(b.z, &v[2])?;
        }
        Ok(())
    }

    /// The velocity of the mass-flow inlets of the low-Mach variable
    /// density (BFB-2c) for the face densities of the last refresh,
    /// u_b = −n̂ G/ρ_b as in the all-speed form: the mass flow is the given
    /// one whatever the temperature and the composition of the inlet. With
    /// the start density alone, air at 200 °C entering a furnace started
    /// at 850 °C took 2.4 times its mass flow.
    pub(crate) fn density_mass_inlets(&mut self) -> Result<()> {
        if self.compressible.is_some() {
            return Ok(());
        }
        let Some(den) = self.density.as_deref() else {
            return Ok(());
        };
        if den.mass_inlets.is_empty() {
            return Ok(());
        }
        let d = &self.disc;
        let ni = d.n_interior;
        for b in [self.f.ub_set, self.f.ub] {
            let mut v = [
                self.dev.download(b.x)?,
                self.dev.download(b.y)?,
                self.dev.download(b.z)?,
            ];
            for (faces, g) in &den.mass_inlets {
                for (fb, g) in faces.clone().zip(g) {
                    let fa = ni + fb;
                    let s = [d.face_area.x[fa], d.face_area.y[fa], d.face_area.z[fa]];
                    let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                    let un = g / den.rho_face[fa];
                    for (v, s) in v.iter_mut().zip(s) {
                        v[fb] = -un * s / area;
                    }
                }
            }
            self.dev.upload(b.x, &v[0])?;
            self.dev.upload(b.y, &v[1])?;
            self.dev.upload(b.z, &v[2])?;
        }
        Ok(())
    }

    /// New prescribed boundary velocities `ub` ([`Flow::set_boundary_velocity`],
    /// before they replace `bc.ub`): the mass flux density of the faces of
    /// a mass-flow inlet whose value changed. The caller computed it with
    /// the current face densities ([`crate::bc::Density`] of the physics).
    pub(crate) fn compressible_inlet_values(&mut self, ub: &[Vec<f64>; 3]) {
        // the low-Mach variable density (BFB-2c): the same for its inlets
        if self.compressible.is_none() {
            let rho = crate::bc::Density::from(&self.phys);
            let ni = self.disc.n_interior;
            if let Some(den) = self.density.as_deref_mut() {
                for (faces, g) in &mut den.mass_inlets {
                    for (k, fb) in faces.clone().enumerate() {
                        if (0..3).any(|i| ub[i][fb] != self.bc.ub[i][fb]) {
                            g[k] = inlet_flux(&self.disc, ub, fb, rho.at(ni + fb));
                        }
                    }
                }
            }
            return;
        }
        let Some(st) = self.compressible.as_deref_mut() else {
            return;
        };
        let rho = crate::bc::Density::from(&self.phys);
        let ni = self.disc.n_interior;
        for e in st
            .edges
            .iter_mut()
            .filter(|e| e.kind == EdgeKind::MassInlet)
        {
            for (k, fb) in e.faces.clone().enumerate() {
                if (0..3).any(|i| ub[i][fb] != self.bc.ub[i][fb]) {
                    e.g[k] = inlet_flux(&self.disc, ub, fb, rho.at(ni + fb));
                }
            }
        }
    }

    /// The largest acoustic Courant number of the current time step,
    /// (|u| + c) Δt/Δx with Δx = V/A_max, the extent of the cell normal to
    /// its largest face, and c the speed of sound √(γ p/ρ); `None` in a
    /// steady run and without the all-speed form.
    pub(crate) fn acoustic_courant(&mut self) -> Result<Option<f64>> {
        let (Some((_, dt)), true) = (self.density_time, self.compressible.is_some()) else {
            return Ok(None);
        };
        let u = self.f.u;
        let ux = self.dev.download(u.x)?;
        let uy = self.dev.download(u.y)?;
        let uz = self.dev.download(u.z)?;
        let d = &self.disc;
        let (Some(den), Some(st)) = (self.density.as_deref(), self.compressible.as_deref()) else {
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
        // (the largest of all ranks)
        if let Some(comm) = self.dev.comm() {
            cfl = comm.max(cfl);
        }
        Ok(Some(cfl))
    }

    /// The cell fields of the all-speed form for the output (stage AS3),
    /// into `phys.all_speed_fields`: the Mach number |u|/c, the speed of
    /// sound c = √(γ p/ρ) (m/s), the compressibility ψ = (∂ρ/∂p)_T
    /// (kg/(m³ Pa)), the specific total energy E = h_s − p/ρ + ½|u|² and
    /// the specific total enthalpy h_s + ½|u|² (J/kg, h_s from
    /// [`crate::energy::H_REF_T`]), and the specific entropy of the ideal
    /// gas relative to that temperature and the operating pressure,
    /// s = ∫ c_p/T dT − (R/M) ln(p/p_op) (J/(kg K)). A real gas (stage
    /// AS4b) takes c, ψ, h and s of its equation of state (with the
    /// departures from the ideal gas) and adds the compressibility factor
    /// Z = p/(ρ R T/M).
    pub(crate) fn compressible_fields(&mut self) -> Result<()> {
        if self.compressible.is_none() || self.density.is_none() {
            return Ok(());
        }
        let Some(t) = self.fluid_temperature()? else {
            return Ok(());
        };
        let nc = self.disc.n_cells;
        let p = self.dev.download(self.f.p)?;
        let k = self.kinetic_energy()?;
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(());
        };
        let cubic = den.cubic();
        let (Some(h), Some(r_gas)) = (
            st.enthalpy.as_ref(),
            den.gas_constant().or(cubic.map(|g| g.r())),
        ) else {
            return Ok(());
        };
        let cp = den.specific_heat();
        // ∫ c_p/T dT from the reference temperature: exact for a constant
        // c_p, Simpson's rule on eight intervals otherwise
        let entropy_t = |t: f64| crate::real_gas::entropy_t(cp, t);
        // (a species mixture, stage AS7: γ, h_s and s of the composition of
        // each cell, s with the entropy of mixing)
        let gas = Gas::new(
            den,
            h,
            self.scalars.as_ref().and_then(|s| s.species()),
            None,
        );
        let mut out: Vec<(String, Vec<f64>)> = [
            "mach",
            "sound_speed",
            "compressibility",
            "total_energy",
            "total_enthalpy",
            "entropy",
        ]
        .iter()
        .map(|n| (n.to_string(), Vec::with_capacity(nc)))
        .collect();
        for c in 0..nc {
            let pa = st.p_op + p[c];
            let rho = den.rho[c];
            // a real gas (stage AS4b): c, ψ, h and s of its equation of
            // state (NaN where it has no state)
            let real = cubic.and_then(|g| g.gas_state(pa, t[c]));
            let (sound, psi, hs, s_dep) = match (cubic, real) {
                (Some(_), Some(x)) => (
                    x.sound_speed(cp.at(t[c]), r_gas),
                    x.drho_dp,
                    h.at(t[c]) + x.h_dep,
                    x.s_dep,
                ),
                (Some(_), None) => (f64::NAN, f64::NAN, f64::NAN, f64::NAN),
                (None, _) => (
                    (gas.gamma(c, t[c]) * pa / rho).sqrt(),
                    rho / pa,
                    gas.h(c, t[c]),
                    0.0,
                ),
            };
            let entropy = if cubic.is_some() {
                entropy_t(t[c]) - r_gas * (pa / st.p_op).ln() + s_dep
            } else {
                gas.entropy(c, t[c], pa, st.p_op)
            };
            let values = [
                (2.0 * k[c]).sqrt() / sound,
                sound,
                psi,
                hs - pa / rho + k[c],
                hs + k[c],
                entropy,
            ];
            for (o, v) in out.iter_mut().zip(values) {
                o.1.push(v);
            }
        }
        // the blending factor κ of the shock flux (stage AS3b): the largest
        // of the faces of a cell
        if let Some(sh) = st.shock.as_ref() {
            let d = &self.disc;
            let mut kappa = vec![0.0f64; nc];
            if sh.kappa.len() == d.n_interior {
                for (f, &k) in sh.kappa.iter().enumerate() {
                    for c in [d.owner[f] as usize, d.neighbour[f] as usize] {
                        if c < nc {
                            kappa[c] = kappa[c].max(k);
                        }
                    }
                }
            }
            out.push(("flux_blending".to_string(), kappa));
        }
        // a real gas (stage AS4b): the compressibility factor
        // Z = p/(ρ R T/M), 1 for an ideal gas
        if cubic.is_some() {
            let z = (0..nc)
                .map(|c| (st.p_op + p[c]) / (den.rho[c] * r_gas * t[c]))
                .collect();
            out.push(("compressibility_factor".to_string(), z));
        }
        self.phys.all_speed_fields = Some(std::sync::Arc::new(out));
        Ok(())
    }

    /// The pressure-correction coefficients `cf` of the faces with a
    /// supersonic outflow (stage AS3): zero, since the pressure of such a
    /// face follows its cell (p′_b = p′_P) instead of being given.
    pub(crate) fn compressible_open_faces(&mut self, cf: Buf) -> Result<()> {
        if self
            .compressible
            .as_deref()
            .is_none_or(|st| st.open.is_empty())
        {
            return Ok(());
        }
        if self.all_speed_open_faces_device(cf)? {
            return Ok(());
        }
        let Some(st) = self.compressible.as_deref() else {
            return Ok(());
        };
        let ni = self.disc.n_interior;
        let mut c = self.dev.download(cf)?;
        for &fb in &st.open {
            c[ni + fb] = 0.0;
        }
        self.dev.upload(cf, &c)
    }

    /// The boundary values `w.zero_boundary` of the gradient of the
    /// pressure correction: p′ of the cell on the faces with a supersonic
    /// outflow (`set`), or zero everywhere again.
    pub(crate) fn compressible_open_correction(&mut self, set: bool) -> Result<()> {
        if self
            .compressible
            .as_deref()
            .is_none_or(|st| st.open.is_empty())
        {
            return Ok(());
        }
        if self.all_speed_open_correction_device(set)? {
            return Ok(());
        }
        let Some(st) = self.compressible.as_deref() else {
            return Ok(());
        };
        let ni = self.disc.n_interior;
        let mut v = vec![0.0; self.disc.n_faces - ni];
        if set {
            let pc = self.dev.download(self.w.pc)?;
            for &fb in &st.open {
                v[fb] = pc[self.disc.owner[ni + fb] as usize];
            }
        }
        self.dev.upload(self.w.zero_boundary, &v)
    }

    /// The total energy of the domain Σ V (ρ (h_s + ½|u|²) − p) with the
    /// absolute pressure and h_s from [`crate::energy::H_REF_T`] (J);
    /// `None` without the all-speed form.
    pub(crate) fn total_energy(&mut self) -> Result<Option<f64>> {
        self.total_energy_in(None)
    }

    /// [`Flow::total_energy`] with the cell volumes `volume` (those of the
    /// mesh without them).
    fn total_energy_in(&mut self, volume: Option<&[f64]>) -> Result<Option<f64>> {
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
        let volume = volume.unwrap_or(&self.disc.cell_volume);
        let mut sum = foehncraft_core::exact::ExactSum::new();
        // (a species mixture, stage AS7: h_s(T, Y) of each cell)
        let gas = Gas::new(
            den,
            h,
            self.scalars.as_ref().and_then(|s| s.species()),
            None,
        );
        // (a real gas, stage AS4b: with the departure of its enthalpy)
        let dep = |c: usize| match den.cubic() {
            Some(g) => g
                .gas_state(st.p_op + p[c], t[c])
                .map_or(f64::NAN, |s| s.h_dep),
            None => 0.0,
        };
        for c in 0..nc {
            sum.add(volume[c] * (den.rho[c] * (gas.h(c, t[c]) + dep(c) + k[c]) - (st.p_op + p[c])));
        }
        // (of all ranks)
        Ok(Some(match self.dev.comm() {
            Some(comm) => comm.sum_exact(&sum),
            None => sum.value(),
        }))
    }

    /// The source of the energy equation per cell (W/m³) that makes its
    /// residual the one of the conservative total energy (stage AS2, the
    /// module text), with the fields of this outer iteration: the
    /// convecting mass fluxes `conv` (on a deforming mesh those relative
    /// to the moving faces, stage AS4), the pressure and the velocity
    /// after the pressure correction, the velocity gradients of its start.
    /// `None` without the all-speed form or without an energy equation.
    pub(crate) fn total_energy_source(&mut self, conv: Buf) -> Result<Option<EnergySource>> {
        if self.compressible.is_none() || self.density.is_none() {
            return Ok(None);
        }
        // the face loop on the device (GPU plan G1d): only its sum per
        // cell, its ledger parts per boundary face and, where the time
        // terms, the step per cell or the shock flux need them, K, p and T
        // cross to the host
        let on_dev = self.energy_source_on_device();
        let need = self.density_time.is_some()
            || self
                .compressible
                .as_deref()
                .and_then(|st| st.shock.as_ref())
                .is_some_and(|sh| sh.faces != 0);
        let faces = if on_dev {
            let phi = self.scalars.as_ref().and_then(|s| s.energy_phi());
            if phi.is_none() {
                return Ok(None);
            }
            let kinetic =
                need || (self.density_time.is_none() && self.local_step_kinetic().is_some());
            self.energy_source_faces(conv, kinetic)?
        } else {
            None
        };
        // (with the halo: the shock flux of a face between two ranks,
        // stage AS4d)
        let t = match (&faces, self.scalars.as_ref().and_then(|s| s.energy_phi())) {
            (Some(_), Some(phi)) if need => self.dev.download_with_halo(phi)?,
            (Some(_), _) => Vec::new(),
            (None, _) => match self.fluid_temperature_with_halo()? {
                Some(t) => t,
                None => return Ok(None),
            },
        };
        let (nc, ni, nf) = (self.disc.n_cells, self.disc.n_interior, self.disc.n_faces);
        let host = faces.is_none();
        let m = if host {
            self.dev.download(conv)?
        } else {
            Vec::new()
        };
        let p = if host || need {
            self.dev.download_with_halo(self.f.p)?
        } else {
            Vec::new()
        };
        // (a deforming mesh: the pressure work of the moving boundary faces
        // in the time terms takes it too, GPU plan G3)
        let pb = if host || (need && self.grid.is_some()) {
            self.dev.download(self.f.pb)?
        } else {
            Vec::new()
        };
        let mu = if host {
            self.dev.download(self.dev.face_viscosity())?
        } else {
            Vec::new()
        };
        let (fu, fb, fg) = (self.f.u, self.f.ub, self.f.grad_u);
        let mut u = Vec::with_capacity(3);
        let mut ub = Vec::with_capacity(3);
        // g[i][j] = ∂u_i/∂x_j
        let mut g = Vec::with_capacity(3);
        if host {
            for (c, b) in fu.all().into_iter().zip(fb.all()) {
                u.push(self.dev.download_with_halo(c)?);
                ub.push(self.dev.download(b)?);
            }
            for b in fg {
                g.push([
                    self.dev.download_with_halo(b.x)?,
                    self.dev.download_with_halo(b.y)?,
                    self.dev.download_with_halo(b.z)?,
                ]);
            }
        }
        // a real gas (stage AS4b): the temperature of the boundary faces
        // (the departure of the enthalpy of an inflow)
        let real = self.density.as_deref().and_then(|d| d.cubic());
        let tb = match real {
            Some(_) => self.fluid_boundary_temperature(&t)?,
            None => Vec::new(),
        };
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
        // a species mixture (stage AS7): the fractions of the old levels,
        // with which the energy equation stores h_s(T, Y) (D150 for
        // mixtures)
        let y_old = match (self.density_time, self.scalars.as_ref()) {
            (Some(_), Some(sc)) => sc.species_old_levels(self.dev.as_mut())?,
            _ => None,
        };
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(None);
        };
        let link = self.scalars.as_ref().and_then(|s| s.species());
        let gas = st
            .enthalpy
            .as_ref()
            .map(|h| Gas::new(den, h, link, y_old.as_ref()));
        let d = &self.disc;
        // the kinetic energy on the faces takes the scheme of the enthalpy
        // (stage AS3): with the linear-upwind scheme of the energy equation
        // the limited linear reconstruction of the upwind cell, so that the
        // total enthalpy h + K of a face is one reconstruction and a
        // uniform total enthalpy stays uniform to second order; with the
        // upwind scheme the value of the upwind cell
        let second = self.settings.energy.scheme != Scheme::Upwind;
        let (mut faces, kc) = match faces {
            Some(mut x) => {
                let kc = x.kc.take().unwrap_or_default();
                (Some(x), kc)
            }
            None => {
                let kin =
                    |c: usize| 0.5 * (u[0][c] * u[0][c] + u[1][c] * u[1][c] + u[2][c] * u[2][c]);
                (None, (0..u[0].len()).map(kin).collect::<Vec<f64>>())
            }
        };
        let recon = if second && host {
            let kf: Vec<f64> = (0..nf)
                .map(|f| {
                    if f < ni {
                        let w = d.weight[f];
                        w * kc[d.owner[f] as usize] + (1.0 - w) * kc[d.neighbour[f] as usize]
                    } else {
                        let b = f - ni;
                        0.5 * (ub[0][b] * ub[0][b] + ub[1][b] * ub[1][b] + ub[2][b] * ub[2][b])
                    }
                })
                .collect();
            Some(reconstruction_with_halo(
                self.dev.as_mut(),
                st.scratch,
                d,
                &kc,
                &kf,
                st.limiter,
            )?)
        } else {
            None
        };
        // K of cell `c` at face `f` (a halo cell with the reconstruction
        // of its rank, stage AS4d)
        let k_at = |c: usize, f: usize| match &recon {
            Some((grad, phi)) => kc[c] + phi[c] * slope(d, grad, c, f),
            None => kc[c],
        };
        // a real gas (stage AS4b): the departure h − h^ig of the enthalpy
        // per cell (with the halo) and boundary face, and c_p/c_p^ig per
        // cell. The temperature equation stores and convects h_s(T) (its
        // h-form correction, D150) with the c_p of the real gas in its
        // heat capacity flux; the departure is stored and convected here,
        // so that the residual is that of the total energy of the real
        // gas. On a face the departure is that of the upwind temperature
        // at the reconstructed pressure: the second-order part of the
        // temperature (the deferred correction of the energy scheme) comes
        // with the real c_p already, so h_s + (h − h^ig) of the face is
        // the real enthalpy of the reconstructed state to second order
        let dep = match real {
            Some(gas) => Some(departure(
                gas,
                den.specific_heat(),
                d,
                st.p_op,
                (&p, &pb),
                (&t, &tb),
            )?),
            None => None,
        };
        let recon_p = match (&dep, second) {
            (Some(_), true) => {
                let pf: Vec<f64> = (0..nf)
                    .map(|f| {
                        if f < ni {
                            let w = d.weight[f];
                            w * p[d.owner[f] as usize] + (1.0 - w) * p[d.neighbour[f] as usize]
                        } else {
                            pb[f - ni]
                        }
                    })
                    .collect();
                Some(reconstruction_with_halo(
                    self.dev.as_mut(),
                    st.scratch,
                    d,
                    &p,
                    &pf,
                    st.limiter,
                )?)
            }
            _ => None,
        };
        let h_at = |c: usize, f: usize| match (&dep, &recon_p, real) {
            (Some(x), Some((grad, phi)), Some(gas)) => {
                let pf = st.p_op + p[c] + phi[c] * slope(d, grad, c, f);
                gas.gas_state(pf, t[c]).map_or(x.cell[c], |s| s.h_dep)
            }
            (Some(x), ..) => x.cell[c],
            _ => 0.0,
        };
        let mut q = vec![0.0; nc];
        // what a face gives its owner and its neighbour: the cells add
        // them in the order of their faces ([`add_by_cell`])
        let mut out = vec![0.0; nf];
        let mut into = vec![0.0; ni];
        // the parts of the source for the ledger (stage AS4)
        let mut parts = EnergyParts {
            wall_work: vec![0.0; nf - ni],
            kinetic_flow: vec![0.0; nf - ni],
            viscous_work: vec![0.0; nf - ni],
            departure_flow: if dep.is_some() {
                vec![0.0; nf - ni]
            } else {
                Vec::new()
            },
            ..Default::default()
        };
        let (mut p_storage, mut k_storage, mut h_levels, mut d_storage) = (
            foehncraft_core::exact::ExactSum::new(),
            foehncraft_core::exact::ExactSum::new(),
            foehncraft_core::exact::ExactSum::new(),
            foehncraft_core::exact::ExactSum::new(),
        );
        let (xc, sf) = (&d.cell_centroid, &d.face_area);
        if let Some(x) = faces.as_mut() {
            q = std::mem::take(&mut x.q);
            parts.viscous_work = std::mem::take(&mut x.viscous_work);
            parts.kinetic_flow = std::mem::take(&mut x.kinetic_flow);
        }
        for f in (0..nf).filter(|_| host) {
            let o = d.owner[f] as usize;
            let s = [sf.x[f], sf.y[f], sf.z[f]];
            if f < ni {
                let n = d.neighbour[f] as usize;
                let w = d.weight[f];
                // the kinetic energy carried by the flux, from the upwind
                // cell, in the form Σ ṁ (K_f − K_P)
                let (ko, kn) = (kc[o], kc[n]);
                let kf = if m[f] >= 0.0 { k_at(o, f) } else { k_at(n, f) };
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
                out[f] = work - m[f] * (kf - ko);
                into[f] = -work + m[f] * (kf - kn);
                if let Some(x) = &dep {
                    let hf = if m[f] >= 0.0 { h_at(o, f) } else { h_at(n, f) };
                    out[f] -= m[f] * (hf - x.cell[o]);
                    into[f] += m[f] * (hf - x.cell[n]);
                }
            } else {
                // a boundary face: the kinetic energy of an inflow is that
                // of the boundary velocity; the viscous work is that of the
                // shear stress μ Δu_t |S|²/(d·S) on the boundary velocity
                // (the work of a moving wall on the gas)
                let b = f - ni;
                let vb = [ub[0][b], ub[1][b], ub[2][b]];
                let ko = kc[o];
                let kf = if m[f] >= 0.0 {
                    k_at(o, f)
                } else {
                    0.5 * (vb[0] * vb[0] + vb[1] * vb[1] + vb[2] * vb[2])
                };
                // (only where the momentum row has a wall stress: a symmetry
                // or wedge plane and an outlet carry none, and the boundary
                // velocity lags the pressure correction)
                let mut work = 0.0;
                if self.bc.mom_kind[b] == MOM_FIXED {
                    let s2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
                    let du = [vb[0] - u[0][o], vb[1] - u[1][o], vb[2] - u[2][o]];
                    let dn = (du[0] * s[0] + du[1] * s[1] + du[2] * s[2]) / s2;
                    for i in 0..3 {
                        work += mu[f] * d.dgeo[f] * (du[i] - dn * s[i]) * vb[i];
                    }
                }
                out[f] = work - m[f] * (kf - ko);
                parts.viscous_work[b] = work;
                parts.kinetic_flow[b] = -m[f] * kf;
                if let Some(x) = &dep {
                    let hf = if m[f] >= 0.0 { h_at(o, f) } else { x.face[f] };
                    out[f] -= m[f] * (hf - x.cell[o]);
                    parts.departure_flow[b] = -m[f] * hf;
                }
            }
        }
        if host {
            add_by_cell(d, &mut q, &out, &into);
        }
        // the time terms: V ∂p/∂t − ρ V ∂K/∂t and the products of the
        // changes of ρ and of h + K over the levels
        if let (Some((a, dt)), Some(l), Some(old), Some(h), Some(t_old)) = (
            self.density_time,
            st.levels.as_ref(),
            den.old.as_ref(),
            gas.as_ref(),
            t_old.as_ref(),
        ) {
            // the coefficients of the levels n and n − 1 (a holds −a₁, −a₂)
            let b = [-a[1], -a[2]];
            // a deforming mesh (stage AS4): every level with its own volume
            let moving = self
                .grid
                .as_deref()
                .filter(|g| g.rate.len() == nf && g.old_volumes()[0].len() >= nc);
            // a real gas (stage AS4b): the departure at the old levels, and
            // h + (h − h^ig) in the products of the levels
            let dep_old = match (&dep, real) {
                (Some(_), Some(gas)) => Some(departure_levels(gas, st.p_op, &l.p, t_old, &b, nc)?),
                _ => None,
            };
            // (a species mixture, stage AS7: h_s(T, Y) with the
            // composition of each level)
            let hr = |c: usize, x: f64| match &dep {
                Some(dx) => h.h(c, x) + dx.cell[c],
                None => h.h(c, x),
            };
            let hr_old = |i: usize, c: usize, x: f64| match &dep_old {
                Some(o) => h.h_old(i, c, x) + o[i][c],
                None => h.h_old(i, c, x),
            };
            match moving {
                None => {
                    for c in 0..nc {
                        let k0 = kc[c];
                        let h0 = hr(c, t[c]);
                        let mut dp = a[0] * p[c];
                        let mut dk = a[0] * k0;
                        let mut cross = 0.0;
                        let mut mk = a[0] * den.rho[c] * k0;
                        let mut cross_h = 0.0;
                        for (i, &bi) in b.iter().enumerate() {
                            if bi == 0.0 {
                                continue;
                            }
                            dp += bi * l.p[i][c];
                            dk += bi * l.k[i][c];
                            cross += bi
                                * (den.rho[c] - old[i][c])
                                * (hr_old(i, c, t_old[i][c]) - h0 + l.k[i][c] - k0);
                            mk += bi * old[i][c] * l.k[i][c];
                            cross_h += bi
                                * (den.rho[c] - old[i][c])
                                * (h.h_old(i, c, t_old[i][c]) - h.h(c, t[c]));
                        }
                        let v = d.cell_volume[c];
                        q[c] += v * (dp - den.rho[c] * dk + cross) / dt;
                        p_storage.add(v * dp / dt);
                        k_storage.add(v * mk / dt);
                        h_levels.add(v * cross_h / dt);
                        // the storage of the departure, ρ V ∂(h − h^ig)/∂t,
                        // and d(M (h − h^ig))/dt for the ledger
                        if let (Some(x), Some(o)) = (&dep, &dep_old) {
                            let (mut dh, mut mh) =
                                (a[0] * x.cell[c], a[0] * den.rho[c] * x.cell[c]);
                            for (i, &bi) in b.iter().enumerate() {
                                if bi != 0.0 {
                                    dh += bi * o[i][c];
                                    mh += bi * old[i][c] * o[i][c];
                                }
                            }
                            q[c] -= v * den.rho[c] * dh / dt;
                            d_storage.add(v * mh / dt);
                        }
                    }
                }
                Some(g) => {
                    // d(pV)/dt − Σ p_f Ḟ_f, the storage of −pV less the work
                    // of the pressure on the moving faces: with the space
                    // conservation law Σ Ḟ_f = dV/dt it is
                    // Σ_i b_i V^i (p^i − p)/Δt − Σ (p_f − p) Ḟ_f, and the
                    // operating pressure drops out. The masses of the
                    // levels are ρ^i V^i.
                    let v_old = g.old_volumes();
                    for c in 0..nc {
                        let k0 = kc[c];
                        let h0 = hr(c, t[c]);
                        let mass = den.rho[c] * d.cell_volume[c];
                        let mut dpv = 0.0;
                        let mut dk = a[0] * k0;
                        let mut cross = 0.0;
                        let mut mk = a[0] * mass * k0;
                        let mut cross_h = 0.0;
                        for (i, &bi) in b.iter().enumerate() {
                            if bi == 0.0 {
                                continue;
                            }
                            let mass_i = old[i][c] * v_old[i][c];
                            dpv += bi * v_old[i][c] * (l.p[i][c] - p[c]);
                            dk += bi * l.k[i][c];
                            cross += bi
                                * (mass - mass_i)
                                * (hr_old(i, c, t_old[i][c]) - h0 + l.k[i][c] - k0);
                            mk += bi * mass_i * l.k[i][c];
                            cross_h +=
                                bi * (mass - mass_i) * (h.h_old(i, c, t_old[i][c]) - h.h(c, t[c]));
                        }
                        q[c] += (dpv - mass * dk + cross) / dt;
                        p_storage.add(dpv / dt);
                        k_storage.add(mk / dt);
                        h_levels.add(cross_h / dt);
                        // the storage of the departure (stage AS4b)
                        if let (Some(x), Some(o)) = (&dep, &dep_old) {
                            let (mut dh, mut mh) = (a[0] * x.cell[c], a[0] * mass * x.cell[c]);
                            for (i, &bi) in b.iter().enumerate() {
                                if bi != 0.0 {
                                    dh += bi * o[i][c];
                                    mh += bi * old[i][c] * v_old[i][c] * o[i][c];
                                }
                            }
                            q[c] -= mass * dh / dt;
                            d_storage.add(mh / dt);
                        }
                    }
                    out.fill(0.0);
                    into.fill(0.0);
                    for (f, &rate) in g.rate.iter().enumerate() {
                        if rate == 0.0 {
                            continue;
                        }
                        let o = d.owner[f] as usize;
                        if f < ni {
                            let n = d.neighbour[f] as usize;
                            let w = d.weight[f];
                            let pf = w * p[o] + (1.0 - w) * p[n];
                            // (the storage of pV of the ledger: with the
                            // absolute pressure of the cell, p dV/dt as
                            // the sum of its swept volumes; a periodic
                            // face belongs to its owner alone)
                            out[f] = -((pf - p[o]) * rate);
                            if o < nc {
                                p_storage.add((st.p_op + p[o]) * rate);
                            }
                            if f < d.periodic {
                                into[f] = (pf - p[n]) * rate;
                                if n < nc {
                                    p_storage.add(-(st.p_op + p[n]) * rate);
                                }
                            }
                        } else {
                            out[f] = -((pb[f - ni] - p[o]) * rate);
                            p_storage.add((st.p_op + p[o]) * rate);
                            parts.wall_work[f - ni] = -(st.p_op + pb[f - ni]) * rate;
                        }
                    }
                    add_by_cell(d, &mut q, &out, &into);
                }
            }
        }
        // a steady run with the step per cell (step 33, stage AS9a): the
        // pseudo-time storage of the kinetic energy, −ρ V (K − Kᵏ)/Δτ_P,
        // so that the energy row stores the total enthalpy (zero at
        // convergence)
        if self.density_time.is_none()
            && let Some((k0, inv)) = self.local_step_kinetic()
        {
            for c in 0..nc.min(k0.len()).min(inv.len()) {
                let mass = den.rho[c] * d.cell_volume[c];
                let dk = (kc[c] - k0[c]) * inv[c];
                if dk.is_finite() {
                    q[c] -= mass * dk;
                    k_storage.add(mass * dk);
                }
            }
        }
        // the energy part of the shock flux (stage AS3b)
        let shock = self.shock_energy(&t, &p, &kc, &mut q, dep.as_ref());
        let mut source = foehncraft_core::exact::ExactSum::new();
        let mut exchange = foehncraft_core::exact::ExactSum::new();
        for &x in &q {
            source.add(x);
            exchange.add(x.abs());
        }
        // (the sums of the ledger are those of all ranks, stage AS4d)
        let sums = [source, exchange, p_storage, k_storage, h_levels, d_storage];
        let sums = match self.dev.comm() {
            Some(comm) => comm.sum_exact_many(&sums),
            None => sums.iter().map(|s| s.value()).collect(),
        };
        parts.source = sums[0];
        parts.exchange = sums[1];
        parts.pressure_storage = sums[2];
        parts.kinetic_storage = sums[3];
        parts.enthalpy_levels = sums[4];
        parts.departure_storage = sums[5];
        if let Some(st) = self.compressible.as_deref_mut() {
            st.parts = Some(parts);
        }
        for (x, v) in q.iter_mut().zip(&self.disc.cell_volume) {
            *x /= v;
        }
        Ok(Some((q, shock, dep.map(|x| x.capacity))))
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
        // a real gas (stage AS4b): along its isentrope, dT = (∂T/∂p)_s dp
        // with Heun's step (the slope at the old and at the predicted
        // state); where the equation has no state the temperature stays
        // and the density refresh stops the run (CMP009)
        if let Some(gas) = den.cubic() {
            let cp = den.specific_heat();
            let slope = |pa: f64, tc: f64| {
                gas.gas_state(pa, tc)
                    .map(|s| s.isentropic_dt_dp(cp.at(tc)))
                    .filter(|x| x.is_finite())
            };
            for c in 0..self.disc.n_cells {
                let new = p_op + p[c];
                let dp = alpha_p * pc[c];
                let old = new - dp;
                if old > 0.0 && new > 0.0 {
                    let Some(k1) = slope(old, t[c]) else {
                        continue;
                    };
                    let guess = t[c] + k1 * dp;
                    if let Some(k2) = slope(new, guess).filter(|_| guess > 0.0) {
                        t[c] += 0.5 * (k1 + k2) * dp;
                    }
                }
            }
            return self.dev.upload(phi, &t);
        }
        // (a species mixture, stage AS7: γ of the composition of the cell,
        // frozen over the correction)
        let link = self.scalars.as_ref().and_then(|s| s.species());
        let h = self
            .compressible
            .as_deref()
            .and_then(|st| st.enthalpy.as_ref());
        let gas = h.map(|h| Gas::new(den, h, link, None));
        for c in 0..self.disc.n_cells {
            let new = p_op + p[c];
            let old = new - alpha_p * pc[c];
            if old > 0.0 && new > 0.0 {
                let gamma = match &gas {
                    Some(g) => g.gamma(c, t[c]),
                    None => den.gamma(t[c]),
                };
                t[c] *= (new / old).powf((gamma - 1.0) / gamma);
            }
        }
        self.dev.upload(phi, &t)
    }

    /// The cell densities before the density refresh of a pressure
    /// correction, for [`Flow::compressible_momentum`] (`None` outside a
    /// time step of the all-speed form).
    pub(crate) fn compressible_momentum_density(&mut self) -> Result<Option<DensityBefore>> {
        if self.compressible.is_none() || self.density_time.is_none() || self.density.is_none() {
            return Ok(None);
        }
        // (one rank, a mesh at rest: a copy on the device, GPU plan G1b)
        if let Some(b) = self.all_speed_density_before()? {
            return Ok(Some(DensityBefore::Device(b)));
        }
        Ok(self
            .density
            .as_deref()
            .map(|d| DensityBefore::Host(d.rho.clone())))
    }

    /// In a time step (stage AS4c): the pressure correction has changed
    /// the density of the cells from `before` to ρ, and the time term of
    /// the momentum rows, τ_P = a₀ ρ_P V_P/Δt, holds the density. With the
    /// new density the corrected row is
    /// (a_P + τ_P ρ′/ρ) u = a_P u* − V ∇p′ (+ the neighbours of the
    /// corrector), so the velocity of the corrector, u* − D ∇p′, is
    /// divided by 1 + σ ρ′/ρ with the share σ = τ_P D_P/V_P of the time
    /// term in the row (D the coefficient of the corrector, `w.dc`). A
    /// small time step has σ = 1: the cell keeps its momentum ρu, as the
    /// momentum equation asks, instead of its velocity.
    ///
    /// Without this the velocity lags the density by one outer iteration,
    /// and the kinetic energy of the total-energy equation with it: the
    /// temperature answers a density error δρ/ρ with (γ − 1) M² δρ/ρ, the
    /// next pressure correction answers the temperature, and above a Mach
    /// number of 1.1 the outer iterations of a small time step grow (by a
    /// factor 2.3 each at Mach 2).
    pub(crate) fn compressible_momentum(&mut self, before: Option<DensityBefore>) -> Result<()> {
        let (Some(before), Some((a, dt))) = (before, self.density_time) else {
            return Ok(());
        };
        let before = match before {
            DensityBefore::Device(b) => return self.all_speed_momentum_device(b, a[0], dt),
            DensityBefore::Host(v) => v,
        };
        let Some(den) = self.density.as_deref() else {
            return Ok(());
        };
        let d = self.dev.download(self.w.dc)?;
        let nc = self.disc.n_cells;
        let factor: Vec<f64> = (0..nc)
            .map(|c| {
                let f = 1.0 + a[0] * d[c] / dt * (den.rho[c] - before[c]);
                // (a density that falls to a fraction of itself in one
                // correction: the run is about to fail, CMP003)
                if f > 0.1 && f.is_finite() {
                    1.0 / f
                } else {
                    1.0
                }
            })
            .collect();
        for b in self.f.u.all() {
            let mut u = self.dev.download(b)?;
            for (u, f) in u.iter_mut().zip(&factor) {
                *u *= f;
            }
            self.dev.upload(b, &u)?;
        }
        Ok(())
    }

    /// The face densities of the all-speed form above [`UPWIND_MACH`]
    /// (stage AS3), from the cell and face densities of the last refresh:
    /// on a face whose Mach number M = |ṁ|/(ρ |S| c) is above it (ṁ
    /// relative to the face on a deforming mesh),
    ///
    /// ```text
    /// ρ_f = ρ̄_f + (1 − (M_c/M)²) (ρ_u + φ_u ∇ρ_u·(x_f − x_u) − ρ̄_f) ,
    /// ```
    ///
    /// with ρ̄ the interpolated density, u the upwind cell of the mass flux,
    /// ∇ρ the Green–Gauss gradient of the interpolated face values and φ
    /// the limiter of the cell. The continuity of a supersonic flow is
    /// then discretised upwind, as its type asks; with central densities
    /// the pressure equation loses its diagonal dominance there and
    /// shocks wiggle. `None` when no face is that fast: the densities
    /// stay those of stage 7c, bit for bit.
    ///
    /// With `on_device` (one rank, a mesh at rest, the cell and face
    /// densities of this refresh on the device already, GPU plan G1c) the
    /// Mach numbers are tested on the device first: a flow without such a
    /// face downloads no mass flux.
    pub(crate) fn compressible_face_density(
        &mut self,
        on_device: bool,
    ) -> Result<Option<Vec<f64>>> {
        if self.compressible.is_none() || self.density.is_none() {
            return Ok(None);
        }
        if on_device {
            let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref())
            else {
                return Ok(None);
            };
            let (nc, nf) = (self.disc.n_cells, self.disc.n_faces);
            let rho = &den.rho;
            if st.gamma.len() < rho.len() || den.rho_face.len() < nf {
                return Ok(None);
            }
            let sound: Vec<f64> = (0..nc)
                .map(|c| (st.gamma[c] * st.p_abs[c] / rho[c]).sqrt())
                .collect();
            if !self.all_speed_mach_any(&sound, UPWIND_MACH)? {
                if let Some(st) = self.compressible.as_deref_mut() {
                    (st.upwind_faces, st.limited_faces) = (0, 0);
                }
                return Ok(None);
            }
        }
        let mut m = self.dev.download(self.f.mass_flux)?;
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(None);
        };
        let d = &self.disc;
        let (nc, ni, nf) = (d.n_cells, d.n_interior, d.n_faces);
        let rho = &den.rho;
        if st.gamma.len() < rho.len() || m.len() < nf || den.rho_face.len() < nf {
            return Ok(None);
        }
        // a deforming mesh (stage AS4): the Mach number and the upwind cell
        // of a face are those of the flow relative to it
        if let Some(r) = relative_flux(self.grid.as_deref(), &m, &den.rho_face) {
            m = r;
        }
        let sound = |c: usize| (st.gamma[c] * st.p_abs[c] / rho[c]).sqrt();
        let area = |f: usize| {
            let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
            (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
        };
        // the share of the upwind value per interior face
        let mut share = vec![0.0; ni];
        let mut any = false;
        for f in 0..ni {
            let (o, n) = (d.owner[f] as usize, d.neighbour[f] as usize);
            let w = d.weight[f];
            let c = w * sound(o) + (1.0 - w) * sound(n);
            let mach = m[f].abs() / (den.rho_face[f] * area(f) * c);
            if mach > UPWIND_MACH {
                share[f] = 1.0 - (UPWIND_MACH / mach).powi(2);
                any = true;
            }
        }
        // (on several ranks every rank takes the same way: the
        // reconstruction is collective, stage AS4d)
        if let Some(comm) = self.dev.comm() {
            any = comm.max(if any { 1.0 } else { 0.0 }) > 0.0;
        }
        if !any {
            if let Some(st) = self.compressible.as_deref_mut() {
                (st.upwind_faces, st.limited_faces) = (0, 0);
            }
            return Ok(None);
        }
        let (grad, phi) = reconstruction_with_halo(
            self.dev.as_mut(),
            st.scratch,
            d,
            rho,
            &den.rho_face,
            st.limiter,
        )?;
        let to_face = |c: usize, f: usize| slope(d, &grad, c, f);
        let mut out = den.rho_face.clone();
        // (the counts: every face once, on the rank of its owner)
        let (mut upwind, mut limited) = (0, 0);
        for f in 0..ni {
            if share[f] == 0.0 {
                continue;
            }
            let u = if m[f] >= 0.0 {
                d.owner[f]
            } else {
                d.neighbour[f]
            } as usize;
            let value = rho[u] + phi[u] * to_face(u, f);
            out[f] += share[f] * (value - out[f]);
            if (d.owner[f] as usize) < nc {
                upwind += 1;
                if phi[u] < 0.99 {
                    limited += 1;
                }
            }
        }
        if let Some(st) = self.compressible.as_deref_mut() {
            (st.upwind_faces, st.limited_faces) = (upwind, limited);
        }
        Ok(Some(out))
    }

    /// Adds the compressibility terms to the pressure-correction rows in
    /// `w.pval` for the predicted fluxes `m`: the storage term
    /// ψ V a₀/Δt on the diagonal (in a time step) and the convection term
    /// Σ ±ṁ (ψ/ρ)_u p′_u, upwind (on a deforming mesh with the flux
    /// relative to the moving faces and the volume of the new level,
    /// stage AS4). Returns whether the all-speed form is on (the matrix is
    /// then not symmetric).
    pub(crate) fn compressible_rows(&mut self, m: Buf) -> Result<bool> {
        self.compressible_rows_in(self.w.pval, m)
    }

    /// [`Flow::compressible_rows`] for the pressure matrix `pval` (the
    /// coupled algorithm has two: the continuity row and the pressure
    /// block of its preconditioner).
    pub(crate) fn compressible_rows_in(&mut self, pval: Buf, m: Buf) -> Result<bool> {
        // the all-speed form always has the variable density of stage 7c
        if self.compressible.is_none() || self.density.is_none() {
            return Ok(false);
        }
        // (one rank, a mesh at rest: on the device, GPU plan G1b)
        if self.all_speed_rows_device(pval, m)? {
            return Ok(true);
        }
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(false);
        };
        let mut val = self.dev.download(pval)?;
        let absolute = self.dev.download(m)?;
        // a deforming mesh (stage AS4): the continuity holds Σ (ṁ − ρ_f Ḟ_f),
        // so the density of a face is carried by the flux relative to it
        let relative = relative_flux(self.grid.as_deref(), &absolute, &den.rho_face);
        let flux = relative.as_deref().unwrap_or(&absolute);
        let d = &self.disc;
        let (nc, ni) = (d.n_cells, d.n_interior);
        let rho = &den.rho;
        let storage = self.density_time.map(|(a, dt)| a[0] / dt);
        // the step per cell of a steady run (stage AS9a): ψ V/Δτ_P
        let local = if storage.is_none() {
            self.local_step_storage()
        } else {
            None
        };
        let inv_p = &st.inv_p;
        // the shock flux (stage AS3b): k (ρ_P − ρ_N) with ρ′ = ψ p′
        let shock = st
            .shock
            .as_ref()
            .filter(|sh| sh.k.len() == ni)
            .map(|sh| sh.k.as_slice());
        let mut dominance: f64 = 0.0;
        for c in 0..nc {
            let mut diag = match (storage, local) {
                // ψ V a₀/Δt with the isentropic ψ = ρ/(γ (p_op + p))
                (Some(s), _) => s * d.cell_volume[c] * rho[c] * inv_p[c],
                (None, Some(l)) => {
                    l.get(c).copied().unwrap_or(0.0) * d.cell_volume[c] * rho[c] * inv_p[c]
                }
                (None, None) => 0.0,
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
                let other = if is_nb { d.owner[f] } else { d.neighbour[f] } as usize;
                if out > 0.0 {
                    diag += out * inv_p[c];
                } else {
                    val[pos] += out * inv_p[other];
                }
                if let Some(k) = shock
                    && k[f] > 0.0
                {
                    diag += k[f] * rho[c] * inv_p[c];
                    val[pos] -= k[f] * rho[other] * inv_p[other];
                }
                off += val[pos].abs();
                j += 1;
            }
            let pos = d.sell.pos(c, 0);
            val[pos] += diag;
            dominance = dominance.max(off / val[pos].abs().max(f64::MIN_POSITIVE));
        }
        // a face with a supersonic outflow (stage AS3): its density
        // follows the pressure of its cell
        for &fb in &st.open {
            let c = d.owner[ni + fb] as usize;
            if c < nc && flux[ni + fb] > 0.0 {
                val[d.sell.pos(c, 0)] += flux[ni + fb] * inv_p[c];
            }
        }
        self.dev.upload(pval, &val)?;
        // on several ranks (stage AS4d) the largest ratio of all ranks, so
        // that every rank takes the same preconditioner
        if let Some(comm) = self.dev.comm() {
            dominance = comm.max(dominance);
        }
        if let Some(st) = self.compressible.as_deref_mut() {
            st.flux = absolute;
            st.relative = relative;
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
        // (a time step keeps its hierarchy for `[solver] amg_rebuild` steps)
        if self.transient || self.settings.algorithm(false) != Algorithm::Coupled {
            return Ok(false);
        }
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
        // (the change over all ranks: they keep or rebuild together)
        let comm = self.dev.comm();
        let change = crate::coupled::matrix_change(&cur, old, None, &[], comm.as_ref());
        Ok(old.len() != cur.len() || change > reuse)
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
            st.multigrid = Hierarchy::None;
            st.setup_matrix = None;
            st.jacobi_solves += 1;
            return Ok(Preconditioner::Jacobi);
        }
        if !rebuild {
            match st.multigrid {
                Hierarchy::Ready => return Ok(Preconditioner::Amg),
                m if m.jacobi() => return Ok(Preconditioner::Jacobi),
                _ => {}
            }
        }
        self.compressible_setup()
    }

    /// Sets up the multigrid of the symmetric part of `w.pval`: the
    /// multigrid, or Jacobi until the next rebuild point when the setup
    /// fails.
    fn compressible_setup(&mut self) -> Result<Preconditioner> {
        let t = std::time::Instant::now();
        let amg = self.settings.pressure.amg.clone();
        let ok = self.dev.amg_setup_slot(0, self.w.pval, &amg, true).is_ok();
        // the matrix of the setup: the steady coupled algorithm compares
        // later matrices with it, and a restart file holds it, so that
        // the hierarchy of the run that continues is the same (stage AS4c)
        let kept = if ok {
            Some(self.dev.download(self.w.pval)?)
        } else {
            None
        };
        self.timings.amg_setup += t.elapsed().as_secs_f64();
        if let Some(st) = self.compressible.as_deref_mut() {
            st.multigrid = if ok {
                Hierarchy::Ready
            } else {
                Hierarchy::Failed
            };
            st.fallbacks += usize::from(!ok);
            st.setup_matrix = kept;
            st.amg = ok;
        }
        if ok {
            self.amg_setups += 1;
            Ok(Preconditioner::Amg)
        } else {
            self.dev.amg_select(0)?;
            Ok(Preconditioner::Jacobi)
        }
    }

    /// The budget of the trial of the Jacobi preconditioner before the
    /// solve (stage AS5): at a rebuild point (or when no hierarchy has
    /// been chosen since the storage term ruled the matrix) with
    /// `[solver.pressure] preconditioner = "amg"`, [`MULTIGRID_COST`]
    /// times the iterations per solve of the multigrid since the last
    /// measurement, [`TRIAL_ITERATIONS`] before the first, at most
    /// `limit`. `None`: no trial.
    fn compressible_trial(&mut self, rebuild: bool, limit: usize) -> Option<usize> {
        if self.settings.pressure.preconditioner != Preconditioner::Amg {
            return None;
        }
        let st = self.compressible.as_deref_mut()?;
        if st.dominance <= JACOBI_DOMINANCE || !(rebuild || st.multigrid == Hierarchy::None) {
            return None;
        }
        // the measurement of the multigrid since the last rebuild point
        // (the iterations are those of all ranks: every rank decides
        // alike)
        if st.interval.0 > 0 {
            st.measured = st.interval.1 as f64 / st.interval.0 as f64;
            st.interval = (0, 0);
        }
        let budget = if st.measured > 0.0 {
            (MULTIGRID_COST * st.measured).ceil() as usize
        } else {
            TRIAL_ITERATIONS
        };
        Some(budget.clamp(1, limit.max(1)))
    }

    /// The pressure solve of the all-speed form in SIMPLEC and PISO
    /// (stage AS5): `w.pval` p′ = `w.prhs` into `w.pc` (which holds the
    /// start value) with BiCGStab to the relative tolerance `tol`, the
    /// preconditioner chosen by the solver (see the module
    /// documentation); `rebuild`: a rebuild point of the hierarchy.
    /// Returns the iterations of all preconditioners.
    pub(crate) fn compressible_solve(
        &mut self,
        tol: f64,
        limit: usize,
        rebuild: bool,
    ) -> Result<usize> {
        let (val, rhs, x) = (self.w.pval, self.w.prhs, self.w.pc);
        match self.compressible_trial(rebuild, limit) {
            Some(budget) => {
                let jacobi = Preconditioner::Jacobi;
                let (it, r0) = self.dev.solve(val, rhs, x, jacobi, false, tol, budget)?;
                self.compressible_continue(jacobi, (it, r0), budget, tol, limit, true)
            }
            None => {
                let pc = self.compressible_preconditioner(rebuild)?;
                let (it, r0) = self.dev.solve(val, rhs, x, pc, false, tol, limit)?;
                self.compressible_continue(pc, (it, r0), limit, tol, limit, false)
            }
        }
    }

    /// The residual ‖b − A x‖ of `w.pval` x = `w.prhs` at the iterate
    /// `w.pc` (over all cells of all ranks; `x` is left as it is).
    fn pressure_residual_at(&mut self, pc: Preconditioner) -> Result<f64> {
        let (val, rhs, x) = (self.w.pval, self.w.prhs, self.w.pc);
        Ok(self.dev.solve(val, rhs, x, pc, false, 1.0, 0)?.1)
    }

    /// Keeps the iterate `x` as the best one of a solve (`save`), or takes
    /// the best one back into `x`.
    fn compressible_keep(&mut self, x: Buf, save: bool) -> Result<()> {
        let n = self.disc.n_cells;
        let kept = match self.compressible.as_deref().and_then(|st| st.best) {
            Some(b) => b,
            None => {
                let b = self.dev.alloc(n)?;
                if let Some(st) = self.compressible.as_deref_mut() {
                    st.best = Some(b);
                }
                b
            }
        };
        if save {
            self.dev.copy(x, kept)
        } else {
            self.dev.copy(kept, x)
        }
    }

    /// A round of the multigrid stalled: Jacobi until the next rebuild
    /// point.
    fn compressible_stalled(&mut self) -> Preconditioner {
        if let Some(st) = self.compressible.as_deref_mut() {
            st.multigrid = Hierarchy::Stalled;
            st.amg = false;
            st.stalls += 1;
        }
        Preconditioner::Jacobi
    }

    /// Goes on with a pressure solve of the all-speed form (stage AS5)
    /// whose first call took `first` = (iterations, ‖b − A x₀‖) with `pc`
    /// and a budget of `budget` iterations (`trial`: the trial of the
    /// Jacobi preconditioner at a rebuild point), until it reaches the
    /// tolerance `tol` relative to ‖b − A x₀‖ or [`SOLVE_ROUNDS`] times
    /// `limit` iterations in all; books the solve and returns its
    /// iterations. A solve that met its tolerance within the first call
    /// is booked as before stage AS5.
    pub(crate) fn compressible_continue(
        &mut self,
        mut pc: Preconditioner,
        first: (usize, f64),
        budget: usize,
        tol: f64,
        limit: usize,
        trial: bool,
    ) -> Result<usize> {
        let (val, rhs, x) = (self.w.pval, self.w.prhs, self.w.pc);
        let (it, r0) = first;
        let target = tol * r0;
        let mut total = it;
        let mut multigrid = if pc == Preconditioner::Amg { it } else { 0 };
        // a call stops before its budget when it converged (or broke
        // down, which the solves before stage AS5 took as an end too)
        let mut r = 0.0;
        let mut converged = it < budget || r0 == 0.0 || {
            r = self.pressure_residual_at(pc)?;
            r <= target
        };
        let amg = self.settings.pressure.preconditioner == Preconditioner::Amg;
        if trial {
            if let Some(st) = self.compressible.as_deref_mut() {
                st.trials += 1;
                if converged {
                    // Jacobi is the cheaper one until the next rebuild point
                    st.multigrid = Hierarchy::Cheaper;
                    st.setup_matrix = None;
                    st.amg = false;
                    st.jacobi_cheaper += 1;
                }
            }
            if !converged {
                pc = self.compressible_setup()?;
            }
        }
        // a Jacobi solve that stops at its limit tries the multigrid once
        // (not after a failed setup or a stall since the rebuild point)
        let mut tried = trial
            || pc == Preconditioner::Amg
            || !amg
            || self
                .compressible
                .as_deref()
                .is_some_and(|st| matches!(st.multigrid, Hierarchy::Failed | Hierarchy::Stalled));
        let cap = SOLVE_ROUNDS * limit.max(1);
        let mut continued = false;
        // the iterate with the smallest residual so far: a round of a
        // restarted BiCGStab may end above the residual it started from
        // (the next round often converges from there all the same), and
        // a solve that does not converge ends with the best one
        let mut best = r;
        if !converged && r.is_finite() && total < cap {
            self.compressible_keep(x, true)?;
        }
        while !converged && r.is_finite() && total < cap {
            if pc == Preconditioner::Jacobi && !tried {
                tried = true;
                pc = self.compressible_setup()?;
            }
            let n_max = limit.max(1).min(cap - total);
            let (n, _) = self.dev.solve(val, rhs, x, pc, false, target / r, n_max)?;
            continued = true;
            total += n;
            if pc == Preconditioner::Amg {
                multigrid += n;
            }
            let next = self.pressure_residual_at(pc)?;
            converged = next <= target;
            if converged {
                break;
            }
            let better = next < best;
            if better {
                best = next;
                self.compressible_keep(x, true)?;
            }
            if pc == Preconditioner::Amg && (n == 0 || next.is_nan() || next > STALL * r) {
                // the multigrid does not carry this matrix: Jacobi until
                // the next rebuild point, from the best iterate
                if !better {
                    self.compressible_keep(x, false)?;
                }
                pc = self.compressible_stalled();
                r = best;
                continue;
            }
            if n == 0 {
                break;
            }
            r = next;
        }
        if !converged && continued && best.is_finite() && (r.is_nan() || r > best) {
            self.compressible_keep(x, false)?;
        }
        if let Some(st) = self.compressible.as_deref_mut() {
            st.solves += 1;
            st.iterations += total;
            st.continued += usize::from(continued);
            st.solves_at_limit += usize::from(!converged);
            if multigrid > 0 {
                st.multigrid_solves += 1;
                st.interval.0 += 1;
                st.interval.1 += multigrid;
            }
        }
        Ok(total)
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
        // (on several ranks the reference cell lies on one of them, and
        // the masses are those of all ranks: stage AS4d)
        if self.transient || (self.reference_cell.is_none() && self.reference_rank.is_none()) {
            return Ok(());
        }
        let (Some(d), Some(st)) = (self.density.as_deref(), self.compressible.as_deref()) else {
            return Ok(());
        };
        let mut slope = foehncraft_core::exact::ExactSum::new();
        for (c, v) in d.volumes().iter().enumerate() {
            slope.add(v * d.rho[c] * st.inv_p[c]);
        }
        let comm = self.dev.comm();
        let (slope, missing) = match &comm {
            Some(comm) => (
                comm.sum_exact(&slope),
                d.start_mass_over(Some(comm)) - comm.sum_exact(&d.mass_sum()),
            ),
            None => (slope.value(), d.start_mass(None) - d.total_mass()),
        };
        if slope <= 0.0 {
            return Ok(());
        }
        let shift = missing / slope;
        if shift == 0.0 || !shift.is_finite() {
            return Ok(());
        }
        // p ← p + shift, in the cells and on the boundary faces
        self.dev.subtract(self.f.p, -shift)?;
        self.dev.subtract(self.f.pb, -shift)?;
        self.refresh_density()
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
        if self.compressible.is_none() || self.density.is_none() {
            return Ok(());
        }
        // (after rows on the device: on the device, GPU plan G1b)
        if self.all_speed_fluxes_device(dp)? {
            return Ok(());
        }
        let (Some(st), Some(den)) = (self.compressible.as_deref_mut(), self.density.as_deref())
        else {
            return Ok(());
        };
        let w = self.w;
        let pc = self.dev.download_with_halo(dp)?;
        let mut mc = self.dev.download(w.mc)?;
        let d = &self.disc;
        // (on a deforming mesh the upwind cell is that of the relative
        // flux, as in the rows; the correction ρ′_f u_f·S is that of the
        // flux itself, and the grid flux ρ_f Ḟ_f follows at the density
        // refresh)
        let relative = st.relative.as_deref();
        let faces = mc.iter_mut().zip(&st.flux).take(d.n_interior);
        for (f, (corrected, &m)) in faces.enumerate() {
            let carried = relative.map_or(m, |r| r[f]);
            let u = if carried >= 0.0 {
                d.owner[f]
            } else {
                d.neighbour[f]
            } as usize;
            *corrected += m * st.inv_p[u] * pc[u];
        }
        // the shock flux (stage AS3b) follows the density: k (ρ′_P − ρ′_N)
        if let Some(sh) = st.shock.as_mut().filter(|sh| sh.k.len() == d.n_interior) {
            let rho = &den.rho;
            let faces = mc.iter_mut().zip(sh.flux.iter_mut()).zip(&sh.k);
            for (f, ((corrected, flux), &k)) in faces.enumerate() {
                if k == 0.0 {
                    continue;
                }
                let (o, n) = (d.owner[f] as usize, d.neighbour[f] as usize);
                let more = k * (rho[o] * st.inv_p[o] * pc[o] - rho[n] * st.inv_p[n] * pc[n]);
                *corrected += more;
                *flux += more;
            }
            st.device.shock_flux = false;
        }
        // the faces with a supersonic outflow (stage AS3)
        for &fb in &st.open {
            let f = d.n_interior + fb;
            let o = d.owner[f] as usize;
            if let Some(&m) = st.flux.get(f).filter(|&&m| m > 0.0) {
                mc[f] += m * st.inv_p[o] * pc[o];
            }
        }
        self.dev.upload(w.mc, &mc)
    }
}

/// The blending function of the shock flux: 0 up to the threshold, 1 from
/// twice the threshold, a cubic in between (value and slope continuous).
pub fn blending(value: f64, threshold: f64) -> f64 {
    let x = ((value - threshold) / threshold).clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

/// The shock flux of the hybrid form (stage AS3b, D414).
impl Flow {
    /// The largest residual `r` of the steady outer iteration `iteration`,
    /// for the hold of the blending factor κ of the shock flux: when `r`
    /// has not fallen below [`HOLD_GAIN`] times its lowest value for
    /// [`HOLD_AFTER`] iterations and κ overlaps with its values at the
    /// start of that stretch by [`HOLD_OVERLAP`] or more, κ is held from
    /// the next iteration on; with less overlap (the shock moved) a new
    /// stretch starts. A held κ under which `r` stands still in the same
    /// way is released. Nothing without the hybrid flux.
    pub(crate) fn compressible_residual(&mut self, r: f64, iteration: usize) {
        let Some(sh) = self
            .compressible
            .as_deref_mut()
            .and_then(|st| st.shock.as_mut())
        else {
            return;
        };
        if !r.is_finite() {
            return;
        }
        if sh.lowest == 0.0 || r < HOLD_GAIN * sh.lowest || sh.watched.len() != sh.kappa.len() {
            (sh.lowest, sh.stalled) = (r, 0);
            if sh.held.is_none() {
                sh.watched.clone_from(&sh.kappa);
            }
            return;
        }
        sh.stalled += 1;
        if sh.stalled < HOLD_AFTER {
            return;
        }
        (sh.lowest, sh.stalled) = (r, 0);
        if sh.held.take().is_some() {
            sh.releases += 1;
            sh.watched.clone_from(&sh.kappa);
            return;
        }
        // (exact sums over the faces of all ranks, every face on the rank
        // of its owner: the same decision on any number of ranks, stage
        // AS4d)
        let nc = self.disc.n_cells;
        let mut sums = [
            foehncraft_core::exact::ExactSum::new(),
            foehncraft_core::exact::ExactSum::new(),
        ];
        for ((a, b), &o) in sh.kappa.iter().zip(&sh.watched).zip(&self.disc.owner) {
            if (o as usize) < nc {
                sums[0].add(a.min(*b));
                sums[1].add(a.max(*b));
            }
        }
        let sums = match self.dev.comm() {
            Some(comm) => comm.sum_exact_many(&sums),
            None => sums.iter().map(|s| s.value()).collect(),
        };
        let (common, all) = (sums[0], sums[1]);
        if all > 0.0 && common >= HOLD_OVERLAP * all {
            sh.held = Some(iteration + 1);
        } else {
            sh.watched.clone_from(&sh.kappa);
        }
    }

    /// The shock flux of `[compressible] flux = "hybrid"` for the current
    /// fields, once per outer iteration (after the momentum faces, whose
    /// coefficients `w.cp` and `w.cn` take its momentum part).
    ///
    /// The central scheme of Kurganov & Tadmor (2000) is the mean of the
    /// fluxes of the two sides of a face and a dissipative part,
    /// −½ a (U_N − U_P) |S| for U = (ρ, ρu, ρE) with a local speed a. The
    /// pressure-based flux stands for the mean; the dissipative part is
    /// added with the factor κ on the faces of a shock:
    ///
    /// ```text
    /// k_f = κ_f ½ a_f |S_f|
    /// mass      ṁ_f += k_f (ρ_P − ρ_N)
    /// momentum  F_f += k_f ρ̄ (u_P − u_N)                 (and ṁ_f carries u)
    /// energy    E_f += k_f [ρ̄ (H_P − H_N) − (p_P − p_N)]  (and ṁ_f carries H)
    ///
    /// κ_f = blending(max(ν_P, ν_N), ν₀) · blending(max(σ_P, σ_N), σ₀)
    /// ν_c = |Σ (p_N − p_c)/d| / Σ (p_N + p_c)/d      over the faces of cell c
    /// σ_c = max of max(0, (u_P − u_N)·n̂) / c_f       over the faces of cell c
    /// a_f = clamp(2 |c_f − |u_n||, ¼ c_f, |u_n| + c_f)
    /// ```
    ///
    /// ν is the pressure switch of Jameson, Schmidt & Turkel (1981) with
    /// the absolute pressure: the second difference of the pressure over
    /// four times the pressure on a line of equal cells, of second order
    /// in the cell size in a smooth flow and of the order of M² at low
    /// Mach number, so that it is far below ν₀ (`blending_threshold`)
    /// there, κ = 0 and the flux is the pressure-based one bit for bit. It
    /// does not see a shear layer or a contact surface (no pressure
    /// change). σ is the Mach number of the largest compression across a
    /// face of the cell (σ₀ = [`COMPRESSION_THRESHOLD`]): the flux acts
    /// where the gas is compressed, not at the kinks of a rarefaction.
    /// Both do not depend on the frame, so a running shock is found as a
    /// standing one. Both are values of the cells, and a face takes the
    /// larger of its two: every face of a cell in a shock carries the
    /// flux, also the faces along the shock. With the faces across the
    /// shock alone a plane shock breaks up along its length (the plane
    /// nozzle of stage AS3 diverged in 130 iterations).
    ///
    /// The speed a is twice that of the slowest sound wave through the
    /// face, not the largest wave speed |u_n| + c of the central scheme
    /// (its upper limit here): with the largest speed a shock is 10 to 14
    /// cells wide, because the wave that runs against the flow behind the
    /// shock is slow and takes ½ a/|c − u_n| cells to decay. With twice
    /// its own speed it takes one cell on either side of the shock, at
    /// any shock strength; at Mach 1, where it stands still, a quarter of
    /// the speed of sound is the floor. The jumps are those of the cell
    /// values (limited linear reconstructions leave half of the ringing).
    /// These choices are the result of the flux study of the stage
    /// (docs/requirements/step33-all-speed-compressible.md, section 9.5).
    ///
    /// The parts with ṁ make the three fluxes those of ρ, ρu and ρE: one
    /// flux per face, conservative. All three are implicit: the momentum
    /// part in the face coefficients here, the mass part through
    /// ρ′ = ψ p′ in the pressure correction ([`Flow::compressible_rows`]),
    /// the temperature part of the energy in the matrix of the energy
    /// equation ([`crate::scalar::Scalars::set_shock_faces`]).
    ///
    /// κ follows the fields from one outer iteration to the next, and the
    /// fields follow κ: left alone, a face at the edge of a shock can go
    /// on and off in a cycle of two iterations that never converges. In a
    /// steady run κ is therefore relaxed between the iterations
    /// ([`BLENDING_RELAXATION`]), and held when the run has stopped
    /// converging all the same while the shock faces stay where they are
    /// ([`HOLD_AFTER`], [`HOLD_OVERLAP`]; [`Flow::compressible_residual`]).
    /// The
    /// oblique shock of a wedge at Mach 2 and 10° (normal Mach number 1.27,
    /// its pressure switch on the ramp of the blending function) cycles
    /// with a period of some 22 iterations at a residual of 10⁻³ without
    /// the hold; a slower κ (weights 0.1 and 0.02), a κ with hysteresis and
    /// a weight that follows the residual either cycle on or leave κ where
    /// the shock was at the start. Within a time step κ only grows (the
    /// first outer iteration of a step takes it from the fields, every
    /// later one the larger of that and the last value), so the outer
    /// iterations of a step converge with a fixed κ. Without it six of
    /// the 680 steps of the Sod tube and every sixteenth step of the Lax
    /// tube ended in such a cycle, with the mass account of the step open
    /// at 10⁻⁶ to 10⁻⁵.
    pub(crate) fn compressible_shock_faces(&mut self) -> Result<()> {
        if self
            .compressible
            .as_deref()
            .is_none_or(|st| st.shock.is_none())
        {
            return Ok(());
        }
        let fu = self.f.u;
        let mut u = Vec::with_capacity(3);
        for c in fu.all() {
            u.push(self.dev.download_with_halo(c)?);
        }
        let w = self.w;
        // (one rank, a mesh at rest: the coefficients stay on the device and
        // take k ρ̄ there, GPU plan G1c)
        let on_device = self.all_speed_on_device();
        let (mut cp, mut cn) = if on_device {
            (Vec::new(), Vec::new())
        } else {
            (self.dev.download(w.cp)?, self.dev.download(w.cn)?)
        };
        let mut kr = if on_device {
            vec![0.0; self.disc.n_interior]
        } else {
            Vec::new()
        };
        let (Some(st), Some(den)) = (self.compressible.as_deref_mut(), self.density.as_deref())
        else {
            return Ok(());
        };
        let d = &self.disc;
        let (nc, ni) = (d.n_cells, d.n_interior);
        let rho = &den.rho;
        if st.gamma.len() < rho.len() || st.p_abs.len() < rho.len() {
            // (before the first density refresh)
            return Ok(());
        }
        let (gamma, p_abs) = (&st.gamma, &st.p_abs);
        let sound = |c: usize| (gamma[c] * p_abs[c] / rho[c]).sqrt();
        let Some(sh) = st.shock.as_mut() else {
            return Ok(());
        };
        st.device.shock_k = false;
        sh.k.clear();
        sh.k.resize(ni, 0.0);
        let previous = std::mem::take(&mut sh.kappa);
        sh.kappa.resize(ni, 0.0);
        let steady = self.density_time.is_none();
        let fresh = std::mem::replace(&mut sh.fresh, false);
        if sh.flux.len() != ni {
            sh.flux = vec![0.0; ni];
            st.device.shock_flux = false;
        }
        // the pressure switch of the cells: zero for a pressure that is
        // linear along a line of cells. Every cell sums over its faces in
        // their order in the mesh, the faces to the cells of other ranks
        // among them (stage AS4d); a periodic face belongs to its owner.
        let mut num = vec![0.0; nc];
        let mut sum = vec![0.0; nc];
        // the compression of the cells: the largest of their faces
        let mut squeeze = vec![0.0f64; nc];
        for c in 0..nc {
            let (lo, hi) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
            for &entry in &d.cell_faces[lo..hi] {
                let (f, is_nb) = unpack_face(entry);
                if f >= ni {
                    continue;
                }
                let (o, n) = (d.owner[f] as usize, d.neighbour[f] as usize);
                let xc = &d.cell_centroid;
                let dx = [xc.x[n] - xc.x[o], xc.y[n] - xc.y[o], xc.z[n] - xc.z[o]];
                let dist = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt();
                let (a, b) = ((p_abs[n] - p_abs[o]) / dist, (p_abs[n] + p_abs[o]) / dist);
                if is_nb {
                    num[c] -= a;
                } else {
                    num[c] += a;
                }
                sum[c] += b;
                let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
                let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                let normal = |c: usize| (u[0][c] * s[0] + u[1][c] * s[1] + u[2][c] * s[2]) / area;
                let wf = d.weight[f];
                let speed = wf * sound(o) + (1.0 - wf) * sound(n);
                let sigma = (normal(o) - normal(n)).max(0.0) / speed;
                squeeze[c] = squeeze[c].max(sigma);
            }
        }
        let switch: Vec<f64> = num
            .iter()
            .zip(&sum)
            .map(|(a, b)| if *b > 0.0 { a.abs() / b } else { 0.0 })
            .collect();
        // the two of the halo cells, from their ranks
        let scratch = st.scratch;
        let switch = with_halo(self.dev.as_mut(), scratch, switch)?;
        let squeeze = with_halo(self.dev.as_mut(), scratch, squeeze)?;
        // what the fields ask for
        let wanted = |f: usize| {
            let (o, n) = (d.owner[f] as usize, d.neighbour[f] as usize);
            blending(switch[o].max(switch[n]), sh.threshold)
                * blending(squeeze[o].max(squeeze[n]), COMPRESSION_THRESHOLD)
        };
        let held = steady && sh.held.is_some() && previous.len() == ni;
        // a deforming mesh (stage AS4): the wave speeds are those relative
        // to the moving face
        let rate = self
            .grid
            .as_deref()
            .map(|g| g.rate.as_slice())
            .filter(|r| r.len() >= ni);
        // (the count: every face once, on the rank of its owner)
        let mut faces = 0;
        for f in 0..ni {
            let (o, n) = (d.owner[f] as usize, d.neighbour[f] as usize);
            let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
            let area = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            let normal = |c: usize| (u[0][c] * s[0] + u[1][c] * s[1] + u[2][c] * s[2]) / area;
            let (uo, un) = (normal(o), normal(n));
            let wf = d.weight[f];
            let c = wf * sound(o) + (1.0 - wf) * sound(n);
            let mut kappa = if held { previous[f] } else { wanted(f) };
            if previous.len() == ni && !held {
                if steady {
                    kappa = BLENDING_RELAXATION * kappa + (1.0 - BLENDING_RELAXATION) * previous[f];
                    if kappa < 1e-6 {
                        kappa = 0.0;
                    }
                } else if !fresh {
                    // within a time step κ only grows
                    kappa = kappa.max(previous[f]);
                }
            }
            if kappa == 0.0 {
                continue;
            }
            let grid = rate.map_or(0.0, |r| r[f] / area);
            let mean = (wf * uo + (1.0 - wf) * un - grid).abs();
            let speed = (SHOCK_SPEED_FACTOR * (c - mean).abs())
                .max(SHOCK_SPEED_FLOOR * c)
                .min(mean + c);
            let k = kappa * 0.5 * speed * area;
            sh.k[f] = k;
            sh.kappa[f] = kappa;
            faces += usize::from(o < nc);
            let r = 0.5 * (rho[o] + rho[n]);
            if on_device {
                kr[f] = k * r;
            } else {
                cp[f] += k * r;
                cn[f] -= k * r;
            }
        }
        // (of all ranks, so that every rank takes the same way through
        // the shock flux of this iteration)
        if let Some(comm) = self.dev.comm() {
            faces = comm.sum_reproducible(faces as f64) as usize;
        }
        sh.faces = faces;
        sh.faces_max = sh.faces_max.max(faces);
        sh.jump_rho.clear();
        if faces > 0 {
            sh.jump_rho
                .extend((0..ni).map(|f| rho[d.owner[f] as usize] - rho[d.neighbour[f] as usize]));
            if !on_device || !self.all_speed_shock_coefficients(&kr)? {
                self.dev.upload(w.cp, &cp)?;
                self.dev.upload(w.cn, &cn)?;
            }
        }
        Ok(())
    }

    /// Takes the shock flux out of a difference ṁ − ρ ū·S of the Rhie–Chow
    /// flux in `b` (its relaxation term, the old level of its time-step
    /// term), weighted with `factor` as the difference is: the shock flux
    /// is no momentum of the face that the next flux would have to keep.
    pub(crate) fn compressible_shock_memory(&mut self, b: Buf, factor: f64) -> Result<()> {
        let Some(sh) = self
            .compressible
            .as_deref()
            .and_then(|st| st.shock.as_ref())
        else {
            return Ok(());
        };
        if !sh.flux.iter().any(|&x| x != 0.0) {
            return Ok(());
        }
        // (one rank, a mesh at rest: on the device, GPU plan G1b)
        if self.all_speed_shock_memory_device(b, factor)? {
            return Ok(());
        }
        let Some(sh) = self
            .compressible
            .as_deref()
            .and_then(|st| st.shock.as_ref())
        else {
            return Ok(());
        };
        let mut v = self.dev.download(b)?;
        for (x, d) in v.iter_mut().zip(&sh.flux) {
            *x -= factor * d;
        }
        self.dev.upload(b, &v)
    }

    /// Adds the mass part k_f (ρ_P − ρ_N) of the shock flux to the
    /// predicted fluxes `m` of the outer iteration.
    pub(crate) fn compressible_shock_flux(&mut self, m: Buf) -> Result<()> {
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(());
        };
        let Some(sh) = st.shock.as_mut() else {
            return Ok(());
        };
        let ni = self.disc.n_interior;
        if sh.k.len() != ni {
            return Ok(());
        }
        // (a flux of the last iteration is gone)
        sh.flux.clear();
        sh.flux.resize(ni, 0.0);
        st.device.shock_flux = false;
        // a closed seal (relief valve stage RV2) carries no shock flux
        for &f in &self.sealed {
            sh.k[f] = 0.0;
        }
        if !self.sealed.is_empty() {
            st.device.shock_k = false;
        }
        if sh.faces == 0 || sh.jump_rho.len() != ni {
            return Ok(());
        }
        // (one rank, a mesh at rest: the flux of the faces on the host, the
        // sum on the device, GPU plan G1b)
        if self.all_speed_on_device() {
            if let Some(sh) = self
                .compressible
                .as_deref_mut()
                .and_then(|st| st.shock.as_mut())
            {
                for (flux, (&k, &jump)) in sh.flux.iter_mut().zip(sh.k.iter().zip(&sh.jump_rho)) {
                    if k != 0.0 {
                        *flux = k * jump;
                    }
                }
            }
            if self.all_speed_shock_add_device(m)? {
                return Ok(());
            }
        }
        let Some(sh) = self
            .compressible
            .as_deref_mut()
            .and_then(|st| st.shock.as_mut())
        else {
            return Ok(());
        };
        let mut v = self.dev.download(m)?;
        let faces = v.iter_mut().zip(sh.flux.iter_mut());
        for ((x, flux), (&k, &jump)) in faces.zip(sh.k.iter().zip(&sh.jump_rho)) {
            if k == 0.0 {
                continue;
            }
            *flux = k * jump;
            *x += *flux;
        }
        self.dev.upload(m, &v)
    }

    /// The absolute pressure p_op + p (Pa) of every own cell at the last
    /// density refresh (`None` without the all-speed form): the pressure
    /// of the reactor of a cell (stage AS7).
    pub(crate) fn compressible_cell_pressure(&self) -> Option<Vec<f64>> {
        let st = self.compressible.as_deref()?;
        let nc = self.disc.n_cells;
        (st.p_abs.len() >= nc).then(|| st.p_abs[..nc].to_vec())
    }

    /// (ρ_k − ρ)/(ρ Δt) (1/s) per own cell of the density levels k = n and
    /// n − 1 of a time step, with which the species rows store ρY
    /// conservatively (stage AS7 in the all-speed form, stage AS8c in the
    /// low-Mach forms, [`crate::scalar::Scalars::set_species_storage`]);
    /// `None` without species, outside a time step or on a deforming mesh.
    /// In the low-Mach form a hydrogen–air contact carried at 10 m/s
    /// without it drove the air behind it between 3 and 19 m/s from one
    /// step to the next.
    pub(crate) fn species_storage_rates(&self) -> Option<Vec<[f64; 2]>> {
        // the species and the passive scalars (step 35, BFB-1a) store ρφ
        let sc = self.scalars.as_ref()?;
        if sc.species().is_none() && !sc.has_passive() {
            return None;
        }
        let (_, dt) = self.density_time?;
        // a deforming mesh stores ρ V of each level with its own volume:
        // not covered (its rows store as before)
        if self.grid.as_deref().is_some_and(|g| !g.rate.is_empty()) {
            return None;
        }
        let den = self.density.as_deref()?;
        let old = den.old.as_ref()?;
        let nc = self.disc.n_cells;
        if den.rho.len() < nc || old[0].len() < nc || old[1].len() < nc || dt <= 0.0 {
            return None;
        }
        Some(
            (0..nc)
                .map(|c| {
                    let r = den.rho[c];
                    [(old[0][c] - r) / (r * dt), (old[1][c] - r) / (r * dt)]
                })
                .collect(),
        )
    }

    /// The coefficient k_f ρ̄ (kg/s) per interior face of the part
    /// k_f ρ̄ (Y_P − Y_N) of the shock flux of each mass fraction of a
    /// species mixture (stage AS7), with ρ̄ the mean density of the two
    /// cells as in the energy part; `None` without species or without a
    /// shock face.
    pub(crate) fn compressible_shock_mass(&self) -> Option<Vec<f64>> {
        self.scalars.as_ref()?.species()?;
        let st = self.compressible.as_deref()?;
        let den = self.density.as_deref()?;
        let sh = st.shock.as_ref()?;
        let d = &self.disc;
        let ni = d.n_interior;
        if sh.k.len() != ni || sh.faces == 0 {
            return None;
        }
        Some(
            sh.k.iter()
                .enumerate()
                .map(|(f, &k)| {
                    if k == 0.0 {
                        0.0
                    } else {
                        k * 0.5 * (den.rho[d.owner[f] as usize] + den.rho[d.neighbour[f] as usize])
                    }
                })
                .collect(),
        )
    }

    /// The energy part of the shock flux: the explicit part
    /// k_f [−ρ̄ (K_N − K_P) + (p_N − p_P)] out of the owner as a source per
    /// cell (W) added to `q`, and the coefficient k_f ρ̄ c̄_p (W/K) of the
    /// implicit part k_f ρ̄ c̄_p (T_P − T_N) per interior face, with
    /// c̄_p = (h_N − h_P)/(T_N − T_P) (a real gas: the mean c_p of the two
    /// cells), so that the two are −k_f [ρ̄ (H_N − H_P) − (p_N − p_P)].
    fn shock_energy(
        &self,
        t: &[f64],
        p: &[f64],
        kc: &[f64],
        q: &mut [f64],
        dep: Option<&Departure>,
    ) -> Option<Vec<f64>> {
        let st = self.compressible.as_deref()?;
        let den = self.density.as_deref()?;
        let sh = st.shock.as_ref()?;
        // (a species mixture, stage AS7: h_s(T, Y) and c_p(T, Y) of each
        // cell)
        let h = Gas::new(
            den,
            st.enthalpy.as_ref()?,
            self.scalars.as_ref().and_then(|s| s.species()),
            None,
        );
        let d = &self.disc;
        let (nc, ni) = (d.n_cells, d.n_interior);
        if sh.k.len() != ni || sh.faces == 0 {
            return None;
        }
        if t.len() < nc || kc.len() < nc || p.len() < nc {
            return None;
        }
        let cp = den.specific_heat();
        let mut coefficient = vec![0.0; ni];
        // (a face between two ranks: the values of the halo cell, stage
        // AS4d; the cells add the parts of their faces in the order of
        // the faces, [`add_by_cell`])
        let halo = d.owner[..ni]
            .iter()
            .chain(&d.neighbour[..ni])
            .map(|&c| c as usize + 1)
            .max()
            .unwrap_or(0);
        if t.len() < halo || kc.len() < halo || p.len() < halo {
            return None;
        }
        let mut gives = vec![0.0; d.n_faces];
        let mut takes = vec![0.0; ni];
        for (f, (slot, &k)) in coefficient.iter_mut().zip(&sh.k).enumerate() {
            if k == 0.0 {
                continue;
            }
            let (o, n) = (d.owner[f] as usize, d.neighbour[f] as usize);
            let r = 0.5 * (den.rho[o] + den.rho[n]);
            let dt = t[n] - t[o];
            // (a real gas, stage AS4b: h with its departure, and its c_p)
            let (ho, hn) = match dep {
                Some(x) => (h.h(o, t[o]) + x.cell[o], h.h(n, t[n]) + x.cell[n]),
                None => (h.h(o, t[o]), h.h(n, t[n])),
            };
            let mean = match dep {
                // a real gas: h depends on the pressure as well, and the
                // secant over the temperature takes any size and sign
                // where the two temperatures nearly agree across a jump
                // of the pressure (the outer iterations of such a step
                // crawl). The c_p of the real gas is the derivative at
                // the pressure of the cells; the split into the implicit
                // and the explicit part is exact at convergence with any
                // coefficient
                Some(x) => cp.at(0.5 * (t[o] + t[n])) * 0.5 * (x.capacity[o] + x.capacity[n]),
                // a species mixture (stage AS7): h also follows the
                // composition, and the secant takes any size and sign
                // where the composition jumps across the face; the mean
                // c_p of the two cells
                None if h.is_mixture() => 0.5 * (h.cp(o, t[o]) + h.cp(n, t[n])),
                None if dt.abs() > 1e-9 * t[o].abs() => (hn - ho) / dt,
                None => cp.at(0.5 * (t[o] + t[n])),
            };
            let implicit = k * r * mean;
            *slot = implicit;
            // the flux out of the owner less its implicit part
            let jump_h = (ho + kc[o]) - (hn + kc[n]);
            let out = k * (r * jump_h - (p[o] - p[n])) - implicit * (t[o] - t[n]);
            gives[f] = -out;
            takes[f] = out;
        }
        add_by_cell(d, q, &gives, &takes);
        Some(coefficient)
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
    /// of the run (J; stage AS2; a real gas adds the departure h − h^ig of
    /// its enthalpy to h_s, stage AS4b), with the absolute pressure and the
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
    /// flows Σ|ṁ| and the storage Σ|V ∂ρ/∂t| (`None` in a steady run). A
    /// domain without a pressure boundary has a third scale, the mass flow
    /// that circulates in it, Σ ρ|u|V/L with the largest extent L of the
    /// domain along an axis: once its flow has become steady, the storage
    /// of the cells is what the outer iterations left open, and no flow
    /// crosses a boundary (stage AS4c). A fourth scale is a floor of
    /// 10⁻⁶ of the mass in the domain per time step: a closed vessel at
    /// rest has neither flows nor storage beyond round-off (stage AS7).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub continuity: Option<f64>,
    /// Pressure solves with BiCGStab and their iterations.
    pub pressure_solves: usize,
    /// See `pressure_solves`.
    pub pressure_iterations: usize,
    /// Of the solves, those with the Jacobi preconditioner because the
    /// storage term ruled the matrix (a small acoustic Courant number);
    /// `multigrid_solves` took the multigrid, the others Jacobi as the
    /// settings, a failed setup or the trial of stage AS5 chose.
    pub jacobi_solves: usize,
    /// Multigrid setups that failed (those solves took the Jacobi
    /// preconditioner).
    #[serde(skip_serializing_if = "is_zero")]
    pub multigrid_fallbacks: usize,
    /// Of the solves, those that took the multigrid, in whole or in part
    /// (stage AS5).
    pub multigrid_solves: usize,
    /// Rebuild points of the hierarchy at which the solver tried the
    /// Jacobi preconditioner first (stage AS5).
    #[serde(skip_serializing_if = "is_zero")]
    pub jacobi_trials: usize,
    /// Of the trials, those at which Jacobi converged within its budget
    /// and took the solves until the next rebuild point, without a setup.
    #[serde(skip_serializing_if = "is_zero")]
    pub jacobi_cheaper: usize,
    /// Solves in which a round of the multigrid stalled and Jacobi took
    /// over until the next rebuild point (stage AS5).
    #[serde(skip_serializing_if = "is_zero")]
    pub multigrid_stalls: usize,
    /// Solves that went on past `[solver.pressure] max_iter` from their
    /// iterate (stage AS5).
    #[serde(skip_serializing_if = "is_zero")]
    pub pressure_solves_continued: usize,
    /// Of the solves, those that had not reached the tolerance after ten
    /// times `[solver.pressure] max_iter` iterations (stage AS5; stages
    /// AS3c to AS4b counted those that stopped at `max_iter`): at
    /// supersonic speeds the pressure equation carries its corrections
    /// with the flow, and a solve needs about as many iterations as there
    /// are cells along the flow.
    #[serde(skip_serializing_if = "is_zero")]
    pub pressure_solves_at_limit: usize,
    /// The interior faces whose density was upwind-biased at the end of
    /// the run (a Mach number above 0.9; stage AS3), of `interior_faces`.
    #[serde(skip_serializing_if = "is_zero")]
    pub upwind_faces: usize,
    /// Of the upwind-biased faces, those whose upwind cell the limiter
    /// held back (the density of the face is first order there, CMP004).
    #[serde(skip_serializing_if = "is_zero")]
    pub limited_faces: usize,
    /// The interior faces of the mesh.
    #[serde(skip_serializing_if = "is_zero")]
    pub interior_faces: usize,
    /// The limiter of the upwind-biased face density.
    pub limiter: Limiter,
    /// The face flux (`[compressible] flux`; stage AS3b).
    pub flux: FluxForm,
    /// With the hybrid flux: the pressure switch at which the shock flux
    /// sets in (`[compressible] blending_threshold`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub blending_threshold: Option<f64>,
    /// With the hybrid flux: the interior faces the shock flux acted on
    /// at the end of the run (CMP008), of `interior_faces`.
    #[serde(skip_serializing_if = "is_zero")]
    pub shock_faces: usize,
    /// With the hybrid flux: the largest number of such faces of one
    /// outer iteration of the run.
    #[serde(skip_serializing_if = "is_zero")]
    pub shock_faces_max: usize,
    /// With the hybrid flux in a steady run: the outer iteration from
    /// which the blending factor of the shock flux was held, because the
    /// run had stopped converging while the factor followed the fields
    /// (stage AS3c); absent where it followed them to the end.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub blending_held: Option<usize>,
    /// The times a held blending factor was released, because the run
    /// did not converge with it either.
    #[serde(skip_serializing_if = "is_zero")]
    pub blending_releases: usize,
    /// The pressure outlets with faces whose outflow was supersonic at the
    /// end of the run: the given pressure is not imposed there (CMP006).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub supersonic_outflow: Vec<BoundaryFaces>,
    /// The boundaries with faces whose inflow was choked at the end of the
    /// run (Mach 1 on the face: the total state cannot push more through).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub choked_inflow: Vec<BoundaryFaces>,
    /// The supersonic inflows (velocity inlets with `pressure`; stage
    /// AS3c): the whole state is given on their faces.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub supersonic_inflow: Vec<BoundaryFaces>,
    /// The velocity inlets without `pressure` with faces whose inflow was
    /// supersonic at the end of the run: nothing fixes the pressure of
    /// those faces (CMP012).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub inflow_without_pressure: Vec<BoundaryFaces>,
    /// The fixed-pressure boundaries of a transient run that are not
    /// `non_reflecting`: they reflect pressure waves (CMP007).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub reflecting: Vec<String>,
    /// The vessels behind outlets (stage AS10b).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub plenums: Vec<crate::plenum::PlenumSummary>,
    /// A real gas (stage AS4b): its equation of state and the range of its
    /// compressibility factor at the end of the run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub real_gas: Option<RealGasSummary>,
    /// A steady run with the step per cell (stage AS9a, D450): its Courant
    /// number and the range of Δτ_P in the last outer iteration, and the
    /// positivity (D451).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub local_step: Option<LocalStepSummary>,
}

/// The step per cell and the positivity of a steady all-speed run at its
/// end (stage AS9a; SIMPLEC and SIMPLE have the positivity alone).
#[derive(Debug, Clone, serde::Serialize)]
pub struct LocalStepSummary {
    /// The Courant number of the last outer iteration (none without the
    /// step per cell).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub courant: Option<f64>,
    /// The smallest and the largest Δτ_P of the last outer iteration (s).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub step_min: Option<f64>,
    /// See `step_min`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub step_max: Option<f64>,
    /// The outer iterations in which the positivity limited cells
    /// (CMP013).
    pub iterations_limited: usize,
    /// The cells whose pressure fall, whose temperature fall was cut and
    /// those set to a limit in the last outer iteration (all zero in a
    /// converged run).
    pub last_pressure_limited: usize,
    /// See `last_pressure_limited`.
    pub last_temperature_limited: usize,
    /// See `last_pressure_limited`.
    pub last_clipped: usize,
}

/// The real gas of the all-speed form at the end of a run (stage AS4b).
#[derive(Debug, Clone, serde::Serialize)]
pub struct RealGasSummary {
    /// The cubic equation of state: `peng-robinson` or
    /// `soave-redlich-kwong`.
    pub equation: String,
    /// The critical temperature T_c (K).
    pub critical_temperature: f64,
    /// The critical pressure p_c (Pa).
    pub critical_pressure: f64,
    /// The acentric factor ω.
    pub acentric_factor: f64,
    /// The smallest compressibility factor Z = p/(ρ R T/M) of the cells (1
    /// for an ideal gas).
    pub compressibility_min: f64,
    /// The largest one.
    pub compressibility_max: f64,
}

/// A count of faces of a boundary.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct BoundaryFaces {
    /// The boundary.
    pub boundary: String,
    /// The faces counted.
    pub faces: usize,
    /// The faces of the boundary.
    pub of: usize,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// The summary of the all-speed form of `fl` (`None` without it). An
/// acoustic Courant number above one becomes a limitation of the run
/// (CMP010, [`crate::limitations`]).
pub(crate) fn summary(fl: &mut Flow) -> Result<Option<Summary>> {
    let step = fl.local_step_report();
    let local_step = fl.limit_counts().map(|(c, n)| LocalStepSummary {
        courant: step.map(|s| s.0),
        step_min: step.map(|s| s.1),
        step_max: step.map(|s| s.2),
        iterations_limited: n,
        last_pressure_limited: c.pressure_limited,
        last_temperature_limited: c.temperature_limited,
        last_clipped: c.clipped,
    });
    // the all-speed form always has the variable density of stage 7c
    if fl.compressible.is_none() || fl.density.is_none() {
        return Ok(None);
    }
    // on several ranks (stage AS4d) every sum, extreme and count is that
    // of all ranks: collective
    let comm = fl.dev.comm();
    let acoustic_courant = fl.acoustic_courant()?;
    fl.compressible_inflows(false)?;
    let continuity = match fl.density_time {
        Some((a, dt)) => {
            let flux = fl.dev.download(fl.f.mass_flux)?;
            // the mass flow that circulates in a closed domain
            let speed = match fl.compressible.as_deref() {
                Some(st) if st.closed && st.extent > 0.0 => Some(fl.kinetic_energy()?),
                _ => None,
            };
            let boundary = &flux[fl.disc.n_interior.min(flux.len())..];
            let Some(den) = fl.density.as_deref() else {
                return Ok(None);
            };
            // (a deforming mesh, stage AS4: the storage d(ρV)/dt with the
            // volume of each level, and the flows relative to the faces;
            // a wall that moves with the mesh lets nothing through)
            let moving = fl.grid.as_deref().filter(|g| g.rate.len() == flux.len());
            let storage = match (moving, den.old.as_ref()) {
                (Some(g), Some(o)) => g.mass_rate(den.volumes(), &den.rho, [&o[0], &o[1]], a, dt),
                _ => den.mass_source(a, dt).unwrap_or_default(),
            };
            let (mut net, mut flows, mut stored, mut moved, mut mass) = (
                foehncraft_core::exact::ExactSum::new(),
                foehncraft_core::exact::ExactSum::new(),
                foehncraft_core::exact::ExactSum::new(),
                foehncraft_core::exact::ExactSum::new(),
                foehncraft_core::exact::ExactSum::new(),
            );
            for (&r, &v) in den.rho.iter().zip(den.volumes()) {
                mass.add(r * v);
            }
            let ni = fl.disc.n_interior;
            for (fb, &m) in boundary.iter().enumerate() {
                let m = match moving {
                    Some(g) => m - den.rho_face[ni + fb] * g.rate[ni + fb],
                    None => m,
                };
                net.add(m);
                flows.add(m.abs());
            }
            for &s in &storage {
                net.add(s);
                stored.add(s.abs());
            }
            let extent = match (&speed, fl.compressible.as_deref()) {
                (Some(k), Some(st)) => {
                    for ((&k, &r), &v) in k.iter().zip(&den.rho).zip(den.volumes()) {
                        moved.add(r * (2.0 * k).sqrt() * v);
                    }
                    Some(st.extent)
                }
                _ => None,
            };
            let sums = [net, flows, stored, moved, mass];
            let sums = match &comm {
                Some(comm) => comm.sum_exact_many(&sums),
                None => sums.iter().map(|s| s.value()).collect(),
            };
            let circulating = extent.map_or(0.0, |l| sums[3] / l);
            // a floor of 10⁻⁶ of the mass per time step: a closed vessel
            // at rest (stage AS7, V12) has no flow to scale with, and its
            // storage is round-off over round-off
            let resting = if dt > 0.0 { 1e-6 * sums[4] / dt } else { 0.0 };
            let scale = sums[1].max(sums[2]).max(circulating).max(resting);
            Some(if scale > 0.0 { sums[0] / scale } else { 0.0 })
        }
        None => None,
    };
    let total_energy = match fl.density_time {
        Some(_) => fl.total_energy()?,
        None => None,
    };
    // a real gas (stage AS4b): its equation and the range of the
    // compressibility factor Z = p/(ρ R T/M) of the cells
    let real_gas = match fl.density.as_deref().and_then(|d| d.cubic()) {
        Some(gas) => {
            let t = fl.fluid_temperature()?.unwrap_or_default();
            let (Some(st), Some(den)) = (fl.compressible.as_deref(), fl.density.as_deref()) else {
                return Ok(None);
            };
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            let cells = st.p_abs.iter().zip(&den.rho).zip(&t).take(fl.disc.n_cells);
            for ((&p, &rho), &tc) in cells {
                let z = p / (rho * gas.r() * tc);
                lo = lo.min(z);
                hi = hi.max(z);
            }
            if let Some(comm) = &comm {
                lo = comm.min(lo);
                hi = comm.max(hi);
            }
            Some(RealGasSummary {
                equation: gas.equation.name().to_string(),
                critical_temperature: gas.tc,
                critical_pressure: gas.pc,
                acentric_factor: gas.omega,
                compressibility_min: lo,
                compressibility_max: hi,
            })
        }
        None => None,
    };
    let Some(st) = fl.compressible.as_deref() else {
        return Ok(None);
    };
    // the counts of faces: every interior face on the rank of its owner
    let nc = fl.disc.n_cells;
    let over = |n: usize| match &comm {
        Some(comm) => comm.sum_reproducible(n as f64) as usize,
        None => n,
    };
    let interior = over(
        fl.disc.owner[..fl.disc.n_interior]
            .iter()
            .filter(|&&o| (o as usize) < nc)
            .count(),
    );
    let (upwind_faces, limited_faces) = (over(st.upwind_faces), over(st.limited_faces));
    let pressure_range = match &comm {
        Some(comm) => (comm.min(st.pressure_range.0), comm.max(st.pressure_range.1)),
        None => st.pressure_range,
    };
    let counted = |count: fn(&Edge) -> usize| -> Vec<BoundaryFaces> {
        st.edges
            .iter()
            .filter_map(|e| {
                let (faces, of) = (over(count(e)), over(e.faces.len()));
                (faces > 0).then(|| BoundaryFaces {
                    boundary: e.name.clone(),
                    faces,
                    of,
                })
            })
            .collect()
    };
    // (a liquid, stage AS10b: the pressures of the solver are p + π)
    let stiffness = fl.density.as_deref().map_or(0.0, |d| d.stiffness());
    Ok(Some(Summary {
        real_gas,
        total_energy,
        total_energy_start: st.energy_start.filter(|_| total_energy.is_some()),
        operating_pressure: st.p_op - stiffness,
        pressure_min: pressure_range.0 - stiffness,
        pressure_max: pressure_range.1 - stiffness,
        acoustic_courant,
        continuity,
        pressure_solves: st.solves,
        pressure_iterations: st.iterations,
        jacobi_solves: st.jacobi_solves,
        multigrid_fallbacks: st.fallbacks,
        multigrid_solves: st.multigrid_solves,
        jacobi_trials: st.trials,
        jacobi_cheaper: st.jacobi_cheaper,
        multigrid_stalls: st.stalls,
        pressure_solves_continued: st.continued,
        pressure_solves_at_limit: st.solves_at_limit,
        upwind_faces,
        limited_faces,
        interior_faces: if upwind_faces > 0 || st.shock.as_ref().is_some_and(|s| s.faces_max > 0) {
            interior
        } else {
            0
        },
        limiter: st.limiter,
        flux: if st.shock.is_some() {
            FluxForm::Hybrid
        } else {
            FluxForm::PressureBased
        },
        blending_threshold: st.shock.as_ref().map(|s| s.threshold),
        shock_faces: st.shock.as_ref().map_or(0, |s| s.faces),
        shock_faces_max: st.shock.as_ref().map_or(0, |s| s.faces_max),
        blending_held: st.shock.as_ref().and_then(|s| s.held),
        blending_releases: st.shock.as_ref().map_or(0, |s| s.releases),
        supersonic_outflow: counted(|e| match e.kind {
            EdgeKind::VelocityInlet { .. } => 0,
            _ => e.supersonic,
        }),
        choked_inflow: counted(|e| e.choked),
        supersonic_inflow: counted(|e| match e.kind {
            EdgeKind::VelocityInlet { fixed: true } => e.supersonic,
            _ => 0,
        }),
        inflow_without_pressure: counted(|e| match e.kind {
            EdgeKind::VelocityInlet { fixed: false } => e.supersonic,
            _ => 0,
        }),
        reflecting: st.reflecting.clone(),
        plenums: st
            .edges
            .iter()
            .filter_map(|e| {
                e.plenum.as_ref().map(|v| crate::plenum::PlenumSummary {
                    boundary: e.name.clone(),
                    pressure: v.pressure(),
                    temperature: v.temperature(),
                    mass: v.mass(),
                    discharge: v.discharge(),
                })
            })
            .collect(),
        local_step,
    }))
}
