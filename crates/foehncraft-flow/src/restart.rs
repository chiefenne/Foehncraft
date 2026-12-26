//! Restart files (D42): the solution and the solver state of a flow run in
//! one HDF5 file, so that a run continued from it gives bitwise the result
//! of the run without the interruption (same mesh, same decomposition and
//! device).
//!
//! Layout (format `foehncraft-restart`, version 1):
//!
//! - attributes `format`, `version`, `case`, `iteration`, `amg_setups`,
//!   `transient`, and for a transient run `time`, `step`, `dt_prev`,
//!   `dt_prev2`, `levels`, `dt_next`, `scheme`;
//! - per cell (local order, with the global identities in `cell_id`):
//!   `u_x u_y u_z p`, the gradients `grad_u_<i><j>` and `grad_p_<j>`, the
//!   limiters `psi_<i>`, and for a transient run the old levels `u_old_<i>`
//!   and `g_old_<k>` (velocity gradients and limiters of the level
//!   before, for the extrapolation), with the error estimate of the time
//!   step (D65) also `u_old2_<i>` (the level before that);
//! - per face (with `face_id`): `mass_flux`, and transient `m_old`, `x_cur`,
//!   `x_old`; per boundary face `ub_<i>`, `pb`, and with convective outlets
//!   (D29) the boundary velocity of the level before, `ub_old_<i>`;
//! - the passive scalars (D51): attribute `scalars` (the names), per cell
//!   `scalar_<name>` and, transient, `scalar_old_<name>` (the level before),
//!   with `limiter = "mlp"` also `scalar_psi_<name>`, the limiter value
//!   that its relaxation carries between outer iterations (D237), and per
//!   boundary face `scalar_wall_a_<name>`, `scalar_wall_b_<name>`,
//!   `scalar_wall_gamma_<name>`, the boundary coefficients φ_b = a φ_P + b
//!   and the face diffusivity of the last solve (output only, for the wall
//!   heat flux of `foehn post derive`; written since 1.3);
//! - the periodic pairs (D29): `periodic_force`, the driving force per
//!   pair;
//! - the turbulence model (stage 6): attribute `turbulence` (the family:
//!   `k-omega-sst`, or `k-epsilon` when `turb_omega` holds ε), per cell
//!   `turb_k`, `turb_omega`, `turb_nu_t`, `turb_p_modified` (the
//!   solver's p̂; `p` is the static pressure), `turb_wall_distance`,
//!   transient `turb_k_old`, `turb_omega_old`; per face `turb_mu_eff`; per
//!   boundary face `turb_k_b`, `turb_omega_b`, `turb_u_tau`, `turb_y_plus`,
//!   `turb_pb_modified`; k-ε-ζ-f adds per cell `turb_zeta`, `turb_f`,
//!   `turb_time_scale` (transient `turb_zeta_old`) and per boundary face
//!   `turb_zeta_b`, `turb_f_b`; `turb_amg_matrix_<slot>` the matrices of
//!   the last multigrid setups of the turbulence equations (slot 1 f,
//!   2 k, 3 ε or ω, 4 ζ; with their multigrid only); `turb_fr1`, f_r1
//!   of the curvature correction of SST, and per boundary face
//!   `turb_wall_blending`, the viscous weight of the wall treatment (both
//!   output only, recomputed in every iteration);
//! - `amg_matrix`: the pressure matrix of the last multigrid setup (the
//!   hierarchy is rebuilt from it, so the preconditioner is the same);
//! - the coupled algorithm with the multigrid momentum sweep (D179):
//!   `momentum_amg_use`, the hierarchy (0 to 2, −1 none) of each velocity
//!   component, and `momentum_amg_matrix_<h>`, the momentum matrix
//!   hierarchy h was built from;
//! - a conjugate case (stage 7): `cht_cell_id`, `cht_temperature` and,
//!   transient, `cht_temperature_old` on the full mesh (fluid and solids),
//!   with the energy limiter `mlp` also `cht_psi` (its limiter value, D237),
//!   and with the cycle-averaged loop (D204) `cht_cycle_state`, the bytes of
//!   its state as JSON (counters, accumulators, update history), with the
//!   frozen-flow march (D118) `cht_frozen_state` (its phase, settling
//!   windows and counters), and with a viscosity that follows T
//!   `cht_viscosity` (μ(T) per face of the fluid view as the energy equation
//!   last passed it to the flow);
//! - the sprays (L12): `spray_state`, the bytes of the JSON state of the
//!   parcels (their positions, the injector counters and the tallies);
//! - the dynamic subgrid procedure of LES with Lagrangian averages (step
//!   37, item 7): per cell `les_dynamic_lm` and `les_dynamic_mm`;
//! - k of the one-equation subgrid model (step 38, LM3) and its last
//!   level: per cell `les_k` and `les_k_old`;
//! - the volume of fluid (L3; see [`VofRestart`]): `vof_state` and
//!   `vof_cell_<name>`, `vof_face_<name>`;
//! - with `[solver] multigrid_refresh = "values"` (D498) the refresh plans
//!   of the multigrid slots: `multigrid_seeds` (the bytes of a JSON list of
//!   [device, slot, columns, settings]) and per entry the matrix of the
//!   last full setup, `multigrid_<device>_<slot>_ptr|col|val`;
//! - optional, for meshes that move (D91, L22): `point_id`,
//!   `points_x|y|z` and the cell volumes of the time levels `volume_<k>`
//!   (attribute `volume_levels`), the face swept volumes of the steps
//!   before `swept_<k>` (attribute `swept_levels`, stage MS0 part 2) and
//!   the attribute `volume_ratio` (the smallest and largest ratio of a cell
//!   volume to its volume in the mesh file so far); a fixed mesh leaves
//!   them out;
//! - the all-speed compressible form (step 33, stage AS4c; see
//!   [`AllSpeedRestart`]): attributes `all_speed` (1), `all_speed_mass_start`
//!   and `all_speed_multigrid`, per cell `all_speed_p_old` and
//!   `all_speed_k_old` (the pressure and the kinetic energy at the start
//!   of the last time step), per face `all_speed_shock_flux` and, in a
//!   steady run, `all_speed_shock_kappa` and `all_speed_shock_watched`
//!   with the attribute `all_speed_shock_hold`, per boundary face
//!   `all_speed_inflow_mach`, and
//!   `all_speed_amg_matrix`, the pressure matrix of the last multigrid
//!   setup; since stage AS5 the attribute `all_speed_multigrid_record`
//!   (the measurement of the multigrid behind the trial of the Jacobi
//!   preconditioner).
//!
//! A file whose identities are in another order (another renumbering) is
//! mapped by identity; the multigrid matrix is then dropped and the
//! hierarchy rebuilt, so the continuation is no longer bit-identical.

use crate::simplec::State;
use crate::transient::{Clock, OldLevels, TimeScheme};
use anyhow::Result;
#[cfg(feature = "hdf5")]
use anyhow::{Context, bail, ensure};
use foehncraft_fv::disc::Soa3;
use std::path::Path;

/// The content of a restart file.
#[derive(Debug, Clone)]
pub struct Restart {
    /// Case name.
    pub case: String,
    /// Global cell identities in local order.
    pub cell_id: Vec<u64>,
    /// Global face identities in local order.
    pub face_id: Vec<u64>,
    /// The fields.
    pub state: State,
    /// Outer iterations done.
    pub iteration: usize,
    /// Multigrid setups done.
    pub amg_setups: usize,
    /// Pressure matrix of the last multigrid setup.
    pub amg_matrix: Option<Vec<f64>>,
    /// The kept hierarchies of the momentum sweeps of the coupled
    /// algorithm (D179).
    pub sweep: crate::coupled::SweepState,
    /// Transient state: old levels, clock, next time step, scheme.
    pub transient: Option<(OldLevels, Clock, f64, TimeScheme)>,
    /// The geometry of the state, for meshes that move or deform (D91,
    /// L22): `None` for a fixed mesh, whose mesh file defines it.
    pub geometry: Option<RestartGeometry>,
    /// The state of the sprays (L12; JSON of `foehncraft_particles::Spray::state`),
    /// dataset `spray_state`; parcels follow their positions, not the cell order.
    pub spray: Option<Vec<u8>>,
    /// The state of the nuclei of cavitation (step 36, CV7), dataset
    /// `nuclei_state`, as `spray`.
    pub nuclei: Option<Vec<u8>>,
    /// The temperature of a conjugate case on the full mesh (fluid and
    /// solids, stage 7) and the state of its cycle-averaged loop (D204).
    pub cht: Option<ChtRestart>,
    /// The variable density of the fluid (stage 7c): what the temperature
    /// of the file does not give back.
    pub density: Option<DensityRestart>,
    /// The all-speed compressible form (step 33, stage AS4c): what the
    /// fields and the density levels do not give back.
    pub all_speed: Option<AllSpeedRestart>,
    /// The two-fluid model (L3, stage MP5a): the fields of the dispersed
    /// phases and what the liquid's fields do not give back.
    pub two_fluid: Option<TwoFluidRestart>,
    /// The volume of fluid (L3): α, the densities of the time levels and
    /// the phase change, which the fields do not give back.
    pub vof: Option<VofRestart>,
    /// The Lagrangian averages I_LM, I_MM per cell of the dynamic
    /// subgrid procedure (step 37, item 7), datasets `les_dynamic_lm` and
    /// `les_dynamic_mm`: the averages of the last step, so a run continues
    /// bitwise.
    pub les_dynamic: Option<[Vec<f64>; 2]>,
    /// k of the one-equation subgrid model and its last level (step 38,
    /// LM3), datasets `les_k` and `les_k_old`.
    pub les_k: Option<[Vec<f64>; 2]>,
    /// The refresh plans of the multigrid slots (`[solver]
    /// multigrid_refresh = "values"`, D498), datasets `multigrid_<d>_<s>_*`
    /// per device `d` (0 the flow, 1 the energy of a conjugate case) and
    /// slot `s`; empty without refreshes. Dropped when the fields are
    /// mapped to another cell order; ranks keep them (every rank sets up
    /// the hierarchy of the gathered matrix, in the global order).
    pub multigrid: MultigridSeeds,
}

/// The refresh plans of the multigrid slots of a run: per slot the
/// settings and the matrix of its last full setup
/// ([`foehncraft_fv::amg::SlotSeed`]). A refresh depends on nothing else,
/// so a restart that puts them back continues bit for bit.
#[derive(Debug, Clone, Default)]
pub struct MultigridSeeds {
    /// The slots of the flow device.
    pub flow: Vec<foehncraft_fv::amg::SlotSeed>,
    /// The slots of the energy device of a conjugate case.
    pub energy: Vec<foehncraft_fv::amg::SlotSeed>,
}

impl MultigridSeeds {
    /// Bytes held (for the memory estimate of snapshots).
    pub fn bytes(&self) -> usize {
        let csr =
            |m: &foehncraft_fv::amg::Csr| 8 * (m.row_ptr.len() + m.val.len()) + 4 * m.col.len();
        let a = |s: &foehncraft_fv::amg::SlotSeed| {
            csr(&s.matrix) + s.partials.iter().map(|p| csr(&p.1)).sum::<usize>()
        };
        self.flow.iter().chain(&self.energy).map(a).sum()
    }
}

/// The two-fluid model of a run in a restart file (stage MP5a), written by
/// `crate::twofluid::restart_part`: the dataset `two_fluid_state` (bytes of
/// a JSON object with the names of the dispersed phases, the names of the
/// arrays below and the totals of the run), and one dataset per array,
/// `two_fluid_cell_<name>` per cell and `two_fluid_face_<name>` per face
/// (interior faces first, as `mass_flux`). Per dispersed phase i (from 0):
/// `alpha_<i>` (–), `ux_<i>`, `uy_<i>`, `uz_<i>` (m/s), and per face
/// `mass_flux_<i>` (kg/s), `x_old_<i>` (the Rhie–Chow difference of the
/// level, kg/s) and `alpha_f_<i>` (the face fraction of the last pressure
/// solution); of the liquid `x_old_l` and `alpha_f_l`; `mu_eff` (Pa s per
/// face); with boiling `t_l`, `t_g` (K) and `boiling_source` (kg/s per
/// cell). A file without `two_fluid_state` was not written by the
/// two-fluid model.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TwoFluidRestart {
    /// The JSON state.
    pub state: Vec<u8>,
    /// The arrays per cell by name.
    pub cells: Vec<(String, Vec<f64>)>,
    /// The arrays per face by name.
    pub faces: Vec<(String, Vec<f64>)>,
}

/// The volume of fluid of a run in a restart file (L3), written by
/// `crate::vof::Vof::restart_part`: the dataset `vof_state` (bytes of a JSON
/// object with the names of the phases, the names of the arrays below, the
/// totals of the run and the time step of the phase change), and one dataset
/// per array, `vof_cell_<name>` per cell and `vof_face_<name>` per face
/// (interior faces first, as `mass_flux`): `alpha` per cell and
/// `alpha_mean` per face (the mean face value of the last advance, which
/// gives the face densities); after the first step `rho_old_0` and
/// `rho_old_1` per cell (kg/m³, the levels n and n − 1 of the last step);
/// with a phase change per cell `sink` (G, W/K), `carry` (W) and `rate`,
/// `rate_vapour`, `rate_liquid` (kg/s). A file without `vof_state` was not
/// written by a volume-of-fluid case.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct VofRestart {
    /// The JSON state.
    pub state: Vec<u8>,
    /// The arrays per cell by name.
    pub cells: Vec<(String, Vec<f64>)>,
    /// The arrays per face by name.
    pub faces: Vec<(String, Vec<f64>)>,
}

/// The all-speed compressible form of a run in a restart file (step 33,
/// stage AS4c): the state of [`crate::compressible`] that the fields and
/// the density levels of the file do not give back, so that the run
/// continues bit for bit. A file without the attribute `all_speed` was
/// not written by the all-speed form.
///
/// Datasets and attributes (units: pressures Pa relative to the operating
/// pressure, kinetic energy J/kg, mass fluxes kg/s, mass kg):
///
/// - `all_speed_p_old`, `all_speed_k_old` per cell: the pressure and
///   ½|u|² at the start of the last time step, which are level n − 1 of
///   the total energy in the next one (none before the first step and in
///   a steady run);
/// - `all_speed_mass_start`: the mass of the start state, which a steady
///   closed domain keeps (the pressure level follows from it);
/// - `all_speed_shock_flux` per face (`flux = "hybrid"`, when a face
///   carries one; zero on the boundary faces): the part of `mass_flux`
///   that is the shock flux, which the relaxation and the time-step term
///   of the next face flux leave out;
/// - in a steady run with the hybrid flux `all_speed_shock_kappa` (the
///   blending factor κ, relaxed between the iterations) and
///   `all_speed_shock_watched` (κ at the start of the stretch that is
///   watched) per face, and `all_speed_shock_hold`: the outer
///   iteration from which κ is held (−1: not held), the lowest residual
///   of the stretch and the iterations since it last fell;
/// - `all_speed_inflow_mach` per boundary face: the Mach number of the
///   inflow through total-pressure boundaries, which a steady run
///   under-relaxes between its iterations (0 on every other face); time
///   steps that start from a steady file begin with it;
/// - the attribute `all_speed_plenum` (stage AS10b, an outlet with a
///   `plenum`): mass, energy and their rates of each vessel;
/// - `all_speed_multigrid` (1 set up, 0 the last setup failed, −1 none;
///   since stage AS5 also 2: the trial of the Jacobi preconditioner
///   converged, 3: the multigrid stalled, both Jacobi until the next
///   rebuild point) and `all_speed_amg_matrix`: the non-symmetric pressure
///   matrix of the last multigrid setup, from which the hierarchy is
///   rebuilt;
/// - `all_speed_multigrid_record` (stage AS5, written once there is one):
///   the iterations per solve of the multigrid between the last two
///   rebuild points at which it took the solves, and the solves with it
///   since the last rebuild point and their iterations, from which the
///   budget of the next trial of Jacobi follows.
/// - `all_speed_local_step` (stage AS9a, a steady run with the step per
///   cell): the Courant number, R₀ of its ramp (−1: none) and the outer
///   iterations that limited cells; `all_speed_local_damp` per cell, the
///   factor of the step that the positivity cut, when one is below 1.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct AllSpeedRestart {
    /// The pressure (relative to the operating pressure, Pa) and ½|u|²
    /// (J/kg) per cell at the start of the last time step.
    pub old: Option<[Vec<f64>; 2]>,
    /// The mass of the start state (kg; on ranks of all ranks).
    pub mass_start: f64,
    /// The shock part of the mass flux per face (kg/s; zero on the
    /// boundary faces).
    pub shock_flux: Option<Vec<f64>>,
    /// Steady: κ per face (zero on the boundary faces).
    pub shock_kappa: Option<Vec<f64>>,
    /// Steady: κ at the start of the watched stretch per face.
    pub shock_watched: Option<Vec<f64>>,
    /// Steady: the iteration from which κ is held (−1: not held), the
    /// lowest residual of the stretch, the iterations since it last fell.
    pub shock_hold: Option<[f64; 3]>,
    /// Steady: the Mach number of the inflow per boundary face.
    pub inflow_mach: Option<Vec<f64>>,
    /// Transient (stage AS10b): mass, energy and their rates of the vessel
    /// behind every outlet with a `plenum`, in the order of the boundaries.
    pub plenum: Option<Vec<f64>>,
    /// The multigrid of the pressure matrix: −1 none, 0 the setup failed,
    /// 1 set up, 2 the Jacobi preconditioner was cheaper, 3 the multigrid
    /// stalled.
    pub multigrid: i64,
    /// The pressure matrix of the last multigrid setup.
    pub amg_matrix: Option<Vec<f64>>,
    /// The iterations per solve of the multigrid measured at the last
    /// rebuild point, the solves with it since then and their iterations
    /// (stage AS5).
    pub multigrid_record: Option<[f64; 3]>,
    /// Steady (stage AS9a): the Courant number of the step per cell, R₀ of
    /// its ramp (−1: none yet) and the outer iterations that limited
    /// cells.
    pub local_step: Option<[f64; 3]>,
    /// Steady (stage AS9a): the factor of the step per cell that the
    /// positivity cut (written when one is below 1).
    pub local_damp: Option<Vec<f64>>,
}

/// The variable density of a run in a restart file (stage 7c; written
/// since engine stage EN1): the mass of a closed volume (from which p₀
/// follows; the start state of the case gives another mass once the gas
/// was compressed or heated), p₀ and the density of the old time levels.
/// Attributes `density_p0`, `density_p0_old` (two values) and
/// `density_mass`, datasets `density` and `density_old_<k>` (kg/m³ per
/// cell; k = 0 is level n, 1 level n − 1). A file without them continues
/// as before: with the mass of the start state and the current density
/// as its old levels.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DensityRestart {
    /// The thermodynamic pressure p₀ (Pa).
    pub p0: f64,
    /// p₀ at the old time levels n and n − 1 (Pa).
    pub p0_old: [f64; 2],
    /// The mass of a closed volume (kg).
    pub mass: f64,
    /// ρ per cell (kg/m³).
    pub rho: Vec<f64>,
    /// ρ per cell at the old time levels n and n − 1 (none before the
    /// first step).
    pub old: Vec<Vec<f64>>,
    /// The closed parts of several fluids (D194): mass (kg), p₀ and p₀ at
    /// the levels n and n − 1 (Pa) of each; dataset `density_parts`.
    pub parts: Vec<[f64; 4]>,
    /// The share of every cell the gas fills beside the liquid of a spray
    /// (D316; dataset `gas_fraction`); empty: all of it.
    pub gas_fraction: Vec<f64>,
}

/// The energy equation of a conjugate case in a restart file: datasets
/// `cht_cell_id` (the global identities of the full mesh), `cht_temperature`
/// (K) and, transient, `cht_temperature_old` (the level before), and with
/// the cycle-averaged loop `cht_cycle_state` (bytes of its JSON state).
#[derive(Debug, Clone, Default)]
pub struct ChtRestart {
    /// Global cell identities of the full mesh in local order.
    pub cell_id: Vec<u64>,
    /// The temperature per cell of the full mesh (K).
    pub t: Vec<f64>,
    /// Transient: the level before.
    pub t_old: Option<Vec<f64>>,
    /// The limiter value ψ per cell of the full mesh with the energy
    /// limiter `mlp` (D237; its relaxation carries ψ between iterations).
    pub psi: Option<Vec<f64>>,
    /// The state of the cycle-averaged loop (JSON), if the run has one.
    pub cycle: Option<Vec<u8>>,
    /// The state of the frozen-flow march (JSON, D118), if the run has one.
    pub frozen: Option<Vec<u8>>,
    /// The face viscosity μ(T) of the fluid view as the energy equation
    /// last passed it to the flow, when the viscosity follows T.
    pub viscosity: Option<Vec<f64>>,
    /// The matrix temperature of porous regions per cell of the full mesh
    /// (K; the gas temperature elsewhere), and its level before (D271,
    /// porous plan PM3).
    pub matrix: Option<Vec<f64>>,
    /// See `matrix`.
    pub matrix_old: Option<Vec<f64>>,
    /// The liquid fraction of melting materials (step 41) and its level
    /// before.
    pub liquid: Option<(Vec<f64>, Vec<f64>)>,
    /// The solute of an alloy and the state of its path
    /// ([`crate::segregation`]).
    pub solute: Option<(Vec<f64>, Vec<f64>)>,
    /// The records of a casting ([`crate::casting`]): each field and what
    /// goes with it; empty without.
    pub casting: Vec<Vec<f64>>,
}

/// Point coordinates and cell volumes of the time levels (D91): optional
/// datasets `point_id`, `points_x|y|z`, `volume_<k>` (k = 0 the current
/// level, 1, 2 … the older ones). Fixed meshes leave them out; a deforming
/// mesh (L22) writes them, since its mesh file no longer holds the state.
/// Units: points m, volumes m³.
#[derive(Debug, Clone, Default)]
pub struct RestartGeometry {
    /// Global point identities in local order.
    pub point_id: Vec<u64>,
    /// Point coordinates (m).
    pub points: Soa3,
    /// Cell volumes per time level, the current first (m³).
    pub volumes: Vec<Vec<f64>>,
    /// The volume δV_f each face swept in the steps before, the last
    /// first (m³; the second-order time schemes need the sweep of the
    /// step before, stage MS0 part 2).
    pub swept: Vec<Vec<f64>>,
    /// The smallest and the largest ratio of a cell volume to its volume
    /// in the mesh file so far.
    pub volume_ratio: Option<[f64; 2]>,
    /// The epoch of a motion bundle whose mesh the state is on (attribute
    /// `motion_epoch`, engine stage EN1); `None` without a bundle and in
    /// files of one epoch written before.
    pub epoch: Option<u64>,
    /// The state of a body that moves the mesh (dataset `motion_body`, the
    /// JSON of [`crate::valve::Driven::restart_bytes`]; relief valve stage
    /// RV2); `None` without one.
    pub body: Option<Vec<u8>>,
}

#[cfg(feature = "hdf5")]
mod io {
    use super::*;
    use hdf5_metno as h5;

    fn ds(g: &h5::File, name: &str, data: &[f64]) -> Result<()> {
        g.new_dataset::<f64>()
            .shape([data.len()])
            .create(name)?
            .write_raw(data)?;
        Ok(())
    }

    fn ds_u64(g: &h5::File, name: &str, data: &[u64]) -> Result<()> {
        g.new_dataset::<u64>()
            .shape([data.len()])
            .create(name)?
            .write_raw(data)?;
        Ok(())
    }

    fn attr<T: h5::H5Type>(g: &h5::File, name: &str, v: &T) -> Result<()> {
        g.new_attr::<T>().create(name)?.write_scalar(v)?;
        Ok(())
    }

    fn sattr(g: &h5::File, name: &str, v: &str) -> Result<()> {
        let s: h5::types::VarLenUnicode = v.parse().map_err(|e| anyhow::anyhow!("{e:?}"))?;
        g.new_attr::<h5::types::VarLenUnicode>()
            .create(name)?
            .write_scalar(&s)?;
        Ok(())
    }

    fn rd(g: &h5::File, name: &str) -> Result<Vec<f64>> {
        g.dataset(name)
            .with_context(|| format!("restart file: dataset `{name}`"))?
            .read_raw::<f64>()
            .map_err(Into::into)
    }

    fn rattr<T: h5::H5Type>(g: &h5::File, name: &str) -> Result<T> {
        g.attr(name)
            .with_context(|| format!("restart file: attribute `{name}`"))?
            .read_scalar::<T>()
            .map_err(Into::into)
    }

    fn rsattr(g: &h5::File, name: &str) -> Result<String> {
        Ok(rattr::<h5::types::VarLenUnicode>(g, name)?
            .as_str()
            .to_owned())
    }

    /// The refresh plans of the multigrid slots (D498): per slot the matrix
    /// of the full setup (`multigrid_<d>_<slot>_ptr/col/val`) and the
    /// settings (`multigrid_seeds`, a JSON list); for a plan set up in
    /// stages also the operators of its partial rebuilds
    /// (`multigrid_<d>_<slot>_p<k>_*`, listed with their levels in
    /// `multigrid_partials`).
    fn write_seeds(g: &h5::File, m: &MultigridSeeds) -> Result<()> {
        let mut list = Vec::new();
        let mut partials = Vec::new();
        for (d, seeds) in [&m.flow, &m.energy].into_iter().enumerate() {
            for s in seeds {
                let a = &s.matrix;
                let n = format!("multigrid_{d}_{}", s.slot);
                put_csr(g, &n, a)?;
                list.push((d, s.slot, a.n_cols, s.seed.clone()));
                for (k, (level, a_l)) in s.partials.iter().enumerate() {
                    put_csr(g, &format!("{n}_p{k}"), a_l)?;
                    partials.push((d, s.slot, k, *level, a_l.n_cols));
                }
            }
        }
        for (name, b) in [
            ("multigrid_seeds", serde_json::to_vec(&list)?),
            ("multigrid_partials", serde_json::to_vec(&partials)?),
        ] {
            if (name == "multigrid_seeds" && !list.is_empty()) || !partials.is_empty() {
                g.new_dataset::<u8>()
                    .shape([b.len()])
                    .create(name)?
                    .write_raw(&b)?;
            }
        }
        Ok(())
    }

    fn put_csr(g: &h5::File, n: &str, a: &foehncraft_fv::amg::Csr) -> Result<()> {
        let ptr: Vec<u64> = a.row_ptr.iter().map(|&x| x as u64).collect();
        let col: Vec<u64> = a.col.iter().map(|&x| u64::from(x)).collect();
        ds_u64(g, &format!("{n}_ptr"), &ptr)?;
        ds_u64(g, &format!("{n}_col"), &col)?;
        ds(g, &format!("{n}_val"), &a.val)
    }

    fn get_csr(g: &h5::File, n: &str, n_cols: usize) -> Result<foehncraft_fv::amg::Csr> {
        let u = |x: &str| -> Result<Vec<u64>> {
            Ok(g.dataset(&format!("{n}_{x}"))
                .with_context(|| format!("restart file: dataset `{n}_{x}`"))?
                .read_raw::<u64>()?)
        };
        let row_ptr: Vec<usize> = u("ptr")?.into_iter().map(|x| x as usize).collect();
        let col = u("col")?
            .into_iter()
            .map(u32::try_from)
            .collect::<Result<Vec<u32>, _>>()?;
        Ok(foehncraft_fv::amg::Csr {
            n_rows: row_ptr.len().saturating_sub(1),
            n_cols,
            row_ptr,
            col,
            val: rd(g, &format!("{n}_val"))?,
        })
    }

    fn read_seeds(g: &h5::File) -> Result<MultigridSeeds> {
        let mut m = MultigridSeeds::default();
        if !g.link_exists("multigrid_seeds") {
            return Ok(m);
        }
        let b = g.dataset("multigrid_seeds")?.read_raw::<u8>()?;
        let list: Vec<(usize, usize, usize, foehncraft_fv::amg::Seed)> =
            serde_json::from_slice(&b).context("restart file: `multigrid_seeds`")?;
        let partials: Vec<(usize, usize, usize, usize, usize)> =
            if g.link_exists("multigrid_partials") {
                let b = g.dataset("multigrid_partials")?.read_raw::<u8>()?;
                serde_json::from_slice(&b).context("restart file: `multigrid_partials`")?
            } else {
                Vec::new()
            };
        for (d, slot, n_cols, seed) in list {
            let n = format!("multigrid_{d}_{slot}");
            let matrix = get_csr(g, &n, n_cols)?;
            let mut parts = Vec::new();
            for &(_, _, k, level, nc) in partials.iter().filter(|p| p.0 == d && p.1 == slot) {
                parts.push((level, get_csr(g, &format!("{n}_p{k}"), nc)?));
            }
            let s = foehncraft_fv::amg::SlotSeed {
                slot,
                seed,
                matrix,
                partials: parts,
            };
            match d {
                0 => m.flow.push(s),
                1 => m.energy.push(s),
                _ => anyhow::bail!("restart file: `multigrid_seeds` names device {d}"),
            }
        }
        Ok(m)
    }

    /// The arrays of a model by name: `<model>_state` (JSON with the names
    /// under `cells` and `faces`), `<model>_cell_<n>`, `<model>_face_<n>`.
    fn put_named(
        g: &h5::File,
        model: &str,
        state: &[u8],
        cells: &[(String, Vec<f64>)],
        faces: &[(String, Vec<f64>)],
    ) -> Result<()> {
        g.new_dataset::<u8>()
            .shape([state.len()])
            .create(format!("{model}_state").as_str())?
            .write_raw(state)?;
        for (kind, list) in [("cell", cells), ("face", faces)] {
            for (n, v) in list {
                ds(g, &format!("{model}_{kind}_{n}"), v)?;
            }
        }
        Ok(())
    }

    /// What [`put_named`] wrote: the state, the cell and the face arrays;
    /// `None` when the file has none of the model.
    #[allow(clippy::type_complexity)]
    fn get_named(
        g: &h5::File,
        model: &str,
    ) -> Result<Option<(Vec<u8>, Vec<(String, Vec<f64>)>, Vec<(String, Vec<f64>)>)>> {
        let name = format!("{model}_state");
        if !g.link_exists(&name) {
            return Ok(None);
        }
        let state = g.dataset(&name)?.read_raw::<u8>()?;
        let j: serde_json::Value = serde_json::from_slice(&state)
            .with_context(|| format!("restart file: `{name}` is no JSON"))?;
        let list = |key: &str, kind: &str| -> Result<Vec<(String, Vec<f64>)>> {
            j.get(key)
                .and_then(|v| v.as_array())
                .with_context(|| format!("restart file: `{name}` without `{key}`"))?
                .iter()
                .map(|n| {
                    let n = n.as_str().with_context(|| {
                        format!("restart file: an array name of `{name}` is no text")
                    })?;
                    Ok((n.to_string(), rd(g, &format!("{model}_{kind}_{n}"))?))
                })
                .collect()
        };
        let (cells, faces) = (list("cells", "cell")?, list("faces", "face")?);
        Ok(Some((state, cells, faces)))
    }

    fn put3(g: &h5::File, name: &str, v: &Soa3) -> Result<()> {
        ds(g, &format!("{name}x"), &v.x)?;
        ds(g, &format!("{name}y"), &v.y)?;
        ds(g, &format!("{name}z"), &v.z)
    }

    fn get3(g: &h5::File, name: &str) -> Result<Soa3> {
        Ok(Soa3 {
            x: rd(g, &format!("{name}x"))?,
            y: rd(g, &format!("{name}y"))?,
            z: rd(g, &format!("{name}z"))?,
        })
    }

    /// Writes `r` to `path` (through a temporary file, so a crash never
    /// leaves a broken restart behind).
    pub fn write(path: &Path, r: &Restart) -> Result<()> {
        let tmp = path.with_extension("h5.tmp");
        {
            // no object timestamps: the same state gives the same bytes (D84)
            let g = foehncraft_mesh::vtkhdf::hdf5_file()
                .with_fcpl(|p| p.obj_track_times(false))
                .create(&tmp)
                .with_context(|| format!("creating {}", tmp.display()))?;
            sattr(&g, "format", "foehncraft-restart")?;
            attr(&g, "version", &1i64)?;
            sattr(&g, "foehncraft_version", foehncraft_core::VERSION)?;
            sattr(&g, "units", UNITS)?;
            sattr(&g, "case", &r.case)?;
            attr(&g, "iteration", &(r.iteration as u64))?;
            attr(&g, "amg_setups", &(r.amg_setups as u64))?;
            attr(&g, "transient", &u8::from(r.transient.is_some()))?;
            ds_u64(&g, "cell_id", &r.cell_id)?;
            ds_u64(&g, "face_id", &r.face_id)?;
            let s = &r.state;
            put3(&g, "u_", &s.u)?;
            ds(&g, "p", &s.p)?;
            ds(&g, "mass_flux", &s.mass_flux)?;
            put3(&g, "ub_", &s.ub)?;
            ds(&g, "pb", &s.pb)?;
            for (i, c) in ["x", "y", "z"].iter().enumerate() {
                put3(&g, &format!("grad_u_{c}"), &s.grad_u[i])?;
            }
            put3(&g, "grad_p_", &s.grad_p)?;
            put3(&g, "psi_", &s.psi)?;
            // the passive scalars (D51): `scalar_<name>`, transient also
            // `scalar_old_<name>`; attribute `scalars` lists the names
            if !s.scalars.is_empty() {
                let names: Vec<&str> = s.scalars.iter().map(|x| x.name.as_str()).collect();
                sattr(&g, "scalars", &names.join(" "))?;
                for x in &s.scalars {
                    ds(&g, &format!("scalar_{}", x.name), &x.phi)?;
                    if let Some(o) = &x.old {
                        ds(&g, &format!("scalar_old_{}", x.name), o)?;
                    }
                    if let Some(p) = &x.psi {
                        ds(&g, &format!("scalar_psi_{}", x.name), p)?;
                    }
                    // the boundary coefficients of the last solve (output
                    // only: the wall heat flux of `foehn post derive`)
                    if let Some(w) = &x.wall {
                        ds(&g, &format!("scalar_wall_a_{}", x.name), &w.a)?;
                        ds(&g, &format!("scalar_wall_b_{}", x.name), &w.b)?;
                        ds(&g, &format!("scalar_wall_gamma_{}", x.name), &w.gamma)?;
                    }
                }
            }
            if !s.periodic_force.is_empty() {
                ds(&g, "periodic_force", &s.periodic_force)?;
            }
            // the turbulence model (stage 6): `turb_*`, attribute
            // `turbulence`
            if let Some(t) = &s.turbulence {
                // the second variable keeps its dataset name `turb_omega`;
                // the attribute says whether it holds ω or ε
                sattr(
                    &g,
                    "turbulence",
                    if t.epsilon {
                        "k-epsilon"
                    } else {
                        "k-omega-sst"
                    },
                )?;
                ds(&g, "turb_k", &t.k)?;
                ds(&g, "turb_omega", &t.omega)?;
                ds(&g, "turb_nu_t", &t.nu_t)?;
                ds(&g, "turb_mu_eff", &t.mu_eff)?;
                ds(&g, "turb_k_b", &t.k_b)?;
                ds(&g, "turb_omega_b", &t.omega_b)?;
                ds(&g, "turb_u_tau", &t.u_tau)?;
                ds(&g, "turb_y_plus", &t.y_plus)?;
                if let Some(b) = &t.wall_blending {
                    ds(&g, "turb_wall_blending", b)?;
                }
                ds(&g, "turb_p_modified", &t.p_modified)?;
                ds(&g, "turb_pb_modified", &t.pb_modified)?;
                ds(&g, "turb_wall_distance", &t.wall_distance)?;
                if let Some(o) = &t.k_old {
                    ds(&g, "turb_k_old", o)?;
                }
                if let Some(o) = &t.omega_old {
                    ds(&g, "turb_omega_old", o)?;
                }
                if let Some(z) = &t.zeta {
                    ds(&g, "turb_zeta", &z.zeta)?;
                    ds(&g, "turb_f", &z.f)?;
                    ds(&g, "turb_zeta_b", &z.zeta_b)?;
                    ds(&g, "turb_f_b", &z.f_b)?;
                    ds(&g, "turb_time_scale", &z.t)?;
                    if let Some(o) = &z.zeta_old {
                        ds(&g, "turb_zeta_old", o)?;
                    }
                }
                for (slot, m) in &t.amg {
                    ds(&g, &format!("turb_amg_matrix_{slot}"), m)?;
                }
                if let Some(f) = &t.fr1 {
                    ds(&g, "turb_fr1", f)?;
                }
            }
            if let Some(m) = &r.amg_matrix {
                ds(&g, "amg_matrix", m)?;
            }
            if r.sweep.slot.iter().any(Option::is_some) {
                let used = r.sweep.slot.map(|s| s.map_or(-1.0, |s| s as f64));
                ds(&g, "momentum_amg_use", &used)?;
                for (h, m) in r.sweep.matrix.iter().enumerate() {
                    if let Some(m) = m {
                        ds(&g, &format!("momentum_amg_matrix_{h}"), m)?;
                    }
                }
            }
            if let Some((o, clock, dt_next, scheme)) = &r.transient {
                attr(&g, "time", &clock.time)?;
                attr(&g, "step", &(clock.step as u64))?;
                attr(&g, "dt_prev", &clock.dt_prev)?;
                attr(&g, "dt_prev2", &clock.dt_prev2)?;
                attr(&g, "levels", &(clock.levels as u64))?;
                attr(&g, "dt_next", dt_next)?;
                sattr(&g, "scheme", scheme_name(*scheme))?;
                ds(&g, "u_old_x", &o.u_old[0])?;
                ds(&g, "u_old_y", &o.u_old[1])?;
                ds(&g, "u_old_z", &o.u_old[2])?;
                ds(&g, "m_old", &o.m_old)?;
                ds(&g, "x_cur", &o.x_cur)?;
                ds(&g, "x_old", &o.x_old)?;
                for (i, v) in o.g_old.iter().enumerate() {
                    ds(&g, &format!("g_old_{i}"), v)?;
                }
                if let Some(u) = &o.u_old2 {
                    ds(&g, "u_old2_x", &u[0])?;
                    ds(&g, "u_old2_y", &u[1])?;
                    ds(&g, "u_old2_z", &u[2])?;
                }
                if let Some(u) = &o.ub_old {
                    ds(&g, "ub_old_x", &u[0])?;
                    ds(&g, "ub_old_y", &u[1])?;
                    ds(&g, "ub_old_z", &u[2])?;
                }
            }
            if let Some(c) = &r.cht {
                ds_u64(&g, "cht_cell_id", &c.cell_id)?;
                ds(&g, "cht_temperature", &c.t)?;
                if let Some(o) = &c.t_old {
                    ds(&g, "cht_temperature_old", o)?;
                }
                if let Some(p) = &c.psi {
                    ds(&g, "cht_psi", p)?;
                }
                if let Some(b) = &c.cycle {
                    g.new_dataset::<u8>()
                        .shape([b.len()])
                        .create("cht_cycle_state")?
                        .write_raw(b)?;
                }
                if let Some(b) = &c.frozen {
                    g.new_dataset::<u8>()
                        .shape([b.len()])
                        .create("cht_frozen_state")?
                        .write_raw(b)?;
                }
                if let Some(m) = &c.viscosity {
                    ds(&g, "cht_viscosity", m)?;
                }
                if let Some(m) = &c.matrix {
                    ds(&g, "cht_matrix_temperature", m)?;
                }
                if let Some(m) = &c.matrix_old {
                    ds(&g, "cht_matrix_temperature_old", m)?;
                }
                if let Some((f, o)) = &c.liquid {
                    ds(&g, "cht_liquid_fraction", f)?;
                    ds(&g, "cht_liquid_fraction_old", o)?;
                }
                if let Some((x, path)) = &c.solute {
                    ds(&g, "cht_solute", x)?;
                    ds(&g, "cht_solute_path", path)?;
                }
                for (i, v) in c.casting.iter().enumerate() {
                    ds(&g, &format!("cht_casting_{i}"), v)?;
                }
            }
            if let Some(b) = &r.spray {
                g.new_dataset::<u8>()
                    .shape([b.len()])
                    .create("spray_state")?
                    .write_raw(b)?;
            }
            if let Some(b) = &r.nuclei {
                g.new_dataset::<u8>()
                    .shape([b.len()])
                    .create("nuclei_state")?
                    .write_raw(b)?;
            }
            if let Some(geo) = &r.geometry {
                ds_u64(&g, "point_id", &geo.point_id)?;
                put3(&g, "points_", &geo.points)?;
                attr(&g, "volume_levels", &(geo.volumes.len() as u64))?;
                for (k, v) in geo.volumes.iter().enumerate() {
                    ds(&g, &format!("volume_{k}"), v)?;
                }
                attr(&g, "swept_levels", &(geo.swept.len() as u64))?;
                for (k, v) in geo.swept.iter().enumerate() {
                    ds(&g, &format!("swept_{k}"), v)?;
                }
                if let Some(r) = geo.volume_ratio {
                    g.new_attr::<f64>()
                        .shape([2])
                        .create("volume_ratio")?
                        .write_raw(&r)?;
                }
                if let Some(e) = geo.epoch {
                    attr(&g, "motion_epoch", &e)?;
                }
                if let Some(b) = &geo.body {
                    g.new_dataset::<u8>()
                        .shape([b.len()])
                        .create("motion_body")?
                        .write_raw(b)?;
                }
            }
            if let Some([lm, mm]) = &r.les_dynamic {
                ds(&g, "les_dynamic_lm", lm)?;
                ds(&g, "les_dynamic_mm", mm)?;
            }
            if let Some([k, old]) = &r.les_k {
                ds(&g, "les_k", k)?;
                ds(&g, "les_k_old", old)?;
            }
            write_seeds(&g, &r.multigrid)?;
            if let Some(t) = &r.two_fluid {
                put_named(&g, "two_fluid", &t.state, &t.cells, &t.faces)?;
            }
            if let Some(t) = &r.vof {
                put_named(&g, "vof", &t.state, &t.cells, &t.faces)?;
            }
            if let Some(d) = &r.density {
                attr(&g, "density_p0", &d.p0)?;
                g.new_attr::<f64>()
                    .shape([2])
                    .create("density_p0_old")?
                    .write_raw(&d.p0_old)?;
                attr(&g, "density_mass", &d.mass)?;
                sattr(
                    &g,
                    "density_units",
                    "density kg/m3; density_old_0 density_old_1 kg/m3; density_p0 Pa; \
                     density_p0_old Pa; density_mass kg",
                )?;
                ds(&g, "density", &d.rho)?;
                for (k, v) in d.old.iter().enumerate() {
                    ds(&g, &format!("density_old_{k}"), v)?;
                }
                if !d.parts.is_empty() {
                    ds(&g, "density_parts", &d.parts.concat())?;
                }
                if !d.gas_fraction.is_empty() {
                    ds(&g, "gas_fraction", &d.gas_fraction)?;
                }
            }
            if let Some(a) = &r.all_speed {
                attr(&g, "all_speed", &1u8)?;
                attr(&g, "all_speed_mass_start", &a.mass_start)?;
                attr(&g, "all_speed_multigrid", &a.multigrid)?;
                if let Some(m) = &a.multigrid_record {
                    g.new_attr::<f64>()
                        .shape([3])
                        .create("all_speed_multigrid_record")?
                        .write_raw(m)?;
                }
                sattr(
                    &g,
                    "all_speed_units",
                    "all_speed_p_old Pa (relative to the operating pressure); all_speed_k_old \
                     J/kg; all_speed_shock_flux kg/s; all_speed_mass_start kg; \
                     all_speed_shock_kappa all_speed_shock_watched all_speed_inflow_mach 1",
                )?;
                if let Some([p, k]) = &a.old {
                    ds(&g, "all_speed_p_old", p)?;
                    ds(&g, "all_speed_k_old", k)?;
                }
                for (name, v) in [
                    ("all_speed_shock_flux", &a.shock_flux),
                    ("all_speed_shock_kappa", &a.shock_kappa),
                    ("all_speed_shock_watched", &a.shock_watched),
                    ("all_speed_inflow_mach", &a.inflow_mach),
                    ("all_speed_amg_matrix", &a.amg_matrix),
                ] {
                    if let Some(v) = v {
                        ds(&g, name, v)?;
                    }
                }
                if let Some(h) = &a.shock_hold {
                    g.new_attr::<f64>()
                        .shape([3])
                        .create("all_speed_shock_hold")?
                        .write_raw(h)?;
                }
                if let Some(v) = &a.plenum {
                    g.new_attr::<f64>()
                        .shape([v.len()])
                        .create("all_speed_plenum")?
                        .write_raw(v)?;
                }
                if let Some(l) = &a.local_step {
                    g.new_attr::<f64>()
                        .shape([3])
                        .create("all_speed_local_step")?
                        .write_raw(l)?;
                }
                if let Some(v) = &a.local_damp {
                    ds(&g, "all_speed_local_damp", v)?;
                }
            }
        }
        std::fs::rename(&tmp, path).with_context(|| format!("writing {}", path.display()))?;
        Ok(())
    }

    fn scheme_name(s: TimeScheme) -> &'static str {
        match s {
            TimeScheme::Bdf1 => "bdf1",
            TimeScheme::Bdf2 => "bdf2",
            TimeScheme::CrankNicolson => "crank-nicolson",
            TimeScheme::Rk3 => "rk3",
            TimeScheme::Rk3Imex => "rk3-imex",
        }
    }

    /// The passive scalars of a restart file (none in files without them).
    fn read_scalars(g: &h5::File, transient: bool) -> Result<Vec<crate::scalar::ScalarState>> {
        if g.attr("scalars").is_err() {
            return Ok(Vec::new());
        }
        let names = rsattr(g, "scalars")?;
        names
            .split_whitespace()
            .map(|n| {
                let old = format!("scalar_old_{n}");
                let psi = format!("scalar_psi_{n}");
                let wall = ["a", "b", "gamma"].map(|k| format!("scalar_wall_{k}_{n}"));
                Ok(crate::scalar::ScalarState {
                    name: n.to_string(),
                    phi: rd(g, &format!("scalar_{n}"))?,
                    old: if transient && g.link_exists(&old) {
                        Some(rd(g, &old)?)
                    } else {
                        None
                    },
                    psi: if g.link_exists(&psi) {
                        Some(rd(g, &psi)?)
                    } else {
                        None
                    },
                    wall: if g.link_exists(&wall[2]) {
                        Some(crate::scalar::ScalarWall {
                            a: rd(g, &wall[0])?,
                            b: rd(g, &wall[1])?,
                            gamma: rd(g, &wall[2])?,
                            capacity: None,
                        })
                    } else {
                        None
                    },
                })
            })
            .collect()
    }

    /// The turbulence state of a restart file (none without one).
    fn read_turbulence(g: &h5::File) -> Result<Option<crate::turbulence::TurbState>> {
        if g.attr("turbulence").is_err() {
            return Ok(None);
        }
        let opt = |n: &str| -> Result<Option<Vec<f64>>> {
            Ok(if g.link_exists(n) {
                Some(rd(g, n)?)
            } else {
                None
            })
        };
        let epsilon = rsattr(g, "turbulence")? == "k-epsilon";
        Ok(Some(crate::turbulence::TurbState {
            epsilon,
            k: rd(g, "turb_k")?,
            omega: rd(g, "turb_omega")?,
            nu_t: rd(g, "turb_nu_t")?,
            k_old: opt("turb_k_old")?,
            omega_old: opt("turb_omega_old")?,
            mu_eff: rd(g, "turb_mu_eff")?,
            k_b: rd(g, "turb_k_b")?,
            omega_b: rd(g, "turb_omega_b")?,
            u_tau: rd(g, "turb_u_tau")?,
            y_plus: rd(g, "turb_y_plus")?,
            wall_blending: if g.link_exists("turb_wall_blending") {
                Some(rd(g, "turb_wall_blending")?)
            } else {
                None
            },
            p_modified: rd(g, "turb_p_modified")?,
            pb_modified: rd(g, "turb_pb_modified")?,
            wall_distance: rd(g, "turb_wall_distance")?,
            zeta: if g.link_exists("turb_zeta") {
                Some(crate::turbulence::ZetaState {
                    zeta: rd(g, "turb_zeta")?,
                    f: rd(g, "turb_f")?,
                    zeta_old: opt("turb_zeta_old")?,
                    zeta_b: rd(g, "turb_zeta_b")?,
                    f_b: rd(g, "turb_f_b")?,
                    t: rd(g, "turb_time_scale")?,
                })
            } else {
                None
            },
            amg: (1..=4)
                .filter_map(|s| {
                    let n = format!("turb_amg_matrix_{s}");
                    g.link_exists(&n).then(|| rd(g, &n).map(|m| (s, m)))
                })
                .collect::<Result<_>>()?,
            fr1: if g.link_exists("turb_fr1") {
                Some(rd(g, "turb_fr1")?)
            } else {
                None
            },
            hybrid: Vec::new(),
        }))
    }

    /// Kind and progress of a restart file, from its attributes.
    pub fn progress(path: &Path) -> Result<(bool, u64)> {
        let g = foehncraft_mesh::vtkhdf::hdf5_file()
            .open(path)
            .with_context(|| format!("opening {}", path.display()))?;
        let fmt = rsattr(&g, "format")?;
        ensure!(
            fmt == "foehncraft-restart",
            "{} is not a Foehncraft restart file (format `{fmt}`)",
            path.display()
        );
        let transient = rattr::<u8>(&g, "transient")? == 1;
        let n: u64 = if transient {
            rattr(&g, "step")?
        } else {
            rattr(&g, "iteration")?
        };
        Ok((transient, n))
    }

    /// The epoch of a motion bundle a restart file was written on.
    pub fn epoch(path: &Path) -> Result<Option<u64>> {
        let g = foehncraft_mesh::vtkhdf::hdf5_file()
            .open(path)
            .with_context(|| format!("opening {}", path.display()))?;
        if g.attr("motion_epoch").is_ok() {
            Ok(Some(rattr(&g, "motion_epoch")?))
        } else {
            Ok(None)
        }
    }

    /// Reads a restart file.
    pub fn read(path: &Path) -> Result<Restart> {
        let g = foehncraft_mesh::vtkhdf::hdf5_file()
            .open(path)
            .with_context(|| format!("opening {}", path.display()))?;
        let fmt = rsattr(&g, "format")?;
        ensure!(
            fmt == "foehncraft-restart",
            "{} is not a Foehncraft restart file (format `{fmt}`)",
            path.display()
        );
        let version: i64 = rattr(&g, "version")?;
        ensure!(
            version == 1,
            "restart file version {version} is not supported"
        );
        let transient = rattr::<u8>(&g, "transient")? == 1;
        let state = State {
            u: get3(&g, "u_")?,
            p: rd(&g, "p")?,
            mass_flux: rd(&g, "mass_flux")?,
            ub: get3(&g, "ub_")?,
            pb: rd(&g, "pb")?,
            grad_u: [
                get3(&g, "grad_u_x")?,
                get3(&g, "grad_u_y")?,
                get3(&g, "grad_u_z")?,
            ],
            grad_p: get3(&g, "grad_p_")?,
            psi: get3(&g, "psi_")?,
            scalars: read_scalars(&g, transient)?,
            periodic_force: if g.link_exists("periodic_force") {
                rd(&g, "periodic_force")?
            } else {
                Vec::new()
            },
            turbulence: read_turbulence(&g)?,
        };
        let amg_matrix = if g.link_exists("amg_matrix") {
            Some(rd(&g, "amg_matrix")?)
        } else {
            None
        };
        let mut sweep = crate::coupled::SweepState::default();
        if g.link_exists("momentum_amg_use") {
            let used = rd(&g, "momentum_amg_use")?;
            anyhow::ensure!(used.len() == 3, "momentum_amg_use: three values expected");
            for (i, u) in used.iter().enumerate() {
                if (0.0..3.0).contains(u) {
                    let h = *u as usize;
                    let name = format!("momentum_amg_matrix_{h}");
                    anyhow::ensure!(g.link_exists(&name), "{name} is missing");
                    if sweep.matrix[h].is_none() {
                        sweep.matrix[h] = Some(rd(&g, &name)?);
                    }
                    sweep.slot[i] = Some(h);
                }
            }
        }
        let tr = if transient {
            let scheme = match rsattr(&g, "scheme")?.as_str() {
                "bdf1" => TimeScheme::Bdf1,
                "bdf2" => TimeScheme::Bdf2,
                "crank-nicolson" => TimeScheme::CrankNicolson,
                "rk3" => TimeScheme::Rk3,
                "rk3-imex" => TimeScheme::Rk3Imex,
                other => bail!("unknown time scheme `{other}` in the restart file"),
            };
            Some((
                OldLevels {
                    u_old: [rd(&g, "u_old_x")?, rd(&g, "u_old_y")?, rd(&g, "u_old_z")?],
                    m_old: rd(&g, "m_old")?,
                    x_cur: rd(&g, "x_cur")?,
                    x_old: rd(&g, "x_old")?,
                    g_old: (0..12)
                        .map(|i| rd(&g, &format!("g_old_{i}")))
                        .collect::<Result<_>>()?,
                    u_old2: if g.link_exists("u_old2_x") {
                        Some([
                            rd(&g, "u_old2_x")?,
                            rd(&g, "u_old2_y")?,
                            rd(&g, "u_old2_z")?,
                        ])
                    } else {
                        None
                    },
                    ub_old: if g.link_exists("ub_old_x") {
                        Some([
                            rd(&g, "ub_old_x")?,
                            rd(&g, "ub_old_y")?,
                            rd(&g, "ub_old_z")?,
                        ])
                    } else {
                        None
                    },
                },
                Clock {
                    time: rattr(&g, "time")?,
                    step: rattr::<u64>(&g, "step")? as usize,
                    dt_prev: rattr(&g, "dt_prev")?,
                    levels: rattr::<u64>(&g, "levels")? as usize,
                    // files of earlier versions: no uⁿ⁻² (D65)
                    dt_prev2: if g.attr("dt_prev2").is_ok() {
                        rattr(&g, "dt_prev2")?
                    } else {
                        0.0
                    },
                },
                rattr(&g, "dt_next")?,
                scheme,
            ))
        } else {
            None
        };
        let geometry = if g.link_exists("point_id") {
            let n: u64 = rattr(&g, "volume_levels")?;
            Some(RestartGeometry {
                point_id: g.dataset("point_id")?.read_raw::<u64>()?,
                points: get3(&g, "points_")?,
                volumes: (0..n)
                    .map(|k| rd(&g, &format!("volume_{k}")))
                    .collect::<Result<_>>()?,
                swept: if g.attr("swept_levels").is_ok() {
                    let n: u64 = rattr(&g, "swept_levels")?;
                    (0..n)
                        .map(|k| rd(&g, &format!("swept_{k}")))
                        .collect::<Result<_>>()?
                } else {
                    Vec::new()
                },
                volume_ratio: match g.attr("volume_ratio") {
                    Ok(a) => {
                        let v = a.read_raw::<f64>()?;
                        ensure!(v.len() == 2, "volume_ratio has {} values", v.len());
                        Some([v[0], v[1]])
                    }
                    Err(_) => None,
                },
                epoch: if g.attr("motion_epoch").is_ok() {
                    Some(rattr(&g, "motion_epoch")?)
                } else {
                    None
                },
                body: if g.link_exists("motion_body") {
                    Some(g.dataset("motion_body")?.read_raw::<u8>()?)
                } else {
                    None
                },
            })
        } else {
            None
        };
        let two_fluid = get_named(&g, "two_fluid")?.map(|(state, cells, faces)| TwoFluidRestart {
            state,
            cells,
            faces,
        });
        let vof = get_named(&g, "vof")?.map(|(state, cells, faces)| VofRestart {
            state,
            cells,
            faces,
        });
        let density = if g.link_exists("density") {
            let old = g.attr("density_p0_old")?.read_raw::<f64>()?;
            ensure!(old.len() == 2, "density_p0_old has {} values", old.len());
            Some(DensityRestart {
                p0: rattr(&g, "density_p0")?,
                p0_old: [old[0], old[1]],
                mass: rattr(&g, "density_mass")?,
                rho: rd(&g, "density")?,
                old: (0..2)
                    .map(|k| format!("density_old_{k}"))
                    .take_while(|n| g.link_exists(n))
                    .map(|n| rd(&g, &n))
                    .collect::<Result<_>>()?,
                parts: if g.link_exists("density_parts") {
                    rd(&g, "density_parts")?.as_chunks::<4>().0.to_vec()
                } else {
                    Vec::new()
                },
                gas_fraction: if g.link_exists("gas_fraction") {
                    rd(&g, "gas_fraction")?
                } else {
                    Vec::new()
                },
            })
        } else {
            None
        };
        let all_speed = if g.attr("all_speed").is_ok() {
            let opt = |name: &str| -> Result<Option<Vec<f64>>> {
                match g.link_exists(name) {
                    true => Ok(Some(rd(&g, name)?)),
                    false => Ok(None),
                }
            };
            Some(AllSpeedRestart {
                old: match (opt("all_speed_p_old")?, opt("all_speed_k_old")?) {
                    (Some(p), Some(k)) => Some([p, k]),
                    _ => None,
                },
                mass_start: rattr(&g, "all_speed_mass_start")?,
                shock_flux: opt("all_speed_shock_flux")?,
                shock_kappa: opt("all_speed_shock_kappa")?,
                shock_watched: opt("all_speed_shock_watched")?,
                shock_hold: match g.attr("all_speed_shock_hold") {
                    Ok(a) => {
                        let v = a.read_raw::<f64>()?;
                        ensure!(v.len() == 3, "all_speed_shock_hold has {} values", v.len());
                        Some([v[0], v[1], v[2]])
                    }
                    Err(_) => None,
                },
                inflow_mach: opt("all_speed_inflow_mach")?,
                plenum: match g.attr("all_speed_plenum") {
                    Ok(a) => Some(a.read_raw::<f64>()?),
                    Err(_) => None,
                },
                multigrid: rattr::<i64>(&g, "all_speed_multigrid")?,
                amg_matrix: opt("all_speed_amg_matrix")?,
                multigrid_record: match g.attr("all_speed_multigrid_record") {
                    Ok(a) => {
                        let v = a.read_raw::<f64>()?;
                        ensure!(
                            v.len() == 3,
                            "all_speed_multigrid_record has {} values",
                            v.len()
                        );
                        Some([v[0], v[1], v[2]])
                    }
                    Err(_) => None,
                },
                local_step: match g.attr("all_speed_local_step") {
                    Ok(a) => {
                        let v = a.read_raw::<f64>()?;
                        ensure!(v.len() == 3, "all_speed_local_step has {} values", v.len());
                        Some([v[0], v[1], v[2]])
                    }
                    Err(_) => None,
                },
                local_damp: opt("all_speed_local_damp")?,
            })
        } else {
            None
        };
        let cht = if g.link_exists("cht_temperature") {
            Some(ChtRestart {
                cell_id: g.dataset("cht_cell_id")?.read_raw::<u64>()?,
                t: rd(&g, "cht_temperature")?,
                t_old: if g.link_exists("cht_temperature_old") {
                    Some(rd(&g, "cht_temperature_old")?)
                } else {
                    None
                },
                psi: if g.link_exists("cht_psi") {
                    Some(rd(&g, "cht_psi")?)
                } else {
                    None
                },
                cycle: if g.link_exists("cht_cycle_state") {
                    Some(g.dataset("cht_cycle_state")?.read_raw::<u8>()?)
                } else {
                    None
                },
                frozen: if g.link_exists("cht_frozen_state") {
                    Some(g.dataset("cht_frozen_state")?.read_raw::<u8>()?)
                } else {
                    None
                },
                viscosity: if g.link_exists("cht_viscosity") {
                    Some(rd(&g, "cht_viscosity")?)
                } else {
                    None
                },
                matrix: if g.link_exists("cht_matrix_temperature") {
                    Some(rd(&g, "cht_matrix_temperature")?)
                } else {
                    None
                },
                matrix_old: if g.link_exists("cht_matrix_temperature_old") {
                    Some(rd(&g, "cht_matrix_temperature_old")?)
                } else {
                    None
                },
                liquid: if g.link_exists("cht_liquid_fraction") {
                    Some((
                        rd(&g, "cht_liquid_fraction")?,
                        rd(&g, "cht_liquid_fraction_old")?,
                    ))
                } else {
                    None
                },
                solute: if g.link_exists("cht_solute") {
                    Some((rd(&g, "cht_solute")?, rd(&g, "cht_solute_path")?))
                } else {
                    None
                },
                casting: (0..2 * crate::casting::FIELDS.len())
                    .map(|i| format!("cht_casting_{i}"))
                    .take_while(|n| g.link_exists(n))
                    .map(|n| rd(&g, &n))
                    .collect::<Result<_>>()?,
            })
        } else {
            None
        };
        let spray = if g.link_exists("spray_state") {
            Some(g.dataset("spray_state")?.read_raw::<u8>()?)
        } else {
            None
        };
        let nuclei = if g.link_exists("nuclei_state") {
            Some(g.dataset("nuclei_state")?.read_raw::<u8>()?)
        } else {
            None
        };
        let les_dynamic = if g.link_exists("les_dynamic_lm") {
            Some([rd(&g, "les_dynamic_lm")?, rd(&g, "les_dynamic_mm")?])
        } else {
            None
        };
        let les_k = if g.link_exists("les_k") {
            Some([rd(&g, "les_k")?, rd(&g, "les_k_old")?])
        } else {
            None
        };
        Ok(Restart {
            multigrid: read_seeds(&g)?,
            les_dynamic,
            les_k,
            geometry,
            spray,
            nuclei,
            cht,
            density,
            all_speed,
            two_fluid,
            vof,
            case: rsattr(&g, "case")?,
            cell_id: g.dataset("cell_id")?.read_raw::<u64>()?,
            face_id: g.dataset("face_id")?.read_raw::<u64>()?,
            state,
            iteration: rattr::<u64>(&g, "iteration")? as usize,
            amg_setups: rattr::<u64>(&g, "amg_setups")? as usize,
            amg_matrix,
            sweep,
            transient: tr,
        })
    }
}

/// Units of the fields in a restart file (attribute `units`, D75).
pub const UNITS: &str = "u m/s; p Pa; mass_flux kg/s; ub m/s; pb Pa; grad_u 1/s; grad_p Pa/m; \
     time s; dt_prev s; dt_prev2 s; dt_next s";

/// Whether a restart file is transient, and its step (transient) or outer
/// iteration (steady), read from the file (D75), never from its name.
pub fn progress(path: &Path) -> Result<(bool, u64)> {
    #[cfg(feature = "hdf5")]
    {
        io::progress(path)
    }
    #[cfg(not(feature = "hdf5"))]
    {
        let _ = path;
        anyhow::bail!("restart files need the `hdf5` feature")
    }
}

/// The epoch of a motion bundle whose mesh the state of a restart file is
/// on (attribute `motion_epoch`, engine stage EN1): `None` in a file
/// without one.
pub fn epoch(path: &Path) -> Result<Option<u64>> {
    #[cfg(feature = "hdf5")]
    {
        io::epoch(path)
    }
    #[cfg(not(feature = "hdf5"))]
    {
        let _ = path;
        anyhow::bail!("restart files need the `hdf5` feature")
    }
}

/// Restart files are available (the `hdf5` feature); without it a run
/// writes none.
pub const AVAILABLE: bool = cfg!(feature = "hdf5");

/// Writes a restart file.
pub fn write(path: &Path, r: &Restart) -> Result<()> {
    #[cfg(feature = "hdf5")]
    {
        io::write(path, r)
    }
    #[cfg(not(feature = "hdf5"))]
    {
        let _ = (path, r);
        anyhow::bail!("restart files need the `hdf5` feature")
    }
}

/// Reads a restart file.
pub fn read(path: &Path) -> Result<Restart> {
    #[cfg(feature = "hdf5")]
    {
        io::read(path)
    }
    #[cfg(not(feature = "hdf5"))]
    {
        let _ = path;
        anyhow::bail!("restart files need the `hdf5` feature")
    }
}

/// Position in the file of each local entry, by global identity; `None`
/// when the order is the same.
fn mapping(file_ids: &[u64], local_ids: &[u64]) -> Result<Option<Vec<usize>>> {
    anyhow::ensure!(
        file_ids.len() == local_ids.len(),
        "the restart file has {} entries, the mesh {} (another mesh?)",
        file_ids.len(),
        local_ids.len()
    );
    if file_ids == local_ids {
        return Ok(None);
    }
    let pos: std::collections::HashMap<u64, usize> =
        file_ids.iter().enumerate().map(|(i, &g)| (g, i)).collect();
    let m: Option<Vec<usize>> = local_ids.iter().map(|g| pos.get(g).copied()).collect();
    m.map(Some)
        .ok_or_else(|| anyhow::anyhow!("the restart file belongs to another mesh"))
}

fn remap(v: &[f64], m: &[usize]) -> Vec<f64> {
    m.iter().map(|&i| v[i]).collect()
}

/// What a restart's arrays become: every array per cell, per face and per
/// boundary face and every matrix (in the sliced-ELL storage of the
/// discretisation) goes through one of the four maps, always in the same
/// order ([`Restart::map_fields`]). A reordering by identity
/// ([`Restart::to_local`]), the gather of the ranks' parts into the global
/// order and the scatter of a global file to a rank's part
/// ([`crate::ranks`], MPI step W6) are such maps; on ranks every rank
/// calls them in the same order, so they may communicate.
pub trait FieldMap {
    /// An array per cell.
    fn cells(&mut self, v: &[f64]) -> Result<Vec<f64>>;
    /// An array per face.
    fn faces(&mut self, v: &[f64]) -> Result<Vec<f64>>;
    /// An array per boundary face.
    fn boundary(&mut self, v: &[f64]) -> Result<Vec<f64>>;
    /// A matrix; `None` drops it (its hierarchy is then rebuilt).
    fn matrix(&mut self, v: &[f64]) -> Result<Option<Vec<f64>>>;
}

struct Reorder {
    mc: Vec<usize>,
    mf: Vec<usize>,
    mb: Vec<usize>,
}

impl FieldMap for Reorder {
    fn cells(&mut self, v: &[f64]) -> Result<Vec<f64>> {
        Ok(remap(v, &self.mc))
    }
    fn faces(&mut self, v: &[f64]) -> Result<Vec<f64>> {
        Ok(remap(v, &self.mf))
    }
    fn boundary(&mut self, v: &[f64]) -> Result<Vec<f64>> {
        Ok(remap(v, &self.mb))
    }
    fn matrix(&mut self, _: &[f64]) -> Result<Option<Vec<f64>>> {
        // the matrices follow the old cell and face order: rebuilt
        Ok(None)
    }
}

/// The fields of `s` mapped by `m`, with the boundary coefficients of the
/// scalars (the output of a run on ranks and the wall heat flux of
/// `foehn post derive` need them).
pub(crate) fn map_state(s: &State, m: &mut dyn FieldMap) -> Result<State> {
    let opt = |m: &mut dyn FieldMap,
               v: &Option<Vec<f64>>,
               f: fn(&mut dyn FieldMap, &[f64]) -> Result<Vec<f64>>|
     -> Result<Option<Vec<f64>>> { v.as_ref().map(|v| f(m, v)).transpose() };
    let c3 = |m: &mut dyn FieldMap, v: &Soa3| -> Result<Soa3> {
        Ok(Soa3 {
            x: m.cells(&v.x)?,
            y: m.cells(&v.y)?,
            z: m.cells(&v.z)?,
        })
    };
    let cells: fn(&mut dyn FieldMap, &[f64]) -> Result<Vec<f64>> = |m, v| m.cells(v);
    let bnd: fn(&mut dyn FieldMap, &[f64]) -> Result<Vec<f64>> = |m, v| m.boundary(v);
    Ok(State {
        u: c3(m, &s.u)?,
        p: m.cells(&s.p)?,
        mass_flux: m.faces(&s.mass_flux)?,
        ub: Soa3 {
            x: m.boundary(&s.ub.x)?,
            y: m.boundary(&s.ub.y)?,
            z: m.boundary(&s.ub.z)?,
        },
        pb: m.boundary(&s.pb)?,
        grad_u: [
            c3(m, &s.grad_u[0])?,
            c3(m, &s.grad_u[1])?,
            c3(m, &s.grad_u[2])?,
        ],
        grad_p: c3(m, &s.grad_p)?,
        psi: c3(m, &s.psi)?,
        scalars: s
            .scalars
            .iter()
            .map(|x| {
                Ok(crate::scalar::ScalarState {
                    name: x.name.clone(),
                    phi: m.cells(&x.phi)?,
                    old: opt(m, &x.old, cells)?,
                    psi: opt(m, &x.psi, cells)?,
                    wall: match &x.wall {
                        Some(w) => Some(crate::scalar::ScalarWall {
                            a: m.boundary(&w.a)?,
                            b: m.boundary(&w.b)?,
                            gamma: m.boundary(&w.gamma)?,
                            capacity: match &w.capacity {
                                Some(c) => Some(m.boundary(c)?),
                                None => None,
                            },
                        }),
                        None => None,
                    },
                })
            })
            .collect::<Result<_>>()?,
        periodic_force: s.periodic_force.clone(),
        turbulence: match &s.turbulence {
            None => None,
            Some(t) => Some(crate::turbulence::TurbState {
                epsilon: t.epsilon,
                k: m.cells(&t.k)?,
                omega: m.cells(&t.omega)?,
                nu_t: m.cells(&t.nu_t)?,
                k_old: opt(m, &t.k_old, cells)?,
                omega_old: opt(m, &t.omega_old, cells)?,
                mu_eff: m.faces(&t.mu_eff)?,
                k_b: m.boundary(&t.k_b)?,
                omega_b: m.boundary(&t.omega_b)?,
                u_tau: m.boundary(&t.u_tau)?,
                y_plus: m.boundary(&t.y_plus)?,
                wall_blending: opt(m, &t.wall_blending, bnd)?,
                p_modified: m.cells(&t.p_modified)?,
                pb_modified: m.boundary(&t.pb_modified)?,
                wall_distance: m.cells(&t.wall_distance)?,
                zeta: match &t.zeta {
                    None => None,
                    Some(z) => Some(crate::turbulence::ZetaState {
                        zeta: m.cells(&z.zeta)?,
                        f: m.cells(&z.f)?,
                        zeta_old: opt(m, &z.zeta_old, cells)?,
                        zeta_b: m.boundary(&z.zeta_b)?,
                        f_b: m.boundary(&z.f_b)?,
                        t: m.cells(&z.t)?,
                    }),
                },
                amg: {
                    let mut kept = Vec::new();
                    for (slot, a) in &t.amg {
                        if let Some(a) = m.matrix(a)? {
                            kept.push((*slot, a));
                        }
                    }
                    kept
                },
                fr1: opt(m, &t.fr1, cells)?,
                // the output fields of the hybrid RANS-LES model (LES3)
                hybrid: t
                    .hybrid
                    .iter()
                    .map(|(name, v)| Ok((name.clone(), m.cells(v)?)))
                    .collect::<Result<_>>()?,
            }),
        },
    })
}

impl Restart {
    /// The content in the local order of a mesh with the identities
    /// `cell_id`, `face_id` (n_interior interior faces); false in the second
    /// value when the order differed (the multigrid matrix is then dropped).
    pub fn to_local(
        self,
        cell_id: &[u64],
        face_id: &[u64],
        n_interior: usize,
    ) -> Result<(Self, bool)> {
        let n_cells = cell_id.len();
        let mc = mapping(&self.cell_id, cell_id)?;
        let mf = mapping(&self.face_id, face_id)?;
        if mc.is_none() && mf.is_none() {
            return Ok((self, true));
        }
        let ident = |n: usize| (0..n).collect::<Vec<usize>>();
        let mc = mc.unwrap_or_else(|| ident(n_cells));
        let mf = mf.unwrap_or_else(|| ident(face_id.len()));
        anyhow::ensure!(
            mf[n_interior..].iter().all(|&i| i >= n_interior),
            "the restart file has another split of interior and boundary faces"
        );
        // boundary faces: the positions among the boundary faces
        let mb: Vec<usize> = mf[n_interior..].iter().map(|&i| i - n_interior).collect();
        let r = self.map_fields(&mut Reorder { mc, mf, mb }, cell_id, face_id)?;
        Ok((r, false))
    }

    /// Every array and matrix through `m` (see [`FieldMap`]); the result
    /// carries the identities `cell_id`, `face_id`. A matrix that `m`
    /// drops leaves its hierarchy to be rebuilt. The temperature of a
    /// conjugate case (on its own full mesh) and the points of a moving
    /// mesh are not mapped: the caller refuses them where they cannot be.
    pub fn map_fields(
        mut self,
        m: &mut dyn FieldMap,
        cell_id: &[u64],
        face_id: &[u64],
    ) -> Result<Self> {
        let state = {
            use anyhow::Context as _;
            map_state(&self.state, m).context("the fields of the level")?
        };
        self.state = state;
        if let Some((o, ..)) = &mut self.transient {
            let c3a = |m: &mut dyn FieldMap, u: &[Vec<f64>; 3]| -> Result<[Vec<f64>; 3]> {
                Ok([m.cells(&u[0])?, m.cells(&u[1])?, m.cells(&u[2])?])
            };
            use anyhow::Context as _;
            *o = OldLevels {
                u_old: c3a(m, &o.u_old).context("the velocity of the level before")?,
                m_old: m
                    .faces(&o.m_old)
                    .context("the fluxes of the level before")?,
                x_cur: m
                    .faces(&o.x_cur)
                    .context("the face differences of the level")?,
                x_old: m
                    .faces(&o.x_old)
                    .context("the face differences of the level before")?,
                g_old: o
                    .g_old
                    .iter()
                    .map(|v| m.cells(v))
                    .collect::<Result<_>>()
                    .context("the gradients of the level before")?,
                u_old2: o
                    .u_old2
                    .as_ref()
                    .map(|u| c3a(m, u))
                    .transpose()
                    .context("the velocity two levels before")?,
                ub_old: match &o.ub_old {
                    None => None,
                    Some(u) => Some([
                        m.boundary(&u[0])
                            .context("the boundary velocity of the level before")?,
                        m.boundary(&u[1])?,
                        m.boundary(&u[2])?,
                    ]),
                },
            };
        }
        for v in [&mut self.les_dynamic, &mut self.les_k]
            .into_iter()
            .flatten()
            .flatten()
        {
            *v = m.cells(v)?;
        }
        let two = self
            .two_fluid
            .as_mut()
            .map(|t| (&mut t.cells, &mut t.faces));
        let vof = self.vof.as_mut().map(|t| (&mut t.cells, &mut t.faces));
        for (what, t) in [("two-fluid", two), ("volume-of-fluid", vof)] {
            use anyhow::Context as _;
            let Some((cells, faces)) = t else {
                continue;
            };
            for (n, v) in cells {
                *v = m
                    .cells(v)
                    .with_context(|| format!("the {what} array {n}"))?;
            }
            for (n, v) in faces {
                *v = m
                    .faces(v)
                    .with_context(|| format!("the {what} array {n}"))?;
            }
        }
        if let Some(d) = &mut self.density {
            d.rho = m.cells(&d.rho)?;
            d.old = d.old.iter().map(|v| m.cells(v)).collect::<Result<_>>()?;
            if !d.gas_fraction.is_empty() {
                d.gas_fraction = m.cells(&d.gas_fraction)?;
            }
        }
        if let Some(a) = &mut self.all_speed {
            use anyhow::Context as _;
            if let Some([p, k]) = &a.old {
                a.old = Some([
                    m.cells(p)
                        .context("the pressure of the level before (all-speed form)")?,
                    m.cells(k)?,
                ]);
            }
            for v in [&mut a.shock_flux, &mut a.shock_kappa, &mut a.shock_watched] {
                if let Some(x) = v.take() {
                    *v = Some(m.faces(&x).context("the shock flux of the faces")?);
                }
            }
            if let Some(x) = a.inflow_mach.take() {
                a.inflow_mach = Some(m.boundary(&x)?);
            }
            let had = a.amg_matrix.is_some();
            a.amg_matrix = opt_matrix(m, &a.amg_matrix)?;
            if had && a.amg_matrix.is_none() {
                // the hierarchy is set up again at the next solve (a
                // setup that failed, a cheaper Jacobi or a stall stays:
                // the solves take the Jacobi preconditioner until the next
                // rebuild, on any number of ranks)
                a.multigrid = -1;
            }
        }
        if let Some(geo) = &mut self.geometry {
            geo.volumes = geo
                .volumes
                .iter()
                .map(|v| m.cells(v))
                .collect::<Result<_>>()?;
            geo.swept = geo
                .swept
                .iter()
                .map(|v| m.faces(v))
                .collect::<Result<_>>()?;
        }
        self.amg_matrix = opt_matrix(m, &self.amg_matrix)?;
        // plans of another cell order are rebuilt by the run
        self.multigrid = MultigridSeeds::default();
        // the momentum hierarchies (D179): `matrix` per hierarchy, `slot`
        // the hierarchy of each velocity component
        let mut sweep = crate::coupled::SweepState::default();
        for h in 0..3 {
            sweep.matrix[h] = opt_matrix(m, &self.sweep.matrix[h])?;
        }
        for i in 0..3 {
            sweep.slot[i] = self.sweep.slot[i].filter(|&h| sweep.matrix[h].is_some());
        }
        self.sweep = sweep;
        self.cell_id = cell_id.to_vec();
        self.face_id = face_id.to_vec();
        Ok(self)
    }
}

fn opt_matrix(m: &mut dyn FieldMap, a: &Option<Vec<f64>>) -> Result<Option<Vec<f64>>> {
    match a {
        Some(a) => m.matrix(a),
        None => Ok(None),
    }
}
