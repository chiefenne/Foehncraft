//! Where the loops of the flow solver run.
//!
//! The algorithms ([`crate::simplec`], [`crate::transient`]) are written once,
//! as a sequence of operations on device buffers ([`Buf`]); a
//! [`FlowDevice`] carries them out. The CPU device runs the single-source
//! bodies of `foehncraft_kernels::flow` in multi-threaded loops; a GPU device
//! (next step of stage 5) launches the same bodies compiled to PTX
//! (`gpu/ptx-kernels`) on device-resident data behind the same trait. Every
//! operation writes each output from one index only, so the result does not
//! depend on the number of threads (D31). The reductions of the CPU device
//! are exact (`foehncraft_core::exact`, MPI step W2), independent also of the
//! order of the cells and of the ranks; the GPU device keeps the fixed blocks
//! of `foehncraft_core::repro` until v1.1, so CPU and GPU agree to rounding,
//! not bitwise, in the meantime (owner decision of 2026-11-23).
//!
//! A device holds the static data of the run (mesh, geometry, least-squares
//! weights, boundary-condition arrays, matrix structure) and the linear
//! solvers (a backend of `foehncraft-fv`); the field buffers are allocated by
//! the algorithm and addressed by handle.

pub mod cpu;
pub mod kernel;

use crate::bc::BoundaryArrays;
use anyhow::Result;
use foehncraft_fv::amg::{AmgSettings, ReductionSettings, SlotSeed};
use foehncraft_fv::disc::{Discretisation, Soa3};
use foehncraft_fv::solver::Preconditioner;

/// Handle of a device buffer of f64 values.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Buf(pub(crate) u32);

impl Buf {
    /// The handle of the `i`-th buffer of an executor (executors number
    /// their buffers from 0 in the order of allocation).
    pub fn new(i: usize) -> Self {
        Self(i as u32)
    }

    /// Index of the buffer in its executor.
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

/// A parcel pass for the tracking kernel on the device (GPU plan G8): the
/// mesh of the walk, the gas of the flow and the packed parcels.
pub struct ParcelJob<'a> {
    /// The mesh arrays of the tracker.
    pub mesh: &'a foehncraft_kernels::parcel_track::TrackMesh<'a>,
    /// Cell centroids.
    pub centroid: &'a [[f64; 3]],
    /// A number that changes whenever an array of `mesh` or `centroid`
    /// changes: the device keeps its copies while it stays.
    pub stamp: u64,
    /// The gas velocity and its gradient on the device.
    pub u: Buf3,
    /// See `u`.
    pub grad_u: [Buf3; 3],
    /// Gas density per cell, where it varies.
    pub rho: Option<&'a [f64]>,
    /// The constant gas density.
    pub rho0: f64,
    /// Gas viscosity.
    pub mu: f64,
    /// The gas of the heat exchange, with an energy equation.
    pub heat: Option<ParcelHeat<'a>>,
    /// The turbulence of the gas on the device, for the dispersion of the
    /// parcels: k, ω or ε, and whether the second is ε.
    pub turbulence: Option<(Buf, Buf, bool)>,
    /// The vapour of the liquid in the gas, for drops that evaporate.
    pub vapour: Option<ParcelVapour<'a>>,
    /// The constants of the pass.
    pub cfg: foehncraft_kernels::parcel_track::TrackConfig,
    /// The parcels, `Shape::input` numbers of `shape` each.
    pub input: &'a [f64],
    /// Exchange records per parcel in the result, eddies per parcel with
    /// their normal numbers in `input`, and whether the drops evaporate.
    pub shape: foehncraft_kernels::parcel_track::Shape,
}

/// The vapour of the gas of a parcel pass ([`ParcelJob`]).
#[derive(Clone, Copy)]
pub struct ParcelVapour<'a> {
    /// Mass fraction of the vapour: the buffer of its species equation.
    pub y: Buf,
    /// Molar mass of the gas without the vapour per cell (kg/mol).
    pub m_gas: &'a [f64],
    /// Diffusivity of the vapour per cell (m²/s).
    pub diff: &'a [f64],
    /// The thermodynamic pressure p₀ (Pa).
    pub p0: f64,
}

/// The gas of the heat exchange of a parcel pass ([`ParcelJob`]).
#[derive(Clone, Copy)]
pub struct ParcelHeat<'a> {
    /// Temperature per cell: a buffer of the device, or host values.
    pub t: ParcelTemperature<'a>,
    /// Specific heat per cell; the device keeps its copy while the values
    /// stay.
    pub cp: &'a [f64],
    /// Thermal conductivity per cell, as `cp`.
    pub k: &'a [f64],
}

/// Where the gas temperature of a parcel pass is.
#[derive(Clone, Copy)]
pub enum ParcelTemperature<'a> {
    /// In a buffer of the device (the variable of the energy equation).
    Device(Buf),
    /// On the host.
    Host(&'a [f64]),
}

/// Three buffers, one per component.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Buf3 {
    /// x components.
    pub x: Buf,
    /// y components.
    pub y: Buf,
    /// z components.
    pub z: Buf,
}

impl Buf3 {
    /// The three handles in order.
    pub fn all(self) -> [Buf; 3] {
        [self.x, self.y, self.z]
    }
}

/// Which least-squares weights a gradient uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lsq {
    /// Weights of the velocity (outlet and symmetry stencil points
    /// projected).
    Velocity,
    /// Weights of the pressure (wall and symmetry points projected).
    Pressure,
}

/// ε² of the limiter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Eps2 {
    /// Per cell, Venkatakrishnan (stored on the device at creation).
    PerCell,
    /// One value, Venkatakrishnan–Wang.
    Single(f64),
    /// Per cell, from a buffer of the caller (a limiter constant K of its
    /// own, e.g. a scalar's).
    Cells(Buf),
}

/// The vertex stencil of the multi-dimensional limiting process (MLP): CSR
/// lists of the cells and boundary faces of every vertex and of the
/// vertices of every cell, and the vertex coordinates.
#[derive(Debug, Clone, Default)]
pub struct VertexStencil {
    /// Start of the cells of each vertex (one more entry than vertices).
    pub vert_ptr: Vec<u32>,
    /// The cells of the vertices.
    pub vert_cells: Vec<u32>,
    /// Start of the boundary faces of each vertex.
    pub bface_ptr: Vec<u32>,
    /// The boundary faces (boundary face indices) of the vertices.
    pub bfaces: Vec<u32>,
    /// Start of the vertices of each cell (one more entry than cells).
    pub cell_ptr: Vec<u32>,
    /// The vertices of the cells.
    pub cell_verts: Vec<u32>,
    /// Vertex coordinates x, y, z.
    pub points: [Vec<f64>; 3],
    /// On ranks (MPI step W7): the vertices on the processor faces, whose
    /// bounds the ranks that share them combine, and their global ids.
    /// Empty on one rank.
    pub shared: Vec<u32>,
    /// See `shared`.
    pub shared_id: Vec<u64>,
}

/// Inputs and output of [`FlowDevice::mlp_limiter`].
#[derive(Debug, Clone, Copy)]
pub struct MlpOps {
    /// The stencil of [`FlowDevice::vertex_setup`].
    pub slot: usize,
    /// Cell values.
    pub phi: Buf,
    /// Boundary coefficient a per boundary face.
    pub bc_a: Buf,
    /// Boundary constant b per boundary face.
    pub bc_b: Buf,
    /// Cell gradient.
    pub grad: Buf3,
    /// Limiter function: 0 Barth–Jespersen, 2 Venkatakrishnan, 3, 4, 5
    /// Nishikawa R3, R4, R5.
    pub func: u32,
    /// Threshold ε in the units of φ.
    pub eps: f64,
    /// Factor of ε per cell (`None`: one ε for all cells).
    pub eps_cell: Option<Buf>,
    /// Relaxation β of ψ between calls (1: the new value; below 1 `out`
    /// holds the last ψ).
    pub relax: f64,
    /// Output ψ per cell.
    pub out: Buf,
}

/// Inputs and outputs of [`FlowDevice::boundary_values`].
#[derive(Debug, Clone, Copy)]
pub struct BoundaryArgs {
    /// Cell velocity.
    pub u: Buf3,
    /// Velocity gradients.
    pub grad_u: [Buf3; 3],
    /// Cell pressure.
    pub p: Buf,
    /// Pressure gradient.
    pub grad_p: Buf3,
    /// Face mass flux.
    pub mass_flux: Buf,
    /// Prescribed boundary velocity (faces with the fixed rule).
    pub ub_set: Buf3,
    /// New boundary velocity (output).
    pub ub: Buf3,
    /// New boundary pressure (output).
    pub pb: Buf,
}

/// Inputs of [`FlowDevice::momentum_faces`].
#[derive(Debug, Clone, Copy)]
pub struct MomentumFaceArgs {
    /// Convecting face mass flux.
    pub mass_flux: Buf,
    /// Cell velocity.
    pub u: Buf3,
    /// Velocity of the central correction (`u`, or extrapolated in time).
    pub uc: Buf3,
    /// Velocity gradients.
    pub grad_u: [Buf3; 3],
    /// Limiter per component.
    pub psi: Buf3,
    /// Boundary velocity.
    pub ub: Buf3,
    /// 1 linear upwind, 0 upwind.
    pub blend: f64,
    /// Fraction of the bounded central scheme.
    pub central: f64,
    /// The per-face central fraction (D174) in place of `central` on the
    /// interior faces; `None`: `central` everywhere.
    pub face_central: Option<Buf>,
    /// β of its bounding.
    pub beta: f64,
    /// 1 with the non-orthogonal correction.
    pub nonorth: f64,
    /// 1 with convection.
    pub convection: f64,
    /// 1 with the transposed viscous stress (turbulent flow).
    pub transposed: f64,
    /// 1 for its trace-free form (cell-quality remediation, D50).
    pub trace_free: f64,
    /// 1 with the transposed stress also on outflow faces (step 41, P1).
    pub outflow_stress: f64,
    /// Output c_P.
    pub cp: Buf,
    /// Output c_N.
    pub cn: Buf,
    /// Output b_f per component.
    pub bf: Buf3,
}

/// Inputs of [`FlowDevice::blend_faces`] (the wiggle sensor of D174).
#[derive(Debug, Clone, Copy)]
pub struct BlendFaceArgs {
    /// Cell velocity.
    pub u: Buf3,
    /// Velocity gradients.
    pub grad_u: [Buf3; 3],
    /// Central fraction per face before the sensor; `None`: `central`.
    pub base: Option<Buf>,
    /// Central fraction where `base` is `None`.
    pub central: f64,
    /// Fraction of the central part a full wiggle takes off.
    pub upwind: f64,
    /// Noise threshold relative to the larger speed of the two cells.
    pub threshold: f64,
    /// Output: central fraction per face.
    pub out: Buf,
}

/// Inputs and outputs of [`FlowDevice::sgs_cells`] and
/// [`FlowDevice::sgs_faces`] (the subgrid model of LES, step 37, LES6).
#[derive(Debug, Clone, Copy)]
pub struct SgsOps {
    /// Velocity gradients.
    pub grad_u: [Buf3; 3],
    /// The filter width Δ per cell.
    pub delta: Buf,
    /// The model (`foehncraft_kernels::turb::sgs::SIGMA` …).
    pub model: u32,
    /// The model constant.
    pub constant: f64,
    /// ν_sgs per cell: written by `sgs_cells` (with its halo on ranks),
    /// read by `sgs_faces`.
    pub nu: Buf,
    /// The laminar viscosity per face.
    pub mu: Buf,
    /// μ_w of the wall model per boundary face (where > 0).
    pub wall: Option<Buf>,
}

/// The operations of [`FlowDevice::sgs_interface`]: the subgrid terms at an
/// interface and the one-equation model of a large-eddy simulation (step
/// 38, LM3, kernels [`foehncraft_kernels::turb::sgs_interface`]). Cell
/// outputs that faces read get their halo on ranks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SgsInterfaceOp {
    /// τ_α per cell (m/s) → `out3`: from `alpha`, `u` (scale similarity) or
    /// `alpha`, `grad`, `gnorm`, `grad_u` (bimodal, `mode`); `delta`, `c`.
    AlphaFlux,
    /// τ_α·S per face from `tau` → `out`.
    AlphaFaces,
    /// The shares of the outflow (`out`) and the inflow (`out2`) per cell
    /// that keep α in [0, 1] over `dt`, from `face`, `alpha`.
    AlphaRoom,
    /// The limited flux per face from `face`, `give`, `take` → `out`.
    AlphaLimit,
    /// α per cell after the fluxes `face` over `dt`, from `alpha` → `out`.
    AlphaUpdate,
    /// The subgrid surface tension per cell (N/m³) → `out3`, its power
    /// (W/m³) → `out`, from `grad`, `gnorm`, `kappa`, `u`, `delta`, `sigma`,
    /// `c`.
    TensionCells,
    /// The face offsets `face` with those of the force `force` → `out`.
    TensionFaces,
    /// The factor of ν_sgs per cell near the interface from `alpha`,
    /// `alpha_s`, `gnorm`, `delta`, `c`, the side `mode` → `out`.
    Damping,
    /// ν_sgs = C_k Δ √k per cell from `k`, `delta`, `c` → `out`.
    KViscosity,
    /// The equilibrium value of k from `grad_u`, `delta`, `c`, `c2`, `tiny`
    /// → `out`.
    KStart,
    /// S_u → `out` and S_p → `out2` of the equation of k from `k`, `nu`,
    /// `grad_u`, `delta`, `c2`, `tiny`, with `power` and `tau` · `weight`
    /// where they are given.
    KSources,
    /// The central fraction per face from `face` (or `c`), at most `c2` at
    /// the interface of `alpha` → `out`.
    Blend,
}

/// The buffers of one [`FlowDevice::sgs_interface`] call.
#[derive(Clone, Copy, Debug, Default)]
pub struct SgsInterfaceBufs {
    /// Velocity gradients.
    pub grad_u: Option<[Buf3; 3]>,
    /// Cell velocity.
    pub u: Option<Buf3>,
    /// α per cell.
    pub alpha: Option<Buf>,
    /// The smoothed α̃ per cell.
    pub alpha_s: Option<Buf>,
    /// ∇α̃ per cell.
    pub grad: Option<Buf3>,
    /// |∇α̃| per cell.
    pub gnorm: Option<Buf>,
    /// The curvature per cell.
    pub kappa: Option<Buf>,
    /// The filter width per cell.
    pub delta: Option<Buf>,
    /// k per cell.
    pub k: Option<Buf>,
    /// ν_sgs per cell.
    pub nu: Option<Buf>,
    /// τ_α per cell.
    pub tau: Option<Buf3>,
    /// The subgrid surface-tension force per cell.
    pub force: Option<Buf3>,
    /// Its power per cell.
    pub power: Option<Buf>,
    /// A face array (see the operation).
    pub face: Option<Buf>,
    /// The share of the outflow per cell.
    pub give: Option<Buf>,
    /// The share of the inflow per cell.
    pub take: Option<Buf>,
    /// (ρ₁ − ρ₂) g.
    pub weight: [f64; 3],
    /// The first constant.
    pub c: f64,
    /// The second constant.
    pub c2: f64,
    /// σ (N/m).
    pub sigma: f64,
    /// The time step (s).
    pub dt: f64,
    /// The smallest gradient of an interface (1/m), or the floor of k.
    pub tiny: f64,
    /// The model or the side.
    pub mode: u32,
    /// Output.
    pub out: Option<Buf>,
    /// Second output.
    pub out2: Option<Buf>,
    /// Vector output.
    pub out3: Option<Buf3>,
}

/// The inlet faces of one synthetic inflow ([`FlowDevice::synthetic_setup`];
/// step 37, LES4, GPU plan G6).
#[derive(Debug, Clone, Copy)]
pub struct SyntheticInlet<'a> {
    /// The boundary face (face − interior faces) of each inlet face.
    pub faces: &'a [u32],
    /// The centroid of each inlet face.
    pub x: &'a [Vec<f64>; 3],
    /// The set velocity of each inlet face.
    pub base: &'a [Vec<f64>; 3],
    /// The curl of a vector potential (`false`: the tent functions of the
    /// synthetic-eddy method).
    pub divergence_free: bool,
    /// The eddy size σ.
    pub sigma: f64,
    /// The number of eddies.
    pub eddies: usize,
    /// The Cholesky factor of the Reynolds stresses: a₀₀, a₁₀, a₁₁, a₂₀,
    /// a₂₁, a₂₂.
    pub a: [f64; 6],
}

/// The columns of the wall model of a large-eddy simulation
/// ([`FlowDevice::wall_model_setup`]; step 37, LES5, GPU plan G6): per
/// column the wall face and the cells along the wall normal; a slot is one
/// cell of one column.
#[derive(Debug, Clone, Copy)]
pub struct WallColumns<'a> {
    /// The boundary face (face − interior faces) of each column.
    pub face: &'a [u32],
    /// The first slot of each column (columns + 1 entries).
    pub ptr: &'a [u32],
    /// The cell of each slot.
    pub cells: &'a [u32],
    /// The wall distance of each slot.
    pub dist: &'a [f64],
    /// The unit normal of each column, into the fluid.
    pub normal: &'a [Vec<f64>; 3],
    /// The total-shear-stress-conserved correction is on (its averages get
    /// their buffers).
    pub tssc: bool,
}

/// One update of the wall model ([`FlowDevice::wall_model`]).
#[derive(Debug, Clone, Copy)]
pub struct WallModelOps {
    /// Cell velocity.
    pub u: Buf3,
    /// Boundary velocity.
    pub ub: Buf3,
    /// ν_sgs per cell (corrected below the exchange points with TSSC).
    pub nu_sgs: Buf,
    /// Output: μ_w per boundary face, written at the wall faces of the
    /// columns.
    pub wall: Buf,
    /// The cell layer of the exchange point, from 1.
    pub layer: usize,
    /// The first update of a time step.
    pub new_step: bool,
    /// The time filter of the exchange velocity: ε = min(Δt/T, 1) and
    /// whether this is the first update of the run.
    pub filter: Option<(f64, bool)>,
    /// TSSC: ε of the running averages and whether they are settled.
    pub tssc: Option<(f64, bool)>,
}

/// Inputs and outputs of the dynamic procedure of the subgrid models
/// ([`FlowDevice::sgs_dyn_germano`], [`FlowDevice::sgs_dyn_average`],
/// [`FlowDevice::sgs_dyn_cells`]; step 37, item 7).
#[derive(Debug, Clone, Copy)]
pub struct SgsDynOps {
    /// Velocity gradients.
    pub grad_u: [Buf3; 3],
    /// Cell velocity.
    pub u: Buf3,
    /// The filter width Δ per cell.
    pub delta: Buf,
    /// The model (`foehncraft_kernels::turb::sgs::SIGMA` …).
    pub model: u32,
    /// The quantities of the test filter per cell (cell buffers).
    pub q: [Buf; foehncraft_kernels::turb::sgs_dynamic::N],
    /// A fixed (Δ̂/Δ)² where > 0; 0: from the stencil's second moment.
    pub ratio2: f64,
    /// L:M per cell.
    pub lm: Buf,
    /// M:M per cell.
    pub mm: Buf,
    /// The Lagrangian averages of the last step.
    pub i_lm: Buf,
    /// See `i_lm`.
    pub i_mm: Buf,
    /// The Lagrangian averages of this step (output).
    pub i_lm_new: Buf,
    /// See `i_lm_new`.
    pub i_mm_new: Buf,
    /// Face mass flux.
    pub mass: Buf,
    /// The time step.
    pub dt: f64,
    /// θ of the Lagrangian time scale.
    pub theta: f64,
    /// The averages of the last step are not set yet.
    pub first: bool,
    /// The static coefficient of the first step.
    pub c0: f64,
    /// The upper clip of the coefficient.
    pub cmax: f64,
    /// The coefficient per cell.
    pub coef: Buf,
    /// ν_sgs per cell (output of `sgs_dyn_cells`, with its halo on ranks).
    pub nu: Buf,
}

/// Time terms of a momentum row.
#[derive(Debug, Clone, Copy)]
pub struct TimeTerms {
    /// a₀, −a₁ and −a₂ of the backward difference; the rows take
    /// ρ_P a / Δt with the cell density.
    pub a: [f64; 3],
    /// Δt.
    pub dt: f64,
    /// 1/Δτ_P per cell in place of `dt`: the pseudo-time step of each cell
    /// of a steady all-speed run (step 33, stage AS9a).
    pub inv_dt: Option<Buf>,
    /// uⁿ.
    pub u_old: Buf3,
    /// uⁿ⁻¹ (used when `a[2]` is not zero).
    pub u_old2: Buf3,
    /// 1 − θ and the old spatial operator (Crank–Nicolson); weight 0: none.
    pub explicit: (f64, Buf3),
}

/// Inputs and outputs of [`FlowDevice::momentum_rows`].
#[derive(Debug, Clone, Copy)]
pub struct MomentumRowArgs {
    /// Face coefficients.
    pub cp: Buf,
    /// See `cp`.
    pub cn: Buf,
    /// Deferred parts.
    pub bf: Buf3,
    /// Pressure gradient.
    pub grad_p: Buf3,
    /// Body force per unit volume.
    pub body_force: [f64; 3],
    /// Current velocity (relaxation).
    pub u: Buf3,
    /// α_u.
    pub alpha: f64,
    /// θ.
    pub theta: f64,
    /// Time terms (None: steady).
    pub time: Option<TimeTerms>,
    /// Brinkman sink s_P (kg/s) per cell of immersed bodies (L13 stage 1,
    /// D226); None: none.
    pub sink: Option<Buf>,
    /// Output: matrix values.
    pub val: Buf,
    /// Output: right-hand sides.
    pub rhs: Buf3,
    /// Output: D.
    pub d: Buf,
    /// Output: D^s.
    pub ds: Buf,
    /// Output: D^C.
    pub dc: Buf,
    /// Output: relaxed diagonal per component.
    pub diag: Buf3,
}

/// Inputs of [`FlowDevice::mass_flux`].
#[derive(Debug, Clone, Copy)]
pub struct FluxArgs {
    /// Cell velocity.
    pub u: Buf3,
    /// Velocity gradients.
    pub grad_u: [Buf3; 3],
    /// Cell pressure.
    pub p: Buf,
    /// Pressure gradient.
    pub grad_p: Buf3,
    /// Boundary pressure.
    pub pb: Buf,
    /// Boundary velocity.
    pub ub: Buf3,
    /// D per cell; None: the plain interpolated flux (no pressure terms).
    pub d: Option<Buf>,
    /// Relaxation term per face.
    pub relax: Buf,
    /// Time-step term: (D^s, Y, α_u).
    pub time: Option<(Buf, Buf, f64)>,
    /// The velocity limiter of the bounded face velocity (cell-quality
    /// remediation, D50); None: the face velocity with the interpolated
    /// gradient.
    pub bounded: Option<Buf3>,
}

/// Inputs and outputs of [`FlowDevice::scalar_faces`].
#[derive(Debug, Clone, Copy)]
pub struct ScalarFaceArgs {
    /// Boundary coefficient a per boundary face.
    pub bc_a: Buf,
    /// Boundary constant b per boundary face.
    pub bc_b: Buf,
    /// Jump per periodic face (`None`: plain periodic).
    pub jump: Option<Buf>,
    /// Convecting face mass flux.
    pub mass_flux: Buf,
    /// ρΓ per face (kg/(m s)).
    pub gamma: Buf,
    /// Cell values.
    pub phi: Buf,
    /// Cell gradient.
    pub grad: Buf3,
    /// Limiter per cell.
    pub psi: Buf,
    /// 1 linear upwind, 0 upwind.
    pub blend: f64,
    /// Fraction of the bounded central scheme.
    pub central: f64,
    /// β of its bounding.
    pub beta: f64,
    /// 1 with the non-orthogonal correction.
    pub nonorth: f64,
    /// 1: linear-upwind face values clipped between the two cell values
    /// of the face ([`foehncraft_kernels::fv::clip_increment`]).
    pub bound: f64,
    /// Output c_P.
    pub cp: Buf,
    /// Output c_N.
    pub cn: Buf,
    /// Output b_f.
    pub bf: Buf,
}

/// Time terms of a scalar row.
#[derive(Debug, Clone, Copy)]
pub struct ScalarTime {
    /// 1/Δt.
    pub inv_dt: f64,
    /// a₀, a₁, a₂ of the backward difference.
    pub a: [f64; 3],
    /// φⁿ.
    pub old: Buf,
    /// φⁿ⁻¹ (read when a₂ ≠ 0).
    pub old2: Buf,
    /// Bounds of the bounded BDF2 (±∞: none).
    pub bounds: (f64, f64),
}

/// Inputs and outputs of [`FlowDevice::scalar_rows`].
#[derive(Debug, Clone, Copy)]
pub struct ScalarRowArgs {
    /// Face coefficients.
    pub cp: Buf,
    /// See `cp`.
    pub cn: Buf,
    /// Deferred parts.
    pub bf: Buf,
    /// Convecting face mass flux.
    pub mass_flux: Buf,
    /// Current cell values.
    pub phi: Buf,
    /// S_u per cell (the unit of φ per second), if any.
    pub su: Option<Buf>,
    /// S_p ≤ 0 per cell (1/s), if any.
    pub sp: Option<Buf>,
    /// α.
    pub alpha: f64,
    /// Time terms (None: steady).
    pub time: Option<ScalarTime>,
    /// Fixed values: (mask, values) per cell (the ω of SST in the near-wall
    /// cells), if any.
    pub fix: Option<(Buf, Buf)>,
    /// A positive variable: the deferred corrections split by sign (k, ω).
    pub positive: bool,
    /// Pseudo-time coefficient ρ V/Δτ per cell of a steady iteration
    /// ([`FlowDevice::pseudo_coefficient`]), if any.
    pub pseudo: Option<Buf>,
    /// The heat capacity ρ c_p per cell of the energy equation (stage
    /// 7a1), in place of the density in the time and source terms; `None`:
    /// the density.
    pub capacity: Option<Buf>,
    /// Output: matrix values.
    pub val: Buf,
    /// Output: right-hand side.
    pub rhs: Buf,
    /// Output: relaxed diagonal.
    pub diag: Buf,
    /// Output: 1 where the bounded BDF2 fell back to first order.
    pub order: Buf,
}

/// The static arrays of the wall treatment (stage 6, D134), uploaded once
/// by [`FlowDevice::wall_setup`].
#[derive(Debug, Clone, Default)]
pub struct WallStatic {
    /// The wall faces (global face index), in face order.
    pub faces: Vec<u32>,
    /// The near-wall cells (owners of the wall faces), ascending.
    pub cells: Vec<u32>,
    /// Start of each near-wall cell's slots (length cells + 1).
    pub ptr: Vec<u32>,
    /// Wall-face slots of the cells (indices into `faces`), in face order.
    pub slots: Vec<u32>,
    /// The sample cell of each wall face (cut-cell walls, L13 stage 2c),
    /// `u32::MAX` for none; empty: no wall face samples.
    pub sample: Vec<u32>,
}

/// Inputs and outputs of [`FlowDevice::sst_cells`].
#[derive(Debug, Clone, Copy)]
pub struct SstCellOps {
    /// Velocity gradient.
    pub grad_u: [Buf3; 3],
    /// k.
    pub k: Buf,
    /// ω.
    pub w: Buf,
    /// ∇k.
    pub grad_k: Buf3,
    /// ∇ω.
    pub grad_w: Buf3,
    /// Wall distance.
    pub d: Buf,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids); `None`: `nu` everywhere.
    pub nu_cell: Option<Buf>,
    /// Constants.
    pub c: foehncraft_kernels::turb::sst::SstConstants,
    /// Options.
    pub o: foehncraft_kernels::turb::sst::SstOptions,
    /// Added sources of k and ω, if any.
    pub add: Option<(Buf, Buf)>,
    /// The weight and the value of the wall production per cell (the
    /// automatic wall treatment), if any.
    pub wall: Option<(Buf, Buf)>,
    /// f_r1 of the curvature correction per cell (D170), if any.
    pub fr1: Option<Buf>,
    /// Output ν_t.
    pub nu_t: Buf,
    /// Output F₁.
    pub f1: Buf,
    /// Output P̃_k.
    pub pk: Buf,
    /// Outputs S_u, S_p of k and of ω (None: ν_t, F₁, P̃_k only).
    pub sources: Option<[Buf; 4]>,
    /// Output σ_k ν_t.
    pub dk: Buf,
    /// Output σ_ω ν_t.
    pub dw: Buf,
    /// Output: 1 where the ν_t cap acted.
    pub capped: Buf,
    /// Hybrid RANS-LES (step 37, LES3), if any.
    pub hybrid: Option<HybridOps>,
}

/// The hybrid RANS-LES part of [`SstCellOps`] (step 37, LES3).
#[derive(Debug, Clone, Copy)]
pub struct HybridOps {
    /// `foehncraft_kernels::turb::hybrid::DDES` or `IDDES`.
    pub mode: u32,
    /// Δ of DDES per cell.
    pub delta: Buf,
    /// The largest extent per cell.
    pub h_max: Buf,
    /// The smallest extent per cell.
    pub h_min: Buf,
    /// Output: the LES-mode indicator per cell.
    pub les: Buf,
}

/// Inputs and outputs of [`FlowDevice::curvature_cells`] (D170).
#[derive(Debug, Clone, Copy)]
pub struct CurvatureOps {
    /// Velocity gradient.
    pub grad_u: [Buf3; 3],
    /// DS_ij/Dt (xx, yy, zz, xy, yz, zx).
    pub dsdt: [Buf; 6],
    /// ω.
    pub w: Buf,
    /// Ω^rot per cell (None: `rot` in every cell).
    pub omega_rot: Option<Buf3>,
    /// See `omega_rot`.
    pub rot: [f64; 3],
    /// Rotation of the frame of a relative velocity.
    pub spin: [f64; 3],
    /// Constants.
    pub c: foehncraft_kernels::turb::sst::SstConstants,
    /// Width of the smooth limits.
    pub smooth: f64,
    /// Output f_r1.
    pub out: Buf,
}

/// Inputs and outputs of [`FlowDevice::keps_cells`].
#[derive(Debug, Clone, Copy)]
pub struct KepsCellOps {
    /// Velocity gradient.
    pub grad_u: [Buf3; 3],
    /// k.
    pub k: Buf,
    /// ε.
    pub e: Buf,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids); `None`: `nu` everywhere.
    pub nu_cell: Option<Buf>,
    /// Constants.
    pub c: foehncraft_kernels::turb::keps::KepsConstants,
    /// Options.
    pub o: foehncraft_kernels::turb::keps::KepsOptions,
    /// Added sources of k and ε, if any.
    pub add: Option<(Buf, Buf)>,
    /// The weight and the weighted value of the wall production per cell,
    /// if any.
    pub wall: Option<(Buf, Buf)>,
    /// Output ν_t.
    pub nu_t: Buf,
    /// Output C_μ.
    pub c_mu: Buf,
    /// Output P_k.
    pub pk: Buf,
    /// Outputs S_u, S_p of k and of ε (None: ν_t, C_μ, P_k only).
    pub sources: Option<[Buf; 4]>,
    /// Output ν_t/σ_k.
    pub dk: Buf,
    /// Output ν_t/σ_ε.
    pub de: Buf,
    /// Output: 1 where the ν_t cap acted.
    pub capped: Buf,
}

/// Inputs and outputs of [`FlowDevice::zeta_f_cells`].
#[derive(Debug, Clone, Copy)]
pub struct ZetaFCellOps {
    /// Velocity gradient.
    pub grad_u: [Buf3; 3],
    /// k.
    pub k: Buf,
    /// ε.
    pub e: Buf,
    /// ζ.
    pub zeta: Buf,
    /// f.
    pub f: Buf,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids); `None`: `nu` everywhere.
    pub nu_cell: Option<Buf>,
    /// Constants.
    pub c: foehncraft_kernels::turb::zeta_f::ZetaFConstants,
    /// Options.
    pub o: foehncraft_kernels::turb::zeta_f::ZetaFOptions,
    /// Added sources of k, ε and ζ and the added right-hand side of f, if
    /// any.
    pub add: Option<[Buf; 4]>,
    /// The weight and the weighted value of the wall production per cell,
    /// if any.
    pub wall: Option<(Buf, Buf)>,
    /// The wall distance per cell.
    pub dist: Buf,
    /// Output ν_t.
    pub nu_t: Buf,
    /// Output T.
    pub t: Buf,
    /// Output L².
    pub l2: Buf,
    /// Output P_k.
    pub pk: Buf,
    /// Outputs S_u, S_p of k, of ε and of ζ, and S_u (the right-hand
    /// side) and S_p of f (None: ν_t, T, L², P_k only).
    pub sources: Option<[Buf; 8]>,
    /// Output ν_t/σ_k.
    pub dk: Buf,
    /// Output ν_t/σ_ε.
    pub de: Buf,
    /// Output ν_t/σ_ζ.
    pub dz: Buf,
    /// Output: 1 where the ν_t cap acted.
    pub capped: Buf,
    /// The elliptic-blending model: ∇k, ∇φ, Σ (∂_l ∂_j U_i)² and
    /// ∇·(ν_t/σ_k ∇k) per cell.
    pub eb: Option<(Buf3, Buf3, Buf, Buf)>,
}

/// Inputs and outputs of [`FlowDevice::turb_faces`].
#[derive(Debug, Clone, Copy)]
pub struct TurbFaceOps {
    /// ν_t per cell.
    pub nu_t: Buf,
    /// σ_k ν_t per cell.
    pub dk: Buf,
    /// σ_ω ν_t per cell.
    pub dw: Buf,
    /// Laminar viscosity per face.
    pub mu: Buf,
    /// 1 on the wall faces (per boundary face).
    pub wall: Buf,
    /// Output μ + ρ ν_t per face (the device's face viscosity).
    pub mu_eff: Buf,
    /// Output ρ(ν + σ_k ν_t) per face.
    pub gamma_k: Buf,
    /// Output ρ(ν + σ_ω ν_t) per face.
    pub gamma_w: Buf,
    /// k-ε-ζ-f: ν_t/σ_ζ and L² per cell, and the outputs ρ(ν + ν_t/σ_ζ)
    /// and ρ L² per face.
    pub zeta_f: Option<[Buf; 4]>,
    /// Factor of the molecular viscosity in the diffusivities of k, ε/ω
    /// and ζ: 1; ½ for the elliptic-blending model.
    pub mol: f64,
}

/// Inputs and outputs of [`FlowDevice::scalar_turb_faces`].
#[derive(Debug, Clone, Copy)]
pub struct ScalarTurbOps {
    /// Laminar viscosity per face.
    pub mu: Buf,
    /// The face viscosity of the flow (μ + ρ ν_t).
    pub mu_eff: Buf,
    /// ρ Γ per face (molecular).
    pub gamma0: Buf,
    /// 1 on the wall faces (per boundary face).
    pub wall: Buf,
    /// q d_n per boundary face.
    pub fq: Buf,
    /// 0 on fixed-value faces, 1 otherwise (per boundary face).
    pub bc_a: Buf,
    /// Model of Pr_t (`turb::thermal::PRT_*`) and its constant.
    pub prt: (u32, f64),
    /// Its constant per face instead (a Pr_t per fluid region, D194).
    pub prt_face: Option<Buf>,
    /// Output: the face diffusivity.
    pub gamma: Buf,
    /// Output: b of the flux faces (per boundary face).
    pub bc_b: Buf,
}

/// Inputs and outputs of [`FlowDevice::scalar_wall_faces`].
#[derive(Debug, Clone, Copy)]
pub struct ScalarWallOps {
    /// y⁺ per wall face.
    pub y_plus: Buf,
    /// Laminar viscosity per face.
    pub mu: Buf,
    /// ρ Γ per face (molecular).
    pub gamma0: Buf,
    /// q d_n per boundary face.
    pub fq: Buf,
    /// 0 on fixed-value faces, 1 otherwise (per boundary face).
    pub bc_a: Buf,
    /// Thermal wall law (`turb::thermal::KADER`, …).
    pub law: u32,
    /// Pr_t of the log layer.
    pub prt: f64,
    /// Pr_t per face instead (a Pr_t per fluid region, D194).
    pub prt_face: Option<Buf>,
    /// T⁺ is taken at ỹ⁺ = max(y⁺, `y_floor`) (11.06 with the scalable
    /// momentum treatment, else 0).
    pub y_floor: f64,
    /// Output: the wall-face diffusivity (per face).
    pub gamma: Buf,
    /// Output: b of the flux faces (per boundary face).
    pub bc_b: Buf,
    /// Output T⁺ per wall face, if wanted.
    pub t_plus: Option<Buf>,
}

/// Inputs and outputs of [`FlowDevice::wall_faces`].
#[derive(Debug, Clone, Copy)]
pub struct WallFaceOps {
    /// Unit normals per wall face.
    pub normal: Buf3,
    /// y_P per wall face.
    pub y: Buf,
    /// The exact distance of the sample cell per wall face (with the
    /// `sample` of [`WallStatic`]); `None`: no sampling.
    pub y_sample: Option<Buf>,
    /// k_s per wall face.
    pub ks: Buf,
    /// Cell velocity.
    pub u: Buf3,
    /// Boundary velocity.
    pub ub: Buf3,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids); `None`: `nu` everywhere.
    pub nu_cell: Option<Buf>,
    /// Treatment.
    pub treatment: u32,
    /// Constants.
    pub c: foehncraft_kernels::turb::sst::SstConstants,
    /// Constants of the k-ε family.
    pub ke: foehncraft_kernels::turb::keps::KepsConstants,
    /// k per cell.
    pub k: Buf,
    /// C_s per wall face.
    pub cs: Buf,
    /// u_τ per wall face (input of the last iteration and output).
    pub u_tau: Buf,
    /// Output y⁺ per wall face.
    pub y_plus: Buf,
    /// Output per wall face: the y⁺ of the thermal law (y* = C_μ^¼ k_P^½
    /// y_P/ν of the k-ε family and ζ-f/EB, y⁺ of SST).
    pub y_star: Buf,
    /// Output ω per wall face.
    pub omega: Buf,
    /// Output viscous weight per wall face.
    pub blending: Buf,
    /// Output: the viscous weight of the wall treatment per wall face for
    /// the output (the wall field `blending`; not used by the solver).
    pub viscous_weight: Buf,
    /// Output: the weighted wall production per wall face.
    pub pk: Buf,
    /// Output: the weight of the wall production per wall face.
    pub prod_w: Buf,
    /// Output μ_w into the face viscosity.
    pub mu_eff: Buf,
    /// Output wall values of k and ω (bc_b, per boundary face).
    pub k_b: Buf,
    /// See `k_b`.
    pub w_b: Buf,
    /// k-ε-ζ-f: ζ per cell and the output wall value of f per boundary
    /// face.
    pub zeta_f: Option<(Buf, Buf)>,
    /// N_ζ of the f wall value (1: ζ-f, 2: ζ-f₀).
    pub n_zeta: f64,
    /// The compound treatment of 2023: the velocity gradient and the
    /// pressure gradient per cell (C_U of the non-equilibrium factor).
    pub non_eq: Option<([Buf3; 3], Buf3)>,
}

/// Inputs and outputs of [`FlowDevice::wall_cells`].
#[derive(Debug, Clone, Copy)]
pub struct WallCellOps {
    /// ω per wall face.
    pub omega: Buf,
    /// Area weight per wall face (0 on rough faces).
    pub weight: Buf,
    /// Viscous weight of the blending per wall face.
    pub blending: Buf,
    /// Weighted wall production per wall face.
    pub pk: Buf,
    /// Weight of the wall production per wall face.
    pub prod_w: Buf,
    /// Output: the area mean of `pk` per cell.
    pub wall_pk: Buf,
    /// Output: the area mean of `prod_w` per cell.
    pub prod_mask: Buf,
    /// Output: the fixed value of ω per cell.
    pub fix_val: Buf,
    /// Output: its weight per cell (0 off the near-wall cells).
    pub fix_mask: Buf,
    /// The fixed variable, moved to the fixed value by the weight in the
    /// near-wall cells (the k-ε family), or none.
    pub phi: Option<Buf>,
}

/// Static data of a device.
pub struct Setup<'a> {
    /// Discretisation (geometry, velocity weights, matrix structure).
    pub disc: &'a Discretisation,
    /// Least-squares weights of the pressure.
    pub lsq_p: &'a Soa3,
    /// Boundary arrays.
    pub bc: &'a BoundaryArrays,
    /// Density.
    pub rho: f64,
    /// Dynamic viscosity (when it is the same on every face).
    pub mu: f64,
    /// Viscosity per face (D94), or `None` for `mu` everywhere.
    pub mu_face: Option<&'a [f64]>,
    /// ε² of the Venkatakrishnan limiter per cell (empty: unused).
    pub eps2: &'a [f64],
    /// CPU threads.
    pub threads: Option<usize>,
    /// The other ranks, when the run is one rank of several (MPI step W5;
    /// the CPU device only).
    pub ranks: Option<foehncraft_mesh::decompose::Ranks>,
}

/// The volume-of-fluid operations (L3, stage MP1): which body of
/// `foehncraft_kernels::vof` [`FlowDevice::vof`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VofOp {
    /// α_f per face from `flux`, `alpha`, `grad`, `alpha_b` → `out`; on a
    /// deforming mesh `gnorm` the volumes of the start of the step and `s`
    /// the part of it done.
    Faces,
    /// α per cell from `flux`, `alpha_f`, `alpha` → `out`, clipped volume
    /// → `out2`; `kappa` (optional) the α sink rate of a phase change
    /// (1/s, MP2); `gnorm` (optional) the volumes of the start of the step
    /// on a deforming mesh, with `beta` and `s` the parts of the step done
    /// at the start and at the end of the sub-step.
    Update,
    /// Σ_out |F|/V per cell from `flux` → `out`.
    OutflowRate,
    /// α̃ per cell from `alpha` → `out`.
    Smooth,
    /// ∇ per cell of `alpha` → `out3`, its norm → `out`.
    Gradient,
    /// The gradient `grad` per cell turned to the contact angle of its
    /// walls (cos θ per boundary face in `alpha_b`) → `out3`.
    Contact,
    /// κ per cell from `grad` (δ = `s`; `alpha_b`, optional, as for
    /// `Contact`) → `out`.
    Curvature,
    /// σ κ_f (α_N − α_P) per face from `alpha`, `kappa`, `gnorm` (σ = `s`)
    /// → `out`.
    Tension,
    /// The balanced pressure force ρ_P R_P[g_f/ρ_f] + `grad` per cell of φ =
    /// `alpha` with the face offsets `alpha_f`, ρ_f = `flux`, ρ = `kappa`
    /// and the boundary values `alpha_b` → `out3`; `s` > 0 (a phase
    /// change, MP2) caps ρ_P/ρ_f at 1; `gnorm` (optional) the acceleration
    /// of the boundary faces along their normal (walls of a deforming mesh).
    Reconstruct,
}

/// The buffers of one dispersed phase of
/// [`FlowDevice::two_fluid_eliminate`].
#[derive(Clone, Copy, Debug)]
pub struct EliminatePhase {
    /// α_k per cell.
    pub alpha: Buf,
    /// K_k V per cell.
    pub kv: Buf,
    /// The coupling of the time terms per cell, the virtual mass
    /// C_VM ρ_l α_l α_k V/Δt (MP5a fix); `None`: none. It couples the
    /// velocities and the coefficients d, d^s, d^C with the drag (d^s
    /// carries the added inertia, `twofluid::momentum`).
    pub kv_time: Option<Buf>,
    /// The diagonals of the phase's rows.
    pub diag: Buf3,
    /// The solved velocity of the phase (in and out).
    pub u: Buf3,
    /// d, d^s, d^C of the phase (in and out).
    pub d: [Buf; 3],
    /// The velocity of the phase in the sources of the other dispersed
    /// phases' rows (MP5e; with [`EliminateBufs::pairs`]).
    pub u_lag: Option<Buf3>,
}

/// The buffers of [`FlowDevice::two_fluid_eliminate`].
#[derive(Clone, Debug)]
pub struct EliminateBufs {
    /// The dispersed phases (1 to `foehncraft_kernels::twofluid::MAX_DISP`).
    pub phases: Vec<EliminatePhase>,
    /// The diagonals of the liquid rows.
    pub diag_l: Buf3,
    /// The solved liquid velocity (in and out).
    pub ul: Buf3,
    /// The liquid velocity of the rows of the dispersed phases.
    pub ul_lag: Buf3,
    /// d, d^s, d^C of the liquid (in and out).
    pub d_l: [Buf; 3],
    /// K V per cell of each pair of dispersed phases
    /// (`foehncraft_kernels::twofluid::pair_index`; MP5e): the N × N solve
    /// of `foehncraft_kernels::twofluid::eliminate_full`. Empty: the
    /// arrowhead of drag with the liquid only.
    pub pairs: Vec<Buf>,
}

/// The buffers of [`FlowDevice::two_fluid_blend`] (MP5e).
#[derive(Clone, Debug)]
pub struct BlendBufs {
    /// α_k per cell of the dispersed phases.
    pub alpha: Vec<Buf>,
    /// The velocities of the dispersed phases.
    pub u: Vec<Buf3>,
    /// The constants of each dispersed phase.
    pub k: Vec<foehncraft_kernels::twofluid::Constants<f64>>,
    /// The fraction from which a phase starts to be continuous.
    pub start: f64,
    /// The fraction from which a phase is fully continuous.
    pub full: f64,
    /// The share of each dispersed phase per cell (out).
    pub share: Vec<Buf>,
    /// The share of the liquid per cell (out).
    pub share_l: Buf,
    /// K V of each pair of dispersed phases per cell (out; empty: not
    /// wanted).
    pub pairs: Vec<Buf>,
}

/// The buffers of one dispersed phase of
/// [`FlowDevice::two_fluid_transport`].
#[derive(Clone, Copy, Debug)]
pub struct TransportPhase {
    /// α_k per cell.
    pub alpha: Buf,
    /// ∇α_k per cell.
    pub grad: Buf3,
    /// α_k of the inflow per boundary face.
    pub alpha_b: Buf,
    /// The mass flux of the phase per face.
    pub mass: Buf,
    /// ρ_k.
    pub rho: f64,
    /// The volume flux of the fraction per face (out).
    pub out: Buf,
}

/// The buffers of [`FlowDevice::two_fluid_transport`].
#[derive(Clone, Debug)]
pub struct TransportBufs {
    /// The dispersed phases (1 to `foehncraft_kernels::twofluid::MAX_DISP`).
    pub phases: Vec<TransportPhase>,
    /// The mass flux of the liquid per face.
    pub mass_l: Buf,
    /// ρ_l.
    pub rho_l: f64,
    /// The mixture volume flux per face.
    pub mix: Buf,
    /// The face scheme (`foehncraft_kernels::twofluid::TRANSPORT_VAN_LEER`
    /// …).
    pub scheme: u32,
}

/// The two-fluid operations (L3, stage MP3): which body of
/// `foehncraft_kernels::twofluid` [`FlowDevice::two_fluid`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TwoFluidOp {
    /// Per cell: K V → `kv`, (lift + wall) V → `fv`, μ_BIT → `mu_bit`, D →
    /// `disp`, b_g → `body_g`, b_l → `body_l` from `alpha`, `ul`, `ug`,
    /// `grad_ul`, `wall_y`, `wall_n`, `nu_t`, `grad_alpha`.
    Cells,
    /// Per face: the face viscosities → `mu_g`, `mu_l` and the offsets →
    /// `off_g`, `off_l` from `alpha`, `alpha_b`, `alpha_gf`, `alpha_lf`,
    /// `mu_eff`, `mu_bit`, `disp`.
    Faces,
}

/// The buffers of [`FlowDevice::two_fluid`] (unused ones `None`).
#[derive(Debug, Clone, Copy, Default)]
pub struct TwoFluidBufs {
    /// α_g per cell.
    pub alpha: Option<Buf>,
    /// The total fraction of all dispersed phases per cell (MP5; `None`:
    /// α_g, one dispersed phase).
    pub alpha_tot: Option<Buf>,
    /// Liquid velocity.
    pub ul: Option<Buf3>,
    /// Gas velocity.
    pub ug: Option<Buf3>,
    /// The liquid velocity gradient.
    pub grad_ul: Option<[Buf3; 3]>,
    /// Wall distance per cell.
    pub wall_y: Option<Buf>,
    /// Unit wall normal per cell.
    pub wall_n: Option<Buf3>,
    /// ν_t per cell (laminar: `None`).
    pub nu_t: Option<Buf>,
    /// ∇α_g per cell.
    pub grad_alpha: Option<Buf3>,
    /// The cell size h per cell (the dispersion limiter, D354).
    pub cell_h: Option<Buf>,
    /// α_g of the inflow per boundary face.
    pub alpha_b: Option<Buf>,
    /// α_g per face.
    pub alpha_gf: Option<Buf>,
    /// α_l per face.
    pub alpha_lf: Option<Buf>,
    /// μ_l + μ_t per face.
    pub mu_eff: Option<Buf>,
    /// μ_BIT per cell.
    pub mu_bit: Option<Buf>,
    /// D per cell.
    pub disp: Option<Buf>,
    /// K V per cell.
    pub kv: Option<Buf>,
    /// (lift + wall) V per cell.
    pub fv: Option<Buf3>,
    /// b_g per cell.
    pub body_g: Option<Buf3>,
    /// b_l per cell.
    pub body_l: Option<Buf3>,
    /// Face viscosity of the gas.
    pub mu_g: Option<Buf>,
    /// Face viscosity of the liquid.
    pub mu_l: Option<Buf>,
    /// Offsets of the gas.
    pub off_g: Option<Buf>,
    /// Offsets of the liquid.
    pub off_l: Option<Buf>,
    /// The dispersion conductance of the α equation per face.
    pub td: Option<Buf>,
    /// The bubble diameter per cell (MP4; `None`: the constant d).
    pub diam: Option<Buf>,
    /// The continuity share of the liquid per cell (MP5e; `None`: no
    /// blending).
    pub share_l: Option<Buf>,
    /// The continuity share of the dispersed phase per cell (MP5e).
    pub share_g: Option<Buf>,
}

/// The buffers of the face-based pressure force of the two-fluid model
/// ([`FlowDevice::two_fluid_jump`], [`FlowDevice::two_fluid_force`], D555).
#[derive(Debug, Clone, Copy)]
pub struct ForceBufs {
    /// The weight B of the mixture per cell.
    pub body: Buf3,
    /// The density of the mixture per cell.
    pub rho: Buf,
    /// The hydrostatic jump of the mixture per face.
    pub offset: Buf,
    /// The density of the mixture per face.
    pub rho_f: Buf,
}

/// One dispersed phase of [`WeightBufs`].
#[derive(Debug, Clone, Copy)]
pub struct WeightPhase {
    /// α_k.
    pub alpha: Buf,
    /// D_k of the eliminated system.
    pub d: Buf,
    /// ρ_k.
    pub rho: f64,
    /// K_k V.
    pub kv: Buf,
    /// The velocity at the start of the step.
    pub u: Buf3,
}

/// Inputs of [`FlowDevice::two_fluid_weight`] (D555).
#[derive(Debug, Clone)]
pub struct WeightBufs {
    /// Gravity.
    pub g: [f64; 3],
    /// The residual fraction of the rows.
    pub alpha_min: f64,
    /// The dispersed phases.
    pub phases: Vec<WeightPhase>,
    /// The liquid (`kv` is not read).
    pub liquid: WeightPhase,
}

/// The boiling operations (L3, stage MP4): which body of
/// `foehncraft_kernels::boiling` [`FlowDevice::boiling`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoilingOp {
    /// Per heated wall slot: the heat flux partitioning → `t_w`, `q_l`,
    /// `m_e`, `q_e`, `area`, `q_g` from `t_l`, `t_g`, `tk`, `alpha` and the slots of
    /// [`FlowDevice::boiling_slots`].
    Wall,
    /// Per near-wall cell: the sums of its slots per unit volume →
    /// `q_wall`, `m_wall`, `q_wall_g`.
    WallCells,
    /// Per cell: the phase change and the energy sources → `alpha_out`,
    /// `diam`, `gamma_i`, `gamma`, `h_l`, `h_g`, `su_l`, `sp_l`, `su_g`,
    /// `sp_g`, `cap_l`, `cap_g`, `src` from `alpha`, `t_l`, `t_g`, `ul`,
    /// `ug`, `q_wall`, `m_wall`, `q_wall_g`.
    Cells,
}

/// The buffers of [`FlowDevice::boiling`] (all needed by their operation).
#[derive(Debug, Clone, Copy)]
#[allow(missing_docs)]
pub struct BoilingBufs {
    pub t_l: Buf,
    pub t_g: Buf,
    pub tk: Buf,
    pub t_w: Buf,
    pub q_l: Buf,
    pub m_e: Buf,
    pub q_e: Buf,
    pub area: Buf,
    pub q_g: Buf,
    pub q_wall: Buf,
    pub m_wall: Buf,
    pub q_wall_g: Buf,
    pub alpha: Buf,
    pub ul: Buf3,
    pub ug: Buf3,
    pub alpha_out: Buf,
    pub diam: Buf,
    pub gamma_i: Buf,
    pub gamma: Buf,
    pub h_l: Buf,
    pub h_g: Buf,
    pub su_l: Buf,
    pub sp_l: Buf,
    pub su_g: Buf,
    pub sp_g: Buf,
    pub cap_l: Buf,
    pub cap_g: Buf,
    pub src: Buf,
}

/// The operations of the full enthalpy of the two-fluid model (L3, stage
/// MP5c): which entry of `foehncraft_kernels::entry` [`FlowDevice::two_fluid_energy`]
/// runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnergyOp {
    /// Per cell: ρ of the phase → `rho` (and ψ → `psi` when given) from
    /// `p`, `p_base`, `t`.
    Density,
    /// Per cell: α ψ V/(ρ Δt) added to the diagonal of the pressure matrix
    /// `val`, from `alpha`, `psi`, `rho`.
    Storage,
    /// Per cell: the volume source → `dalpha`, and `src` −= V S, from
    /// `alpha`, `alpha_f`, `mass`, `rho`, `rho_old`.
    Volume,
    /// Per face: the heat-capacity flux → `conv` from `alpha_f`, `mass`,
    /// `rho`.
    Faces,
    /// Per cell: the capacity and the sources → `cap`, `su`, `sp` from
    /// `alpha`, `rho`, `q_wall` and `qsu`, `qsp` (optional).
    Capacity,
    /// Per cell: the phase change of the vapour (the phase of the
    /// operation) → `alpha_out`, `gamma`, `qsu`, `qsp`, `qsu_l`, `qsp_l`,
    /// and `src` −= V Γ (1/ρ_g − 1/ρ_l), from `p`, `p_base`, `alpha`, `t`,
    /// `t_l`, `rho`, `rho_l`, `u_l` and `u_d` (one: the vapour's).
    Change,
    /// Per cell: the implicit heat exchange of all dispersed phases with
    /// the liquid, the temperatures `t_l`, `t_d` in place, from `cap_l`,
    /// `rho_l`, `u_l`, `cap_d`, `alpha_d`, `u_d`.
    Exchange,
    /// Per cell: the volume source after the pressure correction `dp`,
    /// `dalpha` −= α ψ p′/(ρ Δt) and `src` likewise, from `alpha`, `psi`,
    /// `rho` (CV2).
    Correct,
}

/// The buffers of [`FlowDevice::two_fluid_energy`]: those of the
/// operation must be given.
#[derive(Debug, Clone, Default)]
#[allow(missing_docs)]
pub struct EnergyBufs {
    pub p: Option<Buf>,
    pub p_base: Option<Buf>,
    pub t: Option<Buf>,
    pub alpha: Option<Buf>,
    pub alpha_f: Option<Buf>,
    pub mass: Option<Buf>,
    pub rho: Option<Buf>,
    pub rho_old: Option<Buf>,
    pub psi: Option<Buf>,
    pub val: Option<Buf>,
    pub q_wall: Option<Buf>,
    pub conv: Option<Buf>,
    pub dalpha: Option<Buf>,
    pub src: Option<Buf>,
    pub su: Option<Buf>,
    pub sp: Option<Buf>,
    pub cap: Option<Buf>,
    pub qsu: Option<Buf>,
    pub qsp: Option<Buf>,
    pub qsu_l: Option<Buf>,
    pub qsp_l: Option<Buf>,
    pub gamma: Option<Buf>,
    pub alpha_out: Option<Buf>,
    pub t_l: Option<Buf>,
    pub cap_l: Option<Buf>,
    pub rho_l: Option<Buf>,
    pub u_l: Option<Buf3>,
    /// Per dispersed phase: temperature, capacity, fraction, velocity.
    pub t_d: Vec<Buf>,
    pub cap_d: Vec<Buf>,
    pub alpha_d: Vec<Buf>,
    pub u_d: Vec<Buf3>,
    /// The pressure correction p′ of the solver (`Correct`).
    pub dp: Option<Buf>,
}

/// The operations of cavitation in the two-fluid model (step 36, CV1):
/// which entry [`FlowDevice::two_fluid_cavitation`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CavitationOp {
    /// Per cell: Γ → `gamma`, Δt Γ/ρ_v → `dalpha`, the diagonal → `diag`,
    /// the diameter → `diam`, the heat sources → `qsu`, `qsp`, `qsu_l`,
    /// `qsp_l`, and `src` −= V Γ (1/ρ_v − 1/ρ_l), from `p`, `p_base`,
    /// `alpha`, `alpha_l`, `t`, `t_l`, `rho`, `rho_l`, `number`.
    Rate,
    /// Per cell: `diag` added to the diagonal of the pressure matrix `val`.
    Diagonal,
    /// Per cell: the bubble size → `diam` and the number density after
    /// break-up, `number` in place, from `alpha`.
    Size,
    /// Per cell: one explicit upwind sub-step of the number density →
    /// `number_new` from `number`, the face flux `flux` and the boundary
    /// values `inflow`, over `dt` of the constants.
    Number,
    /// Per cell: the rate after the pressure correction `dp` → `gamma`,
    /// `dalpha`, the heat sources, and `src` by the change of the rate,
    /// from the inputs of `Rate` (CV2).
    Correct,
}

/// The buffers of [`FlowDevice::two_fluid_cavitation`]: those of the
/// operation must be given.
#[derive(Debug, Clone, Default)]
#[allow(missing_docs)]
pub struct CavitationBufs {
    pub p: Option<Buf>,
    pub p_base: Option<Buf>,
    pub alpha: Option<Buf>,
    pub alpha_l: Option<Buf>,
    pub t: Option<Buf>,
    pub t_l: Option<Buf>,
    pub rho: Option<Buf>,
    pub rho_l: Option<Buf>,
    pub number: Option<Buf>,
    pub flux: Option<Buf>,
    pub inflow: Option<Buf>,
    pub number_new: Option<Buf>,
    pub val: Option<Buf>,
    pub gamma: Option<Buf>,
    pub dalpha: Option<Buf>,
    pub diag: Option<Buf>,
    pub diam: Option<Buf>,
    pub src: Option<Buf>,
    pub qsu: Option<Buf>,
    pub qsp: Option<Buf>,
    pub qsu_l: Option<Buf>,
    pub qsp_l: Option<Buf>,
    pub dp: Option<Buf>,
}

/// The constants of [`FlowDevice::two_fluid_cavitation`].
#[derive(Debug, Clone, Default)]
pub struct CavitationConsts {
    /// The time step (s).
    pub dt: f64,
    /// The settings of cavitation.
    pub cav: foehncraft_kernels::cavitation::CavitationConst,
    /// The liquid and the vapour phase.
    pub liquid: foehncraft_kernels::twofluid_energy::PhaseConst,
    /// See `liquid`.
    pub phase: foehncraft_kernels::twofluid_energy::PhaseConst,
}

/// The constants of [`FlowDevice::two_fluid_energy`].
#[derive(Debug, Clone, Default)]
pub struct EnergyConsts {
    /// The time step (s).
    pub dt: f64,
    /// The residual fraction of the heat capacities.
    pub alpha_min: f64,
    /// The phase of the operation.
    pub phase: foehncraft_kernels::twofluid_energy::PhaseConst,
    /// The liquid.
    pub liquid: foehncraft_kernels::twofluid_energy::PhaseConst,
    /// Each dispersed phase.
    pub disp: Vec<foehncraft_kernels::twofluid_energy::PhaseConst>,
    /// The dispersed phase of the phase change.
    pub pc: Option<usize>,
}

/// The storage term of [`AllSpeedOp::Rows`].
#[derive(Debug, Clone, Copy)]
pub enum AllSpeedStorage {
    /// None (a steady run without the step per cell).
    None,
    /// s ψ V of a time step with s = a₀/Δt.
    Step(f64),
    /// ψ V/Δτ_P of the step per cell of a steady run (stage AS9a): the
    /// buffer of 1/Δτ_P per cell.
    Local(Buf),
}

/// One operation of the all-speed form in the pressure correction on the
/// device (step 33, GPU plan G1b), for one rank: each replaces a host loop
/// over downloaded arrays of `compressible.rs` with the same arithmetic.
#[derive(Debug, Clone, Copy)]
pub enum AllSpeedOp {
    /// The compressibility terms of the pressure-correction rows added to
    /// `val` for the predicted fluxes `flux`, with ψ/ρ per cell `inv_p`, the
    /// shock flux k per interior face and the supersonic outflow flags per
    /// boundary face; the dominance ratio of each row goes to `ratio` (one
    /// per cell), and the operation returns the largest.
    Rows {
        /// The predicted mass flux per face.
        flux: Buf,
        /// ψ/ρ per cell.
        inv_p: Buf,
        /// The storage term.
        storage: AllSpeedStorage,
        /// k of the shock flux per interior face.
        shock_k: Option<Buf>,
        /// 1 per boundary face with a supersonic outflow.
        open: Option<Buf>,
        /// The matrix, updated in place.
        val: Buf,
        /// Output per cell.
        ratio: Buf,
    },
    /// The density part of the flux correction added to `mc` (and the
    /// shock part to `shock_flux`).
    Fluxes {
        /// The predicted mass flux of the rows per face.
        flux: Buf,
        /// ψ/ρ per cell.
        inv_p: Buf,
        /// The pressure correction per cell.
        pc: Buf,
        /// k of the shock flux per interior face, with the shock flux per
        /// interior face that takes its part.
        shock: Option<(Buf, Buf)>,
        /// 1 per boundary face with a supersonic outflow.
        open: Option<Buf>,
        /// The corrected mass flux, updated in place.
        mc: Buf,
        /// The flux whose direction picks the upwind cell of an interior
        /// face (a deforming mesh: the relative flux of the rows, GPU plan
        /// G3); `None`: `flux`.
        carried: Option<Buf>,
    },
    /// Zero coefficient `cf` (per face) on the supersonic outflow faces.
    OpenCoefficient {
        /// 1 per boundary face with a supersonic outflow.
        open: Buf,
        /// Face coefficients, updated in place.
        cf: Buf,
    },
    /// `out` (per boundary face) = `pc` of the cell on the supersonic
    /// outflow faces, 0 elsewhere.
    OpenCorrection {
        /// 1 per boundary face with a supersonic outflow.
        open: Buf,
        /// The pressure correction per cell.
        pc: Buf,
        /// Output per boundary face.
        out: Buf,
    },
    /// `m` += `flux` on the interior faces whose k is not zero.
    ShockAdd {
        /// k of the shock flux per interior face.
        k: Buf,
        /// The shock flux per interior face.
        flux: Buf,
        /// The mass flux, updated in place.
        m: Buf,
    },
    /// `b` −= `s` `flux` on the interior faces.
    ShockMemory {
        /// The shock flux per interior face.
        flux: Buf,
        /// Factor.
        s: f64,
        /// Face values, updated in place.
        b: Buf,
    },
    /// u /= 1 + a₀ D^C/Δt (ρ − `before`) (stage AS4c), ρ the cell density
    /// of the device.
    Momentum {
        /// a₀ of the time scheme.
        a0: f64,
        /// Δt.
        dt: f64,
        /// D^C per cell.
        dc: Buf,
        /// ρ per cell before the density refresh.
        before: Buf,
        /// The velocity, scaled in place.
        u: Buf3,
    },
    /// `out` += `x` on the interior faces (GPU plan G1c), on those whose
    /// `only` is not zero when it is given.
    FacesAdd {
        /// Selects the faces (none: all interior faces).
        only: Option<Buf>,
        /// Values per interior face.
        x: Buf,
        /// Face values, updated in place.
        out: Buf,
    },
    /// `out` −= `x` on the interior faces (GPU plan G1c), on those whose
    /// `only` is not zero when it is given.
    FacesSubtract {
        /// Selects the faces (none: all interior faces).
        only: Option<Buf>,
        /// Values per interior face.
        x: Buf,
        /// Face values, updated in place.
        out: Buf,
    },
    /// The temperature per boundary face, `out` = `a` T_P + `b` with `t` per
    /// cell (GPU plan G1c).
    BoundaryTemperature {
        /// a per boundary face.
        a: Buf,
        /// b per boundary face.
        b: Buf,
        /// T per cell.
        t: Buf,
        /// Output per boundary face.
        out: Buf,
    },
    /// The Mach test of the face densities (GPU plan G1c): 1 in `out` (per
    /// interior face) where |ṁ|/(ρ_f |S| c̄) is above `limit`, ρ_f the face
    /// density of the device and c̄ the interpolated `sound` per cell; the
    /// operation returns the largest (0 or 1).
    Mach {
        /// The mass flux per face.
        flux: Buf,
        /// The speed of sound per cell.
        sound: Buf,
        /// The Mach number of the test.
        limit: f64,
        /// Output per interior face.
        out: Buf,
    },
    /// One stage of the face loop of the source of the total energy (GPU
    /// plan G1d): `stage` is one of `ENERGY_*` of
    /// [`foehncraft_kernels::allspeed`].
    Energy {
        /// The stage (`ENERGY_KINETIC`, `ENERGY_RECONSTRUCT`,
        /// `ENERGY_FACES`, `ENERGY_CELLS`).
        stage: u64,
        /// The reconstruction of the linear-upwind energy scheme (else the
        /// value of the upwind cell).
        second: bool,
        /// The limiter (`LIMIT_*`).
        limiter: u64,
        /// ε² of Venkatakrishnan's function.
        eps2: f64,
        /// The arrays.
        b: AllSpeedEnergyBufs,
    },
}

/// The step and the arrays of [`FlowDevice::wall_slip`].
#[derive(Debug, Clone, Copy)]
pub struct WallSlipOps {
    /// [`foehncraft_kernels::wall_slip::SLIP_VELOCITY`] and the others.
    pub op: u64,
    /// k (below 0: no law) and m per boundary face.
    pub law: [Buf; 2],
    /// The speed of the smoothing (m/s).
    pub floor: f64,
    /// The fluid sticks where the friction is this many times stiffer than
    /// μ D (∞: never).
    pub hold: f64,
    /// The rows have the Laplacian form of the viscous stress.
    pub laplacian: bool,
    /// The velocity per cell.
    pub u: Buf3,
    /// Its gradient.
    pub grad_u: [Buf3; 3],
    /// The velocity of the wall per boundary face.
    pub wall: Buf3,
    /// The coefficient of the normal stress per face, updated in place.
    pub cp: Buf,
    /// Output: the velocity of the liquid per boundary face.
    pub ub: Buf3,
    /// Output: the implicit coefficient per cell.
    pub sink: Buf,
    /// The deferred parts per face, updated in place.
    pub bf: Buf3,
}

/// One operation of the plastics stages on the device (step 41; stages P1,
/// P4, P6 and P7), for one rank: the laws of
/// [`foehncraft_kernels::plastics`] over the cells or the faces.
#[derive(Debug, Clone, Copy)]
pub enum PlasticsOp {
    /// The viscosity of a melt per cell (`cells`, with the shear rate in
    /// `rate`) and per face into the face viscosity of the momentum
    /// equations.
    Viscosity {
        /// The law.
        law: foehncraft_kernels::plastics::ViscosityLaw,
        /// The velocity gradient per cell (∇u_x, ∇u_y, ∇u_z).
        grad_u: [Buf3; 3],
        /// The velocity per cell.
        u: Buf3,
        /// The velocity per boundary face.
        ub: Buf3,
        /// The temperature per cell, or the one of the run (K).
        t: (Option<Buf>, f64),
        /// The pressure per cell, if the law reads it, and what makes it
        /// absolute (Pa).
        p: (Option<Buf>, f64),
        /// The factor of the crystals per cell.
        grown: Option<Buf>,
        /// The factor of the cure per cell.
        cured: Option<Buf>,
        /// The under-relaxation of the faces.
        relax: f64,
        /// The largest factor by which a face changes (0: no limit).
        limit: f64,
        /// Two fluids: α per face (read on the boundary) and per cell, the
        /// phase with the law and the viscosity of the other one.
        mixed: Option<([Buf; 2], usize, f64)>,
        /// Two melts: the law of the other phase.
        both: Option<foehncraft_kernels::plastics::ViscosityLaw>,
        /// The viscosity of the law per face, updated in place.
        last: Buf,
        /// Output: η per cell.
        cells: Buf,
        /// Output: γ̇ per cell.
        rate: Buf,
    },
    /// The orientation of short fibres after a time step.
    Fibres {
        /// The law.
        law: foehncraft_kernels::plastics::FibreLaw,
        /// The velocity gradient per cell.
        grad_u: [Buf3; 3],
        /// The time step (s).
        dt: f64,
        /// α of the melt per cell (two fluids).
        melt: Option<Buf>,
        /// The six components, updated in place.
        a: [Buf; 6],
    },
    /// The cure of a phase over a time step.
    Cure {
        /// The law.
        law: foehncraft_kernels::plastics::CureLaw,
        /// The time step (s).
        dt: f64,
        /// The density of the phase (kg/m³).
        rho: f64,
        /// The phase (0 or 1).
        phase: usize,
        /// α per cell.
        alpha: Buf,
        /// The temperature per cell.
        t: Buf,
        /// The degree of cure, updated in place.
        cure: Buf,
        /// The induction integral, updated in place.
        waited: Option<Buf>,
        /// Output: the heat set free per cell (W).
        heat: Option<Buf>,
        /// Output: the viscosity factor per cell.
        factor: Option<Buf>,
    },
    /// The crystallinity of a phase from θ.
    Crystals {
        /// The law.
        law: foehncraft_kernels::plastics::CrystalLaw,
        /// The time step (s).
        dt: f64,
        /// ρ X∞ ΔH (J/m³).
        latent: f64,
        /// The phase (0 or 1).
        phase: usize,
        /// α per cell.
        alpha: Buf,
        /// The temperature per cell.
        t: Buf,
        /// θ per cell.
        theta: Buf,
        /// Output: the relative crystallinity.
        chi: Buf,
        /// Output: the heat set free per cell in the step (W).
        heat: Option<Buf>,
        /// Output: the viscosity factor per cell.
        factor: Option<Buf>,
    },
    /// Venting walls and a phase that can be compressed: `op` is one of
    /// `VOLUME_*` of [`foehncraft_kernels::plastics`].
    Volume {
        /// The operation.
        op: u64,
        /// The time step (s).
        dt: f64,
        /// α per cell.
        alpha: Buf,
        /// The pressure per cell, after the solve its correction.
        p: Buf,
        /// The temperature per cell, if the volume follows it.
        t: Option<Buf>,
        /// The matrix and the right-hand side of the pressure rows
        /// (`VOLUME_ROWS`).
        rows: Option<(Buf, Buf)>,
        /// The state.
        b: MeltVolumeBufs,
    },
    /// A melt that foams: `op` is one of `FOAM_*` of
    /// [`foehncraft_kernels::plastics`].
    Foam {
        /// The operation.
        op: u64,
        /// The law.
        law: foehncraft_kernels::plastics::FoamLaw,
        /// The time step (s).
        dt: f64,
        /// The phase that foams.
        phase: usize,
        /// What makes the pressure absolute (Pa).
        operating: f64,
        /// α per cell.
        alpha: Buf,
        /// The pressure per cell, after the solve its correction.
        p: Buf,
        /// The volume of the bubbles over that of the melt.
        bubbles: Buf,
        /// The gas in the bubbles per kilogram of melt.
        gas: Buf,
        /// The growth and its change with the pressure.
        rate: [Buf; 2],
        /// The matrix and the right-hand side of the pressure rows
        /// (`FOAM_ROWS`).
        rows: Option<(Buf, Buf)>,
    },
    /// The mobility `d` of the corrector in a thick melt: `op` is one of
    /// `MOBILITY_*` of [`foehncraft_kernels::plastics`].
    Mobility {
        /// The operation.
        op: u64,
        /// a₀ of the time scheme and Δt (`MOBILITY_BOUND`).
        step: (f64, f64),
        /// The inputs per cell (one, two or three).
        x: [Option<Buf>; 3],
        /// The mobility per cell, updated in place.
        d: Buf,
    },
}

/// The state of venting walls and of a phase with a `pvt` table on the
/// device ([`PlasticsOp::Volume`]).
#[derive(Debug, Clone, Copy, Default)]
pub struct MeltVolumeBufs {
    /// Open venting walls: 1 in their cells, the rate and its change with
    /// the pressure.
    pub vent: Option<[Buf; 3]>,
    /// The phase of the gas.
    pub gas: usize,
    /// The pressure behind the vents, the pressure of the full rate, and
    /// the steps in which a cell empties at that rate.
    pub vents: [f64; 3],
    /// A phase with a `pvt` table: v at the start of the step, the
    /// temperature and the pressure seen, the rate and its change with the
    /// pressure, the inflow of the voids and its change.
    pub squeeze: Option<[Buf; 7]>,
    /// The law of that phase.
    pub law: foehncraft_kernels::plastics::PvtLaw,
    /// Its number.
    pub phase: usize,
    /// What makes the pressure absolute (Pa).
    pub operating: f64,
    /// The pressure below which a void opens (Pa).
    pub floor: f64,
}

/// The arrays of [`AllSpeedOp::Energy`] (GPU plan G1d).
#[derive(Debug, Clone, Copy)]
pub struct AllSpeedEnergyBufs {
    /// The velocity per cell.
    pub u: Buf3,
    /// The velocity per boundary face.
    pub ub: Buf3,
    /// The velocity gradient per cell (∇u_x, ∇u_y, ∇u_z).
    pub grad_u: [Buf3; 3],
    /// The viscosity per face.
    pub mu: Buf,
    /// The convecting mass flux per face.
    pub flux: Buf,
    /// K = ½|u|² per cell.
    pub kc: Buf,
    /// The gradient of K per cell.
    pub grad: Buf3,
    /// The limiter of K per cell.
    pub phi: Buf,
    /// What a face gives its owner, per face.
    pub out: Buf,
    /// What an interior face gives its neighbour.
    pub into: Buf,
    /// The ledger parts per boundary face (2 n_b).
    pub parts: Buf,
    /// The source per cell (W).
    pub q: Buf,
}

/// The device buffers that the momentum, flux and pressure operations read
/// as the properties of the fluid; a two-fluid case (MP3) copies the
/// arrays of one phase into them before that phase's operations.
#[derive(Debug, Clone, Copy)]
pub struct MaterialBufs {
    /// ρ per cell.
    pub rho: Buf,
    /// ρ per face.
    pub rho_face: Buf,
    /// μ per face.
    pub mu: Buf,
    /// The cell body force of the D-weighted Rhie–Chow flux (after
    /// [`FlowDevice::set_body_force`]).
    pub body: Option<Buf3>,
    /// The face offsets of the jump (after
    /// [`FlowDevice::set_balanced_force`]).
    pub jump: Option<Buf>,
}

/// The buffers and numbers of [`FlowDevice::vof`] (unused ones `None`).
#[derive(Debug, Clone, Copy, Default)]
pub struct VofBufs {
    /// Volume flux per face.
    pub flux: Option<Buf>,
    /// α (or the field read) per cell.
    pub alpha: Option<Buf>,
    /// α per face.
    pub alpha_f: Option<Buf>,
    /// A cell gradient.
    pub grad: Option<Buf3>,
    /// α of the inflow per boundary face.
    pub alpha_b: Option<Buf>,
    /// Curvature per cell.
    pub kappa: Option<Buf>,
    /// |∇α̃| per cell.
    pub gnorm: Option<Buf>,
    /// Face scheme.
    pub scheme: u32,
    /// Sub-step Δt.
    pub dt: f64,
    /// β of THINC.
    pub beta: f64,
    /// σ or δ.
    pub s: f64,
    /// Output.
    pub out: Option<Buf>,
    /// Second output.
    pub out2: Option<Buf>,
    /// Vector output.
    pub out3: Option<Buf3>,
}

/// The setups of one multigrid slot of a run (D498 stage C): slot 0 the
/// pressure, 1-4 the turbulence equations, 5-7 the momentum components of
/// the coupled algorithm, 8 a scalar or the energy; on the energy device of
/// a conjugate case (`energy`) the energy.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct MultigridSlot {
    /// The slot.
    pub slot: usize,
    /// Whether the slot is on the energy device of a conjugate case.
    pub energy: bool,
    /// Full setups.
    pub full: usize,
    /// Refreshes (with the partial rebuilds of stage C).
    pub refreshed: usize,
    /// Seconds of the full setups.
    pub full_seconds: f64,
    /// Seconds of the refreshes.
    pub refresh_seconds: f64,
}

impl MultigridSlot {
    /// The equation of the slot, for the run report.
    pub fn name(&self) -> String {
        match self.slot {
            _ if self.energy => "energy".to_string(),
            0 => "pressure".to_string(),
            1..=4 => format!("turbulence {}", self.slot),
            5..=7 => ["momentum x", "momentum y", "momentum z"][self.slot - 5].to_string(),
            8 => "scalar or energy".to_string(),
            s => format!("slot {s}"),
        }
    }
}

/// The host transfers of one source file (GPU plan G0): how often and how
/// many bytes went down to the host and up to the device, and the seconds
/// of the copies themselves (not of the host work between them).
#[derive(Debug, Clone, Copy, Default, PartialEq, serde::Serialize)]
pub struct TransferRow {
    /// Downloads (whole buffers, gathers and single values).
    pub downloads: u64,
    /// Uploads.
    pub uploads: u64,
    /// Bytes to the host.
    pub bytes_down: u64,
    /// Bytes to the device.
    pub bytes_up: u64,
    /// Seconds of the copies.
    pub seconds: f64,
}

impl TransferRow {
    /// Adds another row.
    pub fn add(&mut self, o: &TransferRow) {
        self.downloads += o.downloads;
        self.uploads += o.uploads;
        self.bytes_down += o.bytes_down;
        self.bytes_up += o.bytes_up;
        self.seconds += o.seconds;
    }
}

/// The host transfers of one source file: their sum and the rows of each
/// line that asked for them.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct FileTransfers {
    /// The sum of the lines.
    #[serde(flatten)]
    pub total: TransferRow,
    /// The rows by line.
    pub lines: std::collections::BTreeMap<u32, TransferRow>,
}

impl FileTransfers {
    /// Adds the rows of another file book.
    pub fn add(&mut self, o: &FileTransfers) {
        self.total.add(&o.total);
        for (l, r) in &o.lines {
            self.lines.entry(*l).or_default().add(r);
        }
    }
}

/// Host transfers by the source file that asked for them (the part after
/// `crates/`, such as `foehncraft-flow/src/spray.rs`, with `/` on every
/// system), with the lines.
pub type TransferBook = std::collections::BTreeMap<std::borrow::Cow<'static, str>, FileTransfers>;

/// Adds the rows of `from` to `into`.
pub fn merge_transfers(into: &mut TransferBook, from: &TransferBook) {
    for (k, r) in from {
        into.entry(k.clone()).or_default().add(r);
    }
}

/// The sum of all rows.
pub fn transfer_total(book: &TransferBook) -> TransferRow {
    let mut t = TransferRow::default();
    for r in book.values() {
        t.add(&r.total);
    }
    t
}

/// The book key of a caller: its path after `crates/` (or the whole path),
/// with `/` as the separator also where the compiler wrote `\\` (Windows).
pub fn transfer_key(loc: &'static std::panic::Location<'static>) -> std::borrow::Cow<'static, str> {
    key_of_path(loc.file())
}

fn key_of_path(f: &'static str) -> std::borrow::Cow<'static, str> {
    let tail = match f.find("crates/").or_else(|| f.find("crates\\")) {
        Some(i) => &f[i + "crates/".len()..],
        None => f,
    };
    if tail.contains('\\') {
        std::borrow::Cow::Owned(tail.replace('\\', "/"))
    } else {
        std::borrow::Cow::Borrowed(tail)
    }
}

/// The porous regions of [`FlowDevice::porous_sink`].
pub struct PorousSinkOps<'a> {
    /// The porous cells (distinct).
    pub cells: &'a [u32],
    /// The region of each of them.
    pub region: &'a [u32],
    /// Per region K⁻¹ and F by rows and whether F is not zero
    /// ([`foehncraft_kernels::entry::POROUS_TABLE`] values).
    pub tensors: &'a [f64],
    /// The relative permeability per cell (empty: 1).
    pub relative: &'a [f64],
    /// Viscosity.
    pub mu: f64,
    /// The relaxation of the momentum rows.
    pub alpha: f64,
    /// The weight of the implicit level.
    pub theta: f64,
    /// Velocity.
    pub u: Buf3,
    /// The diagonal per component.
    pub diag: Buf3,
    /// The right-hand side per component.
    pub rhs: Buf3,
    /// D.
    pub d: Buf,
    /// D^s.
    pub ds: Buf,
    /// D^C.
    pub dc: Buf,
}

/// The operations of the flow algorithms. Buffers are created by
/// [`alloc`](FlowDevice::alloc); an output buffer is never one of the
/// inputs of the same operation unless the operation says so.
pub trait FlowDevice {
    /// Backend name (`cpu`, `cuda`).
    fn name(&self) -> String;
    /// Device description.
    fn device(&self) -> String;

    /// Frees the buffers and the linear solvers of a device that will not
    /// compute again (the solver of a mesh that is replaced), so that its
    /// memory is free before the next one is built. Any later use of a
    /// buffer is an error.
    fn release(&mut self) {}

    /// A new buffer of `n` zeros.
    fn alloc(&mut self, n: usize) -> Result<Buf>;
    /// Copies host values into a buffer.
    #[track_caller]
    fn upload(&mut self, b: Buf, v: &[f64]) -> Result<()>;
    /// Copies a buffer to the host.
    #[track_caller]
    fn download(&mut self, b: Buf) -> Result<Vec<f64>>;
    /// Copies a buffer to the host with the halo entries of a cell buffer
    /// on ranks (MPI step W5; otherwise as [`download`](Self::download)).
    #[track_caller]
    fn download_with_halo(&mut self, b: Buf) -> Result<Vec<f64>> {
        self.download(b)
    }
    /// The host transfers booked since the last call, by the source file
    /// that asked for them, and a fresh book (GPU plan G0). The same code
    /// path runs on every device, so a CPU run gives the counts and bytes
    /// of a GPU run; only the seconds differ.
    fn take_transfers(&mut self) -> TransferBook {
        TransferBook::new()
    }
    /// The communicator of the ranks when this device is one rank of
    /// several (MPI step W5): host decisions are reduced over it.
    fn comm(&self) -> Option<foehncraft_mesh::decompose::SharedComm> {
        None
    }
    /// dst = src.
    fn copy(&mut self, src: Buf, dst: Buf) -> Result<()>;
    /// b = v everywhere.
    fn fill(&mut self, b: Buf, v: f64) -> Result<()>;
    /// out = a (x − y); `out` may be `x` or `y`.
    fn scaled_difference(&mut self, out: Buf, a: f64, x: Buf, y: Buf) -> Result<()>;
    /// out = min(dc, 1/(a/ds + b)) per cell: D̂ of the coupled
    /// preconditioner ([`foehncraft_kernels::flow::schur_diagonal`]).
    fn schur_diagonal(&mut self, out: Buf, a: f64, b: f64, ds: Buf, dc: Buf) -> Result<()>;
    /// out = ρ V max(inv_dt, factor · num/den) per cell: the pseudo-time
    /// coefficient of a scalar row with the step min(Δτ_max, T/factor)
    /// ([`foehncraft_kernels::scalar::pseudo_coefficient`]; `num`, `den`
    /// absent: 1). `cells`: 1/Δτ_max per cell in place of `inv_dt` (the
    /// step per cell of a steady all-speed run, stage AS9a).
    fn pseudo_coefficient(
        &mut self,
        out: Buf,
        inv_dt: f64,
        cells: Option<Buf>,
        factor: f64,
        num: Option<Buf>,
        den: Option<Buf>,
    ) -> Result<()>;
    /// out = a x y per entry; `out` may be `x` or `y`.
    fn product(&mut self, out: Buf, a: f64, x: Buf, y: Buf) -> Result<()>;
    /// out = a x + b y; `out` may be `x` or `y`.
    fn lincomb(&mut self, out: Buf, a: f64, x: Buf, b: f64, y: Buf) -> Result<()>;
    /// out += v_x² + v_y² + v_z² per entry.
    fn squares_add(&mut self, v: Buf3, out: Buf) -> Result<()>;
    /// out = s v per entry (`out` may be `v`).
    fn scale_vector(&mut self, s: Buf, v: Buf3, out: Buf3) -> Result<()>;
    /// Σ x² in the fixed block order.
    fn sum_sq(&mut self, x: Buf) -> Result<f64>;
    /// Σ x y in the fixed block order (x and y of equal length).
    fn dot(&mut self, x: Buf, y: Buf) -> Result<f64>;
    /// Minimum and maximum.
    fn min_max(&mut self, x: Buf) -> Result<(f64, f64)>;
    /// One value.
    #[track_caller]
    fn value(&mut self, b: Buf, i: usize) -> Result<f64>;
    /// The values at the indices `idx` (a few, such as the cells next to
    /// a periodic plane).
    #[track_caller]
    fn gather(&mut self, b: Buf, idx: &[u32]) -> Result<Vec<f64>> {
        let v = self.download(b)?;
        Ok(idx.iter().map(|&i| v[i as usize]).collect())
    }
    /// The values of each of `bufs` at the indices `idx`, a list that stays
    /// the same during the run (the cells and faces of a region interface,
    /// D498 stage D): as [`gather`](Self::gather), the list is kept on the
    /// device, and the values of all buffers come down in one copy.
    #[track_caller]
    fn gather_kept(&mut self, bufs: &[Buf], idx: &[u32]) -> Result<Vec<Vec<f64>>> {
        bufs.iter().map(|&b| self.gather(b, idx)).collect()
    }
    /// The reverse of [`gather_kept`](Self::gather_kept): entry `idx[k]` of
    /// `bufs[i]` = `values[i][k]`; the indices are distinct. On ranks the
    /// entries of this rank: no halo follows.
    #[track_caller]
    fn scatter_kept(&mut self, bufs: &[Buf], idx: &[u32], values: &[&[f64]]) -> Result<()> {
        for (&b, v) in bufs.iter().zip(values) {
            self.scatter(b, idx, v)?;
        }
        Ok(())
    }
    /// Σ |a − kept| / Σ |a| of the matrix `a` (∞ for a zero matrix), one
    /// rank. The device keeps a copy of `kept` in the place `slot`, which
    /// goes up when its values have changed (D498 stage D).
    #[track_caller]
    fn matrix_change(&mut self, a: Buf, slot: usize, kept: &[f64]) -> Result<f64>;
    /// Adds the Darcy–Forchheimer sink of porous regions to the momentum
    /// rows (D498 stage D).
    #[track_caller]
    fn porous_sink(&mut self, a: &PorousSinkOps<'_>) -> Result<()>;
    /// Runs `f`, loops on the host over cells or faces, on the threads of
    /// the run: those of the CPU device, else those of the process.
    fn on_host(&self, f: &mut (dyn FnMut() + Send)) {
        f()
    }
    /// Tracks the parcels of a pass on the device with the single-source
    /// tracking kernel (GPU plan G8, `foehncraft_kernels::parcel_track`):
    /// the packed results of `job.input`, or `None` where the device does
    /// not track parcels (the caller then tracks them on the host).
    #[track_caller]
    fn track_parcels(&mut self, _job: &ParcelJob<'_>) -> Result<Option<Vec<f64>>> {
        Ok(None)
    }
    /// Sets the values at the indices `idx` (distinct; a few, such as the
    /// wall faces of a wall model) to `v`, the rest of the buffer stays
    /// (GPU plan G6). On ranks the entries of this rank: no halo follows.
    #[track_caller]
    fn scatter(&mut self, b: Buf, idx: &[u32], v: &[f64]) -> Result<()> {
        let mut all = self.download(b)?;
        for (&i, &x) in idx.iter().zip(v) {
            all[i as usize] = x;
        }
        self.upload(b, &all)
    }
    /// The values of each of `bufs` at the indices `idx`, a list that may
    /// change with every call (the cells of a spray, GPU plan G8): one
    /// result per buffer, in the order of `idx`. Unlike
    /// [`gather`](Self::gather) the list is not kept on the device.
    #[track_caller]
    fn gather_many(&mut self, bufs: &[Buf], idx: &[u32]) -> Result<Vec<Vec<f64>>> {
        let mut out = Vec::with_capacity(bufs.len());
        for &b in bufs {
            let v = self.download(b)?;
            out.push(idx.iter().map(|&i| v[i as usize]).collect());
        }
        Ok(out)
    }
    /// Entry `idx[k]` of `bufs[i]` = `values[i][k]`, the reverse of
    /// [`gather_many`](Self::gather_many); the indices are distinct and
    /// the other entries keep their values.
    #[track_caller]
    fn scatter_many(&mut self, bufs: &[Buf], idx: &[u32], values: &[Vec<f64>]) -> Result<()> {
        for (&b, x) in bufs.iter().zip(values) {
            let mut v = self.download(b)?;
            for (&i, &xi) in idx.iter().zip(x) {
                v[i as usize] = xi;
            }
            self.upload(b, &v)?;
        }
        Ok(())
    }
    /// b −= s.
    fn subtract(&mut self, b: Buf, s: f64) -> Result<()>;
    /// `b[i] *= s`.
    fn scale_entry(&mut self, b: Buf, i: usize, s: f64) -> Result<()>;

    /// New boundary velocity and pressure from the current fields.
    fn boundary_values(&mut self, a: &BoundaryArgs) -> Result<()>;
    /// The per-boundary-face buffers of the convective outlets that the
    /// boundary values read ([`foehncraft_kernels::flow::UB_CONVECTIVE`]):
    /// the old-level part c (three components) and β, zero at creation.
    fn convective_buffers(&self) -> (Buf3, Buf);
    /// Backflow suppression after the predicted fluxes `m`: closes the
    /// pressure-outlet faces whose predicted flux enters the domain (their
    /// flux in `m` becomes 0, the closed state is kept on the device for
    /// the pressure correction of this iteration).
    fn close_backflow(&mut self, m: Buf) -> Result<()>;
    /// New prescribed pressures (or total pressures) of the boundary faces
    /// (time-dependent boundary values, D53).
    fn set_pressure_values(&mut self, v: &[f64]) -> Result<()>;
    /// Least-squares gradient of `phi` with boundary values `value`, where
    /// `zero_gradient` (one of [`Lsq`]'s masks, by `mask`) is 1 the owner
    /// value is used instead.
    fn gradient(&mut self, w: Lsq, phi: Buf, mask: Mask, value: Buf, out: Buf3) -> Result<()>;
    /// The least-squares gradients of the three components of the velocity
    /// `u` with boundary values `ub` (as [`FlowDevice::gradient`] with
    /// [`Lsq::Velocity`] and [`Mask::Velocity`] per component), the
    /// neighbour of a turned periodic face (D29) seen turned.
    fn velocity_gradient(&mut self, u: Buf3, ub: Buf3, out: [Buf3; 3]) -> Result<()>;
    /// Venkatakrishnan limiter of component `component` of the velocity
    /// `u` with its gradient and boundary values; across a turned periodic
    /// face (D29) the bounds take the neighbour's velocity turned.
    fn limiter(
        &mut self,
        u: Buf3,
        component: usize,
        value: Buf,
        grad: Buf3,
        eps2: Eps2,
        out: Buf,
    ) -> Result<()>;
    /// Least-squares gradient of a scalar with its own weights `w` (one
    /// entry per cell-face entry) and boundary coefficients φ_f = a φ_P + b.
    /// `jump`: the jump per periodic face (D109 (1); `None`: plain
    /// periodic).
    #[allow(clippy::too_many_arguments)]
    fn gradient_with(
        &mut self,
        w: Buf3,
        phi: Buf,
        bc_a: Buf,
        bc_b: Buf,
        jump: Option<Buf>,
        out: Buf3,
    ) -> Result<()>;
    /// Venkatakrishnan limiter of a scalar with its boundary coefficients.
    #[allow(clippy::too_many_arguments)]
    fn limiter_with(
        &mut self,
        phi: Buf,
        bc_a: Buf,
        bc_b: Buf,
        jump: Option<Buf>,
        grad: Buf3,
        eps2: Eps2,
        out: Buf,
    ) -> Result<()>;
    /// Face coefficients of a scalar.
    fn scalar_faces(&mut self, a: &ScalarFaceArgs) -> Result<()>;
    /// Rows of a scalar.
    fn scalar_rows(&mut self, a: &ScalarRowArgs) -> Result<()>;
    /// Residual scale ‖a φ‖ + ‖b − (a/α − a) φ‖ of a scalar row (unrelaxed
    /// a and b, without the pseudo-time coefficient `pseudo` of the row).
    fn scalar_scale(
        &mut self,
        phi: Buf,
        rhs: Buf,
        diag: Buf,
        alpha: f64,
        pseudo: Option<Buf>,
    ) -> Result<f64>;
    /// Face mass fluxes (Rhie–Chow).
    fn mass_flux(&mut self, a: &FluxArgs, out: Buf) -> Result<()>;
    /// Momentum face coefficients.
    fn momentum_faces(&mut self, a: &MomentumFaceArgs) -> Result<()>;
    /// The per-face central fraction of the momentum convection with the
    /// wiggle sensor (D174, kernels `blend_face`).
    fn blend_faces(&mut self, a: &BlendFaceArgs) -> Result<()>;
    /// ν_sgs per cell of the subgrid model from the velocity gradient
    /// (step 37, LES6, kernels `sgs_cells`); on ranks with the halo filled.
    fn sgs_cells(&mut self, a: &SgsOps) -> Result<()>;
    /// One operation of the subgrid terms at an interface or of the
    /// one-equation model (step 38, LM3).
    fn sgs_interface(&mut self, op: SgsInterfaceOp, b: &SgsInterfaceBufs) -> Result<()>;
    /// The face viscosity of a large-eddy simulation from ν_sgs:
    /// μ + ρ_f ν_sgs,f on the interior faces, μ on the boundary faces and
    /// μ_w on the faces of the wall model (kernels `sgs_faces`).
    fn sgs_faces(&mut self, a: &SgsOps) -> Result<()>;
    /// L:M and M:M per cell of the dynamic procedure (step 37, item 7):
    /// the quantities of the test filter (kernels `sgs_dyn_inputs`, with
    /// the halo on ranks), then the filter and the Germano identity
    /// (`sgs_dyn_germano`).
    fn sgs_dyn_germano(&mut self, a: &SgsDynOps) -> Result<()>;
    /// The dynamic coefficient per cell from L:M and M:M: averaged over the
    /// test-filter stencil (`sgs_dyn_local`), or along the path lines
    /// (`lagrangian`: `sgs_dyn_lagrangian`, which also writes the averages
    /// of this step).
    fn sgs_dyn_average(&mut self, a: &SgsDynOps, lagrangian: bool) -> Result<()>;
    /// ν_sgs per cell from the dynamic coefficient (`sgs_dyn_cells`); on
    /// ranks with the halo filled.
    fn sgs_dyn_cells(&mut self, a: &SgsDynOps) -> Result<()>;
    /// The shear-layer-adapted length Δ_SLA of the hybrid RANS-LES models
    /// per cell into `delta` from the velocity gradient (step 37, LES3;
    /// kernels `hybrid_tilting` and `hybrid_length`, GPU plan G6); `h_max`
    /// is the length where the vorticity vanishes. On ranks with the halo
    /// filled.
    fn hybrid_length(&mut self, grad_u: [Buf3; 3], h_max: Buf, delta: Buf) -> Result<()>;
    /// The stress blend of `shielded-sigma`, ν_t ← (1 − f_d) ν_t + f_d ν_σ
    /// with the σ model of the constant `constant` on the length `delta`
    /// (kernels `hybrid_blend`); `les` is f_d per cell.
    fn hybrid_blend(
        &mut self,
        grad_u: [Buf3; 3],
        les: Buf,
        delta: Buf,
        constant: f64,
        nu_t: Buf,
    ) -> Result<()>;
    /// Keeps the inlet faces of a synthetic inflow on the device and
    /// returns their slot (step 37, LES4, GPU plan G6).
    fn synthetic_setup(&mut self, s: &SyntheticInlet) -> Result<usize>;
    /// U + u' of the inlet faces of slot `slot` into the set boundary
    /// velocity `ub` (kernels `synthetic_inflow`): `eddies` holds the
    /// eddies of the time step (six numbers each: centre and signs), `c`
    /// the norm of u* over √N. Uploads the eddies and returns the new
    /// values of the inlet faces for the host's copy of the boundary
    /// values.
    #[track_caller]
    fn synthetic_inflow(
        &mut self,
        slot: usize,
        eddies: &[f64],
        c: f64,
        ub: Buf3,
    ) -> Result<[Vec<f64>; 3]>;
    /// Keeps the columns of the wall model on the device (step 37, LES5,
    /// GPU plan G6).
    fn wall_model_setup(&mut self, c: &WallColumns) -> Result<()>;
    /// The density and the kinematic laminar viscosity of the cell of each
    /// slot of the wall model (uploaded when they change).
    #[track_caller]
    fn wall_model_properties(&mut self, rho: &[f64], nu: &[f64]) -> Result<()>;
    /// The wall stress of every column of the wall model (kernels
    /// `wall_model_columns`), with TSSC also the corrected ν_sgs of the
    /// cells below the exchange points (`wall_model_cells`).
    fn wall_model(&mut self, a: &WallModelOps) -> Result<()>;
    /// u_τ per column of the last [`Self::wall_model`] (a download of one
    /// number per wall face).
    #[track_caller]
    fn wall_model_friction(&mut self) -> Result<Vec<f64>>;
    /// Momentum rows.
    fn momentum_rows(&mut self, a: &MomentumRowArgs) -> Result<()>;
    /// Spatial operator of the momentum equations with the coefficients
    /// `cp`, `cn`, `bf` and the velocity `u` (Crank–Nicolson).
    fn momentum_operator(&mut self, cp: Buf, cn: Buf, bf: Buf3, u: Buf3, out: Buf3) -> Result<()>;
    /// Momentum residual scale ‖a u‖ + ‖b − (a/α − a) u‖ over the three
    /// components (unrelaxed a and b).
    fn residual_scale(&mut self, u: Buf3, rhs: Buf3, diag: Buf3, alpha: f64) -> Result<f64>;
    /// Slot 0 of every row of `val` = `diag`.
    fn set_diagonal(&mut self, val: Buf, diag: Buf) -> Result<()>;
    /// Net outflow Σ ±ṁ per cell.
    fn net_outflow(&mut self, m: Buf, out: Buf) -> Result<()>;
    /// Throughflow Σ |ṁ| per cell.
    fn throughflow(&mut self, m: Buf, out: Buf) -> Result<()>;
    /// Courant number per cell, Δt Σ|ṁ| / (2 ρ V).
    fn courant(&mut self, m: Buf, dt: f64, out: Buf) -> Result<()>;
    /// Pressure-correction face coefficients from D^C.
    fn pressure_faces(&mut self, dc: Buf, out: Buf) -> Result<()>;
    /// Pressure-correction rows.
    fn pressure_rows(&mut self, cf: Buf, m: Buf, val: Buf, rhs: Buf) -> Result<()>;
    /// out = a x / y per entry (the volume fluxes and the volume-based
    /// pressure-correction coefficients of the volume-of-fluid method).
    fn quotient(&mut self, out: Buf, a: f64, x: Buf, y: Buf) -> Result<()>;
    /// The boundary faces that take the interface normal of their owner in
    /// the curvature (1: open boundaries; 0: walls and symmetry planes).
    fn vof_open(&mut self, open: &[u32]) -> Result<()>;
    /// The cell body force B_P (N/m³) of the D-weighted Rhie–Chow flux of a
    /// volume-of-fluid case (the balanced-force jump then holds the plain
    /// offsets o_f).
    fn set_body_force(&mut self, b: &[Vec<f64>; 3]) -> Result<()>;
    /// One volume-of-fluid operation (L3, stage MP1).
    fn vof(&mut self, op: VofOp, b: &VofBufs) -> Result<()>;
    /// One operation of the all-speed form in the pressure correction
    /// (GPU plan G1b; one rank): the largest dominance ratio for
    /// [`AllSpeedOp::Rows`], 0 otherwise.
    fn all_speed(&mut self, op: AllSpeedOp) -> Result<f64>;
    /// One operation of the plastics stages (step 41; one rank).
    fn plastics(&mut self, op: &PlasticsOp) -> Result<()>;
    /// A step of the partial slip at walls ([`crate::slip`]), for one rank.
    fn wall_slip(&mut self, a: &WallSlipOps) -> Result<()>;
    /// Uploads the inflow flags (1 per boundary face of an inflow) of the
    /// two-fluid face arrays (MP3).
    fn two_fluid_inflow(&mut self, inflow: &[u32]) -> Result<()>;
    /// A two-fluid operation (MP3) with the constants `k`.
    fn two_fluid(
        &mut self,
        op: TwoFluidOp,
        b: &TwoFluidBufs,
        k: &foehncraft_kernels::twofluid::Constants<f64>,
    ) -> Result<()>;
    /// `mu` per face times the share of the linear face fraction of a phase
    /// (`alpha` per cell) that carries its stress
    /// (`foehncraft_kernels::twofluid::stress_share`, D555).
    fn two_fluid_stress(&mut self, alpha: Buf, mu: Buf) -> Result<()>;
    /// The weight `out.body` and the density `out.rho` of the mixture per
    /// cell (`foehncraft_kernels::twofluid::mixture_weight`, D555).
    fn two_fluid_weight(&mut self, b: &WeightBufs, out: &ForceBufs) -> Result<()>;
    /// The jump `offset` that the weight `body` of the mixture makes and
    /// its density `rho_f` per face from `body` and `rho`
    /// (`foehncraft_kernels::twofluid::mixture_jump`, D555).
    fn two_fluid_jump(&mut self, b: &ForceBufs) -> Result<()>;
    /// The face-based pressure force of the cells in place of the gradient
    /// of `phi` with the boundary treatment `mask`, `value`
    /// (`foehncraft_kernels::twofluid::face_force`, D555); `hydrostatic`:
    /// with the jumps of the mixture and its weight (the pressure), else
    /// without (the pressure correction).
    fn two_fluid_force(
        &mut self,
        b: &ForceBufs,
        hydrostatic: bool,
        phi: Buf,
        mask: Mask,
        value: Buf,
        out: Buf3,
    ) -> Result<()>;
    /// The face mass flux `out` of a phase of fraction `alpha` and, with
    /// `coefficient` = (D^C, c_f), its pressure coefficients
    /// (`foehncraft_kernels::twofluid::phase_flux`, D555).
    fn two_fluid_flux(
        &mut self,
        b: &ForceBufs,
        a: &FluxArgs,
        alpha: Buf,
        coefficient: Option<(Buf, Buf)>,
        out: Buf,
    ) -> Result<()>;
    /// The partial elimination of the drag (MP3, D353; MP5, D380): per cell
    /// the solved velocities of the dispersed phases and the liquid are
    /// replaced by the exact solution of the cell's drag system, and the
    /// `d` of the phases (d, d^s, d^C as V/a of the separate rows in, the
    /// phase coefficients D out, see
    /// `foehncraft_kernels::twofluid::eliminate_d_many`).
    fn two_fluid_eliminate(&mut self, b: &EliminateBufs) -> Result<()>;
    /// The continuity shares of all phases per cell and the drag K V of
    /// each pair of dispersed phases (MP5e,
    /// `foehncraft_kernels::twofluid::blend_shares`,
    /// `foehncraft_kernels::twofluid::pair_drag`).
    fn two_fluid_blend(&mut self, b: &BlendBufs) -> Result<()>;
    /// The volume fluxes of the fractions of all dispersed phases per face
    /// in the mixture form (MP5a,
    /// `foehncraft_kernels::twofluid::transport_interior`): the fractions
    /// of all phases keep the sum 1.
    fn two_fluid_transport(&mut self, b: &TransportBufs) -> Result<()>;
    /// The heated wall faces of the boiling (MP4): per slot its near-wall
    /// cell, area (m²), cell-centre wall distance (m) and heat flux (W/m²);
    /// the near-wall cells (ascending) with the start of their slots.
    fn boiling_slots(
        &mut self,
        cell: &[u32],
        area: &[f64],
        y: &[f64],
        q: &[f64],
        wcell: &[u32],
        wptr: &[u32],
    ) -> Result<()>;
    /// One boiling operation (MP4) with the constants `kc` and the step
    /// `dt`.
    fn boiling(
        &mut self,
        op: BoilingOp,
        b: &BoilingBufs,
        kc: &foehncraft_kernels::boiling::Constants<f64>,
        dt: f64,
    ) -> Result<()>;
    /// One operation of the full enthalpy of the two-fluid model (MP5c).
    fn two_fluid_energy(&mut self, op: EnergyOp, b: &EnergyBufs, k: &EnergyConsts) -> Result<()>;
    /// One operation of cavitation in the two-fluid model (step 36, CV1).
    fn two_fluid_cavitation(
        &mut self,
        op: CavitationOp,
        b: &CavitationBufs,
        k: &CavitationConsts,
    ) -> Result<()>;
    /// The continuity source of the pressure rows per cell (m³/s, −the
    /// volume made; MP4), `None`: none.
    fn set_mass_source(&mut self, b: Option<Buf>) -> Result<()>;
    /// The material buffers of the device (MP3).
    fn material_bufs(&self) -> MaterialBufs;
    /// Corrected fluxes ṁ − c_f (p'_N − p'_P).
    fn correct_fluxes(&mut self, cf: Buf, m: Buf, pc: Buf, out: Buf) -> Result<()>;
    /// u_i −= D^C ∇p'_i.
    fn correct_velocity(&mut self, dc: Buf, grad: Buf3, u: Buf3) -> Result<()>;
    /// out = −Σ_N val_PN (x_N − own x_P) / diag: the neighbour correction
    /// H(x)/A of PISO after Issa's corrector (`own` = 0), or after a
    /// SIMPLEC-type corrector, whose D^C already holds Σ_N val_PN x_P
    /// (`own` = 1).
    fn neighbour_correction(
        &mut self,
        val: Buf,
        x: Buf,
        diag: Buf,
        out: Buf,
        own: f64,
    ) -> Result<()>;
    /// Mass flux of a cell velocity increment.
    fn delta_flux(&mut self, delta: Buf3, out: Buf) -> Result<()>;
    /// out = Aᵀ in the storage of A = `val` (D59: the same solvers and the
    /// multigrid then work on Aᵀ).
    fn transpose(&mut self, val: Buf, out: Buf) -> Result<()>;
    /// out = A x for the matrix `val`.
    fn matrix_product(&mut self, val: Buf, x: Buf, out: Buf) -> Result<()>;
    /// out = Aᵀ x for the matrix `val`, without storing Aᵀ (D59).
    fn transposed_product(&mut self, val: Buf, x: Buf, out: Buf) -> Result<()>;

    /// Solves `val` x = `rhs` (x holds the start value): CG with `pc`
    /// when `cg`, else BiCGStab. Returns the iterations and ‖b − A x₀‖.
    #[allow(clippy::too_many_arguments)]
    fn solve(
        &mut self,
        val: Buf,
        rhs: Buf,
        x: Buf,
        pc: Preconditioner,
        cg: bool,
        tol: f64,
        max_iter: usize,
    ) -> Result<(usize, f64)>;
    /// Multigrid setup on the matrix `val` (the pressure: slot 0, which
    /// must be the active slot).
    fn amg_setup(&mut self, val: Buf, s: &AmgSettings) -> Result<()>;
    /// Multigrid setup on the matrix `val` in slot `slot`, which becomes the
    /// active one (the turbulence equations, stage 6 PR 6d: slot 1, so that
    /// the pressure hierarchy of slot 0 is kept); with `symmetric_part` the
    /// hierarchy is built from ½(A + Aᵀ) (a transport matrix with
    /// convection, preconditioning BiCGStab).
    fn amg_setup_slot(
        &mut self,
        slot: usize,
        val: Buf,
        s: &AmgSettings,
        symmetric_part: bool,
    ) -> Result<()>;
    /// Makes multigrid slot `slot` the active one (back to 0 after a
    /// turbulence solve).
    fn amg_select(&mut self, slot: usize) -> Result<()>;
    /// `[solver] multigrid_refresh`: with `values` a setup of a slot whose
    /// matrix kept its pattern refreshes the values of the slot's last
    /// hierarchy and keeps its structure (D498, [`foehncraft_fv::amg::refresh`]);
    /// without (`full`), every setup is a full one (results as before).
    fn set_multigrid_refresh(&mut self, values: bool);

    /// Drops the refresh plan of the active slot, so that its next setup is
    /// a full one. Returns whether the last setup of the slot was a refresh.
    fn forget_multigrid_plan(&mut self) -> bool;
    /// Seconds of all multigrid setups so far (every slot, refreshes
    /// included), for the run report.
    fn multigrid_setup_seconds(&self) -> f64;
    /// Full setups, refreshes and refreshes made on a GPU without a
    /// download of the matrix (D498 stage B) so far (every slot).
    fn multigrid_setup_counts(&self) -> (usize, usize, usize);
    /// The setups of each multigrid slot so far, with their seconds.
    fn multigrid_slots(&self) -> Vec<MultigridSlot>;
    /// The seeds of the refresh plans of the slots (none without
    /// `values`): what a restart file or a snapshot keeps so that the run
    /// continues bit for bit.
    fn multigrid_seeds(&self) -> Vec<SlotSeed>;
    /// Makes the plans of `seeds` the refresh plans of their slots and
    /// drops the others (nothing without `values`).
    fn restore_multigrid_seeds(&mut self, seeds: &[SlotSeed]) -> Result<()>;
    /// Setup of the reduction multigrid (D179) on the matrix `val`, which
    /// need not be symmetric (a momentum matrix: slots 5 to 7), in slot
    /// `slot`, which becomes the active one.
    fn reduction_setup_slot(&mut self, slot: usize, val: Buf, s: &ReductionSettings) -> Result<()>;
    /// x = the result of `cycles` multigrid cycles of the active slot on
    /// `val` x = `rhs` from x = 0: a stationary iteration, so a fixed
    /// linear operator on `rhs` (the sweep of a preconditioner).
    fn multigrid_cycles(&mut self, val: Buf, rhs: Buf, x: Buf, cycles: usize) -> Result<()>;
    /// The face viscosity of the momentum equation (a face buffer that a
    /// turbulence model overwrites with μ + ρ ν_t, stage 6).
    fn face_viscosity(&self) -> Buf;
    /// Replaces the density per cell (`n_cells` values) and per face
    /// (`n_faces` values) that the flux, momentum, scalar and turbulence
    /// operations read (D150). The device starts with the constant
    /// density of its setup on every cell and face.
    fn set_density(&mut self, cell: &[f64], face: &[f64]) -> Result<()>;
    /// Sets the balanced-force arrays of gravity (D154, stage 7b1): the
    /// offset q_f subtracted from the Rhie–Chow pressure jump of every face
    /// (`n_faces` values) and the term e_b added to the extrapolated
    /// boundary pressure (`n_boundary` values). Without a call both are
    /// absent and the operations are those without gravity, bit for bit.
    fn set_balanced_force(&mut self, jump: &[f64], pb: &[f64]) -> Result<()>;
    /// The variable-density cell arrays of stage 7c (D151): the mass
    /// source V ∂ρ/∂t of the continuity rows and the densities ρⁿ, ρⁿ⁻¹ of
    /// the momentum time term; `None` clears an array (no source, the
    /// current density for the old levels).
    fn set_variable_density(
        &mut self,
        source: Option<&[f64]>,
        old: Option<&[f64]>,
        old2: Option<&[f64]>,
    ) -> Result<()>;
    /// Uploads the static arrays of the wall treatment.
    fn wall_setup(&mut self, s: &WallStatic) -> Result<()>;
    /// The k-ω SST model per cell.
    fn sst_cells(&mut self, a: &SstCellOps) -> Result<()>;
    /// S_comp (xx, yy, zz, xy, yz, zx = 0 … 5) of the velocity gradient.
    fn strain_component(&mut self, grad_u: [Buf3; 3], comp: u32, out: Buf) -> Result<()>;
    /// out = (u − v_frame)·grad + (s − s_old)/Δt (`old` = (s, s_old, 1/Δt)).
    fn convective_derivative(
        &mut self,
        u: Buf3,
        v_frame: Option<Buf3>,
        grad: Buf3,
        old: Option<(Buf, Buf, f64)>,
        out: Buf,
    ) -> Result<()>;
    /// f_r1 of the curvature correction of SST per cell (D170).
    fn curvature_cells(&mut self, a: &CurvatureOps) -> Result<()>;
    /// The non-linear stress of the quadratic constitutive relation of SST
    /// per cell (D170; `mode` QCR_2000 or QCR_2013, μ_t = ρ ν_t).
    #[allow(clippy::too_many_arguments)]
    fn qcr_cells(
        &mut self,
        grad_u: [Buf3; 3],
        nu_t: Buf,
        c: &foehncraft_kernels::turb::sst::SstConstants,
        mode: u32,
        tau: [Buf; 6],
    ) -> Result<()>;
    /// b_f −= τ_f·S: an explicit cell stress `tau` (xx, yy, zz, xy, yz, zx)
    /// in the momentum face parts `bf`; with the cell gradients `gtau` of
    /// the six components, skewness-corrected face stresses (D236).
    fn explicit_stress_faces(
        &mut self,
        tau: [Buf; 6],
        gtau: Option<[Buf3; 6]>,
        bf: Buf3,
    ) -> Result<()>;
    /// Uploads the vertex stencil of the multi-dimensional limiting process
    /// (MLP, Park & Kim 2012); returns its slot.
    fn vertex_setup(&mut self, s: &VertexStencil) -> Result<usize>;
    /// The MLP limiter ψ per cell ([`foehncraft_kernels::fv::mlp_limiter`]):
    /// the bounds of every vertex, then the limiter at the vertices.
    fn mlp_limiter(&mut self, a: &MlpOps) -> Result<()>;
    /// Uploads the stencil of the quadratic least-squares gradient (D236):
    /// the treated cells, the start of each stencil and its points (a cell,
    /// or the number of cells plus a boundary face index); returns the
    /// slot of the stencil.
    fn quadratic_setup(&mut self, cells: &[u32], ptr: &[u32], idx: &[u32]) -> Result<usize>;
    /// Overwrites the velocity gradient `out` at the treated cells of the
    /// stencil `slot` of [`quadratic_setup`](Self::quadratic_setup) with
    /// Σ_k w_k (u_k − u_c), components 0 … `dims` − 1.
    #[allow(clippy::too_many_arguments)]
    fn quadratic_gradient(
        &mut self,
        slot: usize,
        w: Buf3,
        dims: u32,
        u: Buf3,
        ub: Buf3,
        out: [Buf3; 3],
    ) -> Result<()>;
    /// The standard or realizable k-ε model per cell.
    fn keps_cells(&mut self, a: &KepsCellOps) -> Result<()>;
    /// The k-ε-ζ-f model per cell.
    fn zeta_f_cells(&mut self, a: &ZetaFCellOps) -> Result<()>;
    /// Face viscosities of a turbulent flow.
    fn turb_faces(&mut self, a: &TurbFaceOps) -> Result<()>;
    /// The turbulent diffusivity of a passive scalar per face (D135).
    fn scalar_turb_faces(&mut self, a: &ScalarTurbOps) -> Result<()>;
    /// The thermal wall function per wall face (D135, after
    /// [`scalar_turb_faces`](Self::scalar_turb_faces)).
    fn scalar_wall_faces(&mut self, a: &ScalarWallOps) -> Result<()>;
    /// The wall treatment per wall face (after [`wall_setup`](Self::wall_setup)).
    fn wall_faces(&mut self, a: &WallFaceOps) -> Result<()>;
    /// The area-weighted wall-face values `omega` of the near-wall cells
    /// into `fix_val`.
    fn wall_cells(&mut self, a: &WallCellOps) -> Result<()>;
    /// x ← min(max(x, lo, rel · old), hi) with `rel_old` = (old, rel)
    /// (else without the relative bound); returns the number of entries a
    /// bound changed (`work` is a scratch buffer of the length of x).
    fn floor(
        &mut self,
        x: Buf,
        lo: f64,
        hi: f64,
        rel_old: Option<(Buf, f64)>,
        work: Buf,
    ) -> Result<usize>;
    /// Waits for queued work (timers).
    fn sync(&mut self) -> Result<()>;
}

/// Boundary masks of the gradients: where the owner value replaces the face
/// value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mask {
    /// Zero normal gradient of the velocity (outlets).
    Velocity,
    /// Zero normal gradient of the pressure (walls, symmetry planes).
    Pressure,
    /// The pressure correction: zero on pressure boundaries, zero normal
    /// gradient elsewhere.
    PressureCorrection,
}

/// Builds a GPU flow device from the static data and the kernel module
/// (for CUDA the PTX file of `gpu/ptx-kernels/build.py`).
pub type GpuFactory = fn(&Setup, &std::path::Path) -> Result<Box<dyn FlowDevice>>;

static GPU: std::sync::Mutex<Vec<(&'static str, GpuFactory)>> = std::sync::Mutex::new(Vec::new());

/// Registers a GPU flow device of this build under `name` (`cuda`, `hip`);
/// called once per vendor by the front end (`foehncraft_cuda::register`,
/// `foehncraft_hip::register`, D60: no vendor code in this crate).
pub fn register_gpu(name: &'static str, f: GpuFactory) {
    let mut g = GPU.lock().unwrap_or_else(|e| e.into_inner());
    if !g.iter().any(|(n, _)| *n == name) {
        g.push((name, f));
    }
}

/// The flow backends of this build: `cpu`, and the GPU backends that are
/// registered.
pub fn available() -> Vec<&'static str> {
    let mut v = vec!["cpu"];
    v.extend(
        GPU.lock()
            .unwrap_or_else(|e| e.into_inner())
            .iter()
            .map(|g| g.0),
    );
    v
}

/// Creates a device: `cpu`, or `cuda` or `hip` when the build registered it
/// (`ptx` names its kernel module, from `gpu/ptx-kernels`; for `hip` the
/// code objects, see `foehncraft_hip::hip::code_objects`).
pub fn create(name: &str, s: &Setup, ptx: &std::path::Path) -> Result<Box<dyn FlowDevice>> {
    anyhow::ensure!(
        s.ranks.is_none() || name == "cpu",
        "on ranks the flow runs on the CPU device (MPI step W5)"
    );
    match name {
        "cpu" => Ok(Box::new(cpu::CpuFlow::cpu(s)?)),
        "cuda" | "hip" => {
            let f = GPU
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .iter()
                .find(|g| g.0 == name)
                .map(|g| g.1);
            match f {
                Some(f) => f(s, ptx),
                None => anyhow::bail!(
                    "this build has no `{name}` backend; build with `--features {name}` \
                     (cargo build --release -p foehncraft-cli --features {name})"
                ),
            }
        }
        other => anyhow::bail!("unknown backend `{other}` (cpu, cuda, hip)"),
    }
}

#[cfg(test)]
mod transfer_key_tests {
    #[test]
    fn keys_use_slashes_on_every_system() {
        assert_eq!(
            super::key_of_path("crates/foehncraft-flow/src/porous.rs"),
            "foehncraft-flow/src/porous.rs"
        );
        assert_eq!(
            super::key_of_path("crates\\foehncraft-flow\\src\\porous.rs"),
            "foehncraft-flow/src/porous.rs"
        );
        assert_eq!(super::key_of_path("src/lib.rs"), "src/lib.rs");
    }
}
