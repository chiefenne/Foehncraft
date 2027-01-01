//! Launch entries of the flow solver (stage 5): one argument block and one
//! per-index body for every operation of the flow loop, shared by the CPU
//! loops (`foehncraft-flow`, `device::kernel`) and the PTX entry points
//! (`gpu/ptx-kernels/src/flow.rs`, entry names `flow_*`).
//!
//! An argument block is a `#[repr(C)]` struct of device addresses with
//! their lengths ([`Raw`]) and scalars. The host fills it with the
//! addresses of its buffers (host memory on the CPU, device memory on the
//! GPU) and passes it by value: as a kernel parameter on the GPU (the
//! NVPTX back end passes aggregates like CUDA C, `.param .align 8 .b8`), as
//! a reference into the loop body on the CPU. Both sides compile this one
//! definition, so the argument lists cannot drift apart, and both run the
//! same body for an index, so CPU and GPU agree bitwise (D31).
//!
//! The bodies call the kernel bodies of [`crate::flow`], [`crate::fv`] and
//! [`crate::blas`] and write their outputs; each output is written by one
//! index only. Inputs and outputs of one launch are distinct buffers, except
//! where an entry says that an output may be an input (element-wise
//! updates, which read index i before they write it, through raw pointers).

use crate::adjoint;
use crate::flow::{self as k, FaceGeometry, VelocityGradient};
use crate::fv::{self, Boundary, SellLayout, Topology, Vec3};
use crate::{blas, ld};
use core::marker::PhantomData;

pub use crate::allspeed::{
    AllSpeedDensity, AllSpeedDensityArgs, AllSpeedEnergy, AllSpeedEnergyArgs, AllSpeedFaceArgs,
    AllSpeedFaces, AllSpeedFluxArgs, AllSpeedFluxes, AllSpeedMomentum, AllSpeedMomentumArgs,
    AllSpeedRowArgs, AllSpeedRows,
};
pub use crate::les::{
    HybridArgs, HybridBlend, HybridLength, HybridTilting, SyntheticArgs, SyntheticInflow,
    WallModelArgs, WallModelCells, WallModelColumns,
};
pub use crate::parcel_track::{ParcelTrack, ParcelTrackArgs};
pub use crate::plastics::{
    CrystalStep, CrystalStepArgs, CureStep, CureStepArgs, FibreStep, FibreStepArgs, FoamStep,
    FoamStepArgs, MeltMobility, MeltMobilityArgs, MeltViscosity, MeltViscosityArgs, MeltVolume,
    MeltVolumeArgs,
};
pub use crate::wall_slip::{WallSlip, WallSlipArgs};

/// A device array: address and length. The address is that of host memory
/// for the CPU loops and of GPU memory for the PTX entries.
#[repr(C)]
pub struct Raw<T> {
    /// Address of the first entry.
    pub ptr: u64,
    /// Number of entries.
    pub len: u64,
    _t: PhantomData<fn() -> T>,
}

impl<T> Clone for Raw<T> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<T> Copy for Raw<T> {}

impl<T> Default for Raw<T> {
    fn default() -> Self {
        Self::EMPTY
    }
}

impl<T> core::fmt::Debug for Raw<T> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "Raw({:#x}, {})", self.ptr, self.len)
    }
}

impl<T> Raw<T> {
    /// No array.
    pub const EMPTY: Self = Self {
        ptr: 0,
        len: 0,
        _t: PhantomData,
    };

    /// An array at `ptr` with `len` entries.
    pub const fn new(ptr: u64, len: usize) -> Self {
        Self {
            ptr,
            len: len as u64,
            _t: PhantomData,
        }
    }

    /// The entries as a slice (empty for [`Raw::EMPTY`]).
    ///
    /// # Safety
    /// `ptr` addresses `len` initialised entries that no thread writes while
    /// the slice is used.
    #[inline(always)]
    pub unsafe fn get<'a>(self) -> &'a [T] {
        if self.len == 0 {
            &[]
        } else {
            // SAFETY: guaranteed by the caller.
            unsafe { core::slice::from_raw_parts(self.ptr as usize as *const T, self.len as usize) }
        }
    }

    /// The address for writing.
    #[inline(always)]
    pub fn out(self) -> *mut T {
        self.ptr as usize as *mut T
    }
}

impl<T: Copy> Raw<T> {
    /// Entry `i` read through the raw address (for arrays that the same
    /// launch also writes, at the same index).
    ///
    /// # Safety
    /// `i < len`.
    #[inline(always)]
    pub unsafe fn read(self, i: usize) -> T {
        // SAFETY: guaranteed by the caller.
        unsafe { *(self.ptr as usize as *const T).add(i) }
    }
}

/// Three arrays, one per component.
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct Raw3 {
    /// x components.
    pub x: Raw<f64>,
    /// y components.
    pub y: Raw<f64>,
    /// z components.
    pub z: Raw<f64>,
}

impl Raw3 {
    /// As a [`Vec3`].
    ///
    /// # Safety
    /// As [`Raw::get`] for all three.
    #[inline(always)]
    pub unsafe fn v<'a>(self) -> Vec3<'a, f64> {
        // SAFETY: guaranteed by the caller.
        unsafe {
            Vec3 {
                x: self.x.get(),
                y: self.y.get(),
                z: self.z.get(),
            }
        }
    }
}

/// The nine arrays of a velocity gradient.
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct RawGrad {
    /// ∇u_x, ∇u_y, ∇u_z.
    pub g: [Raw3; 3],
}

impl RawGrad {
    /// As a [`VelocityGradient`].
    ///
    /// # Safety
    /// As [`Raw::get`] for all nine.
    #[inline(always)]
    pub unsafe fn v<'a>(self) -> VelocityGradient<'a, f64> {
        // SAFETY: guaranteed by the caller.
        unsafe {
            VelocityGradient {
                x: self.g[0].v(),
                y: self.g[1].v(),
                z: self.g[2].v(),
            }
        }
    }
}

/// Static data of a mesh: connectivity, geometry, matrix layout and the
/// boundary-condition arrays (uploaded once per run).
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct Mesh {
    /// Number of local cells.
    pub n_cells: u64,
    /// Number of faces.
    pub n_faces: u64,
    /// Number of interior faces (boundary faces follow).
    pub n_interior: u64,
    /// Owner cell of each face.
    pub owner: Raw<u32>,
    /// Neighbour cell of each interior face.
    pub neighbour: Raw<u32>,
    /// Start of the face list of each cell.
    pub cell_ptr: Raw<u32>,
    /// Packed faces of each cell.
    pub cell_faces: Raw<u32>,
    /// Face area vectors.
    pub area: Raw3,
    /// Face centroids.
    pub face_centroid: Raw3,
    /// Cell centroids.
    pub cell_centroid: Raw3,
    /// |S|²/(d·S).
    pub dgeo: Raw<f64>,
    /// Non-orthogonal part k of the face area vector.
    pub k: Raw3,
    /// Owner weight of the face interpolation.
    pub weight: Raw<f64>,
    /// Cell volumes.
    pub volume: Raw<f64>,
    /// Least-squares weights of the velocity (per cell-face entry).
    pub lsq_u: Raw3,
    /// Least-squares weights of the pressure.
    pub lsq_p: Raw3,
    /// SELL slice height.
    pub chunk: u64,
    /// SELL slice starts.
    pub slice_ptr: Raw<u32>,
    /// Transpose map of the SELL storage (D59; see [`crate::adjoint`]).
    pub transpose: Raw<u32>,
    /// Momentum kind per boundary face.
    pub mom_kind: Raw<u32>,
    /// Flux kind per boundary face.
    pub flux_kind: Raw<u32>,
    /// Boundary velocity rule per boundary face.
    pub ub_rule: Raw<u32>,
    /// Boundary pressure rule per boundary face.
    pub pb_rule: Raw<u32>,
    /// Prescribed (static or total) pressure per boundary face.
    pub pset: Raw<f64>,
    /// Viscosity per face.
    pub mu_face: Raw<f64>,
    /// Density per cell (D150; a constant fill reproduces the constant
    /// density bit for bit).
    pub rho: Raw<f64>,
    /// Density per face, the face value of the mass flux and of the
    /// pressure-correction coefficient.
    pub rho_face: Raw<f64>,
    /// Closed state per boundary face of the backflow suppression (1
    /// closed, 0 open), written by [`CloseBackflow`] in every outer
    /// iteration.
    pub closed: Raw<f64>,
    /// Old-level part c of the convective outlets per boundary face, set
    /// per time step ([`k::UB_CONVECTIVE`]).
    pub conv: Raw3,
    /// β of the convective outlets per boundary face, set per time step.
    pub beta: Raw<f64>,
    /// First periodic face (`n_interior` without periodic faces; D29).
    pub periodic: u64,
    /// Shift of the neighbour centroid per periodic face.
    pub shift: Raw3,
    /// Rotation matrix per periodic face of a turned pair, nine entries
    /// each ([`fv::Topology::turn`]); empty when no pair is turned.
    pub turn: Raw<f64>,
    /// The balanced-force offset q_f of the face pressure jump per face
    /// (D154, stage 7b1): the Rhie–Chow jump becomes (p_N − p_P) −
    /// ∇p̄_f·d − q_f; empty without gravity (the plain jump bit for bit).
    pub jump_offset: Raw<f64>,
    /// The balanced-force term e_b of the extrapolated boundary pressure
    /// per boundary face (D154 (4)): p_b = p_P + ∇p_P·r + e_b; empty
    /// without gravity.
    pub pb_offset: Raw<f64>,
    /// The mass source V (a₀ρⁿ⁺¹ + a₁ρⁿ + a₂ρⁿ⁻¹)/Δt per cell of a
    /// variable density in a time step (stage 7c, D151): the continuity
    /// rows read Σ ṁ + source = 0; empty otherwise.
    pub mass_source: Raw<f64>,
    /// The cell density of the old time levels n and n − 1 (stage 7c);
    /// empty: the current density.
    pub rho_old: Raw<f64>,
    /// See `rho_old`.
    pub rho_old2: Raw<f64>,
    /// The body force per unit volume B_P per cell of the balanced force
    /// (N/m³) of a volume-of-fluid case (L3): with it the Rhie–Chow flux
    /// takes the D-weighted form of [`k::face_mass_flux`] and `jump_offset`
    /// holds the plain face offsets o_f; empty otherwise (bit for bit the
    /// former flux).
    pub body: Raw3,
}

impl Mesh {
    /// Connectivity.
    ///
    /// # Safety
    /// As [`Raw::get`].
    #[inline(always)]
    pub unsafe fn topo<'a>(&self) -> Topology<'a> {
        // SAFETY: guaranteed by the caller.
        unsafe {
            Topology {
                owner: self.owner.get(),
                neighbour: self.neighbour.get(),
                cell_ptr: self.cell_ptr.get(),
                cell_faces: self.cell_faces.get(),
                n_interior: self.n_interior as usize,
                periodic: self.periodic as usize,
                turn: self.turn.get(),
            }
        }
    }

    /// Geometry.
    ///
    /// # Safety
    /// As [`Raw::get`].
    #[inline(always)]
    pub unsafe fn geo<'a>(&self) -> FaceGeometry<'a, f64> {
        // SAFETY: guaranteed by the caller.
        unsafe {
            FaceGeometry {
                area: self.area.v(),
                face_centroid: self.face_centroid.v(),
                cell_centroid: self.cell_centroid.v(),
                dgeo: self.dgeo.get(),
                k: self.k.v(),
                weight: self.weight.get(),
                shift: self.shift.v(),
            }
        }
    }

    /// Matrix layout.
    ///
    /// # Safety
    /// As [`Raw::get`].
    #[inline(always)]
    pub unsafe fn layout<'a>(&self) -> SellLayout<'a> {
        SellLayout {
            chunk: self.chunk as usize,
            // SAFETY: guaranteed by the caller.
            slice_ptr: unsafe { self.slice_ptr.get() },
        }
    }

    /// Number of boundary faces.
    #[inline(always)]
    pub fn n_boundary(&self) -> usize {
        (self.n_faces - self.n_interior) as usize
    }
}

/// An operation of the flow loop: its argument block and its body for one
/// index. The PTX entry `flow_<NAME>` runs [`Entry::run`] for every index
/// below the count given at launch.
pub trait Entry {
    /// Argument block.
    type Args: Copy + Send + Sync;
    /// Name of the operation (PTX entry `flow_<NAME>`).
    const NAME: &'static str;
    /// The body for index `i`.
    ///
    /// # Safety
    /// `i` is below the count of the launch, every address in `a` is valid
    /// for its length and the outputs are written by no other launch at the
    /// same time.
    unsafe fn run(i: usize, a: &Self::Args);
}

// SAFETY (of the impls below): the argument blocks hold plain addresses and
// numbers; sharing them between threads is what a launch does.
macro_rules! send_sync {
    ($($t:ty),*) => {$(
        // SAFETY: see above.
        unsafe impl Send for $t {}
        // SAFETY: see above.
        unsafe impl Sync for $t {}
    )*};
}

/// Arguments of the element-wise entries.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct LinArgs {
    /// a.
    pub a: f64,
    /// b.
    pub b: f64,
    /// x.
    pub x: Raw<f64>,
    /// y.
    pub y: Raw<f64>,
    /// Output (may be `x` or `y`).
    pub out: Raw<f64>,
}

/// out = a x + b y.
pub struct Lincomb;
impl Entry for Lincomb {
    type Args = LinArgs;
    const NAME: &'static str = "lincomb";
    #[inline(always)]
    unsafe fn run(i: usize, a: &LinArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe { *a.out.out().add(i) = a.a * a.x.read(i) + a.b * a.y.read(i) }
    }
}

/// out = a (x − y).
pub struct ScaledDifference;
impl Entry for ScaledDifference {
    type Args = LinArgs;
    const NAME: &'static str = "scaled_difference";
    #[inline(always)]
    unsafe fn run(i: usize, a: &LinArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe { *a.out.out().add(i) = a.a * (a.x.read(i) - a.y.read(i)) }
    }
}

/// out = min(y, 1/(a/x + b)): D̂ of the coupled preconditioner
/// ([`crate::flow::schur_diagonal`], x = D^s, y = D^C).
pub struct SchurDiagonal;
impl Entry for SchurDiagonal {
    type Args = LinArgs;
    const NAME: &'static str = "schur_diagonal";
    #[inline(always)]
    unsafe fn run(i: usize, a: &LinArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe {
            *a.out.out().add(i) = crate::flow::schur_diagonal(a.a, a.b, a.x.read(i), a.y.read(i))
        }
    }
}

/// out = a x y per entry (the density per cell of the coupled
/// preconditioner with several fluids, D194).
pub struct Product;
impl Entry for Product {
    type Args = LinArgs;
    const NAME: &'static str = "product";
    #[inline(always)]
    unsafe fn run(i: usize, a: &LinArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe { *a.out.out().add(i) = a.a * a.x.read(i) * a.y.read(i) }
    }
}

/// Arguments of the element-wise entries on three-component arrays.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct VecArgs {
    /// A factor per entry ([`ScaleVector`]).
    pub s: Raw<f64>,
    /// The three components.
    pub v: Raw3,
    /// Output of [`ScaleVector`] (may be `v`).
    pub out3: Raw3,
    /// Output of [`SquaresAdd`].
    pub out: Raw<f64>,
}

/// out += v_x² + v_y² + v_z².
pub struct SquaresAdd;
impl Entry for SquaresAdd {
    type Args = VecArgs;
    const NAME: &'static str = "squares_add";
    #[inline(always)]
    unsafe fn run(i: usize, a: &VecArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe {
            let (x, y, z) = (a.v.x.read(i), a.v.y.read(i), a.v.z.read(i));
            *a.out.out().add(i) = a.out.read(i) + (x * x + y * y + z * z);
        }
    }
}

/// out3 = s v.
pub struct ScaleVector;
impl Entry for ScaleVector {
    type Args = VecArgs;
    const NAME: &'static str = "scale_vector";
    #[inline(always)]
    unsafe fn run(i: usize, a: &VecArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe {
            let s = a.s.read(i);
            *a.out3.x.out().add(i) = s * a.v.x.read(i);
            *a.out3.y.out().add(i) = s * a.v.y.read(i);
            *a.out3.z.out().add(i) = s * a.v.z.read(i);
        }
    }
}

/// Arguments of [`PseudoCoefficient`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct PseudoArgs {
    /// Mesh (cell volumes).
    pub m: Mesh,
    /// 1/Δτ_max.
    pub inv_dt: f64,
    /// 1/Δτ_max per cell in place of `inv_dt` (the step per cell of a
    /// steady all-speed run, stage AS9a; empty: `inv_dt`).
    pub cells: Raw<f64>,
    /// Factor f of the rate f · num / den.
    pub factor: f64,
    /// Numerator per cell (empty: 1).
    pub num: Raw<f64>,
    /// Denominator per cell (empty: 1).
    pub den: Raw<f64>,
    /// Output: ρ V/Δτ per cell.
    pub out: Raw<f64>,
}

/// Pseudo-time coefficient of a cell
/// ([`crate::scalar::pseudo_coefficient`]).
pub struct PseudoCoefficient;
impl Entry for PseudoCoefficient {
    type Args = PseudoArgs;
    const NAME: &'static str = "pseudo_coefficient";
    #[inline(always)]
    unsafe fn run(c: usize, a: &PseudoArgs) {
        // SAFETY: guaranteed by the caller; index c only.
        unsafe {
            let (num, den, cells) = (a.num.get(), a.den.get(), a.cells.get());
            *a.out.out().add(c) = crate::scalar::pseudo_coefficient(
                ld(a.m.rho.get(), c) * ld(a.m.volume.get(), c),
                if cells.is_empty() {
                    a.inv_dt
                } else {
                    ld(cells, c)
                },
                a.factor,
                if num.is_empty() { 1.0 } else { ld(num, c) },
                if den.is_empty() { 1.0 } else { ld(den, c) },
            );
        }
    }
}

/// out = a (every entry).
pub struct Fill;
impl Entry for Fill {
    type Args = LinArgs;
    const NAME: &'static str = "fill";
    #[inline(always)]
    unsafe fn run(i: usize, a: &LinArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe { *a.out.out().add(i) = a.a }
    }
}

/// out −= a.
pub struct Subtract;
impl Entry for Subtract {
    type Args = LinArgs;
    const NAME: &'static str = "subtract";
    #[inline(always)]
    unsafe fn run(i: usize, a: &LinArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe { *a.out.out().add(i) = a.out.read(i) - a.a }
    }
}

/// out\[b as index\] *= a (launched with count 1).
pub struct ScaleEntry;
impl Entry for ScaleEntry {
    type Args = LinArgs;
    const NAME: &'static str = "scale_entry";
    #[inline(always)]
    unsafe fn run(_: usize, a: &LinArgs) {
        let j = a.b as usize;
        // SAFETY: guaranteed by the caller (j inside out).
        unsafe { *a.out.out().add(j) = a.out.read(j) * a.a }
    }
}

/// Arguments of [`Pick`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct PickArgs {
    /// Source values.
    pub src: Raw<f64>,
    /// Source index of each output value.
    pub map: Raw<u32>,
    /// Output values.
    pub out: Raw<f64>,
}

/// out\[k\] = src\[map\[k\]\]: a few values of a buffer (the faces of a
/// periodic plane, the inlet faces of a wedge) copied to the host without
/// the whole buffer (GPU plan G1a).
pub struct Pick;
impl Entry for Pick {
    type Args = PickArgs;
    const NAME: &'static str = "pick";
    #[inline(always)]
    unsafe fn run(k: usize, a: &PickArgs) {
        // SAFETY: guaranteed by the caller: k < out.len() == map.len(),
        // every mapped index inside src.
        unsafe { *a.out.out().add(k) = ld(a.src.get(), ld(a.map.get(), k) as usize) }
    }
}

/// out\[map\[k\]\] = src\[k\]: a few values of a buffer set from the host
/// without the whole buffer (the wall faces of the thermal wall model, GPU
/// plan G6); the mapped indices are distinct.
pub struct Put;
impl Entry for Put {
    type Args = PickArgs;
    const NAME: &'static str = "put";
    #[inline(always)]
    unsafe fn run(k: usize, a: &PickArgs) {
        // SAFETY: guaranteed by the caller: k < src.len() == map.len(),
        // every mapped index inside out and mapped once.
        unsafe { *a.out.out().add(ld(a.map.get(), k) as usize) = ld(a.src.get(), k) }
    }
}

/// Arguments of [`PickAt`] and [`PutAt`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct AtArgs {
    /// The field: the source of `PickAt`, the destination of `PutAt`.
    pub field: Raw<f64>,
    /// The index into `field` of each value, a whole number held as f64
    /// (exact below 2⁵³): a list that changes during the run goes to the
    /// device like any values, where a `u32` array is kept for the run.
    pub idx: Raw<f64>,
    /// The values of several fields, one after the other.
    pub values: Raw<f64>,
    /// Where the values of this field start in `values`.
    pub offset: u64,
}

/// values\[offset + k\] = field\[idx\[k\]\]: the values of a field at a
/// list of entries that changes from call to call (the cells of a spray,
/// GPU plan G8), packed with those of other fields into one array.
pub struct PickAt;
impl Entry for PickAt {
    type Args = AtArgs;
    const NAME: &'static str = "pick_at";
    #[inline(always)]
    unsafe fn run(k: usize, a: &AtArgs) {
        // SAFETY: guaranteed by the caller: k < the launched count <=
        // idx.len(), every index inside field, offset + k inside values.
        unsafe {
            let j = ld(a.idx.get(), k) as usize;
            *a.values.out().add(a.offset as usize + k) = ld(a.field.get(), j);
        }
    }
}

/// field\[idx\[k\]\] = values\[offset + k\], the reverse of [`PickAt`]: the
/// indices of one launch are distinct, so no two threads write one entry.
pub struct PutAt;
impl Entry for PutAt {
    type Args = AtArgs;
    const NAME: &'static str = "put_at";
    #[inline(always)]
    unsafe fn run(k: usize, a: &AtArgs) {
        // SAFETY: as [`PickAt`]; the indices are distinct.
        unsafe {
            let j = ld(a.idx.get(), k) as usize;
            *a.field.out().add(j) = ld(a.values.get(), a.offset as usize + k);
        }
    }
}

/// Arguments of the block reductions.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct BlockArgs {
    /// The array.
    pub x: Raw<f64>,
    /// Block sums (or minima), one per block of `foehncraft_core::repro::BLOCK`.
    pub out: Raw<f64>,
    /// Block maxima (min_max only).
    pub out2: Raw<f64>,
}

/// Σ x² per block (the leaves of the fixed tree of D31).
pub struct BlockSumSq;
impl Entry for BlockSumSq {
    type Args = BlockArgs;
    const NAME: &'static str = "block_sum_sq";
    #[inline(always)]
    unsafe fn run(b: usize, a: &BlockArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let x = a.x.get();
            *a.out.out().add(b) = blas::block_dot(b, x, x);
        }
    }
}

/// Arguments of [`BlockDot`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct DotArgs {
    /// First array.
    pub x: Raw<f64>,
    /// Second array (as long as `x`).
    pub y: Raw<f64>,
    /// Block sums, one per block of `foehncraft_core::repro::BLOCK`.
    pub out: Raw<f64>,
}

/// Σ x y per block (the leaves of the fixed tree of D31).
pub struct BlockDot;
impl Entry for BlockDot {
    type Args = DotArgs;
    const NAME: &'static str = "block_dot";
    #[inline(always)]
    unsafe fn run(b: usize, a: &DotArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(b) = blas::block_dot(b, a.x.get(), a.y.get());
        }
    }
}

/// Minimum and maximum per block.
pub struct BlockMinMax;
impl Entry for BlockMinMax {
    type Args = BlockArgs;
    const NAME: &'static str = "block_min_max";
    #[inline(always)]
    unsafe fn run(b: usize, a: &BlockArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (mn, mx) = blas::block_min_max(b, a.x.get());
            *a.out.out().add(b) = mn;
            *a.out2.out().add(b) = mx;
        }
    }
}

/// Arguments of [`BlockChange`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ChangeArgs {
    /// The present values.
    pub x: Raw<f64>,
    /// The kept values (as long as `x`).
    pub y: Raw<f64>,
    /// Σ |x − y| per block of `foehncraft_core::repro::BLOCK`.
    pub num: Raw<f64>,
    /// Σ |x| per block.
    pub den: Raw<f64>,
}

/// Σ |x − y| and Σ |x| per block: how far a matrix is from the one a
/// multigrid hierarchy was built from (D498 stage D).
pub struct BlockChange;
impl Entry for BlockChange {
    type Args = ChangeArgs;
    const NAME: &'static str = "block_change";
    #[inline(always)]
    unsafe fn run(b: usize, a: &ChangeArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (num, den) = blas::block_change(b, a.x.get(), a.y.get());
            *a.num.out().add(b) = num;
            *a.den.out().add(b) = den;
        }
    }
}

/// Arguments of [`PorousSink`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct PorousSinkArgs {
    /// The porous cells (distinct).
    pub cells: Raw<u32>,
    /// The region of each of them.
    pub region: Raw<u32>,
    /// Per region [`POROUS_TABLE`] values: K⁻¹ and F by rows, then 1 where
    /// F is not zero (0: no |u| needed).
    pub tensors: Raw<f64>,
    /// The relative permeability per cell; empty: 1.
    pub relative: Raw<f64>,
    /// Cell volumes.
    pub volume: Raw<f64>,
    /// Density per cell.
    pub rho: Raw<f64>,
    /// Viscosity.
    pub mu: f64,
    /// The relaxation of the momentum rows.
    pub alpha: f64,
    /// The weight of the implicit level (D^s).
    pub theta: f64,
    /// Velocity.
    pub u: Raw3,
    /// The diagonal per component, added to.
    pub diag: Raw3,
    /// The right-hand side per component, added to.
    pub rhs: Raw3,
    /// D, D^s and D^C, updated with the smallest diagonal of the sink.
    pub d: Raw<f64>,
    /// D^s.
    pub ds: Raw<f64>,
    /// D^C.
    pub dc: Raw<f64>,
}

/// Values per region in [`PorousSinkArgs::tensors`].
pub const POROUS_TABLE: usize = 19;

/// The Darcy–Forchheimer sink of the porous cell `k` on its momentum rows
/// (D498 stage D): the diagonal of the sink tensor implicitly per
/// component, the off-diagonal coupling of axes turned against the mesh
/// deferred (its size |a_ij| on the diagonal and, with the current
/// velocity, on the right-hand side, so that the row stays diagonally
/// dominant; exact at convergence).
pub struct PorousSink;
impl Entry for PorousSink {
    type Args = PorousSinkArgs;
    const NAME: &'static str = "porous_sink";
    #[inline(always)]
    #[allow(clippy::needless_range_loop)]
    unsafe fn run(k: usize, a: &PorousSinkArgs) {
        // SAFETY: guaranteed by the caller: k < cells.len() == region.len(),
        // every cell inside the cell arrays and listed once, every region
        // inside the table.
        unsafe {
            let c = ld(a.cells.get(), k) as usize;
            let t0 = ld(a.region.get(), k) as usize * POROUS_TABLE;
            let t = a.tensors.get();
            let v = ld(a.volume.get(), c);
            let (u, diag, rhs) = (
                [a.u.x, a.u.y, a.u.z],
                [a.diag.x, a.diag.y, a.diag.z],
                [a.rhs.x, a.rhs.y, a.rhs.z],
            );
            let uc = [u[0].read(c), u[1].read(c), u[2].read(c)];
            let speed = if ld(t, t0 + 18) == 0.0 {
                0.0
            } else {
                foehncraft_core::math::sqrt(uc[0] * uc[0] + uc[1] * uc[1] + uc[2] * uc[2])
            };
            let q = 0.5 * a.rho.read(c) * speed;
            let kr = if a.relative.len == 0 {
                1.0
            } else {
                a.relative.read(c)
            };
            let mut amin = f64::INFINITY;
            for i in 0..3 {
                let mut lag = 0.0;
                let mut r = 0.0;
                let mut aii = 0.0;
                for j in 0..3 {
                    let ij = t0 + 3 * i + j;
                    let aij = (a.mu * ld(t, ij) / kr + q * ld(t, ij + 9)) * v;
                    if j != i {
                        lag += if aij < 0.0 { -aij } else { aij };
                        r -= aij * uc[j];
                    } else {
                        aii = aij;
                    }
                }
                let own = aii;
                let aii = own + lag;
                if aii < amin {
                    amin = aii;
                }
                *diag[i].out().add(c) = diag[i].read(c) + aii / a.alpha;
                r += (aii / a.alpha - own) * uc[i];
                *rhs[i].out().add(c) = rhs[i].read(c) + r;
            }
            let add = amin / (a.alpha * v);
            *a.d.out().add(c) = 1.0 / (1.0 / a.d.read(c) + add);
            *a.dc.out().add(c) = 1.0 / (1.0 / a.dc.read(c) + add);
            *a.ds.out().add(c) = 1.0 / (1.0 / a.ds.read(c) + add / a.theta);
        }
    }
}

/// Arguments of [`BoundaryConstants`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ConstArgs {
    /// Zero-gradient mask per boundary face.
    pub mask: Raw<f64>,
    /// Boundary values.
    pub value: Raw<f64>,
    /// Output per boundary face.
    pub out: Raw<f64>,
}

/// Boundary constants of a gradient ([`k::boundary_constant`]).
pub struct BoundaryConstants;
impl Entry for BoundaryConstants {
    type Args = ConstArgs;
    const NAME: &'static str = "boundary_constants";
    #[inline(always)]
    unsafe fn run(fb: usize, a: &ConstArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe { *a.out.out().add(fb) = k::boundary_constant(fb, a.mask.get(), a.value.get()) }
    }
}

/// Arguments of [`BoundaryValues`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct BoundaryValuesArgs {
    /// Mesh.
    pub m: Mesh,
    /// Face mass flux.
    pub mass_flux: Raw<f64>,
    /// Cell velocity.
    pub u: Raw3,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// Cell pressure.
    pub p: Raw<f64>,
    /// Pressure gradient.
    pub grad_p: Raw3,
    /// Prescribed boundary velocity.
    pub ub_set: Raw3,
    /// Output: boundary velocity.
    pub ub: Raw3,
    /// Output: boundary pressure.
    pub pb: Raw<f64>,
}

/// New boundary velocity and pressure of boundary face `fb`.
pub struct BoundaryValues;
impl Entry for BoundaryValues {
    type Args = BoundaryValuesArgs;
    const NAME: &'static str = "boundary_values";
    #[inline(always)]
    unsafe fn run(fb: usize, a: &BoundaryValuesArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = k::BoundaryInputs {
                topo: a.m.topo(),
                geo: a.m.geo(),
                rho_face: a.m.rho_face.get(),
                mass_flux: a.mass_flux.get(),
            };
            let (u, g, ub0) = (a.u.v(), a.grad_u.v(), a.ub_set.v());
            let rule = ld(a.m.ub_rule.get(), fb);
            let conv = if rule == k::UB_CONVECTIVE {
                (a.m.conv.v().at(fb), ld(a.m.beta.get(), fb))
            } else {
                ([0.0; 3], 0.0)
            };
            let v = k::boundary_velocity(fb, &inp, rule, ub0.at(fb), conv, &u, &g);
            *a.ub.x.out().add(fb) = v[0];
            *a.ub.y.out().add(fb) = v[1];
            *a.ub.z.out().add(fb) = v[2];
            let (p, gp) = (a.p.get(), a.grad_p.v());
            *a.pb.out().add(fb) = k::boundary_pressure(
                fb,
                &inp,
                ld(a.m.pb_rule.get(), fb),
                ld(a.m.pset.get(), fb),
                p,
                &gp,
                a.m.pb_offset.get(),
            );
        }
    }
}

/// Arguments of [`Gradient`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct GradientArgs {
    /// Mesh.
    pub m: Mesh,
    /// Least-squares weights.
    pub w: Raw3,
    /// Cell values.
    pub phi: Raw<f64>,
    /// Boundary coefficient a (the zero-gradient mask).
    pub bc_a: Raw<f64>,
    /// Boundary constant b.
    pub bc_b: Raw<f64>,
    /// Jump per periodic face (empty: plain periodic).
    pub jump: Raw<f64>,
    /// The vector field whose component `component` is `phi`, for the
    /// turned periodic faces (D29, [`fv::lsq_gradient_component`]); empty
    /// for a scalar.
    pub vector: Raw3,
    /// The component of `vector` that `phi` is.
    pub component: u64,
    /// Output gradient.
    pub out: Raw3,
}

/// Least-squares gradient of cell `c` ([`fv::lsq_gradient`]).
pub struct Gradient;
impl Entry for Gradient {
    type Args = GradientArgs;
    const NAME: &'static str = "gradient";
    #[inline(always)]
    unsafe fn run(c: usize, a: &GradientArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let bc = Boundary {
                a: a.bc_a.get(),
                b: a.bc_b.get(),
                jump: a.jump.get(),
            };
            let g = if a.vector.x.len == 0 {
                fv::lsq_gradient(c, &a.m.topo(), &a.w.v(), a.phi.get(), &bc)
            } else {
                fv::lsq_gradient_component(
                    c,
                    &a.m.topo(),
                    &a.w.v(),
                    &a.vector.v(),
                    a.component as usize,
                    a.phi.get(),
                    &bc,
                )
            };
            *a.out.x.out().add(c) = g[0];
            *a.out.y.out().add(c) = g[1];
            *a.out.z.out().add(c) = g[2];
        }
    }
}

/// Arguments of [`Limiter`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct LimiterArgs {
    /// Mesh.
    pub m: Mesh,
    /// Cell values.
    pub phi: Raw<f64>,
    /// Boundary coefficient a.
    pub bc_a: Raw<f64>,
    /// Boundary constant b.
    pub bc_b: Raw<f64>,
    /// Jump per periodic face (empty: plain periodic).
    pub jump: Raw<f64>,
    /// Gradient.
    pub grad: Raw3,
    /// ε² per cell or one value.
    pub eps2: Raw<f64>,
    /// The velocity whose component `component` `phi` is (empty: a
    /// scalar): across turned periodic faces the bounds take the turned
    /// neighbour vector (D29).
    pub vector: Raw3,
    /// Component of `vector`.
    pub component: u64,
    /// Output ψ.
    pub out: Raw<f64>,
}

/// Venkatakrishnan limiter of cell `c` ([`fv::venkat_limiter`]).
pub struct Limiter;
impl Entry for Limiter {
    type Args = LimiterArgs;
    const NAME: &'static str = "limiter";
    #[inline(always)]
    unsafe fn run(c: usize, a: &LimiterArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let bc = Boundary {
                a: a.bc_a.get(),
                b: a.bc_b.get(),
                jump: a.jump.get(),
            };
            let u = a.vector.v();
            *a.out.out().add(c) = fv::venkat_limiter_component(
                c,
                &a.m.topo(),
                a.phi.get(),
                &bc,
                &a.grad.v(),
                &a.m.cell_centroid.v(),
                &a.m.face_centroid.v(),
                a.eps2.get(),
                (!u.x.is_empty()).then_some((&u, a.component as usize)),
            );
        }
    }
}

/// Arguments of [`VertexBounds`] and [`MlpLimiter`] (the
/// multi-dimensional limiting process, Park & Kim 2012).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MlpArgs {
    /// Mesh (topology, cell centroids).
    pub m: Mesh,
    /// Start of the cells of each vertex (one more entry than vertices).
    pub vert_ptr: Raw<u32>,
    /// The cells of the vertices.
    pub vert_cells: Raw<u32>,
    /// Start of the boundary faces of each vertex.
    pub bface_ptr: Raw<u32>,
    /// The boundary faces (boundary face indices) of the vertices.
    pub bfaces: Raw<u32>,
    /// Start of the vertices of each cell.
    pub cell_ptr: Raw<u32>,
    /// The vertices of the cells.
    pub cell_verts: Raw<u32>,
    /// Vertex coordinates.
    pub points: Raw3,
    /// Cell values.
    pub phi: Raw<f64>,
    /// Boundary coefficient a.
    pub bc_a: Raw<f64>,
    /// Boundary constant b.
    pub bc_b: Raw<f64>,
    /// Gradient.
    pub grad: Raw3,
    /// Bounds per vertex (written by [`VertexBounds`]).
    pub vmin: Raw<f64>,
    /// Bounds per vertex.
    pub vmax: Raw<f64>,
    /// Limiter function ([`fv::mlp_limiter`]).
    pub func: u64,
    /// Threshold ε in the units of φ.
    pub eps: f64,
    /// Factor of ε per cell (empty: none).
    pub eps_cell: Raw<f64>,
    /// Relaxation β of ψ between calls, ψ ← ψ + β (ψ_new − ψ) (1: the new
    /// value).
    pub relax: f64,
    /// Output ψ per cell (read as the last ψ when `relax` < 1).
    pub out: Raw<f64>,
}

/// The bounds of every vertex over its MLP stencil ([`fv::vertex_bounds`]).
pub struct VertexBounds;
impl Entry for VertexBounds {
    type Args = MlpArgs;
    const NAME: &'static str = "vertex_bounds";
    #[inline(always)]
    unsafe fn run(v: usize, a: &MlpArgs) {
        // SAFETY: guaranteed by the caller; index v only.
        unsafe {
            let bc = Boundary {
                a: a.bc_a.get(),
                b: a.bc_b.get(),
                jump: &[],
            };
            let (mn, mx) = fv::vertex_bounds(
                v,
                a.vert_ptr.get(),
                a.vert_cells.get(),
                a.bface_ptr.get(),
                a.bfaces.get(),
                &a.m.topo(),
                a.phi.get(),
                &bc,
            );
            *a.vmin.out().add(v) = mn;
            *a.vmax.out().add(v) = mx;
        }
    }
}

/// The MLP limiter of cell `c` ([`fv::mlp_limiter`]).
pub struct MlpLimiter;
impl Entry for MlpLimiter {
    type Args = MlpArgs;
    const NAME: &'static str = "mlp_limiter";
    #[inline(always)]
    unsafe fn run(c: usize, a: &MlpArgs) {
        // SAFETY: guaranteed by the caller; index c only.
        unsafe {
            let psi = fv::mlp_limiter(
                c,
                a.cell_ptr.get(),
                a.cell_verts.get(),
                &a.points.v(),
                a.vmin.get(),
                a.vmax.get(),
                a.phi.get(),
                &a.grad.v(),
                &a.m.cell_centroid.v(),
                a.func as u32,
                a.eps,
                a.eps_cell.get(),
            );
            let o = a.out.out().add(c);
            *o = if a.relax < 1.0 {
                *o + a.relax * (psi - *o)
            } else {
                psi
            };
        }
    }
}

/// Arguments of [`MassFlux`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MassFluxArgs {
    /// Mesh.
    pub m: Mesh,
    /// Cell velocity.
    pub u: Raw3,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// Cell pressure.
    pub p: Raw<f64>,
    /// Pressure gradient.
    pub grad_p: Raw3,
    /// Boundary pressure.
    pub pb: Raw<f64>,
    /// Boundary velocity.
    pub ub: Raw3,
    /// D per cell (zeros: the plain interpolated flux).
    pub d: Raw<f64>,
    /// Relaxation term per face.
    pub relax: Raw<f64>,
    /// 1 with the time-step term.
    pub transient: u32,
    /// D^s per cell.
    pub ds: Raw<f64>,
    /// Old-level part Y per face.
    pub time: Raw<f64>,
    /// α_u.
    pub alpha: f64,
    /// Velocity limiter per cell (read when `bounded` is 1).
    pub psi: Raw3,
    /// 1 for the bounded face velocity (D50).
    pub bounded: u32,
    /// Output per face.
    pub out: Raw<f64>,
}

impl MassFluxArgs {
    /// The inputs of the kernels.
    ///
    /// # Safety
    /// The arrays are live for the call ([`Raw::get`]).
    #[inline(always)]
    unsafe fn inputs(&self) -> k::FluxInputs<'_, f64> {
        // SAFETY: guaranteed by the caller.
        unsafe {
            k::FluxInputs {
                topo: self.m.topo(),
                geo: self.m.geo(),
                rho_face: self.m.rho_face.get(),
                u: self.u.v(),
                grad: self.grad_u.v(),
                p: self.p.get(),
                grad_p: self.grad_p.v(),
                pb: self.pb.get(),
                pset: self.m.pset.get(),
                ub: self.ub.v(),
                flux_kind: self.m.flux_kind.get(),
                mom_kind: self.m.mom_kind.get(),
                d: self.d.get(),
                relax: self.relax.get(),
                transient: self.transient != 0,
                ds: self.ds.get(),
                time: self.time.get(),
                alpha: self.alpha,
                psi: self.psi.v(),
                bounded: self.bounded != 0,
                jump_offset: self.m.jump_offset.get(),
                body: self.m.body.v(),
            }
        }
    }
}

/// Rhie–Chow face mass flux ([`k::face_mass_flux`]).
pub struct MassFlux;
impl Entry for MassFlux {
    type Args = MassFluxArgs;
    const NAME: &'static str = "mass_flux";
    #[inline(always)]
    unsafe fn run(f: usize, a: &MassFluxArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(f) = k::face_mass_flux(f, &a.inputs());
        }
    }
}

/// Arguments of [`MomentumFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MomentumFaceArgs {
    /// Mesh.
    pub m: Mesh,
    /// Convecting mass flux.
    pub mass_flux: Raw<f64>,
    /// Cell velocity.
    pub u: Raw3,
    /// Velocity of the central correction.
    pub uc: Raw3,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// Limiter per component.
    pub psi: Raw3,
    /// Boundary velocity.
    pub ub: Raw3,
    /// 1 linear upwind, 0 upwind.
    pub blend: f64,
    /// Fraction of the bounded central scheme.
    pub central: f64,
    /// Per-face central fraction (D174); empty: `central`.
    pub face_central: Raw<f64>,
    /// β of its bounding.
    pub beta: f64,
    /// 1 with the non-orthogonal correction.
    pub nonorth: f64,
    /// 1 with convection.
    pub convection: f64,
    /// 1 with the transposed viscous stress (turbulent flow).
    pub transposed: f64,
    /// 1 for its trace-free form (D50).
    pub trace_free: f64,
    /// 1 with the transposed stress also on outflow faces (step 41, P1).
    pub outflow_stress: f64,
    /// Output c_P.
    pub cp: Raw<f64>,
    /// Output c_N.
    pub cn: Raw<f64>,
    /// Output b_f.
    pub bf: Raw3,
}

/// Momentum face coefficients ([`k::momentum_face`]).
pub struct MomentumFaces;
impl Entry for MomentumFaces {
    type Args = MomentumFaceArgs;
    const NAME: &'static str = "momentum_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &MomentumFaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = k::MomentumInputs {
                topo: a.m.topo(),
                geo: a.m.geo(),
                mass_flux: a.mass_flux.get(),
                mu: a.m.mu_face.get(),
                u: a.u.v(),
                uc: a.uc.v(),
                grad: a.grad_u.v(),
                psi: a.psi.v(),
                ub: a.ub.v(),
                mom_kind: a.m.mom_kind.get(),
                blend: a.blend,
                central: a.central,
                face_central: a.face_central.get(),
                beta: a.beta,
                nonorth: a.nonorth,
                convection: a.convection,
                transposed: a.transposed,
                rho: a.m.rho.get(),
                trace_free: a.trace_free,
                outflow_stress: a.outflow_stress,
            };
            let (cp, cn, b) = k::momentum_face(f, &inp);
            *a.cp.out().add(f) = cp;
            *a.cn.out().add(f) = cn;
            *a.bf.x.out().add(f) = b[0];
            *a.bf.y.out().add(f) = b[1];
            *a.bf.z.out().add(f) = b[2];
        }
    }
}

/// Arguments of [`BlendFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct BlendFaceArgs {
    /// Mesh.
    pub m: Mesh,
    /// Cell velocity.
    pub u: Raw3,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// Central fraction per face before the sensor; empty: `central`.
    pub base: Raw<f64>,
    /// Central fraction where `base` is empty.
    pub central: f64,
    /// Fraction a full wiggle takes off.
    pub upwind: f64,
    /// Noise threshold relative to the speed.
    pub threshold: f64,
    /// Output: central fraction per face.
    pub out: Raw<f64>,
}

/// The wiggle sensor of the per-face convection blend (D174,
/// [`k::blend_face`]).
pub struct BlendFaces;
impl Entry for BlendFaces {
    type Args = BlendFaceArgs;
    const NAME: &'static str = "blend_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &BlendFaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = k::BlendInputs {
                topo: a.m.topo(),
                geo: a.m.geo(),
                u: a.u.v(),
                grad: a.grad_u.v(),
                base: a.base.get(),
                central: a.central,
                upwind: a.upwind,
                threshold: a.threshold,
            };
            *a.out.out().add(f) = k::blend_face(f, &inp);
        }
    }
}

/// Arguments of [`SgsCells`] and [`SgsFaces`] (step 37, LES6).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SgsArgs {
    /// Mesh.
    pub m: Mesh,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// The filter width Δ per cell.
    pub delta: Raw<f64>,
    /// The model constant.
    pub constant: f64,
    /// The model ([`crate::turb::sgs::SIGMA`] …).
    pub model: u64,
    /// ν_sgs per cell: the output of [`SgsCells`], an input of
    /// [`SgsFaces`] (own and halo cells).
    pub nu: Raw<f64>,
    /// The laminar viscosity per face.
    pub mu: Raw<f64>,
    /// μ_w of the wall model per boundary face (used where > 0); empty:
    /// no wall model.
    pub wall: Raw<f64>,
    /// Output of [`SgsFaces`]: μ + ρ_f ν_sgs,f per face.
    pub out: Raw<f64>,
}

/// ν_sgs per cell from the resolved velocity gradient
/// ([`crate::turb::sgs::eddy_viscosity`]).
pub struct SgsCells;
impl Entry for SgsCells {
    type Args = SgsArgs;
    const NAME: &'static str = "sgs_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let t = [g.x.at(c), g.y.at(c), g.z.at(c)];
            *a.nu.out().add(c) = crate::turb::sgs::eddy_viscosity(
                a.model as u32,
                a.constant,
                ld(a.delta.get(), c),
                &t,
            );
        }
    }
}

/// The face viscosity of a large-eddy simulation: μ_f + ρ_f (w ν_P +
/// (1 − w) ν_N) on the interior faces, μ_f on the boundary faces, μ_w on
/// the faces of the wall model.
pub struct SgsFaces;
impl Entry for SgsFaces {
    type Args = SgsArgs;
    const NAME: &'static str = "sgs_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &SgsArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let ni = a.m.n_interior as usize;
            let mu = ld(a.mu.get(), f);
            let v = if f < ni {
                let p = ld(a.m.owner.get(), f) as usize;
                let n = ld(a.m.neighbour.get(), f) as usize;
                let w = ld(a.m.weight.get(), f);
                let nu = a.nu.get();
                mu + ld(a.m.rho_face.get(), f) * (w * ld(nu, p) + (1.0 - w) * ld(nu, n))
            } else {
                let wm = if a.wall.len > 0 {
                    ld(a.wall.get(), f - ni)
                } else {
                    0.0
                };
                if wm > 0.0 { wm } else { mu }
            };
            *a.out.out().add(f) = v;
        }
    }
}

/// Arguments of the entries of the dynamic procedure of the subgrid
/// models (step 37, item 7; [`crate::turb::sgs_dynamic`]).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SgsDynArgs {
    /// Mesh.
    pub m: Mesh,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// Cell velocity.
    pub u: Raw3,
    /// The filter width Δ per cell.
    pub delta: Raw<f64>,
    /// The model ([`crate::turb::sgs::SIGMA`] …).
    pub model: u64,
    /// The quantities of the test filter per cell (own and halo cells):
    /// the output of [`SgsDynInputs`], an input of [`SgsDynGermano`].
    pub q: [Raw<f64>; crate::turb::sgs_dynamic::N],
    /// A fixed (Δ̂/Δ)² where > 0; 0: from the second moment of the stencil.
    pub ratio2: f64,
    /// L:M per cell (own and halo cells for [`SgsDynLocal`]).
    pub lm: Raw<f64>,
    /// M:M per cell.
    pub mm: Raw<f64>,
    /// The Lagrangian averages of the last step (own and halo cells).
    pub i_lm: Raw<f64>,
    /// See `i_lm`.
    pub i_mm: Raw<f64>,
    /// Output of [`SgsDynLagrangian`]: the averages of this step.
    pub i_lm_new: Raw<f64>,
    /// See `i_lm_new`.
    pub i_mm_new: Raw<f64>,
    /// Face mass flux (kg/s) out of the owner.
    pub mass: Raw<f64>,
    /// The time step (s).
    pub dt: f64,
    /// θ of the Lagrangian time scale.
    pub theta: f64,
    /// 1: the averages of the last step are not set yet; they start from
    /// the static model, I_LM = c0 M:M, I_MM = M:M.
    pub first: u64,
    /// The static coefficient of the start (see `first`).
    pub c0: f64,
    /// The upper clip of the coefficient.
    pub cmax: f64,
    /// The coefficient C per cell: the output of [`SgsDynLocal`] and
    /// [`SgsDynLagrangian`], an input of [`SgsDynCells`].
    pub coef: Raw<f64>,
    /// Output of [`SgsDynCells`]: ν_sgs per cell.
    pub nu: Raw<f64>,
}

/// The other cell of the face entry `e` of a cell and its centroid (moved
/// by the period across a periodic face); `None` on a boundary face.
#[inline(always)]
unsafe fn stencil_cell(m: &Mesh, e: u32) -> Option<(usize, [f64; 3])> {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let (f, is_nb) = crate::unpack_face(e);
        if f >= m.n_interior as usize {
            return None;
        }
        let n = if is_nb {
            m.owner.read(f)
        } else {
            m.neighbour.read(f)
        } as usize;
        let x = fv::neighbour_centroid(f, n, &m.topo(), &m.cell_centroid.v(), &m.shift.v());
        Some((n, x))
    }
}

/// The quantities of the test filter of cell `c`
/// ([`crate::turb::sgs_dynamic::inputs`]).
pub struct SgsDynInputs;
impl Entry for SgsDynInputs {
    type Args = SgsDynArgs;
    const NAME: &'static str = "sgs_dyn_inputs";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsDynArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let t = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let q = crate::turb::sgs_dynamic::inputs(
                a.model as u32,
                a.delta.read(c),
                a.u.v().at(c),
                &t,
            );
            let mut k = 0;
            while k < crate::turb::sgs_dynamic::N {
                *a.q[k].out().add(c) = q[k];
                k += 1;
            }
        }
    }
}

/// The test filter of cell `c` (the volume-weighted mean over the cell and
/// its face neighbours) and L:M, M:M of the Germano identity
/// ([`crate::turb::sgs_dynamic::germano`]).
pub struct SgsDynGermano;
impl Entry for SgsDynGermano {
    type Args = SgsDynArgs;
    const NAME: &'static str = "sgs_dyn_germano";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsDynArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            use crate::turb::sgs_dynamic::{N, germano};
            let vc = a.m.volume.read(c);
            let xc = a.m.cell_centroid.v().at(c);
            let mut q = [0.0f64; N];
            let mut k = 0;
            while k < N {
                q[k] = vc * a.q[k].read(c);
                k += 1;
            }
            // the weighted sums of the positions (relative to the cell) for
            // the second moment
            let (mut w, mut s1, mut s2) = (vc, [0.0f64; 3], 0.0f64);
            let (lo, hi) = (
                a.m.cell_ptr.read(c) as usize,
                a.m.cell_ptr.read(c + 1) as usize,
            );
            let mut e = lo;
            while e < hi {
                if let Some((n, xn)) = stencil_cell(&a.m, a.m.cell_faces.read(e)) {
                    let vn = a.m.volume.read(n);
                    let mut k = 0;
                    while k < N {
                        q[k] += vn * a.q[k].read(n);
                        k += 1;
                    }
                    let r = [xn[0] - xc[0], xn[1] - xc[1], xn[2] - xc[2]];
                    w += vn;
                    s1[0] += vn * r[0];
                    s1[1] += vn * r[1];
                    s1[2] += vn * r[2];
                    s2 += vn * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
                }
                e += 1;
            }
            let inv = 1.0 / w;
            let mut k = 0;
            while k < N {
                q[k] *= inv;
                k += 1;
            }
            let d = a.delta.read(c);
            let dh2 = if a.ratio2 > 0.0 {
                a.ratio2 * d * d
            } else {
                // Δ̂² = Δ² + 4 m, m the second moment about the mean
                let mean2 = (s1[0] * s1[0] + s1[1] * s1[1] + s1[2] * s1[2]) * inv * inv;
                d * d + 4.0 * (s2 * inv - mean2).max(0.0)
            };
            let (lm, mm) = germano(a.model as u32, &q, dh2);
            *a.lm.out().add(c) = lm;
            *a.mm.out().add(c) = mm;
        }
    }
}

/// The coefficient of cell `c` from L:M and M:M averaged over the test
/// filter stencil (volume-weighted), clipped to [0, cmax].
pub struct SgsDynLocal;
impl Entry for SgsDynLocal {
    type Args = SgsDynArgs;
    const NAME: &'static str = "sgs_dyn_local";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsDynArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let vc = a.m.volume.read(c);
            let (mut lm, mut mm) = (vc * a.lm.read(c), vc * a.mm.read(c));
            let (lo, hi) = (
                a.m.cell_ptr.read(c) as usize,
                a.m.cell_ptr.read(c + 1) as usize,
            );
            let mut e = lo;
            while e < hi {
                if let Some((n, _)) = stencil_cell(&a.m, a.m.cell_faces.read(e)) {
                    let vn = a.m.volume.read(n);
                    lm += vn * a.lm.read(n);
                    mm += vn * a.mm.read(n);
                }
                e += 1;
            }
            *a.coef.out().add(c) = crate::turb::sgs_dynamic::coefficient(lm, mm, a.cmax);
        }
    }
}

/// The Lagrangian averages of cell `c` (Meneveau, Lund & Cabot 1996):
/// the averages of the last step carried to the cell by one implicit
/// upwind sweep, relaxed toward this step's L:M and M:M
/// ([`crate::turb::sgs_dynamic::lagrangian`]), and the coefficient.
pub struct SgsDynLagrangian;
impl Entry for SgsDynLagrangian {
    type Args = SgsDynArgs;
    const NAME: &'static str = "sgs_dyn_lagrangian";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsDynArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            use crate::turb::sgs_dynamic::{coefficient, lagrangian, upwind};
            let (lm, mm) = (a.lm.read(c), a.mm.read(c));
            let (ilm, imm) = if a.first != 0 {
                ((a.c0 * mm).max(0.0), mm)
            } else {
                let ni = a.m.n_interior as usize;
                let (mut q, mut ql, mut qm) = (0.0, 0.0, 0.0);
                let (lo, hi) = (
                    a.m.cell_ptr.read(c) as usize,
                    a.m.cell_ptr.read(c + 1) as usize,
                );
                let mut e = lo;
                while e < hi {
                    let (f, is_nb) = crate::unpack_face(a.m.cell_faces.read(e));
                    if f < ni {
                        // the volume flux into the cell
                        let v = a.mass.read(f) / a.m.rho_face.read(f);
                        let v = if is_nb { v } else { -v };
                        if v > 0.0 {
                            let n = if is_nb {
                                a.m.owner.read(f)
                            } else {
                                a.m.neighbour.read(f)
                            } as usize;
                            q += v;
                            ql += v * a.i_lm.read(n);
                            qm += v * a.i_mm.read(n);
                        }
                    }
                    e += 1;
                }
                let vol = a.m.volume.read(c);
                let ilm = upwind(a.i_lm.read(c), q, ql, vol, a.dt);
                let imm = upwind(a.i_mm.read(c), q, qm, vol, a.dt);
                lagrangian(lm, mm, ilm, imm, a.delta.read(c), a.dt, a.theta)
            };
            *a.i_lm_new.out().add(c) = ilm;
            *a.i_mm_new.out().add(c) = imm;
            *a.coef.out().add(c) = coefficient(ilm, imm, a.cmax);
        }
    }
}

/// ν_sgs of cell `c` from the dynamic coefficient: C Δ² 𝒟(g)
/// ([`crate::turb::sgs::operator`]), C clipped to [0, cmax].
pub struct SgsDynCells;
impl Entry for SgsDynCells {
    type Args = SgsDynArgs;
    const NAME: &'static str = "sgs_dyn_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsDynArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let t = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let d = a.delta.read(c);
            let cf = a.coef.read(c).max(0.0).min(a.cmax);
            *a.nu.out().add(c) = cf * d * d * crate::turb::sgs::operator(a.model as u32, &t);
        }
    }
}

/// Arguments of the entries of the subgrid terms at an interface and of the
/// one-equation model (step 38, LM3; [`crate::turb::sgs_interface`]). An
/// entry reads the arrays its text names.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SgsInterfaceArgs {
    /// Mesh.
    pub m: Mesh,
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// Cell velocity.
    pub u: Raw3,
    /// α per cell.
    pub alpha: Raw<f64>,
    /// The smoothed α̃ per cell.
    pub alpha_s: Raw<f64>,
    /// ∇α̃ per cell.
    pub grad: Raw3,
    /// |∇α̃| per cell.
    pub gnorm: Raw<f64>,
    /// The curvature per cell.
    pub kappa: Raw<f64>,
    /// The filter width Δ per cell.
    pub delta: Raw<f64>,
    /// The subgrid kinetic energy k per cell.
    pub k: Raw<f64>,
    /// ν_sgs per cell.
    pub nu: Raw<f64>,
    /// The subgrid flux τ_α of the volume fraction per cell (m/s).
    pub tau: Raw3,
    /// The subgrid surface-tension force per cell (N/m³).
    pub force: Raw3,
    /// Its power on the subgrid motion per cell (W/m³).
    pub power: Raw<f64>,
    /// A face array: the flux τ_α·S before the limiter, the offsets of the
    /// resolved surface tension, the central fraction before the interface.
    pub face: Raw<f64>,
    /// The share of the outflow that a cell can give ([`SgsAlphaRoom`]).
    pub give: Raw<f64>,
    /// The share of the inflow that a cell can take.
    pub take: Raw<f64>,
    /// (ρ₁ − ρ₂) g (N/m³).
    pub weight: [f64; 3],
    /// The first constant (of the model of the entry).
    pub c: f64,
    /// The second one.
    pub c2: f64,
    /// σ (N/m).
    pub sigma: f64,
    /// The time step (s).
    pub dt: f64,
    /// The gradient below which there is no interface (1/m), or the floor
    /// of k.
    pub tiny: f64,
    /// The model or the side of the damping.
    pub mode: u64,
    /// Output.
    pub out: Raw<f64>,
    /// Second output.
    pub out2: Raw<f64>,
    /// Vector output.
    pub out3: Raw3,
}

/// The moments of a stencil (a cell and its face neighbours) about its
/// weighted centre, as [`SgsDynGermano`].
struct Moments {
    w: f64,
    s1: [f64; 3],
    s2: f64,
}

impl Moments {
    #[inline(always)]
    fn of(w: f64) -> Self {
        Self {
            w,
            s1: [0.0; 3],
            s2: 0.0,
        }
    }

    #[inline(always)]
    fn add(&mut self, w: f64, xc: [f64; 3], x: [f64; 3]) {
        let r = [x[0] - xc[0], x[1] - xc[1], x[2] - xc[2]];
        self.w += w;
        self.s1[0] += w * r[0];
        self.s1[1] += w * r[1];
        self.s1[2] += w * r[2];
        self.s2 += w * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    }

    #[inline(always)]
    fn second(&self) -> f64 {
        let i = 1.0 / self.w;
        let [a, b, c] = self.s1;
        (self.s2 * i - (a * a + b * b + c * c) * i * i).max(0.0)
    }
}

/// τ_α of cell `c` into `out3` from `alpha`, `u` (similarity) or `alpha`,
/// `grad`, `gnorm`, `grad_u` (bimodal), times the constant `c`.
pub struct SgsAlphaFlux;
impl Entry for SgsAlphaFlux {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_alpha_flux";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            use crate::turb::sgs_interface as si;
            let t = if a.mode as u32 == si::FLUX_BIMODAL {
                let g = a.grad_u.v();
                si::bimodal_flux(
                    a.c,
                    a.alpha.read(c),
                    a.grad.v().at(c),
                    a.gnorm.read(c),
                    a.tiny,
                    a.delta.read(c),
                    &[g.x.at(c), g.y.at(c), g.z.at(c)],
                )
            } else {
                let vc = a.m.volume.read(c);
                let xc = a.m.cell_centroid.v().at(c);
                let mut mo = Moments::of(vc);
                // velocities relative to the cell: no difference of large
                // numbers in a fast uniform stream
                let u0 = a.u.v().at(c);
                let a0 = a.alpha.read(c);
                let (mut sa, mut su, mut sau) = (0.0f64, [0.0f64; 3], [0.0f64; 3]);
                let (lo, hi) = (
                    a.m.cell_ptr.read(c) as usize,
                    a.m.cell_ptr.read(c + 1) as usize,
                );
                let mut e = lo;
                while e < hi {
                    if let Some((n, xn)) = stencil_cell(&a.m, a.m.cell_faces.read(e)) {
                        let vn = a.m.volume.read(n);
                        let un = a.u.v().at(n);
                        let da = a.alpha.read(n) - a0;
                        sa += vn * da;
                        let mut i = 0;
                        while i < 3 {
                            let du = un[i] - u0[i];
                            su[i] += vn * du;
                            sau[i] += vn * da * du;
                            i += 1;
                        }
                        mo.add(vn, xc, xn);
                    }
                    e += 1;
                }
                let inv = 1.0 / mo.w;
                let s = a.c * si::similarity_scale(a.delta.read(c), mo.second());
                let f = |i: usize| s * (sau[i] * inv - sa * inv * (su[i] * inv));
                [f(0), f(1), f(2)]
            };
            *a.out3.x.out().add(c) = t[0];
            *a.out3.y.out().add(c) = t[1];
            *a.out3.z.out().add(c) = t[2];
        }
    }
}

/// The volume flux τ_α·S of phase 1 through face `f` (m³/s) from `tau`, 0
/// on the boundary.
pub struct SgsAlphaFaces;
impl Entry for SgsAlphaFaces {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_alpha_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(f) = if f < a.m.n_interior as usize {
                let p = a.m.owner.read(f) as usize;
                let n = a.m.neighbour.read(f) as usize;
                let w = a.m.weight.read(f);
                let (tp, tn) = (a.tau.v().at(p), a.tau.v().at(n));
                let s = a.m.area.v().at(f);
                let t = |i: usize| (w * tp[i] + (1.0 - w) * tn[i]) * s[i];
                t(0) + t(1) + t(2)
            } else {
                0.0
            };
        }
    }
}

/// The shares of the subgrid fluxes `face` that keep α of cell `c` between
/// 0 and 1 over the step `dt` (the limiter of flux-corrected transport,
/// Zalesak, J. Comput. Phys. 31, 335 (1979)): of the outflow into `out`,
/// of the inflow into `out2`.
pub struct SgsAlphaRoom;
impl Entry for SgsAlphaRoom {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_alpha_room";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (mut out, mut inn) = (0.0f64, 0.0f64);
            let (lo, hi) = (
                a.m.cell_ptr.read(c) as usize,
                a.m.cell_ptr.read(c + 1) as usize,
            );
            let mut e = lo;
            while e < hi {
                let (f, is_nb) = crate::unpack_face(a.m.cell_faces.read(e));
                let j = a.face.read(f);
                let j = if is_nb { -j } else { j };
                if j > 0.0 {
                    out += j;
                } else {
                    inn -= j;
                }
                e += 1;
            }
            let v = a.m.volume.read(c) / a.dt;
            let al = a.alpha.read(c);
            let share = |room: f64, flux: f64| {
                let room = room.max(0.0) * v;
                if flux > room { room / flux } else { 1.0 }
            };
            *a.out.out().add(c) = share(al, out);
            *a.out2.out().add(c) = share(1.0 - al, inn);
        }
    }
}

/// The limited subgrid flux of face `f`: `face` times the smaller of the
/// shares of the giving and the taking cell (`give`, `take`).
pub struct SgsAlphaLimit;
impl Entry for SgsAlphaLimit {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_alpha_limit";
    #[inline(always)]
    unsafe fn run(f: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(f) = if f < a.m.n_interior as usize {
                let p = a.m.owner.read(f) as usize;
                let n = a.m.neighbour.read(f) as usize;
                let j = a.face.read(f);
                let (from, to) = if j > 0.0 { (p, n) } else { (n, p) };
                j * a.give.read(from).min(a.take.read(to))
            } else {
                0.0
            };
        }
    }
}

/// α of cell `c` after the subgrid fluxes `face` over `dt`, into `out`.
/// The limiter keeps it between 0 and 1 to round-off, which is cut.
pub struct SgsAlphaUpdate;
impl Entry for SgsAlphaUpdate {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_alpha_update";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let mut s = 0.0f64;
            let (lo, hi) = (
                a.m.cell_ptr.read(c) as usize,
                a.m.cell_ptr.read(c + 1) as usize,
            );
            let mut e = lo;
            while e < hi {
                let (f, is_nb) = crate::unpack_face(a.m.cell_faces.read(e));
                let j = a.face.read(f);
                s += if is_nb { -j } else { j };
                e += 1;
            }
            let v = a.alpha.read(c) - a.dt * s / a.m.volume.read(c);
            *a.out.out().add(c) = v.clamp(0.0, 1.0);
        }
    }
}

/// The subgrid surface tension of cell `c` by scale similarity with means
/// weighted by |∇α̃| (constant `c`): the force into `out3`, and its power on
/// the subgrid motion ⟨f·u⟩ − ⟨f⟩·⟨u⟩ into `out`, from `grad`, `gnorm`,
/// `kappa`, `u` and `sigma`.
pub struct SgsTensionCells;
impl Entry for SgsTensionCells {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_tension_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let vc = a.m.volume.read(c);
            let xc = a.m.cell_centroid.v().at(c);
            let mut mo = Moments::of(vc);
            // sums weighted with V |∇α̃|: the weight itself, κ, n and κ n;
            // with V: f and f·u (u relative to the cell)
            let u0 = a.u.v().at(c);
            let (mut w, mut wk, mut wn, mut wkn) = (0.0f64, 0.0f64, [0.0f64; 3], [0.0f64; 3]);
            let (mut su, mut sfu) = ([0.0f64; 3], 0.0f64);
            let mut add = |i: usize, v: f64| {
                let g = a.grad.v().at(i);
                let k = a.kappa.read(i);
                let u = a.u.v().at(i);
                w += v * a.gnorm.read(i);
                wk += v * a.gnorm.read(i) * k;
                let mut d = 0;
                while d < 3 {
                    let du = u[d] - u0[d];
                    wn[d] += v * g[d];
                    wkn[d] += v * k * g[d];
                    su[d] += v * du;
                    sfu += v * k * g[d] * du;
                    d += 1;
                }
            };
            add(c, vc);
            let (lo, hi) = (
                a.m.cell_ptr.read(c) as usize,
                a.m.cell_ptr.read(c + 1) as usize,
            );
            let mut e = lo;
            while e < hi {
                if let Some((n, xn)) = stencil_cell(&a.m, a.m.cell_faces.read(e)) {
                    let vn = a.m.volume.read(n);
                    add(n, vn);
                    mo.add(vn, xc, xn);
                }
                e += 1;
            }
            let inv = 1.0 / mo.w;
            let s = a.sigma
                * a.c
                * crate::turb::sgs_interface::similarity_scale(a.delta.read(c), mo.second());
            let (mut f, mut power) = ([0.0f64; 3], 0.0f64);
            if w * inv > a.tiny {
                let km = wk / w;
                let mut mean = 0.0;
                let mut d = 0;
                while d < 3 {
                    f[d] = s * inv * (wkn[d] - km * wn[d]);
                    mean += wkn[d] * inv * (su[d] * inv);
                    d += 1;
                }
                power = s * (sfu * inv - mean);
            }
            *a.out3.x.out().add(c) = f[0];
            *a.out3.y.out().add(c) = f[1];
            *a.out3.z.out().add(c) = f[2];
            *a.out.out().add(c) = power;
        }
    }
}

/// The jump of the pressure across face `f` that balances the surface
/// tension: that of the resolved one (`face`) and the subgrid force `force`
/// at the face along the line between the two cells.
pub struct SgsTensionFaces;
impl Entry for SgsTensionFaces {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_tension_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let mut o = a.face.read(f);
            if f < a.m.n_interior as usize {
                let p = a.m.owner.read(f) as usize;
                let n = a.m.neighbour.read(f) as usize;
                let w = a.m.weight.read(f);
                let cc = a.m.cell_centroid.v();
                let xp = cc.at(p);
                let xn = fv::neighbour_centroid(f, n, &a.m.topo(), &cc, &a.m.shift.v());
                let (fp, fnb) = (a.force.v().at(p), a.force.v().at(n));
                let t = |i: usize| (w * fp[i] + (1.0 - w) * fnb[i]) * (xn[i] - xp[i]);
                o += t(0) + t(1) + t(2);
            }
            *a.out.out().add(f) = o;
        }
    }
}

/// The factor of ν_sgs of cell `c` near the interface into `out`
/// ([`crate::turb::sgs_interface::damping`]) from `alpha`, `alpha_s`,
/// `gnorm`, the constant `c` and the side `mode`.
pub struct SgsInterfaceDamping;
impl Entry for SgsInterfaceDamping {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_interface_damping";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) = crate::turb::sgs_interface::damping(
                a.c,
                a.mode as u32,
                a.alpha.read(c),
                a.alpha_s.read(c),
                a.gnorm.read(c),
                a.delta.read(c),
            );
        }
    }
}

/// ν_sgs = C_k Δ √k of cell `c` into `out` (`c` = C_k).
pub struct SgsKViscosity;
impl Entry for SgsKViscosity {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_k_viscosity";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) =
                crate::turb::sgs_interface::k_viscosity(a.c, a.delta.read(c), a.k.read(c));
        }
    }
}

/// The start value of k of cell `c` where production and dissipation
/// balance, into `out` (`c` = C_k, `c2` = C_ε, floor `tiny`).
pub struct SgsKStart;
impl Entry for SgsKStart {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_k_start";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            use crate::turb::sgs_interface as si;
            let g = a.grad_u.v();
            let s2 = si::strain_squared(&[g.x.at(c), g.y.at(c), g.z.at(c)]);
            *a.out.out().add(c) = si::k_equilibrium(a.c, a.c2, a.delta.read(c), s2).max(a.tiny);
        }
    }
}

/// The sources S_u (`out`, m²/s³) and S_p (`out2`, 1/s) of the equation of
/// k in cell `c` (`c2` = C_ε, floor `tiny`) from `k`, `nu`, `grad_u`, with
/// the work of the subgrid surface tension (`power`) and of the weight
/// `weight` on the subgrid flux `tau` (each where the array is there).
pub struct SgsKSources;
impl Entry for SgsKSources {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_k_sources";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            use crate::turb::sgs_interface as si;
            let g = a.grad_u.v();
            let s2 = si::strain_squared(&[g.x.at(c), g.y.at(c), g.z.at(c)]);
            let mut p = 0.0;
            if a.power.len > 0 {
                p += a.power.read(c);
            }
            if a.tau.x.len > 0 {
                let t = a.tau.v().at(c);
                p += a.weight[0] * t[0] + a.weight[1] * t[1] + a.weight[2] * t[2];
            }
            let (su, sp) = si::k_sources(
                a.c2,
                a.delta.read(c),
                a.k.read(c),
                a.tiny,
                a.nu.read(c),
                s2,
                p / a.m.rho.read(c),
            );
            *a.out.out().add(c) = su;
            *a.out2.out().add(c) = sp;
        }
    }
}

/// The central fraction of the momentum convection at face `f` near the
/// interface: `face` (empty: `c`) away from it, at most `c2` on it, by the
/// share of [`crate::turb::sgs_interface::interface_share`], into `out`.
pub struct SgsInterfaceBlend;
impl Entry for SgsInterfaceBlend {
    type Args = SgsInterfaceArgs;
    const NAME: &'static str = "sgs_interface_blend";
    #[inline(always)]
    unsafe fn run(f: usize, a: &SgsInterfaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let b = if a.face.len > 0 { a.face.read(f) } else { a.c };
            *a.out.out().add(f) = if f < a.m.n_interior as usize {
                let p = a.m.owner.read(f) as usize;
                let n = a.m.neighbour.read(f) as usize;
                let w =
                    crate::turb::sgs_interface::interface_share(a.alpha.read(p), a.alpha.read(n));
                (1.0 - w) * b + w * b.min(a.c2)
            } else {
                b
            };
        }
    }
}

/// Arguments of [`MomentumRows`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MomentumRowArgs {
    /// Mesh.
    pub m: Mesh,
    /// Face coefficients.
    pub cp: Raw<f64>,
    /// See `cp`.
    pub cn: Raw<f64>,
    /// Deferred parts.
    pub bf: Raw3,
    /// Pressure gradient.
    pub grad_p: Raw3,
    /// Body force per unit volume.
    pub body_force: [f64; 3],
    /// Current velocity.
    pub u: Raw3,
    /// α_u.
    pub alpha: f64,
    /// θ.
    pub theta: f64,
    /// 1 in a time step.
    pub transient: u32,
    /// a₀, −a₁, −a₂ (the density is `m.rho`).
    pub time_a: [f64; 3],
    /// Δt.
    pub dt: f64,
    /// 1/Δτ_P per cell in place of `dt` (stage AS9a; empty: `dt`).
    pub inv_dt: Raw<f64>,
    /// uⁿ.
    pub u_old: Raw3,
    /// uⁿ⁻¹.
    pub u_old2: Raw3,
    /// 1 − θ of the explicit operator.
    pub explicit_weight: f64,
    /// Explicit operator.
    pub explicit: Raw3,
    /// Brinkman sink s_P per cell (empty: none).
    pub sink: Raw<f64>,
    /// Output: matrix values.
    pub val: Raw<f64>,
    /// Output: right-hand sides.
    pub rhs: Raw3,
    /// Output: D.
    pub d: Raw<f64>,
    /// Output: D^s.
    pub ds: Raw<f64>,
    /// Output: D^C.
    pub dc: Raw<f64>,
    /// Output: relaxed diagonals.
    pub diag: Raw3,
}

/// Momentum rows ([`k::momentum_row`]).
pub struct MomentumRows;
impl Entry for MomentumRows {
    type Args = MomentumRowArgs;
    const NAME: &'static str = "momentum_rows";
    #[inline(always)]
    unsafe fn run(c: usize, a: &MomentumRowArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = k::MomentumRowInputs {
                topo: a.m.topo(),
                cp: a.cp.get(),
                cn: a.cn.get(),
                bf: a.bf.v(),
                grad_p: a.grad_p.v(),
                body_force: a.body_force,
                volume: a.m.volume.get(),
                u: a.u.v(),
                alpha: a.alpha,
                layout: a.m.layout(),
                mom_kind: a.m.mom_kind.get(),
                face_area: a.m.area.v(),
                theta: a.theta,
                transient: a.transient != 0,
                rho: a.m.rho.get(),
                rho_old: a.m.rho_old.get(),
                rho_old2: a.m.rho_old2.get(),
                time_a: a.time_a,
                dt: a.dt,
                inv_dt: a.inv_dt.get(),
                u_old: a.u_old.v(),
                u_old2: a.u_old2.v(),
                explicit_weight: a.explicit_weight,
                explicit: a.explicit.v(),
                sink: a.sink.get(),
            };
            let out = k::MomentumRowOut {
                val: a.val.out(),
                rhs: [a.rhs.x.out(), a.rhs.y.out(), a.rhs.z.out()],
                d: a.d.out(),
                ds: a.ds.out(),
                dc: a.dc.out(),
                diag: [a.diag.x.out(), a.diag.y.out(), a.diag.z.out()],
            };
            k::momentum_row(c, &inp, &out);
        }
    }
}

/// Arguments of [`MomentumOperator`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct OperatorArgs {
    /// Mesh.
    pub m: Mesh,
    /// Face coefficients.
    pub cp: Raw<f64>,
    /// See `cp`.
    pub cn: Raw<f64>,
    /// Deferred parts.
    pub bf: Raw3,
    /// Velocity.
    pub u: Raw3,
    /// Output.
    pub out: Raw3,
}

/// Spatial momentum operator ([`k::momentum_operator`]).
pub struct MomentumOperator;
impl Entry for MomentumOperator {
    type Args = OperatorArgs;
    const NAME: &'static str = "momentum_operator";
    #[inline(always)]
    unsafe fn run(c: usize, a: &OperatorArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = k::OperatorInputs {
                topo: a.m.topo(),
                cp: a.cp.get(),
                cn: a.cn.get(),
                bf: a.bf.v(),
                mom_kind: a.m.mom_kind.get(),
                face_area: a.m.area.v(),
                u: a.u.v(),
            };
            let r = k::momentum_operator(c, &inp);
            *a.out.x.out().add(c) = r[0];
            *a.out.y.out().add(c) = r[1];
            *a.out.z.out().add(c) = r[2];
        }
    }
}

/// Arguments of [`ResidualScale`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ResidualScaleArgs {
    /// Velocity.
    pub u: Raw3,
    /// Right-hand sides.
    pub rhs: Raw3,
    /// Relaxed diagonals.
    pub diag: Raw3,
    /// α_u.
    pub alpha: f64,
    /// Output a u (3 per cell, interleaved).
    pub v: Raw<f64>,
    /// Output b (3 per cell, interleaved).
    pub w: Raw<f64>,
}

/// Parts of the momentum residual scale ([`k::residual_scale`]).
pub struct ResidualScale;
impl Entry for ResidualScale {
    type Args = ResidualScaleArgs;
    const NAME: &'static str = "residual_scale";
    #[inline(always)]
    unsafe fn run(c: usize, a: &ResidualScaleArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (v, w) = k::residual_scale(c, &a.u.v(), &a.rhs.v(), &a.diag.v(), a.alpha);
            let mut i = 0;
            while i < 3 {
                *a.v.out().add(3 * c + i) = v[i];
                *a.w.out().add(3 * c + i) = w[i];
                i += 1;
            }
        }
    }
}

/// Arguments of the cell and face entries with one input and one output.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct UnaryArgs {
    /// Mesh.
    pub m: Mesh,
    /// Scalar parameter.
    pub s: f64,
    /// Input.
    pub x: Raw<f64>,
    /// Output.
    pub out: Raw<f64>,
}

/// Slot 0 of row `c` of `out` (matrix values) = `x[c]`.
pub struct SetDiagonal;
impl Entry for SetDiagonal {
    type Args = UnaryArgs;
    const NAME: &'static str = "set_diagonal";
    #[inline(always)]
    unsafe fn run(c: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe { *a.out.out().add(a.m.layout().pos(c, 0)) = ld(a.x.get(), c) }
    }
}

/// `out[c]` = 1 / slot 0 of row `c` of `x` (the Jacobi diagonal of a
/// matrix assembled on the device).
pub struct DiagonalInverse;
impl Entry for DiagonalInverse {
    type Args = UnaryArgs;
    const NAME: &'static str = "diagonal_inverse";
    #[inline(always)]
    unsafe fn run(c: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe { *a.out.out().add(c) = 1.0 / ld(a.x.get(), a.m.layout().pos(c, 0)) }
    }
}

/// Net outflow Σ ±ṁ of cell `c`.
pub struct NetOutflow;
impl Entry for NetOutflow {
    type Args = UnaryArgs;
    const NAME: &'static str = "net_outflow";
    #[inline(always)]
    unsafe fn run(c: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe { *a.out.out().add(c) = k::net_outflow(c, &a.m.topo(), a.x.get()) }
    }
}

/// Throughflow Σ |ṁ| of cell `c`.
pub struct Throughflow;
impl Entry for Throughflow {
    type Args = UnaryArgs;
    const NAME: &'static str = "throughflow";
    #[inline(always)]
    unsafe fn run(c: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe { *a.out.out().add(c) = k::throughflow(c, &a.m.topo(), a.x.get()) }
    }
}

/// Courant number of cell `c` (`s` = Δt / (2ρ)).
pub struct Courant;
impl Entry for Courant {
    type Args = UnaryArgs;
    const NAME: &'static str = "courant";
    #[inline(always)]
    unsafe fn run(c: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) = k::courant(c, &a.m.topo(), a.x.get(), a.m.volume.get(), a.s)
        }
    }
}

/// Pressure-correction coefficient of face `f` from D^C (`s` unused; the
/// density is `m.rho_face`).
pub struct PressureFaces;
impl Entry for PressureFaces {
    type Args = UnaryArgs;
    const NAME: &'static str = "pressure_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(f) = k::pressure_face(
                f,
                &a.m.topo(),
                &a.m.geo(),
                a.m.flux_kind.get(),
                a.m.rho_face.get(),
                a.x.get(),
                a.m.closed.get(),
            )
        }
    }
}

/// Arguments of [`CloseBackflow`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CloseArgs {
    /// Mesh (its `closed` array is written).
    pub m: Mesh,
    /// Predicted face mass flux, updated in place on the boundary faces.
    pub mass_flux: Raw<f64>,
}

/// Backflow suppression of boundary face `fb` ([`k::close_backflow`]):
/// writes the flux of the face (the output is the input, at the same
/// index) and its closed state.
pub struct CloseBackflow;
impl Entry for CloseBackflow {
    type Args = CloseArgs;
    const NAME: &'static str = "close_backflow";
    #[inline(always)]
    unsafe fn run(fb: usize, a: &CloseArgs) {
        // SAFETY: guaranteed by the caller; index fb only.
        unsafe {
            let f = fb + a.m.n_interior as usize;
            let kind = ld(a.m.flux_kind.get(), fb);
            if kind == k::FLUX_PRESSURE_NO_BACKFLOW {
                let (v, c) = k::close_backflow(kind, a.mass_flux.read(f));
                *a.mass_flux.out().add(f) = v;
                *a.m.closed.out().add(fb) = c;
            } else {
                *a.m.closed.out().add(fb) = 0.0;
            }
        }
    }
}

/// Arguments of [`PressureRows`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct PressureRowArgs {
    /// Mesh.
    pub m: Mesh,
    /// Face coefficients.
    pub cf: Raw<f64>,
    /// Mass flux.
    pub mass_flux: Raw<f64>,
    /// Output: matrix values.
    pub val: Raw<f64>,
    /// Output: right-hand side.
    pub rhs: Raw<f64>,
}

/// Pressure-correction rows ([`k::pressure_row`]).
pub struct PressureRows;
impl Entry for PressureRows {
    type Args = PressureRowArgs;
    const NAME: &'static str = "pressure_rows";
    #[inline(always)]
    unsafe fn run(c: usize, a: &PressureRowArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            k::pressure_row(
                c,
                &a.m.topo(),
                a.cf.get(),
                a.mass_flux.get(),
                a.m.mass_source.get(),
                &a.m.layout(),
                a.val.out(),
                a.rhs.out(),
            )
        }
    }
}

/// Arguments of [`CorrectFluxes`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CorrectFluxArgs {
    /// Mesh.
    pub m: Mesh,
    /// Face coefficients.
    pub cf: Raw<f64>,
    /// Predicted mass flux.
    pub mass_flux: Raw<f64>,
    /// Pressure correction.
    pub pc: Raw<f64>,
    /// Output.
    pub out: Raw<f64>,
}

/// Corrected face flux ([`k::correct_flux`]).
pub struct CorrectFluxes;
impl Entry for CorrectFluxes {
    type Args = CorrectFluxArgs;
    const NAME: &'static str = "correct_fluxes";
    #[inline(always)]
    unsafe fn run(f: usize, a: &CorrectFluxArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(f) =
                k::correct_flux(f, &a.m.topo(), a.cf.get(), a.mass_flux.get(), a.pc.get())
        }
    }
}

/// Arguments of [`CorrectVelocity`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CorrectVelocityArgs {
    /// D^C.
    pub dc: Raw<f64>,
    /// Gradient of the pressure correction.
    pub grad: Raw3,
    /// Velocity, updated in place.
    pub u: Raw3,
}

/// u_i −= D^C ∇p'_i of cell `c`.
pub struct CorrectVelocity;
impl Entry for CorrectVelocity {
    type Args = CorrectVelocityArgs;
    const NAME: &'static str = "correct_velocity";
    #[inline(always)]
    unsafe fn run(c: usize, a: &CorrectVelocityArgs) {
        // SAFETY: guaranteed by the caller; index c only.
        unsafe {
            let d = a.dc.read(c);
            *a.u.x.out().add(c) = a.u.x.read(c) - d * a.grad.x.read(c);
            *a.u.y.out().add(c) = a.u.y.read(c) - d * a.grad.y.read(c);
            *a.u.z.out().add(c) = a.u.z.read(c) - d * a.grad.z.read(c);
        }
    }
}

/// Arguments of [`NeighbourCorrection`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct NeighbourArgs {
    /// Mesh.
    pub m: Mesh,
    /// Matrix values.
    pub val: Raw<f64>,
    /// Cell values.
    pub x: Raw<f64>,
    /// Diagonal.
    pub diag: Raw<f64>,
    /// Output.
    pub out: Raw<f64>,
    /// 1 after a SIMPLEC-type corrector (subtract Σ_N val_PN x_P), 0 after
    /// Issa's.
    pub own: f64,
}

/// −Σ_N val_PN (x_N − own x_P) / diag of cell `c`: the PISO neighbour
/// correction H(x)/a_P after Issa's corrector (`own` = 0), or
/// Σ_N |a_N| (x_N − x_P)/a_P after a corrector with D^C = V/(a_P − Σ|a_N|)
/// (`own` = 1).
pub struct NeighbourCorrection;
impl Entry for NeighbourCorrection {
    type Args = NeighbourArgs;
    const NAME: &'static str = "neighbour_correction";
    #[inline(always)]
    unsafe fn run(c: usize, a: &NeighbourArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) = -k::neighbour_difference(
                c,
                &a.m.topo(),
                &a.m.layout(),
                a.val.get(),
                a.x.get(),
                a.own,
            ) / a.diag.read(c)
        }
    }
}

/// Slot `k` of Aᵀ in the storage of A: `out[k] = x[transpose[k]]`, for
/// every stored slot (D59).
pub struct Transpose;
impl Entry for Transpose {
    type Args = UnaryArgs;
    const NAME: &'static str = "transpose";
    #[inline(always)]
    unsafe fn run(k: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(k) = adjoint::transposed_value(k, a.m.transpose.get(), a.x.get())
        }
    }
}

/// Arguments of [`MatrixProduct`] and [`TransposedProduct`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ProductArgs {
    /// Mesh.
    pub m: Mesh,
    /// Matrix values.
    pub val: Raw<f64>,
    /// Cell values.
    pub x: Raw<f64>,
    /// Output.
    pub out: Raw<f64>,
}

/// Row `c` of A x.
pub struct MatrixProduct;
impl Entry for MatrixProduct {
    type Args = ProductArgs;
    const NAME: &'static str = "matrix_product";
    #[inline(always)]
    unsafe fn run(c: usize, a: &ProductArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) =
                adjoint::row_product(c, &a.m.topo(), &a.m.layout(), a.val.get(), a.x.get())
        }
    }
}

/// Row `c` of Aᵀ x, without storing Aᵀ (D59).
pub struct TransposedProduct;
impl Entry for TransposedProduct {
    type Args = ProductArgs;
    const NAME: &'static str = "transposed_product";
    #[inline(always)]
    unsafe fn run(c: usize, a: &ProductArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) = adjoint::transposed_row_product(
                c,
                &a.m.topo(),
                &a.m.layout(),
                a.m.transpose.get(),
                a.val.get(),
                a.x.get(),
            )
        }
    }
}

/// Arguments of [`DeltaFlux`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct DeltaFluxArgs {
    /// Mesh.
    pub m: Mesh,
    /// Velocity increment.
    pub delta: Raw3,
    /// Output per face.
    pub out: Raw<f64>,
}

/// Mass flux of a velocity increment ([`k::delta_flux`]).
pub struct DeltaFlux;
impl Entry for DeltaFlux {
    type Args = DeltaFluxArgs;
    const NAME: &'static str = "delta_flux";
    #[inline(always)]
    unsafe fn run(f: usize, a: &DeltaFluxArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(f) = k::delta_flux(
                f,
                &a.m.topo(),
                &a.m.geo(),
                a.m.flux_kind.get(),
                a.m.rho_face.get(),
                &a.delta.v(),
                a.m.closed.get(),
            )
        }
    }
}

/// Arguments of [`ScalarFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ScalarFaceArgs {
    /// Mesh.
    pub m: Mesh,
    /// Boundary coefficient a of the scalar per boundary face.
    pub bc_a: Raw<f64>,
    /// Boundary constant b.
    pub bc_b: Raw<f64>,
    /// Jump per periodic face (empty: plain periodic).
    pub jump: Raw<f64>,
    /// Convecting face mass flux.
    pub mass_flux: Raw<f64>,
    /// ρΓ per face.
    pub gamma: Raw<f64>,
    /// Cell values.
    pub phi: Raw<f64>,
    /// Cell gradient.
    pub grad: Raw3,
    /// Limiter per cell.
    pub psi: Raw<f64>,
    /// 1 linear upwind, 0 upwind.
    pub blend: f64,
    /// Fraction of the bounded central scheme.
    pub central: f64,
    /// β of its bounding.
    pub beta: f64,
    /// 1 with the non-orthogonal correction.
    pub nonorth: f64,
    /// Limit of the non-orthogonal correction (< 0: none).
    pub nonorth_limit: f64,
    /// 1: linear-upwind face values between the two cell values.
    pub bound: f64,
    /// Output c_P.
    pub cp: Raw<f64>,
    /// Output c_N.
    pub cn: Raw<f64>,
    /// Output b_f.
    pub bf: Raw<f64>,
}

/// Face coefficients of a scalar ([`fv::face_coefficients`]).
pub struct ScalarFaces;
impl Entry for ScalarFaces {
    type Args = ScalarFaceArgs;
    const NAME: &'static str = "scalar_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &ScalarFaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = fv::FaceInputs {
                topo: a.m.topo(),
                bc: Boundary {
                    a: a.bc_a.get(),
                    b: a.bc_b.get(),
                    jump: a.jump.get(),
                },
                mass_flux: a.mass_flux.get(),
                gamma: a.gamma.get(),
                dgeo: a.m.dgeo.get(),
                k: a.m.k.v(),
                weight: a.m.weight.get(),
                face_centroid: a.m.face_centroid.v(),
                cell_centroid: a.m.cell_centroid.v(),
                shift: a.m.shift.v(),
                phi: a.phi.get(),
                grad: a.grad.v(),
                psi: a.psi.get(),
                blend: a.blend,
                central: a.central,
                beta: a.beta,
                nonorth: a.nonorth,
                nonorth_limit: a.nonorth_limit,
                bound: a.bound,
            };
            let (cp, cn, b) = fv::face_coefficients(f, &inp);
            *a.cp.out().add(f) = cp;
            *a.cn.out().add(f) = cn;
            *a.bf.out().add(f) = b;
        }
    }
}

/// Arguments of [`ScalarRows`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ScalarRowArgs {
    /// Mesh.
    pub m: Mesh,
    /// Face coefficients.
    pub cp: Raw<f64>,
    /// See `cp`.
    pub cn: Raw<f64>,
    /// Deferred parts.
    pub bf: Raw<f64>,
    /// Convecting face mass flux (bounded form).
    pub mass_flux: Raw<f64>,
    /// Current cell values.
    pub phi: Raw<f64>,
    /// S_u per cell (empty: none).
    pub su: Raw<f64>,
    /// S_p per cell (empty: none).
    pub sp: Raw<f64>,
    /// α.
    pub alpha: f64,
    /// 1 in a time step.
    pub transient: u64,
    /// 1/Δt.
    pub inv_dt: f64,
    /// a₀, a₁, a₂.
    pub a: [f64; 3],
    /// φⁿ.
    pub old: Raw<f64>,
    /// φⁿ⁻¹.
    pub old2: Raw<f64>,
    /// Lower bound of the bounded BDF2.
    pub lo: f64,
    /// Upper bound.
    pub hi: f64,
    /// 1 in the cells with a fixed value (empty: none).
    pub fix_mask: Raw<f64>,
    /// The fixed values.
    pub fix_val: Raw<f64>,
    /// Pseudo-time coefficient ρ V/Δτ per cell (empty: none).
    pub pseudo: Raw<f64>,
    /// The heat capacity ρ c_p per cell of the energy equation (stage
    /// 7a1), in place of the density of the mesh in the time and source
    /// terms (empty: the density).
    pub capacity: Raw<f64>,
    /// 1: a positive variable (the deferred corrections split by sign).
    pub positive: u32,
    /// Output: matrix values.
    pub val: Raw<f64>,
    /// Output: right-hand side.
    pub rhs: Raw<f64>,
    /// Output: relaxed diagonal.
    pub diag: Raw<f64>,
    /// Output: 1 where the bounded BDF2 fell back to first order.
    pub order: Raw<f64>,
}

/// Row of a scalar ([`crate::scalar::scalar_row`]).
pub struct ScalarRows;
impl Entry for ScalarRows {
    type Args = ScalarRowArgs;
    const NAME: &'static str = "scalar_rows";
    #[inline(always)]
    unsafe fn run(c: usize, a: &ScalarRowArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = crate::scalar::ScalarRowInputs {
                topo: a.m.topo(),
                cp: a.cp.get(),
                cn: a.cn.get(),
                bf: a.bf.get(),
                mass_flux: a.mass_flux.get(),
                volume: a.m.volume.get(),
                phi: a.phi.get(),
                rho: if a.capacity.len > 0 {
                    a.capacity.get()
                } else {
                    a.m.rho.get()
                },
                su: a.su.get(),
                sp: a.sp.get(),
                alpha: a.alpha,
                layout: a.m.layout(),
                transient: a.transient != 0,
                inv_dt: a.inv_dt,
                a: a.a,
                old: a.old.get(),
                old2: a.old2.get(),
                lo: a.lo,
                hi: a.hi,
                fix_mask: a.fix_mask.get(),
                fix_val: a.fix_val.get(),
                positive: a.positive != 0,
                pseudo: a.pseudo.get(),
            };
            let r = crate::scalar::scalar_row(c, &inp, a.val.out());
            *a.rhs.out().add(c) = r.rhs;
            *a.diag.out().add(c) = r.diag;
            *a.order.out().add(c) = r.first_order;
        }
    }
}

/// Arguments of [`ScalarScale`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ScalarScaleArgs {
    /// Cell values.
    pub phi: Raw<f64>,
    /// Right-hand side.
    pub rhs: Raw<f64>,
    /// Relaxed diagonal.
    pub diag: Raw<f64>,
    /// α.
    pub alpha: f64,
    /// Pseudo-time coefficient ρ V/Δτ per cell (empty: none).
    pub pseudo: Raw<f64>,
    /// Output a φ.
    pub v: Raw<f64>,
    /// Output b − (a/α − a) φ.
    pub w: Raw<f64>,
}

/// Parts of the residual scale of a scalar
/// ([`crate::scalar::residual_parts`]).
pub struct ScalarScale;
impl Entry for ScalarScale {
    type Args = ScalarScaleArgs;
    const NAME: &'static str = "scalar_scale";
    #[inline(always)]
    unsafe fn run(c: usize, a: &ScalarScaleArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let ps = a.pseudo.get();
            let (v, w) = crate::scalar::residual_parts(
                ld(a.phi.get(), c),
                ld(a.rhs.get(), c),
                ld(a.diag.get(), c),
                a.alpha,
                if ps.is_empty() { 0.0 } else { ld(ps, c) },
            );
            *a.v.out().add(c) = v;
            *a.w.out().add(c) = w;
        }
    }
}

/// Arguments of [`SstCells`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SstCellArgs {
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// k.
    pub k: Raw<f64>,
    /// ω.
    pub w: Raw<f64>,
    /// ∇k.
    pub grad_k: Raw3,
    /// ∇ω.
    pub grad_w: Raw3,
    /// Wall distance.
    pub d: Raw<f64>,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids), or [`Raw::EMPTY`]: `nu` in
    /// every cell.
    pub nu_cell: Raw<f64>,
    /// Constants.
    pub c: crate::turb::sst::SstConstants,
    /// Options.
    pub o: crate::turb::sst::SstOptions,
    /// Additional explicit sources of k and ω per cell (MMS, D104);
    /// empty: none.
    pub add_k: Raw<f64>,
    /// See `add_k`.
    pub add_w: Raw<f64>,
    /// Weight m of the wall production per cell (the automatic wall
    /// treatment, 0 off the near-wall cells); empty: none.
    pub wall_mask: Raw<f64>,
    /// The weighted wall production per cell, added to (1 − m) P̃_k.
    pub wall_pk: Raw<f64>,
    /// f_r1 of the curvature correction per cell; empty: 1.
    pub fr1: Raw<f64>,
    /// Output ν_t.
    pub nu_t: Raw<f64>,
    /// Output F₁.
    pub f1: Raw<f64>,
    /// Output P̃_k.
    pub pk: Raw<f64>,
    /// Output S_u of k (empty: ν_t only).
    pub su_k: Raw<f64>,
    /// Output S_p of k.
    pub sp_k: Raw<f64>,
    /// Output S_u of ω.
    pub su_w: Raw<f64>,
    /// Output S_p of ω.
    pub sp_w: Raw<f64>,
    /// Output σ_k ν_t.
    pub dk: Raw<f64>,
    /// Output σ_ω ν_t.
    pub dw: Raw<f64>,
    /// Output 1 where the cap of ν_t/ν acted.
    pub capped: Raw<f64>,
    /// Hybrid RANS-LES (step 37, LES3): [`crate::turb::hybrid::OFF`],
    /// `DDES` or `IDDES`.
    pub hyb_mode: u32,
    /// Δ of DDES per cell (empty without a hybrid model).
    pub hyb_delta: Raw<f64>,
    /// The largest extent h_max per cell (IDDES).
    pub hyb_hmax: Raw<f64>,
    /// The smallest extent per cell (IDDES).
    pub hyb_hmin: Raw<f64>,
    /// Output: the LES-mode indicator per cell (empty: not written).
    pub hyb_les: Raw<f64>,
}

/// The k-ω SST model per cell ([`crate::turb::sst::sst_cell`]).
pub struct SstCells;
impl Entry for SstCells {
    type Args = SstCellArgs;
    const NAME: &'static str = "sst_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &SstCellArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let gu = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let inp = crate::turb::sst::SstCellInputs {
                k: ld(a.k.get(), c),
                w: ld(a.w.get(), c),
                grad_k: a.grad_k.v().at(c),
                grad_w: a.grad_w.v().at(c),
                grad_u: gu,
                d: ld(a.d.get(), c),
                nu: if a.nu_cell.len > 0 {
                    ld(a.nu_cell.get(), c)
                } else {
                    a.nu
                },
                fr1: if a.fr1.len > 0 {
                    ld(a.fr1.get(), c)
                } else {
                    1.0
                },
            };
            let r = crate::turb::sst::sst_cell(&inp, &a.c, &a.o);
            // hybrid RANS-LES: the destruction of k with l_hyb (LES3)
            let fac = if a.hyb_mode != 0 && a.hyb_delta.len > 0 {
                let hi = crate::turb::hybrid::HybridInputs {
                    k: inp.k,
                    w: inp.w,
                    f1: r.f1,
                    nu_t: r.nu_t,
                    nu: inp.nu,
                    d: inp.d,
                    grad_u: inp.grad_u,
                    delta: ld(a.hyb_delta.get(), c),
                    h_max: if a.hyb_hmax.len > 0 {
                        ld(a.hyb_hmax.get(), c)
                    } else {
                        ld(a.hyb_delta.get(), c)
                    },
                    h_min: if a.hyb_hmin.len > 0 {
                        ld(a.hyb_hmin.get(), c)
                    } else {
                        ld(a.hyb_delta.get(), c)
                    },
                };
                let (fac, les, _) =
                    crate::turb::hybrid::destruction(a.hyb_mode, a.c.beta_star, &hi);
                if a.hyb_les.len > 0 {
                    *a.hyb_les.out().add(c) = les;
                }
                fac
            } else {
                1.0
            };
            *a.nu_t.out().add(c) = r.nu_t;
            *a.f1.out().add(c) = r.f1;
            *a.pk.out().add(c) = r.pk;
            *a.dk.out().add(c) = r.dk;
            *a.dw.out().add(c) = r.dw;
            *a.capped.out().add(c) = r.capped;
            if a.su_k.len > 0 {
                let (ak, aw) = if a.add_k.len > 0 {
                    (ld(a.add_k.get(), c), ld(a.add_w.get(), c))
                } else {
                    (0.0, 0.0)
                };
                // an added source splits like the others: its positive
                // part explicit, its negative part implicit
                let (k, w) = (inp.k, inp.w);
                // near-wall cells of the automatic treatment: the
                // production (1 − m) P̃_k + m u_τ³/(κ y_P) (the weighted
                // wall part comes from [`WallCells`])
                let su_k = if a.wall_mask.len > 0 {
                    let m = ld(a.wall_mask.get(), c);
                    r.su_k - m * r.pk + ld(a.wall_pk.get(), c)
                } else {
                    r.su_k
                };
                *a.su_k.out().add(c) = su_k + ak.max(0.0);
                *a.sp_k.out().add(c) = r.sp_k * fac + ak.min(0.0) / k.max(1e-300);
                *a.su_w.out().add(c) = r.su_w + aw.max(0.0);
                *a.sp_w.out().add(c) = r.sp_w + aw.min(0.0) / w.max(1e-300);
            }
        }
    }
}

/// Arguments of [`StrainCells`], [`ConvectiveDerivative`] and
/// [`CurvatureCells`] (the curvature correction of SST, D170).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CurvatureArgs {
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// [`StrainCells`]: the component of S_ij (0 … 5: xx, yy, zz, xy, yz,
    /// zx).
    pub comp: u32,
    /// [`ConvectiveDerivative`]: the convecting cell velocity.
    pub u: Raw3,
    /// The frame velocity per cell, subtracted from `u` (empty: 0).
    pub v_frame: Raw3,
    /// The gradient of the component.
    pub grad: Raw3,
    /// The component now and at the last time level (`s_old` empty: no
    /// time part).
    pub s: Raw<f64>,
    /// See `s`.
    pub s_old: Raw<f64>,
    /// 1/Δt of the time part.
    pub inv_dt: f64,
    /// [`CurvatureCells`]: DS_ij/Dt (order of `comp`).
    pub dsdt: [Raw<f64>; 6],
    /// ω.
    pub w: Raw<f64>,
    /// Ω^rot per cell (empty: `rot`).
    pub omega_rot: Raw3,
    /// Ω^rot of every cell when `omega_rot` is empty.
    pub rot: [f64; 3],
    /// The rotation of the frame of a relative velocity (spin).
    pub spin: [f64; 3],
    /// Constants (c_r1 … c_r3).
    pub c: crate::turb::sst::SstConstants,
    /// Width of the smooth limits (0: hard).
    pub smooth: f64,
    /// Output: S_comp, the derivative, or f_r1.
    pub out: Raw<f64>,
}

/// out = S_comp of the velocity gradient.
pub struct StrainCells;
impl Entry for StrainCells {
    type Args = CurvatureArgs;
    const NAME: &'static str = "strain_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &CurvatureArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let gu = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let (i, j) = match a.comp {
                0 => (0, 0),
                1 => (1, 1),
                2 => (2, 2),
                3 => (0, 1),
                4 => (1, 2),
                _ => (2, 0),
            };
            *a.out.out().add(c) = 0.5 * (gu[i][j] + gu[j][i]);
        }
    }
}

/// out = (u − v_frame)·grad + (s − s_old)/Δt: the material derivative of
/// one component of S_ij (BDF1 time part).
pub struct ConvectiveDerivative;
impl Entry for ConvectiveDerivative {
    type Args = CurvatureArgs;
    const NAME: &'static str = "convective_derivative";
    #[inline(always)]
    unsafe fn run(c: usize, a: &CurvatureArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let mut u = [a.u.x.read(c), a.u.y.read(c), a.u.z.read(c)];
            if a.v_frame.x.len > 0 {
                u[0] -= a.v_frame.x.read(c);
                u[1] -= a.v_frame.y.read(c);
                u[2] -= a.v_frame.z.read(c);
            }
            let mut d = u[0] * a.grad.x.read(c) + u[1] * a.grad.y.read(c) + u[2] * a.grad.z.read(c);
            if a.s_old.len > 0 {
                d += (a.s.read(c) - a.s_old.read(c)) * a.inv_dt;
            }
            *a.out.out().add(c) = d;
        }
    }
}

/// out = f_r1 ([`crate::turb::sst::rotation_function`]).
pub struct CurvatureCells;
impl Entry for CurvatureCells {
    type Args = CurvatureArgs;
    const NAME: &'static str = "curvature_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &CurvatureArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let gu = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let ds = [
                a.dsdt[0].read(c),
                a.dsdt[1].read(c),
                a.dsdt[2].read(c),
                a.dsdt[3].read(c),
                a.dsdt[4].read(c),
                a.dsdt[5].read(c),
            ];
            let rot = if a.omega_rot.x.len > 0 {
                [
                    a.omega_rot.x.read(c),
                    a.omega_rot.y.read(c),
                    a.omega_rot.z.read(c),
                ]
            } else {
                a.rot
            };
            *a.out.out().add(c) = crate::turb::sst::rotation_function(
                &gu,
                &ds,
                rot,
                a.spin,
                a.w.read(c),
                &a.c,
                a.smooth,
            );
        }
    }
}

/// Arguments of [`QcrCells`] and [`ExplicitStressFaces`] (the quadratic
/// constitutive relation of SST, D170).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct QcrArgs {
    /// Mesh ([`ExplicitStressFaces`]).
    pub m: Mesh,
    /// Velocity gradient ([`QcrCells`]).
    pub grad_u: RawGrad,
    /// ν_t per cell.
    pub nu_t: Raw<f64>,
    /// Constants (c_cr1, c_cr2).
    pub c: crate::turb::sst::SstConstants,
    /// [`crate::turb::sst::QCR_2000`] or [`crate::turb::sst::QCR_2013`].
    pub mode: u32,
    /// The cell stress (xx, yy, zz, xy, yz, zx): output of [`QcrCells`],
    /// input of [`ExplicitStressFaces`].
    pub tau: [Raw<f64>; 6],
    /// [`ExplicitStressFaces`]: b_f, updated in place.
    pub bf: Raw3,
    /// [`ExplicitStressFaces`]: the cell gradients of the six stress
    /// components for the skewness correction of the face stress (D236);
    /// empty: the plain interpolation.
    pub gtau: [Raw3; 6],
}

/// tau = the non-linear stress of a cell ([`crate::turb::sst::qcr_stress`]).
pub struct QcrCells;
impl Entry for QcrCells {
    type Args = QcrArgs;
    const NAME: &'static str = "qcr_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &QcrArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let gu = [g.x.at(c), g.y.at(c), g.z.at(c)];
            let t = crate::turb::sst::qcr_stress(
                &gu,
                ld(a.m.rho.get(), c) * a.nu_t.read(c),
                &a.c,
                a.mode,
            );
            let mut i = 0;
            while i < 6 {
                *a.tau[i].out().add(c) = t[i];
                i += 1;
            }
        }
    }
}

/// b_f −= τ_f·S with τ_f = w τ_P + (1 − w) τ_N on the interior faces and
/// τ_P on the boundary faces: the divergence of an explicit cell stress
/// in the momentum equations (b_f is subtracted from the owner row).
///
/// With the stress gradients `gtau` (D236) the face stress is corrected
/// for skewness as the face velocity of the mass flux:
/// τ_f = w τ_P + (1 − w) τ_N + ∇τ̄_f·(x_f − x_w), ∇τ̄_f = w ∇τ_P +
/// (1 − w) ∇τ_N, x_w = w x_P + (1 − w) x_N, and on a boundary face
/// τ_f = τ_P + ∇τ_P·(x_f − x_P); the face stress is then second order
/// where the cell stress is (exact for a linear stress).
pub struct ExplicitStressFaces;
impl Entry for ExplicitStressFaces {
    type Args = QcrArgs;
    const NAME: &'static str = "explicit_stress_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &QcrArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let o = a.m.owner.read(f) as usize;
            let mut t = [0.0; 6];
            let mut i = 0;
            while i < 6 {
                t[i] = a.tau[i].read(o);
                i += 1;
            }
            let skew = a.gtau[0].x.len > 0;
            let xf = [
                a.m.face_centroid.x.read(f),
                a.m.face_centroid.y.read(f),
                a.m.face_centroid.z.read(f),
            ];
            let xp = [
                a.m.cell_centroid.x.read(o),
                a.m.cell_centroid.y.read(o),
                a.m.cell_centroid.z.read(o),
            ];
            if f < a.m.n_interior as usize {
                let n = a.m.neighbour.read(f) as usize;
                let w = a.m.weight.read(f);
                let mut i = 0;
                while i < 6 {
                    t[i] = w * t[i] + (1.0 - w) * a.tau[i].read(n);
                    i += 1;
                }
                if skew {
                    let g = a.m.geo();
                    let xn = crate::fv::neighbour_centroid(
                        f,
                        n,
                        &a.m.topo(),
                        &g.cell_centroid,
                        &g.shift,
                    );
                    let r = [
                        xf[0] - (w * xp[0] + (1.0 - w) * xn[0]),
                        xf[1] - (w * xp[1] + (1.0 - w) * xn[1]),
                        xf[2] - (w * xp[2] + (1.0 - w) * xn[2]),
                    ];
                    let mut i = 0;
                    while i < 6 {
                        let gt = a.gtau[i];
                        let gx = w * gt.x.read(o) + (1.0 - w) * gt.x.read(n);
                        let gy = w * gt.y.read(o) + (1.0 - w) * gt.y.read(n);
                        let gz = w * gt.z.read(o) + (1.0 - w) * gt.z.read(n);
                        t[i] += gx * r[0] + gy * r[1] + gz * r[2];
                        i += 1;
                    }
                }
            } else if skew {
                let r = [xf[0] - xp[0], xf[1] - xp[1], xf[2] - xp[2]];
                let mut i = 0;
                while i < 6 {
                    let gt = a.gtau[i];
                    t[i] += gt.x.read(o) * r[0] + gt.y.read(o) * r[1] + gt.z.read(o) * r[2];
                    i += 1;
                }
            }
            let s = [a.m.area.x.read(f), a.m.area.y.read(f), a.m.area.z.read(f)];
            // xx, yy, zz, xy, yz, zx
            let fx = t[0] * s[0] + t[3] * s[1] + t[5] * s[2];
            let fy = t[3] * s[0] + t[1] * s[1] + t[4] * s[2];
            let fz = t[5] * s[0] + t[4] * s[1] + t[2] * s[2];
            *a.bf.x.out().add(f) -= fx;
            *a.bf.y.out().add(f) -= fy;
            *a.bf.z.out().add(f) -= fz;
        }
    }
}

/// Arguments of [`QuadraticGradient`] (D236).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct QuadGradArgs {
    /// The treated cells.
    pub cells: Raw<u32>,
    /// Start of the stencil of each treated cell (one more entry).
    pub ptr: Raw<u32>,
    /// Stencil points: a cell, or `n_cells` + a boundary face index.
    pub idx: Raw<u32>,
    /// Gradient weights per stencil point.
    pub w: Raw3,
    /// Number of cells.
    pub n_cells: u64,
    /// Components of the gradient the fit gives (2: x and y; the others
    /// keep the face-neighbour gradient).
    pub dims: u64,
    /// Cell velocity.
    pub u: Raw3,
    /// Boundary face velocity.
    pub ub: Raw3,
    /// The velocity gradient, overwritten at the treated cells.
    pub out: RawGrad,
}

/// The quadratic least-squares velocity gradient of one treated cell
/// (`foehncraft_fv::exactness::QuadraticGradient`): g = Σ_k w_k (u_k − u_c)
/// per component, written over the face-neighbour gradient.
pub struct QuadraticGradient;
impl Entry for QuadraticGradient {
    type Args = QuadGradArgs;
    const NAME: &'static str = "quadratic_gradient";
    #[inline(always)]
    unsafe fn run(t: usize, a: &QuadGradArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let c = a.cells.read(t) as usize;
            let lo = a.ptr.read(t) as usize;
            let hi = a.ptr.read(t + 1) as usize;
            let nc = a.n_cells as usize;
            let uc = [a.u.x.read(c), a.u.y.read(c), a.u.z.read(c)];
            let mut g = [[0.0f64; 3]; 3];
            let mut k = lo;
            while k < hi {
                let i = a.idx.read(k) as usize;
                let v = if i < nc {
                    [a.u.x.read(i), a.u.y.read(i), a.u.z.read(i)]
                } else {
                    let b = i - nc;
                    [a.ub.x.read(b), a.ub.y.read(b), a.ub.z.read(b)]
                };
                let w = [a.w.x.read(k), a.w.y.read(k), a.w.z.read(k)];
                let mut comp = 0;
                while comp < 3 {
                    let d = v[comp] - uc[comp];
                    g[comp][0] += w[0] * d;
                    g[comp][1] += w[1] * d;
                    g[comp][2] += w[2] * d;
                    comp += 1;
                }
                k += 1;
            }
            let mut comp = 0;
            while comp < 3 {
                let o = a.out.g[comp];
                *o.x.out().add(c) = g[comp][0];
                if a.dims > 1 {
                    *o.y.out().add(c) = g[comp][1];
                }
                if a.dims > 2 {
                    *o.z.out().add(c) = g[comp][2];
                }
                comp += 1;
            }
        }
    }
}

/// Arguments of [`KepsCells`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct KepsCellArgs {
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// k.
    pub k: Raw<f64>,
    /// ε.
    pub e: Raw<f64>,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids), or [`Raw::EMPTY`]: `nu` in
    /// every cell.
    pub nu_cell: Raw<f64>,
    /// Constants.
    pub c: crate::turb::keps::KepsConstants,
    /// Options.
    pub o: crate::turb::keps::KepsOptions,
    /// Additional explicit sources of k and ε per cell (MMS, D104);
    /// empty: none.
    pub add_k: Raw<f64>,
    /// See `add_k`.
    pub add_e: Raw<f64>,
    /// Weight m_p of the wall production per cell (0 off the near-wall
    /// cells); empty: none.
    pub wall_mask: Raw<f64>,
    /// The weighted wall production per cell, added to (1 − m_p) P_k.
    pub wall_pk: Raw<f64>,
    /// Output ν_t.
    pub nu_t: Raw<f64>,
    /// Output C_μ.
    pub c_mu: Raw<f64>,
    /// Output P_k.
    pub pk: Raw<f64>,
    /// Output S_u of k (empty: ν_t only).
    pub su_k: Raw<f64>,
    /// Output S_p of k.
    pub sp_k: Raw<f64>,
    /// Output S_u of ε.
    pub su_e: Raw<f64>,
    /// Output S_p of ε.
    pub sp_e: Raw<f64>,
    /// Output ν_t/σ_k.
    pub dk: Raw<f64>,
    /// Output ν_t/σ_ε.
    pub de: Raw<f64>,
    /// Output 1 where the cap of ν_t/ν acted.
    pub capped: Raw<f64>,
}

/// The standard or realizable k-ε model per cell
/// ([`crate::turb::keps::keps_cell`]).
pub struct KepsCells;
impl Entry for KepsCells {
    type Args = KepsCellArgs;
    const NAME: &'static str = "keps_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &KepsCellArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let inp = crate::turb::keps::KepsCellInputs {
                k: ld(a.k.get(), c),
                e: ld(a.e.get(), c),
                grad_u: [g.x.at(c), g.y.at(c), g.z.at(c)],
                nu: if a.nu_cell.len > 0 {
                    ld(a.nu_cell.get(), c)
                } else {
                    a.nu
                },
            };
            let r = crate::turb::keps::keps_cell(&inp, &a.c, &a.o);
            *a.nu_t.out().add(c) = r.nu_t;
            *a.c_mu.out().add(c) = r.c_mu;
            *a.pk.out().add(c) = r.pk;
            *a.dk.out().add(c) = r.dk;
            *a.de.out().add(c) = r.de;
            *a.capped.out().add(c) = r.capped;
            if a.su_k.len > 0 {
                let (ak, ae) = if a.add_k.len > 0 {
                    (ld(a.add_k.get(), c), ld(a.add_e.get(), c))
                } else {
                    (0.0, 0.0)
                };
                let (k, e) = (inp.k, inp.e);
                // near-wall cells: (1 − m_p) P_k + the wall production
                let su_k = if a.wall_mask.len > 0 {
                    let m = ld(a.wall_mask.get(), c);
                    r.su_k - m * r.pk + ld(a.wall_pk.get(), c)
                } else {
                    r.su_k
                };
                *a.su_k.out().add(c) = su_k + ak.max(0.0);
                *a.sp_k.out().add(c) = r.sp_k + ak.min(0.0) / k.max(1e-300);
                *a.su_e.out().add(c) = r.su_e + ae.max(0.0);
                *a.sp_e.out().add(c) = r.sp_e + ae.min(0.0) / e.max(1e-300);
            }
        }
    }
}

/// Arguments of [`ZetaFCells`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ZetaFCellArgs {
    /// Velocity gradient.
    pub grad_u: RawGrad,
    /// k.
    pub k: Raw<f64>,
    /// ε.
    pub e: Raw<f64>,
    /// ζ.
    pub zeta: Raw<f64>,
    /// f.
    pub f: Raw<f64>,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids), or [`Raw::EMPTY`]: `nu` in
    /// every cell.
    pub nu_cell: Raw<f64>,
    /// Constants.
    pub c: crate::turb::zeta_f::ZetaFConstants,
    /// Options.
    pub o: crate::turb::zeta_f::ZetaFOptions,
    /// Additional explicit sources of k, ε and ζ per cell (MMS, D104);
    /// empty: none.
    pub add_k: Raw<f64>,
    /// See `add_k`.
    pub add_e: Raw<f64>,
    /// See `add_k`.
    pub add_z: Raw<f64>,
    /// Added to the right-hand side of the f (α) equation (with `add_k`).
    pub add_f: Raw<f64>,
    /// Weight m_p of the wall production per cell (0 off the near-wall
    /// cells); empty: none.
    pub wall_mask: Raw<f64>,
    /// The weighted wall production per cell, added to (1 − m_p) P_k.
    pub wall_pk: Raw<f64>,
    /// Output ν_t.
    pub nu_t: Raw<f64>,
    /// Output T.
    pub t: Raw<f64>,
    /// Output L².
    pub l2: Raw<f64>,
    /// Output P_k.
    pub pk: Raw<f64>,
    /// Output S_u of k (empty: ν_t, T, L², P_k only).
    pub su_k: Raw<f64>,
    /// Output S_p of k.
    pub sp_k: Raw<f64>,
    /// Output S_u of ε.
    pub su_e: Raw<f64>,
    /// Output S_p of ε.
    pub sp_e: Raw<f64>,
    /// Output S_u of ζ.
    pub su_z: Raw<f64>,
    /// Output S_p of ζ.
    pub sp_z: Raw<f64>,
    /// Output: the right-hand side of the f equation.
    pub rhs_f: Raw<f64>,
    /// Output: S_p of the f (α) equation.
    pub sp_f: Raw<f64>,
    /// Output ν_t/σ_k.
    pub dk: Raw<f64>,
    /// Output ν_t/σ_ε.
    pub de: Raw<f64>,
    /// Output ν_t/σ_ζ.
    pub dz: Raw<f64>,
    /// Output 1 where the cap of ν_t/ν acted.
    pub capped: Raw<f64>,
    /// ∇k per cell (the elliptic-blending model; empty otherwise).
    pub grad_k: Raw3,
    /// ∇φ per cell (with `grad_k`).
    pub grad_z: Raw3,
    /// Σ_ijk (∂²U_i/∂x_j∂x_k)² per cell (with `grad_k`).
    pub g2: Raw<f64>,
    /// ∇·(ν_t/σ_k ∇k) per cell (with `grad_k`).
    pub dkt: Raw<f64>,
    /// The wall distance per cell.
    pub dist: Raw<f64>,
}

/// The k-ε-ζ-f model per cell ([`crate::turb::zeta_f::zeta_f_cell`]).
pub struct ZetaFCells;
impl Entry for ZetaFCells {
    type Args = ZetaFCellArgs;
    const NAME: &'static str = "zeta_f_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &ZetaFCellArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_u.v();
            let (wm, wp) = if a.wall_mask.len > 0 {
                (ld(a.wall_mask.get(), c), ld(a.wall_pk.get(), c))
            } else {
                (0.0, 0.0)
            };
            let inp = crate::turb::zeta_f::ZetaFCellInputs {
                k: ld(a.k.get(), c),
                e: ld(a.e.get(), c),
                zeta: ld(a.zeta.get(), c),
                f: ld(a.f.get(), c),
                grad_u: [g.x.at(c), g.y.at(c), g.z.at(c)],
                nu: if a.nu_cell.len > 0 {
                    ld(a.nu_cell.get(), c)
                } else {
                    a.nu
                },
                wall_m: wm,
                wall_pk: wp,
                grad_k: if a.grad_k.x.len > 0 {
                    a.grad_k.v().at(c)
                } else {
                    [0.0; 3]
                },
                grad_z: if a.grad_z.x.len > 0 {
                    a.grad_z.v().at(c)
                } else {
                    [0.0; 3]
                },
                g2: if a.g2.len > 0 { ld(a.g2.get(), c) } else { 0.0 },
                dkt: if a.dkt.len > 0 {
                    ld(a.dkt.get(), c)
                } else {
                    0.0
                },
                d: if a.dist.len > 0 {
                    ld(a.dist.get(), c)
                } else {
                    1e10
                },
            };
            let r = crate::turb::zeta_f::zeta_f_cell(&inp, &a.c, &a.o);
            *a.nu_t.out().add(c) = r.nu_t;
            *a.t.out().add(c) = r.t;
            *a.l2.out().add(c) = r.l2;
            *a.pk.out().add(c) = r.pk;
            *a.dk.out().add(c) = r.dk;
            *a.de.out().add(c) = r.de;
            *a.dz.out().add(c) = r.dz;
            *a.capped.out().add(c) = r.capped;
            if a.su_k.len > 0 {
                let (ak, ae, az, af) = if a.add_k.len > 0 {
                    (
                        ld(a.add_k.get(), c),
                        ld(a.add_e.get(), c),
                        ld(a.add_z.get(), c),
                        ld(a.add_f.get(), c),
                    )
                } else {
                    (0.0, 0.0, 0.0, 0.0)
                };
                let lo = crate::turb::zeta_f::ZETA_MIN;
                *a.su_k.out().add(c) = r.su_k + ak.max(0.0);
                *a.sp_k.out().add(c) = r.sp_k + ak.min(0.0) / inp.k.max(1e-300);
                *a.su_e.out().add(c) = r.su_e + ae.max(0.0);
                *a.sp_e.out().add(c) = r.sp_e + ae.min(0.0) / inp.e.max(1e-300);
                *a.su_z.out().add(c) = r.su_z + az.max(0.0);
                *a.sp_z.out().add(c) = r.sp_z + az.min(0.0) / inp.zeta.max(lo);
                *a.rhs_f.out().add(c) = r.rhs_f + af;
                *a.sp_f.out().add(c) = r.sp_f;
            }
        }
    }
}

/// Arguments of [`TurbFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct TurbFaceArgs {
    /// Mesh.
    pub m: Mesh,
    /// ν_t per cell.
    pub nu_t: Raw<f64>,
    /// σ_k ν_t per cell.
    pub dk: Raw<f64>,
    /// σ_ω ν_t per cell.
    pub dw: Raw<f64>,
    /// Laminar viscosity per face.
    pub mu: Raw<f64>,
    /// 1 on the wall faces (per boundary face): no turbulent diffusion
    /// through a smooth wall.
    pub wall: Raw<f64>,
    /// Factor of the molecular viscosity in the diffusivities of k, ε/ω
    /// and ζ: 1; ½ for the elliptic-blending model.
    pub mol: f64,
    /// Output μ + ρ ν_t per face.
    pub mu_eff: Raw<f64>,
    /// Output ρ(ν + σ_k ν_t) per face.
    pub gamma_k: Raw<f64>,
    /// Output ρ(ν + σ_ω ν_t) per face.
    pub gamma_w: Raw<f64>,
    /// ν_t/σ_ζ per cell (k-ε-ζ-f), or [`Raw::EMPTY`].
    pub dz: Raw<f64>,
    /// L² per cell (k-ε-ζ-f), or [`Raw::EMPTY`].
    pub l2: Raw<f64>,
    /// Output ρ(ν + ν_t/σ_ζ) per face (with `dz`).
    pub gamma_z: Raw<f64>,
    /// Output ρ L² per face (with `l2`): interpolated inside, the owner
    /// value on every boundary face (walls included, where f is fixed).
    pub gamma_f: Raw<f64>,
}

/// Face viscosities of the turbulent flow: linear interpolation of the
/// cell values on interior and periodic faces, the owner value on boundary
/// faces, none on walls.
pub struct TurbFaces;
impl Entry for TurbFaces {
    type Args = TurbFaceArgs;
    const NAME: &'static str = "turb_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &TurbFaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let ni = a.m.n_interior as usize;
            let p = ld(a.m.owner.get(), f) as usize;
            let mu = ld(a.mu.get(), f);
            let rho = ld(a.m.rho_face.get(), f);
            let wall = f >= ni && ld(a.wall.get(), f - ni) > 0.0;
            let (nt, gk, gw) = if f < ni {
                let n = ld(a.m.neighbour.get(), f) as usize;
                let w = ld(a.m.weight.get(), f);
                let wn = 1.0 - w;
                let at = |b: Raw<f64>| w * ld(b.get(), p) + wn * ld(b.get(), n);
                (at(a.nu_t), at(a.dk), at(a.dw))
            } else {
                let s = 1.0 - ld(a.wall.get(), f - ni);
                (
                    s * ld(a.nu_t.get(), p),
                    s * ld(a.dk.get(), p),
                    s * ld(a.dw.get(), p),
                )
            };
            // wall faces: μ_w of the wall treatment ([`WallFaces`])
            if !wall {
                *a.mu_eff.out().add(f) = mu + rho * nt;
            }
            let mm = a.mol * mu;
            *a.gamma_k.out().add(f) = mm + rho * gk;
            *a.gamma_w.out().add(f) = mm + rho * gw;
            if a.dz.len > 0 {
                let (gz, gf) = if f < ni {
                    let n = ld(a.m.neighbour.get(), f) as usize;
                    let w = ld(a.m.weight.get(), f);
                    let wn = 1.0 - w;
                    (
                        w * ld(a.dz.get(), p) + wn * ld(a.dz.get(), n),
                        w * ld(a.l2.get(), p) + wn * ld(a.l2.get(), n),
                    )
                } else {
                    let s = 1.0 - ld(a.wall.get(), f - ni);
                    (s * ld(a.dz.get(), p), ld(a.l2.get(), p))
                };
                *a.gamma_z.out().add(f) = mm + rho * gz;
                *a.gamma_f.out().add(f) = rho * gf;
            }
        }
    }
}

/// Arguments of [`ScalarTurbFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ScalarTurbArgs {
    /// Mesh.
    pub m: Mesh,
    /// Laminar viscosity μ per face.
    pub mu: Raw<f64>,
    /// μ + ρ ν_t per face (the face viscosity of the flow).
    pub mu_eff: Raw<f64>,
    /// ρ Γ per face: the molecular diffusivity of the scalar.
    pub gamma0: Raw<f64>,
    /// 1 on the wall faces (per boundary face).
    pub wall: Raw<f64>,
    /// q d_n per boundary face (fixed-flux faces; 0 elsewhere).
    pub fq: Raw<f64>,
    /// 0 on fixed-value faces, 1 otherwise (per boundary face).
    pub bc_a: Raw<f64>,
    /// Model of the turbulent Prandtl number ([`crate::turb::thermal`]).
    pub prt_model: u32,
    /// Its constant value.
    pub prt: f64,
    /// Its value per face instead (or [`Raw::EMPTY`]).
    pub prt_face: Raw<f64>,
    /// Output ρ(Γ + ν_t/Pr_t) per face.
    pub gamma: Raw<f64>,
    /// Output (per boundary face, flux faces off the walls): q d_n/Γ_f.
    pub bc_b: Raw<f64>,
}

/// The turbulent diffusivity of a scalar per face: ρ Γ + (μ_eff − μ)/Pr_t,
/// the owner value on boundary faces; walls keep ρ Γ ([`ScalarWallFaces`]).
pub struct ScalarTurbFaces;
impl Entry for ScalarTurbFaces {
    type Args = ScalarTurbArgs;
    const NAME: &'static str = "scalar_turb_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &ScalarTurbArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let ni = a.m.n_interior as usize;
            let g0 = ld(a.gamma0.get(), f);
            let wall = f >= ni && ld(a.wall.get(), f - ni) > 0.0;
            let mut g = g0;
            if !wall {
                let mu = ld(a.mu.get(), f);
                let mt = foehncraft_core::math::pmax(ld(a.mu_eff.get(), f) - mu, 0.0);
                let pr = mu / g0;
                let prt = if a.prt_face.len > 0 {
                    ld(a.prt_face.get(), f)
                } else {
                    a.prt
                };
                let prt = crate::turb::thermal::prandtl_t(a.prt_model, prt, mt / mu, pr);
                g = g0 + mt / prt;
            }
            *a.gamma.out().add(f) = g;
            if f >= ni && !wall && ld(a.bc_a.get(), f - ni) > 0.5 {
                *a.bc_b.out().add(f - ni) = ld(a.fq.get(), f - ni) / g;
            }
        }
    }
}

/// Arguments of [`ScalarWallFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ScalarWallArgs {
    /// Mesh.
    pub m: Mesh,
    /// The wall faces (global face index).
    pub faces: Raw<u32>,
    /// y⁺ of the thermal law per wall face (`y_star` of [`WallFaces`]).
    pub y_plus: Raw<f64>,
    /// Laminar viscosity μ per face.
    pub mu: Raw<f64>,
    /// ρ Γ per face.
    pub gamma0: Raw<f64>,
    /// q d_n per boundary face.
    pub fq: Raw<f64>,
    /// 0 on fixed-value faces, 1 otherwise (per boundary face).
    pub bc_a: Raw<f64>,
    /// Thermal wall law ([`crate::turb::thermal::KADER`], …).
    pub law: u32,
    /// Pr_t of the log layer.
    pub prt: f64,
    /// Its value per face instead (or [`Raw::EMPTY`]).
    pub prt_face: Raw<f64>,
    /// The y⁺ at which T⁺ is taken at least: 11.06 with the scalable
    /// momentum treatment (its log law at ỹ⁺ = max(y⁺, 11.06), section 4.3
    /// of the stage-6 specification), 0 otherwise.
    pub y_floor: f64,
    /// Output Γ_w = h_w y_P per face (the wall faces).
    pub gamma: Raw<f64>,
    /// Output (per boundary face): q d_n/Γ_w on flux faces.
    pub bc_b: Raw<f64>,
    /// Output T⁺ per wall face (or [`Raw::EMPTY`]).
    pub t_plus: Raw<f64>,
}

/// The thermal wall function per wall face: the face diffusivity is
/// Γ_w = μ y*/T⁺(ỹ*), so that its conductance is h_w = ρ u*/T⁺(ỹ*), with
/// ỹ* = max(y*, `y_floor`): with the scalable treatment the thermal law
/// sees the same virtual wall distance as the momentum law. The velocity
/// scale u* = C_μ^¼ k_P^½ of the k-ε family stays finite where the wall
/// shear vanishes (a stagnation point or a reattachment line).
pub struct ScalarWallFaces;
impl Entry for ScalarWallFaces {
    type Args = ScalarWallArgs;
    const NAME: &'static str = "scalar_wall_faces";
    #[inline(always)]
    unsafe fn run(i: usize, a: &ScalarWallArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let f = ld(a.faces.get(), i) as usize;
            let fb = f - a.m.n_interior as usize;
            let mu = ld(a.mu.get(), f);
            let pr = mu / ld(a.gamma0.get(), f);
            let yp = ld(a.y_plus.get(), i);
            let yt = yp.max(a.y_floor);
            let prt = if a.prt_face.len > 0 {
                ld(a.prt_face.get(), f)
            } else {
                a.prt
            };
            let g = crate::turb::thermal::wall_conductance_at(a.law, mu, yp, yt, pr, prt);
            *a.gamma.out().add(f) = g;
            if ld(a.bc_a.get(), fb) > 0.5 {
                *a.bc_b.out().add(fb) = ld(a.fq.get(), fb) / g;
            }
            if a.t_plus.len > 0 {
                *a.t_plus.out().add(i) = crate::turb::thermal::t_plus(a.law, yt, pr, prt);
            }
        }
    }
}

/// Arguments of [`WallFaces`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct WallFaceArgs {
    /// Mesh.
    pub m: Mesh,
    /// The wall faces (global face index).
    pub faces: Raw<u32>,
    /// Unit normal of each wall face (outward).
    pub normal: Raw3,
    /// y_P of each wall face.
    pub y: Raw<f64>,
    /// k_s of each wall face.
    pub ks: Raw<f64>,
    /// Cell velocity.
    pub u: Raw3,
    /// Boundary face velocity (per boundary face).
    pub ub: Raw3,
    /// ν.
    pub nu: f64,
    /// ν per cell (D194: several fluids), or [`Raw::EMPTY`]: `nu` in
    /// every cell.
    pub nu_cell: Raw<f64>,
    /// Treatment ([`crate::turb::wall::LOW_RE`], `AUTOMATIC`).
    pub treatment: u32,
    /// Constants.
    pub c: crate::turb::sst::SstConstants,
    /// Constants of the k-ε family (treatments `SCALABLE`, `STANDARD`,
    /// `COMPOUND`).
    pub ke: crate::turb::keps::KepsConstants,
    /// k per cell (the k-ε treatments).
    pub k: Raw<f64>,
    /// C_s of Cebeci & Bradshaw per wall face (the k-ε treatments).
    pub cs: Raw<f64>,
    /// u_τ of the last iteration per wall face (rough walls); may be the
    /// output `u_tau` (read before written, same index).
    pub u_tau_old: Raw<f64>,
    /// Output u_τ per wall face.
    pub u_tau: Raw<f64>,
    /// Output y⁺ per wall face.
    pub y_plus: Raw<f64>,
    /// Output per wall face: the y⁺ of the thermal wall law, y* = u* y_P/ν
    /// with u* = C_μ^¼ k_P^½ for the k-ε family and ζ-f/EB, the y⁺ of the
    /// blended u_τ for SST (section 5.2 of the stage-6 specification).
    pub y_star: Raw<f64>,
    /// Output ω per wall face.
    pub omega: Raw<f64>,
    /// Output: the viscous weight of the blending per wall face.
    pub blending: Raw<f64>,
    /// Output (or [`Raw::EMPTY`]): the viscous weight of the wall treatment
    /// per wall face, for the output (the wall field `blending` of the
    /// stage-6 specification, 2.3): 1 for the integration to the wall
    /// (`low-re`), 1 − tanh((y⁺/5)²) of the automatic treatment of SST,
    /// e^{−Γ} of the compound treatment, Γ = dU⁺/dy⁺ of `compound-2023`,
    /// 1 in the sublayer of the standard wall function and 0 above it,
    /// 0 for the scalable wall function. Not used by the solver.
    pub viscous_weight: Raw<f64>,
    /// Output: the weighted wall production per wall face (SST automatic:
    /// (1 − b) u_τ³/(κ y_P)).
    pub pk: Raw<f64>,
    /// Output: the weight m_p of the wall production per wall face (the
    /// cell keeps (1 − m_p) of its own production).
    pub prod_w: Raw<f64>,
    /// Output (per face): μ_w on the wall faces.
    pub mu_eff: Raw<f64>,
    /// Output (per boundary face): the wall value of k (bc_b of k).
    pub k_b: Raw<f64>,
    /// Output (per boundary face): the wall value of ω (bc_b of ω).
    pub w_b: Raw<f64>,
    /// ζ per cell (k-ε-ζ-f), or [`Raw::EMPTY`]: with it, `LOW_RE` is the
    /// integration to the wall of ζ-f and `COMPOUND` also writes f_w.
    pub zeta: Raw<f64>,
    /// Output (per boundary face, with `zeta`): the wall value of f.
    pub f_b: Raw<f64>,
    /// N_ζ of the ζ-f₀ form (1: the 2004 ζ-f, f_w = −2νζ_P/y_P²; 2: f₀_w
    /// = 0), with `zeta`.
    pub n_zeta: f64,
    /// Velocity gradient per cell (treatment `COMPOUND_2023`; empty: C_U
    /// = 0).
    pub grad_u: RawGrad,
    /// Pressure gradient per cell (treatment `COMPOUND_2023`; empty: no
    /// pressure part of C_U).
    pub grad_p: Raw3,
    /// The sample cell of each wall face (cut-cell walls, L13 stage 2c),
    /// `u32::MAX` for none, or [`Raw::EMPTY`]: the wall function takes the
    /// tangential velocity, k and distance of the sample cell for the wall
    /// shear stress, the near-wall cell keeps its own ε or ω.
    pub sample: Raw<u32>,
    /// The exact wall distance of the sample cell's centroid per wall face
    /// (with `sample`).
    pub y_sample: Raw<f64>,
}

/// The tangential speed of cell `c` relative to the wall face `fb` with the
/// unit normal `n`.
#[inline(always)]
unsafe fn wall_tangential(a: &WallFaceArgs, c: usize, fb: usize, n: [f64; 3]) -> f64 {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let up = a.u.v().at(c);
        let uw = a.ub.v().at(fb);
        let du = [up[0] - uw[0], up[1] - uw[1], up[2] - uw[2]];
        let dn = du[0] * n[0] + du[1] * n[1] + du[2] * n[2];
        let t = [du[0] - dn * n[0], du[1] - dn * n[1], du[2] - dn * n[2]];
        foehncraft_core::math::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2])
    }
}

/// The wall treatment per wall face ([`crate::turb::wall::wall_face`]).
pub struct WallFaces;
impl Entry for WallFaces {
    type Args = WallFaceArgs;
    const NAME: &'static str = "wall_faces";
    #[inline(always)]
    unsafe fn run(i: usize, a: &WallFaceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let f = ld(a.faces.get(), i) as usize;
            let fb = f - a.m.n_interior as usize;
            let p = ld(a.m.owner.get(), f) as usize;
            let nu_p = if a.nu_cell.len > 0 {
                ld(a.nu_cell.get(), p)
            } else {
                a.nu
            };
            let n = a.normal.v().at(i);
            let up = a.u.v().at(p);
            let uw = a.ub.v().at(fb);
            let du = [up[0] - uw[0], up[1] - uw[1], up[2] - uw[2]];
            let dn = du[0] * n[0] + du[1] * n[1] + du[2] * n[2];
            let t = [du[0] - dn * n[0], du[1] - dn * n[1], du[2] - dn * n[2]];
            let ut = foehncraft_core::math::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
            let zf = a.zeta.len > 0;
            if zf && a.treatment == crate::turb::wall::LOW_RE {
                // k-ε-ζ-f integrated to the wall: k_w = 0, ζ_w = 0, ε_w
                // and f_w of the first cell (Dirichlet values)
                let (y, nu) = (ld(a.y.get(), i), nu_p);
                let (e_w, f_w) = crate::turb::wall::zeta_f_wall_values(
                    ld(a.k.get(), p),
                    ld(a.zeta.get(), p),
                    y,
                    nu,
                    1.0,
                    a.n_zeta,
                    a.ke.e_wall,
                );
                let u_tau = foehncraft_core::math::sqrt(nu * ut / y);
                let u_star = foehncraft_core::math::sqrt(foehncraft_core::math::sqrt(a.ke.c_mu))
                    * foehncraft_core::math::sqrt(ld(a.k.get(), p).max(0.0));
                *a.u_tau.out().add(i) = u_tau;
                *a.y_plus.out().add(i) = u_tau * y / nu;
                *a.y_star.out().add(i) = u_star * y / nu;
                *a.omega.out().add(i) = 0.0;
                *a.blending.out().add(i) = 1.0;
                if a.viscous_weight.len > 0 {
                    *a.viscous_weight.out().add(i) = 1.0;
                }
                *a.pk.out().add(i) = 0.0;
                *a.prod_w.out().add(i) = 0.0;
                *a.mu_eff.out().add(f) = ld(a.m.rho_face.get(), f) * nu;
                *a.k_b.out().add(fb) = 0.0;
                *a.w_b.out().add(fb) = e_w;
                *a.f_b.out().add(fb) = f_w;
                return;
            }
            if a.treatment >= crate::turb::wall::SCALABLE {
                // the k-ε family: ε fixed in the cell (weight 1), k and ε
                // with zero gradient at the wall
                // C_U = t·[(U·∇)U + ∇p/ρ] along the tangential direction t
                // of the relative velocity (Popovac 2023, eq. (14); steady
                // part)
                let mut cu = 0.0;
                if a.treatment == crate::turb::wall::COMPOUND_2023 && ut > 0.0 {
                    let inv = 1.0 / ut;
                    let tn = [t[0] * inv, t[1] * inv, t[2] * inv];
                    if a.grad_u.g[0].x.len > 0 {
                        let g = a.grad_u.v();
                        let gu = [g.x.at(p), g.y.at(p), g.z.at(p)];
                        for (ti, gi) in tn.iter().zip(gu.iter()) {
                            cu += ti * (up[0] * gi[0] + up[1] * gi[1] + up[2] * gi[2]);
                        }
                    }
                    if a.grad_p.x.len > 0 {
                        let gp = a.grad_p.v().at(p);
                        cu +=
                            (tn[0] * gp[0] + tn[1] * gp[1] + tn[2] * gp[2]) / ld(a.m.rho.get(), p);
                    }
                }
                let inp = crate::turb::wall::KepsWallInputs {
                    ut,
                    y: ld(a.y.get(), i),
                    nu: nu_p,
                    k: ld(a.k.get(), p),
                    ks: ld(a.ks.get(), i),
                    cs: ld(a.cs.get(), i),
                    cu,
                };
                let mut r = crate::turb::wall::keps_wall_face(&inp, &a.ke, a.treatment);
                if a.sample.len > 0 {
                    let q = ld(a.sample.get(), i);
                    if q != u32::MAX {
                        // the wall shear stress from the sample cell one
                        // layer out (L13 stage 2c); ε, the production and the
                        // wall viscosity stay those of this cell
                        let q = q as usize;
                        let mut si = inp;
                        si.ut = wall_tangential(a, q, fb, n);
                        si.y = ld(a.y_sample.get(), i);
                        si.k = ld(a.k.get(), q);
                        si.cu = 0.0;
                        if a.nu_cell.len > 0 {
                            si.nu = ld(a.nu_cell.get(), q);
                        }
                        let rs = crate::turb::wall::keps_wall_face(&si, &a.ke, a.treatment);
                        let (tau_s, tau_p) = (rs.u_tau * rs.u_tau, r.u_tau * r.u_tau);
                        if tau_p > 1e-300 {
                            r.pk_wall *= tau_s / tau_p;
                        }
                        if ut > 1e-300 {
                            r.nu_wall = tau_s * inp.y / ut;
                        }
                        r.u_tau = rs.u_tau;
                        r.y_plus = rs.u_tau * inp.y / nu_p;
                    }
                }
                *a.u_tau.out().add(i) = r.u_tau;
                *a.y_plus.out().add(i) = r.y_plus;
                *a.y_star.out().add(i) = r.y_star;
                *a.omega.out().add(i) = r.epsilon;
                *a.blending.out().add(i) = 0.0;
                if a.viscous_weight.len > 0 {
                    *a.viscous_weight.out().add(i) = r.viscous;
                }
                *a.pk.out().add(i) = r.pk_wall;
                *a.prod_w.out().add(i) = r.prod_weight;
                *a.mu_eff.out().add(f) = ld(a.m.rho_face.get(), f) * r.nu_wall;
                *a.k_b.out().add(fb) = 0.0;
                *a.w_b.out().add(fb) = 0.0;
                if zf {
                    // the compound f_w: e^{−Γ} (−2ν ζ_P/y_P²) (2023: Γ =
                    // dU⁺/dy⁺; f₀_w = 0)
                    let (_, f_w) = crate::turb::wall::zeta_f_wall_values(
                        inp.k,
                        ld(a.zeta.get(), p),
                        inp.y,
                        nu_p,
                        r.viscous,
                        a.n_zeta,
                        a.ke.e_wall,
                    );
                    *a.f_b.out().add(fb) = f_w;
                }
                return;
            }
            let inp = crate::turb::wall::WallInputs {
                ut,
                y: ld(a.y.get(), i),
                nu: nu_p,
                ks: ld(a.ks.get(), i),
                u_tau_old: a.u_tau_old.read(i),
            };
            let mut r = crate::turb::wall::wall_face(&inp, &a.c, a.treatment);
            if a.sample.len > 0 && a.treatment != crate::turb::wall::LOW_RE {
                let q = ld(a.sample.get(), i);
                if q != u32::MAX {
                    // the wall shear stress from the sample cell (L13
                    // stage 2c); ω and the wall values stay this cell's
                    let q = q as usize;
                    let mut si = inp;
                    si.ut = wall_tangential(a, q, fb, n);
                    si.y = ld(a.y_sample.get(), i);
                    if a.nu_cell.len > 0 {
                        si.nu = ld(a.nu_cell.get(), q);
                    }
                    let rs = crate::turb::wall::wall_face(&si, &a.c, a.treatment);
                    let (tau_s, tau_p) = (rs.u_tau * rs.u_tau, r.u_tau * r.u_tau);
                    if tau_p > 1e-300 {
                        r.pk_wall *= tau_s / tau_p;
                    }
                    if ut > 1e-300 {
                        r.nu_wall = tau_s * inp.y / ut;
                    }
                    r.u_tau = rs.u_tau;
                    r.y_plus = rs.u_tau * inp.y / nu_p;
                }
            }
            let m = r.prod_weight;
            *a.u_tau.out().add(i) = r.u_tau;
            *a.y_plus.out().add(i) = r.y_plus;
            *a.y_star.out().add(i) = r.y_plus;
            *a.omega.out().add(i) = r.omega;
            *a.blending.out().add(i) = r.blending;
            if a.viscous_weight.len > 0 {
                *a.viscous_weight.out().add(i) = r.blending;
            }
            *a.pk.out().add(i) = m * r.pk_wall;
            *a.prod_w.out().add(i) = m;
            *a.mu_eff.out().add(f) = ld(a.m.rho_face.get(), f) * r.nu_wall;
            *a.k_b.out().add(fb) = r.k_wall;
            *a.w_b.out().add(fb) = r.omega_wall;
        }
    }
}

/// Arguments of [`WallCells`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct WallCellArgs {
    /// The near-wall cells.
    pub cells: Raw<u32>,
    /// Start of the wall-face list of each near-wall cell (length + 1).
    pub ptr: Raw<u32>,
    /// Wall-face slots (indices into the wall-face arrays).
    pub slots: Raw<u32>,
    /// Area weight of each slot (the weights of a cell sum to 1).
    pub weight: Raw<f64>,
    /// ω per wall face.
    pub omega: Raw<f64>,
    /// Viscous weight of the blending per wall face (1: low-Re).
    pub blending: Raw<f64>,
    /// Weighted wall production per wall face.
    pub pk: Raw<f64>,
    /// Weight of the wall production per wall face.
    pub prod_w: Raw<f64>,
    /// Output: the area mean of `pk` per cell.
    pub wall_pk: Raw<f64>,
    /// Output: the area mean of `prod_w` per cell.
    pub prod_mask: Raw<f64>,
    /// Output: the fixed value per cell.
    pub fix_val: Raw<f64>,
    /// Output: the weight of the fixed value per cell, the area mean of
    /// 1 − blending over the smooth wall faces.
    pub fix_mask: Raw<f64>,
    /// The fixed variable, or [`Raw::EMPTY`]: if given, its value in the
    /// near-wall cells moves to the fixed one by the weight, the start
    /// value of the solve (the k-ε family: a start far from the fixed ε
    /// left the solve of the first iteration negative there).
    pub phi: Raw<f64>,
}

/// The area-weighted mean of the wall-face values of each near-wall cell,
/// in the stored order of its wall faces (stage 6 specification 4.1).
pub struct WallCells;
impl Entry for WallCells {
    type Args = WallCellArgs;
    const NAME: &'static str = "wall_cells";
    #[inline(always)]
    unsafe fn run(i: usize, a: &WallCellArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let c = ld(a.cells.get(), i) as usize;
            let lo = ld(a.ptr.get(), i) as usize;
            let hi = ld(a.ptr.get(), i + 1) as usize;
            let (mut v, mut m, mut p, mut q) = (0.0, 0.0, 0.0, 0.0);
            let mut j = lo;
            while j < hi {
                let s = ld(a.slots.get(), j) as usize;
                let w = ld(a.weight.get(), s);
                v += w * ld(a.omega.get(), s);
                m += w * (1.0 - ld(a.blending.get(), s));
                p += w * ld(a.pk.get(), s);
                q += w * ld(a.prod_w.get(), s);
                j += 1;
            }
            *a.fix_val.out().add(c) = v;
            *a.fix_mask.out().add(c) = m;
            if a.phi.len > 0 {
                let old = a.phi.read(c);
                *a.phi.out().add(c) = old + m * (v - old);
            }
            *a.wall_pk.out().add(c) = p;
            *a.prod_mask.out().add(c) = q;
        }
    }
}

/// Arguments of [`Floor`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct FloorArgs {
    /// Values (input and output).
    pub x: Raw<f64>,
    /// Lower bound.
    pub lo: f64,
    /// Upper bound.
    pub hi: f64,
    /// Relative lower bound: x ≥ rel · old where rel > 0 (k-ε-ζ-f: a
    /// solve may lower a value by at most this factor; 0: unused).
    pub rel: f64,
    /// The values before the solve (read only where rel > 0).
    pub old: Raw<f64>,
    /// Output: 1 where a bound acted, else 0.
    pub hit: Raw<f64>,
}

/// x ← min(max(x, lo, rel · old), hi), and where a bound acted (the positivity floors
/// of the turbulence variables, stage 6 specification 6.2; counted in the
/// health section).
pub struct Floor;
impl Entry for Floor {
    type Args = FloorArgs;
    const NAME: &'static str = "floor";
    #[inline(always)]
    unsafe fn run(i: usize, a: &FloorArgs) {
        // SAFETY: guaranteed by the caller; x is read before it is written.
        unsafe {
            let v = a.x.read(i);
            let lo = if a.rel > 0.0 {
                a.lo.max(a.rel * a.old.read(i))
            } else {
                a.lo
            };
            let r = v.max(lo).min(a.hi);
            *a.hit.out().add(i) = if r != v { 1.0 } else { 0.0 };
            *a.x.out().add(i) = r;
        }
    }
}

/// out = a x / y per entry (the volume flux ṁ_f/ρ_f of the
/// volume-of-fluid continuity, L3).
pub struct Quotient;
impl Entry for Quotient {
    type Args = LinArgs;
    const NAME: &'static str = "quotient";
    #[inline(always)]
    unsafe fn run(i: usize, a: &LinArgs) {
        // SAFETY: guaranteed by the caller; index i only.
        unsafe { *a.out.out().add(i) = a.a * a.x.read(i) / a.y.read(i) }
    }
}

/// Arguments of the volume-of-fluid entries (L3, [`crate::vof`]).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct VofArgs {
    /// Mesh.
    pub m: Mesh,
    /// Volume flux per face (m³/s).
    pub flux: Raw<f64>,
    /// α per cell (or the field the entry reads).
    pub alpha: Raw<f64>,
    /// α per face of the last [`VofFaces`].
    pub alpha_f: Raw<f64>,
    /// A cell gradient (∇α of the face schemes, ∇α̃ of the curvature).
    pub grad: Raw3,
    /// α of the inflow per boundary face.
    pub alpha_b: Raw<f64>,
    /// 1 where a boundary face takes the interface normal of its owner
    /// (open boundaries), 0 on walls and symmetry planes (90°).
    pub open: Raw<u32>,
    /// Curvature per cell.
    pub kappa: Raw<f64>,
    /// |∇α̃| per cell.
    pub gnorm: Raw<f64>,
    /// Face scheme ([`crate::vof::SCHEME_THINC`] …).
    pub scheme: u64,
    /// Sub-step Δt (s).
    pub dt: f64,
    /// β of THINC.
    pub beta: f64,
    /// σ (N/m) of [`VofTension`], δ of [`VofCurvature`].
    pub s: f64,
    /// Output.
    pub out: Raw<f64>,
    /// Second output (the clipped volume of [`VofUpdate`]).
    pub out2: Raw<f64>,
    /// Vector output ([`VofGradient`]).
    pub out3: Raw3,
    /// Least-squares weights of the pressure gradient, one per cell-face
    /// entry ([`VofReconstruct`]).
    pub lsq: Raw3,
}

/// Face value α_f of face `f` ([`crate::vof::face_alpha`]); on a deforming
/// mesh `gnorm` and `s` as `gnorm` and `beta` of [`VofUpdate`].
pub struct VofFaces;
impl Entry for VofFaces {
    type Args = VofArgs;
    const NAME: &'static str = "vof_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let topo = a.m.topo();
            let cc = a.m.cell_centroid.v();
            let shift = a.m.shift.v();
            let g = a.grad.v();
            let inp = crate::vof::FaceIn {
                topo: &topo,
                cell_centroid: &cc,
                shift: &shift,
                volume: a.m.volume.get(),
                flux: a.flux.get(),
                alpha: a.alpha.get(),
                grad: &g,
                alpha_b: a.alpha_b.get(),
                weight: a.m.weight.get(),
                scheme: a.scheme as u32,
                dt: a.dt,
                beta: a.beta,
                moved: crate::vof::Moved {
                    volume: a.gnorm.get(),
                    start: a.s,
                    end: a.s,
                },
            };
            *a.out.out().add(f) = crate::vof::face_alpha(f, &inp);
        }
    }
}

/// Explicit update of cell `c` ([`crate::vof::update`]): `out` the new α,
/// `out2` the clipped volume. On a deforming mesh `gnorm` holds the volumes
/// of the start of the step, `beta` and `s` the parts of the step done at
/// the start and at the end of the sub-step.
pub struct VofUpdate;
impl Entry for VofUpdate {
    type Args = VofArgs;
    const NAME: &'static str = "vof_update";
    #[inline(always)]
    unsafe fn run(c: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (v, clip) = crate::vof::update(
                c,
                &a.m.topo(),
                a.m.volume.get(),
                a.flux.get(),
                a.alpha_f.get(),
                a.alpha.get(),
                a.kappa.get(),
                a.dt,
                &crate::vof::Moved {
                    volume: a.gnorm.get(),
                    start: a.beta,
                    end: a.s,
                },
            );
            *a.out.out().add(c) = v;
            *a.out2.out().add(c) = clip;
        }
    }
}

/// Outflow rate Σ_out |F|/V of cell `c` ([`crate::vof::outflow_rate`]).
pub struct VofOutflowRate;
impl Entry for VofOutflowRate {
    type Args = VofArgs;
    const NAME: &'static str = "vof_outflow_rate";
    #[inline(always)]
    unsafe fn run(c: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) =
                crate::vof::outflow_rate(c, &a.m.topo(), a.m.volume.get(), a.flux.get())
        }
    }
}

/// Smoothed α̃ of cell `c` ([`crate::vof::smooth`]).
pub struct VofSmooth;
impl Entry for VofSmooth {
    type Args = VofArgs;
    const NAME: &'static str = "vof_smooth";
    #[inline(always)]
    unsafe fn run(c: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) = crate::vof::smooth(
                c,
                &a.m.topo(),
                &a.m.area.v(),
                a.m.weight.get(),
                a.alpha.get(),
            )
        }
    }
}

/// Green–Gauss gradient of `alpha` in cell `c` into `out3`, its norm into
/// `out` ([`crate::vof::gauss_gradient`]).
pub struct VofGradient;
impl Entry for VofGradient {
    type Args = VofArgs;
    const NAME: &'static str = "vof_gradient";
    #[inline(always)]
    unsafe fn run(c: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = crate::vof::gauss_gradient(
                c,
                &a.m.topo(),
                &a.m.area.v(),
                a.m.weight.get(),
                a.m.volume.get(),
                a.alpha.get(),
            );
            *a.out3.x.out().add(c) = g[0];
            *a.out3.y.out().add(c) = g[1];
            *a.out3.z.out().add(c) = g[2];
            *a.out.out().add(c) =
                foehncraft_core::Real::sqrt_of(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        }
    }
}

/// Curvature of cell `c` ([`crate::vof::curvature`], δ = `s`, cos θ of the
/// contact angle per boundary face in `alpha_b`, empty: 90°).
pub struct VofCurvature;
impl Entry for VofCurvature {
    type Args = VofArgs;
    const NAME: &'static str = "vof_curvature";
    #[inline(always)]
    unsafe fn run(c: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(c) = crate::vof::curvature(
                c,
                &a.m.topo(),
                &a.m.area.v(),
                a.m.weight.get(),
                a.m.volume.get(),
                &a.grad.v(),
                a.open.get(),
                a.alpha_b.get(),
                a.s,
            )
        }
    }
}

/// The gradient `grad` of cell `c` turned to the contact angle of its walls
/// ([`crate::vof::contact`], cos θ per boundary face in `alpha_b`), into
/// `out3`.
pub struct VofContact;
impl Entry for VofContact {
    type Args = VofArgs;
    const NAME: &'static str = "vof_contact";
    #[inline(always)]
    unsafe fn run(c: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g =
                crate::vof::contact(c, &a.m.topo(), &a.m.area.v(), &a.grad.v(), a.alpha_b.get());
            *a.out3.x.out().add(c) = g[0];
            *a.out3.y.out().add(c) = g[1];
            *a.out3.z.out().add(c) = g[2];
        }
    }
}

/// The balanced pressure-force reconstruction of cell `c`
/// ([`crate::vof::reconstruct`]): φ = `alpha`, offsets = `alpha_f`, ρ_f =
/// `flux`, ρ = `kappa`, boundary values = `alpha_b`, added vector = `grad`,
/// cap = `s`, wall accelerations = `gnorm`, into `out3`.
pub struct VofReconstruct;
impl Entry for VofReconstruct {
    type Args = VofArgs;
    const NAME: &'static str = "vof_reconstruct";
    #[inline(always)]
    unsafe fn run(c: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let v = crate::vof::reconstruct(
                c,
                &a.m.topo(),
                &a.lsq.v(),
                a.m.weight.get(),
                &a.m.area.v(),
                &a.m.face_centroid.v(),
                &a.m.cell_centroid.v(),
                &a.m.shift.v(),
                a.alpha.get(),
                a.alpha_f.get(),
                a.flux.get(),
                a.kappa.get(),
                a.open.get(),
                a.alpha_b.get(),
                &a.grad.v(),
                a.s,
                a.gnorm.get(),
            );
            let o = &a.out3;
            *o.x.out().add(c) = v[0];
            *o.y.out().add(c) = v[1];
            *o.z.out().add(c) = v[2];
        }
    }
}

/// Surface-tension face offset of face `f` ([`crate::vof::tension`],
/// σ = `s`).
pub struct VofTension;
impl Entry for VofTension {
    type Args = VofArgs;
    const NAME: &'static str = "vof_tension";
    #[inline(always)]
    unsafe fn run(f: usize, a: &VofArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            *a.out.out().add(f) = crate::vof::tension(
                f,
                &a.m.topo(),
                a.alpha.get(),
                a.kappa.get(),
                a.gnorm.get(),
                a.s,
            )
        }
    }
}

/// Arguments of the two-fluid entries (L3 MP3, [`crate::twofluid`]).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct TwoFluidArgs {
    /// Mesh.
    pub m: Mesh,
    /// The constants of the mixture.
    pub k: crate::twofluid::Constants<f64>,
    /// α_g per cell.
    pub alpha: Raw<f64>,
    /// The total fraction of all dispersed phases per cell (MP5; empty:
    /// α_g, one dispersed phase).
    pub alpha_tot: Raw<f64>,
    /// Liquid velocity.
    pub ul: Raw3,
    /// Gas velocity.
    pub ug: Raw3,
    /// The liquid velocity gradient.
    pub grad_ul: RawGrad,
    /// Wall distance per cell.
    pub wall_y: Raw<f64>,
    /// Unit wall normal per cell.
    pub wall_n: Raw3,
    /// ν_t of the liquid per cell (empty: laminar).
    pub nu_t: Raw<f64>,
    /// ∇α_g per cell.
    pub grad_alpha: Raw3,
    /// The cell size h per cell (the dispersion limiter).
    pub cell_h: Raw<f64>,
    /// α_g of the inflow per boundary face.
    pub alpha_b: Raw<f64>,
    /// 1 per inflow boundary face.
    pub inflow: Raw<u32>,
    /// α_g per face.
    pub alpha_gf: Raw<f64>,
    /// α_l per face.
    pub alpha_lf: Raw<f64>,
    /// μ_l + μ_t per face.
    pub mu_eff: Raw<f64>,
    /// μ_BIT per cell (output of [`TwoFluidCells`], input of
    /// [`TwoFluidFaces`]).
    pub mu_bit: Raw<f64>,
    /// D per cell (as `mu_bit`).
    pub disp: Raw<f64>,
    /// K V per cell (output).
    pub kv: Raw<f64>,
    /// (lift + wall) V per cell (output).
    pub fv: Raw3,
    /// b_g per cell (output).
    pub body_g: Raw3,
    /// b_l per cell (output).
    pub body_l: Raw3,
    /// The face viscosity of the gas (output).
    pub mu_g: Raw<f64>,
    /// The face viscosity of the liquid (output).
    pub mu_l: Raw<f64>,
    /// The offsets of the gas (output).
    pub off_g: Raw<f64>,
    /// The offsets of the liquid (output).
    pub off_l: Raw<f64>,
    /// The dispersion conductance of the α equation per face (output).
    pub td: Raw<f64>,
    /// The bubble diameter per cell (MP4; empty: the constant d).
    pub diam: Raw<f64>,
    /// The continuity share of the liquid per cell (MP5e; empty: no
    /// blending).
    pub share_l: Raw<f64>,
    /// The continuity share of the dispersed phase per cell (MP5e).
    pub share_g: Raw<f64>,
}

/// The interphase forces of cell `c` ([`crate::twofluid::cell_forces`])
/// and the cell forces b_g, b_l ([`crate::twofluid::cell_body`]).
pub struct TwoFluidCells;
impl Entry for TwoFluidCells {
    type Args = TwoFluidArgs;
    const NAME: &'static str = "two_fluid_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let g = a.grad_ul.g;
            let inp = crate::twofluid::CellIn {
                volume: a.m.volume.get(),
                alpha: a.alpha.get(),
                alpha_tot: a.alpha_tot.get(),
                ul: a.ul.v(),
                ug: a.ug.v(),
                grad_ul: [g[0].v(), g[1].v(), g[2].v()],
                wall_y: a.wall_y.get(),
                wall_n: a.wall_n.v(),
                nu_t: a.nu_t.get(),
                h: a.cell_h.get(),
                grad_alpha: a.grad_alpha.v(),
                diam: a.diam.get(),
                share_l: a.share_l.get(),
                share_g: a.share_g.get(),
            };
            let r = crate::twofluid::cell_forces(c, &inp, &a.k);
            *a.kv.out().add(c) = r.kv;
            *a.fv.x.out().add(c) = r.fv[0];
            *a.fv.y.out().add(c) = r.fv[1];
            *a.fv.z.out().add(c) = r.fv[2];
            *a.mu_bit.out().add(c) = r.mu_bit;
            *a.disp.out().add(c) = r.disp;
            let al = a.alpha.read(c);
            let ga = [
                a.grad_alpha.x.read(c),
                a.grad_alpha.y.read(c),
                a.grad_alpha.z.read(c),
            ];
            let bg = crate::twofluid::cell_body(&a.k, true, r.alpha_td, r.disp, ga);
            let at = if a.alpha_tot.len == 0 {
                al
            } else {
                a.alpha_tot.read(c)
            };
            let bl = crate::twofluid::cell_body(&a.k, false, at, r.disp, ga);
            *a.body_g.x.out().add(c) = bg[0];
            *a.body_g.y.out().add(c) = bg[1];
            *a.body_g.z.out().add(c) = bg[2];
            *a.body_l.x.out().add(c) = bl[0];
            *a.body_l.y.out().add(c) = bl[1];
            *a.body_l.z.out().add(c) = bl[2];
        }
    }
}

/// The face viscosities and offsets of face `f`
/// ([`crate::twofluid::face_arrays`]).
pub struct TwoFluidFaces;
impl Entry for TwoFluidFaces {
    type Args = TwoFluidArgs;
    const NAME: &'static str = "two_fluid_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &TwoFluidArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let topo = a.m.topo();
            let cc = a.m.cell_centroid.v();
            let fc = a.m.face_centroid.v();
            let sh = a.m.shift.v();
            let inp = crate::twofluid::FaceIn {
                topo: &topo,
                weight: a.m.weight.get(),
                cell_centroid: &cc,
                face_centroid: &fc,
                shift: &sh,
                alpha: a.alpha.get(),
                alpha_b: a.alpha_b.get(),
                alpha_gf: a.alpha_gf.get(),
                alpha_lf: a.alpha_lf.get(),
                mu_eff: a.mu_eff.get(),
                mu_bit: a.mu_bit.get(),
                disp: a.disp.get(),
                inflow: a.inflow.get(),
                dgeo: a.m.dgeo.get(),
                share_l: a.share_l.get(),
            };
            let r = crate::twofluid::face_arrays(f, &inp, &a.k);
            *a.mu_g.out().add(f) = r.mu_g;
            *a.mu_l.out().add(f) = r.mu_l;
            *a.off_g.out().add(f) = r.off_g;
            *a.off_l.out().add(f) = r.off_l;
            *a.td.out().add(f) = r.td;
        }
    }
}

/// Arguments of the face-based pressure force of the two-fluid model
/// ([`TwoFluidJump`], [`TwoFluidForce`], D555).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct TwoFluidForceArgs {
    /// Mesh.
    pub m: Mesh,
    /// The weight B of the mixture per cell (for [`TwoFluidForce`] empty: B
    /// is not added).
    pub body: Raw3,
    /// The density of the mixture per cell.
    pub rho: Raw<f64>,
    /// The hydrostatic jump of the mixture per face (output of
    /// [`TwoFluidJump`], input of [`TwoFluidForce`]; empty: none).
    pub offset: Raw<f64>,
    /// The density of the mixture per face (as `offset`).
    pub rho_f: Raw<f64>,
    /// The least-squares weights of the pressure gradient.
    pub w: Raw3,
    /// The pressure or the pressure correction per cell.
    pub phi: Raw<f64>,
    /// Boundary coefficient a (the zero-gradient mask).
    pub bc_a: Raw<f64>,
    /// Boundary constant b.
    pub bc_b: Raw<f64>,
    /// The force in place of the gradient of `phi` per cell (output).
    pub out: Raw3,
}

/// The hydrostatic jump and the density of the mixture of face `f`
/// ([`crate::twofluid::mixture_jump`]).
pub struct TwoFluidJump;
impl Entry for TwoFluidJump {
    type Args = TwoFluidForceArgs;
    const NAME: &'static str = "two_fluid_jump";
    #[inline(always)]
    unsafe fn run(f: usize, a: &TwoFluidForceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (o, r) = crate::twofluid::mixture_jump(
                f,
                &a.m.topo(),
                a.m.weight.get(),
                &a.m.cell_centroid.v(),
                &a.m.face_centroid.v(),
                &a.m.shift.v(),
                &a.body.v(),
                a.rho.get(),
            );
            *a.offset.out().add(f) = o;
            *a.rho_f.out().add(f) = r;
        }
    }
}

/// The face-based pressure force of cell `c`
/// ([`crate::twofluid::face_force`]).
pub struct TwoFluidForce;
impl Entry for TwoFluidForce {
    type Args = TwoFluidForceArgs;
    const NAME: &'static str = "two_fluid_force";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidForceArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let bc = Boundary {
                a: a.bc_a.get(),
                b: a.bc_b.get(),
                jump: &[],
            };
            let v = crate::twofluid::face_force(
                c,
                &a.m.topo(),
                &a.w.v(),
                a.phi.get(),
                &bc,
                a.offset.get(),
                a.rho_f.get(),
                a.rho.get(),
                &a.body.v(),
            );
            *a.out.x.out().add(c) = v[0];
            *a.out.y.out().add(c) = v[1];
            *a.out.z.out().add(c) = v[2];
        }
    }
}

/// Arguments of [`TwoFluidWeight`].
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TwoFluidWeightArgs {
    /// Mesh.
    pub m: Mesh,
    /// The number of dispersed phases (1 to `MAX_DISP`).
    pub nd: u32,
    /// Gravity.
    pub g: [f64; 3],
    /// The residual fraction of the rows.
    pub alpha_min: f64,
    /// ρ_k of the dispersed phases.
    pub rho_d: [f64; crate::twofluid::MAX_DISP],
    /// ρ_l.
    pub rho_l: f64,
    /// α_k per cell of the dispersed phases.
    pub alpha: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// α_l per cell.
    pub alpha_l: Raw<f64>,
    /// D_k per cell of the dispersed phases.
    pub d: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// D_l per cell.
    pub d_l: Raw<f64>,
    /// K_k V per cell.
    pub kv: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// The velocities of the dispersed phases at the start of the step.
    pub u: [Raw3; crate::twofluid::MAX_DISP],
    /// The velocity of the liquid at the start of the step.
    pub ul: Raw3,
    /// The weight of the mixture per cell (output).
    pub body: Raw3,
    /// The density of the mixture per cell (output).
    pub rho: Raw<f64>,
}

/// The weight and the density of the mixture of cell `c`
/// ([`crate::twofluid::mixture_weight`]).
pub struct TwoFluidWeight;
impl Entry for TwoFluidWeight {
    type Args = TwoFluidWeightArgs;
    const NAME: &'static str = "two_fluid_weight";
    #[inline(always)]
    #[allow(clippy::needless_range_loop)]
    unsafe fn run(c: usize, a: &TwoFluidWeightArgs) {
        use crate::twofluid::{MAX_DISP, PhaseWeight, mixture_weight};
        // SAFETY: guaranteed by the caller.
        unsafe {
            let nd = (a.nd as usize).min(MAX_DISP);
            let v = a.m.volume.read(c);
            let ul = a.ul.v().at(c);
            let mut ph = [PhaseWeight {
                alpha: a.alpha_l.read(c).max(a.alpha_min),
                d: a.d_l.read(c),
                rho: a.rho_l,
                drag: [0.0; 3],
            }; MAX_DISP + 1];
            for k in 0..nd {
                let (q, u) = (a.kv[k].read(c) / v, a.u[k].v().at(c));
                ph[k] = PhaseWeight {
                    alpha: a.alpha[k].read(c).max(a.alpha_min),
                    d: a.d[k].read(c),
                    rho: a.rho_d[k],
                    drag: [q * (ul[0] - u[0]), q * (ul[1] - u[1]), q * (ul[2] - u[2])],
                };
            }
            let (b, r) = mixture_weight(&ph[..nd + 1], a.g);
            *a.body.x.out().add(c) = b[0];
            *a.body.y.out().add(c) = b[1];
            *a.body.z.out().add(c) = b[2];
            *a.rho.out().add(c) = r;
        }
    }
}

/// The viscosity of a phase per face with the fraction that carries its
/// stress ([`crate::twofluid::stress_share`]): `out` = μ_f times the share,
/// from α_k per cell (`x`); `out` is updated in place, boundary faces stay
/// as they are.
pub struct TwoFluidStress;
impl Entry for TwoFluidStress {
    type Args = UnaryArgs;
    const NAME: &'static str = "two_fluid_stress";
    #[inline(always)]
    unsafe fn run(f: usize, a: &UnaryArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let t = a.m.topo();
            if f < t.n_interior {
                let (p, n) = (a.m.owner.read(f) as usize, a.m.neighbour.read(f) as usize);
                let (ap, an) = (a.x.read(p), a.x.read(n));
                let s = crate::twofluid::stress_share(a.m.weight.read(f), ap, an);
                *a.out.out().add(f) *= s;
            }
        }
    }
}

/// Arguments of [`TwoFluidFlux`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct TwoFluidFluxArgs {
    /// The Rhie–Chow flux of the phase (`out`: the face mass flux).
    pub flux: MassFluxArgs,
    /// α_k per cell.
    pub alpha: Raw<f64>,
    /// ρ_mix per cell.
    pub rho: Raw<f64>,
    /// ρ_mix per face.
    pub rho_f: Raw<f64>,
    /// D^C per cell (empty: `cf` is not written).
    pub dc: Raw<f64>,
    /// The pressure coefficient per face (output).
    pub cf: Raw<f64>,
}

/// The mass flux and the pressure coefficient of a phase at face `f` with
/// the face-based pressure force ([`crate::twofluid::phase_flux`]).
pub struct TwoFluidFlux;
impl Entry for TwoFluidFlux {
    type Args = TwoFluidFluxArgs;
    const NAME: &'static str = "two_fluid_flux";
    #[inline(always)]
    unsafe fn run(f: usize, a: &TwoFluidFluxArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let inp = crate::twofluid::PhaseFluxInputs {
                flux: a.flux.inputs(),
                alpha: a.alpha.get(),
                rho: a.rho.get(),
                rho_f: a.rho_f.get(),
                dc: a.dc.get(),
                closed: a.flux.m.closed.get(),
            };
            let (m, cf) = crate::twofluid::phase_flux(f, &inp);
            *a.flux.out.out().add(f) = m;
            if !inp.dc.is_empty() {
                *a.cf.out().add(f) = cf;
            }
        }
    }
}

/// Arguments of [`TwoFluidEliminate`] (MP5: up to
/// [`crate::twofluid::MAX_DISP`] dispersed phases).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TwoFluidElimArgs {
    /// Mesh.
    pub m: Mesh,
    /// The number of dispersed phases (1 to `MAX_DISP`).
    pub nd: u32,
    /// 1: drag between dispersed phases too (`pairs`, `ud_lag`; MP5e, the
    /// N × N solve), 0: the arrowhead of drag with the liquid only.
    pub full: u32,
    /// α_k per cell of the dispersed phases.
    pub alpha: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// K_k V per cell.
    pub kv: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// The coupling of the time terms per cell (the virtual mass
    /// C_VM ρ_l α_l α_k V/Δt); empty: none.
    pub kv_time: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// The diagonals of the rows of the dispersed phases.
    pub diag_d: [Raw3; crate::twofluid::MAX_DISP],
    /// The solved velocities of the dispersed phases (in and out).
    pub ud: [Raw3; crate::twofluid::MAX_DISP],
    /// d, d^s, d^C of the dispersed phases (V/a without α in, D out).
    pub d_d: [[Raw<f64>; 3]; crate::twofluid::MAX_DISP],
    /// The diagonals of the liquid rows.
    pub diag_l: Raw3,
    /// The solved liquid velocity (in and out).
    pub ul: Raw3,
    /// The liquid velocity of the rows of the dispersed phases.
    pub ul_lag: Raw3,
    /// d, d^s, d^C of the liquid (as `d_d`).
    pub d_l: [Raw<f64>; 3],
    /// K V per cell of each pair of dispersed phases
    /// ([`crate::twofluid::pair_index`]; with `full`).
    pub pairs: [Raw<f64>; crate::twofluid::MAX_PAIRS],
    /// The velocities of the dispersed phases in the sources of each
    /// other's rows (with `full`).
    pub ud_lag: [Raw3; crate::twofluid::MAX_DISP],
}

/// The partial elimination of the drag of cell `c`
/// ([`crate::twofluid::eliminate_many`],
/// [`crate::twofluid::eliminate_d_many`]); with one dispersed phase the
/// pair of [`crate::twofluid::eliminate`] and
/// [`crate::twofluid::eliminate_d`], bit for bit.
pub struct TwoFluidEliminate;
impl Entry for TwoFluidEliminate {
    type Args = TwoFluidElimArgs;
    const NAME: &'static str = "two_fluid_eliminate";
    #[inline(always)]
    #[allow(clippy::needless_range_loop)]
    unsafe fn run(c: usize, a: &TwoFluidElimArgs) {
        use crate::twofluid::{
            MAX_DISP, MAX_PAIRS, eliminate_d_full, eliminate_d_many, eliminate_full, eliminate_many,
        };
        // SAFETY: guaranteed by the caller.
        unsafe {
            let nd = (a.nd as usize).min(MAX_DISP);
            let v = a.m.volume.read(c);
            let full = a.full != 0;
            let mut pk = [0.0; MAX_PAIRS];
            if full {
                for p in 0..(nd * (nd - 1) / 2).min(MAX_PAIRS) {
                    pk[p] = a.pairs[p].read(c);
                }
            }
            // (the drag K V and the virtual mass's coupling of the time
            // terms; d^s carries the added inertia too, see
            // twofluid::momentum)
            let mut kv = [0.0; MAX_DISP];
            let mut kt = [0.0; MAX_DISP];
            let mut al = [0.0; MAX_DISP];
            for k in 0..nd {
                kv[k] = a.kv[k].read(c);
                kt[k] = kv[k];
                if a.kv_time[k].len != 0 {
                    kt[k] += a.kv_time[k].read(c);
                }
                al[k] = a.alpha[k].read(c);
            }
            for comp in 0..3 {
                let pick = |r: Raw3| match comp {
                    0 => r.x,
                    1 => r.y,
                    _ => r.z,
                };
                let mut ad = [0.0; MAX_DISP];
                let mut ud = [0.0; MAX_DISP];
                for k in 0..nd {
                    ad[k] = pick(a.diag_d[k]).read(c);
                    ud[k] = pick(a.ud[k]).read(c);
                }
                let (o, l) = if full {
                    let mut lag = [0.0; MAX_DISP];
                    for k in 0..nd {
                        lag[k] = pick(a.ud_lag[k]).read(c);
                    }
                    eliminate_full(
                        nd,
                        &kt,
                        &pk,
                        &ad,
                        pick(a.diag_l).read(c),
                        &ud,
                        pick(a.ul).read(c),
                        pick(a.ul_lag).read(c),
                        &lag,
                    )
                } else {
                    eliminate_many(
                        nd,
                        &kt,
                        &ad,
                        pick(a.diag_l).read(c),
                        &ud,
                        pick(a.ul).read(c),
                        pick(a.ul_lag).read(c),
                    )
                };
                for k in 0..nd {
                    *pick(a.ud[k]).out().add(c) = o[k];
                }
                *pick(a.ul).out().add(c) = l;
            }
            for i in 0..3 {
                let mut dd = [0.0; MAX_DISP];
                for k in 0..nd {
                    dd[k] = a.d_d[k][i].read(c);
                }
                let (o, l) = if full {
                    eliminate_d_full(nd, v, &kt, &pk, &al, &dd, a.d_l[i].read(c))
                } else {
                    eliminate_d_many(nd, v, &kt, &al, &dd, a.d_l[i].read(c))
                };
                for k in 0..nd {
                    *a.d_d[k][i].out().add(c) = o[k];
                }
                *a.d_l[i].out().add(c) = l;
            }
        }
    }
}

/// Arguments of [`TwoFluidBlend`] (MP5e: the continuity shares of all
/// phases and the drag between dispersed phases).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TwoFluidBlendArgs {
    /// Mesh.
    pub m: Mesh,
    /// The number of dispersed phases (1 to `MAX_DISP`).
    pub nd: u32,
    /// Padding to 8 bytes.
    pub pad: u32,
    /// The fraction from which a phase starts to be continuous.
    pub a0: f64,
    /// The fraction from which a phase is fully continuous.
    pub a1: f64,
    /// α_k per cell of the dispersed phases.
    pub alpha: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// The velocities of the dispersed phases (the slip of the pairs).
    pub ud: [Raw3; crate::twofluid::MAX_DISP],
    /// The constants of each dispersed phase (`rho_g`, `mu_g`, `d`,
    /// `sigma` of the phase).
    pub k: [crate::twofluid::Constants<f64>; crate::twofluid::MAX_DISP],
    /// The share of each dispersed phase per cell (output).
    pub share: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// The share of the liquid per cell (output).
    pub share_l: Raw<f64>,
    /// K V of each pair of dispersed phases per cell (output; empty: not
    /// wanted).
    pub pairs: [Raw<f64>; crate::twofluid::MAX_PAIRS],
}

/// The continuity shares of all phases of cell `c`
/// ([`crate::twofluid::blend_shares`]) and the drag K V of each pair of
/// dispersed phases ([`crate::twofluid::pair_drag`]).
pub struct TwoFluidBlend;
impl Entry for TwoFluidBlend {
    type Args = TwoFluidBlendArgs;
    const NAME: &'static str = "two_fluid_blend";
    #[inline(always)]
    // max then min, not clamp: a NaN fraction gives 0, and no panic path
    // in the device code.
    #[allow(clippy::needless_range_loop, clippy::manual_clamp)]
    unsafe fn run(c: usize, a: &TwoFluidBlendArgs) {
        use crate::twofluid::{MAX_DISP, blend_shares, pair_drag, pair_index};
        // SAFETY: guaranteed by the caller.
        unsafe {
            let nd = (a.nd as usize).min(MAX_DISP);
            let mut al = [0.0; MAX_DISP];
            for k in 0..nd {
                al[k] = a.alpha[k].read(c);
            }
            let s = blend_shares(nd, &al, a.a0, a.a1);
            for k in 0..nd {
                *a.share[k].out().add(c) = s[k];
            }
            *a.share_l.out().add(c) = s[nd];
            if a.pairs[0].len == 0 {
                return;
            }
            let v = a.m.volume.read(c);
            for k in 0..nd {
                let uk = [a.ud[k].x.read(c), a.ud[k].y.read(c), a.ud[k].z.read(c)];
                for m in (k + 1)..nd {
                    let um = [a.ud[m].x.read(c), a.ud[m].y.read(c), a.ud[m].z.read(c)];
                    let r = [uk[0] - um[0], uk[1] - um[1], uk[2] - um[2]];
                    let ur = foehncraft_core::math::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
                    let ak = al[k].max(0.0).min(1.0);
                    let am = al[m].max(0.0).min(1.0);
                    let kk = pair_drag(&a.k[k], ak, s[k], &a.k[m], am, s[m], ur);
                    *a.pairs[pair_index(nd, k, m)].out().add(c) = kk * v;
                }
            }
        }
    }
}

/// Arguments of [`TwoFluidTransport`] (MP5a: the bounded transport of the
/// fractions of up to [`crate::twofluid::MAX_DISP`] dispersed phases).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TwoFluidTransportArgs {
    /// Mesh.
    pub m: Mesh,
    /// The number of dispersed phases (1 to `MAX_DISP`).
    pub nd: u32,
    /// The face scheme ([`crate::twofluid::TRANSPORT_VAN_LEER`] …).
    pub scheme: u32,
    /// α_k per cell of the dispersed phases.
    pub alpha: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// ∇α_k per cell.
    pub grad: [Raw3; crate::twofluid::MAX_DISP],
    /// α_k of the inflow per boundary face.
    pub alpha_b: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// The mass flux of each dispersed phase per face (kg/s).
    pub mass: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// 1/ρ_k of the dispersed phases.
    pub inv_rho: [f64; crate::twofluid::MAX_DISP],
    /// The mass flux of the liquid per face.
    pub mass_l: Raw<f64>,
    /// 1/ρ_l.
    pub inv_rho_l: f64,
    /// The mixture volume flux j per face (m³/s).
    pub mix: Raw<f64>,
    /// The volume flux G_k of each fraction per face (out).
    pub out: [Raw<f64>; crate::twofluid::MAX_DISP],
}

/// The fluxes of the fractions of all dispersed phases through face `f`
/// ([`crate::twofluid::transport_interior`],
/// [`crate::twofluid::transport_boundary`]).
pub struct TwoFluidTransport;
impl Entry for TwoFluidTransport {
    type Args = TwoFluidTransportArgs;
    const NAME: &'static str = "two_fluid_transport";
    #[inline(always)]
    #[allow(clippy::needless_range_loop)]
    unsafe fn run(f: usize, a: &TwoFluidTransportArgs) {
        use crate::twofluid::{MAX_DISP, transport_boundary, transport_interior};
        // SAFETY: guaranteed by the caller.
        unsafe {
            let nd = (a.nd as usize).min(MAX_DISP);
            let ni = a.m.n_interior as usize;
            let p = a.m.owner.read(f) as usize;
            let mut phi = [0.0; MAX_DISP];
            let mut ap = [0.0; MAX_DISP];
            for k in 0..nd {
                phi[k] = a.mass[k].read(f) * a.inv_rho[k];
                ap[k] = a.alpha[k].read(p);
            }
            let phi_l = a.mass_l.read(f) * a.inv_rho_l;
            let j = a.mix.read(f);
            let g = if f >= ni {
                let mut ab = [0.0; MAX_DISP];
                for k in 0..nd {
                    ab[k] = a.alpha_b[k].read(f - ni);
                }
                transport_boundary(nd, &ap, &ab, &phi, phi_l, j)
            } else {
                let n = a.m.neighbour.read(f) as usize;
                let cc = a.m.cell_centroid.v();
                let topo = a.m.topo();
                let xp = cc.at(p);
                let xn = fv::neighbour_centroid(f, n, &topo, &cc, &a.m.shift.v());
                let d = [xn[0] - xp[0], xn[1] - xp[1], xn[2] - xp[2]];
                let mut an = [0.0; MAX_DISP];
                let mut sp = [0.0; MAX_DISP];
                let mut sn = [0.0; MAX_DISP];
                for k in 0..nd {
                    an[k] = a.alpha[k].read(n);
                    let gr = a.grad[k].v();
                    let (gp, gn) = (gr.at(p), crate::vof::across(f, n, &topo, &gr));
                    sp[k] = gp[0] * d[0] + gp[1] * d[1] + gp[2] * d[2];
                    sn[k] = gn[0] * d[0] + gn[1] * d[1] + gn[2] * d[2];
                }
                transport_interior(nd, a.scheme, &ap, &an, &sp, &sn, &phi, phi_l, j)
            };
            for k in 0..nd {
                *a.out[k].out().add(f) = g[k];
            }
        }
    }
}

/// Arguments of the boiling entries (L3 MP4, [`crate::boiling`]).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct BoilingArgs {
    /// Mesh.
    pub m: Mesh,
    /// The constants of the boiling.
    pub k: crate::boiling::Constants<f64>,
    /// The time step (s).
    pub dt: f64,
    /// The near-wall cell, area (m²), wall distance of the cell centre (m)
    /// and heat flux (W/m²) per heated wall face (slot).
    pub slot_cell: Raw<u32>,
    /// See `slot_cell`.
    pub slot_area: Raw<f64>,
    /// See `slot_cell`.
    pub slot_y: Raw<f64>,
    /// See `slot_cell`.
    pub slot_q: Raw<f64>,
    /// Liquid and vapour temperatures per cell.
    pub t_l: Raw<f64>,
    /// See `t_l`.
    pub t_g: Raw<f64>,
    /// k of the liquid's turbulence per cell.
    pub tk: Raw<f64>,
    /// Outputs per slot: T_w, the liquid's wall heat (W), the vapour made
    /// (kg/s), q_e (W/m²) and the bubble area fraction.
    pub t_w: Raw<f64>,
    /// See `t_w`.
    pub q_l: Raw<f64>,
    /// See `t_w`.
    pub m_e: Raw<f64>,
    /// See `t_w`.
    pub q_e: Raw<f64>,
    /// See `t_w`.
    pub area: Raw<f64>,
    /// The vapour's wall heat per slot (W, the dry part of the wall).
    pub q_g: Raw<f64>,
    /// The near-wall cells (ascending) and the start of their slots.
    pub wcell: Raw<u32>,
    /// See `wcell`.
    pub wptr: Raw<u32>,
    /// The liquid's wall heat (W/m³) and the wall vapour (kg/(m³ s)) per
    /// cell (out of [`BoilingWallCells`], into [`BoilingCells`]).
    pub q_wall: Raw<f64>,
    /// See `q_wall`.
    pub m_wall: Raw<f64>,
    /// The vapour's wall heat per cell (W/m³).
    pub q_wall_g: Raw<f64>,
    /// α* per cell.
    pub alpha: Raw<f64>,
    /// Liquid and gas velocities.
    pub ul: Raw3,
    /// See `ul`.
    pub ug: Raw3,
    /// Outputs per cell: α_g of the new level, the bubble diameter, Γ_i,
    /// Γ, H_l, H_g.
    pub alpha_out: Raw<f64>,
    /// See `alpha_out`.
    pub diam: Raw<f64>,
    /// See `alpha_out`.
    pub gamma_i: Raw<f64>,
    /// See `alpha_out`.
    pub gamma: Raw<f64>,
    /// See `alpha_out`.
    pub h_l: Raw<f64>,
    /// See `alpha_out`.
    pub h_g: Raw<f64>,
    /// S_u, S_p of the liquid and the vapour and both heat capacities
    /// ([`crate::boiling::energy_sources`]).
    pub su_l: Raw<f64>,
    /// See `su_l`.
    pub sp_l: Raw<f64>,
    /// See `su_l`.
    pub su_g: Raw<f64>,
    /// See `su_l`.
    pub sp_g: Raw<f64>,
    /// See `su_l`.
    pub cap_l: Raw<f64>,
    /// See `su_l`.
    pub cap_g: Raw<f64>,
    /// The continuity source −V Γ (1/ρ_g − 1/ρ_l) per cell (m³/s).
    pub src: Raw<f64>,
}

/// The heat flux partitioning of heated wall slot `i`
/// ([`crate::boiling::wall_split`]).
pub struct BoilingWall;
impl Entry for BoilingWall {
    type Args = BoilingArgs;
    const NAME: &'static str = "boiling_wall";
    #[inline(always)]
    unsafe fn run(i: usize, a: &BoilingArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let c = a.slot_cell.read(i) as usize;
            let w = crate::boiling::WallIn {
                q_w: a.slot_q.read(i),
                t_p: a.t_l.read(c),
                k: a.tk.read(c),
                y: a.slot_y.read(i),
                alpha: a.alpha.read(c),
                t_g: a.t_g.read(c),
            };
            let s = crate::boiling::wall_split(&a.k, &w);
            let ar = a.slot_area.read(i);
            *a.t_w.out().add(i) = s.t_w;
            *a.q_l.out().add(i) = (s.q_c + s.q_q) * ar;
            *a.m_e.out().add(i) = s.m_e * ar;
            *a.q_e.out().add(i) = s.q_e;
            *a.area.out().add(i) = s.area;
            *a.q_g.out().add(i) = s.q_g * ar;
        }
    }
}

/// The wall heat and vapour of near-wall cell `j` per unit volume: the sum
/// over its heated slots, written at the cell.
pub struct BoilingWallCells;
impl Entry for BoilingWallCells {
    type Args = BoilingArgs;
    const NAME: &'static str = "boiling_wall_cells";
    #[inline(always)]
    unsafe fn run(j: usize, a: &BoilingArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let c = a.wcell.read(j) as usize;
            let (lo, hi) = (a.wptr.read(j) as usize, a.wptr.read(j + 1) as usize);
            let mut q = 0.0;
            let mut m = 0.0;
            let mut qg = 0.0;
            let mut s = lo;
            while s < hi {
                q += a.q_l.read(s);
                m += a.m_e.read(s);
                qg += a.q_g.read(s);
                s += 1;
            }
            let v = a.m.volume.read(c);
            *a.q_wall.out().add(c) = q / v;
            *a.m_wall.out().add(c) = m / v;
            *a.q_wall_g.out().add(c) = qg / v;
        }
    }
}

/// The phase change and the energy sources of cell `c`
/// ([`crate::boiling::phase_change`], [`crate::boiling::energy_sources`]).
pub struct BoilingCells;
impl Entry for BoilingCells {
    type Args = BoilingArgs;
    const NAME: &'static str = "boiling_cells";
    #[inline(always)]
    unsafe fn run(c: usize, a: &BoilingArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (ul, ug) = (a.ul.v().at(c), a.ug.v().at(c));
            let r = [ug[0] - ul[0], ug[1] - ul[1], ug[2] - ul[2]];
            let slip = foehncraft_core::Real::sqrt_of(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
            let (tl, tg) = (a.t_l.read(c), a.t_g.read(c));
            let mw = a.m_wall.read(c);
            let o = crate::boiling::phase_change(&a.k, a.alpha.read(c), tl, tg, slip, mw, a.dt);
            let e =
                crate::boiling::energy_sources(&a.k, &o, a.q_wall.read(c), a.q_wall_g.read(c), mw);
            let v = a.m.volume.read(c);
            *a.alpha_out.out().add(c) = o.alpha;
            *a.diam.out().add(c) = o.d;
            *a.gamma_i.out().add(c) = o.gamma_i;
            *a.gamma.out().add(c) = o.gamma;
            *a.h_l.out().add(c) = o.h_l;
            *a.h_g.out().add(c) = o.h_g;
            *a.su_l.out().add(c) = e[0];
            *a.sp_l.out().add(c) = e[1];
            *a.su_g.out().add(c) = e[2];
            *a.sp_g.out().add(c) = e[3];
            *a.cap_l.out().add(c) = e[4];
            *a.cap_g.out().add(c) = e[5];
            *a.src.out().add(c) = -v * o.gamma * (1.0 / a.k.rho_g - 1.0 / a.k.rho_l);
        }
    }
}

/// Arguments of the entries of the full enthalpy of the two-fluid model
/// (L3 MP5c, [`crate::twofluid_energy`]). The single arrays are those of
/// the phase of the launch (`phase`); the exchange reads all phases.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct TwoFluidEnergyArgs {
    /// Mesh.
    pub m: Mesh,
    /// The time step (s).
    pub dt: f64,
    /// The residual fraction of the heat capacities.
    pub alpha_min: f64,
    /// The number of dispersed phases.
    pub nd: u32,
    /// The dispersed phase of the phase change (`u32::MAX`: none).
    pub pc: u32,
    /// The constants of the phase of the launch, of the liquid and of each
    /// dispersed phase.
    pub phase: crate::twofluid_energy::PhaseConst,
    /// See `phase`.
    pub liquid: crate::twofluid_energy::PhaseConst,
    /// See `phase`.
    pub disp: [crate::twofluid_energy::PhaseConst; crate::twofluid::MAX_DISP],
    /// The pressure of the solver per cell and the part it lacks of the
    /// absolute pressure (p_op + ρ_l g·x).
    pub p: Raw<f64>,
    /// See `p`.
    pub p_base: Raw<f64>,
    /// T, α per cell, α_f per face, the mass flux per face of the phase.
    pub t: Raw<f64>,
    /// See `t`.
    pub alpha: Raw<f64>,
    /// See `t`.
    pub alpha_f: Raw<f64>,
    /// See `t`.
    pub mass: Raw<f64>,
    /// ρ of the phase per cell now and one step before.
    pub rho: Raw<f64>,
    /// See `rho`.
    pub rho_old: Raw<f64>,
    /// Out of [`TwoFluidEnergyDensity`] (empty: not wanted): ψ = ∂ρ/∂p
    /// of the phase per cell.
    pub psi: Raw<f64>,
    /// The pressure matrix whose diagonal [`TwoFluidEnergyStorage`] adds
    /// to.
    pub val: Raw<f64>,
    /// Wall heat into the phase per cell (W/m³; empty: none).
    pub q_wall: Raw<f64>,
    /// Out: the heat-capacity flux c_p α_f ṁ ρ_up/ρ_ref per face.
    pub conv: Raw<f64>,
    /// Out: the volume source S per cell (1/s).
    pub dalpha: Raw<f64>,
    /// In and out: the continuity source −V Σ S per cell (m³/s).
    pub src: Raw<f64>,
    /// The heat sources of the phase change per cell (W/m³ and W/(m³ K);
    /// empty: none): out of [`TwoFluidEnergyChange`] for the vapour (`qsu`,
    /// `qsp`) and the liquid (`qsu_l`, `qsp_l`), into
    /// [`TwoFluidEnergyCapacity`] as `qsu`, `qsp` of its phase.
    pub qsu: Raw<f64>,
    /// See `qsu`.
    pub qsp: Raw<f64>,
    /// See `qsu`.
    pub qsu_l: Raw<f64>,
    /// See `qsu`.
    pub qsp_l: Raw<f64>,
    /// Out: the vapour made per volume Γ (kg/(m³ s)) and α_g of the new
    /// level of the phase change.
    pub gamma: Raw<f64>,
    /// See `gamma`.
    pub alpha_out: Raw<f64>,
    /// Out: S_u, S_p per unit capacity and the capacity per cell.
    pub su: Raw<f64>,
    /// See `su`.
    pub sp: Raw<f64>,
    /// See `su`.
    pub cap: Raw<f64>,
    /// The liquid's temperature, capacity, density and velocity.
    pub t_l: Raw<f64>,
    /// See `t_l`.
    pub cap_l: Raw<f64>,
    /// See `t_l`.
    pub rho_l: Raw<f64>,
    /// See `t_l`.
    pub u_l: Raw3,
    /// Per dispersed phase: temperature, capacity, fraction and velocity.
    pub t_d: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// See `t_d`.
    pub cap_d: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// See `t_d`.
    pub alpha_d: [Raw<f64>; crate::twofluid::MAX_DISP],
    /// See `t_d`.
    pub u_d: [Raw3; crate::twofluid::MAX_DISP],
    /// The pressure correction p′ of the solver per cell (Pa), into
    /// [`TwoFluidEnergyCorrect`].
    pub dp: Raw<f64>,
}

/// The density of the phase in cell `c` ([`crate::twofluid_energy::density`]).
pub struct TwoFluidEnergyDensity;
impl Entry for TwoFluidEnergyDensity {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_density";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidEnergyArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let p = a.p_base.read(c) + a.p.read(c);
            let t = a.t.read(c);
            *a.rho.out().add(c) = crate::twofluid_energy::density(&a.phase, p, t);
            if a.psi.len > 0 {
                *a.psi.out().add(c) = crate::twofluid_energy::compressibility(&a.phase, p, t);
            }
        }
    }
}

/// The volume source S = −(α/ρ) Dρ/Dt of the phase in cell `c`, added
/// to the continuity source (`src` −= V S).
pub struct TwoFluidEnergyVolume;
impl Entry for TwoFluidEnergyVolume {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_volume";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidEnergyArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let ni = a.m.n_interior as usize;
            let rp = a.rho.read(c);
            let inv = 1.0 / a.phase.rho_ref;
            let (lo, hi) = (
                a.m.cell_ptr.read(c) as usize,
                a.m.cell_ptr.read(c + 1) as usize,
            );
            let mut g = 0.0;
            let mut k = lo;
            while k < hi {
                let (f, is_nb) = crate::unpack_face(a.m.cell_faces.read(k));
                // the volume flux of the phase out of the cell
                let q = a.alpha_f.read(f) * a.mass.read(f) * inv;
                let q = if is_nb { -q } else { q };
                if f < ni && q < 0.0 {
                    let o = if is_nb {
                        a.m.owner.read(f)
                    } else {
                        a.m.neighbour.read(f)
                    } as usize;
                    g += q * (a.rho.read(o) - rp);
                }
                k += 1;
            }
            let v = a.m.volume.read(c);
            // α u·∇ρ ≈ (1/V) Σ_f q_f (ρ_up − ρ_P): outflow faces carry ρ_P
            let conv = g / v;
            let s = -(a.alpha.read(c).max(0.0) * (rp - a.rho_old.read(c)) / a.dt + conv) / rp;
            *a.dalpha.out().add(c) = s;
            *a.src.out().add(c) = a.src.read(c) - v * s;
        }
    }
}

/// The storage of the pressure in the density of the phase in cell `c`:
/// α ψ V/(ρ Δt) added to the diagonal of the volume continuity (the time
/// term of the density implicit in the pressure correction).
pub struct TwoFluidEnergyStorage;
impl Entry for TwoFluidEnergyStorage {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_storage";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidEnergyArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let at = a.val.out().add(a.m.layout().pos(c, 0));
            let v = a.m.volume.read(c);
            *at += a.alpha.read(c).max(0.0) * a.psi.read(c) * v / (a.rho.read(c) * a.dt);
        }
    }
}

/// The volume source of the phase in cell `c` after the pressure
/// correction p′ (`pc`): S − α ψ p′/(ρ Δt), the density linear in p′ as
/// the storage on the diagonal held it, into `dalpha` and `src` (CV2: the
/// fractions take the volume the corrected fluxes carry).
pub struct TwoFluidEnergyCorrect;
impl Entry for TwoFluidEnergyCorrect {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_correct";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidEnergyArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let v = a.m.volume.read(c);
            let ds =
                -a.alpha.read(c).max(0.0) * a.psi.read(c) * a.dp.read(c) / (a.rho.read(c) * a.dt);
            *a.dalpha.out().add(c) = a.dalpha.read(c) + ds;
            *a.src.out().add(c) = a.src.read(c) - v * ds;
        }
    }
}

/// The heat-capacity flux of the phase through face `f`.
pub struct TwoFluidEnergyFaces;
impl Entry for TwoFluidEnergyFaces {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_faces";
    #[inline(always)]
    unsafe fn run(f: usize, a: &TwoFluidEnergyArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let m = a.mass.read(f);
            let ni = a.m.n_interior as usize;
            let up = if f < ni && m < 0.0 {
                a.m.neighbour.read(f)
            } else {
                a.m.owner.read(f)
            } as usize;
            *a.conv.out().add(f) =
                a.phase.cp * a.alpha_f.read(f) * m * (a.rho.read(up) / a.phase.rho_ref);
        }
    }
}

/// The heat capacity α ρ c_p (with the residual fraction) of the phase in
/// cell `c` and its sources per unit capacity: the wall heat.
pub struct TwoFluidEnergyCapacity;
impl Entry for TwoFluidEnergyCapacity {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_capacity";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidEnergyArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let cap = a.alpha.read(c).max(a.alpha_min) * a.rho.read(c) * a.phase.cp;
            *a.cap.out().add(c) = cap;
            let mut q = if a.q_wall.len > 0 {
                a.q_wall.read(c)
            } else {
                0.0
            };
            let mut qp = 0.0;
            if a.qsu.len > 0 {
                q += a.qsu.read(c);
                qp = a.qsp.read(c);
            }
            *a.su.out().add(c) = q / cap;
            *a.sp.out().add(c) = qp / cap;
        }
    }
}

/// The phase change of the vapour (the phase of the launch) in cell `c` at
/// the local saturation temperature ([`crate::twofluid_energy::phase_change`]):
/// α_g of the new level, Γ, the heat sources of both temperatures towards
/// T_sat (mass leaves a phase at its own enthalpy and arrives at
/// saturation, MP4) and the continuity source −V Γ (1/ρ_g − 1/ρ_l).
pub struct TwoFluidEnergyChange;
impl Entry for TwoFluidEnergyChange {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_change";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidEnergyArgs) {
        use crate::twofluid_energy as te;
        // SAFETY: guaranteed by the caller.
        unsafe {
            let p = a.p_base.read(c) + a.p.read(c);
            let (ul, ug) = (a.u_l.v().at(c), a.u_d[0].v().at(c));
            let r = [ug[0] - ul[0], ug[1] - ul[1], ug[2] - ul[2]];
            let slip = foehncraft_core::math::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
            let rl = a.rho_l.read(c);
            let (hl, hg) = te::sides(&a.liquid, &a.phase, rl, 1.0, slip);
            let rg = a.rho.read(c);
            let o = te::phase_change(
                &a.liquid,
                &a.phase,
                p,
                a.alpha.read(c),
                a.t_l.read(c),
                a.t.read(c),
                hl,
                hg,
                rg,
                a.dt,
            );
            let to_l = (-o.gamma).max(0.0);
            let to_g = o.gamma.max(0.0);
            let al = o.h_l + to_l * a.liquid.cp;
            let ag = o.h_g + to_g * a.phase.cp;
            *a.alpha_out.out().add(c) = o.alpha;
            *a.gamma.out().add(c) = o.gamma;
            *a.qsu_l.out().add(c) = al * o.t_sat;
            *a.qsp_l.out().add(c) = -al;
            *a.qsu.out().add(c) = ag * o.t_sat;
            *a.qsp.out().add(c) = -ag;
            let v = a.m.volume.read(c);
            *a.src.out().add(c) = a.src.read(c) - v * o.gamma * (1.0 / rg - 1.0 / rl);
        }
    }
}

/// The implicit heat exchange of all dispersed phases with the liquid in
/// cell `c` ([`crate::twofluid_energy::exchange`]); the temperatures in
/// place.
pub struct TwoFluidEnergyExchange;
impl Entry for TwoFluidEnergyExchange {
    type Args = TwoFluidEnergyArgs;
    const NAME: &'static str = "two_fluid_energy_exchange";
    #[inline(always)]
    #[allow(clippy::needless_range_loop)]
    unsafe fn run(c: usize, a: &TwoFluidEnergyArgs) {
        use crate::twofluid::MAX_DISP;
        use crate::twofluid_energy as te;
        // SAFETY: guaranteed by the caller.
        unsafe {
            let nd = (a.nd as usize).min(MAX_DISP);
            let ul = a.u_l.v().at(c);
            let rl = a.rho_l.read(c);
            let mut t = [0.0; MAX_DISP];
            let mut cap = [0.0; MAX_DISP];
            let mut h = [0.0; MAX_DISP];
            for k in 0..nd {
                t[k] = a.t_d[k].read(c);
                cap[k] = a.cap_d[k].read(c);
                if k as u32 != a.pc {
                    let u = a.u_d[k].v().at(c);
                    let r = [u[0] - ul[0], u[1] - ul[1], u[2] - ul[2]];
                    let slip = foehncraft_core::math::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
                    let (hl, hk) = te::sides(&a.liquid, &a.disp[k], rl, a.alpha_d[k].read(c), slip);
                    h[k] = te::series(hl, hk);
                }
            }
            let mut tl = a.t_l.read(c);
            te::exchange(
                a.dt,
                &mut tl,
                a.cap_l.read(c),
                &mut t[..nd],
                &cap[..nd],
                &h[..nd],
            );
            *a.t_l.out().add(c) = tl;
            for k in 0..nd {
                *a.t_d[k].out().add(c) = t[k];
            }
        }
    }
}

/// The arguments of the cavitation entries of the two-fluid model (step
/// 36, CV1, [`crate::cavitation`]): the vapour phase (`phase`) and the
/// liquid.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct TwoFluidCavitationArgs {
    /// Mesh.
    pub m: Mesh,
    /// The time step (s).
    pub dt: f64,
    /// The constants of cavitation.
    pub cav: crate::cavitation::CavitationConst,
    /// The constants of the liquid and of the vapour phase.
    pub liquid: crate::twofluid_energy::PhaseConst,
    /// See `liquid`.
    pub phase: crate::twofluid_energy::PhaseConst,
    /// The pressure of the solver and the part it lacks of the absolute
    /// pressure per cell.
    pub p: Raw<f64>,
    /// See `p`.
    pub p_base: Raw<f64>,
    /// α of the vapour and of the liquid per cell.
    pub alpha: Raw<f64>,
    /// See `alpha`.
    pub alpha_l: Raw<f64>,
    /// T of the vapour and of the liquid per cell.
    pub t: Raw<f64>,
    /// See `t`.
    pub t_l: Raw<f64>,
    /// ρ of the vapour and of the liquid per cell.
    pub rho: Raw<f64>,
    /// See `rho`.
    pub rho_l: Raw<f64>,
    /// Bubbles per volume (1/m³); in and out of [`TwoFluidCavitationSize`].
    pub number: Raw<f64>,
    /// The volume flux F = ṁ_v/ρ_ref of the vapour's velocity per face
    /// (m³/s).
    pub flux: Raw<f64>,
    /// The bubbles per volume of the inflow per boundary face (< 0: the
    /// face's cell value).
    pub inflow: Raw<f64>,
    /// The pressure matrix whose diagonal [`TwoFluidCavitationDiagonal`]
    /// adds to.
    pub val: Raw<f64>,
    /// Out: Γ (kg/(m³ s)), Δt Γ/ρ_v, the diagonal V (1/ρ_v − 1/ρ_l)
    /// (−∂Γ/∂p) (m³/(s Pa)) and the diameter per cell.
    pub gamma: Raw<f64>,
    /// See `gamma`.
    pub dalpha: Raw<f64>,
    /// See `gamma`.
    pub diag: Raw<f64>,
    /// See `gamma`.
    pub diam: Raw<f64>,
    /// In and out: the continuity source per cell (m³/s), −V Γ (1/ρ_v −
    /// 1/ρ_l) added.
    pub src: Raw<f64>,
    /// Out: the heat sources su + sp T (W/m³) of the vapour and the liquid.
    pub qsu: Raw<f64>,
    /// See `qsu`.
    pub qsp: Raw<f64>,
    /// See `qsu`.
    pub qsu_l: Raw<f64>,
    /// See `qsu`.
    pub qsp_l: Raw<f64>,
    /// Out of [`TwoFluidCavitationNumber`]: the number density after the
    /// sub-step.
    pub number_new: Raw<f64>,
    /// The pressure correction p′ of the solver per cell (Pa), into
    /// [`TwoFluidCavitationCorrect`].
    pub dp: Raw<f64>,
}

/// The rate of cavitation in cell `c` at the current pressure
/// ([`crate::cavitation::rate`]): Γ, its volume source and diagonal, and
/// the heat sources of the mass transfer.
pub struct TwoFluidCavitationRate;
impl Entry for TwoFluidCavitationRate {
    type Args = TwoFluidCavitationArgs;
    const NAME: &'static str = "two_fluid_cavitation_rate";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidCavitationArgs) {
        use crate::cavitation as cv;
        // SAFETY: guaranteed by the caller.
        unsafe {
            let p = a.p_base.read(c) + a.p.read(c);
            let (tl, tg) = (a.t_l.read(c), a.t.read(c));
            let (rv, rl) = (a.rho.read(c), a.rho_l.read(c));
            let alpha = a.alpha.read(c);
            let pv = cv::vapour_pressure(&a.cav, tl);
            let alpha_l = a.alpha_l.read(c);
            let r = cv::rate(
                &a.cav,
                p,
                pv,
                alpha,
                alpha_l,
                a.number.read(c),
                rv,
                rl,
                a.dt,
            );
            let r = cv::thermal_bound(&a.cav, r, p, tl, alpha_l, rl, a.liquid.cp, a.dt);
            let (ts, hfg) = cv::interface(&a.cav, tl, pv);
            // the vapour side of the interface: Nu_in k_g/d per area
            let hg = a.phase.nu_in * a.phase.k / r.d * r.area;
            let (sul, spl, sug, spg) =
                cv::heat(r.gamma, ts, hfg, tl, tg, a.liquid.cp, a.phase.cp, hg);
            let v = a.m.volume.read(c);
            let kappa = 1.0 / rv - 1.0 / rl;
            *a.gamma.out().add(c) = r.gamma;
            *a.dalpha.out().add(c) = a.dt * r.gamma / rv;
            *a.diag.out().add(c) = v * kappa * r.dgdp;
            *a.diam.out().add(c) = r.d;
            *a.src.out().add(c) = a.src.read(c) - v * r.gamma * kappa;
            *a.qsu_l.out().add(c) = sul;
            *a.qsp_l.out().add(c) = spl;
            *a.qsu.out().add(c) = sug;
            *a.qsp.out().add(c) = spg;
        }
    }
}

/// The rate of cell `c` after the pressure correction p′
/// ([`crate::cavitation::corrected`]): Γ, Δt Γ/ρ_v, the continuity source
/// and the heat sources of the rate that the pressure equation held, from
/// the same inputs as [`TwoFluidCavitationRate`] (the pressure before the
/// correction) and `pc`.
pub struct TwoFluidCavitationCorrect;
impl Entry for TwoFluidCavitationCorrect {
    type Args = TwoFluidCavitationArgs;
    const NAME: &'static str = "two_fluid_cavitation_correct";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidCavitationArgs) {
        use crate::cavitation as cv;
        // SAFETY: guaranteed by the caller.
        unsafe {
            let p = a.p_base.read(c) + a.p.read(c);
            let (tl, tg) = (a.t_l.read(c), a.t.read(c));
            let (rv, rl) = (a.rho.read(c), a.rho_l.read(c));
            let (alpha, alpha_l) = (a.alpha.read(c), a.alpha_l.read(c));
            let pv = cv::vapour_pressure(&a.cav, tl);
            let r = cv::rate(
                &a.cav,
                p,
                pv,
                alpha,
                alpha_l,
                a.number.read(c),
                rv,
                rl,
                a.dt,
            );
            let r = cv::thermal_bound(&a.cav, r, p, tl, alpha_l, rl, a.liquid.cp, a.dt);
            let g = cv::corrected(&a.cav, &r, a.dp.read(c), alpha, alpha_l, rv, a.dt);
            let (ts, hfg) = cv::interface(&a.cav, tl, pv);
            let hg = a.phase.nu_in * a.phase.k / r.d * r.area;
            let (sul, spl, sug, spg) = cv::heat(g, ts, hfg, tl, tg, a.liquid.cp, a.phase.cp, hg);
            let v = a.m.volume.read(c);
            let kappa = 1.0 / rv - 1.0 / rl;
            *a.gamma.out().add(c) = g;
            *a.dalpha.out().add(c) = a.dt * g / rv;
            *a.src.out().add(c) = a.src.read(c) - v * (g - r.gamma) * kappa;
            *a.qsu_l.out().add(c) = sul;
            *a.qsp_l.out().add(c) = spl;
            *a.qsu.out().add(c) = sug;
            *a.qsp.out().add(c) = spg;
        }
    }
}

/// The rate's −∂(source)/∂p of cell `c` on the diagonal of the volume
/// continuity.
pub struct TwoFluidCavitationDiagonal;
impl Entry for TwoFluidCavitationDiagonal {
    type Args = TwoFluidCavitationArgs;
    const NAME: &'static str = "two_fluid_cavitation_diagonal";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidCavitationArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let at = a.val.out().add(a.m.layout().pos(c, 0));
            *at += a.diag.read(c);
        }
    }
}

/// The bubble size of cell `c` and the break-up of bubbles larger than
/// the cap ([`crate::cavitation::size`]): the number density in place.
pub struct TwoFluidCavitationSize;
impl Entry for TwoFluidCavitationSize {
    type Args = TwoFluidCavitationArgs;
    const NAME: &'static str = "two_fluid_cavitation_size";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidCavitationArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let (d, n) = crate::cavitation::size(&a.cav, a.alpha.read(c), a.number.read(c));
            *a.number.out().add(c) = n;
            *a.diam.out().add(c) = d;
        }
    }
}

/// One explicit sub-step `dt` of the number density in cell `c`,
/// conservative and upwind: n − (Δt/V) Σ_f F_f n_up, the inflow value at
/// the inlets (the same explicit form as the fractions, so that the size
/// α/n of a uniform cloud is kept).
pub struct TwoFluidCavitationNumber;
impl Entry for TwoFluidCavitationNumber {
    type Args = TwoFluidCavitationArgs;
    const NAME: &'static str = "two_fluid_cavitation_number";
    #[inline(always)]
    unsafe fn run(c: usize, a: &TwoFluidCavitationArgs) {
        // SAFETY: guaranteed by the caller.
        unsafe {
            let ni = a.m.n_interior as usize;
            let nc = a.number.read(c);
            let (lo, hi) = (
                a.m.cell_ptr.read(c) as usize,
                a.m.cell_ptr.read(c + 1) as usize,
            );
            let mut g = 0.0;
            let mut k = lo;
            while k < hi {
                let (f, is_nb) = crate::unpack_face(a.m.cell_faces.read(k));
                // the flux out of the cell
                let q = a.flux.read(f);
                let q = if is_nb { -q } else { q };
                if q > 0.0 {
                    g += q * nc;
                } else if f < ni {
                    let o = if is_nb {
                        a.m.owner.read(f)
                    } else {
                        a.m.neighbour.read(f)
                    } as usize;
                    g += q * a.number.read(o);
                } else {
                    let b = a.inflow.read(f - ni);
                    g += q * if b >= 0.0 { b } else { nc };
                }
                k += 1;
            }
            *a.number_new.out().add(c) = (nc - a.dt * g / a.m.volume.read(c)).max(0.0);
        }
    }
}

send_sync!(
    LinArgs,
    SgsInterfaceArgs,
    VofArgs,
    TwoFluidArgs,
    TwoFluidElimArgs,
    TwoFluidTransportArgs,
    BoilingArgs,
    TwoFluidEnergyArgs,
    TwoFluidCavitationArgs,
    VecArgs,
    PseudoArgs,
    BlockArgs,
    DotArgs,
    CloseArgs,
    ConstArgs,
    BoundaryValuesArgs,
    GradientArgs,
    LimiterArgs,
    MlpArgs,
    MassFluxArgs,
    MomentumFaceArgs,
    MomentumRowArgs,
    OperatorArgs,
    ResidualScaleArgs,
    UnaryArgs,
    PressureRowArgs,
    CorrectFluxArgs,
    CorrectVelocityArgs,
    NeighbourArgs,
    DeltaFluxArgs,
    ProductArgs,
    ScalarFaceArgs,
    ScalarRowArgs,
    ScalarScaleArgs,
    SstCellArgs,
    CurvatureArgs,
    QcrArgs,
    QuadGradArgs,
    KepsCellArgs,
    ZetaFCellArgs,
    TurbFaceArgs,
    WallFaceArgs,
    WallCellArgs,
    FloorArgs,
    ChangeArgs,
    PorousSinkArgs
);

/// Names of all entries (the PTX module has `flow_<name>` for each).
pub const NAMES: [&str; 140] = [
    Lincomb::NAME,
    ScaledDifference::NAME,
    SquaresAdd::NAME,
    ScaleVector::NAME,
    SchurDiagonal::NAME,
    Product::NAME,
    VertexBounds::NAME,
    MlpLimiter::NAME,
    PseudoCoefficient::NAME,
    Fill::NAME,
    Subtract::NAME,
    ScaleEntry::NAME,
    Pick::NAME,
    Put::NAME,
    PickAt::NAME,
    PutAt::NAME,
    BlockSumSq::NAME,
    BlockDot::NAME,
    BlockMinMax::NAME,
    BlockChange::NAME,
    PorousSink::NAME,
    BoundaryConstants::NAME,
    BoundaryValues::NAME,
    Gradient::NAME,
    Limiter::NAME,
    MassFlux::NAME,
    MomentumFaces::NAME,
    MomentumRows::NAME,
    MomentumOperator::NAME,
    ResidualScale::NAME,
    SetDiagonal::NAME,
    DiagonalInverse::NAME,
    NetOutflow::NAME,
    Throughflow::NAME,
    Courant::NAME,
    PressureFaces::NAME,
    CloseBackflow::NAME,
    PressureRows::NAME,
    AllSpeedRows::NAME,
    AllSpeedFluxes::NAME,
    AllSpeedFaces::NAME,
    AllSpeedMomentum::NAME,
    AllSpeedDensity::NAME,
    AllSpeedEnergy::NAME,
    CorrectFluxes::NAME,
    CorrectVelocity::NAME,
    NeighbourCorrection::NAME,
    DeltaFlux::NAME,
    Transpose::NAME,
    MatrixProduct::NAME,
    TransposedProduct::NAME,
    ScalarFaces::NAME,
    ScalarRows::NAME,
    ScalarScale::NAME,
    SstCells::NAME,
    StrainCells::NAME,
    ConvectiveDerivative::NAME,
    CurvatureCells::NAME,
    QcrCells::NAME,
    ExplicitStressFaces::NAME,
    QuadraticGradient::NAME,
    KepsCells::NAME,
    ZetaFCells::NAME,
    TurbFaces::NAME,
    ScalarTurbFaces::NAME,
    ScalarWallFaces::NAME,
    WallFaces::NAME,
    WallCells::NAME,
    Floor::NAME,
    Quotient::NAME,
    VofFaces::NAME,
    VofUpdate::NAME,
    VofOutflowRate::NAME,
    VofSmooth::NAME,
    VofGradient::NAME,
    VofCurvature::NAME,
    VofContact::NAME,
    VofTension::NAME,
    VofReconstruct::NAME,
    TwoFluidCells::NAME,
    TwoFluidFaces::NAME,
    TwoFluidJump::NAME,
    TwoFluidWeight::NAME,
    TwoFluidStress::NAME,
    TwoFluidForce::NAME,
    TwoFluidFlux::NAME,
    TwoFluidEliminate::NAME,
    TwoFluidBlend::NAME,
    TwoFluidTransport::NAME,
    BoilingWall::NAME,
    BoilingWallCells::NAME,
    BoilingCells::NAME,
    TwoFluidEnergyDensity::NAME,
    TwoFluidEnergyVolume::NAME,
    TwoFluidEnergyFaces::NAME,
    TwoFluidEnergyCapacity::NAME,
    TwoFluidEnergyExchange::NAME,
    TwoFluidEnergyChange::NAME,
    TwoFluidEnergyStorage::NAME,
    TwoFluidCavitationRate::NAME,
    TwoFluidCavitationDiagonal::NAME,
    TwoFluidCavitationSize::NAME,
    TwoFluidCavitationNumber::NAME,
    TwoFluidCavitationCorrect::NAME,
    TwoFluidEnergyCorrect::NAME,
    BlendFaces::NAME,
    SgsCells::NAME,
    SgsFaces::NAME,
    SgsDynInputs::NAME,
    SgsDynGermano::NAME,
    SgsDynLocal::NAME,
    SgsDynLagrangian::NAME,
    SgsDynCells::NAME,
    SgsAlphaFlux::NAME,
    SgsAlphaFaces::NAME,
    SgsAlphaRoom::NAME,
    SgsAlphaLimit::NAME,
    SgsAlphaUpdate::NAME,
    SgsTensionCells::NAME,
    SgsTensionFaces::NAME,
    SgsInterfaceDamping::NAME,
    SgsKViscosity::NAME,
    SgsKStart::NAME,
    SgsKSources::NAME,
    SgsInterfaceBlend::NAME,
    HybridTilting::NAME,
    HybridLength::NAME,
    HybridBlend::NAME,
    SyntheticInflow::NAME,
    WallModelColumns::NAME,
    WallModelCells::NAME,
    ParcelTrack::NAME,
    MeltViscosity::NAME,
    FibreStep::NAME,
    CureStep::NAME,
    CrystalStep::NAME,
    MeltVolume::NAME,
    MeltMobility::NAME,
    FoamStep::NAME,
    WallSlip::NAME,
];

#[cfg(test)]
mod tests {
    use super::*;
    use core::mem::{align_of, size_of};

    /// CUDA limits the parameters of a kernel to 4096 bytes (Volta and
    /// newer accept more only with CUDA 12.1 and later); the count `n` takes
    /// another 8.
    #[test]
    fn argument_blocks_fit_the_kernel_parameter_limit() {
        let sizes = [
            size_of::<LinArgs>(),
            size_of::<PseudoArgs>(),
            size_of::<BlockArgs>(),
            size_of::<DotArgs>(),
            size_of::<CloseArgs>(),
            size_of::<ConstArgs>(),
            size_of::<BoundaryValuesArgs>(),
            size_of::<GradientArgs>(),
            size_of::<LimiterArgs>(),
            size_of::<MlpArgs>(),
            size_of::<MassFluxArgs>(),
            size_of::<MomentumFaceArgs>(),
            size_of::<MomentumRowArgs>(),
            size_of::<OperatorArgs>(),
            size_of::<ResidualScaleArgs>(),
            size_of::<UnaryArgs>(),
            size_of::<PressureRowArgs>(),
            size_of::<CorrectFluxArgs>(),
            size_of::<CorrectVelocityArgs>(),
            size_of::<NeighbourArgs>(),
            size_of::<DeltaFluxArgs>(),
            size_of::<ProductArgs>(),
            size_of::<ScalarFaceArgs>(),
            size_of::<ScalarRowArgs>(),
            size_of::<ScalarScaleArgs>(),
            size_of::<SstCellArgs>(),
            size_of::<KepsCellArgs>(),
            size_of::<ZetaFCellArgs>(),
            size_of::<TurbFaceArgs>(),
            size_of::<SgsInterfaceArgs>(),
            size_of::<WallFaceArgs>(),
            size_of::<WallCellArgs>(),
            size_of::<FloorArgs>(),
            size_of::<QcrArgs>(),
            size_of::<QuadGradArgs>(),
            size_of::<TwoFluidArgs>(),
            size_of::<TwoFluidWeightArgs>(),
            size_of::<TwoFluidForceArgs>(),
            size_of::<TwoFluidFluxArgs>(),
            size_of::<TwoFluidElimArgs>(),
            size_of::<TwoFluidBlendArgs>(),
            size_of::<TwoFluidTransportArgs>(),
            size_of::<BoilingArgs>(),
            size_of::<TwoFluidEnergyArgs>(),
            size_of::<TwoFluidCavitationArgs>(),
            size_of::<VofArgs>(),
            size_of::<BlendFaceArgs>(),
            size_of::<SgsArgs>(),
            size_of::<HybridArgs>(),
            size_of::<SyntheticArgs>(),
            size_of::<WallModelArgs>(),
            size_of::<MeltViscosityArgs>(),
            size_of::<FibreStepArgs>(),
            size_of::<CureStepArgs>(),
            size_of::<CrystalStepArgs>(),
            size_of::<MeltVolumeArgs>(),
            size_of::<MeltMobilityArgs>(),
            size_of::<FoamStepArgs>(),
            size_of::<WallSlipArgs>(),
        ];
        for s in sizes {
            assert!(s + 8 <= 4096, "argument block of {s} bytes");
        }
    }

    /// The subgrid entries (LES6) give the kernel formula per cell and
    /// the interpolated face viscosity, μ on a boundary face and μ_w where
    /// the wall model sets one.
    #[test]
    fn subgrid_entries() {
        use crate::turb::sgs;
        let r = |v: &[f64]| Raw::<f64>::new(v.as_ptr() as u64, v.len());
        let ru = |v: &[u32]| Raw::<u32>::new(v.as_ptr() as u64, v.len());
        // two cells, the interior face 0 (owner 0, neighbour 1), the
        // boundary face 1 of cell 1
        let g = [
            [[0.3, 1.2, -0.1], [0.2, -0.5, 0.4]],
            [[0.1, 0.0, 0.7], [-0.3, 0.6, 0.2]],
            [[-0.4, 0.5, 0.2], [0.1, -0.1, 0.3]],
        ];
        let comp = |i: usize, d: usize| [g[i][0][d], g[i][1][d]];
        let gx: [[f64; 2]; 3] = [comp(0, 0), comp(0, 1), comp(0, 2)];
        let gy: [[f64; 2]; 3] = [comp(1, 0), comp(1, 1), comp(1, 2)];
        let gz: [[f64; 2]; 3] = [comp(2, 0), comp(2, 1), comp(2, 2)];
        let r3 = |v: &[[f64; 2]; 3]| Raw3 {
            x: r(&v[0]),
            y: r(&v[1]),
            z: r(&v[2]),
        };
        let (owner, neighbour) = ([0u32, 1], [1u32]);
        let (weight, rho_face) = ([0.4, 1.0], [1.3, 1.1]);
        let m = Mesh {
            n_cells: 2,
            n_faces: 2,
            n_interior: 1,
            owner: ru(&owner),
            neighbour: ru(&neighbour),
            weight: r(&weight),
            rho_face: r(&rho_face),
            ..Mesh::default()
        };
        let delta = [0.1, 0.2];
        let mu = [1e-3, 2e-3];
        let mut nu = [0.0; 2];
        let mut out = [0.0; 2];
        let mut a = SgsArgs {
            m,
            grad_u: RawGrad {
                g: [r3(&gx), r3(&gy), r3(&gz)],
            },
            delta: r(&delta),
            constant: 1.35,
            model: u64::from(sgs::SIGMA),
            nu: Raw::new(nu.as_mut_ptr() as u64, 2),
            mu: r(&mu),
            wall: Raw::EMPTY,
            out: Raw::new(out.as_mut_ptr() as u64, 2),
        };
        for c in 0..2 {
            // SAFETY: index c of arrays of length 2.
            unsafe { SgsCells::run(c, &a) };
            let t = [g[0][c], g[1][c], g[2][c]];
            assert_eq!(nu[c], sgs::eddy_viscosity(sgs::SIGMA, 1.35, delta[c], &t));
        }
        assert!(nu[0] > 0.0 && nu[1] > 0.0);
        for f in 0..2 {
            // SAFETY: index f of arrays of length 2.
            unsafe { SgsFaces::run(f, &a) };
        }
        assert_eq!(out[0], mu[0] + 1.3 * (0.4 * nu[0] + (1.0 - 0.4) * nu[1]));
        assert_eq!(out[1], mu[1]);
        let wall = [2.5];
        a.wall = r(&wall);
        // SAFETY: index 1 of arrays of length 2, the boundary face 0.
        unsafe { SgsFaces::run(1, &a) };
        assert_eq!(out[1], 2.5);
    }

    /// The entries of the dynamic procedure on three cells in a row
    /// (0, 1, 2; faces 0 = (0, 1), 1 = (1, 2), boundary faces 2, 3): the
    /// test filter of the middle cell is the mean of the three, its
    /// Δ̂² = Δ² + 4 m with the second moment m = 2h²/3; the Lagrangian
    /// start, the upwind sweep and ν = C Δ² 𝒟.
    #[test]
    fn dynamic_subgrid_entries() {
        use crate::turb::{sgs, sgs_dynamic as dy};
        let r = |v: &[f64]| Raw::<f64>::new(v.as_ptr() as u64, v.len());
        let rm = |v: &mut [f64]| Raw::<f64>::new(v.as_mut_ptr() as u64, v.len());
        let ru = |v: &[u32]| Raw::<u32>::new(v.as_ptr() as u64, v.len());
        let h = 0.5;
        // the velocity gradient per cell (rows ∇u_x, ∇u_y, ∇u_z)
        let g: [[[f64; 3]; 3]; 3] = [
            [[0.3, 1.2, -0.1], [0.2, -0.5, 0.4], [-0.4, 0.5, 0.2]],
            [[0.1, 0.9, 0.7], [-0.3, 0.6, 0.2], [0.1, -0.1, 0.3]],
            [[0.5, 0.2, 0.0], [0.4, -0.2, 0.1], [0.0, 0.3, -0.3]],
        ];
        let comp = |i: usize, d: usize| [g[0][i][d], g[1][i][d], g[2][i][d]];
        let gr: [[[f64; 3]; 3]; 3] = [
            [comp(0, 0), comp(0, 1), comp(0, 2)],
            [comp(1, 0), comp(1, 1), comp(1, 2)],
            [comp(2, 0), comp(2, 1), comp(2, 2)],
        ];
        let r3 = |v: &[[f64; 3]; 3]| Raw3 {
            x: r(&v[0]),
            y: r(&v[1]),
            z: r(&v[2]),
        };
        let u = [[1.0, 1.1, 1.3], [0.2, -0.1, 0.05], [0.0, 0.4, -0.2]];
        let xc = [[0.0, h, 2.0 * h], [0.0; 3], [0.0; 3]];
        let (owner, neighbour) = ([0u32, 1, 0, 2], [1u32, 2]);
        let cell_ptr = [0u32, 2, 4, 6];
        let cell_faces = [
            crate::pack_face(0, false),
            crate::pack_face(2, false),
            crate::pack_face(0, true),
            crate::pack_face(1, false),
            crate::pack_face(1, true),
            crate::pack_face(3, false),
        ];
        let volume = [1.0; 3];
        let rho_face = [1.0; 4];
        // the volume flux 0.2 from cell 0 into cell 1, none on face 1
        let mass = [0.2, 0.0, 0.0, 0.0];
        let m = Mesh {
            n_cells: 3,
            n_faces: 4,
            n_interior: 2,
            periodic: 2,
            owner: ru(&owner),
            neighbour: ru(&neighbour),
            cell_ptr: ru(&cell_ptr),
            cell_faces: ru(&cell_faces),
            volume: r(&volume),
            rho_face: r(&rho_face),
            cell_centroid: r3(&xc),
            ..Mesh::default()
        };
        let delta = [h; 3];
        let mut q = [[0.0f64; 3]; dy::N];
        let mut out = [[0.0f64; 3]; 9];
        let [lm, mm, ilm, imm, ilm_new, imm_new, coef, nu, _] = &mut out;
        ilm.copy_from_slice(&[0.5, 0.01, 0.0]);
        imm.copy_from_slice(&[1.0, 0.02, 0.0]);
        let mut qr = [Raw::<f64>::EMPTY; dy::N];
        for (k, x) in q.iter_mut().enumerate() {
            qr[k] = rm(x);
        }
        let mut a = SgsDynArgs {
            m,
            grad_u: RawGrad {
                g: [r3(&gr[0]), r3(&gr[1]), r3(&gr[2])],
            },
            u: r3(&u),
            delta: r(&delta),
            model: u64::from(sgs::SMAGORINSKY),
            q: qr,
            ratio2: 0.0,
            lm: rm(lm),
            mm: rm(mm),
            i_lm: r(ilm),
            i_mm: r(imm),
            i_lm_new: rm(ilm_new),
            i_mm_new: rm(imm_new),
            mass: r(&mass),
            dt: 0.1,
            theta: 1.5,
            first: 0,
            c0: 0.0289,
            cmax: f64::INFINITY,
            coef: rm(coef),
            nu: rm(nu),
        };
        for c in 0..3 {
            // SAFETY: index c of arrays of length 3.
            unsafe { SgsDynInputs::run(c, &a) };
        }
        // SAFETY: cell 1, its neighbours 0 and 2.
        unsafe { SgsDynGermano::run(1, &a) };
        let mut mean = [0.0; dy::N];
        for c in 0..3 {
            let v = dy::inputs(sgs::SMAGORINSKY, h, [u[0][c], u[1][c], u[2][c]], &g[c]);
            for k in 0..dy::N {
                mean[k] += v[k] / 3.0;
            }
        }
        let (l, mmv) = dy::germano(sgs::SMAGORINSKY, &mean, h * h + 4.0 * (2.0 * h * h / 3.0));
        assert!(
            (lm[1] - l).abs() <= 1e-14 * l.abs().max(1e-30),
            "{} {l}",
            lm[1]
        );
        assert!((mm[1] - mmv).abs() <= 1e-14 * mmv, "{} {mmv}", mm[1]);
        // a fixed ratio: Δ̂² = 4 Δ²
        a.ratio2 = 4.0;
        // SAFETY: as above.
        unsafe { SgsDynGermano::run(1, &a) };
        let (l2, _) = dy::germano(sgs::SMAGORINSKY, &mean, 4.0 * h * h);
        assert!((lm[1] - l2).abs() <= 1e-14 * l2.abs().max(1e-30));
        // the Lagrangian start: I_LM = c0 M:M, I_MM = M:M
        lm[1] = 0.3;
        mm[1] = 2.0;
        a.first = 1;
        // SAFETY: as above.
        unsafe { SgsDynLagrangian::run(1, &a) };
        assert_eq!((ilm_new[1], imm_new[1]), (0.0289 * 2.0, 2.0));
        assert_eq!(coef[1], 0.0289);
        // the upwind sweep: the volume flux 0.2 from cell 0, dt 0.1
        a.first = 0;
        // SAFETY: as above.
        unsafe { SgsDynLagrangian::run(1, &a) };
        let up_lm = dy::upwind(0.01, 0.2, 0.2 * 0.5, 1.0, 0.1);
        let up_mm = dy::upwind(0.02, 0.2, 0.2 * 1.0, 1.0, 0.1);
        let (el, em) = dy::lagrangian(0.3, 2.0, up_lm, up_mm, h, 0.1, 1.5);
        assert_eq!((ilm_new[1], imm_new[1]), (el, em));
        assert_eq!(coef[1], dy::coefficient(el, em, f64::INFINITY));
        // the local average over the stencil
        lm.copy_from_slice(&[0.1, 0.3, -0.1]);
        mm.copy_from_slice(&[1.0, 2.0, 1.0]);
        a.cmax = 0.05;
        // SAFETY: as above.
        unsafe { SgsDynLocal::run(1, &a) };
        assert_eq!(coef[1], 0.05);
        a.cmax = f64::INFINITY;
        // SAFETY: as above.
        unsafe { SgsDynLocal::run(1, &a) };
        assert!((coef[1] - 0.3 / 4.0).abs() < 1e-15);
        // ν = C Δ² 𝒟 with C clipped
        coef.copy_from_slice(&[0.02, -1.0, 9.0]);
        a.cmax = 0.04;
        for c in 0..3 {
            // SAFETY: index c of arrays of length 3.
            unsafe { SgsDynCells::run(c, &a) };
            let e = coef[c].clamp(0.0, 0.04) * h * h * sgs::operator(sgs::SMAGORINSKY, &g[c]);
            assert_eq!(nu[c], e);
        }
        assert_eq!(nu[1], 0.0);
    }

    /// The porous sink (D498 stage D) of a cell with axes turned against
    /// the mesh, by hand: the diagonal takes a_ii + Σ|a_ij|, the right-hand
    /// side gives back what the present velocity does not feel, so the row
    /// D u − b is A u without relaxation; the cells outside stay.
    #[test]
    fn porous_sink_of_a_turned_tensor() {
        let r = |v: &[f64]| Raw::<f64>::new(v.as_ptr() as u64, v.len());
        let w = |v: &mut [f64]| Raw::<f64>::new(v.as_mut_ptr() as u64, v.len());
        let mut t = [0.0; POROUS_TABLE];
        t[..9].copy_from_slice(&[4.0, -1.0, 0.0, -1.0, 4.0, 0.0, 0.0, 0.0, 8.0]);
        t[9] = 2.0;
        t[13] = 2.0;
        t[17] = 2.0;
        t[18] = 1.0;
        let (cells, region) = ([1u32], [0u32]);
        let (u, v, wz) = ([9.0, 3.0], [9.0, 4.0], [9.0, 0.0]);
        let (vol, rho, rel) = ([1.0, 0.5], [1.0, 2.0], [1.0, 0.5]);
        let mut diag = [[1.0; 2]; 3];
        let mut rhs = [[0.0; 2]; 3];
        let mut d = [[1.0; 2]; 3];
        for relative in [Raw::EMPTY, r(&rel)] {
            let kr = if relative.len == 0 { 1.0 } else { 0.5 };
            diag = [[1.0; 2]; 3];
            rhs = [[0.0; 2]; 3];
            d = [[1.0; 2]; 3];
            let [dx, dy, dz] = &mut diag;
            let [rx, ry, rz] = &mut rhs;
            let [d0, ds, dc] = &mut d;
            let a = PorousSinkArgs {
                cells: Raw::new(cells.as_ptr() as u64, 1),
                region: Raw::new(region.as_ptr() as u64, 1),
                tensors: r(&t),
                relative,
                volume: r(&vol),
                rho: r(&rho),
                mu: 1.0,
                alpha: 1.0,
                theta: 1.0,
                u: Raw3 {
                    x: r(&u),
                    y: r(&v),
                    z: r(&wz),
                },
                diag: Raw3 {
                    x: w(dx),
                    y: w(dy),
                    z: w(dz),
                },
                rhs: Raw3 {
                    x: w(rx),
                    y: w(ry),
                    z: w(rz),
                },
                d: w(d0),
                ds: w(ds),
                dc: w(dc),
            };
            // SAFETY: one listed cell, 1, of arrays of two cells.
            unsafe { PorousSink::run(0, &a) };
            // ½ρ|u| = 5, F = 2: the inertial part 10, by the volume ½
            let aij = |i: usize, j: usize| {
                let f = if i == j { 10.0 } else { 0.0 };
                (t[3 * i + j] / kr + f) * 0.5
            };
            let uc = [3.0, 4.0, 0.0];
            for i in 0..3 {
                let sink: f64 = (0..3).map(|j| aij(i, j) * uc[j]).sum();
                let row = (diag[i][1] - 1.0) * uc[i] - rhs[i][1];
                assert!((row - sink).abs() < 1e-12, "{i}: {row} {sink}");
                assert_eq!((diag[i][0], rhs[i][0], d[i][0]), (1.0, 0.0, 1.0));
            }
            // the smallest diagonal, that of x: a_xx + |a_xy|
            let least = (aij(0, 0) + aij(0, 1).abs()).min(aij(2, 2));
            for x in d {
                assert!((x[1] - 1.0 / (1.0 + least / 0.5)).abs() < 1e-15);
            }
        }
        assert!(diag[0][1] > 1.0 && rhs[0][1] != 0.0 && d[0][1] < 1.0);
    }

    /// Every entry is in [`NAMES`]: the CUDA backend loads the entry
    /// points by these names, so an entry left out fails only when a GPU
    /// run launches it (D174's `blend_faces` was missing until LES6).
    #[test]
    fn every_entry_has_its_name() {
        let src = include_str!("entry.rs");
        let names = &src[src.find("pub const NAMES").unwrap()..];
        let names = &names[..names.find("];").unwrap()];
        let mut count = 0;
        // (the entries of the all-speed form, of the LES add-ons and of the
        // parcel tracker live in their own modules, G1b, G6 and G8; those of
        // the plastics stages too)
        for line in src
            .lines()
            .chain(include_str!("allspeed.rs").lines())
            .chain(include_str!("les.rs").lines())
            .chain(include_str!("parcel_track.rs").lines())
            .chain(include_str!("plastics.rs").lines())
            .chain(include_str!("wall_slip.rs").lines())
        {
            if let Some(rest) = line.strip_prefix("impl Entry for ") {
                let entry = rest.trim_end_matches(" {").trim();
                count += 1;
                assert!(
                    names
                        .lines()
                        .any(|l| l.trim().strip_suffix("::NAME,") == Some(entry)),
                    "{entry} is not in NAMES"
                );
            }
        }
        assert_eq!(count, NAMES.len());
    }

    /// The layout the PTX entries see: 64-bit addresses and lengths, 8-byte
    /// alignment, no padding inside an array descriptor.
    #[test]
    fn array_descriptors_are_two_words() {
        assert_eq!(size_of::<Raw<f64>>(), 16);
        assert_eq!(size_of::<Raw<u32>>(), 16);
        assert_eq!(align_of::<Raw<f64>>(), 8);
        assert_eq!(size_of::<Raw3>(), 48);
        assert_eq!(
            size_of::<Mesh>(),
            3 * 8
                + 4 * 16
                + 3 * 48
                + 16
                + 48
                + 16
                + 16
                + 2 * 48
                + 8
                + 2 * 16
                + 4 * 16
                + 16
                + 16
                + 2 * 16
                + 16
                + 48
                + 16
                + 8
                + 48
                + 2 * 16
                + 3 * 16
                // body (VOF, D-weighted Rhie–Chow)
                + 48
                // turn (rotated periodic pairs)
                + 16
        );
    }

    /// Every entry body of the element-wise operations computes what the
    /// documentation says, on host memory.
    #[test]
    fn element_wise_entries() {
        let x = [1.0, 2.0, 3.0];
        let mut y = [10.0, 20.0, 30.0];
        let r = |v: &[f64]| Raw::<f64>::new(v.as_ptr() as u64, v.len());
        let a = LinArgs {
            a: 2.0,
            b: -1.0,
            x: r(&x),
            y: r(&y),
            out: Raw::new(y.as_mut_ptr() as u64, 3),
        };
        for i in 0..3 {
            // SAFETY: index i of arrays of length 3; out is y (allowed).
            unsafe { Lincomb::run(i, &a) };
        }
        assert_eq!(y, [-8.0, -16.0, -24.0]);
        // out = a x y (D194)
        let mut z = [0.0; 3];
        let a = LinArgs {
            a: 0.5,
            b: 0.0,
            x: r(&x),
            y: r(&y),
            out: Raw::new(z.as_mut_ptr() as u64, 3),
        };
        for i in 0..3 {
            // SAFETY: index i of arrays of length 3.
            unsafe { Product::run(i, &a) };
        }
        assert_eq!(z, [-4.0, -16.0, -36.0]);
        assert_eq!(NAMES.len(), 140);
        // Σ|x − y| and Σ|x| per block (D498 stage D)
        let (mut num, mut den) = ([0.0; 1], [0.0; 1]);
        let a = ChangeArgs {
            x: r(&[1.0, -2.0, 4.0]),
            y: r(&[1.5, -2.0, 1.0]),
            num: Raw::new(num.as_mut_ptr() as u64, 1),
            den: Raw::new(den.as_mut_ptr() as u64, 1),
        };
        // SAFETY: one block of three values.
        unsafe { BlockChange::run(0, &a) };
        assert_eq!((num, den), ([3.5], [7.0]));
        // out[k] = src[map[k]] (GPU plan G1a)
        let src = [10.0, 11.0, 12.0, 13.0];
        let map = [3u32, 0, 2];
        let mut picked = [0.0; 3];
        let a = PickArgs {
            src: r(&src),
            map: Raw::new(map.as_ptr() as u64, 3),
            out: Raw::new(picked.as_mut_ptr() as u64, 3),
        };
        for k in 0..3 {
            // SAFETY: index k of arrays of length 3, mapped indices inside src.
            unsafe { Pick::run(k, &a) };
        }
        assert_eq!(picked, [13.0, 10.0, 12.0]);
        // values[offset + k] = field[idx[k]] and back (GPU plan G8)
        let idx = [3.0, 0.0, 2.0];
        let mut packed = [0.0; 5];
        let a = AtArgs {
            field: r(&src),
            idx: r(&idx),
            values: Raw::new(packed.as_mut_ptr() as u64, 5),
            offset: 2,
        };
        for k in 0..3 {
            // SAFETY: index k of idx, indices inside src, 2 + k inside packed.
            unsafe { PickAt::run(k, &a) };
        }
        assert_eq!(packed, [0.0, 0.0, 13.0, 10.0, 12.0]);
        let mut field = [1.0, 2.0, 3.0, 4.0];
        let a = AtArgs {
            field: Raw::new(field.as_mut_ptr() as u64, 4),
            idx: r(&idx),
            values: r(&packed),
            offset: 2,
        };
        for k in 0..3 {
            // SAFETY: as above; the indices are distinct.
            unsafe { PutAt::run(k, &a) };
        }
        assert_eq!(field, [10.0, 2.0, 12.0, 13.0]);
        // the elliptic-blending helpers: out += |v|², out3 = s v
        let (vx, vy, vz) = ([1.0, 0.0], [2.0, -3.0], [2.0, 4.0]);
        let s = [0.5, -2.0];
        let mut acc = [1.0, 0.0];
        let (mut ox, mut oy, mut oz) = ([0.0; 2], [0.0; 2], [0.0; 2]);
        let w = |v: &mut [f64]| Raw::<f64>::new(v.as_mut_ptr() as u64, v.len());
        let a = VecArgs {
            s: r(&s),
            v: Raw3 {
                x: r(&vx),
                y: r(&vy),
                z: r(&vz),
            },
            out3: Raw3 {
                x: w(&mut ox),
                y: w(&mut oy),
                z: w(&mut oz),
            },
            out: w(&mut acc),
        };
        for i in 0..2 {
            // SAFETY: index i of arrays of length 2.
            unsafe {
                SquaresAdd::run(i, &a);
                ScaleVector::run(i, &a);
            }
        }
        assert_eq!(acc, [10.0, 25.0]);
        assert_eq!((ox, oy, oz), ([0.5, 0.0], [1.0, 6.0], [1.0, -8.0]));
    }

    /// The pseudo-time kernels of the coupled algorithm (D176 to D178).
    #[test]
    fn pseudo_time_kernels() {
        use crate::scalar::{pseudo_coefficient, residual_parts};
        // D̂ = min(D^C, 1/(a/D^s + b)): the bound holds where D^C is large
        // (fluxes that do not satisfy continuity) and D^C where it is small
        let ds = [2.0, 2.0, 2.0];
        let dc = [1.0, 1.0e30, 5.0];
        let mut out = [0.0; 3];
        let r = |v: &[f64]| Raw::<f64>::new(v.as_ptr() as u64, v.len());
        let args = LinArgs {
            a: 0.02,
            b: 0.5,
            x: r(&ds),
            y: r(&dc),
            out: Raw::new(out.as_mut_ptr() as u64, 3),
        };
        for i in 0..3 {
            // SAFETY: index i of arrays of length 3.
            unsafe { SchurDiagonal::run(i, &args) };
        }
        let bound = 1.0 / (0.02 / 2.0 + 0.5);
        assert_eq!(out, [1.0, bound, bound]);
        assert_eq!(crate::flow::schur_diagonal(0.0, 0.5, 2.0, 5.0), 2.0);

        // ρV max(1/Δτ, f·num/den): the smaller of the two steps
        assert_eq!(pseudo_coefficient(3.0, 0.2, 2.0, 1.0, 4.0), 3.0 * 0.5);
        assert_eq!(pseudo_coefficient(3.0, 0.2, 2.0, 0.1, 4.0), 3.0 * 0.2);
        // no time scale (k = 0): the global step; no global step: the scale
        assert_eq!(pseudo_coefficient(3.0, 0.2, 2.0, 1.0, 0.0), 3.0 * 0.2);
        assert_eq!(pseudo_coefficient(3.0, 0.0, 2.0, 1.0, 4.0), 3.0 * 0.5);

        // the residual scale of a scalar row does not contain the
        // pseudo-time term: a row with the coefficient τ on the diagonal
        // and τ φ on the right-hand side has the parts of the row without
        let (phi, alpha) = (1.7_f64, 0.9_f64);
        let (ap, b, tau) = (4.0_f64, 3.0_f64, 2.5_f64);
        let diag = |t: f64| (ap + t) / alpha;
        let rhs = |t: f64| b + t * phi + (diag(t) - (ap + t)) * phi;
        let plain = residual_parts(phi, rhs(0.0), diag(0.0), alpha, 0.0);
        let with = residual_parts(phi, rhs(tau), diag(tau), alpha, tau);
        assert!((plain.0 - with.0).abs() < 1e-12 && (plain.1 - with.1).abs() < 1e-12);
        assert!((plain.0 - ap * phi).abs() < 1e-12 && (plain.1 - b).abs() < 1e-12);
    }
}
