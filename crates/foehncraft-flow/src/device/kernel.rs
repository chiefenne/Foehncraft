//! The flow device written once over an executor: [`KernelFlow`] turns the
//! operations of [`FlowDevice`] into launches of the entries of
//! `foehncraft_kernels::entry` (argument blocks of buffer addresses and
//! scalars), and an [`Exec`] runs them: the CPU executor
//! ([`super::cpu::CpuExec`]) in multi-threaded loops over host memory, the
//! GPU executor (`foehncraft-cuda`) as PTX entries on device memory. Both
//! run the same body for an index, and the reductions use the same blocks
//! and the same fixed tree (D31), so CPU and GPU give bitwise the same
//! results. All field data stay where the executor keeps them; only scalars
//! (norms, extrema, single values) and the explicit downloads of the
//! algorithms (output, restart) reach the host.

use super::{
    AllSpeedOp, AllSpeedStorage, BlendFaceArgs, BoilingBufs, BoilingOp, BoundaryArgs, Buf, Buf3,
    CurvatureOps, Eps2, FlowDevice, FluxArgs, KepsCellOps, Lsq, Mask, MlpOps, MomentumFaceArgs,
    MomentumRowArgs, PlasticsOp, ScalarFaceArgs, ScalarRowArgs, ScalarTurbOps, ScalarWallOps,
    Setup, SgsDynOps, SgsInterfaceBufs, SgsInterfaceOp, SgsOps, SstCellOps, SyntheticInlet,
    TurbFaceOps, TwoFluidBufs, TwoFluidOp, VertexStencil, VofBufs, VofOp, WallCellOps, WallColumns,
    WallFaceOps, WallModelOps, WallStatic, ZetaFCellOps,
};
use anyhow::{Result, ensure};
use foehncraft_core::repro::{BLOCK, combine_block_sums};
use foehncraft_fv::amg::{AmgSettings, Plan, ReductionSettings, SlotSeed};
use foehncraft_fv::solver::Preconditioner;
use foehncraft_kernels::entry::{self as e, Entry, Mesh, Raw, Raw3, RawGrad};
use foehncraft_kernels::flow as k;

/// Where the entries run: storage of the buffers, launches, the linear
/// solvers.
pub trait Exec {
    /// Backend name (`cpu`, `cuda`).
    fn name(&self) -> String;
    /// Device description.
    fn device(&self) -> String;
    /// A new buffer of `n` zeros.
    fn alloc(&mut self, n: usize) -> Result<Buf>;
    /// [`FlowDevice::release`].
    fn release(&mut self) {}
    /// A new buffer of `n` zeros that is neither a cell nor a face field
    /// (on ranks every entry is the rank's own).
    fn alloc_plain(&mut self, n: usize) -> Result<Buf> {
        self.alloc(n)
    }
    /// On ranks (MPI step W5): fills the halo entries of the cell buffers
    /// among `bufs` from their owners; other buffers are left alone.
    fn exchange(&mut self, _bufs: &[Buf]) -> Result<()> {
        Ok(())
    }
    /// The executor runs one rank of several.
    fn on_ranks(&self) -> bool {
        false
    }
    /// The communicator of the ranks.
    fn comm(&self) -> Option<foehncraft_mesh::decompose::SharedComm> {
        None
    }
    /// A static array of the run (mesh data), kept until the executor ends.
    fn alloc_u32(&mut self, v: &[u32]) -> Result<Raw<u32>>;
    /// The address and length of a buffer.
    fn raw(&self, b: Buf) -> Raw<f64>;
    /// Copies host values into a buffer.
    fn upload(&mut self, b: Buf, v: &[f64]) -> Result<()>;
    /// Copies a buffer to the host.
    fn download(&mut self, b: Buf) -> Result<Vec<f64>>;
    /// Copies a buffer to the host with the halo of a cell buffer on ranks.
    fn download_with_halo(&mut self, b: Buf) -> Result<Vec<f64>> {
        self.download(b)
    }
    /// dst = src.
    fn copy(&mut self, src: Buf, dst: Buf) -> Result<()>;
    /// One value of a buffer.
    fn value(&mut self, b: Buf, i: usize) -> Result<f64>;
    /// Exact dot product of two arrays of the executor (`y = None`: Σ x²),
    /// when the executor can compute it exactly (D31 (1)); `None` tells the
    /// caller to use the fixed block sums. The CPU executor is exact; the
    /// GPU executor keeps the block sums until v1.1 (owner decision of
    /// 2026-11-23), so CPU and GPU agree to rounding, not bitwise.
    fn exact_dot(&mut self, _x: Raw<f64>, _y: Option<Raw<f64>>) -> Option<f64> {
        None
    }
    /// Σ |x − y| and Σ |x|, summed exactly when the executor can; `None`:
    /// the block sums.
    fn exact_change(&mut self, _x: Raw<f64>, _y: Raw<f64>) -> Option<(f64, f64)> {
        None
    }
    /// Runs `f`, loops over cells or faces on the host, on the threads of
    /// the run.
    fn on_host(&self, f: &mut (dyn FnMut() + Send)) {
        f()
    }
    /// Order-independent minimum and maximum of an array, when the executor
    /// computes it on the host; `None`: the block path.
    fn exact_min_max(&mut self, _x: Raw<f64>) -> Option<(f64, f64)> {
        None
    }
    /// Runs the body of `K` for the indices `0..n` (n > 0).
    fn launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<()>;
    /// As [`launch`](Exec::launch) for a body that does much work per
    /// index (a parcel of a spray through a pass, not a cell): the CPU
    /// shares out a few indices per task. Same values.
    fn launch_heavy<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<()> {
        self.launch::<K>(n, a)
    }
    /// Solves `val` x = `rhs` (see [`FlowDevice::solve`]).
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
    /// Multigrid setup on the matrix `val` into the active slot (with
    /// `symmetric_part` from ½(A + Aᵀ)); with `plan` a refresh of it when
    /// it fits (D498).
    fn amg_setup(
        &mut self,
        val: Buf,
        s: &AmgSettings,
        symmetric_part: bool,
        plan: Option<&mut Option<Plan>>,
    ) -> Result<()>;
    /// Makes multigrid slot `slot` the active one.
    fn amg_slot(&mut self, slot: usize) -> Result<()>;
    /// Multigrid refreshes made on the device without a download of the
    /// matrix (D498 stage B; GPU executors).
    fn multigrid_device_refreshes(&self) -> usize {
        0
    }
    /// Setup of the reduction multigrid (D179) on the matrix `val`, which
    /// need not be symmetric, into the active slot; with `plan` a refresh
    /// of it when it fits (D498).
    fn reduction_setup(
        &mut self,
        val: Buf,
        s: &ReductionSettings,
        plan: Option<&mut Option<Plan>>,
    ) -> Result<()>;
    /// x = `cycles` multigrid cycles of the active slot on `val` x = `rhs`
    /// from x = 0 (see [`FlowDevice::multigrid_cycles`]).
    fn cycles(&mut self, val: Buf, rhs: Buf, x: Buf, cycles: usize) -> Result<()>;
    /// Waits for queued work.
    fn sync(&mut self) -> Result<()>;
}

/// A [`FlowDevice`] on an executor.
pub struct KernelFlow<E: Exec> {
    x: E,
    m: Mesh,
    rho: f64,
    nc: usize,
    nf: usize,
    nb: usize,
    lsq_u: Raw3,
    lsq_p: Raw3,
    /// Gradient masks: velocity, pressure, pressure correction.
    masks: [Buf; 3],
    eps2: Buf,
    eps2_one: Buf,
    scratch: Buf,
    zero_cells: Buf,
    /// Block sums (minima) and maxima of up to max(3 n_cells, n_faces) values.
    blocks: Buf,
    blocks2: Buf,
    /// The parts of the residual scale, 3 n_cells each.
    rs_v: Buf,
    rs_w: Buf,
    /// Convective-outlet buffers c and β (per boundary face), addressed by
    /// the mesh block.
    conv: Buf3,
    beta: Buf,
    /// Prescribed pressures per boundary face (time-dependent values, D53).
    pset: Buf,
    /// The face viscosity (the buffer behind `m.mu_face`).
    mu_buf: Buf,
    /// The density per cell and per face (the buffers behind `m.rho` and
    /// `m.rho_face`; D150).
    rho_buf: Buf,
    rho_face_buf: Buf,
    /// The balanced-force face arrays (jump offset per face, boundary
    /// pressure term per boundary face; D154), allocated by the first
    /// `set_balanced_force`.
    balanced: Option<(Buf, Buf)>,
    /// The variable-density cell arrays (stage 7c): mass source, ρⁿ,
    /// ρⁿ⁻¹, allocated by the first `set_variable_density`.
    variable: Option<[Buf; 3]>,
    /// The wall arrays of the turbulence models: faces, cells, ptr, slots.
    wall: Option<[Raw<u32>; 5]>,
    /// The stencils of the quadratic fits (D236): cells, ptr, idx.
    quad: Vec<[Raw<u32>; 3]>,
    /// The vertex stencils of the MLP limiter.
    vert: Vec<VertSlot>,
    /// On ranks: the shared vertices of each stencil of `vert` (MPI step
    /// W7).
    vert_shared: Vec<Option<VertShared>>,
    /// The open-boundary flags of the volume-of-fluid curvature.
    vof_open: Raw<u32>,
    /// The cell body force of the D-weighted Rhie–Chow flux.
    body: Option<[Buf; 3]>,
    /// The inflow flags of the two-fluid face arrays (MP3).
    two_fluid_inflow: Raw<u32>,
    /// The heated wall slots of the boiling (MP4).
    boil_slots: Option<BoilSlots>,
    /// The multigrid setups of the run, refreshes included.
    multigrid: MultigridSetups,
    /// The host transfers since the last `take_transfers` (GPU plan G0).
    transfers: super::TransferBook,
    /// The index lists of `gather` with their device copies (GPU plan G1a).
    picks: Vec<PickSlot>,
    /// The porous regions of `porous_sink` (D498 stage D).
    porous: Option<PorousSlot>,
    /// The matrices of `matrix_change` (D498 stage D).
    kept: KeptMatrices,
    /// The vortex-tilting measure of the hybrid RANS-LES length (GPU plan
    /// G6), allocated by the first `hybrid_length`.
    tilting: Option<Buf>,
    /// The inlets of the synthetic inflow (GPU plan G6).
    synthetic: Vec<SyntheticSlot>,
    /// The columns of the LES wall model (GPU plan G6).
    wall_model: Option<WallModelSlot>,
    /// The scratch buffers of `gather_many` and `scatter_many` (GPU plan
    /// G8) by capacity, a power of two (buffers are kept for the run, so a
    /// list of any length takes the buffer of the next power of two): those
    /// of the index lists and those of the packed values.
    sparse_scratch: [std::collections::BTreeMap<usize, Buf>; 2],
    /// The mesh of the parcel tracker on the device (GPU plan G8), with the
    /// stamp of the host arrays it was copied from.
    parcel_mesh: Option<(u64, ParcelMesh)>,
    /// A sum over the bits of the gas properties of the last parcel pass
    /// with heat exchange (their copies on the device are these).
    parcel_props: Option<u64>,
}

/// The device copies of the arrays of a parcel pass that do not change
/// between passes, and the cell buffers of the gas values the host gives.
struct ParcelMesh {
    points: Buf,
    apex: Buf,
    fan: Buf,
    plane: Option<Buf>,
    centroid: Buf,
    cell_h: Buf,
    face_area: Buf,
    face_restitution: Buf,
    face_ptr: Raw<u32>,
    face_nodes: Raw<u32>,
    owner: Raw<u32>,
    neighbour: Raw<u32>,
    cell_ptr: Raw<u32>,
    cell_faces: Raw<u32>,
    convex: Raw<u32>,
    face_rule: Raw<u32>,
    /// Density, temperature, specific heat, conductivity per cell.
    gas: [Buf; 6],
}

/// One inlet of the synthetic inflow on the device.
struct SyntheticSlot {
    /// Inlet faces (0: this part has none of them).
    n: usize,
    eddies: usize,
    x: Buf3,
    base: Buf3,
    map: Raw<u32>,
    eddy: Buf,
    out: Buf3,
    method: u64,
    sigma: f64,
    a: [f64; 6],
}

/// The columns of the LES wall model on the device: static arrays and the
/// state of the time filter and of the TSSC averages.
struct WallModelSlot {
    columns: usize,
    slots: usize,
    face: Raw<u32>,
    ptr: Raw<u32>,
    cells: Raw<u32>,
    dist: Buf,
    normal: Buf3,
    rho: Buf,
    nu: Buf,
    filtered: Buf3,
    u_tau: Buf,
    /// TSSC: mean velocity, mean products, mean ν_sgs (per slot), mean
    /// u_τ² and u_τ (per column), the corrected ν_sgs (per slot).
    tssc: Option<WallTssc>,
}

#[derive(Clone, Copy)]
struct WallTssc {
    mean: Buf3,
    product: [Buf; 6],
    nu_mean: Buf,
    tau: Buf,
    u_tau_mean: Buf,
    corrected: Buf,
}

/// One index list of `gather` on the device: the indices, their device
/// copy and the output buffer.
struct PickSlot {
    idx: Vec<u32>,
    map: Raw<u32>,
    out: Buf,
    /// The packed values of several buffers (`gather_kept`,
    /// `scatter_kept`) by their number.
    packed: Vec<(usize, Buf)>,
}

/// The porous regions on the device (D498 stage D).
struct PorousSlot {
    cells: Vec<u32>,
    region: Vec<u32>,
    maps: [Raw<u32>; 2],
    tensors: (Vec<f64>, Buf),
    /// The relative permeability, where it was not 1 everywhere.
    relative: Option<(Vec<f64>, Buf)>,
}

/// The matrices of `matrix_change` with their device copies, and the two
/// block sums of the comparison (longer than `blocks`: a matrix has more
/// entries than the mesh has faces).
#[derive(Default)]
struct KeptMatrices {
    slots: Vec<Option<(Vec<f64>, Buf)>>,
    sums: Option<[Buf; 2]>,
}

impl<E: Exec> KernelFlow<E> {
    /// The buffer of `n` values for each index of `picks[slot]`.
    fn packed_buffer(&mut self, slot: usize, n: usize) -> Result<Buf> {
        if let Some(p) = self.picks[slot].packed.iter().find(|p| p.0 == n) {
            return Ok(p.1);
        }
        let b = self.x.alloc_plain(n * self.picks[slot].idx.len())?;
        self.picks[slot].packed.push((n, b));
        Ok(b)
    }

    /// The device copy of the index list `idx` and its buffer of
    /// `idx.len()` values (`gather`, `scatter`).
    fn pick_slot(&mut self, idx: &[u32]) -> Result<(Raw<u32>, Buf)> {
        let slot = match self.picks.iter().position(|p| p.idx == idx) {
            Some(s) => s,
            None => {
                let map = self.x.alloc_u32(idx)?;
                let out = self.x.alloc_plain(idx.len())?;
                self.picks.push(PickSlot {
                    idx: idx.to_vec(),
                    map,
                    out,
                    packed: Vec::new(),
                });
                self.picks.len() - 1
            }
        };
        Ok((self.picks[slot].map, self.picks[slot].out))
    }

    /// The two scratch buffers of a sparse copy (GPU plan G8) for `n`
    /// indices and `m` packed values, with their capacities.
    fn scratch_pair(&mut self, n: usize, m: usize) -> Result<((Buf, usize), (Buf, usize))> {
        let mut get = |kind: usize, n: usize| -> Result<(Buf, usize)> {
            let c = n.max(1).next_power_of_two();
            Ok(match self.sparse_scratch[kind].get(&c) {
                Some(&b) => (b, c),
                None => {
                    let b = self.x.alloc_plain(c)?;
                    self.sparse_scratch[kind].insert(c, b);
                    (b, c)
                }
            })
        };
        Ok((get(0, n)?, get(1, m)?))
    }

    /// Whether the list `idx` into `bufs` is short enough for a sparse
    /// copy (GPU plan G8): above half of the shortest buffer the whole
    /// buffers are copied, which moves fewer bytes than a padded list.
    fn sparse(&self, bufs: &[Buf], idx: &[u32]) -> Result<bool> {
        let mut shortest = u64::MAX;
        for &b in bufs {
            let len = self.r(b).len;
            ensure!(
                idx.iter().all(|&i| u64::from(i) < len),
                "sparse copy: an index outside the buffer"
            );
            shortest = shortest.min(len);
        }
        Ok(2 * idx.len() as u64 <= shortest)
    }

    /// Books one transfer of `n` values for the caller `loc`.
    fn book(
        &mut self,
        loc: &'static std::panic::Location<'static>,
        down: bool,
        n: usize,
        t: std::time::Instant,
    ) {
        let bytes = (n * std::mem::size_of::<f64>()) as u64;
        let mut row = super::TransferRow {
            seconds: t.elapsed().as_secs_f64(),
            ..Default::default()
        };
        if down {
            row.downloads = 1;
            row.bytes_down = bytes;
        } else {
            row.uploads = 1;
            row.bytes_up = bytes;
        }
        let f = self.transfers.entry(super::transfer_key(loc)).or_default();
        f.total.add(&row);
        f.lines.entry(loc.line()).or_default().add(&row);
    }
}

/// The multigrid slots of a flow device: the active one, the refresh plan
/// of each slot (with `[solver] multigrid_refresh = "values"`, D498) and
/// the time and counts of the setups.
#[derive(Debug, Default)]
struct MultigridSetups {
    refresh: bool,
    slot: usize,
    plans: Vec<Option<Plan>>,
    seconds: f64,
    full: usize,
    refreshed: usize,
    /// Per slot: the setups and their seconds (D498 stage C).
    slots: Vec<super::MultigridSlot>,
}

impl MultigridSetups {
    /// The plan of the active slot when refreshes are on.
    fn plan(&mut self) -> Option<&mut Option<Plan>> {
        if !self.refresh {
            return None;
        }
        if self.plans.len() <= self.slot {
            self.plans.resize_with(self.slot + 1, || None);
        }
        Some(&mut self.plans[self.slot])
    }

    /// Books a setup of the active slot that took `seconds`.
    fn book(&mut self, seconds: f64) {
        self.seconds += seconds;
        let refreshed = self
            .plans
            .get(self.slot)
            .and_then(Option::as_ref)
            .is_some_and(|p| p.refreshes > 0 && self.refresh);
        // a refresh raises the plan's count; a full setup resets it
        if refreshed {
            self.refreshed += 1;
        } else {
            self.full += 1;
        }
        let at = match self.slots.iter().position(|b| b.slot == self.slot) {
            Some(at) => at,
            None => {
                self.slots.push(super::MultigridSlot {
                    slot: self.slot,
                    ..Default::default()
                });
                self.slots.len() - 1
            }
        };
        let b = &mut self.slots[at];
        if refreshed {
            b.refreshed += 1;
            b.refresh_seconds += seconds;
        } else {
            b.full += 1;
            b.full_seconds += seconds;
        }
    }
}

/// The vertices a rank shares with other ranks (on their processor faces)
/// and, per shared vertex, where the other ranks hold it: the bounds of a
/// shared vertex are the minimum and the maximum over the ranks.
#[derive(Debug, Clone)]
struct VertShared {
    /// The local vertex of each shared vertex.
    local: Vec<u32>,
    /// Per shared vertex: (rank, position in that rank's list).
    others: Vec<Vec<(u32, u32)>>,
}

/// A vertex stencil on the device ([`FlowDevice::vertex_setup`]).
#[derive(Debug, Clone, Copy)]
struct VertSlot {
    /// vert_ptr, vert_cells, bface_ptr, bfaces, cell_ptr, cell_verts.
    lists: [Raw<u32>; 6],
    points: Buf3,
    vmin: Buf,
    vmax: Buf,
    n_vert: usize,
}

impl<E: Exec> KernelFlow<E> {
    /// Uploads the static data of `s` to the executor.
    pub fn new(mut x: E, s: &Setup) -> Result<Self> {
        let d = s.disc;
        let (nc, nf, ni) = (d.n_cells, d.n_faces, d.n_interior);
        let nb = nf - ni;
        let mut f64s = |v: &[f64]| -> Result<Raw<f64>> {
            let b = x.alloc(v.len())?;
            x.upload(b, v)?;
            Ok(x.raw(b))
        };
        let mut soa = |v: &foehncraft_fv::disc::Soa3| -> Result<Raw3> {
            Ok(Raw3 {
                x: f64s(&v.x)?,
                y: f64s(&v.y)?,
                z: f64s(&v.z)?,
            })
        };
        let area = soa(&d.face_area)?;
        let face_centroid = soa(&d.face_centroid)?;
        let cell_centroid = soa(&d.cell_centroid)?;
        let kk = soa(&d.k)?;
        let shift = soa(&d.shift)?;
        let lsq_u = soa(&d.lsq)?;
        let lsq_p = soa(s.lsq_p)?;
        let mut f64s = |v: &[f64]| -> Result<Raw<f64>> {
            let b = x.alloc(v.len())?;
            x.upload(b, v)?;
            Ok(x.raw(b))
        };
        let turn = f64s(&d.turn)?;
        let dgeo = f64s(&d.dgeo)?;
        let weight = f64s(&d.weight)?;
        let volume = f64s(&d.cell_volume)?;

        // the viscosity per face: one value, or the property program's
        // values (D94; stage 6 adds the eddy viscosity)
        let mu_buf = x.alloc(nf)?;
        match s.mu_face {
            Some(m) => x.upload(mu_buf, m)?,
            None => x.upload(mu_buf, &vec![s.mu; nf])?,
        }
        let mu_face = x.raw(mu_buf);
        // the density per cell and per face: today's constant density
        // filled in (a variable density uploads its fields with
        // `set_density`)
        let rho_buf = x.alloc(nc)?;
        x.upload(rho_buf, &vec![s.rho; nc])?;
        let rho_face_buf = x.alloc(nf)?;
        x.upload(rho_face_buf, &vec![s.rho; nf])?;
        let (rho_raw, rho_face) = (x.raw(rho_buf), x.raw(rho_face_buf));
        let pset_buf = x.alloc(nb)?;
        x.upload(pset_buf, &s.bc.pset)?;
        let pset = x.raw(pset_buf);
        let closed = x.alloc(nb)?;
        let conv = Buf3 {
            x: x.alloc(nb)?,
            y: x.alloc(nb)?,
            z: x.alloc(nb)?,
        };
        let beta = x.alloc(nb)?;
        let m = Mesh {
            n_cells: nc as u64,
            n_faces: nf as u64,
            n_interior: ni as u64,
            owner: x.alloc_u32(&d.owner)?,
            neighbour: x.alloc_u32(&d.neighbour)?,
            cell_ptr: x.alloc_u32(&d.cell_ptr)?,
            cell_faces: x.alloc_u32(&d.cell_faces)?,
            area,
            face_centroid,
            cell_centroid,
            dgeo,
            k: kk,
            weight,
            volume,
            lsq_u,
            lsq_p,
            chunk: d.sell.chunk as u64,
            slice_ptr: x.alloc_u32(&d.sell.slice_ptr)?,
            transpose: x.alloc_u32(&d.transpose_map())?,
            mom_kind: x.alloc_u32(&s.bc.mom_kind)?,
            flux_kind: x.alloc_u32(&s.bc.flux_kind)?,
            ub_rule: x.alloc_u32(&s.bc.ub_rule)?,
            pb_rule: x.alloc_u32(&s.bc.pb_rule)?,
            pset,
            mu_face,
            rho: rho_raw,
            rho_face,
            closed: x.raw(closed),
            conv: Raw3 {
                x: x.raw(conv.x),
                y: x.raw(conv.y),
                z: x.raw(conv.z),
            },
            beta: x.raw(beta),
            periodic: d.periodic as u64,
            shift,
            turn,
            jump_offset: Raw::EMPTY,
            pb_offset: Raw::EMPTY,
            mass_source: Raw::EMPTY,
            rho_old: Raw::EMPTY,
            rho_old2: Raw::EMPTY,
            body: Raw3::default(),
        };
        let pca: Vec<f64> =
            s.bc.flux_kind
                .iter()
                .map(|&kind| if kind == k::FLUX_FIXED { 1.0 } else { 0.0 })
                .collect();
        let mut buf = |v: &[f64]| -> Result<Buf> {
            let b = x.alloc(v.len())?;
            x.upload(b, v)?;
            Ok(b)
        };
        let masks = [
            buf(&s.bc.u_zero_gradient)?,
            buf(&s.bc.p_zero_gradient)?,
            buf(&pca)?,
        ];
        let eps2 = buf(s.eps2)?;
        let n_blocks = (3 * nc).max(nf).div_ceil(BLOCK);
        Ok(Self {
            eps2,
            eps2_one: x.alloc(1)?,
            scratch: x.alloc(nb)?,
            zero_cells: x.alloc(nc)?,
            blocks: x.alloc_plain(n_blocks)?,
            blocks2: x.alloc_plain(n_blocks)?,
            rs_v: x.alloc_plain(3 * nc)?,
            rs_w: x.alloc_plain(3 * nc)?,
            masks,
            conv,
            beta,
            pset: pset_buf,
            mu_buf,
            rho_buf,
            rho_face_buf,
            balanced: None,
            variable: None,
            wall: None,
            quad: Vec::new(),
            vert: Vec::new(),
            vert_shared: Vec::new(),
            vof_open: Raw::EMPTY,
            two_fluid_inflow: Raw::EMPTY,
            boil_slots: None,
            body: None,
            multigrid: MultigridSetups::default(),
            transfers: Default::default(),
            picks: Vec::new(),
            porous: None,
            kept: KeptMatrices::default(),
            tilting: None,
            synthetic: Vec::new(),
            wall_model: None,
            sparse_scratch: Default::default(),
            parcel_mesh: None,
            parcel_props: None,
            lsq_u,
            lsq_p,
            rho: s.rho,
            nc,
            nf,
            nb,
            m,
            x,
        })
    }

    /// The executor.
    pub fn exec(&mut self) -> &mut E {
        &mut self.x
    }

    fn r(&self, b: Buf) -> Raw<f64> {
        self.x.raw(b)
    }

    fn r3(&self, b: Buf3) -> Raw3 {
        Raw3 {
            x: self.r(b.x),
            y: self.r(b.y),
            z: self.r(b.z),
        }
    }

    /// The argument block of the subgrid entries (no output face array).
    fn sgs_args(&self, a: &SgsOps) -> e::SgsArgs {
        e::SgsArgs {
            m: self.m,
            grad_u: self.rg(&a.grad_u),
            delta: self.r(a.delta),
            constant: a.constant,
            model: u64::from(a.model),
            nu: self.r(a.nu),
            mu: self.r(a.mu),
            wall: a.wall.map_or(Raw::EMPTY, |b| self.r(b)),
            out: Raw::EMPTY,
        }
    }

    /// The argument block of the entries of the dynamic procedure.
    fn sgs_dyn_args(&self, a: &SgsDynOps) -> e::SgsDynArgs {
        e::SgsDynArgs {
            m: self.m,
            grad_u: self.rg(&a.grad_u),
            u: self.r3(a.u),
            delta: self.r(a.delta),
            model: u64::from(a.model),
            q: a.q.map(|b| self.r(b)),
            ratio2: a.ratio2,
            lm: self.r(a.lm),
            mm: self.r(a.mm),
            i_lm: self.r(a.i_lm),
            i_mm: self.r(a.i_mm),
            i_lm_new: self.r(a.i_lm_new),
            i_mm_new: self.r(a.i_mm_new),
            mass: self.r(a.mass),
            dt: a.dt,
            theta: a.theta,
            first: u64::from(a.first),
            c0: a.c0,
            cmax: a.cmax,
            coef: self.r(a.coef),
            nu: self.r(a.nu),
        }
    }

    fn rg(&self, g: &[Buf3; 3]) -> RawGrad {
        RawGrad {
            g: [self.r3(g[0]), self.r3(g[1]), self.r3(g[2])],
        }
    }

    /// [`e::CurvatureArgs`] with the gradient and the output set, the rest
    /// empty.
    fn curvature_args(&self, grad_u: [Buf3; 3], out: Buf) -> e::CurvatureArgs {
        let none = Raw::EMPTY;
        e::CurvatureArgs {
            grad_u: self.rg(&grad_u),
            comp: 0,
            u: Raw3::default(),
            v_frame: Raw3::default(),
            grad: Raw3::default(),
            s: none,
            s_old: none,
            inv_dt: 0.0,
            dsdt: [none; 6],
            w: none,
            omega_rot: Raw3::default(),
            rot: [0.0; 3],
            spin: [0.0; 3],
            c: foehncraft_kernels::turb::sst::SstConstants::default(),
            smooth: 0.0,
            out: self.r(out),
        }
    }

    fn mask(&self, m: Mask) -> Buf {
        self.masks[match m {
            Mask::Velocity => 0,
            Mask::Pressure => 1,
            Mask::PressureCorrection => 2,
        }]
    }

    fn go<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<()> {
        if n == 0 {
            return Ok(());
        }
        self.x.launch::<K>(n, a)
    }

    /// The ε² array of a limiter.
    fn eps2_raw(&mut self, eps2: Eps2) -> Result<Raw<f64>> {
        Ok(match eps2 {
            Eps2::PerCell => {
                let r = self.r(self.eps2);
                ensure!(
                    r.len as usize >= self.nc,
                    "flow device: the limiter has no per-cell epsilon (it was not set up)"
                );
                r
            }
            Eps2::Single(v) => {
                self.x.upload(self.eps2_one, &[v])?;
                self.r(self.eps2_one)
            }
            Eps2::Cells(b) => self.r(b),
        })
    }

    /// Boundary constants of `value` with mask `m` into the scratch array.
    fn constants(&mut self, m: Mask, value: Buf) -> Result<()> {
        let a = e::ConstArgs {
            mask: self.r(self.mask(m)),
            value: self.r(value),
            out: self.r(self.scratch),
        };
        self.go::<e::BoundaryConstants>(self.nb, &a)
    }

    /// Σ x² of the first `n` entries of the raw array in the fixed blocks.
    fn sum_sq_raw(&mut self, x: Raw<f64>) -> Result<f64> {
        if let Some(v) = self.x.exact_dot(x, None) {
            return Ok(v);
        }
        let n = x.len as usize;
        let nbk = n.div_ceil(BLOCK);
        let mut out = self.r(self.blocks);
        ensure!(
            nbk as u64 <= out.len,
            "sum of squares of {n} values: too long"
        );
        out.len = nbk as u64;
        let a = e::BlockArgs {
            x,
            out,
            out2: Raw::EMPTY,
        };
        self.go::<e::BlockSumSq>(nbk, &a)?;
        let sums = self.x.download(self.blocks)?;
        Ok(combine_block_sums(&sums[..nbk]))
    }

    fn lin<K: Entry<Args = e::LinArgs>>(&mut self, n: usize, a: e::LinArgs) -> Result<()> {
        self.go::<K>(n, &a)
    }

    /// The arguments of the Rhie–Chow flux into `out`.
    fn flux_args(&self, a: &FluxArgs, out: Buf) -> Result<e::MassFluxArgs> {
        let mut ins = vec![a.p, a.pb, a.relax];
        ins.extend(a.u.all());
        ins.extend(a.grad_p.all());
        ins.extend(a.ub.all());
        for g in &a.grad_u {
            ins.extend(g.all());
        }
        ins.extend(a.d);
        if let Some(psi) = a.bounded {
            ins.extend(psi.all());
        }
        if let Some((ds, y, _)) = a.time {
            ins.push(ds);
            ins.push(y);
        }
        check(&[out], &ins)?;
        let (transient, ds, time, alpha) = match a.time {
            Some((ds, y, al)) => (1, self.r(ds), self.r(y), al),
            None => (0, Raw::EMPTY, Raw::EMPTY, 1.0),
        };
        Ok(e::MassFluxArgs {
            m: self.m,
            u: self.r3(a.u),
            grad_u: self.rg(&a.grad_u),
            p: self.r(a.p),
            grad_p: self.r3(a.grad_p),
            pb: self.r(a.pb),
            ub: self.r3(a.ub),
            d: self.r(a.d.unwrap_or(self.zero_cells)),
            relax: self.r(a.relax),
            transient,
            ds,
            time,
            alpha,
            psi: a.bounded.map_or(
                Raw3 {
                    x: Raw::EMPTY,
                    y: Raw::EMPTY,
                    z: Raw::EMPTY,
                },
                |b| self.r3(b),
            ),
            bounded: u32::from(a.bounded.is_some()),
            out: self.r(out),
        })
    }

    fn unary<K: Entry<Args = e::UnaryArgs>>(
        &mut self,
        n: usize,
        s: f64,
        x: Buf,
        out: Buf,
    ) -> Result<()> {
        check(&[out], &[x])?;
        let a = e::UnaryArgs {
            m: self.m,
            s,
            x: self.r(x),
            out: self.r(out),
        };
        self.go::<K>(n, &a)?;
        // an own-cell loop: the halo of its output from the owners
        if n == self.nc {
            self.x.exchange(&[out])?;
        }
        Ok(())
    }
}

impl<E: Exec> KernelFlow<E> {
    /// The bounds of the shared vertices of a stencil on ranks (MPI step
    /// W7): the minimum and the maximum of the bounds of every rank that
    /// holds the vertex, which are those of all cells and boundary faces
    /// of the vertex in the whole mesh (the same in any order).
    fn combine_bounds(&mut self, v: &VertSlot, sh: &VertShared) -> Result<()> {
        let Some(c) = self.x.comm() else {
            return Ok(());
        };
        let mut lo = self.x.download(v.vmin)?;
        let mut hi = self.x.download(v.vmax)?;
        let n = sh.local.len();
        let mut mine = Vec::with_capacity(2 * n);
        mine.extend(sh.local.iter().map(|&i| lo[i as usize]));
        mine.extend(sh.local.iter().map(|&i| hi[i as usize]));
        let all = c.all_gather_vec_f64(&mine);
        for (k, &i) in sh.local.iter().enumerate() {
            let (mut a, mut b) = (lo[i as usize], hi[i as usize]);
            for &(r, j) in &sh.others[k] {
                let theirs = &all[r as usize];
                let m = theirs.len() / 2;
                a = a.min(theirs[j as usize]);
                b = b.max(theirs[m + j as usize]);
            }
            lo[i as usize] = a;
            hi[i as usize] = b;
        }
        self.x.upload(v.vmin, &lo)?;
        self.x.upload(v.vmax, &hi)
    }

    /// Fails on ranks: the operation does not run there yet.
    /// One launch of the face operations of the all-speed form (GPU plan
    /// G1b) over `n` faces.
    #[allow(clippy::too_many_arguments)]
    fn all_speed_faces(
        &mut self,
        op: u64,
        n: usize,
        open: Buf,
        shock_k: Option<Buf>,
        x: Option<Buf>,
        s: f64,
        out: Buf,
    ) -> Result<f64> {
        let args = e::AllSpeedFaceArgs {
            m: self.m,
            op,
            open: self.r(open),
            shock_k: shock_k.map_or(Raw::EMPTY, |b| self.r(b)),
            x: x.map_or(Raw::EMPTY, |b| self.r(b)),
            s,
            out: self.r(out),
        };
        self.go::<e::AllSpeedFaces>(n, &args)?;
        Ok(0.0)
    }

    /// The largest entry of `r` (its first `r.len` values) by a block
    /// reduction (GPU plan G1b, G1c).
    fn all_speed_largest(&mut self, r: Raw<f64>) -> Result<f64> {
        if let Some((_, hi)) = self.x.exact_min_max(r) {
            return Ok(hi);
        }
        let n = r.len as usize;
        let nbk = n.div_ceil(BLOCK);
        let (mut o1, mut o2) = (self.r(self.blocks), self.r(self.blocks2));
        o1.len = nbk as u64;
        o2.len = nbk as u64;
        self.go::<e::BlockMinMax>(
            nbk,
            &e::BlockArgs {
                x: r,
                out: o1,
                out2: o2,
            },
        )?;
        let maxs = self.x.download(self.blocks2)?;
        Ok(maxs[..nbk]
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max))
    }

    fn not_on_ranks(&self, what: &str) -> Result<()> {
        ensure!(
            !self.x.on_ranks(),
            "{what} does not run on ranks yet (MPI step W5)"
        );
        Ok(())
    }

    fn product<K: Entry<Args = e::ProductArgs>>(
        &mut self,
        val: Buf,
        x: Buf,
        out: Buf,
    ) -> Result<()> {
        check(&[out], &[val, x])?;
        let args = e::ProductArgs {
            m: self.m,
            val: self.r(val),
            x: self.r(x),
            out: self.r(out),
        };
        self.go::<K>(self.nc, &args)?;
        self.x.exchange(&[out])
    }
}

/// The entries `at..at + n` of an array of the device.
fn part(r: Raw<f64>, at: usize, n: usize) -> Raw<f64> {
    debug_assert!((at + n) as u64 <= r.len);
    Raw::new(r.ptr + (at * std::mem::size_of::<f64>()) as u64, n)
}

/// Fails when an output is also an input or appears twice.
fn check(outs: &[Buf], inputs: &[Buf]) -> Result<()> {
    for (i, o) in outs.iter().enumerate() {
        ensure!(
            !inputs.contains(o) && !outs[..i].contains(o),
            "flow device: output buffer {o:?} is also an input"
        );
    }
    Ok(())
}

/// The heated wall slots of the boiling (MP4): per slot the near-wall
/// cell, area, wall distance and heat flux; the near-wall cells with the
/// start of their slots.
#[derive(Debug, Clone, Copy)]
struct BoilSlots {
    cell: Raw<u32>,
    area: Buf,
    y: Buf,
    q: Buf,
    wcell: Raw<u32>,
    wptr: Raw<u32>,
    n: usize,
}

impl<E: Exec> FlowDevice for KernelFlow<E> {
    fn release(&mut self) {
        self.x.release();
    }

    fn name(&self) -> String {
        self.x.name()
    }

    fn device(&self) -> String {
        self.x.device()
    }

    fn alloc(&mut self, n: usize) -> Result<Buf> {
        self.x.alloc(n)
    }

    #[track_caller]
    fn upload(&mut self, b: Buf, v: &[f64]) -> Result<()> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        // the executor checks the length (on ranks a cell buffer takes the
        // own cells or the own and halo cells)
        self.x.upload(b, v)?;
        self.book(loc, false, v.len(), t);
        Ok(())
    }

    #[track_caller]
    fn download(&mut self, b: Buf) -> Result<Vec<f64>> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let v = self.x.download(b)?;
        self.book(loc, true, v.len(), t);
        Ok(v)
    }

    #[track_caller]
    fn download_with_halo(&mut self, b: Buf) -> Result<Vec<f64>> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let v = self.x.download_with_halo(b)?;
        self.book(loc, true, v.len(), t);
        Ok(v)
    }

    fn take_transfers(&mut self) -> super::TransferBook {
        std::mem::take(&mut self.transfers)
    }

    fn comm(&self) -> Option<foehncraft_mesh::decompose::SharedComm> {
        self.x.comm()
    }

    fn copy(&mut self, src: Buf, dst: Buf) -> Result<()> {
        if src != dst {
            self.x.copy(src, dst)?;
        }
        Ok(())
    }

    fn fill(&mut self, b: Buf, v: f64) -> Result<()> {
        let r = self.r(b);
        self.lin::<e::Fill>(
            r.len as usize,
            e::LinArgs {
                a: v,
                b: 0.0,
                x: Raw::EMPTY,
                y: Raw::EMPTY,
                out: r,
            },
        )
    }

    fn schur_diagonal(&mut self, out: Buf, a: f64, b: f64, ds: Buf, dc: Buf) -> Result<()> {
        let r = self.r(out);
        let args = e::LinArgs {
            a,
            b,
            x: self.r(ds),
            y: self.r(dc),
            out: r,
        };
        self.lin::<e::SchurDiagonal>(r.len as usize, args)
    }

    fn pseudo_coefficient(
        &mut self,
        out: Buf,
        inv_dt: f64,
        cells: Option<Buf>,
        factor: f64,
        num: Option<Buf>,
        den: Option<Buf>,
    ) -> Result<()> {
        let ins: Vec<Buf> = num.into_iter().chain(den).chain(cells).collect();
        check(&[out], &ins)?;
        let opt = |b: Option<Buf>| b.map_or(Raw::EMPTY, |b| self.r(b));
        let args = e::PseudoArgs {
            m: self.m,
            inv_dt,
            cells: opt(cells),
            factor,
            num: opt(num),
            den: opt(den),
            out: self.r(out),
        };
        self.go::<e::PseudoCoefficient>(self.nc, &args)?;
        self.x.exchange(&[out])
    }

    fn scaled_difference(&mut self, out: Buf, a: f64, x: Buf, y: Buf) -> Result<()> {
        let r = self.r(out);
        let args = e::LinArgs {
            a,
            b: 0.0,
            x: self.r(x),
            y: self.r(y),
            out: r,
        };
        self.lin::<e::ScaledDifference>(r.len as usize, args)
    }

    fn squares_add(&mut self, v: Buf3, out: Buf) -> Result<()> {
        check(&[out], &v.all())?;
        let args = e::VecArgs {
            s: Raw::EMPTY,
            v: self.r3(v),
            out3: Raw3::default(),
            out: self.r(out),
        };
        self.go::<e::SquaresAdd>(self.r(out).len as usize, &args)
    }

    fn scale_vector(&mut self, s: Buf, v: Buf3, out: Buf3) -> Result<()> {
        check(&out.all(), &[s])?;
        let args = e::VecArgs {
            s: self.r(s),
            v: self.r3(v),
            out3: self.r3(out),
            out: Raw::EMPTY,
        };
        self.go::<e::ScaleVector>(self.r(s).len as usize, &args)
    }

    fn product(&mut self, out: Buf, a: f64, x: Buf, y: Buf) -> Result<()> {
        let r = self.r(out);
        let args = e::LinArgs {
            a,
            b: 0.0,
            x: self.r(x),
            y: self.r(y),
            out: r,
        };
        self.lin::<e::Product>(r.len as usize, args)
    }

    fn lincomb(&mut self, out: Buf, a: f64, x: Buf, b: f64, y: Buf) -> Result<()> {
        let r = self.r(out);
        let args = e::LinArgs {
            a,
            b,
            x: self.r(x),
            y: self.r(y),
            out: r,
        };
        self.lin::<e::Lincomb>(r.len as usize, args)
    }

    fn sum_sq(&mut self, x: Buf) -> Result<f64> {
        let r = self.r(x);
        self.sum_sq_raw(r)
    }

    fn dot(&mut self, x: Buf, y: Buf) -> Result<f64> {
        let (rx, ry) = (self.r(x), self.r(y));
        ensure!(
            rx.len == ry.len,
            "dot product of {} and {} values",
            rx.len,
            ry.len
        );
        if let Some(v) = self.x.exact_dot(rx, Some(ry)) {
            return Ok(v);
        }
        let n = rx.len as usize;
        let nbk = n.div_ceil(BLOCK);
        let mut out = self.r(self.blocks);
        ensure!(nbk as u64 <= out.len, "dot product of {n} values: too long");
        out.len = nbk as u64;
        let a = e::DotArgs { x: rx, y: ry, out };
        self.go::<e::BlockDot>(nbk, &a)?;
        let sums = self.x.download(self.blocks)?;
        Ok(combine_block_sums(&sums[..nbk]))
    }

    fn min_max(&mut self, x: Buf) -> Result<(f64, f64)> {
        let r = self.r(x);
        if let Some(v) = self.x.exact_min_max(r) {
            return Ok(v);
        }
        let nbk = (r.len as usize).div_ceil(BLOCK);
        let (mut o1, mut o2) = (self.r(self.blocks), self.r(self.blocks2));
        ensure!(
            nbk as u64 <= o1.len,
            "minimum and maximum of {} values: too long",
            r.len
        );
        o1.len = nbk as u64;
        o2.len = nbk as u64;
        self.go::<e::BlockMinMax>(
            nbk,
            &e::BlockArgs {
                x: r,
                out: o1,
                out2: o2,
            },
        )?;
        let mins = self.x.download(self.blocks)?;
        let maxs = self.x.download(self.blocks2)?;
        Ok((
            mins[..nbk].iter().copied().fold(f64::INFINITY, f64::min),
            maxs[..nbk]
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max),
        ))
    }

    #[track_caller]
    fn value(&mut self, b: Buf, i: usize) -> Result<f64> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let v = self.x.value(b, i)?;
        self.book(loc, true, 1, t);
        Ok(v)
    }

    /// The values at `idx` picked on the device and copied alone (GPU plan
    /// G1a): the index list is uploaded once (kept, like the mesh arrays)
    /// and found again by its contents at the next call.
    #[track_caller]
    fn gather(&mut self, b: Buf, idx: &[u32]) -> Result<Vec<f64>> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        if idx.is_empty() {
            return Ok(Vec::new());
        }
        let (map, out) = self.pick_slot(idx)?;
        let a = e::PickArgs {
            src: self.r(b),
            map,
            out: self.r(out),
        };
        self.x.launch::<e::Pick>(idx.len(), &a)?;
        let v = self.x.download(out)?;
        self.book(loc, true, v.len(), t);
        Ok(v)
    }

    fn on_host(&self, f: &mut (dyn FnMut() + Send)) {
        self.x.on_host(f)
    }

    /// As `gather` for several buffers: one packed copy (D498 stage D).
    #[track_caller]
    fn gather_kept(&mut self, bufs: &[Buf], idx: &[u32]) -> Result<Vec<Vec<f64>>> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let n = idx.len();
        if n == 0 || bufs.is_empty() {
            return Ok(vec![Vec::new(); bufs.len()]);
        }
        let (map, slot) = {
            let (map, out) = self.pick_slot(idx)?;
            let slot = self.picks.iter().position(|p| p.out == out);
            (map, slot.expect("the list just found"))
        };
        let packed = self.packed_buffer(slot, bufs.len())?;
        for (k, &b) in bufs.iter().enumerate() {
            let a = e::PickArgs {
                src: self.r(b),
                map,
                out: part(self.r(packed), k * n, n),
            };
            self.x.launch::<e::Pick>(n, &a)?;
        }
        let v = self.x.download(packed)?;
        self.book(loc, true, v.len(), t);
        Ok(v.chunks_exact(n).map(<[f64]>::to_vec).collect())
    }

    /// As `scatter` for several buffers: one packed copy (D498 stage D).
    #[track_caller]
    fn scatter_kept(&mut self, bufs: &[Buf], idx: &[u32], values: &[&[f64]]) -> Result<()> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let n = idx.len();
        ensure!(
            values.len() == bufs.len() && values.iter().all(|v| v.len() == n),
            "scatter_kept: one value per index and buffer"
        );
        if n == 0 || bufs.is_empty() {
            return Ok(());
        }
        let (map, slot) = {
            let (map, out) = self.pick_slot(idx)?;
            let slot = self.picks.iter().position(|p| p.out == out);
            (map, slot.expect("the list just found"))
        };
        let packed = self.packed_buffer(slot, bufs.len())?;
        check(bufs, &[packed])?;
        self.x.upload(packed, &values.concat())?;
        for (k, &b) in bufs.iter().enumerate() {
            let a = e::PickArgs {
                src: part(self.r(packed), k * n, n),
                map,
                out: self.r(b),
            };
            self.x.launch::<e::Put>(n, &a)?;
        }
        self.book(loc, false, n * bufs.len(), t);
        Ok(())
    }

    #[track_caller]
    fn matrix_change(&mut self, a: Buf, slot: usize, kept: &[f64]) -> Result<f64> {
        let loc = std::panic::Location::caller();
        self.not_on_ranks("the comparison of two matrices")?;
        let x = self.r(a);
        ensure!(
            kept.len() as u64 == x.len,
            "matrix_change: a matrix of {} values and a kept one of {}",
            x.len,
            kept.len()
        );
        if self.kept.slots.len() <= slot {
            self.kept.slots.resize_with(slot + 1, || None);
        }
        let held = match &self.kept.slots[slot] {
            Some((v, b)) if v == kept => *b,
            other => {
                let b = match other {
                    Some((v, b)) if v.len() == kept.len() => *b,
                    _ => self.x.alloc_plain(kept.len())?,
                };
                let t = std::time::Instant::now();
                self.x.upload(b, kept)?;
                self.book(loc, false, kept.len(), t);
                self.kept.slots[slot] = Some((kept.to_vec(), b));
                b
            }
        };
        let y = self.r(held);
        let (num, den) = match self.x.exact_change(x, y) {
            Some(v) => v,
            None => {
                let nbk = kept.len().div_ceil(BLOCK);
                let sums = match self.kept.sums {
                    Some(s) if self.r(s[0]).len as usize >= nbk => s,
                    _ => [self.x.alloc_plain(nbk)?, self.x.alloc_plain(nbk)?],
                };
                self.kept.sums = Some(sums);
                let args = e::ChangeArgs {
                    x,
                    y,
                    num: self.r(sums[0]),
                    den: self.r(sums[1]),
                };
                self.go::<e::BlockChange>(nbk, &args)?;
                let num = self.x.download(sums[0])?;
                let den = self.x.download(sums[1])?;
                (
                    combine_block_sums(&num[..nbk]),
                    combine_block_sums(&den[..nbk]),
                )
            }
        };
        Ok(if den > 0.0 { num / den } else { f64::INFINITY })
    }

    #[track_caller]
    fn porous_sink(&mut self, a: &super::PorousSinkOps<'_>) -> Result<()> {
        let loc = std::panic::Location::caller();
        ensure!(
            a.region.len() == a.cells.len()
                && a.cells.iter().all(|&c| (c as usize) < self.nc)
                && a.region
                    .iter()
                    .all(|&r| (r as usize + 1) * e::POROUS_TABLE <= a.tensors.len())
                && (a.relative.is_empty() || a.relative.len() == self.nc),
            "porous_sink: the lists do not fit the mesh"
        );
        if a.cells.is_empty() {
            return Ok(());
        }
        let same = self
            .porous
            .as_ref()
            .is_some_and(|p| p.cells == a.cells && p.region == a.region);
        if !same {
            let maps = [self.x.alloc_u32(a.cells)?, self.x.alloc_u32(a.region)?];
            let b = self.x.alloc_plain(a.tensors.len())?;
            self.porous = Some(PorousSlot {
                cells: a.cells.to_vec(),
                region: a.region.to_vec(),
                maps,
                tensors: (Vec::new(), b),
                relative: None,
            });
        }
        let mut p = self.porous.take().expect("set above");
        if p.tensors.0 != a.tensors {
            let t = std::time::Instant::now();
            self.x.upload(p.tensors.1, a.tensors)?;
            self.book(loc, false, a.tensors.len(), t);
            p.tensors.0 = a.tensors.to_vec();
        }
        // a wick that is wet everywhere divides by 1: no array
        let relative = if a.relative.iter().all(|&k| k == 1.0) {
            Raw::EMPTY
        } else {
            let (v, b) = match p.relative.take() {
                Some(r) => r,
                None => (Vec::new(), self.x.alloc(self.nc)?),
            };
            if v != a.relative {
                let t = std::time::Instant::now();
                self.x.upload(b, a.relative)?;
                self.book(loc, false, a.relative.len(), t);
            }
            p.relative = Some((a.relative.to_vec(), b));
            self.r(b)
        };
        let outs = [
            a.diag.x, a.diag.y, a.diag.z, a.rhs.x, a.rhs.y, a.rhs.z, a.d, a.ds, a.dc,
        ];
        check(&outs, &a.u.all())?;
        let args = e::PorousSinkArgs {
            cells: p.maps[0],
            region: p.maps[1],
            tensors: self.r(p.tensors.1),
            relative,
            volume: self.m.volume,
            rho: self.m.rho,
            mu: a.mu,
            alpha: a.alpha,
            theta: a.theta,
            u: self.r3(a.u),
            diag: self.r3(a.diag),
            rhs: self.r3(a.rhs),
            d: self.r(a.d),
            ds: self.r(a.ds),
            dc: self.r(a.dc),
        };
        self.porous = Some(p);
        self.go::<e::PorousSink>(a.cells.len(), &args)?;
        self.x.exchange(&outs)
    }

    /// The values `v` put at `idx` on the device (GPU plan G6): they go up
    /// alone, into the buffer of the index list.
    #[track_caller]
    fn scatter(&mut self, b: Buf, idx: &[u32], v: &[f64]) -> Result<()> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        ensure!(
            idx.len() == v.len(),
            "flow device: {} values for {} indices",
            v.len(),
            idx.len()
        );
        if idx.is_empty() {
            return Ok(());
        }
        let (map, staged) = self.pick_slot(idx)?;
        check(&[b], &[staged])?;
        self.x.upload(staged, v)?;
        let a = e::PickArgs {
            src: self.r(staged),
            map,
            out: self.r(b),
        };
        self.x.launch::<e::Put>(idx.len(), &a)?;
        self.book(loc, false, v.len(), t);
        Ok(())
    }

    /// The values of `bufs` at `idx` picked on the device (GPU plan G8):
    /// the index list goes up as numbers, each buffer is picked into one
    /// packed array, and that array alone comes down.
    #[track_caller]
    fn gather_many(&mut self, bufs: &[Buf], idx: &[u32]) -> Result<Vec<Vec<f64>>> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let n = idx.len();
        if n == 0 || bufs.is_empty() {
            return Ok(vec![Vec::new(); bufs.len()]);
        }
        if !self.sparse(bufs, idx)? {
            let mut out = Vec::with_capacity(bufs.len());
            for &b in bufs {
                let t = std::time::Instant::now();
                let v = self.x.download(b)?;
                self.book(loc, true, v.len(), t);
                out.push(idx.iter().map(|&i| v[i as usize]).collect());
            }
            return Ok(out);
        }
        let ((bi, ci), (bv, _)) = self.scratch_pair(n, n * bufs.len())?;
        let mut list = vec![0.0; ci];
        for (l, &i) in list.iter_mut().zip(idx) {
            *l = f64::from(i);
        }
        self.x.upload(bi, &list)?;
        self.book(loc, false, ci, t);
        let t = std::time::Instant::now();
        for (k, &b) in bufs.iter().enumerate() {
            let a = e::AtArgs {
                field: self.r(b),
                idx: self.r(bi),
                values: self.r(bv),
                offset: (k * n) as u64,
            };
            self.x.launch::<e::PickAt>(n, &a)?;
        }
        let v = self.x.download(bv)?;
        self.book(loc, true, v.len(), t);
        Ok((0..bufs.len())
            .map(|k| v[k * n..(k + 1) * n].to_vec())
            .collect())
    }

    /// The parcels of a pass on the device (GPU plan G8): the mesh of the
    /// walk goes up once, each pass the packed parcels (and the gas values
    /// the host computes) go up and the packed results come down; velocity
    /// and gradient are read where they are. Not on ranks, and not after
    /// the mesh arrays changed (a moving mesh): the host tracks then.
    #[track_caller]
    fn track_parcels(&mut self, job: &super::ParcelJob<'_>) -> Result<Option<Vec<f64>>> {
        use foehncraft_kernels::parcel_track as pt;
        let loc = std::panic::Location::caller();
        if self.x.on_ranks() {
            return Ok(None);
        }
        let shape = pt::Shape {
            records: job.shape.records.min(pt::MAX_RECORDS),
            eddies: job.shape.eddies,
            vapour: job.shape.vapour,
            resume: job.shape.resume,
        };
        ensure!(
            shape.vapour == job.cfg.evaporation.is_some(),
            "track_parcels: the layout of the parcels and the evaporation of the pass differ"
        );
        let n = job.input.len() / shape.input();
        let stride = shape.output();
        if n == 0 {
            return Ok(Some(Vec::new()));
        }
        let (nc, nf) = (job.mesh.cell_h.len(), job.mesh.face_area.len());
        if nc != self.nc
            || job.centroid.len() != nc
            || job.mesh.face_rule.len() != nf
            || job
                .heat
                .is_some_and(|h| h.cp.len() != nc || h.k.len() != nc)
            || job
                .vapour
                .is_some_and(|v| v.m_gas.len() != nc || v.diff.len() != nc)
        {
            // the parcels move on another mesh than the flow of this device
            return Ok(None);
        }
        match &self.parcel_mesh {
            Some((stamp, _)) if *stamp == job.stamp => {}
            // the device arrays are kept for the run: a mesh that changes
            // keeps the host tracker
            Some(_) => return Ok(None),
            None => {
                let t = std::time::Instant::now();
                let mut up = 0;
                let w = &job.mesh.walk;
                let mut plain = |x: &mut E, v: &[f64]| -> Result<Buf> {
                    let b = x.alloc_plain(v.len().max(1))?;
                    if !v.is_empty() {
                        x.upload(b, v)?;
                    }
                    up += v.len();
                    Ok(b)
                };
                // one byte per entry, four to a word in memory order
                let words = |v: &[u8]| -> Vec<u32> {
                    v.chunks(4)
                        .map(|c| {
                            let mut b = [0u8; 4];
                            b[..c.len()].copy_from_slice(c);
                            u32::from_ne_bytes(b)
                        })
                        .collect()
                };
                let points = plain(&mut self.x, w.points.as_flattened())?;
                let apex = plain(&mut self.x, w.apex.as_flattened())?;
                let fan = plain(&mut self.x, w.fan.as_flattened())?;
                let plane = if w.plane.is_empty() {
                    None
                } else {
                    Some(plain(&mut self.x, w.plane.as_flattened())?)
                };
                let centroid = plain(&mut self.x, job.centroid.as_flattened())?;
                let cell_h = plain(&mut self.x, job.mesh.cell_h)?;
                let face_area = plain(&mut self.x, job.mesh.face_area.as_flattened())?;
                let face_restitution =
                    plain(&mut self.x, job.mesh.face_restitution.as_flattened())?;
                // density, temperature, c_p, k, and for drops that
                // evaporate the molar mass of the gas and the diffusivity
                let gas = [
                    self.x.alloc_plain(nc)?,
                    self.x.alloc_plain(nc)?,
                    self.x.alloc_plain(nc)?,
                    self.x.alloc_plain(nc)?,
                    self.x.alloc_plain(nc)?,
                    self.x.alloc_plain(nc)?,
                ];
                let pm = ParcelMesh {
                    points,
                    apex,
                    fan,
                    plane,
                    centroid,
                    cell_h,
                    face_area,
                    face_restitution,
                    face_ptr: self.x.alloc_u32(w.face_ptr)?,
                    face_nodes: self.x.alloc_u32(w.face_nodes)?,
                    owner: self.x.alloc_u32(w.owner)?,
                    neighbour: self.x.alloc_u32(w.neighbour)?,
                    cell_ptr: self.x.alloc_u32(w.cell_ptr)?,
                    cell_faces: self.x.alloc_u32(w.cell_faces)?,
                    convex: if w.convex.is_empty() {
                        Raw::EMPTY
                    } else {
                        self.x.alloc_u32(&words(w.convex))?
                    },
                    face_rule: self.x.alloc_u32(&words(job.mesh.face_rule))?,
                    gas,
                };
                self.book(loc, false, up, t);
                self.parcel_mesh = Some((job.stamp, pm));
            }
        }
        let t = std::time::Instant::now();
        let mut up = 0;
        let ((bi, ci), (bo, _)) = self.scratch_pair(n * shape.input(), n * stride)?;
        let mut packed = vec![0.0; ci];
        packed[..job.input.len()].copy_from_slice(job.input);
        self.x.upload(bi, &packed)?;
        up += ci;
        let pm = &self.parcel_mesh.as_ref().expect("set above").1;
        let gas = pm.gas;
        // the gas of a pass is frozen: the parcels that go on in a later
        // round of the pass read what went up for its first round
        let first = !shape.resume;
        if let Some(rho) = job.rho
            && first
        {
            self.x.upload(gas[0], rho)?;
            up += rho.len();
        }
        let mut t_raw = Raw::EMPTY;
        if let Some(h) = job.heat {
            match h.t {
                super::ParcelTemperature::Device(b) => t_raw = self.r(b),
                super::ParcelTemperature::Host(v) => {
                    if first {
                        self.x.upload(gas[1], v)?;
                        up += v.len();
                    }
                    t_raw = self.r(gas[1]);
                }
            }
            // the properties go up when a value changed
            let mut sum = 0xcbf2_9ce4_8422_2325u64;
            if first {
                for x in h.cp.iter().chain(h.k) {
                    sum = (sum ^ x.to_bits()).wrapping_mul(0x0000_0100_0000_01b3);
                }
            }
            if first && self.parcel_props != Some(sum) {
                self.x.upload(gas[2], h.cp)?;
                self.x.upload(gas[3], h.k)?;
                up += 2 * nc;
                self.parcel_props = Some(sum);
            }
        }
        // the vapour: its fraction is read where the species equation
        // keeps it; what the host makes of it goes up with every pass
        if let Some(v) = job.vapour
            && first
        {
            self.x.upload(gas[4], v.m_gas)?;
            self.x.upload(gas[5], v.diff)?;
            up += 2 * nc;
        }
        self.book(loc, false, up, t);
        let pm = &self.parcel_mesh.as_ref().expect("set above").1;
        let ev = job.cfg.evaporation.unwrap_or(pt::Evaporation::NONE);
        let heat = |b: Buf| {
            if job.heat.is_some() {
                self.r(b)
            } else {
                Raw::EMPTY
            }
        };
        let a = pt::ParcelTrackArgs {
            points: self.r(pm.points),
            apex: self.r(pm.apex),
            fan: self.r(pm.fan),
            plane: pm.plane.map_or(Raw::EMPTY, |b| self.r(b)),
            centroid: self.r(pm.centroid),
            cell_h: self.r(pm.cell_h),
            face_area: self.r(pm.face_area),
            face_restitution: self.r(pm.face_restitution),
            face_ptr: pm.face_ptr,
            face_nodes: pm.face_nodes,
            owner: pm.owner,
            neighbour: pm.neighbour,
            cell_ptr: pm.cell_ptr,
            cell_faces: pm.cell_faces,
            convex: pm.convex,
            face_rule: pm.face_rule,
            u: self.r3(job.u),
            grad_u: self.rg(&job.grad_u),
            rho: if job.rho.is_some() {
                self.r(pm.gas[0])
            } else {
                Raw::EMPTY
            },
            t: t_raw,
            cp: heat(pm.gas[2]),
            k: heat(pm.gas[3]),
            tke: job.turbulence.map_or(Raw::EMPTY, |t| self.r(t.0)),
            second: job.turbulence.map_or(Raw::EMPTY, |t| self.r(t.1)),
            y: job.vapour.map_or(Raw::EMPTY, |v| self.r(v.y)),
            m_gas: job.vapour.map_or(Raw::EMPTY, |_| self.r(pm.gas[4])),
            diff: job.vapour.map_or(Raw::EMPTY, |_| self.r(pm.gas[5])),
            input: self.r(bi),
            output: self.r(bo),
            rho0: job.rho0,
            mu: job.mu,
            gravity: job.cfg.gravity,
            rho_l: job.cfg.rho_l,
            cp_l: job.cfg.cp_l,
            max_reynolds_change: job.cfg.max_reynolds_change,
            max_courant: job.cfg.max_courant,
            max_substeps: job.cfg.max_substeps,
            max_eddies: job.cfg.max_eddies,
            p0: job.vapour.map_or(101_325.0, |v| v.p0),
            max_mass_change: ev.max_mass_change,
            max_temperature_change: ev.max_temperature_change,
            min_diameter: ev.min_diameter,
            latent: ev.latent,
            latent_t: ev.latent_t,
            gases: ev.gases,
            carrier: ev.carrier,
            n_cells: nc as u64,
            n_faces: nf as u64,
            periodic_start: job.mesh.walk.periodic_start as u64,
            step_limit: job.mesh.step_limit,
            records: shape.records as u32,
            two_way: u32::from(job.cfg.two_way),
            eddies: shape.eddies as u32,
            epsilon: u32::from(job.turbulence.is_some_and(|t| t.2)),
            evaporation: ev.model,
            liquid: ev.liquid,
            film: ev.film,
            resume: u32::from(shape.resume),
        };
        self.x.launch_heavy::<e::ParcelTrack>(n, &a)?;
        // (the time of the kernel is not a copy)
        let t = std::time::Instant::now();
        let mut out = self.x.download(bo)?;
        out.truncate(n * stride);
        self.book(loc, true, n * stride, t);
        Ok(Some(out))
    }

    /// The reverse of `gather_many` (GPU plan G8): the index list and the
    /// packed values go up, each buffer takes its values on the device.
    #[track_caller]
    fn scatter_many(&mut self, bufs: &[Buf], idx: &[u32], values: &[Vec<f64>]) -> Result<()> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let n = idx.len();
        ensure!(
            values.len() == bufs.len() && values.iter().all(|v| v.len() == n),
            "scatter_many: one value per index and buffer"
        );
        if n == 0 || bufs.is_empty() {
            return Ok(());
        }
        if !self.sparse(bufs, idx)? {
            for (&b, x) in bufs.iter().zip(values) {
                let t = std::time::Instant::now();
                let mut v = self.x.download(b)?;
                self.book(loc, true, v.len(), t);
                for (&i, &xi) in idx.iter().zip(x) {
                    v[i as usize] = xi;
                }
                let t = std::time::Instant::now();
                self.x.upload(b, &v)?;
                self.book(loc, false, v.len(), t);
            }
            return Ok(());
        }
        let ((bi, ci), (bv, cv)) = self.scratch_pair(n, n * bufs.len())?;
        let mut list = vec![0.0; ci];
        for (l, &i) in list.iter_mut().zip(idx) {
            *l = f64::from(i);
        }
        let mut packed = vec![0.0; cv];
        for (k, v) in values.iter().enumerate() {
            packed[k * n..(k + 1) * n].copy_from_slice(v);
        }
        self.x.upload(bi, &list)?;
        self.x.upload(bv, &packed)?;
        self.book(loc, false, ci + cv, t);
        for (k, &b) in bufs.iter().enumerate() {
            let a = e::AtArgs {
                field: self.r(b),
                idx: self.r(bi),
                values: self.r(bv),
                offset: (k * n) as u64,
            };
            self.x.launch::<e::PutAt>(n, &a)?;
        }
        Ok(())
    }

    fn subtract(&mut self, b: Buf, s: f64) -> Result<()> {
        let r = self.r(b);
        self.lin::<e::Subtract>(
            r.len as usize,
            e::LinArgs {
                a: s,
                b: 0.0,
                x: Raw::EMPTY,
                y: Raw::EMPTY,
                out: r,
            },
        )
    }

    fn scale_entry(&mut self, b: Buf, i: usize, s: f64) -> Result<()> {
        let r = self.r(b);
        ensure!(i < r.len as usize, "scale_entry: index {i} out of range");
        self.lin::<e::ScaleEntry>(
            1,
            e::LinArgs {
                a: s,
                b: i as f64,
                x: Raw::EMPTY,
                y: Raw::EMPTY,
                out: r,
            },
        )
    }

    fn boundary_values(&mut self, a: &BoundaryArgs) -> Result<()> {
        let outs = [a.ub.x, a.ub.y, a.ub.z, a.pb];
        let mut ins = vec![a.p, a.mass_flux];
        ins.extend(a.u.all());
        ins.extend(a.grad_p.all());
        ins.extend(a.ub_set.all());
        for g in &a.grad_u {
            ins.extend(g.all());
        }
        check(&outs, &ins)?;
        let args = e::BoundaryValuesArgs {
            m: self.m,
            mass_flux: self.r(a.mass_flux),
            u: self.r3(a.u),
            grad_u: self.rg(&a.grad_u),
            p: self.r(a.p),
            grad_p: self.r3(a.grad_p),
            ub_set: self.r3(a.ub_set),
            ub: self.r3(a.ub),
            pb: self.r(a.pb),
        };
        self.go::<e::BoundaryValues>(self.nb, &args)
    }

    fn gradient(&mut self, w: Lsq, phi: Buf, mask: Mask, value: Buf, out: Buf3) -> Result<()> {
        check(&out.all(), &[phi, value])?;
        self.constants(mask, value)?;
        let args = e::GradientArgs {
            m: self.m,
            w: match w {
                Lsq::Velocity => self.lsq_u,
                Lsq::Pressure => self.lsq_p,
            },
            phi: self.r(phi),
            bc_a: self.r(self.mask(mask)),
            bc_b: self.r(self.scratch),
            jump: Raw::EMPTY,
            vector: Raw3::default(),
            component: 0,
            out: self.r3(out),
        };
        self.go::<e::Gradient>(self.nc, &args)?;
        self.x.exchange(&out.all())
    }

    fn velocity_gradient(&mut self, u: Buf3, ub: Buf3, out: [Buf3; 3]) -> Result<()> {
        for (i, (ui, bi)) in u.all().into_iter().zip(ub.all()).enumerate() {
            let o = out[i];
            let mut ins = vec![bi];
            ins.extend(u.all());
            check(&o.all(), &ins)?;
            self.constants(Mask::Velocity, bi)?;
            let args = e::GradientArgs {
                m: self.m,
                w: self.lsq_u,
                phi: self.r(ui),
                bc_a: self.r(self.mask(Mask::Velocity)),
                bc_b: self.r(self.scratch),
                jump: Raw::EMPTY,
                vector: self.r3(u),
                component: i as u64,
                out: self.r3(o),
            };
            self.go::<e::Gradient>(self.nc, &args)?;
            self.x.exchange(&o.all())?;
        }
        Ok(())
    }

    fn limiter(
        &mut self,
        u: Buf3,
        component: usize,
        value: Buf,
        grad: Buf3,
        eps2: Eps2,
        out: Buf,
    ) -> Result<()> {
        let phi = u.all()[component];
        let mut ins = vec![phi, value];
        ins.extend(grad.all());
        check(&[out], &ins)?;
        self.constants(Mask::Velocity, value)?;
        let e2 = self.eps2_raw(eps2)?;
        let args = e::LimiterArgs {
            m: self.m,
            phi: self.r(phi),
            bc_a: self.r(self.mask(Mask::Velocity)),
            bc_b: self.r(self.scratch),
            jump: Raw::EMPTY,
            grad: self.r3(grad),
            eps2: e2,
            vector: self.r3(u),
            component: component as u64,
            out: self.r(out),
        };
        self.go::<e::Limiter>(self.nc, &args)?;
        self.x.exchange(&[out])
    }

    fn gradient_with(
        &mut self,
        w: Buf3,
        phi: Buf,
        bc_a: Buf,
        bc_b: Buf,
        jump: Option<Buf>,
        out: Buf3,
    ) -> Result<()> {
        let mut ins = vec![phi, bc_a, bc_b];
        ins.extend(jump);
        ins.extend(w.all());
        check(&out.all(), &ins)?;
        let args = e::GradientArgs {
            m: self.m,
            w: self.r3(w),
            phi: self.r(phi),
            bc_a: self.r(bc_a),
            bc_b: self.r(bc_b),
            jump: jump.map_or(Raw::EMPTY, |b| self.r(b)),
            vector: Raw3::default(),
            component: 0,
            out: self.r3(out),
        };
        self.go::<e::Gradient>(self.nc, &args)?;
        self.x.exchange(&out.all())
    }

    fn limiter_with(
        &mut self,
        phi: Buf,
        bc_a: Buf,
        bc_b: Buf,
        jump: Option<Buf>,
        grad: Buf3,
        eps2: Eps2,
        out: Buf,
    ) -> Result<()> {
        let mut ins = vec![phi, bc_a, bc_b];
        ins.extend(jump);
        ins.extend(grad.all());
        check(&[out], &ins)?;
        let e2 = self.eps2_raw(eps2)?;
        let args = e::LimiterArgs {
            m: self.m,
            phi: self.r(phi),
            bc_a: self.r(bc_a),
            bc_b: self.r(bc_b),
            jump: jump.map_or(Raw::EMPTY, |b| self.r(b)),
            grad: self.r3(grad),
            eps2: e2,
            vector: Raw3::default(),
            component: 0,
            out: self.r(out),
        };
        self.go::<e::Limiter>(self.nc, &args)?;
        self.x.exchange(&[out])
    }

    fn scalar_faces(&mut self, a: &ScalarFaceArgs) -> Result<()> {
        let mut ins = vec![a.bc_a, a.bc_b, a.mass_flux, a.gamma, a.phi, a.psi];
        ins.extend(a.grad.all());
        check(&[a.cp, a.cn, a.bf], &ins)?;
        let args = e::ScalarFaceArgs {
            m: self.m,
            bc_a: self.r(a.bc_a),
            bc_b: self.r(a.bc_b),
            jump: a.jump.map_or(Raw::EMPTY, |b| self.r(b)),
            mass_flux: self.r(a.mass_flux),
            gamma: self.r(a.gamma),
            phi: self.r(a.phi),
            grad: self.r3(a.grad),
            psi: self.r(a.psi),
            blend: a.blend,
            central: a.central,
            beta: a.beta,
            nonorth: a.nonorth,
            nonorth_limit: -1.0,
            bound: a.bound,
            cp: self.r(a.cp),
            cn: self.r(a.cn),
            bf: self.r(a.bf),
        };
        self.go::<e::ScalarFaces>(self.nf, &args)
    }

    fn scalar_rows(&mut self, a: &ScalarRowArgs) -> Result<()> {
        let mut ins = vec![a.cp, a.cn, a.bf, a.mass_flux, a.phi];
        ins.extend(a.su);
        ins.extend(a.sp);
        if let Some((m, v)) = a.fix {
            ins.push(m);
            ins.push(v);
        }
        if let Some(t) = &a.time {
            ins.push(t.old);
            ins.push(t.old2);
        }
        ins.extend(a.pseudo);
        ins.extend(a.capacity);
        check(&[a.val, a.rhs, a.diag, a.order], &ins)?;
        let opt = |b: Option<Buf>| b.map_or(Raw::EMPTY, |b| self.r(b));
        let (transient, inv_dt, coef, old, old2, (lo, hi)) = match &a.time {
            Some(t) => (
                1,
                t.inv_dt,
                t.a,
                self.r(t.old),
                if t.a[2] != 0.0 {
                    self.r(t.old2)
                } else {
                    Raw::EMPTY
                },
                t.bounds,
            ),
            None => (
                0,
                0.0,
                [1.0, 0.0, 0.0],
                Raw::EMPTY,
                Raw::EMPTY,
                (f64::NEG_INFINITY, f64::INFINITY),
            ),
        };
        let args = e::ScalarRowArgs {
            m: self.m,
            cp: self.r(a.cp),
            cn: self.r(a.cn),
            bf: self.r(a.bf),
            mass_flux: self.r(a.mass_flux),
            phi: self.r(a.phi),
            su: opt(a.su),
            sp: opt(a.sp),
            alpha: a.alpha,
            transient,
            inv_dt,
            a: coef,
            old,
            old2,
            lo,
            hi,
            fix_mask: a.fix.map_or(Raw::EMPTY, |(m, _)| self.r(m)),
            fix_val: a.fix.map_or(Raw::EMPTY, |(_, v)| self.r(v)),
            pseudo: opt(a.pseudo),
            capacity: opt(a.capacity),
            positive: u32::from(a.positive),
            val: self.r(a.val),
            rhs: self.r(a.rhs),
            diag: self.r(a.diag),
            order: self.r(a.order),
        };
        self.go::<e::ScalarRows>(self.nc, &args)?;
        self.x.exchange(&[a.rhs, a.diag, a.order])
    }

    fn scalar_scale(
        &mut self,
        phi: Buf,
        rhs: Buf,
        diag: Buf,
        alpha: f64,
        pseudo: Option<Buf>,
    ) -> Result<f64> {
        let nc = self.nc;
        let mut v = self.r(self.rs_v);
        let mut w = self.r(self.rs_w);
        v.len = nc as u64;
        w.len = nc as u64;
        let args = e::ScalarScaleArgs {
            phi: self.r(phi),
            rhs: self.r(rhs),
            diag: self.r(diag),
            alpha,
            pseudo: pseudo.map_or(Raw::EMPTY, |b| self.r(b)),
            v,
            w,
        };
        self.go::<e::ScalarScale>(nc, &args)?;
        let a = self.sum_sq_raw(v)?;
        let b = self.sum_sq_raw(w)?;
        Ok((a.sqrt() + b.sqrt()).max(f64::MIN_POSITIVE))
    }

    fn mass_flux(&mut self, a: &FluxArgs, out: Buf) -> Result<()> {
        let args = self.flux_args(a, out)?;
        self.go::<e::MassFlux>(self.nf, &args)
    }

    fn momentum_faces(&mut self, a: &MomentumFaceArgs) -> Result<()> {
        let outs = [a.cp, a.cn, a.bf.x, a.bf.y, a.bf.z];
        let mut ins = vec![a.mass_flux];
        ins.extend(a.u.all());
        ins.extend(a.uc.all());
        ins.extend(a.psi.all());
        ins.extend(a.ub.all());
        for g in &a.grad_u {
            ins.extend(g.all());
        }
        ins.extend(a.face_central);
        check(&outs, &ins)?;
        let args = e::MomentumFaceArgs {
            m: self.m,
            mass_flux: self.r(a.mass_flux),
            u: self.r3(a.u),
            uc: self.r3(a.uc),
            grad_u: self.rg(&a.grad_u),
            psi: self.r3(a.psi),
            ub: self.r3(a.ub),
            blend: a.blend,
            central: a.central,
            face_central: a.face_central.map_or(Raw::EMPTY, |b| self.r(b)),
            beta: a.beta,
            nonorth: a.nonorth,
            convection: a.convection,
            transposed: a.transposed,
            trace_free: a.trace_free,
            outflow_stress: a.outflow_stress,
            cp: self.r(a.cp),
            cn: self.r(a.cn),
            bf: self.r3(a.bf),
        };
        self.go::<e::MomentumFaces>(self.nf, &args)
    }

    fn sgs_cells(&mut self, a: &SgsOps) -> Result<()> {
        let mut ins: Vec<Buf> = a.grad_u.iter().flat_map(|g| g.all()).collect();
        ins.push(a.delta);
        check(&[a.nu], &ins)?;
        let args = self.sgs_args(a);
        self.go::<e::SgsCells>(self.nc, &args)?;
        // (ν_sgs is read at the faces)
        self.x.exchange(&[a.nu])
    }

    fn sgs_interface(&mut self, op: SgsInterfaceOp, b: &SgsInterfaceBufs) -> Result<()> {
        use SgsInterfaceOp as Op;
        let vectors = [b.u, b.grad, b.tau, b.force];
        let ins: Vec<Buf> = [
            b.alpha, b.alpha_s, b.gnorm, b.kappa, b.delta, b.k, b.nu, b.power, b.face, b.give,
            b.take,
        ]
        .into_iter()
        .flatten()
        .chain(vectors.into_iter().flatten().flat_map(|v| v.all()))
        .chain(b.grad_u.iter().flatten().flat_map(|v| v.all()))
        .collect();
        let outs: Vec<Buf> = [b.out, b.out2]
            .into_iter()
            .flatten()
            .chain(b.out3.into_iter().flat_map(|v| v.all()))
            .collect();
        check(&outs, &ins)?;
        // what the operation reads and writes, by name
        let have = |x: &[(bool, &str)]| -> Result<()> {
            for (there, name) in x {
                ensure!(
                    *there,
                    "flow device: the subgrid operation {op:?} needs {name}"
                );
            }
            Ok(())
        };
        let (al, de) = ((b.alpha.is_some(), "alpha"), (b.delta.is_some(), "delta"));
        let (gr, gn) = ((b.grad.is_some(), "grad"), (b.gnorm.is_some(), "gnorm"));
        let (u, gu) = ((b.u.is_some(), "u"), (b.grad_u.is_some(), "grad_u"));
        let (fa, k) = ((b.face.is_some(), "face"), (b.k.is_some(), "k"));
        let (o, o2, o3) = (
            (b.out.is_some(), "out"),
            (b.out2.is_some(), "out2"),
            (b.out3.is_some(), "out3"),
        );
        let f = |x: Option<Buf>| x.map_or(Raw::EMPTY, |x| self.r(x));
        let v = |x: Option<Buf3>| x.map_or(Raw3::default(), |x| self.r3(x));
        let args = e::SgsInterfaceArgs {
            m: self.m,
            grad_u: b.grad_u.map_or(
                RawGrad {
                    g: [Raw3::default(); 3],
                },
                |g| self.rg(&g),
            ),
            u: v(b.u),
            alpha: f(b.alpha),
            alpha_s: f(b.alpha_s),
            grad: v(b.grad),
            gnorm: f(b.gnorm),
            kappa: f(b.kappa),
            delta: f(b.delta),
            k: f(b.k),
            nu: f(b.nu),
            tau: v(b.tau),
            force: v(b.force),
            power: f(b.power),
            face: f(b.face),
            give: f(b.give),
            take: f(b.take),
            weight: b.weight,
            c: b.c,
            c2: b.c2,
            sigma: b.sigma,
            dt: b.dt,
            tiny: b.tiny,
            mode: u64::from(b.mode),
            out: f(b.out),
            out2: f(b.out2),
            out3: v(b.out3),
        };
        let (nc, nf) = (self.nc, self.nf);
        match op {
            Op::AlphaFlux => {
                have(&[al, de, o3])?;
                if b.mode == foehncraft_kernels::turb::sgs_interface::FLUX_BIMODAL {
                    have(&[gr, gn, gu])?;
                } else {
                    have(&[u])?;
                }
                self.go::<e::SgsAlphaFlux>(nc, &args)?;
            }
            Op::AlphaFaces => {
                have(&[(b.tau.is_some(), "tau"), o])?;
                return self.go::<e::SgsAlphaFaces>(nf, &args);
            }
            Op::AlphaRoom => {
                have(&[fa, al, o, o2])?;
                self.go::<e::SgsAlphaRoom>(nc, &args)?;
            }
            Op::AlphaLimit => {
                have(&[
                    fa,
                    (b.give.is_some(), "give"),
                    (b.take.is_some(), "take"),
                    o,
                ])?;
                return self.go::<e::SgsAlphaLimit>(nf, &args);
            }
            Op::AlphaUpdate => {
                have(&[fa, al, o])?;
                self.go::<e::SgsAlphaUpdate>(nc, &args)?;
            }
            Op::TensionCells => {
                have(&[gr, gn, (b.kappa.is_some(), "kappa"), u, de, o, o3])?;
                self.go::<e::SgsTensionCells>(nc, &args)?;
            }
            Op::TensionFaces => {
                have(&[fa, (b.force.is_some(), "force"), o])?;
                return self.go::<e::SgsTensionFaces>(nf, &args);
            }
            Op::Damping => {
                have(&[al, (b.alpha_s.is_some(), "alpha_s"), gn, de, o])?;
                self.go::<e::SgsInterfaceDamping>(nc, &args)?;
            }
            Op::KViscosity => {
                have(&[k, de, o])?;
                self.go::<e::SgsKViscosity>(nc, &args)?;
            }
            Op::KStart => {
                have(&[gu, de, o])?;
                self.go::<e::SgsKStart>(nc, &args)?;
            }
            Op::KSources => {
                have(&[k, (b.nu.is_some(), "nu"), gu, de, o, o2])?;
                return self.go::<e::SgsKSources>(nc, &args);
            }
            Op::Blend => {
                have(&[al, o])?;
                return self.go::<e::SgsInterfaceBlend>(nf, &args);
            }
        }
        // (the faces read these cell values)
        self.x.exchange(&outs)
    }

    fn sgs_dyn_germano(&mut self, a: &SgsDynOps) -> Result<()> {
        let mut ins: Vec<Buf> = a.grad_u.iter().flat_map(|g| g.all()).collect();
        ins.extend(a.u.all());
        ins.push(a.delta);
        check(&a.q, &ins)?;
        let args = self.sgs_dyn_args(a);
        self.go::<e::SgsDynInputs>(self.nc, &args)?;
        // (the filter reads the neighbours)
        self.x.exchange(&a.q)?;
        let mut ins = a.q.to_vec();
        ins.push(a.delta);
        check(&[a.lm, a.mm], &ins)?;
        self.go::<e::SgsDynGermano>(self.nc, &args)
    }

    fn sgs_dyn_average(&mut self, a: &SgsDynOps, lagrangian: bool) -> Result<()> {
        let args = self.sgs_dyn_args(a);
        if lagrangian {
            // (the upwind sweep reads the neighbours' averages)
            self.x.exchange(&[a.i_lm, a.i_mm])?;
            check(
                &[a.i_lm_new, a.i_mm_new, a.coef],
                &[a.lm, a.mm, a.i_lm, a.i_mm, a.mass, a.delta],
            )?;
            self.go::<e::SgsDynLagrangian>(self.nc, &args)
        } else {
            self.x.exchange(&[a.lm, a.mm])?;
            check(&[a.coef], &[a.lm, a.mm])?;
            self.go::<e::SgsDynLocal>(self.nc, &args)
        }
    }

    fn sgs_dyn_cells(&mut self, a: &SgsDynOps) -> Result<()> {
        let mut ins: Vec<Buf> = a.grad_u.iter().flat_map(|g| g.all()).collect();
        ins.push(a.delta);
        ins.push(a.coef);
        check(&[a.nu], &ins)?;
        let args = self.sgs_dyn_args(a);
        self.go::<e::SgsDynCells>(self.nc, &args)?;
        self.x.exchange(&[a.nu])
    }

    fn hybrid_length(&mut self, grad_u: [Buf3; 3], h_max: Buf, delta: Buf) -> Result<()> {
        let vtm = match self.tilting {
            Some(b) => b,
            None => {
                let b = self.x.alloc(self.nc)?;
                self.tilting = Some(b);
                b
            }
        };
        let mut ins: Vec<Buf> = grad_u.iter().flat_map(|g| g.all()).collect();
        check(&[vtm], &ins)?;
        ins.extend([vtm, h_max]);
        check(&[delta], &ins)?;
        let none = Raw::EMPTY;
        let args = e::HybridArgs {
            m: self.m,
            grad_u: self.rg(&grad_u),
            vtm: self.r(vtm),
            h_max: self.r(h_max),
            delta: self.r(delta),
            les: none,
            constant: 0.0,
            nu_t: none,
        };
        self.go::<e::HybridTilting>(self.nc, &args)?;
        // (the mean of the measure reads the face neighbours)
        self.x.exchange(&[vtm])?;
        self.go::<e::HybridLength>(self.nc, &args)?;
        self.x.exchange(&[delta])
    }

    fn hybrid_blend(
        &mut self,
        grad_u: [Buf3; 3],
        les: Buf,
        delta: Buf,
        constant: f64,
        nu_t: Buf,
    ) -> Result<()> {
        let mut ins: Vec<Buf> = grad_u.iter().flat_map(|g| g.all()).collect();
        ins.extend([les, delta]);
        check(&[nu_t], &ins)?;
        let none = Raw::EMPTY;
        let args = e::HybridArgs {
            m: self.m,
            grad_u: self.rg(&grad_u),
            vtm: none,
            h_max: none,
            delta: self.r(delta),
            les: self.r(les),
            constant,
            nu_t: self.r(nu_t),
        };
        self.go::<e::HybridBlend>(self.nc, &args)?;
        self.x.exchange(&[nu_t])
    }

    fn synthetic_setup(&mut self, s: &SyntheticInlet) -> Result<usize> {
        let n = s.faces.len();
        ensure!(
            s.x.iter().chain(s.base).all(|v| v.len() == n)
                && s.faces.iter().all(|&f| (f as usize) < self.nb)
                && s.eddies > 0,
            "flow device: inconsistent synthetic inflow"
        );
        let none = Buf3 {
            x: Buf::new(0),
            y: Buf::new(0),
            z: Buf::new(0),
        };
        let mut slot = SyntheticSlot {
            n,
            eddies: s.eddies,
            x: none,
            base: none,
            map: Raw::EMPTY,
            eddy: Buf::new(0),
            out: none,
            method: if s.divergence_free {
                foehncraft_kernels::les::SYNTHETIC_DIVERGENCE_FREE
            } else {
                foehncraft_kernels::les::SYNTHETIC_SEM
            },
            sigma: s.sigma,
            a: s.a,
        };
        // (on ranks a part may hold none of the inlet faces)
        if n > 0 {
            let three = |x: &mut E, v: Option<&[Vec<f64>; 3]>| -> Result<Buf3> {
                let b = Buf3 {
                    x: x.alloc_plain(n)?,
                    y: x.alloc_plain(n)?,
                    z: x.alloc_plain(n)?,
                };
                if let Some(v) = v {
                    x.upload(b.x, &v[0])?;
                    x.upload(b.y, &v[1])?;
                    x.upload(b.z, &v[2])?;
                }
                Ok(b)
            };
            slot.x = three(&mut self.x, Some(s.x))?;
            slot.base = three(&mut self.x, Some(s.base))?;
            slot.out = three(&mut self.x, None)?;
            slot.map = self.x.alloc_u32(s.faces)?;
            slot.eddy = self.x.alloc_plain(6 * s.eddies)?;
        }
        self.synthetic.push(slot);
        Ok(self.synthetic.len() - 1)
    }

    #[track_caller]
    fn synthetic_inflow(
        &mut self,
        slot: usize,
        eddies: &[f64],
        c: f64,
        ub: Buf3,
    ) -> Result<[Vec<f64>; 3]> {
        let loc = std::panic::Location::caller();
        let Some(s) = self.synthetic.get(slot) else {
            anyhow::bail!("flow device: no synthetic inflow {slot}");
        };
        ensure!(
            eddies.len() == 6 * s.eddies,
            "flow device: {} numbers for {} eddies",
            eddies.len(),
            s.eddies
        );
        if s.n == 0 {
            return Ok(Default::default());
        }
        let (n, eddy, out) = (s.n, s.eddy, s.out);
        let args = e::SyntheticArgs {
            x: self.r3(s.x),
            base: self.r3(s.base),
            map: s.map,
            eddies: self.r(eddy),
            n_eddies: s.eddies as u64,
            method: s.method,
            sigma: s.sigma,
            c,
            a: s.a,
            ub: self.r3(ub),
            out: self.r3(out),
        };
        let t = std::time::Instant::now();
        self.x.upload(eddy, eddies)?;
        self.book(loc, false, eddies.len(), t);
        self.go::<e::SyntheticInflow>(n, &args)?;
        let mut v: [Vec<f64>; 3] = Default::default();
        for (v, b) in v.iter_mut().zip(out.all()) {
            let t = std::time::Instant::now();
            *v = self.x.download(b)?;
            self.book(loc, true, v.len(), t);
        }
        Ok(v)
    }

    fn wall_model_setup(&mut self, c: &WallColumns) -> Result<()> {
        let columns = c.face.len();
        let slots = c.cells.len();
        let depth = foehncraft_kernels::les::WALL_MAX_DEPTH as u32;
        ensure!(
            columns > 0
                && c.ptr.len() == columns + 1
                && c.ptr[0] == 0
                && c.ptr[columns] as usize == slots
                && c.ptr
                    .windows(2)
                    .all(|w| w[1] > w[0] && w[1] - w[0] <= depth)
                && c.dist.len() == slots
                && c.normal.iter().all(|v| v.len() == columns)
                && c.face.iter().all(|&f| (f as usize) < self.nb)
                && c.cells.iter().all(|&x| (x as usize) < self.nc),
            "flow device: inconsistent columns of the wall model"
        );
        let x = &mut self.x;
        let plain = |x: &mut E, n: usize| x.alloc_plain(n);
        let three = |x: &mut E, n: usize| -> Result<Buf3> {
            Ok(Buf3 {
                x: x.alloc_plain(n)?,
                y: x.alloc_plain(n)?,
                z: x.alloc_plain(n)?,
            })
        };
        let dist = plain(x, slots)?;
        x.upload(dist, c.dist)?;
        let normal = three(x, columns)?;
        x.upload(normal.x, &c.normal[0])?;
        x.upload(normal.y, &c.normal[1])?;
        x.upload(normal.z, &c.normal[2])?;
        let tssc = if c.tssc {
            let mut product = [Buf::new(0); 6];
            for b in &mut product {
                *b = plain(x, slots)?;
            }
            Some(WallTssc {
                mean: three(x, slots)?,
                product,
                nu_mean: plain(x, slots)?,
                tau: plain(x, columns)?,
                u_tau_mean: plain(x, columns)?,
                corrected: plain(x, slots)?,
            })
        } else {
            None
        };
        self.wall_model = Some(WallModelSlot {
            columns,
            slots,
            face: x.alloc_u32(c.face)?,
            ptr: x.alloc_u32(c.ptr)?,
            cells: x.alloc_u32(c.cells)?,
            dist,
            normal,
            rho: plain(x, slots)?,
            nu: plain(x, slots)?,
            filtered: three(x, columns)?,
            u_tau: plain(x, columns)?,
            tssc,
        });
        Ok(())
    }

    #[track_caller]
    fn wall_model_properties(&mut self, rho: &[f64], nu: &[f64]) -> Result<()> {
        let loc = std::panic::Location::caller();
        let Some(w) = &self.wall_model else {
            anyhow::bail!("flow device: the wall model is not set up");
        };
        ensure!(
            rho.len() == w.slots && nu.len() == w.slots,
            "flow device: the wall model has {} slots",
            w.slots
        );
        for (b, v) in [(w.rho, rho), (w.nu, nu)] {
            let t = std::time::Instant::now();
            self.x.upload(b, v)?;
            self.book(loc, false, v.len(), t);
        }
        Ok(())
    }

    fn wall_model(&mut self, a: &WallModelOps) -> Result<()> {
        use foehncraft_kernels::les as kl;
        let Some(w) = &self.wall_model else {
            anyhow::bail!("flow device: the wall model is not set up");
        };
        ensure!(
            a.layer >= 1 && (a.tssc.is_none() || w.tssc.is_some()),
            "flow device: the wall model was set up without TSSC"
        );
        let mut ins: Vec<Buf> = a.u.all().into_iter().chain(a.ub.all()).collect();
        ins.extend([w.dist, w.rho, w.nu]);
        check(&[a.wall, a.nu_sgs], &ins)?;
        let mut flags = 0;
        if a.new_step {
            flags |= kl::WALL_NEW_STEP;
        }
        if let Some((_, start)) = a.filter {
            flags |= kl::WALL_FILTER;
            if start {
                flags |= kl::WALL_FILTER_START;
            }
        }
        let settled = a.tssc.is_some_and(|(_, s)| s);
        if a.tssc.is_some() {
            flags |= kl::WALL_TSSC;
            if settled {
                flags |= kl::WALL_SETTLED;
            }
        }
        let none = Raw::EMPTY;
        let none3 = Raw3 {
            x: none,
            y: none,
            z: none,
        };
        let t = w.tssc.filter(|_| a.tssc.is_some());
        let args = e::WallModelArgs {
            u: self.r3(a.u),
            ub: self.r3(a.ub),
            nu_sgs: self.r(a.nu_sgs),
            face: w.face,
            ptr: w.ptr,
            cells: w.cells,
            dist: self.r(w.dist),
            normal: self.r3(w.normal),
            rho: self.r(w.rho),
            nu: self.r(w.nu),
            layer: a.layer as u64,
            flags,
            filter_e: a.filter.map_or(0.0, |(e, _)| e),
            average_e: a.tssc.map_or(0.0, |(e, _)| e),
            filtered: self.r3(w.filtered),
            u_tau: self.r(w.u_tau),
            wall: self.r(a.wall),
            mean: t.map_or(none3, |t| self.r3(t.mean)),
            product: t.map_or([none; 6], |t| t.product.map(|b| self.r(b))),
            nu_mean: t.map_or(none, |t| self.r(t.nu_mean)),
            tau: t.map_or(none, |t| self.r(t.tau)),
            u_tau_mean: t.map_or(none, |t| self.r(t.u_tau_mean)),
            corrected: t.map_or(none, |t| self.r(t.corrected)),
        };
        let (columns, slots) = (w.columns, w.slots);
        self.go::<e::WallModelColumns>(columns, &args)?;
        if settled {
            self.go::<e::WallModelCells>(slots, &args)?;
            // (ν_sgs is read at the faces)
            self.x.exchange(&[a.nu_sgs])?;
        }
        Ok(())
    }

    #[track_caller]
    fn wall_model_friction(&mut self) -> Result<Vec<f64>> {
        let (loc, t) = (std::panic::Location::caller(), std::time::Instant::now());
        let Some(w) = &self.wall_model else {
            anyhow::bail!("flow device: the wall model is not set up");
        };
        let v = self.x.download(w.u_tau)?;
        self.book(loc, true, v.len(), t);
        Ok(v)
    }

    fn sgs_faces(&mut self, a: &SgsOps) -> Result<()> {
        let out = self.face_viscosity();
        let mut ins = vec![a.nu, a.mu];
        ins.extend(a.wall);
        check(&[out], &ins)?;
        let args = e::SgsArgs {
            out: self.r(out),
            ..self.sgs_args(a)
        };
        self.go::<e::SgsFaces>(self.nf, &args)
    }

    fn blend_faces(&mut self, a: &BlendFaceArgs) -> Result<()> {
        let mut ins: Vec<Buf> = a.u.all().into_iter().collect();
        for g in &a.grad_u {
            ins.extend(g.all());
        }
        ins.extend(a.base);
        check(&[a.out], &ins)?;
        let args = e::BlendFaceArgs {
            m: self.m,
            u: self.r3(a.u),
            grad_u: self.rg(&a.grad_u),
            base: a.base.map_or(Raw::EMPTY, |b| self.r(b)),
            central: a.central,
            upwind: a.upwind,
            threshold: a.threshold,
            out: self.r(a.out),
        };
        self.go::<e::BlendFaces>(self.nf, &args)
    }

    fn momentum_rows(&mut self, a: &MomentumRowArgs) -> Result<()> {
        let outs = [
            a.val, a.rhs.x, a.rhs.y, a.rhs.z, a.d, a.ds, a.dc, a.diag.x, a.diag.y, a.diag.z,
        ];
        let mut ins = vec![a.cp, a.cn];
        ins.extend(a.bf.all());
        ins.extend(a.grad_p.all());
        ins.extend(a.u.all());
        if let Some(t) = &a.time {
            ins.extend(t.u_old.all());
            ins.extend(t.u_old2.all());
            ins.extend(t.explicit.1.all());
            ins.extend(t.inv_dt);
        }
        if let Some(s) = a.sink {
            ins.push(s);
        }
        check(&outs, &ins)?;
        let empty = Raw3::default();
        let (transient, time_a, dt, u_old, u_old2, ew, ex) = match &a.time {
            Some(t) => (
                1,
                t.a,
                t.dt,
                self.r3(t.u_old),
                self.r3(t.u_old2),
                t.explicit.0,
                self.r3(t.explicit.1),
            ),
            None => (0, [0.0; 3], 1.0, empty, empty, 0.0, empty),
        };
        let args = e::MomentumRowArgs {
            m: self.m,
            cp: self.r(a.cp),
            cn: self.r(a.cn),
            bf: self.r3(a.bf),
            grad_p: self.r3(a.grad_p),
            body_force: a.body_force,
            u: self.r3(a.u),
            alpha: a.alpha,
            theta: a.theta,
            transient,
            time_a,
            dt,
            inv_dt: a
                .time
                .as_ref()
                .and_then(|t| t.inv_dt)
                .map_or(Raw::EMPTY, |b| self.r(b)),
            u_old,
            u_old2,
            explicit_weight: ew,
            explicit: ex,
            sink: a.sink.map(|s| self.r(s)).unwrap_or_default(),
            val: self.r(a.val),
            rhs: self.r3(a.rhs),
            d: self.r(a.d),
            ds: self.r(a.ds),
            dc: self.r(a.dc),
            diag: self.r3(a.diag),
        };
        self.go::<e::MomentumRows>(self.nc, &args)?;
        self.x.exchange(&[
            a.rhs.x, a.rhs.y, a.rhs.z, a.d, a.ds, a.dc, a.diag.x, a.diag.y, a.diag.z,
        ])
    }

    fn momentum_operator(&mut self, cp: Buf, cn: Buf, bf: Buf3, u: Buf3, out: Buf3) -> Result<()> {
        let mut ins = vec![cp, cn];
        ins.extend(bf.all());
        ins.extend(u.all());
        check(&out.all(), &ins)?;
        let args = e::OperatorArgs {
            m: self.m,
            cp: self.r(cp),
            cn: self.r(cn),
            bf: self.r3(bf),
            u: self.r3(u),
            out: self.r3(out),
        };
        self.go::<e::MomentumOperator>(self.nc, &args)?;
        self.x.exchange(&out.all())
    }

    fn residual_scale(&mut self, u: Buf3, rhs: Buf3, diag: Buf3, alpha: f64) -> Result<f64> {
        let args = e::ResidualScaleArgs {
            u: self.r3(u),
            rhs: self.r3(rhs),
            diag: self.r3(diag),
            alpha,
            v: self.r(self.rs_v),
            w: self.r(self.rs_w),
        };
        self.go::<e::ResidualScale>(self.nc, &args)?;
        let (v, w) = (self.r(self.rs_v), self.r(self.rs_w));
        let a = self.sum_sq_raw(v)?;
        let b = self.sum_sq_raw(w)?;
        Ok((a.sqrt() + b.sqrt()).max(f64::MIN_POSITIVE))
    }

    fn set_diagonal(&mut self, val: Buf, diag: Buf) -> Result<()> {
        self.unary::<e::SetDiagonal>(self.nc, 0.0, diag, val)
    }

    fn net_outflow(&mut self, m: Buf, out: Buf) -> Result<()> {
        self.unary::<e::NetOutflow>(self.nc, 0.0, m, out)
    }

    fn throughflow(&mut self, m: Buf, out: Buf) -> Result<()> {
        self.unary::<e::Throughflow>(self.nc, 0.0, m, out)
    }

    fn courant(&mut self, m: Buf, dt: f64, out: Buf) -> Result<()> {
        let factor = dt / (2.0 * self.rho);
        self.unary::<e::Courant>(self.nc, factor, m, out)
    }

    fn convective_buffers(&self) -> (Buf3, Buf) {
        (self.conv, self.beta)
    }

    fn set_pressure_values(&mut self, v: &[f64]) -> Result<()> {
        let b = self.pset;
        self.x.upload(b, v)
    }

    fn close_backflow(&mut self, m: Buf) -> Result<()> {
        let args = e::CloseArgs {
            m: self.m,
            mass_flux: self.r(m),
        };
        self.go::<e::CloseBackflow>(self.nb, &args)
    }

    fn pressure_faces(&mut self, dc: Buf, out: Buf) -> Result<()> {
        let rho = self.rho;
        self.unary::<e::PressureFaces>(self.nf, rho, dc, out)
    }

    fn pressure_rows(&mut self, cf: Buf, m: Buf, val: Buf, rhs: Buf) -> Result<()> {
        check(&[val, rhs], &[cf, m])?;
        let args = e::PressureRowArgs {
            m: self.m,
            cf: self.r(cf),
            mass_flux: self.r(m),
            val: self.r(val),
            rhs: self.r(rhs),
        };
        self.go::<e::PressureRows>(self.nc, &args)?;
        self.x.exchange(&[rhs])
    }

    fn quotient(&mut self, out: Buf, a: f64, x: Buf, y: Buf) -> Result<()> {
        let r = self.r(out);
        let args = e::LinArgs {
            a,
            b: 0.0,
            x: self.r(x),
            y: self.r(y),
            out: r,
        };
        self.lin::<e::Quotient>(r.len as usize, args)
    }

    fn set_body_force(&mut self, b: &[Vec<f64>; 3]) -> Result<()> {
        ensure!(
            b.iter().all(|v| v.len() == self.nc),
            "flow device: a body force of {} cells expected",
            self.nc
        );
        let bufs = match self.body {
            Some(x) => x,
            None => {
                let x = [
                    self.x.alloc(self.nc)?,
                    self.x.alloc(self.nc)?,
                    self.x.alloc(self.nc)?,
                ];
                self.body = Some(x);
                x
            }
        };
        for (bb, v) in bufs.iter().zip(b) {
            self.x.upload(*bb, v)?;
        }
        self.m.body = Raw3 {
            x: self.x.raw(bufs[0]),
            y: self.x.raw(bufs[1]),
            z: self.x.raw(bufs[2]),
        };
        Ok(())
    }

    fn vof_open(&mut self, open: &[u32]) -> Result<()> {
        ensure!(
            open.len() == self.nb,
            "flow device: {} open-boundary flags expected",
            self.nb
        );
        self.vof_open = if open.is_empty() {
            Raw::EMPTY
        } else {
            self.x.alloc_u32(open)?
        };
        Ok(())
    }

    fn vof(&mut self, op: VofOp, b: &VofBufs) -> Result<()> {
        let ins: Vec<Buf> = [b.flux, b.alpha, b.alpha_f, b.alpha_b, b.kappa, b.gnorm]
            .into_iter()
            .flatten()
            .chain(b.grad.map(|g| g.all()).into_iter().flatten())
            .collect();
        let outs: Vec<Buf> = [b.out, b.out2]
            .into_iter()
            .flatten()
            .chain(b.out3.map(|g| g.all()).into_iter().flatten())
            .collect();
        check(&outs, &ins)?;
        let o = |x: Option<Buf>| x.map_or(Raw::EMPTY, |x| self.r(x));
        let args = e::VofArgs {
            m: self.m,
            flux: o(b.flux),
            alpha: o(b.alpha),
            alpha_f: o(b.alpha_f),
            grad: b.grad.map_or(Raw3::default(), |g| self.r3(g)),
            alpha_b: o(b.alpha_b),
            open: self.vof_open,
            kappa: o(b.kappa),
            gnorm: o(b.gnorm),
            scheme: b.scheme as u64,
            dt: b.dt,
            beta: b.beta,
            s: b.s,
            out: o(b.out),
            out2: o(b.out2),
            out3: b.out3.map_or(Raw3::default(), |g| self.r3(g)),
            lsq: self.lsq_p,
        };
        let need = |x: bool, what: &str| -> Result<()> {
            ensure!(
                x,
                "flow device: the volume-of-fluid operation {op:?} needs {what}"
            );
            Ok(())
        };
        match op {
            VofOp::Faces => {
                need(
                    b.flux.is_some() && b.alpha.is_some() && b.grad.is_some() && b.out.is_some(),
                    "flux, alpha, grad, out",
                )?;
                need(b.alpha_b.is_some() || self.nb == 0, "alpha_b")?;
                self.go::<e::VofFaces>(self.nf, &args)
            }
            VofOp::Update => {
                need(
                    b.flux.is_some()
                        && b.alpha_f.is_some()
                        && b.alpha.is_some()
                        && b.out.is_some()
                        && b.out2.is_some(),
                    "flux, alpha_f, alpha, out, out2",
                )?;
                self.go::<e::VofUpdate>(self.nc, &args)?;
                self.x.exchange(&outs[..1])
            }
            VofOp::OutflowRate => {
                need(b.flux.is_some() && b.out.is_some(), "flux, out")?;
                self.go::<e::VofOutflowRate>(self.nc, &args)
            }
            VofOp::Smooth => {
                need(b.alpha.is_some() && b.out.is_some(), "alpha, out")?;
                self.go::<e::VofSmooth>(self.nc, &args)?;
                self.x.exchange(&outs)
            }
            VofOp::Gradient => {
                need(
                    b.alpha.is_some() && b.out.is_some() && b.out3.is_some(),
                    "alpha, out, out3",
                )?;
                self.go::<e::VofGradient>(self.nc, &args)?;
                self.x.exchange(&outs)
            }
            VofOp::Contact => {
                need(
                    b.grad.is_some() && b.alpha_b.is_some() && b.out3.is_some(),
                    "grad, alpha_b (cos), out3",
                )?;
                self.go::<e::VofContact>(self.nc, &args)?;
                self.x.exchange(&b.out3.expect("out3").all())
            }
            VofOp::Curvature => {
                need(b.grad.is_some() && b.out.is_some(), "grad, out")?;
                need(self.vof_open.len as usize == self.nb, "vof_open first")?;
                self.go::<e::VofCurvature>(self.nc, &args)?;
                self.x.exchange(&outs)
            }
            VofOp::Reconstruct => {
                need(
                    b.alpha.is_some() && b.flux.is_some() && b.kappa.is_some() && b.out3.is_some(),
                    "alpha, flux (rho_f), kappa (rho), out3",
                )?;
                need(self.vof_open.len as usize == self.nb, "vof_open first")?;
                self.go::<e::VofReconstruct>(self.nc, &args)?;
                self.x.exchange(&b.out3.expect("out3").all())
            }
            VofOp::Tension => {
                need(
                    b.alpha.is_some() && b.kappa.is_some() && b.gnorm.is_some() && b.out.is_some(),
                    "alpha, kappa, gnorm, out",
                )?;
                self.go::<e::VofTension>(self.nf, &args)
            }
        }
    }

    fn wall_slip(&mut self, a: &super::WallSlipOps) -> Result<()> {
        use foehncraft_kernels::wall_slip as ws;
        self.not_on_ranks("partial slip at walls on the device")?;
        let ins: Vec<Buf> = (a.grad_u.iter().flat_map(|b| b.all()))
            .chain(a.u.all())
            .chain(a.wall.all())
            .chain(a.law)
            .collect();
        let outs: Vec<Buf> = (a.ub.all().into_iter())
            .chain(a.bf.all())
            .chain([a.sink, a.cp])
            .collect();
        check(&outs, &ins)?;
        ensure!(
            (a.law.iter().all(|b| self.r(*b).len as usize >= self.nb))
                && self.r(a.sink).len as usize >= self.nc,
            "flow device: the arrays of the wall slip do not fit the mesh"
        );
        let args = e::WallSlipArgs {
            m: self.m,
            op: a.op,
            k: self.r(a.law[0]),
            index: self.r(a.law[1]),
            floor: a.floor,
            hold: a.hold,
            laplacian: if a.laplacian { 1.0 } else { 0.0 },
            u: self.r3(a.u),
            g: self.rg(&a.grad_u),
            wall: self.r3(a.wall),
            cp: self.r(a.cp),
            ub: self.r3(a.ub),
            sink: self.r(a.sink),
            bf: self.r3(a.bf),
        };
        let n = if a.op == ws::SLIP_CELLS {
            self.nc
        } else {
            self.nb
        };
        self.go::<e::WallSlip>(n, &args)
    }

    fn plastics(&mut self, op: &PlasticsOp) -> Result<()> {
        use foehncraft_kernels::plastics as pl;
        self.not_on_ranks("the plastics stages on the device")?;
        let o = |s: &Self, x: Option<Buf>| x.map_or(Raw::EMPTY, |x| s.r(x));
        let sized = |s: &Self, n: usize, bufs: &[Option<Buf>]| -> Result<()> {
            ensure!(
                (bufs.iter().flatten()).all(|b| s.r(*b).len as usize >= n),
                "flow device: an array of the plastics operation has fewer than {n} entries"
            );
            Ok(())
        };
        match *op {
            PlasticsOp::Viscosity {
                law,
                grad_u,
                u,
                ub,
                t,
                p,
                grown,
                cured,
                relax,
                limit,
                mixed,
                both,
                last,
                cells,
                rate,
            } => {
                let out = self.mu_buf;
                let ins: Vec<Buf> = (grad_u.iter().flat_map(|b| b.all()))
                    .chain(u.all())
                    .chain(ub.all())
                    .chain(
                        [
                            t.0,
                            p.0,
                            grown,
                            cured,
                            mixed.map(|m| m.0[0]),
                            mixed.map(|m| m.0[1]),
                        ]
                        .into_iter()
                        .flatten(),
                    )
                    .collect();
                check(&[out, last, cells, rate], &ins)?;
                sized(
                    self,
                    self.nc,
                    &[
                        t.0,
                        p.0,
                        grown,
                        cured,
                        mixed.map(|m| m.0[1]),
                        Some(cells),
                        Some(rate),
                    ],
                )?;
                sized(
                    self,
                    self.nf,
                    &[mixed.map(|m| m.0[0]), Some(last), Some(out)],
                )?;
                let mut args = e::MeltViscosityArgs {
                    m: self.m,
                    op: pl::VISCOSITY_CELLS,
                    law,
                    g: self.rg(&grad_u),
                    u: self.r3(u),
                    ub: self.r3(ub),
                    t: o(self, t.0),
                    p: o(self, p.0),
                    t0: t.1,
                    p0: p.1,
                    grown: o(self, grown),
                    cured: o(self, cured),
                    relax,
                    limit,
                    last: self.r(last),
                    alpha: o(self, mixed.map(|m| m.0[0])),
                    phase: mixed.map_or(0, |m| m.1 as u64),
                    other: mixed.map_or(0.0, |m| m.2),
                    both: u64::from(both.is_some()),
                    other_law: both.unwrap_or(law),
                    share: o(self, mixed.map(|m| m.0[1])),
                    out: self.r(cells),
                    rate: self.r(rate),
                };
                self.go::<e::MeltViscosity>(self.nc, &args)?;
                args.op = pl::VISCOSITY_FACES;
                args.out = self.r(out);
                self.go::<e::MeltViscosity>(self.nf, &args)
            }
            PlasticsOp::Fibres {
                law,
                grad_u,
                dt,
                melt,
                a,
            } => {
                let ins: Vec<Buf> = (grad_u.iter().flat_map(|b| b.all())).chain(melt).collect();
                check(&a, &ins)?;
                sized(self, self.nc, &a.map(Some))?;
                sized(self, self.nc, &[melt])?;
                let args = e::FibreStepArgs {
                    law,
                    g: self.rg(&grad_u),
                    dt,
                    melt: o(self, melt),
                    a: a.map(|b| self.r(b)),
                };
                self.go::<e::FibreStep>(self.nc, &args)
            }
            PlasticsOp::Cure {
                law,
                dt,
                rho,
                phase,
                alpha,
                t,
                cure,
                waited,
                heat,
                factor,
            } => {
                let outs: Vec<Buf> = ([Some(cure), waited, heat, factor].into_iter())
                    .flatten()
                    .collect();
                check(&outs, &[alpha, t])?;
                sized(
                    self,
                    self.nc,
                    &[Some(alpha), Some(t), Some(cure), waited, heat, factor],
                )?;
                let args = e::CureStepArgs {
                    law,
                    dt,
                    rho,
                    phase: phase as u64,
                    alpha: self.r(alpha),
                    t: self.r(t),
                    volume: self.m.volume,
                    cure: self.r(cure),
                    waited: o(self, waited),
                    heat: o(self, heat),
                    factor: o(self, factor),
                };
                self.go::<e::CureStep>(self.nc, &args)
            }
            PlasticsOp::Crystals {
                law,
                dt,
                latent,
                phase,
                alpha,
                t,
                theta,
                chi,
                heat,
                factor,
            } => {
                let outs: Vec<Buf> = ([Some(chi), heat, factor].into_iter()).flatten().collect();
                check(&outs, &[alpha, t, theta])?;
                sized(
                    self,
                    self.nc,
                    &[Some(alpha), Some(t), Some(theta), Some(chi), heat, factor],
                )?;
                let args = e::CrystalStepArgs {
                    law,
                    dt,
                    latent,
                    phase: phase as u64,
                    alpha: self.r(alpha),
                    t: self.r(t),
                    volume: self.m.volume,
                    theta: self.r(theta),
                    chi: self.r(chi),
                    heat: o(self, heat),
                    factor: o(self, factor),
                };
                self.go::<e::CrystalStep>(self.nc, &args)
            }
            PlasticsOp::Volume {
                op,
                dt,
                alpha,
                p,
                t,
                rows,
                b,
            } => {
                ensure!(
                    rows.is_some() == (op == pl::VOLUME_ROWS),
                    "flow device: the pressure rows belong to VOLUME_ROWS"
                );
                let outs: Vec<Buf> = (b.vent.into_iter().flat_map(|v| [v[1], v[2]]))
                    .chain(b.squeeze.into_iter().flatten())
                    .chain(rows.into_iter().flat_map(|r| [r.0, r.1]))
                    .collect();
                let ins: Vec<Buf> = [Some(alpha), Some(p), t, b.vent.map(|v| v[0])]
                    .into_iter()
                    .flatten()
                    .collect();
                check(&outs, &ins)?;
                let all: Vec<Option<Buf>> = outs.iter().chain(&ins).copied().map(Some).collect();
                sized(self, self.nc, &all)?;
                let vent = |i: usize| o(self, b.vent.map(|v| v[i]));
                let squeeze = |i: usize| o(self, b.squeeze.map(|v| v[i]));
                let args = e::MeltVolumeArgs {
                    m: self.m,
                    op,
                    dt,
                    alpha: self.r(alpha),
                    p: self.r(p),
                    t: o(self, t),
                    vent: vent(0),
                    gas: b.gas as u64,
                    outside: b.vents[0],
                    scale: b.vents[1],
                    steps: b.vents[2],
                    vent_rate: vent(1),
                    vent_slope: vent(2),
                    law: b.law,
                    phase: b.phase as u64,
                    operating: b.operating,
                    floor: b.floor,
                    v_old: squeeze(0),
                    seen: squeeze(1),
                    p_seen: squeeze(2),
                    rate: squeeze(3),
                    slope: squeeze(4),
                    inflow: squeeze(5),
                    give: squeeze(6),
                    val: o(self, rows.map(|r| r.0)),
                    rhs: o(self, rows.map(|r| r.1)),
                };
                self.go::<e::MeltVolume>(self.nc, &args)
            }
            PlasticsOp::Foam {
                op,
                law,
                dt,
                phase,
                operating,
                alpha,
                p,
                bubbles,
                gas,
                rate,
                rows,
            } => {
                ensure!(
                    rows.is_some() == (op == pl::FOAM_ROWS),
                    "flow device: the foam operation {op} has the wrong arrays"
                );
                let mut outs = vec![rate[0], rate[1]];
                let mut ins = vec![alpha];
                ins.push(p);
                outs.extend(rows.into_iter().flat_map(|r| [r.0, r.1]));
                match op {
                    pl::FOAM_GROW => outs.extend([bubbles, gas]),
                    _ => ins.extend([bubbles, gas]),
                }
                check(&outs, &ins)?;
                let all: Vec<Option<Buf>> = outs.iter().chain(&ins).copied().map(Some).collect();
                sized(self, self.nc, &all)?;
                let args = e::FoamStepArgs {
                    m: self.m,
                    op,
                    law,
                    dt,
                    phase: phase as u64,
                    operating,
                    alpha: self.r(alpha),
                    p: self.r(p),
                    bubbles: self.r(bubbles),
                    gas: self.r(gas),
                    rate: self.r(rate[0]),
                    slope: self.r(rate[1]),
                    val: o(self, rows.map(|r| r.0)),
                    rhs: o(self, rows.map(|r| r.1)),
                };
                self.go::<e::FoamStep>(self.nc, &args)
            }
            PlasticsOp::Mobility { op, step, x, d } => {
                let need = match op {
                    pl::MOBILITY_BOUND => 1,
                    pl::MOBILITY_WALL => 2,
                    _ => 3,
                };
                let ins: Vec<Buf> = x.into_iter().flatten().collect();
                ensure!(
                    ins.len() == need && x[..need].iter().all(Option::is_some),
                    "flow device: the mobility operation {op} needs {need} arrays"
                );
                check(&[d], &ins)?;
                sized(self, self.nc, &x)?;
                sized(self, self.nc, &[Some(d)])?;
                let args = e::MeltMobilityArgs {
                    op,
                    a0: step.0,
                    dt: step.1,
                    x: x.map(|b| o(self, b)),
                    d: self.r(d),
                };
                self.go::<e::MeltMobility>(self.nc, &args)
            }
        }
    }

    fn all_speed(&mut self, op: AllSpeedOp) -> Result<f64> {
        use foehncraft_kernels::allspeed as a;
        self.not_on_ranks("the all-speed form on the device")?;
        let o = |s: &Self, x: Option<Buf>| x.map_or(Raw::EMPTY, |x| s.r(x));
        match op {
            AllSpeedOp::Rows {
                flux,
                inv_p,
                storage,
                shock_k,
                open,
                val,
                ratio,
            } => {
                let local = match storage {
                    AllSpeedStorage::Local(l) => Some(l),
                    _ => None,
                };
                let ins: Vec<Buf> = [Some(flux), Some(inv_p), shock_k, open, local]
                    .into_iter()
                    .flatten()
                    .collect();
                check(&[val, ratio], &ins)?;
                ensure!(
                    self.r(ratio).len as usize >= self.nc,
                    "flow device: the dominance ratios need {} cells",
                    self.nc
                );
                let (kind, s) = match storage {
                    AllSpeedStorage::None => (a::STORAGE_NONE, 0.0),
                    AllSpeedStorage::Step(s) => (a::STORAGE_STEP, s),
                    AllSpeedStorage::Local(_) => (a::STORAGE_LOCAL, 0.0),
                };
                let args = e::AllSpeedRowArgs {
                    m: self.m,
                    flux: self.r(flux),
                    inv_p: self.r(inv_p),
                    storage: kind,
                    s,
                    local: o(self, local),
                    shock_k: o(self, shock_k),
                    open: o(self, open),
                    val: self.r(val),
                    ratio: self.r(ratio),
                };
                self.go::<e::AllSpeedRows>(self.nc, &args)?;
                // (the host loop took max(0, ratio) over the rows; the
                // ratios beyond the own cells are left out)
                let mut r = self.r(ratio);
                r.len = self.nc as u64;
                let largest = self.all_speed_largest(r)?;
                Ok(0.0f64.max(largest))
            }
            AllSpeedOp::Fluxes {
                flux,
                inv_p,
                pc,
                shock,
                open,
                mc,
                carried,
            } => {
                let mut outs = vec![mc];
                outs.extend(shock.map(|s| s.1));
                let ins: Vec<Buf> = [
                    Some(flux),
                    Some(inv_p),
                    Some(pc),
                    shock.map(|s| s.0),
                    open,
                    carried,
                ]
                .into_iter()
                .flatten()
                .collect();
                check(&outs, &ins)?;
                let args = e::AllSpeedFluxArgs {
                    m: self.m,
                    flux: self.r(flux),
                    inv_p: self.r(inv_p),
                    pc: self.r(pc),
                    shock_k: o(self, shock.map(|s| s.0)),
                    open: o(self, open),
                    mc: self.r(mc),
                    shock_flux: o(self, shock.map(|s| s.1)),
                    carried: o(self, carried),
                };
                self.go::<e::AllSpeedFluxes>(self.nf, &args)?;
                Ok(0.0)
            }
            AllSpeedOp::OpenCoefficient { open, cf } => {
                check(&[cf], &[open])?;
                self.all_speed_faces(
                    a::FACES_OPEN_COEFFICIENT,
                    self.nb,
                    open,
                    None,
                    None,
                    0.0,
                    cf,
                )
            }
            AllSpeedOp::OpenCorrection { open, pc, out } => {
                check(&[out], &[open, pc])?;
                self.all_speed_faces(
                    a::FACES_OPEN_CORRECTION,
                    self.nb,
                    open,
                    None,
                    Some(pc),
                    0.0,
                    out,
                )
            }
            AllSpeedOp::ShockAdd { k, flux, m } => {
                check(&[m], &[k, flux])?;
                let ni = self.nf - self.nb;
                self.all_speed_faces(a::FACES_SHOCK_ADD, ni, k, Some(k), Some(flux), 0.0, m)
            }
            AllSpeedOp::ShockMemory { flux, s, b } => {
                check(&[b], &[flux])?;
                let ni = self.nf - self.nb;
                self.all_speed_faces(a::FACES_SHOCK_MEMORY, ni, flux, None, Some(flux), s, b)
            }
            AllSpeedOp::FacesAdd { only, x, out } | AllSpeedOp::FacesSubtract { only, x, out } => {
                let mut ins = vec![x];
                ins.extend(only);
                check(&[out], &ins)?;
                let ni = self.nf - self.nb;
                ensure!(
                    [out]
                        .iter()
                        .chain(&ins)
                        .all(|b| self.r(*b).len as usize >= ni),
                    "flow device: the face operation needs arrays of {ni} interior faces"
                );
                let kind = if matches!(op, AllSpeedOp::FacesAdd { .. }) {
                    a::FACES_ADD
                } else {
                    a::FACES_SUBTRACT
                };
                let args = e::AllSpeedFaceArgs {
                    m: self.m,
                    op: kind,
                    open: Raw::EMPTY,
                    shock_k: o(self, only),
                    x: self.r(x),
                    s: 0.0,
                    out: self.r(out),
                };
                self.go::<e::AllSpeedFaces>(ni, &args)?;
                Ok(0.0)
            }
            AllSpeedOp::BoundaryTemperature {
                a: ca,
                b: cb,
                t,
                out,
            } => {
                check(&[out], &[ca, cb, t])?;
                ensure!(
                    [ca, cb, out]
                        .iter()
                        .all(|b| self.r(*b).len as usize >= self.nb)
                        && self.r(t).len as usize >= self.nc,
                    "flow device: the boundary temperature needs {} boundary faces and {} cells",
                    self.nb,
                    self.nc
                );
                let args = e::AllSpeedDensityArgs {
                    m: self.m,
                    op: a::DENSITY_BOUNDARY_TEMPERATURE,
                    a: self.r(ca),
                    b: self.r(cb),
                    x: self.r(t),
                    flux: Raw::EMPTY,
                    limit: 0.0,
                    out: self.r(out),
                };
                self.go::<e::AllSpeedDensity>(self.nb, &args)?;
                Ok(0.0)
            }
            AllSpeedOp::Mach {
                flux,
                sound,
                limit,
                out,
            } => {
                let rho_face = self.rho_face_buf;
                check(&[out], &[flux, sound, rho_face])?;
                let ni = self.nf - self.nb;
                if ni == 0 {
                    return Ok(0.0);
                }
                ensure!(
                    self.r(out).len as usize >= ni
                        && self.r(flux).len as usize >= self.nf
                        && self.r(sound).len as usize >= self.nc,
                    "flow device: the Mach test needs {ni} interior faces and {} cells",
                    self.nc
                );
                let args = e::AllSpeedDensityArgs {
                    m: self.m,
                    op: a::DENSITY_MACH,
                    a: Raw::EMPTY,
                    b: Raw::EMPTY,
                    x: self.r(sound),
                    flux: self.r(flux),
                    limit,
                    out: self.r(out),
                };
                self.go::<e::AllSpeedDensity>(ni, &args)?;
                let mut r = self.r(out);
                r.len = ni as u64;
                self.all_speed_largest(r)
            }
            AllSpeedOp::Energy {
                stage,
                second,
                limiter,
                eps2,
                b,
            } => {
                let (nc, nf, ni) = (self.nc, self.nf, self.nf - self.nb);
                let mut ins = vec![b.mu, b.flux];
                ins.extend(b.u.all());
                ins.extend(b.ub.all());
                for g in &b.grad_u {
                    ins.extend(g.all());
                }
                let outs: Vec<Buf> = match stage {
                    a::ENERGY_KINETIC => vec![b.kc],
                    a::ENERGY_RECONSTRUCT => {
                        ins.push(b.kc);
                        vec![b.grad.x, b.grad.y, b.grad.z, b.phi]
                    }
                    a::ENERGY_FACES => {
                        ins.extend([b.kc, b.grad.x, b.grad.y, b.grad.z, b.phi]);
                        vec![b.out, b.into, b.parts]
                    }
                    _ => {
                        ins.extend([b.out, b.into]);
                        vec![b.q]
                    }
                };
                check(&outs, &ins)?;
                let len = |x: Buf| self.r(x).len as usize;
                let mut cells = vec![b.kc, b.phi, b.q];
                cells.extend(b.grad.all());
                cells.extend(b.u.all());
                for g in &b.grad_u {
                    cells.extend(g.all());
                }
                ensure!(
                    cells.iter().all(|&x| len(x) >= nc)
                        && [b.mu, b.flux, b.out].iter().all(|&x| len(x) >= nf)
                        && len(b.into) >= ni
                        && len(b.parts) >= 2 * self.nb
                        && b.ub.all().iter().all(|&x| len(x) >= self.nb),
                    "flow device: the energy source needs arrays of {nc} cells and {nf} faces"
                );
                let args = e::AllSpeedEnergyArgs {
                    m: self.m,
                    op: stage,
                    u: self.r3(b.u),
                    ub: self.r3(b.ub),
                    g: self.rg(&b.grad_u),
                    mu: self.r(b.mu),
                    flux: self.r(b.flux),
                    kc: self.r(b.kc),
                    grad: self.r3(b.grad),
                    phi: self.r(b.phi),
                    second: u64::from(second),
                    limiter,
                    eps2,
                    out: self.r(b.out),
                    into: self.r(b.into),
                    parts: self.r(b.parts),
                    q: self.r(b.q),
                };
                let n = if stage == a::ENERGY_FACES { nf } else { nc };
                if n > 0 {
                    self.go::<e::AllSpeedEnergy>(n, &args)?;
                }
                Ok(0.0)
            }
            AllSpeedOp::Momentum {
                a0,
                dt,
                dc,
                before,
                u,
            } => {
                let rho = self.rho_buf;
                check(&u.all(), &[dc, before, rho])?;
                let args = e::AllSpeedMomentumArgs {
                    a0,
                    dt,
                    dc: self.r(dc),
                    rho: self.r(rho),
                    before: self.r(before),
                    u: [self.r(u.x), self.r(u.y), self.r(u.z)],
                };
                self.go::<e::AllSpeedMomentum>(self.nc, &args)?;
                Ok(0.0)
            }
        }
    }

    fn two_fluid_inflow(&mut self, inflow: &[u32]) -> Result<()> {
        self.not_on_ranks("the two-fluid model")?;
        ensure!(
            inflow.len() == self.nb,
            "flow device: {} two-fluid inflow flags expected",
            self.nb
        );
        self.two_fluid_inflow = if inflow.is_empty() {
            Raw::EMPTY
        } else {
            self.x.alloc_u32(inflow)?
        };
        Ok(())
    }

    fn two_fluid(
        &mut self,
        op: TwoFluidOp,
        b: &TwoFluidBufs,
        kc: &foehncraft_kernels::twofluid::Constants<f64>,
    ) -> Result<()> {
        self.not_on_ranks("the two-fluid model")?;
        let one = [
            b.alpha,
            b.alpha_tot,
            b.wall_y,
            b.nu_t,
            b.alpha_b,
            b.alpha_gf,
            b.alpha_lf,
            b.mu_eff,
            b.cell_h,
            b.diam,
            b.share_l,
            b.share_g,
        ];
        let three = [b.ul, b.ug, b.wall_n, b.grad_alpha];
        let mut ins: Vec<Buf> = one
            .into_iter()
            .flatten()
            .chain(three.into_iter().flatten().flat_map(|g| g.all()))
            .chain(b.grad_ul.into_iter().flatten().flat_map(|g| g.all()))
            .collect();
        let mut outs: Vec<Buf> = Vec::new();
        match op {
            TwoFluidOp::Cells => {
                outs.extend([b.kv, b.mu_bit, b.disp].into_iter().flatten());
                outs.extend(
                    [b.fv, b.body_g, b.body_l]
                        .into_iter()
                        .flatten()
                        .flat_map(|g| g.all()),
                );
            }
            TwoFluidOp::Faces => {
                ins.extend([b.mu_bit, b.disp].into_iter().flatten());
                outs.extend(
                    [b.mu_g, b.mu_l, b.off_g, b.off_l, b.td]
                        .into_iter()
                        .flatten(),
                );
            }
        }
        check(&outs, &ins)?;
        let o = |x: Option<Buf>| x.map_or(Raw::EMPTY, |x| self.r(x));
        let o3 = |x: Option<Buf3>| x.map_or(Raw3::default(), |x| self.r3(x));
        let args = e::TwoFluidArgs {
            m: self.m,
            k: *kc,
            alpha: o(b.alpha),
            alpha_tot: o(b.alpha_tot),
            ul: o3(b.ul),
            ug: o3(b.ug),
            grad_ul: b.grad_ul.map_or(RawGrad::default(), |g| RawGrad {
                g: [self.r3(g[0]), self.r3(g[1]), self.r3(g[2])],
            }),
            wall_y: o(b.wall_y),
            wall_n: o3(b.wall_n),
            nu_t: o(b.nu_t),
            grad_alpha: o3(b.grad_alpha),
            cell_h: o(b.cell_h),
            alpha_b: o(b.alpha_b),
            inflow: self.two_fluid_inflow,
            alpha_gf: o(b.alpha_gf),
            alpha_lf: o(b.alpha_lf),
            mu_eff: o(b.mu_eff),
            mu_bit: o(b.mu_bit),
            disp: o(b.disp),
            kv: o(b.kv),
            fv: o3(b.fv),
            body_g: o3(b.body_g),
            body_l: o3(b.body_l),
            mu_g: o(b.mu_g),
            mu_l: o(b.mu_l),
            off_g: o(b.off_g),
            off_l: o(b.off_l),
            td: o(b.td),
            diam: o(b.diam),
            share_l: o(b.share_l),
            share_g: o(b.share_g),
        };
        ensure!(
            b.share_l.is_some() == b.share_g.is_some() || op == TwoFluidOp::Faces,
            "flow device: the two-fluid shares come as a pair"
        );
        let need = |x: bool, what: &str| -> Result<()> {
            ensure!(
                x,
                "flow device: the two-fluid operation {op:?} needs {what}"
            );
            Ok(())
        };
        match op {
            TwoFluidOp::Cells => {
                need(
                    b.alpha.is_some()
                        && b.ul.is_some()
                        && b.ug.is_some()
                        && b.grad_ul.is_some()
                        && b.wall_y.is_some()
                        && b.wall_n.is_some()
                        && b.grad_alpha.is_some()
                        && b.cell_h.is_some(),
                    "alpha, ul, ug, grad_ul, wall_y, wall_n, grad_alpha, cell_h",
                )?;
                need(
                    b.kv.is_some()
                        && b.fv.is_some()
                        && b.mu_bit.is_some()
                        && b.disp.is_some()
                        && b.body_g.is_some()
                        && b.body_l.is_some(),
                    "kv, fv, mu_bit, disp, body_g, body_l",
                )?;
                self.go::<e::TwoFluidCells>(self.nc, &args)
            }
            TwoFluidOp::Faces => {
                need(
                    b.alpha.is_some()
                        && b.alpha_gf.is_some()
                        && b.alpha_lf.is_some()
                        && b.mu_eff.is_some()
                        && b.mu_bit.is_some()
                        && b.disp.is_some(),
                    "alpha, alpha_gf, alpha_lf, mu_eff, mu_bit, disp",
                )?;
                need(
                    self.nb == 0
                        || (b.alpha_b.is_some() && self.two_fluid_inflow.len as usize == self.nb),
                    "alpha_b and two_fluid_inflow first",
                )?;
                need(
                    b.mu_g.is_some()
                        && b.mu_l.is_some()
                        && b.off_g.is_some()
                        && b.off_l.is_some()
                        && b.td.is_some(),
                    "mu_g, mu_l, off_g, off_l, td",
                )?;
                self.go::<e::TwoFluidFaces>(self.nf, &args)
            }
        }
    }

    fn boiling_slots(
        &mut self,
        cell: &[u32],
        area: &[f64],
        y: &[f64],
        q: &[f64],
        wcell: &[u32],
        wptr: &[u32],
    ) -> Result<()> {
        self.not_on_ranks("wall boiling")?;
        let n = cell.len();
        ensure!(
            area.len() == n && y.len() == n && q.len() == n && wptr.len() == wcell.len() + 1,
            "flow device: inconsistent boiling slots"
        );
        ensure!(
            cell.iter().chain(wcell).all(|&c| (c as usize) < self.nc)
                && wptr.windows(2).all(|w| w[0] <= w[1])
                && wptr.last().is_some_and(|&l| l as usize == n),
            "flow device: boiling slots outside the mesh"
        );
        let mut put = |v: &[f64]| -> Result<Buf> {
            let b = self.alloc(v.len())?;
            self.upload(b, v)?;
            Ok(b)
        };
        let (area, y, q) = (put(area)?, put(y)?, put(q)?);
        self.boil_slots = Some(BoilSlots {
            cell: self.x.alloc_u32(cell)?,
            area,
            y,
            q,
            wcell: self.x.alloc_u32(wcell)?,
            wptr: self.x.alloc_u32(wptr)?,
            n,
        });
        Ok(())
    }

    fn boiling(
        &mut self,
        op: BoilingOp,
        b: &BoilingBufs,
        kc: &foehncraft_kernels::boiling::Constants<f64>,
        dt: f64,
    ) -> Result<()> {
        self.not_on_ranks("wall boiling")?;
        let (ins, outs): (Vec<Buf>, Vec<Buf>) = match op {
            BoilingOp::Wall => (
                vec![b.t_l, b.t_g, b.tk, b.alpha],
                vec![b.t_w, b.q_l, b.m_e, b.q_e, b.area, b.q_g],
            ),
            BoilingOp::WallCells => (
                vec![b.q_l, b.m_e, b.q_g],
                vec![b.q_wall, b.m_wall, b.q_wall_g],
            ),
            BoilingOp::Cells => (
                [b.alpha, b.t_l, b.t_g, b.q_wall, b.m_wall, b.q_wall_g]
                    .into_iter()
                    .chain(b.ul.all())
                    .chain(b.ug.all())
                    .collect(),
                vec![
                    b.alpha_out,
                    b.diam,
                    b.gamma_i,
                    b.gamma,
                    b.h_l,
                    b.h_g,
                    b.su_l,
                    b.sp_l,
                    b.su_g,
                    b.sp_g,
                    b.cap_l,
                    b.cap_g,
                    b.src,
                ],
            ),
        };
        check(&outs, &ins)?;
        let sl = self.boil_slots;
        let args = e::BoilingArgs {
            m: self.m,
            k: *kc,
            dt,
            slot_cell: sl.map_or(Raw::EMPTY, |s| s.cell),
            slot_area: sl.map_or(Raw::EMPTY, |s| self.r(s.area)),
            slot_y: sl.map_or(Raw::EMPTY, |s| self.r(s.y)),
            slot_q: sl.map_or(Raw::EMPTY, |s| self.r(s.q)),
            t_l: self.r(b.t_l),
            t_g: self.r(b.t_g),
            tk: self.r(b.tk),
            t_w: self.r(b.t_w),
            q_l: self.r(b.q_l),
            m_e: self.r(b.m_e),
            q_e: self.r(b.q_e),
            area: self.r(b.area),
            q_g: self.r(b.q_g),
            wcell: sl.map_or(Raw::EMPTY, |s| s.wcell),
            wptr: sl.map_or(Raw::EMPTY, |s| s.wptr),
            q_wall: self.r(b.q_wall),
            m_wall: self.r(b.m_wall),
            q_wall_g: self.r(b.q_wall_g),
            alpha: self.r(b.alpha),
            ul: self.r3(b.ul),
            ug: self.r3(b.ug),
            alpha_out: self.r(b.alpha_out),
            diam: self.r(b.diam),
            gamma_i: self.r(b.gamma_i),
            gamma: self.r(b.gamma),
            h_l: self.r(b.h_l),
            h_g: self.r(b.h_g),
            su_l: self.r(b.su_l),
            sp_l: self.r(b.sp_l),
            su_g: self.r(b.su_g),
            sp_g: self.r(b.sp_g),
            cap_l: self.r(b.cap_l),
            cap_g: self.r(b.cap_g),
            src: self.r(b.src),
        };
        match op {
            BoilingOp::Wall | BoilingOp::WallCells => {
                let Some(s) = sl else {
                    return Ok(());
                };
                ensure!(
                    args.t_w.len as usize >= s.n,
                    "flow device: the boiling slot outputs need {} entries",
                    s.n
                );
                if op == BoilingOp::Wall {
                    self.go::<e::BoilingWall>(s.n, &args)
                } else {
                    self.go::<e::BoilingWallCells>(s.wcell.len as usize, &args)
                }
            }
            BoilingOp::Cells => self.go::<e::BoilingCells>(self.nc, &args),
        }
    }

    fn two_fluid_energy(
        &mut self,
        op: super::EnergyOp,
        b: &super::EnergyBufs,
        k: &super::EnergyConsts,
    ) -> Result<()> {
        use super::EnergyOp as O;
        use foehncraft_kernels::twofluid::MAX_DISP;
        self.not_on_ranks("the two-fluid model")?;
        let nd = k.disp.len();
        ensure!(
            (1..=MAX_DISP).contains(&nd),
            "flow device: {nd} dispersed phases (1 to {MAX_DISP} are supported)"
        );
        let need = |x: Option<Buf>, what: &str| -> Result<Buf> {
            x.ok_or_else(|| {
                anyhow::anyhow!("flow device: the energy operation {op:?} needs `{what}`")
            })
        };
        let (outs, ins): (Vec<Buf>, Vec<Buf>) = match op {
            O::Density => (
                [need(b.rho, "rho")?].into_iter().chain(b.psi).collect(),
                vec![need(b.p, "p")?, need(b.p_base, "p_base")?, need(b.t, "t")?],
            ),
            O::Storage => (
                vec![need(b.val, "val")?],
                vec![
                    need(b.alpha, "alpha")?,
                    need(b.psi, "psi")?,
                    need(b.rho, "rho")?,
                ],
            ),
            O::Volume => (
                vec![need(b.dalpha, "dalpha")?, need(b.src, "src")?],
                vec![
                    need(b.alpha, "alpha")?,
                    need(b.alpha_f, "alpha_f")?,
                    need(b.mass, "mass")?,
                    need(b.rho, "rho")?,
                    need(b.rho_old, "rho_old")?,
                ],
            ),
            O::Faces => (
                vec![need(b.conv, "conv")?],
                vec![
                    need(b.alpha_f, "alpha_f")?,
                    need(b.mass, "mass")?,
                    need(b.rho, "rho")?,
                ],
            ),
            O::Correct => (
                vec![need(b.dalpha, "dalpha")?, need(b.src, "src")?],
                vec![
                    need(b.alpha, "alpha")?,
                    need(b.psi, "psi")?,
                    need(b.rho, "rho")?,
                    need(b.dp, "dp")?,
                ],
            ),
            O::Capacity => (
                vec![need(b.cap, "cap")?, need(b.su, "su")?, need(b.sp, "sp")?],
                [need(b.alpha, "alpha")?, need(b.rho, "rho")?]
                    .into_iter()
                    .chain(b.q_wall)
                    .chain(b.qsu)
                    .chain(b.qsp)
                    .collect(),
            ),
            O::Change => {
                ensure!(
                    b.u_d.len() == 1,
                    "flow device: the phase change needs the velocity of the vapour"
                );
                need(b.u_l.map(|u| u.x), "u_l")?;
                let mut ins = vec![
                    need(b.p, "p")?,
                    need(b.p_base, "p_base")?,
                    need(b.alpha, "alpha")?,
                    need(b.t, "t")?,
                    need(b.t_l, "t_l")?,
                    need(b.rho, "rho")?,
                    need(b.rho_l, "rho_l")?,
                ];
                ins.extend(b.u_l.iter().flat_map(|u| u.all()));
                ins.extend(b.u_d[0].all());
                (
                    vec![
                        need(b.alpha_out, "alpha_out")?,
                        need(b.gamma, "gamma")?,
                        need(b.qsu, "qsu")?,
                        need(b.qsp, "qsp")?,
                        need(b.qsu_l, "qsu_l")?,
                        need(b.qsp_l, "qsp_l")?,
                        need(b.src, "src")?,
                    ],
                    ins,
                )
            }
            O::Exchange => {
                ensure!(
                    b.t_d.len() == nd
                        && b.cap_d.len() == nd
                        && b.alpha_d.len() == nd
                        && b.u_d.len() == nd,
                    "flow device: the energy exchange needs the arrays of {nd} phases"
                );
                let mut ins = vec![need(b.cap_l, "cap_l")?, need(b.rho_l, "rho_l")?];
                let ul = b.u_l.ok_or_else(|| {
                    anyhow::anyhow!("flow device: the energy exchange needs `u_l`")
                })?;
                ins.extend(ul.all());
                ins.extend(b.cap_d.iter().chain(&b.alpha_d).copied());
                ins.extend(b.u_d.iter().flat_map(|u| u.all()));
                let mut outs = vec![need(b.t_l, "t_l")?];
                outs.extend(b.t_d.iter().copied());
                (outs, ins)
            }
        };
        check(&outs, &ins)?;
        let o = |x: Option<Buf>| x.map_or(Raw::EMPTY, |x| self.r(x));
        let mut args = e::TwoFluidEnergyArgs {
            m: self.m,
            dt: k.dt,
            alpha_min: k.alpha_min,
            nd: nd as u32,
            pc: k.pc.map_or(u32::MAX, |i| i as u32),
            phase: k.phase,
            liquid: k.liquid,
            disp: [Default::default(); MAX_DISP],
            p: o(b.p),
            p_base: o(b.p_base),
            t: o(b.t),
            alpha: o(b.alpha),
            alpha_f: o(b.alpha_f),
            mass: o(b.mass),
            rho: o(b.rho),
            rho_old: o(b.rho_old),
            psi: o(b.psi),
            val: o(b.val),
            q_wall: o(b.q_wall),
            conv: o(b.conv),
            dalpha: o(b.dalpha),
            src: o(b.src),
            su: o(b.su),
            sp: o(b.sp),
            cap: o(b.cap),
            qsu: o(b.qsu),
            qsp: o(b.qsp),
            qsu_l: o(b.qsu_l),
            qsp_l: o(b.qsp_l),
            gamma: o(b.gamma),
            alpha_out: o(b.alpha_out),
            t_l: o(b.t_l),
            cap_l: o(b.cap_l),
            rho_l: o(b.rho_l),
            u_l: b.u_l.map_or(Raw3::default(), |u| self.r3(u)),
            t_d: [Raw::EMPTY; MAX_DISP],
            cap_d: [Raw::EMPTY; MAX_DISP],
            alpha_d: [Raw::EMPTY; MAX_DISP],
            u_d: [Raw3::default(); MAX_DISP],
            dp: o(b.dp),
        };
        for (i, c) in k.disp.iter().enumerate() {
            args.disp[i] = *c;
        }
        if op == O::Change {
            args.u_d[0] = self.r3(b.u_d[0]);
        }
        if op == O::Exchange {
            for i in 0..nd {
                args.t_d[i] = self.r(b.t_d[i]);
                args.cap_d[i] = self.r(b.cap_d[i]);
                args.alpha_d[i] = self.r(b.alpha_d[i]);
                args.u_d[i] = self.r3(b.u_d[i]);
            }
        }
        match op {
            O::Density => self.go::<e::TwoFluidEnergyDensity>(self.nc, &args),
            O::Volume => self.go::<e::TwoFluidEnergyVolume>(self.nc, &args),
            O::Faces => self.go::<e::TwoFluidEnergyFaces>(self.nf, &args),
            O::Capacity => self.go::<e::TwoFluidEnergyCapacity>(self.nc, &args),
            O::Exchange => self.go::<e::TwoFluidEnergyExchange>(self.nc, &args),
            O::Change => self.go::<e::TwoFluidEnergyChange>(self.nc, &args),
            O::Storage => self.go::<e::TwoFluidEnergyStorage>(self.nc, &args),
            O::Correct => self.go::<e::TwoFluidEnergyCorrect>(self.nc, &args),
        }
    }

    fn two_fluid_cavitation(
        &mut self,
        op: super::CavitationOp,
        b: &super::CavitationBufs,
        k: &super::CavitationConsts,
    ) -> Result<()> {
        use super::CavitationOp as O;
        self.not_on_ranks("the two-fluid model")?;
        let need = |x: Option<Buf>, what: &str| -> Result<Buf> {
            x.ok_or_else(|| {
                anyhow::anyhow!("flow device: the cavitation operation {op:?} needs `{what}`")
            })
        };
        let (outs, ins): (Vec<Buf>, Vec<Buf>) = match op {
            O::Rate => (
                vec![
                    need(b.gamma, "gamma")?,
                    need(b.dalpha, "dalpha")?,
                    need(b.diag, "diag")?,
                    need(b.diam, "diam")?,
                    need(b.src, "src")?,
                    need(b.qsu, "qsu")?,
                    need(b.qsp, "qsp")?,
                    need(b.qsu_l, "qsu_l")?,
                    need(b.qsp_l, "qsp_l")?,
                ],
                vec![
                    need(b.p, "p")?,
                    need(b.p_base, "p_base")?,
                    need(b.alpha, "alpha")?,
                    need(b.alpha_l, "alpha_l")?,
                    need(b.t, "t")?,
                    need(b.t_l, "t_l")?,
                    need(b.rho, "rho")?,
                    need(b.rho_l, "rho_l")?,
                    need(b.number, "number")?,
                ],
            ),
            O::Diagonal => (vec![need(b.val, "val")?], vec![need(b.diag, "diag")?]),
            O::Size => (
                vec![need(b.number, "number")?, need(b.diam, "diam")?],
                vec![need(b.alpha, "alpha")?],
            ),
            O::Number => (
                vec![need(b.number_new, "number_new")?],
                vec![
                    need(b.flux, "flux")?,
                    need(b.inflow, "inflow")?,
                    need(b.number, "number")?,
                ],
            ),
            O::Correct => (
                vec![
                    need(b.gamma, "gamma")?,
                    need(b.dalpha, "dalpha")?,
                    need(b.src, "src")?,
                    need(b.qsu, "qsu")?,
                    need(b.qsp, "qsp")?,
                    need(b.qsu_l, "qsu_l")?,
                    need(b.qsp_l, "qsp_l")?,
                ],
                vec![
                    need(b.p, "p")?,
                    need(b.p_base, "p_base")?,
                    need(b.alpha, "alpha")?,
                    need(b.alpha_l, "alpha_l")?,
                    need(b.t, "t")?,
                    need(b.t_l, "t_l")?,
                    need(b.rho, "rho")?,
                    need(b.rho_l, "rho_l")?,
                    need(b.number, "number")?,
                    need(b.dp, "dp")?,
                ],
            ),
        };
        check(&outs, &ins)?;
        let o = |x: Option<Buf>| x.map_or(Raw::EMPTY, |x| self.r(x));
        let args = e::TwoFluidCavitationArgs {
            m: self.m,
            dt: k.dt,
            cav: k.cav,
            liquid: k.liquid,
            phase: k.phase,
            p: o(b.p),
            p_base: o(b.p_base),
            alpha: o(b.alpha),
            alpha_l: o(b.alpha_l),
            t: o(b.t),
            t_l: o(b.t_l),
            rho: o(b.rho),
            rho_l: o(b.rho_l),
            number: o(b.number),
            flux: o(b.flux),
            inflow: o(b.inflow),
            val: o(b.val),
            gamma: o(b.gamma),
            dalpha: o(b.dalpha),
            diag: o(b.diag),
            diam: o(b.diam),
            src: o(b.src),
            qsu: o(b.qsu),
            qsp: o(b.qsp),
            qsu_l: o(b.qsu_l),
            qsp_l: o(b.qsp_l),
            number_new: o(b.number_new),
            dp: o(b.dp),
        };
        match op {
            O::Correct => self.go::<e::TwoFluidCavitationCorrect>(self.nc, &args),
            O::Rate => self.go::<e::TwoFluidCavitationRate>(self.nc, &args),
            O::Diagonal => self.go::<e::TwoFluidCavitationDiagonal>(self.nc, &args),
            O::Size => self.go::<e::TwoFluidCavitationSize>(self.nc, &args),
            O::Number => self.go::<e::TwoFluidCavitationNumber>(self.nc, &args),
        }
    }

    fn set_mass_source(&mut self, b: Option<Buf>) -> Result<()> {
        self.m.mass_source = match b {
            Some(b) => {
                ensure!(
                    self.r(b).len as usize >= self.nc,
                    "flow device: a mass source of {} cells expected",
                    self.nc
                );
                self.r(b)
            }
            None => Raw::EMPTY,
        };
        Ok(())
    }

    fn two_fluid_eliminate(&mut self, b: &super::EliminateBufs) -> Result<()> {
        use foehncraft_kernels::twofluid::MAX_DISP;
        self.not_on_ranks("the two-fluid model")?;
        let nd = b.phases.len();
        ensure!(
            (1..=MAX_DISP).contains(&nd),
            "flow device: {nd} dispersed phases (1 to {MAX_DISP} are supported)"
        );
        let full = !b.pairs.is_empty();
        if full {
            ensure!(
                b.pairs.len() == nd * (nd - 1) / 2 && b.phases.iter().all(|p| p.u_lag.is_some()),
                "flow device: the N x N elimination needs {} pairs and u_lag of every phase",
                nd * (nd - 1) / 2
            );
        }
        let mut outs: Vec<Buf> = b.ul.all().into_iter().chain(b.d_l).collect();
        let mut ins: Vec<Buf> = b.diag_l.all().into_iter().chain(b.ul_lag.all()).collect();
        ins.extend(b.pairs.iter().copied());
        for p in &b.phases {
            outs.extend(p.u.all());
            outs.extend(p.d);
            ins.extend([p.alpha, p.kv]);
            ins.extend(p.kv_time);
            ins.extend(p.diag.all());
            if full {
                ins.extend(p.u_lag.into_iter().flat_map(|u| u.all()));
            }
        }
        check(&outs, &ins)?;
        let mut args = e::TwoFluidElimArgs {
            m: self.m,
            nd: nd as u32,
            full: u32::from(full),
            alpha: [Raw::EMPTY; MAX_DISP],
            kv: [Raw::EMPTY; MAX_DISP],
            kv_time: [Raw::EMPTY; MAX_DISP],
            diag_d: [Raw3::default(); MAX_DISP],
            ud: [Raw3::default(); MAX_DISP],
            d_d: [[Raw::EMPTY; 3]; MAX_DISP],
            diag_l: self.r3(b.diag_l),
            ul: self.r3(b.ul),
            ul_lag: self.r3(b.ul_lag),
            d_l: b.d_l.map(|x| self.r(x)),
            pairs: [Raw::EMPTY; foehncraft_kernels::twofluid::MAX_PAIRS],
            ud_lag: [Raw3::default(); MAX_DISP],
        };
        for (i, p) in b.pairs.iter().enumerate() {
            args.pairs[i] = self.r(*p);
        }
        for (k, p) in b.phases.iter().enumerate() {
            if let Some(u) = p.u_lag.filter(|_| full) {
                args.ud_lag[k] = self.r3(u);
            }
            args.alpha[k] = self.r(p.alpha);
            args.kv[k] = self.r(p.kv);
            if let Some(t) = p.kv_time {
                args.kv_time[k] = self.r(t);
            }
            args.diag_d[k] = self.r3(p.diag);
            args.ud[k] = self.r3(p.u);
            args.d_d[k] = p.d.map(|x| self.r(x));
        }
        self.go::<e::TwoFluidEliminate>(self.nc, &args)
    }

    fn two_fluid_stress(&mut self, alpha: Buf, mu: Buf) -> Result<()> {
        self.not_on_ranks("the two-fluid model")?;
        self.unary::<e::TwoFluidStress>(self.nf, 1.0, alpha, mu)
    }

    fn two_fluid_weight(&mut self, b: &super::WeightBufs, out: &super::ForceBufs) -> Result<()> {
        use foehncraft_kernels::twofluid::MAX_DISP;
        self.not_on_ranks("the two-fluid model")?;
        let nd = b.phases.len();
        ensure!(
            (1..=MAX_DISP).contains(&nd),
            "flow device: {nd} dispersed phases (1 to {MAX_DISP} are supported)"
        );
        let l = &b.liquid;
        let mut ins = vec![l.alpha, l.d];
        ins.extend(l.u.all());
        for p in &b.phases {
            ins.extend([p.alpha, p.d, p.kv]);
            ins.extend(p.u.all());
        }
        check(&[out.body.x, out.body.y, out.body.z, out.rho], &ins)?;
        let mut args = e::TwoFluidWeightArgs {
            m: self.m,
            nd: nd as u32,
            g: b.g,
            alpha_min: b.alpha_min,
            rho_d: [0.0; MAX_DISP],
            rho_l: l.rho,
            alpha: [Raw::EMPTY; MAX_DISP],
            alpha_l: self.r(l.alpha),
            d: [Raw::EMPTY; MAX_DISP],
            d_l: self.r(l.d),
            kv: [Raw::EMPTY; MAX_DISP],
            u: [Raw3::default(); MAX_DISP],
            ul: self.r3(l.u),
            body: self.r3(out.body),
            rho: self.r(out.rho),
        };
        for (k, p) in b.phases.iter().enumerate() {
            args.rho_d[k] = p.rho;
            args.alpha[k] = self.r(p.alpha);
            args.d[k] = self.r(p.d);
            args.kv[k] = self.r(p.kv);
            args.u[k] = self.r3(p.u);
        }
        self.go::<e::TwoFluidWeight>(self.nc, &args)
    }

    fn two_fluid_jump(&mut self, b: &super::ForceBufs) -> Result<()> {
        self.not_on_ranks("the two-fluid model")?;
        check(&[b.offset, b.rho_f], &[b.rho, b.body.x, b.body.y, b.body.z])?;
        let args = e::TwoFluidForceArgs {
            m: self.m,
            body: self.r3(b.body),
            rho: self.r(b.rho),
            offset: self.r(b.offset),
            rho_f: self.r(b.rho_f),
            w: Raw3::default(),
            phi: Raw::EMPTY,
            bc_a: Raw::EMPTY,
            bc_b: Raw::EMPTY,
            out: Raw3::default(),
        };
        self.go::<e::TwoFluidJump>(self.nf, &args)
    }

    fn two_fluid_force(
        &mut self,
        b: &super::ForceBufs,
        hydrostatic: bool,
        phi: Buf,
        mask: Mask,
        value: Buf,
        out: Buf3,
    ) -> Result<()> {
        self.not_on_ranks("the two-fluid model")?;
        check(&out.all(), &[phi, value, b.rho, b.offset, b.rho_f])?;
        check(&out.all(), &b.body.all())?;
        self.constants(mask, value)?;
        let args = e::TwoFluidForceArgs {
            m: self.m,
            body: if hydrostatic {
                self.r3(b.body)
            } else {
                Raw3::default()
            },
            rho: self.r(b.rho),
            offset: if hydrostatic {
                self.r(b.offset)
            } else {
                Raw::EMPTY
            },
            rho_f: self.r(b.rho_f),
            w: self.lsq_p,
            phi: self.r(phi),
            bc_a: self.r(self.mask(mask)),
            bc_b: self.r(self.scratch),
            out: self.r3(out),
        };
        self.go::<e::TwoFluidForce>(self.nc, &args)
    }

    fn two_fluid_flux(
        &mut self,
        b: &super::ForceBufs,
        a: &FluxArgs,
        alpha: Buf,
        coefficient: Option<(Buf, Buf)>,
        out: Buf,
    ) -> Result<()> {
        self.not_on_ranks("the two-fluid model")?;
        check(&[out], &[alpha, b.rho, b.rho_f])?;
        if let Some((dc, cf)) = coefficient {
            check(&[cf], &[dc, out, alpha, b.rho, b.rho_f])?;
        }
        let args = e::TwoFluidFluxArgs {
            flux: self.flux_args(a, out)?,
            alpha: self.r(alpha),
            rho: self.r(b.rho),
            rho_f: self.r(b.rho_f),
            dc: coefficient.map_or(Raw::EMPTY, |(dc, _)| self.r(dc)),
            cf: coefficient.map_or(Raw::EMPTY, |(_, cf)| self.r(cf)),
        };
        self.go::<e::TwoFluidFlux>(self.nf, &args)
    }

    fn two_fluid_blend(&mut self, b: &super::BlendBufs) -> Result<()> {
        use foehncraft_kernels::twofluid::{MAX_DISP, MAX_PAIRS};
        self.not_on_ranks("the two-fluid model")?;
        let nd = b.alpha.len();
        ensure!(
            (1..=MAX_DISP).contains(&nd)
                && b.u.len() == nd
                && b.k.len() == nd
                && b.share.len() == nd
                && (b.pairs.is_empty() || b.pairs.len() == nd * (nd - 1) / 2),
            "flow device: the blending of {nd} dispersed phases needs their fractions, \
             velocities, constants and shares, and none or {} pairs",
            nd * (nd.max(1) - 1) / 2
        );
        let mut outs: Vec<Buf> = b.share.clone();
        outs.push(b.share_l);
        outs.extend(b.pairs.iter().copied());
        let mut ins: Vec<Buf> = b.alpha.clone();
        ins.extend(b.u.iter().flat_map(|u| u.all()));
        check(&outs, &ins)?;
        let mut args = e::TwoFluidBlendArgs {
            m: self.m,
            nd: nd as u32,
            pad: 0,
            a0: b.start,
            a1: b.full,
            alpha: [Raw::EMPTY; MAX_DISP],
            ud: [Raw3::default(); MAX_DISP],
            k: [foehncraft_kernels::twofluid::Constants::default(); MAX_DISP],
            share: [Raw::EMPTY; MAX_DISP],
            share_l: self.r(b.share_l),
            pairs: [Raw::EMPTY; MAX_PAIRS],
        };
        for k in 0..nd {
            args.alpha[k] = self.r(b.alpha[k]);
            args.ud[k] = self.r3(b.u[k]);
            args.k[k] = b.k[k];
            args.share[k] = self.r(b.share[k]);
        }
        for (i, p) in b.pairs.iter().enumerate() {
            args.pairs[i] = self.r(*p);
        }
        self.go::<e::TwoFluidBlend>(self.nc, &args)
    }

    fn two_fluid_transport(&mut self, b: &super::TransportBufs) -> Result<()> {
        use foehncraft_kernels::twofluid::MAX_DISP;
        self.not_on_ranks("the two-fluid model")?;
        let nd = b.phases.len();
        ensure!(
            (1..=MAX_DISP).contains(&nd),
            "flow device: {nd} dispersed phases (1 to {MAX_DISP} are supported)"
        );
        let outs: Vec<Buf> = b.phases.iter().map(|p| p.out).collect();
        let mut ins: Vec<Buf> = vec![b.mass_l, b.mix];
        for p in &b.phases {
            ins.extend([p.alpha, p.alpha_b, p.mass]);
            ins.extend(p.grad.all());
        }
        check(&outs, &ins)?;
        let mut args = e::TwoFluidTransportArgs {
            m: self.m,
            nd: nd as u32,
            scheme: b.scheme,
            alpha: [Raw::EMPTY; MAX_DISP],
            grad: [Raw3::default(); MAX_DISP],
            alpha_b: [Raw::EMPTY; MAX_DISP],
            mass: [Raw::EMPTY; MAX_DISP],
            inv_rho: [0.0; MAX_DISP],
            mass_l: self.r(b.mass_l),
            inv_rho_l: 1.0 / b.rho_l,
            mix: self.r(b.mix),
            out: [Raw::EMPTY; MAX_DISP],
        };
        for (k, p) in b.phases.iter().enumerate() {
            ensure!(
                self.r(p.alpha_b).len as usize >= self.nb,
                "flow device: inflow fractions of {} boundary faces expected",
                self.nb
            );
            args.alpha[k] = self.r(p.alpha);
            args.grad[k] = self.r3(p.grad);
            args.alpha_b[k] = self.r(p.alpha_b);
            args.mass[k] = self.r(p.mass);
            args.inv_rho[k] = 1.0 / p.rho;
            args.out[k] = self.r(p.out);
        }
        self.go::<e::TwoFluidTransport>(self.nf, &args)
    }

    fn material_bufs(&self) -> super::MaterialBufs {
        super::MaterialBufs {
            rho: self.rho_buf,
            rho_face: self.rho_face_buf,
            mu: self.mu_buf,
            body: self.body.map(|b| Buf3 {
                x: b[0],
                y: b[1],
                z: b[2],
            }),
            jump: self.balanced.map(|b| b.0),
        }
    }

    fn correct_fluxes(&mut self, cf: Buf, m: Buf, pc: Buf, out: Buf) -> Result<()> {
        check(&[out], &[cf, m, pc])?;
        let args = e::CorrectFluxArgs {
            m: self.m,
            cf: self.r(cf),
            mass_flux: self.r(m),
            pc: self.r(pc),
            out: self.r(out),
        };
        self.go::<e::CorrectFluxes>(self.nf, &args)
    }

    fn correct_velocity(&mut self, dc: Buf, grad: Buf3, u: Buf3) -> Result<()> {
        let mut ins = vec![dc];
        ins.extend(grad.all());
        check(&u.all(), &ins)?;
        let args = e::CorrectVelocityArgs {
            dc: self.r(dc),
            grad: self.r3(grad),
            u: self.r3(u),
        };
        self.go::<e::CorrectVelocity>(self.nc, &args)?;
        self.x.exchange(&u.all())
    }

    fn neighbour_correction(
        &mut self,
        val: Buf,
        x: Buf,
        diag: Buf,
        out: Buf,
        own: f64,
    ) -> Result<()> {
        check(&[out], &[val, x, diag])?;
        let args = e::NeighbourArgs {
            m: self.m,
            val: self.r(val),
            x: self.r(x),
            diag: self.r(diag),
            out: self.r(out),
            own,
        };
        self.go::<e::NeighbourCorrection>(self.nc, &args)?;
        self.x.exchange(&[out])
    }

    fn delta_flux(&mut self, delta: Buf3, out: Buf) -> Result<()> {
        check(&[out], &delta.all())?;
        let args = e::DeltaFluxArgs {
            m: self.m,
            delta: self.r3(delta),
            out: self.r(out),
        };
        self.go::<e::DeltaFlux>(self.nf, &args)
    }

    fn transpose(&mut self, val: Buf, out: Buf) -> Result<()> {
        self.not_on_ranks("transpose")?;
        let n = self.m.transpose.len as usize;
        ensure!(
            self.r(val).len as usize == n && self.r(out).len as usize == n,
            "transpose: matrices of {n} slots expected"
        );
        self.unary::<e::Transpose>(n, 0.0, val, out)
    }

    fn matrix_product(&mut self, val: Buf, x: Buf, out: Buf) -> Result<()> {
        self.product::<e::MatrixProduct>(val, x, out)
    }

    fn transposed_product(&mut self, val: Buf, x: Buf, out: Buf) -> Result<()> {
        self.product::<e::TransposedProduct>(val, x, out)
    }

    fn solve(
        &mut self,
        val: Buf,
        rhs: Buf,
        x: Buf,
        pc: Preconditioner,
        cg: bool,
        tol: f64,
        max_iter: usize,
    ) -> Result<(usize, f64)> {
        self.x.solve(val, rhs, x, pc, cg, tol, max_iter)
    }

    fn amg_setup(&mut self, val: Buf, s: &AmgSettings) -> Result<()> {
        // the work queued before is not the setup's (on a GPU the first
        // read of the setup would wait for it and book it here)
        self.x.sync()?;
        let t = std::time::Instant::now();
        let plan = self.multigrid.plan();
        let r = self.x.amg_setup(val, s, false, plan);
        self.multigrid.book(t.elapsed().as_secs_f64());
        r
    }

    fn amg_setup_slot(
        &mut self,
        slot: usize,
        val: Buf,
        s: &AmgSettings,
        symmetric_part: bool,
    ) -> Result<()> {
        self.amg_select(slot)?;
        // the work queued before is not the setup's (on a GPU the first
        // read of the setup would wait for it and book it here)
        self.x.sync()?;
        let t = std::time::Instant::now();
        let plan = self.multigrid.plan();
        let r = self.x.amg_setup(val, s, symmetric_part, plan);
        self.multigrid.book(t.elapsed().as_secs_f64());
        r
    }

    fn amg_select(&mut self, slot: usize) -> Result<()> {
        self.multigrid.slot = slot;
        self.x.amg_slot(slot)
    }

    fn reduction_setup_slot(&mut self, slot: usize, val: Buf, s: &ReductionSettings) -> Result<()> {
        self.amg_select(slot)?;
        // the work queued before is not the setup's (on a GPU the first
        // read of the setup would wait for it and book it here)
        self.x.sync()?;
        let t = std::time::Instant::now();
        let plan = self.multigrid.plan();
        let r = self.x.reduction_setup(val, s, plan);
        self.multigrid.book(t.elapsed().as_secs_f64());
        r
    }

    fn set_multigrid_refresh(&mut self, values: bool) {
        self.multigrid.refresh = values;
    }

    fn forget_multigrid_plan(&mut self) -> bool {
        let slot = self.multigrid.slot;
        let plan = self.multigrid.plans.get_mut(slot).and_then(Option::take);
        plan.is_some_and(|p| p.refreshes > 0)
    }

    fn multigrid_setup_seconds(&self) -> f64 {
        self.multigrid.seconds
    }

    fn multigrid_slots(&self) -> Vec<super::MultigridSlot> {
        let mut v = self.multigrid.slots.clone();
        v.sort_by_key(|b| b.slot);
        v
    }

    fn multigrid_setup_counts(&self) -> (usize, usize, usize) {
        (
            self.multigrid.full,
            self.multigrid.refreshed,
            self.x.multigrid_device_refreshes(),
        )
    }

    fn multigrid_seeds(&self) -> Vec<SlotSeed> {
        if !self.multigrid.refresh {
            return Vec::new();
        }
        let plans = self.multigrid.plans.iter().enumerate();
        plans
            .filter_map(|(slot, p)| {
                let p = p.as_ref()?;
                let (seed, matrix) = p.seed();
                Some(SlotSeed {
                    slot,
                    seed,
                    matrix: matrix.clone(),
                    partials: p.partials().to_vec(),
                })
            })
            .collect()
    }

    fn restore_multigrid_seeds(&mut self, seeds: &[SlotSeed]) -> Result<()> {
        if !self.multigrid.refresh {
            return Ok(());
        }
        let plans = &mut self.multigrid.plans;
        plans.clear();
        for s in seeds {
            if plans.len() <= s.slot {
                plans.resize_with(s.slot + 1, || None);
            }
            plans[s.slot] = Some(Plan::from_seed_with(
                &s.seed,
                s.matrix.clone(),
                &s.partials,
            )?);
        }
        Ok(())
    }

    fn multigrid_cycles(&mut self, val: Buf, rhs: Buf, x: Buf, cycles: usize) -> Result<()> {
        self.x.cycles(val, rhs, x, cycles)
    }

    fn face_viscosity(&self) -> Buf {
        self.mu_buf
    }

    fn set_density(&mut self, cell: &[f64], face: &[f64]) -> Result<()> {
        // on ranks the cells may come with their halo
        ensure!(
            cell.len() >= self.nc && face.len() == self.nf,
            "flow device: density fields of {} cells and {} faces expected",
            self.nc,
            self.nf
        );
        self.x.upload(self.rho_buf, cell)?;
        self.x.upload(self.rho_face_buf, face)
    }

    fn set_balanced_force(&mut self, jump: &[f64], pb: &[f64]) -> Result<()> {
        ensure!(
            jump.len() == self.nf && pb.len() == self.nb,
            "flow device: balanced-force arrays of {} faces and {} boundary faces expected",
            self.nf,
            self.nb
        );
        let (bj, bp) = match self.balanced {
            Some(b) => b,
            None => {
                let b = (self.x.alloc(self.nf)?, self.x.alloc(self.nb)?);
                self.balanced = Some(b);
                self.m.jump_offset = self.x.raw(b.0);
                self.m.pb_offset = self.x.raw(b.1);
                b
            }
        };
        self.x.upload(bj, jump)?;
        self.x.upload(bp, pb)
    }

    fn set_variable_density(
        &mut self,
        source: Option<&[f64]>,
        old: Option<&[f64]>,
        old2: Option<&[f64]>,
    ) -> Result<()> {
        let b = match self.variable {
            Some(b) => b,
            None => {
                let b = [
                    self.x.alloc(self.nc)?,
                    self.x.alloc(self.nc)?,
                    self.x.alloc(self.nc)?,
                ];
                self.variable = Some(b);
                b
            }
        };
        let mut raws = [Raw::EMPTY; 3];
        for (i, v) in [source, old, old2].into_iter().enumerate() {
            if let Some(v) = v {
                // on ranks the levels may come with their halo
                ensure!(
                    v.len() >= self.nc,
                    "flow device: a variable-density array of {} cells expected",
                    self.nc
                );
                self.x.upload(b[i], v)?;
                raws[i] = self.x.raw(b[i]);
            }
        }
        self.m.mass_source = raws[0];
        self.m.rho_old = raws[1];
        self.m.rho_old2 = raws[2];
        Ok(())
    }

    fn wall_setup(&mut self, w: &WallStatic) -> Result<()> {
        ensure!(
            w.ptr.len() == w.cells.len() + 1 && w.slots.len() == w.faces.len(),
            "flow device: inconsistent wall arrays"
        );
        let mut up = |v: &[u32]| -> Result<Raw<u32>> {
            if v.is_empty() {
                Ok(Raw::EMPTY)
            } else {
                self.x.alloc_u32(v)
            }
        };
        ensure!(
            w.sample.is_empty() || w.sample.len() == w.faces.len(),
            "flow device: inconsistent wall sample cells"
        );
        let arrays = [
            up(&w.faces)?,
            up(&w.cells)?,
            up(&w.ptr)?,
            up(&w.slots)?,
            up(&w.sample)?,
        ];
        self.wall = Some(arrays);
        Ok(())
    }

    fn sst_cells(&mut self, a: &SstCellOps) -> Result<()> {
        let mut ins = vec![a.k, a.w, a.d];
        for g in &a.grad_u {
            ins.extend(g.all());
        }
        ins.extend(a.grad_k.all());
        ins.extend(a.grad_w.all());
        if let Some((x, y)) = a.add {
            ins.push(x);
            ins.push(y);
        }
        if let Some((x, y)) = a.wall {
            ins.push(x);
            ins.push(y);
        }
        if let Some(x) = a.fr1 {
            ins.push(x);
        }
        if let Some(h) = a.hybrid {
            ins.extend([h.delta, h.h_max, h.h_min]);
        }
        let mut outs = vec![a.nu_t, a.f1, a.pk, a.dk, a.dw, a.capped];
        if let Some(s) = a.sources {
            outs.extend(s);
        }
        if let Some(h) = a.hybrid {
            outs.push(h.les);
        }
        check(&outs, &ins)?;
        let src = a.sources.map(|s| s.map(|b| self.r(b)));
        let none = Raw::EMPTY;
        let args = e::SstCellArgs {
            grad_u: self.rg(&a.grad_u),
            k: self.r(a.k),
            w: self.r(a.w),
            grad_k: self.r3(a.grad_k),
            grad_w: self.r3(a.grad_w),
            d: self.r(a.d),
            nu: a.nu,
            nu_cell: a.nu_cell.map_or(Raw::EMPTY, |b| self.r(b)),
            c: a.c,
            o: a.o,
            add_k: a.add.map_or(none, |(x, _)| self.r(x)),
            add_w: a.add.map_or(none, |(_, y)| self.r(y)),
            wall_mask: a.wall.map_or(none, |(x, _)| self.r(x)),
            wall_pk: a.wall.map_or(none, |(_, y)| self.r(y)),
            fr1: a.fr1.map_or(none, |x| self.r(x)),
            nu_t: self.r(a.nu_t),
            f1: self.r(a.f1),
            pk: self.r(a.pk),
            su_k: src.map_or(none, |s| s[0]),
            sp_k: src.map_or(none, |s| s[1]),
            su_w: src.map_or(none, |s| s[2]),
            sp_w: src.map_or(none, |s| s[3]),
            dk: self.r(a.dk),
            dw: self.r(a.dw),
            capped: self.r(a.capped),
            hyb_mode: a.hybrid.map_or(0, |h| h.mode),
            hyb_delta: a.hybrid.map_or(none, |h| self.r(h.delta)),
            hyb_hmax: a.hybrid.map_or(none, |h| self.r(h.h_max)),
            hyb_hmin: a.hybrid.map_or(none, |h| self.r(h.h_min)),
            hyb_les: a.hybrid.map_or(none, |h| self.r(h.les)),
        };
        self.go::<e::SstCells>(self.nc, &args)?;
        // (ν_t and F1 are read at faces)
        self.x.exchange(&outs)
    }

    fn strain_component(&mut self, grad_u: [Buf3; 3], comp: u32, out: Buf) -> Result<()> {
        self.not_on_ranks("strain component")?;
        let ins: Vec<Buf> = grad_u.iter().flat_map(|g| g.all()).collect();
        check(&[out], &ins)?;
        let args = self.curvature_args(grad_u, out);
        let args = e::CurvatureArgs { comp, ..args };
        self.go::<e::StrainCells>(self.nc, &args)
    }

    fn convective_derivative(
        &mut self,
        u: Buf3,
        v_frame: Option<Buf3>,
        grad: Buf3,
        old: Option<(Buf, Buf, f64)>,
        out: Buf,
    ) -> Result<()> {
        self.not_on_ranks("convective derivative")?;
        let mut ins = u.all().to_vec();
        ins.extend(grad.all());
        if let Some(v) = v_frame {
            ins.extend(v.all());
        }
        if let Some((a, b, _)) = old {
            ins.push(a);
            ins.push(b);
        }
        check(&[out], &ins)?;
        let none = Raw::EMPTY;
        let base = self.curvature_args([grad, grad, grad], out);
        let args = e::CurvatureArgs {
            u: self.r3(u),
            v_frame: v_frame.map_or(Raw3::default(), |v| self.r3(v)),
            grad: self.r3(grad),
            s: old.map_or(none, |(a, _, _)| self.r(a)),
            s_old: old.map_or(none, |(_, b, _)| self.r(b)),
            inv_dt: old.map_or(0.0, |(_, _, x)| x),
            ..base
        };
        self.go::<e::ConvectiveDerivative>(self.nc, &args)
    }

    fn curvature_cells(&mut self, a: &CurvatureOps) -> Result<()> {
        self.not_on_ranks("curvature cells")?;
        let mut ins: Vec<Buf> = a.grad_u.iter().flat_map(|g| g.all()).collect();
        ins.extend(a.dsdt);
        ins.push(a.w);
        if let Some(o) = a.omega_rot {
            ins.extend(o.all());
        }
        check(&[a.out], &ins)?;
        let base = self.curvature_args(a.grad_u, a.out);
        let args = e::CurvatureArgs {
            dsdt: a.dsdt.map(|b| self.r(b)),
            w: self.r(a.w),
            omega_rot: a.omega_rot.map_or(Raw3::default(), |o| self.r3(o)),
            rot: a.rot,
            spin: a.spin,
            c: a.c,
            smooth: a.smooth,
            ..base
        };
        self.go::<e::CurvatureCells>(self.nc, &args)
    }

    fn qcr_cells(
        &mut self,
        grad_u: [Buf3; 3],
        nu_t: Buf,
        c: &foehncraft_kernels::turb::sst::SstConstants,
        mode: u32,
        tau: [Buf; 6],
    ) -> Result<()> {
        self.not_on_ranks("qcr cells")?;
        let mut ins: Vec<Buf> = grad_u.iter().flat_map(|g| g.all()).collect();
        ins.push(nu_t);
        check(&tau, &ins)?;
        let args = e::QcrArgs {
            m: self.m,
            grad_u: self.rg(&grad_u),
            nu_t: self.r(nu_t),
            c: *c,
            mode,
            tau: tau.map(|b| self.r(b)),
            bf: Raw3::default(),
            gtau: [Raw3::default(); 6],
        };
        self.go::<e::QcrCells>(self.nc, &args)
    }

    fn explicit_stress_faces(
        &mut self,
        tau: [Buf; 6],
        gtau: Option<[Buf3; 6]>,
        bf: Buf3,
    ) -> Result<()> {
        self.not_on_ranks("explicit stress faces")?;
        let mut ins = tau.to_vec();
        if let Some(g) = gtau {
            ins.extend(g.iter().flat_map(|b| b.all()));
        }
        check(&bf.all(), &ins)?;
        let args = e::QcrArgs {
            m: self.m,
            grad_u: RawGrad::default(),
            nu_t: Raw::EMPTY,
            c: foehncraft_kernels::turb::sst::SstConstants::default(),
            mode: 0,
            tau: tau.map(|b| self.r(b)),
            bf: self.r3(bf),
            gtau: gtau.map_or([Raw3::default(); 6], |g| g.map(|b| self.r3(b))),
        };
        self.go::<e::ExplicitStressFaces>(self.nf, &args)
    }

    fn vertex_setup(&mut self, s: &VertexStencil) -> Result<usize> {
        let nv = s.vert_ptr.len().saturating_sub(1);
        ensure!(
            nv > 0
                && s.bface_ptr.len() == nv + 1
                && s.cell_ptr.len() == self.nc + 1
                && s.points.iter().all(|p| p.len() == nv)
                && s.vert_ptr[nv] as usize == s.vert_cells.len()
                && s.bface_ptr[nv] as usize == s.bfaces.len()
                && s.cell_ptr[self.nc] as usize == s.cell_verts.len(),
            "flow device: inconsistent vertex stencil"
        );
        let lists = [
            self.x.alloc_u32(&s.vert_ptr)?,
            self.x.alloc_u32(&s.vert_cells)?,
            self.x.alloc_u32(&s.bface_ptr)?,
            self.x.alloc_u32(&s.bfaces)?,
            self.x.alloc_u32(&s.cell_ptr)?,
            self.x.alloc_u32(&s.cell_verts)?,
        ];
        // vertex arrays (on ranks neither cell nor face fields)
        let points = Buf3 {
            x: self.x.alloc_plain(nv)?,
            y: self.x.alloc_plain(nv)?,
            z: self.x.alloc_plain(nv)?,
        };
        self.x.upload(points.x, &s.points[0])?;
        self.x.upload(points.y, &s.points[1])?;
        self.x.upload(points.z, &s.points[2])?;
        let (vmin, vmax) = (self.x.alloc_plain(nv)?, self.x.alloc_plain(nv)?);
        // on ranks: where the other ranks hold the shared vertices (their
        // global ids, gathered once)
        let shared = match self.x.comm().filter(|_| self.x.on_ranks()) {
            Some(c) => {
                ensure!(
                    s.shared.len() == s.shared_id.len(),
                    "flow device: inconsistent shared vertices"
                );
                // the ids as f64: exact below 2⁵³
                let ids: Vec<f64> = s.shared_id.iter().map(|&i| i as f64).collect();
                let all = c.all_gather_vec_f64(&ids);
                let me = c.rank();
                let mut at: std::collections::HashMap<u64, Vec<(u32, u32)>> =
                    std::collections::HashMap::new();
                for (r, list) in all.iter().enumerate() {
                    if r == me {
                        continue;
                    }
                    for (j, &id) in list.iter().enumerate() {
                        at.entry(id as u64).or_default().push((r as u32, j as u32));
                    }
                }
                Some(VertShared {
                    local: s.shared.clone(),
                    others: s
                        .shared_id
                        .iter()
                        .map(|id| at.remove(id).unwrap_or_default())
                        .collect(),
                })
            }
            None => None,
        };
        self.vert.push(VertSlot {
            lists,
            points,
            vmin,
            vmax,
            n_vert: nv,
        });
        self.vert_shared.push(shared);
        Ok(self.vert.len() - 1)
    }

    fn mlp_limiter(&mut self, a: &MlpOps) -> Result<()> {
        let Some(&v) = self.vert.get(a.slot) else {
            anyhow::bail!("flow device: no vertex stencil {}", a.slot);
        };
        let mut ins = vec![a.phi, a.bc_a, a.bc_b];
        ins.extend(a.grad.all());
        ins.extend(a.eps_cell);
        check(&[a.out], &ins)?;
        let [vp, vc, bp, bf, cp, cv] = v.lists;
        let args = e::MlpArgs {
            m: self.m,
            vert_ptr: vp,
            vert_cells: vc,
            bface_ptr: bp,
            bfaces: bf,
            cell_ptr: cp,
            cell_verts: cv,
            points: self.r3(v.points),
            phi: self.r(a.phi),
            bc_a: self.r(a.bc_a),
            bc_b: self.r(a.bc_b),
            grad: self.r3(a.grad),
            vmin: self.r(v.vmin),
            vmax: self.r(v.vmax),
            func: a.func as u64,
            eps: a.eps,
            eps_cell: a.eps_cell.map_or(Raw::EMPTY, |b| self.r(b)),
            relax: a.relax,
            out: self.r(a.out),
        };
        self.go::<e::VertexBounds>(v.n_vert, &args)?;
        if let Some(sh) = self.vert_shared.get(a.slot).cloned().flatten() {
            self.combine_bounds(&v, &sh)?;
        }
        self.go::<e::MlpLimiter>(self.nc, &args)?;
        // an own-cell loop: the halo of ψ from the owners
        self.x.exchange(&[a.out])
    }

    fn quadratic_setup(&mut self, cells: &[u32], ptr: &[u32], idx: &[u32]) -> Result<usize> {
        self.not_on_ranks("quadratic setup")?;
        ensure!(
            !cells.is_empty()
                && ptr.len() == cells.len() + 1
                && ptr.last().copied().unwrap_or(0) as usize == idx.len(),
            "flow device: empty or inconsistent quadratic stencil"
        );
        let s = [
            self.x.alloc_u32(cells)?,
            self.x.alloc_u32(ptr)?,
            self.x.alloc_u32(idx)?,
        ];
        self.quad.push(s);
        Ok(self.quad.len() - 1)
    }

    fn quadratic_gradient(
        &mut self,
        slot: usize,
        w: Buf3,
        dims: u32,
        u: Buf3,
        ub: Buf3,
        out: [Buf3; 3],
    ) -> Result<()> {
        self.not_on_ranks("quadratic gradient")?;
        let Some(&[cells, ptr, idx]) = self.quad.get(slot) else {
            anyhow::bail!("flow device: no quadratic stencil {slot}");
        };
        let mut ins = w.all().to_vec();
        ins.extend(u.all());
        ins.extend(ub.all());
        let outs: Vec<Buf> = out.iter().flat_map(|b| b.all()).collect();
        check(&outs, &ins)?;
        let args = e::QuadGradArgs {
            cells,
            ptr,
            idx,
            w: self.r3(w),
            n_cells: self.nc as u64,
            dims: dims as u64,
            u: self.r3(u),
            ub: self.r3(ub),
            out: self.rg(&out),
        };
        self.go::<e::QuadraticGradient>(cells.len as usize, &args)
    }

    fn keps_cells(&mut self, a: &KepsCellOps) -> Result<()> {
        let mut ins = vec![a.k, a.e];
        for g in &a.grad_u {
            ins.extend(g.all());
        }
        if let Some((x, y)) = a.add {
            ins.push(x);
            ins.push(y);
        }
        if let Some((x, y)) = a.wall {
            ins.push(x);
            ins.push(y);
        }
        let mut outs = vec![a.nu_t, a.c_mu, a.pk, a.dk, a.de, a.capped];
        if let Some(s) = a.sources {
            outs.extend(s);
        }
        check(&outs, &ins)?;
        let src = a.sources.map(|s| s.map(|b| self.r(b)));
        let none = Raw::EMPTY;
        let args = e::KepsCellArgs {
            grad_u: self.rg(&a.grad_u),
            k: self.r(a.k),
            e: self.r(a.e),
            nu: a.nu,
            nu_cell: a.nu_cell.map_or(Raw::EMPTY, |b| self.r(b)),
            c: a.c,
            o: a.o,
            add_k: a.add.map_or(none, |(x, _)| self.r(x)),
            add_e: a.add.map_or(none, |(_, y)| self.r(y)),
            wall_mask: a.wall.map_or(none, |(x, _)| self.r(x)),
            wall_pk: a.wall.map_or(none, |(_, y)| self.r(y)),
            nu_t: self.r(a.nu_t),
            c_mu: self.r(a.c_mu),
            pk: self.r(a.pk),
            su_k: src.map_or(none, |s| s[0]),
            sp_k: src.map_or(none, |s| s[1]),
            su_e: src.map_or(none, |s| s[2]),
            sp_e: src.map_or(none, |s| s[3]),
            dk: self.r(a.dk),
            de: self.r(a.de),
            capped: self.r(a.capped),
        };
        self.go::<e::KepsCells>(self.nc, &args)?;
        self.x.exchange(&outs)
    }

    fn zeta_f_cells(&mut self, a: &ZetaFCellOps) -> Result<()> {
        self.not_on_ranks("zeta f cells")?;
        let mut ins = vec![a.k, a.e, a.zeta, a.f];
        for g in &a.grad_u {
            ins.extend(g.all());
        }
        if let Some(x) = a.add {
            ins.extend(x);
        }
        if let Some((x, y)) = a.wall {
            ins.push(x);
            ins.push(y);
        }
        if let Some((gk, gz, g2, dkt)) = a.eb {
            ins.extend(gk.all());
            ins.extend(gz.all());
            ins.extend([g2, dkt]);
        }
        let mut outs = vec![a.nu_t, a.t, a.l2, a.pk, a.dk, a.de, a.dz, a.capped];
        if let Some(s) = a.sources {
            outs.extend(s);
        }
        check(&outs, &ins)?;
        let src = a.sources.map(|s| s.map(|b| self.r(b)));
        let add = a.add.map(|s| s.map(|b| self.r(b)));
        let none = Raw::EMPTY;
        let args = e::ZetaFCellArgs {
            grad_u: self.rg(&a.grad_u),
            k: self.r(a.k),
            e: self.r(a.e),
            zeta: self.r(a.zeta),
            f: self.r(a.f),
            nu: a.nu,
            nu_cell: a.nu_cell.map_or(Raw::EMPTY, |b| self.r(b)),
            c: a.c,
            o: a.o,
            add_k: add.map_or(none, |s| s[0]),
            add_e: add.map_or(none, |s| s[1]),
            add_z: add.map_or(none, |s| s[2]),
            add_f: add.map_or(none, |s| s[3]),
            wall_mask: a.wall.map_or(none, |(x, _)| self.r(x)),
            wall_pk: a.wall.map_or(none, |(_, y)| self.r(y)),
            nu_t: self.r(a.nu_t),
            t: self.r(a.t),
            l2: self.r(a.l2),
            pk: self.r(a.pk),
            su_k: src.map_or(none, |s| s[0]),
            sp_k: src.map_or(none, |s| s[1]),
            su_e: src.map_or(none, |s| s[2]),
            sp_e: src.map_or(none, |s| s[3]),
            su_z: src.map_or(none, |s| s[4]),
            sp_z: src.map_or(none, |s| s[5]),
            rhs_f: src.map_or(none, |s| s[6]),
            sp_f: src.map_or(none, |s| s[7]),
            dk: self.r(a.dk),
            de: self.r(a.de),
            dz: self.r(a.dz),
            capped: self.r(a.capped),
            grad_k: a.eb.map_or(Raw3::default(), |b| self.r3(b.0)),
            grad_z: a.eb.map_or(Raw3::default(), |b| self.r3(b.1)),
            g2: a.eb.map_or(none, |b| self.r(b.2)),
            dkt: a.eb.map_or(none, |b| self.r(b.3)),
            dist: self.r(a.dist),
        };
        self.go::<e::ZetaFCells>(self.nc, &args)
    }

    fn turb_faces(&mut self, a: &TurbFaceOps) -> Result<()> {
        let mut outs = vec![a.mu_eff, a.gamma_k, a.gamma_w];
        let mut ins = vec![a.nu_t, a.dk, a.dw, a.mu, a.wall];
        if let Some([dz, l2, gz, gf]) = a.zeta_f {
            ins.extend([dz, l2]);
            outs.extend([gz, gf]);
        }
        check(&outs, &ins)?;
        let none = Raw::EMPTY;
        let args = e::TurbFaceArgs {
            m: self.m,
            nu_t: self.r(a.nu_t),
            dk: self.r(a.dk),
            dw: self.r(a.dw),
            mu: self.r(a.mu),
            wall: self.r(a.wall),
            mol: a.mol,
            mu_eff: self.r(a.mu_eff),
            gamma_k: self.r(a.gamma_k),
            gamma_w: self.r(a.gamma_w),
            dz: a.zeta_f.map_or(none, |z| self.r(z[0])),
            l2: a.zeta_f.map_or(none, |z| self.r(z[1])),
            gamma_z: a.zeta_f.map_or(none, |z| self.r(z[2])),
            gamma_f: a.zeta_f.map_or(none, |z| self.r(z[3])),
        };
        self.go::<e::TurbFaces>(self.nf, &args)
    }

    fn scalar_turb_faces(&mut self, a: &ScalarTurbOps) -> Result<()> {
        let mut ins = vec![a.mu, a.mu_eff, a.gamma0, a.wall, a.fq, a.bc_a];
        ins.extend(a.prt_face);
        check(&[a.gamma, a.bc_b], &ins)?;
        let args = e::ScalarTurbArgs {
            m: self.m,
            mu: self.r(a.mu),
            mu_eff: self.r(a.mu_eff),
            gamma0: self.r(a.gamma0),
            wall: self.r(a.wall),
            fq: self.r(a.fq),
            bc_a: self.r(a.bc_a),
            prt_model: a.prt.0,
            prt: a.prt.1,
            prt_face: a.prt_face.map_or(Raw::EMPTY, |b| self.r(b)),
            gamma: self.r(a.gamma),
            bc_b: self.r(a.bc_b),
        };
        self.go::<e::ScalarTurbFaces>(self.nf, &args)
    }

    fn scalar_wall_faces(&mut self, a: &ScalarWallOps) -> Result<()> {
        let Some([faces, ..]) = self.wall else {
            anyhow::bail!("flow device: scalar_wall_faces before wall_setup");
        };
        let mut outs = vec![a.gamma, a.bc_b];
        outs.extend(a.t_plus);
        let mut ins = vec![a.y_plus, a.mu, a.gamma0, a.fq, a.bc_a];
        ins.extend(a.prt_face);
        check(&outs, &ins)?;
        let args = e::ScalarWallArgs {
            m: self.m,
            faces,
            y_plus: self.r(a.y_plus),
            mu: self.r(a.mu),
            gamma0: self.r(a.gamma0),
            fq: self.r(a.fq),
            bc_a: self.r(a.bc_a),
            law: a.law,
            prt: a.prt,
            prt_face: a.prt_face.map_or(Raw::EMPTY, |b| self.r(b)),
            y_floor: a.y_floor,
            gamma: self.r(a.gamma),
            bc_b: self.r(a.bc_b),
            t_plus: a.t_plus.map_or(Raw::EMPTY, |b| self.r(b)),
        };
        self.go::<e::ScalarWallFaces>(faces.len as usize, &args)
    }

    fn wall_faces(&mut self, a: &WallFaceOps) -> Result<()> {
        let Some([faces, _, _, _, sample]) = self.wall else {
            anyhow::bail!("flow device: wall_faces before wall_setup");
        };
        let mut ins = vec![a.y, a.ks, a.k, a.cs];
        if let Some(y) = a.y_sample {
            ins.push(y);
        }
        let sample = if a.y_sample.is_some() {
            sample
        } else {
            Raw::EMPTY
        };
        ins.extend(a.normal.all());
        ins.extend(a.u.all());
        ins.extend(a.ub.all());
        let mut outs = vec![
            a.y_plus,
            a.y_star,
            a.omega,
            a.blending,
            a.viscous_weight,
            a.mu_eff,
            a.k_b,
            a.w_b,
            a.u_tau,
            a.pk,
            a.prod_w,
        ];
        if let Some((z, fb)) = a.zeta_f {
            ins.push(z);
            outs.push(fb);
        }
        if let Some((gu, gp)) = &a.non_eq {
            for g in gu {
                ins.extend(g.all());
            }
            ins.extend(gp.all());
        }
        check(&outs, &ins)?;
        let args = e::WallFaceArgs {
            m: self.m,
            faces,
            normal: self.r3(a.normal),
            y: self.r(a.y),
            ks: self.r(a.ks),
            u: self.r3(a.u),
            ub: self.r3(a.ub),
            nu: a.nu,
            nu_cell: a.nu_cell.map_or(Raw::EMPTY, |b| self.r(b)),
            treatment: a.treatment,
            c: a.c,
            ke: a.ke,
            k: self.r(a.k),
            cs: self.r(a.cs),
            u_tau_old: self.r(a.u_tau),
            u_tau: self.r(a.u_tau),
            y_plus: self.r(a.y_plus),
            y_star: self.r(a.y_star),
            omega: self.r(a.omega),
            blending: self.r(a.blending),
            viscous_weight: self.r(a.viscous_weight),
            pk: self.r(a.pk),
            prod_w: self.r(a.prod_w),
            mu_eff: self.r(a.mu_eff),
            k_b: self.r(a.k_b),
            w_b: self.r(a.w_b),
            zeta: a.zeta_f.map_or(Raw::EMPTY, |(z, _)| self.r(z)),
            f_b: a.zeta_f.map_or(Raw::EMPTY, |(_, f)| self.r(f)),
            n_zeta: a.n_zeta,
            grad_u: a.non_eq.map_or(Default::default(), |(gu, _)| self.rg(&gu)),
            grad_p: a.non_eq.map_or(Default::default(), |(_, gp)| self.r3(gp)),
            sample,
            y_sample: a.y_sample.map_or(Raw::EMPTY, |b| self.r(b)),
        };
        self.go::<e::WallFaces>(faces.len as usize, &args)
    }

    fn floor(
        &mut self,
        x: Buf,
        lo: f64,
        hi: f64,
        rel_old: Option<(Buf, f64)>,
        work: Buf,
    ) -> Result<usize> {
        check(&[work], &[x])?;
        if let Some((old, _)) = rel_old {
            check(&[work], &[old])?;
            ensure!(old != x, "flow device: floor with old = x");
        }
        let args = e::FloorArgs {
            x: self.r(x),
            lo,
            hi,
            rel: rel_old.map_or(0.0, |r| r.1),
            old: rel_old.map_or(Raw::EMPTY, |r| self.r(r.0)),
            hit: self.r(work),
        };
        let n = self.r(x).len as usize;
        self.go::<e::Floor>(n, &args)?;
        Ok(self.sum_sq(work)?.round() as usize)
    }

    fn wall_cells(&mut self, a: &WallCellOps) -> Result<()> {
        let Some([_, cells, ptr, slots, _]) = self.wall else {
            anyhow::bail!("flow device: wall_cells before wall_setup");
        };
        check(
            &[a.fix_val, a.fix_mask, a.wall_pk, a.prod_mask],
            &[a.omega, a.weight, a.blending, a.pk, a.prod_w],
        )?;
        let args = e::WallCellArgs {
            cells,
            ptr,
            slots,
            weight: self.r(a.weight),
            omega: self.r(a.omega),
            blending: self.r(a.blending),
            pk: self.r(a.pk),
            prod_w: self.r(a.prod_w),
            wall_pk: self.r(a.wall_pk),
            prod_mask: self.r(a.prod_mask),
            fix_val: self.r(a.fix_val),
            fix_mask: self.r(a.fix_mask),
            phi: a.phi.map_or(Raw::EMPTY, |b| self.r(b)),
        };
        self.go::<e::WallCells>(cells.len as usize, &args)?;
        let mut outs = vec![a.fix_val, a.fix_mask, a.wall_pk, a.prod_mask];
        outs.extend(a.phi);
        self.x.exchange(&outs)
    }

    fn sync(&mut self) -> Result<()> {
        self.x.sync()
    }
}
