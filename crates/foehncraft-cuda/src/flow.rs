//! NVIDIA GPU executor of the flow loop: the entries of
//! `foehncraft_kernels::entry` as the PTX entry points `flow_*`
//! (`gpu/ptx-kernels/src/flow.rs`), one thread per index, on buffers that
//! stay in GPU memory for the whole run. The argument block of an entry is
//! passed by value as a kernel parameter; it is the same `#[repr(C)]` struct
//! the CPU executor passes to the same body, so the two cannot disagree on
//! the arguments; every entry gives the CPU's bits (no fused multiply-adds
//! in the PTX, IEEE division). The reductions differ: fixed blocks and tree
//! here, exact sums on the CPU since MPI step W2, so whole runs agree to
//! rounding, not bitwise, until v1.1 (owner decision of 2026-11-23).
//!
//! The linear solves run on the GPU backend of `foehncraft-fv`
//! (`crate::fv::CudaBackend`) with device-to-device copies of the matrix,
//! right-hand side and solution. A full multigrid setup is built on the
//! host from a download of the matrix; a refresh of its values (D498 stage
//! B, `[solver] multigrid_refresh = "values"`) runs on the GPU by the
//! entries `mgr_*` of `foehncraft_kernels::amg_refresh` and fills the stored
//! hierarchy in place: the matrix stays on the device.

use crate::fv::{CudaBackend, Refill};
use anyhow::{Context as _, Result, ensure};
use cudarc::driver::{
    CudaContext, CudaFunction, CudaSlice, CudaStream, DevicePtr, DeviceRepr, LaunchConfig,
    PushKernelArg,
};
use cudarc::nvrtc::Ptx;
use foehncraft_flow::device::kernel::{Exec, KernelFlow};
use foehncraft_flow::device::{Buf, FlowDevice, Setup};
use foehncraft_fv::amg::device::{FineSlots, MgDevice};
use foehncraft_fv::amg::{AmgSettings, Plan, ReductionSettings, Seed, refresh};
use foehncraft_fv::backend::{Backend, V};
use foehncraft_fv::solver::{self as linear, Preconditioner};
use foehncraft_kernels::entry::{self as e, Entry, Mesh, Raw};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

/// Threads per block.
const THREADS: u32 = 256;

/// An argument block as a kernel parameter (passed by value, like a struct
/// argument of a CUDA C kernel).
#[repr(transparent)]
struct Arg<A>(A);
// SAFETY: the argument blocks are #[repr(C)] structs of integers and
// floating-point numbers; the PTX entries take them by value with the same
// layout (one definition in foehncraft-kernels).
unsafe impl<A: Copy> DeviceRepr for Arg<A> {}

fn cfg(n: usize) -> LaunchConfig {
    LaunchConfig {
        grid_dim: ((n as u32).div_ceil(THREADS).max(1), 1, 1),
        block_dim: (THREADS, 1, 1),
        shared_mem_bytes: 0,
    }
}

/// The GPU executor.
pub struct CudaExec {
    ctx: Arc<CudaContext>,
    stream: Arc<CudaStream>,
    f: HashMap<&'static str, CudaFunction>,
    bufs: Vec<CudaSlice<f64>>,
    /// Address and length of each buffer (allocations hold at least one
    /// entry; the length is the requested one).
    raws: Vec<Raw<f64>>,
    statics: Vec<CudaSlice<u32>>,
    /// The matrix layout for the Jacobi diagonal of a device matrix.
    layout: Mesh,
    be: CudaBackend,
    /// The multigrid refresh on the device (D498 stage B).
    mg: Refresh,
}

/// Device arrays of the multigrid refresh.
#[derive(Default)]
struct Store {
    f64s: Vec<CudaSlice<f64>>,
    u32s: Vec<CudaSlice<u32>>,
}

/// The arrays of the refresh plan of one hierarchy slot.
struct SlotPlan {
    /// The plan they were made from ([`Plan::id`]) and whether from the
    /// symmetric part of the matrix.
    id: u64,
    symmetric: bool,
    dp: foehncraft_fv::amg::device::DevicePlan,
    /// Sliced-ELL slot maps of A, P and R of every level.
    maps: Vec<[Raw<u32>; 3]>,
    store: Store,
}

/// The multigrid refresh of an executor: the entries, the arrays of the
/// plan of each slot, the plan whose hierarchy each slot of the backend
/// holds, the slots of the fine matrix in the assembly.
#[derive(Default)]
struct Refresh {
    f: HashMap<&'static str, CudaFunction>,
    /// Where new arrays go.
    new: Store,
    slots: HashMap<usize, SlotPlan>,
    installed: HashMap<usize, u64>,
    fine: [Option<Arc<FineSlots>>; 2],
    /// Refreshes made on the device.
    done: usize,
    /// Refresh on the host instead (`FOEHNCRAFT_MULTIGRID_REFRESH_ON_HOST`
    /// set: the check that both give the same bits,
    /// tools/check/gpu_multigrid_refresh.py).
    on_host: bool,
    /// Full setups in stages, the values on the device (D498 stage C);
    /// off with `FOEHNCRAFT_MULTIGRID_SETUP_ON_HOST` (the full setup of
    /// stage B on the host, for before/after checks).
    staged: bool,
}

/// The kind of a multigrid setup.
#[derive(Clone, Copy)]
enum Which<'a> {
    Aggregation(&'a AmgSettings, bool),
    Reduction(&'a ReductionSettings),
}

impl CudaExec {
    /// An executor on GPU `ordinal` with the PTX module at `ptx`.
    pub fn new(s: &Setup, ordinal: usize, ptx: &Path) -> Result<Self> {
        crate::driver()?;
        ensure!(
            ptx.exists(),
            "PTX module `{}` not found; build it with python3 gpu/ptx-kernels/build.py",
            ptx.display()
        );
        let be = CudaBackend::new(s.disc, ordinal, ptx)?;
        let ctx =
            CudaContext::new(ordinal).context("CUDA device (is the NVIDIA driver installed?)")?;
        let module = ctx
            .load_module(Ptx::from_src(std::fs::read_to_string(ptx)?))
            .context("loading the PTX module")?;
        let mut f = HashMap::new();
        for name in e::NAMES {
            let entry = format!("flow_{name}");
            f.insert(
                name,
                module.load_function(&entry).with_context(|| {
                    format!(
                        "entry point {entry} (rebuild the PTX module with python3 gpu/ptx-kernels/build.py)"
                    )
                })?,
            );
        }
        let mut mg = Refresh {
            on_host: std::env::var_os("FOEHNCRAFT_MULTIGRID_REFRESH_ON_HOST").is_some(),
            staged: std::env::var_os("FOEHNCRAFT_MULTIGRID_SETUP_ON_HOST").is_none(),
            ..Refresh::default()
        };
        let fills = ["sell_fill_f32", "sell_fill_f64"];
        for name in foehncraft_kernels::amg_refresh::NAMES
            .into_iter()
            .chain(fills)
        {
            let entry = format!("mgr_{name}");
            mg.f.insert(
                name,
                module.load_function(&entry).with_context(|| {
                    format!(
                        "entry point {entry} (rebuild the PTX module with python3 gpu/ptx-kernels/build.py)"
                    )
                })?,
            );
        }
        let stream = be.stream().clone();
        let mut x = Self {
            ctx,
            stream,
            f,
            bufs: Vec::new(),
            raws: Vec::new(),
            statics: Vec::new(),
            layout: Mesh::default(),
            be,
            mg,
        };
        x.layout.n_cells = s.disc.n_cells as u64;
        x.layout.chunk = s.disc.sell.chunk as u64;
        x.layout.slice_ptr = x.alloc_u32(&s.disc.sell.slice_ptr)?;
        Ok(x)
    }

    fn ptr<T>(&self, s: &CudaSlice<T>) -> u64 {
        s.device_ptr(&self.stream).0
    }

    /// Two buffers at once, the second mutable (distinct).
    fn pair(&mut self, a: Buf, b: Buf) -> (&CudaSlice<f64>, &mut CudaSlice<f64>) {
        let (i, j) = (a.index(), b.index());
        assert_ne!(i, j);
        if i < j {
            let (l, r) = self.bufs.split_at_mut(j);
            (&l[i], &mut r[0])
        } else {
            let (l, r) = self.bufs.split_at_mut(i);
            (&r[0], &mut l[j])
        }
    }

    /// Copies a flow buffer into a vector of the linear solvers.
    fn copy_to_solver(&mut self, b: Buf, v: V) -> Result<()> {
        let s = self.stream.clone();
        let src = &self.bufs[b.index()];
        let n = self.raws[b.index()].len as usize;
        let dst = self.be.vector_mut(v);
        ensure!(
            dst.len() == n,
            "solver vector {v:?}: {} entries, buffer {n}",
            dst.len()
        );
        s.memcpy_dtod(&src.slice(..n), dst)?;
        Ok(())
    }

    /// Puts the matrix `val` into the linear solvers, with its Jacobi
    /// diagonal computed on the device (as the CPU backend does on the
    /// host, `1 / val[slot 0]`).
    fn set_matrix(&mut self, val: Buf) -> Result<()> {
        let s = self.stream.clone();
        let n = self.raws[val.index()].len as usize;
        {
            let src = &self.bufs[val.index()];
            let dst = self.be.matrix_mut();
            ensure!(dst.len() == n, "matrix of {n} values, solver {}", dst.len());
            s.memcpy_dtod(&src.slice(..n), dst)?;
        }
        let dinv = self.be.vector(V::Dinv);
        let a = e::UnaryArgs {
            m: self.layout,
            s: 0.0,
            x: self.raws[val.index()],
            out: Raw::new(self.ptr(dinv), dinv.len()),
        };
        let nc = self.layout.n_cells as usize;
        self.launch::<e::DiagonalInverse>(nc, &a)
    }
}

impl CudaExec {
    /// The slots of the fine matrix in the assembly (`symmetric`: of its
    /// symmetric part), made once.
    fn fine_slots(&mut self, symmetric: bool) -> Result<Arc<FineSlots>> {
        let i = symmetric as usize;
        if self.mg.fine[i].is_none() {
            let d = self
                .be
                .discretisation()
                .context("backend without host discretisation")?;
            self.mg.fine[i] = Some(Arc::new(FineSlots::new(d, symmetric)?));
        }
        Ok(self.mg.fine[i].clone().expect("made above"))
    }

    /// The refresh of the active slot's hierarchy on the device from the
    /// matrix `val` (D498 stage B); false when the host must set it up (no
    /// plan, a plan of another matrix or kind, or a full setup due).
    fn refresh_on_device(&mut self, val: Buf, w: Which, plan: &mut Option<Plan>) -> Result<bool> {
        let Some(p) = plan.as_mut().filter(|_| !self.mg.on_host) else {
            return Ok(false);
        };
        let symmetric = matches!(w, Which::Aggregation(_, true));
        let fine = self.fine_slots(symmetric)?;
        let fits = match w {
            Which::Aggregation(s, _) => p.fits_aggregation(&fine, s),
            Which::Reduction(s) => p.fits_reduction(&fine, s),
        };
        if !fits {
            return Ok(false);
        }
        let slot = self.be.active_slot();
        let current = self
            .mg
            .slots
            .get(&slot)
            .is_some_and(|sp| sp.id == p.id() && sp.symmetric == symmetric);
        if !current {
            // the arrays of the last plan of this slot go first
            self.mg.slots.remove(&slot);
            self.mg.new = Store::default();
            let dp = p.upload(self, &fine)?;
            let mut maps = Vec::new();
            for m in p.sell_maps() {
                maps.push([
                    self.mg_u32(&m[0])?,
                    self.mg_u32(&m[1])?,
                    self.mg_u32(&m[2])?,
                ]);
            }
            let store = std::mem::take(&mut self.mg.new);
            self.mg.slots.insert(
                slot,
                SlotPlan {
                    id: p.id(),
                    symmetric,
                    dp,
                    maps,
                    store,
                },
            );
        }
        // the plan's arrays stay in the slot's store while the refresh
        // reads them (the store is where mg_read finds them)
        let sp = &self.mg.slots[&slot];
        let (mut dp, mut maps) = (sp.dp.clone(), sp.maps.clone());
        let src = self.raws[val.index()];
        self.mg.new = Store::default();
        let Some((out, rebuilt)) = p.refresh_or_rebuild(self, &mut dp, src)? else {
            // (the arrays of a partial rebuild that failed; the full setup
            // that follows replaces the plan)
            self.mg.new = Store::default();
            return Ok(false);
        };
        if rebuilt {
            // the levels from the drifted one on are new (D498 stage C)
            let from = p.partials().last().map_or(0, |x| x.0);
            maps.truncate(from);
            for m in p.sell_maps_from(from) {
                maps.push([
                    self.mg_u32(&m[0])?,
                    self.mg_u32(&m[1])?,
                    self.mg_u32(&m[2])?,
                ]);
            }
            let extra = std::mem::take(&mut self.mg.new);
            let sp = self.mg.slots.get_mut(&slot).context("multigrid slot")?;
            sp.store.f64s.extend(extra.f64s);
            sp.store.u32s.extend(extra.u32s);
            sp.id = p.id();
            sp.dp = dp;
            sp.maps = maps.clone();
        }
        // the matrix of the solvers, as the host path sets it
        self.set_matrix(val)?;
        let levels: Vec<Refill> = out
            .levels
            .iter()
            .zip(&maps)
            .map(|(l, m)| Refill {
                vals: [l.a, l.p, l.r],
                maps: *m,
                dinv: l.dinv,
                steps: l.steps.clone(),
            })
            .collect();
        let held = self.mg.installed.get(&slot) == Some(&p.id());
        if !(held && self.be.amg_refill(&levels, &out.coarse_inv)?) {
            // the backend holds no hierarchy of this plan (after a restart):
            // once through the host
            let h = p.download(self, out)?;
            self.be.amg_load(&h)?;
            self.mg.installed.insert(slot, p.id());
        }
        self.mg.done += 1;
        Ok(true)
    }

    /// A full setup in stages (D498 stage C, [`Plan::staged_on`]): the
    /// structure on the host from the downloaded matrix, the values by the
    /// refresh entries on the device; the plan's arrays stay for the
    /// refreshes. With the refresh on the host, the same on the host
    /// ([`refresh::staged`], the same bits).
    fn staged_setup(
        &mut self,
        val: Buf,
        seed: Seed,
        symmetric: bool,
        plan: &mut Option<Plan>,
    ) -> Result<()> {
        let host = self.download(val)?;
        self.be.set_matrix(&host)?;
        let a = host_csr(&self.be, &host)?;
        let a = if symmetric { a.symmetric_part() } else { a };
        if self.mg.on_host {
            let (h, _) = refresh::staged(a, &seed, plan)?;
            self.be.amg_load(&h)?;
            self.hold(plan);
            return Ok(());
        }
        let slot = self.be.active_slot();
        self.mg.slots.remove(&slot);
        self.mg.new = Store::default();
        let fine = self.fine_slots(symmetric)?;
        let (p, dp, out) = Plan::staged_on(self, a, &seed, &fine, plan.as_ref())?;
        let mut maps = Vec::new();
        for m in p.sell_maps() {
            maps.push([
                self.mg_u32(&m[0])?,
                self.mg_u32(&m[1])?,
                self.mg_u32(&m[2])?,
            ]);
        }
        let store = std::mem::take(&mut self.mg.new);
        self.mg.slots.insert(
            slot,
            SlotPlan {
                id: p.id(),
                symmetric,
                dp,
                maps,
                store,
            },
        );
        let h = p.download(self, out)?;
        self.be.amg_load(&h)?;
        self.mg.installed.insert(slot, p.id());
        *plan = Some(p);
        Ok(())
    }

    /// After a setup on the host: the backend's hierarchy of the active
    /// slot is one of `plan`'s.
    fn hold(&mut self, plan: &Option<Plan>) {
        let slot = self.be.active_slot();
        match plan {
            Some(p) => self.mg.installed.insert(slot, p.id()),
            None => self.mg.installed.remove(&slot),
        };
    }

    /// The device array that holds `r`, and the offset of `r` in it.
    fn holder(&self, r: Raw<f64>) -> Option<(&CudaSlice<f64>, usize)> {
        let stores = std::iter::once(&self.mg.new).chain(self.mg.slots.values().map(|s| &s.store));
        for st in stores {
            for b in &st.f64s {
                let lo = self.ptr(b);
                if r.ptr >= lo && r.ptr + 8 * r.len <= lo + 8 * b.len() as u64 {
                    return Some((b, ((r.ptr - lo) / 8) as usize));
                }
            }
        }
        None
    }
}

impl MgDevice for CudaExec {
    fn mg_launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<()> {
        let f = self
            .mg
            .f
            .get(K::NAME)
            .with_context(|| format!("no entry point mgr_{}", K::NAME))?;
        let n64 = n as u64;
        let arg = Arg(*a);
        let mut l = self.stream.launch_builder(f);
        l.arg(&n64).arg(&arg);
        // SAFETY: mgr_<NAME> takes (u64, K::Args); the refresh driver builds
        // the argument block from arrays of this executor sized for n.
        unsafe { l.launch(cfg(n)) }?;
        Ok(())
    }

    fn mg_zeros(&mut self, n: usize) -> Result<Raw<f64>> {
        let b = self.stream.alloc_zeros::<f64>(n.max(1))?;
        let r = Raw::new(self.ptr(&b), n);
        self.mg.new.f64s.push(b);
        Ok(r)
    }

    fn mg_f64(&mut self, v: &[f64]) -> Result<Raw<f64>> {
        let r = self.mg_zeros(v.len())?;
        if !v.is_empty() {
            let s = self.stream.clone();
            let b = self.mg.new.f64s.last_mut().expect("allocated above");
            s.memcpy_htod(v, b)?;
        }
        Ok(r)
    }

    fn mg_u32(&mut self, v: &[u32]) -> Result<Raw<u32>> {
        if v.is_empty() {
            return Ok(Raw::EMPTY);
        }
        let b = self.stream.clone_htod(v)?;
        let r = Raw::new(self.ptr(&b), v.len());
        self.mg.new.u32s.push(b);
        Ok(r)
    }

    fn mg_read(&mut self, r: Raw<f64>) -> Result<Vec<f64>> {
        if r.len == 0 {
            return Ok(Vec::new());
        }
        let (b, at) = self
            .holder(r)
            .context("multigrid refresh: not an array of this executor")?;
        Ok(self.stream.clone_dtoh(&b.slice(at..at + r.len as usize))?)
    }

    fn mg_write(&mut self, r: Raw<f64>, v: &[f64]) -> Result<()> {
        ensure!(
            v.len() == r.len as usize,
            "multigrid refresh: write of {} values into {}",
            v.len(),
            r.len
        );
        if v.is_empty() {
            return Ok(());
        }
        let s = self.stream.clone();
        let stores = std::iter::once(&mut self.mg.new)
            .chain(self.mg.slots.values_mut().map(|sp| &mut sp.store));
        for st in stores {
            for b in &mut st.f64s {
                let lo = b.device_ptr(&s).0;
                if r.ptr >= lo && r.ptr + 8 * r.len <= lo + 8 * b.len() as u64 {
                    let at = ((r.ptr - lo) / 8) as usize;
                    s.memcpy_htod(v, &mut b.slice_mut(at..at + v.len()))?;
                    return Ok(());
                }
            }
        }
        anyhow::bail!("multigrid refresh: not an array of this executor")
    }
}

impl Exec for CudaExec {
    fn name(&self) -> String {
        "cuda".into()
    }

    fn device(&self) -> String {
        let name = self.ctx.name().unwrap_or_else(|_| "NVIDIA GPU".into());
        let (ma, mi) = self.ctx.compute_capability().unwrap_or((0, 0));
        format!("{name} (sm_{ma}{mi})")
    }

    fn alloc(&mut self, n: usize) -> Result<Buf> {
        let b = self.stream.alloc_zeros::<f64>(n.max(1))?;
        let r = Raw::new(self.ptr(&b), n);
        self.bufs.push(b);
        self.raws.push(r);
        Ok(Buf::new(self.bufs.len() - 1))
    }

    fn alloc_u32(&mut self, v: &[u32]) -> Result<Raw<u32>> {
        if v.is_empty() {
            return Ok(Raw::EMPTY);
        }
        let b = self.stream.clone_htod(v)?;
        let r = Raw::new(self.ptr(&b), v.len());
        self.statics.push(b);
        Ok(r)
    }

    fn raw(&self, b: Buf) -> Raw<f64> {
        self.raws[b.index()]
    }

    fn upload(&mut self, b: Buf, v: &[f64]) -> Result<()> {
        ensure!(
            self.raws[b.index()].len as usize == v.len(),
            "upload of {} values into {}",
            v.len(),
            self.raws[b.index()].len
        );
        if !v.is_empty() {
            let s = self.stream.clone();
            s.memcpy_htod(v, &mut self.bufs[b.index()])?;
        }
        Ok(())
    }

    fn download(&mut self, b: Buf) -> Result<Vec<f64>> {
        let n = self.raws[b.index()].len as usize;
        if n == 0 {
            return Ok(Vec::new());
        }
        Ok(self.stream.clone_dtoh(&self.bufs[b.index()].slice(..n))?)
    }

    fn copy(&mut self, src: Buf, dst: Buf) -> Result<()> {
        let n = self.raws[src.index()].len;
        ensure!(
            n == self.raws[dst.index()].len,
            "copy between buffers of different lengths"
        );
        let s = self.stream.clone();
        let (a, b) = self.pair(src, dst);
        s.memcpy_dtod(a, b)?;
        Ok(())
    }

    fn value(&mut self, b: Buf, i: usize) -> Result<f64> {
        ensure!(
            i < self.raws[b.index()].len as usize,
            "value: index {i} out of range"
        );
        Ok(self
            .stream
            .clone_dtoh(&self.bufs[b.index()].slice(i..i + 1))?[0])
    }

    fn launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<()> {
        let f = self
            .f
            .get(K::NAME)
            .with_context(|| format!("no entry point flow_{}", K::NAME))?;
        let n64 = n as u64;
        let arg = Arg(*a);
        let mut l = self.stream.launch_builder(f);
        l.arg(&n64).arg(&arg);
        // SAFETY: flow_<NAME> takes (u64, K::Args); the argument block holds
        // device buffers of this executor that live as long as it does.
        unsafe { l.launch(cfg(n)) }?;
        Ok(())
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
        self.set_matrix(val)?;
        self.copy_to_solver(rhs, V::Rhs)?;
        self.copy_to_solver(x, V::Phi)?;
        let be: &mut dyn Backend = &mut self.be;
        be.residual(V::Phi, V::Rhs, V::R)?;
        let r0 = be.dot(V::R, V::R)?.sqrt();
        let it = if r0 == 0.0 {
            0
        } else if cg {
            linear::cg(be, pc, max_iter, tol, r0)?.0
        } else {
            linear::bicgstab(be, pc, max_iter, tol, r0)?
        };
        let s = self.stream.clone();
        let n = self.raws[x.index()].len as usize;
        let src = self.be.vector(V::Phi);
        s.memcpy_dtod(src, &mut self.bufs[x.index()].slice_mut(..n))?;
        Ok((it, r0))
    }

    fn amg_setup(
        &mut self,
        val: Buf,
        s: &AmgSettings,
        symmetric_part: bool,
        plan: Option<&mut Option<foehncraft_fv::amg::Plan>>,
    ) -> Result<()> {
        let Some(plan) = plan else {
            let host = self.download(val)?;
            self.be.set_matrix(&host)?;
            // the CSR from the values just downloaded (no second download)
            let a = host_csr(&self.be, &host)?;
            return linear::setup_amg_using(&mut self.be, s, symmetric_part, Some(a), None, None)
                .map(|_| ());
        };
        if self.refresh_on_device(val, Which::Aggregation(s, symmetric_part), plan)? {
            return Ok(());
        }
        if self.mg.staged {
            let seed = Seed::AggregationStaged(s.clone());
            return self.staged_setup(val, seed, symmetric_part, plan);
        }
        let host = self.download(val)?;
        self.be.set_matrix(&host)?;
        let a = host_csr(&self.be, &host)?;
        linear::setup_amg_using(
            &mut self.be,
            s,
            symmetric_part,
            Some(a),
            None,
            Some(&mut *plan),
        )?;
        self.hold(plan);
        Ok(())
    }

    fn amg_slot(&mut self, slot: usize) -> Result<()> {
        self.be.amg_slot(slot)
    }

    fn reduction_setup(
        &mut self,
        val: Buf,
        s: &ReductionSettings,
        plan: Option<&mut Option<foehncraft_fv::amg::Plan>>,
    ) -> Result<()> {
        let Some(plan) = plan else {
            let host = self.download(val)?;
            self.be.set_matrix(&host)?;
            let a = host_csr(&self.be, &host)?;
            return linear::setup_reduction_using(&mut self.be, s, Some(a), None, None).map(|_| ());
        };
        if self.refresh_on_device(val, Which::Reduction(s), plan)? {
            return Ok(());
        }
        if self.mg.staged {
            return self.staged_setup(val, Seed::ReductionStaged(s.clone()), false, plan);
        }
        let host = self.download(val)?;
        self.be.set_matrix(&host)?;
        let a = host_csr(&self.be, &host)?;
        linear::setup_reduction_using(&mut self.be, s, Some(a), None, Some(&mut *plan))?;
        self.hold(plan);
        Ok(())
    }

    fn multigrid_device_refreshes(&self) -> usize {
        self.mg.done
    }

    fn cycles(&mut self, val: Buf, rhs: Buf, x: Buf, cycles: usize) -> Result<()> {
        if cycles > 1 {
            // the residual between two cycles takes the matrix of the backend
            self.set_matrix(val)?;
        }
        self.copy_to_solver(rhs, V::Rhs)?;
        let be: &mut dyn Backend = &mut self.be;
        linear::cycles(be, cycles)?;
        let s = self.stream.clone();
        let n = self.raws[x.index()].len as usize;
        let src = self.be.vector(V::Phi);
        s.memcpy_dtod(src, &mut self.bufs[x.index()].slice_mut(..n))?;
        Ok(())
    }

    fn sync(&mut self) -> Result<()> {
        Ok(self.stream.synchronize()?)
    }
}

/// A flow device on GPU 0 (registered as `cuda` by [`crate::register`]).
pub fn create(s: &Setup, ptx: &Path) -> Result<Box<dyn FlowDevice>> {
    Ok(Box::new(KernelFlow::new(CudaExec::new(s, 0, ptx)?, s)?))
}

/// The matrix of the backend as CSR from its values `val` on the host
/// (what `Backend::amg_matrix` returns, without downloading them again).
fn host_csr(be: &dyn Backend, val: &[f64]) -> Result<foehncraft_fv::amg::Csr> {
    be.discretisation()
        .map(|d| d.matrix_csr(val))
        .context("backend without host discretisation")
}
