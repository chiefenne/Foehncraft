//! The single-source GPU route: the kernel bodies of `foehncraft-kernels`
//! wrapped as PTX entry points, one GPU thread per output. The `g1_*`
//! entries are the kernels of gate G1 (stage 0); the `fv_*` and `blas_*`
//! entries in [`fv`] are the scalar operators of stage 2, the `amg_*`
//! entries in [`amg`] the multigrid V-cycle of stage 3; `radiation_transport`
//! in [`radiation`] moves the energy bundles of the radiation (step 29);
//! `steam_state` in [`steam`] evaluates water and steam states (SF7a).
//! `chemistry_react` in [`chemistry`] integrates the chemistry of the cells
//! (SF2b). `motion_nodes`, `motion_faces` and `motion_cells` in [`motion`]
//! move an epoch mesh of a motion bundle and compute its geometry (EN0).
//! The `sph_*` entries in [`sph`] step the particle solver (step 40).
//!
//! The wrappers only compute the thread index, build slices from the raw
//! device pointers and their sizes, and call the body that the CPU backends
//! also call. Argument lists are identical to the hand-written CUDA C
//! reference (`crates/foehncraft-cuda/kernels/g1_reference.cu`).
//!
//! The same wrappers build for AMD GPUs (`amdgcn-amd-amdhsa`, L16): the
//! `gpu-kernel` ABI is `ptx_kernel` on NVIDIA and `amdgpu_kernel` on AMD;
//! only [`tid`] and the panic handler differ by target.
//!
//! Needs the nightly toolchain: the `gpu-kernel` ABI and the NVPTX and
//! AMDGPU intrinsics are not stable yet. This is the open point of D11 that
//! gate G1 measures.
#![no_std]
#![feature(abi_gpu_kernel)]
#![cfg_attr(target_arch = "nvptx64", feature(stdarch_nvptx))]
#![cfg_attr(target_arch = "amdgpu", feature(core_intrinsics, gpu_intrinsics, stdarch_amdgpu))]
#![allow(clippy::missing_safety_doc, clippy::too_many_arguments)]
// The argument structs are `#[repr(C)]` and passed by value in the kernel
// argument segment, as the hosts pack them (PTX unchanged by the switch from
// `ptx-kernel` to `gpu-kernel`, checked byte for byte).
#![allow(improper_gpu_kernel_arg)]

mod amg;
mod chemistry;
mod flow;
mod fv;
mod motion;
mod particle;
mod radiation;
mod sph;
mod steam;

use foehncraft_kernels::{face, spmv};
#[cfg(target_arch = "nvptx64")]
use core::arch::nvptx::{_block_dim_x, _block_idx_x, _thread_idx_x};
use core::slice::{from_raw_parts as sl, from_raw_parts_mut as sl_mut};

#[cfg(target_arch = "nvptx64")]
#[panic_handler]
fn panic(_: &core::panic::PanicInfo) -> ! {
    // SAFETY: ends the kernel with an error the host sees on synchronisation.
    unsafe { core::arch::nvptx::trap() }
}

#[cfg(target_arch = "amdgpu")]
#[panic_handler]
fn panic(_: &core::panic::PanicInfo) -> ! {
    // `llvm.trap` (s_trap): the HIP runtime reports the fault to the host.
    core::intrinsics::abort_immediate()
}

#[cfg(target_arch = "nvptx64")]
#[inline(always)]
pub(crate) fn tid() -> usize {
    // SAFETY: special registers, always readable.
    unsafe { (_block_idx_x() * _block_dim_x() + _thread_idx_x()) as usize }
}

#[cfg(target_arch = "amdgpu")]
use core::arch::amdgpu::{workgroup_id_x, workitem_id_x};

/// The global thread index on AMD GPUs: work-group id times work-group size
/// plus the work-item id. The work-group size is the `workgroup_size_x`
/// field (bytes 4-5) of the HSA kernel dispatch packet, the same value the
/// host passed as the block size to `hipModuleLaunchKernel`.
#[cfg(target_arch = "amdgpu")]
#[inline(always)]
pub(crate) fn tid() -> usize {
    let packet = core::intrinsics::gpu::amdgpu_dispatch_ptr().cast::<u16>();
    // SAFETY: the dispatch packet is valid for the whole kernel and its
    // third u16 is workgroup_size_x (hsa_kernel_dispatch_packet_t).
    let size = u32::from(unsafe { *packet.add(2) });
    (workgroup_id_x() * size + workitem_id_x()) as usize
}

#[unsafe(no_mangle)]
pub unsafe extern "gpu-kernel" fn g1_face_flux(
    n_faces: u32,
    n_cells: u32,
    owner: *const u32,
    neighbour: *const u32,
    phi: *const f64,
    gamma: *const f64,
    mass_flux: *const f64,
    flux: *mut f64,
) {
    let f = tid();
    let nf = n_faces as usize;
    if f >= nf {
        return;
    }
    // SAFETY: the host passes device arrays of the given sizes and a mesh
    // validated on the host.
    unsafe {
        let v = face::face_flux(
            f,
            sl(owner, nf),
            sl(neighbour, nf),
            sl(phi, n_cells as usize),
            sl(gamma, nf),
            sl(mass_flux, nf),
        );
        *flux.add(f) = v;
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "gpu-kernel" fn g1_cell_gather(
    n_cells: u32,
    n_entries: u32,
    n_faces: u32,
    cell_ptr: *const u32,
    cell_faces: *const u32,
    flux: *const f64,
    out: *mut f64,
) {
    let c = tid();
    let nc = n_cells as usize;
    if c >= nc {
        return;
    }
    // SAFETY: as above.
    unsafe {
        let v = face::cell_net_flux(
            c,
            sl(cell_ptr, nc + 1),
            sl(cell_faces, n_entries as usize),
            sl(flux, n_faces as usize),
        );
        *out.add(c) = v;
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "gpu-kernel" fn g1_spmv_csr(
    n: u32,
    nnz: u32,
    row_ptr: *const u32,
    col: *const u32,
    val: *const f64,
    x: *const f64,
    y: *mut f64,
) {
    let r = tid();
    let n = n as usize;
    if r >= n {
        return;
    }
    // SAFETY: as above.
    unsafe {
        let nz = nnz as usize;
        let v = spmv::csr_row(r, sl(row_ptr, n + 1), sl(col, nz), sl(val, nz), sl(x, n));
        *y.add(r) = v;
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "gpu-kernel" fn g1_spmv_sell(
    n: u32,
    chunk: u32,
    n_slices: u32,
    stored: u32,
    slice_ptr: *const u32,
    slice_len: *const u32,
    col: *const u32,
    val: *const f64,
    x: *const f64,
    y_sorted: *mut f64,
) {
    let r = tid();
    let n = n as usize;
    if r >= n {
        return;
    }
    // SAFETY: as above.
    unsafe {
        let (ns, st) = (n_slices as usize, stored as usize);
        let v = spmv::sell_row(
            r,
            chunk as usize,
            sl(slice_ptr, ns),
            sl(slice_len, ns),
            sl(col, st),
            sl(val, st),
            sl(x, n),
        );
        sl_mut(y_sorted, n)[r] = v;
    }
}
