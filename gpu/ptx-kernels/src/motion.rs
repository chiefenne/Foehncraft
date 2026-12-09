//! The geometry of a moving mesh (engine stage EN0, L55) as the GPU
//! entries `motion_nodes`, `motion_faces` and `motion_cells`: one GPU
//! thread per node, face or cell. The bodies are those of
//! `foehncraft_kernels::motion` that the CPU threads run
//! (`crates/foehncraft-flow/src/motion_device.rs`); the host sides are
//! `crates/foehncraft-cuda/src/motion.rs` and
//! `crates/foehncraft-hip/src/motion.rs`. No reductions, no atomics: each
//! thread writes the outputs of its own index.

use crate::tid;
use foehncraft_kernels::motion::{
    CellArgs, FaceArgs, NodeArgs, cell_entry, face_entry, node_entry,
};

#[unsafe(no_mangle)]
pub unsafe extern "gpu-kernel" fn motion_nodes(a: NodeArgs) {
    let i = tid();
    if (i as u64) < a.n {
        // SAFETY: i < n; the host sized the positions for n nodes and the
        // weights for n nodes per body, and each thread writes node i only.
        unsafe { node_entry(i, &a) }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "gpu-kernel" fn motion_faces(a: FaceArgs) {
    let f = tid();
    if (f as u64) < a.n {
        // SAFETY: f < n; the host sized the outputs for n faces and the
        // topology addresses nodes inside the positions; each thread
        // writes face f only.
        unsafe { face_entry(f, &a) }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "gpu-kernel" fn motion_cells(a: CellArgs) {
    let c = tid();
    if (c as u64) < a.n {
        // SAFETY: c < n; the host sized the outputs for n cells and the
        // topology addresses faces and nodes inside their arrays; each
        // thread writes cell c only.
        unsafe { cell_entry(c, &a) }
    }
}
