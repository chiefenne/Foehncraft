//! Loops over cells and faces on the host between two kernels (the
//! temperature-dependent properties of the energy equation, the interfaces
//! of a conjugate case): on the threads of the run, with the values of the
//! loop in order whatever their number.

use crate::device::FlowDevice;
use rayon::prelude::*;

/// Indices per task; a loop of fewer than two tasks stays on its thread.
const GRAIN: usize = 2048;

/// `(0..n).map(f)` as an array.
pub(crate) fn map<T: Send>(
    dev: &dyn FlowDevice,
    n: usize,
    f: impl Fn(usize) -> T + Sync,
) -> Vec<T> {
    if n < 2 * GRAIN {
        return (0..n).map(f).collect();
    }
    let mut out = Vec::new();
    dev.on_host(&mut || out = (0..n).into_par_iter().with_min_len(GRAIN).map(&f).collect());
    out
}
