//! The launch entries of the particle solver on the CPU threads: the tests
//! of the GPU kernels where there is no GPU. The CPU solver of
//! [`crate::solve`] is faster.
// D202: a named unsafe module (tools/check/unsafe_modules.py);
// every unsafe block has a `// SAFETY:` comment.
#![allow(unsafe_code)]

use super::{Buf, Exec};
use foehncraft_kernels::entry::Entry;
use foehncraft_kernels::sph_step::{bytes, bytes_mut};
use rayon::prelude::*;

/// Arrays in the memory of the host, reached only through their addresses
/// (the entries write through the addresses of their argument blocks).
#[derive(Default)]
pub struct CpuExec {
    /// Address and number of words.
    bufs: Vec<(*mut f64, usize)>,
}

impl Drop for CpuExec {
    fn drop(&mut self) {
        for &(ptr, n) in &self.bufs {
            // SAFETY: ptr and n come from Box::into_raw of a boxed slice.
            drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, n)) });
        }
    }
}

impl Exec for CpuExec {
    fn device(&self) -> String {
        "CPU threads, GPU kernels".into()
    }

    fn alloc(&mut self, bytes: usize) -> Result<Buf, String> {
        // words of 64 bits, so that every type of the entries is aligned
        let v = vec![0.0_f64; bytes.div_ceil(8).max(1)].into_boxed_slice();
        let n = v.len();
        let ptr = Box::into_raw(v).cast::<f64>();
        self.bufs.push((ptr, n));
        Ok(Buf {
            index: self.bufs.len() - 1,
            address: ptr as u64,
        })
    }

    fn free(&mut self, b: Buf) -> Result<(), String> {
        let new = Box::into_raw(vec![0.0_f64; 1].into_boxed_slice()).cast::<f64>();
        let (ptr, n) = std::mem::replace(&mut self.bufs[b.index], (new, 1));
        // SAFETY: ptr and n come from Box::into_raw of a boxed slice, and
        // the list of the arrays holds them no more.
        drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, n)) });
        Ok(())
    }

    fn upload(&mut self, b: Buf, v: &[u8]) -> Result<(), String> {
        let (ptr, n) = self.bufs[b.index];
        // SAFETY: ptr holds n values and no launch runs while the executor
        // is borrowed.
        let to = bytes_mut(unsafe { std::slice::from_raw_parts_mut(ptr, n) });
        to[..v.len()].copy_from_slice(v);
        Ok(())
    }

    fn download(&mut self, b: Buf, v: &mut [u8]) -> Result<(), String> {
        let (ptr, n) = self.bufs[b.index];
        // SAFETY: as in `upload`.
        let from = bytes(unsafe { std::slice::from_raw_parts(ptr, n) });
        v.copy_from_slice(&from[..v.len()]);
        Ok(())
    }

    fn launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<(), String> {
        (0..n).into_par_iter().with_min_len(64).for_each(|i| {
            // SAFETY: the driver sizes every array for n and keeps the
            // outputs apart from the inputs; each index writes its own
            // entries (docs of `foehncraft_kernels::sph_step`).
            unsafe { K::run(i, a) }
        });
        Ok(())
    }
}
