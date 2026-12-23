//! Loops over cells and faces on the host between two kernels (the
//! temperature-dependent properties of the energy equation, the interfaces
//! of a conjugate case): on the threads of the run, with the values of the
//! loop in order whatever their number.

use crate::device::FlowDevice;
use foehncraft_core::exact::ExactSum;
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
    let f = &f;
    run(dev, || each(n, f))
}

/// Runs `f`, several loops of [`each`] and [`sums`], on the threads of the
/// run.
pub(crate) fn run<T: Send>(dev: &dyn FlowDevice, f: impl FnOnce() -> T + Send) -> T {
    let (mut f, mut out) = (Some(f), None);
    dev.on_host(&mut || out = f.take().map(|f| f()));
    out.expect("`on_host` runs its loops once")
}

/// `(0..n).map(f)` as an array, on the threads of the pool that calls it.
pub(crate) fn each<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    if n < 2 * GRAIN {
        return (0..n).map(f).collect();
    }
    (0..n).into_par_iter().with_min_len(GRAIN).map(&f).collect()
}

/// The exact sums over `0..n` of the K values of `f`: the bits of
/// [`foehncraft_core::exact::exact_sum`] whatever the number of threads.
pub(crate) fn sums<const K: usize>(n: usize, f: impl Fn(usize) -> [f64; K] + Sync) -> [f64; K] {
    accumulate(n, f).map(|s| s.value())
}

/// [`sums`] before the rounding (to merge them over the ranks).
pub(crate) fn accumulate<const K: usize>(
    n: usize,
    f: impl Fn(usize) -> [f64; K] + Sync,
) -> [ExactSum; K] {
    let part = |i: usize| {
        let range = i * GRAIN..((i + 1) * GRAIN).min(n);
        let rows: Vec<[f64; K]> = range.map(&f).collect();
        let mut column = Vec::with_capacity(rows.len());
        std::array::from_fn(|k| {
            column.clear();
            column.extend(rows.iter().map(|r| r[k]));
            let mut s = ExactSum::new();
            s.add_slice(&column);
            s
        })
    };
    let merge = |mut a: [ExactSum; K], b: [ExactSum; K]| {
        for (a, b) in a.iter_mut().zip(&b) {
            a.merge(b);
        }
        a
    };
    let none = || std::array::from_fn(|_| ExactSum::new());
    let parts = n.div_ceil(GRAIN);
    if parts < 2 {
        return (0..parts).map(part).fold(none(), merge);
    }
    (0..parts).into_par_iter().map(part).reduce(none, merge)
}

#[cfg(test)]
mod tests {
    use super::*;
    use foehncraft_core::exact::exact_sum;

    /// The sums of parts have the bits of the sum in one go, for lengths
    /// around the size of a part and for terms that cancel.
    #[test]
    fn sums_have_the_bits_of_one_exact_sum() {
        for n in [0, 1, GRAIN - 1, GRAIN, GRAIN + 1, 5 * GRAIN + 7] {
            let term = |i: usize| (i as f64 * 0.7).sin() * 10f64.powi((i % 37) as i32 - 18);
            let x: Vec<f64> = (0..n).map(term).collect();
            let y: Vec<f64> = x.iter().map(|x| 1.0 - x).collect();
            let s = sums(n, |i| [term(i), 1.0 - term(i)]);
            assert_eq!(
                s.map(f64::to_bits),
                [&x, &y].map(|v| exact_sum(v).to_bits())
            );
            assert_eq!(each(n, term), x);
        }
    }
}
