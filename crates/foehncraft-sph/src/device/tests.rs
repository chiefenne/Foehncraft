//! The passes of the device code that save time keep every number: its
//! neighbour lists are those of the thread solver (and so of a plain
//! search), its loads on the walls that come with the accelerations are
//! those of the pass of their own.

use super::*;
use crate::fill;
use crate::solve::tests::{loaded, sized};

type OnCpu<R> = DeviceSolver<R, cpu::CpuExec>;

fn on_cpu<R: Kernels + Plain>(c: &Case, start: &Start) -> OnCpu<R> {
    DeviceSolver::new(cpu::CpuExec::default(), c, start.clone(), None).unwrap()
}

fn lists_of<R: Kernels + Plain>(c: &Case, start: &Start, div: usize) {
    let h = Solver::<R>::new(c, start.clone(), None).unwrap();
    let mut s = on_cpu::<R>(c, start);
    assert_eq!(s.grid.div as usize, div, "bins of a cell in each direction");
    let (n, room) = (s.n, s.room);
    let ptr = s.ptr.get(&mut s.e, 2 * n).unwrap();
    let list = s.list.get(&mut s.e, s.width * room).unwrap();
    for i in 0..n {
        let (a, b, c) = (h.ptr[2 * i] as usize, h.ptr[2 * i + 1], h.ptr[2 * i + 2]);
        assert_eq!(
            [ptr[2 * i], ptr[2 * i + 1]],
            [b - a as u32, c - a as u32],
            "particle {i}"
        );
        for (m, e) in h.list[a..c as usize].iter().enumerate() {
            assert_eq!(list[i + m * room], *e, "neighbour {m} of particle {i}");
        }
    }
}

/// The lists that the device code searches at the start are those of the
/// thread solver, entry by entry: with one size and with cells of 2, 3 and
/// 4 bins in each direction, in two and in three dimensions and in both
/// precisions.
#[test]
fn the_device_lists_are_those_of_the_threads() {
    for (c, div) in sized() {
        let start = fill::start(&c).unwrap();
        lists_of::<f64>(&c, &start, div);
        lists_of::<f32>(&c, &start, div);
    }
}

/// The loads on the walls that come with the accelerations are, bit by bit,
/// those of the pass of their own, and the accelerations are the same with
/// and without them.
#[test]
fn the_loads_come_with_the_accelerations() {
    for c in loaded() {
        let mut s = on_cpu::<f64>(&c, &fill::start(&c).unwrap());
        for _ in 0..6 {
            s.step().unwrap();
        }
        let n = s.n;
        s.forces(false).unwrap();
        // (the torque about the point of the budget of a step without a
        // sample)
        let turned = s.turned;
        let apart = (
            s.accel.get(&mut s.e, n).unwrap(),
            s.wall_loads(None).unwrap(),
        );
        let shares_apart = std::mem::take(&mut s.sample);
        // (the array of the accelerations is written again)
        s.accel.set(&mut s.e, &vec![[f64::NAN; 3]; n]).unwrap();
        let loads = s.forces(true).unwrap();
        let accel = s.accel.get(&mut s.e, n).unwrap();
        // the shares by parts of the walls: those of the pass of their own,
        // they add up to the loads, and they do not depend on the stretches
        // the particles are taken in
        let shares = s.sample.clone();
        let same = |a: &[f64], b: &[f64]| {
            a.iter()
                .map(|v| v.to_bits())
                .eq(b.iter().map(|v| v.to_bits()))
        };
        assert!(same(&shares, &shares_apart), "the shares");
        let length = crate::solve::tests::length_of(&c);
        crate::solve::tests::shares_add_up(s.detail.as_ref().unwrap(), &shares, &loads, length);
        crate::solve::tests::same_torque(turned, &shares, length);
        s.stretch = LOAD_BLOCK;
        s.forces(true).unwrap();
        assert!(same(&shares, &s.sample), "the shares in short stretches");
        let bits =
            |a: &[[f64; 3]]| -> Vec<u64> { a.iter().flatten().map(|v| v.to_bits()).collect() };
        let of =
            |l: &[Load]| -> Vec<[f64; 3]> { l.iter().flat_map(|l| [l.force, l.torque]).collect() };
        assert!(!loads.is_empty() && of(&loads).iter().flatten().any(|v| *v != 0.0));
        assert!(bits(&accel) == bits(&apart.0), "the accelerations");
        assert!(bits(&of(&loads)) == bits(&of(&apart.1)), "the loads");
    }
}
