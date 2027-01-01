//! The steps of the particle solver as launch entries (step 40, stage S2):
//! one argument block and one body per index for the search cells, the
//! neighbour lists, the pair sums of [`crate::sph`] and the updates. The PTX
//! and AMD entries are `sph_<NAME>` (`gpu/ptx-kernels/src/sph.rs`); the CPU
//! runs the same bodies for the tests (`foehncraft_sph::device`). The whole
//! state stays on the device.
//!
//! No atomics (R10). The particles are sorted into their cells by the cells:
//! between two lists a particle moves by less than a cell, so every cell
//! finds its new particles in the 27 old cells around it. It goes through
//! them in the order of their numbers, which gives the order of a stable
//! sort: the one of the CPU solver.
//!
//! With particles of several sizes the cells, as large as the reach of the
//! largest, are cut into bins ([`Cube::div`] in each direction): the
//! particles are sorted into the bins of one cell after the other, a list
//! looks only into the bins that its particle reaches ([`Reaches`]), and a
//! bin finds its new particles in the 27 bins around it. Without them a cell
//! is one bin.
//!
//! A step: [`Half`], [`PlaceWalls`] when a wall moves, [`Force`], [`Kick`],
//! [`Continuity`], [`Extremes`]. A new list: [`Cells`], [`Count`],
//! [`BlockSum`], [`Starts`], [`Order`], [`Sort`], the same for walls that
//! move with [`SortWalls`], then [`List`] and [`BlockMax`].

use crate::entry::{Entry, Raw};
use crate::sph::{self, PairReal, Params, View};
use foehncraft_core::{Real, math};

/// Indices per block of the sums and maxima.
pub const BLOCK: usize = 256;
/// Particles per block of the loads.
pub const LOAD_BLOCK: usize = 64;
/// Cell of a particle outside the grid.
pub const NONE: u32 = u32::MAX;
/// Flag of a particle at the free surface.
pub const SURFACE: u32 = 1;
/// Flag of a drop on its own.
pub const ALONE: u32 = 2;
/// The flags hold the fluid of a particle from this bit on.
pub const KIND_SHIFT: u32 = 8;
/// The most fluids of a run.
pub const KINDS: usize = 16;
/// The wall of a wall particle is these bits of its number; the bits from
/// [`PART_SHIFT`] on hold the named part of the wall it belongs to (0: none).
pub const WALL: u32 = 0xffff;
/// See [`WALL`].
pub const PART_SHIFT: u32 = 16;
/// Numbers of a bin of the shares of a load ([`shares_of`]): force and
/// torque of the push, the suction, the friction and the surface tension.
pub const SHARES: usize = 24;
/// Faces of a part of a wall that moves ([`sph::face_of`]): a bin for each.
/// A wall at rest has one.
pub const FACES: usize = 4;

/// The bin of the shares of a wall particle: `first` holds for every wall
/// its first bin and its number of faces, `code` is the number of the wall
/// particle ([`WALL`], [`PART_SHIFT`]) and `face` its face.
#[inline(always)]
pub fn bin_of(first: &[u32], code: u32, face: u32) -> usize {
    let m = 2 * (code & WALL) as usize;
    let faces = first[m + 1];
    let face = if face < faces { face } else { faces - 1 };
    (first[m] + faces * (code >> PART_SHIFT) + face) as usize
}
/// First bit of the number of the nozzle that a particle is still in, from 1
/// on; 0: a free particle.
pub const NOZZLE_SHIFT: u32 = 16;
/// Nozzles of a case at most.
pub const NOZZLES: usize = 16;

type V3 = [f64; 3];

#[inline(always)]
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Larger of two values, NaN when one is NaN.
#[inline(always)]
fn worst(a: f64, b: f64) -> f64 {
    if b > a || b.is_nan() { b } else { a }
}

/// The search cells.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct Cube {
    /// Lower corner.
    pub origin: [f64; 3],
    /// Size of a cell.
    pub size: f64,
    /// Cells per direction.
    pub dims: [u32; 3],
    /// Dimensions of the case, 2 or 3.
    pub dim: u32,
    /// Bins of a cell in each direction of the case.
    pub div: u32,
    /// Bins of a cell.
    pub per: u32,
}

impl Cube {
    /// The bin of a point; [`NONE`] outside.
    #[inline(always)]
    pub fn bin(&self, x: V3) -> u32 {
        let mut c = [0; 3];
        let mut rest = [0.0; 3];
        for d in 0..3 {
            let q = (x[d] - self.origin[d]) / self.size;
            if !(q >= 0.0 && q < self.dims[d] as f64) {
                return NONE;
            }
            c[d] = q as u32;
            rest[d] = q - c[d] as f64;
        }
        if self.div == 1 {
            return self.index(c);
        }
        let of = |d: usize| {
            let k = (rest[d] * self.div as f64) as u32;
            if k < self.div { k } else { self.div - 1 }
        };
        let z = if self.dim == 3 { of(2) } else { 0 };
        self.index(c) * self.per + of(0) + self.div * (of(1) + self.div * z)
    }

    /// Bin `k` (0 to 26) around the bin `b`; [`NONE`] outside.
    #[inline(always)]
    fn bin_around(&self, b: u32, k: u32) -> u32 {
        if self.div == 1 {
            return self.around(self.coordinates(b), k);
        }
        let n = self.div;
        let mut c = self.coordinates(b / self.per);
        let l = b % self.per;
        let mut l = [l % n, (l / n) % n, l / (n * n)];
        let o = [k % 3, (k / 3) % 3, k / 9];
        for d in 0..3 {
            if d as u32 >= self.dim {
                if o[d] != 1 {
                    return NONE;
                }
                continue;
            }
            // (one more than the place of the neighbour)
            let v = c[d] * n + l[d] + o[d];
            if v == 0 || v > self.dims[d] * n {
                return NONE;
            }
            c[d] = (v - 1) / n;
            l[d] = (v - 1) % n;
        }
        self.index(c) * self.per + l[0] + n * (l[1] + n * l[2])
    }

    /// The bin of a point, one of the cell at the edge for a point outside.
    #[inline(always)]
    pub fn nearest(&self, x: V3) -> u32 {
        if self.div > 1 {
            let b = self.bin(x);
            if b != NONE {
                return b;
            }
        }
        let mut c = [0; 3];
        for d in 0..3 {
            let q = (x[d] - self.origin[d]) / self.size;
            let q = if q > 0.0 { q } else { 0.0 };
            let last = self.dims[d] - 1;
            c[d] = if q < last as f64 { q as u32 } else { last };
        }
        self.index(c) * self.per
    }

    #[inline(always)]
    fn index(&self, c: [u32; 3]) -> u32 {
        c[0] + self.dims[0] * (c[1] + self.dims[1] * c[2])
    }

    #[inline(always)]
    fn coordinates(&self, i: u32) -> [u32; 3] {
        let (nx, ny) = (self.dims[0], self.dims[1]);
        [i % nx, (i / nx) % ny, i / (nx * ny)]
    }

    /// The centre of cell `i`.
    #[inline(always)]
    pub fn centre(&self, i: u32) -> V3 {
        let c = self.coordinates(i);
        [0, 1, 2].map(|d| self.origin[d] + (c[d] as f64 + 0.5) * self.size)
    }

    /// Cell `k` (0 to 26) around the cell at `c`; [`NONE`] outside.
    #[inline(always)]
    fn around(&self, c: [u32; 3], k: u32) -> u32 {
        let o = [k % 3, (k / 3) % 3, k / 9];
        let mut n = [0; 3];
        for d in 0..3 {
            let v = c[d] + o[d];
            if v == 0 || v > self.dims[d] {
                return NONE;
            }
            n[d] = v - 1;
        }
        self.index(n)
    }
}

/// Defines an entry over an argument block with its body.
macro_rules! entry {
    ($(#[$doc:meta])* $name:ident, $args:ident, $text:literal, |$i:ident, $a:ident| $body:block) => {
        $(#[$doc])*
        pub struct $name;
        impl Entry for $name {
            type Args = $args;
            const NAME: &'static str = $text;
            #[inline(always)]
            unsafe fn run($i: usize, $a: &$args) {
                // SAFETY: the caller of `run` guarantees the index, the
                // addresses and that no other index writes the same entry.
                unsafe { $body }
            }
        }
    };
}

/// Defines an entry in both precisions of the pair sums.
macro_rules! entry2 {
    ($(#[$doc:meta])* $name:ident, $args:ident, $t32:literal, $t64:literal, |$i:ident, $a:ident| $body:block) => {
        $(#[$doc])*
        pub struct $name<R>(core::marker::PhantomData<R>);
        impl $name<f32> {
            /// Name of the entry.
            pub const TEXT: &'static str = $t32;
        }
        impl $name<f64> {
            /// Name of the entry.
            pub const TEXT: &'static str = $t64;
        }
        entry2!(@one $name, $args, f32, $i, $a, $body);
        entry2!(@one $name, $args, f64, $i, $a, $body);
    };
    (@one $name:ident, $args:ident, $r:ty, $i:ident, $a:ident, $body:block) => {
        impl Entry for $name<$r> {
            type Args = $args<$r>;
            const NAME: &'static str = Self::TEXT;
            #[inline(always)]
            unsafe fn run($i: usize, $a: &$args<$r>) {
                #[allow(dead_code)]
                type R = $r;
                // SAFETY: as in `entry`.
                unsafe { $body }
            }
        }
    };
}

/// Arguments of [`Cells`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CellsArgs {
    /// The cells.
    pub grid: Cube,
    /// Positions.
    pub x: Raw<V3>,
    /// 1: points outside belong to the cell at the edge (walls).
    pub clamp: u64,
    /// Output: the bin of every point.
    pub cell: Raw<u32>,
}

entry!(
    /// The bin of every particle.
    Cells,
    CellsArgs,
    "cells",
    |i, a| {
        let x = a.x.get()[i];
        *a.cell.out().add(i) = if a.clamp != 0 {
            a.grid.nearest(x)
        } else {
            a.grid.bin(x)
        };
    }
);

/// Arguments of [`Count`] and [`Order`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct BinArgs {
    /// The cells.
    pub grid: Cube,
    /// First particle of every cell in the old order.
    pub old: Raw<u32>,
    /// New cell of every particle, in the old order.
    pub cell: Raw<u32>,
    /// [`Order`]: first particle of every cell in the new order.
    pub start: Raw<u32>,
    /// Output: particles of every cell; the old number of every particle.
    pub out: Raw<u32>,
}

/// Calls `f` with the particles whose new cell is `c`, in their order.
///
/// # Safety
/// As [`Entry::run`].
#[inline(always)]
unsafe fn arrivals(c: usize, a: &BinArgs, mut f: impl FnMut(u32)) {
    // SAFETY: guaranteed by the caller.
    let (old, cell) = unsafe { (a.old.get(), a.cell.get()) };
    for k in 0..27 {
        let n = a.grid.bin_around(c as u32, k);
        if n == NONE {
            continue;
        }
        for j in old[n as usize]..old[n as usize + 1] {
            if cell[j as usize] == c as u32 {
                f(j);
            }
        }
    }
}

entry!(
    /// The number of particles of every cell.
    Count,
    BinArgs,
    "count",
    |c, a| {
        let mut n = 0;
        arrivals(c, a, |_| n += 1);
        *a.out.out().add(c) = n;
    }
);

entry!(
    /// The old number of the particles of every cell.
    Order,
    BinArgs,
    "order",
    |c, a| {
        let mut k = a.start.get()[c] as usize;
        arrivals(c, a, |j| {
            // (the cells write disjoint ranges of the order)
            *a.out.out().add(k) = j;
            k += 1;
        });
    }
);

/// Arguments of [`BlockSum`], [`BlockMax`] and [`Starts`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct BlockArgs {
    /// Numbers.
    pub x: Raw<u32>,
    /// [`Starts`]: the sum of all blocks before a block.
    pub base: Raw<u32>,
    /// Output.
    pub out: Raw<u32>,
}

entry!(
    /// The sum of every block of [`BLOCK`] numbers.
    BlockSum,
    BlockArgs,
    "block_sum",
    |b, a| {
        let x = a.x.get();
        let mut s = 0;
        for v in &x[b * BLOCK..((b + 1) * BLOCK).min(x.len())] {
            s += v;
        }
        *a.out.out().add(b) = s;
    }
);

entry!(
    /// The largest number of every block.
    BlockMax,
    BlockArgs,
    "block_max",
    |b, a| {
        let x = a.x.get();
        let mut s = 0;
        for v in &x[b * BLOCK..((b + 1) * BLOCK).min(x.len())] {
            s = s.max(*v);
        }
        *a.out.out().add(b) = s;
    }
);

entry!(
    /// The sums of all numbers before every number; the output has one entry
    /// more, the sum of all.
    Starts,
    BlockArgs,
    "starts",
    |b, a| {
        let x = a.x.get();
        let mut s = a.base.get()[b];
        for i in b * BLOCK..((b + 1) * BLOCK).min(x.len() + 1) {
            *a.out.out().add(i) = s;
            if i < x.len() {
                s += x[i];
            }
        }
    }
);

/// The state of the liquid.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct State {
    /// Positions.
    pub x: Raw<V3>,
    /// Velocities.
    pub v: Raw<V3>,
    /// Velocities of the shifting.
    pub drift: Raw<V3>,
    /// Densities.
    pub rho: Raw<f64>,
    /// Rates of the densities.
    pub rate: Raw<f64>,
    /// [`SURFACE`], [`ALONE`], the fluid and the nozzle.
    pub flags: Raw<u32>,
    /// Numbers of the particles at the start.
    pub id: Raw<u32>,
    /// Bins of the last list.
    pub cell: Raw<u32>,
    /// Masses; empty: all as [`Packed::mass`].
    pub m: Raw<f64>,
    /// Smoothing lengths; empty: that of the constants.
    pub h: Raw<f64>,
}

/// The liquid as the pair sums read it.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Packed<R> {
    /// Offset from the cell centre, and pressure.
    pub x: Raw<[R; 4]>,
    /// Velocity, and volume.
    pub v: Raw<[R; 4]>,
    /// c₀².
    pub c2: f64,
    /// ρ₀.
    pub rho0: f64,
    /// The density under the largest tension.
    pub least: f64,
    /// Mass of a particle.
    pub mass: f64,
    /// Smoothing lengths, or empty.
    pub h: Raw<R>,
    /// Reference density and viscosity of the fluid of every particle, with
    /// several fluids, else empty.
    pub fluid: Raw<[R; 2]>,
    /// The fluids of a run with several.
    pub kinds: Kinds,
}

/// The fluids of a run with several, by the number that the flags of a
/// particle hold from [`KIND_SHIFT`] on.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct Kinds {
    /// Reference densities.
    pub rho0: [f64; KINDS],
    /// Dynamic viscosities.
    pub viscosity: [f64; KINDS],
    /// Densities under the largest tension.
    pub least: [f64; KINDS],
}

/// The fluid that the flags of a particle name.
#[inline(always)]
pub fn kind_of(flags: u32) -> usize {
    (flags >> KIND_SHIFT) as usize & (KINDS - 1)
}

/// The number of the nozzle that holds a particle, from 1 on; 0: none.
#[inline(always)]
pub fn nozzle_of(flags: u32) -> usize {
    (flags >> NOZZLE_SHIFT) as usize & 31
}

/// The plugs of liquid in the nozzles of a run in a step.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct Leads {
    /// Their velocities over the step.
    pub velocity: [V3; NOZZLES],
    /// Centres of the openings at its start.
    pub at: [V3; NOZZLES],
    /// The way the liquid leaves, of length 1.
    pub direction: [V3; NOZZLES],
}

impl Leads {
    /// Whether a particle at `x` has passed the opening of nozzle `k` (from
    /// 1 on).
    #[inline(always)]
    pub fn passed(&self, k: usize, x: V3) -> bool {
        let (o, e) = (self.at[k - 1], self.direction[k - 1]);
        dot([x[0] - o[0], x[1] - o[1], x[2] - o[2]], e) > 0.0
    }
}

/// Arguments of [`Lead`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct LeadArgs {
    /// The liquid; velocities, shifting and flags are written.
    pub s: State,
    /// The accelerations, which are set to zero in the nozzles; empty: the
    /// start of a step.
    pub accel: Raw<V3>,
    /// The nozzles.
    pub leads: Leads,
}

entry!(
    /// The particles in nozzles: at the start of a step those past the
    /// opening are set free and the others get the velocity of their plug;
    /// after the forces these have no acceleration.
    Lead,
    LeadArgs,
    "lead",
    |i, a| {
        let s = &a.s;
        let flags = s.flags.read(i);
        let k = nozzle_of(flags);
        if k == 0 {
            return;
        }
        if !a.accel.get().is_empty() {
            *a.accel.out().add(i) = [0.0; 3];
        } else if a.leads.passed(k, s.x.get()[i]) {
            *s.flags.out().add(i) = flags & !(31 << NOZZLE_SHIFT);
        } else {
            *s.v.out().add(i) = a.leads.velocity[k - 1];
            *s.drift.out().add(i) = [0.0; 3];
        }
    }
);

/// Writes the offset and pressure of particle `i` with the flags `flags`. The
/// pressure is never under the largest tension, also with the densities half
/// a step on, which the pair sums read: a particle that pulls away would else
/// be pushed on by a tension of its own that grows without end.
///
/// # Safety
/// As [`Entry::run`].
#[inline(always)]
unsafe fn pack_x<R: PairReal>(
    p: &Packed<R>,
    grid: &Cube,
    i: usize,
    cell: u32,
    x: V3,
    rho: f64,
    flags: u32,
) {
    let c = grid.centre(cell / grid.per);
    let r = R::from_f64;
    // SAFETY: guaranteed by the caller.
    unsafe {
        let (rho0, least) = if p.fluid.get().is_empty() {
            (p.rho0, p.least)
        } else {
            let k = kind_of(flags);
            (p.kinds.rho0[k], p.kinds.least[k])
        };
        let rho = if rho < least { least } else { rho };
        *p.x.out().add(i) = [
            r(x[0] - c[0]),
            r(x[1] - c[1]),
            r(x[2] - c[2]),
            r(p.c2 * (rho - rho0)),
        ];
    }
}

/// The mass of particle `i`, `all` when all are the same.
///
/// # Safety
/// As [`Entry::run`].
#[inline(always)]
unsafe fn mass(s: &State, i: usize, all: f64) -> f64 {
    // SAFETY: guaranteed by the caller.
    let m = unsafe { s.m.get() };
    if m.is_empty() { all } else { m[i] }
}

/// Writes the velocity and volume of particle `i`.
///
/// # Safety
/// As [`Entry::run`].
#[inline(always)]
unsafe fn pack_v<R: PairReal>(p: &Packed<R>, s: &State, i: usize, v: V3, rho: f64) {
    let r = R::from_f64;
    // SAFETY: guaranteed by the caller.
    unsafe {
        let m = mass(s, i, p.mass);
        *p.v.out().add(i) = [r(v[0]), r(v[1]), r(v[2]), r(m / rho)];
    }
}

/// Arguments of [`Sort`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SortArgs<R> {
    /// The cells.
    pub grid: Cube,
    /// The state in the old order; its cells are the new ones.
    pub from: State,
    /// The state in the new order.
    pub to: State,
    /// Old number of every particle.
    pub order: Raw<u32>,
    /// Output: the positions at the list.
    pub listed: Raw<V3>,
    /// Output: offsets and pressures.
    pub pack: Packed<R>,
}

entry2!(
    /// Puts the liquid into the new order.
    Sort,
    SortArgs,
    "sort_f32",
    "sort_f64",
    |i, a| {
        let j = a.order.get()[i] as usize;
        let (f, t) = (&a.from, &a.to);
        let (x, rho, cell) = (f.x.get()[j], f.rho.get()[j], f.cell.get()[j]);
        *t.x.out().add(i) = x;
        *t.v.out().add(i) = f.v.get()[j];
        *t.drift.out().add(i) = f.drift.get()[j];
        *t.rho.out().add(i) = rho;
        *t.rate.out().add(i) = f.rate.get()[j];
        let flags = f.flags.get()[j];
        *t.flags.out().add(i) = flags;
        *t.id.out().add(i) = f.id.get()[j];
        *t.cell.out().add(i) = cell;
        if !f.m.get().is_empty() {
            *t.m.out().add(i) = f.m.get()[j];
        }
        if !f.h.get().is_empty() {
            let h = f.h.get()[j];
            *t.h.out().add(i) = h;
            *a.pack.h.out().add(i) = <R as Real>::from_f64(h);
        }
        if !a.pack.fluid.get().is_empty() {
            let (k, r) = (kind_of(flags), <R as Real>::from_f64);
            *a.pack.fluid.out().add(i) = [r(a.pack.kinds.rho0[k]), r(a.pack.kinds.viscosity[k])];
        }
        *a.listed.out().add(i) = x;
        pack_x::<R>(&a.pack, &a.grid, i, cell, x, rho, flags);
    }
);

/// The wall particles at rest.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct WallState {
    /// Positions at the start.
    pub x0: Raw<V3>,
    /// Normals at the start.
    pub n0: Raw<V3>,
    /// Depths below the surface.
    pub depth: Raw<f64>,
    /// Walls the particles belong to.
    pub wall: Raw<u32>,
    /// Bins of the last list.
    pub cell: Raw<u32>,
    /// Volumes; empty: all as [`WallArgs::volume`].
    pub volume: Raw<f64>,
    /// Smoothing lengths; empty: that of the constants.
    pub h: Raw<f64>,
}

/// Arguments of [`SortWalls`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct SortWallsArgs {
    /// The walls in the old order; the cells are the new ones.
    pub from: WallState,
    /// The walls in the new order.
    pub to: WallState,
    /// Old number of every particle.
    pub order: Raw<u32>,
}

entry!(
    /// Puts the wall particles into the new order.
    SortWalls,
    SortWallsArgs,
    "sort_walls",
    |i, a| {
        let j = a.order.get()[i] as usize;
        let (f, t) = (&a.from, &a.to);
        *t.x0.out().add(i) = f.x0.get()[j];
        *t.n0.out().add(i) = f.n0.get()[j];
        *t.depth.out().add(i) = f.depth.get()[j];
        *t.wall.out().add(i) = f.wall.get()[j];
        *t.cell.out().add(i) = f.cell.get()[j];
        if !f.h.get().is_empty() {
            *t.volume.out().add(i) = f.volume.get()[j];
            *t.h.out().add(i) = f.h.get()[j];
        }
    }
);

/// The motion of a wall and where it stands.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Pose {
    /// Velocity of the pivot.
    pub velocity: V3,
    /// Angular velocity.
    pub omega: V3,
    /// Rate of `velocity`.
    pub pull: V3,
    /// Rate of `omega`.
    pub twist: V3,
    /// Pivot at the start.
    pub pivot: V3,
    /// Pivot now.
    pub at: V3,
    /// Unit axis of the turn.
    pub axis: V3,
    /// Sine and cosine of the angle turned.
    pub sin: f64,
    /// See `sin`.
    pub cos: f64,
    /// Mean of the cosines of the advancing and the receding contact angle
    /// of the wall.
    pub wetting: f64,
    /// Half the difference of the two cosines.
    pub spread: f64,
    /// 1 when the wall moves.
    pub moves: u64,
}

/// `a` turned about the unit axis `e` (Rodrigues).
#[inline(always)]
pub fn turn(a: V3, e: V3, s: f64, c: f64) -> V3 {
    let k = cross(e, a);
    let d = dot(e, a) * (1.0 - c);
    [0, 1, 2].map(|m| a[m] * c + k[m] * s + e[m] * d)
}

/// Arguments of [`PlaceWalls`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct WallArgs<R> {
    /// The cells.
    pub grid: Cube,
    /// The walls at rest.
    pub walls: WallState,
    /// The motions.
    pub poses: Raw<Pose>,
    /// Volume of a wall particle.
    pub volume: f64,
    /// Output: positions.
    pub x: Raw<V3>,
    /// Output: offsets and volumes.
    pub wx: Raw<[R; 4]>,
    /// Output: velocities.
    pub wv: Raw<[R; 4]>,
    /// Output: normals and depths.
    pub wn: Raw<[R; 4]>,
    /// Output: accelerations.
    pub wa: Raw<[R; 4]>,
    /// Output: angular velocities; empty: not needed.
    pub ws: Raw<[R; 4]>,
    /// Output: smoothing lengths, or empty.
    pub wh: Raw<R>,
}

entry2!(
    /// The walls where they stand.
    PlaceWalls,
    WallArgs,
    "place_walls_f32",
    "place_walls_f64",
    |i, a| {
        let w = &a.walls;
        let (x0, n0) = (w.x0.get()[i], w.n0.get()[i]);
        let m = a.poses.get()[(w.wall.get()[i] & WALL) as usize];
        let (x, n) = if m.moves != 0 {
            let t = turn([0, 1, 2].map(|d| x0[d] - m.pivot[d]), m.axis, m.sin, m.cos);
            (
                [0, 1, 2].map(|d| m.at[d] + t[d]),
                turn(n0, m.axis, m.sin, m.cos),
            )
        } else {
            (x0, n0)
        };
        let c = a.grid.centre(w.cell.get()[i] / a.grid.per);
        let volumes = w.volume.get();
        let volume = if volumes.is_empty() {
            a.volume
        } else {
            *a.wh.out().add(i) = <R as Real>::from_f64(w.h.get()[i]);
            volumes[i]
        };
        let arm = [0, 1, 2].map(|d| x[d] - m.at[d]);
        let u = cross(m.omega, arm);
        let (c1, c2) = (cross(m.omega, u), cross(m.twist, arm));
        let acc = [0, 1, 2].map(|d| m.pull[d] + c1[d] + c2[d]);
        let r = <R as Real>::from_f64;
        *a.x.out().add(i) = x;
        *a.wx.out().add(i) = [r(x[0] - c[0]), r(x[1] - c[1]), r(x[2] - c[2]), r(volume)];
        *a.wv.out().add(i) = [
            r(m.velocity[0] + u[0]),
            r(m.velocity[1] + u[1]),
            r(m.velocity[2] + u[2]),
            r(m.wetting),
        ];
        *a.wn.out().add(i) = [r(n[0]), r(n[1]), r(n[2]), r(w.depth.get()[i])];
        *a.wa.out().add(i) = [r(acc[0]), r(acc[1]), r(acc[2]), r(m.spread)];
        if !a.ws.get().is_empty() {
            *a.ws.out().add(i) = [r(m.omega[0]), r(m.omega[1]), r(m.omega[2]), 0.0];
        }
    }
);

/// Arguments of [`List`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ListArgs<R> {
    /// The cells.
    pub grid: Cube,
    /// Cells of the liquid.
    pub cell: Raw<u32>,
    /// First liquid particle of every bin.
    pub start: Raw<u32>,
    /// First wall particle of every bin.
    pub wall_start: Raw<u32>,
    /// Offsets of the liquid.
    pub x: Raw<[R; 4]>,
    /// Offsets of the walls.
    pub wx: Raw<[R; 4]>,
    /// Distance between the lists' entries: the number of particles the
    /// arrays hold.
    pub stride: u64,
    /// Entries a list can hold.
    pub room: u64,
    /// Output: liquid neighbours and all neighbours of every particle, also
    /// when they are more than `room`.
    pub ptr: Raw<u32>,
    /// Output: the lists.
    pub list: Raw<u32>,
    /// Smoothing lengths of the liquid, or empty: all particles are of one
    /// size and reach as far as a cell.
    pub h: Raw<R>,
    /// Smoothing lengths of the walls.
    pub wh: Raw<R>,
    /// Largest smoothing length in every bin, of the liquid and the walls.
    pub most: Raw<R>,
    /// See `most`.
    pub wall_most: Raw<R>,
    /// What a list reaches farther than the kernel.
    pub skin: R,
    /// The largest smoothing length of all particles, liquid and walls (not
    /// read with one size).
    pub widest: R,
}

/// Arguments of [`Reaches`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ReachArgs<R> {
    /// First particle of every bin.
    pub start: Raw<u32>,
    /// Smoothing lengths of the particles.
    pub h: Raw<R>,
    /// Output: the largest of every bin, 0 in an empty one.
    pub out: Raw<R>,
}

entry2!(
    /// The largest smoothing length in every bin.
    Reaches,
    ReachArgs,
    "reaches_f32",
    "reaches_f64",
    |b, a| {
        let (start, h) = (a.start.get(), a.h.get());
        let mut m: R = 0.0;
        for j in start[b]..start[b + 1] {
            m = m.max_of(h[j as usize]);
        }
        *a.out.out().add(b) = m;
    }
);

/// How far a coordinate lies outside of `low..low + size`.
#[inline(always)]
pub fn outside<R: Real>(x: R, low: R, size: R) -> R {
    (low - x).max_of(x - (low + size)).max_of(R::ZERO)
}

/// Most bins of a cell in a direction.
pub const MOST_BINS: usize = 4;

/// How far the offset `d` from the centre of a cell lies outside of each of
/// its `k` bins of size `bin` in every direction (0 in the third direction
/// of a `flat` case).
#[inline(always)]
pub fn bin_offsets<R: Real>(d: [R; 3], bin: R, k: usize, flat: bool) -> [[R; MOST_BINS]; 3] {
    let mut off = [[R::ZERO; MOST_BINS]; 3];
    let m = 0.5 * k as f64;
    let mut c = 0;
    while c < k {
        let low = R::from_f64(c as f64 - m) * bin;
        off[0][c] = outside(d[0], low, bin);
        off[1][c] = outside(d[1], low, bin);
        if !flat {
            off[2][c] = outside(d[2], low, bin);
        }
        c += 1;
    }
    off
}

entry2!(
    /// The neighbours of every particle.
    List,
    ListArgs,
    "list_f32",
    "list_f64",
    |i, a| {
        let own = a.x.get()[i];
        let at = a.grid.coordinates(a.cell.get()[i] / a.grid.per);
        let sizes = a.h.get();
        let half = <R as Real>::from_f64(0.5 * a.grid.size);
        let reach2 = <R as Real>::from_f64(a.grid.size * a.grid.size);
        let out = |d: R| {
            let d = Real::abs(d) - half;
            if d > 0.0 { d } else { 0.0 }
        };
        let mut n = 0;
        let mut liquid = 0;
        for walls in [false, true] {
            let (start, x) = if walls {
                (a.wall_start.get(), a.wx.get())
            } else {
                (a.start.get(), a.x.get())
            };
            if !start.is_empty() {
                for code in 0..27 {
                    let cell = a.grid.around(at, code);
                    if cell == NONE {
                        continue;
                    }
                    let s = sph::cell_shift(code, <R as Real>::from_f64(a.grid.size));
                    let d = [own[0] - s[0], own[1] - s[1], own[2] - s[2]];
                    if !sizes.is_empty() {
                        // the bins of the cell that the particle reaches
                        let (h, most) = if walls {
                            (a.wh.get(), a.wall_most.get())
                        } else {
                            (sizes, a.most.get())
                        };
                        let first = (cell * a.grid.per) as usize;
                        if start[first] == start[first + a.grid.per as usize] {
                            continue;
                        }
                        let far = sizes[i] + a.skin;
                        let bin = <R as Real>::from_f64(a.grid.size / a.grid.div as f64);
                        // how far the particle lies outside of the bins in
                        // every direction: a bin farther off in one of them
                        // than the largest particle reaches holds no
                        // neighbour, and most bins of a cell are such
                        let (k, flat) = (a.grid.div as usize, a.grid.dim != 3);
                        let off = bin_offsets(d, bin, k, flat);
                        let all = far + a.widest;
                        for cz in 0..if flat { 1 } else { k } {
                            if off[2][cz] >= all {
                                continue;
                            }
                            for cy in 0..k {
                                if off[1][cy] >= all {
                                    continue;
                                }
                                for cx in 0..k {
                                    let e = [off[0][cx], off[1][cy], off[2][cz]];
                                    if e[0] >= all {
                                        continue;
                                    }
                                    let b = first + cx + k * (cy + k * cz);
                                    if start[b] == start[b + 1] {
                                        continue;
                                    }
                                    let r = far + most[b];
                                    if e[0] * e[0] + e[1] * e[1] + e[2] * e[2] >= r * r {
                                        continue;
                                    }
                                    for j in start[b]..start[b + 1] {
                                        let q = x[j as usize];
                                        let r = [d[0] - q[0], d[1] - q[1], d[2] - q[2]];
                                        let to = far + h[j as usize];
                                        let inside =
                                            r[0] * r[0] + r[1] * r[1] + r[2] * r[2] < to * to;
                                        if inside && (walls || j as usize != i) {
                                            if n < a.room {
                                                *a.list.out().add(i + (n * a.stride) as usize) =
                                                    sph::pack(j, code);
                                            }
                                            n += 1;
                                        }
                                    }
                                }
                            }
                        }
                        continue;
                    }
                    let e = d.map(out);
                    if e[0] * e[0] + e[1] * e[1] + e[2] * e[2] >= reach2 {
                        continue;
                    }
                    for j in start[cell as usize]..start[cell as usize + 1] {
                        let q = x[j as usize];
                        let r = [d[0] - q[0], d[1] - q[1], d[2] - q[2]];
                        let inside = r[0] * r[0] + r[1] * r[1] + r[2] * r[2] < reach2;
                        if inside && (walls || j as usize != i) {
                            if n < a.room {
                                *a.list.out().add(i + (n * a.stride) as usize) = sph::pack(j, code);
                            }
                            n += 1;
                        }
                    }
                }
            }
            if !walls {
                liquid = n;
            }
        }
        *a.ptr.out().add(2 * i) = liquid as u32;
        *a.ptr.out().add(2 * i + 1) = n as u32;
    }
);

/// Arguments of [`Half`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct HalfArgs<R> {
    /// The cells.
    pub grid: Cube,
    /// The liquid; positions and densities are written.
    pub s: State,
    /// Half the time step.
    pub half: f64,
    /// Output.
    pub pack: Packed<R>,
}

entry2!(
    /// Positions and densities half a step on.
    Half,
    HalfArgs,
    "half_f32",
    "half_f64",
    |i, a| {
        let s = &a.s;
        let (mut x, v, w) = (s.x.read(i), s.v.get()[i], s.drift.get()[i]);
        let rho = s.rho.read(i) + a.half * s.rate.get()[i];
        for d in 0..3 {
            x[d] += a.half * (v[d] + w[d]);
        }
        *s.x.out().add(i) = x;
        *s.rho.out().add(i) = rho;
        pack_x::<R>(
            &a.pack,
            &a.grid,
            i,
            s.cell.get()[i],
            x,
            rho,
            s.flags.get()[i],
        );
        pack_v::<R>(&a.pack, s, i, v, rho);
    }
);

/// What the pair sums read.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Pairs<R> {
    /// The constants.
    pub params: Params<R>,
    /// Liquid.
    pub x: Raw<[R; 4]>,
    /// Liquid.
    pub v: Raw<[R; 4]>,
    /// Walls.
    pub wx: Raw<[R; 4]>,
    /// Walls.
    pub wv: Raw<[R; 4]>,
    /// Walls.
    pub wn: Raw<[R; 4]>,
    /// Walls.
    pub wa: Raw<[R; 4]>,
    /// Walls, for [`Strain`].
    pub ws: Raw<[R; 4]>,
    /// Rates of strain, two entries per particle; empty: the viscous force
    /// along the pairs alone.
    pub strain: Raw<[R; 4]>,
    /// Neighbours of every particle.
    pub ptr: Raw<u32>,
    /// The lists.
    pub list: Raw<u32>,
    /// Size of a search cell.
    pub size: R,
    /// Distance between the entries of a list.
    pub stride: u64,
    /// 1: Riemann, 0: delta.
    pub riemann: u64,
    /// Smoothing lengths of the liquid, or empty.
    pub h: Raw<R>,
    /// Smoothing lengths of the walls, or empty.
    pub wh: Raw<R>,
    /// Reference density and viscosity of the fluid of every particle, or
    /// empty.
    pub fluid: Raw<[R; 2]>,
    /// Films of the surface tension, as [`Film`] writes them; empty: no
    /// surface tension.
    pub film: Raw<[R; 4]>,
    /// Curvatures of the surface, as [`Curve`] writes them, or empty.
    pub curve: Raw<[R; 2]>,
    /// The surface tension of the fluids, read where `film` is not empty.
    pub tension: Tension<R>,
}

/// The surface tension of the fluids of a run against a gas.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Tension<R> {
    /// Flags of the liquid, which name the fluid of a particle; read with
    /// several fluids only.
    pub flags: Raw<u32>,
    /// Of every fluid; the first entry is that of a run with one fluid.
    pub of: [R; KINDS],
}

impl<R: PairReal> Tension<R> {
    /// No surface tension.
    pub const NONE: Self = Self {
        flags: Raw::EMPTY,
        of: [R::ZERO; KINDS],
    };

    /// The surface tension of the fluid of every liquid particle, for a
    /// run with `several` fluids or one.
    ///
    /// # Safety
    /// As [`Raw::get`] for the flags.
    #[inline(always)]
    unsafe fn at(&self, several: bool) -> impl Fn(usize) -> R + '_ {
        // SAFETY: guaranteed by the caller.
        let flags = unsafe { self.flags.get() };
        move |j| {
            if several {
                self.of[kind_of(flags[j])]
            } else {
                self.of[0]
            }
        }
    }
}

impl<R: Copy> Pairs<R> {
    /// # Safety
    /// As [`Raw::get`] for all arrays.
    #[inline(always)]
    unsafe fn view(&self) -> View<'_, R> {
        // SAFETY: guaranteed by the caller.
        unsafe {
            View {
                x: self.x.get(),
                v: self.v.get(),
                wx: self.wx.get(),
                wv: self.wv.get(),
                wn: self.wn.get(),
                wa: self.wa.get(),
                ws: self.ws.get(),
                strain: self.strain.get(),
                ptr: self.ptr.get(),
                list: self.list.get(),
                h: self.h.get(),
                wh: self.wh.get(),
                fluid: self.fluid.get(),
                shift: &[],
                size: self.size,
                stride: self.stride as usize,
            }
        }
    }
}

/// Arguments of [`Force`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ForceArgs<R> {
    /// The particles and lists.
    pub pairs: Pairs<R>,
    /// The liquid.
    pub s: State,
    /// Gravity.
    pub g: V3,
    /// Output: accelerations.
    pub accel: Raw<V3>,
}

/// The acceleration of particle `i` without gravity; `lift` is the pressure
/// of the reference weight at the particle, for the shares of the walls
/// ([`sph::reference_pressure`]; zero where `wall` does nothing).
///
/// # Safety
/// As [`Entry::run`].
#[inline(always)]
unsafe fn force<R: PairReal>(
    i: usize,
    p: &Pairs<R>,
    s: &State,
    lift: R,
    mut wall: impl FnMut(usize, sph::Share<R>),
) -> [R; 3] {
    // SAFETY: guaranteed by the caller.
    unsafe {
        let view = p.view();
        let rho = R::from_f64(s.rho.get()[i]);
        let surface = s.flags.get()[i] & SURFACE != 0;
        let drift = s.drift.get()[i].map(R::from_f64);
        let riemann = p.riemann != 0;
        let c = &p.params;
        let mut a = sph::acceleration::<R, false>(
            riemann, i, c, &view, rho, surface, drift, lift, &mut wall,
        );
        let film = p.film.get();
        if !film.is_empty() {
            let tension = p.tension.at(!view.fluid.is_empty());
            let b = sph::film_pull::<R>(i, c, &view, film, p.curve.get(), rho, tension, |j, a| {
                wall(j, sph::Share::of_film(a, view.wn[j], view.wv[j]));
            });
            for d in 0..3 {
                a[d] += b[d];
            }
        }
        a
    }
}

/// Arguments of [`Strain`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct StrainArgs<R> {
    /// The particles and lists; without rates of strain.
    pub pairs: Pairs<R>,
    /// Output: rates of strain, two entries per particle.
    pub out: Raw<[R; 4]>,
}

entry2!(
    /// The rates of strain.
    Strain,
    StrainArgs,
    "strain_f32",
    "strain_f64",
    |i, a| {
        let view = a.pairs.view();
        let s = sph::strain_rate::<R, false>(i, &a.pairs.params, &view);
        *a.out.out().add(2 * i) = s[0];
        *a.out.out().add(2 * i + 1) = s[1];
    }
);

/// Arguments of [`Film`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct FilmArgs<R> {
    /// The particles and lists; without films.
    pub pairs: Pairs<R>,
    /// Output: the films.
    pub out: Raw<[R; 4]>,
}

entry2!(
    /// The films of the surface tension: at every particle of the surface
    /// a vector along the normal, and the weight of the particle in its
    /// first row.
    Film,
    FilmArgs,
    "film_f32",
    "film_f64",
    |i, a| {
        let view = a.pairs.view();
        let tension = a.pairs.tension.at(!view.fluid.is_empty());
        *a.out.out().add(i) = sph::film_of::<R>(i, &a.pairs.params, &view, tension);
    }
);

/// Arguments of [`Curve`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CurveArgs<R> {
    /// The particles and lists, with the films and without curvatures.
    pub pairs: Pairs<R>,
    /// Output: the curvatures and their weights.
    pub out: Raw<[R; 2]>,
}

entry2!(
    /// The curvatures of the surface from the films.
    Curve,
    CurveArgs,
    "curve_f32",
    "curve_f64",
    |i, a| {
        let view = a.pairs.view();
        let film = a.pairs.film.get();
        let tension = a.pairs.tension.at(!view.fluid.is_empty());
        *a.out.out().add(i) = sph::film_bend::<R>(i, &a.pairs.params, &view, film, tension);
    }
);

entry2!(
    /// The accelerations.
    Force,
    ForceArgs,
    "force_f32",
    "force_f64",
    |i, a| {
        let f = force::<R>(i, &a.pairs, &a.s, R::ZERO, |_, _| {});
        let heft = sph::heft_of(&a.pairs.params, &a.pairs.view(), i).to_f64();
        *a.accel.out().add(i) = [0, 1, 2].map(|d| f[d].to_f64() + a.g[d] * heft);
    }
);

/// Arguments of [`ForceTorque`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ForceTorqueArgs<R> {
    /// As for [`Force`], which this entry stands for.
    pub force: ForceArgs<R>,
    /// Mass of a particle.
    pub mass: f64,
    /// Point of the angular momentum of the liquid.
    pub about: V3,
    /// Output: the torque of every particle on all walls about `about`
    /// (three numbers, particle after particle).
    pub torque: Raw<f64>,
}

entry2!(
    /// [`Force`] with the torque of the liquid on the walls about a point,
    /// for the angular momentum of the liquid in the steps that do not
    /// sample the loads. The accelerations have the bits of [`Force`].
    ForceTorque,
    ForceTorqueArgs,
    "force_torque_f32",
    "force_torque_f64",
    |i, a| {
        let (f, x) = (&a.force, a.force.s.x.get());
        let lift = sph::reference_pressure(&f.pairs.params, f.g, x[i]);
        let m = mass(&f.s, i, a.mass);
        let mut sum = [0.0; 3];
        let out = force::<R>(i, &f.pairs, &f.s, lift, |_, share| {
            for d in 0..3 {
                sum[d] += -m * share.all[d].to_f64();
            }
        });
        let t = cross([0, 1, 2].map(|d| x[i][d] - a.about[d]), sum);
        for (d, v) in t.iter().enumerate() {
            // (the particle writes its own part)
            *a.torque.out().add(3 * i + d) = *v;
        }
        let heft = sph::heft_of(&f.pairs.params, &f.pairs.view(), i).to_f64();
        *f.accel.out().add(i) = [0, 1, 2].map(|d| out[d].to_f64() + f.g[d] * heft);
    }
);

/// Arguments of [`Kick`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct KickArgs<R> {
    /// The liquid; positions and velocities are written.
    pub s: State,
    /// Accelerations.
    pub accel: Raw<V3>,
    /// Time step.
    pub dt: f64,
    /// Output: velocities and volumes.
    pub pack: Packed<R>,
}

entry2!(
    /// Velocities a step on, positions the second half.
    Kick,
    KickArgs,
    "kick_f32",
    "kick_f64",
    |i, a| {
        let s = &a.s;
        let (mut x, mut v, w, g) = (s.x.read(i), s.v.read(i), s.drift.get()[i], a.accel.get()[i]);
        let half = 0.5 * a.dt;
        for d in 0..3 {
            v[d] += a.dt * g[d];
            x[d] += half * (v[d] + w[d]);
        }
        *s.x.out().add(i) = x;
        *s.v.out().add(i) = v;
        pack_v::<R>(&a.pack, s, i, v, s.rho.get()[i]);
    }
);

/// Arguments of [`Continuity`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ContinuityArgs<R> {
    /// The particles and lists.
    pub pairs: Pairs<R>,
    /// The liquid; densities, their rates, the flags and the shifting are
    /// written.
    pub s: State,
    /// Half the time step.
    pub half: f64,
    /// Reference density.
    pub rho0: f64,
    /// Dimensions of the case.
    pub dim: f64,
    /// Factor of the shifting; 0: none.
    pub gain: f64,
    /// Smoothing length that `gain` belongs to; it grows with that of the
    /// particle.
    pub h: f64,
    /// Largest velocity of the shifting.
    pub cap: f64,
    /// Density that every particle gets on top (a container full of liquid
    /// keeps its mean density).
    pub lift: f64,
    /// Density under the largest tension that the liquid bears.
    pub least: f64,
    /// The fluids of a run with several (then `pairs.fluid` is not empty),
    /// in place of `rho0` and `least`.
    pub kinds: Kinds,
}

entry2!(
    /// Rates and flags of the particles, their shifting, and the densities
    /// the second half.
    Continuity,
    ContinuityArgs,
    "continuity_f32",
    "continuity_f64",
    |i, a| {
        let (s, p) = (&a.s, &a.pairs);
        let view = p.view();
        let mut rho = s.rho.read(i);
        let flags = s.flags.read(i);
        let (rho0, least) = if view.fluid.is_empty() {
            (a.rho0, a.least)
        } else {
            let k = kind_of(flags);
            (a.kinds.rho0[k], a.kinds.least[k])
        };
        let r = <R as Real>::from_f64;
        let (riemann, shift) = (p.riemann != 0, a.gain != 0.0);
        let sums = sph::continuity::<R, false>(riemann, shift, i, &p.params, &view, r(rho));
        let mut rate = sums.rate.to_f64();
        let surface = sums.div_r < p.params.surface;
        // (under another fluid the surface is not free: its pressure is that
        // of the fluid above, and a drop in it is not on its own)
        let free = sums.bare < p.params.surface;
        let alone = sums.bare < r(0.25 * a.dim);
        let mut drift = [0.0; 3];
        if a.gain != 0.0 && sums.div_r > r(0.93 * a.dim) {
            let d = sums.drift.map(Real::to_f64);
            let sizes = s.h.get();
            let gain = if sizes.is_empty() {
                a.gain
            } else {
                a.gain * sizes[i] / a.h
            };
            let l = gain * math::sqrt(dot(d, d));
            if l > 0.0 {
                let share = a.cap / l;
                let share = if share < 1.0 { share } else { 1.0 };
                drift = d.map(|v| -gain * share * v);
            }
        }
        rho += a.half * rate + a.lift;
        if rho < least {
            rho = least;
        }
        // caught by walls (see `DensitySums::escape`)
        let escape = sums.escape.map(Real::to_f64);
        if dot(escape, escape) > 0.0 && rho > rho0 * sph::WALL_MOST {
            (rho, rate) = (rho0 * sph::WALL_MOST, 0.0);
            drift = escape.map(|v| a.cap * v);
        }
        if alone || (free && rho < rho0) {
            rho = rho0;
        }
        *s.rho.out().add(i) = rho;
        *s.rate.out().add(i) = rate;
        *s.drift.out().add(i) = drift;
        // (the fluid of the particle stays in its upper bits)
        *s.flags.out().add(i) = (flags & !(SURFACE | ALONE))
            | if surface { SURFACE } else { 0 }
            | if alone { ALONE } else { 0 };
    }
);

/// Arguments of [`Extremes`] and [`Totals`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ReduceArgs {
    /// The liquid.
    pub s: State,
    /// Accelerations.
    pub accel: Raw<V3>,
    /// Positions at the last list.
    pub listed: Raw<V3>,
    /// Gravity.
    pub g: V3,
    /// Output, per block.
    pub out: Raw<f64>,
    /// Reference densities of the fluids of a run with several, which
    /// [`Extremes`] takes off the densities it sums; all 0 with one fluid.
    pub rho0: [f64; KINDS],
}

entry!(
    /// The largest squares of every block: velocity, acceleration, shifting
    /// and way since the last list; and the sum of its densities.
    Extremes,
    ReduceArgs,
    "extremes",
    |b, a| {
        let (x, v, w) = (a.s.x.get(), a.s.v.get(), a.s.drift.get());
        let (g, l) = (a.accel.get(), a.listed.get());
        let (rho, flags) = (a.s.rho.get(), a.s.flags.get());
        let mut m = [0.0; 5];
        for i in b * BLOCK..((b + 1) * BLOCK).min(x.len()) {
            m[4] += rho[i] - a.rho0[kind_of(flags[i])];
            let d = [0, 1, 2].map(|d| x[i][d] - l[i][d]);
            let q = [dot(v[i], v[i]), dot(g[i], g[i]), dot(w[i], w[i]), dot(d, d)];
            for k in 0..4 {
                m[k] = worst(m[k], q[k]);
            }
        }
        for (k, m) in m.into_iter().enumerate() {
            *a.out.out().add(5 * b + k) = m;
        }
    }
);

entry!(
    /// The sums of v² and g·x (times the masses, where they differ) and the
    /// lowest and highest positions of every block.
    Totals,
    ReduceArgs,
    "totals",
    |b, a| {
        let (x, v) = (a.s.x.get(), a.s.v.get());
        let first = b * BLOCK;
        let [x0, y0, z0] = x[first];
        let mut m = [0.0, 0.0, x0, y0, z0, x0, y0, z0];
        for i in first..((b + 1) * BLOCK).min(x.len()) {
            if a.s.m.get().is_empty() {
                m[0] += dot(v[i], v[i]);
                m[1] += dot(a.g, x[i]);
            } else {
                m[0] += a.s.m.get()[i] * dot(v[i], v[i]);
                m[1] += a.s.m.get()[i] * dot(a.g, x[i]);
            }
            for d in 0..3 {
                m[2 + d] = m[2 + d].min_of(x[i][d]);
                m[5 + d] = m[5 + d].max_of(x[i][d]);
            }
        }
        for (k, m) in m.into_iter().enumerate() {
            *a.out.out().add(8 * b + k) = m;
        }
    }
);

/// Arguments of [`Loads`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct LoadArgs<R> {
    /// The particles and lists.
    pub pairs: Pairs<R>,
    /// The liquid.
    pub s: State,
    /// Walls the wall particles belong to.
    pub wall: Raw<u32>,
    /// The motions.
    pub poses: Raw<Pose>,
    /// Mass of a particle.
    pub mass: f64,
    /// Output: force and torque of every particle on every wall (six numbers
    /// for each wall, particle after particle).
    pub out: Raw<f64>,
    /// Gravity.
    pub g: V3,
    /// Output: the accelerations, as [`Force`] writes them; empty when only
    /// the loads are wanted.
    pub accel: Raw<V3>,
}

/// The share of a wall particle in the acceleration of a liquid particle of
/// the mass `mass`, as the load on its wall in kinds: `put(k, v)` adds `v`
/// to number `k` of the bin of the wall particle, of [`SHARES`] numbers:
/// force and torque (about the point the `lever` starts at) of the push of
/// the pressure (0 to 5), of its suction (6 to 11), of the friction (12 to
/// 17) and of the surface tension (18 to 23). The kinds add up to the whole
/// load but for the rounding.
#[inline(always)]
pub fn shares_of<R: Real>(
    share: &sph::Share<R>,
    mass: f64,
    lever: V3,
    mut put: impl FnMut(usize, f64),
) {
    let f = share.all.map(|v| -mass * v.to_f64());
    if share.film {
        let t = cross(lever, f);
        for d in 0..3 {
            put(18 + d, f[d]);
            put(21 + d, t[d]);
        }
        return;
    }
    let rub = share.rub.map(|v| -mass * v.to_f64());
    let press = [0, 1, 2].map(|d| f[d] - rub[d]);
    let (tp, tr) = (cross(lever, press), cross(lever, rub));
    let k = if share.pulls { 6 } else { 0 };
    for d in 0..3 {
        put(k + d, press[d]);
        put(k + 3 + d, tp[d]);
        put(12 + d, rub[d]);
        put(15 + d, tr[d]);
    }
}

/// The body of [`Loads`] for particle `i`; `part` gets every share of a
/// wall particle with the wall of that particle and the lever of the torque.
///
/// # Safety
/// As [`Entry::run`] of [`Loads`].
#[inline(always)]
unsafe fn loads_of<R: PairReal>(
    i: usize,
    a: &LoadArgs<R>,
    mut part: impl FnMut(usize, usize, &sph::Share<R>, V3),
) {
    // SAFETY: the caller keeps the rules of `Loads`.
    unsafe {
        let (wall, poses) = (a.wall.get(), a.poses.get());
        let (x, ptr) = (a.s.x.get(), a.pairs.ptr.get());
        let out = a.out.out().add(6 * poses.len() * i);
        for k in 0..6 * poses.len() {
            // (the particle writes its own part)
            *out.add(k) = 0.0;
        }
        let all = a.accel.len != 0;
        if !all && ptr[2 * i] == ptr[2 * i + 1] {
            return;
        }
        let lift = sph::reference_pressure(&a.pairs.params, a.g, x[i]);
        let f = force::<R>(i, &a.pairs, &a.s, lift, |j, share| {
            let m = (wall[j] & WALL) as usize;
            let f = share.all.map(|v| -mass(&a.s, i, a.mass) * v.to_f64());
            let lever = [0, 1, 2].map(|d| x[i][d] - poses[m].at[d]);
            let t = cross(lever, f);
            for d in 0..3 {
                // (m is a wall and the particle writes its own part)
                *out.add(6 * m + d) += f[d];
                *out.add(6 * m + 3 + d) += t[d];
            }
            part(j, m, &share, lever);
        });
        if all {
            let heft = sph::heft_of(&a.pairs.params, &a.pairs.view(), i).to_f64();
            *a.accel.out().add(i) = [0, 1, 2].map(|d| f[d].to_f64() + a.g[d] * heft);
        }
    }
}

// One thread for each particle, not for each block: it runs the whole pair
// sum of its particle, and threads of a GPU are slow one by one. With 64
// particles in each thread a sample of the loads cost milliseconds.
entry2!(
    /// The force and torque of every particle on every wall. With an array
    /// for them it writes the accelerations too and stands for [`Force`] in
    /// the steps that sample the loads: the pair sums are the same, so they
    /// are taken once.
    Loads,
    LoadArgs,
    "loads_f32",
    "loads_f64",
    |i, a| {
        loads_of::<R>(i, a, |_, _, _, _| {});
    }
);

/// Arguments of [`LoadParts`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct LoadPartArgs<R> {
    /// As for [`Loads`], which this entry stands for.
    pub loads: LoadArgs<R>,
    /// First bin and number of faces of every wall ([`bin_of`]).
    pub first: Raw<u32>,
    /// The particle of index 0: a launch takes a stretch of the particles.
    pub from: u64,
    /// Numbers of one particle in `bins`: [`SHARES`] for each bin, then the
    /// torque on all walls about `about`.
    pub width: u64,
    /// Point of the angular momentum of the liquid.
    pub about: V3,
    /// Output: the shares of the particles of this launch in the loads, by
    /// bins. Only the particles with a wall particle in their list write
    /// theirs ([`BinSum`] leaves the others out).
    pub bins: Raw<f64>,
}

entry2!(
    /// [`Loads`] for the particles from `from` on, with the shares of the
    /// loads by parts and faces of the walls and by kinds ([`shares_of`]).
    /// The loads and accelerations have the bits of [`Loads`].
    LoadParts,
    LoadPartArgs,
    "load_parts_f32",
    "load_parts_f64",
    |i, a| {
        let width = a.width as usize;
        let row = a.bins.out().add(width * i);
        let i = i + a.from as usize;
        let (l, first) = (&a.loads, a.first.get());
        let ptr = l.pairs.ptr.get();
        if ptr[2 * i] != ptr[2 * i + 1] {
            for k in 0..width {
                // (the particle writes its own part)
                *row.add(k) = 0.0;
            }
        }
        let (wall, x) = (l.wall.get(), l.s.x.get());
        let m_i = mass(&l.s, i, l.mass);
        let about = [0, 1, 2].map(|d| x[i][d] - a.about[d]);
        loads_of::<R>(i, l, |j, _, share, lever| {
            let to = row.add(SHARES * bin_of(first, wall[j], share.face));
            // (the particle writes its own part)
            shares_of(share, m_i, lever, |k, v| *to.add(k) += v);
            let f = share.all.map(|v| -m_i * v.to_f64());
            let t = cross(about, f);
            for (d, v) in t.iter().enumerate() {
                *row.add(width - 3 + d) += *v;
            }
        });
    }
);

/// Arguments of [`BinSum`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct BinSumArgs {
    /// The shares of a stretch of particles, as [`LoadParts`] writes them.
    pub bins: Raw<f64>,
    /// The lists of all particles: two numbers for each, equal when it has
    /// no wall particle in its list.
    pub ptr: Raw<u32>,
    /// The first particle of the stretch.
    pub from: u64,
    /// Numbers of one particle.
    pub width: u64,
    /// Output: their sums over every block of [`LOAD_BLOCK`] particles.
    pub out: Raw<f64>,
}

entry!(
    /// The shares of the loads, summed over blocks of particles: those of
    /// the particles with a wall particle in their list. One thread for
    /// every number of a block, so that on a GPU the threads of a group
    /// read numbers that lie side by side.
    BinSum,
    BinSumArgs,
    "bin_sum",
    |t, a| {
        let (bins, ptr) = (a.bins.get(), a.ptr.get());
        let (width, from) = (a.width as usize, a.from as usize);
        let (b, k) = (t / width, t % width);
        let mut sum = 0.0;
        for i in b * LOAD_BLOCK..((b + 1) * LOAD_BLOCK).min(bins.len() / width) {
            if ptr[2 * (from + i)] != ptr[2 * (from + i) + 1] {
                sum += bins[width * i + k];
            }
        }
        // (the thread writes its own sum)
        *a.out.out().add(t) = sum;
    }
);

/// Arguments of [`ColumnSum`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct ColumnSumArgs {
    /// Rows of `width` numbers.
    pub rows: Raw<f64>,
    /// Output: the sums of the columns; with `keep` the rows are added to
    /// the sums that stand there.
    pub out: Raw<f64>,
    /// Numbers of a row.
    pub width: u64,
    /// 1: add to the sums so far.
    pub keep: u64,
}

entry!(
    /// The sums of the columns of a table, row after row: with `keep` the
    /// sums do not depend on how the rows are spread over launches.
    ColumnSum,
    ColumnSumArgs,
    "column_sum",
    |k, a| {
        let rows = a.rows.get();
        let width = a.width as usize;
        let out = a.out.out().add(k);
        // (the column writes its own sum)
        let mut sum = if a.keep != 0 { *out } else { 0.0 };
        for r in 0..rows.len() / width {
            sum += rows[width * r + k];
        }
        *out = sum;
    }
);

/// Arguments of [`LoadSum`].
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct LoadSumArgs {
    /// Force and torque of every particle on every wall, as [`Loads`] writes
    /// them.
    pub shares: Raw<f64>,
    /// Output: their sums over every block of [`LOAD_BLOCK`] particles.
    pub out: Raw<f64>,
    /// Numbers of one particle: six for each wall.
    pub width: u32,
}

entry!(
    /// The loads on the walls, summed over blocks of particles.
    LoadSum,
    LoadSumArgs,
    "load_sum",
    |b, a| {
        let shares = a.shares.get();
        let width = a.width as usize;
        let out = a.out.out().add(width * b);
        for k in 0..width {
            let mut sum = 0.0;
            for i in b * LOAD_BLOCK..((b + 1) * LOAD_BLOCK).min(shares.len() / width) {
                sum += shares[width * i + k];
            }
            // (the block writes its own part)
            *out.add(k) = sum;
        }
    }
);

/// The names of all entries.
pub const NAMES: [&str; 41] = [
    Cells::NAME,
    Count::NAME,
    Order::NAME,
    BlockSum::NAME,
    BlockMax::NAME,
    Starts::NAME,
    SortWalls::NAME,
    Extremes::NAME,
    Totals::NAME,
    LoadSum::NAME,
    BinSum::NAME,
    ColumnSum::NAME,
    Lead::NAME,
    Sort::<f32>::TEXT,
    PlaceWalls::<f32>::TEXT,
    Reaches::<f32>::TEXT,
    List::<f32>::TEXT,
    Half::<f32>::TEXT,
    Strain::<f32>::TEXT,
    Film::<f32>::TEXT,
    Curve::<f32>::TEXT,
    Force::<f32>::TEXT,
    ForceTorque::<f32>::TEXT,
    Kick::<f32>::TEXT,
    Continuity::<f32>::TEXT,
    Loads::<f32>::TEXT,
    LoadParts::<f32>::TEXT,
    Sort::<f64>::TEXT,
    PlaceWalls::<f64>::TEXT,
    Reaches::<f64>::TEXT,
    List::<f64>::TEXT,
    Half::<f64>::TEXT,
    Strain::<f64>::TEXT,
    Film::<f64>::TEXT,
    Curve::<f64>::TEXT,
    Force::<f64>::TEXT,
    ForceTorque::<f64>::TEXT,
    Kick::<f64>::TEXT,
    Continuity::<f64>::TEXT,
    Loads::<f64>::TEXT,
    LoadParts::<f64>::TEXT,
];

/// A value that a device array may hold: its bytes can be copied to and
/// from the device.
///
/// # Safety
/// The type has no padding and every pattern of bytes is a value of it.
pub unsafe trait Plain: Copy + Default + Send + Sync + 'static {}
// SAFETY: plain numbers.
unsafe impl Plain for f64 {}
// SAFETY: plain numbers.
unsafe impl Plain for f32 {}
// SAFETY: plain numbers.
unsafe impl Plain for u32 {}
// SAFETY: three plain numbers.
unsafe impl Plain for V3 {}
// SAFETY: 25 f64 and a u64 without padding.
unsafe impl Plain for Pose {}
// SAFETY: four plain numbers.
unsafe impl<R: PairReal> Plain for [R; 4] {}
// SAFETY: two plain numbers.
unsafe impl<R: PairReal> Plain for [R; 2] {}

/// The bytes of an array.
pub fn bytes<T: Plain>(v: &[T]) -> &[u8] {
    // SAFETY: `Plain` has no padding; the slice borrows `v`.
    unsafe { core::slice::from_raw_parts(v.as_ptr().cast(), core::mem::size_of_val(v)) }
}

/// The bytes of an array for writing.
pub fn bytes_mut<T: Plain>(v: &mut [T]) -> &mut [u8] {
    // SAFETY: every pattern of bytes is a value of `Plain`; the slice
    // borrows `v`.
    unsafe { core::slice::from_raw_parts_mut(v.as_mut_ptr().cast(), core::mem::size_of_val(v)) }
}
