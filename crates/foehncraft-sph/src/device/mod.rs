//! The particle solver on a GPU (step 40, stage S2): the driver of the
//! launch entries `foehncraft_kernels::sph_step`. All particles stay on the
//! device; a step reads back the largest speed, acceleration and way of the
//! blocks, a new neighbour list the number of particles of blocks of cells.
//!
//! The entries run the pair sums of the CPU solver in the order of the
//! lists, not in vector lanes: the results agree to rounding. NVIDIA and
//! AMD GPUs give the same bits as the entries on the CPU (`cpu-kernels`).

pub mod cpu;

use crate::case::{Backend, Case};
use crate::fill::Start;
use crate::restart::{Checkpoint, Head};
use crate::solve::{Frame, Load, Monitor, Motion, SKIN, Solver, Stepper, Timings};
use crate::{Error, codes};
use foehncraft_kernels::entry::{Entry, Raw};
use foehncraft_kernels::sph::{PairReal, Params};
use foehncraft_kernels::sph_step::{self as k, BLOCK, LOAD_BLOCK, Plain, Pose};
use std::marker::PhantomData;
use std::path::Path;
use std::time::Instant;

/// A device array: its number in the executor and its address.
#[derive(Debug, Clone, Copy)]
pub struct Buf {
    /// Number in the executor.
    pub index: usize,
    /// Address of the first byte.
    pub address: u64,
}

/// Where the entries run.
pub trait Exec {
    /// Description of the device.
    fn device(&self) -> String;
    /// A new array of zero bytes, aligned for f64.
    fn alloc(&mut self, bytes: usize) -> Result<Buf, String>;
    /// Copies bytes to the start of an array.
    fn upload(&mut self, b: Buf, v: &[u8]) -> Result<(), String>;
    /// Copies the first bytes of an array.
    fn download(&mut self, b: Buf, v: &mut [u8]) -> Result<(), String>;
    /// Runs the body of `K` for the indices `0..n`.
    fn launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<(), String>;
}

/// A device array of `T`.
struct Array<T> {
    buf: Buf,
    t: PhantomData<T>,
}

impl<T> Clone for Array<T> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<T> Copy for Array<T> {}

impl<T: Plain> Array<T> {
    /// Zeros.
    fn new(e: &mut impl Exec, n: usize) -> Result<Self, Error> {
        Ok(Self {
            buf: e.alloc(n * size_of::<T>()).map_err(device)?,
            t: PhantomData,
        })
    }

    fn of(e: &mut impl Exec, v: &[T]) -> Result<Self, Error> {
        let a = Self::new(e, v.len())?;
        a.set(e, v)?;
        Ok(a)
    }

    fn set(self, e: &mut impl Exec, v: &[T]) -> Result<(), Error> {
        if v.is_empty() {
            return Ok(());
        }
        e.upload(self.buf, k::bytes(v)).map_err(device)
    }

    fn get(self, e: &mut impl Exec, n: usize) -> Result<Vec<T>, Error> {
        let mut v = vec![T::default(); n];
        if n > 0 {
            e.download(self.buf, k::bytes_mut(&mut v)).map_err(device)?;
        }
        Ok(v)
    }

    /// The first `n` entries for an argument block.
    fn raw(self, n: usize) -> Raw<T> {
        Raw::new(self.buf.address, n)
    }
}

fn device(e: String) -> Error {
    Error::new(codes::DEVICE, format!("the GPU: {e}"))
}

/// The arrays of the liquid.
#[derive(Clone, Copy)]
struct Liquid {
    x: Array<[f64; 3]>,
    v: Array<[f64; 3]>,
    drift: Array<[f64; 3]>,
    rho: Array<f64>,
    rate: Array<f64>,
    flags: Array<u32>,
    id: Array<u32>,
    cell: Array<u32>,
}

impl Liquid {
    fn new(e: &mut impl Exec, n: usize) -> Result<Self, Error> {
        Ok(Self {
            x: Array::new(e, n)?,
            v: Array::new(e, n)?,
            drift: Array::new(e, n)?,
            rho: Array::new(e, n)?,
            rate: Array::new(e, n)?,
            flags: Array::new(e, n)?,
            id: Array::new(e, n)?,
            cell: Array::new(e, n)?,
        })
    }

    fn state(&self, n: usize) -> k::State {
        k::State {
            x: self.x.raw(n),
            v: self.v.raw(n),
            drift: self.drift.raw(n),
            rho: self.rho.raw(n),
            rate: self.rate.raw(n),
            flags: self.flags.raw(n),
            id: self.id.raw(n),
            cell: self.cell.raw(n),
        }
    }
}

/// The arrays of the walls at rest.
#[derive(Clone, Copy)]
struct Walls {
    x0: Array<[f64; 3]>,
    n0: Array<[f64; 3]>,
    depth: Array<f64>,
    wall: Array<u32>,
    cell: Array<u32>,
}

impl Walls {
    fn state(&self, n: usize) -> k::WallState {
        k::WallState {
            x0: self.x0.raw(n),
            n0: self.n0.raw(n),
            depth: self.depth.raw(n),
            wall: self.wall.raw(n),
            cell: self.cell.raw(n),
        }
    }
}

/// The entries of a precision of the pair sums.
pub trait Kernels: PairReal {
    /// See [`k::Sort`].
    type Sort: Entry<Args = k::SortArgs<Self>>;
    /// See [`k::PlaceWalls`].
    type PlaceWalls: Entry<Args = k::WallArgs<Self>>;
    /// See [`k::List`].
    type List: Entry<Args = k::ListArgs<Self>>;
    /// See [`k::Half`].
    type Half: Entry<Args = k::HalfArgs<Self>>;
    /// See [`k::Strain`].
    type Strain: Entry<Args = k::StrainArgs<Self>>;
    /// See [`k::Force`].
    type Force: Entry<Args = k::ForceArgs<Self>>;
    /// See [`k::Kick`].
    type Kick: Entry<Args = k::KickArgs<Self>>;
    /// See [`k::Continuity`].
    type Continuity: Entry<Args = k::ContinuityArgs<Self>>;
    /// See [`k::Loads`].
    type Loads: Entry<Args = k::LoadArgs<Self>>;
}

macro_rules! kernels {
    ($($r:ty),*) => {$(
        impl Kernels for $r {
            type Sort = k::Sort<$r>;
            type PlaceWalls = k::PlaceWalls<$r>;
            type List = k::List<$r>;
            type Half = k::Half<$r>;
            type Strain = k::Strain<$r>;
            type Force = k::Force<$r>;
            type Kick = k::Kick<$r>;
            type Continuity = k::Continuity<$r>;
            type Loads = k::Loads<$r>;
        }
    )*};
}
kernels!(f32, f64);

/// The solver on a device.
pub struct DeviceSolver<R: Kernels, E: Exec> {
    e: E,
    grid: k::Cube,
    cells: usize,
    params: Params<R>,
    motions: Vec<Motion>,
    /// Liquid particles now, and at the start (the length of the arrays).
    n: usize,
    room: usize,
    /// Wall particles.
    nw: usize,
    /// The liquid, and the arrays the next order goes to.
    liquid: [Liquid; 2],
    walls: [Walls; 2],
    start: [Array<u32>; 2],
    wall_start: [Array<u32>; 2],
    /// Particles of every cell; its block sums; the sums before a block.
    count: Array<u32>,
    sums: Array<u32>,
    base: Array<u32>,
    order: Array<u32>,
    wall_order: Array<u32>,
    listed: Array<[f64; 3]>,
    accel: Array<[f64; 3]>,
    px: Array<[R; 4]>,
    pv: Array<[R; 4]>,
    wall_x: Array<[f64; 3]>,
    wx: Array<[R; 4]>,
    wv: Array<[R; 4]>,
    wn: Array<[R; 4]>,
    wa: Array<[R; 4]>,
    /// Angular velocities of the walls and rates of strain (empty without
    /// the viscous force from gradients).
    ws: Array<[R; 4]>,
    strain: Array<[R; 4]>,
    poses: Array<Pose>,
    ptr: Array<u32>,
    list: Array<u32>,
    /// Entries a list can hold.
    width: usize,
    extremes: Array<f64>,
    totals: Array<f64>,
    loads: Array<f64>,
    dim: usize,
    mass: f64,
    volume: f64,
    rho0: f64,
    c0: f64,
    riemann: bool,
    stress: bool,
    shifting: bool,
    limits: crate::solve::Limits,
    gravity: [f64; 3],
    listed_at: f64,
    /// Largest way of a particle since the last list.
    gone: f64,
    time: f64,
    step: usize,
    lost: usize,
    built: usize,
    seconds: Timings,
}

impl<R: Kernels, E: Exec> DeviceSolver<R, E> {
    /// The solver at the start of a case. The CPU solver makes the first
    /// order of the particles.
    pub fn new(mut e: E, c: &Case, start: Start, from: Option<Checkpoint>) -> Result<Self, Error> {
        let h = Solver::<R>::new(c, start, from)?;
        let (l, w) = (&h.liquid, &h.walls);
        let (n, nw) = (l.x.len(), w.x0.len());
        let grid = k::Cube {
            origin: h.grid.origin,
            size: h.grid.size,
            dims: h.grid.dims.map(|d| d as u32),
            dim: h.dim as u32,
        };
        let cells = h.grid.len();
        let e_ = &mut e;
        let liquid = [Liquid::new(e_, n)?, Liquid::new(e_, n)?];
        let a = &liquid[0];
        a.x.set(e_, &l.x)?;
        a.v.set(e_, &l.v)?;
        a.drift.set(e_, &l.drift)?;
        a.rho.set(e_, &l.rho)?;
        a.rate.set(e_, &l.rate)?;
        a.flags.set(e_, &l.flags())?;
        a.id.set(e_, &l.id)?;
        a.cell.set(e_, &l.cell)?;
        let mut wall_state = || -> Result<Walls, Error> {
            Ok(Walls {
                x0: Array::of(e_, &w.x0)?,
                n0: Array::of(e_, &w.n0)?,
                depth: Array::of(e_, &w.depth)?,
                wall: Array::of(e_, &w.wall)?,
                cell: Array::of(
                    e_,
                    &w.centre
                        .iter()
                        .map(|x| grid.nearest(*x))
                        .collect::<Vec<_>>(),
                )?,
            })
        };
        let walls = [wall_state()?, wall_state()?];
        let blocks = (cells + 1).div_ceil(BLOCK);
        let width = if h.dim == 2 { 64 } else { 192 };
        let mut s = Self {
            grid,
            cells,
            params: h.params,
            n,
            room: n,
            nw,
            liquid,
            walls,
            start: [Array::of(e_, &h.liquid.start)?, Array::new(e_, cells + 1)?],
            wall_start: [Array::of(e_, &w.start)?, Array::new(e_, cells + 1)?],
            count: Array::new(e_, cells)?,
            sums: Array::new(e_, blocks.max((2 * n).div_ceil(BLOCK)))?,
            base: Array::new(e_, blocks)?,
            order: Array::new(e_, n)?,
            wall_order: Array::new(e_, nw)?,
            listed: Array::of(e_, &h.listed)?,
            accel: Array::new(e_, n)?,
            // (for the lists; every step packs the positions anew)
            px: Array::of(e_, &h.listed_offsets())?,
            pv: Array::of(e_, &h.pack.v)?,
            wall_x: Array::new(e_, nw)?,
            wx: Array::new(e_, nw)?,
            wv: Array::new(e_, nw)?,
            wn: Array::new(e_, nw)?,
            wa: Array::new(e_, nw)?,
            ws: Array::new(e_, if h.stress { nw } else { 0 })?,
            strain: Array::new(e_, if h.stress { 2 * n } else { 0 })?,
            poses: Array::new(e_, h.motions.len())?,
            ptr: Array::new(e_, 2 * n)?,
            list: Array::new(e_, width * n)?,
            width,
            extremes: Array::new(e_, 4 * n.div_ceil(BLOCK))?,
            totals: Array::new(e_, 8 * n.div_ceil(BLOCK))?,
            loads: Array::new(e_, 6 * h.motions.len() * n.div_ceil(LOAD_BLOCK))?,
            dim: h.dim,
            mass: h.mass,
            volume: h.volume,
            rho0: h.rho0,
            c0: h.c0,
            riemann: h.riemann,
            stress: h.stress,
            shifting: h.shifting,
            limits: h.limits,
            gravity: h.gravity,
            listed_at: h.listed_at,
            gone: h.gone(),
            time: h.listed_at,
            step: h.step,
            lost: h.lost,
            built: h.built - 1,
            seconds: Timings::default(),
            motions: h.motions,
            e,
        };
        s.place_walls()?;
        s.build_lists()?;
        s.time = h.time;
        Ok(s)
    }

    /// Description of the device.
    pub fn device(&self) -> String {
        self.e.device()
    }

    fn launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<(), Error> {
        if n == 0 {
            return Ok(());
        }
        self.e.launch::<K>(n, a).map_err(device)
    }

    fn packed(&self) -> k::Packed<R> {
        k::Packed {
            x: self.px.raw(self.n),
            v: self.pv.raw(self.n),
            c2: self.c0 * self.c0,
            rho0: self.rho0,
            mass: self.mass,
        }
    }

    fn pairs(&self) -> k::Pairs<R> {
        k::Pairs {
            params: self.params,
            x: self.px.raw(self.n),
            v: self.pv.raw(self.n),
            wx: self.wx.raw(self.nw),
            wv: self.wv.raw(self.nw),
            wn: self.wn.raw(self.nw),
            wa: self.wa.raw(self.nw),
            ws: self.ws.raw(if self.stress { self.nw } else { 0 }),
            strain: self.strain.raw(if self.stress { 2 * self.n } else { 0 }),
            ptr: self.ptr.raw(2 * self.n),
            list: self.list.raw(self.width * self.room),
            size: R::from_f64(self.grid.size),
            stride: self.room as u64,
            riemann: u64::from(self.riemann),
        }
    }

    /// Puts the walls where they stand at the time.
    fn place_walls(&mut self) -> Result<(), Error> {
        let t = self.time;
        let poses: Vec<Pose> = self.motions.iter().map(|m| m.pose(t)).collect();
        self.poses.set(&mut self.e, &poses)?;
        let nw = self.nw;
        let a = k::WallArgs {
            grid: self.grid,
            walls: self.walls[0].state(nw),
            poses: self.poses.raw(poses.len()),
            volume: self.volume,
            x: self.wall_x.raw(nw),
            wx: self.wx.raw(nw),
            wv: self.wv.raw(nw),
            wn: self.wn.raw(nw),
            wa: self.wa.raw(nw),
            ws: self.ws.raw(if self.stress { nw } else { 0 }),
        };
        self.launch::<R::PlaceWalls>(nw, &a)
    }

    /// The new order of points whose new cells are `cell`: into `order` and
    /// `start[1]`; the number of points inside the grid.
    fn sort(
        &mut self,
        n: usize,
        cell: Raw<u32>,
        start: [Array<u32>; 2],
        order: Array<u32>,
    ) -> Result<usize, Error> {
        let cells = self.cells;
        let mut a = k::BinArgs {
            grid: self.grid,
            old: start[0].raw(cells + 1),
            cell,
            start: start[1].raw(cells + 1),
            out: self.count.raw(cells),
        };
        self.launch::<k::Count>(cells, &a)?;
        let blocks = cells.div_ceil(BLOCK);
        let mut b = k::BlockArgs {
            x: self.count.raw(cells),
            base: Raw::EMPTY,
            out: self.sums.raw(blocks),
        };
        self.launch::<k::BlockSum>(blocks, &b)?;
        let mut total = 0;
        let mut base = Vec::with_capacity(blocks + 1);
        for s in self.sums.get(&mut self.e, blocks)? {
            base.push(total);
            total += s;
        }
        // (the sum of all has a block of its own when the last one is full)
        base.push(total);
        let blocks = (cells + 1).div_ceil(BLOCK);
        self.base.set(&mut self.e, &base[..blocks])?;
        b.base = self.base.raw(blocks);
        b.out = start[1].raw(cells + 1);
        self.launch::<k::Starts>(blocks, &b)?;
        a.out = order.raw(n);
        self.launch::<k::Order>(cells, &a)?;
        Ok(total as usize)
    }

    /// Sorts the particles into their cells and builds the lists.
    fn rebuild(&mut self) -> Result<(), Error> {
        let t0 = Instant::now();
        let n = self.n;
        // the new cells go to the spare array of the liquid
        let cell = self.liquid[1].cell.raw(n);
        let a = k::CellsArgs {
            grid: self.grid,
            x: self.liquid[0].x.raw(n),
            clamp: 0,
            cell,
        };
        self.launch::<k::Cells>(n, &a)?;
        let kept = self.sort(n, cell, self.start, self.order)?;
        let mut from = self.liquid[0].state(n);
        from.cell = cell;
        // the sorted cells go where the old ones are
        let mut to = self.liquid[1].state(kept);
        to.cell = self.liquid[0].cell.raw(kept);
        self.lost += n - kept;
        self.n = kept;
        let a = k::SortArgs {
            grid: self.grid,
            from,
            to,
            order: self.order.raw(kept),
            listed: self.listed.raw(kept),
            pack: self.packed(),
        };
        self.launch::<R::Sort>(kept, &a)?;
        self.liquid.swap(0, 1);
        let (l, r) = self.liquid.split_at_mut(1);
        std::mem::swap(&mut l[0].cell, &mut r[0].cell);
        self.start.swap(0, 1);

        if self.motions.iter().any(Motion::moves) {
            self.place_walls()?;
            let nw = self.nw;
            let cell = self.walls[1].cell.raw(nw);
            let a = k::CellsArgs {
                grid: self.grid,
                x: self.wall_x.raw(nw),
                clamp: 1,
                cell,
            };
            self.launch::<k::Cells>(nw, &a)?;
            self.sort(nw, cell, self.wall_start, self.wall_order)?;
            let mut from = self.walls[0].state(nw);
            from.cell = cell;
            let mut to = self.walls[1].state(nw);
            to.cell = self.walls[0].cell.raw(nw);
            let a = k::SortWallsArgs {
                from,
                to,
                order: self.wall_order.raw(nw),
            };
            self.launch::<k::SortWalls>(nw, &a)?;
            self.walls.swap(0, 1);
            let (l, r) = self.walls.split_at_mut(1);
            std::mem::swap(&mut l[0].cell, &mut r[0].cell);
            self.wall_start.swap(0, 1);
            self.place_walls()?;
        }
        self.listed_at = self.time;
        self.build_lists()?;
        self.seconds.lists += t0.elapsed().as_secs_f64();
        Ok(())
    }

    /// Builds the lists of the sorted particles, again with more room when
    /// one is too long.
    fn build_lists(&mut self) -> Result<(), Error> {
        let n = self.n;
        loop {
            let a = k::ListArgs {
                grid: self.grid,
                cell: self.liquid[0].cell.raw(n),
                start: self.start[0].raw(self.cells + 1),
                wall_start: self.wall_start[0].raw(if self.nw > 0 { self.cells + 1 } else { 0 }),
                x: self.px.raw(n),
                wx: self.wx.raw(self.nw),
                stride: self.room as u64,
                room: self.width as u64,
                ptr: self.ptr.raw(2 * n),
                list: self.list.raw(self.width * self.room),
            };
            self.launch::<R::List>(n, &a)?;
            let blocks = (2 * n).div_ceil(BLOCK);
            let b = k::BlockArgs {
                x: self.ptr.raw(2 * n),
                base: Raw::EMPTY,
                out: self.sums.raw(blocks),
            };
            self.launch::<k::BlockMax>(blocks, &b)?;
            let sums = self.sums.get(&mut self.e, blocks)?;
            let longest = sums.into_iter().max().unwrap_or(0) as usize;
            if longest <= self.width {
                break;
            }
            self.width = longest + longest / 4;
            self.list = Array::new(&mut self.e, self.width * self.room)?;
        }
        self.built += 1;
        Ok(())
    }

    fn reduce_args(&self, out: Array<f64>, len: usize) -> k::ReduceArgs {
        k::ReduceArgs {
            s: self.liquid[0].state(self.n),
            accel: self.accel.raw(self.n),
            listed: self.listed.raw(self.n),
            g: self.gravity,
            out: out.raw(len),
        }
    }

    /// The largest speed, acceleration, shifting and way since the list.
    fn extremes(&mut self) -> Result<[f64; 4], Error> {
        let blocks = self.n.div_ceil(BLOCK);
        let a = self.reduce_args(self.extremes, 4 * blocks);
        self.launch::<k::Extremes>(blocks, &a)?;
        let v = self.extremes.get(&mut self.e, 4 * blocks)?;
        let mut m = [0.0_f64; 4];
        for q in v.as_chunks::<4>().0 {
            for (m, q) in m.iter_mut().zip(q) {
                if *q > *m || q.is_nan() {
                    *m = *q;
                }
            }
        }
        Ok(m.map(foehncraft_core::math::sqrt))
    }

    fn step(&mut self) -> Result<f64, Error> {
        let lim = self.limits;
        let dt = lim.time_step();
        let way = lim.way(dt);
        let gone = self.gone.max(lim.wall_speed * (self.time - self.listed_at));
        if gone + way > 0.5 * SKIN * lim.h {
            self.rebuild()?;
        }
        let t0 = Instant::now();
        let n = self.n;
        let half = 0.5 * dt;
        let s = self.liquid[0].state(n);
        let pack = self.packed();
        let grid = self.grid;
        self.launch::<R::Half>(
            n,
            &k::HalfArgs {
                grid,
                s,
                half,
                pack,
            },
        )?;
        self.time += half;
        if self.motions.iter().any(Motion::moves) {
            self.place_walls()?;
        }
        let pairs = self.pairs();
        if self.stress {
            let a = k::StrainArgs {
                pairs: k::Pairs {
                    strain: Raw::EMPTY,
                    ..pairs
                },
                out: pairs.strain,
            };
            self.launch::<R::Strain>(n, &a)?;
        }
        let accel = self.accel.raw(n);
        let g = self.gravity;
        self.launch::<R::Force>(n, &k::ForceArgs { pairs, s, g, accel })?;
        self.launch::<R::Kick>(n, &k::KickArgs { s, accel, dt, pack })?;
        self.time += half;
        let (gain, cap) = lim.shifting();
        let a = k::ContinuityArgs {
            pairs,
            s,
            half,
            rho0: self.rho0,
            dim: self.dim as f64,
            gain: if self.shifting { gain } else { 0.0 },
            cap,
        };
        self.launch::<R::Continuity>(n, &a)?;
        let [speed, accel, drift, gone] = self.extremes()?;
        self.limits.max_speed = speed;
        self.limits.max_accel = accel;
        self.limits.max_drift = drift;
        self.gone = gone;
        self.step += 1;
        self.seconds.pairs += t0.elapsed().as_secs_f64();
        self.limits.check(self.step, self.time)?;
        Ok(dt)
    }

    fn wall_loads(&mut self) -> Result<Vec<Load>, Error> {
        let (n, walls) = (self.n, self.motions.len());
        let mut sum = vec![Load::default(); walls];
        if walls == 0 {
            return Ok(sum);
        }
        let t = self.time;
        let poses: Vec<Pose> = self.motions.iter().map(|m| m.pose(t)).collect();
        self.poses.set(&mut self.e, &poses)?;
        let blocks = n.div_ceil(LOAD_BLOCK);
        let len = 6 * walls * blocks;
        let a = k::LoadArgs {
            pairs: self.pairs(),
            s: self.liquid[0].state(n),
            wall: self.walls[0].wall.raw(self.nw),
            poses: self.poses.raw(walls),
            mass: self.mass,
            out: self.loads.raw(len),
        };
        self.launch::<R::Loads>(blocks, &a)?;
        for part in self.loads.get(&mut self.e, len)?.chunks_exact(6 * walls) {
            for (s, p) in sum.iter_mut().zip(part.as_chunks::<6>().0) {
                for d in 0..3 {
                    s.force[d] += p[d];
                    s.torque[d] += p[3 + d];
                }
            }
        }
        Ok(sum)
    }
}

impl<R: Kernels, E: Exec> Stepper for DeviceSolver<R, E> {
    fn advance(&mut self) -> Result<f64, Error> {
        self.step()
    }

    fn monitor(&mut self, dt: f64) -> Result<Monitor, Error> {
        let blocks = self.n.div_ceil(BLOCK);
        let a = self.reduce_args(self.totals, 8 * blocks);
        self.launch::<k::Totals>(blocks, &a)?;
        let mut sums = [0.0; 2];
        let mut lower = [f64::INFINITY; 3];
        let mut upper = [f64::NEG_INFINITY; 3];
        for q in self.totals.get(&mut self.e, 8 * blocks)?.as_chunks::<8>().0 {
            sums[0] += q[0];
            sums[1] += q[1];
            for d in 0..3 {
                lower[d] = lower[d].min(q[2 + d]);
                upper[d] = upper[d].max(q[5 + d]);
            }
        }
        Ok(Monitor {
            step: self.step,
            time: self.time,
            dt,
            particles: self.n,
            kinetic: 0.5 * self.mass * sums[0],
            potential: -self.mass * sums[1],
            max_speed: self.limits.max_speed,
            lower,
            upper,
            loads: self.wall_loads()?,
        })
    }

    fn frame(&mut self, walls: bool) -> Result<Frame, Error> {
        let n = self.n;
        let l = self.liquid[0];
        let e = &mut self.e;
        let c2 = self.c0 * self.c0;
        let rho = l.rho.get(e, n)?;
        let mut f = Frame {
            step: self.step,
            time: self.time,
            x: l.x.get(e, n)?,
            v: l.v.get(e, n)?,
            p: rho.iter().map(|r| c2 * (r - self.rho0)).collect(),
            rho,
            surface: l
                .flags
                .get(e, n)?
                .into_iter()
                .map(|f| f & k::SURFACE != 0)
                .collect(),
            id: l.id.get(e, n)?,
            wall: vec![0; n],
            liquid: n,
        };
        if walls {
            let nw = self.nw;
            f.x.extend(self.wall_x.get(e, nw)?);
            let v = self.wv.get(e, nw)?;
            f.v.extend(v.iter().map(|v| [0, 1, 2].map(|d| v[d].to_f64())));
            f.wall.extend(self.walls[0].wall.get(e, nw)?);
            f.p.resize(n + nw, 0.0);
            f.rho.resize(n + nw, self.rho0);
            f.surface.resize(n + nw, false);
            f.id.extend((0..nw).map(|i| (n + i) as u32));
        }
        Ok(f)
    }

    fn checkpoint(&mut self) -> Result<Checkpoint, Error> {
        let (n, nw) = (self.n, self.nw);
        let (l, w) = (self.liquid[0], self.walls[0]);
        let m = &self.limits;
        let head = Head {
            step: self.step,
            time: self.time,
            listed_at: self.listed_at,
            lost: self.lost,
            lists: self.built,
            largest: [m.max_speed, m.max_accel, m.max_drift],
            sound_speed: self.c0,
            density: self.rho0,
            dimension: self.dim,
            spacing: m.spacing,
            smoothing_length: m.h,
            walls: vec![String::new(); self.motions.len()],
            particles: n,
            wall_particles: nw,
        };
        let e = &mut self.e;
        Ok(Checkpoint {
            head,
            x: l.x.get(e, n)?,
            listed: self.listed.get(e, n)?,
            v: l.v.get(e, n)?,
            drift: l.drift.get(e, n)?,
            rho: l.rho.get(e, n)?,
            rate: l.rate.get(e, n)?,
            flags: l.flags.get(e, n)?,
            id: l.id.get(e, n)?,
            wall_x: w.x0.get(e, nw)?,
            wall_n: w.n0.get(e, nw)?,
            wall_depth: w.depth.get(e, nw)?,
            wall: w.wall.get(e, nw)?,
        })
    }

    fn len(&self) -> usize {
        self.n
    }

    fn at(&self) -> (usize, f64) {
        (self.step, self.time)
    }

    fn numbers(&mut self) -> Result<crate::solve::Numbers, Error> {
        let n = self.n;
        let ptr = self.ptr.get(&mut self.e, 2 * n)?;
        let all: f64 = ptr.as_chunks::<2>().0.iter().map(|p| f64::from(p[1])).sum();
        Ok(crate::solve::Numbers {
            lost: self.lost,
            lists: self.built,
            sound_speed: self.c0,
            neighbours: all / n.max(1) as f64,
            seconds: self.seconds,
            device: self.e.device(),
        })
    }
}

/// Makes the solver of a case on a GPU with the kernel module at a path.
pub type GpuFactory =
    fn(&Case, Start, Option<Checkpoint>, &Path) -> Result<Box<dyn Stepper>, Error>;

static GPU: std::sync::Mutex<Vec<(&'static str, GpuFactory)>> = std::sync::Mutex::new(Vec::new());

/// Registers a GPU backend of this build under `name` (`cuda`, `hip`);
/// called once per vendor by `foehncraft_cuda::register` and
/// `foehncraft_hip::register`. A second registration of a name is ignored.
pub fn register_gpu(name: &'static str, f: GpuFactory) {
    let mut g = GPU.lock().unwrap_or_else(|e| e.into_inner());
    if !g.iter().any(|(n, _)| *n == name) {
        g.push((name, f));
    }
}

/// The solver of a case with its pair sums in the precision of the case.
pub fn on<E: Exec + 'static>(
    e: E,
    c: &Case,
    start: Start,
    from: Option<Checkpoint>,
) -> Result<Box<dyn Stepper>, Error> {
    Ok(match c.sph.precision {
        crate::case::Precision::F32 => Box::new(DeviceSolver::<f32, E>::new(e, c, start, from)?),
        crate::case::Precision::F64 => Box::new(DeviceSolver::<f64, E>::new(e, c, start, from)?),
    })
}

/// The solver of a case on the device `run.backend` of the case.
pub(crate) fn create(
    c: &Case,
    start: Start,
    from: Option<Checkpoint>,
) -> Result<Box<dyn Stepper>, Error> {
    let name = match c.run.backend {
        Backend::Cpu | Backend::CpuKernels => return on(cpu::CpuExec::default(), c, start, from),
        Backend::Cuda => "cuda",
        Backend::Hip => "hip",
    };
    let f = GPU
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .iter()
        .find(|g| g.0 == name)
        .map(|g| g.1);
    match f {
        Some(f) => f(c, start, from, &c.run.rust_ptx),
        None => Err(Error::new(
            codes::DEVICE,
            format!(
                "`run.backend = \"{name}\"`: this foehn is built without it (cargo build --release --features {name})"
            ),
        )),
    }
}
