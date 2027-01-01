//! The particle solver on a GPU (step 40, stage S2): the driver of the
//! launch entries `foehncraft_kernels::sph_step`. All particles stay on the
//! device; a step reads back the largest speed, acceleration and way of the
//! blocks, a new neighbour list the number of particles of blocks of cells.
//!
//! The entries run the pair sums of the CPU solver in the order of the
//! lists, not in vector lanes: the results agree to rounding. NVIDIA and
//! AMD GPUs give the same bits as the entries on the CPU (`cpu-kernels`).

pub mod cpu;

use crate::adapt::{Counts, Field};
use crate::case::{Backend, Case, ViscousSpec};
use crate::fill::Start;
use crate::grid::Grid;
use crate::nozzle::{Nozzles, Poured};
use crate::restart::{Checkpoint, Head};
use crate::solve::{
    Frame, LOOK, Load, MeanLoads, Monitor, Motion, Passes, SAMPLE, SKIN, Solver, Stepper, TIMED,
    Timings,
};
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
    /// Gives the memory of an array back; it must not be used any more.
    fn free(&mut self, b: Buf) -> Result<(), String>;
    /// Copies bytes to the start of an array.
    fn upload(&mut self, b: Buf, v: &[u8]) -> Result<(), String>;
    /// Copies the first bytes of an array.
    fn download(&mut self, b: Buf, v: &mut [u8]) -> Result<(), String>;
    /// Runs the body of `K` for the indices `0..n`.
    fn launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> Result<(), String>;
    /// Waits until all that was launched has run (for the times of the
    /// passes); nothing to do where `launch` returns after the run.
    fn sync(&mut self) -> Result<(), String> {
        Ok(())
    }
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

    /// `v` in an array with room for `n`.
    fn roomy(e: &mut impl Exec, v: &[T], n: usize) -> Result<Self, Error> {
        let a = Self::new(e, n.max(v.len()))?;
        a.set(e, v)?;
        Ok(a)
    }

    /// Another array with room for `n` instead of this one.
    fn renew(&mut self, e: &mut impl Exec, n: usize) -> Result<(), Error> {
        e.free(self.buf).map_err(device)?;
        *self = Self::new(e, n)?;
        Ok(())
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

/// Numbers of the shares of the loads that a launch may write: the
/// particles are taken in stretches, so that the shares need this much
/// memory (64 MB) whatever the number of particles.
const STRETCH: usize = 1 << 23;

/// The particles of a stretch of the shares of the loads with `width`
/// numbers for each particle, for `room` particles: whole blocks of the
/// sums.
fn stretch_of(width: usize, room: usize) -> usize {
    if width == 0 {
        return 0;
    }
    (STRETCH / width).clamp(LOAD_BLOCK, room.max(1).next_multiple_of(LOAD_BLOCK)) / LOAD_BLOCK
        * LOAD_BLOCK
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
    m: Array<f64>,
    h: Array<f64>,
    /// Particles of several sizes: `m` and `h` are in use.
    several: bool,
    /// Several fluids: `m` is in use, and the flags hold the fluids.
    fluids: bool,
}

impl Liquid {
    fn new(e: &mut impl Exec, n: usize, several: bool, fluids: bool) -> Result<Self, Error> {
        let own = if several { n } else { 0 };
        Ok(Self {
            m: Array::new(e, if several || fluids { n } else { 0 })?,
            h: Array::new(e, own)?,
            several,
            fluids,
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
            m: self.m.raw(self.masses(n)),
            h: self.h.raw(if self.several { n } else { 0 }),
        }
    }

    /// The number of masses of `n` particles.
    fn masses(&self, n: usize) -> usize {
        if self.several || self.fluids { n } else { 0 }
    }

    /// Copies the particles of the host.
    fn set(&self, e: &mut impl Exec, l: &crate::solve::Liquid) -> Result<(), Error> {
        self.x.set(e, &l.x)?;
        self.v.set(e, &l.v)?;
        self.drift.set(e, &l.drift)?;
        self.rho.set(e, &l.rho)?;
        self.rate.set(e, &l.rate)?;
        self.flags.set(e, &l.flags())?;
        self.id.set(e, &l.id)?;
        self.cell.set(e, &l.cell)?;
        self.m.set(e, &l.m)?;
        self.h.set(e, &l.h)
    }

    /// The first `n` particles, without their cells.
    fn get(&self, e: &mut impl Exec, n: usize) -> Result<crate::solve::Liquid, Error> {
        let flags = self.flags.get(e, n)?;
        let is = |bit: u32| flags.iter().map(|f| f & bit != 0).collect();
        let own = if self.several { n } else { 0 };
        Ok(crate::solve::Liquid {
            x: self.x.get(e, n)?,
            v: self.v.get(e, n)?,
            drift: self.drift.get(e, n)?,
            rho: self.rho.get(e, n)?,
            rate: self.rate.get(e, n)?,
            surface: is(k::SURFACE),
            alone: is(k::ALONE),
            id: self.id.get(e, n)?,
            m: self.m.get(e, self.masses(n))?,
            h: self.h.get(e, own)?,
            kind: if self.fluids {
                flags.iter().map(|f| k::kind_of(*f) as u8).collect()
            } else {
                Vec::new()
            },
            // (without nozzles all are 0, and no one reads them)
            nozzle: flags.iter().map(|f| k::nozzle_of(*f) as u8).collect(),
            several: self.fluids,
            ..Default::default()
        })
    }

    fn free(self, e: &mut impl Exec) -> Result<(), Error> {
        for b in [
            self.x.buf,
            self.v.buf,
            self.drift.buf,
            self.rho.buf,
            self.rate.buf,
            self.flags.buf,
            self.id.buf,
            self.cell.buf,
            self.m.buf,
            self.h.buf,
        ] {
            e.free(b).map_err(device)?;
        }
        Ok(())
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
    volume: Array<f64>,
    h: Array<f64>,
    several: bool,
}

impl Walls {
    fn state(&self, n: usize) -> k::WallState {
        k::WallState {
            x0: self.x0.raw(n),
            n0: self.n0.raw(n),
            depth: self.depth.raw(n),
            wall: self.wall.raw(n),
            cell: self.cell.raw(n),
            volume: self.volume.raw(if self.several { n } else { 0 }),
            h: self.h.raw(if self.several { n } else { 0 }),
        }
    }
}

/// The entries of a precision of the pair sums.
pub trait Kernels: PairReal {
    /// See [`k::Sort`].
    type Sort: Entry<Args = k::SortArgs<Self>>;
    /// See [`k::PlaceWalls`].
    type PlaceWalls: Entry<Args = k::WallArgs<Self>>;
    /// See [`k::Reaches`].
    type Reaches: Entry<Args = k::ReachArgs<Self>>;
    /// See [`k::List`].
    type List: Entry<Args = k::ListArgs<Self>>;
    /// See [`k::Half`].
    type Half: Entry<Args = k::HalfArgs<Self>>;
    /// See [`k::Strain`].
    type Strain: Entry<Args = k::StrainArgs<Self>>;
    /// See [`k::Film`].
    type Film: Entry<Args = k::FilmArgs<Self>>;
    /// See [`k::Curve`].
    type Curve: Entry<Args = k::CurveArgs<Self>>;
    /// See [`k::Force`].
    type Force: Entry<Args = k::ForceArgs<Self>>;
    /// See [`k::ForceTorque`].
    type ForceTorque: Entry<Args = k::ForceTorqueArgs<Self>>;
    /// See [`k::Kick`].
    type Kick: Entry<Args = k::KickArgs<Self>>;
    /// See [`k::Continuity`].
    type Continuity: Entry<Args = k::ContinuityArgs<Self>>;
    /// See [`k::Loads`].
    type Loads: Entry<Args = k::LoadArgs<Self>>;
    /// See [`k::LoadParts`].
    type LoadParts: Entry<Args = k::LoadPartArgs<Self>>;
}

macro_rules! kernels {
    ($($r:ty),*) => {$(
        impl Kernels for $r {
            type Sort = k::Sort<$r>;
            type PlaceWalls = k::PlaceWalls<$r>;
            type Reaches = k::Reaches<$r>;
            type List = k::List<$r>;
            type Half = k::Half<$r>;
            type Strain = k::Strain<$r>;
            type Film = k::Film<$r>;
            type Curve = k::Curve<$r>;
            type Force = k::Force<$r>;
            type ForceTorque = k::ForceTorque<$r>;
            type Kick = k::Kick<$r>;
            type Continuity = k::Continuity<$r>;
            type Loads = k::Loads<$r>;
            type LoadParts = k::LoadParts<$r>;
        }
    )*};
}
kernels!(f32, f64);

/// The solver on a device.
pub struct DeviceSolver<R: Kernels + Plain, E: Exec> {
    e: E,
    grid: k::Cube,
    /// The same cells for the host.
    host: Grid,
    /// Number of bins.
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
    /// Films of the surface tension and curvatures of the surface (empty
    /// without surface tension).
    film: Array<[R; 4]>,
    curve: Array<[R; 2]>,
    /// Surface tension of the one fluid of a run.
    surface_tension: f64,
    films: bool,
    poses: Array<Pose>,
    /// Smoothing lengths of the liquid and the walls in the precision of the
    /// pair sums, and the largest in every bin (empty with one size).
    ph: Array<R>,
    /// Reference density and viscosity of the fluid of every particle, with
    /// several fluids.
    pf: Array<[R; 2]>,
    /// The fluids of a run with several, else empty.
    kinds: Vec<crate::solve::Kind>,
    wh: Array<R>,
    most: Array<R>,
    wall_most: Array<R>,
    /// Largest smoothing length of the liquid and of the walls.
    widest: [f64; 2],
    field: Option<Field>,
    counts: Counts,
    /// h over the spacing.
    smoothing: f64,
    ptr: Array<u32>,
    list: Array<u32>,
    /// Entries a list can hold.
    width: usize,
    extremes: Array<f64>,
    totals: Array<f64>,
    loads: Array<f64>,
    /// The loads of every particle, before they are summed.
    shares: Array<f64>,
    mean: MeanLoads,
    /// Where the shares of the loads by parts of the walls are kept
    /// (`crate::detail`); `None`: not wanted.
    detail: Option<crate::detail::Layout>,
    /// The shares of a stretch of particles by bins, their sums over blocks
    /// and over all particles, and the first bin of every wall (empty
    /// without `detail`).
    bins: Array<f64>,
    bin_blocks: Array<f64>,
    bin_sums: Array<f64>,
    first: Array<u32>,
    /// Particles of a stretch.
    stretch: usize,
    /// The torque of every particle on all walls about the point of the
    /// budget in the steps without a sample, and its sums over blocks
    /// (empty without `detail`).
    torque: Array<f64>,
    torque_blocks: Array<f64>,
    torque_top: Array<f64>,
    /// The shares of the last sample, the torque of the last step about the
    /// point of the budget, and what was gathered for the last row of the
    /// monitor.
    sample: Vec<f64>,
    turned: [f64; 3],
    row: crate::detail::Sampled,
    /// As in the CPU solver: the mean density of a full container, and what
    /// brings it back.
    level: Option<f64>,
    lift: f64,
    least: f64,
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
    reference: [f64; 2],
    listed_at: f64,
    /// Largest way of a particle since the last list.
    gone: f64,
    time: f64,
    step: usize,
    lost: usize,
    built: usize,
    seconds: Timings,
    passes: Passes,
    /// As in the CPU solver.
    nozzles: Nozzles,
    given: f64,
}

impl<R: Kernels + Plain, E: Exec> DeviceSolver<R, E> {
    /// The solver at the start of a case. The CPU solver makes the first
    /// order of the particles.
    pub fn new(mut e: E, c: &Case, start: Start, from: Option<Checkpoint>) -> Result<Self, Error> {
        if c.viscous() == ViscousSpec::Implicit {
            return Err(Error::new(
                codes::DEVICE,
                "`sph.viscous = \"implicit\"`, and with it a `rheology`, computes on the CPU only so far: leave `run.backend` out",
            ));
        }
        if c.energy.is_some() {
            return Err(Error::new(
                codes::DEVICE,
                "`[energy]` computes on the CPU only so far: leave `run.backend` out",
            ));
        }
        let h = Solver::<R>::new(c, start, from)?;
        let (l, w) = (&h.liquid, &h.walls);
        let (n, nw) = (l.x.len(), w.x0.len());
        let grid = k::Cube {
            origin: h.grid.origin,
            size: h.grid.size,
            dims: h.grid.dims.map(|d| d as u32),
            dim: h.dim as u32,
            div: h.grid.div as u32,
            per: h.grid.per() as u32,
        };
        let cells = h.grid.len() * h.grid.per();
        let several = h.field.is_some();
        let fluids = !h.kinds.is_empty();
        // (room for particles that split or come in)
        let more = several || !h.nozzles.is_empty();
        let room = if more { n + n / 4 } else { n };
        let e_ = &mut e;
        let liquid = [
            Liquid::new(e_, room, several, fluids)?,
            Liquid::new(e_, room, several, fluids)?,
        ];
        liquid[0].set(e_, l)?;
        let mut wall_state = || -> Result<Walls, Error> {
            Ok(Walls {
                x0: Array::of(e_, &w.x0)?,
                n0: Array::of(e_, &w.n0)?,
                depth: Array::of(e_, &w.depth)?,
                wall: Array::of(e_, &w.wall)?,
                cell: Array::of(
                    e_,
                    // (the bins of the last lists: moving walls are past them)
                    &(0..cells as u32)
                        .flat_map(|b| {
                            let (from, to) = (w.start[b as usize], w.start[b as usize + 1]);
                            std::iter::repeat_n(b, (to - from) as usize)
                        })
                        .collect::<Vec<_>>(),
                )?,
                volume: Array::of(e_, &w.volume)?,
                h: Array::of(e_, &w.h)?,
                several,
            })
        };
        let walls = [wall_state()?, wall_state()?];
        let blocks = (cells + 1).div_ceil(BLOCK);
        let width = if h.dim == 2 { 64 } else { 192 };
        let bin_width = h.detail.as_ref().map_or(0, crate::detail::Layout::width);
        let stretch = stretch_of(bin_width, room);
        let mut s = Self {
            grid,
            host: h.grid.clone(),
            cells,
            params: h.params,
            n,
            room,
            nw,
            liquid,
            walls,
            start: [Array::of(e_, &h.liquid.start)?, Array::new(e_, cells + 1)?],
            wall_start: [Array::of(e_, &w.start)?, Array::new(e_, cells + 1)?],
            count: Array::new(e_, cells)?,
            sums: Array::new(e_, blocks.max((2 * room).div_ceil(BLOCK)))?,
            base: Array::new(e_, blocks)?,
            order: Array::new(e_, room)?,
            wall_order: Array::new(e_, nw)?,
            listed: Array::roomy(e_, &h.listed, room)?,
            accel: Array::new(e_, room)?,
            // (for the lists; every step packs the positions anew)
            px: Array::roomy(e_, &h.listed_offsets(), room)?,
            pv: Array::roomy(e_, &h.pack.v, room)?,
            wall_x: Array::new(e_, nw)?,
            wx: Array::new(e_, nw)?,
            wv: Array::new(e_, nw)?,
            wn: Array::new(e_, nw)?,
            wa: Array::new(e_, nw)?,
            ws: Array::new(e_, if h.stress { nw } else { 0 })?,
            strain: Array::new(e_, if h.stress { 2 * room } else { 0 })?,
            film: Array::new(e_, if h.films { room } else { 0 })?,
            curve: Array::new(e_, if h.films { room } else { 0 })?,
            surface_tension: h.surface_tension,
            films: h.films,
            poses: Array::new(e_, h.motions.len())?,
            ph: Array::roomy(e_, &h.pack.h, if several { room } else { 0 })?,
            pf: Array::roomy(e_, &h.pack.fluid, if fluids { room } else { 0 })?,
            kinds: h.kinds.clone(),
            wh: Array::new(e_, if several { nw } else { 0 })?,
            most: Array::new(e_, if several { cells } else { 0 })?,
            wall_most: Array::new(e_, if several { cells } else { 0 })?,
            widest: [&l.h, &w.h].map(|h| h.iter().copied().fold(0.0, f64::max)),
            field: h.field.clone(),
            counts: h.counts,
            smoothing: h.limits.h / h.limits.spacing,
            ptr: Array::new(e_, 2 * room)?,
            list: Array::new(e_, width * room)?,
            width,
            extremes: Array::new(e_, 5 * room.div_ceil(BLOCK))?,
            totals: Array::new(e_, 8 * room.div_ceil(BLOCK))?,
            mean: h.loads.clone(),
            bins: Array::new(e_, stretch * bin_width)?,
            bin_blocks: Array::new(e_, stretch / LOAD_BLOCK * bin_width)?,
            bin_sums: Array::new(e_, bin_width)?,
            first: Array::of(e_, h.detail.as_ref().map_or(&[][..], |d| &d.first))?,
            stretch,
            torque: Array::new(e_, if bin_width > 0 { 3 * room } else { 0 })?,
            torque_blocks: Array::new(
                e_,
                if bin_width > 0 {
                    3 * room.div_ceil(LOAD_BLOCK)
                } else {
                    0
                },
            )?,
            torque_top: Array::new(
                e_,
                if bin_width > 0 {
                    3 * room.div_ceil(LOAD_BLOCK).div_ceil(LOAD_BLOCK)
                } else {
                    0
                },
            )?,
            sample: Vec::new(),
            turned: [0.0; 3],
            row: crate::detail::Sampled::default(),
            detail: h.detail.clone(),
            level: h.level,
            lift: h.lift,
            least: h.least,
            loads: Array::new(e_, 6 * h.motions.len() * room.div_ceil(LOAD_BLOCK))?,
            shares: Array::new(e_, 6 * h.motions.len() * room)?,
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
            reference: h.reference,
            listed_at: h.listed_at,
            gone: h.gone(),
            time: h.listed_at,
            step: h.step,
            lost: h.lost,
            built: h.built - 1,
            seconds: Timings::default(),
            passes: Passes::default(),
            motions: h.motions,
            nozzles: h.nozzles,
            given: h.given,
            e,
        };
        s.place_walls()?;
        s.build_lists()?;
        s.time = h.time;
        // (the lists take the positions they were built from, without
        // pressures; the first row of the monitor sums its loads before any
        // step has packed them)
        s.px.set(&mut s.e, &h.pack.x)?;
        if s.step > 0 && s.level.is_some() {
            // (a run that goes on: its mean density as the steps sum it,
            // block by block, not as the host does)
            s.reduce()?;
        }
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
            least: self.least,
            mass: self.mass,
            h: self.sized(self.ph, self.n),
            fluid: self.fluid(),
            kinds: self.kinds(),
        }
    }

    /// The fluids of the particles as the pair sums read them.
    fn fluid(&self) -> Raw<[R; 2]> {
        self.pf.raw(if self.kinds.is_empty() { 0 } else { self.n })
    }

    /// The fluids as the kernels read them.
    fn kinds(&self) -> k::Kinds {
        let mut out = k::Kinds::default();
        for (i, kind) in self.kinds.iter().enumerate() {
            out.rho0[i] = kind.rho0;
            out.viscosity[i] = kind.viscosity;
            out.least[i] = kind.least;
        }
        out
    }

    /// The first `n` entries of an array that only particles of several
    /// sizes have.
    fn sized<T: Plain>(&self, a: Array<T>, n: usize) -> Raw<T> {
        a.raw(if self.field.is_some() { n } else { 0 })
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
            h: self.sized(self.ph, self.n),
            wh: self.sized(self.wh, self.nw),
            fluid: self.fluid(),
            film: self.film.raw(if self.films { self.n } else { 0 }),
            curve: self.curve.raw(if self.films { self.n } else { 0 }),
            tension: self.tension(),
        }
    }

    /// The surface tension of the fluids as the kernels read it.
    fn tension(&self) -> k::Tension<R> {
        let mut out = k::Tension::<R>::NONE;
        if self.films {
            out.flags = self.liquid[0].flags.raw(self.n);
            out.of[0] = R::from_f64(self.surface_tension);
            for (i, kind) in self.kinds.iter().enumerate() {
                out.of[i] = R::from_f64(kind.surface);
            }
        }
        out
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
            wh: self.sized(self.wh, nw),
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
        self.join()?;
        self.counts.lists += 1;
        let mut sizes = 0.0;
        if self.field.is_some() && self.counts.lists >= LOOK {
            // (what was launched ends before the particles go to the host)
            self.e.sync().map_err(device)?;
            let t = Instant::now();
            self.counts.lists = 0;
            self.adapt()?;
            sizes = t.elapsed().as_secs_f64();
        }
        self.build_lists()?;
        let all = t0.elapsed().as_secs_f64();
        self.seconds.lists += all;
        self.passes.sizes += sizes;
        self.passes.build += all - sizes;
        Ok(())
    }

    /// Splits and merges the particles, on the host: a look every few lists
    /// at a few particles near the edges of the zones.
    fn adapt(&mut self) -> Result<(), Error> {
        let Some(field) = self.field.clone() else {
            return Ok(());
        };
        let e = &mut self.e;
        let mut l = self.liquid[0].get(e, self.n)?;
        // (a case with zones of fine particles has no nozzles)
        l.nozzle.clear();
        let (nw, w) = (self.nw, self.walls[0]);
        let walls = crate::solve::Walls {
            x: self.wall_x.get(e, nw)?,
            n0: w.n0.get(e, nw)?,
            wall: w.wall.get(e, nw)?,
            start: if nw > 0 {
                self.wall_start[0].get(e, self.cells + 1)?
            } else {
                Vec::new()
            },
            ..Default::default()
        };
        let poses: Vec<Pose> = self.motions.iter().map(|m| m.pose(self.time)).collect();
        let numbers = (self.smoothing, self.rho0, self.dim);
        let near = |x, r| walls.beside(&self.host, &poses, x, r);
        let time = self.time;
        let other = l.adapt(&field, &self.motions, time, numbers, &mut self.counts, near)?;
        if other {
            self.put(&mut l)?;
        } else {
            self.liquid[0].h.set(&mut self.e, &l.h)?;
        }
        let h: Vec<R> = l.h.iter().map(|h| R::from_f64(*h)).collect();
        self.widest[0] = l.h.iter().copied().fold(0.0, f64::max);
        self.ph.set(&mut self.e, &h)
    }

    /// Sorts particles on the host and puts them in place of those of the
    /// device.
    fn put(&mut self, l: &mut crate::solve::Liquid) -> Result<(), Error> {
        self.lost += l.sort(&self.host);
        let n = l.x.len();
        if n > self.room {
            self.grow(n + n / 4)?;
        }
        self.n = n;
        let e = &mut self.e;
        self.liquid[0].set(e, l)?;
        self.start[0].set(e, &l.start)?;
        self.listed.set(e, &l.x)?;
        let r = R::from_f64;
        let offsets: Vec<[R; 4]> = (l.x.iter().zip(&l.centre))
            .map(|(x, c)| [r(x[0] - c[0]), r(x[1] - c[1]), r(x[2] - c[2]), R::ZERO])
            .collect();
        self.px.set(e, &offsets)?;
        let fluid = |k: &u8| {
            let k = &self.kinds[usize::from(*k)];
            [r(k.rho0), r(k.viscosity)]
        };
        let fluid: Vec<[R; 2]> = l.kind.iter().map(fluid).collect();
        self.pf.set(e, &fluid)
    }

    /// Lets the missing layers of the nozzles join, on the host: once for
    /// every spacing that a plug goes on.
    fn join(&mut self) -> Result<(), Error> {
        if self.nozzles.is_empty() {
            return Ok(());
        }
        let fresh = self.nozzles.fresh(self.time);
        if fresh.is_empty() {
            return Ok(());
        }
        self.e.sync().map_err(device)?;
        self.given += fresh.iter().map(|p| p.mass).sum::<f64>();
        let mut l = self.liquid[0].get(&mut self.e, self.n)?;
        l.join(&fresh, &mut self.counts.next);
        self.put(&mut l)
    }

    /// What came out of the nozzles and what left the domain.
    fn poured(&mut self) -> Result<Option<Poured>, Error> {
        if self.nozzles.is_empty() {
            return Ok(None);
        }
        let l = self.liquid[0];
        let m = l.m.get(&mut self.e, l.masses(self.n))?;
        let left = self.given - m.iter().sum::<f64>();
        let out = self.nozzles.poured(self.time);
        Ok(Some(out.with_left(left, self.lost, self.mass, l.fluids)))
    }

    /// Makes room for more particles; what the arrays hold is lost.
    fn grow(&mut self, room: usize) -> Result<(), Error> {
        let e = &mut self.e;
        for l in &mut self.liquid {
            l.free(e)?;
            *l = Liquid::new(e, room, l.several, l.fluids)?;
        }
        let blocks = (self.cells + 1).div_ceil(BLOCK);
        self.sums.renew(e, blocks.max((2 * room).div_ceil(BLOCK)))?;
        self.order.renew(e, room)?;
        self.listed.renew(e, room)?;
        self.accel.renew(e, room)?;
        self.px.renew(e, room)?;
        self.pv.renew(e, room)?;
        if self.field.is_some() {
            self.ph.renew(e, room)?;
        }
        if !self.kinds.is_empty() {
            self.pf.renew(e, room)?;
        }
        if self.stress {
            self.strain.renew(e, 2 * room)?;
        }
        if self.films {
            self.film.renew(e, room)?;
            self.curve.renew(e, room)?;
        }
        self.ptr.renew(e, 2 * room)?;
        self.list.renew(e, self.width * room)?;
        self.extremes.renew(e, 5 * room.div_ceil(BLOCK))?;
        self.totals.renew(e, 8 * room.div_ceil(BLOCK))?;
        let walls = self.motions.len();
        self.loads.renew(e, 6 * walls * room.div_ceil(LOAD_BLOCK))?;
        self.shares.renew(e, 6 * walls * room)?;
        if let Some(d) = &self.detail {
            let width = d.width();
            self.stretch = stretch_of(width, room);
            self.bins.renew(e, self.stretch * width)?;
            self.bin_blocks
                .renew(e, self.stretch / LOAD_BLOCK * width)?;
            self.torque.renew(e, 3 * room)?;
            self.torque_blocks.renew(e, 3 * room.div_ceil(LOAD_BLOCK))?;
            self.torque_top
                .renew(e, 3 * room.div_ceil(LOAD_BLOCK).div_ceil(LOAD_BLOCK))?;
        }
        self.room = room;
        Ok(())
    }

    /// Builds the lists of the sorted particles, again with more room when
    /// one is too long.
    fn build_lists(&mut self) -> Result<(), Error> {
        let n = self.n;
        if self.field.is_some() {
            let bins = self.cells;
            let a = k::ReachArgs {
                start: self.start[0].raw(bins + 1),
                h: self.ph.raw(n),
                out: self.most.raw(bins),
            };
            self.launch::<R::Reaches>(bins, &a)?;
            if self.nw > 0 {
                let a = k::ReachArgs {
                    start: self.wall_start[0].raw(bins + 1),
                    h: self.wh.raw(self.nw),
                    out: self.wall_most.raw(bins),
                };
                self.launch::<R::Reaches>(bins, &a)?;
            }
        }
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
                h: self.sized(self.ph, n),
                wh: self.sized(self.wh, self.nw),
                most: self.sized(self.most, self.cells),
                wall_most: self.sized(self.wall_most, self.cells),
                skin: R::from_f64(SKIN * self.limits.h),
                widest: R::from_f64(self.widest[0].max(self.widest[1])),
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
            self.list.renew(&mut self.e, self.width * self.room)?;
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
            rho0: self.kinds().rho0,
        }
    }

    /// The largest speed, acceleration, shifting and way since the list.
    fn extremes(&mut self) -> Result<[f64; 4], Error> {
        let m = self.reduce()?;
        Ok(m.map(foehncraft_core::math::sqrt))
    }

    /// The squares of [`Self::extremes`]; the way of the mean density from
    /// its level is set from the same sums. A run that goes on from a
    /// restart file takes them once before its first step: the sum of the
    /// host, which a run has before its first step, has other last bits.
    fn reduce(&mut self) -> Result<[f64; 4], Error> {
        let blocks = self.n.div_ceil(BLOCK);
        let a = self.reduce_args(self.extremes, 5 * blocks);
        self.launch::<k::Extremes>(blocks, &a)?;
        let v = self.extremes.get(&mut self.e, 5 * blocks)?;
        let mut m = [0.0_f64; 4];
        let mut rho = 0.0;
        for q in v.as_chunks::<5>().0 {
            rho += q[4];
            for (m, q) in m.iter_mut().zip(q) {
                if *q > *m || q.is_nan() {
                    *m = *q;
                }
            }
        }
        if let Some(level) = self.level {
            self.lift = level - rho / self.n as f64;
        }
        Ok(m)
    }

    /// In a timed step: waits for what was launched and adds the time since
    /// `clock` was read, for all steps up to the next timed one, to a pass.
    fn lap(
        &mut self,
        timed: bool,
        clock: &mut Instant,
        pass: impl Fn(&mut Passes) -> &mut f64,
    ) -> Result<(), Error> {
        if timed {
            self.e.sync().map_err(device)?;
            let now = Instant::now();
            *pass(&mut self.passes) += TIMED as f64 * (now - *clock).as_secs_f64();
            *clock = now;
        }
        Ok(())
    }

    fn step(&mut self) -> Result<f64, Error> {
        let lim = self.limits;
        let dt = lim.time_step();
        let leads = (!self.nozzles.is_empty()).then(|| self.nozzles.leads(self.time, dt));
        if let Some((_, speed)) = &leads {
            self.limits.max_speed = self.limits.max_speed.max(*speed);
        }
        let lim = self.limits;
        let way = lim.way(dt);
        let gone = self.gone.max(lim.wall_speed * (self.time - self.listed_at));
        if gone + way > 0.5 * SKIN * lim.h || self.nozzles.due(self.time) {
            self.rebuild()?;
        }
        // (the step before ended with the read of its largest values)
        let timed = self.step.is_multiple_of(TIMED);
        let t0 = Instant::now();
        let mut clock = t0;
        let n = self.n;
        let half = 0.5 * dt;
        let s = self.liquid[0].state(n);
        let pack = self.packed();
        let grid = self.grid;
        let mut plugs = leads.map(|(leads, _)| k::LeadArgs {
            s,
            accel: Raw::EMPTY,
            leads,
        });
        if let Some(a) = &plugs {
            self.launch::<k::Lead>(n, a)?;
        }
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
        self.lap(timed, &mut clock, |p| &mut p.moves)?;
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
            self.lap(timed, &mut clock, |p| &mut p.strain)?;
        }
        if self.films {
            // (the films of all particles first, then the curvatures from
            // them: no entry reads what it writes)
            let a = k::FilmArgs {
                pairs: k::Pairs {
                    film: Raw::EMPTY,
                    curve: Raw::EMPTY,
                    ..pairs
                },
                out: pairs.film,
            };
            self.launch::<R::Film>(n, &a)?;
            let a = k::CurveArgs {
                pairs: k::Pairs {
                    curve: Raw::EMPTY,
                    ..pairs
                },
                out: pairs.curve,
            };
            self.launch::<R::Curve>(n, &a)?;
            self.lap(timed, &mut clock, |p| &mut p.films)?;
        }
        let accel = self.accel.raw(n);
        // (in a step that samples the loads they come from the pair sums of
        // the accelerations)
        let sampled = self.step.is_multiple_of(SAMPLE) && !self.motions.is_empty();
        let l = self.forces(sampled)?;
        if self.detail.is_some() {
            // (the torque on the walls of every step, for the angular
            // momentum of the liquid)
            self.mean.add_torque(self.turned, dt);
            if sampled {
                self.mean.add_shares(&self.sample);
            }
        }
        if sampled {
            self.mean.add(&l);
        }
        if let Some(a) = &mut plugs {
            a.accel = accel;
            self.launch::<k::Lead>(n, a)?;
        }
        self.lap(timed, &mut clock, |p| &mut p.forces)?;
        self.launch::<R::Kick>(n, &k::KickArgs { s, accel, dt, pack })?;
        self.lap(timed, &mut clock, |p| &mut p.moves)?;
        self.time += half;
        let (gain, cap) = lim.shifting();
        let a = k::ContinuityArgs {
            pairs,
            s,
            half,
            rho0: self.rho0,
            dim: self.dim as f64,
            gain: if self.shifting { gain } else { 0.0 },
            h: lim.h,
            cap,
            lift: self.lift,
            least: self.least,
            kinds: self.kinds(),
        };
        self.launch::<R::Continuity>(n, &a)?;
        let [speed, accel, drift, gone] = self.extremes()?;
        self.limits.max_speed = speed;
        self.limits.max_accel = accel;
        self.limits.max_drift = drift;
        self.gone = gone;
        self.lap(timed, &mut clock, |p| &mut p.density)?;
        self.step += 1;
        self.seconds.pairs += t0.elapsed().as_secs_f64();
        self.limits.check(self.step, self.time)?;
        Ok(dt)
    }

    /// The accelerations of the present state; with `loads` the loads on the
    /// walls from the same pair sums (none without).
    fn forces(&mut self, loads: bool) -> Result<Vec<Load>, Error> {
        let n = self.n;
        let (g, accel) = (self.gravity, self.accel.raw(n));
        if loads {
            return self.wall_loads(Some((g, accel)));
        }
        let (pairs, s) = (self.pairs(), self.liquid[0].state(n));
        let force = k::ForceArgs { pairs, s, g, accel };
        let Some(about) = self.detail.as_ref().map(|d| d.about) else {
            self.launch::<R::Force>(n, &force)?;
            return Ok(Vec::new());
        };
        // with the torque of every particle on the walls about the point of
        // the budget, summed over blocks and then over all
        let torque = self.torque.raw(3 * n);
        let a = k::ForceTorqueArgs {
            force,
            mass: self.mass,
            about,
            torque,
        };
        self.launch::<R::ForceTorque>(n, &a)?;
        let blocks = n.div_ceil(LOAD_BLOCK);
        let sums = self.torque_blocks.raw(3 * blocks);
        let a = k::LoadSumArgs {
            shares: torque,
            out: sums,
            width: 3,
        };
        self.launch::<k::LoadSum>(blocks, &a)?;
        // (a second level of blocks: the last sum runs in a thread for each
        // number, one row after the other, on few rows)
        let upper = blocks.div_ceil(LOAD_BLOCK);
        let top = self.torque_top.raw(3 * upper);
        let a = k::LoadSumArgs {
            shares: sums,
            out: top,
            width: 3,
        };
        self.launch::<k::LoadSum>(upper, &a)?;
        let a = k::ColumnSumArgs {
            rows: top,
            out: self.bin_sums.raw(3),
            width: 3,
            keep: 0,
        };
        self.launch::<k::ColumnSum>(3, &a)?;
        let t = self.bin_sums.get(&mut self.e, 3)?;
        self.turned = [t[0], t[1], t[2]];
        Ok(Vec::new())
    }

    /// The loads on the walls from the present state; with gravity and an
    /// array for them the accelerations are written by the same pass.
    fn wall_loads(&mut self, accel: Option<([f64; 3], Raw<[f64; 3]>)>) -> Result<Vec<Load>, Error> {
        let (n, walls) = (self.n, self.motions.len());
        let mut sum = vec![Load::default(); walls];
        if walls == 0 {
            return Ok(sum);
        }
        let t = self.time;
        let poses: Vec<Pose> = self.motions.iter().map(|m| m.pose(t)).collect();
        self.poses.set(&mut self.e, &poses)?;
        let width = 6 * walls;
        let shares = self.shares.raw(width * n);
        let a = k::LoadArgs {
            pairs: self.pairs(),
            s: self.liquid[0].state(n),
            wall: self.walls[0].wall.raw(self.nw),
            poses: self.poses.raw(walls),
            mass: self.mass,
            out: shares,
            // (also without the accelerations: the weight of a reference
            // density on the walls)
            g: self.gravity,
            accel: accel.map_or(Raw::EMPTY, |a| a.1),
        };
        if let Some(d) = &self.detail {
            // the same pass, with the shares by bins: a stretch of the
            // particles at a time, summed over blocks and then over all
            let (width, about) = (d.width(), d.about);
            let mut from = 0;
            while from < n {
                let rows = (n - from).min(self.stretch);
                let bins = self.bins.raw(width * rows);
                let b = k::LoadPartArgs {
                    loads: a,
                    first: self.first.raw(2 * walls),
                    from: from as u64,
                    width: width as u64,
                    about,
                    bins,
                };
                self.launch::<R::LoadParts>(rows, &b)?;
                let blocks = rows.div_ceil(LOAD_BLOCK);
                let sums = self.bin_blocks.raw(width * blocks);
                let b = k::BinSumArgs {
                    bins,
                    ptr: a.pairs.ptr,
                    from: from as u64,
                    width: width as u64,
                    out: sums,
                };
                self.launch::<k::BinSum>(width * blocks, &b)?;
                let b = k::ColumnSumArgs {
                    rows: sums,
                    out: self.bin_sums.raw(width),
                    width: width as u64,
                    keep: u64::from(from > 0),
                };
                self.launch::<k::ColumnSum>(width, &b)?;
                from += rows;
            }
            self.sample = self.bin_sums.get(&mut self.e, width)?;
            self.turned = crate::detail::about_of(&self.sample);
        } else {
            self.launch::<R::Loads>(n, &a)?;
        }
        let blocks = n.div_ceil(LOAD_BLOCK);
        let len = width * blocks;
        let a = k::LoadSumArgs {
            shares,
            out: self.loads.raw(len),
            width: width as u32,
        };
        self.launch::<k::LoadSum>(blocks, &a)?;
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

impl<R: Kernels + Plain, E: Exec> Stepper for DeviceSolver<R, E> {
    fn advance(&mut self) -> Result<f64, Error> {
        self.step()
    }

    fn monitor(&mut self, dt: f64) -> Result<Monitor, Error> {
        let loads = if self.mean.is_new() {
            let loads = self.wall_loads(None)?;
            self.row = crate::detail::Sampled {
                shares: std::mem::take(&mut self.sample),
                ..Default::default()
            };
            loads
        } else {
            self.row = self.mean.take_sampled();
            self.mean.take()
        };
        let blocks = self.n.div_ceil(BLOCK);
        let a = self.reduce_args(self.totals, 8 * blocks);
        self.launch::<k::Totals>(blocks, &a)?;
        let several = self.field.is_some() || !self.kinds.is_empty();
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
            // (with several sizes or fluids the sums hold the masses)
            kinetic: 0.5 * if several { 1.0 } else { self.mass } * sums[0],
            potential: -if several { 1.0 } else { self.mass } * sums[1],
            max_speed: self.limits.max_speed,
            lower,
            upper,
            loads,
            poured: self.poured()?,
            warmth: None,
            slides: None,
        })
    }

    fn frame(&mut self, walls: bool) -> Result<Frame, Error> {
        let n = self.n;
        let l = self.liquid[0];
        let e = &mut self.e;
        let c2 = self.c0 * self.c0;
        let rho = l.rho.get(e, n)?;
        let flags = l.flags.get(e, n)?;
        let rest = |i: usize| {
            let k = self.kinds.get(k::kind_of(flags[i]));
            k.map_or(self.rho0, |k| k.rho0)
        };
        let m = l.m.get(e, l.masses(n))?;
        let x = l.x.get(e, n)?;
        let whole = |i: usize| {
            let p = c2 * (rho[i] - rest(i));
            crate::solve::whole_pressure(self.reference, self.gravity, &x[i], p)
        };
        let p = (0..n).map(whole).collect();
        let mut f = Frame {
            temperature: Vec::new(),
            step: self.step,
            time: self.time,
            x,
            v: l.v.get(e, n)?,
            p,
            rho,
            surface: flags.iter().map(|f| f & k::SURFACE != 0).collect(),
            id: l.id.get(e, n)?,
            wall: vec![0; n],
            liquid: n,
            volume: (0..m.len()).map(|i| m[i] / rest(i)).collect(),
            fluid: if l.fluids {
                flags.iter().map(|f| k::kind_of(*f) as u8).collect()
            } else {
                Vec::new()
            },
            nozzle: if self.nozzles.is_empty() {
                Vec::new()
            } else {
                flags.iter().map(|f| k::nozzle_of(*f) as u8).collect()
            },
            fields: None,
            viscosity: Vec::new(),
            shear_rate: Vec::new(),
        };
        if walls {
            let nw = self.nw;
            f.x.extend(self.wall_x.get(e, nw)?);
            let v = self.wv.get(e, nw)?;
            f.v.extend(v.iter().map(|v| [0, 1, 2].map(|d| v[d].to_f64())));
            let codes = self.walls[0].wall.get(e, nw)?;
            f.wall
                .extend(codes.iter().map(|c| crate::detail::wall_of(*c) as u32));
            f.p.resize(n + nw, 0.0);
            f.rho.resize(n + nw, self.rho0);
            f.surface.resize(n + nw, false);
            if l.several {
                f.volume.extend(self.walls[0].volume.get(e, nw)?);
            }
            if l.fluids {
                f.fluid.resize(n + nw, self.kinds.len() as u8);
            }
            if !f.nozzle.is_empty() {
                f.nozzle.resize(n + nw, 0);
            }
            f.id.extend((0..nw).map(|i| (n + i) as u32));
        }
        Ok(f)
    }

    fn checkpoint(&mut self) -> Result<Checkpoint, Error> {
        let (n, nw) = (self.n, self.nw);
        let (l, w) = (self.liquid[0], self.walls[0]);
        let m = &self.limits;
        let head = Head {
            heats: None,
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
            sizes: self.field.as_ref().map(|_| self.counts.into()),
            fluids: self.kinds.len(),
            loads: self.mean.clone(),
            level: self.level,
            reference: self.reference[0],
            nozzles: self.nozzles.state(self.listed_at),
            next: if self.nozzles.is_empty() {
                0
            } else {
                self.counts.next
            },
            given: if self.nozzles.is_empty() {
                0.0
            } else {
                self.given
            },
        };
        let own = |n: usize| if l.several { n } else { 0 };
        let e = &mut self.e;
        Ok(Checkpoint {
            t: Vec::new(),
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
            m: l.m.get(e, l.masses(n))?,
            h: l.h.get(e, own(n))?,
            wall_volume: w.volume.get(e, own(nw))?,
            wall_h: w.h.get(e, own(nw))?,
        })
    }

    fn sampled(&mut self) -> crate::detail::Sampled {
        std::mem::take(&mut self.row)
    }

    fn probe(&mut self) -> Result<crate::detail::Probe, Error> {
        let frame = self.frame(true)?;
        let (n, nw) = (self.n, self.nw);
        let (l, w) = (self.liquid[0], self.walls[0]);
        let e = &mut self.e;
        let normal = |v: &[R; 4]| [0, 1, 2].map(|d| v[d].to_f64());
        Ok(crate::detail::Probe {
            frame,
            normal: self.wn.get(e, nw)?.iter().map(normal).collect(),
            depth: w.depth.get(e, nw)?,
            code: w.wall.get(e, nw)?,
            mass: self.mass,
            m: l.m.get(e, l.masses(n))?,
            volume: self.volume,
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
            changed: [self.counts.split, self.counts.merged],
            sound_speed: self.c0,
            neighbours: all / n.max(1) as f64,
            friction_iterations: None,
            seconds: self.seconds,
            passes: self.passes,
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

#[cfg(test)]
mod tests;
