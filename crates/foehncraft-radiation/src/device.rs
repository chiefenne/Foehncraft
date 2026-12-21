//! Devices that move the bundles (D259): the GPU backend registered by
//! `foehncraft_cuda::register`, and the same data path on the CPU threads.
//!
//! A device receives the emitters of a launch as flat records
//! ([`emitter_words`](foehncraft_kernels::radiation::emitter_words)) and
//! emits their bundles itself (GPU plan G5: 40 bytes per emitter go to the
//! device instead of 184 bytes per bundle), or it receives the bundles as
//! flat records
//! ([`Bundle::to_words`](foehncraft_kernels::radiation::Bundle::to_words),
//! emitted on the host: [`HostEmission`]). It runs the kernel body of
//! `foehncraft_kernels::radiation` on each bundle and returns the integer
//! tallies per batch. Integer sums do not depend on the order of the
//! additions, and the emission is the same kernel body on the host and on
//! the device, so every device gives bitwise the tallies of the CPU
//! threads.

use foehncraft_kernels::radiation::{
    BUNDLE_WORDS, EMITTER_WORDS, Emission, Medium, Shapes, Tally, emit, emit_at, transport,
    transport_words, weight,
};
use foehncraft_kernels::walk::WalkMesh;
use rayon::prelude::*;
use std::path::Path;
use std::sync::atomic::{AtomicI64, Ordering};

/// The tallies of one launch: quanta per batch and cell, per batch and
/// boundary face (arriving and absorbed), batch-major, and the escaped,
/// roulette and lost quanta.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct DeviceTallies {
    /// Absorbed per batch and cell (`batch × n_cells + cell`).
    pub cell: Vec<i64>,
    /// Arriving per batch and boundary face.
    pub incident: Vec<i64>,
    /// Absorbed per batch and boundary face.
    pub absorbed: Vec<i64>,
    /// Escaped, roulette, lost.
    pub ledger: [i64; 3],
}

/// A launch whose bundles the device emits: the shapes of the mesh, the
/// emitter records ([`EMITTER_WORDS`] words each, sorted by their first
/// bundle) and what the bundles of the call share.
#[derive(Debug, Clone, Copy)]
pub struct Launch<'a> {
    /// Where bundles start; the same for every launch on one mesh (a GPU
    /// uploads them with its first launch).
    pub shapes: Shapes<'a>,
    /// The emitter records.
    pub emitters: &'a [u64],
    /// Bundles of all emitters.
    pub bundles: u64,
    /// Call, batches and kind of points.
    pub emission: Emission,
}

impl Launch<'_> {
    /// The bundles of the launch as flat records, emitted on the host
    /// threads: what a device emits itself, bit for bit.
    pub fn bundle_words(&self, m: &WalkMesh<'_>) -> Vec<u64> {
        self.emitters
            .par_chunks_exact(EMITTER_WORDS)
            .flat_map_iter(|e| {
                let (id, cell, face) = (e[0], e[1] as u32, (e[1] >> 32) as u32);
                let (quanta, bundles) = (e[2] as i64, e[3] as u32);
                (0..bundles).flat_map(move |k| {
                    let w = weight(quanta, bundles, k);
                    emit(&self.shapes, m, id, cell, face, k, w, &self.emission).to_words()
                })
            })
            .collect()
    }
}

/// A device that moves bundles to their end.
pub trait Transport: Send {
    /// Name of the device (`cuda`, `cpu-device-path`).
    fn name(&self) -> &str;

    /// Moves every bundle of `words` ([`BUNDLE_WORDS`] words each) on the
    /// mesh `m` (a GPU holds its own copy, uploaded when it was created)
    /// through the medium `md`, and returns the tallies of `batches`
    /// batches.
    fn run(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        words: &[u64],
        call: u64,
        batches: usize,
    ) -> anyhow::Result<DeviceTallies>;

    /// Emits the bundles of the launch `l` and moves them to their end.
    /// A device without an emission of its own has them emitted on the
    /// host and takes their records ([`Transport::run`]).
    fn run_emitters(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        l: &Launch<'_>,
    ) -> anyhow::Result<DeviceTallies> {
        let words = l.bundle_words(m);
        self.run(m, md, &words, l.emission.call, l.emission.batches as usize)
    }
}

/// Builds a GPU device for a walk mesh on device `ordinal` from the kernel
/// module (for CUDA the PTX file of `gpu/ptx-kernels/build.py`).
pub type GpuFactory = fn(&WalkMesh<'_>, usize, &Path) -> anyhow::Result<Box<dyn Transport>>;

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

/// The name of the first registered GPU backend, if any.
pub fn gpu_backend() -> Option<&'static str> {
    GPU.lock()
        .unwrap_or_else(|e| e.into_inner())
        .first()
        .map(|g| g.0)
}

/// The GPU device `name` (`None`: the first registered one).
pub(crate) fn create_gpu(
    name: Option<&str>,
    m: &WalkMesh<'_>,
    ordinal: usize,
    ptx: &Path,
) -> anyhow::Result<Box<dyn Transport>> {
    let f = {
        let g = GPU.lock().unwrap_or_else(|e| e.into_inner());
        match name {
            Some(n) => g.iter().find(|x| x.0 == n).map(|x| x.1),
            None => g.first().map(|x| x.1),
        }
    };
    match f {
        Some(f) => f(m, ordinal, ptx),
        None => anyhow::bail!(
            "this build has no {} backend; build with `--features cuda` or `--features hip`",
            name.map_or("GPU".to_string(), |n| format!("`{n}`"))
        ),
    }
}

/// A GPU device for the walk mesh `m` on the backend `name` (`cuda`, `hip`;
/// `None`: the first registered one), device `ordinal`, with the kernel
/// module `ptx`. The device holds its own copy of the mesh, so it outlives
/// the domain it was made from: a coupling makes it once and lends it to
/// the domain of each call ([`Lent`], [`crate::Domain::gpu_device`]).
pub(crate) fn gpu_device(
    name: Option<&str>,
    m: &WalkMesh<'_>,
    ordinal: usize,
    ptx: &Path,
) -> anyhow::Result<Box<dyn Transport>> {
    create_gpu(name, m, ordinal, ptx)
}

/// What the launches of a device cost ([`Metered`]): the time on the device
/// with its copies, and the bytes that went to it (the medium, and the
/// emitter records with the shapes of the mesh once, or the bundle
/// records) and came back (the integer tallies).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct DeviceUse {
    /// Launches.
    pub launches: u64,
    /// Bundles of the launches.
    pub bundles: u64,
    /// Wall-clock time of the launches with their copies (s).
    pub seconds: f64,
    /// Bytes copied to the device.
    pub bytes_up: u64,
    /// Bytes copied from the device.
    pub bytes_down: u64,
}

/// A device with a book of its use (GPU plan G5): every launch adds its
/// time and its copies to [`Metered::used`]. The bytes are those of the
/// data path, so [`CpuDevicePath`] books what a GPU copies.
pub struct Metered {
    device: Box<dyn Transport>,
    /// The use so far.
    pub used: DeviceUse,
    /// The shapes of the mesh went to the device.
    shapes: bool,
}

impl Metered {
    /// `device` with an empty book.
    pub fn new(device: Box<dyn Transport>) -> Self {
        Self {
            device,
            used: DeviceUse::default(),
            shapes: false,
        }
    }
}

impl std::fmt::Debug for Metered {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Metered")
            .field("device", &self.device.name())
            .field("used", &self.used)
            .finish()
    }
}

impl Transport for Metered {
    fn name(&self) -> &str {
        self.device.name()
    }

    fn run(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        words: &[u64],
        call: u64,
        batches: usize,
    ) -> anyhow::Result<DeviceTallies> {
        let start = std::time::Instant::now();
        let t = self.device.run(m, md, words, call, batches)?;
        self.book(
            start,
            md,
            (words.len() / BUNDLE_WORDS) as u64,
            8 * words.len(),
            &t,
        );
        Ok(t)
    }

    fn run_emitters(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        l: &Launch<'_>,
    ) -> anyhow::Result<DeviceTallies> {
        let start = std::time::Instant::now();
        let t = self.device.run_emitters(m, md, l)?;
        let sh = &l.shapes;
        let shapes = if self.shapes {
            0
        } else {
            4 * (sh.tet_ptr.len() + sh.tri_ptr.len())
                + 8 * (sh.tet.len() + sh.tet_cdf.len() + sh.tri_cdf.len())
        };
        self.shapes = true;
        self.book(start, md, l.bundles, 8 * l.emitters.len() + shapes, &t);
        Ok(t)
    }
}

impl Metered {
    /// Books one launch of `bundles` bundles that sent `records` bytes of
    /// bundle or emitter records beside the medium.
    fn book(
        &mut self,
        start: std::time::Instant,
        md: &Medium<'_>,
        bundles: u64,
        records: usize,
        t: &DeviceTallies,
    ) {
        let u = &mut self.used;
        u.launches += 1;
        u.bundles += bundles;
        u.seconds += start.elapsed().as_secs_f64();
        u.bytes_up += (records
            + 8 * (md.kappa.len()
                + md.emissivity.len()
                + 3 * md.normal.len()
                + md.sigma.len()
                + md.asymmetry.len()
                + 3 * md.shift.len())
            + md.wall.len()
            + 4 * md.partner.len()) as u64;
        u.bytes_down += (8 * (t.cell.len() + t.incident.len() + t.absorbed.len() + 3)) as u64;
    }
}

/// A device on loan for the calls of one [`crate::Domain`]: the owner keeps
/// the device (and its copy of the mesh on a GPU) over many domains.
pub struct Lent<'a>(pub &'a mut dyn Transport);

impl Transport for Lent<'_> {
    fn name(&self) -> &str {
        self.0.name()
    }

    fn run(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        words: &[u64],
        call: u64,
        batches: usize,
    ) -> anyhow::Result<DeviceTallies> {
        self.0.run(m, md, words, call, batches)
    }

    fn run_emitters(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        l: &Launch<'_>,
    ) -> anyhow::Result<DeviceTallies> {
        self.0.run_emitters(m, md, l)
    }
}

/// A device whose bundles are emitted on the host: it takes only their
/// records, as every device did before the emission moved to the device
/// (GPU plan G5). The reference of the emission on a device, and what
/// `FOEHN_HOST_EMISSION=1` makes of the device of a coupled run.
pub struct HostEmission<T: Transport>(pub T);

impl<T: Transport> Transport for HostEmission<T> {
    fn name(&self) -> &str {
        self.0.name()
    }

    fn run(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        words: &[u64],
        call: u64,
        batches: usize,
    ) -> anyhow::Result<DeviceTallies> {
        self.0.run(m, md, words, call, batches)
    }
}

/// The device data path on the CPU threads: flat records in, the kernel
/// body of the PTX entry per record, integer tallies out. It checks the
/// path of the GPU without a GPU.
#[derive(Debug, Default)]
pub struct CpuDevicePath;

struct Atomics<'a> {
    cell: &'a [AtomicI64],
    incident: &'a [AtomicI64],
    absorbed: &'a [AtomicI64],
    ledger: &'a [AtomicI64; 3],
    nc: usize,
    nb: usize,
}

impl Tally for Atomics<'_> {
    fn cell(&self, batch: u32, cell: usize, q: i64) {
        self.cell[batch as usize * self.nc + cell].fetch_add(q, Ordering::Relaxed);
    }

    fn wall(&self, batch: u32, face: usize, incident: i64, absorbed: i64) {
        let i = batch as usize * self.nb + face;
        self.incident[i].fetch_add(incident, Ordering::Relaxed);
        self.absorbed[i].fetch_add(absorbed, Ordering::Relaxed);
    }

    fn escaped(&self, q: i64) {
        self.ledger[0].fetch_add(q, Ordering::Relaxed);
    }

    fn roulette(&self, q: i64) {
        self.ledger[1].fetch_add(q, Ordering::Relaxed);
    }

    fn lost(&self, q: i64) {
        self.ledger[2].fetch_add(q, Ordering::Relaxed);
    }
}

impl CpuDevicePath {
    /// Runs `body` for each of `n` bundles on the threads and returns the
    /// tallies of `batches` batches.
    fn launch(
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        n: usize,
        batches: usize,
        body: impl Fn(usize, &Atomics<'_>) + Sync,
    ) -> DeviceTallies {
        let (nc, nb) = (m.n_cells, md.normal.len());
        let zeros = |n: usize| -> Vec<AtomicI64> { (0..n).map(|_| AtomicI64::new(0)).collect() };
        let (cell, incident, absorbed) = (
            zeros(batches * nc),
            zeros(batches * nb),
            zeros(batches * nb),
        );
        let ledger = [AtomicI64::new(0), AtomicI64::new(0), AtomicI64::new(0)];
        let t = Atomics {
            cell: &cell,
            incident: &incident,
            absorbed: &absorbed,
            ledger: &ledger,
            nc,
            nb,
        };
        (0..n).into_par_iter().for_each(|i| body(i, &t));
        let take = |v: Vec<AtomicI64>| v.into_iter().map(AtomicI64::into_inner).collect();
        DeviceTallies {
            cell: take(cell),
            incident: take(incident),
            absorbed: take(absorbed),
            ledger: ledger.map(AtomicI64::into_inner),
        }
    }
}

impl Transport for CpuDevicePath {
    fn name(&self) -> &str {
        "cpu-device-path"
    }

    fn run(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        words: &[u64],
        call: u64,
        batches: usize,
    ) -> anyhow::Result<DeviceTallies> {
        anyhow::ensure!(
            words.len().is_multiple_of(BUNDLE_WORDS),
            "incomplete bundle records"
        );
        Ok(Self::launch(
            m,
            md,
            words.len() / BUNDLE_WORDS,
            batches,
            |i, t| {
                transport_words(m, md, words, i, call, t);
            },
        ))
    }

    fn run_emitters(
        &mut self,
        m: &WalkMesh<'_>,
        md: &Medium<'_>,
        l: &Launch<'_>,
    ) -> anyhow::Result<DeviceTallies> {
        anyhow::ensure!(
            l.emitters.len().is_multiple_of(EMITTER_WORDS),
            "incomplete emitter records"
        );
        let em = l.emission;
        Ok(Self::launch(
            m,
            md,
            l.bundles as usize,
            em.batches as usize,
            |i, t| {
                // the body of the PTX entry: emit bundle i, move it
                let mut b = emit_at(&l.shapes, m, l.emitters, i, &em);
                transport(m, md, &mut b, em.call, t);
            },
        ))
    }
}
