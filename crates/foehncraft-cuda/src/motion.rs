//! The geometry of a moving mesh (engine stage EN0, L55) on an NVIDIA GPU:
//! the entries `motion_nodes`, `motion_faces` and `motion_cells` of
//! `gpu/ptx-kernels`, one GPU thread per node, face or cell. The epoch
//! mesh (rest positions, weights, topology) is uploaded once; each call
//! uploads the displacement vectors of the bodies, runs the kernel bodies
//! that the CPU threads run (`foehncraft_kernels::motion`) and reads the
//! positions, the geometry and the swept volumes back. No reductions and
//! no fused multiply-adds, so the GPU gives the bits of the CPU (D31).

use anyhow::{Context, Result, ensure};
use cudarc::driver::{
    CudaContext, CudaFunction, CudaSlice, CudaStream, DevicePtr, DeviceRepr, LaunchConfig,
    PushKernelArg,
};
use cudarc::nvrtc::Ptx;
use foehncraft_flow::motion_device::{MotionDevice, Moved, Setup};
use foehncraft_fv::disc::Soa3;
use foehncraft_kernels::entry::{Raw, Raw3};
use foehncraft_kernels::motion::{CellArgs, FaceArgs, NodeArgs, RawTopology};
use std::path::Path;
use std::sync::Arc;

/// Threads per block.
const THREADS: u32 = 256;

/// An argument block as the kernel parameter (passed by value).
#[repr(transparent)]
struct Arg<T>(T);
// SAFETY: only instantiated for NodeArgs, FaceArgs and CellArgs, #[repr(C)]
// structs of a count and device addresses with lengths; the PTX entries
// take them by value with the same layout (one definition in
// foehncraft-kernels).
unsafe impl<T> DeviceRepr for Arg<T> {}

/// Three device arrays of one length.
struct Dev3 {
    x: CudaSlice<f64>,
    y: CudaSlice<f64>,
    z: CudaSlice<f64>,
    n: usize,
}

impl Dev3 {
    fn zeros(s: &Arc<CudaStream>, n: usize) -> Result<Self> {
        let m = n.max(1);
        Ok(Self {
            x: s.alloc_zeros::<f64>(m)?,
            y: s.alloc_zeros::<f64>(m)?,
            z: s.alloc_zeros::<f64>(m)?,
            n,
        })
    }

    fn of(s: &Arc<CudaStream>, v: &Soa3) -> Result<Self> {
        let mut d = Self::zeros(s, v.x.len())?;
        if d.n > 0 {
            s.memcpy_htod(v.x.as_slice(), &mut d.x)?;
            s.memcpy_htod(v.y.as_slice(), &mut d.y)?;
            s.memcpy_htod(v.z.as_slice(), &mut d.z)?;
        }
        Ok(d)
    }

    fn raw(&self, s: &Arc<CudaStream>) -> Raw3 {
        Raw3 {
            x: Raw::new(self.x.device_ptr(s).0, self.n),
            y: Raw::new(self.y.device_ptr(s).0, self.n),
            z: Raw::new(self.z.device_ptr(s).0, self.n),
        }
    }

    fn host(&self, s: &Arc<CudaStream>) -> Result<Soa3> {
        let get = |b: &CudaSlice<f64>| -> Result<Vec<f64>> {
            let mut v = s.clone_dtoh(b)?;
            v.truncate(self.n);
            Ok(v)
        };
        Ok(Soa3 {
            x: get(&self.x)?,
            y: get(&self.y)?,
            z: get(&self.z)?,
        })
    }
}

/// A device copy of an index array and its address.
struct Index {
    _buf: CudaSlice<u32>,
    raw: Raw<u32>,
}

fn index(s: &Arc<CudaStream>, v: &[u32]) -> Result<Index> {
    let buf = if v.is_empty() {
        s.alloc_zeros::<u32>(1)?
    } else {
        s.clone_htod(v)?
    };
    let raw = Raw::new(buf.device_ptr(s).0, v.len());
    Ok(Index { _buf: buf, raw })
}

/// One epoch mesh on one GPU.
pub struct CudaMotion {
    stream: Arc<CudaStream>,
    nodes: CudaFunction,
    faces: CudaFunction,
    cells: CudaFunction,
    bodies: usize,
    n_nodes: usize,
    n_faces: usize,
    n_cells: usize,
    topology: RawTopology,
    _index: [Index; 5],
    rest: Dev3,
    weights: CudaSlice<f64>,
    disp: CudaSlice<f64>,
    /// The positions of the call before, and those of this call.
    now: Dev3,
    new: Dev3,
    area: Dev3,
    centroid: Dev3,
    swept: CudaSlice<f64>,
    volume: CudaSlice<f64>,
    cell_centroid: Dev3,
}

impl CudaMotion {
    /// Uploads the epoch mesh of `setup` to GPU `ordinal` and loads the
    /// PTX module.
    pub fn new(setup: &Setup<'_>, ordinal: usize, ptx: &Path) -> Result<Self> {
        ensure!(
            ptx.exists(),
            "PTX module `{}` not found; build it with python3 gpu/ptx-kernels/build.py",
            ptx.display()
        );
        let ctx =
            CudaContext::new(ordinal).context("CUDA device (is the NVIDIA driver installed?)")?;
        let module = ctx
            .load_module(Ptx::from_src(std::fs::read_to_string(ptx)?))
            .context("loading the PTX module")?;
        let load = |name: &str| {
            module
                .load_function(name)
                .with_context(|| format!("entry point {name} (rebuild the PTX module)"))
        };
        let (nodes, faces, cells) = (
            load("motion_nodes")?,
            load("motion_faces")?,
            load("motion_cells")?,
        );
        let s = ctx.default_stream();
        let l = setup.layout;
        let ix = [
            index(&s, &l.face_ptr)?,
            index(&s, &l.face_nodes)?,
            index(&s, &l.face_flip)?,
            index(&s, &l.cell_ptr)?,
            index(&s, &l.cell_faces)?,
        ];
        let topology = RawTopology {
            face_ptr: ix[0].raw,
            face_nodes: ix[1].raw,
            face_flip: ix[2].raw,
            cell_ptr: ix[3].raw,
            cell_faces: ix[4].raw,
        };
        let (nn, nf, nc) = (l.n_nodes, l.n_faces(), l.n_cells());
        let weights = if setup.weights.is_empty() {
            s.alloc_zeros::<f64>(1)?
        } else {
            s.clone_htod(setup.weights)?
        };
        Ok(Self {
            nodes,
            faces,
            cells,
            bodies: setup.bodies,
            n_nodes: nn,
            n_faces: nf,
            n_cells: nc,
            topology,
            _index: ix,
            rest: Dev3::of(&s, setup.rest)?,
            weights,
            disp: s.alloc_zeros::<f64>((3 * setup.bodies).max(1))?,
            now: Dev3::of(&s, setup.rest)?,
            new: Dev3::zeros(&s, nn)?,
            area: Dev3::zeros(&s, nf)?,
            centroid: Dev3::zeros(&s, nf)?,
            swept: s.alloc_zeros::<f64>(nf.max(1))?,
            volume: s.alloc_zeros::<f64>(nc.max(1))?,
            cell_centroid: Dev3::zeros(&s, nc)?,
            stream: s,
        })
    }
}

fn config(n: usize) -> LaunchConfig {
    LaunchConfig {
        grid_dim: ((n as u32).div_ceil(THREADS).max(1), 1, 1),
        block_dim: (THREADS, 1, 1),
        shared_mem_bytes: 0,
    }
}

impl MotionDevice for CudaMotion {
    fn name(&self) -> &str {
        "cuda"
    }

    fn advance(&mut self, disp: &[[f64; 3]], sweep: bool) -> Result<Moved> {
        ensure!(
            disp.len() == self.bodies,
            "motion device: {} displacement vectors for {} bodies",
            disp.len(),
            self.bodies
        );
        let s = self.stream.clone();
        let d: Vec<f64> = disp.iter().flatten().copied().collect();
        if !d.is_empty() {
            s.memcpy_htod(d.as_slice(), &mut self.disp)?;
        }
        let new = self.new.raw(&s);
        let a = Arg(NodeArgs {
            n: self.n_nodes as u64,
            rest: self.rest.raw(&s),
            weights: Raw::new(self.weights.device_ptr(&s).0, self.bodies * self.n_nodes),
            disp: Raw::new(self.disp.device_ptr(&s).0, d.len()),
            out: new,
        });
        let mut l = s.launch_builder(&self.nodes);
        l.arg(&a);
        // SAFETY: motion_nodes takes (NodeArgs); its addresses are device
        // buffers of this device with n_nodes entries (bodies · n_nodes
        // weights, 3 · bodies displacements), alive until after the
        // synchronisation; the output is none of the inputs.
        unsafe { l.launch(config(self.n_nodes)) }?;
        let centroid = self.centroid.raw(&s);
        let a = Arg(FaceArgs {
            n: self.n_faces as u64,
            topology: self.topology,
            points: new,
            old: if sweep {
                self.now.raw(&s)
            } else {
                Raw3::default()
            },
            area: self.area.raw(&s),
            centroid,
            swept: Raw::new(self.swept.device_ptr(&s).0, self.n_faces),
        });
        let mut l = s.launch_builder(&self.faces);
        l.arg(&a);
        // SAFETY: motion_faces takes (FaceArgs); the topology was uploaded
        // from a mesh with n_nodes nodes and n_faces faces, the outputs
        // hold n_faces entries and are none of the inputs; the launch runs
        // after motion_nodes on the same stream.
        unsafe { l.launch(config(self.n_faces)) }?;
        let a = Arg(CellArgs {
            n: self.n_cells as u64,
            topology: self.topology,
            points: new,
            face_centroid: centroid,
            volume: Raw::new(self.volume.device_ptr(&s).0, self.n_cells),
            centroid: self.cell_centroid.raw(&s),
        });
        let mut l = s.launch_builder(&self.cells);
        l.arg(&a);
        // SAFETY: motion_cells takes (CellArgs); the outputs hold n_cells
        // entries and are none of the inputs; the launch runs after
        // motion_faces on the same stream.
        unsafe { l.launch(config(self.n_cells)) }?;
        s.synchronize()?;
        let cut = |b: &CudaSlice<f64>, n: usize| -> Result<Vec<f64>> {
            let mut v = s.clone_dtoh(b)?;
            v.truncate(n);
            Ok(v)
        };
        let moved = Moved {
            points: self.new.host(&s)?,
            face_area: self.area.host(&s)?,
            face_centroid: self.centroid.host(&s)?,
            cell_volume: cut(&self.volume, self.n_cells)?,
            cell_centroid: self.cell_centroid.host(&s)?,
            swept: if sweep {
                cut(&self.swept, self.n_faces)?
            } else {
                Vec::new()
            },
        };
        std::mem::swap(&mut self.now, &mut self.new);
        Ok(moved)
    }
}
