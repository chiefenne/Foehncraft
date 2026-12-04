//! The motion device (engine stage EN0, L55): it holds an epoch mesh of a
//! motion bundle (rest positions, weights, topology) and, for the
//! displacement vectors of the bodies at an angle, moves the nodes and
//! computes the geometry of the moved mesh and the volumes its faces swept
//! since the position before.
//!
//! The CPU threads and the GPU backends registered by
//! `foehncraft_cuda::register` and `foehncraft_hip::register` (entries
//! `motion_nodes`, `motion_faces`, `motion_cells` of `gpu/ptx-kernels`) run
//! the same kernel bodies of [`foehncraft_kernels::motion`], one node, face
//! or cell per thread with a fixed order of operations, so the GPU gives
//! the bits of the CPU, and both give the bits of the host geometry
//! ([`foehncraft_mesh::Geometry`], [`foehncraft_mesh::geometry::swept_volume`];
//! D31, D93).
//!
//! The device is a side device as the ones of the chemistry and the
//! radiation: it is not the flow device. In this stage the flow solver
//! still takes the moved mesh from the host and is built again on it in
//! every step (stage MS0); the device gives the node positions, the
//! geometry and the swept volumes of the step.

use anyhow::Result;
use foehncraft_fv::disc::Soa3;
use foehncraft_kernels::motion::{self as km, Points, Topology};
use foehncraft_mesh::{Geometry, Mesh};
use rayon::prelude::*;
use std::path::Path;

/// The faces and cells of a mesh as the kernel bodies read them.
#[derive(Debug, Clone, Default)]
pub struct Layout {
    /// Number of nodes.
    pub n_nodes: usize,
    /// Start of the node list of each face.
    pub face_ptr: Vec<u32>,
    /// Nodes of the faces in the node order of the global mesh.
    pub face_nodes: Vec<u32>,
    /// 1 for a face stored the other way round than in the global mesh;
    /// empty when no face is.
    pub face_flip: Vec<u32>,
    /// Start of the face list of each local cell.
    pub cell_ptr: Vec<u32>,
    /// Faces of the cells, packed with their orientation.
    pub cell_faces: Vec<u32>,
}

impl Layout {
    /// The layout of `mesh`.
    pub fn of(mesh: &Mesh) -> Self {
        let any_flip = mesh.face_flip.iter().any(|&f| f);
        let mut face_nodes = Vec::with_capacity(mesh.face_nodes.len());
        for f in 0..mesh.n_faces() {
            face_nodes.extend_from_slice(&mesh.face_global_order(f).0);
        }
        Self {
            n_nodes: mesh.n_points(),
            face_ptr: mesh.face_ptr.clone(),
            face_nodes,
            face_flip: if any_flip {
                mesh.face_flip.iter().map(|&f| u32::from(f)).collect()
            } else {
                Vec::new()
            },
            cell_ptr: mesh.cell_ptr.clone(),
            cell_faces: mesh.cell_faces.clone(),
        }
    }

    /// Number of faces.
    pub fn n_faces(&self) -> usize {
        self.face_ptr.len().saturating_sub(1)
    }

    /// Number of cells.
    pub fn n_cells(&self) -> usize {
        self.cell_ptr.len().saturating_sub(1)
    }

    /// As the kernel bodies take it.
    pub fn topology(&self) -> Topology<'_> {
        Topology {
            face_ptr: &self.face_ptr,
            face_nodes: &self.face_nodes,
            face_flip: &self.face_flip,
            cell_ptr: &self.cell_ptr,
            cell_faces: &self.cell_faces,
        }
    }
}

/// What a device is created with: an epoch mesh at rest and its weights.
#[derive(Debug, Clone, Copy)]
pub struct Setup<'a> {
    /// The faces and cells.
    pub layout: &'a Layout,
    /// The rest positions of the nodes.
    pub rest: &'a Soa3,
    /// The weights, body by body (`weights[b · nodes + i]`).
    pub weights: &'a [f64],
    /// Number of bodies.
    pub bodies: usize,
}

/// A mesh position as a device computed it.
#[derive(Debug, Clone, Default)]
pub struct Moved {
    /// The node positions.
    pub points: Soa3,
    /// Area vector of each face (out of the owner).
    pub face_area: Soa3,
    /// Centroid of each face.
    pub face_centroid: Soa3,
    /// Volume of each cell.
    pub cell_volume: Vec<f64>,
    /// Centroid of each cell.
    pub cell_centroid: Soa3,
    /// The volume each face swept from the position before (positive out
    /// of the owner); empty when the call asked for none.
    pub swept: Vec<f64>,
}

fn rows(s: &Soa3) -> Vec<[f64; 3]> {
    (0..s.x.len()).map(|i| [s.x[i], s.y[i], s.z[i]]).collect()
}

fn soa(v: Vec<[f64; 3]>) -> Soa3 {
    Soa3 {
        x: v.iter().map(|a| a[0]).collect(),
        y: v.iter().map(|a| a[1]).collect(),
        z: v.iter().map(|a| a[2]).collect(),
    }
}

/// `points` as three arrays.
pub fn soa_of(points: &[[f64; 3]]) -> Soa3 {
    soa(points.to_vec())
}

impl Moved {
    /// The node positions as the host mesh holds them.
    pub fn host_points(&self) -> Vec<[f64; 3]> {
        rows(&self.points)
    }

    /// The geometry as the host holds it, for a mesh with `halo` halo
    /// cells (their entries are zero, as after [`Geometry::compute`]).
    pub fn host_geometry(&self, halo: usize) -> Geometry {
        let mut cell_volume = self.cell_volume.clone();
        let mut cell_centroid = rows(&self.cell_centroid);
        cell_volume.resize(cell_volume.len() + halo, 0.0);
        cell_centroid.resize(cell_centroid.len() + halo, [0.0; 3]);
        Geometry {
            face_area: rows(&self.face_area),
            face_centroid: rows(&self.face_centroid),
            cell_volume,
            cell_centroid,
        }
    }
}

/// A device that moves one epoch mesh.
pub trait MotionDevice: Send {
    /// Name of the device (`cpu`, `cuda`, `hip`).
    fn name(&self) -> &str;

    /// Moves the nodes to x₀ + Σ_b w_b d_b with the displacement vectors
    /// `disp` of the bodies and computes the geometry there; with `sweep`
    /// also the volumes the faces swept from the position of the call
    /// before (the rest position before the first call).
    fn advance(&mut self, disp: &[[f64; 3]], sweep: bool) -> Result<Moved>;
}

/// Builds a GPU device on device `ordinal` from the kernel module (for
/// CUDA the PTX file of `gpu/ptx-kernels/build.py`).
pub type GpuFactory = fn(&Setup<'_>, usize, &Path) -> Result<Box<dyn MotionDevice>>;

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

/// The names of the registered GPU backends.
pub fn gpu_backends() -> Vec<&'static str> {
    GPU.lock()
        .unwrap_or_else(|e| e.into_inner())
        .iter()
        .map(|g| g.0)
        .collect()
}

/// The device `backend` (`cpu`, or a registered GPU backend with its
/// kernel module `ptx`) for the epoch mesh of `setup`.
pub fn create(backend: &str, setup: &Setup<'_>, ptx: &Path) -> Result<Box<dyn MotionDevice>> {
    let nodes = setup.layout.n_nodes;
    anyhow::ensure!(
        setup.rest.x.len() == nodes
            && setup.rest.y.len() == nodes
            && setup.rest.z.len() == nodes
            && setup.weights.len() == setup.bodies * nodes,
        "motion device: {} nodes, {} rest positions and {} weights for {} bodies",
        nodes,
        setup.rest.x.len(),
        setup.weights.len(),
        setup.bodies
    );
    if backend == "cpu" {
        return Ok(Box::new(CpuMotion::new(setup)));
    }
    let f = GPU
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .iter()
        .find(|g| g.0 == backend)
        .map(|g| g.1);
    match f {
        Some(f) => f(setup, 0, ptx),
        None => anyhow::bail!(
            "this build has no `{backend}` backend for the mesh motion; build with `--features \
             {backend}`"
        ),
    }
}

/// The CPU threads: every node, face and cell on its own, so any number of
/// threads gives the same bits.
pub struct CpuMotion {
    layout: Layout,
    rest: Soa3,
    weights: Vec<f64>,
    bodies: usize,
    /// The node positions of the call before.
    now: Soa3,
}

impl CpuMotion {
    /// The device for the epoch mesh of `setup`.
    pub fn new(setup: &Setup<'_>) -> Self {
        Self {
            layout: setup.layout.clone(),
            rest: setup.rest.clone(),
            weights: setup.weights.to_vec(),
            bodies: setup.bodies,
            now: setup.rest.clone(),
        }
    }
}

fn points(s: &Soa3) -> Points<'_> {
    Points {
        x: &s.x,
        y: &s.y,
        z: &s.z,
    }
}

impl MotionDevice for CpuMotion {
    fn name(&self) -> &str {
        "cpu"
    }

    fn advance(&mut self, disp: &[[f64; 3]], sweep: bool) -> Result<Moved> {
        anyhow::ensure!(
            disp.len() == self.bodies,
            "motion device: {} displacement vectors for {} bodies",
            disp.len(),
            self.bodies
        );
        let d: Vec<f64> = disp.iter().flatten().copied().collect();
        let t = self.layout.topology();
        let rest = points(&self.rest);
        let weights = &self.weights;
        let new = soa((0..self.layout.n_nodes)
            .into_par_iter()
            .map(|i| km::move_node(rest, weights, &d, i))
            .collect());
        let (p, old) = (points(&new), points(&self.now));
        let faces: Vec<([f64; 3], [f64; 3], f64)> = (0..self.layout.n_faces())
            .into_par_iter()
            .map(|f| {
                let (s, c) = km::face_area_centroid(&t, p, f);
                let v = if sweep {
                    km::face_swept(&t, old, p, f)
                } else {
                    0.0
                };
                (s, c, v)
            })
            .collect();
        let face_centroid = soa(faces.iter().map(|f| f.1).collect());
        let fc = points(&face_centroid);
        let cells: Vec<(f64, [f64; 3])> = (0..self.layout.n_cells())
            .into_par_iter()
            .map(|c| km::cell_volume_centroid(&t, p, fc, c))
            .collect();
        let moved = Moved {
            face_area: soa(faces.iter().map(|f| f.0).collect()),
            swept: if sweep {
                faces.iter().map(|f| f.2).collect()
            } else {
                Vec::new()
            },
            cell_volume: cells.iter().map(|c| c.0).collect(),
            cell_centroid: soa(cells.iter().map(|c| c.1).collect()),
            face_centroid,
            points: new.clone(),
        };
        self.now = new;
        Ok(moved)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use foehncraft_mesh::generate::{BoxSpec, Kind};
    use foehncraft_mesh::geometry::swept_volume;

    /// A box mesh of `kind` with weights that fall from 1 at z = 1 to 0 at
    /// z = 0 for body 0 and a second body that shears the mesh in x.
    fn case(kind: Kind) -> (Mesh, Vec<f64>) {
        let mut spec = BoxSpec::new(kind, 3, [4, 3, 5]);
        spec.perturb = 0.15;
        let mesh = spec.generate().unwrap();
        let n = mesh.n_points();
        let mut w = vec![0.0; 2 * n];
        for (i, x) in mesh.points.iter().enumerate() {
            w[i] = x[2];
            w[n + i] = x[1] * (1.0 - x[1]);
        }
        (mesh, w)
    }

    fn bits(v: &[f64]) -> Vec<u64> {
        v.iter().map(|x| x.to_bits()).collect()
    }

    fn bits3(v: &[[f64; 3]]) -> Vec<u64> {
        v.iter().flatten().map(|x| x.to_bits()).collect()
    }

    /// The device gives the bits of the host geometry and of the host swept
    /// volumes, on every cell type, and the space conservation law closes.
    #[test]
    fn the_cpu_device_gives_the_bits_of_the_host_geometry() {
        for kind in [Kind::Hex, Kind::Tet, Kind::Poly, Kind::Mixed] {
            let (mesh, w) = case(kind);
            let layout = Layout::of(&mesh);
            let rest = soa_of(&mesh.points);
            let setup = Setup {
                layout: &layout,
                rest: &rest,
                weights: &w,
                bodies: 2,
            };
            let mut dev = create("cpu", &setup, Path::new("")).unwrap();
            let mut host = mesh.clone();
            let mut before = Geometry::compute(&host);
            for (step, disp) in [
                [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
                [[0.0, 0.0, -0.21], [0.05, 0.0, 0.0]],
                [[0.0, 0.01, -0.43], [0.13, 0.0, 0.0]],
            ]
            .iter()
            .enumerate()
            {
                let m = dev.advance(disp, step > 0).unwrap();
                // the host: the same rule, then the reference geometry
                let n = mesh.n_points();
                let new: Vec<[f64; 3]> = mesh
                    .points
                    .iter()
                    .enumerate()
                    .map(|(i, x)| {
                        let mut y = *x;
                        for b in 0..2 {
                            for k in 0..3 {
                                y[k] += w[b * n + i] * disp[b][k];
                            }
                        }
                        y
                    })
                    .collect();
                let old = std::mem::replace(&mut host.points, new);
                let geo = Geometry::compute(&host);
                assert_eq!(bits3(&m.host_points()), bits3(&host.points), "{kind:?}");
                let g = m.host_geometry(mesh.n_halo);
                assert_eq!(bits3(&g.face_area), bits3(&geo.face_area), "{kind:?}");
                assert_eq!(bits3(&g.face_centroid), bits3(&geo.face_centroid));
                assert_eq!(bits(&g.cell_volume), bits(&geo.cell_volume), "{kind:?}");
                assert_eq!(bits3(&g.cell_centroid), bits3(&geo.cell_centroid));
                if step > 0 {
                    let swept: Vec<f64> = (0..mesh.n_faces())
                        .map(|f| swept_volume(&host, &old, &host.points, f))
                        .collect();
                    assert_eq!(bits(&m.swept), bits(&swept), "{kind:?}");
                    // Σ_f ±δV_f = ΔV in every cell, to round-off
                    for c in 0..mesh.n_cells {
                        let s: f64 = mesh
                            .cell_face_iter(c)
                            .map(|(f, nb)| if nb { -m.swept[f] } else { m.swept[f] })
                            .sum();
                        let dv = geo.cell_volume[c] - before.cell_volume[c];
                        assert!(
                            (s - dv).abs() < 1e-13 * geo.cell_volume[c],
                            "{kind:?} cell {c}: {s} {dv}"
                        );
                    }
                } else {
                    assert!(m.swept.is_empty());
                }
                before = geo;
            }
        }
    }

    #[test]
    fn a_missing_backend_and_wrong_sizes_are_errors() {
        let (mesh, w) = case(Kind::Hex);
        let layout = Layout::of(&mesh);
        let rest = soa_of(&mesh.points);
        let setup = Setup {
            layout: &layout,
            rest: &rest,
            weights: &w,
            bodies: 2,
        };
        let e = create("no-such-gpu", &setup, Path::new("")).err().unwrap();
        assert!(format!("{e}").contains("no `no-such-gpu` backend"), "{e}");
        let short = Setup { bodies: 3, ..setup };
        assert!(create("cpu", &short, Path::new("")).is_err());
        let mut dev = create("cpu", &setup, Path::new("")).unwrap();
        assert!(dev.advance(&[[0.0; 3]], false).is_err());
    }
}
