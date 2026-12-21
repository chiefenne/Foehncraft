//! The multigrid refresh on a device (D498 stage B): the arrays of a plan
//! uploaded to a device ([`foehncraft_fv::amg::Plan::upload`]), the fine
//! matrix gathered from the slots of the assembly, and the refresh by the
//! kernel entries give bitwise the hierarchy of the host refresh, for
//! smoothed aggregation (of the matrix and of its symmetric part) and the
//! reduction multigrid. The device here is the host (`HostDevice`); a GPU
//! executor runs the same entries (`tools/check/gpu_multigrid_refresh.py`).

use foehncraft_fv::Discretisation;
use foehncraft_fv::amg::device::{FineSlots, MgDevice};
use foehncraft_fv::amg::{AmgSettings, Csr, Hierarchy, ReductionSettings, refresh};
use foehncraft_fv::backend::cpu::{CpuBackend, HostDevice};
use foehncraft_fv::backend::{Backend, FaceSettings, V};
use foehncraft_fv::verify::*;
use foehncraft_kernels::entry::{Entry, Raw};
use foehncraft_mesh::generate::Kind;

/// The host device with the product entry as a GPU runs it (the columns
/// found by a galloping search, not a position map): the whole refresh as
/// the GPU computes it.
#[derive(Default)]
struct AsGpu(HostDevice);

impl MgDevice for AsGpu {
    fn mg_launch<K: Entry>(&mut self, n: usize, a: &K::Args) -> anyhow::Result<()> {
        self.0.mg_launch::<K>(n, a)
    }
    fn mg_zeros(&mut self, n: usize) -> anyhow::Result<Raw<f64>> {
        self.0.mg_zeros(n)
    }
    fn mg_f64(&mut self, v: &[f64]) -> anyhow::Result<Raw<f64>> {
        self.0.mg_f64(v)
    }
    fn mg_u32(&mut self, v: &[u32]) -> anyhow::Result<Raw<u32>> {
        self.0.mg_u32(v)
    }
    fn mg_read(&mut self, r: Raw<f64>) -> anyhow::Result<Vec<f64>> {
        self.0.mg_read(r)
    }
    fn mg_write(&mut self, r: Raw<f64>, v: &[f64]) -> anyhow::Result<()> {
        self.0.mg_write(r, v)
    }
}

/// The assembled convection–diffusion matrix (slots of the sliced ELL) of
/// the manufactured problem at cell Péclet number `peclet` (0: diffusion
/// only, symmetric).
fn assembled(kind: Kind, refine: u32, peclet: f64) -> (Discretisation, Vec<f64>) {
    let (m, g) = test_mesh(kind, 3, 4, refine, 0.15).unwrap();
    let mut p = mms_problem(3);
    let speed = p.velocity.iter().map(|v| v * v).sum::<f64>().sqrt();
    let h = 1.0 / (4 << refine) as f64;
    if peclet == 0.0 {
        p.velocity = [0.0; 3];
        p.diffusivity = 1.0;
    } else {
        p.diffusivity = speed * h / peclet;
    }
    let d = Discretisation::new(&m, &g, &p).unwrap();
    let mut be = CpuBackend::new(d.clone(), None).unwrap();
    be.upload(V::Phi, &vec![0.0; be.n_cells()]).unwrap();
    be.gradient().unwrap();
    be.faces(FaceSettings {
        blend: 0.0,
        central: 0.0,
        beta: 0.0,
        nonorth: false,
        nonorth_limit: -1.0,
    })
    .unwrap();
    be.assemble(1.0).unwrap();
    let val = be.matrix_values().unwrap();
    (d, val)
}

/// Other values on the same pattern: S A S with s_i = 1 + 0.05 sin(i),
/// which keeps the strong connections of smoothed aggregation.
fn changed(d: &Discretisation, val: &[f64]) -> Vec<f64> {
    let s = |i: usize| 1.0 + 0.05 * (i as f64).sin();
    let mut v = val.to_vec();
    for c in 0..d.n_cells {
        let lo = d.cell_ptr[c] as usize;
        let hi = d.cell_ptr[c + 1] as usize;
        let len = 1 + d.cell_faces[lo..hi]
            .iter()
            .filter(|&&e| foehncraft_kernels::unpack_face(e).0 < d.n_interior)
            .count();
        for j in 0..len {
            let q = d.sell.pos(c, j);
            v[q] *= s(c) * s(d.sell.col[q] as usize);
        }
    }
    v
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

fn same(x: &Csr, y: &Csr, what: &str) {
    assert!(x.same_pattern(y), "{what}: pattern");
    assert_eq!(bits(&x.val), bits(&y.val), "{what}: values");
}

fn same_hierarchy(g: &Hierarchy, w: &Hierarchy, what: &str) {
    assert_eq!(g.levels.len(), w.levels.len(), "{what}: levels");
    for (l, (x, y)) in g.levels.iter().zip(&w.levels).enumerate() {
        same(&x.a, &y.a, &format!("{what} level {l} A"));
        same(&x.p, &y.p, &format!("{what} level {l} P"));
        same(&x.r, &y.r, &format!("{what} level {l} R"));
        assert_eq!(bits(&x.dinv), bits(&y.dinv), "{what} level {l} D⁻¹");
        assert_eq!(
            x.lambda_max.to_bits(),
            y.lambda_max.to_bits(),
            "{what} level {l} λ"
        );
        assert_eq!(x.steps, y.steps, "{what} level {l} steps");
    }
    assert_eq!(g.coarse_n, w.coarse_n, "{what}: coarsest size");
    assert_eq!(bits(&g.coarse_inv), bits(&w.coarse_inv), "{what}: inverse");
}

enum Kindly {
    Aggregation(AmgSettings, bool),
    Reduction(ReductionSettings),
}

/// A setup with a plan: the hierarchy and whether it was a refresh.
type Setup = dyn Fn(Csr, &mut Option<refresh::Plan>) -> (Hierarchy, bool);

fn check(name: &str, d: &Discretisation, val: &[f64], how: Kindly) {
    let fine = |v: &[f64], sym: bool| {
        let a = d.matrix_csr(v);
        if sym { a.symmetric_part() } else { a }
    };
    let new = changed(d, val);
    let (sym, setup): (bool, Box<Setup>) = match how {
        Kindly::Aggregation(s, sym) => (
            sym,
            Box::new(move |a, p| refresh::aggregation(a, &s, p).unwrap()),
        ),
        Kindly::Reduction(s) => (
            false,
            Box::new(move |a, p| refresh::reduction(a, &s, p).unwrap()),
        ),
    };
    let mut plan = None;
    let (_, refreshed) = setup(fine(val, sym), &mut plan);
    assert!(!refreshed, "{name}: first setup");
    let mut device_plan = plan.clone().unwrap();
    let plan_before = device_plan.clone();
    // the host refresh of stage A's interface
    let (host, refreshed) = setup(fine(&new, sym), &mut plan);
    assert!(refreshed, "{name}: the host refreshes");
    // the same on a device from the slots of the assembly
    let mut dev = HostDevice::default();
    let slots = FineSlots::new(d, sym).unwrap();
    let dp = device_plan.upload(&mut dev, &slots).unwrap();
    let src = dev.mg_f64(&new).unwrap();
    let out = device_plan
        .refresh_on_device(&mut dev, &dp, src)
        .unwrap()
        .unwrap_or_else(|| panic!("{name}: the device refreshes"));
    assert_eq!(out.levels.len(), host.levels.len(), "{name}: levels");
    let got = device_plan.download(&mut dev, out).unwrap();
    same_hierarchy(&got, &host, name);
    // the same with the product entry of a GPU
    let mut gpu = AsGpu::default();
    let mut gpu_plan = plan_before.clone();
    let gdp = gpu_plan.upload(&mut gpu, &slots).unwrap();
    let src = gpu.mg_f64(&new).unwrap();
    let out = gpu_plan
        .refresh_on_device(&mut gpu, &gdp, src)
        .unwrap()
        .unwrap_or_else(|| panic!("{name}: the device refreshes with the product entry"));
    let got = gpu_plan.download(&mut gpu, out).unwrap();
    same_hierarchy(&got, &host, &format!("{name}, product entry"));
    // the matrix of the full setup itself: a full setup, not a refresh
    let src = dev.mg_f64(val).unwrap();
    assert!(
        device_plan
            .refresh_on_device(&mut dev, &dp, src)
            .unwrap()
            .is_none(),
        "{name}: the full setup's matrix"
    );
    eprintln!(
        "{name}: {} cells, {} levels, plan {} kB",
        d.n_cells,
        host.levels.len(),
        device_plan.bytes() / 1024
    );
}

#[test]
fn device_refresh_is_the_host_refresh() {
    for kind in [Kind::Hex, Kind::Poly] {
        let (d, val) = assembled(kind, 2, 0.0);
        check(
            &format!("{} smoothed", kind.name()),
            &d,
            &val,
            Kindly::Aggregation(AmgSettings::default(), false),
        );
        let (d, val) = assembled(kind, 2, 20.0);
        check(
            &format!("{} smoothed, symmetric part", kind.name()),
            &d,
            &val,
            Kindly::Aggregation(AmgSettings::default(), true),
        );
        check(
            &format!("{} reduction", kind.name()),
            &d,
            &val,
            Kindly::Reduction(ReductionSettings::default()),
        );
    }
}

/// The product entry as a GPU runs it (columns found by a galloping
/// search in the row of the product) gives the bits of the host's product
/// (columns found in a position map), on the Galerkin products of a real
/// hierarchy: A P and R (A P).
#[test]
fn product_entry_is_the_host_product() {
    use foehncraft_kernels::amg_refresh::{Pattern, ProductArgs};
    let (d, val) = assembled(Kind::Poly, 2, 0.0);
    let h = foehncraft_fv::amg::build(d.matrix_csr(&val), &AmgSettings::default()).unwrap();
    let mut dev = HostDevice::default();
    let upload = |dev: &mut HostDevice, m: &Csr| {
        let ptr: Vec<u32> = m.row_ptr.iter().map(|&p| p as u32).collect();
        let pat = Pattern {
            ptr: dev.mg_u32(&ptr).unwrap(),
            col: dev.mg_u32(&m.col).unwrap(),
        };
        (pat, dev.mg_f64(&m.val).unwrap())
    };
    let mut terms = 0;
    for l in &h.levels {
        for (a, b) in [(&l.a, &l.p), (&l.r, &l.a.matmul(&l.p))] {
            let c = a.matmul(b);
            let (ap, av) = upload(&mut dev, a);
            let (bp, bv) = upload(&mut dev, b);
            let (cp, _) = upload(&mut dev, &c);
            let args = |out| ProductArgs {
                a: ap,
                a_val: av,
                b: bp,
                b_val: bv,
                c: cp,
                out,
            };
            let x = dev.mg_zeros(c.nnz()).unwrap();
            let y = dev.mg_zeros(c.nnz()).unwrap();
            dev.mg_launch::<foehncraft_kernels::amg_refresh::Product>(c.n_rows, &args(x))
                .unwrap();
            dev.mg_product(c.n_rows, &args(y)).unwrap();
            let (x, y) = (dev.mg_read(x).unwrap(), dev.mg_read(y).unwrap());
            assert_eq!(bits(&x), bits(&y), "product of {} rows", c.n_rows);
            assert_eq!(bits(&y), bits(&c.val), "the host's matmul");
            terms += c.nnz();
        }
    }
    assert!(terms > 0);
}

/// The full setup in stages (D498 stage C) as a GPU executor runs it
/// ([`refresh::Plan::staged_on`] with the product entry of a GPU, then
/// refreshes from the slots of the assembly) gives bitwise the hierarchy of
/// the same steps on the host ([`refresh::staged`]), for smoothed
/// aggregation (of the matrix and of its symmetric part) and the reduction
/// multigrid.
#[test]
fn staged_setup_on_a_device_is_the_host_one() {
    use foehncraft_fv::amg::Seed;
    let (d, val) = assembled(Kind::Poly, 2, 0.0);
    let (dc, valc) = assembled(Kind::Poly, 2, 20.0);
    for (name, d, val, seed, sym) in [
        (
            "smoothed",
            &d,
            &val,
            Seed::AggregationStaged(AmgSettings::default()),
            false,
        ),
        (
            "smoothed, symmetric part",
            &dc,
            &valc,
            Seed::AggregationStaged(AmgSettings::default()),
            true,
        ),
        (
            "reduction",
            &dc,
            &valc,
            Seed::ReductionStaged(ReductionSettings::default()),
            false,
        ),
    ] {
        let fine = |v: &[f64]| {
            let a = d.matrix_csr(v);
            if sym { a.symmetric_part() } else { a }
        };
        // the host
        let mut plan = None;
        let (host_full, refreshed) = refresh::staged(fine(val), &seed, &mut plan).unwrap();
        assert!(!refreshed, "{name}: full setup");
        let new = changed(d, val);
        let (host_new, refreshed) = refresh::staged(fine(&new), &seed, &mut plan).unwrap();
        assert!(refreshed, "{name}: refresh");
        // the device
        let mut gpu = AsGpu::default();
        let slots = FineSlots::new(d, sym).unwrap();
        let (mut p, mut dp, out) =
            refresh::Plan::staged_on(&mut gpu, fine(val), &seed, &slots, None).unwrap();
        let got = p.download(&mut gpu, out).unwrap();
        same_hierarchy(&got, &host_full, &format!("{name}: full setup"));
        let src = gpu.mg_f64(&new).unwrap();
        let (out, rebuilt) = p
            .refresh_or_rebuild(&mut gpu, &mut dp, src)
            .unwrap()
            .unwrap_or_else(|| panic!("{name}: the device refreshes"));
        assert!(!rebuilt, "{name}: no partial rebuild");
        let got = p.download(&mut gpu, out).unwrap();
        same_hierarchy(&got, &host_new, &format!("{name}: refresh"));
        // the matrix of the full setup: a full setup is due
        let src = gpu.mg_f64(val).unwrap();
        assert!(
            p.refresh_or_rebuild(&mut gpu, &mut dp, src)
                .unwrap()
                .is_none()
        );
    }
}
