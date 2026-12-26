//! The derivative products of the whole residual on random data (steps 1
//! and 3 of the verification ladder D222): a perturbed mixed mesh of
//! hexahedra, prisms, tetrahedra and polyhedra, every kind of boundary face
//! and update rule the adjoint covers, a random state and random inputs.

use foehncraft_adjoint::model::{Inputs, Model, Vector};
use foehncraft_adjoint::precondition::{Settings, Simple};
use foehncraft_adjoint::reverse::Linearisation;
use foehncraft_core::Complex;
use foehncraft_fv::Discretisation;
use foehncraft_fv::disc::Soa3;
use foehncraft_fv::problem::{Boundary, Problem};
use foehncraft_kernels::flow as k;
use foehncraft_kernels::local::Scheme;
use foehncraft_mesh::Geometry;
use foehncraft_mesh::case::{MeshSection, build_mesh};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let x = self.0.wrapping_mul(0x2545_F491_4F6C_DD1D);
        (x >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.next()
    }
    fn pick<T: Copy>(&mut self, v: &[T]) -> T {
        v[((self.next() * v.len() as f64) as usize).min(v.len() - 1)]
    }
    fn vec(&mut self, n: usize, a: f64, b: f64) -> Vec<f64> {
        (0..n).map(|_| self.range(a, b)).collect()
    }
    fn vec3(&mut self, n: usize, s: f64) -> Vec<[f64; 3]> {
        (0..n).map(|_| [0; 3].map(|_| self.range(-s, s))).collect()
    }
}

/// The owned arrays of a model.
struct Fixture {
    disc: Discretisation,
    lsq_p: Soa3,
    mom_kind: Vec<u32>,
    flux_kind: Vec<u32>,
    ub_rule: Vec<u32>,
    pb_rule: Vec<u32>,
    u_mask: Vec<f64>,
    p_mask: Vec<f64>,
}

impl Fixture {
    fn new(cells: usize) -> Self {
        let sec: MeshSection = toml::from_str(&format!(
            "[generate]\ntype = \"mixed\"\ndimension = 3\nlower = [0.0, 0.0, 0.0]\n\
             upper = [1.0, 1.2, 0.9]\ncells = [{cells}, {cells}, {cells}]\nperturb = 0.2\nseed = 7\n"
        ))
        .unwrap();
        let (mesh, _, _) = build_mesh(&sec).unwrap();
        let geo = Geometry::compute(&mesh);
        let mut prob = Problem::default();
        for p in &mesh.boundaries {
            prob.boundary.insert(p.name.clone(), Boundary::value(0.0));
        }
        let disc = Discretisation::new(&mesh, &geo, &prob).unwrap();
        let nb = disc.n_faces - disc.n_interior;
        let mut r = Rng(0x1234_5678_9abc);
        // (momentum kind, flux kind, velocity rule, pressure rule, masks)
        type Kind = (u32, u32, u32, u32, f64, f64);
        const KINDS: [Kind; 9] = [
            // wall, velocity inlet, symmetry plane
            (
                k::MOM_FIXED,
                k::FLUX_FIXED,
                k::UB_FIXED,
                k::PB_EXTRAPOLATE,
                0.0,
                1.0,
            ),
            (
                k::MOM_FIXED,
                k::FLUX_FIXED,
                k::UB_FIXED,
                k::PB_EXTRAPOLATE,
                0.0,
                0.0,
            ),
            (
                k::MOM_SYMMETRY,
                k::FLUX_FIXED,
                k::UB_SYMMETRY,
                k::PB_EXTRAPOLATE,
                0.0,
                1.0,
            ),
            // pressure outlets: with the backflow treatments, plain
            (
                k::MOM_OUTFLOW,
                k::FLUX_PRESSURE,
                k::UB_OUTLET,
                k::PB_OUTLET,
                1.0,
                0.0,
            ),
            (
                k::MOM_OUTFLOW,
                k::FLUX_PRESSURE,
                k::UB_EXTRAPOLATE,
                k::PB_FIXED,
                1.0,
                0.0,
            ),
            (
                k::MOM_OUTFLOW,
                k::FLUX_PRESSURE_NO_BACKFLOW,
                k::UB_NO_BACKFLOW,
                k::PB_NO_BACKFLOW,
                1.0,
                0.0,
            ),
            (
                k::MOM_OUTFLOW,
                k::FLUX_PRESSURE_NO_BACKFLOW,
                k::UB_NO_BACKFLOW,
                k::PB_TOTAL_NO_BACKFLOW,
                1.0,
                0.0,
            ),
            // pressure inlets: total and static
            (
                k::MOM_FIXED,
                k::FLUX_PRESSURE,
                k::UB_FROM_FLUX,
                k::PB_TOTAL,
                0.0,
                0.0,
            ),
            (
                k::MOM_FIXED,
                k::FLUX_PRESSURE,
                k::UB_FROM_FLUX,
                k::PB_FIXED,
                0.0,
                0.0,
            ),
        ];
        // at most one face per cell whose pressure is extrapolated and read
        // by the gradient: with two the neighbours of a corner cell may not
        // determine it
        let mut taken = vec![false; disc.n_cells];
        let kinds: Vec<Kind> = (0..nb)
            .map(|fb| {
                let kind = r.pick(&KINDS);
                let c = disc.owner[disc.n_interior + fb] as usize;
                let extrapolates = kind.5 == 0.0
                    && [
                        k::PB_EXTRAPOLATE,
                        k::PB_NO_BACKFLOW,
                        k::PB_TOTAL_NO_BACKFLOW,
                    ]
                    .contains(&kind.3);
                if extrapolates && std::mem::replace(&mut taken[c], true) {
                    KINDS[0]
                } else {
                    kind
                }
            })
            .collect();
        Self {
            lsq_p: disc.lsq.clone(),
            mom_kind: kinds.iter().map(|k| k.0).collect(),
            flux_kind: kinds.iter().map(|k| k.1).collect(),
            ub_rule: kinds.iter().map(|k| k.2).collect(),
            pb_rule: kinds.iter().map(|k| k.3).collect(),
            u_mask: kinds.iter().map(|k| k.4).collect(),
            p_mask: kinds.iter().map(|k| k.5).collect(),
            disc,
        }
    }

    fn model(&self, scheme: Scheme, limited: bool, reference: Option<(usize, f64)>) -> Model<'_> {
        Model {
            disc: &self.disc,
            lsq_p: &self.lsq_p,
            mom_kind: &self.mom_kind,
            flux_kind: &self.flux_kind,
            ub_rule: &self.ub_rule,
            pb_rule: &self.pb_rule,
            u_mask: &self.u_mask,
            p_mask: &self.p_mask,
            scheme,
            eps2: if limited {
                self.disc.venkat_eps2(0.5)
            } else {
                Vec::new()
            },
            reference,
        }
    }

    fn vector(&self, r: &mut Rng) -> Vector<f64> {
        let d = &self.disc;
        Vector {
            u: r.vec3(d.n_cells, 1.0),
            p: r.vec(d.n_cells, -1.0, 1.0),
            // the size of ρ u·S
            m: (0..d.n_faces)
                .map(|f| {
                    let s = d.face_area.get(f);
                    let a = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                    a * r.range(0.1, 1.0) * r.pick(&[-1.0, 1.0])
                })
                .collect(),
        }
    }

    fn inputs(&self, r: &mut Rng, positive: bool) -> Inputs<f64> {
        let d = &self.disc;
        let (nc, nf) = (d.n_cells, d.n_faces);
        let nb = nf - d.n_interior;
        let (a, b) = if positive { (0.5, 1.5) } else { (-1.0, 1.0) };
        Inputs {
            rho: r.vec(nf, a, b),
            mu: r.vec(nf, 0.05 * a, 0.05 * b),
            ub: r.vec3(nb, 1.0),
            pset: r.vec(nb, -1.0, 1.0),
            source: r.vec3(nc, 1e-3),
            sink: r.vec(nc, 1e-3 * a, 1e-3 * b),
            reference: r.range(a, b),
        }
    }
}

fn dot(a: &Vector<f64>, b: &Vector<f64>) -> f64 {
    let t = a.zip(b, |x, y| x * y);
    t.u.iter().flatten().chain(&t.p).chain(&t.m).sum()
}

fn largest(a: &Vector<f64>) -> f64 {
    a.u.iter()
        .flatten()
        .chain(&a.p)
        .chain(&a.m)
        .fold(0.0, |s, v| s.max(v.abs()))
}

/// Name, scheme, limiter on, cell and value of a fixed pressure.
type Setting = (&'static str, Scheme, bool, Option<(usize, f64)>);

fn schemes() -> [Setting; 4] {
    let s = Scheme {
        blend: 1.0,
        central: 0.0,
        beta: 0.0,
        nonorth: 1.0,
        convection: 1.0,
        bounded: false,
    };
    [
        ("linear upwind", s, false, None),
        (
            "Venkatakrishnan, bounded flux",
            Scheme { bounded: true, ..s },
            true,
            None,
        ),
        (
            "bounded central, limiter",
            Scheme {
                central: 0.8,
                beta: 0.2,
                ..s
            },
            true,
            Some((11, 0.03)),
        ),
        (
            "Stokes, upwind",
            Scheme {
                blend: 0.0,
                convection: 0.0,
                ..s
            },
            false,
            Some((3, 0.5)),
        ),
    ]
}

/// ⟨λ, J q̇ + J_x ẋ⟩ = ⟨Jᵀλ, q̇⟩ + ⟨J_xᵀλ, ẋ⟩ to round-off, for all inputs
/// together and for the state alone. The left side is one evaluation of the
/// residual on dual numbers, the right side the reverse sweep.
#[test]
fn the_reverse_sweep_is_the_transpose_of_the_tangent() {
    let fx = Fixture::new(5);
    let mut r = Rng(99);
    let (q, x) = (fx.vector(&mut r), fx.inputs(&mut r, true));
    for (name, scheme, limited, reference) in schemes() {
        let model = fx.model(scheme, limited, reference);
        let lin = Linearisation::new(&model, &x, &q, true).unwrap();
        let mut worst = 0.0f64;
        for _ in 0..3 {
            let (l, qd, xd) = (
                fx.vector(&mut r),
                fx.vector(&mut r),
                fx.inputs(&mut r, false),
            );
            let (qb, xb) = lin.pullback(&l, None);
            for with_inputs in [false, true] {
                let t = lin.push(&qd, with_inputs.then_some(&xd)).unwrap();
                let left = dot(&l, &t);
                let right = dot(&qb, &qd) + if with_inputs { xb.dot(&xd) } else { 0.0 };
                let scale = l.zip(&t, |a, b| (a * b).abs());
                let scale: f64 = scale
                    .u
                    .iter()
                    .flatten()
                    .chain(&scale.p)
                    .chain(&scale.m)
                    .sum();
                worst = worst.max((left - right).abs() / scale);
            }
        }
        println!("{name}: dot-product test {worst:.1e}");
        assert!(worst < 1e-14, "{name}: {worst:e}");
    }
}

/// The tangent on dual numbers is the complex step of the residual.
#[test]
fn the_tangent_is_the_complex_step() {
    let fx = Fixture::new(4);
    let mut r = Rng(5);
    let (q, x) = (fx.vector(&mut r), fx.inputs(&mut r, true));
    let (qd, xd) = (fx.vector(&mut r), fx.inputs(&mut r, false));
    const H: f64 = 1e-30;
    for (name, scheme, limited, reference) in schemes() {
        let model = fx.model(scheme, limited, reference);
        let lin = Linearisation::new(&model, &x, &q, false).unwrap();
        let t = lin.push(&qd, Some(&xd)).unwrap();
        let qc = q.zip(&qd, |a, b| Complex::new(a, H * b));
        let xc = x.zip(&xd, |a, b| Complex::new(a, H * b));
        let (_, c) = model.evaluate(&xc, &qc).unwrap();
        let d = c.convert(|v| v.im / H).zip(&t, |a, b| a - b);
        let e = largest(&d) / largest(&t);
        println!("{name}: complex step against dual numbers {e:.1e}");
        assert!(e < 1e-14, "{name}: {e:e}");
        // and the real part is the plain residual
        let e = largest(&c.convert(|v| v.re).zip(&lin.residual, |a, b| a - b));
        assert!(e < 1e-14 * largest(&lin.residual), "{name}: {e:e}");
    }
}

/// The same bits with 1 and 4 threads, with stored and recomputed blocks.
#[test]
fn the_reverse_sweep_is_bitwise_reproducible() {
    let fx = Fixture::new(9);
    let mut r = Rng(17);
    let (q, x) = (fx.vector(&mut r), fx.inputs(&mut r, true));
    let l = fx.vector(&mut r);
    let (_, scheme, limited, reference) = schemes()[1];
    let model = fx.model(scheme, limited, reference);
    assert!(fx.disc.n_cells > 1024, "{} cells", fx.disc.n_cells);
    let bits = |threads: usize, store: bool| -> Vec<u64> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let lin = Linearisation::new(&model, &x, &q, store).unwrap();
            let (a, b) = lin.pullback(&l, None);
            a.u.iter()
                .flatten()
                .chain(&a.p)
                .chain(&a.m)
                .chain(&b.rho)
                .chain(&b.mu)
                .chain(b.ub.iter().flatten())
                .chain(&b.pset)
                .chain(&b.sink)
                .map(|v| v.to_bits())
                .collect()
        })
    };
    let one = bits(1, true);
    assert_eq!(one, bits(4, true));
    assert_eq!(one, bits(4, false));
}

/// With tight inner solves the preconditioner of the adjoint is the
/// transpose of the forward one.
#[test]
fn the_preconditioners_are_transposes() {
    let fx = Fixture::new(5);
    let mut r = Rng(41);
    let (q, x) = (fx.vector(&mut r), fx.inputs(&mut r, true));
    let tight = Settings {
        momentum_cycles: 80,
        pressure_tolerance: 1e-13,
        ..Settings::default()
    };
    for (name, scheme, limited, reference) in schemes() {
        let model = fx.model(scheme, limited, reference);
        let lin = Linearisation::new(&model, &x, &q, true).unwrap();
        let p = Simple::new(&lin, tight).unwrap();
        let (a, b) = (fx.vector(&mut r), fx.vector(&mut r));
        let (left, right) = (dot(&a, &p.apply(&b)), dot(&p.apply_transposed(&a), &b));
        println!("{name}: {left:e} {right:e}");
        assert!(
            (left - right).abs() < 1e-8 * left.abs().max(right.abs()),
            "{name}: {left:e} against {right:e}"
        );
    }
}
