//! The spreading of the exchange over a sphere of fixed radius (Spray A,
//! SA4 part 2, D316): the weights, the mean gas, the books, the bits on any
//! number of threads and the mirror planes.

use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::locate::Locator;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_particles::{
    BoundaryMode, BoundaryRule, CellSources, CouplingMode, Delta, Env, Gas, GasState, Injector,
    MirrorPlane, Spray, SpraySection, SpreadGas, Spreading,
};

/// A gas linear in space: its mean over a sphere is its value at the
/// centre.
struct Linear;

impl Gas for Linear {
    fn at(&self, _: usize, x: [f64; 3]) -> GasState {
        GasState {
            u: [3.0 * x[0], 3.0 * x[1], 10.0 + 2.0 * x[2]],
            t: 500.0 + 40.0 * x[2],
            cp: 1030.0,
            k: 0.04,
            ..GasState::isothermal([0.0; 3], 1.2, 1.8e-5)
        }
    }
}

fn mesh(kind: Kind, lower: [f64; 3], upper: [f64; 3], cells: [usize; 3]) -> Mesh {
    let mut s = BoxSpec::new(kind, 3, cells);
    s.lower = lower;
    s.upper = upper;
    s.generate().unwrap()
}

/// The sums of one parcel exchange in cell `c`.
fn one(c: u32, impulse: [f64; 3]) -> CellSources {
    CellSources {
        cells: vec![c],
        impulse: vec![impulse],
        slope: vec![0.7],
        heat: vec![5.0],
        heat_slope: vec![0.3],
        vapour: vec![2e-3],
        vapour_slope: vec![1e-3],
        vapour_slope_h: vec![4.0],
        evaporated: vec![2e-3],
        turb: vec![-0.1],
        latent: vec![1.5],
        vapour_abs: vec![2e-3],
        latent_abs: vec![1.5],
        records: vec![1],
    }
}

#[test]
fn the_weights_add_up_and_a_small_sphere_is_the_cell() {
    for kind in [Kind::Hex, Kind::Tet, Kind::Poly] {
        let m = mesh(kind, [0.0; 3], [1.0; 3], [6, 6, 6]);
        let geo = Geometry::compute(&m);
        let loc = Locator::new(&m, &geo);
        let env = Env {
            mesh: &m,
            geo: &geo,
            loc: &loc,
        };
        let s = Spreading::new(&env, Vec::new(), 0.3).unwrap();
        for c in 0..m.n_cells as u32 {
            let r = s.row(c);
            let sum: f64 = r.g.iter().sum();
            assert!((sum - 1.0).abs() < 1e-14, "{kind:?} {c}: {sum}");
            assert!(r.g.iter().all(|g| *g > 0.0));
            assert!(r.cells.is_sorted() && r.cells.binary_search(&c).is_ok());
            assert!(r.cells.len() > 1);
        }
        let s = Spreading::new(&env, Vec::new(), 1e-6).unwrap();
        assert!((0..m.n_cells as u32).all(|c| s.row(c).cells == [c] && s.row(c).g == [1.0]));
    }
}

#[test]
fn the_mean_of_a_linear_gas_is_the_gas() {
    let m = mesh(Kind::Hex, [-1.0; 3], [1.0; 3], [10, 10, 10]);
    let geo = Geometry::compute(&m);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let s = Spreading::new(&env, Vec::new(), 0.45).unwrap();
    let g = SpreadGas::new(&Linear, &s);
    let x = [0.13, 0.07, -0.05];
    let c = loc.locate_search(x).unwrap();
    assert!(s.row(c as u32).cells.len() > 30);
    let (a, b) = (g.at(c, x), Linear.at(c, x));
    for k in 0..3 {
        assert!((a.u[k] - b.u[k]).abs() < 1e-11, "{a:?} {b:?}");
    }
    let t = 500.0 + 40.0 * geo.cell_centroid[c][2];
    assert!((a.t - t).abs() < 1e-10 && (a.rho - 1.2).abs() < 1e-14);
}

/// A quarter domain between two symmetry planes against the whole one: the
/// parcels see the same gas, and the gas cells receive the same sources.
#[test]
fn a_quarter_domain_exchanges_as_the_whole() {
    let quarter = mesh(Kind::Hex, [0.0; 3], [1.0; 3], [5, 5, 5]);
    let whole = mesh(Kind::Hex, [-1.0, -1.0, 0.0], [1.0; 3], [10, 10, 5]);
    let (gq, gw) = (Geometry::compute(&quarter), Geometry::compute(&whole));
    let (lq, lw) = (Locator::new(&quarter, &gq), Locator::new(&whole, &gw));
    let (eq, ew) = (
        Env {
            mesh: &quarter,
            geo: &gq,
            loc: &lq,
        },
        Env {
            mesh: &whole,
            geo: &gw,
            loc: &lw,
        },
    );
    let plane = |k: usize| {
        let mut normal = [0.0; 3];
        normal[k] = -1.0;
        MirrorPlane {
            normal,
            offset: 0.0,
        }
    };
    let sq = Spreading::new(&eq, vec![plane(0), plane(1)], 0.5).unwrap();
    let sw = Spreading::new(&ew, Vec::new(), 0.5).unwrap();
    let (mq, mw) = (SpreadGas::new(&Linear, &sq), SpreadGas::new(&Linear, &sw));
    for (c, &x) in gq.cell_centroid.iter().enumerate().take(quarter.n_cells) {
        let y = [x[0] + 0.03, x[1] - 0.05, x[2] + 0.02];
        let w = lw.locate_search(x).unwrap();
        let (a, b) = (mq.at(c, y), mw.at(w, y));
        for k in 0..3 {
            assert!((a.u[k] - b.u[k]).abs() < 1e-11, "cell {c}: {a:?} {b:?}");
        }
        assert!((a.t - b.t).abs() < 1e-10);
    }
    // the exchange of one cell of the quarter and of its four images
    let x = [0.1, 0.3, 0.5];
    let e = [1.0, -2.0, 5.0];
    let c = lq.locate_search(x).unwrap() as u32;
    let (part, planes) = sq.spread(&one(c, e));
    let mut all = vec![[0.0; 4]; whole.n_cells];
    for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
        let w = lw.locate_search([sx * x[0], sy * x[1], x[2]]).unwrap();
        let (s, p) = sw.spread(&one(w as u32, [sx * e[0], sy * e[1], e[2]]));
        assert_eq!(p, [0.0; 3]);
        for (j, &q) in s.cells.iter().enumerate() {
            for k in 0..3 {
                all[q as usize][k] += s.impulse[j][k];
            }
            all[q as usize][3] += s.heat[j];
        }
    }
    let mut sum = [0.0; 3];
    for (j, &q) in part.cells.iter().enumerate() {
        let w = lw.locate_search(gq.cell_centroid[q as usize]).unwrap();
        for k in 0..3 {
            sum[k] += part.impulse[j][k];
            assert!((part.impulse[j][k] - all[w][k]).abs() < 1e-13, "cell {q}");
        }
        assert!((part.heat[j] - all[w][3]).abs() < 1e-13);
    }
    // what the gas does not receive is the force on the planes; none along
    // them
    for k in 0..3 {
        assert!((sum[k] + planes[k] - e[k]).abs() < 1e-13);
    }
    assert!(planes[0] > 0.1 && planes[2].abs() < 1e-13, "{planes:?}");
    assert!((part.heat.iter().sum::<f64>() - 5.0).abs() < 1e-13);
}

#[test]
fn planes_without_a_finite_set_of_images_are_refused() {
    let m = mesh(Kind::Hex, [0.0; 3], [1.0, 1.0, 0.1], [5, 5, 1]);
    let geo = Geometry::compute(&m);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let z = |offset, n: f64| MirrorPlane {
        normal: [0.0, 0.0, n],
        offset,
    };
    let planes = vec![z(0.0, -1.0), z(0.1, 1.0)];
    let Err(e) = Spreading::new(&env, planes, 0.3) else {
        panic!("parallel planes within the radius must be refused");
    };
    assert!(e.to_string().contains("spreading_radius"), "{e}");
}

/// A spray over ten steps with the closing step: the books of momentum,
/// enthalpy and mass close, and one thread gives the bits of all of them.
#[test]
fn the_books_close_and_the_bits_do_not_depend_on_the_threads() {
    let m = mesh(Kind::Poly, [0.0; 3], [1.0; 3], [5, 5, 5]);
    let geo = Geometry::compute(&m);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let mut cfg = SpraySection {
        injectors: vec![Injector {
            name: "a".into(),
            position: [0.3, 0.5, 0.2],
            direction: [1.0, 0.2, 0.5],
            speed: 3.0,
            half_angle: 30.0,
            mass_flow: 1e-3,
            diameter: 60e-6,
            parcels_per_second: 2000.0,
            ..Default::default()
        }],
        ..SpraySection::default()
    };
    cfg.coupling.mode = CouplingMode::TwoWay;
    cfg.coupling.spreading_radius = Some(0.35);
    // two of the walls mirror: the planes take a part of the impulse
    let rules: Vec<BoundaryRule> = (0..m.boundaries.len())
        .map(|b| BoundaryRule {
            mode: if b == 0 || b == 2 {
                BoundaryMode::Mirror
            } else {
                BoundaryMode::Rebound
            },
            e_normal: 0.8,
            e_tangential: 0.9,
        })
        .collect();
    let du = |c: u32| Delta {
        u: [1e-3 * c as f64, -2e-3, 0.5e-3],
        t: 0.2 - 0.01 * c as f64,
        y: 0.0,
    };
    let go = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let mut sp = Spray::new(&cfg, &env, rules.clone(), [0.0, 0.0, -9.81]).unwrap();
                let dt = 0.01;
                let mut last = None;
                for n in 0..10 {
                    let p = sp.pass(&env, &Linear, n as f64 * dt, dt).unwrap();
                    let src = p.sources.clone();
                    let b = sp.commit(&env, p, Some(&du));
                    for k in 0..3 {
                        let scale = b.end[k].abs() + b.injected[k].abs() + b.from_gas[k].abs();
                        assert!(
                            b.imbalance()[k].abs() < 1e-12 * scale,
                            "step {n}: {:?} {b:?}",
                            b.imbalance()
                        );
                    }
                    assert!(b.heat_imbalance().abs() < 1e-12 * b.enthalpy[1]);
                    last = Some((src, b));
                }
                (last, sp.parcels.clone())
            })
    };
    let (a, b) = (go(1), go(4));
    assert!(a.1.len() > 100);
    assert!(a.0 == b.0, "sources or books differ");
    assert!(a.1 == b.1, "parcels differ");
}
