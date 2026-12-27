//! The dense flow of the parcels (sugar drying, variant B, `[spray.dense]`)
//! against what is known exactly, in a gas the test prescribes:
//!
//! - the solids share: no volume is lost, and a bed filled evenly has the
//!   same share in the cells of any shape;
//! - a bed that falls packs below close packing, its height is that of its
//!   volume, and the floor carries its weight;
//! - collisions: Haff's law, with the momentum kept;
//! - the bits do not depend on the threads, and a restart continues them.

use foehncraft_kernels::dense_bed;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::locate::Locator;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_particles::{
    BoundaryMode, BoundaryRule, CouplingMode, DenseFlow, Env, Fill, Gas, GasState, Spray,
    SpraySection,
};

const RHO_P: f64 = 1500.0;
const D: f64 = 5e-4;
const G: f64 = 9.81;

/// A gas at rest.
struct Still {
    rho: f64,
    mu: f64,
}

impl Gas for Still {
    fn at(&self, _: usize, _: [f64; 3]) -> GasState {
        GasState {
            void: 0.6,
            ..GasState::isothermal([0.0; 3], self.rho, self.mu)
        }
    }
}

const AIR: Still = Still {
    rho: 1.2,
    mu: 1.8e-5,
};
const NOTHING: Still = Still {
    rho: 1e-12,
    mu: 1e-14,
};

fn mesh(kind: Kind, cells: [usize; 3], upper: [f64; 3]) -> (Mesh, Geometry) {
    let mut s = BoxSpec::new(kind, 3, cells);
    s.lower = [0.0; 3];
    s.upper = upper;
    let m = s.generate().unwrap();
    let g = Geometry::compute(&m);
    (m, g)
}

fn bed(env: &Env, upper: [f64; 3], phi: f64, per_cell: u32, gravity: f64) -> Spray {
    let mut cfg = SpraySection {
        fills: vec![Fill {
            lower: [0.0; 3],
            upper,
            solid_fraction: phi,
            parcels_per_cell: per_cell,
            diameter: D,
            size: None,
            temperature: None,
            moisture: None,
        }],
        dense: Some(DenseFlow::default()),
        ..SpraySection::default()
    };
    cfg.liquid.density = RHO_P;
    cfg.coupling.mode = CouplingMode::TwoWay;
    let wall = BoundaryRule {
        mode: BoundaryMode::Rebound,
        e_normal: 0.5,
        e_tangential: 0.9,
    };
    let rules = vec![wall; env.mesh.boundaries.len()];
    let mut sp = Spray::new(&cfg, env, rules, [0.0, 0.0, -gravity]).unwrap();
    sp.fill(env, 0.0).unwrap();
    sp
}

#[test]
fn an_even_bed_has_one_solids_share_in_cells_of_any_shape() {
    for (kind, bound) in [(Kind::Hex, 0.03), (Kind::Tet, 0.05), (Kind::Poly, 0.05)] {
        let (m, geo) = mesh(kind, [4, 4, 4], [0.1; 3]);
        let loc = Locator::new(&m, &geo);
        let env = Env {
            mesh: &m,
            geo: &geo,
            loc: &loc,
        };
        let sp = bed(&env, [0.1; 3], 0.4, 100, 0.0);
        let v = sp.liquid_volume_now(&env).unwrap();
        let total: f64 = v.iter().map(|x| x.1).sum();
        assert!((total / (0.4 * 1e-3) - 1.0).abs() < 1e-12, "{kind:?}");
        let worst = v
            .iter()
            .map(|&(c, x)| (x / geo.cell_volume[c as usize] / 0.4 - 1.0).abs())
            .fold(0.0, f64::max);
        println!("{kind:?}: share within {worst:.3e}");
        assert!(worst < bound, "{kind:?}: {worst}");
    }
}

#[test]
fn a_falling_bed_packs_and_the_floor_carries_it() {
    // 20 cm of bed at 0.35 in a column of 40 cm
    for (kind, cells) in [(Kind::Hex, [3, 3, 40]), (Kind::Tet, [1, 1, 12])] {
        let (m, geo) = mesh(kind, cells, [0.03, 0.03, 0.4]);
        let loc = Locator::new(&m, &geo);
        let env = Env {
            mesh: &m,
            geo: &geo,
            loc: &loc,
        };
        let mut sp = bed(&env, [1.0, 1.0, 0.2], 0.35, 8, G);
        let weight = sp.mass_in_flow() * G;
        let solids: f64 = sp
            .liquid_volume_now(&env)
            .unwrap()
            .iter()
            .map(|x| x.1)
            .sum();
        let dt = 1e-3;
        let (mut wall, mut most, mut n) = (0.0, 0.0f64, 0);
        for step in 0..800 {
            let t = f64::from(step) * dt;
            let pass = sp.pass(&env, &AIR, t, dt).unwrap();
            let b = sp.commit(&env, pass, None);
            most = most.max(b.dense.solids_max);
            // the stress is a force between particles: only the walls add
            // momentum
            for k in 0..3 {
                let (given, walls) = (b.dense.impulse[k], b.dense.reaction[k]);
                assert!(
                    (given - walls).abs() < 1e-9 * weight * dt,
                    "{given} {walls}"
                );
            }
            assert!(!b.dense.unconverged, "step {step}: {:?}", b.dense);
            if step >= 600 {
                wall += b.walls[2] / dt;
                n += 1;
            }
        }
        // the mean height of a column of even packing is half its height
        let mass: f64 = sp.mass_in_flow();
        let mean_z = sp.centre_of_mass()[2];
        let speed = (0..sp.parcels.len())
            .map(|i| sp.parcels.v[i].iter().map(|v| v * v).sum::<f64>().sqrt())
            .sum::<f64>()
            / sp.parcels.len() as f64;
        let packed = solids / (0.03 * 0.03 * 2.0 * mean_z);
        println!(
            "{kind:?}: share {packed:.4} (most {most:.4}), floor force / weight {:.4}, \
             mean speed {speed:.2e} m/s",
            wall / f64::from(n) / weight
        );
        assert!((mass * G - weight).abs() < 1e-12 * weight);
        // (the eight parcels of a cell are not an even bed: single cells
        // stand above close packing for a step, small tetrahedra most)
        let bound = if kind == Kind::Hex { 0.67 } else { 0.75 };
        assert!(most < bound, "{most}");
        // (the tetrahedra are 33 mm high, a third of the bed: inside the
        // half-filled cells at its surface the parcels sink to the bottom,
        // which lowers the centre of mass; 0.64 on cells half as large)
        let packing = if kind == Kind::Hex { 0.635 } else { 0.70 };
        assert!((0.58..packing).contains(&packed), "{packed}");
        assert!((wall / f64::from(n) / weight - 1.0).abs() < 0.02);
        assert!(speed < 0.03, "{speed}");
    }
}

#[test]
fn collisions_follow_haffs_law_and_keep_the_momentum() {
    let (m, geo) = mesh(Kind::Hex, [1, 1, 1], [1.0; 3]);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let phi = 0.2;
    let mut sp = bed(&env, [1.0; 3], phi, 200, 0.0);
    // velocities of the corners of a cube about a mean, and the parcels
    // well inside
    for i in 0..sp.parcels.len() {
        let s = |b: usize| if (i >> b) & 1 == 0 { 0.1 } else { -0.1 };
        sp.parcels.v[i] = [0.02 + s(0), s(1), s(2)];
        sp.parcels.x[i] = sp.parcels.x[i].map(|x| 0.3 + 0.4 * x);
    }
    let sigma = |sp: &Spray| {
        let n = sp.parcels.len() as f64;
        let mean = sp.parcels.v.iter().fold([0.0; 3], |a, v| {
            [a[0] + v[0] / n, a[1] + v[1] / n, a[2] + v[2] / n]
        });
        let e: f64 = (sp.parcels.v.iter())
            .map(|v| (0..3).map(|k| (v[k] - mean[k]).powi(2)).sum::<f64>())
            .sum();
        (e / (3.0 * n)).sqrt()
    };
    let (s0, p0) = (sigma(&sp), sp.momentum());
    let (dt, steps) = (5e-3, 40);
    let mut lost = 0.0;
    let e0 = 1.5 * sp.mass_in_flow() * s0 * s0;
    for n in 0..steps {
        let pass = sp.pass(&env, &NOTHING, f64::from(n) * dt, dt).unwrap();
        lost += sp.commit(&env, pass, None).dense.collision_loss;
    }
    let want = s0 * dense_bed::damping_factor(s0, dt * f64::from(steps), D, 0.9, phi, 0.63);
    let s1 = sigma(&sp);
    println!("fluctuation {s0:.4e} -> {s1:.6e} m/s, Haff {want:.6e}");
    assert!((s1 / want - 1.0).abs() < 1e-6, "{s1} {want}");
    let p1 = sp.momentum();
    for k in 0..3 {
        assert!((p1[k] - p0[k]).abs() < 1e-8 * s0 * sp.mass_in_flow());
    }
    let e1 = 1.5 * sp.mass_in_flow() * s1 * s1;
    assert!(((e0 - e1) / lost - 1.0).abs() < 1e-6);
}

/// A gas whose velocity, temperature alternate from cell to cell.
struct Checker<'a>(&'a Geometry);

impl Gas for Checker<'_> {
    fn at(&self, c: usize, _: [f64; 3]) -> GasState {
        let x = self.0.cell_centroid[c];
        let n: f64 = x.iter().map(|x| (x / 0.01).floor()).sum();
        let s = if n % 2.0 == 0.0 { 1.0 } else { -1.0 };
        GasState {
            void: 0.6,
            t: 300.0 + 10.0 * s,
            k: 0.026,
            ..GasState::isothermal([0.2 * s, 0.1, 0.5 + 0.3 * s], 1.2, 1.8e-5)
        }
    }
}

#[test]
fn every_cell_feels_its_own_gas_and_the_exchange_adds_up() {
    let (m, geo) = mesh(Kind::Hex, [6, 6, 6], [0.06; 3]);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let sp = bed(&env, [0.06; 3], 0.4, 20, 0.0);
    let gas = Checker(&geo);
    let pass = sp.pass(&env, &gas, 0.0, 1e-4).unwrap();
    let mut given = [0.0; 4];
    for r in pass.records() {
        for k in 0..3 {
            given[k] += r.impulse[k];
        }
        given[3] += r.heat;
    }
    let s = &pass.sources;
    let sum = |f: &dyn Fn(usize) -> f64| (0..s.cells.len()).map(f).sum::<f64>();
    for (k, g) in given.iter().take(3).enumerate() {
        let to = sum(&|j| s.impulse[j][k]);
        assert!((to / g - 1.0).abs() < 1e-10, "{k}: {to} {g}");
    }
    let size = sum(&|j| s.heat[j].abs());
    assert!((sum(&|j| s.heat[j]) - given[3]).abs() < 1e-10 * size);
    // the parcels rest: the drag on the gas is against the velocity of the
    // cell itself, also where it alternates
    for (j, &c) in s.cells.iter().enumerate() {
        let u = gas.at(c as usize, [0.0; 3]).u;
        assert!(s.impulse[j][0] * u[0] < 0.0, "cell {c}");
        let r = s.impulse[j][0] / (-s.slope[j] * u[0]);
        assert!((0.7..1.3).contains(&r), "cell {c}: {r}");
    }
}

#[test]
fn threads_and_a_restart_leave_the_bits() {
    let (m, geo) = mesh(Kind::Tet, [3, 3, 8], [0.03, 0.03, 0.08]);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let run = |threads: usize, stop: Option<i32>| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let mut sp = bed(&env, [1.0, 1.0, 0.05], 0.4, 6, G);
            for n in 0..60 {
                if stop == Some(n) {
                    let s = sp.state().unwrap();
                    sp = bed(&env, [1.0, 1.0, 0.05], 0.4, 6, G);
                    sp.restore(&env, &s).unwrap();
                }
                sp.advance(&env, &AIR, f64::from(n) * 1e-3, 1e-3).unwrap();
            }
            (
                sp.parcels.x.clone(),
                sp.parcels.v.clone(),
                sp.tally.injected_mass,
            )
        })
    };
    let one = run(1, None);
    assert_eq!(one, run(4, None));
    assert_eq!(one, run(2, Some(30)));
}

#[test]
fn the_drag_of_a_bed_is_that_of_ergun() {
    // the gas of superficial velocity U through a bed at rest
    let (m, geo) = mesh(Kind::Hex, [4, 4, 4], [0.02; 3]);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let (phi, u, rho, mu, dt) = (0.6, 0.1, 1.2, 1.8e-5, 1e-7);
    let sp = bed(&env, [0.02; 3], phi, 10, 0.0);
    struct Through(GasState);
    impl Gas for Through {
        fn at(&self, _: usize, _: [f64; 3]) -> GasState {
            self.0
        }
    }
    let eps = 1.0 - phi;
    let gas = Through(GasState {
        void: eps,
        ..GasState::isothermal([0.0, 0.0, u / eps], rho, mu)
    });
    let pass = sp.pass(&env, &gas, 0.0, dt).unwrap();
    let force: f64 = pass.records().map(|r| -r.impulse[2] / dt).sum();
    let want = 150.0 * phi * phi / eps.powi(3) * mu * u / (D * D)
        + 1.75 * phi / eps.powi(3) * rho * u * u / D;
    let ratio = force / (want * 0.02f64.powi(3));
    assert!((ratio - 1.0).abs() < 5e-3, "{ratio}");
}
