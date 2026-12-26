//! Acceptance of the nuclei of cavitation (step 36, CV7): the books of the
//! parcels, the number that fills a box and enters with the flow, the paths
//! in a solid rotation, the bubbles that a pressure below the threshold of
//! Blake wakes, the exchange with a vapour phase, the restart, and the same
//! bits for any number of threads.

use foehncraft_kernels::nucleus::{Medium, critical, gas_pressure};
use foehncraft_mesh::Geometry;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::locate::Locator;
use foehncraft_mesh::mesh::Mesh;
use foehncraft_particles::nuclei::{Domain, Liquid, Nuclei, NucleiSection, NucleusRule};

const RHO: f64 = 998.0;

fn medium() -> Medium {
    Medium {
        rho: RHO,
        mu: 1e-3,
        sigma: 0.0728,
        c: 1500.0,
        p_v: 2339.0,
        kappa: 1.4,
    }
}

fn section(extra: &str) -> NucleiSection {
    toml::from_str(&format!("surface_tension = 0.0728\n{extra}")).unwrap()
}

/// The cells' values of a flow given in closed form.
struct Flow {
    u: Vec<[f64; 3]>,
    grad_u: Vec<[[f64; 3]; 3]>,
    p: Vec<f64>,
    grad_p: Vec<[f64; 3]>,
    outflow: Vec<f64>,
}

impl Flow {
    fn new(
        mesh: &Mesh,
        geo: &Geometry,
        u: impl Fn([f64; 3]) -> [f64; 3],
        g: [[f64; 3]; 3],
        p: impl Fn([f64; 3]) -> (f64, [f64; 3]),
    ) -> Self {
        let x = &geo.cell_centroid[..mesh.n_cells];
        let outflow = (mesh.n_interior_faces()..mesh.n_faces())
            .map(|f| {
                let v = u(geo.face_centroid[f]);
                (0..3).map(|k| v[k] * geo.face_area[f][k]).sum()
            })
            .collect();
        Self {
            u: x.iter().map(|x| u(*x)).collect(),
            grad_u: vec![g; mesh.n_cells],
            p: x.iter().map(|x| p(*x).0).collect(),
            grad_p: x.iter().map(|x| p(*x).1).collect(),
            outflow,
        }
    }
    fn liquid(&self) -> Liquid<'_> {
        Liquid {
            u: &self.u,
            grad_u: &self.grad_u,
            p: &self.p,
            grad_p: &self.grad_p,
            fraction: &[],
            outflow: &self.outflow,
        }
    }
}

fn cube(n: usize) -> Mesh {
    BoxSpec::new(Kind::Tet, 3, [n; 3]).generate().unwrap()
}

fn rules(mesh: &Mesh, channel: bool) -> Vec<NucleusRule> {
    mesh.boundaries
        .iter()
        .map(|b| match b.name.as_str() {
            "xmin" if channel => NucleusRule::Inlet,
            "xmax" if channel => NucleusRule::Escape,
            _ => NucleusRule::Slide,
        })
        .collect()
}

/// A channel of uniform flow: the box is filled with the concentration, as
/// many nuclei enter as leave, the books close and the result does not
/// depend on the threads.
#[test]
fn a_uniform_flow_keeps_the_concentration() {
    let mesh = cube(5);
    let geo = Geometry::compute(&mesh);
    let loc = Locator::new(&mesh, &geo);
    let d = Domain {
        mesh: &mesh,
        geo: &geo,
        loc: &loc,
    };
    let f = Flow::new(
        &mesh,
        &geo,
        |_| [2.0, 0.0, 0.0],
        [[0.0; 3]; 3],
        |_| (101_325.0, [0.0; 3]),
    );
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let s = section("concentration = 4e4\ndiameters = [1e-5]\nnuclei_per_parcel = 10.0");
            let mut n = Nuclei::new(&s, medium(), [0.0; 3], rules(&mesh, true)).unwrap();
            assert!(n.fill(&d, &f.liquid()));
            assert!((n.number() - 4e4).abs() <= 10.0, "{}", n.number());
            for _ in 0..40 {
                n.advance(&d, &f.liquid(), 0.02);
            }
            n
        })
    };
    let a = run(1);
    // 1.6 box lengths passed: every nucleus of the start is gone
    let t = &a.totals;
    assert!((t.released - 4e4 * 2.6).abs() <= 20.0, "{}", t.released);
    assert!(t.lost == 0.0 && t.events == 0.0, "{t:?}");
    assert!((a.number() - 4e4).abs() < 0.02 * 4e4, "{}", a.number());
    assert!(a.imbalance().abs() < 1e-6 * t.released);
    // evenly spread
    let half: f64 = a
        .parcels
        .iter()
        .filter(|p| p.x[0] < 0.5)
        .map(|p| p.weight)
        .sum();
    assert!((half - 2e4).abs() < 0.05 * 2e4, "{half}");
    // at rest at their reference pressure: the size of the start
    assert!(
        a.parcels
            .iter()
            .all(|p| (p.radius() / 5e-6 - 1.0).abs() < 1e-3)
    );
    let b = run(3);
    assert_eq!(a.parcels, b.parcels);
    assert_eq!(a.totals, b.totals);
}

/// Solid rotation: the pressure gradient of the vortex draws the light
/// bubbles to its axis at the speed (2/9) R² Ω² r/ν.
#[test]
fn a_vortex_draws_the_bubbles_in() {
    let mesh = cube(6);
    let geo = Geometry::compute(&mesh);
    let loc = Locator::new(&mesh, &geo);
    let d = Domain {
        mesh: &mesh,
        geo: &geo,
        loc: &loc,
    };
    let om = 20.0;
    let f = Flow::new(
        &mesh,
        &geo,
        |x| [-om * (x[1] - 0.5), om * (x[0] - 0.5), 0.0],
        [[0.0, -om, 0.0], [om, 0.0, 0.0], [0.0; 3]],
        |x| {
            let r = [x[0] - 0.5, x[1] - 0.5];
            let k = RHO * om * om;
            (
                101_325.0 + 0.5 * k * (r[0] * r[0] + r[1] * r[1]),
                [k * r[0], k * r[1], 0.0],
            )
        },
    );
    let s = section("concentration = 1.0\ndiameters = [2e-5]\nfill = false");
    let mut n = Nuclei::new(&s, medium(), [0.0; 3], rules(&mesh, false)).unwrap();
    let start = [0.8, 0.5, 0.5];
    let c = loc.locate_search(start).unwrap();
    n.add(&d, c, 1.0, 4.19e-15, [0.0, om * 0.3, 0.0], [0.0, 101_325.0]);
    let r = |n: &Nuclei| {
        let p = &n.parcels[0];
        (p.x[0] - 0.5).hypot(p.x[1] - 0.5)
    };
    let r0 = r(&n);
    let t = 2.0;
    for _ in 0..1600 {
        n.advance(&d, &f.liquid(), t / 1600.0);
    }
    // dv/dt = 3 Du/Dt + 9ν/R² (u − v) with dv/dt ≈ Du/Dt = −Ω² r: the slip
    // inwards is (2/9) R² Ω² r/ν
    let rb = n.parcels[0].radius();
    let rate = 2.0 / 9.0 * rb * rb * om * om / (1e-3 / RHO);
    let exact = r0 * (-rate * t).exp();
    assert!((r(&n) / exact - 1.0).abs() < 5e-3, "{} {exact} {r0}", r(&n));
}

/// Nuclei in a pressure between the thresholds of two sizes: the large ones
/// grow to visible bubbles, the small ones stay; the large go to the
/// vapour, come back when asked, and the restart keeps all bits.
#[test]
fn blakes_threshold_sorts_the_nuclei() {
    let mesh = cube(3);
    let geo = Geometry::compute(&mesh);
    let loc = Locator::new(&mesh, &geo);
    let d = Domain {
        mesh: &mesh,
        geo: &geo,
        loc: &loc,
    };
    let m = medium();
    let at = |r: f64| critical(&m, r, gas_pressure(&m, r, 101_325.0)).1;
    let (small, large) = (at(1e-6), at(1e-5));
    assert!(small < large);
    let p = 0.5 * (small + large);
    let f = Flow::new(&mesh, &geo, |_| [0.0; 3], [[0.0; 3]; 3], |_| (p, [0.0; 3]));
    let s = section(
        "concentration = 900.0\ndiameters = [2e-6, 2e-5]\nshares = [2.0, 1.0]\n\
         [hybrid]\nto_vapour = 0.01\nfrom_vapour = 0.001",
    );
    let mut n = Nuclei::new(&s, m, [0.0; 3], rules(&mesh, false)).unwrap();
    n.fill(&d, &f.liquid());
    let big = n.parcels.iter().filter(|p| p.r0 > 5e-6).count() as f64;
    assert!((big - 300.0).abs() < 60.0, "{big}");
    for _ in 0..20 {
        n.advance(&d, &f.liquid(), 1e-4);
    }
    assert_eq!(n.totals.events, big);
    assert_eq!(n.visible(), big);
    let by_size: Vec<_> = n
        .totals
        .sizes
        .iter()
        .map(|s| (s.released, s.activated))
        .collect();
    assert_eq!(by_size, [(n.totals.released - big, 0.0), (big, big)]);
    // a bubble that outgrows `cavity_diameter` leaves the run as a cavity
    let mut one_way = s.clone();
    one_way.hybrid = None;
    one_way.cavity_diameter = Some(1e-4);
    let mut c = Nuclei::new(&one_way, m, [0.0; 3], rules(&mesh, false)).unwrap();
    c.fill(&d, &f.liquid());
    for _ in 0..20 {
        c.advance(&d, &f.liquid(), 1e-4);
    }
    assert_eq!(c.totals.cavities, big);
    assert!(c.imbalance() == 0.0 && c.parcels.iter().all(|p| p.r0 < 5e-6));
    let size = (1.0_f64 / 27.0 / 5.0).cbrt();
    let before = n.volume();
    let out = n.take_large(|c| 0.01 * geo.cell_volume[c].cbrt());
    assert_eq!(out.len() as f64, big, "{} {size}", n.radius_max());
    let given: f64 = out.iter().map(|h| h.volume).sum();
    assert!((given + n.volume() - before).abs() < 1e-12 * before);
    assert!((n.totals.handed_volume - given).abs() < 1e-12 * given);
    n.add(&d, 0, 50.0, 50.0 * 4.19e-15, [0.0; 3], [-0.1, p]);
    assert_eq!(n.totals.returned, 50.0);
    assert!(n.imbalance().abs() < 1e-9);
    // restart
    let bytes = n.state().unwrap();
    let mut b = Nuclei::new(&s, m, [0.0; 3], rules(&mesh, false)).unwrap();
    b.restore(&d, &bytes).unwrap();
    n.advance(&d, &f.liquid(), 1e-4);
    b.advance(&d, &f.liquid(), 1e-4);
    assert_eq!(n.parcels, b.parcels);
    assert_eq!(n.totals, b.totals);
}

/// A flow against a wall: the nuclei slide along it and none is lost.
#[test]
fn walls_hold_the_nuclei() {
    let mesh = cube(4);
    let geo = Geometry::compute(&mesh);
    let loc = Locator::new(&mesh, &geo);
    let d = Domain {
        mesh: &mesh,
        geo: &geo,
        loc: &loc,
    };
    // a stream that crosses the walls: all end in the corner x = y = 1
    let f = Flow::new(
        &mesh,
        &geo,
        |_| [1.0, 0.5, 0.0],
        [[0.0; 3]; 3],
        |_| (101_325.0, [0.0; 3]),
    );
    let s = section("concentration = 200.0\ndiameters = [1e-5]");
    let mut n = Nuclei::new(&s, medium(), [0.0; 3], rules(&mesh, false)).unwrap();
    n.fill(&d, &f.liquid());
    for _ in 0..60 {
        n.advance(&d, &f.liquid(), 0.05);
    }
    assert!(
        n.totals.lost == 0.0 && n.totals.escaped == 0.0,
        "{:?}",
        n.totals
    );
    for p in &n.parcels {
        assert!(p.x[0] > 0.99 && p.x[1] > 0.99, "{:?}", p.x);
        assert!(loc.contains(p.cell, p.x));
    }
}

#[test]
fn the_section_refuses_nonsense() {
    for bad in [
        "concentration = 0.0\ndiameters = [1e-5]",
        "concentration = 1.0\ndiameters = []",
        "concentration = 1.0\ndiameters = [1e-5]\nshares = [1.0, 2.0]",
        "concentration = 1.0\ndiameters = [1e-5]\npolytropic_exponent = 0.5",
        "concentration = 1.0\ndiameters = [1e-5]\n[hybrid]\nto_vapour = 0.1\nfrom_vapour = 0.2",
    ] {
        assert!(section(bad).validate().is_err(), "{bad}");
    }
}
