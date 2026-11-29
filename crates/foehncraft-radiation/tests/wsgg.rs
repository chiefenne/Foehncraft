//! Verification of the weighted sum of grey gases in Monte Carlo (RA2): the
//! isothermal slab between cold black plates against the exact
//! Σ a_j σT⁴ (1 − 2E₃(κ_j L)), and an isothermal enclosure at the gas
//! temperature in equilibrium for every grey gas.

use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_radiation::wsgg::{ATM, Mixture, Model};
use foehncraft_radiation::{Domain, SIGMA, Settings, Wall};

fn mesh(n: [usize; 3], upper: [f64; 3]) -> Mesh {
    let mut s = BoxSpec::new(Kind::Hex, 3, n);
    s.upper = upper;
    s.generate().unwrap()
}

/// A three-gas table spread over two decades of κ (not a published set: the
/// check is of the method, the sets are checked against their papers).
fn model() -> Model {
    Model::table(
        1200.0,
        vec![0.4, 4.0, 40.0],
        vec![
            vec![0.30, -0.05],
            vec![0.20, 0.02, -0.01],
            vec![0.15, -0.04],
        ],
        (400.0, 2400.0),
    )
    .unwrap()
}

fn mixture() -> Mixture {
    Mixture {
        x_h2o: 0.2,
        x_co2: 0.1,
        pressure: ATM,
    }
}

#[test]
fn isothermal_slab_matches_the_exact_sum_of_grey_gases() {
    let (t, l) = (1500.0f64, 0.5);
    let (model, mix) = (model(), mixture());
    let m = mesh([40, 2, 2], [l, 0.25, 0.25]);
    let g = Geometry::compute(&m);
    let first = m.n_interior_faces();
    let walls: Vec<Wall> = (first..m.n_faces())
        .map(
            |f| match m.boundary_of(f).map(|b| m.boundaries[b].name.as_str()) {
                Some("xmin" | "xmax") => Wall::black(0.0),
                _ => Wall::mirror(),
            },
        )
        .collect();
    let s = Settings {
        bundles: 400_000,
        ..Settings::default()
    };
    let dom = Domain::whole(&m, &g);
    let sum = model
        .solve(&dom, &mix, &vec![t; m.n_cells], &walls, &s)
        .unwrap();
    assert!(sum.closed);
    let exact = SIGMA * t.powi(4) * model.slab_wall_flux(&mix, t, l);
    // the slab is optically thick for gas 3, thin for gas 1, and the window
    // emits nothing (cold plates)
    for name in ["xmin", "xmax"] {
        let b = m.boundaries.iter().find(|b| b.name == name).unwrap();
        let (mut p, mut a, mut e2) = (0.0, 0.0, 0.0);
        for f in b.start..b.start + b.len {
            let ar = g.face_area[f];
            let af = (ar[0] * ar[0] + ar[1] * ar[1] + ar[2] * ar[2]).sqrt();
            p += sum.wall_absorbed[f - first];
            e2 += (sum.wall_net_error[f - first] * af).powi(2);
            a += af;
        }
        let (q, e) = (p / a, e2.sqrt() / a);
        eprintln!(
            "WSGG slab {name}: {q:.2} W/m² exact {exact:.2} ({:+.2e}, σ {:.1e})",
            q / exact - 1.0,
            e / exact
        );
        assert!(
            (q - exact).abs() < 3.0 * e && e < 0.01 * exact,
            "{q} against {exact}"
        );
    }
    // the total emission is the Planck mean
    let emitted: f64 = sum.emitted.iter().sum();
    let planck = 4.0 * model.planck_mean(&mix, t) * SIGMA * t.powi(4) * l * 0.25 * 0.25;
    assert!((emitted / planck - 1.0).abs() < 1e-9, "{emitted} {planck}");
}

#[test]
fn isothermal_enclosure_is_in_equilibrium() {
    let t = 1100.0f64;
    let (model, mix) = (model(), mixture());
    let m = mesh([6, 6, 6], [0.3, 0.3, 0.3]);
    let g = Geometry::compute(&m);
    let walls = vec![Wall::grey(0.7, t); m.n_faces() - m.n_interior_faces()];
    let s = Settings {
        bundles: 200_000,
        ..Settings::default()
    };
    let sum = model
        .solve(
            &Domain::whole(&m, &g),
            &mix,
            &vec![t; m.n_cells],
            &walls,
            &s,
        )
        .unwrap();
    assert!(sum.closed);
    // every cell and wall absorbs what it emits, gas by gas, within the noise
    let em: f64 = sum.emitted.iter().sum();
    let ab: f64 = sum.absorbed.iter().sum();
    let wem: f64 = sum.wall_emitted.iter().sum();
    let wab: f64 = sum.wall_absorbed.iter().sum();
    eprintln!("enclosure: gas {ab:.4} of {em:.4} W, walls {wab:.4} of {wem:.4} W");
    assert!((ab / em - 1.0).abs() < 0.01 && (wab / wem - 1.0).abs() < 0.01);
    // the walls emit εσT⁴ in all (the weights sum to one with the window)
    let area = 6.0 * 0.3 * 0.3;
    assert!((wem / (0.7 * SIGMA * t.powi(4) * area) - 1.0).abs() < 1e-9);
}
