//! Periodic faces in the radiation transport (R1b): a bundle that leaves
//! through a periodic face goes on from the partner face. An infinite slab
//! made of one periodic module gives the exact slab results, a ring of
//! grey concentric cylinders made periodic along the axis the exact
//! exchange of two infinite cylinders, and a grey gas brought to radiative
//! equilibrium between periodic sides the exact flux of the slab.

use foehncraft_mesh::annulus::AnnulusSpec;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::periodic::{PairSpec, pair};
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_radiation::exact::{slab_equilibrium, slab_wall_flux};
use foehncraft_radiation::{Domain, SIGMA, Settings, Solution, Wall};

fn pairs(m: &Mesh, names: &[(&str, &str)]) -> Mesh {
    let specs: Vec<PairSpec> = names
        .iter()
        .map(|(a, b)| PairSpec {
            a: a.to_string(),
            b: b.to_string(),
            translation: None,
            rotation: None,
        })
        .collect();
    pair(m, &specs).unwrap()
}

fn box_mesh(kind: Kind, n: [usize; 3], upper: [f64; 3]) -> Mesh {
    let mut s = BoxSpec::new(kind, 3, n);
    s.upper = upper;
    s.generate().unwrap()
}

fn walls(m: &Mesh, wall: impl Fn(&str) -> Wall) -> Vec<Wall> {
    m.boundaries.iter().map(|b| wall(&b.name)).collect()
}

/// Net power (W) and its standard error over the faces of boundary `name`.
fn net_power(m: &Mesh, g: &Geometry, sol: &Solution, name: &str) -> (f64, f64, f64) {
    let b = m.boundaries.iter().find(|b| b.name == name).unwrap();
    let first = m.n_interior_faces();
    let (mut p, mut e2, mut area) = (0.0, 0.0, 0.0);
    for f in b.range() {
        let a = g.face_area[f];
        let a = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        p += sol.wall_net[f - first] * a;
        e2 += (sol.wall_net_error[f - first] * a).powi(2);
        area += a;
    }
    (p, e2.sqrt(), area)
}

fn check_ledger(s: &Solution) {
    assert!(s.ledger.closes(), "{:?}", s.ledger);
    assert_eq!(s.ledger.lost, 0, "{:?}", s.ledger);
    assert_eq!(s.ledger.escaped, 0, "{:?}", s.ledger);
}

/// An isothermal grey slab between cold black plates, its sides periodic
/// in y and z: the wall flux σT⁴ (1 − 2E₃(τ)) within three standard errors,
/// on hexahedra and on polyhedra, as with mirror sides (case 1 of R1a).
#[test]
fn slab_with_periodic_sides_is_the_infinite_slab() {
    let t = 1000.0f64;
    let et4 = SIGMA * t.powi(4);
    for (kind, kappa) in [(Kind::Hex, 0.1), (Kind::Hex, 1.0), (Kind::Poly, 1.0)] {
        let m = pairs(
            &box_mesh(kind, [10, 3, 2], [1.0, 0.3, 0.2]),
            &[("ymin", "ymax"), ("zmin", "zmax")],
        );
        assert!(m.periodic.is_some());
        let g = Geometry::compute(&m);
        let w = walls(&m, |_| Wall::black(0.0));
        let s = Settings {
            bundles: 200_000,
            ..Settings::default()
        };
        let sol = Domain::whole(&m, &g)
            .solve(&vec![t; m.n_cells], &vec![kappa; m.n_cells], &w, &s)
            .unwrap();
        check_ledger(&sol);
        let exact = et4 * slab_wall_flux(kappa);
        for name in ["xmin", "xmax"] {
            let (p, e, a) = net_power(&m, &g, &sol, name);
            let (q, e) = (p / a, e / a);
            eprintln!(
                "{kind:?} κ={kappa} {name}: {q:.5e} exact {exact:.5e} ({:+.2e}, σ {:.1e})",
                (q - exact) / exact,
                e / exact
            );
            assert!((q - exact).abs() < 3.0 * e, "{name}: {q} against {exact}");
        }
    }
}

/// Two grey parallel plates with a transparent gap, the sides periodic: q =
/// σ (T₁⁴ − T₂⁴)/(1/ε₁ + 1/ε₂ − 1) (Modest & Mazumder, the infinite parallel
/// plates); no bundle may leave and the many wraps of grazing bundles stay
/// below the event guard.
#[test]
fn grey_plates_with_periodic_sides() {
    let (t1, t2, e1, e2) = (900.0f64, 400.0f64, 0.7, 0.4);
    let m = pairs(
        &box_mesh(Kind::Hex, [4, 2, 2], [0.1, 0.05, 0.05]),
        &[("ymin", "ymax"), ("zmin", "zmax")],
    );
    let g = Geometry::compute(&m);
    let w = walls(&m, |name| match name {
        "xmin" => Wall::grey(e1, t1),
        "xmax" => Wall::grey(e2, t2),
        _ => unreachable!("periodic"),
    });
    let s = Settings {
        bundles: 400_000,
        ..Settings::default()
    };
    let sol = Domain::whole(&m, &g)
        .solve(&vec![t1; m.n_cells], &vec![0.0; m.n_cells], &w, &s)
        .unwrap();
    check_ledger(&sol);
    assert_eq!(sol.ledger.absorbed_gas, 0);
    let exact = SIGMA * (t1.powi(4) - t2.powi(4)) / (1.0 / e1 + 1.0 / e2 - 1.0);
    let (p, e, a) = net_power(&m, &g, &sol, "xmax");
    let (q, e) = (p / a, e / a);
    eprintln!(
        "grey plates: {q:.5e} exact {exact:.5e} ({:+.2e}, σ {:.1e})",
        (q - exact) / exact,
        e / exact
    );
    assert!((q - exact).abs() < 3.0 * e, "{q} against {exact}");
    assert!((q - exact).abs() < 0.01 * exact, "{q} against {exact}");
}

/// Grey concentric cylinders with a transparent gap, one ring of the gap
/// periodic along the axis (so an infinitely long pair of cylinders): the
/// net exchange Q = A₁ σ (T₁⁴ − T₂⁴)/(1/ε₁ + A₁/A₂ (1/ε₂ − 1)). The facets
/// of the ring are the surfaces (A₁, A₂ their areas): the inner surface is
/// convex and every facet alike, so the formula is exact for the
/// polygonal cylinders too.
#[test]
fn grey_concentric_cylinders_across_a_transparent_gap() {
    let (t1, t2) = (700.0f64, 350.0f64);
    for (e1, e2) in [(0.8, 0.8), (0.3, 0.9)] {
        let ring = AnnulusSpec {
            r_inner: 0.011,
            r_outer: 0.015,
            depth: 0.004,
            n_theta: 48,
            n_r: 4,
            n_z: 2,
            ..AnnulusSpec::default()
        }
        .generate()
        .unwrap();
        let m = pairs(&ring, &[("zmin", "zmax")]);
        let g = Geometry::compute(&m);
        let w = walls(&m, |name| match name {
            "inner" => Wall::grey(e1, t1),
            "outer" => Wall::grey(e2, t2),
            _ => unreachable!("periodic"),
        });
        let s = Settings {
            bundles: 400_000,
            ..Settings::default()
        };
        let sol = Domain::whole(&m, &g)
            .solve(&vec![t1; m.n_cells], &vec![0.0; m.n_cells], &w, &s)
            .unwrap();
        check_ledger(&sol);
        let (p_in, err_in, a1) = net_power(&m, &g, &sol, "inner");
        let (p_out, err_out, a2) = net_power(&m, &g, &sol, "outer");
        let exact =
            a1 * SIGMA * (t1.powi(4) - t2.powi(4)) / (1.0 / e1 + a1 / a2 * (1.0 / e2 - 1.0));
        eprintln!(
            "cylinders ε {e1}/{e2}: outer {p_out:.5e} inner {p_in:.5e} exact {exact:.5e} \
             ({:+.2e}, σ {:.1e})",
            (p_out - exact) / exact,
            err_out / exact
        );
        assert!(
            (p_out - exact).abs() < 3.0 * err_out,
            "{p_out} against {exact}"
        );
        assert!(
            (p_out - exact).abs() < 0.01 * exact,
            "{p_out} against {exact}"
        );
        // what the outer cylinder gains the inner one loses (closed gap)
        assert!(
            (p_in + p_out).abs() < 3.0 * (err_in + err_out),
            "{p_in} {p_out}"
        );
    }
}

/// A grey gas of optical thickness τ = 1 between black plates at T₁ and
/// T₂, the sides periodic, brought to radiative equilibrium (each cell
/// emits what it absorbs) by repeated calls: the flux into the cold plate
/// is Ψ σ (T₁⁴ − T₂⁴) with Ψ = 0.55341 of the exact integral equation
/// (`exact::slab_equilibrium`), and the emissive power across the slab
/// follows the exact φ.
#[test]
fn grey_gas_in_radiative_equilibrium_between_periodic_sides() {
    let (t1, t2, l, kappa) = (1000.0f64, 500.0f64, 0.1, 10.0);
    let n = 20;
    let m = pairs(
        &box_mesh(Kind::Hex, [n, 2, 2], [l, 0.02, 0.02]),
        &[("ymin", "ymax"), ("zmin", "zmax")],
    );
    let g = Geometry::compute(&m);
    let w = walls(&m, |name| match name {
        "xmin" => Wall::black(t1),
        "xmax" => Wall::black(t2),
        _ => unreachable!("periodic"),
    });
    let (e1, e2) = (SIGMA * t1.powi(4), SIGMA * t2.powi(4));
    // start at the mean emissive power; each call sets σT⁴ of a cell to
    // what it absorbed over 4κV (the fixed point is the equilibrium)
    let mut eb = vec![0.5 * (e1 + e2); m.n_cells];
    let d = Domain::whole(&m, &g);
    let mut q_mean = 0.0;
    let mut eb_mean = vec![0.0; m.n_cells];
    let (calls, keep) = (40u64, 20u64);
    for call in 0..calls {
        let t: Vec<f64> = eb.iter().map(|&e| (e / SIGMA).powf(0.25)).collect();
        let s = Settings {
            bundles: 100_000,
            call,
            ..Settings::default()
        };
        let sol = d.solve(&t, &vec![kappa; m.n_cells], &w, &s).unwrap();
        check_ledger(&sol);
        for (c, e) in eb.iter_mut().enumerate().take(m.n_cells) {
            let absorbed = sol.absorbed[c] as f64 * sol.quantum;
            *e = absorbed / (4.0 * kappa * g.cell_volume[c]);
        }
        if call >= calls - keep {
            let (p, _, a) = net_power(&m, &g, &sol, "xmax");
            q_mean += p / a / keep as f64;
            for (mean, e) in eb_mean.iter_mut().zip(&eb).take(m.n_cells) {
                *mean += e / keep as f64;
            }
        }
    }
    let (psi, phi) = slab_equilibrium(kappa * l, 400);
    let psi_mc = q_mean / (e1 - e2);
    eprintln!("equilibrium slab τ = 1: Ψ {psi_mc:.5} exact {psi:.5}");
    assert!(
        (psi_mc - psi).abs() < 0.01 * psi,
        "Ψ {psi_mc} against {psi}"
    );
    // the emissive power of the layers against the exact φ (averaged over
    // the 20 layers of the exact solution in each cell layer)
    let per = phi.len() / n;
    for i in 0..n {
        let exact: f64 = phi[i * per..(i + 1) * per].iter().sum::<f64>() / per as f64;
        let (mut s, mut k) = (0.0, 0);
        for (c, mean) in eb_mean.iter().enumerate().take(m.n_cells) {
            let x = g.cell_centroid[c][0];
            if x > i as f64 * l / n as f64 && x < (i + 1) as f64 * l / n as f64 {
                s += (mean - e2) / (e1 - e2);
                k += 1;
            }
        }
        let mc = s / k as f64;
        assert!(
            (mc - exact).abs() < 0.01,
            "layer {i}: φ {mc:.4} against {exact:.4}"
        );
    }
}
