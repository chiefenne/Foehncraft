//! Scattering particle clouds in the Monte Carlo transport (fog track C9,
//! D497): the isotropically scattering grey slab against the exact
//! solution of its integral equation, the exact energy account, the
//! Henyey–Greenstein phase function, and bitwise the same tallies on any
//! number of ranks.

use foehncraft_mesh::decompose::extract;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::partition::{Method, partition};
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_parallel::{Communicator, ThreadComm};
use foehncraft_radiation::exact::slab_scattering;
use foehncraft_radiation::{
    CpuDevicePath, Domain, HostEmission, Lent, Metered, Particles, SIGMA, Settings, Solution, Wall,
};

fn slab(n: usize, perturb: f64) -> Mesh {
    let mut s = BoxSpec::new(Kind::Hex, 3, [n, 2, 2]);
    s.upper = [1.0, 0.5, 0.5];
    s.perturb = perturb;
    s.generate().unwrap()
}

fn walls(m: &Mesh, t_hot: f64) -> Vec<Wall> {
    m.boundaries
        .iter()
        .map(|b| match b.name.as_str() {
            "xmin" => Wall::black(t_hot),
            "xmax" => Wall::black(0.0),
            _ => Wall::mirror(),
        })
        .collect()
}

/// Area mean of a wall value over boundary `name` and its error.
fn wall_mean(m: &Mesh, g: &Geometry, name: &str, v: &[f64], e: &[f64]) -> (f64, f64) {
    let b = m.boundaries.iter().find(|b| b.name == name).unwrap();
    let first = m.n_interior_faces();
    let (mut s, mut a, mut err) = (0.0, 0.0, 0.0);
    for f in b.start - first..b.start - first + b.len {
        let x = g.face_area[first + f];
        let af = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        s += v[f] * af;
        err += (e[f] * af).powi(2);
        a += af;
    }
    (s / a, err.sqrt() / a)
}

fn check_ledger(s: &Solution) {
    assert!(s.ledger.closes(), "{:?}", s.ledger);
    assert_eq!(s.ledger.lost, 0, "{:?}", s.ledger);
}

/// One call on the slab of unit thickness: absorption `kappa`, scattering
/// `sigma` with asymmetry `g`, gas at `t_gas`, hot black plate xmin at
/// `t_hot`, cold black plate xmax.
fn call(
    m: &Mesh,
    kappa: f64,
    sigma: f64,
    g: f64,
    t_gas: f64,
    t_hot: f64,
    bundles: u64,
) -> Solution {
    let geo = Geometry::compute(m);
    let n = m.n_cells;
    let none = vec![0.0; n];
    let sig = vec![sigma; n];
    let asym = vec![g; n];
    let s = Settings {
        bundles,
        ..Settings::default()
    };
    Domain::whole(m, &geo)
        .with_particles(Particles {
            absorption: &none,
            scattering: &sig,
            asymmetry: &asym,
        })
        .solve(&vec![t_gas; n], &vec![kappa; n], &walls(m, t_hot), &s)
        .unwrap()
}

/// The slab against the exact solution: the flux into the cold plate
/// (transmitted, or emitted by the medium) and into the hot one, within
/// three standard errors, for albedos 0.5 to 1 and τ from 0.5 to 4, on a
/// regular and a perturbed mesh.
#[test]
fn scattering_slab_against_the_exact_solution() {
    let t = 1000.0f64;
    let eb = SIGMA * t.powi(4);
    // (κ, σ, gas emits, mesh perturbation)
    let cases = [
        (0.25, 0.25, false, 0.0),
        (0.25, 0.75, false, 0.0),
        (0.0, 1.0, false, 0.2),
        (0.5, 1.5, false, 0.0),
        (0.0, 4.0, false, 0.0),
        (0.5, 0.5, true, 0.0),
        (1.0, 1.0, true, 0.2),
    ];
    for (kappa, sigma, gas, perturb) in cases {
        let m = slab(20, perturb);
        let g = Geometry::compute(&m);
        let (t_gas, t_hot) = if gas { (t, 0.0) } else { (0.0, t) };
        let sol = call(&m, kappa, sigma, 0.0, t_gas, t_hot, 200_000);
        check_ledger(&sol);
        let tau = kappa + sigma;
        let omega = sigma / tau;
        let (e_gas, e1) = if gas { (eb, 0.0) } else { (0.0, eb) };
        let (q0, ql) = slab_scattering(tau, omega, e_gas, e1, 0.0, 200);
        // the cold plate absorbs ql; the hot plate's net (absorbed minus
        // emitted) is −q0
        let (qc, ec) = wall_mean(&m, &g, "xmax", &sol.wall_net, &sol.wall_net_error);
        let (qh, eh) = wall_mean(&m, &g, "xmin", &sol.wall_net, &sol.wall_net_error);
        eprintln!(
            "slab κ {kappa} σ {sigma} gas {gas}: cold {:.5} exact {:.5} (σ {:.1e}); hot {:.5} \
             exact {:.5} (σ {:.1e})",
            qc / eb,
            ql / eb,
            ec / eb,
            qh / eb,
            -q0 / eb,
            eh / eb
        );
        assert!(
            (qc - ql).abs() < 3.0 * ec + 2e-4 * eb,
            "cold plate {qc} vs {ql}"
        );
        assert!(
            (qh + q0).abs() < 3.0 * eh + 2e-4 * eb,
            "hot plate {qh} vs {}",
            -q0
        );
    }
}

/// Without scattering the particles change nothing: a cloud of zero
/// scattering gives bitwise the tallies of no cloud; its absorption adds
/// to the gas's exactly.
#[test]
fn a_cloud_without_scattering_is_the_old_call() {
    let m = slab(10, 0.1);
    let geo = Geometry::compute(&m);
    let n = m.n_cells;
    let s = Settings {
        bundles: 20_000,
        ..Settings::default()
    };
    let w = walls(&m, 900.0);
    let t = vec![1200.0; n];
    let plain = Domain::whole(&m, &geo)
        .solve(&t, &vec![0.7; n], &w, &s)
        .unwrap();
    let zero = vec![0.0; n];
    let part = vec![0.3; n];
    let cloud = Domain::whole(&m, &geo)
        .with_particles(Particles {
            absorption: &part,
            scattering: &zero,
            asymmetry: &[],
        })
        .solve(&t, &vec![0.4; n], &w, &s)
        .unwrap();
    assert_eq!(plain.ledger, cloud.ledger);
    assert_eq!(plain.absorbed, cloud.absorbed);
    assert_eq!(plain.wall_absorbed, cloud.wall_absorbed);
}

/// Forward scattering (g > 0) lets more through than isotropic
/// scattering, and about as much as isotropic scattering with σ (1 − g)
/// (the transport approximation, within a few per cent in a slab); the
/// energy account closes.
#[test]
fn forward_scattering_transmits_more() {
    let m = slab(20, 0.0);
    let g = Geometry::compute(&m);
    let t = 1000.0f64;
    let eb = SIGMA * t.powi(4);
    let (kappa, sigma, asym) = (0.2, 2.0, 0.8);
    let q = |sigma: f64, asym: f64| {
        let sol = call(&m, kappa, sigma, asym, 0.0, t, 200_000);
        check_ledger(&sol);
        wall_mean(&m, &g, "xmax", &sol.wall_net, &sol.wall_net_error).0 / eb
    };
    let iso = q(sigma, 0.0);
    let fwd = q(sigma, asym);
    let scaled = q(sigma * (1.0 - asym), 0.0);
    eprintln!("transmitted: isotropic {iso:.4}, g = {asym} {fwd:.4}, scaled {scaled:.4}");
    assert!(fwd > 1.3 * iso, "{fwd} vs {iso}");
    assert!((fwd / scaled - 1.0).abs() < 0.08, "{fwd} vs {scaled}");
}

/// On 2, 3 and 4 ranks a scattering call gives bitwise the tallies of one
/// rank: the scattering depth travels with the bundle.
#[test]
fn scattering_on_ranks_is_bitwise_one_rank() {
    let m = slab(12, 0.15);
    let g = Geometry::compute(&m);
    let n = m.n_cells;
    let t: Vec<f64> = (0..n)
        .map(|c| 800.0 + 400.0 * g.cell_centroid[c][0])
        .collect();
    let kappa: Vec<f64> = (0..n).map(|c| 0.3 + 0.2 * g.cell_centroid[c][1]).collect();
    let ka: Vec<f64> = (0..n).map(|c| 0.1 * g.cell_centroid[c][2]).collect();
    let sg: Vec<f64> = (0..n).map(|c| 1.5 + g.cell_centroid[c][0]).collect();
    let gg: Vec<f64> = (0..n).map(|c| 0.6 * g.cell_centroid[c][0]).collect();
    let w = walls(&m, 1100.0);
    let s = Settings {
        bundles: 30_000,
        ..Settings::default()
    };
    let p = Particles {
        absorption: &ka,
        scattering: &sg,
        asymmetry: &gg,
    };
    let one = Domain::whole(&m, &g)
        .with_particles(p)
        .solve(&t, &kappa, &w, &s)
        .unwrap();
    check_ledger(&one);
    for ranks in [2, 3, 4] {
        let part = partition(&m, &g, ranks, Method::Rcb).unwrap();
        let parts = ThreadComm::run(ranks, |c| {
            let comm: &dyn Communicator = &*c;
            let local = extract(&m, &part, comm.rank(), 1).unwrap();
            let lg = local.geometry(comm);
            let own = local.mesh.n_cells;
            let pos: Vec<usize> = local.cell_position[..own]
                .iter()
                .map(|&p| p as usize)
                .collect();
            let pick = |v: &[f64]| pos.iter().map(|&p| v[p]).collect::<Vec<f64>>();
            let (lt, lk, la, ls, lg2) = (pick(&t), pick(&kappa), pick(&ka), pick(&sg), pick(&gg));
            let lw: Vec<Wall> = local
                .mesh
                .boundaries
                .iter()
                .map(|b| w[m.boundaries.iter().position(|x| x.name == b.name).unwrap()])
                .collect();
            let sol = Domain::rank(&local, &lg, comm)
                .with_particles(Particles {
                    absorption: &la,
                    scattering: &ls,
                    asymmetry: &lg2,
                })
                .solve(&lt, &lk, &lw, &s)
                .unwrap();
            (pos, sol)
        });
        for (pos, sol) in &parts {
            assert_eq!(sol.ledger, one.ledger, "{ranks} ranks");
            for (c, &p) in pos.iter().enumerate() {
                assert_eq!(sol.absorbed[c], one.absorbed[p], "cell {p}, {ranks} ranks");
            }
        }
    }
}

/// A device scatters as the CPU threads do (GPU plan G5): the device data
/// path gives the bits of the threads for an isotropic and a forward
/// scattering cloud that also absorbs, with the gas and the plate emitting,
/// in one launch and in several.
#[test]
fn a_device_scatters_as_the_threads() {
    let m = slab(8, 0.2);
    let geo = Geometry::compute(&m);
    let n = m.n_cells;
    let absorb = vec![0.3; n];
    let scatter = vec![1.5; n];
    for (g, launch) in [(0.0, 1u64 << 20), (0.8, 4096)] {
        let asym = vec![g; n];
        let cloud = Particles {
            absorption: &absorb,
            scattering: &scatter,
            asymmetry: &asym,
        };
        let s = Settings {
            bundles: 30_000,
            launch,
            ..Settings::default()
        };
        let (t, kappa, w) = (vec![900.0; n], vec![0.2; n], walls(&m, 1000.0));
        let threads = Domain::whole(&m, &geo)
            .with_particles(cloud)
            .solve(&t, &kappa, &w, &s)
            .unwrap();
        check_ledger(&threads);
        let mut book = Metered::new(Box::new(CpuDevicePath));
        let device = Domain::whole(&m, &geo)
            .with_particles(cloud)
            .on_device(Box::new(HostEmission(Lent(&mut book))))
            .unwrap()
            .solve(&t, &kappa, &w, &s)
            .unwrap();
        assert_eq!(threads, device, "g = {g}");
        // and with the bundles emitted on the device
        let emitting = Domain::whole(&m, &geo)
            .with_particles(cloud)
            .on_device(Box::new(CpuDevicePath))
            .unwrap()
            .solve(&t, &kappa, &w, &s)
            .unwrap();
        assert_eq!(threads, emitting, "g = {g}, emitted on the device");
        // the book of the lent device with the bundles emitted on the
        // host: every bundle once, its record and the medium up, the
        // tallies down
        let u = book.used;
        assert_eq!(u.bundles as i64, device.bundles);
        assert!(u.launches >= device.bundles as u64 / launch, "{u:?}");
        let nb = device.wall_absorbed.len() as u64;
        assert_eq!(
            u.bytes_down,
            u.launches * 8 * (u64::from(s.batches) * (n as u64 + 2 * nb) + 3)
        );
        // records, and per launch κ, σ, g per cell and ε, kind, normal per face
        assert_eq!(
            u.bytes_up,
            u.bundles * 184 + u.launches * (3 * 8 * n as u64 + (8 + 1 + 24) * nb)
        );
    }
}
