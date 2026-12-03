//! Checks of the line-by-line reference (RA3) against exact results: the
//! Elsasser band, the Ladenburg–Reiche equivalent width, the grey slab and
//! cube, the spectral Monte Carlo slab and box against the exact
//! line-by-line slab, bitwise results on any number of threads.

use foehncraft_radiation::exact::{cube_wall_flux_mean, slab_wall_flux};
use foehncraft_radiation::kdist_table::KdistTable;
use foehncraft_radiation::lbl::boxmc::{self, BoxDomain, BoxWall};
use foehncraft_radiation::lbl::hitran::{Partition, PartitionSet};
use foehncraft_radiation::lbl::kdist::{
    GQuadrature, fsck_slab_points, local_slab_points, molar_density, multigroup_slab_points,
    rank_slab_points, scaling_groups, slw_quadrature,
};
use foehncraft_radiation::lbl::slab::{self, McSettings, Slab, SlabWall};
use foehncraft_radiation::lbl::spectrum::{
    self, ATM, Grid, K_B, LineShape, Profile, SIGMA, State, absorption, integrate, planck,
};
use foehncraft_radiation::lbl::synthetic;
use foehncraft_radiation::lbl::table::{self as ktable, TableModel, TableSpec};
use foehncraft_radiation::lbl::wsgg_fit::{FitSettings, fit, table_from_spectra};

fn partitions() -> PartitionSet {
    let mut q = PartitionSet::default();
    q.by_iso.insert((1, 1), Partition::Power(1.5));
    q.by_iso.insert((2, 1), Partition::Power(1.0));
    q
}

fn pool<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> R {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
        .install(f)
}

#[test]
fn elsasser_band_closed_sum() {
    let (d, s, gamma) = (1.0, 1e-20, 0.08);
    let lines = synthetic::regular_band(2, 2000.0, d, 401, s, gamma, 0.0);
    let st = State {
        temperature: 296.0,
        pressure: ATM,
        mole_fractions: vec![(2, 1.0)],
    };
    let wing = 60.0;
    let g = Grid::new(1990.0, 2010.0, 0.002).unwrap();
    let shape = LineShape {
        profile: Profile::Lorentz,
        wing,
        ..Default::default()
    };
    let k = absorption(&lines, &st, &partitions(), &g, &shape).unwrap();
    let n = ATM / (K_B * 296.0) * 1e-6;
    let sn = s * n * 100.0; // 1/m per cm⁻¹
    // lines beyond the cut are missing: about 2·(S N/d)·γ/(π W)
    let missing = 2.0 * sn / d * gamma / (std::f64::consts::PI * wing);
    let mut worst: f64 = 0.0;
    for (i, ki) in k.iter().enumerate() {
        let e = synthetic::elsasser_kappa(g.eta(i), 2000.0, sn, d, gamma);
        worst = worst.max(((ki + missing) - e).abs() / e);
    }
    assert!(worst < 2e-3, "largest relative error {worst}");
}

#[test]
fn ladenburg_reiche_equivalent_width() {
    let gamma = 0.1;
    let lines = synthetic::regular_band(2, 1500.0, 1.0, 1, 2e-20, gamma, 0.0);
    let st = State {
        temperature: 296.0,
        pressure: ATM,
        mole_fractions: vec![(2, 1.0)],
    };
    let wing = 200.0;
    let g = Grid::new(1290.0, 1710.0, 0.001).unwrap();
    let shape = LineShape {
        profile: Profile::Lorentz,
        wing,
        coarse: 20,
        ..Default::default()
    };
    let k = absorption(&lines, &st, &partitions(), &g, &shape).unwrap();
    let n = ATM / (K_B * 296.0) * 1e-6;
    for &x in &[0.01, 0.3, 3.0] {
        // path X in m; S N X in cm⁻¹
        let snx = 2e-20 * n * x * 100.0;
        let u = snx / (2.0 * std::f64::consts::PI * gamma);
        let w = integrate(&g, |i| 1.0 - (-k[i] * x).exp());
        // the wings beyond the cut hold about 2 S N X γ/(π W) (thin there)
        let cut = 2.0 * snx * gamma / (std::f64::consts::PI * wing);
        let exact = synthetic::ladenburg_reiche(gamma, u);
        assert!(
            ((w + cut) / exact - 1.0).abs() < 1e-4,
            "u {u}: {w} + {cut} against {exact}"
        );
    }
}

fn flat(grid: &Grid, k: f64) -> Vec<f64> {
    vec![k; grid.n]
}

#[test]
fn grey_slab_exact() {
    let g = Grid::new(10.0, 30_000.0, 2.0).unwrap();
    let t = 1000.0;
    let eb = integrate(&g, |i| planck(g.eta(i), t));
    for &tau in &[0.1, 1.0, 5.0] {
        let k = tau / 0.5;
        let s = Slab {
            thickness: vec![0.05; 10],
            temperature: vec![t; 10],
            spectrum: vec![0; 10],
            walls: [SlabWall {
                temperature: 0.0,
                emissivity: 1.0,
            }; 2],
        };
        let r = slab::exact(&s, &[flat(&g, k)], &g).unwrap();
        let q = eb * slab_wall_flux(tau);
        for net in &r.wall_net {
            assert!((net / q - 1.0).abs() < 1e-10, "τ {tau}: {net} vs {q}");
        }
        // energy: the sources balance the wall fluxes
        let src: f64 = r.source.iter().map(|v| v * 0.05).sum();
        assert!((src + r.wall_net[0] + r.wall_net[1]).abs() < 1e-9 * q);
    }
}

/// Spectra of a synthetic two-band gas at a few temperatures.
fn synthetic_spectra(temps: &[f64], grid: &Grid) -> Vec<Vec<f64>> {
    let lines = synthetic::example_bands(1, [1600.0, 3700.0], 3);
    temps
        .iter()
        .map(|&t| {
            let st = State {
                temperature: t,
                pressure: ATM,
                mole_fractions: vec![(1, 0.2)],
            };
            absorption(&lines, &st, &partitions(), grid, &LineShape::default()).unwrap()
        })
        .collect()
}

#[test]
fn monte_carlo_slab_against_the_exact_line_by_line_slab() {
    let g = Grid::new(1100.0, 4300.0, 0.02).unwrap();
    let temps = [800.0, 1400.0, 1800.0, 1200.0, 600.0];
    let spectra = synthetic_spectra(&temps, &g);
    let s = Slab {
        thickness: vec![0.1; 5],
        temperature: temps.to_vec(),
        spectrum: vec![0, 1, 2, 3, 4],
        walls: [
            SlabWall {
                temperature: 400.0,
                emissivity: 1.0,
            },
            SlabWall {
                temperature: 300.0,
                emissivity: 1.0,
            },
        ],
    };
    let ex = slab::exact(&s, &spectra, &g).unwrap();
    let mc = McSettings {
        bundles: 2_000_000,
        batches: 40,
        seed: 11,
    };
    let r = pool(4, || slab::monte_carlo(&s, &spectra, &g, &mc).unwrap());
    for side in 0..2 {
        let d = (r.wall_net[side] - ex.wall_net[side]).abs();
        assert!(
            d < 4.0 * r.wall_net_error[side] + 1e-9 * ex.wall_net[side].abs(),
            "wall {side}: {} ± {} vs {}",
            r.wall_net[side],
            r.wall_net_error[side],
            ex.wall_net[side]
        );
        assert!(r.wall_net_error[side] < 0.01 * ex.wall_net[side].abs());
    }
    for j in 0..5 {
        let d = (r.source[j] - ex.source[j]).abs();
        assert!(
            d < 4.0 * r.source_error[j],
            "layer {j}: {} ± {} vs {}",
            r.source[j],
            r.source_error[j],
            ex.source[j]
        );
    }
    // bitwise on one and on three threads
    let a = pool(1, || slab::monte_carlo(&s, &spectra, &g, &mc).unwrap());
    let b = pool(3, || slab::monte_carlo(&s, &spectra, &g, &mc).unwrap());
    assert_eq!(a, b);
    assert_eq!(a, r);
}

#[test]
fn grey_walls_across_a_transparent_slab() {
    let g = Grid::new(10.0, 20_000.0, 5.0).unwrap();
    let s = Slab {
        thickness: vec![0.2],
        temperature: vec![300.0],
        spectrum: vec![0],
        walls: [
            SlabWall {
                temperature: 1000.0,
                emissivity: 0.6,
            },
            SlabWall {
                temperature: 500.0,
                emissivity: 0.3,
            },
        ],
    };
    let r = slab::monte_carlo(
        &s,
        &[flat(&g, 0.0)],
        &g,
        &McSettings {
            bundles: 400_000,
            batches: 20,
            seed: 2,
        },
    )
    .unwrap();
    let e = |t: f64| integrate(&g, |i| planck(g.eta(i), t));
    let q = (e(1000.0) - e(500.0)) / (1.0 / 0.6 + 1.0 / 0.3 - 1.0);
    assert!(
        (r.wall_net[1] - q).abs() < 4.0 * r.wall_net_error[1],
        "{} ± {} vs {q}",
        r.wall_net[1],
        r.wall_net_error[1]
    );
    assert!((r.wall_net[0] + q).abs() < 4.0 * r.wall_net_error[0]);
}

#[test]
fn grey_cube_against_the_exact_wall_flux() {
    let g = Grid::new(10.0, 30_000.0, 10.0).unwrap();
    let t = 1200.0;
    let eb = integrate(&g, |i| planck(g.eta(i), t));
    let n = 8;
    let cold = BoxWall::Grey {
        temperature: 0.0,
        emissivity: 1.0,
    };
    let dom = BoxDomain {
        size: [1.0; 3],
        cells: [n; 3],
        temperature: vec![t; n * n * n],
        spectrum: vec![0; n * n * n],
        walls: [cold; 6],
    };
    let mc = McSettings {
        bundles: 2_000_000,
        batches: 32,
        seed: 5,
    };
    let r = pool(4, || {
        boxmc::monte_carlo(&dom, &[flat(&g, 1.0)], &g, &mc).unwrap()
    });
    let q = eb * cube_wall_flux_mean(1.0, [0.0, 1.0], [0.0, 1.0], 8);
    for (w, &[p, e]) in r.wall_power.iter().enumerate() {
        assert!((p - q).abs() < 4.0 * e, "wall {w}: {p} ± {e} vs {q}");
    }
    // energy account: what the gas emits reaches the walls
    let net_gas: f64 = r.source.iter().sum::<f64>() / (n * n * n) as f64;
    let walls: f64 = r.wall_power.iter().map(|w| w[0]).sum();
    assert!((net_gas + walls + r.roulette).abs() < 1e-9 * r.emitted);
}

#[test]
fn box_with_mirror_sides_is_the_slab() {
    let g = Grid::new(1100.0, 4300.0, 0.05).unwrap();
    let temps = [900.0, 1600.0, 1000.0];
    let spectra = synthetic_spectra(&temps, &g);
    let s = Slab {
        thickness: vec![0.1; 3],
        temperature: temps.to_vec(),
        spectrum: vec![0, 1, 2],
        walls: [SlabWall {
            temperature: 300.0,
            emissivity: 1.0,
        }; 2],
    };
    let ex = slab::exact(&s, &spectra, &g).unwrap();
    // the slab along z, 2 × 2 cells across with mirror sides
    let mut temperature = Vec::new();
    let mut spectrum = Vec::new();
    for (k, &t) in temps.iter().enumerate() {
        for _ in 0..4 {
            temperature.push(t);
            spectrum.push(k);
        }
    }
    let black = BoxWall::Grey {
        temperature: 300.0,
        emissivity: 1.0,
    };
    let dom = BoxDomain {
        size: [0.2, 0.2, 0.3],
        cells: [2, 2, 3],
        temperature,
        spectrum,
        walls: [
            BoxWall::Mirror,
            BoxWall::Mirror,
            BoxWall::Mirror,
            BoxWall::Mirror,
            black,
            black,
        ],
    };
    let mc = McSettings {
        bundles: 1_000_000,
        batches: 32,
        seed: 9,
    };
    let r = pool(4, || boxmc::monte_carlo(&dom, &spectra, &g, &mc).unwrap());
    for side in 0..2 {
        let area = 0.04;
        let [p, e] = r.wall_power[4 + side];
        let q = ex.wall_net[side] * area;
        assert!((p - q).abs() < 4.0 * e, "wall {side}: {p} ± {e} vs {q}");
    }
    let b = pool(2, || boxmc::monte_carlo(&dom, &spectra, &g, &mc).unwrap());
    assert_eq!(b, r);
}

#[test]
fn planck_mean_of_a_flat_spectrum() {
    let g = Grid::new(10.0, 30_000.0, 1.0).unwrap();
    let t = 1500.0;
    let frac = integrate(&g, |i| planck(g.eta(i), t)) / (SIGMA * t.powi(4));
    let kp = spectrum::planck_mean(&flat(&g, 2.0), &g, t);
    assert!((kp - 2.0 * frac).abs() < 1e-12);
}

#[test]
fn synthetic_gas_is_optically_like_a_furnace_gas() {
    // Planck mean of the synthetic two-band gas between 0.1 and 10 1/m at
    // 0.2 atm and 1000 K, of the order of water vapour in a furnace
    let g = Grid::new(1100.0, 4300.0, 0.02).unwrap();
    let sp = synthetic_spectra(&[1000.0], &g);
    let kp = spectrum::planck_mean(&sp[0], &g, 1000.0);
    assert!((0.1..10.0).contains(&kp), "{kp}");
}

#[test]
fn broken_line_lists_and_partition_tables_end_in_errors() {
    use foehncraft_radiation::lbl::hitran::{Filter, read_par};
    let dir = std::env::temp_dir().join(format!("foehn-lbl-broken-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let good = format!(
        "{:<160}",
        " 21 2349.143250 3.523E-18 0.000E+00.07570.098 1234.56780.75-.002345"
    );
    let cases: Vec<(&str, Vec<u8>)> = vec![
        ("truncated", good.as_bytes()[..40].to_vec()),
        (
            "letters",
            good.replacen("2349.143250", "2349.14x250", 1).into_bytes(),
        ),
        ("molecule", good.replacen(" 21", " x1", 1).into_bytes()),
        ("isotopologue", good.replacen(" 21", " 2#", 1).into_bytes()),
        (
            "negative width",
            good.replacen(".0757", "-.075", 1).into_bytes(),
        ),
        ("not ascii", good.replacen("0.098", "0.0é", 1).into_bytes()),
        ("binary", vec![0u8, 159, 146, 150, 255, 10, 1, 2]),
        (
            "nan",
            good.replacen(" 3.523E-18", "       NaN", 1).into_bytes(),
        ),
    ];
    for (name, bytes) in cases {
        let p = dir.join(format!("{}.par", name.replace(' ', "_")));
        std::fs::write(&p, bytes).unwrap();
        let mut v = Vec::new();
        let r = read_par(
            &p,
            Filter {
                nu: [0.0, 1e9],
                min_s296: 0.0,
            },
            &mut v,
        );
        assert!(r.is_err(), "{name}: no error");
    }
    // an empty file and a missing file
    let p = dir.join("empty.par");
    std::fs::write(&p, b"").unwrap();
    let mut v = Vec::new();
    assert_eq!(
        read_par(
            &p,
            Filter {
                nu: [0.0, 1e9],
                min_s296: 0.0
            },
            &mut v
        )
        .unwrap()
        .kept,
        0
    );
    assert!(
        read_par(
            &dir.join("missing.par"),
            Filter {
                nu: [0.0, 1e9],
                min_s296: 0.0
            },
            &mut v
        )
        .is_err()
    );
    // partition tables
    for (name, text) in [
        ("one", "296 100\n"),
        ("columns", "100\n296 1\n"),
        ("order", "300 2\n200 1\n"),
        ("zero", "100 0\n400 3\n"),
        ("span", "500 1\n600 2\n"),
        ("words", "a b\n"),
    ] {
        let p = dir.join(format!("q_{name}.txt"));
        std::fs::write(&p, text).unwrap();
        assert!(Partition::read(&p).is_err(), "{name}: no error");
    }
    let p = dir.join("q_ok.txt");
    std::fs::write(&p, "# T Q\n100 10\n296 30\n1000 100\n").unwrap();
    let q = Partition::read(&p).unwrap();
    assert!((q.ratio(1000.0).unwrap() - 100.0 / 30.0).abs() < 1e-12);
    assert!(q.ratio(2000.0).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fsck_of_an_isothermal_slab_converges_to_the_line_by_line_slab() {
    let g = Grid::new(1100.0, 4300.0, 0.02).unwrap();
    let cold = SlabWall {
        temperature: 300.0,
        emissivity: 1.0,
    };
    let sp = synthetic_spectra(&[1500.0], &g);
    for l in [0.05, 0.5, 5.0] {
        let s = Slab {
            thickness: vec![l / 10.0; 10],
            temperature: vec![1500.0; 10],
            spectrum: vec![0; 10],
            walls: [cold; 2],
        };
        let ex = slab::exact(&s, &sp, &g).unwrap();
        for (n, tol) in [(8, 3e-2), (16, 4e-3), (32, 2e-3)] {
            let q = GQuadrature::two_panel(n, 0.9);
            let pts = fsck_slab_points(&s, &sp, &g, &sp[0], 1500.0, &q);
            let r = slab::exact_points(&s.thickness, &pts).unwrap();
            for side in 0..2 {
                let e = r.wall_net[side] / ex.wall_net[side] - 1.0;
                assert!(e.abs() < tol, "L {l}, {n} points: wall error {e:.2e}");
            }
            let peak = ex.source.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for (a, b) in r.source.iter().zip(&ex.source) {
                assert!((a - b).abs() < 10.0 * tol * peak, "L {l}, {n}: {a} vs {b}");
            }
        }
    }
}

#[test]
fn fsck_of_a_hot_core_slab_shows_the_correlation_error() {
    // The FSCK assumption (a spectrum correlated over the temperatures)
    // breaks between 600 K and 1800 K layers: the wall fluxes come out some
    // 7–11 % low whatever the reference state. This is the error the
    // multi-scale method of RA4 removes; the test keeps its size known.
    let g = Grid::new(1100.0, 4300.0, 0.02).unwrap();
    let cold = SlabWall {
        temperature: 300.0,
        emissivity: 1.0,
    };
    let temps = [800.0, 1400.0, 1800.0, 1200.0, 600.0];
    let spectra = synthetic_spectra(&temps, &g);
    let s = Slab {
        thickness: vec![0.1; 5],
        temperature: temps.to_vec(),
        spectrum: vec![0, 1, 2, 3, 4],
        walls: [cold; 2],
    };
    let ex = slab::exact(&s, &spectra, &g).unwrap();
    let q = GQuadrature::two_panel(32, 0.9);
    for (t0, r0) in [(1200.0, 3), (1400.0, 1), (1800.0, 2)] {
        let pts = fsck_slab_points(&s, &spectra, &g, &spectra[r0], t0, &q);
        let r = slab::exact_points(&s.thickness, &pts).unwrap();
        for side in 0..2 {
            let e = r.wall_net[side] / ex.wall_net[side] - 1.0;
            assert!((-0.15..-0.02).contains(&e), "T₀ {t0}, wall {side}: {e:.3}");
        }
        // the hot core, where most of the emission is, within 5 %
        assert!((r.source[2] / ex.source[2] - 1.0).abs() < 0.05);
    }
}

#[test]
fn wsgg_fit_to_the_line_by_line_emissivities() {
    let g = Grid::new(1100.0, 4300.0, 0.05).unwrap();
    let temps: Vec<f64> = (0..9).map(|i| 500.0 + 250.0 * f64::from(i)).collect();
    let paths: Vec<f64> = (0..21)
        .map(|i| 1e-3 * 10f64.powf(f64::from(i) * 0.2))
        .collect();
    let spectra = synthetic_spectra(&temps, &g);
    let table = table_from_spectra(&spectra, &g, &temps, 0.2 * ATM, &paths);
    let mut last = f64::INFINITY;
    for (n, rms) in [(3, 0.05), (4, 0.025), (5, 0.02)] {
        let f = fit(
            &table,
            &FitSettings {
                gases: n,
                order: 4,
                ..FitSettings::default()
            },
        )
        .unwrap();
        assert!(f.rms_error < rms, "{n} gases: {f:?}");
        assert!(f.rms_error < last, "more grey gases fit better");
        assert!(f.a_min > -0.01 && f.a_sum_max < 1.0, "{f:?}");
        assert!(f.k.windows(2).all(|p| p[0] < p[1]));
        last = f.rms_error;
    }
}

#[test]
fn slw_converges_to_the_line_by_line_slab_and_to_fsck() {
    let g = Grid::new(1100.0, 4300.0, 0.02).unwrap();
    let cold = SlabWall {
        temperature: 300.0,
        emissivity: 1.0,
    };
    // isothermal, homogeneous: SLW converges to the exact slab with the
    // number of grey gases
    let st = |t: f64| State {
        temperature: t,
        pressure: ATM,
        mole_fractions: vec![(1, 0.2)],
    };
    let sp = synthetic_spectra(&[1500.0], &g);
    let nmol = molar_density(&st(1500.0));
    for l in [0.05, 0.5, 5.0] {
        let s = Slab {
            thickness: vec![l / 10.0; 10],
            temperature: vec![1500.0; 10],
            spectrum: vec![0; 10],
            walls: [cold; 2],
        };
        let ex = slab::exact(&s, &sp, &g).unwrap();
        for (n, tol) in [(10, 0.05), (20, 0.01), (40, 2.5e-3)] {
            let (q, _) = slw_quadrature(&sp[0], &g, 1500.0, nmol, n, 1e-5, 1e2);
            let pts = fsck_slab_points(&s, &sp, &g, &sp[0], 1500.0, &q);
            let r = slab::exact_points(&s.thickness, &pts).unwrap();
            let e = r.wall_net[0] / ex.wall_net[0] - 1.0;
            assert!(e.abs() < tol, "L {l}, {n} grey gases: {e:.2e}");
        }
    }
    // non-isothermal: the rank-correlated SLW tends to the FSCK answer
    let temps = [800.0, 1400.0, 1800.0, 1200.0, 600.0];
    let spectra = synthetic_spectra(&temps, &g);
    let s = Slab {
        thickness: vec![0.1; 5],
        temperature: temps.to_vec(),
        spectrum: vec![0, 1, 2, 3, 4],
        walls: [cold; 2],
    };
    let fs = {
        let q = GQuadrature::two_panel(32, 0.9);
        let pts = fsck_slab_points(&s, &spectra, &g, &spectra[2], 1800.0, &q);
        slab::exact_points(&s.thickness, &pts).unwrap()
    };
    let (q, _) = slw_quadrature(
        &spectra[2],
        &g,
        1800.0,
        molar_density(&st(1800.0)),
        20,
        1e-5,
        1e2,
    );
    let pts = fsck_slab_points(&s, &spectra, &g, &spectra[2], 1800.0, &q);
    let r = slab::exact_points(&s.thickness, &pts).unwrap();
    for side in 0..2 {
        let d = r.wall_net[side] / fs.wall_net[side] - 1.0;
        assert!(d.abs() < 0.01, "wall {side}: SLW {d:.3} from FSCK");
    }
}

#[test]
fn rank_correlation_keeps_each_layers_planck_mean_and_the_isothermal_slab() {
    let g = Grid::new(1100.0, 4300.0, 0.05).unwrap();
    let cold = SlabWall {
        temperature: 300.0,
        emissivity: 1.0,
    };
    let temps = [800.0, 1400.0, 1800.0, 1200.0, 600.0];
    let spectra = synthetic_spectra(&temps, &g);
    let s = Slab {
        thickness: vec![0.1; 5],
        temperature: temps.to_vec(),
        spectrum: vec![0, 1, 2, 3, 4],
        walls: [cold; 2],
    };
    let q = GQuadrature::two_panel(64, 0.9);
    // the Planck means do not depend on T_b; 64 points leave a few percent
    // of quadrature error where k varies by decades inside a cell
    for t_b in [1000.0, 1800.0, 2500.0] {
        let pts = rank_slab_points(&s, &spectra, &g, t_b, &q);
        for (j, &t) in temps.iter().enumerate() {
            let e = spectrum::integrate(&g, |i| planck(g.eta(i), t));
            let mean = spectrum::integrate(&g, |i| spectra[j][i] * planck(g.eta(i), t)) / e;
            let sum: f64 = pts
                .iter()
                .map(|p| p.weight * p.kappa[j] * p.emission[j])
                .sum();
            let got = sum / e;
            assert!(
                (got / mean - 1.0).abs() < 6e-2,
                "T_b {t_b}, layer {j}: Planck mean {got} vs {mean}"
            );
        }
    }
    // one isothermal layer: exact up to the quadrature, as with a reference
    let iso = Slab {
        thickness: vec![0.05; 10],
        temperature: vec![1500.0; 10],
        spectrum: vec![0; 10],
        walls: [cold; 2],
    };
    let sp = synthetic_spectra(&[1500.0], &g);
    let ex = slab::exact(&iso, &sp, &g).unwrap();
    let pts = rank_slab_points(&iso, &sp, &g, 1500.0, &GQuadrature::two_panel(32, 0.9));
    let r = slab::exact_points(&iso.thickness, &pts).unwrap();
    let e = r.wall_net[0] / ex.wall_net[0] - 1.0;
    assert!(e.abs() < 2e-3, "isothermal wall error {e:.2e}");
}

#[test]
fn multi_group_fsck_is_the_single_group_for_one_group_and_closer_to_exact_with_four() {
    let g = Grid::new(1100.0, 4300.0, 0.05).unwrap();
    let cold = SlabWall {
        temperature: 300.0,
        emissivity: 1.0,
    };
    // a hot core between cold layers: the lines of the hot gas are not
    // those the cold gas absorbs
    let temps = [450.0, 700.0, 1400.0, 1800.0, 1400.0, 700.0, 450.0, 400.0];
    let spectra = synthetic_spectra(&temps, &g);
    let s = Slab {
        thickness: vec![0.1; temps.len()],
        temperature: temps.to_vec(),
        spectrum: (0..temps.len()).collect(),
        walls: [cold; 2],
    };
    let q = GQuadrature::two_panel(16, 0.9);
    let ex = slab::exact(&s, &spectra, &g).unwrap();
    let all: Vec<u32> = (0..g.n as u32).collect();
    for local in [false, true] {
        let single = if local {
            local_slab_points(&s, &spectra, &g, &spectra[3], 1800.0, &q)
        } else {
            fsck_slab_points(&s, &spectra, &g, &spectra[3], 1800.0, &q)
        };
        let one = multigroup_slab_points(
            &s,
            &spectra,
            &g,
            &spectra[3],
            1800.0,
            &q,
            std::slice::from_ref(&all),
            local,
        );
        let a = slab::exact_points(&s.thickness, &single).unwrap();
        let b = slab::exact_points(&s.thickness, &one).unwrap();
        for side in 0..2 {
            let d = b.wall_net[side] / a.wall_net[side] - 1.0;
            assert!(d.abs() < 1e-9, "one group, wall {side}: {d:.2e}");
        }
        let groups = scaling_groups(&spectra[3], &spectra[7], &g, 1800.0, 4);
        assert_eq!(groups.iter().map(Vec::len).sum::<usize>(), g.n);
        let pts = multigroup_slab_points(&s, &spectra, &g, &spectra[3], 1800.0, &q, &groups, local);
        let m = slab::exact_points(&s.thickness, &pts).unwrap();
        for side in 0..2 {
            let e1 = (a.wall_net[side] / ex.wall_net[side] - 1.0).abs();
            let e4 = (m.wall_net[side] / ex.wall_net[side] - 1.0).abs();
            assert!(
                e4 < 0.5 * e1 && e4 < 0.1,
                "local {local}, wall {side}: 4 groups {e4:.3} vs 1 group {e1:.3}"
            );
        }
    }
}

#[test]
fn fsck_and_slw_tables_reproduce_the_direct_slab() {
    let g = Grid::new(1100.0, 4300.0, 0.02).unwrap();
    let lines = synthetic::example_bands(1, [1600.0, 3700.0], 3);
    let q = partitions();
    let spectrum = |s: &State| absorption(&lines, s, &q, &g, &LineShape::default());
    let st = |t: f64, x: f64| State {
        temperature: t,
        pressure: ATM,
        mole_fractions: vec![(1, x)],
    };
    let cold = SlabWall {
        temperature: 300.0,
        emissivity: 1.0,
    };
    let models = [
        TableModel::Fsck {
            points: 16,
            split: 0.9,
        },
        TableModel::Slw {
            gases: 20,
            cross_sections: [1e-5, 1e2],
        },
    ];
    // a multi-group table on its own grid points is the direct multi-group
    // slab, and the layer emission keeps its sum over the grey gases
    {
        let spec = TableSpec {
            model: TableModel::Fsck {
                points: 8,
                split: 0.9,
            },
            t0: 1800.0,
            reference: st(1800.0, 0.2),
            temperatures: vec![300.0, 600.0, 800.0, 1200.0, 1400.0, 1800.0],
            species: vec![(1, "H2O".into())],
            fractions: vec![vec![0.1, 0.2]],
            provenance: "synthetic H2O-like bands".into(),
            groups: 4,
        };
        let table = ktable::build(&spec, &g, spectrum).unwrap();
        let table = KdistTable::from_json(&table.to_json().unwrap()).unwrap();
        assert_eq!(table.n(), 32);
        let temps = [800.0, 1400.0, 1800.0, 1200.0, 600.0];
        let spectra: Vec<Vec<f64>> = temps
            .iter()
            .map(|&t| spectrum(&st(t, 0.2)).unwrap())
            .collect();
        let s = Slab {
            thickness: vec![0.1; 5],
            temperature: temps.to_vec(),
            spectrum: vec![0, 1, 2, 3, 4],
            walls: [cold; 2],
        };
        let groups = scaling_groups(
            &spectrum(&st(1800.0, 0.2)).unwrap(),
            &spectrum(&st(300.0, 0.2)).unwrap(),
            &g,
            1800.0,
            4,
        );
        let direct = {
            let pts = multigroup_slab_points(
                &s,
                &spectra,
                &g,
                &spectra[2],
                1800.0,
                &GQuadrature::two_panel(8, 0.9),
                &groups,
                false,
            );
            slab::exact_points(&s.thickness, &pts).unwrap()
        };
        let (pts, clamped) = ktable::slab_points(
            &table,
            &s.thickness,
            &s.temperature,
            &vec![vec![0.2]; 5],
            [300.0, 300.0],
        );
        assert_eq!(clamped, 0);
        let r = slab::exact_points(&s.thickness, &pts).unwrap();
        for side in 0..2 {
            let d = r.wall_net[side] / direct.wall_net[side] - 1.0;
            assert!(d.abs() < 1e-9, "multi-group table, wall {side}: {d:.2e}");
        }
        let mut look = table.lookup();
        let mut sh = vec![0.0; table.n()];
        for &t in &spec.temperatures {
            let sum = look.shares(t, &mut sh);
            let band = integrate(&g, |i| planck(g.eta(i), t)) / (SIGMA * t.powi(4));
            assert!(
                (sum / band - 1.0).abs() < 1e-9,
                "shares at {t} K: {sum} vs {band}"
            );
        }
    }
    for model in models {
        let spec = TableSpec {
            model: model.clone(),
            t0: 1800.0,
            reference: st(1800.0, 0.2),
            temperatures: std::iter::once(300.0)
                .chain((0..7).map(|i| 600.0 + 200.0 * f64::from(i)))
                .collect(),
            species: vec![(1, "H2O".into())],
            fractions: vec![vec![0.05, 0.1, 0.2, 0.3]],
            provenance: "synthetic H2O-like bands".into(),
            groups: 1,
        };
        let table = ktable::build(&spec, &g, spectrum).unwrap();
        let table = KdistTable::from_json(&table.to_json().unwrap()).unwrap();
        let reference = spectrum(&spec.reference).unwrap();
        let quad = GQuadrature {
            g: table.g.clone(),
            w: table.w.clone(),
        };
        // layers on table points: the table gives the direct slab; between
        // them the interpolation error (T between two table temperatures,
        // x between two mole fractions, both)
        for (temps, x, tol) in [
            ([800.0, 1400.0, 1800.0, 1200.0, 600.0], 0.2, 1e-9),
            ([700.0, 1300.0, 1700.0, 1100.0, 650.0], 0.2, 0.01),
            ([800.0, 1400.0, 1800.0, 1200.0, 600.0], 0.15, 0.02),
            ([700.0, 1300.0, 1700.0, 1100.0, 650.0], 0.15, 0.02),
        ] {
            let spectra: Vec<Vec<f64>> = temps
                .iter()
                .map(|&t| spectrum(&st(t, x)).unwrap())
                .collect();
            let s = Slab {
                thickness: vec![0.1; 5],
                temperature: temps.to_vec(),
                spectrum: vec![0, 1, 2, 3, 4],
                walls: [cold; 2],
            };
            let direct = {
                let pts = fsck_slab_points(&s, &spectra, &g, &reference, 1800.0, &quad);
                slab::exact_points(&s.thickness, &pts).unwrap()
            };
            let (pts, clamped) = ktable::slab_points(
                &table,
                &s.thickness,
                &s.temperature,
                &vec![vec![x]; 5],
                [300.0, 300.0],
            );
            assert_eq!(clamped, 0);
            let r = slab::exact_points(&s.thickness, &pts).unwrap();
            for side in 0..2 {
                let d = r.wall_net[side] / direct.wall_net[side] - 1.0;
                assert!(
                    d.abs() < tol,
                    "{}: wall {side}, x {x}: {d:.2e}",
                    table.model
                );
            }
            let scale = direct.source.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for (a, b) in r.source.iter().zip(&direct.source) {
                assert!(
                    (a - b).abs() < tol * scale + 1e-9,
                    "{}: source {a} vs {b}",
                    table.model
                );
            }
        }
    }
}
