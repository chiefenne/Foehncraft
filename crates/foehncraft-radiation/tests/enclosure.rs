//! Verification of the prescribed-field enclosures (RA4): the ray solution
//! against exact slabs and against the Monte Carlo solution, the diluted
//! look-up, and the gas models against the narrow-band results of Goutière,
//! Liu & Charette, JQSRT 64 (2000) 299-326 (single values, cited).

use foehncraft_mesh::Geometry;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_radiation::enclosure::{GasModel, RayBox, grey_gases};
use foehncraft_radiation::exact::expint;
use foehncraft_radiation::kdist_table::KdistTable;
use foehncraft_radiation::wsgg::{self, ATM, GreyGas, Mixture};
use foehncraft_radiation::{Domain, SIGMA, Settings, Wall};
use std::path::PathBuf;

fn table(name: &str) -> KdistTable {
    let f = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases")
        .join(name);
    KdistTable::from_json(&std::fs::read_to_string(f).unwrap()).unwrap()
}

fn mixture(x_h2o: f64, x_co2: f64) -> Mixture {
    Mixture {
        x_h2o,
        x_co2,
        pressure: ATM,
    }
}

/// A box with the fields of a model given by functions of the cell centre.
struct Case {
    size: [f64; 3],
    cells: [usize; 3],
    t: Vec<f64>,
    gases: Vec<GreyGas>,
}

impl Case {
    fn new(
        size: [f64; 3],
        cells: [usize; 3],
        temp: impl Fn([f64; 3]) -> f64,
        mix: impl Fn([f64; 3]) -> Mixture,
        model: GasModel<'_>,
    ) -> Self {
        let (mut t, mut m) = (Vec::new(), Vec::new());
        for k in 0..cells[2] {
            for j in 0..cells[1] {
                for i in 0..cells[0] {
                    let i = [i, j, k];
                    let p =
                        std::array::from_fn(|a| (i[a] as f64 + 0.5) * size[a] / cells[a] as f64);
                    t.push(temp(p));
                    m.push(mix(p));
                }
            }
        }
        let gases = grey_gases(model, &t, &m, &[], &[]).unwrap().gases;
        Self {
            size,
            cells,
            t,
            gases,
        }
    }

    /// Between cold walls.
    fn rays(&self) -> RayBox<'_> {
        RayBox {
            size: self.size,
            cells: self.cells,
            gases: &self.gases,
            temperature: &self.t,
            walls: [0.0; 6],
            wall_weight: vec![vec![0.0; self.gases.len()]; 6],
        }
    }
}

/// A rectangle 400 times longer than wide is a slab: the wall flux is
/// σT⁴ (1 − 2E₃(κL)), the source in the middle −4κσT⁴ E₂(κL/2) and its mean
/// the flux through both walls over the width, thin and thick.
#[test]
fn rays_match_the_exact_slab() {
    let (t, l) = (1200.0f64, 0.5);
    let e = SIGMA * t.powi(4);
    for tau in [0.1, 1.0, 10.0] {
        let k = tau / l;
        let c = Case::new(
            [l, 400.0 * l, 1.0],
            [1, 1, 1],
            |_| t,
            |_| mixture(0.0, 0.0),
            GasModel::Grey(k),
        );
        let (b, mid) = (c.rays(), [0.5 * l, 200.0 * l, 0.5]);
        let wall = [l, 200.0 * l, 0.5];
        let q = b.incident(1, wall, 60);
        let exact = e * (1.0 - 2.0 * expint(3, tau));
        assert!((q / exact - 1.0).abs() < 2e-3, "τ {tau}: {q} {exact}");
        let s = b.source(mid, 60);
        let exact = -4.0 * k * e * expint(2, 0.5 * tau);
        assert!((s / exact - 1.0).abs() < 3e-3, "τ {tau}: {s} {exact}");
    }
    // the mean source of a thick cell next to the wall, where the value at
    // its centre is far off
    let k = 40.0;
    let c = Case::new(
        [l, 400.0 * l, 1.0],
        [5, 1, 1],
        |_| t,
        |_| mixture(0.0, 0.0),
        GasModel::Grey(k),
    );
    let p = [0.05, 200.0 * l, 0.5];
    let net = |x: f64| 2.0 * e * (expint(3, k * x) - expint(3, k * (l - x)));
    let exact = (net(0.1) - net(0.0)) / 0.1;
    let mean = c.rays().cell_source(p, 60);
    assert!((mean / exact - 1.0).abs() < 3e-3, "{mean} {exact}");
    let point = c.rays().source(p, 60);
    assert!((point / exact - 1.0).abs() > 0.3, "{point} {exact}");
}

/// Rays and Monte Carlo share only the grey gases: every cell and face of a
/// box with varying temperature and mixture between warm walls agrees
/// within the standard errors. (The bundles are shared out over the batches,
/// so the errors between batches are somewhat larger than those of the sum:
/// the mean square of the deviations is below one.)
#[test]
fn rays_and_monte_carlo_agree() {
    let (size, cells) = ([1.0, 0.6, 0.8], [5, 4, 4]);
    let mut spec = BoxSpec::new(Kind::Hex, 3, cells);
    spec.upper = size;
    let m = spec.generate().unwrap();
    let g = Geometry::compute(&m);
    let first = m.n_interior_faces();
    let t = |p: [f64; 3]| 900.0 + 800.0 * p[0] * (1.0 - p[1]);
    let mix = |p: [f64; 3]| mixture(0.05 + 0.1 * p[2], 0.08);
    let ct: Vec<f64> = g.cell_centroid.iter().map(|&c| t(c)).collect();
    let cm: Vec<Mixture> = g.cell_centroid.iter().map(|&c| mix(c)).collect();
    let tw = 600.0;
    let nf = m.n_faces() - first;
    let owner: Vec<usize> = (first..m.n_faces()).map(|f| m.owner[f] as usize).collect();
    let table = table("flow/hitemp_fsck.json");
    let model = GasModel::Table {
        table: &table,
        dilute: false,
    };
    let gases = grey_gases(model, &ct, &cm, &vec![tw; nf], &owner).unwrap();
    assert_eq!(gases.clamped, 0);
    let sum = wsgg::solve_grey_sum(
        &Domain::whole(&m, &g),
        &ct,
        &vec![Wall::black(tw); nf],
        &gases.gases,
        &Settings {
            bundles: 400_000,
            ..Settings::default()
        },
    )
    .unwrap();
    assert!(sum.closed);
    let c = Case::new(size, cells, t, mix, model);
    let weight: Vec<f64> = gases.gases.iter().map(|g| g.face_weight[0]).collect();
    assert!((weight.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    let rays = RayBox {
        walls: [tw; 6],
        wall_weight: vec![weight; 6],
        ..c.rays()
    };
    let (mut chi, mut n) = (0.0, 0.0);
    for i in 0..m.n_cells {
        let mc = (sum.absorbed[i] - sum.emitted[i]) / g.cell_volume[i];
        let d = (mc - rays.cell_source(g.cell_centroid[i], 12)) / sum.source_error[i];
        assert!(d.abs() < 6.0, "cell {i}: {d} standard errors");
        chi += d * d;
        n += 1.0;
    }
    for f in 0..nf {
        let side = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]
            .iter()
            .position(|s| *s == m.boundaries[m.boundary_of(first + f).unwrap()].name)
            .unwrap();
        let ray = rays.face_incident(side, g.face_centroid[first + f], 12);
        let d = (sum.wall_incident[f] - ray) / sum.wall_net_error[f];
        assert!(d.abs() < 6.0, "face {f}: {d} standard errors");
        chi += d * d;
        n += 1.0;
    }
    let chi: f64 = chi / n;
    assert!(
        (0.2..1.6).contains(&chi),
        "mean square of the deviations {chi}"
    );
}

/// A mixture on the table is not touched by `dilute`; one of twice the
/// largest fractions gets twice the absorption coefficients of the edge,
/// and without `dilute` it is clamped and counted.
#[test]
fn a_rich_mixture_is_looked_up_diluted() {
    let table = table("flow/hitemp_fsck.json");
    let run = |x: f64, dilute: bool| {
        let model = GasModel::Table {
            table: &table,
            dilute,
        };
        let m = mixture(0.15 * x, 0.09 * x);
        grey_gases(model, &[1200.0], &[m], &[], &[]).unwrap()
    };
    let edge = run(1.0, false);
    assert_eq!(run(1.0, true), edge);
    let rich = run(2.0, true);
    assert_eq!((rich.clamped, rich.diluted), (0, 1));
    for (r, e) in rich.gases.iter().zip(&edge.gases) {
        assert!((r.kappa[0] - 2.0 * e.kappa[0]).abs() <= 1e-9 * e.kappa[0]);
        assert_eq!(r.cell_weight, e.cell_weight);
    }
    assert!(run(2.0, false).clamped > 0);
}

/// The two-dimensional enclosure of the paper, 1 m × 0.5 m between cold
/// black walls, 61 × 31 cells.
fn paper(temp: impl Fn([f64; 3]) -> f64, mix: Mixture, model: GasModel<'_>) -> Case {
    Case::new([1.0, 0.5, 0.1], [61, 31, 1], temp, |_| mix, model)
}

/// Relative deviations of a wall flux (`Some(side)`) or a source.
fn deviation(c: &Case, side: Option<usize>, p: [f64; 2], reference: f64) -> f64 {
    let (b, p) = (c.rays(), [p[0], p[1], 0.05]);
    let v = side.map_or_else(|| b.cell_source(p, 30), |s| b.face_incident(s, p, 30));
    let d = v / reference - 1.0;
    eprintln!("  {v:.4e} against {reference:.4e}: {:+.1} %", 100.0 * d);
    d
}

/// Cases 1 and 3 of the paper, 10 % CO₂ and 20 % H₂O at 1000 K, with our
/// FSCK and SLW tables from HITRAN lines: wall fluxes and source.
#[test]
fn isothermal_benchmarks_with_fsck_and_slw() {
    for (gas, mix, refs, band) in [
        (
            "co2",
            mixture(0.0, 0.10),
            [5537.0, 5479.0, -12590.0],
            [0.05, 0.05, 0.09],
        ),
        (
            "h2o",
            mixture(0.20, 0.0),
            [10640.0, 10495.0, -40000.0],
            [0.03, 0.03, 0.04],
        ),
    ] {
        for kind in ["fsck", "slw"] {
            eprintln!("{gas} {kind}");
            let t = table(&format!("radiation/hitran_{gas}_{kind}.json"));
            let model = GasModel::Table {
                table: &t,
                dilute: false,
            };
            let c = paper(|_| 1000.0, mix, model);
            for (i, (side, p)) in [
                (Some(3), [0.5, 0.5]),
                (Some(1), [1.0, 0.25]),
                (None, [0.5, 0.25]),
            ]
            .into_iter()
            .enumerate()
            {
                let d = deviation(&c, side, p, refs[i]);
                assert!(d.abs() < band[i], "{gas} {kind} {i}: {d}");
            }
        }
    }
}

/// Case 5 of the paper, the flame in 20 % H₂O and 10 % CO₂: the maximum of
/// the top wall flux, the end wall, the source at its peak and in the
/// middle. The published values are narrow-band results, not exact ones.
#[test]
fn flame_benchmark_with_every_model() {
    let temp = |p: [f64; 3]| {
        let y = (0.25 - p[1]).abs() / 0.25;
        let f = if p[0] < 0.1 {
            14000.0 * p[0] - 400.0
        } else {
            10000.0 / 9.0 * (1.0 - p[0])
        };
        f * (1.0 - 3.0 * y * y + 2.0 * y * y * y) + 800.0
    };
    let mix = mixture(0.20, 0.10);
    let bordbar = wsgg::select("bordbar2014", &mix).unwrap();
    let tables = [
        table("flow/hitemp_fsck.json"),
        table("flow/hitemp_slw.json"),
        table("radiation/hitemp_fsck_groups.json"),
    ];
    let on = |t| GasModel::Table {
        table: t,
        dilute: true,
    };
    for (name, model, band) in [
        ("WSGG", GasModel::Wsgg(&bordbar), [0.13, 0.13, 0.05, 0.11]),
        ("FSCK", on(&tables[0]), [0.02, 0.05, 0.20, 0.03]),
        ("SLW", on(&tables[1]), [0.02, 0.05, 0.20, 0.03]),
        ("FSCK 4 groups", on(&tables[2]), [0.02, 0.02, 0.20, 0.03]),
    ] {
        eprintln!("{name}");
        let c = paper(temp, mix, model);
        for (i, (side, p, reference)) in [
            (Some(3), [0.2377, 0.5], 21630.0),
            (Some(1), [1.0, 0.25], 12668.0),
            (None, [0.1066, 0.25], -796_000.0),
            (None, [0.5, 0.25], -226_000.0),
        ]
        .into_iter()
        .enumerate()
        {
            let d = deviation(&c, side, p, reference);
            assert!(d.abs() < band[i], "{name} {i}: {d}");
        }
    }
}

/// Inputs that do not fit end in errors, never in panics.
#[test]
fn broken_inputs_end_in_errors() {
    let m = [mixture(0.1, 0.1)];
    let grey = |k| GasModel::Grey(k);
    assert!(grey_gases(grey(f64::NAN), &[1000.0], &m, &[], &[]).is_err());
    assert!(grey_gases(grey(-1.0), &[1000.0], &m, &[], &[]).is_err());
    assert!(grey_gases(grey(1.0), &[1000.0, 900.0], &m, &[], &[]).is_err());
    assert!(grey_gases(grey(1.0), &[1000.0], &m, &[300.0], &[]).is_err());
    assert!(grey_gases(grey(1.0), &[1000.0], &m, &[300.0], &[7]).is_err());
}
