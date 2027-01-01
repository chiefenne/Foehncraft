use super::*;
use crate::case::Case;

fn case(sph: &str, nozzle: &str) -> Result<Case, Error> {
    let text = format!(
        "case_format = \"sph-0.2\"\n[sph]\nspacing = 0.001\n{sph}\n[fluid]\ndensity = 1000.0\nviscosity = 1.0\n[fluids.oil]\ndensity = 900.0\nviscosity = 1.0\n[time]\nend = 1.0\n[[nozzle]]\nname = \"n\"\n{nozzle}\n"
    );
    Case::from_toml(&text, Path::new("."))
}

const FLAT: &str =
    "dimension = 2\ndomain = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]]\ngravity = [0.0, -9.81, 0.0]";
const SPACE: &str =
    "dimension = 3\ndomain = [[0.0, 0.0, 0.0], [0.1, 0.1, 0.1]]\ngravity = [0.0, 0.0, -9.81]";

fn nozzles(sph: &str, nozzle: &str) -> Nozzles {
    Nozzles::new(&case(sph, nozzle).unwrap()).unwrap()
}

/// The flow between its points, with a step, and its exact integral.
#[test]
fn a_flow_and_its_integral() {
    let f = Flow::Table(vec![
        [1.0, 0.0],
        [2.0, 4.0],
        [3.0, 4.0],
        [3.0, 1.0],
        [5.0, 0.0],
    ]);
    let r = Rate::new("n", &f).unwrap();
    for (t, q, s) in [
        (0.0, 0.0, 0.0),
        (1.5, 2.0, 0.5),
        (2.5, 4.0, 4.0),
        (3.0, 1.0, 6.0),
        (4.0, 0.5, 6.75),
        (9.0, 0.0, 7.0),
    ] {
        assert!((r.at(t) - q).abs() < 1e-14, "{t}: {}", r.at(t));
        assert!((r.sum(t) - s).abs() < 1e-14, "{t}: {}", r.sum(t));
    }
    // (a table that starts before the run counts from t = 0)
    let r = Rate::new("n", &Flow::Table(vec![[-1.0, 2.0], [1.0, 2.0]])).unwrap();
    assert_eq!((r.sum(0.0), r.sum(3.0)), (0.0, 6.0));
    for f in [vec![], vec![[0.0, -1.0]], vec![[1.0, 1.0], [0.0, 1.0]]] {
        assert!(Rate::new("n", &Flow::Table(f)).is_err());
    }
}

/// The sites have the area of the opening and its centre, lie a particle
/// apart, and every opening of an array has the same ones.
#[test]
fn the_sites_fill_the_openings() {
    let area = std::f64::consts::PI * 25.0;
    for (sph, shape, openings, each) in [
        (SPACE, "diameter = 0.01", 1, area),
        (SPACE, "diameter = 0.0008", 1, 1.0),
        (
            SPACE,
            "shape = \"slot\"\nlength = 0.02\nwidth = 0.004",
            1,
            80.0,
        ),
        (
            SPACE,
            "diameter = 0.01\narray = { kind = \"ring\", count = 5, radius = 0.02 }",
            5,
            area,
        ),
        (
            SPACE,
            "diameter = 0.01\narray = { kind = \"grid\", count = [3, 2], pitch = [0.02, 0.015] }",
            6,
            area,
        ),
        (
            FLAT,
            "diameter = 0.01\narray = { kind = \"row\", count = 3, pitch = 0.02 }",
            3,
            10.0,
        ),
        (FLAT, "shape = \"slot\"\nwidth = 0.004", 1, 4.0),
    ] {
        let n = nozzles(
            sph,
            &format!("position = [0.05, 0.05, 0.0]\nflow = 1.0\n{shape}"),
        );
        let p = &n.plugs[0];
        assert_eq!(p.openings, openings);
        assert_eq!(p.sites.len() % openings, 0);
        let one = p.sites.len() / openings;
        assert_eq!(one as f64, each.round(), "{shape}");
        for d in 0..3 {
            let mean = p.sites.iter().map(|s| s[d]).sum::<f64>() / p.sites.len() as f64;
            assert!(mean.abs() < 2e-4, "{shape}: {mean}");
        }
        let mut least = f64::INFINITY;
        for (i, a) in p.sites.iter().enumerate() {
            for b in &p.sites[..i] {
                let d = [0, 1, 2].map(|d| a[d] - b[d]);
                least = least.min(dot(d, d).sqrt());
            }
        }
        assert!(least > 0.0007, "{shape}: {least}");
    }
}

/// The plug goes as far as the liquid needs, along the path, and the layers
/// join behind each other without a gap.
#[test]
fn a_plug_goes_with_its_flow_and_path() {
    let mut n = nozzles(
        SPACE,
        "diameter = 0.01\nfluid = \"oil\"\nflow = [[0.0, 0.0], [1.0, 0.1]]\npath = [[0.0, 0.02, 0.05, 0.06], [1.0, 0.07, 0.05, 0.06]]",
    );
    let m = 900.0 * 1e-9;
    assert!((n.plugs[0].mass - m).abs() < 1e-20 && n.plugs[0].fluid == 1);
    let first = n.fresh(0.0);
    let sites = n.plugs[0].sites.len();
    let layers = first.len() / sites;
    assert!(layers as f64 * 1e-3 > n.plugs[0].depth - 1e-3);
    let top = first.iter().map(|p| p.x[2]).fold(0.0, f64::max);
    let low = first.iter().map(|p| p.x[2]).fold(1.0, f64::min);
    assert!((low - 0.0605).abs() < 1e-12 && (top - low - (layers - 1) as f64 * 1e-3).abs() < 1e-12);
    // the first particle, led step by step, and the layers that join late
    let (mut x, dt) = (first[0].x, 1.0 / 640.0);
    let mut all = first;
    for k in 0..640 {
        let t = f64::from(k) * dt;
        let (leads, _) = n.leads(t, dt);
        for d in 0..3 {
            x[d] += dt * leads.velocity[0][d];
        }
        all.iter_mut().for_each(|p| {
            for d in 0..3 {
                p.x[d] += dt * leads.velocity[0][d];
            }
        });
        if k % 7 == 0 || n.due(t + dt) {
            all.extend(n.fresh(t + dt));
        }
    }
    let gone = 0.05 / (m / 1e-3 * sites as f64);
    assert!(
        (x[2] - (0.0605 - gone)).abs() < 1e-12 && x[0] > 0.069,
        "{x:?}"
    );
    let mut z: Vec<f64> = all.iter().step_by(sites).map(|p| p.x[2]).collect();
    z.sort_by(f64::total_cmp);
    assert!(z.windows(2).all(|w| (w[1] - w[0] - 1e-3).abs() < 1e-12));
    // what came out is the integral of the flow but for a layer
    let p = n.poured(1.0);
    assert!((p.asked - 0.05).abs() < 1e-15);
    assert!((p.asked - p.poured).abs() <= m * sites as f64, "{p:?}");
    let out = all.iter().filter(|p| p.x[2] < 0.06).count() as f64 * m;
    assert!((out - p.poured).abs() < 1e-12, "{out} {p:?}");
}

/// Nozzles that cannot pour are refused with their name.
#[test]
fn wrong_nozzles_are_refused() {
    for (sph, nozzle, what) in [
        (SPACE, "flow = 1.0\nposition = [0.0, 0.0, 0.0]", "diameter"),
        (
            SPACE,
            "flow = -1.0\nposition = [0.0, 0.0, 0.0]\ndiameter = 0.01",
            "negative",
        ),
        (SPACE, "flow = 1.0\ndiameter = 0.01", "`position` or `path`"),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\nposition = [0.0, 0.0, 0.0]\npath = \"no.csv\"",
            "`position` or `path`",
        ),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\npath = \"no.csv\"",
            "no.csv",
        ),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\npath = [[1.0, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0]]",
            "rise",
        ),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\nwidth = 0.01\nposition = [0.0, 0.0, 0.0]",
            "round",
        ),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\nposition = [0.0, 0.0, 0.0]\nalong = [0.0, 0.0, 1.0]",
            "along",
        ),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\nposition = [0.0, 0.0, 0.0]\ndirection = [0.0, 0.0, 0.0]",
            "length",
        ),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\nposition = [0.0, 0.0, 0.0]\nfluid = \"gold\"",
            "gold",
        ),
        (
            SPACE,
            "flow = 1.0\ndiameter = 0.01\nposition = [0.0, 0.0, 0.0]\narray = { kind = \"row\", count = 2, pitch = 0.005 }",
            "overlap",
        ),
        (
            FLAT,
            "flow = 1.0\ndiameter = 0.01\nposition = [0.0, 0.0, 0.0]\narray = { kind = \"ring\", count = 2, radius = 0.05 }",
            "3D",
        ),
        (
            FLAT,
            "flow = 1.0\ndiameter = 0.01\nposition = [0.0, 0.0, 0.0]\nspeed = 1.0",
            "speed",
        ),
    ] {
        let e = case(sph, nozzle).unwrap_err();
        assert_eq!(e.code, codes::CASE);
        assert!(e.message.contains(what), "{what}: {}", e.message);
    }
}
