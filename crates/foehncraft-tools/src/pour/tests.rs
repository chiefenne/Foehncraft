//! One pour file, two cases, one way to measure.

use super::*;
use foehncraft_flow::engine::BuildInfo;
use serde_json::json;

const HEAD: &str = "pour_format = \"pour-0.1\"\n[pour]\nresolution = 0.002\n\
    region = [[-0.05, -0.04, -0.01], [0.05, 0.04, 0.05]]\nend = 1.0\n\
    [materials.syrup]\ndensity = 1400.0\nviscosity = 5.0\n\
    [target]\nshape = \"box\"\nlower = [-0.05, -0.04, -0.01]\nupper = [0.05, 0.04, 0.0]\n";
const ROUND: &str = "[[nozzle]]\nname = \"a\"\ndiameter = 0.01\nposition = [0.0, 0.0, 0.03]\n";

fn plan(text: &str) -> Result<Plan> {
    Plan::from_toml(text, "p".into(), PathBuf::new())
}

fn table(p: &Plan, s: Solver) -> toml::Table {
    toml::from_str(&p.case(s).unwrap()).unwrap()
}

/// The particle case and the flow case are cases that their solvers read,
/// with the same nozzles, and the mesh of cubes holds the tubes.
#[test]
fn both_cases_are_read_by_their_solvers() {
    let array =
        "position = [0.0021, 0.0, 0.03]\narray = { kind = \"row\", count = 2, pitch = 0.03 }\n";
    let moves = "path = [[0.0, -0.02, 0.0, 0.03], [1.0, 0.02, 0.0, 0.03]]\n";
    let tilted = "position = [0.0, 0.0, 0.03]\ndirection = [1.0, 0.0, -1.0]\n";
    for (shape, at, h) in [
        ("diameter = 0.01\n", array, 0.002),
        ("diameter = 0.013\n", moves, 0.003),
        (
            "shape = \"slot\"\nlength = 0.021\nwidth = 0.008\nalong = [1.0, 1.0, 0.0]\n",
            array,
            0.002,
        ),
        ("diameter = 0.01\n", tilted, 0.002),
    ] {
        let text = format!("{HEAD}[[nozzle]]\nname = \"a\"\n{shape}{at}flow = [[0.0, 0.0], [0.1, 0.05], [0.5, 0.05], [0.5, 0.0]]\n")
            .replace("resolution = 0.002", &format!("resolution = {h}"));
        let p = plan(&text).unwrap();
        let openings = if at == array { 2.0 } else { 1.0 };
        assert!((p.asked(1.0) - openings * 0.0225).abs() < 1e-12);
        let sph = p.case(Solver::Particles).unwrap();
        foehncraft_sph::case::Case::from_toml(&sph, Path::new("")).unwrap();
        let vof = p.case(Solver::Vof).unwrap();
        let c = foehncraft_flow::case::FlowCase::from_toml(&vof, Path::new("")).unwrap();
        c.validate().unwrap();
        let (a, b) = (table(&p, Solver::Particles), table(&p, Solver::Vof));
        assert_eq!(a["nozzle"], b["vof"]["nozzle"]);
        let g = &b["mesh"]["generate"];
        for d in 0..3 {
            let (lo, hi) = (
                g["lower"][d].as_float().unwrap(),
                g["upper"][d].as_float().unwrap(),
            );
            let n = g["cells"][d].as_integer().unwrap() as f64;
            assert!(((hi - lo) / n / h - 1.0).abs() < 1e-9, "{d}: {lo} {hi} {n}");
        }
        assert_eq!(g["lower"][2].as_float(), Some(0.0));
        assert!(g["upper"][2].as_float().unwrap() > 0.03 + 5.0 * h);
    }
}

/// A flow law is written once and is the same in both cases; a viscosity is
/// the power law of index 1 of the volume of fluid.
#[test]
fn a_flow_law_goes_to_both_solvers() {
    let law = "rheology = { model = \"herschel_bulkley\", yield_stress = 11.0, consistency = 2.9, index = 0.45 }";
    let text = format!("{HEAD}{ROUND}flow = 0.01\n");
    let paste = text.replace("viscosity = 5.0", law);
    let p = plan(&paste).unwrap();
    let (a, b) = (table(&p, Solver::Particles), table(&p, Solver::Vof));
    assert_eq!(a["fluid"]["rheology"], b["vof"]["phase"][0]["rheology"]);
    assert_eq!(a["sph"]["viscous"].as_str(), Some("implicit"));
    assert!(a["fluid"].get("viscosity").is_none());
    foehncraft_sph::case::Case::from_toml(&p.case(Solver::Particles).unwrap(), Path::new(""))
        .unwrap();
    let c = p.case(Solver::Vof).unwrap();
    let c = foehncraft_flow::case::FlowCase::from_toml(&c, Path::new("")).unwrap();
    c.validate().unwrap();
    let thick = &table(&plan(&text).unwrap(), Solver::Vof)["vof"]["phase"][0]["rheology"];
    assert_eq!(thick["consistency"].as_float(), Some(5.0));
    // both, none, and a law without its constants
    for no in [
        format!("viscosity = 5.0\n{law}"),
        String::new(),
        "rheology = { model = \"herschel_bulkley\" }".into(),
    ] {
        assert!(plan(&text.replace("viscosity = 5.0", &no)).is_err(), "{no}");
    }
}

/// What a solver cannot take is refused with the name of the nozzle.
#[test]
fn what_a_solver_cannot_take_is_refused() {
    let of = |tail: &str, s: Solver| {
        let e = plan(&format!("{HEAD}{tail}")).and_then(|p| p.case(s));
        e.map_err(|e| e.to_string())
    };
    let moves = "[[nozzle]]\nname = \"arm\"\ndiameter = 0.01\nflow = 0.01\npath = [[0.0, 0.0, 0.0, 0.03], [1.0, 0.02, 0.0, 0.03]]\n";
    assert!(of(moves, Solver::Particles).is_ok());
    assert!(of(moves, Solver::Vof).is_ok());
    let two = HEAD.replace(
        "[materials.syrup]",
        "[materials.honey]\ndensity = 1400.0\nviscosity = 9.0\n[materials.syrup]",
    );
    let both = format!(
        "{two}{ROUND}flow = 0.01\nfluid = \"honey\"\n{}flow = 0.01\nfluid = \"syrup\"\n",
        ROUND
            .replace("\"a\"", "\"b\"")
            .replace("[0.0, 0.0", "[0.02, 0.0")
    );
    let both = plan(&both).unwrap();
    assert!(both.case(Solver::Particles).is_ok());
    assert!((both.case(Solver::Vof).unwrap_err().to_string()).contains("several materials"));
    let no = format!("{ROUND}flow = 0.01\nfluid = \"honey\"\n");
    assert!(
        of(&no, Solver::Vof)
            .unwrap_err()
            .contains("no material `honey`")
    );
    assert!(of("", Solver::Vof).unwrap_err().contains("nozzle"));
    let up = HEAD.replace("end = 1.0", "end = 1.0\ngravity = [1.0, 0.0, -9.0]");
    assert!(plan(&format!("{up}{ROUND}flow = 0.01\n")).is_err());
}

/// The surface that is poured on lets the air out from under the liquid,
/// under the weight of some cells of it.
#[test]
fn the_target_vents() {
    let of = |text: &str| {
        let t = table(&plan(text).unwrap(), Solver::Vof);
        let v = t["vof"]["venting"].clone();
        let scale = v["pressure_scale"].as_float().unwrap();
        // (the pressure of the same step: a lagged one lets the load swing)
        assert_eq!(v["open"].as_bool(), Some(true));
        // (a short time step must not make the vent a jet)
        assert!(v["time"].as_float().unwrap() > 0.0);
        (v["walls"][0].as_str().unwrap().to_string(), scale)
    };
    let text = format!("{HEAD}{ROUND}flow = 0.01\n");
    let (wall, scale) = of(&text);
    assert_eq!(wall, "zmin");
    let (_, half) = of(&text.replace("resolution = 0.002", "resolution = 0.001"));
    assert!((scale / half - 2.0).abs() < 1e-9 && scale > 1.0);
}

/// The keys of `[native]` lie over those of the case.
#[test]
fn native_keys_win() {
    let p = plan(&format!(
        "{HEAD}{ROUND}flow = 0.01\n[native.particles.sph]\nwalls = \"slip\"\n[native.vof.time]\nmax_cfl = 0.2\n"
    ))
    .unwrap();
    let (a, b) = (table(&p, Solver::Particles), table(&p, Solver::Vof));
    assert_eq!(a["sph"]["walls"].as_str(), Some("slip"));
    assert_eq!(a["sph"]["spacing"].as_float(), Some(0.002));
    assert_eq!(b["time"]["max_cfl"].as_float(), Some(0.2));
    assert_eq!(b["time"]["end_time"].as_float(), Some(1.0));
}

/// A disc of liquid of a known radius and height on the plate, as particles
/// and as cells half the size, beside a falling drop and a stream below the
/// nozzle: the same area, height and volume from both.
#[test]
fn a_disc_is_measured_alike_from_particles_and_cells() {
    let p = plan(&format!("{HEAD}{ROUND}flow = 0.01\n")).unwrap();
    let (r, h) = (0.025_f64, 0.008);
    let disc = |side: f64, off: f64| {
        let mut out = Vec::new();
        let k = (0.05 / side) as i32;
        for i in -k..k {
            for j in -k..k {
                for l in 0..(h / side).round() as i32 {
                    let x = [
                        (f64::from(i) + off) * side,
                        (f64::from(j) + off) * side,
                        (f64::from(l) + 0.5) * side,
                    ];
                    if x[0].hypot(x[1]) < r {
                        out.push(Piece {
                            x,
                            volume: side.powi(3),
                            side,
                        });
                    }
                }
            }
        }
        out
    };
    for (side, off) in [(0.002, 0.5), (0.001, 0.5), (0.002, 0.1)] {
        let mut v = disc(side, off);
        let still: f64 = v.iter().map(|p| p.volume).sum();
        // a drop in the air beside the disc, a stream under the nozzle
        v.push(Piece {
            x: [0.04, 0.0, 0.03],
            volume: side.powi(3),
            side,
        });
        for k in 4..14 {
            v.push(Piece {
                x: [0.0, 0.0, 0.002 * f64::from(k) + 0.001],
                volume: 8e-9,
                side: 0.002,
            });
        }
        let m = measure(&p, 0.5, &v);
        let all = still + side.powi(3) + 8e-8;
        assert!((m.volume / all - 1.0).abs() < 1e-12);
        // (a column at the edge counts from half a column of liquid on)
        assert!((m.radius - r).abs() < 0.001, "{side} {off}: {m:?}");
        assert!((m.height / h - 1.0).abs() < 0.01, "{side} {off}: {m:?}");
        // (the columns at the edge are not full)
        let mean = m.mean_height / h;
        assert!(mean > 0.93 && mean < 1.0 + 1e-9, "{side} {off}: {m:?}");
        assert!((m.upper[0] - r).abs() < 0.0021 && (m.lower[1] + r).abs() < 0.0021);
        assert!((m.asked - 0.005).abs() < 1e-15);
    }
}

/// A short pour in two dimensions with both solvers: what is poured is the
/// integral of the flow, and both lie on the plate alike. The nozzle is eight
/// particles or cells wide (with five the radii were 20 % apart), and the run
/// ends when the thread on the nozzle is thin: until then it bears a part of
/// the liquid on the mesh.
#[cfg(feature = "hdf5")]
#[test]
fn a_pour_runs_with_both_solvers() {
    let dir = std::env::temp_dir().join(format!("foehn-pour-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("sheet.toml");
    std::fs::write(
        &file,
        "pour_format = \"pour-0.1\"\n[pour]\ndimension = 2\nresolution = 0.00125\n\
         region = [[-0.06, -0.01, 0.0], [0.06, 0.04, 0.0]]\nend = 0.8\nreport_every = 0.2\n\
         solvers = [\"particles\", \"vof\"]\n\
         [materials.syrup]\ndensity = 1400.0\nviscosity = 5.0\n\
         [[nozzle]]\nname = \"gap\"\ndiameter = 0.01\nposition = [0.0, 0.03, 0.0]\n\
         flow = [[0.0, 0.0], [0.05, 2.0], [0.35, 2.0], [0.4, 0.0]]\n\
         [target]\nshape = \"box\"\nlower = [-0.06, -0.01, -1.0]\nupper = [0.06, 0.0, 1.0]\n",
    )
    .unwrap();
    let mut ctx = Ctx::new(BuildInfo::default());
    let r = crate::call(
        "pour.run",
        json!({"pour": file, "out": dir.join("out")}),
        &mut ctx,
    );
    assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
    let mut ends = Vec::new();
    for run in r.result["runs"].as_array().unwrap() {
        let last = run["rows"].as_array().unwrap().last().unwrap().clone();
        let get = |k: &str| last[k].as_f64().unwrap();
        assert!((get("asked") - 0.7).abs() < 1e-12);
        assert!((get("poured") / 0.7 - 1.0).abs() < 0.02, "{last}");
        assert!(get("left").abs() < 0.01 * 0.7, "{last}");
        let weight = get("volume") * 1400.0 * 9.81;
        assert!((get("load") / weight - 1.0).abs() < 0.05, "{last} {weight}");
        ends.push((get("radius"), get("height")));
    }
    assert_eq!(ends.len(), 2);
    assert!((ends[0].0 / ends[1].0 - 1.0).abs() < 0.15, "{ends:?}");
    assert!((ends[0].1 / ends[1].1 - 1.0).abs() < 0.2, "{ends:?}");
    for f in ["pour.json", "pour.csv", "particles/sph.csv", "vof/vof.csv"] {
        assert!(dir.join("out").join(f).is_file(), "{f}");
    }
    let again = crate::call(
        "pour.report",
        json!({"pour": file, "out": dir.join("out")}),
        &mut ctx,
    );
    assert_eq!(again.result["runs"], r.result["runs"]);
    let _ = std::fs::remove_dir_all(&dir);
}
