//! Large deflection, buckling and the stiffness by fibre direction (step
//! 41, stage R4).
//!
//! - A bar stretched far follows the material of St. Venant and Kirchhoff
//!   exactly.
//! - A cantilever bent far by a load at its tip against the elastica
//!   (Bisshopp & Drucker, Quarterly of Applied Mathematics 3 (1945) 272),
//!   integrated here.
//! - Euler's column, and a bar held at both ends that is heated.
//! - A column loaded past its buckling load against the elastica.
//! - A block with fibres expands and stretches by its direction.
//!
//! The bands were set before the first run: 1 % for the beams of solid
//! elements against beam theory (20 elements along, one across), 2 % past
//! the buckling load.

use std::f64::consts::PI;

use foehncraft_structure::case::{self, Case};
use foehncraft_structure::codes;
use foehncraft_structure::fibre::{Closure, Composite, averaged};

fn block(material: &str, size: [f64; 3], divisions: [usize; 3], extra: &str) -> Case {
    let text = format!(
        r#"
{material}
[[solids]]
name = "b"
material = "m"
block = {{ origin = [0.0, 0.0, 0.0], size = {size:?}, divisions = {divisions:?}, element = "hex20" }}
{extra}
"#
    );
    Case::from_toml(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

fn material(young: f64, poisson: f64) -> String {
    format!(
        "[materials.m]\nyoung = {young:e}\npoisson = {poisson}\ndensity = 1000.0\nexpansion = 1e-5\n"
    )
}

const SYMMETRY: &str = r#"
[[supports]]
part = "b"
surface = "xmin"
fix = ["ux"]
[[supports]]
part = "b"
surface = "ymin"
fix = ["uy"]
[[supports]]
part = "b"
surface = "zmin"
fix = ["uz"]
"#;

const CLAMPED: &str = r#"
[[supports]]
part = "b"
surface = "xmin"
fix = ["ux", "uy", "uz"]
"#;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The slope θ(s) of a beam of length 1 with θ(0) = 0 and θ'(1) = 0 that
/// obeys θ'' = −a·load(θ): the start curvature by bisection between `lo`
/// and `hi`, classical Runge-Kutta. Returns ∫ sin θ ds and ∫ cos θ ds.
fn elastica(a: f64, load: fn(f64) -> f64, lo: f64, hi: f64) -> (f64, f64) {
    let n = 2000;
    let h = 1.0 / n as f64;
    let shoot = |k0: f64| {
        let (mut th, mut k, mut sx, mut sy) = (0.0f64, k0, 0.0f64, 0.0f64);
        for _ in 0..n {
            let f = |th: f64, k: f64| (k, -a * load(th));
            let (a1, b1) = f(th, k);
            let (a2, b2) = f(th + 0.5 * h * a1, k + 0.5 * h * b1);
            let (a3, b3) = f(th + 0.5 * h * a2, k + 0.5 * h * b2);
            let (a4, b4) = f(th + h * a3, k + h * b3);
            // Simpson for the two integrals with the midpoint slope
            let mid = th + 0.5 * h * a1 + 0.125 * h * h * b1;
            let new = th + h * (a1 + 2.0 * a2 + 2.0 * a3 + a4) / 6.0;
            sy += h * (th.sin() + 4.0 * mid.sin() + new.sin()) / 6.0;
            sx += h * (th.cos() + 4.0 * mid.cos() + new.cos()) / 6.0;
            k += h * (b1 + 2.0 * b2 + 2.0 * b3 + b4) / 6.0;
            th = new;
        }
        (k, sy, sx)
    };
    let (mut lo, mut hi) = (lo, hi);
    let flo = shoot(lo).0;
    assert!(flo * shoot(hi).0 < 0.0, "no root between the bounds");
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if shoot(mid).0 * flo > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (_, sy, sx) = shoot(0.5 * (lo + hi));
    (sy, sx)
}

#[test]
fn a_bar_stretched_far_follows_st_venant_and_kirchhoff() {
    // uniaxial: S11 = E E11, E11 = (λ² − 1)/2, lateral E22 = −ν E11; the
    // force per area of the bar at rest is λ S11
    let (young, nu, lambda) = (1.0e6, 0.3, 1.3f64);
    let e11 = 0.5 * (lambda * lambda - 1.0);
    let q = lambda * young * e11;
    let lateral = (1.0 - 2.0 * nu * e11).sqrt();
    let extra = format!(
        "[analysis]\nlarge_deflection = true\nload_steps = 5\n{SYMMETRY}[[pressures]]\npart = \"b\"\nsurface = \"xmax\"\nforce_per_area = [{q}, 0.0, 0.0]\n[points]\ntip = [1.0, 0.1, 0.1]\n"
    );
    let c = block(&material(young, nu), [1.0, 0.1, 0.1], [2, 1, 1], &extra);
    let out = case::run(&c).unwrap();
    let j = out.to_json("bar");
    let d = &j["large_deflection"]["points"]["tip"]["displacement"];
    let (ux, uy, uz) = (
        d[0].as_f64().unwrap(),
        d[1].as_f64().unwrap(),
        d[2].as_f64().unwrap(),
    );
    assert!(rel(ux, lambda - 1.0) < 1e-9, "{ux}");
    assert!(rel(uy, 0.1 * (lateral - 1.0)) < 1e-9, "{uy}");
    assert!(rel(uz, 0.1 * (lateral - 1.0)) < 1e-9, "{uz}");
    // the small-deflection answer is far off: q/E
    assert!(q / young > 1.4 * (lambda - 1.0));
    let steps = j["large_deflection"]["steps"].as_array().unwrap();
    assert_eq!(steps.len(), 5);
    // the reaction balances the load
    let r = j["large_deflection"]["reaction_force"][0].as_f64().unwrap();
    assert!(rel(-r, q * 0.01) < 1e-9, "{r}");
}

fn cantilever(load: f64, analysis: &str) -> Case {
    // 1 m long, 50 mm square, E = 1e9, ν = 0: EI = 520.83 N m²
    let extra = format!(
        "[analysis]\n{analysis}\n{CLAMPED}[[pressures]]\npart = \"b\"\nsurface = \"xmax\"\nforce_per_area = [0.0, 0.0, {}]\n[points]\ntip = [1.0, 0.025, 0.0]\ntop = [1.0, 0.025, 0.05]\n",
        load / 0.0025
    );
    block(&material(1.0e9, 0.0), [1.0, 0.05, 0.05], [20, 1, 1], &extra)
}

const EI: f64 = 1.0e9 * 0.05 * 0.05 * 0.05 * 0.05 / 12.0;

#[test]
fn a_cantilever_bent_far_follows_the_elastica() {
    // P L²/EI = 3: the tip comes up by more than half the length
    let a = 3.0;
    let (w, x) = elastica(a, f64::cos, 0.0, 10.0);
    assert!(w > 0.55 && w < 0.65, "{w}");
    let c = cantilever(a * EI, "large_deflection = true\nload_steps = 10");
    let out = case::run(&c).unwrap();
    let j = out.to_json("cantilever");
    // the axis of the beam: the mean of the two edges of its end face
    // (the end turns by nearly a radian)
    let at = |n: &str, d: usize| {
        j["large_deflection"]["points"][n]["displacement"][d]
            .as_f64()
            .unwrap()
    };
    let (ux, uz) = (
        0.5 * (at("tip", 0) + at("top", 0)),
        0.5 * (at("tip", 2) + at("top", 2)),
    );
    assert!(rel(uz, w) < 0.01, "tip {uz}, elastica {w}");
    assert!(
        rel(-ux, 1.0 - x) < 0.01,
        "shortening {ux}, elastica {}",
        1.0 - x
    );
    // the linear answer P L³/(3 EI) = 1 would be far off
    assert!((1.0 - uz) > 0.3);
    for s in j["large_deflection"]["steps"].as_array().unwrap() {
        assert_eq!(s["negative_pivots"], 0);
    }
}

#[test]
fn a_small_load_gives_the_small_deflection_answer() {
    let c = cantilever(
        1e-4 * EI,
        "static = true\nlarge_deflection = true\nload_steps = 1",
    );
    let out = case::run(&c).unwrap();
    let j = out.to_json("small");
    let a = j["static"]["points"]["tip"]["displacement"][2]
        .as_f64()
        .unwrap();
    let b = j["large_deflection"]["points"]["tip"]["displacement"][2]
        .as_f64()
        .unwrap();
    assert!(rel(b, a) < 1e-6, "{a} {b}");
}

fn column(push: f64, analysis: &str) -> Case {
    // 1 m long, 50 mm by 80 mm, held at x = 0, pushed by `push` N
    let extra = format!(
        "[analysis]\n{analysis}\n{CLAMPED}[[pressures]]\npart = \"b\"\nsurface = \"xmax\"\nvalue = {}\n[points]\ntip = [1.0, 0.025, 0.0]\n",
        push / 0.004
    );
    block(&material(1.0e9, 0.0), [1.0, 0.05, 0.08], [10, 1, 1], &extra)
}

const EI_WEAK: f64 = 1.0e9 * 0.08 * 0.05 * 0.05 * 0.05 / 12.0;
const EI_STRONG: f64 = 1.0e9 * 0.05 * 0.08 * 0.08 * 0.08 / 12.0;

#[test]
fn a_column_buckles_at_eulers_load() {
    let out = case::run(&column(1.0, "buckling = 2")).unwrap();
    let b = out.buckling.as_ref().unwrap();
    assert!(b.converged);
    let euler = |ei: f64| PI * PI * ei / 4.0;
    assert!(
        rel(b.modes[0].factor, euler(EI_WEAK)) < 0.01,
        "{}",
        b.modes[0].factor
    );
    assert!(
        rel(b.modes[1].factor, euler(EI_STRONG)) < 0.01,
        "{}",
        b.modes[1].factor
    );
    // the first shape goes along y (the thin way), the second along z
    let j = out.to_json("column");
    assert_eq!(j["buckling"]["factors"].as_array().unwrap().len(), 2);
    let m = &out.built.model;
    let tip = out.built.points["tip"];
    assert!(b.modes[0].shape[6 * tip + 1].abs() > 0.99);
    assert!(b.modes[1].shape[6 * tip + 2].abs() > 0.99);
    assert_eq!(m.nodes.len() * 6, b.modes[0].shape.len());
    // a pull does not buckle it
    let e = case::run(&column(-1.0, "buckling = 1")).unwrap_err();
    assert_eq!(e.code, codes::BUCKLING, "{e}");
}

#[test]
fn a_held_bar_buckles_when_it_is_heated() {
    // both ends held: σ = −E α ΔT, Euler's load P_E = 4 π² EI/L², so
    // α ΔT = 4 π² I/(A L²). The bar is stocky between its points of
    // inflection (L/2 = 10 h), so the shear takes 2 % off: P = P_E/(1 +
    // P_E/(κ G A)), κ = 5/6 (Engesser; Timoshenko & Gere, Theory of
    // Elastic Stability, 2nd ed. (1961), section 2.17)
    let extra = "[analysis]\nbuckling = 1\n[[supports]]\npart = \"b\"\nsurface = \"xmin\"\nfix = [\"ux\", \"uy\", \"uz\"]\n[[supports]]\npart = \"b\"\nsurface = \"xmax\"\nfix = [\"ux\", \"uy\", \"uz\"]\n[[temperatures]]\npart = \"b\"\nchange = 1.0\n";
    let c = block(&material(1.0e9, 0.0), [1.0, 0.05, 0.08], [16, 1, 1], extra);
    let out = case::run(&c).unwrap();
    let b = out.buckling.unwrap();
    let euler = 4.0 * PI * PI * (0.05 * 0.05 / 12.0);
    // P_E/(κ G A) with G = E/2 (ν = 0)
    let exact = euler / (1.0 + euler * 2.0 / (5.0 / 6.0)) / 1e-5;
    assert!(
        rel(b.modes[0].factor, exact) < 0.01,
        "{} {exact}",
        b.modes[0].factor
    );
    // cooling pulls: no buckling
    let c = block(
        &material(1.0e9, 0.0),
        [1.0, 0.05, 0.08],
        [16, 1, 1],
        &extra.replace("change = 1.0", "change = -1.0"),
    );
    assert_eq!(case::run(&c).unwrap_err().code, codes::BUCKLING);
}

#[test]
fn a_column_past_its_load_bends_like_the_elastica() {
    let euler = PI * PI * EI_WEAK / 4.0;
    let push = 1.2 * euler;
    // straight and perfect: it stays straight
    let straight = case::run(&column(push, "large_deflection = true\nload_steps = 6")).unwrap();
    let tip = straight.built.points["tip"];
    let l = straight.large.as_ref().unwrap();
    assert!(l.u[6 * tip + 1].abs() < 1e-9 && l.u[6 * tip + 2].abs() < 1e-9);
    // past the load its tangent has a negative pivot: the path is not stable
    assert!(l.steps.last().unwrap().negative_pivots > 0);
    // with a small imperfection it bends out: θ'' = −(P/EI) sin θ
    let (w, _) = elastica(push / EI_WEAK, f64::sin, 1e-3, 3.0);
    assert!(w > 0.4 && w < 0.8, "{w}");
    let bent = case::run(&column(
        push,
        "large_deflection = true\nload_steps = 12\nimperfection = 1e-3",
    ))
    .unwrap();
    let l = bent.large.as_ref().unwrap();
    let v = l.u[6 * tip + 1].abs();
    assert!(rel(v, w) < 0.02, "tip {v}, elastica {w}");
    assert_eq!(l.steps.last().unwrap().negative_pivots, 0);
}

const FIBRES: &str = "[materials.m]\nyoung = 3.0e9\npoisson = 0.38\ndensity = 1300.0\nexpansion = 8e-5\n[materials.m.fibres]\nyoung = 72e9\npoisson = 0.22\nexpansion = 5e-6\nvolume_fraction = 0.2\naspect_ratio = 25.0\n";

fn glass() -> Composite {
    Composite {
        matrix_young: 3.0e9,
        matrix_poisson: 0.38,
        matrix_expansion: 8e-5,
        fibre_young: 72e9,
        fibre_poisson: 0.22,
        fibre_expansion: 5e-6,
        volume_fraction: 0.2,
        aspect_ratio: 25.0,
    }
}

#[test]
fn a_block_with_fibres_expands_and_stretches_by_their_direction() {
    let one = glass().aligned();
    // fibres along x: cooling by 100 K, free
    let text = |orientation: &str, load: &str| {
        format!(
            "[analysis]\nstatic = true\n{load}[points]\na = [0.1, 0.0, 0.0]\nb = [0.0, 0.1, 0.0]\nc = [0.1, 0.1, 0.0]\nd = [0.0, 0.0, 0.02]\n[[supports]]\nat = [0.0, 0.0, 0.0]\nfix = [\"ux\", \"uy\", \"uz\"]\n[[supports]]\nat = [0.1, 0.0, 0.0]\nfix = [\"uy\", \"uz\"]\n[[supports]]\nat = [0.0, 0.1, 0.0]\nfix = [\"uz\"]\n[[solids]]\nname = \"b\"\nmaterial = \"m\"\norientation = {orientation}\nblock = {{ origin = [0.0, 0.0, 0.0], size = [0.1, 0.1, 0.02], divisions = [2, 2, 1], element = \"hex20\" }}\n"
        )
    };
    let cool = "[[temperatures]]\npart = \"b\"\nchange = -100.0\n";
    let run = |orientation: &str, load: &str| {
        let c = Case::from_toml(&format!("{FIBRES}{}", text(orientation, load))).unwrap();
        let out = case::run(&c).unwrap();
        let j = out.to_json("fibres");
        let p = |n: &str| -> [f64; 3] {
            let d = &j["static"]["points"][n]["displacement"];
            [
                d[0].as_f64().unwrap(),
                d[1].as_f64().unwrap(),
                d[2].as_f64().unwrap(),
            ]
        };
        (p("a"), p("b"), p("c"), p("d"), j)
    };
    let (a, b, _, d, j) = run("[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]", cool);
    assert!(rel(a[0] / 0.1, -100.0 * one.alpha1) < 1e-8, "{}", a[0]);
    assert!(rel(b[1] / 0.1, -100.0 * one.alpha2) < 1e-8, "{}", b[1]);
    assert!(rel(d[2] / 0.02, -100.0 * one.alpha2) < 1e-8, "{}", d[2]);
    // free: no stress
    assert!(j["static"]["max_von_mises"]["value"].as_f64().unwrap() < 1e-3);
    // the report names the part with its moduli
    let f = &j["fibres"][0];
    assert_eq!(f["part"], "b");
    assert!(rel(f["young"][0].as_f64().unwrap(), one.e1) < 1e-9);
    assert!(rel(f["young"][1].as_f64().unwrap(), one.e2) < 1e-9);
    // fibres along the diagonal of x and y: the diagonal 0–c shrinks by
    // α₁, the other one (a–b) by α₂
    let (a, b, c, _, _) = run("[0.5, 0.5, 0.0, 0.5, 0.0, 0.0]", cool);
    let len = |u: [f64; 3], v: [f64; 3], x: [f64; 3]| {
        // the small strain along x: the relative displacement along it
        // over its length
        ((v[0] - u[0]) * x[0] + (v[1] - u[1]) * x[1]) / (x[0] * x[0] + x[1] * x[1])
    };
    let along = len([0.0; 3], c, [0.1, 0.1, 0.0]);
    let across = len(a, b, [-0.1, 0.1, 0.0]);
    assert!(rel(along, -100.0 * one.alpha1) < 1e-6, "{along}");
    assert!(rel(across, -100.0 * one.alpha2) < 1e-6, "{across}");
    // a pull along x on fibres along x: strain σ/E₁, and −ν₁₂ of it across
    let pull = "[[pressures]]\npart = \"b\"\nsurface = \"xmax\"\nvalue = -1e6\n[[pressures]]\npart = \"b\"\nsurface = \"xmin\"\nvalue = -1e6\n";
    let (a, b, _, _, _) = run("[1.0, 0.0, 0.0, 0.0, 0.0, 0.0]", pull);
    assert!(rel(a[0] / 0.1, 1e6 / one.e1) < 1e-8);
    assert!(rel(b[1] / 0.1, -one.nu12 * 1e6 / one.e1) < 1e-8);
    // fibres every way alike: the isotropic mean
    let (a, b, _, _, _) = run(
        "[0.3333333333333333, 0.3333333333333333, 0.3333333333333333, 0.0, 0.0, 0.0]",
        cool,
    );
    let (_, alpha) = averaged(
        &glass(),
        [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 0.0, 0.0, 0.0],
        Closure::Hybrid,
    )
    .unwrap();
    assert!(rel(a[0] / 0.1, -100.0 * alpha[0]) < 1e-8 && rel(b[1] / 0.1, -100.0 * alpha[0]) < 1e-8);
}

#[test]
fn what_does_not_fit_is_refused() {
    let iso = material(1.0e9, 0.3);
    let base = |m: &str, solid: &str, extra: &str| {
        format!(
            "{m}{extra}[[supports]]\npart = \"b\"\nsurface = \"xmin\"\nfix = [\"ux\", \"uy\", \"uz\"]\n[[solids]]\nname = \"b\"\nmaterial = \"m\"\n{solid}block = {{ origin = [0.0, 0.0, 0.0], size = [1.0, 0.1, 0.1], divisions = [2, 1, 1], element = \"hex20\" }}\n"
        )
    };
    let fails = |text: String, needle: &str| {
        let e = Case::from_toml(&text)
            .and_then(|c| case::run(&c))
            .expect_err(&text);
        assert_eq!(e.code, codes::CASE, "{e}");
        assert!(e.message.contains(needle), "{e}");
    };
    let stat = "[analysis]\nstatic = true\n";
    // an orientation without fibres, fibres without an orientation
    fails(
        base(&iso, "orientation = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]\n", stat),
        "has none",
    );
    fails(base(FIBRES, "", stat), "say where they point");
    // no orientation tensor
    fails(
        base(
            FIBRES,
            "orientation = [0.5, 0.2, 0.2, 0.0, 0.0, 0.0]\n",
            stat,
        ),
        "trace",
    );
    // fibres that are no material
    fails(
        base(
            &FIBRES.replace("volume_fraction = 0.2", "volume_fraction = 1.2"),
            "orientation = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]\n",
            stat,
        ),
        "volume share",
    );
    // keys of the large-deflection run without it
    fails(
        base(&iso, "", "[analysis]\nstatic = true\nload_steps = 4\n"),
        "large_deflection",
    );
    fails(
        base(
            &iso,
            "",
            "[analysis]\nlarge_deflection = true\nimperfection = -1.0\n",
        ),
        "imperfection",
    );
    // a fibre field for a part that is not there
    fails(
        base(
            FIBRES,
            "orientation = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]\n",
            "[analysis]\nstatic = true\n[[fibre_fields]]\nparts = [\"other\"]\nfile = \"none.vtkhdf\"\n",
        ),
        "no solid",
    );
    // beams have no buckling analysis here
    let beam = "[analysis]\nbuckling = 1\n[materials.m]\nyoung = 1e9\npoisson = 0.3\ndensity = 1000.0\n[sections.s]\nshape = \"rectangle\"\nwidth = 0.01\nheight = 0.01\n[[beams]]\nname = \"l\"\nsection = \"s\"\nmaterial = \"m\"\nfrom = [0.0, 0.0, 0.0]\nto = [1.0, 0.0, 0.0]\nelements = 4\n[[supports]]\nat = [0.0, 0.0, 0.0]\nfix = [\"all\"]\n";
    if let Ok(c) = Case::from_toml(beam) {
        let e = case::run(&c).unwrap_err();
        assert_eq!(e.code, codes::CASE, "{e}");
        assert!(e.message.contains("solid elements only"), "{e}");
    }
}

/// A flow result of the box 0.1 × 0.1 × 0.02 m with the six orientation
/// fields `a(centroid)`.
fn fibre_file(name: &str, a: impl Fn([f64; 3]) -> [f64; 6]) -> std::path::PathBuf {
    use foehncraft_mesh::generate::{BoxSpec, Kind};
    use foehncraft_mesh::geometry::Geometry;
    use foehncraft_mesh::vtkhdf::{self, CellField};
    let mut spec = BoxSpec::new(Kind::Hex, 3, [10, 10, 2]);
    spec.upper = [0.1, 0.1, 0.02];
    let mesh = spec.generate().unwrap();
    let geo = Geometry::compute(&mesh);
    let names = [
        "fibre_xx", "fibre_yy", "fibre_zz", "fibre_xy", "fibre_yz", "fibre_zx",
    ];
    let values: Vec<Vec<f64>> = (0..6)
        .map(|k| {
            (0..mesh.n_cells)
                .map(|c| a(geo.cell_centroid[c])[k])
                .collect()
        })
        .collect();
    let fields: Vec<CellField> = names
        .iter()
        .zip(&values)
        .map(|(name, values)| CellField { name, values })
        .collect();
    let dir = std::env::temp_dir().join(format!("foehncraft-fibres-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(format!("{name}.vtkhdf"));
    vtkhdf::write(&path, &mesh, &fields).unwrap();
    path
}

#[test]
fn the_orientation_of_a_flow_result_reaches_the_elements() {
    let text = |solid: &str, more: &str| {
        format!(
            "{FIBRES}[analysis]\nstatic = true\n[points]\na = [0.1, 0.0, 0.0]\nb = [0.0, 0.1, 0.0]\n[[supports]]\nat = [0.0, 0.0, 0.0]\nfix = [\"ux\", \"uy\", \"uz\"]\n[[supports]]\nat = [0.1, 0.0, 0.0]\nfix = [\"uy\", \"uz\"]\n[[supports]]\nat = [0.0, 0.1, 0.0]\nfix = [\"uz\"]\n[[temperatures]]\npart = \"b\"\nchange = -100.0\n[[solids]]\nname = \"b\"\nmaterial = \"m\"\n{solid}block = {{ origin = [0.0, 0.0, 0.0], size = [0.1, 0.1, 0.02], divisions = [2, 2, 1], element = \"hex20\" }}\n{more}"
        )
    };
    let shrink = |t: &str| {
        let out = case::run(&Case::from_toml(t).unwrap()).unwrap();
        let j = out.to_json("f");
        let d = |n: &str, k: usize| {
            j["static"]["points"][n]["displacement"][k]
                .as_f64()
                .unwrap()
        };
        (d("a", 0), d("b", 1), j)
    };
    // the same orientation everywhere: as the key of the part (the trace
    // of the file is a little off 1 and is brought back)
    let a = [0.7, 0.2, 0.1, 0.1, 0.0, 0.0];
    let file = fibre_file("uniform", |_| a.map(|v| 1.001 * v));
    let by_key = shrink(&text("orientation = [0.7, 0.2, 0.1, 0.1, 0.0, 0.0]\n", ""));
    let by_file = shrink(&text(
        "",
        &format!(
            "[[fibre_fields]]\nparts = [\"b\"]\nfile = {:?}\n",
            file.to_str().unwrap()
        ),
    ));
    assert!(rel(by_file.0, by_key.0) < 1e-10 && rel(by_file.1, by_key.1) < 1e-10);
    assert_eq!(by_file.2["fibres"][0]["elements"], 4);
    // fibres along x in one half and along y in the other: each half
    // shrinks little along its own fibres
    let file = fibre_file("halves", |x| {
        if x[0] < 0.05 {
            [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0, 0.0, 0.0, 0.0]
        }
    });
    let c = Case::from_toml(&text(
        "",
        &format!(
            "[[fibre_fields]]\nparts = [\"b\"]\nfile = {:?}\n",
            file.to_str().unwrap()
        ),
    ))
    .unwrap();
    let built = case::build(&c).unwrap();
    let m = &built.model;
    assert_eq!(m.solid_anisotropy.len(), 4);
    let one = glass().aligned();
    for (e, an) in &m.solid_anisotropy {
        let x = m.solid_coords(*e);
        let left = x.iter().map(|p| p[0]).sum::<f64>() / (x.len() as f64) < 0.05;
        let (along, across) = if left { (0, 1) } else { (1, 0) };
        assert!(rel(an.expansion[along] * 8e-5, one.alpha1) < 1e-9);
        assert!(rel(an.expansion[across] * 8e-5, one.alpha2) < 1e-9);
    }
    // a part outside the flow mesh, and both ways at once
    let far = text(
        "",
        &format!(
            "[[fibre_fields]]\nparts = [\"b\"]\nfile = {:?}\noffset = [1.0, 0.0, 0.0]\n",
            file.to_str().unwrap()
        ),
    );
    let e = case::run(&Case::from_toml(&far).unwrap()).unwrap_err();
    assert!(
        e.code == codes::CASE && e.message.contains("does not lie in the flow mesh"),
        "{e}"
    );
    let both = text(
        "orientation = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]\n",
        &format!(
            "[[fibre_fields]]\nparts = [\"b\"]\nfile = {:?}\n",
            file.to_str().unwrap()
        ),
    );
    let e = case::run(&Case::from_toml(&both).unwrap()).unwrap_err();
    assert!(e.message.contains("not both"), "{e}");
    // a file that is not there
    let none = text(
        "",
        "[[fibre_fields]]\nparts = [\"b\"]\nfile = \"/nowhere/none.vtkhdf\"\n",
    );
    assert_eq!(
        case::run(&Case::from_toml(&none).unwrap())
            .unwrap_err()
            .code,
        codes::CASE
    );
}
