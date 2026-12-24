//! Residual stress of a solidifying part (step 41, R1).

#![allow(clippy::needless_range_loop)]

use foehncraft_structure::growing::{Law, LinearSolver, March, Point, Settings, Table, update};
use foehncraft_structure::model::{DOFS, Model};
use foehncraft_structure::solid::{Kind, SolidProps, von_mises};
use foehncraft_structure::solid_mesh;

fn erf(x: f64) -> f64 {
    // the series, for |x| < 2
    let (mut term, mut sum) = (x, x);
    for n in 1..60 {
        let n = f64::from(n);
        term *= -x * x / n;
        sum += term / (2.0 * n + 1.0);
    }
    if x > 4.0 {
        1.0
    } else {
        sum * 2.0 / std::f64::consts::PI.sqrt()
    }
}

fn root(f: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let fa = f(a);
    for _ in 0..60 {
        let m = 0.5 * (a + b);
        if (f(m) > 0.0) == (fa > 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// The slab of Weiner & Boley (J. Mech. Phys. Solids 11 (1963) 145): a melt
/// at its melting point freezes from its surface x = 0, which is held at a
/// lower temperature; the solid may shrink in its plane but does not bend.
/// Its yield stress falls linearly to zero at the melting point and does
/// not harden. With η = x/s(t) the stress in the plane is a function of η
/// alone: −σ_y(T) up to η₁, elastic up to η₂, +σ_y(T) up to the front.
struct Slab {
    /// Neumann's λ: s = 2 λ √(a t).
    lambda: f64,
    /// Melting temperature minus surface temperature (K).
    drop: f64,
    /// E / (1 − ν) (Pa).
    biaxial: f64,
    alpha: f64,
    /// Yield stress at the surface temperature (Pa).
    yield0: f64,
}

impl Slab {
    /// T above that of the surface.
    fn t(&self, h: f64) -> f64 {
        self.drop * erf(self.lambda * h) / erf(self.lambda)
    }
    fn slope(&self, h: f64) -> f64 {
        self.drop * 2.0 * self.lambda / std::f64::consts::PI.sqrt()
            * (-(self.lambda * h).powi(2)).exp()
            / erf(self.lambda)
    }
    fn y(&self, h: f64) -> f64 {
        self.yield0 * (1.0 - self.t(h) / self.drop)
    }
    /// The elastic stress that leaves the tensile yield at h2.
    fn elastic(&self, h2: f64, h: f64) -> f64 {
        // σ' = E' (a/η − α T'), with σ' = σ_y' at η₂
        let dy = -self.yield0 / self.drop * self.slope(h2);
        let a = (dy / self.biaxial + self.alpha * self.slope(h2)) * h2;
        self.y(h2) + self.biaxial * (a * (h / h2).ln() - self.alpha * (self.t(h) - self.t(h2)))
    }
    fn stress(&self, h1: f64, h2: f64, h: f64) -> f64 {
        if h < h1 {
            -self.y(h)
        } else if h < h2 {
            self.elastic(h2, h)
        } else {
            self.y(h)
        }
    }
    fn first(&self, h2: f64) -> f64 {
        let g = |h: f64| self.elastic(h2, h) + self.y(h);
        let mut b = h2;
        while b > 1e-4 {
            let a = b - 1e-3 * h2;
            if g(a) < 0.0 {
                return root(&g, a, b);
            }
            b = a;
        }
        0.0
    }
    /// η₁ and η₂ from the balance of the slab without a load.
    fn solve(&self) -> (f64, f64) {
        let force = |h2: f64| {
            let h1 = self.first(h2);
            (0..2000)
                .map(|i| self.stress(h1, h2, (f64::from(i) + 0.5) / 2000.0))
                .sum::<f64>()
        };
        let h2 = root(&force, 0.1, 0.95);
        (self.first(h2), h2)
    }
}

fn slab() -> Slab {
    Slab {
        lambda: 0.5,
        drop: 500.0,
        biaxial: 40e9 / 0.65,
        alpha: 2e-5,
        yield0: 20e6,
    }
}

fn column(cells: usize, length: f64) -> (Model, Vec<Vec<usize>>) {
    let w = length / cells as f64;
    let b = solid_mesh::block([0.0; 3], [length, w, w], [cells, 1, 1], Kind::Hex20);
    let mut m = Model::default();
    m.solid_props.push(SolidProps {
        young: 40e9,
        poisson: 0.35,
        density: 7000.0,
    });
    for &x in &b.nodes {
        m.add_node(x);
    }
    for (_, e) in &b.elements {
        m.add_solid(Kind::Hex20, e, 0);
    }
    let (mut ty, mut tz) = (Vec::new(), Vec::new());
    for n in 0..m.nodes.len() {
        let x = m.nodes[n];
        for d in 0..3 {
            if x[d] < 1e-9 * length {
                m.fixed[DOFS * n + d] = true;
            }
        }
        if x[1] > 0.999 * w {
            ty.push(DOFS * n + 1);
        }
        if x[2] > 0.999 * w {
            tz.push(DOFS * n + 2);
        }
    }
    (m, vec![ty, tz])
}

/// The difference to the exact stress at the end, L2 over the frozen part
/// over the yield stress of the surface.
fn slab_error(cells: usize, steps: usize, solver: LinearSolver) -> f64 {
    let s = slab();
    let (m, ties) = column(cells, 0.1);
    let laws = [Law {
        young: Table::constant(40e9),
        poisson: 0.35,
        expansion: s.alpha,
        yield_stress: Table::new(vec![[300.0, s.yield0], [800.0, 0.0]]),
        hardening: 0.0,
        solidus: Some(800.0),
    }];
    // s(t) = 0.08 √t for t up to 1
    let at = |t: f64| -> Vec<f64> {
        m.nodes
            .iter()
            .map(|x| {
                let h = if t > 0.0 {
                    x[0] / (0.08 * t.sqrt())
                } else {
                    2.0
                };
                // the melt stays at the melting point; a hair above it
                // keeps the points there liquid
                if h < 1.0 {
                    300.0 + s.t(h)
                } else {
                    800.0 + 1e-6
                }
            })
            .collect()
    };
    let settings = Settings {
        solver,
        tolerance: 1e-8,
        ..Settings::default()
    };
    let mut march = March::new(&m, &laws, &ties, &at(0.0), settings).unwrap();
    for k in 1..=steps {
        // even steps of the front
        let q = k as f64 / steps as f64;
        let st = march.step(&at(q * q)).unwrap();
        assert!(st.residual <= 1e-8, "{st:?}");
    }
    let (h1, h2) = s.solve();
    let (mut across, mut skew) = (0.0f64, 0.0f64);
    let (mut sum, mut n) = (0.0, 0.0);
    for (e, el) in m.solids.iter().enumerate() {
        for (p, (x, _)) in march.points[e]
            .iter()
            .zip(foehncraft_structure::growing::rule(Kind::Hex20))
        {
            let c = m.nodes[el.nodes[0]][0];
            let h = (c + 0.5 * (x[0] + 1.0) * 0.1 / cells as f64) / 0.08;
            if h < 1.0 {
                let want = s.stress(h1, h2, h);
                // the plane stress state of the slab
                across = across.max(p.stress[0].abs());
                skew = skew.max((p.stress[1] - p.stress[2]).abs());
                sum += (p.stress[1] - want).powi(2);
                n += 1.0;
            } else {
                assert_eq!(p.stress, [0.0; 6]);
            }
        }
    }
    // the slab carries no stress across and the same in both directions
    assert!(across.max(skew) < 1e-6 * s.yield0, "{across:e} {skew:e}");
    (sum / n).sqrt() / s.yield0
}

#[test]
fn a_solidifying_slab_has_the_stress_of_weiner_and_boley() {
    let e = [10, 20, 40].map(|n| slab_error(n, 2 * n, LinearSolver::Direct));
    assert!(e[2] < 0.002, "{e:?}");
    assert!(e[0] / e[2] > 8.0, "{e:?}");
}

#[test]
fn both_linear_solvers_give_the_same_stress() {
    let a = slab_error(20, 20, LinearSolver::Direct);
    let b = slab_error(20, 20, LinearSolver::Iterative);
    assert!((a - b).abs() < 1e-6, "{a} {b}");
}

/// The tangent against differences of the stress, elastic, yielding and
/// freezing.
#[test]
fn the_tangent_is_the_derivative_of_the_stress() {
    let law = Law {
        young: Table::new(vec![[300.0, 200e9], [1700.0, 20e9]]).unwrap(),
        poisson: 0.3,
        expansion: 1.5e-5,
        yield_stress: Table::new(vec![[300.0, 300e6], [1700.0, 5e6]]),
        hardening: 1e9,
        solidus: Some(1700.0),
    };
    let solid = Point {
        solid: true,
        temperature: 900.0,
        start: 1700.0,
        plastic: [1e-3, -5e-4, -5e-4, 2e-4, 0.0, 0.0],
        equivalent: 1e-3,
        ..Point::default()
    };
    let melt = Point {
        temperature: 1710.0,
        ..Point::default()
    };
    let zero = [0.0; 6];
    let big = [-9e-3, -1.3e-2, -1.1e-2, 2e-3, -1e-3, 3e-3];
    for (old, t) in [(solid, 800.0), (melt, 1650.0), (melt, 1720.0)] {
        let (p, d) = update(&law, &old, &zero, &big, t, 1e-6);
        if p.solid {
            let limit = law.yield_stress.as_ref().unwrap().at(t) + 1e9 * p.equivalent;
            assert!((von_mises(&p.stress) / limit - 1.0).abs() < 1e-9);
        }
        for j in 0..6 {
            let h = 1e-8;
            let mut v = [big, big];
            v[0][j] -= h;
            v[1][j] += h;
            let s = v.map(|v| update(&law, &old, &zero, &v, t, 1e-6).0.stress);
            for i in 0..6 {
                let fd = (s[1][i] - s[0][i]) / (2.0 * h);
                let want = if p.solid { d[i][j] } else { 0.0 };
                assert!((fd - want).abs() < 1e-4 * 200e9, "{i} {j}: {fd} {want}");
            }
        }
    }
}

/// A flow run of a block that cools as a whole: field files with the
/// temperatures `t` at 10, 20, … s and their `series.json`.
fn cooling(name: &str, t: &[f64]) -> std::path::PathBuf {
    use foehncraft_mesh::generate::{BoxSpec, Kind};
    use foehncraft_mesh::vtkhdf::{self, CellField};
    let dir =
        std::env::temp_dir().join(format!("foehncraft-growing-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut spec = BoxSpec::new(Kind::Hex, 3, [4, 4, 4]);
    spec.upper = [0.1, 0.05, 0.05];
    let mesh = spec.generate().unwrap();
    let mut entries = Vec::new();
    for (i, &t) in t.iter().enumerate() {
        let file = format!("fields_{:06}.vtkhdf", i + 1);
        let values = vec![t; mesh.n_cells];
        let field = CellField {
            name: "temperature",
            values: &values,
        };
        vtkhdf::write(dir.join(&file), &mesh, &[field]).unwrap();
        entries.push(format!(
            r#"{{"step": {}, "time": {}, "files": {{"fields": "{file}"}}}}"#,
            i + 1,
            10 * (i + 1)
        ));
    }
    let text = format!(r#"{{"entries": [{}]}}"#, entries.join(", "));
    let path = dir.join("series.json");
    std::fs::write(&path, text).unwrap();
    path
}

/// A block that cools from 900 K and is solid below 800 K; `held`: its two
/// ends cannot come closer.
fn block_case(series: &std::path::Path, held: bool, more: &str) -> String {
    let ends = if held {
        "[[supports]]\npart = \"b\"\nsurface = \"xmax\"\nfix = [\"ux\"]\n"
    } else {
        ""
    };
    format!(
        r#"
[materials.alloy]
young = 50e9
poisson = 0.3
density = 7000.0
expansion = 2e-5
yield_stress = [[293.0, 60e6]]
hardening = 2e9
solidus = 800.0
[[solids]]
name = "b"
material = "alloy"
block = {{ origin = [0.0, 0.0, 0.0], size = [0.1, 0.05, 0.05], divisions = [2, 1, 1] }}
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
{ends}[solidification]
series = '{}'
initial = 900.0
tolerance = 1e-10
{more}
[points]
end = [0.1, 0.05, 0.05]
"#,
        series.display()
    )
}

/// A bar held at its ends: from the solidus on its shrinkage α ΔT turns
/// into stress, E α ΔT until it yields and (σ_y + H α ΔT)/(1 + H/E) after.
#[test]
fn a_held_bar_pulls_from_its_solidus_on() {
    use foehncraft_structure::case::{Case, run};
    let series = cooling("held", &[850.0, 790.0, 700.0]);
    let [e, a, y, h] = [50e9, 2e-5, 60e6, 2e9];
    for (more, t) in [
        ("", 700.0),
        ("cool_to = 300.0\ncool_steps = 5", 300.0),
        ("solver = \"iterative\"", 700.0),
    ] {
        let out = run(&Case::from_toml(&block_case(&series, true, more)).unwrap()).unwrap();
        let s = out.solidified.as_ref().unwrap();
        let dt = 800.0 - t;
        let exact = f64::min(e * a * dt, (y + h * a * dt) / (1.0 + h / e));
        let last = s.states.last().unwrap();
        for (stress, plastic, solid) in &last.nodes {
            assert!((stress[0] / exact - 1.0).abs() < 1e-6, "{stress:?} {exact}");
            assert!(stress[1..].iter().all(|v| v.abs() < 1e-6 * exact));
            assert!((plastic - (a * dt - exact / e)).abs() < 1e-9, "{plastic}");
            assert_eq!(*solid, 1.0);
        }
        // liquid at 850 K: no stress; the last step ends at the last file
        assert_eq!(s.rows[0].max_von_mises, 0.0);
        assert_eq!(s.rows[0].solid_fraction, 0.0);
        assert_eq!(s.rows.last().unwrap().time, 30.0);
        let j = out.to_json("held");
        let p = &j["solidification"]["points"]["end"];
        assert!((p["von_mises"].as_f64().unwrap() / exact - 1.0).abs() < 1e-6);
        assert_eq!(s.to_csv().lines().count(), s.rows.len() + 1);
    }
    let _ = std::fs::remove_dir_all(series.parent().unwrap());
}

/// The same bar with free ends shrinks as a whole without stress, also when
/// its end has to stay plane.
#[test]
fn a_free_block_shrinks_without_stress() {
    use foehncraft_structure::case::{Case, run};
    let series = cooling("free", &[800.0, 500.0]);
    let flat = "flat = [{ part = \"b\", surface = \"xmax\", along = \"x\" }]";
    for more in ["", flat] {
        let out = run(&Case::from_toml(&block_case(&series, false, more)).unwrap()).unwrap();
        let s = out.solidified.as_ref().unwrap();
        let last = s.states.last().unwrap();
        assert!(
            last.nodes.iter().all(|n| von_mises(&n.0) < 1.0),
            "{:?}",
            last.nodes[0]
        );
        let end = out.built.points["end"];
        let shrunk = -2e-5 * 300.0 * 0.1;
        let u = last.u[DOFS * end];
        assert!((u / shrunk - 1.0).abs() < 1e-6, "{u} {shrunk}");
    }
    let _ = std::fs::remove_dir_all(series.parent().unwrap());
}

/// Settings that do not fit end in STR001.
#[test]
fn solidification_refuses_what_does_not_fit() {
    use foehncraft_structure::case::{Case, run};
    let series = cooling("refused", &[790.0, 700.0]);
    let base = block_case(&series, true, "");
    for (a, b) in [
        ("expansion = 2e-5\n", ""),
        ("hardening = 2e9", "hardening = -1.0"),
        ("solidus = 800.0", "solidus = 0.0"),
        ("[[293.0, 60e6]]", "[[400.0, 60e6], [300.0, 70e6]]"),
        ("initial = 900.0", "initial = -5.0"),
        ("initial = 900.0", "steps_per_file = 0"),
        ("initial = 900.0", "zones = [\"nowhere\"]"),
        ("initial = 900.0", "offset = [1.0, 0.0, 0.0]"),
        ("tolerance = 1e-10", "tolerance = 2.0"),
        (
            "initial = 900.0",
            "flat = [{ part = \"b\", surface = \"no\", along = \"x\" }]",
        ),
        ("series.json", "missing.json"),
    ] {
        assert!(base.contains(a), "{a}");
        let e = Case::from_toml(&base.replacen(a, b, 1)).and_then(|c| run(&c).map(|_| ()));
        assert_eq!(e.err().map(|e| e.code), Some("STR001"), "{a} -> {b}");
    }
    let _ = std::fs::remove_dir_all(series.parent().unwrap());
}
