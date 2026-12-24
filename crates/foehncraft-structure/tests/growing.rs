//! Residual stress of a solidifying part (step 41, R1).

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
