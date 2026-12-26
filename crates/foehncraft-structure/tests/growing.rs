//! Residual stress of a solidifying part (step 41, R1).

#![allow(clippy::needless_range_loop)]

use foehncraft_structure::growing::{
    Creep, Law, LinearSolver, Load, Ludwik, March, Point, Settings, Table, update, update_loaded,
};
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
        expansion: Table::constant(s.alpha),
        yield_stress: Table::new(vec![[300.0, s.yield0], [800.0, 0.0]]),
        hardening: Table::constant(0.0),
        creep: None,
        ludwik: None,
        solidus: Some(800.0),
        relaxation: None,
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
        expansion: Table::constant(1.5e-5),
        yield_stress: Table::new(vec![[300.0, 300e6], [1700.0, 5e6]]),
        hardening: Table::constant(1e9),
        creep: None,
        ludwik: None,
        solidus: Some(1700.0),
        relaxation: None,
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

/// A creeping metal (stage R3) that is held at a strain gives up its stress:
/// q̇ = −3 G A (q/σ₀)ⁿ, so q¹⁻ⁿ grows evenly with the time.
#[test]
fn a_held_metal_creeps_its_stress_away() {
    let (a, n, s0) = (1e-4, 4.0, 20e6);
    let law = metal(Some(creep(a, n, s0, false)), None);
    let g = 40e9 / (2.0 * 1.33);
    let eps = [0.0, 0.0, 0.0, 1e-3, 0.0, 0.0];
    let start = 3.0f64.sqrt() * g * 1e-3;
    let time = 50.0;
    let exact =
        (start.powf(1.0 - n) + (n - 1.0) * 3.0 * g * a * s0.powf(-n) * time).powf(1.0 / (1.0 - n));
    let end = |steps: usize| {
        let mut p = Point {
            solid: true,
            temperature: 700.0,
            start: 700.0,
            ..Point::default()
        };
        p = update_loaded(&law, &p, &[0.0; 6], &eps, 700.0, 1e-6, Load::default()).0;
        assert!((von_mises(&p.stress) / start - 1.0).abs() < 1e-9);
        let load = Load {
            dt: time / steps as f64,
            ..Load::default()
        };
        for _ in 0..steps {
            p = update_loaded(&law, &p, &eps, &eps, 700.0, 1e-6, load).0;
        }
        assert!(p.equivalent == 0.0, "creep does not harden");
        von_mises(&p.stress) / exact - 1.0
    };
    let (coarse, fine) = (end(200), end(400));
    assert!(fine.abs() < 5e-3, "{fine}");
    assert!((coarse / fine - 2.0).abs() < 0.2, "{coarse} {fine}");
}

/// The tangent of creep alone, of creep with plastic flow, and of both with
/// and without hardening.
#[test]
fn the_tangent_of_a_creeping_metal() {
    let old = Point {
        solid: true,
        temperature: 700.0,
        start: 700.0,
        equivalent: 1e-3,
        ..Point::default()
    };
    let load = Load {
        dt: 0.5,
        ..Load::default()
    };
    let big = [-2e-3, 1e-3, 4e-4, 1e-3, -6e-4, 2e-4];
    for (sinh, limit, hardening) in [
        (false, None, 0.0),
        (true, None, 0.0),
        (true, Some(12e6), 2e9),
        (false, Some(12e6), 0.0),
    ] {
        let mut law = metal(Some(creep(1e-3, 5.0, 15e6, sinh)), limit);
        law.hardening = Table::constant(hardening);
        let (p, d) = update_loaded(&law, &old, &[0.0; 6], &big, 700.0, 1e-6, load);
        if let Some(y) = limit {
            let y = y + hardening * p.equivalent;
            assert!(p.equivalent > 1e-3 && (von_mises(&p.stress) / y - 1.0).abs() < 1e-9);
        }
        for j in 0..6 {
            let h = 1e-8;
            let mut v = [big, big];
            v[0][j] -= h;
            v[1][j] += h;
            let s = v.map(|v| {
                update_loaded(&law, &old, &[0.0; 6], &v, 700.0, 1e-6, load)
                    .0
                    .stress
            });
            for i in 0..6 {
                let fd = (s[1][i] - s[0][i]) / (2.0 * h);
                assert!(
                    (fd - d[i][j]).abs() < 1e-5 * 40e9,
                    "{i} {j}: {fd} {}",
                    d[i][j]
                );
            }
        }
    }
}

/// The law of Ludwik, cold, warm and hot: the stress after a step is that of
/// its strain and rate, and the tangent is its derivative.
#[test]
fn a_metal_after_ludwik_has_the_stress_of_its_strain_and_rate() {
    let l = Ludwik {
        consistency: Table::new(vec![[293.0, 160e6], [673.0, 50e6], [903.0, 2e6]]).unwrap(),
        hardening: Table::new(vec![[293.0, 0.34], [673.0, 0.0]]).unwrap(),
        rate: Table::new(vec![[373.0, 0.0], [903.0, 0.31]]).unwrap(),
        least_rate: 1e-6,
        least_strain: 1e-4,
    };
    let mut law = metal(None, None);
    law.ludwik = Some(l.clone());
    let load = Load {
        dt: 0.5,
        ..Load::default()
    };
    let big = [-4e-3, 2e-3, 8e-4, 2e-3, -1.2e-3, 4e-4];
    for t in [293.0, 550.0, 800.0] {
        let old = Point {
            solid: true,
            temperature: t,
            start: t,
            equivalent: 1e-3,
            ..Point::default()
        };
        let after = |v: &[f64; 6]| update_loaded(&law, &old, &[0.0; 6], v, t, 1e-6, load);
        let (p, d) = after(&big);
        let more: f64 = p.equivalent - 1e-3;
        let (k, n, m) = (l.consistency.at(t), l.hardening.at(t), l.rate.at(t));
        let exact = k * p.equivalent.powf(n) * (more / 0.5).powf(m);
        let got = von_mises(&p.stress);
        assert!(
            more > 1e-4 && (got / exact - 1.0).abs() < 1e-9,
            "{got} {exact}"
        );
        for j in 0..6 {
            let h = 1e-8;
            let mut v = [big, big];
            v[0][j] -= h;
            v[1][j] += h;
            let s = v.map(|v| after(&v).0.stress);
            for i in 0..6 {
                let fd = (s[1][i] - s[0][i]) / (2.0 * h);
                assert!(
                    (fd - d[i][j]).abs() < 1e-5 * 40e9,
                    "{t} {i} {j}: {fd} {}",
                    d[i][j]
                );
            }
        }
        // a small strain stays elastic
        let p = after(&big.map(|x| 1e-4 * x)).0;
        assert!(p.equivalent == 1e-3 || t > 700.0, "{t}");
    }
}

fn creep(rate: f64, exponent: f64, stress: f64, sinh: bool) -> Creep {
    Creep {
        rate,
        stress,
        exponent,
        activation: 0.0,
        sinh,
    }
}

fn metal(creep: Option<Creep>, limit: Option<f64>) -> Law {
    Law {
        young: Table::constant(40e9),
        poisson: 0.33,
        expansion: Table::constant(2.5e-5),
        yield_stress: limit.map(Table::constant),
        hardening: Table::constant(0.0),
        solidus: None,
        relaxation: None,
        creep,
        ludwik: None,
    }
}

/// The elastic law of the moulding tests.
fn polymer(relaxation: Option<Table>) -> Law {
    Law {
        young: Table::constant(2.5e9),
        poisson: 0.38,
        expansion: Table::constant(8e-5),
        yield_stress: None,
        hardening: Table::constant(0.0),
        creep: None,
        ludwik: None,
        solidus: Some(400.0),
        relaxation,
    }
}

/// A slab that sets layer by layer in its mould under a melt pressure that
/// falls, is let go and cools: the largest distance of its in-plane stress
/// from (1 − 2ν)/(1 − ν) (mean p_s − p_s) over the fall of the pressure,
/// and its in-plane strain over the exact α (T_end − T_s) + (1 − 2ν)
/// mean p_s / E. p_s is the pressure at which a layer set: the frozen-in
/// pressure of Jansen and Titomanlio.
fn moulded_slab(cells: usize, steps: usize) -> (f64, f64) {
    let (h, w) = (0.002, 0.002 / cells as f64);
    let (m, ties) = column(cells, h);
    let law = polymer(None);
    let (ts, t_end, p_high, p_low) = (400.0, 300.0, 60e6, 20e6);
    // in the mould: nothing moves in the plane, and both walls stand
    let free = m.fixed.clone();
    let mut m = m;
    for n in 0..m.nodes.len() {
        m.fixed[DOFS * n + 1] = true;
        m.fixed[DOFS * n + 2] = true;
        if m.nodes[n][0] > 0.999 * h {
            m.fixed[DOFS * n] = true;
        }
    }
    // the front s = h t crosses the slab from the wall x = 0 in t = 0..1;
    // behind it the solid is colder by 5e4 K/m, ahead the melt is just above
    let at = |t: f64| -> Vec<f64> {
        m.nodes
            .iter()
            .map(|x| {
                let s = h * t;
                if x[0] < s {
                    ts - 5.0e4 * (s - x[0])
                } else {
                    ts + 1e-6
                }
            })
            .collect()
    };
    let pressure = |t: f64| p_high + (p_low - p_high) * t.min(1.0);
    let nn = m.nodes.len();
    let laws = [law.clone()];
    let settings = Settings {
        tolerance: 1e-9,
        ..Settings::default()
    };
    let mut march = March::new(&m, &laws, &ties, &at(0.0), settings).unwrap();
    march.set_pressure(&vec![pressure(0.0); nn]);
    // a little past 1, so that the last layer has set
    for k in 1..=steps + 2 {
        let t = k as f64 / steps as f64;
        march
            .step_with(&at(t), &vec![pressure(t); nn], 1.0 / steps as f64)
            .unwrap();
    }
    assert!((march.solid_fraction() - 1.0).abs() < 1e-12);
    // in the mould every layer carries the same stress across: the melt
    // pressure while there was melt, less since the last layer set and the
    // slab shrinks between its walls
    let across: Vec<f64> = march.points.iter().flatten().map(|p| p.stress[0]).collect();
    for x in &across {
        assert!(
            (x - across[0]).abs() < 1e-6 * p_high,
            "{x:e} {:e}",
            across[0]
        );
    }
    assert!(across[0] > -p_low && across[0] < 0.0, "{:e}", across[0]);
    // the mould lets go; the part cools to one temperature
    march.set_supports(&free).unwrap();
    let last = at((steps + 2) as f64 / steps as f64);
    for k in 1..=4 {
        let wgt = f64::from(k) / 4.0;
        let t: Vec<f64> = last.iter().map(|a| (1.0 - wgt) * a + wgt * t_end).collect();
        march.step_with(&t, &vec![0.0; nn], 0.0).unwrap();
    }
    let nu = law.poisson;
    let factor = (1.0 - 2.0 * nu) / (1.0 - nu);
    // the mean of the pressures the layers were born with
    let born: Vec<f64> = march.points.iter().flatten().map(|p| p.born).collect();
    let mean = born.iter().sum::<f64>() / born.len() as f64;
    let mut worst = 0.0f64;
    for p in march.points.iter().flatten() {
        // nothing across, the same in both directions of the plane
        assert!(p.stress[0].abs() < 1e-6 * p_high, "{:e}", p.stress[0]);
        assert!((p.stress[1] - p.stress[2]).abs() < 1e-6 * p_high);
        worst = worst.max((p.stress[1] - factor * (mean - p.born)).abs());
    }
    // the pressures at birth are those of the front, linear across; an
    // element sets as a whole, soon after the front has entered it
    let mut off = 0.0f64;
    for (e, el) in m.solids.iter().enumerate() {
        for (p, (x, _)) in march.points[e]
            .iter()
            .zip(foehncraft_structure::growing::rule(Kind::Hex20))
        {
            let c = m.nodes[el.nodes[0]][0] + 0.5 * (x[0] + 1.0) * h / cells as f64;
            off = off.max((p.born - pressure(c / h)).abs());
        }
    }
    assert!(off < (p_high - p_low) / cells as f64, "{off:e}");
    // the strain of the plane: a node of the tied side
    let side = m
        .nodes
        .iter()
        .position(|x| x[1] > 0.999 * w)
        .expect("a node of the side");
    let strain = march.u[DOFS * side + 1] / m.nodes[side][1];
    let exact = law.expansion.at(t_end) * (t_end - ts) + (1.0 - 2.0 * nu) * mean / 2.5e9;
    (worst / (p_high - p_low), strain / exact - 1.0)
}

#[test]
fn a_moulded_slab_keeps_the_pressure_its_layers_set_at() {
    let (stress, strain) = moulded_slab(16, 64);
    assert!(stress < 1e-6, "{stress:e}");
    assert!(strain.abs() < 1e-6, "{strain:e}");
}

/// A strip that sets from one wall to the other while the melt pressure
/// falls bows when the mould lets go: the layers that set under the higher
/// pressure grow more. Its curvature is 12/h³ ∫ ε*(y) (y − h/2) dy with the
/// growth ε* = (1 − 2ν) p_s / E of a layer, for a beam and for a plate
/// alike.
#[test]
fn a_strip_bows_by_the_pressures_its_layers_set_at() {
    let (l, h, w) = (0.04, 0.002, 0.001);
    let (cells, layers) = (20, 4);
    let b = solid_mesh::block([0.0; 3], [l, h, w], [cells, layers, 1], Kind::Hex20);
    let mut m = Model::default();
    m.solid_props.push(SolidProps {
        young: 2.5e9,
        poisson: 0.35,
        density: 1000.0,
    });
    for &x in &b.nodes {
        m.add_node(x);
    }
    for (_, e) in &b.elements {
        m.add_solid(Kind::Hex20, e, 0);
    }
    let nodes = m.nodes.clone();
    let node = |x: [f64; 3]| -> usize {
        nodes
            .iter()
            .position(|n| (0..3).all(|d| (n[d] - x[d]).abs() < 1e-9))
            .expect("a node")
    };
    // free: three nodes that stop it from drifting and turning
    let mut free = vec![false; m.dofs()];
    let (a, e, c) = (node([0.0; 3]), node([l, 0.0, 0.0]), node([0.0, h, 0.0]));
    free[DOFS * a..DOFS * a + 3].fill(true);
    free[DOFS * e + 1..DOFS * e + 3].fill(true);
    free[DOFS * c + 2] = true;
    // in the mould: nothing moves, but for one node of the far end, so
    // that there is an unknown; it lies in the last layer to set
    for n in 0..m.nodes.len() {
        m.fixed[DOFS * n..DOFS * n + 3].fill(true);
    }
    m.fixed[DOFS * node([l, h, w])] = false;
    let law = polymer(None);
    let (ts, p_high, p_low) = (400.0, 60e6, 20e6);
    // the front crosses from y = 0 in t = 0..1
    let at = |t: f64| -> Vec<f64> {
        m.nodes
            .iter()
            .map(|x| if x[1] < h * t { ts - 1e-6 } else { ts + 1e-6 })
            .collect()
    };
    let pressure = |t: f64| p_high + (p_low - p_high) * t.min(1.0);
    let nn = m.nodes.len();
    let laws = [law.clone()];
    let settings = Settings {
        tolerance: 1e-9,
        ..Settings::default()
    };
    let mut march = March::new(&m, &laws, &[], &at(0.0), settings).unwrap();
    march.set_pressure(&vec![pressure(0.0); nn]);
    let steps = 16;
    for k in 1..=steps + 2 {
        let t = f64::from(k) / f64::from(steps);
        march
            .step_with(&at(t), &vec![pressure(t); nn], 0.0)
            .unwrap();
    }
    assert!((march.solid_fraction() - 1.0).abs() < 1e-12);
    march.set_supports(&free).unwrap();
    march
        .step_with(&vec![ts - 1e-6; nn], &vec![0.0; nn], 0.0)
        .unwrap();
    // the growth of the layers, from the pressures they were born with
    let (nu, young) = (law.poisson, 2.5e9);
    let mut moment = 0.0;
    for (el, points) in m.solids.iter().zip(&march.points) {
        let y = el.used().iter().map(|&n| m.nodes[n][1]).sum::<f64>() / 20.0;
        let born = points.iter().map(|p| p.born).sum::<f64>() / points.len() as f64;
        moment += (1.0 - 2.0 * nu) * born / young * (y - 0.5 * h) * h
            / f64::from(layers as u32)
            / f64::from(cells as u32);
    }
    let exact = -12.0 / (h * h * h) * moment;
    // the bow of the middle half
    let uy = |x: f64| march.u[DOFS * node([x, 0.0, 0.0]) + 1];
    let bow = (uy(0.25 * l) - 2.0 * uy(0.5 * l) + uy(0.75 * l)) / (0.25 * l * 0.25 * l);
    assert!(exact > 0.1, "{exact}");
    assert!((bow / exact - 1.0).abs() < 1e-3, "{bow} {exact}");
}

/// A melt point has the stress of its pressure; a point that sets in a
/// step is born at the pressure of that moment.
#[test]
fn a_point_is_born_at_the_pressure_of_the_melt() {
    let law = polymer(None);
    let melt = Point {
        temperature: 410.0,
        ..Point::default()
    };
    let load = Load {
        p0: 50e6,
        p1: 30e6,
        dt: 0.1,
        set: None,
    };
    let zero = [0.0; 6];
    let (p, _) = update_loaded(&law, &melt, &zero, &zero, 405.0, 1e-6, load);
    assert!(!p.solid && p.stress == [-30e6, -30e6, -30e6, 0.0, 0.0, 0.0]);
    // from 410 K to 390 K: it sets half way, at 40 MPa
    let (p, _) = update_loaded(&law, &melt, &zero, &zero, 390.0, 1e-6, load);
    assert!(p.solid && (p.born - 40e6).abs() < 1.0, "{}", p.born);
    // held at its strain it is colder by 10 K: −p_s + 3 K α ΔT on every axis
    let k = 2.5e9 / (3.0 * (1.0 - 2.0 * 0.38));
    let want = -40e6 + 3.0 * k * 8e-5 * 10.0;
    for i in 0..3 {
        assert!(
            (p.stress[i] - want).abs() < 1e-6 * want.abs(),
            "{}",
            p.stress[i]
        );
    }
}

/// A sheared point with a relaxation time loses its stress as exp(−t/λ),
/// whatever the steps; its tangent is the derivative of its stress.
#[test]
fn a_held_shear_stress_relaxes_by_its_time() {
    let law = polymer(Table::new(vec![[300.0, 1e6], [380.0, 2.0]]));
    let g = 2.5e9 / (2.0 * 1.38);
    let eps = [1e-3, -1e-3, 0.0, 2e-3, 0.0, 0.0];
    for steps in [1usize, 7, 40] {
        let mut p = Point {
            solid: true,
            temperature: 380.0,
            start: 380.0,
            ..Point::default()
        };
        // the strain is put on at once, without time
        p = update_loaded(&law, &p, &[0.0; 6], &eps, 380.0, 1e-6, Load::default()).0;
        assert!((p.stress[3] - g * 2e-3).abs() < 1e-6 * g);
        let load = Load {
            dt: 3.0 / steps as f64,
            ..Load::default()
        };
        for _ in 0..steps {
            p = update_loaded(&law, &p, &eps, &eps, 380.0, 1e-6, load).0;
        }
        let keep = (-1.5f64).exp();
        assert!((p.stress[3] / (g * 2e-3) - keep).abs() < 1e-12, "{steps}");
        assert!((p.stress[0] / (2.0 * g * 1e-3) - keep).abs() < 1e-12);
        // cold, the time is a million seconds: nothing relaxes
        let cold = update_loaded(&law, &p, &eps, &eps, 300.0, 1e-6, load).0;
        assert!((cold.stress[3] / p.stress[3] - 1.0).abs() < 1e-5);
    }
    let old = Point {
        solid: true,
        temperature: 380.0,
        start: 380.0,
        ..Point::default()
    };
    let load = Load {
        dt: 1.0,
        ..Load::default()
    };
    let big = [-2e-3, 1e-3, 4e-4, 1e-3, -6e-4, 2e-4];
    let (_, d) = update_loaded(&law, &old, &[0.0; 6], &big, 370.0, 1e-6, load);
    for j in 0..6 {
        let h = 1e-8;
        let mut v = [big, big];
        v[0][j] -= h;
        v[1][j] += h;
        let s = v.map(|v| {
            update_loaded(&law, &old, &[0.0; 6], &v, 370.0, 1e-6, load)
                .0
                .stress
        });
        for i in 0..6 {
            let fd = (s[1][i] - s[0][i]) / (2.0 * h);
            assert!(
                (fd - d[i][j]).abs() < 1e-5 * 2.5e9,
                "{i} {j}: {fd} {}",
                d[i][j]
            );
        }
    }
}

/// A flow run of a block that cools as a whole: field files with the
/// temperatures `t` at 10, 20, … s and their `series.json`.
fn cooling(name: &str, t: &[f64]) -> std::path::PathBuf {
    let states: Vec<[f64; 3]> = t.iter().map(|&t| [t, 0.0, 0.0]).collect();
    moulding(name, &states)
}

/// The field files of a moulding and their series: per file a uniform
/// temperature, melt pressure (`pressure`) and crystallinity (`set`), every
/// 10 s.
fn moulding(name: &str, states: &[[f64; 3]]) -> std::path::PathBuf {
    use foehncraft_mesh::generate::{BoxSpec, Kind};
    use foehncraft_mesh::vtkhdf::{self, CellField};
    let dir =
        std::env::temp_dir().join(format!("foehncraft-growing-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut spec = BoxSpec::new(Kind::Hex, 3, [4, 4, 4]);
    spec.upper = [0.1, 0.05, 0.05];
    let mesh = spec.generate().unwrap();
    let mut entries = Vec::new();
    for (i, state) in states.iter().enumerate() {
        let file = format!("fields_{:06}.vtkhdf", i + 1);
        let values = state.map(|v| vec![v; mesh.n_cells]);
        let fields: Vec<CellField> = ["temperature", "pressure", "set"]
            .iter()
            .zip(&values)
            .map(|(name, values)| CellField { name, values })
            .collect();
        vtkhdf::write(dir.join(&file), &mesh, &fields).unwrap();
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

/// The bar as a slice of a strand (stage R3): it travels through the steady
/// temperature of one field file, 900 K at the top and 600 K less per
/// metre, and is held at its ends. Without creep its stress is that of the
/// bar above; with creep it follows σ̇ = E (α |Ṫ| − ε̇(σ, T)).
#[test]
fn a_slice_of_a_strand_cools_as_it_travels() {
    use foehncraft_mesh::generate::{BoxSpec, Kind};
    use foehncraft_mesh::vtkhdf::{self, CellField};
    use foehncraft_structure::case::{Case, run};
    let dir = std::env::temp_dir().join(format!("foehncraft-strand-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut spec = BoxSpec::new(Kind::Hex, 3, [40, 8, 1]);
    // the axis is x, the radius y: far enough for the corner of the bar
    spec.upper = [1.0, 0.08, 0.01];
    let mesh = spec.generate().unwrap();
    let geo = foehncraft_mesh::Geometry::compute(&mesh);
    let values: Vec<f64> = (geo.cell_centroid.iter())
        .map(|x| 900.0 - 600.0 * x[0])
        .collect();
    let file = dir.join("fields.vtkhdf");
    let name = "temperature";
    vtkhdf::write(
        &file,
        &mesh,
        &[CellField {
            name,
            values: &values,
        }],
    )
    .unwrap();
    // 0.5 m in 500 s: from 870 to 570 K
    let more = "offset = [0.05, 0.0, 0.0]\nstrand = { velocity = [0.001, 0.0, 0.0], \
                time = 500.0, steps = 500, axis = \"x\" }";
    let text = block_case(&file, true, more).replace("initial = 900.0\n", "");
    let [e, a, y, h] = [50e9, 2e-5, 60e6, 2e9];
    let out = run(&Case::from_toml(&text).unwrap()).unwrap();
    let s = out.solidified.as_ref().unwrap();
    let exact = f64::min(e * a * 230.0, (y + h * a * 230.0) / (1.0 + h / e));
    for (stress, _, _) in &s.states.last().unwrap().nodes {
        assert!((stress[0] / exact - 1.0).abs() < 1e-6, "{stress:?} {exact}");
    }
    assert_eq!(s.rows.last().unwrap().time, 500.0);

    let creep = "creep = { law = \"garofalo\", rate = 1.0e7, stress = 20.0e6, exponent = 4.0, \
                 activation_energy = 1.4e5 }\nsolidus";
    let text = text
        .replace("solidus", creep)
        .replace("yield_stress = [[293.0, 60e6]]\n", "");
    let out = run(&Case::from_toml(&text).unwrap()).unwrap();
    let s = out.solidified.as_ref().unwrap();
    // the same by itself with much smaller steps: 0.6 K/s from 800 K on
    let (mut stress, mut t, dt) = (0.0f64, 800.0, 1e-3);
    while t > 570.0 {
        let rate = 1.0e7 * (-1.4e5f64 / (8.314_462_618 * t)).exp() * (stress / 20e6).sinh().powi(4);
        stress += dt * e * (a * 0.6 - rate);
        t -= 0.6 * dt;
    }
    let got = s.states.last().unwrap().nodes[0].0[0];
    assert!((got / stress - 1.0).abs() < 5e-3, "{got} {stress}");
    assert!(got < 0.8 * e * a * 230.0, "it creeps: {got}");

    // free, from a place above the metal level: it shrinks from where it
    // set, with the mean expansion at its temperature
    let more = "offset = [-0.45, 0.0, 0.0]\nstrand = { velocity = [0.001, 0.0, 0.0], \
                time = 1000.0, steps = 1000, axis = \"x\" }";
    let text = block_case(&file, false, more)
        .replace("initial = 900.0\n", "")
        .replace(
            "solidus",
            "expansion_curve = [[300.0, 1.8e-5], [900.0, 2.4e-5]]\nsolidus",
        );
    let out = run(&Case::from_toml(&text).unwrap()).unwrap();
    let last = out.solidified.as_ref().unwrap().states.last().unwrap();
    assert!(last.nodes.iter().all(|n| von_mises(&n.0) < 1.0));
    let exact = -(1.8e-5 + 0.6e-5 * 270.0 / 600.0) * 230.0 * 0.1;
    let u = last.since_set[out.built.points["end"]][0];
    assert!((u / exact - 1.0).abs() < 5e-3, "{u} {exact}");
    let _ = std::fs::remove_dir_all(&dir);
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
/// A block that sets in its mould when its crystallinity passes a
/// threshold between two field files: it is born at the melt pressure and
/// the temperature of that moment, and when the mould lets go and it has
/// cooled it is free of stress and larger by (1 − 2ν) p_s / E than its
/// cooling α (T_end − T_s) alone leaves it.
#[test]
fn a_moulded_block_keeps_the_pressure_it_set_at() {
    use foehncraft_structure::case::{Case, run};
    // temperature, absolute melt pressure, crystallinity
    let series = moulding(
        "moulded",
        &[
            [500.0, 60.1e6, 0.0],
            [460.0, 40.1e6, 0.1],
            [400.0, 30.1e6, 0.5],
            [380.0, 0.1e6, 0.5],
        ],
    );
    let (young, nu, alpha) = (2.0e9, 0.35, 8.0e-5);
    let text = format!(
        r#"
[materials.polymer]
young = {young}
poisson = {nu}
density = 1000.0
expansion = {alpha}
[[solids]]
name = "b"
material = "polymer"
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
[solidification]
series = '{}'
pressure = "pressure"
pressure_reference = 0.1e6
set_field = "set"
set_above = 0.2
steps_per_file = 3
cool_to = 300.0
cool_steps = 2
tolerance = 1e-10
held = [
    {{ part = "b", surface = "xmax", fix = ["ux"] }},
    {{ part = "b", surface = "ymax", fix = ["uy"] }},
    {{ part = "b", surface = "zmax", fix = ["uz"] }},
]
[points]
end = [0.1, 0.05, 0.05]
"#,
        series.display()
    );
    let out = run(&Case::from_toml(&text).unwrap()).unwrap();
    let s = out.solidified.as_ref().unwrap();
    // the crystallinity passes 0.2 a quarter of the way from the second
    // file to the third
    let (p_s, t_s) = (40e6 - 0.25 * 10e6, 460.0 - 0.25 * 60.0);
    let last = s.states.last().unwrap();
    assert!(!last.held);
    for (n, (stress, _, solid)) in last.nodes.iter().enumerate() {
        assert_eq!(*solid, 1.0);
        assert!(stress.iter().all(|v| v.abs() < 1e-6 * p_s), "{stress:?}");
        assert!((last.born[n] / p_s - 1.0).abs() < 1e-9, "{}", last.born[n]);
        assert!((last.set_temperature[n] - t_s).abs() < 1e-9);
    }
    let strain = alpha * (300.0 - t_s) + (1.0 - 2.0 * nu) * p_s / young;
    let j = out.to_json("moulded");
    let u = &j["solidification"]["points"]["end"]["displacement"];
    for (d, size) in [0.1, 0.05, 0.05].iter().enumerate() {
        assert!((u[d].as_f64().unwrap() / (strain * size) - 1.0).abs() < 1e-8);
    }
    let _ = std::fs::remove_dir_all(series.parent().unwrap());
}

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
        // stage R2: a release without anything held, a rule for "set" that
        // starts before the first file, a cooling time below zero, a
        // relaxation time of zero, a held surface that is not there
        ("tolerance = 1e-10", "release = 5.0"),
        ("tolerance = 1e-10", "set_field = \"temperature\""),
        ("tolerance = 1e-10", "cool_time = -1.0"),
        (
            "solidus = 800.0",
            "solidus = 800.0\nrelaxation_time = [[300.0, 0.0]]",
        ),
        // stage R3: a creep law without a stress, a hardening below zero
        (
            "solidus = 800.0",
            "solidus = 800.0\ncreep = { rate = 1.0, stress = 0.0, exponent = 3.0 }",
        ),
        (
            "solidus = 800.0",
            "solidus = 800.0\nhardening_curve = [[300.0, -1.0]]",
        ),
        // and a slice of a strand that takes no time
        (
            "tolerance = 1e-10",
            "strand = { velocity = [0.0, 0.0, 0.0], time = 0.0, steps = 1 }",
        ),
        (
            "tolerance = 1e-10",
            "held = [{ part = \"b\", surface = \"no\", fix = [\"ux\"] }]",
        ),
    ] {
        assert!(base.contains(a), "{a}");
        let e = Case::from_toml(&base.replacen(a, b, 1)).and_then(|c| run(&c).map(|_| ()));
        assert_eq!(e.err().map(|e| e.code), Some("STR001"), "{a} -> {b}");
    }
    let _ = std::fs::remove_dir_all(series.parent().unwrap());
}
