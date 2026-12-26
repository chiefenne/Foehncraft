//! What the passes of a coupling show about the flow around a structure, as
//! a stiffness that its contact solve can take in.
//!
//! In a pass the structure moves under the force of the flow for a wall that
//! is somewhere else. A light structure in a liquid then goes many times too
//! far, and where it may touch a plane it hits nodes that it would never
//! reach: the next pass sees another set of contacts, and the passes do not
//! agree. The flow answers a change of the wall's displacement with a force
//! against it, f(x + Δx) ≈ f(x) − A Δx, mostly the added mass over β Δt²; A
//! is symmetric and not negative for an inviscid incompressible fluid. With A
//! in the structure's own equations the pass goes about as far as the
//! coupled system does, and the contact is solved for the right inertia. The
//! fixed point is the same: A (x − x̃) vanishes there. (The Robin–Neumann
//! coupling of Badia, Nobile & Vergara 2008, *J. Comput. Phys.* 227, with a
//! learnt operator in place of a chosen one.)
//!
//! A is not known, but every two passes give a pair Δx, −Δf = A Δx. On the
//! orthonormal basis Q of the Δx the pairs give Y = A Q. For a symmetric A,
//! A ≈ Y (QᵀY)⁻¹ Yᵀ = B Bᵀ is exact for all of them and never larger than A
//! (the Nyström approximation), so it also holds the structure back in
//! directions that no pass has tried. What a real flow adds to it, the
//! resistance of a narrow gap for example, is not symmetric; the rest
//! (Y − B BᵀQ) Qᵀ makes the model exact for all pairs again, as the secants
//! of the quasi-Newton coupling are. A pair that is nearly a combination of
//! those before it is left out.

use crate::iqn::Kept;

/// A matrix U Vᵀ of low rank by its columns.
#[derive(Debug, Clone, Default)]
pub struct LowRank {
    /// U.
    pub u: Vec<Vec<f64>>,
    /// V.
    pub v: Vec<Vec<f64>>,
}

impl LowRank {
    /// No column: nothing is known.
    pub fn is_empty(&self) -> bool {
        self.u.is_empty()
    }

    /// y += c U Vᵀ x.
    pub fn add(&self, c: f64, x: &[f64], y: &mut [f64]) {
        for (u, v) in self.u.iter().zip(&self.v) {
            let s = c * dot(v, x);
            y.iter_mut().zip(u).for_each(|(y, u)| *y += s * u);
        }
    }

    /// xᵀ U Vᵀ x.
    pub fn energy(&self, x: &[f64]) -> f64 {
        let pairs = self.u.iter().zip(&self.v);
        pairs.map(|(u, v)| dot(u, x) * dot(v, x)).sum()
    }
}

/// The pairs Δx, −Δf of the passes of a coupling.
#[derive(Debug, Clone, Default)]
pub struct Learnt {
    /// Time steps whose pairs are kept.
    pub reuse: usize,
    /// Those of the steps before, newest step first.
    past: Kept,
    /// Those of this step.
    now: Vec<(Vec<f64>, Vec<f64>)>,
    /// The pass before: x and f.
    last: Option<(Vec<f64>, Vec<f64>)>,
}

/// A pair is new when this part of its Δx is orthogonal to the longer ones.
const NEW: f64 = 1e-3;
/// The smallest stiffness kept, over the largest.
const SOFTEST: f64 = 1e-6;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn minus(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

impl Learnt {
    /// Keeps the pairs of `reuse` steps.
    pub fn new(reuse: usize) -> Self {
        Self {
            reuse,
            ..Self::default()
        }
    }

    /// A pass: the force `f` of the flow for the wall at `x`.
    pub fn see(&mut self, x: &[f64], f: &[f64]) {
        if let Some((x0, f0)) = &self.last {
            let dx = minus(x, x0);
            if dx.iter().any(|v| *v != 0.0) {
                self.now.insert(0, (dx, minus(f0, f)));
            }
        }
        self.last = Some((x.to_vec(), f.to_vec()));
    }

    /// The model of A (empty before the second pass).
    pub fn model(&self) -> LowRank {
        // the newest step first (A follows the shape of the flow), in a step
        // the longest first and none that is much shorter: the least part of
        // round-off and of the tolerance of the flow
        let mut pairs: Vec<(f64, &Vec<f64>, &Vec<f64>)> = Vec::new();
        for step in std::iter::once(&self.now).chain(&self.past) {
            let mut of: Vec<_> = step
                .iter()
                .map(|(dx, df)| (dot(dx, dx).sqrt(), dx, df))
                .filter(|p| p.0.is_finite() && p.0 > 0.0)
                .collect();
            of.sort_by(|a, b| b.0.total_cmp(&a.0));
            let longest = of.first().map_or(0.0, |p| p.0);
            of.retain(|p| p.0 >= NEW * longest);
            pairs.extend(of);
        }
        let (mut q, mut y): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
        for (length, dx, df) in pairs {
            let (mut p, mut a) = ((*dx).clone(), (*df).clone());
            for (e, ae) in q.iter().zip(&y) {
                let c = dot(e, &p);
                for i in 0..p.len() {
                    p[i] -= c * e[i];
                    a[i] -= c * ae[i];
                }
            }
            let rest = dot(&p, &p).sqrt();
            if rest <= NEW * length {
                continue;
            }
            p.iter_mut().chain(a.iter_mut()).for_each(|v| *v /= rest);
            q.push(p);
            y.push(a);
        }
        let k = q.len();
        // the symmetric part of QᵀY
        let mut c = vec![0.0; k * k];
        for i in 0..k {
            for j in 0..k {
                c[i * k + j] = 0.5 * (dot(&q[i], &y[j]) + dot(&q[j], &y[i]));
            }
        }
        let (values, vectors) = eigen(c, k);
        let most = values.iter().fold(0.0f64, |a, b| a.max(*b));
        let b: Vec<Vec<f64>> = (0..k)
            .filter(|&e| values[e] > SOFTEST * most)
            .map(|e| {
                let s = 1.0 / values[e].sqrt();
                let mut b = vec![0.0; y[0].len()];
                for (j, yj) in y.iter().enumerate() {
                    let w = s * vectors[j * k + e];
                    b.iter_mut().zip(yj).for_each(|(b, y)| *b += w * y);
                }
                b
            })
            .collect();
        // the rest (Y − B BᵀQ) Qᵀ
        for (q, y) in q.iter().zip(&mut y) {
            for b in &b {
                let c = dot(b, q);
                y.iter_mut().zip(b).for_each(|(y, b)| *y -= c * b);
            }
        }
        LowRank {
            u: b.iter().cloned().chain(y).collect(),
            v: b.into_iter().chain(q).collect(),
        }
    }

    /// The time step is done: its pairs join the kept ones.
    pub fn finish(&mut self) {
        let now = std::mem::take(&mut self.now);
        if !now.is_empty() {
            self.past.insert(0, now);
        }
        self.past.truncate(self.reuse);
        self.last = None;
    }

    /// Forgets every pair (another time step size).
    pub fn forget(&mut self) {
        *self = Self::new(self.reuse);
    }

    /// The pairs of the steps before (for a restart file).
    pub fn kept(&self) -> &Kept {
        &self.past
    }

    /// Takes the pairs back from a restart file.
    pub fn restore(&mut self, past: Kept) {
        self.forget();
        self.past = past;
    }
}

/// The eigenvalues and the eigenvectors (columns) of the symmetric `a` of
/// order `n`, by the cyclic Jacobi method (Golub & Van Loan, *Matrix
/// Computations*, section 8.5).
fn eigen(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _ in 0..60 {
        let mut off = 0.0;
        let mut all = 0.0;
        for i in 0..n {
            for j in 0..n {
                let s = a[i * n + j] * a[i * n + j];
                all += s;
                off += if i == j { 0.0 } else { s };
            }
        }
        if off <= 1e-30 * all {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for i in 0..n {
                    let (x, y) = (a[i * n + p], a[i * n + q]);
                    (a[i * n + p], a[i * n + q]) = (c * x - s * y, s * x + c * y);
                }
                for i in 0..n {
                    let (x, y) = (a[p * n + i], a[q * n + i]);
                    (a[p * n + i], a[q * n + i]) = (c * x - s * y, s * x + c * y);
                }
                for i in 0..n {
                    let (x, y) = (v[i * n + p], v[i * n + q]);
                    (v[i * n + p], v[i * n + q]) = (c * x - s * y, s * x + c * y);
                }
            }
        }
    }
    ((0..n).map(|i| a[i * n + i]).collect(), v)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Five pairs give a model that is exact for every combination of them,
    /// for a symmetric A and for one that is not, also after the step is done
    /// and with a pair that brings nothing new. For the symmetric A it is
    /// nowhere larger than A.
    #[test]
    fn the_pairs_are_reproduced() {
        let n = 12;
        for skew in [0.0, 2.5] {
            let a = |x: &[f64]| -> Vec<f64> {
                (0..n)
                    .map(|i| {
                        let near = |j: usize| x.get(j).copied().unwrap_or(0.0);
                        let left = if i > 0 { x[i - 1] } else { 0.0 };
                        let far = skew * (x[0] - near(11) / (1 + i) as f64);
                        (3.0 + i as f64) * x[i] + 0.7 * (left + near(i + 1)) + far
                    })
                    .collect()
            };
            let place = |s: usize| -> Vec<f64> {
                (0..n)
                    .map(|i| ((1 + s) as f64 * 1.3 * (i + 1) as f64).sin() / (1 + s * s) as f64)
                    .collect()
            };
            let mut l = Learnt::new(3);
            for s in 0..6 {
                let x = place(s);
                let f: Vec<f64> = a(&x).iter().map(|v| 2.0 - v).collect();
                l.see(&x, &f);
                l.see(&x, &f);
                if s == 3 {
                    l.finish();
                    l.see(&x, &f);
                }
            }
            let model = l.model();
            assert_eq!(model.u.len(), 10);
            let dx = minus(&place(5), &place(1));
            let mut got = vec![0.0; n];
            model.add(1.0, &dx, &mut got);
            for (g, e) in got.iter().zip(&a(&dx)) {
                assert!((g - e).abs() < 1e-9, "{g} {e}");
            }
            if skew == 0.0 {
                let other: Vec<f64> = (0..n).map(|i| (0.3 + (i * i) as f64).cos()).collect();
                let (m, all) = (model.energy(&other), dot(&other, &a(&other)));
                assert!(m > 0.0 && m < all, "{m} {all}");
            }
        }
    }
}
