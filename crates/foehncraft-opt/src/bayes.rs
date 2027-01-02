//! Bayesian optimisation: the next design where a statistical model of the
//! evaluated ones expects the largest improvement.
//!
//! - **Model.** Kriging with a constant mean (Jones, Schonlau and Welch
//!   1998, "Efficient global optimization of expensive black-box
//!   functions", J. Global Optim. 13): a Gaussian process with the Matérn
//!   5/2 correlation, one length per parameter, and a small noise share for
//!   flow runs that are not exactly smooth. The lengths and the noise are
//!   those of the largest likelihood; mean and variance follow in closed
//!   form.
//! - **Next design.** The largest expected improvement over the best value,
//!   in closed form (the same paper).
//! - **Several at once.** The "constant liar" of Ginsbourger, Le Riche and
//!   Carraro (2010, "Kriging is well-suited to parallelize optimization"):
//!   a proposed design counts as evaluated with the best value so far until
//!   its run is in.
//! - **Two or more targets.** One weighted sum of them at a time with the
//!   augmented Chebyshev form and a weight drawn anew for every proposal
//!   (Knowles 2006, "ParEGO", IEEE Trans. Evol. Comput. 10 (1)), so there
//!   is only ever one model.
//!
//! Designs live in the unit box, every objective is minimised.

/// Weight of the plain sum in the augmented Chebyshev form.
const AUGMENT: f64 = 0.05;
/// Bounds of the logarithm of the lengths (in box widths).
const LENGTH: (f64, f64) = (-3.0, 2.3);
/// Bounds of the logarithm of the noise share of the variance.
const NOISE: (f64, f64) = (-18.4, -3.0);

/// A fitted model of one value over the unit box.
#[derive(Debug, Clone)]
pub struct Kriging {
    x: Vec<Vec<f64>>,
    length: Vec<f64>,
    noise: f64,
    mean: f64,
    variance: f64,
    /// Lower triangle of the Cholesky factor of the correlation matrix.
    factor: Vec<Vec<f64>>,
    /// C⁻¹ (y − mean).
    weights: Vec<f64>,
    /// C⁻¹ 1 and 1ᵀ C⁻¹ 1.
    ones: Vec<f64>,
    ones_sum: f64,
    likelihood: f64,
}

fn correlation(a: &[f64], b: &[f64], length: &[f64]) -> f64 {
    let r2: f64 = a
        .iter()
        .zip(b)
        .zip(length)
        .map(|((x, y), l)| ((x - y) / l).powi(2))
        .sum();
    let s = (5.0 * r2).sqrt();
    (1.0 + s + s * s / 3.0) * (-s).exp()
}

fn forward(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let mut x = b.to_vec();
    for i in 0..x.len() {
        let s: f64 = (0..i).map(|k| l[i][k] * x[k]).sum();
        x[i] = (x[i] - s) / l[i][i];
    }
    x
}

fn backward(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut x = b.to_vec();
    for i in (0..n).rev() {
        let s: f64 = (i + 1..n).map(|k| l[k][i] * x[k]).sum();
        x[i] = (x[i] - s) / l[i][i];
    }
    x
}

impl Kriging {
    /// The model with given logarithms of the lengths and, last, of the
    /// noise share; `None` when the matrix is not positive definite.
    fn with(x: &[Vec<f64>], y: &[f64], p: &[f64]) -> Option<Self> {
        let n = x.len();
        let d = p.len() - 1;
        let length: Vec<f64> = p[..d].iter().map(|v| v.exp()).collect();
        let noise = p[d].exp();
        let mut l = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in 0..=i {
                let c = correlation(&x[i], &x[j], &length) + if i == j { noise } else { 0.0 };
                let s: f64 = (0..j).map(|k| l[i][k] * l[j][k]).sum();
                if i == j {
                    let q = c - s;
                    if q <= 1e-13 {
                        return None;
                    }
                    l[i][i] = q.sqrt();
                } else {
                    l[i][j] = (c - s) / l[j][j];
                }
            }
        }
        let ones = backward(&l, &forward(&l, &vec![1.0; n]));
        let ones_sum: f64 = ones.iter().sum();
        let mean = ones.iter().zip(y).map(|(a, b)| a * b).sum::<f64>() / ones_sum;
        let r: Vec<f64> = y.iter().map(|v| v - mean).collect();
        let weights = backward(&l, &forward(&l, &r));
        let variance =
            (r.iter().zip(&weights).map(|(a, b)| a * b).sum::<f64>() / n as f64).max(1e-300);
        let logdet: f64 = (0..n).map(|i| l[i][i].ln()).sum::<f64>() * 2.0;
        Some(Self {
            x: x.to_vec(),
            length,
            noise,
            mean,
            variance,
            factor: l,
            weights,
            ones,
            ones_sum,
            likelihood: -0.5 * (n as f64 * variance.ln() + logdet),
        })
    }

    /// The model of the largest likelihood for the values `y` at the
    /// designs `x`; `None` with fewer than three designs or without any
    /// difference between the values.
    pub fn fit(x: &[Vec<f64>], y: &[f64], uniform: &mut dyn FnMut() -> f64) -> Option<Self> {
        let d = x.first()?.len();
        let spread = y.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - y.iter().copied().fold(f64::INFINITY, f64::min);
        if x.len() < 3 || spread <= 0.0 || !spread.is_finite() {
            return None;
        }
        let clip = |p: &[f64]| -> Vec<f64> {
            (0..=d)
                .map(|i| {
                    let (lo, hi) = if i < d { LENGTH } else { NOISE };
                    p[i].clamp(lo, hi)
                })
                .collect()
        };
        let cost = |p: &[f64]| {
            let inside = clip(p);
            let out: f64 = p.iter().zip(&inside).map(|(a, b)| (a - b).powi(2)).sum();
            Self::with(x, y, &inside).map_or(1e30, |m| -m.likelihood) + out
        };
        let mut best: Option<(f64, Vec<f64>)> = None;
        for start in 0..4 {
            let p0: Vec<f64> = (0..=d)
                .map(|i| match (start, i < d) {
                    (0, true) => 0.0,
                    (0, false) => -9.0,
                    (_, true) => -1.5 + 2.5 * uniform(),
                    (_, false) => -16.0 + 10.0 * uniform(),
                })
                .collect();
            let (p, c) = simplex(&cost, &p0, 0.7, 60 * (d + 1));
            if best.as_ref().is_none_or(|(b, _)| c < *b) {
                best = Some((c, p));
            }
        }
        Self::with(x, y, &clip(&best?.1))
    }

    /// The expected value at `x` and its standard deviation.
    pub fn predict(&self, x: &[f64]) -> (f64, f64) {
        let c: Vec<f64> = self
            .x
            .iter()
            .map(|p| correlation(p, x, &self.length))
            .collect();
        let value = self.mean + c.iter().zip(&self.weights).map(|(a, b)| a * b).sum::<f64>();
        let t = forward(&self.factor, &c);
        let explained: f64 = t.iter().map(|v| v * v).sum();
        let u = 1.0 - c.iter().zip(&self.ones).map(|(a, b)| a * b).sum::<f64>();
        let s2 = self.variance * (1.0 - explained + u * u / self.ones_sum);
        (value, s2.max(0.0).sqrt())
    }

    /// The length of every parameter in box widths: a short one is a
    /// parameter the value depends on strongly.
    pub fn lengths(&self) -> &[f64] {
        &self.length
    }

    /// The error of the model where it does not know the answer: the root
    /// mean square of the prediction of every design from the others
    /// (Dubrule 1983, mean and lengths kept), over the standard deviation
    /// of the values. Near 0 the model predicts, near 1 it knows nothing.
    pub fn cross_error(&self, y: &[f64]) -> f64 {
        let n = y.len();
        let mut sum = 0.0;
        for i in 0..n {
            let mut e = vec![0.0; n];
            e[i] = 1.0;
            let diag = backward(&self.factor, &forward(&self.factor, &e))[i];
            sum += (self.weights[i] / diag).powi(2);
        }
        let m = y.iter().sum::<f64>() / n as f64;
        let var: f64 = y.iter().map(|v| (v - m).powi(2)).sum();
        (sum / var).sqrt()
    }

    /// The noise share of the variance.
    pub fn noise(&self) -> f64 {
        self.noise
    }
}

/// The distribution function of the standard normal distribution: the
/// series of the error function near 0, its continued fraction beyond 2.
fn normal_cdf(z: f64) -> f64 {
    let t = z.abs() / std::f64::consts::SQRT_2;
    let erfc = if t < 2.0 {
        let (mut term, mut sum) = (t, t);
        for k in 1..80 {
            term *= -t * t / f64::from(k);
            sum += term / f64::from(2 * k + 1);
        }
        1.0 - sum * 2.0 / std::f64::consts::PI.sqrt()
    } else {
        let mut f = 0.0;
        for k in (1..60).rev() {
            f = 0.5 * f64::from(k) / (t + f);
        }
        (-t * t).exp() / ((t + f) * std::f64::consts::PI.sqrt())
    };
    if z > 0.0 {
        1.0 - 0.5 * erfc
    } else {
        0.5 * erfc
    }
}

/// Expected improvement over `best` of a value with the mean `m` and the
/// standard deviation `s`.
pub fn expected_improvement(best: f64, m: f64, s: f64) -> f64 {
    if s <= 0.0 {
        return (best - m).max(0.0);
    }
    let z = (best - m) / s;
    let pdf = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
    ((best - m) * normal_cdf(z) + s * pdf).max(0.0)
}

/// The simplex search of Nelder and Mead (1965) from `start` with edges of
/// `size`, `evaluations` at most: the best point and its value.
fn simplex(
    f: &dyn Fn(&[f64]) -> f64,
    start: &[f64],
    size: f64,
    evaluations: usize,
) -> (Vec<f64>, f64) {
    let n = start.len();
    let mut s: Vec<(Vec<f64>, f64)> = (0..=n)
        .map(|i| {
            let mut p = start.to_vec();
            if i > 0 {
                p[i - 1] += size;
            }
            let v = f(&p);
            (p, v)
        })
        .collect();
    let mut used = n + 1;
    while used < evaluations {
        s.sort_by(|a, b| a.1.total_cmp(&b.1));
        if (s[n].1 - s[0].1).abs() <= 1e-10 * (s[0].1.abs() + 1e-300) {
            break;
        }
        let centre: Vec<f64> = (0..n)
            .map(|k| s[..n].iter().map(|p| p.0[k]).sum::<f64>() / n as f64)
            .collect();
        let at = |t: f64| -> Vec<f64> {
            centre
                .iter()
                .zip(&s[n].0)
                .map(|(c, w)| c + t * (w - c))
                .collect()
        };
        let reflected = at(-1.0);
        let fr = f(&reflected);
        used += 1;
        let next = if fr < s[0].1 {
            let far = at(-2.0);
            let fe = f(&far);
            used += 1;
            if fe < fr { (far, fe) } else { (reflected, fr) }
        } else if fr < s[n - 1].1 {
            (reflected, fr)
        } else {
            let near = at(if fr < s[n].1 { -0.5 } else { 0.5 });
            let fc = f(&near);
            used += 1;
            if fc >= fr.min(s[n].1) {
                let first = s[0].0.clone();
                for p in s.iter_mut().skip(1) {
                    for (x, b) in p.0.iter_mut().zip(&first) {
                        *x = b + 0.5 * (*x - b);
                    }
                    p.1 = f(&p.0);
                }
                used += n;
                continue;
            }
            (near, fc)
        };
        s[n] = next;
    }
    s.sort_by(|a, b| a.1.total_cmp(&b.1));
    s.swap_remove(0)
}

/// The values of `objectives` (one row per design) as one number each: the
/// objective itself when there is one, else the augmented Chebyshev form
/// with the weights `w` over the ranges of the objectives.
pub fn combined(objectives: &[Vec<f64>], w: &[f64]) -> Vec<f64> {
    if w.len() == 1 {
        return objectives.iter().map(|o| o[0]).collect();
    }
    let range: Vec<(f64, f64)> = (0..w.len())
        .map(|k| {
            objectives
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), o| {
                    (l.min(o[k]), h.max(o[k]))
                })
        })
        .collect();
    objectives
        .iter()
        .map(|o| {
            let part: Vec<f64> = (0..w.len())
                .map(|k| w[k] * (o[k] - range[k].0) / (range[k].1 - range[k].0).max(1e-300))
                .collect();
            part.iter().copied().fold(0.0, f64::max) + AUGMENT * part.iter().sum::<f64>()
        })
        .collect()
}

/// `count` designs where the largest improvement is expected, from the
/// evaluated `designs` and their `objectives`. `None` where no model can be
/// made (fewer than three designs, or all alike).
pub fn proposals(
    designs: &[Vec<f64>],
    objectives: &[Vec<f64>],
    count: usize,
    uniform: &mut dyn FnMut() -> f64,
) -> Option<Vec<Vec<f64>>> {
    let n = designs.first()?.len();
    let m = objectives.first()?.len();
    let mut x = designs.to_vec();
    let mut lies: Vec<usize> = Vec::new(); // the design whose objectives a proposal borrows
    let mut out = Vec::new();
    for _ in 0..count {
        // weights from the flat distribution on the simplex
        let raw: Vec<f64> = (0..m).map(|_| -(uniform().max(1e-300)).ln()).collect();
        let total: f64 = raw.iter().sum();
        let w: Vec<f64> = if m == 1 {
            vec![1.0]
        } else {
            raw.iter().map(|r| r / total).collect()
        };
        let known = combined(objectives, &w);
        let best_at = (0..known.len()).min_by(|&a, &b| known[a].total_cmp(&known[b]))?;
        let best = known[best_at];
        let mut y = known.clone();
        y.extend(lies.iter().map(|_| best));
        let model = Kriging::fit(&x, &y, uniform)?;
        let clip = |p: &[f64]| -> Vec<f64> { p.iter().map(|v| v.clamp(0.0, 1.0)).collect() };
        let gain = |p: &[f64]| {
            let q = clip(p);
            let (v, s) = model.predict(&q);
            let out: f64 = p.iter().zip(&q).map(|(a, b)| (a - b).powi(2)).sum();
            -expected_improvement(best, v, s) * (1.0 - out.min(1.0))
        };
        // over the whole box, and close to the best designs
        let mut order: Vec<usize> = (0..known.len()).collect();
        order.sort_by(|&a, &b| known[a].total_cmp(&known[b]));
        let mut tries: Vec<(f64, Vec<f64>)> = (0..2000 + 200 * n)
            .map(|i| {
                let p: Vec<f64> = if i % 2 == 0 {
                    (0..n).map(|_| uniform()).collect()
                } else {
                    let near = &designs[order[(i / 2) % order.len().min(4)]];
                    let reach = 0.3 * uniform() * uniform();
                    let q: Vec<f64> = near
                        .iter()
                        .map(|v| v + reach * (2.0 * uniform() - 1.0))
                        .collect();
                    clip(&q)
                };
                (gain(&p), p)
            })
            .collect();
        tries.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (p, _) = tries
            .iter()
            .take(6)
            .map(|(_, p)| simplex(&gain, p, 0.03, 80 * n))
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        let mut p = clip(&p);
        // no gain expected anywhere: the design the model knows least about
        let near = |p: &[f64]| {
            x.iter()
                .map(|q| {
                    p.iter()
                        .zip(q)
                        .map(|(a, b)| (a - b).powi(2))
                        .sum::<f64>()
                        .sqrt()
                })
                .fold(f64::INFINITY, f64::min)
        };
        if near(&p) < 1e-6 {
            p = tries
                .iter()
                .map(|t| &t.1)
                .max_by(|a, b| model.predict(a).1.total_cmp(&model.predict(b).1))?
                .clone();
        }
        x.push(p.clone());
        lies.push(best_at);
        out.push(p);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::sequence;

    #[test]
    fn the_normal_distribution_is_right() {
        for (z, p) in [
            (0.0, 0.5),
            (1.0, 0.841_344_746_068_543),
            (-1.96, 0.024_997_895_148_220),
            (3.0, 0.998_650_101_968_370),
            (-5.0, 2.866_515_718_791_94e-7),
        ] {
            assert!((normal_cdf(z) / p - 1.0).abs() < 1e-10, "{z}");
        }
        // no uncertainty: the plain gain; at the best value s φ(0)
        assert_eq!(expected_improvement(2.0, 1.5, 0.0), 0.5);
        assert!((expected_improvement(1.0, 1.0, 1.0) - 0.398_942_280_401_433).abs() < 1e-12);
    }

    #[test]
    fn the_model_meets_its_points_and_predicts_between_them() {
        let f = |x: &[f64]| (3.0 * x[0]).sin() + x[1] * x[1];
        let mut u = sequence(5);
        let x: Vec<Vec<f64>> = (0..30).map(|_| vec![u(), u(), u()]).collect();
        let y: Vec<f64> = x.iter().map(|p| f(p)).collect();
        let m = Kriging::fit(&x, &y, &mut u).unwrap();
        for (p, v) in x.iter().zip(&y) {
            assert!((m.predict(p).0 - v).abs() < 1e-2);
        }
        let worst = (0..50)
            .map(|_| {
                let p = vec![0.1 + 0.8 * u(), 0.1 + 0.8 * u(), u()];
                (m.predict(&p).0 - f(&p)).abs()
            })
            .fold(0.0, f64::max);
        assert!(worst < 0.1, "{worst}");
        // the third parameter does nothing: its length is the longest
        let l = m.lengths();
        assert!(l[2] > 2.0 * l[0] && l[2] > 2.0 * l[1], "{l:?}");
        assert!(m.cross_error(&y) < 0.1, "{}", m.cross_error(&y));
    }

    #[test]
    fn the_hartmann_function_is_minimised_in_few_evaluations() {
        // Hartmann's function of three parameters, least value −3.86278
        let a = [
            [3.0, 10.0, 30.0],
            [0.1, 10.0, 35.0],
            [3.0, 10.0, 30.0],
            [0.1, 10.0, 35.0],
        ];
        let p = [
            [0.3689, 0.1170, 0.2673],
            [0.4699, 0.4387, 0.7470],
            [0.1091, 0.8732, 0.5547],
            [0.0381, 0.5743, 0.8828],
        ];
        let c = [1.0, 1.2, 3.0, 3.2];
        let f = |x: &[f64]| {
            -(0..4)
                .map(|i| {
                    c[i] * (-(0..3)
                        .map(|j| a[i][j] * (x[j] - p[i][j]).powi(2))
                        .sum::<f64>())
                    .exp()
                })
                .sum::<f64>()
        };
        let mut u = sequence(2);
        let mut x = crate::sobol::points(3, 0, 10, &mut u).unwrap();
        let mut y: Vec<Vec<f64>> = x.iter().map(|d| vec![f(d)]).collect();
        for _ in 0..10 {
            let new = proposals(&x, &y, 2, &mut u).unwrap();
            y.extend(new.iter().map(|d| vec![f(d)]));
            x.extend(new);
        }
        let best = y.iter().map(|v| v[0]).fold(f64::INFINITY, f64::min);
        assert!(best < -3.8, "{best}");
    }

    #[test]
    fn two_targets_give_designs_along_the_trade_off() {
        // the front is the line between (0.2, 0.5) and (0.8, 0.5)
        let f = |x: &[f64]| {
            let d = |a: f64| (x[0] - a).powi(2) + (x[1] - 0.5).powi(2);
            vec![d(0.2), d(0.8)]
        };
        let mut u = sequence(8);
        let mut x = crate::sobol::points(2, 0, 8, &mut u).unwrap();
        let mut y: Vec<Vec<f64>> = x.iter().map(|d| f(d)).collect();
        for _ in 0..8 {
            let new = proposals(&x, &y, 2, &mut u).unwrap();
            y.extend(new.iter().map(|d| f(d)));
            x.extend(new);
        }
        let front = crate::pareto::front(&y);
        let on: Vec<f64> = front.iter().map(|&i| x[i][0]).collect();
        let near = front
            .iter()
            .filter(|&&i| (x[i][1] - 0.5).abs() < 0.1)
            .count();
        assert!(near >= 5, "{on:?}");
        let (lo, hi) = (on[0].min(on[on.len() - 1]), on[0].max(on[on.len() - 1]));
        assert!(lo < 0.35 && hi > 0.65, "{on:?}");
        assert!(proposals(&x[..2], &y[..2], 1, &mut u).is_none());
    }
}
