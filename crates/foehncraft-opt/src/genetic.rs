//! Offspring of real-valued designs: the operators of NSGA-II for real
//! parameters (Deb et al. 2002) with the simulated binary crossover of Deb
//! and Agrawal (1995) and the polynomial mutation of Deb and Goyal (1996).
//!
//! The caller evaluates the designs; [`offspring`] takes everything that
//! was evaluated so far, keeps the best as parents (the elitism of NSGA-II:
//! no good design is ever lost) and proposes the next ones. Designs live in
//! the unit box.

use crate::pareto;

/// Distribution index of the crossover (children near their parents).
const ETA_CROSSOVER: f64 = 15.0;
/// Distribution index of the mutation.
const ETA_MUTATION: f64 = 20.0;
/// Chance that two parents are crossed.
const CROSSOVER: f64 = 0.9;

/// The `size` best of the evaluated points, by rank and then by crowding
/// distance, with both values: the survivors of NSGA-II. With one objective
/// the rank is the order of the values.
pub fn survivors(objectives: &[Vec<f64>], size: usize) -> Vec<(usize, usize, f64)> {
    let rank = pareto::ranks(objectives);
    let crowd = pareto::crowding(objectives, &rank);
    let mut order: Vec<(usize, usize, f64)> = (0..objectives.len())
        .map(|i| (i, rank[i], crowd[i]))
        .collect();
    order.sort_by(|a, b| a.1.cmp(&b.1).then(b.2.total_cmp(&a.2)).then(a.0.cmp(&b.0)));
    order.truncate(size);
    order
}

fn tournament(pool: &[(usize, usize, f64)], uniform: &mut dyn FnMut() -> f64) -> usize {
    let n = pool.len();
    let mut pick = || ((uniform() * n as f64) as usize).min(n - 1);
    // the pool is sorted: the earlier member is the better one
    let (i, j) = (pick(), pick());
    pool[i.min(j)].0
}

/// `count` new designs from the evaluated `designs` and their `objectives`
/// (all minimised): parents by binary tournament among the `population`
/// best, crossed and mutated. Empty without evaluated designs.
pub fn offspring(
    designs: &[Vec<f64>],
    objectives: &[Vec<f64>],
    population: usize,
    count: usize,
    uniform: &mut dyn FnMut() -> f64,
) -> Vec<Vec<f64>> {
    let pool = survivors(objectives, population.max(2));
    let mut out: Vec<Vec<f64>> = Vec::with_capacity(count + 1);
    if pool.is_empty() {
        return out;
    }
    while out.len() < count {
        let a = &designs[tournament(&pool, uniform)];
        let b = &designs[tournament(&pool, uniform)];
        let (mut c, mut d) = (a.clone(), b.clone());
        if uniform() < CROSSOVER {
            for p in 0..c.len() {
                if uniform() < 0.5 {
                    (c[p], d[p]) = cross(a[p], b[p], uniform);
                }
            }
        }
        for child in [&mut c, &mut d] {
            let n = child.len() as f64;
            for x in child.iter_mut() {
                if uniform() < 1.0 / n {
                    *x = mutate(*x, uniform);
                }
            }
        }
        for child in [c, d] {
            // a copy of a known design would waste an evaluation
            let mut child = child;
            while designs.contains(&child) || out.contains(&child) {
                for x in &mut child {
                    *x = mutate(*x, uniform);
                }
            }
            if out.len() < count {
                out.push(child);
            }
        }
    }
    out
}

/// Simulated binary crossover of one parameter, bounded to [0, 1].
fn cross(a: f64, b: f64, uniform: &mut dyn FnMut() -> f64) -> (f64, f64) {
    let (lo, hi) = (a.min(b), a.max(b));
    if hi - lo < 1e-14 {
        return (a, b);
    }
    let u = uniform();
    let spread = |edge: f64| {
        let beta = 1.0 + 2.0 * edge / (hi - lo);
        let alpha = 2.0 - beta.powf(-(ETA_CROSSOVER + 1.0));
        if u <= 1.0 / alpha {
            (u * alpha).powf(1.0 / (ETA_CROSSOVER + 1.0))
        } else {
            (1.0 / (2.0 - u * alpha)).powf(1.0 / (ETA_CROSSOVER + 1.0))
        }
    };
    let (mid, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
    let c = (mid - spread(lo) * half).clamp(0.0, 1.0);
    let d = (mid + spread(1.0 - hi) * half).clamp(0.0, 1.0);
    if uniform() < 0.5 { (c, d) } else { (d, c) }
}

/// Polynomial mutation of one parameter, bounded to [0, 1].
fn mutate(x: f64, uniform: &mut dyn FnMut() -> f64) -> f64 {
    let u = uniform();
    let e = ETA_MUTATION + 1.0;
    let step = if u < 0.5 {
        (2.0 * u + (1.0 - 2.0 * u) * (1.0 - x).powf(e)).powf(1.0 / e) - 1.0
    } else {
        1.0 - (2.0 * (1.0 - u) + 2.0 * (u - 0.5) * x.powf(e)).powf(1.0 / e)
    };
    (x + step).clamp(0.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::sequence;

    #[test]
    fn a_bowl_is_found() {
        let f = |x: &[f64]| vec![x.iter().map(|v| (v - 0.3).powi(2)).sum::<f64>()];
        let mut u = sequence(3);
        let mut x: Vec<Vec<f64>> = (0..12).map(|_| (0..4).map(|_| u()).collect()).collect();
        let mut y: Vec<Vec<f64>> = x.iter().map(|d| f(d)).collect();
        let first = y.iter().map(|v| v[0]).fold(f64::INFINITY, f64::min);
        for _ in 0..40 {
            let new = offspring(&x, &y, 12, 12, &mut u);
            assert!(new.iter().flatten().all(|v| (0.0..=1.0).contains(v)));
            y.extend(new.iter().map(|d| f(d)));
            x.extend(new);
        }
        let best = y.iter().map(|v| v[0]).fold(f64::INFINITY, f64::min);
        assert!(best < 1e-3 && best < 0.05 * first, "{first} to {best}");
    }

    #[test]
    fn two_objectives_spread_over_the_front() {
        // Schaffer's problem: the front is x in [0.25, 0.75]
        let f = |x: &[f64]| vec![(x[0] - 0.25).powi(2), (x[0] - 0.75).powi(2)];
        let mut u = sequence(11);
        let mut x: Vec<Vec<f64>> = (0..16).map(|_| vec![u()]).collect();
        let mut y: Vec<Vec<f64>> = x.iter().map(|d| f(d)).collect();
        for _ in 0..15 {
            let new = offspring(&x, &y, 16, 16, &mut u);
            y.extend(new.iter().map(|d| f(d)));
            x.extend(new);
        }
        let s: Vec<f64> = survivors(&y, 16).iter().map(|s| x[s.0][0]).collect();
        assert!(s.iter().all(|v| (0.249..0.751).contains(v)), "{s:?}");
        let (lo, hi) = s
            .iter()
            .fold((1.0f64, 0.0f64), |(l, h), v| (l.min(*v), h.max(*v)));
        assert!(lo < 0.3 && hi > 0.7, "{lo} {hi}");
    }
}
