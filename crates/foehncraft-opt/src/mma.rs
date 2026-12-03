//! MMA and GCMMA: asymptote update, subproblem set-up and the outer and
//! inner loops.

use crate::dual::Sub;

/// The method of [`solve`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    /// One subproblem per iteration (Svanberg 1987).
    Mma,
    /// Inner iterations until the approximation is conservative (Svanberg 2002).
    Gcmma,
}

/// Settings of the optimiser.
#[derive(Clone, Debug)]
pub struct Options {
    /// Elastic penalty c_i of every constraint (default 1000, for functions
    /// of order one).
    pub c: f64,
    /// Largest change of x_j per iteration as a fraction of its range
    /// (default 0.5; a topology search takes 0.1 to 0.2).
    pub move_limit: f64,
    /// Most outer iterations of [`solve`].
    pub max_iterations: usize,
    /// Most inner iterations of GCMMA per outer iteration.
    pub max_inner: usize,
    /// [`solve`] stops when no x_j changes by more than this fraction of its range.
    pub tolerance: f64,
    /// MMA or GCMMA.
    pub method: Method,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            c: 1000.0,
            move_limit: 0.5,
            max_iterations: 200,
            max_inner: 15,
            tolerance: 1e-7,
            method: Method::Gcmma,
        }
    }
}

/// A problem for [`solve`]: n variables in [xmin, xmax], an objective and m
/// constraints f_i(x) ≤ 0.
pub trait Problem {
    /// The bounds x_min and x_max.
    fn bounds(&self) -> (Vec<f64>, Vec<f64>);
    /// Number of constraints.
    fn constraints(&self) -> usize;
    /// The objective and the constraints at `x`.
    fn evaluate(&mut self, x: &[f64]) -> (f64, Vec<f64>);
    /// The gradient of the objective and of every constraint at `x`.
    fn gradient(&mut self, x: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>);
}

/// The result of [`solve`].
#[derive(Clone, Debug)]
pub struct Outcome {
    /// The final iterate.
    pub x: Vec<f64>,
    /// The objective at `x`.
    pub objective: f64,
    /// The constraints at `x` (f_i ≤ 0 is feasible).
    pub constraints: Vec<f64>,
    /// Outer iterations done.
    pub iterations: usize,
    /// Function evaluations (inner iterations of GCMMA included).
    pub evaluations: usize,
    /// The change of x fell below `tolerance`.
    pub converged: bool,
}

const RHO_MIN: f64 = 1e-5;

/// The state of the moving asymptotes between iterations.
#[derive(Clone, Debug)]
pub struct Mma {
    n: usize,
    m: usize,
    xmin: Vec<f64>,
    xmax: Vec<f64>,
    c: f64,
    move_limit: f64,
    k: usize,
    x1: Vec<f64>,
    x2: Vec<f64>,
    low: Vec<f64>,
    upp: Vec<f64>,
}

impl Mma {
    /// An optimiser for variables in [xmin, xmax] and `m` constraints.
    pub fn new(xmin: Vec<f64>, xmax: Vec<f64>, m: usize, opt: &Options) -> Self {
        let n = xmin.len();
        assert_eq!(n, xmax.len(), "bounds of different length");
        Self {
            n,
            m,
            xmin,
            xmax,
            c: opt.c,
            move_limit: opt.move_limit,
            k: 0,
            x1: Vec::new(),
            x2: Vec::new(),
            low: vec![0.0; n],
            upp: vec![0.0; n],
        }
    }

    /// Update the asymptotes for the iterate `x` (once per outer iteration).
    fn prepare(&mut self, x: &[f64]) {
        for j in 0..self.n {
            let range = self.xmax[j] - self.xmin[j];
            if self.k < 2 {
                self.low[j] = x[j] - 0.5 * range;
                self.upp[j] = x[j] + 0.5 * range;
            } else {
                let osc = (x[j] - self.x1[j]) * (self.x1[j] - self.x2[j]);
                let g = if osc < 0.0 {
                    0.7
                } else if osc > 0.0 {
                    1.2
                } else {
                    1.0
                };
                self.low[j] = x[j] - g * (self.x1[j] - self.low[j]);
                self.upp[j] = x[j] + g * (self.upp[j] - self.x1[j]);
            }
            self.low[j] = self.low[j].clamp(x[j] - 10.0 * range, x[j] - 0.01 * range);
            self.upp[j] = self.upp[j].clamp(x[j] + 0.01 * range, x[j] + 10.0 * range);
        }
    }

    /// The subproblem at `x` for the values `f` and gradients `df` of the
    /// objective (index 0) and the constraints, with the term ρ_i.
    fn build(&self, x: &[f64], f: &[f64], df: &[Vec<f64>], rho: &[f64]) -> Sub {
        let n = self.n;
        let mut alpha = vec![0.0; n];
        let mut beta = vec![0.0; n];
        for j in 0..n {
            let range = self.xmax[j] - self.xmin[j];
            alpha[j] = self.xmin[j]
                .max(self.low[j] + 0.1 * (x[j] - self.low[j]))
                .max(x[j] - self.move_limit * range);
            beta[j] = self.xmax[j]
                .min(self.upp[j] - 0.1 * (self.upp[j] - x[j]))
                .min(x[j] + self.move_limit * range);
            // never an empty interval
            if alpha[j] > beta[j] {
                let mid = 0.5 * (alpha[j] + beta[j]);
                alpha[j] = mid;
                beta[j] = mid;
            }
        }
        let rows = self.m + 1;
        let mut p = vec![vec![0.0; n]; rows];
        let mut q = vec![vec![0.0; n]; rows];
        let mut r = vec![0.0; rows];
        for i in 0..rows {
            let mut s = 0.0;
            for j in 0..n {
                let range = self.xmax[j] - self.xmin[j];
                let d = df[i][j];
                let (dp, dm) = (d.max(0.0), (-d).max(0.0));
                let (du, dl) = (self.upp[j] - x[j], x[j] - self.low[j]);
                p[i][j] = du * du * (1.001 * dp + 0.001 * dm + rho[i] / range);
                q[i][j] = dl * dl * (0.001 * dp + 1.001 * dm + rho[i] / range);
                s += p[i][j] / du + q[i][j] / dl;
            }
            r[i] = f[i] - s;
        }
        Sub {
            n,
            m: self.m,
            alpha,
            beta,
            low: self.low.clone(),
            upp: self.upp.clone(),
            p,
            q,
            r,
            c: vec![self.c; self.m],
        }
    }

    /// Record the accepted iterate (after the inner iterations).
    fn commit(&mut self, x: &[f64]) {
        self.x2 = std::mem::take(&mut self.x1);
        self.x1 = x.to_vec();
        self.k += 1;
    }

    /// One MMA iteration for a caller that evaluates the functions itself:
    /// the new x from the iterate `x`, the objective `f0` with gradient
    /// `df0`, and the constraints `g` (f_i ≤ 0) with gradients `dg`.
    pub fn step(
        &mut self,
        x: &[f64],
        f0: f64,
        df0: &[f64],
        g: &[f64],
        dg: &[Vec<f64>],
    ) -> Vec<f64> {
        self.prepare(x);
        let mut f = vec![f0];
        f.extend_from_slice(g);
        let mut df = vec![df0.to_vec()];
        df.extend(dg.iter().cloned());
        let rho = vec![RHO_MIN; self.m + 1];
        let sub = self.build(x, &f, &df, &rho);
        let new = sub.solve();
        self.commit(x);
        new
    }
}

/// Minimise a [`Problem`] from `x0` with MMA or GCMMA.
pub fn solve(problem: &mut dyn Problem, x0: &[f64], opt: &Options) -> Outcome {
    let (xmin, xmax) = problem.bounds();
    let m = problem.constraints();
    let n = x0.len();
    let mut mma = Mma::new(xmin.clone(), xmax.clone(), m, opt);
    let mut x: Vec<f64> = (0..n).map(|j| x0[j].clamp(xmin[j], xmax[j])).collect();
    let mut evals = 0;
    let (mut f0, mut g) = problem.evaluate(&x);
    evals += 1;
    let mut converged = false;
    let mut iterations = 0;
    for _ in 0..opt.max_iterations {
        iterations += 1;
        let (df0, dg) = problem.gradient(&x);
        let mut f = vec![f0];
        f.extend_from_slice(&g);
        let mut df = vec![df0];
        df.extend(dg);
        mma.prepare(&x);
        let mut rho = vec![RHO_MIN; m + 1];
        if opt.method == Method::Gcmma {
            for i in 0..=m {
                let s: f64 = (0..n).map(|j| df[i][j].abs() * (xmax[j] - xmin[j])).sum();
                rho[i] = (0.1 * s / n as f64).max(RHO_MIN);
            }
        }
        let mut xn;
        let (mut fn0, mut gn);
        let mut inner = 0;
        loop {
            let sub = mma.build(&x, &f, &df, &rho);
            xn = sub.solve();
            (fn0, gn) = problem.evaluate(&xn);
            evals += 1;
            if opt.method == Method::Mma {
                break;
            }
            let mut fnv = vec![fn0];
            fnv.extend_from_slice(&gn);
            let mut ok = true;
            for i in 0..=m {
                let approx = sub.approx(i, &xn);
                if fnv[i] > approx + 1e-12 * (1.0 + approx.abs()) {
                    ok = false;
                    // d_i: the change of f̃_i per unit of ρ_i
                    let d: f64 = (0..n)
                        .map(|j| {
                            let dx = xn[j] - x[j];
                            (mma.upp[j] - mma.low[j]) * dx * dx
                                / ((mma.upp[j] - xn[j])
                                    * (xn[j] - mma.low[j])
                                    * (xmax[j] - xmin[j]))
                        })
                        .sum();
                    if d > 1e-300 {
                        let delta = (fnv[i] - approx) / d;
                        rho[i] = (1.1 * (rho[i] + delta)).min(10.0 * rho[i]);
                    } else {
                        rho[i] *= 10.0;
                    }
                }
            }
            inner += 1;
            if ok || inner >= opt.max_inner {
                break;
            }
        }
        let change = (0..n)
            .map(|j| (xn[j] - x[j]).abs() / (xmax[j] - xmin[j]).max(f64::MIN_POSITIVE))
            .fold(0.0, f64::max);
        mma.commit(&x);
        x = xn;
        f0 = fn0;
        g = gn;
        if change < opt.tolerance {
            converged = true;
            break;
        }
    }
    Outcome {
        x,
        objective: f0,
        constraints: g,
        iterations,
        evaluations: evals,
        converged,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Svanberg's cantilever beam (1987): five variables, one constraint;
    /// f = 1.33996 at x = (6.016, 5.309, 4.494, 3.502, 2.153).
    struct Beam(f64, f64);
    impl Problem for Beam {
        fn bounds(&self) -> (Vec<f64>, Vec<f64>) {
            (vec![self.0; 5], vec![self.1; 5])
        }
        fn constraints(&self) -> usize {
            1
        }
        fn evaluate(&mut self, x: &[f64]) -> (f64, Vec<f64>) {
            let a = [61.0, 37.0, 19.0, 7.0, 1.0];
            let g: f64 = (0..5).map(|j| a[j] / x[j].powi(3)).sum::<f64>() - 1.0;
            (0.0624 * x.iter().sum::<f64>(), vec![g])
        }
        fn gradient(&mut self, x: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>) {
            let a = [61.0, 37.0, 19.0, 7.0, 1.0];
            (
                vec![0.0624; 5],
                vec![(0..5).map(|j| -3.0 * a[j] / x[j].powi(4)).collect()],
            )
        }
    }

    /// MMA is not globally convergent: on the wide box [0.01, 100] its first
    /// step jumps to the lower bound, so it gets the box [1, 10] of the
    /// literature; GCMMA solves both.
    fn check_beam(method: Method, lo: f64, hi: f64) {
        let opt = Options {
            method,
            tolerance: 1e-7,
            max_iterations: 300,
            ..Options::default()
        };
        let r = solve(&mut Beam(lo, hi), &[5.0; 5], &opt);
        let want = [6.016, 5.309, 4.494, 3.502, 2.153];
        assert!(r.converged, "{method:?}: {r:?}");
        assert!((r.objective - 1.33996).abs() < 2e-4, "{method:?}: {r:?}");
        for j in 0..5 {
            assert!((r.x[j] - want[j]).abs() < 2e-3, "{method:?} x{j}: {r:?}");
        }
        assert!(r.constraints[0] < 1e-5, "{method:?}: {r:?}");
    }

    #[test]
    fn mma_solves_the_cantilever_beam() {
        check_beam(Method::Mma, 1.0, 10.0);
    }

    #[test]
    fn gcmma_solves_the_cantilever_beam() {
        check_beam(Method::Gcmma, 0.01, 100.0);
        check_beam(Method::Gcmma, 1.0, 10.0);
    }

    /// Two active constraints (the dual has two multipliers):
    /// min (x₁−2)² + (x₂−1)², x₁ + x₂ ≤ 2, x₁ ≤ 1.2; optimum (1.2, 0.8), f = 0.68,
    /// multipliers 0.4 and 1.2.
    struct Two;
    impl Problem for Two {
        fn bounds(&self) -> (Vec<f64>, Vec<f64>) {
            (vec![0.0; 2], vec![5.0; 2])
        }
        fn constraints(&self) -> usize {
            2
        }
        fn evaluate(&mut self, x: &[f64]) -> (f64, Vec<f64>) {
            (
                (x[0] - 2.0).powi(2) + (x[1] - 1.0).powi(2),
                vec![x[0] + x[1] - 2.0, x[0] - 1.2],
            )
        }
        fn gradient(&mut self, x: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>) {
            (
                vec![2.0 * (x[0] - 2.0), 2.0 * (x[1] - 1.0)],
                vec![vec![1.0, 1.0], vec![1.0, 0.0]],
            )
        }
    }

    #[test]
    fn two_active_constraints() {
        for method in [Method::Mma, Method::Gcmma] {
            let opt = Options {
                method,
                max_iterations: 300,
                ..Options::default()
            };
            let r = solve(&mut Two, &[4.0, 4.0], &opt);
            assert!(r.converged, "{method:?}: {r:?}");
            assert!(
                (r.x[0] - 1.2).abs() < 1e-4 && (r.x[1] - 0.8).abs() < 1e-4,
                "{method:?}: {r:?}"
            );
            assert!((r.objective - 0.68).abs() < 1e-4, "{method:?}: {r:?}");
        }
    }

    /// No constraint: min (x−3)² + (y+1)² on [−5, 5]².
    struct Free;
    impl Problem for Free {
        fn bounds(&self) -> (Vec<f64>, Vec<f64>) {
            (vec![-5.0; 2], vec![5.0; 2])
        }
        fn constraints(&self) -> usize {
            0
        }
        fn evaluate(&mut self, x: &[f64]) -> (f64, Vec<f64>) {
            ((x[0] - 3.0).powi(2) + (x[1] + 1.0).powi(2), Vec::new())
        }
        fn gradient(&mut self, x: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>) {
            (vec![2.0 * (x[0] - 3.0), 2.0 * (x[1] + 1.0)], Vec::new())
        }
    }

    #[test]
    fn without_constraints() {
        let opt = Options {
            tolerance: 1e-6,
            ..Options::default()
        };
        let r = solve(&mut Free, &[-4.0, 4.0], &opt);
        assert!(r.converged, "{r:?}");
        assert!(
            (r.x[0] - 3.0).abs() < 1e-4 && (r.x[1] + 1.0).abs() < 1e-4,
            "{r:?}"
        );
    }

    /// An infeasible start: min x² s.t. 1 − x ≤ 0 from x = 0.05; the
    /// elastic variable keeps the subproblem solvable.
    struct Infeasible;
    impl Problem for Infeasible {
        fn bounds(&self) -> (Vec<f64>, Vec<f64>) {
            (vec![0.0], vec![10.0])
        }
        fn constraints(&self) -> usize {
            1
        }
        fn evaluate(&mut self, x: &[f64]) -> (f64, Vec<f64>) {
            (x[0] * x[0], vec![1.0 - x[0]])
        }
        fn gradient(&mut self, x: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>) {
            (vec![2.0 * x[0]], vec![vec![-1.0]])
        }
    }

    #[test]
    fn infeasible_start_reaches_the_constraint() {
        let r = solve(&mut Infeasible, &[0.05], &Options::default());
        assert!((r.x[0] - 1.0).abs() < 1e-3, "{r:?}");
    }

    #[test]
    fn step_is_deterministic() {
        let run = || {
            let mut mma = Mma::new(vec![0.01; 5], vec![100.0; 5], 1, &Options::default());
            let mut x = vec![5.0; 5];
            let mut p = Beam(0.01, 100.0);
            for _ in 0..5 {
                let (f0, g) = p.evaluate(&x);
                let (df0, dg) = p.gradient(&x);
                x = mma.step(&x, f0, &df0, &g, &dg);
            }
            x
        };
        assert_eq!(run(), run());
    }
}
