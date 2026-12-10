//! The steady one-dimensional boundary-value solver of the flamelets
//! (stage H2): a damped Newton method on a block-tridiagonal Jacobian,
//! pseudo-time steps where Newton fails from far away, and the refinement
//! of the grid by slope and curvature.
//!
//! The method is the one of the flame codes since PREMIX (Kee, Grcar,
//! Smooke & Miller 1985, SAND85-8240; Grcar 1992, SAND91-8230) and of
//! the flame solver of the Cantera library (Goodwin et al.): the
//! residuals of all points F(x) = 0 are solved by Newton steps
//! Δx = −J⁻¹ F with the damping of Deuflhard (1974): a step is cut by
//! √10 until the next undamped step, with the same Jacobian, is shorter
//! than this one in the weighted norm ‖Δx‖ = (Σ (Δx_i/(r |x_i| + a_v))²/n)^½.
//! A step shorter than 1 in that norm is converged. Where Newton fails, a
//! few implicit (backward Euler) pseudo-time steps of the transient
//! equations bring the state closer, then Newton is tried again. When the
//! grid has converged, points are inserted where a component changes by
//! more than `slope` of its range between two points or its slope by
//! more than `curve` of the range of the slopes, and the solution is
//! solved again, until no point is added.
//!
//! The residual of point j depends on the points j − 1, j and j + 1
//! only, so the Jacobian is block-tridiagonal. It is formed by forward
//! differences with three colours (the points j ≡ m mod 3 are perturbed
//! together) and factored by the block Thomas algorithm.

// dense block algebra: the rows, columns and blocks share their indices
#![allow(clippy::needless_range_loop)]

use foehncraft_kernels::chemistry as kc;

/// A boundary-value problem on a one-dimensional grid.
pub(crate) trait Problem {
    /// The components per point.
    fn nv(&self) -> usize;
    /// The residuals F of the state `x` (point-major, `nv` per point) on
    /// the grid `z`, written to `f`. Also keeps the capacities of the time
    /// terms of this state ([`Problem::capacity`]).
    fn residual(&mut self, z: &[f64], x: &[f64], f: &mut [f64]);
    /// The factor c of the time derivative of component `v` of point `j`
    /// (c ∂x/∂t is added to the steady equation; 0 for an algebraic
    /// equation): from the last [`Problem::residual`].
    fn capacity(&self, j: usize, v: usize) -> f64;
    /// The absolute tolerance of component `v`.
    fn atol(&self, v: usize) -> f64;
    /// The bounds of component `v` a Newton step may not leave.
    fn bounds(&self, v: usize) -> (f64, f64);
    /// The components that steer the refinement of the grid.
    fn refine_components(&self) -> Vec<usize>;
    /// The grid has changed (points inserted).
    fn grid_changed(&mut self, _z: &[f64]) {}
    /// Components to leave out of the refinement on this state (a species
    /// whose largest value is negligible).
    fn negligible(&self, _v: usize, _max_abs: f64) -> bool {
        false
    }
    /// Switches the convection to central differences (second order) or
    /// back to upwind ones; problems without the choice ignore it.
    fn set_central(&mut self, _on: bool) {}
    /// Whether the convection is central.
    fn central(&self) -> bool {
        false
    }
}

/// The settings of the solver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Settings {
    /// Relative tolerance of the Newton norm.
    pub rtol: f64,
    /// Newton iterations before giving up on a state.
    pub max_newton: usize,
    /// Jacobian reused for this many Newton steps.
    pub max_jac_age: usize,
    /// The first pseudo-time step (s).
    pub dt0: f64,
    /// The smallest pseudo-time step (s).
    pub dt_min: f64,
    /// The largest pseudo-time step (s).
    pub dt_max: f64,
    /// Pseudo-time steps between two Newton attempts.
    pub time_steps: usize,
    /// Rounds of time steps and Newton before failing.
    pub max_rounds: usize,
    /// Refinement: insert where a component changes by more than this
    /// fraction of its range.
    pub slope: f64,
    /// Refinement: insert where the slope changes by more than this
    /// fraction of the range of the slopes.
    pub curve: f64,
    /// The largest ratio of neighbouring spacings.
    pub ratio: f64,
    /// The most points.
    pub max_points: usize,
    /// The smallest spacing (m).
    pub min_spacing: f64,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            rtol: 1e-5,
            max_newton: 40,
            max_jac_age: 6,
            dt0: 1e-6,
            dt_min: 1e-12,
            dt_max: 1e-3,
            time_steps: 10,
            max_rounds: 60,
            slope: 0.05,
            curve: 0.1,
            ratio: 3.0,
            max_points: 800,
            min_spacing: 1e-8,
        }
    }
}

/// What a solve did.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Stats {
    /// Newton steps.
    pub newton: usize,
    /// Jacobians formed.
    pub jacobians: usize,
    /// Pseudo-time steps taken.
    pub time_steps: usize,
    /// Refinement passes.
    pub refinements: usize,
}

/// Why a solve failed.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Failure {
    /// Newton and the time steps did not converge.
    NoConvergence(String),
    /// The grid reached its limit of points.
    TooManyPoints(usize),
}

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoConvergence(s) => write!(f, "no convergence: {s}"),
            Self::TooManyPoints(n) => write!(f, "the grid needs more than {n} points"),
        }
    }
}

/// The block-tridiagonal Jacobian and its factors.
struct Jacobian {
    n: usize,
    nv: usize,
    /// Blocks per point: a (to j − 1), b (to j), c (to j + 1), row-major.
    a: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
    /// Factors: LU of D_j (in `b`'s place after factoring), pivots and
    /// G_j = D_j⁻¹ C_j.
    piv: Vec<f64>,
    g: Vec<f64>,
    factored: bool,
}

impl Jacobian {
    fn new(n: usize, nv: usize) -> Self {
        let bs = nv * nv;
        Self {
            n,
            nv,
            a: vec![0.0; n * bs],
            b: vec![0.0; n * bs],
            c: vec![0.0; n * bs],
            piv: vec![0.0; n * nv],
            g: vec![0.0; n * bs],
            factored: false,
        }
    }

    /// Factors the blocks (block Thomas): D_0 = B_0, D_j = B_j − A_j G_{j−1},
    /// G_j = D_j⁻¹ C_j. False if a block is singular.
    fn factor(&mut self) -> bool {
        let (n, nv) = (self.n, self.nv);
        let bs = nv * nv;
        let mut col = vec![0.0; nv];
        for j in 0..n {
            if j > 0 {
                // D_j = B_j − A_j G_{j−1}
                let (gprev, _) = self.g.split_at(j * bs);
                let gp = &gprev[(j - 1) * bs..];
                for r in 0..nv {
                    for s in 0..nv {
                        let mut acc = 0.0;
                        for t in 0..nv {
                            acc += self.a[j * bs + r * nv + t] * gp[t * nv + s];
                        }
                        self.b[j * bs + r * nv + s] -= acc;
                    }
                }
            }
            let (bj, pj) = (
                &mut self.b[j * bs..(j + 1) * bs],
                &mut self.piv[j * nv..(j + 1) * nv],
            );
            if !kc::lu(bj, nv, pj) {
                return false;
            }
            if j + 1 < n {
                // G_j = D_j⁻¹ C_j, column by column
                for s in 0..nv {
                    for r in 0..nv {
                        col[r] = self.c[j * bs + r * nv + s];
                    }
                    kc::lu_solve(
                        &self.b[j * bs..(j + 1) * bs],
                        nv,
                        &self.piv[j * nv..],
                        &mut col,
                    );
                    for r in 0..nv {
                        self.g[j * bs + r * nv + s] = col[r];
                    }
                }
            }
        }
        self.factored = true;
        true
    }

    /// Solves J dx = r in place.
    fn solve(&self, r: &mut [f64]) {
        let (n, nv) = (self.n, self.nv);
        let bs = nv * nv;
        let mut tmp = vec![0.0; nv];
        for j in 0..n {
            if j > 0 {
                for i in 0..nv {
                    let mut acc = 0.0;
                    for t in 0..nv {
                        acc += self.a[j * bs + i * nv + t] * r[(j - 1) * nv + t];
                    }
                    tmp[i] = acc;
                }
                for i in 0..nv {
                    r[j * nv + i] -= tmp[i];
                }
            }
            kc::lu_solve(
                &self.b[j * bs..(j + 1) * bs],
                nv,
                &self.piv[j * nv..(j + 1) * nv],
                &mut r[j * nv..(j + 1) * nv],
            );
        }
        for j in (0..n.saturating_sub(1)).rev() {
            for i in 0..nv {
                let mut acc = 0.0;
                for t in 0..nv {
                    acc += self.g[j * bs + i * nv + t] * r[(j + 1) * nv + t];
                }
                tmp[i] = acc;
            }
            for i in 0..nv {
                r[j * nv + i] -= tmp[i];
            }
        }
    }
}

/// The solver state of one problem on its grid.
pub(crate) struct Solver<'p> {
    pub problem: &'p mut dyn Problem,
    pub z: Vec<f64>,
    pub x: Vec<f64>,
    pub set: Settings,
    pub stats: Stats,
    /// The pseudo-time step of the last successful time step.
    dt: f64,
}

impl<'p> Solver<'p> {
    pub fn new(problem: &'p mut dyn Problem, z: Vec<f64>, x: Vec<f64>, set: Settings) -> Self {
        Self {
            problem,
            z,
            x,
            dt: set.dt0,
            set,
            stats: Stats::default(),
        }
    }

    fn n(&self) -> usize {
        self.z.len()
    }

    /// Whether the problem's convection is central.
    pub fn problem_central(&self) -> bool {
        self.problem.central()
    }

    /// Switches the problem's convection.
    pub fn set_central(&mut self, on: bool) {
        self.problem.set_central(on);
        self.dt = self.set.dt0;
    }

    /// The residuals of `x` with the time terms of step `dt` from `old`.
    fn residual(&mut self, x: &[f64], dt: Option<(f64, &[f64])>, f: &mut [f64]) {
        self.problem.residual(&self.z, x, f);
        if let Some((dt, old)) = dt {
            let nv = self.problem.nv();
            for j in 0..self.z.len() {
                for v in 0..nv {
                    let c = self.problem.capacity(j, v);
                    if c != 0.0 {
                        let i = j * nv + v;
                        f[i] -= c * (x[i] - old[i]) / dt;
                    }
                }
            }
        }
    }

    /// The Jacobian of the residuals at `x` (with the time terms of step
    /// `dt`), by forward differences in three colours.
    fn jacobian(&mut self, x: &[f64], dt: Option<(f64, &[f64])>) -> Jacobian {
        self.stats.jacobians += 1;
        let (n, nv) = (self.n(), self.problem.nv());
        let bs = nv * nv;
        let mut jac = Jacobian::new(n, nv);
        let mut f0 = vec![0.0; n * nv];
        self.residual(x, dt, &mut f0);
        // the capacities of the unperturbed state for the time terms
        let caps: Vec<f64> = (0..n * nv)
            .map(|i| self.problem.capacity(i / nv, i % nv))
            .collect();
        let mut xp = x.to_vec();
        let mut f1 = vec![0.0; n * nv];
        for colour in 0..3 {
            for v in 0..nv {
                let atol = self.problem.atol(v);
                let mut any = false;
                for j in (colour..n).step_by(3) {
                    let i = j * nv + v;
                    xp[i] = x[i] + (1e-7 * x[i].abs() + 1e-3 * atol).max(1e-300);
                    any = true;
                }
                if !any {
                    continue;
                }
                // steady residual only; the time terms are added below
                self.problem.residual(&self.z, &xp, &mut f1);
                for j in (colour..n).step_by(3) {
                    let i = j * nv + v;
                    let d = xp[i] - x[i];
                    for jr in j.saturating_sub(1)..(j + 2).min(n) {
                        for r in 0..nv {
                            let k = jr * nv + r;
                            let mut fk0 = f0[k];
                            if let Some((dtv, old)) = dt {
                                // f0 carries the time term: take it out
                                fk0 += caps[k] * (x[k] - old[k]) / dtv;
                            }
                            let dfdx = (f1[k] - fk0) / d;
                            let blk = if jr + 1 == j {
                                &mut jac.c
                            } else if jr == j {
                                &mut jac.b
                            } else {
                                &mut jac.a
                            };
                            blk[jr * bs + r * nv + v] = dfdx;
                        }
                    }
                    xp[i] = x[i];
                }
            }
        }
        if let Some((dtv, _)) = dt {
            for j in 0..n {
                for v in 0..nv {
                    let c = caps[j * nv + v];
                    if c != 0.0 {
                        jac.b[j * bs + v * nv + v] -= c / dtv;
                    }
                }
            }
        }
        jac
    }

    /// The weighted norm of a step `dx` at the state `x`.
    fn norm(&self, x: &[f64], dx: &[f64]) -> f64 {
        let nv = self.problem.nv();
        let mut s = 0.0;
        for (i, (xi, di)) in x.iter().zip(dx).enumerate() {
            let w = self.set.rtol * xi.abs() + self.problem.atol(i % nv);
            let r = di / w;
            s += r * r;
        }
        (s / x.len().max(1) as f64).sqrt()
    }

    /// The largest factor ≤ 1 of the step `dx` that keeps every component
    /// inside its bounds.
    fn bound(&self, x: &[f64], dx: &[f64]) -> f64 {
        let nv = self.problem.nv();
        let mut a: f64 = 1.0;
        for (i, (xi, di)) in x.iter().zip(dx).enumerate() {
            let (lo, hi) = self.problem.bounds(i % nv);
            let xn = xi + di;
            // a state already beyond a bound may not move further out
            if xn < lo && *di < 0.0 {
                a = a.min(if *xi > lo { (lo - xi) / di } else { 0.0 });
            } else if xn > hi && *di > 0.0 {
                a = a.min(if *xi < hi { (hi - xi) / di } else { 0.0 });
            }
        }
        a.max(0.0)
    }

    /// Damped Newton on the current grid, steady or with the time step
    /// `dt` from `old`. True if converged.
    fn newton(&mut self, dt: Option<(f64, &[f64])>) -> bool {
        let n = self.x.len();
        let mut jac: Option<Jacobian> = None;
        let mut age = 0;
        let mut f = vec![0.0; n];
        let mut dx0 = vec![0.0; n];
        let mut dx1 = vec![0.0; n];
        let mut x1 = vec![0.0; n];
        for _ in 0..self.set.max_newton {
            if jac.is_none() || age >= self.set.max_jac_age {
                let x = self.x.clone();
                let mut j = self.jacobian(&x, dt);
                if !j.factor() {
                    return false;
                }
                jac = Some(j);
                age = 0;
            }
            let jj = jac.as_ref().expect("jacobian");
            let x = self.x.clone();
            self.residual(&x, dt, &mut f);
            if f.iter().any(|v| !v.is_finite()) {
                return false;
            }
            for (d, r) in dx0.iter_mut().zip(&f) {
                *d = -r;
            }
            jj.solve(&mut dx0);
            let s0 = self.norm(&x, &dx0);
            if !s0.is_finite() {
                return false;
            }
            self.stats.newton += 1;
            if s0 < 1.0 {
                for (xi, d) in self.x.iter_mut().zip(&dx0) {
                    *xi += d;
                }
                return true;
            }
            let mut alpha = self.bound(&x, &dx0);
            let mut accepted = false;
            for _ in 0..8 {
                if alpha <= 0.0 {
                    break;
                }
                for i in 0..n {
                    x1[i] = x[i] + alpha * dx0[i];
                }
                self.residual(&x1, dt, &mut f);
                if f.iter().all(|v| v.is_finite()) {
                    for (d, r) in dx1.iter_mut().zip(&f) {
                        *d = -r;
                    }
                    jj.solve(&mut dx1);
                    let s1 = self.norm(&x1, &dx1);
                    if s1.is_finite() && (s1 < s0 || s1 < 1.0) {
                        accepted = true;
                        self.x.copy_from_slice(&x1);
                        if s1 < 1.0 && alpha == 1.0 {
                            for (xi, d) in self.x.iter_mut().zip(&dx1) {
                                *xi += d;
                            }
                            return true;
                        }
                        break;
                    }
                }
                alpha /= 10f64.sqrt();
            }
            if !accepted {
                if age == 0 {
                    return false;
                }
                // a fresh Jacobian before giving up
                jac = None;
                continue;
            }
            age += 1;
        }
        false
    }

    /// Steps in pseudo-time: `count` backward Euler steps, the step grown
    /// after a success and cut after a failure. False if the step fell
    /// below its smallest size.
    fn time_steps(&mut self, count: usize) -> bool {
        let mut done = 0;
        while done < count {
            let old = self.x.clone();
            let dt = self.dt;
            if self.newton(Some((dt, &old))) {
                done += 1;
                self.stats.time_steps += 1;
                self.dt = (self.dt * 1.5).min(self.set.dt_max);
            } else {
                self.x = old;
                self.dt *= 0.5;
                if self.dt < self.set.dt_min {
                    return false;
                }
            }
        }
        true
    }

    /// Solves on the current grid.
    pub fn solve_grid(&mut self) -> Result<(), Failure> {
        let mut steps = self.set.time_steps;
        for _ in 0..self.set.max_rounds {
            // a failed steady attempt leaves the state as it found it
            let before = self.x.clone();
            if self.newton(None) {
                return Ok(());
            }
            self.x = before;
            if !self.time_steps(steps) {
                return Err(Failure::NoConvergence(format!(
                    "the pseudo-time step fell below {:.1e} s on {} points",
                    self.set.dt_min,
                    self.n()
                )));
            }
            steps = (steps * 2).min(160);
        }
        Err(Failure::NoConvergence(format!(
            "{} rounds of time steps and Newton on {} points",
            self.set.max_rounds,
            self.n()
        )))
    }

    /// Inserts points by slope and curvature; returns the number added.
    pub fn refine(&mut self) -> Result<usize, Failure> {
        let (n, nv) = (self.n(), self.problem.nv());
        if n < 3 {
            return Ok(0);
        }
        let mut insert = vec![false; n - 1];
        for v in self.problem.refine_components() {
            let vals: Vec<f64> = (0..n).map(|j| self.x[j * nv + v]).collect();
            let (lo, hi) = vals
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
                    (a.min(x), b.max(x))
                });
            let range = hi - lo;
            let max_abs = lo.abs().max(hi.abs());
            if !(range > 0.0) || range <= 1e-3 * max_abs || self.problem.negligible(v, max_abs) {
                continue;
            }
            for j in 0..n - 1 {
                if (vals[j + 1] - vals[j]).abs() > self.set.slope * range {
                    insert[j] = true;
                }
            }
            let s: Vec<f64> = (0..n - 1)
                .map(|j| (vals[j + 1] - vals[j]) / (self.z[j + 1] - self.z[j]))
                .collect();
            let (slo, shi) = s
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
                    (a.min(x), b.max(x))
                });
            let srange = shi - slo;
            if srange > 0.0 {
                for j in 0..n - 2 {
                    if (s[j + 1] - s[j]).abs() > self.set.curve * srange {
                        insert[j] = true;
                        insert[j + 1] = true;
                    }
                }
            }
        }
        // neighbouring spacings within `ratio`
        for j in 0..n - 1 {
            let h = self.z[j + 1] - self.z[j];
            if j > 0 && h > self.set.ratio * (self.z[j] - self.z[j - 1]) {
                insert[j] = true;
            }
            if j + 2 < n && h > self.set.ratio * (self.z[j + 2] - self.z[j + 1]) {
                insert[j] = true;
            }
        }
        for j in 0..n - 1 {
            if self.z[j + 1] - self.z[j] < 2.0 * self.set.min_spacing {
                insert[j] = false;
            }
        }
        let add = insert.iter().filter(|b| **b).count();
        if add == 0 {
            return Ok(0);
        }
        if n + add > self.set.max_points {
            return Err(Failure::TooManyPoints(self.set.max_points));
        }
        let mut z = Vec::with_capacity(n + add);
        let mut x = Vec::with_capacity((n + add) * nv);
        for j in 0..n {
            z.push(self.z[j]);
            x.extend_from_slice(&self.x[j * nv..(j + 1) * nv]);
            if j + 1 < n && insert[j] {
                z.push(0.5 * (self.z[j] + self.z[j + 1]));
                for v in 0..nv {
                    x.push(0.5 * (self.x[j * nv + v] + self.x[(j + 1) * nv + v]));
                }
            }
        }
        self.z = z;
        self.x = x;
        self.problem.grid_changed(&self.z);
        self.stats.refinements += 1;
        Ok(add)
    }

    /// Solves and refines until no point is added.
    pub fn solve(&mut self) -> Result<(), Failure> {
        loop {
            self.solve_grid()?;
            if self.refine()? == 0 {
                return Ok(());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// u'' = −π² sin(πz) on (0, 1) with u(0) = u(1) = 0 and a reaction-free
    /// second component w = u², algebraic.
    struct Poisson {
        cap: Vec<f64>,
    }

    impl Problem for Poisson {
        fn nv(&self) -> usize {
            2
        }
        fn residual(&mut self, z: &[f64], x: &[f64], f: &mut [f64]) {
            let n = z.len();
            self.cap = vec![0.0; n * 2];
            for j in 0..n {
                let (u, w) = (x[2 * j], x[2 * j + 1]);
                f[2 * j + 1] = w - u * u;
                if j == 0 || j == n - 1 {
                    f[2 * j] = u;
                    continue;
                }
                let (hm, hp) = (z[j] - z[j - 1], z[j + 1] - z[j]);
                let d2 = ((x[2 * j + 2] - u) / hp - (u - x[2 * j - 2]) / hm) / (0.5 * (hm + hp));
                f[2 * j] = d2 + std::f64::consts::PI.powi(2) * (std::f64::consts::PI * z[j]).sin();
                self.cap[2 * j] = 1.0;
            }
        }
        fn capacity(&self, j: usize, v: usize) -> f64 {
            self.cap[j * 2 + v]
        }
        fn atol(&self, _v: usize) -> f64 {
            1e-9
        }
        fn bounds(&self, _v: usize) -> (f64, f64) {
            (-10.0, 10.0)
        }
        fn refine_components(&self) -> Vec<usize> {
            vec![0]
        }
    }

    /// The block solver reproduces sin(πz) to the order of the grid and
    /// the refinement adds points until the curvature is resolved.
    #[test]
    fn newton_and_refinement_solve_a_poisson_problem() {
        let mut p = Poisson { cap: vec![] };
        let n = 6;
        let z: Vec<f64> = (0..n).map(|j| j as f64 / (n - 1) as f64).collect();
        let x = vec![0.0; 2 * n];
        let set = Settings {
            slope: 0.05,
            curve: 0.05,
            ..Settings::default()
        };
        let mut s = Solver::new(&mut p, z, x, set);
        s.solve().expect("solves");
        let n = s.z.len();
        assert!(n > 30, "{n} points");
        let err = (0..n)
            .map(|j| (s.x[2 * j] - (std::f64::consts::PI * s.z[j]).sin()).abs())
            .fold(0.0, f64::max);
        assert!(err < 2e-3, "error {err}");
        let werr = (0..n)
            .map(|j| (s.x[2 * j + 1] - s.x[2 * j] * s.x[2 * j]).abs())
            .fold(0.0, f64::max);
        assert!(werr < 1e-12, "{werr}");
    }
}
