//! The convex separable subproblem of MMA and its dual solution.

/// The subproblem at one iterate: row 0 is the objective, rows 1..=m the
/// constraints; f̃_i(x) = r_i + Σ_j p_ij / (U_j − x_j) + q_ij / (x_j − L_j).
pub(crate) struct Sub {
    pub n: usize,
    pub m: usize,
    /// Lower and upper move bounds α_j, β_j of x_j.
    pub alpha: Vec<f64>,
    pub beta: Vec<f64>,
    /// Asymptotes L_j, U_j.
    pub low: Vec<f64>,
    pub upp: Vec<f64>,
    pub p: Vec<Vec<f64>>,
    pub q: Vec<Vec<f64>>,
    pub r: Vec<f64>,
    /// Elastic penalty c_i of the constraints (length m).
    pub c: Vec<f64>,
}

impl Sub {
    /// x_j(λ): the minimiser of the Lagrangian over the move bounds.
    fn x_of(&self, lam: &[f64]) -> Vec<f64> {
        (0..self.n)
            .map(|j| {
                let mut pj = self.p[0][j];
                let mut qj = self.q[0][j];
                for i in 0..self.m {
                    pj += lam[i] * self.p[i + 1][j];
                    qj += lam[i] * self.q[i + 1][j];
                }
                let (a, b) = (pj.max(1e-300).sqrt(), qj.max(1e-300).sqrt());
                ((a * self.low[j] + b * self.upp[j]) / (a + b)).clamp(self.alpha[j], self.beta[j])
            })
            .collect()
    }

    /// f̃_i at `x` (i = 0 the objective).
    pub fn approx(&self, i: usize, x: &[f64]) -> f64 {
        let mut s = self.r[i];
        for j in 0..self.n {
            s += self.p[i][j] / (self.upp[j] - x[j]) + self.q[i][j] / (x[j] - self.low[j]);
        }
        s
    }

    /// The dual gradient ∂W/∂λ_i = f̃_i(x(λ)) − y_i(λ) (constraints only).
    fn grad(&self, lam: &[f64], x: &[f64]) -> Vec<f64> {
        (0..self.m)
            .map(|i| {
                let y = (lam[i] - self.c[i]).max(0.0);
                self.approx(i + 1, x) - y
            })
            .collect()
    }

    /// The dual function W(λ).
    fn value(&self, lam: &[f64], x: &[f64]) -> f64 {
        let mut w = self.approx(0, x);
        for i in 0..self.m {
            w += lam[i] * self.approx(i + 1, x);
            // min over y ≥ 0 of (c − λ) y + ½ y² = −½ max(0, λ − c)²
            let y = (lam[i] - self.c[i]).max(0.0);
            w -= 0.5 * y * y;
        }
        w
    }

    /// Solve the subproblem: maximise the concave dual over λ ≥ 0 and return
    /// x(λ).
    pub fn solve(&self) -> Vec<f64> {
        let lam = match self.m {
            0 => Vec::new(),
            1 => vec![self.bisect()],
            _ => self.ascend(),
        };
        self.x_of(&lam)
    }

    /// One constraint: the dual gradient falls with λ; find its zero.
    fn bisect(&self) -> f64 {
        let g = |l: f64| {
            let lam = [l];
            self.grad(&lam, &self.x_of(&lam))[0]
        };
        if g(0.0) <= 0.0 {
            return 0.0;
        }
        let mut hi = 1.0f64;
        let mut guard = 0;
        while g(hi) > 0.0 && guard < 200 {
            hi *= 2.0;
            guard += 1;
        }
        let mut lo = 0.0f64;
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if g(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo <= 1e-15 * hi.max(1e-300) {
                break;
            }
        }
        0.5 * (lo + hi)
    }

    /// Several constraints: projected gradient ascent with Barzilai–Borwein
    /// steps and a backtracking (Armijo) line search on the concave dual.
    fn ascend(&self) -> Vec<f64> {
        let m = self.m;
        let mut lam = vec![0.0; m];
        let x0 = self.x_of(&lam);
        let mut g = self.grad(&lam, &x0);
        let mut w = self.value(&lam, &x0);
        let mut step = 1.0f64;
        for _ in 0..5000 {
            // projected gradient norm
            let pg: f64 = (0..m)
                .map(|i| {
                    if lam[i] > 0.0 || g[i] > 0.0 {
                        g[i].abs()
                    } else {
                        0.0
                    }
                })
                .fold(0.0, f64::max);
            if pg < 1e-12 {
                break;
            }
            let mut t = step;
            let mut accepted = false;
            for _ in 0..60 {
                let trial: Vec<f64> = (0..m).map(|i| (lam[i] + t * g[i]).max(0.0)).collect();
                let xt = self.x_of(&trial);
                let wt = self.value(&trial, &xt);
                let dec: f64 = (0..m).map(|i| g[i] * (trial[i] - lam[i])).sum();
                if wt >= w + 1e-4 * dec - 1e-14 * w.abs() {
                    let gt = self.grad(&trial, &xt);
                    let s: Vec<f64> = (0..m).map(|i| trial[i] - lam[i]).collect();
                    let yv: Vec<f64> = (0..m).map(|i| g[i] - gt[i]).collect();
                    let sy: f64 = s.iter().zip(&yv).map(|(a, b)| a * b).sum();
                    let ss: f64 = s.iter().map(|a| a * a).sum();
                    step = if sy > 1e-300 {
                        (ss / sy).clamp(1e-12, 1e12)
                    } else {
                        2.0 * t
                    };
                    lam = trial;
                    g = gt;
                    w = wt;
                    accepted = true;
                    break;
                }
                t *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        lam
    }
}
