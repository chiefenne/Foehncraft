//! Flexible GMRES (Saad 1993) with a right preconditioner that may change
//! from step to step, restarted, in a scaled norm.
//!
//! Dot products are summed in blocks of fixed length combined by a fixed
//! tree ([`foehncraft_core::repro`]), so the iterates are the same bits on
//! any number of threads (D31).

use foehncraft_core::repro::{BLOCK, block_sum, combine_block_sums};
use rayon::prelude::*;

/// Entries per parallel task of a vector update.
const CHUNK: usize = 16 * BLOCK;

/// Σ x y in the fixed order.
pub fn dot(x: &[f64], y: &[f64]) -> f64 {
    let one = |(a, b): (&[f64], &[f64])| {
        let mut t = [0.0; BLOCK];
        for ((t, a), b) in t.iter_mut().zip(a).zip(b) {
            *t = a * b;
        }
        block_sum(&t[..a.len()])
    };
    let sums: Vec<f64> = if x.len() < 2 * CHUNK {
        x.chunks(BLOCK).zip(y.chunks(BLOCK)).map(one).collect()
    } else {
        x.par_chunks(BLOCK)
            .zip(y.par_chunks(BLOCK))
            .with_min_len(16)
            .map(one)
            .collect()
    };
    combine_block_sums(&sums)
}

/// ‖x‖₂.
pub fn norm(x: &[f64]) -> f64 {
    dot(x, x).sqrt()
}

/// y ← y + a x.
pub fn axpy(a: f64, x: &[f64], y: &mut [f64]) {
    let one = |(y, x): (&mut [f64], &[f64])| {
        for (y, x) in y.iter_mut().zip(x) {
            *y += a * x;
        }
    };
    if y.len() < 2 * CHUNK {
        one((y, x));
    } else {
        y.par_chunks_mut(CHUNK)
            .zip(x.par_chunks(CHUNK))
            .for_each(one);
    }
}

/// When a linear solve stops.
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    /// Reduction of the scaled residual norm.
    pub tolerance: f64,
    /// Largest number of iterations.
    pub max_iterations: usize,
    /// Directions kept before a restart (two vectors of the size of the
    /// state each).
    pub restart: usize,
}

/// What a linear solve did.
#[derive(Debug, Clone, Default)]
pub struct History {
    /// Scaled residual norm over that of the right-hand side, before the
    /// first iteration and after every one.
    pub residuals: Vec<f64>,
    /// The true residual reached the tolerance.
    pub converged: bool,
}

impl History {
    /// Iterations.
    pub fn iterations(&self) -> usize {
        self.residuals.len().saturating_sub(1)
    }

    /// The last relative residual.
    pub fn last(&self) -> f64 {
        self.residuals.last().copied().unwrap_or(0.0)
    }
}

/// Solves A x = b from x = 0. `apply` is A, `precondition` an approximate
/// A⁻¹; `watch` sees the iteration and the relative residual, and stops the
/// solve when it returns false.
pub fn fgmres(
    mut apply: impl FnMut(&[f64]) -> Vec<f64>,
    mut precondition: impl FnMut(&[f64]) -> Vec<f64>,
    b: &[f64],
    limits: Limits,
    mut watch: impl FnMut(usize, f64) -> bool,
) -> (Vec<f64>, History) {
    let n = b.len();
    let mut x = vec![0.0; n];
    let size = norm(b);
    let mut history = History {
        residuals: vec![if size > 0.0 { 1.0 } else { 0.0 }],
        converged: size == 0.0,
    };
    if size == 0.0 || !size.is_finite() {
        return (x, history);
    }
    let restart = limits.restart.max(1);
    let mut r = b.to_vec();
    let mut beta = size;
    let mut done = 0;
    'cycles: while done < limits.max_iterations {
        let mut v = vec![scaled(&r, 1.0 / beta)];
        let mut z: Vec<Vec<f64>> = Vec::new();
        // the Hessenberg matrix by columns, made triangular by rotations
        let mut h: Vec<Vec<f64>> = Vec::new();
        let (mut cs, mut sn): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
        let mut g = vec![beta];
        let mut stop = false;
        for j in 0..restart {
            let zj = precondition(&v[j]);
            let mut w = apply(&zj);
            z.push(zj);
            let start = norm(&w);
            let mut col = vec![0.0; j + 2];
            for (i, vi) in v.iter().enumerate() {
                let a = dot(&w, vi);
                col[i] = a;
                axpy(-a, vi, &mut w);
            }
            let mut hj = norm(&w);
            if hj < 0.5 * start {
                // cancellation: once more (Kahan's "twice is enough")
                for (i, vi) in v.iter().enumerate() {
                    let a = dot(&w, vi);
                    col[i] += a;
                    axpy(-a, vi, &mut w);
                }
                hj = norm(&w);
            }
            col[j + 1] = hj;
            for i in 0..j {
                let t = cs[i] * col[i] + sn[i] * col[i + 1];
                col[i + 1] = -sn[i] * col[i] + cs[i] * col[i + 1];
                col[i] = t;
            }
            let d = col[j].hypot(hj);
            if !d.is_finite() || d == 0.0 {
                z.pop();
                break;
            }
            let (c, s) = (col[j] / d, hj / d);
            col[j] = d;
            cs.push(c);
            sn.push(s);
            g.push(-s * g[j]);
            g[j] *= c;
            h.push(col);
            done += 1;
            let res = g[j + 1].abs() / size;
            history.residuals.push(res);
            stop = !watch(done, res);
            if stop || res <= limits.tolerance || done >= limits.max_iterations || hj == 0.0 {
                break;
            }
            v.push(scaled(&w, 1.0 / hj));
        }
        let m = h.len();
        if m == 0 {
            break;
        }
        let mut y = vec![0.0; m];
        for i in (0..m).rev() {
            let s: f64 = (i + 1..m).map(|k| h[k][i] * y[k]).sum();
            y[i] = (g[i] - s) / h[i][i];
        }
        for (a, zi) in y.iter().zip(&z) {
            axpy(*a, zi, &mut x);
        }
        // the true residual for the next cycle and the verdict
        let ax = apply(&x);
        r = b.to_vec();
        axpy(-1.0, &ax, &mut r);
        let old = beta;
        beta = norm(&r);
        if let Some(last) = history.residuals.last_mut() {
            *last = beta / size;
        }
        if beta <= limits.tolerance * size {
            history.converged = true;
            break;
        }
        // no progress over a whole cycle: round-off, or the preconditioner
        // does not fit the matrix
        if stop || !beta.is_finite() || beta > 0.999 * old {
            break 'cycles;
        }
    }
    (x, history)
}

fn scaled(x: &[f64], a: f64) -> Vec<f64> {
    if x.len() < 2 * CHUNK {
        x.iter().map(|v| a * v).collect()
    } else {
        x.par_iter().with_min_len(CHUNK).map(|v| a * v).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A non-symmetric tridiagonal system with a changing preconditioner.
    #[test]
    fn solves_a_convection_problem() {
        let n = 400;
        let a = |x: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|i| {
                    let l = if i > 0 { x[i - 1] } else { 0.0 };
                    let r = if i + 1 < n { x[i + 1] } else { 0.0 };
                    2.5 * x[i] - 1.7 * l - 0.6 * r
                })
                .collect()
        };
        let want: Vec<f64> = (0..n).map(|i| (0.1 * i as f64).sin()).collect();
        let b = a(&want);
        let mut k = 0;
        let limits = Limits {
            tolerance: 1e-12,
            max_iterations: 500,
            restart: 30,
        };
        let prec = |r: &[f64]| {
            k += 1;
            r.iter().map(|v| v / (2.5 + 0.1 * (k % 3) as f64)).collect()
        };
        let (x, h) = fgmres(a, prec, &b, limits, |_, _| true);
        assert!(h.converged, "{:?}", h.last());
        let e = x
            .iter()
            .zip(&want)
            .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        assert!(e < 1e-9, "{e:e}");
    }

    #[test]
    fn a_zero_right_hand_side_needs_no_iteration() {
        let limits = Limits {
            tolerance: 1e-10,
            max_iterations: 10,
            restart: 5,
        };
        let id = |x: &[f64]| x.to_vec();
        let (x, h) = fgmres(id, id, &[0.0; 7], limits, |_, _| true);
        assert!(h.converged && h.iterations() == 0 && x == [0.0; 7]);
    }
}
