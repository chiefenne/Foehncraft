//! Conjugate gradients with an incomplete Cholesky factor, for solid parts
//! whose direct factor would not fit into the memory: the factor of a
//! compact three-dimensional part grows with n^(4/3), the matrix with n.
//!
//! The factor has the pattern of the matrix (IC(0), Meijerink & van der
//! Vorst 1977). Where a pivot is not positive, the factorisation starts
//! again with a larger multiple of the diagonal added (Manteuffel 1980).

use crate::sparse::{SymCsc, dot};

/// An incomplete Cholesky factor A ≈ L Lᵀ, the rows of L in the layout of
/// the columns of the upper triangle.
#[derive(Debug, Clone)]
pub struct Incomplete {
    vals: Vec<f64>,
    /// The multiple of the diagonal that was added.
    pub shift: f64,
}

impl Incomplete {
    /// The factor of `a`; `None` when no shift up to the diagonal itself
    /// gives positive pivots (a singular or an indefinite matrix).
    pub fn factor(a: &SymCsc) -> Option<Self> {
        let mut shift = 0.0;
        while shift <= 1.0 {
            if let Some(vals) = Self::attempt(a, shift) {
                return Some(Self { vals, shift });
            }
            shift = if shift == 0.0 { 1e-3 } else { 4.0 * shift };
        }
        None
    }

    fn attempt(a: &SymCsc, shift: f64) -> Option<Vec<f64>> {
        let mut l = vec![0.0; a.vals.len()];
        for j in 0..a.n {
            let (lo, hi) = (a.colptr[j], a.colptr[j + 1]);
            if hi == lo || a.rowidx[hi - 1] != j {
                return None;
            }
            for p in lo..hi {
                let i = a.rowidx[p];
                // Σ_k l_ik l_jk over the common entries k < i
                let (mut x, ex) = (a.colptr[i], a.colptr[i + 1] - 1);
                let mut y = lo;
                let mut s = a.vals[p];
                if i == j {
                    s += shift * a.vals[p];
                }
                while x < ex && y < p {
                    match a.rowidx[x].cmp(&a.rowidx[y]) {
                        std::cmp::Ordering::Less => x += 1,
                        std::cmp::Ordering::Greater => y += 1,
                        std::cmp::Ordering::Equal => {
                            s -= l[x] * l[y];
                            x += 1;
                            y += 1;
                        }
                    }
                }
                l[p] = if i == j {
                    // (a pivot lost in the rounding of its row counts as
                    // not positive)
                    if s.is_nan() || s <= 1e-12 * a.vals[p] {
                        return None;
                    }
                    s.sqrt()
                } else {
                    s / l[a.colptr[i + 1] - 1]
                };
            }
        }
        Some(l)
    }

    /// Solves L Lᵀ z = r.
    fn apply(&self, a: &SymCsc, r: &[f64], z: &mut [f64]) {
        for j in 0..a.n {
            let (lo, d) = (a.colptr[j], a.colptr[j + 1] - 1);
            let mut s = r[j];
            for p in lo..d {
                s -= self.vals[p] * z[a.rowidx[p]];
            }
            z[j] = s / self.vals[d];
        }
        for j in (0..a.n).rev() {
            let (lo, d) = (a.colptr[j], a.colptr[j + 1] - 1);
            z[j] /= self.vals[d];
            let x = z[j];
            for p in lo..d {
                z[a.rowidx[p]] -= self.vals[p] * x;
            }
        }
    }
}

/// What a solve took.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Solve {
    /// Iterations.
    pub iterations: usize,
    /// ‖b − A x‖ / ‖b‖ at the end.
    pub residual: f64,
}

/// Solves `a x = b` to ‖b − A x‖ ≤ `tol` ‖b‖ from x = 0; `Err` with the
/// residual reached when `max_iter` iterations do not suffice.
pub fn solve(
    a: &SymCsc,
    m: &Incomplete,
    b: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<(Vec<f64>, Solve), Solve> {
    let norm = dot(b, b).sqrt();
    let mut x = vec![0.0; a.n];
    let mut done = Solve {
        iterations: 0,
        residual: 0.0,
    };
    if norm == 0.0 {
        return Ok((x, done));
    }
    let mut r = b.to_vec();
    let mut z = vec![0.0; a.n];
    m.apply(a, &r, &mut z);
    let mut p = z.clone();
    let mut q = vec![0.0; a.n];
    let mut rz = dot(&r, &z);
    for k in 1..=max_iter {
        a.mul(&p, &mut q);
        let alpha = rz / dot(&p, &q);
        for i in 0..a.n {
            x[i] += alpha * p[i];
            r[i] -= alpha * q[i];
        }
        done = Solve {
            iterations: k,
            residual: dot(&r, &r).sqrt() / norm,
        };
        if done.residual <= tol {
            return Ok((x, done));
        }
        if !done.residual.is_finite() {
            return Err(done);
        }
        m.apply(a, &r, &mut z);
        let next = dot(&r, &z);
        let beta = next / rz;
        rz = next;
        for i in 0..a.n {
            p[i] = z[i] + beta * p[i];
        }
    }
    Err(done)
}
