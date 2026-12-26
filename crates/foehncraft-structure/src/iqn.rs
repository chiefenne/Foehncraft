//! The fixed-point iteration of a partitioned coupling, accelerated by the
//! interface quasi-Newton method with a least-squares model (IQN-ILS,
//! Degroote, Bathe & Vierendeels 2009, *Computers & Structures* 87) or by
//! dynamic Aitken relaxation (Küttler & Wall 2008, *Comput. Mech.* 43).
//!
//! The coupled step is the fixed point x = G(x) of one pass through the
//! flow and the structure. With x̃ᵏ = G(xᵏ) and the residual rᵏ = x̃ᵏ − xᵏ,
//! the differences to the newest pass, Vᵢ = rⁱ − rᵏ and Wᵢ = x̃ⁱ − x̃ᵏ, hold
//! what the passes have shown about G. IQN-ILS looks for the combination
//! that cancels the residual, min ‖V c + rᵏ‖, and takes
//! xᵏ⁺¹ = x̃ᵏ + W c. The columns of the last `reuse` time steps stay in the
//! set, newest first; a column that is nearly a combination of newer ones
//! (its part orthogonal to them is below `filter` of its length) is left
//! out (the QR filter of Haelterman et al. 2016, *Computers & Structures*
//! 171). The plain relaxed pass x + ω r is the start without columns.

/// How the passes are accelerated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Deserialize, serde::Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Method {
    /// Interface quasi-Newton, least squares.
    #[default]
    IqnIls,
    /// Dynamic relaxation with one factor.
    Aitken,
    /// The same factor in every pass.
    Constant,
}

impl Method {
    /// Name for the log and the results.
    pub fn name(self) -> &'static str {
        match self {
            Self::IqnIls => "iqn-ils",
            Self::Aitken => "aitken",
            Self::Constant => "constant",
        }
    }
}

/// The columns of one time step: Δr and Δx̃.
type Columns = Vec<(Vec<f64>, Vec<f64>)>;

/// The columns of the time steps before, newest first (for a restart file).
pub type Kept = Vec<Columns>;

/// The iteration over the time steps of a run.
#[derive(Debug, Clone, Default)]
pub struct Accelerator {
    /// Method.
    pub method: Method,
    /// First relaxation factor ω.
    pub omega: f64,
    /// Time steps whose columns are kept.
    pub reuse: usize,
    /// The filter for nearly dependent columns.
    pub filter: f64,
    /// Columns of the steps before, newest step first.
    past: Vec<Columns>,
    /// Columns of this step, newest first.
    now: Columns,
    /// The pass before: x̃ and r.
    last: Option<(Vec<f64>, Vec<f64>)>,
    /// Aitken's factor.
    factor: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// ‖a‖.
pub fn length(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

impl Accelerator {
    /// A new iteration.
    pub fn new(method: Method, omega: f64, reuse: usize, filter: f64) -> Self {
        Self {
            method,
            omega,
            reuse,
            filter,
            factor: omega,
            ..Self::default()
        }
    }

    /// The next input of the pass from the last one: `x` and G(x).
    pub fn next(&mut self, x: &[f64], gx: &[f64]) -> Vec<f64> {
        let r: Vec<f64> = gx.iter().zip(x).map(|(a, b)| a - b).collect();
        let diff =
            |a: &[f64], b: &[f64]| -> Vec<f64> { a.iter().zip(b).map(|(p, q)| p - q).collect() };
        let out = match self.method {
            Method::Constant => relax(x, &r, self.omega),
            Method::Aitken => {
                if let Some((_, r0)) = &self.last {
                    let d = diff(&r, r0);
                    let dd = dot(&d, &d);
                    if dd > 0.0 {
                        self.factor *= -dot(r0, &d) / dd;
                        // (a factor that explodes or vanishes says nothing)
                        self.factor = self.factor.signum() * self.factor.abs().clamp(1e-3, 2.0);
                    }
                }
                relax(x, &r, self.factor)
            }
            Method::IqnIls => {
                if let Some((g0, r0)) = &self.last {
                    // differences of neighbouring passes span the same space
                    // as those to the newest one, and stay valid later
                    self.now.insert(0, (diff(&r, r0), diff(gx, g0)));
                }
                self.quasi_newton(x, gx, &r)
            }
        };
        self.last = Some((gx.to_vec(), r));
        out
    }

    fn quasi_newton(&self, x: &[f64], gx: &[f64], r: &[f64]) -> Vec<f64> {
        // modified Gram–Schmidt, newest column first
        let mut q: Vec<Vec<f64>> = Vec::new();
        let mut rr: Vec<Vec<f64>> = Vec::new();
        let mut w: Vec<&Vec<f64>> = Vec::new();
        for (v, dg) in self.now.iter().chain(self.past.iter().flatten()) {
            if q.len() >= x.len() {
                break;
            }
            let full = length(v);
            let mut p = v.clone();
            let mut col = Vec::with_capacity(q.len() + 1);
            for e in &q {
                let c = dot(e, &p);
                for (a, b) in p.iter_mut().zip(e) {
                    *a -= c * b;
                }
                col.push(c);
            }
            let rest = length(&p);
            if rest.is_nan() || rest <= self.filter * full || rest <= 0.0 {
                continue;
            }
            for a in &mut p {
                *a /= rest;
            }
            col.push(rest);
            q.push(p);
            rr.push(col);
            w.push(dg);
        }
        if q.is_empty() {
            return relax(x, r, self.omega);
        }
        // R c = −Qᵀ r, from the last column back
        let k = q.len();
        let mut c: Vec<f64> = q.iter().map(|e| -dot(e, r)).collect();
        for j in (0..k).rev() {
            c[j] /= rr[j][j];
            let cj = c[j];
            for (ci, rij) in c.iter_mut().zip(&rr[j]).take(j) {
                *ci -= rij * cj;
            }
        }
        let mut out = gx.to_vec();
        for (cj, dg) in c.iter().zip(&w) {
            for (o, d) in out.iter_mut().zip(dg.iter()) {
                *o += cj * d;
            }
        }
        out
    }

    /// The time step is done: its columns join the kept ones.
    pub fn finish(&mut self) {
        let now = std::mem::take(&mut self.now);
        if self.reuse > 0 && !now.is_empty() {
            self.past.insert(0, now);
            self.past.truncate(self.reuse);
        }
        self.last = None;
        self.factor = self.omega;
    }

    /// Forgets every column: the coupling has changed (a contact opened or
    /// closed, another time step).
    pub fn forget(&mut self) {
        self.past.clear();
        self.now.clear();
        self.last = None;
        self.factor = self.omega;
    }

    /// The columns of the steps before (for a restart file).
    pub fn kept(&self) -> &Kept {
        &self.past
    }

    /// Takes the columns back from a restart file.
    pub fn restore(&mut self, past: Kept) {
        self.forget();
        self.past = past;
    }
}

fn relax(x: &[f64], r: &[f64], w: f64) -> Vec<f64> {
    x.iter().zip(r).map(|(a, b)| a + w * b).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// G(x) = A x + b with an A whose spectral radius is far above 1: the
    /// plain pass diverges, as with a light structure in a dense fluid.
    fn pass(x: &[f64]) -> Vec<f64> {
        let n = x.len();
        (0..n)
            .map(|i| {
                let near = if i > 0 { x[i - 1] } else { 0.0 };
                1.0 + i as f64 - (6.0 / (1.0 + i as f64)) * x[i] + 0.3 * near
            })
            .collect()
    }

    fn passes(a: &mut Accelerator, limit: usize) -> usize {
        let mut x = vec![0.0; 12];
        for k in 1..=limit {
            let g = pass(&x);
            let r: Vec<f64> = g.iter().zip(&x).map(|(a, b)| a - b).collect();
            if length(&r) < 1e-10 {
                a.finish();
                return k;
            }
            x = a.next(&x, &g);
        }
        usize::MAX
    }

    #[test]
    fn quasi_newton_converges_where_the_plain_pass_diverges() {
        let mut plain = Accelerator::new(Method::Constant, 1.0, 0, 1e-10);
        assert_eq!(passes(&mut plain, 200), usize::MAX);
        // a linear problem of 12 unknowns: at most 12 directions to learn
        let mut iqn = Accelerator::new(Method::IqnIls, 0.1, 2, 1e-10);
        let first = passes(&mut iqn, 40);
        assert!(first <= 16, "{first} passes");
        // the kept columns make the next step cheaper
        let second = passes(&mut iqn, 40);
        assert!(second < first, "{second} passes after {first}");
        let mut aitken = Accelerator::new(Method::Aitken, 0.1, 0, 0.0);
        assert!(passes(&mut aitken, 400) < 400);
    }
}
