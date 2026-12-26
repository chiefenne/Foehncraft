//! The linear systems of the linearised residual, the adjoint
//! (∂R/∂q)ᵀ λ = b and the tangent (∂R/∂q) q̇ = b, and Newton's method on
//! the residual itself in real and in complex arithmetic.

use crate::krylov::{self, History, Limits};
use crate::model::{Inputs, Model, Vector};
use crate::precondition::{Settings, Simple};
use crate::reverse::Linearisation;
use anyhow::Result;
use foehncraft_core::Complex;

/// The sizes of the unknowns: a velocity U, the pressure ρU², the flux
/// ρU|S| of each face. Residuals of the transposed system are measured in
/// them, those of the forward system in their duals.
#[derive(Debug, Clone)]
pub struct Scales {
    u: f64,
    p: f64,
    m: Vec<f64>,
    /// The size of a momentum row, ρU² times a mean face.
    force: f64,
    /// The size of a continuity or flux row, ρU times a mean face.
    flow: f64,
    cells: usize,
}

impl Scales {
    /// The scales of the state of `lin`: U from the face fluxes (their
    /// root mean square over the areas), at least the viscous velocity.
    pub fn of(lin: &Linearisation) -> Self {
        let d = lin.model.disc;
        let area = |f: usize| {
            let s = d.face_area.get(f);
            (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
        };
        let (mut a2, mut m2, mut rho) = (0.0, 0.0, 0.0);
        for f in 0..d.n_faces {
            let a = area(f);
            a2 += (a * lin.x.rho[f]).powi(2);
            m2 += lin.q.m[f].powi(2);
            rho += lin.x.rho[f];
        }
        rho /= d.n_faces as f64;
        let volume: f64 = d.cell_volume.iter().sum();
        let floor = lin.x.mu.iter().copied().fold(0.0, f64::max) / (rho * volume.cbrt());
        let u = (m2 / a2).sqrt().max(1e-3 * floor);
        // slow flow: the pressure is viscous, μU/L, above ρU²
        let p = rho * u * u.max(floor);
        let mean = (0..d.n_faces).map(area).sum::<f64>() / d.n_faces as f64;
        Self {
            u,
            p,
            force: p * mean,
            flow: rho * u * mean,
            m: (0..d.n_faces).map(|f| rho * u * area(f)).collect(),
            cells: d.n_cells,
        }
    }

    /// The flat array of `v`, each entry times its scale (`dual` false) or
    /// over it.
    fn flat(&self, v: &Vector<f64>, dual: bool) -> Vec<f64> {
        let s = |x: f64| if dual { 1.0 / x } else { x };
        let (su, sp) = (s(self.u), s(self.p));
        let mut out = Vec::with_capacity(4 * v.p.len() + v.m.len());
        out.extend(v.u.iter().flatten().map(|x| x * su));
        out.extend(v.p.iter().map(|x| x * sp));
        out.extend(v.m.iter().zip(&self.m).map(|(x, &m)| x * s(m)));
        out
    }

    /// The vector of the flat array `x`, the inverse of [`Self::flat`].
    fn vector(&self, x: &[f64], dual: bool) -> Vector<f64> {
        let s = |x: f64| if dual { x } else { 1.0 / x };
        let (su, sp) = (s(self.u), s(self.p));
        let n = self.cells;
        Vector {
            u: x[..3 * n]
                .as_chunks::<3>()
                .0
                .iter()
                .map(|v| [v[0] * su, v[1] * su, v[2] * su])
                .collect(),
            p: x[3 * n..4 * n].iter().map(|v| v * sp).collect(),
            m: x[4 * n..]
                .iter()
                .zip(&self.m)
                .map(|(v, &m)| v * s(m))
                .collect(),
        }
    }
}

/// Solves (∂R/∂q)ᵀ λ = b.
pub fn adjoint(
    lin: &Linearisation,
    prec: &Simple,
    scales: &Scales,
    b: &Vector<f64>,
    limits: Limits,
    watch: impl FnMut(usize, f64) -> bool,
) -> (Vector<f64>, History) {
    // the rows are cotangents of the state: times its scales; λ is kept
    // in its own units, times the scales of the state all the same (the
    // residual of a unit of state)
    let (x, h) = krylov::fgmres(
        |l| {
            let l = scales.vector(l, true);
            scales.flat(&lin.pullback(&l, None).0, false)
        },
        |r| scales.flat(&prec.apply_transposed(&scales.vector(r, false)), true),
        &scales.flat(b, false),
        limits,
        watch,
    );
    (scales.vector(&x, true), h)
}

/// Solves (∂R/∂q) q̇ = b.
pub fn tangent(
    lin: &Linearisation,
    prec: &Simple,
    scales: &Scales,
    b: &Vector<f64>,
    limits: Limits,
    watch: impl FnMut(usize, f64) -> bool,
) -> Result<(Vector<f64>, History)> {
    let mut failed = None;
    let (x, h) = krylov::fgmres(
        |q| match lin.push(&scales.vector(q, true), None) {
            Ok(r) => scales.rows(&r),
            Err(e) => {
                failed = Some(e);
                vec![f64::NAN; q.len()]
            }
        },
        |r| scales.flat(&prec.apply(&scales.unrows(r)), true),
        &scales.rows(b),
        limits,
        watch,
    );
    match failed {
        Some(e) => Err(e),
        None => Ok((scales.vector(&x, true), h)),
    }
}

impl Scales {
    /// The flat residual, each row over its size.
    pub fn rows(&self, r: &Vector<f64>) -> Vec<f64> {
        let (su, sm) = (self.force, self.flow);
        let mut out = Vec::with_capacity(4 * r.p.len() + r.m.len());
        out.extend(r.u.iter().flatten().map(|x| x / su));
        out.extend(r.p.iter().map(|x| x / sm));
        out.extend(r.m.iter().map(|x| x / sm));
        out
    }

    fn unrows(&self, x: &[f64]) -> Vector<f64> {
        let (su, sm) = (self.force, self.flow);
        let n = self.cells;
        Vector {
            u: x[..3 * n]
                .as_chunks::<3>()
                .0
                .iter()
                .map(|v| [v[0] * su, v[1] * su, v[2] * su])
                .collect(),
            p: x[3 * n..4 * n].iter().map(|v| v * sm).collect(),
            m: x[4 * n..].iter().map(|v| v * sm).collect(),
        }
    }
}

/// What Newton's method did.
#[derive(Debug, Clone, Default)]
pub struct NewtonReport {
    /// Largest scaled residual before the first step and after every one.
    pub residuals: Vec<f64>,
    /// Iterations of the linear solves together.
    pub linear_iterations: usize,
}

/// True while Newton's method makes progress: `size` is below the last
/// residual (never true for a NaN).
fn falls(size: f64, report: &NewtonReport) -> bool {
    report.residuals.last().is_none_or(|&last| size < last)
}

fn largest(v: &[f64]) -> f64 {
    v.iter().fold(
        0.0,
        |m, x| if x.is_nan() { f64::NAN } else { m.max(x.abs()) },
    )
}

/// Newton's method on R(q; x) = 0 from a state near the solution, until the
/// largest scaled residual is below `tolerance` or stops falling: takes a
/// state that the flow solver left at 10⁻⁶ to round-off, whatever its
/// algorithm. A step that raises the residual is not taken.
pub fn newton(
    model: &Model,
    x: &Inputs<f64>,
    q: &Vector<f64>,
    settings: Settings,
    limits: Limits,
    tolerance: f64,
    steps: usize,
) -> Result<(Vector<f64>, NewtonReport)> {
    let mut q = q.clone();
    let mut report = NewtonReport::default();
    for _ in 0..=steps {
        let step;
        let size;
        {
            let lin = Linearisation::new(model, x, &q, false)?;
            let scales = Scales::of(&lin);
            size = largest(&scales.rows(&lin.residual));
            if !falls(size, &report) {
                break;
            }
            report.residuals.push(size);
            if size <= tolerance || report.residuals.len() > steps {
                break;
            }
            let prec = Simple::new(&lin, settings)?;
            let b = lin.residual.convert(|r| -r);
            let (dq, h) = tangent(&lin, &prec, &scales, &b, limits, |_, _| true)?;
            report.linear_iterations += h.iterations();
            step = q.zip(&dq, |a, b| a + b);
        }
        // the step counts only when it lowers the residual
        let lin = Linearisation::new(model, x, &step, false)?;
        let after = largest(&Scales::of(&lin).rows(&lin.residual));
        if !falls(after, &report) {
            break;
        }
        drop(lin);
        q = step;
    }
    Ok((q, report))
}

/// Solves R(q; x) = 0 in **complex arithmetic** for complex inputs x near
/// the real solution `q`: Newton's method with the residual of complex
/// numbers and the real Jacobian. At convergence q(x + i h ẋ) satisfies the
/// nonlinear complex equations to round-off, whatever the quality of the
/// linear solves, so Im q/h is the exact derivative of the discrete
/// solution (steps 3 and 5 of the ladder D222) and shares no derivative
/// code with the adjoint. Returns the state and the largest scaled
/// imaginary residual over `step` (the h of the complex step) before each
/// iteration.
pub fn complex(
    model: &Model,
    x: &Inputs<Complex>,
    q: &Vector<f64>,
    settings: Settings,
    limits: Limits,
    step: f64,
    iterations: usize,
) -> Result<(Vector<Complex>, NewtonReport)> {
    let real = x.convert(|v| v.re);
    let lin = Linearisation::new(model, &real, q, false)?;
    let scales = Scales::of(&lin);
    let prec = Simple::new(&lin, settings)?;
    let mut z = q.convert(|v| Complex::new(v, 0.0));
    let mut report = NewtonReport::default();
    let mut best: Option<Vector<Complex>> = None;
    for k in 0..=iterations {
        let (_, r) = model.evaluate(x, &z)?;
        let im = r.convert(|v| -v.im / step);
        let size = largest(&scales.rows(&im));
        if !falls(size, &report) {
            break;
        }
        report.residuals.push(size);
        best = Some(z.clone());
        if k == iterations || size == 0.0 {
            break;
        }
        let (dz, h) = tangent(&lin, &prec, &scales, &im, limits, |_, _| true)?;
        report.linear_iterations += h.iterations();
        z = z.zip(&dz, |a, b| Complex::new(a.re, a.im + step * b));
    }
    Ok((best.unwrap_or(z), report))
}
