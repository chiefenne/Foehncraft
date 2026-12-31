//! Large deflections and buckling of solids (step 41, stage R4).
//!
//! A thin moulded part does not always warp a little. Its shrinkage can
//! put its middle under compression until it snaps into a bowl or a
//! saddle, and from there on the small-deflection answer is wrong by any
//! factor. Two analyses see that:
//!
//! - **The buckling factor.** With the stress σ₀ of the linear static
//!   answer, the stiffness against a further small displacement is
//!   K + λ K_σ(σ₀) for λ times the loads; K_σ is the stress (geometric)
//!   stiffness ∫ ∇Nᵀ σ₀ ∇N dV. The part buckles at the smallest positive λ
//!   of (K + λ K_σ) φ = 0 (Bathe, *Finite Element Procedures*, 2nd ed.
//!   (2014), section 6.8.2; Cook, Malkus, Plesha & Witt, *Concepts and
//!   Applications of Finite Element Analysis*, 4th ed. (2002), chapter 18).
//!   A factor below 1 says: these loads, the shrinkage among them, buckle
//!   the part. The eigenproblem is solved by Lanczos steps on K⁻¹(−K_σ),
//!   which is symmetric in the inner product of K, with full
//!   reorthogonalisation (Parlett, *The Symmetric Eigenvalue Problem*,
//!   1998, chapter 13).
//! - **Large deflection.** The total Lagrangian form with the strain of
//!   Green and Lagrange, E = ½ (FᵀF − I), F = I + ∇u, and the second
//!   Piola-Kirchhoff stress S = D (E − E_th) (the material of St. Venant
//!   and Kirchhoff: large displacements and rotations, small strains;
//!   Bathe, sections 6.2 and 6.3). The loads, the thermal strains and the
//!   prescribed displacements grow in steps; every step is solved by
//!   Newton's method with the full tangent, the material and the stress
//!   stiffness. The loads keep their direction (a pressure does not follow
//!   the surface).
//!
//! Both are for models of solid elements only. A part that is perfectly
//! flat does not leave its plane in a large-deflection run, however far
//! past its buckling load it is: it needs a small imperfection, which the
//! case reader takes from the first buckling shape.

use crate::analysis::{PIVOT_TOL, dof_name};
use crate::eigen::tridiagonal;
use crate::ldlt::Ldlt;
use crate::model::{DOFS, Model};
use crate::solid::{self, Kind};
use crate::sparse::{Assembly, SymCsc, dot};
use crate::{Error, codes};

/// Settings of a large-deflection solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LargeSettings {
    /// Load steps: the loads grow in this many equal parts.
    pub steps: usize,
    /// A step has converged when the last correction is below this share
    /// of the largest displacement.
    pub tolerance: f64,
    /// Most Newton iterations in a step.
    pub max_iterations: usize,
}

impl Default for LargeSettings {
    fn default() -> Self {
        Self {
            steps: 10,
            tolerance: 1e-9,
            max_iterations: 30,
        }
    }
}

/// One load step of a large-deflection solve.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct LoadStep {
    /// Share of the loads reached.
    pub factor: f64,
    /// Newton iterations taken.
    pub iterations: usize,
    /// Largest displacement of a node (m).
    pub max_displacement: f64,
    /// Negative pivots of the tangent: 0 on a stable path.
    pub negative_pivots: usize,
}

/// The result of a large-deflection solve.
#[derive(Debug, Clone)]
pub struct Large {
    /// Displacements of every unknown at the full loads.
    pub u: Vec<f64>,
    /// The load steps.
    pub steps: Vec<LoadStep>,
    /// Reactions at every unknown: internal forces minus loads.
    pub reactions: Vec<f64>,
}

/// One buckling shape.
#[derive(Debug, Clone)]
pub struct BucklingMode {
    /// The loads times this factor buckle the part.
    pub factor: f64,
    /// The shape (every unknown), largest translation 1.
    pub shape: Vec<f64>,
    /// Residual estimate of the pair.
    pub residual: f64,
}

/// The result of a buckling analysis.
#[derive(Debug, Clone)]
pub struct Buckling {
    /// The shapes, smallest factor first.
    pub modes: Vec<BucklingMode>,
    /// Every shape met the tolerance.
    pub converged: bool,
    /// Lanczos steps taken.
    pub steps: usize,
    /// The linear displacements under the loads (every unknown).
    pub u: Vec<f64>,
}

fn solids_only(model: &Model, what: &str) -> Result<(), Error> {
    if !model.beams.is_empty() || !model.shells.is_empty() {
        return Err(Error::new(
            codes::CASE,
            format!("{what} is for models of solid elements only; this one has beams or plates"),
        ));
    }
    if model.solids.is_empty() {
        return Err(Error::new(
            codes::CASE,
            format!("{what} needs solid elements (`[[solids]]`)"),
        ));
    }
    Ok(())
}

/// The unknowns of a solid element among all unknowns of the model.
fn unknowns(model: &Model, e: usize) -> Vec<usize> {
    model.solids[e]
        .used()
        .iter()
        .flat_map(|&n| (0..3).map(move |d| DOFS * n + d))
        .collect()
}

fn as_matrix(s: &[f64; 6]) -> [[f64; 3]; 3] {
    [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]]
}

/// What an element needs from the model.
struct Element<'a> {
    kind: Kind,
    x: &'a [[f64; 3]],
    d: &'a [[f64; 6]; 6],
    unit: &'a [f64; 6],
    /// Thermal strain α ΔT at the nodes (empty: none).
    strain: &'a [f64],
}

impl Element<'_> {
    /// Tangent stiffness (row-major) and internal forces for the
    /// displacements `u` (3 per node) with `share` of the thermal strain.
    fn tangent(&self, u: &[f64], share: f64) -> Result<(Vec<f64>, Vec<f64>), String> {
        let nn = self.kind.nodes();
        let nd = 3 * nn;
        let mut k = vec![0.0; nd * nd];
        let mut f = vec![0.0; nd];
        for (pt, w) in solid::rule(self.kind) {
            let (n, g, det) = solid::gradients(self.kind, self.x, pt)?;
            let wd = w * det;
            // deformation gradient
            let mut fg = [[0.0; 3]; 3];
            for (i, row) in fg.iter_mut().enumerate() {
                row[i] = 1.0;
                for a in 0..nn {
                    for (c, v) in row.iter_mut().enumerate() {
                        *v += u[3 * a + i] * g[a][c];
                    }
                }
            }
            // Green-Lagrange strain, engineering shears
            let c = |i: usize, j: usize| (0..3).map(|m| fg[m][i] * fg[m][j]).sum::<f64>();
            let mut e = [
                0.5 * (c(0, 0) - 1.0),
                0.5 * (c(1, 1) - 1.0),
                0.5 * (c(2, 2) - 1.0),
                c(0, 1),
                c(1, 2),
                c(2, 0),
            ];
            let eth: f64 = share
                * self
                    .strain
                    .iter()
                    .zip(&n[..nn])
                    .map(|(a, b)| a * b)
                    .sum::<f64>();
            for i in 0..6 {
                e[i] -= eth * self.unit[i];
            }
            let mut s = [0.0; 6];
            for i in 0..6 {
                s[i] = (0..6).map(|l| self.d[i][l] * e[l]).sum();
            }
            let sm = as_matrix(&s);
            // B of node a for the unknown along m (6 values)
            let b = |a: usize, m: usize| {
                [
                    fg[m][0] * g[a][0],
                    fg[m][1] * g[a][1],
                    fg[m][2] * g[a][2],
                    fg[m][0] * g[a][1] + fg[m][1] * g[a][0],
                    fg[m][1] * g[a][2] + fg[m][2] * g[a][1],
                    fg[m][2] * g[a][0] + fg[m][0] * g[a][2],
                ]
            };
            let bs: Vec<[[f64; 6]; 3]> = (0..nn).map(|a| [b(a, 0), b(a, 1), b(a, 2)]).collect();
            let dbs: Vec<[[f64; 6]; 3]> = bs
                .iter()
                .map(|ba| {
                    let mut r = [[0.0; 6]; 3];
                    for m in 0..3 {
                        for i in 0..6 {
                            r[m][i] = (0..6).map(|l| self.d[i][l] * ba[m][l]).sum();
                        }
                    }
                    r
                })
                .collect();
            for a in 0..nn {
                for m in 0..3 {
                    let row = 3 * a + m;
                    f[row] += wd * (0..6).map(|i| bs[a][m][i] * s[i]).sum::<f64>();
                    for bn in 0..nn {
                        // stress stiffness: the same for the three axes
                        let mut gs = 0.0;
                        for i in 0..3 {
                            for j in 0..3 {
                                gs += g[a][i] * sm[i][j] * g[bn][j];
                            }
                        }
                        k[row * nd + 3 * bn + m] += wd * gs;
                        for q in 0..3 {
                            let v: f64 = (0..6).map(|i| bs[a][m][i] * dbs[bn][q][i]).sum();
                            k[row * nd + 3 * bn + q] += wd * v;
                        }
                    }
                }
            }
        }
        Ok((k, f))
    }

    /// The stress stiffness of the linear stress under the displacements
    /// `u` and the thermal strain.
    fn stress_stiffness(&self, u: &[f64]) -> Result<Vec<f64>, String> {
        let nn = self.kind.nodes();
        let nd = 3 * nn;
        let mut k = vec![0.0; nd * nd];
        for (pt, w) in solid::rule(self.kind) {
            let (n, g, det) = solid::gradients(self.kind, self.x, pt)?;
            let wd = w * det;
            let mut e = [0.0; 6];
            for a in 0..nn {
                let b = solid::b_node(g[a]);
                for i in 0..6 {
                    for c in 0..3 {
                        e[i] += b[i][c] * u[3 * a + c];
                    }
                }
            }
            let eth: f64 = self.strain.iter().zip(&n[..nn]).map(|(a, b)| a * b).sum();
            for i in 0..6 {
                e[i] -= eth * self.unit[i];
            }
            let mut s = [0.0; 6];
            for i in 0..6 {
                s[i] = (0..6).map(|l| self.d[i][l] * e[l]).sum();
            }
            let sm = as_matrix(&s);
            for a in 0..nn {
                for bn in 0..nn {
                    let mut gs = 0.0;
                    for i in 0..3 {
                        for j in 0..3 {
                            gs += g[a][i] * sm[i][j] * g[bn][j];
                        }
                    }
                    for m in 0..3 {
                        k[(3 * a + m) * nd + 3 * bn + m] += wd * gs;
                    }
                }
            }
        }
        Ok(k)
    }
}

fn bad_element(model: &Model, e: usize, m: String) -> Error {
    let c = model.nodes[model.solids[e].nodes[0]];
    Error::new(
        codes::CASE,
        format!(
            "solid element {e} (first node at ({}, {}, {})): {m}",
            c[0], c[1], c[2]
        ),
    )
}

/// The loads that do not come from a strain: nodal forces and the loads
/// on faces (every unknown).
fn dead_loads(model: &Model) -> Vec<f64> {
    let mut f = model.forces.clone();
    f.resize(model.dofs(), 0.0);
    for l in &model.face_loads {
        let x: Vec<[f64; 3]> = l.used().iter().map(|&n| model.nodes[n]).collect();
        let (fg, _) = solid::face_load(&x, l.q, l.pressure);
        for (a, &nd) in l.used().iter().enumerate() {
            for d in 0..3 {
                f[DOFS * nd + d] += fg[3 * a + d];
            }
        }
    }
    f
}

fn largest_translation(model: &Model, u: &[f64]) -> f64 {
    (0..model.nodes.len())
        .map(|n| (0..3).map(|d| u[DOFS * n + d].powi(2)).sum::<f64>().sqrt())
        .fold(0.0, f64::max)
}

/// The large-deflection answer of a model of solids under its loads,
/// thermal strains and prescribed displacements.
pub fn solve_large(model: &Model, set: &LargeSettings) -> Result<Large, Error> {
    solids_only(model, "a large-deflection analysis")?;
    if set.steps == 0
        || set.max_iterations == 0
        || set.tolerance.is_nan()
        || set.tolerance <= 0.0
        || set.tolerance >= 1.0
    {
        return Err(Error::new(
            codes::CASE,
            "a large-deflection analysis needs at least one load step, one iteration and a tolerance between 0 and 1".into(),
        ));
    }
    let sys = model.assemble();
    let n = model.dofs();
    let nf = sys.free.len();
    let loads = dead_loads(model);
    let strain = model.solid_strains();
    let size = model.size();
    let mut u = vec![0.0; n];
    let mut steps = Vec::with_capacity(set.steps);
    let mut reactions = vec![0.0; n];
    for step in 1..=set.steps {
        let share = step as f64 / set.steps as f64;
        for (d, v) in sys.prescribed.iter().enumerate() {
            if sys.map[d].is_none() {
                u[d] = share * v;
            }
        }
        let mut done = None;
        let mut negative = 0;
        for it in 1..=set.max_iterations {
            let mut k = Assembly::new(nf);
            let mut fint = vec![0.0; n];
            for (e, el) in model.solids.iter().enumerate() {
                let x = model.solid_coords(e);
                let (d, unit) = model.solid_law(e);
                let all = unknowns(model, e);
                let ue: Vec<f64> = all.iter().map(|&d| u[d]).collect();
                let (ke, fe) = Element {
                    kind: el.kind,
                    x: &x,
                    d: &d,
                    unit: &unit,
                    strain: &strain[e],
                }
                .tangent(&ue, share)
                .map_err(|m| bad_element(model, e, m))?;
                let fr: Vec<Option<usize>> = all.iter().map(|&d| sys.map[d]).collect();
                k.add_block(&fr, &ke);
                for (i, &d) in all.iter().enumerate() {
                    fint[d] += fe[i];
                }
            }
            for &(d, s) in &model.springs {
                if let Some(i) = sys.map[d] {
                    k.add(i, i, s);
                }
                fint[d] += s * u[d];
            }
            let r: Vec<f64> = sys
                .free
                .iter()
                .map(|&d| share * loads[d] - fint[d])
                .collect();
            for d in 0..n {
                reactions[d] = fint[d] - share * loads[d];
            }
            let f = Ldlt::factor(&k.finish(), PIVOT_TOL).map_err(|z| {
                Error::new(
                    codes::SINGULAR,
                    format!(
                        "the tangent stiffness is singular at {} (pivot {:.3e}) in load step {step} of {}: the structure is free to move there, or it stands exactly at a buckling load; add a support, or an `imperfection`",
                        dof_name(model, sys.free[z.index]),
                        z.pivot,
                        set.steps
                    ),
                )
            })?;
            negative = f.negative_pivots();
            let du = f.solve(&r);
            let mut big = 0.0f64;
            for (i, &d) in sys.free.iter().enumerate() {
                u[d] += du[i];
                big = big.max(du[i].abs());
            }
            if !big.is_finite() {
                break;
            }
            let scale = u.iter().fold(0.0f64, |a, b| a.max(b.abs()));
            if it > 1 && big <= set.tolerance * scale.max(1e-12 * size) {
                done = Some(it);
                break;
            }
            // a linear problem is solved by the first correction
            if it == 1 && big <= 1e-14 * size {
                done = Some(it);
                break;
            }
        }
        let Some(iterations) = done else {
            return Err(Error::new(
                codes::NONLINEAR,
                format!(
                    "the large-deflection solve did not converge in load step {step} of {} ({} iterations): take more `load_steps`, or check the supports and the size of the loads",
                    set.steps, set.max_iterations
                ),
            ));
        };
        steps.push(LoadStep {
            factor: share,
            iterations,
            max_displacement: largest_translation(model, &u),
            negative_pivots: negative,
        });
    }
    // the reactions of the last iterate belong to the state before its
    // correction: form them once more at the answer
    let mut fint = vec![0.0; n];
    for (e, el) in model.solids.iter().enumerate() {
        let x = model.solid_coords(e);
        let (d, unit) = model.solid_law(e);
        let all = unknowns(model, e);
        let ue: Vec<f64> = all.iter().map(|&d| u[d]).collect();
        let (_, fe) = Element {
            kind: el.kind,
            x: &x,
            d: &d,
            unit: &unit,
            strain: &strain[e],
        }
        .tangent(&ue, 1.0)
        .map_err(|m| bad_element(model, e, m))?;
        for (i, &d) in all.iter().enumerate() {
            fint[d] += fe[i];
        }
    }
    for &(d, s) in &model.springs {
        fint[d] += s * u[d];
    }
    for d in 0..n {
        reactions[d] = fint[d] - loads[d];
    }
    Ok(Large {
        u,
        steps,
        reactions,
    })
}

/// The second Piola-Kirchhoff stress at the nodes of solid element `e`
/// for the displacements `u` (every unknown) of a large-deflection answer
/// (Voigt order). For small strains it is the stress in the axes that
/// turn with the material.
pub fn large_stresses(model: &Model, e: usize, u: &[f64]) -> Result<Vec<[f64; 6]>, String> {
    let el = &model.solids[e];
    let x = model.solid_coords(e);
    let (d, unit) = model.solid_law(e);
    let strain = model.solid_strains();
    let nn = el.kind.nodes();
    let all = unknowns(model, e);
    let mut out = Vec::with_capacity(nn);
    for (node, pt) in el.kind.natural_nodes().into_iter().enumerate() {
        let (_, g, _) = solid::gradients(el.kind, &x, pt)?;
        let mut fg = [[0.0; 3]; 3];
        for (i, row) in fg.iter_mut().enumerate() {
            row[i] = 1.0;
            for a in 0..nn {
                for (c, v) in row.iter_mut().enumerate() {
                    *v += u[all[3 * a + i]] * g[a][c];
                }
            }
        }
        let c = |i: usize, j: usize| (0..3).map(|m| fg[m][i] * fg[m][j]).sum::<f64>();
        let mut eps = [
            0.5 * (c(0, 0) - 1.0),
            0.5 * (c(1, 1) - 1.0),
            0.5 * (c(2, 2) - 1.0),
            c(0, 1),
            c(1, 2),
            c(2, 0),
        ];
        let eth = strain[e].get(node).copied().unwrap_or(0.0);
        for i in 0..6 {
            eps[i] -= eth * unit[i];
        }
        let mut s = [0.0; 6];
        for i in 0..6 {
            s[i] = (0..6).map(|l| d[i][l] * eps[l]).sum();
        }
        out.push(s);
    }
    Ok(out)
}

/// Factor, shape and residual of each pair; whether all converged; steps.
type Factors = (Vec<(f64, Vec<f64>, f64)>, bool, usize);

/// The smallest positive factors λ of (K − λ G) φ = 0 with their shapes:
/// Lanczos on K⁻¹ G in the inner product of K.
fn lowest_factors(k: &SymCsc, g: &SymCsc, f: &Ldlt, count: usize, tol: f64) -> Option<Factors> {
    let n = k.n;
    let apply = |q: &[f64]| f.solve(&g.apply(q));
    let seed: Vec<f64> = (0..n)
        .map(|i| foehncraft_core::rng::uniform([0x4255_434b_4c45, 1, i as u64]) - 0.5)
        .collect();
    let mut r = apply(&seed);
    let mut q: Vec<Vec<f64>> = Vec::new();
    let mut kq: Vec<Vec<f64>> = Vec::new();
    let mut alpha: Vec<f64> = Vec::new();
    let mut beta: Vec<f64> = Vec::new();
    let norm = |v: &[f64]| dot(v, &k.apply(v)).max(0.0).sqrt();
    let mut b = norm(&r);
    if b.is_nan() || b <= 0.0 {
        return Some((Vec::new(), true, 0));
    }
    let first = b;
    let max_steps = n.min(40 * count + 200);
    let (pairs, ok) = loop {
        let qj: Vec<f64> = r.iter().map(|v| v / b).collect();
        kq.push(k.apply(&qj));
        q.push(qj);
        let j = q.len();
        let mut w = apply(&q[j - 1]);
        let a = dot(&w, &kq[j - 1]);
        alpha.push(a);
        for _ in 0..2 {
            for (qi, kqi) in q.iter().zip(&kq) {
                let c = dot(kqi, &w);
                w.iter_mut().zip(qi).for_each(|(x, y)| *x -= c * y);
            }
        }
        let bj = norm(&w);
        let exhausted = bj.is_nan() || bj <= 1e-13 * first || j >= max_steps;
        if exhausted || j.is_multiple_of(5) || j >= n {
            let (theta, s) = tridiagonal(&alpha, &beta)?;
            let mut idx: Vec<usize> = (0..j).filter(|&i| theta[i] > 0.0).collect();
            idx.sort_by(|&x, &y| theta[y].total_cmp(&theta[x]));
            idx.truncate(count);
            let mut ok = true;
            let mut pairs = Vec::new();
            for &i in &idx {
                let res = (bj * s[(j - 1) * j + i]).abs() / theta[i];
                if res.is_nan() || res > tol {
                    ok = false;
                }
                let mut v = vec![0.0; n];
                for (l, ql) in q.iter().enumerate() {
                    let c = s[l * j + i];
                    v.iter_mut().zip(ql).for_each(|(x, y)| *x += c * y);
                }
                pairs.push((1.0 / theta[i], v, res));
            }
            // fewer positive values than asked for is an answer only once
            // the space is exhausted
            let full = pairs.len() == count;
            if exhausted || j >= n || (ok && full) {
                break (pairs, ok);
            }
        }
        beta.push(bj);
        r = w;
        b = bj;
    };
    Some((pairs, ok, q.len()))
}

/// The buckling factors of a model of solids: the smallest positive
/// multiples of its loads (forces, pressures, thermal strains, prescribed
/// displacements) at which it buckles, with their shapes.
pub fn solve_buckling(model: &Model, count: usize) -> Result<Buckling, Error> {
    solids_only(model, "a buckling analysis")?;
    if count == 0 {
        return Err(Error::new(
            codes::CASE,
            "a buckling analysis needs the number of factors, at least 1".into(),
        ));
    }
    let sys = model.assemble();
    let f = Ldlt::factor(&sys.k, PIVOT_TOL).map_err(|z| {
        Error::new(
            codes::SINGULAR,
            format!(
                "the stiffness is singular at {} (pivot {:.3e}): the structure is free to move there; add a support",
                dof_name(model, sys.free[z.index]),
                z.pivot
            ),
        )
    })?;
    let u = sys.expand(&f.solve(&sys.f));
    let strain = model.solid_strains();
    let nf = sys.free.len();
    // G = −K_σ
    let mut g = Assembly::new(nf);
    for (e, el) in model.solids.iter().enumerate() {
        let x = model.solid_coords(e);
        let (d, unit) = model.solid_law(e);
        let all = unknowns(model, e);
        let ue: Vec<f64> = all.iter().map(|&d| u[d]).collect();
        let ks = Element {
            kind: el.kind,
            x: &x,
            d: &d,
            unit: &unit,
            strain: &strain[e],
        }
        .stress_stiffness(&ue)
        .map_err(|m| bad_element(model, e, m))?;
        let neg: Vec<f64> = ks.iter().map(|v| -v).collect();
        let fr: Vec<Option<usize>> = all.iter().map(|&d| sys.map[d]).collect();
        g.add_block(&fr, &neg);
    }
    let g = g.finish();
    let (pairs, converged, steps) =
        lowest_factors(&sys.k, &g, &f, count, 1e-9).ok_or_else(|| {
            Error::new(
                codes::BUCKLING,
                "the eigenvalue iteration of the buckling analysis broke down".into(),
            )
        })?;
    if pairs.is_empty() {
        return Err(Error::new(
            codes::BUCKLING,
            "these loads do not buckle the structure at any positive multiple: nothing in it is compressed (tension stiffens it), or there is no load".into(),
        ));
    }
    let modes = pairs
        .into_iter()
        .map(|(factor, v, residual)| {
            let mut shape = sys.expand_zero(&v);
            let big = largest_translation(model, &shape);
            if big > 0.0 {
                // largest translation 1, positive where it is largest
                let at = (0..shape.len())
                    .filter(|d| d % DOFS < 3)
                    .max_by(|&a, &b| shape[a].abs().total_cmp(&shape[b].abs()))
                    .unwrap_or(0);
                let sign = if shape[at] < 0.0 { -1.0 } else { 1.0 };
                shape.iter_mut().for_each(|x| *x *= sign / big);
            }
            BucklingMode {
                factor,
                shape,
                residual,
            }
        })
        .collect();
    Ok(Buckling {
        modes,
        converged,
        steps,
        u,
    })
}
