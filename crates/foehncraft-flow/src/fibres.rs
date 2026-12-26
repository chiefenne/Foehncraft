//! The orientation of short fibres in a flow (step 41, stage P6).
//!
//! A melt with short fibres is stiff and strong along its fibres, and the
//! flow turns them: shear lays them into the flow direction, stretching
//! lays them along the stretch. The state of a point is the second-order
//! orientation tensor A = ⟨p p⟩ of Advani and Tucker (1987), the mean of
//! the products of the fibre directions p: symmetric, trace 1, one third
//! of the unit tensor for fibres in all directions, p p for fibres that
//! all lie along p.
//!
//! `[fibres]` moves A with the flow and turns it by the law of Folgar and
//! Tucker (1984), Jeffery's motion of a slender body plus a diffusion that
//! stands for the fibres knocking into each other:
//!
//! DA/Dt = W·A − A·W + ξ (D·A + A·D − 2 A₄:D) + 2 C_I γ̇ (I − 3 A)
//!
//! with the velocity gradient L = D + W (L_ij = ∂u_i/∂x_j), γ̇ = √(2 D:D),
//! the shape factor ξ = (r² − 1)/(r² + 1) of fibres of the aspect ratio r
//! and the interaction coefficient C_I. The fourth-order tensor A₄ is
//! closed with A: `quadratic` (A₄ = A A, exact for fibres that all lie in
//! one direction), `linear` (exact for fibres in all directions) or
//! `hybrid` (Advani and Tucker 1987: the two mixed by f = 1 − 27 det A).
//!
//! The six components are transported scalars `fibre_xx`, `fibre_yy`,
//! `fibre_zz`, `fibre_xy`, `fibre_yz`, `fibre_zx` (the reader puts them
//! into `[scalars]`): the flow solver moves them, and after every time
//! step [`advance`] turns the tensor of every cell by the law over the
//! step, with the velocity gradient of the cell, in Runge-Kutta substeps
//! of at most 0.05 of strain. In a filling (`[vof]`) the law acts where the
//! phase of the melt is.
//!
//! The orientation does not act back on the flow (no anisotropic
//! viscosity), and the slower orientation kinetics of concentrated
//! suspensions (reduced strain closure and its successors) are left out.

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::case::FlowCase;
use crate::simplec::Flow;

/// The names of the six scalars: xx, yy, zz, xy, yz, zx.
pub const SCALARS: [&str; 6] = [
    "fibre_xx", "fibre_yy", "fibre_zz", "fibre_xy", "fibre_yz", "fibre_zx",
];
/// The diffusivity of the scalars (m²/s): none to speak of (0 is refused).
const DIFFUSIVITY: f64 = 1e-30;
/// The strain |L| Δt of one Runge-Kutta substep at most.
const SUBSTEP: f64 = 0.05;
/// The substeps of one time step at most.
const MOST: usize = 2000;

/// The closure of the fourth-order orientation tensor.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "lowercase")]
pub enum Closure {
    /// f × quadratic + (1 − f) × linear with f = 1 − 27 det A (Advani and
    /// Tucker 1987).
    #[default]
    Hybrid,
    /// A₄ = A A: exact for fibres that all lie in one direction.
    Quadratic,
    /// Linear in A: exact for fibres in all directions.
    Linear,
}

/// `[fibres]`: the orientation of short fibres carried by the flow (step
/// 41, P6), the law of Folgar and Tucker for the second-order orientation
/// tensor.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct FibresSection {
    /// The interaction coefficient C_I of Folgar and Tucker (0: Jeffery's
    /// motion alone; 0.001 to 0.02 for moulding compounds). The table needs
    /// it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub interaction: Option<f64>,
    /// The aspect ratio r of the fibres, length over diameter, above 1
    /// (default: slender, ξ = 1).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub aspect_ratio: Option<f64>,
    /// The closure of the fourth-order tensor: `hybrid` (default),
    /// `quadratic` or `linear`.
    pub closure: Closure,
    /// The orientation at the start and at the inlets: xx, yy, zz, xy, yz,
    /// zx, symmetric with trace 1 and no negative principal value (default:
    /// all directions, one third on the diagonal).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub initial: Option<[f64; 6]>,
}

impl FibresSection {
    /// No `[fibres]` table.
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// The checked law of `[fibres]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Law {
    /// C_I.
    pub interaction: f64,
    /// ξ.
    pub shape: f64,
    /// The closure.
    pub closure: Closure,
    /// The orientation at the start and at the inlets.
    pub initial: [f64; 6],
}

/// The 3 × 3 matrix of the six components xx, yy, zz, xy, yz, zx.
fn matrix(a: &[f64; 6]) -> [[f64; 3]; 3] {
    [[a[0], a[3], a[5]], [a[3], a[1], a[4]], [a[5], a[4], a[2]]]
}

fn six(m: &[[f64; 3]; 3]) -> [f64; 6] {
    [m[0][0], m[1][1], m[2][2], m[0][1], m[1][2], m[2][0]]
}

fn det(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

impl Law {
    /// The law of a table, or what is wrong with it.
    pub fn new(s: &FibresSection) -> Result<Self> {
        let interaction = s.interaction.unwrap_or(f64::NAN);
        crate::need!(
            interaction.is_finite() && interaction >= 0.0,
            FIBRES,
            "[fibres] needs `interaction`, the coefficient C_I ≥ 0 of Folgar and Tucker"
        );
        let shape = match s.aspect_ratio {
            None => 1.0,
            Some(r) => {
                crate::need!(
                    r.is_finite() && r > 1.0,
                    FIBRES,
                    "[fibres] aspect_ratio = {r}: the length of a fibre over its diameter is above 1"
                );
                (r * r - 1.0) / (r * r + 1.0)
            }
        };
        let third = 1.0 / 3.0;
        let initial = s.initial.unwrap_or([third, third, third, 0.0, 0.0, 0.0]);
        let m = matrix(&initial);
        // no negative principal value: the three leading minors
        let minors = [
            m[0][0],
            m[1][1],
            m[2][2],
            m[0][0] * m[1][1] - m[0][1] * m[0][1],
            m[1][1] * m[2][2] - m[1][2] * m[1][2],
            m[0][0] * m[2][2] - m[0][2] * m[0][2],
            det(&m),
        ];
        crate::need!(
            initial.iter().all(|v| v.is_finite())
                && (initial[0] + initial[1] + initial[2] - 1.0).abs() < 1e-9
                && minors.iter().all(|v| *v >= -1e-12),
            FIBRES,
            "[fibres] initial = [xx, yy, zz, xy, yz, zx]: an orientation tensor has the trace 1 \
             and no negative principal value"
        );
        Ok(Self {
            interaction,
            shape,
            closure: s.closure,
            initial,
        })
    }

    /// dA/dt of the orientation `a` in the velocity gradient `l`
    /// (`l[i][j]` = ∂u_i/∂x_j, 1/s).
    pub fn rate(&self, a: &[f64; 6], l: &[[f64; 3]; 3]) -> [f64; 6] {
        let m = matrix(a);
        let mut d = [[0.0; 3]; 3];
        let mut w = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                d[i][j] = 0.5 * (l[i][j] + l[j][i]);
                w[i][j] = 0.5 * (l[i][j] - l[j][i]);
            }
        }
        let mul = |x: &[[f64; 3]; 3], y: &[[f64; 3]; 3]| -> [[f64; 3]; 3] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..3).map(|k| x[i][k] * y[k][j]).sum())
            })
        };
        let (wa, aw, da, ad) = (mul(&w, &m), mul(&m, &w), mul(&d, &m), mul(&m, &d));
        let mut a_d = 0.0; // A : D
        let mut dd = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                a_d += m[i][j] * d[i][j];
                dd += d[i][j] * d[i][j];
            }
        }
        let trace = d[0][0] + d[1][1] + d[2][2];
        let shear = (2.0 * dd).sqrt();
        // the share of the quadratic closure
        let f = match self.closure {
            Closure::Quadratic => 1.0,
            Closure::Linear => 0.0,
            Closure::Hybrid => (1.0 - 27.0 * det(&m)).clamp(0.0, 1.0),
        };
        let mut out = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let unit = if i == j { 1.0 } else { 0.0 };
                let quadratic = m[i][j] * a_d;
                let linear = -(unit * trace + 2.0 * d[i][j]) / 35.0
                    + (m[i][j] * trace + unit * a_d + 2.0 * (ad[i][j] + da[i][j])) / 7.0;
                let closed = f * quadratic + (1.0 - f) * linear;
                out[i][j] = wa[i][j] - aw[i][j]
                    + self.shape * (da[i][j] + ad[i][j] - 2.0 * closed)
                    + 2.0 * self.interaction * shear * (unit - 3.0 * m[i][j]);
            }
        }
        six(&out)
    }

    /// The orientation `a` after `dt` seconds in the velocity gradient `l`:
    /// classical Runge-Kutta substeps of at most 0.05 of strain, the
    /// trace set back to 1.
    pub fn after(&self, a: &[f64; 6], l: &[[f64; 3]; 3], dt: f64) -> [f64; 6] {
        let size = l.iter().flatten().map(|v| v * v).sum::<f64>().sqrt();
        if size * dt <= 0.0 || !(size * dt).is_finite() {
            return *a;
        }
        let n = ((size * dt / SUBSTEP).ceil() as usize).clamp(1, MOST);
        let h = dt / n as f64;
        let mut a = *a;
        let step = |a: &[f64; 6], k: &[f64; 6], h: f64| -> [f64; 6] {
            std::array::from_fn(|i| a[i] + h * k[i])
        };
        for _ in 0..n {
            let k1 = self.rate(&a, l);
            let k2 = self.rate(&step(&a, &k1, 0.5 * h), l);
            let k3 = self.rate(&step(&a, &k2, 0.5 * h), l);
            let k4 = self.rate(&step(&a, &k3, h), l);
            for i in 0..6 {
                a[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            let trace = a[0] + a[1] + a[2];
            if trace > 0.0 {
                for v in &mut a[..3] {
                    *v /= trace;
                }
                for v in &mut a[3..] {
                    *v /= trace;
                }
            }
        }
        a
    }
}

/// The law of the case's `[fibres]` (none without the table), checked
/// against what it does not work with.
pub fn law(case: &FlowCase) -> Result<Option<Law>> {
    if case.fibres.is_empty() {
        return Ok(None);
    }
    let law = Law::new(&case.fibres)?;
    crate::need!(
        case.time.is_some(),
        FIBRES_UNSUPPORTED,
        "[fibres] turns the fibres step by step: it needs a transient case (`[time]`)"
    );
    crate::need!(
        case.species.is_none() && case.regions.is_empty(),
        FIBRES_UNSUPPORTED,
        "[fibres] does not work yet with: [species], [regions]"
    );
    Ok(Some(law))
}

/// Puts the six components into `[scalars]`: no diffusion to speak of, the
/// `initial` orientation at the start and at the inlets. A table with a
/// mistake is left to [`law`], which the check of the case calls.
pub(crate) fn declare(case: &mut FlowCase) {
    if case.fibres.is_empty() {
        return;
    }
    let Ok(law) = Law::new(&case.fibres) else {
        return;
    };
    use crate::bc::BoundaryCondition as B;
    let inlets: Vec<String> = (case.boundary.iter())
        .filter(|(_, b)| {
            matches!(
                b,
                B::VelocityInlet { .. }
                    | B::MassFlowInlet { .. }
                    | B::StaticPressureInlet { .. }
                    | B::TotalPressureInlet { .. }
            )
        })
        .map(|(n, _)| n.clone())
        .collect();
    for (name, value) in SCALARS.iter().zip(law.initial) {
        let text = format!("diffusivity = {DIFFUSIVITY:e}\ninitial = {value:e}\n");
        if let Ok(s) = toml::from_str::<crate::scalar::ScalarSection>(&text) {
            case.scalars.insert((*name).into(), s);
        }
        for inlet in &inlets {
            let table = case.boundary_scalar.entry(inlet.clone()).or_default();
            // (an inlet with an orientation of its own keeps it)
            table
                .entry((*name).into())
                .or_insert_with(|| crate::scalar::ScalarBoundary {
                    value: Some(crate::expr::Scalar::Number(value)),
                    ..Default::default()
                });
        }
    }
}

/// The fibres of a run.
pub struct Fibres {
    law: Law,
}

/// Gives `fl` the fibres of the case (nothing without `[fibres]`).
pub fn attach(fl: &mut Flow, case: &FlowCase) -> Result<()> {
    let Some(law) = law(case)? else {
        return Ok(());
    };
    crate::need!(
        fl.dev.comm().is_none(),
        FIBRES_UNSUPPORTED,
        "[fibres] does not work yet with: several ranks"
    );
    fl.fibres = Some(Box::new(Fibres { law }));
    Ok(())
}

/// Turns the orientation of every cell by the law over the step `dt` (s)
/// that the flow just made, with the velocity gradients of its end.
pub fn advance(fl: &mut Flow, dt: f64) -> Result<()> {
    let Some(f) = fl.fibres.as_deref() else {
        return Ok(());
    };
    let law = f.law;
    if dt <= 0.0 || dt.is_nan() {
        return Ok(());
    }
    let Some(sc) = fl.scalars.as_mut() else {
        return Ok(());
    };
    let dev = fl.dev.as_mut();
    let nc = fl.disc.n_cells;
    let mut g: [[Vec<f64>; 3]; 3] = Default::default();
    for (i, b) in fl.f.grad_u.iter().enumerate() {
        g[i] = [dev.download(b.x)?, dev.download(b.y)?, dev.download(b.z)?];
    }
    let mut a: Vec<Vec<f64>> = Vec::with_capacity(6);
    for name in SCALARS {
        a.push(sc.field_cells(dev, name)?);
    }
    // in a filling: where the melt (the first phase) is
    let melt = fl.vof.as_deref().map(|v| &v.alpha_host);
    for c in 0..nc {
        if melt.is_some_and(|m| m.get(c).copied().unwrap_or(0.0) < 0.5) {
            for (i, v) in law.initial.iter().enumerate() {
                a[i][c] = *v;
            }
            continue;
        }
        let l: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| g[i][j][c]));
        let old: [f64; 6] = std::array::from_fn(|i| a[i][c]);
        let new = law.after(&old, &l, dt);
        for (i, v) in new.iter().enumerate() {
            a[i][c] = *v;
        }
    }
    for (name, v) in SCALARS.iter().zip(&a) {
        sc.set_field_cells(dev, name, v)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn law(closure: Closure, interaction: f64) -> Law {
        Law::new(&FibresSection {
            interaction: Some(interaction),
            closure,
            ..Default::default()
        })
        .unwrap()
    }

    fn aligned(p: [f64; 3]) -> [f64; 6] {
        let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        let p = p.map(|v| v / n);
        [
            p[0] * p[0],
            p[1] * p[1],
            p[2] * p[2],
            p[0] * p[1],
            p[1] * p[2],
            p[2] * p[0],
        ]
    }

    /// Slender fibres that all lie in one direction follow Jeffery: the
    /// direction is carried by the deformation, p = F p₀ / |F p₀|. The
    /// quadratic closure is exact for them. Simple shear u = γ̇ y:
    /// F = [[1, γ], [0, 1]].
    #[test]
    fn aligned_fibres_turn_with_the_shear() {
        let law = law(Closure::Quadratic, 0.0);
        let rate = 3.0;
        let mut l = [[0.0; 3]; 3];
        l[0][1] = rate;
        let p0 = [0.3, 0.9, 0.2];
        let mut a = aligned(p0);
        for k in 1..=40 {
            a = law.after(&a, &l, 0.05);
            let strain = rate * 0.05 * f64::from(k);
            let exact = aligned([p0[0] + strain * p0[1], p0[1], p0[2]]);
            for i in 0..6 {
                assert!(
                    (a[i] - exact[i]).abs() < 1e-6,
                    "{k} {i} {} {}",
                    a[i],
                    exact[i]
                );
            }
        }
        // after a strain of 6 they lie nearly along the flow
        assert!(a[0] > 0.95);
    }

    /// The same in a planar stretch u = ε x, v = −ε y: F = diag(e^εt, e^−εt, 1).
    #[test]
    fn aligned_fibres_turn_into_the_stretch() {
        let law = law(Closure::Quadratic, 0.0);
        let rate = 2.0;
        let mut l = [[0.0; 3]; 3];
        l[0][0] = rate;
        l[1][1] = -rate;
        let p0 = [0.2, 0.9, 0.4];
        let mut a = aligned(p0);
        for k in 1..=30 {
            a = law.after(&a, &l, 0.05);
            let e = (rate * 0.05 * f64::from(k)).exp();
            let exact = aligned([p0[0] * e, p0[1] / e, p0[2]]);
            for i in 0..6 {
                assert!((a[i] - exact[i]).abs() < 1e-6, "{k} {i}");
            }
        }
        assert!(a[0] > 0.99);
    }

    /// Fibres in all directions: the linear closure is exact at the start,
    /// dA/dt = (2/5) ξ D for a flow without change of volume (the first
    /// term of the exact solution for random fibres), and the hybrid
    /// closure is the linear one there. Nothing turns in a flow at rest or
    /// in a rigid rotation, and the trace stays 1 in any flow.
    #[test]
    fn random_fibres_start_at_two_fifths_of_the_strain_rate() {
        let third = 1.0 / 3.0;
        let random = [third, third, third, 0.0, 0.0, 0.0];
        let mut l = [[0.0; 3]; 3];
        l[0][1] = 2.0;
        l[0][0] = 0.5;
        l[1][1] = -0.5;
        for closure in [Closure::Linear, Closure::Hybrid] {
            let r = law(closure, 0.0).rate(&random, &l);
            let exact = [0.4 * 0.5, -0.4 * 0.5, 0.0, 0.4 * 1.0, 0.0, 0.0];
            for i in 0..6 {
                assert!((r[i] - exact[i]).abs() < 1e-14, "{closure:?} {i} {}", r[i]);
            }
        }
        // a rigid rotation turns nothing that has no direction
        let mut spin = [[0.0; 3]; 3];
        spin[0][1] = 1.0;
        spin[1][0] = -1.0;
        let r = law(Closure::Hybrid, 0.01).rate(&random, &spin);
        assert!(r.iter().all(|v| v.abs() < 1e-15));
        // the trace of the rate is 0 for every closure, with interaction
        let a = aligned([0.5, 0.4, 0.1]).map(|v| 0.7 * v);
        let a: [f64; 6] = std::array::from_fn(|i| a[i] + if i < 3 { 0.1 } else { 0.0 });
        for closure in [Closure::Linear, Closure::Hybrid, Closure::Quadratic] {
            let r = law(closure, 0.01).rate(&a, &l);
            assert!((r[0] + r[1] + r[2]).abs() < 1e-14, "{closure:?}");
        }
    }

    /// With interaction a steady shear ends in a steady orientation: mostly
    /// along the flow, the more the smaller C_I, and never all of it.
    #[test]
    fn a_steady_shear_ends_in_a_steady_orientation() {
        let mut l = [[0.0; 3]; 3];
        l[0][1] = 10.0;
        let third = 1.0 / 3.0;
        let mut last = 0.0;
        for ci in [0.05, 0.01, 0.002] {
            let law = law(Closure::Hybrid, ci);
            let mut a = [third, third, third, 0.0, 0.0, 0.0];
            for _ in 0..400 {
                a = law.after(&a, &l, 0.05);
            }
            let r = law.rate(&a, &l);
            assert!(r.iter().all(|v| v.abs() < 1e-6 * 10.0), "{ci} {r:?}");
            assert!((a[0] + a[1] + a[2] - 1.0).abs() < 1e-12);
            assert!(a[0] > last && a[0] < 1.0, "{ci} {}", a[0]);
            assert!(a[0] > 0.6 && a[1] > 0.0 && a[2] > 0.0);
            last = a[0];
        }
    }

    #[test]
    fn a_table_with_a_mistake_is_refused() {
        let ok = FibresSection {
            interaction: Some(0.01),
            ..Default::default()
        };
        assert!(Law::new(&ok).is_ok());
        for bad in [
            FibresSection::default(),
            FibresSection {
                interaction: Some(-0.1),
                ..ok.clone()
            },
            FibresSection {
                aspect_ratio: Some(0.5),
                ..ok.clone()
            },
            FibresSection {
                initial: Some([0.5, 0.5, 0.5, 0.0, 0.0, 0.0]),
                ..ok.clone()
            },
            FibresSection {
                initial: Some([0.5, 0.5, 0.0, 0.6, 0.0, 0.0]),
                ..ok.clone()
            },
        ] {
            let e = Law::new(&bad).unwrap_err();
            assert_eq!(crate::diag::of_error(&e).code, "FIB001", "{e:#}");
        }
        let r = Law::new(&FibresSection {
            aspect_ratio: Some(3.0),
            ..ok
        })
        .unwrap();
        assert!((r.shape - 0.8).abs() < 1e-15);
    }
}
