//! Objectives: sums over boundary faces and cells, generic over the number
//! type, with their reverse.
//!
//! Every objective of stage A1 is a smooth function J(v₁, v₂, …) of a few
//! sums v_k (a mean pressure is the quotient of two, a coefficient a force
//! times a constant, an expression whatever the case says). A [`Part`] is
//! one such sum. The caller combines the values and hands the weights
//! ∂J/∂v_k to [`Part::seed`], which adds the partial derivatives of J by
//! the fields to the [`Seeds`] of the reverse sweep. The derivative of one
//! term comes from the term itself on dual numbers.

use crate::model::{Fields, Inputs, Model, Vector, dot, map};
use crate::reverse::{Linearisation, Seeds};
use foehncraft_core::repro::pairwise_sum;
use foehncraft_core::{Dual, Real};

/// A field that a sum weighs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Field {
    /// Pressure.
    Pressure,
    /// Velocity component 0, 1 or 2.
    Velocity(usize),
    /// |u|.
    Speed,
    /// One: the sum of the weights.
    One,
}

/// The weight of a face in a sum.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Weight {
    /// Face area.
    Area,
    /// |ṁ|.
    MassFlow,
}

/// The term of one boundary face.
#[derive(Debug, Clone, Copy)]
pub enum FaceTerm {
    /// The force of the fluid along `direction`: on a wall the pressure
    /// extrapolated along the wall and the viscous force of the momentum
    /// rows, on other boundaries the pressure alone.
    Force {
        /// Direction (any length).
        direction: [f64; 3],
        /// With the pressure part.
        pressure: bool,
        /// With the viscous part.
        viscous: bool,
    },
    /// The moment of that force about the axis through `origin`, with the
    /// transposed viscous stress on a moving wall.
    Moment {
        /// Axis (a unit vector gives the torque).
        axis: [f64; 3],
        /// A point on it.
        origin: [f64; 3],
    },
    /// Mass flow out of the domain.
    MassFlow,
    /// Volume flow u_b·S out of the domain.
    VolumeFlow,
    /// A field of the face times a weight.
    Weighted {
        /// The field.
        field: Field,
        /// The weight.
        weight: Weight,
    },
}

/// One boundary face of a sum.
#[derive(Debug, Clone, Copy)]
pub struct FacePlace {
    /// Face (index in the faces of the mesh).
    pub face: usize,
    /// It belongs to a wall.
    pub wall: bool,
    /// Constant added to its pressure (the frame of the pressure values).
    pub offset: f64,
}

/// A sum over boundary faces or cells.
#[derive(Debug, Clone)]
pub enum Part {
    /// Over boundary faces.
    Faces {
        /// The term.
        term: FaceTerm,
        /// The faces.
        faces: Vec<FacePlace>,
    },
    /// Over cells: field times volume.
    Cells {
        /// The field.
        field: Field,
        /// The cells with the constant added to their pressure.
        cells: Vec<(usize, f64)>,
    },
}

/// What a face term reads.
#[derive(Clone, Copy)]
struct FaceValues<T> {
    m: T,
    mu: T,
    p: T,
    pb: T,
    u: [T; 3],
    ub: [T; 3],
    grad_p: [T; 3],
    grad_u: [[T; 3]; 3],
}

const FACE: usize = 22;

fn lift<T: Real>(a: [f64; 3]) -> [T; 3] {
    a.map(T::from_f64)
}

fn magnitude<T: Real>(u: [T; 3]) -> T {
    let s = dot(u, u);
    // at rest |u| has no derivative; its value is 0
    if s > T::ZERO { s.sqrt_of() } else { T::ZERO }
}

fn field<T: Real>(f: Field, p: T, u: [T; 3]) -> T {
    match f {
        Field::Pressure => p,
        Field::Velocity(i) => u[i],
        Field::Speed => magnitude(u),
        Field::One => T::ONE,
    }
}

impl FaceTerm {
    fn evaluate<T: Real>(&self, model: &Model, at: &FacePlace, v: &FaceValues<T>) -> T {
        let d = model.disc;
        let f = at.face;
        let s = d.face_area.get(f);
        let ss = dot(s, s);
        let offset = T::from_f64(at.offset);
        // (pressure, viscous force, transposed part) of the face
        let force = |pressure: bool, viscous: bool, transposed: bool| -> [T; 3] {
            let mut out = [T::ZERO; 3];
            if pressure {
                let p = if at.wall {
                    let c = d.owner[f] as usize;
                    let (x, y) = (d.face_centroid.get(f), d.cell_centroid.get(c));
                    let r = [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
                    let rn = dot(r, s) / ss;
                    let rt = [r[0] - rn * s[0], r[1] - rn * s[1], r[2] - rn * s[2]];
                    v.p + dot(v.grad_p, lift(rt))
                } else {
                    v.pb
                };
                for i in 0..3 {
                    out[i] += p * T::from_f64(s[i]);
                }
            }
            if viscous && at.wall {
                let k = lift::<T>(d.k.get(f));
                let g = T::from_f64(d.dgeo[f]);
                for i in 0..3 {
                    out[i] -= v.mu * (g * (v.ub[i] - v.u[i]) + dot(k, v.grad_u[i]));
                }
                if transposed && v.ub.iter().any(|u| *u != T::ZERO) {
                    for i in 0..3 {
                        for j in 0..3 {
                            out[i] -= v.mu * T::from_f64(s[j]) * v.grad_u[j][i];
                        }
                    }
                }
            }
            out
        };
        match *self {
            Self::Force {
                direction,
                pressure,
                viscous,
            } => dot(force(pressure, viscous, false), lift(direction)),
            Self::Moment { axis, origin } => {
                let x = d.face_centroid.get(f);
                let r = [x[0] - origin[0], x[1] - origin[1], x[2] - origin[2]];
                // a·(r × F) = (a × r)·F
                let arm = [
                    axis[1] * r[2] - axis[2] * r[1],
                    axis[2] * r[0] - axis[0] * r[2],
                    axis[0] * r[1] - axis[1] * r[0],
                ];
                dot(force(true, true, true), lift(arm))
            }
            Self::MassFlow => v.m,
            Self::VolumeFlow => dot(v.ub, lift(s)),
            Self::Weighted { field: q, weight } => {
                let w = match weight {
                    Weight::Area => T::from_f64(ss.sqrt()),
                    Weight::MassFlow => v.m.abs(),
                };
                field(q, v.pb + offset, v.ub) * w
            }
        }
    }
}

fn face_values<T: Real>(
    model: &Model,
    f: usize,
    x: &Inputs<T>,
    q: &Vector<T>,
    a: &Fields<T>,
) -> FaceValues<T> {
    let c = model.disc.owner[f] as usize;
    let fb = f - model.interior();
    FaceValues {
        m: q.m[f],
        mu: x.mu[f],
        p: q.p[c],
        pb: a.pb[fb],
        u: q.u[c],
        ub: a.ub[fb],
        grad_p: a.grad_p[c],
        grad_u: a.grad_u[c],
    }
}

impl Part {
    /// The sum at a state, its inputs and its fields.
    pub fn value<T: Real>(
        &self,
        model: &Model,
        x: &Inputs<T>,
        q: &Vector<T>,
        a: &Fields<T>,
    ) -> T {
        let terms: Vec<T> = match self {
            Self::Faces { term, faces } => map(faces.len(), |i| {
                let at = &faces[i];
                term.evaluate(model, at, &face_values(model, at.face, x, q, a))
            }),
            Self::Cells { field: f, cells } => map(cells.len(), |i| {
                let (c, offset) = cells[i];
                let v = T::from_f64(model.disc.cell_volume[c]);
                field(*f, q.p[c] + T::from_f64(offset), q.u[c]) * v
            }),
        };
        pairwise_sum(&terms)
    }

    /// Adds `weight` times the partial derivatives of the sum by the
    /// fields, the state and the inputs to `seeds`.
    pub fn seed(&self, weight: f64, lin: &Linearisation, seeds: &mut Seeds) {
        if weight == 0.0 {
            return;
        }
        let model = lin.model;
        match self {
            Self::Faces { term, faces } => {
                for at in faces {
                    let f = at.face;
                    let v = face_values(model, f, lin.x, lin.q, &lin.fields);
                    let var = |x: f64, k: usize| Dual::<FACE>::variable(x, k);
                    let three = |x: [f64; 3], k: usize| [0, 1, 2].map(|i| var(x[i], k + i));
                    let y = term.evaluate(
                        model,
                        at,
                        &FaceValues {
                            m: var(v.m, 0),
                            mu: var(v.mu, 1),
                            p: var(v.p, 2),
                            pb: var(v.pb, 3),
                            u: three(v.u, 4),
                            ub: three(v.ub, 7),
                            grad_p: three(v.grad_p, 10),
                            grad_u: [0, 1, 2].map(|i| three(v.grad_u[i], 13 + 3 * i)),
                        },
                    );
                    let d = y.d.map(|d| d * weight);
                    let c = model.disc.owner[f] as usize;
                    let fb = f - model.interior();
                    seeds.q.m[f] += d[0];
                    seeds.x.mu[f] += d[1];
                    seeds.q.p[c] += d[2];
                    seeds.pb[fb] += d[3];
                    for i in 0..3 {
                        seeds.q.u[c][i] += d[4 + i];
                        seeds.ub[fb][i] += d[7 + i];
                        seeds.grad_p[c][i] += d[10 + i];
                        for j in 0..3 {
                            seeds.grad_u[c][i][j] += d[13 + 3 * i + j];
                        }
                    }
                }
            }
            Self::Cells { field: f, cells } => {
                for &(c, offset) in cells {
                    let u = lin.q.u[c];
                    let y = field(
                        *f,
                        Dual::<4>::variable(lin.q.p[c] + offset, 0),
                        [0, 1, 2].map(|i| Dual::variable(u[i], 1 + i)),
                    );
                    let w = weight * model.disc.cell_volume[c];
                    seeds.q.p[c] += w * y.d[0];
                    for i in 0..3 {
                        seeds.q.u[c][i] += w * y.d[1 + i];
                    }
                }
            }
        }
    }
}
