//! Objectives of the adjoint: the monitors of the case (`[[monitor]]`,
//! D425) as smooth functions of a few sums over faces and cells.
//!
//! The sums ([`Part`]) carry the derivatives by the flow; what a monitor
//! does with them (a quotient, a reference scale, an expression) is a small
//! table of columns here, evaluated with a derivative along any rate of the
//! sums. The value of a column is that of `monitors.csv`.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::monitors::{Monitors, Resolved};
use anyhow::Result;
use foehncraft_adjoint::objective::{FacePlace, FaceTerm, Field, Part, Weight};
use foehncraft_mesh::Mesh;

fn error(message: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::ADJ_OBJECTIVE, message).key("adjoint.objectives"))
}

/// How a column follows from the sums and the columns before it.
#[derive(Debug, Clone)]
enum Rule {
    /// A sum times a constant.
    Sum(usize, f64),
    /// The quotient of two sums.
    Mean(usize, usize),
    /// Columns times constants, summed.
    Combination(Vec<(usize, f64)>),
    /// An expression of columns: variable 4 + i is the column at i.
    Expression(crate::expr::Program, Vec<usize>),
    /// A monitor that has no derivative of this kind, with the reason.
    Refused(&'static str),
}

#[derive(Debug, Clone)]
struct Column {
    name: String,
    unit: String,
    rule: Rule,
}

/// The monitors of a case as functions of the state.
#[derive(Debug, Clone)]
pub struct Objectives {
    /// The sums all columns use.
    pub parts: Vec<Part>,
    columns: Vec<Column>,
}

struct Builder<'a> {
    mesh: &'a Mesh,
    offsets: Option<Vec<f64>>,
    parts: Vec<Part>,
    columns: Vec<Column>,
}

impl Builder<'_> {
    fn part(&mut self, p: Part) -> usize {
        self.parts.push(p);
        self.parts.len() - 1
    }

    fn faces(&mut self, m: &Resolved, term: FaceTerm) -> usize {
        let faces = m
            .faces
            .iter()
            .zip(&m.wall)
            .map(|(&face, &wall)| FacePlace {
                face,
                wall,
                offset: self
                    .offsets
                    .as_ref()
                    .map_or(0.0, |o| o[self.mesh.owner[face] as usize]),
            })
            .collect();
        self.part(Part::Faces { term, faces })
    }

    fn cells(&mut self, m: &Resolved, field: Field) -> usize {
        let cells = m
            .cells
            .iter()
            .map(|&c| (c, self.offsets.as_ref().map_or(0.0, |o| o[c])))
            .collect();
        self.part(Part::Cells { field, cells })
    }

    fn push(&mut self, name: String, unit: &str, rule: Rule) {
        self.columns.push(Column {
            name,
            unit: unit.into(),
            rule,
        });
    }
}

fn field(name: Option<&str>) -> Option<Field> {
    Some(match name? {
        "pressure" => Field::Pressure,
        "velocity_x" => Field::Velocity(0),
        "velocity_y" => Field::Velocity(1),
        "velocity_z" => Field::Velocity(2),
        "speed" => Field::Speed,
        _ => return None,
    })
}

const FIELD: &str = "a field that the adjoint does not carry yet";

impl Objectives {
    /// The monitors of `case` on `mesh`.
    pub fn new(case: &FlowCase, mesh: &Mesh) -> Result<Self> {
        let Some(monitors) = Monitors::build(case, mesh)? else {
            return Err(error(
                "the objective of the adjoint is a monitor of the case, and the case has no \
                 [[monitor]] table"
                    .into(),
            ));
        };
        let mut b = Builder {
            mesh,
            offsets: case
                .pressure_frame
                .as_ref()
                .and_then(|f| f.cell_offsets(case, mesh)),
            parts: Vec::new(),
            columns: Vec::new(),
        };
        // where the columns of each monitor start here (in the order of
        // evaluation), by the place of the monitor in the case
        let mut first = vec![0; monitors.list.len()];
        for &i in monitors.order() {
            let m = &monitors.list[i];
            first[i] = b.columns.len();
            let unit = m.unit.as_str();
            let rule = match m.quantity.as_str() {
                "force" => {
                    let kinds = [
                        ("", true, true),
                        ("pressure_", true, false),
                        ("viscous_", false, true),
                    ];
                    for (part, pressure, viscous) in &kinds[..if m.parts { 3 } else { 1 }] {
                        for (k, c) in ["x", "y", "z"].iter().enumerate() {
                            let mut direction = [0.0; 3];
                            direction[k] = 1.0;
                            let p = b.faces(
                                m,
                                FaceTerm::Force {
                                    direction,
                                    pressure: *pressure,
                                    viscous: *viscous,
                                },
                            );
                            b.push(format!("{}.{part}{c}", m.name), "N", Rule::Sum(p, 1.0));
                        }
                    }
                    continue;
                }
                "torque" | "power" => {
                    let p = b.faces(
                        m,
                        FaceTerm::Moment {
                            axis: m.axis,
                            origin: m.origin,
                        },
                    );
                    Rule::Sum(p, if m.quantity == "power" { m.omega } else { 1.0 })
                }
                "mass_flow" => Rule::Sum(b.faces(m, FaceTerm::MassFlow), 1.0),
                "volume_flow" => Rule::Sum(b.faces(m, FaceTerm::VolumeFlow), 1.0),
                q @ ("area_average" | "mass_average") => match field(m.field.as_deref()) {
                    Some(field) => {
                        let weight = if q == "area_average" {
                            Weight::Area
                        } else {
                            Weight::MassFlow
                        };
                        let sum = b.faces(m, FaceTerm::Weighted { field, weight });
                        let all = b.faces(
                            m,
                            FaceTerm::Weighted {
                                field: Field::One,
                                weight,
                            },
                        );
                        Rule::Mean(sum, all)
                    }
                    None => Rule::Refused(FIELD),
                },
                _ if m.phase.is_some() => Rule::Refused("a phase of a two-fluid case"),
                q @ ("volume_average" | "volume_integral") => match field(m.field.as_deref()) {
                    Some(f) => {
                        let sum = b.cells(m, f);
                        if q == "volume_average" {
                            Rule::Mean(sum, b.cells(m, Field::One))
                        } else {
                            Rule::Sum(sum, 1.0)
                        }
                    }
                    None => Rule::Refused(FIELD),
                },
                "coefficient" => match m.of {
                    Some(o) if monitors.list[o].quantity == "force" => Rule::Combination(
                        (0..3)
                            .map(|k| (first[o] + k, m.direction[k] * m.scale))
                            .collect(),
                    ),
                    Some(o) => Rule::Combination(vec![(first[o], m.scale)]),
                    None => Rule::Refused("no monitor it refers to"),
                },
                "expression" => {
                    let text = m.expression.as_deref().unwrap_or("0");
                    // the columns it names, as the monitors name them there
                    let mut names = Vec::new();
                    let mut from = Vec::new();
                    for n in crate::expr::names(text) {
                        let found = monitors.list.iter().enumerate().find_map(|(j, o)| {
                            if o.quantity != "force" {
                                return (o.name == n).then_some(first[j]);
                            }
                            let c = n.strip_prefix(&o.name)?.strip_prefix('_')?;
                            let k = ["x", "y", "z"].iter().position(|x| *x == c)?;
                            Some(first[j] + k)
                        });
                        if let Some(c) = found
                            && !names.contains(&n)
                        {
                            names.push(n);
                            from.push(c);
                        }
                    }
                    if names.len() > crate::expr::MAX_FIELDS {
                        Rule::Refused("too many monitors in its expression")
                    } else {
                        let p = crate::expr::compile(
                            text,
                            &case.env()?.with_fields(names),
                            crate::expr::Vars::FIELDS,
                            &format!("monitor.{}", m.name),
                        )?;
                        Rule::Expression(p, from)
                    }
                }
                "min" | "max" | "volume_min" | "volume_max" => Rule::Refused(
                    "an extreme value: it jumps from face to face and has no smooth derivative \
                     (take an average)",
                ),
                "volume_deviation" => Rule::Refused("a standard deviation"),
                _ => Rule::Refused("a quantity of the energy equation"),
            };
            b.push(m.name.clone(), unit, rule);
        }
        Ok(Self {
            parts: b.parts,
            columns: b.columns,
        })
    }

    /// The column called `name`, with the check that it has a derivative.
    pub fn find(&self, name: &str) -> Result<usize> {
        let i = self
            .columns
            .iter()
            .position(|c| c.name == name)
            .ok_or_else(|| {
                let known: Vec<&str> = self.columns.iter().map(|c| c.name.as_str()).collect();
                error(format!(
                    "the objective `{name}` is no monitor of the case; known: {}",
                    known.join(", ")
                ))
            })?;
        self.smooth(i, i)?;
        Ok(i)
    }

    fn smooth(&self, of: usize, i: usize) -> Result<()> {
        match &self.columns[i].rule {
            Rule::Refused(why) => Err(error(format!(
                "the objective `{}` cannot be differentiated: the monitor `{}` is {why}",
                self.columns[of].name, self.columns[i].name
            ))),
            Rule::Combination(c) => c.iter().try_for_each(|&(j, _)| self.smooth(of, j)),
            Rule::Expression(_, c) => c.iter().try_for_each(|&j| self.smooth(of, j)),
            _ => Ok(()),
        }
    }

    /// The unit of a column.
    pub fn unit(&self, i: usize) -> &str {
        &self.columns[i].unit
    }

    /// The value of every column and its derivative along the `rates` of
    /// the sums, from the `sums`; NaN for a monitor without a derivative.
    pub fn columns(&self, sums: &[f64], rates: &[f64]) -> Vec<(f64, f64)> {
        let mut out: Vec<(f64, f64)> = Vec::with_capacity(self.columns.len());
        for c in &self.columns {
            out.push(match &c.rule {
                Rule::Sum(k, s) => (sums[*k] * s, rates[*k] * s),
                Rule::Mean(a, b) => {
                    let v = sums[*a] / sums[*b];
                    (v, (rates[*a] - v * rates[*b]) / sums[*b])
                }
                Rule::Combination(l) => l.iter().fold((0.0, 0.0), |s, &(j, f)| {
                    (s.0 + f * out[j].0, s.1 + f * out[j].1)
                }),
                Rule::Expression(p, from) => {
                    let mut v = vec![0.0; 4];
                    let mut r = vec![0.0; 4];
                    for &j in from {
                        v.push(out[j].0);
                        r.push(out[j].1);
                    }
                    p.eval_rate(&v, &r)
                }
                Rule::Refused(_) => (f64::NAN, f64::NAN),
            });
        }
        out
    }

    /// ∂J/∂(sum k) of column `i` for every sum.
    pub fn weights(&self, i: usize, sums: &[f64]) -> Vec<f64> {
        (0..sums.len())
            .map(|k| {
                let mut r = vec![0.0; sums.len()];
                r[k] = 1.0;
                self.columns(sums, &r)[i].1
            })
            .collect()
    }
}
