//! Parameters of the adjoint: numbers of the case file by their path.
//!
//! A parameter is a key as `--set` takes it (`fluid.viscosity`,
//! `boundary.inlet.velocity`, `constants.speed`), one component of a list
//! with an index (`boundary.inlet.velocity[1]`). What it does to the
//! equations is read from the case itself: the case is read again with the
//! number moved by ±h and ±2h, and the inputs of the equations (properties,
//! boundary values, sources) are differenced to fourth order. They are
//! linear in most parameters, where the difference is exact to round-off,
//! so no key needs code of its own. A parameter that moves the mesh, a
//! boundary kind or the scheme is refused (ADJ003).

use super::objective::Objectives;
use super::{inputs_of, model};
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::session::Session;
use anyhow::Result;
use foehncraft_adjoint::model::{Inputs, Model};
use foehncraft_mesh::{Geometry, Mesh};

/// Step of the difference of the inputs, over the size of the parameter.
const STEP: f64 = 1e-3;

/// Reads the case again with more overrides after its own.
pub type Reader<'a> = dyn Fn(&[String]) -> Result<FlowCase> + 'a;

fn error(key: &str, message: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::ADJ_PARAMETER, message).key(key))
}

/// One number of the case.
#[derive(Debug, Clone)]
pub struct Parameter {
    /// Path with the index of a component.
    pub name: String,
    /// Its value in the case.
    pub value: f64,
    /// The size steps are measured in: |value|, that of the largest number
    /// beside it in a list where it is zero, else 1.
    pub size: f64,
    /// The key `--set` takes and the value there, with the place of the
    /// number in it.
    key: String,
    tree: toml::Value,
    place: Vec<usize>,
}

fn number(v: &toml::Value) -> Option<f64> {
    match v {
        toml::Value::Float(x) => Some(*x),
        toml::Value::Integer(i) => Some(*i as f64),
        _ => None,
    }
}

fn leaves(v: &toml::Value, place: &mut Vec<usize>, out: &mut Vec<(Vec<usize>, f64)>) -> bool {
    if let Some(x) = number(v) {
        out.push((place.clone(), x));
        return true;
    }
    let toml::Value::Array(a) = v else {
        return false;
    };
    a.iter().enumerate().all(|(i, v)| {
        place.push(i);
        let ok = leaves(v, place, out);
        place.pop();
        ok
    })
}

/// Splits `a.b[1][2]` into the key and the indices.
fn split(path: &str) -> Option<(&str, Vec<usize>)> {
    let Some(i) = path.find('[') else {
        return Some((path, Vec::new()));
    };
    let (key, mut rest) = path.split_at(i);
    let mut place = Vec::new();
    while !rest.is_empty() {
        let (n, r) = rest.strip_prefix('[')?.split_once(']')?;
        place.push(n.trim().parse().ok()?);
        rest = r;
    }
    Some((key, place))
}

/// The parameters of `path` in the case text `table`: one for a number, one
/// per component for a list.
pub fn find(table: &toml::Table, path: &str) -> Result<Vec<Parameter>> {
    let bad = |m: String| error(path, format!("the parameter `{path}` {m}"));
    let (key, place) = split(path).ok_or_else(|| {
        bad("is not a key of the case file (as `boundary.inlet.velocity[0]`)".into())
    })?;
    let mut parts = key.split('.');
    let missing = || {
        bad(
            "is not in the case file; write the key with its number there, or give it with an \
             override"
                .into(),
        )
    };
    let mut v = table
        .get(parts.next().unwrap_or_default())
        .ok_or_else(missing)?;
    for p in parts {
        v = v.as_table().and_then(|t| t.get(p)).ok_or_else(missing)?;
    }
    let tree = v.clone();
    let mut all = Vec::new();
    if !leaves(&tree, &mut Vec::new(), &mut all) || all.is_empty() {
        return Err(bad(match &tree {
            toml::Value::String(_) => {
                "is an expression or a word; name the number of [constants] it uses".into()
            }
            _ => "is not a number or a list of numbers".into(),
        }));
    }
    let largest = all.iter().fold(0.0, |m: f64, (_, x)| m.max(x.abs()));
    let out: Vec<Parameter> = all
        .into_iter()
        .filter(|(p, _)| p.starts_with(&place))
        .map(|(p, value)| Parameter {
            name: format!(
                "{key}{}",
                p.iter().map(|i| format!("[{i}]")).collect::<String>()
            ),
            value,
            size: [value.abs(), largest, 1.0]
                .into_iter()
                .find(|s| *s > 0.0)
                .unwrap_or(1.0),
            key: key.into(),
            tree: tree.clone(),
            place: p,
        })
        .collect();
    if out.is_empty() {
        return Err(bad("has an index beyond the list".into()));
    }
    Ok(out)
}

impl Parameter {
    /// The override that gives the parameter another value.
    pub fn set(&self, value: f64) -> String {
        let mut tree = self.tree.clone();
        let mut at = &mut tree;
        for &i in &self.place {
            if let toml::Value::Array(a) = at {
                at = &mut a[i];
            }
        }
        *at = toml::Value::Float(value);
        format!("{}={tree}", self.key)
    }

    /// The equations with the parameter at `value`: their inputs and the
    /// objectives.
    pub fn at(&self, value: f64, base: &Base) -> Result<(Inputs<f64>, Objectives)> {
        let mut case = (base.read)(&[self.set(value)])?;
        let moves = |what: &str| {
            error(
                &self.name,
                format!(
                    "the parameter `{}` changes {what}; stage A1 of the adjoint covers boundary \
                     values, properties and sources",
                    self.name
                ),
            )
        };
        if toml::Value::try_from(&case.mesh).ok() != base.mesh_section {
            return Err(moves("the mesh"));
        }
        // the start fields do not enter the equations
        case.initial.potential_flow = false;
        let session =
            Session::on_mesh(case, base.mesh.clone(), base.geo.clone(), &mut |_: &str| {})?;
        let other = model(&session.fl)?;
        let m = base.model;
        if other.disc.cell_volume != m.disc.cell_volume || other.disc.face_area != m.disc.face_area
        {
            return Err(moves("the shape of the cells"));
        }
        if other.mom_kind != m.mom_kind
            || other.flux_kind != m.flux_kind
            || other.ub_rule != m.ub_rule
            || other.pb_rule != m.pb_rule
            || other.reference.map(|r| r.0) != m.reference.map(|r| r.0)
        {
            return Err(moves("the kind of a boundary"));
        }
        if other.scheme != m.scheme || other.eps2 != m.eps2 {
            return Err(moves("the scheme"));
        }
        Ok((
            inputs_of(&session)?,
            Objectives::new(session.case(), &session.mesh)?,
        ))
    }
}

/// What the readings of the case with a moved parameter share.
pub struct Base<'a> {
    /// Reads the case with overrides.
    pub read: &'a Reader<'a>,
    /// The mesh.
    pub mesh: &'a Mesh,
    /// Its geometry.
    pub geo: &'a Geometry,
    /// The equations.
    pub model: &'a Model<'a>,
    /// `[mesh]` as the case gives it.
    pub mesh_section: Option<toml::Value>,
}

/// The rate of the inputs by a parameter, and the readings around it for
/// what depends on it directly.
pub struct Rate {
    /// ∂x/∂p.
    pub inputs: Inputs<f64>,
    /// The objectives with the parameter at p − 2h, p − h, p + h, p + 2h.
    objectives: [Objectives; 4],
    step: f64,
}

/// The fourth-order central difference of four values around a point.
const WEIGHTS: [f64; 4] = [1.0 / 12.0, -8.0 / 12.0, 8.0 / 12.0, -1.0 / 12.0];

impl Rate {
    /// Reads the case around the parameter.
    pub fn new(p: &Parameter, base: &Base) -> Result<Self> {
        let step = STEP * p.size;
        let read = |k: f64| p.at(p.value + k * step, base);
        let [a, b, c, d] = [read(-2.0)?, read(-1.0)?, read(1.0)?, read(2.0)?];
        // differences first: an input that does not move gives an exact 0
        let outer = d.0.zip(&a.0, |x, y| x - y);
        let inner = c.0.zip(&b.0, |x, y| x - y);
        let inputs = inner.zip(&outer, |i, o| (8.0 * i - o) / (12.0 * step));
        Ok(Self {
            inputs,
            objectives: [a.1, b.1, c.1, d.1],
            step,
        })
    }

    /// The derivative of the objectives' columns by the parameter with the
    /// state and the inputs of the equations held: a reference value, a
    /// constant of an expression, the operating pressure. `sums` evaluates
    /// the sums of a set of objectives at the state.
    pub fn explicit(&self, sums: impl Fn(&Objectives) -> Vec<f64>) -> Vec<f64> {
        let columns = |o: &Objectives| -> Vec<f64> {
            let s = sums(o);
            let zero = vec![0.0; s.len()];
            o.columns(&s, &zero).into_iter().map(|c| c.0).collect()
        };
        let v = self.objectives.each_ref().map(columns);
        (0..v[0].len())
            .map(|i| {
                let d: f64 = (0..4).map(|k| WEIGHTS[k] * (v[k][i] - v[1][i])).sum();
                d / self.step
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paths_find_numbers_and_components() {
        let t: toml::Table = toml::from_str(
            "[fluid]\nviscosity = 1e-3\n[boundary.inlet]\nvelocity = [0, 2.5, 0.0]\n\
             type = \"wall\"\n",
        )
        .unwrap();
        let p = find(&t, "fluid.viscosity").unwrap();
        assert_eq!((p.len(), p[0].value, p[0].size), (1, 1e-3, 1e-3));
        assert_eq!(p[0].set(0.25), "fluid.viscosity=0.25");
        let p = find(&t, "boundary.inlet.velocity").unwrap();
        assert_eq!(p.len(), 3);
        assert_eq!(p[2].name, "boundary.inlet.velocity[2]");
        assert_eq!((p[2].value, p[2].size), (0.0, 2.5));
        let p = find(&t, "boundary.inlet.velocity[1]").unwrap();
        assert_eq!((p.len(), p[0].value), (1, 2.5));
        assert_eq!(p[0].set(3.0), "boundary.inlet.velocity=[0, 3.0, 0.0]");
        for bad in [
            "fluid.density",
            "boundary.inlet.velocity[3]",
            "boundary.inlet.type",
            "boundary.inlet",
            "boundary.inlet.velocity[x]",
        ] {
            assert!(find(&t, bad).is_err(), "{bad}");
        }
    }
}
