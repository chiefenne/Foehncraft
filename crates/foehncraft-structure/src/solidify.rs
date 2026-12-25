//! `[solidification]` of a structural case: the march of
//! [`crate::growing`] through the temperatures of a transient flow run.

use crate::case::{Built, Case, SolidificationKeys};
use crate::growing::{Law, March, NodeState, Settings, Table};
use crate::mapping::{Mapper, Source};
use crate::model::DOFS;
use crate::solid::von_mises;
use crate::{Error, codes};
use serde::Serialize;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

fn bad(m: impl Into<String>) -> Error {
    Error::new(codes::CASE, format!("[solidification]: {}", m.into()))
}

/// The state of the part at one time.
#[derive(Debug, Clone)]
pub struct State {
    /// The step.
    pub step: usize,
    /// The time of the flow run (s); after the last file it stands still.
    pub time: f64,
    /// Displacements of every unknown.
    pub u: Vec<f64>,
    /// Temperature per node (K).
    pub temperature: Vec<f64>,
    /// Stress (Voigt), equivalent plastic strain and solid share per node.
    pub nodes: Vec<NodeState>,
}

/// One step of the history.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct Row {
    /// The step.
    pub step: usize,
    /// The time of the flow run (s).
    pub time: f64,
    /// The solid share of the volume.
    pub solid_fraction: f64,
    /// Largest von Mises stress at a node (Pa).
    pub max_von_mises: f64,
    /// Largest principal stress at a node (Pa).
    pub max_principal: f64,
    /// Largest equivalent plastic strain at a node.
    pub max_plastic_strain: f64,
    /// Newton iterations.
    pub iterations: usize,
    /// Iterations of the linear solver (0: direct).
    pub linear_iterations: usize,
}

/// The stress of a part that solidified.
#[derive(Debug, Clone)]
pub struct Solidified {
    /// The steps.
    pub rows: Vec<Row>,
    /// The kept states; the last one is the end.
    pub states: Vec<State>,
    /// Unknowns of the linear systems.
    pub unknowns: usize,
    /// The systems were factorised.
    pub direct: bool,
}

/// The largest principal value of a stress (Voigt order xx, yy, zz, xy, yz,
/// zx).
pub fn largest_principal(s: &[f64; 6]) -> f64 {
    let m = (s[0] + s[1] + s[2]) / 3.0;
    let (a, b, c) = (s[0] - m, s[1] - m, s[2] - m);
    let j2 = 0.5 * (a * a + b * b + c * c) + s[3] * s[3] + s[4] * s[4] + s[5] * s[5];
    if j2 <= 0.0 {
        return m;
    }
    let j3 = a * (b * c - s[4] * s[4]) - s[3] * (s[3] * c - s[4] * s[5])
        + s[5] * (s[3] * s[4] - b * s[5]);
    let r = (j2 / 3.0).sqrt();
    let angle = (j3 / (2.0 * r * r * r)).clamp(-1.0, 1.0).acos() / 3.0;
    m + 2.0 * r * angle.cos()
}

#[derive(serde::Deserialize)]
struct Entry {
    time: f64,
    files: std::collections::BTreeMap<String, String>,
}

#[derive(serde::Deserialize)]
struct Series {
    entries: Vec<Entry>,
}

/// The times and field files of a `series.json`.
fn series(path: &Path) -> Result<Vec<(f64, PathBuf)>, Error> {
    let text =
        std::fs::read_to_string(path).map_err(|e| bad(format!("{}: {e}", path.display())))?;
    let s: Series = serde_json::from_str(&text)
        .map_err(|e| bad(format!("{} is not a series.json: {e}", path.display())))?;
    let dir = path.parent().unwrap_or(Path::new("."));
    let v: Vec<(f64, PathBuf)> = s
        .entries
        .iter()
        .filter_map(|e| Some((e.time, dir.join(e.files.get("fields")?))))
        .collect();
    if v.is_empty() {
        return Err(bad(format!(
            "{} names no field files: run the flow case with `[output] fields_every`",
            path.display()
        )));
    }
    if v.windows(2).any(|w| w[1].0 <= w[0].0) {
        return Err(bad(format!(
            "the times of {} do not increase",
            path.display()
        )));
    }
    Ok(v)
}

fn laws(case: &Case, built: &Built) -> Result<Vec<Law>, Error> {
    let table = |p: &Option<Vec<[f64; 2]>>, what: &str| -> Result<Option<Table>, Error> {
        p.as_ref()
            .map(|p| {
                Table::new(p.clone())
                    .filter(|t| t.values().all(|v| v >= 0.0))
                    .ok_or_else(|| {
                        bad(format!(
                            "{what}: give points [K, value] with increasing temperatures and \
                             values that are not negative"
                        ))
                    })
            })
            .transpose()
    };
    let mut out: Vec<Option<Law>> = vec![None; built.model.solid_props.len()];
    for keys in &case.solids {
        let (Some(part), Some(m)) = (
            built.solids.get(&keys.name),
            case.materials.get(&keys.material),
        ) else {
            continue;
        };
        let name = &keys.material;
        let young = table(&m.young_curve, &format!("[materials.{name}] young_curve"))?
            .unwrap_or_else(|| Table::constant(m.young));
        if young.values().any(|v| v <= 0.0) {
            return Err(bad(format!(
                "[materials.{name}] young_curve must be positive"
            )));
        }
        let expansion = m.expansion.filter(|a| a.is_finite()).ok_or_else(|| {
            bad(format!(
                "the material `{name}` needs `expansion` (1/K), the cause of the stress"
            ))
        })?;
        if !(m.hardening >= 0.0 && m.hardening.is_finite())
            || m.solidus.is_some_and(|t| !(t > 0.0 && t.is_finite()))
        {
            return Err(bad(format!(
                "[materials.{name}] `hardening` must not be negative and `solidus` must be \
                 positive"
            )));
        }
        out[built.model.solids[part.elements.start].props] = Some(Law {
            young,
            poisson: m.poisson,
            expansion,
            yield_stress: table(&m.yield_stress, &format!("[materials.{name}] yield_stress"))?,
            hardening: m.hardening,
            solidus: m.solidus,
            relaxation: None,
        });
    }
    out.into_iter()
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| bad("a solid without a material"))
}

/// Runs the march of a case.
pub fn run(case: &Case, keys: &SolidificationKeys, built: &Built) -> Result<Solidified, Error> {
    let model = &built.model;
    let laws = laws(case, built)?;
    if keys.steps_per_file == 0 || (keys.cool_to.is_some() && keys.cool_steps == 0) {
        return Err(bad("`steps_per_file` and `cool_steps` must be at least 1"));
    }
    if [keys.initial, keys.cool_to]
        .iter()
        .flatten()
        .any(|t| !(t.is_finite() && *t > 0.0))
    {
        return Err(bad("`initial` and `cool_to` are temperatures in K"));
    }
    let k = keys.neighbours.unwrap_or(20);
    if !(4..=1000).contains(&k) {
        return Err(bad("`neighbours` must be 4 to 1000"));
    }
    let mut settings = Settings {
        solver: keys.solver,
        ..Settings::default()
    };
    if let Some(t) = keys.tolerance {
        if !(t > 0.0 && t < 1.0) {
            return Err(bad("`tolerance` must be between 0 and 1"));
        }
        settings.tolerance = t;
    }
    let mut ties = Vec::new();
    for f in &keys.flat {
        let faces = built
            .solids
            .get(&f.part)
            .and_then(|p| p.surfaces.get(&f.surface))
            .ok_or_else(|| {
                bad(format!(
                    "flat: no surface `{}` on a solid `{}`",
                    f.surface, f.part
                ))
            })?;
        let mut nodes: Vec<usize> = faces.iter().flatten().copied().collect();
        nodes.sort_unstable();
        nodes.dedup();
        ties.push(
            nodes
                .iter()
                .map(|n| DOFS * n + f.along.index())
                .collect::<Vec<_>>(),
        );
    }
    let path = case.resolve(&keys.series);
    let files = series(&path)?;
    let read = |file: &Path| -> Result<Vec<f64>, Error> {
        let (src, _) = Source::from_vtkhdf(file, &keys.field, &keys.zones)
            .map_err(|e| bad(format!("{}: {e}", file.display())))?;
        let mapper = Mapper::new(src, k);
        model
            .nodes
            .iter()
            .map(|x| {
                let y = std::array::from_fn(|d| x[d] + keys.offset[d]);
                let f = mapper.fit(y);
                if f.distance.is_nan() || f.distance > f.size || !f.value.is_finite() {
                    return Err(bad(format!(
                        "the node at {x:?} is {:.3e} m from the nearest cell centre of the flow \
                         result (cell size {:.3e} m): check the units, `offset` and `zones`",
                        f.distance, f.size
                    )));
                }
                Ok(f.value)
            })
            .collect()
    };
    let nn = model.nodes.len();
    // the temperatures to march through, from the state at the start
    let mut files = files.into_iter();
    let (mut time, mut from) = match keys.initial {
        Some(t) => (0.0, vec![t; nn]),
        None => {
            let (t, f) = files.next().ok_or_else(|| bad("no field file"))?;
            (t, read(&f)?)
        }
    };
    let mut march = March::new(model, &laws, &ties, &from, settings)?;
    let mut out = Solidified {
        rows: Vec::new(),
        states: Vec::new(),
        unknowns: march.unknowns(),
        direct: march.is_direct(),
    };
    let mut targets: Vec<(Option<PathBuf>, f64, usize)> = files
        .map(|(t, f)| (Some(f), t, keys.steps_per_file))
        .collect();
    if keys.cool_to.is_some() {
        let last = targets.last().map_or(time, |t| t.1);
        targets.push((None, last, keys.cool_steps));
    }
    let count: usize = targets.iter().map(|t| t.2).sum();
    if count == 0 {
        return Err(bad(
            "one field file and no `cool_to`: nothing to march through",
        ));
    }
    let mut step = 0;
    for (file, end, n) in targets {
        let to = match (&file, keys.cool_to) {
            (Some(f), _) => read(f)?,
            (None, c) => vec![c.unwrap_or(0.0); nn],
        };
        for i in 1..=n {
            let w = i as f64 / n as f64;
            let t: Vec<f64> = from
                .iter()
                .zip(&to)
                .map(|(a, b)| (1.0 - w) * a + w * b)
                .collect();
            let now = time + w * (end - time);
            step += 1;
            let s = march.step(&t).map_err(|e| {
                Error::new(
                    e.code,
                    format!("step {step} (t = {now:.6e} s): {}", e.message),
                )
            })?;
            let nodes = march.at_nodes();
            let top = |f: &dyn Fn(&NodeState) -> f64| {
                nodes.iter().map(f).fold(f64::NEG_INFINITY, f64::max)
            };
            out.rows.push(Row {
                step,
                time: now,
                solid_fraction: march.solid_fraction(),
                max_von_mises: top(&|n| von_mises(&n.0)),
                max_principal: top(&|n| largest_principal(&n.0)),
                max_plastic_strain: top(&|n| n.1),
                iterations: s.iterations,
                linear_iterations: s.linear,
            });
            if step == count || (keys.output_every > 0 && step.is_multiple_of(keys.output_every)) {
                out.states.push(State {
                    step,
                    time: now,
                    u: march.u.clone(),
                    temperature: t,
                    nodes,
                });
            }
        }
        (time, from) = (end, to);
    }
    Ok(out)
}

impl Solidified {
    /// The part of `result.json`.
    pub fn to_json(&self, built: &Built) -> Value {
        let mut j = json!({
            "steps": self.rows.len(),
            "unknowns": self.unknowns,
            "solver": if self.direct { "direct" } else { "iterative" },
            "newton_iterations": self.rows.iter().map(|r| r.iterations).sum::<usize>(),
        });
        if let Some(r) = self.rows.last() {
            j["end"] = json!(r);
        }
        if let Some(s) = self.states.last() {
            j["points"] = built
                .points
                .iter()
                .map(|(k, &n)| {
                    let (stress, plastic, solid) = &s.nodes[n];
                    (
                        k.clone(),
                        json!({
                            "node": n,
                            "displacement": &s.u[DOFS * n..DOFS * n + 3],
                            "stress": stress,
                            "von_mises": von_mises(stress),
                            "plastic_strain": plastic,
                            "solid": solid,
                        }),
                    )
                })
                .collect::<serde_json::Map<_, _>>()
                .into();
        }
        j
    }

    /// The history as CSV (`solidification.csv`).
    pub fn to_csv(&self) -> String {
        use std::fmt::Write;
        let mut s = String::from(
            "step,time,solid_fraction,max_von_mises,max_principal,max_plastic_strain,\
             iterations,linear_iterations\n",
        );
        for r in &self.rows {
            let _ = writeln!(
                s,
                "{},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{},{}",
                r.step,
                r.time,
                r.solid_fraction,
                r.max_von_mises,
                r.max_principal,
                r.max_plastic_strain,
                r.iterations,
                r.linear_iterations
            );
        }
        s
    }
}

impl State {
    /// The point data of a legacy VTK file.
    pub fn point_data(&self, s: &mut String) {
        use std::fmt::Write;
        let _ = writeln!(s, "VECTORS displacement double");
        for n in 0..self.nodes.len() {
            let u = &self.u[DOFS * n..DOFS * n + 3];
            let _ = writeln!(s, "{:.9e} {:.9e} {:.9e}", u[0], u[1], u[2]);
        }
        let mut scalar = |name: &str, f: &dyn Fn(usize) -> f64| {
            let _ = writeln!(s, "SCALARS {name} double 1\nLOOKUP_TABLE default");
            for n in 0..self.nodes.len() {
                let _ = writeln!(s, "{:.9e}", f(n));
            }
        };
        scalar("temperature", &|n| self.temperature[n]);
        scalar("solid", &|n| self.nodes[n].2);
        scalar("von_mises", &|n| von_mises(&self.nodes[n].0));
        scalar("largest_principal", &|n| {
            largest_principal(&self.nodes[n].0)
        });
        scalar("plastic_strain", &|n| self.nodes[n].1);
        for (i, c) in ["xx", "yy", "zz", "xy", "yz", "zx"].iter().enumerate() {
            scalar(&format!("stress_{c}"), &|n| self.nodes[n].0[i]);
        }
    }
}
