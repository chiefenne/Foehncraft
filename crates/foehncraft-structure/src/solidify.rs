//! `[solidification]` of a structural case: the march of
//! [`crate::growing`] through the temperatures of a transient flow run.

use crate::case::{Built, Case, CreepKeys, CreepLaw, SolidificationKeys};
use crate::growing::{Creep, Law, March, NodeState, Settings, Table};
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
    /// The melt pressure at which the material of a node set (Pa).
    pub born: Vec<f64>,
    /// How far every node has moved since its material set (m).
    pub since_set: Vec<[f64; 3]>,
    /// The temperature at which it set (K).
    pub set_temperature: Vec<f64>,
    /// The mould still holds the part.
    pub held: bool,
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

/// The gas constant (J/(mol K)).
const R: f64 = 8.314_462_618;

fn creep(name: &str, c: &CreepKeys) -> Result<Creep, Error> {
    let good = [c.rate, c.stress, c.exponent]
        .iter()
        .all(|v| *v > 0.0 && v.is_finite())
        && c.activation_energy >= 0.0
        && c.activation_energy.is_finite();
    if !good {
        return Err(bad(format!(
            "[materials.{name}.creep]: `rate`, `stress` and `exponent` must be positive and \
             `activation_energy` not negative"
        )));
    }
    Ok(Creep {
        rate: c.rate,
        stress: c.stress,
        exponent: c.exponent,
        activation: c.activation_energy / R,
        sinh: c.law == CreepLaw::Garofalo,
    })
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
        let expansion = match table(
            &m.expansion_curve,
            &format!("[materials.{name}] expansion_curve"),
        )? {
            Some(t) => t,
            None => Table::constant(m.expansion.filter(|a| a.is_finite()).ok_or_else(|| {
                bad(format!(
                    "the material `{name}` needs `expansion` (1/K), the cause of the stress"
                ))
            })?),
        };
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
            hardening: table(
                &m.hardening_curve,
                &format!("[materials.{name}] hardening_curve"),
            )?
            .unwrap_or_else(|| Table::constant(m.hardening)),
            ludwik: match &m.ludwik {
                Some(_) if m.yield_stress.is_some() || m.creep.is_some() => {
                    return Err(bad(format!(
                        "[materials.{name}.ludwik] stands in place of `yield_stress` and `creep`: \
                         give one of them"
                    )));
                }
                Some(l) => {
                    let curve = |p: &Vec<[f64; 2]>, what: &str| {
                        table(
                            &Some(p.clone()),
                            &format!("[materials.{name}.ludwik] {what}"),
                        )
                    };
                    let (k, n, r) = (
                        curve(&l.consistency, "consistency")?,
                        curve(&l.hardening, "hardening")?,
                        curve(&l.rate, "rate")?,
                    );
                    let good = |v: f64| v > 0.0 && v.is_finite();
                    match (k, n, r) {
                        (Some(consistency), Some(hardening), Some(rate))
                            if consistency.values().all(good)
                                && good(l.least_rate)
                                && good(l.least_strain) =>
                        {
                            Some(crate::growing::Ludwik {
                                consistency,
                                hardening,
                                rate,
                                least_rate: l.least_rate,
                                least_strain: l.least_strain,
                            })
                        }
                        _ => {
                            return Err(bad(format!(
                                "[materials.{name}.ludwik]: `consistency`, `least_rate` and \
                                 `least_strain` must be positive"
                            )));
                        }
                    }
                }
                None => None,
            },
            creep: m.creep.as_ref().map(|c| creep(name, c)).transpose()?,
            solidus: m.solidus,
            relaxation: table(
                &m.relaxation_time,
                &format!("[materials.{name}] relaxation_time"),
            )?
            .map(|t| {
                if t.values().all(|v| v > 0.0) {
                    Ok(t)
                } else {
                    Err(bad(format!(
                        "[materials.{name}] relaxation_time must be positive"
                    )))
                }
            })
            .transpose()?,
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
    // what the mould holds until it lets go
    let mut held = model.fixed.clone();
    for h in &keys.held {
        let faces = built
            .solids
            .get(&h.part)
            .and_then(|p| p.surfaces.get(&h.surface))
            .ok_or_else(|| {
                bad(format!(
                    "held: no surface `{}` on a solid `{}`",
                    h.surface, h.part
                ))
            })?;
        for &n in faces.iter().flatten() {
            for f in &h.fix {
                let axes: &[usize] = match f {
                    crate::case::DofName::All => &[0, 1, 2],
                    crate::case::DofName::Ux => &[0],
                    crate::case::DofName::Uy => &[1],
                    crate::case::DofName::Uz => &[2],
                    _ => return Err(bad("held: `fix` takes `ux`, `uy`, `uz` or `all`")),
                };
                for d in axes {
                    held[DOFS * n + d] = true;
                }
            }
        }
    }
    if keys.held.is_empty() && keys.release.is_some() {
        return Err(bad(
            "`release` is the time the `held` surfaces are let go: give them",
        ));
    }
    if !(keys.pressure_reference.is_finite() && keys.cool_time >= 0.0)
        || keys.release.is_some_and(|t| !t.is_finite())
    {
        return Err(bad(
            "`pressure_reference` and `release` must be numbers, `cool_time` not negative",
        ));
    }
    let path = case.resolve(&keys.series);
    let files = match &keys.strand {
        Some(s) => {
            if !(s.time > 0.0 && s.time.is_finite() && s.velocity.iter().all(|v| v.is_finite()))
                || s.steps == 0
            {
                return Err(bad(
                    "strand: `time` must be positive, `steps` at least 1 and `velocity` finite",
                ));
            }
            // (the start is the first step, or `initial`)
            (usize::from(keys.initial.is_some())..=s.steps)
                .map(|i| (s.time * i as f64 / s.steps as f64, path.clone()))
                .collect()
        }
        None => series(&path)?,
    };
    // where a node is in the flow mesh at the time t: a slice of a strand
    // moves with the metal
    let place = |x: &[f64; 3], t: f64| -> [f64; 3] {
        let Some(s) = &keys.strand else {
            return std::array::from_fn(|d| x[d] + keys.offset[d]);
        };
        let x = match s.axis.map(|a| a.index()) {
            Some(a) => {
                let (b, c) = (x[(a + 1) % 3], x[(a + 2) % 3]);
                [0.0, b.hypot(c), 0.0]
            }
            None => *x,
        };
        std::array::from_fn(|d| x[d] + keys.offset[d] + s.velocity[d] * t)
    };
    // the ends of the flow mesh along the way of a strand
    let ends = std::cell::RefCell::new([[f64::NEG_INFINITY, f64::INFINITY]; 3]);
    // (a strand reads the same file at every step)
    let kept: std::cell::RefCell<Vec<(PathBuf, String, std::rc::Rc<Mapper>)>> =
        std::cell::RefCell::default();
    let read = |(t, file): (f64, &Path), field: &str| -> Result<Vec<f64>, Error> {
        let known = (kept.borrow().iter())
            .find(|(p, f, _)| p == file && f == field)
            .map(|(_, _, m)| m.clone());
        let mapper = match known {
            Some(m) => m,
            None => {
                let (src, _) = Source::from_vtkhdf(file, field, &keys.zones)
                    .map_err(|e| bad(format!("{}: {e}", file.display())))?;
                if let Some(s) = &keys.strand {
                    for (d, end) in ends.borrow_mut().iter_mut().enumerate() {
                        let x = || src.centres.iter().map(|c| c[d]);
                        *end = match s.velocity[d] == 0.0 {
                            true => [f64::NEG_INFINITY, f64::INFINITY],
                            false => [
                                x().fold(f64::INFINITY, f64::min),
                                x().fold(f64::NEG_INFINITY, f64::max),
                            ],
                        };
                    }
                }
                let m = std::rc::Rc::new(Mapper::new(src, k));
                if keys.strand.is_some() {
                    kept.borrow_mut()
                        .push((file.to_path_buf(), field.to_string(), m.clone()));
                }
                m
            }
        };
        model
            .nodes
            .iter()
            .map(|x| {
                let (at, ends) = (place(x, t), ends.borrow());
                let at = std::array::from_fn(|d| at[d].max(ends[d][0]).min(ends[d][1]));
                let f = mapper.fit(at);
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
    // the melt pressure above its reference; none: zero
    let melt = |file: (f64, &Path)| -> Result<Vec<f64>, Error> {
        match &keys.pressure {
            Some(field) => Ok(read(file, field)?
                .iter()
                .map(|p| (p - keys.pressure_reference).max(0.0))
                .collect()),
            None => Ok(vec![0.0; nn]),
        }
    };
    // what decides where the part is solid, less its threshold; none: the
    // temperature against the solidus
    let set = |file: (f64, &Path)| -> Result<Option<Vec<f64>>, Error> {
        keys.set_field
            .as_ref()
            .map(|field| {
                Ok(read(file, field)?
                    .iter()
                    .map(|v| v - keys.set_above)
                    .collect())
            })
            .transpose()
    };
    if keys.set_field.is_some() && keys.initial.is_some() {
        return Err(bad(
            "`set_field` starts at the first field file: it does not go with `initial`",
        ));
    }
    // the temperatures to march through, from the state at the start
    let mut files = files.into_iter().peekable();
    let (mut time, mut from, mut p_from, mut s_from) = match keys.initial {
        Some(t) => {
            let p = match files.peek() {
                Some((t, f)) => melt((*t, f.as_path()))?,
                None => vec![0.0; nn],
            };
            (0.0, vec![t; nn], p, None)
        }
        None => {
            let (t, f) = files.next().ok_or_else(|| bad("no field file"))?;
            let f = (t, f.as_path());
            (t, read(f, &keys.field)?, melt(f)?, set(f)?)
        }
    };
    let mut march = March::new(model, &laws, &ties, &from, settings)?;
    if keys.pressure.is_some() {
        march.set_pressure(&p_from);
    }
    if let Some(s) = &s_from {
        march.set_criterion(s)?;
    }
    let mut holding = !keys.held.is_empty();
    if holding {
        march.set_supports(&held)?;
    }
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
    if targets.iter().map(|t| t.2).sum::<usize>() == 0 {
        return Err(bad(
            "one field file and no `cool_to`: nothing to march through",
        ));
    }
    let mut step = 0;
    let last_file = targets
        .iter()
        .rev()
        .find(|t| t.0.is_some())
        .map_or(time, |t| t.1);
    let release = keys.release.unwrap_or(last_file);
    let record =
        |march: &March, out: &mut Solidified, row: Row, t: &[f64], held: bool, keep: bool| {
            let nodes = march.at_nodes();
            let top = |f: &dyn Fn(&NodeState) -> f64| {
                nodes.iter().map(f).fold(f64::NEG_INFINITY, f64::max)
            };
            out.rows.push(Row {
                solid_fraction: march.solid_fraction(),
                max_von_mises: top(&|n| von_mises(&n.0)),
                max_principal: top(&|n| largest_principal(&n.0)),
                max_plastic_strain: top(&|n| n.1),
                ..row
            });
            if keep {
                out.states.push(State {
                    step: row.step,
                    time: row.time,
                    u: march.u.clone(),
                    temperature: t.to_vec(),
                    nodes,
                    born: march.born_at_nodes(),
                    since_set: march.since_set(),
                    set_temperature: march.set_temperature_at_nodes(),
                    held,
                });
            }
        };
    let located = |e: Error, step: usize, now: f64| {
        Error::new(
            e.code,
            format!("step {step} (t = {now:.6e} s): {}", e.message),
        )
    };
    for (file, end, n) in targets {
        let (to, p_to, s_to) = match (&file, keys.cool_to) {
            (Some(f), _) => {
                let f = (end, f.as_path());
                (read(f, &keys.field)?, melt(f)?, set(f)?)
            }
            // (what is still melt when the fields end sets on the way to
            // `cool_to`)
            (None, c) => (
                vec![c.unwrap_or(0.0); nn],
                vec![0.0; nn],
                s_from.as_ref().map(|_| vec![1.0; nn]),
            ),
        };
        let dt = if file.is_some() {
            (end - time) / n as f64
        } else {
            keys.cool_time / n as f64
        };
        for i in 1..=n {
            let w = i as f64 / n as f64;
            let mix = |a: &[f64], b: &[f64]| -> Vec<f64> {
                a.iter()
                    .zip(b)
                    .map(|(a, b)| (1.0 - w) * a + w * b)
                    .collect()
            };
            let (t, p) = (mix(&from, &to), mix(&p_from, &p_to));
            let now = time + w * (end - time);
            // the mould lets go before the first step that ends after
            // `release`: one step without time, at the state it had
            let before = time + (w - 1.0 / n as f64) * (end - time);
            if holding && (file.is_none() || before >= release - 1e-12 * release.abs()) {
                holding = false;
                march.set_supports(&model.fixed)?;
                let w0 = (i - 1) as f64 / n as f64;
                let at = |a: &[f64], b: &[f64]| -> Vec<f64> {
                    a.iter()
                        .zip(b)
                        .map(|(a, b)| (1.0 - w0) * a + w0 * b)
                        .collect()
                };
                let (t0, p0) = (at(&from, &to), at(&p_from, &p_to));
                if let (Some(a), Some(b)) = (&s_from, &s_to) {
                    march.set_criterion(&at(a, b))?;
                }
                step += 1;
                let s = march
                    .step_with(&t0, &p0, 0.0)
                    .map_err(|e| located(e, step, before))?;
                let row = Row {
                    step,
                    time: before,
                    solid_fraction: 0.0,
                    max_von_mises: 0.0,
                    max_principal: 0.0,
                    max_plastic_strain: 0.0,
                    iterations: s.iterations,
                    linear_iterations: s.linear,
                };
                record(&march, &mut out, row, &t0, false, true);
            }
            if let (Some(a), Some(b)) = (&s_from, &s_to) {
                march.set_criterion(&mix(a, b))?;
            }
            step += 1;
            let s = march
                .step_with(&t, &p, dt)
                .map_err(|e| located(e, step, now))?;
            let row = Row {
                step,
                time: now,
                solid_fraction: 0.0,
                max_von_mises: 0.0,
                max_principal: 0.0,
                max_plastic_strain: 0.0,
                iterations: s.iterations,
                linear_iterations: s.linear,
            };
            let last = file.is_none() && i == n;
            let keep = last || (keys.output_every > 0 && step.is_multiple_of(keys.output_every));
            record(&march, &mut out, row, &t, holding, keep);
        }
        (time, from, p_from, s_from) = (end, to, p_to, s_to);
    }
    // a march that ends with its last file: the end is kept, and a mould
    // that still holds lets go there
    if holding {
        march.set_supports(&model.fixed)?;
        step += 1;
        let s = march
            .step_with(&from, &p_from, 0.0)
            .map_err(|e| located(e, step, time))?;
        let row = Row {
            step,
            time,
            solid_fraction: 0.0,
            max_von_mises: 0.0,
            max_principal: 0.0,
            max_plastic_strain: 0.0,
            iterations: s.iterations,
            linear_iterations: s.linear,
        };
        record(&march, &mut out, row, &from, false, true);
    } else if out.states.last().is_none_or(|s| s.step != step) {
        let nodes = march.at_nodes();
        out.states.push(State {
            step,
            time,
            u: march.u.clone(),
            temperature: from.clone(),
            nodes,
            born: march.born_at_nodes(),
            since_set: march.since_set(),
            set_temperature: march.set_temperature_at_nodes(),
            held: false,
        });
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
                            "displacement_since_set": s.since_set[n],
                            "stress": stress,
                            "von_mises": von_mises(stress),
                            "plastic_strain": plastic,
                            "solid": solid,
                            "frozen_pressure": s.born[n],
                            "set_temperature": s.set_temperature[n],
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
        let _ = writeln!(s, "VECTORS displacement_since_set double");
        for u in &self.since_set {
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
        scalar("frozen_pressure", &|n| self.born[n]);
        scalar("set_temperature", &|n| self.set_temperature[n]);
        for (i, c) in ["xx", "yy", "zz", "xy", "yz", "zx"].iter().enumerate() {
            scalar(&format!("stress_{c}"), &|n| self.nodes[n].0[i]);
        }
    }
}
