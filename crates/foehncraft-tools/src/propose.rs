//! `study.propose`: which designs to run next.
//!
//! The optimiser of a design study, without the runs: the caller gives the
//! parameters with their bounds and every design it has evaluated, and gets
//! the next designs to evaluate (ask and tell). How a design becomes a mesh
//! and a run is the caller's: a script that moves the vanes of a duct and
//! meshes it with another program, a case key, a measurement. The tool keeps
//! no state, so a study goes on after a stop from its own table, and the
//! same table and seed give the same proposals.
//!
//! Strategies: `sampling` (Sobol points), `genetic` (NSGA-II with real
//! numbers) and `bayesian` (kriging and expected improvement); the methods
//! and their papers are in `foehncraft_opt`'s `sobol`, `genetic` and
//! `bayes`.

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_core::rng;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_opt::{bayes, genetic, pareto, sobol};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// One parameter of the designs.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DesignParameter {
    /// Its name.
    pub name: String,
    /// Smallest value.
    pub min: f64,
    /// Largest value.
    pub max: f64,
}

/// How the next designs are chosen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Strategy {
    /// Sobol points spread over the whole box, whatever the results are.
    Sampling,
    /// Offspring of the best designs by crossover and mutation (NSGA-II,
    /// Deb et al. 2002).
    Genetic,
    /// Where a kriging model expects the largest improvement (Jones,
    /// Schonlau and Welch 1998; with several objectives Knowles 2006).
    Bayesian,
}

/// A design that was evaluated.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Evaluated {
    /// The value of every parameter.
    pub parameters: BTreeMap<String, f64>,
    /// The value of every objective. Leave out for a design that failed (no
    /// mesh, a run that did not settle): it counts as no better than the
    /// worst design that ran, so the search keeps away from it.
    #[serde(default)]
    pub objectives: Option<BTreeMap<String, f64>>,
}

/// Input of `study.propose`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ProposeInput {
    /// The strategy.
    pub strategy: Strategy,
    /// The parameters with their bounds.
    pub parameters: Vec<DesignParameter>,
    /// The objectives, all minimised: one for a search of the best design,
    /// several for the trade-off between them. Evaluated designs may carry
    /// more values than these.
    pub objectives: Vec<String>,
    /// Every design evaluated so far, in order.
    #[serde(default)]
    pub evaluated: Vec<Evaluated>,
    /// How many designs to propose (default 1).
    #[serde(default)]
    pub count: Option<usize>,
    /// The first designs of `genetic` and `bayesian` are Sobol points until
    /// this many are evaluated (default: twice the parameters, at least 8).
    #[serde(default)]
    pub initial: Option<usize>,
    /// Parents that `genetic` keeps (default 12).
    #[serde(default)]
    pub population: Option<usize>,
    /// Seed of the random numbers (default 1).
    #[serde(default)]
    pub seed: Option<u64>,
}

/// What the kriging model says about one objective.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ModelReport {
    /// The objective.
    pub objective: String,
    /// The length of every parameter in widths of its range: a short one is
    /// a parameter the objective depends on strongly, one above 3 hardly
    /// matters.
    pub lengths: BTreeMap<String, f64>,
    /// How well the model predicts every design from the others: the root
    /// mean square error over the spread of the values. Near 0 it predicts,
    /// near 1 it knows nothing.
    pub cross_error: f64,
}

/// Output of `study.propose`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ProposeOutput {
    /// The next designs.
    pub designs: Vec<BTreeMap<String, f64>>,
    /// How they were made: `sampling`, `genetic` or `bayesian`; `sampling`
    /// also for the first designs of the other two.
    pub made_by: Strategy,
    /// Per objective the evaluated design with the smallest value (its place
    /// in `evaluated`); empty without one.
    pub best: BTreeMap<String, usize>,
    /// The evaluated designs that no other beats in every objective, sorted
    /// by the first objective.
    pub front: Vec<usize>,
    /// The kriging model of every objective (`bayesian`, once it is used).
    pub models: Vec<ModelReport>,
}

fn input_error(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::TOOL_DESIGNS, msg))
}

/// The evaluated designs in the unit box and their objectives; a failed one
/// has `None`.
type Table = (Vec<Vec<f64>>, Vec<Option<Vec<f64>>>);

fn table(a: &ProposeInput) -> Result<Table> {
    let mut x = Vec::new();
    let mut y = Vec::new();
    for (i, d) in a.evaluated.iter().enumerate() {
        let mut point = Vec::new();
        for p in &a.parameters {
            let v = d.parameters.get(&p.name).copied().ok_or_else(|| {
                input_error(format!("evaluated design {i} has no value of `{}`", p.name))
            })?;
            let u = (v - p.min) / (p.max - p.min);
            if !(-1e-9..=1.0 + 1e-9).contains(&u) {
                return Err(input_error(format!(
                    "evaluated design {i}: `{}` = {v} lies outside {} to {}",
                    p.name, p.min, p.max
                )));
            }
            point.push(u.clamp(0.0, 1.0));
        }
        x.push(point);
        y.push(match &d.objectives {
            None => None,
            Some(o) => Some(
                a.objectives
                    .iter()
                    .map(|n| {
                        o.get(n).copied().filter(|v| v.is_finite()).ok_or_else(|| {
                            input_error(format!(
                                "evaluated design {i} has no finite value of the objective `{n}`; leave `objectives` out for a design that failed"
                            ))
                        })
                    })
                    .collect::<Result<Vec<f64>>>()?,
            ),
        });
    }
    Ok((x, y))
}

fn check(a: &ProposeInput) -> Result<()> {
    if a.parameters.is_empty() || a.objectives.is_empty() {
        return Err(input_error("no parameter or no objective is given"));
    }
    if a.parameters.len() > sobol::MAX_DIMENSION {
        return Err(input_error(format!(
            "{} parameters: at most {} are supported",
            a.parameters.len(),
            sobol::MAX_DIMENSION
        )));
    }
    for p in &a.parameters {
        if !(p.min.is_finite() && p.max.is_finite() && p.max > p.min) {
            return Err(input_error(format!(
                "parameter `{}`: `max` must be above `min`",
                p.name
            )));
        }
    }
    let mut names: Vec<&String> = a.parameters.iter().map(|p| &p.name).collect();
    names.sort();
    let mut goals: Vec<&String> = a.objectives.iter().collect();
    goals.sort();
    if names.windows(2).any(|w| w[0] == w[1]) || goals.windows(2).any(|w| w[0] == w[1]) {
        return Err(input_error("a parameter or an objective is given twice"));
    }
    Ok(())
}

/// The numbers of the search: a key per call that no other call shares.
fn draws(seed: u64, purpose: u64, done: u64) -> impl FnMut() -> f64 {
    let mut k = 0;
    move || {
        k += 1;
        rng::uniform_keyed([rng::stream::DESIGN_SEARCH, seed, done << 8 | purpose, k])
    }
}

fn propose(a: &ProposeInput) -> Result<ProposeOutput> {
    check(a)?;
    let (x, y) = table(a)?;
    let count = a.count.unwrap_or(1).max(1);
    let seed = a.seed.unwrap_or(1);
    let n = a.parameters.len();
    let initial = a.initial.unwrap_or((2 * n).max(8)).max(3);
    let ran: Vec<usize> = (0..x.len()).filter(|&i| y[i].is_some()).collect();
    let values: Vec<Vec<f64>> = ran.iter().filter_map(|&i| y[i].clone()).collect();
    // a failed design gets the worst value of every objective
    let worst: Vec<f64> = (0..a.objectives.len())
        .map(|k| {
            values
                .iter()
                .map(|v| v[k])
                .fold(f64::NEG_INFINITY, f64::max)
        })
        .collect();
    let filled: Vec<Vec<f64>> = y
        .iter()
        .map(|v| v.clone().unwrap_or_else(|| worst.clone()))
        .collect();
    let mut made_by = a.strategy;
    let mut uniform = draws(seed, 1, x.len() as u64);
    let found = match a.strategy {
        Strategy::Sampling => None,
        _ if x.len() < initial || ran.len() < 3 => None,
        Strategy::Genetic => Some(genetic::offspring(
            &x,
            &filled,
            a.population.unwrap_or(12),
            count,
            &mut uniform,
        )),
        Strategy::Bayesian => bayes::proposals(&x, &filled, count, &mut uniform),
    };
    let points = match found {
        Some(p) => p,
        None => {
            made_by = Strategy::Sampling;
            // one shift per seed, so that later calls continue the sequence
            sobol::points(n, x.len(), count, &mut draws(seed, 0, 0))
                .ok_or_else(|| input_error("too many parameters"))?
        }
    };
    let models = if made_by == Strategy::Bayesian {
        let mut out = Vec::new();
        for (k, name) in a.objectives.iter().enumerate() {
            let xs: Vec<Vec<f64>> = ran.iter().map(|&i| x[i].clone()).collect();
            let ys: Vec<f64> = values.iter().map(|v| v[k]).collect();
            if let Some(m) = bayes::Kriging::fit(&xs, &ys, &mut uniform) {
                out.push(ModelReport {
                    objective: name.clone(),
                    lengths: a
                        .parameters
                        .iter()
                        .zip(m.lengths())
                        .map(|(p, l)| (p.name.clone(), *l))
                        .collect(),
                    cross_error: m.cross_error(&ys),
                });
            }
        }
        out
    } else {
        Vec::new()
    };
    let mut best = BTreeMap::new();
    for (k, name) in a.objectives.iter().enumerate() {
        if let Some(i) = (0..ran.len()).min_by(|&i, &j| values[i][k].total_cmp(&values[j][k])) {
            best.insert(name.clone(), ran[i]);
        }
    }
    Ok(ProposeOutput {
        designs: points
            .iter()
            .map(|u| {
                a.parameters
                    .iter()
                    .zip(u)
                    .map(|(p, v)| (p.name.clone(), p.min + v * (p.max - p.min)))
                    .collect()
            })
            .collect(),
        made_by,
        best,
        front: pareto::front(&values).into_iter().map(|i| ran[i]).collect(),
        models,
    })
}

/// `study.propose`.
pub struct Propose;

impl Tool for Propose {
    const ID: &'static str = "study.propose";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Propose the next designs of an optimisation study from the evaluated ones, by Sobol sampling, a genetic search (NSGA-II) or Bayesian optimisation, for one objective or the trade-off between several; the caller runs them and asks again.";
    const CATEGORY: Category = Category::Study;
    const ACTION: Action = Action::Read;
    type Input = ProposeInput;
    type Output = ProposeOutput;

    fn call(a: ProposeInput, _ctx: &mut Ctx<'_>) -> Result<ProposeOutput> {
        propose(&a)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(strategy: Strategy, objectives: &[&str]) -> ProposeInput {
        ProposeInput {
            strategy,
            parameters: [("angle", -20.0, 20.0), ("shift", -0.05, 0.05)]
                .map(|(n, min, max)| DesignParameter {
                    name: n.into(),
                    min,
                    max,
                })
                .to_vec(),
            objectives: objectives.iter().map(|s| (*s).into()).collect(),
            evaluated: Vec::new(),
            count: Some(4),
            initial: None,
            population: None,
            seed: None,
        }
    }

    /// Two bowls with their bottoms at different angles; designs with a
    /// large shift fail.
    fn evaluate(d: &BTreeMap<String, f64>) -> Evaluated {
        let (a, s) = (d["angle"] / 20.0, d["shift"] / 0.05);
        let bowl = |c: f64| (a - c).powi(2) + 0.5 * (s - 0.1).powi(2);
        Evaluated {
            parameters: d.clone(),
            objectives: (s < 0.8)
                .then(|| BTreeMap::from([("even".into(), bowl(0.4)), ("loss".into(), bowl(-0.4))])),
        }
    }

    fn study(
        strategy: Strategy,
        objectives: &[&str],
        rounds: usize,
    ) -> (ProposeInput, ProposeOutput) {
        let mut a = input(strategy, objectives);
        for _ in 0..rounds {
            let o = propose(&a).unwrap();
            assert_eq!(o.designs.len(), 4);
            a.evaluated.extend(o.designs.iter().map(evaluate));
        }
        let o = propose(&a).unwrap();
        (a, o)
    }

    fn least(a: &ProposeInput, o: &ProposeOutput, name: &str) -> f64 {
        a.evaluated[o.best[name]].objectives.as_ref().unwrap()[name]
    }

    #[test]
    fn both_searches_beat_the_sampling() {
        let found: Vec<f64> = [Strategy::Sampling, Strategy::Genetic, Strategy::Bayesian]
            .into_iter()
            .map(|s| {
                let (a, o) = study(s, &["even"], 8);
                assert_eq!(o.made_by, s);
                least(&a, &o, "even")
            })
            .collect();
        assert!(found[1] < found[0] && found[2] < 1e-3, "{found:?}");
    }

    #[test]
    fn a_table_gives_the_same_proposals_again() {
        for s in [Strategy::Sampling, Strategy::Genetic, Strategy::Bayesian] {
            let (a, o) = study(s, &["even", "loss"], 4);
            assert_eq!(propose(&a).unwrap().designs, o.designs);
            assert!(o.front.len() > 1);
        }
        // the first designs are the same for every strategy
        let first = |s| propose(&input(s, &["even"])).unwrap();
        assert_eq!(
            first(Strategy::Genetic).designs,
            first(Strategy::Bayesian).designs
        );
        assert_eq!(first(Strategy::Genetic).made_by, Strategy::Sampling);
    }

    #[test]
    fn the_model_reports_what_matters() {
        let (_, o) = study(Strategy::Bayesian, &["even"], 6);
        assert_eq!(o.models.len(), 1);
        assert!(o.models[0].cross_error < 0.2, "{:?}", o.models);
    }

    #[test]
    fn wrong_inputs_are_refused() {
        let refused = |a: &ProposeInput, what: &str| {
            let e = format!("{:#}", propose(a).unwrap_err());
            assert!(e.contains(what), "{e}");
        };
        let mut a = input(Strategy::Genetic, &[]);
        refused(&a, "no objective");
        a.objectives = vec!["even".into(), "even".into()];
        refused(&a, "twice");
        a.objectives.pop();
        a.evaluated = vec![Evaluated {
            parameters: BTreeMap::from([("angle".into(), 0.0), ("shift".into(), 0.0)]),
            objectives: Some(BTreeMap::new()),
        }];
        refused(&a, "no finite value");
        a.evaluated[0].parameters.insert("angle".into(), 21.0);
        refused(&a, "outside");
        a.parameters[0].max = -30.0;
        refused(&a, "above `min`");
    }
}
