//! Model-correction fields (D104): β on the production of k and added
//! sources, from expressions or set through a flow session.

use foehncraft_flow::case::FlowCase;
use foehncraft_flow::diag;
use foehncraft_flow::session::Session;
use std::collections::BTreeMap;
use std::path::Path;

/// A turbulent lid-driven cavity (k-ω SST) on 16 x 16 cells; `extra`
/// adds tables.
fn cavity(extra: &str) -> FlowCase {
    let text = format!(
        r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.05]
cells = [16, 16, 1]
[fluid]
viscosity = 1e-4
[turbulence]
model = "k-omega-sst"
[initial]
turbulence_intensity = 0.05
viscosity_ratio = 10.0
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [1.0, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[output]
vtkhdf = false
wall_csv = false
{extra}
"#
    );
    FlowCase::from_toml(&text, Path::new(".")).unwrap()
}

fn fields_after(
    case: &FlowCase,
    n: usize,
    set: Option<BTreeMap<String, Vec<f64>>>,
) -> BTreeMap<String, Vec<f64>> {
    let mut s = Session::open(case, &mut |_| {}).unwrap();
    if let Some(f) = set {
        s.set(&f).unwrap();
    }
    s.advance(n, None).unwrap();
    s.get(&["velocity_x".into(), "k".into(), "omega".into()])
        .unwrap()
}

fn same_bits(a: &BTreeMap<String, Vec<f64>>, b: &BTreeMap<String, Vec<f64>>) -> bool {
    a.iter()
        .all(|(n, v)| v.iter().zip(&b[n]).all(|(x, y)| x.to_bits() == y.to_bits()))
}

#[test]
fn unit_beta_changes_no_bit() {
    let base = fields_after(&cavity(""), 15, None);
    let one = fields_after(&cavity("[corrections]\nproduction = 1.0"), 15, None);
    assert!(same_bits(&base, &one));
}

#[test]
fn no_production_lowers_k() {
    let base = fields_after(&cavity(""), 30, None);
    let zero = fields_after(&cavity("[corrections]\nproduction = 0.0"), 30, None);
    let sum = |v: &Vec<f64>| v.iter().sum::<f64>();
    assert!(
        sum(&zero["k"]) < 0.9 * sum(&base["k"]),
        "{} vs {}",
        sum(&zero["k"]),
        sum(&base["k"])
    );
}

#[test]
fn an_expression_and_the_same_array_give_the_same_bits() {
    let expr = "0.5 + x*y";
    let a = fields_after(
        &cavity(&format!(
            "[corrections]\nproduction = \"{expr}\"\nk = \"1e-4*x\""
        )),
        15,
        None,
    );
    // the same fields set as arrays through a session
    let case = cavity("");
    let s = Session::open(&case, &mut |_| {}).unwrap();
    let mut s = s;
    let xy = s.get(&["x".into(), "y".into()]).unwrap();
    let beta: Vec<f64> = xy["x"]
        .iter()
        .zip(&xy["y"])
        .map(|(x, y)| 0.5 + x * y)
        .collect();
    let sk: Vec<f64> = xy["x"].iter().map(|x| 1e-4 * x).collect();
    let mut set = BTreeMap::new();
    set.insert("beta".to_string(), beta.clone());
    set.insert("source_k".to_string(), sk);
    let b = fields_after(&case, 15, Some(set));
    assert!(same_bits(&a, &b));
    // and the session reads β back
    let mut t = Session::open(
        &cavity(&format!("[corrections]\nproduction = \"{expr}\"")),
        &mut |_| {},
    )
    .unwrap();
    assert_eq!(t.get(&["beta".into()]).unwrap()["beta"], beta);
}

#[test]
fn a_momentum_correction_is_a_body_force() {
    let a = fields_after(
        &cavity("[corrections]\nmomentum = [\"0.1*y\", 0.0, 0.0]"),
        10,
        None,
    );
    let b = fields_after(
        &cavity("[flow]\nbody_force = [\"0.1*y\", 0.0, 0.0]"),
        10,
        None,
    );
    assert!(same_bits(&a, &b));
}

#[test]
fn corrections_are_checked() {
    let code = |extra: &str| {
        let mut c = cavity(extra);
        c.turbulence = Default::default();
        let e = Session::open(&c, &mut |_| {}).err().expect("refused");
        diag::of_error(&e).code.to_string()
    };
    assert_eq!(code("[corrections]\nproduction = 0.5"), "COR001");
    let e = Session::open(&cavity("[corrections]\nproduction = -1.0"), &mut |_| {})
        .err()
        .expect("refused");
    assert_eq!(diag::of_error(&e).code, "COR001");
    let e = Session::open(&cavity("[corrections]\nepsilon = 1.0"), &mut |_| {})
        .err()
        .expect("refused");
    assert_eq!(diag::of_error(&e).code, "COR001");
}
