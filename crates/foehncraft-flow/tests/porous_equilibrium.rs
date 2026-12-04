//! A porous region with one temperature (local thermal equilibrium, the
//! wick of a heat pipe): `[regions.<name>.porous] effective_conductivity`.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use foehncraft_flow::porous::{EffectiveK, KModel};
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn text() -> String {
    std::fs::read_to_string(cases().join("porous_equilibrium_wick_wall.toml"))
        .unwrap()
        .replace("\r\n", "\n")
}

fn heat(text: &str, name: &str) -> f64 {
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let dir = std::env::temp_dir().join(format!("foehncraft_poreq_{name}_{}", std::process::id()));
    let r = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let t = r.solves[0]
        .scalars
        .iter()
        .find(|x| x.name == "temperature")
        .unwrap();
    t.boundaries
        .iter()
        .find(|b| b.boundary == "ymin")
        .unwrap()
        .heat_flow
        .unwrap()
        .abs()
}

/// The models at their limits and against hand values.
#[test]
fn effective_conductivity_models() {
    let m = |model| EffectiveK::Model { model, shape: None };
    let (eps, kf, ks) = (0.6, 0.6, 400.0);
    let par = m(KModel::Parallel).value(eps, kf, ks);
    let ser = m(KModel::Series).value(eps, kf, ks);
    assert!((par - 160.36).abs() < 1e-9);
    assert!((ser - 1.0 / (0.6 / 0.6 + 0.4 / 400.0)).abs() < 1e-12);
    for model in [KModel::Maxwell, KModel::Sintered, KModel::HalpinTsai] {
        let k = m(model).value(eps, kf, ks);
        assert!(k > ser && k < par, "{model:?}: {k}");
        // one material: its own conductivity
        assert!((m(model).value(eps, 2.0, 2.0) - 2.0).abs() < 1e-12);
    }
    assert!((m(KModel::Sintered).value(eps, kf, ks) - 123.5564).abs() < 1e-3);
    assert_eq!(EffectiveK::Value(15.8).value(eps, kf, ks), 15.8);
}

/// The heat through a copper plate and a wick in series is exact: the wick
/// conducts with k_eff to the solid wall it touches.
#[test]
fn wick_on_a_wall_conducts_in_series() {
    let k_eff = EffectiveK::Model {
        model: KModel::Sintered,
        shape: None,
    }
    .value(0.6, 0.6, 400.0);
    let area = 0.004 * 0.0005;
    let exact = |k: f64| 30.0 / (0.0004 / 400.0 + 0.0006 / k) * area;
    let q = heat(&text(), "model");
    assert!(
        (q / exact(k_eff) - 1.0).abs() < 1e-9,
        "{q} vs {}",
        exact(k_eff)
    );
    // a given number
    let t = text().replace(
        "effective_conductivity = { model = \"sintered\" }",
        "effective_conductivity = 15.8",
    );
    let q = heat(&t, "number");
    assert!(
        (q / exact(15.8) - 1.0).abs() < 1e-9,
        "{q} vs {}",
        exact(15.8)
    );
}

/// POR001: the keys of a matrix with its own temperature do not go with
/// one temperature.
#[test]
fn equilibrium_with_two_temperature_keys_is_refused() {
    let t = text().replace(
        "effective_conductivity = { model = \"sintered\" }",
        "effective_conductivity = 15.8\nheat_transfer_coefficient = 10.0",
    );
    let e = FlowCase::from_toml(&t, &cases())
        .and_then(|c| c.validate().map(|_| c))
        .err()
        .map(|e| diag::of_error(&e).code.to_string());
    assert_eq!(e.as_deref(), Some("POR001"));
}
