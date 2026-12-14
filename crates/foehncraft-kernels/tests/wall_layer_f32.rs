//! The thermal wall layer of D173 in single precision: the f32 body that the
//! device can run agrees with the f64 body to single precision. The test
//! lives here, outside the kernel sources, because the kernel check
//! (`tools/check/kernels.py`, R10) keeps f32 out of `src/`.

use foehncraft_kernels::turb::thermal;
use foehncraft_kernels::turb::wall_layer::{Layer, VARIABLE, profile};

#[test]
fn the_device_precision_follows() {
    let l = Layer::new(VARIABLE, thermal::PRT_KC_HP, 0.85);
    let a: f64 = profile(&l, 300.0, 7.0, 1.0).1;
    let b: f32 = profile(&l, 300.0f32, 7.0f32, 1.0f32).1;
    assert!((b as f64 / a - 1.0).abs() < 1e-4, "{a} {b}");
}
