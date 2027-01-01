//! The steps of the particle solver (step 40, stage S2) as GPU entries: the
//! bodies of `foehncraft_kernels::sph_step`, one GPU thread per index. The
//! driver is `crates/foehncraft-sph/src/device/mod.rs`, the host sides
//! `crates/foehncraft-cuda/src/sph.rs` and `crates/foehncraft-hip/src/sph.rs`.
//! No atomics: each thread writes the outputs of its own index.

use crate::tid;
use foehncraft_kernels::entry::Entry;
use foehncraft_kernels::sph_step as s;

macro_rules! entries {
    ($($name:ident => $op:ty),* $(,)?) => {$(
        #[unsafe(no_mangle)]
        pub unsafe extern "gpu-kernel" fn $name(n: u64, a: <$op as Entry>::Args) {
            let i = tid();
            if (i as u64) < n {
                // SAFETY: i < n; the driver sizes every array of `a` for n
                // and keeps outputs distinct from inputs (module docs of
                // `foehncraft_kernels::sph_step`).
                unsafe { <$op as Entry>::run(i, &a) }
            }
        }
    )*};
}

entries! {
    sph_cells => s::Cells,
    sph_count => s::Count,
    sph_order => s::Order,
    sph_block_sum => s::BlockSum,
    sph_block_max => s::BlockMax,
    sph_starts => s::Starts,
    sph_sort_walls => s::SortWalls,
    sph_extremes => s::Extremes,
    sph_totals => s::Totals,
    sph_load_sum => s::LoadSum,
    sph_bin_sum => s::BinSum,
    sph_column_sum => s::ColumnSum,
    sph_lead => s::Lead,
    sph_sort_f32 => s::Sort<f32>,
    sph_place_walls_f32 => s::PlaceWalls<f32>,
    sph_reaches_f32 => s::Reaches<f32>,
    sph_list_f32 => s::List<f32>,
    sph_half_f32 => s::Half<f32>,
    sph_strain_f32 => s::Strain<f32>,
    sph_film_f32 => s::Film<f32>,
    sph_curve_f32 => s::Curve<f32>,
    sph_force_f32 => s::Force<f32>,
    sph_force_torque_f32 => s::ForceTorque<f32>,
    sph_kick_f32 => s::Kick<f32>,
    sph_continuity_f32 => s::Continuity<f32>,
    sph_loads_f32 => s::Loads<f32>,
    sph_load_parts_f32 => s::LoadParts<f32>,
    sph_sort_f64 => s::Sort<f64>,
    sph_place_walls_f64 => s::PlaceWalls<f64>,
    sph_reaches_f64 => s::Reaches<f64>,
    sph_list_f64 => s::List<f64>,
    sph_half_f64 => s::Half<f64>,
    sph_strain_f64 => s::Strain<f64>,
    sph_film_f64 => s::Film<f64>,
    sph_curve_f64 => s::Curve<f64>,
    sph_force_f64 => s::Force<f64>,
    sph_force_torque_f64 => s::ForceTorque<f64>,
    sph_kick_f64 => s::Kick<f64>,
    sph_continuity_f64 => s::Continuity<f64>,
    sph_loads_f64 => s::Loads<f64>,
    sph_load_parts_f64 => s::LoadParts<f64>,
}
