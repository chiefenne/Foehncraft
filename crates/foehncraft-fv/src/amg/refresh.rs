//! The value refresh of a multigrid hierarchy (stage A of the GPU
//! multigrid setup plan, D498; `[solver] multigrid_refresh = "values"`).
//!
//! A full setup decides the structure of a hierarchy from the values of
//! the matrix: the strong connections, the aggregates (smoothed
//! aggregation) or the C/F splitting (reduction multigrid), and from them
//! the patterns of the prolongator, the restriction and the coarse
//! operators. When the matrix keeps its pattern and its values change
//! moderately, as from one outer iteration or time step to the next, a
//! refresh keeps that structure and recomputes only the values: the
//! filtered matrix and the prolongator, the restriction, the Galerkin
//! products on their known patterns, the λ_max estimates (warm-started from
//! the vectors of the full setup) and the coarsest inverse. The aggregation, the
//! splitting and every symbolic product are skipped.
//!
//! A [`Plan`] holds what a refresh needs. A setup refreshes when the plan
//! was made with the same settings for a matrix of the same pattern, and
//! falls back to a full setup (which makes a new plan) when the pattern
//! changed (a moving or imprinted mesh), when the strong connections of a
//! level drifted by more than 5 % of their number from the last full setup,
//! or when a refreshed level fails a check of the full setup. Refreshes
//! are deterministic and give the same bits for any number of threads and
//! on any backend (the host computes them, D31). A refresh of an unchanged
//! matrix gives bitwise the hierarchy of the full setup for the reduction
//! multigrid and for plain aggregation, except for the λ_max estimates
//! (warm-started power iterations, a little closer to λ_max); in smoothed
//! aggregation λ_max(D_F⁻¹A_F) also scales the prolongator, so its values
//! differ by as much. Compared with a full setup of the new matrix the
//! preconditioner differs, so the iterates differ within the solver
//! tolerance.

use super::AmgSettings;
use super::csr::Csr;
use super::device::{self, DevicePlan, Flat, MgDevice, Settings};
use super::reduction::{self, ReductionSettings};
use super::setup::{self, Hierarchy};
use crate::backend::cpu::HostDevice;
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

/// Numbers the plans of a process (a device keeps the arrays of the plan
/// it holds by this number).
static PLANS: AtomicU64 = AtomicU64::new(1);

/// What a refresh keeps of the last full setup of a multigrid slot.
///
/// A refresh depends only on the plan and the new matrix, never on the
/// refreshes before it; a setup of the very matrix of the full setup is
/// that full setup again. So the matrix of the full setup and its settings
/// ([`Plan::seed`]) rebuild the plan exactly ([`Plan::from_seed`]), and a
/// restarted run continues bit for bit.
#[derive(Debug, Clone)]
pub struct Plan {
    kind: Kind,
    /// The number of the full setup this plan was made from.
    id: u64,
    /// The matrix of the full setup.
    fine: Csr,
    /// Full setups made into this plan's slot.
    pub full: usize,
    /// Refreshes since the last full setup.
    pub refreshes: usize,
    /// The arrays of the refresh on the host, made at the first refresh
    /// and kept (every refresh writes them anew before it reads them).
    host: HostArrays,
}

/// The device plan of the host refresh on its own device. A clone of a
/// plan starts without one (its arrays live at the addresses of the
/// original).
#[derive(Default)]
struct HostArrays(Option<Box<(HostDevice, DevicePlan)>>);

impl Clone for HostArrays {
    fn clone(&self) -> Self {
        Self(None)
    }
}

impl std::fmt::Debug for HostArrays {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(if self.0.is_some() {
            "HostArrays(made)"
        } else {
            "HostArrays(none)"
        })
    }
}

#[derive(Debug, Clone)]
enum Kind {
    Aggregation(AmgSettings, Flat),
    Reduction(ReductionSettings, Flat),
}

/// What rebuilds a [`Plan`]: the settings and the matrix of its full
/// setup (for the restart file).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Seed {
    /// Smoothed or plain aggregation.
    Aggregation(AmgSettings),
    /// Reduction multigrid.
    Reduction(ReductionSettings),
}

/// The seed of the plan of one multigrid slot of a device (restart files
/// and snapshots of a run).
#[derive(Debug, Clone)]
pub struct SlotSeed {
    /// The slot.
    pub slot: usize,
    /// The settings of the full setup.
    pub seed: Seed,
    /// The matrix of the full setup.
    pub matrix: Csr,
}

impl Plan {
    /// The settings and the matrix of the full setup.
    pub fn seed(&self) -> (Seed, &Csr) {
        let seed = match &self.kind {
            Kind::Aggregation(s, _) => Seed::Aggregation(s.clone()),
            Kind::Reduction(s, _) => Seed::Reduction(s.clone()),
        };
        (seed, &self.fine)
    }

    /// The plan of the full setup of `a` with `seed`'s settings (the
    /// hierarchy itself is dropped).
    pub fn from_seed(seed: &Seed, a: Csr) -> Result<Plan> {
        let mut plan = None;
        match seed {
            Seed::Aggregation(s) => aggregation(a, s, &mut plan)?,
            Seed::Reduction(s) => reduction(a, s, &mut plan)?,
        };
        plan.ok_or_else(|| anyhow::anyhow!("no multigrid plan"))
    }
}

/// The plan fits `a` for a refresh: same pattern, other values.
fn refreshes(p: &Plan, a: &Csr) -> bool {
    p.fine.same_pattern(a)
        && !p
            .fine
            .val
            .iter()
            .zip(&a.val)
            .all(|(x, y)| x.to_bits() == y.to_bits())
}

/// The smoothed-aggregation hierarchy of `a` (symmetric): a refresh of
/// `plan` when it fits, otherwise a full setup that replaces it. Returns
/// the hierarchy and whether it was refreshed.
pub fn aggregation(a: Csr, s: &AmgSettings, plan: &mut Option<Plan>) -> Result<(Hierarchy, bool)> {
    setup::small_on_one_thread(a.n_rows, move || {
        let mut a = a;
        if let Some(p) = plan.as_mut()
            && refreshes(p, &a)
            && let Kind::Aggregation(ps, flat) = &p.kind
            && ps == s
        {
            match host_refresh(a, flat, &mut p.host, Settings::Aggregation(s), s.precision)? {
                Ok(h) => {
                    p.refreshes += 1;
                    return Ok((h, true));
                }
                Err(back) => a = back,
            }
        }
        let full = plan.as_ref().map_or(0, |p| p.full);
        let fine = a.clone();
        let mut levels = Vec::new();
        let h = setup::build_on(a, s, Some(&mut levels))?;
        let flat = Flat::aggregation(&fine, levels, &h, s)?;
        *plan = Some(Plan {
            kind: Kind::Aggregation(s.clone(), flat),
            id: PLANS.fetch_add(1, Ordering::Relaxed),
            fine,
            full: full + 1,
            refreshes: 0,
            host: HostArrays::default(),
        });
        Ok((h, false))
    })
}

/// The reduction hierarchy of `a` (D179): a refresh of `plan` when it
/// fits, otherwise a full setup that replaces it. Returns the hierarchy and
/// whether it was refreshed.
pub fn reduction(
    a: Csr,
    s: &ReductionSettings,
    plan: &mut Option<Plan>,
) -> Result<(Hierarchy, bool)> {
    let mut a = a;
    if let Some(p) = plan.as_mut()
        && refreshes(p, &a)
        && let Kind::Reduction(ps, flat) = &p.kind
        && ps == s
    {
        match host_refresh(a, flat, &mut p.host, Settings::Reduction(s), s.precision)? {
            Ok(h) => {
                p.refreshes += 1;
                return Ok((h, true));
            }
            Err(back) => a = back,
        }
    }
    let full = plan.as_ref().map_or(0, |p| p.full);
    let fine = a.clone();
    let mut levels = Vec::new();
    let h = reduction::build_on(a, s, Some(&mut levels))?;
    let flat = Flat::reduction(&fine, levels, &h, s)?;
    *plan = Some(Plan {
        kind: Kind::Reduction(s.clone(), flat),
        id: PLANS.fetch_add(1, Ordering::Relaxed),
        fine,
        full: full + 1,
        refreshes: 0,
        host: HostArrays::default(),
    });
    Ok((h, false))
}

/// The refresh of `flat` for the matrix `a` on the host, by the entries
/// that a GPU runs too (D498 stage B); `Err(a)` when a full setup is
/// needed instead.
fn host_refresh(
    a: Csr,
    flat: &Flat,
    host: &mut HostArrays,
    s: Settings,
    precision: super::Precision,
) -> Result<std::result::Result<Hierarchy, Csr>> {
    let t0 = Instant::now();
    if host.0.is_none() {
        let mut dev = HostDevice::default();
        let dp = DevicePlan::new(&mut dev, flat, None)?;
        host.0 = Some(Box::new((dev, dp)));
    }
    let (dev, dp) = &mut **host.0.as_mut().expect("made above");
    dev.mg_write(dp.fine(), &a.val)?;
    match device::refresh(dev, dp, s)? {
        None => Ok(Err(a)),
        Some(out) => Ok(Ok(device::hierarchy(dev, flat, out, precision, t0)?)),
    }
}

impl Plan {
    /// The number of the full setup of this plan: a device that holds the
    /// arrays of a plan ([`Plan::upload`]) keeps them while it is the same.
    pub fn id(&self) -> u64 {
        self.id
    }

    fn flat(&self) -> (&Flat, Settings<'_>, super::Precision) {
        match &self.kind {
            Kind::Aggregation(s, f) => (f, Settings::Aggregation(s), s.precision),
            Kind::Reduction(s, f) => (f, Settings::Reduction(s), s.precision),
        }
    }

    /// The arrays of a refresh of this plan on `dev` from the assembled
    /// matrix with the slots `slots` (D498 stage B); an error when the plan
    /// does not fit that matrix.
    pub fn upload<D: MgDevice>(
        &self,
        dev: &mut D,
        slots: &device::FineSlots,
    ) -> Result<DevicePlan> {
        DevicePlan::new(dev, self.flat().0, Some((slots, &self.fine.val)))
    }

    /// Whether the plan fits the fine matrix of `slots` and was made with
    /// these settings (smoothed aggregation).
    pub fn fits_aggregation(&self, slots: &device::FineSlots, s: &AmgSettings) -> bool {
        matches!(&self.kind, Kind::Aggregation(ps, f) if ps == s && f.fits(slots.ptr(), slots.col()))
    }

    /// As [`Plan::fits_aggregation`] for the reduction multigrid.
    pub fn fits_reduction(&self, slots: &device::FineSlots, s: &ReductionSettings) -> bool {
        matches!(&self.kind, Kind::Reduction(ps, f) if ps == s && f.fits(slots.ptr(), slots.col()))
    }

    /// The refresh on `dev` of the assembled matrix `src` (its sliced-ELL
    /// slots) with the arrays `dp` of this plan: the refreshed values stay
    /// on the device. `None` when a full setup is due (the matrix is that of
    /// the full setup, or the refresh is ruled out; the host then decides
    /// the same, with the same entries).
    pub fn refresh_on_device<D: MgDevice>(
        &mut self,
        dev: &mut D,
        dp: &DevicePlan,
        src: foehncraft_kernels::entry::Raw<f64>,
    ) -> Result<Option<device::DeviceRefresh>> {
        if !device::load_fine(dev, dp, src)? || device::same_as_full(dev, dp)? != Some(false) {
            return Ok(None);
        }
        let out = device::refresh(dev, dp, self.flat().1)?;
        if out.is_some() {
            self.refreshes += 1;
        }
        Ok(out)
    }

    /// The refreshed hierarchy of `out` on the host (tests, and backends
    /// that store the hierarchy themselves).
    pub fn download<D: MgDevice>(
        &self,
        dev: &mut D,
        out: device::DeviceRefresh,
    ) -> Result<Hierarchy> {
        let (flat, _, precision) = self.flat();
        device::hierarchy(dev, flat, out, precision, Instant::now())
    }

    /// The sliced-ELL slot maps of A, P and R of every level.
    pub fn sell_maps(&self) -> Vec<[Vec<u32>; 3]> {
        self.flat().0.sell_maps()
    }

    /// Bytes of the index arrays of the plan.
    pub fn bytes(&self) -> usize {
        self.flat().0.bytes()
    }
}

#[cfg(test)]
mod tests {
    use super::super::reduction::tests::{reduction as residual, rotation};
    use super::super::setup::tests::{lap2d, same_bits, varying3d};
    use super::super::{Aggregation, AmgSettings};
    use super::*;

    fn bits(v: &[f64]) -> Vec<u64> {
        v.iter().map(|x| x.to_bits()).collect()
    }

    /// Bitwise equal hierarchies; `lambda`: also the λ_max estimates and
    /// the smoother steps.
    fn same_hierarchy(g: &Hierarchy, w: &Hierarchy, lambda: bool, what: &str) {
        assert_eq!(g.levels.len(), w.levels.len(), "{what}: levels");
        for (l, (x, y)) in g.levels.iter().zip(&w.levels).enumerate() {
            same_bits(&x.a, &y.a, &format!("{what} level {l} A"));
            same_bits(&x.p, &y.p, &format!("{what} level {l} P"));
            same_bits(&x.r, &y.r, &format!("{what} level {l} R"));
            assert_eq!(bits(&x.dinv), bits(&y.dinv), "{what} level {l} D⁻¹");
            if lambda {
                assert_eq!(
                    x.lambda_max.to_bits(),
                    y.lambda_max.to_bits(),
                    "{what} level {l} λ"
                );
                assert_eq!(x.steps, y.steps, "{what} level {l} steps");
            }
        }
        assert_eq!(g.coarse_n, w.coarse_n, "{what}: coarsest size");
        if lambda {
            assert_eq!(bits(&g.coarse_inv), bits(&w.coarse_inv), "{what}: inverse");
        }
    }

    /// Same patterns at every level (the structure a refresh keeps).
    fn same_structure(g: &Hierarchy, w: &Hierarchy, what: &str) {
        assert_eq!(g.levels.len(), w.levels.len(), "{what}: levels");
        for (l, (x, y)) in g.levels.iter().zip(&w.levels).enumerate() {
            assert!(x.a.same_pattern(&y.a), "{what} level {l}: A pattern");
            assert!(x.p.same_pattern(&y.p), "{what} level {l}: P pattern");
            assert!(x.r.same_pattern(&y.r), "{what} level {l}: R pattern");
        }
        assert_eq!(g.coarse_n, w.coarse_n, "{what}: coarsest size");
    }

    /// Iterations of conjugate gradients preconditioned by one V-cycle of
    /// `h` to reduce the residual of A x = b by 1e-8.
    fn pcg(a: &Csr, h: &Hierarchy) -> usize {
        let n = a.n_rows;
        let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
        let b: Vec<f64> = (0..n).map(|i| 1.0 + ((i * 7919) % 13) as f64).collect();
        let mut x = vec![0.0; n];
        let mut r = b.clone();
        let mut z = reduction::host_cycle(h, &r);
        let mut p = z.clone();
        let mut rz = dot(&r, &z);
        let stop = 1e-8 * dot(&b, &b).sqrt();
        for it in 1..=200 {
            let ap = a.spmv(&p);
            let alpha = rz / dot(&p, &ap);
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            if dot(&r, &r).sqrt() < stop {
                return it;
            }
            z = reduction::host_cycle(h, &r);
            let rz_new = dot(&r, &z);
            for i in 0..n {
                p[i] = z[i] + rz_new / rz * p[i];
            }
            rz = rz_new;
        }
        usize::MAX
    }

    /// S A S with s_i = 1 + 0.05 sin(i): new values everywhere, the same
    /// strong connections of the fine level (|a_ij| ≥ θ√(a_ii a_jj) does
    /// not change under a symmetric diagonal scaling).
    fn scaled(a: &Csr) -> Csr {
        let s: Vec<f64> = (0..a.n_rows)
            .map(|i| 1.0 + 0.05 * (i as f64).sin())
            .collect();
        let mut b = a.clone();
        for i in 0..b.n_rows {
            for k in b.row_ptr[i]..b.row_ptr[i + 1] {
                b.val[k] *= s[i] * s[b.col[k] as usize];
            }
        }
        b
    }

    fn smoothed() -> AmgSettings {
        AmgSettings::default()
    }

    fn plain() -> AmgSettings {
        AmgSettings {
            aggregation: Aggregation::Plain,
            ..AmgSettings::default()
        }
    }

    /// The matrix times 1 + 1e-9: other values, the same strong
    /// connections.
    fn nudged(a: &Csr) -> Csr {
        let mut b = a.clone();
        b.val.iter_mut().for_each(|v| *v *= 1.0 + 1e-9);
        b
    }

    /// A setup of the very matrix of the full setup is that full setup,
    /// bit for bit; a matrix with other values refreshes and keeps the
    /// structure (bitwise P and R for plain aggregation and the reduction
    /// multigrid), with λ_max close to that of the full setup and as many
    /// CG iterations.
    #[test]
    fn same_matrix_is_the_full_setup_other_values_refresh() {
        for (name, a, s) in [
            ("lap2d plain", lap2d(70), plain()),
            ("varying3d plain", varying3d(22), plain()),
            ("lap2d smoothed", lap2d(70), smoothed()),
            ("varying3d smoothed", varying3d(26), smoothed()),
        ] {
            let full = setup::build_on(a.clone(), &s, None).unwrap();
            let mut plan = None;
            let (first, refreshed) = aggregation(a.clone(), &s, &mut plan).unwrap();
            assert!(!refreshed, "{name}: first setup");
            same_hierarchy(&first, &full, true, &format!("{name} first"));
            let (again, refreshed) = aggregation(a.clone(), &s, &mut plan).unwrap();
            assert!(!refreshed, "{name}: the same matrix is a full setup");
            same_hierarchy(&again, &full, true, &format!("{name} again"));
            let b = nudged(&a);
            let full_b = setup::build_on(b.clone(), &s, None).unwrap();
            let (h, refreshed) = aggregation(b.clone(), &s, &mut plan).unwrap();
            assert!(refreshed, "{name}: other values refresh");
            let p = plan.as_ref().unwrap();
            assert_eq!((p.full, p.refreshes), (2, 1), "{name}: counts");
            same_structure(&h, &full_b, name);
            if s.aggregation == Aggregation::Plain {
                for (l, (x, y)) in h.levels.iter().zip(&full_b.levels).enumerate() {
                    same_bits(&x.p, &y.p, &format!("{name} level {l} P"));
                }
            }
            for (l, (x, y)) in h.levels.iter().zip(&full_b.levels).enumerate() {
                // warm-started power iterations continue towards λ_max
                let rel = x.lambda_max / y.lambda_max - 1.0;
                assert!(
                    (-1e-6..0.05).contains(&rel),
                    "{name} level {l}: λ {} vs {}",
                    x.lambda_max,
                    y.lambda_max
                );
            }
            let (fr, fa) = (pcg(&b, &full_b), pcg(&b, &h));
            assert!(fa <= fr + 1, "{name}: {fa} vs {fr} iterations");
        }
        let a = rotation(48, 20.0, 0.5);
        let s = ReductionSettings::default();
        let full = reduction::build_on(a.clone(), &s, None).unwrap();
        let mut plan = None;
        let (first, refreshed) = reduction(a.clone(), &s, &mut plan).unwrap();
        assert!(!refreshed);
        same_hierarchy(&first, &full, true, "reduction first");
        let (again, refreshed) = reduction(a.clone(), &s, &mut plan).unwrap();
        assert!(!refreshed, "reduction: the same matrix is a full setup");
        same_hierarchy(&again, &full, true, "reduction again");
        let (h, refreshed) = reduction(nudged(&a), &s, &mut plan).unwrap();
        assert!(refreshed, "reduction: other values refresh");
        same_structure(&h, &full, "reduction");
    }

    /// A refresh depends only on the full setup and the new matrix: after
    /// other refreshes, and from a plan rebuilt from its seed (a restart),
    /// it gives the same bits.
    #[test]
    fn refresh_has_no_history_and_its_seed_rebuilds_it() {
        let check = |name: &str, a: Csr, rd: Option<ReductionSettings>| {
            let setup = |m: Csr, plan: &mut Option<Plan>| match &rd {
                Some(s) => reduction(m, s, plan).unwrap(),
                None => aggregation(m, &smoothed(), plan).unwrap(),
            };
            let b = scaled(&a);
            let mut plan = None;
            setup(a.clone(), &mut plan);
            let (direct, refreshed) = setup(b.clone(), &mut plan);
            assert!(refreshed, "{name}");
            setup(nudged(&a), &mut plan);
            let (later, _) = setup(b.clone(), &mut plan);
            same_hierarchy(
                &later,
                &direct,
                true,
                &format!("{name} after another refresh"),
            );
            let (seed, fine) = plan.as_ref().unwrap().seed();
            let mut rebuilt = Some(Plan::from_seed(&seed, fine.clone()).unwrap());
            let (restarted, refreshed) = setup(b, &mut rebuilt);
            assert!(refreshed, "{name}: rebuilt plan refreshes");
            same_hierarchy(&restarted, &direct, true, &format!("{name} from the seed"));
        };
        check("varying3d smoothed", varying3d(22), None);
        check(
            "reduction",
            rotation(40, 20.0, 0.5),
            Some(ReductionSettings::default()),
        );
    }

    /// New values on the same structure: the refresh keeps the structure
    /// and its cycle converges about as fast as that of a full setup of
    /// the new matrix; it gives the same bits on 1 and 3 threads.
    #[test]
    fn refresh_of_new_values_converges_like_a_full_setup() {
        let pools: Vec<_> = [1, 3]
            .into_iter()
            .map(|n| {
                rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .build()
                    .unwrap()
            })
            .collect();
        for (name, a, s) in [
            ("varying3d plain", varying3d(22), plain()),
            ("varying3d smoothed", varying3d(26), smoothed()),
            ("lap2d smoothed", lap2d(70), smoothed()),
        ] {
            let mut plan = None;
            aggregation(a.clone(), &s, &mut plan).unwrap();
            let b = scaled(&a);
            let got: Vec<_> = pools
                .iter()
                .map(|pool| {
                    let mut p = plan.clone();
                    let (h, refreshed) =
                        pool.install(|| aggregation(b.clone(), &s, &mut p)).unwrap();
                    assert!(refreshed, "{name}: refresh");
                    h
                })
                .collect();
            same_hierarchy(&got[0], &got[1], true, &format!("{name} 1 vs 3 threads"));
            let full = setup::build_on(b.clone(), &s, None).unwrap();
            let (fr, fa) = (pcg(&b, &full), pcg(&b, &got[0]));
            println!("{name}: {fa} iterations (full setup {fr})");
            assert!(fa <= fr + fr / 10 + 1, "{name}: {fa} vs {fr} iterations");
        }
        // reduction: a larger pseudo-time term (the diagonal does not enter
        // the strong connections)
        let s = ReductionSettings::default();
        let mut plan = None;
        reduction(rotation(48, 20.0, 0.5), &s, &mut plan).unwrap();
        let b = rotation(48, 20.0, 0.6);
        let got: Vec<_> = pools
            .iter()
            .map(|pool| {
                let mut p = plan.clone();
                let (h, refreshed) = pool.install(|| reduction(b.clone(), &s, &mut p)).unwrap();
                assert!(refreshed, "reduction: refresh");
                h
            })
            .collect();
        same_hierarchy(&got[0], &got[1], true, "reduction 1 vs 3 threads");
        let full = reduction::build_on(b.clone(), &s, None).unwrap();
        let (fr, fa) = (residual(&b, &full, 8), residual(&b, &got[0], 8));
        println!("reduction: residual after 8 cycles {fa:.3e} (full setup {fr:.3e})");
        assert!(
            fa < 1.5 * fr + 1e-12,
            "reduction: residual {fa:.3e} vs {fr:.3e}"
        );
    }

    /// A new pattern, new settings or strong connections that changed by
    /// more than the drift limit give a full setup, bitwise that of the
    /// new matrix, and a new plan.
    #[test]
    fn changed_structure_falls_back_to_a_full_setup() {
        let s = smoothed();
        let mut plan = None;
        aggregation(lap2d(40), &s, &mut plan).unwrap();
        // a new pattern
        let (h, refreshed) = aggregation(lap2d(41), &s, &mut plan).unwrap();
        assert!(!refreshed);
        same_hierarchy(
            &h,
            &setup::build_on(lap2d(41), &s, None).unwrap(),
            true,
            "pattern",
        );
        // new settings
        let (h, refreshed) = aggregation(lap2d(41), &plain(), &mut plan).unwrap();
        assert!(!refreshed);
        same_hierarchy(
            &h,
            &setup::build_on(lap2d(41), &plain(), None).unwrap(),
            true,
            "settings",
        );
        // anisotropy: the couplings along one direction become weak
        let mut b = lap2d(41);
        for i in 0..b.n_rows {
            let mut d = 0.0;
            for k in b.row_ptr[i]..b.row_ptr[i + 1] {
                let j = b.col[k] as usize;
                if j != i && j.abs_diff(i) == 1 {
                    b.val[k] *= 0.01;
                }
                if j != i {
                    d -= b.val[k];
                }
            }
            for k in b.row_ptr[i]..b.row_ptr[i + 1] {
                if b.col[k] as usize == i {
                    b.val[k] = d + 1e-3;
                }
            }
        }
        let (h, refreshed) = aggregation(b.clone(), &plain(), &mut plan).unwrap();
        assert!(!refreshed, "anisotropy");
        same_hierarchy(
            &h,
            &setup::build_on(b, &plain(), None).unwrap(),
            true,
            "anisotropy",
        );
        assert_eq!(plan.as_ref().unwrap().full, 4);
        // reduction: diffusion, then strong convection
        let rs = ReductionSettings::default();
        let mut plan = None;
        reduction(rotation(40, 0.0, 0.0), &rs, &mut plan).unwrap();
        let b = rotation(40, 30.0, 0.0);
        let (h, refreshed) = reduction(b.clone(), &rs, &mut plan).unwrap();
        assert!(!refreshed, "reduction: convection");
        same_hierarchy(
            &h,
            &reduction::build_on(b, &rs, None).unwrap(),
            true,
            "reduction",
        );
    }
}
