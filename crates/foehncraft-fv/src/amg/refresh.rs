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
//! the last power vector) and the coarsest inverse. The aggregation, the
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
use super::reduction::{self, RdLevel, ReductionSettings};
use super::setup::{self, Hierarchy, SaLevel};
use anyhow::Result;

/// What a refresh keeps of the last full setup of a multigrid slot.
#[derive(Debug, Clone)]
pub struct Plan {
    kind: Kind,
    /// Pattern of the fine matrix.
    fine: Csr,
    /// Full setups made into this plan's slot.
    pub full: usize,
    /// Refreshes since the last full setup.
    pub refreshes: usize,
}

#[derive(Debug, Clone)]
enum Kind {
    Aggregation(AmgSettings, Vec<SaLevel>),
    Reduction(ReductionSettings, Vec<RdLevel>),
}

/// The smoothed-aggregation hierarchy of `a` (symmetric): a refresh of
/// `plan` when it fits, otherwise a full setup that replaces it. Returns
/// the hierarchy and whether it was refreshed.
pub fn aggregation(a: Csr, s: &AmgSettings, plan: &mut Option<Plan>) -> Result<(Hierarchy, bool)> {
    setup::small_on_one_thread(a.n_rows, move || {
        let mut a = a;
        if let Some(p) = plan.as_mut()
            && p.fine.same_pattern(&a)
            && let Kind::Aggregation(ps, levels) = &mut p.kind
            && ps == s
        {
            match setup::refresh_on(a, s, levels)? {
                Ok(h) => {
                    p.refreshes += 1;
                    return Ok((h, true));
                }
                Err(back) => a = back,
            }
        }
        let full = plan.as_ref().map_or(0, |p| p.full);
        let fine = a.pattern();
        let mut levels = Vec::new();
        let h = setup::build_on(a, s, Some(&mut levels))?;
        *plan = Some(Plan {
            kind: Kind::Aggregation(s.clone(), levels),
            fine,
            full: full + 1,
            refreshes: 0,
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
        && p.fine.same_pattern(&a)
        && let Kind::Reduction(ps, levels) = &p.kind
        && ps == s
    {
        match reduction::refresh_on(a, s, levels)? {
            Ok(h) => {
                p.refreshes += 1;
                return Ok((h, true));
            }
            Err(back) => a = back,
        }
    }
    let full = plan.as_ref().map_or(0, |p| p.full);
    let fine = a.pattern();
    let mut levels = Vec::new();
    let h = reduction::build_on(a, s, Some(&mut levels))?;
    *plan = Some(Plan {
        kind: Kind::Reduction(s.clone(), levels),
        fine,
        full: full + 1,
        refreshes: 0,
    });
    Ok((h, false))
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

    /// The first setup of a slot is the full setup; a second setup of the
    /// same matrix refreshes it and keeps its structure. Plain aggregation
    /// and the reduction multigrid give bitwise the full setup (but for
    /// the λ_max estimates); smoothed aggregation the same structure and a
    /// cycle as good.
    #[test]
    fn unchanged_matrix_refreshes_to_the_full_setup() {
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
            assert!(refreshed, "{name}: second setup refreshes");
            let p = plan.as_ref().unwrap();
            assert_eq!((p.full, p.refreshes), (1, 1), "{name}: counts");
            if s.aggregation == Aggregation::Plain {
                same_hierarchy(&again, &full, false, name);
            } else {
                same_structure(&again, &full, name);
            }
            for (l, (x, y)) in again.levels.iter().zip(&full.levels).enumerate() {
                // warm-started power iterations continue towards λ_max
                let rel = x.lambda_max / y.lambda_max - 1.0;
                assert!(
                    (-1e-12..0.05).contains(&rel),
                    "{name} level {l}: λ {} vs {}",
                    x.lambda_max,
                    y.lambda_max
                );
            }
            let (fr, fa) = (pcg(&a, &full), pcg(&a, &again));
            assert!(fa <= fr + 1, "{name}: {fa} vs {fr} iterations");
        }
        let a = rotation(48, 20.0, 0.5);
        let s = ReductionSettings::default();
        let full = reduction::build_on(a.clone(), &s, None).unwrap();
        let mut plan = None;
        let (first, refreshed) = reduction(a.clone(), &s, &mut plan).unwrap();
        assert!(!refreshed);
        same_hierarchy(&first, &full, true, "reduction first");
        let (again, refreshed) = reduction(a, &s, &mut plan).unwrap();
        assert!(refreshed, "reduction: second setup refreshes");
        same_hierarchy(&again, &full, true, "reduction");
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
