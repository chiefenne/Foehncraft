//! A search over designs whose parameters take a few levels each (a
//! setting with the values it may take): the screening that changes one
//! parameter at a time, and the offspring of an evaluated population by
//! tournament selection, uniform crossover and mutation to a neighbouring
//! level (the operators of NSGA-II, Deb et al. 2002, on integer levels
//! instead of real numbers).
//!
//! The caller evaluates the designs (each a run of the solver) and ranks
//! them with [`crate::pareto`]; this module only proposes designs and never
//! proposes one twice. Random numbers come from the caller as a function
//! that returns uniform numbers in [0, 1), so that the crate keeps no
//! generator of its own and the caller's seed alone fixes the search.

use std::collections::BTreeSet;

/// A design: the index of the level of every parameter.
pub type Design = Vec<usize>;

/// The designs that differ from `base` in one parameter, nearest levels
/// first: all parameters one level below and above, then two levels, and so
/// on. `sizes[p]` is the number of levels of parameter `p`. With levels in
/// ascending order a short budget so tries the small changes first.
pub fn screening(base: &[usize], sizes: &[usize]) -> Vec<Design> {
    let mut out = Vec::new();
    let reach = sizes.iter().copied().max().unwrap_or(0);
    for step in 1..reach {
        for (p, (&b, &n)) in base.iter().zip(sizes).enumerate() {
            if b >= step {
                let mut d = base.to_vec();
                d[p] = b - step;
                out.push(d);
            }
            if b + step < n {
                let mut d = base.to_vec();
                d[p] = b + step;
                out.push(d);
            }
        }
    }
    out
}

/// A member of the evaluated population, as the selection sees it.
#[derive(Debug, Clone)]
pub struct Member {
    /// Its design.
    pub design: Design,
    /// Its rank (0: on the front; a design that failed gets a rank behind
    /// every design that ran).
    pub rank: usize,
    /// Its crowding distance within the rank.
    pub crowding: f64,
}

fn pick(n: usize, uniform: &mut dyn FnMut() -> f64) -> usize {
    ((uniform() * n as f64) as usize).min(n.saturating_sub(1))
}

/// Binary tournament: the lower rank wins, then the larger crowding
/// distance, then the lower index.
fn tournament<'a>(members: &'a [Member], uniform: &mut dyn FnMut() -> f64) -> &'a Member {
    let (i, j) = (pick(members.len(), uniform), pick(members.len(), uniform));
    let (a, b) = (&members[i.min(j)], &members[i.max(j)]);
    if b.rank < a.rank || (b.rank == a.rank && b.crowding > a.crowding) {
        b
    } else {
        a
    }
}

/// Moves one parameter of `d` to a neighbouring level (inwards at an end).
fn step_level(d: &mut Design, p: usize, sizes: &[usize], uniform: &mut dyn FnMut() -> f64) {
    let n = sizes[p];
    if n < 2 {
        return;
    }
    let up = if d[p] == 0 {
        true
    } else if d[p] + 1 >= n {
        false
    } else {
        uniform() < 0.5
    };
    d[p] = if up { d[p] + 1 } else { d[p] - 1 };
}

/// Up to `count` new designs from the evaluated `members`: two parents by
/// binary tournament, each level from either parent with equal chance,
/// then every parameter moves to a neighbouring level with the chance
/// 1/(number of parameters). A design in `seen` (evaluated or proposed
/// before) is changed until it is new; `seen` gains every design returned.
/// Fewer than `count` come back when the space has no new design left.
pub fn offspring(
    members: &[Member],
    sizes: &[usize],
    count: usize,
    seen: &mut BTreeSet<Design>,
    uniform: &mut dyn FnMut() -> f64,
) -> Vec<Design> {
    let mut out = Vec::new();
    let n = sizes.len();
    let space: f64 = sizes.iter().map(|&s| s.max(1) as f64).product();
    if members.is_empty() || n == 0 {
        return out;
    }
    while out.len() < count && (seen.len() as f64) < space {
        let a = tournament(members, uniform);
        let b = tournament(members, uniform);
        let mut d: Design = (0..n)
            .map(|p| {
                if uniform() < 0.5 {
                    a.design[p]
                } else {
                    b.design[p]
                }
            })
            .collect();
        for p in 0..n {
            if uniform() < 1.0 / n as f64 {
                step_level(&mut d, p, sizes, uniform);
            }
        }
        // not new: step single parameters, then draw at random
        let mut tries = 0;
        while seen.contains(&d) && tries < 64 {
            if tries < 32 {
                let p = pick(n, uniform);
                step_level(&mut d, p, sizes, uniform);
            } else {
                d = sizes.iter().map(|&s| pick(s.max(1), uniform)).collect();
            }
            tries += 1;
        }
        if seen.contains(&d) {
            // the first design of the space that is new, in counting order
            let mut c: Design = vec![0; n];
            'count: loop {
                if !seen.contains(&c) {
                    d = c;
                    break;
                }
                for p in 0..n {
                    if c[p] + 1 < sizes[p] {
                        c[p] += 1;
                        continue 'count;
                    }
                    c[p] = 0;
                }
                return out;
            }
        }
        seen.insert(d.clone());
        out.push(d);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A fixed sequence of uniform numbers (a linear congruential
    /// generator, for the tests only).
    fn sequence(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn screening_goes_from_near_to_far() {
        let s = screening(&[1, 0], &[4, 3]);
        assert_eq!(
            s,
            vec![vec![0, 0], vec![2, 0], vec![1, 1], vec![3, 0], vec![1, 2]]
        );
        // every design differs from the base in exactly one parameter
        assert!(
            s.iter()
                .all(|d| d.iter().zip(&[1usize, 0]).filter(|(a, b)| a != b).count() == 1)
        );
    }

    #[test]
    fn offspring_are_new_and_in_range() {
        let sizes = [3usize, 4, 2];
        let members = vec![
            Member {
                design: vec![0, 0, 0],
                rank: 0,
                crowding: f64::INFINITY,
            },
            Member {
                design: vec![2, 3, 1],
                rank: 0,
                crowding: f64::INFINITY,
            },
            Member {
                design: vec![1, 1, 0],
                rank: 1,
                crowding: 0.0,
            },
        ];
        let mut seen: BTreeSet<Design> = members.iter().map(|m| m.design.clone()).collect();
        let mut u = sequence(7);
        let kids = offspring(&members, &sizes, 10, &mut seen, &mut u);
        assert_eq!(kids.len(), 10);
        let unique: BTreeSet<&Design> = kids.iter().collect();
        assert_eq!(unique.len(), 10);
        for k in &kids {
            assert!(k.iter().zip(&sizes).all(|(l, n)| l < n));
            assert!(!members.iter().any(|m| &m.design == k));
        }
        // the same numbers give the same designs
        let mut seen2: BTreeSet<Design> = members.iter().map(|m| m.design.clone()).collect();
        let mut u2 = sequence(7);
        assert_eq!(offspring(&members, &sizes, 10, &mut seen2, &mut u2), kids);
    }

    #[test]
    fn offspring_stop_when_the_space_is_used_up() {
        let sizes = [2usize, 2];
        let members = vec![Member {
            design: vec![0, 0],
            rank: 0,
            crowding: 0.0,
        }];
        let mut seen: BTreeSet<Design> = [vec![0, 0]].into_iter().collect();
        let mut u = sequence(1);
        let kids = offspring(&members, &sizes, 10, &mut seen, &mut u);
        assert_eq!(kids.len(), 3);
        assert_eq!(seen.len(), 4);
    }

    #[test]
    fn the_better_rank_wins_the_tournament() {
        let members = vec![
            Member {
                design: vec![0],
                rank: 3,
                crowding: 0.0,
            },
            Member {
                design: vec![1],
                rank: 0,
                crowding: 0.0,
            },
        ];
        let mut u = sequence(3);
        let mut wins = 0;
        for _ in 0..200 {
            if tournament(&members, &mut u).rank == 0 {
                wins += 1;
            }
        }
        // 3 of 4 pairs contain the better member
        assert!((130..=170).contains(&wins), "{wins}");
    }
}
