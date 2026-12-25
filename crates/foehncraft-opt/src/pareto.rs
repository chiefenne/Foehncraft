//! Several objectives at once: dominance, the fronts of a set of points and
//! the crowding distance (Deb, Pratap, Agarwal & Meyarivan 2002, "A fast and
//! elitist multiobjective genetic algorithm: NSGA-II", IEEE Trans. Evol.
//! Comput. 6 (2)), written from the paper.
//!
//! Every objective is minimised. A point `a` dominates `b` when it is no
//! worse in every objective and better in at least one. The points that
//! nothing dominates are the first front (rank 0, the Pareto front of the
//! set); without them the next ones are rank 1, and so on.
//!
//! The functions are deterministic: no threads, ties broken by the index.

/// `a` dominates `b`: no worse in every objective, better in one. Points
/// with another number of objectives or a value that is not a number
/// dominate nothing and are dominated by nothing.
pub fn dominates(a: &[f64], b: &[f64]) -> bool {
    if a.len() != b.len() || a.iter().chain(b).any(|v| v.is_nan()) {
        return false;
    }
    let mut better = false;
    for (x, y) in a.iter().zip(b) {
        if x > y {
            return false;
        }
        if x < y {
            better = true;
        }
    }
    better
}

/// The rank of every point: 0 for the points nothing dominates, 1 for those
/// only rank 0 dominates, and so on (the fast non-dominated sort of the
/// paper, O(m n²) for n points with m objectives).
pub fn ranks(points: &[Vec<f64>]) -> Vec<usize> {
    let n = points.len();
    // dominated[i]: the points i dominates; count[i]: how many dominate i
    let mut dominated: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut count = vec![0usize; n];
    for i in 0..n {
        for j in 0..n {
            if i != j && dominates(&points[i], &points[j]) {
                dominated[i].push(j);
                count[j] += 1;
            }
        }
    }
    let mut rank = vec![0usize; n];
    let mut current: Vec<usize> = (0..n).filter(|&i| count[i] == 0).collect();
    let mut r = 0;
    while !current.is_empty() {
        let mut next = Vec::new();
        for &i in &current {
            rank[i] = r;
            for &j in &dominated[i] {
                count[j] -= 1;
                if count[j] == 0 {
                    next.push(j);
                }
            }
        }
        next.sort_unstable();
        current = next;
        r += 1;
    }
    rank
}

/// The first front: the indices of the points nothing dominates, sorted by
/// the first objective (ties by the index).
pub fn front(points: &[Vec<f64>]) -> Vec<usize> {
    let rank = ranks(points);
    let mut f: Vec<usize> = (0..points.len()).filter(|&i| rank[i] == 0).collect();
    f.sort_by(|&a, &b| {
        let (x, y) = (
            points[a].first().copied().unwrap_or(0.0),
            points[b].first().copied().unwrap_or(0.0),
        );
        x.total_cmp(&y).then(a.cmp(&b))
    });
    f
}

/// The crowding distance of every point within its rank: the sum over the
/// objectives of the normalised distance between its two neighbours on the
/// front; the ends of a front get infinity. A larger distance is a lonelier
/// point, which the selection prefers at equal rank.
pub fn crowding(points: &[Vec<f64>], rank: &[usize]) -> Vec<f64> {
    let n = points.len();
    let mut d = vec![0.0f64; n];
    let Some(m) = points.first().map(Vec::len) else {
        return d;
    };
    let last = rank.iter().copied().max().unwrap_or(0);
    for r in 0..=last {
        let members: Vec<usize> = (0..n).filter(|&i| rank[i] == r).collect();
        if members.len() <= 2 {
            for &i in &members {
                d[i] = f64::INFINITY;
            }
            continue;
        }
        for k in 0..m {
            let mut order = members.clone();
            order.sort_by(|&a, &b| points[a][k].total_cmp(&points[b][k]).then(a.cmp(&b)));
            let (lo, hi) = (points[order[0]][k], points[order[order.len() - 1]][k]);
            d[order[0]] = f64::INFINITY;
            d[order[order.len() - 1]] = f64::INFINITY;
            let span = hi - lo;
            if span <= 0.0 || !span.is_finite() {
                continue;
            }
            for w in 1..order.len() - 1 {
                d[order[w]] += (points[order[w + 1]][k] - points[order[w - 1]][k]) / span;
            }
        }
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dominance() {
        assert!(dominates(&[1.0, 1.0], &[2.0, 1.0]));
        assert!(!dominates(&[1.0, 1.0], &[1.0, 1.0]));
        assert!(!dominates(&[1.0, 3.0], &[2.0, 1.0]));
        assert!(!dominates(&[f64::NAN, 0.0], &[2.0, 1.0]));
        assert!(!dominates(&[1.0], &[2.0, 1.0]));
    }

    #[test]
    fn fronts_of_a_small_set() {
        // two fronts: (1,4) (2,2) (4,1) and behind them (3,3) (4,4); (5,5) last
        let p = vec![
            vec![1.0, 4.0],
            vec![3.0, 3.0],
            vec![2.0, 2.0],
            vec![4.0, 4.0],
            vec![4.0, 1.0],
            vec![5.0, 5.0],
        ];
        assert_eq!(ranks(&p), vec![0, 1, 0, 2, 0, 3]);
        assert_eq!(front(&p), vec![0, 2, 4]);
    }

    #[test]
    fn equal_points_share_a_front() {
        let p = vec![vec![1.0, 1.0], vec![1.0, 1.0], vec![2.0, 2.0]];
        assert_eq!(ranks(&p), vec![0, 0, 1]);
    }

    #[test]
    fn crowding_prefers_the_ends_and_the_lonely() {
        let p = vec![
            vec![0.0, 10.0],
            vec![1.0, 9.0],
            vec![2.0, 8.0],
            vec![9.0, 1.0],
            vec![10.0, 0.0],
        ];
        let r = ranks(&p);
        let d = crowding(&p, &r);
        assert!(d[0].is_infinite() && d[4].is_infinite());
        // (2,8) has the far neighbour (9,1): lonelier than (1,9)
        assert!(d[2] > d[1]);
        assert!((d[1] - 0.4).abs() < 1e-12);
    }

    #[test]
    fn three_objectives() {
        let p = vec![
            vec![1.0, 2.0, 3.0],
            vec![2.0, 1.0, 3.0],
            vec![2.0, 2.0, 4.0],
        ];
        assert_eq!(ranks(&p), vec![0, 0, 1]);
    }
}
