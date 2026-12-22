//! The nearest of many points (the wick surface nearest to each cell of a
//! wick, HP7): a k-d tree that gives the point a search through all of them
//! gives, the first one where several are equally near.

/// Points per leaf of the tree.
const LEAF: usize = 8;

/// A k-d tree on points: the median of the longest side splits each node.
pub(crate) struct Nearest {
    /// The points with their places in the list given, ordered as the tree
    /// (a node is a range, its median the splitting point).
    points: Vec<([f64; 3], u32)>,
    /// The splitting axis of the node whose median is at each place.
    axis: Vec<u8>,
}

/// |a − b|².
fn distance2(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
}

impl Nearest {
    /// The tree of `points` (finite).
    pub fn new(points: impl IntoIterator<Item = [f64; 3]>) -> Self {
        let mut t = Self {
            points: (0u32..).zip(points).map(|(i, x)| (x, i)).collect(),
            axis: Vec::new(),
        };
        t.axis = vec![0; t.points.len()];
        split(&mut t.points, &mut t.axis);
        t
    }

    /// The place of the point nearest to `x`, the lowest of equally near
    /// ones; `None` without points.
    pub fn find(&self, x: [f64; 3]) -> Option<u32> {
        let mut best = (f64::INFINITY, u32::MAX);
        self.search(x, 0, self.points.len(), &mut best);
        (best.1 != u32::MAX).then_some(best.1)
    }

    fn search(&self, x: [f64; 3], lo: usize, hi: usize, best: &mut (f64, u32)) {
        let mut take = |&(p, i): &([f64; 3], u32)| {
            let d = distance2(p, x);
            if d < best.0 || (d == best.0 && i < best.1) {
                *best = (d, i);
            }
        };
        if hi - lo <= LEAF {
            self.points[lo..hi].iter().for_each(take);
            return;
        }
        let mid = lo + (hi - lo) / 2;
        take(&self.points[mid]);
        let a = self.axis[mid] as usize;
        let d = x[a] - self.points[mid].0[a];
        let (near, far) = if d < 0.0 {
            ((lo, mid), (mid + 1, hi))
        } else {
            ((mid + 1, hi), (lo, mid))
        };
        self.search(x, near.0, near.1, best);
        // a point behind the plane is at least as far as the plane, also in
        // rounded numbers; one as near may stand earlier in the list
        if d * d <= best.0 {
            self.search(x, far.0, far.1, best);
        }
    }
}

fn split(points: &mut [([f64; 3], u32)], axis: &mut [u8]) {
    if points.len() <= LEAF {
        return;
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (p, _) in points.iter() {
        for i in 0..3 {
            lo[i] = lo[i].min(p[i]);
            hi[i] = hi[i].max(p[i]);
        }
    }
    let a = (0..3)
        .max_by(|&i, &j| (hi[i] - lo[i]).total_cmp(&(hi[j] - lo[j])))
        .unwrap_or(0);
    let mid = points.len() / 2;
    points.select_nth_unstable_by(mid, |p, q| p.0[a].total_cmp(&q.0[a]));
    axis[mid] = a as u8;
    let (pl, pr) = points.split_at_mut(mid);
    let (al, ar) = axis.split_at_mut(mid);
    split(pl, al);
    split(&mut pr[1..], &mut ar[1..]);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The tree gives the point of the search through the whole list, also
    /// on a lattice, where many points are equally near.
    #[test]
    fn as_the_search_through_all_points() {
        let mut seed = 7u64;
        let mut random = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 40) as f64 / (1u64 << 24) as f64
        };
        let cloud: Vec<[f64; 3]> = (0..700)
            .map(|_| [random(), random(), 0.1 * random()])
            .collect();
        let lattice: Vec<[f64; 3]> = (0..512)
            .map(|i| [(i % 8) as f64, (i / 8 % 8) as f64, (i / 64) as f64])
            .collect();
        for points in [&cloud, &lattice, &lattice[..5].to_vec()] {
            let t = Nearest::new(points.iter().copied());
            for k in 0..600 {
                let x = if k % 2 == 0 {
                    [8.0 * random(), 8.0 * random(), 8.0 * random()]
                } else {
                    // between the lattice points: two to eight equally near
                    [
                        (k % 15) as f64 * 0.5,
                        (k % 13) as f64 * 0.5,
                        (k % 11) as f64 * 0.5,
                    ]
                };
                let all = (0u32..)
                    .zip(points.iter())
                    .min_by(|a, b| distance2(*a.1, x).total_cmp(&distance2(*b.1, x)))
                    .map(|(i, _)| i);
                assert_eq!(t.find(x), all, "{x:?}");
            }
        }
        assert_eq!(Nearest::new([]).find([0.0; 3]), None);
    }
}
