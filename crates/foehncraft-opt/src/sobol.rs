//! Sobol points in up to [`MAX_DIMENSION`] dimensions, for the first designs
//! of a search.
//!
//! The sequence of Sobol (1967) in the Gray-code order of Antonov and
//! Saleev (1979), with the primitive polynomials and the initial direction
//! numbers of Joe and Kuo (2008, "Constructing Sobol sequences with better
//! two-dimensional projections", SIAM J. Sci. Comput. 30 (5)), moved by a
//! digital shift so that a seed gives a set of its own and no point lies on
//! the corner of the box.

/// The most dimensions.
pub const MAX_DIMENSION: usize = 21;

const BITS: usize = 32;

/// Degree of the polynomial, its inner coefficients as bits, and the first
/// direction numbers, for the dimensions after the first.
const TABLE: [(usize, u32, [u32; 7]); MAX_DIMENSION - 1] = [
    (1, 0, [1, 0, 0, 0, 0, 0, 0]),
    (2, 1, [1, 3, 0, 0, 0, 0, 0]),
    (3, 1, [1, 3, 1, 0, 0, 0, 0]),
    (3, 2, [1, 1, 1, 0, 0, 0, 0]),
    (4, 1, [1, 1, 3, 3, 0, 0, 0]),
    (4, 4, [1, 3, 5, 13, 0, 0, 0]),
    (5, 2, [1, 1, 5, 5, 17, 0, 0]),
    (5, 4, [1, 1, 5, 5, 5, 0, 0]),
    (5, 7, [1, 1, 7, 11, 19, 0, 0]),
    (5, 11, [1, 1, 5, 1, 1, 0, 0]),
    (5, 13, [1, 1, 1, 3, 11, 0, 0]),
    (5, 14, [1, 3, 5, 5, 31, 0, 0]),
    (6, 1, [1, 3, 3, 9, 7, 49, 0]),
    (6, 13, [1, 1, 1, 15, 21, 21, 0]),
    (6, 16, [1, 3, 1, 13, 27, 49, 0]),
    (6, 19, [1, 1, 1, 15, 7, 5, 0]),
    (6, 22, [1, 3, 1, 15, 13, 25, 0]),
    (6, 25, [1, 1, 5, 5, 19, 61, 0]),
    (7, 1, [1, 3, 7, 11, 23, 15, 103]),
    (7, 4, [1, 3, 7, 13, 13, 15, 69]),
];

fn directions(dim: usize) -> [u32; BITS] {
    let mut v = [0u32; BITS];
    if dim == 0 {
        for (i, x) in v.iter_mut().enumerate() {
            *x = 1 << (BITS - 1 - i);
        }
        return v;
    }
    let (s, a, m) = TABLE[dim - 1];
    for i in 0..BITS {
        v[i] = if i < s {
            m[i] << (BITS - 1 - i)
        } else {
            let mut x = v[i - s] ^ (v[i - s] >> s);
            for k in 1..s {
                if (a >> (s - 1 - k)) & 1 == 1 {
                    x ^= v[i - k];
                }
            }
            x
        };
    }
    v
}

/// The points `first .. first + count` of the sequence in `n` dimensions,
/// each coordinate in (0, 1), shifted by `uniform` (drawn once per
/// dimension). The same shift with another `first` continues the sequence.
/// `None` for more than [`MAX_DIMENSION`] dimensions.
pub fn points(
    n: usize,
    first: usize,
    count: usize,
    uniform: &mut dyn FnMut() -> f64,
) -> Option<Vec<Vec<f64>>> {
    if n > MAX_DIMENSION {
        return None;
    }
    let scale = 1.0 / (1u64 << BITS) as f64;
    let axes: Vec<([u32; BITS], u32)> = (0..n)
        .map(|d| (directions(d), (uniform() / scale) as u32))
        .collect();
    Some(
        (first..first + count)
            .map(|i| {
                let gray = (i ^ (i >> 1)) as u32;
                axes.iter()
                    .map(|(v, shift)| {
                        let x = (0..BITS)
                            .filter(|b| (gray >> b) & 1 == 1)
                            .fold(*shift, |x, b| x ^ v[b]);
                        (f64::from(x) + 0.5) * scale
                    })
                    .collect()
            })
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_dimension_fills_every_interval_once() {
        // the defining property of the sequence: of its first 2^m points
        // each of the 2^m equal intervals of every axis holds one
        let mut u = || 0.37;
        let p = points(MAX_DIMENSION, 0, 256, &mut u).unwrap();
        for d in 0..MAX_DIMENSION {
            let mut hit = [0; 256];
            for x in &p {
                hit[(x[d] * 256.0) as usize] += 1;
            }
            assert!(hit.iter().all(|&h| h == 1), "dimension {d}");
        }
        assert!(points(MAX_DIMENSION + 1, 0, 1, &mut u).is_none());
    }

    #[test]
    fn a_later_start_continues_the_sequence() {
        let mut u = || 0.61;
        let all = points(5, 0, 12, &mut u).unwrap();
        assert_eq!(all[8..], points(5, 8, 4, &mut u).unwrap());
    }

    #[test]
    fn an_integral_converges_faster_than_random_points() {
        // ∏ (1 + (x − ½)) has the mean 1
        let mut u = || 0.2;
        let p = points(6, 0, 1024, &mut u).unwrap();
        let mean: f64 = p
            .iter()
            .map(|x| x.iter().map(|v| 0.5 + v).product::<f64>())
            .sum::<f64>()
            / 1024.0;
        assert!((mean - 1.0).abs() < 3e-3, "{mean}");
    }
}
