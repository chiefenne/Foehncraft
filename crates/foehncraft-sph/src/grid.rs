//! The search cells: particles sorted into cubic cells by a counting sort.

/// A regular grid of cubic cells over the domain.
#[derive(Debug, Clone)]
pub struct Grid {
    /// Lower corner.
    pub origin: [f64; 3],
    /// Cell size.
    pub size: f64,
    /// Cells per direction.
    pub dims: [usize; 3],
}

/// Largest number of cells of a grid.
const MAX_CELLS: f64 = 4e8;

impl Grid {
    /// A grid with cells of `size` that covers the box; `None` when it
    /// would have too many cells.
    pub fn new(lower: [f64; 3], upper: [f64; 3], size: f64) -> Option<Self> {
        let mut dims = [1; 3];
        let mut total = 1.0;
        for d in 0..3 {
            let n = ((upper[d] - lower[d]) / size).ceil().max(1.0);
            total *= n;
            if !total.is_finite() || total > MAX_CELLS {
                return None;
            }
            dims[d] = n as usize;
        }
        Some(Self {
            origin: lower,
            size,
            dims,
        })
    }

    /// Number of cells.
    pub fn len(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }

    /// Whether the grid has no cells (never).
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The cell of a point; `None` outside the grid.
    pub fn cell(&self, x: [f64; 3]) -> Option<[usize; 3]> {
        let mut c = [0; 3];
        for d in 0..3 {
            let q = ((x[d] - self.origin[d]) / self.size).floor();
            if !(q >= 0.0 && q < self.dims[d] as f64) {
                return None;
            }
            c[d] = q as usize;
        }
        Some(c)
    }

    /// The number of a cell.
    pub fn index(&self, c: [usize; 3]) -> usize {
        c[0] + self.dims[0] * (c[1] + self.dims[1] * c[2])
    }

    /// The cell with number `i`.
    pub fn coordinates(&self, i: usize) -> [usize; 3] {
        let (nx, ny) = (self.dims[0], self.dims[1]);
        [i % nx, (i / nx) % ny, i / (nx * ny)]
    }

    /// The centre of a cell.
    pub fn centre(&self, c: [usize; 3]) -> [f64; 3] {
        let mut x = self.origin;
        for d in 0..3 {
            x[d] += (c[d] as f64 + 0.5) * self.size;
        }
        x
    }

    /// The cells around `c` inside the grid: number and code
    /// (`foehncraft_kernels::sph::pack`).
    pub fn around(&self, c: [usize; 3]) -> impl Iterator<Item = (usize, u32)> + '_ {
        (0..27u32).filter_map(move |k| {
            let o = [k % 3, (k / 3) % 3, k / 9];
            let mut n = [0; 3];
            for d in 0..3 {
                let v = c[d] + o[d] as usize;
                if v == 0 || v > self.dims[d] {
                    return None;
                }
                n[d] = v - 1;
            }
            Some((self.index(n), k))
        })
    }

    /// Sorts points by cell, points of one cell in their order: the start of
    /// every cell in the order, and the order. `cells` holds the cell number
    /// of every point.
    pub fn sort(&self, cells: &[u32]) -> (Vec<u32>, Vec<u32>) {
        let mut start = vec![0u32; self.len() + 1];
        for &c in cells {
            start[c as usize + 1] += 1;
        }
        for i in 1..start.len() {
            start[i] += start[i - 1];
        }
        let mut next = start.clone();
        let mut order = vec![0u32; cells.len()];
        for (i, &c) in cells.iter().enumerate() {
            order[next[c as usize] as usize] = i as u32;
            next[c as usize] += 1;
        }
        (start, order)
    }
}
