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
    /// Bins of a cell in each direction (1 but for particles of several
    /// sizes).
    pub div: usize,
    /// Directions in which the cells are cut into bins.
    pub cut: usize,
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
            div: 1,
            cut: 3,
        })
    }

    /// Cuts the cells into bins not smaller than `least`, at most four in
    /// each of the first `dim` directions.
    pub fn cut(mut self, least: f64, dim: usize) -> Self {
        let most = (MAX_CELLS / self.len() as f64).powf(1.0 / dim as f64);
        self.div = (self.size / least).min(most).clamp(1.0, 4.0) as usize;
        self.cut = dim;
        self
    }

    /// Bins of a cell.
    pub fn per(&self) -> usize {
        self.div.pow(self.cut as u32)
    }

    /// The bin of a point; `None` outside the grid.
    pub fn bin(&self, x: [f64; 3]) -> Option<usize> {
        let c = self.index(self.cell(x)?);
        if self.div == 1 {
            return Some(c);
        }
        let of = |d: usize| {
            let q = (x[d] - self.origin[d]) / self.size;
            (((q - q.floor()) * self.div as f64) as usize).min(self.div - 1)
        };
        let z = if self.cut == 3 { of(2) } else { 0 };
        Some(c * self.per() + of(0) + self.div * (of(1) + self.div * z))
    }

    /// Lower corner of a cell.
    pub(crate) fn first_corner(&self, cell: usize) -> [f64; 3] {
        let c = self.coordinates(cell);
        [0, 1, 2].map(|d| self.origin[d] + c[d] as f64 * self.size)
    }

    /// How far a point lies outside of bin `l` of the cell with the lower
    /// corner `first`, in each direction.
    pub(crate) fn off_bin(&self, x: [f64; 3], first: [f64; 3], l: usize) -> [f64; 3] {
        let n = self.div;
        let k = [l % n, (l / n) % n, l / (n * n)];
        let size = self.size / n as f64;
        let mut out = [0.0; 3];
        for d in 0..self.cut {
            let low = first[d] + k[d] as f64 * size;
            out[d] = (low - x[d]).max(x[d] - low - size).max(0.0);
        }
        out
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

    /// Sorts points by bin, points of one bin in their order: the start of
    /// every bin in the order, and the order. `cells` holds the bin number
    /// of every point.
    pub fn sort(&self, cells: &[u32]) -> (Vec<u32>, Vec<u32>) {
        let mut start = vec![0u32; self.len() * self.per() + 1];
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
