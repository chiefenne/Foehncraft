//! The sharp front of a pure substance (step 41, stage C4): where the front
//! lies inside its cell, for the heat and the friction beside it.
//!
//! The enthalpy method of [`crate::melting`] gives the cell that changes
//! phase one temperature, T_m at its centre. The front is somewhere else in
//! the cell, so the gradients beside it are taken over a wrong distance and
//! the temperature is of first order in the cell size. Here the front cell
//! is held at T_m as well, but the heat flows over the distance to the
//! front itself: a plane across the cell,
//!
//! (**x** − **x**_P)·**n** = δ,   δ = (½ − f) t,
//!
//! with the normal **n** = ∇T/|∇T| towards the liquid and the thickness
//! t = V/(½ Σ|**S**·**n**|) of the cell along it (exact for a cell with
//! faces along and across the front, a slab of the same volume otherwise).
//! The conductance between the front cell and a neighbour takes the
//! distance from the neighbour to the plane in place of that to the centre;
//! the friction of the melt on the solid takes the same factor, the front
//! cell being at rest. Where the front rests on a face between solid and melt,
//! no cell holds it and the friction is taken over the distance to the face.
//! This is the ghost-fluid idea (Gibou, Fedkiw, Cheng &
//! Kang, J. Comput. Phys. 176 (2002) 205) with the liquid fraction in place
//! of a level set: the heat balance of the cell moves the front, so the
//! latent heat is conserved.
//!
//! A cell that has changed hands the front on to its neighbours of the other
//! phase. What such a cell still holds of sensible heat counts as liquid
//! fraction beyond 0 and 1 until the front has used it up.

use crate::hostloop::each;

/// The smallest distance from a neighbour or a wall to the front, in units
/// of the thickness of the cell.
const NEAREST: f64 = 0.02;

/// The distance F(p) − p above which the search for the place of the front
/// keeps inside its bracket.
const BRACKET: f64 = 1e-3;

/// The geometry the front needs, of every cell and face of the energy
/// equation.
#[derive(Debug, Clone)]
pub struct Geometry {
    /// Per cell: first entry of `faces`.
    pub ptr: Vec<u32>,
    /// The faces of the cells.
    pub faces: Vec<u32>,
    /// Owner and neighbour of the faces.
    pub owner: Vec<u32>,
    /// The neighbours of the interior faces.
    pub neighbour: Vec<u32>,
    /// Face area vectors, out of the owner (m²).
    pub area: Vec<[f64; 3]>,
    /// From the centre of the owner to that of the neighbour, or to the
    /// face where the two are not of one melting material (m).
    pub reach: Vec<[f64; 3]>,
    /// The same from the neighbour (used where `split`).
    pub back: Vec<[f64; 3]>,
    /// True where the face separates two materials (or is a boundary).
    pub split: Vec<bool>,
    /// Cell volumes.
    pub volume: Vec<f64>,
}

/// The places of the front in one cell that were tried: the last with its
/// r = F(p) − p, the slope of r, the largest place below and the smallest
/// above the solution.
#[derive(Debug, Clone, Copy)]
struct Bracket {
    last: Option<(f64, f64)>,
    slope: f64,
    low: Option<f64>,
    high: Option<f64>,
}

impl Default for Bracket {
    fn default() -> Self {
        Self {
            last: None,
            slope: -2.0,
            low: None,
            high: None,
        }
    }
}

/// The front in the cells that hold it.
#[derive(Debug, Clone)]
pub struct Front {
    geo: Geometry,
    /// f per cell that places the front: that of the last pass, relaxed.
    place: Vec<f64>,
    /// What the passes so far say of the place in each cell.
    last: Vec<Bracket>,
    /// The factor on the conductance of each face, seen from the owner and
    /// from the neighbour (the same where the face is not `split`).
    pub factor: Vec<[f64; 2]>,
    /// The factor on the friction of each interior face between the melt
    /// and the front cell.
    pub friction: Vec<f64>,
}

impl Geometry {
    /// The geometry of `disc`; `material` per cell.
    pub fn new(disc: &foehncraft_fv::disc::Discretisation, material: &[u32]) -> Self {
        let (nf, ni) = (disc.n_faces, disc.n_interior);
        let minus = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let centre = |c: u32| disc.cell_centroid.get(c as usize);
        let split: Vec<bool> = (0..nf)
            .map(|f| {
                f >= ni || material[disc.owner[f] as usize] != material[disc.neighbour[f] as usize]
            })
            .collect();
        let mut back = vec![[0.0; 3]; nf];
        let reach = (0..nf)
            .map(|f| {
                let o = centre(disc.owner[f]);
                let xf = disc.face_centroid.get(f);
                if !split[f] {
                    return minus(disc.neighbour_centroid(f), o);
                }
                if f < ni {
                    back[f] = minus(xf, disc.neighbour_centroid(f));
                }
                minus(xf, o)
            })
            .collect();
        Self {
            ptr: disc.cell_ptr.clone(),
            faces: disc
                .cell_faces
                .iter()
                .map(|&e| foehncraft_kernels::unpack_face(e).0 as u32)
                .collect(),
            owner: disc.owner.clone(),
            neighbour: disc.neighbour.clone(),
            area: (0..nf).map(|f| disc.face_area.get(f)).collect(),
            reach,
            back,
            split,
            volume: disc.cell_volume.clone(),
        }
    }

    /// The gradient of `t` in cell `c` from its neighbours of the same
    /// material that `counts` takes: least squares, weighted with 1/d².
    /// Directions without a neighbour (a mesh of one layer) have none.
    pub fn slope(&self, c: usize, t: &[f64], counts: &dyn Fn(usize) -> bool) -> [f64; 3] {
        let (mut a, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
        for &f in &self.faces[self.ptr[c] as usize..self.ptr[c + 1] as usize] {
            let f = f as usize;
            if self.split[f] {
                continue;
            }
            let own = self.owner[f] as usize == c;
            let n = if own {
                self.neighbour[f]
            } else {
                self.owner[f]
            } as usize;
            if !counts(n) {
                continue;
            }
            let d = if own {
                self.reach[f]
            } else {
                self.reach[f].map(|x| -x)
            };
            let w = 1.0 / dot(d, d);
            for i in 0..3 {
                b[i] += w * d[i] * (t[n] - t[c]);
                for k in 0..3 {
                    a[i][k] += w * d[i] * d[k];
                }
            }
        }
        // (a small diagonal gives nothing where nothing is known)
        let small = 1e-9 * (a[0][0] + a[1][1] + a[2][2]).max(f64::MIN_POSITIVE);
        for (i, row) in a.iter_mut().enumerate() {
            row[i] += small;
        }
        solve(a, b)
    }
}

/// a x = b by Cramer's rule (a symmetric, positive definite).
fn solve(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    let det = |m: &[[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(&a);
    if d == 0.0 {
        return [0.0; 3];
    }
    [0, 1, 2].map(|i| {
        let mut m = a;
        for (row, &x) in m.iter_mut().zip(&b) {
            row[i] = x;
        }
        det(&m) / d
    })
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Front {
    /// The front with the liquid fractions `f` at the start.
    pub fn new(geo: Geometry, f: &[f64]) -> Self {
        let (nf, ni) = (geo.owner.len(), geo.neighbour.len());
        Self {
            geo,
            place: f.iter().map(|f| f.clamp(0.0, 1.0)).collect(),
            last: vec![Bracket::default(); f.len()],
            factor: vec![[1.0; 2]; nf],
            friction: vec![1.0; ni],
        }
    }

    /// The faces between two cells, for the hand-over of the front.
    pub fn pairs(&self) -> (&[u32], &[u32], &[bool]) {
        (&self.geo.owner, &self.geo.neighbour, &self.geo.split)
    }

    /// The faces of cell `c`.
    pub fn faces_of(&self, c: usize) -> impl Iterator<Item = usize> + '_ {
        self.geo.faces[self.geo.ptr[c] as usize..self.geo.ptr[c + 1] as usize]
            .iter()
            .map(|&f| f as usize)
    }

    /// Forgets the brackets: the start of a call. The front is placed by `f`.
    pub fn restart(&mut self, f: &[f64]) {
        for (p, f) in self.place.iter_mut().zip(f) {
            *p = f.clamp(0.0, 1.0);
        }
        self.last.fill(Bracket::default());
    }

    /// Where the front stands in cell `c` (as a liquid fraction).
    pub fn place(&self, c: usize) -> f64 {
        self.place[c]
    }

    /// The next place of the front from the liquid fraction `f` that the
    /// last place gave; returns the largest distance between the two in the
    /// cells that change.
    ///
    /// A thinner layer conducts more, so F(p) falls with the place p and
    /// F(p) = p has one solution: a secant inside the bracket that the
    /// places so far give. Where F leaves 0..1 the end of the cell is tried
    /// first; the cell has changed only if F is beyond the end there too.
    pub fn settle(&mut self, f: &[f64], changing: &[bool]) -> f64 {
        let mut far = 0.0f64;
        for (c, on) in changing.iter().enumerate() {
            if !on {
                self.place[c] = f[c].clamp(0.0, 1.0);
                self.last[c] = Bracket::default();
                continue;
            }
            let (p, x) = (self.place[c], f[c]);
            let r = x - p;
            far = far.max((x.clamp(0.0, 1.0) - p).abs());
            let b = &mut self.last[c];
            // the slope of r is at most −1, for F falls; a larger one comes
            // from the cells around this one, which move as well. A slope far
            // too steep would stop the front short of its place: a step that
            // closed less than half of the gap doubles the next
            if let Some((p0, r0)) = b.last {
                let short = r * r0 > 0.0 && r.abs() > 0.5 * r0.abs();
                let mut slope = if short {
                    0.5 * b.slope
                } else {
                    f64::NEG_INFINITY
                };
                if (p - p0).abs() > 1e-10 {
                    slope = slope.max((r - r0) / (p - p0));
                } else if !short {
                    slope = b.slope;
                }
                b.slope = slope.min(-1.0);
            }
            b.last = Some((p, r));
            if r >= 0.0 {
                b.low = Some(p);
            } else {
                b.high = Some(p);
            }
            // F(p) falls at least with slope 0, so the solution is not farther
            // away than r. A bracket much narrower than that has an end from
            // before the cells around this one moved: it starts anew
            if let (Some(lo), Some(hi)) = (b.low, b.high)
                && hi - lo < 0.02 * r.abs()
            {
                if r >= 0.0 {
                    b.high = None;
                } else {
                    b.low = None;
                }
                b.slope = -2.0;
            }
            let next = p - r / b.slope;
            // near the solution the cells around it move it more than the
            // width of the bracket: the secant alone
            self.place[c] = if r.abs() < BRACKET {
                next.clamp(0.0, 1.0)
            } else if x <= 0.0 && b.low.is_none() {
                0.0
            } else if x >= 1.0 && b.high.is_none() {
                1.0
            } else {
                let (lo, hi) = (b.low.unwrap_or(0.0), b.high.unwrap_or(1.0));
                if lo >= hi {
                    // (what one end said no longer holds)
                    if r >= 0.0 {
                        b.high = None
                    } else {
                        b.low = None
                    }
                    next.clamp(0.0, 1.0)
                } else if next > lo && next < hi {
                    next
                } else {
                    0.5 * (lo + hi)
                }
            };
        }
        far
    }

    /// The factors at the temperatures `t` of the cells and `tf` of the
    /// faces (empty: the boundaries are left out of the normals); `changing`
    /// are the cells that hold the front, at `melting` (K).
    pub fn update(
        &mut self,
        t: &[f64],
        tf: &[f64],
        changing: &[bool],
        melting: &(dyn Fn(usize) -> Option<f64> + Sync),
    ) {
        let g = &self.geo;
        let (nc, ni) = (g.ptr.len() - 1, g.neighbour.len());
        self.factor.fill([1.0; 2]);
        self.friction.fill(1.0);
        let cells: Vec<usize> = (0..nc).filter(|&c| changing[c]).collect();
        let place = &self.place;
        // the plane of each front cell and the factors of its faces
        let found = each(cells.len(), |i| {
            let c = cells[i];
            let tm = melting(c).unwrap_or(t[c]);
            let of = |k: u32| {
                let f = k as usize;
                let own = g.owner[f] as usize == c;
                let s = if own { 1.0 } else { -1.0 };
                (f, own, g.area[f].map(|x| s * x))
            };
            let list = &g.faces[g.ptr[c] as usize..g.ptr[c + 1] as usize];
            let mut n = [0.0; 3];
            for &k in list {
                let (f, own, a) = of(k);
                let x = if f < ni {
                    let o = if own { g.neighbour[f] } else { g.owner[f] };
                    if changing[o as usize] && !g.split[f] {
                        tm
                    } else {
                        0.5 * (tm + t[o as usize])
                    }
                } else {
                    tf.get(f).copied().unwrap_or(tm)
                };
                for j in 0..3 {
                    n[j] += (x - tm) * a[j];
                }
            }
            let size = dot(n, n).sqrt();
            let mut out = Vec::new();
            if !(size > 0.0 && size.is_finite()) {
                return out;
            }
            let n = n.map(|x| x / size);
            let across: f64 = list.iter().map(|&k| dot(of(k).2, n).abs()).sum();
            let thick = 2.0 * g.volume[c] / across;
            let delta = (0.5 - place[c]) * thick;
            for &k in list {
                let (f, own, _) = of(k);
                let e = match (own, g.split[f]) {
                    (true, _) => g.reach[f],
                    (false, true) => g.back[f],
                    (false, false) => g.reach[f].map(|x| -x),
                };
                if f < ni && !g.split[f] {
                    let o = if own { g.neighbour[f] } else { g.owner[f] };
                    if changing[o as usize] {
                        continue;
                    }
                }
                let m = dot(e, n);
                let len = dot(e, e).sqrt();
                let to = if m > 0.0 { m - delta } else { -m + delta };
                let w = m.abs() / to.max(NEAREST * thick);
                // a neighbour along the front does not see it
                let cos = m.abs() / len;
                out.push((f, own, m > 0.0, 1.0 + (w - 1.0) * cos * cos));
            }
            out
        });
        for (f, own, liquid, w) in found.into_iter().flatten() {
            if self.geo.split[f] {
                self.factor[f][usize::from(!own)] = w;
            } else {
                self.factor[f] = [w; 2];
                if liquid {
                    self.friction[f] = w;
                }
            }
        }
        // melt beside solid with no front cell between them: the front rests
        // on the face, half a cell nearer to the melt than the solid's centre
        for f in 0..ni {
            let (o, n) = (g.owner[f] as usize, g.neighbour[f] as usize);
            if g.split[f] || changing[o] || changing[n] || place[o] == place[n] {
                continue;
            }
            let solid = if place[o] < place[n] { o } else { n };
            let list = &g.faces[g.ptr[solid] as usize..g.ptr[solid + 1] as usize];
            let e = g.reach[f];
            let len = dot(e, e).sqrt();
            let across: f64 = (list.iter())
                .map(|&k| dot(g.area[k as usize], e).abs() / len)
                .sum();
            let thick = 2.0 * g.volume[solid] / across;
            self.friction[f] = len / (len - 0.5 * thick).max(NEAREST * thick);
        }
    }
}
