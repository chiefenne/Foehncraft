//! The face flux of the explicit path: HLLC (Toro, Spruce & Speares 1994,
//! Shock Waves 4:25) through a face that may move, HLL at the faces of a
//! strong shock, and the low-Mach correction of Thornber et al. (2008, J.
//! Comput. Phys. 227:4873).

use super::gas::{Fractions, Gas, MAX_SPECIES};

/// The conserved variables of a cell: ρ, ρu (3), ρE, ρY (4) and ρθ with θ
/// the induction progress.
pub const NV: usize = 5 + MAX_SPECIES + 1;
/// The place of θ.
pub const THETA: usize = NV - 1;
/// The place of the first mass fraction.
pub const FIRST: usize = 5;

/// A vector of the conserved variables.
pub type Cons = [f64; NV];

/// The primitive state of a cell or of one side of a face: ρ, u, p, Y and
/// θ, in the places of the conserved variables (p in that of ρE).
pub type Prim = [f64; NV];

/// The side of a face.
#[derive(Debug, Clone, Copy)]
pub struct Side {
    /// ρ, u, p, Y, θ.
    pub q: Prim,
    /// The total energy E = e + ½|u|² (J/kg).
    pub e: f64,
    /// The speed of sound (m/s).
    pub c: f64,
}

impl Side {
    /// The side of the primitive state `q`; the temperature follows from
    /// ρ and p.
    #[inline(always)]
    pub fn new(gas: &Gas, q: Prim) -> Self {
        let y: Fractions = [q[5], q[6], q[7], q[8]];
        let rg = gas.rgas(&y);
        let t = q[4] / (q[0] * rg);
        let e = gas.energy(&y, t) + 0.5 * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
        let c = gas.sound2(rg, gas.cv(&y, t), t).sqrt();
        Self { q, e, c }
    }

    /// The conserved variables.
    #[inline(always)]
    fn cons(&self) -> Cons {
        let r = self.q[0];
        let mut u = [0.0; NV];
        u[0] = r;
        for (i, u) in u.iter_mut().enumerate().skip(1) {
            *u = r * self.q[i];
        }
        u[4] = r * self.e;
        u
    }
}

/// The flux per area through a face with the unit normal `n` (from l to
/// r) that moves with the normal speed `w`. `strong`: the face of a strong
/// shock, HLL.
#[inline(always)]
pub fn flux(l: &Side, r: &Side, n: [f64; 3], w: f64, strong: bool) -> Cons {
    let dot = |q: &Prim| q[1] * n[0] + q[2] * n[1] + q[3] * n[2];
    let (mut l, mut r) = (*l, *r);
    // the low-Mach correction: the jump of the velocity shrinks with the
    // Mach number, or the dissipation of an upwind flux of slow gas would
    // grow with 1/M
    let ma =
        |s: &Side| ((s.q[1] * s.q[1] + s.q[2] * s.q[2] + s.q[3] * s.q[3]).sqrt() / s.c).min(1.0);
    let z = ma(&l).max(ma(&r));
    if z < 1.0 && !strong {
        for k in 1..4 {
            let (a, d) = (0.5 * (l.q[k] + r.q[k]), 0.5 * z * (l.q[k] - r.q[k]));
            for (s, v) in [(&mut l, a + d), (&mut r, a - d)] {
                s.e += 0.5 * (v * v - s.q[k] * s.q[k]);
                s.q[k] = v;
            }
        }
    }
    let (rl, pl, rr, pr) = (l.q[0], l.q[4], r.q[0], r.q[4]);
    let (ul, ur) = (dot(&l.q), dot(&r.q));
    let (vl, vr) = (ul - w, ur - w);
    // the wave speeds of Einfeldt (1988): Roe averages
    let (sl, sr) = (rl.sqrt(), rr.sqrt());
    let s = 1.0 / (sl + sr);
    let um = (sl * vl + sr * vr) * s;
    let eta = 0.5 * sl * sr * s * s;
    let cm = ((sl * l.c * l.c + sr * r.c * r.c) * s + eta * (vr - vl) * (vr - vl)).sqrt();
    let a = (vl - l.c).min(um - cm);
    let b = (vr + r.c).max(um + cm);
    let side = |s: &Side, v: f64, un: f64| -> Cons {
        let m = s.q[0] * v;
        let p = s.q[4];
        let mut f = [0.0; NV];
        f[0] = m;
        f[1] = m * s.q[1] + p * n[0];
        f[2] = m * s.q[2] + p * n[1];
        f[3] = m * s.q[3] + p * n[2];
        f[4] = m * s.e + p * un;
        for k in FIRST..NV {
            f[k] = m * s.q[k];
        }
        f
    };
    if a >= 0.0 {
        return side(&l, vl, ul);
    }
    if b <= 0.0 {
        return side(&r, vr, ur);
    }
    if strong {
        let (fl, fr) = (side(&l, vl, ul), side(&r, vr, ur));
        let (cl, cr) = (l.cons(), r.cons());
        let d = 1.0 / (b - a);
        return std::array::from_fn(|k| (b * fl[k] - a * fr[k] + a * b * (cr[k] - cl[k])) * d);
    }
    let (ml, mr) = (rl * (a - vl), rr * (b - vr));
    let sm = (pr - pl + ml * vl - mr * vr) / (ml - mr);
    let (s, v, un, mk, sk) = if sm >= 0.0 {
        (&l, vl, ul, ml, a)
    } else {
        (&r, vr, ur, mr, b)
    };
    let ps = s.q[4] + mk * (sm - v);
    // the mass flux of the star state and what it carries
    let m = mk / (sk - sm) * sm;
    let du = sm - v;
    let lab = sm + w;
    let es = s.e + (lab - un) * (lab + s.q[4] / mk);
    let mut f = [0.0; NV];
    f[0] = m;
    f[1] = m * (s.q[1] + du * n[0]) + ps * n[0];
    f[2] = m * (s.q[2] + du * n[1]) + ps * n[1];
    f[3] = m * (s.q[3] + du * n[2]) + ps * n[2];
    f[4] = m * es + ps * lab;
    for k in FIRST..NV {
        f[k] = m * s.q[k];
    }
    f
}

/// The pressure on a wall with the unit normal `n` (out of the gas) that
/// moves with the normal speed `w`: the exact solution of the Riemann
/// problem of a gas with constant γ against its mirror image (Toro 2009,
/// section 4.3).
#[inline(always)]
pub fn wall_pressure(s: &Side, n: [f64; 3], w: f64) -> f64 {
    let (r, p, c) = (s.q[0], s.q[4], s.c);
    let v = s.q[1] * n[0] + s.q[2] * n[1] + s.q[3] * n[2] - w;
    let g = r * c * c / p;
    if v <= 0.0 {
        // the gas moves away: a rarefaction
        let x = 1.0 + 0.5 * (g - 1.0) * v / c;
        if x <= 0.0 {
            0.0
        } else {
            p * x.powf(2.0 * g / (g - 1.0))
        }
    } else {
        // a shock: (p* − p) √(A/(p* + B)) = v
        let (a, b) = (2.0 / ((g + 1.0) * r), (g - 1.0) / (g + 1.0) * p);
        let d = v * v / a;
        // x = p* − p: x² − d x − d (p + B) = 0
        p + 0.5 * (d + (d * d + 4.0 * d * (p + b)).sqrt())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn air(rho: f64, u: [f64; 3], p: f64) -> (Gas, Prim) {
        let g = Gas::constant(1005.0, 287.0);
        let mut q = [0.0; NV];
        q[0] = rho;
        q[1..4].copy_from_slice(&u);
        q[4] = p;
        q[FIRST] = 1.0;
        q[THETA] = 0.3;
        (g, q)
    }

    #[test]
    fn equal_sides_give_the_flux_of_the_state() {
        let (g, q) = air(1.2, [30.0, -4.0, 2.0], 1e5);
        let s = Side::new(&g, q);
        let n = [0.6, 0.8, 0.0];
        for (w, strong) in [(0.0, false), (3.0, false), (-5.0, true)] {
            let f = flux(&s, &s, n, w, strong);
            let un = 30.0 * 0.6 - 4.0 * 0.8;
            let m = 1.2 * (un - w);
            assert!((f[0] - m).abs() < 1e-11 * 400.0);
            assert!((f[1] - (m * 30.0 + 1e5 * 0.6)).abs() < 1e-6);
            assert!((f[4] - (m * s.e + 1e5 * un)).abs() < 1e-4);
            assert!((f[THETA] - 0.3 * m).abs() < 1e-10);
        }
    }

    #[test]
    fn a_contact_that_moves_with_the_face_gives_the_pressure_only() {
        let (g, ql) = air(1.2, [50.0, 0.0, 0.0], 1e5);
        let (_, qr) = air(0.2, [50.0, 0.0, 0.0], 1e5);
        let (l, r) = (Side::new(&g, ql), Side::new(&g, qr));
        let f = flux(&l, &r, [1.0, 0.0, 0.0], 50.0, false);
        assert!(f[0].abs() < 1e-10, "{f:?}");
        assert!((f[1] - 1e5).abs() < 1e-6 && (f[4] - 5e6).abs() < 1e-3);
    }

    #[test]
    fn a_wall_stops_a_shock_as_the_exact_solution() {
        // Mach 5 gas against a wall: the pressure behind the reflected shock
        let (g, q) = air(1.2, [1700.0, 0.0, 0.0], 1e5);
        let s = Side::new(&g, q);
        let p = wall_pressure(&s, [1.0, 0.0, 0.0], 0.0);
        // the jump conditions of that shock: v² = (p* − p)(1/ρ − 1/ρ*)
        let gm = 1005.0 / 718.0;
        let x = p / 1e5;
        let rho = 1.2 * ((gm + 1.0) * x + gm - 1.0) / ((gm - 1.0) * x + gm + 1.0);
        let v = ((p - 1e5) * (1.0 / 1.2 - 1.0 / rho)).sqrt();
        assert!((v - 1700.0).abs() < 1e-6, "{v}");
        // at rest: the pressure of the gas; moving away: less
        let (_, q) = air(1.2, [0.0; 3], 1e5);
        let s = Side::new(&g, q);
        assert_eq!(wall_pressure(&s, [1.0, 0.0, 0.0], 0.0), 1e5);
        assert!(wall_pressure(&s, [1.0, 0.0, 0.0], 5.0) < 1e5);
    }
}
