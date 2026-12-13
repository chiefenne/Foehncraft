//! Optical properties of spherical particles in thermal radiation (fog
//! track C9, D489): the Lorenz–Mie efficiencies of a sphere, the refractive
//! index of liquid water, and the tables of Planck-mean efficiencies that
//! the flow solver looks up per cell. One module for every particle cloud
//! of the radiation (fog droplets now, soot, ash and sprays of the RA track
//! later): a table is made from any complex refractive index n + i k given
//! over the wavelength.
//!
//! - **Mie** ([`mie`]): the algorithm of Bohren & Huffman, *Absorption and
//!   Scattering of Light by Small Particles* (Wiley 1983), appendix A
//!   (BHMIE): the logarithmic derivative D_n(mx) by downward recurrence
//!   from n_max = max(n_stop, |mx|) + 15, n_stop = x + 4 x^(1/3) + 2
//!   (Wiscombe, Appl. Opt. 19 (1980) 1505), the Riccati–Bessel functions
//!   by upward recurrence; Q_ext, Q_sca and the asymmetry factor g from the
//!   series of van de Hulst (BH eqs. 4.61, 4.62).
//! - **Water** ([`water_index`]): the optical constants of liquid water at
//!   25 °C of Hale & Querry, Appl. Opt. 12 (1973) 555, 0.2 to 200 µm
//!   (the public domain copy of the refractiveindex.info database, CC0),
//!   interpolated linearly in log λ (n) and in log λ, log k (k).
//! - **Tables** ([`MieTable`]): per radius and temperature the Planck means
//!   Q̄ = ∫ Q(r, λ) B_λ(T) dλ / ∫ B_λ(T) dλ of the absorption and
//!   scattering efficiencies over 0.2 to 200 µm, and ḡ weighted by
//!   Q_sca B_λ; per radius the extinction efficiency averaged over the green
//!   band 0.50 to 0.60 µm (the visibility, Koschmieder). A cloud of droplets
//!   w_i of radius r_i per m³ has κ = Σ π r_i² Q̄_abs w_i, σ_s =
//!   Σ π r_i² Q̄_sca w_i, g = Σ ḡ π r_i² Q̄_sca w_i / σ_s, β_vis =
//!   Σ π r_i² Q_ext,vis w_i.
//!
//! The Planck mean is the grey description of the particles at the local
//! temperature: they add the same κ and σ_s to every grey gas of a spectral
//! model (as the gas models do with their window), so the particles emit
//! 4 κ σ T⁴ in total.

use anyhow::{Context, Result, bail};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// Format of the table files.
pub const FORMAT: &str = "foehncraft-mie-table-1";

/// Second radiation constant c₂ = h c / k_B (m K).
const C2: f64 = 1.438_776_877e-2;

/// A complex number (only what the Mie series needs).
#[derive(Debug, Clone, Copy, PartialEq)]
struct C {
    re: f64,
    im: f64,
}

impl C {
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
    fn sub(self, o: C) -> C {
        C::new(self.re - o.re, self.im - o.im)
    }
    fn mul(self, o: C) -> C {
        C::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }
    fn scale(self, s: f64) -> C {
        C::new(self.re * s, self.im * s)
    }
    fn div(self, o: C) -> C {
        // Smith's algorithm: no overflow for large components
        if o.re.abs() >= o.im.abs() {
            let r = o.im / o.re;
            let d = o.re + o.im * r;
            C::new((self.re + self.im * r) / d, (self.im - self.re * r) / d)
        } else {
            let r = o.re / o.im;
            let d = o.re * r + o.im;
            C::new((self.re * r + self.im) / d, (self.im * r - self.re) / d)
        }
    }
    fn conj(self) -> C {
        C::new(self.re, -self.im)
    }
    fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
    fn abs(self) -> f64 {
        self.norm2().sqrt()
    }
}

/// The efficiencies of a sphere (cross section over π r²) and its
/// asymmetry factor ⟨cos θ⟩.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct Efficiency {
    /// Extinction.
    pub ext: f64,
    /// Scattering.
    pub sca: f64,
    /// Absorption, Q_ext − Q_sca.
    pub abs: f64,
    /// Asymmetry factor of the scattered light.
    pub g: f64,
}

/// The Lorenz–Mie efficiencies of a homogeneous sphere of size parameter
/// `x` = 2π r/λ and relative refractive index `m` = (n, k), m = n + i k
/// (BHMIE). Below x = 1e-6 the Rayleigh limit.
pub fn mie(x: f64, m: (f64, f64)) -> Efficiency {
    let mc = C::new(m.0, m.1);
    if !x.is_finite() || x <= 0.0 {
        return Efficiency::default();
    }
    if x < 1e-6 {
        // (m² − 1)/(m² + 2)
        let m2 = mc.mul(mc);
        let a = m2.sub(C::new(1.0, 0.0)).div(m2.add(C::new(2.0, 0.0)));
        let sca = 8.0 / 3.0 * x.powi(4) * a.norm2();
        let abs = 4.0 * x * a.im;
        return Efficiency {
            ext: sca + abs,
            sca,
            abs,
            g: 0.0,
        };
    }
    let y = mc.scale(x);
    let nstop = (x + 4.0 * x.cbrt() + 2.0).floor() as usize;
    let nmx = (nstop as f64).max(y.abs()).floor() as usize + 15;
    // D_n(y) by downward recurrence, D_{n−1} = n/y − 1/(D_n + n/y)
    let mut d = vec![C::new(0.0, 0.0); nmx + 1];
    for n in (2..=nmx).rev() {
        let ny = C::new(n as f64, 0.0).div(y);
        d[n - 1] = ny.sub(C::new(1.0, 0.0).div(d[n].add(ny)));
    }
    // ψ_n, χ_n by upward recurrence from ψ₀ = sin x, ψ₋₁ = cos x,
    // χ₀ = cos x, χ₋₁ = −sin x; ξ_n = ψ_n − i χ_n
    let (mut psi0, mut psi1) = (x.cos(), x.sin());
    let (mut chi0, mut chi1) = (-x.sin(), x.cos());
    let mut xi1 = C::new(psi1, -chi1);
    let (mut qext, mut qsca, mut gsum) = (0.0, 0.0, 0.0);
    let (mut a_prev, mut b_prev) = (C::new(0.0, 0.0), C::new(0.0, 0.0));
    for (n, &dn) in d.iter().enumerate().take(nstop + 1).skip(1) {
        let nf = n as f64;
        let psi = (2.0 * nf - 1.0) * psi1 / x - psi0;
        let chi = (2.0 * nf - 1.0) * chi1 / x - chi0;
        let xi = C::new(psi, -chi);
        let nx = C::new(nf / x, 0.0);
        let da = dn.div(mc).add(nx);
        let db = mc.mul(dn).add(nx);
        let a = da
            .scale(psi)
            .sub(C::new(psi1, 0.0))
            .div(da.mul(xi).sub(xi1));
        let b = db
            .scale(psi)
            .sub(C::new(psi1, 0.0))
            .div(db.mul(xi).sub(xi1));
        let w = 2.0 * nf + 1.0;
        qext += w * (a.re + b.re);
        qsca += w * (a.norm2() + b.norm2());
        if n > 1 {
            // the term n − 1 of BH eq. 4.62
            let k = nf - 1.0;
            gsum += k * (k + 2.0) / (k + 1.0) * (a_prev.mul(a.conj()).re + b_prev.mul(b.conj()).re);
        }
        gsum += w / (nf * (nf + 1.0)) * a.mul(b.conj()).re;
        a_prev = a;
        b_prev = b;
        psi0 = psi1;
        psi1 = psi;
        chi0 = chi1;
        chi1 = chi;
        xi1 = C::new(psi1, -chi1);
    }
    let x2 = 2.0 / (x * x);
    let ext = x2 * qext;
    let sca = x2 * qsca;
    let g = if qsca > 0.0 { 2.0 * gsum / qsca } else { 0.0 };
    Efficiency {
        ext,
        sca,
        abs: (ext - sca).max(0.0),
        g,
    }
}

/// Liquid water at 25 °C: wavelength (µm), n, k (Hale & Querry 1973).
pub const WATER_HALE_QUERRY: &[(f64, f64, f64)] = &[
    (2.000000e-01, 1.396, 1.100000e-07),
    (2.250000e-01, 1.373, 4.900000e-08),
    (2.500000e-01, 1.362, 3.350000e-08),
    (2.750000e-01, 1.354, 2.350000e-08),
    (3.000000e-01, 1.349, 1.600000e-08),
    (3.250000e-01, 1.346, 1.080000e-08),
    (3.500000e-01, 1.343, 6.500000e-09),
    (3.750000e-01, 1.341, 3.500000e-09),
    (4.000000e-01, 1.339, 1.860000e-09),
    (4.250000e-01, 1.338, 1.300000e-09),
    (4.500000e-01, 1.337, 1.020000e-09),
    (4.750000e-01, 1.336, 9.350000e-10),
    (5.000000e-01, 1.335, 1.000000e-09),
    (5.250000e-01, 1.334, 1.320000e-09),
    (5.500000e-01, 1.333, 1.960000e-09),
    (5.750000e-01, 1.333, 3.600000e-09),
    (6.000000e-01, 1.332, 1.090000e-08),
    (6.250000e-01, 1.332, 1.390000e-08),
    (6.500000e-01, 1.331, 1.640000e-08),
    (6.750000e-01, 1.331, 2.230000e-08),
    (7.000000e-01, 1.331, 3.350000e-08),
    (7.250000e-01, 1.33, 9.150000e-08),
    (7.500000e-01, 1.33, 1.560000e-07),
    (7.750000e-01, 1.33, 1.480000e-07),
    (8.000000e-01, 1.329, 1.250000e-07),
    (8.250000e-01, 1.329, 1.820000e-07),
    (8.500000e-01, 1.329, 2.930000e-07),
    (8.750000e-01, 1.328, 3.910000e-07),
    (9.000000e-01, 1.328, 4.860000e-07),
    (9.250000e-01, 1.328, 1.060000e-06),
    (9.500000e-01, 1.327, 2.930000e-06),
    (9.750000e-01, 1.327, 3.480000e-06),
    (1.000000e+00, 1.327, 2.890000e-06),
    (1.200000e+00, 1.324, 9.890000e-06),
    (1.400000e+00, 1.321, 1.380000e-04),
    (1.600000e+00, 1.317, 8.550000e-05),
    (1.800000e+00, 1.312, 1.150000e-04),
    (2.000000e+00, 1.306, 1.100000e-03),
    (2.200000e+00, 1.296, 2.890000e-04),
    (2.400000e+00, 1.279, 9.560000e-04),
    (2.600000e+00, 1.242, 3.170000e-03),
    (2.650000e+00, 1.219, 6.700000e-03),
    (2.700000e+00, 1.188, 1.900000e-02),
    (2.750000e+00, 1.157, 5.900000e-02),
    (2.800000e+00, 1.142, 1.150000e-01),
    (2.850000e+00, 1.149, 1.850000e-01),
    (2.900000e+00, 1.201, 2.680000e-01),
    (2.950000e+00, 1.292, 2.980000e-01),
    (3.000000e+00, 1.371, 2.720000e-01),
    (3.050000e+00, 1.426, 2.400000e-01),
    (3.100000e+00, 1.467, 1.920000e-01),
    (3.150000e+00, 1.483, 1.350000e-01),
    (3.200000e+00, 1.478, 9.240000e-02),
    (3.250000e+00, 1.467, 6.100000e-02),
    (3.300000e+00, 1.45, 3.680000e-02),
    (3.350000e+00, 1.432, 2.610000e-02),
    (3.400000e+00, 1.42, 1.950000e-02),
    (3.450000e+00, 1.41, 1.320000e-02),
    (3.500000e+00, 1.4, 9.400000e-03),
    (3.600000e+00, 1.385, 5.150000e-03),
    (3.700000e+00, 1.374, 3.600000e-03),
    (3.800000e+00, 1.364, 3.400000e-03),
    (3.900000e+00, 1.357, 3.800000e-03),
    (4.000000e+00, 1.351, 4.600000e-03),
    (4.100000e+00, 1.346, 5.620000e-03),
    (4.200000e+00, 1.342, 6.880000e-03),
    (4.300000e+00, 1.338, 8.450000e-03),
    (4.400000e+00, 1.334, 1.030000e-02),
    (4.500000e+00, 1.332, 1.340000e-02),
    (4.600000e+00, 1.33, 1.470000e-02),
    (4.700000e+00, 1.33, 1.570000e-02),
    (4.800000e+00, 1.33, 1.500000e-02),
    (4.900000e+00, 1.328, 1.370000e-02),
    (5.000000e+00, 1.325, 1.240000e-02),
    (5.100000e+00, 1.322, 1.110000e-02),
    (5.200000e+00, 1.317, 1.010000e-02),
    (5.300000e+00, 1.312, 9.800000e-03),
    (5.400000e+00, 1.305, 1.030000e-02),
    (5.500000e+00, 1.298, 1.160000e-02),
    (5.600000e+00, 1.289, 1.420000e-02),
    (5.700000e+00, 1.277, 2.030000e-02),
    (5.800000e+00, 1.262, 3.300000e-02),
    (5.900000e+00, 1.248, 6.220000e-02),
    (6.000000e+00, 1.265, 1.070000e-01),
    (6.100000e+00, 1.319, 1.310000e-01),
    (6.200000e+00, 1.363, 8.800000e-02),
    (6.300000e+00, 1.357, 5.700000e-02),
    (6.400000e+00, 1.347, 4.490000e-02),
    (6.500000e+00, 1.339, 3.920000e-02),
    (6.600000e+00, 1.334, 3.560000e-02),
    (6.700000e+00, 1.329, 3.370000e-02),
    (6.800000e+00, 1.324, 3.270000e-02),
    (6.900000e+00, 1.321, 3.220000e-02),
    (7.000000e+00, 1.317, 3.200000e-02),
    (7.100000e+00, 1.314, 3.200000e-02),
    (7.200000e+00, 1.312, 3.210000e-02),
    (7.300000e+00, 1.309, 3.220000e-02),
    (7.400000e+00, 1.307, 3.240000e-02),
    (7.500000e+00, 1.304, 3.260000e-02),
    (7.600000e+00, 1.302, 3.280000e-02),
    (7.700000e+00, 1.299, 3.310000e-02),
    (7.800000e+00, 1.297, 3.350000e-02),
    (7.900000e+00, 1.294, 3.390000e-02),
    (8.000000e+00, 1.291, 3.430000e-02),
    (8.200000e+00, 1.286, 3.510000e-02),
    (8.400000e+00, 1.281, 3.610000e-02),
    (8.600000e+00, 1.275, 3.720000e-02),
    (8.800000e+00, 1.269, 3.850000e-02),
    (9.000000e+00, 1.262, 3.990000e-02),
    (9.200000e+00, 1.255, 4.150000e-02),
    (9.400000e+00, 1.247, 4.330000e-02),
    (9.600000e+00, 1.239, 4.540000e-02),
    (9.800000e+00, 1.229, 4.790000e-02),
    (1.000000e+01, 1.218, 5.080000e-02),
    (1.050000e+01, 1.185, 6.620000e-02),
    (1.100000e+01, 1.153, 9.680000e-02),
    (1.150000e+01, 1.126, 1.420000e-01),
    (1.200000e+01, 1.111, 1.990000e-01),
    (1.250000e+01, 1.123, 2.590000e-01),
    (1.300000e+01, 1.146, 3.050000e-01),
    (1.350000e+01, 1.177, 3.430000e-01),
    (1.400000e+01, 1.21, 3.700000e-01),
    (1.450000e+01, 1.241, 3.880000e-01),
    (1.500000e+01, 1.27, 4.020000e-01),
    (1.550000e+01, 1.297, 4.140000e-01),
    (1.600000e+01, 1.325, 4.220000e-01),
    (1.650000e+01, 1.351, 4.280000e-01),
    (1.700000e+01, 1.376, 4.290000e-01),
    (1.750000e+01, 1.401, 4.290000e-01),
    (1.800000e+01, 1.423, 4.260000e-01),
    (1.850000e+01, 1.443, 4.210000e-01),
    (1.900000e+01, 1.461, 4.140000e-01),
    (1.950000e+01, 1.476, 4.040000e-01),
    (2.000000e+01, 1.48, 3.930000e-01),
    (2.100000e+01, 1.487, 3.820000e-01),
    (2.200000e+01, 1.5, 3.730000e-01),
    (2.300000e+01, 1.511, 3.670000e-01),
    (2.400000e+01, 1.521, 3.610000e-01),
    (2.500000e+01, 1.531, 3.560000e-01),
    (2.600000e+01, 1.539, 3.500000e-01),
    (2.700000e+01, 1.545, 3.440000e-01),
    (2.800000e+01, 1.549, 3.380000e-01),
    (2.900000e+01, 1.551, 3.330000e-01),
    (3.000000e+01, 1.551, 3.280000e-01),
    (3.200000e+01, 1.546, 3.240000e-01),
    (3.400000e+01, 1.536, 3.290000e-01),
    (3.600000e+01, 1.527, 3.430000e-01),
    (3.800000e+01, 1.522, 3.610000e-01),
    (4.000000e+01, 1.519, 3.850000e-01),
    (4.200000e+01, 1.522, 4.090000e-01),
    (4.400000e+01, 1.53, 4.360000e-01),
    (4.600000e+01, 1.541, 4.620000e-01),
    (4.800000e+01, 1.555, 4.880000e-01),
    (5.000000e+01, 1.587, 5.140000e-01),
    (6.000000e+01, 1.703, 5.870000e-01),
    (7.000000e+01, 1.821, 5.760000e-01),
    (8.000000e+01, 1.886, 5.470000e-01),
    (9.000000e+01, 1.924, 5.360000e-01),
    (1.000000e+02, 1.957, 5.320000e-01),
    (1.100000e+02, 1.966, 5.310000e-01),
    (1.200000e+02, 2.004, 5.260000e-01),
    (1.300000e+02, 2.036, 5.140000e-01),
    (1.400000e+02, 2.056, 5.000000e-01),
    (1.500000e+02, 2.069, 4.950000e-01),
    (1.600000e+02, 2.081, 4.960000e-01),
    (1.700000e+02, 2.094, 4.970000e-01),
    (1.800000e+02, 2.107, 4.990000e-01),
    (1.900000e+02, 2.119, 5.010000e-01),
    (2.000000e+02, 2.13, 5.040000e-01),
];

/// The complex refractive index (n, k) of a table of (λ in µm, n, k) at
/// wavelength `lambda` (m): linear in log λ for n, in log λ and log k for
/// k; held at the ends of the table.
pub fn index_of(table: &[(f64, f64, f64)], lambda: f64) -> (f64, f64) {
    let l = lambda * 1e6;
    let first = table[0];
    let last = table[table.len() - 1];
    if l <= first.0 {
        return (first.1, first.2);
    }
    if l >= last.0 {
        return (last.1, last.2);
    }
    let i = table.partition_point(|r| r.0 <= l).max(1);
    let (a, b) = (table[i - 1], table[i]);
    let s = (l.ln() - a.0.ln()) / (b.0.ln() - a.0.ln());
    let n = a.1 + s * (b.1 - a.1);
    let k = if a.2 > 0.0 && b.2 > 0.0 {
        (a.2.ln() + s * (b.2.ln() - a.2.ln())).exp()
    } else {
        a.2 + s * (b.2 - a.2)
    };
    (n, k)
}

/// The refractive index of liquid water at wavelength `lambda` (m).
pub fn water_index(lambda: f64) -> (f64, f64) {
    index_of(WATER_HALE_QUERRY, lambda)
}

/// Planck's spectral emissive power shape λ⁻⁵ / (exp(c₂/λT) − 1) (any
/// constant factor; λ in m).
fn planck_shape(lambda: f64, t: f64) -> f64 {
    let a = C2 / (lambda * t);
    if a > 700.0 {
        return 0.0;
    }
    lambda.powi(-5) / a.exp_m1()
}

/// Per radius: Q_abs, Q_sca and g over the temperatures, and the green
/// Q_ext.
type Row = (Vec<f64>, Vec<f64>, Vec<f64>, f64);

/// A table of the optical efficiencies of a cloud of spheres of one
/// material, per radius and temperature.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MieTable {
    /// [`FORMAT`].
    pub format: String,
    /// The material (`water` for the built-in table).
    pub material: String,
    /// Where the refractive index came from.
    pub provenance: String,
    /// Radii (m), ascending, spaced evenly in log r.
    pub radius: Vec<f64>,
    /// Temperatures of the Planck means (K), ascending.
    pub temperature: Vec<f64>,
    /// Wavelengths of the Planck means: first, last (m) and count, evenly
    /// spaced in log λ.
    pub wavelengths: (f64, f64, usize),
    /// The green band of the visible extinction (m).
    pub visible_band: (f64, f64),
    /// Planck-mean absorption efficiency, `[radius][temperature]`.
    pub q_abs: Vec<Vec<f64>>,
    /// Planck-mean scattering efficiency, `[radius][temperature]`.
    pub q_sca: Vec<Vec<f64>>,
    /// Asymmetry factor weighted by Q_sca B_λ, `[radius][temperature]`.
    pub g: Vec<Vec<f64>>,
    /// Extinction efficiency averaged over the green band, per radius.
    pub q_ext_visible: Vec<f64>,
}

/// Optical coefficients of a particle cloud at one point.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Cloud {
    /// Absorption coefficient (1/m).
    pub absorption: f64,
    /// Scattering coefficient (1/m).
    pub scattering: f64,
    /// Asymmetry factor of the scattering.
    pub asymmetry: f64,
    /// Extinction coefficient of the visible light (1/m).
    pub visible: f64,
}

/// The defaults of a table: radii 1 nm to 100 µm (16 per decade),
/// 200 to 2500 K every 50 K, 0.2 to 200 µm in 300 wavelengths.
pub fn default_grids() -> (Vec<f64>, Vec<f64>, (f64, f64, usize)) {
    let radius = (0..=80)
        .map(|i| 1e-9 * 10f64.powf(i as f64 / 16.0))
        .collect();
    let temperature = (0..=46).map(|i| 200.0 + 50.0 * i as f64).collect();
    (radius, temperature, (0.2e-6, 200e-6, 300))
}

impl MieTable {
    /// The table of a material of refractive index `index(λ)` on the
    /// given grids (radii in m, temperatures in K, wavelengths as in
    /// [`MieTable::wavelengths`]).
    pub fn build(
        material: &str,
        provenance: &str,
        index: impl Fn(f64) -> (f64, f64) + Sync,
        radius: Vec<f64>,
        temperature: Vec<f64>,
        wavelengths: (f64, f64, usize),
    ) -> Result<Self> {
        use rayon::prelude::*;
        let (l0, l1, nl) = wavelengths;
        if !(l0 > 0.0 && l1 > l0 && nl >= 2) {
            bail!("the wavelengths need 0 < first < last and at least 2 of them");
        }
        if radius.is_empty()
            || !radius.windows(2).all(|w| w[0] < w[1])
            || radius[0].is_nan()
            || radius[0] <= 0.0
        {
            bail!("the radii are > 0 and ascending");
        }
        if temperature.is_empty()
            || !temperature.windows(2).all(|w| w[0] < w[1])
            || temperature[0].is_nan()
            || temperature[0] <= 0.0
        {
            bail!("the temperatures are > 0 and ascending");
        }
        let lam: Vec<f64> = (0..nl)
            .map(|i| l0 * (l1 / l0).powf(i as f64 / (nl - 1) as f64))
            .collect();
        let m: Vec<(f64, f64)> = lam.iter().map(|&l| index(l)).collect();
        // trapezoid weights in λ
        let dl: Vec<f64> = (0..nl)
            .map(|i| {
                let a = if i == 0 { lam[0] } else { lam[i - 1] };
                let b = if i + 1 == nl { lam[nl - 1] } else { lam[i + 1] };
                0.5 * (b - a)
            })
            .collect();
        let band = (0.50e-6, 0.60e-6);
        let nb = 21;
        let vis_lam: Vec<f64> = (0..nb)
            .map(|i| band.0 + (band.1 - band.0) * i as f64 / (nb - 1) as f64)
            .collect();
        let rows: Vec<Row> = radius
            .par_iter()
            .map(|&r| {
                let eff: Vec<Efficiency> = lam
                    .iter()
                    .zip(&m)
                    .map(|(&l, &mi)| mie(2.0 * std::f64::consts::PI * r / l, mi))
                    .collect();
                let (mut qa, mut qs, mut gg) = (Vec::new(), Vec::new(), Vec::new());
                for &t in &temperature {
                    let (mut sb, mut sa, mut ss, mut sg) = (0.0, 0.0, 0.0, 0.0);
                    for i in 0..nl {
                        let b = planck_shape(lam[i], t) * dl[i];
                        sb += b;
                        sa += eff[i].abs * b;
                        ss += eff[i].sca * b;
                        sg += eff[i].g * eff[i].sca * b;
                    }
                    qa.push(sa / sb);
                    qs.push(ss / sb);
                    gg.push(if ss > 0.0 { sg / ss } else { 0.0 });
                }
                let vis = vis_lam
                    .iter()
                    .map(|&l| mie(2.0 * std::f64::consts::PI * r / l, index(l)).ext)
                    .sum::<f64>()
                    / nb as f64;
                (qa, qs, gg, vis)
            })
            .collect();
        let mut t = Self {
            format: FORMAT.into(),
            material: material.into(),
            provenance: provenance.into(),
            radius,
            temperature,
            wavelengths,
            visible_band: band,
            q_abs: Vec::new(),
            q_sca: Vec::new(),
            g: Vec::new(),
            q_ext_visible: Vec::new(),
        };
        for (qa, qs, gg, vis) in rows {
            t.q_abs.push(qa);
            t.q_sca.push(qs);
            t.g.push(gg);
            t.q_ext_visible.push(vis);
        }
        Ok(t)
    }

    /// The built-in table of liquid water on the default grids (made once
    /// per process, about a second).
    pub fn water() -> &'static MieTable {
        static T: std::sync::OnceLock<MieTable> = std::sync::OnceLock::new();
        T.get_or_init(|| {
            let (r, t, l) = default_grids();
            MieTable::build(
                "water",
                "Hale & Querry, Appl. Opt. 12 (1973) 555, liquid water at 25 °C",
                water_index,
                r,
                t,
                l,
            )
            .expect("the default grids are valid")
        })
    }

    /// Reads a table (JSON, [`FORMAT`]) and checks its shape.
    pub fn read(path: &Path) -> Result<Self> {
        let s = std::fs::read_to_string(path)
            .with_context(|| format!("cannot read the Mie table {}", path.display()))?;
        let t: MieTable = serde_json::from_str(&s)
            .with_context(|| format!("{} is not a Mie table ({FORMAT})", path.display()))?;
        t.check()?;
        Ok(t)
    }

    /// Writes the table as JSON.
    pub fn write(&self, path: &Path) -> Result<()> {
        std::fs::write(path, serde_json::to_string(self)?)
            .with_context(|| format!("cannot write {}", path.display()))
    }

    /// The shape of the arrays.
    pub fn check(&self) -> Result<()> {
        if self.format != FORMAT {
            bail!("format `{}` is not {FORMAT}", self.format);
        }
        let (nr, nt) = (self.radius.len(), self.temperature.len());
        if nr < 2 || nt < 1 {
            bail!("a Mie table needs at least 2 radii and 1 temperature");
        }
        if !self.radius.windows(2).all(|w| w[0] < w[1])
            || self.radius[0].is_nan()
            || self.radius[0] <= 0.0
        {
            bail!("the radii of a Mie table are > 0 and ascending");
        }
        if !self.temperature.windows(2).all(|w| w[0] < w[1]) {
            bail!("the temperatures of a Mie table are ascending");
        }
        let ok = |a: &Vec<Vec<f64>>| {
            a.len() == nr
                && a.iter()
                    .all(|r| r.len() == nt && r.iter().all(|v| v.is_finite()))
        };
        if !ok(&self.q_abs) || !ok(&self.q_sca) || !ok(&self.g) || self.q_ext_visible.len() != nr {
            bail!("a Mie table has one value per radius and temperature in q_abs, q_sca, g");
        }
        Ok(())
    }

    /// The interpolation weights in the radius: index of the lower node,
    /// its weight, and the Rayleigh scale factors (absorption ∝ r,
    /// scattering ∝ r⁴) below the first radius.
    fn at_radius(&self, r: f64) -> (usize, f64, f64, f64) {
        let rad = &self.radius;
        let n = rad.len();
        if r <= rad[0] {
            let s = (r / rad[0]).max(0.0);
            return (0, 1.0, s, s * s * s * s);
        }
        if r >= rad[n - 1] {
            return (n - 2, 0.0, 1.0, 1.0);
        }
        let i = rad.partition_point(|&x| x <= r).clamp(1, n - 1) - 1;
        let w = 1.0 - (r.ln() - rad[i].ln()) / (rad[i + 1].ln() - rad[i].ln());
        (i, w, 1.0, 1.0)
    }

    fn at_temperature(&self, t: f64) -> (usize, f64) {
        let tt = &self.temperature;
        let n = tt.len();
        if n == 1 || t <= tt[0] {
            return (0, 1.0);
        }
        if t >= tt[n - 1] {
            return (n - 2, 0.0);
        }
        let j = tt.partition_point(|&x| x <= t).clamp(1, n - 1) - 1;
        (j, 1.0 - (t - tt[j]) / (tt[j + 1] - tt[j]))
    }

    /// Planck-mean (Q_abs, Q_sca, g) of radius `r` (m) at temperature `t`
    /// (K): bilinear in log r and T, held at the edges; below the first
    /// radius the Rayleigh laws.
    pub fn planck(&self, r: f64, t: f64) -> (f64, f64, f64) {
        let (i, wi, sa, ss) = self.at_radius(r);
        let (j, wj) = self.at_temperature(t);
        let nt = self.temperature.len();
        let j1 = (j + 1).min(nt - 1);
        let bi = |a: &Vec<Vec<f64>>| {
            let lo = wj * a[i][j] + (1.0 - wj) * a[i][j1];
            let hi = wj * a[i + 1][j] + (1.0 - wj) * a[i + 1][j1];
            wi * lo + (1.0 - wi) * hi
        };
        (bi(&self.q_abs) * sa, bi(&self.q_sca) * ss, bi(&self.g))
    }

    /// Extinction efficiency of the green band at radius `r` (m).
    pub fn visible(&self, r: f64) -> f64 {
        let (i, wi, sa, ss) = self.at_radius(r);
        let q = wi * self.q_ext_visible[i] + (1.0 - wi) * self.q_ext_visible[i + 1];
        // below the table: water hardly absorbs green light, so the
        // extinction is the scattering (∝ r⁴); `sa` only for a cloud that
        // absorbs it
        if sa < 1.0 { q * ss.max(0.0) } else { q }
    }

    /// The coefficients of `n` droplet classes (number per m³ `w`, radius
    /// `r` in m) at temperature `t`.
    pub fn cloud(&self, w: &[f64], r: &[f64], t: f64) -> Cloud {
        let mut c = Cloud::default();
        let mut gs = 0.0;
        for (&wi, &ri) in w.iter().zip(r) {
            if wi.is_nan() || wi <= 0.0 || ri.is_nan() || ri <= 0.0 {
                continue;
            }
            let area = std::f64::consts::PI * ri * ri * wi;
            let (qa, qs, g) = self.planck(ri, t);
            c.absorption += area * qa;
            c.scattering += area * qs;
            gs += area * qs * g;
            c.visible += area * self.visible(ri);
        }
        c.asymmetry = if c.scattering > 0.0 {
            gs / c.scattering
        } else {
            0.0
        };
        c
    }
}

/// The geometric-optics limit of large opaque droplets (r ≫ λ): every
/// droplet absorbs its cross section (Q_abs = 1); the diffracted half of
/// the extinction goes forward and counts as unscattered (Q_sca = 0); the
/// visible extinction is Q_ext = 2.
pub fn geometric_cloud(w: &[f64], r: &[f64]) -> Cloud {
    let mut c = Cloud::default();
    for (&wi, &ri) in w.iter().zip(r) {
        if wi > 0.0 && ri > 0.0 {
            let area = std::f64::consts::PI * ri * ri * wi;
            c.absorption += area;
            c.visible += 2.0 * area;
        }
    }
    c
}

/// Koschmieder's visibility (m) of the extinction `beta` (1/m) of the
/// visible light: the distance at which a black target falls to the
/// contrast threshold 0.02, 3.912/β; `clear` where β is below 3.912/clear.
pub fn visibility(beta: f64, clear: f64) -> f64 {
    if beta * clear > 3.912 {
        3.912 / beta
    } else {
        clear
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn against_an_independent_code() {
        // (x, n, k, Q_ext, Q_sca, g) of miepython 3.4.0 (S. Prahl, MIT
        // licence; an independent implementation of Wiscombe's MIEV0)
        let cases = [
            (
                1.0,
                1.33,
                0.01,
                0.1218217991488653,
                0.09331746953259895,
                0.1851822656728204,
            ),
            (
                5.0,
                1.5,
                0.0,
                3.9278267315833557,
                3.9278267315833557,
                0.7072947840169671,
            ),
            (
                10.0,
                1.5,
                0.0,
                2.881998952075896,
                2.881998952075896,
                0.742912898568678,
            ),
            (
                50.0,
                1.33,
                1e-3,
                1.9973756692133553,
                1.8291077093400403,
                0.8650083073960368,
            ),
            (
                3.0,
                1.2,
                0.27,
                1.7703393632270499,
                0.6155929543815917,
                0.8159070571504006,
            ),
            (
                100.0,
                1.33,
                0.05,
                2.090015390450868,
                1.1014164504302062,
                0.9705516133021949,
            ),
        ];
        for (x, n, k, ext, sca, g) in cases {
            let e = mie(x, (n, k));
            assert!(
                (e.ext / ext - 1.0).abs() < 1e-6,
                "x {x}: Q_ext {} vs {ext}",
                e.ext
            );
            assert!(
                (e.sca / sca - 1.0).abs() < 1e-6,
                "x {x}: Q_sca {} vs {sca}",
                e.sca
            );
            assert!((e.g - g).abs() < 1e-6, "x {x}: g {} vs {g}", e.g);
        }
    }

    #[test]
    fn rayleigh_limit_and_energy() {
        // a small sphere against the Rayleigh laws
        let m = (1.33, 0.01);
        let x = 0.01;
        let e = mie(x, m);
        let mc = C::new(m.0, m.1);
        let m2 = mc.mul(mc);
        let a = m2.sub(C::new(1.0, 0.0)).div(m2.add(C::new(2.0, 0.0)));
        let sca = 8.0 / 3.0 * x.powi(4) * a.norm2();
        let abs = 4.0 * x * a.im;
        assert!((e.sca / sca - 1.0).abs() < 1e-3, "{} {}", e.sca, sca);
        assert!((e.abs / abs - 1.0).abs() < 1e-3, "{} {}", e.abs, abs);
        assert!(e.g.abs() < 1e-3);
        // no absorption without k
        let e = mie(5.0, (1.5, 0.0));
        assert!(e.abs.abs() < 1e-10 * e.ext);
    }

    #[test]
    fn large_spheres_extinguish_twice_their_area() {
        // Q_ext → 2 with the edge term of order x^(−2/3) (van de Hulst)
        let e = mie(2000.0, (1.33, 0.05));
        assert!(
            e.ext > 2.0 && e.ext - 2.0 < 2.5 * 2000f64.powf(-2.0 / 3.0),
            "{}",
            e.ext
        );
        // an absorbing large sphere: absorption about 1 − reflectance
        assert!(e.abs > 0.85 && e.abs < 1.0, "{}", e.abs);
        assert!(e.g > 0.85, "{}", e.g);
    }

    #[test]
    fn water_index_interpolates_the_table() {
        let (n, k) = water_index(0.55e-6);
        assert!((n - 1.333).abs() < 1e-12 && (k - 1.96e-9).abs() < 1e-20);
        let (n, k) = water_index(3.0e-6);
        assert!((n - 1.371).abs() < 1e-12 && (k - 0.272).abs() < 1e-12);
        let (n, _) = water_index(10.5e-6);
        assert!(n > 1.1 && n < 1.3);
    }
}
