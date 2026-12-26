//! The stiffness and the thermal expansion of a plastic with short fibres,
//! from where its fibres point (step 41, stage R4).
//!
//! Three steps, each from the literature:
//!
//! 1. **One direction.** A material whose fibres all point one way is
//!    transversely isotropic. Its five constants come from the equations
//!    of Halpin and Tsai (Halpin & Kardos, *The Halpin-Tsai equations: a
//!    review*, Polymer Engineering and Science 16 (1976) 344):
//!    P/P_m = (1 + ζ η φ)/(1 − η φ), η = (P_f/P_m − 1)/(P_f/P_m + ζ), with
//!    ζ = 2 l/d for the modulus along the fibres, 2 across them, 1 for the
//!    shear along them and (K_m/G_m)/(K_m/G_m + 2) for the shear across
//!    them (K_m the plane-strain bulk modulus of the matrix); Poisson's
//!    ratio along the fibres by the rule of mixtures. Its two expansion
//!    coefficients after Schapery (J. Composite Materials 2 (1968) 380):
//!    α₁ = (E_f α_f φ + E_m α_m (1 − φ))/(E_f φ + E_m (1 − φ)),
//!    α₂ = (1 + ν_f) α_f φ + (1 + ν_m) α_m (1 − φ) − α₁ ν₁₂.
//! 2. **Any orientation.** The stiffness of that material averaged over
//!    the directions of the fibres needs only the second and the fourth
//!    orientation tensor (Advani & Tucker, J. Rheology 31 (1987) 751,
//!    equation 29):
//!    C_ijkl = B₁ a_ijkl + B₂ (a_ij δ_kl + a_kl δ_ij)
//!    + B₃ (a_ik δ_jl + a_il δ_jk + a_jl δ_ik + a_jk δ_il)
//!    + B₄ δ_ij δ_kl + B₅ (δ_ik δ_jl + δ_il δ_jk).
//!
//!    The expansion is the average of C : α, which needs the second tensor
//!    only, taken back through the averaged stiffness (Camacho, Tucker,
//!    Yalvaç & McGee, Polymer Composites 11 (1990) 229).
//! 3. **The fourth tensor** is not carried by the flow solver; it comes
//!    from the second by a closure, the same three as there: quadratic,
//!    linear, and the hybrid of the two (Advani & Tucker, J. Rheology 34
//!    (1990) 367). The quadratic one is exact for fibres that all point one
//!    way, the linear one for fibres that point every way alike, so both
//!    ends are exact with the hybrid.
//!
//! Without fibres (φ = 0) every step gives back the isotropic matrix.

use crate::solid::Anisotropy;

/// How the fourth orientation tensor follows from the second.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Closure {
    /// a_ijkl = a_ij a_kl.
    Quadratic,
    /// Linear in a_ij; exact for fibres without a preferred direction.
    Linear,
    /// Between the two by f = 1 − 27 det a.
    #[default]
    Hybrid,
}

/// The matrix and the fibres of a filled plastic.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Composite {
    /// Young's modulus of the matrix (Pa).
    pub matrix_young: f64,
    /// Poisson's ratio of the matrix.
    pub matrix_poisson: f64,
    /// Linear expansion coefficient of the matrix (1/K).
    pub matrix_expansion: f64,
    /// Young's modulus of the fibres (Pa).
    pub fibre_young: f64,
    /// Poisson's ratio of the fibres.
    pub fibre_poisson: f64,
    /// Linear expansion coefficient of the fibres (1/K).
    pub fibre_expansion: f64,
    /// Volume share of the fibres.
    pub volume_fraction: f64,
    /// Length over diameter of the fibres.
    pub aspect_ratio: f64,
}

/// A material whose fibres all point along the first axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Aligned {
    /// Young's modulus along the fibres (Pa).
    pub e1: f64,
    /// Young's modulus across the fibres (Pa).
    pub e2: f64,
    /// Shear modulus along the fibres (Pa).
    pub g12: f64,
    /// Shear modulus across the fibres (Pa).
    pub g23: f64,
    /// Poisson's ratio: strain across for a strain along.
    pub nu12: f64,
    /// Poisson's ratio in the plane across the fibres.
    pub nu23: f64,
    /// Expansion along the fibres (1/K).
    pub alpha1: f64,
    /// Expansion across the fibres (1/K).
    pub alpha2: f64,
}

fn halpin_tsai(pf: f64, pm: f64, zeta: f64, phi: f64) -> f64 {
    let eta = (pf / pm - 1.0) / (pf / pm + zeta);
    pm * (1.0 + zeta * eta * phi) / (1.0 - eta * phi)
}

impl Composite {
    /// Checks the numbers; the message says what is wrong.
    pub fn check(&self) -> Result<(), String> {
        let positive = [
            ("the Young's modulus of the matrix", self.matrix_young),
            ("the Young's modulus of the fibres", self.fibre_young),
        ];
        for (what, v) in positive {
            if !v.is_finite() || v <= 0.0 {
                return Err(format!("{what} must be positive, not {v}"));
            }
        }
        for (what, v) in [
            ("Poisson's ratio of the matrix", self.matrix_poisson),
            ("Poisson's ratio of the fibres", self.fibre_poisson),
        ] {
            if !v.is_finite() || v <= -1.0 || v >= 0.5 {
                return Err(format!("{what} must lie between -1 and 0.5, not {v}"));
            }
        }
        if !self.volume_fraction.is_finite()
            || self.volume_fraction < 0.0
            || self.volume_fraction >= 1.0
        {
            return Err(format!(
                "the volume share of the fibres must lie in [0, 1), not {}",
                self.volume_fraction
            ));
        }
        if !self.aspect_ratio.is_finite() || self.aspect_ratio < 1.0 {
            return Err(format!(
                "the aspect ratio of the fibres (length over diameter) must be at least 1, not {}",
                self.aspect_ratio
            ));
        }
        if !self.matrix_expansion.is_finite() || !self.fibre_expansion.is_finite() {
            return Err("the expansion coefficients must be finite".into());
        }
        Ok(())
    }

    /// The material with every fibre along the first axis (step 1).
    pub fn aligned(&self) -> Aligned {
        let (em, num, ef, nuf, phi) = (
            self.matrix_young,
            self.matrix_poisson,
            self.fibre_young,
            self.fibre_poisson,
            self.volume_fraction,
        );
        let gm = em / (2.0 * (1.0 + num));
        let gf = ef / (2.0 * (1.0 + nuf));
        // plane-strain bulk modulus of the matrix over its shear modulus
        let km = 1.0 / (1.0 - 2.0 * num);
        let e1 = halpin_tsai(ef, em, 2.0 * self.aspect_ratio, phi);
        let e2 = halpin_tsai(ef, em, 2.0, phi);
        let g12 = halpin_tsai(gf, gm, 1.0, phi);
        let g23 = halpin_tsai(gf, gm, km / (km + 2.0), phi);
        let nu12 = phi * nuf + (1.0 - phi) * num;
        let nu23 = e2 / (2.0 * g23) - 1.0;
        let stiff = ef * phi + em * (1.0 - phi);
        let alpha1 =
            (ef * self.fibre_expansion * phi + em * self.matrix_expansion * (1.0 - phi)) / stiff;
        let alpha2 = (1.0 + nuf) * self.fibre_expansion * phi
            + (1.0 + num) * self.matrix_expansion * (1.0 - phi)
            - alpha1 * nu12;
        Aligned {
            e1,
            e2,
            g12,
            g23,
            nu12,
            nu23,
            alpha1,
            alpha2,
        }
    }
}

impl Aligned {
    /// The stiffnesses C₁₁, C₁₂, C₂₂, C₂₃, C₆₆ (the fibres along 1), or
    /// why the constants are not those of a stable material.
    pub fn stiffness(&self) -> Result<[f64; 5], String> {
        // normal block of the compliance: rows (1, 2, 3)
        let (a, b, c, d) = (
            1.0 / self.e1,
            -self.nu12 / self.e1,
            1.0 / self.e2,
            -self.nu23 / self.e2,
        );
        // inverse of [[a, b, b], [b, c, d], [b, d, c]]
        let det = a * (c * c - d * d) - 2.0 * b * b * (c - d);
        let stable =
            det.is_finite() && det > 0.0 && c > d.abs() && self.g12 > 0.0 && self.g23 > 0.0;
        if !stable {
            return Err(format!(
                "the fibres and the matrix give no stable material (E1 {:.4e}, E2 {:.4e}, ν12 {:.4}, ν23 {:.4})",
                self.e1, self.e2, self.nu12, self.nu23
            ));
        }
        let c11 = (c * c - d * d) / det;
        let c12 = -b * (c - d) / det;
        let c22 = (a * c - b * b) / det;
        let c23 = (b * b - a * d) / det;
        Ok([c11, c12, c22, c23, self.g12])
    }
}

/// The pair of axes of each Voigt entry (xx, yy, zz, xy, yz, zx).
const PAIR: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)];

/// The orientation tensor as a matrix from its six entries (xx, yy, zz,
/// xy, yz, zx), with the trace brought to 1; or why it is none.
pub fn orientation(a: [f64; 6]) -> Result<[[f64; 3]; 3], String> {
    if a.iter().any(|v| !v.is_finite()) {
        return Err("an orientation must be finite".into());
    }
    let trace = a[0] + a[1] + a[2];
    if (trace - 1.0).abs() > 1e-3 {
        return Err(format!(
            "an orientation tensor has the trace 1 (xx + yy + zz), not {trace}"
        ));
    }
    let m = [
        [a[0] / trace, a[3] / trace, a[5] / trace],
        [a[3] / trace, a[1] / trace, a[4] / trace],
        [a[5] / trace, a[4] / trace, a[2] / trace],
    ];
    // positive semi-definite: the leading minors of a + ε I
    let e = 1e-6;
    let (p, q, r) = (m[0][0] + e, m[1][1] + e, m[2][2] + e);
    let m2 = p * q - m[0][1] * m[0][1];
    let m3 = p * (q * r - m[1][2] * m[1][2]) - m[0][1] * (m[0][1] * r - m[1][2] * m[0][2])
        + m[0][2] * (m[0][1] * m[1][2] - q * m[0][2]);
    if p < 0.0 || q < 0.0 || r < 0.0 || m2 < 0.0 || m3 < 0.0 {
        return Err(format!(
            "an orientation tensor has no negative share in any direction; ({}, {}, {}, {}, {}, {}) has one",
            a[0], a[1], a[2], a[3], a[4], a[5]
        ));
    }
    Ok(m)
}

fn det(a: &[[f64; 3]; 3]) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

/// The fourth orientation tensor from the second (step 3).
pub fn fourth(a: &[[f64; 3]; 3], closure: Closure) -> [[[[f64; 3]; 3]; 3]; 3] {
    let k = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
    let f = match closure {
        Closure::Quadratic => 1.0,
        Closure::Linear => 0.0,
        Closure::Hybrid => (1.0 - 27.0 * det(a)).clamp(0.0, 1.0),
    };
    let mut out = [[[[0.0; 3]; 3]; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for l in 0..3 {
                for m in 0..3 {
                    let linear = -(k(i, j) * k(l, m) + k(i, l) * k(j, m) + k(i, m) * k(j, l))
                        / 35.0
                        + (a[i][j] * k(l, m)
                            + a[i][l] * k(j, m)
                            + a[i][m] * k(j, l)
                            + a[l][m] * k(i, j)
                            + a[j][m] * k(i, l)
                            + a[j][l] * k(i, m))
                            / 7.0;
                    out[i][j][l][m] = (1.0 - f) * linear + f * a[i][j] * a[l][m];
                }
            }
        }
    }
    out
}

/// Solves the symmetric 6 × 6 system `d x = b` by elimination with
/// pivoting; `None` for a singular matrix.
pub(crate) fn solve6(d: &[[f64; 6]; 6], b: &[f64; 6]) -> Option<[f64; 6]> {
    let mut a = *d;
    let mut x = *b;
    for c in 0..6 {
        let p = (c..6).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, p);
        x.swap(c, p);
        for r in c + 1..6 {
            let f = a[r][c] / a[c][c];
            for k in c..6 {
                a[r][k] -= f * a[c][k];
            }
            x[r] -= f * x[c];
        }
    }
    for c in (0..6).rev() {
        let s: f64 = (c + 1..6).map(|k| a[c][k] * x[k]).sum();
        x[c] = (x[c] - s) / a[c][c];
    }
    Some(x)
}

/// The elasticity matrix and the expansion coefficients (1/K, Voigt order
/// with engineering shears) of the composite with the orientation `a`
/// (xx, yy, zz, xy, yz, zx) (step 2).
pub fn averaged(
    c: &Composite,
    a: [f64; 6],
    closure: Closure,
) -> Result<([[f64; 6]; 6], [f64; 6]), String> {
    c.check()?;
    let one = c.aligned();
    let [c11, c12, c22, c23, c66] = one.stiffness()?;
    let a2 = orientation(a)?;
    let a4 = fourth(&a2, closure);
    let b1 = c11 + c22 - 2.0 * c12 - 4.0 * c66;
    let b2 = c12 - c23;
    let b3 = c66 + 0.5 * (c23 - c22);
    let b4 = c23;
    let b5 = 0.5 * (c22 - c23);
    let k = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
    let mut d = [[0.0; 6]; 6];
    for (r, &(i, j)) in PAIR.iter().enumerate() {
        for (s, &(l, m)) in PAIR.iter().enumerate() {
            d[r][s] = b1 * a4[i][j][l][m]
                + b2 * (a2[i][j] * k(l, m) + a2[l][m] * k(i, j))
                + b3 * (a2[i][l] * k(j, m)
                    + a2[i][m] * k(j, l)
                    + a2[j][m] * k(i, l)
                    + a2[j][l] * k(i, m))
                + b4 * k(i, j) * k(l, m)
                + b5 * (k(i, l) * k(j, m) + k(i, m) * k(j, l));
        }
    }
    // C : α of the aligned material is (β₁ − β₂) p p + β₂ δ
    let beta1 = c11 * one.alpha1 + 2.0 * c12 * one.alpha2;
    let beta2 = c12 * one.alpha1 + (c22 + c23) * one.alpha2;
    let mut beta = [0.0; 6];
    for (r, &(i, j)) in PAIR.iter().enumerate() {
        beta[r] = (beta1 - beta2) * a2[i][j] + beta2 * k(i, j);
    }
    let alpha = solve6(&d, &beta)
        .ok_or_else(|| "the averaged stiffness of the fibres is singular".to_string())?;
    Ok((d, alpha))
}

/// The law of a solid element: the averaged stiffness, and the expansion
/// over `reference` (the expansion coefficient the thermal strains of the
/// model are formed with; 0: no thermal strain).
pub fn anisotropy(
    c: &Composite,
    a: [f64; 6],
    closure: Closure,
    reference: f64,
) -> Result<Anisotropy, String> {
    let (d, alpha) = averaged(c, a, closure)?;
    let expansion = if reference == 0.0 {
        [0.0; 6]
    } else {
        alpha.map(|v| v / reference)
    };
    Ok(Anisotropy { d, expansion })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solid::{SolidProps, elasticity};

    const GLASS_PA: Composite = Composite {
        matrix_young: 3.0e9,
        matrix_poisson: 0.38,
        matrix_expansion: 8.0e-5,
        fibre_young: 72.0e9,
        fibre_poisson: 0.22,
        fibre_expansion: 5.0e-6,
        volume_fraction: 0.2,
        aspect_ratio: 25.0,
    };

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * a.abs().max(b.abs())
    }

    #[test]
    fn no_fibres_give_the_matrix_back() {
        let c = Composite {
            volume_fraction: 0.0,
            ..GLASS_PA
        };
        let iso = elasticity(&SolidProps {
            young: c.matrix_young,
            poisson: c.matrix_poisson,
            density: 1.0,
        });
        for a in [
            [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.5, 0.3, 0.2, 0.1, 0.0, -0.05],
        ] {
            let (d, alpha) = averaged(&c, a, Closure::Hybrid).unwrap();
            for i in 0..6 {
                for j in 0..6 {
                    assert!(
                        (d[i][j] - iso[i][j]).abs() < 1e-6 * c.matrix_young,
                        "{i} {j}: {} {}",
                        d[i][j],
                        iso[i][j]
                    );
                }
                let e = if i < 3 { c.matrix_expansion } else { 0.0 };
                assert!((alpha[i] - e).abs() < 1e-12, "{i}: {}", alpha[i]);
            }
        }
    }

    #[test]
    fn aligned_fibres_give_the_aligned_material() {
        let one = GLASS_PA.aligned();
        let [c11, c12, c22, c23, c66] = one.stiffness().unwrap();
        // along x
        let (d, alpha) =
            averaged(&GLASS_PA, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], Closure::Hybrid).unwrap();
        let want = [
            (0, 0, c11),
            (0, 1, c12),
            (0, 2, c12),
            (1, 1, c22),
            (2, 2, c22),
            (1, 2, c23),
            (3, 3, c66),
            (5, 5, c66),
            (4, 4, 0.5 * (c22 - c23)),
        ];
        for (i, j, v) in want {
            assert!(close(d[i][j], v, 1e-12), "{i} {j}: {} {v}", d[i][j]);
            assert!(close(d[j][i], v, 1e-12));
        }
        assert!(close(alpha[0], one.alpha1, 1e-10) && close(alpha[1], one.alpha2, 1e-10));
        assert!(close(alpha[2], one.alpha2, 1e-10));
        // stiffer and less expanding along the fibres than across
        assert!(
            one.e1 > 2.0 * one.e2 && one.alpha1 < 0.5 * one.alpha2,
            "{one:?}"
        );
        // along y: the same numbers with the axes exchanged
        let (dy, ay) = averaged(
            &GLASS_PA,
            [0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            Closure::Quadratic,
        )
        .unwrap();
        assert!(close(dy[1][1], c11, 1e-12) && close(dy[0][0], c22, 1e-12));
        assert!(close(dy[4][4], c66, 1e-12) && close(dy[5][5], 0.5 * (c22 - c23), 1e-12));
        assert!(close(ay[1], one.alpha1, 1e-10) && close(ay[0], one.alpha2, 1e-10));
    }

    #[test]
    fn fibres_every_way_give_an_isotropic_material() {
        let third = 1.0 / 3.0;
        let (d, alpha) = averaged(
            &GLASS_PA,
            [third, third, third, 0.0, 0.0, 0.0],
            Closure::Hybrid,
        )
        .unwrap();
        // isotropic: C11 − C12 = 2 C44, all three axes alike, no coupling
        assert!(close(d[0][0], d[1][1], 1e-12) && close(d[1][1], d[2][2], 1e-12));
        assert!(close(d[0][1], d[1][2], 1e-12) && close(d[0][1], d[0][2], 1e-12));
        assert!(close(d[0][0] - d[0][1], 2.0 * d[3][3], 1e-12));
        assert!(close(d[3][3], d[4][4], 1e-12) && close(d[3][3], d[5][5], 1e-12));
        for row in &d[..3] {
            for v in &row[3..] {
                assert!(v.abs() < 1e-3);
            }
        }
        assert!(close(alpha[0], alpha[1], 1e-12) && close(alpha[1], alpha[2], 1e-12));
        assert!(alpha[3].abs() < 1e-18);
        // the mean of the aligned stiffness C1111 over all directions,
        // ⟨p₁⁴⟩ = 1/5, ⟨p₁² p₂²⟩ = 1/15:
        // (3 C11 + 4 C12 + 8 C22 + 8 C66)/15
        let [c11, c12, c22, c23, c66] = GLASS_PA.aligned().stiffness().unwrap();
        let mean = (3.0 * c11 + 4.0 * c12 + 8.0 * c22 + 8.0 * c66) / 15.0;
        let _ = c23;
        assert!(close(d[0][0], mean, 1e-12), "{} {mean}", d[0][0]);
        // between the two aligned moduli
        let young = d[3][3] * (3.0 * d[0][1] + 2.0 * d[3][3]) / (d[0][1] + d[3][3]);
        let one = GLASS_PA.aligned();
        assert!(young > one.e2 && young < one.e1, "{young}");
    }

    #[test]
    fn a_turned_orientation_turns_the_stiffness() {
        // fibres along the diagonal of x and y: the modulus along that
        // diagonal is the one along the fibres
        let (d, alpha) =
            averaged(&GLASS_PA, [0.5, 0.5, 0.0, 0.5, 0.0, 0.0], Closure::Hybrid).unwrap();
        let one = GLASS_PA.aligned();
        // uniaxial stress along the diagonal n = (1, 1, 0)/√2: strain
        // along it is σ/E1
        let s = [0.5, 0.5, 0.0, 0.5, 0.0, 0.0];
        let e = solve6(&d, &s).unwrap();
        // ε_nn = n·ε·n = (εxx + εyy)/2 + γxy/2
        let enn = 0.5 * (e[0] + e[1]) + 0.5 * e[3];
        assert!(close(1.0 / enn, one.e1, 1e-10), "{} {}", 1.0 / enn, one.e1);
        // expansion along the diagonal and across it
        let ann = 0.5 * (alpha[0] + alpha[1]) + 0.5 * alpha[3];
        let att = 0.5 * (alpha[0] + alpha[1]) - 0.5 * alpha[3];
        assert!(close(ann, one.alpha1, 1e-9) && close(att, one.alpha2, 1e-9));
    }

    #[test]
    fn numbers_that_are_no_material_are_refused() {
        let bad = [
            Composite {
                volume_fraction: 1.0,
                ..GLASS_PA
            },
            Composite {
                aspect_ratio: 0.5,
                ..GLASS_PA
            },
            Composite {
                matrix_poisson: 0.5,
                ..GLASS_PA
            },
            Composite {
                fibre_young: 0.0,
                ..GLASS_PA
            },
        ];
        for c in bad {
            assert!(averaged(&c, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], Closure::Hybrid).is_err());
        }
        // trace not 1, and a negative share
        assert!(averaged(&GLASS_PA, [0.5, 0.2, 0.2, 0.0, 0.0, 0.0], Closure::Hybrid).is_err());
        assert!(averaged(&GLASS_PA, [1.2, -0.2, 0.0, 0.0, 0.0, 0.0], Closure::Hybrid).is_err());
        assert!(averaged(&GLASS_PA, [0.5, 0.5, 0.0, 0.8, 0.0, 0.0], Closure::Hybrid).is_err());
    }
}
