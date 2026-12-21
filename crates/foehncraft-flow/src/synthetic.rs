//! Synthetic turbulence at velocity inlets (step 37, LES4):
//! `[[synthetic_inflow]]`.
//!
//! ```toml
//! [[synthetic_inflow]]
//! boundary = "xmin"                       # a velocity inlet
//! reynolds_stress = [0.01, 0.005, 0.005, 0.0, 0.0, 0.0]   # uu vv ww uv uw vw (m²/s²)
//! length_scale = 0.1                      # σ (m)
//! method = "divergence-free"              # divergence-free (default) | sem
//! seed = 2026
//! ```
//!
//! Every time step the velocity of the inlet faces is the set velocity U
//! plus a fluctuation u' made by eddies that ride through a box around the
//! inlet plane with the mean normal speed of the inlet (Taylor's frozen
//! turbulence). The box is the bounding box of the inlet faces widened by
//! σ on every side, 2σ thick along the inlet normal; it holds
//! N = max(`eddies`, ⌈V_B/σ³⌉) eddies. An eddy that leaves the box
//! downstream re-enters upstream at a new transverse position with new
//! signs. Positions and signs are a function of the time alone (a hash of
//! the seed, the eddy and the number of passages), so a repeated step and
//! a restart see the same eddies. On ranks (LES6) every rank builds the
//! eddies of the whole inlet from the whole mesh and keeps the inlet faces
//! of its part ([`Faces::on_ranks`]), so a face gets the velocity of one
//! rank.
//!
//! - `sem`: the synthetic-eddy method of Jarrin, Benhamadouche, Laurence
//!   & Prosser (Int. J. Heat Fluid Flow 27, 585–593 (2006)):
//!   u*_j = N^{-1/2} Σ_k ε_j^k f_σ(x − x_k), f_σ(r) = √(V_B/σ³) Π_d f(r_d/σ),
//!   the tent f(ξ) = √(3/2)(1 − |ξ|), signs ε = ±1; u' = a u* with a the
//!   Cholesky factor of the Reynolds stresses R = a aᵀ. Not divergence
//!   free: the pressure answers the inflow with a noise of its own.
//! - `divergence-free` (default): the fluctuation as the curl of a vector
//!   potential of the same eddies, u* = ∇ × Ψ, Ψ = c N^{-1/2} Σ_k ε^k φ(|x − x_k|/σ),
//!   φ(ρ) = (1 − ρ²)² for ρ < 1, so u* = c N^{-1/2} Σ_k ∇φ_k × ε^k, with c
//!   chosen for ⟨u*_i²⟩ = 1 (c² = V_B 315/(256 π σ ... ) below); u' = a u*
//!   as for `sem`. The field u* is divergence free; u' is for isotropic R
//!   (a ∝ I) and nearly so for mild anisotropy. This is our construction
//!   in the family of the divergence-free eddy methods; the anisotropic
//!   form of Poletto, Craft & Revell (Flow Turb. Combust. 91, 519–539
//!   (2013)) is not in yet.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// The method of the fluctuations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum SyntheticMethod {
    /// The curl of a vector potential of the eddies.
    #[default]
    DivergenceFree,
    /// The synthetic-eddy method of Jarrin et al. (2006).
    Sem,
}

/// `[[synthetic_inflow]]`.
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SyntheticSection {
    /// The velocity inlet.
    pub boundary: String,
    /// The Reynolds stresses uu, vv, ww, uv, uw, vw (m²/s²).
    pub reynolds_stress: [f64; 6],
    /// The eddy size σ (m).
    pub length_scale: f64,
    /// `divergence-free` (default) or `sem`.
    #[serde(default)]
    pub method: SyntheticMethod,
    /// The least number of eddies (default: V_B/σ³).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eddies: Option<usize>,
    /// The seed of the eddies.
    #[serde(default = "default_seed")]
    pub seed: u64,
}

fn default_seed() -> u64 {
    2026
}

fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::LES_SYNTHETIC, msg).key(key))
}

/// The Cholesky factor a (lower) of R = [uu vv ww uv uw vw].
pub fn cholesky(r: &[f64; 6]) -> Option<[[f64; 3]; 3]> {
    let m = [[r[0], r[3], r[4]], [r[3], r[1], r[5]], [r[4], r[5], r[2]]];
    let mut a = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..=i {
            let mut s = m[i][j];
            s -= (0..j).map(|k| a[i][k] * a[j][k]).sum::<f64>();
            if i == j {
                if s < 0.0 {
                    return None;
                }
                a[i][i] = s.sqrt();
            } else if a[j][j] > 0.0 {
                a[i][j] = s / a[j][j];
            } else if s.abs() > 1e-300 {
                return None;
            }
        }
    }
    Some(a)
}

/// Checks `[[synthetic_inflow]]` of a flow case (LES002).
pub fn validate(case: &FlowCase) -> Result<()> {
    for (i, s) in case.synthetic_inflow.iter().enumerate() {
        let key = format!("synthetic_inflow[{i}]");
        if case.time.is_none() {
            return Err(bad(&key, "synthetic inflow needs a transient case"));
        }
        if case.run.ranks.iter().any(|&r| r > 1) {
            return Err(bad(
                &key,
                "the check of [run] ranks does not apply synthetic inflow; run the case on \
                 ranks with [run] rank_count (foehn flow --ranks N)",
            ));
        }
        match case.boundary.get(&s.boundary) {
            Some(crate::bc::BoundaryCondition::VelocityInlet { .. }) => {}
            _ => {
                return Err(bad(
                    &format!("{key}.boundary"),
                    format!("`{}` must be a velocity inlet", s.boundary),
                ));
            }
        }
        if !(s.length_scale > 0.0 && s.length_scale.is_finite()) {
            return Err(bad(
                &format!("{key}.length_scale"),
                "must be a length > 0 (m)",
            ));
        }
        if s.reynolds_stress.iter().any(|x| !x.is_finite())
            || cholesky(&s.reynolds_stress).is_none()
        {
            return Err(bad(
                &format!("{key}.reynolds_stress"),
                "must be a positive semi-definite tensor (uu, vv, ww ≥ 0 and realizable shear stresses)",
            ));
        }
        if case
            .synthetic_inflow
            .iter()
            .filter(|o| o.boundary == s.boundary)
            .count()
            > 1
        {
            return Err(bad(
                &key,
                format!("`{}` has two synthetic inflows", s.boundary),
            ));
        }
    }
    Ok(())
}

/// A hash of three integers to [0, 1) (splitmix64).
fn unit(seed: u64, k: u64, m: u64, slot: u64) -> f64 {
    let mut z = seed
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add(k.wrapping_mul(0xBF58_476D_1CE4_E5B9))
        .wrapping_add(m.wrapping_mul(0x94D0_49BB_1331_11EB))
        .wrapping_add(slot.wrapping_mul(0x2545_F491_4F6C_DD1D));
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 53) as f64
}

/// The eddies of one inlet.
#[derive(Debug, Clone)]
pub struct Inlet {
    section: SyntheticSection,
    /// Boundary face index (from 0 at the first boundary face) and face
    /// centroid of each inlet face.
    faces: Vec<(usize, [f64; 3])>,
    /// The set velocity of each inlet face.
    base: Vec<[f64; 3]>,
    /// Inward unit normal and two tangents.
    frame: [[f64; 3]; 3],
    /// The box in the inlet frame: lower and upper transverse coordinates
    /// (t1, t2) and the plane coordinate s of the inlet.
    lo: [f64; 2],
    hi: [f64; 2],
    s0: f64,
    origin: [f64; 3],
    speed: f64,
    n: usize,
    volume: f64,
    a: [[f64; 3]; 3],
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl Inlet {
    /// The eddies of `s` on the faces of its boundary; `ub` is the set
    /// boundary velocity per boundary face.
    pub fn new(
        s: &SyntheticSection,
        mesh: &foehncraft_mesh::Mesh,
        geo: &foehncraft_mesh::Geometry,
        ub: &[Vec<f64>; 3],
    ) -> Result<Self> {
        let ni = mesh.n_interior_faces();
        let p = mesh
            .boundaries
            .iter()
            .find(|b| b.name == s.boundary)
            .ok_or_else(|| {
                bad(
                    "synthetic_inflow.boundary",
                    format!("no boundary `{}`", s.boundary),
                )
            })?;
        let mut faces = Vec::new();
        let mut base = Vec::new();
        let (mut sn, mut area, mut un) = ([0.0; 3], 0.0, 0.0);
        for f in p.range() {
            let fb = f - ni;
            let x = geo.face_centroid[f];
            faces.push((fb, x));
            let u = [ub[0][fb], ub[1][fb], ub[2][fb]];
            base.push(u);
            let sa = geo.face_area[f];
            let a = (sa[0] * sa[0] + sa[1] * sa[1] + sa[2] * sa[2]).sqrt();
            for d in 0..3 {
                sn[d] -= sa[d];
            }
            area += a;
            // (the face normal points out of the domain)
            un -= dot(u, sa);
        }
        let nn = (dot(sn, sn)).sqrt();
        if faces.is_empty() || nn <= 0.0 || area <= 0.0 {
            return Err(bad(
                "synthetic_inflow.boundary",
                format!("`{}` has no faces", s.boundary),
            ));
        }
        let n = [sn[0] / nn, sn[1] / nn, sn[2] / nn];
        let speed = un / area;
        if speed <= 0.0 {
            return Err(bad(
                "synthetic_inflow.boundary",
                format!(
                    "`{}`: the set velocity must flow into the domain",
                    s.boundary
                ),
            ));
        }
        let pick = if n[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let t1 = {
            let c = cross(n, pick);
            let l = dot(c, c).sqrt();
            [c[0] / l, c[1] / l, c[2] / l]
        };
        let t2 = cross(n, t1);
        let origin = faces[0].1;
        let sig = s.length_scale;
        let (mut lo, mut hi, mut s0) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2], 0.0);
        for (_, x) in &faces {
            let r = [x[0] - origin[0], x[1] - origin[1], x[2] - origin[2]];
            let (a, b) = (dot(r, t1), dot(r, t2));
            lo = [lo[0].min(a), lo[1].min(b)];
            hi = [hi[0].max(a), hi[1].max(b)];
            s0 += dot(r, n);
        }
        s0 /= faces.len() as f64;
        lo = [lo[0] - sig, lo[1] - sig];
        hi = [hi[0] + sig, hi[1] + sig];
        let volume = (hi[0] - lo[0]) * (hi[1] - lo[1]) * 2.0 * sig;
        let need = (volume / (sig * sig * sig)).ceil() as usize;
        let n_eddies = s.eddies.unwrap_or(0).max(need).max(1);
        let a = cholesky(&s.reynolds_stress).ok_or_else(|| {
            bad(
                "synthetic_inflow.reynolds_stress",
                "not positive semi-definite",
            )
        })?;
        Ok(Self {
            section: s.clone(),
            faces,
            base,
            frame: [n, t1, t2],
            lo,
            hi,
            s0,
            origin,
            speed,
            n: n_eddies,
            volume,
            a,
        })
    }

    /// The eddies at time `t`: centre (in the global frame) and signs.
    fn eddies(&self, t: f64) -> Vec<([f64; 3], [f64; 3])> {
        let sig = self.section.length_scale;
        let len = 2.0 * sig;
        let [n, t1, t2] = self.frame;
        (0..self.n)
            .map(|k| {
                let k = k as u64;
                let seed = self.section.seed;
                // the start position along the normal, convected
                let s_start = unit(seed, k, u64::MAX, 0) * len;
                let travelled = s_start + self.speed * t;
                let m = (travelled / len).floor();
                let s = travelled - m * len;
                let m = m as i64 as u64;
                let a = self.lo[0] + unit(seed, k, m, 1) * (self.hi[0] - self.lo[0]);
                let b = self.lo[1] + unit(seed, k, m, 2) * (self.hi[1] - self.lo[1]);
                // s from −σ (upstream) to +σ (downstream of the plane)
                let sn = self.s0 - sig + s;
                let x = [
                    self.origin[0] + sn * n[0] + a * t1[0] + b * t2[0],
                    self.origin[1] + sn * n[1] + a * t1[1] + b * t2[1],
                    self.origin[2] + sn * n[2] + a * t1[2] + b * t2[2],
                ];
                let sign = |slot| {
                    if unit(seed, k, m, slot) < 0.5 {
                        -1.0
                    } else {
                        1.0
                    }
                };
                (x, [sign(3), sign(4), sign(5)])
            })
            .collect()
    }

    /// The norm of u* over √N: ⟨u*²⟩ = 1 with SEM √(V_B/σ³); the vector
    /// potential c² = V_B/((2/3) 4π σ ∫₀¹ φ'² ρ² dρ), ∫ = 128/315.
    fn norm(&self) -> f64 {
        let sig = self.section.length_scale;
        let inv = 1.0 / (self.n as f64).sqrt();
        let c_sem = (self.volume / (sig * sig * sig)).sqrt();
        let c_df =
            (self.volume / (2.0 / 3.0 * 4.0 * std::f64::consts::PI * sig * 128.0 / 315.0)).sqrt();
        let c = match self.section.method {
            SyntheticMethod::Sem => c_sem,
            SyntheticMethod::DivergenceFree => c_df,
        };
        c * inv
    }

    /// The fluctuation u' at every inlet face at time `t` (on the host: the
    /// first update of a run and the checks; the time steps run the same
    /// arithmetic in the kernel `synthetic_inflow`, GPU plan G6).
    pub fn fluctuations(&self, t: f64) -> Vec<[f64; 3]> {
        let sig = self.section.length_scale;
        let eddies = self.eddies(t);
        let tent = |xi: f64| {
            let a = xi.abs();
            if a < 1.0 {
                (1.5f64).sqrt() * (1.0 - a)
            } else {
                0.0
            }
        };
        let c = self.norm();
        self.faces
            .iter()
            .map(|(_, x)| {
                let mut us = [0.0; 3];
                for (xk, e) in &eddies {
                    let r = [x[0] - xk[0], x[1] - xk[1], x[2] - xk[2]];
                    match self.section.method {
                        SyntheticMethod::Sem => {
                            let f = tent(r[0] / sig) * tent(r[1] / sig) * tent(r[2] / sig);
                            if f != 0.0 {
                                for d in 0..3 {
                                    us[d] += e[d] * f;
                                }
                            }
                        }
                        SyntheticMethod::DivergenceFree => {
                            let rho2 = dot(r, r) / (sig * sig);
                            if rho2 < 1.0 {
                                // ∇φ = −4 (1 − ρ²) r/σ²
                                let g = -4.0 * (1.0 - rho2) / (sig * sig);
                                let grad = [g * r[0], g * r[1], g * r[2]];
                                let c = cross(grad, *e);
                                for d in 0..3 {
                                    us[d] += c[d];
                                }
                            }
                        }
                    }
                }
                let us = [us[0] * c, us[1] * c, us[2] * c];
                let a = &self.a;
                [
                    a[0][0] * us[0],
                    a[1][0] * us[0] + a[1][1] * us[1],
                    a[2][0] * us[0] + a[2][1] * us[1] + a[2][2] * us[2],
                ]
            })
            .collect()
    }

    /// The inlet faces on the device (GPU plan G6); returns their slot.
    fn on_device(&self, dev: &mut dyn crate::device::FlowDevice) -> Result<usize> {
        let faces: Vec<u32> = self.faces.iter().map(|(fb, _)| *fb as u32).collect();
        let part = |v: &dyn Fn(usize) -> [f64; 3]| -> [Vec<f64>; 3] {
            let mut out: [Vec<f64>; 3] = Default::default();
            for k in 0..self.faces.len() {
                let p = v(k);
                for d in 0..3 {
                    out[d].push(p[d]);
                }
            }
            out
        };
        let x = part(&|k| self.faces[k].1);
        let base = part(&|k| self.base[k]);
        let a = &self.a;
        dev.synthetic_setup(&crate::device::SyntheticInlet {
            faces: &faces,
            x: &x,
            base: &base,
            divergence_free: self.section.method == SyntheticMethod::DivergenceFree,
            sigma: self.section.length_scale,
            eddies: self.n,
            a: [a[0][0], a[1][0], a[1][1], a[2][0], a[2][1], a[2][2]],
        })
    }

    /// U + u'(t) of the inlet faces computed on the device (slot `slot`)
    /// and written into its set boundary velocity `set`; the same values
    /// into the host copy `ub`.
    fn apply_on_device(
        &self,
        dev: &mut dyn crate::device::FlowDevice,
        slot: usize,
        set: crate::device::Buf3,
        ub: &mut [Vec<f64>; 3],
        t: f64,
    ) -> Result<()> {
        let mut eddies = Vec::with_capacity(6 * self.n);
        for (x, e) in self.eddies(t) {
            eddies.extend(x);
            eddies.extend(e);
        }
        let v = dev.synthetic_inflow(slot, &eddies, self.norm(), set)?;
        for (k, (fb, _)) in self.faces.iter().enumerate() {
            for (u, v) in ub.iter_mut().zip(&v) {
                if let (Some(u), Some(v)) = (u.get_mut(*fb), v.get(k)) {
                    *u = *v;
                }
            }
        }
        Ok(())
    }

    /// Writes U + u'(t) into the boundary velocity `ub`.
    pub fn apply(&self, ub: &mut [Vec<f64>; 3], t: f64) {
        let du = self.fluctuations(t);
        for (((fb, _), b), d) in self.faces.iter().zip(&self.base).zip(du) {
            for i in 0..3 {
                ub[i][*fb] = b[i] + d[i];
            }
        }
    }
}

/// The synthetic inflows of a run: the boundary velocity of the start
/// (all faces) with the fluctuations of each inlet written on top.
pub struct Faces {
    inlets: Vec<Inlet>,
    ub: [Vec<f64>; 3],
}

impl Faces {
    /// The inlets of `case`; `None` without `[[synthetic_inflow]]`.
    /// `time_dependent_boundaries` refuses inlets whose set velocity
    /// changes in time (the fluctuations ride on the start values).
    pub fn new(
        case: &FlowCase,
        mesh: &foehncraft_mesh::Mesh,
        geo: &foehncraft_mesh::Geometry,
        ub: &[Vec<f64>; 3],
        time_dependent_boundaries: bool,
    ) -> Result<Option<Self>> {
        if case.synthetic_inflow.is_empty() {
            return Ok(None);
        }
        if time_dependent_boundaries {
            return Err(bad(
                "synthetic_inflow",
                "synthetic inflow needs boundary values that do not change in time",
            ));
        }
        let inlets = case
            .synthetic_inflow
            .iter()
            .map(|s| Inlet::new(s, mesh, geo, ub))
            .collect::<Result<Vec<_>>>()?;
        Ok(Some(Self {
            inlets,
            ub: ub.clone(),
        }))
    }

    /// The inlets of `case` on one rank's part of a run on ranks (LES6):
    /// the eddies of the whole inlet, from the whole mesh `mesh`, `geo` and
    /// its set boundary velocity `ub_global`, so that every inlet face gets
    /// bitwise the velocity of one rank; `ub` is the set boundary velocity
    /// of the part and `faces` maps its boundary faces to those of the
    /// whole mesh (local, global).
    pub fn on_ranks(
        case: &FlowCase,
        mesh: &foehncraft_mesh::Mesh,
        geo: &foehncraft_mesh::Geometry,
        ub_global: &[Vec<f64>; 3],
        ub: &[Vec<f64>; 3],
        faces: &[(usize, usize)],
        time_dependent_boundaries: bool,
    ) -> Result<Option<Self>> {
        let Some(mut whole) = Self::new(case, mesh, geo, ub_global, time_dependent_boundaries)?
        else {
            return Ok(None);
        };
        let mut local = vec![usize::MAX; ub_global[0].len()];
        for &(l, g) in faces {
            if let Some(x) = local.get_mut(g) {
                *x = l;
            }
        }
        for inlet in &mut whole.inlets {
            let mut kept = Vec::new();
            let mut base = Vec::new();
            for (&(fb, x), b) in inlet.faces.iter().zip(&inlet.base) {
                let l = local.get(fb).copied().unwrap_or(usize::MAX);
                if l != usize::MAX {
                    kept.push((l, x));
                    base.push(*b);
                }
            }
            inlet.faces = kept;
            inlet.base = base;
        }
        whole.ub = ub.clone();
        Ok(Some(whole))
    }

    /// The number of eddies of each inlet.
    pub fn eddies(&self) -> Vec<(String, usize)> {
        self.inlets
            .iter()
            .map(|i| (i.section.boundary.clone(), i.n))
            .collect()
    }

    /// Sets U + u'(t) on the inlet faces. The first update of a flow
    /// solver uploads the whole set boundary velocity; after it the
    /// fluctuations are summed on the device (kernel `synthetic_inflow`,
    /// GPU plan G6), which writes the inlet faces alone: the eddies go up,
    /// the new values of the inlet faces come back for the host's copy.
    /// Whenever something else has set the boundary velocity in between,
    /// and on a deforming mesh (whose walls take the grid velocity of the
    /// step), the whole array is uploaded as before.
    pub fn update(&mut self, fl: &mut crate::simplec::Flow, t: f64) -> Result<()> {
        let slots = match &fl.synthetic {
            Some((slots, uploads)) if *uploads == fl.ub_uploads && fl.grid.is_none() => {
                Some(slots.clone())
            }
            _ => None,
        };
        let Some(slots) = slots else {
            for i in &self.inlets {
                i.apply(&mut self.ub, t);
            }
            fl.set_boundary_velocity(&self.ub)?;
            let slots = match fl.synthetic.take() {
                Some((slots, _)) => slots,
                None => self
                    .inlets
                    .iter()
                    .map(|i| i.on_device(fl.dev.as_mut()))
                    .collect::<Result<Vec<_>>>()?,
            };
            fl.synthetic = Some((slots, fl.ub_uploads));
            return Ok(());
        };
        let set = fl.f.ub_set;
        for (i, slot) in self.inlets.iter().zip(slots) {
            i.apply_on_device(fl.dev.as_mut(), slot, set, &mut self.ub, t)?;
        }
        fl.boundary_velocity_on_device(&self.ub)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cholesky_of_a_stress() {
        let a = cholesky(&[4.0, 2.0, 1.0, 1.0, 0.0, 0.0]).unwrap();
        // a aᵀ = R
        let r01 = a[1][0] * a[0][0];
        let r11 = a[1][0] * a[1][0] + a[1][1] * a[1][1];
        assert!((r01 - 1.0).abs() < 1e-12 && (r11 - 2.0).abs() < 1e-12);
        assert!(cholesky(&[1.0, 1.0, 1.0, 2.0, 0.0, 0.0]).is_none());
    }

    #[test]
    fn the_hash_is_uniform_enough() {
        let m: f64 = (0..10_000).map(|k| unit(7, k, 3, 1)).sum::<f64>() / 10_000.0;
        assert!((m - 0.5).abs() < 0.02, "{m}");
    }

    /// A flat inlet plane: the sampled ⟨u'_i u'_j⟩ of both methods are
    /// the set stresses within the sampling error.
    #[test]
    fn the_stresses_are_the_set_ones() {
        for method in [SyntheticMethod::Sem, SyntheticMethod::DivergenceFree] {
            let section = SyntheticSection {
                boundary: "in".into(),
                reynolds_stress: [0.04, 0.02, 0.01, 0.01, 0.0, 0.0],
                length_scale: 0.1,
                method,
                eddies: None,
                seed: 7,
            };
            // a 1 x 1 inlet at x = 0, normal +x, faces on a 5 x 5 grid
            let mut faces = Vec::new();
            for i in 0..5 {
                for j in 0..5 {
                    faces.push((
                        faces.len(),
                        [0.0, 0.3 + 0.1 * i as f64, 0.3 + 0.1 * j as f64],
                    ));
                }
            }
            let (lo, hi) = ([-0.1, -0.1], [1.1, 1.1]);
            let volume = 1.2 * 1.2 * 0.2;
            let inlet = Inlet {
                section: section.clone(),
                base: vec![[1.0, 0.0, 0.0]; faces.len()],
                faces,
                frame: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                lo,
                hi,
                s0: 0.0,
                origin: [0.0; 3],
                speed: 1.0,
                n: (volume / 1e-3_f64).ceil() as usize,
                volume,
                a: cholesky(&section.reynolds_stress).unwrap(),
            };
            let mut r = [0.0; 6];
            let mut m = [0.0; 3];
            let mut count = 0.0;
            for step in 0..4000 {
                for u in inlet.fluctuations(step as f64 * 0.05) {
                    for d in 0..3 {
                        m[d] += u[d];
                    }
                    r[0] += u[0] * u[0];
                    r[1] += u[1] * u[1];
                    r[2] += u[2] * u[2];
                    r[3] += u[0] * u[1];
                    count += 1.0;
                }
            }
            let r: Vec<f64> = r.iter().map(|x| x / count).collect();
            let want = section.reynolds_stress;
            for k in 0..4 {
                assert!(
                    (r[k] - want[k]).abs() < 0.12 * want[0],
                    "{method:?} component {k}: {} vs {}",
                    r[k],
                    want[k]
                );
            }
            for (d, md) in m.iter().enumerate() {
                assert!(
                    (md / count).abs() < 0.02,
                    "{method:?} mean {d}: {}",
                    md / count
                );
            }
        }
    }
}
