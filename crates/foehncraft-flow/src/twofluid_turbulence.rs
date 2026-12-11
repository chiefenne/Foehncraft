//! The turbulence of the phases of the two-fluid model (L3, stage MP5b,
//! `[two_fluid.turbulence]`).
//!
//! **Bubble-induced turbulence in the liquid** (`bubble_induced =
//! "ma2017"`). The drag work of the bubbles feeds the liquid's turbulence.
//! Per dispersed phase k, per unit mixture volume (Ma, Santarelli,
//! Ziegenhein, Lucas & Fröhlich 2017, Phys. Rev. Fluids 2, 034301, from
//! direct simulations of bubbly channel flow):
//!
//! S_k = C_k F_D·u_r = C_k K |u_r|², C_k = min(0.18 Re_b^0.23, 1),
//! Re_b = ρ_l |u_r| d/μ_l,
//!
//! S_ε = C_ε S_k/τ, C_ε = 0.3 C_D, τ = d/|u_r|.
//!
//! With the drag K = ¾ C_D ρ_l α_k |u_r|/d of the model (the same K that
//! the momentum equations take), 0.3 C_D/τ = 0.4 K/(ρ_l α_k): the time
//! scale needs no division by the slip. For ω (k-ω SST) the source of ε
//! is converted with ε = C_μ k ω (Rzehak & Krepper 2013, Nucl. Eng. Des.
//! 258): S_ω = S_ε/(C_μ k) − (ω/k) S_k. The liquid's model is solved per
//! unit liquid mass on the liquid velocity (D355), so the sources enter
//! per unit liquid mass, S/(ρ_l α_l) with α_l ≥ 0.1; with the blending of
//! MP5e they act with the liquid's share as the other bubble forces.
//!
//! **Turbulence of each dispersed phase** (`dispersed = "own"`). Each
//! dispersed phase solves the k and ε (or ω) of the case's model on its
//! own velocity and mass flux (ρ_k, μ_k, its own production, wall
//! treatment and inflow values), per unit phase mass as the liquid's, so
//! the equations stay regular where the phase is absent. They are coupled
//! to the liquid by an exchange term that relaxes them towards the
//! response of a particle of the phase to the liquid's eddies:
//!
//! S_k,k = (2/τ_r) (R k_l − k_k), S_ε,k = (2/τ_r) (R ε_l − ε_k) or
//! S_ω,k = (2/τ_r) (ω_l − ω_k),
//!
//! with the response time τ_r = (ρ_k + C_A ρ_l)/(K/α_k) of the drag and
//! the added mass, and the ratio of the kinetic energies of Tchen's
//! theory (Hinze 1975, ch. 5-5) for a Lagrangian correlation e^{−t/τ_L}
//! of the liquid seen by the particle: the particle equation
//! (ρ_k + C_A ρ_l) du_k/dt = (1 + C_A) ρ_l Du_l/dt + (K/α_k)(u_l − u_k)
//! answers a frequency ω with the amplitude ratio
//! |1 + iωτ_r b|²/|1 + iωτ_r|², b = (1 + C_A)/(ρ_k/ρ_l + C_A), and the
//! integral over the spectrum 2τ_L/(1 + ω²τ_L²) gives
//!
//! R = k_k/k_l = (b² + η)/(1 + η), η = τ_L/τ_r, τ_L = 1.5 C_μ k_l/ε_l.
//!
//! A fast particle (η → ∞) follows the liquid, R → 1; a bubble in short
//! eddies (η → 0) moves b = 3 times the liquid's fluctuation (C_A = 0.5,
//! ρ_k ≪ ρ_l), R → 9. ε and ω relax so that the time scale k/ε of the
//! phase is the liquid's. The rate 2/τ_r is that of the fluctuating
//! energy of a particle of a Langevin equation. The phase's eddy
//! viscosity ρ_k C_μ k_k²/ε_k then enters its momentum in place of
//! μ_t ρ_k/ρ_l.
//!
//! What has little data: the exchange term (its form and rate) and the
//! dispersed phase's own production are model choices from the theory of
//! particles in turbulence; measured fluctuations of the dispersed phase
//! of bubbly flows that would fix them are scarce, and the results say so.
//! The source in the liquid (Ma et al.) is fitted to direct simulations
//! and checked against measured void profiles here.

use super::{BubbleInduced, DispersedTurbulence, Material, TwoFluid};
use crate::device::{Buf, MaterialBufs};
use crate::simplec::{Flow, Residuals};
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter;

/// The smallest liquid fraction by which the sources are divided.
const ALPHA_L_MIN: f64 = 0.1;

/// The model of one dispersed phase (`dispersed = "own"`).
pub(super) struct OwnTurb {
    /// The k and ε or ω of the phase.
    pub(super) t: Box<crate::turbulence::Turbulence>,
    /// ρ_k in every cell and face, μ_k per face.
    pub(super) mat: Material,
    /// μ_k + ρ_k ν_t,k per face (the model's face viscosity).
    pub(super) fv: Buf,
    /// k and ν_t of the phase per cell (host, end of the last step).
    pub(super) k_host: Vec<f64>,
    pub(super) nu_t_host: Vec<f64>,
}

/// The turbulence of the phases.
pub(super) struct PhaseTurb {
    /// The sources of Ma et al. in the liquid's model.
    pub(super) bit: bool,
    /// C_A of the response.
    pub(super) c_a: f64,
    /// The liquid's second variable is ε (else ω).
    pub(super) eps: bool,
    /// C_μ (β* of SST).
    pub(super) c_mu: f64,
    /// The own models of the dispersed phases (empty with `dispersed =
    /// "liquid"`).
    pub(super) own: Vec<OwnTurb>,
    /// S_k of all phases per cell (W/m³, host, the last iteration).
    pub(super) source_host: Vec<f64>,
    /// ∫ S_k dV (W).
    pub(super) power: f64,
    /// The largest ratio R = k_k/k_l of the equilibrium of each phase in
    /// the last iteration (–).
    pub(super) ratio_max: Vec<f64>,
    /// A face buffer for the floor of the face fractions (own models).
    pub(super) face_work: Option<Buf>,
}

impl std::fmt::Debug for PhaseTurb {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PhaseTurb")
            .field("bit", &self.bit)
            .field("c_a", &self.c_a)
            .field("own", &self.own.len())
            .field("power", &self.power)
            .finish()
    }
}

/// C_k of Ma et al. (2017) at the bubble Reynolds number `re`.
pub fn c_k(re: f64) -> f64 {
    if re > 0.0 {
        (0.18 * re.powf(0.23)).min(1.0)
    } else {
        0.0
    }
}

/// The sources (S_k in W/m³, S_ε in W/(m³ s)) of the bubbles of one cell:
/// drag `k_drag` = K (kg/(m³ s)), fraction `alpha` (floored at
/// `alpha_min`, as in K), slip `ur` (m/s), diameter `d`.
pub fn bubble_sources(
    k_drag: f64,
    alpha: f64,
    alpha_min: f64,
    ur: f64,
    d: f64,
    rho_l: f64,
    mu_l: f64,
) -> (f64, f64) {
    if !(k_drag > 0.0 && ur > 0.0) {
        return (0.0, 0.0);
    }
    let sk = c_k(rho_l * ur * d / mu_l) * k_drag * ur * ur;
    // 0.3 C_D/τ with C_D = 4 K d/(3 ρ_l α |u_r|) and τ = d/|u_r|
    let se = 0.4 * k_drag / (rho_l * alpha.max(alpha_min)) * sk;
    (sk, se)
}

/// The ratio R = k_k/k_l of Tchen's theory (module docs) for η = τ_L/τ_r
/// and the amplitude b of the fastest eddies.
pub fn response_ratio(eta: f64, b: f64) -> f64 {
    if eta.is_finite() {
        (b * b + eta) / (1.0 + eta)
    } else {
        1.0
    }
}

/// b = (1 + C_A)/(ρ_k/ρ_l + C_A): the amplitude ratio of a particle in the
/// fastest eddies.
pub fn amplitude(rho_k: f64, rho_l: f64, c_a: f64) -> f64 {
    (1.0 + c_a) / (rho_k / rho_l + c_a)
}

impl PhaseTurb {
    /// The model of `case`, if it has `[two_fluid.turbulence]`.
    pub(super) fn new(case: &crate::case::FlowCase, fl: &Flow) -> Result<Option<Self>> {
        let Some(s) = &case.two_fluid.turbulence else {
            return Ok(None);
        };
        let t = fl
            .turbulence
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("[two_fluid.turbulence] needs a turbulence model"))?;
        Ok(Some(Self {
            bit: s.bubble_induced == BubbleInduced::Ma2017,
            c_a: s.c_a(),
            eps: t.is_epsilon(),
            c_mu: t.c_mu_value(),
            own: Vec::new(),
            source_host: Vec::new(),
            power: 0.0,
            ratio_max: Vec::new(),
            face_work: None,
        }))
    }

    /// Whether the dispersed phases have their own models.
    pub(super) fn wants_own(case: &crate::case::FlowCase) -> bool {
        case.two_fluid
            .turbulence
            .as_ref()
            .is_some_and(|s| s.dispersed == DispersedTurbulence::Own)
    }
}

/// The added sources of the liquid's model from the current fields (the
/// bubbles of every dispersed phase).
pub(super) fn liquid_sources(fl: &mut Flow, tf: &mut TwoFluid) -> Result<()> {
    let Some(pt) = tf.pt.as_mut() else {
        return Ok(());
    };
    if !pt.bit {
        return Ok(());
    }
    let Some(t) = fl.turbulence.as_ref() else {
        return Ok(());
    };
    let (kb, wb) = (t.k_buf(), t.w_buf());
    let dev = fl.dev.as_mut();
    let nc = tf.volume.len();
    let ul = [
        dev.download(fl.f.u.x)?,
        dev.download(fl.f.u.y)?,
        dev.download(fl.f.u.z)?,
    ];
    let al = dev.download(tf.liq.alpha)?;
    let share = match &tf.blend {
        Some(b) => Some(dev.download(b.share_l)?),
        None => None,
    };
    let kl = dev.download(kb)?;
    let wl = dev.download(wb)?;
    let (rho_l, mu_l) = (tf.k.rho_l, tf.k.mu_l);
    let mut sk = vec![0.0; nc];
    let mut se = vec![0.0; nc];
    for d in &tf.disp {
        let a = dev.download(d.ph.alpha)?;
        let kv = dev.download(d.kv)?;
        let u = [
            dev.download(d.f.u.x)?,
            dev.download(d.f.u.y)?,
            dev.download(d.f.u.z)?,
        ];
        for c in 0..nc {
            let ur = ((u[0][c] - ul[0][c]).powi(2)
                + (u[1][c] - ul[1][c]).powi(2)
                + (u[2][c] - ul[2][c]).powi(2))
            .sqrt();
            let kd = kv[c] / tf.volume[c];
            let (s, e) = bubble_sources(kd, a[c], d.k.alpha_min, ur, d.k.d, rho_l, mu_l);
            let w = share.as_ref().map_or(1.0, |s| s[c]);
            sk[c] += w * s;
            se[c] += w * e;
        }
    }
    let mut add_k = vec![0.0; nc];
    let mut add_w = vec![0.0; nc];
    for c in 0..nc {
        let m = rho_l * al[c].max(ALPHA_L_MIN);
        add_k[c] = sk[c] / m;
        add_w[c] = if pt.eps {
            se[c] / m
        } else {
            let k = kl[c].max(1e-12);
            se[c] / m / (pt.c_mu * k) - wl[c] / k * add_k[c]
        };
    }
    pt.power = sk.iter().zip(&tf.volume).map(|(s, v)| s * v).exact_sum();
    pt.source_host = sk;
    if let Some(t) = fl.turbulence.as_mut() {
        t.set_added_sources(fl.dev.as_mut(), &add_k, &add_w)?;
    }
    Ok(())
}

/// The response time τ_r (s) of a particle of phase constants `kc` with
/// the drag K/α `k_per_alpha` (kg/(m³ s)) and added mass `c_a`; the Stokes
/// drag where the cell has no drag.
fn response_time(
    kc: &foehncraft_kernels::twofluid::Constants<f64>,
    k_per_alpha: f64,
    c_a: f64,
) -> f64 {
    let kpa = if k_per_alpha > 0.0 {
        k_per_alpha
    } else {
        18.0 * kc.mu_l / (kc.d * kc.d)
    };
    (kc.rho_g + c_a * kc.rho_l) / kpa
}

/// Solves the own k and ε or ω of every dispersed phase after the
/// liquid's model (`kk`: the outer iteration).
pub(super) fn solve_dispersed(
    fl: &mut Flow,
    tf: &mut TwoFluid,
    d: &MaterialBufs,
    step: Option<crate::scalar::StepTime>,
    first: bool,
    res: &mut Residuals,
) -> Result<()> {
    let Some(mut pt) = tf.pt.take() else {
        return Ok(());
    };
    let r = solve_dispersed_inner(fl, tf, &mut pt, d, step, first, res);
    tf.pt = Some(pt);
    r
}

fn solve_dispersed_inner(
    fl: &mut Flow,
    tf: &mut TwoFluid,
    pt: &mut PhaseTurb,
    d: &MaterialBufs,
    step: Option<crate::scalar::StepTime>,
    first: bool,
    res: &mut Residuals,
) -> Result<()> {
    if pt.own.is_empty() {
        return Ok(());
    }
    let Some(t) = fl.turbulence.as_ref() else {
        return Ok(());
    };
    let (kb, wb) = (t.k_buf(), t.w_buf());
    let nc = tf.volume.len();
    let (kl, wl) = {
        let dev = fl.dev.as_mut();
        (dev.download(kb)?, dev.download(wb)?)
    };
    let grad_p = fl.f.grad_p;
    pt.ratio_max = vec![0.0; tf.disp.len()];
    for i in 0..tf.disp.len() {
        let kc = tf.disp[i].k;
        let b = amplitude(kc.rho_g, kc.rho_l, pt.c_a);
        // the exchange with the liquid, per unit mass of the phase
        let (sk, sw) = {
            let dev = fl.dev.as_mut();
            let a = dev.download(tf.disp[i].ph.alpha)?;
            let kv = dev.download(tf.disp[i].kv)?;
            let o = &pt.own[i];
            let kd = dev.download(o.t.k_buf())?;
            let wd = dev.download(o.t.w_buf())?;
            let mut sk = vec![0.0; nc];
            let mut sw = vec![0.0; nc];
            let mut rmax: f64 = 0.0;
            for c in 0..nc {
                let kpa = kv[c] / tf.volume[c] / a[c].max(kc.alpha_min);
                let tau_r = response_time(&kc, kpa, pt.c_a);
                let el = if pt.eps {
                    wl[c]
                } else {
                    pt.c_mu * kl[c] * wl[c]
                };
                let tau_l = if el > 0.0 {
                    1.5 * pt.c_mu * kl[c] / el
                } else {
                    f64::INFINITY
                };
                let r = response_ratio(tau_l / tau_r, b);
                rmax = rmax.max(r);
                let rate = 2.0 / tau_r;
                sk[c] = rate * (r * kl[c] - kd[c]);
                sw[c] = if pt.eps {
                    rate * (r * wl[c] - wd[c])
                } else {
                    rate * (wl[c] - wd[c])
                };
            }
            pt.ratio_max[i] = rmax;
            (sk, sw)
        };
        let o = &mut pt.own[i];
        o.t.set_added_sources(fl.dev.as_mut(), &sk, &sw)?;
        tf.swap(fl, i);
        let r = (|| -> Result<()> {
            TwoFluid::select(fl, &o.mat, d)?;
            fl.dev.fill(d.mu, kc.mu_g)?;
            o.t.amg_rebuild = first;
            let conv = fl.convecting_flux()?;
            let gub = fl.gradient_ub();
            let u = fl.f.u;
            let tr =
                o.t.solve(fl.dev.as_mut(), u, gub, conv, grad_p, &fl.bc, step)?;
            for (a, b) in res.turbulence.residual.iter_mut().zip(&tr.residual) {
                *a = a.max(*b);
            }
            fl.dev.copy(d.mu, o.fv)
        })();
        tf.swap(fl, i);
        r?;
    }
    Ok(())
}

/// The face viscosity α_k,f (μ_k + ρ_k ν_t,k) of every dispersed phase
/// with its own model (after the face arrays of the interphase forces).
pub(super) fn phase_viscosity(fl: &mut Flow, tf: &TwoFluid) -> Result<()> {
    let Some(pt) = tf.pt.as_ref() else {
        return Ok(());
    };
    let Some(work) = pt.face_work else {
        return Ok(());
    };
    let dev = fl.dev.as_mut();
    for (d, o) in tf.disp.iter().zip(&pt.own) {
        dev.copy(d.ph.alpha_f, tf.tmp_f)?;
        dev.floor(tf.tmp_f, d.k.alpha_min, 1.0, None, work)?;
        dev.product(d.ph.mat.mu, 1.0, tf.tmp_f, o.fv)?;
    }
    Ok(())
}

/// The old levels of a time step of the phases' own models.
pub(super) fn step_start(fl: &mut Flow, tf: &mut TwoFluid, has_old: bool) -> Result<()> {
    if let Some(pt) = tf.pt.as_mut() {
        for o in &mut pt.own {
            o.t.step_start(fl.dev.as_mut(), has_old, None)?;
        }
    }
    Ok(())
}

/// Builds the own models of the dispersed phases (at the end of
/// [`super::attach`], the phases' start fluxes and boundary values set).
pub(super) fn attach_own(
    fl: &mut Flow,
    tf: &mut TwoFluid,
    case: &crate::case::FlowCase,
    mesh: &foehncraft_mesh::Mesh,
    geo: &foehncraft_mesh::Geometry,
) -> Result<()> {
    let Some(mut pt) = PhaseTurb::new(case, fl)? else {
        return Ok(());
    };
    if PhaseTurb::wants_own(case) {
        let wd = fl.turbulence.as_ref().map(|t| t.wall_distance.clone());
        let d = fl.dev.material_bufs();
        let (nc, nf) = (fl.disc.n_cells, fl.disc.n_faces);
        for i in 0..tf.disp.len() {
            let kc = tf.disp[i].k;
            let mat = {
                let dev = fl.dev.as_mut();
                let rho = dev.alloc(nc)?;
                dev.fill(rho, kc.rho_g)?;
                let rho_face = dev.alloc(nf)?;
                dev.fill(rho_face, kc.rho_g)?;
                let mu = dev.alloc(nf)?;
                dev.fill(mu, kc.mu_g)?;
                let body = crate::device::Buf3 {
                    x: dev.alloc(nc)?,
                    y: dev.alloc(nc)?,
                    z: dev.alloc(nc)?,
                };
                for b in body.all() {
                    dev.fill(b, 0.0)?;
                }
                let jump = dev.alloc(nf)?;
                dev.fill(jump, 0.0)?;
                Material {
                    rho,
                    rho_face,
                    mu,
                    body,
                    jump,
                }
            };
            let fv = fl.dev.alloc(nf)?;
            tf.swap(fl, i);
            let r = (|| -> Result<Box<crate::turbulence::Turbulence>> {
                TwoFluid::select(fl, &mat, &d)?;
                let fvis = fl.dev.face_viscosity();
                let mut t = crate::turbulence::Turbulence::new(
                    fl.dev.as_mut(),
                    case,
                    mesh,
                    geo,
                    &fl.disc,
                    &fl.bc,
                    kc.rho_g,
                    kc.mu_g,
                    fvis,
                    wd.clone(),
                    None,
                )?;
                t.as_phase_model();
                let gub = fl.gradient_ub();
                let u = fl.f.u;
                t.start(fl.dev.as_mut(), u, gub, &fl.bc)?;
                fl.dev.copy(d.mu, fv)?;
                Ok(Box::new(t))
            })();
            tf.swap(fl, i);
            pt.own.push(OwnTurb {
                t: r?,
                mat,
                fv,
                k_host: Vec::new(),
                nu_t_host: Vec::new(),
            });
        }
        pt.ratio_max = vec![0.0; tf.disp.len()];
        pt.face_work = Some(fl.dev.alloc(nf)?);
    }
    tf.pt = Some(Box::new(pt));
    Ok(())
}

/// The host copies of the phases' k and ν_t and the output fields (after
/// [`TwoFluid::download`] set the phase fields).
pub(super) fn download(fl: &mut Flow, tf: &mut TwoFluid) -> Result<Vec<(String, Vec<f64>)>> {
    let Some(pt) = tf.pt.as_mut() else {
        return Ok(Vec::new());
    };
    let mut v = Vec::new();
    if pt.bit {
        let s = if pt.source_host.is_empty() {
            vec![0.0; tf.volume.len()]
        } else {
            pt.source_host.clone()
        };
        v.push(("bubble_turbulence_source".to_string(), s));
    }
    let dev = fl.dev.as_mut();
    for (d, o) in tf.disp.iter().zip(pt.own.iter_mut()) {
        o.k_host = dev.download(o.t.k_buf())?;
        o.nu_t_host = dev.download(o.t.nu_t_buf())?;
        v.push((format!("k_{}", d.name), o.k_host.clone()));
        v.push((format!("nu_t_{}", d.name), o.nu_t_host.clone()));
    }
    Ok(v)
}

/// The arrays of the phases' own models for a restart file.
pub(super) fn restart_cells(fl: &mut Flow, tf: &TwoFluid) -> Result<Vec<(String, Vec<f64>)>> {
    let mut cells = Vec::new();
    if let Some(pt) = tf.pt.as_ref() {
        let dev = fl.dev.as_mut();
        for (i, o) in pt.own.iter().enumerate() {
            cells.push((format!("turb_k_{i}"), dev.download(o.t.k_buf())?));
            cells.push((format!("turb_w_{i}"), dev.download(o.t.w_buf())?));
            cells.push((format!("turb_nu_t_{i}"), dev.download(o.t.nu_t_buf())?));
        }
    }
    Ok(cells)
}

/// The face arrays of the phases' own models for a restart file.
pub(super) fn restart_faces(fl: &mut Flow, tf: &TwoFluid) -> Result<Vec<(String, Vec<f64>)>> {
    let mut faces = Vec::new();
    if let Some(pt) = tf.pt.as_ref() {
        let dev = fl.dev.as_mut();
        for (i, o) in pt.own.iter().enumerate() {
            faces.push((format!("turb_fv_{i}"), dev.download(o.fv)?));
        }
    }
    Ok(faces)
}

/// Takes the phases' own models from a restart file (`get(list, name)`:
/// the cell (`true`) or face array of that name).
pub(super) fn restore(
    fl: &mut Flow,
    tf: &mut TwoFluid,
    get: &mut dyn FnMut(bool, &str) -> Result<Vec<f64>>,
) -> Result<()> {
    let Some(pt) = tf.pt.as_mut() else {
        return Ok(());
    };
    let dev = fl.dev.as_mut();
    for (i, o) in pt.own.iter_mut().enumerate() {
        let k = get(true, &format!("turb_k_{i}"))?;
        let w = get(true, &format!("turb_w_{i}"))?;
        o.t.set_fields(dev, &k, &w)?;
        dev.upload(o.t.nu_t_buf(), &get(true, &format!("turb_nu_t_{i}"))?)?;
        dev.upload(o.fv, &get(false, &format!("turb_fv_{i}"))?)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// C_k of Ma et al.: 0.18 Re^0.23, at most 1 (from Re ≈ 1720 on).
    #[test]
    fn c_k_of_ma() {
        assert!((c_k(100.0) - 0.18 * 100f64.powf(0.23)).abs() < 1e-15);
        assert_eq!(c_k(1e5), 1.0);
        assert_eq!(c_k(0.0), 0.0);
        let re1 = (1.0 / 0.18f64).powf(1.0 / 0.23);
        assert!((c_k(re1 * 0.999) - 1.0).abs() < 1e-3 && c_k(re1 * 1.001) == 1.0);
    }

    /// The time scale of the ε source: 0.3 C_D |u_r|/d with C_D from the
    /// drag K = ¾ C_D ρ_l α |u_r|/d.
    #[test]
    fn epsilon_source_time_scale() {
        let (rho, mu, d, ur, alpha, cd) = (998.0, 1e-3, 3e-3, 0.2, 0.05, 0.9);
        let k = 0.75 * cd * rho * alpha * ur / d;
        let (sk, se) = bubble_sources(k, alpha, 1e-6, ur, d, rho, mu);
        let re = rho * ur * d / mu;
        assert!((sk - c_k(re) * k * ur * ur).abs() < 1e-12 * sk);
        assert!((se / sk - 0.3 * cd * ur / d).abs() < 1e-12 * se / sk);
        assert_eq!(bubble_sources(0.0, alpha, 1e-6, ur, d, rho, mu), (0.0, 0.0));
    }

    /// Tchen's ratio: 1 for a particle that follows (η → ∞), b² in eddies
    /// much faster than its response (η → 0); b = 3 for a massless bubble
    /// with C_A = ½, b = 1 for a particle of the liquid's density.
    #[test]
    fn tchen_ratio_limits() {
        let b = amplitude(0.0, 1000.0, 0.5);
        assert!((b - 3.0).abs() < 1e-15);
        assert!((amplitude(1000.0, 1000.0, 0.5) - 1.0).abs() < 1e-15);
        assert!((response_ratio(0.0, b) - 9.0).abs() < 1e-15);
        assert!((response_ratio(1e12, b) - 1.0).abs() < 1e-10);
        assert_eq!(response_ratio(f64::INFINITY, b), 1.0);
        // the ratio of a neutrally buoyant particle is 1 at every η
        for eta in [0.0, 0.3, 1.0, 7.0] {
            assert!((response_ratio(eta, 1.0) - 1.0).abs() < 1e-15);
        }
    }

    /// Tchen's ratio is the spectral integral of the amplitude ratio of the
    /// particle equation (module docs), checked by quadrature.
    #[test]
    fn tchen_ratio_is_the_spectral_integral() {
        for (eta, b) in [(0.5, 3.0), (2.0, 1.4), (0.1, 2.2)] {
            // x = ω τ_L, s = τ_r/τ_L = 1/η; ∫ ratio(x) /(1+x²) dx / (π/2)
            let s: f64 = 1.0 / eta;
            let n = 400_000;
            let mut sum = 0.0;
            // x = tan(θ) maps [0, ∞) to [0, π/2): dx/(1+x²) = dθ
            for j in 0..n {
                let th = (j as f64 + 0.5) / n as f64 * std::f64::consts::FRAC_PI_2;
                let x = th.tan();
                let r = (1.0 + (b * s * x).powi(2)) / (1.0 + (s * x).powi(2));
                sum += r;
            }
            let ratio = sum / n as f64;
            assert!(
                (ratio - response_ratio(eta, b)).abs() < 1e-6,
                "η {eta}, b {b}: quadrature {ratio}, formula {}",
                response_ratio(eta, b)
            );
        }
    }
}
