//! The pseudo-time step per cell of a steady all-speed run (step 33,
//! stage AS9a, D450 to D452).
//!
//! A steady run of the all-speed form marches its fields in pseudo time.
//! With one step Δτ for every cell (`[solver.pseudo_time] step`, D177) the
//! slow air far from a strong jet moves a fraction of a millimetre per
//! outer iteration while the jet head passes through its whole starting
//! transient; the run then has to survive that transient. Steady
//! compressible codes let every cell march at its own Courant number
//! instead (local time stepping). Here each cell P of a steady run of the
//! coupled algorithm takes
//!
//! ```text
//! 1/Δτ_P = (1/V_P) Σ_f ( |ṁ_f|/ρ_f + U_f |S_f| ) / Co_f,
//! U_f    = min(c_f, max(|u|_f, 0.3 U_max, 10⁻³ c_f, √(|δp_f|/ρ_f))),
//! Co_f   = Co_a + (Co − Co_a)(1 − U_f/c_f),   Co_a = min(Co, courant_acoustic),
//! ```
//!
//! the convective and acoustic rates of its faces (symmetry planes left
//! out: on a mesh of one layer they would make the step a function of its
//! thickness). U_f is the reference speed of low-Mach preconditioning
//! (Weiss & Smith 1995): the pressure equation of a pressure-based method
//! carries the sound, so a slow flow marches at its own speed and needs
//! no step of the acoustic scale. Its cut-off is a share of U_max, the
//! largest flow speed of the run (the free-stream speed of the cut-off in
//! the literature): with the flow speed alone the still air round a jet
//! took steps a hundred times those of the jet and blew up the start, and
//! with 0.1 U_max it cooled to 237 K under air of 300 K; with the whole of
//! U_max the thin cells of a boundary layer took the steps of that speed
//! across their thin side, and the plate at Mach 0.8 needed more than 2000
//! outer iterations (848 with 0.3 U_max, 906 with the global step). δp_f
//! is the pressure jump across
//! the face, or from the cell to the boundary's pressure on a boundary
//! face: a wave in slow gas and a total-pressure inlet that opens onto
//! still gas march at the speed of sound from the first iteration. Where
//! U_f is the speed of sound the face takes the acoustic Courant number
//! Co_a (`courant_acoustic`, 20), where it is the flow speed the Courant
//! number Co (`courant`, 200), linear in U_f/c_f between: the jet starts
//! at the acoustic scale, the low-Mach checks keep their large steps. With
//! `courant_acoustic_start` Co_a grows geometrically from it to
//! `courant_acoustic` in the first `courant_acoustic_ramp` (500) outer
//! iterations (stage AS9b, D454); without it Co_a is `courant_acoustic`
//! from the first: a ramp from 5 over 500 outer iterations cost the
//! nozzle of `coupled_algorithm_finds_the_same_shock` 322 outer iterations
//! instead of 178 and did not bring a fine plume from rest to a steady
//! one (the start from a coarser run does, [`crate::start_from`]). The
//! viscous rate is left out: the diffusion is implicit, and in the gas
//! film of check V6b, whose viscous rate is a thousand times its
//! convective one, a step with it did not converge in 2000 outer
//! iterations (27 with the global step).
//! All equations take the step:
//!
//! 1. the momentum rows ρ_P V_P/Δτ_P (u − uᵏ) with the current iterate as
//!    the old level ([`crate::device::TimeTerms::inv_dt`]), so that D_P,
//!    the Rhie–Chow pseudo-time term and, with the coupled algorithm, the
//!    diagonal D̂ of the preconditioner hold the step of the cell;
//! 2. the continuity rows the storage ψ_P V_P/Δτ_P δp
//!    (`Flow::compressible_rows_in`);
//! 3. the energy row the storage of the total enthalpy,
//!    ρ_P V_P/Δτ_P ((h + K) − (h + K)ᵏ) with K = ½|u|², as
//!    (ρ c_p)_P V_P/Δτ_P (T − Tᵏ) on the row and the kinetic part as a
//!    source (`[solver.pseudo_time] energy`): along the pseudo-time path
//!    of an adiabatic flow the total enthalpy is carried, not made, so a
//!    gas that the momentum equations accelerate cools at once (with the
//!    storage of h alone the jet of the check case reached three times
//!    its total temperature);
//! 4. the turbulence equations min(Δτ_P, c_T T) per cell, with Δτ_P from
//!    the convective rates alone (they carry no sound), bounded by the
//!    reference speed across the cell's longest side, 1/Δτ_P ≥ U_ref/(Co
//!    V/A_min) with U_ref = 0.3 U_max (stage AS9b, D455): in gas at rest
//!    the convective rate vanishes and so did every bound on the step, so
//!    that one pseudo step of ω at a turbulence front in still air went
//!    from its floor to 3e5 (the still box of the AS9b diagnosis, with the
//!    explicit cross diffusion of SST; that term is implicit in these runs
//!    as well, see `turbulence`).
//!
//! Every term acts on the increment and vanishes at convergence: the
//! converged result is the one of the global step and of SIMPLEC.
//!
//! SIMPLEC and SIMPLE keep their relaxation, which is a step per cell of
//! its own (ρV/Δτ_P = (1 − α)/α a_P): with the step above as well the
//! shock checks took two to three times the outer iterations (the wedge
//! 1635 in place of 596) and lived only by the limits, and with the step
//! on the energy alone the wedge diverged in 50 outer iterations (the
//! kinetic source then takes the change of a velocity that did not march
//! with the same step). The limits act with every algorithm.
//!
//! The Courant number grows by switched evolution relaxation (Mulder & van
//! Leer 1985): Co_n = Co_0 R_0/R_n between `courant_start` and `courant`,
//! with R the largest scaled residual of the outer iteration; it starts
//! small and follows the residuals down. The positivity acts on the cells
//! that need it, not on the run: an earlier form that halved the Courant
//! number of every cell after an outer iteration with a limited cell held
//! the jet of the check case at Courant 2 for 500 iterations while one
//! cell at its outlet was limited.
//!
//! **Positivity (D451).** A steady all-speed run keeps the absolute
//! pressure and the temperature of its last outer iteration per cell. A
//! cell whose pressure or temperature falls by more than the fraction
//! `[solver.limits] positivity_rate` in one outer iteration takes the fall
//! of that fraction exactly, and its step is halved after the outer
//! iteration (down to 1/32; it grows back by 2 per iteration without a
//! limit); a value below
//! `pressure_min` or `temperature_min`, or above `temperature_max`, is set
//! to the limit. The cells are counted (CMP013), and a run whose last
//! outer iteration still limits a cell is not converged.

use crate::device::Buf;
use crate::simplec::Algorithm;
use crate::simplec::Flow;
use anyhow::Result;
use foehncraft_kernels::flow as k;
use serde::{Deserialize, Serialize};

/// Default Courant number of the step per cell (`[solver.pseudo_time]
/// courant`).
pub const DEFAULT_COURANT: f64 = 200.0;
/// Default start of the ramp of the Courant number
/// (`[solver.pseudo_time] courant_start`).
pub const DEFAULT_COURANT_START: f64 = 2.0;

/// The default acoustic Courant number of the step per cell.
pub const DEFAULT_COURANT_ACOUSTIC: f64 = 20.0;
/// The default number of outer iterations over which the acoustic Courant
/// number grows from its start to `courant_acoustic`
/// (`[solver.pseudo_time] courant_acoustic_ramp`, D454).
pub const DEFAULT_COURANT_ACOUSTIC_RAMP: usize = 500;
/// Default largest fall of the pressure or the temperature of a cell per
/// outer iteration (`[solver.limits] positivity_rate`).
pub const DEFAULT_POSITIVITY_RATE: f64 = 0.2;
/// Default lowest absolute pressure as a fraction of the operating pressure.
pub const DEFAULT_PRESSURE_MIN_FRACTION: f64 = 1e-3;
/// Default lowest temperature (K).
pub const DEFAULT_TEMPERATURE_MIN: f64 = 10.0;
/// Default highest temperature (K).
pub const DEFAULT_TEMPERATURE_MAX: f64 = 5000.0;
/// The smallest factor on the step of a cell that the positivity limits
/// again and again.
const DAMP_MIN: f64 = 1.0 / 32.0;
/// The smallest acoustic reference speed of a face as a fraction of its
/// speed of sound (a Mach number).
const SPEED_FLOOR: f64 = 1e-3;
/// The cut-off of the reference speed as a share of the largest flow
/// speed of the run.
const REFERENCE_SHARE: f64 = 0.3;

/// `[solver.limits]`: the positivity of a steady all-speed run (step 33,
/// stage AS9a, D451).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct LimitSettings {
    /// The largest fall of the absolute pressure or of the temperature of a
    /// cell in one outer iteration, as a fraction of its value: a larger
    /// fall is cut to it and the cell's pseudo-time step halved. 0: off.
    pub positivity_rate: f64,
    /// The lowest absolute pressure (Pa); default 10⁻³ times the operating
    /// pressure.
    pub pressure_min: Option<f64>,
    /// The lowest temperature (K).
    pub temperature_min: f64,
    /// The highest temperature (K).
    pub temperature_max: f64,
}

impl Default for LimitSettings {
    fn default() -> Self {
        Self {
            positivity_rate: DEFAULT_POSITIVITY_RATE,
            pressure_min: None,
            temperature_min: DEFAULT_TEMPERATURE_MIN,
            temperature_max: DEFAULT_TEMPERATURE_MAX,
        }
    }
}

impl LimitSettings {
    /// Checks the ranges.
    pub fn validate(&self) -> Result<()> {
        crate::need!(
            (0.0..1.0).contains(&self.positivity_rate),
            CASE_RANGE,
            "[solver.limits] positivity_rate must be in [0, 1) (0: off), is {}",
            self.positivity_rate
        );
        if let Some(p) = self.pressure_min {
            crate::need!(
                p > 0.0 && p.is_finite(),
                CASE_RANGE,
                "[solver.limits] pressure_min must be > 0 (Pa, absolute), is {p}"
            );
        }
        crate::need!(
            self.temperature_min > 0.0 && self.temperature_min < self.temperature_max,
            CASE_RANGE,
            "[solver.limits] needs 0 < temperature_min < temperature_max, has {} and {}",
            self.temperature_min,
            self.temperature_max
        );
        Ok(())
    }
}

/// The counts of one outer iteration of the positivity (CMP013).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct LimitCounts {
    /// Cells whose pressure fall was cut to the positivity rate.
    pub pressure_limited: usize,
    /// Cells whose temperature fall was cut to the positivity rate.
    pub temperature_limited: usize,
    /// Cells set to a limit of `[solver.limits]`.
    pub clipped: usize,
    /// The cell with the largest relative fall that was cut (own index),
    /// its centroid and the fall it would have taken.
    pub worst: Option<(usize, [f64; 3], f64)>,
}

impl LimitCounts {
    /// Any cell limited or clipped.
    pub fn any(&self) -> bool {
        self.pressure_limited + self.temperature_limited + self.clipped > 0
    }

    fn add(&mut self, other: &LimitCounts) {
        self.pressure_limited += other.pressure_limited;
        self.temperature_limited += other.temperature_limited;
        self.clipped += other.clipped;
        if let Some(w) = other.worst
            && self.worst.is_none_or(|v| w.2 > v.2)
        {
            self.worst = Some(w);
        }
    }
}

/// The state of the step per cell.
#[derive(Debug)]
pub(crate) struct LocalStep {
    /// The Courant number of the current outer iteration.
    pub courant: f64,
    /// R_0 of the ramp: the largest scaled residual of the first outer
    /// iteration with the step per cell.
    pub r0: Option<f64>,
    /// The factor of the step per own cell (1; halved after an outer
    /// iteration that limited the cell, doubled after one that did not).
    pub damp: Vec<f64>,
    /// The own cells limited in the current outer iteration.
    pub hit: Vec<bool>,
    /// K = ½|u|² per own cell at the start of the outer iteration.
    pub k_start: Vec<f64>,
    /// 1/Δτ_P, (ρ c_p)_P V_P/Δτ_P (the energy row) and the convective
    /// 1/Δτ_P of the turbulence equations per cell on the device, once
    /// the step per cell has been computed.
    pub bufs: Option<(Buf, Buf, Buf)>,
    /// 1/Δτ_P per cell with the halo, on the host.
    pub host: Vec<f64>,
    /// The smallest and the largest Δτ_P of the outer iteration (s).
    pub range: (f64, f64),
    /// The absolute pressure and the temperature per own cell of the last
    /// accepted state (empty before the first).
    pub p_prev: Vec<f64>,
    pub t_prev: Vec<f64>,
    /// The counts of the current outer iteration.
    pub counts: LimitCounts,
    /// The counts of the last complete outer iteration.
    pub last: LimitCounts,
    /// Outer iterations with limited or clipped cells.
    pub iterations_limited: usize,
}

impl Flow {
    /// The step per cell is on: a steady outer iteration of the all-speed
    /// form with the coupled algorithm, whose momentum equations take a
    /// pseudo-time step (`[solver.pseudo_time] momentum`), without a given
    /// global step (`step`) and with a Courant number above 0. SIMPLEC
    /// and SIMPLE keep their relaxation.
    pub(crate) fn local_step_on(&self) -> bool {
        let s = &self.settings.pseudo_time;
        self.compressible.is_some()
            && self.density.is_some()
            && self.density_time.is_none()
            && s.step.is_none()
            && s.courant_in_force() > 0.0
            && self.settings.algorithm(false) == Algorithm::Coupled
            && s.momentum
    }

    /// The positivity of `[solver.limits]` is on (a steady all-speed run).
    pub(crate) fn positivity_on(&self) -> bool {
        self.compressible.is_some()
            && self.density.is_some()
            && self.density_time.is_none()
            && self.iteration > 0
    }

    /// Computes the step per cell of this outer iteration from the current
    /// fields and hands it to the energy equation; the buffer of 1/Δτ_P,
    /// or `None` without the step per cell.
    pub(crate) fn local_step_prepare(&mut self) -> Result<Option<Buf>> {
        if !self.local_step_on() {
            if let Some(sc) = self.scalars.as_mut() {
                sc.energy_pseudo = None;
            }
            return Ok(None);
        }
        let nc = self.disc.n_cells;
        self.local_state();
        if self.local.as_deref().is_some_and(|ls| ls.bufs.is_none()) {
            let b = (
                self.dev.alloc(nc)?,
                self.dev.alloc(nc)?,
                self.dev.alloc(nc)?,
            );
            if let Some(ls) = self.local.as_deref_mut() {
                ls.bufs = Some(b);
            }
        }
        // K = ½|u|² of the iterate per own cell: the energy row stores the
        // total enthalpy h + K in pseudo time
        // (with the halo: the speed of a face between two ranks)
        let speed: Vec<f64> = {
            let (ux, uy, uz) = (self.f.u.x, self.f.u.y, self.f.u.z);
            let (ux, uy, uz) = (
                self.dev.download_with_halo(ux)?,
                self.dev.download_with_halo(uy)?,
                self.dev.download_with_halo(uz)?,
            );
            (0..ux.len())
                .map(|c| (ux[c] * ux[c] + uy[c] * uy[c] + uz[c] * uz[c]).sqrt())
                .collect()
        };
        let k_start: Vec<f64> = speed[..nc].iter().map(|v| 0.5 * v * v).collect();
        let m = self.dev.download(self.f.mass_flux)?;
        let pb = self.dev.download(self.f.pb)?;
        let t = self.fluid_temperature_with_halo()?.unwrap_or_default();
        let (Some(st), Some(den)) = (self.compressible.as_deref(), self.density.as_deref()) else {
            return Ok(None);
        };
        let d = &self.disc;
        let (ni, nf) = (d.n_interior, d.n_faces);
        let rho = &den.rho;
        let rf = &den.rho_face;
        // the speed of sound √(γ p/ρ) per cell (with the halo; γ is the
        // isentropic exponent of a real gas, stage AS4b)
        let sound = |c: usize| -> f64 {
            match (st.gamma.get(c), st.p_abs.get(c), rho.get(c)) {
                (Some(&g), Some(&p), Some(&r)) if r > 0.0 && p > 0.0 && g > 0.0 => {
                    (g * p / r).sqrt()
                }
                _ => 0.0,
            }
        };
        // the reference speed of the run: its largest flow speed (the
        // free stream of the cut-off of low-Mach preconditioning)
        let mut u_max = speed[..nc]
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .fold(0.0, f64::max);
        if let Some(comm) = self.dev.comm() {
            u_max = comm.max(u_max);
        }
        // the cut-off: a share of it (the whole of it gave the thin cells
        // of a boundary layer the steps of that speed across them)
        u_max *= REFERENCE_SHARE;
        let co = self.local.as_deref().map_or(1.0, |ls| ls.courant);
        let co_ac = self.acoustic_courant_of_step().min(co);
        // the rate of each face, summed per cell over its faces in the
        // order of the cell (bit for bit the same on any number of ranks)
        let mut face_rate = vec![0.0; nf];
        // the convective share alone at the flow's Courant number: the
        // turbulence equations carry no sound (a thin cell of a boundary
        // layer takes the step of the flow along it, not that of the
        // reference speed across it)
        let mut face_conv = vec![0.0; nf];
        // the smallest face of each cell (symmetry planes left out): its
        // longest side is V/A_min
        let mut a_min = vec![f64::INFINITY; nc];
        for f in 0..nf {
            if f >= ni && self.bc.mom_kind.get(f - ni) == Some(&k::MOM_SYMMETRY) {
                continue;
            }
            let o = d.owner[f] as usize;
            let area =
                (d.face_area.x[f].powi(2) + d.face_area.y[f].powi(2) + d.face_area.z[f].powi(2))
                    .sqrt();
            if o < nc {
                a_min[o] = a_min[o].min(area);
            }
            if f < ni {
                let n = d.neighbour[f] as usize;
                if n < nc {
                    a_min[n] = a_min[n].min(area);
                }
            }
            let rho_f = rf.get(f).copied().unwrap_or(0.0);
            let conv = if rho_f > 0.0 {
                m.get(f).copied().unwrap_or(0.0).abs() / rho_f
            } else {
                0.0
            };
            let (c_f, u_f, u_p) = if f < ni {
                let n = d.neighbour[f] as usize;
                let dp = match (st.p_abs.get(o), st.p_abs.get(n)) {
                    (Some(a), Some(b)) => (a - b).abs(),
                    _ => 0.0,
                };
                (
                    0.5 * (sound(o) + sound(n)),
                    0.5 * (speed.get(o).copied().unwrap_or(0.0)
                        + speed.get(n).copied().unwrap_or(0.0)),
                    if rho_f > 0.0 {
                        (dp / rho_f).sqrt()
                    } else {
                        0.0
                    },
                )
            } else {
                // the jump to the boundary's pressure (a total-pressure
                // inlet that opens onto still gas)
                let dp = match (pb.get(f - ni), st.p_abs.get(o)) {
                    (Some(b), Some(a)) => (st.p_op + b - a).abs(),
                    _ => 0.0,
                };
                (
                    sound(o),
                    speed.get(o).copied().unwrap_or(0.0),
                    if rho_f > 0.0 {
                        (dp / rho_f).sqrt()
                    } else {
                        0.0
                    },
                )
            };
            // the acoustic speed of a pressure-based method: the pressure
            // equation carries the sound, so a low-Mach flow marches at its
            // own speed, the reference speed of low-Mach preconditioning
            // (Weiss & Smith 1995) min(c, max(|u|, 0.3 U_max, 10⁻³ c,
            // √(|δp|/ρ))): a share of the largest speed is its cut-off (a
            // jet's still surroundings march with the sound of the jet), the
            // pressure jump δp across the face brings the sound back where
            // a wave runs through slow gas
            let u_r = c_f.min(u_f.max(u_max).max(SPEED_FLOOR * c_f).max(u_p));
            // the Courant number of the face: that of the sound where U is
            // the speed of sound, that of the flow where it is the flow's
            let m_r = if c_f > 0.0 { (u_r / c_f).min(1.0) } else { 0.0 };
            let rate = (conv + u_r * area) / (co_ac + (co - co_ac) * (1.0 - m_r));
            if rate.is_finite() {
                face_rate[f] = rate;
            }
            if (conv / co).is_finite() {
                face_conv[f] = conv / co;
            }
        }
        let mut sum = vec![0.0; nc];
        crate::compressible::add_by_cell(d, &mut sum, &face_rate, &face_rate);
        let mut sum_conv = vec![0.0; nc];
        crate::compressible::add_by_cell(d, &mut sum_conv, &face_conv, &face_conv);
        let ls = self.local.as_deref_mut().expect("local step");
        ls.k_start = k_start;
        let mut host = vec![0.0; nc];
        let turb: Vec<f64> = (0..nc)
            .map(|c| {
                let conv = sum_conv[c] / d.cell_volume[c];
                // the bound of still gas (D455): the reference speed
                // across the longest side of the cell
                let floor = if a_min[c].is_finite() && a_min[c] > 0.0 {
                    u_max / co / (d.cell_volume[c] / a_min[c])
                } else {
                    0.0
                };
                conv.max(floor) / ls.damp[c].max(1e-12)
            })
            .collect();
        let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
        for c in 0..nc {
            let v = d.cell_volume[c];
            // a cell without any rate (no flow, no sound): the step of the
            // largest neighbour scale stays bounded by the relaxation
            let inv = if sum[c] > 0.0 { sum[c] / v } else { 0.0 } / ls.damp[c].max(1e-12);
            host[c] = inv;
            if inv > 0.0 {
                lo = lo.min(1.0 / inv);
                hi = hi.max(1.0 / inv);
            }
        }
        if let Some(comm) = self.dev.comm() {
            lo = comm.min(lo);
            hi = comm.max(hi);
        }
        ls.range = (lo, hi);
        let (inv_dt, energy, turb_buf) = ls.bufs.expect("buffers of the step per cell");
        self.dev.upload(turb_buf, &turb)?;
        self.dev.upload(inv_dt, &host)?;
        ls.host = self.dev.download_with_halo(inv_dt)?;
        // the energy row: (ρ c_p)_P V_P/Δτ_P
        let energy_on = self.settings.pseudo_time.energy;
        let cp = den.specific_heat();
        let cap: Vec<f64> = (0..nc)
            .map(|c| {
                let tc = t.get(c).copied().unwrap_or(f64::NAN);
                let r = rho.get(c).copied().unwrap_or(0.0);
                let e = r * cp.at(tc) * d.cell_volume[c] * host[c];
                if e.is_finite() { e } else { 0.0 }
            })
            .collect();
        self.dev.upload(energy, &cap)?;
        if let Some(sc) = self.scalars.as_mut() {
            sc.energy_pseudo = energy_on.then_some(energy);
        }
        Ok(Some(inv_dt))
    }

    /// D̂ of the coupled preconditioner with the step per cell:
    /// min(D^C, V/((1 − α) a_P/α + ρ_P V_P/(α Δτ_P))), as
    /// [`foehncraft_kernels::flow::schur_diagonal`] with the density and
    /// the step of each cell.
    pub(crate) fn local_step_dhat(
        &mut self,
        dhat: Buf,
        alpha: f64,
        ds: Buf,
        dc: Buf,
    ) -> Result<()> {
        let ds = self.dev.download_with_halo(ds)?;
        let dc = self.dev.download_with_halo(dc)?;
        let (Some(ls), Some(den)) = (self.local.as_deref(), self.density.as_deref()) else {
            return Ok(());
        };
        let out: Vec<f64> = (0..ds.len())
            .map(|c| {
                let b = den.rho.get(c).copied().unwrap_or(0.0)
                    * ls.host.get(c).copied().unwrap_or(0.0)
                    / alpha;
                k::schur_diagonal(1.0 - alpha, b, ds[c], dc[c])
            })
            .collect();
        self.dev.upload(dhat, &out)
    }

    /// The pseudo-time storage of the kinetic energy for the energy row
    /// (stage AS9a): K = ½|u|² per own cell at the start of the outer
    /// iteration and 1/Δτ_P, when the step per cell holds the energy.
    pub(crate) fn local_step_kinetic(&self) -> Option<(&[f64], &[f64])> {
        self.local
            .as_deref()
            .filter(|ls| {
                ls.bufs.is_some()
                    && !ls.host.is_empty()
                    && !ls.k_start.is_empty()
                    && self.settings.pseudo_time.energy
                    && self.local_step_on()
            })
            .map(|ls| (ls.k_start.as_slice(), ls.host.as_slice()))
    }

    /// The storage ψ V/Δτ_P of the continuity row of cell `c` per ψ V
    /// (1/Δτ_P), or `None` without the step per cell.
    pub(crate) fn local_step_storage(&self) -> Option<&[f64]> {
        self.local
            .as_deref()
            .filter(|ls| ls.bufs.is_some() && !ls.host.is_empty() && self.local_step_on())
            .map(|ls| ls.host.as_slice())
    }

    /// The device buffer behind [`Flow::local_step_storage`] (the same
    /// values; GPU plan G1b), or `None` without the step per cell.
    pub(crate) fn local_step_storage_buf(&self) -> Option<Buf> {
        self.local
            .as_deref()
            .filter(|ls| !ls.host.is_empty() && self.local_step_on())
            .and_then(|ls| ls.bufs.map(|b| b.0))
    }

    /// The buffer of 1/Δτ_P per cell for the turbulence equations, if the
    /// step per cell is on: the convective share Σ_f |u·S|/(Co V) alone
    /// (they take min(Δτ_P, c_T T)).
    pub(crate) fn local_step_cells(&self) -> Option<Buf> {
        self.local
            .as_deref()
            .filter(|_| self.local_step_on())
            .and_then(|ls| ls.bufs)
            .map(|b| b.2)
    }

    /// The step per cell of a restart file (stage AS9a): the Courant
    /// number, R₀ (< 0: none), the outer iterations that limited cells
    /// and the factors of the step per own cell.
    pub(crate) fn local_step_restore(
        &mut self,
        courant: f64,
        r0: f64,
        limited: f64,
        damp: Option<&[f64]>,
    ) {
        let nc = self.disc.n_cells;
        let ls = self.local_state();
        ls.courant = courant;
        ls.r0 = (r0 >= 0.0).then_some(r0);
        ls.iterations_limited = limited as usize;
        if let Some(d) = damp
            && d.len() >= nc
        {
            ls.damp = d[..nc].to_vec();
        }
    }

    /// After a rewind to the last valid state: the positivity starts its
    /// history again.
    pub(crate) fn local_step_rewind(&mut self) {
        if let Some(ls) = self.local.as_deref_mut() {
            ls.p_prev.clear();
            ls.t_prev.clear();
            ls.counts = LimitCounts::default();
        }
    }

    /// The state of the step per cell and of the positivity, made on first
    /// use.
    fn local_state(&mut self) -> &mut LocalStep {
        let nc = self.disc.n_cells;
        let s = &self.settings.pseudo_time;
        let courant = s.courant_start_in_force().min(s.courant_in_force());
        self.local.get_or_insert_with(|| {
            Box::new(LocalStep {
                courant,
                r0: None,
                damp: vec![1.0; nc],
                hit: vec![false; nc],
                k_start: Vec::new(),
                bufs: None,
                host: Vec::new(),
                range: (0.0, 0.0),
                p_prev: Vec::new(),
                t_prev: Vec::new(),
                counts: LimitCounts::default(),
                last: LimitCounts::default(),
                iterations_limited: 0,
            })
        })
    }

    /// After an outer iteration: the next Courant number of the ramp from
    /// the largest scaled residual `r`, and the counts of the positivity.
    pub(crate) fn local_step_finish(&mut self, r: f64) {
        let s = self.settings.pseudo_time.clone();
        let comm = self.dev.comm();
        let Some(ls) = self.local.as_deref_mut() else {
            return;
        };
        let mut counts = std::mem::take(&mut ls.counts);
        // on ranks the counts of all ranks and the worst cell of any
        // (collective: every rank finishes every outer iteration)
        if let Some(comm) = comm {
            let mut n = [
                counts.pressure_limited as i64,
                counts.temperature_limited as i64,
                counts.clipped as i64,
            ];
            comm.all_sum_i64(&mut n);
            let w = counts
                .worst
                .map_or([-1.0, 0.0, 0.0, 0.0], |(_, x, f)| [f, x[0], x[1], x[2]]);
            let all = comm.all_gather_vec_f64(&w);
            counts = LimitCounts {
                pressure_limited: n[0] as usize,
                temperature_limited: n[1] as usize,
                clipped: n[2] as usize,
                worst: all
                    .iter()
                    .filter(|v| v.len() == 4 && v[0] >= 0.0)
                    .max_by(|a, b| a[0].total_cmp(&b[0]))
                    .map(|v| (usize::MAX, [v[1], v[2], v[3]], v[0])),
            };
        }
        if counts.any() {
            ls.iterations_limited += 1;
        }
        ls.last = counts;
        // the step of a limited cell is halved (down to DAMP_MIN), and
        // grows back by 2 per outer iteration without a limit
        for (d, h) in ls.damp.iter_mut().zip(ls.hit.iter_mut()) {
            *d = if *h {
                (*d * 0.5).max(DAMP_MIN)
            } else {
                (*d * 2.0).min(1.0)
            };
            *h = false;
        }
        let (start, max) = (
            s.courant_start_in_force().min(s.courant_in_force()),
            s.courant_in_force(),
        );
        if !r.is_finite() || r <= 0.0 {
            return;
        }
        let r0 = *ls.r0.get_or_insert(r);
        ls.courant = (start * r0 / r).clamp(start, max.max(start));
    }

    /// The acoustic Courant number of the outer iteration (D454): from
    /// `courant_acoustic_start` a0 to `courant_acoustic` a1 in N =
    /// `courant_acoustic_ramp` outer iterations, a0 (a1/a0)^min(n/N, 1).
    /// The ramp follows the count of outer iterations, not the residuals:
    /// those of a jet start fall by a factor 100 in its first 60 outer
    /// iterations, so a ramp tied to them (as that of `courant`) is at a1
    /// before the starting jet has left the nozzle. The count goes on
    /// across a restart, so a continued run takes the steps of the run
    /// without a stop.
    pub(crate) fn acoustic_courant_of_step(&self) -> f64 {
        let s = &self.settings.pseudo_time;
        let (a0, a1) = (
            s.courant_acoustic_start_in_force(),
            s.courant_acoustic_in_force(),
        );
        acoustic_ramp(a0, a1, s.courant_acoustic_ramp_in_force(), self.iteration)
    }

    /// The step per cell as the run report shows it: the Courant number
    /// and the smallest and largest Δτ_P of the last outer iteration.
    pub fn local_step_report(&self) -> Option<(f64, f64, f64)> {
        self.local
            .as_deref()
            .filter(|ls| ls.bufs.is_some())
            .map(|ls| (ls.courant, ls.range.0, ls.range.1))
    }

    /// The counts of the positivity of the last complete outer iteration
    /// and the number of outer iterations with any (CMP013).
    pub fn limit_counts(&self) -> Option<(LimitCounts, usize)> {
        self.local
            .as_deref()
            .map(|ls| (ls.last, ls.iterations_limited))
    }

    /// The positivity of a steady all-speed run at a density refresh: the
    /// pressure and the temperature `t` (with the halo) of the new state
    /// limited on the device; returns the temperature with the halo.
    pub(crate) fn positivity_fields(&mut self, t: Vec<f64>) -> Result<Vec<f64>> {
        if !self.positivity_on() || self.cht.is_some() {
            return Ok(t);
        }
        let (Some(p_op), Some(phi)) = (
            self.compressible.as_deref().map(|s| s.p_op),
            self.scalars.as_ref().and_then(|s| s.energy_phi()),
        ) else {
            return Ok(t);
        };
        let nc = self.disc.n_cells;
        let p_buf = self.f.p;
        let mut p = self.dev.download(p_buf)?;
        let mut tc = t[..nc.min(t.len())].to_vec();
        let mut changed = self.positivity(&mut p, p_op, &mut tc);
        // on ranks every rank uploads when any changed (the uploads swap
        // the halo: collective)
        if let Some(comm) = self.dev.comm() {
            changed = comm.max(f64::from(u8::from(changed))) > 0.0;
        }
        let one_rank = self.dev.comm().is_none();
        if !changed {
            // (the pressure factor of this refresh takes the same values,
            // one rank, GPU plan G1c)
            self.keep_refresh_pressure(Some(p));
            return Ok(t);
        }
        self.dev.upload(p_buf, &p[..nc.min(p.len())])?;
        self.dev.upload(phi, &tc)?;
        if one_rank && p.len() == nc && tc.len() == t.len() {
            // (one rank: the device holds what was uploaded, no halo)
            self.keep_refresh_pressure(Some(p));
            return Ok(tc);
        }
        self.dev.download_with_halo(phi)
    }

    /// The positivity of a steady all-speed run (D451): the absolute
    /// pressure `p` (relative to `p_op`, own cells first) and the
    /// temperature `t` of the new state, cut and clipped in place against
    /// the last accepted state; returns whether a value changed.
    pub(crate) fn positivity(&mut self, p: &mut [f64], p_op: f64, t: &mut [f64]) -> bool {
        if !self.positivity_on() {
            return false;
        }
        let lim = self.settings.limits.clone();
        let nc = self.disc.n_cells.min(p.len()).min(t.len());
        let p_min = lim
            .pressure_min
            .unwrap_or(DEFAULT_PRESSURE_MIN_FRACTION * p_op);
        let rate = lim.positivity_rate;
        self.local_state();
        let cent = &self.disc.cell_centroid;
        let Some(ls) = self.local.as_deref_mut() else {
            return false;
        };
        let mut counts = LimitCounts::default();
        let mut changed = false;
        let first = ls.p_prev.len() != nc || ls.t_prev.len() != nc;
        for c in 0..nc {
            let mut pa = p_op + p[c];
            let mut tc = t[c];
            if !pa.is_finite() || !tc.is_finite() {
                // not finite: the run fails (CMP003) and D63 writes the last
                // valid state
                continue;
            }
            let prev = (!first).then(|| (ls.p_prev[c], ls.t_prev[c]));
            let l = limit_cell(
                pa,
                tc,
                prev,
                rate,
                (p_min, lim.temperature_min, lim.temperature_max),
            );
            (pa, tc) = (l.pressure, l.temperature);
            counts.pressure_limited += usize::from(l.pressure_cut);
            counts.temperature_limited += usize::from(l.temperature_cut);
            counts.clipped += usize::from(l.clipped);
            if l.pressure_cut || l.temperature_cut || l.clipped {
                ls.hit[c] = true;
            }
            if (l.pressure_cut || l.temperature_cut) && counts.worst.is_none_or(|w| l.fall > w.2) {
                counts.worst = Some((c, [cent.x[c], cent.y[c], cent.z[c]], l.fall));
            }
            if pa != p_op + p[c] {
                p[c] = pa - p_op;
                changed = true;
            }
            if tc != t[c] {
                t[c] = tc;
                changed = true;
            }
        }
        ls.p_prev = (0..nc).map(|c| p_op + p[c]).collect();
        ls.t_prev = t[..nc].to_vec();
        ls.counts.add(&counts);
        changed
    }
}

/// The positivity of one cell (D451).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellLimit {
    /// The absolute pressure after the limits (Pa).
    pub pressure: f64,
    /// The temperature after the limits (K).
    pub temperature: f64,
    /// The pressure fall was cut to the positivity rate.
    pub pressure_cut: bool,
    /// The temperature fall was cut to the positivity rate.
    pub temperature_cut: bool,
    /// A value was set to a limit of `[solver.limits]`.
    pub clipped: bool,
    /// The larger relative fall of the two that was cut (0: none).
    pub fall: f64,
}

/// Cuts the fall of the absolute pressure `p` and the temperature `t` of a
/// cell against its last accepted values `prev` to the `rate` (a fall of
/// more than `rate` times the old value becomes exactly that), then clips
/// to `(p_min, t_min, t_max)`.
pub fn limit_cell(
    p: f64,
    t: f64,
    prev: Option<(f64, f64)>,
    rate: f64,
    (p_min, t_min, t_max): (f64, f64, f64),
) -> CellLimit {
    let mut l = CellLimit {
        pressure: p,
        temperature: t,
        pressure_cut: false,
        temperature_cut: false,
        clipped: false,
        fall: 0.0,
    };
    if let Some((p0, t0)) = prev.filter(|_| rate > 0.0) {
        if p0 > 0.0 && p < (1.0 - rate) * p0 {
            l.fall = (p0 - p) / p0;
            l.pressure = (1.0 - rate) * p0;
            l.pressure_cut = true;
        }
        if t0 > 0.0 && t < (1.0 - rate) * t0 {
            l.fall = l.fall.max((t0 - t) / t0);
            l.temperature = (1.0 - rate) * t0;
            l.temperature_cut = true;
        }
    }
    if l.pressure < p_min {
        l.pressure = p_min;
        l.clipped = true;
    }
    if l.temperature < t_min {
        l.temperature = t_min;
        l.clipped = true;
    } else if l.temperature > t_max {
        l.temperature = t_max;
        l.clipped = true;
    }
    l
}

/// The cells of `c` in words: "3 pressure falls cut, 1 temperature fall cut,
/// 0 clipped".
pub fn limit_summary(c: &LimitCounts) -> String {
    let mut s = format!(
        "{} pressure fall{} cut, {} temperature fall{} cut, {} value{} clipped",
        c.pressure_limited,
        if c.pressure_limited == 1 { "" } else { "s" },
        c.temperature_limited,
        if c.temperature_limited == 1 { "" } else { "s" },
        c.clipped,
        if c.clipped == 1 { "" } else { "s" },
    );
    if let Some((_, x, f)) = c.worst {
        s.push_str(&format!(
            "; largest fall {:.0} % at ({:.4e}, {:.4e}, {:.4e}) m",
            100.0 * f,
            x[0],
            x[1],
            x[2]
        ));
    }
    s
}

/// The log line of an outer iteration that limited cells (CMP013).
pub fn limit_line(c: &LimitCounts, iteration: usize) -> String {
    format!(
        "{}: outer iteration {iteration}: {} ([solver.limits]; the pseudo-time step of those \
         cells was cut)",
        crate::diag::CMP_POSITIVITY,
        limit_summary(c)
    )
}

/// The acoustic Courant number of outer iteration `n` of a ramp of `ramp`
/// iterations from `a0` to `a1`: a0 (a1/a0)^min(n/ramp, 1); `a1` without
/// a ramp or when `a1` is not above `a0`.
pub(crate) fn acoustic_ramp(a0: f64, a1: f64, ramp: usize, n: usize) -> f64 {
    if a1 <= a0 || ramp == 0 {
        return a1;
    }
    a0 * (a1 / a0).powf((n as f64 / ramp as f64).min(1.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_acoustic_courant_number_grows_geometrically_to_its_end() {
        // from 5 at the start to 20 in 500 outer iterations, the geometric mean half way
        assert_eq!(acoustic_ramp(5.0, 20.0, 500, 0), 5.0);
        assert!((acoustic_ramp(5.0, 20.0, 500, 250) - 10.0).abs() < 1e-12);
        assert!((acoustic_ramp(5.0, 20.0, 500, 500) - 20.0).abs() < 1e-12);
        assert!((acoustic_ramp(5.0, 20.0, 500, 5000) - 20.0).abs() < 1e-12);
        // no ramp, or a start at or above the end: the end from the first iteration
        assert_eq!(acoustic_ramp(5.0, 20.0, 0, 0), 20.0);
        assert_eq!(acoustic_ramp(20.0, 20.0, 500, 0), 20.0);
        assert_eq!(acoustic_ramp(30.0, 20.0, 500, 0), 20.0);
        // it never falls
        let mut last = 0.0;
        for n in 0..600 {
            let a = acoustic_ramp(5.0, 20.0, 500, n);
            assert!(a >= last && a <= 20.0);
            last = a;
        }
    }

    const LIMITS: (f64, f64, f64) = (101.325, 10.0, 5000.0);

    /// A fall within the rate passes, a larger one is cut to exactly the
    /// rate and counted, a rise is never cut (D451).
    #[test]
    fn falls_are_cut_to_the_rate() {
        let prev = Some((1.0e5, 300.0));
        let ok = limit_cell(0.85e5, 250.0, prev, 0.2, LIMITS);
        assert_eq!((ok.pressure, ok.temperature), (0.85e5, 250.0));
        assert!(!ok.pressure_cut && !ok.temperature_cut && !ok.clipped);
        let cut = limit_cell(0.5e5, 100.0, prev, 0.2, LIMITS);
        assert_eq!((cut.pressure, cut.temperature), (0.8e5, 240.0));
        assert!(cut.pressure_cut && cut.temperature_cut && !cut.clipped);
        assert!((cut.fall - 2.0 / 3.0).abs() < 1e-12, "{}", cut.fall);
        let rise = limit_cell(9.0e5, 3000.0, prev, 0.2, LIMITS);
        assert_eq!((rise.pressure, rise.temperature), (9.0e5, 3000.0));
        assert!(!rise.pressure_cut && !rise.temperature_cut && !rise.clipped);
        // rate 0 and the first iteration (no last values): no cut
        for (prev, rate) in [(prev, 0.0), (None, 0.2)] {
            let l = limit_cell(0.5e5, 100.0, prev, rate, LIMITS);
            assert_eq!((l.pressure, l.temperature), (0.5e5, 100.0));
            assert!(!l.pressure_cut && !l.temperature_cut);
        }
    }

    /// A negative pressure or temperature becomes the lower limit, a hot
    /// spot the upper one, even where the rate cut first.
    #[test]
    fn values_are_clipped_to_the_limits() {
        let l = limit_cell(-3.0e4, -20.0, None, 0.2, LIMITS);
        assert_eq!((l.pressure, l.temperature), (101.325, 10.0));
        assert!(l.clipped && !l.pressure_cut);
        let hot = limit_cell(1.0e5, 7000.0, Some((1.0e5, 6000.0)), 0.2, LIMITS);
        assert_eq!(hot.temperature, 5000.0);
        assert!(hot.clipped);
        let both = limit_cell(50.0, 4.0, Some((100.0, 6.0)), 0.2, LIMITS);
        assert_eq!((both.pressure, both.temperature), (101.325, 10.0));
        assert!(both.pressure_cut && both.temperature_cut && both.clipped);
    }

    /// The ranges of `[solver.limits]` are checked.
    #[test]
    fn limit_settings_are_checked() {
        LimitSettings::default().validate().unwrap();
        for bad in [
            LimitSettings {
                positivity_rate: 1.0,
                ..Default::default()
            },
            LimitSettings {
                positivity_rate: -0.1,
                ..Default::default()
            },
            LimitSettings {
                pressure_min: Some(0.0),
                ..Default::default()
            },
            LimitSettings {
                temperature_min: 0.0,
                ..Default::default()
            },
            LimitSettings {
                temperature_min: 6000.0,
                ..Default::default()
            },
        ] {
            let e = bad.validate().unwrap_err();
            assert_eq!(
                crate::diag::of_error(&e).code,
                crate::diag::CASE_RANGE,
                "{bad:?}"
            );
        }
    }

    /// The CMP013 line names the counts and the worst cell.
    #[test]
    fn limit_line_names_counts_and_cell() {
        let c = LimitCounts {
            pressure_limited: 1,
            temperature_limited: 3,
            clipped: 0,
            worst: Some((7, [1.0, -0.5, 0.0], 0.46)),
        };
        let l = limit_line(&c, 450);
        assert!(l.starts_with("CMP013: outer iteration 450: 1 pressure fall cut, 3 temperature falls cut, 0 values clipped"), "{l}");
        assert!(
            l.contains("largest fall 46 %") && l.contains("(1.0000e0, -5.0000e-1, 0.0000e0) m"),
            "{l}"
        );
        assert!(c.any() && !LimitCounts::default().any());
    }
}
