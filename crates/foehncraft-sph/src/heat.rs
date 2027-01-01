//! The temperature of the particles (`[energy]`; step 42, PO4): conduction
//! between them, heat through the walls and the free surface, and the heat of
//! the friction.
//!
//! ```text
//! m c dT/dt = Σ_j 2 k V_i V_j (T_i − T_j) r·∇W/r² + Σ_walls q a + q_s a_s + μ γ̇² V,
//! ```
//!
//! the conduction of Cleary & Monaghan (1999, J. Comput. Phys. 148), which
//! keeps the heat. A particle near a wall has a share `a` of its area
//! ([`foehncraft_kernels::sph::heat`]); through it goes the heat flux of the
//! wall, or that of its temperature over the distance from the particle and,
//! where there is one, over the heat transfer coefficient in series. The
//! share of the free surface is 2 V |Σ V ∇W|, whose sum over the layers below
//! a flat surface is its area. The step is explicit: the time step stays
//! below the limit of the conduction.

use crate::Error;
use crate::case::{Case, SurfaceHeat, ViscousSpec, Wall};
use crate::solve::{GRAIN, Solver};
use foehncraft_core::Real;
use foehncraft_kernels::sph::{self, PairReal, View};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// The Stefan-Boltzmann constant (W/(m² K⁴)).
const SIGMA: f64 = 5.670_374_419e-8;
/// The largest time step times k/(ρ c h²).
const LIMIT: f64 = 0.1;
/// A particle with less of the free surface than this share of its own
/// cross-section is inside: what its neighbours lack is their disorder.
const INSIDE: f64 = 0.1;

/// The heat through a wall.
#[derive(Debug, Clone, Copy)]
enum Through {
    Nothing,
    /// Heat flux into the liquid (W/m²).
    Flux(f64),
    /// A temperature (K) behind a resistance (m² K/W).
    Film(f64, f64),
}

impl Through {
    fn of(w: &Wall) -> Self {
        let film = w.heat_transfer_coefficient.zip(w.ambient_temperature);
        match (w.temperature, w.heat_flux, film) {
            (Some(t), _, _) => Self::Film(t, 0.0),
            (_, Some(q), _) => Self::Flux(q),
            (_, _, Some((h, t))) if h > 0.0 => Self::Film(t, 1.0 / h),
            _ => Self::Nothing,
        }
    }
}

/// Heat that went into the liquid (J; in 2D per metre).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Heats {
    /// Through each wall, in case order.
    pub walls: Vec<f64>,
    /// Through the free surface.
    pub surface: f64,
    /// Of the friction.
    pub friction: f64,
    /// The time over which it came (s).
    pub time: f64,
}

/// The temperatures and the heat flows at a time.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct Warmth {
    /// Lowest, mean (by heat capacity) and highest temperature (K) of the
    /// liquid outside the nozzles.
    pub temperature: [f64; 3],
    /// Heat flows into the liquid (W; in 2D per metre), means since the row
    /// before: through each wall, through the free surface, of the friction.
    pub walls: Vec<f64>,
    /// See `walls`.
    pub surface: f64,
    /// See `walls`.
    pub friction: f64,
}

/// What the temperature of a run needs.
#[derive(Debug, Clone)]
pub(crate) struct Heat<R> {
    /// Conductivity and specific heat of the fluids.
    fluids: Vec<[f64; 2]>,
    walls: Vec<Through>,
    surface: Option<SurfaceHeat>,
    viscous: bool,
    /// The kernels read T less this.
    base: f64,
    /// (T, 0, 0, V), and (0, k).
    at: Vec<[R; 4]>,
    fluid: Vec<[R; 2]>,
    pub(crate) heats: Heats,
}

/// The largest time step of the conduction in the fluids of a case.
pub(crate) fn time_step(c: &Case, h: f64) -> f64 {
    if c.energy.is_none() {
        return f64::INFINITY;
    }
    (c.materials().iter())
        .map(|m| LIMIT * h * h * m.density * m.specific_heat / m.conductivity)
        .fold(f64::INFINITY, f64::min)
}

impl<R: PairReal> Heat<R> {
    pub(crate) fn of(c: &Case) -> Option<Self> {
        let e = c.energy.as_ref()?;
        let m = c.materials();
        Some(Self {
            fluids: m
                .iter()
                .map(|m| [m.conductivity, m.specific_heat])
                .collect(),
            walls: c.wall.iter().map(Through::of).collect(),
            surface: e.surface.clone(),
            viscous: e.viscous_heating && c.viscous() != ViscousSpec::Pairs,
            base: m[0].temperature,
            at: Vec::new(),
            fluid: Vec::new(),
            heats: Heats {
                walls: vec![0.0; c.wall.len()],
                ..Heats::default()
            },
        })
    }
}

/// What one particle gets in a step.
struct Gain {
    /// dT/dt (K/s).
    rate: f64,
    surface: f64,
    friction: f64,
}

impl<R: PairReal> Solver<R> {
    /// μ γ̇² V of particle `i`, from the strains and the viscosities of the
    /// step.
    fn friction_heat(&self, i: usize, volume: f64) -> f64 {
        let strain = self.pack.strain.as_chunks::<2>().0;
        let (Some(s), view) = (strain.get(i), self.force_view()) else {
            return 0.0;
        };
        let laws = self.friction.as_ref().and_then(|f| f.rate.get(i));
        let rate = laws.copied().unwrap_or_else(|| sph::shear_rate(s)).to_f64();
        let eta = match view.fluid.get(i) {
            Some(f) => f[1].to_f64(),
            None => 0.5 * self.params.viscosity2.to_f64(),
        };
        // (with the eddies, where there are some)
        let more = if self.friction.is_none() {
            1.0 + s[1][2].to_f64().max(0.0)
        } else {
            1.0
        };
        eta * more * rate * rate * volume
    }

    /// The temperatures after a step, with the particles halfway.
    pub(crate) fn warm(&mut self, dt: f64) -> Result<(), Error> {
        let Some(mut q) = self.heat.take() else {
            return Ok(());
        };
        let l = &self.liquid;
        let n = l.x.len();
        let p = &self.params;
        let fluid = |i: usize| q.fluids[l.kind.get(i).map_or(0, |k| usize::from(*k))];
        (0..n)
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| {
                let t = R::from_f64(l.t[i] - q.base);
                [t, R::ZERO, R::ZERO, self.pack.v[i][3]]
            })
            .collect_into_vec(&mut q.at);
        (0..n)
            .into_par_iter()
            .with_min_len(GRAIN)
            .map(|i| [R::ZERO, R::from_f64(fluid(i)[0])])
            .collect_into_vec(&mut q.fluid);
        let view = View {
            v: &q.at,
            fluid: &q.fluid,
            ..self.view()
        };
        let nw = q.walls.len();
        let parts: Vec<(Vec<Gain>, Vec<f64>)> = (0..n.div_ceil(GRAIN))
            .into_par_iter()
            .map(|k| {
                let mut walls = vec![0.0; nw];
                let gains = (k * GRAIN..((k + 1) * GRAIN).min(n))
                    .map(|i| {
                        if l.nozzle.get(i).is_some_and(|k| *k > 0) {
                            return Gain {
                                rate: 0.0,
                                surface: 0.0,
                                friction: 0.0,
                            };
                        }
                        let t = l.t[i];
                        let [conductivity, capacity] = fluid(i);
                        let mut through = 0.0;
                        let wall = |j: usize, area: R, away: R| {
                            let b = self.walls.wall[j] as usize;
                            let flux = match q.walls[b] {
                                Through::Nothing => return,
                                Through::Flux(f) => f,
                                Through::Film(other, film) => {
                                    (other - t) / (film + away.to_f64() / conductivity)
                                }
                            };
                            let w = area.to_f64() * flux;
                            walls[b] += w;
                            through += w;
                        };
                        let drift = l.drift[i].map(R::from_f64);
                        let g = sph::heat::<R, true>(i, p, &view, drift, wall);
                        let g = g.map(Real::to_f64);
                        let mass = l.mass(i, self.mass);
                        let volume = mass / l.rho[i];
                        let surface = q.surface.as_ref().map_or(0.0, |s| {
                            let bare = 2.0 * (g[2] * g[2] + g[3] * g[3] + g[4] * g[4]).sqrt();
                            if bare * self.limits.spacing < INSIDE {
                                return 0.0;
                            }
                            let a = s.ambient_temperature;
                            bare * volume
                                * (s.heat_transfer_coefficient * (a - t)
                                    + s.emissivity * SIGMA * (a.powi(4) - t.powi(4)))
                        });
                        let friction = if q.viscous {
                            self.friction_heat(i, volume)
                        } else {
                            0.0
                        };
                        Gain {
                            rate: (g[0] + through + surface + friction) / (mass * capacity) + g[1],
                            surface,
                            friction,
                        }
                    })
                    .collect();
                (gains, walls)
            })
            .collect();
        let h = &mut q.heats;
        h.time += dt;
        for (gains, walls) in &parts {
            for (a, b) in h.walls.iter_mut().zip(walls) {
                *a += dt * b;
            }
            h.surface += dt * gains.iter().map(|g| g.surface).sum::<f64>();
            h.friction += dt * gains.iter().map(|g| g.friction).sum::<f64>();
        }
        (self.liquid.t.par_chunks_mut(GRAIN))
            .zip(&parts)
            .for_each(|(t, (gains, _))| {
                for (t, g) in t.iter_mut().zip(gains) {
                    *t += dt * g.rate;
                }
            });
        self.heat = Some(q);
        Ok(())
    }

    /// The temperatures and the heat flows since the last call.
    pub(crate) fn warmth(&mut self) -> Option<Warmth> {
        let q = self.heat.as_mut()?;
        let l = &self.liquid;
        let (mut low, mut high, mut sum, mut all) = (f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0);
        for (i, t) in l.t.iter().enumerate() {
            if l.nozzle.get(i).is_some_and(|k| *k > 0) {
                continue;
            }
            let k = l.kind.get(i).map_or(0, |k| usize::from(*k));
            let c = l.mass(i, self.mass) * q.fluids[k][1];
            (low, high) = (low.min(*t), high.max(*t));
            sum += c * t;
            all += c;
        }
        let temperature = if all > 0.0 {
            [low, sum / all, high]
        } else {
            [q.base; 3]
        };
        let walls = vec![0.0; q.walls.len()];
        let h = std::mem::replace(
            &mut q.heats,
            Heats {
                walls,
                ..Heats::default()
            },
        );
        let over = 1.0 / h.time.max(1e-300);
        Some(Warmth {
            temperature,
            walls: h.walls.iter().map(|w| w * over).collect(),
            surface: h.surface * over,
            friction: h.friction * over,
        })
    }

    /// The temperatures for the particle files, with those of the walls.
    pub(crate) fn temperatures(&self, walls: bool) -> Vec<f64> {
        let Some(q) = &self.heat else {
            return Vec::new();
        };
        let mut t = self.liquid.t.clone();
        if walls {
            t.extend(self.walls.wall.iter().map(|b| match q.walls[*b as usize] {
                Through::Film(t, _) => t,
                _ => q.base,
            }));
        }
        t
    }
}
