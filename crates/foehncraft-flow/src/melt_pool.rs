//! `[energy.melting.pool]`: a melt pool below a moving heat source, on a
//! surface that stays flat (step 41, stage M4).
//!
//! - **The beam** `laser` puts A P into the surface with the density
//!   q(r) = 2 A P/(π w²) exp(−2 r²/w²), w half the diameter D4σ and r the
//!   distance to its axis, which moves with a constant velocity.
//! - **Losses** at the temperature T of the surface: radiation
//!   ε σ (T⁴ − T_a⁴), and the latent heat of the metal that evaporates into
//!   a gas at the pressure p_a, 0.82 L p_v √(M/(2 π R T)) with p_v = p_a
//!   exp(L M/R (1/T_b − 1/T)) (Knight 1979: 18 % of the vapour comes back).
//!   Both are linear in T within an energy solve.
//! - **Thermocapillary flow**: a surface tension that changes by dσ/dT
//!   pulls the melt along the surface with τ = f dσ/dT ∇_s T.
//!
//! T is that of the cells at the surface. The surface does not move: there
//! is no recoil pressure and no keyhole, so the depth of a pool holds while
//! it is about as deep as wide or less. The mass that evaporates is not
//! taken out of the melt.

use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};

/// Stefan–Boltzmann constant (W/(m² K⁴)).
const SIGMA: f64 = 5.670_374_419e-8;
/// Molar gas constant (J/(mol K)).
const GAS: f64 = 8.314_462_618;
/// The share of the free evaporation that leaves (Knight 1979).
const LEAVES: f64 = 0.82;

/// `[energy.melting.pool.laser]`: a beam with a Gaussian profile.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Laser {
    /// Power of the beam (W).
    pub power: f64,
    /// The share of the power that the surface takes up, 0 to 1.
    pub absorptivity: f64,
    /// Diameter D4σ of the beam at the surface (m), four standard
    /// deviations of its profile (the 1/e² diameter of a Gaussian beam).
    pub diameter: f64,
    /// Where the axis meets the surface at the time 0 (m).
    pub start: [f64; 3],
    /// Velocity of the beam (m/s).
    #[serde(default)]
    pub velocity: [f64; 3],
    /// The time at which the beam goes out (s); without it, it stays on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub until: Option<f64>,
}

/// `[energy.melting.pool.evaporation]`: the heat that vapour takes away.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Evaporation {
    /// Boiling temperature at `pressure` (K).
    pub boiling_temperature: f64,
    /// Latent heat of evaporation (J/kg).
    pub latent_heat: f64,
    /// Molar mass of the vapour (kg/mol).
    pub molar_mass: f64,
    /// Pressure of the gas above the pool (Pa; default 101325).
    #[serde(default = "atmosphere")]
    pub pressure: f64,
}

/// `[energy.melting.pool.surface_active]`: a trace element that gathers at
/// the surface, like sulphur or oxygen in a metal, and turns the slope of
/// the surface tension: σ = σ₀ + A (T − T_m) − R T Γ ln(1 + K a), K = k₁
/// exp(−ΔH/(R T)) (Sahoo, DebRoy & McNallan, Metall. Trans. B 19, 483-491, 1988), A the
/// slope of the clean metal `surface_tension_slope` (D610).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SurfaceActive {
    /// Activity a of the element in the melt (mass per cent).
    pub activity: f64,
    /// Surface excess Γ at saturation (mol/m²).
    pub excess: f64,
    /// Entropy factor k₁ of the segregation (1/mass per cent).
    pub entropy_factor: f64,
    /// Standard heat of adsorption ΔH (J/mol), negative.
    pub adsorption_heat: f64,
}

impl SurfaceActive {
    /// What the element adds to dσ/dT at the temperature `t` (N/(m K)).
    pub fn slope(&self, t: f64) -> f64 {
        let t = t.max(1.0);
        let e = self.adsorption_heat / (GAS * t);
        // (ln K a, so that a cold surface does not overflow)
        let x = (self.entropy_factor * self.activity).ln() - e;
        let covered = 1.0 / (1.0 + (-x).exp());
        let ln = if x > 30.0 { x } else { x.exp().ln_1p() };
        -self.excess * (GAS * ln + covered * self.adsorption_heat / t)
    }
}

fn atmosphere() -> f64 {
    101_325.0
}

fn room() -> f64 {
    293.15
}

/// `[energy.melting.pool]`: what acts on the surface of a melt pool.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PoolSection {
    /// The boundary that is the surface: a `slip-wall` or `symmetry`
    /// without a condition of the energy equation.
    pub surface: String,
    /// The beam that heats it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub laser: Option<Laser>,
    /// Emissivity of the surface, 0 to 1 (default 0: no radiation).
    #[serde(default)]
    pub emissivity: f64,
    /// Temperature of the surroundings (K; default 293.15).
    #[serde(default = "room")]
    pub ambient: f64,
    /// The heat of evaporation.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evaporation: Option<Evaporation>,
    /// dσ/dT of the melt (N/(m K)): negative for a clean metal, whose melt
    /// then flows from the hot middle to the rim (default 0: none).
    #[serde(default)]
    pub surface_tension_slope: f64,
    /// A trace element that turns the slope with the temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_active: Option<SurfaceActive>,
}

impl PoolSection {
    /// True when the values are in range.
    pub fn fits(&self) -> bool {
        let share = |x: f64| (0.0..=1.0).contains(&x);
        let up = |x: f64| x > 0.0 && x.is_finite();
        share(self.emissivity)
            && up(self.ambient)
            && self.surface_tension_slope.is_finite()
            && self.laser.as_ref().is_none_or(|l| {
                l.power >= 0.0
                    && l.power.is_finite()
                    && share(l.absorptivity)
                    && up(l.diameter)
                    && l.start.iter().chain(&l.velocity).all(|x| x.is_finite())
                    && l.until.is_none_or(f64::is_finite)
            })
            && self.surface_active.is_none_or(|a| {
                up(a.activity)
                    && up(a.excess)
                    && up(a.entropy_factor)
                    && a.adsorption_heat < 0.0
                    && a.adsorption_heat.is_finite()
            })
            && self.evaporation.is_none_or(|e| {
                up(e.boiling_temperature) && up(e.latent_heat) && up(e.molar_mass) && up(e.pressure)
            })
    }

    /// True when a surface tension pulls.
    pub fn pulls(&self) -> bool {
        self.surface_tension_slope != 0.0 || self.surface_active.is_some()
    }

    /// dσ/dT at the temperature `t` (N/(m K)).
    pub fn tension_slope(&self, t: f64) -> f64 {
        self.surface_tension_slope + self.surface_active.map_or(0.0, |a| a.slope(t))
    }

    /// The heat that leaves the surface at the temperature `t` (W/m²) and
    /// its change with `t`.
    pub fn loss(&self, t: f64) -> (f64, f64) {
        let t = t.max(1.0);
        let er = self.emissivity * SIGMA;
        let mut q = er * (t.powi(4) - self.ambient.powi(4));
        let mut dq = 4.0 * er * t.powi(3);
        if let Some(e) = &self.evaporation {
            let a = e.latent_heat * e.molar_mass / GAS;
            let p = e.pressure * (a * (1.0 / e.boiling_temperature - 1.0 / t)).exp();
            let m = LEAVES * p * (e.molar_mass / (2.0 * std::f64::consts::PI * GAS * t)).sqrt();
            q += e.latent_heat * m;
            dq += e.latent_heat * m * (a / t - 0.5) / t;
        }
        (q, dq)
    }
}

impl Laser {
    /// The heat that the surface with the unit normal `n` takes up at `x`
    /// and the time `t` (W/m²).
    pub fn flux(&self, x: [f64; 3], n: [f64; 3], t: f64) -> f64 {
        if self.until.is_some_and(|end| t > end) {
            return 0.0;
        }
        let d: [f64; 3] = std::array::from_fn(|i| x[i] - self.start[i] - self.velocity[i] * t);
        let along = d[0] * n[0] + d[1] * n[1] + d[2] * n[2];
        let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - along * along;
        let w2 = 0.25 * self.diameter * self.diameter;
        2.0 * self.absorptivity * self.power / (std::f64::consts::PI * w2) * (-2.0 * r2 / w2).exp()
    }
}

/// A face of the surface.
#[derive(Debug, Clone, Copy)]
struct Face {
    cell: u32,
    centre: [f64; 3],
    normal: [f64; 3],
    area: f64,
}

/// A face of a surface cell: the other cell or none, the area vector out of the
/// cell, the weight of the own cell.
type Neighbour = (Option<u32>, [f64; 3], f64);

/// The surface of the pool with what acts on it.
#[derive(Debug, Clone)]
pub struct Pool {
    settings: PoolSection,
    faces: Vec<Face>,
    /// Per face of the surface the faces of its cell.
    around: Vec<Vec<Neighbour>>,
    volume: Vec<f64>,
}

impl Pool {
    /// The faces of the boundary `settings.surface` of `mesh`.
    pub fn new(settings: PoolSection, mesh: &Mesh, geo: &Geometry) -> Self {
        let ni = mesh.neighbour.len();
        let minus = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let faces: Vec<Face> = (mesh.boundaries.iter())
            .filter(|p| p.name == settings.surface)
            .flat_map(|p| p.start..p.start + p.len)
            .map(|f| {
                let s = geo.face_area[f];
                let area = dot(s, s).sqrt();
                Face {
                    cell: mesh.owner[f],
                    centre: geo.face_centroid[f],
                    normal: s.map(|x| x / area.max(f64::MIN_POSITIVE)),
                    area,
                }
            })
            .collect();
        let mut at = std::collections::BTreeMap::<u32, Vec<usize>>::new();
        for (i, f) in faces.iter().enumerate() {
            at.entry(f.cell).or_default().push(i);
        }
        let mut around = vec![Vec::new(); faces.len()];
        for f in 0..mesh.owner.len() {
            let (o, n) = (mesh.owner[f], (f < ni).then(|| mesh.neighbour[f]));
            let s = geo.face_area[f];
            let xf = geo.face_centroid[f];
            let reach = |c: u32| dot(minus(xf, geo.cell_centroid[c as usize]), s).abs();
            // the share of the owner in the value of the face
            let w = n.map_or(1.0, |n| {
                let (a, b) = (reach(o), reach(n));
                if a + b > 0.0 { b / (a + b) } else { 0.5 }
            });
            for &i in at.get(&o).into_iter().flatten() {
                around[i].push((n, s, w));
            }
            for &i in n.and_then(|n| at.get(&n)).into_iter().flatten() {
                around[i].push((Some(o), s.map(|x| -x), 1.0 - w));
            }
        }
        let volume = (faces.iter())
            .map(|f| geo.cell_volume[f.cell as usize])
            .collect();
        Self {
            settings,
            faces,
            around,
            volume,
        }
    }

    /// The heat of the surface at the time `time` and the cell temperatures
    /// `t`: the rows (cell, Q + G T*, G) and Q per row (W, W/K).
    pub(crate) fn heat(&self, time: f64, t: &[f64]) -> crate::scalar::RadiationRows {
        (self.faces.iter())
            .map(|f| {
                let now = t[f.cell as usize];
                let (loss, slope) = self.settings.loss(now);
                let laser = self.settings.laser.as_ref();
                let q = (laser.map_or(0.0, |l| l.flux(f.centre, f.normal, time)) - loss) * f.area;
                let g = slope * f.area;
                ((f.cell, q + g * now, g), q)
            })
            .unzip()
    }

    /// True when a surface tension pulls.
    pub fn pulls(&self) -> bool {
        self.settings.pulls()
    }

    /// The pull of the surface tension on the melt per face (cell, force in
    /// N) with the liquid fraction `f`; empty without a slope.
    pub fn pull(&self, t: &[f64], f: &[f64]) -> Vec<(u32, [f64; 3])> {
        if !self.pulls() {
            return Vec::new();
        }
        (self.faces.iter().zip(&self.around).zip(&self.volume))
            .filter(|((s, _), _)| f[s.cell as usize] > 0.0)
            .map(|((s, around), v)| {
                let own = t[s.cell as usize];
                let mut g = [0.0; 3];
                for &(other, area, w) in around {
                    let there = other.map_or(own, |c| t[c as usize]);
                    let at = w * own + (1.0 - w) * there;
                    for i in 0..3 {
                        g[i] += (at - own) * area[i] / v;
                    }
                }
                let n = s.normal;
                let out = g[0] * n[0] + g[1] * n[1] + g[2] * n[2];
                let k = self.settings.tension_slope(own) * f[s.cell as usize] * s.area;
                (s.cell, std::array::from_fn(|i| k * (g[i] - out * n[i])))
            })
            .collect()
    }
}

/// Checks `[energy.melting.pool]` (MEL001, MEL002).
pub fn validate(case: &crate::case::FlowCase, s: &PoolSection) -> anyhow::Result<()> {
    use crate::bc::BoundaryCondition as B;
    crate::need!(
        s.fits(),
        MELTING,
        "[energy.melting.pool] needs 0 ≤ emissivity ≤ 1, ambient > 0; `laser` a power ≥ 0, 0 ≤ \
         absorptivity ≤ 1 and a diameter > 0; `evaporation` values > 0"
    );
    let bc = case.boundary.get(&s.surface);
    crate::need!(
        matches!(bc, Some(B::SlipWall | B::Symmetry)),
        MELTING,
        "[energy.melting.pool] surface = {:?} has to be a boundary of type slip-wall or symmetry",
        s.surface
    );
    crate::need!(
        !case.boundary_energy.contains_key(&s.surface),
        MELTING,
        "[energy.melting.pool] gives the heat of its surface {:?}: no [boundary.{}.energy] beside \
         it",
        s.surface,
        s.surface
    );
    crate::need!(
        case.vof.is_empty() && case.radiation.is_none() && (!s.pulls() || case.regions.is_empty()),
        MELTING_UNSUPPORTED,
        "[energy.melting.pool] works on a flat surface without [vof] and without [radiation] \
         (its emissivity gives the radiation), and its flow by surface tension without solid \
         [regions]: let the plate be the part of the melting material that is not yet melted"
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn steel() -> PoolSection {
        PoolSection {
            surface: "top".into(),
            laser: Some(Laser {
                power: 200.0,
                absorptivity: 0.4,
                diameter: 1.0e-4,
                start: [0.0; 3],
                velocity: [1.0, 0.0, 0.0],
                until: Some(1.0e-3),
            }),
            emissivity: 0.3,
            ambient: 300.0,
            evaporation: Some(Evaporation {
                boiling_temperature: 3000.0,
                latent_heat: 6.0e6,
                molar_mass: 0.056,
                pressure: 101_325.0,
            }),
            surface_tension_slope: -4.0e-4,
            surface_active: None,
        }
    }

    /// The profile holds A P, moves with the beam and goes out.
    #[test]
    fn the_beam_holds_its_power() {
        let s = steel();
        let l = s.laser.as_ref().unwrap();
        let (n, h) = ([0.0, 0.0, 1.0], 1.0e-5);
        let mut sum = 0.0;
        for i in -30..30 {
            for j in -30..30 {
                let x = [
                    5.0e-4 + (f64::from(i) + 0.5) * h,
                    (f64::from(j) + 0.5) * h,
                    0.0,
                ];
                sum += l.flux(x, n, 5.0e-4) * h * h;
            }
        }
        assert!((sum / 80.0 - 1.0).abs() < 1e-9, "{sum}");
        assert_eq!(l.flux([1.0e-3, 0.0, 0.0], n, 1.1e-3), 0.0);
    }

    /// The slope of the losses is that of the losses, and at the boiling
    /// point the vapour takes 0.82 L p √(M/(2πRT)).
    #[test]
    fn the_losses_have_their_slope() {
        let s = steel();
        for t in [900.0, 2000.0, 3000.0, 3300.0] {
            let d = 1.0e-3;
            let found = (s.loss(t + d).0 - s.loss(t - d).0) / (2.0 * d);
            assert!((s.loss(t).1 / found - 1.0).abs() < 1e-6, "{t}");
        }
        let dry = PoolSection {
            evaporation: None,
            ..s.clone()
        };
        let vapour = s.loss(3000.0).0 - dry.loss(3000.0).0;
        let exact =
            0.82 * 6.0e6 * 101_325.0 * (0.056 / (2.0 * std::f64::consts::PI * GAS * 3000.0)).sqrt();
        assert!((vapour / exact - 1.0).abs() < 1e-12);
        assert!(!PoolSection { ambient: 0.0, ..s }.fits());
    }

    /// The slope that a trace element adds is the derivative of its share of
    /// the surface tension; it turns the pull of a clean metal round when
    /// cold and leaves it when hot.
    #[test]
    fn a_surface_active_element_turns_the_slope() {
        let a = SurfaceActive {
            activity: 0.007,
            excess: 1.5e-5,
            entropy_factor: 0.00318,
            adsorption_heat: -1.47e5,
        };
        let share = |t: f64| {
            let k = a.entropy_factor * (-a.adsorption_heat / (GAS * t)).exp();
            -GAS * t * a.excess * (k * a.activity).ln_1p()
        };
        for t in [300.0, 1600.0, 2200.0, 3000.0] {
            let d = 1.0e-2;
            let found = (share(t + d) - share(t - d)) / (2.0 * d);
            assert!((a.slope(t) / found - 1.0).abs() < 1e-6, "{t}: {found}");
        }
        let s = PoolSection {
            surface_tension_slope: -1.1e-4,
            surface_active: Some(a),
            ..steel()
        };
        assert!(s.fits() && s.pulls());
        assert!(s.tension_slope(1650.0) > 0.0 && s.tension_slope(3000.0) < 0.0);
        let bad = SurfaceActive { activity: 0.0, ..a };
        assert!(
            !PoolSection {
                surface_active: Some(bad),
                ..s
            }
            .fits()
        );
    }
}
