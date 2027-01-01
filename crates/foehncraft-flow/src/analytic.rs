//! Exact solutions and reference data of the stage-4 verification and
//! validation cases (D45):
//!
//! - uniform flow (the exact solution between slip walls, D29);
//! - plane Couette flow between two walls, the upper one moving in x;
//! - plane Poiseuille flow between two walls at rest, driven by a pressure
//!   drop in x;
//! - plane flow between two walls of a fluid with a viscosity law
//!   (step 41);
//! - Hagen–Poiseuille flow in a pipe along the x axis (the axisymmetric
//!   check on wedge meshes, D29);
//! - the lid-driven cavity centre-line velocities of Ghia, Ghia & Shin
//!   (1982), tables I and II, Re = 100 and 1000;
//! - the decaying Taylor–Green vortex in two dimensions (Taylor & Green
//!   1937), an exact transient solution of the Navier–Stokes equations
//!   (stage 5);
//! - the reference ranges of the flow around a cylinder in a channel of
//!   Schäfer & Turek (1996), cases 2D-1 (Re 20, steady) and 2D-2 (Re 100,
//!   periodic);
//! - the shock tube: the exact solution of the Riemann problem of an ideal
//!   gas (Toro 2009, chapter 4; step 33).

use foehncraft_kernels::plastics::ViscosityLaw;
use serde::{Deserialize, Serialize};

/// An exact solution, `[analytic]`. The walls are the planes y = `lower`
/// and y = `upper`; the flow is in x.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(tag = "type", rename_all = "kebab-case", deny_unknown_fields)]
pub enum Analytic {
    /// Uniform flow: u = U, p constant (exact between slip walls).
    Uniform {
        /// The velocity U (m/s).
        #[serde(default = "unit_x")]
        velocity: [f64; 3],
        /// The constant pressure (Pa).
        #[serde(default)]
        pressure: f64,
        /// Length scale of the Reynolds number (m).
        #[serde(default = "one")]
        length: f64,
    },
    /// Plane Couette flow: u = U (y − y₀)/(y₁ − y₀), p constant.
    Couette {
        /// y of the wall at rest.
        #[serde(default)]
        lower: f64,
        /// y of the moving wall.
        #[serde(default = "one")]
        upper: f64,
        /// Speed of the upper wall U (m/s).
        #[serde(default = "one")]
        wall_velocity: f64,
        /// The constant pressure (Pa).
        #[serde(default)]
        pressure: f64,
    },
    /// Plane Couette flow with the viscosity μ = μ₀ (1 + a (y − y₀)) (an
    /// expression of y, D53): the shear stress is constant, so
    /// u = U ln(1 + a (y − y₀)) / ln(1 + a H), p constant. Verifies the
    /// viscosity per face of the property program (D94).
    CouetteViscosity {
        /// y of the wall at rest.
        #[serde(default)]
        lower: f64,
        /// y of the moving wall.
        #[serde(default = "one")]
        upper: f64,
        /// Speed of the upper wall U (m/s).
        #[serde(default = "one")]
        wall_velocity: f64,
        /// The relative viscosity gradient a (1/m).
        gradient: f64,
        /// The constant pressure (Pa).
        #[serde(default)]
        pressure: f64,
    },
    /// Plane Couette flow with transpiration: fluid enters through the
    /// lower wall and leaves through the upper one at the normal speed V
    /// (the wall mass flux of D124 W3), u = U (1 − e^{Re_w η})/(1 − e^{Re_w}),
    /// v = V, η = (y − y₀)/H, Re_w = V H/ν, p constant (an exact solution
    /// of the Navier–Stokes equations; Schlichting & Gersten, Boundary-Layer
    /// Theory, 2017, §5.2).
    CouetteTranspiration {
        /// y of the wall at rest (blowing).
        #[serde(default)]
        lower: f64,
        /// y of the moving wall (suction).
        #[serde(default = "one")]
        upper: f64,
        /// Speed of the upper wall U (m/s).
        #[serde(default = "one")]
        wall_velocity: f64,
        /// The transpiration speed V (m/s), > 0 from the lower to the
        /// upper wall.
        transpiration_velocity: f64,
        /// The constant pressure (Pa).
        #[serde(default)]
        pressure: f64,
        /// Kinematic viscosity ν (m²/s), set by the case from `[fluid]`.
        #[serde(default)]
        nu: f64,
    },
    /// Plane Poiseuille flow: u = 6 U_m η (1 − η), η = (y − y₀)/H,
    /// p = p_out + G (x_out − x) with G = 12 μ U_m / H².
    Poiseuille {
        /// y of the lower wall.
        #[serde(default)]
        lower: f64,
        /// y of the upper wall.
        #[serde(default = "one")]
        upper: f64,
        /// Mean velocity U_m (m/s).
        #[serde(default = "one")]
        mean_velocity: f64,
        /// Dynamic viscosity μ (Pa s), for the pressure gradient (set by the
        /// case from `[fluid]`).
        #[serde(default)]
        viscosity: f64,
        /// x of the outlet.
        #[serde(default = "one")]
        x_outlet: f64,
        /// Pressure at the outlet (Pa).
        #[serde(default)]
        pressure_outlet: f64,
    },
    /// Slit flow of a power-law fluid η = K γ̇ⁿ⁻¹ between two walls at rest
    /// (step 41, P1): u = U_m (2n + 1)/(n + 1) (1 − |2η − 1|^((n+1)/n)),
    /// η = (y − y₀)/H, p = p_out + G (x_out − x) with
    /// G = K ((2n + 1)/n U_m)ⁿ / (H/2)ⁿ⁺¹ (Bird, Armstrong & Hassager,
    /// Dynamics of Polymeric Liquids, vol. 1, 1987, §4.2).
    PowerLawSlit {
        /// y of the lower wall.
        #[serde(default)]
        lower: f64,
        /// y of the upper wall.
        #[serde(default = "one")]
        upper: f64,
        /// Mean velocity U_m (m/s).
        #[serde(default = "one")]
        mean_velocity: f64,
        /// Consistency K (Pa sⁿ) of the fluid's law.
        consistency: f64,
        /// Index n of the fluid's law.
        index: f64,
        /// x of the outlet.
        #[serde(default = "one")]
        x_outlet: f64,
        /// Pressure at the outlet (Pa).
        #[serde(default)]
        pressure_outlet: f64,
    },
    /// Plane flow of a fluid with a viscosity law between two walls at rest,
    /// driven by the pressure gradient G: p = p_out + G (x_out − x), the
    /// shear stress τ = G |y − y_m| grows from the middle y_m, and the law
    /// η(γ̇) γ̇ = τ gives the slope of the velocity. Integrated by parts,
    /// u = (1/G) [γ̇_w τ_w − γ̇ τ − ∫ τ dγ̇] from the slope γ̇ at y to γ̇_w at the
    /// wall, for every law that the case gives the fluid
    /// (`[materials.<name>.rheology]` at the conditions of `[fluid]`), with
    /// its smoothing and its bounds (Bird, Armstrong & Hassager, Dynamics of
    /// Polymeric Liquids, vol. 1, 1987). Where the liquid slips along the
    /// walls (`[boundary.<name>.slip]`, one law on both), its slip speed at
    /// the stress of the walls comes on top.
    LawSlit {
        /// y of the lower wall.
        #[serde(default)]
        lower: f64,
        /// y of the upper wall.
        #[serde(default = "one")]
        upper: f64,
        /// The pressure gradient G = −dp/dx (Pa/m), > 0.
        pressure_gradient: f64,
        /// x of the outlet.
        #[serde(default = "one")]
        x_outlet: f64,
        /// Pressure at the outlet (Pa).
        #[serde(default)]
        pressure_outlet: f64,
        /// The law of the fluid, its temperature (K) and absolute pressure
        /// (Pa), set by the case.
        #[serde(skip)]
        #[schemars(skip)]
        law: (ViscosityLaw, f64, f64),
        /// The speed (m/s) at which the liquid slides along both walls under
        /// the stress G H, set by the case (`[boundary.<name>.slip]`).
        #[serde(skip)]
        #[schemars(skip)]
        slip: f64,
    },
    /// Natural convection between two vertical walls of infinite height
    /// (stage 7b1): the hot wall at x = `lower`, the cold one at x =
    /// `upper`, gravity along −y, a linear temperature between them and the
    /// Boussinesq force about their mean temperature. The flow rises at the
    /// hot wall and falls at the cold one with no net flow:
    /// v = (g β ΔT D²/(48 ν)) (ξ³ − ξ), ξ = 2 (x − x₀)/D − 1, u = 0, and a
    /// constant reduced pressure (its level is not compared).
    ///
    /// With a `mean_velocity` U_m ≠ 0 (a periodic pair along y that holds
    /// the mass flow) it is fully developed mixed convection between walls
    /// at different temperatures (Aung & Worku 1986, stage 7b2, V7.9): the
    /// equations are linear, so the plane Poiseuille profile adds,
    /// v = 6 U_m η (1 − η) + (g β ΔT D²/(48 ν)) (ξ³ − ξ), η = (ξ + 1)/2.
    /// The flow reverses at the cold wall (U_m > 0) when
    /// g β ΔT D²/(48 ν) > 1.5 U_m, that is Gr/Re > 72 with
    /// Gr = g β ΔT D³/ν², Re = U_m D/ν.
    BuoyantSlot {
        /// x of the hot wall.
        #[serde(default)]
        lower: f64,
        /// x of the cold wall.
        #[serde(default = "one")]
        upper: f64,
        /// g β ΔT (m/s²) of the wall temperature difference ΔT.
        buoyancy: f64,
        /// Mean velocity U_m along +y (m/s); 0: no net flow.
        #[serde(default)]
        mean_velocity: f64,
        /// Kinematic viscosity ν (m²/s), set by the case from `[fluid]`.
        #[serde(default)]
        nu: f64,
    },
    /// The manufactured solution of the variable density (stage 7c, check
    /// V7c.4) on the unit square, an ideal gas with R/M = 1 at p₀ = 1:
    /// T = 1 + a sin πx sin πy, ρ = p₀/(R T/M) = 1/T, the mass flux from
    /// the stream function ψ = A sin²πx sin²πy (ρu = ∂ψ/∂y, ρv = −∂ψ/∂x,
    /// so ∇·(ρu) = 0 exactly and u = 0 on the walls), and p = P cos πx
    /// cos πy up to a constant. The momentum and heat sources that make it
    /// a solution are expressions of the case (written by
    /// `tools/verification/vd_mms.py`).
    VariableDensity {
        /// A (kg/(m s)), the amplitude of the stream function.
        flux: f64,
        /// a (K), the amplitude of the temperature.
        temperature: f64,
        /// P (Pa), the amplitude of the pressure.
        pressure: f64,
    },
    /// Hagen–Poiseuille flow in a pipe of radius R along the x axis:
    /// u = 2 U_m (1 − r²/R²), r² = y² + z², p = p_out + G (x_out − x) with
    /// G = 8 μ U_m / R².
    PipePoiseuille {
        /// Pipe radius R (m).
        #[serde(default = "one")]
        radius: f64,
        /// Mean velocity U_m (m/s).
        #[serde(default = "one")]
        mean_velocity: f64,
        /// Dynamic viscosity μ (Pa s), set by the case from `[fluid]`.
        #[serde(default)]
        viscosity: f64,
        /// x of the outlet.
        #[serde(default = "one")]
        x_outlet: f64,
        /// Pressure at the outlet (Pa).
        #[serde(default)]
        pressure_outlet: f64,
    },
    /// Laminar Taylor–Couette flow between coaxial cylinders about an axis
    /// through the origin, z by default (a 2D case, 3D with free ends, or an
    /// axisymmetric wedge about x with `axis = [1, 0, 0]`): the
    /// azimuthal velocity u_θ = A r + B/r with
    /// A = (ω₂ r₂² − ω₁ r₁²)/(r₂² − r₁²), B = (ω₁ − ω₂) r₁² r₂²/(r₂² − r₁²),
    /// and the pressure from dp/dr = ρ u_θ²/r, p = ρ (A² r²/2 + 2 A B ln r
    /// − B²/(2 r²)) up to a constant (the level is free in a closed
    /// domain, so the error compares the volume means).
    TaylorCouette {
        /// Radius of the inner cylinder r₁ (m).
        #[serde(default = "inner_radius")]
        inner_radius: f64,
        /// Radius of the outer cylinder r₂ (m).
        #[serde(default = "outer_radius")]
        outer_radius: f64,
        /// Angular velocity of the inner cylinder ω₁ (rad/s).
        #[serde(default = "one")]
        inner_omega: f64,
        /// Angular velocity of the outer cylinder ω₂ (rad/s).
        #[serde(default)]
        outer_omega: f64,
        /// Direction of the axis (through the origin); z by default.
        #[serde(default = "unit_z")]
        axis: [f64; 3],
        /// Density (kg/m³), set by the case from `[fluid]`.
        #[serde(skip, default)]
        rho: f64,
    },
    /// Laminar swirling flow out of an inner cylinder of radius r₁ to an
    /// outer radius r₂ between two planes normal to the axis (an
    /// axisymmetric wedge about the axis through the origin, x by default):
    /// the radial velocity u_r = Q/r with Q = r₁ U₁, and the swirl of
    /// ρ u_r (∂w/∂r + w/r) = μ (∂²w/∂r² + ∂w/∂r/r − w/r²), the Coriolis
    /// term against the hoop and the shear stresses: w = A/r + B r^m with
    /// m = 1 + Q/ν, w(r₁) = W₁ and ∂w/∂r = 0 at the outlet r₂. The pressure
    /// of ∂p/∂r = ρ (Q²/r³ + w²/r) is `pressure_outlet` at r₂.
    SwirlingOutflow {
        /// Inner (inlet) radius r₁ (m).
        #[serde(default = "inner_radius")]
        inner_radius: f64,
        /// Outer (outlet) radius r₂ (m).
        #[serde(default = "outer_radius")]
        outer_radius: f64,
        /// Radial velocity at the inlet U₁ (m/s).
        radial_velocity: f64,
        /// Swirl at the inlet W₁ (m/s).
        swirl: f64,
        /// Static pressure at the outlet (Pa).
        #[serde(default)]
        pressure_outlet: f64,
        /// Direction of the axis (through the origin); x by default.
        #[serde(default = "unit_x")]
        axis: [f64; 3],
        /// Density (kg/m³), set by the case from `[fluid]`.
        #[serde(skip, default)]
        rho: f64,
        /// Kinematic viscosity ν (m²/s), set by the case from `[fluid]`.
        #[serde(skip, default)]
        nu: f64,
    },
    /// Decaying Taylor–Green vortex in the x–y plane, period L in x and y,
    /// k = 2π/L, F(t) = exp(−2 ν k² t):
    /// u = −U cos(kx) sin(ky) F, v = U sin(kx) cos(ky) F,
    /// p = p₀ − ¼ ρ U² (cos 2kx + cos 2ky) F².
    TaylorGreen {
        /// Velocity amplitude U (m/s).
        #[serde(default = "one")]
        velocity: f64,
        /// Period L in x and y (m).
        #[serde(default = "one")]
        length: f64,
        /// Mean pressure p₀ (Pa).
        #[serde(default)]
        pressure: f64,
        /// Kinematic viscosity ν (m²/s), set by the case from `[fluid]`.
        #[serde(skip, default)]
        nu: f64,
        /// Density (kg/m³), set by the case from `[fluid]`.
        #[serde(skip, default)]
        rho: f64,
        /// Time (s) at which the solution is evaluated, set by the solver.
        #[serde(skip, default)]
        time: f64,
    },
    /// A plane sound pulse of small amplitude in a gas at rest, along x
    /// (linear acoustics, the solution of d'Alembert): with
    /// g(s) = exp(−(s/w)²), the speed of sound a and ξ = x − x₀,
    /// p = p₀ + ½ A (g(ξ − a t) + g(ξ + a t)),
    /// u = A/(2 ρ a) (g(ξ − a t) − g(ξ + a t)).
    /// The start pulse of height A splits into two pulses of height A/2
    /// that run apart at the speed a. Exact for an amplitude far below the
    /// absolute pressure and without friction and heat conduction, until
    /// the pulses reach the ends of the domain (step 33, check V1).
    SoundPulse {
        /// Height A of the start pulse (Pa).
        amplitude: f64,
        /// Width w of the pulse (m).
        width: f64,
        /// x₀ of the start pulse (m).
        #[serde(default)]
        centre: f64,
        /// Speed of sound a (m/s) of the gas at rest.
        sound_speed: f64,
        /// Mean pressure p₀ (Pa), relative to the operating pressure.
        #[serde(default)]
        pressure: f64,
        /// Density of the gas at rest (kg/m³) in the velocity of the waves,
        /// p'/(ρ a); default the density of `[fluid]`. A mixture of species
        /// (stage AS7) has the molar mass of its composition, which
        /// `[fluid]` does not know: give ρ = p M/(R T) of the mixture.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        density: Option<f64>,
        /// Density (kg/m³), set by the case: `density` or that of `[fluid]`.
        #[serde(skip, default)]
        rho: f64,
        /// Time (s) at which the solution is evaluated, set by the solver.
        #[serde(skip, default)]
        time: f64,
    },
    /// A shock tube along x: an ideal gas with constant heat capacities in
    /// two states, left and right of x = `position`, set free at t = 0 (the
    /// Riemann problem). The exact solution has a shock or a rarefaction on
    /// either side and a contact surface between them, all of them straight
    /// lines from (`position`, 0) in the x-t plane (Toro 2009, chapter 4).
    /// Exact without friction and heat conduction, until a wave reaches an
    /// end of the domain (step 33, check V2; needs the all-speed form).
    /// With `[initial] from_analytic = true` the pressure, the velocity and
    /// the temperature of the run start from the two states.
    ShockTube {
        /// x of the surface between the two states at t = 0 (m).
        #[serde(default)]
        position: f64,
        /// Absolute pressure of the left state (Pa).
        left_pressure: f64,
        /// Temperature of the left state (K).
        left_temperature: f64,
        /// Velocity of the left state along x (m/s).
        #[serde(default)]
        left_velocity: f64,
        /// Absolute pressure of the right state (Pa).
        right_pressure: f64,
        /// Temperature of the right state (K).
        right_temperature: f64,
        /// Velocity of the right state along x (m/s).
        #[serde(default)]
        right_velocity: f64,
        /// Gas constant R of the gas (J/(kg K)): 8.314 462 618 J/(mol K)
        /// over its molar mass, as the density of the material.
        gas_constant: f64,
        /// Ratio γ of the heat capacities, c_p/(c_p − R) of the material.
        heat_capacity_ratio: f64,
        /// Gas constant of the right state when the right side holds
        /// another gas (J/(kg K); stage AS7, a mixture of species whose
        /// composition differs left and right, such as hydrogen beside
        /// air); default `gas_constant`. The two gases do not mix: they
        /// meet at the contact surface.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        right_gas_constant: Option<f64>,
        /// Ratio γ of the heat capacities of the gas of the right state
        /// (stage AS7); default `heat_capacity_ratio`. The solution is
        /// that of two gases with constant heat capacities; a mixture of
        /// species has c_p(T), within a few tenths of a percent of it for
        /// moderate shocks (`tools/plot/two_gas_tube_exact.py` has the
        /// solution with c_p(T)).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        right_heat_capacity_ratio: Option<f64>,
        /// Operating pressure (Pa), set by the case: the pressure of the
        /// solution is relative to it, as the pressure of the solver.
        #[serde(skip, default)]
        operating_pressure: f64,
        /// Time (s) at which the solution is evaluated, set by the solver.
        #[serde(skip, default)]
        time: f64,
    },
    /// An ideal gas at one temperature flowing slowly through a thin gap
    /// between two walls at y = `lower` and y = `upper`, from the absolute
    /// pressure p₁ at x = `x_inlet` to p₂ at x = `x_inlet` + L: the
    /// Reynolds equation of a gas film, d/dx(p dp/dx) = 0 (Reynolds 1886;
    /// for a gas Harrison 1913; the limit without slip of Arkilic, Schmidt
    /// & Breuer 1997). With h the gap height and η = y − `lower`,
    /// p² = p₁² − (p₁² − p₂²)(x − x_inlet)/L,
    /// u = (p₁² − p₂²)/(4 μ L p) η (h − η), v = 0;
    /// the mass flow per unit depth is h³ (p₁² − p₂²)/(24 μ R T L). The
    /// density follows the local pressure, so the gas speeds up towards the
    /// outlet although the Mach number is small. Exact for h/L → 0 and
    /// Re h/L → 0 (step 33, check V6b; needs the all-speed form).
    GasFilm {
        /// y of the lower wall (m).
        #[serde(default)]
        lower: f64,
        /// y of the upper wall (m).
        upper: f64,
        /// x of the inlet (m).
        #[serde(default)]
        x_inlet: f64,
        /// Length L of the gap along x (m).
        length: f64,
        /// Absolute pressure p₁ at the inlet (Pa).
        inlet_pressure: f64,
        /// Absolute pressure p₂ at the outlet (Pa).
        outlet_pressure: f64,
        /// Viscosity μ (Pa s), set by the case from `[fluid]`.
        #[serde(skip, default)]
        viscosity: f64,
        /// Operating pressure (Pa), set by the case: the pressure of the
        /// solution is relative to it, as the pressure of the solver.
        #[serde(skip, default)]
        operating_pressure: f64,
    },
}

/// The shear rate (1/s) at which the law carries the stress `tau` (Pa).
fn rate_of((law, t, p): &(ViscosityLaw, f64, f64), tau: f64) -> f64 {
    if tau <= 0.0 {
        return 0.0;
    }
    let stress = |r: f64| law.viscosity(r, *t, *p) * r;
    let (mut a, mut b) = (0.0, 1.0);
    while stress(b) < tau && b < 1e30 {
        a = b;
        b *= 4.0;
    }
    for _ in 0..200 {
        let c = 0.5 * (a + b);
        if c <= a || c >= b {
            break;
        }
        if stress(c) < tau { a = c } else { b = c }
    }
    0.5 * (a + b)
}

/// The velocity (m/s) at the distance `s` from the middle of a slit of the
/// half height `half` with the pressure gradient `g` ([`Analytic::LawSlit`]).
fn law_slit(law: &(ViscosityLaw, f64, f64), g: f64, half: f64, s: f64) -> f64 {
    // the nodes and weights of Gauss and Legendre with five points
    const NODES: [(f64, f64); 5] = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    if s >= half || g <= 0.0 {
        return 0.0;
    }
    let (wall, here) = (rate_of(law, g * half), rate_of(law, g * s));
    // ∫ τ dγ̇ over ln γ̇; what lies below 10⁻¹² of the wall's rate is nothing
    let (a, b) = (here.max(1e-12 * wall).ln(), wall.ln());
    let panels = ((b - a) / 0.25).ceil().max(1.0);
    let h = (b - a) / panels;
    let mut sum = 0.0;
    for k in 0..panels as usize {
        let mid = a + (k as f64 + 0.5) * h;
        for (x, w) in NODES {
            let r = (mid + 0.5 * h * x).exp();
            sum += 0.5 * h * w * law.0.viscosity(r, law.1, law.2) * r * r;
        }
    }
    (wall * half - here * s) - sum / g
}

/// The absolute pressure of a gas film at `x`: p² is linear between the
/// inlet and the outlet.
fn gas_film_pressure(x: f64, x_inlet: f64, length: f64, p1: f64, p2: f64) -> f64 {
    (p1 * p1 - (p1 * p1 - p2 * p2) * (x - x_inlet) / length)
        .max(0.0)
        .sqrt()
}

/// The two travelling halves g(ξ − a t), g(ξ + a t) of a sound pulse.
fn sound_pulse(x: f64, centre: f64, width: f64, a: f64, t: f64) -> (f64, f64) {
    let g = |s: f64| (-(s / width) * (s / width)).exp();
    let xi = x - centre;
    (g(xi - a * t), g(xi + a * t))
}

/// A state of an ideal gas along x.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GasState {
    /// Density (kg/m³).
    pub density: f64,
    /// Velocity along x (m/s).
    pub velocity: f64,
    /// Absolute pressure (Pa).
    pub pressure: f64,
}

/// The pressure p* and the velocity u* between the two waves of the
/// Riemann problem with the states `l` and `r` and the ratios `g` = [γ_L,
/// γ_R] of the heat capacities of the gas on either side (Toro 2009,
/// section 4.3; one gas: γ_L = γ_R): the root of
/// f_L(p) + f_R(p) + u_R − u_L = 0, where f_K is the fall of the velocity
/// across the wave of side K, a shock for p > p_K (Rankine–Hugoniot) and a
/// rarefaction otherwise (isentropic), each with the γ of its own side.
/// `None` for a state that is no gas (density or pressure not positive,
/// γ ≤ 1) and when the two sides move apart so fast that a vacuum opens
/// between them.
fn riemann_star(l: GasState, r: GasState, g: [f64; 2]) -> Option<(f64, f64)> {
    let gas = |s: GasState| s.density > 0.0 && s.pressure > 0.0 && s.velocity.is_finite();
    let ratio_ok = |g: f64| g > 1.0 && g.is_finite();
    if !(ratio_ok(g[0]) && ratio_ok(g[1]) && gas(l) && gas(r)) {
        return None;
    }
    let sound = |s: GasState, g: f64| (g * s.pressure / s.density).sqrt();
    let (al, ar) = (sound(l, g[0]), sound(r, g[1]));
    let du = r.velocity - l.velocity;
    // (all four are finite here) the states move apart too fast: a vacuum
    if 2.0 * al / (g[0] - 1.0) + 2.0 * ar / (g[1] - 1.0) <= du {
        return None;
    }
    // f_K(p) and its derivative
    let side = |p: f64, s: GasState, a: f64, g: f64| -> (f64, f64) {
        if p > s.pressure {
            let ak = 2.0 / ((g + 1.0) * s.density);
            let bk = (g - 1.0) / (g + 1.0) * s.pressure;
            let q = (ak / (p + bk)).sqrt();
            (
                (p - s.pressure) * q,
                q * (1.0 - 0.5 * (p - s.pressure) / (p + bk)),
            )
        } else {
            let ratio = p / s.pressure;
            (
                2.0 * a / (g - 1.0) * (ratio.powf((g - 1.0) / (2.0 * g)) - 1.0),
                ratio.powf(-(g + 1.0) / (2.0 * g)) / (s.density * a),
            )
        }
    };
    // Newton's method from the value for two rarefactions (exact then for
    // one gas; with the mean γ for two); f is monotone and concave, so the
    // iteration converges from any positive start
    let gm = 0.5 * (g[0] + g[1]);
    let z = (gm - 1.0) / (2.0 * gm);
    let mut p = ((al + ar - 0.5 * (gm - 1.0) * du)
        / (al / l.pressure.powf(z) + ar / r.pressure.powf(z)))
    .powf(1.0 / z);
    if !(p > 0.0 && p.is_finite()) {
        p = 0.5 * (l.pressure + r.pressure);
    }
    for _ in 0..200 {
        let (fl, dl) = side(p, l, al, g[0]);
        let (fr, dr) = side(p, r, ar, g[1]);
        let next = (p - (fl + fr + du) / (dl + dr)).max(1e-6 * p);
        let change = (next - p).abs() / (0.5 * (next + p));
        p = next;
        if change < 1e-14 {
            break;
        }
    }
    let (fl, _) = side(p, l, al, g[0]);
    let (fr, _) = side(p, r, ar, g[1]);
    Some((p, 0.5 * (l.velocity + r.velocity) + 0.5 * (fr - fl)))
}

/// The exact solution of the Riemann problem of an ideal gas with constant
/// heat capacities on the ray x/t = `xi`: the states `l` (x < 0) and `r`
/// (x > 0) at t = 0, `g` the ratio of the heat capacities (Toro 2009,
/// sections 4.3 to 4.5). `None` where the problem has no solution: a state
/// that is not positive, or a vacuum between the two waves.
pub fn riemann(l: GasState, r: GasState, g: f64, xi: f64) -> Option<GasState> {
    riemann_two_gases(l, r, [g, g], xi)
}

/// [`riemann`] with another gas on either side (stage AS7): `g` = [γ_L,
/// γ_R]. Each wave lives in the gas of its side; the gases meet at the
/// contact surface, across which pressure and velocity are continuous.
pub fn riemann_two_gases(l: GasState, r: GasState, g: [f64; 2], xi: f64) -> Option<GasState> {
    let (ps, us) = riemann_star(l, r, g)?;
    // the solution left of the contact surface for a tube whose left side
    // is `s`; the right side is its mirror image (sign = −1)
    let half = |s: GasState, sign: f64, g: f64| -> GasState {
        let (gm, gp) = (g - 1.0, g + 1.0);
        let (u, x, star) = (sign * s.velocity, sign * xi, sign * us);
        let a = (g * s.pressure / s.density).sqrt();
        let ratio = ps / s.pressure;
        let (density, velocity, pressure) = if ps > s.pressure {
            // a shock
            let speed = u - a * (gp / (2.0 * g) * ratio + gm / (2.0 * g)).sqrt();
            if x <= speed {
                (s.density, u, s.pressure)
            } else {
                (
                    s.density * (ratio + gm / gp) / (gm / gp * ratio + 1.0),
                    star,
                    ps,
                )
            }
        } else {
            // a rarefaction between its head and its tail
            let head = u - a;
            let tail = star - a * ratio.powf(gm / (2.0 * g));
            if x <= head {
                (s.density, u, s.pressure)
            } else if x >= tail {
                (s.density * ratio.powf(1.0 / g), star, ps)
            } else {
                let c = 2.0 / gp + gm / (gp * a) * (u - x);
                (
                    s.density * c.powf(2.0 / gm),
                    2.0 / gp * (a + 0.5 * gm * u + x),
                    s.pressure * c.powf(2.0 * g / gm),
                )
            }
        };
        GasState {
            density,
            velocity: sign * velocity,
            pressure,
        }
    };
    Some(if xi <= us {
        half(l, 1.0, g[0])
    } else {
        half(r, -1.0, g[1])
    })
}

fn one() -> f64 {
    1.0
}

fn inner_radius() -> f64 {
    0.05
}

fn outer_radius() -> f64 {
    0.10
}

/// The constants A and B of u_θ = A r + B/r of Taylor–Couette flow.
fn taylor_couette_ab(r1: f64, r2: f64, w1: f64, w2: f64) -> (f64, f64) {
    let d = r2 * r2 - r1 * r1;
    (
        (w2 * r2 * r2 - w1 * r1 * r1) / d,
        (w1 - w2) * r1 * r1 * r2 * r2 / d,
    )
}

fn unit_x() -> [f64; 3] {
    [1.0, 0.0, 0.0]
}

fn unit_z() -> [f64; 3] {
    [0.0, 0.0, 1.0]
}

/// The unit axis, the radius vector of `x` from the axis through the
/// origin and â × x (|â × x| = r).
fn about_axis(axis: [f64; 3], x: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let l = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let a = [axis[0] / l, axis[1] / l, axis[2] / l];
    let ax = a[0] * x[0] + a[1] * x[1] + a[2] * x[2];
    let rv = [x[0] - ax * a[0], x[1] - ax * a[1], x[2] - ax * a[2]];
    let t = [
        a[1] * x[2] - a[2] * x[1],
        a[2] * x[0] - a[0] * x[2],
        a[0] * x[1] - a[1] * x[0],
    ];
    (a, rv, t)
}

/// The constants A, B and the exponent m of the swirl w = A/r + B r^m of
/// [`Analytic::SwirlingOutflow`].
fn swirling_outflow_abm(r1: f64, r2: f64, u1: f64, w1: f64, nu: f64) -> (f64, f64, f64) {
    let m = 1.0 + r1 * u1 / nu;
    // ∂w/∂r = 0 at r₂: B = A/(m r₂^(m+1)); w(r₁) = W₁
    let c = 1.0 / (m * r2.powf(m + 1.0));
    let a = w1 / (1.0 / r1 + c * r1.powf(m));
    (a, a * c, m)
}

impl Analytic {
    /// Exact velocity at `x`.
    pub fn velocity(&self, x: [f64; 3]) -> [f64; 3] {
        match *self {
            Self::Uniform { velocity, .. } => velocity,
            Self::Couette {
                lower,
                upper,
                wall_velocity,
                ..
            } => [wall_velocity * (x[1] - lower) / (upper - lower), 0.0, 0.0],
            Self::CouetteViscosity {
                lower,
                upper,
                wall_velocity,
                gradient,
                ..
            } => [
                wall_velocity * (gradient * (x[1] - lower)).ln_1p()
                    / (gradient * (upper - lower)).ln_1p(),
                0.0,
                0.0,
            ],
            Self::CouetteTranspiration {
                lower,
                upper,
                wall_velocity,
                transpiration_velocity: v,
                nu,
                ..
            } => {
                let h = upper - lower;
                let re = v * h / nu;
                let eta = (x[1] - lower) / h;
                [wall_velocity * (re * eta).exp_m1() / re.exp_m1(), v, 0.0]
            }
            Self::Poiseuille {
                lower,
                upper,
                mean_velocity,
                ..
            } => {
                let eta = (x[1] - lower) / (upper - lower);
                [6.0 * mean_velocity * eta * (1.0 - eta), 0.0, 0.0]
            }
            Self::PowerLawSlit {
                lower,
                upper,
                mean_velocity,
                index: n,
                ..
            } => {
                let s = (2.0 * (x[1] - lower) / (upper - lower) - 1.0).abs();
                let top = (2.0 * n + 1.0) / (n + 1.0) * mean_velocity;
                [top * (1.0 - s.powf((n + 1.0) / n)), 0.0, 0.0]
            }
            Self::LawSlit {
                lower,
                upper,
                pressure_gradient,
                law,
                slip,
                ..
            } => {
                let s = (x[1] - 0.5 * (upper + lower)).abs();
                let u = slip + law_slit(&law, pressure_gradient, 0.5 * (upper - lower), s);
                [u, 0.0, 0.0]
            }
            Self::PipePoiseuille {
                radius,
                mean_velocity,
                ..
            } => {
                let r2 = (x[1] * x[1] + x[2] * x[2]) / (radius * radius);
                [2.0 * mean_velocity * (1.0 - r2), 0.0, 0.0]
            }
            Self::BuoyantSlot {
                lower,
                upper,
                buoyancy,
                mean_velocity,
                nu,
            } => {
                let d = upper - lower;
                let xi = 2.0 * (x[0] - lower) / d - 1.0;
                let eta = 0.5 * (xi + 1.0);
                [
                    0.0,
                    buoyancy * d * d / (48.0 * nu) * (xi * xi * xi - xi)
                        + 6.0 * mean_velocity * eta * (1.0 - eta),
                    0.0,
                ]
            }
            Self::TaylorCouette {
                inner_radius: r1,
                outer_radius: r2,
                inner_omega: w1,
                outer_omega: w2,
                axis,
                ..
            } => {
                let (a, b) = taylor_couette_ab(r1, r2, w1, w2);
                let (_, rv, t) = about_axis(axis, x);
                let r2x = rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2];
                // u_θ/r = A + B/r²; u = (u_θ/r) â × x
                let g = a + b / r2x;
                [g * t[0], g * t[1], g * t[2]]
            }
            Self::SwirlingOutflow {
                inner_radius: r1,
                outer_radius: r2,
                radial_velocity: u1,
                swirl: w1,
                axis,
                nu,
                ..
            } => {
                let (a, b, m) = swirling_outflow_abm(r1, r2, u1, w1, nu);
                let (_, rv, t) = about_axis(axis, x);
                let r = (rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]).sqrt();
                // u_r/r = Q/r², w/r = A/r² + B r^(m−1)
                let (g, h) = (r1 * u1 / (r * r), a / (r * r) + b * r.powf(m - 1.0));
                [
                    g * rv[0] + h * t[0],
                    g * rv[1] + h * t[1],
                    g * rv[2] + h * t[2],
                ]
            }
            Self::VariableDensity {
                flux, temperature, ..
            } => {
                use std::f64::consts::PI;
                let (sx, sy) = ((PI * x[0]).sin(), (PI * x[1]).sin());
                let t = 1.0 + temperature * sx * sy;
                [
                    t * flux * PI * sx * sx * (2.0 * PI * x[1]).sin(),
                    -t * flux * PI * (2.0 * PI * x[0]).sin() * sy * sy,
                    0.0,
                ]
            }
            Self::TaylorGreen {
                velocity,
                length,
                nu,
                time,
                ..
            } => {
                let k = 2.0 * std::f64::consts::PI / length;
                let f = (-2.0 * nu * k * k * time).exp();
                let (kx, ky) = (k * x[0], k * x[1]);
                [
                    -velocity * kx.cos() * ky.sin() * f,
                    velocity * kx.sin() * ky.cos() * f,
                    0.0,
                ]
            }
            Self::SoundPulse {
                amplitude,
                width,
                centre,
                sound_speed,
                rho,
                time,
                ..
            } => {
                let (right, left) = sound_pulse(x[0], centre, width, sound_speed, time);
                [
                    amplitude / (2.0 * rho * sound_speed) * (right - left),
                    0.0,
                    0.0,
                ]
            }
            Self::ShockTube { .. } => [self.gas(x).map_or(f64::NAN, |g| g.velocity), 0.0, 0.0],
            Self::GasFilm {
                lower,
                upper,
                x_inlet,
                length,
                inlet_pressure: p1,
                outlet_pressure: p2,
                viscosity,
                ..
            } => {
                let p = gas_film_pressure(x[0], x_inlet, length, p1, p2);
                let k = (p1 * p1 - p2 * p2) / (4.0 * viscosity * length * p);
                [k * (x[1] - lower) * (upper - x[1]), 0.0, 0.0]
            }
        }
    }

    /// Exact pressure at `x`.
    pub fn pressure(&self, x: [f64; 3]) -> f64 {
        match *self {
            Self::Uniform { pressure, .. }
            | Self::Couette { pressure, .. }
            | Self::CouetteViscosity { pressure, .. }
            | Self::CouetteTranspiration { pressure, .. } => pressure,
            Self::BuoyantSlot { .. } => 0.0,
            Self::VariableDensity { pressure, .. } => {
                use std::f64::consts::PI;
                pressure * (PI * x[0]).cos() * (PI * x[1]).cos()
            }
            Self::Poiseuille {
                lower,
                upper,
                mean_velocity,
                viscosity,
                x_outlet,
                pressure_outlet,
            } => {
                let h = upper - lower;
                pressure_outlet + 12.0 * viscosity * mean_velocity / (h * h) * (x_outlet - x[0])
            }
            Self::PowerLawSlit {
                lower,
                upper,
                mean_velocity,
                consistency,
                index: n,
                x_outlet,
                pressure_outlet,
            } => {
                let half = 0.5 * (upper - lower);
                let g = consistency * ((2.0 * n + 1.0) / n * mean_velocity.abs()).powf(n)
                    / half.powf(n + 1.0);
                pressure_outlet + g * mean_velocity.signum() * (x_outlet - x[0])
            }
            Self::LawSlit {
                pressure_gradient,
                x_outlet,
                pressure_outlet,
                ..
            } => pressure_outlet + pressure_gradient * (x_outlet - x[0]),
            Self::PipePoiseuille {
                radius,
                mean_velocity,
                viscosity,
                x_outlet,
                pressure_outlet,
            } => {
                pressure_outlet
                    + 8.0 * viscosity * mean_velocity / (radius * radius) * (x_outlet - x[0])
            }
            Self::TaylorCouette {
                inner_radius: r1,
                outer_radius: r2,
                inner_omega: w1,
                outer_omega: w2,
                axis,
                rho,
            } => {
                let (a, b) = taylor_couette_ab(r1, r2, w1, w2);
                let (_, rv, _) = about_axis(axis, x);
                let r = (rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]).sqrt();
                rho * (0.5 * a * a * r * r + 2.0 * a * b * r.ln() - 0.5 * b * b / (r * r))
            }
            Self::SwirlingOutflow {
                inner_radius: r1,
                outer_radius: r2,
                radial_velocity: u1,
                swirl: w1,
                pressure_outlet,
                axis,
                rho,
                nu,
            } => {
                let (a, b, m) = swirling_outflow_abm(r1, r2, u1, w1, nu);
                let q = r1 * u1;
                // p = ρ (−(Q² + A²)/(2 r²) + 2 A B r^(m−1)/(m − 1) + B² r^(2m)/(2 m))
                let p = |r: f64| {
                    rho * (-(q * q + a * a) / (2.0 * r * r)
                        + 2.0 * a * b * r.powf(m - 1.0) / (m - 1.0)
                        + b * b * r.powf(2.0 * m) / (2.0 * m))
                };
                let (_, rv, _) = about_axis(axis, x);
                let r = (rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]).sqrt();
                pressure_outlet + p(r) - p(r2)
            }
            Self::TaylorGreen {
                velocity,
                length,
                pressure,
                nu,
                rho,
                time,
            } => {
                let k = 2.0 * std::f64::consts::PI / length;
                let f = (-2.0 * nu * k * k * time).exp();
                pressure
                    - 0.25
                        * rho
                        * velocity
                        * velocity
                        * ((2.0 * k * x[0]).cos() + (2.0 * k * x[1]).cos())
                        * f
                        * f
            }
            Self::SoundPulse {
                amplitude,
                width,
                centre,
                sound_speed,
                pressure,
                time,
                ..
            } => {
                let (right, left) = sound_pulse(x[0], centre, width, sound_speed, time);
                pressure + 0.5 * amplitude * (right + left)
            }
            Self::ShockTube {
                operating_pressure, ..
            } => self.gas(x).map_or(f64::NAN, |g| g.pressure) - operating_pressure,
            Self::GasFilm {
                x_inlet,
                length,
                inlet_pressure,
                outlet_pressure,
                operating_pressure,
                ..
            } => {
                gas_film_pressure(x[0], x_inlet, length, inlet_pressure, outlet_pressure)
                    - operating_pressure
            }
        }
    }

    /// True for a solution that changes in time.
    pub fn is_transient(&self) -> bool {
        matches!(
            self,
            Self::TaylorGreen { .. } | Self::SoundPulse { .. } | Self::ShockTube { .. }
        )
    }

    /// The gas constants and the ratios of the heat capacities of the
    /// left and the right gas of a shock tube.
    fn shock_tube_gases(&self) -> Option<([f64; 2], [f64; 2])> {
        let Self::ShockTube {
            gas_constant,
            heat_capacity_ratio,
            right_gas_constant,
            right_heat_capacity_ratio,
            ..
        } = *self
        else {
            return None;
        };
        Some((
            [gas_constant, right_gas_constant.unwrap_or(gas_constant)],
            [
                heat_capacity_ratio,
                right_heat_capacity_ratio.unwrap_or(heat_capacity_ratio),
            ],
        ))
    }

    /// The two states of a shock tube at t = 0.
    fn shock_tube_states(&self) -> Option<(GasState, GasState)> {
        let Self::ShockTube {
            left_pressure,
            left_temperature,
            left_velocity,
            right_pressure,
            right_temperature,
            right_velocity,
            ..
        } = *self
        else {
            return None;
        };
        let (r, _) = self.shock_tube_gases()?;
        let state = |p: f64, t: f64, u: f64, r: f64| GasState {
            density: p / (r * t),
            velocity: u,
            pressure: p,
        };
        Some((
            state(left_pressure, left_temperature, left_velocity, r[0]),
            state(right_pressure, right_temperature, right_velocity, r[1]),
        ))
    }

    /// The state of the gas at `x` for a solution that is one (the shock
    /// tube): density, velocity along x and absolute pressure. `None` for
    /// the other solutions and for a shock tube without a solution (states
    /// that are no gas, or a vacuum between the two sides).
    pub fn gas(&self, x: [f64; 3]) -> Option<GasState> {
        let Self::ShockTube { position, time, .. } = *self else {
            return None;
        };
        let (l, r) = self.shock_tube_states()?;
        let (_, g) = self.shock_tube_gases()?;
        let xi = x[0] - position;
        if time > 0.0 {
            riemann_two_gases(l, r, g, xi / time)
        } else {
            // (the start: the two states; checked as the solution is)
            riemann_star(l, r, g)?;
            Some(if xi < 0.0 { l } else { r })
        }
    }

    /// The velocity of the gas between the two waves of a shock tube
    /// (m/s), that of its contact surface.
    pub fn star_velocity(&self) -> Option<f64> {
        let (l, r) = self.shock_tube_states()?;
        let (_, g) = self.shock_tube_gases()?;
        riemann_star(l, r, g).map(|(_, u)| u)
    }

    /// The temperature (K) of the solution at `x` for a solution that
    /// has one (the shock tube): p/(ρ R), R of the gas on the side of the
    /// contact surface where `x` is.
    pub fn temperature(&self, x: [f64; 3]) -> Option<f64> {
        let Self::ShockTube { position, time, .. } = *self else {
            return None;
        };
        let (r, _) = self.shock_tube_gases()?;
        let contact = position + self.star_velocity()? * time;
        let side = if x[0] < contact || (time <= 0.0 && x[0] < position) {
            r[0]
        } else {
            r[1]
        };
        self.gas(x).map(|g| g.pressure / (g.density * side))
    }

    /// True when the pressure of the exact solution is known only up to a
    /// constant that the run does not fix (closed domain): the error then
    /// compares the volume means.
    pub fn free_pressure_level(&self) -> bool {
        matches!(
            self,
            Self::TaylorCouette { .. } | Self::BuoyantSlot { .. } | Self::VariableDensity { .. }
        )
    }

    /// The solution at time `t` (steady solutions ignore it).
    pub fn at_time(mut self, t: f64) -> Self {
        if let Self::TaylorGreen { time, .. }
        | Self::SoundPulse { time, .. }
        | Self::ShockTube { time, .. } = &mut self
        {
            *time = t;
        }
        self
    }

    /// Sets the fluid properties the solution depends on.
    pub fn with_fluid(mut self, density: f64, viscosity: f64) -> Self {
        match &mut self {
            Self::Poiseuille { viscosity: v, .. }
            | Self::PipePoiseuille { viscosity: v, .. }
            | Self::GasFilm { viscosity: v, .. } => *v = viscosity,
            Self::TaylorGreen { nu, rho, .. } => {
                *nu = viscosity / density;
                *rho = density;
            }
            Self::TaylorCouette { rho, .. } => *rho = density,
            Self::SwirlingOutflow { rho, nu, .. } => {
                *rho = density;
                *nu = viscosity / density;
            }
            Self::SoundPulse {
                rho, density: d, ..
            } => *rho = d.unwrap_or(density),
            Self::CouetteTranspiration { nu, .. } | Self::BuoyantSlot { nu, .. } => {
                *nu = viscosity / density
            }
            Self::Uniform { .. }
            | Self::Couette { .. }
            | Self::CouetteViscosity { .. }
            | Self::PowerLawSlit { .. }
            | Self::LawSlit { .. }
            | Self::ShockTube { .. }
            | Self::VariableDensity { .. } => {}
        }
        self
    }

    /// Sets the viscosity law of the case's fluid with the temperature (K)
    /// and the absolute pressure (Pa) at which it holds.
    pub fn with_law(mut self, rule: ViscosityLaw, t: f64, p: f64) -> Self {
        if let Self::LawSlit { law, .. } = &mut self {
            *law = (rule, t, p);
        }
        self
    }

    /// Sets the friction law of the walls of a slit, if the liquid slips.
    pub fn with_slip(mut self, rule: Option<&crate::slip::SlipSection>) -> Self {
        if let Self::LawSlit {
            lower,
            upper,
            pressure_gradient: g,
            slip,
            ..
        } = &mut self
        {
            *slip = rule.map_or(0.0, |r| r.speed(*g * 0.5 * (*upper - *lower)));
        }
        self
    }

    /// Sets the operating pressure of the case (the pressure of the
    /// solver is relative to it) for the solutions given in absolute
    /// pressures.
    pub fn with_operating_pressure(mut self, p_op: f64) -> Self {
        if let Self::GasFilm {
            operating_pressure, ..
        }
        | Self::ShockTube {
            operating_pressure, ..
        } = &mut self
        {
            *operating_pressure = p_op;
        }
        self
    }

    /// Length scale of the Reynolds number (channel height or period).
    pub fn length_scale(&self) -> f64 {
        match *self {
            Self::Couette { lower, upper, .. }
            | Self::CouetteViscosity { lower, upper, .. }
            | Self::CouetteTranspiration { lower, upper, .. }
            | Self::Poiseuille { lower, upper, .. }
            | Self::PowerLawSlit { lower, upper, .. }
            | Self::LawSlit { lower, upper, .. }
            | Self::GasFilm { lower, upper, .. }
            | Self::BuoyantSlot { lower, upper, .. } => upper - lower,
            Self::PipePoiseuille { radius, .. } => 2.0 * radius,
            Self::VariableDensity { .. } | Self::ShockTube { .. } => 1.0,
            Self::Uniform { length, .. } => length,
            Self::TaylorGreen { length, .. } => length,
            Self::SoundPulse { width, .. } => width,
            Self::TaylorCouette {
                inner_radius,
                outer_radius,
                ..
            }
            | Self::SwirlingOutflow {
                inner_radius,
                outer_radius,
                ..
            } => outer_radius - inner_radius,
        }
    }

    /// Velocity scale for the error norms (the wall or the largest speed).
    pub fn velocity_scale(&self) -> f64 {
        match *self {
            Self::Uniform { velocity: v, .. } => (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt(),
            Self::Couette { wall_velocity, .. }
            | Self::CouetteViscosity { wall_velocity, .. }
            | Self::CouetteTranspiration { wall_velocity, .. } => wall_velocity.abs(),
            Self::Poiseuille { mean_velocity, .. } => 1.5 * mean_velocity.abs(),
            Self::PipePoiseuille { mean_velocity, .. } => 2.0 * mean_velocity.abs(),
            Self::PowerLawSlit {
                mean_velocity,
                index: n,
                ..
            } => (2.0 * n + 1.0) / (n + 1.0) * mean_velocity.abs(),
            Self::LawSlit {
                lower,
                upper,
                pressure_gradient,
                law,
                slip,
                ..
            } => slip + law_slit(&law, pressure_gradient, 0.5 * (upper - lower), 0.0),
            Self::BuoyantSlot {
                lower,
                upper,
                buoyancy,
                mean_velocity,
                nu,
            } => {
                // the largest speed of the buoyant part, at ξ = ∓1/√3, and
                // the centre-line speed of the Poiseuille part
                let d = upper - lower;
                (buoyancy * d * d / (48.0 * nu)).abs() * 2.0 / (3.0 * 3f64.sqrt())
                    + 1.5 * mean_velocity.abs()
            }
            Self::TaylorGreen { velocity, .. } => velocity.abs(),
            // the centre-line speed at the outlet, where the gas is fastest
            Self::GasFilm {
                lower,
                upper,
                length,
                inlet_pressure: p1,
                outlet_pressure: p2,
                viscosity,
                ..
            } => {
                let h = upper - lower;
                ((p1 * p1 - p2 * p2) / (4.0 * viscosity * length * p2) * 0.25 * h * h).abs()
            }
            // the largest speed of the two states and of the gas between
            // the waves
            Self::ShockTube {
                left_velocity,
                right_velocity,
                ..
            } => self
                .star_velocity()
                .map_or(0.0, f64::abs)
                .max(left_velocity.abs())
                .max(right_velocity.abs()),
            // the particle velocity of one travelling pulse
            Self::SoundPulse {
                amplitude,
                sound_speed,
                rho,
                ..
            } => (amplitude / (2.0 * rho * sound_speed)).abs(),
            // the largest |ρu| = π A over the smallest ρ = 1/(1 + a)
            Self::VariableDensity {
                flux, temperature, ..
            } => std::f64::consts::PI * flux.abs() * (1.0 + temperature.abs()),
            Self::TaylorCouette {
                inner_radius,
                outer_radius,
                inner_omega,
                outer_omega,
                ..
            } => (inner_omega * inner_radius)
                .abs()
                .max((outer_omega * outer_radius).abs()),
            Self::SwirlingOutflow {
                radial_velocity,
                swirl,
                ..
            } => radial_velocity.abs().max(swirl.abs()),
        }
    }

    /// Sets the viscosity of the pressure gradient.
    pub fn with_viscosity(mut self, mu: f64) -> Self {
        if let Self::Poiseuille { viscosity, .. } | Self::PipePoiseuille { viscosity, .. } =
            &mut self
        {
            *viscosity = mu;
        }
        self
    }
}

/// Ghia et al. (1982), table I: y on the vertical centre line x = 0.5.
pub const GHIA_Y: [f64; 17] = [
    1.0000, 0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5000, 0.4531, 0.2813, 0.1719,
    0.1016, 0.0703, 0.0625, 0.0547, 0.0000,
];
/// Table I: u / U_lid at `GHIA_Y`, Re = 100.
pub const GHIA_U_RE100: [f64; 17] = [
    1.00000, 0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581, -0.21090,
    -0.15662, -0.10150, -0.06434, -0.04775, -0.04192, -0.03717, 0.00000,
];
/// Table I: u / U_lid at `GHIA_Y`, Re = 1000.
pub const GHIA_U_RE1000: [f64; 17] = [
    1.00000, 0.65928, 0.57492, 0.51117, 0.46604, 0.33304, 0.18719, 0.05702, -0.06080, -0.10648,
    -0.27805, -0.38289, -0.29730, -0.22220, -0.20196, -0.18109, 0.00000,
];
/// Ghia et al. (1982), table II: x on the horizontal centre line y = 0.5.
pub const GHIA_X: [f64; 17] = [
    1.0000, 0.9688, 0.9609, 0.9531, 0.9453, 0.9063, 0.8594, 0.8047, 0.5000, 0.2344, 0.2266, 0.1563,
    0.0938, 0.0781, 0.0703, 0.0625, 0.0000,
];
/// Table II: v / U_lid at `GHIA_X`, Re = 100.
pub const GHIA_V_RE100: [f64; 17] = [
    0.00000, -0.05906, -0.07391, -0.08864, -0.10313, -0.16914, -0.22445, -0.24533, 0.05454,
    0.17527, 0.17507, 0.16077, 0.12317, 0.10890, 0.10091, 0.09233, 0.00000,
];
/// Table II: v / U_lid at `GHIA_X`, Re = 1000.
pub const GHIA_V_RE1000: [f64; 17] = [
    0.00000, -0.21388, -0.27669, -0.33714, -0.39188, -0.51550, -0.42665, -0.31966, 0.02526,
    0.32235, 0.33075, 0.37095, 0.32627, 0.30353, 0.29012, 0.27485, 0.00000,
];

/// Reference data of a case, `[verification] reference`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Reference {
    /// Ghia et al. 1982, Re = 100.
    GhiaRe100,
    /// Ghia et al. 1982, Re = 1000.
    GhiaRe1000,
}

impl Reference {
    /// (y, u) on the vertical and (x, v) on the horizontal centre line.
    pub fn centre_lines(self) -> ([f64; 17], [f64; 17], [f64; 17], [f64; 17]) {
        match self {
            Self::GhiaRe100 => (GHIA_Y, GHIA_U_RE100, GHIA_X, GHIA_V_RE100),
            Self::GhiaRe1000 => (GHIA_Y, GHIA_U_RE1000, GHIA_X, GHIA_V_RE1000),
        }
    }

    /// Reynolds number of the data.
    pub fn reynolds(self) -> f64 {
        match self {
            Self::GhiaRe100 => 100.0,
            Self::GhiaRe1000 => 1000.0,
        }
    }

    /// Label for reports.
    pub fn label(self) -> &'static str {
        match self {
            Self::GhiaRe100 => "Ghia et al. (1982), Re = 100",
            Self::GhiaRe1000 => "Ghia et al. (1982), Re = 1000",
        }
    }
}

/// A reference value of the cylinder benchmark: the range of the
/// participants that Schäfer & Turek (1996) give as the reference
/// solution.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Range {
    /// Quantity.
    pub name: &'static str,
    /// Lower bound.
    pub lower: f64,
    /// Upper bound.
    pub upper: f64,
}

impl Range {
    /// Relative distance of `v` from the range (0 inside), over the
    /// midpoint.
    pub fn deviation(&self, v: f64) -> f64 {
        let mid = 0.5 * (self.lower + self.upper);
        let d = if v < self.lower {
            self.lower - v
        } else if v > self.upper {
            v - self.upper
        } else {
            0.0
        };
        d / mid.abs().max(f64::MIN_POSITIVE)
    }
}

/// Benchmark data of a case, `[verification] benchmark`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Benchmark {
    /// Schäfer & Turek (1996) 2D-1: channel 2.2 × 0.41 m, cylinder D = 0.1
    /// m at (0.2, 0.2), parabolic inflow with U_max = 0.3 m/s, ν = 10⁻³
    /// m²/s, Re = Ū D / ν = 20, steady.
    #[serde(rename = "schafer-turek-2d1")]
    SchaferTurek2d1,
    /// Schäfer & Turek (1996) 2D-2: as 2D-1 with U_max = 1.5 m/s, Re = 100,
    /// periodic vortex shedding.
    #[serde(rename = "schafer-turek-2d2")]
    SchaferTurek2d2,
}

impl Benchmark {
    /// Mean inflow velocity Ū = 2/3 U_max (m/s).
    pub fn mean_velocity(self) -> f64 {
        match self {
            Self::SchaferTurek2d1 => 0.2,
            Self::SchaferTurek2d2 => 1.0,
        }
    }

    /// Reynolds number Ū D / ν.
    pub fn reynolds(self) -> f64 {
        match self {
            Self::SchaferTurek2d1 => 20.0,
            Self::SchaferTurek2d2 => 100.0,
        }
    }

    /// Cylinder diameter (m).
    pub const DIAMETER: f64 = 0.1;

    /// The points of the pressure difference Δp = p(front) − p(back).
    pub const FRONT: [f64; 2] = [0.15, 0.2];
    /// See [`Self::FRONT`].
    pub const BACK: [f64; 2] = [0.25, 0.2];

    /// Reference ranges (Schäfer & Turek 1996, tables 3 and 4): 2D-1
    /// C_D, C_L, Δp; 2D-2 C_D,max, C_L,max, St, Δp at t₀ + 1/(2f) (t₀ the
    /// time of C_L,max).
    pub fn ranges(self) -> Vec<Range> {
        let r = |name, lower, upper| Range { name, lower, upper };
        match self {
            Self::SchaferTurek2d1 => vec![
                r("C_D", 5.57, 5.59),
                r("C_L", 0.0104, 0.0110),
                r("Δp (Pa)", 0.1172, 0.1176),
            ],
            Self::SchaferTurek2d2 => vec![
                r("C_D,max", 3.22, 3.24),
                r("C_L,max", 0.99, 1.01),
                r("St", 0.295, 0.305),
                r("Δp (Pa)", 2.46, 2.50),
            ],
        }
    }

    /// Label for reports.
    pub fn label(self) -> &'static str {
        match self {
            Self::SchaferTurek2d1 => "Schäfer & Turek (1996) 2D-1, Re = 20",
            Self::SchaferTurek2d2 => "Schäfer & Turek (1996) 2D-2, Re = 100",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use foehncraft_sph::rheology::{Law, Model, RheologySection};

    fn slit(s: RheologySection, g: f64, y: f64) -> f64 {
        let law = Law::new(&s, "m").unwrap().kernel();
        law_slit(&(law, 300.0, 1e5), g, 0.5, (y - 0.5).abs())
    }

    /// The profiles that have a closed form: a power law, a Bingham fluid
    /// and a Casson fluid (Casson 1959), the last two smoothed so sharply
    /// that it does not show.
    #[test]
    fn a_law_between_walls_takes_the_known_profiles() {
        let (g, h) = (10.0, 0.5);
        let power = RheologySection {
            consistency: Some(0.1),
            index: Some(0.5),
            ..Default::default()
        };
        let bingham = RheologySection {
            model: Model::HerschelBulkley,
            yield_stress: Some(1.5),
            consistency: Some(0.1),
            regularisation: Some(1e7),
            min_shear_rate: Some(1e-12),
            ..Default::default()
        };
        let casson = RheologySection {
            model: Model::Casson,
            yield_stress: Some(1.5),
            plastic_viscosity: Some(0.1),
            consistency: None,
            ..bingham.clone()
        };
        for y in [0.01, 0.1, 0.2, 0.3, 0.45, 0.5] {
            let s: f64 = h - y;
            let exact = (g / 0.1f64).powi(2) / 3.0 * (h.powi(3) - s.powi(3));
            let u = slit(power.clone(), g, y);
            assert!((u / exact - 1.0).abs() < 1e-9, "power law {y}: {u} {exact}");
            // the plug ends where the stress is the yield stress
            let s = s.max(0.15);
            let exact = (0.5 * g * (h * h - s * s) - 1.5 * (h - s)) / 0.1;
            let u = slit(bingham.clone(), g, y);
            assert!((u / exact - 1.0).abs() < 1e-5, "Bingham {y}: {u} {exact}");
            let exact = (0.5 * g * (h * h - s * s)
                - 4.0 / 3.0 * (1.5 * g).sqrt() * (h.powf(1.5) - s.powf(1.5))
                + 1.5 * (h - s))
                / 0.1;
            let u = slit(casson.clone(), g, y);
            assert!((u / exact - 1.0).abs() < 1e-3, "Casson {y}: {u} {exact}");
        }
    }
}
