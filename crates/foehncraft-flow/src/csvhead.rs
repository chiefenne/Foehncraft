//! The header of every `foehncraft-*` CSV table (D75, layout version 2,
//! D425): a block of `#` lines that is TOML once the leading `# ` of each
//! line is taken off, then the CSV header row and the data rows.
//!
//! ```text
//! # format = "foehncraft-residuals"
//! # version = 2
//! # foehncraft = "1.8.0"
//! # case = "cavity"
//! # solve = "steady"
//! # index = "iteration"
//! #
//! # [columns]
//! # iteration  = { role = "index", label = "Outer iteration", group = "index" }
//! # momentum_x = { unit = "-", label = "x-momentum residual (scaled)", group = "residual", scale = "log" }
//! iteration,momentum_x
//! 1,1.0e0
//! ```
//!
//! `[columns]` has one entry per CSV column, in the order of the header
//! row, keyed by the exact header text. Every table describes its columns
//! from the rules of its kind in this module ([`describe`]), so that no two
//! tables can drift apart; the contract test of `tests/csv_header.rs` checks
//! every table that the example cases write against the header row and the
//! known units ([`UNITS`]). The block holds no dates, host names or timings
//! (D84: byte-identical output).

use std::fmt::Write as _;

/// The version of the comment-line layout of every table.
pub const LAYOUT_VERSION: u32 = 2;

/// Every unit a column may give (`-`: dimensionless). The contract test
/// checks each `unit` of every table against this list.
pub const UNITS: &[&str] = &[
    "-",
    "s",
    "m",
    "m²",
    "m³",
    "m/s",
    "m²/s",
    "m²/s²",
    "m²/s³",
    "1/s",
    "kg",
    "kg/s",
    "kg/m³",
    "kg/kg",
    "kg m/s",
    "kg m²",
    "kg m²/s",
    "N",
    "N m",
    "Pa",
    "Pa s",
    "W",
    "W/m²",
    "J/m²",
    "W/(m² K)",
    "J",
    "K",
    "deg",
    "m³/s",
    "rad/s",
    "1/m",
    "m³/s²",
    "m/s²",
];

/// How the run that writes a table advances.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Solve {
    /// Outer iterations to a steady state.
    Steady,
    /// Time steps.
    Transient,
    /// Not said (a table of the final state whose `at` says it).
    Unknown,
}

/// One column of a table.
#[derive(Debug, Clone, PartialEq)]
pub struct Column {
    /// The exact header text.
    pub name: String,
    /// The SI unit; `None` for counters, names and mixed units.
    pub unit: Option<String>,
    /// Plain words.
    pub label: String,
    /// The group (`residual`, `linear`, `time`, `monitor`, `force`, ...);
    /// `unknown` when no rule of the kind matched (the contract test fails).
    pub group: String,
    /// `index` (the first column), `time`, or `None` for a value.
    pub role: Option<&'static str>,
    /// An axis hint: residuals are best shown on a log axis.
    pub log: bool,
}

/// A rule: a glob pattern of the header text (`*` matches any text, the
/// matches replace `{}` in the label in order), the unit (`""`: none), the
/// label and the group.
type Rule = (&'static str, &'static str, &'static str, &'static str);

const INDEX_ITERATION: Rule = ("iteration", "", "Outer iteration", "index");
const INDEX_STEP: Rule = ("step", "", "Time step", "index");
const TIME: Rule = ("time", "s", "Simulated time", "time");

/// Residuals and linear iterations: shared by `residuals` and `history`.
const RESIDUALS: &[Rule] = &[
    INDEX_ITERATION,
    INDEX_STEP,
    TIME,
    ("dt", "s", "Time step size", "time"),
    ("cfl", "-", "Largest Courant number", "time"),
    (
        "momentum_x",
        "-",
        "x-momentum residual (scaled)",
        "residual",
    ),
    (
        "momentum_y",
        "-",
        "y-momentum residual (scaled)",
        "residual",
    ),
    (
        "momentum_z",
        "-",
        "z-momentum residual (scaled)",
        "residual",
    ),
    (
        "continuity",
        "-",
        "Continuity residual (scaled)",
        "residual",
    ),
    (
        "bicgstab_x",
        "-",
        "BiCGStab iterations of x-momentum",
        "linear",
    ),
    (
        "bicgstab_y",
        "-",
        "BiCGStab iterations of y-momentum",
        "linear",
    ),
    (
        "bicgstab_z",
        "-",
        "BiCGStab iterations of z-momentum",
        "linear",
    ),
    ("bicgstab_*", "-", "BiCGStab iterations of {}", "linear"),
    (
        "cg",
        "-",
        "CG iterations of the pressure correction",
        "linear",
    ),
    (
        "krylov",
        "-",
        "Krylov iterations of the coupled system",
        "linear",
    ),
    ("outer", "-", "Outer iterations of the step", "linear"),
    ("first_order_*", "-", "Cells of {} at first order", "linear"),
    (
        "scalar_*",
        "-",
        "Residual of scalar {} (scaled)",
        "residual",
    ),
    ("energy", "-", "Energy residual (scaled)", "residual"),
    ("k", "-", "Residual of k (scaled)", "residual"),
    ("epsilon", "-", "Residual of epsilon (scaled)", "residual"),
    ("omega", "-", "Residual of omega (scaled)", "residual"),
    ("zeta", "-", "Residual of zeta (scaled)", "residual"),
    ("f", "-", "Residual of f (scaled)", "residual"),
    ("alpha", "-", "Residual of alpha (scaled)", "residual"),
    ("phi", "-", "Residual of phi (scaled)", "residual"),
    ("p0", "Pa", "Thermodynamic pressure", "balance"),
    ("mass", "kg", "Mass in the domain", "balance"),
    ("rho_min", "kg/m³", "Smallest density", "balance"),
    ("rho_max", "kg/m³", "Largest density", "balance"),
    ("volume", "m³", "Volume of the deforming mesh", "balance"),
];

const TIMING: &[Rule] = &[
    INDEX_ITERATION,
    INDEX_STEP,
    ("wall", "s", "Wall time", "run time"),
    ("gradients", "s", "Gradients and limiters", "run time"),
    ("momentum_assembly", "s", "Momentum assembly", "run time"),
    ("momentum_solve", "s", "Momentum solver", "run time"),
    ("pressure_assembly", "s", "Pressure assembly", "run time"),
    ("pressure_solve", "s", "Pressure solver", "run time"),
    ("multigrid_setup", "s", "Multigrid setup", "run time"),
    ("turbulence", "s", "Turbulence model", "run time"),
    ("scalars", "s", "Scalars and energy", "run time"),
    ("spray", "s", "Sprays", "run time"),
    (
        "other",
        "s",
        "Everything else (output, monitors, radiation, chemistry)",
        "run time",
    ),
    (
        "pressure_iterations",
        "-",
        "Iterations of the pressure solver",
        "linear",
    ),
    (
        "pressure_setups",
        "-",
        "Full setups of the pressure multigrid",
        "linear",
    ),
    (
        "pressure_refreshes",
        "-",
        "Refreshes of the pressure multigrid",
        "linear",
    ),
    ("cores_busy", "-", "Busy cores (Linux)", "machine"),
    (
        "page_reads",
        "-",
        "Memory pages read back from the disk (Linux)",
        "machine",
    ),
];

const BALANCE: &[Rule] = &[
    INDEX_ITERATION,
    INDEX_STEP,
    TIME,
    (
        "mass_outflow",
        "kg/s",
        "Net mass flow out of the domain",
        "balance",
    ),
    (
        "mass_relative",
        "-",
        "Mass imbalance over the largest mass flow",
        "balance",
    ),
    (
        "kinetic_energy",
        "J",
        "Kinetic energy in the domain",
        "balance",
    ),
    ("storage", "W", "Change of the kinetic energy", "balance"),
    ("boundary_power", "W", "Power of the boundaries", "balance"),
    (
        "body_force_power",
        "W",
        "Power of the body forces",
        "balance",
    ),
    ("viscous_dissipation", "W", "Viscous dissipation", "balance"),
    (
        "numerical_dissipation",
        "W",
        "Numerical dissipation",
        "balance",
    ),
    (
        "numerical_relative",
        "-",
        "Numerical dissipation over the viscous one",
        "balance",
    ),
    (
        "pressure_dissipation",
        "W",
        "Dissipation of the pressure coupling",
        "balance",
    ),
    (
        "scheme_dissipation",
        "W",
        "Dissipation of the convection scheme",
        "balance",
    ),
    ("shaft_power", "W", "Shaft power of the rotors", "balance"),
    (
        "subgrid_dissipation",
        "W",
        "Subgrid part of the viscous dissipation (large-eddy simulation)",
        "balance",
    ),
    (
        "subgrid_dissipation_interface",
        "W",
        "Subgrid dissipation at the interface of two fluids",
        "balance",
    ),
    ("E_in", "W", "Energy flowing in", "heat"),
    ("E_out", "W", "Energy flowing out", "heat"),
    ("E_source", "W", "Energy sources", "heat"),
    ("E_work", "W", "Work on the domain", "heat"),
    ("dE_dt", "W", "Change of the energy in the domain", "heat"),
    ("first_law_balance", "W", "First-law imbalance", "heat"),
    (
        "first_law_relative",
        "-",
        "First-law imbalance, relative",
        "heat",
    ),
    (
        "E_source_reaction",
        "W",
        "Energy source of the reactions",
        "heat",
    ),
    (
        "E_source_radiation",
        "W",
        "Energy source of the radiation",
        "heat",
    ),
];

const BOUNDARIES: &[Rule] = &[
    ("boundary", "", "Boundary name", "index"),
    ("type", "", "Boundary type", "boundary"),
    ("area", "m²", "Area", "boundary"),
    (
        "mass_flow",
        "kg/s",
        "Mass flow, positive out of the domain",
        "boundary",
    ),
    ("mean_pressure", "Pa", "Area-mean pressure", "boundary"),
    (
        "force_x",
        "N",
        "Force of the fluid on the boundary, x",
        "force",
    ),
    (
        "force_y",
        "N",
        "Force of the fluid on the boundary, y",
        "force",
    ),
    (
        "force_z",
        "N",
        "Force of the fluid on the boundary, z",
        "force",
    ),
    (
        "torque",
        "N m",
        "Torque about the axis of its rotor",
        "force",
    ),
];

/// Columns per scalar of a wall: temperature first, then any scalar.
const WALL: &[Rule] = &[
    ("x", "m", "Face centroid x", "index"),
    ("y", "m", "Face centroid y", "geometry"),
    ("z", "m", "Face centroid z", "geometry"),
    ("pressure", "Pa", "Pressure", "wall"),
    ("tau_x", "Pa", "Wall shear stress x", "wall"),
    ("tau_y", "Pa", "Wall shear stress y", "wall"),
    ("tau_z", "Pa", "Wall shear stress z", "wall"),
    ("y_plus", "-", "y+ of the first cell", "wall"),
    ("u_tau", "m/s", "Friction velocity", "wall"),
    ("temperature_wall", "K", "Wall temperature", "heat"),
    (
        "temperature_flux",
        "W/m²",
        "Wall heat flux into the fluid",
        "heat",
    ),
    (
        "temperature_h",
        "W/(m² K)",
        "Heat transfer coefficient",
        "heat",
    ),
    ("temperature_t_plus", "-", "T+ of the temperature", "heat"),
    ("*_wall", "-", "Wall value of scalar {}", "scalar"),
    (
        "*_flux",
        "m/s",
        "Diffusive flux of scalar {} into the domain per unit area",
        "scalar",
    ),
    ("*_h", "m/s", "Transfer coefficient of scalar {}", "scalar"),
    ("*_t_plus", "-", "Scalar {} in wall units", "scalar"),
];

const LINE: &[Rule] = &[
    ("s", "m", "Distance from the start of the line", "index"),
    ("x", "m", "x", "geometry"),
    ("y", "m", "y", "geometry"),
    ("z", "m", "z", "geometry"),
    ("u", "m/s", "Velocity x", "field"),
    ("v", "m/s", "Velocity y", "field"),
    ("w", "m/s", "Velocity z", "field"),
    ("p", "Pa", "Pressure", "field"),
    ("k", "m²/s²", "Turbulent kinetic energy", "field"),
    ("epsilon", "m²/s³", "Dissipation rate", "field"),
    ("omega", "1/s", "Specific dissipation rate", "field"),
    ("nu_t", "m²/s", "Turbulent viscosity", "field"),
    ("viscosity", "Pa s", "Viscosity of the fluid's law", "field"),
    ("shear_rate", "1/s", "Shear rate", "field"),
    ("fill_time", "s", "Fill time", "field"),
    ("wall_distance", "m", "Wall distance", "field"),
    ("zeta", "-", "zeta", "field"),
    ("f", "1/s", "Elliptic relaxation f", "field"),
    ("phi", "-", "phi", "field"),
    ("alpha", "-", "Elliptic blending alpha", "field"),
    ("temperature", "K", "Temperature", "field"),
    (
        "alpha_gas",
        "-",
        "Gas volume fraction (all dispersed phases)",
        "field",
    ),
    (
        "alpha_dispersed",
        "-",
        "Volume fraction of all dispersed phases",
        "field",
    ),
    ("u_gas", "m/s", "Gas velocity x", "field"),
    ("v_gas", "m/s", "Gas velocity y", "field"),
    ("w_gas", "m/s", "Gas velocity z", "field"),
    (
        "u_rel",
        "m/s",
        "Velocity relative to the turning zone, x",
        "field",
    ),
    (
        "v_rel",
        "m/s",
        "Velocity relative to the turning zone, y",
        "field",
    ),
    (
        "w_rel",
        "m/s",
        "Velocity relative to the turning zone, z",
        "field",
    ),
    ("c_r", "m/s", "Radial velocity", "field"),
    ("c_u", "m/s", "Circumferential velocity", "field"),
    ("c_a", "m/s", "Axial velocity", "field"),
    ("w_u", "m/s", "Relative circumferential velocity", "field"),
    ("*", "-", "Cell value of {}", "field"),
];

const PROBES: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "*_u_rel",
        "m/s",
        "Velocity relative to the turning zone at {}, x",
        "probe",
    ),
    (
        "*_v_rel",
        "m/s",
        "Velocity relative to the turning zone at {}, y",
        "probe",
    ),
    (
        "*_w_rel",
        "m/s",
        "Velocity relative to the turning zone at {}, z",
        "probe",
    ),
    ("*_u", "m/s", "Velocity at {}, x", "probe"),
    ("*_v", "m/s", "Velocity at {}, y", "probe"),
    ("*_w", "m/s", "Velocity at {}, z", "probe"),
    ("*_p", "Pa", "Pressure at {}", "probe"),
    ("*_T", "K", "Temperature at {}", "probe"),
    (
        "*_crystallinity",
        "-",
        "Mass share of crystal at {}",
        "probe",
    ),
    ("*_cure", "-", "Degree of cure at {}", "probe"),
];

const FORCES: &[Rule] = &[
    INDEX_STEP,
    TIME,
    ("*_fx", "N", "Force of the fluid on {}, x", "force"),
    ("*_fy", "N", "Force of the fluid on {}, y", "force"),
    ("*_fz", "N", "Force of the fluid on {}, z", "force"),
    (
        "*_torque",
        "N m",
        "Torque on {} about the axis of its rotor",
        "force",
    ),
    ("*_angle", "deg", "Angle of rotor {}", "force"),
    ("*_flow", "m³/s", "Volume flow of machine {}", "force"),
    ("*_dpt", "Pa", "Total pressure rise of machine {}", "force"),
    ("*_head", "m", "Head of machine {}", "force"),
    ("*_power", "W", "Shaft power of {}", "force"),
    ("*_efficiency", "-", "Efficiency of machine {}", "force"),
    ("cd", "-", "Drag coefficient", "force"),
    ("cl", "-", "Lift coefficient", "force"),
];

const HEAT: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "conduction",
        "W",
        "Heat conducted in through the boundaries",
        "heat",
    ),
    (
        "convection",
        "W",
        "Sensible enthalpy carried in by the flow",
        "heat",
    ),
    ("source", "W", "Heat sources", "heat"),
    (
        "released",
        "W",
        "Heat set free by crystals and curing",
        "heat",
    ),
    (
        "volume_heat",
        "W",
        "Heat of the volume that vents or shrinks away (negative)",
        "heat",
    ),
    (
        "storage",
        "W",
        "Heat stored in the step, all regions",
        "heat",
    ),
    (
        "inertia_scaling",
        "W",
        "Extra storage of the accelerated solids",
        "heat",
    ),
    (
        "imbalance",
        "W",
        "Conduction + convection + source - storage",
        "heat",
    ),
    (
        "relative",
        "-",
        "Imbalance over the largest heat flow",
        "heat",
    ),
    ("*_storage", "W", "Heat stored in region {}", "heat"),
    (
        "*_heat",
        "W",
        "Heat through {} into the fluid or the solid",
        "heat",
    ),
];

const MOISTURE: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "*_moisture_min",
        "kg/kg",
        "Smallest moisture of {}",
        "moisture",
    ),
    (
        "*_moisture_max",
        "kg/kg",
        "Largest moisture of {}",
        "moisture",
    ),
    (
        "*_moisture",
        "kg/kg",
        "Mean moisture of {} over the dry solid",
        "moisture",
    ),
    (
        "*_liquid",
        "kg",
        "Liquid held by the matrix of {}",
        "moisture",
    ),
    (
        "*_vapour",
        "kg/s",
        "Vapour from {} into the gas",
        "moisture",
    ),
    (
        "*_latent",
        "W",
        "Latent heat into the matrix of {}",
        "moisture",
    ),
    (
        "*_matrix_temperature",
        "K",
        "Mean matrix temperature of {}",
        "moisture",
    ),
    (
        "*_gas_temperature",
        "K",
        "Mean gas temperature of {}",
        "moisture",
    ),
];

const CASTING: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "*_pools",
        "",
        "Pools of melt in {} that do not touch (liquid fraction above feeding_limit)",
        "casting",
    ),
    (
        "*_largest_pool",
        "m³",
        "Melt in the largest pool of {}",
        "casting",
    ),
];

const SEGREGATION: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "*_mean",
        "",
        "Mean mass fraction of the solute in {}",
        "segregation",
    ),
    (
        "*_min",
        "",
        "Smallest mass fraction of the solute in {}",
        "segregation",
    ),
    (
        "*_max",
        "",
        "Largest mass fraction of the solute in {}",
        "segregation",
    ),
    (
        "*_deviation",
        "",
        "Root mean square of C/C0 - 1 in {}",
        "segregation",
    ),
];

const MELTING: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "energy_solves",
        "",
        "Energy solves of the last outer iteration of the step",
        "melting",
    ),
    (
        "*_liquid_fraction",
        "",
        "Mean liquid fraction of {} by volume",
        "melting",
    ),
    (
        "*_liquid_volume",
        "m³",
        "Volume of the liquid in {}",
        "melting",
    ),
    (
        "*_solid_volume",
        "m³",
        "Volume of the solid in {}",
        "melting",
    ),
    (
        "*_latent_heat",
        "J",
        "Latent heat held by the liquid in {}",
        "melting",
    ),
];

const SPRAY: &[Rule] = &[
    INDEX_ITERATION,
    INDEX_STEP,
    TIME,
    ("pass", "-", "Stream pass", "spray"),
    ("relaxation", "-", "Relaxation of the pass", "spray"),
    (
        "source_residual",
        "-",
        "Source residual of the pass",
        "residual",
    ),
    (
        "residual_momentum",
        "-",
        "Momentum source residual",
        "residual",
    ),
    ("residual_heat", "-", "Heat source residual", "residual"),
    ("residual_vapour", "-", "Vapour source residual", "residual"),
    ("streams", "-", "Streams", "spray"),
    (
        "streams_per_cell_max",
        "-",
        "Most streams in a cell",
        "spray",
    ),
    (
        "residence_mean_s",
        "s",
        "Mass-flow mean residence time",
        "spray",
    ),
    ("residence_max_s", "s", "Longest residence time", "spray"),
    ("*_kg_s", "kg/s", "Liquid mass flow: {}", "spray"),
    ("parcels", "-", "Parcels in the flow", "spray"),
    ("lost_parcels", "-", "Parcels lost", "spray"),
    ("rebounds", "-", "Rebounds", "spray"),
    ("substeps", "-", "Sub-steps", "spray"),
    ("com_x", "m", "Centre of mass of the liquid, x", "spray"),
    ("com_y", "m", "Centre of mass of the liquid, y", "spray"),
    ("com_z", "m", "Centre of mass of the liquid, z", "spray"),
    ("d32_m", "m", "Sauter mean diameter", "spray"),
    ("t_mean_k", "K", "Mass-mean droplet temperature", "spray"),
    ("*.parcels", "-", "Parcels of injector {}", "spray"),
    (
        "*.in_flow_kg",
        "kg",
        "Liquid of injector {} in the flow",
        "spray",
    ),
    (
        "*.penetration_m",
        "m",
        "Liquid penetration of injector {}",
        "spray",
    ),
    (
        "*.farthest_m",
        "m",
        "Farthest parcel of injector {}",
        "spray",
    ),
    (
        "*.liquid_length_*_m",
        "m",
        "Liquid length of injector {}, threshold {}",
        "spray",
    ),
    (
        "*.vapour_penetration_m",
        "m",
        "Vapour penetration of injector {}",
        "spray",
    ),
    ("*_kg", "kg", "Liquid mass: {}", "spray"),
    ("passes", "-", "Parcel passes of the step", "spray"),
    ("coupling_lag", "-", "Coupling lag of the passes", "spray"),
    (
        "unconverged",
        "-",
        "1: passes ended above the tolerance",
        "spray",
    ),
    (
        "gas_force_x",
        "N",
        "Momentum the gas receives per second, x",
        "spray",
    ),
    (
        "gas_force_y",
        "N",
        "Momentum the gas receives per second, y",
        "spray",
    ),
    (
        "gas_force_z",
        "N",
        "Momentum the gas receives per second, z",
        "spray",
    ),
    ("*_w", "W", "Power: {}", "spray"),
    (
        "coupling_max",
        "-",
        "Largest coupling ratio of a cell",
        "spray",
    ),
    (
        "coupling_share",
        "-",
        "Share of the spray cells with a ratio above 1",
        "spray",
    ),
    (
        "coupling_heat_max",
        "-",
        "Largest heat coupling ratio of a cell",
        "spray",
    ),
    (
        "coupling_vapour_max",
        "-",
        "Largest vapour coupling ratio of a cell",
        "spray",
    ),
    (
        "liquid_fraction_max",
        "-",
        "Largest liquid volume fraction",
        "spray",
    ),
    (
        "liquid_share_max",
        "-",
        "Largest liquid volume fraction in the gas equations",
        "spray",
    ),
    (
        "liquid_capped_cells",
        "-",
        "Cells held at max_liquid_fraction",
        "spray",
    ),
    (
        "solids_max",
        "-",
        "Largest solids share of a dense flow",
        "spray",
    ),
    ("stress_max_pa", "Pa", "Largest particle stress", "spray"),
    (
        "collision_loss_j",
        "J",
        "Kinetic energy the collisions took in the step",
        "spray",
    ),
    (
        "stress_newton",
        "-",
        "Newton steps of the particle stress",
        "spray",
    ),
    (
        "stress_cg",
        "-",
        "Conjugate-gradient steps of the particle stress",
        "spray",
    ),
    (
        "parcels_per_cell_max",
        "-",
        "Most parcels in a cell",
        "spray",
    ),
    (
        "evaporated_parcels",
        "-",
        "Parcels evaporated completely",
        "spray",
    ),
    (
        "evaporated_streams",
        "-",
        "Streams evaporated completely",
        "spray",
    ),
    (
        "limiter_cells",
        "-",
        "Cells held back by the saturation limiter",
        "spray",
    ),
    ("child_parcels", "-", "Child parcels shed", "spray"),
    ("rt_breakups", "-", "Rayleigh-Taylor breakups", "spray"),
    (
        "act_children",
        "-",
        "Child parcels from nozzle turbulence or cavitation",
        "spray",
    ),
    ("collisions", "-", "Colliding parcel pairs", "spray"),
    ("coalescences", "-", "Coalescences", "spray"),
    ("drop_collisions", "-", "Drop collisions", "spray"),
    (
        "merged_parcels",
        "-",
        "Parcels merged by coalescence",
        "spray",
    ),
    (
        "collision_capped_cells",
        "-",
        "Cell steps with capped pairs",
        "spray",
    ),
];

const SPRAY_HISTOGRAM: &[Rule] = &[
    INDEX_STEP,
    ("time", "s", "End of the interval", "time"),
    (
        "bin",
        "-",
        "Bin (-1 below the first, bins above the last)",
        "spray",
    ),
    ("d_lo", "m", "Lower diameter of the bin", "spray"),
    ("d_hi", "m", "Upper diameter of the bin", "spray"),
    ("droplets", "-", "Crossings in the interval", "spray"),
    ("mass", "kg", "Mass crossing in the interval", "spray"),
];

const DATUMS: &[Rule] = &[
    INDEX_STEP,
    TIME,
    ("*.area", "m²", "Area of {}", "monitor"),
    ("*.mass_flow", "kg/s", "Mass flow through {}", "monitor"),
    ("*.volume_flow", "m³/s", "Volume flow through {}", "monitor"),
    (
        "*.momentum_flow_*",
        "N",
        "Momentum flow through {}, {}",
        "monitor",
    ),
    (
        "*.velocity_*_area",
        "m/s",
        "Area-mean velocity on {}, {}",
        "monitor",
    ),
    (
        "*.velocity_*_volume",
        "m/s",
        "Volume-mean velocity in {}, {}",
        "monitor",
    ),
    (
        "*.pressure_area",
        "Pa",
        "Area-mean pressure on {}",
        "monitor",
    ),
    (
        "*.pressure_volume",
        "Pa",
        "Volume-mean pressure in {}",
        "monitor",
    ),
    (
        "*.temperature_area",
        "K",
        "Area-mean temperature on {}",
        "monitor",
    ),
    (
        "*.temperature_mass",
        "K",
        "Mass-flow mean temperature on {}",
        "monitor",
    ),
    (
        "*.temperature_volume",
        "K",
        "Volume-mean temperature in {}",
        "monitor",
    ),
    (
        "*.cut_error",
        "-",
        "Cut plane against the snapped plane, {}",
        "monitor",
    ),
    ("*.volume", "m³", "Volume of {}", "monitor"),
    (
        "*.liquid_kg_pos",
        "kg",
        "Liquid through {} along its direction",
        "spray",
    ),
    (
        "*.liquid_kg_neg",
        "kg",
        "Liquid through {} against its direction",
        "spray",
    ),
    ("*.liquid_kg", "kg", "Liquid in {}", "spray"),
    (
        "*.liquid_rate",
        "kg/s",
        "Net liquid rate through {}",
        "spray",
    ),
    ("*.crossings", "-", "Parcel crossings of {}", "spray"),
    ("*.parcels", "-", "Parcels in {}", "spray"),
    ("*.d10", "m", "Mean diameter d10 at {}", "spray"),
    ("*.d32", "m", "Sauter mean diameter at {}", "spray"),
    ("*.dv50", "m", "Volume median diameter at {}", "spray"),
    ("*.*_area", "-", "Area mean on {} of scalar {}", "monitor"),
    (
        "*.*_mass",
        "-",
        "Mass-flow mean on {} of scalar {}",
        "monitor",
    ),
    (
        "*.*_volume",
        "-",
        "Volume mean in {} of scalar {}",
        "monitor",
    ),
];

const CHEMISTRY: &[Rule] = &[
    (
        "step",
        "",
        "Time step (outer iteration in a steady run)",
        "index",
    ),
    TIME,
    (
        "heat_release",
        "W",
        "Heat release of the reactions",
        "chemistry",
    ),
    ("production_*", "kg/s", "Net production of {}", "chemistry"),
    ("steps", "-", "Integrator steps over all cells", "chemistry"),
    ("rejected", "-", "Rejected integrator steps", "chemistry"),
    ("cells", "-", "Cells that reacted", "chemistry"),
    (
        "failed",
        "-",
        "Cells whose fine-structure reactor failed",
        "chemistry",
    ),
    (
        "clipped",
        "-",
        "Cells at the largest fine-structure fraction",
        "chemistry",
    ),
    (
        "tau_min",
        "s",
        "Shortest fine-structure residence time",
        "chemistry",
    ),
    (
        "tau_max",
        "s",
        "Longest fine-structure residence time",
        "chemistry",
    ),
    (
        "fraction_max",
        "-",
        "Largest fine-structure fraction",
        "chemistry",
    ),
];

/// `erosion.csv` (`[two_fluid.cavitation.erosion]`, step 36 stage CV6).
const EROSION: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "collapse_power",
        "W",
        "Power of the collapsing vapour",
        "phase",
    ),
    (
        "released_power",
        "W",
        "Power sent off by the collapses",
        "phase",
    ),
    ("wall_power", "W", "Collapse power on the walls", "phase"),
    (
        "wall_power_max",
        "W/m²",
        "Largest collapse power on a wall face",
        "phase",
    ),
    ("collapse_energy", "J", "Collapse energy so far", "phase"),
    ("released_energy", "J", "Energy sent off so far", "phase"),
    (
        "returned_energy",
        "J",
        "Energy taken back by growing vapour so far",
        "phase",
    ),
    (
        "outflow_energy",
        "J",
        "Collapse energy carried out so far",
        "phase",
    ),
    (
        "held_energy",
        "J",
        "Collapse energy held by the bubbles",
        "phase",
    ),
    (
        "wall_energy",
        "J",
        "Collapse energy on the walls so far",
        "phase",
    ),
    (
        "wall_pressure_max",
        "Pa",
        "Largest wall pressure so far",
        "phase",
    ),
];

/// `erosion_<wall>.csv` (`[two_fluid.cavitation.erosion]`, stage CV6).
const EROSION_WALL: &[Rule] = &[
    ("x", "m", "Face centroid x", "index"),
    ("y", "m", "Face centroid y", "geometry"),
    ("z", "m", "Face centroid z", "geometry"),
    ("area", "m²", "Area of the face", "geometry"),
    ("energy", "J/m²", "Collapse energy on the wall", "phase"),
    (
        "power_mean",
        "W/m²",
        "Mean collapse power on the wall",
        "phase",
    ),
    (
        "aggressiveness",
        "W/m²",
        "Mean collapse power weighted with its energy",
        "phase",
    ),
    (
        "power_max",
        "W/m²",
        "Largest collapse power on the wall",
        "phase",
    ),
    ("wall_pressure_max", "Pa", "Largest wall pressure", "phase"),
];

/// `nozzle.csv` (`[[output.nozzle]]`, step 36 stage CV4).
const NOZZLE: &[Rule] = &[
    INDEX_STEP,
    TIME,
    ("*.mass_flow", "kg/s", "Mass flow of nozzle {}", "monitor"),
    (
        "*.momentum_flux",
        "N",
        "Momentum flux of nozzle {}",
        "monitor",
    ),
    (
        "*.upstream_pressure",
        "Pa",
        "Total pressure upstream of nozzle {}",
        "monitor",
    ),
    (
        "*.downstream_pressure",
        "Pa",
        "Static pressure downstream of nozzle {}",
        "monitor",
    ),
    (
        "*.discharge_coefficient",
        "-",
        "Discharge coefficient of nozzle {}",
        "monitor",
    ),
    (
        "*.area_contraction",
        "-",
        "Area contraction of nozzle {}",
        "monitor",
    ),
    (
        "*.vapour_fraction",
        "-",
        "Vapour fraction at the exit of nozzle {}",
        "monitor",
    ),
];

const MOULD: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "*_surface_T",
        "K",
        "Mean temperature of the first mould layer behind {}",
        "wall",
    ),
    (
        "*_coolant_heat",
        "W",
        "Heat flow from the mould behind {} to the coolant",
        "wall",
    ),
    (
        "*_heat",
        "W",
        "Heat flow from the cavity into the mould behind {}",
        "wall",
    ),
    (
        "mould_heat",
        "J",
        "Heat from the cavity into the mould since the start",
        "account",
    ),
    (
        "coolant_heat",
        "J",
        "Heat from the mould to the coolant since the start",
        "account",
    ),
    (
        "mould_stored",
        "J",
        "Heat the mould holds above the coolant temperature",
        "account",
    ),
    (
        "gate_heat",
        "J",
        "Heat that came through the open boundaries since the start, by the flow (above the coolant temperature, with the heat of crystallisation it carries) and by conduction",
        "account",
    ),
    (
        "part_heat",
        "J",
        "Heat the part holds above the coolant temperature, with the heat its crystals can still set free",
        "part",
    ),
    (
        "shrinkage_heat",
        "J",
        "Heat of the volume the melt gave up as it shrank since the start, which the energy equation does not keep",
        "account",
    ),
    ("part_volume", "m³", "Volume of the part", "part"),
    ("part_mean_T", "K", "Mean temperature of the part", "part"),
    ("part_max_T", "K", "Hottest place of the part", "part"),
    (
        "part_cold_share",
        "-",
        "Volume share of the part below the ejection temperature",
        "part",
    ),
];

const VOF: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "volume",
        "m³",
        "Volume of phase 1 (dispersed: all phases)",
        "phase",
    ),
    (
        "volume_out",
        "m³",
        "Net volume out through the boundaries",
        "phase",
    ),
    ("clipped", "m³", "Volume clipped", "phase"),
    (
        "sum_clipped",
        "m³",
        "Volume clipped to keep the sum",
        "phase",
    ),
    ("substeps", "-", "Sub-steps", "phase"),
    (
        "dispersion_iterations",
        "-",
        "Iterations of the dispersion",
        "phase",
    ),
    ("alpha_min", "-", "Smallest volume fraction", "phase"),
    ("alpha_max", "-", "Largest volume fraction", "phase"),
    (
        "alpha_sum_error",
        "-",
        "Error of the sum of the volume fractions",
        "phase",
    ),
    ("gas_residual", "-", "Gas residual", "residual"),
    ("x_min", "m", "Extent of the phase, x min", "phase"),
    ("x_max", "m", "Extent of the phase, x max", "phase"),
    ("y_min", "m", "Extent of the phase, y min", "phase"),
    ("y_max", "m", "Extent of the phase, y max", "phase"),
    ("z_min", "m", "Extent of the phase, z min", "phase"),
    ("z_max", "m", "Extent of the phase, z max", "phase"),
    ("evaporated", "kg", "Net mass evaporated", "phase"),
    ("phase_rate", "kg/s", "Phase change rate", "phase"),
    ("interface_cells", "-", "Interface cells", "phase"),
    ("interface_area", "m²", "Interface area", "phase"),
    ("surface_energy", "J", "Surface energy", "energy"),
    ("subgrid_energy", "J", "Subgrid kinetic energy", "energy"),
    (
        "subgrid_tension_power",
        "W",
        "Work of the subgrid surface tension on the subgrid motion",
        "power",
    ),
    (
        "subgrid_weight_power",
        "W",
        "Work of gravity on the subgrid mass flux",
        "power",
    ),
    ("volume_*", "m³", "Volume of phase {}", "phase"),
    ("alpha_max_*", "-", "Largest volume fraction of {}", "phase"),
    ("wall_heat", "W", "Wall heat", "heat"),
    (
        "wall_evaporation_heat",
        "W",
        "Wall heat of evaporation",
        "heat",
    ),
    ("wall_vapour_heat", "W", "Wall heat into the vapour", "heat"),
    ("wall_vapour", "kg/s", "Vapour made at the wall", "phase"),
    (
        "interface_vapour",
        "kg/s",
        "Vapour made at the interface",
        "phase",
    ),
    (
        "max_wall_temperature",
        "K",
        "Largest wall temperature",
        "heat",
    ),
    ("enthalpy_out", "W", "Enthalpy out less in", "heat"),
    (
        "energy_iterations_*",
        "-",
        "Energy iterations of the {}",
        "linear",
    ),
    ("heat", "J", "Heat content of all phases", "heat"),
    (
        "vapour_volume",
        "m³",
        "Vapour volume of cavitation",
        "phase",
    ),
    ("vaporised", "kg/s", "Vapour made by cavitation", "phase"),
    (
        "condensed",
        "kg/s",
        "Vapour condensed by cavitation",
        "phase",
    ),
    (
        "vaporised_sum",
        "kg",
        "Vapour made by cavitation so far",
        "phase",
    ),
    (
        "condensed_sum",
        "kg",
        "Vapour condensed by cavitation so far",
        "phase",
    ),
    (
        "pressure_above_vapour_min",
        "Pa",
        "Lowest pressure above the vapour pressure",
        "field",
    ),
    ("bubbles", "-", "Bubbles in the domain", "phase"),
    (
        "bubble_diameter_max",
        "m",
        "Largest bubble diameter",
        "phase",
    ),
    (
        "number_substeps",
        "-",
        "Sub-steps of the bubble number density",
        "linear",
    ),
    (
        "heat_imbalance_relative",
        "-",
        "Relative error of the heat balance",
        "heat",
    ),
    (
        "volume_source_max",
        "-",
        "Largest volume source of the densities per step",
        "phase",
    ),
    (
        "liquid_temperature_min",
        "K",
        "Smallest liquid temperature",
        "heat",
    ),
    (
        "liquid_temperature_max",
        "K",
        "Largest liquid temperature",
        "heat",
    ),
    (
        "temperature_*_min",
        "K",
        "Smallest temperature of {}",
        "heat",
    ),
    (
        "temperature_*_max",
        "K",
        "Largest temperature of {}",
        "heat",
    ),
    ("density_*_min", "kg/m³", "Smallest density of {}", "phase"),
    ("density_*_max", "kg/m³", "Largest density of {}", "phase"),
    (
        "*_height",
        "m",
        "Height of phase 1 at the gauge {}",
        "phase",
    ),
    (
        "pvt_mass",
        "kg",
        "Mass of the phase with a pvt table",
        "phase",
    ),
];

const FOG: &[Rule] = &[
    ("time", "s", "Simulated time", "index"),
    ("condensed_kg_s", "kg/s", "Condensation rate", "fog"),
    ("latent_w", "W", "Latent heat released", "fog"),
    ("nucleated_s", "1/s", "Nucleation rate", "fog"),
    ("liquid_kg", "kg", "Fog liquid", "fog"),
    ("number", "-", "Droplet number", "fog"),
    ("max_saturation", "-", "Largest saturation ratio", "fog"),
    (
        "capped_cells",
        "-",
        "Cells whose sub-steps were capped",
        "fog",
    ),
    ("sub_steps", "-", "Sub-steps", "fog"),
    ("handover_kg_s", "kg/s", "Fog handed over to parcels", "fog"),
    ("handover_parcels", "-", "Parcels handed over", "fog"),
    ("water_kg", "kg", "Water in the domain", "fog"),
    ("activated_s", "1/s", "Nuclei activated", "fog"),
    ("removed_s", "1/s", "Droplets removed", "fog"),
    ("pdf_cells", "-", "Cells on the beta-PDF", "fog"),
    ("merged_s", "1/s", "Droplets lost by merging", "fog"),
    ("deposited_kg_s", "kg/s", "Fog deposited on walls", "fog"),
    ("deposited_s", "1/s", "Droplets deposited on walls", "fog"),
    ("limited_cells", "-", "Cells whose drift was cut", "fog"),
    (
        "max_pdf_saturation",
        "-",
        "Largest saturation ratio over the PDF",
        "fog",
    ),
    (
        "pdf_nucleation_s",
        "1/s",
        "Nucleation rate over the PDF",
        "fog",
    ),
    (
        "mean_nucleation_s",
        "1/s",
        "Nucleation rate at the cell mean",
        "fog",
    ),
];

const STATISTICS: &[Rule] = &[
    ("quantity", "", "Series", "index"),
    ("mean", "", "Mean (unit of the series)", "statistics"),
    ("rms", "", "RMS (unit of the series)", "statistics"),
    (
        "min",
        "",
        "Smallest value (unit of the series)",
        "statistics",
    ),
    (
        "max",
        "",
        "Largest value (unit of the series)",
        "statistics",
    ),
    (
        "half_width_95",
        "",
        "Half width of the 95 % interval of the mean",
        "statistics",
    ),
    (
        "batch_correlation",
        "-",
        "Lag-1 correlation of the batch means",
        "statistics",
    ),
    ("verdict", "", "Verdict", "statistics"),
];

const STATISTICS_PHASE: &[Rule] = &[
    ("phase", "-", "Bin centre, fraction of the period", "index"),
    ("weight", "s", "Time in the bin", "statistics"),
];

/// The profile over the homogeneous directions (step 37, LES2).
const STATISTICS_PROFILE: &[Rule] = &[
    ("x", "m", "x of the profile point", "index"),
    ("y", "m", "y of the profile point", "index"),
    ("z", "m", "z of the profile point", "index"),
    ("cells", "-", "Cells averaged", "statistics"),
    ("volume", "m³", "Volume averaged", "statistics"),
    ("mean_velocity_*", "m/s", "Mean velocity {}", "statistics"),
    (
        "rms_velocity_*",
        "m/s",
        "RMS of the velocity {}",
        "statistics",
    ),
    ("mean_pressure", "Pa", "Mean pressure", "statistics"),
    ("rms_pressure", "Pa", "RMS of the pressure", "statistics"),
    (
        "mean_k",
        "m²/s²",
        "Mean turbulent kinetic energy",
        "statistics",
    ),
    (
        "rms_k",
        "m²/s²",
        "RMS of the turbulent kinetic energy",
        "statistics",
    ),
    (
        "covariance_velocity_*",
        "",
        "Covariance of the velocity {}",
        "statistics",
    ),
    ("mean_*", "", "Mean of {}", "statistics"),
    ("rms_*", "", "RMS of {}", "statistics"),
];

/// The energy spectra along a homogeneous direction (step 37, LES2).
const STATISTICS_SPECTRA: &[Rule] = &[
    ("wavenumber", "1/m", "Wavenumber", "index"),
    ("E_uu", "m³/s²", "Energy spectrum of u", "statistics"),
    ("E_vv", "m³/s²", "Energy spectrum of v", "statistics"),
    ("E_ww", "m³/s²", "Energy spectrum of w", "statistics"),
];

/// The two-point correlations along a homogeneous direction (LES2).
const STATISTICS_CORRELATION: &[Rule] = &[
    ("separation", "m", "Separation", "index"),
    ("R_uu", "-", "Two-point correlation of u", "statistics"),
    ("R_vv", "-", "Two-point correlation of v", "statistics"),
    ("R_ww", "-", "Two-point correlation of w", "statistics"),
];

const CYCLE_COUPLING: &[Rule] = &[
    ("update", "", "Update", "index"),
    ("time", "s", "End of the fluid phase", "time"),
    ("cycles", "-", "Cycles of the fluid phase", "cycle"),
    ("periodic", "-", "1: within the cycle tolerance", "cycle"),
    (
        "cycle_change",
        "-",
        "Change of the mean interface heat flow",
        "cycle",
    ),
    (
        "heat_change",
        "-",
        "Change against the fluid phase before",
        "cycle",
    ),
    (
        "wall_change_max",
        "K",
        "Largest change of the wall temperature",
        "cycle",
    ),
    (
        "wall_change_mean",
        "K",
        "Mean change of the wall temperature",
        "cycle",
    ),
    ("wall_mean", "K", "Mean wall temperature", "cycle"),
    ("solid_iterations", "-", "Solid iterations", "linear"),
    ("relaxation", "-", "Relaxation of the update", "cycle"),
    (
        "solid_imbalance",
        "W",
        "Heat imbalance of the solids",
        "heat",
    ),
    (
        "solid_relative",
        "-",
        "Heat imbalance of the solids, relative",
        "heat",
    ),
    ("swing_max", "K", "Largest surface swing amplitude", "cycle"),
    (
        "swing_change",
        "K",
        "Largest change of a harmonic of the swing",
        "cycle",
    ),
    ("march_time", "s", "Time marched", "cycle"),
    ("march_jump", "K", "Jump of the march", "cycle"),
    (
        "*_heat",
        "W",
        "Cycle-mean heat through {} into the fluid",
        "heat",
    ),
];

const CYCLE_FACES: &[Rule] = &[
    ("face", "", "Face of the full mesh", "index"),
    ("interface", "", "Interface", "cycle"),
    ("x", "m", "Face centroid x", "geometry"),
    ("y", "m", "Face centroid y", "geometry"),
    ("z", "m", "Face centroid z", "geometry"),
    ("area", "m²", "Face area", "geometry"),
    (
        "h_fluid",
        "W/(m² K)",
        "Cycle-mean fluid-side heat transfer coefficient",
        "heat",
    ),
    ("conductance", "W/(m² K)", "Conductance in series", "heat"),
    ("t_ref", "K", "Reference temperature", "heat"),
    (
        "heat_flux",
        "W/m²",
        "Cycle-mean heat flux into the solid",
        "heat",
    ),
    ("t_wall", "K", "Solid-side wall temperature", "heat"),
    (
        "t_wall_amplitude",
        "K",
        "Half the range of the surface swing",
        "heat",
    ),
    ("t_wall_min", "K", "Smallest wall temperature", "heat"),
    ("t_wall_max", "K", "Largest wall temperature", "heat"),
    (
        "resolved_t_wall_min",
        "K",
        "Smallest wall temperature, resolved cycle",
        "heat",
    ),
    (
        "resolved_t_wall_max",
        "K",
        "Largest wall temperature, resolved cycle",
        "heat",
    ),
];

/// `structure_<name>.csv`: an elastic structure in the flow (stage MS6).
const STRUCTURE: &[Rule] = &[
    INDEX_STEP,
    TIME,
    (
        "passes",
        "-",
        "Passes through flow and structure in the step",
        "structure",
    ),
    (
        "residual",
        "-",
        "Residual of the coupling over the displacement of the step",
        "residual",
    ),
    (
        "force_*",
        "N",
        "Force of the flow on the structure along {} (on its modelled width in 2D)",
        "structure",
    ),
    ("ux_*", "m", "x-displacement of the point {}", "structure"),
    ("uy_*", "m", "y-displacement of the point {}", "structure"),
    ("uz_*", "m", "z-displacement of the point {}", "structure"),
    ("contact_*", "N", "Force of the contact {}", "structure"),
    (
        "work_flow",
        "J",
        "Work of the flow on the structure",
        "structure",
    ),
    (
        "work_loads",
        "J",
        "Work of the loads of the structural case",
        "structure",
    ),
    (
        "work_contact",
        "J",
        "Work of the contacts on the structure",
        "structure",
    ),
    (
        "kinetic",
        "J",
        "Kinetic energy of the structure",
        "structure",
    ),
    ("strain", "J", "Strain energy of the structure", "structure"),
    (
        "damped",
        "J",
        "Energy taken by the damping of the structure",
        "structure",
    ),
    (
        "numerical",
        "J",
        "Energy taken by the time scheme of the structure",
        "structure",
    ),
];

/// `body_<name>.csv`: a body that moves the mesh (relief valve stage RV2).
const BODY: &[Rule] = &[
    INDEX_STEP,
    TIME,
    ("lift", "m", "Lift of the body", "body"),
    ("velocity", "m/s", "Velocity of the body", "body"),
    ("acceleration", "m/s²", "Acceleration of the body", "body"),
    (
        "flow_force",
        "N",
        "Force of the flow on the body (per metre of depth in 2D)",
        "body",
    ),
    ("spring_force", "N", "Force of the spring law", "body"),
    (
        "mode",
        "",
        "How the body is held (free, seated, at-stop, stuck)",
        "body",
    ),
    ("sealed", "-", "Seal closed (1) or open (0)", "body"),
];

/// The gas in the cylinder of an engine (engine stage EN3).
const ENGINE: &[Rule] = &[
    INDEX_STEP,
    TIME,
    ("volume", "m³", "Volume of the cylinder", "engine"),
    (
        "pressure",
        "Pa",
        "Absolute pressure, mean over the volume",
        "engine",
    ),
    ("mass", "kg", "Mass in the cylinder", "engine"),
    (
        "temperature",
        "K",
        "Temperature, mean over the mass",
        "engine",
    ),
    (
        "kinetic_energy",
        "J",
        "Kinetic energy of the solved velocity",
        "engine",
    ),
    (
        "turbulent_energy",
        "J",
        "Kinetic energy of the turbulence model",
        "engine",
    ),
    (
        "swirl_ratio",
        "-",
        "Swirl ratio (about the cylinder axis)",
        "engine",
    ),
    (
        "tumble_ratio",
        "-",
        "Tumble ratio (about the tumble axis through the centre of mass)",
        "engine",
    ),
    ("cross_tumble_ratio", "-", "Cross tumble ratio", "engine"),
    (
        "*_momentum",
        "kg m²/s",
        "Angular momentum of the gas, {}",
        "engine",
    ),
    (
        "*_inertia",
        "kg m²",
        "Moment of inertia of the gas, {}",
        "engine",
    ),
    (
        "closed",
        "-",
        "The cylinder is cut off by closed valves (1) or not (0)",
        "engine",
    ),
];

const EVENTS: &[Rule] = &[
    ("event", "", "Event in the bundle", "index"),
    INDEX_STEP,
    TIME,
    ("crank_angle", "deg", "Crank angle", "time"),
    ("from", "-", "Epoch before", "event"),
    ("to", "-", "Epoch after", "event"),
    ("cells_from", "-", "Cells before", "event"),
    ("cells_to", "-", "Cells after", "event"),
    ("rows", "-", "New cells that are no identity cells", "event"),
    ("pairs", "-", "Overlaps", "event"),
    ("closure_*", "-", "Closure of the transfer, {}", "event"),
    ("levels", "-", "Time levels handed over", "event"),
    (
        "limited_*",
        "-",
        "Old cells with a limited gradient of {}",
        "event",
    ),
    (
        "faces_kept",
        "-",
        "Interior faces that kept their flux",
        "event",
    ),
    ("faces", "-", "Interior faces", "event"),
    ("volume_*", "m³", "Volume, {}", "event"),
    ("mass_*", "kg", "Mass, {}", "event"),
    ("momentum_*_*", "kg m/s", "Momentum {}, {}", "event"),
    ("kinetic_*", "J", "Kinetic energy, {}", "event"),
    ("p0_*", "Pa", "Pressure of the closed volume, {}", "event"),
    (
        "continuity_*",
        "kg/s",
        "Largest continuity defect, {}",
        "event",
    ),
    (
        "repair_iterations",
        "-",
        "CG iterations of the flux repair",
        "linear",
    ),
    (
        "kept_flux_change",
        "kg/s",
        "Largest change of a kept flux",
        "event",
    ),
    (
        "boundary_flow",
        "kg/s",
        "Sum of |flux| over the boundary faces",
        "event",
    ),
    ("*_before", "-", "Sum of rho phi V of {} before", "event"),
    ("*_after", "-", "Sum of rho phi V of {} after", "event"),
];

const CIRCUIT: &[Rule] = &[
    INDEX_ITERATION,
    (
        "residual",
        "-",
        "Heat residual of the circuit solve",
        "residual",
    ),
    ("heat_w", "W", "Heat of the coupled tubes", "heat"),
    ("newton", "-", "Newton iterations", "linear"),
    (
        "failed",
        "-",
        "1: the water side before was kept",
        "circuit",
    ),
];

const TOPOLOGY: &[Rule] = &[
    ("design", "", "Design update", "index"),
    ("iteration", "-", "Outer iteration", "time"),
    ("objective", "W", "Objective", "monitor"),
    ("fluid_fraction", "-", "Fluid fraction", "monitor"),
    ("change", "-", "Design change", "monitor"),
    ("grey", "-", "Grey fraction", "monitor"),
    ("stage", "-", "Stage", "monitor"),
];

/// `radiation_walls.csv` (BFB-3): the radiation of every boundary face the
/// radiating gas sees, from the running mean of the last call.
const RADIATION_WALLS: &[Rule] = &[
    ("boundary", "", "Boundary (wall group) name", "index"),
    ("x", "m", "Face centroid x", "geometry"),
    ("y", "m", "Face centroid y", "geometry"),
    ("z", "m", "Face centroid z", "geometry"),
    ("area", "m²", "Face area", "geometry"),
    (
        "temperature",
        "K",
        "Surface temperature at the last call (of the surroundings for an opening)",
        "radiation",
    ),
    (
        "emissivity",
        "-",
        "Emissivity (1 for an opening)",
        "radiation",
    ),
    (
        "absorbed",
        "W/m²",
        "Absorbed radiation, running mean (for an opening: what passes out through it)",
        "radiation",
    ),
    (
        "emitted",
        "W/m²",
        "Emitted radiation at the temperature of the last call",
        "radiation",
    ),
    (
        "net",
        "W/m²",
        "Net radiation into the surface, absorbed minus emitted (out of the gas)",
        "radiation",
    ),
];

/// `monitors.csv` (D425 part 3): the index columns; the monitor columns
/// are described by [`crate::monitors::Monitors::columns`].
const MONITORS: &[Rule] = &[INDEX_ITERATION, INDEX_STEP, TIME];

/// The nuclei of cavitation (step 36, CV7).
const NUCLEI: &[Rule] = &[
    INDEX_STEP,
    TIME,
    ("parcels", "-", "Parcels", "phase"),
    ("nuclei", "-", "Nuclei in the domain", "phase"),
    ("visible", "-", "Nuclei larger than the event size", "phase"),
    ("diameter_max", "m", "Largest nucleus", "phase"),
    ("volume", "m³", "Volume of the nuclei", "phase"),
    ("events", "-", "Nuclei that cavitated so far", "phase"),
    ("released", "-", "Nuclei released so far", "phase"),
    ("escaped", "-", "Nuclei that left so far", "phase"),
    (
        "cavities",
        "-",
        "Nuclei that became cavities so far",
        "phase",
    ),
    ("lost", "-", "Nuclei lost so far", "phase"),
    ("handed", "-", "Bubbles given to the vapour so far", "phase"),
    ("returned", "-", "Bubbles taken back so far", "phase"),
    (
        "handed_volume",
        "m³",
        "Volume given to the vapour so far",
        "phase",
    ),
    ("returned_volume", "m³", "Volume taken back so far", "phase"),
    (
        "bubble_steps",
        "-",
        "Steps of the bubble equation so far",
        "linear",
    ),
];

/// The rules of a table kind, in the order they are tried.
fn rules(kind: &str) -> Vec<&'static [Rule]> {
    match kind {
        "residuals" | "history" => vec![RESIDUALS],
        "balance" => vec![BALANCE],
        "timing" => vec![TIMING],
        "boundaries" => vec![BOUNDARIES],
        "wall" => vec![WALL],
        "line" => vec![LINE],
        "probes" => vec![PROBES],
        "forces" => vec![FORCES],
        "heat" => vec![HEAT],
        "moisture" => vec![MOISTURE],
        "casting" => vec![CASTING],
        "melting" => vec![MELTING],
        "segregation" => vec![SEGREGATION],
        "spray" => vec![SPRAY],
        "spray-histogram" => vec![SPRAY_HISTOGRAM],
        "datums" => vec![DATUMS],
        "chemistry" => vec![CHEMISTRY],
        "nuclei" => vec![NUCLEI],
        "vof" | "two_fluid" | "cavitation" | "les_interface" => vec![VOF],
        "mould" => vec![MOULD],
        "nozzle" => vec![NOZZLE],
        "erosion" => vec![EROSION],
        "erosion_wall" => vec![EROSION_WALL],
        "fog" => vec![FOG],
        "statistics" => vec![STATISTICS],
        // the phase means of every series of the run's tables
        "statistics_phase" => vec![STATISTICS_PHASE, FORCES, PROBES, DATUMS, HEAT, RESIDUALS],
        "statistics_profile" => vec![STATISTICS_PROFILE],
        "statistics_spectra" => vec![STATISTICS_SPECTRA],
        "statistics_correlation" => vec![STATISTICS_CORRELATION],
        "cycle_coupling" => vec![CYCLE_COUPLING],
        "cycle_faces" => vec![CYCLE_FACES],
        "events" => vec![EVENTS],
        "engine" => vec![ENGINE],
        "body" => vec![BODY],
        "structure" => vec![STRUCTURE],
        "circuit" => vec![CIRCUIT],
        "topology" => vec![TOPOLOGY],
        "monitors" => vec![MONITORS],
        "radiation_walls" => vec![RADIATION_WALLS],
        _ => Vec::new(),
    }
}

/// Every table kind with rules.
pub const KINDS: &[&str] = &[
    "residuals",
    "history",
    "balance",
    "boundaries",
    "wall",
    "line",
    "probes",
    "forces",
    "heat",
    "moisture",
    "melting",
    "spray",
    "spray-histogram",
    "datums",
    "chemistry",
    "vof",
    "mould",
    "les_interface",
    "two_fluid",
    "cavitation",
    "nuclei",
    "erosion",
    "erosion_wall",
    "nozzle",
    "fog",
    "statistics",
    "statistics_phase",
    "statistics_profile",
    "statistics_spectra",
    "statistics_correlation",
    "cycle_coupling",
    "cycle_faces",
    "events",
    "engine",
    "body",
    "structure",
    "circuit",
    "topology",
    "monitors",
    "radiation_walls",
];

/// Matches `name` against the glob `pat` (`*`: any text, shortest first);
/// returns the texts the stars matched.
fn glob<'a>(pat: &str, name: &'a str) -> Option<Vec<&'a str>> {
    fn go<'a>(p: &str, s: &'a str, at: usize, caps: &mut Vec<&'a str>) -> bool {
        match p.find('*') {
            None => &s[at..] == p,
            Some(i) => {
                let (lit, rest) = (&p[..i], &p[i + 1..]);
                if !s[at..].starts_with(lit) {
                    return false;
                }
                let from = at + lit.len();
                // a star matches at least one character
                for end in (from + 1)..=s.len() {
                    if !s.is_char_boundary(end) {
                        continue;
                    }
                    caps.push(&s[from..end]);
                    if go(rest, s, end, caps) {
                        return true;
                    }
                    caps.pop();
                }
                false
            }
        }
    }
    let mut caps = Vec::new();
    go(pat, name, 0, &mut caps).then_some(caps)
}

/// The column `name` of a table `kind` at `position` (0: the first).
fn column(kind: &str, name: &str, position: usize) -> Column {
    let found = rules(kind)
        .into_iter()
        .flatten()
        .find_map(|r| glob(r.0, name).map(|c| (r, c)));
    let Some(((_, unit, label, group), caps)) = found else {
        return Column {
            name: name.into(),
            unit: None,
            label: name.into(),
            group: "unknown".into(),
            role: (position == 0).then_some("index"),
            log: false,
        };
    };
    let mut text = String::new();
    let mut parts = label.split("{}");
    text.push_str(parts.next().unwrap_or(""));
    for (p, c) in parts.zip(caps.iter().chain(std::iter::repeat(&""))) {
        text.push_str(c);
        text.push_str(p);
    }
    let role = if position == 0 {
        Some("index")
    } else if *group == "time" && name == "time" {
        Some("time")
    } else {
        None
    };
    Column {
        name: name.into(),
        unit: (!unit.is_empty()).then(|| (*unit).to_string()),
        label: text,
        group: if position == 0 { "index" } else { group }.to_string(),
        role,
        log: *group == "residual",
    }
}

/// The columns of a table `kind` with the CSV header row `header`.
pub fn describe(kind: &str, header: &str) -> Vec<Column> {
    header
        .split(',')
        .enumerate()
        .map(|(i, n)| column(kind, n, i))
        .collect()
}

/// A TOML basic string.
pub fn toml_str(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for ch in s.chars() {
        match ch {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 || c as u32 == 0x7f => {
                let _ = write!(o, "\\u{:04X}", c as u32);
            }
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

/// A TOML key: bare when it can be, else quoted.
pub fn toml_key(s: &str) -> String {
    if !s.is_empty()
        && s.chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
    {
        s.into()
    } else {
        toml_str(s)
    }
}

/// A TOML float (`inf`, `nan` spelled as TOML wants them).
pub fn toml_float(x: f64) -> String {
    if x.is_nan() {
        "nan".into()
    } else if x.is_infinite() {
        if x > 0.0 { "inf".into() } else { "-inf".into() }
    } else {
        format!("{x:e}")
    }
}

/// The header of a table: the TOML block of comment lines and the CSV
/// header row.
#[derive(Debug, Clone)]
pub struct Header<'a> {
    kind: &'a str,
    case: &'a str,
    solve: Solve,
    at: Option<(usize, Option<f64>)>,
    values: Vec<(String, String)>,
    columns: Vec<Column>,
    header: String,
}

impl<'a> Header<'a> {
    /// The header of a table `kind` of the case `case` with the CSV header
    /// row `header`.
    pub fn new(kind: &'a str, case: &'a str, header: &str) -> Self {
        Self {
            kind,
            case,
            solve: Solve::Unknown,
            at: None,
            values: Vec::new(),
            columns: describe(kind, header),
            header: header.into(),
        }
    }

    /// How the run advances.
    pub fn solve(mut self, s: Solve) -> Self {
        self.solve = s;
        self
    }

    /// The iteration or step (and time) of the state a table of the final
    /// state holds.
    pub fn at(mut self, at: Option<(usize, Option<f64>)>) -> Self {
        self.at = at;
        self
    }

    /// A top-level value of the block (`value` is TOML text already).
    pub fn value(mut self, key: &str, value: String) -> Self {
        self.values.push((key.into(), value));
        self
    }

    /// Replaces the description of column `name` (for columns whose unit
    /// and label the writer knows best, such as user monitors).
    pub fn column(mut self, c: Column) -> Self {
        if let Some(o) = self.columns.iter_mut().find(|o| o.name == c.name) {
            *o = c;
        }
        self
    }

    /// The columns.
    pub fn columns(&self) -> &[Column] {
        &self.columns
    }

    /// The comment lines only (each ending in a newline).
    pub fn block(&self) -> String {
        let mut toml = String::new();
        let _ = writeln!(
            toml,
            "format = {}",
            toml_str(&format!("foehncraft-{}", self.kind))
        );
        let _ = writeln!(toml, "version = {LAYOUT_VERSION}");
        let _ = writeln!(toml, "foehncraft = {}", toml_str(foehncraft_core::VERSION));
        let _ = writeln!(toml, "case = {}", toml_str(self.case));
        let solve = match (self.solve, self.at) {
            (Solve::Steady, _) | (Solve::Unknown, Some((_, None))) => Some("steady"),
            (Solve::Transient, _) | (Solve::Unknown, Some((_, Some(_)))) => Some("transient"),
            (Solve::Unknown, None) => None,
        };
        if let Some(s) = solve {
            let _ = writeln!(toml, "solve = {}", toml_str(s));
        }
        if let Some(c) = self.columns.first() {
            let _ = writeln!(toml, "index = {}", toml_str(&c.name));
        }
        match self.at {
            Some((n, Some(t))) => {
                let _ = writeln!(toml, "step = {n}");
                let _ = writeln!(toml, "time = {}", toml_float(t));
            }
            Some((n, None)) => {
                let _ = writeln!(toml, "iteration = {n}");
            }
            None => {}
        }
        for (k, v) in &self.values {
            let _ = writeln!(toml, "{} = {v}", toml_key(k));
        }
        toml.push('\n');
        toml.push_str("[columns]\n");
        let keys: Vec<String> = self.columns.iter().map(|c| toml_key(&c.name)).collect();
        let width = keys
            .iter()
            .map(|k| k.chars().count())
            .max()
            .unwrap_or(0)
            .min(28);
        for (c, k) in self.columns.iter().zip(&keys) {
            let mut fields = Vec::new();
            if let Some(r) = c.role {
                fields.push(format!("role = {}", toml_str(r)));
            }
            if let Some(u) = &c.unit {
                fields.push(format!("unit = {}", toml_str(u)));
            }
            fields.push(format!("label = {}", toml_str(&c.label)));
            fields.push(format!("group = {}", toml_str(&c.group)));
            if c.log {
                fields.push("scale = \"log\"".into());
            }
            let pad = width.saturating_sub(k.chars().count());
            let _ = writeln!(toml, "{k}{} = {{ {} }}", " ".repeat(pad), fields.join(", "));
        }
        let mut out = String::new();
        for l in toml.lines() {
            if l.is_empty() {
                out.push_str("#\n");
            } else {
                out.push_str("# ");
                out.push_str(l);
                out.push('\n');
            }
        }
        out
    }

    /// The comment lines and the CSV header row (ending in a newline).
    pub fn text(&self) -> String {
        let mut s = self.block();
        s.push_str(&self.header);
        s.push('\n');
        s
    }
}

/// The TOML block of a table's text: the leading comment lines with the
/// `# ` (or `#`) taken off, and the CSV header row after it.
pub fn split(text: &str) -> (String, Option<&str>) {
    let mut toml = String::new();
    for l in text.lines() {
        if let Some(r) = l.strip_prefix('#') {
            toml.push_str(r.strip_prefix(' ').unwrap_or(r));
            toml.push('\n');
        } else {
            return (toml, Some(l));
        }
    }
    (toml, None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_rule_gives_a_known_unit_and_a_known_group() {
        for k in KINDS {
            for r in rules(k).into_iter().flatten() {
                assert!(r.1.is_empty() || UNITS.contains(&r.1), "{k}: {r:?}");
                assert!(!r.2.is_empty() && !r.3.is_empty(), "{k}: {r:?}");
            }
        }
    }

    #[test]
    fn globs_take_the_shortest_first_star() {
        assert_eq!(glob("*_u", "p1_u"), Some(vec!["p1"]));
        assert_eq!(glob("*_u", "p1_u_rel"), None);
        assert_eq!(
            glob("*.*_area", "inlet.co2_area"),
            Some(vec!["inlet", "co2"])
        );
        assert_eq!(
            glob("momentum_*_*", "momentum_x_before"),
            Some(vec!["x", "before"])
        );
        assert_eq!(glob("cg", "cg"), Some(vec![]));
        assert_eq!(glob("*", ""), None);
    }

    #[test]
    fn the_block_is_toml_and_matches_the_header_row() {
        let h = Header::new(
            "residuals",
            "my \"case\"",
            "iteration,momentum_x,bicgstab_x,scalar_dye,cg",
        )
        .solve(Solve::Steady);
        let text = h.text();
        let (toml, row) = split(&text);
        assert_eq!(row, Some("iteration,momentum_x,bicgstab_x,scalar_dye,cg"));
        let v: toml::Table = toml::from_str(&toml).expect("toml");
        assert_eq!(v["format"].as_str(), Some("foehncraft-residuals"));
        assert_eq!(v["version"].as_integer(), Some(2));
        assert_eq!(v["case"].as_str(), Some("my \"case\""));
        assert_eq!(v["solve"].as_str(), Some("steady"));
        let cols = v["columns"].as_table().expect("columns");
        let names: Vec<&str> = cols.keys().map(String::as_str).collect();
        // (toml::Table keeps the order with preserve_order; compare as sets
        // here, the contract test checks the order of the text)
        assert_eq!(names.len(), 5);
        assert_eq!(cols["momentum_x"]["scale"].as_str(), Some("log"));
        assert_eq!(
            cols["scalar_dye"]["label"].as_str(),
            Some("Residual of scalar dye (scaled)")
        );
        assert_eq!(cols["iteration"]["role"].as_str(), Some("index"));
        assert!(cols["iteration"].get("unit").is_none());
    }

    #[test]
    fn final_state_tables_carry_their_step_and_quoted_keys() {
        let h = Header::new("datums", "c", "step,time,in.mass_flow").at(Some((7, Some(0.5))));
        let (toml, _) = split(&h.text());
        let v: toml::Table = toml::from_str(&toml).expect("toml");
        assert_eq!(v["step"].as_integer(), Some(7));
        assert_eq!(v["time"].as_float(), Some(0.5));
        assert_eq!(v["solve"].as_str(), Some("transient"));
        assert_eq!(v["columns"]["in.mass_flow"]["unit"].as_str(), Some("kg/s"));
        assert_eq!(v["columns"]["time"]["role"].as_str(), Some("time"));
    }
}
