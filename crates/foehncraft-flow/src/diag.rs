//! Machine-readable diagnostics (D78): one registry of stable codes for
//! the validation of the case file (D39), the boundary-condition check
//! (D30), the run (stops, limits, re-reads, checks) and, with the health
//! checks, divergence (D63) and the conservation ledger (D88).
//!
//! A [`Diagnostic`] has a code from [`CODES`], a severity, the key path or
//! the boundary it concerns, the message (the same text the log shows) and,
//! where one exists, a fix as `key=value` changes that `--set` (D62) can
//! apply. A code is never reused for another meaning; a retired code stays
//! in the registry, marked as such. `docs/interfaces.md` lists the codes
//! (a test keeps the two in step).
//!
//! Errors of the case reader and the validation carry their diagnostic
//! inside the `anyhow::Error` ([`err`]), so a front end finds it with
//! [`of_error`] and the human message stays as it was.

use serde::Serialize;
use std::fmt;

/// Severity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, schemars::JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    /// Information.
    Note,
    /// The run goes on; the result may not be what was meant.
    Warning,
    /// The case cannot be run, or the run failed.
    Error,
}

impl Severity {
    /// Lower-case name.
    pub fn name(self) -> &'static str {
        match self {
            Self::Note => "note",
            Self::Warning => "warning",
            Self::Error => "error",
        }
    }
}

/// One entry of the registry.
#[derive(Debug, Clone, Copy, Serialize, schemars::JsonSchema)]
pub struct CodeInfo {
    /// The code.
    pub code: &'static str,
    /// Usual severity.
    pub severity: Severity,
    /// What it means.
    pub title: &'static str,
}

macro_rules! codes {
    ($($name:ident = $code:literal, $sev:ident, $title:literal;)*) => {
        $(
            #[doc = $title]
            pub const $name: &str = $code;
        )*
        /// Every code, in order.
        pub const CODES: &[CodeInfo] = &[
            $(CodeInfo { code: $code, severity: Severity::$sev, title: $title },)*
        ];
    };
}

codes! {
    // the case file (D39)
    CASE_SYNTAX = "CASE001", Error, "The case file is not valid TOML.";
    CASE_UNKNOWN_KEY = "CASE002", Error, "A key that the case file does not have (with the nearest key as a hint).";
    CASE_BAD_VALUE = "CASE003", Error, "A value of the wrong type or an unknown choice.";
    SCHED_ENTRY = "SCHED001", Error, "An entry of `[[schedule]]` that is not valid: its trigger, its order, a key that cannot change during a run, or a value that does not validate (D128).";
    CASE_RANGE = "CASE004", Error, "A value outside its range.";
    CASE_INCONSISTENT = "CASE005", Error, "Settings that do not fit together.";
    CASE_FILE = "CASE006", Error, "A file that cannot be read: the case, the mesh or the restart file.";
    CASE_OUTSIDE_ROOT = "CASE007", Error, "A path outside the read roots or the write roots (D82).";
    CASE_SET = "CASE008", Error, "A `--set key=value` that cannot be applied.";
    CASE_MISSING_KEY = "CASE009", Error, "A key that the case needs is missing.";
    CASE_REFUSED = "CASE010", Error, "A case file that its reader refuses for a reason without a more specific code yet (the message says which); D202.";
    // the boundary conditions (D30)
    BC_NO_CONDITION = "BC001", Error, "A mesh boundary without a boundary condition.";
    BC_NO_BOUNDARY = "BC002", Error, "A boundary condition for a boundary the mesh does not have.";
    BC_NOT_AVAILABLE = "BC003", Error, "A condition that a later stage brings.";
    BC_INLET_INPUT = "BC004", Error, "A velocity inlet with none or more than one of `velocity`, `normal_velocity` and `profile`.";
    BC_PROFILE_ANALYTIC = "BC005", Error, "`profile = \"analytic\"` without an `[analytic]` table.";
    BC_PROFILE_PARABOLIC = "BC006", Error, "`profile = \"parabolic\"` without `max_velocity` or `profile_axes`.";
    BC_PROFILE_UNUSED = "BC007", Warning, "`max_velocity` or `profile_axes` without a parabolic profile.";
    BC_NEGATIVE_MASS_FLOW = "BC008", Warning, "A mass-flow inlet with a negative mass flow.";
    BC_TURBULENCE_UNUSED = "BC009", Warning, "Turbulence values in a laminar case.";
    BC_WALL_NORMAL_VELOCITY = "BC010", Warning, "A wall velocity with a component normal to the wall.";
    BC_EXACT_OUTFLOW = "BC011", Note, "The exact solution leaves the domain through a velocity inlet.";
    BC_INLET_OUTFLOW = "BC012", Warning, "A velocity inlet whose velocity points out of the domain.";
    BC_SYMMETRY_NOT_PLANAR = "BC013", Warning, "A symmetry boundary that is not planar.";
    BC_UNBALANCED = "BC014", Error, "A net mass flow through the prescribed boundaries and no pressure boundary to balance it.";
    BC_REFERENCE_CELL = "BC015", Note, "No pressure boundary: the pressure level is fixed in the reference cell.";
    BC_OVER_SPECIFIED = "BC016", Error, "A flow path whose flow rate is over-specified.";
    BC_FLUID_AT_REST = "BC017", Warning, "Nothing drives a flow: the result is the fluid at rest.";
    BC_PRESSURE_DRIVEN = "BC018", Note, "No prescribed inflow: the flow rate follows from the pressure boundaries.";
    BC_TABLE = "BC019", Error, "A table inlet profile that is missing, unreadable or not a valid table.";
    BC_TABLE_RANGE = "BC020", Warning, "Faces of a table inlet outside the range of the table (they take the end values).";
    BC_CONVECTIVE_STEADY = "BC021", Error, "A convective outlet in a steady case.";
    BC_CONVECTIVE_VELOCITY = "BC022", Error, "A convective outlet without `convection_velocity` and no prescribed inflow to take it from.";
    BC_WEDGE = "BC023", Error, "Wedge boundaries that do not form one wedge about an axis.";
    BC_WEDGE_ANGLE = "BC024", Warning, "A wedge wider than 10° (the axisymmetric error grows with the angle).";
    BC_POTENTIAL_CONVECTIVE = "BC025", Error, "A potential-flow start with a convective outlet and no pressure boundary.";
    BC_WALL_MASS_CLOSED = "BC026", Error, "Walls that add or remove mass in a closed volume (no pressure boundary, no uniform thermodynamic pressure).";
    BC_ROUGHNESS = "BC027", Warning, "A wall roughness k_s larger than the first-cell distance on more than 10 % of the wall's area.";
    BC_TURBULENCE_UNUSED_VALUE = "BC028", Warning, "A turbulence value that the run does not use (on a boundary other than an inlet or a pressure outlet, whose backflow takes the values; `zeta` with a model other than k-ε-ζ-f, ζ-f₀ or the elliptic-blending k-ε); `omega` with an ε model and `epsilon` with SST are converted (ε = C_μ k ω); BC009 stays for laminar cases.";
    TURB_INLET_CONFLICT = "BC029", Error, "Two incompatible turbulence specifications on one inlet (for example `turbulence_length_scale` and `viscosity_ratio`, `k` with intensity, or `omega` with `epsilon`).";
    BC_PERIODIC = "BC030", Error, "A periodic boundary without a periodic partner that names it back, a pair whose faces do not match, or a driving given twice.";
    BC_PERIODIC_UNDRIVEN = "BC031", Warning, "A periodic pair with no driving (`mass_flow`, `pressure_gradient`) and no body force, in a case without an inlet or an outlet: the flow decays to rest.";
    // passive scalars (D51, D116)
    SCALAR_BOUNDARY = "SCAL001", Error, "A `[boundary.<name>.scalar.<scalar>]` table for an unknown scalar or boundary, without exactly one of `value` and `flux`, or with a condition its boundary does not take (a flux at an inlet, a flux at an outlet or a value at one other than a static-pressure outlet, `periodic` away from a periodic pair, the heat-flux mode with fixed values).";
    // turbulence models (stage 6, D137)
    TURB_Y_PLUS = "TURB001", Warning, "First-cell y⁺ outside the claimed range of the wall treatment on more than 10 % of a wall's area: above 2 with `low-re`, above 300 (above the log layer) with `automatic`, below 30 with `scalable`, outside 30 to 300 with `standard` and `compound` of the k-ε family (per boundary with the area-weighted min, mean and max).";
    TURB_FLOOR = "TURB002", Warning, "A positivity floor of k, ω or ε acted on more than 0.1 % of the cells in an iteration of the final tenth of the solves (equation and cell count); the run record counts all iterations (`turbulence_floors`).";
    TURB_INLET_RANGE = "TURB003", Warning, "Inlet turbulence outside the usual range: I > 0.5, or a viscosity ratio below 10⁻² or above 10⁵.";
    TURB_KATO_ROTATING = "TURB004", Note, "Kato–Launder production in a rotating zone: Ω is the absolute-frame vorticity.";
    TURB_NO_WALL = "TURB005", Note, "No wall boundary: the wall distance is infinite (F₁ = 0, F₂ = 0; the ζ-f and EB near-wall terms vanish).";
    TURB_UNBOUNDED_SCHEME = "TURB006", Error, "A convection scheme or time scheme that is not bounded for a turbulence variable (central in a steady run, Crank–Nicolson).";
    TURB_CONSTANTS = "TURB007", Warning, "Model constants changed in `[turbulence.constants]`.";
    TURB_CAP = "TURB008", Warning, "The ν_t cap `max_viscosity_ratio` still acts at the end of the run (cell count).";
    TURB_INLET_DEFAULT = "TURB009", Note, "Inlet turbulence defaulted to I = 0.05, r = 10 (boundary named).";
    TURB_CURVATURE_KATO = "TURB010", Note, "The curvature correction of SST together with Kato–Launder production: both act on stagnation and swirl regions (the paper uses the standard production).";
    // expressions (D53)
    EXPR_SYNTAX = "EXPR001", Error, "An expression that cannot be parsed.";
    EXPR_NAME = "EXPR002", Error, "An unknown or reserved name in an expression, a constant or a table (with the nearest name as a hint).";
    EXPR_VARIABLE = "EXPR003", Error, "An expression that uses a variable its key does not take (`t` in a steady case or in a property, x, y, z in a value for a whole boundary).";
    EXPR_TABLE = "EXPR004", Error, "A `[tables]` entry that is missing, unreadable or not a valid table.";
    EXPR_VALUE = "EXPR005", Error, "An expression or constant whose value is not finite where it is evaluated.";
    // materials and regions (D94-D102, D112)
    MAT_UNKNOWN = "MAT001", Error, "A material that neither the case nor the database defines (with the nearest name as a hint).";
    MAT_FORM = "MAT002", Error, "A property form that this version does not evaluate, or a property that the flow cannot take yet (a density that varies).";
    MAT_RANGE = "MAT003", Warning, "A property evaluated outside the validity range of its data (clamped to the range).";
    MAT_BASE = "MAT004", Error, "Materials whose `base` refer to each other in a cycle.";
    MAT_VALUE = "MAT005", Error, "A property value that is not positive and finite.";
    MAT_SOLID = "MAT006", Error, "A solid material without density, specific heat or thermal conductivity.";
    MAT_THERMAL = "MAT007", Error, "A fluid without specific heat or thermal conductivity in a run with the energy equation.";
    MAT_AXES = "MAT008", Error, "An orthotropic thermal conductivity without both axes, or with parallel axes.";
    MAT_FILE = "MAT009", Error, "A user material database file (`[materials] include`, `FOEHN_MATERIALS`) or a property data file (NASA-7 record, table file) that cannot be read or has the wrong format.";
    MAT_STEAM = "MAT010", Error, "A water or steam state (`materials.steam`, `foehn steam`) outside IAPWS-IF97, or asked with a set of inputs other than (p, T), (p, h), (p, s), (p, x), (T, x), p or T alone.";
    // sprays (L12, D240 to D246)
    SPRAY_CONFIG = "SPR001", Error, "A `[spray]` value that is out of range, an injector outside the mesh, a spray file (`[spray] include`) that cannot be read or defines `injector` or `liquid` twice, or a `[spray.boundary.<name>]` for a boundary the mesh does not have.";
    SPRAY_STEADY = "SPR002", Error, "The steady spray mode (D260): `[spray.steady]` in a case with `[time]`, or an injector with `start` or `end` in a steady case (its mass flow must not change in time).";
    SPRAY_UNSUPPORTED = "SPR003", Error, "A `[spray]` in a case with MRF zones, sliding interfaces or a periodic boundary, or two-way coupling with a setting it does not work with yet (solid regions, the frozen-flow march, an algorithm other than PISO), or the steady spray mode with solid regions or, two-way, with the coupled algorithm (not in this version).";
    SPRAY_LOST = "SPR004", Warning, "Parcels lost: the walk through the mesh failed or a parcel needed more than `[spray] max_substeps` sub-steps in a time step (counted in `spray.csv`).";
    SPRAY_BOOK = "SPR005", Error, "The mass book of the sprays does not close: released liquid differs from the liquid in the flow, stuck, left and lost by more than round-off.";
    SPRAY_COUPLING = "SPR006", Warning, "Two-way spray coupling (SP2, D252): the parcel passes of a time step ended at `[spray.coupling] max_passes` with the coupling lag above `tolerance` (fix: more passes or a smaller time step; `spray.csv` counts such steps).";
    SPRAY_UNFINISHED = "SPR007", Warning, "Steady spray mode (D260): streams still in the flow after `[spray.steady] max_time` (caught in a recirculation, or a domain the droplets need longer to cross); their mass flow is counted as unfinished in `spray.csv` and `result.json` (fix: a larger `max_time`).";
    SPRAY_SOURCES = "SPR008", Warning, "Steady spray mode (D260 (4)): the source residual of the final stream pass is above `[spray.steady] tolerance`, so the run is not reported as converged (fix: more outer iterations, or a smaller `[spray.steady] relaxation` if the residual swings).";
    SPRAY_LIMITER = "SPR009", Warning, "The saturation limiter of D253 held vapour back: the evaporation of a spray cell was above what brings the gas the cell holds and the gas that flows in to adiabatic saturation (transient: in a step; steady: in the final stream pass). Counted in `spray.csv` (`limiter_cells`, `limiter_kg_s`) and `result.json` (fix: more passes or a smaller time step; steady, more outer iterations or a smaller `[spray.steady] relaxation`).";
    SPRAY_DEVICE = "SPR010", Warning, "An injector names a device hole (D342) and gives its own `position` and `direction` as well, and they lie more than 5 % of the exit radius plus 10 µm from the hole exit (plus `offset`) or more than 0.5° from the hole axis. The injector's own values are used; check the device's `mount`, `axis`, `reference` and holes, or leave `position` and `direction` out.";
    // two fluids by the volume-of-fluid method (L3, stage MP1)
    VOF_CONFIG = "VOF001", Error, "A `[vof]` value that does not fit: not exactly two `[[vof.phase]]` tables, a density or viscosity that is not > 0, a negative surface tension, `thinc_beta` outside (0, 20], `max_courant` outside (0, 1], more than 10 smoothing passes, a negative `interface_damping`, `full_stress` without a phase that has a `rheology`, an α outside [0, 1] (`initial`, a region, an inflow), a region without the keys of its shape, an inflow for a boundary the case does not have or an expression that gives a value outside [0, 1], a `[[vof.gauge]]` with a name that is no word or appears twice, on a mesh that moves, or without gravity along x, y or z, a `contact_angle` outside [0, 180] degrees, for a boundary that is not a wall of the case or without surface tension, a `scalar_diffusivity` that is negative or for a name that is not in `[scalars]`, a phase without `specific_heat` and `conductivity` > 0 in a case with `[energy]`, or a `[vof.phase_change]` without `[energy]`, with a `liquid` that is no phase, a `pressure` outside the saturation line of IAPWS-IF97, a saturation temperature or latent heat that is not > 0, or a `relaxation` that is not > 0.";
    TWO_FLUID_CONFIG = "TWF001", Error, "A `[two_fluid]` value that does not fit: a dispersed phase (`[two_fluid.gas]` or a `[[two_fluid.phase]]`) with a density, viscosity or bubble diameter that is not > 0, a density not below that of the liquid of `[fluid]`, both `[two_fluid.gas]` and `[[two_fluid.phase]]`, more than 8 phases, a phase name that is empty, repeated or not letters, digits and `_`, a negative surface tension, an α outside [0, 1) (`initial`, an inflow) or fractions of all phases that add up to 1 or more (an `initial` expression may reach 1, a pure layer), `pressure_force = \"face\"` with the first-order transport, an inflow for a boundary the case does not have, `lift = \"constant\"` without `lift_coefficient`, `max_courant` outside (0, 1], a negative `turbulent_dispersion`, `bubble_viscosity` or `virtual_mass`, or a `[two_fluid.blending]` with a `liquid_diameter` that is not > 0 or fractions that do not keep 0 ≤ `continuous_start` < `continuous_full` ≤ 1, or a `[two_fluid.turbulence]` (MP5b) without a turbulence model or with a negative `added_mass`, or a `[two_fluid.energy]` (MP5c) with a c_p, conductivity, temperature, `turbulent_prandtl` or `inside_nusselt` that is not > 0, `liquid_density = \"ideal-gas\"`, an inflow temperature for a boundary the case does not have, a `heat_flux` on a boundary that is not a wall, a dispersed phase without its `[two_fluid.energy.phase.<name>]` or such a table for no phase, `density = \"ideal-gas\"` without `molar_mass`, or a `phase_change` that names no phase or a phase whose density is not `\"if97\"`.";
    TWO_FLUID_UNSUPPORTED = "TWF002", Error, "A `[two_fluid]` case with a setting this version (MP5) does not have: `[two_fluid.boiling]` with more than one dispersed phase, a steady case, a time scheme other than bdf1, an adaptive time step, `[vof]`, `[energy]` (heat comes with `[two_fluid.energy]` or `[two_fluid.boiling]`), `[two_fluid.energy]` together with `[two_fluid.boiling]`, passive scalars or species, a `[buoyancy]` model, regions or several fluids, sprays, immersed bodies, the coupled algorithm, sliding interfaces, a turning domain (`flow.frame_rotation`), a moving mesh, a driven periodic pair (`mass_flow`, `pressure_gradient`), a turned periodic pair with `pressure_force = \"face\"`, convective outlets, a `[flow] body_force`, ranks, or an own turbulence per dispersed phase (`[two_fluid.turbulence] dispersed = \"own\"`, MP5b) with a model other than k-epsilon, realizable-k-epsilon or k-omega-sst.";
    TWO_FLUID_RESTART = "TWF003", Error, "A restart file that does not fit a `[two_fluid]` case (MP5a): it holds no state of the two-fluid model (a run without `[two_fluid]` wrote it), it was written with other dispersed phases (names or order), or one of its two-fluid arrays is missing or has another length than the mesh.";
    CAVITATION_CONFIG = "CAV001", Error, "A `[two_fluid.cavitation]` value that does not fit (step 36, CV1): a `phase` that is no dispersed phase of the case, a vapour phase whose `[two_fluid.energy.phase.<name>]` density is not `\"if97\"` or `\"saturated\"` (`\"saturated\"` for a liquid of the library, CV2b), a `vapour_pressure` that is not > 0 or names a liquid that is neither `\"water\"` nor in the liquid library, a `nuclei_density`, `nucleus_diameter` or `maximum_diameter` that is not > 0, a `maximum_diameter` below the `nucleus_diameter`, a `condensation_floor` outside [0, 1), a `vapour_max` outside (0, 1) (CV2), or in `[two_fluid.cavitation.erosion]` (CV6) a `driving_pressure` that is not > 0, a `from` below 0, or a `walls` name that is no wall of the case.";
    CAVITATION_UNSUPPORTED = "CAV002", Error, "A `[two_fluid.cavitation]` case with a setting this version (CV1) does not have: no `[two_fluid.energy]` (cavitation needs the temperatures and densities of the phases, D473), a `[two_fluid.energy] phase_change` as well (the vapour of cavitation makes its own phase change), or `[two_fluid.boiling]`.";
    CAVITATION_RANGE = "CAV003", Error, "The vapour pressure of `[two_fluid.cavitation]` out of the range of its fit (CV1): a temperature of the liquid at the start or an inflow outside 273.15 K to 647.096 K, where IAPWS-IF97 gives the vapour pressure of water (for a liquid of the library: outside its triple point to its critical temperature, CV2b), or a constant `vapour_pressure` above the critical pressure of water (22.064 MPa).";
    // the nuclei of cavitation as bubble parcels (step 36, CV7)
    NUCLEI_CONFIG = "NUC001", Error, "A `[nuclei]` value that does not fit (step 36, CV7): a `concentration`, `nuclei_per_parcel`, `reference_pressure`, `surface_tension`, `vapour_pressure`, `sound_speed`, `event_diameter`, `cavity_diameter`, `tolerance` or one of the `diameters` that is not > 0, `shares` that are not one number >= 0 per diameter, a `polytropic_exponent` below 1, a `from_vapour` that is not below `to_vapour`, no `vapour_pressure` without `[two_fluid.cavitation]`, a `cavity_diameter` with `[nuclei.hybrid]`, or `[nuclei.hybrid]` without `[two_fluid.cavitation]`.";
    NUCLEI_UNSUPPORTED = "NUC002", Error, "`[nuclei]` with a setting this version (CV7) does not have: a steady case, `[[mrf]]` or `[[sliding]]`, a moving mesh, periodic boundaries, `[vof]`, solid regions or `[energy]`.";
    NUCLEI_BOOK = "NUC003", Error, "The book of the nuclei does not close: released and returned nuclei differ from those in the domain, left, handed to the vapour phase and lost by more than round-off.";
    NUCLEI_FULL = "NUC004", Warning, "The domain holds more nuclei than `[nuclei] max_parcels` parcels, or some were lost (a failed walk or bubble equation): the run goes on with fewer nuclei than `concentration` asks for; raise `nuclei_per_parcel` or `max_parcels`.";
    // the exit of a nozzle for the injector of a spray (step 36, CV4)
    NOZZLE_CONFIG = "NOZ001", Error, "An `[[output.nozzle]]` table that cannot be used (step 36, CV4): a name that is used twice or has other characters than letters, digits, `_` and `-`, an `inlet`, `outlet` or `exit` that is no inlet or outlet of the case or has no faces in the mesh, the same boundary as `inlet` and `outlet`, a plane without a normal, with a `radius` that is not > 0 or without interior faces of the mesh in it, or a `flow_share` outside (0, 1].";
    NOZZLE_UNSUPPORTED = "NOZ002", Error, "`[[output.nozzle]]` with a setting this version (CV4) does not have: a sliding or moving mesh, `[regions]`, `[vof]` or a variable density of `[energy]`.";
    NOZZLE_RESULT = "NOZ003", Warning, "The values of an `[[output.nozzle]]` that an injector should not take as they are: the run ended before the averaging starts (`from`), so they are those of the last state, or there is no net flow out of the hole.";
    VOF_UNSUPPORTED = "VOF002", Error, "A `[vof]` case with a setting this version (MP1, MP2) does not have: a steady case, a turbulence model with an elliptic equation or a hybrid RANS-LES model (`[turbulence.hybrid]`), a variable density of `[energy]`, species, a `[buoyancy]` model, regions or several fluids, sprays, penalised immersed bodies (`[immersed] method = \"cut\"` works), the coupled algorithm, a rotating domain (`flow.frame_rotation`; `[[mrf]]` works), a sliding mesh in conformal stepping (`rotor_interface` and `stator_interface` work), or a periodic pair driven by a mass flow.";
    VOF_CLIPPED = "VOF003", Warning, "The volume of phase 1 clipped to keep 0 ≤ α ≤ 1 is above 10⁻⁶ of the phase volume over the run (fix: a smaller `[vof] max_courant` or converged pressure corrections; `vof.csv` counts it per step).";
    VOF_RESTART = "VOF004", Error, "The restart file does not fit the `[vof]` case: a run without `[vof]` or a steady run wrote it, or a run with other phases, or its volume-of-fluid state is incomplete (fix: continue from a file of the same case).";
    // immersed bodies, the surface check (L13 stage 0, D225)
    IMM_SURFACE_EMPTY = "IMM001", Error, "A triangle surface (STL) with no triangles or with corners whose coordinates are not finite.";
    IMM_SURFACE_OPEN = "IMM002", Warning, "An open triangle surface: edges with only one triangle (holes, open borders). Inside and outside still come from the generalised winding number, which closes small holes smoothly; nothing is repaired.";
    IMM_SURFACE_NON_MANIFOLD = "IMM003", Warning, "A triangle surface with edges shared by more than two triangles (non-manifold: touching bodies, duplicate or internal triangles).";
    IMM_SURFACE_ORIENTATION = "IMM004", Warning, "A triangle surface whose orientation is not consistent: edges whose two triangles run them in the same direction (some triangles flipped).";
    IMM_SURFACE_INTERSECTING = "IMM005", Warning, "A self-intersecting triangle surface: pairs of triangles that cross or touch away from their shared corners and edges (exact orientation predicates, D225). The winding number still decides inside and outside.";
    IMM_SURFACE_DEGENERATE = "IMM006", Warning, "Degenerate triangles: corners that are repeated or exactly collinear (zero area).";
    IMM_SURFACE_DUPLICATE = "IMM007", Warning, "Duplicate triangles: two triangles with the same three corners.";
    IMM_SURFACE_INVERTED = "IMM008", Warning, "Closed pieces of a surface wound the wrong way: normals that point inward (as given, the body is its complement), or a cavity wound like the outside, which counts as solid (fix: `mesh.heal`, or flip the triangles in the CAD export).";
    IMM_SURFACE_UNITS = "IMM009", Note, "A surface hint: a bounding box larger than 20 m (a file in millimetres that was read in metres?) or smaller than 2 mm (a file in metres that was read in millimetres, the default? then `scale = 1`), or distinct corners closer than 1e-9 of the box diagonal (welding candidates, not welded).";
    IMM_SURFACE_READ = "IMM010", Note, "What was read for a surface body: the kind of file (STL, surface file of MurmelCraft, STEP), its triangles, the unit it was taken in, the size of its box in metres and what was left out of a STEP file.";
    // immersed bodies, Brinkman penalisation (L13 stage 1, D226)
    IMM_CONFIG = "IMM101", Error, "An `[immersed]` value that does not fit: a permeability that is not > 0, a body without the keys of its shape (`centre` and `radius`, `lower` and `upper`), a radius or length that is not > 0, a zero cylinder axis, two bodies with the same name, a `field` body without `fraction`, an `stl` body without `file` or with a `scale` that is not > 0, `file` or `scale` on a body of another shape, no body at all, or an `[immersed.topology]` value out of range (an empty design region, a fluid fraction not in (0, 1], a negative filter radius).";
    IMM_UNSUPPORTED = "IMM102", Error, "An `[immersed]` body in a case it does not fit (L13 stage 1, D226): a turbulence model (penalised walls are laminar and low-Re only; a wall function on a penalised wall is refused), the energy equation (no penalised conjugate heat transfer, Q9), passive scalars, gravity, regions or several fluids, rotating zones, or sprays; a topology search in a transient run.";
    IMM_RESOLUTION = "IMM103", Warning, "An immersed body that the mesh does not resolve: no cell lies more than half inside it, or its solid volume on the mesh differs from its exact volume inside the mesh by more than 5 %.";
    IMM_BODIES = "IMM104", Note, "The immersed bodies of the case: their solid volume on the mesh against the exact volume, the cells they touch and the sink coefficient μ/K; the design cells of a topology search.";
    // immersed bodies, cut cells (L13 stage 2, D227 to D229)
    IMM_CUT = "IMM201", Error, "The cut of `[immersed] method = \"cut\"` failed: the bodies fill the whole mesh, a body has the name of a mesh boundary, the mesh is a rank's part or periodic before the cut, or an `[immersed.cut]` value is out of range (`min_volume_fraction` not in [0, 0.9]).";
    IMM_CUT_UNSUPPORTED = "IMM202", Error, "Cut cells (L13 stage 2) with a setting they do not have yet: a cut body kept as a solid region without the energy equation, a topology search (it needs the penalised density field), rotating zones or a moving mesh (rigid motion is stage 5).";
    IMM_CUT_REPORT = "IMM203", Note, "The cut of the immersed bodies: cells cut, removed, split into pieces and merged, the smallest kept volume fraction, the wall area of every body against its exact area where simple (an STL body: the area of its triangles, when the surface is clean and lies inside the mesh), the closure of the cut cells, the cells cut with fewer wall and face points so that the discretisation takes their faces (the fallback), and the merged cells that share several faces with a neighbour (faces not in one plane are kept apart).";
    IMM_CUT_QUALITY = "IMM204", Warning, "Cut cells the merge could not fix: a small cut cell without a neighbour to merge into, or faces whose normal does not point from the cell centroid to its neighbour (the run refuses them). Fix: refine the mesh near the body, or move the body by a small fraction of a cell.";
    IMM_THIN_SOLID = "IMM205", Error, "A cut body kept as a solid region (L13 stage 2d, D229) is thinner than about two cells: its deepest solid cell lies less than one cell width inside the surface, or small solid cells found no solid neighbour to merge into. Thin solids are not resolved on cut cells (owner decision Q4). Fix: refine the mesh in the body, or model the wall as a thin wall on a region interface (`[interfaces.<name>] thin_wall`, D189).";
    IMM_REFINE_REPORT = "IMM206", Note, "The near-body refinement of `[immersed.refine]` (L13 stage 2f): cells before and after, cells per level, input cells refined by the distance to the surfaces and by the 2:1 balance, cells kept whole (not hexahedra), faces between cells of different levels and faces with hanging nodes, and the largest non-orthogonality, skewness and closure of the refined mesh.";
    IMM_LAYERS = "IMM207", Error, "The boundary-fitted layers of `[immersed] method = \"layered\"` (L13 stage 3) cannot be built: no body surface crosses the mesh, a `field` body (a level is not a distance), or faces or cells the discretisation refuses are left after the last round. Fix: refine the background mesh near the bodies (`[immersed.refine]`), give a thinner stack, or use `method = \"cut\"`.";
    IMM_LAYERS_REPORT = "IMM208", Note, "The boundary-fitted layers around the immersed bodies (L13 stage 3): number, first height, growth and thickness of the layers, the height of the outermost against the width of the background cells, columns and layer cells, the height of the first cell measured on the mesh, the share of the wall with layers and with the full stack, columns that end on a sharp edge, the closure, the rounds, the wall area of every body against its exact area where simple, and for a body kept as a solid region (`[regions]`) its cells and the layers inside its wall.";
    IMM_LAYERS_QUALITY = "IMM209", Warning, "Boundary-fitted layers that do not do their work: a stack much thinner than the background cells (the cut cells still lie close to the wall), a part of the wall without layers since there is no room, or, with `[immersed.layers] y_plus`, a finished run whose y⁺ lies more than a factor 1.4 from the value asked for. Fix: more layers, or a finer background near the bodies (`[immersed.refine]`); for y⁺ the `first_height` the message names.";
    // datums and their reports (SP1b, D262 to D267)
    DATUM_CONFIG = "DAT001", Error, "A `[[datum]]` table that cannot be used: a name used twice or with other characters than letters, digits, `_` and `-`, an unknown type, a missing or invalid key of its type (plane point and normal, bound, boundary, zones, STL file, box corners, cylinder, zone), or bad histogram bins.";
    DATUM_EMPTY = "DAT002", Error, "A `[[datum]]` that meets no face or cell of the mesh (a plane outside the domain, an interface between zones that do not touch, an empty volume).";
    // user-defined monitors (D425 part 3)
    MONITOR_NAME = "MON001", Error, "A `[[monitor]]` name that cannot be a column: empty, not lower-case letters, digits and `_` starting with a letter, a name of the expressions, or used twice.";
    MONITOR_QUANTITY = "MON002", Error, "A `[[monitor]]` with an unknown `quantity`, or with both `quantity` and `expression`.";
    MONITOR_PLACE = "MON003", Error, "A `[[monitor]]` on a boundary, zone, region or phase the case or the mesh does not have, or on a zone without cells of the flow mesh.";
    MONITOR_KEY = "MON004", Error, "A `[[monitor]]` without a key its quantity needs: `boundaries`, `field`, a non-zero `axis` (torque, power), `of` naming a force or torque monitor, `direction` or `length` (coefficient), `area`; or with one that does not fit: `zone` together with `region`, `phase` on a quantity that is not taken over a volume.";
    MONITOR_FIELD = "MON005", Error, "A `[[monitor]]` field the run does not have (pressure, velocity_x/y/z, speed, temperature with `[energy]`, or a scalar of the case).";
    MONITOR_EXPRESSION = "MON006", Error, "A `[[monitor]]` expression that uses a name that is no monitor and no constant, or monitors whose expressions refer to each other in a cycle.";
    MONITOR_PHYSICS = "MON007", Error, "A `[[monitor]]` quantity the physics of the case cannot give: heat flow or heat flux without the energy equation or over a boundary that is not a wall, power without `omega` or a turning zone, a coefficient without the reference velocity.";
    ENE_UNSUPPORTED = "ENE006", Error, "An energy setting this version does not have: a passive scalar named `temperature` beside `[energy]`, solid regions with a sliding mesh, a restart with `[energy.acceleration]`, passive scalars or a periodic mesh, or with the variable density (stage 7c) passive scalars in a case with solid regions or the all-speed form (one fluid region runs them since step 35, BFB-1a), the restart of a steady run, a restart file without the state of the density, a periodic pair with a driving or in the heat-flux mode (a pair without them, such as the sides of a channel, runs; the all-speed form runs with no periodic pair), a convective outlet, a wall mass flux or a rotating zone.";
    ENE_SOURCE = "ENE008", Error, "An `[[energy.sources]]` entry for a region the case does not have, or without exactly one of `power` and `power_density`.";
    // generic conservative volume sources (step 35, BFB-4a)
    SOURCE_PLACE = "SRC001", Error, "A `[[sources]]` table whose cells cannot be found: a name used twice or with other characters than letters, digits, spaces, `_` and `-`, a `zone` the mesh does not have, a `box` with lower > upper, or a `profile` that is negative or not finite.";
    SOURCE_PART = "SRC002", Error, "A `[[sources]]` table with nothing to put in, or a part that cannot be used: a `mass` of zero; `temperature`, `composition`, `velocity` or `scalars` without `mass` or with a negative one (mass that leaves takes the state of its cell); mass put in without the `temperature` of its enthalpy (with `[energy]`) or without its `composition` (with `[species]`); `power` or `conductance` without the energy equation; `conductance` without `ambient`; a negative `drag`; a scalar the case does not have.";
    SOURCE_UNSUPPORTED = "SRC003", Error, "`[[sources]]` with a setting this version does not have: regions (conjugate heat transfer, several fluids, porous regions), several ranks, the volume-of-fluid or two-fluid model, the all-speed form, the coupled solver or mesh motion.";
    SOURCE_EMPTY = "SRC004", Error, "A `[[sources]]` table that meets no cell of the mesh: its zone, box and profile together leave no cell with a positive weight.";
    CHT_INTERFACE = "CHT004", Error, "An `[interfaces.<name>]` table that is not on a region interface (regions unknown, the same, two fluids, or not touching), or without exactly one of `contact_resistance` (≥ 0), `thin_wall` (thickness > 0 with `conductivity` or `material`), `casting_gap` (coefficients > 0, between a material that melts and one that does not) and `phase_change` (the liquid region first, the vapour region second; steady, laminar, with a solid region).";
    CAPILLARY_LIMIT = "CHT005", Warning, "The wick of a `phase_change` interface has to hold a capillary pressure p_v − p_l above its limit 2σ/r (`pore_radius`): it dries out at this load. With the dry-out model (stage HP7, on by default with `pore_radius`) the wick drains above 2σ/r and its dry part stops evaporating, so the heated wall runs hotter; with `dry_out = false` the result assumes a wet wick and is not physical there. Lower the load, shorten the pipe, raise the permeability or take finer pores.";
    EXCHANGER = "EXC001", Error, "An `[[output.exchangers]]` table (D194) that cannot be evaluated: `hot` or `cold` is not a fluid region of the case, both are one region or belong to one connected stream, the stream has no inlet or outlet, a name is used twice, or the case is not conjugate (no energy equation, or neither a solid region nor a thin wall between the fluids).";
    EXCHANGER_BALANCE = "EXC002", Warning, "The hot stream of a steady heat exchanger (`[[output.exchangers]]`) gives more or less heat than the cold one takes, by more than 2 % of the duty. Either heat goes elsewhere (an outer wall that is not adiabatic, a source, another stream), and duty, effectiveness and UA are means of the two streams; or the temperatures have not converged: tighten `[solver] tolerance` and solve the energy equation without under-relaxation (`[solver.energy] relaxation = 1.0`), which thin or well conducting walls need.";
    HEAT_PIPE_LIMIT = "CHT006", Warning, "The heat load of a heat pipe (`phase_change` interface) is above one of its heat transport limits other than the capillary one (CHT005): the sonic limit (the vapour chokes at the end of the evaporator), the entrainment limit (the vapour tears liquid from the wick surface), the viscous limit (the vapour pressure drop reaches the vapour pressure) or the boiling limit (bubbles form in the wick at the heated wall). The result, which assumes none of these, is not physical there. Lower the load, raise the operating temperature (a warmer condenser), or change the wick.";
    ACC_SETTING = "ACC001", Error, "An `[energy.acceleration]` setting that cannot be used: a steady case, no solid region, a region that is not a solid, `inertia_scale` outside (0, 1] and not `\"auto\"`, `restore` neither `\"settled\"` nor a time ≥ 0, or a `period`, `window_steps`, `settle_tolerance` or `target_windows` out of range.";
    ACC_UNRESTORED = "ACC002", Warning, "The run ended before the true heat capacity of the accelerated solids was restored: the final state is that of the accelerated solids and the history is not physical.";
    ACC_SKIN = "ACC003", Note, "The accelerated solids' skin depth of the period, √(2k/(f ρ c_p ω)), is larger than the thickness V/A of a region (V its volume, A its interface area): while accelerated the swing of the period reaches through the wall; it goes away with the restore.";
    ACC_PHASE = "ACC004", Note, "A step of the thermal acceleration: the conductances and factors measured, the solids settled, the restore started or finished.";
    CYC_SETTING = "CYC001", Error, "An `[energy.cycle]` setting that cannot be used: a steady case, no solid region, together with `[energy.acceleration]`, an adaptive time step, a `period` that is not a whole number (≥ 2) of time steps, or a count, tolerance or relaxation out of range.";
    CYC_NOT_PERIODIC = "CYC002", Warning, "A fluid phase of the cycle-averaged loop ended at `max_cycles` while the mean interface heat flow still changed between the last two cycles by more than `cycle_tolerance`: the averages are not those of a periodic flow.";
    CYC_SKIN = "CYC003", Warning, "`skin = \"effusivity\"` with a skin depth of the period √(2k/(ρ c_p ω)) that is not small against the thickness V/A of a solid region (larger than a third of it): the swing reaches through the wall there and the semi-infinite solution does not hold; `resolved_cycles` gives the exact swing.";
    CYC_MAX_UPDATES = "CYC004", Warning, "The cycle-averaged loop stopped at `max_updates` before the wall temperatures and the interface heat flows settled within `tolerance` and `heat_tolerance`.";
    CYC_PHASE = "CYC005", Note, "A step of the cycle-averaged loop: a fluid phase averaged, a solid phase solved, the wall temperatures updated, the loop converged.";
    FRZ_SETTING = "FRZ001", Error, "An `[energy.frozen_flow]` setting that cannot be used: a steady case, no solid region, together with `[energy.acceleration]` or `[energy.cycle]`, the variable density, an adaptive time step, a `time_step` below the `[time]` step, or a `start`, window, tolerance or count out of range.";
    FRZ_NOT_SETTLED = "FRZ002", Warning, "The flow of a frozen-flow run did not settle by the window test (an unsteady flow, or a tolerance too tight): the run stayed fully coupled with the `[time]` step from the last freeze or refresh on.";
    FRZ_PHASE = "FRZ003", Note, "A step of the frozen-flow march: the flow settled and was held, or it was refreshed by coupled steps because the temperatures it depends on had moved.";
    FRZ_TIME = "FRZ004", Warning, "A frozen-flow run whose flow boundary values or body force depend on time: the held flow does not follow them between refreshes (`refresh_every`).";
    ENE_BALANCE = "ENE007", Warning, "A steady run that converged while its heat balance does not close (imbalance above 1 % of the largest heat flow): the temperature residual is small but the energy solve is not converged; tighten `[solver.energy] tolerance` and raise `max_iter`.";
    THM_LEVEL = "THM001", Error, "A steady run whose boundaries leave the temperature level undetermined: no inlet and no `temperature` or convection boundary, and no net heat input.";
    THM_DRIFT = "THM002", Error, "A steady run with a net heat input (heat flux, heat flow, source or viscous heating) and no way for the heat to leave: no inlet and no `temperature` or convection boundary.";
    THM_SIDE = "THM003", Error, "A thermal condition on a boundary that cannot carry it: a flux or convection at an inlet or an outlet (an outlet takes only the `temperature` of its backflow), a periodic boundary (other than `periodic` and `bulk_temperature`), a symmetry plane or a wedge.";
    THM_RANGE = "THM004", Error, "A thermal value out of range: a temperature or ambient temperature ≤ 0 K, a heat-transfer coefficient ≤ 0, a heat flow that is not finite.";
    THM_ADIABATIC = "THM005", Warning, "Walls without a `[boundary.<name>.energy]` table in a run with the energy equation: they are adiabatic (listed once).";
    BUO_NO_GRAVITY = "BUO001", Error, "`[gravity]` with a vector of zero length, or a buoyancy model without `[gravity]`.";
    BUO_RANGE = "BUO002", Warning, "The Boussinesq model outside its range: β ΔT above 0.1 over the temperatures of the case (the density changes by more than 10 %).";
    BUO_NO_EXPANSION = "BUO003", Error, "The Boussinesq model without what it needs: no energy equation, no expansion coefficient (the fluid's density does not depend on T and `[buoyancy] expansion_coefficient` is not given), `expansion = \"curve\"` with a constant density, another model or a coefficient beside it, or a reference value out of range.";
    BUO_NONE = "BUO004", Warning, "`[gravity]` with the energy equation but no buoyancy model (the temperature drives no flow); as information: a turbulence model with buoyancy, whose production of k by buoyancy comes in stage 7e1.";
    BUO_CLOSED = "BUO005", Error, "A variable density in a closed domain, or in a closed fluid part of a case of several fluids (no inlet, no outlet), without `[energy] thermodynamic_pressure = \"closed-volume\"`: the mass in it would not be conserved.";
    VD_SETTINGS = "ENE009", Error, "Variable-density settings that do not fit together: a density that does not depend on T, `density = \"variable\"` with the Boussinesq model, a closed volume with an inlet or outlet, a closed volume of a liquid, or `closed-volume` without the variable density.";
    VD_MACH = "ENE004", Warning, "A Mach number above 0.3 in a run with the variable density: the low-Mach form loses its validity (the density does not follow the dynamic pressure).";
    BUO_TALL_OPENING = "BUO006", Warning, "A pressure boundary with `pressure_kind = \"static\"` over a height span whose hydrostatic difference ρ_ref g Δz is above the dynamic pressure: a uniform static value drives a flow through the opening.";
    CMP_UNSUPPORTED = "CMP001", Error, "`[energy] density = \"compressible\"` (the all-speed form, step 33) with a setting it does not take yet, or one that belongs to the low-Mach form (`thermodynamic_pressure`, `pressure_work`); the message names the setting and the stage that brings it.";
    CMP_NO_PRESSURE = "CMP002", Error, "`[energy] density = \"compressible\"` with a fluid whose density does not depend on the pressure (a constant density, a liquid): the all-speed form needs an equation of state ρ(p, T).";
    CMP_NOT_POSITIVE = "CMP003", Error, "The absolute pressure, the density or the temperature of a cell is not positive in a run with the all-speed form: the state left the range of the equation of state (the message names the cell and the value); reduce the time step or the relaxation.";
    CMP_LIMITED = "CMP004", Note, "The limiter of the upwind-biased face density of the all-speed form acted on the stated share of the faces above Mach 0.9: the density of those faces is first order (at shocks, as intended; a large share in smooth flow asks for a finer mesh or `[compressible] limiter = \"none\"`).";
    CMP_TOTAL_TEMPERATURE = "CMP005", Error, "A total-pressure inlet without `total_temperature` in the all-speed form: the static pressure and temperature of its faces follow from the total pressure, the total temperature and the speed by the isentropic relations.";
    CMP_SUPERSONIC = "CMP006", Note, "Faces of a pressure outlet have a supersonic outflow in the all-speed form: the given pressure is not imposed there (nothing travels upstream), the pressure of those faces is extrapolated from the cells.";
    CMP_REFLECTING = "CMP007", Note, "A transient run with the all-speed form has a fixed-pressure boundary that is not `non_reflecting`: it reflects every pressure wave that reaches it; a case that needs its waves to leave sets `non_reflecting = true` on that boundary.";
    CMP_SHOCK_FLUX = "CMP008", Note, "The shock flux of `[compressible] flux = \"hybrid\"` acted on the stated share of the interior faces: the fluxes of mass, momentum and total energy carry the dissipative part of a central scheme there and are first order (at shocks, as intended; a large share in a flow without shocks asks for a finer mesh or a larger `blending_threshold`).";
    CMP_REAL_STATE = "CMP009", Error, "A real gas of the all-speed form (`form = \"peng-robinson\"` or `\"soave-redlich-kwong\"`) has no gas state at the pressure and temperature of a cell, a boundary face or a total state: no root of the cubic equation of state there, or its stable root is the liquid one (the gas would condense), or the state left the range of the equation; the message names the place, the state and the critical point.";
    CMP_ACOUSTIC_COURANT = "CMP010", Note, "The acoustic Courant number (flow speed plus speed of sound) Δt / Δx of a transient run with the all-speed form is above one: the run is stable, but pressure waves are damped; a case that needs the waves takes a smaller time step.";
    CMP_SUBSONIC_INFLOW = "CMP011", Error, "A velocity inlet with `pressure` (the supersonic inflow of the all-speed form: velocity, pressure and temperature given) whose inflow normal to a face is subsonic: a subsonic inflow takes its pressure from the domain, so the given one would contradict it; remove `pressure`, or use a total-pressure or a mass-flow inlet.";
    CMP_SUPERSONIC_INFLOW = "CMP012", Note, "Faces of a velocity inlet without `pressure` have a supersonic inflow in the all-speed form: the pressure of those faces is extrapolated from the cells, so nothing fixes the pressure of the gas that enters; a supersonic inflow gives `pressure` on the velocity inlet.";
    CMP_POSITIVITY = "CMP013", Warning, "The positivity of a steady run with the all-speed form (`[solver.limits]`) acted: the stated cells had their fall of the absolute pressure or the temperature in one outer iteration cut to `positivity_rate`, or a value set to `pressure_min`, `temperature_min` or `temperature_max`, and their pseudo-time step was cut. A converged run has no such cell in its last outer iteration: one that still limits there is not converged; the message names the cell with the largest fall.";
    CMP_TENSION = "CMP014", Note, "The pressure of a `compressible-liquid` in the all-speed form is negative at the end of the run: a real liquid would boil there (cavitation, column separation); the all-speed form has one phase, so the result holds only while the liquid stands the tension.";
    THM_NO_ENERGY = "THM009", Error, "A `[boundary.<name>.energy]` table without `[energy]`: the energy equation is solved only with an `[energy]` table.";
    ENE_BOUNDARY = "THM010", Error, "A `[boundary.<name>.energy]` table for an unknown boundary, without exactly one condition (`temperature`, `heat_flux`, `heat_flow`, or `heat_transfer_coefficient` with `ambient_temperature`), or with `heat_transfer_coefficient` and `ambient_temperature` apart; a periodic heat-flux pair (`periodic = \"heat-flux\"` with `bulk_temperature`) given wrongly or on a fluid with a fixed-temperature or convection wall.";
    RAD_CONFIG = "RAD001", Error, "A `[radiation]` setting that cannot be used: a case without the energy equation, a case with a moving or sliding mesh or a second phase, a region that is not a fluid region, a count out of range, a wall or a material a radiating gas sees without an emissivity in (0, 1], an `absorption_coefficient` below 0, or a periodic pair that joins a radiating cell to one that does not radiate.";
    RAD_SPECTRAL = "RAD010", Error, "A line-by-line case (`radiation.lbl`, `[lbl]`) that cannot run: a line list or partition-sum table that cannot be read or has a broken record (file and line named), an unknown molecule, a state without its partition sums, a grid or line shape out of range, a slab or box that names a state that does not exist, or an exact slab with grey walls (the exact solution needs black walls).";
    RAD_ENCLOSURE = "RAD011", Error, "A prescribed-field enclosure (`radiation.enclosure`, `[enclosure]`) that cannot run: a size, cell count or pressure out of range, a gas temperature of 0 K or less or mole fractions outside 0 to 1 in a cell, a wall or probe on a side the box does not have, a gas model without exactly one of `wsgg`, `table` and `grey`, a WSGG set of one gas for a mixture, or a look-up table that cannot be read, is for another pressure or lacks a species of the gas.";
    ENE_INLET = "THM011", Error, "An inlet without `[boundary.<name>.energy] temperature` in a run with the energy equation.";
    REG_NOT_FLUID = "REG001", Error, "A region that is not a fluid where it cannot be: a solid region without `[energy]` (solids are solved by the energy equation, stage 7d1), or a solid material as the `[fluid]`.";
    REG_ZONE = "REG002", Error, "A region that names a cell zone the mesh does not have, a region whose zones hold no cell, or a zone in two regions.";
    REG_PART_REFERENCE = "REG003", Error, "In a case of several fluid parts (fluid cells connected without a solid between them), a part with an inlet or an outlet but without a pressure boundary: its mass flow has no way to balance. Give it a pressure outlet or inlet, or close it through a periodic pair. A part without any inlet or outlet is closed and gets a reference cell of its own.";
    REG_FLUIDS_TOUCH = "REG004", Error, "Two fluids of different materials (or temperatures) share a face: that is a two-phase interface (multiphase, L3); put a solid region or a thin wall between them, or give both regions the same fluid.";
    REG_PARTS = "REG005", Note, "The fluid parts of the case: their number, regions and fluids.";
    REG_FLUIDS_UNSUPPORTED = "REG006", Error, "A setting that does not yet work with several fluids in one case (D194): a closed volume of a variable density or the Boussinesq model in a heat pipe, `pressure_kind = \"static\"` with gravity, a rotating zone or frame, passive scalars or a convective outlet.";
    REG_MODEL = "REG011", Error, "A model of a fluid region (`[regions.<name>] turbulence`, `turbulent_prandtl`, D194) that cannot be used: a turbulence model other than `laminar` or the one of `[turbulence]`, a laminar region that shares faces with a turbulent one, a model on a solid region, start values of the turbulence in a laminar region, a case with LES or (laminar regions) rotating zones, or `[regions.<name>.buoyancy]` with another model than `[buoyancy]` or `none`, without a `[buoyancy]` model of the case, in a heat pipe, or different in two regions that share faces.";
    REG_INITIAL_KEY = "REG007", Error, "A key of `[regions.<name>.initial]` that does not fit: a solid region takes `temperature` only, turbulence start values come as `k` with one of `omega` or `epsilon`, and a start temperature needs `[energy]`.";
    REG_INITIAL_VALUE = "REG008", Error, "A start temperature, k, omega or epsilon of `[regions.<name>.initial]` that is not > 0.";
    POROUS = "POR001", Error, "A porous region without its matrix (`[regions.<name>.porous]` with `viscous`/`inertial` or `honeycomb`), contradicting or invalid values, direction-dependent values without `axes`, a matrix in a region that is not porous, or with `[energy]` a matrix without `solid`, porosity, h or a.";
    POROUS_MOISTURE = "POR003", Error, "A moist porous matrix (`[regions.<name>.porous.moisture]`) without its isotherm, with invalid values, without the energy equation and the matrix material, without the vapour as a transported species, with two different vapours, or together with a spray.";
    POROUS_TABLE_RANGE = "POR004", Warning, "A porous Nusselt table (`[regions.<name>.porous] table`) met channel Reynolds numbers or gas temperatures outside its range: those cells took the value at the end of the range (no extrapolation, D273); extend the table.";
    POROUS_UNSUPPORTED = "POR002", Error, "A setting that does not yet work with porous regions (porous plan, D279): with the energy equation a cycle-averaged or accelerated energy mode or a density that varies, passive scalars, a turbulence model, a rotating zone, or direction-dependent resistances whose axes are turned against the mesh axes.";
    MELTING = "MEL001", Error, "An invalid melting material (`[materials.<name>.melting]`, step 41): a latent heat that is not > 0, neither or both of `temperature` and the pair `solidus` and `liquidus`, a solidus that is not below the liquidus, a `path` without its `solvent_temperature` and `partition` or its `table`, a `solute` without the path `lever` or `scheil` or with values out of range; or an `[energy.melting]` with values out of range or in a case without a material that melts.";
    MELTING_UNSUPPORTED = "MEL002", Error, "A setting that does not work with melting and solidification yet (step 41): a steady run, a turbulence model, a Runge–Kutta scheme, a moving mesh, rotating zones, a variable density, species, scalars, sprays, a `[fluid]` that melts beside `[vof]` (there the phase melts, `[[vof.phase]] melting`), two phases that melt, the sharp front, a `path` other than linear or `[energy.melting.casting]` in a phase, two fluids, radiation, porous regions of a melting material, an accelerated, cycle-averaged or frozen-flow energy march, a conductivity per direction, or ranks.";
    RHEOLOGY = "RHE001", Error, "An invalid viscosity law (`[materials.<name>.rheology]`, step 41, stage P1): a value its `model` needs is missing or not > 0, a key of another model, a `shift` without its values or `reference_temperature`, limits that do not fit (`min` < `max`, 0 < `relaxation` ≤ 1), `[fluid] viscosity` beside the law, or `[analytic] type = \"law-slit\"` for a fluid without a law.";
    RHEOLOGY_UNSUPPORTED = "RHE002", Error, "A setting that does not work with a viscosity law yet (step 41, stage P1): a turbulence model, `[les]`, `[vof]`, `[two_fluid]`, `[species]`, `[regions]`, a material that melts, a variable density, a Runge–Kutta scheme, the coupled algorithm or several ranks.";
    SLIP = "SLP001", Error, "An invalid friction law of a wall (`[boundary.<name>.slip]`, step 41): neither `friction` nor both of `consistency` and `index`, or both forms at once, a negative friction, or an `index` outside 0.1 to 3.";
    SLIP_UNSUPPORTED = "SLP002", Error, "A setting that does not work with partial slip at a wall yet (`[boundary.<name>.slip]`, step 41): a turbulence model, `[les]`, `[two_fluid]`, a variable density, `[immersed]` bodies, a material that melts, a `mass_flux` through the wall, a Runge–Kutta or the Crank–Nicolson scheme, the coupled algorithm or several ranks.";
    PVT = "PVT001", Error, "An invalid law of the specific volume of a phase (`[vof.phase.pvt]`, step 41, stage P3): a value its `model` needs is missing or not > 0, a key of the other model, an `expansion` without `reference_temperature`, or a melt that is denser than the solid at the transition.";
    PVT_UNSUPPORTED = "PVT002", Error, "A setting that does not work with a phase that can be compressed (`[vof.phase.pvt]`, step 41, stage P3): a `pvt` table in both phases, a phase without a `rheology` table, a volume that follows the temperature without `[energy]`, or `[vof.phase_change]`.";
    CRYSTALLISATION = "CRY001", Error, "An invalid crystallisation of a phase (`[vof.phase.crystallisation]`, step 41, stage P4): a value its `model` needs is missing or not > 0, a key of the other model, an `exponent` below 1, a `glass_temperature` − 30 K that is not below the `melting_temperature`, an `ultimate` outside (0, 1], a negative `heat`, or a viscosity factor without all three of its numbers.";
    CRYSTALLISATION_UNSUPPORTED = "CRY002", Error, "A setting that does not work with a phase that crystallises (`[vof.phase.crystallisation]`, step 41, stage P4): a table in both phases, a case without `[energy]` or without `[time]`, a `viscosity_factor` in a phase without a `rheology` table, `[vof.phase_change]`, `[energy.cycle]`, or several ranks.";
    MOULD = "MLD001", Error, "An invalid `[mould]` (step 41, stage P5): `thickness`, `conductivity`, `density`, `specific_heat`, `coolant_temperature`, `coolant_coefficient`, `initial` or `ejection_temperature` missing or not > 0, `open_time` below 0 or without `start_from`, `ejection_share` outside 0 to 1 or without `ejection_temperature`, `layers` outside 1 to 1000, no `walls`, a name in `walls` that is no wall boundary of the case or of the mesh or appears twice, or a `[boundary.<name>.energy]` table for a wall of the mould.";
    MOULD_UNSUPPORTED = "MLD002", Error, "A setting that does not work with `[mould]` (step 41, stage P5): a case without `[energy]`, `[time]` or a filling (`[vof]`), `[run] restart`, `[energy.cycle]`, `[regions]`, or several ranks.";
    MOULD_START = "MLD003", Error, "`[mould] start_from` names a folder whose `mould_walls.csv` cannot be read or does not fit: a wall that is not in `walls`, another number of faces or of layers, or a temperature that is no number > 0.";
    FIBRES = "FIB001", Error, "An invalid `[fibres]` (step 41, stage P6): no `interaction` or one below 0, an `aspect_ratio` that is not above 1, or an `initial` orientation whose trace is not 1 or that has a negative principal value.";
    FIBRES_UNSUPPORTED = "FIB002", Error, "A setting that does not work with `[fibres]` (step 41, stage P6): a case without `[time]`, `[species]`, `[regions]`, or several ranks.";
    CURE = "CUR001", Error, "An invalid cure of a phase (`[vof.phase.cure]`, step 41, stage P7): no `rate` and no `autocatalytic_rate` above 0, a rate or an energy below 0, an exponent that is not above 0, an `initial` cure outside 0 to below 1 or not below the `gel` point, an `induction_time` that is not above 0, a `gel` point without `viscosity_c1`, or a key that belongs to a rate the table does not have.";
    FOAM = "FOM001", Error, "An invalid foam of a phase (`[vof.phase.foam]`, step 41, stage P8): a key that is not above 0, a surface tension below 0, or bubbles at the start that take more than a tenth of the volume of the melt or hold more than half of its gas.";
    FOAM_UNSUPPORTED = "FOM002", Error, "A setting that does not work with a phase that foams (`[vof.phase.foam]`, step 41, stage P8): a case without `[time]`, a phase without a `rheology` table or a second one, a `pvt`, `cure`, `crystallisation` or `melting` table of the same phase, `[vof.phase_change]`, `[vof.preform]`, `[energy]`, `[mesh_motion]`, or several ranks.";
    CURE_UNSUPPORTED = "CUR002", Error, "A setting that does not work with a phase that cures (`[vof.phase.cure]`, step 41, stage P7): a case without `[energy]` or `[time]`, a `gel` point without the `rheology` table of the phase, a `cure` table in both phases, a `crystallisation` table of the same phase, `[vof.phase_change]`, or several ranks.";
    MELTING_UNCONVERGED = "MEL003", Warning, "The liquid fraction was still moving by more than `[energy.melting] tolerance` when an energy solve reached `iterations`: the properties at the front lag the solution in those steps; use a smaller time step or more iterations.";
    SPECIES = "SPE001", Error, "Invalid `[species]` settings or compositions: an unknown species (the GRI-Mech 3.0 set), a species named twice, a closure species not in `names`, fractions that do not sum to 1 or leave the closure species negative, both or neither of `mole_fractions` and `mass_fractions`, an inlet without `[boundary.<name>.species]`, `properties = \"mixture\"` or `diffusion = \"lewis\"` without `[energy]`, or a variable density without an ideal-gas fluid with its molar mass.";
    SPECIES_UNSUPPORTED = "SPE002", Error, "A setting that does not yet work with species (stage SF1): regions (solids, several fluids, porous regions); conjugate walls come with SF5.";
    SPECIES_CLOSURE = "SPE003", Warning, "The transported mass fractions summed to more than 1 somewhere by more than 1e-4, so the closure species was held at zero there: the solve is not converged, the tolerance of `[solver.scalar]` is too loose, or the limiter lets extrema pass (`limiter_epsilon`).";
    FOG = "FOG001", Error, "Invalid `[fog]` settings: no `[energy]`, `[species]` without `properties = \"mixture\"`, the vapour or its liquid species (`H2O`, `H2O(L)`) not in `[species] names` or the liquid as the closure species, a vapour whose liquid is unknown (give `[fog.liquid_properties]` with `liquid_density`) or whose given numbers make no sense, soluble nuclei or the built-in Mie table with a vapour other than water, `nodes` outside 1 to 3, a factor or a liquid density that is not > 0, a steady case, `[solver] outer_iterations` below 2, `[chemistry]` with a flamelet table or a flame speed or together with `[fog.turbulence]`, or a `handover_radius` (C3) that is not > 0 or above 1 mm, or without its parcels: a `[spray]` of water evaporating into the fog's vapour (`[spray.liquid] vapour = \"H2O\"`, evaporation on), `[spray.coupling] mode = \"two-way\"`, no `[spray.steady]`, and `[energy] mixture_enthalpy` on.";
    FOG_SUBSTEPS = "FOG002", Warning, "The fog step of a cell (nucleation and growth over the time step) used all of `[fog] max_sub_steps` before the end of the step; the rest of the step had no fog sources in those cells. Counted in `fog.csv` (`capped_cells`); fix: a smaller time step or more sub-steps.";
    FOG_DRIFT_CUT = "FOG003", Warning, "`[fog.drift]`: droplets would have fallen or deposited out of their cell within one time step; at most nine tenths of the content of a cell leaves it per step (a quarter with `scheme = \"bdf2\"`), so there the fog settles or deposits too slowly. Counted in `fog.csv` (`limited_cells`), without the cells below 1e-4 of the densest fog; fix: a smaller time step (fall speed × time step below the cell height) or taller cells at the walls.";
    CHEMISTRY = "CHM001", Error, "An invalid chemistry mechanism or reactor input: an unknown built-in mechanism, a mechanism file that does not parse, a reaction that does not conserve the elements, a species without thermodynamic data, an unsupported rate form (pressure-dependent Arrhenius, Chebyshev, SRI fall-off, a specific collider) or unit, or a reactor input with an invalid composition, temperature, pressure or time.";
    CHEMISTRY_INTEGRATOR = "CHM002", Warning, "The stiff chemistry integrator of a reactor did not reach the end of its interval within `max_steps`, or its step became too small: raise `max_steps`, loosen `rtol`, or check the mechanism and the state. With balanced splitting (`[chemistry] splitting = \"balanced\"`): more than 1e-4 of the cell steps took the reactor alone, because the reactor forced by the transport did not reach the end of the step or ended with a mass fraction below zero (a front that passes a cell in fewer than about three time steps): use a smaller time step. Up to 1e-4 of the cell steps the count is a note of the log and `chemistry.reactor_fallbacks` of the report; the first ten steps of a run or restart, its start-up, are not counted.";
    CHEMISTRY_UNSUPPORTED = "CHM003", Error, "A setting that does not work with chemistry in the flow: a steady laminar case, a turbulence model without a turbulence–chemistry interaction (`interaction = \"edc\"` or `\"edm\"`, SF3), an interaction without a turbulence model, sprays, or ranks.";
    CHEMISTRY_FINE_STRUCTURES = "CHM004", Warning, "The fine-structure reactor of the eddy dissipation concept (SF3) failed in some cells (too many steps, the step became too small, or a state out of range); those cells kept the rates of their last renewal (steady) or got no reaction source in that step (transient): raise `[chemistry.integrator] max_steps`, loosen `rtol`, or check the state of the cells.";
    FUEL = "FUE001", Error, "An invalid fuel surrogate input (`fuel.surrogate`, step 35 BFB-2a): an ultimate analysis with an unknown element or that does not sum to 100 % with the ash (and the moisture), a fixed carbon above the carbon, a heating value that releases no heat, volatile species outside the mechanism or not made of C, H and O, the wrong number of ratios, a split that needs a negative amount of a species (the message gives the range of the ratio that holds), or a bed stream whose char needs more oxygen than the fluidising gas brings.";
    FUEL_PARTICLE = "FUE002", Error, "An invalid solid fuel particle input (`fuel.particle`, step 35 BFB-5): a diameter, density, temperature, specific heat or rate that is not positive, start fractions that do not sum to 1, a particle with volatiles but no `[particle.devolatilisation]` (or more than one of `rate`, `fractions` and `routes`), fraction shares that do not sum to 1, a route that forms char without its own `products` or whose products and char yield do not sum to 1, `kinetic` drying without its `rate`, gasification by H2O with a mechanism without H2, more gas species than the kernel holds, or gas mole fractions over species outside the mechanism.";
    FUEL_BED = "FUE003", Error, "An invalid reduced bed (`fuel.bed` or `[bed]` of a flow case, step 35 BFB-6a): a surrogate case without `[bed]`, a `[bed.heat]` value that is negative or not finite, an emissivity outside (0, 1], radiation without the bed `surface_area`; in a flow case a bed boundary that is not a mass-flow inlet with species and energy, whose mass flow or temperature is not that of the bed stream, a case without `[species]` and `[energy]`, a transient case, ranks or regions, or a `surface_area` that is not the area of the boundary.";
    FUEL_BED_LIMIT = "FUE004", Warning, "The reduced bed cannot hold its preset temperature: with no volatiles burnt in it, it still releases more heat than its routes take (too hot), or burning all the volatiles its fluidising gas has oxygen for still leaves it short (oxygen-limited). The share sits on its bound and the report gives the heat surplus or shortfall.";
    FUEL_BED_NOT_COUPLED = "FUE005", Warning, "The reduced bed of a flow case (`[bed]`, BFB-6a) is not converged with the flow: the coupling residual, the change of the bed's radiation to the freeboard since its last solve over the heat input of the fuel, is above `[bed] tolerance` at the end.";
    LES_INPUT = "LES001", Error, "An invalid `[les]` section (step 37, LES1): a steady case, a turbulence model (hybrid RANS-LES is `[turbulence.hybrid]`), regions, the two-fluid model (`[two_fluid]`; `[vof]` works), the all-speed form or species (energy and passive scalars work, with a subgrid flux at the turbulent Prandtl number), a model constant that is not a number > 0, or an invalid `[les.wall_model]` (LES5: on several ranks, a boundary that is not a wall, an exchange layer outside 1 to 20, a negative time filter), or an invalid `[les.dynamic]` (the dynamic procedure: `model = \"none\"`, a filter ratio not > 1, a coefficient clip or θ not > 0, `planes` without one or two homogeneous directions); `[turbulence.hybrid]` (LES3) in a steady case or on several ranks. With `[vof]` (step 38, LM3) also: the dynamic procedure or a wall model, `[les.interface]` without `[vof]`, a coefficient without its model, a `damping_side` that is no phase, a `central_blending` outside [0, 1] or without a central scheme, and a `volume_fraction_flux` together with `[energy]`; `model = \"k-equation\"` with the dynamic procedure, a wall model, a mesh that moves or a Runge–Kutta scheme.";
    LES_SYNTHETIC = "LES002", Error, "An invalid `[[synthetic_inflow]]` (step 37, LES4): a steady case, several ranks, a boundary that is not a velocity inlet or whose set velocity changes in time or does not flow in, a length scale that is not > 0, Reynolds stresses that are not positive semi-definite, or two synthetic inflows on one boundary.";
    LES_TIME = "LES003", Error, "An invalid Runge–Kutta step `[time] scheme = \"rk3\"` or `\"rk3-imex\"` (step 37, LES7): a turbulence model, regions, a multiphase model, a variable density or the all-speed form, sprays or fog, a moving mesh, rotating frames, immersed bodies, convective outlets, an algorithm other than `piso`, or `error_tolerance`.";
    REG_INITIAL_INLET = "REG009", Error, "`temperature = \"inlet\"` in `[regions.<name>.initial]` for a region whose fluid part has no inlet with `[boundary.<name>.energy] temperature`.";
    REG_START = "REG010", Note, "The start values of the regions and fluid parts and where they come from: given, a boundary value, a Laplace solve between the pressure boundaries of a part, or the inlets.";
    // pressure values absolute or gauge (D239)
    PRS_NOT_POSITIVE = "PRS001", Error, "An absolute pressure value (`[fluid] pressure_values = \"absolute\"`, the default from case format 0.7, D239) that is zero or negative: a boundary `pressure` or `total_pressure`, `[initial] pressure`, `[pressure] reference_value` or an operating pressure; set `pressure_values = \"gauge\"` for values relative to the operating pressure.";
    PRS_LOOKS_GAUGE = "PRS002", Warning, "An absolute pressure below 1 kPa in a gas (density below 50 kg/m³): it looks like a gauge value; set `[fluid] pressure_values = \"gauge\"` if it is one.";
    PRS_NO_OPERATING = "PRS003", Error, "A fluid part whose operating pressure cannot be taken from its pressure boundaries (absolute values, D239): their values are expressions only; give `[fluid] operating_pressure` or `[regions.<name>] operating_pressure`.";
    PRS_INITIAL_PARTS = "PRS004", Error, "A case-wide absolute `[initial] pressure` in a case whose fluid parts have different operating pressures: leave it out (each part starts at its own operating pressure) or give the start pressure per region.";
    PRS_FRAME = "PRS005", Note, "The pressure convention of the case file (absolute or gauge) and the operating pressure of every fluid part with where it comes from (D239).";
    // moving reference frame and sliding mesh (D55, D182)
    MRF_SLIDING_ZONE = "MRF001", Error, "An `[[mrf]]` table and a `[[sliding]]` table that turn the same cells (one of them without a `zone`, or both with the same one): a zone is turned by a moving reference frame (steady or transient, D185) or by a sliding mesh (D182), not by both.";
    MRF_ENTRY = "MRF002", Error, "An `[[mrf]]` table with no or two angular velocities (`omega`, `rpm`), a zero axis, a cell zone the mesh does not have (with the nearest name as a hint), no `zone` where there are several tables, or a zone that two tables rotate.";
    MRF_INTERFACE = "MRF003", Warning, "The interface or a boundary of a rotating zone is not a surface of revolution about its axis: the relative flux of the cells next to it does not close, and the solution there is not that of a frozen rotor (cell count and worst closure error).";
    SLIDING_STEADY = "SLD001", Error, "A `[[sliding]]` table in a steady case: the sliding mesh moves in time (D182); a steady case with a rotating zone uses `[[mrf]]` (D55).";
    SLIDING_ENTRY = "SLD002", Error, "A `[[sliding]]` table with no or two angular velocities (`omega`, `rpm`), a zero speed or axis, a `shift` of 0 or of a whole turn, a cell zone the mesh does not have (with the nearest name as a hint), or a second table (one rotor per case so far); with the interface imprinted: `rotor_interface` without `stator_interface`, no `zone`, or a `shift` (the time step is free).";
    SLIDING_STEPPING = "SLD003", Error, "The time stepping does not fit the sliding mesh: the time step is not `shift` × 2π/(sectors × Ω) (the right value is given), the step is adaptive or error controlled, `end_time` is not a whole number of steps, or `[verification]` asks for a sweep over levels or time steps; with the interface imprinted the scheme must be fully implicit (`extrapolation = false`, at least 2 `outer_iterations`).";
    SLIDING_ZONE = "SLD004", Error, "The rotor cannot be moved by whole sectors: its cells have no image when it is turned by one sector (it is not a ring of identical sectors about the axis), or a boundary of the rotor is not a wall, slip wall, symmetry plane or wedge.";
    SLIDING_INTERFACE = "SLD005", Error, "The interface of a sliding mesh by imprinting cannot be imprinted: a boundary or cell zone of `[[sliding]]` is missing or wrong, the two interface boundaries are not on one circular cylinder about the axis or do not cover the same surface, rotor and stator cells share a face or a node, a `[boundary]` table names an interface boundary, or `run.restart` names the file of a steady run (a sliding mesh continues from a file of its own run).";
    SLIDING_CLOSURE = "SLD006", Warning, "The cells next to the imprinted interface of a sliding mesh do not close (|Σ S|/Σ |S| above 1e-8): the faces of the interface are not those of a mesh extruded along the axis, and the mesh flux of the rigid turn leaves a small mass source.";
    // the deforming mesh (D91, stage MS0)
    MOTION_CONFIG = "MOV001", Error, "A `[mesh_motion]` table that cannot be used: a steady case (the mesh moves in time), a displacement expression that does not compile, both or none of `displacement` and `bundle`, or a case with what the deforming mesh of stage MS0 does not work with yet (turning zones, regions, sprays, immersed bodies, periodic boundaries, the check of `[run] ranks`, an error-controlled time step, a sweep over levels), or a restart file whose nodes the displacement does not put there or whose node, cell or face order is another.";
    MOTION_INVERTED = "MOV002", Error, "The prescribed displacement of `[mesh_motion]` turns a cell inside out (its volume is no longer positive); the message gives the time, the cell and its place; with `[mesh_motion] grid = \"block\"` the block grid of a body that folds even after the variational smoother.";
    MOTION_BOUNDARY = "MOV003", Error, "The deforming mesh moves a boundary that is not a wall out of its own plane (a face sweeps a volume): only walls move with the mesh; the nodes of symmetry planes, wedges, inlets and outlets may only slide along them.";
    MOTION_CLOSED = "MOV004", Error, "The deforming mesh changes the volume of a closed domain (no pressure boundary) of constant density: an incompressible fluid cannot be compressed; give it a pressure boundary or the variable density of a closed volume.";
    MOTION_BUNDLE_FORMAT = "MOV005", Error, "The motion bundle of `[mesh_motion] bundle` cannot be used: no `motion.json`, another format or format version than this solver reads, a field the reader must not ignore (`knots`), seals or regions that do not fit the epochs and events or stand under a format version before 0.4, a motion law with impossible numbers or one whose values differ from the mesher's check values, a patch in two lists, epochs or events that do not cover the cycle, or no certificate or one that breaks its own limits.";
    MOTION_BUNDLE_FILES = "MOV006", Error, "A file of the motion bundle is missing, is not the file the bundle was written with (its BLAKE3 digest differs from `motion.json`), or its mesh does not fit the index: another number of cells or points, a boundary in none of the patch lists, a patch of a seal on the mesh of an epoch in which it is open (or none where it is closed), a weight array that is missing or not from 0 to 1, a weight other than exactly 1 on a patch of its body or other than exactly 0 on a fixed patch.";
    MOTION_BUNDLE_RANGE = "MOV007", Error, "The run reaches an event of the motion bundle that it cannot pass: the hand-over to the mesh of the next epoch carries the flow, the energy, scalars, species and the turbulence fields of one fluid; a case with a spray, solid regions, periodic boundaries, field statistics or a sweep over levels, and one of the all-speed form with species, a real gas or the explicit method, ends before the event, and so does a run whose crank angle lies outside the certified range of its epoch.";
    MOTION_REPLAY = "MOV008", Error, "The replay of a motion bundle without flow failed a check: a cell without positive volume, a volume ratio, non-orthogonality or aspect ratio beyond the limits of the certificate, a domain volume that differs from the mesher's expected or certified value, or the space conservation law not closed to round-off; `replay.json` holds every number.";
    MOTION_TRANSFER = "MOV009", Error, "The transfer file of an event of the motion bundle cannot be used: it is missing or not HDF5, has another format, format version, epoch pair, angle or cell counts than `motion.json` names, a data set of another length, a cell number outside the meshes, a cell that is both kept and remapped, an overlap volume that is zero (or negative before format 0.3), overlaps that carry gas across a closed seal, or overlaps that do not close: the overlap volumes of a cell do not add up to its volume on the old or on the new mesh within `certificate.limits.closure`.";
    MOTION_BODY = "MOV010", Error, "A body that moves the mesh (relief valve stage RV2, `[mesh_motion] body`) cannot be used: no or another `[[bodies]]` entry of that name, more than one body, a hinged body, a body without a wall `boundary` of the case and the mesh, `morphing`, `rigid`, `seal`, `grid`, `smooth_lift` or `slide` without `body`, `grid = \"block\"` without `[mesh.block]`, with `morphing`, `rigid` or `pin` or on a mesh that is not that block grid, a negative `smooth_lift`, a seal box that holds no interior face, a seal cell without a gradient once the cell across the seal is left out, a body lighter than the fluid it moves (added mass; the explicit coupling would be unstable), several ranks, a part of the mesh that touches neither the body nor a fixed boundary (harmonic morphing), or a restart file with the state of another body.";
    MOTION_BODY_MASS = "MOV011", Warning, "The fluid a body moves weighs (added mass, estimated before the run) more than a third of the body: the explicit coupling of stage RV2 may oscillate; check the lift for a swing from step to step (more than the body itself is refused, MOV010).";
    FSI_CONFIG = "MOV012", Error, "An elastic structure in the flow (stage MS6, `[mesh_motion] structure`) cannot be used: no or another `[[structures]]` entry of that name, more than one, no `boundaries` or one that is not a wall of the case and the mesh, a 2D flow and a structure of beams without `width`, a value out of range, a wedge boundary, or what the repeated time step of the coupling does not work with yet (several ranks, a density that follows the temperature or the pressure, `[vof]`, `[two_fluid]`, sprays, fog, chemistry, circuits, a synthetic inflow, the energy cycle, acceleration or frozen flow), or a restart file with the state of another structure.";
    FSI_DIVERGED = "MOV013", Error, "The coupling of the flow and an elastic structure diverges inside a time step (`[structures.coupling]`): the wall of the flow and the structure move away from each other from pass to pass. A smaller `relaxation`, `method = \"iqn-ils\"` or a shorter time step helps.";
    FSI_UNCONVERGED = "MOV014", Warning, "A time step in which the coupling of the flow and an elastic structure did not reach its tolerance in `max_iterations` passes (`[structures.coupling]`): the step goes on with the last pass; the result counts these steps.";
    MOTION_SEAL = "MOV015", Error, "A motion bundle whose valves close (engine stage EN2) that the case cannot run with: a patch of a seal without a `type = \"wall\"` condition, a region with an inlet but no pressure boundary while the valve is closed, a patch that names a region but touches two, regions that an event names but the epoch meshes do not part or join, several ranks.";
    MOTION_SEAL_JUMP = "MOV016", Error, "A valve that opens between regions whose thermodynamic pressures differ by more than `[engine] max_pressure_jump`: the low-Mach form would equalise them within the event, a real opening is a compressible blow-down.";
    ENGINE_CONFIG = "ENG001", Error, "A case whose `[engine]` and `[mesh_motion] bundle` do not fit: an `[engine]` table without a bundle (the engine speed turns the cycle parameter of a motion bundle into time), a bundle without an `[engine]` table, a speed that is not a positive number, a key of `[engine]` in crank angle that says something else than `[time]` does or is out of range, or an `[engine.cylinder]` without a cell in it.";
    ENGINE_VALVE_FLOW = "ENG002", Warning, "`engine.estimate`: the flow the piston drives through the open valves is too fast for the low-Mach form over part of the cycle (mean Mach number in the valve curtain above 0.3): the density and the pressure there miss the effect of the speed. An error at a Mach number of 1, which the flow through a gap cannot exceed: such a case needs the all-speed form.";
    ENGINE_TABLE = "ENG003", Error, "`engine.report` cannot read a run: no `engine.csv` (a run writes it with `[engine.cylinder]`), a table that is broken or was not written by a run, or field files of the same crank angle on different meshes.";
    // torque, shaft power and machine performance (D184)
    ROT_SLIP = "ROT001", Warning, "A wall of a rotor does not turn with its zone (a stationary shroud in a rotating zone): its torque is in that of the rotor, but the shaft power −Ω·T is not its work on the fluid; give the walls of the rotor in `walls` of the `[[mrf]]` or `[[sliding]]` table.";
    ROT_ENTRY = "ROT002", Error, "A `walls` entry of `[[mrf]]` or `[[sliding]]` that is not a wall of the case, or an `[[output.machines]]` table without a turning zone, with a `rotor` that is no turning zone (or none where there are several), without an inlet or an outlet, with a boundary the case does not have, or with a name used twice.";
    // the mesh quality (D50)
    MESH_SKEWED = "MESH001", Warning, "Faces whose skewness exceeds `solver.skewness_limit` (poor cells, typically tetrahedra of a mesh that was not optimised).";
    MESH_REMEDIATION = "MESH002", Note, "Cell-quality remediation (D50): the run uses other schemes than set because of poor cells.";
    MESH_OPERATOR_LINEAR = "MESH004", Warning, "The operator check (D236): the least-squares gradient of a linear field is not exact on some cells (a degenerate or badly conditioned stencil); the cells are listed worst first.";
    MESH_OPERATOR_HESSIAN = "MESH005", Warning, "The operator check (D236): with `turbulence.curvature_correction`, the velocity Hessian (DS/Dt) is not consistent for a quadratic field on some cells (error above `solver.operator_tolerance`), so the correction does not converge with the mesh there; the cells are listed worst first.";
    MESH_OPERATOR_GRADIENT = "MESH006", Warning, "The operator check (D236): with `turbulence.qcr`, the velocity gradient is first order on some cells (error above `solver.operator_tolerance` for a quadratic field), so the divergence of the explicit QCR stress does not converge with the mesh there; the cells are listed worst first.";
    MESH_REFINE = "MESH007", Error, "A `[mesh.refine]` table that cannot be used: no quantity, a share, a number of levels or a distance out of range, a boundary the mesh does not have, a wedge, or a mesh in which no hexahedron could be halved.";
    MESH_READ = "MESH003", Error, "A mesh file that cannot be read: missing, of an unknown format, truncated or damaged (the reader says where); D202.";
    // the run (D40, D62, D64, D83)
    RUN_STOP_FILE = "RUN001", Note, "Stopped by the `.stop` control file.";
    RUN_SIGNAL = "RUN002", Note, "Stopped by a signal (SIGTERM, SIGINT or SIGUSR2).";
    RUN_LIMIT_WALL_TIME = "RUN003", Warning, "Stopped at the wall-time limit (`[run.limits] max_wall_time`).";
    RUN_LIMIT_STEPS = "RUN004", Warning, "Stopped at the step or iteration limit (`[run.limits] max_steps`, `max_iterations`).";
    RUN_LIMIT_OUTPUT = "RUN005", Warning, "Stopped at the output-volume limit (`[run.limits] max_output`).";
    RUN_NOT_CONVERGED = "RUN006", Error, "A steady solve that did not converge to the tolerance.";
    RUN_CHECK_FAILED = "RUN007", Error, "A verification check of the case failed (order, error, reference or benchmark band, mass balance).";
    RUN_NOT_APPLIED = "RUN008", Warning, "A change of the re-read case file that cannot be applied during a run.";
    RUN_REREAD_INVALID = "RUN009", Warning, "A re-read case file that does not validate; the run goes on with the settings it had.";
    RUN_RESTART_MAPPED = "RUN010", Warning, "A restart file in another cell or face order: the continuation is not bit-identical.";
    RUN_NO_RESTART = "RUN011", Error, "`--restart latest` found no restart file in the output directory.";
    RUN_NO_BENCHMARK = "RUN012", Note, "No benchmark of this hardware: the estimate has no wall time.";
    RUN_IO = "RUN013", Error, "An output file could not be written.";
    RUN_SCHEDULED = "RUN015", Note, "A setting changed by an entry of `[[schedule]]` (D128): key, old and new value.";
    RUN_DIVERGED = "RUN014", Error, "The solution diverged (a value that is not finite, or a velocity above the speed of light); see `divergence.md` (D63).";
    // iteration and study budgets (D198 (c), (d))
    RUN_DIAGNOSIS = "RUN016", Note, "The diagnosis of a steady run at `[run.limits] diagnose_at` (default 2000 iterations): the trend of each residual, the verdict and advice (D198).";
    RUN_DIAGNOSIS_STOP = "RUN017", Warning, "Stopped by the diagnosis: the steady run is not on its way to the tolerance within its iteration budget (`[run.limits] diagnosis = \"stop\"`).";
    RUN_STUDY_BUDGET = "RUN018", Warning, "Stopped at a study budget (`[run.limits] study_cell_hours`, `study_gpu_hours`, `study_output`).";
    RUN_STUDY_SPENT = "RUN019", Error, "A study budget is already spent by the earlier runs of the study (`study_budget.jsonl`): the run does not start.";
    RUN_STUDY_ESTIMATE = "RUN020", Warning, "The estimate of the run (D81) does not fit into what is left of a study budget.";
    RUN_LARGE_BUDGET = "RUN021", Warning, "A steady iteration budget above 10 000 iterations: a steady case needs hundreds, at most a few thousand; look at the run after 2000 to 3000 iterations instead.";
    // the live control port (L19)
    RUN_CONTROL_STOP = "RUN022", Note, "Stopped through the live control port (`run.stop`): restart file, final output, exit code 3 (L19).";
    RUN_CONTROL_SET = "RUN023", Note, "A setting changed through the live control port (`run.set`): key, old and new value, with the equivalent `[[schedule]]` entry (L19).";
    RUN_CONTROL_REJECTED = "RUN024", Warning, "A setting asked for through the live control port that cannot be applied (not valid for the case at that point); the run goes on with the settings it had.";
    RUN_REREAD = "RUN025", Note, "A setting changed by re-reading the case file (`.read_toml_N`, `[run] reread_every`): key, old and new value (D40, D214).";
    RUN_TABLE_UNKNOWN = "RUN026", Error, "A `rows` request of the live control port names a table the run does not write (`tables` lists them): the name is the file name without `.csv`, such as `residuals` or `monitors` (D425).";
    // the start from a run on another mesh (step 33, stage AS9b, D456)
    RUN_START_FROM = "RUN027", Error, "`[initial.from]` cannot be used: a file is missing or of another kind, the fields file lacks a field the case needs, the transfer file is for other meshes (cell counts), its overlaps do not close against the two meshes within `closure`, or the case is transient, restarts, runs on ranks or starts from potential flow; the message names which.";
    RUN_START_MAPPED = "RUN028", Note, "The case starts from the fields of a run on another mesh (`[initial.from]`), handed over by the conservative overlap transfer: the closure of the overlaps (the largest share of a cell that the other mesh does not cover) and the cells whose gradient the limiter cut.";
    // where the wall time goes
    RUN_SLOW = "RUN029", Note, "An iteration or step took much longer than the ones before: the phase that took the time and the likely reason.";
    RUN_NO_TIMING = "RUN030", Error, "The directory holds no run time analysis (`timing.json`): not the output directory of a flow run, or one of a version before the analysis existed.";
    // the causes of a divergence (D63)
    DIV_TIME_STEP = "DIV001", Note, "Divergence cause: the Courant number near the failing cells is large; reduce the time step.";
    DIV_RELAXATION = "DIV002", Note, "Divergence cause: under-relaxation factors too large for the case.";
    DIV_CELL_QUALITY = "DIV003", Note, "Divergence cause: poor cells (skewness, non-orthogonality, volume ratio) at the failing cells.";
    DIV_BOUNDARY = "DIV004", Note, "Divergence cause: a boundary condition next to the failing cells.";
    DIV_INITIAL_STATE = "DIV005", Note, "Divergence cause: the run failed within its first steps or iterations, from the initial state.";
    DIV_LINEAR_SOLVER = "DIV006", Note, "Divergence cause: a linear solve that stopped at its iteration limit.";
    DIV_SIMPLEC = "DIV007", Note, "Divergence cause: SIMPLEC with a pressure equation that the linear solver cannot solve; SIMPLE has the better conditioned equation.";
    // the conservation ledger (D88, D89, D90)
    BAL_MASS_STEP = "BAL001", Warning, "A relative mass imbalance of a step or iteration above `[balance] tolerance_step` (D89).";
    BAL_MASS_RUN = "BAL002", Warning, "A relative mass imbalance over the run above `[balance] tolerance_run` (D89).";
    BAL_NEGATIVE_DISSIPATION = "BAL003", Warning, "A numerical dissipation of kinetic energy below `[balance] tolerance_energy`: the discretisation adds energy (D90).";
    BAL_FIRST_LAW = "BAL004", Warning, "The first-law balance of the domain or of a region (E_in − E_out + E_source + E_work − dE/dt, less the numerical dissipation of kinetic energy, which BAL003 checks) above `[balance] tolerance_energy` relative to its largest term: an energy that the ledger does not account for.";
    // statistics of transient runs (D71)
    STAT_WINDOW = "STAT001", Warning, "The averaging window of a statistic of `[output.statistics]` is too short: the batch means are correlated (lag-1 autocorrelation above 0.3), so the confidence interval of the mean is too narrow; run longer or use fewer batches (D71).";
    // limitations of a run (D199): never a failure, the exit code stays
    LIM_GRADE = "LIM001", Note, "A feature in use is graded partial or unverified on the verification status page (docs/verification/status.md); the message names its first gap.";
    LIM_RANGE = "LIM002", Note, "A feature in use ran outside its validated range (first-cell y⁺, Reynolds, Prandtl or Courant number, skewness), as `range` of docs/verification/features.toml gives it.";
    LIM_NOT_SETTLED = "LIM003", Note, "A steady solve that stopped before its tolerance (iteration limit): the result may still change with more iterations.";
    LIM_ONE_MESH = "LIM004", Note, "One mesh only: the discretisation uncertainty is not estimated (a level sweep gives the GCI, D67).";
    LIM_DEVICE = "LIM005", Note, "The GPU backend ran on a device that is not in the list of verified devices (Tesla T4 so far).";
    LIM_ACCELERATED = "LIM007", Note, "A transient conjugate run with thermal acceleration of its solids (D213): the history before `physical_from` is not physical (the solids' time ran faster, their swing was too large); the end state and later cycle means are.";
    LIM_OPERATORS = "LIM008", Note, "An operator a feature in use needs is not exact on some cells (MESH005, MESH006, D236): the feature does not converge with the mesh there.";
    LIM_CYCLE = "LIM009", Note, "A cycle-averaged conjugate run (D204): the solids carry the steady temperatures of the cycle-mean heat transfer (with `solid = \"transient\"` a history under it, marched in large steps), and each fluid phase ran with the wall temperatures held: the swing of the wall temperature over a cycle is in the result only as the estimate of `skin` or from `resolved_cycles`.";
    LIM_FROZEN = "LIM010", Note, "A frozen-flow run (D118): the flow was held during the march, so its history is that of the settled flow at the temperatures of the last freeze or refresh; exact for a flow that does not depend on the temperature.";
    LIM_CUT_WALL = "LIM011", Note, "Wall functions on the walls of cut bodies (L13 stage 2c, D229): the first-cell distance is the exact distance of each cut or merged cell to the body, so the first-cell y⁺ varies with the cut fraction from cell to cell along the wall; the message gives the smallest, mean and largest y⁺ of every body (the map is the `y_plus` of the wall output).";
    LIM_SUBGRID_INTERFACE = "LIM012", Note, "A large-eddy simulation of two fluids (`[les]` with `[vof]`, step 38, LM3) leaves out terms of the filtered equations at the interface: the message names each one, the subgrid flux of the volume fraction and the subgrid surface tension where `[les.interface]` does not model them, and always the subgrid correlation of the velocity with the time derivative of the momentum and the subgrid part of the viscous stress where the viscosity jumps, which have no model.";
    LIM_REMEDIATION = "LIM006", Note, "Automatic mesh remediation (D50, MESH002) changed the schemes on poor faces: first order there.";
    // the tool registry (D196)
    TOOL_UNKNOWN = "TOOL001", Error, "A tool id that the registry does not have (with the nearest id as a hint); `foehn commands` lists them.";
    TOOL_INPUT = "TOOL002", Error, "A tool input that does not match the input schema of the tool (unknown field, wrong type, missing field).";
    TOOL_JOURNAL = "TOOL003", Warning, "The journal of tool calls (D197) could not be written: the calls run, but the journal misses them.";
    TOOL_SCRIPT = "TOOL004", Error, "A script to replay (`foehn run --script`) that cannot be read: not a file of JSON lines, or without calls.";
    TOOL_REPLAY_DIFFERS = "TOOL005", Warning, "A replayed call (`foehn run --script`) that ended with another status or exit code than in its record; the replay stops there unless `--keep-going`.";
    TOOL_SERIES = "TOOL006", Error, "A series of `result.page` that the run directory does not have, or a cursor that does not belong to it; the call without `series` lists the series.";
    // model-correction fields (D104)
    COR_INVALID = "COR001", Error, "A model-correction field (`[corrections]`, D104) that cannot be used: a correction of the turbulence equations in a laminar case, `omega` with a k-ε model or `epsilon` with a k-ω model, β < 0, a file without the correction fields or with another number of cells than the mesh, or the same correction given twice.";
    DATA_EXPORT = "DATA001", Error, "A training-data export (`post.dataset`, D106) that cannot be written: the fields file cannot be read, a field asked for is not in it, its fields do not match the cells of the mesh, or the run has no fields file.";
    // the stepping API of flow sessions (D105)
    SES_UNSUPPORTED = "SES001", Error, "A case that a flow session (`session.open`, D105) does not hold yet: a level or time-step sweep, MPI ranks, solid regions, a spray, chemistry, radiation, two-phase models, a moving or sliding mesh, a schedule, an analytic solution, a restart file or an adaptive time step; `flow.run` runs it.";
    SES_UNKNOWN = "SES002", Error, "A flow session id that is not open in this process (closed, never opened, or opened on another thread); `session.list` lists the open ones.";
    SES_FIELD = "SES003", Error, "A field of a flow session that does not exist, cannot be set (cell geometry, ν_t), has the wrong number of values (one per cell) or a value that is not finite or out of range.";
    SES_SNAPSHOT = "SES004", Error, "A snapshot of a flow session that does not exist; `session.info` lists the snapshots.";
    // the discrete adjoint (L17)
    ADJ_UNSUPPORTED = "ADJ001", Error, "A run that the adjoint (`adjoint.solve`, L17) does not cover yet: time steps, several ranks, turbulence, energy or scalars, a variable density, two phases, periodic boundaries, convective outlets, rotating zones, porous regions, sources, buoyancy, a moving mesh, or a limiter without a smooth derivative.";
    ADJ_OBJECTIVE = "ADJ002", Error, "An objective of `[adjoint]` that is no monitor of the case, or a monitor without a smooth derivative (`min`, `max`, a heat flow).";
    ADJ_PARAMETER = "ADJ003", Error, "A parameter of `[adjoint]` that is not a number in the case file, or that changes the mesh, a boundary kind or the scheme (the derivative by the shape is a later stage).";
    ADJ_STATE = "ADJ004", Error, "The flow under the adjoint is not a solution of the steady equations: the solver stopped above its tolerance and Newton's method did not bring the residual down. A flow that is not steady has no steady derivative.";
    ADJ_LINEAR = "ADJ005", Warning, "The linear solve of the adjoint stopped at `[adjoint] max_iterations` above its tolerance; the derivatives carry an error of about that size.";
    // the MCP server and the approvals of agent calls (L18, D198)
    MCP_ROOTS = "MCP001", Error, "`foehn mcp` started without `--read-root` and `--write-root`, or with an action table (`--policy`) inside a write root, where a tool could rewrite it.";
    MCP_LIMITS = "MCP002", Error, "A run started through MCP without `[run.limits] max_wall_time` and `max_output`; the fix sets them with `set`.";
    MCP_REFUSED = "MCP003", Error, "A call that the action table of the project (`foehn-mcp.toml`) refuses: start a run, exceed the estimate caps, write outside the write roots, overwrite results, publish.";
    MCP_DECLINED = "MCP004", Error, "A call that the person declined when the server asked for approval.";
    TOOL_CONTROL = "TOOL007", Error, "A request to the live control port of a run (`run.status`, `run.stop`, `run.set`) that cannot be made or is refused: no run listens in the directory, the token is wrong, or the setting cannot be changed during a run (L19).";
    TOOL_SETTINGS = "TOOL008", Error, "A settings search (`study.settings`, D566) that cannot start: no budget of `evaluations`, a setting that is not a case key or has no other value, objectives without a cost, no quantity to judge the answer by, or a reference or baseline run that does not run to its end.";
    TOOL_DESIGNS = "TOOL009", Error, "Designs that `study.propose` cannot go on from: no parameter or objective, a name given twice, bounds the wrong way round, too many parameters, or an evaluated design outside the bounds or without a finite objective.";
    MCP_CANNOT_ASK = "MCP005", Error, "A call that needs the person's approval (`ask`), from a host that cannot ask (no MCP elicitation); the person allows it in `foehn-mcp.toml` or uses a host that asks.";
    MCP_POLICY = "MCP006", Error, "The action table `foehn-mcp.toml` cannot be read or written: not TOML, an unknown action kind or setting.";
    // the structural solver (L53, crate foehncraft-structure)
    STR_CASE = "STR001", Error, "A structural case or model that is not valid: an unknown key or a wrong value, a point that is not a node, a beam without length, a missing material or section, non-positive properties.";
    STR_SINGULAR = "STR002", Error, "The stiffness of a structural case is singular: the structure can move freely (a missing support or clamp, or a mechanism); the message names the first free unknown. For the modes of a free structure give a negative `shift`.";
    STR_MODES = "STR003", Warning, "A modal analysis may have missed modes: the Sturm count (the inertia of K − σM) finds more eigenvalues in the range than Lanczos returned, or Lanczos stopped above its tolerance.";
    STR_FIT = "STR004", Error, "The clamp fit (D290) cannot reach the measured frequency: it lies at or above the frequency of the rigidly clamped model (the model is too soft), or the mode does not depend on the spring.";
    STR_MARCH = "STR005", Error, "The march of a solidifying part (`[solidification]`, step 41) did not converge in a step: the out-of-balance forces stayed above `tolerance`, or the iterative solver stopped. Take more steps (`steps_per_file`, `cool_steps`), check that the supports hold the solid that is there, or give the material some `hardening`.";
    STR_NONLINEAR = "STR006", Error, "A large-deflection solve of the structural solver (`[analysis] large_deflection`, step 41) did not converge in a load step. Take more `load_steps`, check the supports and the size of the loads; a part loaded past its buckling load needs an `imperfection` to leave its plane.";
    STR_BUCKLING = "STR007", Error, "A buckling analysis of the structural solver (`[analysis] buckling`, step 41) found no factor: the loads compress nothing (tension stiffens the part), there is no load, or the eigenvalue iteration broke down.";
    // smoothed particle hydrodynamics (L56, crate foehncraft-sph)
    SPH_CASE = "SPH001", Error, "A particle case (L56) that is not valid: an unknown key or a wrong value, a shape without size, a surface file that cannot be read or is not closed, nothing that moves and no `max_speed`.";
    SPH_FILL = "SPH002", Error, "The start of a particle case cannot be built: no particle fits into the fills at this `spacing`, there are more particles than the lists can number (2²⁷), or the `domain` has too many search cells.";
    SPH_DIVERGED = "SPH003", Error, "A particle run stopped: a particle became faster than the speed of sound of the run (ten times `max_speed`), or none is left in the domain. Give the largest speed you expect as `sph.max_speed`, or a smaller `time.courant`.";
    SPH_LOST = "SPH004", Warning, "Particles left the domain of a particle run and were removed: a wall has a hole or is thinner than the kernel, liquid flies over an open tank, or the `domain` is too small.";
    SPH_DEVICE = "SPH005", Error, "The GPU of a particle run (`run.backend`) is missing or failed: this foehn is built without the backend, there is no such GPU or driver, the kernel module is not built, or the GPU memory is full.";
    SPH_RESTART = "SPH006", Error, "The restart file of a particle run cannot be read or written, or belongs to another case: spacing, kernel, density, walls and `max_speed` must be those of the run that wrote it.";
    SPH_COUPLING = "SPH007", Error, "Particles in a flow (`[sph]` of a volume-of-fluid case) that cannot be coupled: a key is missing or wrong, liquid or gravity of the two cases differ, a side of the zone is too near to the edge of the mesh, or the case has a model that does not go with them.";
    SPH_SLIP = "SPH008", Error, "Wall slip of the particles (`[wall.slip]`) that is not valid: a friction below 0, or beside what it does not go with yet (several fluids, `[[refine]]`, `[[nozzle]]`, `[energy]`, a turbulence model, wall functions, an explicit viscous step, a liquid without viscosity).";
    // pouring (step 42, `pour.plan`, `pour.run` and `pour.report`)
    POUR_FILE = "POUR001", Error, "A pour file (step 42) that is not valid or that the chosen solver cannot take: an unknown key or a wrong value, a nozzle without a material, for the volume of fluid also several materials; or a run of it that is not there or stopped.";
    BOD_CASE = "BOD001", Error, "A body moved by forces (RV1, `[[bodies]]`) that is not valid: an unknown or missing key, a spring element with keys of another type, a spring law that names an element not defined or uses one twice, a damper, friction or expression inside a series stack, a table whose force decreases, a stop below the seat, or a restart file of other bodies.";
    CIR_CASE = "CIR001", Error, "A circuit case (SF7b) that is not valid: an unknown key or a wrong value, a tube to a node that does not exist, a circuit without a pressure or drum node, a drum above the critical pressure, a CHF table that is not complete.";
    CIR_CONVERGENCE = "CIR002", Error, "The Newton solve of a circuit did not converge or stalled: give start flows (`start_flow`) near the expected ones, check that every part of the circuit reaches a pressure or drum node, and that the flow can carry the heat.";
    CIR_RANGE = "CIR003", Warning, "A state of a circuit left the range of the IAPWS-IF97 properties (the pressure fell below 1 kPa, or the enthalpy of a tube reached 4.1 MJ/kg): too much flow for the pressure level, or too little flow for the heat.";
    CIR_CHF = "CIR004", Warning, "The critical heat flux ratio q_CHF/q of a tube segment is below the margin of the case (`chf_margin`, default 1.3); below 1 the wall is beyond the CHF and its temperature is that of vapour convection (Dougall-Rohsenow).";
    CIR_COUPLING = "CIR005", Error, "A `[circuits]` table (SF7c) that is not valid: no energy equation, a transient case (SF18), a boundary that is not a wall or carries its own energy table, a tube that is not in the circuit file, a tube axis that does not span the faces of its boundary.";
    CIR_NOT_COUPLED = "CIR006", Warning, "The water and steam circuit behind the walls (SF7c) is not converged with the flow: the coupling residual is above `[circuits] tolerance` at the end, or a circuit solve failed during the run and the water side of the solve before was kept.";
    // anything else
    GENERAL = "GEN001", Error, "An error without a more specific code.";
}

/// A call refused before it ran (an unknown tool, a bad input, a refusal or
/// a declined approval of the MCP server): a replay skips it (D197).
pub fn refused_before_run(code: &str) -> bool {
    matches!(
        code,
        "TOOL001" | "TOOL002" | "MCP002" | "MCP003" | "MCP004" | "MCP005"
    )
}

/// The registry entry of a code.
pub fn info(code: &str) -> Option<&'static CodeInfo> {
    CODES.iter().find(|c| c.code == code)
}

/// A fix: case keys and the values that resolve the finding, as
/// `--set key=value` arguments.
#[derive(Debug, Clone, PartialEq, Serialize, schemars::JsonSchema)]
pub struct Fix {
    /// `key=value` (TOML values), in order.
    pub set: Vec<String>,
}

/// One finding.
#[derive(Debug, Clone, PartialEq, Serialize, schemars::JsonSchema)]
pub struct Diagnostic {
    /// Code of [`CODES`].
    pub code: &'static str,
    /// Severity.
    pub severity: Severity,
    /// Key path in the case file (`fluid.density`), if one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub key: Option<String>,
    /// Boundary (boundary) it concerns, if one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub boundary: Option<String>,
    /// Line and column in the case file (1-based), if known.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub location: Option<[usize; 2]>,
    /// What is wrong and what to change.
    pub message: String,
    /// A fix that `--set` can apply.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fix: Option<Fix>,
}

impl Diagnostic {
    /// A diagnostic with the usual severity of `code`.
    pub fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            severity: info(code).map_or(Severity::Error, |i| i.severity),
            key: None,
            boundary: None,
            location: None,
            message: message.into(),
            fix: None,
        }
    }

    /// With the key path.
    pub fn key(mut self, k: impl Into<String>) -> Self {
        self.key = Some(k.into());
        self
    }

    /// With the boundary.
    pub fn boundary(mut self, b: impl Into<String>) -> Self {
        self.boundary = Some(b.into());
        self
    }

    /// With another severity.
    pub fn severity(mut self, s: Severity) -> Self {
        self.severity = s;
        self
    }

    /// With a fix.
    pub fn fix<S: Into<String>>(mut self, set: impl IntoIterator<Item = S>) -> Self {
        self.fix = Some(Fix {
            set: set.into_iter().map(Into::into).collect(),
        });
        self
    }
}

impl fmt::Display for Diagnostic {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for Diagnostic {}

/// An error that carries `d`.
pub fn err(d: Diagnostic) -> anyhow::Error {
    anyhow::Error::new(d)
}

/// Fails with `code` and `message` (and the key path) unless `cond`.
pub fn ensure(
    cond: bool,
    code: &'static str,
    key: &str,
    message: impl FnOnce() -> String,
) -> anyhow::Result<()> {
    if cond {
        Ok(())
    } else {
        let mut d = Diagnostic::new(code, message());
        if !key.is_empty() {
            d = d.key(key);
        }
        Err(err(d))
    }
}

/// The key path that a validation message names: `[time] max_cfl must …`
/// gives `time.max_cfl`, `[time] needs …` gives `time`.
pub fn key_of(message: &str) -> Option<String> {
    let rest = message.strip_prefix('[')?;
    let (section, rest) = rest.split_once(']')?;
    let word: String = rest
        .trim_start()
        .chars()
        .take_while(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || *c == '_')
        .collect();
    let after = rest.trim_start()[word.len()..].chars().next();
    let is_key = !word.is_empty()
        && ![
            "needs",
            "need",
            "is",
            "has",
            "takes",
            "benchmark",
            "reference",
        ]
        .contains(&word.as_str())
        && matches!(after, None | Some(' ' | ',' | ':'));
    Some(if is_key {
        format!("{section}.{word}")
    } else {
        section.to_string()
    })
}

/// Fails with `code`, the message and the key path it names (see
/// [`key_of`]) unless `cond`.
pub fn check(
    cond: bool,
    code: &'static str,
    message: impl FnOnce() -> String,
) -> anyhow::Result<()> {
    check_fix(cond, code, &[], message)
}

/// As [`check`], with a fix (`key=value` for `--set`).
pub fn check_fix(
    cond: bool,
    code: &'static str,
    fix: &[&str],
    message: impl FnOnce() -> String,
) -> anyhow::Result<()> {
    if cond {
        return Ok(());
    }
    let m = message();
    let mut d = Diagnostic::new(code, m.clone());
    d.key = key_of(&m);
    if !fix.is_empty() {
        d = d.fix(fix.iter().copied());
    }
    Err(err(d))
}

/// `need!(cond, CODE, "format", args…)`: [`check`] with a formatted
/// message and `?`.
#[macro_export]
macro_rules! need {
    ($cond:expr, $code:ident, $($fmt:tt)+) => {
        $crate::diag::check($cond, $crate::diag::$code, || format!($($fmt)+))?
    };
}

/// The diagnostic of an error: the first one in its chain, with the full
/// message of the chain (context included). An error without one gets its
/// code from what failed (D202): a mesh file that cannot be read `MESH003`,
/// a `[mesh.refine]` table that cannot be used `MESH007`, a TOML error of a case file `CASE001`, `CASE002`, `CASE003` or `CASE009`
/// (the readers of the mesh, scalar, Poisson and benchmark cases), a file
/// that cannot be read `CASE006`; `GEN001` otherwise.
pub fn of_error(e: &anyhow::Error) -> Diagnostic {
    let msg = format!("{e:#}");
    let mut d = e
        .chain()
        .find_map(|c| c.downcast_ref::<Diagnostic>())
        .cloned()
        .or_else(|| {
            e.chain()
                .any(|c| c.is::<foehncraft_mesh::case::ReadError>())
                .then(|| Diagnostic::new(MESH_READ, ""))
        })
        .or_else(|| {
            e.chain()
                .any(|c| c.is::<foehncraft_mesh::adapt::RefineError>())
                .then(|| Diagnostic::new(MESH_REFINE, ""))
        })
        .or_else(|| {
            e.chain()
                .find_map(|c| c.downcast_ref::<toml::de::Error>())
                .map(|t| crate::case::toml_diagnostic("", t))
        })
        .or_else(|| {
            e.chain()
                .any(|c| c.is::<std::io::Error>())
                .then(|| Diagnostic::new(CASE_FILE, ""))
        })
        .unwrap_or_else(|| Diagnostic::new(GENERAL, ""));
    d.message = msg;
    d
}

/// An error of a case reader (flow, mesh, scalar, Poisson and benchmark
/// cases) with its diagnostic (D202): the one of [`of_error`], or
/// `CASE010` when that finds no specific code. The message is that of the
/// whole chain, as before.
pub fn case_error(e: anyhow::Error) -> anyhow::Error {
    let mut d = of_error(&e);
    if d.code == GENERAL {
        d.code = CASE_REFUSED;
        d.severity = Severity::Error;
        if d.key.is_none() {
            d.key = key_of(&d.message);
        }
    }
    err(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_are_unique_and_well_formed() {
        let mut seen = std::collections::BTreeSet::new();
        for c in CODES {
            assert!(seen.insert(c.code), "{} twice", c.code);
            let (p, n) = c
                .code
                .split_at(c.code.find(|ch: char| ch.is_ascii_digit()).unwrap());
            assert!(
                [
                    "CASE", "SCHED", "BC", "SCAL", "RUN", "GEN", "DIV", "BAL", "EXPR", "MAT",
                    "REG", "MESH", "TURB", "MRF", "SLD", "ROT", "STAT", "ENE", "THM", "CHT",
                    "TOOL", "LIM", "MCP", "ACC", "CYC", "BUO", "FRZ", "PRS", "SPR", "DAT", "POR",
                    "IMM", "SPE", "CHM", "STR", "MOV", "CIR", "VOF", "TWF", "RAD", "COR", "DATA",
                    "SES", "SLP", "FOG", "ENG", "CMP", "MON", "FUE", "SRC", "CAV", "LES", "BOD",
                    "SPH", "MEL", "NOZ", "EXC", "NUC", "RHE", "PVT", "CRY", "MLD", "FIB", "CUR",
                    "FOM", "POUR",
                ]
                .contains(&p)
                    || p == "ADJ",
                "{}",
                c.code
            );
            assert_eq!(n.len(), 3, "{}", c.code);
        }
    }

    #[test]
    fn interfaces_doc_lists_every_code() {
        let doc = include_str!("../../../docs/interfaces.md");
        for c in CODES {
            let row = format!("| `{}` | {} | {} |", c.code, c.severity.name(), c.title);
            assert!(
                doc.contains(&row),
                "docs/interfaces.md lacks the row\n{row}"
            );
        }
    }

    #[test]
    fn keys_from_messages() {
        assert_eq!(
            key_of("[time] max_cfl must be > 0").as_deref(),
            Some("time.max_cfl")
        );
        assert_eq!(
            key_of("[time] needs `end_time` or `steps`").as_deref(),
            Some("time")
        );
        assert_eq!(
            key_of("[output.coefficients] velocity and area must be > 0").as_deref(),
            Some("output.coefficients.velocity")
        );
        assert_eq!(key_of("density must be > 0"), None);
    }

    #[test]
    fn diagnostics_travel_inside_errors() {
        let e = err(Diagnostic::new(CASE_RANGE, "density must be > 0").key("fluid.density"));
        let e = e.context("in case file a.toml");
        let d = of_error(&e);
        assert_eq!(d.code, "CASE004");
        assert_eq!(d.key.as_deref(), Some("fluid.density"));
        assert_eq!(d.message, "in case file a.toml: density must be > 0");
        assert_eq!(of_error(&anyhow::anyhow!("x")).code, "GEN001");
    }
}
