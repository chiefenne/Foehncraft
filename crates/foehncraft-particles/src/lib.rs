//! Lagrangian parcels of the sprays (L12, version 1, D240 to D246).
//!
//! - [`batch`]: the parcel step for a batch of parcels, the CPU backends of the
//!   kernel that also runs on the GPU (D245);
//! - [`config`]: the `[spray]` table and its `include` file;
//! - [`equilibrium`]: the high-pressure phase equilibrium at the droplet
//!   surface, tabulated over the droplet temperature (Spray A, SA1, D311);
//! - [`device`]: injector and nozzle devices, their frames and holes
//!   (D340 to D342);
//! - [`datum`]: the datums of the sprays, the crossing records and the
//!   droplet statistics from moment sums (SP1b, D262 to D265);
//! - [`sizes`]: the droplet size distributions of the injectors (D242);
//! - [`spray`]: the parcels in structure-of-arrays form, the injectors,
//!   the tracking of each parcel through the polyhedral mesh (face walk of
//!   Macpherson, Nordin and Weller 2009, `foehncraft_mesh::locate`) with
//!   the exact drag relaxation of `foehncraft_kernels::particle`, the
//!   walls, the tallies, the state for a restart and the VTKHDF output.
//!
//! - [`collision`]: the collisions of the drops (NTC sampling with the
//!   outcomes of O'Rourke, D331);
//! - [`coupling`]: the records, the sorted per-cell sums and the books of
//!   the two-way coupling (SP2, D247 to D252);
//! - [`spreading`]: the exchange over a sphere of fixed radius (Spray A,
//!   SA4 part 2, D316);
//! - [`dense`]: dense gas-solid flow, the stress of the particles near close
//!   packing and their collisions (sugar drying, variant B).
//!
//! - [`nuclei`]: the nuclei of cavitation as bubble parcels whose radius
//!   follows Keller and Miksis (step 36, stage CV7).
//!
//! One-way coupling by default; `[spray.coupling] mode = "two-way"` makes
//! the drag a source of the gas momentum (SP2). One process: parcel
//! migration between ranks is SP3.

pub mod batch;
pub mod collision;
pub mod config;
pub mod coupling;
pub mod datum;
pub mod dense;
pub mod device;
pub mod equilibrium;
pub mod nozzle;
pub mod nuclei;
pub mod sizes;
pub mod spray;
pub mod spreading;

pub use config::{
    BoundaryMode, Breakup, BreakupModel, Collision, CollisionModel, Coupling, CouplingMode,
    DenseDrag, DenseFlow, DenseTransfer, Dispersion, DragLaw, Ecn, Equilibrium, Evaporation,
    EvaporationModel, Fill, Film, FilmFluid, Injector, Liquid, LiquidVolume, Passes, PassesName,
    Penetration, PengRobinson, Sample, Samples, Saturation, SprayBoundary, SpraySection, Steady,
    Tracker, TurbulenceCoupling,
};
pub use coupling::{CellSources, Delta, Record, StepBooks, limiter_factor};
pub use datum::{Bound, Datum, DatumTally, HistSpec, Moments, Shape, Stats, Surface, Volume};
pub use dense::DenseStep;
pub use device::{Device, Frame, Geometry, Hole, Pattern, PlacedHole};
pub use equilibrium::{
    SurfacePoint, SurfaceTable, TableEnd, fit_mathias_copeman, ideal_gas_species,
    siebers_liquid_length,
};
pub use sizes::SizeDistribution;
pub use spray::{
    BoundaryRule, BreakupState, Eddy, Env, FOG_INJECTOR, FogBooks, FogDrops, Gas, GasState,
    InjectorStats, MAX_EDDIES_PER_STEP, MirrorPlane, MomentumFlows, Parcels, Pass, Runaway, Spray,
    StreamBooks, StreamPass, Streams, Tally, Vapour, Wet, WetBook, fog_parcel, injector_stats,
    injector_stats_mirrored, moments_of,
};
pub use spreading::{SpreadGas, Spreading};
