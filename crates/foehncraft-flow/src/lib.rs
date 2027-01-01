//! The incompressible flow solver of Foehncraft: steady laminar flow with the
//! SIMPLEC algorithm (stage 4) and transient flow with a PISO-type
//! algorithm (stage 5), with the Rhie–Chow interpolation on polyhedral
//! meshes, on the CPU or an NVIDIA GPU.
//!
//! - [`bc`]: boundary conditions (D29) and the check of their combination
//!   with guidance (D30);
//! - [`simplec`]: the outer iterations (D19, D27);
//! - [`analytic`]: exact solutions and reference data (Couette, Poiseuille,
//!   Ghia et al.);
//! - [`case`]: the `foehn flow` case file with validation (D39), the run
//!   with the log and CSV output (D43) and the verification checks;
//! - [`device`]: the devices of the flow loop (CPU, CUDA);
//! - [`transient`]: the time step (D28): BDF1, BDF2, Crank–Nicolson,
//!   PISO correctors, outer iterations;
//! - [`unsteady`]: the transient case driver with the adaptive time step;
//! - [`restart`]: restart files (D42);
//! - [`checkpoint`]: binomial checkpointing of transient runs for the
//!   reverse sweep of an adjoint (D59);
//! - [`control`]: control files and re-reading the case file (D40);
//! - [`derived`]: derived fields such as vorticity, Q, λ₂ and the wall
//!   shear stress, at write time and after the run (D72);
//! - [`expr`]: expressions of space and time for boundary values, the body
//!   force and the viscosity, checked and compiled when the case is read
//!   (D53);
//! - [`materials`]: the material database, case materials and regions, and
//!   the resolved property program of density and viscosity (D94–D102,
//!   D112);
//! - [`monitor`]: probes, force coefficients, histories, benchmarks (D43);
//! - [`plot`]: small SVG charts of the reports.

pub mod acceleration;
pub mod adjoint;
#[cfg(test)]
mod adjoint_tests;
pub mod analytic;
pub mod aposteriori;
pub mod apriori;
pub mod balance;
pub mod banner_art;
pub mod bc;
pub mod bed;
pub mod budget;
pub mod bundle;
pub mod bundle_example;
pub mod buoyancy;
pub mod case;
pub mod casting;
#[cfg(feature = "hdf5")]
mod chamber_example;
pub mod checkpoint;
pub mod chemistry;
pub mod cht;
pub mod compressible;
pub mod conduction;
pub mod console;
pub mod control;
pub mod corrections;
pub mod coupled;
pub mod crank;
pub mod crystallisation;
pub mod csvhead;
pub mod cure;
pub mod cycle;
pub mod dataset;
pub mod datum;
pub mod density;
pub mod derived;
pub mod device;
pub mod diag;
pub mod divergence;
pub mod energy;
pub mod engine;
pub mod engine_estimate;
pub mod engine_report;
pub mod exchanger;
pub mod explicit;
pub mod expr;
pub mod fibres;
pub mod first_law;
pub mod fixed_valve_example;
pub mod fluids;
pub mod foam;
pub mod fog;
pub mod fog_drift;
pub mod frame;
pub mod frozen;
pub mod fsi;
pub mod fuel;
pub mod gate_example;
pub mod handover;
pub mod homogeneous;
mod hostloop;
pub mod immersed;
pub mod infusion;
pub mod layer_height;
pub mod les;
pub mod les_interface;
pub mod les_wall;
pub mod limitations;
pub mod limiter;
pub mod live;
pub mod local_step;
pub mod logblocks;
pub mod logcols;
pub mod materials;
pub mod melt_pool;
pub mod melting;
pub(crate) mod melting_front;
pub(crate) mod mixture_gas;
pub mod moisture;
pub mod monitor;
pub mod monitors;
pub mod motion;
pub mod motion_device;
pub mod mould;
mod nearest;
pub mod nozzle;
pub mod nuclei;
pub mod operators;
pub mod phase;
pub mod plenum;
pub mod plot;
pub mod porous;
pub mod porous_energy;
pub mod pour_nozzles;
pub mod pressure_values;
pub mod pvt;
pub mod radiation;
pub mod ranks;
pub mod real_gas;
pub mod replay;
pub mod residual;
pub mod restart;
pub mod rheology;
pub mod rk;
pub mod rotor;
pub mod run_timing;
pub mod scalar;
pub mod schedule;
pub mod schema;
pub mod seals;
pub mod segregation;
pub mod series;
pub mod session;
pub mod simplec;
pub mod sliding;
pub mod slip;
pub mod sources;
pub mod species;
pub mod sph;
pub mod spray;
pub mod spray_steady;
pub mod start;
pub mod start_from;
pub mod statistics;
pub mod steam;
pub mod strand;
pub mod synthetic;
pub mod topology;
pub mod transient;
pub mod turbulence;
pub mod twofluid;
pub mod uncertainty;
pub mod unsteady;
pub mod valve;
pub mod valve_block;
pub mod valve_example;
pub mod vof;
pub mod water_walls;
pub mod wedge_swirl;
