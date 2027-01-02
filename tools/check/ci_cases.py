"""Runs one set of the case catalogue the way CI does (R5: each case checks
its own results and exits non-zero on failure).

    python -m tools.check.ci_cases SET [FOEHN]   run the set; FOEHN defaults to target/release/foehn
    python -m tools.check.ci_cases --check       every flow case file is in exactly one Linux pool;
                                                 prints the minutes of each CI part
    python -m tools.check.ci_cases --list SET    print the commands and case files of the set
    python -m tools.check.ci_cases --record-times FILE...
                                                 update tools/check/ci_case_times.json from CI logs
                                                 or the ci_case_times-<part>.json files of a run

Pools (every flow case is in exactly one of `linux` and `long`) and the CI
jobs they are dealt over:
  linux    mesh, scalar, poisson, the flows and the chemistry flamelets,
           reactors and comparisons: every pull request, as the parts
           linux-1, linux-2, linux-3 (about 31 minutes each, 2026-12-19)
  long     the long and the reacting flows, the flamelet tables first:
           main, nightly and full-ci, as long-1 to long-4 (about 70 minutes
           each, 2026-12-19)
  quick    macOS and Windows: mesh, scalar, poisson and the quick flows

The parts are not hand-kept lists: `deal()` hands the steps of a pool out
to its parts by their measured times on the Linux runner
(tools/check/ci_case_times.json), the longest first, each to the part with
the least time so far. A step without a time counts DEFAULT_SECONDS, so a
new case goes to the lightest part. Steps that read the output of another
step of the pool (a flow reading its flamelet table) stay in one part, in
pool order. Refresh the times after cases were added or got slower:
download the logs of the case jobs (or their case-reports artifacts) and run
`--record-times` on them.

Run from the repository root. Each case writes output/<case>/.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
F = "examples/cases/flow/"

FLOW = {
    # the pull-request pool: dealt over the jobs linux-1, linux-2, linux-3
    "linux": [
        "cavity_re100", "cavity_re100_columns", "cavity_re100_energy", "cavity_re100_log_steps", "cavity_re100_schedule", "duct_run_timing", "monitors_taylor_couette", "cavity_dye_mixing", "cavity_re1000_poly3d", "couette_hex",
        "couette_mixed", "couette_poly", "couette_tet", "channel_slip", "poiseuille_table",
        "couette_derived", "couette_viscosity", "couette_transpiration", "poiseuille_water",
        "pipe_gmsh_raw", "channel_heated", "channel_sst", "channel_keps", "channel_zeta_f",
        "channel_zeta_f0", "cavity_re1000_coupled", "channel_heated_keps", "channel_heated_pr0025",
        "channel_eb", "channel_rotating_sst", "square_duct_qcr", "pipe_turbulent_sst",
        "tjunction_mixing", "diffuser_sst", "diffuser_sst_corrected", "diffuser_channel_profile",
        "ubend_sst", "ubend_channel_profile", "vane_channel",
        "porous_storage_charge", "spray_evaporation", "porous_honeycomb_channel",
        # the 3D honeycomb store (porous PM3): on 14 x 14 x 45 cells for 50 minutes (ARGS)
        "porous_storage_stack_3d",
        "backstep_validation", "spray_cooling", "cht_heated_wall_periodic_accelerated",
        # batch PR 392: moist porous beds and spray condensation
        "porous_sugar_batch_bed", "porous_sugar_silo", "spray_condensation",
        # heat pipes (step 31)
        "heat_pipe_flat_slab", "heat_pipe_flat_slab_medium", "heat_pipe_flat_slab_fine",
        "porous_equilibrium_wick_wall",
        "heat_pipe_flat_3d", "heat_pipe_flat_3d_tilted", "heat_pipe_flat_3d_dryout",
        "heat_pipe_flat_3d_boiling",
        # evaporation (L3, MP2)
        "vof_sucking",
        "cylinder_re20", "cavity_re1000", "taylor_green_cfl10", "poiseuille_tet",
        "poiseuille_hex", "poiseuille_poly", "tmr_plate_sst", "tmr_plate_keps",
        "tmr_plate_zeta_f0", "diffuser_sst_sharp", "ubend_sst_sharp", "ranks_channel_poly",
        "ranks_heated_channel_sst", "ranks_restart_channel", "ranks_run_channel",
        "ranks_run_transient_sst", "ranks_run_mrf_couette",
        "ranks_run_sliding_couette",
        "ranks_run_imprint_couette",
        "immersed_cylinder_re20", "immersed_topology_bend", "immersed_topology_bend_helmholtz", "immersed_topology_bend_obstacle", "immersed_topology_bend_mma", "immersed_topology_bend_min_volume", "immersed_topology_bend_extruded", "immersed_topology_bend_3d",
        "immersed_mms",
        "immersed_cut_cylinder_re20", "immersed_cut_cylinder_cht", "immersed_layered_sphere_array",
        "immersed_layered_cylinder_cht", "immersed_layered_contact_transient",
        "ranks_water_if97_channel",
        "channel_heated_periodic", "spray_two_way",
        # residence time and exposure scalars of a staged furnace freeboard
        # (step 35, BFB-1; 3000 iterations, about two minutes)
        "furnace_staged_freeboard_age",
        # the same freeboard burning the gas of a solid fuel with the eddy
        # dissipation model (step 35, BFB-2c; 3000 iterations, about four
        # minutes)
        "furnace_staged_reacting",
        # generic conservative volume sources (step 35, BFB-4a): two ducts
        # in seconds, and the furnace with its fuel gas released over the
        # splash zone (3000 iterations, about four minutes)
        "duct_volume_sources", "duct_volume_sources_momentum",
        "furnace_staged_bed_sources",
        # LES numerics (step 37, LES0)
        "les_taylor_green_3d_kep",
        "les_imex_channel_startup",
        # batch PR 392: fog
        "fog_humid_plume", "fog_quench_duct", "fog_nuclei_plume", "fog_pdf_plume",
        "fog_optics_duct",
        # fog that merges, settles and deposits (fog track C8)
        "fog_settling_box", "fog_merging_box", "fog_deposition_pipe",
        "species_binary_diffusion", "species_coaxial_jet", "flame_methane_air_jl4",
        "jet_flame_edm_wd2",
        # hydrogen chemistry base (stage H0)
        "flame_hydrogen_air_konnov",
        "taylor_green_error", "adjoint_residual_cavity", "adjoint_bend", "cylinder_potential", "cavity_re100_budget", "taylor_green_bdf2",
        "taylor_green_cn", "poiseuille_mixed", "cavity_re100_transient", "session_cavity_teacher", "taylor_green_space",
        "cavity_re100_poly3d", "cavity_re100_tet3d", "pipe_wedge", "poiseuille_expression",
        # swirl in axisymmetric wedges (stage H5, D469)
        "rotating_pipe_wedge", "taylor_couette_wedge", "swirling_outflow_wedge",
        # turned periodic pairs (sectors, D29)
        "taylor_couette_sector", "rotating_drum_sector",
        "taylor_green_expression", "channel_ramp", "scalar_front_bdf2", "scalar_oblique_step_mlp",
        "poiseuille_periodic", "pipe_heated_periodic",
        "pipe_rough_keps", "backstep_zeta_f0_coupled",         "pipe_heated_keps", "plate_heated_keps", "jet_pipe_profile", "taylor_couette_mrf",
        "taylor_couette_sliding", "taylor_couette_imprint", "couette_two_rotors",
        "axial_stage_uniform", "pot_solid_body", "pot_solid_body_viscous",
        "naca0012_su2_re1000", "backstep_outlet_backflow", "taylor_couette_su2_zones",
        "cavity_heated", "conduction_mms", "couette_viscous_heating", "cht_composite_wall",
        "cht_heated_wall", "cht_turbulent_channel", "cht_contact_transient",
        "cht_heated_wall_transient", "cht_orthotropic_patch", "cht_circuit_board",
        "cht_heated_wall_accelerated",         "cht_pulsating_channel_cycle", "cht_counterflow_two_fluids", "cht_two_fluids_absolute",
        "cht_laminar_gas_turbulent_water",
        "cht_triple_glazing", "cht_plate_stack", "cht_tube_fin_cell",
        "cht_two_fluids_start", "cht_channel_walls_periodic", "cht_two_fluids_periodic", "cht_concentric_pipes_periodic",
        "cht_concentric_pipes_radiation_periodic", "cht_honeycomb_channel_radiation", "cht_flue_gas_duct_fsck",
        "cht_flue_gas_channel_wsgg", "radiation_flue_gas_channel_walls", "radiation_staged_channel_local_wsgg",
        "cavity_sst_operator_check",
        "buoyancy_box_at_rest", "buoyancy_slot", "buoyancy_channel_reduced",
        "buoyancy_channel_static", "buoyancy_open_box", "buoyancy_enclosure_plume",
        "vd_heated_duct", "vd_closed_box_heating", "vd_closed_box_side_heated", "vd_mms_steady",
        "mixed_convection_channel",
        "spray_duct", "spray_datums", "spray_dispersion",
        "spray_cooling_steady", "spray_heptane_evaporation",
        # two fluids (L3, MP1); evaporation (MP2); the two-fluid columns (MP3, MP5);
        # oil and water separating with the blending of the continuous phase (MP5e)
        "vof_static_drop", "vof_stefan", "two_fluid_column", "two_fluid_column_three_phase",
        "two_fluid_oil_water_settling",
        # bubbles in water that turns with a rotating zone (CV5)
        "two_fluid_turning_box",
        # layers at rest and a sloshing surface with the face-based pressure force (D555)
        "two_fluid_oil_water_layers", "two_fluid_sloshing_layers",
        # the temperature of every phase, densities of p and T, flashing (MP5c)
        "two_fluid_heat_relaxation", "two_fluid_flashing_box", "two_fluid_expanding_column",
        # cavitation: Rayleigh-Plesset growth and the bubble number density (step 36, CV1);
        # the Delft venturi (CV2); liquid nitrogen on Hord's ogive (CV2b)
        "two_fluid_cavitation_box", "two_fluid_cavitation_orifice", "two_fluid_cavitation_venturi",
        "two_fluid_cavitation_hord_ogive",
        # liquid hydrogen on the same ogive (CV3)
        "two_fluid_cavitation_hord_ogive_hydrogen",
        # nuclei of cavitation as parcels, alone and as a hybrid with the vapour (CV7)
        "cavitation_nuclei_inception", "two_fluid_cavitation_nuclei",
        # injector nozzles that write their hand-over file, and a spray that reads one (CV4)
        "two_fluid_cavitation_winklhofer", "two_fluid_cavitation_spray_c", "two_fluid_nozzle_spray_a",
        "spray_c_handover",
        # erosion indicators of the collapsing vapour on the radial rig (CV6)
        "two_fluid_cavitation_erosion",
        "porous_darcy_block", "porous_schumann",         "motion_free_stream", "motion_piston_adiabatic", "motion_channel_ranks",
        "engine_piston_bundle", "engine_piston_expression", "engine_piston_layer_events",
        "engine_valve_cycle", "engine_valve_channel", "engine_crank_cycles", "engine_valve_blowdown",
        "steam_heated_duct", "steam_superheater_channel", "circuit_wall_slab", "circuit_evaporator_pass", "spray_multihole_device",
        # all-speed compressible flow (step 33, stages AS1 to AS4d and AS4b)
        "sound_pulse_tube", "compressible_tube_filling", "cavity_re100_compressible",
        "sound_burst_box", "gas_film_gap",
        "nozzle_shock", "nozzle_plane", "compressible_tube_mass_inflow", "sound_pulse_open_tube",
        "shock_tube_sod", "shock_tube_lax", "shock_tube_two_rarefactions", "shock_tube_strong",
        "wedge_mach2", "expansion_corner_mach2",
        # a liquid with a speed of sound, vessels behind an outlet (step 33, stage AS10b)
        "water_hammer", "plenum_resonator", "nozzle_fills_vessel",
        # the far field (step 33, stage AS10a): an airfoil at Mach 2 and a pulse in a stream
        "diamond_airfoil_mach2", "pressure_pulse_far_field", "pressure_pulse_fixed_outlets",
        "compressible_moving_mesh_free_stream", "compressible_piston_adiabatic",
        "compressible_piston_shock", "compressible_piston_expansion", "vessel_emptying_nozzle",
        # a relief plate moved by the flow (relief valve stage RV2): its first 2 of 80 ms
        "relief_valve_cold_blowdown",
        # elastic structures that the flow bends (stage MS6): the bottom of a
        # liquid layer, the flag of Turek and Hron, the reed's first 1 of 40 ms
        "fsi_liquid_beam", "fsi_flag", "fsi_reed_valve",
        # lean hydrogen burns by its flame speed (relief valve stages RV4 and
        # RV5): the closed box, its first 10 of 120 ms, and the vented
        # container, its first 5 of 250 ms (the gallery has the whole runs)
        "hydrogen_deflagration_closed_box", "hydrogen_container_relief_valve",
        # the explicit path (relief valve stage RV6): a Mach 4.8 shock and a
        # detonation in tubes (seconds), the container's first 0.3 of 12 ms (ARGS)
        "shock_tube_mach5", "detonation_tube", "hydrogen_container_detonation",
        # a flame that turns into a detonation (RV7): its first 0.5 of 30 ms (ARGS)
        "hydrogen_container_ddt",
        # the container in 3D (RV8): its first 0.05 of 30 ms (ARGS)
        "hydrogen_container_3d",
        # the relief plate on the block grid (stages BV2, BV3): the blowdown's
        # first 2 of 30 ms (it lifts, the smoother runs) and the hydrogen
        # container's first 5 of 250 ms
        "relief_valve_block_blowdown", "hydrogen_container_relief_valve_block",
        "ranks_run_wedge_mach2",
        "real_gas_shock_tube_co2", "real_gas_nozzle_co2", "real_gas_nozzle_plane_co2",
        # species and reacting flows in the all-speed form (stage AS7)
        "hydrogen_shock_tube", "hydrogen_closed_vessel", "sound_pulse_hydrogen_air", "hydrogen_air_contact",
        # turbulence in the all-speed form (stage AS8)
        "tmr_plate_sst_compressible",
    ],
    # main, nightly and full-ci: dealt over the jobs long-1 to long-4
    "long": [
        # compressible fog (fog track C10): the Barschdorff steam nozzle
        # (about 15 minutes) and the humid-air nozzle (about 10 minutes)
        "fog_steam_nozzle_barschdorff", "fog_humid_air_nozzle",
        # the settling chamber (fog track C8), about 8 minutes
        "fog_settling_chamber",
        # fog of n-heptane in a small Laval nozzle (about 8 minutes) and
        # in the reacting exhaust of a hydrogen burner (about 6 minutes; fog track C11)
        "fog_heptane_nozzle", "fog_hydrogen_exhaust",
        # cooling tower plumes (fog track C12): the meshes are made by a script, not run in CI
        "fog_tower_luenen", "fog_tower_gardanne",
        # the Taylor-Green vortex at Re 1600 with the sigma model (step 37, LES1; three minutes)
        "les_taylor_green_re1600",
        # the same vortex with the explicit Runge-Kutta step (step 37, LES7; under a minute)
        "les_taylor_green_rk3",
        # thermal mixing in a T-junction (step 37, LES8): its mesh is made by Gmsh, not run in CI
        "les_tjunction_thermal_mixing",
        "finned_tube_gap", "finned_tube_gap_unsteady", "finned_tube_gap_laminar", "finned_tube_gap_row",
        # engine flows against measurements (step 32, stage EN4)
        "engine_square_chamber", "engine_fixed_valve",
        # the measured printed heat sinks (step 30, V1): their meshes are made by Gmsh, not run in CI
        "cht_printed_heat_sink_pins", "cht_printed_heat_sink_optimised",
        # the channel LES at Re_tau 180 (step 37, LES2): its first 10 of 150 time units
        "les_channel_re180",
        # the channel at Re_tau 1000 with IDDES on SST (step 37, LES3): its first 10 of 160 time units
        "les_channel_iddes_re1000",
        # the wall-modelled channel at Re_tau 1000 (step 37, LES5): its first 10 of 160 time units
        "les_channel_wmles_re1000",
        # the heated wall-modelled channel, thermal wall model at Pr 0.71
        # (Kader) and Pr 7 (integrated, kays-crawford-hp): their first 10 of
        # 160 time units each
        "les_channel_wmles_heated_re1000", "les_channel_wmles_heated_pr7",
        "les_inflow_box_ranks",
        "les_wmles_channel_inflow_ranks",
        # the periodic channel LES on three ranks (MPI step W10): its first 2 of 20 time units
        "les_channel_ranks",
        # the dynamic procedure (step 37, item 7): the Taylor-Green vortex with the
        # dynamic Smagorinsky model (about two minutes) and the channel with one
        # coefficient per plane (its first 10 of 150 time units)
        "les_taylor_green_dynamic", "les_channel_dynamic_re180",
        # the grey area of DDES behind a backward-facing step (step 37): the 2D
        # SST precursor of its inflow (half a minute) and the 3D DDES, its
        # first 1 of 60 time units
        "les_backstep_ddes_precursor", "les_backstep_ddes",
        # synthetic turbulence at an inlet, divergence-free eddies (step 37, LES4; about one minute)
        "les_synthetic_inflow_box",
        # the square jet with synthetic inflow (step 37, LES8): its first 0.01 of 0.45 s
        "les_square_jet",
        # a shock rolls up a cylinder of hydrogen (step 33, stage AS7; eight minutes)
        "hydrogen_bubble_shock",
        # the transonic diffuser with k-ω SST (step 33, stage AS8, check V4; twelve minutes)
        "sajben_diffuser",
        # an under-expanded jet started from still air (step 33, stages AS9a and AS9b; six minutes)
        "underexpanded_jet_start",
        # the Mach disk of a round under-expanded jet (step 33, stage AS9, check V10; 13 min on one core)
        "underexpanded_round_jet",
        # the reacting staged furnace with radiation, WSGG of the local
        # composition (step 35, BFB-3; 4000 iterations, about ten minutes)
        "furnace_staged_reacting_radiation",
        # the same furnace on a reduced bed at its preset temperature
        # (step 35, BFB-6a; 4000 iterations, about five minutes)
        "furnace_staged_bed_coupled",
        # two fluids (L3, MP1); evaporation and film boiling (MP2); bubbly pipes (MP3);
        # wall boiling in the Bartolomei tube (MP4)
        "vof_dam_break", "vof_scriven", "vof_film_boiling", "vof_rayleigh_taylor",
        "vof_dam_break_3d", "vof_wave_maker", "vof_hydraulic_jump", "vof_drop_spread",
        "vof_drop_rebound", "vof_cylinder_impact", "vof_dye",
        # nozzles inside the mesh (step 42, PO5): the first steps (ARGS)
        "vof_thick_sheet", "vof_moving_slot", "vof_thick_drop",
        # large-eddy simulation of two fluids (step 38, LM3)
        "les_vof_rayleigh_taylor", "les_vof_dam_break_obstacle", "les_vof_plunging_jet",
        "les_vof_decaying_turbulence",
        # the liquid as particles (step 40, S5)
        "sph_sloshing", "sph_drop_into_pool",
        # melting and solidification (step 41)
        "freezing_front_neumann", "wax_fins_melting", "freezing_channel", "octadecane_melting",
        "freezing_column", "ice_cup", "stress_lattice_cooling",
        "ice_store", "freezing_pipe", "ice_front_convection",
        "casting_eutectic_front", "casting_boss_mould",
        "segregation_feeding", "segregation_lead_tin",
        "casting_directional_al_cu", "casting_hot_tear_index",
        "melt_pool_conduction", "melt_pool_layer",
        # (the first 40 µs of the track, ARGS)
        "melt_pool_in625",
        # (the ingot: the first 50 s, ARGS)
        "strand_front_exact", "dc_cast_ingot", "dc_cast_billet",
        # viscosity laws of melts (step 41, P1)
        "power_law_slit", "power_law_slit_heating", "melt_slit_die",
        # mould filling (step 41, P2): the pin on a quarter of its steps (ARGS)
        "mould_filling_slit", "mould_filling_cold_slit", "mould_filling_pin",
        # weld lines and short shots (step 41, P2 part two)
        "mould_filling_two_gates", "mould_filling_short_shot",
        # packing and holding (step 41, P3)
        "mould_packing_slit", "mould_packing_gate", "melt_pressure_diffusion", "melt_heated_cavity",
        "mould_abs_strip",
        # crystallisation by cooling rate (step 41, P4)
        "mould_crystallisation_slit", "crystallisation_isothermal", "crystallisation_insulated",
        "crystallisation_cooling",
        # the mould with its coolant (step 41, P5)
        "mould_cycle_slit", "mould_wall_steady", "mould_cooled_box",
        # the orientation of short fibres (step 41, P6): the spreading flow on a tenth of its time (ARGS)
        "fibres_shear_flow", "fibres_diverging_flow", "mould_filling_fibres",
        # resins that cure (step 41, P7)
        "cure_isothermal", "cure_insulated", "rubber_scorch_isothermal", "mould_filling_cure",
        # gas assist (step 41, P8): the first 40 steps (ARGS)
        "gas_assist_slit", "gas_assist_tube",
        # resin infusion (step 41, P8)
        "infusion_strip", "infusion_radial", "infusion_plate",
        # two melts (step 41, P8)
        "two_melts_layers", "two_melts_core",
        # compression moulding (step 41, P8)
        "compression_disc",
        # pastes (step 41): the press on a part of its steps (ARGS)
        "paste_slit", "paste_press", "paste_under_oil",
        # pastes that slide (step 41, D685)
        "paste_slit_slip", "paste_press_slip", "taylor_couette_slip",
        # foam moulding (step 41, P8)
        "foam_rise", "foam_bubble", "foam_mould",
        "bubbly_pipe_wang_jg01", "bubbly_pipe_wang_jg04",
        "bubbly_pipe_two_sizes", "bubbly_pipe_air_steam", "bubbly_pipe_air_steam_bounded",
        "bubbly_pipe_air_steam_blended",
        # the turbulence of the phases (MP5b)
        "bubbly_pipe_wang_jg01_bit", "bubbly_pipe_wang_jg04_bit",
        "boiling_pipe_bartolomei_b5", "boiling_pipe_bartolomei_b7",
        "boiling_pipe_bartolomei_b11", "boiling_pipe_bartolomei_b12", "boiling_pipe_bartolomei_b13",
        "cylinder_re100", "cylinder_re100_short", "cylinder_re100_statistics", "cylinder_re100_convective", "cylinder_re20_gci",
        "tmr_plate_zeta_f", "backstep_zeta_f0", "tmr_plate_eb", "backstep_eb", "impinging_jet",
        "cht_heat_sink_turbulent", "cylinder_steady_diagnosis", "vd_cavity_large_dt",
        "cht_pulsating_channel_skin", "cht_heated_wall_frozen", "cht_pulsating_channel_warmup",
        "natural_convection_cavity_ra1e5", "natural_convection_plate", "plate_heated_laminar",
        "flame_methane_air_gri30", "jet_flame_edc_jl4", "flame_hydrogen_air_lean_konnov",
        "flame_hydrogen_air_phi04_konnov", "flame_hydrogen_cellular_konnov",
        # flamelet tables (H2): their tables are built first in this set (cases())
        "flame_hydrogen_air_phi04_table", "jet_flame_hydrogen_table",
        # finite-rate hydrogen jets (H3): EDC, the partially stirred reactor, the lifted flame,
        # and the mixing line of a cold hydrogen jet into hot air
        "jet_flame_hydrogen_edc", "jet_flame_hydrogen_pasr", "lifted_flame_hydrogen_cabra_pasr",
        "jet_hydrogen_hot_air_mixing",
        # nitric oxide (H4): the table jet with NO carried by its own equation
        "jet_flame_hydrogen_nox_table",
        # turbulent lean premixed hydrogen (H5): the slot flame with the stretched table
        "slot_flame_hydrogen_lean_table",
        # boundary layer flashback (H7): the lean hydrogen flame in a cold tube
        "flashback_hydrogen_tube_konnov",
        # supersonic hydrogen (H6): the combustor of Burrows and Kurkov on the all-speed solver
        "supersonic_hydrogen_burrows_kurkov",
        # a reacting afterburner on the all-speed solver, lit and unlit (step 33)
        "afterburner", "afterburner_unlit",
        # an exhaust valve on its flow bench and in blow-down (check V9)
        "poppet_valve_bench", "poppet_valve_blowdown",
        # a sharp-edged round orifice and a slot (check V17)
        "sharp_edged_orifice", "sharp_edged_slot",
        # the TU Delft hydrogen swirl burner (stage H5, D469)
        "swirl_burner_hydrogen_tud",
        # flamelet tables with heat-loss levels (F1, F2): the cooled slot flames
        "slot_flame_hydrogen_cooled_wall", "slot_flame_ammonia_hydrogen_cooled_wall",
        "immersed_stokes_sphere", "immersed_cut_stl_sphere_array", "spray_saturation_steady",
        "spray_breakup", "spray_brno", "spray_chamber_ecn", "motion_piston_cooled_walls", "spray_g_g1",
        "spray_g_g1_grid_aligned", "spray_g_g1_grid_turned",
        "ranks_cylinder_species_statistics", "spray_a_distortion", "spray_a_dense", "fuel_jet_supercritical",
        "spray_a",
        "immersed_cut_plate_keps", "immersed_cut_plate_fitted", "immersed_cut_pin_cht",
        "immersed_cut_blown_cylinder", "immersed_cut_taylor_couette",
        "immersed_refine_cylinder_re20", "immersed_refine_mms", "immersed_bored_sphere",
        "immersed_graded_cylinder_re20",
        # boundary-fitted layers on immersed bodies (L13 stage 3)
        "immersed_layered_cylinder_re20", "immersed_layered_taylor_couette",
        "immersed_layered_plate_keps", "immersed_layered_plate_sst", "immersed_layered_plate_sst_fitted",
        "immersed_layered_annulus_convection", "immersed_layered_airfoil", "immersed_layered_airfoil_y_plus",
        "immersed_layered_heat_sink_cht",
        # sugar drying variant A: wet solid parcels
        "spray_sugar_flash_dryer", "spray_sugar_spray_dryer",
        # sugar drying variant B: dense particle flow (MP-PIC)
        "spray_fluidisation", "spray_sugar_fluid_bed",
    ],
    "quick": [
        "cavity_re100_budget", "couette_hex", "couette_mixed", "couette_poly", "couette_tet",
        "cavity_re100", "cavity_re100_poly3d", "poiseuille_hex", "poiseuille_poly",
        "taylor_green_space", "channel_slip", "poiseuille_table", "pipe_wedge", "couette_derived",
        "couette_viscosity", "poiseuille_water", "pipe_gmsh_raw", "scalar_front_bdf2",
        "poiseuille_periodic", "taylor_couette_mrf", "taylor_couette_sliding",
        "taylor_couette_imprint", "immersed_cut_cylinder_cht",
    ],
}
# The pools that hold every flow case once, and the CI parts of each.
LINUX = ("linux", "long")
PARTS = {"linux": 3, "long": 4}
# Seconds of each step on the Linux runner (`ci` profile), key = case file.
TIMES = ROOT / "tools" / "check" / "ci_case_times.json"
# A step without a measured time (a new case): the mean of the measured
# flow cases (62 s; the median is 13 s), so that a new case does not look
# free while it waits for its first measurement.
DEFAULT_SECONDS = 60
# Tables not built in CI: the table of the TU Delft swirl burner (stage H5,
# D469) takes about 65 minutes on one core (35 species with Soret, ten
# stretched flamelets). The stretched table of the slot flame (9 minutes)
# is built in the long set with the others.
# The table of the ammonia-hydrogen blend with heat-loss levels (stage F2)
# takes about 31 minutes on one core (35 species, 30 burner flamelets).
SLOW_TABLES = {
    "examples/cases/chemistry/table_hydrogen_swirl_burner_konnov.toml",
    "examples/cases/chemistry/table_ammonia_hydrogen_heat_loss_konnov.toml",
}
# Flow cases that read a table of SLOW_TABLES: in a set, so that --check
# still sees every case, but not run in CI; the named check script builds
# the table and runs them.
NEEDS_SLOW_TABLE = {
    F + "swirl_burner_hydrogen_tud.toml": "tools/check/hydrogen_swirl_burner.py",
    F + "slot_flame_ammonia_hydrogen_cooled_wall.toml": "tools/check/flamelet_heat_loss.py",
}

# Flow cases whose mesh is not committed (too large) and is made by Gmsh in
# the named check script: in a set, so that --check sees them, not run in CI.
NEEDS_MESH = {
    F + "les_tjunction_thermal_mixing.toml": "tools/check/les_tjunction.py",
    F + "finned_tube_gap.toml": "tools/check/finned_tube_gap.py",
    F + "finned_tube_gap_unsteady.toml": "tools/check/finned_tube_gap.py",
    F + "finned_tube_gap_laminar.toml": "tools/check/finned_tube_gap.py",
    F + "finned_tube_gap_row.toml": "tools/check/finned_tube_gap.py",
    F + "cht_tube_fin_cell.toml": "tools/check/heat_exchanger.py",
    F + "cht_printed_heat_sink_pins.toml": "tools/check/printed_heat_sink.py",
    F + "cht_printed_heat_sink_optimised.toml": "tools/check/printed_heat_sink.py",
    F + "fog_tower_luenen.toml": "tools/check/fog_towers.py",
    F + "fog_tower_gardanne.toml": "tools/check/fog_towers.py",
    # (moving meshes that foehn writes itself, 20 to 45 MB)
    F + "engine_square_chamber.toml": "tools/check/engine_measurements.py",
    F + "engine_fixed_valve.toml": "tools/check/engine_measurements.py",
}

# Files named *_injectors.toml are included by a case (D246), not run.
# Cases whose expected exit code is not 0: the steady cylinder that sheds is
# stopped by its diagnosis on purpose (D198, exit code 3 = stopped).
EXPECTED_EXIT = {F + "cylinder_steady_diagnosis.toml": 3}
# Cases cut short in CI whose only failed check may be the named one: the
# coupled (pseudo-time) solver of the Burrows-Kurkov combustor (H6) closes
# its mass balance only as it converges (net outflow -3.6e-4 of the largest
# boundary flow after 40 iterations, -6.7e-6 after 500, below 1e-6 at the
# 3000 of the gallery run); any other failed check still fails the step.
ALLOWED_FAILURE = {
    F + "supersonic_hydrogen_burrows_kurkov.toml": "net mass flow out of the domain",
    # the lit afterburner after 100 of 1068 iterations: its jet still opens
    F + "afterburner.toml": "net mass flow out of the domain",
    # the exhaust valve (V9), 200 of 2000 iterations and 15 of 470 steps: its jet still opens
    F + "poppet_valve_bench.toml": "net mass flow out of the domain",
    F + "poppet_valve_blowdown.toml": "net mass flow out of the domain",
    # the sharp-edged openings (V17), 200 of 800 iterations: their jets still open
    F + "sharp_edged_orifice.toml": "net mass flow out of the domain",
    F + "sharp_edged_slot.toml": "net mass flow out of the domain",
    # the vented hydrogen container (relief valve stage RV5): 10 outer
    # iterations per step do not converge the continuity of every step
    # (-5.7e-4 of the largest boundary flow in its last step; 20 iterations
    # make the jet at the vent edge unstable)
    F + "hydrogen_container_relief_valve.toml": "net mass flow out of the domain",
    # the same container on the block grid (BV3): -8.4e-6 in its last step at 20 ms
    F + "hydrogen_container_relief_valve_block.toml": "net mass flow out of the domain",
    # the cold blowdown on the block grid (BV3): 20 outer iterations leave the
    # last step's continuity at -1.1e-6 of the largest boundary flow at 30 ms
    F + "relief_valve_block_blowdown.toml": "net mass flow out of the domain",
    # the closed hydrogen box cut at 10 ms, while its flame burns fastest:
    # the continuity of that step is 1.8e-6 (the whole run ends below 1e-6)
    F + "hydrogen_deflagration_closed_box.toml": "net mass flow out of the domain",
}
# Extra arguments of a case in CI: the ECN Spray G run (1.2 ms, about 30
# minutes on 4 threads) and the Spray A run (0.6 ms, about 30 minutes on 2
# threads) run their first 0.1 ms there (the dense one 0.03 ms); the gallery
# has the whole runs.
ARGS = {
    # the channel LES (LES2): 200 of its 4000 steps; the statistics start at t = 5
    F + "les_channel_re180.toml": ["--set", "time.end_time=10", "--set", "output.statistics.start=5"],
    F + "les_channel_iddes_re1000.toml": ["--set", "time.end_time=10", "--set", "output.statistics.start=5"],
    F + "les_channel_wmles_re1000.toml": ["--set", "time.end_time=10", "--set", "output.statistics.start=5"],
    F + "les_channel_wmles_heated_re1000.toml": ["--set", "time.end_time=10", "--set", "output.statistics.start=5"],
    F + "les_channel_wmles_heated_pr7.toml": ["--set", "time.end_time=10", "--set", "output.statistics.start=5"],
    F + "les_inflow_box_ranks.toml": ["--set", "time.end_time=2", "--set", "output.statistics.start=1"],
    F + "les_channel_ranks.toml": ["--set", "time.end_time=2", "--set", "output.statistics.start=1"],
    F + "les_channel_dynamic_re180.toml": ["--set", "time.end_time=10", "--set", "output.statistics.start=5"],
    F + "les_backstep_ddes.toml": ["--set", "time.end_time=1", "--set", "output.statistics.start=0.5", "--set", "output.fields_times=[]"],
    F + "les_wmles_channel_inflow_ranks.toml": ["--set", "time.end_time=2", "--set", "output.statistics.start=1"],
    F + "les_square_jet.toml": ["--set", "time.end_time=0.01", "--set", "output.statistics.start=0.005", "--set", "output.fields_times=[]"],
    F + "spray_g_g1.toml": ["--set", "time.end_time=1e-4"],
    F + "spray_g_g1_grid_aligned.toml": ["--set", "time.end_time=1e-4"],
    F + "spray_g_g1_grid_turned.toml": ["--set", "time.end_time=1e-4"],
    F + "spray_a_distortion.toml": ["--set", "time.end_time=1e-4"],
    F + "spray_a_dense.toml": ["--set", "time.end_time=3e-5"],
    F + "spray_a.toml": ["--set", "time.end_time=1e-5"],
    F + "melt_pool_in625.toml": ["--set", "time.end_time=4e-5"],
    F + "dc_cast_ingot.toml": ["--set", "time.end_time=50.0"],
    F + "dc_cast_billet.toml": ["--set", "time.end_time=20.0"],
    F + "fuel_jet_supercritical.toml": ["--set", "solver.max_iterations=100"],
    # the dense beds: 200 of 800 steps, and 100 of the 6000 of the dryer-cooler
    F + "spray_fluidisation.toml": ["--set", "time.end_time=0.2"],
    F + "spray_sugar_fluid_bed.toml": ["--set", "time.end_time=0.1"],
    # the cellular hydrogen flame (H1): 200 of its 2000 steps (4 ms, the cells form)
    F + "flame_hydrogen_cellular_konnov.toml": ["--set", "time.steps=200"],
    # the low-Mach hydrogen-air contact (stage AS8c): its first 5 of 20 ms, half a minute
    F + "hydrogen_air_contact.toml": ["--set", "time.end_time=0.005"],
    # the relief plate moved by the flow (RV2): its first 2 of 80 ms (100 of 4000 steps, under a minute)
    F + "relief_valve_cold_blowdown.toml": ["--set", "time.end_time=0.002", "--set", "output.fields_times=[]"],
    # the reed valve (MS6): its first 1 of 40 ms (10 of 400 steps)
    F + "fsi_reed_valve.toml": ["--set", "time.end_time=0.001", "--set", "output.fields_times=[]"],
    # the hydrogen deflagrations (RV4, RV5): the closed box's first 10 of 120 ms
    # (200 steps) and the container's first 5 of 250 ms (50 steps), each under a minute
    F + "hydrogen_deflagration_closed_box.toml": ["--set", "time.end_time=0.01", "--set", "output.fields_times=[]"],
    F + "hydrogen_container_relief_valve.toml": ["--set", "time.end_time=0.005"],
    F + "hydrogen_container_detonation.toml": ["--set", "time.end_time=0.0003"],
    F + "hydrogen_container_ddt.toml": ["--set", "time.end_time=0.0005"],
    F + "hydrogen_container_3d.toml": ["--set", "time.end_time=0.00005"],
    # the relief plate on the block grid (BV3): the blowdown's first 2 of 30 ms
    # (100 steps) and the container's first 5 of 250 ms (50 steps)
    F + "relief_valve_block_blowdown.toml": ["--set", "time.end_time=0.002", "--set", "run.restart_times=[]"],
    F + "hydrogen_container_relief_valve_block.toml": ["--set", "time.end_time=0.005", "--set", "run.restart_times=[]"],
    # the hydrogen jet flame with a table (H2): 500 of its 3000 iterations, 40 s
    F + "jet_flame_hydrogen_table.toml": ["--set", "solver.max_iterations=500"],
    # the finite-rate hydrogen jets (H3): 200 of their 3000 iterations, about 3 minutes each
    F + "jet_flame_hydrogen_edc.toml": ["--set", "solver.max_iterations=200"],
    F + "jet_flame_hydrogen_pasr.toml": ["--set", "solver.max_iterations=200"],
    F + "lifted_flame_hydrogen_cabra_pasr.toml": ["--set", "solver.max_iterations=200"],
    # the hydrogen jet flame with NO (H4): 500 of its 3000 iterations
    F + "jet_flame_hydrogen_nox_table.toml": ["--set", "solver.max_iterations=500"],
    # the turbulent lean hydrogen slot flame (H5): 300 of its 2000 iterations, about a minute
    F + "slot_flame_hydrogen_lean_table.toml": ["--set", "solver.max_iterations=300"],
    # the lean hydrogen slot flame beside a cooled wall (F1): 300 of its 3000 iterations, about 30 s
    F + "slot_flame_hydrogen_cooled_wall.toml": ["--set", "solver.max_iterations=300"],
    # the flashback tube (H7): 50 of its 600 steps (0.5 ms, the front starts to curve), about 2 minutes
    F + "flashback_hydrogen_tube_konnov.toml": ["--set", "time.steps=50"],
    # the Burrows-Kurkov combustor (H6): 40 of its 3000 iterations (four chemistry renewals), about a minute
    F + "supersonic_hydrogen_burrows_kurkov.toml": ["--set", "solver.max_iterations=40"],
    # the lit afterburner (step 33): 100 of its 1068 iterations, about a minute (the unlit one runs whole)
    F + "afterburner.toml": ["--set", "solver.max_iterations=100", "--set", "verification.require_convergence=false"],
    # the exhaust valve (V9): 200 of 2000 iterations at a fixed lift, 15 of 470 steps of the blow-down
    F + "poppet_valve_bench.toml": ["--set", "solver.max_iterations=200"],
    F + "sharp_edged_orifice.toml": ["--set", "solver.max_iterations=200"],
    F + "sharp_edged_slot.toml": ["--set", "solver.max_iterations=200"],
    F + "poppet_valve_blowdown.toml": ["--set", "time.end_time=1.5e-4", "--set", "output.fields_times=[]"],
    # the turbulent jet flame (SF3): 300 of its 1500 iterations, 3 minutes
    F + "jet_flame_edc_jl4.toml": ["--set", "solver.max_iterations=300"],
    # the 3D honeycomb store (PM3, 15 minutes on 31,904 cells): 14 x 14 x 45 cells, 50 minutes of charging, about 15 s
    F + "porous_storage_stack_3d.toml": ["--set", "mesh.generate.cells=[14,14,45]", "--set", "time.end_time=3000"],
    F + "mould_filling_pin.toml": ["--set", "time.steps=70"],
    F + "mould_abs_strip.toml": ["--set", "time.end_time=0.2"],
    F + "gas_assist_slit.toml": ["--set", "time.steps=40"],
    F + "gas_assist_tube.toml": ["--set", "time.steps=40"],
    F + "infusion_plate.toml": ["--set", "time.end_time=5.0"],
    F + "two_melts_core.toml": ["--set", "time.steps=40"],
    F + "compression_disc.toml": ["--set", "time.steps=60"],
    F + "paste_press.toml": ["--set", "time.steps=60"],
    F + "paste_press_slip.toml": ["--set", "time.steps=60"],
    F + "foam_rise.toml": ["--set", "time.steps=100"],
    F + "foam_bubble.toml": ["--set", "time.steps=100"],
    F + "foam_mould.toml": ["--set", "time.steps=60"],
    # the honeycomb channel (20 minutes of charging, about 140 s): its first 2 minutes
    F + "cht_honeycomb_channel_radiation.toml": ["--set", "time.end_time=120.0"],
    # film boiling (MP2): 1 s of boiling in the gallery, its first 0.04 s here
    F + "vof_film_boiling.toml": ["--set", "time.steps=200"],
    # the Rayleigh-Taylor plumes: 1400 steps in the gallery, the growing waves here
    F + "vof_rayleigh_taylor.toml": ["--set", "time.steps=150"],
    # the 3D column on four ranks: 0.7 s in the gallery, the first 0.05 s here
    F + "vof_dam_break_3d.toml": ["--set", "time.steps=50"],
    # the piston wave maker: 5.8 s in the gallery, the first 0.2 s here
    F + "vof_wave_maker.toml": ["--set", "time.steps=100"],
    # particles in a flow: 0.7 s and 3 s in the gallery
    F + "sph_drop_into_pool.toml": ["--set", "time.steps=60"],
    F + "sph_sloshing.toml": ["--set", "time.steps=100"],
    # half a minute in the gallery
    F + "wax_fins_melting.toml": ["--set", "time.end_time=50.0"],
    F + "freezing_channel.toml": ["--set", "time.end_time=100.0"],
    F + "octadecane_melting.toml": ["--set", "time.end_time=50.0"],
    F + "ice_cup.toml": ["--set", "time.end_time=1.0"],
    F + "stress_lattice_cooling.toml": ["--set", "time.end_time=100.0"],
    F + "fibres_diverging_flow.toml": ["--set", "time.end_time=0.5"],
    F + "ice_store.toml": ["--set", "time.end_time=20.0"],
    F + "casting_boss_mould.toml": ["--set", "time.end_time=10.0"],
    F + "segregation_lead_tin.toml": ["--set", "time.end_time=10.0"],
    F + "freezing_pipe.toml": ["--set", "time.end_time=20.0"],
    F + "ice_front_convection.toml": ["--set", "time.end_time=20.0"],
    F + "vof_thick_sheet.toml": ["--set", "time.end_time=0.05"],
    F + "vof_moving_slot.toml": ["--set", "time.end_time=0.15"],
    F + "vof_hydraulic_jump.toml": ["--set", "time.steps=100"],
    F + "vof_drop_spread.toml": ["--set", "time.steps=100"],
    F + "vof_drop_rebound.toml": ["--set", "time.steps=100"],
    F + "vof_cylinder_impact.toml": ["--set", "time.steps=100"],
    F + "vof_dye.toml": ["--set", "time.steps=100"],
    # LES of two fluids (step 38, LM3): 5 s, 3 s and 0.9 s in the gallery, the first steps here
    F + "les_vof_rayleigh_taylor.toml": ["--set", "time.steps=40"],
    F + "les_vof_decaying_turbulence.toml": ["--set", "time.steps=40"],
    F + "les_vof_dam_break_obstacle.toml": ["--set", "time.end_time=0.03"],
    F + "les_vof_plunging_jet.toml": ["--set", "time.end_time=0.004"],
    # bubbly pipes (MP3): 4 s of flow in the gallery, the first 0.4 s here
    F + "bubbly_pipe_wang_jg01.toml": ["--set", "time.steps=200"],
    F + "bubbly_pipe_wang_jg04.toml": ["--set", "time.steps=200"],
    # two dispersed phases (MP5): 2.5 s in the gallery, the first 0.4 s here
    F + "bubbly_pipe_two_sizes.toml": ["--set", "time.steps=200"],
    F + "bubbly_pipe_air_steam.toml": ["--set", "time.steps=200"],
    F + "bubbly_pipe_air_steam_bounded.toml": ["--set", "time.steps=200"],
    F + "bubbly_pipe_air_steam_blended.toml": ["--set", "time.steps=200"],
    F + "bubbly_pipe_wang_jg01_bit.toml": ["--set", "time.steps=200"],
    F + "bubbly_pipe_wang_jg04_bit.toml": ["--set", "time.steps=200"],
    # the expanding column (MP5c): 30 s in the gallery, the first 2 s here
    F + "two_fluid_expanding_column.toml": ["--set", "time.steps=200"],
    # the cavitating slot (CV1, CV2): 3 ms in the gallery, the first 0.2 ms here
    F + "two_fluid_cavitation_orifice.toml": ["--set", "time.steps=200"],
    # the Delft venturi (CV2): 40 ms in the gallery, the first 1 ms here
    F + "two_fluid_cavitation_venturi.toml": ["--set", "time.steps=200"],
    # Hord's ogive in liquid nitrogen (CV2b): 6 ms in the gallery, the first 0.2 ms here
    F + "two_fluid_cavitation_hord_ogive.toml": ["--set", "time.steps=100"],
    # Hord's ogive in liquid hydrogen (CV3): 2.22 ms in the gallery, the first 100 steps here
    F + "two_fluid_cavitation_hord_ogive_hydrogen.toml": ["--set", "time.end_time=1.85e-5"],
    # injector nozzles (CV4): 4700 to 5600 steps in the gallery, the first 100 here
    F + "two_fluid_cavitation_winklhofer.toml": ["--set", "time.steps=100"],
    F + "two_fluid_cavitation_spray_c.toml": ["--set", "time.steps=100"],
    # the nuclei in the slot orifice (CV7): 2 000 and 1 500 steps in the gallery
    F + "cavitation_nuclei_inception.toml": ["--set", "time.steps=200"],
    F + "two_fluid_cavitation_nuclei.toml": ["--set", "time.steps=200"],
    F + "two_fluid_nozzle_spray_a.toml": ["--set", "time.steps=100"],
    F + "spray_c_handover.toml": ["--set", "time.end_time=4e-5"],
    # the radial erosion rig (CV6): 8 600 steps in the gallery, the first 100 here
    F + "two_fluid_cavitation_erosion.toml": ["--set", "time.steps=100"],
    # wall boiling (MP4): 2 s of flow in the gallery, the first 0.1 s here
    F + "boiling_pipe_bartolomei_b5.toml": ["--set", "time.steps=200"],
    F + "boiling_pipe_bartolomei_b7.toml": ["--set", "time.steps=200"],
    F + "boiling_pipe_bartolomei_b11.toml": ["--set", "time.steps=100"],
    F + "boiling_pipe_bartolomei_b12.toml": ["--set", "time.steps=100"],
    F + "boiling_pipe_bartolomei_b13.toml": ["--set", "time.steps=100"],
}


def _files(pattern: str) -> list[str]:
    """Case files below the repository root, sorted as `ls` sorts them."""
    return sorted(
        str(p.relative_to(ROOT)).replace("\\", "/")
        for p in ROOT.glob(pattern)
        if not p.name.endswith(("_gpu.toml", "_injectors.toml"))
    )


def _base() -> list[tuple[str, str]]:
    mesh = sorted(
        _files("examples/cases/mesh/*_box.toml") + _files("examples/cases/mesh/*_2d.toml")
    ) + ["examples/cases/mesh/poly_partition.toml", "examples/cases/mesh/naca0012_su2.toml"]
    return (
        [("mesh", f) for f in mesh]
        + [("scalar", f) for f in _files("examples/cases/scalar/*.toml")]
        + [("poisson", f) for f in _files("examples/cases/poisson/*.toml")]
    )


def _pool(name: str) -> list[tuple[str, str]]:
    """The (command, case file) pairs of a pool, in run order."""
    flow = [("flow", F + c + ".toml") for c in FLOW[name]]
    chem = _files("examples/cases/chemistry/*.toml")
    kind = {f: Path(f).name.split("_")[0] for f in chem}
    if name == "long":
        # The flamelet tables of stage H2 first: the flows that read them
        # from output/<table case>/ run after them, in the same part
        # (deal() keeps them together).
        tables = [
            ("chemistry table", f) for f in chem if kind[f] == "table" and f not in SLOW_TABLES
        ]
        flow = tables + flow
    if name == "linux":
        # The one-dimensional flamelets of H2 and the 0D reactors of stage
        # SF2 (each checks its own `[flamelet.check]` or `[reactor.check]`).
        flamelets = [("chemistry flamelet", f) for f in chem if kind[f] == "flamelet"]
        reactors = [("chemistry reactor", f) for f in chem if kind[f] == "reactor"]
        # the mechanism matrix of step 35, BFB-2b (216 reactors, about 20 s)
        compares = [("chemistry compare", f) for f in chem if kind[f] == "compare"]
        flow = flow + flamelets + reactors + compares
    return _base() + flow if name in ("linux", "quick") else flow


def _set_names() -> list[str]:
    return [*FLOW, *(f"{p}-{k}" for p, n in PARTS.items() for k in range(1, n + 1))]


def cases(name: str) -> list[tuple[str, str]]:
    """The (command, case file) pairs of a set: a whole pool (`linux`,
    `long`, `quick`) or one CI part of a pool (`linux-2`, `long-4`)."""
    if name in FLOW:
        return _pool(name)
    pool, _, k = name.rpartition("-")
    if pool in PARTS and k.isdigit() and 1 <= int(k) <= PARTS[pool]:
        return deal(pool)[int(k) - 1]
    raise SystemExit(f"unknown set '{name}' (sets: {', '.join(_set_names())})")


def load_times() -> dict[str, int]:
    """Measured seconds per case file (tools/check/ci_case_times.json)."""
    if not TIMES.is_file():
        return {}
    return {f: int(t) for f, t in json.loads(TIMES.read_text(encoding="utf-8"))["seconds"].items()}


def seconds(f: str, times: dict[str, int]) -> int:
    """The time a step is dealt with: measured, else DEFAULT_SECONDS; a step
    that is not run in CI (its table or mesh is made elsewhere) counts 0."""
    if f in NEEDS_SLOW_TABLE or f in NEEDS_MESH:
        return 0
    return times.get(f, DEFAULT_SECONDS)


_OUTPUT_REF = re.compile(r"""["'](?:\.\./)*output/([A-Za-z0-9_\-]+)""")


def _groups(steps: list[tuple[str, str]]) -> list[list[int]]:
    """Indices of the steps that must run in one part: a step whose case
    file reads output/<name>/ of another step of the pool (a flow reading a
    flamelet table) is grouped with it. Groups in pool order."""
    stem = {Path(f).stem: i for i, (_, f) in enumerate(steps)}
    parent = list(range(len(steps)))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, (_, f) in enumerate(steps):
        for ref in _OUTPUT_REF.findall((ROOT / f).read_text(encoding="utf-8", errors="ignore")):
            j = stem.get(ref)
            if j is not None and j != i:
                parent[root(i)] = root(j)
    groups: dict[int, list[int]] = {}
    for i in range(len(steps)):
        groups.setdefault(root(i), []).append(i)
    return sorted(groups.values(), key=lambda g: g[0])


def deal(pool: str, times: dict[str, int] | None = None) -> list[list[tuple[str, str]]]:
    """The steps of a pool dealt out to its CI parts: groups of steps by
    their time, the longest first, each to the part with the least time so
    far (ties: the lower part number); in each part the steps keep their
    pool order. Deterministic for the same pool and times."""
    steps = _pool(pool)
    times = load_times() if times is None else times
    groups = _groups(steps)
    cost = [sum(seconds(steps[i][1], times) for i in g) for g in groups]
    load = [0] * PARTS[pool]
    member: list[list[int]] = [[] for _ in load]
    for gi in sorted(range(len(groups)), key=lambda gi: (-cost[gi], groups[gi][0])):
        k = load.index(min(load))
        load[k] += cost[gi]
        member[k] += groups[gi]
    return [[steps[i] for i in sorted(m)] for m in member]


def check() -> int:
    """A new flow case that is in no pool would silently never run: refuse
    it. Prints the minutes of each CI part (measured times)."""
    assigned = [f for s in LINUX for c, f in cases(s) if c == "flow"]
    dupes = sorted({f for f in assigned if assigned.count(f) > 1})
    missing = sorted(set(_files(F + "*.toml")) - set(assigned))
    absent = sorted(f for f in set(assigned) | {f for _, f in cases("quick")} if not (ROOT / f).is_file())
    if dupes:
        print("in more than one pool: " + " ".join(dupes), file=sys.stderr)
    if missing:
        print("in no pool (add to tools/check/ci_cases.py): " + " ".join(missing), file=sys.stderr)
    if absent:
        print("listed but missing: " + " ".join(absent), file=sys.stderr)
    # every part of a pool has its CI job, and no job names a part that
    # does not exist (a part without a job would silently never run)
    workflow = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    jobs = set(re.findall(r'"set":"((?:%s)-\d+)"' % "|".join(PARTS), workflow))
    parts = {f"{p}-{k}" for p, n in PARTS.items() for k in range(1, n + 1)}
    if jobs != parts:
        print(
            "ci.yml case jobs do not match PARTS of tools/check/ci_cases.py: "
            f"without a job {sorted(parts - jobs)}, unknown {sorted(jobs - parts)}",
            file=sys.stderr,
        )
    if dupes or missing or absent or jobs != parts:
        return 1
    print("every flow case is in exactly one Linux pool; every part has its CI job")
    times = load_times()
    for pool in PARTS:
        parts = deal(pool, times)
        minutes = ", ".join(
            f"{pool}-{k} {sum(seconds(f, times) for _, f in part) / 60:.1f}" for k, part in enumerate(parts, 1)
        )
        new = sum(1 for _, f in _pool(pool) if seconds(f, times) == DEFAULT_SECONDS and f not in times)
        print(f"{pool}: {minutes} min" + (f" ({new} steps without a measured time)" if new else ""))
    return 0


_TIME_LINE = re.compile(r"(?:^|\s)(?:flow|chemistry \w+|mesh|scalar|poisson) (\S+\.toml): (\d+) s\s*$")


def record_times(paths: list[str]) -> int:
    """Merge measured step times into TIMES: from CI logs (the lines
    "<command> <case file>: N s" that run() prints) or from the
    ci_case_times-<set>.json files run() writes. Entries of case files that
    no longer exist are dropped."""
    times = load_times()
    found = 0
    for path in paths:
        text = Path(path).read_text(encoding="utf-8", errors="ignore")
        if path.endswith(".json"):
            new = {f: int(t) for f, t in json.loads(text)["seconds"].items()}
        else:
            new = {m.group(1): int(m.group(2)) for m in map(_TIME_LINE.search, text.splitlines()) if m}
        times.update(new)
        found += len(new)
        print(f"{path}: {len(new)} step times")
    times = {f: t for f, t in sorted(times.items()) if (ROOT / f).is_file()}
    TIMES.write_text(
        json.dumps({"unit": "s", "runner": "GitHub ubuntu-latest, ci profile", "seconds": times}, indent=1) + "\n",
        encoding="utf-8",
    )
    print(f"{TIMES.relative_to(ROOT)}: {len(times)} step times ({found} read)")
    return 0 if found else 1


def _only_failure(output: str, allowed: str) -> bool:
    """True when the run's list of failed checks holds the allowed one alone."""
    lines = output.splitlines()
    heads = [i for i, line in enumerate(lines) if line.strip().endswith("check(s) failed:")]
    if not heads:
        return False
    failed = []
    for line in lines[heads[-1] + 1 :]:
        if not line.startswith("  ") or not line.strip():
            break
        failed.append(line)
    return bool(failed) and all(allowed in line for line in failed)


def run(name: str, foehn: str) -> int:
    status = 0
    measured: dict[str, int] = {}
    for cmd, f in cases(name):
        if f in NEEDS_SLOW_TABLE:
            print(f"{cmd} {f}: not run here, its table is not built in CI ({NEEDS_SLOW_TABLE[f]} runs it)")
            continue
        if f in NEEDS_MESH:
            print(f"{cmd} {f}: not run here, its mesh is not in the repository ({NEEDS_MESH[f]} runs it)")
            continue
        print(f"::group::{cmd} {f}", flush=True)
        start = time.monotonic()
        command = [foehn, *cmd.split(), f, *ARGS.get(f, [])]
        if f in ALLOWED_FAILURE:
            done = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, check=False)
            print(done.stdout, end="", flush=True)
            print(done.stderr, end="", file=sys.stderr, flush=True)
            code = done.returncode
            if code == 2 and _only_failure(done.stdout + done.stderr, ALLOWED_FAILURE[f]):
                print(f"{f}: only '{ALLOWED_FAILURE[f]}' failed, as expected of the short run")
                code = 0
        else:
            code = subprocess.run(command, cwd=ROOT).returncode
        if code != EXPECTED_EXIT.get(f, 0):
            print(f"::error::{cmd} {f} failed (exit code {code})", flush=True)
            status = 1
        print("::endgroup::")
        measured[f] = int(time.monotonic() - start)
        print(f"{cmd} {f}: {measured[f]} s", flush=True)
    # the times of this run, for --record-times (CI uploads them with the
    # case reports)
    out = ROOT / "output"
    out.mkdir(exist_ok=True)
    (out / f"ci_case_times-{name}.json").write_text(
        json.dumps({"set": name, "seconds": measured}, indent=1) + "\n", encoding="utf-8"
    )
    return status


def main(argv: list[str]) -> int:
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__, file=sys.stderr)
        return 0 if argv else 2
    if argv[0] == "--check":
        return check()
    if argv[0] == "--record-times":
        return record_times(argv[1:])
    if argv[0] == "--list":
        for cmd, f in cases(argv[1]):
            print(cmd, f, *ARGS.get(f, []))
        return 0
    foehn = argv[1] if len(argv) > 1 else "target/release/foehn"
    for name in (foehn, foehn + ".exe"):  # Windows: foehn.exe
        if (ROOT / name).is_file() or Path(name).is_file():
            foehn = str((ROOT / name) if (ROOT / name).is_file() else Path(name).resolve())
            break
    return run(argv[0], foehn)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
