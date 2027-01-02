# Tool inputs (`examples/cases/tools/`)

Part of the [Case catalogue](../cases.md): JSON inputs of `foehn call` (the tool registry, D196).

Each file is the input of one tool of [tools.md](../tools.md), with paths
relative to the repository root. Run with
`foehn call <tool> --input examples/cases/tools/<file>`; the result
envelope is on standard output ([gallery 171](../gallery/runs.md#tool-registry),
[recipe 171](../recipes/runs.md#tools)).

| File | Tool | Shows |
|---|---|---|
| `check_cavity.json` | `case.check` | the check of a flow case with a `set` override: findings and the estimate |
| `run_cavity.json` | `flow.run` | the lid-driven cavity at Re = 100 run into `output/tools/cavity` (439 iterations, about 2 s) |
| `read_cavity.json` | `result.read` | the result summary of that run |
| `derive_cavity.json` | `post.derive` | vorticity and the Q-criterion from its restart file |
| `water_at_330.json` | `materials.show` | water from the material database at 330 K |
| `ramp_expression.json` | `expression.eval` | a ramped parabolic inlet profile with constants, at three points |
| `scalar_mms.json` | `study.scalar` | the manufactured-solution sweep of scalar transport on polygons (observed order about 2) |
| `settings_cavity.json` | `study.settings` | a small settings search (D566) of the lid-driven cavity at Re = 100 with the cost counted in iterations: 12 candidates over the usual settings of a steady case, into `output/tools/settings-cavity` ([gallery 535](../gallery/runs.md#settings-search)) |
| `propose_designs.json` | `study.propose` | the next four designs of a search (D208, D210): two parameters of a row of vanes, eight designs with one failed, kriging and expected improvement ([gallery 698](../gallery/runs.md#vane-row)) |
| `session_open_cavity.json` | `session.open` | opens the cavity of `flow/session_cavity_teacher.toml` as a flow session (D105); the session lives as long as the process, so from the command line it is useful inside a script |
| `session_cavity_stepping.jsonl` | `journal.replay` | a script of the stepping API (D105): open, advance 100, snapshot, advance 50, restore, advance 50, get, info, close, all in one process with `foehn run --script` |
| `cavity_session.jsonl` | `journal.replay` | a script of four calls (check, run, derive, read) for `foehn run --script` (D197); not an input of `foehn call` but its `script` |
| `equilibrium_methane_air.json` | `chemistry.equilibrium` | the adiabatic flame state of stoichiometric methane and air from 298.15 K with GRI-Mech 3.0 (T = 2224.9 K, SF2) |
| `reactor_methane_air.json` | `chemistry.reactor` | the constant-pressure reactor of `reactor_methane_air_gri30.toml`: ignition after 3.4 ms and the end state at the equilibrium, the trace in `output/tools/reactor/reactor.csv` |
| `page_cavity.json` | `result.page` | the first 100 rows of the residual history of that run; the answer's `next_cursor` gives the next page |
| `circuits_evaporator.json` | `circuits.run` | the once-through evaporator tube at 7 MPa into `output/evaporator_tube` ([gallery 312](../gallery/circuits.md#water-steam-circuits)) |
| `circuits_drum_loop.json` | `circuits.run` | the natural circulation loop of a drum boiler into `output/drum_natural_circulation` ([gallery 312](../gallery/circuits.md#water-steam-circuits)) |
| `body_pop_off.json` | `body.run` | the relief plate under a pressure ramp into `output/relief_plate_pop_off`: lift-off at the preload, 30 ms ([gallery 417](../gallery/moving-solids.md#relief-valve-body)) |
| `body_spring_curve.json` | `body.springcurve` | the spring law of the spring library case at 21 points ([gallery 417](../gallery/moving-solids.md#relief-valve-body)) |
| `lbl_synthetic_slab.json` | `radiation.lbl` | the line-by-line slab of synthetic gas into `output/lbl_synthetic_slab` ([gallery 383](../gallery/radiation.md#line-by-line)) |
| `lbl_synthetic_fsck_wsgg.json` | `radiation.lbl` | the slab exact, with FSCK and with our own WSGG fit, k-distribution tables, into `output/lbl_synthetic_fsck_wsgg` ([gallery 385](../gallery/radiation.md#fsck-wsgg)) |
| `lbl_synthetic_slw.json` | `radiation.lbl` | the slab exact, with FSCK and with SLW, the SLW convergence and ALBDF tables, into `output/lbl_synthetic_slw` ([gallery 386](../gallery/radiation.md#slw-albdf)) |
| `lbl_synthetic_tables.json` | `radiation.lbl` | FSCK and SLW look-up tables and the slab solved with them, into `output/lbl_synthetic_tables` ([gallery 387](../gallery/radiation.md#kdist-tables)) |
| `lbl_flue_gas_tables.json` | `radiation.lbl` | the FSCK and SLW tables of the flue-gas duct into `output/lbl_flue_gas_tables` ([gallery 387a](../gallery/radiation.md#kdist-flow)) |
| `lbl_hitemp_tables.json` | `radiation.lbl` | the FSCK and SLW tables of real flue gas from HITEMP into `output/lbl_hitemp_tables` (needs the HITEMP lists; [gallery 387f](../gallery/radiation.md#kdist-hitemp)) |
| `lbl_synthetic_multigroup.json` | `radiation.lbl` | the slab exact and with multi-group FSCK (4 groups of 8 g points) into `output/lbl_synthetic_multigroup` ([gallery 393c](../gallery/radiation.md#kdist-multigroup)) |
| `lbl_hitemp_slab.json` | `radiation.lbl` | the slab with real H2O/CO2 from HITEMP, exact against multi-group FSCK, SLW and WSGG, into `output/lbl_hitemp_slab` (needs the HITEMP lists) |
| `lbl_hitemp_tables_groups.json` | `radiation.lbl` | the multi-group FSCK table of real flue gas into `output/lbl_hitemp_tables_groups` (needs the HITEMP lists) |
| `lbl_synthetic_box.json` | `radiation.lbl` | spectral Monte Carlo in a box with a hot zone into `output/lbl_synthetic_box` ([gallery 383](../gallery/radiation.md#line-by-line)) |
| `lbl_hitran_1000k_tables.json` | `radiation.lbl` | four tables of steam and of CO2 at 1000 K into `output/lbl_hitran_1000k_tables` (needs the HITRAN lines; [gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_2d_co2_uniform.json` | `radiation.enclosure` | benchmark enclosure, 10 % CO2 at 1000 K, 2D, into `output/enclosure_2d_co2_uniform` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_2d_co2_peak.json` | `radiation.enclosure` | benchmark enclosure, CO2 with a hot peak, 2D, into `output/enclosure_2d_co2_peak` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_2d_h2o_uniform.json` | `radiation.enclosure` | benchmark enclosure, 20 % H2O at 1000 K, 2D, into `output/enclosure_2d_h2o_uniform` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_2d_h2o_peak.json` | `radiation.enclosure` | benchmark enclosure, H2O with a hot peak, 2D, into `output/enclosure_2d_h2o_peak` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_2d_flame.json` | `radiation.enclosure` | benchmark enclosure, a flame in H2O and CO2, 2D, into `output/enclosure_2d_flame` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_3d_h2o_uniform.json` | `radiation.enclosure` | benchmark enclosure, steam at 1000 K, 3D, into `output/enclosure_3d_h2o_uniform` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_3d_h2o_layered.json` | `radiation.enclosure` | benchmark enclosure, H2O in N2 with a varying mole fraction, 3D, into `output/enclosure_3d_h2o_layered` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `enclosure_3d_flame.json` | `radiation.enclosure` | benchmark enclosure, a flame in H2O and CO2, 3D, into `output/enclosure_3d_flame` ([gallery 525](../gallery/radiation.md#gas-benchmarks)) |
| `sph_water_column.json` | `sph.run` | a water column collapses, as particles, into `output/sph_water_column` ([gallery 471](../gallery/particles.md#sph-splashing)) |
| `sph_column_on_block.json` | `sph.run` | a water column runs onto a block, 3D particles, into `output/sph_column_on_block` ([gallery 471](../gallery/particles.md#sph-splashing)) |
| `sph_drop_on_wall.json` | `sph.run` | a drop takes the contact angle of a wall, 2D particles, into `output/sph_drop_on_wall` ([gallery 571](../gallery/particles.md#sph-surface-tension)) |
| `sph_rotating_cylinders_paste.json` | `sph.run` | a paste between a standing and a turning cylinder, 2D particles, into `output/sph_rotating_cylinders_paste` ([gallery 672](../gallery/particles.md#sph-flow-laws)) |
| `sph_paste_heap.json` | `sph.run` | a block of paste slumps to a heap, 2D particles, into `output/sph_paste_heap` ([gallery 672](../gallery/particles.md#sph-flow-laws)) |
| `sph_rotating_cylinders_slip.json` | `sph.run` | thick oil that slides along a turning and a standing cylinder, 2D particles, into `output/sph_rotating_cylinders_slip` ([gallery 687](../gallery/particles.md#sph-wall-slip)) |
| `sph_paste_slides_down.json` | `sph.run` | a block of stiff paste slides down a slope, 2D particles, into `output/sph_paste_slides_down` ([gallery 687](../gallery/particles.md#sph-wall-slip)) |
| `sph_rotating_cylinders_hot.json` | `sph.run` | oil between two cylinders that its friction heats, 2D particles, into `output/sph_rotating_cylinders_hot` ([gallery 674](../gallery/particles.md#sph-temperature)) |
| `sph_honey_on_cold_plate.json` | `sph.run` | hot honey runs onto a cold plate, 2D particles, into `output/sph_honey_on_cold_plate` ([gallery 674](../gallery/particles.md#sph-temperature)) |
| `sph_falling_jet.json` | `sph.run` | a jet falls out of a round nozzle, 3D particles, into `output/sph_falling_jet` ([gallery 666](../gallery/particles.md#sph-nozzles)) |
| `sph_pour_row_on_plate.json` | `sph.run` | three nozzles in a row pour onto a plate along a path, 3D particles, into `output/sph_pour_row_on_plate` ([gallery 666](../gallery/particles.md#sph-nozzles)) |
| `particle_film_gears.json` | `sph.run` | three shafts of a gearbox in an oil bath, 3D particles, hours; first run `examples/applications/particle_film/shapes.py`, into `output/particle_film_gears` ([gallery 695](../gallery/particles.md#particle-film)) |
| `particle_film_honey.json` | `sph.run` | honey into four jars, 3D particles, hours; first run `examples/applications/particle_film/shapes.py`, into `output/particle_film_honey` ([gallery 695](../gallery/particles.md#particle-film)) |
| `particle_film_fan_housing.json` | `sph.run` | one layer printed on a fan housing, 3D particles, hours; first run `examples/applications/particle_film/shapes.py`, into `output/particle_film_fan_housing` ([gallery 695](../gallery/particles.md#particle-film)) |
| `particle_film_paste.json` | `sph.run` | three lines of thermal paste under a plate, 3D particles, hours, into `output/particle_film_paste` ([gallery 695](../gallery/particles.md#particle-film)) |
| `pour_honey_hills.json` | `pour.run` | a nozzle on a path pours honey over two hills from an STL file, with both solvers, into `output/pour_honey_hills` ([gallery 679](../gallery/particles.md#pour-honey-paste)) |
| `pour_honey_pool.json` | `pour.run` | honey fed at a constant rate spreads over a plate, with both solvers, into `output/pour_honey_pool` ([gallery 679](../gallery/particles.md#pour-honey-paste)) |
| `pour_paste_pool.json` | `pour.run` | cement paste spreads and comes to rest, with both solvers, into `output/pour_paste_pool` ([gallery 679](../gallery/particles.md#pour-honey-paste)) |
| `pour_syrup_slot.json` | `pour.run` | a slot pours the same syrup in two dimensions, fine enough to compare both solvers, into `output/pour_syrup_slot` ([gallery 670](../gallery/particles.md#pour-both-solvers)) |
| `pour_syrup_two_nozzles.json` | `pour.run` | two nozzles pour a syrup onto a plate, the same pour file with particles and as a volume of fluid, into `output/pour_syrup_two_nozzles` ([gallery 670](../gallery/particles.md#pour-both-solvers)) |
| `sph_drop_on_wall_3d.json` | `sph.run` | the same in 3D, into `output/sph_drop_on_wall_3d` ([gallery 571](../gallery/particles.md#sph-surface-tension)) |
| `sph_drop_swings.json` | `sph.run` | a drop of water swings by its surface tension, 2D particles, into `output/sph_drop_swings` ([gallery 571](../gallery/particles.md#sph-surface-tension)) |
| `sph_drop_swings_3d.json` | `sph.run` | the same as a ball in 3D, into `output/sph_drop_swings_3d` ([gallery 571](../gallery/particles.md#sph-surface-tension)) |
| `sph_drop_in_air.json` | `sph.run` | a drop of water at rest in air with its surface tension, both as 2D particles, into `output/sph_drop_in_air` ([gallery 596](../gallery/particles.md#sph-gas-surface)) |
| `sph_drop_on_wall_in_air.json` | `sph.run` | a drop takes the contact angle of a wall in air, both as 2D particles, into `output/sph_drop_on_wall_in_air` ([gallery 596](../gallery/particles.md#sph-gas-surface)) |
| `sph_drop_swings_in_air.json` | `sph.run` | a drop of water swings in air by its surface tension, both as 2D particles, into `output/sph_drop_swings_in_air` ([gallery 596](../gallery/particles.md#sph-gas-surface)) |
| `sph_meniscus_in_tube.json` | `sph.run` | water in a narrow channel takes a meniscus, under air, both as 2D particles, into `output/sph_meniscus_in_tube` ([gallery 596](../gallery/particles.md#sph-gas-surface)) |
| `sph_drum_with_bars.json` | `sph.run` | three bars in a drum of oil, as particles, into `output/sph_drum_with_bars` ([gallery 471](../gallery/particles.md#sph-splashing)) |
| `sph_drum_with_fine_bars.json` | `sph.run` | the same drum with fine particles at the bars, into `output/sph_drum_with_fine_bars` ([gallery 497](../gallery/particles.md#sph-fine-zones)) |
| `sph_gear_in_oil.json` | `sph.run` | a spur gear in an oil bath, 3D particles, into `output/sph_gear_in_oil` ([gallery 499a](../gallery/particles.md#sph-gear)) |
| `sph_gear_fzg_wheel.json` | `sph.run` | one gear wheel of a second measured rig in oil, 3D particles, into `output/sph_gear_fzg_wheel` ([gallery 553](../gallery/particles.md#sph-gear-second-rig)) |
| `sph_gear_fzg_pair.json` | `sph.run` | the pair of gears of that rig in oil, 3D particles, into `output/sph_gear_fzg_pair` ([gallery 553](../gallery/particles.md#sph-gear-second-rig)) |
| `sph_disc_in_housing.json` | `sph.run` | a disc in a closed housing, 3D particles with the wall function of turning walls, into `output/sph_disc_in_housing` ([gallery 521](../gallery/particles.md#sph-disc)) |
| `sph_gear_in_oil_and_air.json` | `sph.run` | the gear in oil with air as particles around it, 3D, into `output/sph_gear_in_oil_and_air` ([gallery 556](../gallery/particles.md#sph-two-fluids)) |
| `sph_rotating_cylinders.json` | `sph.run`, `sph.fill` | oil between two cylinders, as particles, into `output/sph_rotating_cylinders` ([gallery 471](../gallery/particles.md#sph-splashing)) |
| `sph_sealed_air_space.json` | `sph.run` | a wall of water between two air spaces of a closed tank, as particles: the empty spaces in `sph_gaps.csv`, into `output/sph_sealed_air_space` ([gallery 671](../gallery/particles.md#sph-wall-loads)) |
| `sph_sloshing_heavy_gas.json` | `sph.run` | water sloshes under a gas a fifth as heavy over a reference density, both as particles, into `output/sph_sloshing_heavy_gas` ([gallery 580](../gallery/particles.md#sph-reference-density)) |
| `sph_sloshing_two_fluids.json` | `sph.run` | water sloshes under air, both as particles, into `output/sph_sloshing_two_fluids` ([gallery 556](../gallery/particles.md#sph-two-fluids)) |
| `sph_still_water.json` | `sph.run`, `sph.fill` | water at rest, as particles, into `output/sph_still_water` ([gallery 471](../gallery/particles.md#sph-splashing)) |
| `sph_still_water_parts.json` | `sph.run` | water at rest with the floor and the sides as named parts of the wall: the load of each part in shares in `sph_loads.csv`, into `output/sph_still_water_parts` ([gallery 671](../gallery/particles.md#sph-wall-loads)) |
| `sph_two_layers.json` | `sph.run` | water under air at rest, both as particles, into `output/sph_two_layers` ([gallery 556](../gallery/particles.md#sph-two-fluids)) |
| `structure_reed_beam.json` | `structure.run` | the reed valve beam with a rigid clamp: static deflection and eight modes into `output/reed_beam` ([gallery 295](../gallery/structure.md#reed-beam)) |
| `structure_reed_beam_clamp_springs.json` | `structure.run` | the same reed on clamp springs (D290) into `output/reed_beam_clamp_springs` |
| `structure_reed_plate.json` | `structure.run` | the reed petal as MITC4 shells on clamp springs along its edge into `output/reed_plate` ([gallery 297](../gallery/structure.md#reed-plate)) |
| `structure_reed_plate_pulse.json` | `structure.run` | the reed petal struck by a pressure pulse, in time, into `output/reed_plate_pulse` ([gallery 299](../gallery/structure.md#reed-dynamics)) |
| `structure_reed_plate_hot.json` | `structure.run` | the hot reed petal: thermal bending into `output/reed_plate_hot` |
| `structure_reed_stop.json` | `structure.run` | the curved reed stop as twenty-node hexahedra read from Gmsh into `output/reed_stop` ([gallery 300](../gallery/structure.md#reed-stop)) |
| `structure_reed_valve_stop.json` | `structure.run` | the reed petal between its seat and its stop, lifted by a pressure pulse, into `output/reed_valve_stop` ([gallery 302](../gallery/structure.md#reed-valve-contact)) |
| `structure_heat_sink_hot.json` | `structure.run` | the heat sink loaded by the temperatures of the turbulent CHT case (run that first) into `output/heat_sink_hot` ([gallery 308](../gallery/structure.md#heat-sink-hot)) |
| `structure_stress_lattice.json` | `structure.run` | the residual stress of the cast stress lattice (run `stress_lattice_cooling.toml` first) into `output/stress_lattice` ([gallery 515](../gallery/structure.md#residual-stress)) |
| `structure_moulded_strip.json` | `structure.run` | the stress and the shrinkage of the moulded strip (run `mould_cycle_slit.toml` first) into `output/moulded_strip` ([gallery 564](../gallery/plastics.md#moulding-stress)) |
| `structure_moulded_strip_warped.json` | `structure.run` | the bow of the strip moulded with one warm wall into `output/moulded_strip_warped` ([gallery 564](../gallery/plastics.md#moulding-stress)) |
| `structure_fibre_plate_warpage.json` | `structure.run` | the plate with short fibres: buckling factors and warped shape (run `fibres_diverging_flow.toml` first) into `output/fibre_plate_warpage` ([gallery 568](../gallery/plastics.md#fibre-warpage)) |
| `structure_fibre_strip_shrinkage.json` | `structure.run` | the shrinkage of the fibre-filled strip (run `mould_filling_fibres.toml` first) into `output/fibre_strip_shrinkage` ([gallery 568](../gallery/plastics.md#fibre-warpage)) |
| `structure_fit_clamp.json` | `structure.fitclamp` | the rotational clamp spring that puts the reed's first mode at a measured 150 Hz |
| `relief_valve_coil.json` | `structure.coilcurve` | the force curve, the spring table and the shapes of the relief plate's conical coil spring into `output/relief_valve_coil` ([gallery 532](../gallery/structure.md#coil-spring)) |

The folder `mcp/` holds what an assistant session through `foehn mcp`
(L18) needs ([gallery 175](../gallery/runs.md#mcp),
[recipe 175](../recipes/runs.md#mcp), [agents.md](../agents.md)):

| File | Shows |
|---|---|
| `mcp/foehn-mcp.toml` | the action table of a project with the default of every kind written out and the estimate caps (D198 (b)) |
| `mcp/heat_sink_session.jsonl` | the calls of a scripted assistant on the finned heat sink: check, a run refused for want of `[run.limits]`, the run with the fix approved once, the series and the residual history; `python3 -m tools.plot.mcp_session` sends them to `foehn mcp` |

The folder `control/` holds the inputs of the live control of a running case
(L19, [gallery 177](../gallery/runs.md#control-port),
[recipe 177](../recipes/runs.md#control-port)). They name the output folder
of the run of the recipe, `output/tools/control/live`:

| File | Tool | Shows |
|---|---|---|
| `control/run_status.json` | `run.status` | the live state of the running cavity: the last step with its residuals, the wall time, what the run did with earlier changes |
| `control/run_set.json` | `run.set` | the time step of the transient cavity changed from 0.005 s to 0.01 s while it runs |
| `control/run_set_refused.json` | `run.set` | a relaxation below 1 that a transient case with one outer iteration refuses (`RUN024`): shown in the status, the run goes on |
| `control/run_stop.json` | `run.stop` | stops the run at the end of the current step: restart file, final output, exit code 3 (`RUN022`) |

The folder `mcp/heat_sink_study/` holds the recorded study of an assistant
([gallery 181](../gallery/runs.md#heat-sink-study),
[recipe 181](../recipes/runs.md#heat-sink-study),
[agents.md](../agents.md#a-recorded-study-the-fin-pitch-of-a-heat-sink)):

| File | Shows |
|---|---|
| `mcp/heat_sink_study/foehn-mcp.toml` | the action table of the study: start runs allowed, everything else refused, a cap of 40 000 cells |
| `mcp/heat_sink_study/journal.jsonl` | the session as `foehn mcp` journaled it: two checks, three refused runs, two live status calls, four sweep runs, the reads; `foehn run --script` replays it |
| `mcp/heat_sink_study/results.csv` | what the assistant read from each run: iterations, the mean and maximum temperature of the base top, the pressure drop, the cell-hours spent |
| `mcp/heat_sink_study/session.csv` | the 27 calls of the session with start, duration, outcome and refusal code; `tools/plot/heat_sink_agent.py` draws the timeline from it |

The folder `mcp/spray_cooler/` holds the recorded chat of an assistant
that sizes a spray cooler from one question
([gallery 316](../gallery/runs.md#spray-cooler-chat),
[recipe 316](../recipes/runs.md#spray-cooler-chat),
[agents.md](../agents.md#a-recorded-chat-sizing-a-spray-cooler)):

| File | Shows |
|---|---|
| `mcp/spray_cooler/foehn-mcp.toml` | the action table of the chat: start runs allowed, everything else refused, a cap of 40 000 cells |
| `mcp/spray_cooler/spray_cooler.toml` | the case the assistant wrote: a duct 3 m by 0.2 m (2D), air at 300 °C and 5 m/s, k-ω SST, evaporating water as steady spray streams, outlet and mid-duct datums |
| `mcp/spray_cooler/spray_cooler_nozzles.toml`, `_3.5.toml`, `_3.55.toml` | the three nozzles with 3, 3.5 and 3.55 g/s of water in all, switched with `set spray.include=…` |
| `mcp/spray_cooler/journal.jsonl` | the session as `foehn mcp` journaled it, refusals and slips included; `foehn run --script` replays it |
| `mcp/spray_cooler/results.csv` | what the assistant read from each run: the mass-flow mean outlet temperature, the vapour, the water evaporated |

The files `settings_*.toml` are search files of `foehn study settings`
(D566, [gallery 535](../gallery/runs.md#settings-search),
[recipe 535](../recipes/runs.md#settings-search)): a `[search]` table with the
fields of the tool `study.settings`, run with
`foehn study settings examples/cases/tools/<file>`:

| File | Tool | Shows |
|---|---|---|
| `settings_cavity_transient.toml` | `study.settings` | search file of `foehn study settings`: the start of the transient cavity on 16 384 cells, 30 candidates, the check on 65 536 cells at the same Courant number ([gallery 535](../gallery/runs.md#settings-search)) |
| `settings_heated_wall.toml` | `study.settings` | search file: the channel with a heated solid wall on 8 000 cells, 40 candidates over eight named settings with those of the energy solve, the check on 32 000 cells |
| `settings_backstep_coupled.toml` | `study.settings` | search file: the backward-facing step with the coupled algorithm and k-ε-ζ-f₀ on 8 200 cells, 40 candidates, the check on 32 800 cells |
